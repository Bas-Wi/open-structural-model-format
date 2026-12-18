"""Surface contact with Coulomb friction between Shells and Solids whose meshes do not have to match.

A contact is a pair of surfaces: the nodes of the slave surface against the faces of the master surface
(node to surface).  A surface is the free faces of a set of Solids, or the top or bottom of a set of Shells
(the mid-surface moved by half the thickness).  Every slave node is projected once, on the undeformed
geometry, to the master face under it; it then behaves as a contact spring between the node and that point
of the face: no force while the gap is open, a stiffness per area when closed, and friction along the face.
The pairing does not move with the slip (small sliding).

Contacts are read from `analysis_contacts` of the Analysis Model (elements) and from `contacts` of the Structural
Model (members; the elements are those generated from them, optionally limited to a region or to faces of a Solid)
[K17, specification/contact.md]:

    { "name", "slave": { "elements": [...], "side": "top" | "bottom" }, "master": { ... },
      "friction": 0.3, "stiffness": N/m3, "tolerance": m }

`side` is for Shells only and may be left out: the side that faces the other surface is taken.

[K18] `sliding` `finite` makes the pairing again on the deformed geometry in every iteration.  Slave and master
with the same elements is self contact.  Beams and Shell edges (`nodes`) are lines with `offset` and `width`:
their nodes against a surface, or line against line (crossing points, or node on segment along each other).
"""
from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree

from .fem import SpringEl
from .shapes import shape

FACE = {3: "tri3", 4: "quad4", 6: "tri6", 8: "quad8", 9: "quad9"}


class ContactEl(SpringEl):
    """One slave node against a point of a master face; x is the normal of the face (from master to slave)."""
    contact = True

    def __init__(self, k, node, kn, kt, mu, name, area):
        self.row, self.index, self.name, self.node = None, k, name, node
        self.nodes, self.ground, self.factor = [node], False, 1.0
        nrm = {"behaviour": "gap", "k": kn, "gap_neg": 1.0e30, "gap_pos": 1.0e30}
        tan = {"behaviour": "linear", "k": kt} if mu else None
        self.beh = [nrm, tan, tan, None, None, None]
        self.nonlinear = True
        self.ground_shift = {}
        self.mu = float(mu) if mu else None
        self.slip, self.slip_trial, self.sliding = np.zeros(2), np.zeros(2), False
        self.area = area
        self.R, self.e3, self._dt, self.sign, self.face = None, np.zeros(3), np.zeros(2), None, None
        self.hold = self.finite = self.slid = self.stuck = False
        self.unpair()

    def unpair(self):
        """No master face under the node: the element carries nothing."""
        self.paired = self.hold = False
        self.dofs = 6 * self.node + np.arange(6)
        self.Bm = np.zeros((6, 6))
        self.beh[0]["gap_neg"] = 1.0e30
        self.slip, self.slip_trial = np.zeros(2), np.zeros(2)
        self.R, self.e3, self.sign, self.face = None, np.zeros(3), None, None

    def pair(self, dofs, B3, gap):
        self.paired = True
        self.dofs = np.asarray(dofs)
        self.Bm = np.zeros((6, len(dofs)))
        self.Bm[:3] = B3
        self.beh[0]["gap_neg"] = gap

    def state(self, d, k_fixed):
        f, kt = super().state(d, k_fixed)
        if self.hold and self.paired:
            # finite sliding: a node that was in contact before the pairing moved stays connected for one
            # iteration, also in tension; the next pairing lets it go (a body held only by contact stays held)
            c = d[0] + self.beh[0]["gap_neg"]
            if c > 0:
                k = self.beh[0]["k"] * self.factor
                f[0], kt[0] = k * c, k
        return f, kt

    def friction_state(self, d, k_fixed):
        self._dt = np.array(d[1:3], float)
        f, K = super().friction_state(d, k_fixed)
        self.stuck = self.paired and not self.sliding and f[0] >= 0.0       # the tangent of sticking, without pressure
        if self.finite and self.slid and not self.sliding and f[0] < 0.0:
            # the point slid at the end of the last step and now sits on the edge of the friction cone: the
            # tangent of sliding, so that the first iteration of a step does not drag the surface along
            nt = float(np.hypot(*f[1:3]))
            if nt > 0.5 * self.mu * -f[0]:
                kt = self.beh[1]["k"] * self.factor
                K[1:3, :] = 0.0
                K[1, 1] = K[2, 2] = 1.0e-6 * kt
                K[1:3, 0] = -self.mu * K[0, 0] * f[1:3] / nt
        return f, K

    def commit(self):
        super().commit()
        self.slid = self.sliding
        if self.paired and self.R is not None:
            self.e3 = self.R[1:3].T @ (self._dt - self.slip)    # the elastic part of the tangential movement, in space


class _Surface:
    """Faces (node indices, shape) of a set of elements, with the offset of the surface from the nodes."""

    def __init__(self, sys, ids, side, free, regions=None):
        self.faces, self.thick, self.normal_sign = [], [], []
        want = set(ids)
        self.shell = False
        for c in sys.continua:
            if c.row["id"] not in want:
                continue
            if c.kind == "shell":
                self.shell = True
                self.faces.append(np.asarray(c.nodes))
                self.thick.append(c.t)
                self.normal_sign.append({"top": 1.0, "bottom": -1.0}.get(side, 0.0))
            elif c.kind == "solid":
                for f in range(1, len(c.sh.faces) + 1):
                    fn = np.asarray(c.nodes)[c.sh.face_nodes(f)]
                    if free.get(tuple(sorted(fn.tolist())), 0) == 1:
                        self.faces.append(fn[::-1] if False else fn)
                        self.thick.append(0.0)
                        self.normal_sign.append(None)          # outward normal of the Solid
        self.sys = sys
        self.X = sys.xyz                                        # the coordinates the geometry is taken from
        if regions:
            def within(k, fn, group):
                return not group or any(_inside(sys.xyz[fn].mean(axis=0), poly, on_plane and self.thick[k] == 0.0) for poly, on_plane in group)
            loops = [r for r in regions if not r[1]]                 # `region`
            solid_faces = [r for r in regions if r[1]]               # `faces` of a Solid; a region cuts a part out of them
            keep = [k for k, fn in enumerate(self.faces) if within(k, fn, loops) and within(k, fn, solid_faces)]
            self.faces, self.thick, self.normal_sign = ([v[k] for k in keep] for v in (self.faces, self.thick, self.normal_sign))

    def geometry(self, k, xi):
        """Point, unit normal and shape functions of face k at natural coordinates xi (mid-surface for a Shell)."""
        fn = self.faces[k]
        sh = shape(FACE[len(fn)])
        X = self.X[fn]
        N = sh.N(np.asarray(xi, float))[0]
        dN = sh.dN(np.asarray(xi, float))[0]
        a = np.cross(dN[0] @ X, dN[1] @ X)
        return N @ X, a / np.linalg.norm(a), N, dN @ X

    def centre(self, k):
        fn = self.faces[k]
        return (1 / 3, 1 / 3) if len(fn) in (3, 6) else (0.0, 0.0)

    def area(self, k):
        fn = self.faces[k]
        sh = shape(FACE[len(fn)])
        X = self.sys.xyz[fn]
        tot = 0.0
        for xi, w in zip(sh.gp, sh.gw):
            dN = sh.dN(xi)[0]
            tot += w * np.linalg.norm(np.cross(dN[0] @ X, dN[1] @ X))
        return tot

    def project(self, k, x):
        """Natural coordinates of the point of face k closest to x, and whether it lies inside the face."""
        fn = self.faces[k]
        tri = len(fn) in (3, 6)
        xi = np.array(self.centre(k), float)
        for _ in range(20):
            p, n, N, T = self.geometry(k, xi)
            r = x - p
            A = T @ T.T
            dxi = np.linalg.solve(A, T @ r)
            xi = xi + dxi
            if np.abs(dxi).max() < 1e-10:
                break
        tol = 1e-6
        inside = (xi.min() >= -tol and xi.sum() <= 1 + tol) if tri else np.abs(xi).max() <= 1 + tol
        return xi, inside


def _inside(x, poly, on_plane):
    """Whether point x, projected on the plane of the polygon, lies inside it; with on_plane also close to that plane."""
    c = poly.mean(axis=0)
    n = sum(np.cross(poly[i] - c, poly[(i + 1) % len(poly)] - c) for i in range(len(poly)))
    size = np.sqrt(np.linalg.norm(n) / 2)
    n = n / np.linalg.norm(n)
    if on_plane and abs((x - c) @ n) > 1e-3 * size:
        return False
    e1 = poly[1] - poly[0]
    e1 = e1 / np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    P = np.array([[(p - c) @ e1, (p - c) @ e2] for p in poly])
    q = np.array([(x - c) @ e1, (x - c) @ e2])
    inside = False
    for i in range(len(P)):
        a, b = P[i], P[(i + 1) % len(P)]
        if (a[1] > q[1]) != (b[1] > q[1]) and q[0] < a[0] + (q[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]):
            inside = not inside
    return inside


def _free_faces(sys):
    count = {}
    for c in sys.continua:
        if c.kind == "solid":
            for f in range(1, len(c.sh.faces) + 1):
                key = tuple(sorted(np.asarray(c.nodes)[c.sh.face_nodes(f)].tolist()))
                count[key] = count.get(key, 0) + 1
    return count


def _outward(sys, surf):
    """Sign per face so that the normal of a Solid face points out of the Solid."""
    cen = {}
    for c in sys.continua:
        if c.kind == "solid":
            xc = sys.xyz[c.nodes].mean(axis=0)
            for f in range(1, len(c.sh.faces) + 1):
                cen[tuple(sorted(np.asarray(c.nodes)[c.sh.face_nodes(f)].tolist()))] = xc
    out = []
    for k, fn in enumerate(surf.faces):
        if surf.normal_sign[k] is None:
            p, n, _, _ = surf.geometry(k, surf.centre(k))
            out.append(1.0 if (p - cen[tuple(sorted(fn.tolist()))]) @ n > 0 else -1.0)
        else:
            out.append(surf.normal_sign[k])
    return out


def _skew(a):
    return np.array([[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]])


class _Line:
    """The Beams and edges of a surface as a chain of nodes: tributary length and width per node, and the segments."""

    def __init__(self, sys, surf, beams):
        self.nodes, self.segments, self.dir = {}, [], {}
        self.offset = float(surf.get("offset", 0.0))
        X = sys.xyz
        widths = []
        for e in surf.get("elements") or []:
            b = beams.get(e)
            if b is not None:
                w = surf.get("width") or float(np.sqrt(b.sec_i.get("area", 0.0))) or 1.0
                self._segment(X, b.nodes[0], b.nodes[1], w)
                widths.append(w)
        ids = [sys.am.node_index[n] for n in surf.get("nodes") or []] + list(surf.get("_nodes") or [])
        if len(ids) > 1:
            # an edge: the nodes in their order along the line
            P = X[ids]
            d = np.linalg.svd(P - P.mean(axis=0))[2][0]
            ids = [ids[k] for k in np.argsort((P - P.mean(axis=0)) @ d)]
            t = {}
            for c in sys.continua:
                if c.kind == "shell":
                    for n in c.nodes:
                        t[n] = max(t.get(n, 0.0), c.t)
            for i, j in zip(ids[:-1], ids[1:]):
                w = surf.get("width") or 0.5 * (t.get(i, 0.0) + t.get(j, 0.0)) or 1.0
                self._segment(X, i, j, w)
                widths.append(w)
        self.width = float(np.mean(widths)) if widths else 0.0
        for i, v in self.dir.items():
            self.dir[i] = v / np.linalg.norm(v)

    def _segment(self, X, i, j, w):
        a = X[j] - X[i]
        L = float(np.linalg.norm(a))
        self.segments.append((i, j))
        for n in (i, j):
            l0, w0 = self.nodes.get(n, (0.0, 0.0))
            self.nodes[n] = (l0 + L / 2, max(w0, w))
            v = self.dir.get(n)
            self.dir[n] = a / L if v is None else v + (a / L if v @ a >= 0 else -a / L)


class _Pairing:
    """The slave nodes of one contact against its master surface. With finite sliding the pairing is made again
    on the deformed geometry in every iteration; the contact law is then linear around the latest pairing."""

    def __init__(self, sys, name, master, msign, nodes, kn_area, mu, tol, finite, exclude):
        self.sys, self.name, self.master, self.msign = sys, name, master, msign
        self.nodes, self.tol, self.finite, self.exclude, self.mu = nodes, tol, finite, exclude, mu
        self.u_c = None                                         # displacements at the last converged step
        self.els = {i: ContactEl(0, i, kn_area * a, 0.25 * kn_area * a, mu, name, a) for i, (a, ts, ns) in nodes.items()}
        for el in self.els.values():
            el.finite = finite
        self.update(None)

    def reset(self):
        self.u_c = None
        for el in self.els.values():
            el.e3 = np.zeros(3)
            el.hold = el.slid = False
            el.slip, el.slip_trial = np.zeros(2), np.zeros(2)

    def _facing(self, tree, nc, x, ns, exclude, sign):
        """The master face under point x: (gap to the face, k, N, n, thickness, side) or None."""
        master, best = self.master, None
        for k in np.atleast_1d(tree.query(x, k=min(8 + len(exclude or ()), nc))[1]):
            if exclude and k in exclude:
                continue
            xi, inside = master.project(k, x)
            if not inside:
                continue
            p, n, N, _ = master.geometry(k, xi)
            s = self.msign[k]
            if s == 0.0:                                       # Shell without a side: the side that faces the slave
                s = sign if sign is not None else (1.0 if (x - p) @ n >= 0 else -1.0)
            n = n * s
            if ns is not None and ns @ n > -0.3:
                continue                                       # a side face, not the face in contact
            g = (x - p) @ n - master.thick[k] / 2
            if best is None or abs(g) < abs(best[0]):
                best = (g, k, N, n, master.thick[k], s)
        return best

    def update(self, u):
        sys, master = self.sys, self.master
        X = sys.xyz if u is None else sys.xyz + u.reshape(-1, 6)[:, :3]
        master.X = X
        cent = np.array([master.geometry(k, master.centre(k))[0] for k in range(len(master.faces))])
        tree = cKDTree(cent)
        for i, el in self.els.items():
            a, ts, ns = self.nodes[i]
            was_closed = u is not None and el.paired and el.Bm[0] @ u[el.dofs] + el.beh[0]["gap_neg"] <= 0.0
            hit = self._facing(tree, len(cent), X[i], ns, self.exclude.get(i), el.sign)
            gap = None if hit is None else hit[0] - ts / 2
            if hit is None or gap > self.tol or gap < -(1.0 if u is None else 2.0) * self.tol:
                el.unpair()
                continue
            g, k, N, n, tm, sgn = hit
            if u is None and gap < -1e-9 * max(1.0, self.tol):
                sys.warn(f"contact {self.name!r}: a node starts {-gap:.3g} m inside the other surface; the overlap is pressed out")
            t1 = None
            if el.R is not None:                               # keep the tangents, so that the slip keeps its direction
                t1 = el.R[1] - (el.R[1] @ n) * n
                if np.linalg.norm(t1) < 0.3:
                    t1 = None
            if t1 is None:
                t1 = np.cross(n, [1.0, 0.0, 0.0])
                if np.linalg.norm(t1) < 0.3:
                    t1 = np.cross(n, [0.0, 1.0, 0.0])
            t1 = t1 / np.linalg.norm(t1)
            R = np.array([n, t1, np.cross(n, t1)])
            fn = master.faces[k]
            dofs = list(6 * i + np.arange(6))
            B = np.zeros((3, 6 * (1 + len(fn))))
            B[:, 0:3] = R
            if ts:
                B[:, 3:6] = -R @ _skew(-ts / 2 * n)             # the point on the slave surface: u + theta x a
            for j, (m, w) in enumerate(zip(fn, N)):
                dofs += list(6 * m + np.arange(6))
                c0 = 6 * (j + 1)
                B[:, c0:c0 + 3] = -w * R
                if tm:
                    B[:, c0 + 3:c0 + 6] = w * R @ _skew(tm / 2 * n)
            dofs = np.asarray(dofs)
            e3 = el.e3
            el.pair(dofs, B, gap if u is None else gap - B[0] @ u[dofs])
            el.R, el.sign, el.face = R, sgn, k
            el.hold = bool(was_closed)
            if el.mu is not None:
                el.slip = (B[1:3] @ self.u_c[dofs] if self.u_c is not None else np.zeros(2)) - R[1:3] @ e3
                el.slip_trial = el.slip.copy()


def reset(sys):
    """A calculation that starts from the unloaded state: no slip, pairing on the undeformed geometry."""
    for p in getattr(sys, "contact_pairings", []):
        p.reset()
        if p.finite:
            p.update(None)


def update(sys, u, it=1, last=15):
    """Finite sliding: pair again on the deformed geometry (not after iteration `last`, so that a node on the
    border between two faces cannot keep the iteration going). When the first solve was made with the tangent
    of sticking while there was no pressure yet, the pairing waits one iteration: a body that is slid over a
    long way is dragged askew by that solve, and its result is no geometry to pair on."""
    for p in getattr(sys, "contact_pairings", []):
        if p.finite:
            if it == 2 and p.mu and any(el.stuck for el in p.els.values()):
                continue
            if it <= last:
                p.update(u)
            else:
                for el in p.els.values():
                    el.hold = False


def committed(sys, u):
    for p in getattr(sys, "contact_pairings", []):
        p.u_c = np.array(u, float)


def _definitions(sys):
    """All contacts with their surfaces in terms of the Analysis Model: `analysis_contacts`, the older extension
    form, and the Contacts of the Structural Model that no Analysis Contact names as its source."""
    raw = sys.am.raw
    defs = list(raw.get("analysis_contacts") or [])
    defs += (((raw.get("analysis_model") or {}).get("extensions") or {}).get("osmf_solver") or {}).get("contacts") or []
    done = {d.get("source") for d in defs}
    by_source, nodes, obj = {}, {}, {}
    for c in list(sys.continua) + list(sys.beams):
        if c.row.get("source"):
            by_source.setdefault(c.row["source"], []).append(c)
    for n in sys.pkg.structural.get("nodes") or []:
        nodes[n["id"]] = np.array(n["position"], float)
    for coll in ("shells", "solids"):
        for o in sys.pkg.structural.get(coll) or []:
            obj[o["id"]] = o
    for cd in sys.pkg.structural.get("contacts") or []:
        if cd["id"] in done or cd.get("inactive"):
            continue
        d = dict(cd)
        for key in ("slave", "master"):
            surf = dict(cd[key])
            mem = surf.pop("members", [])
            surf["elements"] = [e.row["id"] for m in mem for e in by_source.get(m, [])]
            regions = []
            if surf.get("region"):
                loop = surf.pop("region")
                if any(e.get("arc_point") for e in loop.get("edges") or []):
                    sys.warn(f"contact {cd.get('name', '')!r}: a region with arcs is read with straight edges")
                regions.append((np.array([nodes[n] for n in loop["nodes"]]), False))
            for f in surf.pop("faces", []):
                faces = obj.get(mem[0], {}).get("faces") or []
                if len(mem) == 1 and 1 <= f <= len(faces):
                    regions.append((np.array([nodes[n] for n in faces[f - 1]["nodes"]]), True))
                else:
                    sys.warn(f"contact {cd.get('name', '')!r}: face {f} does not exist; skipped")
            if regions:
                surf["_regions"] = regions
            line = []
            for ed in surf.pop("edges", []):
                # the analysis nodes of the Shell that lie on the edge between two Nodes of its outline
                loop = (obj.get(ed["shell"], {}).get("outline") or {}).get("nodes") or []
                k = ed["edge"]
                if not 1 <= k <= len(loop):
                    sys.warn(f"contact {cd.get('name', '')!r}: edge {k} does not exist; skipped")
                    continue
                a, b = nodes[loop[k - 1]], nodes[loop[k % len(loop)]]
                L = np.linalg.norm(b - a)
                for i in sorted({n for c in by_source.get(ed["shell"], []) for n in c.nodes}):
                    t = (sys.xyz[i] - a) @ (b - a) / L ** 2
                    if -1e-6 <= t <= 1 + 1e-6 and np.linalg.norm(sys.xyz[i] - a - t * (b - a)) < 1e-6 * L:
                        line.append(i)
            if line:
                surf["_nodes"] = line
            d[key] = surf
        defs.append(d)
    return defs


def build(sys):
    """Adds the contact elements of the Analysis Model to sys.springs."""
    sys.contacts, sys.contact_pairings = [], []
    defs = _definitions(sys)
    if not defs:
        return
    free = _free_faces(sys)
    beams = {b.row["id"]: b for b in sys.beams}
    for cd in defs:
        name = cd.get("name", "contact")
        finite = cd.get("sliding") == "finite"
        S, M = cd["slave"], cd["master"]
        slave = _Surface(sys, S.get("elements") or [], S.get("side"), free, S.get("_regions"))
        master = _Surface(sys, M.get("elements") or [], M.get("side"), free, M.get("_regions"))
        sline, mline = _Line(sys, S, beams), _Line(sys, M, beams)
        if not master.faces and mline.nodes and slave.faces:
            # a surface against a line: the nodes of the line are the slave
            slave, master, sline, mline, S, M = master, slave, mline, sline, M, S
        if not (slave.faces or sline.nodes) or not (master.faces or mline.nodes):
            sys.warn(f"contact {name!r}: a surface has no faces and no lines; skipped")
            continue
        mu = cd.get("friction", 0.0)
        ids = set(M.get("elements") or [])
        E = next((c.mat["elastic_modulus"] for c in sys.continua if c.row["id"] in ids), None) \
            or next((b.E for b in sys.beams if b.row["id"] in ids), 2.1e11)
        made = 0
        if master.faces:
            made += _node_to_surface(sys, cd, name, slave, master, sline, mu, E, finite)
        if mline.nodes and sline.nodes:
            if finite:
                sys.warn(f"contact {name!r}: line against line is calculated with small sliding")
            made += _line_to_line(sys, cd, name, sline, mline, mu, E)
        if not made and not finite:
            sys.warn(f"contact {name!r}: no point of the slave surface lies within the tolerance of the master surface")


def _node_to_surface(sys, cd, name, slave, master, sline, mu, E, finite):
    S, M = cd["slave"], cd["master"]
    msign = _outward(sys, master)
    ssign = _outward(sys, slave)
    size = np.sqrt(np.array([master.area(k) for k in range(len(master.faces))]))
    tol = cd.get("tolerance", 0.5 * float(size.mean()))
    kn_area = cd.get("stiffness", 10.0 * E / float(size.mean()))
    self_contact = bool(slave.faces) and len(slave.faces) == len(master.faces) and \
        all(np.array_equal(a, b) for a, b in zip(slave.faces, master.faces))
    nodes, snorm, exclude = {}, {}, {}
    first = _Pairing(sys, name, master, msign, {}, kn_area, mu, tol, finite, {})
    cent = np.array([master.geometry(k, master.centre(k))[0] for k in range(len(master.faces))])
    mnorm = np.array([master.geometry(k, master.centre(k))[1] * (msign[k] or 1.0) for k in range(len(master.faces))])
    tree = cKDTree(cent)
    for k, fn in enumerate(slave.faces):
        p, n, _, _ = slave.geometry(k, slave.centre(k))
        solid = slave.thick[k] == 0.0 and ssign[k] != 0.0
        if finite or self_contact:
            # every face that can come to look at a master face takes part
            if solid and not np.any(mnorm @ (n * ssign[k]) < -0.3):
                continue
        else:
            hit = first._facing(tree, len(cent), p, n * ssign[k] if solid else None, None, None)
            if hit is None or abs(hit[0] - slave.thick[k] / 2) > 2 * tol:
                continue
        a = slave.area(k) / len(fn)
        for i in fn:
            a0, t0, _ = nodes.get(i, (0.0, 0.0, None))
            nodes[i] = (a0 + a, max(t0, slave.thick[k]), None)
            if solid:
                snorm.setdefault(i, []).append(n * ssign[k])
    for i, v in snorm.items():
        ns = np.mean(v, axis=0)
        nodes[i] = (nodes[i][0], nodes[i][1], ns / np.linalg.norm(ns))
    for i, (length, width) in sline.nodes.items():
        if i not in nodes:
            nodes[i] = (length * width, 2 * sline.offset, None)
    if self_contact:
        # a node does not touch its own faces or their neighbours
        of_node = {}
        for k, fn in enumerate(master.faces):
            for i in fn:
                of_node.setdefault(i, set()).add(k)
        for i in nodes:
            near = {m for k in of_node.get(i, ()) for m in master.faces[k]}
            exclude[i] = {k for m in near for k in of_node.get(m, ())}
    pairing = _Pairing(sys, name, master, msign, nodes, kn_area, mu, tol, finite, exclude)
    els = [el for el in pairing.els.values() if finite or el.paired]
    for el in els:
        el.index = len(sys.springs)
        sys.springs.append(el)
        sys.contacts.append(el)
    pairing.els = {el.node: el for el in els}
    sys.contact_pairings.append(pairing)
    return sum(1 for el in els if el.paired)


def _line_to_line(sys, cd, name, sl, ml, mu, E):
    """Beams and edges against each other: a contact point where two segments cross, and the nodes of the slave
    line on the master line where the two run along each other. Small sliding."""
    X = sys.xyz
    seg = np.mean([np.linalg.norm(X[j] - X[i]) for i, j in ml.segments])
    tol = cd.get("tolerance", 0.5 * float(seg))
    kn_area = cd.get("stiffness", 10.0 * E / float(seg))
    r = sl.offset + ml.offset
    made, seen = 0, set()

    def add(node, parts, n, gap, area):
        nonlocal made
        t1 = np.cross(n, [1.0, 0.0, 0.0])
        if np.linalg.norm(t1) < 0.3:
            t1 = np.cross(n, [0.0, 1.0, 0.0])
        t1 /= np.linalg.norm(t1)
        R = np.array([n, t1, np.cross(n, t1)])
        dofs, B = [], np.zeros((3, 6 * len(parts)))
        for q, (i, w) in enumerate(parts):
            dofs += list(6 * i + np.arange(6))
            B[:, 6 * q:6 * q + 3] = w * R
        el = ContactEl(len(sys.springs), node, kn_area * area, 0.25 * kn_area * area, mu, name, area)
        el.pair(dofs, B, gap)
        el.R = R
        sys.springs.append(el)
        sys.contacts.append(el)
        made += 1

    for i, j in sl.segments:
        a = X[j] - X[i]
        for m, n_ in ml.segments:
            b = X[n_] - X[m]
            la, lb = np.linalg.norm(a), np.linalg.norm(b)
            ab = a @ b
            if abs(ab) > 0.94 * la * lb:
                continue                                       # along each other: see below
            w = X[i] - X[m]
            den = la ** 2 * lb ** 2 - ab ** 2
            s = (ab * (b @ w) - lb ** 2 * (a @ w)) / den
            t = (la ** 2 * (b @ w) - ab * (a @ w)) / den
            if not (-1e-9 <= s <= 1 + 1e-9 and -1e-9 <= t <= 1 + 1e-9):
                continue
            ps, pm = X[i] + s * a, X[m] + t * b
            d = ps - pm
            dist = np.linalg.norm(d)
            if abs(dist - r) > tol:
                continue
            key = tuple(np.round(ps / (1e-6 * la)).astype(np.int64))
            if key in seen:
                continue
            seen.add(key)
            if dist < 1e-9 * (la + lb):
                sys.warn(f"contact {name!r}: two axes cross in one point, so the side of the contact is not known; "
                         "model the axes apart (with `offset` for the distance to the contact line); skipped")
                continue
            add(i if s < 0.5 else j, [(i, 1 - s), (j, s), (m, -(1 - t)), (n_, -t)], d / dist, dist - r, sl.width * ml.width)
    for i, (length, width) in sl.nodes.items():
        best = None
        for m, n_ in ml.segments:
            b = X[n_] - X[m]
            lb = np.linalg.norm(b)
            if abs(sl.dir[i] @ b) <= 0.94 * lb:
                continue
            t = (X[i] - X[m]) @ b / lb ** 2
            if not -1e-9 <= t <= 1 + 1e-9:
                continue
            d = X[i] - X[m] - t * b
            dist = np.linalg.norm(d)
            if best is None or dist < best[0]:
                best = (dist, d, m, n_, t)
        if best is None or abs(best[0] - r) > tol:
            continue
        dist, d, m, n_, t = best
        if dist < 1e-9 * seg:
            sys.warn(f"contact {name!r}: two lines lie on each other, so the side of the contact is not known; skipped")
            break
        add(i, [(i, 1.0), (m, -(1 - t)), (n_, -t)], d / dist, dist - r, length * min(width, ml.width))
    return made
