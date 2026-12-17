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

    def __init__(self, k, node, dofs, B3, kn, kt, gap, mu, name):
        self.row, self.index, self.name, self.node = None, k, name, node
        self.nodes, self.ground, self.factor = [node], False, 1.0
        self.dofs = np.asarray(dofs)
        self.Bm = np.zeros((6, len(dofs)))
        self.Bm[:3] = B3
        nrm = {"behaviour": "gap", "k": kn, "gap_neg": gap, "gap_pos": 1.0e30}
        tan = {"behaviour": "linear", "k": kt} if mu else None
        self.beh = [nrm, tan, tan, None, None, None]
        self.nonlinear = True
        self.ground_shift = {}
        self.mu = float(mu) if mu else None
        self.slip, self.slip_trial, self.sliding = np.zeros(2), np.zeros(2), False
        self.area = 0.0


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
        X = self.sys.xyz[fn]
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


def build(sys):
    """Adds the contact elements of the Analysis Model to sys.springs."""
    defs = list(sys.am.raw.get("analysis_contacts") or [])
    defs += (((sys.am.raw.get("analysis_model") or {}).get("extensions") or {}).get("osmf_solver") or {}).get("contacts") or []
    sys.contacts = []
    # Contacts of the Structural Model without an Analysis Contact: the elements generated from their members
    done = {d.get("source") for d in defs}
    by_source, nodes, obj = {}, {}, {}
    for c in sys.continua:
        if c.row.get("source"):
            by_source.setdefault(c.row["source"], []).append(c.row["id"])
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
            surf["elements"] = [e for m in mem for e in by_source.get(m, [])]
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
            d[key] = surf
        defs.append(d)
    if not defs:
        return
    free = _free_faces(sys)
    for cd in defs:
        name = cd.get("name", "contact")
        if cd.get("sliding") == "finite":
            sys.warn(f"contact {name!r}: finite sliding is calculated as small sliding")
        slave = _Surface(sys, cd["slave"]["elements"], cd["slave"].get("side"), free, cd["slave"].get("_regions"))
        master = _Surface(sys, cd["master"]["elements"], cd["master"].get("side"), free, cd["master"].get("_regions"))
        if not slave.faces or not master.faces:
            sys.warn(f"contact {name!r}: a surface has no faces; skipped")
            continue
        msign = _outward(sys, master)
        ssign = _outward(sys, slave)
        cent = np.array([master.geometry(k, master.centre(k))[0] for k in range(len(master.faces))])
        size = np.sqrt(np.array([master.area(k) for k in range(len(master.faces))]))
        tree = cKDTree(cent)
        tol = cd.get("tolerance", 0.5 * float(size.mean()))
        mu = cd.get("friction", 0.0)
        # slave faces that look at the master surface give the slave nodes their tributary area and shell thickness
        def facing(x, ns, solid):
            """The master face under point x: (gap, k, N, n, thickness) or None."""
            best = None
            for k in np.atleast_1d(tree.query(x, k=min(8, len(cent)))[1]):
                xi, inside = master.project(k, x)
                if not inside:
                    continue
                p, n, N, _ = master.geometry(k, xi)
                s = msign[k]
                if s == 0.0:                                   # Shell without a side: the side that faces the slave
                    s = 1.0 if (x - p) @ n >= 0 else -1.0
                n = n * s
                if solid and ns is not None and ns @ n > -0.3:
                    continue                                   # a side face, not the face in contact
                g = (x - p) @ n - master.thick[k] / 2
                if best is None or abs(g) < abs(best[0]):
                    best = (g, k, N, n, master.thick[k])
            return best
        area, thick, snorm = {}, {}, {}
        for k, fn in enumerate(slave.faces):
            p, n, _, _ = slave.geometry(k, slave.centre(k))
            solid = slave.thick[k] == 0.0 and ssign[k] != 0.0
            hit = facing(p, n * ssign[k] if solid else None, solid)
            if hit is None or abs(hit[0] - slave.thick[k] / 2) > 2 * tol:
                continue
            a = slave.area(k) / len(fn)
            for i in fn:
                area[i] = area.get(i, 0.0) + a
                thick[i] = max(thick.get(i, 0.0), slave.thick[k])
                if solid:
                    snorm.setdefault(i, []).append(n * ssign[k])
        E = next((c.mat["elastic_modulus"] for c in sys.continua if c.row["id"] in set(cd["master"]["elements"])), 2.1e11)
        kn_area = cd.get("stiffness", 10.0 * E / float(size.mean()))
        made = 0
        for i, a in area.items():
            x = sys.xyz[i]
            ns = np.mean(snorm[i], axis=0) if i in snorm else None
            hit = facing(x, ns, ns is not None)
            if hit is None or abs(hit[0] - thick[i] / 2) > tol:
                continue
            g, k, N, n, tm = hit
            ts = thick[i]
            gap = g - ts / 2
            if gap < 0:
                if gap < -1e-9 * max(1.0, tol):
                    sys.warn(f"contact {name!r}: a node starts {-gap:.3g} m inside the other surface; the overlap is pressed out")
            t1 = np.cross(n, [1.0, 0.0, 0.0])
            if np.linalg.norm(t1) < 0.3:
                t1 = np.cross(n, [0.0, 1.0, 0.0])
            t1 /= np.linalg.norm(t1)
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
            el = ContactEl(len(sys.springs), i, dofs, B, kn_area * a, 0.25 * kn_area * a, gap, mu, name)
            el.area = a
            sys.springs.append(el)
            sys.contacts.append(el)
            made += 1
        if not made:
            sys.warn(f"contact {name!r}: no node of the slave surface lies within {tol:.3g} m of the master surface")
