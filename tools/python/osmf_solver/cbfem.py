"""Steel joints for the component based finite element method (CBFEM): plates as Shells with plasticity, welds and
bolts as connectors (connector.py), contact between plates, and the values of EN 1993-1-8 that the connectors need.

A Joint wraps a Builder. Plates are flat rectangles meshed with quad4, with circular holes in an O-grid; the caller
names the lines that must be grid lines (plate edges of other plates, weld lines, bolt rows), so that welds find a
node of the other plate at the same place. Units are SI (m, N, Pa).
"""
from __future__ import annotations

import math

import numpy as np

from .builder import Builder

E_STEEL, NU_STEEL = 2.10e11, 0.3
GAMMA_M0, GAMMA_M2 = 1.0, 1.25

# grade: (f_ub, f_yb, alpha_v (shear plane through the thread), c1, c2 of the tension law; IDEA Tab. 3.5.1)
BOLT_GRADES = {"4.6": (400e6, 240e6, 0.6, 0.011, 21.6), "4.8": (400e6, 320e6, 0.5, 0.011, 21.6), "5.6": (500e6, 300e6, 0.6, 0.020, 35.0),
               "5.8": (500e6, 400e6, 0.5, 0.021, 12.5), "6.8": (600e6, 480e6, 0.5, 0.032, 8.8), "8.8": (800e6, 640e6, 0.6, 0.030, 9.5),
               "10.9": (1000e6, 900e6, 0.5, 0.026, 5.0)}
# size: (d, A_s, s across flats, head height k, nut height m, washer thickness, washer outer diameter) in mm
BOLT_SIZES = {"M12": (12, 84.3, 18, 7.5, 10.8, 2.5, 24), "M16": (16, 157, 24, 10, 14.8, 3, 30), "M20": (20, 245, 30, 12.5, 18, 3, 37),
              "M22": (22, 303, 34, 14, 19.4, 3, 39), "M24": (24, 353, 36, 15, 21.5, 4, 44), "M27": (27, 459, 41, 17, 23.8, 4, 50),
              "M30": (30, 561, 46, 18.7, 25.6, 4, 56), "M36": (36, 817, 55, 22.5, 31, 5, 66)}
# steel: (f_y, f_u) for t <= 40 mm, EN 1993-1-1 Table 3.1
STEELS = {"S235": (235e6, 360e6), "S275": (275e6, 430e6), "S355": (355e6, 490e6), "S420": (420e6, 520e6), "S450": (440e6, 550e6)}
BETA_W = {"S235": 0.8, "S275": 0.85, "S355": 0.9, "S420": 1.0, "S450": 1.0}
# rolled I and H sections: h, b, t_w, t_f, r in mm
I_SECTIONS = {
    "IPE160": (160, 82, 5.0, 7.4, 9), "IPE180": (180, 91, 5.3, 8.0, 9), "IPE200": (200, 100, 5.6, 8.5, 12), "IPE220": (220, 110, 5.9, 9.2, 12),
    "IPE240": (240, 120, 6.2, 9.8, 15), "IPE270": (270, 135, 6.6, 10.2, 15), "IPE300": (300, 150, 7.1, 10.7, 15), "IPE330": (330, 160, 7.5, 11.5, 18),
    "IPE360": (360, 170, 8.0, 12.7, 18), "IPE400": (400, 180, 8.6, 13.5, 21), "IPE450": (450, 190, 9.4, 14.6, 21), "IPE500": (500, 200, 10.2, 16.0, 21),
    "IPE600": (600, 220, 12.0, 19.0, 24),
    "HEA200": (190, 200, 6.5, 10.0, 18), "HEA300": (290, 300, 8.5, 14.0, 27),
    "HEB200": (200, 200, 9.0, 15.0, 18), "HEB240": (240, 240, 10.0, 17.0, 21), "HEB260": (260, 260, 10.0, 17.5, 24), "HEB300": (300, 300, 11.0, 19.0, 27),
    "HEB400": (400, 300, 13.5, 24.0, 27),
}


def section(name):
    """(h, b, t_w, t_f, r) in m."""
    return tuple(v / 1000.0 for v in I_SECTIONS[name])


def default_mesh(depth, n=8):
    """Element size of the CBFEM default mesh of the book (3.2.2): n elements over the depth of the section (8 for
    members, 16 for end plates and for the largest wall of a hollow section), at least 10 mm and at most 50 mm. The
    5 % strain limit is a strain at the scale of these elements: a finer mesh reaches it at a lower load where the
    strain concentrates (at a web root, the edge of a hole)."""
    return max(0.010, min(0.050, depth / n))


def hole_diameter(d):
    """Normal clearance hole, EN 1090-2 Table 11 (d in m)."""
    dm = round(d * 1000)
    return (d + (0.001 if dm <= 14 else 0.002 if dm <= 24 else 0.003))


def weld_strength(steel):
    """f_u / (beta_w gamma_M2) of a fillet weld, EN 1993-1-8 4.5.3.2."""
    return STEELS[steel][1] / (BETA_W[steel] * GAMMA_M2)


def bolt(size, grade, plates=(), thread_in_shear=True, f_u_plate=None, e1=None, e2=None, p1=None, p2=None, countersunk=False, n_shear=1):
    """Resistances and stiffnesses of a bolt by EN 1993-1-8 3.6.1 and 6.3.2, and the tension law of the IDEA book.

    plates: thicknesses of the plates in the grip (m). Bearing (F_b,Rd) is given when f_u_plate and the distances are."""
    d, As, s, k, m, tw, dw = BOLT_SIZES[size]
    fub, fyb, av, c1, c2 = BOLT_GRADES[grade]
    d, As, s, k, m, tw, dw = d / 1e3, As / 1e6, s / 1e3, k / 1e3, m / 1e3, tw / 1e3, dw / 1e3
    A = As if thread_in_shear else math.pi * d * d / 4
    if not thread_in_shear:
        av = 0.6
    FtRd = (0.63 if countersunk else 0.9) * fub * As / GAMMA_M2
    FvRd = av * fub * A / GAMMA_M2
    grip = sum(plates)
    Lb = grip + 2 * tw + 0.5 * (k + m)
    out = dict(size=size, grade=grade, d=d, d0=hole_diameter(d), As=As, dw=dw, fub=fub, F_t_Rd=FtRd, F_v_Rd=FvRd, L_b=Lb,
               k_t=E_STEEL * As / Lb, c1=c1, c2=c2)
    dm = 0.5 * (s + s / math.cos(math.pi / 6))
    if plates:
        tp = min(plates)
        if f_u_plate:
            out["B_p_Rd"] = 0.6 * math.pi * dm * tp * f_u_plate / GAMMA_M2
    # shear stiffness, EN 1993-1-8 Table 6.11 (k_11 and k_12 with k_b = k_t = 1 as upper values), in series
    k11 = 16 * (d * 1e3) ** 2 * fub / (E_STEEL * 16) / 1e3                           # m
    if plates and f_u_plate:
        k12 = 24 * 1.0 * 1.0 * (d * 1e3) * f_u_plate / E_STEEL / 1e3 * min(1.0, min(plates) / 0.016)   # thinner plate: smaller
        kv = E_STEEL / (1 / k11 + 2 / k12)
    else:
        kv = E_STEEL * k11
    out["k_v"] = kv
    if f_u_plate and plates and e1 is not None:
        d0 = out["d0"]
        ad = min(e1 / (3 * d0) if p1 is None else min(e1 / (3 * d0), p1 / (3 * d0) - 0.25), fub / f_u_plate, 1.0)
        k1 = min(2.8 * e2 / d0 - 1.7, 2.5) if p2 is None else min(2.8 * e2 / d0 - 1.7, 1.4 * p2 / d0 - 1.7, 2.5)
        out["F_b_Rd"] = k1 * ad * f_u_plate * d * min(plates) / GAMMA_M2
    return out


class Plate:
    """A flat rectangle [u0, u1] x [v0, v1] at origin O with in-plane axes e1, e2, meshed with quad4.

    ulines, vlines: values that must be grid lines (the bounds are added). hu, hv: element size as a function of the
    position along u or v (default h), for a mesh that is fine near the joint and coarse away from it. holes: (u, v, r) circles; each gets a
    square cell of half size c around it (grid lines at u +- c, v +- c) meshed as an O-grid with `rings` rings."""

    def __init__(self, joint, name, O, e1, e2, u, v, t, prop, h, ulines=(), vlines=(), holes=(), cell=None, rings=None, hu=None, hv=None):
        self.J, self.name, self.t, self.prop = joint, name, t, prop
        self.O, self.e1, self.e2 = (np.asarray(a, float) for a in (O, e1, e2))
        self.e1 = self.e1 / np.linalg.norm(self.e1)
        self.e2 = self.e2 - (self.e2 @ self.e1) * self.e1
        self.e2 /= np.linalg.norm(self.e2)
        self.n = np.cross(self.e1, self.e2)
        self.h = h
        B = joint.B
        self.holes = []
        uk, vk = set(map(float, u)) | set(map(float, ulines)), set(map(float, v)) | set(map(float, vlines))
        hc = []
        for cu, cv, r in holes:
            c = cell or max(1.6 * r, r + 2 * h)
            hc.append((cu, cv, r, c))
            uk |= {cu - c, cu + c}
            vk |= {cv - c, cv + c}
        lo_u, hi_u, lo_v, hi_v = min(u), max(u), min(v), max(v)
        uk = self._distinct(sorted(x for x in uk if lo_u - 1e-9 <= x <= hi_u + 1e-9))
        vk = self._distinct(sorted(x for x in vk if lo_v - 1e-9 <= x <= hi_v + 1e-9))
        grade_u, grade_v = hu, hv
        self.gu, self.iu = self._subdivide(uk, h, grade_u)
        self.gv, self.iv = self._subdivide(vk, h, grade_v)
        self.node, self.uv, self.elements = {}, {}, []
        inside = set()        # grid cells (a, b) covered by a hole cell
        cells = []
        for hu, hv, r, c in hc:
            a0, a1 = self._index(self.gu, hu - c), self._index(self.gu, hu + c)
            b0, b1 = self._index(self.gv, hv - c), self._index(self.gv, hv + c)
            if a1 - a0 != b1 - b0:
                raise ValueError(f"plate {name}: the cell of the hole at ({hu}, {hv}) is not square in the grid")
            for a in range(a0, a1):
                for b in range(b0, b1):
                    inside.add((a, b))
            cells.append((hu, hv, r, c, a0, a1, b0, b1))
        for a, uu in enumerate(self.gu):
            for b, vv in enumerate(self.gv):
                interior = (a, b) in inside and (a - 1, b) in inside and (a, b - 1) in inside and (a - 1, b - 1) in inside
                if not interior:
                    self._add((a, b), uu, vv)
        for a in range(len(self.gu) - 1):
            for b in range(len(self.gv) - 1):
                if (a, b) not in inside:
                    self.elements.append(B.element("quad4", [self.node[(a, b)], self.node[(a + 1, b)], self.node[(a + 1, b + 1)], self.node[(a, b + 1)]], prop))
        for hu, hv, r, c, a0, a1, b0, b1 in cells:
            # boundary of the cell counter-clockwise
            ring = [(a, b0) for a in range(a0, a1)] + [(a1, b) for b in range(b0, b1)] + [(a, b1) for a in range(a1, a0, -1)] + [(a0, b) for b in range(b1, b0, -1)]
            outer = [self.node[k] for k in ring]
            P = np.array([[self.gu[a], self.gv[b]] for a, b in ring])
            ang = np.arctan2(P[:, 1] - hv, P[:, 0] - hu)
            nr = rings or max(2, int(round((c - r) / (0.6 * h))))
            layers = [outer]
            for k in range(nr - 1, -1, -1):
                s = (k / nr) ** 1.3
                lay = []
                for (pu, pv), th in zip(P, ang):
                    qu, qv = hu + r * math.cos(th), hv + r * math.sin(th)
                    lay.append(self._add(("hole", len(self.holes), k, len(lay)), qu + s * (pu - qu), qv + s * (pv - qv)))
                layers.append(lay)
            n = len(outer)
            for L0, L1 in zip(layers[:-1], layers[1:]):
                for q in range(n):
                    self.elements.append(B.element("quad4", [L1[q], L1[(q + 1) % n], L0[(q + 1) % n], L0[q]], prop))
            self.holes.append(dict(u=hu, v=hv, r=r, edge=layers[-1], layers=layers))

    @staticmethod
    def _distinct(keys, tol=1e-9):
        """Sorted keys without the ones that differ from the one before by rounding only."""
        out = []
        for k in keys:
            if not out or k - out[-1] > tol:
                out.append(k)
        return out

    @staticmethod
    def _subdivide(keys, h, hf=None):
        """Grid lines through the keys, each interval divided in pieces of at most h (or hf(middle of the interval))."""
        g, idx = [keys[0]], [0]
        for a, b in zip(keys[:-1], keys[1:]):
            hh = hf(0.5 * (a + b)) if hf else h
            n = max(1, int(math.ceil((b - a) / hh - 1e-6)))
            g += [a + (b - a) * k / n for k in range(1, n + 1)]
            idx.append(len(g) - 1)
        return np.array(g), idx

    @staticmethod
    def _index(g, x):
        i = int(np.argmin(abs(g - x)))
        if abs(g[i] - x) > 1e-7:
            raise ValueError(f"{x} is not a grid line")
        return i

    def _add(self, key, u, v):
        nid = self.J.B.node(*self.X(u, v))
        self.node[key] = nid
        self.uv[nid] = (u, v)
        if not hasattr(self, "_grid"):
            self._grid = {}
        self._grid.setdefault((round(u * 1e5), round(v * 1e5)), []).append(nid)
        return nid

    def X(self, u, v):
        return self.O + u * self.e1 + v * self.e2

    def nodes_on(self, u=None, v=None, lo=-math.inf, hi=math.inf, tol=1e-7):
        """Nodes on the line u = const (or v = const) between lo and hi of the other coordinate, sorted."""
        out = []
        for nid, (uu, vv) in self.uv.items():
            if u is not None and abs(uu - u) < tol and lo - tol <= vv <= hi + tol:
                out.append((vv, nid))
            if v is not None and abs(vv - v) < tol and lo - tol <= uu <= hi + tol:
                out.append((uu, nid))
        return [n for _, n in sorted(out)]

    def nodes_in(self, pred):
        return [nid for nid, (uu, vv) in self.uv.items() if pred(uu, vv)]

    def at(self, xyz, tol=1e-6):
        """The node of this plate at a point of space (projected on the plate), or None."""
        p = np.asarray(xyz, float) - self.O
        uu, vv = p @ self.e1, p @ self.e2
        best, bn = tol, None
        iu, iv = round(uu * 1e5), round(vv * 1e5)
        near = [n for du in (-1, 0, 1) for dv in (-1, 0, 1) for n in self._grid.get((iu + du, iv + dv), [])]
        for nid in near:
            a, b = self.uv[nid]
            dd = math.hypot(a - uu, b - vv)
            if dd < best:
                best, bn = dd, nid
        if bn is not None or tol <= 1e-5:
            return bn
        for nid, (a, b) in self.uv.items():
            dd = math.hypot(a - uu, b - vv)
            if dd < best:
                best, bn = dd, nid
        return bn


class Joint:
    """A CBFEM model of a steel joint."""

    def __init__(self, name, steel="S235", hardening_ratio=1e-4):
        self.B = Builder(name)
        self.B.uses_extension = True
        self.steel = steel
        self.plates = {}
        self.washer = "rigid"         # bolt head and nut on the plate: "rigid" washer area or "distributing" (see bolt)
        self._props = {}
        self.welds, self.bolts, self.refs = [], [], {}
        self.hr = hardening_ratio
        self.xyz = {}

    def prop(self, t, steel=None):
        steel = steel or self.steel
        key = (round(t * 1e6), steel)
        if key not in self._props:
            fy = STEELS[steel][0] if t <= 0.040 else STEELS[steel][0] - 20e6
            if not hasattr(self, "_mat"):
                self._mat = {}
            if steel not in self._mat:
                self._mat[steel] = self.B.material(E_STEEL, NU_STEEL, 7850.0, name=steel, category="steel", f_y=fy,
                                                   hardening=self.hr * E_STEEL, strength={"f_u": STEELS[steel][1]})
            self._props[key] = self.B.shell_property(self._mat[steel], t, name=f"plate {t * 1e3:g} mm {steel}",
                                                     extensions={"osmf_solver": {"incompatible_modes": False}})
        return self._props[key]

    def plate(self, name, O, e1, e2, u, v, t, h, steel=None, **kw):
        p = Plate(self, name, O, e1, e2, u, v, t, self.prop(t, steel), h, **kw)
        self.plates[name] = p
        for nid in p.uv:
            self.xyz[nid] = p.X(*p.uv[nid])
        return p

    def weld(self, A, nodes, Bp, throat, n_welds=2, steel=None, butt=False, name="weld"):
        """Welds the `nodes` of plate A (an edge, in order along the weld) to plate Bp. Every node gets a weld
        spring with its tributary length to the node of Bp under it; a node of A off the mid-surface of Bp is
        joined to a node on that surface by a rigid coupling. butt: full strength (rigid) instead of a fillet weld."""
        B = self.B
        steel = steel or self.steel
        X = np.array([self.xyz[n] for n in nodes])
        seg = np.linalg.norm(np.diff(X, axis=0), axis=1)
        trib = np.zeros(len(nodes))
        trib[:-1] += seg / 2
        trib[1:] += seg / 2
        ax = X[-1] - X[0]
        ax /= np.linalg.norm(ax)
        y = np.cross(Bp.n, ax)
        if np.linalg.norm(y) < 1e-9:
            y = np.cross(A.n, ax)
        y /= np.linalg.norm(y)
        rows = []
        for nid, x, l in zip(nodes, X, trib):
            bn = Bp.at(x)
            if bn is None:
                raise ValueError(f"weld {name}: no node of plate {Bp.name} under {x}")
            xb = self.xyz[bn]
            src = nid
            if np.linalg.norm(xb - x) > 1e-9:
                w = B.node(*xb)
                self.xyz[w] = xb
                B.coupling(nid, w, "rigid")
                src = w
            rot = {d: {"behaviour": "fixed"} for d in ("xx", "yy", "zz")}
            if butt:
                dofs = dict({d: {"behaviour": "fixed"} for d in ("x", "y", "z")}, **rot)
                e = B.element("spring2", [src, bn], dofs=dofs, x_axis=list(ax), y_axis=list(y))
            else:
                a = throat * n_welds
                conn = dict(type="weld", f_w=weld_strength(steel), throat=throat, length=float(l) * n_welds,
                            k=[E_STEEL / (2 * (1 + NU_STEEL)) * l * n_welds, E_STEEL * l * n_welds, E_STEEL * l * n_welds])
                dofs = dict({d: {"behaviour": "free"} for d in ("x", "y", "z")}, **rot)
                e = B.element("spring2", [src, bn], dofs=dofs, x_axis=list(ax), y_axis=list(y),
                              extensions={"osmf_solver": {"connector": conn}})
            rows.append(e)
        self.welds.append(dict(name=name, elements=rows, throat=throat, n=n_welds, length=float(trib.sum()), butt=butt, steel=steel))
        return rows

    def bolt(self, plates, holes, data, name="bolt", preload=None, slip=None, ground_dir=None, ground_k=None, shear_rd=None, bearing=None,
             contact_edge=False, washer=None):
        """A bolt through `plates` (in order from head to nut) at their holes (index in each plate's holes). The
        bolt is a chain of connector springs between nodes on the plate mid-surfaces on its axis; each node is
        joined rigidly to the plate nodes within the washer radius. contact_edge: the shank bears on the edge of the
        hole by compression-only radial springs, and the washer area carries the force along the bolt only (the normal
        translation of the nodes in the washer radius), as in a bearing type connection (book 5.7.3); otherwise the
        whole washer area is rigid."""
        B = self.B
        ends = []
        axes = ("x", "y", "z")
        for p, hi in zip(plates, holes):
            ho = p.holes[hi]
            c = p.X(ho["u"], ho["v"])
            nid = B.node(*c)
            self.xyz[nid] = c
            rw = max(data["dw"] / 2, ho["r"] * 1.0001)
            k = int(np.argmax(np.abs(p.n)))
            normal_only = contact_edge and abs(p.n[k]) > 1 - 1e-9
            edge = ho["edge"]
            zone = [q for lay in ho["layers"] for q in lay if np.linalg.norm(self.xyz[q] - c) <= rw + 1e-9]
            if (washer or self.washer) == "distributing" and abs(p.n[k]) > 1 - 1e-9:
                # the head or nut presses on the washer area without stiffening it: the bolt end follows the mean
                # normal displacement of the area (a tree of two-node interpolations), and the shank moves the
                # edge of the hole in the plane of the plate
                self._mean(nid, zone, axes[k])
                inplane = tuple(a for i, a in enumerate(axes) if i != k)
                for q in edge:
                    B.coupling(nid, q, "rigid", inplane)
            else:
                for q in zone:
                    B.coupling(nid, q, "rigid", (axes[k],) if normal_only else axes + ("xx", "yy", "zz"))
            if normal_only:
                # the shank bears on the edge of the hole: compression-only springs from the bolt axis to the edge
                # nodes, along the radius (no tension, no friction), so that the hole can deform and the plate yield
                # between the holes (book 5.7.3)
                kb = 5.0 * E_STEEL * p.t
                for q in edge:
                    rad = self.xyz[q] - c
                    rad /= np.linalg.norm(rad)
                    tan = np.cross(p.n, rad)
                    dofs = dict({d: {"behaviour": "free"} for d in ("y", "z", "xx", "yy", "zz")}, x={"behaviour": "compression_only", "k": kb})
                    B.element("spring2", [nid, q], dofs=dofs, x_axis=list(rad), y_axis=list(tan))
            ends.append(nid)
        rows = []
        nseg = len(ends) - 1
        if nseg == 0:
            # a bolt to the ground (anchor, or half of a symmetric pair): tension along the plate normal pointing
            # away from the ground side
            p = plates[0]
            ax = p.n * (ground_dir or 1.0)
            y = np.cross(ax, [0, 0, 1.0]) if abs(ax[2]) < 0.9 else np.cross(ax, [1.0, 0, 0])
            y /= np.linalg.norm(y)
            conn = dict(type="bolt", F_t_Rd=data["F_t_Rd"], F_v_Rd=data["F_v_Rd"], F_v_lim=shear_rd or data["F_v_Rd"], k_t=data["k_t"] * (ground_k or 1.0), k_v=data["k_v"],
                        c1=data["c1"], c2=data["c2"])
            for key in ("F_b_Rd", "B_p_Rd"):
                if key in data:
                    conn[key] = data[key]
            if getattr(self, "_free_ground", None) is None:
                self._free_ground = B.ground_spring_property(**{d: {"behaviour": "free"} for d in ("x", "y", "z", "xx", "yy", "zz")})
            rows.append(B.element("ground_spring1", [ends[0]], self._free_ground, x_axis=list(ax), y_axis=list(y),
                                  extensions={"osmf_solver": {"connector": conn}}))
        for k in range(nseg):
            xa, xb = self.xyz[ends[k]], self.xyz[ends[k + 1]]
            ax = (xb - xa) / np.linalg.norm(xb - xa)
            y = np.cross(ax, [0, 0, 1.0]) if abs(ax[2]) < 0.9 else np.cross(ax, [1.0, 0, 0])
            y /= np.linalg.norm(y)
            conn = dict(type="bolt", F_t_Rd=data["F_t_Rd"], F_v_Rd=data["F_v_Rd"], F_v_lim=shear_rd or data["F_v_Rd"], k_t=data["k_t"] * nseg, k_v=data["k_v"],
                        c1=data["c1"], c2=data["c2"])
            for key in ("F_b_Rd", "B_p_Rd"):
                if key in data:
                    conn[key] = data[key]
            if bearing:
                conn["F_b_Rd"] = bearing
            if slip:
                conn.update(F_s_Rd=slip, F_p_C=preload)
            dofs = {d: {"behaviour": "free"} for d in ("x", "y", "z", "xx", "yy", "zz")}
            rows.append(B.element("spring2", [ends[k], ends[k + 1]], dofs=dofs, x_axis=list(ax), y_axis=list(y),
                                  extensions={"osmf_solver": {"connector": conn}}))
        self.bolts.append(dict(name=name, elements=rows, data=data, ends=ends))
        return rows

    def _mean(self, target, nodes, dof):
        """target.dof = the mean of nodes.dof, as a tree of couplings with two source nodes each (the format allows
        one or two): the force on the target is shared equally by the nodes."""
        B = self.B
        level = [(n, 1) for n in nodes]
        while len(level) > 2:
            nxt = []
            for i in range(0, len(level) - 1, 2):
                (a, na), (b, nb) = level[i], level[i + 1]
                xa = (self.xyz[a] * na + self.xyz[b] * nb) / (na + nb)
                m = B.node(*xa)
                self.xyz[m] = xa
                self._couple2(m, a, b, na / (na + nb), dof)
                nxt.append((m, na + nb))
            if len(level) % 2:
                nxt.append(level[-1])
            level = nxt
        if len(level) == 2:
            (a, na), (b, nb) = level
            self._couple2(target, a, b, na / (na + nb), dof)
        else:
            self.B.coupling(level[0][0], target, "equal", (dof,))

    def _couple2(self, target, a, b, wa, dof):
        c = {"id": self.B._id("coupling"), "type": "AnalysisCoupling", "number": len(self.B.couplings) + 1,
             "source_nodes": [{"node": a, "weight": wa}, {"node": b, "weight": 1.0 - wa}], "target_node": target,
             "coupling": "equal", "dofs": {dof: "coupled"}}
        self.B.couplings.append(c)

    def contact(self, A, Bp, friction=0.0, name="contact"):
        """Contact between the faces of two plates that lie against each other (penalty, small sliding)."""
        d = (self.xyz[next(iter(Bp.uv))] - A.O) @ A.n
        sa = "top" if d > 0 else "bottom"
        sb = "bottom" if (A.O - Bp.O) @ Bp.n < 0 else "top"
        return self.B.contact(A.elements, Bp.elements, friction=friction, name=name, slave_side=sa, master_side=sb)

    def reference(self, name, point, nodes, dofs=("x", "y", "z", "xx", "yy", "zz")):
        """A node at `point` joined rigidly to `nodes` (the end of a member): its load or support acts on them."""
        r = self.B.node(*point)
        self.xyz[r] = np.asarray(point, float)
        for n in nodes:
            self.B.coupling(r, n, "rigid", dofs)
        self.refs[name] = r
        return r

    def i_member(self, name, sec, origin, axis, up, length, h=None, steel=None, web_lines=(), flange_lines=(), axis_lines=(), h_axis=None,
                 top_holes=(), cell=None, web_holes=()):
        """An I or H section as three plates on the mid-lines of flanges and web, from `origin` (centre of the end
        section) along `axis`, web in the plane of axis and `up`. Returns (top flange, bottom flange, web).
        web_lines: values of the height coordinate (from the centre) that must be grid lines of the web;
        flange_lines: values across the flange. Along the axis the grid lines are 0 and length. top_holes: bolt holes
        (u, v, r) in the top flange, with square cells of half size `cell` (their grid lines must be in axis_lines and
        flange_lines, so that web and flange meet). web_holes: the same in the web (u along the axis, v the height
        coordinate from the centre)."""
        hh, b, tw, tf, r = section(sec) if isinstance(sec, str) else sec
        ax = np.asarray(axis, float) / np.linalg.norm(axis)
        upv = np.asarray(up, float)
        upv = upv - (upv @ ax) * ax
        upv /= np.linalg.norm(upv)
        side = np.cross(ax, upv)
        hw = hh - tf
        h = h or min(max(hh / 8, 0.010), 0.050)
        o = np.asarray(origin, float)
        top = self.plate(f"{name} top flange", o + upv * hw / 2, ax, side, [0, length], [-b / 2, b / 2], tf, h, steel,
                         vlines=[0.0, *flange_lines], ulines=axis_lines, hu=h_axis, holes=list(top_holes), cell=cell)
        bot = self.plate(f"{name} bottom flange", o - upv * hw / 2, ax, side, [0, length], [-b / 2, b / 2], tf, h, steel,
                         vlines=[0.0, *flange_lines], ulines=axis_lines, hu=h_axis)
        web = self.plate(f"{name} web", o, ax, upv, [0, length], [-hw / 2, hw / 2], tw, h, steel, vlines=list(web_lines), ulines=axis_lines, hu=h_axis,
                         holes=list(web_holes), cell=cell)
        # web to flanges: a rigid connection along the root (rolled section)
        for f, vv in ((top, hw / 2), (bot, -hw / 2)):
            for n in web.nodes_on(v=vv):
                fn = f.at(self.xyz[n])
                if fn is None:
                    raise ValueError("web and flange meshes do not meet")
                self._merge(n, fn)
        return top, bot, web

    def box_member(self, name, bb, hh, t, origin, axis, up, length, h=None, steel=None, axis_lines=(), face_lines=(), side_lines=(), h_axis=None,
                   bottom_lines=()):
        """A rectangular hollow section (width bb across `up` x `side`, height hh along `up`, wall t) as four plates on
        the mid-lines of its walls, without corner radii. Returns (top, bottom, left, right); top and bottom are
        normal to `up`. face_lines: values across the top face, bottom_lines across the bottom face; side_lines: across
        the side walls."""
        ax = np.asarray(axis, float) / np.linalg.norm(axis)
        upv = np.asarray(up, float)
        upv = upv - (upv @ ax) * ax
        upv /= np.linalg.norm(upv)
        side = np.cross(ax, upv)
        h = h or min(max(max(bb, hh) / 16, 0.005), 0.050)
        o = np.asarray(origin, float)
        H, W = (hh - t) / 2, (bb - t) / 2
        top = self.plate(f"{name} top", o + upv * H, ax, side, [0, length], [-W, W], t, h, steel, vlines=[0.0, *face_lines], ulines=axis_lines, hu=h_axis)
        bot = self.plate(f"{name} bottom", o - upv * H, ax, side, [0, length], [-W, W], t, h, steel, vlines=[0.0, *bottom_lines], ulines=axis_lines, hu=h_axis)
        left = self.plate(f"{name} left", o - side * W, ax, upv, [0, length], [-H, H], t, h, steel, vlines=[0.0, *side_lines], ulines=axis_lines, hu=h_axis)
        right = self.plate(f"{name} right", o + side * W, ax, upv, [0, length], [-H, H], t, h, steel, vlines=[0.0, *side_lines], ulines=axis_lines, hu=h_axis)
        for wall in (left, right):
            for f, vv in ((top, H), (bot, -H)):
                for n in wall.nodes_on(v=vv):
                    fn = f.at(self.xyz[n])
                    if fn is None:
                        raise ValueError("walls of the hollow section do not meet")
                    self._merge(n, fn)
        return top, bot, left, right

    def _merge(self, a, b):
        """Joins two coincident nodes of different plates rigidly (a stiff spring in all six DOFs)."""
        self.B.element("spring2", [a, b], dofs={d: {"behaviour": "fixed"} for d in ("x", "y", "z", "xx", "yy", "zz")})

    def task(self, cases, steps=20, limit=None, name="CBFEM", control=None, sequence=False, target=None, **kw):
        """A nonlinear Task to the CBFEM limit (5 % plastic strain, connector utilisation 1). control: (node, dof)
        whose displacement is stored with the load factor at every step (the path); with `target` the path is
        followed under displacement control of that DOF up to the target (the load is then a reference load)."""
        lim = {"plastic_strain": 0.05, "connector": 1.0, "tolerance": 0.02}
        lim.update(limit or {})
        if control:
            kw["path_following"] = {"method": "load", "node": control[0], "dof": control[1]}
            if target is not None:
                # displacement control to `target` at the control DOF (past a limit point of the load)
                kw["path_following"].update(method="displacement", target=target)
        solver = {"limit": lim, "line_search": True}
        if sequence:
            solver["sequence"] = True
        return self.B.task("nonlinear_static", cases, name=name, geometric=False, material=True, load_steps=steps,
                           solver=solver, convergence={"criterion": "force", "tolerance": 1e-4}, **kw)
