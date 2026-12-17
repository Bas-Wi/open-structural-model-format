"""Material nonlinearity of Beams: plasticity in fibres over the cross-section.

The elastic law of the Beam element stays as it is (its stiffness Kc on the local deformations d, with shear
deformation and taper where it has them). The fibres add what plasticity takes away:

    f = Kc d - sum over sections and fibres of B^T p a (E eps - sigma(eps))

with eps = u' - y v'' - z w'' the strain of a fibre at (y, z) from the Euler-Bernoulli kinematics of d, and
sigma the stress of a one-dimensional elastic-plastic law with linear isotropic hardening. Five Gauss-Lobatto
sections per element, so that the ends (where hinges form) are sections. Torsion and shear stay elastic.

Fibres are made for the parametric Sections rectangle, i_section and rectangular_hollow, and for geometry
Sections (parts, lines and bars, each with its own Material). Other Sections, Beams with releases, tapered
Beams, bars and cables stay elastic.

Laws per fibre, chosen from its Material:
  steel     strength.f_y (or f_p01): elastic-plastic with linear isotropic hardening; with
            extensions.osmf_solver.prestrain the steel has that strain when the Beam is undeformed (a bonded
            tendon after stressing): the prestress then acts through the fibres, not as a load;
  concrete  category concrete with strength.f_ck, in a Section with bars: no tension, and in compression the
            law named in extensions.osmf_solver.concrete_law:
              "en1992_nonlinear"   (default) EN 1992-1-1 3.1.5 with f_cm = f_ck + 8 MPa, constant after eps_cu1;
              "parabola_rectangle" EN 1992-1-1 3.1.7 with extensions.osmf_solver.f_cd (else f_ck);
              "no_tension"         linear in compression;
            concrete has no memory: it unloads along the same curve. No tension stiffening;
  other     elastic.
"""
from __future__ import annotations

import numpy as np

LOBATTO = (np.array([0.0, 0.5 - np.sqrt(21) / 14, 0.5, 0.5 + np.sqrt(21) / 14, 1.0]),
           np.array([1 / 20, 49 / 180, 32 / 90, 49 / 180, 1 / 20]))


def _rect(y0, y1, z0, z1, ny, nz):
    ys = y0 + (np.arange(ny) + 0.5) * (y1 - y0) / ny
    zs = z0 + (np.arange(nz) + 0.5) * (z1 - z0) / nz
    Y, Z = np.meshgrid(ys, zs)
    a = np.full(Y.size, (y1 - y0) / ny * (z1 - z0) / nz)
    return Y.ravel(), Z.ravel(), a


def fibres(section):
    """(y, z, area) of the fibres of a parametric Section, about its centroid; None when the shape is unknown."""
    if section.get("definition") != "parametric":
        return None
    s = section["shape"]
    k = s["kind"]
    if k == "rectangle":
        parts = [_rect(-s["b"] / 2, s["b"] / 2, -s["h"] / 2, s["h"] / 2, 12, 24)]
    elif k == "i_section":
        h, b, tw, tf = s["h"], s["b"], s["t_w"], s["t_f"]
        parts = [_rect(-b / 2, b / 2, h / 2 - tf, h / 2, 12, 4), _rect(-b / 2, b / 2, -h / 2, -h / 2 + tf, 12, 4),
                 _rect(-tw / 2, tw / 2, -h / 2 + tf, h / 2 - tf, 2, 24)]
    elif k == "rectangular_hollow":
        h, b, tw, tf = s["h"], s["b"], s["t_w"], s["t_f"]
        parts = [_rect(-b / 2, b / 2, h / 2 - tf, h / 2, 12, 3), _rect(-b / 2, b / 2, -h / 2, -h / 2 + tf, 12, 3),
                 _rect(-b / 2, -b / 2 + tw, -h / 2 + tf, h / 2 - tf, 3, 20), _rect(b / 2 - tw, b / 2, -h / 2 + tf, h / 2 - tf, 3, 20)]
    else:
        return None
    return tuple(np.concatenate([p[i] for p in parts]) for i in range(3))


def _inside(poly, Y, Z):
    ins = np.zeros(Y.shape, bool)
    n = len(poly)
    for i in range(n):
        (y0, z0), (y1, z1) = poly[i], poly[(i + 1) % n]
        if z0 == z1:
            continue
        ins ^= ((z0 > Z) != (z1 > Z)) & (Y < (y1 - y0) * (Z - z0) / (z1 - z0) + y0)
    return ins


def _area(poly):
    n = len(poly)
    return abs(sum(poly[i][0] * poly[(i + 1) % n][1] - poly[(i + 1) % n][0] * poly[i][1] for i in range(n))) / 2


def geometry_fibres(geom, ny=16, nz=48):
    """[(y, z, area, material id or None)] for the parts, lines and bars of a geometry Section, about its origin.

    A part is cut into ny x nz cells of its bounding box; the cells with their centre inside count, and their
    areas are scaled to the exact area of the part."""
    out = []
    for part in geom.get("parts", []):
        pts = np.array(part["outline"], float)
        lo, hi = pts.min(axis=0), pts.max(axis=0)
        y, z, a = _rect(lo[0], hi[0], lo[1], hi[1], ny, nz)
        m = _inside(part["outline"], y, z)
        exact = _area(part["outline"])
        for hole in part.get("holes", []):
            m &= ~_inside(hole, y, z)
            exact -= _area(hole)
        y, z, a = y[m], z[m], a[m]
        out.append((y, z, a * exact / a.sum(), part.get("material")))
    for ln in geom.get("lines", []):
        s = (np.arange(8) + 0.5) / 8
        p0, p1 = np.array(ln["start"], float), np.array(ln["end"], float)
        L = np.linalg.norm(p1 - p0)
        if L > 0:
            out.append((p0[0] + s * (p1[0] - p0[0]), p0[1] + s * (p1[1] - p0[1]), np.full(8, L * ln["thickness"] / 8), ln.get("material")))
    for b in geom.get("bars", []):
        out.append((np.array([b["position"][0]]), np.array([b["position"][1]]), np.array([b["area"]]), b["material"]))
    return out


def concrete_curve(mat, E):
    """f(e) -> (stress, tangent), both as positive numbers, for the compressive strain e >= 0."""
    ext = (mat.get("extensions") or {}).get("osmf_solver") or {}
    kind = ext.get("concrete_law", "en1992_nonlinear")
    fck = mat["strength"]["f_ck"]
    if kind == "no_tension":
        return lambda e: (E * e, np.full_like(e, E))
    if kind == "parabola_rectangle":
        from .rcsection import concrete_law
        _, ec2, _, n = concrete_law(fck)
        fc = ext.get("f_cd", fck)

        def f(e):
            r = np.clip(1 - e / ec2, 0.0, 1.0)
            return fc * (1 - r ** n), fc * n * r ** (n - 1) / ec2 * (e < ec2)
        return f
    if kind == "en1992_nonlinear":
        fcm = fck + 8e6
        f_ = fcm / 1e6
        ec1 = min(0.7 * f_ ** 0.31, 2.8) * 1e-3
        ecu1 = 3.5e-3 if fck <= 50e6 else (2.8 + 27 * ((98 - f_) / 100) ** 4) * 1e-3
        k = 1.05 * E * ec1 / fcm

        def f(e):
            eta = np.minimum(e, ecu1) / ec1
            den = 1 + (k - 2) * eta
            num = k * eta - eta * eta
            return fcm * num / den, fcm / ec1 * ((k - 2 * eta) * den - num * (k - 2)) / den ** 2 * (e < ecu1)
        return f
    raise ValueError(f"concrete_law {kind!r}")


def strain_matrix(L, s):
    """B (3, 12): [u', v'', w''] at the relative position s from the local deformations of the two ends."""
    B = np.zeros((3, 12))
    B[0, 0], B[0, 6] = -1 / L, 1 / L
    n = [(-6 + 12 * s) / L ** 2, (-4 + 6 * s) / L, (6 - 12 * s) / L ** 2, (-2 + 6 * s) / L]
    B[1, 1], B[1, 5], B[1, 7], B[1, 11] = n                      # v, rz
    B[2, 2], B[2, 4], B[2, 8], B[2, 10] = n[0], -n[1], n[2], -n[3]   # w, -ry
    return B


class FibreBeam:
    def __init__(self, beam, groups):
        """groups: [(y, z, area, E, law)] about the centroid; law = None (elastic), ("steel", fy, H, prestrain)
        or ("concrete", curve)."""
        self.b = beam
        y, z, a = (np.concatenate([g[i] for g in groups]) for i in range(3))
        self.p = np.stack([np.ones_like(y), -y, -z], axis=1)          # (f, 3)
        self.a = a
        self.E = np.concatenate([np.full(len(g[0]), g[3]) for g in groups])
        self.fy = np.full(len(a), np.inf)
        self.H = np.zeros(len(a))
        self.pre = np.zeros(len(a))
        self.concrete = []
        k = 0
        for g in groups:
            sl = slice(k, k + len(g[0]))
            k += len(g[0])
            if g[4] and g[4][0] == "steel":
                self.fy[sl], self.H[sl], self.pre[sl] = g[4][1], g[4][2], g[4][3]
            elif g[4]:
                self.concrete.append((sl, g[4][1]))
        self.L = beam.L
        self.B = [strain_matrix(self.L, s) for s in LOBATTO[0]]
        self.w = LOBATTO[1] * self.L
        self.always = bool(self.concrete) or bool(self.pre.any())

    def new(self):
        g, f = len(self.B), len(self.a)
        return dict(ep=np.zeros((g, f)), peeq=np.zeros((g, f)), eps=np.zeros((g, f)), a=np.zeros(0))

    def law(self, d, hist, tangent=True):
        """Local forces (12), tangent and new history for the local deformations d."""
        b, E, H = self.b, self.E, self.H
        fl = b.Kc @ d
        Kt = b.Kc.copy() if tangent else None
        new = dict(ep=hist["ep"].copy(), peeq=hist["peeq"].copy(), eps=np.zeros_like(hist["ep"]), a=hist["a"],
                   scale=float(np.abs(fl).max()))        # the elastic part, which the fibres largely cancel under prestress
        for g, (B, w) in enumerate(zip(self.B, self.w)):
            e = B @ d
            eps = self.p @ e
            new["eps"][g] = eps
            st = E * (eps + self.pre - hist["ep"][g])
            over = np.abs(st) - (self.fy + H * hist["peeq"][g])
            pl = over > 0
            if not pl.any() and not self.always:
                continue
            dl = np.where(pl, over / (E + H), 0.0)
            sg = np.sign(st)
            sig = st - E * dl * sg
            Et = np.where(pl, E * H / (E + H), E)
            new["ep"][g] = hist["ep"][g] + dl * sg
            new["peeq"][g] = hist["peeq"][g] + dl
            for sl, curve in self.concrete:
                c = eps[sl] <= 0
                s_, t_ = curve(np.where(c, -eps[sl], 0.0))
                sig[sl] = -s_
                Et[sl] = np.where(c, t_, 0.0)
            defect = (E * eps - sig) * self.a                           # what the law takes away
            fl = fl - w * (B.T @ (self.p.T @ defect))
            if tangent:
                Kt -= w * (B.T @ ((self.p.T * ((E - Et) * self.a)) @ self.p) @ B)
        return fl, Kt, new


def _law(mobj, E, reinforced):
    st = mobj.get("strength") or {}
    ext = (mobj.get("extensions") or {}).get("osmf_solver") or {}
    if (mobj.get("general") or {}).get("category") == "concrete":
        return ("concrete", concrete_curve(mobj, E)) if reinforced and st.get("f_ck") else None
    fy = st.get("f_y") or st.get("f_p01")
    return ("steel", fy, ext.get("hardening_modulus", 0.0), ext.get("prestrain", 0.0)) if fy else None


def make(beam, pkg):
    """A FibreBeam for a Beam that can be nonlinear in its material, else None."""
    if beam.axial_only or beam.cable or beam.released or beam.sec_j is not None:
        return None
    own = beam.prop["material"]
    from .sections import active_section
    sec = active_section(pkg.obj(beam.prop["section_i"]), getattr(pkg, "active_states", ()))
    if sec.get("definition") == "geometry":
        geom = sec["geometry"]
        cy, cz = beam.sec_i["centroid"]
        groups = []
        for y, z, a, m in geometry_fibres(geom):
            mobj = pkg.obj(m or own)
            E = mobj["properties"]["elastic_modulus"]
            groups.append((y - cy, z - cz, a, E, _law(mobj, E, bool(geom.get("bars")))))
    else:
        f = fibres(sec)
        if f is None:
            return None
        mobj = pkg.obj(own)
        groups = [(*f, beam.mat["elastic_modulus"], _law(mobj, beam.mat["elastic_modulus"], False))]
    if not any(g[4] for g in groups):
        return None
    return FibreBeam(beam, groups)
