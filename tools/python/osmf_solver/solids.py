"""Solid elements: tet4, tet10, hex8 (with incompatible modes), hex20, wedge6, wedge15, pyramid5."""
from __future__ import annotations

import numpy as np

from . import continuum
from .shapes import face_shape, shape

FK = ("fx", "fy", "fz")


def iso_D(E, nu):
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    D = np.zeros((6, 6))
    D[:3, :3] = lam
    D[np.arange(3), np.arange(3)] += 2 * mu
    D[np.arange(3, 6), np.arange(3, 6)] = mu
    return D


def B_from(dNdx):
    """Strain matrix (6, 3 nn) from dN/dx (3, nn); strains ex ey ez gxy gyz gzx."""
    nn = dNdx.shape[1]
    B = np.zeros((6, 3 * nn))
    B[0, 0::3] = dNdx[0]
    B[1, 1::3] = dNdx[1]
    B[2, 2::3] = dNdx[2]
    B[3, 0::3], B[3, 1::3] = dNdx[1], dNdx[0]
    B[4, 1::3], B[4, 2::3] = dNdx[2], dNdx[1]
    B[5, 0::3], B[5, 2::3] = dNdx[2], dNdx[0]
    return B


def stress_components(s):
    """(…, 6) stresses -> (…, 11): sx sy sz txy tyz tzx s1 s2 s3 von_mises tmax."""
    s = np.asarray(s)
    T = np.zeros(s.shape[:-1] + (3, 3))
    T[..., 0, 0], T[..., 1, 1], T[..., 2, 2] = s[..., 0], s[..., 1], s[..., 2]
    T[..., 0, 1] = T[..., 1, 0] = s[..., 3]
    T[..., 1, 2] = T[..., 2, 1] = s[..., 4]
    T[..., 0, 2] = T[..., 2, 0] = s[..., 5]
    p = np.linalg.eigvalsh(T)[..., ::-1]
    vm = np.sqrt(0.5 * ((s[..., 0] - s[..., 1]) ** 2 + (s[..., 1] - s[..., 2]) ** 2 + (s[..., 2] - s[..., 0]) ** 2)
                 + 3 * (s[..., 3] ** 2 + s[..., 4] ** 2 + s[..., 5] ** 2))
    return np.concatenate([s, p, vm[..., None], (0.5 * (p[..., 0] - p[..., 2]))[..., None]], axis=-1)


def plastic_law(fy, ext, mat):
    """The plasticity of a Material: f_y with a linear hardening modulus or a hardening curve (true stress against
    equivalent plastic strain), small or finite strains, and a fracture criterion for the damage index."""
    pl = dict(f_y=fy, hardening=ext.get("hardening_modulus", 0.0))
    curve = ext.get("hardening_curve")
    if curve:
        c = np.asarray(curve, float)
        if c[0, 0] > 0:
            c = np.vstack([[0.0, fy], c])
        pl["curve"] = (c[:, 0], c[:, 1])
    pl["finite"] = bool(ext.get("finite_strain", False))
    if ext.get("fracture"):
        pl["fracture"] = dict(ext["fracture"])
    return pl


def flow_stress(pl, p):
    """Yield stress and its slope at equivalent plastic strain p; a curve is extended with its last slope."""
    if "curve" not in pl:
        return pl["f_y"] + pl["hardening"] * p, np.full_like(p, pl["hardening"])
    x, y = pl["curve"]
    if len(x) == 1:
        return np.full_like(p, y[0]), np.zeros_like(p)
    k = np.clip(np.searchsorted(x, p, side="right") - 1, 0, len(x) - 2)
    slope = (y[k + 1] - y[k]) / (x[k + 1] - x[k])
    return y[k] + slope * (p - x[k]), slope


def fracture_strain(fr, eta):
    """Equivalent plastic strain at fracture against stress triaxiality: Rice-Tracey (void growth) or
    Bao-Wierzbicki."""
    kind = fr.get("criterion", "rice_tracey")
    if kind == "rice_tracey":
        return fr.get("alpha", 2.0) * np.exp(fr.get("beta", -1.5) * eta)
    if kind == "bao_wierzbicki":
        C1, C2, e0 = fr["C1"], fr["C2"], fr.get("eta0", 1.0 / 3.0)
        out = np.full_like(eta, np.inf)
        a = (eta >= -1.0 / 3.0) & (eta < 0)
        out[a] = C1 / (3 * eta[a] + 1 + 1e-300)
        b = (eta >= 0) & (eta < e0)
        out[b] = (C2 - C1) * (eta[b] / e0) ** 2 + C1
        c = eta >= e0
        out[c] = C2 / (eta[c] / e0)
        return out
    raise ValueError(f"unknown fracture criterion {kind}")


def radial_return(st, ep, peeq, G, pl):
    """Von Mises return map with isotropic hardening (linear or a curve) on trial stresses st (g, 6) (tensor
    shear components) and plastic strains ep (engineering shear).  Returns stress, plastic strain, equivalent
    plastic strain, the plastic multiplier, the hardening slope and the trial deviator norm."""
    st = st.copy()
    p = st[:, :3].mean(axis=1)
    s = st.copy()
    s[:, :3] -= p[:, None]
    q = np.sqrt(1.5 * ((s[:, :3] ** 2).sum(axis=1) + 2 * (s[:, 3:] ** 2).sum(axis=1)))
    sy, H = flow_stress(pl, peeq)
    f = q - sy
    dg = np.zeros(len(st))
    act = f > 1e-12 * pl["f_y"]
    ep, peeq = ep.copy(), peeq.copy()
    if act.any():
        qa, pa = q[act], peeq[act]
        d = np.zeros(act.sum())
        for _ in range(50):
            sy_, H_ = flow_stress(pl, pa + d)
            r = qa - 3 * G * d - sy_
            dd = r / (3 * G + H_)
            d = np.maximum(d + dd, 0.0)
            if np.all(np.abs(dd) <= 1e-13 * (1 + d)):
                break
        dg[act] = d
        H[act] = flow_stress(pl, pa + d)[1]
        sa = s[act]
        st[act] -= (3 * G * d / qa)[:, None] * sa
        flow = 1.5 * sa / qa[:, None]
        flow[:, 3:] *= 2
        ep[act] += d[:, None] * flow
        peeq[act] += d
    return st, ep, peeq, dg, H, q, act, s


def _sym(v, shear=1.0):
    """Voigt (g, 6) -> (g, 3, 3); shear components divided by `shear` (2 for engineering strains)."""
    T = np.zeros(v.shape[:-1] + (3, 3))
    T[..., 0, 0], T[..., 1, 1], T[..., 2, 2] = v[..., 0], v[..., 1], v[..., 2]
    T[..., 0, 1] = T[..., 1, 0] = v[..., 3] / shear
    T[..., 1, 2] = T[..., 2, 1] = v[..., 4] / shear
    T[..., 0, 2] = T[..., 2, 0] = v[..., 5] / shear
    return T


def _voigt(T, shear=1.0):
    return np.stack([T[..., 0, 0], T[..., 1, 1], T[..., 2, 2], shear * T[..., 0, 1], shear * T[..., 1, 2], shear * T[..., 0, 2]], axis=-1)


def log_plastic(E, ep, peeq, D, pl):
    """Plasticity in logarithmic strain space (Miehe, Apel and Lambrecht 2002): the Green-Lagrange strains E
    (g, 6, engineering shear) give the Hencky strain 1/2 ln C; elasticity and the return map act on it as for
    small strains; the stress T conjugate to it is pulled back to the second Piola-Kirchhoff stress.  For an
    isotropic material T is the rotated Kirchhoff stress.  Returns S, T, plastic strain, equivalent plastic strain."""
    C = np.eye(3) + 2 * _sym(E, 2.0)
    lam, Q = np.linalg.eigh(C)
    lam = np.maximum(lam, 1e-12)
    h = 0.5 * np.log(lam)
    El = _voigt(np.einsum("gia,ga,gja->gij", Q, h, Q), 2.0)
    T, ep, peeq, *_ = radial_return((El - ep) @ D.T, ep, peeq, D[3, 3], pl)
    Tt = np.einsum("gia,gij,gjb->gab", Q, _sym(T), Q)
    la, lb = lam[:, :, None], lam[:, None, :]
    ha, hb = h[:, :, None], h[:, None, :]
    close = np.abs(la - lb) <= 1e-8 * (la + lb)
    theta = np.where(close, 1.0 / (la + lb), (ha - hb) / np.where(close, 1.0, la - lb))
    S = _voigt(np.einsum("gia,gab,gjb->gij", Q, 2 * theta * Tt, Q))
    return S, T, ep, peeq


class Solid:
    kind = "solid"
    incompatible = True      # hex8 only

    def __init__(self, sys, row, k):
        pkg, am = sys.pkg, sys.am
        self.row, self.index = row, k
        form = ((sys.pkg.obj(row["property"]).get("extensions") or {}).get("osmf_solver") or {}).get("solid_formulation", "standard")
        if form == "reduced_integration" and row["shape"] != "hex20":
            sys.warn(f"solid_formulation reduced_integration applies to hex20 only; {row['shape']} is integrated fully")
        self.sh = sh = shape("hex20r" if form == "reduced_integration" and row["shape"] == "hex20" else row["shape"])
        self.nodes = [am.node_index[u] for u in row["nodes"]]
        self.X = X = sys.xyz[self.nodes]
        prop = pkg.obj(row["property"])
        mobj = pkg.obj(prop["material"])
        mat = mobj["properties"]
        fy = (mobj.get("strength") or {}).get("f_y")
        ext = (mobj.get("extensions") or {}).get("osmf_solver") or {}
        self.plastic = None if fy is None else plastic_law(fy, ext, mat)
        if mat.get("orthotropic") or row.get("material_axes"):
            sys.warn("orthotropic Materials on Solids are not supported; the isotropic constants are used")
        self.mat = mat
        self.rho = mat.get("density", 0.0)
        self.mass_factor = prop.get("mass_factor", 1.0)
        self.alpha = mat.get("thermal_expansion", 0.0)
        self.D = iso_D(mat["elastic_modulus"], mat["poisson_ratio"]) * prop.get("stiffness_factor", 1.0)
        self.dofs = np.concatenate([6 * n + np.arange(3) for n in self.nodes])
        J = sh.dNg @ X                                  # (g, 3, 3)
        self.detw = np.abs(np.linalg.det(J)) * sh.gw
        self.dNdx = np.linalg.solve(J, sh.dNg)          # (g, 3, nn)
        self.Bg = np.array([B_from(d) for d in self.dNdx])
        self.Bn = np.array([B_from(d) for d in np.linalg.solve(sh.dNn @ X, sh.dNn)])
        self.volume = self.detw.sum()
        self.Kuu = np.einsum("gik,ij,gjl,g->kl", self.Bg, self.D, self.Bg, self.detw)
        self.enh = None
        if sh.name == "hex8" and self.incompatible:
            # Wilson-Taylor incompatible modes: bubbles 1 - xi_i^2, derivatives with the Jacobian at the centre
            J0 = shape("hex8").dN(np.zeros((1, 3)))[0] @ X
            d0 = abs(np.linalg.det(J0))
            J0i = np.linalg.inv(J0)

            def G_at(xi, detj):
                dP = np.zeros((3, 3))                    # d(bubble_m)/d(xi_d) -> [d, m]
                for m in range(3):
                    dP[m, m] = -2 * xi[m]
                dPx = (J0i @ dP) * (d0 / detj)
                G = np.zeros((6, 9))
                for m in range(3):
                    G[:, 3 * m:3 * m + 3] = B_from(dPx[:, m:m + 1])
                return G
            detg = np.abs(np.linalg.det(J))
            self.Gg = np.array([G_at(x, dj) for x, dj in zip(sh.gp, detg)])
            detn = np.abs(np.linalg.det(sh.dNn @ X))
            self.Gn = np.array([G_at(x, dj) for x, dj in zip(sh.nat, detn)])
            Kaa = np.einsum("gik,ij,gjl,g->kl", self.Gg, self.D, self.Gg, self.detw)
            Kau = np.einsum("gik,ij,gjl,g->kl", self.Gg, self.D, self.Bg, self.detw)
            self.Kaa_inv = np.linalg.inv(Kaa)
            self.Kau = Kau
            self.enh = True
        self.feq = {}       # loadcase -> (3 nn)
        self.feq_strain = {}  # the part of feq that comes from imposed strains
        self.eps0g = {}     # loadcase -> (g, 6)
        self.eps0n = {}     # loadcase -> (nn, 6)

    def Ke(self):
        if self.enh:
            return self.Kuu - self.Kau.T @ self.Kaa_inv @ self.Kau
        return self.Kuu

    def Kg(self, u, factors):
        return None

    # ----------------------------------------------------------------- loads
    def _add(self, lc, f):
        self.feq[lc] = self.feq.get(lc, 0) + f

    def add_body(self, lc, b, self_weight=False):
        b = np.asarray(b, float) * (self.rho if self_weight else 1.0)
        if not np.any(b):
            return
        self._add(lc, np.einsum("gn,g,i->ni", self.sh.Ng, self.detw, b).ravel())

    def _add_strain(self, lc, eg, en):
        self.eps0g[lc] = self.eps0g.get(lc, 0) + eg
        self.eps0n[lc] = self.eps0n.get(lc, 0) + en
        f = np.einsum("gik,ij,gj,g->k", self.Bg, self.D, eg, self.detw)
        if self.enh:
            fa = np.einsum("gik,ij,gj,g->k", self.Gg, self.D, eg, self.detw)
            f = f - self.Kau.T @ self.Kaa_inv @ fa
            self._fa = getattr(self, "_fa", {})
            self._fa[lc] = self._fa.get(lc, 0) + fa
        self._add(lc, f)
        self.feq_strain[lc] = self.feq_strain.get(lc, 0) + f

    def add_load(self, ld, lc, sys):
        t = ld["type"]
        sh = self.sh
        if t == "SolidBodyLoad":
            self.add_body(lc, [ld["values"].get(k, 0.0) for k in FK])
        elif t == "SolidSurfaceLoad":
            fn = sh.face_nodes(ld["face"])
            fs = face_shape(len(fn))
            Xf = self.X[fn]
            nc = fs.corners
            dist = ld.get("distribution", "uniform")
            if dist == "uniform":
                tc = np.tile([ld["values"].get(k, 0.0) for k in FK], (nc, 1))
            elif dist == "corners":
                tc = np.array([[v.get(k, 0.0) for k in FK] for v in ld["corner_values"]])
            else:
                sys.warn("SolidSurfaceLoad with a field is not supported; skipped")
                return
            lin = face_shape(nc)
            f = np.zeros((len(fn), 3))
            for xi, w in zip(fs.gp, fs.gw):
                N = fs.N(xi)[0]
                dN = fs.dN(xi)[0]
                a = np.cross(dN[0] @ Xf, dN[1] @ Xf)
                dA = np.linalg.norm(a)
                tr = lin.N(xi)[0] @ tc
                if ld.get("area", "true") == "projected":
                    tr = tr * np.abs(a / dA)
                f += w * dA * np.outer(N, tr)
            full = np.zeros((sh.nn, 3))
            full[fn] = f
            self._add(lc, full.ravel())
        elif t in ("SolidThermalLoad", "SolidStrainLoad"):
            v = ld["values"]
            if t == "SolidThermalLoad":
                def e(x):
                    dt = v.get("dt", 0.0) + v.get("dt_x", 0.0) * x[0] + v.get("dt_y", 0.0) * x[1] + v.get("dt_z", 0.0) * x[2]
                    return np.array([1, 1, 1, 0, 0, 0.0]) * self.alpha * dt
            else:
                e0 = np.array([v.get(k, 0.0) for k in ("ex", "ey", "ez", "gxy", "gyz", "gzx")])
                e = lambda x: e0
            self._add_strain(lc, np.array([e(x) for x in sh.Ng @ self.X]), np.array([e(x) for x in self.X]))
        else:
            sys.warn(f"Load type {t} is not supported and is skipped")

    def add_feq(self, P, factors, strain=True):
        for lc, f in factors.items():
            if lc in self.feq:
                np.add.at(P, self.dofs, f * self.feq[lc])
            if not strain and lc in self.feq_strain:
                np.add.at(P, self.dofs, -f * self.feq_strain[lc])

    def add_mass(self, m):
        mt = self.rho * self.volume * self.mass_factor
        if not mt:
            return
        d = np.einsum("gn,gn,g->n", self.sh.Ng, self.sh.Ng, self.detw)    # HRZ lumping
        d = d / d.sum() * mt
        for n, v in zip(self.nodes, d):
            m[6 * n:6 * n + 3] += v

    def Me(self):
        """Consistent mass matrix on the translational DOFs."""
        m = np.einsum("ga,gb,g->ab", self.sh.Ng, self.sh.Ng, self.detw) * self.rho * self.mass_factor
        return np.kron(m, np.eye(3))

    # --------------------------------------------------------------- results
    def results(self, u, factors):
        ue = u[self.dofs]
        eps = self.Bn @ ue
        if self.enh:
            fa = sum((f * self._fa[lc] for lc, f in factors.items() if lc in getattr(self, "_fa", {})), np.zeros(9))
            a = self.Kaa_inv @ (fa - self.Kau @ ue)
            eps = eps + self.Gn @ a
        e0 = sum((f * self.eps0n[lc] for lc, f in factors.items() if lc in self.eps0n), np.zeros_like(eps))
        sig = (eps - e0) @ self.D.T
        nc = self.sh.corners
        meta = dict(coordinate_system="global", location_type="element_node")
        return {
            "solid_stress": (stress_components(sig), dict(meta, components="sx sy sz txy tyz tzx s1 s2 s3 von_mises tmax", units=" ".join(["Pa"] * 11))),
            "solid_strain": (eps, dict(meta, components="ex ey ez gxy gyz gzx", units="- - - - - -")),
        }

    # ------------------------------------------------------------- nonlinear
    def nl_new(self):
        """History of the integration points: plastic strain, equivalent plastic strain, enhanced modes."""
        g = len(self.detw)
        return dict(ep=np.zeros((g, 6)), peeq=np.zeros(g), a=np.zeros(9), dmg=np.zeros(g), eta=np.zeros(g))

    def _plastic(self, e, hist, pl):
        """Von Mises plasticity with isotropic hardening (linear or a curve), radial return. e: (g, 6) total minus
        imposed strain.  Returns stress (g, 6), consistent tangent (g, 6, 6), plastic strain, equivalent plastic strain."""
        D = self.D
        G = D[3, 3]
        st, ep, peeq, dg, H, q, act, s = radial_return((e - hist["ep"]) @ D.T, hist["ep"], hist["peeq"], G, pl)
        Dt = np.tile(D, (len(e), 1, 1))
        if act.any():
            qa, sa, d, Ha = q[act], s[act], dg[act], H[act]
            nrm = sa / np.sqrt((sa[:, :3] ** 2).sum(axis=1) + 2 * (sa[:, 3:] ** 2).sum(axis=1))[:, None]
            Id = np.diag([1, 1, 1, 0.5, 0.5, 0.5]) - np.outer([1, 1, 1, 0, 0, 0], [1, 1, 1, 0, 0, 0]) / 3
            Dt[act] = (D[None] - (2 * G * 3 * G * d / qa)[:, None, None] * Id[None]
                       + (6 * G * G * (d / qa - 1 / (3 * G + Ha)))[:, None, None] * np.einsum("gi,gj->gij", nrm, nrm))
        return st, Dt, ep, peeq

    def _finite(self, E, hist, pl, tangent=True):
        """Finite-strain plasticity: S and its tangent dS/dE by forward differences (Green-Lagrange strains)."""
        g = len(E)
        S, T, ep, peeq = log_plastic(E, hist["ep"], hist["peeq"], self.D, pl)
        if not tangent:
            return S, None, ep, peeq, T
        hstep = 1e-7
        Ep = np.repeat(E[None], 6, axis=0) + hstep * np.eye(6)[:, None, :]
        Sp, *_ = log_plastic(Ep.reshape(6 * g, 6), np.tile(hist["ep"], (6, 1)), np.tile(hist["peeq"], 6), self.D, pl)
        Dt = ((Sp.reshape(6, g, 6) - S[None]) / hstep).transpose(1, 2, 0)
        return S, Dt, ep, peeq, T

    def _damage(self, sig, peeq, hist, pl):
        """Stress triaxiality and the damage index sum(d peeq / eps_f(eta)) (backward Euler)."""
        p = sig[:, :3].mean(axis=1)
        s = sig.copy()
        s[:, :3] -= p[:, None]
        q = np.sqrt(1.5 * ((s[:, :3] ** 2).sum(axis=1) + 2 * (s[:, 3:] ** 2).sum(axis=1)))
        eta = np.clip(np.where(q > 1e-9 * pl["f_y"], p / np.maximum(q, 1e-300), 0.0), -10.0, 10.0)
        dmg = hist.get("dmg", np.zeros(len(peeq)))
        if "fracture" in pl:
            dp = peeq - hist["peeq"]
            dmg = dmg + np.where(dp > 0, dp / fracture_strain(pl["fracture"], eta), 0.0)
        return eta, dmg

    def nl_state(self, ue, factors, geometric, pl, hist, tangent=True):
        """Internal force and tangent at node displacements ue (nn, 3): total Lagrangian with Green-Lagrange
        strains and second Piola-Kirchhoff stresses when `geometric`, small strains otherwise.
        Returns f (3 nn), K, and the trial history (with the stresses at the integration points)."""
        dN = self.dNdx                                               # (g, 3, nn)
        g, nn = dN.shape[0], dN.shape[2]
        if geometric:
            F = np.eye(3) + np.einsum("ak,gja->gkj", ue, dN)
            cr = np.einsum("gki,gja->gijak", F, dN)                  # F[k,i] dN[j,a]
            B = np.stack([cr[:, 0, 0], cr[:, 1, 1], cr[:, 2, 2], cr[:, 0, 1] + cr[:, 1, 0],
                          cr[:, 1, 2] + cr[:, 2, 1], cr[:, 0, 2] + cr[:, 2, 0]], axis=1).reshape(g, 6, 3 * nn)
            C = np.einsum("gki,gkj->gij", F, F)
            e = np.stack([0.5 * (C[:, 0, 0] - 1), 0.5 * (C[:, 1, 1] - 1), 0.5 * (C[:, 2, 2] - 1), C[:, 0, 1], C[:, 1, 2], C[:, 0, 2]], axis=1)
        else:
            F = None
            B = self.Bg
            e = B @ ue.ravel()
        e0 = sum((f * self.eps0g[lc] for lc, f in factors.items() if lc in self.eps0g), 0.0)
        e = e - e0
        a = hist["a"].copy()
        for _ in range(20 if self.enh else 1):
            et = e + self.Gg @ a if self.enh else e
            if pl and pl.get("finite") and geometric:
                S, Dt, ep, peeq, T = self._finite(et, hist, pl, tangent or self.enh)
            elif pl:
                S, Dt, ep, peeq = self._plastic(et, hist, pl)
                T = S
            else:
                S, Dt, ep, peeq = et @ self.D.T, None, hist["ep"], hist["peeq"]
            if not self.enh:
                break
            h = np.einsum("gik,gi,g->k", self.Gg, S, self.detw)
            Dg = self.D[None] if Dt is None else Dt
            Kaa = np.einsum("gik,gij,gjl,g->kl", self.Gg, Dg, self.Gg, self.detw)
            if np.linalg.norm(h) <= 1e-10 * max(np.linalg.norm(np.einsum("gik,gi,g->gk", self.Gg, S, self.detw), axis=1).sum(), 1e-300):
                break
            a = a - np.linalg.solve(Kaa, h)
        f = np.einsum("gik,gi,g->k", B, S, self.detw)
        new = dict(ep=ep, peeq=peeq, a=a, S=S, F=F, e=et)
        if pl:
            new["eta"], new["dmg"] = self._damage(T, peeq, hist, pl)
        if not tangent:
            return f, None, new
        Dg = np.broadcast_to(self.D, (g, 6, 6)) if Dt is None else Dt
        DB = (Dg * self.detw[:, None, None]) @ B
        K = np.tensordot(B, DB, axes=([0, 1], [0, 1]))
        if self.enh:
            Kau = np.tensordot(self.Gg, DB, axes=([0, 1], [0, 1]))
            Kua = np.tensordot(B, (Dg * self.detw[:, None, None]) @ self.Gg, axes=([0, 1], [0, 1]))
            K = K - Kua @ np.linalg.solve(Kaa, Kau)
        if geometric:
            Sm = np.zeros((g, 3, 3))
            Sm[:, 0, 0], Sm[:, 1, 1], Sm[:, 2, 2] = S[:, 0], S[:, 1], S[:, 2]
            Sm[:, 0, 1] = Sm[:, 1, 0] = S[:, 3]
            Sm[:, 1, 2] = Sm[:, 2, 1] = S[:, 4]
            Sm[:, 0, 2] = Sm[:, 2, 0] = S[:, 5]
            kab = np.einsum("gia,gij,gjb,g->ab", dN, Sm, dN, self.detw)
            K = K + np.kron(kab, np.eye(3))
        return f, K, new

    def nl_results(self, new):
        """Cauchy stresses and strains at the element nodes, extrapolated from the integration points."""
        S, F = new["S"], new["F"]
        if F is not None:
            Sm = np.zeros((len(S), 3, 3))
            Sm[:, 0, 0], Sm[:, 1, 1], Sm[:, 2, 2] = S[:, 0], S[:, 1], S[:, 2]
            Sm[:, 0, 1] = Sm[:, 1, 0] = S[:, 3]
            Sm[:, 1, 2] = Sm[:, 2, 1] = S[:, 4]
            Sm[:, 0, 2] = Sm[:, 2, 0] = S[:, 5]
            c = np.einsum("gik,gkl,gjl->gij", F, Sm, F) / np.linalg.det(F)[:, None, None]
            S = np.stack([c[:, 0, 0], c[:, 1, 1], c[:, 2, 2], c[:, 0, 1], c[:, 1, 2], c[:, 0, 2]], axis=1)
        sh = self.sh
        if len(S) < 4:
            ex = np.full((sh.nn, len(S)), 1.0 / len(S))
        else:
            A = np.hstack([np.ones((len(S), 1)), sh.gp])
            An = np.hstack([np.ones((sh.nn, 1)), sh.nat])
            ex = An @ np.linalg.pinv(A)
        meta = dict(coordinate_system="global", location_type="element_node")
        return {
            "solid_stress": (stress_components(ex @ S), dict(meta, components="sx sy sz txy tyz tzx s1 s2 s3 von_mises tmax", units=" ".join(["Pa"] * 11))),
            "solid_strain": (ex @ new["e"], dict(meta, components="ex ey ez gxy gyz gzx", units="- - - - - -")),
            "solid_plastic_strain": (np.concatenate([ex @ new["ep"], (ex @ new["peeq"])[:, None]], axis=1),
                                     dict(meta, components="ex ey ez gxy gyz gzx equivalent", units="- - - - - - -")),
            **({"solid_damage": (np.stack([ex @ new["eta"], ex @ new["dmg"]], axis=1),
                                 dict(meta, components="triaxiality damage", units="- -"))}
               if self.plastic and "fracture" in self.plastic and "dmg" in new else {}),
        }


FBAR_SHAPES = ("hex8", "wedge6")     # linear shapes that lock at large plastic strains: F-bar


class SolidBatch:
    """Solids of one shape, one Material law and one elastic matrix, evaluated together (the same arithmetic as
    Solid.nl_state, vectorized over the elements)."""

    def __init__(self, cs):
        self.cs = cs
        self.dN = np.stack([c.dNdx for c in cs])                    # (m, g, 3, nn)
        self.detw = np.stack([c.detw for c in cs])                  # (m, g)
        self.Bg = np.stack([c.Bg for c in cs])
        self.enh = bool(cs[0].enh)
        self.Gg = np.stack([c.Gg for c in cs]) if self.enh else None
        self.dofs = np.stack([c.dofs for c in cs])
        self.nodes = np.stack([c.nodes for c in cs])
        self._e0 = {}
        sh = cs[0].sh
        xc = (sh.gw[:, None] * sh.gp).sum(axis=0) / sh.gw.sum()
        d0 = sh.dN(xc[None])[0]                                      # (3, nn)
        self.dN0 = np.stack([np.linalg.solve(d0 @ c.X, d0) for c in cs])

    def _fbar(self, U, H, pl, D):
        """F-bar (de Souza Neto et al. 1996) in the total Lagrangian form: the volume change of the element centre
        at every point, Hencky plasticity on F-bar, and the forces with the Kirchhoff stress pulled back by F."""
        dN, detw = self.dN, self.detw
        m, g, _, nn = dN.shape
        F = np.eye(3) + np.swapaxes(dN @ U[:, None], -1, -2)
        F0 = np.eye(3) + np.swapaxes(self.dN0 @ U, -1, -2)
        J, J0 = np.linalg.det(F), np.linalg.det(F0)
        if (J <= 0).any() or (J0 <= 0).any():
            bad = np.nonzero((J <= 0).any(axis=1) | (J0 <= 0))[0]
            raise FloatingPointError(f"{len(bad)} element(s) turned inside out, the first at "
                                     f"{np.round(self.cs[bad[0]].X.mean(axis=0) * 1e3, 2).tolist()} mm")
        Fb = (J0[:, None] / J)[..., None, None] ** (1.0 / 3.0) * F
        Cb = np.swapaxes(Fb, -1, -2) @ Fb
        Eb = np.stack([0.5 * (Cb[..., 0, 0] - 1), 0.5 * (Cb[..., 1, 1] - 1), 0.5 * (Cb[..., 2, 2] - 1), Cb[..., 0, 1], Cb[..., 1, 2], Cb[..., 0, 2]], axis=-1)
        Sb, T, ep, peeq = log_plastic(Eb.reshape(m * g, 6), H["ep"], H["peeq"], D, pl)
        tau = Fb @ _sym(Sb.reshape(m, g, 6)) @ np.swapaxes(Fb, -1, -2)
        Fi = np.linalg.inv(F)
        St = _voigt(Fi @ tau @ np.swapaxes(Fi, -1, -2))
        cr = np.einsum("mgki,mgja->mgijak", F, dN)
        B = np.stack([cr[:, :, 0, 0], cr[:, :, 1, 1], cr[:, :, 2, 2], cr[:, :, 0, 1] + cr[:, :, 1, 0],
                      cr[:, :, 1, 2] + cr[:, :, 2, 1], cr[:, :, 0, 2] + cr[:, :, 2, 0]], axis=2).reshape(m, g, 6, 3 * nn)
        f = (np.swapaxes(B, -1, -2) @ (St * detw[..., None])[..., None])[..., 0].sum(axis=1)
        return f, dict(F=F, S=St, e=Eb, ep=ep, peeq=peeq, T=T)

    def state_fbar(self, U, pl, hists, tangent):
        c0 = self.cs[0]
        m, g = self.detw.shape
        nn = U.shape[1]
        Hs = {k: np.stack([h[k] for h in hists]) for k in ("ep", "peeq", "dmg")}
        H = dict(ep=Hs["ep"].reshape(m * g, 6), peeq=Hs["peeq"].reshape(m * g), dmg=Hs["dmg"].reshape(m * g))
        f, st = self._fbar(U, H, pl, c0.D)
        eta, dmg = c0._damage(st["T"], st["peeq"], H, pl)
        news = [dict(ep=st["ep"].reshape(m, g, 6)[k], peeq=st["peeq"].reshape(m, g)[k], a=np.zeros(9), S=st["S"][k], F=st["F"][k],
                     e=st["e"][k], eta=eta.reshape(m, g)[k], dmg=dmg.reshape(m, g)[k]) for k in range(m)]
        if not tangent:
            return f, None, news
        size = np.abs(c0.X - c0.X.mean(axis=0)).max()
        h = 1e-7 * max(size, 1e-6)
        K = np.zeros((m, 3 * nn, 3 * nn))
        for a in range(nn):
            for i in range(3):
                Up = U.copy()
                Up[:, a, i] += h
                fp, _ = self._fbar(Up, H, pl, c0.D)
                K[:, :, 3 * a + i] = (fp - f) / h
        return f, K, news

    def _e0_any(self, factors):
        return [self.e0(factors).any()]

    def e0(self, factors):
        m, g = self.detw.shape
        out = np.zeros((m, g, 6))
        for lc, f in factors.items():
            if lc not in self._e0:
                arr = np.zeros((m, g, 6))
                for k, c in enumerate(self.cs):
                    if lc in c.eps0g:
                        arr[k] = c.eps0g[lc]
                self._e0[lc] = arr if arr.any() else None
            if self._e0[lc] is not None:
                out += f * self._e0[lc]
        return out

    def state(self, U, factors, geometric, pl, hists, tangent=True):
        """U: (m, nn, 3).  Returns f (m, 3 nn), K (m, 3 nn, 3 nn) or None, and the trial histories."""
        c0 = self.cs[0]
        if pl and pl.get("finite") and geometric and c0.sh.name in FBAR_SHAPES and not any(self._e0_any(factors)):
            return self.state_fbar(U, pl, hists, tangent)
        dN, detw = self.dN, self.detw
        m, g, _, nn = dN.shape
        H = {k: np.stack([h[k] for h in hists]) for k in ("ep", "peeq", "a", "dmg")}
        flat = lambda v: v.reshape((m * g,) + v.shape[2:])
        hflat = dict(ep=flat(H["ep"]), peeq=flat(H["peeq"]), dmg=flat(H["dmg"]))
        if geometric:
            F = np.eye(3) + np.swapaxes(dN @ U[:, None], -1, -2)
            if (np.linalg.det(F) <= 0.0).any():
                raise FloatingPointError("an element is turned inside out")
            cr = np.einsum("mgki,mgja->mgijak", F, dN)
            B = np.stack([cr[:, :, 0, 0], cr[:, :, 1, 1], cr[:, :, 2, 2], cr[:, :, 0, 1] + cr[:, :, 1, 0],
                          cr[:, :, 1, 2] + cr[:, :, 2, 1], cr[:, :, 0, 2] + cr[:, :, 2, 0]], axis=2).reshape(m, g, 6, 3 * nn)
            C = np.swapaxes(F, -1, -2) @ F
            e = np.stack([0.5 * (C[..., 0, 0] - 1), 0.5 * (C[..., 1, 1] - 1), 0.5 * (C[..., 2, 2] - 1), C[..., 0, 1], C[..., 1, 2], C[..., 0, 2]], axis=-1)
        else:
            F = None
            B = self.Bg
            e = (B @ U.reshape(m, 1, -1, 1))[..., 0]
        e = e - self.e0(factors)
        a = H["a"].copy()
        Kaa = None
        Dt_fin = None
        for _ in range(20 if self.enh else 1):
            et = e + (self.Gg @ a[:, None, :, None])[..., 0] if self.enh else e
            if pl and pl.get("finite") and geometric:
                # the tangent by differences once per call; the enhanced modes iterate with it
                S, Dt, ep, peeq, T = c0._finite(flat(et), hflat, pl, (tangent or self.enh) and Dt_fin is None)
                Dt_fin = Dt if Dt is not None else Dt_fin
                Dt = Dt_fin
            elif pl:
                S, Dt, ep, peeq = c0._plastic(flat(et), hflat, pl)
                T = S
            else:
                S, Dt, ep, peeq = flat(et) @ c0.D.T, None, hflat["ep"], hflat["peeq"]
                T = S
            S = S.reshape(m, g, 6)
            Dg = np.broadcast_to(c0.D, (m, g, 6, 6)) if Dt is None else Dt.reshape(m, g, 6, 6)
            if not self.enh:
                break
            GT = np.swapaxes(self.Gg, -1, -2)
            hg = (GT @ (S * detw[..., None])[..., None])[..., 0]          # (m, g, 9)
            h = hg.sum(axis=1)
            Kaa = (GT @ ((Dg * detw[..., None, None]) @ self.Gg)).sum(axis=1)
            scale = np.linalg.norm(hg, axis=2).sum(axis=1)
            if np.all(np.linalg.norm(h, axis=1) <= 1e-10 * np.maximum(scale, 1e-300)):
                break
            a = a - np.linalg.solve(Kaa, h[..., None])[..., 0]
        if tangent and Dt_fin is not None and self.enh and _ > 0:
            # the tangent again at the converged enhanced modes
            Dt = c0._finite(flat(et), hflat, pl, True)[1]
            Dg = Dt.reshape(m, g, 6, 6)
            GT = np.swapaxes(self.Gg, -1, -2)
            Kaa = (GT @ ((Dg * detw[..., None, None]) @ self.Gg)).sum(axis=1)
        BT = np.swapaxes(B, -1, -2)
        f = (BT @ (S * detw[..., None])[..., None])[..., 0].sum(axis=1)
        ep, peeq = ep.reshape(m, g, 6), peeq.reshape(m, g)
        if pl:
            eta, dmg = c0._damage(T, flat(peeq), hflat, pl)
            eta, dmg = eta.reshape(m, g), dmg.reshape(m, g)
        else:
            eta, dmg = H["dmg"] * 0, H["dmg"]
        etr = et.reshape(m, g, 6)
        news = [dict(ep=ep[k], peeq=peeq[k], a=a[k], S=S[k], F=None if F is None else F[k], e=etr[k], eta=eta[k], dmg=dmg[k])
                for k in range(m)]
        if not tangent:
            return f, None, news
        Dw = Dg * detw[..., None, None]
        DB = Dw @ B
        K = (BT @ DB).sum(axis=1)
        if self.enh:
            Kau = (np.swapaxes(self.Gg, -1, -2) @ DB).sum(axis=1)
            Kua = (BT @ (Dw @ self.Gg)).sum(axis=1)
            K = K - Kua @ np.linalg.solve(Kaa, Kau)
        if geometric:
            Sm = _sym(S)
            kab = (np.swapaxes(dN, -1, -2) @ (Sm * detw[..., None, None]) @ dN).sum(axis=1)
            K = K + (kab[:, :, None, :, None] * np.eye(3)[None, None, :, None, :]).reshape(m, 3 * nn, 3 * nn)
        return f, K, news


for _n in ("tet4", "tet10", "hex8", "hex20", "wedge6", "wedge15", "pyramid5"):
    continuum.register(_n, Solid)
