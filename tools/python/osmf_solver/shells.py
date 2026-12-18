"""Flat shell elements: membrane + Reissner-Mindlin plate, in the local axes of the element.

quad4: membrane with incompatible modes, MITC4 shear.  tri3: constant strain membrane, MITC3 shear.
tri6, quad8, quad9: isoparametric, shear with reduced integration.
Local DOFs per node: u v w rx ry rz.  Rotation of the normal: beta_x = ry, beta_y = -rx.
"""
from __future__ import annotations

import math

import numpy as np

from . import continuum
from .shapes import _cube_rule, _tri_rule, shape

FK = ("fx", "fy", "fz")
COMP = "nx ny nxy mx my mxy qx qy"
UNITS = "N/m N/m N/m N.m/m N.m/m N.m/m N/m N/m"


def shell_axes(X, row, sys=None):
    """Rows x, y, z: the stored axes of the element, or the rule of shells-solids.md §3.1."""
    c = X[: len(X)]
    n = np.cross(X[1] - X[0], X[2] - X[0]) if len(X) in (3, 6) else np.cross(X[2] - X[0], X[3] - X[1])
    n = n / np.linalg.norm(n)
    if "x_axis" in row and "y_axis" in row:
        x = np.array(row["x_axis"], float)
        y = np.array(row["y_axis"], float)
        z = np.cross(x, y)
        z /= np.linalg.norm(z)
        x = x - (x @ z) * z
        x /= np.linalg.norm(x)
        return np.array([x, np.cross(z, x), z])
    ref = np.array([1.0, 0, 0])
    x = ref - (ref @ n) * n
    if np.linalg.norm(x) < 1e-6:
        ref = np.array([0, 1.0, 0])
        x = ref - (ref @ n) * n
    x /= np.linalg.norm(x)
    return np.array([x, np.cross(n, x), n])


class Shell:
    kind = "shell"

    def __init__(self, sys, row, k):
        pkg, am = sys.pkg, sys.am
        self.row, self.index = row, k
        self.sh = sh = shape(row["shape"])
        nn = self.nn = sh.nn
        self.nodes = [am.node_index[u] for u in row["nodes"]]
        self.X = X = sys.xyz[self.nodes]
        self.prop = prop = pkg.obj(row["property"])
        mobj = pkg.obj(prop["material"])
        mat = mobj["properties"]
        self.mat = mat
        fy = (mobj.get("strength") or {}).get("f_y")
        self.plastic = None
        if fy is not None and not prop.get("stiffness") and prop.get("element_type", "shell") in ("shell", "shell_no_shear") \
                and prop.get("membrane_factor", 1.0) == 1.0 and prop.get("bending_factor", 1.0) == 1.0 and not mat.get("orthotropic"):
            self.plastic = dict(f_y=fy, hardening=((mobj.get("extensions") or {}).get("osmf_solver") or {}).get("hardening_modulus", 0.0))
        E, nu = mat["elastic_modulus"], mat["poisson_ratio"]
        G = mat.get("shear_modulus") or E / (2 * (1 + nu))
        t = row.get("thickness", prop["thickness"])
        if isinstance(t, (list, tuple)):
            t = float(np.mean(t))
        self.t = t
        self.rho = mat.get("density", 0.0)
        self.alpha = mat.get("thermal_expansion", 0.0)
        self.R = R = shell_axes(X, row)
        self.Rgeo = Rg = R if abs(R[2] @ shell_axes(X, {})[2]) > 1 - 1e-9 else R
        c0 = X.mean(axis=0)
        self.xy = (X - c0) @ R[:2].T                      # local in-plane coordinates
        et = prop.get("element_type", "shell")
        mf = prop.get("membrane_factor", 1.0) * (0.0 if et == "plate" else 1.0)
        bf = prop.get("bending_factor", 1.0) * (0.0 if et == "membrane" else 1.0)
        sf = prop.get("shear_factor", 1.0) * (0.0 if et == "membrane" else 1.0) * (1.0e3 if et == "shell_no_shear" else 1.0)
        C = E / (1 - nu * nu) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
        st = prop.get("stiffness")
        if st:
            if prop.get("material_angle"):
                sys.warn("material_angle of a Plate Stiffness is not supported; the local axes are used")
            self.A = np.array(st["membrane"], float) * mf
            self.D = np.array(st["bending"], float) * bf
            self.Bc = np.array(st.get("coupling", np.zeros((3, 3))), float)
            self.S = np.array(st.get("shear", 5 / 6 * G * t * np.eye(2)), float) * sf
            ecc = prop.get("offset", 0.0)
        else:
            self.A = C * t * mf
            self.D = C * t ** 3 / 12 * bf
            self.Bc = np.zeros((3, 3))
            self.S = 5 / 6 * G * t * np.eye(2) * sf
            ecc = {"centre": 0.0, "top": -t / 2, "bottom": t / 2}[prop.get("alignment", "centre")] + prop.get("offset", 0.0)
        self.drill = 1e-3 * G * t
        # global DOFs -> local DOFs on the middle surface
        T = np.zeros((6 * nn, 6 * nn))
        Ecc = np.eye(6)
        Ecc[0, 4] = ecc          # u_mid = u + e ry
        Ecc[1, 3] = -ecc         # v_mid = v - e rx
        R6 = np.zeros((6, 6))
        R6[:3, :3] = R6[3:, 3:] = R
        for a in range(nn):
            T[6 * a:6 * a + 6, 6 * a:6 * a + 6] = Ecc @ R6
        self.T = T
        self.dofs = np.concatenate([6 * n + np.arange(6) for n in self.nodes])
        self._integrate()
        self.feq = {}
        self.eps0 = {}           # loadcase -> (eps0 (3), kappa0 (3)) uniform per element

    # ------------------------------------------------------------ kinematics
    def _jac(self, xi):
        dN = self.sh.dN(xi)[0]
        J = dN @ self.xy                                  # [[x_xi, y_xi], [x_eta, y_eta]]
        return self.sh.N(xi)[0], dN, J

    def _BmBb(self, xi):
        N, dN, J = self._jac(xi)
        d = np.linalg.solve(J, dN)                        # dN/dx, dN/dy
        nn = self.nn
        Bm = np.zeros((3, 6 * nn))
        Bb = np.zeros((3, 6 * nn))
        Bm[0, 0::6], Bm[1, 1::6] = d[0], d[1]
        Bm[2, 0::6], Bm[2, 1::6] = d[1], d[0]
        Bb[0, 4::6] = d[0]                                # kx = ry,x
        Bb[1, 3::6] = -d[1]                               # ky = -rx,y
        Bb[2, 4::6], Bb[2, 3::6] = d[1], -d[0]
        Bd = np.zeros(6 * nn)                             # rz - (v,x - u,y) / 2
        Bd[5::6] = N
        Bd[1::6] = -0.5 * d[0]
        Bd[0::6] = 0.5 * d[1]
        Gw = np.zeros((2, 3, 6 * nn))                     # gradients of u, v, w for the geometric stiffness
        for c in range(3):
            Gw[0, c, c::6], Gw[1, c, c::6] = d[0], d[1]
        return Bm, Bb, Bd, Gw, abs(np.linalg.det(J)), J, N

    def _cov_shear(self, xi):
        """Covariant shear strains [g_xi, g_eta] as rows over the local DOFs (displacement based)."""
        N, dN, J = self._jac(xi)
        nn = self.nn
        B = np.zeros((2, 6 * nn))
        for a in range(2):
            B[a, 2::6] = dN[a]
            B[a, 4::6] = J[a, 0] * N                      # x_a * beta_x, beta_x = ry
            B[a, 3::6] = -J[a, 1] * N                     # y_a * beta_y, beta_y = -rx
        return B

    def _Bs(self, xi):
        _, _, J = self._jac(xi)
        name = self.sh.name
        if name == "quad4":
            r, s = xi
            gA, gC = self._cov_shear((0.0, -1.0))[0], self._cov_shear((0.0, 1.0))[0]
            gD, gB = self._cov_shear((-1.0, 0.0))[1], self._cov_shear((1.0, 0.0))[1]
            cov = np.array([0.5 * (1 - s) * gA + 0.5 * (1 + s) * gC, 0.5 * (1 - r) * gD + 0.5 * (1 + r) * gB])
        elif name == "tri3":
            r, s = xi
            e1 = self._cov_shear((0.5, 0.0))[0]
            e2 = self._cov_shear((0.0, 0.5))[1]
            e3 = self._cov_shear((0.5, 0.5))
            c = e2 - e1 - e3[1] + e3[0]
            cov = np.array([e1 + c * s, e2 - c * r])
        else:
            cov = self._cov_shear(xi)
        return np.linalg.solve(J, cov)

    def _integrate(self):
        sh = self.sh
        nn = self.nn
        nd = 6 * nn
        K = np.zeros((nd, nd))
        self.gp = []
        area = 0.0
        quad4 = sh.name == "quad4"
        if quad4:
            _, _, J0 = self._jac((0.0, 0.0))
            d0 = abs(np.linalg.det(J0))
            J0i = np.linalg.inv(J0)
            Kaa = np.zeros((4, 4))
            Kau = np.zeros((4, nd))
        for xi, w in zip(sh.gp, sh.gw):
            Bm, Bb, Bd, Gw, dj, J, N = self._BmBb(xi)
            dA = w * dj
            area += dA
            K += dA * (Bm.T @ self.A @ Bm + Bb.T @ self.D @ Bb + Bm.T @ self.Bc @ Bb + Bb.T @ self.Bc @ Bm + self.drill * np.outer(Bd, Bd))
            Gm = None
            if quad4:
                dP = np.array([[-2 * xi[0], 0.0], [0.0, -2 * xi[1]]])      # d(bubble_m)/d(xi_d) -> [d, m]
                dPx = (J0i @ dP) * (d0 / dj)
                Gm = np.zeros((3, 4))
                for m in range(2):
                    Gm[0, 2 * m], Gm[1, 2 * m + 1] = dPx[0, m], dPx[1, m]
                    Gm[2, 2 * m], Gm[2, 2 * m + 1] = dPx[1, m], dPx[0, m]
                Kaa += dA * Gm.T @ self.A @ Gm
                Kau += dA * Gm.T @ (self.A @ Bm + self.Bc @ Bb)
            self.gp.append(dict(xi=xi, dA=dA, Bm=Bm, Bb=Bb, Gw=Gw, Gm=Gm, N=N))
        # transverse shear: MITC for quad4 and tri3, reduced integration for the quadratic shapes
        if sh.name in ("quad8", "quad9"):
            sp, sw = _cube_rule(2, 2)
        elif sh.name == "tri6":
            sp, sw = _tri_rule(2)
        else:
            sp, sw = sh.gp, sh.gw
        self.S_eff = self.S
        if sh.name == "tri6" and not self.prop.get("stiffness"):
            # shear stabilisation against locking in thin plates (Lyly, Stenberg & Vihinen 1993)
            h2 = 2.0 * area / 4.0
            self.S_eff = self.S * self.t ** 2 / (self.t ** 2 + 0.1 * h2)
        for xi, w in zip(sp, sw):
            Bs = self._Bs(xi)
            _, _, J = self._jac(xi)
            K += w * abs(np.linalg.det(J)) * Bs.T @ self.S_eff @ Bs
        self.area = area
        self.enh = None
        enh_ok = ((self.prop.get("extensions") or {}).get("osmf_solver") or {}).get("incompatible_modes", True)
        if quad4 and np.any(self.A) and enh_ok:
            self.Kaa_inv = np.linalg.inv(Kaa)
            self.Kau = Kau
            K = K - Kau.T @ self.Kaa_inv @ Kau
            self.enh = True
        self.Kl = K

    def Ke(self):
        return self.T.T @ self.Kl @ self.T

    # -------------------------------------------------------------- resultants
    def _alpha(self, ul, factors):
        if not self.enh:
            return None
        fa = np.zeros(4)
        e0, k0 = self._eps0(factors)
        if np.any(e0) or np.any(k0):
            for g in self.gp:
                fa += g["dA"] * g["Gm"].T @ (self.A @ e0 + self.Bc @ k0)
        return self.Kaa_inv @ (fa - self.Kau @ ul)

    def _eps0(self, factors):
        e0, k0 = np.zeros(3), np.zeros(3)
        for lc, f in factors.items():
            if lc in self.eps0:
                e0 = e0 + f * self.eps0[lc][0]
                k0 = k0 + f * self.eps0[lc][1]
        return e0, k0

    def resultants(self, u, factors, ul=None):
        """[nx ny nxy mx my mxy qx qy] at the integration points and at the nodes (local axes)."""
        if ul is None:
            ul = self.T @ u[self.dofs]
        a = self._alpha(ul, factors)
        e0, k0 = self._eps0(factors)
        vals = []
        for g in self.gp:
            eps = g["Bm"] @ ul - e0
            if a is not None:
                eps = eps + g["Gm"] @ a
            kap = g["Bb"] @ ul - k0
            q = self.S_eff @ (self._Bs(g["xi"]) @ ul)
            vals.append(np.concatenate([self.A @ eps + self.Bc @ kap, self.D @ kap + self.Bc @ eps, q]))
        vals = np.array(vals)
        sh = self.sh
        if sh.name == "quad4":                            # bilinear extrapolation from the 2 x 2 points
            Ng = shape("quad4").N(sh.gp)                  # (gauss, 4): value at gauss from "nodal" values
            nod = np.linalg.solve(Ng, vals)
        elif sh.name == "tri3":
            nod = np.tile(vals.mean(axis=0), (3, 1))
        else:                                             # least-squares plane/bilinear fit through the points
            lin = shape("quad4" if sh.name.startswith("quad") else "tri3")
            coef, *_ = np.linalg.lstsq(lin.N(sh.gp), vals, rcond=None)
            nod = lin.N(sh.nat) @ coef
        return vals, nod

    def results(self, u, factors, ul=None):
        _, nod = self.resultants(u, factors, ul)
        return {"shell_force": (nod, dict(coordinate_system="element_local", location_type="element_node", components=COMP, units=UNITS))}

    def Kg(self, u, factors):
        vals, _ = self.resultants(u, factors)
        nd = 6 * self.nn
        Kg = np.zeros((nd, nd))
        for g, v in zip(self.gp, vals):
            Nm = np.array([[v[0], v[2]], [v[2], v[1]]])
            for c in range(3):
                Gc = g["Gw"][:, c, :]
                Kg += g["dA"] * Gc.T @ Nm @ Gc
        return self.T.T @ Kg @ self.T

    # ------------------------------------------------------------------ loads
    def _add(self, lc, fl):
        self.feq[lc] = self.feq.get(lc, 0) + self.T.T @ fl

    def _pressure(self, lc, tc_local):
        """Consistent forces of a surface load given at the corners in local axes (corners x 3)."""
        lin = shape("quad4" if self.sh.name.startswith("quad") else "tri3")
        f = np.zeros(6 * self.nn)
        for g in self.gp:
            tr = lin.N(g["xi"])[0] @ tc_local
            for c in range(3):
                f[c::6] += g["dA"] * g["N"] * tr[c]
        self._add(lc, f)

    def add_body(self, lc, gvec, self_weight=False):
        b = self.R @ (np.asarray(gvec, float) * self.rho * self.t)
        if np.any(b):
            self._pressure(lc, np.tile(b, (self.sh.corners, 1)))

    def add_load(self, ld, lc, sys):
        t = ld["type"]
        nc = self.sh.corners
        loc = ld.get("coordinate_system", "global") == "local"

        def vec(v):
            f = np.array([v.get(k, 0.0) for k in FK])
            if not loc:
                if ld.get("area", "true") == "projected":
                    f = f * np.abs(self.R[2])
                f = self.R @ f
            return f
        if t == "ShellFaceLoad":
            dist = ld.get("distribution", "uniform")
            if dist == "uniform":
                tc = np.tile(vec(ld["values"]), (nc, 1))
            elif dist == "corners":
                tc = np.array([vec(v) for v in ld["corner_values"]])
            else:
                pts = np.array([p["point"] for p in ld["field"]], float)
                vals = np.array([vec(p["values"]) for p in ld["field"]])
                M = np.c_[np.ones(3), (pts - pts[0]) @ np.array([pts[1] - pts[0], pts[2] - pts[0]]).T]
                coef = np.linalg.solve(M, vals)
                tc = np.array([np.r_[1.0, (x - pts[0]) @ np.array([pts[1] - pts[0], pts[2] - pts[0]]).T] @ coef for x in self.X[:nc]])
            self._pressure(lc, tc)
        elif t == "ShellEdgeLoad":
            e = ld["edge"] - 1
            a, b = e, (e + 1) % nc
            ids = [a, b]
            mid = (self.sh.nat[a] + self.sh.nat[b]) / 2
            hit = np.flatnonzero(np.linalg.norm(self.sh.nat - mid, axis=1) < 1e-9)
            L = np.linalg.norm(self.X[b] - self.X[a])
            rel = ld.get("positions", "relative") == "relative"
            s0 = ld.get("start", 0.0) / (1 if rel else L)
            s1 = (ld["end"] / (1 if rel else L)) if "end" in ld else 1.0
            v0, v1 = vec(ld["values_start"]), vec(ld.get("values_end", ld["values_start"]))
            f = np.zeros(6 * self.nn)
            gx, gw = np.polynomial.legendre.leggauss(3)
            for x, w in zip(gx, gw):
                s = 0.5 * (s0 + s1) + 0.5 * (s1 - s0) * x
                q = v0 + (v1 - v0) * (s - s0) / (s1 - s0)
                xi = self.sh.nat[a] + s * (self.sh.nat[b] - self.sh.nat[a])
                N = self.sh.N(xi)[0]
                for c in range(3):
                    f[c::6] += 0.5 * (s1 - s0) * w * L * N * q[c]
            self._add(lc, f)
        elif t == "ShellThermalLoad":
            v = ld.get("values", {})
            if ld.get("profile"):
                sys.warn("temperature profiles on Shells are not supported; only dt and dt_z are applied")
            if v.get("dt_x") or v.get("dt_y"):
                sys.warn("in-plane temperature gradients on Shells are not supported")
            e0 = self.alpha * v.get("dt", 0.0) * np.array([1.0, 1.0, 0.0])
            k0 = self.alpha * v.get("dt_z", 0.0) * np.array([1.0, 1.0, 0.0])
            old = self.eps0.get(lc, (np.zeros(3), np.zeros(3)))
            self.eps0[lc] = (old[0] + e0, old[1] + k0)
            f = np.zeros(6 * self.nn)
            fa = np.zeros(4)
            for g in self.gp:
                n0 = self.A @ e0 + self.Bc @ k0
                f += g["dA"] * (g["Bm"].T @ n0 + g["Bb"].T @ (self.D @ k0 + self.Bc @ e0))
                if self.enh:
                    fa += g["dA"] * g["Gm"].T @ n0
            if self.enh:
                f = f - self.Kau.T @ self.Kaa_inv @ fa
            self._add(lc, f)
        else:
            sys.warn(f"Load type {t} is not supported and is skipped")

    def add_feq(self, P, factors):
        for lc, f in factors.items():
            if lc in self.feq:
                np.add.at(P, self.dofs, f * self.feq[lc])

    def add_mass(self, m):
        mt = self.rho * self.t * self.area * self.prop.get("mass_factor", 1.0)
        if not mt:
            return
        d = sum(g["dA"] * g["N"] ** 2 for g in self.gp)
        d = d / d.sum() * mt
        for n, v in zip(self.nodes, d):
            m[6 * n:6 * n + 3] += v


    def Me(self):
        """Consistent mass matrix: translations, and the rotary inertia rho t^3 / 12 about the local x and y."""
        rho = self.rho * self.prop.get("mass_factor", 1.0)
        m = sum(g["dA"] * np.outer(g["N"], g["N"]) for g in self.gp)
        rot = self.R.T @ np.diag([1.0, 1.0, 0.0]) @ self.R * (rho * self.t ** 3 / 12)
        M = np.zeros((6 * self.nn, 6 * self.nn))
        for a in range(self.nn):
            for b in range(self.nn):
                M[6 * a:6 * a + 3, 6 * b:6 * b + 3] = rho * self.t * m[a, b] * np.eye(3)
                M[6 * a + 3:6 * a + 6, 6 * b + 3:6 * b + 6] = m[a, b] * rot
        return M


for _n in ("tri3", "tri6", "quad4", "quad8", "quad9"):
    continuum.register(_n, Shell)


# ---------------------------------------------------------------------------------------------------------------
# Material nonlinearity: von Mises plasticity in layers through the thickness (plane stress in every layer)

N_LAYERS = 9


_PMAT = np.array([[2, -1, 0], [-1, 2, 0], [0, 0, 6]]) / 3.0


def _plane_stress_return(e, ep, peeq, E, nu, fy, H, tangent=False):
    """Stress (3), plastic strain (3) and equivalent plastic strain after the strain e, for plane-stress von Mises
    plasticity with linear isotropic hardening (Simo and Taylor 1986). Engineering shear strain."""
    G = E / (2 * (1 + nu))
    ee = e - ep
    k1 = E / (1 - nu)                      # stiffness of (sx + sy) / sqrt2 against (ex + ey) / sqrt2
    t1 = k1 * (ee[0] + ee[1]) / math.sqrt(2)
    t2 = 2 * G * (ee[0] - ee[1]) / math.sqrt(2)
    t3 = G * ee[2]
    fbar2 = lambda a, b, c: a * a / 3 + b * b + 2 * c * c            # s^T P s
    if 0.5 * fbar2(t1, t2, t3) <= (fy + H * peeq) ** 2 / 3 * (1 + 1e-12):
        s = np.array([(t1 + t2) / math.sqrt(2), (t1 - t2) / math.sqrt(2), t3])
        return (s, ep, peeq, None) if tangent else (s, ep, peeq)

    def state(dg):
        a, b, c = t1 / (1 + dg * k1 / 3), t2 / (1 + 2 * G * dg), t3 / (1 + 2 * G * dg)
        f2 = fbar2(a, b, c)
        al = peeq + dg * math.sqrt(2.0 / 3.0 * f2)
        return a, b, c, f2, al
    # scalar equation for the plastic multiplier: sqrt(3/2 f2) = fy + H alpha, by Newton (the function is convex)
    def res(dg):
        a, b, c, f2, al = state(dg)
        return math.sqrt(1.5 * f2) - (fy + H * al)
    dg, r = 0.0, res(0.0)
    scale = 1.0 / (2 * G)
    tol = 1e-11 * max(fy, math.sqrt(1.5 * fbar2(t1, t2, t3)))
    for _ in range(40):
        if abs(r) <= tol:
            break
        h = 1e-7 * scale + 1e-7 * dg
        d = (res(dg + h) - r) / h
        new = dg - r / d
        if new < 0:
            new = dg / 2
        small = abs(new - dg) <= 1e-13 * abs(new)
        dg, r = new, res(new)
        if small:
            break
    a, b, c, f2, al = state(dg)
    s = np.array([(a + b) / math.sqrt(2), (a - b) / math.sqrt(2), c])
    Ps = np.array([(2 * s[0] - s[1]) / 3, (2 * s[1] - s[0]) / 3, 2 * s[2]])
    if tangent:
        # consistent tangent (Simo and Taylor 1986): Xi - (Xi P s)(Xi P s)^T / (s^T P Xi P s + beta)
        Cinv = np.array([[1, -nu, 0], [-nu, 1, 0], [0, 0, 2 * (1 + nu)]]) / E
        Xi = np.linalg.inv(Cinv + dg * _PMAT)
        n = Xi @ Ps
        beta = (2.0 / 3.0) * H * f2 / (1 - (2.0 / 3.0) * H * dg)
        return s, ep + dg * Ps, al, Xi - np.outer(n, n) / (Ps @ n + beta)
    return s, ep + dg * Ps, al


def _shell_nl_new(self):
    g = len(self.gp)
    return dict(ep=np.zeros((g, N_LAYERS, 3)), peeq=np.zeros((g, N_LAYERS)), a=np.zeros(4))


def _shell_nl_local(self, dl, hist, tangent=True):
    """Local forces (6n) and tangent for the local deformations dl with layered plasticity.
    Returns (fl, Kt, new history with the resultants at the integration points)."""
    pl = self.plastic
    E, nu = self.mat["elastic_modulus"], self.mat["poisson_ratio"]
    fy, H = pl["f_y"], pl.get("hardening", 0.0)
    C = E / (1 - nu * nu) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
    t = self.t
    # Simpson's rule through the thickness
    z = np.linspace(-t / 2, t / 2, N_LAYERS)
    w = np.ones(N_LAYERS)
    w[1:-1:2], w[2:-1:2] = 4, 2
    w *= t / (N_LAYERS - 1) / 3
    if not hasattr(self, "K_rest"):
        K0 = self.Kl + (self.Kau.T @ self.Kaa_inv @ self.Kau if self.enh else 0.0)
        Kmb = sum(g["dA"] * (g["Bm"].T @ self.A @ g["Bm"] + g["Bb"].T @ self.D @ g["Bb"]) for g in self.gp)
        self.K_rest = K0 - Kmb                       # transverse shear and drilling stay elastic
    alpha = hist["a"].copy()
    nd = 6 * self.nn
    Kaa_reg = 1e-8 * np.linalg.inv(self.Kaa_inv) if self.enh else None      # keeps the enhanced modes regular at full yield

    def section(eps, kap, ep0, pq0, need_t):
        Nn, Mm = np.zeros(3), np.zeros(3)
        At, Bt, Dt = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3))
        epn, pqn = ep0.copy(), pq0.copy()
        for k in range(N_LAYERS):
            e = eps + z[k] * kap
            s, epn[k], pqn[k], Ct = _plane_stress_return(e, ep0[k], pq0[k], E, nu, fy, H, True)
            Nn += w[k] * s
            Mm += w[k] * z[k] * s
            if need_t:
                if Ct is None:
                    Ct = C
                At += w[k] * Ct
                Bt += w[k] * z[k] * Ct
                Dt += w[k] * z[k] ** 2 * Ct
        return Nn, Mm, At, Bt, Dt, epn, pqn

    for _it in range(12 if self.enh else 1):
        fl = self.K_rest @ dl
        Kt = self.K_rest.copy() if tangent else None
        ra, Kaa, Kau = np.zeros(4), (Kaa_reg.copy() if self.enh else np.zeros((4, 4))), np.zeros((4, nd))
        new = dict(ep=hist["ep"].copy(), peeq=hist["peeq"].copy(), a=alpha, res=[])
        for i, g in enumerate(self.gp):
            eps = g["Bm"] @ dl + (g["Gm"] @ alpha if self.enh else 0.0)
            kap = g["Bb"] @ dl
            Nn, Mm, At, Bt, Dt, new["ep"][i], new["peeq"][i] = section(eps, kap, hist["ep"][i], hist["peeq"][i], tangent or self.enh)
            dA = g["dA"]
            fl = fl + dA * (g["Bm"].T @ Nn + g["Bb"].T @ Mm)
            new["res"].append(np.concatenate([Nn, Mm]))
            if tangent:
                Kt += dA * (g["Bm"].T @ At @ g["Bm"] + g["Bm"].T @ Bt @ g["Bb"] + g["Bb"].T @ Bt @ g["Bm"] + g["Bb"].T @ Dt @ g["Bb"])
            if self.enh:
                ra += dA * g["Gm"].T @ Nn
                Kaa += dA * g["Gm"].T @ At @ g["Gm"]
                Kau += dA * g["Gm"].T @ (At @ g["Bm"] + Bt @ g["Bb"])
        if not self.enh:
            break
        if np.linalg.norm(ra) <= 1e-10 * max(np.linalg.norm(fl), 1e-30):
            if tangent:
                Kt = Kt - Kau.T @ np.linalg.solve(Kaa, Kau)
            break
        alpha = alpha - np.linalg.solve(Kaa, ra)
    new["a"] = alpha
    new["res"] = np.array(new["res"])
    return fl, Kt, new


def _shell_nl_results(self, new, dl):
    """shell_force from the resultants at the integration points (N and M with plasticity, elastic shear)."""
    vals = np.array([np.concatenate([r, self.S_eff @ (self._Bs(g["xi"]) @ dl)]) for r, g in zip(new["res"], self.gp)])
    sh = self.sh
    if sh.name == "quad4":
        nod = np.linalg.solve(shape("quad4").N(sh.gp), vals)
    elif sh.name == "tri3":
        nod = np.tile(vals.mean(axis=0), (3, 1))
    else:
        lin = shape("quad4" if sh.name.startswith("quad") else "tri3")
        coef, *_ = np.linalg.lstsq(lin.N(sh.gp), vals, rcond=None)
        nod = lin.N(sh.nat) @ coef
    peeq = np.tile(new["peeq"].max(), (self.nn, 1))
    return {"shell_force": (nod, dict(coordinate_system="element_local", location_type="element_node", components=COMP, units=UNITS)),
            "shell_plastic_strain": (peeq, dict(coordinate_system="element_local", location_type="element_node", components="peeq", units="-"))}


Shell.nl_new = _shell_nl_new
Shell.nl_local = _shell_nl_local
Shell.nl_results = _shell_nl_results


def _plane_stress_return_batch(e, ep, peeq, E, nu, fy, H):
    """_plane_stress_return vectorized over points: e, ep (P, 3), peeq (P). Returns s, ep, peeq and the tangent
    (P, 3, 3) (the elastic matrix where the point stays elastic)."""
    G = E / (2 * (1 + nu))
    k1 = E / (1 - nu)
    r2 = math.sqrt(2)
    ee = e - ep
    t1 = k1 * (ee[:, 0] + ee[:, 1]) / r2
    t2 = 2 * G * (ee[:, 0] - ee[:, 1]) / r2
    t3 = G * ee[:, 2]
    f2 = t1 * t1 / 3 + t2 * t2 + 2 * t3 * t3
    yld = 0.5 * f2 > (fy + H * peeq) ** 2 / 3 * (1 + 1e-12)
    C = E / (1 - nu * nu) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
    s = np.stack([(t1 + t2) / r2, (t1 - t2) / r2, t3], axis=1)
    Ct = np.broadcast_to(C, (len(e), 3, 3)).copy()
    epn, pqn = ep.copy(), peeq.copy()
    if not yld.any():
        return s, epn, pqn, Ct
    T1, T2, T3, P0 = t1[yld], t2[yld], t3[yld], peeq[yld]
    dg = np.zeros(len(T1))
    tol = 1e-11 * np.maximum(fy, np.sqrt(1.5 * f2[yld]))

    def state(dg):
        d1, d2 = 1 + dg * k1 / 3, 1 + 2 * G * dg
        a, b, c = T1 / d1, T2 / d2, T3 / d2
        F2 = a * a / 3 + b * b + 2 * c * c
        dF2 = 2 * a / 3 * (-T1 * k1 / 3 / d1 ** 2) + 2 * b * (-T2 * 2 * G / d2 ** 2) + 4 * c * (-T3 * 2 * G / d2 ** 2)
        return a, b, c, F2, dF2
    for _ in range(50):
        a, b, c, F2, dF2 = state(dg)
        q = np.sqrt(1.5 * F2)
        res = q * (1 - 2.0 / 3.0 * H * dg) - fy - H * P0
        act = np.abs(res) > tol
        if not act.any():
            break
        dq = 1.5 * dF2 / (2 * np.maximum(q, 1e-300))
        dres = dq * (1 - 2.0 / 3.0 * H * dg) - 2.0 / 3.0 * H * q
        new = dg - res / dres
        new = np.where(new < 0, dg / 2, new)
        dg = np.where(act, new, dg)
    a, b, c, F2, _ = state(dg)
    sy = np.stack([(a + b) / r2, (a - b) / r2, c], axis=1)
    Ps = np.stack([(2 * sy[:, 0] - sy[:, 1]) / 3, (2 * sy[:, 1] - sy[:, 0]) / 3, 2 * sy[:, 2]], axis=1)
    Cinv = np.array([[1, -nu, 0], [-nu, 1, 0], [0, 0, 2 * (1 + nu)]]) / E
    Xi = np.linalg.inv(Cinv[None] + dg[:, None, None] * _PMAT[None])
    n = np.einsum("pij,pj->pi", Xi, Ps)
    beta = (2.0 / 3.0) * H * F2 / (1 - (2.0 / 3.0) * H * dg)
    Ct[yld] = Xi - n[:, :, None] * n[:, None, :] / (np.einsum("pi,pi->p", Ps, n) + beta)[:, None, None]
    s[yld] = sy
    epn[yld] = ep[yld] + dg[:, None] * Ps
    pqn[yld] = P0 + dg * np.sqrt(2.0 / 3.0 * F2)
    return s, epn, pqn, Ct


class ShellBatch:
    """Plastic Shells of one shape, Material law and thickness in a geometrically linear calculation, evaluated
    together (the arithmetic of _shell_nl_local, vectorized over the elements)."""

    def __init__(self, cs):
        self.cs = cs
        c0 = cs[0]
        for c in cs:
            if not hasattr(c, "K_rest"):
                K0 = c.Kl + (c.Kau.T @ c.Kaa_inv @ c.Kau if c.enh else 0.0)
                Kmb = sum(g["dA"] * (g["Bm"].T @ c.A @ g["Bm"] + g["Bb"].T @ c.D @ g["Bb"]) for g in c.gp)
                c.K_rest = K0 - Kmb
        self.enh = bool(c0.enh)
        self.Bm = np.stack([[g["Bm"] for g in c.gp] for c in cs])
        self.Bb = np.stack([[g["Bb"] for g in c.gp] for c in cs])
        self.dA = np.stack([[g["dA"] for g in c.gp] for c in cs])
        self.Gm = np.stack([[g["Gm"] for g in c.gp] for c in cs]) if self.enh else None
        self.Kr = np.stack([c.K_rest for c in cs])
        self.T = np.stack([c.T for c in cs])
        self.dofs = np.stack([c.dofs for c in cs])
        self.reg = np.stack([1e-8 * np.linalg.inv(c.Kaa_inv) for c in cs]) if self.enh else None
        pl = c0.plastic
        self.E, self.nu = c0.mat["elastic_modulus"], c0.mat["poisson_ratio"]
        self.fy, self.H = pl["f_y"], pl.get("hardening", 0.0)
        t = c0.t
        self.z = np.linspace(-t / 2, t / 2, N_LAYERS)
        w = np.ones(N_LAYERS)
        w[1:-1:2], w[2:-1:2] = 4, 2
        self.w = w * t / (N_LAYERS - 1) / 3

    @staticmethod
    def key(c):
        pl = c.plastic
        return (c.sh.name, bool(c.enh), round(c.t, 12), c.mat["elastic_modulus"], c.mat["poisson_ratio"], pl["f_y"], pl.get("hardening", 0.0))

    def state(self, u, hists, tangent=True):
        m, g = self.dA.shape
        L = N_LAYERS
        dA = self.dA[:, :, None, None]
        dl = (self.T @ u[self.dofs][:, :, None])[:, :, 0]
        ep0 = np.stack([h["ep"] for h in hists]).reshape(-1, 3)
        pq0 = np.stack([h["peeq"] for h in hists]).reshape(-1)
        alpha = np.stack([h["a"] for h in hists]) if self.enh else None
        d4 = dl[:, None, :, None]
        epsm = (self.Bm @ d4)[..., 0]
        kap = (self.Bb @ d4)[..., 0]
        z, w = self.z, self.w
        GmT = self.Gm.swapaxes(-1, -2) if self.enh else None
        for _it in range(12 if self.enh else 1):
            eps = epsm + ((self.Gm @ alpha[:, None, :, None])[..., 0] if self.enh else 0.0)
            e = eps[:, :, None, :] + z[None, None, :, None] * kap[:, :, None, :]
            s, epn, pqn, Ct = _plane_stress_return_batch(e.reshape(-1, 3), ep0, pq0, self.E, self.nu, self.fy, self.H)
            s = s.reshape(m, g, L, 3)
            Ct = Ct.reshape(m, g, L, 9)
            Nn = np.tensordot(s, w, axes=([2], [0]))
            Mm = np.tensordot(s, w * z, axes=([2], [0]))
            At = np.tensordot(Ct, w, axes=([2], [0])).reshape(m, g, 3, 3)
            Bt = np.tensordot(Ct, w * z, axes=([2], [0])).reshape(m, g, 3, 3)
            if not self.enh:
                break
            ra = (dA[..., 0] * (GmT @ Nn[..., None])[..., 0]).sum(axis=1)
            fl0 = (dA[..., 0] * (self.Bm.swapaxes(-1, -2) @ Nn[..., None])[..., 0]).sum(axis=1)
            if np.abs(ra).max(initial=0.0) <= 1e-10 * max(np.abs(fl0).max(initial=0.0), 1e-30):
                break
            Kaa = self.reg + (dA * (GmT @ At @ self.Gm)).sum(axis=1)
            alpha = alpha - np.linalg.solve(Kaa, ra[..., None])[..., 0]
        Dt = np.tensordot(Ct, w * z * z, axes=([2], [0])).reshape(m, g, 3, 3)
        BmT, BbT = self.Bm.swapaxes(-1, -2), self.Bb.swapaxes(-1, -2)
        fl = (self.Kr @ dl[:, :, None])[:, :, 0] + (dA[..., 0] * ((BmT @ Nn[..., None])[..., 0] + (BbT @ Mm[..., None])[..., 0])).sum(axis=1)
        Kt = None
        if tangent:
            Kt = self.Kr + (dA * (BmT @ (At @ self.Bm + Bt @ self.Bb) + BbT @ (Bt @ self.Bm + Dt @ self.Bb))).sum(axis=1)
            if self.enh:
                Kaa = self.reg + (dA * (GmT @ At @ self.Gm)).sum(axis=1)
                Kau = (dA * (GmT @ (At @ self.Bm + Bt @ self.Bb))).sum(axis=1)
                Kt = Kt - Kau.swapaxes(-1, -2) @ np.linalg.solve(Kaa, Kau)
        TT = self.T.swapaxes(-1, -2)
        fe = (TT @ fl[:, :, None])[:, :, 0]
        Ke = TT @ Kt @ self.T if tangent else None
        epn = epn.reshape(m, g, L, 3)
        pqn = pqn.reshape(m, g, L)
        res = np.concatenate([Nn, Mm], axis=2)
        news = [dict(ep=epn[k], peeq=pqn[k], a=(alpha[k] if self.enh else np.zeros(4)), res=res[k]) for k in range(m)]
        return fe, Ke, news, dl
