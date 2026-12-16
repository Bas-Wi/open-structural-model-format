"""Flat shell elements: membrane + Reissner-Mindlin plate, in the local axes of the element.

quad4: membrane with incompatible modes, MITC4 shear.  tri3: constant strain membrane, MITC3 shear.
tri6, quad8, quad9: isoparametric, shear with reduced integration.
Local DOFs per node: u v w rx ry rz.  Rotation of the normal: beta_x = ry, beta_y = -rx.
"""
from __future__ import annotations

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
        mat = pkg.obj(prop["material"])["properties"]
        self.mat = mat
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
        if quad4 and np.any(self.A):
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
