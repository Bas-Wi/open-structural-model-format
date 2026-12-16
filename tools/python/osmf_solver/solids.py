"""Solid elements: tet4, tet10, hex8 (with incompatible modes), hex20, wedge6, wedge15."""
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


class Solid:
    kind = "solid"
    incompatible = True      # hex8 only

    def __init__(self, sys, row, k):
        pkg, am = sys.pkg, sys.am
        self.row, self.index = row, k
        self.sh = sh = shape(row["shape"])
        self.nodes = [am.node_index[u] for u in row["nodes"]]
        self.X = X = sys.xyz[self.nodes]
        prop = pkg.obj(row["property"])
        mat = pkg.obj(prop["material"])["properties"]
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

    def add_feq(self, P, factors):
        for lc, f in factors.items():
            if lc in self.feq:
                np.add.at(P, self.dofs, f * self.feq[lc])

    def add_mass(self, m):
        mt = self.rho * self.volume * self.mass_factor
        if not mt:
            return
        d = np.einsum("gn,gn,g->n", self.sh.Ng, self.sh.Ng, self.detw)    # HRZ lumping
        d = d / d.sum() * mt
        for n, v in zip(self.nodes, d):
            m[6 * n:6 * n + 3] += v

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


for _n in ("tet4", "tet10", "hex8", "hex20", "wedge6", "wedge15"):
    continuum.register(_n, Solid)
