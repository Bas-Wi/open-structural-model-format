"""Solid-shell: a hex8 for thin walls, one element through the thickness, linear.

The element has only translations at its eight nodes and full 3D elasticity, like the hex8 of solids.py, but the
strains are mixed so that it does not lock when it is thin:

- transverse shear (assumed natural strains, as MITC4): E_xi.zeta from the mid-points of the edges eta = -1, +1,
  E_eta.zeta from xi = -1, +1, at the same zeta;
- thickness strain (assumed natural strain, Betsch & Stein 1995): E_zeta.zeta from the four corners
  (xi, eta = +-1) at the same zeta, against trapezoidal (curvature) locking;
- enhanced assumed strains (Simo & Rifai 1990, condensed per element): five modes, xi in E_xi.xi, eta in E_eta.eta,
  xi and eta in E_xi.eta against in-plane bending locking, and zeta in E_zeta.zeta against Poisson thickness
  locking.

The thickness direction is the third natural coordinate: nodes 1-4 lie on one face of the wall, nodes 5-8 on the
other. 2 x 2 x 2 integration points. Stresses at the element nodes are those at the two faces of the wall.

Chosen per Solid Property with the extension key `osmf_solver.solid_formulation: "solid_shell"` (hex8 only).
In a nonlinear calculation the hex8 with incompatible modes of solids.py is used.

References: J.C. Simo & M.S. Rifai, A class of mixed assumed strain methods and the method of incompatible modes,
IJNME 29 (1990) 1595-1638; P. Betsch & E. Stein, An assumed strain approach avoiding artificial thickness straining
for a non-linear 4-node shell element, CNME 11 (1995) 899-909; R. Hauptmann & K. Schweizerhof, A systematic
development of 'solid-shell' element formulations for linear and non-linear analyses employing only displacement
degrees of freedom, IJNME 42 (1998) 49-69.
"""
from __future__ import annotations

import numpy as np

from . import continuum
from .shapes import shape
from .solids import Solid, stress_components

PAIRS = ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2))     # Voigt order of solids.py: xx yy zz xy yz zx
CORNERS = ((-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0))


def _voigt_T(Ginv):
    """6 x 6 map of covariant strains [E11 E22 E33 2E12 2E23 2E13] (natural coordinates) to Cartesian
    engineering strains, with the contravariant base vectors g^i = Ginv[:, i]."""
    T = np.zeros((6, 6))
    for c, (i, j) in enumerate(PAIRS):
        a, b = Ginv[:, i], Ginv[:, j]
        e = np.outer(a, b) if i == j else 0.5 * (np.outer(a, b) + np.outer(b, a))
        T[:, c] = [e[k, l] * (1 if k == l else 2) for k, l in PAIRS]
    return T


class SolidShell(Solid):
    formulation = "solid_shell"

    def __init__(self, sys, row, k):
        super().__init__(sys, row, k)                     # keeps the incompatible-mode hex8 for nonlinear use
        self.sys = sys
        self.hex = shape("hex8")
        X = self.X
        J0 = self.hex.dN(np.zeros((1, 3)))[0] @ X
        self.det0 = abs(np.linalg.det(J0))
        self.T0 = _voigt_T(np.linalg.inv(J0))
        nd = 3 * self.hex.nn
        K = np.zeros((nd, nd))
        Kaa, Kau = np.zeros((5, 5)), np.zeros((5, nd))
        self.ss_g = []
        for xi, w in zip(self.hex.gp, self.hex.gw):
            B, M, dj = self._BM(xi)
            dV = w * dj
            K += dV * B.T @ self.D @ B
            Kaa += dV * M.T @ self.D @ M
            Kau += dV * M.T @ self.D @ B
            self.ss_g.append((B, M, dV))
        self.ss_Kaa_inv, self.ss_Kau = np.linalg.inv(Kaa), Kau
        self.ss_K = K - Kau.T @ self.ss_Kaa_inv @ Kau

    def _cov(self, xi):
        """Covariant strains (6, 3 nn) at natural point xi, displacement based."""
        dN = self.hex.dN(np.asarray(xi, float)[None])[0]          # (3, nn)
        g = dN @ self.X                                            # rows g_i
        E = np.zeros((6, self.hex.nn, 3))
        for c, (i, j) in enumerate(PAIRS):
            E[c] = np.outer(dN[j], g[i]) + np.outer(dN[i], g[j])
            if i == j:
                E[c] *= 0.5
        return E.reshape(6, -1), g

    def _BM(self, xi):
        r, s, t = xi
        E, g = self._cov(xi)
        E = E.copy()
        # assumed natural strains
        E[5] = 0.5 * (1 - s) * self._cov((0.0, -1.0, t))[0][5] + 0.5 * (1 + s) * self._cov((0.0, 1.0, t))[0][5]
        E[4] = 0.5 * (1 - r) * self._cov((-1.0, 0.0, t))[0][4] + 0.5 * (1 + r) * self._cov((1.0, 0.0, t))[0][4]
        E[2] = sum(0.25 * (1 + a * r) * (1 + b * s) * self._cov((a, b, t))[0][2] for a, b in CORNERS)
        Ginv = np.linalg.inv(g)
        dj = abs(np.linalg.det(g))
        B = _voigt_T(Ginv) @ E
        Mc = np.zeros((6, 5))
        Mc[0, 0], Mc[1, 1], Mc[3, 2], Mc[3, 3], Mc[2, 4] = r, s, r, s, t
        M = (self.det0 / dj) * self.T0 @ Mc
        return B, M, dj

    def Ke(self):
        return self.ss_K

    def nl_new(self):
        if not getattr(self.sys, "_solid_shell_nl_warned", False):
            self.sys.warn("solid_formulation solid_shell in a nonlinear calculation: the hex8 with incompatible modes is used")
            self.sys._solid_shell_nl_warned = True
        return super().nl_new()

    def _add_strain(self, lc, eg, en):
        """Imposed strains at the integration points: nodal forces with the mixed strains (B, M) of this element."""
        self.eps0g[lc] = self.eps0g.get(lc, 0) + eg
        self.eps0n[lc] = self.eps0n.get(lc, 0) + en
        f, fa = 0.0, np.zeros(5)
        for (B, M, dV), e0 in zip(self.ss_g, eg):
            f = f + dV * B.T @ self.D @ e0
            fa += dV * M.T @ self.D @ e0
        f = f - self.ss_Kau.T @ self.ss_Kaa_inv @ fa
        self._add(lc, f)
        self.feq_strain[lc] = self.feq_strain.get(lc, 0) + f

    def results(self, u, factors):
        ue = u[self.dofs]
        fa = np.zeros(5)
        for (B, M, dV), e0 in zip(self.ss_g, self._e0g(factors)):
            fa += dV * M.T @ self.D @ e0
        a = self.ss_Kaa_inv @ (fa - self.ss_Kau @ ue)
        eps = np.array([B @ ue + M @ a for B, M, _ in (self._BM(x) for x in self.hex.nat)])
        e0 = sum((f * self.eps0n[lc] for lc, f in factors.items() if lc in self.eps0n), np.zeros_like(eps))
        sig = (eps - e0) @ self.D.T
        meta = dict(coordinate_system="global", location_type="element_node")
        return {
            "solid_stress": (stress_components(sig), dict(meta, components="sx sy sz txy tyz tzx s1 s2 s3 von_mises tmax", units=" ".join(["Pa"] * 11))),
            "solid_strain": (eps, dict(meta, components="ex ey ez gxy gyz gzx", units="- - - - - -")),
        }

    def _e0g(self, factors):
        n = len(self.ss_g)
        return sum((f * self.eps0g[lc] for lc, f in factors.items() if lc in self.eps0g), np.zeros((n, 6)))


def _formulation(pkg, row):
    prop = pkg.obj(row["property"])
    return ((prop.get("extensions") or {}).get("osmf_solver") or {}).get("solid_formulation", "standard")


def _make(sys, row, k):
    f = _formulation(sys.pkg, row)
    if f == "solid_shell":
        return SolidShell(sys, row, k)
    if f != "standard":
        sys.warn(f"solid_formulation {f} is not known; the standard hex8 is used")
    return Solid(sys, row, k)


continuum.register("hex8", _make)
