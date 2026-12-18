"""MITC4: the curved four-node shell element of Dvorkin & Bathe (1984), linear.

A continuum based (degenerated) shell: the geometry follows the nodes and a director at every node, so a warped
or doubly curved surface is not flattened as in the flat `quad4` of shells.py. The transverse shear strains are
interpolated from the tying points A..D (mixed interpolation of tensorial components), the in-plane strains are
displacement based. Plane stress in local Cartesian axes at every integration point, 5/6 on transverse shear,
2 x 2 points in the surface and 2 through the thickness.

Each node has the three translations and the three global rotations; the rotation about the director does not
deform the element and gets the same small drilling stiffness as the flat element. The stiffness is written in
the local axes of the flat element (`R`), so corotation, loads, mass and the geometric stiffness of the Shell
class keep working; only the stiffness and the stress resultants differ. With plasticity the flat element is used.

Chosen per Shell Property with the extension key `osmf_solver.shell_formulation: "mitc4"`.

Reference: K.J. Bathe, Finite Element Procedures (2nd ed., 2014), 5.4; E.N. Dvorkin & K.J. Bathe, A continuum
mechanics based four-node shell element for general nonlinear analysis, Eng. Computations 1 (1984) 77-88.
"""
from __future__ import annotations

import numpy as np

from . import continuum
from .shapes import shape
from .shells import Shell

GP = 1 / np.sqrt(3.0)
NAT = np.array([[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]])
CREASE = np.cos(np.radians(20.0))     # directors are averaged over elements whose normals differ less than this


def _h(r, s):
    h = 0.25 * (1 + NAT[:, 0] * r) * (1 + NAT[:, 1] * s)
    hr = 0.25 * NAT[:, 0] * (1 + NAT[:, 1] * s)
    hs = 0.25 * NAT[:, 1] * (1 + NAT[:, 0] * r)
    return h, hr, hs


def _skew(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])


def _corner_normals(X):
    out = []
    for k in range(4):
        _, hr, hs = _h(*NAT[k])
        n = np.cross(hr @ X, hs @ X)
        out.append(n / np.linalg.norm(n))
    return np.array(out)


def _directors(sys, nodes, X):
    """Director per node: the mean of the corner normals of the quad4 elements at the node that use this
    formulation, unless one of them differs more than 20 degrees from the own normal (a fold or a junction)."""
    cache = getattr(sys, "_mitc_normals", None)
    if cache is None:
        cache = {}
        am, pkg = sys.am, sys.pkg
        for row in am.elements:
            if row.get("shape") != "quad4" or "property" not in row:
                continue
            if _formulation(pkg, row) != "mitc4":
                continue
            ids = [am.node_index[u] for u in row["nodes"]]
            for n, v in zip(ids, _corner_normals(sys.xyz[ids])):
                cache.setdefault(n, []).append(v)
        sys._mitc_normals = cache
    own = _corner_normals(X)
    V = []
    for n, v in zip(nodes, own):
        group = [w for w in cache.get(n, [v]) if w @ v >= CREASE]
        m = np.sum(group, axis=0) if group else v
        V.append(m / np.linalg.norm(m))
    return np.array(V)


def _formulation(pkg, row):
    prop = pkg.obj(row["property"])
    return ((prop.get("extensions") or {}).get("osmf_solver") or {}).get("shell_formulation", "flat")


class MITC4(Shell):
    formulation = "mitc4"

    def __init__(self, sys, row, k):
        super().__init__(sys, row, k)
        self.V = _directors(sys, self.nodes, self.X)
        self.enh = None                     # no incompatible modes: the resultants come from _mitc_resultants
        mat = self.mat
        E, nu = mat["elastic_modulus"], mat["poisson_ratio"]
        G = mat.get("shear_modulus") or E / (2 * (1 + nu))
        self.Cm = E / (1 - nu * nu) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
        self.Cs = 5 / 6 * G * np.eye(2)
        self._mitc_integrate()

    # ---------------------------------------------------------------- kinematics
    def _geo(self, r, s, t):
        """Covariant base vectors g_r, g_s, g_t (columns) and du/dq for u,r u,s u,t (3 x 24 each)."""
        h, hr, hs = _h(r, s)
        a = self.t
        X, V = self.X, self.V
        gr = hr @ X + 0.5 * t * a * (hr @ V)
        gs = hs @ X + 0.5 * t * a * (hs @ V)
        gt = 0.5 * a * (h @ V)
        Dr, Ds, Dt = np.zeros((3, 24)), np.zeros((3, 24)), np.zeros((3, 24))
        for k in range(4):
            rot = -_skew(V[k])                 # theta x V = -[V]x theta
            Dr[:, 6 * k:6 * k + 3] = hr[k] * np.eye(3)
            Ds[:, 6 * k:6 * k + 3] = hs[k] * np.eye(3)
            Dr[:, 6 * k + 3:6 * k + 6] = 0.5 * t * a * hr[k] * rot
            Ds[:, 6 * k + 3:6 * k + 6] = 0.5 * t * a * hs[k] * rot
            Dt[:, 6 * k + 3:6 * k + 6] = 0.5 * a * h[k] * rot
        return np.column_stack([gr, gs, gt]), Dr, Ds, Dt

    def _cov(self, r, s, t):
        """Covariant strains [e_rr, e_ss, 2 e_rs, 2 e_rt, 2 e_st] as rows over the 24 DOFs (displacement based)."""
        G, Dr, Ds, Dt = self._geo(r, s, t)
        gr, gs, gt = G.T
        return np.array([gr @ Dr, gs @ Ds, gr @ Ds + gs @ Dr, gr @ Dt + gt @ Dr, gs @ Dt + gt @ Ds])

    def _B(self, r, s, t):
        """Local Cartesian strains [e11, e22, g12, g13, g23] over the 24 global DOFs, with the MITC shear,
        the local axes (e1, e2, e3) and the Jacobian determinant."""
        G, _, _, _ = self._geo(r, s, t)
        c = self._cov(r, s, t)
        # tying points: e_rt at A (0, 1) and C (0, -1), e_st at D (-1, 0) and B (1, 0)
        eA, eC = self._cov(0.0, 1.0, t)[3], self._cov(0.0, -1.0, t)[3]
        eD, eB = self._cov(-1.0, 0.0, t)[4], self._cov(1.0, 0.0, t)[4]
        c[3] = 0.5 * (1 + s) * eA + 0.5 * (1 - s) * eC
        c[4] = 0.5 * (1 + r) * eB + 0.5 * (1 - r) * eD
        e3 = np.cross(G[:, 0], G[:, 1])
        e3 /= np.linalg.norm(e3)
        e1 = self.R[0] - (self.R[0] @ e3) * e3
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(e3, e1)
        Gc = np.linalg.inv(G).T                # contravariant base vectors (columns)
        P = np.array([[Gc[:, i] @ e for e in (e1, e2, e3)] for i in range(3)])   # P[i, l] = g^i . e_l
        # tensor components eps_ij from the engineering rows: eps_rr, eps_ss, eps_rs = c2/2, eps_rt = c3/2, ...
        comp = {(0, 0): c[0], (1, 1): c[1], (0, 1): 0.5 * c[2], (0, 2): 0.5 * c[3], (1, 2): 0.5 * c[4]}
        E = np.zeros((3, 3, 24))
        for (i, j), row in comp.items():
            E[i, j] += row
            if i != j:
                E[j, i] += row
        L = np.einsum("il,jm,ijq->lmq", P, P, E)
        B = np.array([L[0, 0], L[1, 1], 2 * L[0, 1], 2 * L[0, 2], 2 * L[1, 2]])
        return B, (e1, e2, e3), abs(np.linalg.det(G))

    def _mitc_integrate(self):
        K = np.zeros((24, 24))
        self.mpts = []
        for r, s in self.sh.gp:              # the order of the flat element (its Kg pairs them with self.gp)
            layers = []
            for t in (-GP, GP):
                B, axes, dj = self._B(r, s, t)
                K += dj * (B[:3].T @ self.Cm @ B[:3] + B[3:].T @ self.Cs @ B[3:])
                layers.append((t, B, dj))
            self.mpts.append((r, s, layers))
        # drilling: the rotation about the director, as in the flat element
        kd = self.drill * self.area / 4
        for k in range(4):
            v = self.V[k]
            K[6 * k + 3:6 * k + 6, 6 * k + 3:6 * k + 6] += kd * np.outer(v, v)
        Tr = np.zeros((24, 24))
        R6 = np.zeros((6, 6))
        R6[:3, :3] = R6[3:, 3:] = self.R
        for k in range(4):
            Tr[6 * k:6 * k + 6, 6 * k:6 * k + 6] = R6
        self.Tr = Tr
        self.Kl = Tr @ K @ Tr.T                # local (mid-surface) DOFs of the Shell class

    # ---------------------------------------------------------------- results
    def resultants(self, u, factors, ul=None):
        if ul is None:
            ul = self.T @ u[self.dofs]
        ug = self.Tr.T @ ul
        e0, k0 = self._eps0(factors)
        vals = []
        half = 0.5 * self.t
        for r, s, layers in self.mpts:
            nm, mm, q = np.zeros(3), np.zeros(3), np.zeros(2)
            for t, B, _ in layers:
                eps = B @ ug
                z = t * half
                em = eps[:3] - e0 - z * k0
                sig = self.Cm @ em
                nm += sig * half                 # 2-point Gauss through the thickness, weights 1, dz = t/2 dt
                mm += sig * z * half
                q += self.Cs @ eps[3:] * half
            vals.append(np.concatenate([nm, mm, q]))
        vals = np.array(vals)
        Ng = shape("quad4").N(self.sh.gp)
        nod = np.linalg.solve(Ng, vals)
        return vals, nod


def _make_quad4(sys, row, k):
    e = Shell(sys, row, k)
    if _formulation(sys.pkg, row) != "mitc4":
        return e
    if e.plastic is not None:
        sys.warn("shell_formulation mitc4 with plasticity: the flat quad4 is used")
        return e
    return MITC4(sys, row, k)


continuum.register("quad4", _make_quad4)
