"""MITC4 and MITC9: the curved shell elements of Dvorkin & Bathe (1984) and Bucalem & Bathe (1993), linear.

A continuum based (degenerated) shell: the geometry follows the nodes and a director at every node, so a warped
or doubly curved surface is not flattened as in the flat `quad4` of shells.py. The transverse shear strains are
interpolated from the tying points A..D (mixed interpolation of tensorial components), the in-plane strains are
displacement based, with the four incompatible membrane modes of the flat quad4 added in MITC4. Plane stress in local Cartesian axes at every integration point, 5/6 on transverse shear,
2 x 2 points in the surface and 2 through the thickness.

Each node has the three translations and the three global rotations; the rotation about the director does not
deform the element and gets the same small drilling stiffness as the flat element. The stiffness is written in
the local axes of the flat element (`R`), so corotation, loads, mass and the geometric stiffness of the Shell
class keep working; only the stiffness and the stress resultants differ. With plasticity the flat element is used.

Chosen per Shell Property with the extension key `osmf_solver.shell_formulation`: "mitc4" for quad4 and "mitc9"
for quad9 (MITC9 of Bucalem & Bathe 1993, with all strain components assumed).

Reference: K.J. Bathe, Finite Element Procedures (2nd ed., 2014), 5.4; E.N. Dvorkin & K.J. Bathe, A continuum
mechanics based four-node shell element for general nonlinear analysis, Eng. Computations 1 (1984) 77-88.
"""
from __future__ import annotations

import numpy as np

from . import continuum
from .shapes import shape
from .shells import Shell

GP = 1 / np.sqrt(3.0)
TA, TC = 1 / np.sqrt(3.0), np.sqrt(0.6)       # MITC9 tying coordinates
CREASE = np.cos(np.radians(20.0))     # directors are averaged over elements whose normals differ less than this
FORMULATION = {"quad4": "mitc4", "quad9": "mitc9"}


def _skew(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])


def _node_normals(sh, X):
    dN = sh.dN(sh.nat)                           # (nodes, 2, nn)
    n = np.cross(dN[:, 0] @ X, dN[:, 1] @ X)
    return n / np.linalg.norm(n, axis=1)[:, None]


def _formulation(pkg, row):
    prop = pkg.obj(row["property"])
    return ((prop.get("extensions") or {}).get("osmf_solver") or {}).get("shell_formulation", "flat")


def _directors(sys, sh, nodes, X):
    """Director per node: the mean of the normals at the node of the curved (MITC) elements there, unless one of
    them differs more than 20 degrees from the own normal (a fold or a junction)."""
    cache = getattr(sys, "_mitc_normals", None)
    if cache is None:
        cache = {}
        am, pkg = sys.am, sys.pkg
        for row in am.elements:
            if row.get("shape") not in FORMULATION or "property" not in row:
                continue
            if _formulation(pkg, row) != FORMULATION[row["shape"]]:
                continue
            ids = [am.node_index[u] for u in row["nodes"]]
            for n, v in zip(ids, _node_normals(shape(row["shape"]), sys.xyz[ids])):
                cache.setdefault(n, []).append(v)
        sys._mitc_normals = cache
    own = _node_normals(sh, X)
    V = []
    for n, v in zip(nodes, own):
        group = [w for w in cache.get(n, [v]) if w @ v >= CREASE]
        m = np.sum(group, axis=0) if group else v
        V.append(m / np.linalg.norm(m))
    return np.array(V)


def _lin(x, a):
    """Linear Lagrange functions through -a, a."""
    return np.array([(a - x) / (2 * a), (x + a) / (2 * a)])


def _quad(x, c):
    """Quadratic Lagrange functions through -c, 0, c."""
    return np.array([x * (x - c) / (2 * c * c), 1 - x * x / (c * c), x * (x + c) / (2 * c * c)])


class MITC4(Shell):
    """MITC4 (quad4) and MITC9 (quad9, see MITC9)."""
    formulation = "mitc4"

    def __init__(self, sys, row, k):
        super().__init__(sys, row, k)
        self.V = _directors(sys, self.sh, self.nodes, self.X)
        self.enh = None                     # the flat element's own enhancement is not used (see _mitc_integrate)
        mat = self.mat
        E, nu = mat["elastic_modulus"], mat["poisson_ratio"]
        G = mat.get("shear_modulus") or E / (2 * (1 + nu))
        self.Cm = E / (1 - nu * nu) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
        self.Cs = 5 / 6 * G * np.eye(2)
        self._mitc_integrate()

    # ---------------------------------------------------------------- kinematics
    def _geo(self, r, s, t):
        """Covariant base vectors g_r, g_s, g_t (columns) and du/dq for u,r u,s u,t (3 x 6nn each)."""
        sh, nn = self.sh, self.nn
        h = sh.N(np.array([[r, s]]))[0]
        hr, hs = sh.dN(np.array([[r, s]]))[0]
        a = self.t
        X, V = self.X, self.V
        gr = hr @ X + 0.5 * t * a * (hr @ V)
        gs = hs @ X + 0.5 * t * a * (hs @ V)
        gt = 0.5 * a * (h @ V)
        Dr, Ds, Dt = np.zeros((3, 6 * nn)), np.zeros((3, 6 * nn)), np.zeros((3, 6 * nn))
        for k in range(nn):
            rot = -_skew(V[k])                 # theta x V = -[V]x theta
            Dr[:, 6 * k:6 * k + 3] = hr[k] * np.eye(3)
            Ds[:, 6 * k:6 * k + 3] = hs[k] * np.eye(3)
            Dr[:, 6 * k + 3:6 * k + 6] = 0.5 * t * a * hr[k] * rot
            Ds[:, 6 * k + 3:6 * k + 6] = 0.5 * t * a * hs[k] * rot
            Dt[:, 6 * k + 3:6 * k + 6] = 0.5 * a * h[k] * rot
        return np.column_stack([gr, gs, gt]), Dr, Ds, Dt

    def _cov(self, r, s, t):
        """Covariant strains [e_rr, e_ss, 2 e_rs, 2 e_rt, 2 e_st] as rows over the DOFs (displacement based)."""
        G, Dr, Ds, Dt = self._geo(r, s, t)
        gr, gs, gt = G.T
        return np.array([gr @ Dr, gs @ Ds, gr @ Ds + gs @ Dr, gr @ Dt + gt @ Dr, gs @ Dt + gt @ Ds])

    def _tying(self, t):
        """The covariant strains at the tying points for one thickness coordinate."""
        c = self._cov
        return dict(A=c(0.0, 1.0, t)[3], C=c(0.0, -1.0, t)[3], D=c(-1.0, 0.0, t)[4], B=c(1.0, 0.0, t)[4])

    def _assumed(self, r, s, t, ty):
        c = self._cov(r, s, t)
        c[3] = 0.5 * (1 + s) * ty["A"] + 0.5 * (1 - s) * ty["C"]
        c[4] = 0.5 * (1 + r) * ty["B"] + 0.5 * (1 - r) * ty["D"]
        return c

    def _B(self, r, s, t, ty):
        """Local Cartesian strains [e11, e22, g12, g13, g23] over the DOFs, with the assumed (MITC) strains,
        and the Jacobian determinant."""
        G, _, _, _ = self._geo(r, s, t)
        c = self._assumed(r, s, t, ty)
        e3 = np.cross(G[:, 0], G[:, 1])
        e3 /= np.linalg.norm(e3)
        e1 = self.R[0] - (self.R[0] @ e3) * e3
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(e3, e1)
        Gc = np.linalg.inv(G).T                # contravariant base vectors (columns)
        P = np.array([[Gc[:, i] @ e for e in (e1, e2, e3)] for i in range(3)])   # P[i, l] = g^i . e_l
        comp = {(0, 0): c[0], (1, 1): c[1], (0, 1): 0.5 * c[2], (0, 2): 0.5 * c[3], (1, 2): 0.5 * c[4]}
        E = np.zeros((3, 3, c.shape[1]))
        for (i, j), row in comp.items():
            E[i, j] += row
            if i != j:
                E[j, i] += row
        L = np.einsum("il,jm,ijq->lmq", P, P, E)
        B = np.array([L[0, 0], L[1, 1], 2 * L[0, 1], 2 * L[0, 2], 2 * L[1, 2]])
        return B, abs(np.linalg.det(G))

    def _mitc_integrate(self):
        nd = 6 * self.nn
        K = np.zeros((nd, nd))
        ty = {t: self._tying(t) for t in (-GP, GP)}
        self.mpts = []
        # MITC4: the four incompatible membrane modes of the flat quad4 (Taylor et al. 1976), condensed per element,
        # so that in-plane bending does not lock (as SHELL181 with incompatible modes)
        inc = self.nn == 4 and any(g.get("Gm") is not None for g in self.gp)
        Kaa, Kau = np.zeros((4, 4)), np.zeros((4, nd))
        for k, ((r, s), w) in enumerate(zip(self.sh.gp, self.sh.gw)):    # the order of the flat element (self.gp)
            layers = []
            Gm = self.gp[k]["Gm"] if inc else None
            for t in (-GP, GP):
                B, dj = self._B(r, s, t, ty[t])
                K += w * dj * (B[:3].T @ self.Cm @ B[:3] + B[3:].T @ self.Cs @ B[3:])
                if inc:
                    Kaa += w * dj * Gm.T @ self.Cm @ Gm
                    Kau += w * dj * Gm.T @ self.Cm @ B[:3]
                layers.append((t, B, w * dj))
            self.mpts.append((Gm, layers))
        self.inc = None
        if inc:
            self.inc = (np.linalg.inv(Kaa), Kau)
            K = K - Kau.T @ self.inc[0] @ Kau
        # drilling: the rotation about the director, as in the flat element
        kd = self.drill * self.area / self.nn
        for k in range(self.nn):
            v = self.V[k]
            K[6 * k + 3:6 * k + 6, 6 * k + 3:6 * k + 6] += kd * np.outer(v, v)
        Tr = np.zeros((nd, nd))
        R6 = np.zeros((6, 6))
        R6[:3, :3] = R6[3:, 3:] = self.R
        for k in range(self.nn):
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
        alpha = None
        if self.inc is not None:
            fa = np.zeros(4)
            if np.any(e0) or np.any(k0):
                for Gm, layers in self.mpts:
                    for t, B, dV in layers:
                        fa += dV * Gm.T @ self.Cm @ (e0 + t * half * k0)
            alpha = self.inc[0] @ (fa - self.inc[1] @ ug)
        for Gm, layers in self.mpts:
            nm, mm, q = np.zeros(3), np.zeros(3), np.zeros(2)
            for t, B, _ in layers:
                eps = B @ ug
                if alpha is not None:
                    eps[:3] += Gm @ alpha
                z = t * half
                sig = self.Cm @ (eps[:3] - e0 - z * k0)
                nm += sig * half                 # 2-point Gauss through the thickness, weights 1, dz = t/2 dt
                mm += sig * z * half
                q += self.Cs @ eps[3:] * half
            vals.append(np.concatenate([nm, mm, q]))
        vals = np.array(vals)
        lin = shape("quad4")
        if self.nn == 4:
            nod = np.linalg.solve(lin.N(self.sh.gp), vals)
        else:                                    # least-squares bilinear fit, as the flat quadratic elements
            coef, *_ = np.linalg.lstsq(lin.N(self.sh.gp), vals, rcond=None)
            nod = lin.N(self.sh.nat) @ coef
        return vals, nod


class MITC9(MITC4):
    """MITC9 of Bucalem & Bathe (1993): all five strain components are assumed. e_rr and e_rt are tied at
    r = +-1/sqrt(3), s = 0, +-sqrt(3/5) (linear in r, quadratic in s), e_ss and e_st likewise with r and s
    swapped, e_rs at r, s = +-1/sqrt(3) (bilinear). 3 x 3 points in the surface, 2 through the thickness."""
    formulation = "mitc9"

    def _tying(self, t):
        c = self._cov
        a, b = (-TA, TA), (-TC, 0.0, TC)
        return dict(r=np.array([[c(ri, sj, t) for sj in b] for ri in a]),       # (2, 3, 5, nd)
                    s=np.array([[c(ri, sj, t) for ri in b] for sj in a]),       # (2 in s, 3 in r, 5, nd)
                    rs=np.array([[c(ri, sj, t)[2] for sj in a] for ri in a]))

    def _assumed(self, r, s, t, ty):
        c = np.zeros_like(ty["r"][0, 0])
        Lr, Qs = _lin(r, TA), _quad(s, TC)
        Ls, Qr = _lin(s, TA), _quad(r, TC)
        Lr2, Ls2 = _lin(r, TA), _lin(s, TA)
        for i in range(2):
            for j in range(3):
                c[0] += Lr[i] * Qs[j] * ty["r"][i, j, 0]
                c[3] += Lr[i] * Qs[j] * ty["r"][i, j, 3]
                c[1] += Ls[i] * Qr[j] * ty["s"][i, j, 1]
                c[4] += Ls[i] * Qr[j] * ty["s"][i, j, 4]
        for i in range(2):
            for j in range(2):
                c[2] += Lr2[i] * Ls2[j] * ty["rs"][i, j]
        return c


def _make(sys, row, k):
    e = Shell(sys, row, k)
    want = FORMULATION.get(row["shape"])
    if _formulation(sys.pkg, row) not in (want,) or want is None:
        if _formulation(sys.pkg, row) != "flat":
            sys.warn(f"shell_formulation {_formulation(sys.pkg, row)} does not apply to {row['shape']}; the flat element is used")
        return e
    if e.plastic is not None:
        sys.warn(f"shell_formulation {want} with plasticity: the flat {row['shape']} is used")
        return e
    return (MITC4 if want == "mitc4" else MITC9)(sys, row, k)


continuum.register("quad4", _make)
continuum.register("quad9", _make)
