"""Warping torsion of Beams (Vlasov) [B30, B31, AM17, P30].

A Beam whose Beam Property has `warping: true` gets a seventh degree of freedom at each end: the warping, the
rate of twist dtheta/dx (rad/m). Torsion is taken about the shear centre with St Venant stiffness G i_t and
warping stiffness E i_w; bending stays about the centroid. Following Vlasov the energies uncouple when the
transverse displacements are those of the shear centre, so the element is written on shear-centre DOFs and
transformed to the centroid DOFs of the node:

    v_s = v - z_s theta,  w_s = w + y_s theta,  theta_z,s = theta_z - z_s theta',  theta_y,s = theta_y - y_s theta'

The twist is interpolated with the exact solutions of E i_w theta'''' - G i_t theta'' = 0
(1, x, cosh kx, sinh kx with k^2 = G i_t / E i_w), so the stiffness, and the consistent nodal loads of torques
along the element, give exact node values. Inside an element with torque loads the bimoment follows these
shape functions.

Local DOFs: the twelve of the Beam (u v w rx ry rz at I, then at J), then the warping at I and at J.
"""
from __future__ import annotations

import math

import numpy as np

GX, GWX = np.polynomial.legendre.leggauss(10)
TORSION = [3, 12, 9, 13]              # theta_i, theta'_i, theta_j, theta'_j in the 14 local DOFs
V_DOFS, W_DOFS = [1, 5, 7, 11], [2, 4, 8, 10]


class Twist:
    """Shape functions of the twist on [0, L] for the DOFs theta_i, theta'_i, theta_j, theta'_j."""

    def __init__(self, L, gj, eiw):
        self.L = L
        k = math.sqrt(gj / eiw) if eiw > 0 and gj > 0 else 0.0
        self.k = k
        self.mode = "exp" if k * L > 20 else "hyp"
        rows = [self._basis(0.0, 0), self._basis(0.0, 1), self._basis(L, 0), self._basis(L, 1)]
        self.Ci = np.linalg.inv(np.array(rows))

    def _basis(self, x, d):
        """Derivative d of the four basis functions at x."""
        k, L = self.k, self.L
        poly = [[1.0, x, 0, 0], [0.0, 1.0, 0, 0], [0.0, 0.0, 0, 0], [0.0, 0.0, 0, 0]][min(d, 3)]
        if self.mode == "exp":
            a, b = math.exp(-k * x), math.exp(-k * (L - x))
            return np.array(poly[:2] + [(-k) ** d * a, k ** d * b])
        if k == 0.0:          # no St Venant stiffness or no warping: cubic
            c = [[x * x / 2, x ** 3 / 6], [x, x * x / 2], [1.0, x], [0.0, 1.0]][min(d, 3)] if d < 4 else [0.0, 0.0]
            return np.array(poly[:2] + c)
        # (cosh kx - 1) / k^2 and (sinh kx - kx) / k^3: x^2/2 and x^3/6 when k -> 0
        ch, sh = math.cosh(k * x), math.sinh(k * x)
        f = [[(ch - 1) / k ** 2, (sh - k * x) / k ** 3],
             [sh / k, (ch - 1) / k ** 2],
             [ch, sh / k],
             [k * sh, ch]][min(d, 3)]
        return np.array(poly[:2] + f)

    def N(self, x, d=0):
        return self._basis(x, d) @ self.Ci

    def points(self):
        """Gauss points and weights on [0, L], with more intervals when the boundary layers are thin."""
        n = max(4, int(math.ceil(self.k * self.L / 2)))
        h = self.L / n
        for m in range(n):
            for g, w in zip(GX, GWX):
                yield (m + 0.5 + 0.5 * g) * h, 0.5 * h * w


def hermite(L, x, d):
    """Derivative d of the cubic Hermite functions (w_i, w'_i, w_j, w'_j) at x."""
    s = x / L
    if d == 0:
        return np.array([1 - 3 * s * s + 2 * s ** 3, L * (s - 2 * s * s + s ** 3), 3 * s * s - 2 * s ** 3, L * (-s * s + s ** 3)])
    if d == 1:
        return np.array([(-6 * s + 6 * s * s) / L, 1 - 4 * s + 3 * s * s, (6 * s - 6 * s * s) / L, -2 * s + 3 * s * s])
    return np.array([(-6 + 12 * s) / L ** 2, (-4 + 6 * s) / L, (6 - 12 * s) / L ** 2, (-2 + 6 * s) / L])


def shear_centre_map(ys, zs):
    """S (14 x 14): shear-centre DOFs = S @ centroid DOFs."""
    S = np.eye(14)
    for e, w in ((0, 12), (6, 13)):
        S[e + 1, e + 3] = -zs
        S[e + 2, e + 3] = ys
        S[e + 5, w] = -zs
        S[e + 4, w] = -ys
    return S


def rows_v(L, x, d):
    """Row over the 14 DOFs of v^(d) (v with theta_z = v')."""
    r = np.zeros(14)
    r[V_DOFS] = hermite(L, x, d)
    return r


def rows_w(L, x, d):
    """Row over the 14 DOFs of w^(d) (w with theta_y = -w')."""
    r = np.zeros(14)
    r[W_DOFS] = hermite(L, x, d) * np.array([1, -1, 1, -1])
    return r


def rows_t(tw, x, d):
    r = np.zeros(14)
    r[TORSION] = tw.N(x, d)
    return r


def torsion_stiffness(tw, gj, eiw):
    K = np.zeros((4, 4))
    for x, w in tw.points():
        n1, n2 = tw.N(x, 1), tw.N(x, 2)
        K += w * (eiw * np.outer(n2, n2) + gj * np.outer(n1, n1))
    return K


def torque_loads(tw, loads, ys, zs):
    """Consistent nodal torques (theta_i, theta'_i, theta_j, theta'_j) of the torques about the shear centre of
    the loads: the torque mx and the transverse forces at the axis (centroid) times their lever arm."""
    p = np.zeros(4)
    L = tw.L
    for ld in loads:
        if ld["kind"] == "point":
            f = ld["p"]
            p += (f[3] + f[1] * zs - f[2] * ys) * tw.N(min(max(ld["a"], 0.0), L))
        elif ld["kind"] == "line":
            a0, a1 = ld["a0"], ld["a1"]
            if a1 <= a0:
                continue
            for g, w in zip(GX, GWX):
                x = 0.5 * (a0 + a1) + 0.5 * (a1 - a0) * g
                t = (x - a0) / (a1 - a0)
                q = ld["q0"] * (1 - t) + ld["q1"] * t
                p += 0.5 * (a1 - a0) * w * (q[3] + q[1] * zs - q[2] * ys) * tw.N(x)
    return p


def geometric(tw, L, N, My, Mz, r0sq):
    """Geometric stiffness (14 x 14, shear-centre DOFs): the axial force on v', w' and r0^2 theta', and the
    bending moments My(x), Mz(x) with the twist: U2 = integral of N/2 (v'^2 + w'^2 + r0^2 theta'^2)
    + (My v'' + Mz w'') theta (Trahair 1993, doubly symmetric; loads at the shear centre)."""
    K = np.zeros((14, 14))
    for x, w in tw.points():
        v1, w1, t1 = rows_v(L, x, 1), rows_w(L, x, 1), rows_t(tw, x, 1)
        v2, w2, t0 = rows_v(L, x, 2), rows_w(L, x, 2), rows_t(tw, x, 0)
        K += w * N * (np.outer(v1, v1) + np.outer(w1, w1) + r0sq * np.outer(t1, t1))
        my, mz = My(x), Mz(x)
        K += w * (my * (np.outer(v2, t0) + np.outer(t0, v2)) + mz * (np.outer(w2, t0) + np.outer(t0, w2)))
    return K


def _ss(a, b, c):
    """sinh(a) sinh(b) / sinh(c) for 0 <= a, b and a + b <= c, without overflow."""
    if c < 1e-8:
        return 0.0
    if c < 30:
        return math.sinh(a) * math.sinh(b) / math.sinh(c)
    return 0.5 * math.exp(a + b - c) * (1 - math.exp(-2 * a)) * (1 - math.exp(-2 * b)) / (1 - math.exp(-2 * c))


def _s1(a, c):
    """sinh(a) / sinh(c) for 0 <= a <= c."""
    if c < 1e-8:
        return 0.0
    if c < 30:
        return math.sinh(a) / math.sinh(c)
    return math.exp(a - c) * (1 - math.exp(-2 * a)) / (1 - math.exp(-2 * c))


def bimoment(k, L, B0, BL, loads, ys, zs, x):
    """Exact bimoment at x from the end bimoments and the torques about the shear centre along the element:
    B'' - k^2 B = -m(x) (from E i_w theta'''' - G i_t theta'' = m and B = -E i_w theta'')."""
    if k * L < 1e-6:                        # no St Venant stiffness: B'' = -m, a string
        g = lambda xx, xi: min(xx, xi) * (L - max(xx, xi)) / L
        b = B0 * (L - x) / L + BL * x / L
    else:
        g = lambda xx, xi: _ss(k * min(xx, xi), k * (L - max(xx, xi)), k * L) / k
        b = B0 * _s1(k * (L - x), k * L) + BL * _s1(k * x, k * L)
    for ld in loads:
        if ld["kind"] == "point":
            f = ld["p"]
            b += (f[3] + f[1] * zs - f[2] * ys) * g(x, min(max(ld["a"], 0.0), L))
        elif ld["kind"] == "line":
            a0, a1 = ld["a0"], ld["a1"]
            if a1 <= a0:
                continue
            cuts = sorted({a0, a1, min(max(x, a0), a1)})
            for lo, hi in zip(cuts[:-1], cuts[1:]):
                if hi <= lo:
                    continue
                for gg, w in zip(GX, GWX):
                    xi = 0.5 * (lo + hi) + 0.5 * (hi - lo) * gg
                    t = (xi - a0) / (a1 - a0)
                    q = ld["q0"] * (1 - t) + ld["q1"] * t
                    b += 0.5 * (hi - lo) * w * (q[3] + q[1] * zs - q[2] * ys) * g(x, xi)
    return b
