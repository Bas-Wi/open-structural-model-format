"""Two-node beam element by the flexibility method.

The element is formulated on the member axis (node + offset) in its own local axes.
Section forces follow results.md: they act on the cut face with outward normal +x.
Stiffness and fixed-end forces come from the flexibility of the cantilever fixed at I,
so shear deformation, taper and partial loads are exact (up to the Gauss integration).
"""
from __future__ import annotations

import numpy as np

GP4, GW4 = np.polynomial.legendre.leggauss(4)
GP3, GW3 = np.polynomial.legendre.leggauss(3)


def skew(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0.0]])


def B_matrix(L, x):
    """Section forces at x from an end force at J (cantilever fixed at I)."""
    B = np.eye(6)
    B[4, 2] = -(L - x)
    B[5, 1] = (L - x)
    return B


def load_resultant(loads, lo, hi, about, include_hi=True):
    """Resultant [F, M about `about`] of the loads between lo and hi (local member axes)."""
    r = np.zeros(6)
    for ld in loads:
        if ld["kind"] == "point":
            a = ld["a"]
            inside = (lo - 1e-12 <= a <= hi + 1e-12) if include_hi else (lo - 1e-12 <= a < hi - 1e-12)
            if inside:
                p = ld["p"]
                r[:3] += p[:3]
                r[3:] += p[3:] + (a - about) * np.array([0.0, -p[2], p[1]])
        elif ld["kind"] == "line":
            a0, a1 = max(ld["a0"], lo), min(ld["a1"], hi)
            if a1 <= a0:
                continue
            span = ld["a1"] - ld["a0"]
            for gp, gw in zip(GP3, GW3):
                a = 0.5 * (a0 + a1) + 0.5 * (a1 - a0) * gp
                w = 0.5 * (a1 - a0) * gw
                t = (a - ld["a0"]) / span
                q = ld["q0"] * (1 - t) + ld["q1"] * t
                r[:3] += w * q[:3]
                r[3:] += w * (q[3:] + (a - about) * np.array([0.0, -q[2], q[1]]))
    return r


def imposed_strain(loads, x):
    e = np.zeros(6)
    for ld in loads:
        if ld["kind"] == "strain" and ld["a0"] - 1e-12 <= x <= ld["a1"] + 1e-12:
            e += ld["e"]
    return e


class BeamElement:
    """One beam2 element. `stiff(x)` returns (EA, GAy, GAz, GJ, EIy, EIz); None for a shear area means rigid in shear."""

    def __init__(self, L, stiff, axial_only=False, tapered=False):
        self.L = L
        self.stiff = stiff
        self.axial_only = axial_only
        self.tapered = tapered
        self.Tr = np.eye(6)
        self.Tr[1, 5] = L
        self.Tr[2, 4] = -L
        self._KJJ = None

    def flex(self, x):
        ea, gay, gaz, gj, eiy, eiz = self.stiff(x)
        c = np.zeros(6)
        c[0] = 1 / ea
        if not self.axial_only:
            c[1] = 1 / gay if gay else 0.0
            c[2] = 1 / gaz if gaz else 0.0
            c[3] = 1 / gj if gj else 0.0
            c[4] = 1 / eiy
            c[5] = 1 / eiz
        return c

    def _intervals(self, breaks=()):
        pts = sorted({0.0, self.L, *[b for b in breaks if 0 < b < self.L]})
        out = []
        n = 8 if self.tapered else 1
        for a, b in zip(pts[:-1], pts[1:]):
            for k in range(n):
                out.append((a + (b - a) * k / n, a + (b - a) * (k + 1) / n))
        return out

    def KJJ(self):
        if self._KJJ is None:
            F = np.zeros((6, 6))
            for a, b in self._intervals():
                for gp, gw in zip(GP4, GW4):
                    x = 0.5 * (a + b) + 0.5 * (b - a) * gp
                    B = B_matrix(self.L, x)
                    F += 0.5 * (b - a) * gw * (B.T * self.flex(x)) @ B
            K = np.zeros((6, 6))
            if self.axial_only:
                K[0, 0] = 1 / F[0, 0]
            else:
                act = [i for i in range(6) if F[i, i] > 0]
                K[np.ix_(act, act)] = np.linalg.inv(F[np.ix_(act, act)])
            self._KJJ = K
        return self._KJJ

    def stiffness(self):
        K = self.KJJ()
        Tr = self.Tr
        return np.block([[Tr.T @ K @ Tr, -Tr.T @ K], [-K @ Tr, K]])

    def fixed_end(self, loads):
        """End forces on the element with both ends clamped (12, local)."""
        if not loads:
            return np.zeros(12)
        L = self.L
        breaks = []
        for ld in loads:
            breaks += [ld["a"]] if ld["kind"] == "point" else [ld["a0"], ld["a1"]]
        u0 = np.zeros(6)
        for a, b in self._intervals(breaks):
            for gp, gw in zip(GP4, GW4):
                x = 0.5 * (a + b) + 0.5 * (b - a) * gp
                S0 = load_resultant(loads, x, L, x)
                u0 += 0.5 * (b - a) * gw * B_matrix(L, x).T @ (self.flex(x) * S0 + self._e0(loads, x))
        fJ = -self.KJJ() @ u0
        fI = -self.Tr.T @ fJ - load_resultant(loads, 0.0, L, 0.0)
        return np.concatenate([fI, fJ])

    def _e0(self, loads, x):
        e = imposed_strain(loads, x)
        if self.axial_only:
            e[1:] = 0
        return e

    def section_forces(self, f_end, loads, positions):
        """Section forces [n vy vz mt my mz] at relative positions, from the end forces on the element."""
        L = self.L
        FI, MI = f_end[:3], f_end[3:6]
        out = np.zeros((len(positions), 6))
        for k, s in enumerate(positions):
            x = s * L
            r = load_resultant(loads, 0.0, x, x, include_hi=(s >= 1.0 - 1e-12))
            out[k, :3] = -FI - r[:3]
            out[k, 3:] = -MI - np.array([0.0, x * FI[2], -x * FI[1]]) - r[3:]
        return out


def geometric_stiffness(L, N, axial_only=False):
    """Consistent geometric stiffness (12x12, local) for an axial force N, tension positive."""
    Kg = np.zeros((12, 12))
    if axial_only:
        for a in (1, 2):
            i, j = a, 6 + a
            Kg[i, i] = Kg[j, j] = N / L
            Kg[i, j] = Kg[j, i] = -N / L
        return Kg
    c = N / (30 * L)
    xy = np.array([[36, 3 * L, -36, 3 * L], [3 * L, 4 * L * L, -3 * L, -L * L],
                   [-36, -3 * L, 36, -3 * L], [3 * L, -L * L, -3 * L, 4 * L * L]]) * c
    s = np.array([1, -1, 1, -1.0])
    xz = xy * np.outer(s, s)
    iy = [1, 5, 7, 11]
    iz = [2, 4, 8, 10]
    Kg[np.ix_(iy, iy)] = xy
    Kg[np.ix_(iz, iz)] = xz
    return Kg


def condense(K, f, released):
    """Static condensation of released local DOFs. Returns K_c, f_c and the recovery matrix T (u_full = T u)."""
    n = K.shape[0]
    T = np.eye(n)
    if not released:
        return K, f, T, np.zeros(n)
    r = list(released)
    Krr_inv = np.linalg.pinv(K[np.ix_(r, r)], rcond=1e-12)
    T[r, :] = -Krr_inv @ K[r, :]
    T[np.ix_(r, r)] = 0.0
    u0 = np.zeros(n)
    u0[r] = -Krr_inv @ f[r]           # released displacements with the nodes held
    Kc = T.T @ K @ T
    fc = T.T @ (f + K @ u0)
    return Kc, fc, T, u0
