"""Corotational kinematics for beams and flat shells: large displacements and rotations, small strains.

The element keeps its linear local stiffness K_l. Its frame follows the nodes; the local deformations d(q)
are what is left of the node positions and node rotations in that frame. The internal force is J^T K_l d with
J = dd/dq, and the tangent J^T K_l J + sum_m f_m d2d_m/dq2. J and the second derivatives are taken by central
differences on d, evaluated for all perturbations in one batch, so the force is the exact derivative of the
strain energy for any choice of frame. Rotational variables are spins: a node rotation is updated as
R <- exp(dtheta) R.
"""
from __future__ import annotations

import numpy as np

H = 1e-4


def expm(v):
    """Rotation matrix of rotation vectors (..., 3)."""
    v = np.asarray(v, float)
    th = np.linalg.norm(v, axis=-1)[..., None, None]
    K = np.zeros(v.shape[:-1] + (3, 3))
    K[..., 0, 1], K[..., 0, 2] = -v[..., 2], v[..., 1]
    K[..., 1, 0], K[..., 1, 2] = v[..., 2], -v[..., 0]
    K[..., 2, 0], K[..., 2, 1] = -v[..., 1], v[..., 0]
    small = th < 1e-8
    ths = np.where(small, 1.0, th)
    a = np.where(small, 1.0 - th ** 2 / 6, np.sin(ths) / ths)
    b = np.where(small, 0.5 - th ** 2 / 24, (1 - np.cos(ths)) / ths ** 2)
    return np.eye(3) + a * K + b * (K @ K)


def logm_small(R):
    """Rotation vectors (..., 3) of rotation matrices with an angle below 90 degrees."""
    ax = 0.5 * np.stack([R[..., 2, 1] - R[..., 1, 2], R[..., 0, 2] - R[..., 2, 0], R[..., 1, 0] - R[..., 0, 1]], axis=-1)
    s = np.linalg.norm(ax, axis=-1, keepdims=True)
    s = np.minimum(s, 1.0)
    f = np.where(s < 1e-8, 1.0 + s ** 2 / 6, np.arcsin(s) / np.where(s < 1e-8, 1.0, s))
    return ax * f


def logm(R):
    """Rotation vector of one rotation matrix, any angle."""
    c = np.clip(0.5 * (np.trace(R) - 1), -1.0, 1.0)
    th = np.arccos(c)
    ax = 0.5 * np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])
    if th < 1e-8:
        return ax
    if np.pi - th < 1e-6:
        A = 0.5 * (R + np.eye(3))
        i = int(np.argmax(np.diag(A)))
        n = A[i] / np.sqrt(A[i, i])
        if n @ ax < 0:
            n = -n
        return th * n
    return ax * th / np.sin(th)


def _unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


class Corot:
    """One corotational element.

    X0     (n, 3) node positions of the undeformed element
    R0     (3, 3) rows: its local axes
    Kl     (6n, 6n) local stiffness on [u v w rx ry rz] per node
    kind   'beam', 'tri' or 'quad' (the corner nodes come first)
    off    (n, 3) rigid offsets from the node to the element end, global, undeformed (beams)
    post   optional matrix applied to the local deformations before Kl (shell eccentricity)
    """

    def __init__(self, X0, R0, Kl, kind, off=None, post=None):
        self.X0, self.R0, self.Kl, self.kind = np.asarray(X0, float), np.asarray(R0, float), Kl, kind
        self.n = n = len(X0)
        self.off = None if off is None or not np.any(off) else np.asarray(off, float)
        self.post = post
        self.size = float(np.linalg.norm(self.X0.max(axis=0) - self.X0.min(axis=0)))
        eye = np.tile(np.eye(3), (1, n, 1, 1))
        self.M = np.eye(3)
        Rg0 = self._geo(self.X0[None] + (0 if self.off is None else self.off[None]), eye)[0]
        self.M = self.R0 @ Rg0.T
        P0 = self.X0 + (0 if self.off is None else self.off)
        self.L0 = (P0 - P0.mean(axis=0)) @ self.R0.T            # local coordinates of the element points
        nd = 6 * n
        ht, hr = H * self.size, H
        self.h = np.tile([ht, ht, ht, hr, hr, hr], n)
        dx = np.zeros((2 * nd, n, 3))
        dR = np.tile(np.eye(3), (2 * nd, n, 1, 1))
        for p in range(nd):
            a, k = divmod(p, 6)
            for s, sign in ((0, 1.0), (1, -1.0)):
                if k < 3:
                    dx[2 * p + s, a, k] = sign * ht
                else:
                    v = np.zeros(3)
                    v[k - 3] = sign * hr
                    dR[2 * p + s, a] = expm(v)
        self.dx, self.dR = dx, dR

    def _geo(self, P, R):
        """Geometric frame (B, 3, 3), rows are axes, from element points P (B, n, 3) and node rotations R."""
        if self.kind == "beam":
            e1 = _unit(P[:, 1] - P[:, 0])
            y0 = self.R0[1]
            q = R[:, 0] @ y0 + R[:, 1] @ y0
            e3 = _unit(np.cross(e1, q))
            e2 = np.cross(e3, e1)
        else:
            if self.kind == "tri":
                a, b = P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]
                d = a
            else:
                a, b = P[:, 2] - P[:, 0], P[:, 3] - P[:, 1]
                d = P[:, 1] + P[:, 2] - P[:, 0] - P[:, 3]
            e3 = _unit(np.cross(a, b))
            e1 = _unit(d - np.einsum("bi,bi->b", d, e3)[:, None] * e3)
            e2 = np.cross(e3, e1)
        return np.einsum("ij,bjk->bik", self.M, np.stack([e1, e2, e3], axis=1))

    def local(self, x, R):
        """Local deformations (B, 6n) of node positions x (B, n, 3) and node rotations R (B, n, 3, 3)."""
        P = x if self.off is None else x + np.einsum("bnij,nj->bni", R, self.off)
        E = self._geo(P, R)
        c = P.mean(axis=1, keepdims=True)
        t = np.einsum("bij,bnj->bni", E, P - c) - self.L0
        Th = np.einsum("bij,bnjk,lk->bnil", E, R, self.R0)
        r = logm_small(Th)
        d = np.concatenate([t, r], axis=2).reshape(len(x), -1)
        return d if self.post is None else d @ self.post.T

    def state(self, x, R, tangent=True, law=None):
        """d, global force (6n) and tangent (6n, 6n) at node positions x (n, 3) and node rotations R (n, 3, 3).
        law(d) -> (local force, local tangent) replaces the linear law Kl d (material nonlinearity)."""
        nd = 6 * self.n
        d0 = self.local(x[None], R[None])[0]
        x1 = x[None] + self.dx
        R1 = self.dR @ R[None]
        d1 = self.local(x1, R1)
        J = ((d1[0::2] - d1[1::2]) / (2 * self.h[:, None])).T          # (m, i)
        if law is None:
            fl, Kl = self.Kl @ d0, self.Kl
        else:
            fl, Kl = law(d0)
        f = J.T @ fl
        if not tangent:
            return d0, fl, f, None
        K = J.T @ Kl @ J
        if np.any(fl):
            # second level: g = fl . d at all pairs of perturbations
            x2 = (x1[:, None] + self.dx[None]).reshape(-1, self.n, 3)
            R2 = (self.dR[None] @ R1[:, None]).reshape(-1, self.n, 3, 3)
            g = (self.local(x2, R2) @ fl).reshape(2 * nd, 2 * nd)       # [state j, perturbation i]
            Ji = (g[:, 0::2] - g[:, 1::2]) / (2 * self.h[None, :])      # (state j, i)
            Kg = ((Ji[0::2] - Ji[1::2]) / (2 * self.h[:, None])).T      # (i, j)
            K = K + Kg
        return d0, fl, f, K
