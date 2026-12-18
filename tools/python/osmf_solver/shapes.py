"""Shape functions, node orders (VTK) and quadrature of the continuum shapes."""
from __future__ import annotations

import itertools
from functools import lru_cache

import numpy as np


def _gl(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1), 0.5 * w          # on [0, 1]


def _tri_rule(n):
    """Duffy rule on the unit triangle, exact to degree 2n - 2."""
    x, w = _gl(n)
    pts, wts = [], []
    for (a, wa), (b, wb) in itertools.product(zip(x, w), repeat=2):
        pts.append((a, b * (1 - a)))
        wts.append(wa * wb * (1 - a))
    return np.array(pts), np.array(wts)


def _tet_rule(n):
    x, w = _gl(n)
    pts, wts = [], []
    for (a, wa), (b, wb), (c, wc) in itertools.product(zip(x, w), repeat=3):
        pts.append((a, b * (1 - a), c * (1 - a) * (1 - b)))
        wts.append(wa * wb * wc * (1 - a) ** 2 * (1 - b))
    return np.array(pts), np.array(wts)


def _cube_rule(n, dim):
    x, w = np.polynomial.legendre.leggauss(n)
    pts = np.array(list(itertools.product(x, repeat=dim)))
    wts = np.array([np.prod(c) for c in itertools.product(w, repeat=dim)])
    return pts, wts


def _wedge_rule(nt, nz):
    tp, tw = _tri_rule(nt)
    x, w = np.polynomial.legendre.leggauss(nz)
    pts = np.array([(a, b, z) for (a, b) in tp for z in x])
    wts = np.array([wa * wz for wa in tw for wz in w])
    return pts, wts


TET4 = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
TET_E = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
HEX8 = [(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1), (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)]
HEX_E = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)]
WED6 = [(0, 0, -1), (1, 0, -1), (0, 1, -1), (0, 0, 1), (1, 0, 1), (0, 1, 1)]
WED_E = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]
TRI3 = [(0, 0), (1, 0), (0, 1)]
TRI_E = [(0, 1), (1, 2), (2, 0)]
QUAD4 = [(-1, -1), (1, -1), (1, 1), (-1, 1)]
QUAD_E = [(0, 1), (1, 2), (2, 3), (3, 0)]


def _mid(c, edges):
    return list(c) + [tuple((np.array(c[a]) + np.array(c[b])) / 2) for a, b in edges]


def _mono(*sets):
    return [tuple(e) for e in sets]


M1 = lambda d: [tuple(int(i == j) for j in range(d)) for i in range(d)]
SHAPES = {
    "tet4": dict(nodes=TET4, mono=[(0, 0, 0)] + M1(3), rule=lambda: _tet_rule(2), corners=4,
                 faces=[(0, 1, 3), (1, 2, 3), (2, 0, 3), (0, 2, 1)]),
    "tet10": dict(nodes=_mid(TET4, TET_E), rule=lambda: _tet_rule(3), corners=4,
                  mono=[(0, 0, 0)] + M1(3) + [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (0, 1, 1), (1, 0, 1)],
                  faces=[(0, 1, 3), (1, 2, 3), (2, 0, 3), (0, 2, 1)]),
    "hex8": dict(nodes=HEX8, mono=list(itertools.product((0, 1), repeat=3)), rule=lambda: _cube_rule(2, 3), corners=8,
                 faces=[(0, 4, 7, 3), (1, 2, 6, 5), (0, 1, 5, 4), (3, 7, 6, 2), (0, 3, 2, 1), (4, 5, 6, 7)]),
    "hex20": dict(nodes=_mid(HEX8, HEX_E), rule=lambda: _cube_rule(3, 3), corners=8,
                  mono=list(itertools.product((0, 1), repeat=3))
                  + [(2, b, c) for b in (0, 1) for c in (0, 1)] + [(a, 2, c) for a in (0, 1) for c in (0, 1)]
                  + [(a, b, 2) for a in (0, 1) for b in (0, 1)],
                  faces=[(0, 4, 7, 3), (1, 2, 6, 5), (0, 1, 5, 4), (3, 7, 6, 2), (0, 3, 2, 1), (4, 5, 6, 7)]),
    # hex20 with 2 x 2 x 2 points (reduced integration, Solid Property osmf_solver.solid_formulation "reduced_integration")
    "hex20r": dict(nodes=_mid(HEX8, HEX_E), rule=lambda: _cube_rule(2, 3), corners=8,
                   mono=list(itertools.product((0, 1), repeat=3))
                   + [(2, b, c) for b in (0, 1) for c in (0, 1)] + [(a, 2, c) for a in (0, 1) for c in (0, 1)]
                   + [(a, b, 2) for a in (0, 1) for b in (0, 1)],
                   faces=[(0, 4, 7, 3), (1, 2, 6, 5), (0, 1, 5, 4), (3, 7, 6, 2), (0, 3, 2, 1), (4, 5, 6, 7)]),
    "wedge6": dict(nodes=WED6, mono=[(a, b, c) for (a, b) in [(0, 0), (1, 0), (0, 1)] for c in (0, 1)],
                   rule=lambda: _wedge_rule(2, 2), corners=6,
                   faces=[(0, 1, 2), (3, 5, 4), (0, 3, 4, 1), (1, 4, 5, 2), (2, 5, 3, 0)]),
    "wedge15": dict(nodes=_mid(WED6, WED_E), rule=lambda: _wedge_rule(3, 3), corners=6,
                    mono=[(a, b, c) for (a, b) in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)] for c in (0, 1)]
                    + [(a, b, 2) for (a, b) in [(0, 0), (1, 0), (0, 1)]],
                    faces=[(0, 1, 2), (3, 5, 4), (0, 3, 4, 1), (1, 4, 5, 2), (2, 5, 3, 0)]),
    "tri3": dict(nodes=TRI3, mono=[(0, 0), (1, 0), (0, 1)], rule=lambda: _tri_rule(2), corners=3),
    "tri6": dict(nodes=_mid(TRI3, TRI_E), mono=[(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)], rule=lambda: _tri_rule(3), corners=3),
    "quad4": dict(nodes=QUAD4, mono=list(itertools.product((0, 1), repeat=2)), rule=lambda: _cube_rule(2, 2), corners=4),
    "quad8": dict(nodes=_mid(QUAD4, QUAD_E), rule=lambda: _cube_rule(3, 2), corners=4,
                  mono=list(itertools.product((0, 1), repeat=2)) + [(2, 0), (2, 1), (0, 2), (1, 2)]),
    "quad9": dict(nodes=_mid(QUAD4, QUAD_E) + [(0.0, 0.0)], rule=lambda: _cube_rule(3, 2), corners=4,
                  mono=list(itertools.product((0, 1, 2), repeat=2))),
}


class Shape:
    def __init__(self, name):
        s = SHAPES[name]
        self.name = name
        self.nat = np.array(s["nodes"], float)
        self.dim = self.nat.shape[1]
        self.nn = len(self.nat)
        self.exp = np.array(s["mono"], int)
        V = self._mono(self.nat)
        self.C = np.linalg.inv(V)             # N = mono(xi) @ C
        self.gp, self.gw = s["rule"]()
        self.corners = s["corners"]
        self.faces = s.get("faces", [])
        self.Ng = self.N(self.gp)
        self.dNg = self.dN(self.gp)
        self.Nn = self.N(self.nat)
        self.dNn = self.dN(self.nat)

    def _mono(self, xi):
        xi = np.atleast_2d(xi)
        return np.prod(xi[:, None, :] ** self.exp[None, :, :], axis=2)

    def N(self, xi):
        return self._mono(xi) @ self.C

    def dN(self, xi):
        """dN/dxi: (points, dim, nodes)."""
        xi = np.atleast_2d(xi)
        out = np.zeros((len(xi), self.dim, self.nn))
        for d in range(self.dim):
            e = self.exp.copy()
            c = e[:, d].astype(float)
            e[:, d] = np.maximum(e[:, d] - 1, 0)
            m = np.prod(xi[:, None, :] ** e[None, :, :], axis=2) * c[None, :]
            out[:, d, :] = m @ self.C
        return out

    def face_nodes(self, k):
        """Local node numbers of face k (1-based): corners in order, then the midside nodes of its edges."""
        c = list(self.faces[k - 1])
        out = list(c)
        for a, b in zip(c, c[1:] + c[:1]):
            m = (self.nat[a] + self.nat[b]) / 2
            hit = np.flatnonzero(np.linalg.norm(self.nat - m, axis=1) < 1e-9)
            if len(hit):
                out.append(int(hit[0]))
        return out


def _pyramid_rule(n):
    """Rule on the pyramid with base [-1, 1]^2 at zeta = 0 and apex at zeta = 1 (collapsed cube)."""
    x, w = np.polynomial.legendre.leggauss(n)
    c, wc = _gl(n + 1)
    pts, wts = [], []
    for (a, wa), (b, wb), (z, wz) in itertools.product(zip(x, w), zip(x, w), zip(c, wc)):
        pts.append((a * (1 - z), b * (1 - z), z))
        wts.append(wa * wb * wz * (1 - z) ** 2)
    return np.array(pts), np.array(wts)


class Pyramid5(Shape):
    """Five-node pyramid, VTK order: the base counter-clockwise, then the apex. Rational shape functions."""
    SIG = np.array([(-1, -1), (1, -1), (1, 1), (-1, 1)], float)

    def __init__(self):
        self.name = "pyramid5"
        self.nat = np.array([(-1, -1, 0), (1, -1, 0), (1, 1, 0), (-1, 1, 0), (0, 0, 1)], float)
        self.dim, self.nn, self.corners = 3, 5, 5
        self.faces = [(0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)]
        self.gp, self.gw = _pyramid_rule(2)
        self.Ng, self.dNg = self.N(self.gp), self.dN(self.gp)
        self.Nn, self.dNn = self.N(self.nat), self.dN(self.nat)

    @staticmethod
    def _r(xi):
        xi = np.atleast_2d(np.asarray(xi, float))
        x, y, z = xi[:, 0], xi[:, 1], xi[:, 2]
        d = 1 - z
        ok = d > 1e-12
        inv = np.where(ok, 1 / np.where(ok, d, 1.0), 0.0)
        return x, y, z, inv

    def N(self, xi):
        x, y, z, inv = self._r(xi)
        out = np.zeros((len(x), 5))
        for i, (sx, sy) in enumerate(self.SIG):
            out[:, i] = 0.25 * ((1 + sx * x) * (1 + sy * y) - z + sx * sy * x * y * z * inv)
        out[:, 4] = z
        return out

    def dN(self, xi):
        x, y, z, inv = self._r(xi)
        out = np.zeros((len(x), 3, 5))
        for i, (sx, sy) in enumerate(self.SIG):
            out[:, 0, i] = 0.25 * (sx * (1 + sy * y) + sx * sy * y * z * inv)
            out[:, 1, i] = 0.25 * (sy * (1 + sx * x) + sx * sy * x * z * inv)
            out[:, 2, i] = 0.25 * (-1 + sx * sy * x * y * inv * inv)
        out[:, 2, 4] = 1.0
        return out


@lru_cache(maxsize=None)
def shape(name):
    return Pyramid5() if name == "pyramid5" else Shape(name)


def face_shape(n):
    return shape({3: "tri3", 6: "tri6", 4: "quad4", 8: "quad8", 9: "quad9"}[n])
