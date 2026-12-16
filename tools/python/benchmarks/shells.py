"""Benchmarks for shell elements."""
from __future__ import annotations

import math

import numpy as np

from osmf_solver.builder import Builder

from .common import Run, result


def _plate_mesh(B, prop, shape, n, a, b=None, fmap=None):
    """n x n cells on [0, a] x [0, b]; returns node grid dict (i, j) -> id in node steps and the step factor."""
    b = b or a
    quad = shape in ("quad8", "quad9", "tri6")
    f = 2 if quad else 1
    N = {}

    def node(i, j):
        if (i, j) not in N:
            x, y = a * i / (n * f), b * j / (n * f)
            N[(i, j)] = B.node(*(fmap(x, y) if fmap else (x, y, 0.0)))
        return N[(i, j)]
    for i in range(n):
        for j in range(n):
            I, J = i * f, j * f
            c = [(I, J), (I + f, J), (I + f, J + f), (I, J + f)]
            if shape == "quad4":
                B.element(shape, [node(*p) for p in c], prop)
            elif shape in ("quad8", "quad9"):
                m = [(I + 1, J), (I + 2, J + 1), (I + 1, J + 2), (I, J + 1)]
                B.element(shape, [node(*p) for p in c + m + ([(I + 1, J + 1)] if shape == "quad9" else [])], prop)
            elif shape == "tri3":
                B.element(shape, [node(*c[0]), node(*c[1]), node(*c[2])], prop)
                B.element(shape, [node(*c[0]), node(*c[2]), node(*c[3])], prop)
            else:
                for t in ((c[0], c[1], c[2]), (c[0], c[2], c[3])):
                    mids = [((t[p][0] + t[(p + 1) % 3][0]) // 2, (t[p][1] + t[(p + 1) % 3][1]) // 2) for p in range(3)]
                    B.element(shape, [node(*p) for p in list(t) + mids], prop)
    return N, n * f


def simply_supported_plate():
    """Thin square plate, simply supported, uniform load: w = 0.00406 q a^4 / D, M = 0.0479 q a^2 (Timoshenko)."""
    out = []
    E, nu, a, t, q = 2.1e11, 0.3, 4.0, 0.04, 1.0e4
    D = E * t ** 3 / (12 * (1 - nu ** 2))
    src = "Timoshenko & Woinowsky-Krieger, Theory of Plates and Shells, table 8"
    for shp, n in (("quad4", 16), ("tri3", 24), ("quad8", 8), ("quad9", 8), ("tri6", 8)):
        B = Builder(f"shell-ss-plate-{shp}")
        prop = B.shell_property(B.material(E, nu), t)
        N, m = _plate_mesh(B, prop, shp, n, a)
        for (i, j), nid in N.items():
            s = set()
            if i in (0, m) or j in (0, m):
                s.add("z")
            if i in (0, m):
                s.add("xx")       # hard simple support: no rotation about the normal of the edge... along the edge
            if j in (0, m):
                s.add("yy")
            if (i, j) == (0, 0):
                s.update(("x", "y"))
            if (i, j) == (m, 0):
                s.add("y")
            if s:
                B.support(nid, sorted(s))
        lc = B.loadcase("q")
        for e in B.elements:
            B.load("ShellFaceLoad", lc, shell=e["id"], coordinate_system="global", distribution="uniform", values={"fz": -q})
        B.task("linear_static", [B.case("q", {lc: 1.0})])
        r = Run(B)
        c = N[(m // 2, m // 2)]
        name = f"Simply supported plate {shp} {n}x{n}"
        out.append(result(name, "deflection at the centre", r.u(c)[2], -0.00406 * q * a ** 4 / D, "m", src, tol=0.03 if shp == "tri6" else 0.02))
        out.append(result(name, "moment mx at the centre", r.node_average("shell_force", c, "mx"), -0.0479 * q * a ** 2, "N.m/m", src, tol=0.04))
        out.append(result(name, "sum of reactions", r.reaction_sum()[2], q * a * a, "N", "equilibrium", tol=1e-8))
    return out


def membrane_cantilever():
    """Deep cantilever in its plane (membrane action): tip deflection by Timoshenko beam theory."""
    out = []
    E, nu, L, h, t, P = 2.1e11, 0.0, 8.0, 1.0, 0.1, 1.0e5
    I = t * h ** 3 / 12
    ref = P * L ** 3 / (3 * E * I) + P * L / (5 / 6 * E / 2 * t * h)
    for shp, n in (("quad4", 8), ("quad8", 4), ("tri6", 4), ("tri3", 32)):
        B = Builder(f"shell-membrane-cantilever-{shp}", global_restraints={"y": "fixed", "xx": "fixed", "zz": "fixed"})
        prop = B.shell_property(B.material(E, nu), t)
        N, m = _plate_mesh(B, prop, shp, n, L, h, fmap=lambda x, y: (x, 0.0, y))
        for (i, j), nid in N.items():
            if i == 0:
                B.support(nid, ["x", "z"])
        lc = B.loadcase("P")
        tip = [nid for (i, j), nid in N.items() if i == m]
        for e in B.elements:   # parabolic shear is not needed: a uniform edge traction is enough for the deflection
            pass
        for nid in tip:
            B.load("NodeLoad", lc, node=nid, coordinate_system="global", values={"fz": -P / len(tip)})
        B.task("linear_static", [B.case("P", {lc: 1.0})])
        r = Run(B)
        out.append(result(f"Membrane cantilever {shp}", "tip deflection", np.mean([r.u(nid)[2] for nid in tip]), -ref, "m",
                          "Timoshenko beam theory", tol=0.02 if shp != "tri3" else 0.10,
                          note="" if shp != "tri3" else "constant strain triangle: converges slowly in in-plane bending"))
    return out


def scordelis_lo():
    """Scordelis-Lo barrel roof: vertical deflection at the middle of the free edge, 0.3024 (MacNeal & Harder)."""
    out = []
    E, nu, R, L, t, q = 4.32e8, 0.0, 25.0, 50.0, 0.25, 90.0
    th = math.radians(40)
    for shp, n in (("quad4", 16), ("quad4", 32), ("tri3", 32), ("quad8", 8)):
        B = Builder(f"shell-scordelis-lo-{shp}-{n}")
        prop = B.shell_property(B.material(E, nu), t)
        # quarter: x along the axis (0 = diaphragm end, L/2 = symmetry), angle from the crown (0) to the free edge
        N, m = _plate_mesh(B, prop, shp, n, L / 2, th, fmap=lambda x, a: (x, R * math.sin(a), R * math.cos(a)))
        for (i, j), nid in N.items():
            s = set()
            if i == 0:
                s.update(("y", "z"))                # rigid diaphragm
            if i == m:
                s.update(("x", "yy", "zz"))         # symmetry at mid-span
            if j == 0:
                s.update(("y", "xx", "zz"))         # symmetry at the crown
            if s:
                B.support(nid, sorted(s))
        lc = B.loadcase("q")
        for e in B.elements:
            B.load("ShellFaceLoad", lc, shell=e["id"], coordinate_system="global", distribution="uniform", values={"fz": -q})
        B.task("linear_static", [B.case("q", {lc: 1.0})])
        r = Run(B)
        out.append(result(f"Scordelis-Lo roof {shp} {n}x{n}", "uz at the middle of the free edge", r.u(N[(m, m)])[2], -0.3024, "m",
                          "MacNeal & Harder 1985: 0.3024", tol=0.03 if (shp, n) != ("quad4", 16) else 0.05))
    return out


def plate_buckling():
    """Simply supported square plate under uniaxial compression: N_cr = 4 pi^2 D / a^2."""
    E, nu, a, t = 2.1e11, 0.3, 2.0, 0.01
    D = E * t ** 3 / (12 * (1 - nu ** 2))
    n = 16
    B = Builder("shell-plate-buckling")
    prop = B.shell_property(B.material(E, nu), t)
    N, m = _plate_mesh(B, prop, "quad4", n, a)
    for (i, j), nid in N.items():
        s = set()
        if i in (0, m) or j in (0, m):
            s.add("z")
        if i == 0:
            s.add("x")
        if j == 0:
            s.add("y")
        if s:
            B.support(nid, sorted(s))
    lc = B.loadcase("N")
    for (i, j), nid in N.items():
        if i == m:
            w = (0.5 if j in (0, m) else 1.0) * a / n
            B.load("NodeLoad", lc, node=nid, coordinate_system="global", values={"fx": -1.0e3 * w})
    B.task("linear_buckling", [B.case("N", {lc: 1.0})], modes=1)
    r = Run(B)
    lam = r.case().subs[0][0]["load_factor"]
    return [result("Plate buckling quad4 16x16", "critical load factor", lam, 4 * math.pi ** 2 * D / a ** 2 / 1.0e3, "-", "Timoshenko & Gere: k = 4", tol=0.02)]


BENCHMARKS = [simply_supported_plate, membrane_cantilever, scordelis_lo, plate_buckling]
