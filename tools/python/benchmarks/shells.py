"""Benchmarks for shell elements."""
from __future__ import annotations

import math

import numpy as np

from osmf_solver.builder import Builder

from .common import Run, result

REAL = {"mitc4": "quad4", "mitc9": "quad9"}


def _form(shp):
    """Shell Property keys: "mitc4" / "mitc9" are a quad4 / quad9 with the curved MITC formulation (osmf_solver.mitc)."""
    return {"extensions": {"osmf_solver": {"shell_formulation": shp}}} if shp in REAL else {}


def _plate_mesh(B, prop, shape, n, a, b=None, fmap=None):
    """n x n cells on [0, a] x [0, b]; returns node grid dict (i, j) -> id in node steps and the step factor."""
    b = b or a
    shape = REAL.get(shape, shape)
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
    for shp, n in (("quad4", 16), ("tri3", 24), ("quad8", 8), ("quad9", 8), ("tri6", 8), ("mitc4", 16), ("mitc9", 8)):
        B = Builder(f"shell-ss-plate-{shp}")
        prop = B.shell_property(B.material(E, nu), t, **_form(shp))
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
    for shp, n in (("quad4", 8), ("quad8", 4), ("tri6", 4), ("tri3", 32), ("mitc4", 8), ("mitc9", 4)):
        B = Builder(f"shell-membrane-cantilever-{shp}", global_restraints={"y": "fixed", "xx": "fixed", "zz": "fixed"})
        prop = B.shell_property(B.material(E, nu), t, **_form(shp))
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
    for shp, n in (("quad4", 16), ("quad4", 32), ("tri3", 32), ("quad8", 8), ("mitc4", 16), ("mitc4", 32), ("mitc9", 8)):
        B = Builder(f"shell-scordelis-lo-{shp}-{n}")
        prop = B.shell_property(B.material(E, nu), t, **_form(shp))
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
    out = []
    for shp, n in (("quad4", 16), ("mitc4", 16), ("mitc9", 8)):
        B = Builder("shell-plate-buckling" + ("" if shp == "quad4" else f"-{shp}"))
        prop = B.shell_property(B.material(E, nu), t, **_form(shp))
        N, m = _plate_mesh(B, prop, shp, n, a)
        lc = B.loadcase("N")
        w = _edge_weights(m, REAL.get(shp, shp) == "quad9")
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
            if i == m:
                B.load("NodeLoad", lc, node=nid, coordinate_system="global", values={"fx": -1.0e3 * a * w[j]})
        B.task("linear_buckling", [B.case("N", {lc: 1.0})], modes=1)
        r = Run(B)
        lam = r.case().subs[0][0]["load_factor"]
        out.append(result(f"Plate buckling {shp} {n}x{n}", "critical load factor", lam, 4 * math.pi ** 2 * D / a ** 2 / 1.0e3, "-",
                          "Timoshenko & Gere: k = 4", tol=0.02))
    return out

# ---------------------------------------------------------------- NAFEMS linear elastic tests (LE1, LE2, LE3, LE5, LE6)

NAFEMS_LE = "The Standard NAFEMS Benchmarks, rev. 3 (1990)"


def _param_mesh(B, prop, shape, ni, nj, fmap, **cols):
    """ni x nj cells on the unit square, mapped to space by fmap(s, t). Returns {(i, j): node id} in node steps
    and the number of node steps (mi, mj). Nodes at the same position are shared through `cols`-free merging
    by grid index only. Shape "mitc4" is a quad4 (its formulation is set on the Shell Property)."""
    shape = REAL.get(shape, shape)
    f = 2 if shape in ("quad8", "quad9", "tri6") else 1
    N = {}

    def node(i, j):
        if (i, j) not in N:
            N[(i, j)] = B.node(*fmap(i / (ni * f), j / (nj * f)))
        return N[(i, j)]
    for i in range(ni):
        for j in range(nj):
            I, J = i * f, j * f
            c = [(I, J), (I + f, J), (I + f, J + f), (I, J + f)]
            if shape == "quad4":
                B.element(shape, [node(*p) for p in c], prop, **cols)
            elif shape in ("quad8", "quad9"):
                m = [(I + 1, J), (I + 2, J + 1), (I + 1, J + 2), (I, J + 1)] + ([(I + 1, J + 1)] if shape == "quad9" else [])
                B.element(shape, [node(*p) for p in c + m], prop, **cols)
            else:
                B.element(shape, [node(*c[0]), node(*c[1]), node(*c[2])], prop, **cols)
                B.element(shape, [node(*c[0]), node(*c[2]), node(*c[3])], prop, **cols)
    return N, ni * f, nj * f


def _edge_weights(n_steps, quadratic):
    """Consistent nodal weights of a uniform line load on a straight row of element edges (sum = 1)."""
    if not quadratic:
        w = np.ones(n_steps + 1)
        w[[0, -1]] = 0.5
    else:
        w = np.array([(1 if k in (0, n_steps) else 2) if k % 2 == 0 else 4 for k in range(n_steps + 1)], float)
    return w / w.sum()


def _line_weights(xs, quadratic):
    """Consistent nodal forces of a unit uniform line load on a straight row of element edges with nodes at xs
    (mid-side nodes halfway for quadratic edges): sum = total length."""
    w = np.zeros(len(xs))
    step = 2 if quadratic else 1
    for k in range(0, len(xs) - 1, step):
        h = xs[k + step] - xs[k]
        if quadratic:
            w[k] += h / 6
            w[k + 1] += 4 * h / 6
            w[k + 2] += h / 6
        else:
            w[k] += h / 2
            w[k + 1] += h / 2
    return w


def nafems_le1():
    """NAFEMS LE1: elliptic membrane under outward edge pressure 10 MPa, sigma_yy at D (2, 0) = 92.7 MPa."""
    out = []
    E, nu, t, p = 2.1e11, 0.3, 0.1, 1.0e7

    def ell(s, th):
        a, b = 2.0 + 1.25 * s, 1.0 + 1.75 * s
        return a * math.cos(th), b * math.sin(th)
    for shp, ni, nj in (("quad4", 16, 24), ("quad4", 32, 48), ("quad8", 16, 24), ("mitc4", 32, 48), ("mitc9", 16, 24)):
        B = Builder(f"nafems-le1-{shp}-{ni}x{nj}", global_restraints={"z": "fixed", "xx": "fixed", "yy": "fixed"})
        prop = B.shell_property(B.material(E, nu), t, **_form(shp))
        # s: from the inner ellipse (0) to the outer (1), with the cells graded towards D; t: angle 0 .. 90 degrees
        fmap = lambda s, a: (*ell(s ** 1.5, a * math.pi / 2), 0.0)
        N, mi, mj = _param_mesh(B, prop, shp, ni, nj, fmap)
        for (i, j), nid in N.items():
            if j == 0:
                B.support(nid, ["y"])
            if j == mj:
                B.support(nid, ["x"])
        lc = B.loadcase("p")
        f = 2 if REAL.get(shp, shp) in ("quad8", "quad9") else 1
        # edge 2 of each element on the outer ellipse: traction p n (n the outward normal of the ellipse)
        for k, e in enumerate(B.elements):
            if k % nj != nj - 1 and False:
                pass
        A, Bb = 3.25, 2.75
        for e in B.elements:
            pos = [B.nodes["position"][B.nodes["id"].index(n)] for n in e["nodes"][:4]]
            for ed in range(4):
                P, Q = np.array(pos[ed][:2]), np.array(pos[(ed + 1) % 4][:2])
                on = lambda X: abs((X[0] / A) ** 2 + (X[1] / Bb) ** 2 - 1) < 1e-9
                if on(P) and on(Q):
                    nrm = lambda X: (lambda v: v / np.linalg.norm(v))(np.array([X[0] / A ** 2, X[1] / Bb ** 2]))
                    v0, v1 = p * t * nrm(P), p * t * nrm(Q)
                    B.load("ShellEdgeLoad", lc, shell=e["id"], edge=ed + 1, coordinate_system="global",
                           values_start={"fx": float(v0[0]), "fy": float(v0[1])}, values_end={"fx": float(v1[0]), "fy": float(v1[1])})
        B.task("linear_static", [B.case("p", {lc: 1.0})])
        r = Run(B)
        D = N[(0, 0)]
        out.append(result(f"NAFEMS LE1 {shp} {ni}x{nj}", "sigma_yy at D", r.node_average("shell_force", D, "ny") / t / 1e6, 92.7,
                          "MPa", f"{NAFEMS_LE}, test LE1: 92.7 MPa", tol=0.02))
    return out


def nafems_le2():
    """NAFEMS LE2: cylindrical shell patch (R = 1 m, 30 degrees, 0.5 m long, t = 10 mm), clamped on one straight
    edge, uniform edge moment 1 kNm/m on the other: outer surface hoop stress 6 M / t^2 = 60 MPa everywhere."""
    out = []
    E, nu, R, H, t, M = 2.1e11, 0.3, 1.0, 0.5, 0.01, 1.0e3
    th = math.radians(30)
    cases = [("quad4", 4, None), ("quad8", 2, None), ("quad4", 2, (20 / 30, 0.3 / 0.5)), ("quad8", 2, (20 / 30, 0.3 / 0.5)), ("tri3", 8, None),
             ("mitc4", 4, None), ("mitc4", 2, (20 / 30, 0.3 / 0.5)), ("mitc9", 2, None), ("mitc9", 2, (20 / 30, 0.3 / 0.5))]
    for shp, n, dist in cases:
        tag = "distorted" if dist else "regular"
        B = Builder(f"nafems-le2-{shp}-{n}x{n}-{tag}")
        prop = B.shell_property(B.material(E, nu), t, **_form(shp))

        def warp(s, a, dist=dist):
            """Piecewise-bilinear map that moves the centre (0.5, 0.5) of the square to `dist` (NAFEMS mesh)."""
            if not dist:
                return s, a
            def one(u, c):
                return 2 * u * c if u <= 0.5 else c + (u - 0.5) * 2 * (1 - c)
            return one(s, dist[0]), one(a, dist[1])
        fmap = lambda s, a: (lambda S, A: (R * math.sin(S * th), A * H, R * math.cos(S * th)))(*warp(s, a))
        N, mi, mj = _param_mesh(B, prop, shp, n, n, fmap)
        for (i, j), nid in N.items():
            s = set()
            if i == 0:
                s.update(("x", "y", "z", "xx", "yy", "zz"))     # clamped edge AB
            if j in (0, mj):
                s.update(("y", "xx", "zz"))                    # symmetry on the curved edges
            if s:
                B.support(nid, sorted(s))
        lc = B.loadcase("M")
        ys = [B.nodes["position"][B.nodes["id"].index(N[(mi, j)])][1] for j in range(mj + 1)]
        w = _line_weights(ys, REAL.get(shp, shp) in ("quad8", "quad9"))
        for j in range(mj + 1):
            B.load("NodeLoad", lc, node=N[(mi, j)], values={"my": float(M * w[j])})
        B.task("linear_static", [B.case("M", {lc: 1.0})])
        r = Run(B)
        # the hoop direction is the local x axis (global x projected on the element)
        mx = [r.node_average("shell_force", nid, "mx") for (i, j), nid in N.items() if 0 < i < mi]
        out.append(result(f"NAFEMS LE2 {shp} {n}x{n} {tag}", "largest |6 m_hoop / t^2|", max(abs(v) for v in mx) * 6 / t ** 2 / 1e6, 60.0,
                          "MPa", f"{NAFEMS_LE}, test LE2: 60 MPa (exact)", tol=0.005))
        out.append(result(f"NAFEMS LE2 {shp} {n}x{n} {tag}", "smallest |6 m_hoop / t^2|", min(abs(v) for v in mx) * 6 / t ** 2 / 1e6, 60.0,
                          "MPa", f"{NAFEMS_LE}, test LE2: 60 MPa (exact)", tol=0.005))
    return out


def _octant(B, prop, shape, n, R):
    """Octant of a sphere (x, y, z >= 0) as three patches (the faces x = 1, y = 1, z = 1 of a cube, projected).
    Nodes are merged by position. Returns {position key: node id}."""
    shape = REAL.get(shape, shape)
    f = 2 if shape in ("quad8", "quad9") else 1
    ids = {}

    def node(p):
        p = R * p / np.linalg.norm(p)
        key = tuple(np.round(p, 9))
        if key not in ids:
            ids[key] = B.node(*p)
        return ids[key]
    for ax in range(3):
        o = [d for d in range(3) if d != ax]

        def pt(i, j, ax=ax, o=o):
            v = np.zeros(3)
            v[ax] = 1.0
            v[o[0]], v[o[1]] = i / (n * f), j / (n * f)
            return v
        for i in range(n):
            for j in range(n):
                I, J = i * f, j * f
                c = [(I, J), (I + f, J), (I + f, J + f), (I, J + f)]
                if shape in ("quad8", "quad9"):
                    c += [(I + 1, J), (I + 2, J + 1), (I + 1, J + 2), (I, J + 1)] + ([(I + 1, J + 1)] if shape == "quad9" else [])
                nodes = [node(pt(*q)) for q in c]
                X = np.array([B.nodes["position"][B.nodes["id"].index(q)] for q in nodes[:4]])
                nrm = np.cross(X[2] - X[0], X[3] - X[1])
                if nrm @ X.mean(axis=0) < 0:          # outward normal
                    nodes = [nodes[k] for k in ([0, 3, 2, 1] + ([7, 6, 5, 4] if shape in ("quad8", "quad9") else []) + ([8] if shape == "quad9" else []))]
                B.element(shape, nodes, prop)
    return ids


def nafems_le3():
    """NAFEMS LE3: hemisphere (R = 10 m, t = 40 mm) with point loads of 2 kN at the equator, quarter model:
    radial displacement at A = 185 mm.

    With the curved MITC4 and MITC9 only: the octant mesh has warped quadrilaterals, and the flat quad4 projects each on a
    plane and is far too stiff (68, 126, 165 and 176 mm with 8, 16, 32 and 48 per patch); see SOLVER.md."""
    out = []
    E, nu, R, t, F = 6.825e10, 0.3, 10.0, 0.04, 2.0e3
    for shp, n in (("mitc4", 16), ("mitc4", 32), ("mitc9", 4), ("mitc9", 8)):
        B = Builder(f"nafems-le3-{shp}-{n}")
        prop = B.shell_property(B.material(E, nu), t, **_form(shp))
        ids = _octant(B, prop, shp, n, R)
        for (x, y, z), nid in ids.items():
            s = set()
            if abs(y) < 1e-9:
                s.update(("y", "xx", "zz"))
            if abs(x) < 1e-9:
                s.update(("x", "yy", "zz"))
            if abs(z - R) < 1e-9:
                s.add("z")
            if s:
                B.support(nid, sorted(s))
        A, C = ids[(R, 0.0, 0.0)], ids[(0.0, R, 0.0)]
        lc = B.loadcase("F")
        B.load("NodeLoad", lc, node=A, values={"fx": F})
        B.load("NodeLoad", lc, node=C, values={"fy": -F})
        B.task("linear_static", [B.case("F", {lc: 1.0})])
        r = Run(B)
        out.append(result(f"NAFEMS LE3 {shp} {3 * n * n} elements", "ux at A", r.u(A)[0] * 1e3, 185.0, "mm",
                          f"{NAFEMS_LE}, test LE3: 185 mm", tol=0.02))
    return out


def nafems_le5():
    """NAFEMS LE5: Z-section cantilever (10 m, web 2 m, flanges 1 m, t = 0.1 m) under a torque of 1.2 MNm
    applied as two edge shears of 0.6 MN: axial (warping) stress at A, x = 2.5 m on the free edge of a flange, = -108 MPa."""
    out = []
    E, nu, t, L, S = 2.1e11, 0.3, 0.1, 10.0, 0.6e6
    for shp, nx, nw in (("quad4", 40, 8), ("quad8", 20, 4), ("mitc4", 40, 8), ("mitc9", 20, 4)):
        B = Builder(f"nafems-le5-{shp}-{nx}")
        prop = B.shell_property(B.material(E, nu), t, **_form(shp))
        # web y = -1 .. 1 at z = 0; flange 1 at y = -1 upwards (z 0 .. 1), flange 2 at y = +1 downwards (z 0 .. -1)
        Nw, mi, mjw = _param_mesh(B, prop, shp, nx, nw, lambda s, a: (L * s, -1.0 + 2.0 * a, 0.0))
        pos = {tuple(np.round(B.nodes["position"][B.nodes["id"].index(n)], 9)): n for n in Nw.values()}
        before = len(B.nodes["id"])

        def flange(y0, sgn):
            start = len(B.nodes["id"])
            Nf, _, mjf = _param_mesh(B, prop, shp, nx, nw // 2, lambda s, a: (L * s, y0, sgn * a))
            return Nf, mjf
        F1, mjf = flange(-1.0, 1.0)
        F2, _ = flange(1.0, -1.0)
        # merge the junction lines of the flanges into the web
        remap = {}
        for Nf in (F1, F2):
            for (i, j), nid in Nf.items():
                if j == 0:
                    X = tuple(np.round(B.nodes["position"][B.nodes["id"].index(nid)], 9))
                    remap[nid] = pos[X]
                    Nf[(i, j)] = pos[X]
        for e in B.elements:
            e["nodes"] = [remap.get(q, q) for q in e["nodes"]]
        keep = [k for k, q in enumerate(B.nodes["id"]) if q not in remap]
        for col in B.nodes:
            B.nodes[col] = [B.nodes[col][k] for k in keep]
        B.nodes["number"] = list(range(1, len(B.nodes["id"]) + 1))
        for nid in [q for (i, j), q in Nw.items() if i == 0] + [q for Nf in (F1, F2) for (i, j), q in Nf.items() if i == 0]:
            B.support(nid, ["x", "y", "z", "xx", "yy", "zz"])
        lc = B.loadcase("T")
        w = _edge_weights(mjf, REAL.get(shp, shp) in ("quad8", "quad9"))
        for j in range(mjf + 1):
            B.load("NodeLoad", lc, node=F1[(mi, j)], values={"fz": float(S * w[j])})
            B.load("NodeLoad", lc, node=F2[(mi, j)], values={"fz": float(-S * w[j])})
        B.task("linear_static", [B.case("T", {lc: 1.0})])
        r = Run(B)
        iA = mi // 4
        for nm, nid in (("A (free edge, z = -1)", F2[(iA, mjf)]), ("A' (free edge, z = +1)", F1[(iA, mjf)])):
            out.append(result(f"NAFEMS LE5 {shp} {nx} along", f"sigma_xx at {nm}", r.node_average("shell_force", nid, "nx") / t / 1e6, -108.0,
                              "MPa", f"{NAFEMS_LE}, test LE5: -108 MPa", tol=0.03))
    return out


def nafems_le6():
    """NAFEMS LE6: rhombic skew plate (1 m, 30 degrees, t = 10 mm), simply supported, 0.7 kPa: largest principal
    stress at the lower surface in the centre = 0.802 MPa."""
    out = []
    E, nu, t, q = 2.1e11, 0.3, 0.01, 700.0
    c, s30 = math.cos(math.radians(30)), math.sin(math.radians(30))
    for shp, n in (("quad4", 32), ("quad4", 64), ("quad8", 32), ("mitc4", 32), ("mitc9", 16)):
        B = Builder(f"nafems-le6-{shp}-{n}")
        prop = B.shell_property(B.material(E, nu), t, **_form(shp))
        N, mi, mj = _param_mesh(B, prop, shp, n, n, lambda a, b: (a + b * c, b * s30, 0.0))
        for (i, j), nid in N.items():
            sup = set()
            if i in (0, mi) or j in (0, mj):
                sup.add("z")
            if (i, j) == (0, 0):
                sup.update(("x", "y"))
            if (i, j) == (mi, 0):
                sup.add("y")
            if sup:
                B.support(nid, sorted(sup))
        lc = B.loadcase("q")
        for e in B.elements:
            B.load("ShellFaceLoad", lc, shell=e["id"], coordinate_system="global", distribution="uniform", values={"fz": -q})
        B.task("linear_static", [B.case("q", {lc: 1.0})])
        r = Run(B)
        E_ = N[(mi // 2, mj // 2)]
        m = [r.node_average("shell_force", E_, k) for k in ("mx", "my", "mxy")]
        lam = np.linalg.eigvalsh(np.array([[m[0], m[2]], [m[2], m[1]]]))
        out.append(result(f"NAFEMS LE6 {shp} {n}x{n}", "largest principal stress, lower surface, centre",
                          6 * np.abs(lam).max() / t ** 2 / 1e6, 0.802, "MPa", f"{NAFEMS_LE}, test LE6: 0.802 MPa", tol=0.03))
    return out


MACNEAL_HARDER = "MacNeal & Harder (1985), A proposed standard set of problems to test finite element accuracy"


def pinched_hemisphere():
    """Pinched hemisphere with an 18 degree hole (MacNeal & Harder): R = 10, t = 0.04, E = 6.825e7, nu = 0.3,
    radial loads of 1 on the quarter model, alternately outwards and inwards: displacement under the load 0.0924
    (converged value of Simo, Fox & Rifai 1989; MacNeal & Harder give 0.094). A latitude-longitude mesh: plane
    quadrilaterals, so the flat quad4 is in its element here."""
    out = []
    E, nu, R, t, F = 6.825e7, 0.3, 10.0, 0.04, 1.0
    p0 = math.radians(18)
    for shp, n in (("quad4", 16), ("mitc4", 16), ("mitc4", 32), ("mitc9", 8)):
        B = Builder(f"shell-pinched-hemisphere-{shp}-{n}")
        prop = B.shell_property(B.material(E, nu), t, **_form(shp))

        def fmap(s, a):
            ph, th = p0 + s * (math.pi / 2 - p0), a * math.pi / 2
            return R * math.sin(ph) * math.cos(th), R * math.sin(ph) * math.sin(th), R * math.cos(ph)
        N, mi, mj = _param_mesh(B, prop, shp, n, n, fmap)
        for (i, j), nid in N.items():
            d = set()
            if j == 0:
                d |= {"y", "xx", "zz"}
            if j == mj:
                d |= {"x", "yy", "zz"}
            if (i, j) == (mi, mj // 2):
                d |= {"z"}                       # rigid body movement along the axis
            if d:
                B.support(nid, sorted(d))
        lc = B.loadcase("F")
        A, C = N[(mi, 0)], N[(mi, mj)]
        B.load("NodeLoad", lc, node=A, values={"fx": F})
        B.load("NodeLoad", lc, node=C, values={"fy": -F})
        B.task("linear_static", [B.case("F", {lc: 1.0})])
        r = Run(B)
        out.append(result(f"Pinched hemisphere {shp} {n}x{n}", "displacement under the load", r.u(A)[0], 0.0924, "-",
                          f"{MACNEAL_HARDER}; Simo, Fox & Rifai (1989): 0.0924", tol=0.02))
    return out


def pinched_cylinder():
    """Pinched cylinder with rigid end diaphragms (MacNeal & Harder): R = 300, L = 600, t = 3, E = 3e6, nu = 0.3,
    two opposite loads P = 1 at mid-length: displacement under the load 1.8248e-5. Octant model."""
    out = []
    E, nu, R, L, t, P = 3.0e6, 0.3, 300.0, 600.0, 3.0, 1.0
    for shp, n in (("quad4", 32), ("mitc4", 32), ("mitc9", 8)):
        B = Builder(f"shell-pinched-cylinder-{shp}-{n}")
        prop = B.shell_property(B.material(E, nu), t, **_form(shp))
        # x along the axis: 0 at mid-length (symmetry) .. L/2 (diaphragm); angle from the load (0) to 90 degrees
        N, mi, mj = _param_mesh(B, prop, shp, n, n, lambda s, a: (L / 2 * s, R * math.sin(a * math.pi / 2), R * math.cos(a * math.pi / 2)))
        for (i, j), nid in N.items():
            d = set()
            if i == 0:
                d |= {"x", "yy", "zz"}
            if i == mi:
                d |= {"y", "z"}                      # diaphragm: rigid in its plane
            if j == 0:
                d |= {"y", "xx", "zz"}
            if j == mj:
                d |= {"z", "xx", "yy"}
            if d:
                B.support(nid, sorted(d))
        lc = B.loadcase("P")
        B.load("NodeLoad", lc, node=N[(0, 0)], values={"fz": -P / 4})
        B.task("linear_static", [B.case("P", {lc: 1.0})])
        r = Run(B)
        out.append(result(f"Pinched cylinder {shp} {n}x{n}", "displacement under the load", -r.u(N[(0, 0)])[2], 1.8248e-5, "-",
                          f"{MACNEAL_HARDER}: 1.8248e-5", tol=0.02,
                          note="" if shp == "mitc9" else "converges slowly with four-node elements: 16 x 16 is 7 % too stiff"))
    return out


def twisted_beam():
    """Twisted beam (MacNeal & Harder): 12 long, 1.1 wide, 0.32 thick, twisted 90 degrees, E = 29e6, nu = 0.22,
    clamped; a unit load at the tip across the plate at the clamped end (z): 5.424e-3, along its width (y):
    1.754e-3. Every element is warped."""
    out = []
    E, nu, L, w, t, P = 29.0e6, 0.22, 12.0, 1.1, 0.32, 1.0
    for shp, n in (("mitc4", 4), ("mitc4", 8), ("mitc9", 2)):
        for d, ref in (("fz", 5.424e-3), ("fy", 1.754e-3)):
            B = Builder(f"shell-twisted-beam-{shp}-{n}-{d}")
            prop = B.shell_property(B.material(E, nu), t, **_form(shp))
            fmap = lambda s, a: (L * s, (a - 0.5) * w * math.cos(s * math.pi / 2), (a - 0.5) * w * math.sin(s * math.pi / 2))
            N, mi, mj = _param_mesh(B, prop, shp, 6 * n, n, fmap)
            for (i, j), nid in N.items():
                if i == 0:
                    B.support(nid, ["x", "y", "z", "xx", "yy", "zz"])
            lc = B.loadcase("P")
            tip = [N[(mi, j)] for j in range(mj + 1)]
            for nid in tip:
                B.load("NodeLoad", lc, node=nid, values={d: P / len(tip)})
            B.task("linear_static", [B.case("P", {lc: 1.0})])
            r = Run(B)
            k = "xyz".index(d[1])
            out.append(result(f"Twisted beam {shp} {n}x{6 * n}", f"tip displacement, load along {d[1]}", np.mean([r.u(q)[k] for q in tip]), ref, "-",
                              f"{MACNEAL_HARDER}: {ref:.4g}", tol=0.03 if n == 4 else 0.01))
    return out


# ---------------------------------------------------------------- solid-shell (hex8, one element through the thickness)

SOLID_SHELL = {"extensions": {"osmf_solver": {"solid_formulation": "solid_shell"}}}


def _ss_mesh(B, prop, ni, nj, fmap, t):
    """One layer of hex8 on the surface fmap(s, a) (unit square), thickness t along the normal. Returns
    {(i, j, k): node} with k = 0 (face of nodes 1-4) and 1 (face of nodes 5-8), and the element areas
    {element id: (area, [(i, j) of its corners])}."""
    h = 1e-6
    N, cells = {}, {}

    def at(i, j):
        s, a = i / ni, j / nj
        P = np.array(fmap(s, a))
        ds = (np.array(fmap(min(s + h, 1), a)) - np.array(fmap(max(s - h, 0), a)))
        da = (np.array(fmap(s, min(a + h, 1))) - np.array(fmap(s, max(a - h, 0))))
        n = np.cross(ds, da)
        return P, n / np.linalg.norm(n)

    def node(i, j, k):
        if (i, j, k) not in N:
            P, n = at(i, j)
            N[(i, j, k)] = B.node(*(P + (k - 0.5) * t * n))
        return N[(i, j, k)]
    for i in range(ni):
        for j in range(nj):
            c = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
            eid = B.element("hex8", [node(*p, 0) for p in c] + [node(*p, 1) for p in c], prop)
            X = np.array([at(*p)[0] for p in c])
            area = 0.5 * np.linalg.norm(np.cross(X[2] - X[0], X[3] - X[1]))
            cells[eid] = (area, c)
    return N, cells


def solid_shell_patch_test():
    """Membrane patch test of the solid-shell: a wall of 2 x 2 elements, distorted in its plane, under uniform
    tension. The element must give the uniform stress exactly. (Distortion through the thickness, which a wall
    does not have, is not part of it: the assumed natural strains do not reproduce a constant strain there.)"""
    E, nu, p, t = 2.0e11, 0.3, 1.0e8, 0.05
    B = Builder("solid-shell-patch")
    prop = B.solid_property(B.material(E, nu), **SOLID_SHELL)

    def fmap(s, a):
        d = 0.12 * math.sin(math.pi * s) * math.sin(math.pi * a)
        return 2 * s + d, a + 0.7 * d, 0.0
    N, cells = _ss_mesh(B, prop, 2, 2, fmap, t)
    for (i, j, k), nid in N.items():
        sup = (["x"] if i == 0 else []) + (["y"] if j == 0 else []) + (["z"] if k == 0 else [])
        if sup:
            B.support(nid, sup)
    lc = B.loadcase("tension")
    for j in range(3):
        w = 0.5 if j in (0, 2) else 1.0
        for k in (0, 1):
            B.load("NodeLoad", lc, node=N[(2, j, k)], values={"fx": p * t * 0.5 * w / 2})
    B.task("linear_static", [B.case("tension", {lc: 1.0})])
    r = Run(B)
    q = r.case().quantities["solid_stress"]["values"]
    sx = q[..., 0][np.isfinite(q[..., 0])]
    other = np.abs(q[..., 1:6][np.isfinite(q[..., 1:6])]).max()
    return [result("Patch test solid-shell", "sx (largest deviation)", sx[np.argmax(abs(sx - p))], p, "Pa", "exact: uniform stress", tol=1e-8),
            result("Patch test solid-shell", "other stresses / sx", other / p + 1.0, 1.0, "-", "exact: zero", tol=1e-8),
            result("Patch test solid-shell", "ux at the loaded face", r.u(N[(2, 2, 1)])[0], p / E * 2.0, "m", "exact: p L / E", tol=1e-8)]


def solid_shell_plate():
    """Thin square plate (a/t = 100), simply supported, uniform load, one layer of solid-shell elements:
    Timoshenko's w = 0.00406 q a^4 / D and sigma = 6 M / t^2 with M = 0.0479 q a^2."""
    E, nu, a, t, q = 2.1e11, 0.3, 4.0, 0.04, 1.0e4
    D = E * t ** 3 / (12 * (1 - nu ** 2))
    src = "Timoshenko & Woinowsky-Krieger, Theory of Plates and Shells, table 8"
    out = []
    for n in (8, 16):
        B = Builder(f"solid-shell-plate-{n}")
        prop = B.solid_property(B.material(E, nu), **SOLID_SHELL)
        N, cells = _ss_mesh(B, prop, n, n, lambda s, v: (a * s, a * v, 0.0), t)
        for (i, j, k), nid in N.items():
            sup = []
            if i in (0, n) or j in (0, n):
                sup.append("z")
            if (i, j, k) == (0, 0, 0):
                sup += ["x", "y"]
            if (i, j, k) == (n, 0, 0):
                sup.append("y")
            if sup:
                B.support(nid, sup)
        lc = B.loadcase("q")
        for eid, (A, c) in cells.items():
            for p in c:
                B.load("NodeLoad", lc, node=N[(*p, 1)], values={"fz": -q * A / 4})
        B.task("linear_static", [B.case("q", {lc: 1.0})])
        r = Run(B)
        c0, c1 = N[(n // 2, n // 2, 0)], N[(n // 2, n // 2, 1)]
        name = f"Simply supported plate solid-shell {n}x{n}"
        out.append(result(name, "deflection at the centre", 0.5 * (r.u(c0)[2] + r.u(c1)[2]), -0.00406 * q * a ** 4 / D, "m", src, tol=0.02))
        out.append(result(name, "sigma_xx at the lower face, centre", r.node_average("solid_stress", c0, "sx"),
                          6 * 0.0479 * q * a ** 2 / t ** 2, "Pa", src, tol=0.04))
    return out


def solid_shell_scordelis_lo():
    """Scordelis-Lo roof with one layer of solid-shell elements: 0.3024 (MacNeal & Harder)."""
    E, nu, R, L, t, q = 4.32e8, 0.0, 25.0, 50.0, 0.25, 90.0
    th = math.radians(40)
    out = []
    for n in (8, 16):
        B = Builder(f"solid-shell-scordelis-lo-{n}")
        prop = B.solid_property(B.material(E, nu), **SOLID_SHELL)
        N, cells = _ss_mesh(B, prop, n, n, lambda s, a: (L / 2 * s, R * math.sin(th * a), R * math.cos(th * a)), t)
        for (i, j, k), nid in N.items():
            sup = set()
            if i == 0:
                sup |= {"y", "z"}
            if i == n:
                sup.add("x")
            if j == 0:
                sup.add("y")
            if sup:
                B.support(nid, sorted(sup))
        lc = B.loadcase("q")
        for eid, (A, c) in cells.items():
            for p in c:
                for k in (0, 1):
                    B.load("NodeLoad", lc, node=N[(*p, k)], values={"fz": -q * A / 8})
        B.task("linear_static", [B.case("q", {lc: 1.0})])
        r = Run(B)
        w = 0.5 * (r.u(N[(n, n, 0)])[2] + r.u(N[(n, n, 1)])[2])
        out.append(result(f"Scordelis-Lo roof solid-shell {n}x{n}", "uz at the middle of the free edge", w, -0.3024, "m",
                          "MacNeal & Harder 1985: 0.3024", tol=0.03))
    return out


def solid_shell_hemisphere():
    """Pinched hemisphere with an 18 degree hole (R/t = 250) with one layer of solid-shell elements: 0.0924."""
    E, nu, R, t, F = 6.825e7, 0.3, 10.0, 0.04, 1.0
    p0 = math.radians(18)
    out = []
    for n in (16, 32):
        B = Builder(f"solid-shell-pinched-hemisphere-{n}")
        prop = B.solid_property(B.material(E, nu), **SOLID_SHELL)

        def fmap(s, a):
            ph, th = p0 + s * (math.pi / 2 - p0), a * math.pi / 2
            return R * math.sin(ph) * math.cos(th), R * math.sin(ph) * math.sin(th), R * math.cos(ph)
        N, cells = _ss_mesh(B, prop, n, n, fmap, t)
        for (i, j, k), nid in N.items():
            sup = set()
            if j == 0:
                sup.add("y")
            if j == n:
                sup.add("x")
            if (i, j) == (n, n // 2):
                sup.add("z")
            if sup:
                B.support(nid, sorted(sup))
        lc = B.loadcase("F")
        for k in (0, 1):
            B.load("NodeLoad", lc, node=N[(n, 0, k)], values={"fx": F / 2})
            B.load("NodeLoad", lc, node=N[(n, n, k)], values={"fy": -F / 2})
        B.task("linear_static", [B.case("F", {lc: 1.0})])
        r = Run(B)
        u = 0.5 * (r.u(N[(n, 0, 0)])[0] + r.u(N[(n, 0, 1)])[0])
        out.append(result(f"Pinched hemisphere solid-shell {n}x{n}", "displacement under the load", u, 0.0924, "-",
                          f"{MACNEAL_HARDER}; Simo, Fox & Rifai (1989): 0.0924", tol=0.02))
    return out


def solid_shell_twisted_beam():
    """Twisted beam (MacNeal & Harder) with one layer of solid-shell elements: 5.424e-3 and 1.754e-3."""
    E, nu, L, w, t, P = 29.0e6, 0.22, 12.0, 1.1, 0.32, 1.0
    out = []
    for n in (2, 4):
        for d, ref in (("fz", 5.424e-3), ("fy", 1.754e-3)):
            B = Builder(f"solid-shell-twisted-beam-{n}-{d}")
            prop = B.solid_property(B.material(E, nu), **SOLID_SHELL)
            fmap = lambda s, a: (L * s, (a - 0.5) * w * math.cos(s * math.pi / 2), (a - 0.5) * w * math.sin(s * math.pi / 2))
            N, cells = _ss_mesh(B, prop, 6 * n, n, fmap, t)
            for (i, j, k), nid in N.items():
                if i == 0:
                    B.support(nid, ["x", "y", "z"])
            lc = B.loadcase("P")
            tip = [nid for (i, j, k), nid in N.items() if i == 6 * n]
            for nid in tip:
                B.load("NodeLoad", lc, node=nid, values={d: P / len(tip)})
            B.task("linear_static", [B.case("P", {lc: 1.0})])
            r = Run(B)
            kk = "xyz".index(d[1])
            out.append(result(f"Twisted beam solid-shell {n}x{6 * n}", f"tip displacement, load along {d[1]}", np.mean([r.u(q)[kk] for q in tip]), ref, "-",
                              f"{MACNEAL_HARDER}: {ref:.4g}", tol=0.03 if n == 2 else 0.01))
    return out


BENCHMARKS = [simply_supported_plate, membrane_cantilever, scordelis_lo, plate_buckling, nafems_le1, nafems_le2, nafems_le3, nafems_le5, nafems_le6,
              pinched_hemisphere, pinched_cylinder, twisted_beam,
              solid_shell_patch_test, solid_shell_plate, solid_shell_scordelis_lo, solid_shell_hemisphere, solid_shell_twisted_beam]
