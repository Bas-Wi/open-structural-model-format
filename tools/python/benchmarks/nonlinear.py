"""Benchmarks for geometric and material nonlinearity."""
from __future__ import annotations

import math

import numpy as np

from osmf_solver.builder import Builder

from .common import Grid, Run, result
from .solids import _surface

LD = {"solver": {"geometric_theory": "large_displacement"}}
MATTIASSON = "Mattiasson (1981), elliptic integral solution of the elastica"


def shell_grid(B, prop, shape, nx, ny, fmap):
    """nx x ny cells on the unit square, mapped by fmap(s, t) -> (x, y, z). Returns {(i, j): node} and the step."""
    shape = {"mitc4": "quad4", "mitc9": "quad9"}.get(shape, shape)   # the formulation is set on the Shell Property
    f = 2 if shape in ("quad8", "quad9", "tri6") else 1
    N = {}

    def node(i, j):
        if (i, j) not in N:
            N[(i, j)] = B.node(*fmap(i / (nx * f), j / (ny * f)))
        return N[(i, j)]
    for i in range(nx):
        for j in range(ny):
            I, J = i * f, j * f
            c = [(I, J), (I + f, J), (I + f, J + f), (I, J + f)]
            m = [(I + 1, J), (I + 2, J + 1), (I + 1, J + 2), (I, J + 1)]
            if shape == "quad4":
                B.element(shape, [node(*p) for p in c], prop)
            elif shape in ("quad8", "quad9"):
                B.element(shape, [node(*p) for p in c + m + ([(I + 1, J + 1)] if shape == "quad9" else [])], prop)
            elif shape == "tri3":
                B.element(shape, [node(*c[0]), node(*c[1]), node(*c[2])], prop)
                B.element(shape, [node(*c[0]), node(*c[2]), node(*c[3])], prop)
            else:
                d = (I + 1, J + 1)
                B.element(shape, [node(*p) for p in (c[0], c[1], c[2], m[0], m[1], d)], prop)
                B.element(shape, [node(*p) for p in (c[0], c[2], c[3], d, m[2], m[3])], prop)
    return N, f


def _cantilever(B, kind, L, b, h, E, nel, nu=0.0):
    """A cantilever along x, bending about y. Returns (tip nodes, all tip-face element ids, grid or None)."""
    mat = B.material(E, nu)
    if kind == "beam":
        sec = B.section(area=b * h, i_y=b * h ** 3 / 12, i_z=h * b ** 3 / 12, i_t=b * h ** 3 / 3, shear_area_y=1e3 * b * h, shear_area_z=1e3 * b * h)
        prop = B.beam_property(mat, sec)
        ns = [B.node(L * i / nel, 0, 0) for i in range(nel + 1)]
        B.support(ns[0], ("x", "y", "z", "xx", "yy", "zz"))
        for i in range(nel):
            B.element("beam2", [ns[i], ns[i + 1]], prop)
        return [ns[-1]], None
    if kind in ("quad4", "tri3", "quad8"):
        prop = B.shell_property(mat, h)
        N, f = shell_grid(B, prop, kind, nel, 1, lambda s, t: (L * s, b * t, 0.0))
        for (i, j), n in N.items():
            if i == 0:
                B.support(n, ("x", "y", "z", "xx", "yy", "zz"))
        return [n for (i, j), n in N.items() if i == nel * f], N
    prop = B.solid_property(mat)
    quad = kind in ("hex20", "tet10", "wedge15")
    nh = 1 if quad else 2
    g = Grid(B, np.linspace(0, L, nel + 1), np.array([0, b]), np.linspace(-h / 2, h / 2, nh + 1), None, quad)
    g.fill(kind, prop)
    for (i, j, k), n in g.N.items():
        if i == 0:
            B.support(n, ("x", "y", "z"))
    return [n for (i, j, k), n in g.N.items() if i == g.ni], g


def elastica():
    """Cantilever with a transverse end force, P L^2 / EI = 10: beams, shells and solids."""
    out = []
    L, b, h, E = 10.0, 1.0, 0.1, 1.2e6
    EI = E * b * h ** 3 / 12
    P = 10 * EI / L ** 2
    for kind, nel in (("beam", 10), ("beam", 40), ("quad4", 20), ("tri3", 20), ("quad8", 10), ("hex20", 20), ("hex8", 40)):
        B = Builder(f"nl-elastica-{kind}-{nel}")
        tips, g = _cantilever(B, kind, L, b, h, E, nel)
        lc = B.loadcase("P")
        if g is not None and kind in ("quad8", "hex20"):
            # consistent nodal forces of a uniform line/surface load: through a surface or edge load
            pass
        for n in tips:
            B.load("NodeLoad", lc, node=n, values={"fz": P / len(tips)})
        B.task("nonlinear_static", [B.case("P", {lc: 1.0})], geometric=True, material=False, load_steps=10, **LD)
        r = Run(B)
        u = np.mean([r.u(n) for n in tips], axis=0)
        name = f"Elastica {kind} ({nel} el.)"
        tol = 0.01 if (kind, nel) != ("beam", 10) else 0.02
        out.append(result(name, "tip w / L", u[2] / L, 0.81061, "-", MATTIASSON, tol=tol))
        out.append(result(name, "tip -u / L", -u[0] / L, 0.55500, "-", MATTIASSON, tol=tol))
        out.append(result(name, "completion", float(r.case().attrs["completion"] == "complete"), 1.0, "-", "", tol=0))
    return out


SZE = "Sze, Liu & Lo (2004), Finite Elem. Anal. Des. 40, 1551-1569"


def rollup():
    """Cantilever with an end moment M = 2 pi EI / L: rolls up into a full circle (exact)."""
    out = []
    L, b, h, E = 12.0, 1.0, 0.1, 1.2e6
    M = 2 * math.pi * E * b * h ** 3 / 12 / L
    for kind, nel in (("beam", 40), ("quad4", 40)):
        B = Builder(f"nl-rollup-{kind}")
        tips, g = _cantilever(B, kind, L, b, h, E, nel)
        lc = B.loadcase("M")
        for n in tips:
            B.load("NodeLoad", lc, node=n, values={"my": -M / len(tips)})
        cases = [B.case("half", {lc: 0.5}), B.case("full", {lc: 1.0})]
        B.task("nonlinear_static", cases, geometric=True, material=False, load_steps=20, **LD)
        r = Run(B)
        name = f"Roll-up {kind} ({nel} el.)"
        u = np.mean([r.u(n, 0) for n in tips], axis=0)
        out.append(result(name, "M/Mmax = 0.5: tip w", u[2], 2 * L / math.pi, "m", "exact: half circle, " + SZE, tol=0.01))
        out.append(result(name, "M/Mmax = 0.5: tip -u", -u[0], L, "m", "exact", tol=0.01))
        u = np.mean([r.u(n, 1) for n in tips], axis=0)
        out.append(result(name, "M = Mmax: tip -u", -u[0], L, "m", "exact: full circle", tol=0.01))
        out.append(result(name, "M = Mmax: tip w / L + 1", u[2] / L + 1, 1.0, "-", "exact: zero", tol=0.01))
    return out


def truss_snap():
    """Two-bar truss (von Mises truss) that snaps through: arc length against the closed-form path."""
    a, hh, EA = 10.0, 1.0, 1.0e7
    L0 = math.hypot(a, hh)

    def P_of(w):          # downward load for a downward apex displacement w, engineering strain
        ln = math.hypot(a, hh - w)
        return -2 * EA * (ln - L0) / L0 * (hh - w) / ln
    ws = np.linspace(0, hh, 20001)
    Plim = max(P_of(w) for w in ws)
    Pref = 1.5 * Plim
    B = Builder("nl-truss-snap", global_restraints={"y": "fixed", "xx": "fixed", "yy": "fixed", "zz": "fixed"})
    mat = B.material(1.0e7, 0.3)
    prop = B.beam_property(mat, B.section(area=1.0, i_y=1.0, i_z=1.0, i_t=1.0), element_type="bar")
    n1, n2, n3 = B.node(0, 0, 0), B.node(a, 0, hh), B.node(2 * a, 0, 0)
    for n in (n1, n3):
        B.support(n, ("x", "z"))
    B.support(n2, ("x",))
    B.element("beam2", [n1, n2], prop)
    B.element("beam2", [n2, n3], prop)
    lc = B.loadcase("P")
    B.load("NodeLoad", lc, node=n2, values={"fz": -Pref})
    B.task("nonlinear_static", [B.case("P", {lc: 1.0})], geometric=True, material=False, load_steps=20,
           path_following={"method": "arc_length", "node": n2, "dof": "uz", "max_steps": 400})
    r = Run(B)
    cr = r.case()
    path = cr.path
    lam, w = path[:, 0], -path[:, 1]
    dev = max(abs(l * Pref - P_of(x)) for l, x in zip(lam, w)) / Plim
    first_max = lam[np.argmax(lam[: np.argmax(w > hh)])] if (w > hh).any() else lam.max()
    out = [result("Truss snap-through (arc length)", "largest deviation from the exact path / P_lim + 1", dev + 1, 1.0, "-", "closed form", tol=1e-6),
           result("Truss snap-through (arc length)", "limit load (largest lambda on the first branch)", first_max * Pref, Plim, "N", "closed form", tol=0.01),
           result("Truss snap-through (arc length)", "path reaches lambda = 1 after snap-through", float(cr.attrs["completion"] == "complete" and w[-1] > 2 * hh), 1.0, "-", "", tol=0)]
    wr = np.linspace(0, float(w[-1]), 200)
    out[0]["curve"] = dict(title="Two-bar truss: load against apex displacement", xlabel="w (m)", ylabel="P (N)",
                           series=[dict(name="osmf-solve", x=[float(v) for v in w], y=[float(v * Pref) for v in lam], points=True),
                                   dict(name="exact", x=[float(v) for v in wr], y=[float(P_of(v)) for v in wr])])
    return out


def hinged_roof(formulation="flat"):
    """Hinged cylindrical roof with a central point load: snap-through followed with arc length. With
    formulation "mitc4" the curved MITC4 element (osmf_solver.mitc) is used."""
    R, L, th, E, nu, t, Pmax = 2540.0, 254.0, 0.1, 3102.75, 0.3, 12.7, 3000.0
    n = 4 if formulation == "mitc9" else 8
    B = Builder("nl-hinged-roof" + ("" if formulation == "flat" else f"-{formulation}"))
    ext = {} if formulation == "flat" else {"extensions": {"osmf_solver": {"shell_formulation": formulation}}}
    prop = B.shell_property(B.material(E, nu), t, **ext)
    shape = "quad9" if formulation == "mitc9" else "quad4"
    N, f = shell_grid(B, prop, shape, n, n, lambda s, v: (R * math.sin(th * s), L * v, R * math.cos(th * s) - R))
    for (i, j), nd in N.items():
        d = set()
        if i == n * f:
            d |= {"x", "y", "z"}
        if i == 0:
            d |= {"x", "yy", "zz"}
        if j == 0:
            d |= {"y", "xx", "zz"}
        if d:
            B.support(nd, sorted(d))
    lc = B.loadcase("P")
    B.load("NodeLoad", lc, node=N[(0, 0)], values={"fz": -Pmax / 4})
    B.task("nonlinear_static", [B.case("P", {lc: 1.0})], geometric=True, material=False, load_steps=10,
           path_following={"method": "arc_length", "node": N[(0, 0)], "dof": "uz", "max_steps": 80})
    r = Run(B)
    cr = r.case()
    lam, w = cr.path[:, 0], -cr.path[:, 1]
    # limit points from a parabola through the three points around each extreme
    def extreme(i):
        c = np.polyfit(w[i - 1:i + 2], lam[i - 1:i + 2], 2)
        wx = -c[1] / (2 * c[0])
        return np.polyval(c, wx), wx
    imax = int(np.argmax(lam[: np.argmax(w > 15)]))
    lmax, wmax = extreme(imax)
    after = np.flatnonzero(w > wmax)
    imin = after[np.argmin(lam[after])]
    lmin, wmin = extreme(imin)
    name = f"Hinged roof t = 12.7 ({'quad4' if formulation == 'flat' else formulation} {n}x{n})"
    curve = dict(title="Hinged cylindrical roof: load against central deflection", xlabel="w (mm)", ylabel="P / Pmax",
                 series=[dict(name="osmf-solve", x=[float(v) for v in w], y=[float(v) for v in lam], points=True),
                         dict(name="Sze et al. limit points", x=[11.29, 19.85], y=[0.742, 0.173], points=True, line=False)])
    return [dict(result(name, "upper limit load P / Pmax", lmax, 0.742, "-", SZE + ", Table 9a (read from the table)", tol=0.03), curve=curve),
            result(name, "lower limit load P / Pmax", lmin, 0.173, "-", SZE + ", Table 9a (read from the table)", tol=0.10,
                   note="the lower limit load is sensitive to the mesh"),
            result(name, "completion", float(cr.attrs["completion"] == "complete"), 1.0, "-", "", tol=0)]



def hinged_roof_mitc4():
    """The hinged roof with the curved MITC4 element: corotation with its linear stiffness."""
    return hinged_roof("mitc4")

def plastic_bar():
    """One hex8 in uniaxial tension beyond yield with linear hardening: exact."""
    E, fy, Hh, sig = 2.0e11, 2.5e8, 2.0e10, 3.5e8
    B = Builder("nl-plastic-bar")
    prop = B.solid_property(B.material(E, 0.3, f_y=fy, hardening=Hh))
    g = Grid(B, np.array([0, 1.0]), np.array([0, 1.0]), np.array([0, 1.0])).fill("hex8", prop)
    for (i, j, k), nd in g.N.items():
        s = [d for d, v in zip("xyz", (i, j, k)) if v == 0]
        if s:
            B.support(nd, s)
    lc = B.loadcase("N")
    for nd in g.where(lambda i, j, k: i == 1):
        B.load("NodeLoad", lc, node=nd, values={"fx": sig / 4})
    B.task("nonlinear_static", [B.case("load", {lc: 1.0})], geometric=False, material=True, load_steps=4)
    r = Run(B)
    tip = g.node(1, 1, 1)
    q = r.case().quantities
    eps = sig / E + (sig - fy) / Hh
    return [result("Plastic bar hex8", "ux at the loaded face", r.u(tip)[0], eps, "m", "exact: s/E + (s - fy)/H", tol=1e-7),
            result("Plastic bar hex8", "equivalent plastic strain", q["solid_plastic_strain"]["values"][0, 0, 6], (sig - fy) / Hh, "-", "exact", tol=1e-7),
            result("Plastic bar hex8", "von Mises stress", q["solid_stress"]["values"][0, 0, 9], sig, "Pa", "exact", tol=1e-7)]


def plastic_cylinder():
    """Thick-walled cylinder, plane strain, perfectly plastic: limit pressure 2 fy / sqrt(3) ln(b/a)."""
    a, b, E, nu, fy = 0.1, 0.2, 2.1e11, 0.3, 2.4e8
    plim = 2 * fy / math.sqrt(3) * math.log(b / a)
    pref = 1.1 * plim
    B = Builder("nl-plastic-cylinder", global_restraints={"z": "fixed"})
    prop = B.solid_property(B.material(E, nu, f_y=fy))
    nr, nt = 8, 6
    g = Grid(B, np.linspace(0, 1, nr + 1), np.linspace(0, 1, nt + 1), np.array([0, 0.02]),
             lambda s, v, z: ((a + (b - a) * s) * math.cos(math.pi / 2 * v), (a + (b - a) * s) * math.sin(math.pi / 2 * v), z), True)
    g.fill("hex20", prop)
    for (i, j, k), nd in g.N.items():
        if j == 0:
            B.support(nd, ("y",))
        if j == g.nj:
            B.support(nd, ("x",))
    lc = B.loadcase("p")
    for (i, j, k), ids in g.cells.items():
        if i == 0:
            for eid in ids:
                e = next(x for x in B.elements if x["id"] == eid)
                X = lambda P: abs(math.hypot(P[0], P[1]) - a) < 1e-9
                # pressure acts along the inward normal of the face: per node direction through 'corners' is not
                # available for a pressure, so the load is given per element at its mean direction
                _pressure(B, lc, e, X, pref)
    outer = g.node(g.ni, 0, 0)
    B.task("nonlinear_static", [B.case("p", {lc: 1.0})], geometric=False, material=True, load_steps=10,
           path_following={"method": "arc_length", "node": outer, "dof": "ux", "max_steps": 40})
    r = Run(B)
    cr = r.case()
    return [result("Plastic thick cylinder hex20", "limit pressure", cr.attrs["max_load_factor"] * pref, plim, "Pa",
                   "Hill (1950); de Souza Neto, Peric & Owen (2008): 0.19209 GPa", tol=0.01),
            result("Plastic thick cylinder hex20", "outer radial displacement at the end / elastic value > 3", float(cr.path[-1, 1] > 3 * 1e-4), 1.0, "-", "", tol=0)]


def _pressure(B, lc, e, on_face, p):
    """Pressure p on the faces of e whose corner nodes satisfy on_face: SolidSurfaceLoad with corner values
    along the radial direction (x, y)."""
    from osmf_solver.shapes import shape
    sh = shape(e["shape"])
    pos = {nid: np.array(q) for nid, q in zip(B.nodes["id"], B.nodes["position"])}
    for k, corners in enumerate(sh.faces, start=1):
        P = [pos[e["nodes"][i]] for i in corners]
        if all(on_face(q) for q in P):
            cv = []
            for q in P:
                rr = math.hypot(q[0], q[1])
                cv.append({"fx": p * q[0] / rr, "fy": p * q[1] / rr})
            B.load("SolidSurfaceLoad", lc, solid=e["id"], face=k, distribution="corners", corner_values=cv)


def plastic_beam():
    """A bar of solid elements in pure bending, perfectly plastic, by imposed end rotation:
    M / M_y = 1.5 (1 - (k_y / k)^2 / 3) beyond first yield (rectangular section)."""
    Lb, b, h, E, fy = 0.4, 0.05, 0.1, 2.1e11, 2.35e8
    My = fy * b * h * h / 6
    ky = 2 * fy / (E * h)
    out = []
    for kind, nx, nz in (("hex20", 2, 6), ("hex8", 4, 12), ("tet10", 2, 6)):
        B = Builder(f"nl-plastic-bending-{kind}")
        prop = B.solid_property(B.material(E, 0.3, f_y=fy))
        g = Grid(B, np.linspace(0, Lb, nx + 1), np.array([0, b]), np.linspace(-h / 2, h / 2, nz + 1), None, kind != "hex8").fill(kind, prop)
        lc = B.loadcase("rotation")
        kmax = 5 * ky
        for (i, j, k), nd in g.N.items():
            z = -h / 2 + h * k / g.nk
            if i == 0:
                B.support(nd, ["x"] + (["y"] if j == 0 else []) + (["z"] if k == g.nk // 2 else []))
            elif i == g.ni:
                B.support(nd, ["x"])
                B.load("SupportDisplacementLoad", lc, node=nd, values={"ux": kmax * Lb * z})
        cases = [B.case(f"k = {m} ky", {lc: m / 5}) for m in (1, 2, 5)]
        B.task("nonlinear_static", cases, geometric=False, material=True, load_steps=5)
        r = Run(B)
        for n, m in enumerate((1, 2, 5)):
            q = r.case(n).quantities["node_reaction"]
            M = 0.0
            for nid, v in zip(q["rows"], q["values"]):
                X = r.xyz(nid)
                if abs(X[0] - Lb) < 1e-9:
                    M += v[0] * X[2]
            ref = My * (m if m <= 1 else 1.5 * (1 - 1 / (3 * m * m)))
            out.append(result(f"Plastic bending {kind}", f"moment at curvature {m} k_y", M, ref, "N.m",
                              "beam theory, rectangular section", tol=0.01))
    return out


def plastic_shell():
    """Shells with plasticity in layers: a strip in tension with hardening (exact) and a strip in pure bending,
    perfectly plastic, by imposed end rotation: M / M_y = 1.5 (1 - (k_y / k)^2 / 3)."""
    out = []
    E, fy, Hh, sig, t, bw, Ls = 2.0e11, 2.5e8, 2.0e10, 3.5e8, 0.02, 0.2, 1.0
    for kind in ("quad4", "tri3", "quad8"):
        B = Builder(f"nl-plastic-shell-tension-{kind}", global_restraints={"z": "fixed", "xx": "fixed", "yy": "fixed", "zz": "fixed"})
        prop = B.shell_property(B.material(E, 0.3, f_y=fy, hardening=Hh), t)
        N, f = shell_grid(B, prop, kind, 2, 1, lambda s, tt: (Ls * s, bw * tt, 0.0))
        lc = B.loadcase("N")
        imax, jmax = max(i for i, _ in N), max(j for _, j in N)
        for (i, j), nd in N.items():
            if i == 0:
                B.support(nd, ["x"] + (["y"] if j == 0 else []))
            if i == imax:       # consistent nodal forces of a uniform edge traction
                if f == 1:
                    w = 0.5 if j in (0, jmax) else 1.0
                    w /= jmax
                else:
                    w = (1 / 6 if j in (0, jmax) else 4 / 6 if j % 2 else 2 / 6) / (jmax / 2)
                B.load("NodeLoad", lc, node=nd, values={"fx": sig * t * bw * w})
        B.task("nonlinear_static", [B.case("load", {lc: 1.0})], geometric=False, material=True, load_steps=4)
        r = Run(B)
        tip = N[(imax, 0)]
        eps = sig / E + (sig - fy) / Hh
        q = r.case().quantities
        out.append(result(f"Plastic shell strip in tension {kind}", "elongation", r.u(tip)[0], eps * Ls, "m", "exact: s/E + (s - fy)/H", tol=1e-6))
        out.append(result(f"Plastic shell strip in tension {kind}", "equivalent plastic strain", q["shell_plastic_strain"]["values"][0, 0, 0], (sig - fy) / Hh, "-", "exact", tol=1e-6))
    fy = 2.35e8
    My = fy * bw * t * t / 6
    ky = 2 * fy / (E * t)
    for kind, nel, tol, geo in (("quad4", 4, 0.02, False), ("tri3", 4, 0.09, False), ("quad8", 2, 0.02, False), ("quad4", 4, 0.02, True)):
        B = Builder(f"nl-plastic-shell-bending-{kind}{'-large' if geo else ''}")
        prop = B.shell_property(B.material(E, 0.0, f_y=fy), t)
        N, f = shell_grid(B, prop, kind, nel, 1, lambda s, tt: (Ls * s, bw * tt, 0.0))
        lc = B.loadcase("rotation")
        imax = max(i for i, _ in N)
        for (i, j), nd in N.items():
            if i == 0:
                B.support(nd, ["x", "y", "z", "xx", "yy", "zz"])
            elif i == imax:
                B.support(nd, ["yy"])
                B.load("SupportDisplacementLoad", lc, node=nd, values={"ry": 5 * ky * Ls})
        cases = [B.case(f"k = {m} ky", {lc: m / 5}) for m in (1, 2, 5)]
        B.task("nonlinear_static", cases, geometric=geo, material=True, load_steps=5, **(LD if geo else {}))
        r = Run(B)
        for n, m in enumerate((1, 2, 5)):
            q = r.case(n).quantities["node_reaction"]
            M = sum(v[4] for nid, v in zip(q["rows"], q["values"]) if abs(r.xyz(nid)[0] - Ls) < 1e-9)
            ref = My * (m if m <= 1 else 1.5 * (1 - 1 / (3 * m * m)))
            out.append(result(f"Plastic shell strip in bending {kind}{', large rotations' if geo else ''}", f"moment at curvature {m} k_y", abs(M), ref, "N.m",
                              "beam theory, rectangular section", "9 layers, Simpson's rule through the thickness" +
                              ("; tri3 is too stiff in plastic bending (parasitic shear and transverse bending), use quad4 or quad8" if kind == "tri3" else "")
                              + ("; end rotation 0.59 rad" if geo and m == 5 else ""), tol=tol))
    return out


def plastic_frames():
    """Beams with plasticity in fibres: moment-curvature of a rectangle, and limit loads of plastic hinge theory."""
    out = []
    E, fy = 2.1e11, 2.35e8
    PL = {"y": "fixed", "xx": "fixed", "zz": "fixed"}
    # 1. rectangle in pure bending by an imposed end rotation
    bw, h, Ls = 0.05, 0.1, 1.0
    My, ky = fy * bw * h * h / 6, 2 * fy / (E * h)
    B = Builder("nl-plastic-beam-fibres", global_restraints=PL)
    prop = B.beam_property(B.material(E, 0.3, f_y=fy), B.section_parametric("rectangle", h=h, b=bw), element_type="beam_no_shear")
    ns = [B.node(Ls * i / 4, 0, 0) for i in range(5)]
    for i in range(4):
        B.element("beam2", [ns[i], ns[i + 1]], prop)
    B.support(ns[0], ("x", "z", "yy"))
    B.support(ns[-1], ("yy",))
    lc = B.loadcase("rotation")
    B.load("SupportDisplacementLoad", lc, node=ns[-1], values={"ry": 5 * ky * Ls})
    B.task("nonlinear_static", [B.case(f"k = {m} ky", {lc: m / 5}) for m in (1, 2, 5)], geometric=False, material=True, load_steps=5)
    r = Run(B)
    for n, m in enumerate((1, 2, 5)):
        q = r.case(n).quantities["node_reaction"]
        M = abs(q["values"][q["rows"].index(ns[-1])][4])
        ref = My * (m if m <= 1 else 1.5 * (1 - 1 / (3 * m * m)))
        out.append(result("Plastic beam (fibres), rectangle in bending", f"moment at curvature {m} k_y", M, ref, "N.m", "beam theory, rectangular section",
                          "24 fibres over the depth", tol=0.01))
    # 2-4. limit loads with an I-section (no fillets): M_p = fy (b tf (h - tf) + tw (h - 2 tf)^2 / 4)
    hh, bb, tw, tf = 0.3, 0.15, 0.0071, 0.0107
    Mp = fy * (bb * tf * (hh - tf) + tw * (hh - 2 * tf) ** 2 / 4)
    L = 6.0
    src = "plastic hinge theory"

    def limit(name, build, Plim, quantity):
        B = Builder(name, global_restraints=PL)
        prop = B.beam_property(B.material(E, 0.3, f_y=fy), B.section_parametric("i_section", h=hh, b=bb, t_w=tw, t_f=tf), element_type="beam_no_shear")
        node, dof, target = build(B, prop, Plim)
        B.task("nonlinear_static", [B.case("limit", {B.structural["loadcases"][0]["id"]: 1.0})], geometric=False, material=True, load_steps=30,
               path_following={"method": "displacement", "node": node, "dof": dof, "target": target})
        r = Run(B)
        lam = r.case().attrs["load_factor"]
        out.append(result("Plastic limit load (fibres), I-section", quantity, lam * Plim, Plim, "N", src,
                          "load at 12 times the deflection at first yield; element length L/32 (with L/8 the fixed-fixed beam is 8 % too high)", tol=0.02))

    def line(B, prop, n=32):
        ns = [B.node(L * i / n, 0, 0) for i in range(n + 1)]
        for i in range(n):
            B.element("beam2", [ns[i], ns[i + 1]], prop)
        return ns
    EI = E * (bb * hh ** 3 - (bb - tw) * (hh - 2 * tf) ** 3) / 12

    def fixed_fixed(B, prop, P):
        ns = line(B, prop)
        B.support(ns[0], ("x", "z", "yy"))
        B.support(ns[-1], ("z", "yy"))
        lc = B.loadcase("P")
        B.load("NodeLoad", lc, node=ns[16], values={"fz": -P})
        return ns[16], "uz", -12 * P * L ** 3 / (192 * EI)

    def propped(B, prop, P):
        ns = line(B, prop)
        B.support(ns[0], ("x", "z", "yy"))
        B.support(ns[-1], ("z",))
        lc = B.loadcase("P")
        B.load("NodeLoad", lc, node=ns[16], values={"fz": -P})
        return ns[16], "uz", -12 * 7 * P * L ** 3 / (768 * EI)

    def portal(B, prop, Hf):
        hc = 3.0
        cols = [[B.node(x, 0, hc * i / 4) for i in range(5)] for x in (0.0, L)]
        beam = [cols[0][-1]] + [B.node(L * i / 4, 0, hc) for i in range(1, 4)] + [cols[1][-1]]
        for chain in cols + [beam]:
            for a, c in zip(chain[:-1], chain[1:]):
                B.element("beam2", [a, c], prop)
        for c in cols:
            B.support(c[0], ("x", "z", "yy"))
        lc = B.loadcase("H")
        B.load("NodeLoad", lc, node=beam[0], values={"fx": Hf})
        return beam[0], "ux", 12 * Hf * hc ** 3 / (24 * EI)
    limit("nl-plastic-fixed-beam", fixed_fixed, 8 * Mp / L, "fixed-fixed beam, point load at midspan: 8 M_p / L")
    limit("nl-plastic-propped-beam", propped, 6 * Mp / L, "propped cantilever, point load at midspan: 6 M_p / L")
    limit("nl-plastic-portal", portal, 4 * Mp / 3.0, "portal with fixed bases, horizontal load: 4 M_p / h")
    return out


def hinged_roof_mitc9():
    """The hinged roof with the curved MITC9 element."""
    return hinged_roof("mitc9")


def nafems_nl7():
    """NAFEMS NL7A and NL7B (Selected Benchmarks for Material Non-linearity, vol. 2, 1993): a square plate,
    L = 40, t = 0.4, E = 30000, nu = 0.3, von Mises with f_y = 30, perfectly plastic, under a uniform pressure;
    simply supported (A) or clamped (B). Collapse load as p L^2 / m_p with m_p = f_y t^2 / 4. The targets are the
    bounds of Ramsay (2019): 25.01 .. 25.02 (A) and 43.97 .. 45.29 (B); the NAFEMS target of NL7B (0.03852, i.e.
    51.4) is 13 % too high. Quarter model, small displacements, displacement control at the centre."""
    E, nu, fy, L, t = 3.0e4, 0.3, 30.0, 40.0, 0.4
    mp = fy * t * t / 4
    src = "Ramsay (2019), NAFEMS Benchmarks for Plastic Collapse of Square Metal Plates: bounds {}"
    out = []
    for clamped, shape, n, W, steps in ((False, "quad4", 8, 20.0, 20), (False, "quad4", 16, 20.0, 20), (False, "quad8", 8, 20.0, 20),
                                        (True, "quad4", 16, 4.0, 40), (True, "quad8", 8, 4.0, 40)):
        pref = (45.0 if clamped else 25.0) * mp / L ** 2
        B = Builder(f"nafems-nl7{'b' if clamped else 'a'}-{shape}-{n}")
        prop = B.shell_property(B.material(E, nu, f_y=fy), t)
        N, f = shell_grid(B, prop, shape, n, n, lambda s, v: (L / 2 * s, L / 2 * v, 0.0))
        m = n * f
        for (i, j), nd in N.items():
            d = set()
            if i == 0:
                d |= {"x", "yy", "zz"}                 # symmetry on the centre lines
            if j == 0:
                d |= {"y", "xx", "zz"}
            if m in (i, j):
                d |= {"z"} | ({"xx", "yy"} if clamped else set())
            if d:
                B.support(nd, sorted(d))
        lc = B.loadcase("p")
        for e in B.elements:
            B.load("ShellFaceLoad", lc, shell=e["id"], coordinate_system="global", distribution="uniform", values={"fz": -pref})
        B.task("nonlinear_static", [B.case("p", {lc: 1.0})], geometric=False, material=True, load_steps=steps,
               path_following={"method": "displacement", "node": N[(0, 0)], "dof": "uz", "target": -W})
        r = Run(B)
        k = r.case().attrs["max_load_factor"] * pref * L ** 2 / mp
        name = f"NAFEMS NL7{'B, clamped' if clamped else 'A, simply supported'}, {shape} {n}x{n} (quarter)"
        note = ("highest load on the path; the path stops where the iteration fails on the plateau, "
                f"after a centre deflection of {-r.case().path[-1, 1]:.1f} = {-r.case().path[-1, 1] / t:.0f} t")
        if clamped:
            out.append(result(name, "collapse load p L^2 / m_p", k, 0.5 * (43.97 + 45.29), "-", src.format("43.97 .. 45.29"), note, tol=0.015))
        else:
            out.append(result(name, "collapse load p L^2 / m_p", k, 25.015, "-", src.format("25.01 .. 25.02"), note, tol=0.005))
    return out


BENCHMARKS = [elastica, rollup, truss_snap, hinged_roof, hinged_roof_mitc4, hinged_roof_mitc9, plastic_bar, plastic_cylinder, plastic_beam, plastic_shell, plastic_frames, nafems_nl7]
