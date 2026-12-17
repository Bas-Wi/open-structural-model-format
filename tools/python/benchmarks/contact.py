"""Benchmarks for contact as OSMF expresses it: compression-only and gap DOF Behaviours of springs."""
from __future__ import annotations

import math

import numpy as np

from osmf_solver.builder import Builder

from .common import Grid, Run, result

PLANE = {"y": "fixed", "xx": "fixed", "zz": "fixed"}


def _beam(B, E=2.1e11, I=1.0e-4, A=1.0e-2):
    return B.beam_property(B.material(E, 0.3), B.section(area=A, i_y=I, i_z=I, i_t=I), "beam_no_shear")


def cantilever_gap():
    """Cantilever whose tip closes a gap onto a rigid stop: R = (P L^3 / 3EI - g) * 3EI / L^3."""
    E, I, L, P, gap = 2.1e11, 1.0e-4, 4.0, 5.0e4, 0.02
    B = Builder("contact-cantilever-gap", global_restraints=PLANE)
    bp = _beam(B, E, I)
    n = [B.node(L * i / 8, 0, 0, support=("x", "z", "yy") if i == 0 else None) for i in range(9)]
    for a, b in zip(n[:-1], n[1:]):
        B.element("beam2", [a, b], bp)
    gs = B.ground_spring_property(z={"behaviour": "gap", "k": 1.0e13, "gap_neg": gap, "gap_pos": 1.0})
    B.element("ground_spring1", [n[-1]], gs)
    lc = B.loadcase("P")
    B.load("NodeLoad", lc, node=n[-1], coordinate_system="global", values={"fz": -P})
    B.task("linear_static", [B.case("P", {lc: 1.0})])
    r = Run(B)
    free = P * L ** 3 / (3 * E * I)
    R = (free - gap) * 3 * E * I / L ** 3
    src = "beam theory: tip reaction after the gap closes"
    rc = r.case().quantities["node_reaction"]
    return [result("Cantilever on a stop with a gap", "tip displacement", r.u(n[-1])[2], -gap, "m", src, tol=1e-5),
            result("Cantilever on a stop with a gap", "reaction of the stop", rc["values"][rc["rows"].index(n[-1])][2], R, "N", src, tol=1e-5),
            result("Cantilever on a stop with a gap", "clamping moment", abs(rc["values"][rc["rows"].index(n[0])][4]), (P - R) * L, "N.m", src, tol=1e-5)]


def beam_liftoff():
    """Two-span beam on compression-only bearings, load in span 1: the far bearing lifts off."""
    E, I, L, P = 2.1e11, 1.0e-4, 6.0, 1.0e5
    out = []
    for linear in (True, False):
        B = Builder("contact-liftoff-" + ("linear" if linear else "compression-only"), global_restraints=PLANE)
        bp = _beam(B, E, I)
        n = [B.node(L * i / 4, 0, 0) for i in range(9)]
        B.support(n[0], ["x"])
        for a, b in zip(n[:-1], n[1:]):
            B.element("beam2", [a, b], bp)
        gs = B.ground_spring_property(z={"behaviour": "linear" if linear else "compression_only", "k": 1.0e13})
        for k in (0, 4, 8):
            B.element("ground_spring1", [n[k]], gs)
        lc = B.loadcase("P")
        B.load("NodeLoad", lc, node=n[2], coordinate_system="global", values={"fz": -P})
        B.task("linear_static", [B.case("P", {lc: 1.0})])
        r = Run(B)
        rc = r.case().quantities["node_reaction"]
        R = lambda k: rc["values"][rc["rows"].index(n[k])][2]
        name = "Two-span beam, " + ("linear bearings" if linear else "compression-only bearings")
        if linear:
            src = "beam theory: continuous beam, R_C = -3P/32"
            out += [result(name, "reaction A", R(0), 13 * P / 32, "N", src, tol=1e-5), result(name, "reaction B", R(4), 22 * P / 32, "N", src, tol=1e-5),
                    result(name, "reaction C", R(8), -3 * P / 32, "N", src, tol=1e-5)]
        else:
            src = "beam theory: bearing C lifts, span AB is simply supported"
            out += [result(name, "reaction A", R(0), P / 2, "N", src, tol=1e-5), result(name, "reaction B", R(4), P / 2, "N", src, tol=1e-5),
                    result(name, "reaction C (lifted) / P", R(8) / P + 1, 1.0, "-", src, tol=1e-9),
                    result(name, "uplift at C", r.u(n[8])[2], P * L ** 2 / (16 * E * I) * L, "m", src, tol=1e-5),
                    result(name, "attribute springs_nonlinear", r.case().attrs["springs_nonlinear"], 1, "-", "results.md §2 [P27]", tol=0)]
    return out


def footing_liftoff():
    """Rigid footing on a compression-only Winkler bed with an eccentric load outside the kern."""
    Lf, e, P, kbed = 4.0, 1.0, 1.0e5, 5.0e6           # eccentricity L/4 > L/6
    nel = 80
    B = Builder("contact-footing", global_restraints=PLANE)
    bp = _beam(B, 2.1e11, 0.5, 1.0)                    # practically rigid: k L^4 / EI = 0.01
    n = [B.node(Lf * i / nel, 0, 0) for i in range(nel + 1)]
    B.support(n[0], ["x"])
    for a, b in zip(n[:-1], n[1:]):
        B.element("beam2", [a, b], bp)
    gs = B.ground_spring_property(distribution="line", z={"behaviour": "compression_only", "k": kbed})
    h = Lf / nel
    springs = [B.element("ground_spring1", [n[i]], gs, factor=h if 0 < i < nel else h / 2) for i in range(nel + 1)]
    lc = B.loadcase("P")
    iload = int(round((Lf / 2 + e) / h))
    B.load("NodeLoad", lc, node=n[iload], coordinate_system="global", values={"fz": -P})
    B.task("linear_static", [B.case("P", {lc: 1.0})])
    r = Run(B)
    q = r.case().quantities["spring_force"]
    f = np.array([q["values"][q["rows"].index(s)][2] for s in springs])
    trib = np.array([h if 0 < i < nel else h / 2 for i in range(nel + 1)])
    p = -f / trib
    c = 3 * (Lf / 2 - e)
    src = "rigid footing, no tension: contact length 3 (L/2 - e), p_max = 2P / contact length"
    contact_len = trib[p > 1e-6 * p.max()].sum()
    return [result("Footing with uplift", "largest bearing pressure", p.max(), 2 * P / c, "N/m", src, tol=0.01),
            result("Footing with uplift", "contact length", contact_len, c, "m", src, tol=0.01),
            result("Footing with uplift", "sum of bearing forces", -f.sum(), P, "N", "equilibrium", tol=1e-5)]


def _graded(start, first, end, growth):
    v = [start]
    step = first
    while v[-1] + step * 1.5 < end:
        v.append(v[-1] + step)
        step *= growth
    v.append(end)
    return np.array(v)


def hertz_cylinder(nc=32, layers=1):
    """NAFEMS contact benchmark 1 (Konter 2006), frictionless: steel cylinder on an aluminium block, plane strain."""
    R, F, t = 0.05, 35.0e6, 0.001                     # 35 kN/mm
    E1, E2, nu = 210e9, 70e9, 0.3
    Es = 2 * E1 * E2 / (E2 * (1 - nu ** 2) + E1 * (1 - nu ** 2))
    a_ref = math.sqrt(8 * F * R / (math.pi * Es))
    p_ref = math.sqrt(F * Es / (2 * math.pi * R))
    B = Builder(f"contact-hertz-cylinder-{nc}", global_restraints={"y": "fixed"})
    steel = B.solid_property(B.material(E1, nu, name="Steel"))
    alu = B.solid_property(B.material(E2, nu, name="Aluminium"))
    phi_c = math.asin(1.7 * a_ref / R)
    phis = np.concatenate([np.linspace(0, phi_c, nc + 1), _graded(phi_c, phi_c / nc, math.pi, 1.18)[1:]])
    dr = R * phi_c / nc
    radii = R - _graded(0.0, dr, R * 0.94, 1.22)      # from the surface inwards
    radii = radii[::-1]                               # increasing
    ys = np.linspace(0, t, layers + 1)
    cyl = Grid(B, radii, phis, ys, lambda r, ph, y: (r * math.sin(ph), y, R - r * math.cos(ph))).fill("hex8", steel)
    centre = [B.node(0, y, R) for y in ys]
    for j in range(len(phis) - 1):                    # core of wedges around the axis
        for k in range(layers):
            B.element("wedge6", [centre[k], cyl.node(0, j + 1, k), cyl.node(0, j, k), centre[k + 1], cyl.node(0, j + 1, k + 1), cyl.node(0, j, k + 1)], steel)
    xs = np.concatenate([R * np.sin(phis[:nc + 1]), _graded(R * math.sin(phi_c), dr, 0.1, 1.22)[1:]])
    zs = -_graded(0.0, dr, 0.2, 1.22)[::-1]
    blk = Grid(B, xs, ys, zs, lambda x, y, z: (x, y, z)).fill("hex8", alu)
    top = len(zs) - 1
    for (i, j, k), n in blk.N.items():
        s = (["x"] if i == 0 else []) + (["z"] if k == 0 else [])
        if s:
            B.support(n, s)
    for (i, j, k), n in cyl.N.items():
        if j == 0 or j == len(phis) - 1:
            B.support(n, ["x"])
    for n in centre:
        B.support(n, ["x"])
    ni = len(radii) - 1
    springs = []
    for j in range(nc + 1):
        gap = R * (1 - math.cos(phis[j]))
        for k in range(layers + 1):
            springs.append((j, k, B.element("spring2", [blk.node(j, k, top), cyl.node(ni, j, k)], x_axis=[0.0, 0.0, 1.0], y_axis=[0.0, 1.0, 0.0],
                                            dofs={"x": {"behaviour": "gap", "k": 2.0e13, "gap_neg": gap, "gap_pos": 1.0}})))
    lc = B.loadcase("F")
    for k in range(layers + 1):
        w = (1.0 if 0 < k < layers else 0.5) / layers
        B.load("NodeLoad", lc, node=cyl.node(ni, len(phis) - 1, k), coordinate_system="global", values={"fz": -0.5 * F * t * w})
    B.task("linear_static", [B.case("F", {lc: 1.0})])
    r = Run(B)
    q = r.case().quantities["spring_force"]
    fj = np.zeros(nc + 1)
    for j, k, sid in springs:
        fj[j] += -q["values"][q["rows"].index(sid)][0]
    x = xs[:nc + 1]
    trib = np.zeros(nc + 1)
    trib[1:-1] = 0.5 * (x[2:] - x[:-2])
    trib[0] = 0.5 * (x[1] - x[0])
    trib[-1] = 0.5 * (x[-1] - x[-2])
    p = fj / (trib * t)
    total = fj.sum() / t
    xbar = (fj * x).sum() / fj.sum()
    a_est = 3 * math.pi * xbar / 4                    # Hertz profile: centroid of the half pressure at 4a / (3 pi)
    name = f"NAFEMS contact 1: cylinder on block ({nc} elements over 1.7a)"
    src = "Konter, Advanced Finite Element Contact Benchmarks, NAFEMS 2006; Hertz: a = 6.21 mm, p_max = 3585 MPa"
    # the node on the axis carries half a tributary width with the largest gradient: use a parabola through nodes 1..3
    k = np.polyfit(x[1:4] ** 2, p[1:4] ** 2, 1)
    p0 = math.sqrt(k[1])
    return [result(name, "contact force / applied force", total, 0.5 * F, "N/m", "equilibrium", tol=1e-6),
            result(name, "largest contact pressure", p0, p_ref, "Pa", src, tol=0.02),
            result(name, "contact half-width", a_est, a_ref, "m", src, tol=0.02),
            result(name, "iterations converged", 1.0 if r.case().attrs.get("completion") == "complete" else 0.0, 1.0, "-", "results.md §2 [P26]", tol=0)], (x, p, a_ref, p_ref)


def hertz():
    return hertz_cylinder(32)[0]


def stacked_blocks():
    """Two solid blocks with a compression-only interface of node-to-node springs: uniform pressure passes exactly."""
    E, nu, p = 3.0e10, 0.0, 2.0e6
    B = Builder("contact-stacked-blocks")
    prop = B.solid_property(B.material(E, nu))
    lines = np.linspace(0, 1, 4)
    low = Grid(B, lines, lines, np.linspace(0, 1, 3)).fill("hex8", prop)
    up = Grid(B, lines, lines, np.linspace(1, 2, 3)).fill("hex8", prop)
    for (i, j, k), n in low.N.items():
        if k == 0:
            B.support(n, ["z"])
        if i == 0:
            B.support(n, ["x"])
        if j == 0:
            B.support(n, ["y"])
    for (i, j, k), n in up.N.items():
        if i == 0:
            B.support(n, ["x"])
        if j == 0:
            B.support(n, ["y"])
    springs = []
    for i in range(4):
        for j in range(4):
            w = (0.5 if i in (0, 3) else 1.0) * (0.5 if j in (0, 3) else 1.0) / 9.0     # area that the node carries
            springs.append(B.element("spring2", [low.node(i, j, 2), up.node(i, j, 0)], x_axis=[0.0, 0.0, 1.0], y_axis=[0.0, 1.0, 0.0],
                                     factor=w, dofs={"x": {"behaviour": "compression_only", "k": 1.0e15}}))
    lc = B.loadcase("pressure")
    lc2 = B.loadcase("uplift")
    from .solids import _surface
    for (i, j, k), ids in up.cells.items():
        if k == 1:
            e = next(x for x in B.elements if x["id"] == ids[0])
            _surface(B, lc, e, lambda X: abs(X[2] - 2.0) < 1e-9, {"fz": -p})
    B.task("linear_static", [B.case("pressure", {lc: 1.0})])
    r = Run(B)
    q = r.case().quantities["spring_force"]
    total = -sum(q["values"][q["rows"].index(s)][0] for s in springs)
    sz = r.case().quantities["solid_stress"]["values"][..., 2]
    src = "exact: uniform compression passes the interface"
    return [result("Stacked blocks with a contact interface", "interface force", total, p, "N", src, tol=1e-8),
            result("Stacked blocks with a contact interface", "sz in both blocks (largest deviation)", sz.ravel()[np.argmax(abs(sz + p))], -p, "Pa", src, tol=1e-6),
            result("Stacked blocks with a contact interface", "uz at the top", r.u(up.node(0, 0, 2))[2], -p * 2 / E, "m", src, tol=1e-4)]





FRICTION = lambda mu: {"extensions": {"osmf_solver": {"friction": {"mu": mu}}}}


def friction_block():
    """A block pressed on a plane and pushed sideways against a soft spring: sticks below mu N, slides above."""
    mu, N, kn, kt, kr = 0.3, 1000.0, 1.0e9, 1.0e8, 1.0e5
    out = []
    name = "Block on a plane with Coulomb friction (mu = 0.3, N = 1 kN)"
    for T in (200.0, 500.0):
        B = Builder(f"contact-friction-block-{int(T)}", global_restraints={k: "fixed" for k in ("y", "xx", "yy", "zz")})
        g = B.node(0, 0, 0, support=["x", "y", "z"])
        n = B.node(0, 0, 0)
        w = B.node(1, 0, 0, support=["x", "y", "z"])
        c = B.element("spring2", [g, n], x_axis=[0.0, 0.0, 1.0], y_axis=[1.0, 0.0, 0.0],
                      dofs={"x": {"behaviour": "compression_only", "k": kn}, "y": {"behaviour": "linear", "k": kt}, "z": {"behaviour": "linear", "k": kt}}, **FRICTION(mu))
        r = B.element("spring2", [n, w], x_axis=[1.0, 0.0, 0.0], y_axis=[0.0, 1.0, 0.0], dofs={"x": {"behaviour": "linear", "k": kr}})
        lc = B.loadcase("F")
        B.load("NodeLoad", lc, node=n, coordinate_system="global", values={"fz": -N, "fx": T})
        B.task("linear_static", [B.case("F", {lc: 1.0})])
        run = Run(B)
        q = run.case().quantities["spring_force"]
        fc = q["values"][q["rows"].index(c)]
        fr = q["values"][q["rows"].index(r)]
        stick = T <= mu * N
        fric = T * kt / (kt + kr) if stick else mu * N
        out.append(result(name, f"friction force at T = {T:.0f} N ({'sticks' if stick else 'slides'})", abs(fc[1]), fric, "N", "Coulomb", tol=1e-6))
        out.append(result(name, f"force in the retaining spring at T = {T:.0f} N", abs(fr[0]), T - fric, "N", "equilibrium", tol=1e-6))
        out.append(result(name, f"displacement at T = {T:.0f} N", run.u(n)[0], (T - fric) / kr, "m", "equilibrium", tol=1e-6))
    return out


def friction_bar(ne=200):
    """A bar pressed on a plane and pulled at its end: slip over a part of the length, then unloaded (a load history)."""
    L, EA, p, mu, F = 2.0, 2.0e8, 5.0e4, 0.3, 1.2e4
    a = F / (mu * p)                                        # slip length 0.8 m
    B = Builder("contact-friction-bar", global_restraints={k: "fixed" for k in ("y", "xx", "yy", "zz")})
    Emod = 2.0e11
    A = EA / Emod
    prop = _beam(B, E=Emod, I=1.0e-6, A=A)
    h = L / ne
    nodes = [B.node(i * h, 0, 0) for i in range(ne + 1)]
    for i in range(ne):
        B.element("beam2", [nodes[i], nodes[i + 1]], prop)
    press, pull = B.loadcase("press"), B.loadcase("pull")
    springs = []
    for i, n in enumerate(nodes):
        g = B.node(i * h, 0, 0, support=["x", "y", "z"])
        wgt = 0.5 if i in (0, ne) else 1.0
        springs.append(B.element("spring2", [g, n], x_axis=[0.0, 0.0, 1.0], y_axis=[1.0, 0.0, 0.0],
                                 dofs={"x": {"behaviour": "compression_only", "k": 1.0e10 * wgt}, "y": {"behaviour": "linear", "k": 1.0e11 * wgt},
                                       "z": {"behaviour": "linear", "k": 1.0e11 * wgt}}, **FRICTION(mu)))
        B.load("NodeLoad", press, node=n, coordinate_system="global", values={"fz": -p * h * wgt})
    B.load("NodeLoad", pull, node=nodes[-1], coordinate_system="global", values={"fx": F})
    B.task("nonlinear_static", [B.case("pressed", {press: 1.0}), B.case("pulled", {press: 1.0, pull: 1.0}), B.case("released", {press: 1.0})],
           load_steps=4, solver={"sequence": True})
    run = Run(B)
    name = f"Bar on a plane with friction, pulled and released ({ne} elements)"
    src = "shear lag with Coulomb friction: slip length F / (mu p), end displacement F^2 / (2 EA mu p)"
    u1, u2 = run.u(nodes[-1], 1)[0], run.u(nodes[-1], 2)[0]
    q = run.case(1).quantities["spring_force"]
    fy = np.array([abs(q["values"][q["rows"].index(s)][1]) for s in springs])
    lim = mu * p * h * np.array([0.5 if i in (0, ne) else 1.0 for i in range(ne + 1)])
    slipping = (fy > 0.999 * lim).sum() * h
    ok = all(c.attrs.get("completion") == "complete" for c in run.cases)
    return [result(name, "end displacement under the pull", u1, F ** 2 / (2 * EA * mu * p), "m", src, tol=0.01),
            result(name, "slip length under the pull", slipping, a, "m", src, tol=0.02),
            result(name, "sum of the friction forces", fy.sum(), F, "N", "equilibrium", tol=1e-6),
            result(name, "end displacement left after release", u2, F ** 2 / (4 * EA * mu * p), "m", "reversed slip over half the length", tol=0.01),
            result(name, "all steps converged", 1.0 if ok else 0.0, 1.0, "-", "results.md §2 [P26]", tol=0)]


BENCHMARKS = [cantilever_gap, beam_liftoff, footing_liftoff, stacked_blocks, hertz, friction_block, friction_bar]
