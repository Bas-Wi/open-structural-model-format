"""Benchmarks for submodelling: a fine local model driven by the displacements of a coarse global model."""
from __future__ import annotations

import numpy as np

from osmf_solver.builder import Builder

from .common import Run, result
from .shells import _plate_mesh

E, NU = 2.1e11, 0.0
L, H, T, P = 10.0, 1.0, 0.1, 1.0e5
X0, X1 = 4.0, 6.0


def _local(name, n_x=16, n_z=8):
    """A fine shell model of the part X0..X1 of the cantilever, in the x-z plane. Returns (builder, node grid, m)."""
    S = Builder(name + "-local")
    prop = S.shell_property(S.material(E, NU), T)
    fmap = lambda s, t: (X0 + s * (X1 - X0), 0.0, -H / 2 + t * H)
    grid, f = {}, 1

    def node(i, j):
        if (i, j) not in grid:
            grid[(i, j)] = S.node(*fmap(i / n_x, j / n_z))
        return grid[(i, j)]
    for i in range(n_x):
        for j in range(n_z):
            S.element("quad4", [node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)], prop)
    return S, grid, (n_x, n_z)


def _check(out, name, r, S, grid, nn, sub_case, source):
    """Bending stress at the top and deflection at the middle of the submodel against beam theory."""
    n_x, n_z = nn
    am = r.ams[S.am["id"]]
    cr = [c for c in r.cases if c.case_id == sub_case][0]
    I = T * H ** 3 / 12
    top = grid[(n_x // 2, n_z)]
    mid = grid[(n_x // 2, n_z // 2)]
    x = 0.5 * (X0 + X1)
    w = P * x * x * (3 * L - x) / (6 * E * I) + P * x / (5 / 6 * E / 2 * T * H)          # with shear deformation
    u = cr.u.reshape(-1, 6)[am.node_index[mid]]
    out.append(result(name, "deflection at the middle of the submodel", abs(u[2]), w, "m", "cantilever with shear deformation", source, tol=0.01))
    q = cr.quantities["shell_force"]
    comps = q["components"].split()
    vals = []
    for k, eid in enumerate(q["rows"]):
        el = am.elements[am.element_index[eid]]
        if top in el["nodes"]:
            vals.append(q["values"][k][el["nodes"].index(top)][comps.index("nx")])
    sig = abs(np.mean(vals)) / T
    out.append(result(name, "bending stress at the top fibre in the middle of the submodel", sig, P * (L - x) * (H / 2) / I, "Pa", "M z / I", source, tol=0.03))


def shell_to_shell():
    """Cantilever as a coarse shell model; a fine shell submodel of its middle part, driven at both cuts."""
    out = []
    name = "Submodel: fine Shells in a coarse Shell model"
    B = Builder("submodel-shell-shell")
    prop = B.shell_property(B.material(E, NU), T)
    grid = {}

    def node(i, j):
        if (i, j) not in grid:
            grid[(i, j)] = B.node(L * i / 20, 0.0, -H / 2 + H * j / 4)
        return grid[(i, j)]
    for i in range(10):
        for j in range(2):
            I, J = 2 * i, 2 * j
            B.element("quad8", [node(I, J), node(I + 2, J), node(I + 2, J + 2), node(I, J + 2), node(I + 1, J), node(I + 2, J + 1), node(I + 1, J + 2), node(I, J + 1)], prop)
    for (i, j), nid in grid.items():
        if i == 0:
            B.support(nid, ("x", "y", "z", "xx", "yy", "zz"))
        else:
            B.support(nid, ("y", "xx", "zz"))
    lc = B.loadcase("P")
    tips = [grid[(20, j)] for j in range(5)]
    for nid, wgt in zip(tips, (1 / 12, 1 / 3, 1 / 6, 1 / 3, 1 / 12)):
        B.load("NodeLoad", lc, node=nid, values={"fz": -P * wgt})
    gcase = B.case("global", {lc: 1.0})
    B.task("linear_static", [gcase])
    S, sg, nn = _local("submodel-shell-shell")
    for nid in S.nodes["id"]:
        S.support(nid, ("y", "xx", "zz"))
    scase = S.case("local", {})
    cut = [sg[(i, j)] for i in (0, nn[0]) for j in range(nn[1] + 1)]
    S.task("linear_static", [scase], solver={"submodel": {"nodes": cut, "driving": {scase: gcase}, "tolerance": 0.05}})
    B.attach(S)
    r = Run(B)
    _check(out, name, r, S, sg, nn, scase, "global: 10 x 2 quad8; local: 16 x 8 quad4 over 2 m")
    return out


def beam_to_shell():
    """Cantilever as Beams; a shell submodel of its middle part, driven by the Beam: plane sections at the cuts."""
    out = []
    name = "Submodel: Shells in a Beam model"
    B = Builder("submodel-beam-shell", global_restraints={"y": "fixed", "xx": "fixed", "zz": "fixed"})
    prop = B.beam_property(B.material(E, NU), B.section_parametric("rectangle", h=H, b=T))
    ns = [B.node(L * i / 10, 0, 0) for i in range(11)]
    for a, c in zip(ns[:-1], ns[1:]):
        B.element("beam2", [a, c], prop)
    B.support(ns[0], ("x", "z", "yy"))
    lc = B.loadcase("P")
    B.load("NodeLoad", lc, node=ns[-1], values={"fz": -P})
    gcase = B.case("global", {lc: 1.0})
    B.task("linear_static", [gcase])
    S, sg, nn = _local("submodel-beam-shell")
    for nid in S.nodes["id"]:
        S.support(nid, ("y", "xx", "zz"))
    scase = S.case("local", {})
    cut = [sg[(i, j)] for i in (0, nn[0]) for j in range(nn[1] + 1)]
    S.task("linear_static", [scase], solver={"submodel": {"nodes": cut, "driving": {scase: gcase}, "tolerance": 0.6}})
    B.attach(S)
    r = Run(B)
    _check(out, name, r, S, sg, nn, scase, "global: 10 Beam elements; local: 16 x 8 quad4 over 2 m, boundary nodes up to 0.5 m from the axis")
    return out


def beam_to_solid():
    """Cantilever as Beams; a submodel of Solids of its middle part, driven at the two cut faces."""
    out = []
    name = "Submodel: Solids in a Beam model"
    B = Builder("submodel-beam-solid", global_restraints={"y": "fixed", "xx": "fixed", "zz": "fixed"})
    prop = B.beam_property(B.material(E, NU), B.section_parametric("rectangle", h=H, b=T))
    ns = [B.node(L * i / 10, 0, 0) for i in range(11)]
    for a, c in zip(ns[:-1], ns[1:]):
        B.element("beam2", [a, c], prop)
    B.support(ns[0], ("x", "z", "yy"))
    lc = B.loadcase("P")
    B.load("NodeLoad", lc, node=ns[-1], values={"fz": -P})
    gcase = B.case("global", {lc: 1.0})
    B.task("linear_static", [gcase])
    S = Builder("submodel-beam-solid-local")
    sp = S.solid_property(S.material(E, NU))
    nx, ny, nz = 16, 1, 8
    g = {}

    def node(i, j, k):
        if (i, j, k) not in g:
            g[(i, j, k)] = S.node(X0 + (X1 - X0) * i / nx, -T / 2 + T * j / ny, -H / 2 + H * k / nz)
        return g[(i, j, k)]
    els = {}
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                els[(i, j, k)] = S.element("hex8", [node(i, j, k), node(i + 1, j, k), node(i + 1, j + 1, k), node(i, j + 1, k),
                                                    node(i, j, k + 1), node(i + 1, j, k + 1), node(i + 1, j + 1, k + 1), node(i, j + 1, k + 1)], sp)
    scase = S.case("local", {})
    cut = [nid for (i, j, k), nid in g.items() if i in (0, nx)]
    S.task("linear_static", [scase], solver={"submodel": {"nodes": cut, "driving": {scase: gcase}, "tolerance": 0.6}})
    B.attach(S)
    r = Run(B)
    am = r.ams[S.am["id"]]
    cr = [c for c in r.cases if c.case_id == scase][0]
    I = T * H ** 3 / 12
    x = 0.5 * (X0 + X1)
    w = P * x * x * (3 * L - x) / (6 * E * I) + P * x / (5 / 6 * E / 2 * T * H)
    u = cr.u.reshape(-1, 6)[am.node_index[g[(nx // 2, 0, nz // 2)]]]
    src = "global: 10 Beam elements; local: 16 x 1 x 8 hex8 over 2 m"
    out.append(result(name, "deflection at the middle of the submodel", abs(u[2]), w, "m", "cantilever with shear deformation", src, tol=0.01))
    q = cr.quantities["solid_stress"]
    comps = q["components"].split()
    top = g[(nx // 2, 0, nz)]
    vals = []
    for kk, eid in enumerate(q["rows"]):
        el = am.elements[am.element_index[eid]]
        if top in el["nodes"]:
            vals.append(q["values"][kk][el["nodes"].index(top)][comps.index("sx")])
    out.append(result(name, "bending stress at the top fibre in the middle of the submodel", abs(np.mean(vals)), P * (L - x) * (H / 2) / I, "Pa", "M z / I", src, tol=0.03))
    return out


BENCHMARKS = [shell_to_shell, beam_to_shell, beam_to_solid]
