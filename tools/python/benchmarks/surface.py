"""Surface contact with friction between Solids and Shells with meshes that do not match (Contact, specification/contact.md)."""
from __future__ import annotations

import math

import numpy as np

from osmf_solver.builder import Builder

from .common import Grid, Run, result
from .contact import _graded

E, NU = 2.1e11, 0.3


def _plate(B, prop, x0, x1, y0, y1, nx, ny, z):
    """quad4 Shell grid with its normal along +z; returns node ids (nx+1, ny+1) and element ids."""
    xs, ys = np.linspace(x0, x1, nx + 1), np.linspace(y0, y1, ny + 1)
    n = [[B.node(x, y, z) for y in ys] for x in xs]
    el = [B.element("quad4", [n[i][j], n[i + 1][j], n[i + 1][j + 1], n[i][j + 1]], prop) for i in range(nx) for j in range(ny)]
    return n, el


def _contact(run, n=0):
    q = run.case(n).quantities["contact_force"]
    return np.asarray(q["values"])


def _sliding(upper, lower):
    """A plate pressed on a base and pushed sideways: sticks below mu N and slides above (springs hold it back)."""
    mu, p, a = 0.3, 2.0e5, 0.6
    N = p * a * a
    out = []
    name = f"Surface contact with friction: {upper} on {lower}, meshes do not match"
    for T in (0.5 * mu * N, 1.5 * mu * N):
        B = Builder(f"surface-{upper}-on-{lower}-{int(T)}", global_restraints={} if "shell" in (upper, lower) else {k: "fixed" for k in ("xx", "yy", "zz")})
        mat = B.material(E, NU, name="Steel")
        ts = 0.02
        if lower == "solid":
            g = Grid(B, np.linspace(0, 1, 6), np.linspace(0, 1, 6), np.linspace(-0.2, 0, 2)).fill("hex8", B.solid_property(mat))
            for (i, j, k), nd in g.N.items():
                if k == 0:
                    B.support(nd, ["x", "y", "z"])
            low = [e for ids in g.cells.values() for e in ids]
            z0 = 0.0
        else:
            nl, low = _plate(B, B.shell_property(mat, ts), 0, 1, 0, 1, 5, 5, -ts / 2)
            for row in nl:
                for nd in row:
                    B.support(nd, ["x", "y", "z", "xx", "yy", "zz"])
            z0 = 0.0
        lc = B.loadcase("press and push")
        nx = 4
        w = lambda i: (0.5 if i in (0, nx) else 1.0) / nx
        if upper == "solid":
            g = Grid(B, np.linspace(0.2, 0.8, nx + 1), np.linspace(0.2, 0.8, nx + 1), np.linspace(z0, z0 + 0.1, 2)).fill("hex8", B.solid_property(mat))
            up = [e for ids in g.cells.values() for e in ids]
            top = {(i, j): g.node(i, j, 1) for i in range(nx + 1) for j in range(nx + 1)}
            bot = {(i, j): g.node(i, j, 0) for i in range(nx + 1) for j in range(nx + 1)}
        else:
            nu_, up = _plate(B, B.shell_property(mat, ts), 0.2, 0.8, 0.2, 0.8, nx, nx, z0 + ts / 2)
            top = bot = {(i, j): nu_[i][j] for i in range(nx + 1) for j in range(nx + 1)}
        kr = 1.0e6
        gs = B.ground_spring_property(x={"behaviour": "linear", "k": kr / (nx + 1) ** 2})
        hold = []
        for (i, j), nd in top.items():
            B.load("NodeLoad", lc, node=nd, coordinate_system="global", values={"fz": -N * w(i) * w(j)})
        for (i, j), nd in bot.items():
            B.load("NodeLoad", lc, node=nd, coordinate_system="global", values={"fx": T * w(i) * w(j)})
            hold.append(B.element("ground_spring1", [nd], gs))
        B.contact(up, low, friction=mu, name="plate on base")
        B.task("linear_static", [B.case("press and push", {lc: 1.0})])
        run = Run(B)
        c = _contact(run)
        q = run.case().quantities["spring_force"]
        held = sum(abs(q["values"][q["rows"].index(s)][0]) for s in hold)
        slides = T > mu * N
        # sticking: the resultant along the push (the pressed plate also spreads sideways, which friction resists)
        fric = np.hypot(c[:, 1], c[:, 2]).sum() if slides else abs(c[:, 2].sum())
        tag = "slides" if slides else "sticks"
        out.append(result(name, f"sum of the normal forces ({tag})", c[:, 0].sum(), N, "N", "equilibrium", tol=1e-6))
        out.append(result(name, f"sum of the friction forces ({tag})", fric, mu * N if slides else T, "N", "Coulomb: mu N when sliding, the push when sticking", tol=1e-6 if slides else 0.01))
        out.append(result(name, f"friction and holding springs / push ({tag})", (fric + held) / T, 1.0, "-", "equilibrium", tol=1e-6))
        out.append(result(name, f"iterations converged ({tag})", 1.0 if run.case().attrs.get("completion") == "complete" else 0.0, 1.0, "-", "results.md §2 [P26]", tol=0))
        if not slides:
            inner = c[:, 3][c[:, 3] > 0]
            out.append(result(name, "mean contact pressure / applied pressure", (c[:, 0].sum() / (a * a)) / p, 1.0, "-", "equilibrium", tol=1e-6))
    return out


def solid_on_solid():
    return _sliding("solid", "solid")


def shell_on_solid():
    return _sliding("shell", "solid")


def solid_on_shell():
    return _sliding("solid", "shell")


def shell_on_shell():
    return _sliding("shell", "shell")


def leaf_springs(members=False):
    """Two cantilever plates above each other with a gap: the upper one is loaded at its tip and comes to rest on the lower one."""
    L, b, t1, t2, gap, P = 1.0, 0.2, 0.02, 0.015, 0.004, 400.0
    Em = 2.0e11
    I1, I2 = b * t1 ** 3 / 12, b * t2 ** 3 / 12
    c1, c2 = L ** 3 / (3 * Em * I1), L ** 3 / (3 * Em * I2)
    R = (P * c1 - gap) / (c1 + c2)
    B = Builder("surface-leaf-springs" + ("-members" if members else ""))
    mat = B.material(Em, 0.0, name="Steel")
    z2 = -(t1 + t2) / 2 - gap
    p1, p2 = B.shell_property(mat, t1), B.shell_property(mat, t2)
    n1, e1 = _plate(B, p1, 0, L, 0, b, 10, 2, 0.0)
    n2, e2 = _plate(B, p2, 0, L, 0, b, 7, 3, z2)
    if members:
        # the two plates as Shells of the Structural Model; the elements name the Shell they were generated from
        shells = []
        for k, (z, prop, els) in enumerate(((0.0, p1, e1), (z2, p2, e2))):
            corners = [B._obj("nodes", "Node", position=[x, y, z])
                       for q, (x, y) in enumerate(((0, 0), (L, 0), (L, b), (0, b)))]
            shells.append(B._obj("shells", "Shell", name=("upper", "lower")[k] + " plate", group="G1", outline={"nodes": corners}, shell_property=prop))
            for e in B.elements:
                if e["id"] in set(els):
                    e["source"] = shells[-1]
        B.nodes["number"] = [n + 100 for n in B.nodes["number"]]      # generated nodes and elements number above those of the Structural Model [O16]
        for e in B.elements:
            e["number"] += 100
    for n in (n1, n2):
        for nd in n[0]:
            B.support(nd, ["x", "y", "z", "xx", "yy", "zz"])
    lc = B.loadcase("P")
    for j, nd in enumerate(n1[-1]):
        B.load("NodeLoad", lc, node=nd, coordinate_system="global", values={"fz": -P * (0.25 if j in (0, 2) else 0.5)})
    if members:
        B.member_contact([shells[0]], [shells[1]], name="leaf on leaf")
    else:
        B.contact(e1, e2, name="leaf on leaf")
    B.task("linear_static", [B.case("P", {lc: 1.0})])
    run = Run(B)
    c = _contact(run)
    name = "Two cantilever plates with a gap of 4 mm (Shells on Shells, 10 and 7 elements)" + (", contact between the Shells of the Structural Model" if members else "")
    src = "beam theory: contact at the tip, R = (P L^3 / 3 E I1 - gap) / (L^3 / 3 E I1 + L^3 / 3 E I2)"
    return [result(name, "contact force", c[:, 0].sum(), R, "N", src, tol=0.02),
            result(name, "tip deflection of the upper plate", -run.u(n1[-1][1])[2], (P - R) * c1, "m", src, tol=0.02),
            result(name, "tip deflection of the lower plate", -run.u(n2[-1][1])[2], R * c2, "m", src, tol=0.02),
            result(name, "nodes in contact", float((c[:, 0] > 0).sum()), 3.0, "-", "the tip line only", tol=0)]


def hertz_surface(nc=32, nb=21):
    """NAFEMS contact benchmark 1 with meshes that do not match: nc elements on the cylinder, nb on the block over the same width."""
    R, F, t = 0.05, 35.0e6, 0.001
    E1, E2, nu = 210e9, 70e9, 0.3
    Es = 2 * E1 * E2 / (E2 * (1 - nu ** 2) + E1 * (1 - nu ** 2))
    a_ref = math.sqrt(8 * F * R / (math.pi * Es))
    p_ref = math.sqrt(F * Es / (2 * math.pi * R))
    B = Builder(f"surface-hertz-{nc}-{nb}", global_restraints={"y": "fixed"})
    steel = B.solid_property(B.material(E1, nu, name="Steel"))
    alu = B.solid_property(B.material(E2, nu, name="Aluminium"))
    phi_c = math.asin(1.7 * a_ref / R)
    phis = np.concatenate([np.linspace(0, phi_c, nc + 1), _graded(phi_c, phi_c / nc, math.pi, 1.18)[1:]])
    dr = R * phi_c / nc
    radii = (R - _graded(0.0, dr, R * 0.94, 1.22))[::-1]
    ys = np.array([0.0, t])
    cyl = Grid(B, radii, phis, ys, lambda r, ph, y: (r * math.sin(ph), y, R - r * math.cos(ph))).fill("hex8", steel)
    centre = [B.node(0, y, R) for y in ys]
    for j in range(len(phis) - 1):
        B.element("wedge6", [centre[0], cyl.node(0, j + 1, 0), cyl.node(0, j, 0), centre[1], cyl.node(0, j + 1, 1), cyl.node(0, j, 1)], steel)
    xc = R * math.sin(phi_c)
    db = xc / nb
    xs = np.concatenate([np.linspace(0, xc, nb + 1), _graded(xc, db, 0.1, 1.22)[1:]])
    zs = -_graded(0.0, db, 0.2, 1.22)[::-1]
    blk = Grid(B, xs, ys, zs, lambda x, y, z: (x, y, z)).fill("hex8", alu)
    for (i, j, k), n in blk.N.items():
        sup = (["x"] if i == 0 else []) + (["z"] if k == 0 else [])
        if sup:
            B.support(n, sup)
    for (i, j, k), n in cyl.N.items():
        if j == 0 or j == len(phis) - 1:
            B.support(n, ["x"])
    for n in centre:
        B.support(n, ["x"])
    ni = len(radii) - 1
    lc = B.loadcase("F")
    for k in range(2):
        B.load("NodeLoad", lc, node=cyl.node(ni, len(phis) - 1, k), coordinate_system="global", values={"fz": -0.25 * F * t})
    slave = [e for (i, j, k), ids in cyl.cells.items() if i == ni - 1 and j < nc for e in ids]
    master = [e for (i, j, k), ids in blk.cells.items() if k == len(zs) - 2 and i < nb + 4 for e in ids]
    B.contact(slave, master, name="cylinder on block", tolerance=1.5 * R * (1 - math.cos(phi_c)), stiffness=4.0e14)
    B.task("linear_static", [B.case("F", {lc: 1.0})])
    r = Run(B)
    q = r.case().quantities["contact_force"]
    idx = {nid: k for k, nid in enumerate(q["rows"])}
    fj = np.zeros(nc + 1)
    for j in range(nc + 1):
        for k in range(2):
            n = cyl.node(ni, j, k)
            if n in idx:
                fj[j] += q["values"][idx[n]][0]
    x = R * np.sin(phis[:nc + 1])
    trib = np.zeros(nc + 1)
    trib[1:-1] = 0.5 * (x[2:] - x[:-2])
    trib[0], trib[-1] = 0.5 * (x[1] - x[0]), 0.5 * (x[-1] - x[-2])
    p = fj / (trib * t)
    xbar = (fj * x).sum() / fj.sum()
    # node-to-surface pressures scatter from node to node when the meshes do not match: fit the Hertz ellipse
    # p^2 = p0^2 (1 - x^2 / a^2) through the nodes well inside the contact
    use = (p > 0.4 * p.max()) & (np.arange(nc + 1) > 0)
    kk = np.polyfit(x[use] ** 2, p[use] ** 2, 1)
    name = f"NAFEMS contact 1 with surface contact: {nc} elements on the cylinder against {nb} on the block"
    src = "Konter, Advanced Finite Element Contact Benchmarks, NAFEMS 2006; Hertz: a = 6.21 mm, p_max = 3585 MPa"
    scatter = np.abs(p[use] / (math.sqrt(kk[1]) * np.sqrt(np.clip(1 - x[use] ** 2 * (-kk[0] / kk[1]), 1e-9, None))) - 1).max()
    hertz_surface.scatter = scatter
    return [result(name, "contact force / applied force", fj.sum() / t, 0.5 * F, "N/m", "equilibrium", tol=1e-6),
            result(name, "largest contact pressure (ellipse through the nodal pressures)", math.sqrt(kk[1]), p_ref, "Pa", src, tol=0.03),
            result(name, "contact half-width", 3 * math.pi * xbar / 4, a_ref, "m", src, tol=0.03),
            result(name, "iterations converged", 1.0 if r.case().attrs.get("completion") == "complete" else 0.0, 1.0, "-", "results.md §2 [P26]", tol=0)]


def contact_region():
    """A plate on a block, with the Contact of the Structural Model limited to a region of the plate and to the top face of the block."""
    p, ts = 2.0e5, 0.02
    B = Builder("surface-region")
    mat = B.material(E, NU, name="Steel")
    sprop, vprop = B.shell_property(mat, ts), B.solid_property(mat)
    node = lambda x, y, z: B._obj("nodes", "Node", position=[x, y, z])
    # Structural Model: the block as a Solid with six Faces, the plate as a Shell, and the region as a Loop of Nodes
    c = {(i, j, k): node(i * 1.0, j * 1.0, -0.2 + 0.2 * k) for i in (0, 1) for j in (0, 1) for k in (0, 1)}
    quad = lambda *keys: {"nodes": [c[q] for q in keys]}
    faces = [quad((0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0)), quad((0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)),
             quad((0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)), quad((1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)),
             quad((1, 1, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)), quad((0, 1, 0), (0, 0, 0), (0, 0, 1), (0, 1, 1))]
    block = B._obj("solids", "Solid", name="block", group="G1", faces=faces, solid_property=vprop)
    corners = [node(x, y, ts / 2) for x, y in ((0.2, 0.2), (0.8, 0.2), (0.8, 0.8), (0.2, 0.8))]
    plate = B._obj("shells", "Shell", number=2, name="plate", group="G1", outline={"nodes": corners}, shell_property=sprop)
    region = {"nodes": [corners[0], node(0.5, 0.2, ts / 2), node(0.5, 0.8, ts / 2), corners[3]]}
    # Analysis Model
    g = Grid(B, np.linspace(0, 1, 6), np.linspace(0, 1, 6), np.linspace(-0.2, 0, 2)).fill("hex8", vprop)
    for (i, j, k), nd in g.N.items():
        if k == 0:
            B.support(nd, ["x", "y", "z"])
    low = set(e for ids in g.cells.values() for e in ids)
    nx = 4
    n1, up = _plate(B, sprop, 0.2, 0.8, 0.2, 0.8, nx, nx, ts / 2)
    for e in B.elements:
        e["source"] = block if e["id"] in low else plate
        e["number"] += 100
    B.nodes["number"] = [n + 100 for n in B.nodes["number"]]
    for nd in (n1[0][0], n1[0][nx]):
        B.support(nd, ["x", "y"])                       # holds the plate in its plane
    lc = B.loadcase("pressure on the region")
    w = lambda i, n: (0.5 if i in (0, n) else 1.0) / n
    N = p * 0.3 * 0.6
    for i in range(3):
        for j in range(nx + 1):
            B.load("NodeLoad", lc, node=n1[i][j], coordinate_system="global", values={"fz": -N * w(i, 2) * w(j, nx)})
    B.member_contact({"members": [plate], "region": region}, {"members": [block], "faces": [2]}, friction=0.3, name="plate on block, bearing strip")
    B.task("linear_static", [B.case("pressure", {lc: 1.0})])
    run = Run(B)
    q = run.case().quantities["contact_force"]
    c = np.asarray(q["values"])
    inside = {n1[i][j] for i in range(3) for j in range(nx + 1)}
    name = "Contact of the Structural Model on a region of a Shell and one Face of a Solid"
    return [result(name, "nodes of the plate that take part", float(len(q["rows"])), 15.0, "-", "the nodes of the elements inside the region", tol=0),
            result(name, "nodes outside the region that take part", float(len(set(q["rows"]) - inside)), 0.0, "-", "the region", tol=0),
            result(name, "sum of the normal forces", c[:, 0].sum(), N, "N", "equilibrium", tol=1e-6),
            result(name, "iterations converged", 1.0 if run.case().attrs.get("completion") == "complete" else 0.0, 1.0, "-", "results.md §2 [P26]", tol=0)]


def leaf_springs_members():
    """The same, with the contact defined between the two Shells of the Structural Model."""
    return leaf_springs(members=True)


BENCHMARKS = [hertz_surface, solid_on_solid, shell_on_solid, solid_on_shell, shell_on_shell, leaf_springs, leaf_springs_members, contact_region]
