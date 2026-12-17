"""Bridge bearings: a line rocker, a roller bearing with two flattened rollers and a spherical pivot (punttaats).

Larger example projects: each bearing is a model of Solids with surface contact and friction, loaded vertically
and then horizontally as a load history, and checked against Hertz, Coulomb, equilibrium and the rolling kinematics.
The line rocker and the rollers are slices of unit thickness in plane strain (y held); the pivot is a half model.
"""
from __future__ import annotations

import math

import numpy as np

from osmf_solver.builder import Builder

from .common import Grid, Run, result
from .contact import _graded

E, NU = 2.1e11, 0.3
ES = E / (2 * (1 - NU ** 2))                 # contact modulus of two equal steels
FY = 355.0e6
PLANE = {"y": "fixed", "xx": "fixed", "zz": "fixed"}
JOHNSON = "Hertz, line contact: b = sqrt(4 F' R / (pi E*)), p0 = 2 F' / (pi b), E* = E / (2 (1 - nu^2)) (Johnson, Contact Mechanics, 1985, ch. 4)"


def _lines(fine, h, end, growth=1.25):
    """Grid lines 0..end: steps h up to `fine`, then growing by `growth`."""
    a = np.arange(0.0, fine + 0.5 * h, h)
    return np.concatenate([a, _graded(a[-1], h * growth, end, growth)[1:]])


def _sym(half):
    return np.concatenate([-half[::-1], half[1:]])


def _completed(run):
    return 1.0 if all(c.attrs.get("completion") in (None, "complete") for c in run.cases) else 0.0


def _contact_rows(run, n, rows=None):
    q = run.case(n).quantities["contact_force"]
    vals = np.asarray(q["values"])
    if rows is None:
        return q["rows"], vals
    keep = [k for k, r in enumerate(q["rows"]) if r in rows]
    return [q["rows"][k] for k in keep], vals[keep]


def _hertz_fit(x, f, trib):
    """Peak pressure and half-width of the ellipse p^2 = p0^2 (1 - x^2 / b^2) through the nodal pressures."""
    p = f / trib
    use = p > 0.4 * p.max()
    k = np.polyfit(x[use] ** 2, p[use] ** 2, 1)
    p0 = math.sqrt(k[1])
    return p0, math.sqrt(-k[1] / k[0])


def mcewen_vm_max(nu=NU):
    """Largest von Mises stress under a line contact, as a fraction of p0, and its depth as a fraction of b.

    On the axis the stresses are principal (McEwen 1949): sz = -p0 / sqrt(1 + z^2), sx = -p0 ((1 + 2 z^2) /
    sqrt(1 + z^2) - 2 z), sy = nu (sx + sz) in plane strain, with z the depth over b."""
    z = np.linspace(0.0, 3.0, 300001)
    sz = -1 / np.sqrt(1 + z * z)
    sx = -((1 + 2 * z * z) / np.sqrt(1 + z * z) - 2 * z)
    sy = nu * (sx + sz)
    vm = np.sqrt(0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2))
    i = int(vm.argmax())
    return float(vm[i]), float(z[i])


# ---------------------------------------------------------------------------------------------- line rocker
def _rocker(B, steel, R, w, h, fine, dx, x_end=None):
    """The upper part of a line rocker: a block of width 2 w and height h whose underside is a cylinder of radius R.
    Returns the Grid; parameters (x, y, s): s is the height above the cylinder, scaled to reach h."""
    xs = _sym(_lines(fine, dx, w))
    ss = _lines(4 * dx, dx, h, 1.3)
    zc = lambda x: R - math.sqrt(R * R - x * x)
    return Grid(B, xs, [0.0, 1.0], ss, lambda x, y, s: (x, y * B.t, zc(x) + s * (h - zc(x)) / h)).fill("hex8", steel)


def _plate_grid(B, steel, half, depth, fine, dx):
    xs = _sym(_lines(fine, dx, half))
    zs = -_lines(4 * dx, dx, depth, 1.3)[::-1]
    return Grid(B, xs, [0.0, 1.0], zs, lambda x, y, z: (x, y * B.t, z)).fill("hex8", steel)


def _master(B, grid, k_top, y=None):
    """A node at the middle of the top of the upper part, coupled rigidly to every top node: it carries the loads
    of the superstructure and its rotation."""
    zt = max(p[2] for p in B.nodes["position"])
    m = B.node(0.0, 0.5 * B.t if y is None else y, zt)
    for (i, j, k), nd in grid.N.items():
        if k == k_top:
            B.coupling(m, nd)
    return m


def line_rocker():
    """A line rocker (lijntaats) per metre of its length: R = 600 mm on a flat sole plate, V = 6250 kN/m (2500 kN
    over 400 mm), friction 0.2. History: V; V and H = 0.1 V (sticks); V and H = 0.3 V (slides 1 mm onto the stop);
    V alone again (the slip stays)."""
    R, w, h, gap, mu = 0.6, 0.12, 0.15, 0.001, 0.2
    V = 6.25e6                                   # N/m
    B = Builder("bearing-line-rocker", global_restraints=PLANE)
    B.t = 0.001
    steel = B.solid_property(B.material(E, NU, name="S355", f_y=FY))
    dx = 0.0008
    up = _rocker(B, steel, R, w, h, 0.016, dx)
    sole = _plate_grid(B, steel, 0.2, 0.06, 0.02, 0.001)
    for (i, j, k), nd in sole.N.items():
        if k == 0:
            B.support(nd, ["x", "z"])
    stop = Grid(B, [w + gap, w + gap + 0.03], [0.0, B.t], np.linspace(0.02, 0.10, 9)).fill("hex8", steel)
    for (i, j, k), nd in stop.N.items():
        if i == stop.ni:
            B.support(nd, ["x", "z"])
    m = _master(B, up, up.nk)
    B.support(m, ["yy"])
    slave = [e for (i, j, k), ids in up.cells.items() if k == 0 for e in ids]
    master = [e for (i, j, k), ids in sole.cells.items() if k == sole.nk - 1 for e in ids]
    side = [e for (i, j, k), ids in up.cells.items() if i == up.ni - 1 for e in ids]
    stopf = [e for ids in stop.cells.values() for e in ids]
    c1 = B.contact(slave, master, friction=mu, name="rocker on sole plate", tolerance=0.0006)
    c2 = B.contact(side, stopf, friction=0.0, name="rocker against the stop", tolerance=0.002)
    lv, lh = B.loadcase("V", category="permanent"), B.loadcase("H")
    t = B.t
    B.load("NodeLoad", lv, node=m, coordinate_system="global", values={"fz": -V * t})
    B.load("NodeLoad", lh, node=m, coordinate_system="global", values={"fx": V * t})
    cases = [B.case("V", {lv: 1.0}), B.case("V + 0.1 V horizontal", {lv: 1.0, lh: 0.1}),
             B.case("V + 0.3 V horizontal", {lv: 1.0, lh: 0.3}), B.case("V again", {lv: 1.0})]
    B.task("nonlinear_static", cases, load_steps=2, solver={"sequence": True})
    run = Run(B)
    name = "Line rocker R = 600 mm on a sole plate, 6250 kN/m, friction 0.2 (plane strain slice)"
    Fp = V
    b_ref = math.sqrt(4 * Fp * R / (math.pi * ES))
    p_ref = 2 * Fp / (math.pi * b_ref)
    stop_nodes = {nd for (i, j, k), nd in up.N.items() if i == up.ni}
    out = []
    # step 1: Hertz from the nodes of one row along x (j = 0), tributary length from their spacing
    rows, cf = _contact_rows(run, 0)
    xyz = np.array([run.xyz(r) for r in rows])
    on = np.array([r not in stop_nodes for r in rows]) & (xyz[:, 1] < 0.5 * t)
    x, f = xyz[on, 0], cf[on, 0]
    o = np.argsort(x)
    x, f = x[o], f[o]
    trib = np.gradient(x) if len(x) > 1 else np.ones(1)
    p0, b = _hertz_fit(x, f, trib * t / 2)                # each row of nodes carries half the slice
    out += [result(name, "V: sum of the contact forces / V", cf[:, 0].sum() / (V * t), 1.0, "-", "equilibrium", tol=1e-4),
            result(name, "V: largest contact pressure (ellipse through the nodal pressures)", p0, p_ref, "Pa", JOHNSON, tol=0.03),
            result(name, "V: contact half-width b", b, b_ref, "m", JOHNSON, tol=0.03)]
    # stresses on the axis x = 0: sz at the depth b in both bodies (McEwen), and the largest von Mises stress
    vm, zeta = mcewen_vm_max()
    q = run.case(0).quantities["solid_stress"]
    comps = q["components"].split()
    axis = {}
    for r, eid in enumerate(q["rows"]):
        for li, nd in enumerate(run.am.elements[run.am.element_index[eid]]["nodes"]):
            X = run.xyz(nd)
            if abs(X[0]) < 1e-9:
                axis.setdefault(round(float(X[2]), 7), []).append(np.asarray(q["values"][r])[li])
    zs = np.array(sorted(axis))
    mean = np.array([np.mean(axis[z], axis=0) for z in zs])
    sz = comps.index("sz")
    for sign, body in ((1, "rocker"), (-1, "sole plate")):
        part = zs * sign > 0
        zz, v = np.abs(zs[part]), mean[part, sz]
        o = np.argsort(zz)
        out.append(result(name, f"V: vertical stress on the axis at a depth b in the {body} / p0", float(np.interp(b_ref, zz[o], v[o])) / -p_ref, 1 / math.sqrt(2), "-",
                          "McEwen (1949): sz = -p0 / sqrt(1 + z^2 / b^2)", tol=0.02))
    out.append(result(name, "V: largest von Mises stress on the axis / p0 (comparison)", float(mean[:, comps.index("von_mises")].max()) / p_ref, vm, "-",
                      f"McEwen (1949), half-space in plane strain, nu = 0.3: {vm:.3f} p0 at a depth of {zeta:.2f} b",
                      note="The rocker and the sole plate are not a half-space: the horizontal stress sx on the axis is about 0.05 p0 less compressive than in the half-space, which raises the von Mises stress. This line is a comparison, not a validation.", tol=0.10))
    # step 2: sticks; step 3: slides onto the stop
    for n, H, tag in ((1, 0.1 * V, "H = 0.1 V, sticks"), (2, 0.3 * V, "H = 0.3 V, slides onto the stop")):
        rows, cf = _contact_rows(run, n)
        st = np.array([r in stop_nodes for r in rows])
        fn, ft = cf[~st, 0].sum(), cf[~st, 1:3]
        fric = float(np.hypot(ft[:, 0].sum(), ft[:, 1].sum()))
        fstop = cf[st, 0].sum()
        out.append(result(name, f"{tag}: sum of the normal forces / V", fn / (V * t), 1.0, "-", "equilibrium", tol=1e-3))
        if n == 1:
            out += [result(name, f"{tag}: friction / H", fric / (H * t), 1.0, "-", "equilibrium: H / V = 0.1 < mu, no slip", tol=1e-3),
                    result(name, f"{tag}: force on the stop", fstop, 0.0, "N", "the gap stays open", tol=1e-6)]
        else:
            out += [result(name, f"{tag}: friction / (mu V)", fric / (mu * fn), 1.0, "-", "Coulomb: the rocker slides", tol=1e-3),
                    result(name, f"{tag}: force on the stop / (H - mu V)", fstop / ((H - mu * V) * t), 1.0, "-", "equilibrium", tol=0.01)]
    u2, u3 = run.u(m, 2)[0], run.u(m, 3)[0]
    out += [result(name, "slid onto the stop: horizontal displacement of the top / gap", u2 / gap, 1.0, "-", "the gap of 1 mm closes (plus the elastic part)", tol=0.1),
            result(name, "V again: horizontal displacement left / displacement at H = 0.3 V", u3 / u2, 1.0, "-", "the slip is remembered; only the elastic part returns", tol=0.1),
            result(name, "all steps converged", _completed(run), 1.0, "-", "results.md §2 [P26]", tol=0)]
    return out


def line_rocker_rolling():
    """The same rocker without horizontal force: the superstructure turns its end by 0.01 rad and the rocker rolls.
    Rolling without slip moves the contact by R theta and the top by h theta; the restoring moment is V (R - h) theta.
    Large displacements, so that V acts at the displaced top, and finite sliding, so that the contact moves."""
    R, w, h, mu, theta = 0.6, 0.12, 0.15, 0.2, 0.01
    V = 6.25e6
    B = Builder("bearing-line-rocker-rolling", global_restraints=PLANE)
    B.t = 0.001
    steel = B.solid_property(B.material(E, NU, name="S355", f_y=FY))
    up = _rocker(B, steel, R, w, h, 0.016, 0.0008)
    sole = _plate_grid(B, steel, 0.2, 0.06, 0.02, 0.001)
    for (i, j, k), nd in sole.N.items():
        if k == 0:
            B.support(nd, ["x", "z"])
    m = _master(B, up, up.nk)
    B.support(m, ["yy"])
    slave = [e for (i, j, k), ids in up.cells.items() if k == 0 for e in ids]
    master = [e for (i, j, k), ids in sole.cells.items() if k == sole.nk - 1 for e in ids]
    B.contact(slave, master, friction=mu, name="rocker on sole plate", tolerance=0.0006, sliding="finite")
    lv, lr = B.loadcase("V", category="permanent"), B.loadcase("end rotation of the superstructure")
    B.load("NodeLoad", lv, node=m, coordinate_system="global", values={"fz": -V * B.t})
    B.load("SupportDisplacementLoad", lr, node=m, values={"ry": theta})
    cases = [B.case("V", {lv: 1.0}), B.case("V and the rotation", {lv: 1.0, lr: 1.0})]
    B.task("nonlinear_static", cases, geometric=True, load_steps=4, solver={"sequence": True, "geometric_theory": "large_displacement"})
    run = Run(B)
    name = "Line rocker R = 600 mm, h = 150 mm, rolling: end rotation 0.01 rad under 6250 kN/m (plane strain slice)"
    src = "rolling without slip: the contact moves R theta, the top h theta; moment V (R - h) theta"
    rows, cf = _contact_rows(run, 1)
    xd = np.array([run.xyz(r)[0] + run.u(r, 1)[0] for r in rows])
    fn = cf[:, 0]
    rc = run.case(1).quantities["node_reaction"]
    M = rc["values"][rc["rows"].index(m)][4]
    return [result(name, "sum of the contact forces / V", fn.sum() / (V * B.t), 1.0, "-", "equilibrium", tol=1e-3),
            result(name, "place of the contact resultant", (fn * xd).sum() / fn.sum(), R * theta, "m", src, tol=0.03),
            result(name, "horizontal displacement of the top", run.u(m, 1)[0], h * theta, "m", src, tol=0.03),
            result(name, "restoring moment at the top", abs(M), V * B.t * (R - h) * theta, "N.m", src, tol=0.05),
            result(name, "friction / V", float(np.hypot(cf[:, 1].sum(), cf[:, 2].sum())) / (V * B.t), 0.0, "-", "no horizontal force: the rocker rolls", tol=2e-3),
            result(name, "all steps converged", _completed(run), 1.0, "-", "results.md §2 [P26]", tol=0)]


# -------------------------------------------------------------------------------- roller bearing, two rollers
def _roller(B, steel, xc, r, wf, fine, dx):
    """A flattened roller: a cylinder of radius r cut by two vertical flats at xc +- wf. Parameters (x, y, s):
    s = 0 is the underside, s = 1 the top; the lines are fine near both."""
    xs = xc + _sym(_lines(fine, dx, wf))
    sl = _lines(3 * dx / (2 * r), dx / (2 * r), 0.5, 1.3)
    ss = np.concatenate([sl, 1.0 - sl[::-1][1:]])
    zb = lambda x: r - math.sqrt(r * r - (x - xc) ** 2)
    zt = lambda x: r + math.sqrt(r * r - (x - xc) ** 2)
    return Grid(B, xs, [0.0, 1.0], ss, lambda x, y, s: (x, y * B.t, zb(x) + s * (zt(x) - zb(x)))).fill("hex8", steel)


def _roller_bearing(name, u, fine, dx, steps):
    """Two flattened rollers r = 150 mm (flats 120 mm apart) between two plates, per metre of their length."""
    r, wf, s, mu = 0.15, 0.06, 0.14, 0.2
    V = 6.25e6
    B = Builder(name, global_restraints=PLANE)
    B.t = 0.001
    steel = B.solid_property(B.material(E, NU, name="hardened steel"))
    plate_lines = lambda: _sym(_lines(fine, dx, 0.07))
    xs = np.unique(np.round(np.concatenate([-s / 2 + plate_lines(), s / 2 + plate_lines(), [-0.25, 0.25]]), 9))
    xs = xs[(xs >= -0.25) & (xs <= 0.25)]
    zl = -_lines(3 * dx, dx, 0.05, 1.3)[::-1]
    low = Grid(B, xs, [0.0, 1.0], zl, lambda x, y, z: (x, y * B.t, z)).fill("hex8", steel)
    top = Grid(B, xs, [0.0, 1.0], 2 * r - zl[::-1], lambda x, y, z: (x, y * B.t, z)).fill("hex8", steel)
    rollers = [_roller(B, steel, xc, r, wf, fine, dx) for xc in (-s / 2, s / 2)]
    for (i, j, k), nd in low.N.items():
        if k == 0:
            B.support(nd, ["x", "z"])
    lv, lu = B.loadcase("V", category="permanent"), B.loadcase("movement of the superstructure")
    m = _master(B, top, top.nk)
    B.load("NodeLoad", lv, node=m, coordinate_system="global", values={"fz": -V * B.t})
    if u:
        B.support(m, ["x"])
        B.load("SupportDisplacementLoad", lu, node=m, values={"ux": u})
    plate_faces = lambda g, k: [e for (i, j, kk), ids in g.cells.items() if kk == k for e in ids]
    for n, g in enumerate(rollers):
        under = [e for (i, j, k), ids in g.cells.items() if k == 0 for e in ids]
        over = [e for (i, j, k), ids in g.cells.items() if k == g.nk - 1 for e in ids]
        B.contact(under, plate_faces(low, low.nk - 1), friction=mu, name=f"roller {n + 1} on the lower plate", tolerance=dx, sliding="finite" if u else "small")
        B.contact(over, plate_faces(top, 0), friction=mu, name=f"roller {n + 1} under the upper plate", tolerance=dx, sliding="finite" if u else "small")
    cases = [B.case("V", {lv: 1.0})] + ([B.case("V and the movement", {lv: 1.0, lu: 1.0})] if u else [])
    if u:
        # the rollers turn 0.033 rad: large displacements, so that a turned roller is not strained by the linear kinematics
        B.task("nonlinear_static", cases, geometric=True, load_steps=steps, solver={"sequence": True, "geometric_theory": "large_displacement"})
    else:
        B.task("nonlinear_static", cases, load_steps=steps, solver={"sequence": True})
    return B, rollers, m, V, r, s


def roller_bearing():
    """Two flattened rollers under V: each takes V/2 and both line contacts follow Hertz for a cylinder on a plane."""
    B, rollers, m, V, r, s = _roller_bearing("bearing-two-rollers", 0.0, 0.007, 0.0003, 1)
    run = Run(B)
    name = "Roller bearing: two flattened rollers r = 150 mm under 6250 kN/m (plane strain slice)"
    t = B.t
    Fp = V / 2
    b_ref = math.sqrt(4 * Fp * r / (math.pi * ES))
    p_ref = 2 * Fp / (math.pi * b_ref)
    rows, cf = _contact_rows(run, 0)
    xyz = np.array([run.xyz(q) for q in rows])
    out = []
    for n, xc in enumerate((-s / 2, s / 2)):
        for zc, where in ((0.0, "underside"), (2 * r, "top")):
            sel = (np.abs(xyz[:, 0] - xc) < 0.02) & (np.abs(xyz[:, 2] - zc) < 0.005) & (xyz[:, 1] < 0.5 * t)
            x, f = xyz[sel, 0] - xc, cf[sel, 0]
            o = np.argsort(x)
            x, f = x[o], f[o]
            p0, b = _hertz_fit(x, f, np.gradient(x) * t / 2)
            tag = f"roller {n + 1}, {where}"
            out += [result(name, f"{tag}: contact force / (V / 2)", 2 * f.sum() / (Fp * t), 1.0, "-", "equilibrium and symmetry", tol=1e-3),
                    result(name, f"{tag}: largest contact pressure", p0, p_ref, "Pa", JOHNSON, tol=0.03),
                    result(name, f"{tag}: contact half-width b", b, b_ref, "m", JOHNSON, tol=0.03)]
    out.append(result(name, "all steps converged", _completed(run), 1.0, "-", "results.md §2 [P26]", tol=0))
    return out


def roller_bearing_rolling():
    """The superstructure moves 10 mm: the rollers roll. Their centres move 5 mm, their tops 10 mm, their
    undersides nothing, and the bearing needs no horizontal force."""
    u = 0.010
    B, rollers, m, V, r, s = _roller_bearing("bearing-two-rollers-rolling", u, 0.012, 0.0008, 10)
    run = Run(B)
    name = "Roller bearing: two flattened rollers r = 150 mm rolling 10 mm under 6250 kN/m (plane strain slice)"
    src = "rolling without slip: the centre moves u / 2, the point on top u, the point below nothing"
    out = []
    for n, g in enumerate(rollers):
        xc = (-s / 2, s / 2)[n]
        ic = int(np.argmin([abs(g._coord(g.a, i) - xc) for i in range(g.ni + 1)]))
        kc = int(np.argmin([abs(g._coord(g.c, k) - 0.5) for k in range(g.nk + 1)]))
        out += [result(name, f"roller {n + 1}: horizontal displacement of the centre", run.u(g.node(ic, 0, kc), 1)[0], u / 2, "m", src, tol=0.02),
                result(name, f"roller {n + 1}: rotation (top minus underside over 2 r)", (run.u(g.node(ic, 0, g.nk), 1)[0] - run.u(g.node(ic, 0, 0), 1)[0]) / (2 * r), u / (2 * r), "rad", src, tol=0.02)]
    rc = run.case(1).quantities["node_reaction"]
    H = rc["values"][rc["rows"].index(m)][0]
    rows, cf = _contact_rows(run, 1)
    out += [result(name, "horizontal force to move the superstructure / V", abs(H) / (V * B.t), 0.0, "-", "rolling needs no force (elastic rolling resistance is negligible)", tol=2e-3),
            result(name, "sum of the contact forces / 2 V (two contacts per roller)", cf[:, 0].sum() / (2 * V * B.t), 1.0, "-", "equilibrium", tol=1e-3),
            result(name, "all steps converged", _completed(run), 1.0, "-", "results.md §2 [P26]", tol=0)]
    return out


# ------------------------------------------------------------------------------------------- spherical pivot
def spherical_pivot():
    """A spherical pivot (punttaats), half model: a convex part R1 = 200 mm in a cup R2 = 220 mm, V = 1000 kN and
    then H = 100 kN with friction 0.2. Hertz for nearly conforming spheres: R = R1 R2 / (R2 - R1) = 2.2 m."""
    R1, R2, h, D, mu = 0.20, 0.22, 0.12, 0.08, 0.2
    V, H = 1.0e6, 1.0e5
    B = Builder("bearing-spherical-pivot")
    steel = B.solid_property(B.material(E, NU, name="hardened steel"))
    dx = 0.002
    xu, yu = _sym(_lines(0.032, dx, 0.10)), _lines(0.032, dx, 0.10)
    xl, yl = _sym(_lines(0.032, dx * 1.25, 0.12)), _lines(0.032, dx * 1.25, 0.12)
    su = _lines(3 * dx, dx, h, 1.3)
    sl = _lines(3 * dx, dx, D, 1.3)
    zc = lambda x, y: R1 - math.sqrt(R1 * R1 - x * x - y * y)
    zk = lambda x, y: R2 - math.sqrt(R2 * R2 - x * x - y * y)
    up = Grid(B, xu, yu, su, lambda x, y, s: (x, y, zc(x, y) + s * (h - zc(x, y)) / h)).fill("hex8", steel)
    cup = Grid(B, xl, yl, sl, lambda x, y, s: (x, y, zk(x, y) - s * (zk(x, y) + D) / D)).fill("hex8", steel)
    for g in (up, cup):
        for (i, j, k), nd in g.N.items():
            if j == 0:
                B.support(nd, ["y"])                       # plane of symmetry
    for (i, j, k), nd in cup.N.items():
        if k == cup.nk:
            B.support(nd, ["x", "y", "z"])
    m = _master(B, up, up.nk, y=0.0)
    B.support(m, ["y", "xx", "yy", "zz"])
    slave = [e for (i, j, k), ids in up.cells.items() if k == 0 for e in ids]
    master = [e for (i, j, k), ids in cup.cells.items() if k == 0 for e in ids]
    B.contact(slave, master, friction=mu, name="pivot in its cup", tolerance=0.001)
    lv, lh = B.loadcase("V", category="permanent"), B.loadcase("H")
    B.load("NodeLoad", lv, node=m, coordinate_system="global", values={"fz": -V / 2})
    B.load("NodeLoad", lh, node=m, coordinate_system="global", values={"fx": H / 2})
    B.task("nonlinear_static", [B.case("V", {lv: 1.0}), B.case("V and H", {lv: 1.0, lh: 1.0})], load_steps=1, solver={"sequence": True})
    run = Run(B)
    name = "Spherical pivot: R1 = 200 mm in a cup R2 = 220 mm, V = 1000 kN, then H = 100 kN, friction 0.2 (half model)"
    Rr = R1 * R2 / (R2 - R1)
    a_ref = (3 * V * Rr / (4 * ES)) ** (1 / 3)
    p_ref = 3 * V / (2 * math.pi * a_ref ** 2)
    src = "Hertz, point contact of nearly conforming spheres: a = (3 F R / 4 E*)^(1/3), p0 = 3 F / (2 pi a^2), R = R1 R2 / (R2 - R1)"
    rows, cf = _contact_rows(run, 0)
    xyz = np.array([run.xyz(q) for q in rows])
    rr = np.hypot(xyz[:, 0], xyz[:, 1])
    p = cf[:, 3]
    use = p > 0.4 * p.max()
    k = np.polyfit(rr[use] ** 2, p[use] ** 2, 1)
    p0, a = math.sqrt(k[1]), math.sqrt(-k[1] / k[0])
    spherical_pivot.data0 = (xyz, cf)
    rc = run.case(0).quantities["node_reaction"]
    base = {nd for (i, j, kk), nd in cup.N.items() if kk == cup.nk}
    Rz = sum(rc["values"][q][2] for q, nd in enumerate(rc["rows"]) if nd in base)
    out = [result(name, "V: vertical reaction under the cup / (V / 2)", Rz / (V / 2), 1.0, "-", "equilibrium: the load goes through the contact", tol=1e-4),
           result(name, "V: largest contact pressure (paraboloid through p^2)", p0, p_ref, "Pa", src, tol=0.05),
           result(name, "V: radius of the contact circle a", a, a_ref, "m", src, tol=0.05)]
    rows, cf = _contact_rows(run, 1)
    spherical_pivot.data = (np.array([run.xyz(q) for q in rows]), cf, a_ref, p_ref)
    rc = run.case(1).quantities["node_reaction"]
    Rx = sum(rc["values"][q][0] for q, nd in enumerate(rc["rows"]) if nd in base)
    ratio = np.hypot(cf[:, 1], cf[:, 2])[cf[:, 0] > 0] / (mu * cf[cf[:, 0] > 0, 0])
    out += [result(name, "V and H: horizontal reaction under the cup / (H / 2)", -Rx / (H / 2), 1.0, "-", "equilibrium: H goes through the contact", tol=1e-4),
            result(name, "V and H: share of the contact nodes that slide", float((ratio > 0.999).mean()), 0.0, "-", "H / V = 0.1 < mu and the cup takes part of H by the slope of its surface: no slip", tol=0.05),
            result(name, "all steps converged", _completed(run), 1.0, "-", "results.md §2 [P26]", tol=0)]
    return out


BENCHMARKS = [line_rocker, line_rocker_rolling, roller_bearing, roller_bearing_rolling, spherical_pivot]
