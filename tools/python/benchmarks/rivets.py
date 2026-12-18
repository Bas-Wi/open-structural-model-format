"""Riveted double covered joints: the models of Rodenburg, Hengeveld and Maljaars (IABSE Ghent 2025).

The paper determines the hoop stress at the rivet hole with (a) a spring system for the load share per rivet row,
(b) stress concentration factors for a hole and for a pin-loaded hole, and (c) solid models with friction contact
and pretensioned rivets.  (a) and (b) are modelled here, and the plate model with rivets as springs that the paper
recommends.  (c) needs surface contact with friction, which osmf-solve does not have.

The closed-form stiffnesses are those of Maljaars, Hengeveld and Rodenburg, Int. J. Fatigue 187 (2024) 108466.
"""
from __future__ import annotations

import math

import numpy as np

from osmf_solver.builder import Builder

from .common import Run, result

E, NU = 210.0e9, 0.3
PAPER = "Rodenburg, Hengeveld, Maljaars, IABSE Congress Ghent 2025"
REF7 = "Maljaars, Hengeveld, Rodenburg, Int. J. Fatigue 187 (2024) 108466"

# r, w, p, t_p, t_s, rows, rivets per row [mm]; load fraction f1 (FE, analytical) and K_t,pin (FE, analytical) of the paper
DETAILS = {
    "detail 1 web": dict(r=11.5, w=44.0, p=90.0, tp=5.0, ts=12.0, rows=2, f1=(0.59, 0.51), kt=(4.13, 3.90), end=130.0,
                         x=(0.040, 0.130), clamp=94.0e6, hoop={0.0: (1058.0e6, 924.0e6), 0.4: (675.0e6, 565.0e6)}),
    "detail 2 web": dict(r=13.0, w=60.25, p=80.0, tp=6.0, ts=10.0, rows=2, f1=(0.55, 0.49), kt=(4.61, 4.65), end=125.0,
                         x=(0.045, 0.125), clamp=91.0e6, hoop={0.0: (1072.0e6, 990.0e6), 0.4: (643.0e6, 605.0e6)}),
}


def stiffness(r, w, p, tp, ts, **_):
    """Spring stiffness of ply, strap and rivet per rivet column [N/m], eqs. (7)-(9) of the 2024 paper (input in mm)."""
    r, w, p, tp, ts = (v * 1e-3 for v in (r, w, p, tp, ts))
    G = E / (2 * (1 + NU))
    a = 6 * (NU + 1) ** 2 / (4 * NU ** 2 + 12 * NU + 7)
    plate = lambda t: 1.0 / ((p - 2 * r) / (2 * w * t * E) + 2 * r / (2 * (w - r) * t * E))
    kr = 1.0 / ((9 * ts ** 3 + 48 * ts ** 2 * tp + 64 * ts * tp ** 2 + 16 * tp ** 3) / (96 * E * math.pi * r ** 4)
                + (4 * tp + 3 * ts) / (8 * a * G * math.pi * r ** 2) + 1 / (tp * E) + 1 / (ts * E) + 1 / (2 * tp * E))
    return plate(tp), plate(ts), kr


def chain_reference(n, kp, ks, kr):
    """Load fraction per row of the spring system, solved directly."""
    N = 2 * n
    K = np.zeros((N, N))

    def sp(i, j, k):
        K[i, i] += k
        K[j, j] += k
        K[i, j] -= k
        K[j, i] -= k
    for i in range(n - 1):
        sp(i, i + 1, kp)
        sp(n + i, n + i + 1, ks)
    for i in range(n):
        sp(i, n + i, kr)
    F = np.zeros(N)
    F[0] = 1.0
    u = np.zeros(N)
    u[:-1] = np.linalg.solve(K[:-1, :-1], F[:-1])
    return np.array([kr * (u[i] - u[n + i]) for i in range(n)])


def _chain(name, n, kp, ks, kr, F=1.0e5):
    B = Builder(name, global_restraints={k: "fixed" for k in ("y", "z", "xx", "yy", "zz")})
    ax = dict(x_axis=[1, 0, 0], y_axis=[0, 1, 0])
    lin = lambda k: B.spring_property(x={"behaviour": "linear", "k": k})
    ply = [B.node(-0.1 * i, 0.0, 0.0) for i in range(n)]
    strap = [B.node(-0.1 * i, 0.0, 0.02) for i in range(n)]
    B.support(strap[-1], ["x"])
    for i in range(n - 1):
        B.element("spring2", [ply[i + 1], ply[i]], lin(kp), **ax)
        B.element("spring2", [strap[i + 1], strap[i]], lin(ks), **ax)
    rivets = [B.element("spring2", [strap[i], ply[i]], lin(kr), **ax) for i in range(n)]
    lc = B.loadcase("F")
    B.load("NodeLoad", lc, node=ply[0], coordinate_system="global", values={"fx": F})
    B.task("linear_static", [B.case("F", {lc: 1.0})])
    r = Run(B)
    q = r.case().quantities["spring_force"]
    return np.array([abs(q["values"][q["rows"].index(s)][0]) for s in rivets]) / F


def rivet_rows():
    """Step 1 of the analytical model: the load share of the first rivet row from a system of springs."""
    out = []
    for key, d in DETAILS.items():
        kp, ks, kr = stiffness(**d)
        n = d["rows"]
        f = _chain("rivet-rows-" + key.replace(" ", "-"), n, kp, ks, kr)
        ref = chain_reference(n, kp, ks, kr)
        name = f"Rivet rows as springs: {key}"
        out.append(result(name, "load fraction of the first row", f[0], ref[0], "-", "spring system solved directly; stiffnesses of " + REF7, tol=1e-6))
        out.append(result(name, "sum of the load fractions", f.sum(), 1.0, "-", "equilibrium", tol=1e-9))
        out.append(result(name, "first row against the solid model of the paper", f[0], d["f1"][0], "-", PAPER + ", table 4 (FE, with friction and clamping)", tol=0.10))
        out.append(result(name, "first row against the analytical value of the paper", f[0], d["f1"][1], "-", PAPER + ", table 4 (spring model over the semi width)", tol=0.10))
    kp, ks, kr = stiffness(r=13.0, w=62.5, p=90.0, tp=20.0, ts=20.0)
    f = _chain("rivet-rows-six", 6, kp, ks, kr)
    ref = chain_reference(6, kp, ks, kr)
    name = "Rivet rows as springs: six rows, ply 20 mm, straps 20 mm"
    out.append(result(name, "load fraction of the first row", f[0], ref[0], "-", "spring system solved directly", tol=1e-6))
    out.append(result(name, "load fraction of the third row", f[2], ref[2], "-", "spring system solved directly", tol=1e-6))
    out.append(result(name, "load fraction of the last row", f[5], ref[5], "-", "spring system solved directly", tol=1e-6))
    return out


# ---------------------------------------------------------------- plate with a hole, open or loaded by a pin

class _Mesh:
    """quad8 membrane mesh from lattices; nodes are merged by position."""

    def __init__(self, B, prop):
        self.B, self.prop, self.N = B, prop, {}
        self.elements = []

    def node(self, x, y):
        key = (round(x * 1e7), round(y * 1e7))
        if key not in self.N:
            self.N[key] = self.B.node(x, y, 0.0)
        return self.N[key]

    def patch(self, ni, nj, P):
        """ni x nj elements; P(a, b) gives the point at lattice position a = 0..2ni, b = 0..2nj."""
        for i in range(ni):
            for j in range(nj):
                a, b = 2 * i, 2 * j
                pos = [(a, b), (a + 2, b), (a + 2, b + 2), (a, b + 2), (a + 1, b), (a + 2, b + 1), (a + 1, b + 2), (a, b + 1)]
                self.elements.append(self.B.element("quad8", [self.node(*P(*q)) for q in pos], self.prop))


def _lattice(v):
    """Lattice with the midpoints added between the values."""
    v = np.asarray(v, float)
    out = np.empty(2 * len(v) - 1)
    out[0::2] = v
    out[1::2] = 0.5 * (v[:-1] + v[1:])
    return out


def _graded(n, ratio):
    """n intervals on 0..1 whose last is `ratio` times the first."""
    q = ratio ** (1.0 / max(n - 1, 1))
    s = np.concatenate([[0.0], np.cumsum(q ** np.arange(n))])
    return s / s[-1]


def _strip(name, r, w, right, left, t, pin=False, edge="free", m=8, nr=10, sigma=100.0e6):
    """Half a strip (y >= 0) of width 2w with a hole of radius r at the origin, pulled at x = right.

    With `pin` the hole is filled by an elastic pin that is held at its core; hole and pin touch through
    compression-only springs along the radius, without friction.  Returns the Run and the largest principal
    stress at the edge of the hole with its angle.
    """
    B = Builder(name, global_restraints={k: "fixed" for k in ("z", "xx", "yy", "zz")})
    mat = B.material(E, NU, name="Steel")
    M = _Mesh(B, B.shell_property(mat, t))
    nth = 4 * m
    th = np.pi * np.arange(2 * nth + 1) / (2 * nth)
    side = np.arange(2 * m + 1) / (2 * m)

    def outer(b):
        if b <= 2 * m:
            return w, w * side[b]
        if b <= 6 * m:
            return w - 2 * w * (b - 2 * m) / (4 * m), w
        return -w, w * (1 - side[b - 6 * m])
    s = _lattice(_graded(nr, 6.0))

    def ring(a, b):
        xo, yo = outer(b)
        xi, yi = r * math.cos(th[b]), r * math.sin(th[b])
        if a == 0:
            return xi, yi
        # radial lines are straight; the midside nodes on the circle side follow the circle
        if b % 2:
            (x0, y0), (x1, y1) = outer(b - 1), outer(b + 1)
            c0 = (r * math.cos(th[b - 1]), r * math.sin(th[b - 1]))
            c1 = (r * math.cos(th[b + 1]), r * math.sin(th[b + 1]))
            pa = (c0[0] + s[a] * (x0 - c0[0]), c0[1] + s[a] * (y0 - c0[1]))
            pb = (c1[0] + s[a] * (x1 - c1[0]), c1[1] + s[a] * (y1 - c1[1]))
            mid = (0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1]))
            circ = (xi + s[a] * (xo - xi), yi + s[a] * (yo - yi))
            f = 1.0 - s[a]                                   # blend from the circle to the straight outer side
            return f * circ[0] + (1 - f) * mid[0], f * circ[1] + (1 - f) * mid[1]
        return xi + s[a] * (xo - xi), yi + s[a] * (yo - yi)
    M.patch(nr, nth, ring)
    ys = w * side
    h = w / m
    if right > w + 1e-9:
        xr = _lattice(w + (right - w) * _graded(max(2, int(round((right - w) / (2.0 * h)))), 3.0))
        M.patch((len(xr) - 1) // 2, m, lambda a, b: (xr[a], ys[b]))
    if left > w + 1e-9:
        xl = _lattice(-left + (left - w) * (1 - _graded(max(2, int(round((left - w) / (1.5 * h)))), 2.0)[::-1]))
        M.patch((len(xl) - 1) // 2, m, lambda a, b: (xl[a], ys[b]))
    for (kx, ky), n in M.N.items():
        if ky == 0:
            B.support(n, ["y"])
        elif edge == "symmetry" and ky == round(w * 1e7):
            B.support(n, ["y"])
    hole = [M.node(r * math.cos(a), r * math.sin(a)) for a in th]
    springs = []
    if pin:
        P = _Mesh(B, B.shell_property(mat, t))
        rad = _lattice(r * (0.3 + 0.7 * _graded(4, 0.4)))
        P.patch(4, nth, lambda a, b: (rad[a] * math.cos(th[b]), rad[a] * math.sin(th[b])))
        for (kx, ky), n in P.N.items():
            core = abs(math.hypot(kx, ky) * 1e-7 - 0.3 * r) < 1e-6
            if core:
                B.support(n, ["x", "y"])
            elif ky == 0:
                B.support(n, ["y"])
        k = 200.0 * E * t
        for b, a in enumerate(th):
            c, sn = math.cos(a), math.sin(a)
            wgt = (1.0 if b in (0, 2 * nth) else 2.0) if b % 2 == 0 else 4.0
            springs.append(B.element("spring2", [P.node(r * c, r * sn), hole[b]], x_axis=[c, sn, 0.0], y_axis=[-sn, c, 0.0],
                                     dofs={"x": {"behaviour": "compression_only", "k": k * wgt / 6.0}}))
    else:
        B.support(M.node(0.0, r), ["x"])                     # the pull is balanced by the same pull at the other end
    lc = B.loadcase("pull")
    n_el = m
    ends = [(right, 1.0)] + ([] if pin else [(-left, -1.0)])
    for x, sign in ends:
        for b in range(2 * m + 1):
            wgt = (1.0 if b in (0, 2 * m) else 2.0) if b % 2 == 0 else 4.0
            B.load("NodeLoad", lc, node=M.node(x, ys[b]), coordinate_system="global", values={"fx": sign * sigma * t * (w / n_el) * wgt / 6.0})
    B.task("linear_static", [B.case("pull", {lc: 1.0})])
    run = Run(B)
    q = run.case().quantities["shell_force"]
    names = q["components"].split()
    ix, iy, ixy = names.index("nx"), names.index("ny"), names.index("nxy")
    val = {}
    for row, eid in enumerate(q["rows"]):
        nodes = run.am.elements[run.am.element_index[eid]]["nodes"]
        for local, n in enumerate(nodes):
            v = q["values"][row][local]
            c, d = 0.5 * (v[ix] + v[iy]), math.hypot(0.5 * (v[ix] - v[iy]), v[ixy])
            val.setdefault(n, []).append((c + d) / t)
    s1 = np.array([np.mean(val[n]) for n in hole])
    b = int(np.argmax(s1))
    return run, s1[b], math.degrees(th[b]), springs, th


def hole_in_strip():
    """Stress concentration at an open hole in a strip under tension."""
    d = DETAILS["detail 1 web"]
    r, w, t = d["r"] * 1e-3, d["w"] * 1e-3, d["tp"] * 1e-3
    sigma = 100.0e6
    out = []
    name = "Strip with an open hole in tension (2r = 23 mm, 2w = 88 mm)"
    for m, nr in ((6, 8), (10, 14)):
        run, s1, ang, _, _ = _strip(f"rivet-hole-{m}", r, w, 4 * w, 4 * w, t, m=m, nr=nr, sigma=sigma)
        net = sigma * w / (w - r)
        out.append(result(name, f"K_t on the net section, {4 * m} elements around the half hole", s1 / net, 2 + (1 - r / w) ** 3, "-",
                          "Heywood: K_t = 2 + (1 - r/w)^3, eq. (19) of " + REF7, tol=0.03))
    out.append(result(name, "angle of the largest stress from the load direction", ang, 90.0, "deg", "symmetry", tol=0.02))
    return out


def pin_loaded_hole():
    """Stress concentration at a hole loaded by a pin: one row of rivets without friction or clamping."""
    out = []
    sigma = 100.0e6
    for key, d in DETAILS.items():
        r, w, t = d["r"] * 1e-3, d["w"] * 1e-3, d["tp"] * 1e-3
        name = f"Pin-loaded hole, one rivet row: {key}"
        run, s1, ang, springs, th = _strip("rivet-pin-" + key.replace(" ", "-"), r, w, 5 * w, d["end"] * 1e-3, t, pin=True, edge="symmetry", m=12, nr=16, sigma=sigma)
        net = sigma * w / (w - r)
        q = run.case().quantities["spring_force"]
        f = np.array([-q["values"][q["rows"].index(sid)][0] for sid in springs])
        fx = -(f * np.cos(th)).sum()
        out.append(result(name, "force on the pin / applied force", fx, sigma * w * t, "N", "equilibrium", tol=1e-6))
        out.append(result(name, "K_t,pin on the net section against the solid model of the paper", s1 / net, d["kt"][0], "-",
                          PAPER + ", table 5 (solids, straps included, five or seven rivets)", tol=0.12))
        out.append(result(name, "K_t,pin against the formula of the paper", s1 / net, d["kt"][1], "-", PAPER + ", table 5; eq. (20) of " + REF7, tol=0.12))
        out.append(result(name, "iterations converged", 1.0 if run.case().attrs.get("completion") == "complete" else 0.0, 1.0, "-", "results.md §2 [P26]", tol=0))
        contact = th[f > 1e-9 * abs(f).max()]
        out.append(result(name, "contact arc starts behind the pin (angle from the load direction)", math.degrees(contact.min()), 90.0, "deg",
                          "a pin without clearance bears on about half the hole", tol=0.15))
    return out


def riveted_web():
    """The web splice of detail 1 as plates with the rivets as springs: the model the paper recommends for the load share."""
    d = DETAILS["detail 1 web"]
    kp, ks, kr = stiffness(**d)
    tp, ts, sigma = 0.005, 0.024, 200.0e6                    # the two straps of 12 mm act as one plate
    B = Builder("rivet-web-detail-1", global_restraints={k: "fixed" for k in ("z", "xx", "yy", "zz")})
    mat = B.material(E, NU, name="Steel")
    ply, strap = _Mesh(B, B.shell_property(mat, tp)), _Mesh(B, B.shell_property(mat, ts))
    xs = np.array([0, 20, 40, 62.5, 85, 107.5, 130, 150, 170, 200, 240, 300, 400, 550, 700, 880]) * 1e-3
    ys = np.array([0, 8, 26] + [44 + 22 * k for k in range(17)] + [414, 432, 440]) * 1e-3
    X, Y = _lattice(xs), _lattice(ys)
    ply.patch(len(xs) - 1, len(ys) - 1, lambda a, b: (X[a], Y[b]))
    Ys = Y[2:-2]
    strap.patch(8, len(ys) - 3, lambda a, b: (X[a], Ys[b]))
    for (kx, ky), n in strap.N.items():
        if kx == 0:
            B.support(n, ["x", "y"] if ky == round(0.220 * 1e7) else ["x"])
    rows = {0.130: [], 0.040: []}
    yr = [0.044 + 0.088 * k for k in range(5)]
    for x in rows:
        for y in yr:
            rows[x].append(B.element("spring2", [strap.node(x, y), ply.node(x, y)], x_axis=[1, 0, 0], y_axis=[0, 1, 0],
                                     dofs={"x": {"behaviour": "linear", "k": 2 * kr}, "y": {"behaviour": "linear", "k": 2 * kr}}))
    lc = B.loadcase("pull")
    for j in range(len(ys) - 1):
        f = sigma * tp * (ys[j + 1] - ys[j])
        for b, wgt in ((2 * j, 1.0), (2 * j + 1, 4.0), (2 * j + 2, 1.0)):
            B.load("NodeLoad", lc, node=ply.node(xs[-1], Y[b]), coordinate_system="global", values={"fx": f * wgt / 6.0})
    B.task("linear_static", [B.case("pull", {lc: 1.0})])
    run = Run(B)
    q = run.case().quantities["spring_force"]
    F = sigma * tp * 0.440
    f = {x: np.array([abs(q["values"][q["rows"].index(sid)][0]) for sid in ids]) for x, ids in rows.items()}
    first = f[0.130]
    name = "Riveted web splice as plates with rivets as springs (detail 1, web)"
    return [result(name, "force in all rivets / applied force", (first.sum() + f[0.040].sum()) / F, 1.0, "-", "equilibrium", tol=1e-6),
            result(name, "load fraction of the first row against the solid model of the paper", first.sum() / F, d["f1"][0], "-",
                   PAPER + ", table 4 (FE with friction and clamping)", tol=0.10),
            result(name, "load fraction of the first row against the spring system", first.sum() / F, chain_reference(2, kp, ks, kr)[0], "-",
                   "rows as springs, this report", tol=0.10),
            result(name, "rivet at mid height / mean of the first row", first[2] / first.mean(), 1.0, "-",
                   PAPER + ", figure 15: the rivets of a row differ by some per cent", tol=0.10),
            result(name, "outer rivet / mean of the first row", first[0] / first.mean(), 1.0, "-", PAPER + ", figure 15", tol=0.10)]


def riveted_joint_solid():
    """The web splice of detail 1 with solids: rivets clamped by cooling, friction between all bodies, loaded and unloaded."""
    return _solid_joint()[0]


def riveted_joint_solid_2():
    """The same for the web splice of detail 2."""
    return _solid_joint(key="detail 2 web")[0]




# ---------------------------------------------------------------- solid model with clamping and friction

class _Part:
    """hex8 / wedge6 mesh of one body; nodes are merged by position within the body."""

    def __init__(self, B, prop):
        self.B, self.prop, self.N, self.E = B, prop, {}, []

    def node(self, x, y, z):
        key = (round(x * 1e7), round(y * 1e7), round(z * 1e7))
        if key not in self.N:
            self.N[key] = self.B.node(x, y, z)
        return self.N[key]

    def has(self, x, y, z):
        return (round(x * 1e7), round(y * 1e7), round(z * 1e7)) in self.N

    def extrude(self, quads, zs):
        """quads: lists of four (x, y) counter-clockwise (three for a wedge); zs: the z lattice."""
        for q in quads:
            for k in range(len(zs) - 1):
                nodes = [self.node(x, y, zs[k]) for x, y in q] + [self.node(x, y, zs[k + 1]) for x, y in q]
                self.E.append(self.B.element("hex8" if len(q) == 4 else "wedge6", nodes, self.prop))


def _cell(xc, cx, w, r, m, s):
    """Lattice points P[a][b] of half an O-grid around a hole at (xc, 0) in the rectangle xc +- cx, 0..w."""
    nth = 4 * m
    th = np.pi * np.arange(nth + 1) / nth

    def outer(b):
        if b <= m:
            return cx, w * b / m
        if b <= 3 * m:
            return cx - 2 * cx * (b - m) / (2 * m), w
        return -cx, w * (1 - (b - 3 * m) / m)
    P = []
    for a in range(len(s)):
        row = []
        for b in range(nth + 1):
            xo, yo = outer(b)
            xi, yi = r * math.cos(th[b]), r * math.sin(th[b])
            row.append((xc + xi + s[a] * (xo - xi), yi + s[a] * (yo - yi)))
        P.append(row)
    return P, th


def _quads(P, a0, a1):
    return [[P[a][b], P[a + 1][b], P[a + 1][b + 1], P[a][b + 1]] for a in range(a0, a1) for b in range(len(P[0]) - 1)]


def _grid_quads(xs, ys):
    return [[(xs[i], ys[j]), (xs[i + 1], ys[j]), (xs[i + 1], ys[j + 1]), (xs[i], ys[j + 1])] for i in range(len(xs) - 1) for j in range(len(ys) - 1)]


def _joint(name, dT, pull=True, m=6, nr=6, sigma=200.0e6, clamp_only=False, key="detail 1 web", d=None, pin=False):
    """One column of the web splice of detail 1: half the width of a rivet pitch, half the ply thickness, one strap.

    Bodies touch through node-to-node springs with Coulomb friction; the rivets are cooled by dT to clamp the plates.
    """
    d = d or DETAILS[key]
    r, w, tp, ts = d["r"] * 1e-3, d["w"] * 1e-3, d["tp"] * 1e-3, d["ts"] * 1e-3
    rows, cx = list(d["x"]), 0.040
    x_strap = max(0.170, rows[-1] + cx)
    x_ply = x_strap + max(0.130, 2 * w)                         # 0.170 and 0.300 for the webs
    hh = 0.6 * 2 * r * 0.5
    mu_plate, mu_rivet = (0.0, 0.0) if pin else (0.05, 0.3)
    B = Builder(name, global_restraints={k: "fixed" for k in ("xx", "yy", "zz")})
    mat = B.material(E, NU, alpha=1.2e-5, name="Steel")
    prop = B.solid_property(mat)
    s = _graded(nr, 5.0)
    kh = max(1, int(np.searchsorted(s, 0.6 * r / (cx - r))))            # rings under the rivet head
    zp = np.linspace(0.0, tp / 2, 3)
    zs = tp / 2 + np.linspace(0.0, ts, 5)
    zh = zs[-1] + np.linspace(0.0, hh, 3)
    ys = w * np.arange(m + 1) / m
    ply, strap = _Part(B, prop), _Part(B, prop)
    rivets, cells = [], []
    for xc in rows:
        P, th = _cell(xc, cx, w, r, m, s)
        cells.append((P, th))
        ply.extrude(_quads(P, 0, nr), zp)
        strap.extrude(_quads(P, 0, nr), zs)
        rv = _Part(B, prop)
        rad = r * np.array([0.0, 0.35, 0.7, 1.0])
        ring = lambda q, b: (xc + rad[q] * math.cos(th[b]), rad[q] * math.sin(th[b]))
        core = [[ring(0, 0), ring(1, b), ring(1, b + 1)] for b in range(len(th) - 1)]
        shaft = [[ring(q, b), ring(q + 1, b), ring(q + 1, b + 1), ring(q, b + 1)] for q in (1, 2) for b in range(len(th) - 1)]
        zall = np.concatenate([zp, zs[1:], zh[1:]])
        rv.extrude(core + shaft, zall)
        rv.extrude(_quads(P, 0, kh), zh)
        rivets.append(rv)
    fill = []
    for x0, x1 in zip([0.0] + [x + cx for x in rows], [x - cx for x in rows] + [x_strap]):
        if x1 - x0 > 1e-6:
            fill += _grid_quads([x0, x1], ys)
    ply.extrude(fill, zp)
    strap.extrude(fill, zs)
    xe = x_strap + (x_ply - x_strap) * _graded(8, 3.0)
    ply.extrude(_grid_quads(xe, ys), zp)
    # supports: symmetry planes
    key = lambda v: round(v * 1e7)
    for part in [ply, strap] + rivets:
        for (kx, ky, kz), n in part.N.items():
            sup = []
            if ky == 0 or (ky == key(w) and part in (ply, strap)):
                sup.append("y")
            if kz == 0:
                sup.append("z")
            if part is strap and kx == 0:
                sup.append("x")
            if sup:
                B.support(n, sup)
    # tributary areas of the faces in contact
    def trib(quads):
        A = {}
        for q in quads:
            x = np.array(q)
            c2 = lambda u, v: u[0] * v[1] - u[1] * v[0]
            a = 0.5 * abs(c2(x[2] - x[0], x[3] - x[1])) if len(q) == 4 else 0.5 * abs(c2(x[1] - x[0], x[2] - x[0]))
            for p in q:
                kk = (key(p[0]), key(p[1]))
                A[kk] = A.get(kk, 0.0) + a / len(q)
        return A
    kn, kt = 4.0e14, 1.0e14                                   # contact stiffness per area [N/m3]
    springs = dict(plates=[], head=[], hole_ply=[], hole_strap=[])

    def contact(group, n1, n2, normal, tangent, area, mu):
        beh = {"x": {"behaviour": "compression_only", "k": kn * area}, "y": {"behaviour": "linear", "k": kt * area}, "z": {"behaviour": "linear", "k": kt * area}}
        springs[group].append(B.element("spring2", [n1, n2], x_axis=list(normal), y_axis=list(tangent), dofs=beh,
                                        extensions={"osmf_solver": {"friction": {"mu": mu}}}))
    plane = []
    for P, th in cells:
        plane += _quads(P, 0, nr)
    plane += fill
    zi = zp[-1]
    for (kx, ky), a in trib(plane).items():
        x, y = kx * 1e-7, ky * 1e-7
        contact("plates", ply.node(x, y, zi), strap.node(x, y, zi), (0, 0, 1), (1, 0, 0), a, mu_plate)
    for (P, th), rv in zip(cells, rivets):
        for (kx, ky), a in trib(_quads(P, 0, kh)).items():
            x, y = kx * 1e-7, ky * 1e-7
            contact("head", strap.node(x, y, zs[-1]), rv.node(x, y, zs[-1]), (0, 0, 1), (1, 0, 0), a, mu_rivet)
        dth = th[1] - th[0]
        for part, zz, group in ((ply, zp, "hole_ply"), (strap, zs, "hole_strap")):
            for b, ang in enumerate(th):
                c, sn = math.cos(ang), math.sin(ang)
                x, y = P[0][b]
                for k, z in enumerate(zz):
                    hz = (zz[min(k + 1, len(zz) - 1)] - zz[max(k - 1, 0)]) / 2
                    a = r * dth * (0.5 if b in (0, len(th) - 1) else 1.0) * hz
                    contact(group, rv.node(x, y, z), part.node(x, y, z), (c, sn, 0), (-sn, c, 0), a, mu_rivet)
    cool, load = B.loadcase("cool"), B.loadcase("pull")
    eids = set(e for rv in rivets for e in rv.E)
    for e in eids:
        B.load("SolidThermalLoad", cool, solid=e, values={"dt": dT})
    for j, y in enumerate(ys):
        for k, z in enumerate(zp):
            wy = (ys[min(j + 1, m)] - ys[max(j - 1, 0)]) / 2
            wz = (zp[min(k + 1, 2)] - zp[max(k - 1, 0)]) / 2
            B.load("NodeLoad", load, node=ply.node(x_ply, y, z), coordinate_system="global", values={"fx": sigma * wy * wz})
    cases = [B.case("pull", {load: 1.0})] if pin else [B.case("clamped", {cool: 1.0})]
    if not clamp_only and not pin:
        cases += [B.case("maximum load", {cool: 1.0, load: 1.0}), B.case("minimum load, R = 0.4", {cool: 1.0, load: 0.4}),
                  B.case("minimum load, R = 0", {cool: 1.0})]
    B.task("nonlinear_static", cases, load_steps=2, solver={"sequence": True})
    return B, dict(ply=ply, strap=strap, rivets=rivets, cells=cells, springs=springs, r=r, w=w, tp=tp, zp=zp, rows=rows, sigma=sigma)


def _spring_x(run, ids, n=0):
    q = run.case(n).quantities["spring_force"]
    return np.array([q["values"][q["rows"].index(s)][0] for s in ids])


def _solid_joint(m=6, nr=6, key="detail 1 web"):
    d = DETAILS[key]
    slug = key.replace(" ", "-")
    target = d["clamp"] * math.pi * (d["r"] * 1e-3) ** 2 / 2      # clamping force of half a rivet
    dT0 = -100.0
    B, M = _joint(f"rivet-solid-clamp-{slug}", dT0, clamp_only=True, m=m, nr=nr, key=key)
    run = Run(B)
    n0 = -_spring_x(run, M["springs"]["head"]).sum() / 2             # mean of the two rivets
    dT = dT0 * target / n0
    B, M = _joint(f"rivet-solid-{slug}", dT, m=m, nr=nr, key=key)
    run = Run(B)
    name = f"Riveted web splice with solids, clamping and friction ({key})"
    nh = len(M["springs"]["head"]) // 2
    clamp = -_spring_x(run, M["springs"]["head"][nh:], 0).sum()
    # hoop stress: largest principal stress at the edge of the hole of the first row, in the ply
    P, th = M["cells"][1]
    ply = M["ply"]
    edge = {ply.node(x, y, z): (b, z) for b, (x, y) in enumerate(P[0]) for z in M["zp"]}

    def s1(n):
        q = run.case(n).quantities["solid_stress"]
        i1 = q["components"].split().index("s1")
        val = {}
        for row, eid in enumerate(q["rows"]):
            nodes = run.am.elements[run.am.element_index[eid]]["nodes"]
            for local, nd in enumerate(nodes):
                if nd in edge:
                    val.setdefault(nd, []).append(q["values"][row][local][i1])
        return {nd: float(np.mean(v)) for nd, v in val.items()}
    smax, s04, s0 = s1(1), s1(2), s1(3)
    hot = max(smax, key=smax.get)
    done = all(c.attrs.get("completion") == "complete" for c in run.cases)
    out = [result(name, "clamping stress in the rivet after cooling", clamp / (math.pi * M["r"] ** 2 / 2), d["clamp"], "Pa", PAPER + ", section 4", tol=0.03)]
    for R, smin in ((0.0, s0), (0.4, s04)):
        rng = smax[hot] - smin[hot]
        fe, an = d["hoop"][R]
        out.append(result(name, f"hoop stress range at the hole of the first row, R = {R:g}, against the analytical model of the paper", rng, an, "Pa",
                          PAPER + ", table 6", tol=0.12))
        out.append(result(name, f"the same against the solid model of the paper, R = {R:g}", rng, fe, "Pa",
                          PAPER + ", table 6 (FE of the whole web with the flange; this model is one rivet column)", tol=0.25))
    out.append(result(name, "angle of the governing point from the load direction", math.degrees(th[edge[hot][0]]), 90.0, "deg",
                      PAPER + ": close to or in the net section", tol=0.20))
    out.append(result(name, "all steps converged", 1.0 if done else 0.0, 1.0, "-", "results.md §2 [P26]", tol=0))
    return out, dict(run=run, M=M, hot=hot, smax=smax, smin=s0)


# ---------------------------------------------------------------- the flanges of details 1 and 2

# Geometry read from figures 10a and 12a of the paper [mm].  x runs from the joint midplane (the end of the ply),
# y across the flange.  Detail 1: y = 0 is a plane of symmetry (half rivets on it), the edge y = 590 is free, the
# web stands at y = 371..381.  Detail 2: the edge y = 0 is free, y = 250 is the plane of the web (symmetry).
FLANGES = {
    "detail 1 flange": dict(
        r=13.0, w=72.5, p=100.0, tp=12.0, ts=12.35, rows=3, f1=(0.35, 0.33), kt=(4.99, 5.68), clamp=106.0e6,
        width=590.0, bottom="symmetry", top="free", length=880.0, first=250.0, governing=250.0,
        rivets=[(x, y) for x in (50.0, 150.0) for y in (0.0, 100.0, 200.0, 300.0, 440.0, 540.0)]
        + [(250.0, y) for y in (50.0, 150.0, 250.0, 440.0, 540.0)],
        # strap thickness (both sides together) per region: outer strap 12 over the whole width, inner strap 12
        # below the web inside the outline of figure 10a, inner strap 14 above the web
        strap=lambda x, y: 0.0 if x > 300.0 else 12.0 + (12.0 if y < min(359.0, 359.0 - (x - 128.0) * 76.0 / 172.0 if x > 128.0 else 359.0)
                                                        else 14.0 if y > 381.0 else 0.0),
        hoop={0.0: (1000.0e6, 968.0e6), 0.4: (630.0e6, 593.0e6)}),
    "detail 2 flange": dict(
        r=13.0, w=125.0, p=90.0, tp=20.0, ts=20.0, rows=6, f1=(0.13, 0.11), kt=(11.89, 11.79), clamp=125.0e6,
        width=250.0, bottom="free", top="symmetry", length=1500.0, first=500.0, governing=55.0,
        rivets=[(x, 205.0) for x in (50.0, 140.0, 230.0, 320.0, 410.0)] + [(x, 110.0) for x in (50.0, 230.0, 410.0)]
        + [(x, 55.0) for x in (140.0, 320.0, 500.0)],
        # one strap of 20 on each side, 244 wide, cut off along the line from (430, 244) to (550, 54)
        strap=lambda x, y: 40.0 if (x <= 550.0 and y <= 244.0 and (x <= 430.0 or y <= 244.0 - (x - 430.0) * 190.0 / 120.0)) else 0.0,
        hoop={0.0: (986.0e6, 840.0e6), 0.4: (591.0e6, 515.0e6)}),
    "detail 2 flange (thin)": dict(
        r=13.0, w=125.0, p=90.0, tp=6.5, ts=6.5, rows=6, f1=(0.16, 0.14), kt=None, clamp=78.0e6,
        width=250.0, bottom="free", top="symmetry", length=1500.0, first=500.0, governing=55.0,
        rivets=None, strap=None, hoop={0.0: (922.0e6, 821.0e6), 0.4: (542.0e6, 503.0e6)}),
}
FLANGES["detail 2 flange (thin)"]["rivets"] = FLANGES["detail 2 flange"]["rivets"]
FLANGES["detail 2 flange (thin)"]["strap"] = lambda x, y: FLANGES["detail 2 flange"]["strap"](x, y) * 13.0 / 40.0


def _lines(lo, hi, windows, h, h_far=None):
    """Grid lines on lo..hi [m]: 2m uniform intervals on each window (c0, c1, m), about h in between, growing to
    h_far towards an end that is far from every window."""
    out = [lo]
    edges = sorted(windows) + [(hi, hi, 0)]
    x = lo
    for k, (a, b, m) in enumerate(edges):
        gap = a - x
        if gap > 1e-9:
            far = h_far if h_far and gap > 6 * h else None
            if far and (k == 0 or k == len(edges) - 1):
                n = max(2, int(math.ceil(gap / (0.5 * (h + far)))))
                g = _graded(n, far / h)
                pts = (x + gap * (1 - g[::-1])) if k == 0 else (x + gap * g)
            else:
                pts = np.linspace(x, a, max(1, int(math.ceil(gap / h))) + 1)
            out += list(pts[1:])
        if m:
            out += list(np.linspace(a, b, 2 * m + 1)[1:])
        x = b
    return np.array(out)


class _Membrane:
    """quad8 membranes on a rectilinear grid, with holes in square windows meshed as O-grids; nodes merged by position."""

    def __init__(self, B, mat):
        self.B, self.mat, self.N, self.props, self.elements = B, mat, {}, {}, []

    def node(self, x, y):
        key = (round(x * 1e7), round(y * 1e7))
        if key not in self.N:
            self.N[key] = self.B.node(x, y, 0.0)
        return self.N[key]

    def prop(self, t):
        if t not in self.props:
            self.props[t] = self.B.shell_property(self.mat, t)
        return self.props[t]

    def quad(self, P, t):
        """P(a, b) for a, b in 0..2: the lattice of one element."""
        pos = [(0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1)]
        self.elements.append(self.B.element("quad8", [self.node(*P(*q)) for q in pos], self.prop(t)))

    def grid(self, xs, ys, thick, skip=()):
        for i in range(len(xs) - 1):
            for j in range(len(ys) - 1):
                xc, yc = 0.5 * (xs[i] + xs[i + 1]), 0.5 * (ys[j] + ys[j + 1])
                if any(a0 < xc < a1 and b0 < yc < b1 for a0, a1, b0, b1 in skip):
                    continue
                t = thick(xc, yc)
                if t > 0:
                    x0, x1, y0, y1 = xs[i], xs[i + 1], ys[j], ys[j + 1]
                    self.quad(lambda a, b: (x0 + (x1 - x0) * a / 2, y0 + (y1 - y0) * b / 2), t)

    def hole(self, xc, yc, r, c, m, nr, t, half=None):
        """O-grid around a hole of radius r in the square xc +- c, yc +- c with 2m elements per side.
        half = "upper" meshes only y >= yc (the hole on a plane of symmetry).  Returns the angles of the edge nodes."""
        n = 16 * m                                            # lattice intervals around
        b0, b1 = (0, n // 2) if half == "upper" else (0, n)
        th = 2 * np.pi * np.arange(n + 1) / n

        def outer(b):
            p = (b % n) / (2 * m) if b < n else 8.0
            if p <= 1:
                return xc + c, yc + c * p
            if p <= 3:
                return xc + c - c * (p - 1), yc + c
            if p <= 5:
                return xc - c, yc + c - c * (p - 3)
            if p <= 7:
                return xc - c + c * (p - 5), yc - c
            return xc + c, yc - c + c * (p - 7)
        s = _lattice(_graded(nr, 6.0 * c / (4.0 * r)))

        def ring(a, b):
            xo, yo = outer(b)
            xi, yi = xc + r * math.cos(th[b]), yc + r * math.sin(th[b])
            if a == 0:
                return xi, yi
            if b % 2:
                (x0, y0), (x1, y1) = outer(b - 1), outer(b + 1)
                c0 = (xc + r * math.cos(th[b - 1]), yc + r * math.sin(th[b - 1]))
                c1 = (xc + r * math.cos(th[b + 1]), yc + r * math.sin(th[b + 1]))
                pa = (c0[0] + s[a] * (x0 - c0[0]), c0[1] + s[a] * (y0 - c0[1]))
                pb = (c1[0] + s[a] * (x1 - c1[0]), c1[1] + s[a] * (y1 - c1[1]))
                mid = (0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1]))
                circ = (xi + s[a] * (xo - xi), yi + s[a] * (yo - yi))
                f = 1.0 - s[a]
                return f * circ[0] + (1 - f) * mid[0], f * circ[1] + (1 - f) * mid[1]
            return xi + s[a] * (xo - xi), yi + s[a] * (yo - yi)
        for i in range(nr):
            for j in range(b0 // 2, b1 // 2):
                self.quad(lambda a, b, i=i, j=j: ring(2 * i + a, 2 * j + b), t)
        return th[b0:b1 + 1]


def _principal_at(run, nodes, t):
    """Largest in-plane principal stress at the given nodes, averaged over the elements around each."""
    q = run.case().quantities["shell_force"]
    names = q["components"].split()
    ix, iy, ixy = names.index("nx"), names.index("ny"), names.index("nxy")
    want, val = set(nodes), {}
    for row, eid in enumerate(q["rows"]):
        for local, n in enumerate(run.am.elements[run.am.element_index[eid]]["nodes"]):
            if n in want:
                v = q["values"][row][local]
                c, d = 0.5 * (v[ix] + v[iy]), math.hypot(0.5 * (v[ix] - v[iy]), v[ixy])
                val.setdefault(n, []).append((c + d) / t)
    return np.array([np.mean(val[n]) for n in nodes])


def _pin_flange(key, m=8, nr=12, sigma=100.0e6):
    """The ply of a flange with only its first row of rivets, as pins without friction or clamping (as table 5)."""
    d = FLANGES[key]
    mm = 1e-3
    r, t, W, xr = d["r"] * mm, d["tp"] * mm, d["width"] * mm, d["first"] * mm
    holes = [y * mm for x, y in d["rivets"] if x == d["first"]]
    c = 0.045
    B = Builder("rivet-pin-" + key.replace(" ", "-"), global_restraints={k: "fixed" for k in ("z", "xx", "yy", "zz")})
    mat = B.material(E, NU, name="Steel")
    M = _Membrane(B, mat)
    h = c / m
    xs = _lines(0.0, xr + 4 * W, [(xr - c, xr + c, m)], h, h_far=8 * h)
    ys = _lines(0.0, W, [(y - c, y + c, m) for y in holes if y - c > 1e-9], h)
    M.grid(xs, ys, lambda x, y: t, skip=[(xr - c, xr + c, y - c, y + c) for y in holes])
    edges, springs = {}, []
    for y in holes:
        on_sym = abs(y) < 1e-9
        th = M.hole(xr, y, r, c, m, nr, t, half="upper" if on_sym else None)
        edges[y] = (th, [M.node(xr + r * math.cos(a), y + r * math.sin(a)) for a in th])
        P = _Membrane(B, mat)
        rad = _lattice(r * (0.3 + 0.7 * _graded(4, 0.4)))
        nb = len(th) - 1
        for i in range(4):
            for j in range(nb // 2):
                P.quad(lambda a, b, i=i, j=j: (xr + rad[2 * i + a] * math.cos(th[2 * j + b]), y + rad[2 * i + a] * math.sin(th[2 * j + b])), t)
        for (kx, ky), n in P.N.items():
            px, py = kx * 1e-7 - xr, ky * 1e-7 - y
            if abs(math.hypot(px, py) - 0.3 * r) < 1e-6:
                B.support(n, ["x", "y"])
            elif on_sym and abs(py) < 1e-9:
                B.support(n, ["y"])
        k = 200.0 * E * t
        for b, a in enumerate(th):
            cs, sn = math.cos(a), math.sin(a)
            wgt = (2.0 if b % 2 == 0 else 4.0) if not (on_sym and b in (0, nb)) else 1.0
            springs.append(B.element("spring2", [P.node(xr + r * cs, y + r * sn), edges[y][1][b]], x_axis=[cs, sn, 0.0], y_axis=[-sn, cs, 0.0],
                                     dofs={"x": {"behaviour": "compression_only", "k": k * wgt / 6.0}}))
    for (kx, ky), n in M.N.items():
        if (ky == 0 and d["bottom"] == "symmetry") or (ky == round(W * 1e7) and d["top"] == "symmetry"):
            B.support(n, ["y"])
    lc = B.loadcase("pull")
    for j in range(0, len(ys) - 1):
        f = sigma * t * (ys[j + 1] - ys[j])
        y0, y1 = ys[j], ys[j + 1]
        for yy, wgt in ((y0, 1.0), (0.5 * (y0 + y1), 4.0), (y1, 1.0)):
            B.load("NodeLoad", lc, node=M.node(xs[-1], yy), coordinate_system="global", values={"fx": f * wgt / 6.0})
    B.task("linear_static", [B.case("pull", {lc: 1.0})])
    run = Run(B)
    s1 = {y: _principal_at(run, nodes, t) for y, (th, nodes) in edges.items()}
    return run, s1, edges, springs


def pin_loaded_flange():
    """Stress concentration at the first row of the flanges, the rivets as pins (table 5 of the paper)."""
    out = []
    sigma = 100.0e6
    pin_loaded_flange.keep = dict(runs={}, sigma=sigma)   # the runs, for the figures of the example
    for key in ("detail 1 flange", "detail 2 flange"):
        d = FLANGES[key]
        run, s1, edges, springs = _pin_flange(key, sigma=sigma)
        pin_loaded_flange.keep["runs"][key] = (run, s1, edges)
        name = f"Pin-loaded holes, first rivet row of the flange: {key}"
        q = run.case().quantities["spring_force"]
        f = np.array([-q["values"][q["rows"].index(sid)][0] for sid in springs])
        th = np.concatenate([edges[y][0] for y in edges])
        W, t = d["width"] * 1e-3, d["tp"] * 1e-3
        out.append(result(name, "force on the pins / applied force", -(f * np.cos(th)).sum(), sigma * W * t, "N", "equilibrium", tol=1e-6))
        y = d["governing"] * 1e-3
        w, r = d["w"] * 1e-3, d["r"] * 1e-3
        net = sigma * w / (w - r)
        out.append(result(name, f"K_t,pin at the hole y = {d['governing']:g} mm on the net section (w of table 3) against the solid model of the paper",
                          s1[y].max() / net, d["kt"][0], "-", PAPER + ", table 5 (solids with the straps, first row only)", tol=0.12))
        out.append(result(name, "iterations converged", 1.0 if run.case().attrs.get("completion") == "complete" else 0.0, 1.0, "-", "results.md §2 [P26]", tol=0))
    return out


def _breaks(lo, hi, fixed, h):
    """Grid lines on lo..hi through every value of `fixed`, about h apart."""
    v = sorted(set([lo, hi] + [f for f in fixed if lo <= f <= hi]))
    out = [v[0]]
    for a, b in zip(v[:-1], v[1:]):
        out += list(np.linspace(a, b, max(1, int(round((b - a) / h))) + 1)[1:])
    return np.array(out)


def _flange_springs(key, h=10.0, sigma=200.0e6):
    """Ply and straps of a flange as membranes, the rivets as springs between them (no holes)."""
    d = FLANGES[key]
    mm = 1e-3
    kp, ks, kr = stiffness(**d)
    B = Builder("rivet-flange-" + key.replace(" ", "-").replace("(", "").replace(")", ""),
                global_restraints={k: "fixed" for k in ("z", "xx", "yy", "zz")})
    mat = B.material(E, NU, name="Steel")
    ply, strap = _Membrane(B, mat), _Membrane(B, mat)
    W, L, tp = d["width"], d["length"], d["tp"]
    rx = sorted(set(x for x, y in d["rivets"]))
    ry = sorted(set(y for x, y in d["rivets"]))
    edges_x = [128.0, 300.0, 430.0, 550.0]
    edges_y = [54.0, 244.0, 283.0, 359.0, 371.0, 381.0]
    xs_near = _breaks(0.0, 600.0, rx + edges_x, h)
    far = 600.0 + (L - 600.0) * _graded(12, 8.0)
    xs = np.concatenate([xs_near, far[1:]]) * mm
    ys = _breaks(0.0, W, ry + edges_y, h) * mm
    ply.grid(xs, ys, lambda x, y: tp * mm)
    strap.grid(xs, ys, lambda x, y: d["strap"](x / mm, y / mm) * mm)
    for M in (ply, strap):
        for (kx, ky), n in M.N.items():
            sup = []
            if (ky == 0 and d["bottom"] == "symmetry") or (ky == round(W * mm * 1e7) and d["top"] == "symmetry"):
                sup.append("y")
            if M is strap and kx == 0:
                sup.append("x")
            if sup:
                B.support(n, sup)
    rows = {}
    for x, y in d["rivets"]:
        f = 0.5 if (y == 0.0 and d["bottom"] == "symmetry") else 1.0
        k = 2 * kr * f
        rows.setdefault(x, []).append(B.element("spring2", [strap.node(x * mm, y * mm), ply.node(x * mm, y * mm)], x_axis=[1, 0, 0], y_axis=[0, 1, 0],
                                                dofs={"x": {"behaviour": "linear", "k": k}, "y": {"behaviour": "linear", "k": k}}))
    lc = B.loadcase("pull")
    for j in range(len(ys) - 1):
        f = sigma * tp * mm * (ys[j + 1] - ys[j])
        for yy, wgt in ((ys[j], 1.0), (0.5 * (ys[j] + ys[j + 1]), 4.0), (ys[j + 1], 1.0)):
            B.load("NodeLoad", lc, node=ply.node(xs[-1], yy), coordinate_system="global", values={"fx": f * wgt / 6.0})
    B.task("linear_static", [B.case("pull", {lc: 1.0})])
    run = Run(B)
    q = run.case().quantities["spring_force"]
    F = sigma * tp * mm * W * mm
    force = {x: np.array([abs(q["values"][q["rows"].index(s)][0]) for s in ids]) for x, ids in rows.items()}
    return run, force, F


def riveted_flange():
    """The flanges of details 1 and 2 as plates with the rivets as springs: the load share of the first row (table 4)."""
    out = []
    riveted_flange.keep = dict(res={})                    # the results, for the figures of the example
    for key, d in FLANGES.items():
        run, force, F = _flange_springs(key)
        riveted_flange.keep["res"][key] = (run, force, F)
        name = f"Riveted flange as plates with rivets as springs ({key})"
        total = sum(v.sum() for v in force.values())
        first = force[d["first"]].sum() / F
        out.append(result(name, "force in all rivets / applied force", total / F, 1.0, "-", "equilibrium", tol=1e-6))
        out.append(result(name, "load fraction of the first row against the solid model of the paper", first, d["f1"][0], "-",
                          PAPER + ", table 4 (FE with friction and clamping)", tol=0.10))
        out.append(result(name, "the same, one-sided: not below the solid model (min(value/target, 1))", min(first / d["f1"][0], 1.0), 1.0, "-",
                          PAPER + ": the plate model with springs is recommended as the safe estimate of the load fraction", tol=1e-9))
    return out


BENCHMARKS = [rivet_rows, hole_in_strip, pin_loaded_hole, riveted_web, riveted_joint_solid, riveted_joint_solid_2,
              pin_loaded_flange, riveted_flange]
