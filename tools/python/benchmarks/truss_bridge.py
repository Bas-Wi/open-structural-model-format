"""A riveted truss road bridge as a Beam model with two joints as plate submodels (larger example project A).

The global model is a through truss of 60 m (N-truss, ten panels of 6 m, 7 m deep) with cross girders, stringers
and bracing, under self weight, a deck load and Load Model 1 of EN 1991-2. Two joints of the bottom chord are
modelled as plates in the plane of the truss: K1 near the support (largest diagonal force) and K2 at midspan
(two diagonals). The plates are driven at their cuts by the Beams (submodelling, R37) for the permanent load and
for the governing traffic placement of the member that matters there (extension traffic_state). The cross girder and
the bracing that end in a joint are not in the plate model; their forces come from the global model (submodel
`loads`).

The plates are one side of the joint: one gusset plate and one plate of each member (the members are two plates,
one on each side of the truss plane), so the plate model carries half the force of a member.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.spatial import Delaunay

from osmf_solver.builder import Builder

from .common import Run, result

E, NU, RHO = 2.1e11, 0.3, 7850.0
G = 9.81
PANEL, NP, DEPTH, HALF_W = 6.0, 10, 7.0, 4.0
SIN_D = DEPTH / math.hypot(PANEL, DEPTH)
STRINGERS = (-3.0, -1.0, 1.0, 3.0)
Q_DECK = 3.0e3                                    # N/m2, deck and surfacing
TS, UDL, Q_REM, ROAD = (300e3, 200e3, 100e3), (9e3, 2.5e3, 2.5e3), 2.5e3, 7.0
# member plates (one side): height in the plane of the truss, thickness; the two plates are 2 e apart
MEMBERS = {"chord": (0.50, 0.020), "top": (0.50, 0.024), "diagonal": (0.35, 0.016), "vertical": (0.30, 0.012)}
GUSSET = 0.016
E_PLATES = 0.25


def _two_plates(B, h, t, e=E_PLATES, name="two plates"):
    """A member of two plates h x t in planes 2 e apart, laced (no shear connection: open torsion)."""
    A = 2 * h * t
    return B.section(name=name, area=A, i_y=2 * t * h ** 3 / 12, i_z=2 * (h * t ** 3 / 12 + h * t * e * e), i_t=2 * h * t ** 3 / 3,
                     shear_area_y=A * 5 / 6, shear_area_z=A * 5 / 6)


def build_global(B):
    """Writes the truss bridge into B. Returns (nodes {(side, 'B' or 'T', i): id}, members {(side, kind, i): element id},
    cross girders {i: [element ids from y = -4 to 4]}, bracing ends {node id: [element ids]}, load plane, carriageway)."""
    steel = B.material(E, NU, density=RHO, name="S235", category="steel")
    props = {k: B.beam_property(steel, _two_plates(B, h, t, name=f"{k}: two plates {h * 1000:.0f} x {t * 1000:.0f}")) for k, (h, t) in MEMBERS.items()}
    props["cross"] = B.beam_property(steel, B.section_parametric("i_section", name="cross girder", h=0.9, b=0.3, t_w=0.012, t_f=0.025))
    props["stringer"] = B.beam_property(steel, B.section_parametric("i_section", name="stringer", h=0.45, b=0.2, t_w=0.010, t_f=0.016),
                                        releases_i={"yy": "released"}, releases_j={"yy": "released"})
    props["brace"] = B.beam_property(steel, B.section(name="bracing angle", area=2.0e-3, i_y=1.0e-6, i_z=1.0e-6, i_t=1.0e-8), element_type="bar")
    N, M = {}, {}
    for side, y in ((0, -HALF_W), (1, HALF_W)):
        for i in range(NP + 1):
            N[(side, "B", i)] = B.node(PANEL * i, y, 0.0)
        for i in range(1, NP):
            N[(side, "T", i)] = B.node(PANEL * i, y, DEPTH)
        el = lambda a, b, p: B.element("beam2", [N[(side,) + a], N[(side,) + b]], props[p])
        for i in range(NP):
            M[(side, "chord", i)] = el(("B", i), ("B", i + 1), "chord")
        for i in range(1, NP - 1):
            M[(side, "top", i)] = el(("T", i), ("T", i + 1), "top")
        M[(side, "endpost", 0)] = el(("B", 0), ("T", 1), "top")
        M[(side, "endpost", 1)] = el(("B", NP), ("T", NP - 1), "top")
        for i in range(1, NP):
            M[(side, "vertical", i)] = el(("B", i), ("T", i), "vertical")
        for i in range(1, NP - 1):
            M[(side, "diagonal", i)] = el(("T", i), ("B", i + 1), "diagonal") if i < NP // 2 else el(("B", i), ("T", i + 1), "diagonal")
    cross, sn = {}, {}
    for i in range(NP + 1):
        row = [N[(0, "B", i)]] + [B.node(PANEL * i, y, 0.0) for y in STRINGERS] + [N[(1, "B", i)]]
        sn[i] = row[1:-1]
        cross[i] = [B.element("beam2", [a, b], props["cross"]) for a, b in zip(row[:-1], row[1:])]
    for i in range(NP):
        for k in range(len(STRINGERS)):
            B.element("beam2", [sn[i][k], sn[i + 1][k]], props["stringer"])
    brace = {}
    for i in range(NP):                                # bottom lateral bracing, X in every panel
        for a, b in (((0, "B", i), (1, "B", i + 1)), ((1, "B", i), (0, "B", i + 1))):
            e = B.element("beam2", [N[a], N[b]], props["brace"])
            for nd in (N[a], N[b]):
                brace.setdefault(nd, []).append(e)
    for i in range(1, NP):                             # top struts and top bracing
        B.element("beam2", [N[(0, "T", i)], N[(1, "T", i)]], props["cross"])
    for i in range(1, NP - 1):
        for a, b in (((0, "T", i), (1, "T", i + 1)), ((1, "T", i), (0, "T", i + 1))):
            B.element("beam2", [N[a], N[b]], props["brace"])
    B.support(N[(0, "B", 0)], ["x", "y", "z"])
    B.support(N[(1, "B", 0)], ["x", "z"])
    B.support(N[(0, "B", NP)], ["y", "z"])
    B.support(N[(1, "B", NP)], ["z"])
    lp = B._obj("load_planes", "LoadPlane", name="deck", points=[[0, 0, 0], [1, 0, 0], [0, 1, 0]], depth=0.1, distribution="single", angle=90.0)
    cw = B._obj("carriageways", "Carriageway", name="roadway", load_plane=lp, axis=[[0, 0, 0], [PANEL * NP, 0, 0]], width=ROAD)
    return N, M, cross, brace, lp, cw


# ------------------------------------------------------------------------------------------ plate mesher
def _inside(poly, P):
    """Points P (n, 2) strictly inside the polygon (ray casting)."""
    P = np.atleast_2d(P)
    x, y = P[:, 0], P[:, 1]
    ins = np.zeros(len(P), bool)
    n = len(poly)
    for i in range(n):
        (x0, y0), (x1, y1) = poly[i], poly[(i + 1) % n]
        cross = (y0 > y) != (y1 > y)
        with np.errstate(divide="ignore", invalid="ignore"):
            xi = (x1 - x0) * (y - y0) / (y1 - y0) + x0
        ins ^= cross & (x < xi)
    return ins


def _seg_dist(P, a, b):
    P = np.atleast_2d(P)
    d = b - a
    s = np.clip(((P - a) @ d) / (d @ d), 0.0, 1.0)
    return np.linalg.norm(P - (a + s[:, None] * d), axis=1)


def _seg_cross(a, b, c, d):
    r, s = b - a, d - c
    den = r[0] * s[1] - r[1] * s[0]
    if abs(den) < 1e-14:
        return None
    t = ((c - a)[0] * s[1] - (c - a)[1] * s[0]) / den
    u = ((c - a)[0] * r[1] - (c - a)[1] * r[0]) / den
    if -1e-12 <= t <= 1 + 1e-12 and -1e-12 <= u <= 1 + 1e-12:
        return a + t * r
    return None


def plate_mesh(pieces, h, points=()):
    """Triangles over the union of polygons. Every polygon edge is followed by nodes about h apart, so the edges of
    the pieces (where the thickness changes) are element edges in practice. Returns (xy (n, 2), triangles (m, 3))."""
    polys = [np.asarray(p, float) for p in pieces]
    edges = [(p[i], p[(i + 1) % len(p)]) for p in polys for i in range(len(p))]
    pts = [np.asarray(q, float) for q in points]
    for a, b in edges:
        n = max(1, int(math.ceil(np.linalg.norm(b - a) / h - 1e-9)))
        pts += [a + (b - a) * k / n for k in range(n)]
    for i, (a, b) in enumerate(edges):
        for c, d in edges[i + 1:]:
            x = _seg_cross(a, b, c, d)
            if x is not None:
                pts.append(x)
    allp = np.vstack(polys)
    lo, hi = allp.min(axis=0), allp.max(axis=0)
    dy = h * math.sqrt(3) / 2
    lat = [(lo[0] + (i + 0.5 * (j % 2)) * h, lo[1] + j * dy) for j in range(int((hi[1] - lo[1]) / dy) + 2) for i in range(int((hi[0] - lo[0]) / h) + 2)]
    lat = np.array(lat)
    inside = np.zeros(len(lat), bool)
    for p in polys:
        inside |= _inside(p, lat)
    lat = lat[inside]
    far = np.ones(len(lat), bool)
    for a, b in edges:
        far &= _seg_dist(lat, a, b) > 0.5 * h
    for q in points:
        far &= np.linalg.norm(lat - np.asarray(q, float), axis=1) > 0.5 * h
    P = np.vstack([np.array(pts), lat[far]])
    P = np.unique(np.round(P, 9), axis=0)
    tri = Delaunay(P).simplices
    cen = P[tri].mean(axis=1)
    keep = np.zeros(len(tri), bool)
    for p in polys:
        keep |= _inside(p, cen)
    tri = tri[keep]
    a, b, c = P[tri[:, 0]], P[tri[:, 1]], P[tri[:, 2]]
    area = 0.5 * ((b - a)[:, 0] * (c - a)[:, 1] - (b - a)[:, 1] * (c - a)[:, 0])
    tri = tri[np.abs(area) > 1e-6 * h * h]
    area = area[np.abs(area) > 1e-6 * h * h]
    tri[area < 0] = tri[area < 0][:, [0, 2, 1]]
    used = np.unique(tri)
    ren = -np.ones(len(P), int)
    ren[used] = np.arange(len(used))
    return P[used], ren[tri]


# ----------------------------------------------------------------------------------------- joint geometry
def _rect(d, h, s0, s1):
    """Rectangle along the unit direction d from s0 to s1, h wide (2D)."""
    n = np.array([-d[1], d[0]])
    return np.array([s0 * d - h / 2 * n, s1 * d - h / 2 * n, s1 * d + h / 2 * n, s0 * d + h / 2 * n])


def _hull(P):
    P = sorted(map(tuple, np.round(P, 9)))
    cross = lambda o, a, b: (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    lower, upper = [], []
    for p in P:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    for p in reversed(P):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return np.array(lower[:-1] + upper[:-1])


def joint_geometry(webs, chord_h, margin=0.03, conn=0.6, beyond=1.5):
    """Plate pieces of a bottom chord joint in the plane (a along the bridge, b up), joint at the origin.

    webs: [(name, unit direction (2), plate height)]. Every web plate starts where it clears the chord and the
    other webs by `margin`, is connected over `conn` to the gusset and is cut `beyond` times its height past the
    gusset. Returns dict with the gusset outline, the member strips {name: (polygon, direction, h, s_cut)}."""
    chord = _rect(np.array([1.0, 0.0]), chord_h, -10.0, 10.0)
    strips, starts = {}, {}
    placed = [chord]
    for name, d, h in webs:
        d = np.asarray(d, float)
        s0 = 0.0
        while True:
            start = _rect(d, h, s0, s0 + 1e-6)[[0, 3]]
            probe = np.vstack([start, start.mean(axis=0)[None]])
            if all(not _inside(p, probe).any() and min(_seg_dist(probe, p[i], p[(i + 1) % 4]).min() for i in range(4)) >= margin for p in placed):
                break
            s0 += 0.005
        starts[name] = s0
        placed.append(_rect(d, h, s0, s0 + conn))
    hullpts = []
    for name, d, h in webs:
        hullpts += list(_rect(np.asarray(d, float), h, starts[name], starts[name] + conn))
    hp = np.array(hullpts)
    a_lo, a_hi = hp[:, 0].min() - 0.1, hp[:, 0].max() + 0.1
    hullpts += [(a_lo, -chord_h / 2), (a_hi, -chord_h / 2)]
    gusset = _hull(np.array(hullpts))
    for name, d, h in webs:
        d = np.asarray(d, float)
        s1 = starts[name] + conn + beyond * h
        strips[name] = (_rect(d, h, starts[name], s1), d, h, s1)
    cut = max(-a_lo, a_hi) + beyond * chord_h
    strips["chord left"] = (_rect(np.array([-1.0, 0.0]), chord_h, 0.0, cut), np.array([-1.0, 0.0]), chord_h, cut)
    strips["chord right"] = (_rect(np.array([1.0, 0.0]), chord_h, 0.0, cut), np.array([1.0, 0.0]), chord_h, cut)
    return dict(gusset=gusset, strips=strips, starts=starts)


def build_joint(S, origin, y, geo, thick, h_mesh):
    """Writes the plate model of a joint into the Builder S (membranes of tri6 in the plane y). thick: {strip name:
    plate thickness}. Returns (node ids, xy, cut nodes {strip name: [node ids]}, element ids)."""
    pieces = [geo["gusset"]] + [v[0] for v in geo["strips"].values()]
    xy, tri = plate_mesh(pieces, h_mesh)
    to3 = lambda p: (origin[0] + p[0], y, origin[1] + p[1])
    ids = [S.node(*to3(p)) for p in xy]
    mids, extra = {}, []

    def mid(i, j):
        key = (min(i, j), max(i, j))
        if key not in mids:
            p = 0.5 * (xy[i] + xy[j])
            mids[key] = len(ids) + len(extra)
            extra.append(p)
        return mids[key]
    conn = [(t[0], t[1], t[2], mid(t[0], t[1]), mid(t[1], t[2]), mid(t[2], t[0])) for t in tri]
    ids += [S.node(*to3(p)) for p in extra]
    allxy = np.vstack([xy, np.array(extra)])
    props = {}
    els = []
    cen = xy[tri].mean(axis=1)
    in_g = _inside(geo["gusset"], cen)
    owner = np.full(len(tri), "", object)
    for name, (poly, d, h, s1) in geo["strips"].items():
        owner[_inside(poly, cen)] = name
    for k, c in enumerate(conn):
        t = (GUSSET if in_g[k] else 0.0) + (thick[owner[k]] if owner[k] else 0.0)
        t = round(t, 6)
        if t not in props:
            props[t] = S.shell_property(S.mat, t, element_type="membrane")
        els.append(S.element("tri6", [ids[q] for q in c], props[t]))
    cuts = {}
    for name, (poly, d, h, s1) in geo["strips"].items():
        s = allxy @ d
        lateral = allxy @ np.array([-d[1], d[0]])
        sel = np.flatnonzero((np.abs(s - s1) < 1e-7) & (np.abs(lateral) <= h / 2 + 1e-7))
        cuts[name] = [ids[q] for q in sel]
    for nd in ids:
        S.support(nd, ["y", "xx", "zz"])               # a membrane in the plane of the truss
    return ids, allxy, cuts, els


# --------------------------------------------------------------------------------------------- hand check
def _eta(y):
    """Share of the truss at y = -4 of a load at y (lever rule over the stringers, cross girder between the trusses)."""
    y = np.clip(y, STRINGERS[0], STRINGERS[-1])
    return (HALF_W - y) / (2 * HALF_W)


def _il_shear(x, panel):
    """Influence line of the shear in panel `panel` (between panel points panel-1 and panel), loads at panel points."""
    L = PANEL * NP
    xs = np.arange(NP + 1) * PANEL
    vals = np.where(xs >= panel * PANEL, (L - xs) / L, -xs / L)
    vals[0] = vals[-1] = 0.0
    return np.interp(x, xs, vals)


def hand_diagonal_traffic():
    """Largest tension in the diagonal of panel 2 of the truss at y = -4 under Load Model 1 (two notional lanes of 3 m
    against that truss and 1 m remaining area): lever rule across, influence line of the panel shear along."""
    x = np.linspace(0, PANEL * NP, 60001)
    il = _il_shear(x, 2) / SIN_D
    dx = x[1] - x[0]
    pos = np.maximum(il, 0.0)
    int_x = float((pos[1:] + pos[:-1]).sum() / 2 * dx)
    eta_int = lambda a, b: float(np.trapezoid(_eta(np.linspace(a, b, 2001)), np.linspace(a, b, 2001)))
    udl = UDL[0] * eta_int(-3.5, -0.5) + UDL[1] * eta_int(-0.5, 2.5) + Q_REM * eta_int(2.5, 3.5)
    best = 0.0
    for x0 in x[::10]:
        v = 0.0
        for tc, P in ((-2.0, TS[0]), (1.0, TS[1])):
            wheel = P / 2 * (_eta(tc - 1.0) + _eta(tc + 1.0))
            v += wheel * (np.interp(x0 - 0.6, x, il) + np.interp(x0 + 0.6, x, il))
        best = max(best, v)
    return udl * int_x + best


# ------------------------------------------------------------------------------------------------ project
def _strip_forces(run, S, cuts, geo, origin, case):
    """Resultant (N, V, M) of the reactions at each cut of the plate model, in the axes of the member; the moment
    about the middle of the cut, positive anticlockwise seen from -y (bending in the plane a-b)."""
    rc = run.cases[case].quantities["node_reaction"]
    idx = {nd: k for k, nd in enumerate(rc["rows"])}
    out = {}
    for name, nodes in cuts.items():
        poly, d, h, s1 = geo["strips"][name]
        c3 = np.array([origin[0] + s1 * d[0], 0.0, origin[1] + s1 * d[1]])
        F = np.zeros(3)
        Mm = 0.0
        for nd in nodes:
            f = rc["values"][idx[nd]]
            X = run.ams[S.am["id"]].xyz[run.ams[S.am["id"]].node_index[nd]]
            F += f[:3]
            r = X - c3
            Mm += r[2] * f[0] - r[0] * f[2] + f[4]
        d3 = np.array([d[0], 0.0, d[1]])
        n3 = np.array([-d[1], 0.0, d[0]])
        out[name] = (float(F @ d3), float(F @ n3), float(Mm))
    return out


def _membrane_along(run, S, els, origin, d, h, s_at, case, band=0.03):
    """Axial force and in-plane moment of the plate strip of a member at s = s_at: a straight line n(lat) = n0 + k lat
    through the membrane force along d of the elements whose centre lies within band of that section; N = n0 h,
    M = k h^3 / 12 (one plate)."""
    am = run.ams[S.am["id"]]
    q = run.cases[case].quantities["shell_force"]
    comps = q["components"].split()
    vals, lats = [], []
    d3 = np.array([d[0], 0.0, d[1]])
    for r, eid in enumerate(q["rows"]):
        e = am.elements[am.element_index[eid]]
        X = am.xyz[[am.node_index[n] for n in e["nodes"]]]
        c = X.mean(axis=0)
        s = (c[0] - origin[0]) * d[0] + (c[2] - origin[1]) * d[1]
        lat = -(c[0] - origin[0]) * d[1] + (c[2] - origin[1]) * d[0]
        if abs(s - s_at) > band or abs(lat) > h / 2:
            continue
        ex, ey = np.array(e["x_axis"]), np.array(e["y_axis"])
        a, b = d3 @ ex, d3 @ ey
        v = np.asarray(q["values"][r]).mean(axis=0)
        nx, ny, nxy = v[comps.index("nx")], v[comps.index("ny")], v[comps.index("nxy")]
        vals.append(a * a * nx + b * b * ny + 2 * a * b * nxy)
        lats.append(lat)
    k, n0 = np.polyfit(lats, vals, 1)
    return float(n0 * h), float(k * h ** 3 / 12)


def _global_section(run, el, frac, case):
    """(N, V in the plane, M in the plane) of a global Beam element at the fraction frac along it (quadratic through
    the five output positions: exact for a uniform load)."""
    q = run.cases[case].quantities["beam_force"]
    comps = q["components"].split()
    v = np.asarray(q["values"])[q["rows"].index(el)]
    s = np.linspace(0, 1, v.shape[0])
    f = lambda c: float(np.polyval(np.polyfit(s, v[:, comps.index(c)], 2), frac))
    return f("n"), f("vz"), f("my")


JOINTS = {
    "K1": dict(i=2, webs=(("diagonal", "diagonal", 1, "T"), ("vertical", "vertical", 2, "T")), chord=(1, 2), traffic=("diagonal", 1, "max")),
    "K2": dict(i=5, webs=(("diagonal left", "diagonal", 4, "T"), ("vertical", "vertical", 5, "T"), ("diagonal right", "diagonal", 5, "T")), chord=(4, 5), traffic=("chord", 4, "max")),
}


def truss_bridge(h_mesh=0.05, joints=("K1", "K2")):
    """The whole project: global Beam model, traffic, governing placements and the two plate submodels."""
    B = Builder("truss-bridge-60m", global_restraints=None)
    N, M, cross, brace, lp, cw = build_global(B)
    perm = B.loadcase("self weight and deck", category="permanent", self_weight_factor=1.0)
    B._obj("free_loads", "FreeAreaLoad", loadcase=perm, load_plane=lp, polygon=[[0, -HALF_W, 0], [PANEL * NP, -HALF_W, 0], [PANEL * NP, HALF_W, 0], [0, HALF_W, 0]],
           distribution="uniform", values={"fz": -Q_DECK})
    w = lambda off, P: {"offset": off, "load": P / 2, "contact": [0.4, 0.4]}
    tandems = [B._obj("vehicles", "Vehicle", name=f"TS {k + 1}", axles=[{"position": 0.6, "wheels": [w(1.0, P), w(-1.0, P)]}, {"position": -0.6, "wheels": [w(1.0, P), w(-1.0, P)]}])
               for k, P in enumerate(TS)]
    lm = B._obj("traffic_load_models", "TrafficLoadModel", name="Load Model 1", remaining_udl=Q_REM, lanes=[{"vehicle": v, "udl": u} for v, u in zip(tandems, UDL)])
    wheel = B.loadcase("100 kN at x = 12 m, y = -3 m")
    B._obj("free_loads", "FreePointLoad", loadcase=wheel, load_plane=lp, position=[2 * PANEL, -3.0, 0.0], values={"fz": -1.0e5})
    g_perm = B.case("self weight and deck", {perm: 1.0})
    B.task("linear_static", [g_perm, B.case("100 kN at x = 12 m, y = -3 m", {wheel: 1.0})], name="permanent")
    t_case = B.case("Load Model 1", {})
    B.task("traffic", [t_case], name="traffic", carriageways=[cw], load_model=lm, spacing=[1.0, 0.5], quantities=["beam_force"])
    states = {}
    for jn in joints:
        kind, i, ext = JOINTS[jn]["traffic"]
        el = M[(0, kind, i)]
        c = B.case(f"traffic governing {jn}", {})
        next(x for x in B.calc["analysis_cases"] if x["id"] == c)["extensions"] = {"osmf_solver": {"traffic_state": {
            "case": t_case, "quantity": "beam_force", "element": el, "position": -1, "component": "n", "extreme": ext}}}
        states[jn] = c
    B.uses_extension = True
    B.task("linear_static", list(states.values()), name="governing traffic placements")
    locals_ = {}
    for jn in joints:
        J = JOINTS[jn]
        i = J["i"]
        origin = (PANEL * i, 0.0)
        webs = []
        for name, kind, k, top in J["webs"]:
            el = M[(0, kind, k)]
            ends = B.elements[[e["id"] for e in B.elements].index(el)]["nodes"]
            other = ends[1] if ends[0] == N[(0, "B", i)] else ends[0]
            X = np.array(B.nodes["position"][B.nodes["id"].index(other)])
            d = np.array([X[0] - origin[0], X[2]])
            webs.append((name, d / np.linalg.norm(d), MEMBERS[kind][0]))
        geo = joint_geometry(webs, MEMBERS["chord"][0])
        thick = {name: MEMBERS[kind][1] for name, kind, k, top in J["webs"]}
        thick.update({"chord left": MEMBERS["chord"][1], "chord right": MEMBERS["chord"][1]})
        S = Builder(f"truss-bridge-60m-joint-{jn}")
        S.mat = S.material(E, NU, density=RHO, name="S235", category="steel")
        ids, xy, cuts, els = build_joint(S, origin, -HALF_W, geo, thick, h_mesh)
        near = [nd for nd, p in zip(ids, xy) if abs(p[0]) <= 0.15 + 1e-9 and abs(p[1]) <= MEMBERS["chord"][0] / 2 + 1e-9]
        jnode = N[(0, "B", i)]
        loads = [{"nodes": near, "beam": e, "node": jnode, "factor": 0.5} for e in [cross[i][0]] + brace.get(jnode, [])]
        sw = S.loadcase("self weight of the plates", category="permanent", self_weight_factor=1.0)
        c_perm, c_tr = S.case("permanent", {sw: 1.0}), S.case("traffic, governing placement", {})
        held = cuts["chord left"]
        loaded = [n for k, v in cuts.items() if k != "chord left" for n in v]
        S.task("linear_static", [c_perm, c_tr], name=f"joint {jn}",
               solver={"submodel": {"nodes": held, "force_nodes": loaded, "force_factor": 0.5, "driving": {c_perm: g_perm, c_tr: states[jn]},
                                    "tolerance": 0.4, "loads": loads}})
        B.attach(S)
        locals_[jn] = (S, geo, cuts, origin, J, els)
    run = Run(B)
    return run, B, N, M, cross, locals_


def truss_bridge_project():
    run, B, N, M, cross, locals_ = truss_bridge()
    truss_bridge_project.keep = dict(run=run, B=B, N=N, M=M, cross=cross, locals_=locals_)   # for the figures
    name = "Truss bridge 60 m: Beam model with two joints as plate submodels"
    out = []
    caseidx = {cr.case_id: k for k, cr in enumerate(run.cases)}
    by_name = {}
    for k, cr in enumerate(run.cases):
        by_name.setdefault(cr.attrs.get("label"), []).append(k)
    # global: weight
    k_perm = by_name["self weight and deck"][0]
    weight = 0.0
    for e in B.elements:
        X = [np.array(B.nodes["position"][B.nodes["id"].index(n)]) for n in e["nodes"]]
        prop = next(p for p in B.structural["beam_properties"] if p["id"] == e["property"])
        sec = next(s for s in B.structural["sections"] if s["id"] == prop["section_i"])
        A = sec["properties"]["area"] if sec["definition"] == "explicit" else 2 * sec["shape"]["b"] * sec["shape"]["t_f"] + (sec["shape"]["h"] - 2 * sec["shape"]["t_f"]) * sec["shape"]["t_w"]
        weight += RHO * G * A * np.linalg.norm(X[1] - X[0])
    total = weight + Q_DECK * PANEL * NP * 2 * HALF_W
    out.append(result(name, "permanent: sum of the vertical reactions", run.reaction_sum(k_perm)[2], total, "N", "self weight of all members and 3 kN/m2 on 60 x 8 m", tol=1e-6))
    # a load of 100 kN on the second cross girder: the vertical shear through panel 2 of both trusses
    k_w = by_name["100 kN at x = 12 m, y = -3 m"][0]
    q = run.cases[k_w].quantities["beam_force"]
    comps = q["components"].split()
    Vsum, Vdiag = 0.0, 0.0
    for side in (0, 1):
        for kind, k in (("chord", 1), ("top", 1), ("diagonal", 1)):
            el = M[(side, kind, k)]
            e = B.elements[[x["id"] for x in B.elements].index(el)]
            ex, ey = np.array(e["x_axis"]), np.array(e["y_axis"])
            v = np.asarray(q["values"])[q["rows"].index(el)]
            mid = v[v.shape[0] // 2]
            F = mid[comps.index("n")] * ex + mid[comps.index("vy")] * ey + mid[comps.index("vz")] * np.cross(ex, ey)
            Vsum += F[2]
            if kind == "diagonal":
                Vdiag += F[2]
    R_A = 1.0e5 * (PANEL * NP - 2 * PANEL) / (PANEL * NP)
    out.append(result(name, "100 kN on cross girder 2: vertical shear through panel 2, both trusses (chords and diagonals)", -Vsum, R_A, "N",
                      "statics: the reaction at x = 0 of a simply supported span of 60 m", tol=1e-4))
    out.append(result(name, "100 kN on cross girder 2: share of that shear carried by the diagonals (comparison)", -Vdiag / R_A, 1.0, "-",
                      "a pin-jointed truss carries all shear in its diagonals",
                      note="With riveted (rigid) joints the chords carry a few per cent of the shear by bending (frame action).", tol=0.05))
    # traffic: diagonal of panel 2 against the hand calculation
    k_tr = by_name["Load Model 1"][0]
    q = run.cases[k_tr].quantities["beam_force"]
    el = M[(0, "diagonal", 1)]
    nmax = np.asarray(q["values"])[q["rows"].index(el), -1, q["components"].split().index("n"), 0]
    out.append(result(name, "Load Model 1: largest tension in the diagonal of panel 2", nmax, hand_diagonal_traffic(), "N",
                      "comparison: influence line of the panel shear of a pin-jointed truss, lever rule across",
                      note="A comparison, not a validation: the joints are rigid, so the chords take a few per cent of the shear (see the line above), and the cross girders, the bracing and the verticals spread a load across the bridge a little more evenly than the lever rule.", tol=0.08))
    for jn, (S, geo, cuts, origin, J, els) in locals_.items():
        kloc = [k for k, cr in enumerate(run.cases) if cr.attrs.get("analysis_model") == S.am["id"]]
        drivers = [by_name["self weight and deck"][0], by_name[f"traffic governing {jn}"][0]]
        for kl, kg, tag in zip(kloc, drivers, ("permanent", "traffic")):
            res = _strip_forces(run, S, {"chord left": cuts["chord left"]}, geo, origin, kl)
            members = [(sname, kind, k) for sname, kind, k, top in J["webs"]] + [("chord left", "chord", J["chord"][0]), ("chord right", "chord", J["chord"][1])]
            scale = max(abs(_global_section(run, M[(0, kind, k)], 0.5, kg)[0]) for sname, kind, k in members)
            for sname, kind, k in members:
                el = M[(0, kind, k)]
                e = B.elements[[x["id"] for x in B.elements].index(el)]
                Xi = np.array(B.nodes["position"][B.nodes["id"].index(e["nodes"][0])])
                Xj = np.array(B.nodes["position"][B.nodes["id"].index(e["nodes"][1])])
                L = np.linalg.norm(Xj - Xi)
                at_i = np.allclose(Xi, [origin[0], -HALF_W, origin[1]])
                poly, d, h, s1 = geo["strips"][sname]
                if sname == "chord left":
                    Ng, Vg, Mg = _global_section(run, el, s1 / L if at_i else 1 - s1 / L, kg)
                    Nl, Vl, Ml = (2 * v for v in res[sname])
                    out += [result(name, f"{jn} {tag}: held cut of the chord: axial force, difference / largest member force", (Nl - Ng) / scale, 0.0, "-", "equilibrium of the joint: the other cuts carry the section forces of the Beams", tol=0.005),
                            result(name, f"{jn} {tag}: held cut of the chord: shear force, difference / largest member force", (abs(Vl) - abs(Vg)) / scale, 0.0, "-", "equilibrium of the joint", tol=0.01)]
                # membrane force along the member halfway between the gusset and the cut, against the Beam
                smid = 0.5 * (geo["starts"].get(sname, 0.0) + 0.6 + s1) if sname in geo["starts"] else s1 - 0.75 * h
                Ng, Vg, Mg = _global_section(run, el, smid / L if at_i else 1 - smid / L, kg)
                Np, Mp = _membrane_along(run, S, els, origin, d, h, smid, kl)
                out.append(result(name, f"{jn} {tag}: {sname}: axial force of the plate strip x 2 against the Beam, difference / largest member force", (2 * Np - Ng) / scale, 0.0, "-",
                                  "Saint-Venant: between the gusset and the cut the plate carries the force of the Beam", tol=0.02))
    return out


BENCHMARKS = [truss_bridge_project]
