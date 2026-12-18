"""Benchmarks for influence lines and surfaces and for traffic by influence surfaces (traffic.md)."""
from __future__ import annotations

import numpy as np

from osmf_solver.builder import Builder

from .common import Run, result

PLANE = {"y": "fixed", "xx": "fixed", "zz": "fixed"}
E = 3.0e10


def _plane(B, distribution="two_way", angle=None, z=0.0):
    return B._obj("load_planes", "LoadPlane", name="deck", points=[[0, 0, z], [1, 0, z], [0, 1, z]], depth=0.5, distribution=distribution, angle=angle)


def _line(B, prop, L, nel, y=0.0, x0=0.0):
    ns = [B.node(x0 + L * i / nel, y, 0) for i in range(nel + 1)]
    return ns, [B.element("beam2", [ns[i], ns[i + 1]], prop) for i in range(nel)]


def _row(q, uid):
    return q["rows"].index(uid)


def influence_lines():
    """Influence lines of a simply supported beam and of a beam over two spans; lever rule between two girders."""
    out = []
    L, nel = 10.0, 10
    name = "Influence lines of beams"
    B = Builder("traffic-influence-beam", global_restraints=PLANE)
    prop = B.beam_property(B.material(E, 0.2), B.section(area=0.5, i_y=0.05, i_z=0.05, i_t=0.05), element_type="beam_no_shear")
    ns, els = _line(B, prop, L, nel)
    B.support(ns[0], ("x", "z"))
    B.support(ns[-1], ("z",))
    lp = _plane(B)
    B.task("influence", [B.case("unit load", {})], load_plane=lp, load_points={"line": {"points": [[0, 0, 0], [L, 0, 0]], "spacing": 0.5}},
           quantities=["beam_force", "node_reaction", "node_displacement"])
    r = Run(B)
    cr = r.case()
    q = cr.quantities["beam_force"]
    my = q["components"].split().index("my")
    vz = q["components"].split().index("vz")
    xs = cr.load_points[:, 0]
    mid = np.abs(q["values"][:, _row(q, els[4]), -1, my])           # end of element 5: x = 5
    ref = np.where(xs <= L / 2, xs / 2, (L - xs) / 2)
    out.append(result(name, "simply supported: moment at midspan, largest error over 21 load points / (L/4)", 1 + np.abs(mid - ref).max() / (L / 4), 1.0, "-",
                      "a (L - x) / L", tol=1e-9))
    quarter = np.abs(q["values"][:, _row(q, els[2]), 2, vz])          # middle of element 3: x = 2.5
    ref = np.where(xs < 2.5, xs / L, 1 - xs / L)
    out.append(result(name, "simply supported: shear at x = L/4, largest error over the load points", 1 + np.abs(quarter - ref)[np.abs(xs - 2.5) > 1e-9].max(), 1.0, "-",
                      "x / L left of the section, 1 - x / L right of it", tol=1e-9))
    qr = cr.quantities["node_reaction"]
    ra = qr["values"][:, _row(qr, ns[0]), 2]
    out.append(result(name, "simply supported: reaction at the left support, largest error", 1 + np.abs(np.abs(ra) - (1 - xs / L)).max(), 1.0, "-", "1 - x / L", tol=1e-9))
    qd = cr.quantities["node_displacement"]
    k5, k3 = int(np.argmin(np.abs(xs - 5))), int(np.argmin(np.abs(xs - 3)))
    d53 = qd["values"][k3, _row(qd, ns[5]), 2]
    d35 = qd["values"][k5, _row(qd, ns[3]), 2]
    out.append(result(name, "Maxwell: deflection at 5 by a load at 3 / deflection at 3 by a load at 5", d53 / d35, 1.0, "-", "reciprocity", tol=1e-9))
    # two spans
    B = Builder("traffic-influence-two-spans", global_restraints=PLANE)
    prop = B.beam_property(B.material(E, 0.2), B.section(area=0.5, i_y=0.05, i_z=0.05, i_t=0.05), element_type="beam_no_shear")
    ns, els = _line(B, prop, 2 * L, 2 * nel)
    B.support(ns[0], ("x", "z"))
    B.support(ns[nel], ("z",))
    B.support(ns[-1], ("z",))
    lp = _plane(B)
    B.task("influence", [B.case("unit load", {})], load_plane=lp, load_points={"line": {"points": [[0, 0, 0], [2 * L, 0, 0]], "spacing": 0.25}})
    r = Run(B)
    cr = r.case()
    q = cr.quantities["beam_force"]
    xs = cr.load_points[:, 0]
    mb = np.abs(q["values"][:, _row(q, els[nel - 1]), -1, my])
    a = np.where(xs <= L, xs, 2 * L - xs)
    ref = a * (L * L - a * a) / (4 * L * L)
    out.append(result(name, "two spans: moment over the middle support, largest error / largest value", 1 + np.abs(mb - ref).max() / ref.max(), 1.0, "-",
                      "a (L^2 - a^2) / (4 L^2)", "81 load points", tol=1e-9))
    # two girders 4 m apart, the load spans across (single, 90 degrees)
    B = Builder("traffic-influence-lever", global_restraints={"y": "fixed", "zz": "fixed"})
    prop = B.beam_property(B.material(E, 0.2), B.section(area=0.5, i_y=0.05, i_z=0.05, i_t=0.05), element_type="beam_no_shear")
    girders = []
    for y in (0.0, 4.0):
        ns, els = _line(B, prop, L, nel, y=y)
        B.support(ns[0], ("x", "z", "xx"))
        B.support(ns[-1], ("z", "xx"))
        girders.append(els)
    lp = _plane(B, "single", angle=90.0)
    B.task("influence", [B.case("unit load", {})], load_plane=lp, load_points={"points": [[5.0, 1.0, 0.0], [5.0, 4.0, 0.0], [5.0, 5.0, 0.0], [5.0, 2.0, 3.0]]})
    r = Run(B)
    cr = r.case()
    q = cr.quantities["beam_force"]
    m = [np.abs(q["values"][:, _row(q, g[4]), -1, my]) for g in girders]
    out += [result(name, "two girders, load at a quarter between them: moment in the near girder", m[0][0], 0.75 * L / 4, "N.m/N", "lever rule", tol=1e-9),
            result(name, "the same: moment in the far girder", m[1][0], 0.25 * L / 4, "N.m/N", "lever rule", tol=1e-9),
            result(name, "load on a girder: all to that girder", m[1][1], L / 4, "N.m/N", "", tol=1e-9),
            result(name, "load points with values (one beside the girders, one above the plane)", float(len(cr.load_points)), 4.0, "-", "", tol=0)]
    return out


def _tandem(B, axle, name):
    w = lambda off: {"offset": off, "load": axle / 2, "contact": [0.4, 0.4]}
    return B._obj("vehicles", "Vehicle", name=name, axles=[{"position": 0.6, "wheels": [w(1.0), w(-1.0)]}, {"position": -0.6, "wheels": [w(1.0), w(-1.0)]}])


def _traffic(B, cw, model, quantities=("beam_force",), spacing=(1.0, 0.5)):
    B.task("traffic", [B.case("traffic", {})], carriageways=cw, load_model=model, spacing=list(spacing), quantities=list(quantities))


def _extreme(r, el, pos, comp="my", n=0):
    q = r.case(n).quantities["beam_force"]
    v = q["values"][_row(q, el), pos, q["components"].split().index(comp)]
    g = q["governing"][_row(q, el), pos, q["components"].split().index(comp)]
    return v, g


def traffic_one_lane():
    """One notional lane on a single girder: tandem and uniform load of Load Model 1 on one and on two spans."""
    import json
    out = []
    name = "Traffic on one lane (Load Model 1, lane 1)"
    P, q, d = 300e3, 9e3 * 3.0, 1.2
    for spans, L in ((1, 20.0), (2, 10.0)):
        B = Builder(f"traffic-one-lane-{spans}", global_restraints=PLANE)
        prop = B.beam_property(B.material(E, 0.2), B.section(area=0.5, i_y=0.05, i_z=0.05, i_t=0.05), element_type="beam_no_shear")
        nel = 20
        ns, els = _line(B, prop, spans * L, spans * nel)
        B.support(ns[0], ("x", "z"))
        for k in range(1, spans + 1):
            B.support(ns[k * nel], ("z",))
        lp = _plane(B)
        cw = B._obj("carriageways", "Carriageway", name="deck", load_plane=lp, axis=[[0, 0, 0], [spans * L, 0, 0]], width=3.0)
        ts = _tandem(B, P, "TS 300 kN")
        lm = B._obj("traffic_load_models", "TrafficLoadModel", name="LM1", lanes=[{"vehicle": ts, "udl": 9e3}], remaining_udl=2.5e3)
        _traffic(B, [cw], lm, spacing=(0.5, 0.5))
        r = Run(B)
        if spans == 1:
            (mx, mn), g = _extreme(r, els[nel // 2 - 1], -1)
            sag = min(mx, mn)                       # sagging is negative in beam_force
            out.append(result(name, "one span: largest sagging moment at midspan", -sag, q * L * L / 8 + P * (L - d) / 2, "N.m", "q L^2 / 8 + P (L - d) / 2", tol=1e-9))
            out.append(result(name, "one span: smallest moment at midspan (nothing on the bridge)", max(mx, mn), 0.0, "N.m", "", tol=1e-6))
            conf = json.loads(r.case().configurations[int(g[int(np.argmin([mx, mn]))])])
            out.append(result(name, "one span: governing placement has lane 1 at offset 0 with one Vehicle", float(len(conf["lanes"]) == 1 and conf["lanes"][0]["offset"] == 0 and len(conf["vehicles"]) == 1), 1.0, "-", "", tol=0))
            x = conf["vehicles"][0]["position"][0]
            out.append(result(name, "one span: the governing tandem has its axles on both sides of midspan", float(abs(x - 10) <= 0.6 + 1e-9), 1.0, "-", "", tol=0))
        else:
            xs = np.linspace(0, 2 * L, 8001)
            a = np.where(xs <= L, xs, 2 * L - xs)
            il = a * (L * L - a * a) / (4 * L * L)                   # hogging moment over the pier
            ref_ts = max(P * (np.interp(x0 + 0.6, xs, il) + np.interp(x0 - 0.6, xs, il)) for x0 in xs)
            (mx, mn), g = _extreme(r, els[nel - 1], -1)
            out.append(result(name, "two spans: largest hogging moment over the pier", max(mx, mn), q * L * L / 8 + ref_ts, "N.m",
                              "q L^2 / 8 on both spans + the tandem on the analytic influence line", "grid 0.5 m, linear between the load points", tol=0.005))
            # sagging at 0.4 L of span 1: load on span 1 only
            xa = 0.4 * L
            ils = np.where(xs <= L, np.where(xs <= xa, xs * (L - xa) / L, xa * (L - xs) / L), 0.0) - il * xa / L
            ref = q * float((np.maximum(ils, 0)[1:] + np.maximum(ils, 0)[:-1]).sum() / 2 * (xs[1] - xs[0])) + max(
                P * (np.interp(x0 + 0.6, xs, ils) + np.interp(x0 - 0.6, xs, ils)) for x0 in xs)
            (mx, mn), g = _extreme(r, els[int(0.4 * nel) - 1], -1)
            out.append(result(name, "two spans: largest sagging moment at 0.4 L, uniform load on the unfavourable span only", -min(mx, mn), ref, "N.m",
                              "analytic influence line, positive part", "0.5 % low: the influence line is taken linear between load points 0.5 m apart", tol=0.01))
    return out


def traffic_lanes():
    """Lane positions and numbering across a deck on two edge girders (lever rule), and a single axle anywhere."""
    import json
    out = []
    name = "Traffic: lanes across the deck"
    L, nel, d = 20.0, 20, 1.2
    TS, UDL = (300e3, 200e3, 100e3), (9e3, 2.5e3, 2.5e3)

    def build(tag, W, lanes=None, anywhere=False):
        B = Builder(f"traffic-lanes-{tag}", global_restraints={"y": "fixed", "zz": "fixed"})
        prop = B.beam_property(B.material(E, 0.2), B.section(area=0.5, i_y=0.05, i_z=0.05, i_t=0.05), element_type="beam_no_shear")
        girders = []
        for y in (-W / 2, W / 2):
            ns, els = _line(B, prop, L, nel, y=y)
            B.support(ns[0], ("x", "z", "xx"))
            B.support(ns[-1], ("z", "xx"))
            girders.append(els)
        lp = _plane(B, "single", angle=90.0)
        keys = {"lanes": lanes} if lanes else {}
        cw = B._obj("carriageways", "Carriageway", name="deck", load_plane=lp, axis=[[0, 0, 0], [L, 0, 0]], width=W, **keys)
        if anywhere:
            axle = B._obj("vehicles", "Vehicle", name="LM2 axle", axles=[{"position": 0.0, "wheels": [{"offset": 1.0, "load": 200e3}, {"offset": -1.0, "load": 200e3}]}])
            lm = B._obj("traffic_load_models", "TrafficLoadModel", name="LM2", placement="anywhere", vehicle=axle)
        else:
            lm = B._obj("traffic_load_models", "TrafficLoadModel", name="LM1", remaining_udl=2.5e3,
                        lanes=[{"vehicle": _tandem(B, p, f"TS {k + 1}"), "udl": u} for k, (p, u) in enumerate(zip(TS, UDL))])
        _traffic(B, [cw], lm)
        r = Run(B)
        (mx, mn), g = _extreme(r, girders[1][nel // 2 - 1], -1)          # the girder at the left edge, t = +W/2
        k = int(np.argmin([mx, mn]))
        return -min(mx, mn), json.loads(r.case().configurations[int(g[k])])

    def hand(W, lanes, rem):                 # lanes: (centre, width, number); rem: (t0, t1) strips of remaining area
        eta = lambda t: (t + W / 2) / W
        m = 0.0
        for tc, w, k in lanes:
            m += UDL[k - 1] * w * eta(tc) * L * L / 8
            m += TS[k - 1] / 2 * (eta(tc + 1) + eta(tc - 1)) * (L - d) / 2
        for t0, t1 in rem:
            m += 2.5e3 * (t1 - t0) * eta((t0 + t1) / 2) * L * L / 8
        return m
    # notional lanes on 10 m: three lanes of 3 m against the loaded girder, 1 m remaining at the far side
    v, conf = build("notional", 10.0)
    out.append(result(name, "10 m wide, three notional lanes: moment in the edge girder", v, hand(10.0, [(3.5, 3, 1), (0.5, 3, 2), (-2.5, 3, 3)], [(-5, -4)]), "N.m",
                      "lever rule across, lanes 1, 2, 3 from the girder outwards", tol=1e-9))
    got = [(ln["number"], ln["offset"]) for ln in conf["lanes"]]
    out.append(result(name, "the governing placement: lane 1 at 3.5, lane 2 at 0.5, lane 3 at -2.5", float(got == [(1, 3.5), (2, 0.5), (3, -2.5)]), 1.0, "-", "", tol=0))
    # a width that is not a multiple of the step: 10.2 m
    v, conf = build("notional-odd", 10.2)
    out.append(result(name, "10.2 m wide: lanes still against the loaded edge", v, hand(10.2, [(3.6, 3, 1), (0.6, 3, 2), (-2.4, 3, 3)], [(-5.1, -3.9)]), "N.m",
                      "lever rule across", tol=1e-9))
    # physical lanes: two marked lanes of 3.5 m on 8 m, a shoulder of 1 m at the loaded side
    v, conf = build("marked", 8.0, lanes=[{"offset": 1.25, "width": 3.5}, {"offset": -2.25, "width": 3.5}])
    out.append(result(name, "marked lanes: lane 1 is the lane nearest to the girder", v, hand(8.0, [(1.25, 3.5, 1), (-2.25, 3.5, 2)], [(3.0, 4.0)]), "N.m",
                      "lever rule across; the shoulder carries the remaining load", tol=1e-9))
    # a single axle anywhere: one wheel on the girder
    v, conf = build("anywhere", 10.0, anywhere=True)
    out.append(result(name, "single axle of 400 kN anywhere: moment in the edge girder", v, 200e3 * (1.0 + 0.8) * L / 4, "N.m", "wheels on the girder and 2 m from it", tol=1e-9))
    out.append(result(name, "its governing position: at midspan, centre 1 m from the girder", float(conf["vehicles"][0]["position"][:2] == [10.0, 4.0]), 1.0, "-", "", tol=0))
    return out


def influence_surface():
    """Influence surface of a simply supported square plate of Shells, on the grid of a Carriageway; quad4 and tri6."""
    from .shells import _plate_mesh
    out = []
    Es, nu, a, t = 3.0e10, 0.2, 8.0, 0.3
    D = Es * t ** 3 / (12 * (1 - nu ** 2))
    name = "Influence surface of a plate"
    for shp, n in (("quad4", 16), ("tri6", 8)):
        B = Builder(f"traffic-influence-plate-{shp}")
        prop = B.shell_property(B.material(Es, nu), t)
        N, m = _plate_mesh(B, prop, shp, n, a)
        for (i, j), nid in N.items():
            sup = set()
            if i in (0, m) or j in (0, m):
                sup.add("z")
            if i in (0, m):
                sup.add("xx")
            if j in (0, m):
                sup.add("yy")
            if (i, j) == (0, 0):
                sup.update(("x", "y"))
            if (i, j) == (m, 0):
                sup.add("y")
            if sup:
                B.support(nid, sorted(sup))
        lp = _plane(B)
        cw = B._obj("carriageways", "Carriageway", name="deck", load_plane=lp, axis=[[0, a / 2, 0], [a, a / 2, 0]], width=a)
        B.task("influence", [B.case("unit load", {})], load_plane=lp, load_points={"carriageways": {"carriageways": [cw], "spacing": [1.0, 1.0]}},
               quantities=["node_displacement", "node_reaction"])
        r = Run(B)
        cr = r.case()
        P = cr.load_points
        qd, qr = cr.quantities["node_displacement"], cr.quantities["node_reaction"]
        centre = N[(m // 2, m // 2)]
        kc = int(np.argmin(np.linalg.norm(P - [a / 2, a / 2, 0], axis=1)))
        out.append(result(name, f"{shp}: load points on the grid of 1 m", float(len(P)), 81.0, "-", "9 x 9", tol=0))
        out.append(result(name, f"{shp}: deflection at the centre by a load at the centre", -qd["values"][kc, _row(qd, centre), 2], 0.01160 * a * a / D, "m/N",
                          "Timoshenko & Woinowsky-Krieger, 0.01160 P a^2 / D", "thin-plate value; the plate is a / 27 thick", tol=0.03))
        tot = qr["values"][:, :, 2].sum(axis=1)
        inside = [k for k in range(len(P)) if 0 < P[k, 0] < a and 0 < P[k, 1] < a]
        out.append(result(name, f"{shp}: sum of the reactions for every load point inside the edge, largest error", 1 + np.abs(np.abs(tot[inside]) - 1).max(), 1.0, "-", "equilibrium", tol=1e-9))
        ka = int(np.argmin(np.linalg.norm(P - [2.0, 3.0, 0], axis=1)))
        kb = int(np.argmin(np.linalg.norm(P - [5.0, 6.0, 0], axis=1)))
        na = N[(int(2.0 / a * m), int(3.0 / a * m))]
        nb = N[(int(5.0 / a * m), int(6.0 / a * m))]
        out.append(result(name, f"{shp}: Maxwell, deflection at A by a load at B / at B by a load at A", qd["values"][kb, _row(qd, na), 2] / qd["values"][ka, _row(qd, nb), 2], 1.0, "-",
                          "reciprocity", tol=1e-9))
    return out


def combinations():
    """Combinations with factor ranges and `either`, an Envelope, and traffic as a term, on a beam over two spans."""
    import json
    out = []
    name = "Combinations and Envelopes"
    L, nel = 10.0, 10
    B = Builder("traffic-combinations", global_restraints=PLANE)
    prop = B.beam_property(B.material(E, 0.2), B.section(area=0.5, i_y=0.05, i_z=0.05, i_t=0.05), element_type="beam_no_shear")
    ns, els = _line(B, prop, 2 * L, 2 * nel)
    B.support(ns[0], ("x", "z"))
    B.support(ns[nel], ("z",))
    B.support(ns[-1], ("z",))
    g, q1, q2 = 20e3, 10e3, 10e3
    lcs = [B.loadcase(n) for n in ("permanent", "variable span 1", "variable span 2")]
    for k, e in enumerate(els):
        B.load("BeamLineLoad", lcs[0], beam=e, coordinate_system="global", values_start={"fz": -g})
        B.load("BeamLineLoad", lcs[1 if k < nel else 2], beam=e, coordinate_system="global", values_start={"fz": -(q1 if k < nel else q2)})
    cs = [B.case(n, {lc: 1.0}) for n, lc in zip(("G", "Q1", "Q2"), lcs)]
    B.task("linear_static", cs)
    lp = _plane(B)
    cw = B._obj("carriageways", "Carriageway", name="deck", load_plane=lp, axis=[[0, 0, 0], [2 * L, 0, 0]], width=3.0)
    lm = B._obj("traffic_load_models", "TrafficLoadModel", name="UDL", lanes=[{"udl": 9e3}])
    tc = B.case("traffic", {})
    B.task("traffic", [tc], carriageways=[cw], load_model=lm, spacing=[0.5, 0.5])
    comb = B._obj("combinations", "Combination", store=B.calc, name="G with Q1 and/or Q2",
                  terms=[{"case": cs[0], "factor": [0.9, 1.35]}, {"case": cs[1], "factor": [0, 1.5]}, {"case": cs[2], "factor": [0, 1.5]}])
    comb2 = B._obj("combinations", "Combination", store=B.calc, name="G with Q1 or Q2",
                   terms=[{"case": cs[0], "factor": 1.35}, {"either": [{"case": cs[1], "factor": 1.5}, {"case": cs[2], "factor": 1.5}]}])
    comb3 = B._obj("combinations", "Combination", store=B.calc, name="G with traffic", terms=[{"case": cs[0], "factor": 1.2}, {"case": tc, "factor": 1.5}])
    plain = B._obj("combinations", "Combination", store=B.calc, name="G + Q1 + Q2", terms=[{"case": c, "factor": 1.0} for c in cs])
    env = B._obj("envelopes", "Envelope", store=B.calc, name="all", members=[{"case": cs[0]}, {"combination": plain}, {"combination": comb}])
    r = Run(B)
    my = 4
    span = els[int(0.4 * nel) - 1]            # ends at x = 0.4 L of span 1
    pier = els[nel - 1]

    def at(res, el, side):
        qq = res["quantities"]["beam_force"]
        k = _row(qq, el)
        return qq["values"][k, -1, my, side], json.loads(res["configurations"][int(qq["governing"][k, -1, my, side])])
    # hand values (hogging positive): uniform load on one span of two: pier w L^2 / 16; on both: w L^2 / 8
    x = 0.4 * L
    sag = lambda w_own, w_other: (w_own * x * (L - x) / 2 - (w_own + w_other) * L * L / 16 * x / L)     # sagging at 0.4 L of span 1
    e1 = r.envelopes[comb]
    v, conf = at(e1, pier, 0)
    out.append(result(name, "factor ranges: largest hogging moment over the pier", v, (1.35 * g + 1.5 * q1) * L * L / 8, "N.m", "1.35 G + 1.5 Q1 + 1.5 Q2", tol=1e-9))
    fac = {t["case"]: t["factor"] for t in conf["terms"]}
    out.append(result(name, "its governing factors are 1.35, 1.5 and 1.5", float([fac[c] for c in cs] == [1.35, 1.5, 1.5]), 1.0, "-", "", tol=0))
    v, conf = at(e1, span, 1)
    fac = {t["case"]: t["factor"] for t in conf["terms"]}
    ref = max(f * (sag(g, g)) + 1.5 * sag(q1, 0.0) for f in (0.9, 1.35))
    out.append(result(name, "factor ranges: largest sagging moment at 0.4 L (G 1.35, Q1 1.5, Q2 absent)", -v, ref, "N.m", "superposition by hand", tol=1e-9))
    out.append(result(name, "its governing factors are 1.35, 1.5 and 0", float([fac[c] for c in cs] == [1.35, 1.5, 0.0]), 1.0, "-", "", tol=0))
    e2 = r.envelopes[comb2]
    v, conf = at(e2, pier, 0)
    out.append(result(name, "either Q1 or Q2: hogging moment over the pier", v, 1.35 * g * L * L / 8 + 1.5 * q1 * L * L / 16, "N.m", "one span loaded", tol=1e-9))
    e3 = r.envelopes[comb3]
    v, _ = at(e3, pier, 0)
    out.append(result(name, "traffic as a term: hogging over the pier", v, 1.2 * g * L * L / 8 + 1.5 * 27e3 * L * L / 8, "N.m", "traffic takes its maximum", "influence line linear between load points 0.5 m apart", tol=0.005))
    v, _ = at(e3, pier, 1)
    out.append(result(name, "traffic as a term: smallest hogging over the pier", v, 1.2 * g * L * L / 8, "N.m", "traffic takes its minimum, zero", tol=1e-9))
    ee = r.envelopes[env]
    v, conf = at(ee, pier, 0)
    out.append(result(name, "Envelope of G, G + Q1 + Q2 and the first Combination: hogging over the pier", v, (1.35 * g + 1.5 * q1) * L * L / 8, "N.m", "the Combination governs", tol=1e-9))
    out.append(result(name, "its governing row names the factors of the Combination", float("terms" in conf and len(conf["terms"]) == 3), 1.0, "-", "", tol=0))
    v, conf = at(ee, pier, 1)
    out.append(result(name, "Envelope: smallest hogging over the pier", v, 0.9 * g * L * L / 8, "N.m", "0.9 G alone", tol=1e-9))
    out.append(result(name, "the plain sum is not stored on its own", float(plain not in r.envelopes), 1.0, "-", "calculations.md 4.2", tol=0))
    return out


def free_loads():
    """Free Loads of a Loadcase on a Load Plane: point, line and area loads on girders and on a plate."""
    from .shells import _plate_mesh
    out = []
    name = "Free Loads on a Load Plane"
    L, nel = 10.0, 20
    B = Builder("traffic-free-loads-girders", global_restraints={"y": "fixed", "zz": "fixed"})
    prop = B.beam_property(B.material(E, 0.2), B.section(area=0.5, i_y=0.05, i_z=0.05, i_t=0.05), element_type="beam_no_shear")
    girders = []
    for y in (0.0, 4.0):
        ns, els = _line(B, prop, L, nel, y=y)
        B.support(ns[0], ("x", "z", "xx"))
        B.support(ns[-1], ("z", "xx"))
        girders.append(els)
    lp = _plane(B, "single", angle=90.0)
    lcs = [B.loadcase(n) for n in ("point", "line", "area", "field")]
    free = lambda typ, lc, **k: B._obj("free_loads", typ, loadcase=lc, load_plane=lp, **k)
    free("FreePointLoad", lcs[0], position=[5.0, 1.0, 0.2], values={"fz": -100e3})
    free("FreeLineLoad", lcs[1], points=[{"point": [0, 1, 0], "values": {"fz": -10e3}}, {"point": [L, 1, 0], "values": {"fz": -10e3}}])
    free("FreeAreaLoad", lcs[2], polygon=[[0, 0, 0], [L, 0, 0], [L, 4, 0], [0, 4, 0]], distribution="uniform", values={"fz": -5e3})
    free("FreeAreaLoad", lcs[3], polygon=[[0, 0, 0], [L, 0, 0], [L, 4, 0], [0, 4, 0]], distribution="field",
         field=[{"point": [0, 0, 0], "values": {"fz": 0.0}}, {"point": [L, 0, 0], "values": {"fz": 0.0}}, {"point": [0, 4, 0], "values": {"fz": -6e3}}])
    B.task("linear_static", [B.case(n, {lc: 1.0}) for n, lc in zip(("point", "line", "area", "field"), lcs)])
    r = Run(B)
    my = 4

    def mid(n, g):
        q = r.case(n).quantities["beam_force"]
        return abs(q["values"][_row(q, girders[g][nel // 2 - 1]), -1, my])
    out += [result(name, "point load a quarter between two girders: moment in the near girder", mid(0, 0), 0.75 * 100e3 * L / 4, "N.m", "lever rule", tol=1e-9),
            result(name, "the same: moment in the far girder", mid(0, 1), 0.25 * 100e3 * L / 4, "N.m", "lever rule", tol=1e-9),
            result(name, "line load along the span: moment in the near girder", mid(1, 0), 0.75 * 10e3 * L * L / 8, "N.m", "0.75 q L^2 / 8", "the line is 40 point loads", tol=0.002),
            result(name, "line load: sum of the reactions", abs(r.reaction_sum(1)[2]), 10e3 * L, "N", "equilibrium", tol=1e-9),
            result(name, "area load between the girders: moment in each girder", mid(2, 0), 5e3 * 2.0 * L * L / 8, "N.m", "half the width each", "cells of 0.25 m", tol=0.002),
            result(name, "area load: sum of the reactions", abs(r.reaction_sum(2)[2]), 5e3 * 4 * L, "N", "equilibrium", tol=1e-9),
            result(name, "area load with a linear field across: sum of the reactions", abs(r.reaction_sum(3)[2]), 0.5 * 6e3 * 4 * L, "N", "equilibrium", tol=1e-9),
            result(name, "the same: moment in the girder at the heavy side", mid(3, 1), 0.5 * 6e3 * 4 * (2 / 3) * L * L / 8, "N.m", "two thirds of a triangular load", "cells of 0.25 m", tol=0.005)]
    # plate: an area load over the whole plate against the uniform load
    Es, nu, a, t, q = 3.0e10, 0.2, 8.0, 0.3, 1.0e4
    D = Es * t ** 3 / (12 * (1 - nu ** 2))
    B = Builder("traffic-free-loads-plate")
    prop = B.shell_property(B.material(Es, nu), t)
    N, m = _plate_mesh(B, prop, "quad4", 16, a)
    for (i, j), nid in N.items():
        sup = set()
        if i in (0, m) or j in (0, m):
            sup.add("z")
        if i in (0, m):
            sup.add("xx")
        if j in (0, m):
            sup.add("yy")
        if (i, j) == (0, 0):
            sup.update(("x", "y"))
        if (i, j) == (m, 0):
            sup.add("y")
        if sup:
            B.support(nid, sorted(sup))
    lp = _plane(B)
    lc, lc2 = B.loadcase("free area"), B.loadcase("face load")
    B._obj("free_loads", "FreeAreaLoad", loadcase=lc, load_plane=lp, polygon=[[0, 0, 0], [a, 0, 0], [a, a, 0], [0, a, 0]], distribution="uniform", values={"fz": -q})
    for e in B.elements:
        B.load("ShellFaceLoad", lc2, shell=e["id"], coordinate_system="global", distribution="uniform", values={"fz": -q})
    B.task("linear_static", [B.case("free", {lc: 1.0}), B.case("face", {lc2: 1.0})])
    r = Run(B)
    c = N[(m // 2, m // 2)]
    out += [result(name, "plate: centre deflection under a Free Area Load / under the same Shell Face Load", r.u(c, 0)[2] / r.u(c, 1)[2], 1.0, "-", "the same load", "1024 point loads on 256 elements", tol=0.005),
            result(name, "plate: sum of the reactions", abs(r.reaction_sum(0)[2]), q * a * a, "N", "equilibrium", tol=1e-9)]
    return out


def traffic_state():
    """The governing placement of a traffic Task as the load of an ordinary linear static Case (extension
    traffic_state): its static result must be the traffic value, and its displacements can drive a submodel."""
    out = []
    name = "Governing traffic placement as a load Case (traffic_state)"
    L, nel = 20.0, 20
    TS, UDL = (300e3, 200e3, 100e3), (9e3, 2.5e3, 2.5e3)
    cases = (("notional", 10.0, None, 1, "min", "edge girder, sagging at midspan, three notional lanes"),
             ("marked", 8.0, [{"offset": 1.25, "width": 3.5}, {"offset": -2.25, "width": 3.5}], 1, "min", "edge girder, sagging at midspan, two marked lanes"),
             ("two-spans", 3.0, None, 2, "max", "hogging over the pier of a two-span girder, uniform load on parts of the spans"))
    for tag, W, lanes, spans, extreme, what in cases:
        B = Builder(f"traffic-state-{tag}", global_restraints={"y": "fixed", "zz": "fixed"})
        prop = B.beam_property(B.material(E, 0.2), B.section(area=0.5, i_y=0.05, i_z=0.05, i_t=0.05), element_type="beam_no_shear")
        ys = (0.0,) if spans == 2 else (-W / 2, W / 2)
        girders = []
        for y in ys:
            ns, els = _line(B, prop, spans * L, spans * nel, y=y)
            B.support(ns[0], ("x", "z", "xx"))
            for k in range(1, spans + 1):
                B.support(ns[k * nel], ("z", "xx"))
            girders.append(els)
        lp = _plane(B, "single", angle=90.0) if spans == 1 else _plane(B)
        keys = {"lanes": lanes} if lanes else {}
        cw = B._obj("carriageways", "Carriageway", name="deck", load_plane=lp, axis=[[0, 0, 0], [spans * L, 0, 0]], width=W, **keys)
        lm = B._obj("traffic_load_models", "TrafficLoadModel", name="LM1", remaining_udl=2.5e3,
                    lanes=[{"vehicle": _tandem(B, p, f"TS {k + 1}"), "udl": u} for k, (p, u) in enumerate(zip(TS, UDL))])
        tcase = B.case("traffic", {})
        B.task("traffic", [tcase], carriageways=[cw], load_model=lm, spacing=[0.5, 0.5], quantities=["beam_force"])
        el = girders[-1][nel // 2 - 1] if spans == 1 else girders[0][nel - 1]
        gcase = B.case("governing placement", {})
        case = next(c for c in B.calc["analysis_cases"] if c["id"] == gcase)
        case["extensions"] = {"osmf_solver": {"traffic_state": {"case": tcase, "quantity": "beam_force", "element": el, "position": -1, "component": "my", "extreme": extreme}}}
        B.uses_extension = True
        B.task("linear_static", [gcase], name="governing placement")
        r = Run(B)
        (mx, mn), g = _extreme(r, el, -1)
        env = mx if extreme == "max" else mn
        q = r.case(1).quantities["beam_force"]
        got = q["values"][_row(q, el), -1, q["components"].split().index("my")]
        out.append(result(name, f"{what}: moment of the Case / traffic {extreme}imum", got / env, 1.0, "-",
                          "the same load points with the same weights as the traffic calculation", tol=1e-6))
        if spans == 1:
            # everything on the deck is unfavourable for the edge girder: all lanes, the remaining area, all tandems
            lw = [3.0, 3.0, 3.0] if not lanes else [3.5, 3.5]
            total = sum(2 * TS[k] + UDL[k] * w * L for k, w in enumerate(lw)) + 2.5e3 * (W - sum(lw)) * L
            out.append(result(name, f"{what}: sum of the vertical reactions", r.reaction_sum(1)[2], total, "N",
                              "tandems 600, 400 and 200 kN and the uniform loads on lanes and remaining area", tol=1e-9))
    return out


BENCHMARKS = [influence_lines, influence_surface, traffic_one_lane, traffic_lanes, combinations, free_loads, traffic_state]
