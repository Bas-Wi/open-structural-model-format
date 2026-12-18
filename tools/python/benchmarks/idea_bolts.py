"""Bolted joints of chapter 5 of the verification book of IDEA StatiCa (Wald et al. 2020): CBFEM models made with
osmf_solver.cbfem against the component method of EN 1993-1-8 (the values of the book) and, for comparison only,
the CBFEM values of IDEA StatiCa in the book.

Bolts are bolt connectors: tension only with the law of ISO 898-1 (Fig. 3.5.1 of the book), bilinear shear, and a
utilisation by EN 1993-1-8 Table 3.4 (tension, shear with tension, bearing, punching). The path stops at the first
of 5 % plastic strain in a plate, 5 % in a weld or a bolt utilisation of 100 %.
"""
from __future__ import annotations

from osmf_solver.cbfem import Joint, bolt, section

from .common import result
from .idea_welds import SRC, governing, solve


def _ground_contact(J, plate, k_area=2.0e13):
    """Compression-only ground springs normal to a plate at every node (a rigid support it can lift off)."""
    B = J.B
    h2 = plate.h * plate.h
    prop = B.ground_spring_property(z={"behaviour": "compression_only", "k": k_area * h2})
    for n in plate.uv:
        B.element("ground_spring1", [n], prop)


def t_stub():
    """5.1, benchmark tf20 (5.1.8): T-stub of S235, flange 300 x 100 x 20 mm, web 20 mm, double fillet weld
    a = 10 mm, two bolts M24 8.8 at w = 165 mm, on a rigid base (half of a symmetric pair of T-stubs).
    CM (EN 1993-1-8 6.2.4, mode 1) 174 kN; IDEA CBFEM 165 kN, collapse by yielding of the flange (5 %),
    bolts 86 %, welds 45 %."""
    tf, tw, bf, b, aw, w = 0.020, 0.020, 0.300, 0.100, 0.010, 0.165
    h = 0.0075
    J = Joint("idea-5-1-t-stub")
    data = bolt("M24", "8.8", plates=[tf, tf], f_u_plate=360e6)
    r = data["d0"] / 2
    fl = J.plate("flange", [0, 0, 0], [1, 0, 0], [0, 1, 0], [-bf / 2, bf / 2], [-b / 2, b / 2], tf, h, ulines=[0.0],
                 holes=[(-w / 2, 0.0, r), (w / 2, 0.0, r)], cell=0.025)
    web = J.plate("web", [0, 0, 0], [0, 1, 0], [0, 0, 1], [-b / 2, b / 2], [0, 0.15], tw, h, ulines=list(fl.gv))
    J.weld(web, web.nodes_on(v=0.0), fl, aw, n_welds=2, name="web to flange")
    _ground_contact(J, fl)
    for k in range(2):
        J.bolt([fl], [k], data, name=f"bolt {k + 1}", ground_dir=1.0, ground_k=2.0)
    ref = J.reference("load", [0, 0, 0.15], web.nodes_on(v=0.15))
    B = J.B
    F = 1.3 * 174e3
    run, R, c = solve(J, ref, F, comp="fz", steps=20, keep="t_stub")
    gov = governing(c)
    cc = c.quantities["connector_check"]
    kinds = {e["id"]: e for e in B.elements}
    ub = max(v[0] for rid, v in zip(cc["rows"], cc["values"]) if kinds[rid]["shape"] == "ground_spring1")
    uw = max(v[0] for rid, v in zip(cc["rows"], cc["values"]) if kinds[rid]["shape"] == "spring2")
    note = f"stopped by {gov[0]} (plate strain {gov[2] * 5:.2f} %); bolts {ub * 100:.0f} %, welds {uw * 100:.0f} % (IDEA: 86 %, 45 %)"
    return [result("5.1 T-stub tf = 20 mm, 2 M24 8.8", "design resistance F_T,Rd", R / 1e3, 174.0, "kN",
                   SRC + "Tab. 5.1.3, component method (EN 1993-1-8 6.2.4, mode 1)", note, tol=0.10),
            result("5.1 T-stub tf = 20 mm, 2 M24 8.8", "against IDEA StatiCa CBFEM", R / 1e3, 165.0, "kN",
                   SRC + "5.1.8, IDEA StatiCa (another program, not a validation)", tol=0.10)]


def splice():
    """5.2, benchmark (5.2.4): member plate 200 x 10 mm in a double splice of two plates 380 x 200 x 10 mm, three
    bolts M16 8.8 across the width per side (p = 55 mm, e1 = 40 mm), S235. Bearing of the member plate governs:
    3 F_b,Rd = 3 k1 alpha_b f_u d t / gamma_M2 = 256 kN (book: 259 kN); IDEA CBFEM 258 kN."""
    t, bw, e1, p, h = 0.010, 0.200, 0.040, 0.055, 0.006
    J = Joint("idea-5-2-splice")
    data = bolt("M16", "8.8", plates=[t, t, t], f_u_plate=360e6)
    d0 = data["d0"]
    r = d0 / 2
    member = bolt("M16", "8.8", plates=[t], f_u_plate=360e6, e1=e1, e2=(bw - 2 * p) / 2, p2=p)
    cover = bolt("M16", "8.8", plates=[t], f_u_plate=360e6, e1=0.190 - 0.045, e2=(bw - 2 * p) / 2, p2=p)
    fb_seg = min(member["F_b_Rd"] / 2, cover["F_b_Rd"])          # the member plate bears on two shear planes
    xs = (-0.005 - e1, 0.005 + e1)
    ys = (-p, 0.0, p)
    holes_m = lambda x: [(x, y, r) for y in ys]
    c = 0.020
    A = J.plate("member left", [0, 0, 0], [1, 0, 0], [0, 1, 0], [-0.25, -0.005], [-bw / 2, bw / 2], t, h, holes=holes_m(xs[0]), cell=c)
    Bm = J.plate("member right", [0, 0, 0], [1, 0, 0], [0, 1, 0], [0.005, 0.25], [-bw / 2, bw / 2], t, h, holes=holes_m(xs[1]), cell=c)
    covers = [J.plate(f"cover {s}", [0, 0, z], [1, 0, 0], [0, 1, 0], [-0.19, 0.19], [-bw / 2, bw / 2], t, h,
                      holes=holes_m(xs[0]) + holes_m(xs[1]), cell=c) for s, z in (("top", t), ("bottom", -t))]
    for k in range(3):
        J.bolt([covers[0], A, covers[1]], [k, k, k], data, name=f"bolt left {k + 1}", shear_rd=fb_seg, bearing=fb_seg)
        J.bolt([covers[0], Bm, covers[1]], [3 + k, k, 3 + k], data, name=f"bolt right {k + 1}", shear_rd=fb_seg, bearing=fb_seg)
    for n in Bm.nodes_on(u=0.25):
        J.B.support(n, ["x", "y", "z", "xx", "yy", "zz"])
    ref = J.reference("load", [-0.25, 0, 0], A.nodes_on(u=-0.25))
    F = -1.3 * 259e3
    run, R, cs = solve(J, ref, F, comp="fx", steps=20, keep="splice")
    gov = governing(cs)
    cm = 3 * member["F_b_Rd"]
    note = f"stopped by {gov[0] if gov[0] != 'none' else 'a bolt (bearing)'}; per bolt F_b,Rd = {member['F_b_Rd'] / 1e3:.1f} kN in the member plate"
    return [result("5.2 Double splice 200 x 10, 3 M16 8.8", "design resistance F_Rd", R / 1e3, cm / 1e3, "kN",
                   SRC + "5.2.4; component method 3 F_b,Rd (EN 1993-1-8 Table 3.4); book 259 kN", note, tol=0.03),
            result("5.2 Double splice 200 x 10, 3 M16 8.8", "against IDEA StatiCa CBFEM", R / 1e3, 258.0, "kN",
                   SRC + "5.2.4, IDEA StatiCa (another program, not a validation)", tol=0.03)]


def slip_resistant_splice():
    """5.6, benchmark (5.6.4): member plate 200 x 12 mm in a double splice of two plates 240 x 200 x 20 mm, three
    preloaded bolts M20 8.8 across the width per side (p = 70 mm, e1 = 50 mm), slip factor 0.5, S235.
    AM: 3 k_s n mu F_p,C / gamma_M3 with F_p,C = 0.7 f_ub A_s = 329 kN; IDEA CBFEM 320 kN (slip)."""
    t, tc, bw, e1, p, h = 0.012, 0.020, 0.200, 0.050, 0.070, 0.006
    J = Joint("idea-5-6-slip-resistant-splice")
    data = bolt("M20", "8.8", plates=[tc, t, tc], f_u_plate=360e6)
    r = data["d0"] / 2
    Fp = 0.7 * data["fub"] * data["As"]
    Fs = 1.0 * 1 * 0.5 * Fp / 1.25                      # per shear plane (one spring per plane)
    xs = (-0.005 - e1, 0.005 + e1)
    ys = (-p, 0.0, p)
    holes_m = lambda x: [(x, y, r) for y in ys]
    c = 0.025
    A = J.plate("member left", [0, 0, 0], [1, 0, 0], [0, 1, 0], [-0.25, -0.005], [-bw / 2, bw / 2], t, h, holes=holes_m(xs[0]), cell=c)
    Bm = J.plate("member right", [0, 0, 0], [1, 0, 0], [0, 1, 0], [0.005, 0.25], [-bw / 2, bw / 2], t, h, holes=holes_m(xs[1]), cell=c)
    covers = [J.plate(f"cover {s}", [0, 0, z], [1, 0, 0], [0, 1, 0], [-0.12, 0.12], [-bw / 2, bw / 2], tc, h,
                      holes=holes_m(xs[0]) + holes_m(xs[1]), cell=c) for s, z in (("top", (t + tc) / 2), ("bottom", -(t + tc) / 2))]
    for k in range(3):
        J.bolt([covers[0], A, covers[1]], [k, k, k], data, name=f"bolt left {k + 1}", preload=Fp, slip=Fs)
        J.bolt([covers[0], Bm, covers[1]], [3 + k, k, 3 + k], data, name=f"bolt right {k + 1}", preload=Fp, slip=Fs)
    for n in Bm.nodes_on(u=0.25):
        J.B.support(n, ["x", "y", "z", "xx", "yy", "zz"])
    ref = J.reference("load", [-0.25, 0, 0], A.nodes_on(u=-0.25))
    F = -1.3 * 329e3
    run, R, cs = solve(J, ref, F, comp="fx", steps=20, keep="slip_resistant_splice")
    am = 3 * 2 * Fs
    return [result("5.6 Slip-resistant double splice, 3 M20 8.8", "design resistance F_Rd", R / 1e3, am / 1e3, "kN",
                   SRC + "Tab. 5.6.1, analytical model (EN 1993-1-8 3.9.1, mu = 0.5)", "stopped by the slip of a bolt", tol=0.03),
            result("5.6 Slip-resistant double splice, 3 M20 8.8", "against IDEA StatiCa CBFEM", R / 1e3, 320.0, "kN",
                   SRC + "5.6.4, IDEA StatiCa (another program, not a validation)", tol=0.04)]


def end_plate_splice():
    """5.5, benchmark (5.5.4): beam splice HEA300 with end plates 300 x 330 x 40 mm, four bolts M24 8.8 (e1 = 85,
    p1 = 160, w1 = 75, w = 150 mm), S355, loaded by a shear force at 320 mm from the end plate (M / V of the book).
    Half of the symmetric splice: the end plate on a rigid plane, the bolts to that plane with half their length.
    AM M_Rd = 95 kNm with V = 297 kN; IDEA CBFEM 94 kNm and 294 kN, bolts in tension and shear."""
    tp, h = 0.040, 0.0125
    H, Bf, tw, tf, rr = section("HEA300")
    J = Joint("idea-5-5-end-plate-splice", steel="S355")
    data = bolt("M24", "8.8", plates=[tp, tp], f_u_plate=490e6)
    r = data["d0"] / 2
    hw = H - tf
    holes = [(y, z, r) for y in (-0.075, 0.075) for z in (0.080, -0.080)]
    ep = J.plate("end plate", [0, 0, 0], [0, 1, 0], [0, 0, 1], [-0.15, 0.15], [-0.165, 0.165], tp, h, ulines=[0.0],
                 vlines=[-hw / 2, hw / 2], holes=holes, cell=0.025)
    L = 0.320
    top, bot, web = J.i_member("beam", (H, Bf, tw, tf, rr), [tp / 2, 0, 0], [1, 0, 0], [0, 0, 1], L, h=h,
                               flange_lines=[y for y in ep.gu], web_lines=[z for z in ep.gv if abs(z) < hw / 2 - 1e-9])
    J.weld(top, top.nodes_on(u=0.0), ep, 0.0, butt=True, name="top flange")
    J.weld(bot, bot.nodes_on(u=0.0), ep, 0.0, butt=True, name="bottom flange")
    J.weld(web, web.nodes_on(u=0.0, lo=-hw / 2 + 1e-6, hi=hw / 2 - 1e-6), ep, 0.0, butt=True, name="web")
    B = J.B
    h2 = h * h
    prop = B.ground_spring_property(x={"behaviour": "compression_only", "k": 2.0e13 * h2})
    for n in ep.uv:
        B.element("ground_spring1", [n], prop)
    for k in range(4):
        J.bolt([ep], [k], data, name=f"bolt {k + 1}", ground_dir=1.0, ground_k=2.0)
    ref = J.reference("load", [tp / 2 + L, 0, 0], sorted(set(top.nodes_on(u=L) + bot.nodes_on(u=L) + web.nodes_on(u=L))))
    F = -1.3 * 297e3
    run, V, cs = solve(J, ref, F, comp="fz", steps=20, keep="end_plate_splice")
    M = V * L
    gov = governing(cs)
    cc = cs.quantities["connector_check"]
    ub = float(cc["values"][:, 0].max())
    note = f"stopped by {'a bolt' if ub > 0.97 else gov[0]}; largest bolt utilisation {ub * 100:.0f} %, plate strain {gov[2] * 5:.2f} %"
    return [result("5.5 HEA300 end plate splice, 4 M24 8.8", "design resistance M_Rd", M / 1e3, 95.0, "kN.m",
                   SRC + "Tab. 5.5.1, analytical model", note, tol=0.10),
            result("5.5 HEA300 end plate splice, 4 M24 8.8", "against IDEA StatiCa CBFEM", M / 1e3, 94.0, "kN.m",
                   SRC + "5.5.4, IDEA StatiCa (another program, not a validation)", tol=0.10)]


BENCHMARKS = [t_stub, splice, slip_resistant_splice, end_plate_splice]
