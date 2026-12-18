"""Bolted joints of chapter 5 of the verification book of IDEA StatiCa (Wald et al. 2020): CBFEM models made with
osmf_solver.cbfem against the component method of EN 1993-1-8 (the values of the book) and, for comparison only,
the CBFEM values of IDEA StatiCa in the book.

Bolts are bolt connectors: tension only with the law of ISO 898-1 (Fig. 3.5.1 of the book), bilinear shear, and a
utilisation by EN 1993-1-8 Table 3.4 (tension, shear with tension, bearing, punching). The path stops at the first
of 5 % plastic strain in a plate, 5 % in a weld or a bolt utilisation of 100 %.
"""
from __future__ import annotations

import math

from osmf_solver.cbfem import Joint, bolt, default_mesh, section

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


def _end_plate_joint(name):
    """Half of the HEA300 end plate splice of 5.5: the end plate on a rigid plane, the bolts to that plane with half
    their length; returns the joint, the reference node at 320 mm from the plate and the bolt data."""
    tp, h = 0.040, 0.0125
    H, Bf, tw, tf, rr = section("HEA300")
    J = Joint(name, steel="S355")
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
    prop = B.ground_spring_property(x={"behaviour": "compression_only", "k": 2.0e13 * h * h})
    for n in ep.uv:
        B.element("ground_spring1", [n], prop)
    for k in range(4):
        J.bolt([ep], [k], data, name=f"bolt {k + 1}", ground_dir=1.0, ground_k=2.0)
    ref = J.reference("load", [tp / 2 + L, 0, 0], sorted(set(top.nodes_on(u=L) + bot.nodes_on(u=L) + web.nodes_on(u=L))))
    return J, ref, data, L, H, tf


def end_plate_splice():
    """5.5, benchmark (5.5.4): beam splice HEA300 with end plates 300 x 330 x 40 mm, four bolts M24 8.8 (e1 = 85,
    p1 = 160, w1 = 75, w = 150 mm), S355. IDEA CBFEM: M_Rd = 94 kNm with V = 294 kN, bolt failure in interaction of
    shear and tension.

    The analytical value of the book, 95 kNm, is the bending resistance with the bolts in tension only: the top row
    at F_t,Rd, the bottom row in proportion to its distance from the centre of the compression flange,
    M = 2 F_t,Rd (z1 + z2^2 / z1) with z1 = 218 mm, z2 = 58 mm. It is checked under a pure moment. Under the shear
    force at 320 mm (M / V of the book) the four bolts share the shear; with the interaction of Table 3.4 for the
    top row, F_v/F_v,Rd + F_t/(1.4 F_t,Rd) = 1 with F_v = M / (4 * 0.32) and F_t = M / (2 (z1 + z2^2/z1)), this
    gives 75.3 kNm (derived here, same assumptions)."""
    out = []
    J, ref, data, L, H, tf = _end_plate_joint("idea-5-5-end-plate-splice-bending")
    z1, z2 = 0.080 + (H - tf) / 2, (H - tf) / 2 - 0.080
    arm = z1 + z2 * z2 / z1
    Mam = 2 * data["F_t_Rd"] * arm
    run, M0, cs = solve(J, ref, 1.3 * Mam, comp="my", steps=20, keep="end_plate_splice", label="zuiver moment")
    ub = float(cs.quantities["connector_check"]["values"][:, 0].max())
    out.append(result("5.5 HEA300 end plate splice, 4 M24 8.8, pure moment", "design resistance M_Rd", M0 / 1e3, 95.0, "kN.m",
                      SRC + "Tab. 5.5.1, analytical model (bolts in tension, linear distribution)",
                      f"closed form 2 F_t,Rd (z1 + z2^2/z1) = {Mam / 1e3:.1f} kNm; largest bolt utilisation {ub * 100:.0f} %. Not reproduced: "
                      "the 40 mm plates stay nearly rigid and press at their bottom edge, 20 mm below the flange, so the lever arms "
                      "are larger than with the centre of compression in the flange (EN 1993-1-8 6.2.7) and both rows take more tension", tol=0.10))
    J, ref, data, L, H, tf = _end_plate_joint("idea-5-5-end-plate-splice")
    Mi = 1.0 / (1.0 / (4 * L * data["F_v_Rd"]) + 1.0 / (2 * arm * 1.4 * data["F_t_Rd"]))
    run, V, cs = solve(J, ref, -1.3 * Mi / L, comp="fz", steps=20, keep="end_plate_splice", label="dwarskracht op 320 mm")
    M = V * L
    gov = governing(cs)
    ub = float(cs.quantities["connector_check"]["values"][:, 0].max())
    note = f"stopped by {'a bolt' if ub > 0.97 else gov[0]}; largest bolt utilisation {ub * 100:.0f} %, plate strain {gov[2] * 5:.2f} %"
    out.append(result("5.5 HEA300 end plate splice, shear at 320 mm", "design resistance M_Rd with interaction", M / 1e3, Mi / 1e3, "kN.m",
                      "derived here from EN 1993-1-8 Tab. 3.4 with the shear shared by the four bolts and the lever arms of the book", note + "; the lever arms are those of the analytical model, which the pure moment case shows to be conservative for this model", tol=0.10))
    out.append(result("5.5 HEA300 end plate splice, shear at 320 mm", "against IDEA StatiCa CBFEM", M / 1e3, 94.0, "kN.m",
                      SRC + "5.5.4, IDEA StatiCa (another program, not a validation)",
                      "IDEA reaches the tension-only value under this shear: its tension bolts evidently carry little shear; here all four share it", tol=0.10))
    return out


def minor_axis_end_plate():
    """5.3, benchmark (5.3.6): IPE240 with an extended end plate P18 (140 x 320 mm, Fig. 5.3.1: bolt rows 45, 115 and
    255 mm from the top, gauge 80 mm, beam top flange 65 mm below the top of the plate) bolted with six M16 8.8 to the
    web of a HEB300 (minor axis), S235, welds 5 mm; bending moment with the extension in tension. CM 32 kN.m (Tab.
    5.3.1, column web in bending by Steenhuis et al. 1998), IDEA CBFEM 32.4 kN.m.

    Assumed where the book does not say: the column is fixed 1 m above and 1 m below the beam axis, the beam is 0.6 m
    long and loaded by a moment at its end."""
    h, hc, c = 0.010, 0.010, 0.020
    tp = 0.018
    Hc, Bc, twc, tfc, rc = section("HEB300")
    hb, bb, twb, tfb, rb = section("IPE240")
    hwb, hwc = hb - tfb, Hc - tfc
    ztop = hb / 2 + 0.065
    zbot = ztop - 0.320
    rows = [ztop - d for d in (0.045, 0.115, 0.255)]
    gy = (-0.040, 0.040)
    J = Joint("idea-5-3-minor-axis-end-plate")
    data = bolt("M16", "8.8", plates=[tp, twc], f_u_plate=360e6)
    r = data["d0"] / 2
    zf = (hwb / 2, -hwb / 2)
    xp = twc / 2 + tp / 2
    ep = J.plate("end plate", [xp, 0, 0], [0, 1, 0], [0, 0, 1], [-0.07, 0.07], [zbot, ztop], tp, h,
                 ulines=[-bb / 2, 0.0, bb / 2], vlines=[*zf], holes=[(y, z, r) for z in rows for y in gy], cell=c)
    ygrid = [y for y in ep.gu if -bb / 2 - 1e-9 <= y <= bb / 2 + 1e-9]
    zweb = [z for z in ep.gv if zf[1] - 1e-9 <= z <= zf[0] + 1e-9]
    L = 0.6
    xb = 0.15
    btop, bbot, bweb = J.i_member("beam", (hb, bb, twb, tfb, rb), [twc / 2 + tp, 0, 0], [1, 0, 0], [0, 0, 1], L, h=h,
                                  web_lines=zweb, flange_lines=ygrid, axis_lines=[xb], h_axis=lambda x: h if x <= xb else 3 * h)
    J.weld(btop, btop.nodes_on(u=0.0), ep, 0.005, n_welds=2, name="top flange weld")
    J.weld(bbot, bbot.nodes_on(u=0.0), ep, 0.005, n_welds=2, name="bottom flange weld")
    J.weld(bweb, bweb.nodes_on(u=0.0, lo=zf[1] + h / 2, hi=zf[0] - h / 2), ep, 0.005, n_welds=2, name="web weld")
    # column along z, web in the plane y-z (minor axis towards the beam), holes in the web
    below = above = 1.0
    Lc = below + above
    hole_u = [below + z for z in rows]
    lines = sorted({below + z for z in (*zf, zbot, ztop)} | {u + d for u in hole_u for d in (-c, c)})
    zj = (zbot - 0.1, ztop + 0.1)
    ctop, cbot, cweb = J.i_member("column", (Hc, Bc, twc, tfc, rc), [0, 0, -below], [0, 0, 1], [0, 1, 0], Lc, h=hc,
                                   axis_lines=lines + [below + z for z in zj],
                                   web_lines=[-0.07, -0.06, -0.06 + c, -0.02, 0.0, 0.02, 0.06 - c, 0.06, 0.07],
                                   h_axis=lambda u: hc if zj[0] - 1e-9 <= u - below <= zj[1] + 1e-9 else 4 * hc,
                                   web_holes=[(u, y, r) for u in hole_u for y in gy], cell=c)
    for p in (ctop, cbot, cweb):
        for n in p.nodes_on(u=0.0) + p.nodes_on(u=Lc):
            J.B.support(n, ["x", "y", "z", "xx", "yy", "zz"])
    J.contact(ep, cweb, name="end plate on column web")
    k = 0
    for z in rows:
        for y in gy:
            J.bolt([ep, cweb], [k, k], data, name=f"bolt z = {z * 1e3:+.0f} y = {y * 1e3:+.0f}")
            k += 1
    ref = J.reference("load", [twc / 2 + tp + L, 0, 0], sorted(set(btop.nodes_on(u=L) + bbot.nodes_on(u=L) + bweb.nodes_on(u=L))))
    cm = 32e3
    run, M, cs = solve(J, ref, 1.6 * cm, comp="my", steps=24, keep="minor_axis_end_plate")
    gov = governing(cs)
    cc = cs.quantities["connector_check"]
    ub = float(max(v[0] for v in cc["values"]))
    stop = "a plastic mechanism" if cs.attrs.get("completion") == "limit_point" else ("a bolt" if ub > 0.97 else gov[0])
    note = f"stopped by {stop} (bolts {ub * 100:.0f} %, weld strain {gov[1] * 5:.1f} %, plate strain {gov[2] * 5:.2f} %)"
    T = "5.3 End plate IPE240 on the web of a HEB300 (minor axis)"
    return [result(T, "design resistance M_Rd", M / 1e3, 32.0, "kN.m", SRC + "Tab. 5.3.1, component method (column web in bending, Steenhuis et al. 1998)", note, tol=0.10),
            result(T, "against IDEA StatiCa CBFEM", M / 1e3, 32.4, "kN.m", SRC + "5.3.6, IDEA StatiCa (another program, not a validation)", tol=0.10)]


def rhs_end_plate_splice():
    """5.4, benchmark (5.4.6), 0 degrees: splice of two RHS 250 x 150 x 16 (S355) with end plates P10 400 x 300 mm,
    six bolts M20 8.8 (rows 35 - 230 - 100 - 35 mm from the top, columns 30 - 240 - 30 mm), fillet welds a = 8 mm all
    round; bending about the strong axis with the shear force of the test, M / V = 1 m (Fig. 5.4.1), bottom in
    tension. CM 69 kN.m (Tab. 5.4.1), IDEA CBFEM 65 kN.m (bolts in tension in the second row), test 95 kN.m (measured
    f_y = 410 MPa, so not a design value).

    Half of the symmetric pair, as in 5.5: the end plate on a rigid plane (compression-only springs), the bolts to
    that plane with half their length. Assumed: the RHS without corner radii, the fillet weld on the outside only."""
    tp, c = 0.010, 0.025
    h = default_mesh(0.250, 16)                    # end plate: 16 elements over the beam depth (book 3.2.2)
    hm = default_mesh(0.250)                       # member: 8 elements over its depth
    J = Joint("idea-5-4-rhs-end-plate-splice", steel="S355")
    data = bolt("M20", "8.8", plates=[tp, tp], f_u_plate=490e6)
    r = data["d0"] / 2
    L = 1.0
    bb, hh, t = 0.150, 0.250, 0.016
    rows = [0.200 - d for d in (0.035, 0.265, 0.365)]
    top, bot, left, right = J.box_member("beam", bb, hh, t, [tp / 2, 0, 0], [1, 0, 0], [0, 0, 1], L, h=hm, axis_lines=[0.2],
                                         side_lines=[z + d for z in rows for d in (-c, c) if abs(z + d) < (hh - t) / 2],
                                         h_axis=lambda x: hm if x <= 0.2 else 2 * hm)
    holes = [(y, z, r) for z in rows for y in (-0.120, 0.120)]
    ep = J.plate("end plate", [0, 0, 0], [0, 1, 0], [0, 0, 1], [-0.15, 0.15], [-0.2, 0.2], tp, h,
                 ulines=list(top.gv), vlines=list(left.gv), holes=holes, cell=c)
    for wall in (top, bot, left, right):
        J.weld(wall, wall.nodes_on(u=0.0), ep, 0.008, n_welds=1, name=f"weld {wall.name.split()[-1]}")
    B = J.B
    prop = B.ground_spring_property(x={"behaviour": "compression_only", "k": 2.0e13 * h * h})
    for n in ep.uv:
        B.element("ground_spring1", [n], prop)
    for k, (y, z, _) in enumerate(holes):
        J.bolt([ep], [k], data, name=f"bolt z = {z * 1e3:+.0f} y = {y * 1e3:+.0f}", ground_dir=1.0, ground_k=2.0)
    ref = J.reference("load", [tp / 2 + L, 0, 0], sorted(set(sum((w.nodes_on(u=L) for w in (top, bot, left, right)), []))))
    cm = 69e3
    run, V, cs = solve(J, ref, 1.3 * cm / L, comp="fz", steps=24, keep="rhs_end_plate_splice")
    M = V * L
    gov = governing(cs)
    cc = cs.quantities["connector_check"]
    util = dict(zip(cc["rows"], [v[0] for v in cc["values"]]))
    per_bolt = {bt["name"]: max(util.get(e, 0.0) for e in bt["elements"]) for bt in J.bolts}
    ub = max(per_bolt.values())
    top3 = ", ".join(f"{n} {u * 100:.0f} %" for n, u in sorted(per_bolt.items(), key=lambda q: -q[1])[:3])
    stop = "a plastic mechanism" if cs.attrs.get("completion") == "limit_point" else ("a bolt" if ub > 0.97 else gov[0])
    note = f"stopped by {stop} (weld strain {gov[1] * 5:.1f} %, plate strain {gov[2] * 5:.2f} %); most used bolts: {top3}"
    T = "5.4 RHS 250x150x16 end plate splice, 6 M20 8.8"
    return [result(T, "design resistance M_y,Rd", M / 1e3, 69.0, "kN.m", SRC + "Tab. 5.4.1, component method", note, tol=0.10),
            result(T, "against IDEA StatiCa CBFEM", M / 1e3, 65.0, "kN.m", SRC + "5.4.6, IDEA StatiCa (another program, not a validation)", tol=0.10)]


def _block_shear(contact_edge):
    """5.7, benchmark (5.7.5): two UPE200 back to back on a gusset plate 450 x 410 x 8 mm (S235) supported along its
    far edge, seven bolts M20 10.9 in holes of 22 mm (Fig. 5.7.8: columns 45, 115, 185 mm from the free edge, rows
    at +60, 0 and -60 mm, the middle row with the last column only), pulled along the members. IDEA CBFEM: 541 kN,
    plastic strain of the gusset plate.

    Compared with (derived here from the geometry, not values of the book):
    - the plastic block of the gusset: yield in shear over the gross shear planes and in tension over the net tension
      plane, A_gv f_y / sqrt 3 + A_nt f_y, the mechanism a model of f_y with 5 % strain reaches (gamma_M = 1);
    - EN 1993-1-8:2005 3.10.2 and prEN 1993-1-8:2020 are given in the note only: design values with f_u and gamma_M2.
    Bearing at the holes is not part of the bolt check here (it is in IDEA a separate check per bolt), so that the
    path follows the plate. Assumed: the UPEs 0.4 m long from the free edge of the gusset, loaded at their ends;
    no contact or friction between the webs and the gusset."""
    h, c = 0.010, 0.020
    tg = 0.008
    J = Joint("idea-5-7-block-shear" + ("" if contact_edge else "-rigid-holes"))
    H, Bf, tw, tf = 0.200, 0.080, 0.006, 0.011            # UPE200
    data = bolt("M20", "10.9", plates=[tw, tg, tw], n_shear=2)
    d0 = 0.022
    r = d0 / 2
    cols, rws = (0.045, 0.115, 0.185), (0.060, 0.0, -0.060)
    pos = [(x, z) for z in rws for x in cols if z != 0.0 or x == 0.185]
    holes = [(x, z, r) for x, z in pos]
    gus = J.plate("gusset", [0, 0, 0], [1, 0, 0], [0, 0, 1], [0.0, 0.410], [-0.225, 0.225], tg, h,
                  ulines=[0.255], vlines=[-(H - tf) / 2, (H - tf) / 2], holes=holes, cell=c)
    x0 = -0.400
    hw = H - tf
    webs = []
    for sgn in (1, -1):
        yw = sgn * (tg / 2 + tw / 2)
        web = J.plate(f"UPE {'+' if sgn > 0 else '-'} web", [0, yw, 0], [1, 0, 0], [0, 0, 1], [x0, 0.255], [-hw / 2, hw / 2], tw, h,
                      ulines=[0.0], holes=holes, cell=c, hu=lambda u: h if u >= -0.05 else 3 * h)
        for zf in (hw / 2, -hw / 2):
            fl = J.plate(f"UPE {'+' if sgn > 0 else '-'} flange z = {zf * 1e3:+.0f}", [0, yw, zf], [1, 0, 0], [0, sgn, 0], [x0, 0.255],
                         [0.0, Bf - tw / 2], tf, h, ulines=list(web.gu), hu=lambda u: h if u >= -0.05 else 3 * h)
            for n in web.nodes_on(v=zf):
                m = fl.at(J.xyz[n])
                if m is None:
                    raise ValueError("web and flange of the UPE do not meet")
                J._merge(n, m)
            webs.append(fl)
        webs.append(web)
    wp, wm = [w for w in webs if w.name.endswith("web")]
    for k, (x, z) in enumerate(pos):
        J.bolt([wp, gus, wm], [k, k, k], data, name=f"bolt x = {x * 1e3:.0f} z = {z * 1e3:+.0f}", contact_edge=contact_edge)
    for n in gus.nodes_on(u=0.410):
        J.B.support(n, ["x", "y", "z", "xx", "yy", "zz"])
    ends = sorted(set(sum((w.nodes_on(u=x0) for w in webs), [])))
    ref = J.reference("load", [x0, 0, 0], ends)
    fy, fu = 235e6, 360e6
    Ant = (0.120 - 2 * d0) * tg
    Agv = 2 * 0.185 * tg
    Anv = 2 * (0.185 - 2.5 * d0) * tg
    plastic = Agv * fy / math.sqrt(3) + Ant * fy
    ec2005 = fu * Ant / 1.25 + fy * Anv / math.sqrt(3)
    ec2020 = (Ant * fu + min(Agv * fy, Anv * fu) / math.sqrt(3)) / 1.25
    run, N, cs = solve(J, ref, -2.0 * plastic, comp="fx", steps=24, keep="block_shear", label="contact op de gatrand" if contact_edge else "starre gatrand")
    gov = governing(cs)
    ub = float(max(v[0] for v in cs.quantities["connector_check"]["values"]))
    stop = "a plastic mechanism" if cs.attrs.get("completion") == "limit_point" else ("a bolt" if ub > 0.97 else gov[0])
    note = (f"stopped by {stop} (bolts {ub * 100:.0f} %, plate strain {gov[2] * 5:.2f} %); design values of the codes for comparison: "
            f"prEN 1993-1-8:2020 {ec2020 / 1e3:.0f} kN, EN 1993-1-8:2005 {ec2005 / 1e3:.0f} kN (with f_u and gamma_M2)")
    return N, note, plastic


def block_shear():
    """5.7, benchmark (5.7.5): see _block_shear. The bolt to plate interface decides the result: run twice, with the
    shank in compression-only contact with the hole edge (the washer area carries only the force along the bolt) and
    with the whole washer area rigid (as in the other bolted examples)."""
    out = []
    for ce, label in ((True, "shank in contact with the hole edge"), (False, "rigid washer area")):
        N, note, plastic = _block_shear(ce)
        T = f"5.7 Block shear, 2 UPE200 on a gusset P8, 7 M20 10.9 ({label})"
        out += [result(T, "design resistance N_Rd, plastic block", N / 1e3, plastic / 1e3, "kN",
                       "derived here: A_gv f_y / sqrt 3 + A_nt f_y of the gusset (A_gv = 2 x 185 x 8, A_nt = (120 - 2 x 22) x 8 mm2)", note, tol=0.10),
                result(T, "against IDEA StatiCa CBFEM", N / 1e3, 541.0, "kN", SRC + "5.7.5, IDEA StatiCa (another program, not a validation)", tol=0.10)]
    return out


def four_bolts_in_row():
    """5.8, benchmark ENS20 (5.8.6, Fig. 5.8.5): extended end plate 540 x 350 x 20 mm with four bolts M20 8.8 in each
    of four rows (rows 50 - 120 - 200 - 120 - 50 mm, columns 50 - 75 - 100 - 75 - 50 mm), beam h 340, b 350, t_f 20,
    t_w 12 mm, column h 360, b 350, t_f 30, t_w 12 mm, all S450; bending with a shear force, M / V = 389 / 130 = 3 m.
    IDEA CBFEM 389 kN.m (bolts, with prying). For the specimen (Samaan et al. 2017): test 470, research FE model
    461, modified component method (Jaspart et al. 2010) 251 kN.m.

    None of these is a strict validation: the test and the research model use measured strengths and no partial
    factors (the bolt resistance here has gamma_M2 = 1.25), the component method is a lower bound the book reports as
    far below the test. Assumed: column stiffeners 20 mm opposite the beam flanges (Fig. 5.8.5), the column fixed 1 m
    above and below the beam axis, welds as full strength, the beam 1 m long and loaded at its end with V and a moment
    2 V (so that M / V = 3 m at the plate)."""
    c = 0.020
    tp = 0.020
    h = default_mesh(0.340, 16)                    # end plate: 16 elements over the beam depth (book 3.2.2)
    hc = default_mesh(0.360)                       # members: 8 elements over the depth
    Hc, Bc, twc, tfc = 0.360, 0.350, 0.012, 0.030
    hb, bb, twb, tfb = 0.340, 0.350, 0.012, 0.020
    hwb, hwc = hb - tfb, Hc - tfc
    J = Joint("idea-5-8-four-bolts-in-row", steel="S450")
    data = bolt("M20", "8.8", plates=[tp, tfc], f_u_plate=550e6)
    r = data["d0"] / 2
    ztop, zbot = 0.270, -0.270
    rows = [ztop - d for d in (0.050, 0.170, 0.370, 0.490)]
    gy = (-0.125, -0.050, 0.050, 0.125)
    zf = (hwb / 2, -hwb / 2)
    xp = Hc / 2 + tp / 2
    ep = J.plate("end plate", [xp, 0, 0], [0, 1, 0], [0, 0, 1], [-bb / 2, bb / 2], [zbot, ztop], tp, h,
                 ulines=[0.0], vlines=[*zf], holes=[(y, z, r) for z in rows for y in gy], cell=c)
    L = 1.0
    xb = 0.2
    hb_ = default_mesh(hb)
    btop, bbot, bweb = J.i_member("beam", (hb, bb, twb, tfb, 0.0), [Hc / 2 + tp, 0, 0], [1, 0, 0], [0, 0, 1], L, h=hb_,
                                  web_lines=[z for z in ep.gv if zf[1] - 1e-9 <= z <= zf[0] + 1e-9], flange_lines=list(ep.gu),
                                  axis_lines=[xb], h_axis=lambda x: hb_)
    J.weld(btop, btop.nodes_on(u=0.0), ep, 0.0, butt=True, name="top flange weld")
    J.weld(bbot, bbot.nodes_on(u=0.0), ep, 0.0, butt=True, name="bottom flange weld")
    J.weld(bweb, bweb.nodes_on(u=0.0, lo=zf[1] + h / 2, hi=zf[0] - h / 2), ep, 0.0, butt=True, name="web weld")
    below = above = 1.0
    Lc = below + above
    hole_u = [below + z for z in rows]
    lines = sorted({below + z for z in (*zf, zbot, ztop)} | {u + d for u in hole_u for d in (-c, c)})
    zj = (zbot - 0.1, ztop + 0.1)
    ctop, cbot, cweb = J.i_member("column", (Hc, Bc, twc, tfc, 0.0), [0, 0, -below], [0, 0, 1], [1, 0, 0], Lc, h=hc,
                                   axis_lines=lines + [below + z for z in zj], flange_lines=list(ep.gu),
                                   h_axis=lambda u: h if zj[0] - 1e-9 <= u - below <= zj[1] + 1e-9 else hc,
                                   top_holes=[(u, y, r) for u in hole_u for y in gy], cell=c)
    for zz in zf:
        for sgn in (1, -1):
            vl = sorted({abs(y) for y in ctop.gv if 0 <= sgn * y <= Bc / 2 + 1e-9})
            st = J.plate(f"column stiffener z = {zz * 1e3:+.0f} side {sgn:+d}", [0, 0, zz], [1, 0, 0], [0, sgn, 0],
                         [-hwc / 2, hwc / 2], [0.0, Bc / 2], 0.020, hc, ulines=list(cweb.gv), vlines=vl)
            for n in st.nodes_on(v=0.0):
                m = cweb.at(J.xyz[n])
                if m is not None:
                    J._merge(n, m)
            for f, uu in ((ctop, hwc / 2), (cbot, -hwc / 2)):
                for n in st.nodes_on(u=uu):
                    m = f.at(J.xyz[n])
                    if m is not None:
                        J._merge(n, m)
    for p in (ctop, cbot, cweb):
        for n in p.nodes_on(u=0.0) + p.nodes_on(u=Lc):
            J.B.support(n, ["x", "y", "z", "xx", "yy", "zz"])
    J.contact(ep, ctop, name="end plate on column flange")
    k = 0
    for z in rows:
        for y in gy:
            J.bolt([ep, ctop], [k, k], data, name=f"bolt z = {z * 1e3:+.0f} y = {y * 1e3:+.0f}")
            k += 1
    ref = J.reference("load", [Hc / 2 + tp + L, 0, 0], sorted(set(btop.nodes_on(u=L) + bbot.nodes_on(u=L) + bweb.nodes_on(u=L))))
    e = 3.0
    run, V, cs = solve(J, ref, -1.3 * 389e3 / e, comp="fz", also={"my": -(e - L)}, steps=24, keep="four_bolts_in_row")
    M = V * e
    gov = governing(cs)
    cc = cs.quantities["connector_check"]
    util = dict(zip(cc["rows"], [v[0] for v in cc["values"]]))
    per_bolt = {bt["name"]: max(util.get(el, 0.0) for el in bt["elements"]) for bt in J.bolts}
    ub = max(per_bolt.values())
    top3 = ", ".join(f"{n} {u * 100:.0f} %" for n, u in sorted(per_bolt.items(), key=lambda q: -q[1])[:4])
    stop = "a plastic mechanism" if cs.attrs.get("completion") == "limit_point" else ("a bolt" if ub > 0.97 else gov[0])
    note = (f"stopped by {stop} (plate strain {gov[2] * 5:.2f} %); most used bolts: {top3}; for the specimen: test 470, "
            "research FE model 461, modified component method 251 kN.m (measured strengths, no partial factors)")
    T = "5.8 Extended end plate ENS20, four M20 8.8 in a row"
    return [result(T, "design resistance M_j,Rd against IDEA StatiCa CBFEM", M / 1e3, 389.0, "kN.m",
                   SRC + "5.8.6, IDEA StatiCa (another program, not a validation)", note, tol=0.10)]


BENCHMARKS = [t_stub, splice, slip_resistant_splice, end_plate_splice, minor_axis_end_plate, rhs_end_plate_splice, block_shear, four_bolts_in_row]
