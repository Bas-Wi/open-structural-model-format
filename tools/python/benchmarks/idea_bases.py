"""Column bases of chapter 8 of the verification book of IDEA StatiCa (Wald et al. 2020) as CBFEM models
(osmf_solver.cbfem): the base plate as a plastic Shell on the concrete, the concrete as compression-only Winkler
Ground Springs, and the concrete check of the book (3.9.2) on the result.
"""
from __future__ import annotations

import math

import numpy as np

from osmf_solver.cbfem import E_STEEL, Joint, bolt, section

from .common import Run, result
from . import idea_welds
from .idea_welds import SRC, governing, solve

E_C = 30e9                       # C20/25, EN 1992-1-1 Table 3.1


def concrete(J, plate, depth):
    """Ground springs under every node of `plate`: compression only, with the Winkler stiffness E_c / depth per unit
    area times the tributary area of the node. Returns {node: tributary area}."""
    B = J.B
    gu, gv = plate.gu, plate.gv
    wu = [((gu[min(i + 1, len(gu) - 1)] - gu[max(i - 1, 0)]) / 2) for i in range(len(gu))]
    wv = [((gv[min(j + 1, len(gv) - 1)] - gv[max(j - 1, 0)]) / 2) for j in range(len(gv))]
    props, area, springs = {}, {}, {}
    for key, n in plate.node.items():
        if key[0] == "hole":
            continue                   # the O-grid around an anchor hole: no concrete under the hole
        i, j = key
        a = wu[i] * wv[j]
        key = round(a * 1e10)
        if key not in props:
            props[key] = B.ground_spring_property(z={"behaviour": "compression_only", "k": E_C / depth * a})
        springs[n] = B.element("ground_spring1", [n], props[key])
        area[n] = a
    return springs, area


def effective_area(rects, c, plate_box, pressed=None, step=0.001):
    """Area (m2) of the union of the rectangles (x0, x1, y0, y1) of the column section, each widened by c on all
    sides, inside plate_box, and, when given, where pressed(x, y) is true (the area of the FEM in compression):
    A_eff = A_CM intersected with A_FEM (book 3.9.2)."""
    x0, x1, y0, y1 = plate_box
    xs = np.arange(x0 + step / 2, x1, step)
    ys = np.arange(y0 + step / 2, y1, step)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    m = np.zeros(X.shape, bool)
    for a0, a1, b0, b1 in rects:
        m |= (X >= a0 - c) & (X <= a1 + c) & (Y >= b0 - c) & (Y <= b1 + c)
    if pressed is not None:
        m &= pressed(X, Y)
    return float(m.sum()) * step * step


def concrete_check(run, J, plate, springs, area, rects, c, fjd, n=0):
    """sigma / f_jd of the concrete block at the end of case n (book 3.9.2): the compression force of the springs
    over the effective area."""
    cs = run.case(n)
    am = run.am
    U = cs.u.reshape(-1, 6)
    k = {n: E_C / 0.25 * area[n] for n in springs}
    comp = {n: max(0.0, -U[am.node_index[n], 2]) * k[n] for n in springs}
    N = sum(comp.values())
    nodes = list(springs)
    P = np.array([plate.uv[n] for n in nodes])
    on = np.array([comp[n] > 0 for n in nodes])

    def pressed(X, Y):
        from scipy.spatial import cKDTree
        _, i = cKDTree(P).query(np.c_[X.ravel(), Y.ravel()])
        return on[i].reshape(X.shape)

    box = (plate.gu[0], plate.gu[-1], plate.gv[0], plate.gv[-1])
    A = effective_area(rects, c, box, pressed)
    return N / A / fjd, N, A


def base_plate_compression():
    """8.1, benchmark (8.1.5): column HEB240 (S235) welded (a = 8 mm all round) to a base plate 20 mm with offsets
    100 mm (along the web) and 45 mm (along the flanges), on a block of C20/25 with grout; axial compression.
    The concrete is checked as in the book (3.9.2): the compression force over the effective area, the column
    section widened by c and cut by the area in compression, against f_jd.
    CM (8.1.3): f_jd = beta_j k_j f_ck / gamma_c = 0.67 * 3 * 20 / 1.5 = 26.8 MPa, c = t sqrt(f_y / (3 f_jd)) = 34 mm,
    A_eff = 63 463 mm2, N_Rd = A_eff f_jd = 1701 kN; IDEA CBFEM 1683 kN.

    The anchors take no force in compression and are left out."""
    t, h = 0.020, 0.010
    H, Bf, tw, tf, rr = section("HEB240")
    fjd = 0.67 * 3 * 20e6 / 1.5
    J = Joint("idea-8-1-base-plate-compression")
    xf = (H - tf) / 2
    nx = int(math.ceil(2 * xf / h))
    xl = [-xf + 2 * xf * k / nx for k in range(nx + 1)]
    ny = int(math.ceil(Bf / h))
    yl = [-Bf / 2 + Bf * k / ny for k in range(ny + 1)]
    plate = J.plate("base plate", [0, 0, 0], [1, 0, 0], [0, 1, 0], [-H / 2 - 0.100, H / 2 + 0.100], [-Bf / 2 - 0.045, Bf / 2 + 0.045], t, h,
                    ulines=xl + [-H / 2, H / 2], vlines=yl)
    L = 0.5
    zb = 0.12
    top, bot, web = J.i_member("column", (H, Bf, tw, tf, rr), [0, 0, t / 2], [0, 0, 1], [1, 0, 0], L, h=h,
                               web_lines=xl, flange_lines=yl, axis_lines=[zb], h_axis=lambda z: h if z <= zb else 3 * h)
    a = 0.008
    J.weld(top, top.nodes_on(u=0.0), plate, a, n_welds=2, name="flange weld +x")
    J.weld(bot, bot.nodes_on(u=0.0), plate, a, n_welds=2, name="flange weld -x")
    J.weld(web, web.nodes_on(u=0.0, lo=-xf + h / 2, hi=xf - h / 2), plate, a, n_welds=2, name="web weld")
    springs, area = concrete(J, plate, 0.25)
    ref = J.reference("load", [0, 0, t / 2 + L], sorted(set(top.nodes_on(u=L) + bot.nodes_on(u=L) + web.nodes_on(u=L))))
    J.B.support(ref, ["x", "y", "xx", "yy", "zz"])
    c = t * math.sqrt(235e6 / (3 * fjd))
    rects = [(xf - tf / 2, xf + tf / 2, -Bf / 2, Bf / 2), (-xf - tf / 2, -xf + tf / 2, -Bf / 2, Bf / 2),
             (-H / 2 + tf, H / 2 - tf, -tw / 2, tw / 2)]
    a_cm = effective_area(rects, c, (plate.gu[0], plate.gu[-1], plate.gv[0], plate.gv[-1]))
    cm = 1701e3
    F = -1.3 * cm
    r, R, cs = solve(J, ref, F, comp="fz", steps=20, keep="base_plate_compression")
    gov = governing(cs)
    ratio, N, A = concrete_check(r, J, plate, springs, area, rects, c, fjd)
    Rc = R / ratio                       # the check is linear in the load while all the plate presses
    Rd = min(R, Rc)
    note = (f"concrete: sigma / f_jd = 1 at {Rc / 1e3:.0f} kN (A_eff = {A * 1e6:.0f} mm2, A_CM = {a_cm * 1e6:.0f} mm2, "
            f"c = {c * 1e3:.1f} mm); without the concrete check the {gov[0]} stops the path at {R / 1e3:.0f} kN "
            f"(weld strain {gov[1] * 5:.1f} %, plate strain {gov[2] * 5:.2f} %)")
    return [result("8.1 Base plate HEB240, t = 20 mm, compression", "design resistance N_j,Rd", Rd / 1e3, cm / 1e3, "kN",
                   SRC + "8.1.3, component method", note + ". In pure compression the concrete check equals the CM rule "
                   "by construction; the model checks that column, welds and plate do not govern first", tol=0.05),
            result("8.1 Base plate HEB240, t = 20 mm, compression", "against IDEA StatiCa CBFEM", Rd / 1e3, 1683.0, "kN",
                   SRC + "8.1.5, IDEA StatiCa (another program, not a validation)", tol=0.05)]


def _base_plate_bending(name, N, moments, axis, keep, anchor_y=0.110):
    """The base plate of 8.1 (HEB240, plate 440 x 330 x 20 mm, S235, welds a = 8 mm, C20/25 with grout, f_jd = 26.8
    MPa) with four anchors M20 8.8 (50 mm outside the flanges, 10 mm inside the flange tips: x = +-170, y = +-110
    mm), under a constant axial force N and then a growing moment about `axis` ("y": strong axis, "x": weak axis).
    The Cases are a load history (sequence): N, then N with each moment of `moments`. Returns a list per Case of
    (M, sigma / f_jd, largest anchor force, what stopped the case) and the run."""
    t, h = 0.020, 0.010
    H, Bf, tw, tf, rr = section("HEB240")
    fjd = 0.67 * 3 * 20e6 / 1.5
    J = Joint(name)
    xf = (H - tf) / 2
    nx = int(math.ceil(2 * xf / h))
    xl = [-xf + 2 * xf * k / nx for k in range(nx + 1)]
    ny = int(math.ceil(Bf / h))
    yl = [-Bf / 2 + Bf * k / ny for k in range(ny + 1)]
    anchors = [(x, y) for x in (0.170, -0.170) for y in (anchor_y, -anchor_y)]
    data = bolt("M20", "8.8", plates=[t])
    plate = J.plate("base plate", [0, 0, 0], [1, 0, 0], [0, 1, 0], [-H / 2 - 0.100, H / 2 + 0.100], [-Bf / 2 - 0.045, Bf / 2 + 0.045], t, h,
                    ulines=xl + [-H / 2, H / 2], vlines=yl, holes=[(x, y, data["d0"] / 2) for x, y in anchors], cell=0.020)
    L = 0.5
    zb = 0.12
    top, bot, web = J.i_member("column", (H, Bf, tw, tf, rr), [0, 0, t / 2], [0, 0, 1], [1, 0, 0], L, h=h,
                               web_lines=xl, flange_lines=yl, axis_lines=[zb], h_axis=lambda z: h if z <= zb else 3 * h)
    a = 0.008
    J.weld(top, top.nodes_on(u=0.0), plate, a, n_welds=2, name="flange weld +x")
    J.weld(bot, bot.nodes_on(u=0.0), plate, a, n_welds=2, name="flange weld -x")
    J.weld(web, web.nodes_on(u=0.0, lo=-xf + h / 2, hi=xf - h / 2), plate, a, n_welds=2, name="web weld")
    springs, area = concrete(J, plate, 0.25)
    # anchors: tension only to the ground, free length 8 d + grout + plate (book 3.8)
    La = 8 * data["d"] + 0.030 + t
    for k, (x, y) in enumerate(anchors):
        J.bolt([plate], [k], data, name=f"anchor x = {x * 1e3:+.0f} y = {y * 1e3:+.0f}", ground_dir=1.0, ground_k=data["L_b"] / La)
    ref = J.reference("load", [0, 0, t / 2 + L], sorted(set(top.nodes_on(u=L) + bot.nodes_on(u=L) + web.nodes_on(u=L))))
    B = J.B
    lcN, lcM = B.loadcase("N"), B.loadcase("M")
    B.load("NodeLoad", lcN, node=ref, values={"fz": N})
    B.load("NodeLoad", lcM, node=ref, values={"my" if axis == "y" else "mx": 1.0e3})
    cases = [B.case("N", {lcN: 1.0})] + [B.case(f"N + M {m:.0f} kNm", {lcN: 1.0, lcM: m}) for m in moments]
    J.task(cases, steps=3, sequence=True)
    r = Run(B)
    if idea_welds.RECORD:
        idea_welds.KEEP.setdefault(keep, []).append(dict(run=r, J=J, F=N, R=abs(N), comp="fz", case=len(moments)))
    c = t * math.sqrt(235e6 / (3 * fjd))
    rects = [(xf - tf / 2, xf + tf / 2, -Bf / 2, Bf / 2), (-xf - tf / 2, -xf + tf / 2, -Bf / 2, Bf / 2),
             (-H / 2 + tf, H / 2 - tf, -tw / 2, tw / 2)]
    anchor_rows = {e for bt in J.bolts for e in bt["elements"]}
    out = []
    for n, m in enumerate(moments, start=1):
        cs = r.case(n)
        ratio, Nc, A = concrete_check(r, J, plate, springs, area, rects, c, fjd, n=n)
        cc = cs.quantities["connector_check"]
        fa = max([float(v[2]) for row, v in zip(cc["rows"], cc["values"]) if row in anchor_rows] + [0.0])
        welds = max([float(v[0]) for row, v in zip(cc["rows"], cc["values"]) if row not in anchor_rows] + [0.0])
        lf = cs.attrs.get("load_factor", 1.0)
        # rotation of the base: the rotation of the column top minus the elastic bending of the column (M L / E I)
        rot = float(cs.u.reshape(-1, 6)[r.am.node_index[ref], 4 if axis == "y" else 3])
        hw = H - tf
        I = (2 * Bf * tf * (hw / 2) ** 2 + tw * (hw - tf) ** 3 / 12) if axis == "y" else (2 * tf * Bf ** 3 / 12)
        phi = abs(rot) - m * lf * 1e3 * L / (E_STEEL * I)
        out.append(dict(M=m * lf, ratio=ratio, anchor=fa, weld=welds, stopped=cs.attrs.get("stopped_by"), A=A, phi=phi))
    return out, fjd, data


def _moment_at_limit(rows):
    """The moment where sigma / f_jd reaches 1 (linear between Cases), or where a Case stopped at the limit first."""
    prev = None
    for row in rows:
        if row["stopped"]:
            return row["M"], f"stopped by {row['stopped']}"
        if row["ratio"] >= 1.0:
            if prev is None:
                return row["M"], "concrete"
            M = prev["M"] + (1.0 - prev["ratio"]) / (row["ratio"] - prev["ratio"]) * (row["M"] - prev["M"])
            return M, "concrete: sigma = f_jd"
        prev = row
    return rows[-1]["M"], "no limit reached"


def base_plate_strong_axis():
    """8.2, benchmark (8.2.4): the base plate of 8.1 with four anchors M20 8.8 (anchoring length 300 mm), axial force
    N = -853 kN and a bending moment about the strong axis. CM (Tab. 8.2.1, point 3): M_Rd = 103 kN.m at N = -853 kN;
    IDEA CBFEM at M = 100 kN.m: concrete 99.5 % (sigma 26.7 MPa), anchors 42.2 % (51.7 kN against the concrete core
    breakout of 122.4 kN)."""
    rows, fjd, data = _base_plate_bending("idea-8-2-base-plate-strong-axis", -853e3, [40, 60, 80, 90, 100, 110, 120, 130], "y",
                                          "base_plate_strong_axis")
    M, why = _moment_at_limit(rows)
    at100 = next(rw for rw in rows if abs(rw["M"] - 100) < 1e-6)
    note = (f"{why}; at 100 kN.m: sigma / f_jd = {at100['ratio']:.3f}, largest anchor force {at100['anchor'] / 1e3:.1f} kN, "
            f"welds {at100['weld'] * 100:.0f} %; the concrete breakout of the anchors (EN 1992-4) is not part of the model")
    T = "8.2 Base plate HEB240, N = -853 kN, strong axis"
    return [result(T, "bending resistance M_Rd", M, 103.0, "kN.m", SRC + "Tab. 8.2.1, component method, point 3", note, tol=0.10),
            result(T, "sigma / f_jd at M = 100 kN.m against IDEA StatiCa", at100["ratio"], 0.995, "-",
                   SRC + "8.2.4, IDEA StatiCa (another program, not a validation)", tol=0.10)]


def base_plate_weak_axis():
    """8.3, benchmark (8.3.4): the base plate of 8.2 under N = -708 kN and a bending moment about the weak axis.
    CM (Tab. 8.3.1, point 2): M_Rd = 73 kN.m at N = -708 kN; IDEA CBFEM at M = 73 kN.m: anchors 97.5 % (138.2 kN
    against the concrete cone breakout of 141.7 kN), welds 99.2 %, concrete 85.7 % (23.0 MPa)."""
    rows, fjd, data = _base_plate_bending("idea-8-3-base-plate-weak-axis", -708e3, [40, 60, 73, 80], "x", "base_plate_weak_axis")
    M, why = _moment_at_limit(rows)
    # the Case of 73 kN.m, or the last Case below it when a limit stopped the path earlier
    at73 = max((rw for rw in rows if rw["M"] <= 73 + 1e-6), key=lambda rw: rw["M"])
    note = (f"{why}; at {at73['M']:.1f} kN.m: sigma / f_jd = {at73['ratio']:.3f}, largest anchor force {at73['anchor'] / 1e3:.1f} kN "
            f"(F_t,Rd = {data['F_t_Rd'] / 1e3:.0f} kN), welds {at73['weld'] * 100:.0f} %; the concrete breakout of the anchors "
            "(EN 1992-4) is not part of the model")
    T = "8.3 Base plate HEB240, N = -708 kN, weak axis"
    return [result(T, "bending resistance M_Rd", M, 73.0, "kN.m", SRC + "Tab. 8.3.1, component method, point 2", note, tol=0.10),
            result(T, "anchor force at M = 73 kN.m against IDEA StatiCa", at73["anchor"] / 1e3, 138.2, "kN",
                   SRC + "8.3.4, IDEA StatiCa (another program, not a validation)", tol=0.15)]


def base_plate_stiffness():
    """10.3.2, validation: the column base HEB240 of 8.2 tested in project MERLION (Bajer et al. 2014): plate
    440 x 330 x 20 mm (S235), cast-in anchors 4 x M20 8.8 (50 mm outside the flanges, 20 mm inside the flange tips),
    grout about 30 mm, C20/25, under N = -400 kN and a growing moment about the strong axis. Test: initial stiffness
    10 MNm/rad; CM 29 MNm/rad (the book: CBFEM lower than CM). Here: the secant stiffness M / phi at 40 kNm, phi
    the rotation of the column top minus the elastic bending of the column. The concrete is a Winkler support with
    E_c / 0.25 m; the anchors have the free length 8 d + grout + plate (assumptions of this model)."""
    rows, fjd, data = _base_plate_bending("idea-10-3-base-plate-stiffness", -400e3, [20, 40, 60], "y", "base_plate_stiffness", anchor_y=0.100)
    r40 = next(rw for rw in rows if abs(rw["M"] - 40) < 1e-6)
    S = r40["M"] * 1e3 / r40["phi"]
    T = "10.3 Column base HEB240, N = -400 kN, stiffness"
    note = "; ".join(f"{rw['M']:.0f} kNm: {rw['phi'] * 1e3:.2f} mrad" for rw in rows) + "; CM 29 MNm/rad"
    return [result(T, "secant stiffness S_j at 40 kNm", S / 1e6, 10.0, "MN.m/rad", "Bajer et al. (2014), test MERLION, initial stiffness (" + SRC + "10.3.2)",
                   note + "; a test stiffness scatters, hence the tolerance", tol=0.25)]


BENCHMARKS = [base_plate_compression, base_plate_strong_axis, base_plate_weak_axis, base_plate_stiffness]
