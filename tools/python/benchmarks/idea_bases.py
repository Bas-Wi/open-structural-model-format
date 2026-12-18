"""Column bases of chapter 8 of the verification book of IDEA StatiCa (Wald et al. 2020) as CBFEM models
(osmf_solver.cbfem): the base plate as a plastic Shell on the concrete, the concrete as Ground Springs that take
compression only and no more than the design bearing strength f_jd times their area.
"""
from __future__ import annotations

import math

from osmf_solver.cbfem import E_STEEL, Joint, section

from .common import result
from .idea_welds import SRC, governing, solve

E_C = 30e9                       # C20/25, EN 1992-1-1 Table 3.1


def concrete(J, plate, fjd, depth):
    """Ground springs under every node of `plate`: compression only, elastic with the Winkler stiffness E_c / depth
    per unit area, and capped at f_jd times the tributary area of the node (elastic_plastic without history)."""
    B = J.B
    gu, gv = plate.gu, plate.gv
    wu = [((gu[min(i + 1, len(gu) - 1)] - gu[max(i - 1, 0)]) / 2) for i in range(len(gu))]
    wv = [((gv[min(j + 1, len(gv) - 1)] - gv[max(j - 1, 0)]) / 2) for j in range(len(gv))]
    props = {}
    for (i, j), n in plate.node.items():
        a = wu[i] * wv[j]
        key = round(a * 1e10)
        if key not in props:
            props[key] = B.ground_spring_property(z={"behaviour": "elastic_plastic", "k": E_C / depth * a,
                                                     "yield_pos": 0.0, "yield_neg": fjd * a})
        B.element("ground_spring1", [n], props[key])


def base_plate_compression():
    """8.1, benchmark (8.1.5): column HEB240 (S235) welded (a = 8 mm all round) to a base plate 20 mm with offsets
    100 mm (along the web) and 45 mm (along the flanges), on a block of C20/25 with grout; axial compression.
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
    concrete(J, plate, fjd, 0.25)
    ref = J.reference("load", [0, 0, t / 2 + L], sorted(set(top.nodes_on(u=L) + bot.nodes_on(u=L) + web.nodes_on(u=L))))
    J.B.support(ref, ["x", "y", "xx", "yy", "zz"])
    cm = 1701e3
    r, R, c = solve(J, ref, -1.3 * cm, comp="fz", steps=20, keep="base_plate_compression")
    gov = governing(c)
    lf = c.attrs.get("load_factor", 0.0)
    note = (f"stopped by {gov[0]} (weld strain {gov[1] * 5:.1f} %, plate strain {gov[2] * 5:.2f} %); "
            f"completion {c.attrs.get('completion', '')}, load factor {lf:.3f}")
    return [result("8.1 Base plate HEB240, t = 20 mm, compression", "design resistance N_Rd", R / 1e3, cm / 1e3, "kN",
                   SRC + "8.1.3, component method", note, tol=0.15),
            result("8.1 Base plate HEB240, t = 20 mm, compression", "against IDEA StatiCa CBFEM", R / 1e3, 1683.0, "kN",
                   SRC + "8.1.5, IDEA StatiCa (another program, not a validation)", tol=0.15)]


BENCHMARKS = [base_plate_compression]
