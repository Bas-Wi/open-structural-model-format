"""Column bases of chapter 8 of the verification book of IDEA StatiCa (Wald et al. 2020) as CBFEM models
(osmf_solver.cbfem): the base plate as a plastic Shell on the concrete, the concrete as compression-only Winkler
Ground Springs, and the concrete check of the book (3.9.2) on the result.
"""
from __future__ import annotations

import math

import numpy as np

from osmf_solver.cbfem import Joint, section

from .common import result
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
    for (i, j), n in plate.node.items():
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


def concrete_check(run, J, plate, springs, area, rects, c, fjd):
    """sigma / f_jd of the concrete block at the end of the case (book 3.9.2): the compression force of the springs
    over the effective area."""
    cs = run.case()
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


BENCHMARKS = [base_plate_compression]
