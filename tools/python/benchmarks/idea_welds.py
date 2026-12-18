"""Welded joints of chapter 4 of the verification book of IDEA StatiCa (Wald et al., Benchmark cases for advanced
design of structural steel connections, 2020): CBFEM models made with osmf_solver.cbfem against the component
method of EN 1993-1-8 (the CM values of the book, recalculated here) and, for comparison only, the CBFEM values of
IDEA StatiCa in the book.

Every model: plates as quad4 Shells with von Mises plasticity (S235, plateau slope E/10000), fillet welds as weld
connectors (directional method, elastic-plastic, strain limit 5 %), loaded through a rigid end until the first
limit is reached: 5 % plastic strain in a plate or 5 % plastic strain in a weld. That load is the design
resistance.
"""
from __future__ import annotations

import math

import numpy as np

from osmf_solver.cbfem import Joint, section, weld_strength

from .common import Run, result

SRC = "Wald et al. (2020), IDEA StatiCa verification book, "
FW = weld_strength("S235")                  # f_u / (beta_w gamma_M2) = 360 MPa
PAR = FW / math.sqrt(3)                     # longitudinal, per unit throat area
TRA = FW / math.sqrt(2)                     # transverse, per unit throat area


KEEP = {}                                   # name of the benchmark function -> what its figures need
RECORD = False                              # True: solve() keeps the runs in KEEP (set by the example library)


def solve(J, ref, F, comp="fx", steps=16, keep=None, limit=None, also=None, target=None, **info):
    """Loads the reference node with F (1.3 times the expected resistance) and returns the Run and the resistance.
    also: other components in proportion to F ({"my": 2.0}: a moment 2 F with the force). target: displacement
    control of the loaded DOF up to this value (F is then a reference load larger than the resistance)."""
    B = J.B
    lc = B.loadcase("F")
    B.load("NodeLoad", lc, node=ref, values={comp: F, **{k: v * F for k, v in (also or {}).items()}})
    dof = {"fx": "ux", "fy": "uy", "fz": "uz", "mx": "rx", "my": "ry", "mz": "rz"}[comp]
    J.task([B.case("to the limit", {lc: 1.0})], steps=steps, control=(ref, dof), limit=limit, target=target)
    r = Run(B)
    c = r.case()
    R = abs(F) * c.attrs["load_factor"]
    if keep and RECORD:
        KEEP.setdefault(keep, []).append(dict(run=r, J=J, F=F, R=R, comp=comp, **info))
    return r, R, c


def governing(c):
    """What stopped the path: 'weld', 'plate' or 'none'."""
    cc = c.quantities.get("connector_check")
    w = float(cc["values"][:, 1].max()) / 0.05 if cc is not None else 0.0
    ps = float(c.quantities["shell_plastic_strain"]["values"].max()) / 0.05
    if max(w, ps) < 0.95:
        return "none", w, ps
    return ("weld" if w >= ps else "plate"), w, ps


def lap_joint():
    """4.1, benchmark P150 (4.1.5): two plates 20 mm, plate 1 200 mm wide on plate 2 300 mm wide, two parallel fillet
    welds a = 3 mm, L = 150 mm. CM: 2 L a f_u / (beta_w gamma_M2 sqrt 3) = 187 kN; IDEA CBFEM 183 kN.
    And T150: one transverse fillet weld a = 3 mm along the end of plate 1, 150 mm wide, plates 10 mm:
    CM L a f_u / (beta_w gamma_M2 sqrt 2) = 114 kN, IDEA CBFEM 114 kN."""
    out = []
    # parallel welds
    L, a, t, h = 0.150, 0.003, 0.020, 0.010
    J = Joint("idea-4-1-lap-joint-parallel")
    p2 = J.plate("plate 2", [0, 0, 0], [1, 0, 0], [0, 1, 0], [-0.1, L], [-0.15, 0.15], t, h, ulines=[0, L], vlines=[-0.1, 0.1])
    p1 = J.plate("plate 1", [0, 0, t], [1, 0, 0], [0, 1, 0], [0, L + 0.1], [-0.1, 0.1], t, h, ulines=[0, L])
    for yy in (-0.1, 0.1):
        J.weld(p1, p1.nodes_on(v=yy, lo=0, hi=L), p2, a, n_welds=1, name=f"parallel weld y = {yy * 1e3:+.0f} mm")
    for n in p2.nodes_on(u=-0.1):
        J.B.support(n, ["x", "y", "z", "xx", "yy", "zz"])
    ref = J.reference("load", [L + 0.1, 0, t], p1.nodes_on(u=L + 0.1))
    cm = 2 * L * a * PAR
    r, R, c = solve(J, ref, 1.3 * cm, keep="lap_joint", label="langslassen (P150)")
    gov = governing(c)
    note = f"stopped by {gov[0]} (weld strain {gov[1] * 5:.1f} %, plate strain {gov[2] * 5:.2f} %)"
    out.append(result("4.1 Lap joint P150, parallel welds", "design resistance F_Rd", R / 1e3, cm / 1e3, "kN",
                      SRC + "Tab. 4.1.2, component method (directional method of EN 1993-1-8)", note, tol=0.03))
    out.append(result("4.1 Lap joint P150, parallel welds", "against IDEA StatiCa CBFEM", R / 1e3, 183.0, "kN",
                      SRC + "4.1.5, IDEA StatiCa (another program, not a validation)", tol=0.04))
    # transverse weld
    L, t = 0.150, 0.010
    J = Joint("idea-4-1-lap-joint-transverse")
    p2 = J.plate("plate 2", [0, 0, 0], [1, 0, 0], [0, 1, 0], [-0.1, 0.1], [-0.16, 0.16], t, h, ulines=[0.0], vlines=[-L / 2, L / 2])
    p1 = J.plate("plate 1", [0, 0, t], [1, 0, 0], [0, 1, 0], [-0.1, 0.0], [-L / 2, L / 2], t, h)
    J.weld(p1, p1.nodes_on(u=0.0), p2, a, n_welds=1, name="transverse weld")
    for n in p2.nodes_on(u=0.1):
        J.B.support(n, ["x", "y", "z", "xx", "yy", "zz"])
    ref = J.reference("load", [-0.1, 0, t], p1.nodes_on(u=-0.1))
    cm = L * a * TRA
    r, R, c = solve(J, ref, -1.3 * cm, keep="lap_joint", label="dwarslas (T150)")
    gov = governing(c)
    note = f"stopped by {gov[0]} (weld strain {gov[1] * 5:.1f} %, plate strain {gov[2] * 5:.2f} %)"
    out.append(result("4.1 Lap joint T150, transverse weld", "design resistance F_Rd", R / 1e3, cm / 1e3, "kN",
                      SRC + "Tab. 4.1.2, component method", note, tol=0.03))
    return out


def angle_joint():
    """4.2, benchmark 200 x L80x10 (4.2.5): two angles L80x10 back to back on a gusset plate 10 mm (240 mm wide),
    each angle with a weld a = 3 mm along its heel and its toe, 200 mm long. CM: four longitudinal welds,
    4 L a f_u / (beta_w gamma_M2 sqrt 3) = 499 kN; IDEA CBFEM 457 kN (-9 %): the heel weld is nearer to the line of
    the force and carries more. The force acts in the centroid of the two angles."""
    L, a, tp, h = 0.200, 0.003, 0.010, 0.010
    b, ta = 0.080, 0.010
    e_c = 0.0234                                         # centroid of L80x10 from the heel
    J = Joint("idea-4-2-angle-joint")
    z0 = -0.040                                          # heel (outer face of the outstanding leg)
    zh, zt = z0 + ta / 2, z0 + b                         # weld lines: corner (mid-surfaces) and toe
    gus = J.plate("gusset", [0, 0, 0], [1, 0, 0], [0, 0, 1], [-0.15, L], [-0.12, 0.12], tp, h, ulines=[0.0, L], vlines=[zh, zt])
    ends = []
    for sgn in (1, -1):
        y = sgn * (tp / 2 + ta / 2)
        leg = J.plate(f"angle {'+' if sgn > 0 else '-'} connected leg", [0, y, 0], [1, 0, 0], [0, 0, 1], [0, L + 0.15], [zh, zt], ta, h, ulines=[L])
        out_ = J.plate(f"angle {'+' if sgn > 0 else '-'} outstanding leg", [0, 0, zh], [1, 0, 0], [0, sgn, 0], [0, L + 0.15], [abs(y), tp / 2 + b], ta, h, ulines=[L])
        for n in out_.nodes_on(v=abs(y)):
            J._merge(n, leg.at(J.xyz[n]))
        J.weld(leg, leg.nodes_on(v=zh, lo=0, hi=L), gus, a, n_welds=1, name=f"heel weld {sgn:+d}")
        J.weld(leg, leg.nodes_on(v=zt, lo=0, hi=L), gus, a, n_welds=1, name=f"toe weld {sgn:+d}")
        ends += leg.nodes_on(u=L + 0.15) + out_.nodes_on(u=L + 0.15)
    for n in gus.nodes_on(u=-0.15):
        J.B.support(n, ["x", "y", "z", "xx", "yy", "zz"])
    ref = J.reference("load", [L + 0.15, 0, z0 + e_c], sorted(set(ends)))
    cm = 4 * L * a * PAR
    r, R, c = solve(J, ref, 1.3 * cm, steps=20, keep="angle_joint")
    gov = governing(c)
    note = f"stopped by {gov[0]} (weld strain {gov[1] * 5:.1f} %, plate strain {gov[2] * 5:.2f} %)"
    return [result("4.2 Angle joint 2 x L80x10, welds 200 mm", "design resistance F_Rd", R / 1e3, cm / 1e3, "kN",
                   SRC + "Tab. 4.2.2, component method (equal share of every weld)", note +
                   "; the component method assumes that heel and toe welds share equally; CBFEM finds less", tol=0.10),
            result("4.2 Angle joint 2 x L80x10, welds 200 mm", "against IDEA StatiCa CBFEM", R / 1e3, 457.0, "kN",
                   SRC + "4.2.5, IDEA StatiCa (another program, not a validation)", tol=0.06)]


def fin_plate():
    """4.3, benchmark M175 (4.3.5): fin plate 175 x 15 mm welded to the flange of a HEB400 with a double fillet weld
    a = 3 mm, loaded by a bending moment in its plane at 200 mm from the column face. CM (plastic weld):
    M = 2 a f_u / (beta_w gamma_M2 sqrt 2) h_p^2 / 4 = 11.7 kNm (book 11.6); IDEA CBFEM 11.5 kNm."""
    hp, tp, e, a, h = 0.175, 0.015, 0.200, 0.003, 0.0125
    H, B_, tw, tf, r_ = section("HEB400")
    J = Joint("idea-4-3-fin-plate")
    zf = H / 2                                          # column flange outer face at x = H/2 (column along z)
    xf = zf - tf / 2                                    # flange mid-surface
    nz = int(math.ceil(hp / h))
    zl = [-hp / 2 + hp * k / nz for k in range(nz + 1)]
    fin = J.plate("fin plate", [zf, 0, 0], [1, 0, 0], [0, 0, 1], [0, e], [-hp / 2, hp / 2], tp, h, vlines=zl)
    # column HEB400 along z, flanges normal to x, 0.8 m long
    Lc = 0.8
    top, bot, web = J.i_member("column", "HEB400", [0, 0, -Lc / 2], [0, 0, 1], [1, 0, 0], Lc, h=0.025, axis_lines=[Lc / 2 + z for z in zl])
    J.weld(fin, fin.nodes_on(u=0.0), top, a, n_welds=2, name="double fillet weld")
    for p in (top, bot, web):
        for n in p.nodes_on(u=0.0) + p.nodes_on(u=Lc):
            J.B.support(n, ["x", "y", "z", "xx", "yy", "zz"])
    ref = J.reference("load", [zf + e, 0, 0], fin.nodes_on(u=e))
    cm = 2 * a * TRA * hp * hp / 4
    r, R, c = solve(J, ref, 1.3 * cm, comp="my", steps=20, keep="fin_plate")
    gov = governing(c)
    note = f"stopped by {gov[0]} (weld strain {gov[1] * 5:.1f} %, plate strain {gov[2] * 5:.2f} %)"
    return [result("4.3 Fin plate 175 x 15 on HEB400, in-plane moment", "design resistance M_Rd", R / 1e3, 11.6, "kN.m",
                   SRC + f"Tab. 4.3.2, component method (plastic weld: {cm / 1e3:.2f} kNm here)", note, tol=0.05),
            result("4.3 Fin plate 175 x 15 on HEB400, in-plane moment", "against IDEA StatiCa CBFEM", R / 1e3, 11.5, "kN.m",
                   SRC + "4.3.5, IDEA StatiCa (another program, not a validation)", tol=0.05)]


def welded_beam_column(J, beam, col, e, below, above, af, aw, stiffener=None, h=0.010, hc=0.02, load_comp="fz", beam_fixed_end=False, fix_top=None, beam_lines=(), column_lines=()):
    """An I beam (along x) welded to the flange of an I column (along z): beam flanges with double fillet welds af,
    web with aw (both None: butt welds). Column from z = -below to z = above (beam axis at z = 0), both ends fixed;
    stiffener (t, width from the web face) opposite the beam flanges, or a pair of them (top, bottom; None: none).
    Returns the reference node at the beam end
    (x = column face + e) and the parts."""
    H, Bc, twc, tfc, rc = section(col) if isinstance(col, str) else col
    hb, bb, twb, tfb, rb = section(beam) if isinstance(beam, str) else beam
    xf = H / 2
    hw = hb - tfb
    nz = int(math.ceil(hw / h))
    zl = [-hw / 2 + hw * k / nz for k in range(nz + 1)]
    ny = int(math.ceil(bb / 2 / h))
    yl = [bb / 2 * k / ny for k in range(-ny, ny + 1)]
    xb = min(0.15, e)
    btop, bbot, bweb = J.i_member("beam", (hb, bb, twb, tfb, rb), [xf, 0, 0], [1, 0, 0], [0, 0, 1], e, h=h, web_lines=zl, flange_lines=yl,
                                  axis_lines=[xb, *[x for x in beam_lines if 0 < x < e]], h_axis=lambda x: h if x <= xb else 3 * h)
    Lc = below + above
    zj = (-hw / 2 - 0.1, hw / 2 + 0.1)
    ctop, cbot, cweb = J.i_member("column", (H, Bc, twc, tfc, rc), [0, 0, -below], [0, 0, 1], [1, 0, 0], Lc, h=hc,
                                   axis_lines=[below + z for z in zl] + [below + z for z in zj if -below < z < above] + list(column_lines),
                                   flange_lines=yl, h_axis=lambda z: hc if zj[0] <= z - below <= zj[1] else 2.5 * hc)
    hwc = H - tfc
    if stiffener:
        pair = stiffener if isinstance(stiffener[0], (tuple, list)) or stiffener[0] is None else (stiffener, stiffener)
        for zz, st_ in zip((hw / 2, -hw / 2), pair):
            if st_ is None:
                continue
            ts, wsf = st_
            for sgn in (1, -1):
                ws = min(Bc / 2, twc / 2 + wsf)
                vl = sorted({abs(y) for y in ctop.gv if 0 <= sgn * y <= ws + 1e-9})
                st = J.plate(f"stiffener z = {zz * 1e3:+.0f} side {sgn:+d}", [0, 0, zz], [1, 0, 0], [0, sgn, 0], [-hwc / 2, hwc / 2], [0.0, ws], ts, hc,
                             ulines=list(cweb.gv), vlines=vl)
                for n in st.nodes_on(v=0.0):
                    m = cweb.at(J.xyz[n])
                    if m is not None:
                        J._merge(n, m)
                for f, uu in ((ctop, hwc / 2), (cbot, -hwc / 2)):
                    for n in st.nodes_on(u=uu):
                        m = f.at(J.xyz[n])
                        if m is not None:
                            J._merge(n, m)
    butt = af is None
    J.weld(btop, btop.nodes_on(u=0.0), ctop, af or 0.0, n_welds=2, butt=butt, name="top flange weld")
    J.weld(bbot, bbot.nodes_on(u=0.0), ctop, af or 0.0, n_welds=2, butt=butt, name="bottom flange weld")
    J.weld(bweb, bweb.nodes_on(u=0.0, lo=-hw / 2 + h / 2, hi=hw / 2 - h / 2), ctop, aw or 0.0, n_welds=2, butt=aw is None, name="web weld")
    for p in (ctop, cbot, cweb):
        ends = (p.nodes_on(u=0.0) if below > 1e-9 else []) + p.nodes_on(u=Lc)
        for n in p.nodes_on(u=0.0):
            J.B.support(n, ["x", "y", "z", "xx", "yy", "zz"])
        if (above > 0.3) if fix_top is None else fix_top:
            for n in p.nodes_on(u=Lc):
                J.B.support(n, ["x", "y", "z", "xx", "yy", "zz"])
    ref = J.reference("load", [xf + e, 0, 0], sorted(set(btop.nodes_on(u=e) + bbot.nodes_on(u=e) + bweb.nodes_on(u=e))))
    return ref, dict(btop=btop, bbot=bbot, bweb=bweb, ctop=ctop, cbot=cbot, cweb=cweb)


def beam_to_column():
    """4.4, benchmark IPE270 (4.4.5): IPE270 welded all round (a = 3 mm) to the flange of a HEB400 with stiffeners
    10 x 140 mm opposite the beam flanges, loaded by a shear force at 200 mm from the column face. CM 239 kN
    (book), IDEA CBFEM 244 kN."""
    J = Joint("idea-4-4-beam-to-column")
    ref, parts = welded_beam_column(J, "IPE270", "HEB400", 0.200, 0.5, 0.5, 0.003, 0.003, stiffener=(0.010, 0.140))
    cm = 239e3
    r, R, c = solve(J, ref, -1.3 * cm, comp="fz", steps=20, keep="beam_to_column")
    gov = governing(c)
    note = f"stopped by {gov[0]} (weld strain {gov[1] * 5:.1f} %, plate strain {gov[2] * 5:.2f} %)"
    return [result("4.4 IPE270 welded to HEB400, shear at 200 mm", "design resistance V_Rd", R / 1e3, cm / 1e3, "kN",
                   SRC + "Tab. 4.4.2, component method", note, tol=0.08),
            result("4.4 IPE270 welded to HEB400, shear at 200 mm", "against IDEA StatiCa CBFEM", R / 1e3, 244.0, "kN",
                   SRC + "4.4.5, IDEA StatiCa (another program, not a validation)", tol=0.08)]


def plate_to_box():
    """4.5, benchmark K200/5 (4.5.5): a plate 190 x 5 mm welded across the face of a box section 200 x 200 x 5 mm with
    a double fillet weld a = 3 mm, pulled away from the face. CM: effective width b_eff = 2 t_w + 5 t_f = 35 mm
    (EN 1993-1-8 4.10), welds N = 2 a b_eff f_u / (beta_w gamma_M2 sqrt 2) = 53 kN (the book), plate over the same
    width b_eff t_p f_y = 41 kN (4.10 applies b_eff to the parent material too); IDEA CBFEM 50 kN."""
    a, tp, bp, h = 0.003, 0.005, 0.190, 0.005
    bb = hh = 0.200
    t = 0.005
    J = Joint("idea-4-5-plate-to-box")
    ny = int(math.ceil(bp / h))
    yl = [-bp / 2 + bp * k / ny for k in range(ny + 1)]
    Lc = 0.5
    # column along z; top face normal to x
    top, bot, left, right = J.box_member("column", bb, hh, t, [0, 0, -Lc / 2], [0, 0, 1], [1, 0, 0], Lc, h=0.0125,
                                         face_lines=yl, axis_lines=[Lc / 2 - 0.06, Lc / 2 - 0.02, Lc / 2, Lc / 2 + 0.02, Lc / 2 + 0.06],
                                         h_axis=lambda z: 0.005 if abs(z - Lc / 2) < 0.021 else 0.0125 if abs(z - Lc / 2) < 0.061 else 0.03)
    xf = hh / 2                                       # outer face of the top wall
    pl = J.plate("plate", [xf, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0.15], [-bp / 2, bp / 2], tp, h, vlines=yl)
    J.weld(pl, pl.nodes_on(u=0.0), top, a, n_welds=2, name="double fillet weld")
    for p in (top, bot, left, right):
        for n in p.nodes_on(u=0.0) + p.nodes_on(u=Lc):
            J.B.support(n, ["x", "y", "z", "xx", "yy", "zz"])
    ref = J.reference("load", [xf + 0.15, 0, 0], pl.nodes_on(u=0.15))
    beff = 2 * t + 5 * t
    cm_weld = 2 * a * beff * TRA
    cm = beff * tp * 235e6                      # the plate over the same effective width (EN 1993-1-8 4.10)
    r, R, c = solve(J, ref, 1.6 * cm_weld, steps=24, keep="plate_to_box")
    gov = governing(c)
    note = (f"stopped by {gov[0]} (weld strain {gov[1] * 5:.1f} %, plate strain {gov[2] * 5:.2f} %): the plate yields at its "
            f"ends, over the side walls of the box, where the stiff support draws the load")
    return [result("4.5 Plate 190 x 5 on box 200 x 200 x 5", "design resistance N_Rd", R / 1e3, cm / 1e3, "kN",
                   "EN 1993-1-8 4.10: the plate over b_eff = 2 t_w + 5 t_f = 35 mm, b_eff t_p f_y (derived here)", note +
                   f". The book's analytical model takes the welds over the same width only ({cm_weld / 1e3:.1f} kN); the "
                   "effective width is a simplification, so the comparison is not a strict validation", tol=0.10),
            result("4.5 Plate 190 x 5 on box 200 x 200 x 5", "against IDEA StatiCa CBFEM", R / 1e3, 50.0, "kN",
                   SRC + "4.5.5, IDEA StatiCa (another program, not a validation)",
                   "IDEA's plates are meshed more coarsely, which spreads the strain at the plate ends", tol=0.15)]


BENCHMARKS = [lap_joint, angle_joint, fin_plate, beam_to_column, plate_to_box]
