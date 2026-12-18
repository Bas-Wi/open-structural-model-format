"""Beam-to-column joints of chapters 9 to 11 of the verification book of IDEA StatiCa (Wald et al. 2020): column web
panel in shear, stiffness and deformation capacity, as CBFEM models (osmf_solver.cbfem) against the component
method of EN 1993-1-8 and, for comparison only, the CBFEM values of IDEA StatiCa.
"""
from __future__ import annotations

import math

import numpy as np

from osmf_solver.cbfem import E_STEEL, Joint, bolt, default_mesh, section

from .common import result
from .idea_welds import SRC, governing, solve, welded_beam_column


def portal_eaves_welded():
    """9.1, benchmark (9.1.6): portal frame eaves joint, IPE330 welded to a HEB260 (S235) with stiffeners 10 x 160 mm
    opposite the beam flanges, flange welds a = 9 mm, web welds a = 5 mm; the column ends at the beam top flange.
    Load: a shear force at 1 m from the column face (M / V = 1 m). CM 155 kNm (column web panel in shear);
    IDEA CBFEM 154 kNm."""
    J = Joint("idea-9-1-portal-eaves-welded")
    ref, parts = welded_beam_column(J, "IPE330", "HEB260", 1.0, 1.0, (0.330 - 0.0115) / 2, 0.009, 0.005, stiffener=(0.010, 0.160),
                                    h=0.0125, hc=0.02)
    cm = 155e3
    r, R, c = solve(J, ref, -1.3 * cm, comp="fz", steps=20, keep="portal_eaves_welded")
    gov = governing(c)
    stop = "a plastic mechanism (the load stops rising)" if c.attrs.get("completion") == "limit_point" else gov[0]
    note = f"stopped by {stop} (weld strain {gov[1] * 5:.1f} %, plate strain {gov[2] * 5:.2f} %)"
    # EN 1993-1-8 6.2.6.1 for the shell model: the web between the flange mid-planes is the whole shear area
    Hc, Bc, twc, tfc, rc = section("HEB260")
    hb, bb, twb, tfb, rb = section("IPE330")
    ds = hb - tfb
    v_web = 235e6 * twc * (Hc - tfc) / math.sqrt(3)       # plastic shear of the web; the 0.9 of eq. (6.7) is left out
    v_add = min(4 * 0.25 * Bc * tfc ** 2 * 235e6 / ds, (2 * 0.25 * Bc * tfc ** 2 + 2 * 0.25 * 2 * 0.160 * 0.010 ** 2) * 235e6 / ds)
    m_shell = (v_web + v_add) * ds
    return [result("9.1 Eaves joint IPE330 / HEB260, welded", "design resistance M_Rd, shell model panel", R / 1e3, m_shell / 1e3, "kN.m",
                   "derived here: EN 1993-1-8 6.2.6.1 with the shear area of the shell model, t_w (h - t_f) = 2425 mm2, and without the factor 0.9 of eq. (6.7) (a design reduction for the interaction with normal stresses, which the shell model calculates itself); not a strict validation",
                   note + "; the rolled section has A_vc = 3759 mm2 (root radii, flange parts), which the shells do not have", tol=0.08),
            result("9.1 Eaves joint IPE330 / HEB260, welded", "design resistance M_Rd", R / 1e3, 155.0, "kN.m",
                   SRC + "Tab. 9.1.3, component method (column web panel in shear)",
                   "not reproduced: the panel of the shell model has 35 % less shear area than A_vc of the rolled section", tol=0.08),
            result("9.1 Eaves joint IPE330 / HEB260, welded", "against IDEA StatiCa CBFEM", R / 1e3, 154.0, "kN.m",
                   SRC + "9.1.6, IDEA StatiCa (another program, not a validation)", tol=0.08)]


def _inertia(sec):
    """Second moment of area of the shell model of an I section (mid-lines, no root radii)."""
    H, B, tw, tf, r = section(sec)
    hw = H - tf
    return 2 * B * tf * (hw / 2) ** 2 + 2 * B * tf ** 3 / 12 + tw * (hw - tf) ** 3 / 12


def joint_rotation(run, parts, beam, col, e, F, below):
    """Rotation of the joint (rad) of a welded_beam_column model under a vertical force F at e from the column face:
    the rotation of the beam section one beam depth from the face minus the elastic bending of the beam over that
    length, minus the rotation of the column section one column depth below the beam bottom flange plus the
    elastic bending of the column over that length. What is left is the deformation of the panel, the column web
    and flanges and the welds: the joint of EN 1993-1-8."""
    c = run.case()
    am = run.am
    U = c.u.reshape(-1, 6)
    hb, bb, twb, tfb, rb = section(beam)
    hc, bc, twc, tfc, rc = section(col)
    hwb, hwc = hb - tfb, hc - tfc
    xs = hb
    ut = U[am.node_index[parts["btop"].nodes_on(u=xs, lo=-1e-9, hi=1e-9)[0]]]
    ub = U[am.node_index[parts["bbot"].nodes_on(u=xs, lo=-1e-9, hi=1e-9)[0]]]
    th_b = (ut[0] - ub[0]) / hwb
    zs = below - hwb / 2 - hc
    ct = U[am.node_index[parts["ctop"].nodes_on(u=zs, lo=-1e-9, hi=1e-9)[0]]]
    cb = U[am.node_index[parts["cbot"].nodes_on(u=zs, lo=-1e-9, hi=1e-9)[0]]]
    th_c = -(ct[2] - cb[2]) / hwc
    M = abs(F) * e
    th_b -= abs(F) * (e * xs - xs * xs / 2) / (E_STEEL * _inertia(beam)) * np.sign(th_b)
    th_c += M * hc / (E_STEEL * _inertia(col)) * np.sign(th_c)
    return abs(th_b - th_c), M


def _eaves(name, beam, col, af, aw, s, e, h=0.0125, hc=0.02, below=1.0):
    J = Joint(name)
    hb, bb, twb, tfb, rb = section(beam)
    hc_ = section(col)[0]
    zs = below - (hb - tfb) / 2 - hc_
    ref, parts = welded_beam_column(J, beam, col, e, below, (hb - tfb) / 2 + s, af, aw, h=h, hc=hc, fix_top=False,
                                    beam_lines=[hb], column_lines=[zs])
    return J, ref, parts


def eaves_stiffness_welded():
    """10.1, benchmark (10.1.6): eaves joint IPE400 welded to a HEB300 (S235, no stiffeners), flange welds 9 mm, web
    welds 5 mm, the column 150 mm above the beam. CM (Tab. 10.1.1): k1 = 4.7, k2 = k3 = 9.6 (mm),
    S_j,ini = 74.3 MNm/rad at 2/3 M_j,Rd = 123 kNm, M_j,Rd = 185 kNm (column web in compression and tension).
    IDEA CBFEM: 198 kNm, S_j = 82.2 MNm/rad at 132 kNm.

    Here: the joint to the limit under a force at 1 m from the column face, and the same joint loaded to 123 kNm
    for the secant stiffness. The column (1 m below the beam axis) is fixed at its foot. The rotation is that of
    joint_rotation."""
    e, below = 1.0, 1.0
    out = []
    J, ref, parts = _eaves("idea-10-1-eaves-stiffness", "IPE400", "HEB300", 0.009, 0.005, 0.150, e, below=below)
    cm = 185e3
    r, R, c = solve(J, ref, -1.3 * cm / e, comp="fz", steps=20, keep="eaves_stiffness_welded", label="tot de grens")
    gov = governing(c)
    phi_rd, M_rd = joint_rotation(r, parts, "IPE400", "HEB300", e, R, below)
    out.append(result("10.1 Eaves joint IPE400 / HEB300, welded", "design resistance M_j,Rd", M_rd / 1e3, 185.0, "kN.m",
                      SRC + "Tab. 10.1.1, component method",
                      f"stopped by {gov[0]} (weld strain {gov[1] * 5:.1f} %, plate strain {gov[2] * 5:.2f} %); rotation {phi_rd * 1e3:.1f} mrad", tol=0.10))
    out.append(result("10.1 Eaves joint IPE400 / HEB300, welded", "against IDEA StatiCa CBFEM", M_rd / 1e3, 198.0, "kN.m",
                      SRC + "10.1.6, IDEA StatiCa (another program, not a validation)", tol=0.10))
    J, ref, parts = _eaves("idea-10-1-eaves-stiffness-sls", "IPE400", "HEB300", 0.009, 0.005, 0.150, e, below=below)
    F = -123e3 / e
    r, R2, c = solve(J, ref, F, comp="fz", steps=8, keep="eaves_stiffness_welded", label="bij 2/3 M_j,Rd")
    phi, M = joint_rotation(r, parts, "IPE400", "HEB300", e, F * c.attrs["load_factor"], below)
    out.append(result("10.1 Eaves joint IPE400 / HEB300, welded", "secant stiffness S_j at 123 kNm", M / phi / 1e6, 74.3, "MN.m/rad",
                      SRC + "Tab. 10.1.1, component method (S_j,ini)",
                      f"rotation {phi * 1e3:.2f} mrad at {M / 1e3:.0f} kNm; IDEA CBFEM 82.2 MNm/rad at 132 kNm. Not reproduced. Part of it "
                      "is the shell model: the web panel has the shear area t_w (h - t_f) = 3091 mm2 instead of A_vc = 4743 mm2 of "
                      "the rolled section (no root radii), which alone lowers k1 from 4.7 to 3.0 and S_j from 74 to 58 MNm/rad; "
                      "the rest is unexplained (the measure of the rotation is a candidate)", tol=0.20))
    return out


def eaves_capacity_welded():
    """11.1, benchmark (11.1.7): eaves joint HEB260 welded to a HEB300 (S235, no stiffeners), flange welds 11 mm,
    web welds 6 mm. EN 1993-1-8 6.4.3: an unstiffened welded joint has a rotation capacity of at least 15 mrad.
    IDEA CBFEM: 126 kNm at 5 % plastic strain, 135 kNm and 68.6 mrad at 15 %.

    The column is assumed to end 200 mm above the beam (as 11.2) and is fixed 1 m below the beam axis; the force
    acts at 1 m from the column face. The calculation runs to 15 % plastic strain in the plates (welds 5 %)."""
    e, below = 1.0, 1.0
    out = []
    J, ref, parts = _eaves("idea-11-1-eaves-capacity", "HEB260", "HEB300", 0.011, 0.006, 0.200, e, below=below)
    r, R, c = solve(J, ref, -1.3 * 140e3 / e, comp="fz", steps=24, keep="eaves_capacity_welded",
                    limit={"plastic_strain": 0.15}, label="tot 15 % rek")
    gov = governing(c)
    phi, M = joint_rotation(r, parts, "HEB260", "HEB300", e, R, below)
    row = result("11.1 Eaves joint HEB260 / HEB300, welded", "rotation capacity at 15 % plastic strain", phi * 1e3, 15.0, "mrad",
                 "EN 1993-1-8 6.4.3 (lower bound: at least 15 mrad)",
                 f"moment {M / 1e3:.0f} kNm; weld strain {gov[1] * 5:.1f} %; IDEA CBFEM 68.6 mrad at 135 kNm")
    row["ok"] = bool(phi * 1e3 >= 15.0)
    row["tol"] = 0.0
    out.append(row)
    out.append(result("11.1 Eaves joint HEB260 / HEB300, welded", "moment at 15 % against IDEA StatiCa CBFEM", M / 1e3, 135.0, "kN.m",
                      SRC + "Tab. 11.1.1, IDEA StatiCa (another program, not a validation)", tol=0.10))
    return out



def bolted_eaves(name, col, bolt_size="M24", grade="8.8", af=0.008, aw=0.005, stiffener=(0.015, None), above=None, below=1.0,
                 mesh="default"):
    """The bolted eaves joint of 9.2, 10.2 and 11.2: IPE330 with an extended end plate P15 (450 x 200 mm, bolt rows
    50 - 103 - 75 - 75 - 75 mm from the top, gauge 100 mm, ten bolts), the outer face of the beam top flange 91 mm
    below the top of the plate, a rib 10 x 90 mm on the extension, bolted to the flange of the column `col`, with
    stiffeners (t, width from the web face; None: the whole flange) opposite the beam flanges and contact between
    end plate and column flange. The column is fixed `below` m below the beam axis and ends `above` m above the top
    of the beam (None: at the top of the end plate). mesh "default": the CBFEM default of the book (3.2.2), else the
    element size in m. Returns the joint, the reference node at 1 m from the column face, the parts and the beam."""
    Hc, Bc, twc, tfc, rc = section(col)
    hb, bb, twb, tfb, rb = section("IPE330")
    if mesh == "default":
        h, hc, hm = default_mesh(hb, 16), default_mesh(Hc), default_mesh(hb)
    else:
        h = hc = hm = mesh
    tp = 0.015
    c = 0.025
    hwb, hwc = hb - tfb, Hc - tfc
    ztop = hb / 2 + 0.091                         # top of the end plate (beam axis at z = 0)
    zbot = ztop - 0.450
    rows = [ztop - d for d in (0.050, 0.153, 0.228, 0.303, 0.378)]
    gy = (-0.050, 0.050)
    J = Joint(name)
    data = bolt(bolt_size, grade, plates=[tp, tfc], f_u_plate=360e6)
    r = data["d0"] / 2
    zf = (hwb / 2, -hwb / 2)                       # beam flange mid-planes
    xp = Hc / 2 + tp / 2
    ep = J.plate("end plate", [xp, 0, 0], [0, 1, 0], [0, 0, 1], [-0.1, 0.1], [zbot, ztop], tp, h,
                 ulines=[-0.1, -bb / 2, 0.0, bb / 2, 0.1], vlines=[*zf], holes=[(y, z, r) for z in rows for y in gy], cell=c)
    ygrid = [y for y in ep.gu if -bb / 2 - 1e-9 <= y <= bb / 2 + 1e-9]
    zweb = [z for z in ep.gv if zf[1] - 1e-9 <= z <= zf[0] + 1e-9]
    L = 1.0 - tp
    xb = 0.15
    btop, bbot, bweb = J.i_member("beam", (hb, bb, twb, tfb, rb), [Hc / 2 + tp, 0, 0], [1, 0, 0], [0, 0, 1], L, h=h,
                                  web_lines=zweb, flange_lines=ygrid, axis_lines=[xb, 0.090, hb],
                                  h_axis=lambda x: h if x <= hb + 1e-9 else max(3 * h, hm))
    J.weld(btop, btop.nodes_on(u=0.0), ep, af, n_welds=2, name="top flange weld")
    J.weld(bbot, bbot.nodes_on(u=0.0), ep, af, n_welds=2, name="bottom flange weld")
    J.weld(bweb, bweb.nodes_on(u=0.0, lo=zf[1] + h / 2, hi=zf[0] - h / 2), ep, aw, n_welds=2, name="web weld")
    zr = [z for z in ep.gv if z >= zf[0] - 1e-9]
    rib = J.plate("end plate stiffener", [Hc / 2 + tp, 0, 0], [1, 0, 0], [0, 0, 1], [0.0, 0.090], [zf[0], ztop], 0.010, h,
                  ulines=[u for u in btop.gu if u <= 0.090 + 1e-9], vlines=zr)
    J.weld(rib, rib.nodes_on(u=0.0), ep, 0.0, butt=True, name="rib to end plate")
    J.weld(rib, rib.nodes_on(v=zf[0], lo=h / 2), btop, 0.0, butt=True, name="rib to flange")
    top_c = ztop if above is None else hb / 2 + above
    Lc = below + top_c
    hole_u = [below + z for z in rows]
    zs = -hwb / 2 - Hc                             # the column section of joint_rotation
    lines = sorted({below + z for z in (*zf, zbot, ztop, zs) if below + z < Lc - 1e-9} | {u + d for u in hole_u for d in (-c, c)})
    zj = (zbot - 0.1, ztop)
    ctop, cbot, cweb = J.i_member("column", (Hc, Bc, twc, tfc, rc), [0, 0, -below], [0, 0, 1], [1, 0, 0], Lc, h=h,
                                   axis_lines=lines + [below + zj[0]],
                                   flange_lines=[-0.1, -0.075, -0.025, 0.025, 0.075, 0.1, -bb / 2, bb / 2],
                                   h_axis=lambda u: h if u - below >= zs - 1e-9 else max(3 * h, hc),
                                   top_holes=[(u, y, r) for u in hole_u for y in gy], cell=c)
    ts, ws = stiffener
    for zz in zf:
        for sgn in (1, -1):
            wst = Bc / 2 if ws is None else min(Bc / 2, twc / 2 + ws)
            vl = sorted({abs(y) for y in ctop.gv if 0 <= sgn * y <= wst + 1e-9})
            st = J.plate(f"column stiffener z = {zz * 1e3:+.0f} side {sgn:+d}", [0, 0, zz], [1, 0, 0], [0, sgn, 0],
                         [-hwc / 2, hwc / 2], [0.0, wst], ts, h, ulines=list(cweb.gv), vlines=vl)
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
        for n in p.nodes_on(u=0.0):
            J.B.support(n, ["x", "y", "z", "xx", "yy", "zz"])
    J.contact(ep, ctop, name="end plate on column flange")
    k = 0
    for z in rows:
        for y in gy:
            J.bolt([ep, ctop], [k, k], data, name=f"bolt z = {z * 1e3:+.0f} y = {y * 1e3:+.0f}")
            k += 1
    ref = J.reference("load", [Hc / 2 + tp + L, 0, 0], sorted(set(btop.nodes_on(u=L) + bbot.nodes_on(u=L) + bweb.nodes_on(u=L))))
    parts = dict(btop=btop, bbot=bbot, bweb=bweb, ctop=ctop, cbot=cbot, cweb=cweb)
    return J, ref, parts, data


def _bolt_note(J, cs, gov):
    cc = cs.quantities["connector_check"]
    vals = np.asarray(cc["values"])
    util = dict(zip(cc["rows"], vals[:, 0]))
    force = dict(zip(cc["rows"], vals[:, 2]))
    per_bolt = {bt["name"]: max(util.get(e, 0.0) for e in bt["elements"]) for bt in J.bolts}
    ub = max(per_bolt.values())
    top3 = ", ".join(f"{n} {u * 100:.0f} %" for n, u in sorted(per_bolt.items(), key=lambda t: -t[1])[:3])
    ft = max(force.get(e, 0.0) for bt in J.bolts for e in bt["elements"])
    stop = "a plastic mechanism" if cs.attrs.get("completion") == "limit_point" else ("a bolt" if ub > 0.97 else gov[0])
    return (f"stopped by {stop} (bolts {ub * 100:.0f} %, weld strain {gov[1] * 5:.1f} %, plate strain {gov[2] * 5:.2f} %); "
            f"most used bolts: {top3}; largest bolt tension {ft / 1e3:.0f} kN"), ft


def panel_shell_resistance(col, beam="IPE330", stiffener=(0.015, None)):
    """M_j,Rd of the column web panel in shear (EN 1993-1-8 6.2.6.1) for the shell model: shear area t_w (h - t_f)
    (no root radii), without the factor 0.9 of eq. (6.7), with the frame of the flanges and stiffeners (6.8)."""
    Hc, Bc, twc, tfc, rc = section(col)
    hb, bb, twb, tfb, rb = section(beam)
    ds = hb - tfb
    ts, ws = stiffener
    wst = Bc / 2 if ws is None else min(Bc / 2, twc / 2 + ws)
    v_web = 235e6 * twc * (Hc - tfc) / math.sqrt(3)
    mpl_fc = 0.25 * Bc * tfc ** 2 * 235e6
    mpl_st = 0.25 * 2 * wst * ts ** 2 * 235e6
    v_add = min(4 * mpl_fc / ds, (2 * mpl_fc + 2 * mpl_st) / ds)
    return (v_web + v_add) * ds


def portal_eaves_bolted():
    """9.2, benchmark (9.2.6): portal frame eaves joint, IPE330 with an extended end plate P15 (450 x 200 mm, bolt rows
    50-103-75-75-75-73 mm from the top, gauge 50-100-50 mm, ten bolts M24 8.8) bolted to a HEB300 (S235); the outer
    edge of the beam top flange 91 mm below the top of the plate; column stiffeners 15 mm opposite the beam flanges;
    end plate stiffener (rib) 10 x 90 mm on the extension; flange welds 8 mm, web welds 5 mm. Load: a shear force at
    1 m from the column face. CM 204 kNm (column web panel in shear), IDEA CBFEM 199 kNm.

    Assumed where the book does not say: the column ends at the top of the end plate and is fixed 1 m below the beam
    axis; the rib is a rectangle 90 mm long over the height of the extension."""
    J, ref, parts, data = bolted_eaves("idea-9-2-portal-eaves-bolted", "HEB300")
    cm = 204e3
    R0, M, cs = solve(J, ref, -1.3 * cm, comp="fz", steps=20, keep="portal_eaves_bolted")
    gov = governing(cs)
    note, ft = _bolt_note(J, cs, gov)
    return [result("9.2 Eaves joint IPE330 / HEB300, bolted end plate", "design resistance M_Rd", M / 1e3, 204.0, "kN.m",
                   SRC + "Tab. 9.2.2, component method (column web panel in shear)", note, tol=0.10),
            result("9.2 Eaves joint IPE330 / HEB300, bolted end plate", "against IDEA StatiCa CBFEM", M / 1e3, 199.0, "kN.m",
                   SRC + "9.2.6, IDEA StatiCa (another program, not a validation; bolts 88.9 %, welds 87.5 %)", tol=0.10)]


def eaves_stiffness_bolted():
    """10.2, benchmark (10.2.6): the bolted eaves joint of 9.2 on a HEB200 with stiffeners 15 x 95 mm, bolts M24 8.8,
    flange welds 8 mm, web welds 5 mm, the column 200 mm above the beam (column offset s). CM (Tab. 10.2.3): S_j,ini =
    40.2 MNm/rad at 2/3 M_j,Rd = 71 kNm, M_j,Rd = 107 kNm (column web panel in shear). IDEA CBFEM: 105 kNm, S_j,ini =
    39.7 MNm/rad (1.8 mrad at 70 kNm)."""
    out = []
    T = "10.2 Eaves joint IPE330 / HEB200, bolted end plate"
    J, ref, parts, data = bolted_eaves("idea-10-2-eaves-stiffness-bolted", "HEB200", stiffener=(0.015, 0.095), above=0.200)
    r, M, cs = solve(J, ref, -1.3 * 107e3, comp="fz", steps=20, keep="eaves_stiffness_bolted", label="tot de grens")
    gov = governing(cs)
    note, ft = _bolt_note(J, cs, gov)
    m_shell = panel_shell_resistance("HEB200", stiffener=(0.015, 0.095))
    out.append(result(T, "design resistance M_j,Rd", M / 1e3, 107.0, "kN.m", SRC + "Tab. 10.2.3, component method (column web panel in shear)",
                      note + f"; the panel of the shell model (shear area t_w (h - t_f), no root radii, no factor 0.9): {m_shell / 1e3:.0f} kN.m", tol=0.10))
    J, ref, parts, data = bolted_eaves("idea-10-2-eaves-stiffness-bolted-sls", "HEB200", stiffener=(0.015, 0.095), above=0.200)
    F = -71e3
    r, R2, cs = solve(J, ref, F, comp="fz", steps=8, keep="eaves_stiffness_bolted", label="bij 2/3 M_j,Rd")
    phi, Ms = joint_rotation(r, parts, "IPE330", "HEB200", 1.0, F * cs.attrs["load_factor"], 1.0)
    out.append(result(T, "secant stiffness S_j at 71 kNm", Ms / phi / 1e6, 40.2, "MN.m/rad", SRC + "Tab. 10.2.3, component method (S_j,ini)",
                      f"rotation {phi * 1e3:.2f} mrad at {Ms / 1e3:.0f} kNm; IDEA CBFEM 39.7 MNm/rad", tol=0.20))
    return out


def eaves_capacity_bolted():
    """11.2, benchmark (11.2.7): the bolted eaves joint of 10.2 with bolts M27 10.9, flange welds 12 mm, web welds
    6 mm. EN 1993-1-8 6.4.2(2): adequate rotation capacity when the column web panel in shear governs (d / t_w =
    134 / 9 = 15 <= 69 eps); the bolts must not fail first. IDEA CBFEM: 110 kNm and 53.9 mrad at 5 % plastic strain,
    120 kNm and 205 mrad at 15 %, the first bolt row 316 kN against F_t,Rd = 330.5 kN.

    The calculation runs to 15 % plastic strain in the plates; the bolts are checked against F_t,Rd."""
    out = []
    T = "11.2 Eaves joint IPE330 / HEB200, bolted, M27 10.9"
    J, ref, parts, data = bolted_eaves("idea-11-2-eaves-capacity-bolted", "HEB200", bolt_size="M27", grade="10.9", af=0.012, aw=0.006,
                                       stiffener=(0.015, 0.095), above=0.200)
    r, M, cs = solve(J, ref, -1.4 * 120e3, comp="fz", steps=24, keep="eaves_capacity_bolted", limit={"plastic_strain": 0.15},
                     label="tot 15 % rek")
    gov = governing(cs)
    note, ft = _bolt_note(J, cs, gov)
    phi, Mc = joint_rotation(r, parts, "IPE330", "HEB200", 1.0, M, 1.0)
    row = result(T, "rotation capacity at 15 % plastic strain", phi * 1e3, 15.0, "mrad", "EN 1993-1-8 6.4.2(2) with 6.4.3 (at least 15 mrad as a lower bound)",
                 f"moment {M / 1e3:.0f} kNm; " + note + f"; F_t,Rd = {data['F_t_Rd'] / 1e3:.1f} kN; IDEA CBFEM 205 mrad at 120 kNm")
    row["ok"] = bool(phi * 1e3 >= 15.0)
    row["tol"] = 0.0
    out.append(row)
    out.append(result(T, "moment at 15 % against IDEA StatiCa CBFEM", M / 1e3, 120.0, "kN.m", SRC + "Tab. 11.2.1, IDEA StatiCa (another program, not a validation)", tol=0.10))
    return out


BENCHMARKS = [portal_eaves_welded, portal_eaves_bolted, eaves_stiffness_welded, eaves_capacity_welded, eaves_stiffness_bolted,
              eaves_capacity_bolted]
