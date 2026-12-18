"""Beam-to-column joints of chapters 9 to 11 of the verification book of IDEA StatiCa (Wald et al. 2020): column web
panel in shear, stiffness and deformation capacity, as CBFEM models (osmf_solver.cbfem) against the component
method of EN 1993-1-8 and, for comparison only, the CBFEM values of IDEA StatiCa.
"""
from __future__ import annotations

import math

import numpy as np

from osmf_solver.cbfem import E_STEEL, Joint, section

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
    note = f"stopped by {gov[0]} (weld strain {gov[1] * 5:.1f} %, plate strain {gov[2] * 5:.2f} %)"
    return [result("9.1 Eaves joint IPE330 / HEB260, welded", "design resistance M_Rd", R / 1e3, 155.0, "kN.m",
                   SRC + "Tab. 9.1.3, component method (column web panel in shear)", note, tol=0.08),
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
                      f"rotation {phi * 1e3:.2f} mrad at {M / 1e3:.0f} kNm; IDEA CBFEM 82.2 MNm/rad at 132 kNm", tol=0.20))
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


BENCHMARKS = [portal_eaves_welded, eaves_stiffness_welded, eaves_capacity_welded]
