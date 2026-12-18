"""Beam-to-column joints of chapters 9 to 11 of the verification book of IDEA StatiCa (Wald et al. 2020): column web
panel in shear, stiffness and deformation capacity, as CBFEM models (osmf_solver.cbfem) against the component
method of EN 1993-1-8 and, for comparison only, the CBFEM values of IDEA StatiCa.
"""
from __future__ import annotations

from osmf_solver.cbfem import Joint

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


BENCHMARKS = [portal_eaves_welded]
