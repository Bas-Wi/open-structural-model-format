"""Hollow section joints of chapter 7 of the verification book of IDEA StatiCa (Wald et al. 2020): welded joints of
square hollow sections (SHS) as CBFEM models (osmf_solver.cbfem) against the failure mode method (FMM) of
prEN 1993-1-8:2020 section 9.5 (also ISO 14346, Wardenier et al. 2010), recalculated here, and for comparison only
the CBFEM values of IDEA StatiCa.

The resistance is the load at the first of 5 % plastic strain and a deformation of the chord face of 3 % of the
chord width b0 (Lu et al. 1994), the deformation limit on which the FMM for chord face failure is based. The chord
face deformation is measured as the displacement of the centre of the face under the brace relative to the corner
of the chord at the same section (the out-of-plane deformation of the connecting face).
"""
from __future__ import annotations

import math

from osmf_solver.cbfem import Joint, default_mesh

from . import idea_welds
from .common import Run, result
from .idea_welds import SRC, solve

FY = 275e6           # S275 of the book (Tab. 7.2.2)


def chord_face_failure(b0, t0, b1, h1, theta=90.0, fy=FY):
    """Chord face failure of a T, Y or X joint of RHS, prEN 1993-1-8:2020 eq. (7.2.1 of the book), C_f = 1,
    Q_f = 1 (no chord stress), gamma_M5 = 1; the same as EN 1993-1-8:2005 Table 7.11 with k_n = 1."""
    beta, eta = b1 / b0, h1 / b0
    s = math.sin(math.radians(theta))
    return fy * t0 * t0 / ((1 - beta) * s) * (2 * eta / s + 4 * math.sqrt(1 - beta))


def shs_joint(name, b0, t0, b1, t1, kind="T", L0=1.0, L1=0.4, h0=None, h1=None, keep=None, label=None):
    """A brace SHS b1/t1 welded (butt welds) at 90 degrees to the top face (and for kind "X" also to the bottom face)
    of an SHS chord b0/t0 of length L0 along x, centred on the brace axis. T: the chord fixed at both ends, the
    brace loaded in compression at its end. X: the braces loaded in compression against each other, the chord fixed
    at one end only (no force passes it). Returns the resistance (N) per brace and the case."""
    J = Joint(name, steel="S275")
    h0 = h0 or default_mesh(b0, 16)        # 16 elements on the largest wall of the RHS (book 3.2.2)
    h1 = h1 or default_mesh(b1, 16)
    zc = (b0 - t0) / 2
    braces = []
    for sgn in ((1,) if kind == "T" else (1, -1)):
        br = J.box_member(f"brace {'top' if sgn > 0 else 'bottom'}", b1, b1, t1, [0, 0, sgn * zc], [0, 0, sgn], [1, 0, 0], L1, h=h1,
                          axis_lines=[2 * b1], h_axis=lambda u: h1 if u <= 2 * b1 else 3 * h1)
        braces.append((sgn, br))
    btop, bbot, bl, brt = braces[0][1]
    ylines = list(btop.gv)                 # across the chord face (y)
    xlines = list(bl.gv)                   # along the chord (x)
    zone = (b1 / 2 + b0, )
    top, bot, left, right = J.box_member("chord", b0, b0, t0, [-L0 / 2, 0, 0], [1, 0, 0], [0, 0, 1], L0, h=h0,
                                         axis_lines=[L0 / 2 + x for x in xlines] + [L0 / 2 - zone[0], L0 / 2 + zone[0]],
                                         face_lines=ylines, bottom_lines=ylines if kind == "X" else (),
                                         h_axis=lambda u: h0 if abs(u - L0 / 2) <= zone[0] + 1e-9 else 3 * h0)
    faces = {1: top, -1: bot}
    for sgn, walls in braces:
        for w in walls:
            J.weld(w, w.nodes_on(u=0.0), faces[sgn], 0.0, butt=True, name=f"butt weld {w.name}")
    supports = [0.0, L0] if kind == "T" else [0.0]
    for p in (top, bot, left, right):
        for uu in supports:
            for n in p.nodes_on(u=uu):
                J.B.support(n, ["x", "y", "z", "xx", "yy", "zz"])
    W0 = (b0 - t0) / 2
    centre = top.nodes_on(u=L0 / 2, lo=-1e-9, hi=1e-9)[0]
    corner = top.nodes_on(u=L0 / 2, lo=W0 - 1e-9, hi=W0 + 1e-9)[0]
    sgn, walls = braces[0]
    ends = sorted(set(sum((w.nodes_on(u=L1) for w in walls), [])))
    ref = J.reference("load", [0, 0, zc + L1], ends)
    if kind == "X":
        sgn2, walls2 = braces[1]
        ends2 = sorted(set(sum((w.nodes_on(u=L1) for w in walls2), [])))
        ref2 = J.reference("load bottom", [0, 0, -zc - L1], ends2)
    Nf = chord_face_failure(b0, t0, b1, b1)
    lim = {"deformation": {"nodes": [centre, corner], "dof": "uz", "value": 0.03 * b0}}
    if kind == "X":
        B = J.B
        lc = B.loadcase("F")
        F = -1.5 * Nf
        B.load("NodeLoad", lc, node=ref, values={"fz": F})
        B.load("NodeLoad", lc, node=ref2, values={"fz": -F})
        J.task([B.case("to the limit", {lc: 1.0})], steps=30, control=(ref, "uz"), limit=lim)
        r = Run(B)
        c = r.case()
        R = abs(F) * c.attrs["load_factor"]
        if keep and idea_welds.RECORD:
            idea_welds.KEEP.setdefault(keep, []).append(dict(run=r, J=J, F=F, R=R, comp="fz", label=label))
    else:
        r, R, c = solve(J, ref, -1.5 * Nf, comp="fz", steps=30, keep=keep, limit=lim, label=label)
    return R, c, Nf


def _stop(c):
    s = c.attrs.get("stopped_by", "")
    if s.startswith("deformation"):
        return "the chord face deformation of 3 % b0"
    if s.startswith("plastic"):
        return "5 % plastic strain"
    return "a plastic mechanism" if c.attrs.get("completion") == "limit_point" else (s or c.attrs.get("completion", "?"))


def shs_t_joint():
    """7.2.2, benchmark example 1: T joint, chord SHS 200/6.3, brace SHS 70/8.0 at 90 degrees, S275, butt welds,
    brace in compression. FMM (chord face failure) 65.9 kN, IDEA CBFEM 63.0 kN.
    Assumed: the chord 1 m long, fixed at both ends; the brace 0.4 m long."""
    R, c, Nf = shs_joint("idea-7-2-2-shs-t-joint", 0.200, 0.0063, 0.070, 0.008, keep="shs_t_joint")
    T = "7.2.2 T joint SHS 70/8 on SHS 200/6.3"
    note = f"stopped by {_stop(c)}"
    return [result(T, "design resistance N_Rd", R / 1e3, Nf / 1e3, "kN",
                   "prEN 1993-1-8:2020 9.5, chord face failure (" + SRC + "Tab. 7.2.3: 65.9 kN)", note, tol=0.10),
            result(T, "against IDEA StatiCa CBFEM", R / 1e3, 63.0, "kN", SRC + "Tab. 7.2.3, IDEA StatiCa (another program, not a validation)", tol=0.10)]


def shs_x_joint():
    """7.2.3, benchmark example 1: X joint, chord SHS 200/6.3, braces SHS 140/12.5 at 90 degrees, S275, butt welds,
    braces in compression. FMM (chord face failure) 130.6 kN, IDEA CBFEM 131.6 kN.
    Assumed: the chord 1 m long, fixed at one end; the braces 0.4 m long."""
    R, c, Nf = shs_joint("idea-7-2-3-shs-x-joint", 0.200, 0.0063, 0.140, 0.0125, kind="X", keep="shs_x_joint")
    T = "7.2.3 X joint SHS 140/12.5 on SHS 200/6.3"
    note = f"stopped by {_stop(c)}"
    return [result(T, "design resistance N_Rd", R / 1e3, Nf / 1e3, "kN",
                   "prEN 1993-1-8:2020 9.5, chord face failure (" + SRC + "Tab. 7.2.5: 130.6 kN)", note, tol=0.10),
            result(T, "against IDEA StatiCa CBFEM", R / 1e3, 131.6, "kN", SRC + "Tab. 7.2.5, IDEA StatiCa (another program, not a validation)", tol=0.10)]


def rhs_on_i_chord():
    """7.4.5, benchmark (Tab. 7.4.1 example a7): RHS 140 x 70 x 10 brace (140 mm along the chord) welded with fillet
    welds a = 10 mm all round to the top flange of an IPE270 chord, S235, brace in compression. Failure mode method
    of EN 1993-1-8:2005 7.6 (chord web failure): N = f_y t_w b_w, b_w = h_1 + 5 (t_f + r) = 266 mm: 413 kN (Tab.
    7.4.3); IDEA CBFEM 431 kN (7.4.5), full yielding of the chord web.
    Assumed: the chord 0.8 m long, fixed at both ends; the brace 0.4 m long."""
    J = Joint("idea-7-4-rhs-on-i-chord")
    H, Bf, tw, tf, r = 0.270, 0.135, 0.0066, 0.0102, 0.015
    b1, h1, t1 = 0.070, 0.140, 0.010
    L0, L1 = 0.8, 0.4
    hb = default_mesh(h1, 16)              # 16 elements on the largest wall of the RHS (book 3.2.2)
    zf = (H - tf) / 2
    walls = J.box_member("brace", b1, h1, t1, [0, 0, zf], [0, 0, 1], [1, 0, 0], L1, h=hb, axis_lines=[0.2],
                         h_axis=lambda u: hb if u <= 0.2 else 3 * hb)
    bt, bb_, bl, br = walls
    xlines, ylines = list(bl.gv), list(bt.gv)
    hc = default_mesh(H)                   # 8 elements over the section height, 10 to 50 mm (book 3.2.2)
    zone = 0.2
    ctop, cbot, cweb = J.i_member("chord", (H, Bf, tw, tf, r), [-L0 / 2, 0, 0], [1, 0, 0], [0, 0, 1], L0, h=hc,
                                   flange_lines=ylines, axis_lines=[L0 / 2 + x for x in xlines] + [L0 / 2 - zone, L0 / 2 + zone],
                                   h_axis=lambda u: hc if abs(u - L0 / 2) <= zone + 1e-9 else 3 * hc)
    for w in walls:
        J.weld(w, w.nodes_on(u=0.0), ctop, 0.010, n_welds=1, name=f"fillet weld {w.name}")
    for p in (ctop, cbot, cweb):
        for n in p.nodes_on(u=0.0) + p.nodes_on(u=L0):
            J.B.support(n, ["x", "y", "z", "xx", "yy", "zz"])
    ends = sorted(set(sum((w.nodes_on(u=L1) for w in walls), [])))
    ref = J.reference("load", [0, 0, zf + L1], ends)
    bw = min(h1 + 5 * (tf + r), 2 * t1 + 10 * (tf + r))
    Nfm = 235e6 * tw * bw
    run, R, c = solve(J, ref, -1.5 * Nfm, comp="fz", steps=24, keep="rhs_on_i_chord")
    T = "7.4 RHS 140x70x10 on an IPE270 chord"
    note = f"stopped by {_stop(c)}"
    return [result(T, "design resistance N_Rd", R / 1e3, Nfm / 1e3, "kN",
                   "EN 1993-1-8:2005 7.6, chord web failure, b_w = h1 + 5 (t_f + r) (" + SRC + "Tab. 7.4.3 a7: 413 kN)",
                   note + "; the shell model has no root radius r", tol=0.10),
            result(T, "against IDEA StatiCa CBFEM", R / 1e3, 431.0, "kN", SRC + "7.4.5, IDEA StatiCa (another program, not a validation)", tol=0.10)]


BENCHMARKS = [shs_t_joint, shs_x_joint, rhs_on_i_chord]
