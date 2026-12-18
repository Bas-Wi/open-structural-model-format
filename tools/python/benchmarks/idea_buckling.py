"""Local buckling of chapter 6 of the verification book of IDEA StatiCa (Wald et al. 2020): beam-to-column joints
with a slender column web panel or a slender web stiffener, by the procedure of the book (section 3.10) for
EN 1993-1-5 Annex B:

1. a materially nonlinear analysis (MNA) to the CBFEM limit gives the load M_ult,k (alpha_ult,k = M_ult,k / M);
2. a linear buckling analysis (LBA) of the same model gives the critical load M_cr (alpha_cr = M_cr / M);
3. lambda_p = sqrt(M_ult,k / M_cr), rho = 1 / (phi + sqrt(phi^2 - lambda_p)) with
   phi = (1 + alpha_p (lambda_p - lambda_p0) + lambda_p) / 2, alpha_p = 0.34, lambda_p0 = 0.8 (Annex B, Tab. B.1 for
   the values the book uses, Fig. 3.10.2);
4. M_Rd = rho M_ult,k / gamma_M1 (gamma_M1 = 1).

The book interpolates M until rho alpha_ult,k = 1; since both analyses are linear in M (MNA: the limit load does
not depend on M; LBA: M_cr does not either), M_Rd follows directly. The checks are against the research model of
the book (RFEM: GMNIA shell model in Dlubal RFEM) and its component method, both independent of IDEA StatiCa.
"""
from __future__ import annotations

import math

from osmf_solver.cbfem import Joint

from .common import Run, result
from .idea_welds import KEEP, SRC, governing, solve, welded_beam_column
from . import idea_welds

ALPHA_P, LAMBDA_P0 = 0.34, 0.8


def rho_annex_b(lam):
    """Reduction factor of EN 1993-1-5 Annex B (B.1) for alpha_p = 0.34, lambda_p0 = 0.8."""
    phi = 0.5 * (1 + ALPHA_P * (lam - LAMBDA_P0) + lam)
    return min(1.0, 1.0 / (phi + math.sqrt(phi * phi - lam)))


def _model(name, beam, col, stiffener, e, below, above, h, hc, fix_top=None):
    J = Joint(name)
    ref, parts = welded_beam_column(J, beam, col, e, below, above, None, None, stiffener=stiffener, h=h, hc=hc, load_comp="my", fix_top=fix_top)
    return J, ref, parts


def buckling_joint(name, beam, col, stiffener, M_guess, e=0.6, below=1.2, above=0.6, h=0.020, hc=0.020, keep=None, M_ult_guess=None):
    """MNA and LBA of a welded beam-to-column joint under a hogging moment at the beam end (bottom flange in
    compression). The column is fixed at its lower end and free at its upper end, so that the whole moment passes
    the panel as a shear force M / z (the one-sided joint of EN 1993-1-8, beta = 1). Returns M_ult,k, M_cr, lambda_p, rho, M_Rd (N.m) and what stopped the MNA."""
    J, ref, parts = _model(name, beam, col, stiffener, e, below, above, h, hc, fix_top=False)
    r, Mult, c = solve(J, ref, 1.6 * (M_ult_guess or M_guess), comp="my", steps=24, keep=keep)
    gov = governing(c)
    J2, ref2, _ = _model(name + "-lba", beam, col, stiffener, e, below, above, h, hc, fix_top=False)
    B = J2.B
    lc = B.loadcase("M")
    B.load("NodeLoad", lc, node=ref2, values={"my": M_guess})
    B.task("linear_buckling", [B.case("M", {lc: 1.0})], modes=1)
    rb = Run(B)
    acr = rb.case().subs[0][0]["load_factor"]
    if keep and idea_welds.RECORD:
        KEEP.setdefault(keep, []).append(dict(run=rb, J=J2, F=M_guess, R=acr * M_guess, comp="my", mode=True))
    Mcr = abs(acr) * M_guess
    lam = math.sqrt(Mult / Mcr)
    rho = rho_annex_b(lam)
    return dict(Mult=Mult, Mcr=Mcr, lam=lam, rho=rho, MRd=rho * Mult, gov=gov, completion=c.attrs.get("completion"))


def critical_moment(name, beam, col, stiffener, M, e=0.6, below=1.2, above=0.6, h=0.020, hc=0.020):
    """M_cr of the joint by a linear buckling analysis only (N.m)."""
    J, ref, _ = _model(name, beam, col, stiffener, e, below, above, h, hc, fix_top=False)
    B = J.B
    lc = B.loadcase("M")
    B.load("NodeLoad", lc, node=ref, values={"my": M})
    B.task("linear_buckling", [B.case("M", {lc: 1.0})], modes=1)
    return abs(Run(B).case().subs[0][0]["load_factor"]) * M


def _note(d):
    g = d["gov"]
    stop = "a plastic mechanism" if d["completion"] == "limit_point" else g[0]
    return (f"M_ult,k = {d['Mult'] / 1e3:.0f} kN.m (stopped by {stop}), M_cr = {d['Mcr'] / 1e3:.0f} kN.m, "
            f"lambda_p = {d['lam']:.3f}, rho = {d['rho']:.3f}")


def slender_column_web():
    """6.2, benchmark IPE600 (6.2.7): IPE600 welded to a built-up column, flanges 250 x 10, web 800 x 4 (h = 820 mm),
    stiffeners 19 mm across the full flange width opposite the beam flanges, S235; pure bending. The column web
    panel buckles in shear. RFEM (GMNIA): M_cr 195 kN.m, M 200 kN.m; CM (EN 1993-1-5 5 and Annex A with the frame of
    EN 1993-1-8 6.2.6.1): M_cr 210, M 220 kN.m. IDEA CBFEM: M_ult,k 285, M_cr 215, M_Rd 189 kN.m.
    Assumed (not in the book): butt welds of the beam, stiffener welds as full strength (merged), column fixed
    1.2 m below the beam axis and free 0.6 m above it, beam 0.6 m long."""
    col = (0.820, 0.250, 0.004, 0.010, 0.0)
    d = buckling_joint("idea-6-2-slender-column-web", "IPE600", col, (0.019, 0.125), 200e3, keep="slender_column_web")
    T = "6.2 Slender column web panel, IPE600"
    n = _note(d)
    return [result(T, "critical moment M_cr", d["Mcr"] / 1e3, 195.0, "kN.m", SRC + "Tab. 6.2.2, research model RFEM (Dlubal RFEM, LBA of a shell model)", n, tol=0.15),
            result(T, "critical moment against CM", d["Mcr"] / 1e3, 210.0, "kN.m", SRC + "Tab. 6.2.2, EN 1993-1-5 Annex A (k_tau of the panel)", n, tol=0.15),
            result(T, "design resistance M_Rd", d["MRd"] / 1e3, 200.0, "kN.m", SRC + "Tab. 6.2.2, research model RFEM (GMNIA)", n, tol=0.10),
            result(T, "design resistance against CM", d["MRd"] / 1e3, 220.0, "kN.m", SRC + "Tab. 6.2.2, component method with EN 1993-1-5", n, tol=0.15),
            result(T, "M_ult,k against IDEA StatiCa CBFEM", d["Mult"] / 1e3, 285.0, "kN.m", SRC + "6.2.7, IDEA StatiCa (another program, not a validation)", n, tol=0.10),
            result(T, "M_Rd against IDEA StatiCa CBFEM", d["MRd"] / 1e3, 189.0, "kN.m", SRC + "6.2.7, IDEA StatiCa (another program, not a validation)", n, tol=0.10)] + [
        result(f"6.2 Slender column web panel, {b}", "critical moment M_cr", critical_moment(f"idea-6-2-slender-column-web-{b.lower()}", b, col, (0.019, 0.125), 200e3) / 1e3,
               ref, "kN.m", SRC + "Tab. 6.2.2, research model RFEM (LBA of a shell model)", "linear buckling analysis only", tol=0.15)
        for b, ref in (("IPE400", 256.0), ("IPE500", 216.0))]


def slender_web_stiffener():
    """6.3, benchmark t3 (6.3.6): beam (flanges 400 x 20, web 600 x 12, h = 640 mm) welded to a column (flanges
    400 x 20, web 560 x 12, h = 600 mm), S235; stiffener opposite the beam top (tension) flange 20 mm, opposite the
    bottom (compression) flange 3 mm, both across the full flange width; pure bending, the thin stiffener buckles.
    RFEM (GMNIA): M_cr 260, M_Rd 290 kN.m. IDEA CBFEM: M_ult,k 594, M_cr 286, M_Rd 304 kN.m. Assumed as in 6.2."""
    beam = (0.640, 0.400, 0.012, 0.020, 0.0)
    col = (0.600, 0.400, 0.012, 0.020, 0.0)
    d = buckling_joint("idea-6-3-slender-web-stiffener", beam, col, ((0.020, 0.200), (0.003, 0.200)), 300e3, keep="slender_web_stiffener",
                       M_ult_guess=500e3)
    T = "6.3 Slender column web stiffener, t = 3 mm"
    n = _note(d)
    return [result(T, "critical moment M_cr", d["Mcr"] / 1e3, 260.0, "kN.m", SRC + "Tab. 6.3.2, research model RFEM (Dlubal RFEM, LBA of a shell model)", n, tol=0.15),
            result(T, "design resistance M_Rd", d["MRd"] / 1e3, 290.0, "kN.m", SRC + "Tab. 6.3.2, research model RFEM (GMNIA)", n, tol=0.10),
            result(T, "M_ult,k against IDEA StatiCa CBFEM", d["Mult"] / 1e3, 594.0, "kN.m", SRC + "6.3.6, IDEA StatiCa (another program, not a validation)", n, tol=0.10),
            result(T, "M_Rd against IDEA StatiCa CBFEM", d["MRd"] / 1e3, 304.0, "kN.m", SRC + "6.3.6, IDEA StatiCa (another program, not a validation)", n, tol=0.10)] + [
        result(f"6.3 Slender column web stiffener, t = {t} mm", "critical moment M_cr",
               critical_moment(f"idea-6-3-slender-web-stiffener-t{t}", beam, col, ((0.020, 0.200), (t / 1e3, 0.200)), 300e3) / 1e3,
               ref, "kN.m", SRC + "Tab. 6.3.2, research model RFEM (LBA of a shell model)", "linear buckling analysis only", tol=0.15)
        for t, ref in ((4, 511.0), (5, 874.0), (6, 1346.0))]


BENCHMARKS = [slender_column_web, slender_web_stiffener]
