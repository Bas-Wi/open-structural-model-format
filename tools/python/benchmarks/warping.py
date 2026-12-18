"""Benchmarks for warping torsion of Beams (Vlasov) [B30]."""
from __future__ import annotations

import math

from scipy.optimize import brentq

from osmf_solver.builder import Builder
from osmf_solver.sections import parametric

from .common import Run, result

E, NU = 2.1e11, 0.3
G = E / (2 * (1 + NU))
IPE300 = dict(h=0.3, b=0.15, t_w=0.0071, t_f=0.0107)
VLASOV = "Vlasov, thin-walled beams; Trahair (1993), Flexural-Torsional Buckling of Structures, ch. 6"


def _ipe300():
    p = parametric(dict(kind="i_section", **IPE300))
    return p, G * p["i_t"], E * p["i_w"]


def _line(B, prop, L, n, x0=(0.0, 0.0, 0.0)):
    nodes = [B.node(x0[0] + L * i / n, x0[1], x0[2]) for i in range(n + 1)]
    for a, c in zip(nodes[:-1], nodes[1:]):
        B.element("beam2", [a, c], prop)
    return nodes


def warping_constant():
    """The warping constant of the parametric I-section against the steel tables (IPE 300)."""
    p, _, _ = _ipe300()
    return [result("Warping constant IPE 300 (parametric i_section)", "i_w", p["i_w"] * 1e12, 125.9e3, "cm6 x 1e-6",
                   "ArcelorMittal, Sections and Merchant Bars: IPE 300, I_w = 125.9 x 10^3 cm^6", tol=0.005,
                   note="thin-walled value from the flange mid-lines; the table includes the fillets")]


def warping_cantilever():
    """IPE 300 cantilever (4 m) with a torque at the free end: twist at the end and bimoment at the clamped end,
    with warping restrained and free at the clamped end. Exact: theta = T / GJ (L - tanh(kL) / k),
    B(0) = -T tanh(kL) / k, k^2 = GJ / EI_w; without restraint theta = T L / GJ and B = 0."""
    p, GJ, EIw = _ipe300()
    k = math.sqrt(GJ / EIw)
    L, T = 4.0, 1.0e3
    out = []
    for n in (1, 8):
        for restrained in (True, False):
            B = Builder(f"warping-cantilever-{n}-{'restrained' if restrained else 'free'}")
            prop = B.beam_property(B.material(E, NU), B.section_parametric("i_section", **IPE300), warping=True)
            nodes = _line(B, prop, L, n)
            B.support(nodes[0], ["x", "y", "z", "xx", "yy", "zz"] + (["w"] if restrained else []))
            lc = B.loadcase("T")
            B.load("NodeLoad", lc, node=nodes[-1], values={"mx": T})
            B.task("linear_static", [B.case("T", {lc: 1.0})])
            r = Run(B)
            name = f"Warping torsion, cantilever, {n} element{'s' if n > 1 else ''}, warping {'restrained' if restrained else 'free'}"
            th = T / GJ * (L - math.tanh(k * L) / k) if restrained else T * L / GJ
            out.append(result(name, "twist at the free end", r.u(nodes[-1])[3], th, "rad", VLASOV, tol=1e-6))
            if restrained:
                b0 = r.case().quantities["beam_warping"]["values"][0, 0, 0]
                out.append(result(name, "bimoment at the clamped end", b0, -T * math.tanh(k * L) / k, "N.m2", VLASOV, tol=1e-6))
    return out


def warping_channel():
    """Channel cantilever (explicit Section with a shear centre 40 mm behind the web), vertical load at the free
    end through the centroid: the load is eccentric to the shear centre and twists the beam. Exact twist as for a
    torque P y_s; the shear centre deflects P L^3 / 3 EI, the centroid
    that plus its rotation about the shear centre."""
    L, P, n = 3.0, 1.0e4, 6
    A, iy, iz, it, iw, ys = 3.22e-3, 1.91e-5, 1.48e-6, 1.19e-7, 9.07e-9, -0.040
    GJ, EIw = G * it, E * iw
    k = math.sqrt(GJ / EIw)
    B = Builder("warping-channel")
    sec = B.section("Channel", area=A, i_y=iy, i_z=iz, i_t=it, i_w=iw, shear_centre=[ys, 0.0])
    prop = B.beam_property(B.material(E, NU), sec, element_type="beam_no_shear", warping=True)
    nodes = _line(B, prop, L, n)
    B.support(nodes[0], ["x", "y", "z", "xx", "yy", "zz", "w"])
    lc = B.loadcase("P")
    B.load("NodeLoad", lc, node=nodes[-1], values={"fz": -P})
    B.task("linear_static", [B.case("P", {lc: 1.0})])
    r = Run(B)
    T = P * ys        # torque about the shear centre of fz = -P at the centroid: -(fz) y_s
    th = T / GJ * (L - math.tanh(k * L) / k)
    return [result("Warping torsion, channel cantilever, load through the centroid", "twist at the free end", r.u(nodes[-1])[3], th, "rad",
                   VLASOV + "; torque P y_s about the shear centre", tol=1e-6),
            result("Warping torsion, channel cantilever, load through the centroid", "deflection of the centroid at the free end", r.u(nodes[-1])[2],
                   -P * L ** 3 / (3 * E * iy) - ys * th, "m", "Euler-Bernoulli P L^3 / 3 EI at the shear centre, plus the twist times y_s", tol=1e-6)]


def warping_distributed_torque():
    """IPE 300, 6 m, fork supports (twist held, warping free), uniform torque m along the beam, applied as Beam
    Line Loads on 2 and on 6 elements, the middle node shared by two collinear elements: twist and bimoment at
    midspan. Exact: theta = m / GJ (L^2 / 8 + (1 / cosh(kL/2) - 1) / k^2), B = m / k^2 (1 - 1 / cosh(kL/2)).
    With the warping released at the end of the first half, the two halves warp freely there: B = 0."""
    p, GJ, EIw = _ipe300()
    k = math.sqrt(GJ / EIw)
    L, m = 6.0, 1.0e3
    out = []
    for n in (2, 6):
        for release in ((False, True) if n == 2 else (False,)):
            B = Builder(f"warping-torque-{n}{'-released' if release else ''}")
            mat, sec = B.material(E, NU), B.section_parametric("i_section", **IPE300)
            prop = B.beam_property(mat, sec, warping=True)
            prop_r = B.beam_property(mat, sec, warping=True, releases_j={"w": "released"}) if release else prop
            nodes = [B.node(L * i / n, 0, 0) for i in range(n + 1)]
            els = [B.element("beam2", [a, c], prop_r if (release and i == 0) else prop) for i, (a, c) in enumerate(zip(nodes[:-1], nodes[1:]))]
            B.support(nodes[0], ["x", "y", "z", "xx"])
            B.support(nodes[-1], ["y", "z", "xx"])
            lc = B.loadcase("m")
            for e in els:
                B.load("BeamLineLoad", lc, beam=e, coordinate_system="local", values_start={"mx": m})
            B.task("linear_static", [B.case("m", {lc: 1.0})])
            r = Run(B)
            mid = nodes[n // 2]
            bw = r.case().quantities["beam_warping"]["values"]
            name = f"Warping torsion, fork supports, uniform torque, {n} elements" + (", warping released at midspan" if release else "")
            if release:
                out.append(result(name, "bimoment at midspan (end of the first element)", bw[0, -1, 0] / 1e3 + 1.0, 1.0, "kN.m2 + 1", "free warping: B = 0", tol=1e-9))
                continue
            th = m / GJ * (L * L / 8 + (1 / math.cosh(k * L / 2) - 1) / (k * k))
            out.append(result(name, "twist at midspan", r.u(mid)[3], th, "rad", VLASOV, tol=1e-6))
            out.append(result(name, "bimoment at midspan", bw[n // 2 - 1, -1, 0], m / k ** 2 * (1 - 1 / math.cosh(k * L / 2)), "N.m2", VLASOV, tol=1e-6))
    return out


def torsional_frequency():
    """IPE 300, 6 m, fork supports, bending held: the first torsional frequency with warping stiffness and
    warping inertia, omega^2 = (GJ (pi/L)^2 + EI_w (pi/L)^4) / (rho I_p + rho I_w (pi/L)^2) (Vlasov)."""
    p, GJ, EIw = _ipe300()
    rho, L = 7850.0, 6.0
    lam = math.pi / L
    ref = math.sqrt((GJ * lam ** 2 + EIw * lam ** 4) / (rho * (p["i_y"] + p["i_z"]) + rho * p["i_w"] * lam ** 2)) / (2 * math.pi)
    out = []
    for n in (16, 32):           # the polar inertia is interpolated linearly: the frequency converges as 1/n^2
        B = Builder(f"warping-torsion-frequency-{n}", global_restraints={"x": "fixed", "y": "fixed", "z": "fixed", "yy": "fixed", "zz": "fixed"})
        prop = B.beam_property(B.material(E, NU, density=rho), B.section_parametric("i_section", **IPE300), warping=True)
        nodes = _line(B, prop, L, n)
        for nd in (nodes[0], nodes[-1]):
            B.support(nd, ["xx"])
        B.task("modal", [B.case("modes", {})], modes=1)
        r = Run(B)
        f = r.case().subs[0][0]["frequency"]
        out.append(result(f"Torsional frequency IPE 300 with warping, {n} elements", "first frequency", f, ref, "Hz", VLASOV, tol=0.005))
    return out


def _mcr_fixed_warping(L, EIz, GJ, EIw):
    """Elastic critical moment, uniform moment, lateral bending pinned and warping fixed at both ends: the
    symmetric root of EI_w theta'''' - GJ theta'' - M^2 / EI_z theta = 0 with theta = theta' = 0 at the ends."""
    k2 = GJ / EIw

    def f(M):
        c = M * M / (EIz * EIw)
        a = math.sqrt((k2 + math.sqrt(k2 * k2 + 4 * c)) / 2)
        b = math.sqrt((-k2 + math.sqrt(k2 * k2 + 4 * c)) / 2)
        return a * math.tanh(a * L / 2) + b * math.tan(b * L / 2)
    # the first root lies where b L / 2 passes between pi/2 and pi
    lo = None
    M = 1.0
    prev = None
    while M < 1e12:
        c = M * M / (EIz * EIw)
        b = math.sqrt((-k2 + math.sqrt(k2 * k2 + 4 * c)) / 2)
        if b * L / 2 > math.pi / 2 + 1e-9:
            v = f(M)
            if prev is not None and prev[1] * v < 0 and b * L / 2 < math.pi:
                return brentq(f, prev[0], M)
            prev = (M, v)
        M *= 1.01
    raise ValueError(lo)


def lateral_torsional_buckling():
    """IPE 300, 6 m, uniform moment, fork supports: elastic critical moment in linear_buckling.
    Warping free: M_cr = pi / L sqrt(EI_z GJ (1 + pi^2 EI_w / (GJ L^2))) (Timoshenko & Gere 1961, 6.2).
    Warping restrained at both ends: the exact root of the differential equation."""
    p, GJ, EIw = _ipe300()
    EIz = E * p["i_z"]
    L, M = 6.0, 1.0e3
    out = []
    for restrained in (False, True):
        ref = (_mcr_fixed_warping(L, EIz, GJ, EIw) if restrained else
               math.pi / L * math.sqrt(EIz * GJ * (1 + math.pi ** 2 * EIw / (GJ * L * L))))
        for n in (8, 16):
            B = Builder(f"warping-ltb-{n}-{'restrained' if restrained else 'free'}")
            prop = B.beam_property(B.material(E, NU), B.section_parametric("i_section", **IPE300), element_type="beam_no_shear", warping=True)
            nodes = _line(B, prop, L, n)
            w = ["w"] if restrained else []
            B.support(nodes[0], ["x", "y", "z", "xx"] + w)
            B.support(nodes[-1], ["y", "z", "xx"] + w)
            lc = B.loadcase("M")
            B.load("NodeLoad", lc, node=nodes[0], values={"my": M})
            B.load("NodeLoad", lc, node=nodes[-1], values={"my": -M})
            B.task("linear_buckling", [B.case("M", {lc: 1.0})], modes=1)
            r = Run(B)
            lam = r.case().subs[0][0]["load_factor"]
            src = "Timoshenko & Gere (1961), Theory of Elastic Stability, 6.2" if not restrained else \
                "exact root of EI_w theta'''' - GJ theta'' - M^2/EI_z theta = 0, theta = theta' = 0 at the ends (derived)"
            out.append(result(f"Lateral torsional buckling IPE 300, uniform moment, warping {'restrained' if restrained else 'free'}, {n} elements",
                              "critical moment", lam * M / 1e3, ref / 1e3, "kN.m", src, tol=0.002))
    return out


BENCHMARKS = [warping_constant, warping_cantilever, warping_channel, warping_distributed_torque, torsional_frequency, lateral_torsional_buckling]
