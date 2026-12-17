"""Benchmarks for the concrete building blocks: tendon forces, equivalent prestress loads, shrinkage."""
from __future__ import annotations

import math

import numpy as np

from osmf_solver import concrete
from osmf_solver.builder import Builder

from .common import Run, result

EC2 = "EN 1992-1-1:2004"


def tendon_losses():
    """Friction along a parabolic tendon and anchor slip, against the closed forms."""
    L, f, P0, mu, k = 30.0, 0.9, 3.0e6, 0.19, 0.005
    xs = np.linspace(0, L, 601)
    pts = np.array([[x, 0.0, -4 * f * x * (L - x) / L ** 2] for x in xs])
    x, P = concrete.tendon_force(pts, P0, mu, k)
    # exact angle of the parabola between the ends: atan(4f/L) at each end
    theta = 2 * math.atan(4 * f / L)
    ref = P0 * math.exp(-mu * (theta + k * x[-1]))
    out = [result("Tendon, parabola, jacked at one end", "force at the far end", P[-1], ref, "N", "P0 exp(-mu (theta + k x))", tol=1e-4)]
    x2, P2 = concrete.tendon_force(pts, P0, mu, k, jacking_end="both")
    ref_mid = P0 * math.exp(-mu * (theta / 2 + k * x[-1] / 2))
    out.append(result("Tendon, parabola, jacked at both ends", "force at midspan", P2[300], ref_mid, "N", "symmetry", tol=1e-4))
    # anchor slip on a straight tendon with wobble only: nearly linear loss p per metre
    Ls, slip, ea = 60.0, 0.006, 195e9 * 0.0021
    xs = np.linspace(0, Ls, 1201)
    pts = np.array([[x, 0, 0] for x in xs])
    kk = 0.002
    x3, P3 = concrete.tendon_force(pts, P0, mu, kk, slip, ea=ea)
    p = P0 * mu * kk                                # loss per metre at the anchor
    ls_lin = math.sqrt(slip * ea / p)
    # exact for the exponential: solve 2 int_0^ls (P(x) - P(ls)) dx = slip EA
    a = mu * kk
    lo, hi = 0.0, Ls
    for _ in range(100):
        m = 0.5 * (lo + hi)
        area = 2 * P0 * ((1 - math.exp(-a * m)) / a - m * math.exp(-a * m))
        lo, hi = (m, hi) if area < slip * ea else (lo, m)
    ls = 0.5 * (lo + hi)
    out.append(result("Tendon, anchor slip 6 mm", "force at the anchor after slip", P3[0], 2 * P0 * math.exp(-a * ls) - P0, "N", "closed form", tol=1e-4))
    out.append(result("Tendon, anchor slip 6 mm", "length over which the slip acts", x3[np.argmax(P3)], ls, "m", "closed form", tol=0.005))
    out.append(result("Tendon, anchor slip 6 mm", "same length, linear loss formula sqrt(slip EA / p)", x3[np.argmax(P3)], ls_lin, "m", "textbook approximation", tol=0.02))
    return out


def prestressed_beam():
    """Simply supported beam with a parabolic tendon without friction: the equivalent forces must give the
    camber of the balanced load w = 8 P f / L^2."""
    L, f, P0, E, b, h = 20.0, 0.4, 2.0e6, 3.3e10, 0.5, 1.2
    A, I = b * h, b * h ** 3 / 12
    nel = 40
    B = Builder("concrete-prestressed-beam", global_restraints={"y": "fixed", "xx": "fixed", "zz": "fixed"})
    prop = B.beam_property(B.material(E, 0.2), B.section(area=A, i_y=I, i_z=h * b ** 3 / 12, i_t=0.1, shear_area_y=1e4 * A, shear_area_z=1e4 * A))
    ns = [B.node(L * i / nel, 0, 0) for i in range(nel + 1)]
    B.support(ns[0], ("x", "z"))
    B.support(ns[-1], ("z",))
    for i in range(nel):
        B.element("beam2", [ns[i], ns[i + 1]], prop)
    pts = np.array([[L * i / nel, 0.0, -4 * f * (i / nel) * (1 - i / nel)] for i in range(nel + 1)])
    x, P = concrete.tendon_force(pts, P0)
    F = concrete.tendon_point_forces(pts, P)
    lc = B.loadcase("prestress", category="prestress")
    for i, n in enumerate(ns):
        ecc = pts[i] - np.array([L * i / nel, 0, 0])
        M = np.cross(ecc, F[i])
        B.load("NodeLoad", lc, node=n, values={"fx": float(F[i][0]), "fz": float(F[i][2]), "my": float(M[1])})
    B.task("linear_static", [B.case("prestress", {lc: 1.0})])
    r = Run(B)
    w = 8 * P0 * f / L ** 2
    camber = 5 * w * L ** 4 / (384 * E * I)
    q = r.case().quantities["beam_force"]
    mid = q["values"][nel // 2 - 1][-1]
    names = q["components"].split()
    return [result("Prestressed beam, parabolic tendon", "camber at midspan", r.u(ns[nel // 2])[2], camber, "m", "load balancing: 5 w L^4 / (384 EI), w = 8 P f / L^2", tol=0.01),
            result("Prestressed beam, parabolic tendon", "normal force at midspan", mid[names.index("n")], -P0, "N", "equilibrium", tol=0.002),
            result("Prestressed beam, parabolic tendon", "moment at midspan (magnitude)", abs(mid[names.index("my")]), P0 * f, "N.m", "P times eccentricity", tol=0.01),
            result("Prestressed beam, parabolic tendon", "sum of the tendon forces / P + 1", float(np.abs(F.sum(axis=0)).max() / P0 + 1), 1.0, "-", "self-equilibrated", tol=1e-9)]


def shrinkage_table():
    """Nominal drying shrinkage of EN 1992-1-1 table 3.2 (cement class N)."""
    table = {(20, 20): 0.62, (20, 40): 0.58, (20, 60): 0.49, (20, 80): 0.30, (20, 90): 0.17,
             (40, 20): 0.48, (40, 40): 0.46, (40, 60): 0.38, (40, 80): 0.24, (40, 90): 0.13,
             (60, 20): 0.38, (60, 40): 0.36, (60, 60): 0.30, (60, 80): 0.19, (60, 90): 0.10,
             (80, 20): 0.30, (80, 40): 0.28, (80, 60): 0.24, (80, 80): 0.15, (80, 90): 0.08}
    out = []
    for (fck, rh), v in table.items():
        e = concrete.drying_shrinkage_basic(fck + 8, rh) * 1e3
        out.append(result(f"Drying shrinkage C{fck}", f"eps_cd,0 at RH {rh} %", round(e, 2), v, "‰", EC2 + ", table 3.2", tol=0.06 if v < 0.2 else 0.03,
                          note="the table gives two decimals; the computed value is rounded the same way"))
    out.append(result("Autogenous shrinkage C40", "eps_ca at infinity", concrete.shrinkage_strain(math.inf, 7, 40, 100, 300) * 1e6, 75.0, "1e-6", EC2 + ", 3.1.4 (6): 2.5 (fck - 10)", tol=1e-9))
    return out


def rc_section():
    """Reinforced concrete section: bending resistance, cracked stiffness and compression resistance."""
    from osmf_solver.rcsection import Section
    b, h, d, As, fck, fyk = 0.30, 0.50, 0.45, 1.5e-3, 30e6, 500e6
    fcd, fyd = fck / 1.5, fyk / 1.15
    sec = Section.rectangle(b, h, fck).bar(h - d, As, fyk)
    M, x, kappa = sec.ultimate_moment(0.0, details=True)
    x_ref = As * fyd / (17 / 21 * b * fcd)                 # parabola-rectangle: fill 17/21, centroid at 99/238 x
    M_ref = As * fyd * (d - 99 / 238 * x_ref)
    name = "Reinforced concrete section 300 x 500, 1500 mm2"
    src = EC2 + ", 3.1.7: parabola-rectangle, closed form"
    out = [result(name, "neutral axis depth at failure", x, x_ref, "m", src, tol=1e-6),
           result(name, "bending resistance M_Rd", M, M_ref, "N.m", src, tol=1e-6)]
    # with compression reinforcement and a normal force: equilibrium by hand at the computed neutral axis
    sec2 = Section.rectangle(b, h, fck).bar(h - d, As, fyk).bar(h - 0.05, 0.6e-3, fyk)
    Nd = -400e3
    M2, x2, _ = sec2.ultimate_moment(Nd, details=True)
    es_top = -3.5e-3 * (x2 - 0.05) / x2
    es_bot = 3.5e-3 * (d - x2) / x2
    s_top, s_bot = max(200e9 * es_top, -fyd), min(200e9 * es_bot, fyd)
    Fc = 17 / 21 * b * x2 * fcd
    N_hand = -Fc + 0.6e-3 * s_top + As * s_bot
    M_hand = Fc * (h / 2 - 99 / 238 * x2) - 0.6e-3 * s_top * (h / 2 - 0.05) + As * s_bot * (d - h / 2)
    out += [result(name, "with N = -400 kN and top bars: normal force by hand at the computed x", N_hand, Nd, "N", src, tol=1e-6),
            result(name, "with N = -400 kN and top bars: M_Rd about mid-height", M2, M_hand, "N.m", src, tol=1e-6)]
    # cracked elastic section
    Ec = 33e9
    al, rho = 200e9 / Ec, As / (b * d)
    xi = -al * rho + math.sqrt((al * rho) ** 2 + 2 * al * rho)
    xc, Icr = sec.cracked_elastic(Ec)
    out += [result(name, "cracked section: neutral axis x / d", xc / d, xi, "-", "elastic theory, modular ratio", tol=1e-9),
            result(name, "cracked section: second moment of area", Icr, b * (xi * d) ** 3 / 3 + al * As * (d - xi * d) ** 2, "m4", "elastic theory, modular ratio", tol=1e-9)]
    # moment-curvature: after yielding the moment approaches M_Rd from below
    Mk = sec.moment_curvature(0.0, [0.25 * kappa, kappa])
    out += [result(name, "moment-curvature at the failure curvature", Mk[1], M_ref, "N.m", src, tol=1e-6),
            result(name, "moment at a quarter of that curvature is lower", float(Mk[0] < Mk[1]), 1.0, "-", "", tol=0)]
    # concentric compression at eps_c2 = 2 per mille: steel at Es * 0.002 = 400 MPa
    sec3 = Section.rectangle(b, h, fck).bar(0.05, 1e-3, fyk).bar(h - 0.05, 1e-3, fyk)
    N3, M3 = sec3.forces(-2.0e-3, 0.0)
    out.append(result(name, "concentric compression at 2 per mille", -N3, b * h * fcd + 2e-3 * 400e6, "N", EC2 + ", 6.1", tol=1e-9))
    return out


def long_term_losses():
    """Relaxation and the combined loss by creep, shrinkage and relaxation, against a worked calculation."""
    name = "Long-term losses of prestress"
    # low-relaxation strand at 0.7 fpk after 500 000 hours: 0.66 * 2.5 * e^(6.37) * 500^0.225 * 1e-5
    rel = concrete.relaxation_loss(0.7 * 1860e6, 1860e6, 500000.0, 2)
    rel_hand = 0.66 * 2.5 * 584.0579 * 4.04834 * 1e-5
    out = [result(name, "relaxation, class 2, 0.7 fpk, 500 000 h", rel * 100, rel_hand * 100, "%", EC2 + ", 3.3.2 (7), worked by hand", tol=1e-4),
           result(name, "relaxation, class 1 against class 2 at the same stress", concrete.relaxation_loss(1302e6, 1860e6, 1000.0, 1) /
                  concrete.relaxation_loss(1302e6, 1860e6, 1000.0, 2), 5.39 * 8.0 * math.exp(6.7 * 0.7) / (0.66 * 2.5 * math.exp(9.1 * 0.7)), "-", EC2 + ", 3.3.2 (7)", tol=1e-9)]
    # beam 0.4 x 1.0 m, tendon 1400 mm2 at 0.35 m below the centroid
    Ep, Ecm, Ap, Ac, Ic, z = 195e9, 34e9, 1.4e-3, 0.4, 0.4 / 12, 0.35
    eps, phi, sc, dpr = 3.0e-4, 2.0, 8.0e6, 0.039 * 1302e6
    loss = concrete.time_dependent_loss(eps, phi, sc, dpr, Ep, Ecm, Ap, Ac, Ic, z)
    n = 195 / 34
    num = 3.0e-4 * 195e9 + 0.8 * dpr + n * 2.0 * 8.0e6             # 58.5 + 40.62 + 91.76 MPa
    den = 1 + n * (1.4e-3 / 0.4) * (1 + 0.4 / (0.4 / 12) * 0.35 ** 2) * (1 + 1.6)
    out.append(result(name, "creep, shrinkage and relaxation together", loss / 1e6, num / den / 1e6, "MPa", EC2 + ", 5.10.6 (5.46), worked by hand", tol=1e-9))
    out.append(result(name, "the same loss is between 150 and 190 MPa", float(150e6 < loss < 190e6), 1.0, "-", "order of magnitude", tol=0))
    return out


BENCHMARKS = [tendon_losses, prestressed_beam, shrinkage_table, rc_section, long_term_losses]
