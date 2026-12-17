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


def rc_beam():
    """Reinforced concrete Beam with a geometry Section with bars: transformed section, cracked stiffness,
    deflection from the moment-curvature diagram, and the load at the bending resistance."""
    from osmf_solver import rcsection
    out = []
    b, h, L = 0.3, 0.5, 6.0
    Ec, Es, As, zs = 3.3e10, 2.0e11, 1.2e-3, -0.2            # bars 0.45 m below the top
    fck, fcd, fyd = 30e6, 20e6, 500e6 / 1.15
    nel = 32
    name = "Reinforced concrete beam (fibres)"

    def build(tag, law, q, task):
        B = Builder(f"concrete-rc-beam-{tag}", global_restraints={"y": "fixed", "xx": "fixed", "zz": "fixed"})
        conc = B.material(Ec, 0.2, category="concrete", name="C30/37", strength={"f_ck": fck}, ext={"concrete_law": law, "f_cd": fcd})
        steel = B.material(Es, 0.3, category="reinforcement", name="B500", f_y=fyd)
        sec = B.section_geometry([[(-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2)]],
                                 bars=[(y, zs, As / 3, steel) for y in (-0.1, 0.0, 0.1)])
        prop = B.beam_property(conc, sec, element_type="beam_no_shear")
        ns = [B.node(L * i / nel, 0, 0) for i in range(nel + 1)]
        for i in range(nel):
            B.element("beam2", [ns[i], ns[i + 1]], prop)
        B.support(ns[0], ("x", "z"))
        B.support(ns[-1], ("z",))
        lc = B.loadcase("q")
        for e in B.elements:
            B.load("BeamLineLoad", lc, beam=e["id"], coordinate_system="global", values_start={"fz": -q})
        task(B, lc, ns[nel // 2])
        return Run(B), ns[nel // 2]

    # 1. linear: transformed section, the bars added to the concrete
    n = Es / Ec
    A = b * h + n * As
    zc = n * As * zs / A
    I = b * h ** 3 / 12 + b * h * zc ** 2 + n * As * (zs - zc) ** 2
    q = 20e3
    r, mid = build("linear", "no_tension", q, lambda B, lc, m: B.task("linear_static", [B.case("q", {lc: 1.0})]))
    out.append(result(name, "linear deflection, transformed section", -r.u(mid)[2], 5 * q * L ** 4 / (384 * Ec * I), "m",
                      "5 q L^4 / (384 E I), I with the bars weighted by E_s / E_c", tol=1e-6))
    # 2. concrete without tension, linear in compression: fully cracked, E I_cr along the whole beam
    S = rcsection.Section.rectangle(b, h, fck).bar(z=h / 2 + zs, area=As)
    x, Icr = S.cracked_elastic(Ec)
    nl = lambda steps: (lambda B, lc, m: B.task("nonlinear_static", [B.case("q", {lc: 1.0})], geometric=False, material=True, load_steps=steps))
    r, mid = build("cracked", "no_tension", q, nl(2))
    out.append(result(name, "deflection without tension in the concrete", -r.u(mid)[2], 5 * q * L ** 4 / (384 * Ec * Icr), "m",
                      "5 q L^4 / (384 E_c I_cr), cracked section by hand", "48 fibres over the depth, 32 elements", tol=0.01))
    # 3. parabola-rectangle and yielding bars: deflection from the moment-curvature diagram of the section
    M_Rd = S.ultimate_moment()
    q_Rd = 8 * M_Rd / L ** 2
    xs = np.linspace(0, L / 2, 121)
    for frac in (0.5, 0.9):
        qq = frac * q_Rd
        kap = np.array([_curvature(S, qq * xx * (L - xx) / 2) for xx in xs])
        f = kap * xs / 2
        ref = 2 * float(((f[1:] + f[:-1]) / 2 * np.diff(xs)).sum())
        r, mid = build(f"mk-{int(frac * 100)}", "parabola_rectangle", qq, nl(4))
        out.append(result(name, f"deflection at {frac:g} of the load at M_Rd", -r.u(mid)[2], ref, "m",
                          "virtual work with the moment-curvature diagram of the section (EN 1992-1-1 3.1.7, 3.2.7)", tol=0.01))
    # 4. the load at a large deflection against the bending resistance
    def follow(B, lc, m):
        B.task("nonlinear_static", [B.case("limit", {lc: 1.0})], geometric=False, material=True, load_steps=30,
               path_following={"method": "displacement", "node": m, "dof": "uz", "target": -0.12})
    r, mid = build("limit", "parabola_rectangle", q_Rd, follow)
    lam = r.case().attrs["load_factor"]
    fs = np.array(r.case().quantities["beam_fibre_strain"]["values"])
    kap = _curvature(S, 0.9 * M_Rd)          # the last check of 3 again, now on the strains of the element at midspan
    r9, _ = build("mk-90b", "parabola_rectangle", 0.9 * q_Rd, nl(4))
    f9 = np.array(r9.case().quantities["beam_fibre_strain"]["values"])
    e0 = brentq_strain(S, kap)
    out.append(result(name, "largest strain (lowest fibre, midspan) at 0.9 of the load", f9[:, 1].max(), e0 + kap * (h / 2 - h / 96), "-",
                      "plane sections, section equilibrium", "result beam_fibre_strain", tol=0.01))
    out.append(result(name, "smallest strain (top fibre, midspan) at 0.9 of the load", f9[:, 0].min(), e0 - kap * (h / 2 - h / 96), "-",
                      "plane sections, section equilibrium", "result beam_fibre_strain", tol=0.01))
    out.append(result(name, "load at a deflection of L / 50", lam * q_Rd, q_Rd, "N/m", "8 M_Rd / L^2, M_Rd with the top fibre at 3.5 per mille",
                      "the law has no ultimate strain, so the load ends slightly above the resistance", tol=0.01))
    return out


def prestressed_fibres():
    """Beam with a bonded tendon as a bar with a prestrain: camber from the transformed section, deflection from
    the moment-curvature diagram, and the load at the bending resistance."""
    from osmf_solver import rcsection
    out = []
    b, h, L, nel = 0.3, 0.6, 8.0, 32
    Ec, Ep, Ap, zp = 3.3e10, 1.95e11, 8.0e-4, -0.08
    fck, fcd, fpd, pre = 40e6, 40e6 / 1.5, 1500e6 / 1.15, 1000e6 / 1.95e11
    name = "Prestressed beam, tendon as fibres with a prestrain"

    def build(tag, law, q, task, z=zp):
        B = Builder(f"concrete-pt-fibres-{tag}", global_restraints={"y": "fixed", "xx": "fixed", "zz": "fixed"})
        conc = B.material(Ec, 0.2, category="concrete", strength={"f_ck": fck}, ext={"concrete_law": law, "f_cd": fcd})
        steel = B.material(Ep, 0.3, category="prestressing_steel", strength={"f_p01": fpd}, ext={"prestrain": pre})
        sec = B.section_geometry([[(-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2)]], bars=[(0.0, z, Ap, steel)])
        prop = B.beam_property(conc, sec, element_type="beam_no_shear")
        ns = [B.node(L * i / nel, 0, 0) for i in range(nel + 1)]
        for i in range(nel):
            B.element("beam2", [ns[i], ns[i + 1]], prop)
        B.support(ns[0], ("x", "z"))
        B.support(ns[-1], ("z",))
        lc = B.loadcase("q")
        for e in B.elements:
            B.load("BeamLineLoad", lc, beam=e["id"], coordinate_system="global", values_start={"fz": -q})
        task(B, lc, ns[nel // 2])
        return Run(B), ns[nel // 2]
    nl = lambda steps: (lambda B, lc, m: B.task("nonlinear_static", [B.case("q", {lc: 1.0})], geometric=False, material=True, load_steps=steps))
    # 1. prestress alone, the section stays in compression: the force E_p A_p e_p on the transformed section
    n = Ep / Ec
    A = b * h + n * Ap
    zc = n * Ap * zp / A
    I = b * h ** 3 / 12 + b * h * zc ** 2 + n * Ap * (zp - zc) ** 2
    P0 = Ep * Ap * pre
    kap = P0 * (zc - zp) / (Ec * I)                         # hogging
    r, mid = build("camber", "no_tension", 1.0e-3, nl(1))
    out.append(result(name, "camber under prestress alone", r.u(mid)[2], kap * L ** 2 / 8, "m",
                      "transformed section under the force E_p A_p e_p at the tendon; constant curvature", tol=1e-4))
    q = r.case().quantities["beam_force"]
    nf = q["values"][nel // 2][0][q["components"].split().index("n")]
    out.append(result(name, "normal force of the Beam (concrete and tendon together) / P0 + 1", nf / P0 + 1, 1.0, "-", "internal equilibrium", tol=1e-9))
    # 2. loaded: parabola-rectangle and a yielding tendon, against the moment-curvature diagram of the section
    S = rcsection.Section.rectangle(b, h, fck).bar(z=h / 2 + zp - 0.14, area=Ap, fyk=1500e6, Es=Ep, prestrain=pre)
    zl = zp - 0.14                                          # a lower tendon, so that the section cracks and the tendon yields
    M_Rd = S.ultimate_moment()
    q_Rd = 8 * M_Rd / L ** 2
    xs = np.linspace(0, L / 2, 121)
    for frac in (0.3, 0.6, 0.9):
        qq = frac * q_Rd
        kp = np.array([_curvature(S, qq * xx * (L - xx) / 2, lo=-0.01) for xx in xs])
        f = kp * xs / 2
        ref = 2 * float(((f[1:] + f[:-1]) / 2 * np.diff(xs)).sum())
        r, mid = build(f"mk-{int(frac * 100)}", "parabola_rectangle", qq, nl(4), z=zl)
        out.append(result(name, f"deflection at {frac:g} of the load at M_Rd (downwards positive)", -r.u(mid)[2], ref, "m",
                          "virtual work with the moment-curvature diagram of the section with a prestrained bar", tol=0.01))

    def follow(B, lc, m):
        B.task("nonlinear_static", [B.case("limit", {lc: 1.0})], geometric=False, material=True, load_steps=30,
               path_following={"method": "displacement", "node": m, "dof": "uz", "target": -0.12})
    r, mid = build("limit", "parabola_rectangle", q_Rd, follow, z=zl)
    out.append(result(name, "load at a deflection of L / 67", r.case().attrs["load_factor"] * q_Rd, q_Rd, "N/m",
                      "8 M_Rd / L^2, M_Rd with the top fibre at 3.5 per mille", tol=0.01))
    return out


def brentq_strain(S, kappa):
    """Strain at mid-height for the curvature kappa at N = 0."""
    from scipy.optimize import brentq
    return brentq(lambda e0: S.forces(e0, kappa)[0], -0.02, 0.2, xtol=1e-14)


def _curvature(S, M, lo=None):
    from scipy.optimize import brentq
    if lo is None and M <= 0:
        return 0.0
    return brentq(lambda k: S.moment_curvature(0.0, [k])[0] - M, 1e-9 if lo is None else lo, 0.2, xtol=1e-12)


BENCHMARKS = [tendon_losses, prestressed_beam, shrinkage_table, rc_section, long_term_losses, rc_beam, prestressed_fibres]
