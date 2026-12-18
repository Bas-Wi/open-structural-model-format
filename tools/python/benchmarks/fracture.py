"""Ductile fracture: plasticity at large strains with a hardening curve, and the damage index of a fracture criterion.

Part 1 checks the material law on a homogeneous bar, where everything has a closed form.  Part 2 is the tension
test on partially threaded bolts M16 8.8 of Grimsmo et al. (2016) as simulated by Yang, Veljkovic and Liu,
"Fracture simulation of partially threaded bolts under tensile loading", Engineering Structures 226 (2021) 111373.

The damage index is D = sum(d peeq / eps_f(eta)) with eta the stress triaxiality.  Fracture starts where D reaches
1; elements are not removed, so the calculation is followed up to that moment, as the paper does (it removes the
element at D = 1 with a very small failure displacement).
"""
from __future__ import annotations

import math

import numpy as np

from osmf_solver.builder import Builder
from osmf_solver.solids import flow_stress, fracture_strain

from .common import Grid, Run, result

PAPER = "Yang, Veljkovic, Liu, Eng. Struct. 226 (2021) 111373"
E, NU = 2.1e11, 0.3

# ---------------------------------------------------------------- the material of the bolts (FT bolts of the paper)

# Engineering stress-strain of the fully threaded (FT) bolts M16 8.8, read from figure 5 of the paper (MPa, -).
FT_ENGINEERING = [(0.0038, 800.0), (0.010, 850.0), (0.020, 885.0), (0.030, 905.0), (0.040, 915.0), (0.050, 922.0),
                  (0.060, 927.0), (0.070, 930.0)]


def bolt_curve(factor=1.0, W=0.0, p_max=2.0):
    """Hardening curve (equivalent plastic strain, true stress in Pa) of the FT bolts: the engineering curve of figure 5
    converted to true values up to the onset of necking (eqs. 2.1, 2.2), and after it the combined linear and power
    law of Ling with weight W (eq. 3): sigma = W (a eps + b) + (1 - W) K eps^n, a = sigma_u, n = eps_u, b = a (1 - n),
    K = a / n^n.  `factor` scales the stresses (0.8 for the nut, section 3.2)."""
    pts = []
    for ee, se in FT_ENGINEERING:
        et, st = math.log(1 + ee), se * 1e6 * (1 + ee)
        pts.append((max(et - st / E, 0.0), st))
    a, n = pts[-1][1], math.log(1 + FT_ENGINEERING[-1][0])
    b, K = a * (1 - n), a / n ** n
    for et in np.concatenate([np.linspace(n, 0.3, 12)[1:], np.linspace(0.3, p_max + 0.1, 12)[1:]]):
        st = W * (a * et + b) + (1 - W) * K * et ** n
        pts.append((et - st / E, st))
    pts[0] = (0.0, pts[0][1])
    return [[p, s * factor] for p, s in pts]


# ---------------------------------------------------------------- part 1: a homogeneous bar


def _bar(name, ext, target, steps=40, L=0.01):
    B = Builder(name)
    mat = B.material(E, NU, f_y=ext["hardening_curve"][0][1], ext=ext)
    g = Grid(B, np.array([0, L]), np.array([0, L]), np.array([0, L])).fill("hex8", B.solid_property(mat))
    for (i, j, k), nd in g.N.items():
        s = [d for d, v in zip("xyz", (i, j, k)) if v == 0]
        if s:
            B.support(nd, s)
    lc = B.loadcase("reference")
    for nd in g.where(lambda i, j, k: i == 1):
        B.load("NodeLoad", lc, node=nd, values={"fx": 1.0e7})            # never reached: displacement control
    tip = g.node(1, 1, 1)
    B.task("nonlinear_static", [B.case("pull", {lc: 1.0})], geometric=True, geometric_theory="large_displacement", material=True,
           load_steps=steps, path_following={"method": "displacement", "node": tip, "dof": "ux", "target": target})
    return Run(B), tip


def _uniaxial(pl, eps):
    """Closed form for a bar in uniaxial tension at logarithmic strain eps (Hencky elasticity, plastic
    incompressibility): plastic strain p, Kirchhoff stress tau = flow(p), eps = tau / E + p, Cauchy stress tau / J
    with J = exp((1 - 2 nu) tau / E), area A0 exp(-2 nu tau / E - p)."""
    lo, hi = 0.0, eps
    for _ in range(200):
        p = 0.5 * (lo + hi)
        tau = flow_stress(pl, np.array([p]))[0][0]
        lo, hi = (p, hi) if tau / E + p < eps else (lo, p)
    tau = flow_stress(pl, np.array([p]))[0][0]
    return p, tau, tau / math.exp((1 - 2 * NU) * tau / E), math.exp(-2 * NU * tau / E - p)


def finite_strain_bar():
    """One hex8 stretched to a logarithmic strain of 1 with the hardening curve of the bolts: plastic strain,
    stress, force, damage index and the largest force (Considere) against their closed forms."""
    curve = bolt_curve()
    pl = dict(f_y=curve[0][1], hardening=0.0, curve=(np.array(curve)[:, 0], np.array(curve)[:, 1]))
    out = []
    L = 0.01
    for fr, label in (({"criterion": "rice_tracey", "alpha": 2.0, "beta": -1.5}, "Rice-Tracey"),
                      ({"criterion": "bao_wierzbicki", "C1": 0.3, "C2": 1.4}, "Bao-Wierzbicki")):
        ext = {"hardening_curve": curve, "finite_strain": True, "fracture": fr}
        run, tip = _bar("fracture-bar-" + label.lower(), ext, L * (math.e - 1), steps=40, L=L)
        name = f"Bar in uniaxial tension to a logarithmic strain of 1, finite-strain plasticity ({label} damage)"
        c = run.case()
        eps = math.log(1 + run.u(tip)[0] / L)
        p, tau, sig, area = _uniaxial(pl, eps)
        q = c.quantities
        F = -sum(v[0] for r, v in zip(q["node_reaction"]["rows"], q["node_reaction"]["values"])
                 if abs(run.xyz(r)[0]) < 1e-12)
        eta = 1.0 / 3.0
        out += [result(name, "equivalent plastic strain", q["solid_plastic_strain"]["values"][0, 0, 6], p, "-",
                       "closed form: eps = tau/E + p, tau = flow(p)", tol=1e-6),
                result(name, "Cauchy stress (von Mises)", q["solid_stress"]["values"][0, 0, 9], sig, "Pa", "closed form: tau / J", tol=1e-6),
                result(name, "force", F, sig * area * L * L, "N", "closed form: Cauchy stress x current area", tol=1e-6),
                result(name, "stress triaxiality", q["solid_damage"]["values"][0, 0, 0], eta, "-", "uniaxial tension: 1/3", tol=1e-6),
                result(name, "damage index", q["solid_damage"]["values"][0, 0, 1],
                       p / fracture_strain(fr, np.array([eta]))[0], "-", "closed form: p / eps_f(1/3) at constant triaxiality", tol=1e-6)]
        if label == "Rice-Tracey":
            path = np.array(c.path)
            Fp = path[:, 0] * 4 * 1.0e7
            ps = np.linspace(1e-4, 0.5, 5001)
            Fc = [flow_stress(pl, np.array([x]))[0][0] * math.exp(-2 * NU * flow_stress(pl, np.array([x]))[0][0] / E - x)
                  / math.exp((1 - 2 * NU) * flow_stress(pl, np.array([x]))[0][0] / E) for x in ps]
            out.append(result(name, "largest force over the path (Considere)", Fp.max(), max(Fc) * L * L, "N",
                              "closed form: max over p of sigma(p) A(p)", tol=2e-3))
    return out


BENCHMARKS = [finite_strain_bar]


# ---------------------------------------------------------------- part 2: bolts M16 8.8 with a nut in tension

PM = 2.0e-3                                          # pitch
TAN30 = math.tan(math.radians(30.0))
# measured diameters (figure 3 of the paper, after Grimsmo et al.): bolt major and minor, nut major and minor
D_BOLT, D3_BOLT, D_NUT, D1_NUT = 15.88e-3, 13.36e-3, 16.36e-3, 14.05e-3
D2_BOLT = D_BOLT - 0.649519 * PM                     # pitch diameters from the basic profile of ISO 68-1
D2_NUT = 0.5 * ((D_NUT - 0.649519 * PM) + (D1_NUT + 0.433013 * PM))
H_NUT, R_NUT, R_PLATE_HOLE = 14.2e-3, 12.6e-3, 8.75e-3   # nut height; round nut of the area of a hexagon 24 AF; hole of the plate
D_SHANK = 16.0e-3
ALPHA_B = math.radians(5.0)
FINITE = True
KS = 60.0e6                                          # spring for the test set-up (N/m), section 2.1
# grip length -> threaded length within the grip (mm), experimental failure displacement (mm) and maximum force (kN),
# the paper's failure displacements with Rice-Tracey and with Bao-Wierzbicki (C1 0.1 for 118/122, 0.3 for 130/141),
# its maximum force, and the failure mode of the tests (table 1, figure 1)
TESTS = {118: (5.0, 4.3, 151.8, 6.23, 4.84, 155.5, "stripping"), 122: (9.0, 4.8, 152.4, 7.48, 5.32, 151.6, "stripping"),
         130: (13.0, 8.6, 149.1, 8.51, 8.30, 147.2, "fracture"), 141: (28.0, 9.5, 147.3, 9.62, 9.41, 146.0, "fracture")}


def _bolt_r(z, shift, z_shank):
    """Outer radius of the bolt: teeth centred at z = shift + (k + 1/2) P, then a run-out over two pitches to the shank."""
    zeta = np.abs(((z - shift) % PM) - PM / 2)
    r = np.clip(D2_BOLT / 2 + (PM / 4 - zeta) / TAN30, D3_BOLT / 2, D_BOLT / 2)
    run = D3_BOLT / 2 + (D_SHANK / 2 - D3_BOLT / 2) * np.clip((z - z_shank) / (2 * PM), 0.0, 1.0)
    return np.maximum(r, run)


def _nut_r(z, bell=True):
    """Inner radius of the nut: grooves centred at z = (k + 1/2) P.  The bell mouth: the threads have their full height
    only over three pitches (z = 1..7 mm); towards the bearing face (z = H) and the free face (z = 0) the minor
    diameter opens linearly to the major diameter (an assumption: the measured shape is in Grimsmo's report)."""
    xi = np.abs((z % PM) - PM / 2)
    r1 = np.full_like(z, D1_NUT / 2)
    if bell:
        lo, hi = 1.0e-3, 7.0e-3
        f = np.where(z < lo, (lo - z) / lo, np.where(z > hi, (z - hi) / (H_NUT - hi), 0.0))
        r1 = D1_NUT / 2 + f * (D_NUT / 2 - D1_NUT / 2) * 0.95
    return np.clip(D2_NUT / 2 + (PM / 4 - xi) / TAN30, r1, D_NUT / 2)


def _lines(fn, z0, z1, h_flat, n_flank, probe=2000):
    """z lines z0..z1 with every kink of fn on a line; flanks in n_flank parts, flats about h_flat."""
    z = np.linspace(z0, z1, int((z1 - z0) / PM * probe) + 1)
    r = fn(z)
    s = np.diff(r) / np.diff(z)
    kinks = [z0] + [float(z[i + 1]) for i in range(len(s) - 1) if abs(s[i + 1] - s[i]) > 0.2] + [z1]
    k2 = [kinks[0]]
    for v in kinks[1:]:
        if v - k2[-1] > 4 * (z[1] - z[0]):
            k2.append(v)
        elif v == z1:
            k2[-1] = z1
    out = [k2[0]]
    for a, b in zip(k2[:-1], k2[1:]):
        flat = abs(fn(np.array([a + 0.25 * (b - a)]))[0] - fn(np.array([a + 0.75 * (b - a)]))[0]) < 1e-8
        n = max(1, int(round((b - a) / h_flat))) if flat else n_flank
        out += list(np.linspace(a, b, n + 1)[1:])
    return np.array(out)


def _graded2(a, b, n, ratio):
    w = ratio ** np.arange(n)
    return a + (b - a) * np.concatenate([[0.0], np.cumsum(w) / w.sum()])


def bolt_assembly(grip, fracture_bolt, levels, n_core=8, n_tooth=4, n_nut_in=4, n_nut_out=6, n_flank=3, name=None, bell=True, geometric=True, mu=0.2, load_steps=2):
    """A sector of 5 degrees of the bolt and nut (axisymmetric grooves for the thread), large strains, contact with
    friction 0.2 in the thread, the top of the shank pulled by prescribed displacements (one Case per level)."""
    from .bolts import _Revolved
    import benchmarks.bolts as bolts_mod
    L_tg = TESTS[grip][0] * 1e-3
    z_bot, z_shank = -2 * PM, H_NUT + L_tg
    z_top = z_shank + 2 * PM + 12e-3
    play = (D2_NUT - D2_BOLT) / 2 * TAN30
    fb = lambda z: _bolt_r(z, play, z_shank)
    fn = lambda z: _nut_r(z, bell)
    B = Builder(name or f"bolt-m16-tension{grip}", global_restraints={"xx": "fixed", "yy": "fixed", "zz": "fixed"})
    bolt_ext = {"hardening_curve": bolt_curve(), "finite_strain": FINITE, "fracture": fracture_bolt}
    nut_ext = {"hardening_curve": bolt_curve(0.8), "finite_strain": FINITE, "fracture": {"criterion": "bao_wierzbicki", "C1": 0.3, "C2": 1.4}}
    bm = B.material(E, NU, name="bolt 8.8 (FT bolts, W = 0)", category="steel", f_y=bolt_ext["hardening_curve"][0][1], ext=bolt_ext)
    nm = B.material(E, NU, name="nut class 8 (0.8 x bolt)", category="steel", f_y=nut_ext["hardening_curve"][0][1], ext=nut_ext)
    bp, np_ = B.solid_property(bm), B.solid_property(nm)
    zb = np.concatenate([_lines(fb, z_bot, z_shank + 2 * PM, 0.4e-3, n_flank), z_shank + 2 * PM + _graded2(0, 12e-3, 10, 1.15)[1:]])
    zn = _lines(fn, 0.0, H_NUT, 0.4e-3, n_flank)
    rc = D3_BOLT / 2 - 0.3e-3
    core = _graded2(0.0, rc, n_core, 0.9)
    t = np.linspace(0.0, 1.0, n_tooth + 1)
    Rb = np.array([np.concatenate([core, rc + (fb(np.array([z]))[0] - rc) * t[1:]]) for z in zb])
    Zb = np.repeat(zb[:, None], Rb.shape[1], axis=1)
    r_in = D_NUT / 2 + 0.3e-3
    outer = _graded2(r_in, R_NUT, n_nut_out, 1.15)
    inner = np.linspace(0.0, 1.0, n_nut_in + 1)[:-1]
    Rn = np.array([np.concatenate([r + (r_in - r) * inner, outer]) for r in fn(zn)])
    Zn = np.repeat(zn[:, None], Rn.shape[1], axis=1)
    old = bolts_mod.ALPHA
    bolts_mod.ALPHA = ALPHA_B
    try:
        bolt = _Revolved(B, Rb, Zb, bp)
        nut = _Revolved(B, Rn, Zn, np_)
    finally:
        bolts_mod.ALPHA = old
    for g in (bolt, nut):
        for (j, i, side), nd in g.N.items():
            if side == 0:
                B.support(nd, ["y"])
            if g.R[j, i] < 1e-12:
                B.support(nd, ["x", "y"])
    gs = B.ground_spring_property(x={"behaviour": "linear", "k": 1.0e13})
    tdir = [-math.sin(ALPHA_B), math.cos(ALPHA_B), 0.0]
    for g in (bolt, nut):
        for (j, i, side), nd in g.N.items():
            if side == 1 and g.R[j, i] > 1e-12:
                B.element("ground_spring1", [nd], gs, x_axis=tdir, y_axis=[math.cos(ALPHA_B), math.sin(ALPHA_B), 0.0])
    jn = len(zn) - 1
    seat = sorted({nd for (j, i, side), nd in nut.N.items() if j == jn and nut.R[j, i] >= R_PLATE_HOLE - 1e-9})
    for nd in seat:
        B.support(nd, ["z"])
    jt = len(zb) - 1
    top = sorted({nd for (j, i, side), nd in bolt.N.items() if j == jt})
    for nd in top:
        B.support(nd, ["x", "z"])
    lu = B.loadcase("pull of 1 mm")
    for nd in top:
        B.load("SupportDisplacementLoad", lu, node=nd, values={"uz": 1.0e-3})
    nb = Rb.shape[1] - 1
    slave = [e for (j, i), e in bolt.cells.items() if i == nb - 1]
    master = [e for (j, i), e in nut.cells.items() if i == 0]
    B.contact(slave, master, friction=mu, name="bolt thread on nut thread", tolerance=0.05e-3)
    cases = [B.case(f"pull {u:.2f} mm", {lu: u}) for u in levels]
    geo = dict(geometric=True, geometric_theory="large_displacement") if geometric else dict(geometric=False)
    B.task("nonlinear_static", cases, material=True, load_steps=load_steps, solver={"sequence": True}, **geo)
    return B, dict(bolt=bolt, nut=nut, top=top, seat=seat, zb=zb, zn=zn, z_shank=z_shank, levels=levels)
