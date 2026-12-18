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
import os

import numpy as np

from osmf_solver.builder import Builder
from osmf_solver.solids import flow_stress, fracture_strain

from .common import OUT, Grid, Run, result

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


class _Revolved2:
    """A structured (r, z) lattice of quadratic cells revolved over the sector ALPHA_B: R, Z hold every second line as
    the corner lines and the lines between as the mid lines of the cells (shape (2 nz - 1, 2 nr - 1)).  Nodes at
    theta = 0, ALPHA_B / 2 (corner lines only) and ALPHA_B; hex20 per cell, wedge15 at the axis."""

    def __init__(self, B, R, Z, prop):
        self.B, self.R, self.Z = B, R, Z
        n2z, n2r = R.shape
        a = ALPHA_B
        self.N = {}
        for j in range(n2z):
            for i in range(n2r):
                r, z = R[j, i], Z[j, i]
                sides = (0, 1, 2) if (j % 2 == 0 and i % 2 == 0) else (0, 2)
                for sd in sides:
                    th = a * sd / 2
                    if r < 1e-12:
                        if (j, i, 0) not in self.N:
                            self.N[(j, i, 0)] = B.node(0.0, 0.0, z)
                        self.N[(j, i, sd)] = self.N[(j, i, 0)]
                    else:
                        self.N[(j, i, sd)] = B.node(r * math.cos(th), r * math.sin(th), z)
        self.cells = {}
        N = self.N
        for jc in range(n2z // 2):
            for ic in range(n2r // 2):
                j, i = 2 * jc, 2 * ic
                if R[j, i] < 1e-12:
                    # wedge15: corners (axis, r1 at 0, r1 at ALPHA) low and high, then the edges of WED_E
                    lo = [N[(j, i, 0)], N[(j, i + 2, 0)], N[(j, i + 2, 2)]]
                    hi = [N[(j + 2, i, 0)], N[(j + 2, i + 2, 0)], N[(j + 2, i + 2, 2)]]
                    mlo = [N[(j, i + 1, 0)], N[(j, i + 2, 1)], N[(j, i + 1, 2)]]
                    mhi = [N[(j + 2, i + 1, 0)], N[(j + 2, i + 2, 1)], N[(j + 2, i + 1, 2)]]
                    mz = [N[(j + 1, i, 0)], N[(j + 1, i + 2, 0)], N[(j + 1, i + 2, 2)]]
                    nodes = lo + hi + mlo + mhi + mz
                    X = np.array([self._xyz(n) for n in lo + hi])
                    if np.dot(np.cross(X[1] - X[0], X[2] - X[0]), X[3] - X[0]) < 0:
                        nodes = hi + lo + mhi + mlo + mz
                    self.cells[(jc, ic)] = B.element("wedge15", nodes, prop)
                    continue
                q = [(j, i), (j, i + 2), (j + 2, i + 2), (j + 2, i)]
                mq = [(j, i + 1), (j + 1, i + 2), (j + 2, i + 1), (j + 1, i)]
                c0 = [N[c + (0,)] for c in q]
                c1 = [N[c + (2,)] for c in q]
                m0 = [N[c + (0,)] for c in mq]
                m1 = [N[c + (2,)] for c in mq]
                mt = [N[c + (1,)] for c in q]
                nodes = c0 + c1 + m0 + m1 + mt
                X = np.array([self._xyz(n) for n in c0 + c1])
                if np.dot(np.cross(X[2] - X[0], X[3] - X[1]), X[4:].mean(axis=0) - X[:4].mean(axis=0)) < 0:
                    nodes = c1 + c0 + m1 + m0 + mt
                self.cells[(jc, ic)] = B.element("hex20", nodes, prop)

    def _xyz(self, n):
        if not hasattr(self, "_pos"):
            self._pos = {}
        if n not in self._pos:
            self._pos = {k: np.array(p) for k, p in zip(self.B.nodes["id"], self.B.nodes["position"])}
        return self._pos[n]


def _halves(v):
    """The lines v with a line midway between each pair."""
    v = np.asarray(v, float)
    out = np.empty(2 * len(v) - 1)
    out[0::2], out[1::2] = v, 0.5 * (v[:-1] + v[1:])
    return out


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
    B.task("nonlinear_static", [B.case("pull", {lc: 1.0})], geometric=True, material=True, solver={"geometric_theory": "large_displacement"},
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


def _necking(quadratic):
    """A round bar of the bolt material (radius 6 mm, half length 30 mm, 5 degree sector, symmetry at z = 0 with a
    radius 1 % smaller there) pulled at large strains: the largest force is the tensile strength times the original
    area (Considere: the engineering curve has its maximum where necking starts), at a displacement of the uniform
    strain at that maximum times the length.  After the maximum the strain localises in the neck.  hex8 (F-bar) or,
    with `quadratic`, hex20 with reduced integration."""
    from .bolts import _Revolved
    import benchmarks.bolts as bolts_mod
    curve = bolt_curve()
    B = Builder("fracture-necking-bar" + ("-hex20" if quadratic else ""), global_restraints={"xx": "fixed", "yy": "fixed", "zz": "fixed"})
    ext = {"hardening_curve": curve, "finite_strain": True, "fracture": {"criterion": "rice_tracey", "alpha": 2.0, "beta": -1.5}}
    mat = B.material(E, NU, name="bolt 8.8 (FT bolts, W = 0)", category="steel", f_y=curve[0][1], ext=ext)
    R0, L = 6.0e-3, 30.0e-3
    if quadratic:
        zs, rs = _halves(np.linspace(0.0, L, 16)), _halves(_graded2(0.0, R0, 4, 0.9))
    else:
        zs, rs = np.linspace(0.0, L, 31), _graded2(0.0, R0, 8, 0.9)
    Rr = np.array([rs * (1 - 0.01 * max(0.0, 1 - z / 3.0e-3)) for z in zs])
    Z = np.repeat(zs[:, None], Rr.shape[1], axis=1)
    if quadratic:
        prop = B.solid_property(mat, extensions={"osmf_solver": {"solid_formulation": "reduced_integration"}})
        B.uses_extension = True
        g = _Revolved2(B, Rr, Z, prop)
        far = 2
    else:
        old = bolts_mod.ALPHA
        bolts_mod.ALPHA = ALPHA_B
        try:
            g = _Revolved(B, Rr, Z, B.solid_property(mat))
        finally:
            bolts_mod.ALPHA = old
        far = 1
    gs = B.ground_spring_property(x={"behaviour": "linear", "k": 1.0e13})
    for (j, i, side), nd in g.N.items():
        if Rr[j, i] < 1e-12:
            if side == 0:
                B.support(nd, ["x", "y"])
        elif side == 0:
            B.support(nd, ["y"])
        elif side == far:
            B.element("ground_spring1", [nd], gs, x_axis=[-math.sin(ALPHA_B), math.cos(ALPHA_B), 0.0],
                      y_axis=[math.cos(ALPHA_B), math.sin(ALPHA_B), 0.0])
        if j == 0:
            B.support(nd, ["z"])
    top = sorted({nd for (j, i, side), nd in g.N.items() if j == len(zs) - 1})
    for nd in top:
        B.support(nd, ["z"])
    lu = B.loadcase("pull of 1 mm")
    for nd in top:
        B.load("SupportDisplacementLoad", lu, node=nd, values={"uz": 1.0e-3})
    levels = [0.5, 1.0, 1.5, 1.8, 2.1, 2.4, 2.7, 3.0, 4.0]
    B.task("nonlinear_static", [B.case(f"pull {u:.1f} mm", {lu: u}) for u in levels], material=True, geometric=True,
           load_steps=5, solver={"sequence": True, "step_growth_iterations": 10, "geometric_theory": "large_displacement"})
    run = Run(B)
    F, peeq = [], []
    for c in run.cases:
        rc = c.quantities["node_reaction"]
        idx = {x: k for k, x in enumerate(rc["rows"])}
        F.append(sum(rc["values"][idx[nd]][2] for nd in top if nd in idx) * 360.0 / 5.0)
        peeq.append(float(np.nanmax(c.quantities["solid_plastic_strain"]["values"][:, :, 6])))
    F = np.array(F)
    k = int(np.argmax(F))
    su, eu = FT_ENGINEERING[-1][1] * 1e6, FT_ENGINEERING[-1][0]
    keep = dict(run=run, F=F, levels=levels, peeq=peeq, A0=math.pi * R0 ** 2, su=su, eu=eu, L=L)
    A0 = math.pi * R0 ** 2
    name = "Round bar of the bolt material in tension up to necking (axisymmetric, large strains, " + ("hex20 reduced)" if quadratic else "hex8 F-bar)")
    return keep, [result(name, "all load levels converged", float(all(c.attrs.get("completion") == "complete" for c in run.cases)), 1.0, "-",
                   "requirement", tol=0.0),
            result(name, "largest force", F.max(), su * A0, "N",
                   "tensile strength (figure 5 of the paper) x original area; the 1 % smaller radius and the levels 0.3 mm apart lower it a little",
                   tol=0.015),
            result(name, "displacement at the largest force", levels[k] * 1e-3, eu * L, "m",
                   "uniform strain at the tensile strength x length; levels 0.3 mm apart", tol=0.15),
            result(name, "force at 4 mm lower than the largest force", float(F[-1] < 0.98 * F.max()), 1.0, "-",
                   "qualitative: the force drops after necking (not a validation)", tol=0.0),
            result(name, "plastic strain in the neck at 4 mm more than twice the uniform strain", float(peeq[-1] > 2 * math.log(1 + eu)), 1.0, "-",
                   "qualitative: the strain localises in the neck (not a validation)", tol=0.0)]



def necking_bar():
    """The necking bar with F-bar hex8."""
    necking_bar.keep, out = _necking(False)
    return out


def necking_bar_hex20():
    """The necking bar with hex20 with reduced integration."""
    necking_bar_hex20.keep, out = _necking(True)
    return out

BENCHMARKS = [finite_strain_bar, necking_bar, necking_bar_hex20]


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
LINE_SEARCH = "inversion"                            # shorten a Newton correction only while it turns an element inside out
KS = 60.0e6                                          # spring for the test set-up (N/m), section 2.1
# grip length -> threaded length within the grip (mm), experimental failure displacement (mm) and maximum force (kN),
# the paper's failure displacements with Rice-Tracey and with Bao-Wierzbicki (C1 0.1 for 118/122, 0.3 for 130/141),
# its maximum force, and the failure mode of the tests (table 1, figure 1)
TESTS = {118: (5.0, 4.3, 151.8, 6.23, 4.84, 155.5, "stripping"), 122: (9.0, 4.8, 152.4, 7.48, 5.32, 151.6, "stripping"),
         130: (13.0, 8.6, 149.1, 8.51, 8.30, 147.2, "fracture"), 141: (28.0, 9.5, 147.3, 9.62, 9.41, 146.0, "fracture")}


def _bolt_r(z, shift, z_shank):
    """Outer radius of the bolt: teeth centred at z = shift + (k + 1/2) P, then a run-out over two pitches in which
    the flat roots rise to the crest (each root at the level of the run-out line at its centre, so that a root stays
    flat and does not become a sharp notch).  Above the run-out the shank has the major diameter of the thread."""
    z = np.asarray(z, float)
    zeta = np.abs(((z - shift) % PM) - PM / 2)
    r = np.clip(D2_BOLT / 2 + (PM / 4 - zeta) / TAN30, D3_BOLT / 2, D_BOLT / 2)
    zc = shift + np.round((z - shift) / PM) * PM                     # centre of the nearest root
    run = D3_BOLT / 2 + (D_BOLT / 2 - D3_BOLT / 2) * np.clip((zc - z_shank) / (2 * PM), 0.0, 1.0)
    return np.maximum(r, run)


def _nut_minor(z, bell=True):
    """Minor radius of the nut with the bell mouth (see _nut_r)."""
    z = np.asarray(z, float)
    if not bell:
        return np.full_like(z, D1_NUT / 2)
    lo, hi = 1.0e-3, 7.0e-3
    f = np.where(z < lo, (lo - z) / lo, np.where(z > hi, (z - hi) / (H_NUT - hi), 0.0))
    return D1_NUT / 2 + f * (D_NUT / 2 - D1_NUT / 2) * 0.95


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
        if v - k2[-1] > max(4 * (z[1] - z[0]), 0.02 * PM):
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


def bolt_assembly(grip, fracture_bolt, levels, n_core=8, n_tooth=4, n_nut_in=4, n_nut_out=6, n_flank=3, name=None, bell=True, geometric=True, mu=0.2, load_steps=2, sliding=None):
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
    B.contact(slave, master, friction=mu, name="bolt thread on nut thread", tolerance=0.05e-3, **({"sliding": sliding} if sliding else {}))
    cases = [B.case(f"pull {u:.2f} mm", {lu: u}) for u in levels]
    geo = dict(geometric=True) if geometric else dict(geometric=False)
    B.task("nonlinear_static", cases, material=True, load_steps=load_steps, solver=dict(sequence=True, **({"geometric_theory": "large_displacement"} if geometric else {})), **geo)
    return B, dict(bolt=bolt, nut=nut, top=top, seat=seat, zb=zb, zn=zn, z_shank=z_shank, levels=levels)


def bolt_rigid_nut(grip, fracture_bolt, levels, n_core=8, n_tooth=4, n_flank=3, name=None, bell=True, load_steps=4, k_flank=None):
    """The bolt alone; the nut is rigid: every node on the loaded (upper) flank of a bolt tooth where it overlaps the
    thread of the nut is held along the normal of the flank by a stiff Ground Spring, and slides freely along it
    (no friction).  Sector of 5 degrees, large strains, the top of the shank pulled by prescribed displacements."""
    from .bolts import _Revolved
    import benchmarks.bolts as bolts_mod
    L_tg = TESTS[grip][0] * 1e-3
    z_bot, z_shank = -2 * PM, H_NUT + L_tg
    play = (D2_NUT - D2_BOLT) / 2 * TAN30
    fb = lambda z: _bolt_r(z, play, z_shank)
    B = Builder(name or f"bolt-m16-tension{grip}", global_restraints={"xx": "fixed", "yy": "fixed", "zz": "fixed"})
    bolt_ext = {"hardening_curve": bolt_curve(), "finite_strain": FINITE, "fracture": fracture_bolt}
    bm = B.material(E, NU, name="bolt 8.8 (FT bolts, W = 0)", category="steel", f_y=bolt_ext["hardening_curve"][0][1], ext=bolt_ext)
    bp = B.solid_property(bm)
    zb = np.concatenate([_lines(fb, z_bot, z_shank + 2 * PM, 0.4e-3, n_flank), z_shank + 2 * PM + _graded2(0, 12e-3, 10, 1.15)[1:]])
    rc = D3_BOLT / 2 - 0.3e-3
    core = _graded2(0.0, rc, n_core, 0.9)
    t = np.linspace(0.0, 1.0, n_tooth + 1)
    Rb = np.array([np.concatenate([core, rc + (fb(np.array([z]))[0] - rc) * t[1:]]) for z in zb])
    Zb = np.repeat(zb[:, None], Rb.shape[1], axis=1)
    old = bolts_mod.ALPHA
    bolts_mod.ALPHA = ALPHA_B
    try:
        bolt = _Revolved(B, Rb, Zb, bp)
    finally:
        bolts_mod.ALPHA = old
    for (j, i, side), nd in bolt.N.items():
        if side == 0:
            B.support(nd, ["y"])
        if bolt.R[j, i] < 1e-12:
            B.support(nd, ["x", "y"])
    gs = B.ground_spring_property(x={"behaviour": "linear", "k": 1.0e13})
    tdir = [-math.sin(ALPHA_B), math.cos(ALPHA_B), 0.0]
    for (j, i, side), nd in bolt.N.items():
        if side == 1 and bolt.R[j, i] > 1e-12:
            B.element("ground_spring1", [nd], gs, x_axis=tdir, y_axis=[math.cos(ALPHA_B), math.sin(ALPHA_B), 0.0])
    # the loaded flanks inside the nut
    nr = Rb.shape[1] - 1
    c30, s30 = math.cos(math.radians(30.0)), math.sin(math.radians(30.0))
    k_area = k_flank or E / 1.0e-3        # N/m3: an elastic foundation for the teeth of the nut, E over about a thread height
    held = []
    for j, z in enumerate(zb):
        if not (0.0 < z < H_NUT) or j == 0 or j == len(zb) - 1:
            continue
        r = Rb[j, nr]
        up = (Rb[j + 1, nr] - r) / (zb[j + 1] - z)
        dn = (r - Rb[j - 1, nr]) / (z - zb[j - 1])
        upper = up < -1.0 or dn < -1.0
        if not upper or r <= _nut_minor(np.array([z]), bell)[0] + 1e-7:
            continue
        # the flank area of the node: half of each neighbouring segment that is on the flank, times the arc of the sector
        seg = 0.0
        for jj, slope in ((j + 1, up), (j - 1, dn)):
            if slope < -1.0:
                seg += 0.5 * math.hypot(Rb[jj, nr] - r, zb[jj] - z)
        area = seg * r * ALPHA_B
        for side, th in ((0, 0.0), (1, ALPHA_B)):
            nd = bolt.N[(j, nr, side)]
            n = [s30 * math.cos(th), s30 * math.sin(th), c30]
            t1 = [-math.sin(th), math.cos(th), 0.0]
            sp = B.ground_spring_property(x={"behaviour": "linear", "k": 0.5 * k_area * area})
            B.element("ground_spring1", [nd], sp, x_axis=n, y_axis=t1)
            held.append(nd)
    jt = len(zb) - 1
    top = sorted({nd for (j, i, side), nd in bolt.N.items() if j == jt})
    for nd in top:
        B.support(nd, ["x", "z"])
    lu = B.loadcase("pull of 1 mm")
    for nd in top:
        B.load("SupportDisplacementLoad", lu, node=nd, values={"uz": 1.0e-3})
    cases = [B.case(f"pull {u:.2f} mm", {lu: u}) for u in levels]
    B.task("nonlinear_static", cases, material=True, load_steps=load_steps, solver={"sequence": True, "step_growth_iterations": 10, "line_search": LINE_SEARCH,
                                                                                          "geometric_theory": "large_displacement"},
           geometric=True)
    return B, dict(bolt=bolt, top=top, held=held, zb=zb, z_shank=z_shank, levels=levels, Rb=Rb)


def bolt_hex20(grip, fracture_bolt, levels, n_core=4, n_tooth=2, n_flank=2, name=None, bell=True, load_steps=4, k_flank=None):
    """As bolt_rigid_nut with quadratic elements: hex20 with 2 x 2 x 2 points (solid_formulation
    "reduced_integration"), wedge15 at the axis.  The flank foundation is spread over the nodes with the weights of a
    quadratic face (1/6, 4/6, 1/6 along the flank, the same over the sector on the corner lines)."""
    L_tg = TESTS[grip][0] * 1e-3
    z_bot, z_shank = -2 * PM, H_NUT + L_tg
    play = (D2_NUT - D2_BOLT) / 2 * TAN30
    fb = lambda z: _bolt_r(z, play, z_shank)
    B = Builder(name or f"bolt-m16-tension{grip}", global_restraints={"xx": "fixed", "yy": "fixed", "zz": "fixed"})
    bolt_ext = {"hardening_curve": bolt_curve(), "finite_strain": True, "fracture": fracture_bolt}
    bm = B.material(E, NU, name="bolt 8.8 (FT bolts, W = 0)", category="steel", f_y=bolt_ext["hardening_curve"][0][1], ext=bolt_ext)
    bp = B.solid_property(bm, extensions={"osmf_solver": {"solid_formulation": "reduced_integration"}})
    B.uses_extension = True
    zc = np.concatenate([_lines(fb, z_bot, z_shank + 2 * PM, 0.5e-3, n_flank), z_shank + 2 * PM + _graded2(0, 12e-3, 6, 1.2)[1:]])
    zb = _halves(zc)
    rc = D3_BOLT / 2 - 0.3e-3
    core = _halves(_graded2(0.0, rc, n_core, 0.85))
    t = _halves(np.linspace(0.0, 1.0, n_tooth + 1))
    Rb = np.array([np.concatenate([core, rc + (fb(np.array([z]))[0] - rc) * t[1:]]) for z in zb])
    Zb = np.repeat(zb[:, None], Rb.shape[1], axis=1)
    bolt = _Revolved2(B, Rb, Zb, bp)
    ca, sa = math.cos(ALPHA_B), math.sin(ALPHA_B)
    gs = B.ground_spring_property(x={"behaviour": "linear", "k": 1.0e13})
    for (j, i, sd), nd in bolt.N.items():
        if Rb[j, i] < 1e-12:
            if sd == 0:
                B.support(nd, ["x", "y"])
        elif sd == 0:
            B.support(nd, ["y"])
        elif sd == 2:
            B.element("ground_spring1", [nd], gs, x_axis=[-sa, ca, 0.0], y_axis=[ca, sa, 0.0])
    # the loaded flanks inside the nut: cells of the outer surface whose profile falls steeply, engaged with the nut
    nr = Rb.shape[1] - 1
    c30, s30 = math.cos(math.radians(30.0)), math.sin(math.radians(30.0))
    k_area = k_flank or E / 1.0e-3        # N/m3: an elastic foundation for the teeth of the nut, E over about a thread height
    weight = {}
    for j in range(0, len(zb) - 2, 2):
        zm = zb[j + 1]
        slope = (Rb[j + 2, nr] - Rb[j, nr]) / (zb[j + 2] - zb[j])
        if not (0.0 < zm < H_NUT) or slope >= -1.0 or Rb[j + 1, nr] <= _nut_minor(np.array([zm]), bell)[0] + 1e-7:
            continue
        Ls = math.hypot(Rb[j + 2, nr] - Rb[j, nr], zb[j + 2] - zb[j])
        for jj, w in ((j, 1 / 6), (j + 1, 4 / 6), (j + 2, 1 / 6)):
            weight[jj] = weight.get(jj, 0.0) + w * Ls
    held = []
    for j, wz in weight.items():
        r = Rb[j, nr]
        sides = ((0, 1 / 6), (1, 4 / 6), (2, 1 / 6)) if j % 2 == 0 else ((0, 0.5), (2, 0.5))
        for sd, wt in sides:
            th = ALPHA_B * sd / 2
            nd = bolt.N[(j, nr, sd)]
            sp = B.ground_spring_property(x={"behaviour": "linear", "k": k_area * wz * wt * r * ALPHA_B})
            B.element("ground_spring1", [nd], sp, x_axis=[s30 * math.cos(th), s30 * math.sin(th), c30],
                      y_axis=[-math.sin(th), math.cos(th), 0.0])
            held.append(nd)
    jt = len(zb) - 1
    top = sorted({nd for (j, i, sd), nd in bolt.N.items() if j == jt})
    for nd in top:
        B.support(nd, ["x", "z"])
    lu = B.loadcase("pull of 1 mm")
    for nd in top:
        B.load("SupportDisplacementLoad", lu, node=nd, values={"uz": 1.0e-3})
    cases = [B.case(f"pull {u:.2f} mm", {lu: u}) for u in levels]
    B.task("nonlinear_static", cases, material=True, load_steps=load_steps, geometric=True,
           solver={"sequence": True, "step_growth_iterations": 10, "line_search": LINE_SEARCH, "geometric_theory": "large_displacement",
                   "min_step_fraction": 1.0 / 64})
    return B, dict(bolt=bolt, top=top, held=held, zb=zb, z_shank=z_shank, levels=levels, Rb=Rb)


RT = {"criterion": "rice_tracey", "alpha": 2.0, "beta": -1.5}
BW = {"criterion": "bao_wierzbicki", "C1": 0.3, "C2": 1.4}       # C1 of the paper for the grips 130 and 141
U_MAX = {130: 6.1, 141: 7.2}                                    # mm at the top of the model, past the failure of the paper


def _bolt_test(grip, reuse=None):
    """Tension test `grip` of table 1 with the rigid nut: force, failure displacement (Rice-Tracey in the solver,
    Bao-Wierzbicki summed afterwards from the results of the levels 0.1 mm apart) and where the bolt fails."""
    reuse = bool(os.environ.get("OSMF_REUSE")) if reuse is None else reuse
    levels = [round(0.1 * k, 1) for k in range(1, int(round(U_MAX[grip] / 0.1)) + 1)]
    B, d = bolt_hex20(grip, RT, levels, load_steps=4)
    run = Run.load(B) if reuse and (OUT / f"{B.name}.smf").exists() else Run(B)
    am = run.am
    X = np.asarray(am.xyz, float)
    # the core: elements inside the root of the thread (the paper: fracture starts in the core of the neck; the flat
    # roots of this model meet the flanks in a sharp corner, where the damage index of the surface rises early)
    r_core = D3_BOLT / 2 - 0.3e-3
    cen = {}
    for e in am.elements:
        if e["shape"] in ("hex20", "wedge15"):
            cen[e["id"]] = X[[am.node_index[n] for n in e["nodes"]]].mean(axis=0)
    core = {r for r, x in cen.items() if math.hypot(x[0], x[1]) < r_core}
    F, Drt, Dbw, done, Droot = [], [], [], [], []
    acc, prev = {}, {}
    where = []
    for c in run.cases:
        rc = c.quantities["node_reaction"]
        idx = {x: k for k, x in enumerate(rc["rows"])}
        F.append(sum(rc["values"][idx[nd]][2] for nd in d["top"] if nd in idx) * 360.0 / math.degrees(ALPHA_B))
        done.append(c.attrs.get("completion") == "complete")
        dm, pq = c.quantities["solid_damage"], c.quantities["solid_plastic_strain"]
        eta = {r: np.asarray(v)[:, 0] for r, v in zip(dm["rows"], dm["values"])}
        dmg = {r: np.asarray(v)[:, 1] for r, v in zip(dm["rows"], dm["values"])}
        pe = {r: np.asarray(v)[:, 6] for r, v in zip(pq["rows"], pq["values"])}
        best, root = (-1.0, None), 0.0
        for r in eta:
            p0, e0 = prev.get(r, (np.zeros_like(pe[r]), eta[r]))
            ef = fracture_strain(BW, np.nan_to_num(0.5 * (e0 + eta[r])))
            acc[r] = acc.get(r, 0.0) + np.where(np.isfinite(pe[r]), np.maximum(pe[r] - p0, 0.0) / ef, 0.0)
            prev[r] = (pe[r], eta[r])
            m = float(np.nanmax(dmg[r]))
            if r not in core:
                root = max(root, m)
            elif m > best[0]:
                best = (m, r)
        Drt.append(best[0])
        Droot.append(root)
        Dbw.append(max(float(np.nanmax(acc[r])) for r in core if r in acc))
        where.append(cen[best[1]])
    F, Drt, Dbw = np.array(F), np.array(Drt), np.array(Dbw)
    u = np.array(levels)

    def at_failure(D):
        k = next((k for k in range(len(D)) if D[k] >= 1.0), None)
        if k is None:
            return None, None, None
        D0, u0, F0 = (D[k - 1], u[k - 1], F[k - 1]) if k else (0.0, 0.0, 0.0)
        s = (1.0 - D0) / (D[k] - D0)
        return u0 + s * (u[k] - u0), F0 + s * (F[k] - F0), k
    L_tg, u_test, F_test, u_rt, u_bw, F_fe, mode = TESTS[grip]
    L_model = (d["zb"][-1] - H_NUT) * 1e3                       # mm of the grip in the model
    k_shank = E * math.pi * (D_SHANK / 2) ** 2 / ((grip - L_model) * 1e-3)

    def total(uf, Ff):                                          # mm: the top of the model + the set-up spring + the shank not in the model
        return uf + Ff / KS * 1e3 + Ff / k_shank * 1e3
    name = f"Bolt M16 8.8 in tension, grip {grip} mm ({L_tg:g} mm of free thread), rigid nut"
    src = PAPER + ", table 1"
    ufr, Ffr, kr = at_failure(Drt)
    ufb, Ffb, kb = at_failure(Dbw)
    upto = max(k for k in (kr, kb, int(np.argmax(F))) if k is not None) + 1 if (kr is not None and kb is not None) else len(done)
    out = [result(name, "load levels converged up to the failure", float(all(done[:upto])), 1.0, "-", "requirement", tol=0.0),
           result(name, "largest force against the test", F.max(), F_test * 1e3, "N", src + " (test); rigid nut, curve read from figure 5", tol=0.05),
           result(name, "largest force against the FE model of the paper", F.max(), F_fe * 1e3, "N", src + " (FE)", tol=0.05)]
    keep = dict(run=run, d=d, u=u, F=F, Drt=Drt, Dbw=Dbw, Droot=np.array(Droot), where=where, levels=levels, total=total, grip=grip)
    if ufr is None or ufb is None:
        out.append(result(name, "damage index reaches 1 (Rice-Tracey and Bao-Wierzbicki)", 0.0, 1.0, "-", "requirement", tol=0.0))
        return out, keep
    zf = where[kr][2]
    region = H_NUT < zf < d["z_shank"] + 2 * PM
    keep.update(ufr=ufr, Ffr=Ffr, ufb=ufb, Ffb=Ffb, kr=kr, kb=kb, zf=zf)
    note = "not a strict validation: a rigid nut, the material curve read from a figure, and a damage index that depends on the mesh after necking"
    out += [result(name, "failure displacement, Rice-Tracey, against the FE model of the paper", total(ufr, Ffr), u_rt, "mm", src + " (FE, Rice-Tracey)", note, tol=0.15),
            result(name, "failure displacement, Bao-Wierzbicki C1 = 0.3, against the FE model of the paper", total(ufb, Ffb), u_bw, "mm",
                    src + " (FE, Bao-Wierzbicki)", note, tol=0.15),
            result(name, "failure displacement, Rice-Tracey, against the test", total(ufr, Ffr), u_test, "mm", src + " (test)", note, tol=0.15),
            result(name, "fracture starts in the core of the free thread (test: " + mode + ")", float(region), 1.0, "-",
                   src + ", section 5: from the core of the necking region", tol=0.0)]
    return out, keep


def bolt_tension_130():
    """Test Tension130 of table 1 (13 mm of free thread)."""
    out, bolt_tension_130.keep = _bolt_test(130)
    return out


def bolt_tension_141():
    """Test Tension141 of table 1 (28 mm of free thread)."""
    out, bolt_tension_141.keep = _bolt_test(141)
    return out


# calculations of about an hour: run only when named (python -m benchmarks.run bolt_tension)
LONG = [bolt_tension_130, bolt_tension_141]
