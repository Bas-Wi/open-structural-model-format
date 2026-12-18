"""Benchmarks for dynamics: natural frequencies, response spectrum, time history and harmonic response."""
from __future__ import annotations

import math

import numpy as np

from osmf_solver import analysis
from osmf_solver.builder import Builder
from osmf_solver.fem import System
from osmf_solver.package import read_package

from .common import Grid, Run, result
from .nonlinear import shell_grid
from .shells import _form

NAFEMS_FV = "NAFEMS, Selected Benchmarks for Natural Frequency Analysis (1987)"
NAFEMS_FRV = "NAFEMS, Selected Benchmarks for Forced Vibration (1989), test 5"


def _beam_model(name, L, nel, E, nu, rho, sec, supports, plane=True, shear=True):
    B = Builder(name, global_restraints={"y": "fixed", "xx": "fixed", "zz": "fixed"} if plane else None)
    if not shear:
        sec = dict(sec, shear_area_y=1e4 * sec["area"], shear_area_z=1e4 * sec["area"])
    prop = B.beam_property(B.material(E, nu, density=rho), B.section(**sec))
    ns = [B.node(L * i / nel, 0, 0) for i in range(nel + 1)]
    for i, d in supports.items():
        B.support(ns[i], d)
    for i in range(nel):
        B.element("beam2", [ns[i], ns[i + 1]], prop)
    return B, ns


def beam_frequencies():
    """Slender simply supported beam and cantilever: Euler-Bernoulli frequencies."""
    L, E, rho, b, h = 10.0, 2.1e11, 7850.0, 0.1, 0.2
    A, I = b * h, b * h ** 3 / 12
    sec = dict(area=A, i_y=I, i_z=h * b ** 3 / 12, i_t=1e-4)
    out = []
    B, ns = _beam_model("dyn-beam-ss", L, 20, E, 0.3, rho, sec, {0: ("x", "z"), 20: ("z",)}, shear=False)
    B.task("modal", [B.case("modes", {})], modes=4)
    r = Run(B)
    fs = sorted(a["frequency"] for a, _, _ in r.case().subs)
    c = math.sqrt(E * I / (rho * A))
    # exact with rotary inertia: w^2 = (n pi / L)^4 c^2 / (1 + (n pi / L)^2 I / A)
    k = 0
    for n in (1, 2, 3):
        kn = n * math.pi / L
        ref = kn * kn * c / math.sqrt(1 + kn * kn * I / A) / (2 * math.pi)
        out.append(result("Simply supported beam, 20 beam2", f"frequency of bending mode {n}", fs[k], ref, "Hz", "exact (Rayleigh beam)", tol=0.002))
        k += 1
    B, ns = _beam_model("dyn-beam-cant", L, 20, E, 0.3, rho, sec, {0: ("x", "z", "yy")}, shear=False)
    B.task("modal", [B.case("modes", {})], modes=3)
    r = Run(B)
    fs = sorted(a["frequency"] for a, _, _ in r.case().subs)
    for n, lam in ((1, 1.875104), (2, 4.694091)):
        ref = (lam / L) ** 2 * c / (2 * math.pi)
        out.append(result("Cantilever, 20 beam2", f"frequency of bending mode {n}", fs[n - 1], ref, "Hz", "Euler-Bernoulli", tol=0.005,
                          note="the reference has no rotary inertia"))
    return out


def plate_frequencies():
    """Simply supported square plate: f_mn = pi/2 (m^2 + n^2) / a^2 sqrt(D / (rho t))."""
    a, t, E, nu, rho = 2.0, 0.02, 2.1e11, 0.3, 7850.0
    D = E * t ** 3 / (12 * (1 - nu * nu))
    out = []
    for kind, n in (("quad4", 16), ("quad8", 8), ("tri3", 16), ("mitc4", 16), ("mitc9", 8)):
        B = Builder(f"dyn-plate-{kind}", global_restraints={"x": "fixed", "y": "fixed", "zz": "fixed"})
        prop = B.shell_property(B.material(E, nu, density=rho), t, **_form(kind))
        N, f = shell_grid(B, prop, kind, n, n, lambda s, v: (a * s, a * v, 0.0))
        for (i, j), nd in N.items():
            if i in (0, n * f) or j in (0, n * f):
                B.support(nd, ("z",))
        B.task("modal", [B.case("modes", {})], modes=4)
        r = Run(B)
        fs = sorted(x["frequency"] for x, _, _ in r.case().subs)
        for k, (m, nn) in enumerate(((1, 1), (1, 2), (2, 1), (2, 2))):
            if k == 2:
                continue
            ref = math.pi / 2 * (m * m + nn * nn) / a ** 2 * math.sqrt(D / (rho * t))
            out.append(result(f"Simply supported plate {kind} {n}x{n}", f"frequency of mode ({m},{nn})", fs[k], ref, "Hz", "Kirchhoff plate theory", tol=(0.08 if k == 3 else 0.03) if kind == "tri3" else 0.02, note="tri3 (MITC3) is stiff for short waves on this mesh" if kind == "tri3" else ""))
    return out


def nafems_fv32():
    """NAFEMS FV32: tapered membrane cantilever, in-plane modes."""
    E, nu, rho, t, L = 2.0e11, 0.3, 8000.0, 0.05, 10.0
    ref = (44.623, 130.03, 162.70, 246.05, 379.90, 391.44)
    out = []
    for kind, nx, ny in (("quad8", 16, 8), ("quad4", 32, 16)):
        B = Builder(f"dyn-fv32-{kind}", global_restraints={"z": "fixed", "xx": "fixed", "yy": "fixed"})
        prop = B.shell_property(B.material(E, nu, density=rho), t)
        N, f = shell_grid(B, prop, kind, nx, ny, lambda s, v: (L * s, (2.5 - 2.0 * s) * (2 * v - 1), 0.0))
        for (i, j), nd in N.items():
            if i == 0:
                B.support(nd, ("x", "y", "zz"))
        B.task("modal", [B.case("modes", {})], modes=6)
        r = Run(B)
        fs = sorted(x["frequency"] for x, _, _ in r.case().subs)
        for k in range(6):
            out.append(result(f"NAFEMS FV32 {kind} {nx}x{ny}", f"frequency of mode {k + 1}", fs[k], ref[k], "Hz", NAFEMS_FV, tol=0.01 if kind == "quad8" else 0.02))
    return out


def nafems_fv52():
    """NAFEMS FV52: simply supported thick square plate of solid elements (three rigid-body modes first)."""
    E, nu, rho = 2.0e11, 0.3, 8000.0
    ref = {4: 45.897, 5: 109.44, 6: 109.44, 7: 167.89, 8: 193.59, 9: 206.19, 10: 206.19}
    # the same meshes as the Altair OptiStruct verification problem OS-V: 0455 (ratios to the NAFEMS values)
    other = {"hex20": {4: 0.9760, 5: 1.0101, 6: 1.0101, 7: 1.0072, 8: 1.0017, 9: 1.0022, 10: 1.0022},
             "hex8": {4: 0.9874, 5: 1.0413, 6: 1.0413, 7: 1.0322, 8: 1.0164, 9: 1.0164, 10: 1.0164}}
    out = []
    for kind, n, nz in (("hex20", 4, 1), ("hex8", 8, 3)):
        B = Builder(f"dyn-fv52-{kind}")
        prop = B.solid_property(B.material(E, nu, density=rho))
        g = Grid(B, np.linspace(0, 10, n + 1), np.linspace(0, 10, n + 1), np.linspace(-0.5, 0.5, nz + 1), None, kind == "hex20").fill(kind, prop)
        for (i, j, k), nd in g.N.items():
            if k == 0 and (i in (0, g.ni) or j in (0, g.nj)):
                B.support(nd, ("z",))
        B.task("modal", [B.case("modes", {})], modes=10)
        r = Run(B)
        fs = sorted(x["frequency"] for x, _, _ in r.case().subs)
        name = f"NAFEMS FV52 {kind} {n}x{n}x{nz}"
        out.append(result(name, "rigid-body modes 1-3: largest frequency + 1", max(fs[:3]) + 1, 1.0, "Hz", NAFEMS_FV, tol=1e-3))
        for m, v in ref.items():
            out.append(result(name, f"frequency of mode {m}", fs[m - 1], v, "Hz", NAFEMS_FV, tol=0.05,
                              note="coarse mesh as prescribed; the line support under the plate makes finer meshes softer"))
            out.append(result(name, f"mode {m} against OptiStruct, same mesh", fs[m - 1], v * other[kind][m], "Hz",
                              "Altair OptiStruct verification OS-V: 0455 (published ratios, 4 digits)", tol=5e-4))
    return out


def _system(B, folder="benchmarks/out"):
    from .common import OUT
    path = B.write(OUT / f"{B.name}.smf")
    pkg = read_package(path)
    am = next(iter(pkg.analysis_models.values()))
    return pkg, am, System(pkg, am)


def nafems_deep_beam():
    """NAFEMS forced vibration test 5: deep simply supported beam, frequencies, step load and harmonic load."""
    L, E, nu, rho, a = 10.0, 2.0e11, 0.3, 8000.0, 2.0
    A, I = a * a, a ** 4 / 12
    sec = dict(area=A, i_y=I, i_z=I, i_t=0.1406 * a ** 4, shear_area_y=0.85 * A, shear_area_z=0.85 * A)
    nel = 20
    B, ns = _beam_model("dyn-nafems-deep-beam", L, nel, E, nu, rho, sec, {0: ("x", "z"), nel: ("z",)})
    lc = B.loadcase("q")
    for e in B.elements:
        B.load("BeamLineLoad", lc, beam=e["id"], axes="global", values={"fz": 1.0e6}) if False else None
    q = 1.0e6
    for i, n in enumerate(ns):
        B.load("NodeLoad", lc, node=n, values={"fz": q * L / nel * (0.5 if i in (0, nel) else 1.0)})
    B.task("modal", [B.case("modes", {})], modes=3)
    B.task("linear_static", [B.case("static", {lc: 1.0})])
    r = Run(B)
    fs = sorted(x["frequency"] for x, _, _ in r.cases[0].subs)
    mid = ns[nel // 2]
    out = [result("NAFEMS deep beam, 20 beam2", "frequency of mode 1", fs[0], 42.65, "Hz", NAFEMS_FRV, tol=0.01),
           result("NAFEMS deep beam, 20 beam2", "static deflection at midspan", r.u(mid, 1)[2], 0.538e-3, "m", NAFEMS_FRV, tol=0.01)]
    pkg, am, sys = _system(B)
    k = 6 * am.node_index[mid] + 2
    factors = {lc: 1.0}
    # step load, damping 2 % on mode 1 (Rayleigh, on modes 1 and 3)
    w1, w3 = 2 * math.pi * fs[0], 2 * math.pi * fs[-1]
    zeta = 0.02
    al = 2 * zeta * w1 * w3 / (w1 + w3)
    be = 2 * zeta / (w1 + w3)
    hist = []
    dt = 1.0e-4
    analysis.solve_transient(sys, factors, lambda t: 1.0, dt, 400, damping=(al, be), record=lambda s, t, u, v, a_: hist.append((t, u[k])))
    hist = np.array(hist)
    i = int(np.argmax(hist[:, 1]))
    out.append(result("NAFEMS deep beam, step load", "peak deflection at midspan", hist[i, 1], 1.043e-3, "m", NAFEMS_FRV, tol=0.01))
    out[-1]["curve"] = dict(title="Deep beam under a step load: midspan deflection", xlabel="t (s)", ylabel="w (mm)",
                            series=[dict(name="osmf-solve (Newmark)", x=[float(v) for v in hist[::2, 0]], y=[float(v * 1e3) for v in hist[::2, 1]]),
                                    dict(name="NAFEMS peak", x=[0.0117], y=[1.043], points=True, line=False),
                                    dict(name="static", x=[0.0, float(hist[-1, 0])], y=[0.538, 0.538])])
    out.append(result("NAFEMS deep beam, step load", "time of the peak", hist[i, 0], 0.0117, "s", NAFEMS_FRV, tol=0.02))
    # harmonic load at resonance
    fr = np.linspace(41.5, 44.0, 251)
    amp = np.abs(analysis.solve_harmonic(sys, factors, fr, damping=(al, be))[:, k])
    j = int(np.argmax(amp))
    out.append(result("NAFEMS deep beam, harmonic load", "peak deflection at midspan", amp[j], 13.45e-3, "m", NAFEMS_FRV, tol=0.02))
    out.append(result("NAFEMS deep beam, harmonic load", "frequency of the peak", fr[j], 42.65, "Hz", NAFEMS_FRV, tol=0.01))
    return out


def sdof_and_spectrum():
    """Two-storey shear frame: frequencies and response spectrum against an independent hand calculation."""
    k1, k2, m1, m2 = 4.0e6, 2.0e6, 2000.0, 1000.0
    B = Builder("dyn-two-storey", global_restraints={"y": "fixed", "z": "fixed", "xx": "fixed", "yy": "fixed", "zz": "fixed"})
    n0, n1, n2 = B.node(0, 0, 0), B.node(0, 0, 3), B.node(0, 0, 6)
    B.support(n0, ("x",))
    B.element("spring2", [n0, n1], B.spring_property(x={"behaviour": "linear", "k": k1}), x_axis=[1, 0, 0], y_axis=[0, 1, 0])
    B.element("spring2", [n1, n2], B.spring_property(x={"behaviour": "linear", "k": k2}), x_axis=[1, 0, 0], y_axis=[0, 1, 0])
    B.mass(n1, m1)
    B.mass(n2, m2)
    modal = B.case("modes", {})
    B.task("modal", [modal], modes=2)
    spec = [[0.0, 2.0], [0.1, 5.0], [0.5, 5.0], [2.0, 1.25]]
    for mc in ("srss", "cqc", "abs"):
        B.task("response_spectrum", [B.case(f"spectrum {mc}", {})], name=f"rs-{mc}", modal_case=modal,
               directions=[{"direction": "x", "spectrum": spec}], modal_combination=mc, damping=0.05)
    r = Run(B)
    K = np.array([[k1 + k2, -k2], [-k2, k2]])
    M = np.diag([m1, m2])
    import scipy.linalg
    w2, V = scipy.linalg.eigh(K, M)
    w = np.sqrt(w2)
    out = []
    fs = sorted(a["frequency"] for a, _, _ in r.cases[0].subs)
    for i in range(2):
        out.append(result("Two-storey frame", f"frequency of mode {i + 1}", fs[i], w[i] / (2 * math.pi), "Hz", "eigenvalues of the 2 x 2 system", tol=1e-8))
    U, Fb = [], []
    for i in range(2):
        phi = V[:, i]
        gam = phi @ M @ [1, 1] / (phi @ M @ phi)
        sa = np.interp(2 * math.pi / w[i], [p[0] for p in spec], [p[1] for p in spec])
        u = gam * sa / w[i] ** 2 * phi
        U.append(u[1])
        Fb.append(k1 * u[0])
    U, Fb = np.array(U), np.array(Fb)
    rho = analysis.cqc_rho(w, 0.05)
    refs = {"srss": (math.sqrt((U ** 2).sum()), math.sqrt((Fb ** 2).sum())),
            "cqc": (math.sqrt(U @ rho @ U), math.sqrt(Fb @ rho @ Fb)),
            "abs": (abs(U).sum(), abs(Fb).sum())}
    for n, mc in enumerate(("srss", "cqc", "abs"), start=1):
        q = r.cases[n].quantities
        top = q["node_displacement"]["values"][r.am.node_index[n2], 0]
        base = abs(q["node_reaction"]["values"]).max()
        out.append(result(f"Response spectrum {mc.upper()}", "top displacement", top, refs[mc][0], "m", "hand calculation", tol=1e-8))
        out.append(result(f"Response spectrum {mc.upper()}", "base shear", base, refs[mc][1], "N", "hand calculation", tol=1e-8))
    return out


def nafems_fv2():
    """NAFEMS FV2: pin-ended double cross (8 arms of 5 m, 125 x 125 mm, at 45 degrees) vibrating in its plane.
    The reference values follow from Euler-Bernoulli: an arm pinned at both ends (11.336 Hz) and an arm pinned
    at one end and clamped at the other (17.709 Hz, seven times)."""
    E, nu, rho, L, w = 2.0e11, 0.3, 8000.0, 5.0, 0.125
    A, I = w * w, w ** 4 / 12
    sec = dict(area=A, i_y=I, i_z=I, i_t=0.141 * w ** 4, shear_area_y=1e4 * A, shear_area_z=1e4 * A)
    targets = [11.336] + [17.709] * 7 + [45.345] + [57.390] * 7
    out = []
    for nel in (4, 8):
        B = Builder(f"nafems-fv2-{nel}", global_restraints={"z": "fixed", "xx": "fixed", "yy": "fixed"})
        prop = B.beam_property(B.material(E, nu, density=rho), B.section(**sec))
        c = B.node(0.0, 0.0, 0.0)
        for k in range(8):
            a = k * math.pi / 4
            ns = [c] + [B.node(L * i / nel * math.cos(a), L * i / nel * math.sin(a), 0.0) for i in range(1, nel + 1)]
            B.support(ns[-1], ("x", "y"))
            for i in range(nel):
                B.element("beam2", [ns[i], ns[i + 1]], prop)
        B.task("modal", [B.case("modes", {})], modes=16)
        r = Run(B)
        fs = sorted(x["frequency"] for x, _, _ in r.case().subs)
        for k in (0, 1, 7, 8, 9, 15):
            out.append(result(f"NAFEMS FV2, {nel} beam2 per arm", f"frequency {k + 1}", fs[k], targets[k], "Hz", f"{NAFEMS_FV}, test FV2", tol=0.01,
                              note="the reference takes the arms as inextensible; their axial stiffness splits the seven equal frequencies by up to 0.6 %"))
    return out


def nafems_fv16():
    """NAFEMS FV16: cantilevered thin square plate, 10 x 10 x 0.05 m, clamped along one edge: six frequencies."""
    E, nu, rho, a, t = 2.0e11, 0.3, 8000.0, 10.0, 0.05
    targets = [0.421, 1.029, 2.582, 3.306, 3.753, 6.555]
    out = []
    for kind, n in (("quad4", 16), ("quad8", 8), ("mitc4", 16), ("mitc9", 8)):
        B = Builder(f"nafems-fv16-{kind}-{n}", global_restraints={"x": "fixed", "y": "fixed", "zz": "fixed"})
        prop = B.shell_property(B.material(E, nu, density=rho), t, **_form(kind))
        N, f = shell_grid(B, prop, kind, n, n, lambda s, v: (a * s, a * v, 0.0))
        for (i, j), nd in N.items():
            if i == 0:
                B.support(nd, ("z", "xx", "yy"))
        B.task("modal", [B.case("modes", {})], modes=6)
        r = Run(B)
        fs = sorted(x["frequency"] for x, _, _ in r.case().subs)
        for k in range(6):
            out.append(result(f"NAFEMS FV16 {kind} {n}x{n}", f"frequency {k + 1}", fs[k], targets[k], "Hz", f"{NAFEMS_FV}, test FV16", tol=0.01))
    return out


BENCHMARKS = [beam_frequencies, plate_frequencies, nafems_fv2, nafems_fv16, nafems_fv32, nafems_fv52, nafems_deep_beam, sdof_and_spectrum]
