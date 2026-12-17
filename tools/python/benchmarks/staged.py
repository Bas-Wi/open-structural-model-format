"""Benchmarks for staged calculations: construction stages, creep and shrinkage."""
from __future__ import annotations

import numpy as np

from osmf_solver import concrete
from osmf_solver.builder import Builder

from .common import Run, result

PLANE = {"y": "fixed", "xx": "fixed", "zz": "fixed"}
E, RHO, G = 3.3e10, 2500.0, 9.81
BW, H = 0.4, 0.8
A, I = BW * H, BW * H ** 3 / 12
STEPS = 24
CS = dict(f_cm=38e6, rh=70.0, h0=2 * A / (2 * (BW + H)), cement="N", t_s=3.0)
PAR = dict(fcm=38.0, rh=70.0, h0=CS["h0"] * 1e3, cement="N")


def _beam(B, L, nel, x0=0.0, density=RHO, creep=False, first=None):
    mat = B.material(E, 0.2, density=density, category="concrete")
    if creep:
        B.structural["materials"][-1]["extensions"] = {"osmf_solver": {"creep_shrinkage": dict(CS, **(creep if isinstance(creep, dict) else {}))}}
        B.uses_extension = True
    prop = B.beam_property(mat, B.section(area=A, i_y=I, i_z=H * BW ** 3 / 12, i_t=0.01), element_type="beam_no_shear")
    ns = [first if (first and i == 0) else B.node(x0 + L * i / nel, 0, 0) for i in range(nel + 1)]
    els = [B.element("beam2", [ns[i], ns[i + 1]], prop) for i in range(nel)]
    return ns, els, prop


def _state(B, name, deltas, parent=None):
    return B._obj("structural_states", "StructuralState", name=name, parent=parent, deltas=deltas)


def _staged(B, stages, solver=None, **settings):
    keys = {}
    if solver:
        keys["extensions"] = {"osmf_solver": solver}
        B.uses_extension = True
    return B._obj("analysis_tasks", "AnalysisTask", store=B.calc, name="staged", analysis_model=B.am["id"],
                  structural_state=stages[-1]["state"], analysis_type=dict(kind="staged", stages=stages, **settings), **keys)


def _my(r, el, n, end=-1):
    q = r.case(n).quantities["beam_force"]
    return q["values"][q["rows"].index(el)][end][q["components"].split().index("my")]


def span_by_span():
    """Two-span beam built span by span, then the middle support taken away."""
    L, nel = 10.0, 8
    q = RHO * A * G
    B = Builder("staged-span-by-span", global_restraints=PLANE)
    n1, e1, _ = _beam(B, L, nel)
    n2, e2, _ = _beam(B, L, nel, x0=L, first=n1[-1])
    B.support(n1[0], ("x", "z"))
    B.support(n1[-1], ("z",))
    B.support(n2[-1], ("z",))
    s1 = _state(B, "span 1", [])
    s2 = _state(B, "span 2", [dict(kind="add", object=e) for e in e2], parent=s1)
    s3 = _state(B, "no pier", [dict(kind="change_support", object=n1[-1], support={})], parent=s2)
    g1 = B.loadcase("g span 1", category="permanent", self_weight_factor=1.0)
    g2 = B.loadcase("g span 2", category="permanent", self_weight_factor=1.0, self_weight_state=s2)
    c = [B.case("stage 1", {g1: 1.0}), B.case("stage 2", {g2: 1.0}), B.case("stage 3", {})]
    _staged(B, [dict(state=s1, case=c[0]), dict(state=s2, case=c[1]), dict(state=s3, case=c[2])])
    r = Run(B)
    name = "Two spans built span by span"
    src = "beam theory, superposition of the stages"
    EI = E * I
    mid1 = n1[nel // 2]
    w1 = 5 * q * L ** 4 / (384 * EI)
    MB = -q * L ** 2 / 16                       # load on span 2 only of the two-span beam
    w2 = w1 + MB * L ** 2 / (16 * EI)           # hogging moment lifts span 1
    out = [result(name, "stage 1: deflection of span 1", -r.u(mid1, 0)[2], w1, "m", src, tol=1e-6),
           result(name, "stage 2: moment over the pier (hogging)", _my(r, e1[-1], 1), -MB, "N.m", src, tol=1e-6),
           result(name, "stage 2: deflection of span 1", -r.u(mid1, 1)[2], w2, "m", src, tol=1e-6),
           result(name, "stage 2: sum of the reactions", r.reaction_sum(1)[2], 2 * q * L, "N", "equilibrium", tol=1e-9),
           result(name, "stage 3 (pier removed): moment at the middle", -_my(r, e1[-1], 2), q * (2 * L) ** 2 / 8, "N.m", src, tol=1e-6),
           result(name, "stage 3: sum of the reactions", r.reaction_sum(2)[2], 2 * q * L, "N", "equilibrium", tol=1e-9)]
    # deflection at the pier after its removal: stage 2 state plus the pier reaction on the 2L span
    RB = q * L / 2 + q * L / 2 + 2 * abs(MB) / L
    out.append(result(name, "stage 3: deflection at the removed pier", -r.u(n1[-1], 2)[2], RB * (2 * L) ** 3 / (48 * EI), "m", src, tol=1e-6))
    return out


def temporary_prop():
    """Beam on a temporary prop at midspan; taking the prop away gives the simply supported beam."""
    L, nel = 12.0, 8
    q = RHO * A * G
    B = Builder("staged-temporary-prop", global_restraints=PLANE)
    ns, els, prop = _beam(B, L, nel)
    foot = B.node(L / 2, 0, -3.0)
    strut = B.beam_property(B.material(2.1e11, 0.3), B.section(area=0.01, i_y=1e-5, i_z=1e-5, i_t=1e-5), element_type="bar")
    pe = B.element("beam2", [foot, ns[nel // 2]], strut)
    B.support(ns[0], ("x", "z"))
    B.support(ns[-1], ("z",))
    B.support(foot, ("x", "z"))
    s1 = _state(B, "propped", [])
    s2 = _state(B, "prop removed", [dict(kind="remove", object=pe)], parent=s1)
    g = B.loadcase("g", category="permanent", self_weight_factor=1.0)
    c = [B.case("self-weight", {g: 1.0}), B.case("strike the prop", {})]
    _staged(B, [dict(state=s1, case=c[0]), dict(state=s2, case=c[1])])
    r = Run(B)
    name = "Beam on a temporary prop"
    src = "beam theory"
    return [result(name, "propped: moment over the prop below q L^2 / 32 (prop shortens)", float(0 < _my(r, els[nel // 2 - 1], 0) < q * L ** 2 / 32), 1.0, "-", "", tol=0),
            result(name, "prop removed: midspan moment", -_my(r, els[nel // 2 - 1], 1), q * L ** 2 / 8, "N.m", src, tol=1e-6),
            result(name, "prop removed: midspan deflection", -r.u(ns[nel // 2], 1)[2], 5 * q * L ** 4 / (384 * E * I), "m", src, tol=1e-6),
            result(name, "prop removed: sum of the reactions", r.reaction_sum(1)[2], q * L, "N", "equilibrium", tol=1e-9)]


def free_creep_and_shrinkage():
    """Statically determinate cantilever: creep multiplies the deflection by 1 + phi, shrinkage shortens it."""
    L, nel, P = 4.0, 8, 50e3
    B = Builder("staged-free-creep", global_restraints=PLANE)
    ns, els, _ = _beam(B, L, nel, density=0.0, creep=True)
    B.support(ns[0], ("x", "z", "yy"))
    s1 = _state(B, "load", [])
    s2 = _state(B, "later", [], parent=s1)
    lc = B.loadcase("P")
    B.load("NodeLoad", lc, node=ns[-1], values={"fz": -P})
    c = [B.case("load at 28 d", {lc: 1.0}), B.case("10 000 d", {})]
    _staged(B, [dict(state=s1, case=c[0], time=28.0), dict(state=s2, case=c[1], time=10000.0)], time_dependent=True)
    r = Run(B)
    phi = concrete.creep_coefficient(10000.0, 28.0, **PAR)
    eps = concrete.shrinkage_strain(10000.0, 3.0, 30.0, 70.0, PAR["h0"]) - concrete.shrinkage_strain(28.0, 3.0, 30.0, 70.0, PAR["h0"])
    w0 = P * L ** 3 / (3 * E * I)
    name = "Free creep and shrinkage of a cantilever"
    src = "EN 1992-1-1 Annex B: w (1 + phi), eps_cs L"
    return [result(name, "tip deflection at 28 days", -r.u(ns[-1], 0)[2], w0, "m", "P L^3 / 3 EI", tol=1e-6),
            result(name, "tip deflection at 10 000 days", -r.u(ns[-1], 1)[2], w0 * (1 + phi), "m", src,
                   "the moment enters as its mean per element", tol=0.005),
            result(name, "shortening by shrinkage between 28 and 10 000 days", -r.u(ns[-1], 1)[0], eps * L, "m", src, tol=1e-6),
            result(name, "clamping moment unchanged", _my(r, els[0], 1, 0) / _my(r, els[0], 0, 0), 1.0, "-", "statically determinate", tol=1e-9)]


def _volterra(times, rhs, t_load=None):
    """Independent step-by-step solution of sum_j dx_j * mean(1 + phi(t_i, tau)) = rhs(t_i), trapezoidal in tau."""
    J = lambda t, tau: 1.0 + (concrete.creep_coefficient(t, tau, **PAR) if t > tau else 0.0)
    dx = []
    for i in range(1, len(times)):
        acc = sum(d * 0.5 * (J(times[i], times[j]) + J(times[i], times[j - 1])) for j, d in enumerate(dx, start=1))
        own = 0.5 * (1.0 + J(times[i], times[i - 1]))
        dx.append((rhs(times[i]) - acc) / own)
    return float(sum(dx))


def restrained_shrinkage():
    """Bar fixed at both ends: the shrinkage force relaxes by creep. Checked against an independent solution of
    the Volterra integral equation."""
    L, nel = 6.0, 4
    B = Builder("staged-restrained-shrinkage", global_restraints=PLANE)
    ns, els, _ = _beam(B, L, nel, density=0.0, creep=True)
    B.support(ns[0], ("x", "z", "yy"))
    B.support(ns[-1], ("x", "z"))
    s1 = _state(B, "start", [])
    s2 = _state(B, "later", [], parent=s1)
    c = [B.case("7 d", {}), B.case("10 000 d", {})]
    out = []
    _staged(B, [dict(state=s1, case=c[0], time=7.0), dict(state=s2, case=c[1], time=10000.0)], time_dependent=True,
            solver={"creep_steps": STEPS})
    r = Run(B)
    q = r.case(1).quantities["beam_force"]
    N = q["values"][0][0][0]
    sh = lambda t: concrete.shrinkage_strain(t, 3.0, 30.0, 70.0, PAR["h0"])
    times = 7.0 + np.concatenate([[0.0], np.geomspace(1e-3, 10000.0 - 7.0, 400)])
    x = _volterra(times, lambda t: sh(t) - sh(7.0))
    Nref = E * A * x
    N_el = E * A * (sh(10000.0) - sh(7.0))
    name = "Restrained shrinkage with relaxation by creep"
    out.append(result(name, "normal force at 10 000 days", N, Nref, "N", "Volterra integral equation, 400 steps (independent code)",
                      f"without creep the force would be {N_el / 1e3:.0f} kN; 24 time steps", tol=0.01))
    return out


def made_continuous():
    """Two simply supported spans under self-weight, made continuous: creep moves the pier moment towards that
    of the beam built in one go (CEB redistribution), checked against the Volterra equation."""
    L, nel = 10.0, 10
    q = RHO * A * G
    B = Builder("staged-made-continuous", global_restraints=PLANE)
    n1, e1, prop = _beam(B, L, nel, creep=True)
    n2, e2, _ = _beam(B, L, nel, x0=L, first=n1[-1], creep=True)
    hinged = B.beam_property(B.structural["materials"][0]["id"], B.structural["sections"][0]["id"], element_type="beam_no_shear",
                             releases_j={"yy": "released"})
    B.elements[nel - 1]["property"] = hinged
    B.support(n1[0], ("x", "z"))
    B.support(n1[-1], ("z",))
    B.support(n2[-1], ("z",))
    s1 = _state(B, "two simple spans", [])
    s2 = _state(B, "continuous", [dict(kind="replace", object=e1[-1], field="property", value=prop)], parent=s1)
    s3 = _state(B, "long term", [], parent=s2)
    g = B.loadcase("g", category="permanent", self_weight_factor=1.0)
    c = [B.case("self-weight at 28 d", {g: 1.0}), B.case("closure at 28 d", {}), B.case("10 000 d", {})]
    _staged(B, [dict(state=s1, case=c[0], time=28.0), dict(state=s2, case=c[1], time=28.0), dict(state=s3, case=c[2], time=10000.0)],
            time_dependent=True)
    r = Run(B)
    M = _my(r, e1[-1], 2)
    phi = lambda t: concrete.creep_coefficient(t, 28.0, **PAR)
    times = 28.0 + np.concatenate([[0.0], np.geomspace(1e-3, 10000.0 - 28.0, 400)])
    xi = _volterra(times, lambda t: phi(t) if t > 28.0 else 0.0)
    Mmono = -q * L ** 2 / 8
    name = "Simple spans made continuous (creep redistribution)"
    return [result(name, "pier moment right after closure", _my(r, e1[-1], 1) / Mmono + 1, 1.0, "-", "no moment yet", tol=1e-9),
            result(name, "pier moment at 10 000 days (hogging)", M, -xi * Mmono, "N.m", "Volterra integral equation, 400 steps (independent code)",
                   f"{xi * 100:.0f} % of the moment of the beam built in one go", tol=0.02),
            result(name, "sum of the reactions at 10 000 days", r.reaction_sum(2)[2], 2 * q * L, "N", "equilibrium", tol=1e-9)]


def composite_girder():
    """Steel girder that carries the wet slab alone and later loads together with the hardened slab: a geometry
    Section whose slab part has `active_from` [M15]; and the same girder held at both ends at its bottom flange,
    through which the Beam axis passes [B23]."""
    Es, Ec, L, nel = 2.1e11, 3.3e10, 16.0, 8
    rect = lambda y0, y1, z0, z1: [[y0, z0], [y1, z0], [y1, z1], [y0, z1]]
    steel_parts = [(-0.15, 0.15, 0.0, 0.02), (-0.006, 0.006, 0.02, 0.58), (-0.15, 0.15, 0.58, 0.6)]
    slab = (-1.0, 1.0, 0.6, 0.8)
    n = Ec / Es

    def props(parts):                       # (area, centroid height, second moment), weights n
        a = sum(w * (y1 - y0) * (z1 - z0) for w, (y0, y1, z0, z1) in parts)
        zc = sum(w * (y1 - y0) * (z1 - z0) * (z0 + z1) / 2 for w, (y0, y1, z0, z1) in parts) / a
        return a, zc, sum(w * (y1 - y0) * ((z1 - z0) ** 3 / 12 + (z1 - z0) * ((z0 + z1) / 2 - zc) ** 2) for w, (y0, y1, z0, z1) in parts)
    As, zs, Is = props([(1.0, p) for p in steel_parts])
    _, _, Ic = props([(1.0, p) for p in steel_parts] + [(n, slab)])

    def build(tag, pinned):
        B = Builder(f"staged-composite-{tag}", global_restraints=PLANE)
        steel = B.material(Es, 0.3, category="steel")
        conc = B.material(Ec, 0.2, category="concrete")
        s1 = _state(B, "steel girder", [])
        s2 = _state(B, "slab hardened", [], parent=s1)
        sec = B.section_geometry([dict(outline=rect(*p)) for p in steel_parts] + [dict(outline=rect(*slab), material=conc, active_from=s2)])
        prop = B.beam_property(steel, sec, element_type="beam_no_shear")
        ns = [B.node(L * i / nel, 0, 0) for i in range(nel + 1)]
        els = [B.element("beam2", [ns[i], ns[i + 1]], prop) for i in range(nel)]
        B.support(ns[0], ("x", "z"))
        B.support(ns[-1], ("x", "z") if pinned else ("z",))
        lcs = [B.loadcase(nm) for nm in ("wet slab", "finishes")]
        for lc, q in zip(lcs, (Q1, Q2)):
            for e in els:
                B.load("BeamLineLoad", lc, beam=e, coordinate_system="global", values_start={"fz": -q})
        return B, ns, els, lcs, (s1, s2)
    Q1, Q2 = 10e3, 15e3
    name = "Composite girder, slab active from a later State"
    B, ns, els, lcs, (s1, s2) = build("stages", False)
    c = [B.case("wet slab on steel", {lcs[0]: 1.0}), B.case("finishes on composite", {lcs[1]: 1.0})]
    _staged(B, [dict(state=s1, case=c[0]), dict(state=s2, case=c[1])])
    r = Run(B)
    mid = ns[nel // 2]
    w1 = 5 * Q1 * L ** 4 / (384 * Es * Is)
    w2 = w1 + 5 * Q2 * L ** 4 / (384 * Es * Ic)
    out = [result(name, "stage 1: deflection on the steel girder alone", -r.u(mid, 0)[2], w1, "m", "5 q L^4 / (384 E I_steel)", tol=1e-6),
           result(name, "stage 2: deflection, later load on the composite section", -r.u(mid, 1)[2], w2, "m", "stage 1 + 5 q L^4 / (384 E I_composite), slab weighted by E_c / E_s", tol=1e-6),
           result(name, "stage 2: midspan moment", -_my(r, els[nel // 2 - 1], 1), (Q1 + Q2) * L ** 2 / 8, "N.m", "equilibrium", tol=1e-6)]
    # base model (the slab is not active): both ends held at the bottom flange, the centroid zs above it
    B, ns, els, lcs, _ = build("eccentric", True)
    B.task("linear_static", [B.case("q", {lcs[0]: 1.0})])
    r = Run(B)
    EI, EA = Es * Is, Es * As
    Hh = zs * Q1 * L ** 3 / (12 * EI) / (L / EA + zs ** 2 * L / EI)
    q = r.case().quantities["node_reaction"]
    out += [result(name, "base model, ends held at the bottom flange: horizontal reaction", abs(q["values"][q["rows"].index(ns[0])][0]), Hh, "N",
                   "force method: H = e q L^3 / (12 EI) / (L / EA + e^2 L / EI)", "the Beam axis passes through the Section origin [B23]", tol=1e-6),
            result(name, "base model, ends held at the bottom flange: deflection", -r.u(ns[nel // 2])[2], 5 * Q1 * L ** 4 / (384 * EI) - Hh * zs * L ** 2 / (8 * EI), "m",
                   "force method", tol=1e-6)]
    return out


BENCHMARKS = [span_by_span, temporary_prop, free_creep_and_shrinkage, restrained_shrinkage, made_continuous, composite_girder]
