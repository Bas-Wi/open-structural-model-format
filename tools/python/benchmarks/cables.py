"""Benchmarks for the cable as an exact elastic catenary [B28, B29]."""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

from osmf_solver import cable as cb
from osmf_solver.builder import Builder

from .common import Run, result

G = 9.81
PLANE = {"y": "fixed", "xx": "fixed", "yy": "fixed", "zz": "fixed"}


def _nl(B, cases, **kw):
    B.task("nonlinear_static", cases, geometric=True, material=False, **kw)


def catenary_level():
    """Almost inextensible cable between level supports, pulled to its span by the exact horizontal force."""
    l, L0, w = 100.0, 110.0, 10.0
    a = brentq(lambda a: 2 * a * math.sinh(l / 2 / a) - L0, 5, 1e4)
    H = w * a
    B = Builder("cable-catenary-level", global_restraints=PLANE)
    mat = B.material(1.0e15, 0.3, density=w / G)
    prop = B.beam_property(mat, B.section(area=1.0, i_y=1.0, i_z=1.0, i_t=1.0), element_type="cable")
    n1, n2 = B.node(0, 0, 0), B.node(95.0, 0, 0)
    B.support(n1, ("x", "z"))
    B.support(n2, ("z",))
    el = B.element("beam2", [n1, n2], prop, cable={"unstressed_length": L0})
    lc = B.loadcase("G+H", self_weight_factor=1.0)
    B.load("NodeLoad", lc, node=n2, values={"fx": H})
    _nl(B, [B.case("G+H", {lc: 1.0})], load_steps=4)
    r = Run(B)
    cr = r.case()
    name = "Catenary between level supports (L0/l = 1.1)"
    src = "closed form (inextensible catenary)"
    bf = cr.quantities["beam_force"]
    k = bf["rows"].index(el)
    geo = cr.quantities["cable_geometry"]["values"][0]
    return [result(name, "span after loading with the exact H", 95.0 + r.u(n2)[0], l, "m", src, tol=1e-6),
            result(name, "sag", geo[0], a * (math.cosh(l / 2 / a) - 1), "m", src, tol=1e-4),
            result(name, "tension at the support", bf["values"][k][0][0], H * math.cosh(l / 2 / a), "N", src, tol=1e-6),
            result(name, "tension at midspan", bf["values"][k][len(bf["positions"]) // 2][0], H, "N", src, tol=1e-6),
            result(name, "vertical reaction at I", cr.quantities["node_reaction"]["values"][0][2], w * L0 / 2, "N", src, tol=1e-6)]


def cable_point_load():
    """Cable under its own weight and a point load: the classic example of Michalos and Birnstiel (1962)."""
    E, A, w, P = 131.0e9, 548.4e-6, 46.12, 35586.0
    L1, L2, span = 125.88, 186.85, 304.8
    B = Builder("cable-point-load", global_restraints=PLANE)
    mat = B.material(E, 0.3, density=w / G / A)
    prop = B.beam_property(mat, B.section(area=A, i_y=1.0, i_z=1.0, i_t=1.0), element_type="cable")
    n1, n2, n3 = B.node(0, 0, 0), B.node(121.92, 0, -29.276), B.node(span, 0, 0)
    for n in (n1, n3):
        B.support(n, ("x", "z"))
    B.element("beam2", [n1, n2], prop, cable={"unstressed_length": L1})
    B.element("beam2", [n2, n3], prop, cable={"unstressed_length": L2})
    g = B.loadcase("G", self_weight_factor=1.0)
    p = B.loadcase("P")
    B.load("NodeLoad", p, node=n2, values={"fz": -P})
    _nl(B, [B.case("G", {g: 1.0}), B.case("G+P", {g: 1.0, p: 1.0})], load_steps=2)
    r = Run(B)
    d = r.u(n2, 1) - r.u(n2, 0)
    z0 = -29.276 + r.u(n2, 0)[2]
    name = "Cable with self-weight and a point load"
    src = "Jayaraman and Knudson (1981), Tibert (1999): elastic catenary"
    note = "reference values quoted from the literature from memory; they could not be re-read online"
    # independent check: equilibrium of the node solved directly with the catenary equations
    q = np.array([0, 0, -w])

    def res(x, load):
        t1, _ = cb.solve(np.array([x[0], 0, x[1]]), q, L1, E * A)
        t2, _ = cb.solve(np.array([span - x[0], 0, -x[1]]), q, L2, E * A)
        f = -(t1 - q * L1) + t2 + np.array([0, 0, -load])
        return [f[0], f[2]]
    from scipy.optimize import fsolve
    x1 = fsolve(res, [121.0, -35.0], args=(P,), xtol=1e-13)
    pos = np.array([121.92 + r.u(n2, 1)[0], -29.276 + r.u(n2, 1)[2]])
    return [result(name, "sag at the load point under self-weight", -z0, 29.276, "m", src, note, tol=0.005),
            result(name, "vertical displacement by the load", d[2], -5.626, "m", src, note, tol=0.005),
            result(name, "horizontal displacement by the load", d[0], -0.859, "m", src, note, tol=0.005),
            result(name, "x of the load point, against direct solution", pos[0], x1[0], "m", "catenary equations solved directly", tol=1e-7),
            result(name, "z of the load point, against direct solution", pos[1], x1[1], "m", "catenary equations solved directly", tol=1e-7)]


def stay_pretension():
    """Stay cable with a pretension: unstressed length, Ernst modulus in a linear Case against the catenary."""
    E, A, rho, T = 195.0e9, 0.0075, 7850.0, 4.5e6
    d = np.array([120.0, 0.0, -60.0])
    wv = np.array([0, 0, -rho * A * G])
    L0 = cb.length_for_pretension(d, wv, T, E * A)
    out = []
    name = "Stay cable with pretension 4.5 MN"
    for T_, label in ((T, "taut"), (0.6e6, "slack (0.6 MN)")):
        B = Builder(f"cable-stay-{label.split()[0]}", global_restraints=PLANE)
        mat = B.material(E, 0.3, density=rho)
        prop = B.beam_property(mat, B.section(area=A, i_y=1.0, i_z=1.0, i_t=1.0), element_type="cable")
        n1, n2 = B.node(0, 0, 60.0), B.node(120.0, 0, 0)
        B.support(n1, ("x", "z"))
        B.support(n2, ("x", "z"))
        el = B.element("beam2", [n1, n2], prop, cable={"pretension": T_})
        g = B.loadcase("G", self_weight_factor=1.0)
        s = B.loadcase("move")
        du = 0.01
        B.load("SupportDisplacementLoad", s, node=n2, values={"ux": du})
        B.task("linear_static", [B.case("move", {s: 1.0})])
        _nl(B, [B.case("G", {g: 1.0}), B.case("G+move", {g: 1.0, s: 1.0}), B.case("G-move", {g: 1.0, s: -1.0})])
        r = Run(B)
        n_lin = r.case(0).quantities["beam_force"]["values"][0][:, 0].mean()
        bf = [r.case(k).quantities["beam_force"]["values"][0][:, 0] for k in (1, 2, 3)]
        mean0 = 0.5 * (bf[0][0] + bf[0][-1])
        dn = 0.5 * ((bf[1][0] + bf[1][-1]) - (bf[2][0] + bf[2][-1])) / 2
        out.append(result(name, f"{label}: mean end tension of the reference state", mean0, T_, "N", "definition of the pretension [B29]", tol=1e-8))
        out.append(result(name, f"{label}: force by an end displacement, Ernst bar against catenary", n_lin, dn, "N",
                          "exact catenary (central difference)", "the Ernst modulus is an approximation", tol=0.01 if label == "taut" else 0.03))
    return out


BENCHMARKS = [catenary_level, cable_point_load, stay_pretension]
