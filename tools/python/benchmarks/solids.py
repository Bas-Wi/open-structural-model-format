"""Benchmarks for solid elements."""
from __future__ import annotations

import math

import numpy as np

from osmf_solver.builder import Builder

from .common import Grid, Run, result

SHAPES = ("tet4", "tet10", "hex8", "hex20", "wedge6", "wedge15", "pyramid5")
ALL = ("x", "y", "z")


def patch_test():
    """Uniaxial tension on a distorted block: every shape must give the exact uniform stress."""
    out = []
    E, nu, p = 2.0e11, 0.3, 1.0e8
    for label in SHAPES + ("hex20-reduced",):
        sh = label.split("-")[0]
        B = Builder(f"solid-patch-{label}")
        if label == "hex20-reduced":                 # 2 x 2 x 2 points (osmf_solver.solid_formulation)
            prop = B.solid_property(B.material(E, nu), extensions={"osmf_solver": {"solid_formulation": "reduced_integration"}})
            B.uses_extension = True
        else:
            prop = B.solid_property(B.material(E, nu))
        quad = sh in ("tet10", "hex20", "wedge15")

        def fmap(a, b, c):   # affine + trilinear distortion of the interior only
            d = 0.12 * math.sin(math.pi * a) * math.sin(math.pi * b) * math.sin(math.pi * c)
            return (2 * a + d, b + 0.7 * d, c - 0.5 * d)
        g = Grid(B, np.linspace(0, 1, 3), np.linspace(0, 1, 3), np.linspace(0, 1, 3), fmap, quad).fill(sh, prop)
        for (i, j, k), n in g.N.items():
            s = [d for d, v in zip(ALL, (i, j, k)) if v == 0]
            if s:
                B.support(n, s)
        lc = B.loadcase("tension")
        for (i, j, k), ids in g.cells.items():
            if i == 1:
                for eid in ids:
                    e = next(x for x in B.elements if x["id"] == eid)
                    _surface(B, lc, e, lambda X: abs(X[0] - 2.0) < 1e-9, {"fx": p})
        B.task("linear_static", [B.case("tension", {lc: 1.0})])
        r = Run(B)
        q = r.case().quantities["solid_stress"]["values"]
        sx = q[..., 0]
        sx = sx[np.isfinite(sx)]
        other = np.abs(q[..., 1:6][np.isfinite(q[..., 1:6])]).max()
        tip = g.node(g.ni, g.nj, g.nk)
        out.append(result(f"Patch test {label}", "sx (largest deviation)", sx[np.argmax(abs(sx - p))], p, "Pa", "exact: uniform stress", tol=1e-8))
        out.append(result(f"Patch test {label}", "other stresses / sx", other / p + 1.0, 1.0, "-", "exact: zero", tol=1e-8))
        out.append(result(f"Patch test {label}", "ux at the loaded face", r.u(tip)[0], p / E * 2.0, "m", "exact: p L / E", tol=1e-8))
    return out


def _surface(B, lc, e, on_face, values, **keys):
    """Adds a SolidSurfaceLoad on every face of element e whose corner nodes all satisfy on_face(position)."""
    from osmf_solver.shapes import shape
    sh = shape(e["shape"])
    pos = {nid: np.array(p) for nid, p in zip(B.nodes["id"], B.nodes["position"])} if not hasattr(B, "_pos") else B._pos
    B._pos = pos
    if len(pos) != len(B.nodes["id"]):
        pos = B._pos = {nid: np.array(p) for nid, p in zip(B.nodes["id"], B.nodes["position"])}
    n = 0
    for f, corners in enumerate(sh.faces, start=1):
        if all(on_face(pos[e["nodes"][c]]) for c in corners):
            B.load("SolidSurfaceLoad", lc, solid=e["id"], face=f, distribution="uniform", values=values, **keys)
            n += 1
    return n


def lame_cylinder():
    """Thick-walled cylinder under internal pressure, plane strain (Lame)."""
    out = []
    E, nu, p, ri, ro, t = 2.0e11, 0.3, 1.0e8, 0.1, 0.2, 0.02
    for sh, nr, nt in (("hex20", 8, 8), ("hex8", 24, 16), ("tet10", 8, 8), ("wedge15", 8, 8)):
        B = Builder(f"solid-lame-{sh}", global_restraints=None)
        prop = B.solid_property(B.material(E, nu))
        quad = sh in ("tet10", "hex20", "wedge15")
        fmap = lambda a, b, c: ((ri + (ro - ri) * a) * math.cos(b * math.pi / 2), (ri + (ro - ri) * a) * math.sin(b * math.pi / 2), c * t)
        g = Grid(B, np.linspace(0, 1, nr + 1) ** 1.3, np.linspace(0, 1, nt + 1), [0, 1], fmap, quad).fill(sh, prop)
        for (i, j, k), n in g.N.items():
            s = ["z"]
            if j == 0:
                s.append("y")
            if j == g.nj:
                s.append("x")
            B.support(n, s)
        lc = B.loadcase("pressure")
        npos = {nid: np.array(q) for nid, q in zip(B.nodes["id"], B.nodes["position"])}
        from osmf_solver.shapes import shape
        for (i, j, k), ids in g.cells.items():
            if i == 0:
                for eid in ids:
                    e = next(x for x in B.elements if x["id"] == eid)
                    shp = shape(e["shape"])
                    for f, corners in enumerate(shp.faces, start=1):
                        P = [npos[e["nodes"][c]] for c in corners]
                        if all(abs(math.hypot(q[0], q[1]) - ri) < 1e-9 for q in P):
                            # pressure acts along the radius; as a uniform global traction per face it would be
                            # only approximate, so it is given per corner
                            cv = [{"fx": p * q[0] / ri, "fy": p * q[1] / ri} for q in P]
                            B.load("SolidSurfaceLoad", lc, solid=eid, face=f, distribution="corners", corner_values=cv)
        B.task("linear_static", [B.case("pressure", {lc: 1.0})])
        r = Run(B)
        inner = g.node(0, 0, 0)
        outer = g.node(g.ni, 0, 0)
        k2 = ri ** 2 / (ro ** 2 - ri ** 2)
        s_t = p * (ri ** 2 + ro ** 2) / (ro ** 2 - ri ** 2)
        s_z = 2 * nu * p * k2
        ur = lambda rr: (1 + nu) / E * p * k2 * ((1 - 2 * nu) * rr + ro ** 2 / rr)
        src = "Lame solution, plane strain"
        out.append(result(f"Thick cylinder {sh}", "u_r at the inner radius", r.u(inner)[0], ur(ri), "m", src, tol=0.005))
        out.append(result(f"Thick cylinder {sh}", "u_r at the outer radius", r.u(outer)[0], ur(ro), "m", src, tol=0.005))
        out.append(result(f"Thick cylinder {sh}", "hoop stress at the inner radius", r.node_average("solid_stress", inner, "sy"), s_t, "Pa", src, tol=0.03))
        out.append(result(f"Thick cylinder {sh}", "radial stress at the inner radius", r.node_average("solid_stress", inner, "sx"), -p, "Pa", src, tol=0.06))
        out.append(result(f"Thick cylinder {sh}", "axial stress", r.node_average("solid_stress", outer, "sz"), s_z, "Pa", src, tol=0.03))
    return out


def thermal_block():
    """Uniform temperature rise: free block (no stress) and fully restrained block."""
    out = []
    E, nu, al, dT = 2.0e11, 0.3, 1.2e-5, 50.0
    for sh in ("hex8", "hex20", "tet10"):
        for restrained in (False, True):
            B = Builder(f"solid-thermal-{sh}-{'restrained' if restrained else 'free'}")
            prop = B.solid_property(B.material(E, nu, alpha=al))
            g = Grid(B, np.linspace(0, 2, 3), np.linspace(0, 1, 3), np.linspace(0, 1, 3), None, sh != "hex8").fill(sh, prop)
            for (i, j, k), n in g.N.items():
                s = [d for d, v, m in zip(ALL, (i, j, k), (g.ni, g.nj, g.nk)) if v == 0 or (restrained and v == m)]
                if s:
                    B.support(n, s)
            lc = B.loadcase("temperature")
            for e in B.elements:
                B.load("SolidThermalLoad", lc, solid=e["id"], values={"dt": dT})
            B.task("linear_static", [B.case("temperature", {lc: 1.0})])
            r = Run(B)
            q = r.case().quantities["solid_stress"]["values"]
            if restrained:
                tgt = -E * al * dT / (1 - 2 * nu)
                out.append(result(f"Thermal block {sh}, restrained", "sx", q[..., 0].mean(), tgt, "Pa", "exact: -E a dT / (1 - 2 nu)", tol=1e-8))
            else:
                out.append(result(f"Thermal block {sh}, free", "ux at x = 2 m", r.u(g.node(g.ni, 0, 0))[0], al * dT * 2, "m", "exact: a dT L", tol=1e-8))
                out.append(result(f"Thermal block {sh}, free", "largest stress / (E a dT)", np.abs(q[..., :6]).max() / (E * al * dT) + 1, 1.0, "-", "exact: zero", tol=1e-8))
    return out


def hanging_bar():
    """Bar hanging under its own weight (nu = 0): tip displacement rho g L^2 / (2 E), reaction = weight."""
    out = []
    E, rho, L, a = 2.0e11, 7850.0, 10.0, 0.5
    for sh in ("hex8", "hex20", "tet10", "wedge15"):
        B = Builder(f"solid-selfweight-{sh}")
        prop = B.solid_property(B.material(E, 0.0, rho))
        g = Grid(B, np.linspace(0, a, 2), np.linspace(0, a, 2), np.linspace(0, L, 9), None, sh in ("hex20", "tet10", "wedge15")).fill(sh, prop)
        for (i, j, k), n in g.N.items():
            if k == g.nk:
                B.support(n, ALL)
        lc = B.loadcase("self-weight", category="permanent", self_weight_factor=1.0)
        B.task("linear_static", [B.case("self-weight", {lc: 1.0})])
        r = Run(B)
        out.append(result(f"Hanging bar {sh}", "uz at the free end", r.u(g.node(0, 0, 0))[2], -rho * 9.81 * L ** 2 / (2 * E), "m", "exact: rho g L^2 / (2 E)", tol=2e-3 if sh == "hex8" else 1e-6))
        out.append(result(f"Hanging bar {sh}", "sum of reactions fz", r.reaction_sum()[2], rho * 9.81 * L * a * a, "N", "exact: weight", tol=1e-9))
    return out


def nafems_le10():
    """NAFEMS LE10: thick elliptic plate under pressure, sigma_yy at D = -5.38 MPa."""
    out = []
    E, nu, p, h = 210e9, 0.3, 1.0e6, 0.6
    src = "NAFEMS LE10 (The Standard NAFEMS Benchmarks, 1990): -5.38 MPa"
    for sh, nt, nr, nz in (("hex20", 6, 4, 2), ("hex20", 12, 8, 4), ("tet10", 12, 8, 4), ("hex8", 24, 16, 8)):
        B = Builder(f"solid-le10-{sh}-{nt}x{nr}x{nz}")
        prop = B.solid_property(B.material(E, nu))

        def fmap(a, b, c):
            # a: 0 at the inner ellipse (2 x 1), 1 at the outer ellipse (3.25 x 2.75); b: angle from the x axis
            th = b * math.pi / 2
            x = (2.0 + 1.25 * a) * math.cos(th)
            y = (1.0 + 1.75 * a) * math.sin(th)
            return (x, y, c * h)
        ga = np.linspace(0, 1, nr + 1) ** 1.6
        gb = np.linspace(0, 1, nt + 1) ** 1.4
        g = Grid(B, ga, gb, np.linspace(0, 1, nz + 1), fmap, sh != "hex8").fill(sh, prop)
        for (i, j, k), n in g.N.items():
            s = set()
            if j == 0:
                s.add("y")           # face DCD'C' on y = 0
            if j == g.nj:
                s.add("x")           # face ABA'B' on x = 0
            if i == g.ni:
                s.update("xy")       # outer face BCB'C'
                if k == g.nk // 2:
                    s.add("z")       # mid-plane line of the outer face
            if s:
                B.support(n, sorted(s))
        lc = B.loadcase("pressure")
        for (i, j, k), ids in g.cells.items():
            if k == nz - 1:
                for eid in ids:
                    e = next(x for x in B.elements if x["id"] == eid)
                    _surface(B, lc, e, lambda X: abs(X[2] - h) < 1e-9, {"fz": -p})
        B.task("linear_static", [B.case("pressure", {lc: 1.0})])
        r = Run(B)
        D = g.node(0, 0, g.nk)
        out.append(result(f"NAFEMS LE10 {sh} {nt}x{nr}x{nz}", "sigma_yy at D", r.node_average("solid_stress", D, "sy"), -5.38e6, "Pa", src,
                          tol=0.02 if (sh != "hex8" and nt > 6) else 0.08))
    return out


BENCHMARKS = [patch_test, thermal_block, hanging_bar, lame_cylinder, nafems_le10]
