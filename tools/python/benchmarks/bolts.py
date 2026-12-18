"""A bolt M24 property class 10.9 in a tapped hole in a plate of S355, 40 mm thick, pulled until it fails.

The thread is the ISO metric thread M24 x 3 with the fits 6g (bolt) and 6H (hole) of ISO 965-2 at their limits
with the largest play: the bolt at its smallest major and pitch diameter, the hole at its largest pitch and minor
diameter. The helix is left out (axisymmetric grooves, the usual model of a threaded connection); the model is a
sector of 5 degrees of Solids, held in the plane y = 0 by supports and in the other cut by Ground Springs in the
circumferential direction (an angled support, as the format prescribes [N3]).

Failure is plastic collapse with the tensile strength as the flow stress (elastic, perfectly plastic at R_m): the
limit load of the bolt is compared with A_s R_m (ISO 898-1), and the thread of the plate must not strip first
(shear area of the thread of the plate at the bolt's major diameter, Alexander 1977 / VDI 2230).
"""
from __future__ import annotations

import math

import numpy as np

from osmf_solver.builder import Builder

from .common import Run, result

E, NU = 2.1e11, 0.3
P = 3.0e-3                                  # pitch of M24
TAN30 = math.tan(math.radians(30.0))
# ISO 965-2, M24 x 3: 6g bolt and 6H hole at the largest play (m)
BOLT = dict(d=23.577e-3, d2=21.803e-3)      # major and pitch diameter at their minimum
HOLE = dict(D1=21.252e-3, D2=22.316e-3, D=24.000e-3)   # minor and pitch diameter at their maximum; major at its minimum
RM_BOLT, RM_PLATE = 1040e6, 470e6           # ISO 898-1 class 10.9 (min R_m); EN 10025-2 S355, 3 < t <= 100 mm (min f_u)
ALPHA = math.radians(5.0)                    # sector
T_PLATE, FREE = 40e-3, 12e-3                 # engaged length, free thread above the plate
R_OUT, R_SUPPORT = 48e-3, 18e-3              # plate radius, inner radius of the support ring on top of the plate
SOURCE_ISO = "ISO 965-2 (6g/6H), ISO 898-1 (10.9: R_m = 1040 MPa), EN 10025-2 (S355: f_u = 470 MPa)"


def bolt_radius(z, shift):
    """Outer radius of the bolt (6g, smallest): teeth centred at z = shift + (k + 1/2) P."""
    d2, d = BOLT["d2"], BOLT["d"]
    zeta = np.abs(((z - shift) % P) - P / 2)                     # distance to the tooth centre
    r = d2 / 2 + (P / 4 - zeta) / TAN30
    return np.clip(r, root_radius(), d / 2)


def root_radius():
    """Root of the bolt: d3 = d2 - 0.57735 P (the basic difference of ISO 68-1), here as a flat without the root
    rounding."""
    return BOLT["d2"] / 2 - 0.288675 * P


def hole_radius(z):
    """Inner radius of the plate (6H, largest): grooves centred at z = (k + 1/2) P."""
    xi = np.abs((z % P) - P / 2)                                 # distance to the groove centre
    r = HOLE["D2"] / 2 + (P / 4 - xi) / TAN30
    return np.clip(r, HOLE["D1"] / 2, HOLE["D"] / 2)


def play():
    """Axial play per flank: the flanks of bolt and hole are (D2 - d2) / 2 tan 30 apart when centred."""
    return (HOLE["D2"] - BOLT["d2"]) / 2 * TAN30


def _corners(fn, z0, z1, n_flat=2, n_flank=5, probe=4000):
    """Grid lines z0..z1 with every kink of the profile fn(z) on a line, flats in n_flat and flanks in n_flank parts."""
    z = np.linspace(z0, z1, int((z1 - z0) / P * probe) + 1)
    r = fn(z)
    slope = np.diff(r) / np.diff(z)
    kinks = [z0] + [float(z[i + 1]) for i in range(len(slope) - 1) if abs(slope[i + 1] - slope[i]) > 1.0] + [z1]
    # merge kinks closer than a few probes (the kink falls between two probes)
    k2 = [kinks[0]]
    for v in kinks[1:]:
        if v - k2[-1] > 3 * (z[1] - z[0]):
            k2.append(v)
        else:
            k2[-1] = v if v == z1 else k2[-1]
    lines = [k2[0]]
    for a, b in zip(k2[:-1], k2[1:]):
        mid = fn(np.array([0.5 * (a + b)]))[0]
        flat = abs(fn(np.array([a + 0.25 * (b - a)]))[0] - fn(np.array([a + 0.75 * (b - a)]))[0]) < 1e-7
        n = n_flat if flat else n_flank
        n = max(1, int(round(n * (b - a) / (0.4 * P)))) if flat and b - a > 0.5 * P else n
        lines += list(np.linspace(a, b, n + 1)[1:])
    return np.array(lines)


def _graded(a, b, n, ratio):
    """n parts from a to b, each `ratio` times the one before."""
    w = ratio ** np.arange(n)
    return a + (b - a) * np.concatenate([[0.0], np.cumsum(w) / w.sum()])


class _Revolved:
    """A structured (r, z) grid revolved over the sector: nodes at theta = 0 and ALPHA, hex8 per cell, wedge6 at
    the axis."""

    def __init__(self, B, R, Z, prop):
        self.B, self.R, self.Z = B, R, Z
        nz, nr = R.shape
        self.N = {}
        for j in range(nz):
            for i in range(nr):
                r, z = R[j, i], Z[j, i]
                if r < 1e-12:
                    self.N[(j, i, 0)] = self.N[(j, i, 1)] = B.node(0.0, 0.0, z)
                else:
                    self.N[(j, i, 0)] = B.node(r, 0.0, z)
                    self.N[(j, i, 1)] = B.node(r * math.cos(ALPHA), r * math.sin(ALPHA), z)
        self.cells = {}
        pos = {n: np.array(p) for n, p in zip(B.nodes["id"], B.nodes["position"])}
        for j in range(nz - 1):
            for i in range(nr - 1):
                q = [(j, i), (j, i + 1), (j + 1, i + 1), (j + 1, i)]
                if R[j, i] < 1e-12:
                    lo = [self.N[(j, i, 0)], self.N[(j, i + 1, 0)], self.N[(j, i + 1, 1)]]
                    hi = [self.N[(j + 1, i, 0)], self.N[(j + 1, i + 1, 0)], self.N[(j + 1, i + 1, 1)]]
                    nodes = lo + hi
                    shape = "wedge6"
                else:
                    a = [self.N[c + (0,)] for c in q]
                    b = [self.N[c + (1,)] for c in q]
                    nodes = a + b
                    shape = "hex8"
                X = np.array([pos[n] for n in nodes])
                if _signed_volume(X, shape) < 0:
                    half = len(nodes) // 2
                    nodes = nodes[:half][::-1] + nodes[half:][::-1]
                self.cells[(j, i)] = B.element(shape, nodes, prop)


def _signed_volume(X, shape):
    if shape == "wedge6":
        a, b, c, d = X[0], X[1], X[2], X[3]
        return float(np.dot(np.cross(b - a, c - a), d - a))
    c = X.mean(axis=0)
    # hex8: bottom face 0-1-2-3 seen from the top (4-7) must turn counter-clockwise
    n = np.cross(X[2] - X[0], X[3] - X[1])
    return float(np.dot(n, X[4:].mean(axis=0) - X[:4].mean(axis=0)))


def tapped_hole(steps=None, mu=0.1, n_core=7, n_tooth=4, n_plate_in=4, n_plate_out=10, n_flank=3, reuse=False):
    """Builds and solves the model (reuse: reads the results of an earlier solve); returns (run, B, data)."""
    s = play()                                    # the bolt sits with its loaded flanks on those of the hole
    rc = root_radius() - 0.35e-3                  # the inner edge of the tooth layer of the bolt
    B = Builder("bolt-m24-tapped-hole", global_restraints={"xx": "fixed", "yy": "fixed", "zz": "fixed"})
    # a hardening of E / 1000 keeps a fully plastic hex8 (incompatible modes) regular; it adds about 1 % at collapse
    bolt_m = B.material(E, NU, name="bolt 10.9 (flow stress R_m)", category="steel", f_y=RM_BOLT, hardening=E / 1000)
    plate_m = B.material(E, NU, name="plate S355 (flow stress f_u)", category="steel", f_y=RM_PLATE, hardening=E / 1000)
    bp, pp = B.solid_property(bolt_m), B.solid_property(plate_m)
    fb = lambda z: bolt_radius(z, s)
    zb = _corners(fb, 0.0, T_PLATE + FREE, n_flat=1, n_flank=n_flank)
    zh = _corners(hole_radius, 0.0, T_PLATE, n_flat=1, n_flank=n_flank)
    core = _graded(0.0, rc, n_core, 0.85)
    t = np.linspace(0.0, 1.0, n_tooth + 1)
    Rb = np.array([np.concatenate([core, rc + (fb(np.array([z]))[0] - rc) * t[1:]]) for z in zb])
    Zb = np.repeat(zb[:, None], Rb.shape[1], axis=1)
    r_in = HOLE["D"] / 2 + 0.4e-3
    outer = _graded(r_in, R_OUT, n_plate_out, 1.22)
    inner = np.linspace(0.0, 1.0, n_plate_in + 1)[:-1]
    rn = hole_radius(zh)
    Rh = np.array([np.concatenate([r + (r_in - r) * inner, outer]) for r in rn])
    Zh = np.repeat(zh[:, None], Rh.shape[1], axis=1)
    bolt = _Revolved(B, Rb, Zb, bp)
    plate = _Revolved(B, Rh, Zh, pp)
    # supports: the cut at theta = 0, the axis, the plate on its support ring, the grip of the bolt
    for g in (bolt, plate):
        for (j, i, side), nd in g.N.items():
            if side == 0:
                B.support(nd, ["y"])
            if g.R[j, i] < 1e-12:
                B.support(nd, ["x", "y"])
    gs = B.ground_spring_property(x={"behaviour": "linear", "k": 1.0e13})
    tdir = [-math.sin(ALPHA), math.cos(ALPHA), 0.0]
    for g in (bolt, plate):
        for (j, i, side), nd in g.N.items():
            if side == 1 and g.R[j, i] > 1e-12:
                B.element("ground_spring1", [nd], gs, x_axis=tdir, y_axis=[math.cos(ALPHA), math.sin(ALPHA), 0.0])
    top = len(zh) - 1
    ring = [nd for (j, i, side), nd in plate.N.items() if j == top and plate.R[j, i] >= R_SUPPORT - 1e-9]
    for nd in ring:
        B.support(nd, ["z"])
    jt = len(zb) - 1
    grip = sorted({nd for (j, i, side), nd in bolt.N.items() if j == jt})
    for nd in grip:
        B.support(nd, ["z"])
    lu = B.loadcase("pull of 1 mm")
    for nd in grip:
        B.load("SupportDisplacementLoad", lu, node=nd, values={"uz": 1.0e-3})
    nb = Rb.shape[1] - 1
    slave = [e for (j, i), e in bolt.cells.items() if i == nb - 1]
    master = [e for (j, i), e in plate.cells.items() if i == 0]
    B.contact(slave, master, friction=mu, name="bolt thread on plate thread", tolerance=0.05e-3)
    levels = steps or [0.05, 0.1, 0.15, 0.2, 0.3, 0.45, 0.6]
    cases = [B.case(f"pull {u:.2f} mm", {lu: u}) for u in levels]
    B.task("nonlinear_static", cases, material=True, geometric=False, load_steps=2, solver={"sequence": True})
    run = Run.load(B) if reuse else Run(B)
    return run, B, dict(bolt=bolt, plate=plate, grip=grip, ring=ring, levels=levels, zb=zb, zh=zh, shift=s)


def stress_area():
    """A_s = pi/4 ((d2 + d3) / 2)^2 (ISO 898-1) with the pitch diameter of the bolt and d3 = d2 - 0.866 P (the
    basic difference between pitch and root diameter)."""
    d2 = BOLT["d2"]
    d3 = d2 - 0.57735 * P
    return math.pi / 4 * ((d2 + d3) / 2) ** 2, d3


def stripping_plate(m=T_PLATE):
    """Shear area of the thread of the plate at the major diameter of the bolt (Alexander 1977, VDI 2230):
    A = pi d m [P/2 + (d - D2) tan 30] / P, and its strength 0.6 R_m."""
    d, D2 = BOLT["d"], HOLE["D2"]
    A = math.pi * d * m * (P / 2 + (d - D2) * TAN30) / P
    return A, 0.6 * RM_PLATE * A


def stripping_bolt(m=T_PLATE):
    """The same for the thread of the bolt at the minor diameter of the hole."""
    D1, d2 = HOLE["D1"], BOLT["d2"]
    A = math.pi * D1 * m * (P / 2 + (d2 - D1) * TAN30) / P
    return A, 0.6 * RM_BOLT * A


def bolt_in_tapped_hole(reuse=False):
    """M24 10.9 in a tapped hole of 40 mm in S355, pulled until it fails."""
    run, B, d = tapped_hole(reuse=reuse)
    tapped_hole_force = []
    to_full = 2 * math.pi / ALPHA
    for n in range(len(d["levels"])):
        rc = run.case(n).quantities["node_reaction"]
        idx = {r: k for k, r in enumerate(rc["rows"])}
        tapped_hole_force.append(sum(rc["values"][idx[nd]][2] for nd in d["grip"] if nd in idx) * to_full)
    F = np.array(tapped_hole_force)
    As, d3 = stress_area()
    Fb = As * RM_BOLT
    Ap, Fp = stripping_plate()
    Ab, Fs = stripping_bolt()
    name = "Bolt M24 10.9 in a tapped hole, S355 plate 40 mm, thread 6g/6H at the largest play, pulled until it fails"
    rc = run.case(len(d["levels"]) - 1).quantities["node_reaction"]
    idx = {r: k for k, r in enumerate(rc["rows"])}
    Fring = sum(rc["values"][idx[nd]][2] for nd in d["ring"] if nd in idx) * to_full
    out = [result(name, "equilibrium: force on the support ring / force in the bolt", -Fring / F[-1], 1.0, "-", "equilibrium", tol=1e-3),
           result(name, "largest force: plastic collapse against A_s R_m", F.max(), Fb, "N",
                   "ISO 898-1: the tensile strength of a bolt is R_m on the stress area A_s; " + SOURCE_ISO,
                   note=f"A comparison: A_s = {As * 1e6:.0f} mm² with the smallest pitch diameter of 6g; the model is elastic and nearly perfectly plastic at R_m (hardening E / 1000) and has no necking or fracture.", tol=0.06),
           result(name, "all steps converged", 1.0 if all(c.attrs.get("completion") in (None, "complete") for c in run.cases) else 0.0, 1.0, "-",
                  "results.md §2 [P26]", tol=0)]
    bolt_in_tapped_hole.keep = dict(run=run, B=B, F=F, Fb=Fb, Fp=Fp, Fs=Fs, As=As, d3=d3, **d)
    return out


BENCHMARKS = [bolt_in_tapped_hole]
