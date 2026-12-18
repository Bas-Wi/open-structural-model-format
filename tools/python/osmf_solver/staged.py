"""Staged calculation (calculations.md §3.5): linear stages that add up, with creep and shrinkage of Beams.

Method
  - Every stage is a linear increment on the structure of its State. The results of a stage are the sum of the
    increments so far [R13]. An element that is added is free of stress in the deformed structure.
  - An element or a support that is removed gives its forces back to the structure: the nodal forces that it
    carried (for a support: its reaction, reversed) are applied to the structure of the new State.
  - With `time_dependent` the interval between the `time` of the previous stage and of this stage passes on the
    structure of the previous stage, before the changes and loads of this stage act (at its `time`). Concrete
    that is added in a stage starts its age at the time of the previous stage [R27].
  - Creep is linear (superposition): every change of the section forces N, My and Mz of a Beam element gives
    the strain (force / stiffness) (1 + phi(t, tau)) later on. Shrinkage is an axial strain. The time after a
    stage is divided in steps that grow geometrically; the step-by-step method with the trapezoidal rule is
    used (Bazant 1972), in which the force change of a step acts on the modulus E / (1 + phi / 2).
  - The model for phi and the shrinkage is EN 1992-1-1:2004 Annex B, with its parameters in the Material
    extension `osmf_solver.creep_shrinkage` = {f_cm (Pa), rh (%), h0 (m), cement (S, N or R), t_s (days)}.
    The elastic modulus stays that of the Material.

Limits: Beams only creep and shrink (Shells and Solids stay elastic, with a message); the forces of a Beam
element enter with their mean over the element, so the mesh has to follow the moment line; relaxation and the
long-term losses of Tendons are not included; a nonlinear stage is calculated as a linear one, with a message.
"""
from __future__ import annotations

import math

import numpy as np

from . import analysis, concrete
from .fem import System

CREEP_POS = np.linspace(0.0, 1.0, 9)
RELEASE = "__release__"
CREEP = "__creep__"


def _creep_params(b):
    ext = ((b.pkg_mat.get("extensions") or {}).get("osmf_solver") or {}).get("creep_shrinkage")
    if not ext:
        return None
    fcm = ext["f_cm"] / 1e6
    return dict(fcm=fcm, fck=fcm - 8, rh=ext.get("rh", 70.0), h0=ext["h0"] * 1e3, cement=ext.get("cement", "N"),
                ts=ext.get("t_s", 3.0), creep=ext.get("creep", True), shrinkage=ext.get("shrinkage", True))


def _phi(p, t, t0):
    """phi(t, t0) with t and t0 as ages in days."""
    if t <= t0 or not p["creep"]:
        return 0.0
    return concrete.creep_coefficient(t, max(t0, 1e-3), p["fcm"], p["rh"], p["h0"], p["cement"])


def _shrink(p, t):
    if not p["shrinkage"] or t <= 0:
        return 0.0
    return -concrete.shrinkage_strain(t, p["ts"], p["fck"], p["rh"], p["h0"], p["cement"])


class Staged:
    def __init__(self, pkg, am, task, cases, positions, warn, state_view, extract, CaseResult):
        self.pkg, self.am, self.task, self.cases = pkg, am, task, cases
        self.positions, self.warn = positions, warn
        self.state_view, self.extract, self.CaseResult = state_view, extract, CaseResult
        at = task["analysis_type"]
        self.at = at
        self.time_dependent = bool(at.get("time_dependent"))
        self.substeps = ((task.get("extensions") or {}).get("osmf_solver") or {}).get("creep_steps", 24)
        self.u = np.zeros(6 * am.n_nodes)
        self.total = {}          # quantity -> {row id: values}
        self.meta = {}           # quantity -> attributes of the block
        self.nodal = {}          # element id -> (dofs, nodal forces the element carries)
        self.react = np.zeros(6 * am.n_nodes)
        self.hist = {}           # element id -> list of (time, [N, My, Mz] increment)
        self.birth = {}          # element id -> time at which its age starts
        self.told = set()

    def once(self, msg):
        if msg not in self.told:
            self.told.add(msg)
            self.warn(msg)

    # ------------------------------------------------------------------ one linear increment
    def increment(self, sys, factors, time):
        sol = analysis.solve_static(sys, factors)
        du = sol.u
        self.u = self.u + du
        q = self.extract(sys, sol, self.positions)
        for name, block in q.items():
            tot = self.total.setdefault(name, {})
            self.meta[name] = {k: v for k, v in block.items() if k not in ("rows", "values")}
            for rid, v in zip(block["rows"], np.asarray(block["values"])):
                tot[rid] = tot.get(rid, 0.0) + v
        # nodal forces carried by the Beams (for a later removal) and the reactions
        means = {}
        for b in sys.beams:
            loads = b.local_loads(factors)
            f = b.Ke() @ du[b.dofs] - (b.feq(loads) if loads else 0.0)
            dofs, old = self.nodal.get(b.row["id"], (b.dofs, 0.0))
            self.nodal[b.row["id"]] = (b.dofs, old + f)
            sf = b.forces(du, loads, CREEP_POS)
            w = np.full(len(CREEP_POS), 1.0)
            w[0] = w[-1] = 0.5
            means[b.row["id"]] = (w[:, None] * sf[:, [0, 4, 5]]).sum(axis=0) / w.sum()
        K = sys.K_linear()
        r = K @ du - sys.load_vector(factors)
        self.react += np.where(sys.support_dofs, r, 0.0)
        if time is not None:
            for rid, s in means.items():
                if np.any(s):
                    self.hist.setdefault(rid, []).append((time, time, s))
        return means

    # ------------------------------------------------------------------ creep and shrinkage in (ta, tb)
    def creep_interval(self, sys, ta, tb):
        """Step-by-step method with the trapezoidal rule (Bazant 1972): in a time step (a, c) the known strain is
        the creep of the earlier force increments plus the shrinkage, and the force increment of the step itself
        acts on the effective modulus E / (1 + phi(c, a) / 2)."""
        beams = [(b, _creep_params(b)) for b in sys.beams]
        beams = [(b, p) for b, p in beams if p]
        if not beams or tb <= ta:
            return
        if sys.continua:
            self.once("creep and shrinkage act on Beams only; Shells and Solids stay elastic")
        d = tb - ta
        offs = np.concatenate([[0.0], np.geomspace(min(0.01, d / 1000), d, self.substeps)])
        T = sys.T
        w = np.full(len(CREEP_POS), 1.0)
        w[0] = w[-1] = 0.5
        K0 = sys.K_linear()
        for a, c in zip(ta + offs[:-1], ta + offs[1:]):
            P = np.zeros(sys.ndof)
            soft, gam = [], {}
            for b, p in beams:
                rid = b.row["id"]
                t0 = self.birth.get(rid, 0.0)
                ea, _, _, _, eiy, eiz = b.el.stiff(0.5 * b.L)
                ek = np.array([ea, eiy, eiz])
                e = np.zeros(3)
                for t1, t2, sj in self.hist.get(rid, []):
                    e += sj / ek * 0.5 * (_phi(p, c - t0, t2 - t0) + _phi(p, c - t0, t1 - t0)
                                          - _phi(p, a - t0, t2 - t0) - _phi(p, a - t0, t1 - t0))
                e[0] += _shrink(p, c - t0) - _shrink(p, a - t0)
                g = 1.0 / (1.0 + 0.5 * _phi(p, c - t0, a - t0))
                gam[rid] = g
                b.loads[CREEP] = [dict(kind="strain", a0=0.0, a1=b.L, e=np.array([e[0], 0, 0, 0, e[1], e[2]]))]
                np.add.at(P, b.dofs, g * b.feq(b.local_loads({CREEP: 1.0})))
                soft.append((b.dofs, (1.0 - g) * b.Ke()))
            K = K0 - sys.assemble(soft)
            du = T @ analysis._solve(analysis._reduce(sys, K), T.T @ P)
            self.u = self.u + du
            self.react += np.where(sys.support_dofs, K @ du - P, 0.0)
            sol = analysis.Solution(sys, du, {CREEP: 1.0})
            q = self.extract(sys, sol, self.positions)
            for name, block in q.items():
                if name == "node_reaction":
                    continue
                tot = self.total.setdefault(name, {})
                self.meta[name] = {k: v for k, v in block.items() if k not in ("rows", "values")}
                for rid, v in zip(block["rows"], np.asarray(block["values"])):
                    tot[rid] = tot.get(rid, 0.0) + (gam.get(rid, 1.0) * v if name == "beam_force" else v)
            for b in sys.beams:
                rid = b.row["id"]
                g = gam.get(rid, 1.0)
                loads = b.local_loads({CREEP: 1.0})
                f = g * (b.Ke() @ du[b.dofs] - (b.feq(loads) if loads else 0.0))
                dofs, old = self.nodal.get(rid, (b.dofs, 0.0))
                self.nodal[rid] = (b.dofs, old + f)
                sf = g * b.forces(du, loads, CREEP_POS)
                sm = (w[:, None] * sf[:, [0, 4, 5]]).sum(axis=0) / w.sum()
                if np.any(sm):
                    self.hist.setdefault(rid, []).append((a, c, sm))
            for b, _ in beams:
                b.loads.pop(CREEP, None)

    # ------------------------------------------------------------------ the stages
    def run(self):
        at = self.at
        out = []
        prev_sys, prev_time = None, 0.0
        if at.get("geometric") or at.get("material"):
            self.warn("geometric and material nonlinearity in a staged Task are not supported; the stages are linear")
        for k, st in enumerate(at["stages"]):
            if st.get("nonlinear"):
                self.once("a nonlinear stage is calculated as a linear stage")
            time = st.get("time", prev_time) if self.time_dependent else None
            if self.time_dependent and "time" not in st:
                self.once("a stage without time in a time_dependent Task: no time passes in it [R27]")
            pkg_k, am_k, msgs = self.state_view(self.pkg, self.am, st["state"])
            for m in msgs:
                self.once(m)
            sys = System(pkg_k, am_k, warn=self.once, warping=False)
            for b in sys.beams:
                b.pkg_mat = pkg_k.obj(b.prop["material"])
            if any(s.nonlinear for s in sys.springs) or any(b.one_way for b in sys.beams):
                self.once("nonlinear DOF behaviours, struts and ties are iterated on the increment of a stage, not on the total deformation [R32]")
            if any(b.cable for b in sys.beams):
                self.once("a cable is a bar with its Ernst modulus in every stage")
            if self.time_dependent and prev_sys is not None:
                self.creep_interval(prev_sys, prev_time, time)
            ids = {b.row["id"] for b in sys.beams} | {c.row["id"] for c in sys.continua} | {s.row["id"] for s in sys.springs if s.row is not None}
            for rid in ids:
                self.birth.setdefault(rid, prev_time)
            # forces of what was removed
            P = np.zeros(sys.ndof)
            if prev_sys is not None:
                for b in prev_sys.beams:
                    if b.row["id"] not in ids:
                        dofs, f = self.nodal.pop(b.row["id"], (b.dofs, 0.0))
                        np.add.at(P, dofs, f)
                        self.hist.pop(b.row["id"], None)
                gone = [e for e in list(prev_sys.continua) + list(prev_sys.springs) if e.row["id"] not in ids]
                if gone:
                    self.once("removing a Shell, Solid or Spring does not give its forces back to the structure; only Beams and supports do")
                freed = prev_sys.support_dofs & ~sys.support_dofs
                P[freed] -= self.react[freed]
                self.react[freed] = 0.0
                for name, tot in self.total.items():
                    if name not in ("node_displacement", "node_reaction"):
                        for rid in [r for r in tot if r not in ids and r not in self.am.node_index]:
                            del tot[rid]
            case = self.cases[st["case"]]
            factors = {l["loadcase"]: l["factor"] for l in case["loads"]}
            sys.P[RELEASE] = P
            factors[RELEASE] = 1.0
            self.increment(sys, factors, time)
            del sys.P[RELEASE]
            cr = self.CaseResult(st["case"], dict(label=case.get("name", ""), task=self.task["id"], analysis_model=self.am.id,
                                                  analysis_type="staged", completion="complete"))
            cr.u = self.u.copy()
            cr.quantities = self.snapshot(sys)
            out.append(cr)
            prev_sys = sys
            prev_time = time if time is not None else prev_time
        return out

    def snapshot(self, sys):
        q = {}
        am = self.am
        for name, tot in self.total.items():
            meta = self.meta[name]
            if name == "node_displacement":
                rows, vals = list(am.node_ids), self.u.reshape(-1, 6).copy()
            elif name == "node_reaction":
                r = self.react.reshape(-1, 6)
                idx = np.flatnonzero(sys.support_dofs.reshape(-1, 6).any(axis=1))
                extra = [am.node_index[u] for u in tot if u in am.node_index and am.node_index[u] not in set(idx)
                         and any(s.ground and s.nodes[0] == am.node_index[u] for s in sys.springs)]
                rows = [am.node_ids[i] for i in idx] + [am.node_ids[i] for i in extra]
                vals = np.array([r[i] for i in idx] + [tot[am.node_ids[i]] for i in extra]).reshape(-1, 6)
            else:
                rows = list(tot)
                if not rows:
                    continue
                vals = np.array([tot[r] for r in rows])
            q[name] = dict(meta, rows=rows, values=vals)
        return q


def solve_staged(pkg, am, task, cases, positions, warn, state_view, extract, CaseResult):
    return Staged(pkg, am, task, cases, positions, warn, state_view, extract, CaseResult).run()
