"""Run the Analysis Tasks of a package and collect results per Case."""
from __future__ import annotations

import math

import numpy as np

from . import analysis
from .fem import System
from .package import Package

DEFAULT_POSITIONS = (0.0, 0.25, 0.5, 0.75, 1.0)


class CaseResult:
    def __init__(self, case_id, attrs):
        self.case_id = case_id
        self.attrs = attrs
        self.quantities = {}     # name -> dict(rows=entity ids, values=array, positions=None, coordinate_system, location_type)
        self.subs = []           # list of (attrs, quantities)
        self.u = None


def imperfection_offsets(pkg: Package, am, imp_ids, done, warn):
    off = np.zeros_like(am.xyz)
    g = pkg.gravity
    up = -g / np.linalg.norm(g)
    for iid in imp_ids or []:
        imp = pkg.obj(iid)
        k = imp["kind"]
        if k == "sway":
            h = am.xyz @ up
            base = imp.get("base_level", h.min())
            off += imp["inclination"] * (h - base)[:, None] * np.array(imp["direction"], float)[None, :]
        elif k == "offsets":
            for u, o in zip(imp["nodes"], imp["offsets"]):
                off[am.node_index[u]] += o
        elif k == "bow":
            if "elements" not in imp:
                warn("Imperfection bow with a List needs a Structural Model; skipped")
                continue
            from .fem import axes_from, default_axes
            rows = [am.elements[am.element_index[e]] for e in imp["elements"]]
            chain = []
            for r in rows:
                a, b = (am.node_index[u] for u in r["nodes"])
                if chain and chain[-1][1] != a:
                    a, b = b, a
                chain.append((a, b, r))
            if len(chain) > 1 and chain[0][1] != chain[1][0]:
                a, b, r = chain[0]
                chain[0] = (b, a, r)
            lens = [np.linalg.norm(am.xyz[b] - am.xyz[a]) for a, b, _ in chain]
            Ltot = sum(lens)
            e0 = imp["amplitude"] if "amplitude" in imp else imp["ratio"] * Ltot
            ai = {"y": 1, "z": 2}[imp["axis"]]
            s = 0.0
            for (a, b, r), ln in zip(chain, lens):
                s += ln
                if s >= Ltot - 1e-12:
                    break
                ax = axes_from(r, default_axes(am.xyz[am.node_index[r["nodes"][1]]] - am.xyz[am.node_index[r["nodes"][0]]]))
                t = s / Ltot
                val = e0 * math.sin(math.pi * t) if imp.get("curve", "sine") == "sine" else 4 * e0 * t * (1 - t)
                off[b] += val * ax[ai]
        elif k == "shape":
            res = done.get(imp["case"])
            if res is None:
                raise KeyError(imp["case"])
            u = res.subs[imp["sub_index"] - 1][2] if "sub_index" in imp else res.u
            t = u.reshape(-1, 6)[:, :3]
            off += imp.get("sign", 1) * imp["amplitude"] * t / np.linalg.norm(t, axis=1).max()
        else:
            warn(f"Imperfection kind {k!r} is not supported")
    return off if np.any(off) else None


def extract(sys: System, sol, positions=DEFAULT_POSITIONS, u=None, static=True):
    """Result quantities of one solution, as {name: dict}."""
    am = sys.am
    u = sol.u if u is None else u
    q = {}
    q["node_displacement"] = dict(rows=list(am.node_ids), values=u.reshape(-1, 6), coordinate_system="global",
                                  location_type="node", components="ux uy uz rx ry rz", units="m m m rad rad rad")
    factors = sol.factors if static else {}
    if static:
        K = sys.K_linear()
        fs, _, _ = analysis.spring_state(sys, u, factors)
        r = K @ u + fs - sys.load_vector(factors)
        if sol.Kg is not None:
            r = r + sol.Kg @ u
        r = np.where(sys.support_dofs, r, 0.0).reshape(-1, 6)
        has = np.array([bool(s) for s in am.supports])
        for s in sys.springs:
            if s.ground:
                shift = sum((fac * s.ground_shift[lc] for lc, fac in factors.items() if lc in s.ground_shift), np.zeros(6)) if s.ground_shift else None
                fl, _ = s.state(s.deformation(u, shift), sys.k_fixed)
                r[s.nodes[0]] -= s.Bm.T @ fl
                has[s.nodes[0]] = True
        idx = np.flatnonzero(has)
        q["node_reaction"] = dict(rows=[am.node_ids[i] for i in idx], values=r[idx], coordinate_system="global",
                                  location_type="node", components="fx fy fz mx my mz", units="N N N N.m N.m N.m")
    if sys.beams:
        vals = np.zeros((len(sys.beams), len(positions), 6))
        for k, b in enumerate(sys.beams):
            if b.active:
                vals[k] = b.forces(u, b.local_loads(factors), positions)
        q["beam_force"] = dict(rows=[b.row["id"] for b in sys.beams], values=vals, positions=np.array(positions),
                               coordinate_system="element_deformed" if sol.geometric else "element_local",
                               location_type="beam_position", components="n vy vz mt my mz", units="N N N N.m N.m N.m")
    if sys.springs:
        f = np.zeros((len(sys.springs), 6))
        d = np.zeros((len(sys.springs), 6))
        for k, s in enumerate(sys.springs):
            shift = sum((fac * s.ground_shift[lc] for lc, fac in factors.items() if lc in s.ground_shift), np.zeros(6)) if s.ground_shift else None
            d[k] = s.deformation(u, shift)
            f[k], _ = s.state(d[k], sys.k_fixed)
        rows = [s.row["id"] for s in sys.springs]
        q["spring_force"] = dict(rows=rows, values=f, coordinate_system="element_local", location_type="element_centroid",
                                 components="fx fy fz mx my mz", units="N N N N.m N.m N.m")
        q["spring_deformation"] = dict(rows=rows, values=d, coordinate_system="element_local", location_type="element_centroid",
                                       components="dx dy dz rx ry rz", units="m m m rad rad rad")
    from . import continuum
    for name, block in continuum_results(sys, u, factors).items():
        q[name] = block
    return q


def continuum_results(sys, u, factors):
    groups = {}
    for c in sys.continua:
        for name, (vals, meta) in c.results(u, factors).items():
            g = groups.setdefault((name, vals.shape[1:]), dict(rows=[], values=[], **meta))
            g["rows"].append(c.row["id"])
            g["values"].append(vals)
    out = {}
    for (name, shape), g in groups.items():
        g["values"] = np.stack(g["values"])
        if name in out:      # mixed node counts: pad with NaN
            a, b = out[name]["values"], g["values"]
            n = max(a.shape[1], b.shape[1])
            pad = lambda x: np.concatenate([x, np.full((x.shape[0], n - x.shape[1]) + x.shape[2:], np.nan)], axis=1)
            out[name]["values"] = np.concatenate([pad(a), pad(b)])
            out[name]["rows"] += g["rows"]
        else:
            out[name] = g
    return out


def run_package(pkg: Package, positions=DEFAULT_POSITIONS, warn=print, only_tasks=None):
    """Runs every supported Task. Returns {task id: [CaseResult]} and a list of messages."""
    calc = pkg.calculations
    tasks = sorted(calc.get("analysis_tasks", []), key=lambda t: t.get("number", 0))
    cases = {c["id"]: c for c in calc.get("analysis_cases", [])}
    done, out, log = {}, {}, []
    pos_of = (lambda cid: positions.get(cid, DEFAULT_POSITIONS)) if isinstance(positions, dict) else (lambda cid: positions)
    pending = [t for t in tasks if only_tasks is None or t["id"] in only_tasks or t.get("number") in only_tasks]
    for _round in range(3):
        again = []
        for t in pending:
            at = t["analysis_type"]
            kind = at["kind"]
            am = pkg.analysis_models[t["analysis_model"]]
            msgs = []
            w = lambda m, msgs=msgs: msgs.append(m)
            try:
                off = imperfection_offsets(pkg, am, t.get("imperfections"), done, w)
            except KeyError:
                again.append(t)
                continue
            if t.get("structural_state") or t.get("initial_case"):
                w("structural_state and initial_case are not supported; the Task is calculated on State 0 from rest")
            if kind not in ("linear_static", "nonlinear_static", "linear_buckling", "modal"):
                log.append((t, [f"Analysis Type {kind!r} is not supported; Task skipped"]))
                continue
            sys = System(pkg, am, offsets=off, warn=w)
            res = []
            for cid in t.get("cases", []):
                case = cases[cid]
                factors = {l["loadcase"]: l["factor"] for l in case["loads"]}
                cr = CaseResult(cid, dict(label=case.get("name", ""), task=t["id"], analysis_model=am.id, analysis_type=kind))
                if kind in ("linear_static", "nonlinear_static"):
                    geo = kind == "nonlinear_static" and at.get("geometric", False)
                    if kind == "nonlinear_static" and at.get("material"):
                        w("material nonlinearity is not supported; calculated with linear Materials")
                    if at.get("path_following", {}).get("method", "load") != "load":
                        w("path following other than load control is not supported; load control is used")
                    for b in sys.beams:
                        b.active = True
                    sys.invalidate()
                    sol = analysis.solve_static(sys, factors, geometric=geo)
                    cr.u = sol.u
                    cr.quantities = extract(sys, sol, pos_of(cid))
                    if kind == "nonlinear_static":
                        cr.attrs.update(completion=sol.completion, load_factor=1.0)
                    elif any(s.nonlinear for s in sys.springs) or any(b.one_way for b in sys.beams):
                        cr.attrs.update(completion=sol.completion)
                    cr.attrs["springs_nonlinear"] = int(sol.springs_nonlinear)
                elif kind == "linear_buckling":
                    base, modes = analysis.solve_buckling(sys, factors, at["modes"])
                    for lam, phi in modes:
                        sol = analysis.Solution(sys, phi, {})
                        cr.subs.append((dict(load_factor=float(lam)), extract(sys, sol, pos_of(cid), static=False), phi))
                else:
                    for f, phi in analysis.solve_modal(sys, at["modes"]):
                        sol = analysis.Solution(sys, phi, {})
                        cr.subs.append((dict(frequency=float(f)), extract(sys, sol, pos_of(cid), static=False), phi))
                done[cid] = cr
                res.append(cr)
            out[t["id"]] = res
            log.append((t, msgs + [m for m in sys.warnings if m not in msgs]))
        pending = again
        if not pending:
            break
    for t in pending:
        log.append((t, ["an Imperfection of kind shape refers to a Case without results; Task skipped"]))
    return out, log
