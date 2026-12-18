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
        self.path = None


def _limit_dofs(limit, am):
    """The CBFEM limit with its deformation limit given by node ids turned into DOF indices."""
    if not limit or "deformation" not in limit:
        return limit
    d = dict(limit["deformation"])
    k = ["ux", "uy", "uz", "rx", "ry", "rz"].index(d.get("dof", "uz"))
    nodes = d["nodes"]
    out = dict(limit)
    out["deformation"] = dict(value=float(d["value"]), dofs=[6 * am.node_index[nodes[0]] + k] + ([6 * am.node_index[nodes[1]] + k] if len(nodes) > 1 else []))
    return out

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


def state_view(pkg: Package, am, state_id):
    """The package and Analysis Model as they are in a Structural State (deltas on analysis objects [T11]).
    Returns (pkg, am, messages)."""
    import copy
    states = {s["id"]: s for s in pkg.structural.get("structural_states", [])}
    added_anywhere = {d["object"] for s in states.values() for d in s.get("deltas", []) if d["kind"] == "add"}
    chain, sid = [], state_id
    while sid:
        st = states[sid]
        chain.append(st)
        sid = st.get("parent")
    chain.reverse()
    msgs = []
    exists = {e["id"]: e["id"] not in added_anywhere and e.get("source") not in added_anywhere for e in am.elements}
    cexists = {c["id"]: c["id"] not in added_anywhere and c.get("source") not in added_anywhere for c in am.couplings}
    from_source = {}
    for e in am.elements:
        if e.get("source"):
            from_source.setdefault(e["source"], []).append(e["id"])
    node_source = {u: am.node_ids[i] for i, u in enumerate(am.raw["analysis_nodes"].get("source") or []) if u}
    prop_of, by_id, supports = {}, dict(pkg.by_id), list(am.supports)
    for st in chain:
        for d in st.get("deltas", []):
            k, o = d["kind"], d["object"]
            if k in ("add", "remove"):
                tgt = exists if o in exists else cexists if o in cexists else None
                if tgt is not None:
                    tgt[o] = k == "add"
                elif o in from_source:
                    for eid in from_source[o]:
                        exists[eid] = k == "add"
                else:
                    msgs.append("a delta on an object without analysis elements is skipped")
            elif k == "replace":
                if o in exists and d["field"] == "property":
                    prop_of[o] = d["value"]
                elif o in by_id and d["field"] in ("material", "section_i", "section_j"):
                    by_id[o] = dict(by_id[o], **{d["field"]: d["value"]})
                else:
                    msgs.append("a replace delta on a Structural Model element is not supported without generation; skipped")
            elif k == "change_support":
                o = node_source.get(o, o)
                if o in am.node_index:
                    supports[am.node_index[o]] = d["support"]
            else:
                msgs.append(f"delta kind {k!r} is not supported; skipped")
    active_states = {st["id"] for st in chain}       # for the parts of Sections with `active_from` [M15]
    if not (added_anywhere or prop_of or chain and any(st.get("deltas") for st in chain)):
        if chain:
            pkg = copy.copy(pkg)
            pkg.active_states = active_states
        return pkg, am, msgs
    am2 = copy.copy(am)
    am2.elements = [dict(e, property=prop_of[e["id"]]) if e["id"] in prop_of else e for e in am.elements if exists[e["id"]]]
    am2.element_index = {e["id"]: i for i, e in enumerate(am2.elements)}
    am2.couplings = [c for c in am.couplings if cexists[c["id"]]]
    am2.supports = supports
    used = set()
    for e in am2.elements:
        used.update(e["nodes"])
    for c in am2.couplings:
        used.add(c["target_node"])
        used.update(sn["node"] for sn in c["source_nodes"])
    if len(used) < am.n_nodes:      # inactive nodes: ignore their supports and loads [T8]
        am2.supports = [sp if u in used else {} for u, sp in zip(am.node_ids, supports)]
        am2.loads = [ld for ld in am.loads if ld.get("node", next(iter(used))) in used]
    pkg2 = copy.copy(pkg)
    pkg2.by_id = by_id
    pkg2.active_states = active_states
    return pkg2, am2, msgs


def extract(sys: System, sol, positions=DEFAULT_POSITIONS, u=None, static=True):
    """Result quantities of one solution, as {name: dict}."""
    am = sys.am
    u = sol.u if u is None else u
    q = {}
    q["node_displacement"] = dict(rows=list(am.node_ids), values=u.reshape(-1, 6), coordinate_system="global",
                                  location_type="node", components="ux uy uz rx ry rz", units="m m m rad rad rad")
    factors = sol.factors if static else {}
    nl = getattr(sol, "model", None) is not None
    if static:
        if getattr(sol, "residual", None) is not None:
            r = sol.residual
        else:
            K = sys.K_linear()
            fs, _, _ = analysis.spring_state(sys, u, factors)
            r = K @ u + fs - sys.load_vector(factors)
            if sol.Kg is not None:
                r = r + sol.Kg @ u
        r_el = r
        r = np.where(sys.support_dofs, sys.T_all.T @ r, 0.0).reshape(-1, 6)
        has = np.array([bool(s) for s in am.supports])
        for s in sys.springs:
            if s.ground:
                shift = sum((fac * s.ground_shift[lc] for lc, fac in factors.items() if lc in s.ground_shift), np.zeros(6)) if s.ground_shift else None
                fl = s.force(s.deformation(u, shift), sys.k_fixed)
                r[s.nodes[0]] -= s.Bm.T @ fl
                has[s.nodes[0]] = True
        idx = np.flatnonzero(has)
        q["node_reaction"] = dict(rows=[am.node_ids[i] for i in idx], values=r[idx], coordinate_system="global",
                                  location_type="node", components="fx fy fz mx my mz", units="N N N N.m N.m N.m")
    if static and am.couplings and sys.slaves:
        # force of each coupling on its target node: the unbalanced element forces there [P25]
        cf, rows = [], []
        rr = r_el.reshape(-1, 6)
        seen = set()
        for c in am.couplings:
            t = am.node_index[c["target_node"]]
            if t in seen:
                continue
            seen.add(t)
            f = np.zeros(6)
            for d in range(6):
                if (6 * t + d) in sys.slaves:
                    f[d] = rr[t, d]
            cf.append(f)
            rows.append(c["id"])
        q["coupling_force"] = dict(rows=rows, values=np.array(cf), coordinate_system="global", location_type="node",
                                   components="fx fy fz mx my mz", units="N N N N.m N.m N.m")
    if sys.beams:
        vals = np.zeros((len(sys.beams), len(positions), 6))
        cab = []
        for k, b in enumerate(sys.beams):
            if nl and b.cable:
                from . import cable as cb
                t0, qc, L0 = sol.cables[id(b)]
                vals[k, :, 0] = cb.tension(t0, qc, L0, positions)
                cab.append((b.row["id"],) + cb.shape(t0, qc, L0, b.cable["EA"])[1:])
            elif nl:
                loads = b.local_loads(factors)
                vals[k] = b.el.section_forces(sol.beam_ends[id(b)] + b.fixed_end(loads)[0], loads, positions)
            elif b.active:
                vals[k] = b.forces(u, b.local_loads(factors), positions)
        q["beam_force"] = dict(rows=[b.row["id"] for b in sys.beams], values=vals, positions=np.array(positions),
                               coordinate_system="element_deformed" if sol.geometric else "element_local",
                               location_type="beam_position", components="n vy vz mt my mz", units="N N N N.m N.m N.m")
        fib = [b for b in sys.beams if nl and id(b) in getattr(sol, "fibres", {})]
        if fib:
            # extreme strains over the fibres and sections of each Beam, and the largest plastic strain of its steel
            fs = np.array([[h["eps"].min(), h["eps"].max(), h["peeq"].max()] for h in (sol.fibres[id(b)] for b in fib)])
            q["beam_fibre_strain"] = dict(rows=[b.row["id"] for b in fib], values=fs, location_type="element_centroid", coordinate_system="element_local",
                                          components="strain_min strain_max plastic_strain", units="- - -")
        if cab:
            q["cable_geometry"] = dict(rows=[c[0] for c in cab], values=np.array([c[1:] for c in cab]), location_type="element_centroid", coordinate_system="element_deformed",
                                       components="sag length", units="m m")
    cont = [s for s in getattr(sys, "contacts", []) if s.paired]
    if cont:
        # per slave node of a surface contact: normal force (compression positive), friction, pressure and opening
        v = np.zeros((len(cont), 5))
        for k, s in enumerate(cont):
            dd = s.deformation(u)
            ff, _ = (s.friction_state if s.mu is not None else s.state)(dd, sys.k_fixed)
            v[k] = [-ff[0], ff[1], ff[2], -ff[0] / s.area, max(dd[0] + s.beh[0]["gap_neg"], 0.0)]
        q["contact_force"] = dict(rows=[sys.am.node_ids[s.node] for s in cont], values=v, coordinate_system="element_local", location_type="node",
                                  components="fn ft1 ft2 pressure opening", units="N N N Pa m")
    own = [s for s in sys.springs if s.row is not None]
    if own:
        f = np.zeros((len(own), 6))
        d = np.zeros((len(own), 6))
        for k, s in enumerate(own):
            shift = sum((fac * s.ground_shift[lc] for lc, fac in factors.items() if lc in s.ground_shift), np.zeros(6)) if s.ground_shift else None
            d[k] = s.deformation(u, shift)
            if s.conn is not None:
                f[k], _ = s.connector_state(d[k], sys.k_fixed, tangent=False)
            else:
                f[k], _ = (s.friction_state if s.mu is not None else s.state)(d[k], sys.k_fixed)
        rows = [s.row["id"] for s in own]
        con = [k for k, s in enumerate(own) if s.conn is not None]
        if con:
            # CBFEM welds and bolts: utilisation (1 = resistance or strain limit), plastic strain, axial and shear force
            v = np.zeros((len(con), 4))
            for r, k in enumerate(con):
                c = own[k].conn
                fc = f[k, :3]
                v[r, :2] = c.check(fc)
                v[r, 2], v[r, 3] = fc[0], float(np.hypot(fc[1], fc[2]))
            q["connector_check"] = dict(rows=[rows[k] for k in con], values=v, coordinate_system="element_local", location_type="element_centroid",
                                        components="utilisation plastic_strain fx fv", units="- - N N")
        q["spring_force"] = dict(rows=rows, values=f, coordinate_system="element_local", location_type="element_centroid",
                                 components="fx fy fz mx my mz", units="N N N N.m N.m N.m")
        q["spring_deformation"] = dict(rows=rows, values=d, coordinate_system="element_local", location_type="element_centroid",
                                       components="dx dy dz rx ry rz", units="m m m rad rad rad")
    from . import continuum
    for name, block in continuum_results(sys, u, factors, sol if nl else None).items():
        q[name] = block
    return q


def continuum_results(sys, u, factors, nl=None):
    groups = {}
    for c in sys.continua:
        if nl is None:
            res = c.results(u, factors)
        elif c.kind == "solid":
            res = c.nl_results(nl.model.trial[id(c)])
        elif id(c) in getattr(nl, "shell_nl", {}):
            res = c.nl_results(nl.shell_nl[id(c)], nl.cont[id(c)])
        elif id(c) in nl.cont:
            res = c.results(u, factors, ul=nl.cont[id(c)])
        else:
            res = c.results(u, factors)
        for name, (vals, meta) in res.items():
            g = groups.setdefault((name, vals.shape), dict(rows=[], values=[], **meta))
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


def response_spectrum(sys, at, modal, positions, consistent=True):
    """Peak values of a response spectrum Case [R26]: the modes of the modal Case, combined per direction
    (CQC, SRSS or absolute sum) and over the directions (SRSS or 100-30 rule)."""
    M = sys.mass_matrix(consistent)
    modes = [(a["frequency"], phi) for (a, _q, phi) in modal.subs if a["frequency"] > 0]
    w = np.array([2 * np.pi * f for f, _ in modes])
    per_dir = []
    for d in at["directions"]:
        r = np.zeros(sys.ndof)
        r["xyz".index(d["direction"])::6] = 1.0
        resp = []
        for (f, phi), wi in zip(modes, w):
            gam = (phi @ (M @ r)) / (phi @ (M @ phi))
            sa = analysis.spectrum_value(d["spectrum"], 1.0 / f) * d.get("factor", 1.0)
            resp.append(extract(sys, analysis.Solution(sys, gam * sa / wi ** 2 * phi, {}), positions))
        comb = {}
        mc = at["modal_combination"]
        rho = analysis.cqc_rho(w, at.get("damping", 0.05)) if mc == "cqc" else None
        for name in resp[0]:
            vals = np.array([np.nan_to_num(np.asarray(q[name]["values"], float)) for q in resp])
            if mc == "abs":
                v = np.abs(vals).sum(axis=0)
            elif mc == "srss":
                v = np.sqrt((vals ** 2).sum(axis=0))
            else:
                v = np.sqrt(np.maximum(np.einsum("i...,ij,j...->...", vals, rho, vals), 0.0))
            comb[name] = dict(resp[0][name], values=v)
        per_dir.append(comb)
    out = {}
    for name in per_dir[0]:
        vals = np.array([c[name]["values"] for c in per_dir])
        if at.get("directional_combination", "srss") == "srss" or len(vals) == 1:
            v = np.sqrt((vals ** 2).sum(axis=0))
        else:
            v = np.max([vals[i] + 0.3 * (vals.sum(axis=0) - vals[i]) for i in range(len(vals))], axis=0)
        out[name] = dict(per_dir[0][name], values=v)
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
            tpkg = pkg
            if t.get("structural_state"):
                tpkg, am, m2 = state_view(pkg, am, t["structural_state"])
                msgs.extend(m2)
            if t.get("initial_case"):
                w("initial_case is not supported; the Task is calculated from rest")
            if kind == "response_spectrum" and at["modal_case"] not in done:
                again.append(t)
                continue
            if kind == "staged":
                from . import staged
                pos = positions if not isinstance(positions, dict) else DEFAULT_POSITIONS
                res = staged.solve_staged(pkg, pkg.analysis_models[t["analysis_model"]], t, cases, pos, w, state_view, extract, CaseResult)
                for cr in res:
                    done[cr.case_id] = cr
                out[t["id"]] = res
                log.append((t, msgs))
                continue
            sub = ((t.get("extensions") or {}).get("osmf_solver") or {}).get("submodel")
            if sub:
                from . import submodel
                if kind != "linear_static":
                    log.append((t, ["a submodel is calculated linear static only; Task skipped"]))
                    continue
                if any(d not in done for d in sub["driving"].values()):
                    again.append(t)
                    continue
                res = []
                for cid in t.get("cases", []):
                    case = cases[cid]
                    drv = done[sub["driving"][cid]]
                    gsys = getattr(drv, "sys", None) or System(pkg, pkg.analysis_models[drv.attrs["analysis_model"]], warn=lambda m: None)
                    field = submodel.Field(gsys, drv.u, sub.get("tolerance", 0.05))
                    am2, values = submodel.prepare(am, field, sub["nodes"], w)
                    sys = System(tpkg, am2, offsets=off, warn=w)
                    factors = {l["loadcase"]: l["factor"] for l in case["loads"]}
                    factors["submodel-boundary"] = 1.0
                    submodel.apply(sys, values, "submodel-boundary")
                    if sub.get("loads") or sub.get("force_nodes"):
                        gf = getattr(drv, "factors", None)
                        if gf is None:
                            gf = {l["loadcase"]: l["factor"] for l in cases[drv.case_id]["loads"]}
                        items = submodel.cut_loads(gsys, drv.u, gf, am2, sub.get("force_nodes", []), sub.get("tolerance", 0.05), w,
                                                    float(sub.get("force_factor", 1.0))) if sub.get("force_nodes") else []
                        for ld in sub.get("loads", []):
                            F, M, X = submodel.beam_end_load(gsys, drv.u, gf, ld["beam"], ld["node"])
                            f = float(ld.get("factor", 1.0))
                            items.append(([am2.node_index[n] for n in ld["nodes"]], f * F, f * M, X))
                        submodel.apply_loads(sys, items, "submodel-loads")
                        factors["submodel-loads"] = 1.0
                    sol = analysis.solve_static(sys, factors)
                    cr = CaseResult(cid, dict(label=case.get("name", ""), task=t["id"], analysis_model=am.id, analysis_type=kind))
                    cr.u = sol.u
                    cr.quantities = extract(sys, sol, pos_of(cid))
                    done[cid] = cr
                    res.append(cr)
                    msgs += [m for m in sys.warnings if m not in msgs]
                out[t["id"]] = res
                log.append((t, msgs))
                continue
            if kind in ("influence", "traffic"):
                from . import traffic
                if kind == "traffic" and at.get("influence_case") and at["influence_case"] not in done:
                    again.append(t)
                    continue
                sys = System(tpkg, am, offsets=off, warn=w)
                case = cases[t["cases"][0]]
                fn = traffic.solve_influence if kind == "influence" else traffic.solve_traffic
                cr = fn(tpkg, sys, t, case, pos_of(case["id"]), w, extract, CaseResult)
                done[cr.case_id] = cr
                out[t["id"]] = [cr]
                log.append((t, msgs + [m for m in sys.warnings if m not in msgs]))
                continue
            if kind not in ("linear_static", "nonlinear_static", "linear_buckling", "modal", "response_spectrum"):
                log.append((t, [f"Analysis Type {kind!r} is not supported; Task skipped"]))
                continue
            states = {cid: ((cases[cid].get("extensions") or {}).get("osmf_solver") or {}).get("traffic_state") for cid in t.get("cases", [])}
            states = {cid: st for cid, st in states.items() if st}
            if states and kind != "linear_static":
                log.append((t, ["traffic_state is read for linear_static Cases only; Task skipped"]))
                continue
            if any(st["case"] not in done for st in states.values()):
                again.append(t)
                continue
            sys = System(tpkg, am, offsets=off, warn=w)
            consistent = ((t.get("extensions") or {}).get("osmf_solver") or {}).get("mass_formulation", "consistent") != "lumped"
            res = []
            prev_sol = None
            for cid in t.get("cases", []):
                case = cases[cid]
                factors = {l["loadcase"]: l["factor"] for l in case["loads"]}
                cr = CaseResult(cid, dict(label=case.get("name", ""), task=t["id"], analysis_model=am.id, analysis_type=kind))
                if cid in states:
                    from .traffic import governing_load
                    st = states[cid]
                    lc = "traffic-state-" + cid
                    conf = governing_load(tpkg, sys, done[st["case"]], st, lc, w)
                    factors[lc] = float(st.get("factor", 1.0))
                    cr.placement = conf                            # in memory only, for drawing
                    msgs.append(f"Case {case.get('name', cid)}: the governing placement of the traffic Case ({len(conf['lanes'])} lanes, "
                                f"{len(conf['vehicles'])} vehicles) is added to its loads (traffic_state)")
                if kind in ("linear_static", "nonlinear_static"):
                    geo = kind == "nonlinear_static" and at.get("geometric", False)
                    for b in sys.beams:
                        b.active = True
                    sys.invalidate()
                    pf = at.get("path_following") or {}
                    ext = (t.get("extensions") or {}).get("osmf_solver") or {}
                    theory = ext.get("geometric_theory")
                    stepped = kind == "nonlinear_static" and (
                        at.get("material") or pf.get("method", "load") != "load" or at.get("load_steps", 1) > 1
                        or theory == "large_displacement") and theory != "second_order"
                    if kind == "nonlinear_static" and any(b.cable for b in sys.beams):
                        stepped = True      # a cable is an exact catenary in every nonlinear calculation [B28]
                    sequence = kind == "nonlinear_static" and bool(ext.get("sequence"))
                    stepped = stepped or sequence
                    if stepped:
                        from . import nonlinear
                        control = 6 * am.node_index[pf["node"]] + ["ux", "uy", "uz", "rx", "ry", "rz"].index(pf["dof"]) if pf.get("node") else None
                        conv = at.get("convergence") or {}
                        sol = nonlinear.solve_nonlinear(sys, factors, geometric=bool(geo), material=bool(at.get("material")),
                                                        steps=at.get("load_steps", 1), path=dict(pf, **{k: v for k, v in ext.items() if k == "adaptive"}) if pf else None,
                                                        control=control, tol=conv.get("tolerance", 1e-8), start=prev_sol if sequence else None,
                                                        limit=_limit_dofs(ext.get("limit"), am),
                                                        grow_iter=int(ext.get("step_growth_iterations", 6)),
                                                        line_search=ext.get("line_search", False),
                                                        min_step=ext.get("min_step_fraction"))
                        if getattr(sol, "stopped", None):
                            msgs.append(f"Case {case.get('name', cid)}: stopped at the limit ({sol.stopped}) at load factor {sol.load_factor:.4g}")
                        if sequence and sol.completion == "complete":
                            prev_sol = sol
                        if sol.path:
                            cr.path = np.array(sol.path)
                    else:
                        sol = analysis.solve_static(sys, factors, geometric=geo)
                    cr.u = sol.u
                    cr.quantities = extract(sys, sol, pos_of(cid))
                    if kind == "linear_static":
                        cr.sys, cr.factors = sys, dict(factors)        # in memory, for a submodel driven by this Case
                    if kind == "nonlinear_static":
                        cr.attrs.update(completion=sol.completion, load_factor=float(sol.load_factor))
                        if getattr(sol, "stopped", None):
                            cr.attrs["stopped_by"] = str(sol.stopped)
                        if getattr(sol, "max_load_factor", None) is not None and stepped:
                            cr.attrs["max_load_factor"] = float(sol.max_load_factor)
                    elif any(s.nonlinear for s in sys.springs) or any(b.one_way for b in sys.beams):
                        cr.attrs.update(completion=sol.completion)
                    cr.attrs["springs_nonlinear"] = int(sol.springs_nonlinear)
                elif kind == "linear_buckling":
                    base, modes = analysis.solve_buckling(sys, factors, at["modes"])
                    for lam, phi in modes:
                        sol = analysis.Solution(sys, phi, {})
                        cr.subs.append((dict(load_factor=float(lam)), extract(sys, sol, pos_of(cid), static=False), phi))
                elif kind == "response_spectrum":
                    cr.quantities = response_spectrum(sys, at, done[at["modal_case"]], pos_of(cid), consistent)
                else:
                    cr.modal = []
                    for f, phi in analysis.solve_modal(sys, at["modes"], consistent, cr.modal):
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
