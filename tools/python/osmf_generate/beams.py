"""Structural Model -> Analysis Model for a model of Beams (analysis-model.md §3, §4, §7, §8).

What it does:
  - one analysis node per Node that is in use, with its support and `source`;
  - every Beam with a Beam Property becomes `beam2` elements: split at the Nodes that lie on it and at the
    maximum element size; an arc becomes straight segments by its Arc Segmentation [B3]; a cable stays one
    element [AM16];
  - local axes by conventions.md §4 [B25] with the rotation of the Beam Property, stored on the element [AM4];
  - Node, Beam and Support Displacement Loads are worked out on the elements, with `source` [AM5];
  - a Tendon whose Path Points all lie in straight Beams becomes Beam Point Loads in its Loadcase, with `source`
    the Tendon: the anchor forces, the deviation forces and the friction, after friction and anchor slip [PT1];
  - Structural States stay in the Structural Model; their deltas on Beams and Nodes are followed by osmf-solve;
  - optionally one linear Task with a Case per Loadcase, so that the package can be solved at once.

What it does not do (reported, never silent): Shells, Solids, Springs, Ground Springs, Constraints, Masses,
Free Loads, Tendons in Shells or with free points, and releases with a DOF Behaviour [B24].
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import math
import uuid
import zipfile
from pathlib import Path

import numpy as np

NS = uuid.UUID("6f1d3c7e-2b7a-4a55-9c53-0d1e6a1f7b21")
TOL = 1e-6
UNSUPPORTED = ("shells", "solids", "springs", "ground_springs", "constraints", "masses", "free_loads")
BEAM_SPAN_LOADS = ("BeamLineLoad", "BeamThermalLoad", "BeamStrainLoad", "BeamInitialForceLoad")


def default_axes(x, rotation=0.0):
    x = x / np.linalg.norm(x)
    y = np.cross([0.0, 0.0, 1.0], x)
    if np.linalg.norm(y) < 1e-6:
        y = np.array([0.0, 1.0, 0.0])
    y /= np.linalg.norm(y)
    z = np.cross(x, y)
    if rotation:
        a = math.radians(rotation)
        y = math.cos(a) * y + math.sin(a) * z
    return x, y


class Arc:
    """Circular arc from p0 to p1 through pm; position by arc length."""

    def __init__(self, p0, pm, p1):
        a, b = pm - p0, p1 - p0
        n = np.cross(a, b)
        nn = n @ n
        if nn < 1e-24:
            raise ValueError("arc_point is collinear with the Nodes")
        c = p0 + (np.cross(n, a) * (b @ b) + np.cross(b, n) * (a @ a)) / (2 * nn)
        self.c, self.r = c, float(np.linalg.norm(p0 - c))
        self.e1 = (p0 - c) / self.r
        nrm = n / math.sqrt(nn)
        self.e2 = np.cross(nrm, self.e1)
        ang = lambda p: math.atan2((p - c) @ self.e2, (p - c) @ self.e1) % (2 * math.pi)
        self.angle = ang(p1)
        if not 0 < ang(pm) < self.angle:        # go the other way round
            self.e2 = -self.e2
            self.angle = ang(p1)
        self.length = self.r * self.angle

    def point(self, t):
        a = t * self.angle
        return self.c + self.r * (math.cos(a) * self.e1 + math.sin(a) * self.e2)


def generate(project, structural, max_size=None, name="Analysis Model", number=1, global_restraints=None, fix_lowest=False):
    """Returns (analysis file content, log). `structural` is the merged content of the structural files."""
    log = {"messages": [], "skipped": {}}
    warn = log["messages"].append
    uid = lambda *k: str(uuid.uuid5(NS, "/".join(str(v) for v in (project["id"], number) + k)))
    by_id = {o["id"]: o for v in structural.values() for o in v if isinstance(o, dict) and "id" in o}
    for coll in UNSUPPORTED:
        if structural.get(coll):
            log["skipped"][coll] = len(structural[coll])
    nodes = {n["id"]: n for n in structural.get("nodes", [])}
    pos = {u: np.array(n["position"], float) for u, n in nodes.items()}
    all_ids, all_pos = list(pos), np.array(list(pos.values())).reshape(-1, 3)
    beams = [b for b in structural.get("beams", []) if not b.get("inactive")]

    an = {"id": [], "number": [], "position": [], "support": [], "source": []}
    index = {}
    next_number = max([n.get("number", 0) for n in nodes.values()] + [0])

    def node_of(u):
        if u not in index:
            n = nodes[u]
            index[u] = uid("node", u)
            an["id"].append(index[u])
            an["number"].append(n.get("number"))
            an["position"].append([float(v) for v in pos[u]])
            an["support"].append(n.get("support"))
            an["source"].append(u)
        return index[u]

    def mesh_node(key, p):
        nonlocal next_number
        next_number += 1
        u = uid("mesh", *key)
        an["id"].append(u)
        an["number"].append(next_number)
        an["position"].append([float(v) for v in p])
        an["support"].append(None)
        an["source"].append(None)
        return u

    elements = []
    pieces = {}            # Beam id -> list of (t0, t1, element id, length of the Beam)
    for b in beams:
        prop = by_id.get(b.get("beam_property"))
        if prop is None:
            log["skipped"]["beams without beam_property"] = log["skipped"].get("beams without beam_property", 0) + 1
            continue
        pi, pj = pos[b["node_i"]], pos[b["node_j"]]
        is_cable = prop.get("element_type") == "cable"
        for key in ("releases_i", "releases_j"):
            if any(isinstance(v, dict) for v in (prop.get(key) or {}).values()):
                warn(f"Beam {b.get('number')}: a DOF Behaviour in a release needs a spring2 [B24]; not generated, the end is connected")
        cuts = {0.0: node_of(b["node_i"]), 1.0: node_of(b["node_j"])}
        if b.get("arc_point") is not None and not is_cable:
            arc = Arc(pi, np.array(b["arc_point"], float), pj)
            L, point = arc.length, arc.point
            seg = b.get("arc_segmentation") or {"max_angle": 10.0}
            if "segments" in seg:
                n = int(seg["segments"])
            elif "max_length" in seg:
                n = math.ceil(L / seg["max_length"] - 1e-9)
            else:
                n = math.ceil(math.degrees(arc.angle) / seg["max_angle"] - 1e-9)
            for k in range(1, max(n, 1)):
                cuts[k / n] = None
        else:
            L = float(np.linalg.norm(pj - pi))
            point = lambda t, pi=pi, pj=pj: pi + t * (pj - pi)
            if not is_cable:
                x = (pj - pi) / L
                away = all_pos - pi
                near = np.abs(away - np.outer(away @ x, x)).max(axis=1) < 2 * TOL
                for k in np.flatnonzero(near):      # Nodes that lie on the Beam split it
                    u, p = all_ids[k], all_pos[k]
                    if u in (b["node_i"], b["node_j"]):
                        continue
                    s = (p - pi) @ x
                    if TOL < s < L - TOL and np.linalg.norm(p - pi - s * x) < TOL:
                        cuts[s / L] = node_of(u)
        ts = sorted(cuts)
        if max_size and not is_cable:
            extra = {}
            for a, c in zip(ts[:-1], ts[1:]):
                n = math.ceil((c - a) * L / max_size - 1e-9)
                for k in range(1, n):
                    extra[a + (c - a) * k / n] = None
            cuts.update(extra)
            ts = sorted(cuts)
        for t in ts:
            if cuts[t] is None:
                cuts[t] = mesh_node((b["id"], round(t, 12)), point(t))
        rows = []
        for k, (a, c) in enumerate(zip(ts[:-1], ts[1:])):
            x, y = default_axes(point(c) - point(a), prop.get("rotation", 0.0))
            e = {"id": uid("element", b["id"], k), "number": len(elements) + 1, "shape": "beam2", "nodes": [cuts[a], cuts[c]],
                 "property": prop["id"], "x_axis": [float(v) for v in x], "y_axis": [float(v) for v in y], "source": b["id"],
                 "positions": [float(a), float(c)]}
            if is_cable and b.get("cable"):
                e["cable"] = b["cable"]
            elements.append(e)
            rows.append((a, c, e["id"], L))
        pieces[b["id"]] = rows

    if fix_lowest and an["id"]:
        # a choice of the user for a model without supports (for example from IFC): clamp the lowest nodes
        zmin = min(p[2] for p in an["position"])
        fixed = {d: "fixed" for d in ("x", "y", "z", "xx", "yy", "zz")}
        n = 0
        for k, p in enumerate(an["position"]):
            if p[2] <= zmin + 1e-3 and an["source"][k]:
                an["support"][k] = dict(fixed)
                n += 1
        warn(f"--fix-lowest: {n} analysis nodes at z = {zmin:.3f} m are fully fixed in the Analysis Model; the Nodes of the Structural Model are unchanged")

    # separate parts: every part needs a support to be solvable
    parent = {u: u for u in an["id"]}

    def find(u):
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        return u
    for e in elements:
        parent[find(e["nodes"][0])] = find(e["nodes"][1])
    supported = {find(u) for u, sup in zip(an["id"], an["support"]) if sup and "fixed" in sup.values()}
    loose = {}
    for e in elements:
        r = find(e["nodes"][0])
        if r not in supported:
            loose.setdefault(r, set()).add(by_id[e["source"]].get("number"))
    parts = len({find(u) for u in an["id"]})
    log["parts"] = parts
    for nums in loose.values():
        warn(f"a part without any support (Beams {', '.join(str(n) for n in sorted(nums, key=lambda v: (v is None, v))[:10])}"
             f"{' ...' if len(nums) > 10 else ''}): a solver finds a singular model")

    # numbers [O16]: a Beam that is one element keeps its number; the others come above the highest number
    top = max([o.get("number", 0) for c in ("beams", "shells", "solids", "springs", "ground_springs", "constraints", "tendons")
               for o in structural.get(c, [])] + [0])
    one = {rows[0][2]: by_id[bid].get("number") for bid, rows in pieces.items() if len(rows) == 1}
    for e in elements:
        if one.get(e["id"]) is not None:
            e["number"] = one[e["id"]]
        else:
            top += 1
            e["number"] = top

    # ---------------------------------------------------------------- loads
    loads = []
    counters = {}

    def add(src, **keys):
        t = src["type"]
        counters[t] = counters.get(t, 0) + 1
        ld = {"id": uid("load", src["id"], counters[t]), "type": t, "number": counters[t], "loadcase": src["loadcase"]}
        ld.update(keys)
        ld["source"] = src["id"]
        loads.append(ld)

    copy = lambda src, *skip: {k: v for k, v in src.items() if k not in ("id", "type", "number", "loadcase", "name") + skip}
    for ld in structural.get("loads", []):
        t = ld["type"]
        if t in ("NodeLoad", "SupportDisplacementLoad") and "node" in ld:
            if ld["node"] not in nodes:
                warn(f"{t} {ld.get('number')}: unknown Node")
                continue
            add(ld, **dict(copy(ld), node=node_of(ld["node"])))
        elif t.startswith("Beam"):
            rows = pieces.get(ld.get("beam"))
            if not rows:
                warn(f"{t} {ld.get('number')}: its Beam has no analysis elements; skipped")
                continue
            L = rows[0][3]
            rel = ld.get("positions", "relative") == "relative"
            to_t = lambda v: v if rel else v / L
            if t == "BeamPointLoad":
                tp = to_t(ld["position"])
                a, c, eid, _ = next((r for r in rows if r[0] - 1e-12 <= tp <= r[1] + 1e-12), rows[-1])
                add(ld, **dict(copy(ld, "position", "positions"), beam=eid, positions="relative", position=float(min(max((tp - a) / (c - a), 0.0), 1.0))))
            elif t in BEAM_SPAN_LOADS:
                t0 = to_t(ld.get("start", 0.0))
                t1 = to_t(ld["end"]) if "end" in ld else 1.0
                full = t0 <= 1e-12 and t1 >= 1 - 1e-12
                vs = ld.get("values_start")
                ve = ld.get("values_end", vs)
                for a, c, eid, _ in rows:
                    lo, hi = max(a, t0), min(c, t1)
                    if hi - lo <= 1e-12:
                        continue
                    keys = copy(ld, "start", "end", "positions", "values_start", "values_end")
                    keys["beam"] = eid
                    if not (full or (lo <= a + 1e-12 and hi >= c - 1e-12)):
                        keys.update(positions="relative", start=float((lo - a) / (c - a)), end=float((hi - a) / (c - a)))
                    if vs is not None:
                        at = lambda tt: {k: float(vs.get(k, 0.0) + (ve.get(k, 0.0) - vs.get(k, 0.0)) * ((tt - t0) / (t1 - t0)))
                                         for k in sorted(set(vs) | set(ve))}
                        keys["values_start"] = at(lo)
                        if ve != vs:
                            keys["values_end"] = at(hi)
                    add(ld, **keys)
            else:
                log["skipped"][t] = log["skipped"].get(t, 0) + 1
        else:
            log["skipped"][t] = log["skipped"].get(t, 0) + 1

    # ---------------------------------------------------------------- tendons as loads [PT1]
    n_tendons = 0
    for td in structural.get("tendons", []):
        if td.get("inactive"):
            continue
        pts, hosts = [], []
        for pp in td["path"]:
            hb = by_id.get(pp.get("beam")) if "beam" in pp else None
            if hb is None or hb.get("arc_point") is not None or hb["id"] not in pieces:
                pts = None
                break
            pi, pj = pos[hb["node_i"]], pos[hb["node_j"]]
            x, y = default_axes(pj - pi, (by_id[hb["beam_property"]].get("rotation", 0.0)))
            ecc = pp.get("y", 0.0) * y + pp.get("z", 0.0) * np.cross(x, y)
            pts.append(pi + pp["position"] * (pj - pi) + ecc)
            hosts.append((hb["id"], pp["position"], ecc))
        if pts is None:
            log["skipped"]["tendons not fully in straight Beams"] = log["skipped"].get("tendons not fully in straight Beams", 0) + 1
            continue
        from . import tendons as concrete
        ep = by_id[td["material"]]["properties"]["elastic_modulus"]
        _, P = concrete.tendon_force(np.array(pts), td["jacking_force"], td.get("friction", 0.0), td.get("wobble", 0.0),
                                     td.get("anchor_slip", 0.0), td["jacking_end"], ea=ep * td["area"])
        F = concrete.tendon_point_forces(np.array(pts), P)
        fake = {"id": td["id"], "type": "BeamPointLoad", "loadcase": td["loadcase"]}
        for (bid, tp, ecc), f in zip(hosts, F):
            rows = pieces[bid]
            a, c, eid, _ = next((r for r in rows if r[0] - 1e-12 <= tp <= r[1] + 1e-12), rows[-1])
            m = np.cross(ecc, f)
            vals = {k: float(v) for k, v in zip(("fx", "fy", "fz", "mx", "my", "mz"), np.r_[f, m]) if abs(v) > 1e-9}
            if vals:
                add(fake, beam=eid, coordinate_system="global", positions="relative",
                    position=float(min(max((tp - a) / (c - a), 0.0), 1.0)), values=vals)
        n_tendons += 1
    if n_tendons:
        log["tendons"] = n_tendons

    cols = ["id", "number", "shape", "nodes", "property", "x_axis", "y_axis", "source", "positions"] + (["cable"] if any("cable" in e for e in elements) else [])
    table = {c: [e.get(c) for e in elements] for c in cols}
    if not any(an["support"]):
        del an["support"]
    am = {"id": uid("am"), "type": "AnalysisModel", "number": number, "name": name, "status": "current",
          "generation": {k: v for k, v in {"max_size": max_size, "tendons": "loads" if n_tendons else None}.items() if v},
          "provenance": {"application": "osmf-generate", "application_version": "0.1",
                         "generated_at": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S+00:00")}}
    if not am["generation"]:
        del am["generation"]
    if global_restraints:
        am["global_restraints"] = global_restraints
    out = {"analysis_model": am, "analysis_nodes": an, "analysis_elements": table}
    if loads:
        out["loads"] = loads
    log["counts"] = {"analysis_nodes": len(an["id"]), "analysis_elements": len(elements), "loads": len(loads)}
    return out, log


def default_calculations(project, structural, am_id):
    """One linear Task with a Case per Loadcase."""
    uid = lambda *k: str(uuid.uuid5(NS, "/".join((project["id"], "calc") + tuple(str(v) for v in k))))
    cases = [{"id": uid("case", lc["id"]), "type": "AnalysisCase", "number": n + 1, "name": lc.get("name", f"Loadcase {lc.get('number')}"),
              "loads": [{"loadcase": lc["id"], "factor": 1.0}], "status": "not_run"} for n, lc in enumerate(structural.get("loadcases", []))]
    task = {"id": uid("task"), "type": "AnalysisTask", "number": 1, "name": "Linear static", "analysis_model": am_id,
            "analysis_type": {"kind": "linear_static"}, "cases": [c["id"] for c in cases]}
    return {"analysis_tasks": [task], "analysis_cases": cases}


def generate_package(src, dst, max_size=None, add_cases=False, self_weight=False, plane=None, fix_lowest=False):
    z = zipfile.ZipFile(src)
    manifest = json.loads(z.read("manifest.json"))
    files = {f["path"]: (f["domain"], z.read(f["path"])) for f in manifest["files"]}
    project = json.loads(files["project.json"][1])
    structural = {}
    for p, (dom, data) in files.items():
        if dom == "structural":
            for k, v in json.loads(data).items():
                structural.setdefault(k, []).extend(v)
    dump = lambda o: json.dumps(o, separators=(",", ":")).encode()
    if self_weight and not structural.get("loadcases"):
        lc = {"id": str(uuid.uuid5(NS, project["id"] + "/self-weight")), "type": "Loadcase", "number": 1, "name": "Self-weight",
              "category": "permanent", "self_weight_factor": 1.0}
        structural["loadcases"] = [lc]
        first = next(p for p, (dom, _) in files.items() if dom == "structural")
        data = json.loads(files[first][1])
        data["loadcases"] = [lc]
        files[first] = ("structural", dump(data))
    n_am = sum(1 for dom, _ in files.values() if dom == "analysis")
    gr = {"xz": {"y": "fixed", "xx": "fixed", "zz": "fixed"}, "xy": {"z": "fixed", "xx": "fixed", "yy": "fixed"}}.get(plane)
    am, log = generate(project, structural, max_size, number=n_am + 1, global_restraints=gr, fix_lowest=fix_lowest)
    sm = hashlib.sha256(b"".join(files[p][1] for p in sorted(files) if files[p][0] == "structural")).hexdigest()
    if sum(1 for dom, _ in files.values() if dom == "structural") == 1:
        am["analysis_model"]["provenance"]["structural_model_sha256"] = sm
    files[f"analysis/{am['analysis_model']['id']}.json"] = ("analysis", dump(am))
    if add_cases:
        if any(dom == "calculations" for dom, _ in files.values()):
            log["messages"].append("the package already has calculations; no Task was added")
        elif not structural.get("loadcases"):
            log["messages"].append("no Loadcases, so no Task was added (use --self-weight for a self-weight Loadcase)")
        else:
            files["calculations/calculations.json"] = ("calculations", dump(default_calculations(project, structural, am["analysis_model"]["id"])))
    manifest["files"] = [{"path": p, "domain": d, "sha256": hashlib.sha256(b).hexdigest()} for p, (d, b) in files.items()]
    dst = Path(dst)
    dst.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(dst, "w", zipfile.ZIP_DEFLATED) as zo:
        zo.writestr("manifest.json", json.dumps(manifest, indent=1))
        for p, (_d, b) in files.items():
            zo.writestr(p, b)
    return log


def main(argv=None):
    ap = argparse.ArgumentParser(prog="osmf-generate", description="Structural Model -> Analysis Model for a model of Beams")
    ap.add_argument("smf")
    ap.add_argument("out")
    ap.add_argument("--max-size", type=float, help="maximum element length in m")
    ap.add_argument("--add-cases", action="store_true", help="add a linear Task with one Case per Loadcase")
    ap.add_argument("--self-weight", action="store_true", help="add a self-weight Loadcase when the model has no Loadcases")
    ap.add_argument("--plane", choices=["xz", "xy"], help="2D model: global restraints for this plane [AM11]")
    ap.add_argument("--fix-lowest", action="store_true", help="fully fix the analysis nodes at the lowest level (for a model without supports)")
    a = ap.parse_args(argv)
    log = generate_package(a.smf, a.out, a.max_size, a.add_cases, a.self_weight, a.plane, a.fix_lowest)
    c = log["counts"]
    print(f"{a.out}: {c['analysis_nodes']} analysis nodes, {c['analysis_elements']} elements, {c['loads']} loads")
    for k, v in log["skipped"].items():
        print(f"  not generated: {v} x {k}")
    for m in log["messages"]:
        print(f"  note: {m}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
