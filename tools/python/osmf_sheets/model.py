"""The model side of a sheet: values from an OSMF package and its result files, per checked object and per input.

A Design Check names the objects to check (its `list`) and the results to check them for (its `inputs`: Cases,
Combinations, Envelopes) [R9]. With the extension `osmf_sheets` it also names the sheet:

    "extensions": {"osmf_sheets": {"sheet": "extensions/osmf_sheets/steel_beam.osheet",
                                   "given": {"gamma_M0": 1.0}}}

The sheet is evaluated once per object and per input; the input with the largest utilisation governs.
"""
from __future__ import annotations

import json
import math
import zipfile
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np

from .package import read_package
from .sections import section_properties
from .sheet import Sheet, evaluate
from .units import Quantity, parse_unit

NODE_QUANTITIES = ("node_displacement", "node_reaction")
ELEMENT_COLLECTIONS = ("beams", "shells", "solids", "springs", "ground_springs", "constraints")
SECTION_UNITS = {"area": "m^2", "i_y": "m^4", "i_z": "m^4", "i_yz": "m^4", "i_t": "m^4", "i_w": "m^6",
                 "shear_area_y": "m^2", "shear_area_z": "m^2"}
MATERIAL_UNITS = {"elastic_modulus": "Pa", "shear_modulus": "Pa", "poisson_ratio": "", "density": "kg/m^3",
                  "thermal_expansion": "1/K"}
REDUCE = ("absmax", "max", "min", "extreme")


def _si(value, unit):
    """A stored SI value, shown in the preferred unit of its dimension (mm, N/mm², ...)."""
    return Quantity(value, parse_unit(unit)[1]) if unit else Quantity(value)


def _unit(u):
    return {"N.m": "N*m", "-": ""}.get(u, u)


# ------------------------------------------------------------------ results
def read_results(path):
    """{id: {'label', 'kind', 'quantities': {name: Q}}} for Cases (and their sub-results as 'id/n'), Combinations with
    choices and Envelopes. Q = dict(rows: [uuid], values: array, components, units, positions, extremes: bool)."""
    out = {}
    with h5py.File(path, "r") as h:
        ents = {k: [x.decode() if isinstance(x, bytes) else x for x in v[()]] for k, v in h["entities"].items()}

        def group(g, extremes):
            q = {}
            for name, d in g.items():
                if not isinstance(d, h5py.Group) or "values" not in d:
                    continue
                el = ents[d.attrs["entities"]]
                vals = d["values"][()]
                idx = d["entity_index"][()] if "entity_index" in d else np.arange(len(vals))
                a = dict(d.attrs)
                q[name] = dict(rows=[el[i] for i in idx], values=np.asarray(vals, float),
                               components=str(a.get("components", "")).split(),
                               units=str(a.get("units", "")).split(), extremes=extremes,
                               positions=d["positions"][()] if "positions" in d else None)
            return q
        for cid, g in h.get("cases", {}).items():
            out[cid] = dict(label=str(g.attrs.get("label", cid)), kind="case", quantities=group(g, False), attrs=dict(g.attrs))
            for k in sorted((k for k in g if k.isdigit()), key=int):
                out[f"{cid}/{k}"] = dict(label=f"{g.attrs.get('label', cid)} ({k})", kind="sub", quantities=group(g[k], False))
        for eid, g in h.get("envelopes", {}).items():
            out[eid] = dict(label=eid, kind="envelope", quantities=group(g, True))
    return out


@dataclass
class Source:
    """One input of a Design Check: a Case, a plain Combination (summed here) or stored extremes."""
    id: str
    label: str
    quantities: dict
    extremes: bool = False


class Model:
    def __init__(self, smf):
        self.path = Path(smf)
        self.pkg = read_package(self.path)
        self.results = {}
        for ext in self.pkg.manifest.get("external", []):
            if ext.get("kind") == "results":
                p = self.path.parent / ext["path"]
                if p.exists():
                    self.results.update(read_results(p))
        self.structural = self.pkg.structural
        self.by_id = dict(self.pkg.by_id)
        self.elements = {}               # analysis element id -> (analysis model, row)
        self.by_source = {}
        for am in self.pkg.analysis_models.values():
            for e in am.elements:
                self.elements[e["id"]] = (am, e)
                if e.get("source"):
                    self.by_source.setdefault(e["source"], []).append(e["id"])
        for k, v in self.pkg.calculations.items():
            for o in v:
                if isinstance(o, dict) and "id" in o:
                    self.by_id[o["id"]] = o
        names = {o["id"]: o.get("name") for v in self.pkg.calculations.values() for o in v if isinstance(o, dict)}
        for r in self.results.values():
            if r["kind"] == "envelope" and names.get(r["label"]):
                r["label"] = names[r["label"]]

    @property
    def project_name(self):
        return self.pkg.project.get("name", "")

    # ------------------------------------------------------------ objects
    def resolve_list(self, list_id, seen=()):
        lst = self.by_id[list_id]
        inc, exc = [], set()
        for t in lst.get("terms", []):
            ids = self._term(t, seen + (list_id,))
            if t["mode"] == "include":
                inc += [i for i in ids if i not in inc]
            else:
                exc |= set(ids)
        return [i for i in inc if i not in exc]

    def _term(self, t, seen):
        k = t["kind"]
        if k == "object":
            return [t["ref"]]
        if k == "list":
            return [] if t["ref"] in seen else self.resolve_list(t["ref"], seen)
        out = []
        for coll in ELEMENT_COLLECTIONS:
            for o in self.structural.get(coll, []):
                if k == "group":
                    g = o.get("group", "")
                    if g == t["label"] or (t.get("include_subgroups", True) and g.startswith(t["label"] + "_")):
                        out.append(o["id"])
                elif k == "property":
                    prop = self.by_id.get(o.get("beam_property") or o.get("shell_property") or o.get("solid_property") or "", {})
                    if t["ref"] in (prop.get("id"), prop.get("material"), prop.get("section_i"), prop.get("section_j")):
                        out.append(o["id"])
        return out

    def label(self, oid):
        o = self.by_id.get(oid)
        if o is None and oid in self.elements:
            e = self.elements[oid][1]
            return f"element {e.get('number', '')}"
        if o is None:
            return oid
        name = {"Beam": "Staaf", "Shell": "Schaal", "Solid": "Volume", "Spring": "Veer"}.get(o["type"], o["type"])
        return f"{name} {o.get('number', '')}" + (f" {o['name']}" if o.get("name") else "")

    def element_ids(self, oid):
        if oid in self.elements:
            return [oid]
        return self.by_source.get(oid, [])

    def node_ids(self, oid):
        out = []
        for eid in self.element_ids(oid):
            for n in self.elements[eid][1]["nodes"]:
                if n not in out:
                    out.append(n)
        return out

    # ------------------------------------------------------------- inputs
    def sources(self, members):
        """The Sources of Design Check inputs (Members as in an Envelope [R16])."""
        out = []
        for m in members:
            if "case" in m:
                ids = [k for k in self.results if k == m["case"] or k.startswith(m["case"] + "/")]
                subs = [k for k in ids if "/" in k]
                for k in (subs or ids):
                    r = self.results[k]
                    out.append(Source(k, r["label"], r["quantities"]))
                if not ids:
                    raise KeyError(f"no results for Case {m['case']}")
            elif "combination" in m:
                cid = m["combination"]
                if cid in self.results:
                    out.append(Source(cid, self.by_id[cid].get("name", cid), self.results[cid]["quantities"], True))
                else:
                    out.append(self._plain(cid))
            elif "envelope" in m:
                r = self.results.get(m["envelope"])
                if r is None:
                    raise KeyError(f"no results for Envelope {m['envelope']}")
                out.append(Source(m["envelope"], self.by_id[m["envelope"]].get("name", r["label"]), r["quantities"], True))
            else:
                raise KeyError(f"input {m} is not supported")
        return out

    def _terms(self, cid, factor=1.0):
        out = []
        for t in self.by_id[cid]["terms"]:
            f = t.get("factor", 1.0)
            if isinstance(f, list) or "either" in t or "all" in t or "scaled_modes" in t:
                return None
            if "case" in t:
                out.append((t["case"], factor * f))
            else:
                sub = self._terms(t["combination"], factor * f)
                if sub is None:
                    return None
                out += sub
        return out

    def _plain(self, cid):
        """A Combination without ranges and choices: the sum of its Cases, computed here [P15]."""
        terms = self._terms(cid)
        if terms is None:
            raise KeyError(f"Combination {cid} has choices but no stored results")
        qs = {}
        for case, f in terms:
            for name, q in self.results[case]["quantities"].items():
                if name not in qs:
                    qs[name] = dict(q, values=np.zeros_like(q["values"]), rows=list(q["rows"]))
                tgt = qs[name]
                if tgt["rows"] != q["rows"]:
                    pos = {u: i for i, u in enumerate(q["rows"])}
                    tgt["values"] += f * q["values"][[pos[u] for u in tgt["rows"]]]
                else:
                    tgt["values"] += f * q["values"]
        # A quantity that a Case does not have would count as zero: leave it out, so that fem() reports it.
        qs = {n: q for n, q in qs.items() if all(n in self.results[case]["quantities"] for case, _ in terms)}
        name = self.by_id[cid].get("name", cid)
        return Source(cid, name, qs)

    # ------------------------------------------------------------ functions
    def functions(self, oid, source: Source):
        model = self

        def fem(quantity, component, reduce="absmax"):
            if reduce not in REDUCE:
                raise ValueError(f"reduce must be one of {', '.join(REDUCE)}")
            q = source.quantities.get(quantity)
            if q is None:
                raise KeyError(f"{source.label} has no {quantity}")
            if component not in q["components"]:
                raise KeyError(f"{quantity} has no component {component} (it has {' '.join(q['components'])})")
            ci = q["components"].index(component)
            ents = model.node_ids(oid) if quantity in NODE_QUANTITIES else model.element_ids(oid)
            want = set(ents)
            rows = [k for k, u in enumerate(q["rows"]) if u in want]
            if not rows:
                raise KeyError(f"{quantity} has no values for {model.label(oid)}")
            v = q["values"][rows]
            v = v[..., ci, :] if q["extremes"] else v[..., ci]          # rows x [positions] (x 2)
            flat = v.reshape(len(rows), -1)
            if reduce == "max":
                k = np.unravel_index(np.argmax(flat), flat.shape)
            elif reduce == "min":
                k = np.unravel_index(np.argmin(flat), flat.shape)
            else:
                k = np.unravel_index(np.argmax(np.abs(flat)), flat.shape)
            val = float(flat[k])
            if reduce == "absmax":
                val = abs(val)
            unit = _unit(q["units"][ci]) if ci < len(q["units"]) else ""
            f, d = parse_unit(unit) if unit else (1.0, Quantity(0).dim)
            ent = q["rows"][rows[k[0]]]
            where = model._where(ent, quantity, q, k[1], v.shape)
            what = {"absmax": "grootste absolute waarde", "max": "grootste waarde", "min": "kleinste waarde",
                    "extreme": "waarde met de grootste absolute waarde"}[reduce]
            note = f"{quantity} {component}, {what} over {len(rows)} {'knopen' if quantity in NODE_QUANTITIES else 'elementen'} " \
                   f"van {model.label(oid)}, {source.label}: {where}"
            if source.extremes:
                note += " (uit de extremen: niet gelijktijdig met andere waarden)"
            return Quantity(val * f, d), note

        def section(key):
            o = model.by_id.get(oid, {})
            prop = model.by_id.get(o.get("beam_property", ""))
            if prop is None:
                raise KeyError(f"{model.label(oid)} has no Beam Property")
            sec = model.by_id[prop["section_i"]]
            p = {k: v for k, v in section_properties(sec).items() if v is not None and not isinstance(v, tuple)}
            dims = dict((sec.get("shape") or {}))
            dims.pop("kind", None)
            if key in p:
                return _si(p[key], SECTION_UNITS.get(key, "")), \
                    f"Section {sec.get('name', '')}, {key}"
            if key in dims:
                return _si(dims[key], "m"), f"Section {sec.get('name', '')} ({sec['shape']['kind']}), {key}"
            raise KeyError(f"Section {sec.get('name', '')} has no {key}")

        def material(key):
            o = model.by_id.get(oid, {})
            prop = model.by_id.get(o.get("beam_property") or o.get("shell_property") or o.get("solid_property") or "")
            if prop is None:
                raise KeyError(f"{model.label(oid)} has no Property")
            mat = model.by_id[prop["material"]]
            if key in (mat.get("strength") or {}):
                return _si(mat["strength"][key], "Pa"), f"Material {mat.get('name', '')}, strength {key}"
            if key in (mat.get("properties") or {}):
                return _si(mat["properties"][key], MATERIAL_UNITS.get(key, "")), f"Material {mat.get('name', '')}, {key}"
            raise KeyError(f"Material {mat.get('name', '')} has no {key}")

        def length():
            o = model.by_id.get(oid, {})
            nodes = {n["id"]: n for n in model.structural.get("nodes", [])}
            if o.get("type") == "Beam" and not o.get("arc_point"):
                a, b = (np.array(nodes[o[k]]["position"], float) for k in ("node_i", "node_j"))
                return Quantity.of(float(np.linalg.norm(b - a)), "m"), f"lengte van {model.label(oid)}"
            tot = 0.0
            for eid in model.element_ids(oid):
                am, e = model.elements[eid]
                if e.get("shape", "").startswith("beam"):
                    p = am.xyz[[am.node_index[n] for n in e["nodes"][:2]]]
                    tot += float(np.linalg.norm(p[1] - p[0]))
            return Quantity.of(tot, "m"), f"som van de elementlengtes van {model.label(oid)}"

        return dict(fem=fem, section=section, material=material, length=length)

    def _where(self, ent, quantity, q, pos_index, shape):
        if ent in self.elements:
            am, e = self.elements[ent]
            s = f"element {e.get('number', '')}"
            if q["positions"] is not None and len(shape) >= 2:
                npos = shape[1]
                p = pos_index // (2 if q["extremes"] else 1) if len(shape) == 3 else pos_index
                p = p % npos
                rel = float(np.ravel(q["positions"])[p]) if np.size(q["positions"]) > p else None
                if rel is not None and e.get("positions"):
                    a, b = e["positions"]
                    rel = a + (b - a) * rel
                    s += f", op {str(round(rel, 3)).replace('.', ',')} L van de staaf"
                elif rel is not None:
                    s += f", positie {str(round(rel, 3)).replace('.', ',')}"
            return s
        for am in self.pkg.analysis_models.values():
            if ent in am.node_index:
                x = am.xyz[am.node_index[ent]]
                return "knoop op (" + "; ".join(f"{c:.3f}".replace(".", ",") for c in x) + ") m"
        return ent


# ------------------------------------------------------------------ driving
def sheet_of(model: Model, check):
    ext = (check.get("extensions") or {}).get("osmf_sheets") or {}
    ref = ext.get("sheet")
    if not ref:
        raise KeyError(f"Design Check {check.get('name', check['id'])} has no osmf_sheets.sheet")
    z = zipfile.ZipFile(model.path)
    if ref in z.namelist():
        s = Sheet.parse(z.read(ref).decode("utf-8"))
        s.path = ref
    else:
        s = Sheet.read(model.path.parent / ref)
    return s, dict(ext.get("given") or {})


def run_check(model: Model, check, sheet=None, given=None):
    """Evaluates the sheet for every object of the Design Check and every input.

    Returns a list of dicts: object, label, governing Result, source label, all (source label, unity, ok)."""
    if sheet is None:
        sheet, g = sheet_of(model, check)
        given = {**g, **(given or {})}
    objects = model.resolve_list(check["list"])
    sources = model.sources(check["inputs"])
    out = []
    for oid in objects:
        runs = []
        for src in sources:
            r = evaluate(sheet, given, model.functions(oid, src), label=f"{model.label(oid)}, {src.label}")
            r.meta = dict(object=oid, object_label=model.label(oid), input=src.label)
            runs.append((src, r))

        def key(sr):
            r = sr[1]
            return (not r.errors and r.ok, -(r.unity if r.unity is not None else -math.inf))
        src, gov = min(runs, key=key)
        out.append(dict(object=oid, label=model.label(oid), result=gov, source=src,
                        all=[(s.label, r.unity, r.ok) for s, r in runs]))
    return out


def design_checks(model: Model):
    return [c for c in model.pkg.calculations.get("design_checks", [])
            if "osmf_sheets" in (c.get("extensions") or {})]


def check_json(rows):
    return [dict(object=r["object"], label=r["label"], governing=r["source"].label, unity=r["result"].unity,
                 ok=r["result"].ok, inputs=[dict(input=a, unity=u, ok=o) for a, u, o in r["all"]],
                 sheet=r["result"].as_dict()) for r in rows]


def dumps(rows):
    return json.dumps(check_json(rows), indent=1, ensure_ascii=False, default=float)
