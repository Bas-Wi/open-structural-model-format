"""Read an OSMF package, and add a Design Check with a sheet to one: a List of the objects, the Design Check with
the extension `osmf_sheets`, and the sheet itself as an extension file."""
from __future__ import annotations

import hashlib
import json
import uuid
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import __version__

NS = "osmf_sheets"


@dataclass
class AnalysisModel:
    id: str
    node_index: dict        # node UUID -> row
    xyz: np.ndarray
    elements: list          # one dict per element row


@dataclass
class Package:
    path: Path
    manifest: dict
    project: dict
    structural: dict
    analysis_models: dict
    calculations: dict
    by_id: dict = field(default_factory=dict)


def _rows(table):
    cols = list(table.keys())
    return [{c: table[c][k] for c in cols if table[c][k] is not None} for k in range(len(table["id"]))]


def read_package(path) -> Package:
    """The JSON domains of a package: structural and calculations merged per collection, the Analysis Models with
    their nodes and elements, and every object with an id in `by_id`. Extension files are not read."""
    path = Path(path)
    z = zipfile.ZipFile(path)
    manifest = json.loads(z.read("manifest.json"))
    project = json.loads(z.read("project.json"))
    structural, calculations, ams = {}, {}, {}
    for f in manifest["files"]:
        dom = f["domain"]
        if dom not in ("structural", "calculations", "analysis"):
            continue                    # extension files need not be JSON
        data = json.loads(z.read(f["path"]))
        if dom == "analysis":
            am, nodes = data["analysis_model"], data["analysis_nodes"]
            ids = nodes["id"]
            els = _rows(data["analysis_elements"]) if data.get("analysis_elements", {}).get("id") else []
            ams[am["id"]] = AnalysisModel(am["id"], {u: i for i, u in enumerate(ids)},
                                          np.array(nodes["position"], float).reshape(len(ids), 3), els)
        else:
            for k, v in data.items():
                (structural if dom == "structural" else calculations).setdefault(k, []).extend(v)
    pkg = Package(path, manifest, project, structural, ams, calculations)
    for coll in (structural, calculations):
        for v in coll.values():
            for o in v:
                if isinstance(o, dict) and "id" in o:
                    pkg.by_id[o["id"]] = o
    return pkg


def _max_number(items):
    return max((o.get("number", 0) for o in items), default=0)


def add_design_check(src, dst, sheet, objects, inputs, name="Design Check", given=None, code="eurocode"):
    """objects: UUIDs of the objects to check; inputs: Members ({'case': id}, {'combination': id}, {'envelope': id});
    sheet: path of the .osheet file. Returns the Design Check."""
    src, dst, sheet = Path(src), Path(dst), Path(sheet)
    z = zipfile.ZipFile(src)
    files = {n: z.read(n) for n in z.namelist()}
    manifest = json.loads(files.pop("manifest.json"))
    paths = {f["domain"]: f["path"] for f in manifest["files"] if f["domain"] in ("structural", "calculations")}
    structural = json.loads(files[paths["structural"]])
    if "calculations" not in paths:
        paths["calculations"] = "calculations/calculations.json"
        files[paths["calculations"]] = b"{}"
        manifest["files"].append({"path": paths["calculations"], "domain": "calculations", "sha256": ""})
    calc = json.loads(files[paths["calculations"]])
    lists = structural.setdefault("lists", [])
    lst = dict(id=str(uuid.uuid4()), type="List", number=_max_number(lists) + 1, name=f"{name}: objects",
               terms=[dict(mode="include", kind="object", ref=o) for o in objects])
    lists.append(lst)
    inner = f"extensions/{NS}/{sheet.name}"
    ext = {"sheet": inner}
    if given:
        ext["given"] = {k: (v if isinstance(v, (int, float)) else str(v)) for k, v in given.items()}
    checks = calc.setdefault("design_checks", [])
    dc = dict(id=str(uuid.uuid4()), type="DesignCheck", number=_max_number(checks) + 1, name=name, inputs=list(inputs),
              list=lst["id"], extensions={NS: ext, code: {}} if code else {NS: ext})
    checks.append(dc)
    files[paths["structural"]] = json.dumps(structural, separators=(",", ":")).encode()
    files[paths["calculations"]] = json.dumps(calc, separators=(",", ":")).encode()
    files[inner] = sheet.read_bytes()
    listed = {f["path"] for f in manifest["files"]}
    if inner not in listed:
        manifest["files"].append({"path": inner, "domain": "extension", "sha256": ""})
    for f in manifest["files"]:
        f["sha256"] = hashlib.sha256(files[f["path"]]).hexdigest()
    exts = manifest.setdefault("extensions", {})
    exts.setdefault(NS, {"version": __version__, "required": False})
    if code:
        exts.setdefault(code, {"version": "0", "required": False})
    dst.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(dst, "w", zipfile.ZIP_DEFLATED) as o:
        o.writestr("manifest.json", json.dumps(manifest, indent=1))
        for n, b in files.items():
            o.writestr(n, b)
    return dc
