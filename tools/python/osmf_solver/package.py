"""Read an OSMF package (.smf) into plain Python structures for the solver."""
from __future__ import annotations

import json
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

DOFS = ("x", "y", "z", "xx", "yy", "zz")


@dataclass
class AnalysisModel:
    raw: dict
    id: str
    node_ids: list
    node_index: dict
    xyz: np.ndarray
    supports: list
    elements: list          # list of dict rows
    element_index: dict
    couplings: list
    masses: list
    loads: list
    global_restraints: dict

    @property
    def n_nodes(self):
        return len(self.node_ids)


@dataclass
class Package:
    path: Path
    manifest: dict
    project: dict
    structural: dict
    analysis_models: dict
    calculations: dict
    by_id: dict = field(default_factory=dict)

    @property
    def gravity(self):
        return np.array(self.project.get("gravity", [0.0, 0.0, -9.81]), float)

    def obj(self, uuid):
        return self.by_id[uuid]


def _rows(table):
    n = len(table["id"])
    cols = list(table.keys())
    return [{c: table[c][k] for c in cols if table[c][k] is not None} for k in range(n)]


def read_package(path) -> Package:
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
        if dom == "structural":
            for k, v in data.items():
                structural.setdefault(k, []).extend(v)
        elif dom == "calculations":
            for k, v in data.items():
                calculations.setdefault(k, []).extend(v)
        elif dom == "analysis":
            am = data["analysis_model"]
            nodes = data["analysis_nodes"]
            ids = nodes["id"]
            sup = nodes.get("support") or [None] * len(ids)
            els = _rows(data["analysis_elements"]) if data.get("analysis_elements", {}).get("id") else []
            ams[am["id"]] = AnalysisModel(
                raw=data, id=am["id"], node_ids=ids, node_index={u: i for i, u in enumerate(ids)},
                xyz=np.array(nodes["position"], float).reshape(len(ids), 3), supports=[s or {} for s in sup],
                elements=els, element_index={e["id"]: i for i, e in enumerate(els)},
                couplings=data.get("analysis_couplings", []), masses=data.get("analysis_masses", []),
                loads=data.get("loads", []), global_restraints=am.get("global_restraints") or {})
    pkg = Package(path, manifest, project, structural, ams, calculations)
    for coll in (structural, calculations):
        for v in coll.values():
            for o in v:
                if isinstance(o, dict) and "id" in o:
                    pkg.by_id[o["id"]] = o
    return pkg
