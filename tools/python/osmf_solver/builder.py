"""Build an OSMF package with one free-standing Analysis Model from Python.

A small writer for tests, benchmarks and importers. UUIDs are version 5, derived
from the model name, so a rebuilt package has the same identifiers.
"""
from __future__ import annotations

import datetime
import hashlib
import json

import numpy as np
import uuid
import zipfile
from pathlib import Path

NS = uuid.UUID("6f1d3c2a-0b5e-4d7a-9c11-0f0e0d0c0b0a")


class Builder:
    def __init__(self, name, gravity=(0.0, 0.0, -9.81), global_restraints=None, generator="osmf-solve builder"):
        self.name = name
        self._n = 0
        self.project = {"id": self._id("project"), "type": "Project", "name": name, "gravity": list(gravity)}
        self.structural = {}
        self.calc = {}
        self.am = {"id": self._id("am"), "type": "AnalysisModel", "number": 1, "name": name, "status": "current",
                   "provenance": {"application": generator}}
        if global_restraints:
            self.am["global_restraints"] = dict(global_restraints)
        self.nodes = {"id": [], "number": [], "position": [], "support": []}
        self.elements = []
        self.couplings, self.masses, self.loads = [], [], []
        self.generator = generator
        self._numbers = {}

    def _id(self, kind):
        self._n += 1
        return str(uuid.uuid5(NS, f"{self.name}/{kind}/{self._n}"))

    def _num(self, kind):
        self._numbers[kind] = self._numbers.get(kind, 0) + 1
        return self._numbers[kind]

    def _obj(self, coll, typ, store=None, **keys):
        o = {"id": self._id(typ), "type": typ, "number": self._num(typ)}
        o.update({k: v for k, v in keys.items() if v is not None})
        if "osmf_solver" in (keys.get("extensions") or {}):
            self.uses_extension = True
        (self.structural if store is None else store).setdefault(coll, []).append(o)
        return o["id"]

    # ------------------------------------------------------------ definitions
    def material(self, E, nu, density=0.0, alpha=None, name="Material", category="other", f_y=None, hardening=None, strength=None, ext=None):
        p = {"elastic_modulus": E, "poisson_ratio": nu, "density": density}
        if alpha is not None:
            p["thermal_expansion"] = alpha
        keys = {}
        if f_y is not None:
            keys["strength"] = {"f_y": f_y}
        if hardening is not None:
            keys["extensions"] = {"osmf_solver": {"hardening_modulus": hardening}}
            self.uses_extension = True
        if strength:
            keys.setdefault("strength", {}).update(strength)
        if ext:
            keys.setdefault("extensions", {}).setdefault("osmf_solver", {}).update(ext)
            self.uses_extension = True
        return self._obj("materials", "Material", name=name, general={"category": category}, properties=p, **keys)

    def section(self, name="Section", **props):
        return self._obj("sections", "Section", name=name, definition="explicit", properties=props)

    def section_parametric(self, kind, name="Section", **dims):
        return self._obj("sections", "Section", name=name, definition="parametric", shape=dict(kind=kind, **dims))

    def section_geometry(self, parts, bars=None, name="Section"):
        """parts: outlines or dicts; bars: (y, z, area, material)."""
        g = {"parts": [p if isinstance(p, dict) else {"outline": [list(q) for q in p]} for p in parts]}
        if bars:
            g["bars"] = [{"position": [y, z], "area": a, "material": m} for y, z, a, m in bars]
        return self._obj("sections", "Section", name=name, definition="geometry", geometry=g)

    def beam_property(self, material, section, element_type="beam", **keys):
        return self._obj("beam_properties", "BeamProperty", element_type=element_type, material=material, section_i=section, **keys)

    def shell_property(self, material, thickness, element_type="shell", **keys):
        return self._obj("shell_properties", "ShellProperty", element_type=element_type, material=material, thickness=thickness, **keys)

    def solid_property(self, material, **keys):
        return self._obj("solid_properties", "SolidProperty", material=material, **keys)

    def spring_property(self, **dofs):
        return self._obj("spring_properties", "SpringProperty", **dofs)

    def ground_spring_property(self, distribution="point", **dofs):
        return self._obj("ground_spring_properties", "GroundSpringProperty", distribution=distribution, **dofs)

    def loadcase(self, name="Load", category="variable", **keys):
        return self._obj("loadcases", "Loadcase", name=name, category=category, **keys)

    # ------------------------------------------------------------------ mesh
    def node(self, x, y, z, support=None):
        nid = self._id("node")
        self.nodes["id"].append(nid)
        self.nodes["number"].append(len(self.nodes["id"]))
        self.nodes["position"].append([float(x), float(y), float(z)])
        self.nodes["support"].append({k: "fixed" for k in support} if support else None)
        return nid

    def support(self, node, dofs):
        i = self.nodes["id"].index(node) if not isinstance(node, int) else node
        s = self.nodes["support"][i] or {}
        s.update({k: "fixed" for k in dofs})
        self.nodes["support"][i] = s

    def element(self, shape, nodes, property=None, **cols):
        e = {"id": self._id("element"), "number": len(self.elements) + 1, "shape": shape, "nodes": list(nodes)}
        if property is not None:
            e["property"] = property
        e.update(cols)
        self.elements.append(e)
        return e["id"]

    def contact(self, slave, master, friction=0.0, name="contact", slave_side=None, master_side=None, **keys):
        """Analysis Contact [K17]: the nodes of the slave elements against the faces of the master elements."""
        sl, ma = (dict(v) if isinstance(v, dict) else {"elements": list(v)} for v in (slave, master))
        if slave_side:
            sl["side"] = slave_side
        if master_side:
            ma["side"] = master_side
        self.analysis_contacts = getattr(self, "analysis_contacts", [])
        c = dict(id=self._id("analysis_contact"), type="AnalysisContact", number=len(self.analysis_contacts) + 1, name=name, slave=sl, master=ma, friction=friction, **keys)
        self.analysis_contacts.append(c)
        return c

    def member_contact(self, slave, master, friction=0.0, name="contact", number=None, group="G1", **keys):
        """Contact between Shells or Solids of the Structural Model [K17]. slave and master are lists of members or
        whole Contact Surfaces ({members, side, faces, region})."""
        surf = lambda v: dict(v) if isinstance(v, dict) else {"members": list(v)}
        n = number or 1 + max([o.get("number", 0) for coll in ("beams", "shells", "solids", "springs", "ground_springs", "constraints", "contacts")
                               for o in self.structural.get(coll, [])], default=0)
        c = dict(id=self._id("contact"), type="Contact", number=n, name=name, group=group, slave=surf(slave), master=surf(master), friction=friction, **keys)
        self.structural.setdefault("contacts", []).append(c)
        return c

    def coupling(self, source, target, coupling="rigid", dofs=("x", "y", "z", "xx", "yy", "zz")):
        c = {"id": self._id("coupling"), "type": "AnalysisCoupling", "number": len(self.couplings) + 1,
             "source_nodes": [{"node": source, "weight": 1.0}], "target_node": target, "coupling": coupling,
             "dofs": {d: "coupled" for d in dofs}}
        self.couplings.append(c)
        return c["id"]

    def mass(self, node, value):
        self.masses.append({"id": self._id("mass"), "type": "AnalysisMass", "number": len(self.masses) + 1,
                            "node": node, "value": value, "origin": "explicit"})

    def load(self, typ, loadcase, **keys):
        ld = {"id": self._id("load"), "type": typ, "number": self._num("load" + typ), "loadcase": loadcase}
        ld.update(keys)
        self.loads.append(ld)
        return ld["id"]

    # ---------------------------------------------------------- calculations
    def case(self, name, loads):
        return self._obj("analysis_cases", "AnalysisCase", store=self.calc, name=name,
                         loads=[{"loadcase": lc, "factor": f} for lc, f in loads.items()], status="not_run")

    def task(self, kind, cases, name=None, imperfections=None, solver=None, **settings):
        """`solver` holds settings of osmf-solve, stored as the Task extension `osmf_solver`."""
        keys = {}
        if solver:
            keys["extensions"] = {"osmf_solver": dict(solver)}
            self.uses_extension = True
        return self._obj("analysis_tasks", "AnalysisTask", store=self.calc, name=name or kind, analysis_model=self.am["id"],
                         analysis_type=dict(kind=kind, **settings), cases=list(cases), imperfections=imperfections, **keys)

    def imperfection(self, kind, name=None, **keys):
        return self._obj("imperfections", "Imperfection", store=self.calc, name=name or kind, kind=kind, **keys)

    # ----------------------------------------------------------------- write
    def _axes(self):
        """Writes the local axes that the Analysis Model requires on beams, springs and shells [AM4]."""
        from .fem import default_axes
        from .shells import shell_axes
        pos = {i: np.array(p, float) for i, p in zip(self.nodes["id"], self.nodes["position"])}
        for e in self.elements:
            if "x_axis" in e or e["shape"] in ("tet4", "tet10", "hex8", "hex20", "wedge6", "wedge15", "pyramid5"):
                continue
            X = np.array([pos[n] for n in e["nodes"]])
            if e["shape"] == "beam2":
                rot = next((p.get("rotation", 0.0) for p in self.structural.get("beam_properties", []) if p["id"] == e.get("property")), 0.0)
                ax = default_axes(X[1] - X[0], rot)
            elif e["shape"] in ("spring2", "ground_spring1"):
                d = X[1] - X[0] if len(X) > 1 else np.zeros(3)
                ax = default_axes(d) if np.linalg.norm(d) > 1e-9 else np.eye(3)
            else:
                ax = shell_axes(X, {})
            e["x_axis"], e["y_axis"] = [float(v) for v in ax[0]], [float(v) for v in ax[1]]

    def attach(self, other):
        """Adds the Analysis Model, definitions and calculations of another Builder to this package."""
        self.attached = getattr(self, "attached", []) + [other]
        other.am["number"] = len(self.attached) + 1
        return other

    def files(self):
        self._axes()
        cols = sorted({k for e in self.elements for k in e}, key=lambda k: (k not in ("id", "number", "shape", "nodes", "property"), k))
        table = {c: [e.get(c) for e in self.elements] for c in ["id", "number", "shape", "nodes"] + [c for c in cols if c not in ("id", "number", "shape", "nodes")]}
        nodes = dict(self.nodes)
        if not any(nodes["support"]):
            del nodes["support"]
        am = {"analysis_model": self.am, "analysis_nodes": nodes, "analysis_elements": table}
        if self.couplings:
            am["analysis_couplings"] = self.couplings
        if getattr(self, "analysis_contacts", None):
            am["analysis_contacts"] = self.analysis_contacts
        if self.masses:
            am["analysis_masses"] = self.masses
        if self.loads:
            am["loads"] = self.loads
        dump = lambda o: json.dumps(o, separators=(",", ":")).encode()
        structural, calc = dict(self.structural), dict(self.calc)
        extra = {}
        for o in getattr(self, "attached", []):
            of = o.files()
            extra.update({k: v for k, v in of.items() if k.startswith("analysis/")})
            for target, src in ((structural, o.structural), (calc, o.calc)):
                for coll, items in src.items():
                    merged = list(target.get(coll, []))
                    for it in items:
                        merged.append(dict(it, number=len(merged) + 1) if "number" in it else it)
                    target[coll] = merged
            self.uses_extension = getattr(self, "uses_extension", False) or getattr(o, "uses_extension", False)
        return {"project.json": ("project", dump(self.project)), "structural/model.json": ("structural", dump(structural)),
                f"analysis/{self.am['id']}.json": ("analysis", dump(am)), **extra,
                "calculations/calculations.json": ("calculations", dump(calc))}

    def write(self, path):
        path = Path(path)
        files = self.files()
        manifest = {"format_version": "0.9.0", "project": self.project["id"], "generator": self.generator,
                    **({"extensions": {"osmf_solver": {"version": "0.1", "required": False}}} if getattr(self, "uses_extension", False) else {}),
                    "created": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S+00:00"),
                    "files": [{"path": p, "domain": d, "sha256": hashlib.sha256(b).hexdigest()} for p, (d, b) in files.items()]}
        path.parent.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
            z.writestr("manifest.json", json.dumps(manifest, indent=1))
            for p, (_, b) in files.items():
                z.writestr(p, b)
        return path
