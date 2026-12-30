"""Model-wide checks: identity, references, numbering, Lists and the Analysis Model.

The schemas check single objects. The rules here need the whole model
(schemas/README.md).
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np

from .findings import ERROR, WARNING, Report

UUID_RE = re.compile(r"^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$")

ELEMENT_TYPES = {"Beam", "Shell", "Solid", "Spring", "GroundSpring", "Constraint", "Tendon", "Contact"}
WORKFLOW_TYPES = {"Group", "Task"}  # one number sequence [W3]
PER_TYPE_NUMBERED = {
    "Node", "Material", "Section", "BeamProperty", "ShellProperty", "SolidProperty",
    "SpringProperty", "GroundSpringProperty", "SpringCurve", "Mass", "Loadcase",
    "AnalysisModel", "LoadPlane", "StructuralState", "AnalysisTask", "AnalysisCase",
    "Combination", "Envelope", "ScaledModes", "Imperfection", "DesignCheck", "List",
    "Carriageway", "Vehicle", "TrafficLoadModel", "Alignment",
} | WORKFLOW_TYPES
ANALYSIS_NUMBERED = {"AnalysisNode", "AnalysisElement", "AnalysisCoupling", "AnalysisMass", "AnalysisContact"}
PROPERTY_TYPES = {
    "BeamProperty", "ShellProperty", "SolidProperty", "SpringProperty", "GroundSpringProperty",
}


# The kinds of an Analysis Type [calculations.md 3], also kinds of a Task in the Workflow [W5].
ANALYSIS_KINDS = {
    "linear_static", "nonlinear_static", "modal", "linear_buckling", "staged", "response_spectrum", "influence", "traffic",
}


def is_load_type(t: str) -> bool:
    return t.endswith("Load")


def needs_number(t: str) -> bool:
    return t in ELEMENT_TYPES or t in PER_TYPE_NUMBERED or t in ANALYSIS_NUMBERED or is_load_type(t)


# Allowed target types of a reference, by property name [conventions.md 7].
# A property that is not listed is only checked for existence.
REF_TYPES = {
    "node_i": {"Node"},
    "node_j": {"Node"},
    "node": {"Node"},
    "beam_property": {"BeamProperty"},
    "shell_property": {"ShellProperty"},
    "solid_property": {"SolidProperty"},
    "spring_property": {"SpringProperty"},
    "ground_spring_property": {"GroundSpringProperty"},
    "material": {"Material"},
    "section_i": {"Section"},
    "section_j": {"Section"},
    "curve": {"SpringCurve"},
    "loadcase": {"Loadcase"},
    "load_plane": {"LoadPlane"},
    "list": {"List"},
    "parent": {"StructuralState"},
    "state": {"StructuralState"},
    "structural_state": {"StructuralState"},
    "self_weight_state": {"StructuralState"},
    "active_from": {"StructuralState"},
    "analysis_model": {"AnalysisModel"},
    "task": {"AnalysisTask"},
    "beam": {"Beam"},
    "shell": {"Shell"},
    "solid": {"Solid"},
    "ground_spring": {"GroundSpring"},
    "import": {"GeometryImport"},
    "geometry_source": {"GeometryObject"},
    "alignment": {"Alignment"},
    "case": {"AnalysisCase"},
    "cases": {"AnalysisCase"},
    "initial_case": {"AnalysisCase"},
    "modal_case": {"AnalysisCase"},
    "combination": {"Combination"},
    "envelope": {"Envelope"},
    "scaled_modes": {"ScaledModes"},
    "imperfections": {"Imperfection"},
    "carriageways": {"Carriageway"},
    "vehicle": {"Vehicle"},
    "load_model": {"TrafficLoadModel"},
    "influence_case": {"AnalysisCase"},
    "members": {"Shell", "Solid", "Beam"},  # Contact Surface [K17, K18]
}

# In an Analysis Model file, these refer to analysis nodes and elements [analysis-model.md 7].
ANALYSIS_REF_TYPES = {
    "node": {"AnalysisNode"},
    "nodes": {"AnalysisNode"},
    "target_node": {"AnalysisNode"},
    "beam": {"AnalysisElement"},
    "shell": {"AnalysisElement"},
    "solid": {"AnalysisElement"},
    "ground_spring": {"AnalysisElement"},
    "elements": {"AnalysisElement"},  # Analysis Contact Surface [K17]
}

REPLACE_FIELD_TYPES = {
    "beam_property": {"BeamProperty"},
    "shell_property": {"ShellProperty"},
    "solid_property": {"SolidProperty"},
    "spring_property": {"SpringProperty"},
    "ground_spring_property": {"GroundSpringProperty"},
    "material": {"Material"},
    "section_i": {"Section"},
    "section_j": {"Section"},
    "property": PROPERTY_TYPES,  # on an analysis element, without Structural Model [T11]
}

# Analysis element shapes [analysis-model.md 4.1]: node count and kind.
SHAPES = {
    "beam2": (2, "beam"),
    "spring2": (2, "spring"),
    "ground_spring1": (1, "ground_spring"),
    "tri3": (3, "shell"),
    "tri6": (6, "shell"),
    "quad4": (4, "shell"),
    "quad8": (8, "shell"),
    "quad9": (9, "shell"),
    "tet4": (4, "solid"),
    "tet10": (10, "solid"),
    "wedge6": (6, "solid"),
    "wedge15": (15, "solid"),
    "hex8": (8, "solid"),
    "hex20": (20, "solid"),
    "pyramid5": (5, "solid"),
    "pyramid13": (13, "solid"),
}
# Faces of the solid shapes as corner positions in `nodes` (VTK order) [AM19].
_TET = [(0, 1, 3), (1, 2, 3), (2, 0, 3), (0, 2, 1)]
_WEDGE = [(0, 1, 2), (3, 5, 4), (0, 3, 4, 1), (1, 4, 5, 2), (2, 5, 3, 0)]
_PYRAMID = [(0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)]
_HEX = [(0, 4, 7, 3), (1, 2, 6, 5), (0, 1, 5, 4), (3, 7, 6, 2), (0, 3, 2, 1), (4, 5, 6, 7)]
SOLID_FACES = {
    "tet4": _TET, "tet10": _TET, "wedge6": _WEDGE, "wedge15": _WEDGE, "hex8": _HEX, "hex20": _HEX,
    "pyramid5": _PYRAMID,
    "pyramid13": _PYRAMID,
}
SHELL_CORNERS = {"tri3": 3, "tri6": 3, "quad4": 4, "quad8": 4, "quad9": 4}
KIND_PROPERTY = {
    "beam": "BeamProperty",
    "spring": "SpringProperty",
    "ground_spring": "GroundSpringProperty",
    "shell": "ShellProperty",
    "solid": "SolidProperty",
}
KIND_LOCAL_AXES = {"beam", "spring", "ground_spring", "shell"}


@dataclass
class Obj:
    id: str
    type: str
    data: dict
    file: str
    path: str
    domain: str
    analysis_model: str | None = None  # set for objects inside an Analysis Model file


@dataclass
class Model:
    """All objects of a package or of a set of fragments."""

    objects: dict[str, Obj] = field(default_factory=dict)
    files: list[tuple[str, str, object]] = field(default_factory=list)  # (file, domain, data)
    fragments: bool = False
    invalid: set[str] = field(default_factory=set)  # objects with a wrong JSON type or a missing key

    _derived: dict[str, object] = field(default_factory=dict, repr=False)

    def derived(self, build):
        """The table build(self) makes from the objects, made once. collect() drops it when it adds objects."""
        if build.__name__ not in self._derived:
            self._derived[build.__name__] = build(self)
        return self._derived[build.__name__]

    def add_file(self, file: str, domain: str, data) -> None:
        self.files.append((file, domain, data))

    def of_type(self, *types: str) -> list[Obj]:
        """Objects of these types, without those in `invalid`: the rules cannot read them."""
        return [o for o in self.objects.values() if o.type in types and o.id not in self.invalid]


# ---------------------------------------------------------------------------
# Collecting objects


def table_rows(table: dict) -> list[dict]:
    """Rows of an Analysis Model table as objects; null entries are left out [G16]."""
    ids = table.get("id")
    if not isinstance(ids, list):
        return []
    rows = []
    for k in range(len(ids)):
        row = {}
        for col, values in table.items():
            if isinstance(values, list) and k < len(values) and values[k] is not None:
                row[col] = values[k]
        rows.append(row)
    return rows


def _iter_objects(data, file, domain):
    """Yield (path, dict, implied_type) for every object with an id."""
    for path, obj, implied in _walk_objects(data, domain):
        if isinstance(obj.get("id"), str):
            yield path, obj, implied


def _walk_objects(data, domain):
    if domain == "analysis" and isinstance(data, dict):
        am = data.get("analysis_model")
        if isinstance(am, dict):
            yield "/analysis_model", am, None
        for key, implied in (("analysis_nodes", "AnalysisNode"), ("analysis_elements", "AnalysisElement")):
            table = data.get(key)
            if isinstance(table, dict):
                for k, row in enumerate(table_rows(table)):
                    yield f"/{key}[{k}]", row, implied
        for key in ("analysis_couplings", "analysis_masses", "analysis_contacts", "loads"):
            items = data.get(key)
            for k, item in enumerate(items if isinstance(items, list) else []):
                if isinstance(item, dict):
                    yield f"/{key}/{k}", item, None
        return

    def walk(o, path):
        if isinstance(o, dict):
            if isinstance(o.get("id"), str) and isinstance(o.get("type"), str):
                yield path or "/", o, None
            for k, v in o.items():
                if k != "extensions":
                    yield from walk(v, f"{path}/{k}")
        elif isinstance(o, list):
            for i, v in enumerate(o):
                yield from walk(v, f"{path}/{i}")

    yield from walk(data, "")


def analysis_model_id(data) -> str | None:
    """The UUID of the Analysis Model of an analysis file, or None when the file does not hold one."""
    am = data.get("analysis_model") if isinstance(data, dict) else None
    am_id = am.get("id") if isinstance(am, dict) else None
    return am_id if isinstance(am_id, str) else None


def _mark_invalid(model: Model, report: Report) -> None:
    """Mark the objects that hold a value of a wrong type or miss a key, at any depth."""
    at = {(o.file, o.path): o.id for o in model.objects.values()}
    for file, path in report.schema_errors:
        while path:
            if (file, path) in at:
                model.invalid.add(at[file, path])
            path = path.rpartition("/")[0]


def collect(model: Model, report: Report) -> None:
    model._derived.clear()
    for file, domain, data in model.files:
        am_id = analysis_model_id(data) if domain == "analysis" else None
        for path, obj, implied in _iter_objects(data, file, domain):
            oid = obj.get("id")
            otype = implied or obj.get("type")
            if not isinstance(oid, str) or not isinstance(otype, str):
                continue
            rec = Obj(oid, otype, obj, file, path, domain, am_id if otype != "AnalysisModel" else None)
            if oid in model.objects:
                first = model.objects[oid]
                report.error(
                    "DUPLICATE_UUID",
                    f"UUID {oid} is used by {first.type} at {first.file} {first.path} "
                    f"and by {otype} at {file} {path}; a UUID MUST be unique in the package [O1]",
                    file=file,
                    path=path,
                    uuids=[oid],
                )
                continue
            model.objects[oid] = rec
    _mark_invalid(model, report)


# ---------------------------------------------------------------------------
# References


def _expected_types(key, parent, owner, domain, model):
    if key == "ref" and isinstance(parent, dict):
        kind = parent.get("kind")
        if kind == "list":
            return {"List"}
        if kind == "property":
            return PROPERTY_TYPES | {"Material", "Section"}
        return None
    if key == "value" and isinstance(parent, dict) and parent.get("kind") == "replace":
        return REPLACE_FIELD_TYPES.get(parent.get("field"))
    if key == "property" and owner is not None and owner.type == "AnalysisElement":
        kind = SHAPES.get(owner.data.get("shape"), (None, None))[1]
        return {KIND_PROPERTY[kind]} if kind else PROPERTY_TYPES
    if key == "source":
        if owner is not None and owner.type == "AnalysisContact":
            return {"Contact"}  # [K17]
        return None
    if key == "nodes" and owner is not None and owner.type == "Imperfection":
        return {"AnalysisNode"}  # kind offsets [calculations.md 7.2]
    if key == "elements" and owner is not None and owner.type == "Imperfection":
        return {"AnalysisElement"}  # kind bow with elements [R30]
    if key == "node" and owner is not None and owner.type in ("AnalysisTask", "AnalysisCase"):
        return {"AnalysisNode"}  # control node of path_following [R31]; a Case holds it in its snapshot [R19]
    if key == "target" and owner is not None and owner.type == "Task":
        return {"AnalysisTask"} if str(owner.data.get("kind")) in ANALYSIS_KINDS else None
    if domain == "analysis" and key in ANALYSIS_REF_TYPES:
        return ANALYSIS_REF_TYPES[key]
    return REF_TYPES.get(key)


def check_references(model: Model, report: Report, strict: bool) -> None:
    for file, domain, data in model.files:
        if domain == "manifest":
            continue
        for path, obj, implied in _iter_objects(data, file, domain):
            owner = model.objects.get(obj.get("id"))
            # Compare the location, not the identity: table_rows builds new row dicts on every call.
            if owner is None or (owner.file, owner.path) != (file, path):
                continue  # a duplicate UUID is checked nowhere
            for key, value in obj.items():
                if key in ("id", "extensions", "source_id"):
                    continue  # source_id is an identifier of the source (a Tekla GUID has the form of a UUID) [GM2]
                if implied is None and obj.get("type") == "Task" and key in ("settings", "last_run"):
                    continue  # of a program; last_run.created may name objects that are gone [W7]
                report.guard(
                    _check_value, model, report, strict, key, value, obj, owner, domain, f"{path}/{key}",
                    file=file, path=f"{path}/{key}", uuids=[owner.id],
                )


def _check_value(model, report, strict, key, value, parent, owner, domain, path):
    if isinstance(value, str):
        if UUID_RE.match(value):
            _check_ref(model, report, strict, key, value, parent, owner, domain, path)
    elif isinstance(value, list):
        for i, v in enumerate(value):
            # Items of a list take the key of the list (nodes, cases, geometry_source).
            _check_value(model, report, strict, key, v, parent, owner, domain, f"{path}/{i}")
    elif isinstance(value, dict):
        if isinstance(value.get("id"), str) and isinstance(value.get("type"), str):
            return  # a nested object is checked on its own
        for k, v in value.items():
            if k != "extensions":
                _check_value(model, report, strict, k, v, value, owner, domain, f"{path}/{k}")


def _check_ref(model, report, strict, key, value, parent, owner, domain, path):
    target = model.objects.get(value)
    expected = _expected_types(key, parent, owner, domain, model)
    if target is None:
        if key == "geometry_source":
            severity = WARNING  # [geometry.md 3]
        else:
            severity = ERROR if strict else WARNING
        note = "" if strict else " (fragments: the target may be in a file that was not given)"
        report.add(
            severity,
            "REF_UNRESOLVED",
            f"{owner.type} {owner.id} property '{key}' refers to {value}, which does not exist{note}",
            file=owner.file,
            path=path,
            uuids=[owner.id, value],
        )
        return
    if expected and target.type not in expected:
        report.error(
            "REF_WRONG_TYPE",
            f"{owner.type} {owner.id} property '{key}' refers to a {target.type}; "
            f"expected {' or '.join(sorted(expected))} [conventions.md 7]",
            file=owner.file,
            path=path,
            uuids=[owner.id, value],
        )


# ---------------------------------------------------------------------------
# Numbering [O2, O3, O14, O15, O16]


def check_numbers(model: Model, report: Report) -> None:
    seen: dict[tuple, Obj] = {}
    for o in model.objects.values():
        if not needs_number(o.type):
            continue
        number = o.data.get("number")
        if number is None:
            report.error(
                "NUMBER_MISSING", f"{o.type} {o.id} has no number [O14]", file=o.file, path=o.path, uuids=[o.id]
            )
            continue
        if not isinstance(number, int):
            continue  # reported by the schema
        if o.analysis_model:
            sequence = o.type
            key = (o.analysis_model, sequence, number)
        else:
            sequence = "Element" if o.type in ELEMENT_TYPES else "Workflow" if o.type in WORKFLOW_TYPES else o.type
            key = (None, sequence, number)
        if key in seen:
            other = seen[key]
            report.error(
                "NUMBER_DUPLICATE",
                f"{o.type} {o.id} and {other.type} {other.id} both have number {number} "
                f"in the {sequence} sequence [O3, O14]",
                file=o.file,
                path=o.path,
                uuids=[other.id, o.id],
            )
        else:
            seen[key] = o


# ---------------------------------------------------------------------------
# Contacts [contact.md]


def check_contacts(model: Model, report: Report) -> None:
    for c in model.of_type("Contact"):
        where = dict(file=c.file, path=c.path, uuids=[c.id])
        for role in ("slave", "master"):
            surface = c.data.get(role)
            if not isinstance(surface, dict):
                continue
            members = [model.objects.get(m) for m in surface.get("members") or []]
            types = {m.type for m in members if m is not None}
            known = None not in members
            if "side" in surface and "Shell" not in types and known:
                report.error("CONTACT_SIDE", f"'side' of the {role} surface needs a Shell among its members [K17]", **where)
            if "faces" in surface:
                if len(members) != 1 or members[0] is None or members[0].type != "Solid":
                    if known:
                        report.error(
                            "CONTACT_FACES", f"'faces' of the {role} surface needs exactly one Solid as member [K17]", **where
                        )
                else:
                    count = len(members[0].data.get("faces") or [])
                    for k in surface["faces"]:
                        if isinstance(k, int) and k > count:
                            report.error(
                                "CONTACT_FACES", f"the {role} surface names face {k}; the Solid has {count} faces [K17]", **where
                            )
            for ed in surface.get("edges") or []:
                shell = model.objects.get(ed.get("shell")) if isinstance(ed, dict) else None
                if shell is not None and shell.type == "Shell":
                    count = len((shell.data.get("outline") or {}).get("nodes") or [])
                    if isinstance(ed.get("edge"), int) and count and ed["edge"] > count:
                        report.error(
                            "CONTACT_EDGE",
                            f"the {role} surface names edge {ed['edge']}; the outline of the Shell has {count} edges [K18]",
                            **where,
                        )
            lines = bool(surface.get("edges")) or "Beam" in types
            for key in ("offset", "width"):
                if key in surface and not lines and known:
                    report.error(
                        "CONTACT_LINE_KEY", f"'{key}' of the {role} surface is for Beams and edges only [K18]", **where
                    )
    for c in model.of_type("AnalysisContact"):
        where = dict(file=c.file, path=c.path, uuids=[c.id])
        for role in ("slave", "master"):
            for i in (c.data.get(role) or {}).get("elements") or []:
                e = model.objects.get(i)
                kind = SHAPES.get(e.data.get("shape"), (None, None))[1] if e is not None else "shell"
                if kind not in ("shell", "solid", "beam"):
                    report.error(
                        "CONTACT_ELEMENT",
                        f"the {role} surface names a {e.data.get('shape')}; a contact surface is made of shell, solid "
                        "and beam elements [K17, K18]",
                        **where,
                    )
                    break


# ---------------------------------------------------------------------------
# Groups and Lists [core-objects.md 4, 5]


def check_lists(model: Model, report: Report) -> None:
    used_labels = {
        o.data["group"]
        for o in model.objects.values()
        if o.type in ELEMENT_TYPES and isinstance(o.data.get("group"), str)
    }
    prefixes = set()
    for label in used_labels:
        parts = label.split("_")
        for n in range(1, len(parts) + 1):
            prefixes.add("_".join(parts[:n]))

    lists = {o.id: o for o in model.of_type("List")}
    for lst in lists.values():
        for i, term in enumerate(lst.data.get("terms") or []):
            if term.get("kind") == "group":
                label = term.get("label")
                if label and label not in prefixes and not model.fragments:
                    report.warning(
                        "LIST_GROUP_EMPTY",
                        f"List {lst.id} term {i} refers to Group {label}, which no element uses",
                        file=lst.file,
                        path=f"{lst.path}/terms/{i}",
                        uuids=[lst.id],
                    )

    # Cycles between Lists are invalid [core-objects.md 5.2].
    graph = {
        lid: [t.get("ref") for t in (o.data.get("terms") or []) if t.get("kind") == "list" and t.get("ref") in lists]
        for lid, o in lists.items()
    }
    state: dict[str, int] = {}
    reported = set()

    def visit(node, stack):
        state[node] = 1
        stack.append(node)
        for nxt in graph[node]:
            if state.get(nxt) == 1:
                cycle = stack[stack.index(nxt):]
                key = frozenset(cycle)
                if key not in reported:
                    reported.add(key)
                    o = lists[nxt]
                    report.error(
                        "LIST_CYCLE",
                        "Lists refer to each other in a cycle: " + " -> ".join(cycle + [nxt]),
                        file=o.file,
                        path=o.path,
                        uuids=cycle,
                    )
            elif state.get(nxt) is None:
                visit(nxt, stack)
        stack.pop()
        state[node] = 2

    for lid in lists:
        if lid not in state:
            visit(lid, [])


# ---------------------------------------------------------------------------
# Analysis Model [analysis-model.md]


def check_analysis_tables(report: Report, schemas, file: str, data: dict) -> None:
    """Column lengths and row-by-row schema checks of the mesh tables [G16]."""
    for key, definition in (("analysis_nodes", "AnalysisNode"), ("analysis_elements", "AnalysisElement")):
        table = data.get(key)
        if not isinstance(table, dict) or not isinstance(table.get("id"), list):
            continue
        n = len(table["id"])
        known = set(schemas.docs["analysis-model"]["$defs"][f"{definition}Table"].get("properties", {}))
        for col, values in table.items():
            if isinstance(values, list) and len(values) != n:
                report.error(
                    "TABLE_COLUMN_LENGTH",
                    f"column '{col}' has {len(values)} entries, 'id' has {n} [analysis-model.md 1.1]",
                    file=file,
                    path=f"/{key}/{col}",
                )
            if col not in known:
                report.warning("UNKNOWN_KEY", f"unknown column '{col}' is kept", file=file, path=f"/{key}/{col}")
        errors = 0
        for k, row in enumerate(table_rows(table)):
            errors += schemas.check(report, row, "analysis-model", file, definition, f"/{key}[{k}]", limit=5)
            if errors >= 20:
                report.error("SCHEMA", f"stopped checking rows of {key} after 20 errors", file=file)
                break


def check_analysis_model(model: Model, report: Report) -> None:
    structural_numbers: dict[str, int] = {}
    max_node = max((o.data.get("number") or 0 for o in model.of_type("Node") if not o.analysis_model), default=0)
    max_elem = max(
        (o.data.get("number") or 0 for o in model.of_type(*ELEMENT_TYPES) if not o.analysis_model), default=0
    )
    for o in model.of_type("Node", *ELEMENT_TYPES):
        if o.data.get("number") is not None:
            structural_numbers[o.id] = o.data["number"]

    elements = model.of_type("AnalysisElement")
    per_source: dict[tuple, int] = {}
    for e in model.objects.values():  # also the elements in model.invalid, so that the count is right
        src = e.data.get("source")
        if e.type == "AnalysisElement" and isinstance(src, str):
            per_source[(e.analysis_model, src)] = per_source.get((e.analysis_model, src), 0) + 1

    for e in elements:
        d = e.data
        shape = d.get("shape")
        nodes = d.get("nodes") or []
        where = dict(file=e.file, path=e.path, uuids=[e.id])
        if shape not in SHAPES:
            continue  # reported by the schema
        count, kind = SHAPES[shape]
        if len(nodes) != count:
            report.error("SHAPE_NODE_COUNT", f"{shape} needs {count} nodes, has {len(nodes)} [AM3]", **where)
        if len(set(nodes)) != len(nodes):
            report.error("SHAPE_REPEATED_NODE", f"{shape} uses the same analysis node twice", **where)
        if shape == "spring2" and (("property" in d) == ("dofs" in d)):
            report.error("SPRING2_PROPERTY_DOFS", "a spring2 has exactly one of 'property' and 'dofs' [AM2]", **where)
        if shape != "spring2" and "dofs" in d:
            report.error("ANALYSIS_KEY_SHAPE", f"'dofs' is only for spring2, not {shape}", **where)
        if "factor" in d and shape not in ("spring2", "ground_spring1"):
            report.error("ANALYSIS_KEY_SHAPE", f"'factor' is only for spring2 and ground_spring1, not {shape}", **where)
        for key in ("positions", "releases_i", "releases_j", "cable"):
            if key in d and shape != "beam2":
                report.error("ANALYSIS_KEY_SHAPE", f"'{key}' is only for beam2, not {shape}", **where)
        if "thickness" in d:
            if kind != "shell":
                report.error("ANALYSIS_KEY_SHAPE", f"'thickness' is only for shell shapes, not {shape}", **where)
            elif len(d["thickness"]) != len(nodes):
                report.error(
                    "ANALYSIS_THICKNESS_LENGTH",
                    f"'thickness' has {len(d['thickness'])} values for {len(nodes)} nodes [AM9]",
                    **where,
                )
        if "material_angle" in d and kind != "shell":
            report.error("ANALYSIS_KEY_SHAPE", f"'material_angle' is only for shell shapes, not {shape} [AM14]", **where)
        if "material_axes" in d and kind != "solid":
            report.error("ANALYSIS_KEY_SHAPE", f"'material_axes' is only for solid shapes, not {shape} [AM14]", **where)
        _check_material_axes_from_source(model, report, d, kind, where)
        if kind != "beam" and kind != "spring" and "property" not in d:
            report.error("ANALYSIS_PROPERTY_MISSING", f"{shape} needs a 'property' [AM2]", **where)
        if kind in KIND_LOCAL_AXES:
            if "x_axis" not in d or "y_axis" not in d:
                report.error("AXES_MISSING", f"{shape} needs 'x_axis' and 'y_axis' [AM4]", **where)
            else:
                _check_axes(report, d["x_axis"], d["y_axis"], where)
        _check_element_number(model, report, e, per_source, max_elem, where)

    for n in model.of_type("AnalysisNode"):
        src = n.data.get("source")
        number = n.data.get("number")
        where = dict(file=n.file, path=n.path, uuids=[n.id])
        if number is None:
            continue
        if src in structural_numbers and number != structural_numbers[src]:
            report.add(
                WARNING if model.fragments else ERROR,
                "ANALYSIS_NUMBER",
                f"analysis node {number} comes from Node {structural_numbers[src]} and MUST take over its number [O16]",
                **where,
            )
        if not src and max_node and number <= max_node and not model.fragments:
            report.error(
                "ANALYSIS_NUMBER",
                f"analysis node {number} was created by meshing and needs a number above {max_node} [O16]",
                **where,
            )

    # Faces and edges of analysis elements named by Loads [AM19, H14].
    for load in model.objects.values():
        if not load.analysis_model or load.type not in ("SolidSurfaceLoad", "SolidEdgeLoad", "ShellEdgeLoad"):
            continue
        d = load.data
        where = dict(file=load.file, path=load.path, uuids=[load.id])
        el = model.objects.get(d.get("solid") or d.get("shell") or "")
        if el is None or el.type != "AnalysisElement":
            continue
        shape = el.data.get("shape")
        if load.type == "ShellEdgeLoad":
            corners = SHELL_CORNERS.get(shape)
            if corners and isinstance(d.get("edge"), int) and not 1 <= d["edge"] <= corners:
                report.error("ANALYSIS_EDGE_RANGE", f"edge {d['edge']} of a {shape} element, which has {corners} edges [H14]", **where)
            continue
        faces = SOLID_FACES.get(shape)
        face = d.get("face")
        if not faces or not isinstance(face, int):
            continue
        if not 1 <= face <= len(faces):
            report.error("ANALYSIS_FACE_RANGE", f"face {face} of a {shape} element, which has {len(faces)} faces [AM19]", **where)
            continue
        edge = d.get("edge")
        if load.type == "SolidEdgeLoad" and isinstance(edge, int) and not 1 <= edge <= len(faces[face - 1]):
            report.error(
                "ANALYSIS_EDGE_RANGE",
                f"edge {edge} of face {face} of a {shape} element, which has {len(faces[face - 1])} edges [AM19]",
                **where,
            )

    for c in model.of_type("AnalysisCoupling"):
        weights = [sn.get("weight", 0) for sn in c.data.get("source_nodes") or []]
        where = dict(file=c.file, path=c.path, uuids=[c.id])
        if len(weights) == 1 and abs(weights[0] - 1) > 1e-9:
            report.error("COUPLING_WEIGHTS", "one source node has weight 1 [AM10]", **where)
        elif len(weights) > 1 and abs(sum(weights) - 1) > 1e-9:
            report.error("COUPLING_WEIGHTS", f"the {len(weights)} weights add up to {sum(weights)}, not 1 [AM10, AM21]", **where)
        elif len(weights) > 2:
            _check_coupling_position(model, report, c.data, where)
        if "x_axis" in c.data and "y_axis" in c.data:
            _check_axes(report, c.data["x_axis"], c.data["y_axis"], where)


def _check_coupling_position(model, report, d, where):
    """With `equal` the weighted mean of the source nodes is the target node, or the coupling is not in equilibrium [AM21]."""
    if d.get("coupling") != "equal" or not any((d.get("dofs") or {}).get(k) == "coupled" for k in ("x", "y", "z")):
        return
    places = []
    for ref in [d.get("target_node"), *(sn.get("node") for sn in d["source_nodes"])]:
        node = model.objects.get(ref or "")
        position = node.data.get("position") if node else None
        if not isinstance(position, list) or len(position) != 3:
            return  # reported elsewhere
        places.append(position)
    mean = [sum(sn["weight"] * p[k] for sn, p in zip(d["source_nodes"], places[1:])) for k in range(3)]
    away = sum((mean[k] - places[0][k]) ** 2 for k in range(3)) ** 0.5
    if away > 1e-3:
        report.warning(
            "COUPLING_POSITION",
            f"the weighted mean of the source nodes is {away:.4f} m from the target node, so an equal coupling is not in equilibrium [AM21]",
            **where,
        )


def _check_material_axes_from_source(model, report, d, kind, where):
    """A shell or solid element whose source has material axes stores them itself [AM14]."""
    src = model.objects.get(d.get("source") or "")
    if src is None:
        return
    if kind == "shell" and src.type == "Shell" and src.data.get("material_angle") and "material_angle" not in d:
        report.warning(
            "MATERIAL_AXES_MISSING",
            f"the source Shell has material_angle {src.data['material_angle']}, the element has none; "
            f"a solver takes material axis 1 along x_axis [AM14]",
            **where,
        )
    if kind == "solid" and src.type == "Solid" and "material_axes" in src.data and "material_axes" not in d:
        report.warning(
            "MATERIAL_AXES_MISSING",
            "the source Solid has material_axes, the element has none; a solver takes the global axes [AM14]",
            **where,
        )


def _one_to_one_source(src: Obj) -> bool:
    """Whether a Structural Model element gives a single analysis element when it is not split."""
    if src.type in ("Beam", "Spring"):
        return True
    if src.type == "GroundSpring":
        return "node" in src.data  # a Ground Spring on a line or face gives one per node [N10]
    return False  # a Shell or Solid can be one element or a mesh; Constraints become couplings


def _check_element_number(model, report, e, per_source, max_elem, where):
    """Numbers of analysis elements [O16]. In fragments, the highest element number of the
    Structural Model is not known, so only the one-to-one rule is checked, as a warning."""
    src = model.objects.get(e.data.get("source") or "")
    number = e.data.get("number")
    if src is None or number is None or src.analysis_model or src.data.get("number") is None:
        return
    count = per_source.get((e.analysis_model, src.id), 0)
    if count == 1 and _one_to_one_source(src):
        if number != src.data["number"]:
            report.add(
                WARNING if model.fragments else ERROR,
                "ANALYSIS_NUMBER",
                f"analysis element {number} corresponds one-to-one to {src.type} {src.data['number']} "
                f"and MUST take over its number [O16]",
                **where,
            )
    elif count == 1 and src.type in ("Shell", "Solid") and (number > max_elem or model.fragments or number == src.data["number"]):
        # Many files number the single element of a Shell or Solid as a mesh: a warning, not an error.
        if number != src.data["number"]:
            report.warning(
                "ANALYSIS_NUMBER",
                f"analysis element {number} is the only one of {src.type} {src.data['number']} and takes over its number [O16]",
                **where,
            )
    elif number <= max_elem and not model.fragments:
        report.error(
            "ANALYSIS_NUMBER",
            f"analysis element {number} is one of the elements generated from {src.type} "
            f"{src.data['number']} and needs a number above {max_elem} [O16]",
            **where,
        )


def _check_axes(report, x, y, where, tol=1e-6):
    try:
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
    except (TypeError, ValueError):
        return
    if x.shape != (3,) or y.shape != (3,):
        return
    if abs(np.linalg.norm(x) - 1) > tol or abs(np.linalg.norm(y) - 1) > tol:
        report.error("AXES_NOT_UNIT", "x_axis and y_axis MUST be unit vectors within 1e-6 [AM4]", **where)
    if abs(float(x @ y)) > tol:
        report.error("AXES_NOT_PERPENDICULAR", "x_axis and y_axis MUST be perpendicular within 1e-6 [AM4]", **where)
