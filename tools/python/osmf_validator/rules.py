"""Specification rules on single objects that a JSON Schema cannot express."""

from __future__ import annotations

import json

import numpy as np

from .findings import Report
from . import model as m
from .model import ELEMENT_TYPES, Model

ISOTROPIC_KEYS = ("elastic_modulus", "poisson_ratio", "shear_modulus", "thermal_expansion")


def _positive_definite(m: np.ndarray) -> bool:
    if not np.all(np.isfinite(m)):
        return False
    sym = (m + m.T) / 2
    try:
        np.linalg.cholesky(sym)
    except np.linalg.LinAlgError:
        return False
    return True


def orthotropic_compliance(o: dict) -> np.ndarray:
    """Compliance matrix of an orthotropic Material [materials-sections.md 2.2.1]."""
    e1, e2, e3 = o["e_1"], o["e_2"], o["e_3"]
    n12, n13, n23 = o["nu_12"], o["nu_13"], o["nu_23"]
    s = np.zeros((6, 6))
    s[0, 0], s[1, 1], s[2, 2] = 1 / e1, 1 / e2, 1 / e3
    s[0, 1] = s[1, 0] = -n12 / e1
    s[0, 2] = s[2, 0] = -n13 / e1
    s[1, 2] = s[2, 1] = -n23 / e2
    s[3, 3], s[4, 4], s[5, 5] = 1 / o["g_23"], 1 / o["g_13"], 1 / o["g_12"]
    return s


def check_materials(model: Model, report: Report) -> None:
    for m in model.of_type("Material"):
        props = m.data.get("properties") or {}
        orth = props.get("orthotropic")
        if not isinstance(orth, dict):
            continue
        where = dict(file=m.file, path=f"{m.path}/properties/orthotropic", uuids=[m.id])
        present = [k for k in ISOTROPIC_KEYS if k in props]
        if present:
            report.error(
                "ORTHOTROPIC_ISOTROPIC_KEYS",
                f"an orthotropic Material MUST NOT have {', '.join(present)} [M17]",
                **where,
            )
        try:
            s = orthotropic_compliance(orth)
        except (KeyError, TypeError, ZeroDivisionError):
            continue  # missing or zero constants are reported by the schema
        if not _positive_definite(s):
            report.error(
                "ORTHOTROPIC_NOT_POSITIVE_DEFINITE",
                "the compliance matrix of the orthotropic constants is not positive definite [M17]",
                **where,
            )


def _matrix(value, n):
    a = np.asarray(value, dtype=float)
    return a if a.shape == (n, n) else None


def check_plate_stiffness(model: Model, report: Report) -> None:
    for p in model.of_type("ShellProperty"):
        st = p.data.get("stiffness")
        if not isinstance(st, dict):
            continue
        where = dict(file=p.file, path=f"{p.path}/stiffness", uuids=[p.id])
        try:
            a = _matrix(st.get("membrane"), 3)
            d = _matrix(st.get("bending"), 3)
            b = _matrix(st.get("coupling", np.zeros((3, 3))), 3)
            s = _matrix(st["shear"], 2) if "shear" in st else None
        except (TypeError, ValueError):
            continue
        if a is None or d is None or b is None:
            continue  # reported by the schema
        for name, m in (("membrane", a), ("bending", d), ("coupling", b), ("shear", s)):
            if m is None:
                continue
            scale = max(np.abs(m).max(), 1e-300)
            if np.abs(m - m.T).max() > 1e-6 * scale:
                report.error(
                    "PLATE_STIFFNESS_NOT_SYMMETRIC",
                    f"the {name} matrix is not symmetric within a relative 1e-6 [H15]",
                    **where,
                )
        full = np.block([[a, b], [b.T, d]])
        if not _positive_definite(full) or (s is not None and not _positive_definite(s)):
            report.error(
                "PLATE_STIFFNESS_NOT_POSITIVE_DEFINITE",
                "the plate stiffness is not positive definite [H15]",
                **where,
            )
        if p.data.get("alignment", "centre") != "centre":
            report.warning(
                "PLATE_STIFFNESS_ALIGNMENT",
                "alignment has no effect with a stiffness [H15]",
                **where,
            )


def is_plain_combination(model: Model, comb_id: str, _path=frozenset()) -> bool:
    """A Combination without ranges, either, Scaled Modes or response spectrum Cases [P15].

    _path holds only the Combinations from the root to this one, so a shared term
    reached by two branches is not mistaken for a cycle.
    """
    if comb_id in _path:
        return False
    path = _path | {comb_id}
    comb = model.objects.get(comb_id)
    if comb is None:
        return False

    def term_plain(t) -> bool:
        if not isinstance(t, dict):
            return False
        if "either" in t or "scaled_modes" in t:
            return False
        if isinstance(t.get("factor"), list):
            return False
        if "all" in t:
            return all(term_plain(x) for x in t["all"])
        if "combination" in t:
            return is_plain_combination(model, t["combination"], path)
        if "case" in t:
            case = model.objects.get(t["case"])
            if case is not None and _case_kind(model, case) == "response_spectrum":
                return False
        return True

    return all(term_plain(t) for t in comb.data.get("terms") or [])


def _snapshot_kind(case) -> str | None:
    return ((case.data.get("snapshot") or {}).get("analysis_type") or {}).get("kind")


def _case_kind(model: Model, case) -> str | None:
    kind = _snapshot_kind(case)
    if kind:
        return kind
    task = model.derived(_tasks_by_case).get(case.id)
    return (task.data.get("analysis_type") or {}).get("kind") if task else None


def _tasks_by_case(model: Model) -> dict:
    """The first Task that lists a Case in `cases`."""
    table: dict = {}
    for task in model.of_type("AnalysisTask"):
        for case_id in task.data.get("cases") or []:
            table.setdefault(case_id, task)
    return table


def _tasks_by_any_case(model: Model) -> dict:
    """The first Task that has a Case in `cases` or in a stage."""
    table: dict = {}
    for task in model.of_type("AnalysisTask"):
        for case_id in [*(task.data.get("cases") or []), *(s.get("case") for s in _stages(task))]:
            table.setdefault(case_id, task)
    return table


def case_kind(model: Model, case_id: str) -> str | None:
    case = model.objects.get(case_id)
    return _case_kind(model, case) if case else None


def used_extension_namespaces(data) -> set[str]:
    found: set[str] = set()

    def walk(o):
        if isinstance(o, dict):
            ext = o.get("extensions")
            if isinstance(ext, dict):
                found.update(ext)
            elif isinstance(ext, list):  # the extensions column of an Analysis Model table
                for item in ext:
                    if isinstance(item, dict):
                        found.update(item)
            for v in o.values():
                walk(v)
        elif isinstance(o, list):
            for v in o:
                walk(v)

    walk(data)
    return found


def _gravity(model: Model) -> np.ndarray:
    for p in model.of_type("Project"):
        g = p.data.get("gravity")
        if isinstance(g, list) and len(g) == 3:
            return np.asarray(g, dtype=float)
    return np.array([0.0, 0.0, -9.81])


def _task_of_case(model: Model, case_id: str):
    return model.derived(_tasks_by_any_case).get(case_id)


DOF_LOAD = {"x": "fx", "y": "fy", "z": "fz", "xx": "mx", "yy": "my", "zz": "mz"}


def check_global_restraints(model: Model, report: Report) -> None:
    """Loads on globally restrained DOFs have no effect [AM11]."""
    for am in model.of_type("AnalysisModel"):
        gr = am.data.get("global_restraints") or {}
        fixed = [DOF_LOAD[d] for d, v in gr.items() if v == "fixed" and d in DOF_LOAD]
        if not fixed:
            continue
        for load in model.of_type("NodeLoad"):
            if load.analysis_model != am.id:
                continue
            values = load.data.get("values") or {}
            hit = [c for c in fixed if values.get(c, 0) not in (0, 0.0)]
            if hit:
                report.warning(
                    "LOAD_ON_GLOBAL_RESTRAINT",
                    f"NodeLoad {load.id} has {', '.join(hit)} on a DOF that the Analysis Model restrains "
                    f"globally; it has no effect [AM11]",
                    file=load.file, path=load.path, uuids=[load.id, am.id],
                )


def check_imperfections(model: Model, report: Report) -> None:
    """Rules of [calculations.md 7] that the schema cannot express [R28, R29]."""
    users: dict[str, list] = {}
    for task in model.of_type("AnalysisTask"):
        for iid in task.data.get("imperfections") or []:
            users.setdefault(iid, []).append(task)
        init = task.data.get("initial_case")
        if init:
            other = _task_of_case(model, init)
            if other is not None and set(other.data.get("imperfections") or []) != set(task.data.get("imperfections") or []):
                report.error(
                    "IMPERFECTION_INITIAL_CASE",
                    f"AnalysisTask {task.id} has other imperfections than the Task of its initial Case [R28]",
                    file=task.file, path=task.path, uuids=[task.id, other.id],
                )
    g = _gravity(model)
    gn = np.linalg.norm(g)
    for imp in model.of_type("Imperfection"):
        d = imp.data
        where = dict(file=imp.file, path=imp.path, uuids=[imp.id])
        kind = d.get("kind")
        if kind == "sway":
            v = np.asarray(d.get("direction") or [0, 0, 0], dtype=float)
            if abs(np.linalg.norm(v) - 1) > 1e-6:
                report.error("IMPERFECTION_DIRECTION", f"Imperfection {imp.id}: direction is not a unit vector [R29]", **where)
            elif gn > 0 and abs(float(v @ g) / gn) > 1e-6:
                report.error("IMPERFECTION_DIRECTION", f"Imperfection {imp.id}: sway direction is not perpendicular to gravity [R29]", **where)
        elif kind == "shape":
            case_id = d.get("case")
            ctask = _task_of_case(model, case_id) if case_id else None
            kind_c = case_kind(model, case_id) if case_id else None
            has_sub = kind_c in ("modal", "linear_buckling")
            if kind_c is not None and has_sub != ("sub_index" in d):
                report.error(
                    "IMPERFECTION_SUB_INDEX",
                    f"Imperfection {imp.id}: sub_index is {'required' if has_sub else 'not allowed'} for a {kind_c} Case [R29]",
                    **where,
                )
            if has_sub and ctask is not None and "sub_index" in d:
                modes = (ctask.data.get("analysis_type") or {}).get("modes")
                if isinstance(modes, int) and d["sub_index"] > modes:
                    report.error("IMPERFECTION_SUB_INDEX", f"Imperfection {imp.id}: sub_index {d['sub_index']} is above the {modes} modes of the Case [R29]", **where)
            for task in users.get(imp.id, []):
                if ctask is not None and ctask.data.get("analysis_model") != task.data.get("analysis_model"):
                    report.error("IMPERFECTION_MODEL", f"Imperfection {imp.id}: its Case is on another Analysis Model than Task {task.id} [R29]", **where)
                if case_id in (task.data.get("cases") or []):
                    report.error("IMPERFECTION_CYCLE", f"Imperfection {imp.id}: its Case is a Case of Task {task.id} itself [R29]", **where)
        elif kind == "bow" and "list" in d and not model.fragments:
            members = resolve_list(model, d["list"])
            other = [m for m in members if model.objects[m].type != "Beam"]
            if other:
                report.warning(
                    "IMPERFECTION_LIST_MEMBER",
                    f"Imperfection {imp.id}: {len(other)} member(s) of its List are not Beams and get no bow [R29, O8]",
                    file=imp.file, path=imp.path, uuids=[imp.id] + other[:10],
                )
            if not members or len(other) == len(members):
                report.warning(
                    "IMPERFECTION_LIST_MEMBER",
                    f"Imperfection {imp.id}: its List holds no Beams, so the bow has no effect [R29]",
                    **where,
                )
        elif kind == "bow" and "elements" in d:
            am = d.get("analysis_model")
            prev = None
            for eid in d.get("elements") or []:
                o = model.objects.get(eid)
                if o is None or o.type != "AnalysisElement":
                    continue
                if o.analysis_model != am or o.data.get("shape") != "beam2":
                    report.error("IMPERFECTION_CHAIN", f"Imperfection {imp.id}: element {eid} is not a beam2 of Analysis Model {am} [R30]", **where)
                    break
                nodes = set(o.data.get("nodes") or [])
                if prev is not None and not (prev & nodes):
                    report.error("IMPERFECTION_CHAIN", f"Imperfection {imp.id}: element {eid} does not share a node with the element before it [R30]", **where)
                    break
                prev = nodes
            for task in users.get(imp.id, []):
                if task.data.get("analysis_model") != am:
                    report.error("IMPERFECTION_MODEL", f"Imperfection {imp.id} is on another Analysis Model than Task {task.id} [R30]", **where)
        elif kind == "offsets":
            nodes, offs = d.get("nodes") or [], d.get("offsets") or []
            if len(nodes) != len(offs):
                report.error("IMPERFECTION_OFFSETS", f"Imperfection {imp.id}: {len(nodes)} nodes but {len(offs)} offsets [R29]", **where)
            am = d.get("analysis_model")
            for n in nodes:
                o = model.objects.get(n)
                if o is not None and o.type == "AnalysisNode" and o.analysis_model != am:
                    report.error("IMPERFECTION_MODEL", f"Imperfection {imp.id}: node {n} is not in Analysis Model {am} [R29]", **where)
                    break
            for task in users.get(imp.id, []):
                if task.data.get("analysis_model") != am:
                    report.error("IMPERFECTION_MODEL", f"Imperfection {imp.id} is on another Analysis Model than Task {task.id} [R29]", **where)


def _definitions_used(model: Model, obj) -> set[str]:
    """The Property of an element and the Material and Sections of that Property [O18]."""
    out = set()
    for key, value in obj.data.items():
        if key.endswith("property") and isinstance(value, str):
            out.add(value)
            prop = model.objects.get(value)
            if prop is not None:
                for k in ("material", "section", "section_i", "section_j"):
                    if isinstance(prop.data.get(k), str):
                        out.add(prop.data[k])
    return out


def resolve_list(model: Model, list_id: str, _seen=None) -> list[str]:
    """Members of a List as UUIDs of objects in the package [core-objects.md 5.2].

    Unknown references are left out; cycles are reported by check_lists.
    """
    seen = set() if _seen is None else _seen
    lst = model.objects.get(list_id)
    if lst is None or lst.type != "List" or list_id in seen:
        return []
    seen.add(list_id)
    include, exclude = set(), set()
    elements = [o for o in model.objects.values() if o.type in ELEMENT_TYPES]
    for term in lst.data.get("terms") or []:
        kind, ref = term.get("kind"), term.get("ref")
        if kind == "object":
            found = {ref} if ref in model.objects else set()
        elif kind == "group":
            label = term.get("label") or ""
            subs = term.get("include_subgroups", True)
            found = {o.id for o in elements
                     if o.data.get("group") == label or (subs and str(o.data.get("group", "")).startswith(label + "_"))}
        elif kind == "property":
            found = {o.id for o in elements if ref in _definitions_used(model, o)}
        elif kind == "list":
            found = set(resolve_list(model, ref, seen))
        else:
            found = set()
        (exclude if term.get("mode") == "exclude" else include).update(found)
    seen.discard(list_id)
    return sorted(include - exclude)


def check_shear_areas(model: Model, report: Report) -> None:
    """A Section without shear areas under a Beam of element type `beam` gives one warning [M12].

    Only `explicit` and `library` Sections: for the other definitions the
    application computes the shear areas.
    """
    users: dict[str, int] = {}
    for prop in model.of_type("BeamProperty"):
        if prop.data.get("element_type") != "beam":
            continue
        count = sum(1 for b in model.of_type("Beam") if b.data.get("beam_property") == prop.id)
        count += sum(1 for e in model.of_type("AnalysisElement")
                     if e.data.get("property") == prop.id and not e.data.get("source"))
        if not count:
            continue
        for key in ("section_i", "section_j"):
            sid = prop.data.get(key)
            if isinstance(sid, str) and (key == "section_i" or sid != prop.data.get("section_i")):
                users[sid] = users.get(sid, 0) + count
    for sid, count in sorted(users.items()):
        sec = model.objects.get(sid)
        if sec is None or sec.data.get("definition") not in ("explicit", "library"):
            continue
        props = sec.data.get("properties") or {}
        mods = sec.data.get("modifiers") or {}
        missing = [k for k in ("shear_area_y", "shear_area_z")
                   if k not in props and "value" not in (mods.get(k) or {})]  # [M18]
        if missing:
            report.warning(
                "SECTION_NO_SHEAR_AREA",
                f"Section {sid} has no {' and '.join(missing)}: {count} element(s) with element type 'beam' "
                f"get no shear deformation in that direction [M12]",
                file=sec.file, path=sec.path, uuids=[sid],
            )


# ---------------------------------------------------------------------------
# Structural States on analysis objects [T11]

ANALYSIS_DELTA_TARGETS = {
    "add": {"AnalysisElement", "AnalysisCoupling"},
    "remove": {"AnalysisElement", "AnalysisCoupling"},
    "replace": {"AnalysisElement"},
    "change_support": {"AnalysisNode"},
    "change_cable": {"AnalysisElement"},
}
ANALYSIS_OBJECT_TYPES = {"AnalysisElement", "AnalysisCoupling", "AnalysisNode"}


def _state_chain(model: Model, state_id: str) -> list:
    chain, seen = [], set()
    while state_id and state_id not in seen:
        seen.add(state_id)
        st = model.objects.get(state_id)
        if st is None or st.type != "StructuralState":
            break
        chain.append(st)
        state_id = st.data.get("parent")
    return chain


def check_states(model: Model, report: Report) -> None:
    """Deltas on analysis objects, without a Structural Model [T11]."""
    states = model.of_type("StructuralState")
    if not states:
        return
    analysis_deltas = structural_deltas = 0
    for st in states:
        for i, delta in enumerate(st.data.get("deltas") or []):
            if not isinstance(delta, dict):
                continue
            kind, field = delta.get("kind"), delta.get("field")
            target = model.objects.get(delta.get("object"))
            where = dict(file=st.file, path=f"{st.path}/deltas/{i}", uuids=[st.id])
            if target is None:
                continue  # reported as an unresolved reference
            if target.type in ANALYSIS_OBJECT_TYPES:
                analysis_deltas += 1
                allowed = ANALYSIS_DELTA_TARGETS.get(kind, set())
                if target.type not in allowed:
                    report.error(
                        "STATE_DELTA_TYPE",
                        f"a '{kind}' delta cannot act on an {target.type} [T11]",
                        **where,
                    )
                elif kind == "replace":
                    if field != "property":
                        report.error(
                            "STATE_DELTA_FIELD",
                            f"a replace on an analysis element has field 'property', not '{field}' [T11]",
                            **where,
                        )
                    else:
                        kind_ = m.SHAPES.get(target.data.get("shape"), (None, None))[1]
                        value = model.objects.get(delta.get("value"))
                        expected = m.KIND_PROPERTY.get(kind_)
                        if value is not None and expected and value.type != expected:
                            report.error(
                                "STATE_DELTA_FIELD",
                                f"a {target.data.get('shape')} element needs a {expected}, not a {value.type} [T11]",
                                **where,
                            )
            else:
                if field == "property":
                    report.error(
                        "STATE_DELTA_FIELD",
                        f"field 'property' is only for an analysis element, not a {target.type} [T11]",
                        **where,
                    )
                if target.type in m.ELEMENT_TYPES or target.type == "Node":
                    structural_deltas += 1
    if analysis_deltas and structural_deltas:
        report.error(
            "STATE_MIXED",
            f"{structural_deltas} deltas act on Structural Model elements or Nodes and {analysis_deltas} on "
            f"analysis objects; a package uses one or the other [T11]",
        )
    if not analysis_deltas:
        return
    state_model: dict[str, set] = {}
    for st in states:
        ams = set()
        for s_ in _state_chain(model, st.id):
            for delta in s_.data.get("deltas") or []:
                target = model.objects.get(delta.get("object")) if isinstance(delta, dict) else None
                if target is not None and target.type in ANALYSIS_OBJECT_TYPES and target.analysis_model:
                    ams.add(target.analysis_model)
        state_model[st.id] = ams
        if len(ams) > 1:
            report.error(
                "STATE_ANALYSIS_MODEL",
                f"State {st.data.get('number')} and its ancestors act on {len(ams)} Analysis Models; one is allowed [T11]",
                file=st.file, path=st.path, uuids=[st.id, *sorted(ams)],
            )
    for task in model.of_type("AnalysisTask"):
        am = task.data.get("analysis_model")
        at = task.data.get("analysis_type") or {}
        used = [task.data.get("structural_state")] + [
            s_.get("state") for s_ in at.get("stages") or [] if isinstance(s_, dict)
        ]
        for sid in used:
            ams = state_model.get(sid) if sid else None
            if ams and len(ams) == 1 and am not in ams:
                report.error(
                    "STATE_ANALYSIS_MODEL",
                    f"Task {task.data.get('number')} uses a State with deltas on another Analysis Model [T11]",
                    file=task.file, path=task.path, uuids=[task.id, sid],
                )


# ---------------------------------------------------------------------------
# Combinations and Envelopes over Analysis Models [R17]


def _case_analysis_model(model: Model, case_id: str):
    case = model.objects.get(case_id)
    if case is None:
        return None
    am = (case.data.get("snapshot") or {}).get("analysis_model")
    if am:
        return am
    task = _task_of_case(model, case_id)
    return task.data.get("analysis_model") if task else None


def _analysis_models(model: Model, ref: dict, _seen=None) -> list[set]:
    """The Analysis Models of the terms or members of a Combination or Envelope, one set per term."""
    _seen = _seen if _seen is not None else set()
    out: list[set] = []
    for t in ref:
        if not isinstance(t, dict):
            continue
        if "case" in t:
            am = _case_analysis_model(model, t["case"])
            out.append({am} if am else set())
        elif "scaled_modes" in t:
            sm = model.objects.get(t["scaled_modes"])
            am = _case_analysis_model(model, sm.data.get("case")) if sm else None
            out.append({am} if am else set())
        elif "either" in t or "all" in t:
            for sub in _analysis_models(model, t.get("either") or t.get("all") or [], _seen):
                out.append(sub)
        else:
            oid = t.get("combination") or t.get("envelope")
            if not oid or oid in _seen:
                continue
            _seen.add(oid)
            o = model.objects.get(oid)
            if o is None:
                continue
            union = set()
            for sub in _analysis_models(model, o.data.get("terms") or o.data.get("members") or [], _seen):
                union |= sub
            out.append(union)
    return out


def check_combination_models(model: Model, report: Report) -> None:
    """Terms or members on different Analysis Models give a warning [R17].

    A Combination is computed only for entities with a result in every term,
    so when the Analysis Models share no entity it has no result at all.
    """
    entities: dict[str, set] = {}
    for o in model.objects.values():
        if o.analysis_model and o.type in ANALYSIS_OBJECT_TYPES:
            entities.setdefault(o.analysis_model, set()).add(o.id)
    for o in model.of_type("Combination", "Envelope"):
        refs = o.data.get("terms") if o.type == "Combination" else o.data.get("members")
        per_term = _analysis_models(model, refs or [], {o.id})
        ams = set().union(*per_term) if per_term else set()
        if len(ams) < 2:
            continue
        where = dict(file=o.file, path=o.path, uuids=[o.id, *sorted(ams)])
        report.warning(
            "COMBINATION_ANALYSIS_MODELS",
            f"{o.type} {o.data.get('number')} combines Cases of {len(ams)} Analysis Models; "
            f"results are matched by entity UUID [R17]",
            **where,
        )
        if o.type == "Combination":
            common = None
            for term in per_term:
                ids = set().union(*(entities.get(a, set()) for a in term)) if term else None
                if ids is None:
                    continue
                common = ids if common is None else common & ids
            if common is not None and not common:
                report.warning(
                    "COMBINATION_NO_COMMON_ENTITY",
                    f"Combination {o.data.get('number')}: no entity has a result in every term, "
                    f"so it has no result at all [R17]",
                    **where,
                )


# ---------------------------------------------------------------------------
# Path following [R31]

CONTROL_DOF = {"ux": "x", "uy": "y", "uz": "z", "rx": "xx", "ry": "yy", "rz": "zz"}


def check_path_following(model: Model, report: Report) -> None:
    """The control node is in the Task's Analysis Model and its control DOF is free [R31]."""
    for task in model.of_type("AnalysisTask"):
        pf = (task.data.get("analysis_type") or {}).get("path_following")
        if not isinstance(pf, dict) or "node" not in pf:
            continue
        node = model.objects.get(pf["node"])
        if node is None or node.type != "AnalysisNode":
            continue  # reported by the reference check
        where = dict(file=task.file, path=f"{task.path}/analysis_type/path_following", uuids=[task.id, node.id])
        if node.analysis_model != task.data.get("analysis_model"):
            report.error(
                "PATH_CONTROL_NODE",
                "the control node is not in the Analysis Model of the Task [R31]",
                **where,
            )
            continue
        dof = CONTROL_DOF.get(pf.get("dof"))
        am = model.objects.get(node.analysis_model)
        restraints = (am.data.get("global_restraints") or {}) if am else {}
        support = node.data.get("support") or {}
        if dof and (restraints.get(dof) == "fixed" or support.get(dof) == "fixed"):
            report.error(
                "PATH_CONTROL_DOF_FIXED",
                f"the control DOF {pf.get('dof')} is fixed at the control node and cannot be controlled [R31]",
                **where,
            )


# ---------------------------------------------------------------------------
# Section lines [M21]


def check_section_lines(model: Model, report: Report) -> None:
    for sec in model.of_type("Section"):
        for i, line in enumerate((sec.data.get("geometry") or {}).get("lines") or []):
            a, b = line.get("start"), line.get("end")
            if isinstance(a, list) and isinstance(b, list) and len(a) == len(b) == 2:
                if float(np.hypot(b[0] - a[0], b[1] - a[1])) < 1e-9:
                    report.error(
                        "SECTION_LINE_LENGTH",
                        "a line of a geometry Section has zero length [M21]",
                        file=sec.file, path=f"{sec.path}/geometry/lines/{i}", uuids=[sec.id],
                    )


# ---------------------------------------------------------------------------
# Reinforcement of a Section [M27]


def check_reinforcement(model: Model, report: Report) -> None:
    for sec in model.of_type("Section"):
        r = sec.data.get("reinforcement")
        if not isinstance(r, dict):
            continue
        where = dict(file=sec.file, path=f"{sec.path}/reinforcement", uuids=[sec.id])
        if sec.data.get("definition") not in ("parametric", "geometry"):
            report.error(
                "REINFORCEMENT_SHAPE",
                "a Section with reinforcement is parametric or geometry: an explicit or library Section has no outline to place the bars in [M27]",
                **where,
            )
        steel = model.objects.get(r.get("material")) if isinstance(r.get("material"), str) else None
        if steel is not None and steel.type == "Material":
            category = (steel.data.get("general") or {}).get("category")
            if category != "reinforcement":
                report.warning(
                    "REINFORCEMENT_MATERIAL",
                    f"the Material of the reinforcement has the category {category}, not reinforcement [M27]",
                    **where,
                )
        kind = (sec.data.get("shape") or {}).get("kind") if sec.data.get("definition") == "parametric" else None
        for i, layer in enumerate(r.get("layers") or []):
            if isinstance(layer, dict) and layer.get("side") == "perimeter" and kind is not None and kind != "circle":
                report.error(
                    "REINFORCEMENT_PERIMETER",
                    f"a layer around the perimeter needs a round Section, not a {kind} [M27]",
                    file=sec.file, path=f"{sec.path}/reinforcement/layers/{i}", uuids=[sec.id],
                )


def shell_layers(r: dict) -> list[dict]:
    """The layers of a Shell reinforcement with the distance of their axis to their face (shells-solids.md §4.4)."""
    out = []
    links = float((r.get("links") or {}).get("diameter") or 0)
    for face in ("top", "bottom"):
        level = float(r.get(f"cover_{face}") or 0) + links
        reach, angle = level, None
        for i, layer in enumerate(r.get("layers") or []):
            if layer.get("face") != face:
                continue
            a, d = float(layer.get("angle") or 0), float(layer["diameter"])
            turn = None if angle is None else abs((a - angle + 90) % 180 - 90)
            if turn is not None and turn > 1e-6:
                level, reach = reach, 0.0
            axis = float(layer.get("axis_distance") or level + d / 2)
            reach, angle = max(reach, axis + d / 2), a
            out.append({"index": i, "face": face, "angle": a, "diameter": d, "axis": axis})
    return out


def check_shell_reinforcement(model: Model, report: Report) -> None:
    for kind in ("ShellProperty", "Shell"):
        for obj in model.of_type(kind):
            prop = obj if kind == "ShellProperty" else model.objects.get(obj.data.get("shell_property"))
            field = kind == "Shell" and bool(obj.data.get("thickness_field"))
            r = obj.data.get("reinforcement")
            own = isinstance(r, dict)
            if not own and field and prop is not None:
                r = prop.data.get("reinforcement")  # that of its Shell Property, in the thickness of this Shell
            if not isinstance(r, dict):
                continue
            where = dict(file=obj.file, path=f"{obj.path}/reinforcement", uuids=[obj.id])
            steel = model.objects.get(r.get("material")) if own and isinstance(r.get("material"), str) else None
            if steel is not None and steel.type == "Material":
                category = (steel.data.get("general") or {}).get("category")
                if category != "reinforcement":
                    report.warning(
                        "REINFORCEMENT_MATERIAL",
                        f"the Material of the reinforcement has the category {category}, not reinforcement [H16]",
                        **where,
                    )
            thickness = prop.data.get("thickness") if prop is not None else None
            if field:
                thickness = _least_thickness(model, obj)
            if not isinstance(thickness, (int, float)):
                continue
            try:
                layers = shell_layers(r)
            except (KeyError, TypeError, ValueError, AttributeError):
                continue  # the schema reports it
            for layer in layers:
                if layer["axis"] + layer["diameter"] / 2 > thickness + 1e-9:
                    report.error(
                        "REINFORCEMENT_THICKNESS",
                        f"a layer at the {layer['face']} lies {layer['axis']:.4g} m from its face, outside the thickness of {thickness:.4g} m [H16]",
                        file=obj.file, path=f"{obj.path}/reinforcement/layers/{layer['index']}" if own else obj.path, uuids=[obj.id],
                    )


def _least_thickness(model: Model, shell):
    """The smallest thickness of a Thickness Field at the corner Nodes of the outline; None when it cannot be found."""
    try:
        field = shell.data["thickness_field"]
        p = np.array([f["point"] for f in field], float)
        t = np.array([f["thickness"] for f in field], float)
        a, b = p[1] - p[0], p[2] - p[0]
        nodes = np.array([model.objects[n].data["position"] for n in shell.data["outline"]["nodes"]], float)
        uv, *_ = np.linalg.lstsq(np.stack([a, b], axis=1), (nodes - p[0]).T, rcond=None)
        return float((t[0] + uv[0] * (t[1] - t[0]) + uv[1] * (t[2] - t[0])).min())
    except (KeyError, TypeError, ValueError, IndexError):
        return None


# ---------------------------------------------------------------------------
# Cables [B28, B29, AM16, T12]


def _is_cable_property(model: Model, pid) -> bool:
    prop = model.objects.get(pid) if isinstance(pid, str) else None
    return prop is not None and prop.type == "BeamProperty" and prop.data.get("element_type") == "cable"


def _is_cable(model: Model, obj) -> bool:
    if obj is None:
        return False
    if obj.type == "Beam":
        return _is_cable_property(model, obj.data.get("beam_property"))
    if obj.type == "AnalysisElement":
        return obj.data.get("shape") == "beam2" and _is_cable_property(model, obj.data.get("property"))
    return False


def check_cables(model: Model, report: Report) -> None:
    for prop in model.of_type("BeamProperty"):
        if prop.data.get("element_type") != "cable":
            continue
        d = prop.data
        ignored = [k for k in ("releases_i", "releases_j") if d.get(k)]
        ignored += [k for k in ("offset_i", "offset_j") if d.get(k) not in (None, [0, 0])]
        if d.get("section_j") not in (None, d.get("section_i")):
            ignored.append("section_j")
        if d.get("rotation"):
            ignored.append("rotation")
        if ignored:
            report.warning(
                "CABLE_IGNORED",
                f"{', '.join(ignored)} on a cable Beam Property is ignored [B28]",
                file=prop.file, path=prop.path, uuids=[prop.id],
            )
    split: dict[str, int] = {}
    for e in model.of_type("AnalysisElement"):
        d = e.data
        where = dict(file=e.file, path=e.path, uuids=[e.id])
        cable = _is_cable(model, e)
        if "cable" in d and d.get("shape") == "beam2" and not cable:
            report.error("CABLE_NOT_CABLE", "'cable' is only for a beam2 with a cable Beam Property [AM16]", **where)
        if cable and d.get("source"):
            split[d["source"]] = split.get(d["source"], 0) + 1
    for b in model.of_type("Beam"):
        where = dict(file=b.file, path=b.path, uuids=[b.id])
        cable = _is_cable(model, b)
        if "cable" in b.data and not cable:
            report.warning("CABLE_NOT_CABLE", "'cable' on a Beam that is not a cable is ignored [B29]", **where)
        if not cable:
            continue
        if "arc_point" in b.data:
            report.error("CABLE_ARC", "a cable is straight; it has no 'arc_point' [B28]", **where)
        if split.get(b.id, 0) > 1:
            report.error("CABLE_SPLIT", f"a cable is one beam2, not {split[b.id]} [AM16]", **where)
    for load in model.of_type("BeamPointLoad", "BeamLineLoad"):
        beam = model.objects.get(load.data.get("beam"))
        if not _is_cable(model, beam):
            continue
        d = load.data
        ok = load.type == "BeamLineLoad"
        if ok:
            vs, ve = d.get("values_start") or {}, d.get("values_end")
            full = d.get("start", 0) == 0 and (
                "end" not in d or d.get("positions", "relative") == "absolute" or d["end"] == 1)
            ok = full and (ve is None or ve == vs) and not any(vs.get(k) for k in ("mx", "my", "mz"))
        if not ok:
            report.warning(
                "CABLE_LOAD",
                "a cable carries only uniform Beam Line Loads with forces over its full length; this Load is ignored [B28]",
                file=load.file, path=load.path, uuids=[load.id],
            )
    for st in model.of_type("StructuralState"):
        for i, delta in enumerate(st.data.get("deltas") or []):
            if not isinstance(delta, dict) or delta.get("kind") != "change_cable":
                continue
            target = model.objects.get(delta.get("object"))
            if target is not None and not _is_cable(model, target):
                report.error(
                    "STATE_DELTA_TYPE",
                    f"a 'change_cable' delta acts on a cable, not on this {target.type} [T12]",
                    file=st.file, path=f"{st.path}/deltas/{i}", uuids=[st.id],
                )


# ---------------------------------------------------------------------------
# Influence and traffic [TR2, TR4, TR8]


def _case_users(data, key="case"):
    """All Case UUIDs referenced under `key` in nested terms or members."""
    if isinstance(data, dict):
        for k, v in data.items():
            if k == key and isinstance(v, str):
                yield v
            else:
                yield from _case_users(v, key)
    elif isinstance(data, list):
        for v in data:
            yield from _case_users(v, key)


def check_traffic(model: Model, report: Report) -> None:
    kind_of_case: dict[str, str] = {}
    plane_of_task: dict[str, object] = {}
    for task in model.of_type("AnalysisTask"):
        at = task.data.get("analysis_type") or {}
        kind = at.get("kind")
        for c in task.data.get("cases") or []:
            kind_of_case[c] = kind
        if kind not in ("influence", "traffic"):
            continue
        where = dict(file=task.file, path=f"{task.path}/analysis_type", uuids=[task.id])
        cases = task.data.get("cases") or []
        if len(cases) != 1:
            report.error("TRAFFIC_ONE_CASE", f"an '{kind}' Task has exactly one Case, not {len(cases)} [TR2, TR8]", **where)
        for c in cases:
            case = model.objects.get(c)
            if case is not None and case.data.get("loads"):
                report.warning("TRAFFIC_CASE_LOADS", f"the loads of the Case of an '{kind}' Task are ignored [TR2, TR8]",
                               file=case.file, path=case.path, uuids=[case.id])
        if kind == "influence":
            plane_of_task[task.id] = at.get("load_plane")
            if task.data.get("initial_case"):
                report.error("INFLUENCE_INITIAL_CASE", "an 'influence' Task has no initial_case [TR2]", **where)
            d = at.get("direction")
            if isinstance(d, list) and len(d) == 3 and abs(sum(x * x for x in d) ** 0.5 - 1) > 1e-6:
                report.error("INFLUENCE_DIRECTION", "direction is not a unit vector within 1e-6 [TR2]", **where)
        else:
            planes = {(model.objects.get(c).data.get("load_plane") if model.objects.get(c) else None)
                      for c in at.get("carriageways") or []}
            planes.discard(None)
            if len(planes) > 1:
                report.error("TRAFFIC_LOAD_PLANE", "the Carriageways of a 'traffic' Task are on different Load Planes [TR8]", **where)
            ic = at.get("influence_case")
            if ic:
                src = next((t for t in model.of_type("AnalysisTask") if ic in (t.data.get("cases") or [])), None)
                sat = (src.data.get("analysis_type") or {}) if src else {}
                if src is not None and (sat.get("kind") != "influence" or (planes and sat.get("load_plane") not in planes)):
                    report.error("TRAFFIC_INFLUENCE_CASE",
                                 "influence_case is not a Case of an 'influence' Task on the same Load Plane [TR8]", **where)
    for cw in model.of_type("Carriageway"):
        width = cw.data.get("width") or 0
        spans = []
        for i, lane in enumerate(cw.data.get("lanes") or []):
            o, w = lane.get("offset", 0), lane.get("width", 0)
            where = dict(file=cw.file, path=f"{cw.path}/lanes/{i}", uuids=[cw.id])
            if abs(o) + w / 2 > width / 2 + 1e-9:
                report.error("LANE_OUTSIDE", "the lane does not lie within the Carriageway [TR4]", **where)
            for j, (a, b) in enumerate(spans):
                if o - w / 2 < b - 1e-9 and o + w / 2 > a + 1e-9:
                    report.error("LANE_OVERLAP", f"the lane overlaps lane {j} [TR4]", **where)
            spans.append((o - w / 2, o + w / 2))
    for obj in model.of_type("Combination", "Envelope"):
        for c in _case_users(obj.data.get("terms") if obj.type == "Combination" else obj.data.get("members")):
            if kind_of_case.get(c) == "influence":
                report.error("INFLUENCE_IN_COMBINATION",
                             f"an 'influence' Case cannot be in a {obj.type} [TR3]", file=obj.file, path=obj.path, uuids=[obj.id, c])


def _cycles(graph: dict[str, list[str]]) -> list[list[str]]:
    """The cycles of a directed graph, each once, as the nodes along it."""
    done: set[str] = set()
    found = []
    for start in graph:
        if start in done:
            continue
        path, place = [start], {start: 0}
        todo = [iter(graph[start])]
        while todo:
            nxt = next(todo[-1], None)
            if nxt is None:
                todo.pop()
                last = path.pop()
                del place[last]
                done.add(last)
            elif nxt in place:
                found.append(path[place[nxt]:])
            elif nxt in graph and nxt not in done:
                place[nxt] = len(path)
                path.append(nxt)
                todo.append(iter(graph[nxt]))
    return found


def _factor_ranges(terms):
    """All [f_min, f_max] in nested terms of a Combination."""
    for t in terms if isinstance(terms, list) else []:
        if isinstance(t, dict):
            if isinstance(t.get("factor"), list):
                yield t["factor"]
            yield from _factor_ranges(t.get("either"))
            yield from _factor_ranges(t.get("all"))


def _stages(task) -> list[dict]:
    return (task.data.get("analysis_type") or {}).get("stages") or []


def check_tasks(model: Model, report: Report) -> None:
    """Cases, Tasks, initial Cases and stages [calculations.md 1, 2, 3.5]."""
    for case in model.of_type("AnalysisCase"):
        seen = set()
        for i, load in enumerate(case.data.get("loads") or []):
            lc = load.get("loadcase")
            if lc in seen:
                report.error("CASE_LOADCASE_TWICE", f"Loadcase {lc} occurs twice in Analysis Case {case.id} [R10]",
                             file=case.file, path=f"{case.path}/loads/{i}", uuids=[case.id, lc])
            seen.add(lc)

    task_of: dict[str, object] = {}
    initial: dict[str, str] = {}
    tasks = model.of_type("AnalysisTask")
    for task in tasks:
        stage_cases = [s.get("case") for s in _stages(task)]
        for k, cid in enumerate(stage_cases):
            if cid in stage_cases[:k]:
                report.error("STAGE_CASE_TWICE", f"Case {cid} occurs in two stages of Task {task.id} [R12]",
                             file=task.file, path=f"{task.path}/analysis_type/stages/{k}", uuids=[task.id, cid])
        for cid in dict.fromkeys([*(task.data.get("cases") or []), *stage_cases]):
            if cid in task_of:
                report.error("CASE_IN_TWO_TASKS", f"Case {cid} is a Case of Task {task_of[cid].id} and of Task {task.id} [R3]",
                             file=task.file, path=task.path, uuids=[cid, task_of[cid].id, task.id])
            else:
                task_of[cid] = task
            if task.data.get("initial_case"):
                initial.setdefault(cid, task.data["initial_case"])
        states = [s.get("state") for s in _stages(task)]
        for k in range(1, len(states)):
            chain = _state_chain(model, states[k])
            if not chain or chain[-1].data.get("parent"):
                continue  # an unresolved parent or a cycle, reported on its own
            if states[k - 1] in model.objects and states[k - 1] not in [s.id for s in chain[1:]]:
                report.error("STAGE_STATE_ORDER",
                             f"stage {k + 1} of Task {task.id}: its State is not a descendant of the State of the stage before it [R12]",
                             file=task.file, path=f"{task.path}/analysis_type/stages/{k}", uuids=[task.id, states[k], states[k - 1]])
    for cycle in _cycles({c: [i] for c, i in initial.items()}):
        task = task_of[cycle[0]]
        report.error("INITIAL_CASE_CYCLE", "the initial Cases form a cycle: " + " -> ".join(cycle + cycle[:1]) + " [R14]",
                     file=task.file, path=task.path, uuids=cycle)


def check_combinations(model: Model, report: Report) -> None:
    """Terms of a Combination [calculations.md 4.1]."""
    combs = {c.id: c for c in model.of_type("Combination")}
    for c in combs.values():
        where = dict(file=c.file, path=c.path)
        terms = c.data.get("terms") or []
        for lo, hi in _factor_ranges(terms):
            if lo > hi:
                report.error("COMBINATION_RANGE", f"Combination {c.id}: in the range [{lo}, {hi}] f_min is above f_max [R15]",
                             uuids=[c.id], **where)
        for cid in dict.fromkeys(_case_users(terms)):
            kind = case_kind(model, cid)
            if kind in ("modal", "linear_buckling"):
                report.error("COMBINATION_SUB_RESULTS",
                             f"Combination {c.id}: a {kind} Case has sub-results and cannot be a term [R24]", uuids=[c.id, cid], **where)
    for cycle in _cycles({i: list(_case_users(c.data.get("terms"), "combination")) for i, c in combs.items()}):
        c = combs[cycle[0]]
        report.error("COMBINATION_CYCLE", "a Combination refers to itself: " + " -> ".join(cycle + cycle[:1]) + " [R15]",
                     file=c.file, path=c.path, uuids=cycle)
    envelopes = {e.id: e for e in model.of_type("Envelope")}
    for cycle in _cycles({i: list(_case_users(e.data.get("members"), "envelope")) for i, e in envelopes.items()}):
        e = envelopes[cycle[0]]
        report.error("ENVELOPE_CYCLE", "an Envelope refers to itself: " + " -> ".join(cycle + cycle[:1]) + " [R5]",
                     file=e.file, path=e.path, uuids=cycle)


def check_state_tree(model: Model, report: Report) -> None:
    states = {s.id: s for s in model.of_type("StructuralState")}
    for cycle in _cycles({i: [s.data["parent"]] if s.data.get("parent") else [] for i, s in states.items()}):
        s = states[cycle[0]]
        report.error("STATE_CYCLE", "the parents of Structural States form a cycle: " + " -> ".join(cycle + cycle[:1]) + " [T2]",
                     file=s.file, path=s.path, uuids=cycle)


def check_beams(model: Model, report: Report) -> None:
    """End Nodes and taper [beams.md 1, 3.4]."""
    for beam in model.of_type("Beam"):
        i, j = beam.data.get("node_i"), beam.data.get("node_j")
        where = dict(file=beam.file, path=beam.path, uuids=[beam.id])
        if i is None or j is None:
            continue  # a fragment may show a Beam without its Nodes
        if i == j:
            report.error("BEAM_NODES", f"Beam {beam.id} has the same Node at both ends [beams.md 1]", **where)
            continue
        ends = [model.objects.get(n) for n in (i, j)]
        if all(n is not None and n.type == "Node" and n.id not in model.invalid for n in ends):
            a, b = (np.asarray(n.data["position"], dtype=float) for n in ends)
            if np.linalg.norm(b - a) <= 1e-6:
                report.error("BEAM_NODES", f"the end Nodes of Beam {beam.id} coincide within 1e-6 m [beams.md 1]", **where)
    for prop in model.of_type("BeamProperty"):
        ends = [model.objects.get(prop.data.get(k)) for k in ("section_i", "section_j")]
        if any(s is None or s.type != "Section" or s.id in model.invalid for s in ends):
            continue
        forms = [(s.data.get("definition"), (s.data.get("shape") or {}).get("kind")) for s in ends]
        if forms[0] != forms[1]:
            text = [" ".join(v for v in f if v) for f in forms]
            report.error("TAPER_SECTIONS",
                         f"BeamProperty {prop.id} tapers from a Section '{text[0]}' to a Section '{text[1]}'; both need the same "
                         "definition and shape [B13]", file=prop.file, path=prop.path, uuids=[prop.id, *(s.id for s in ends)])


def check_constraint_targets(model: Model, report: Report) -> None:
    """The same DOF of the same target in two Constraints [C7].

    Compared are Constraints with the same target (a Node, a Beam or a Shell edge). When their axes may differ, two DOFs
    are only certainly the same when one Constraint holds all three translations, or all three rotations."""
    by_target: dict[tuple, list] = {}
    for c in model.of_type("Constraint"):
        if c.data.get("inactive"):
            continue
        dofs = {
            d for d, v in c.data["dofs"].items()
            if v in ("coupled", "fixed") or isinstance(v, dict) and v.get("behaviour") == "fixed"
        }
        line = c.data["topology"]
        if c.data["coordinate_system"] == "global":
            axes = "global"
        elif line == "point_to_line":
            axes = "target"
        else:
            axes = json.dumps(c.data["source"], sort_keys=True)
        target = c.data["target"]
        key = tuple(target.get(k) for k in ("node", "beam", "shell", "edge"))
        for other, held, other_axes in by_target.get(key, []):
            both = held & dofs if axes == other_axes else set()
            for group in ({"x", "y", "z"}, {"xx", "yy", "zz"}):
                if group <= dofs:
                    both |= held & group
                if group <= held:
                    both |= dofs & group
            if both:
                report.error("CONSTRAINT_TARGET_TWICE",
                             f"Constraints {other.id} and {c.id} both have {', '.join(sorted(both))} of the same target [C7]",
                             file=c.file, path=c.path, uuids=[other.id, c.id])
        by_target.setdefault(key, []).append((c, dofs, axes))


def _station_range(alignment) -> tuple[float, float]:
    first = alignment.data.get("start_station") or 0.0
    return first, first + sum(s["length"] for s in alignment.data["segments"])


def check_alignments(model: Model, report: Report) -> None:
    """The height profile of an Alignment, and the Carriageways along one [geometry.md 5, traffic.md 2]."""
    tol = 1e-6
    for a in model.of_type("Alignment"):
        where = dict(file=a.file, path=f"{a.path}/profile", uuids=[a.id])
        points = a.data["profile"]
        first, last = _station_range(a)
        stations = [p["station"] for p in points]
        halves = [(p.get("curve_length") or 0.0) / 2 for p in points]
        if halves[0] or halves[-1]:
            report.error("ALIGNMENT_PROFILE", "the first and the last Profile Point have no curve_length [GM5]", **where)
        if len(points) == 1:
            continue
        if any(b <= a_ for a_, b in zip(stations, stations[1:])):
            report.error("ALIGNMENT_PROFILE", "the stations of the profile do not increase [GM5]", **where)
            continue
        if stations[0] > first + tol or stations[-1] < last - tol:
            report.error("ALIGNMENT_PROFILE",
                         f"the profile runs from station {stations[0]:g} to {stations[-1]:g}, the axis from {first:g} to {last:g} [GM5]", **where)
        for k in range(1, len(points)):
            if stations[k - 1] + halves[k - 1] > stations[k] - halves[k] + tol:
                report.error("ALIGNMENT_PROFILE",
                             f"the roundings at stations {stations[k - 1]:g} and {stations[k]:g} do not fit between them [GM5]", **where)
    for cw in model.of_type("Carriageway"):
        part = cw.data.get("alignment")
        a = model.objects.get(part["alignment"]) if part else None
        if part is None:
            continue
        where = dict(file=cw.file, path=f"{cw.path}/alignment", uuids=[cw.id, part["alignment"]])
        if part["from"] == part["to"]:
            report.error("CARRIAGEWAY_STATIONS", "'from' and 'to' are the same station [TR11]", **where)
        if a is None or a.type != "Alignment" or a.id in model.invalid:
            continue
        first, last = _station_range(a)
        for key in ("from", "to"):
            if not first - tol <= part[key] <= last + tol:
                report.error("CARRIAGEWAY_STATIONS",
                             f"'{key}' is station {part[key]:g}; the Alignment runs from {first:g} to {last:g} [TR11]", **where)


RULES = (
    check_materials,
    check_plate_stiffness,
    check_global_restraints,
    check_imperfections,
    check_shear_areas,
    check_states,
    check_combination_models,
    check_section_lines,
    check_reinforcement,
    check_shell_reinforcement,
    check_path_following,
    check_cables,
    check_traffic,
    check_tasks,
    check_combinations,
    check_state_tree,
    check_beams,
    check_constraint_targets,
    check_alignments,
)


def run(model: Model, report: Report) -> None:
    for rule in RULES:
        report.guard(rule, model, report)
