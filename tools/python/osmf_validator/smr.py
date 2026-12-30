"""Checks of an .smr result file (HDF5), see specification/results.md.

Where results.md does not fix a name or a layout, this module makes an
assumption and says so in the docstring of the check (marked ASSUMPTION).
"""

from __future__ import annotations

import json

import numpy as np

from .findings import Report
from .model import UUID_RE, Model
from .rules import _task_of_case, is_plain_combination

try:  # h5py is optional: without it .smr files are skipped with a warning
    import h5py
except ImportError:  # pragma: no cover
    h5py = None

# results.md section 4
QUANTITIES = {
    "node_displacement": ("ux uy uz rx ry rz", "node"),
    "node_reaction": ("fx fy fz mx my mz", "node"),
    "beam_force": ("n vy vz mt my mz", "beam_position"),
    "beam_corner_stress": ("c1 c2 c3 c4", "beam_position"),  # only of extremes [P35]
    "beam_section": ("sx ex epl", "beam_position"),
    "spring_force": ("fx fy fz mx my mz", "element"),
    "spring_deformation": ("dx dy dz rx ry rz", "element"),
    "shell_force": ("nx ny nxy mx my mxy qx qy", "element"),
    "shell_stress": ("sx sy txy s1 s2 von_mises", "element"),
    "solid_stress": ("sx sy sz txy tyz tzx s1 s2 s3 von_mises tmax", "element"),
    "solid_strain": ("ex ey ez gxy gyz gzx", "element"),
    "coupling_force": ("fx fy fz mx my mz", "node"),  # on the target node of a coupling [P25]
    "contact_force": ("fn ft1 ft2 pressure opening", "node"),  # slave nodes of a Contact [K17]
    "cable_geometry": ("sag length", "element"),  # cable elements only [P29]
}
COORDINATE_SYSTEMS = {"global", "element_local", "element_deformed", "node_local"}
LOCATION_TYPES = {"node", "element_node", "element_centroid", "beam_position", "evaluation_point"}

# results.md §1 [P28]
ROOT_ATTRIBUTES = ("format_version", "project", "file", "generator", "created")
CASE_ATTRIBUTES = {"label", "task", "analysis_model", "structural_state", "analysis_type",
                   "completion", "load_factor", "max_load_factor", "springs_nonlinear"}
# traffic.md 1.1: an influence Case group [TR3]
INFLUENCE_ATTRIBUTES = {"unit_load", "direction"}
# results.md 2: how far a static Case came [P26]
COMPLETIONS = {"complete", "limit_point", "incomplete", "not_converged"}
QUANTITY_ATTRIBUTES = {"components", "units", "coordinate_system", "location_type", "entities"}
# results.md 2.1: the attribute each analysis type with sub-results requires [P22]
SUB_RESULT_ATTRIBUTES = {"linear_buckling": "load_factor", "modal": "frequency"}


def _check_unknown_attributes(obj, known, report, name):
    """Attributes the spec does not list are kept, ignored and reported [P23]."""
    for attr in sorted(set(obj.attrs) - set(known)):
        report.warning("SMR_UNKNOWN_ATTRIBUTE", f"unknown attribute '{attr}' is ignored [P23]", file=name, path=obj.name)


def _text(v) -> str:
    if isinstance(v, bytes):
        return v.decode("utf-8")
    if isinstance(v, np.ndarray) and v.shape == ():
        return _text(v[()])
    return str(v)


def _texts(v) -> list[str]:
    if isinstance(v, (str, bytes)):
        return _text(v).split()
    return [_text(x) for x in np.asarray(v).ravel()]


def check_smr(
    path,
    report: Report,
    name: str,
    model: Model | None = None,
    manifest_cases: list[str] | None = None,
    supported_major: int = 0,
) -> None:
    if h5py is None:
        report.warning("SMR_SKIPPED", "h5py is not installed; .smr checks skipped", file=name)
        return
    try:
        f = h5py.File(path, "r")
    except OSError as exc:
        report.error("SMR_UNREADABLE", f"not a readable HDF5 file: {exc}", file=name)
        return
    with f:
        _check_root(f, report, name, model, supported_major)
        entities = _check_entities(f, report, name, model)
        stored = set()
        for case_id, grp in (f.get("cases") or {}).items():
            stored.add(case_id)
            _check_case(case_id, grp, report, name, model, entities)
        for env_id, grp in (f.get("envelopes") or {}).items():
            stored.add(env_id)
            _check_envelope(env_id, grp, report, name, model, entities)
        if manifest_cases is not None:
            for cid in sorted(set(manifest_cases) - stored):
                report.error(
                    "SMR_CASE_MISSING",
                    f"the manifest lists {cid} in this file, but the file has no group for it [G12]",
                    file=name,
                    uuids=[cid],
                )
            for cid in sorted(stored - set(manifest_cases)):
                report.warning(
                    "SMR_CASE_UNLISTED",
                    f"the file holds {cid}, which the manifest does not list for it [G12]",
                    file=name,
                    uuids=[cid],
                )


def _check_root(f, report, name, model, supported_major):
    _check_unknown_attributes(f, ROOT_ATTRIBUTES, report, name)
    missing = [a for a in ROOT_ATTRIBUTES if a not in f.attrs]
    if missing:
        report.warning(
            "SMR_ROOT_ATTRIBUTES",
            f"root attribute(s) missing: {', '.join(missing)} [G4]",
            file=name,
            path="/",
        )
    if "format_version" in f.attrs:
        version = _text(f.attrs["format_version"])
        try:
            major = int(version.split(".")[0])
        except ValueError:
            report.error("SMR_VERSION", f"format_version '{version}' is not SemVer [G8]", file=name)
        else:
            if major > supported_major:
                report.error(
                    "VERSION_UNSUPPORTED",
                    f"format_version {version} has a higher major version than {supported_major} [G8]",
                    file=name,
                )
    if model is not None and "project" in f.attrs:
        project = _text(f.attrs["project"])
        projects = model.of_type("Project")
        if projects and projects[0].id != project:
            report.error(
                "SMR_PROJECT",
                f"root attribute project {project} is not the project {projects[0].id}",
                file=name,
                uuids=[project],
            )


def _check_entities(f, report, name, model) -> dict[str, list[str]]:
    """entities/<UUID> is a dataset of 36-character text [P28]; a group holding one dataset is also read."""
    out: dict[str, list[str]] = {}
    grp = f.get("entities")
    if grp is None:
        if "cases" in f or "envelopes" in f:
            report.error("SMR_ENTITIES_MISSING", "the file has no entities/ group [G4]", file=name)
        return out
    for am_id, item in grp.items():
        if isinstance(item, h5py.Group):
            datasets = [v for v in item.values() if isinstance(v, h5py.Dataset)]
            if len(datasets) != 1:
                report.error(
                    "SMR_ENTITIES_LAYOUT",
                    "entities/<UUID> holds no single dataset of UUIDs",
                    file=name,
                    path=item.name,
                )
                continue
            item = datasets[0]
        ids = [_text(x) for x in item[()].ravel()]
        bad = [x for x in ids if not UUID_RE.match(x)]
        if bad:
            report.error(
                "SMR_ENTITIES_UUID",
                f"{len(bad)} entity entries are not lowercase UUIDs, e.g. '{bad[0]}' [P2]",
                file=name,
                path=item.name,
            )
        if len(set(ids)) != len(ids):
            report.error("SMR_ENTITIES_DUPLICATE", "the entity list holds a UUID twice", file=name, path=item.name)
        if model is not None and not model.fragments:
            missing = [x for x in ids if x not in model.objects]
            if am_id not in model.objects:
                report.error(
                    "SMR_ENTITIES_MODEL",
                    f"entities/{am_id} names no Analysis Model of the package",
                    file=name,
                    uuids=[am_id],
                )
            elif missing:
                report.error(
                    "SMR_ENTITY_UNRESOLVED",
                    f"{len(missing)} entities are not in Analysis Model {am_id}, e.g. {missing[0]} [P2]",
                    file=name,
                    path=item.name,
                    uuids=missing[:5],
                )
        out[am_id] = ids
    return out


def _check_dataset_storage(ds, report, name, integer=False):
    """Chunked, shuffle + gzip, float32/float64 or int32 [P14]."""
    if ds.chunks is None:
        report.warning("SMR_NOT_CHUNKED", "dataset is not chunked [P14]", file=name, path=ds.name)
    if not ds.shuffle or ds.compression != "gzip":
        report.warning(
            "SMR_FILTERS",
            f"dataset does not use shuffle + gzip (shuffle={ds.shuffle}, compression={ds.compression}) [P14]",
            file=name,
            path=ds.name,
        )
    if integer:
        if ds.dtype != np.int32:
            report.error("SMR_DTYPE", f"'{ds.name.rsplit('/', 1)[-1]}' is {ds.dtype}, not a 32-bit integer [P14]", file=name, path=ds.name)
    elif ds.dtype not in (np.float32, np.float64):
        report.error("SMR_DTYPE", f"values are {ds.dtype}, not float32 or float64 [P14]", file=name, path=ds.name)


def _quantity_groups(grp):
    """Yield (sub_index, quantity name, group) under a Case or Envelope group [R6]."""
    for key, item in grp.items():
        if not isinstance(item, h5py.Group):
            continue
        if key.isdigit():
            for qname, qgrp in item.items():
                if isinstance(qgrp, h5py.Group):
                    yield key, qname, qgrp
        else:
            yield None, key, item


def _check_quantity(qname, q, report, name, entities, envelope=False, lead=False):
    known = QUANTITIES.get(qname)
    if known is None:
        report.warning("SMR_UNKNOWN_QUANTITY", f"unknown quantity '{qname}' is kept", file=name, path=q.name)
    values = q.get("values")
    if not isinstance(values, h5py.Dataset):
        report.error("SMR_VALUES_MISSING", "quantity group has no 'values' dataset [G4]", file=name, path=q.name)
        return None
    _check_dataset_storage(values, report, name)
    _check_unknown_attributes(q, QUANTITY_ATTRIBUTES, report, name)
    for attr in ("components", "coordinate_system", "location_type", "entities"):
        if attr not in q.attrs:
            report.error("SMR_ATTRIBUTE_MISSING", f"attribute '{attr}' is missing [P2]", file=name, path=q.name)
    components = _texts(q.attrs["components"]) if "components" in q.attrs else None
    if known and components is not None and components != known[0].split():
        report.error(
            "SMR_COMPONENTS",
            f"components are {' '.join(components)}, expected {known[0]} [P9]",
            file=name,
            path=q.name,
        )
    if "coordinate_system" in q.attrs and _text(q.attrs["coordinate_system"]) not in COORDINATE_SYSTEMS:
        report.error("SMR_ATTRIBUTE_VALUE", "unknown coordinate_system", file=name, path=q.name)
    if "location_type" in q.attrs and _text(q.attrs["location_type"]) not in LOCATION_TYPES:
        report.error("SMR_ATTRIBUTE_VALUE", "unknown location_type", file=name, path=q.name)
    if "units" in q.attrs and components is not None and len(_texts(q.attrs["units"])) != len(components):
        report.warning("SMR_UNITS", "attribute 'units' does not have one unit per component", file=name, path=q.name)

    shape = values.shape[1:] if lead else values.shape   # lead: a load-point axis first [TR3]
    n_comp = len(components) if components is not None else None
    comp_axis = -2 if envelope else -1
    if envelope and (len(shape) < 3 or shape[-1] != 2):
        report.error("SMR_SHAPE", f"Envelope values {shape} do not end in max/min (2) [R5]", file=name, path=values.name)
    elif n_comp is not None and len(shape) >= 2 and shape[comp_axis] != n_comp:
        report.error(
            "SMR_SHAPE",
            f"values have {shape[comp_axis]} components on the component axis, attribute lists {n_comp}",
            file=name,
            path=values.name,
        )
    ent = _text(q.attrs["entities"]) if "entities" in q.attrs else None
    if ent is not None and ent not in entities:
        report.error("SMR_ENTITIES_REF", f"attribute entities {ent} has no entity list", file=name, path=q.name)
    index = q.get("entity_index")
    if index is not None:
        _check_entity_index(index, shape, entities.get(ent) if ent else None, report, name)
    elif ent is not None and ent in entities and shape and shape[0] > len(entities[ent]):
        report.error(
            "SMR_SHAPE",
            f"values have {shape[0]} entity rows, the entity list has {len(entities[ent])}",
            file=name,
            path=values.name,
        )
    pos = q.get("positions")
    if isinstance(pos, h5py.Dataset):
        _check_dataset_storage(pos, report, name)
        if q.attrs.get("location_type") is not None and _text(q.attrs["location_type"]) == "beam_position" and pos.ndim == 1:
            p = pos[()]
            if p.size and (np.nanmin(p) < 0 or np.nanmax(p) > 1):
                report.error("SMR_POSITIONS", "Beam positions are outside 0 to 1 [P3]", file=name, path=pos.name)
    data = values[()] if values.size <= 5_000_000 else None
    if data is not None and data.dtype.kind == "f" and np.isinf(data).any():
        report.error("SMR_INFINITE", "values hold infinity [conventions.md 5]", file=name, path=values.name)
    if data is not None and data.dtype.kind == "f" and np.isnan(data).any():
        report.warning("SMR_NAN", "values hold NaN: entities without a value [P11]", file=name, path=values.name)
    return values


def _check_entity_index(index, shape, entity_list, report, name):
    """Optional entity_index: one valid, unique position in the entity list per row [P19]."""
    if not isinstance(index, h5py.Dataset) or index.ndim != 1 or index.dtype.kind not in "iu":
        report.error("SMR_ENTITY_INDEX", "entity_index is not a one-dimensional integer dataset [P19]", file=name,
                     path=getattr(index, "name", None))
        return
    _check_dataset_storage(index, report, name, integer=True)
    if shape and index.shape[0] != shape[0]:
        report.error("SMR_ENTITY_INDEX", f"entity_index has {index.shape[0]} entries, values has {shape[0]} rows [P19]",
                     file=name, path=index.name)
    idx = index[()]
    if idx.size and (idx.min() < 0 or (entity_list is not None and idx.max() >= len(entity_list))):
        report.error("SMR_ENTITY_INDEX", "entity_index points outside the entity list [P19]", file=name, path=index.name)
    if len(np.unique(idx)) != idx.size:
        report.error("SMR_ENTITY_INDEX", "entity_index holds an entity twice [P19]", file=name, path=index.name)


def _check_case(case_id, grp, report, name, model, entities):
    where = dict(file=name, path=grp.name, uuids=[case_id])
    if not UUID_RE.match(case_id):
        report.error("SMR_GROUP_NAME", f"cases/{case_id} is not a UUID", **where)
    # ASSUMPTION: State 0 has no UUID, so a Case in State 0 has no structural_state attribute.
    for attr in ("label", "task", "analysis_model", "analysis_type"):
        if attr not in grp.attrs:
            report.error("SMR_ATTRIBUTE_MISSING", f"Case attribute '{attr}' is missing [G4]", **where)
    analysis_type = _text(grp.attrs["analysis_type"]) if "analysis_type" in grp.attrs else None
    _check_unknown_attributes(grp, CASE_ATTRIBUTES | (INFLUENCE_ATTRIBUTES if analysis_type == "influence" else set()),
                              report, name)
    _check_completion(case_id, grp, analysis_type, report, name, model)
    for key, sub in grp.items():
        if isinstance(sub, h5py.Group) and key.isdigit():
            _check_sub_result(sub, analysis_type, report, name)
    target = model.objects.get(case_id) if model is not None else None
    if model is not None and not model.fragments:
        if target is None:
            report.error("SMR_CASE_UNKNOWN", f"cases/{case_id} is not a Case of the package", **where)
        elif target.type == "Combination":
            if is_plain_combination(model, case_id):
                report.warning(
                    "SMR_PLAIN_COMBINATION",
                    "results of a plain Combination MUST NOT be stored; they are ignored [P15]",
                    **where,
                )
        elif target.type != "AnalysisCase":
            report.error("SMR_CASE_UNKNOWN", f"cases/{case_id} is a {target.type}, not a Case", **where)
    if target is not None and target.type == "AnalysisCase":
        snap = target.data.get("snapshot") or {}
        for attr in ("task", "analysis_model", "structural_state"):
            if attr in grp.attrs and attr in snap and _text(grp.attrs[attr]) != snap[attr]:
                report.error(
                    "SMR_SNAPSHOT",
                    f"Case attribute {attr} = {_text(grp.attrs[attr])} differs from the snapshot {snap[attr]} [R19]",
                    **where,
                )
    if analysis_type == "traffic":
        rows = _check_configurations(grp, report, name, where, {"lanes", "vehicles"})
        for sub, qname, q in _quantity_groups(grp):
            _check_extreme_quantity(qname, q, report, name, entities, rows)
        return
    lead = analysis_type == "influence"
    if lead:
        lp = grp.get("load_points")
        if not isinstance(lp, h5py.Dataset) or lp.ndim != 2 or lp.shape[1] != 3:
            report.error("SMR_LOAD_POINTS", "an influence Case has no 'load_points' dataset of n x 3 [TR3]", **where)
            lp = None
        for attr in INFLUENCE_ATTRIBUTES:
            if attr not in grp.attrs:
                report.error("SMR_ATTRIBUTE_MISSING", f"influence Case attribute '{attr}' is missing [TR3]", **where)
    by_sub: dict = {}
    for sub, qname, q in _quantity_groups(grp):
        values = _check_quantity(qname, q, report, name, entities, lead=lead)
        if lead and lp is not None and values is not None and (values.ndim < 1 or values.shape[0] != lp.shape[0]):
            report.error("SMR_SHAPE", f"values have {values.shape[0] if values.ndim else 0} load points, "
                         f"load_points has {lp.shape[0]} [TR3]", file=name, path=values.name)
        by_sub.setdefault(sub, {})[qname] = (q, values)
    for sub, quantities in by_sub.items():
        _check_same_positions(quantities, report, name)
        if "beam_corner_stress" in quantities and analysis_type != "response_spectrum":
            report.warning(
                "SMR_CORNER_STRESS",
                "beam_corner_stress of a Case follows from beam_force and MUST NOT be stored [P35]",
                file=name,
                path=quantities["beam_corner_stress"][0].name,
            )


def _number(v) -> float:
    try:
        return float(np.asarray(v).ravel()[0])
    except (TypeError, ValueError, IndexError):
        return float("nan")


def _check_completion(case_id, grp, analysis_type, report, name, model):
    """completion, load_factor, max_load_factor, springs_nonlinear and path of a static Case [P26, P27]."""
    where = dict(file=name, path=grp.name, uuids=[case_id])
    a = grp.attrs
    completion = _text(a["completion"]) if "completion" in a else None
    if completion is not None and completion not in COMPLETIONS:
        report.error("SMR_COMPLETION", f"completion '{completion}' is not one of {sorted(COMPLETIONS)} [P26]", **where)
    if analysis_type == "nonlinear_static":
        for attr in ("completion", "load_factor"):
            if attr not in a:
                report.warning(
                    "SMR_COMPLETION_MISSING",
                    f"a nonlinear_static Case has no '{attr}'; a reader takes complete and 1 [P26]",
                    **where,
                )
        if completion == "limit_point" and "max_load_factor" not in a:
            report.error("SMR_COMPLETION", "a Case with completion limit_point needs max_load_factor [P26]", **where)
    for attr in ("load_factor", "max_load_factor"):
        if attr in a and not np.isfinite(_number(a[attr])):
            report.error("SMR_COMPLETION", f"'{attr}' is not a finite number [P26]", **where)
    if "load_factor" in a and "max_load_factor" in a and _number(a["max_load_factor"]) < _number(a["load_factor"]):
        report.error("SMR_COMPLETION", "max_load_factor is below load_factor [P26]", **where)
    springs = _number(a["springs_nonlinear"]) if "springs_nonlinear" in a else None
    if springs is not None and springs not in (0.0, 1.0):
        report.error("SMR_SPRINGS_NONLINEAR", "springs_nonlinear is 0 or 1 [P27]", **where)
    path = grp.get("path")
    if isinstance(path, h5py.Dataset):
        if len(path.shape) != 2 or path.shape[1] != 2:
            report.error("SMR_PATH", f"path has shape {path.shape}; expected steps x 2 [P26]", file=name, path=path.name)
        else:
            _check_dataset_storage(path, report, name)
        task = _task_of_case(model, case_id) if model is not None else None
        pf = ((task.data.get("analysis_type") or {}).get("path_following") or {}) if task else None
        if analysis_type != "nonlinear_static" or (pf is not None and "node" not in pf):
            report.warning("SMR_PATH", "a path is only stored for a nonlinear_static Case with a control DOF [P26]",
                           file=name, path=path.name)
    if model is None:
        return
    if completion not in (None, "complete"):
        for user in _users_of_case(model, case_id, ("Combination", "Envelope")):
            report.warning(
                "COMBINATION_INCOMPLETE_CASE",
                f"{user.type} {user.data.get('number')} uses a Case with completion {completion}: "
                f"its results are not those of the full loads [P26]",
                **dict(where, uuids=[case_id, user.id]),
            )
    if springs == 1.0:
        for user in _users_of_case(model, case_id, ("Combination",)):
            report.warning(
                "COMBINATION_NONLINEAR_SPRINGS",
                f"Combination {user.data.get('number')} sums a Case with nonlinear springs; superposition does "
                f"not hold for it, calculate the loads together as one Case [R32, P27]",
                **dict(where, uuids=[case_id, user.id]),
            )


def _named(value):
    """All (key, text) pairs in nested terms or members."""
    if isinstance(value, dict):
        for k, v in value.items():
            if isinstance(v, str):
                yield k, v
            else:
                yield from _named(v)
    elif isinstance(value, list):
        for v in value:
            yield from _named(v)


def _direct_users(model) -> dict:
    """The Combinations and Envelopes that name a Case, Combination or Envelope, by (key, UUID)."""
    table: dict = {}
    for o in model.of_type("Combination", "Envelope"):
        for ref in dict.fromkeys(_named(o.data.get("terms") or o.data.get("members") or [])):
            table.setdefault(ref, []).append(o)
    return table


def _users_of_case(model, case_id, types):
    """Combinations or Envelopes that use the Case, directly or through nesting."""
    found: dict[str, object] = {}
    frontier = [("case", case_id)]
    while frontier:
        for o in model.derived(_direct_users).get(frontier.pop(), ()):
            if o.id not in found:
                found[o.id] = o
                frontier.append((o.type.lower(), o.id))
    return [o for o in found.values() if o.type in types]


def _check_sub_result(sub, analysis_type, report, name):
    """A sub-result group carries load_factor (buckling) or frequency (modal) [P22]."""
    required = SUB_RESULT_ATTRIBUTES.get(analysis_type)
    if analysis_type is not None and required is None:
        report.warning(
            "SMR_SUB_RESULT",
            f"a Case of analysis type {analysis_type} has no sub-results [R6, P22]",
            file=name,
            path=sub.name,
        )
    for attr in sorted(sub.attrs):
        if attr in SUB_RESULT_ATTRIBUTES.values() and attr != required:
            report.warning(
                "SMR_SUB_RESULT",
                f"attribute '{attr}' does not belong to analysis type {analysis_type} [P22]",
                file=name,
                path=sub.name,
            )
        elif attr not in SUB_RESULT_ATTRIBUTES.values():
            report.warning("SMR_UNKNOWN_ATTRIBUTE", f"unknown attribute '{attr}' is ignored [P23]", file=name, path=sub.name)
    if required is not None:
        if required not in sub.attrs:
            report.error("SMR_SUB_RESULT", f"sub-result has no attribute '{required}' [P22]", file=name, path=sub.name)
        else:
            try:
                value = float(np.asarray(sub.attrs[required]).ravel()[0])
            except (TypeError, ValueError, IndexError):
                value = float("nan")
            if not np.isfinite(value) or (required == "frequency" and value < 0):
                report.error("SMR_SUB_RESULT", f"'{required}' is not a valid number [P22]", file=name, path=sub.name)


def _check_same_positions(quantities, report, name):
    """beam_section and beam_force have the same Beam positions in a Case [P17].

    ASSUMPTION: axis 1 of both 'values' datasets is the Beam position, and a
    1-D 'positions' dataset holds the Beam positions.
    """
    if "beam_section" not in quantities or "beam_force" not in quantities:
        return
    (qs, vs), (qf, vf) = quantities["beam_section"], quantities["beam_force"]
    if vs is None or vf is None:
        return
    if len(vs.shape) < 2 or len(vf.shape) < 2 or vs.shape[1] != vf.shape[1]:
        report.error(
            "SMR_BEAM_POSITIONS",
            f"beam_section {vs.shape} and beam_force {vf.shape} do not have the same number of Beam positions [P17]",
            file=name,
            path=qs.name,
        )
        return
    ps, pf = qs.get("positions"), qf.get("positions")
    if isinstance(ps, h5py.Dataset) and isinstance(pf, h5py.Dataset) and ps.ndim == 1 and pf.ndim == 1:
        if ps.shape != pf.shape or not np.allclose(ps[()], pf[()], rtol=0, atol=1e-9):
            report.error(
                "SMR_BEAM_POSITIONS",
                "beam_section and beam_force have different Beam positions [P17]",
                file=name,
                path=qs.name,
            )


def _check_envelope(env_id, grp, report, name, model, entities):
    where = dict(file=name, path=grp.name, uuids=[env_id])
    _check_unknown_attributes(grp, (), report, name)
    if model is not None and not model.fragments:
        target = model.objects.get(env_id)
        if target is None or target.type not in ("Envelope", "Combination", "ScaledModes"):
            report.error(
                "SMR_ENVELOPE_UNKNOWN",
                f"envelopes/{env_id} is not an Envelope, Combination or Scaled Modes of the package [G4]",
                **where,
            )
        elif target.type == "Combination" and is_plain_combination(model, env_id):
            report.warning(
                "SMR_PLAIN_COMBINATION",
                "a plain Combination is a sum and MUST NOT be stored [P15]",
                **where,
            )
    rows = _check_configurations(grp, report, name, where, {"case", "terms", "sub_index"})
    for sub, qname, q in _quantity_groups(grp):
        _check_extreme_quantity(qname, q, report, name, entities, rows)


def _check_configurations(grp, report, name, where, keys):
    """`configurations`: one-dimensional JSON text, each row an object with one of `keys` [P10, P13, TR8]."""
    conf = grp.get("configurations")
    if not isinstance(conf, h5py.Dataset):
        report.error("SMR_CONFIGURATIONS", "no 'configurations' dataset [P10]", **where)
        return None
    if conf.ndim != 1:
        report.error("SMR_CONFIGURATIONS", "'configurations' is not one-dimensional [P13]", **where)
        return None
    for i, text in enumerate(conf[()]):
        try:
            row = json.loads(_text(text))
        except ValueError:
            report.error("SMR_CONFIGURATIONS", f"configurations row {i} is not JSON text [P13]", **where)
            break
        if not isinstance(row, dict) or not (keys & set(row)):
            report.error("SMR_CONFIGURATIONS", f"configurations row {i} has an unknown form [P10]", **where)
            break
    return conf.shape[0]


def _check_extreme_quantity(qname, q, report, name, entities, rows):
    """Maximum and minimum with `governing` [R5]; optional `accompanying` for traffic [TR8]."""
    values = _check_quantity(qname, q, report, name, entities, envelope=True)
    gov = q.get("governing")
    if not isinstance(gov, h5py.Dataset):
        report.error("SMR_GOVERNING", "extreme quantity has no 'governing' dataset [R5]", file=name, path=q.name)
        return
    _check_dataset_storage(gov, report, name, integer=True)
    if values is not None and gov.shape != values.shape:
        report.error("SMR_GOVERNING", f"'governing' {gov.shape} differs from 'values' {values.shape}", file=name, path=gov.name)
    elif rows is not None and gov.size and gov.size <= 5_000_000:
        g = gov[()]
        if g.min() < 0 or g.max() >= rows:
            report.error(
                "SMR_GOVERNING",
                f"'governing' points outside the {rows} configurations rows",
                file=name,
                path=gov.name,
            )
    acc = q.get("accompanying")
    if isinstance(acc, h5py.Dataset) and values is not None and acc.shape[:-1] != values.shape:
        report.error("SMR_SHAPE", f"'accompanying' {acc.shape} does not match 'values' {values.shape} x components [TR8]",
                     file=name, path=acc.name)
