"""Tests of the reference validator. Run with: python -m pytest (from tools/python)."""

from __future__ import annotations

import json
import zipfile

import pytest

from osmf_validator import Validator
from osmf_validator.cli import main
from tests import minimal as mm
from tests.examples import validate_examples


@pytest.fixture(scope="module")
def validator():
    return Validator()


def run(validator, tmp_path, data=None, **kw):
    smf = mm.build_package(tmp_path, data, **kw)
    return validator.validate_paths([smf])


def errors(report):
    return {f.code for f in report.findings if f.severity == "error"}


def warnings(report):
    return {f.code for f in report.findings if f.severity == "warning"}


def edited(fn):
    data = mm.contents()
    fn(data)
    return data


# ---------------------------------------------------------------------------
# Valid input


def test_examples_are_clean():
    """The examples together form one bridge: no errors and no warnings."""
    report = validate_examples()
    assert report.findings == [], report.to_text()


def test_minimal_package_is_clean(validator, tmp_path):
    report = run(validator, tmp_path)
    assert report.findings == [], report.to_text()


def test_unpacked_folder(validator, tmp_path):
    smf = mm.build_package(tmp_path / "zip")
    folder = tmp_path / "zip" / "unpacked"
    with zipfile.ZipFile(smf) as zf:
        zf.extractall(folder)
    report = validator.validate_paths([folder])
    # G17: the .smr stays next to the folder, so the manifest path is the same as for the .smf
    assert report.findings == [], report.to_text()


def test_unpacked_folder_smr_inside_is_missing(validator, tmp_path):
    smf = mm.build_package(tmp_path / "zip")
    folder = tmp_path / "zip" / "unpacked"
    with zipfile.ZipFile(smf) as zf:
        zf.extractall(folder)
    (tmp_path / "zip" / "minimal.smr").rename(folder / "minimal.smr")
    report = validator.validate_paths([folder])
    assert "EXTERNAL_MISSING" in {f.code for f in report.findings}, report.to_text()


def test_cli_exit_codes(tmp_path, capsys):
    smf = mm.build_package(tmp_path)
    assert main([str(smf), "--format", "json"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["summary"]["error"] == 0


# ---------------------------------------------------------------------------
# Package and manifest


def test_stored_zip_method_warns(validator, tmp_path):
    report = run(validator, tmp_path, zip_method=zipfile.ZIP_STORED)
    assert "ZIP_METHOD" in warnings(report)


def test_checksum_mismatch_warns(validator, tmp_path):
    def edit(m):
        m["files"][0]["sha256"] = "0" * 64

    assert "CHECKSUM_MISMATCH" in warnings(run(validator, tmp_path, manifest_edit=edit))


def test_higher_major_version_is_refused(validator, tmp_path):
    def edit(m):
        m["format_version"] = "1.0.0"

    assert "VERSION_UNSUPPORTED" in errors(run(validator, tmp_path, manifest_edit=edit))


def test_listed_file_missing(validator, tmp_path):
    def edit(m):
        m["files"].append({"path": "geometry/geometry.json", "domain": "geometry", "sha256": "0" * 64})

    assert "FILE_MISSING" in errors(run(validator, tmp_path, manifest_edit=edit))


def test_missing_external_file_warns(validator, tmp_path):
    def edit(m):
        m["external"][0]["path"] = "elsewhere.smr"

    assert "EXTERNAL_MISSING" in warnings(run(validator, tmp_path, manifest_edit=edit))


def test_case_in_two_files(validator, tmp_path):
    def edit(m):
        m["external"].append(dict(m["external"][0], path="copy.smr"))

    assert "CASE_IN_TWO_FILES" in errors(run(validator, tmp_path, manifest_edit=edit))


def test_plain_combination_listed_warns(validator, tmp_path):
    def edit(m):
        m["external"][0]["cases"].append(mm.COMB)

    report = run(validator, tmp_path, manifest_edit=edit)
    assert "PLAIN_COMBINATION_STORED" in warnings(report)


def test_plain_combination_shared_term_is_plain():
    """A = B + C, and B and C both use D: D is visited twice but is not a cycle [P15]."""
    from osmf_validator.model import Model, Obj
    from osmf_validator.rules import is_plain_combination

    def comb(cid, terms):
        return Obj(cid, "Combination", {"id": cid, "terms": terms}, "structural/model.json", "combinations", "structural")

    d, b, c, a = ("d", "b", "c", "a")
    model = Model(objects={
        d: comb(d, [{"case": mm.CASE, "factor": 1.0}]),
        b: comb(b, [{"combination": d}]),
        c: comb(c, [{"combination": d}]),
        a: comb(a, [{"combination": b}, {"combination": c}]),
    })
    assert is_plain_combination(model, d)
    assert is_plain_combination(model, b)
    assert is_plain_combination(model, c)
    assert is_plain_combination(model, a)


def test_undeclared_extension_warns(validator, tmp_path):
    data = edited(lambda d: d["structural/model.json"]["nodes"][0].update(extensions={"vendor_x": {"a": 1}}))
    assert "EXTENSION_UNDECLARED" in warnings(run(validator, tmp_path, data))


# ---------------------------------------------------------------------------
# Schema and model


def test_schema_error(validator, tmp_path):
    data = edited(lambda d: d["structural/model.json"]["nodes"][0].update(position=[0, 0]))
    assert "SCHEMA" in errors(run(validator, tmp_path, data))


def test_duplicate_uuid(validator, tmp_path):
    data = edited(lambda d: d["structural/model.json"]["loadcases"][0].update(id=mm.N1))
    assert "DUPLICATE_UUID" in errors(run(validator, tmp_path, data))


def test_unresolved_reference(validator, tmp_path):
    data = edited(lambda d: d["structural/model.json"]["beams"][0].update(node_j="10000000-0000-4000-8000-0000000000ff"))
    assert "REF_UNRESOLVED" in errors(run(validator, tmp_path, data))


def test_reference_of_wrong_type(validator, tmp_path):
    data = edited(lambda d: d["structural/model.json"]["beams"][0].update(beam_property=mm.MAT))
    assert "REF_WRONG_TYPE" in errors(run(validator, tmp_path, data))


def test_analysis_load_refers_to_analysis_node(validator, tmp_path):
    data = edited(lambda d: d[f"analysis/{mm.AM}.json"]["loads"][0].update(node=mm.N1))
    assert "REF_WRONG_TYPE" in errors(run(validator, tmp_path, data))


def test_analysis_table_reference_unresolved(validator, tmp_path):
    """Rows of an Analysis Model table are checked too: node, Property and source are unknown UUIDs."""
    unknown = "10000000-0000-4000-8000-0000000000ff"

    def edit(d):
        el = d[f"analysis/{mm.AM}.json"]["analysis_elements"]
        el["nodes"][0][0] = unknown
        el["property"][0] = unknown
        el["source"][0] = unknown

    assert "REF_UNRESOLVED" in errors(run(validator, tmp_path, edited(edit)))


def test_duplicate_number_in_element_sequence(validator, tmp_path):
    def edit(d):
        d["structural/model.json"]["shells"] = []
        d["structural/model.json"]["beams"].append(
            dict(d["structural/model.json"]["beams"][0], id="30000000-0000-4000-8000-000000000002")
        )

    assert "NUMBER_DUPLICATE" in errors(run(validator, tmp_path, edited(edit)))


def test_list_cycle(validator, tmp_path):
    a, b = "80000000-0000-4000-8000-000000000001", "80000000-0000-4000-8000-000000000002"

    def edit(d):
        d["structural/model.json"]["lists"] = [
            {"id": a, "type": "List", "number": 1, "terms": [{"mode": "include", "kind": "list", "ref": b}]},
            {"id": b, "type": "List", "number": 2, "terms": [{"mode": "include", "kind": "list", "ref": a}]},
        ]

    assert "LIST_CYCLE" in errors(run(validator, tmp_path, edited(edit)))


def test_table_column_length(validator, tmp_path):
    data = edited(lambda d: d[f"analysis/{mm.AM}.json"]["analysis_nodes"]["number"].pop())
    assert "TABLE_COLUMN_LENGTH" in errors(run(validator, tmp_path, data))


def test_shape_node_count(validator, tmp_path):
    data = edited(lambda d: d[f"analysis/{mm.AM}.json"]["analysis_elements"]["nodes"][0].append(mm.AN2))
    assert "SHAPE_NODE_COUNT" in errors(run(validator, tmp_path, data))


def test_axes_not_perpendicular(validator, tmp_path):
    data = edited(lambda d: d[f"analysis/{mm.AM}.json"]["analysis_elements"].update(y_axis=[[0.6, 0.8, 0]] * 2))
    assert "AXES_NOT_PERPENDICULAR" in errors(run(validator, tmp_path, data))


def test_analysis_node_number_from_node(validator, tmp_path):
    data = edited(lambda d: d[f"analysis/{mm.AM}.json"]["analysis_nodes"].update(number=[1, 7, 3]))
    assert "ANALYSIS_NUMBER" in errors(run(validator, tmp_path, data))


def test_split_beam_numbers_above_structural(validator, tmp_path):
    data = edited(lambda d: d[f"analysis/{mm.AM}.json"]["analysis_elements"].update(number=[1, 2]))
    assert "ANALYSIS_NUMBER" in errors(run(validator, tmp_path, data))


# ---------------------------------------------------------------------------
# Specification rules


def test_orthotropic_not_positive_definite(validator, tmp_path):
    def edit(d):
        d["structural/model.json"]["materials"][0]["properties"] = {
            "density": 450,
            "orthotropic": {
                "e_1": 1.1e10, "e_2": 3.7e8, "e_3": 1.1e10,
                "nu_12": 0.4, "nu_13": 0.4, "nu_23": 0.9,
                "g_12": 6.9e8, "g_13": 6.9e8, "g_23": 5e7,
            },
        }

    assert "ORTHOTROPIC_NOT_POSITIVE_DEFINITE" in errors(run(validator, tmp_path, edited(edit)))


def test_plate_stiffness_not_positive_definite(validator, tmp_path):
    def edit(d):
        d["structural/model.json"]["shell_properties"] = [
            {"id": "20000000-0000-4000-8000-000000000009", "type": "ShellProperty", "number": 1,
             "element_type": "plate", "material": mm.MAT, "thickness": 0.2,
             "stiffness": {"membrane": [[1e9, 2e9, 0], [2e9, 1e9, 0], [0, 0, 1e8]],
                           "bending": [[1e6, 0, 0], [0, 1e6, 0], [0, 0, 1e5]]}}
        ]

    assert "PLATE_STIFFNESS_NOT_POSITIVE_DEFINITE" in errors(run(validator, tmp_path, edited(edit)))


# ---------------------------------------------------------------------------
# Results (.smr)


def test_smr_components(validator, tmp_path):
    report = run(validator, tmp_path, smr_options={"components": "n vy vz mt my"})
    assert "SMR_COMPONENTS" in errors(report)


def test_smr_beam_section_positions_match_beam_force(validator, tmp_path):
    report = run(validator, tmp_path, smr_options={"section_positions": [0, 0.25, 0.75]})
    assert "SMR_BEAM_POSITIONS" in errors(report)


def test_smr_filters(validator, tmp_path):
    report = run(validator, tmp_path, smr_options={"compression": None})
    assert {"SMR_FILTERS", "SMR_NOT_CHUNKED"} <= warnings(report)


def test_smr_case_not_in_manifest(validator, tmp_path):
    def edit(m):
        m["external"][0]["cases"] = []

    report = run(validator, tmp_path, manifest_edit=edit)
    assert "SMR_CASE_UNLISTED" in warnings(report)


# ---------------------------------------------------------------------------
# Global restraints [AM11] and Imperfections [R28, R29]

CALC = "calculations/calculations.json"
IMP = "61000000-0000-4000-8000-000000000001"


def _am(data):
    return data[f"analysis/{mm.AM}.json"]


def _add_imperfection(data, imp):
    data[CALC]["imperfections"] = [{"id": IMP, "type": "Imperfection", "number": 1, **imp}]
    data[CALC]["analysis_tasks"][0]["imperfections"] = [IMP]


def test_global_restraints_plane_frame_is_clean(validator, tmp_path):
    def edit(data):
        _am(data)["analysis_model"]["global_restraints"] = {"y": "fixed", "xx": "fixed", "zz": "fixed"}

    report = run(validator, tmp_path, edited(edit))
    assert report.findings == [], report.to_text()


def test_load_on_global_restraint(validator, tmp_path):
    def edit(data):
        _am(data)["analysis_model"]["global_restraints"] = {"z": "fixed"}

    assert "LOAD_ON_GLOBAL_RESTRAINT" in warnings(run(validator, tmp_path, edited(edit)))


def test_sway_imperfection_is_clean(validator, tmp_path):
    def edit(data):
        _add_imperfection(data, {"kind": "sway", "direction": [1, 0, 0], "inclination": 0.005})

    report = run(validator, tmp_path, edited(edit))
    assert report.findings == [], report.to_text()


def test_sway_direction_along_gravity(validator, tmp_path):
    def edit(data):
        _add_imperfection(data, {"kind": "sway", "direction": [0, 0, 1], "inclination": 0.005})

    assert "IMPERFECTION_DIRECTION" in errors(run(validator, tmp_path, edited(edit)))


def test_bow_needs_one_of_amplitude_and_ratio(validator, tmp_path):
    def edit(data):
        _add_imperfection(data, {"kind": "bow", "list": mm.BEAM, "axis": "z", "amplitude": 0.01, "ratio": 0.003})

    assert "SCHEMA" in errors(run(validator, tmp_path, edited(edit)))


def test_offsets_lengths_and_model(validator, tmp_path):
    def edit(data):
        _add_imperfection(data, {"kind": "offsets", "analysis_model": mm.AM, "nodes": [mm.AN3],
                                 "offsets": [[0, 0, 0.01], [0, 0, 0.02]]})

    assert "IMPERFECTION_OFFSETS" in errors(run(validator, tmp_path, edited(edit)))


def test_offsets_is_clean(validator, tmp_path):
    def edit(data):
        _add_imperfection(data, {"kind": "offsets", "analysis_model": mm.AM, "nodes": [mm.AN3],
                                 "offsets": [[0, 0, 0.01]]})

    report = run(validator, tmp_path, edited(edit))
    assert report.findings == [], report.to_text()


def test_shape_of_own_case(validator, tmp_path):
    def edit(data):
        _add_imperfection(data, {"kind": "shape", "case": mm.CASE, "amplitude": 0.02})

    assert "IMPERFECTION_CYCLE" in errors(run(validator, tmp_path, edited(edit)))


def test_no_imperfections_on_response_spectrum(validator, tmp_path):
    def edit(data):
        task = data[CALC]["analysis_tasks"][0]
        task["analysis_type"] = {"kind": "response_spectrum", "modal_case": mm.CASE, "modal_combination": "srss",
                                 "directions": [{"direction": "x", "spectrum": [[0, 1], [4, 1]]}]}
        task["imperfections"] = [IMP]

    assert "SCHEMA" in errors(run(validator, tmp_path, edited(edit)))


# ---------------------------------------------------------------------------
# Entity index [P19]


def test_entity_index_beams_only(validator, tmp_path):
    report = run(validator, tmp_path, smr_options={"entity_index": [3, 4]})
    assert not errors(report) and not warnings(report), report.to_text()


def test_entity_index_outside_list(validator, tmp_path):
    report = run(validator, tmp_path, smr_options={"entity_index": [3, 5]})
    assert "SMR_ENTITY_INDEX" in errors(report)


def test_entity_index_twice(validator, tmp_path):
    report = run(validator, tmp_path, smr_options={"entity_index": [3, 3]})
    assert "SMR_ENTITY_INDEX" in errors(report)


def test_bow_on_element_chain_is_clean(validator, tmp_path):
    def edit(data):
        _add_imperfection(data, {"kind": "bow", "elements": [mm.AE1, mm.AE2], "analysis_model": mm.AM,
                                 "axis": "z", "ratio": 0.003})

    report = run(validator, tmp_path, edited(edit))
    assert report.findings == [], report.to_text()


def test_bow_chain_not_connected(validator, tmp_path):
    def edit(data):
        am = _am(data)["analysis_elements"]
        am["nodes"][1] = [mm.AN2, mm.AN2]
        _add_imperfection(data, {"kind": "bow", "elements": [mm.AE1, mm.AE2], "analysis_model": mm.AM,
                                 "axis": "z", "ratio": 0.003})

    assert "IMPERFECTION_CHAIN" in errors(run(validator, tmp_path, edited(edit)))


def test_bow_list_and_elements(validator, tmp_path):
    def edit(data):
        _add_imperfection(data, {"kind": "bow", "elements": [mm.AE1], "analysis_model": mm.AM, "list": mm.BEAM,
                                 "axis": "z", "ratio": 0.003})

    assert "SCHEMA" in errors(run(validator, tmp_path, edited(edit)))


# ---------------------------------------------------------------------------
# Sub-result attributes [P22], unknown attributes [P23], shear areas [M12], bow Lists [R29]


def test_unknown_smr_attribute(validator, tmp_path):
    report = run(validator, tmp_path, smr_options={"extra_attribute": "solver_note"})
    assert "SMR_UNKNOWN_ATTRIBUTE" in warnings(report) and not errors(report), report.to_text()


def test_buckling_load_factor_is_clean(validator, tmp_path):
    opts = {"analysis_type": "linear_buckling", "sub_result": {"load_factor": 6.48}}
    report = run(validator, tmp_path, smr_options=opts)
    assert not errors(report) and not warnings(report), report.to_text()


def test_buckling_without_load_factor(validator, tmp_path):
    opts = {"analysis_type": "linear_buckling", "sub_result": {}}
    assert "SMR_SUB_RESULT" in errors(run(validator, tmp_path, smr_options=opts))


def test_modal_with_load_factor(validator, tmp_path):
    opts = {"analysis_type": "modal", "sub_result": {"load_factor": 2.0}}
    report = run(validator, tmp_path, smr_options=opts)
    assert "SMR_SUB_RESULT" in errors(report) and "SMR_SUB_RESULT" in warnings(report)


def test_section_without_shear_area(validator, tmp_path):
    def edit(data):
        del data["structural/model.json"]["sections"][0]["properties"]["shear_area_z"]

    report = run(validator, tmp_path, edited(edit))
    found = [f for f in report.findings if f.code == "SECTION_NO_SHEAR_AREA"]
    assert len(found) == 1 and found[0].severity == "warning", report.to_text()


def test_bow_list_with_node(validator, tmp_path):
    lst = "80000000-0000-4000-8000-000000000003"

    def edit(data):
        data["structural/model.json"]["lists"] = [
            {"id": lst, "type": "List", "number": 1,
             "terms": [{"mode": "include", "kind": "group", "label": "G1"},
                       {"mode": "include", "kind": "object", "ref": mm.N1}]}]
        _add_imperfection(data, {"kind": "bow", "list": lst, "axis": "z", "ratio": 0.003})

    report = run(validator, tmp_path, edited(edit))
    found = [f for f in report.findings if f.code == "IMPERFECTION_LIST_MEMBER"]
    assert len(found) == 1 and mm.N1 in found[0].uuids, report.to_text()


# ---------------------------------------------------------------------------
# 0.10.0: States on analysis objects, Combinations over Analysis Models,
# Section modifiers and lines, coupling_force


ST = "90000000-0000-4000-8000-000000000001"
BPROP2 = "20000000-0000-4000-8000-000000000004"


def _loose(data):
    """The minimal package as an Analysis Model without Structural Model [A2]."""
    s = data["structural/model.json"]
    for key in ("nodes", "beams", "loads"):
        s.pop(key)
    a = _am(data)
    a["analysis_nodes"]["source"] = [None, None, None]
    a["analysis_elements"].pop("source")
    a["analysis_elements"].pop("positions")
    a["loads"][0].pop("source")
    a["analysis_nodes"]["number"] = [1, 2, 3]
    s["beam_properties"].append(dict(s["beam_properties"][0], id=BPROP2, number=2))


def _state(data, deltas):
    data["structural/model.json"]["structural_states"] = [
        {"id": ST, "type": "StructuralState", "number": 1, "name": "Stage 2", "deltas": deltas}
    ]


def test_state_on_analysis_element_is_clean(validator, tmp_path):
    def edit(data):
        _loose(data)
        _state(data, [{"kind": "replace", "object": mm.AE2, "field": "property", "value": BPROP2},
                      {"kind": "change_support", "object": mm.AN3, "support": {"z": "fixed"}}])
        data["calculations/calculations.json"]["analysis_tasks"][0]["structural_state"] = ST

    report = run(validator, tmp_path, edited(edit))
    assert report.findings == [], report.to_text()


def test_state_property_of_wrong_kind(validator, tmp_path):
    def edit(data):
        _loose(data)
        _state(data, [{"kind": "replace", "object": mm.AE2, "field": "property", "value": mm.MAT}])

    report = run(validator, tmp_path, edited(edit))
    assert "REF_WRONG_TYPE" in errors(report)


def test_state_delta_on_analysis_node_kind(validator, tmp_path):
    def edit(data):
        _loose(data)
        _state(data, [{"kind": "remove", "object": mm.AN3}])

    assert "STATE_DELTA_TYPE" in errors(run(validator, tmp_path, edited(edit)))


def test_state_field_property_on_beam(validator, tmp_path):
    def edit(data):
        data["structural/model.json"]["beam_properties"].append(
            dict(data["structural/model.json"]["beam_properties"][0], id=BPROP2, number=2))
        _state(data, [{"kind": "replace", "object": mm.BEAM, "field": "property", "value": BPROP2}])

    assert "STATE_DELTA_FIELD" in errors(run(validator, tmp_path, edited(edit)))


def test_state_mixed_structural_and_analysis(validator, tmp_path):
    def edit(data):
        _state(data, [{"kind": "remove", "object": mm.AE2}, {"kind": "change_support", "object": mm.N2, "support": {}}])

    assert "STATE_MIXED" in errors(run(validator, tmp_path, edited(edit)))


def test_combination_over_two_analysis_models(validator, tmp_path):
    am2, task2, case2 = ("50000000-0000-4000-8000-000000000002", "60000000-0000-4000-8000-000000000012",
                         "60000000-0000-4000-8000-000000000022")

    def edit(data):
        other = json.loads(json.dumps(_am(data)).replace("51000000", "54000000").replace("52000000", "55000000")
                           .replace("53000000", "56000000"))
        other["analysis_model"].update(id=am2, number=2)
        data[f"analysis/{am2}.json"] = other
        c = data["calculations/calculations.json"]
        c["analysis_tasks"].append(dict(c["analysis_tasks"][0], id=task2, number=2, analysis_model=am2, cases=[case2]))
        c["analysis_cases"].append(dict(c["analysis_cases"][0], id=case2, number=2))
        c["combinations"][0]["terms"].append({"case": case2})

    report = run(validator, tmp_path, edited(edit))
    assert {"COMBINATION_ANALYSIS_MODELS", "COMBINATION_NO_COMMON_ENTITY"} <= warnings(report)


def test_section_modifiers_and_lines_are_clean(validator, tmp_path):
    def edit(data):
        sec = data["structural/model.json"]["sections"][0]
        sec.update(definition="geometry", geometry={"lines": [
            {"start": [-0.15, 0.1425], "end": [0.15, 0.1425], "thickness": 0.014},
            {"start": [-0.15, -0.1425], "end": [0.15, -0.1425], "thickness": 0.014},
            {"start": [0, -0.1425], "end": [0, 0.1425], "thickness": 0.0085}]},
            modifiers={"i_t": {"value": 1e-6}, "i_z": {"factor": 0.5}})
        sec.pop("properties")

    report = run(validator, tmp_path, edited(edit))
    assert report.findings == [], report.to_text()


def test_section_line_zero_length(validator, tmp_path):
    def edit(data):
        sec = data["structural/model.json"]["sections"][0]
        sec.update(definition="geometry", geometry={"lines": [{"start": [0, 0], "end": [0, 0], "thickness": 0.01}]})
        sec.pop("properties")

    assert "SECTION_LINE_LENGTH" in errors(run(validator, tmp_path, edited(edit)))


def test_modifier_i_yz_factor_is_schema_error(validator, tmp_path):
    def edit(data):
        data["structural/model.json"]["sections"][0]["modifiers"] = {"i_yz": {"factor": 2}}

    assert "SCHEMA" in errors(run(validator, tmp_path, edited(edit)))


def test_rectangular_hollow_needs_t_w_and_t_f(validator, tmp_path):
    def edit(data):
        sec = data["structural/model.json"]["sections"][0]
        sec.update(definition="parametric", shape={"kind": "rectangular_hollow", "h": 0.3, "b": 0.2, "t": 0.01})
        sec.pop("properties")

    assert "SCHEMA" in errors(run(validator, tmp_path, edited(edit)))


def test_shear_area_by_modifier(validator, tmp_path):
    def edit(data):
        sec = data["structural/model.json"]["sections"][0]
        for k in ("shear_area_y", "shear_area_z"):
            sec["properties"].pop(k)
        sec["modifiers"] = {"shear_area_y": {"value": 0.007}, "shear_area_z": {"value": 0.0025}}

    report = run(validator, tmp_path, edited(edit))
    assert "SECTION_NO_SHEAR_AREA" not in warnings(report), report.to_text()


# ---------------------------------------------------------------------------
# Path following and completion [R31, P26], nonlinear springs [R32, P27], material axes [AM14]


def _nonlinear_task(path_following=None):
    def edit(data):
        at = {"kind": "nonlinear_static", "geometric": True, "material": False, "load_steps": 10}
        if path_following is not None:
            at["path_following"] = path_following
        data["calculations/calculations.json"]["analysis_tasks"][0]["analysis_type"] = at
    return edited(edit)


NONLINEAR = {"analysis_type": "nonlinear_static"}


def test_arc_length_with_path_is_clean(validator, tmp_path):
    data = _nonlinear_task({"method": "arc_length", "node": mm.AN3, "dof": "uz", "max_steps": 100})
    opts = dict(NONLINEAR, case_attributes={"completion": "complete", "load_factor": 1.0, "max_load_factor": 1.0},
                path=[[0, 0], [0.5, -0.01], [1.0, -0.02]])
    data["calculations/calculations.json"].pop("combinations")
    report = run(validator, tmp_path, data, smr_options=opts)
    assert report.findings == [], report.to_text()


def test_displacement_control_needs_target(validator, tmp_path):
    data = _nonlinear_task({"method": "displacement", "node": mm.AN3, "dof": "uz"})
    assert "SCHEMA" in errors(run(validator, tmp_path, data))


def test_max_steps_with_load_control(validator, tmp_path):
    data = _nonlinear_task({"method": "load", "max_steps": 10})
    assert "SCHEMA" in errors(run(validator, tmp_path, data))


def test_control_node_must_be_analysis_node(validator, tmp_path):
    data = _nonlinear_task({"method": "displacement", "node": mm.N1, "dof": "uz", "target": -0.1})
    assert "REF_WRONG_TYPE" in errors(run(validator, tmp_path, data))


def test_control_dof_fixed(validator, tmp_path):
    data = _nonlinear_task({"method": "displacement", "node": mm.AN2, "dof": "uz", "target": -0.1})
    assert "PATH_CONTROL_DOF_FIXED" in errors(run(validator, tmp_path, data))


def test_nonlinear_case_without_completion_warns(validator, tmp_path):
    report = run(validator, tmp_path, _nonlinear_task(), smr_options=NONLINEAR)
    assert "SMR_COMPLETION_MISSING" in warnings(report) and not errors(report), report.to_text()


def test_limit_point_needs_max_load_factor(validator, tmp_path):
    opts = dict(NONLINEAR, case_attributes={"completion": "limit_point", "load_factor": 0.8})
    report = run(validator, tmp_path, _nonlinear_task(), smr_options=opts)
    assert "SMR_COMPLETION" in errors(report)
    assert "COMBINATION_INCOMPLETE_CASE" in warnings(report)


def test_unknown_completion(validator, tmp_path):
    opts = dict(NONLINEAR, case_attributes={"completion": "done", "load_factor": 1.0})
    assert "SMR_COMPLETION" in errors(run(validator, tmp_path, _nonlinear_task(), smr_options=opts))


def test_path_without_control_dof_warns(validator, tmp_path):
    opts = dict(NONLINEAR, case_attributes={"completion": "complete", "load_factor": 1.0}, path=[[0, 0], [1, -0.02]])
    assert "SMR_PATH" in warnings(run(validator, tmp_path, _nonlinear_task(), smr_options=opts))


def test_combination_of_case_with_nonlinear_springs_warns(validator, tmp_path):
    opts = {"case_attributes": {"completion": "complete", "springs_nonlinear": 1}}
    report = run(validator, tmp_path, smr_options=opts)
    assert "COMBINATION_NONLINEAR_SPRINGS" in warnings(report) and not errors(report), report.to_text()


def test_springs_nonlinear_is_0_or_1(validator, tmp_path):
    opts = {"case_attributes": {"springs_nonlinear": 2}}
    assert "SMR_SPRINGS_NONLINEAR" in errors(run(validator, tmp_path, smr_options=opts))


def test_material_angle_on_beam_element(validator, tmp_path):
    def edit(data):
        data[f"analysis/{mm.AM}.json"]["analysis_elements"]["material_angle"] = [30.0, None]

    report = run(validator, tmp_path, edited(edit))
    assert "ANALYSIS_KEY_SHAPE" in errors(report)


# ---------------------------------------------------------------------------
# Cables [B28, B29, AM16, T12, P29]


def _cable(d, cable=None):
    s = d["structural/model.json"]
    s["beam_properties"][0]["element_type"] = "cable"
    if cable is not None:
        s["beams"][0]["cable"] = cable
    s["loads"] = []
    a = d[f"analysis/{mm.AM}.json"]
    a["loads"] = []
    el = a["analysis_elements"]
    for k in el:
        el[k] = el[k][:1]
    el["nodes"] = [[mm.AN1, mm.AN2]]
    el["number"] = [1]
    el["positions"] = [[0, 1]]
    a["analysis_nodes"]["position"][2] = [5, 0, 1]  # leave the middle node unused, off the cable


def test_cable_is_clean(validator, tmp_path):
    def edit(d):
        _cable(d, {"pretension": 4.5e5})
        d[f"analysis/{mm.AM}.json"]["analysis_elements"]["cable"] = [{"pretension": 4.5e5}]
    report = run(validator, tmp_path, edited(edit), with_smr=False)
    assert not errors(report), [f.message for f in report.findings]
    assert not {c for c in warnings(report) if c.startswith("CABLE")}


def test_cable_with_both_keys_is_a_schema_error(validator, tmp_path):
    report = run(validator, tmp_path, edited(lambda d: _cable(d, {"pretension": 1e5, "unstressed_length": 10})),
                 with_smr=False)
    assert errors(report) == {"SCHEMA"}


def test_cable_split_and_arc(validator, tmp_path):
    def edit(d):
        d["structural/model.json"]["beam_properties"][0]["element_type"] = "cable"
        d["structural/model.json"]["beams"][0]["arc_point"] = [5, 0, 1]
    assert {"CABLE_SPLIT", "CABLE_ARC"} <= errors(run(validator, tmp_path, edited(edit)))


def test_cable_on_non_cable_and_point_load(validator, tmp_path):
    def edit(d):
        d["structural/model.json"]["beams"][0]["cable"] = {"unstressed_length": 10}
    assert "CABLE_NOT_CABLE" in warnings(run(validator, tmp_path, edited(edit)))

    def edit2(d):
        _cable(d)
        d["structural/model.json"]["loads"] = mm.contents()["structural/model.json"]["loads"]
        d["structural/model.json"]["beam_properties"][0]["releases_j"] = {"yy": "released"}
    w = warnings(run(validator, tmp_path, edited(edit2)))
    assert {"CABLE_LOAD", "CABLE_IGNORED"} <= w


def test_change_cable_delta(validator, tmp_path):
    def state(d, obj, cable):
        d["structural/model.json"]["structural_states"] = [
            {"id": "80000000-0000-4000-8000-000000000001", "type": "StructuralState", "number": 1,
             "deltas": [{"kind": "change_cable", "object": obj, "cable": cable}]}]

    def ok(d):
        _cable(d)
        state(d, mm.BEAM, {"length_change": -0.025})
    report = run(validator, tmp_path, edited(ok), with_smr=False)
    assert not errors(report), [f.message for f in report.findings]
    assert "STATE_DELTA_TYPE" in errors(run(validator, tmp_path, edited(lambda d: state(d, mm.BEAM, {"pretension": 1e5}))))


# ---------------------------------------------------------------------------
# Influence and traffic [TR2-TR8]

LP = "80000000-0000-4000-8000-0000000000a1"
CW = "80000000-0000-4000-8000-0000000000a2"
VEH = "80000000-0000-4000-8000-0000000000a3"
TLM = "80000000-0000-4000-8000-0000000000a4"
ITASK = "80000000-0000-4000-8000-0000000000a5"
ICASE = "80000000-0000-4000-8000-0000000000a6"
TTASK = "80000000-0000-4000-8000-0000000000a7"
TCASE = "80000000-0000-4000-8000-0000000000a8"


def _traffic(d):
    s = d["structural/model.json"]
    s["load_planes"] = [{"id": LP, "type": "LoadPlane", "number": 1, "points": [[0, -1, 0], [10, -1, 0], [0, 1, 0]],
                         "depth": 0.5, "distribution": "two_way"}]
    s["carriageways"] = [{"id": CW, "type": "Carriageway", "number": 1, "load_plane": LP, "axis": [[0, 0, 0], [10, 0, 0]],
                          "width": 7.0, "lanes": [{"offset": 1.75, "width": 3.5}, {"offset": -1.75, "width": 3.5}]}]
    s["vehicles"] = [{"id": VEH, "type": "Vehicle", "number": 1,
                      "axles": [{"position": 0, "wheels": [{"offset": 1, "load": 1e5}, {"offset": -1, "load": 1e5}]}]}]
    s["traffic_load_models"] = [{"id": TLM, "type": "TrafficLoadModel", "number": 1,
                                 "lanes": [{"vehicle": VEH, "udl": 9000}, {"udl": 2500}], "remaining_udl": 2500}]
    c = d["calculations/calculations.json"]
    c["analysis_tasks"] += [
        {"id": ITASK, "type": "AnalysisTask", "number": 2, "analysis_model": mm.AM,
         "analysis_type": {"kind": "influence", "load_plane": LP,
                           "load_points": {"line": {"points": [[0, 0, 0], [10, 0, 0]], "spacing": 0.5}}},
         "cases": [ICASE]},
        {"id": TTASK, "type": "AnalysisTask", "number": 3, "analysis_model": mm.AM,
         "analysis_type": {"kind": "traffic", "carriageways": [CW], "load_model": TLM, "influence_case": ICASE},
         "cases": [TCASE]},
    ]
    c["analysis_cases"] += [
        {"id": ICASE, "type": "AnalysisCase", "number": 2, "loads": []},
        {"id": TCASE, "type": "AnalysisCase", "number": 3, "loads": []},
    ]


def test_traffic_is_clean(validator, tmp_path):
    report = run(validator, tmp_path, edited(_traffic))
    assert not errors(report), [f.message for f in report.findings]


def test_traffic_rules(validator, tmp_path):
    def edit(d):
        _traffic(d)
        d["structural/model.json"]["carriageways"][0]["lanes"][1]["offset"] = 0.0      # overlaps lane 0
        d["structural/model.json"]["carriageways"][0]["lanes"].append({"offset": 3.0, "width": 3.5})   # outside
        c = d["calculations/calculations.json"]
        c["analysis_tasks"][1]["cases"].append(mm.CASE)   # influence Task with two Cases
        c["analysis_tasks"][0]["cases"] = []
        c["analysis_tasks"][1]["analysis_type"]["direction"] = [0, 0, -2]
        c["combinations"][0]["terms"].append({"case": ICASE, "factor": 1.0})
    e = errors(run(validator, tmp_path, edited(edit)))
    assert {"LANE_OVERLAP", "LANE_OUTSIDE", "TRAFFIC_ONE_CASE", "INFLUENCE_DIRECTION", "INFLUENCE_IN_COMBINATION"} <= e


def test_traffic_influence_case_must_be_influence(validator, tmp_path):
    def edit(d):
        _traffic(d)
        d["calculations/calculations.json"]["analysis_tasks"][2]["analysis_type"]["influence_case"] = mm.CASE
    assert "TRAFFIC_INFLUENCE_CASE" in errors(run(validator, tmp_path, edited(edit)))


def test_influence_case_in_smr_needs_load_points(validator, tmp_path):
    report = run(validator, tmp_path, smr_options={"analysis_type": "influence"})
    assert "SMR_LOAD_POINTS" in errors(report)


def test_source_id_in_the_form_of_a_uuid_is_not_a_reference(validator, tmp_path):
    """A Tekla GUID is a UUID; it names an object in the source, not one in the package [GM2]."""
    smf = mm.build_package(tmp_path)
    with zipfile.ZipFile(smf) as z:
        files = {n: z.read(n) for n in z.namelist()}
    manifest = json.loads(files["manifest.json"])
    imp, obj = "7b0d1c2e-0000-4000-8000-000000000001", "7b0d1c2e-0000-4000-8000-000000000002"
    files["geometry/geometry.json"] = json.dumps({
        "geometry_imports": [{"id": imp, "type": "GeometryImport", "number": 1, "format": "tekla", "file": "m.tekla", "sha256": "0" * 64}],
        "geometry_objects": [{"id": obj, "type": "GeometryObject", "number": 1, "import": imp,
                              "source_id": "62c8c3bc-5bf0-49e2-a1c4-cc54f196669b", "class": "part"}]}).encode()
    import hashlib
    manifest["files"].append({"path": "geometry/geometry.json", "domain": "geometry",
                              "sha256": hashlib.sha256(files["geometry/geometry.json"]).hexdigest()})
    manifest["external"] = [{"path": "m.tekla", "kind": "geometry_source", "sha256": "0" * 64}]
    files["manifest.json"] = json.dumps(manifest).encode()
    with zipfile.ZipFile(smf, "w") as z:
        for n, b in files.items():
            z.writestr(n, b)
    assert errors(validator.validate_paths([smf])) == set()
