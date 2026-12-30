"""Tests of the reference validator. Run with: python -m pytest (from tools/python)."""

from __future__ import annotations

import hashlib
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


def test_fast_check_gives_the_same_findings(validator, tmp_path, monkeypatch):
    """Wrong values, some of which jsonschema-rs cannot read: with and without the package the findings are the same."""
    pytest.importorskip("jsonschema_rs")
    for n, value in enumerate([None, True, 1, -1.0, 2**70, float("inf"), "", "abc\n", "\ud800", [], [1, 1.0], {}, {"zz": 1}]):

        def change(data, value=value):
            for part in data.values():
                if isinstance(part, dict):
                    for rows in part.values():
                        if isinstance(rows, list) and rows and isinstance(rows[0], dict):
                            rows[0][sorted(rows[0])[-1]] = value

        def findings(name):
            folder = tmp_path / name
            folder.mkdir()
            return [(f.code, f.path, f.message) for f in run(validator, folder, edited(change)).findings]

        fast = findings(f"fast{n}")
        with monkeypatch.context() as m:
            m.setattr("osmf_validator.schemas.jsonschema_rs", None)
            assert findings(f"slow{n}") == fast


def test_fast_check_is_used(validator):
    pytest.importorskip("jsonschema_rs")
    for name, doc in validator.schemas.docs.items():
        for definition in (None, *doc.get("$defs", {})):
            validator.schemas._accepts({}, name, definition)
    assert None not in validator.schemas._fast.values()  # every schema compiles
    assert validator.schemas._accepts([], "core", None) is False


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


def with_shell(numbers):
    """The minimal package with Shell 2 of 10 x 2 m, meshed into one quad4 for each of the numbers."""
    uid = lambda k: f"90000000-0000-4000-8000-{k:012d}"
    n = len(numbers)

    def edit(d):
        structural, analysis = d["structural/model.json"], d[f"analysis/{mm.AM}.json"]
        structural["nodes"] += [
            {"id": uid(1), "type": "Node", "number": 4, "position": [10, 2, 0]},
            {"id": uid(2), "type": "Node", "number": 5, "position": [0, 2, 0]},
        ]
        structural["shell_properties"] = [{"id": uid(3), "type": "ShellProperty", "number": 1, "element_type": "shell",
                                           "material": mm.MAT, "thickness": 0.02}]
        structural["shells"] = [
            {"id": uid(4), "type": "Shell", "number": 2, "group": "G1", "shell_property": uid(3),
             "outline": {"nodes": [mm.N1, mm.N2, uid(1), uid(2)]}},
        ]
        nodes, elements = analysis["analysis_nodes"], analysis["analysis_elements"]
        lower, upper = [mm.AN1, mm.AN2], [uid(12), uid(11)]
        nodes["number"][2] = 6
        nodes["id"] += [uid(11), uid(12)]
        nodes["number"] += [4, 5]
        nodes["position"] += [[10, 2, 0], [0, 2, 0]]
        nodes["support"] += [None, None]
        nodes["source"] += [uid(1), uid(2)]
        if n == 2:
            lower, upper = [mm.AN1, mm.AN3, mm.AN2], [uid(12), uid(13), uid(11)]
            for key, value in dict(id=uid(13), number=7, position=[5, 2, 0], support=None, source=None).items():
                nodes[key].append(value)
        elements["number"] = [11, 12]
        for i, number in enumerate(numbers):
            row = dict(id=uid(21 + i), number=number, shape="quad4", nodes=[lower[i], lower[i + 1], upper[i + 1], upper[i]],
                       property=uid(3), x_axis=[1, 0, 0], y_axis=[0, 1, 0], source=uid(4), positions=None)
            for key, value in row.items():
                elements[key].append(value)

    return edited(edit)


def test_shell_of_one_element_keeps_its_number(validator, tmp_path):
    report = run(validator, tmp_path, with_shell([2]))
    assert not errors(report)
    assert "ANALYSIS_NUMBER" not in warnings(report)


def test_shell_of_one_element_with_a_higher_number(validator, tmp_path):
    report = run(validator, tmp_path, with_shell([13]))
    assert not errors(report)
    assert "ANALYSIS_NUMBER" in warnings(report)


def test_shell_of_one_element_with_another_structural_number(validator, tmp_path):
    assert "ANALYSIS_NUMBER" in errors(run(validator, tmp_path, with_shell([1])))


def test_shell_of_two_elements_does_not_give_its_number(validator, tmp_path):
    assert "ANALYSIS_NUMBER" in errors(run(validator, tmp_path, with_shell([2, 13])))
    report = run(validator, tmp_path / "above", with_shell([13, 14]))
    assert not errors(report)
    assert "ANALYSIS_NUMBER" not in warnings(report)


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


def _reinforced(data, **keys):
    model = data["structural/model.json"]
    sec = model["sections"][0]
    sec.pop("properties", None)
    sec.pop("provenance", None)
    sec.update(definition="parametric", shape={"kind": "rectangle", "h": 0.5, "b": 0.3},
               reinforcement={"material": model["materials"][0]["id"], "cover": 0.035,
                              "layers": [{"side": "bottom", "count": 4, "diameter": 0.02},
                                         {"side": "top", "spacing": 0.15, "diameter": 0.012}],
                              "stirrups": {"diameter": 0.008, "spacing": 0.15}})
    sec.update(keys)
    return sec


def test_section_reinforcement(validator, tmp_path):
    # the Material of the minimal model is steel, not reinforcement: that is the only finding
    report = run(validator, tmp_path, edited(lambda data: _reinforced(data)))
    assert errors(report) == set(), report.to_text()
    assert "REINFORCEMENT_MATERIAL" in warnings(report)

    def category(data):
        _reinforced(data)
        data["structural/model.json"]["materials"][0].setdefault("general", {})["category"] = "reinforcement"

    assert "REINFORCEMENT_MATERIAL" not in warnings(run(validator, tmp_path, edited(category)))


def test_section_reinforcement_refused(validator, tmp_path):
    def explicit(data):
        _reinforced(data, definition="explicit", properties={"area": 0.15, "i_y": 3e-3, "i_z": 1e-3, "i_t": 2e-3}).pop("shape")

    assert "REINFORCEMENT_SHAPE" in errors(run(validator, tmp_path, edited(explicit)))

    def around(data):
        _reinforced(data)["reinforcement"]["layers"] = [{"side": "perimeter", "count": 8, "diameter": 0.02}]

    assert "REINFORCEMENT_PERIMETER" in errors(run(validator, tmp_path, edited(around)))

    def no_count(data):
        _reinforced(data)["reinforcement"]["layers"] = [{"side": "left", "spacing": 0.1, "diameter": 0.012}]

    assert errors(run(validator, tmp_path, edited(no_count))), "bars at a side need a count (schema)"

    def missing(data):
        _reinforced(data)["reinforcement"]["material"] = "0198c0de-0000-7000-8000-00000000ffff"

    assert errors(run(validator, tmp_path, edited(missing))), "the Material must exist"


def _reinforced_slab(data, own=None, thickness=0.3, **keys):
    model = data["structural/model.json"]
    steel = model["materials"][0]
    steel.setdefault("general", {})["category"] = "reinforcement"
    nodes = []
    for k, (x, y) in enumerate(((0, 50), (4, 50), (4, 53), (0, 53))):
        nodes.append(f"20000000-0000-4000-8000-0000000001{k:02d}")
        model["nodes"].append({"id": nodes[-1], "type": "Node", "number": 101 + k, "position": [x, y, 0]})
    r = {"material": steel["id"], "cover_top": 0.035, "cover_bottom": 0.035,
         "layers": [{"face": "bottom", "diameter": 0.016, "spacing": 0.15}, {"face": "bottom", "angle": 90, "diameter": 0.012, "spacing": 0.15}]}
    r.update(keys)
    prop = "20000000-0000-4000-8000-000000000110"
    model["shell_properties"] = [{"id": prop, "type": "ShellProperty", "number": 1, "element_type": "shell", "material": steel["id"],
                                  "thickness": thickness, "reinforcement": r}]
    shell = {"id": "20000000-0000-4000-8000-000000000111", "type": "Shell", "number": 900, "group": "G1", "outline": {"nodes": nodes}, "shell_property": prop}
    if own:
        shell["reinforcement"] = own | {"material": steel["id"]}
    model["shells"] = [shell]
    return model


def test_shell_reinforcement(validator, tmp_path):
    found = {"REINFORCEMENT_MATERIAL", "REINFORCEMENT_THICKNESS", "SCHEMA"}
    report = run(validator, tmp_path, edited(lambda d: _reinforced_slab(d)))
    assert not found & (errors(report) | warnings(report)), report.to_text()

    def steel(data):
        _reinforced_slab(data)["materials"][0]["general"]["category"] = "steel"

    assert "REINFORCEMENT_MATERIAL" in warnings(run(validator, tmp_path, edited(steel)))
    # 35 + 16 + 12 = 63 mm: it fits in 63 mm and not in 62
    assert "REINFORCEMENT_THICKNESS" not in errors(run(validator, tmp_path, edited(lambda d: _reinforced_slab(d, thickness=0.063))))
    assert "REINFORCEMENT_THICKNESS" in errors(run(validator, tmp_path, edited(lambda d: _reinforced_slab(d, thickness=0.062))))
    own = {"cover_top": 0.03, "cover_bottom": 0.03, "layers": [{"face": "top", "diameter": 0.02, "spacing": 0.1, "axis_distance": 0.31}]}
    assert "REINFORCEMENT_THICKNESS" in errors(run(validator, tmp_path, edited(lambda d: _reinforced_slab(d, own=own))))
    assert "SCHEMA" in errors(run(validator, tmp_path, edited(lambda d: _reinforced_slab(d, layers=[{"face": "left", "diameter": 0.02, "spacing": 0.1}]))))


def test_shell_reinforcement_on_a_thickness_field(validator, tmp_path):
    def field(least):
        def edit(data):
            _reinforced_slab(data)["shells"][0]["thickness_field"] = [
                {"point": [0, 50, 0], "thickness": 0.3}, {"point": [4, 50, 0], "thickness": least}, {"point": [0, 53, 0], "thickness": 0.3}]
        return edited(edit)

    assert "REINFORCEMENT_THICKNESS" not in errors(run(validator, tmp_path, field(0.07)))
    assert "REINFORCEMENT_THICKNESS" in errors(run(validator, tmp_path, field(0.05)))


def test_shell_layers_lie_as_the_specification_says():
    from osmf_validator.rules import shell_layers

    layers = shell_layers({"cover_top": 0.03, "cover_bottom": 0.035, "links": {"diameter": 0.008, "spacing_x": 0.3, "spacing_y": 0.3}, "layers": [
        {"face": "bottom", "diameter": 0.016, "spacing": 0.15}, {"face": "bottom", "angle": 180, "diameter": 0.012, "spacing": 0.15},
        {"face": "bottom", "angle": 90, "diameter": 0.012, "spacing": 0.15}, {"face": "bottom", "diameter": 0.02, "spacing": 0.15},
        {"face": "top", "angle": 90, "diameter": 0.01, "spacing": 0.1, "axis_distance": 0.05}, {"face": "top", "diameter": 0.01, "spacing": 0.1}]})
    axis = {x["index"]: round(1000 * x["axis"], 6) for x in layers}
    # by hand: 35 + 8 = 43 mm to the first level; the second layer lies between the bars of the first
    assert axis == {0: 51, 1: 49, 2: 65, 3: 81, 4: 50, 5: 60}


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


# ---------------------------------------------------------------------------
# Rules on calculations, States, Beams and Constraints


def uid(k):
    return f"90000000-0000-4000-8000-{k:012d}"


def analysis_case(k):
    return {"id": uid(k), "type": "AnalysisCase", "number": k, "name": f"Case {k}", "loads": [{"loadcase": mm.LC, "factor": 1.0}]}


def analysis_task(k, cases, **more):
    return {"id": uid(k), "type": "AnalysisTask", "number": k, "name": f"Task {k}", "analysis_model": mm.AM,
            "analysis_type": {"kind": "linear_static"}, "cases": cases, **more}


def structural_state(k, **more):
    return {"id": uid(k), "type": "StructuralState", "number": k, "name": f"State {k}", "deltas": [], **more}


def staged(d, states, cases):
    d["structural/model.json"]["structural_states"] = states
    task = d["calculations/calculations.json"]["analysis_tasks"][0]
    del task["cases"]
    task["analysis_type"] = {"kind": "staged", "stages": [{"state": s["id"], "case": c} for s, c in zip(states, cases)]}
    d["calculations/calculations.json"]["analysis_cases"].append(analysis_case(11))


def constraint(k, target, dofs=("x", "y", "z"), **more):
    return {"id": uid(k), "type": "Constraint", "number": k, "group": "G1", "topology": "point_to_point", "coupling": "equal",
            "coordinate_system": "global", "dofs": {d: "coupled" for d in dofs}, "source": {"node": uid(51)},
            "target": {"node": target}, **more}


def with_constraints(d, *items):
    s = d["structural/model.json"]
    s["nodes"] += [{"id": uid(51 + k), "type": "Node", "number": 51 + k, "position": [k, 5, 0]} for k in range(2)]
    s["constraints"] = list(items)


def rule_case(name):
    """The faulty and the nearly equal correct edit of each rule."""
    calc, struct = "calculations/calculations.json", "structural/model.json"

    def initial(d, back):
        d[calc]["analysis_cases"].append(analysis_case(11))
        d[calc]["analysis_tasks"].append(analysis_task(12, [uid(11)], initial_case=mm.CASE))
        if back:
            d[calc]["analysis_tasks"][0]["initial_case"] = uid(11)

    def combination(d, terms, extra=()):
        d[calc]["combinations"][0]["terms"] = terms
        d[calc]["combinations"] += extra

    def other(terms):
        return [{"id": uid(13), "type": "Combination", "number": 13, "name": "C", "terms": terms}]

    def envelopes(first, second):
        return [{"id": uid(k), "type": "Envelope", "number": k, "name": f"E{k}", "members": members}
                for k, members in ((18, first), (17, second))]

    def loadcase(d, lc):
        d[struct]["loadcases"].append({"id": uid(14), "type": "Loadcase", "number": 14, "name": "L", "category": "variable"})
        d[calc]["analysis_cases"][0]["loads"].append({"loadcase": lc, "factor": 1.0})

    def second_task(d, case):
        d[calc]["analysis_cases"].append(analysis_case(11))
        d[calc]["analysis_tasks"].append(analysis_task(12, [case]))

    def taper(d, kind):
        shapes = {"rectangle": {"kind": "rectangle", "h": 0.5, "b": 0.2}, "circle": {"kind": "circle", "d": 0.3}}
        for k, shape in ((15, "rectangle"), (16, kind)):
            d[struct]["sections"].append({"id": uid(k), "type": "Section", "number": k, "name": shape,
                                          "definition": "parametric", "shape": dict(shapes[shape])})
        d[struct]["beam_properties"][0].update(section_i=uid(15), section_j=uid(16))

    tree = [structural_state(21), structural_state(22, parent=uid(21))]
    return {
        "INITIAL_CASE_CYCLE": (lambda d: initial(d, True), lambda d: initial(d, False)),
        "COMBINATION_CYCLE": (
            lambda d: combination(d, [{"either": [{"case": mm.CASE}, {"combination": uid(13)}]}], other([{"combination": mm.COMB}])),
            lambda d: combination(d, [{"either": [{"case": mm.CASE}, {"combination": uid(13)}]}], other([{"case": mm.CASE}])),
        ),
        "COMBINATION_RANGE": (
            lambda d: combination(d, [{"all": [{"case": mm.CASE, "factor": [1.35, 1.0]}]}]),
            lambda d: combination(d, [{"all": [{"case": mm.CASE, "factor": [1.0, 1.35]}]}]),
        ),
        "COMBINATION_SUB_RESULTS": (
            lambda d: d[calc]["analysis_tasks"][0].update(analysis_type={"kind": "modal", "modes": 3}),
            lambda d: None,
        ),
        "ENVELOPE_CYCLE": (
            lambda d: d[calc].update(envelopes=envelopes([{"envelope": uid(17)}], [{"case": mm.CASE}, {"envelope": uid(18)}])),
            lambda d: d[calc].update(envelopes=envelopes([{"case": mm.CASE}], [{"case": mm.CASE}, {"envelope": uid(18)}])),
        ),
        "CASE_LOADCASE_TWICE": (lambda d: loadcase(d, mm.LC), lambda d: loadcase(d, uid(14))),
        "CASE_IN_TWO_TASKS": (lambda d: second_task(d, mm.CASE), lambda d: second_task(d, uid(11))),
        "STAGE_CASE_TWICE": (lambda d: staged(d, tree, [mm.CASE, mm.CASE]), lambda d: staged(d, tree, [mm.CASE, uid(11)])),
        "STAGE_STATE_ORDER": (
            lambda d: staged(d, [structural_state(21), structural_state(22)], [mm.CASE, uid(11)]),
            lambda d: staged(d, tree, [mm.CASE, uid(11)]),
        ),
        "STATE_CYCLE": (
            lambda d: d[struct].update(structural_states=[structural_state(21, parent=uid(22)), tree[1]]),
            lambda d: d[struct].update(structural_states=tree),
        ),
        "BEAM_NODES": (
            lambda d: d[struct]["beams"][0].update(node_j=mm.N1),
            lambda d: None,
        ),
        "TAPER_SECTIONS": (lambda d: taper(d, "circle"), lambda d: taper(d, "rectangle")),
        "CONSTRAINT_TARGET_TWICE": (
            lambda d: with_constraints(d, constraint(61, uid(52)), constraint(62, uid(52), ("z", "xx"))),
            lambda d: with_constraints(d, constraint(61, uid(52)), constraint(62, uid(52), ("xx",))),
        ),
    }[name]


@pytest.mark.parametrize("code", [
    "INITIAL_CASE_CYCLE", "COMBINATION_CYCLE", "ENVELOPE_CYCLE", "COMBINATION_RANGE", "COMBINATION_SUB_RESULTS", "CASE_LOADCASE_TWICE",
    "CASE_IN_TWO_TASKS", "STAGE_CASE_TWICE", "STAGE_STATE_ORDER", "STATE_CYCLE", "BEAM_NODES", "TAPER_SECTIONS",
    "CONSTRAINT_TARGET_TWICE",
])
def test_rule(validator, tmp_path, code):
    faulty, correct = rule_case(code)
    expected = errors(run(validator, tmp_path / "correct", edited(correct)))
    assert code not in expected
    assert errors(run(validator, tmp_path / "faulty", edited(faulty))) == expected | {code}


def test_beam_with_coinciding_end_nodes(validator, tmp_path):
    data = edited(lambda d: d["structural/model.json"]["nodes"][1].update(position=[0, 0, 5e-7]))
    assert "BEAM_NODES" in errors(run(validator, tmp_path, data))


def test_constraint_dofs_in_other_axes_are_not_compared(validator, tmp_path):
    """Local x of one Constraint is not global x of another, but all three translations hold any direction."""
    local = constraint(62, uid(52), ("x",), coordinate_system="local")
    one = edited(lambda d: with_constraints(d, constraint(61, uid(52), ("x",)), local))
    assert "CONSTRAINT_TARGET_TWICE" not in errors(run(validator, tmp_path / "one", one))
    three = edited(lambda d: with_constraints(d, constraint(61, uid(52)), local))
    assert "CONSTRAINT_TARGET_TWICE" in errors(run(validator, tmp_path / "three", three))


# ---------------------------------------------------------------------------
# Unexpected JSON types


def _paths(value, path=()):
    if path:
        yield path
    items = value.items() if isinstance(value, dict) else enumerate(value) if isinstance(value, list) else ()
    for k, v in items:
        yield from _paths(v, path + (k,))


@pytest.mark.parametrize("wrong", ["x", 7, [], None], ids=["text", "number", "list", "null"])
@pytest.mark.parametrize("file", list(mm.contents()), ids=["project", "structural", "analysis", "calculations"])
def test_wrong_type_gives_findings_not_a_traceback(validator, file, wrong):
    """Every value of the package in turn gets another type; the model is checked without writing a package."""
    from osmf_validator.findings import Report
    from osmf_validator.model import Model

    base = mm.contents()
    domains = {f: mm.DOMAINS.get(f, "analysis") for f in base}
    for path in _paths(base[file]):
        data = mm.contents()
        parent = data[file]
        for k in path[:-1]:
            parent = parent[k]
        parent[path[-1]] = wrong
        report, model = Report(), Model()
        for f, content in data.items():
            if f == file:
                validator._check_domain_file(report, f, domains[f], content)
            model.add_file(f, domains[f], content)
        validator._check_model(model, report, strict=True)


def test_one_invalid_object_does_not_hide_the_findings_on_others(validator, tmp_path):
    def edit(d):
        combs = d["calculations/calculations.json"]["combinations"]
        combs.append({"id": uid(13), "type": "Combination", "number": 13, "name": "C", "terms": [{"case": mm.CASE, "factor": [2, 1]}]})
        combs[0]["terms"] = 7

    found = errors(run(validator, tmp_path, edited(edit)))
    assert {"SCHEMA", "COMBINATION_RANGE"} <= found and "RULE_NOT_CHECKED" not in found


def test_a_rule_that_fails_is_a_finding():
    from osmf_validator.findings import Report

    def check_x(model):
        return model["missing"]

    report = Report()
    report.guard(check_x, {})
    assert errors(report) == {"RULE_NOT_CHECKED"} and "check_x" in report.findings[0].message


# ---------------------------------------------------------------------------
# Alignments [GM4, GM5, TR11]


def alignment_example():
    """The Alignment of the geometry example and the Carriageway along it, as one set of data."""
    from tests.examples import EXAMPLES

    geometry = json.loads((EXAMPLES / "geometry.example.json").read_text())
    traffic = json.loads((EXAMPLES / "traffic.example.json").read_text())
    return {"alignments": geometry["alignments"]}, {"carriageways": traffic["carriageways"][1:]}


@pytest.mark.parametrize("edit, code", [
    (lambda a, c: None, None),
    (lambda a, c: a.update(profile=[{"station": 0, "z": 1.0}]), None),
    (lambda a, c: c["alignment"].update({"from": 1040.0, "to": 1000.0}), None),
    (lambda a, c: a["profile"].reverse(), "ALIGNMENT_PROFILE"),
    (lambda a, c: a["profile"][-1].update(station=1129.0), "ALIGNMENT_PROFILE"),
    (lambda a, c: a["profile"][0].update(curve_length=5.0), "ALIGNMENT_PROFILE"),
    (lambda a, c: a["profile"][1].update(curve_length=130.0), "ALIGNMENT_PROFILE"),
    (lambda a, c: c["alignment"].update({"to": 1131.0}), "CARRIAGEWAY_STATIONS"),
    (lambda a, c: c["alignment"].update({"to": 1000.0}), "CARRIAGEWAY_STATIONS"),
    (lambda a, c: c.update(axis=[[0, 0, 0], [1, 0, 0]]), "SCHEMA"),
    (lambda a, c: c.pop("alignment"), "SCHEMA"),
    (lambda a, c: a["segments"][2].update(radius=0), "SCHEMA"),
    (lambda a, c: a["segments"][0].update(length=0), "SCHEMA"),
    (lambda a, c: a["segments"][0].update(radius=5.0), "SCHEMA"),
])
def test_alignment(validator, tmp_path, edit, code):
    geometry, traffic = alignment_example()
    edit(geometry["alignments"][0], traffic["carriageways"][0])
    files = [tmp_path / "geometry.json", tmp_path / "traffic.json"]
    for f, data in zip(files, (geometry, traffic)):
        f.write_text(json.dumps(data))
    assert errors(validator.validate_paths(files)) == ({code} if code else set())


def test_carriageway_refers_to_an_alignment(validator, tmp_path):
    _, traffic = alignment_example()
    traffic["carriageways"][0]["alignment"]["alignment"] = traffic["carriageways"][0]["id"]
    f = tmp_path / "traffic.json"
    f.write_text(json.dumps(traffic))
    assert "REF_WRONG_TYPE" in errors(validator.validate_paths([f]))


# ---------------------------------------------------------------------------
# Workflow [W1-W10]


def workflow_package(tmp_path, edit=None, model_edit=None, listed=True):
    """The minimal package with a text Task that made its model, a modelling Task with an input file and a calculation."""
    import hashlib

    sha = lambda b: hashlib.sha256(b).hexdigest()
    folder = tmp_path / "wf"
    with zipfile.ZipFile(mm.build_package(tmp_path / "zip")) as zf:
        zf.extractall(folder)
    model_file = folder / "structural" / "model.json"
    left = sha(model_file.read_bytes())
    source = "extensions/vendor_x/deck.json"
    (folder / source).parent.mkdir(parents=True)
    (folder / source).write_bytes(b"{}")
    run = lambda at, **more: {"status": "done", "run_at": at, "structural_model": left, **more}
    tasks = [
        {"id": uid(71), "type": "Task", "number": 1, "name": "Deck", "kind": "modelling", "input": [source],
         "last_run": run("2026-12-01T10:00:00Z", input=[{"path": source, "sha256": sha(b"{}")}], structural_model="0" * 64)},
        {"id": uid(72), "type": "Task", "number": 2, "name": "Beam", "kind": "text", "text": "beam 1",
         "last_run": run("2026-12-01T11:30:00+01:00", input=[{"sha256": sha(b"beam 1")}], created={"beams:1": uid(99)})},
        {"id": uid(73), "type": "Task", "number": 3, "name": "Run", "kind": "linear_static", "target": mm.TASK},
    ]
    items = [{"id": uid(70), "type": "Group", "number": 4, "name": "All", "items": tasks}]
    if edit:
        edit(items[0], *tasks)
    if model_edit:
        model_file.write_text(model_file.read_text() + " ")
    (folder / "workflow").mkdir()
    (folder / "workflow" / "workflow.json").write_text(json.dumps({"items": items}))
    manifest = json.loads((folder / "manifest.json").read_text())
    manifest["extensions"] = {"vendor_x": {"version": "1", "required": False}}
    manifest["external"] = []
    manifest["files"] = [f for f in manifest["files"] if f["path"] != "structural/model.json"]
    for path, domain in (("structural/model.json", "structural"), ("workflow/workflow.json", "workflow"), (source, "extension")):
        if listed or path != source:
            manifest["files"].append({"path": path, "domain": domain, "sha256": sha((folder / path).read_bytes())})
    (folder / "manifest.json").write_text(json.dumps(manifest))
    return folder


@pytest.mark.parametrize("edit, expected", [
    (None, set()),
    (lambda g, deck, beam, calc: beam.update(text="beam 2"), {"WORKFLOW_OUTDATED"}),
    (lambda g, deck, beam, calc: beam.update(text="beam 2", active=False), {"WORKFLOW_MODEL_CHANGED"}),  # then Task 1 is the latest
    (lambda g, deck, beam, calc: (beam.update(text="beam 2"), g.update(active=False)), set()),
    (lambda g, deck, beam, calc: deck["last_run"]["input"][0].update(sha256="1" * 64), {"WORKFLOW_OUTDATED"}),
    (lambda g, deck, beam, calc: deck.update(input=[]), {"WORKFLOW_OUTDATED"}),
    (lambda g, deck, beam, calc: deck["last_run"].update(run_at="2026-12-01T10:30:01Z"), {"WORKFLOW_MODEL_CHANGED"}),
    (lambda g, deck, beam, calc: beam["last_run"].update(run_at="2026-12-01T11:30:00"), {"WORKFLOW_RUN_AT", "WORKFLOW_MODEL_CHANGED"}),
    (lambda g, deck, beam, calc: calc.update(kind="modal"), {"WORKFLOW_TARGET"}),
    (lambda g, deck, beam, calc: calc.pop("target"), {"SCHEMA"}),
    (lambda g, deck, beam, calc: calc.update(target=mm.CASE), {"REF_WRONG_TYPE"}),
    (lambda g, deck, beam, calc: calc.update(kind="magic"), {"WORKFLOW_KIND"}),
    (lambda g, deck, beam, calc: calc.update(kind="sofistik.aqua"), set()),
    (lambda g, deck, beam, calc: calc.update(number=4), {"NUMBER_DUPLICATE"}),
    (lambda g, deck, beam, calc: g.pop("items"), {"SCHEMA"}),
])
def test_workflow(validator, tmp_path, edit, expected):
    report = validator.validate_paths([workflow_package(tmp_path, edit)])
    assert {f.code for f in report.findings} == expected, report.to_text()


def test_workflow_model_changed_by_hand(validator, tmp_path):
    report = validator.validate_paths([workflow_package(tmp_path, model_edit=True)])
    assert [(f.severity, f.code) for f in report.findings] == [("info", "WORKFLOW_MODEL_CHANGED")]


def test_workflow_input_must_be_listed(validator, tmp_path):
    assert "WORKFLOW_INPUT" in errors(validator.validate_paths([workflow_package(tmp_path, listed=False)]))


def test_kinds_are_those_of_the_schemas(validator):
    from osmf_validator.model import ANALYSIS_KINDS

    docs = validator.schemas.docs
    kinds = {k["properties"]["kind"]["const"] for k in docs["calculations"]["$defs"]["AnalysisType"]["oneOf"]}
    assert ANALYSIS_KINDS == kinds == set(docs["workflow"]["$defs"]["Task"]["if"]["properties"]["kind"]["enum"])


def test_rectangular_hollow_with_an_inner_corner_radius(validator, tmp_path):
    def edit(data):
        sec = data["structural/model.json"]["sections"][0]
        sec.update(definition="parametric", shape={"kind": "rectangular_hollow", "h": 0.1, "b": 0.1, "t_w": 0.008, "t_f": 0.008, "r": 0.012, "r_i": 0.008})
        sec.pop("properties")

    assert "SCHEMA" not in errors(run(validator, tmp_path, edited(edit)))


def test_patch_has_four_edges_and_no_openings(validator, tmp_path):
    def patch(corners, openings=None):
        def edit(data):
            shell = _reinforced_slab(data)["shells"][0]
            nodes = shell["outline"]["nodes"]
            shell["surface"] = {"kind": "patch"}
            shell["outline"]["nodes"] = nodes[:corners]
            if openings is not None:
                shell["openings"] = [{"nodes": nodes[:3]}] * openings
        return run(validator, tmp_path, edited(edit))

    assert "SCHEMA" not in errors(patch(4))
    assert "SCHEMA" not in errors(patch(4, 0))
    assert "SCHEMA" in errors(patch(3))
    assert "SCHEMA" in errors(patch(4, 1))


# ---------------------------------------------------------------------------
# Couplings with more than two source nodes [AM21]


def _coupled(weights, target=(2.0, 0.0, 0.0), coupling="equal"):
    """A node at `target`, coupled to four nodes around (2, 0, 0)."""

    def edit(data):
        a = data[f"analysis/{mm.AM}.json"]
        nodes = a["analysis_nodes"]
        ids = [f"0000aa21-0000-4000-8000-{k:012d}" for k in range(5)]
        around = [[2.0, 1.0, 0.0], [2.0, -1.0, 0.0], [2.0, 0.0, 1.0], [2.0, 0.0, -1.0]]
        for key, new in (("id", ids), ("number", list(range(901, 906))), ("position", [*around, list(target)])):
            nodes[key].extend(new)
        for key, values in nodes.items():
            if isinstance(values, list):
                values.extend([None] * (len(nodes["id"]) - len(values)))
        a["analysis_couplings"] = [
            {"id": "0000aa21-0000-4000-8000-000000000009", "type": "AnalysisCoupling", "number": 1, "target_node": ids[4], "coupling": coupling,
             "dofs": {"x": "coupled", "y": "coupled", "z": "coupled"}, "source_nodes": [{"node": n, "weight": w} for n, w in zip(ids, weights)]}
        ]

    return edited(edit)


def test_coupling_with_four_source_nodes(validator, tmp_path):
    report = run(validator, tmp_path, _coupled([0.25, 0.25, 0.25, 0.25]))
    assert not {f.code for f in report.findings if f.code.startswith("COUPLING")} and not errors(report), report.to_text()


def test_coupling_weights_of_four_source_nodes(validator, tmp_path):
    assert "COUPLING_WEIGHTS" in errors(run(validator, tmp_path, _coupled([0.25, 0.25, 0.25, 0.2])))


def test_coupling_target_away_from_its_source_nodes(validator, tmp_path):
    report = run(validator, tmp_path, _coupled([0.25, 0.25, 0.25, 0.25], target=(2.0, 0.01, 0.0)))
    assert "COUPLING_POSITION" in warnings(report) and not errors(report), report.to_text()


def test_rigid_coupling_target_may_be_away_from_its_source_nodes(validator, tmp_path):
    report = run(validator, tmp_path, _coupled([0.25, 0.25, 0.25, 0.25], target=(2.0, 0.01, 0.0), coupling="rigid"))
    assert "COUPLING_POSITION" not in warnings(report) and not errors(report), report.to_text()


# ---------------------------------------------------------------------------
# Stresses in the corners of a Beam and envelopes of connected members [P35, P36, P37]


def _connections(edit=None):
    """The end of the Beam of the minimal package as a connection: N max is number 1, My min number 10."""
    values, governing = [None] * 20, [None] * 20
    values[0], governing[0] = 1000.0, 0
    values[9], governing[9] = -500.0, 0
    values[10] = 0.0
    data = {
        "format_version": "0.1.0", "project": mm.PROJECT, "name": "Joint envelopes", "sources": [{"id": mm.CASE, "name": "Case"}],
        "connections": [{
            "name": "Joint", "analysis_model": mm.AM,
            "members": [{"name": "E1", "beam": mm.BEAM, "element": mm.AE2, "end": "J", "position": [4, 0, 0]}],
            "values": [values], "governing": [governing],
            "situations": [{"name": "E1-1", "terms": [{"case": mm.CASE, "factor": 1.35}], "forces": [[1000.0, 0, 0, 0, -500.0, 0]]}],
        }],
    }
    if edit:
        edit(data)
    return data


def _run_connections(validator, tmp_path, edit=None):
    text = json.dumps(_connections(edit)).encode()
    (tmp_path / "joint.json").write_bytes(text)

    def add(manifest):
        manifest["external"].append({"path": "joint.json", "kind": "connection_envelopes", "sha256": hashlib.sha256(text).hexdigest()})

    return run(validator, tmp_path, manifest_edit=add)


def test_connection_envelopes_are_clean(validator, tmp_path):
    report = _run_connections(validator, tmp_path)
    assert report.findings == [], report.to_text()


def test_connection_envelopes_have_twenty_numbers(validator, tmp_path):
    assert "SCHEMA" in errors(_run_connections(validator, tmp_path, lambda d: d["connections"][0]["values"][0].pop()))


def test_connection_envelopes_rows_and_references(validator, tmp_path):
    def edit(d):
        c = d["connections"][0]
        c["situations"][0]["terms"][0]["case"] = mm.COMB
        c["governing"][0][1] = 0  # number 2 has no value

    assert {"REF_WRONG_TYPE", "CONNECTION_GOVERNING"} <= errors(_run_connections(validator, tmp_path, edit))
    assert "CONNECTION_ROWS" in errors(_run_connections(validator, tmp_path, lambda d: d["connections"][0]["values"].append([None] * 20)))


def test_corner_stress_of_a_case(validator, tmp_path):
    """It follows from beam_force, so that it is not stored in a Case."""
    h5py = pytest.importorskip("h5py")
    smf = mm.build_package(tmp_path)
    with h5py.File(tmp_path / "minimal.smr", "a") as f:
        case = f[f"cases/{mm.CASE}"]
        q = case.create_group("beam_corner_stress")
        for k, v in case["beam_force"].attrs.items():
            q.attrs[k] = v
        q.attrs["components"], q.attrs["units"] = "c1 c2 c3 c4", "Pa Pa Pa Pa"
        q.create_dataset("values", data=case["beam_force/values"][()][..., :4], chunks=True, shuffle=True, compression="gzip")
    codes = warnings(validator.validate_paths([smf]))
    assert "SMR_CORNER_STRESS" in codes and "SMR_UNKNOWN_QUANTITY" not in codes
