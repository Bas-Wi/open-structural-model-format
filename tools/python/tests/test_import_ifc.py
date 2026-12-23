"""Tests of the Node merging of the importers and of the IFC geometry, on small models made here."""

from __future__ import annotations

import itertools

import numpy as np
import pytest

from osmf_import import ifc as I
from osmf_import.nodes import Nodes
from osmf_validator import Validator


def test_points_on_both_sides_of_a_rounding_limit_share_a_node():
    nodes = Nodes(1e-3, I._uid)
    a = nodes.at([0.00149, 0, 0])
    assert nodes.at([0.00151, 0, 0]) == a
    assert nodes.at([0.0026, 0, 0]) != a
    assert len(nodes.items) == 2


def test_nodes_are_at_least_the_tolerance_apart_and_unique():
    nodes = Nodes(1.0, I._uid)
    points = np.random.default_rng(1).uniform(-3, 3, (400, 3))
    for p in points:
        nodes.at(p)
    assert len({n["id"] for n in nodes.items}) == len(nodes.items) < 400
    assert min(np.linalg.norm(a - b) for a, b in itertools.combinations(nodes.points, 2)) > 1.0
    assert all(min(np.linalg.norm(p - q) for q in nodes.points) <= 1.0 for p in points)


def test_loose_ends():
    nodes = Nodes(1e-3, I._uid)
    a, b, c, d = (nodes.at([x, 0, 0]) for x in (0, 1, 1.003, 2))
    assert nodes.loose_ends([(a, b), (c, d)]) == 2
    assert nodes.loose_ends([(a, b), (b, d)]) == 0
    assert nodes.loose_ends([(b, c)]) == 0  # the two ends of one short element


# ---------------------------------------------------------------------------
# IFC


@pytest.fixture
def ifc():
    ifcopenshell = pytest.importorskip("ifcopenshell")
    f = ifcopenshell.file(schema="IFC4")
    unit = f.create_entity("IfcSIUnit", UnitType="LENGTHUNIT", Prefix="MILLI", Name="METRE")
    f.create_entity("IfcProject", GlobalId=ifcopenshell.guid.new(), Name="Test",
                    UnitsInContext=f.create_entity("IfcUnitAssignment", Units=[unit]))
    f.guid = ifcopenshell.guid.new
    return f


def direction(f, v):
    return None if v is None else f.create_entity("IfcDirection", DirectionRatios=[float(x) for x in v])


def point(f, v):
    return f.create_entity("IfcCartesianPoint", Coordinates=[float(x) for x in v])


def placement(f, at=(0, 0, 0)):
    return f.create_entity("IfcAxis2Placement3D", Location=point(f, at))


def extrusion(f, length=2000.0, at=(0, 0, 0)):
    """A bar of 100 x 200 mm along z."""
    profile = f.create_entity("IfcRectangleProfileDef", ProfileType="AREA", ProfileName="R", XDim=100.0, YDim=200.0)
    return f.create_entity("IfcExtrudedAreaSolid", SweptArea=profile, Position=placement(f, at),
                           ExtrudedDirection=direction(f, (0, 0, 1)), Depth=length)


def mapped(f, item, kind="", at=(0, 0, 0), axes=(None, None, None), **scale):
    body = f.create_entity("IfcShapeRepresentation", RepresentationIdentifier="Body", Items=[item])
    op = f.create_entity(f"IfcCartesianTransformationOperator3D{kind}", LocalOrigin=point(f, at),
                         **{f"Axis{k + 1}": direction(f, a) for k, a in enumerate(axes)}, **scale)
    source = f.create_entity("IfcRepresentationMap", MappingOrigin=placement(f), MappedRepresentation=body)
    return f.create_entity("IfcMappedItem", MappingSource=source, MappingTarget=op)


def read(f, item, tmp_path):
    body = f.create_entity("IfcShapeRepresentation", RepresentationIdentifier="Body", Items=[item])
    f.create_entity("IfcBeam", GlobalId=f.guid(), Name="B1",
                    ObjectPlacement=f.create_entity("IfcLocalPlacement", RelativePlacement=placement(f)),
                    Representation=f.create_entity("IfcProductDefinitionShape", Representations=[body]))
    f.write(str(tmp_path / "m.ifc"))
    project, model, log = I.read_ifc(tmp_path / "m.ifc")
    smf = I.write_package(tmp_path / "m.smf", project, model)
    assert not Validator().validate_paths([smf]).has_errors
    return model, log


def ends(model):
    return np.array([n["position"] for n in model["nodes"]])


def test_ifc_extrusion(ifc, tmp_path):
    model, log = read(ifc, extrusion(ifc), tmp_path)
    assert ends(model) == pytest.approx(np.array([[0, 0, 0], [0, 0, 2]]))
    assert log["ignored_cuts"] == 0


def test_ifc_scale_of_a_mapped_item(ifc, tmp_path):
    model, _ = read(ifc, mapped(ifc, extrusion(ifc, at=(100, 0, 0)), at=(1000, 0, 0), Scale=1.5), tmp_path)
    assert ends(model) == pytest.approx(np.array([[1.15, 0, 0], [1.15, 0, 3]]))
    shape = model["sections"][0]["shape"]
    assert (shape["b"], shape["h"]) == pytest.approx((0.15, 0.3))


def test_ifc_non_uniform_scale_is_skipped_and_reported(ifc, tmp_path):
    model, log = read(ifc, mapped(ifc, extrusion(ifc), "nonUniform", Scale=1.0, Scale2=2.0, Scale3=1.0), tmp_path)
    assert model["beams"] == []
    assert log["skipped"] == {"IfcBeam (mapped with a non-uniform scale)": 1}


@pytest.mark.parametrize("axes, end", [
    (((0, 1, 0), (-1, 0, 0), None), (0, 0, 2)),   # Axis3 defaults to z
    (((0, 0, 1), (0, 1, 0), None), (-2, 0, 0)),   # not possible with Axis1 along z: Axis1 x Axis2
    ((None, None, (1, 0, 0)), (2, 0, 0)),
])
def test_ifc_missing_axes_of_a_mapped_item(ifc, tmp_path, axes, end):
    model, _ = read(ifc, mapped(ifc, extrusion(ifc), axes=axes), tmp_path)
    assert ends(model)[1] == pytest.approx(np.array(end))


def test_ifc_cut_is_reported(ifc, tmp_path):
    cut = ifc.create_entity("IfcBooleanResult", Operator="DIFFERENCE", FirstOperand=extrusion(ifc),
                            SecondOperand=extrusion(ifc, 100.0))
    model, log = read(ifc, cut, tmp_path)
    assert len(model["beams"]) == 1 and log["ignored_cuts"] == 1
    assert any("cuts" in m for m in log["messages"])
