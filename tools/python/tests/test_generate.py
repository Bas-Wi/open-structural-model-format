"""Generation of an Analysis Model from a Structural Model of Beams, checked by solving it."""
import json
import math
import zipfile

import numpy as np
import pytest

pytest.importorskip("scipy")

from osmf_generate.beams import Arc, generate_package  # noqa: E402
from osmf_import.ifc import write_package  # noqa: E402
from osmf_solver.cli import solve_file  # noqa: E402
from osmf_validator.validate import Validator  # noqa: E402

U = lambda n: f"00000000-0000-4000-8000-{n:012d}"
E, A, I = 2.1e11, 0.01, 2.0e-4
L, Q, P = 8.0, 5000.0, 20000.0


def _model():
    nodes = [dict(id=U(1), type="Node", number=1, position=[0, 0, 0], support={"x": "fixed", "y": "fixed", "z": "fixed", "xx": "fixed"}),
             dict(id=U(2), type="Node", number=2, position=[L, 0, 0], support={"y": "fixed", "z": "fixed"}),
             dict(id=U(3), type="Node", number=3, position=[L / 2, 0, 0])]      # lies on the Beam: splits it
    mat = dict(id=U(10), type="Material", number=1, name="S355", general={"category": "steel"},
               properties={"elastic_modulus": E, "poisson_ratio": 0.3, "density": 0.0})
    sec = dict(id=U(11), type="Section", number=1, name="S", definition="explicit",
               properties={"area": A, "i_y": I, "i_z": I, "i_t": I})
    prop = dict(id=U(12), type="BeamProperty", number=1, element_type="beam_no_shear", material=U(10), section_i=U(11))
    beam = dict(id=U(20), type="Beam", number=1, group="G1", node_i=U(1), node_j=U(2), beam_property=U(12))
    lcs = [dict(id=U(30), type="Loadcase", number=1, name="q", category="variable"),
           dict(id=U(31), type="Loadcase", number=2, name="P", category="variable")]
    loads = [dict(id=U(40), type="BeamLineLoad", number=1, loadcase=U(30), beam=U(20), coordinate_system="global",
                  start=0.25, end=1.0, values_start={"fz": -Q}, values_end={"fz": -2 * Q}),
             dict(id=U(41), type="BeamPointLoad", number=1, loadcase=U(31), beam=U(20), coordinate_system="global",
                  positions="absolute", position=6.0, values={"fz": -P}),
             dict(id=U(42), type="NodeLoad", number=1, loadcase=U(31), node=U(3), coordinate_system="global", values={"fz": -P})]
    return dict(nodes=nodes, materials=[mat], sections=[sec], beam_properties=[prop], beams=[beam], loadcases=lcs, loads=loads)


def test_generated_model_solves_to_the_beam_formulas(tmp_path):
    src, dst = tmp_path / "s.smf", tmp_path / "a.smf"
    write_package(src, dict(id=U(99), type="Project", name="t", gravity=[0, 0, -9.81]), _model())
    log = generate_package(src, dst, max_size=1.0, add_cases=True)
    assert log["counts"]["analysis_elements"] == 8 and not log["skipped"]
    assert not [f for f in Validator().validate_paths([dst]).findings if f.severity == "error"]
    _, out, _ = solve_file(dst, tmp_path / "out", quiet=True)
    cases = [c for res in out.values() for c in res]
    am = json.loads(zipfile.ZipFile(dst).read(next(n for n in zipfile.ZipFile(dst).namelist() if n.startswith("analysis/"))))
    mid = am["analysis_nodes"]["source"].index(U(3))
    # trapezoidal load from 2 m to 8 m: midspan deflection by integration of M m / EI
    x = np.linspace(0, L, 80001)
    q = np.where(x >= 2.0, Q * (1 + (x - 2.0) / 6.0), 0.0)
    dx = x[1] - x[0]
    RA = (q * (L - x)).sum() * dx / L
    V = RA - np.cumsum(q) * dx
    M = np.cumsum(V) * dx
    m = np.where(x <= L / 2, x / 2, (L - x) / 2)
    w_q = (M * m).sum() * dx / (E * I)
    assert cases[0].u.reshape(-1, 6)[mid][2] == pytest.approx(-w_q, rel=2e-4)
    # point load at 6 m (a = 6, b = 2) and at midspan
    b = 2.0
    w_p = P * b * (L / 2) * (L ** 2 - b ** 2 - (L / 2) ** 2) / (6 * L * E * I) + P * L ** 3 / (48 * E * I)
    assert cases[1].u.reshape(-1, 6)[mid][2] == pytest.approx(-w_p, rel=1e-9)
    assert cases[1].quantities["node_reaction"]["values"].sum(axis=0)[2] == pytest.approx(2 * P)


def test_arc():
    arc = Arc(np.array([1.0, 0, 0]), np.array([math.sqrt(0.5), math.sqrt(0.5), 0]), np.array([0.0, 1, 0]))
    assert arc.length == pytest.approx(math.pi / 2)
    assert arc.point(0.5) == pytest.approx([math.sqrt(0.5), math.sqrt(0.5), 0])
    big = Arc(np.array([1.0, 0, 0]), np.array([-1.0, 0, 0]), np.array([0.0, -1, 0]))
    assert big.length == pytest.approx(1.5 * math.pi)


def test_tendon_becomes_loads_that_balance_and_give_the_camber(tmp_path):
    Lb, f, P0, Ec, b, h = 20.0, 0.4, 2.0e6, 3.3e10, 0.5, 1.2
    Ab, Ib = b * h, b * h ** 3 / 12
    nodes = [dict(id=U(1), type="Node", number=1, position=[0, 0, 0], support={"x": "fixed", "y": "fixed", "z": "fixed", "xx": "fixed"}),
             dict(id=U(2), type="Node", number=2, position=[Lb, 0, 0], support={"y": "fixed", "z": "fixed"})]
    mats = [dict(id=U(10), type="Material", number=1, name="C35/45", general={"category": "concrete"},
                 properties={"elastic_modulus": Ec, "poisson_ratio": 0.2, "density": 0.0}),
            dict(id=U(13), type="Material", number=2, name="Y1860", general={"category": "prestressing_steel"},
                 properties={"elastic_modulus": 1.95e11, "poisson_ratio": 0.3, "density": 7850.0})]
    sec = dict(id=U(11), type="Section", number=1, name="S", definition="explicit", properties={"area": Ab, "i_y": Ib, "i_z": h * b ** 3 / 12, "i_t": 0.1})
    prop = dict(id=U(12), type="BeamProperty", number=1, element_type="beam_no_shear", material=U(10), section_i=U(11))
    beam = dict(id=U(20), type="Beam", number=1, group="G1", node_i=U(1), node_j=U(2), beam_property=U(12))
    lc = dict(id=U(30), type="Loadcase", number=1, name="prestress", category="prestress")
    n = 40
    tendon = dict(id=U(50), type="Tendon", number=2, group="G1", material=U(13), area=0.0015, loadcase=U(30), jacking_force=P0, jacking_end="start",
                  path=[dict(beam=U(20), position=i / n, z=-4 * f * (i / n) * (1 - i / n)) for i in range(n + 1)])
    model = dict(nodes=nodes, materials=mats, sections=[sec], beam_properties=[prop], beams=[beam], loadcases=[lc], tendons=[tendon])
    src, dst = tmp_path / "s.smf", tmp_path / "a.smf"
    write_package(src, dict(id=U(98), type="Project", name="t", gravity=[0, 0, -9.81]), model)
    log = generate_package(src, dst, max_size=0.5, add_cases=True)
    assert log.get("tendons") == 1 and not log["skipped"]
    assert not [x for x in Validator().validate_paths([dst]).findings if x.severity == "error"]
    _, out, _ = solve_file(dst, tmp_path / "out", quiet=True)
    cr = [c for res in out.values() for c in res][0]
    am = json.loads(zipfile.ZipFile(dst).read(next(x for x in zipfile.ZipFile(dst).namelist() if x.startswith("analysis/"))))
    pos = np.array(am["analysis_nodes"]["position"])
    mid = int(np.argmin(abs(pos[:, 0] - Lb / 2)))
    camber = 5 * (8 * P0 * f / Lb ** 2) * Lb ** 4 / (384 * Ec * Ib)
    assert cr.u.reshape(-1, 6)[mid][2] == pytest.approx(camber, rel=0.01)
    assert abs(cr.quantities["node_reaction"]["values"].sum(axis=0)[2]) < 1e-6 * P0      # self-equilibrating
    bf = cr.quantities["beam_force"]
    assert bf["values"][len(bf["rows"]) // 2][0][0] == pytest.approx(-P0, rel=2e-3)


def test_arc_beam_is_segmented_and_solves_to_the_curved_beam_formula(tmp_path):
    R, Pl = 5.0, 10e3
    s = math.sqrt(0.5)
    nodes = [dict(id=U(1), type="Node", number=1, position=[0, 0, R], support={k: "fixed" for k in ("x", "y", "z", "xx", "yy", "zz")}),
             dict(id=U(2), type="Node", number=2, position=[R, 0, 0])]
    mat = dict(id=U(10), type="Material", number=1, name="S355", general={"category": "steel"},
               properties={"elastic_modulus": E, "poisson_ratio": 0.3, "density": 0.0})
    sec = dict(id=U(11), type="Section", number=1, name="S", definition="explicit", properties={"area": A, "i_y": I, "i_z": I, "i_t": I})
    prop = dict(id=U(12), type="BeamProperty", number=1, element_type="beam_no_shear", material=U(10), section_i=U(11))
    beam = dict(id=U(20), type="Beam", number=1, group="G1", node_i=U(1), node_j=U(2), beam_property=U(12),
                arc_point=[R * s, 0, R * s], arc_segmentation={"segments": 60})
    lc = dict(id=U(30), type="Loadcase", number=1, name="P", category="variable")
    load = dict(id=U(40), type="NodeLoad", number=1, loadcase=U(30), node=U(2), coordinate_system="global", values={"fx": Pl})
    model = dict(nodes=nodes, materials=[mat], sections=[sec], beam_properties=[prop], beams=[beam], loadcases=[lc], loads=[load])
    src, dst = tmp_path / "s.smf", tmp_path / "a.smf"
    write_package(src, dict(id=U(97), type="Project", name="t", gravity=[0, 0, -9.81]), model)
    log = generate_package(src, dst, add_cases=True, plane="xz")
    assert log["counts"]["analysis_elements"] == 60
    assert not [x for x in Validator().validate_paths([dst]).findings if x.severity == "error"]
    _, out, _ = solve_file(dst, tmp_path / "out", quiet=True)
    cr = [c for res in out.values() for c in res][0]
    am = json.loads(zipfile.ZipFile(dst).read(next(x for x in zipfile.ZipFile(dst).namelist() if x.startswith("analysis/"))))
    tip = am["analysis_nodes"]["source"].index(U(2))
    ref = math.pi * Pl * R ** 3 / (4 * E * I) + math.pi * Pl * R / (4 * E * A)
    assert cr.u.reshape(-1, 6)[tip][0] == pytest.approx(ref, rel=2e-3)
