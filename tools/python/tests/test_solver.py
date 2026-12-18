"""The reference solver against its fast benchmarks. The full set: python -m benchmarks.run"""
import pytest

pytest.importorskip("scipy")

from benchmarks import cables, concrete, staged, contact, dynamics, nonlinear, rivets, shells, solids, submodel, surface, traffic, warping  # noqa: E402

FAST = [solids.patch_test, solids.thermal_block, solids.hanging_bar, contact.cantilever_gap, contact.beam_liftoff,
        contact.stacked_blocks, shells.membrane_cantilever, shells.plate_buckling, shells.nafems_le2, shells.nafems_le5, shells.twisted_beam, shells.simply_supported_plate, shells.solid_shell_patch_test, shells.solid_shell_plate, shells.solid_shell_twisted_beam, warping.warping_constant, warping.warping_cantilever, warping.warping_channel,
        warping.warping_distributed_torque, warping.torsional_frequency, warping.lateral_torsional_buckling, nonlinear.truss_snap,
        nonlinear.plastic_bar, nonlinear.plastic_shell, nonlinear.plastic_frames, nonlinear.plastic_beam, nonlinear.plastic_cylinder, dynamics.beam_frequencies,
        dynamics.nafems_fv2, dynamics.nafems_fv52, dynamics.nafems_deep_beam, dynamics.sdof_and_spectrum, concrete.tendon_losses,
        concrete.prestressed_beam, concrete.shrinkage_table, concrete.rc_section, concrete.long_term_losses, concrete.rc_beam, staged.composite_girder, traffic.influence_lines, traffic.influence_surface, traffic.traffic_one_lane, traffic.traffic_lanes, traffic.combinations, traffic.free_loads, submodel.shell_to_shell, submodel.beam_to_shell, submodel.beam_to_solid, cables.catenary_level,
        cables.cable_point_load, cables.stay_pretension, staged.span_by_span, staged.temporary_prop, staged.free_creep_and_shrinkage,
        staged.restrained_shrinkage, staged.made_continuous, contact.friction_block, contact.friction_bar, surface.solid_on_solid, surface.shell_on_solid, surface.solid_on_shell, surface.shell_on_shell, surface.leaf_springs, surface.leaf_springs_members, surface.contact_region, surface.sliding_block, surface.self_contact, surface.beam_on_plate, surface.beam_on_plate_members, surface.crossing_beams, surface.edge_on_plate, surface.edge_on_plate_members, rivets.rivet_rows, rivets.hole_in_strip, rivets.pin_loaded_hole, rivets.riveted_web]


@pytest.mark.parametrize("bench", FAST, ids=lambda f: f.__name__)
def test_benchmark(bench):
    bad = [r for r in bench() if not r["ok"]]
    assert not bad, "\n".join(f"{r['benchmark']}: {r['quantity']} = {r['value']:.6g}, expected {r['target']:.6g}" for r in bad)


def test_benchmark_packages_are_valid_osmf(tmp_path):
    from osmf_validator.validate import Validator
    solids.hanging_bar()
    from benchmarks.common import OUT
    cables.stay_pretension()
    staged.span_by_span()
    shells.nafems_le2()
    shells.twisted_beam()
    shells.solid_shell_plate()
    warping.warping_cantilever()
    files = sorted(OUT.glob("warping-cantilever-*.smf")) + sorted(OUT.glob("nafems-le2-*.smf")) + sorted(OUT.glob("shell-twisted-beam-*.smf")) + sorted(OUT.glob("solid-shell-plate-*.smf")) + sorted(OUT.glob("solid-selfweight-*.smf")) + sorted(OUT.glob("cable-*.smf")) + sorted(OUT.glob("staged-*.smf")) + sorted(OUT.glob("concrete-rc-beam-*.smf")) + sorted(OUT.glob("concrete-pt-fibres-*.smf"))
    assert files
    report = Validator().validate_paths(files)
    assert not [f for f in report.findings if f.severity == "error"]


def test_concrete_curves_tangent():
    """The tangent of each concrete law is the derivative of its stress; the 3.1.5 curve peaks at f_cm at eps_c1."""
    import numpy as np
    from osmf_solver import fibre
    E = 3.3e10
    for kind in ("no_tension", "parabola_rectangle", "en1992_nonlinear"):
        f = fibre.concrete_curve({"strength": {"f_ck": 30e6}, "extensions": {"osmf_solver": {"concrete_law": kind, "f_cd": 20e6}}}, E)
        e = np.linspace(1e-5, 1.9e-3, 40)
        s, t = f(e)
        d = 1e-9
        fd = (f(e + d)[0] - f(e - d)[0]) / (2 * d)
        assert np.allclose(t, fd, rtol=1e-5), kind
    f = fibre.concrete_curve({"strength": {"f_ck": 30e6}}, E)
    ec1 = 0.7 * 38 ** 0.31 * 1e-3
    assert abs(f(np.array([ec1]))[0][0] / 38e6 - 1) < 1e-12
    assert abs(f(np.array([1e-9]))[1][0] / (1.05 * E) - 1) < 1e-4


def test_geometry_section_with_bars():
    """Transformed section: a rectangle with a bar, weighted by modulus; the mass area stays that of the concrete."""
    from osmf_solver.sections import section_properties
    b, h, a, z, n = 0.3, 0.5, 1.2e-3, -0.2, 200 / 33
    sec = {"id": "s", "definition": "geometry", "geometry": {"parts": [{"outline": [[-b / 2, -h / 2], [b / 2, -h / 2], [b / 2, h / 2], [-b / 2, h / 2]]}],
                                                              "bars": [{"position": [0, z], "area": a, "material": "steel"}]}, "properties": {"i_t": 1.0}}
    p = section_properties(sec, None, lambda m: n if m else 1.0)
    A = b * h + n * a
    zc = n * a * z / A
    assert abs(p["area"] / A - 1) < 1e-12 and abs(p["centroid"][1] - zc) < 1e-15
    assert abs(p["i_y"] / (b * h ** 3 / 12 + b * h * zc ** 2 + n * a * (z - zc) ** 2) - 1) < 1e-12
    assert abs(p["area_mass"] / (b * h) - 1) < 1e-12


def test_traffic_results_are_valid_smr():
    """The .smr of an influence and of a traffic Task pass the reference validator."""
    from osmf_validator.validate import Validator
    from benchmarks.common import OUT
    traffic.influence_lines()
    traffic.traffic_lanes()
    traffic.combinations()
    assert (OUT / "solved" / "traffic-combinations_combinations.smr").exists()
    files = sorted((OUT / "solved").glob("traffic-*.smf")) + sorted((OUT / "solved").glob("traffic-*.smr"))
    assert len(files) >= 4
    report = Validator().validate_paths(files)
    assert not [f for f in report.findings if f.severity == "error"]


def test_notional_lanes():
    from osmf_solver.traffic import notional
    assert notional(5.0, None) == (1, 3.0)
    assert notional(5.7, None) == (2, 2.85)
    assert notional(11.0, None) == (3, 3.0)
    assert notional(7.4, {"rule": "fixed", "width": 3.5}) == (2, 3.5)


def test_explicit_section_centroid():
    from osmf_solver.sections import section_properties
    p = section_properties({"id": "s", "definition": "explicit", "properties": {"area": 1.0, "i_y": 1.0, "i_z": 1.0, "i_t": 1.0, "centroid": [0.0, 0.2]}})
    assert p["centroid"] == (0.0, 0.2)


def test_prescribed_displacement_of_a_coupling_source_moves_its_targets():
    """A Support Displacement Load on the source node of rigid Couplings moves the targets as a rigid body:
    u = u0 + theta x r (linear, small rotation), and a free Beam hanging on a target follows without force."""
    import numpy as np
    from osmf_solver.builder import Builder
    from benchmarks.common import Run
    B = Builder("coupling-prescribed-source")
    steel = B.material(210e9, 0.3, name="steel")
    prop = B.beam_property(steel, B.section_parametric("rectangle", h=0.1, b=0.1))
    m = B.node(0, 0, 0, support=["x", "y", "z", "xx", "yy", "zz"])
    t1, t2 = B.node(1, 0, 0), B.node(0, 0.5, 2)
    free = B.node(2, 0, 0)
    for t in (t1, t2):
        B.coupling(m, t)
    B.element("beam2", [t1, free], prop)
    B.element("beam2", [t1, t2], prop)
    u0, th = np.array([1e-3, -2e-3, 5e-4]), np.array([0.004, -0.01, 0.02])
    lc = B.loadcase("imposed", category="permanent")
    B.load("SupportDisplacementLoad", lc, node=m, values=dict(zip(("ux", "uy", "uz", "rx", "ry", "rz"), [*u0, *th])))
    B.task("linear_static", [B.case("imposed", {lc: 1.0})])
    run = Run(B)
    for nd, r in ((t1, (1, 0, 0)), (t2, (0, 0.5, 2)), (free, (2, 0, 0))):
        u = np.asarray(run.u(nd, 0), float)
        assert np.allclose(u[:3], u0 + np.cross(th, r), rtol=0, atol=1e-12), (nd, u)
        assert np.allclose(u[3:6], th, rtol=0, atol=1e-12), (nd, u)


def test_mitc4_flat_plate_equals_flat_quad4():
    """On a flat, regular mesh in bending MITC4 and the flat quad4 (MITC4 shear, displacement based bending) agree."""
    from benchmarks import shells as S
    rows = [r for r in S.nafems_le6() if "32x32" in r["benchmark"]]
    vals = {r["benchmark"].split()[2]: r["value"] for r in rows}
    assert abs(vals["mitc4"] - vals["quad4"]) < 1e-9 * abs(vals["quad4"])
