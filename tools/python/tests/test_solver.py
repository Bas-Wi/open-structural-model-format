"""The reference solver against its fast benchmarks. The full set: python -m benchmarks.run"""
import pytest

pytest.importorskip("scipy")

from benchmarks import cables, concrete, staged, contact, dynamics, nonlinear, shells, solids  # noqa: E402

FAST = [solids.patch_test, solids.thermal_block, solids.hanging_bar, contact.cantilever_gap, contact.beam_liftoff,
        contact.stacked_blocks, shells.membrane_cantilever, shells.plate_buckling, nonlinear.truss_snap,
        nonlinear.plastic_bar, nonlinear.plastic_shell, nonlinear.plastic_frames, nonlinear.plastic_beam, nonlinear.plastic_cylinder, dynamics.beam_frequencies,
        dynamics.nafems_fv52, dynamics.nafems_deep_beam, dynamics.sdof_and_spectrum, concrete.tendon_losses,
        concrete.prestressed_beam, concrete.shrinkage_table, concrete.rc_section, concrete.long_term_losses, concrete.rc_beam, staged.composite_girder, cables.catenary_level,
        cables.cable_point_load, cables.stay_pretension, staged.span_by_span, staged.temporary_prop, staged.free_creep_and_shrinkage,
        staged.restrained_shrinkage, staged.made_continuous]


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
    files = sorted(OUT.glob("solid-selfweight-*.smf")) + sorted(OUT.glob("cable-*.smf")) + sorted(OUT.glob("staged-*.smf")) + sorted(OUT.glob("concrete-rc-beam-*.smf")) + sorted(OUT.glob("concrete-pt-fibres-*.smf"))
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
