"""The reference solver against its fast benchmarks. The full set: python -m benchmarks.run"""
import pytest

pytest.importorskip("scipy")

from benchmarks import cables, concrete, staged, contact, dynamics, nonlinear, shells, solids  # noqa: E402

FAST = [solids.patch_test, solids.thermal_block, solids.hanging_bar, contact.cantilever_gap, contact.beam_liftoff,
        contact.stacked_blocks, shells.membrane_cantilever, shells.plate_buckling, nonlinear.truss_snap,
        nonlinear.plastic_bar, nonlinear.plastic_shell, nonlinear.plastic_frames, nonlinear.plastic_beam, nonlinear.plastic_cylinder, dynamics.beam_frequencies,
        dynamics.nafems_fv52, dynamics.nafems_deep_beam, dynamics.sdof_and_spectrum, concrete.tendon_losses,
        concrete.prestressed_beam, concrete.shrinkage_table, concrete.rc_section, concrete.long_term_losses, cables.catenary_level,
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
    files = sorted(OUT.glob("solid-selfweight-*.smf")) + sorted(OUT.glob("cable-*.smf")) + sorted(OUT.glob("staged-*.smf"))
    assert files
    report = Validator().validate_paths(files)
    assert not [f for f in report.findings if f.severity == "error"]
