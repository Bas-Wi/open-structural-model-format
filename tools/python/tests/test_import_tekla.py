"""Tests of the Tekla (TrimBIM) importer. The geometry functions are tested on solids made here. A real model is
read when OSMF_TEKLA_FILE names one; such a file is project data and is not in the repository."""

from __future__ import annotations

import os

import numpy as np
import pytest

from osmf_import import tekla as T
from osmf_validator import Validator


def angle(L=2.0, b=0.1, t=0.012):
    """An angle b x b x t of length L along x, as a solid with flat faces that all turn outward."""
    o = [(0, 0), (b, 0), (b, t), (t, t), (t, b), (0, b)]
    V = np.array([(x, y, z) for x in (0.0, L) for y, z in o])
    n = len(o)
    F = [tuple(reversed(range(n))), tuple(range(n, 2 * n))]
    F += [(a, (a + 1) % n, n + (a + 1) % n, n + a) for a in range(n)]
    return V, F, (2 * b - t) * t


def test_volume_of_a_solid_that_is_not_convex():
    V, F, area = angle()
    assert T._volume(V, F) == pytest.approx(area * 2.0, rel=1e-12)


def test_cut_at_mid_length_is_the_cross_section():
    V, F, area = angle()
    loops = T._slice(V, F, 0, 1.0)
    assert len(loops) == 1
    P, a, c = T._polygon(loops[0])
    assert len(P) == 6 and a == pytest.approx(area, rel=1e-12)
    # sharp corners: (100 * 12 * 50 + 88 * 12 * 6) / 2256 = 29.404 mm from the heel
    assert c == pytest.approx([0.0294043, 0.0294043], abs=1e-7)


def test_rivets_modelled_as_parts_are_recognised():
    assert all(T.FASTENER.match(p) for p in ("D22", "CAP35", "BAL100", "D22.5"))
    assert not any(T.FASTENER.match(p) for p in ("DIE34", "DIN12", "L140/13", "PL13*305", "UNP160"))


def test_a_file_that_is_not_trimbim_is_refused(tmp_path):
    f = tmp_path / "x.trb"
    f.write_bytes(b"not a model" * 10)
    with pytest.raises(ValueError):
        T.TrimBim(T.open_model(f))


@pytest.mark.skipif(not os.environ.get("OSMF_TEKLA_FILE"), reason="set OSMF_TEKLA_FILE to a .tekla file to run")
def test_real_model(tmp_path):
    src = os.environ["OSMF_TEKLA_FILE"]
    project, geometry, model, log = T.read_tekla(src)
    smf = tmp_path / "model.smf"
    T.write_package(smf, project, geometry, model, src)
    report = Validator().validate_paths([smf])
    assert not [f for f in report.findings if f.severity == "error"]
    ids = [o["source_id"] for o in geometry["geometry_objects"]]
    assert len(ids) == len(set(ids))
    c = log["volume_check"]
    assert c["within_2_percent"] >= 0.9 * c["parts"]
    assert abs(c["volume_model"] - c["volume_tekla"]) <= 0.02 * c["volume_tekla"]
