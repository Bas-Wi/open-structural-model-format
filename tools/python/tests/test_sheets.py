"""Verification sheets (osmf_sheets): units, evaluation, the PDF and the sheet driven by a solved model."""
import math

import pytest

from osmf_sheets.sheet import Sheet, SheetError, evaluate
from osmf_sheets.units import Quantity, UnitError, parse_unit

SHEET = """@title Test
# Buiging
Vloeigrens: f_y := 235[MPa]
Weerstandsmoment: W := 628.4e3[mm^3]
gamma_M0 := 1.0
Momentcapaciteit: M_c_Rd := W*f_y/gamma_M0 in kNm
M_Ed := 120[kNm]
De waarde is {M_Ed}.
Buiging: check M_Ed <= M_c_Rd
Wortel: x := sqrt(2[m]^2 + (300[mm])^2) in m
Keuze: y := if(x > 1[m], 1, 2)
Fout: z := f_y + W
"""


def test_units():
    assert parse_unit("N/mm²") == parse_unit("MPa")
    assert parse_unit("kN.m")[0] == pytest.approx(1e3)
    q = Quantity.of(235, "MPa") * Quantity.of(628.4e3, "mm^3")
    assert q.in_unit("kNm")[0] == pytest.approx(147.674)
    assert (Quantity.of(2, "m") + Quantity.of(300, "mm")).in_unit()[0] == pytest.approx(2.3)
    with pytest.raises(UnitError):
        Quantity.of(1, "m") + Quantity.of(1, "kN")
    with pytest.raises(UnitError):
        parse_unit("furlong")


def test_evaluate_with_given_values_and_errors():
    r = evaluate(Sheet.parse(SHEET), given={"gamma_M0": 1.1})
    v = r.values
    assert v["M_c_Rd"].in_unit()[0] == pytest.approx(147.674 / 1.1, rel=1e-6)
    assert v["x"].in_unit("m")[0] == pytest.approx(math.hypot(2, 0.3))
    assert float(v["y"]) == 1
    assert [e.item.name for e in r.errors] == ["z"]
    (c,) = r.checks
    assert c.ok and c.ratio == pytest.approx(120 / (147.674 / 1.1), rel=1e-6)
    assert not r.ok                      # the line with an error makes the sheet fail
    assert r.as_dict()["checks"][0]["ok"]


def test_syntax_errors_name_the_line():
    with pytest.raises(SheetError, match="line 2"):
        Sheet.parse("a := 1\nb := (a +\n")
    with pytest.raises(UnitError):
        Sheet.parse("a := 1[parsec]")


def test_pdf(tmp_path):
    pytest.importorskip("reportlab")          # optional extra "report", not installed in CI
    from osmf_sheets.render import write_pdf
    r = evaluate(Sheet.parse(SHEET))
    out = tmp_path / "t.pdf"
    write_pdf(out, [(r, dict(object="Staaf 1", case="UGT"))], project="Test")
    assert out.read_bytes()[:4] == b"%PDF"


def test_sheet_driven_by_a_solved_model():
    pytest.importorskip("scipy")
    from benchmarks.common import OUT
    from benchmarks.sheets import steel_beams_sheet
    from osmf_validator.validate import Validator
    bad = [r for r in steel_beams_sheet() if not r["ok"]]
    assert not bad, bad
    files = [OUT / "sheets-steel-beams.smf", OUT / "solved" / "sheets-steel-beams.smf", OUT / "solved" / "sheets-steel-beams_task1.smr"]
    report = Validator().validate_paths(files)
    assert not [f for f in report.findings if f.severity in ("error", "warning")], report.findings
