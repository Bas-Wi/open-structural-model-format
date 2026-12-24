"""Verification sheets (osmf_sheets): units, evaluation, the PDF and the sheet driven by a solved model."""
import math
from pathlib import Path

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


EXAMPLE = Path(__file__).resolve().parents[3] / "examples" / "sheets"
# The example: two simply supported IPE 300 beams in S235 (6 and 8 m), g = 8 kN/m, q = 10 kN/m, solved with
# osmf-solve. Targets: ArcelorMittal, Sales programme 2024, IPE 300 (A, A_v,z, W_pl,y), beam theory by hand
# (M = qL^2/8, V = qL/2, w = 5qL^4/(384EI)) and NEN-EN 1993-1-1 (6.12), (6.13), (6.18).
TABLE = dict(A=53.81e-4, A_v=25.68e-4, W_pl_y=628.4e-6)
FY, E, G_K, Q_K, SPANS = 235e6, 2.1e11, 8e3, 10e3, (6.0, 8.0)


def test_sheet_driven_by_a_solved_model():
    from osmf_sheets.model import Model, design_checks, run_check
    from osmf_validator import Validator
    smf = EXAMPLE / "sheets-steel-beams.smf"
    report = Validator().validate_paths([smf, EXAMPLE / "sheets-steel-beams_task1.smr"])
    assert not [f for f in report.findings if f.severity in ("error", "warning")], report.findings
    m = Model(smf)
    uls, sls = design_checks(m)
    ru, rs = run_check(m, uls), run_check(m, sls)
    v = ru[0]["result"].values
    assert v["A"].value == pytest.approx(TABLE["A"], rel=1e-3)
    assert v["A_v"].value == pytest.approx(TABLE["A_v"], rel=1e-3)
    assert v["W_pl_y"].value == pytest.approx(TABLE["W_pl_y"], rel=1e-3)
    assert v["M_c_Rd"].value == pytest.approx(TABLE["W_pl_y"] * FY, rel=1e-3)
    assert v["V_pl_Rd"].value == pytest.approx(TABLE["A_v"] * FY / math.sqrt(3), rel=1e-3)
    qd, qk = 1.35 * G_K + 1.5 * Q_K, G_K + Q_K
    h, b, tw, tf = 0.300, 0.150, 0.0071, 0.0107
    EI = E * (b * h ** 3 - (b - tw) * (h - 2 * tf) ** 3) / 12      # I_y of the parametric section, as the solver
    for row, srow, L in zip(ru, rs, SPANS):
        r, s = row["result"], srow["result"]
        M, V, w = qd * L ** 2 / 8, qd * L / 2, 5 * qk * L ** 4 / (384 * EI)
        assert row["source"].label.startswith("UGT")
        assert r.values["M_Ed"].value == pytest.approx(M, rel=1e-6)
        assert r.values["V_Ed"].value == pytest.approx(V, rel=1e-6)
        assert r.unity == pytest.approx(M / (TABLE["W_pl_y"] * FY), rel=2e-3)
        assert r.ok == (M <= TABLE["W_pl_y"] * FY)
        assert s.values["w_max"].value == pytest.approx(w, rel=1e-6)
        assert s.unity == pytest.approx(w / (L / 250), rel=1e-6)


def test_combination_leaves_out_a_quantity_that_a_case_lacks():
    from osmf_sheets.model import Model, design_checks
    m = Model(EXAMPLE / "sheets-steel-beams.smf")
    inputs = [i for i in design_checks(m)[0]["inputs"] if "combination" in i][:1]
    (whole,) = m.sources(inputs)
    name = next(iter(whole.quantities))
    del m.results[m._terms(inputs[0]["combination"])[-1][0]]["quantities"][name]
    (source,) = m.sources(inputs)
    assert set(source.quantities) == set(whole.quantities) - {name}


def test_cli_writes_the_check_results(tmp_path):
    pytest.importorskip("reportlab")
    import shutil
    from osmf_sheets.cli import main
    for f in EXAMPLE.iterdir():
        shutil.copy(f, tmp_path / f.name)
    assert main(["check", str(tmp_path / "sheets-steel-beams.smf")]) == 1      # the 8 m beam fails
    assert sorted(p.name for p in tmp_path.glob("*_check*")) == [
        "sheets-steel-beams_check1.json", "sheets-steel-beams_check1.pdf",
        "sheets-steel-beams_check2.json", "sheets-steel-beams_check2.pdf"]


def test_section_properties_are_those_of_the_tables():
    """Rolled sections with their root radius against the ArcelorMittal tables: A, I_y, I_z, I_t and A_vz."""
    from osmf_sheets.sections import section_properties
    for dims, area, iy, iz, it, avz in (((300, 150, 7.1, 10.7, 15), 53.81, 8356, 603.8, 20.12, 25.68),       # IPE 300
                                        ((300, 300, 11, 19, 27), 149.1, 25170, 8563, 185.0, 47.43)):        # HEB 300
        shape = dict(zip(("h", "b", "t_w", "t_f", "r"), (d / 1e3 for d in dims)), kind="i_section")
        p = section_properties({"definition": "parametric", "shape": shape})
        assert p["area"] * 1e4 == pytest.approx(area, rel=2e-3) and p["shear_area_z"] * 1e4 == pytest.approx(avz, rel=2e-3)
        assert (p["i_y"] * 1e8, p["i_z"] * 1e8, p["i_t"] * 1e8) == pytest.approx((iy, iz, it), rel=5e-3)


def test_a_hot_finished_hollow_section():
    """SHS 100x100x8 and RHS 200x100x8 with the inner corner radius of EN 10210-2 against its tables [M26]."""
    from osmf_sheets.sections import parametric
    for h, area, iy, iz, it in ((0.1, 28.8, 400, 400, 646), (0.2, 44.8, 2234, 739, 1804)):
        p = parametric(dict(kind="rectangular_hollow", h=h, b=0.1, t_w=0.008, t_f=0.008, r=0.012, r_i=0.008))
        assert (p["area"] * 1e4, p["i_y"] * 1e8, p["i_z"] * 1e8, p["i_t"] * 1e8) == pytest.approx((area, iy, iz, it), rel=3e-3)


def test_section_properties_are_those_of_the_solver():
    """The copy in osmf_sheets.sections has not fallen behind osmf-solve."""
    solver = pytest.importorskip("osmf_solver.sections")
    from osmf_sheets.sections import parametric
    i = dict(h=0.3, b=0.15, t_w=0.0071, t_f=0.0107)
    for shape in (dict(kind="rectangle", h=0.5, b=0.3), dict(kind="circle", d=0.1), dict(kind="circular_hollow", d=0.2, t=0.01),
                  dict(kind="rectangular_hollow", h=0.2, b=0.1, t_w=0.008, t_f=0.008, r=0.012),
                  dict(kind="rectangular_hollow", h=0.2, b=0.1, t_w=0.008, t_f=0.008, r=0.012, r_i=0.008), dict(kind="i_section", r=0.015, **i),
                  dict(kind="i_section_asymmetric", h=0.4, t_w=0.01, b_top=0.2, t_f_top=0.015, b_bottom=0.3, t_f_bottom=0.02),
                  dict(kind="t_section", **i), dict(kind="t_section_inverted", **i), dict(kind="channel", **i), dict(kind="angle", h=0.15, b=0.1, t=0.012)):
        assert parametric(shape) == pytest.approx(solver.parametric(shape), rel=1e-12), shape["kind"]


def test_bending_with_shear_takes_the_web():
    """EN 1993-1-1 (6.30) for an IPE 300 in S235 at 80 % of its shear resistance, by hand: A_w = 278.6 x 7.1 = 1978 mm2,
    rho = 0.36, W_pl,y = 628.4 cm3: M = (628.4e3 - 0.36 x 1978^2 / 28.4) x 235 = 136.0 kNm."""
    from osmf_sheets import sheet as module
    text = (Path(module.__file__).parent / "library" / "staalligger-uls.osheet").read_text(encoding="utf-8")
    given = dict(h=Quantity.of(300, "mm"), b=Quantity.of(150, "mm"), t_w=Quantity.of(7.1, "mm"), t_f=Quantity.of(10.7, "mm"), r=Quantity.of(15, "mm"),
                 f_y=Quantity.of(235, "MPa"), M_Ed=Quantity.of(100, "kNm"), V_Ed=Quantity.of(0.8 * 2568 * 235 / math.sqrt(3) / 1e3, "kN"))
    v = evaluate(Sheet.parse(text), given=given).values
    assert v["M_V_Rd"].in_unit("kNm")[0] == pytest.approx(136.0, rel=2e-3)
