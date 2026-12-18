"""Benchmarks for the verification sheets (osmf_sheets): a sheet driven by the results of a solved model.

Two simply supported IPE 300 beams in S235 under a permanent and a variable line load. The sheet staalligger-uls
takes the section from the model, the moment and the shear force from a plain Combination 1,35 G + 1,5 Q, and checks
them against NEN-EN 1993-1-1; staalligger-sls takes the deflection under G + Q. Every value is compared with the
published section table and with beam theory worked out by hand, independently of the solver and of the sheet.
"""
from __future__ import annotations

import hashlib
import json
import math
import tempfile
import uuid
import zipfile
from pathlib import Path

from osmf_generate.beams import generate_package
from osmf_import.ifc import write_package
from osmf_solver.cli import solve_file

from .common import OUT, WRITTEN, result

LIB = Path(__file__).resolve().parent.parent / "osmf_sheets" / "library"
IPE300 = dict(h=0.300, b=0.150, t_w=0.0071, t_f=0.0107, r=0.015)
# ArcelorMittal, Sales programme Sections and Merchant Bars, IPE 300: A = 53,81 cm², A_vz = 25,68 cm², W_pl,y = 628,4 cm³
TABLE = dict(A=53.81e-4, A_v=25.68e-4, W_pl_y=628.4e-6)
FY, E = 235e6, 2.1e11
G_K, Q_K = 8e3, 10e3                  # N/m
SPANS = (6.0, 8.0)
SRC_TABLE = "ArcelorMittal, Sales programme 2024, IPE 300"
SRC_BEAM = "ligger op twee steunpunten: M = qL²/8, V = qL/2, w = 5qL⁴/(384EI), met de hand"
SRC_EC = "NEN-EN 1993-1-1 (6.12), (6.13), (6.18) met de tabelwaarden"


def build(folder):
    """The two beams as a Structural Model, generated, with the Combinations and two Design Checks; returns the path
    of the solved package."""
    from osmf_sheets.package import add_design_check
    folder = Path(folder)
    U = lambda n: str(uuid.UUID(int=n + 0x5EE7_0000_0000_4000_8000_0000_0000_0000))
    nodes, beams, loads = [], [], []
    pin = {"x": "fixed", "y": "fixed", "z": "fixed", "xx": "fixed"}
    roller = {"y": "fixed", "z": "fixed"}
    for k, L in enumerate(SPANS):
        y = 3.0 * k
        nodes += [dict(id=U(10 * k + 1), type="Node", number=10 * k + 1, position=[0, y, 0], support=pin),
                  dict(id=U(10 * k + 2), type="Node", number=10 * k + 2, position=[L, y, 0], support=roller)]
        beams.append(dict(id=U(100 + k), type="Beam", number=k + 1, name=f"ligger L = {L:g} m".replace(".", ","), group="G1",
                          node_i=U(10 * k + 1), node_j=U(10 * k + 2), beam_property=U(52)))
        for lc, q in ((U(60), G_K), (U(61), Q_K)):
            loads.append(dict(id=U(200 + 10 * k + len(loads)), type="BeamLineLoad", number=len(loads) + 1, loadcase=lc,
                              beam=U(100 + k), coordinate_system="global", values_start={"fz": -q}, values_end={"fz": -q}))
    model = dict(nodes=nodes, beams=beams, loads=loads,
                 materials=[dict(id=U(50), type="Material", number=1, name="S235", general={"category": "steel"},
                                 properties={"elastic_modulus": E, "poisson_ratio": 0.3, "density": 0.0},
                                 strength={"f_y": FY, "f_u": 360e6})],
                 sections=[dict(id=U(51), type="Section", number=1, name="IPE 300", definition="parametric",
                                shape=dict(kind="i_section", **IPE300))],
                 beam_properties=[dict(id=U(52), type="BeamProperty", number=1, element_type="beam_no_shear",
                                       material=U(50), section_i=U(51))],
                 loadcases=[dict(id=U(60), type="Loadcase", number=1, name="G", category="permanent"),
                            dict(id=U(61), type="Loadcase", number=2, name="Q", category="variable")])
    tmp = Path(tempfile.mkdtemp(prefix="osmf-sheets-"))
    src, gen = tmp / "src.smf", tmp / "gen.smf"
    write_package(src, dict(id=U(9999), type="Project", name="Toetsing staalliggers", gravity=[0, 0, -9.81]), model,
                  generator="benchmarks.sheets")
    generate_package(src, gen, max_size=0.5, add_cases=True)
    # two plain Combinations
    z = zipfile.ZipFile(gen)
    calc = json.loads(z.read("calculations/calculations.json"))
    case = {c["name"]: c["id"] for c in calc["analysis_cases"]}
    cg, cq = case["G"], case["Q"]
    calc["combinations"] = [
        dict(id=U(70), type="Combination", number=1, name="UGT 1,35 G + 1,5 Q", terms=[dict(case=cg, factor=1.35), dict(case=cq, factor=1.5)]),
        dict(id=U(71), type="Combination", number=2, name="BGT G + Q", terms=[dict(case=cg, factor=1.0), dict(case=cq, factor=1.0)])]
    files = {n: z.read(n) for n in z.namelist()}
    files["calculations/calculations.json"] = json.dumps(calc).encode()
    man = json.loads(files["manifest.json"])
    for f in man["files"]:
        f["sha256"] = hashlib.sha256(files[f["path"]]).hexdigest()
    files["manifest.json"] = json.dumps(man).encode()
    with zipfile.ZipFile(gen, "w", zipfile.ZIP_DEFLATED) as o:
        for n, b in files.items():
            o.writestr(n, b)
    objs = [b["id"] for b in beams]
    step = tmp / "uls.smf"
    add_design_check(gen, step, LIB / "staalligger-uls.osheet", objs, [{"combination": U(70)}, {"case": cg}],
                     name="Staalliggers UGT")
    final = folder / "sheets-steel-beams.smf"
    add_design_check(step, final, LIB / "staalligger-sls.osheet", objs, [{"combination": U(71)}], name="Staalliggers BGT")
    WRITTEN.append(final)                     # for the example library
    solved, _, _ = solve_file(final, folder / "solved", quiet=True)
    return folder / "solved" / final.name, beams


def i_y_parametric():
    """Second moment of area of the parametric i_section as the solver takes it (without the root radius)."""
    h, b, tw, tf = (IPE300[k] for k in ("h", "b", "t_w", "t_f"))
    return (b * h ** 3 - (b - tw) * (h - 2 * tf) ** 3) / 12


def steel_beams_sheet():
    from osmf_sheets.model import Model, design_checks, run_check
    from osmf_sheets.cli import main as sheet_cli
    smf, beams = build(OUT)
    m = Model(smf)
    uls, sls = design_checks(m)
    ru, rs = run_check(m, uls), run_check(m, sls)
    sheet_cli(["check", str(smf)])            # the PDFs, next to the solved package
    steel_beams_sheet.files = sorted(smf.parent.glob(smf.stem + "_check*.pdf")) + sorted(LIB.glob("staalligger-*.osheet"))
    name = "Rekenblad staalligger gestuurd door het model"
    out = []
    v = ru[0]["result"].values
    out += [result(name, "A uit de afmetingen", v["A"].value, TABLE["A"], "m2", SRC_TABLE, tol=1e-3),
            result(name, "W_pl,y uit de afmetingen", v["W_pl_y"].value, TABLE["W_pl_y"], "m3", SRC_TABLE, tol=1e-3),
            result(name, "A_v uit de afmetingen", v["A_v"].value, TABLE["A_v"], "m2", SRC_TABLE, tol=1e-3),
            result(name, "M_c,Rd", v["M_c_Rd"].value, TABLE["W_pl_y"] * FY, "N.m", SRC_EC, tol=1e-3),
            result(name, "V_pl,Rd", v["V_pl_Rd"].value, TABLE["A_v"] * FY / math.sqrt(3), "N", SRC_EC, tol=1e-3)]
    qd, qk = 1.35 * G_K + 1.5 * Q_K, G_K + Q_K
    EI = E * i_y_parametric()
    for row, srow, L in zip(ru, rs, SPANS):
        r = row["result"]
        tag = f"L = {L:g} m"
        M, V = qd * L ** 2 / 8, qd * L / 2
        out += [result(name, f"{tag}: maatgevende invoer is de UGT-combinatie", float(row["source"].label.startswith("UGT")), 1.0,
                       "-", "1,35 G + 1,5 Q is groter dan G alleen", tol=0),
                result(name, f"{tag}: M_Ed uit het model", r.values["M_Ed"].value, M, "N.m", SRC_BEAM, tol=1e-6),
                result(name, f"{tag}: V_Ed uit het model", r.values["V_Ed"].value, V, "N", SRC_BEAM, tol=1e-6),
                result(name, f"{tag}: benutting (buiging met dwarskracht)", r.unity, M / (TABLE["W_pl_y"] * FY), "-",
                       SRC_EC + "; ρ = 0 omdat V_Ed < 0,5 V_pl,Rd", tol=2e-3),
                result(name, f"{tag}: uitkomst (1 = voldoet)", float(r.ok), float(M <= TABLE["W_pl_y"] * FY), "-", SRC_EC, tol=0)]
        s = srow["result"]
        w = 5 * qk * L ** 4 / (384 * EI)
        out += [result(name, f"{tag}: doorbuiging uit het model", s.values["w_max"].value, w, "m",
                       SRC_BEAM + ", I_y van de parametrische doorsnede", tol=1e-6),
                result(name, f"{tag}: benutting doorbuiging", s.unity, w / (L / 250), "-", "L/250", tol=1e-6)]
    return out


BENCHMARKS = [steel_beams_sheet]
