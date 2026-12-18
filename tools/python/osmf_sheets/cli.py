"""osmf-sheet: evaluate verification sheets, alone or driven by the results of an OSMF package.

    osmf-sheet run sheet.osheet [-o sheet.pdf] [--json out.json] [--set name=value ...]
    osmf-sheet check solved.smf [--check NAME|NUMBER] [-o checks.pdf] [--json out.json] [--set name=value ...]
    osmf-sheet attach in.smf out.smf --sheet sheet.osheet (--objects 1,2 | --group G1)
                      (--case NAME | --combination NAME | --envelope NAME)... [--name NAME] [--set name=value ...]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .sheet import Sheet, evaluate


def _given(pairs):
    out = {}
    for p in pairs or []:
        k, _, v = p.partition("=")
        out[k.strip()] = v.strip()
    return out


def cmd_run(a):
    from .render import write_pdf
    sh = Sheet.read(a.sheet)
    r = evaluate(sh, _given(a.set))
    out = Path(a.output or Path(a.sheet).with_suffix(".pdf"))
    write_pdf(out, [(r, dict(object=a.object or "", case=""))], project=a.project or "")
    if a.json:
        Path(a.json).write_text(json.dumps(r.as_dict(), indent=1, ensure_ascii=False))
    for e in r.errors:
        print(f"  line {e.item.lineno}: {e.error}")
    print(f"{out}: {'voldoet' if r.ok else 'voldoet niet'}" + (f", benutting {r.unity:.3f}" if r.unity is not None else ""))
    return 0 if r.ok else 1


def cmd_check(a):
    from .model import Model, check_json, design_checks, run_check
    from .render import write_pdf
    m = Model(a.smf)
    checks = design_checks(m)
    if a.check:
        checks = [c for c in checks if a.check in (c.get("name"), str(c.get("number")))]
    if not checks:
        print("no Design Check with the extension osmf_sheets", file=sys.stderr)
        return 2
    allrows, bad = {}, 0
    for c in checks:
        rows = run_check(m, c, given=_given(a.set))
        allrows[c.get("name", c["id"])] = check_json(rows)
        out = Path(a.output) if a.output and len(checks) == 1 else \
            Path(a.smf).with_name(f"{Path(a.smf).stem}_check{c.get('number', '')}.pdf")
        summary = [dict(object=r["label"], case=r["source"].label, unity=r["result"].unity, ok=r["result"].ok) for r in rows]
        write_pdf(out, [(r["result"], dict(object=r["label"], case="Maatgevend: " + r["source"].label)) for r in rows],
                  project=m.project_name, title=c.get("name") or rows[0]["result"].sheet.title, summary=summary,
                  call_values=None)
        out.with_suffix(".json").write_text(json.dumps(allrows[c.get("name", c["id"])], indent=1, ensure_ascii=False, default=float))
        for r in rows:
            u = r["result"].unity
            bad += not r["result"].ok
            print(f"  {r['label']:30s} {r['source'].label:30s} {('%.3f' % u) if u is not None else '-':>7s} "
                  f"{'voldoet' if r['result'].ok else 'VOLDOET NIET'}")
        print(f"{out}")
    if a.json:
        Path(a.json).write_text(json.dumps(allrows, indent=1, ensure_ascii=False, default=float))
    return 1 if bad else 0


def cmd_attach(a):
    from osmf_solver.package import read_package
    from .package import add_design_check
    pkg = read_package(a.src)
    st = pkg.structural
    objects = []
    if a.objects:
        nums = {str(o.get("number")): o["id"] for o in st.get("beams", [])}
        for n in a.objects.split(","):
            objects.append(nums.get(n.strip(), n.strip()))
    if a.group:
        objects += [o["id"] for o in st.get("beams", []) if o.get("group") == a.group or o.get("group", "").startswith(a.group + "_")]
    calc = pkg.calculations

    def find(coll, name):
        for o in calc.get(coll, []):
            if name in (o.get("name"), str(o.get("number")), o["id"]):
                return o["id"]
        raise SystemExit(f"no {coll[:-1]} {name!r}")
    inputs = [{"case": find("analysis_cases", n)} for n in a.case or []] + \
        [{"combination": find("combinations", n)} for n in a.combination or []] + \
        [{"envelope": find("envelopes", n)} for n in a.envelope or []]
    dc = add_design_check(a.src, a.dst, a.sheet, objects, inputs, name=a.name, given=_given(a.set))
    print(f"{a.dst}: Design Check {dc['number']} with {len(objects)} objects and {len(inputs)} inputs")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(prog="osmf-sheet", description="Verification sheets driven by OSMF results")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="evaluate a sheet on its own")
    r.add_argument("sheet")
    r.add_argument("-o", "--output")
    r.add_argument("--json")
    r.add_argument("--project")
    r.add_argument("--object")
    r.add_argument("--set", action="append", help="name=value, e.g. f_y=355[MPa]")
    r.set_defaults(fn=cmd_run)
    c = sub.add_parser("check", help="run the Design Checks with a sheet of a solved package")
    c.add_argument("smf")
    c.add_argument("--check")
    c.add_argument("-o", "--output")
    c.add_argument("--json")
    c.add_argument("--set", action="append")
    c.set_defaults(fn=cmd_check)
    t = sub.add_parser("attach", help="add a Design Check with a sheet to a package")
    t.add_argument("src")
    t.add_argument("dst")
    t.add_argument("--sheet", required=True)
    t.add_argument("--objects")
    t.add_argument("--group")
    t.add_argument("--case", action="append")
    t.add_argument("--combination", action="append")
    t.add_argument("--envelope", action="append")
    t.add_argument("--name", default="Toetsing")
    t.add_argument("--set", action="append")
    t.set_defaults(fn=cmd_attach)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    raise SystemExit(main())
