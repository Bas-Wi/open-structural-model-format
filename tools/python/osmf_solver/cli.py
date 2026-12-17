"""osmf-solve: run the Analysis Tasks of a package and write .smr result files."""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import zipfile
from pathlib import Path

from . import __version__
from .package import read_package
from .run import run_package
from .smr import write_smr


def solve_file(smf, outdir=None, quiet=False):
    """Solves `smf` and writes a copy of the package with its results in `outdir`."""
    smf = Path(smf)
    outdir = Path(outdir) if outdir else smf.parent / "solved"
    outdir.mkdir(parents=True, exist_ok=True)
    pkg = read_package(smf)
    out, log = run_package(pkg, warn=lambda m: None)
    external = []
    ran = {}
    for task, msgs in log:
        if not quiet:
            for m in msgs:
                print(f"  [{task.get('name', task['id'])}] {m}")
        res = out.get(task["id"])
        if not res:
            continue
        name = f"{smf.stem}_task{task.get('number', 0)}.smr"
        write_smr(outdir / name, pkg, pkg.analysis_models[task["analysis_model"]], res)
        external.append({"path": name, "kind": "results", "sha256": hashlib.sha256((outdir / name).read_bytes()).hexdigest(),
                         "cases": [r.case_id for r in res]})
        for r in res:
            ran[r.case_id] = task
    from .combine import Combiner
    notes = []
    done = {cr.case_id: cr for res in out.values() for cr in res}
    envs = Combiner(pkg, done, notes.append).all() if done else []
    if envs:
        models = {cr.attrs["analysis_model"] for cr in done.values()}
        am = pkg.analysis_models[sorted(models)[0]]
        if len(models) > 1:
            notes.append("Cases on different Analysis Models: Combinations and Envelopes are written for one of them only [R17]")
        name = f"{smf.stem}_combinations.smr"
        write_smr(outdir / name, pkg, am, [], envelopes=envs)
        external.append({"path": name, "kind": "results", "sha256": hashlib.sha256((outdir / name).read_bytes()).hexdigest(), "cases": [e["id"] for e in envs]})
    if not quiet:
        for m in dict.fromkeys(notes):
            print(f"  [combinations] {m}")
    z = zipfile.ZipFile(smf)
    files = {n: z.read(n) for n in z.namelist()}
    manifest = json.loads(files.pop("manifest.json"))
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S+00:00")
    for f in manifest["files"]:
        if f["domain"] == "calculations":
            calc = json.loads(files[f["path"]])
            for c in calc.get("analysis_cases", []):
                if c["id"] in ran:
                    t = ran[c["id"]]
                    c["status"] = "current"
                    c["snapshot"] = {"task": t["id"], "analysis_model": t["analysis_model"], "analysis_type": t["analysis_type"],
                                     "application": "osmf-solve", "application_version": __version__, "run_at": now}
                    if t.get("imperfections"):
                        c["snapshot"]["imperfections"] = t["imperfections"]
            files[f["path"]] = json.dumps(calc, separators=(",", ":")).encode()
            f["sha256"] = hashlib.sha256(files[f["path"]]).hexdigest()
    manifest["external"] = external
    with zipfile.ZipFile(outdir / smf.name, "w", zipfile.ZIP_DEFLATED) as o:
        o.writestr("manifest.json", json.dumps(manifest, indent=1))
        for n, b in files.items():
            o.writestr(n, b)
    out_env = {e["id"]: e for e in envs}
    solve_file.envelopes = out_env          # the last run's Combination and Envelope results, for callers
    solve_file.notes = list(dict.fromkeys(notes))
    return outdir / smf.name, out, log


def main(argv=None):
    ap = argparse.ArgumentParser(prog="osmf-solve", description=__doc__)
    ap.add_argument("package", help=".smf file")
    ap.add_argument("-o", "--out", help="output folder (default: 'solved' next to the package)")
    a = ap.parse_args(argv)
    path, out, log = solve_file(a.package, a.out)
    n = sum(len(v) for v in out.values())
    print(f"{path}: {n} Case(s) calculated in {len(out)} Task(s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
