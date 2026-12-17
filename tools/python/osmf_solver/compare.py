"""Compare solver results with the reference results stored next to a package."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from .package import read_package
from .run import run_package
from .smr import read_smr

GROUPS = {6: [(0, 3), (3, 6)]}


def _groups(ncomp, name):
    if name in ("node_displacement", "node_reaction", "beam_force", "spring_force", "spring_deformation", "coupling_force"):
        return [(0, 3), (3, 6)]
    if name == "shell_force":
        return [(0, 3), (3, 6), (6, 8)]
    return [(0, ncomp)]


def _cmp_quantity(name, calc, ref):
    """Largest difference relative to the largest reference value, per component group."""
    rv = ref["values"]
    rows = dict(zip(calc["rows"], calc["values"]))
    a, b = [], []
    for uid, v in rv.items():
        if uid in rows and np.shape(rows[uid]) == np.shape(v):
            a.append(rows[uid])
            b.append(v)
    if not a:
        return None
    a, b = np.array(a, float), np.array(b, float)
    worst = 0.0
    for lo, hi in _groups(a.shape[-1], name):
        bb, aa = b[..., lo:hi], a[..., lo:hi]
        m = np.isfinite(bb)
        if not m.any():
            continue
        overall = np.abs(b[np.isfinite(b)]).max() if np.isfinite(b).any() else 0.0
        scale = max(np.abs(bb[m]).max(), 1e-6 * overall, 1e-30)
        worst = max(worst, np.abs(aa[m] - bb[m]).max() / scale)
    return worst, len(a)


def compare_package(smf, tol=None, verbose=False):
    smf = Path(smf)
    pkg = read_package(smf)
    ref = {}
    for ext in pkg.manifest.get("external", []):
        p = smf.parent / ext["path"]
        if ext.get("kind") == "results" and p.exists():
            ref.update(read_smr(p))
    positions = {}
    for cid, r in ref.items():
        for q in list(r["quantities"].values()) + [q for s in r["subs"] for q in s["quantities"].values()]:
            if q["positions"] is not None and q["attrs"].get("location_type") == "beam_position":
                positions[cid] = tuple(float(x) for x in q["positions"])
    out, log = run_package(pkg, positions=positions, warn=lambda m: None)
    rows = []
    for task, msgs in log:
        for cr in out.get(task["id"], []):
            r = ref.get(cr.case_id)
            if r is None:
                continue
            kind = task["analysis_type"]["kind"]
            if cr.subs:
                for n, (attrs, quantities, phi) in enumerate(cr.subs):
                    if n >= len(r["subs"]):
                        break
                    ra = r["subs"][n]["attrs"]
                    key = "load_factor" if "load_factor" in attrs else "frequency"
                    if key in ra:
                        rows.append((task, cr, f"mode {n + 1} {key}", abs(attrs[key] - ra[key]) / abs(ra[key]), attrs[key], float(ra[key])))
                    rq = r["subs"][n]["quantities"].get("node_displacement")
                    if rq:
                        cq = quantities["node_displacement"]
                        cm = dict(zip(cq["rows"], cq["values"]))
                        a = np.array([cm[u][:3] for u in rq["values"]])
                        b = np.array([v[:3] for v in rq["values"].values()], float)
                        m = np.isfinite(b).all(axis=1)
                        if m.any() and np.abs(b[m]).max() > 0:
                            a, b = a[m], b[m]
                            s = (a * b).sum() / (a * a).sum() if (a * a).sum() else 0
                            rows.append((task, cr, f"mode {n + 1} shape", np.abs(s * a - b).max() / np.abs(b).max(), None, None))
            for name, rq in r["quantities"].items():
                if name in cr.quantities:
                    c = _cmp_quantity(name, cr.quantities[name], rq)
                    if c:
                        rows.append((task, cr, name, c[0], c[1], None))
                else:
                    rows.append((task, cr, name, float("nan"), None, None))
    return rows, log


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(prog="osmf-compare", description="Run a package and compare with its stored results")
    ap.add_argument("packages", nargs="+")
    ap.add_argument("--tol", type=float, default=1e-3)
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args(argv)
    bad = 0
    for p in a.packages:
        rows, log = compare_package(p)
        worst = max((r[3] for r in rows if r[3] == r[3]), default=float("nan"))
        print(f"{Path(p).name}: {len(rows)} comparisons, largest difference {worst:.2e}")
        for task, cr, name, err, x, y in rows:
            flag = "" if err <= a.tol else "  <-- above tolerance"
            if a.verbose or flag:
                extra = f" ({x:.6g} vs {y:.6g})" if y is not None else ""
                print(f"   {task['analysis_type']['kind']:17s} {cr.attrs['label'][:38]:38s} {name:24s} {err:9.2e}{extra}{flag}")
            bad += bool(flag)
        for task, msgs in log:
            for m in msgs:
                if a.verbose:
                    print(f"   note [{task.get('name', '')[:30]}]: {m}")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
