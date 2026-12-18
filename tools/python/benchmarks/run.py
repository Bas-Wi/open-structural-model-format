"""Run the benchmarks and print (or store) the table: python -m benchmarks.run [--json file] [names…]"""
from __future__ import annotations

import argparse
import json
import time


def collect(names=None):
    from . import bearings, bolts, idea_bases, idea_bolts, idea_buckling, idea_frames, idea_hollow, idea_welds, cables, concrete, contact, dynamics, fracture, frames, nonlinear, rivets, shells, solids, staged, submodel, surface, traffic, truss_bridge  # noqa: F401
    rows = []
    for mod in (frames, solids, contact, shells, nonlinear, cables, dynamics, concrete, staged, traffic, submodel, rivets, surface, bearings, bolts, fracture, truss_bridge, idea_welds, idea_bolts, idea_buckling, idea_hollow, idea_bases, idea_frames):
        for fn in getattr(mod, "BENCHMARKS", []) + getattr(mod, "LONG", []):
            if names and not any(n in fn.__name__ for n in names):
                continue
            if not names and fn in getattr(mod, "LONG", []):
                continue
            t = time.time()
            res = fn()
            for r in res:
                r["group"] = mod.__name__.split(".")[-1]
                r["function"] = fn.__name__
            rows += res
            print(f"# {fn.__name__}: {len(res)} checks, {time.time() - t:.1f} s", flush=True)
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("names", nargs="*")
    ap.add_argument("--json")
    a = ap.parse_args(argv)
    rows = collect(a.names)
    bad = 0
    for r in rows:
        flag = "ok " if r["ok"] else "FAIL"
        bad += not r["ok"]
        print(f"{flag} {r['benchmark'][:44]:44s} {r['quantity'][:34]:34s} {r['value']:13.6g} {r['target']:13.6g} {r['error'] * 100:+9.4f} %")
    print(f"{len(rows)} checks, {bad} outside tolerance")
    if a.json:
        json.dump(rows, open(a.json, "w"), indent=1)
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
