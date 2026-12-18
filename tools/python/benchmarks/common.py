"""Helpers shared by the benchmarks: structured meshes, running a model and picking results."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from osmf_solver.builder import Builder
from osmf_solver.cli import solve_file
from osmf_solver.package import read_package
from osmf_solver.shapes import shape as S

OUT = Path(__file__).resolve().parent / "out"
WRITTEN: list = []                          # every package a Run wrote, in order (for the example library)

TET_SPLIT = [(0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6)]
WEDGE_SPLIT = [(0, 1, 2, 4, 5, 6), (0, 2, 3, 4, 6, 7)]
TET_E = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
WED_E = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]


class Grid:
    """Structured block of nx x ny x nz cells in parameter space, mapped to space by `fmap(a, b, c)`.

    a, b, c are the grid lines (arrays 0..1 or any values); nodes are merged by their integer grid position,
    so several Grids do not share nodes unless the caller uses `merge` positions.
    """

    def __init__(self, B: Builder, a, b, c, fmap=None, quadratic=False):
        self.B = B
        self.a, self.b, self.c = (np.asarray(v, float) for v in (a, b, c))
        self.f = 2 if quadratic else 1
        self.fmap = fmap or (lambda x, y, z: (x, y, z))
        self.N = {}
        self.cells = {}

    def _coord(self, line, i):
        f = self.f
        if i % f == 0:
            return line[i // f]
        return 0.5 * (line[i // f] + line[i // f + 1])

    def node(self, i, j, k):
        key = (i, j, k)
        if key not in self.N:
            x = self.fmap(self._coord(self.a, i), self._coord(self.b, j), self._coord(self.c, k))
            self.N[key] = self.B.node(*x)
        return self.N[key]

    def fill(self, shape, prop, skip=None):
        f = self.f
        base = "hex20" if f == 2 else "hex8"
        H = S(base).nat
        c8 = S("hex8").nat
        for i in range(len(self.a) - 1):
            for j in range(len(self.b) - 1):
                for k in range(len(self.c) - 1):
                    if skip and skip(i, j, k):
                        continue
                    nd = lambda p: self.node(int(round((i + (p[0] + 1) / 2) * f)), int(round((j + (p[1] + 1) / 2) * f)),
                                             int(round((k + (p[2] + 1) / 2) * f)))
                    ids = []
                    if shape.startswith("hex"):
                        ids.append(self.B.element(shape, [nd(p) for p in H], prop))
                    elif shape == "pyramid5":
                        # six pyramids on the faces of the cell, with their apex at its centre
                        mid = lambda line, q: 0.5 * (line[q] + line[q + 1])
                        apex = self.B.node(*self.fmap(mid(self.a, i), mid(self.b, j), mid(self.c, k)))
                        self.extra = getattr(self, "extra", []) + [apex]
                        for face in S("hex8").faces:
                            ids.append(self.B.element(shape, [nd(c8[q]) for q in face] + [apex], prop))
                    else:
                        split, edges = (TET_SPLIT, TET_E) if shape.startswith("tet") else (WEDGE_SPLIT, WED_E)
                        for t in split:
                            P = [c8[q] for q in t]
                            pts = P + ([(P[q] + P[r]) / 2 for q, r in edges] if f == 2 else [])
                            ids.append(self.B.element(shape, [nd(p) for p in pts], prop))
                    self.cells[(i, j, k)] = ids
        return self

    def where(self, pred):
        """Node ids whose grid position (i, j, k) in node steps satisfies pred."""
        return [n for key, n in self.N.items() if pred(*key)]

    @property
    def ni(self):
        return (len(self.a) - 1) * self.f

    @property
    def nj(self):
        return (len(self.b) - 1) * self.f

    @property
    def nk(self):
        return (len(self.c) - 1) * self.f


class Run:
    """A solved package with easy access to the results of its Cases."""

    def __init__(self, B: Builder, folder=None):
        self.B = B
        folder = Path(folder) if folder else OUT
        self.path = B.write(folder / f"{B.name}.smf")
        WRITTEN.append(self.path)
        self.solved, self.out, self.log = solve_file(self.path, folder / "solved", quiet=True)
        self.pkg = read_package(self.path)
        self.am = self.pkg.analysis_models[B.am["id"]]
        self.ams = self.pkg.analysis_models
        self.cases = [cr for res in self.out.values() for cr in res]
        self.messages = [m for _, msgs in self.log for m in msgs] + list(getattr(solve_file, "notes", []))
        self.envelopes = dict(getattr(solve_file, "envelopes", {}))

    @classmethod
    def load(cls, B: Builder, folder=None):
        """The Run of a package that was solved before (its .smr files are read, nothing is solved): to redo
        figures or a document without calculating again. Only the main result of each Case is read."""
        from osmf_solver.run import CaseResult
        from osmf_solver.smr import read_smr
        self = cls.__new__(cls)
        self.B = B
        folder = Path(folder) if folder else OUT
        self.path = folder / f"{B.name}.smf"
        WRITTEN.append(self.path)
        self.pkg = read_package(self.path)
        self.am = self.pkg.analysis_models[B.am["id"]]
        self.ams = self.pkg.analysis_models
        data = {}
        for f in sorted((folder / "solved").glob(f"{B.name}_*.smr")):
            data.update(read_smr(f))
        self.cases = []
        for t in self.pkg.calculations.get("analysis_tasks", []):
            am = self.ams[t["analysis_model"]]
            for cid in t.get("cases", []):
                if cid not in data:
                    continue
                cr = CaseResult(cid, dict(data[cid]["attrs"]))
                for name, q in data[cid]["quantities"].items():
                    rows = list(q["values"])
                    cr.quantities[name] = dict(rows=rows, values=np.array([q["values"][r] for r in rows]),
                                               components=q["attrs"].get("components", ""), positions=q["positions"])
                nd = cr.quantities.get("node_displacement")
                if nd is not None:
                    u = np.zeros((am.n_nodes, 6))
                    for r, v in zip(nd["rows"], nd["values"]):
                        u[am.node_index[r]] = v
                    cr.u = u.ravel()
                self.cases.append(cr)
        self.messages, self.envelopes, self.log = [], {}, []
        return self

    def case(self, n=0):
        return self.cases[n]

    def u(self, node, n=0):
        return self.case(n).u[: 6 * self.am.n_nodes].reshape(-1, 6)[self.am.node_index[node]]

    def xyz(self, node):
        return self.am.xyz[self.am.node_index[node]]

    def element_node_value(self, quantity, element, node, comp, n=0):
        q = self.case(n).quantities[quantity]
        r = q["rows"].index(element)
        local = self.am.elements[self.am.element_index[element]]["nodes"].index(node)
        names = q["components"].split()
        return q["values"][r][local][names.index(comp)]

    def node_average(self, quantity, node, comp, n=0):
        """Average of the element-node values at a node (postprocessing [P4])."""
        q = self.case(n).quantities[quantity]
        ci = q["components"].split().index(comp)
        vals = []
        for r, eid in enumerate(q["rows"]):
            nodes = self.am.elements[self.am.element_index[eid]]["nodes"]
            if node in nodes:
                vals.append(q["values"][r][nodes.index(node)][ci])
        return float(np.mean(vals))

    def reaction_sum(self, n=0):
        return self.case(n).quantities["node_reaction"]["values"].sum(axis=0)


def result(bench, quantity, value, target, unit="", source="", note="", tol=0.02):
    err = (value - target) / target if target else value
    return dict(benchmark=bench, quantity=quantity, value=float(value), target=float(target), unit=unit,
                error=float(err), tol=tol, ok=bool(abs(err) <= tol), source=source, note=note)
