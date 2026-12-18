"""Influence lines and surfaces, and traffic by influence surfaces (traffic.md) [TR2, TR8].

A unit load is a Free Point Load on a Load Plane. Its distribution to the elements (free-loads.md §2, where the
algorithm is left to the program) is here:

  Shells  the element under the point takes the load at its nodes, by its shape functions;
  Beams   a point on a Beam loads that Beam. Otherwise the load spans between the nearest Beams on both sides
          by the lever rule: for `single` along the distribution `angle`, for `two_way` and `multi_way` half
          along the plane x-axis and half along its y-axis. A direction with a Beam on one side only gives its
          share to the other direction, or, when that has none either, to that one Beam (the moment of the load
          is then not kept; reported);
  Solids  not loaded.

Shells are tried first. Lists on the Load Plane and on the Task are not read: every element is eligible and every
entity gets values.
"""
from __future__ import annotations

import json

import numpy as np
import scipy.sparse.linalg as spla

from . import analysis

TOL = 1e-6


class Plane:
    def __init__(self, lp, gravity):
        p1, p2, p3 = (np.array(p, float) for p in lp["points"])
        self.o = p1
        self.ex = (p2 - p1) / np.linalg.norm(p2 - p1)
        n = np.cross(p2 - p1, p3 - p1)
        self.n = n / np.linalg.norm(n)
        self.ey = np.cross(self.n, self.ex)
        g = np.asarray(gravity, float)
        self.up = self.n if self.n @ g < 0 else -self.n
        self.lp = lp
        d = lp["depth"]
        side = lp.get("projection", "both")
        self.lo, self.hi = (-d if side != "positive" else 0.0) - TOL, (d if side != "negative" else 0.0) + TOL

    def to2(self, X):
        r = np.asarray(X, float) - self.o
        return np.stack([r @ self.ex, r @ self.ey], axis=-1)

    def within(self, X):
        h = (np.asarray(X, float) - self.o) @ self.n
        return bool(np.all((h >= self.lo) & (h <= self.hi)))

    def project(self, X):
        X = np.asarray(X, float)
        return X - ((X - self.o) @ self.n) * self.n


class Distributor:
    """Distributes a point force on a Load Plane to the elements of a System."""

    def __init__(self, sys, plane, warn):
        self.sys, self.pl, self.warn = sys, plane, warn
        lp = plane.lp
        self.beams, self.shells = [], []
        if lp.get("beams", True):
            for b in sys.beams:
                X = sys.xyz[b.nodes]
                if not b.axial_only and plane.within(X):
                    self.beams.append((b, plane.to2(X)))
        if lp.get("shells", True):
            for c in sys.continua:
                if c.kind == "shell" and plane.within(sys.xyz[c.nodes]):
                    q = plane.to2(sys.xyz[c.nodes])
                    self.shells.append((c, q, q.min(axis=0) - TOL, q.max(axis=0) + TOL))
        if lp.get("list"):
            warn("the List of the Load Plane is not read: every element within its depth is eligible")
        self.mode = lp["distribution"]
        a = np.radians(lp.get("angle", 0.0))
        self.dirs = [np.array([np.cos(a), np.sin(a)])] if self.mode == "single" else [np.array([1.0, 0.0]), np.array([0.0, 1.0])]
        self.lost_moment = False

    # ------------------------------------------------------------------ shells
    def _in_shell(self, p):
        for c, q, lo, hi in self.shells:
            if np.any(p < lo) or np.any(p > hi):
                continue
            sh = c.sh
            tri = sh.name.startswith("tri")
            xi = np.array([1 / 3, 1 / 3]) if tri else np.zeros(2)
            for _ in range(20):
                N, dN = sh.N(xi)[0], sh.dN(xi)[0]
                r = p - N @ q
                J = (dN @ q).T
                try:
                    dxi = np.linalg.solve(J, r)
                except np.linalg.LinAlgError:
                    break
                xi = xi + dxi
                if np.abs(dxi).max() < 1e-12:
                    break
            e = 1e-7
            ok = (xi[0] >= -e and xi[1] >= -e and xi.sum() <= 1 + e) if tri else bool(np.all(np.abs(xi) <= 1 + e))
            if ok and np.abs(p - sh.N(xi)[0] @ q).max() < 1e-6:
                return c, sh.N(xi)[0]
        return None

    # ------------------------------------------------------------------- beams
    def _hits(self, p, d):
        """(t, beam, relative position) where the line p + t d crosses a Beam."""
        out = []
        for b, q in self.beams:
            e = q[1] - q[0]
            det = d[0] * -e[1] + e[0] * d[1]
            L2 = e @ e
            if L2 < 1e-18:
                continue
            if abs(det) < 1e-9 * np.sqrt(L2):
                continue                    # parallel to the span direction
            r = q[0] - p
            t = (r[0] * -e[1] + e[0] * r[1]) / det
            s = (d[0] * r[1] - d[1] * r[0]) / det
            if -1e-9 <= s <= 1 + 1e-9:
                out.append((t, b, min(max(s, 0.0), 1.0)))
        return out

    def _on_beam(self, p):
        best = None
        for b, q in self.beams:
            e = q[1] - q[0]
            L2 = e @ e
            if L2 < 1e-18:
                continue
            s = min(max((p - q[0]) @ e / L2, 0.0), 1.0)
            dist = np.linalg.norm(p - q[0] - s * e)
            if dist < 1e-6 and (best is None or dist < best[0]):
                best = (dist, b, s)
        return best

    def distribute(self, X):
        """[(kind, element, data, share)] for a unit force at the global point X; None when it reaches nothing.
        kind 'shell': data = shape function values; kind 'beam': data = relative position."""
        p = self.pl.to2(X)
        hit = self._in_shell(p)
        if hit:
            return [("shell", hit[0], hit[1], 1.0)]
        on = self._on_beam(p)
        if on:
            return [("beam", on[1], on[2], 1.0)]
        per = []
        single = []
        for d in self.dirs:
            hs = self._hits(p, d)
            pos = min((h for h in hs if h[0] > 0), key=lambda h: h[0], default=None)
            neg = max((h for h in hs if h[0] < 0), key=lambda h: h[0], default=None)
            if pos and neg:
                a, c = pos[0], -neg[0]
                per.append([("beam", pos[1], pos[2], c / (a + c)), ("beam", neg[1], neg[2], a / (a + c))])
            elif pos or neg:
                h = pos or neg
                single.append([("beam", h[1], h[2], 1.0)])
        if not per:
            if not single:
                return None
            self.lost_moment = True
            per = single[:1]
        return [(k, el, data, share / len(per)) for part in per for k, el, data, share in part]

    def apply(self, X, F, lc, scale=1.0):
        """Adds the force F (global, N) at X to the loads of the synthetic Loadcase lc. Returns False when lost."""
        parts = self.distribute(X)
        if parts is None:
            return False
        sys = self.sys
        for kind, el, data, share in parts:
            f = np.asarray(F, float) * share * scale
            if kind == "shell":
                P = sys.P.setdefault(lc, np.zeros(sys.ndof))
                for i, w in zip(el.nodes, data):
                    P[6 * i:6 * i + 3] += w * f
            else:
                el.loads.setdefault(lc, []).append(dict(kind="point", a=data * el.L, p=np.r_[el.R @ f, 0.0, 0.0, 0.0]))
        return True

    def clear(self, lc):
        self.sys.P.pop(lc, None)
        for b, _ in self.beams:
            b.loads.pop(lc, None)


class Road:
    """A Carriageway on its Load Plane: positions (s along the axis, t to the left) to global points."""

    def __init__(self, cw, plane):
        self.cw, self.pl = cw, plane
        self.pts = np.array([plane.project(p) for p in cw["axis"]])
        seg = np.diff(self.pts, axis=0)
        self.len = np.linalg.norm(seg, axis=1)
        self.dir = seg / self.len[:, None]
        self.cum = np.r_[0.0, np.cumsum(self.len)]
        self.L = float(self.cum[-1])
        self.width = cw["width"]

    def frame(self, s):
        k = int(min(max(np.searchsorted(self.cum, s, side="right") - 1, 0), len(self.len) - 1))
        e = self.dir[k]
        return self.pts[k] + (s - self.cum[k]) * e, e, np.cross(self.pl.up, e)

    def point(self, s, t):
        o, e, left = self.frame(s)
        return o + t * left

    def grid(self, ds, dt):
        ns, nt = max(int(np.ceil(self.L / ds - 1e-9)), 1), max(int(np.ceil(self.width / dt - 1e-9)), 1)
        s = np.minimum(np.arange(ns + 1) * ds, self.L)
        t = np.minimum(-self.width / 2 + np.arange(nt + 1) * dt, self.width / 2)
        return s, t


def _points(pkg, at, plane):
    """(global points, grids) of the Load Points; grids = [(road, s, t, first index)] for carriageway grids."""
    lp = at["load_points"]
    if "points" in lp:
        return np.array(lp["points"], float), []
    if "line" in lp:
        pts = np.array(lp["line"]["points"], float)
        ds = lp["line"]["spacing"]
        seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
        cum = np.r_[0.0, np.cumsum(seg)]
        s = np.arange(0.0, cum[-1] - 1e-9, ds)
        s = np.r_[s, cum[-1]]
        out = []
        for v in s:
            k = int(min(max(np.searchsorted(cum, v, side="right") - 1, 0), len(seg) - 1))
            out.append(pts[k] + (v - cum[k]) * (pts[k + 1] - pts[k]) / seg[k])
        return np.array(out), []
    c = lp["carriageways"]
    pts, grids = [], []
    for cid in c["carriageways"]:
        road = Road(pkg.obj(cid), plane)
        s, t = road.grid(*c["spacing"])
        grids.append((road, s, t, len(pts)))
        pts += [road.point(a, b) for a in s for b in t]
    return np.array(pts), grids


class Influence:
    """Influence values of the quantities of a System for a set of load points on a Load Plane."""

    def __init__(self, pkg, sys, plane_id, direction, warn):
        self.pkg, self.sys, self.warn = pkg, sys, warn
        self.plane = Plane(pkg.obj(plane_id), pkg.gravity)
        g = np.asarray(pkg.gravity, float)
        self.direction = np.asarray(direction, float) if direction is not None else g / np.linalg.norm(g)
        self.dist = Distributor(sys, self.plane, warn)
        for b in sys.beams:
            b.active = True
        sys.invalidate()
        K = sys.K_linear()
        _, Ks, nonlin = analysis.spring_state(sys, np.zeros(sys.ndof), {})
        if nonlin:
            warn("nonlinear DOF behaviours act with their stiffness at zero deformation [TR2]")
        Kr, self.dead = analysis._stabilise(analysis._reduce(sys, K + Ks))
        self.lu = spla.splu(Kr)

    def solve(self, points, extract, positions, quantities):
        """(kept point indices, {quantity: dict with values[load point, ...]})."""
        sys, T = self.sys, self.sys.T
        lc = "influence-unit-load"
        kept, blocks = [], {}
        for k, X in enumerate(points):
            self.dist.clear(lc)
            if not self.dist.apply(X, self.direction, lc):
                continue
            factors = {lc: 1.0}
            P = sys.load_vector(factors)
            u = T @ self.lu.solve(np.where(self.dead, 0.0, T.T @ P))
            q = extract(sys, analysis.Solution(sys, u, factors), positions)
            for name in quantities:
                if name in q:
                    blocks.setdefault(name, dict(q[name], values=[]))["values"].append(np.asarray(q[name]["values"]))
            kept.append(k)
        self.dist.clear(lc)
        for name in quantities:
            if name not in blocks:
                self.warn(f"quantity {name!r} is not available for this model")
        for b in blocks.values():
            b["values"] = np.array(b["values"])
        if len(kept) < len(points):
            self.warn(f"{len(points) - len(kept)} load points reach no element of the Load Plane and are left out [TR2]")
        if self.dist.lost_moment:
            self.warn("some load points have Beams on one side only: their load goes to that Beam, without its moment [F8]")
        return kept, blocks


def solve_influence(pkg, sys, task, case, positions, warn, extract, CaseResult):
    at = task["analysis_type"]
    if case.get("loads"):
        warn("the loads of the Case of an influence Task are ignored [TR2]")
    if at.get("list"):
        warn("the List of the Task is not read: every entity gets influence values")
    inf = Influence(pkg, sys, at["load_plane"], at.get("direction"), warn)
    points, _ = _points(pkg, at, inf.plane)
    kept, blocks = inf.solve(points, extract, positions, at.get("quantities", ["beam_force"]))
    cr = CaseResult(case["id"], dict(label=case.get("name", ""), task=task["id"], analysis_model=sys.am.id, analysis_type="influence",
                                     unit_load=1.0, direction=inf.direction))
    cr.quantities = blocks
    cr.load_points = points[kept]
    cr.lead = True
    return cr


# ---------------------------------------------------------------------------------------------- traffic [TR8]
class Surface:
    """Influence values of one quantity on the grid of a Carriageway: I[s index, t index, result entry]."""

    def __init__(self, road, s, t, values):
        self.road, self.s, self.t, self.I = road, s, t, values

    def line(self, tc):
        """Influence along the axis at the offset tc: (len(s), R); zero outside the width."""
        t = self.t
        if tc < t[0] - 1e-9 or tc > t[-1] + 1e-9:
            return np.zeros(self.I[:, 0].shape)
        j = int(min(max(np.searchsorted(t, tc, side="right") - 1, 0), len(t) - 2))
        w = min(max((tc - t[j]) / (t[j + 1] - t[j]), 0.0), 1.0)
        return (1 - w) * self.I[:, j] + w * self.I[:, j + 1]

    def along(self, line, sv):
        """Values of a line (len(s), R) at the positions sv: (len(sv), R); zero outside the axis."""
        s = self.s
        k = np.clip(np.searchsorted(s, sv, side="right") - 1, 0, len(s) - 2)
        w = np.clip((sv - s[k]) / (s[k + 1] - s[k]), 0.0, 1.0)
        out = (1 - w)[:, None] * line[k] + w[:, None] * line[k + 1]
        out[(sv < s[0] - 1e-9) | (sv > s[-1] + 1e-9)] = 0.0
        return out

    def strip(self, t0, t1, n=None, dt=0.5):
        """Integral of the unfavourable (positive) influence over the strip t0..t1 and the whole length: (R)."""
        n = n or max(1, int(round((t1 - t0) / dt)))
        h = (t1 - t0) / n
        ds = np.diff(self.s)[:, None]
        tot = 0.0
        for i in range(n):
            ln = np.maximum(self.line(t0 + (i + 0.5) * h), 0.0)
            tot = tot + (0.5 * (ln[:-1] + ln[1:]) * ds).sum(axis=0) * h
        return tot

    def vehicle(self, veh, tc, step, reverse=False):
        """Largest effect of a Vehicle on the line tc over its positions along the axis: (value (R), s0 (R))."""
        sgn = -1.0 if reverse else 1.0
        pos = [a["position"] * sgn for a in veh["axles"]]
        s0 = np.arange(self.s[0] - max(pos), self.s[-1] - min(pos) + step, step)
        V = np.zeros((len(s0), self.I.shape[2]))
        lines = {}
        for a, ap in zip(veh["axles"], pos):
            for wh in a["wheels"]:
                cw, cl = wh.get("contact") or (0.0, 0.0)
                pts = [(0.0, 0.0)] if not cw else [(dx * cl / 4, dy * cw / 4) for dx in (-1, 1) for dy in (-1, 1)]
                for dx, dy in pts:
                    tt = round(tc + sgn * wh["offset"] + dy, 9)
                    if tt not in lines:
                        lines[tt] = self.line(tt)
                    V += wh["load"] / len(pts) * self.along(lines[tt], s0 + ap + dx)
        k = V.argmax(axis=0)
        best = V[k, np.arange(V.shape[1])]
        return np.maximum(best, 0.0), np.where(best > 0, s0[k], np.nan)


def notional(width, rule):
    """(number of lanes, lane width) of a Carriageway without lanes [TR7]."""
    w = (rule or {}).get("width", 3.0)
    if (rule or {}).get("rule", "en_1991_2") == "fixed":
        return int(np.floor(width / w + 1e-9)), w
    if width < 5.4:
        return (1, 3.0) if width >= 3.0 else (1, width)
    if width < 6.0:
        return 2, width / 2
    return int(np.floor(width / 3.0 + 1e-9)), 3.0


class Placement:
    """The most unfavourable lanes, lane numbers and Vehicle positions for every result entry, by dynamic
    programming over the width: state = the lane numbers in use; step = a strip of remaining area or a lane."""

    def __init__(self, pkg, model, surfaces, dt, step):
        self.pkg, self.model, self.surfaces = pkg, model, surfaces
        self.loads = model.get("lanes") or []
        self.q_rem = model.get("remaining_udl", 0.0)
        self.R = surfaces[0].I.shape[2]
        self.dt, self.step = dt, step
        self.veh = {}

    def lane_load(self, number):
        return self.loads[min(number, len(self.loads)) - 1] if self.loads else {}

    def _edges(self, anchor_left):
        """Nodes and edges over all Carriageways. An edge: (from, to, number or 0, value (R), info)."""
        edges, node = [], 0
        const = np.zeros(self.R)
        nbits = sum(len([ln for ln in sf.road.cw["lanes"] if ln.get("loaded", True)]) if sf.road.cw.get("lanes")
                    else notional(sf.road.width, self.model.get("notional_lanes"))[0] for sf in self.surfaces)
        other = False
        for ci, sf in enumerate(self.surfaces):
            cw, W = sf.road.cw, sf.road.width
            if cw.get("lanes"):
                lanes = [ln for ln in cw["lanes"] if ln.get("loaded", True)]
                cuts = sorted((ln["offset"] - ln["width"] / 2, ln["offset"] + ln["width"] / 2) for ln in lanes)
                t = -W / 2
                for a, b in cuts + [(W / 2, W / 2)]:
                    if a - t > 1e-9 and self.q_rem:
                        const += self.q_rem * sf.strip(t, a, dt=self.dt)
                    t = b
                for ln in lanes:
                    U = sf.strip(ln["offset"] - ln["width"] / 2, ln["offset"] + ln["width"] / 2, dt=self.dt)
                    edges.append((node, node + 1, 0, np.zeros(self.R), None))
                    for k in range(1, nbits + 1):
                        edges.append((node, node + 1, k, None, (ci, sf, ln["offset"], ln["width"], U)))
                    node += 1
            else:
                n, w = notional(W, self.model.get("notional_lanes"))
                nsub = max(1, int(round(w / self.dt)))
                h = w / nsub
                J = int(np.floor(W / h + 1e-9))
                rest = W - J * h
                other = other or rest > 1e-9
                t0 = -W / 2 + (rest if anchor_left else 0.0)
                if rest > 1e-9 and self.q_rem:
                    const += self.q_rem * (sf.strip(-W / 2, t0, n=1) if anchor_left else sf.strip(t0 + J * h, W / 2, n=1))
                u = [sf.strip(t0 + j * h, t0 + (j + 1) * h, n=1) for j in range(J)]
                for j in range(J):
                    edges.append((node + j, node + j + 1, 0, self.q_rem * u[j], None))
                    if j + nsub <= J:
                        U = sum(u[j:j + nsub])
                        for k in range(1, nbits + 1):
                            edges.append((node + j, node + j + nsub, k, None, (ci, sf, t0 + j * h + w / 2, w, U)))
                node += J
        return edges, node, nbits, const, other

    def _vehicle(self, sf, vid, tc):
        key = (id(sf), vid, round(tc, 9))
        if key not in self.veh:
            self.veh[key] = sf.vehicle(self.pkg.obj(vid), tc, self.step)
        return self.veh[key]

    def _value(self, k, info):
        ci, sf, tc, w, U = info
        ll = self.lane_load(k)
        v = ll.get("udl", 0.0) * U
        if ll.get("vehicle"):
            v = v + self._vehicle(sf, ll["vehicle"], tc)[0]
        return v

    def solve(self):
        """(values (R), configurations per entry as a function entry -> dict)."""
        best = None
        for anchor in (False, True):
            edges, nnodes, nbits, const, other = self._edges(anchor)
            F = [dict() for _ in range(nnodes + 1)]
            back = [dict() for _ in range(nnodes + 1)]
            F[0][0] = const.copy()
            by_from = {}
            for i, e in enumerate(edges):
                by_from.setdefault(e[0], []).append(i)
            for nd in range(nnodes):
                for mask, val in F[nd].items():
                    for i in by_from.get(nd, []):
                        _, to, k, v, info = edges[i]
                        if k:
                            if k > nbits or mask >> (k - 1) & 1:
                                continue
                            v = self._value(k, info)
                            m2 = mask | 1 << (k - 1)
                        else:
                            m2 = mask
                        cand = val + v
                        if m2 not in F[to]:
                            F[to][m2] = cand.copy()
                            back[to][m2] = (np.full(self.R, i, np.int32), np.full(self.R, mask, np.int32))
                        else:
                            better = cand > F[to][m2]
                            F[to][m2] = np.where(better, cand, F[to][m2])
                            back[to][m2][0][better] = i
                            back[to][m2][1][better] = mask
            masks = sorted(F[nnodes])
            stack = np.array([F[nnodes][m] for m in masks])
            top = stack.argmax(axis=0)
            val = stack[top, np.arange(self.R)]
            run = dict(val=val, top=np.array(masks)[top], edges=edges, back=back, nnodes=nnodes)
            if best is None:
                best = [run]
            else:
                best.append(run)
            if not other:
                break
        vals = np.array([r["val"] for r in best])
        which = vals.argmax(axis=0)
        self.runs, self.which = best, which
        return vals[which, np.arange(self.R)]

    def configuration(self, r):
        """The governing placement of result entry r."""
        run = self.runs[self.which[r]]
        nd, mask = run["nnodes"], int(run["top"][r])
        lanes, vehicles = [], []
        while nd > 0:
            i, pm = run["back"][nd][mask]
            frm, to, k, v, info = run["edges"][int(i[r])]
            if k:
                ci, sf, tc, w, U = info
                ll = self.lane_load(k)
                val_u = ll.get("udl", 0.0) * U[r]
                s0 = np.nan
                if ll.get("vehicle"):
                    vv, ss = self._vehicle(sf, ll["vehicle"], tc)
                    s0 = ss[r]
                if val_u > 0 or s0 == s0:
                    lanes.append({"number": int(k), "carriageway": sf.road.cw["id"], "offset": round(float(tc), 6), "width": round(float(w), 6)})
                if s0 == s0:
                    o, e, _left = sf.road.frame(float(s0))
                    vehicles.append({"lane": int(k), "position": [round(float(x), 6) for x in sf.road.point(float(s0), tc)], "heading": [round(float(x), 9) for x in e]})
            nd, mask = frm, int(pm[r])
        lanes.sort(key=lambda d: d["number"])
        vehicles.sort(key=lambda d: d["lane"])
        return {"lanes": lanes, "vehicles": vehicles, "udl": "unfavourable"}


class Anywhere:
    """One Vehicle at the most unfavourable place and heading on the Carriageways [TR6]."""

    def __init__(self, pkg, model, surfaces, dt, step):
        self.veh, self.surfaces, self.dt, self.step = pkg.obj(model["vehicle"]), surfaces, dt, step
        self.R = surfaces[0].I.shape[2]

    def solve(self):
        cands = []
        for sf in self.surfaces:
            W = sf.road.width
            n = max(1, int(np.ceil(W / self.dt - 1e-9)))
            for tc in np.linspace(-W / 2, W / 2, n + 1):
                for rev in (False, True):
                    v, s0 = sf.vehicle(self.veh, float(tc), self.step, reverse=rev)
                    cands.append((v, s0, sf, float(tc), rev))
        stack = np.array([c[0] for c in cands])
        self.top = stack.argmax(axis=0)
        self.cands = cands
        return stack[self.top, np.arange(self.R)]

    def configuration(self, r):
        v, s0, sf, tc, rev = self.cands[int(self.top[r])]
        if not s0[r] == s0[r]:
            return {"lanes": [], "vehicles": [], "udl": "unfavourable"}
        o, e, _ = sf.road.frame(float(s0[r]))
        return {"lanes": [], "vehicles": [{"position": [round(float(x), 6) for x in sf.road.point(float(s0[r]), tc)],
                                             "heading": [round(float(x) * (-1 if rev else 1), 9) for x in e]}], "udl": "unfavourable"}


def solve_traffic(pkg, sys, task, case, positions, warn, extract, CaseResult):
    at = task["analysis_type"]
    if case.get("loads"):
        warn("the loads of the Case of a traffic Task are ignored [TR8]")
    if at.get("list"):
        warn("the List of the Task is not read: every entity gets values")
    cws = [pkg.obj(c) for c in at["carriageways"]]
    model = pkg.obj(at["load_model"])
    ds, dt = at.get("spacing", [1.0, 0.5])
    inf = Influence(pkg, sys, cws[0]["load_plane"], None, warn)
    names = at.get("quantities", ["beam_force"])
    grids, pts = [], []
    for cw in cws:
        road = Road(cw, inf.plane)
        s, t = road.grid(ds, dt)
        grids.append((road, s, t, len(pts)))
        pts += [road.point(a, b) for a in s for b in t]
    kept, blocks = inf.solve(np.array(pts), extract, positions, names)
    cr = CaseResult(case["id"], dict(label=case.get("name", ""), task=task["id"], analysis_model=sys.am.id, analysis_type="traffic"))
    confs, index, state = [], {}, {}
    anywhere = model.get("placement", "lanes") == "anywhere"
    for name, blk in blocks.items():
        vals = blk["values"]
        shape = vals.shape[1:]
        full = np.zeros((len(pts), int(np.prod(shape))))
        full[kept] = vals.reshape(len(kept), -1)
        out = np.zeros((full.shape[1], 2))
        gov = np.zeros((full.shape[1], 2), np.int32)
        for side, sign in enumerate((1.0, -1.0)):
            surfaces = [Surface(road, s, t, sign * full[k0:k0 + len(s) * len(t)].reshape(len(s), len(t), -1)) for road, s, t, k0 in grids]
            solver = (Anywhere if anywhere else Placement)(pkg, model, surfaces, dt, ds / 2)
            v = solver.solve()
            out[:, side] = sign * v
            for r in range(full.shape[1]):
                if v[r] <= 0:
                    key = '{"lanes": [], "vehicles": [], "udl": "unfavourable"}'
                else:
                    key = json.dumps(solver.configuration(r), sort_keys=True)
                if key not in index:
                    index[key] = len(confs)
                    confs.append(key)
                gov[r, side] = index[key]
        cr.quantities[name] = dict(blk, values=out.reshape(shape + (2,)), governing=gov.reshape(shape + (2,)))
        state[name] = full
    cr.configurations = confs
    # kept in memory (not written) for Cases that take a governing placement as their load (extension traffic_state)
    cr.traffic = dict(grids=grids, full=state, model=model, dt=dt, plane=cws[0]["load_plane"], direction=inf.direction)
    warn("traffic: Vehicles act as point loads per quarter of their contact area; the uniform loads act where they are unfavourable, "
         "on straight strips along the axis; lanes move across in steps of the lane width divided by a whole number near the grid spacing")
    return cr


# ------------------------------------------------------------------------------- Free Loads of a Loadcase [F1]
def _inside(poly, p):
    ins = False
    n = len(poly)
    for i in range(n):
        (x0, y0), (x1, y1) = poly[i], poly[(i + 1) % n]
        if (y0 > p[1]) != (y1 > p[1]) and p[0] < (x1 - x0) * (p[1] - y0) / (y1 - y0) + x0:
            ins = not ins
    return ins


def apply_free_loads(sys):
    """Distributes the Free Loads of the Structural Model that no analysis Load refers to by `source`, as point
    loads on their Load Plane: a line in pieces of at most 0.25 m, an area in cells of about 0.25 m (at most
    about 2000). Free Temperature Loads are not applied."""
    pkg = sys.pkg
    free = (pkg.structural or {}).get("free_loads") or []
    if not free:
        return
    done = {ld.get("source") for ld in sys.am.loads}
    dists = {}
    lost = {}
    for ld in free:
        if ld["id"] in done:
            continue
        t, lc = ld["type"], ld["loadcase"]
        if t == "FreeTemperatureLoad":
            sys.warn("Free Temperature Loads are not applied")
            continue
        pid = ld["load_plane"]
        if pid not in dists:
            pl = Plane(pkg.obj(pid), pkg.gravity)
            dists[pid] = (pl, Distributor(sys, pl, sys.warn))
        pl, dist = dists[pid]
        force = lambda v: np.array([v.get(k, 0.0) for k in ("fx", "fy", "fz")])
        pts = []                                   # (global point, force)
        if t == "FreePointLoad":
            pts.append((np.array(ld["position"], float), force(ld["values"])))
        elif t == "FreeLineLoad":
            P = ld["points"]
            for a, b in zip(P[:-1], P[1:]):
                xa, xb = np.array(a["point"], float), np.array(b["point"], float)
                qa, qb = force(a["values"]), force(b["values"])
                L = np.linalg.norm(xb - xa)
                n = max(4, int(np.ceil(L / 0.25)))
                for i in range(n):
                    s = (i + 0.5) / n
                    pts.append((xa + s * (xb - xa), (qa + s * (qb - qa)) * L / n))
        elif t == "FreeAreaLoad":
            poly = pl.to2(np.array(ld["polygon"], float))
            lo, hi = poly.min(axis=0), poly.max(axis=0)
            area = abs(sum(poly[i][0] * poly[(i + 1) % len(poly)][1] - poly[(i + 1) % len(poly)][0] * poly[i][1] for i in range(len(poly)))) / 2
            h = max(0.25, np.sqrt(area / 2000.0))
            nx, ny = max(1, int(np.ceil((hi[0] - lo[0]) / h))), max(1, int(np.ceil((hi[1] - lo[1]) / h)))
            cells = [(lo[0] + (i + 0.5) * (hi[0] - lo[0]) / nx, lo[1] + (j + 0.5) * (hi[1] - lo[1]) / ny) for i in range(nx) for j in range(ny)]
            cells = [c for c in cells if _inside(poly, c)]
            da = area / max(len(cells), 1)
            if ld["distribution"] == "field":
                F = ld["field"]
                fp = pl.to2(np.array([f["point"] for f in F], float))
                A = np.c_[np.ones(3), fp]
                coef = np.linalg.solve(A, np.array([force(f["values"]) for f in F]))       # (3, 3): value = [1, x, y] @ coef
                val = lambda c: np.array([1.0, c[0], c[1]]) @ coef
            else:
                q = force(ld["values"])
                val = lambda c: q
            for c in cells:
                pts.append((pl.o + c[0] * pl.ex + c[1] * pl.ey, val(c) * da))
        else:
            sys.warn(f"Free Load type {t} is not supported and is skipped")
            continue
        tot = sum(np.linalg.norm(f) for _, f in pts)
        miss = sum(np.linalg.norm(f) for X, f in pts if not dist.apply(X, f, lc))
        if miss > 1e-12 * max(tot, 1e-30):
            lost[ld.get("name") or ld["id"]] = miss / tot
    for name, share in lost.items():
        sys.warn(f"Free Load {name}: {100 * share:.1f} % of the load lands on no element of its Load Plane and is lost [F8]")
    if any(d.lost_moment for _, d in dists.values()):
        sys.warn("some Free Load points have Beams on one side only: their load goes to that Beam, without its moment [F8]")


# ------------------------------------------------------------ a governing placement as a load (extension traffic_state)
def entry_index(cr, sel):
    """(quantity, flat entry index, side 0 = max / 1 = min) of a selector
    {quantity, element, position, component, extreme} on the result of a traffic Case."""
    name = sel.get("quantity", "beam_force")
    q = cr.quantities[name]
    rows = list(q["rows"])
    shape = np.asarray(q["values"]).shape[:-1]
    comps = q["components"].split()
    idx = [rows.index(sel["element"])]
    if len(shape) == 3:
        idx.append(int(sel.get("position", 0)) % shape[1])
    idx.append(comps.index(sel["component"]))
    return name, int(np.ravel_multi_index(tuple(idx), shape)), 0 if sel.get("extreme", "max") == "max" else 1


def governing_load(pkg, sys, cr, sel, lc, warn):
    """Adds to the synthetic Loadcase lc of sys the placement of the traffic Case result cr that governs the
    selected entry: the uniform loads on the parts of their lanes (or of the remaining area) where the influence is
    unfavourable, and the wheels of the Vehicles. Every force goes to the load points of the Carriageway grid with the
    weights that the traffic calculation gives them, so that the static result of lc is the traffic value."""
    tr = getattr(cr, "traffic", None)
    if tr is None:
        raise ValueError("the traffic Case was not calculated in this run")
    name, r, side = entry_index(cr, sel)
    sign = 1.0 if side == 0 else -1.0
    conf = json.loads(cr.configurations[int(np.asarray(cr.quantities[name]["governing"]).reshape(-1, 2)[r, side])])
    model = tr["model"]
    dist = Distributor(sys, Plane(pkg.obj(tr["plane"]), pkg.gravity), warn)
    lanes_of = lambda k: (model.get("lanes") or [{}])[min(k, len(model.get("lanes") or [{}])) - 1]
    weights = {}                                              # load point index -> force (N, along the direction)
    for road, s, t, k0 in tr["grids"]:
        I = sign * tr["full"][name][k0:k0 + len(s) * len(t), r].reshape(len(s), len(t))
        cid = road.cw["id"]
        lanes = [ln for ln in conf["lanes"] if ln["carriageway"] == cid]

        def add(si, tt, F):
            """F at (s[si], tt), split linearly between the grid lines of t."""
            j = int(min(max(np.searchsorted(t, tt, side="right") - 1, 0), len(t) - 2))
            w = min(max((tt - t[j]) / (t[j + 1] - t[j]), 0.0), 1.0)
            for jj, ww in ((j, 1 - w), (j + 1, w)):
                if ww:
                    key = k0 + si * len(t) + jj
                    weights[key] = weights.get(key, 0.0) + F * ww

        def strip(t0, t1, q, n=None):
            if q <= 0 or t1 - t0 <= 1e-12:
                return
            n = n or max(1, int(round((t1 - t0) / tr["dt"])))
            h = (t1 - t0) / n
            ds = np.diff(s)
            trap = np.r_[ds, 0.0] / 2 + np.r_[0.0, ds] / 2
            for i in range(n):
                tc = t0 + (i + 0.5) * h
                j = int(min(max(np.searchsorted(t, tc, side="right") - 1, 0), len(t) - 2))
                w = min(max((tc - t[j]) / (t[j + 1] - t[j]), 0.0), 1.0)
                ln = (1 - w) * I[:, j] + w * I[:, j + 1]
                for si in np.flatnonzero(ln > 0):
                    add(si, tc, q * trap[si] * h)
        W = road.width
        q_rem = model.get("remaining_udl", 0.0)
        if road.cw.get("lanes"):
            # marked lanes: a lane without a number carries nothing; the remaining area is outside all loaded lanes
            marked = [m for m in road.cw["lanes"] if m.get("loaded", True)]
            cuts = sorted((m["offset"] - m["width"] / 2, m["offset"] + m["width"] / 2) for m in marked)
            t_at = -W / 2
            for a, b in cuts:
                strip(t_at, a, q_rem)
                t_at = b
            strip(t_at, W / 2, q_rem)
            for ln in lanes:
                strip(ln["offset"] - ln["width"] / 2, ln["offset"] + ln["width"] / 2, lanes_of(ln["number"]).get("udl", 0.0))
        else:
            cuts = sorted((ln["offset"] - ln["width"] / 2, ln["offset"] + ln["width"] / 2, ln["number"]) for ln in lanes)
            t_at = -W / 2
            for a, b, k in cuts:
                strip(t_at, a, q_rem)
                strip(a, b, lanes_of(k).get("udl", 0.0))
                t_at = b
            strip(t_at, W / 2, q_rem)
        for v in conf["vehicles"]:
            if "lane" in v:
                ln = next(x for x in lanes if x["number"] == v["lane"])
                veh, tc, sgn = pkg.obj(lanes_of(v["lane"])["vehicle"]), ln["offset"], 1.0
            else:
                veh = pkg.obj(model["vehicle"])
                o, e, _ = road.frame(0.0)
                sgn = 1.0 if np.dot(v["heading"], e) > 0 else -1.0
                tc = float(np.dot(np.asarray(v["position"]) - road.point(0.0, 0.0), road.frame(0.0)[2]))
            s0 = float(np.dot(np.asarray(v["position"]) - road.pts[0], road.dir[0])) if len(road.len) == 1 else _along(road, v["position"])
            for a in veh["axles"]:
                for wh in a["wheels"]:
                    cw, cl = wh.get("contact") or (0.0, 0.0)
                    pts = [(0.0, 0.0)] if not cw else [(dx * cl / 4, dy * cw / 4) for dx in (-1, 1) for dy in (-1, 1)]
                    for dx, dy in pts:
                        sv = s0 + sgn * a["position"] + dx
                        if sv < s[0] - 1e-9 or sv > s[-1] + 1e-9:
                            continue
                        k = int(np.clip(np.searchsorted(s, sv, side="right") - 1, 0, len(s) - 2))
                        w = float(np.clip((sv - s[k]) / (s[k + 1] - s[k]), 0.0, 1.0))
                        for kk, ww in ((k, 1 - w), (k + 1, w)):
                            if ww:
                                add(kk, round(tc + sgn * wh["offset"] + dy, 9), wh["load"] / len(pts) * ww)
    pts = [road.point(a, b) for road, s, t, k0 in tr["grids"] for a in s for b in t]
    lost = 0.0
    for key, F in weights.items():
        if not dist.apply(pts[key], F * np.asarray(tr["direction"], float), lc):
            lost += F
    if lost:
        warn(f"traffic_state: {lost:.4g} N of the governing placement lands on no element of the Load Plane")
    # kept in memory for drawing: the forces on the load points and the influence surface of the entry
    conf["forces"] = [(np.asarray(pts[key], float), float(F)) for key, F in weights.items()]
    conf["influence"] = (np.asarray(pts, float), np.concatenate([tr["full"][name][k0:k0 + len(s) * len(t), r] for road, s, t, k0 in tr["grids"]]))
    return conf


def _along(road, X):
    """Position s along a polyline axis of the point X (nearest segment)."""
    X = np.asarray(X, float)
    best = None
    for k in range(len(road.len)):
        d = X - road.pts[k]
        a = min(max(float(d @ road.dir[k]), 0.0), road.len[k])
        dist = np.linalg.norm(d - a * road.dir[k])
        if best is None or dist < best[0]:
            best = (dist, road.cum[k] + a)
    return best[1]
