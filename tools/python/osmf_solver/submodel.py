"""Submodelling: a local Analysis Model driven at its cut boundary by the displacements of a global calculation.

The Task of the local model names, in its extension `osmf_solver`:

    "submodel": { "nodes": [UUID, …],                 the boundary nodes of the local model
                  "driving": { "<Case>": "<driving Case>", … },
                  "tolerance": 0.05 }                  largest distance in m from a node to the global model

Each boundary node gets the displacement of the global model at its position as a prescribed displacement, and
the rotation too where the global model has one. The global displacement at a point comes from, in this order:

  Solids  the element that contains the point, by its shape functions (no rotation);
  Shells  the element whose mid-surface is nearest within the tolerance: u = sum N (u + theta x d), with d from the
          point on the mid-surface to the node, so a node above or below the surface follows the rotation;
  Beams   the nearest point of the nearest Beam axis within the tolerance: the axis moves with the cubic
          (Hermite) line through its end displacements and rotations, and the section stays plane: u + theta x d.
          Element loads between the ends of a global Beam are not in that line.

The local calculation is linear static with the loads of its own Case; loads on the cut-out part that are also
in the global model must be given again in the local model. The global model is taken without imperfections and
in its base state.

Cuts can also be loaded instead of driven (`force_nodes`): the nodes of one cut get the section forces of the
nearest global Beam at that cut, spread like `loads`, as the force that the removed part exerts on the kept part.
The local model then needs displacement-driven `nodes` at one cut at least, to hold it; the reactions there must
then be the section forces of the global model at that cut (equilibrium of the joint). This suits a joint
that is much stiffer than the Beams that meet in it: driven by displacements, such a joint takes more force than
the global model gives it. `force_factor` scales these forces (0.5 for one of two equal sides of a joint).

A member of the global model that ends in the cut-out part but is not in the local model (a cross girder at a
truss joint) passes its force with `loads`: [{ "nodes": [local node, …], "beam": <global beam element>,
"node": <global node where it ends> }]. The force and moment that this Beam exerts on that node in the driving Case
are spread over the local nodes: the force evenly, the moment as forces M x r / sum |r|^2 about their centre (exact
for a moment normal to the plane of the nodes; the part in that plane is lost on a membrane).
"""
from __future__ import annotations

import copy

import numpy as np


class Field:
    """The displacement field of a solved System, for points in space."""

    def __init__(self, sys, u, tol):
        self.sys, self.tol = sys, tol
        self.u = u.reshape(-1, 6)
        self.solids = [c for c in sys.continua if c.kind == "solid"]
        self.shells = [c for c in sys.continua if c.kind == "shell"]
        self.beams = [b for b in sys.beams if not b.axial_only]
        self.boxes = {id(c): (sys.xyz[c.nodes].min(axis=0) - tol, sys.xyz[c.nodes].max(axis=0) + tol) for c in self.solids + self.shells}

    def _solid(self, X):
        for c in self.solids:
            lo, hi = self.boxes[id(c)]
            if np.any(X < lo) or np.any(X > hi):
                continue
            q, sh = self.sys.xyz[c.nodes], c.sh
            xi = np.full(3, 0.25) if sh.name.startswith(("tet", "pyr")) else np.zeros(3)
            if sh.name.startswith("wedge"):
                xi = np.array([1 / 3, 1 / 3, 0.0])
            ok = True
            for _ in range(25):
                N, dN = sh.N(xi)[0], sh.dN(xi)[0]
                r = X - N @ q
                try:
                    dxi = np.linalg.solve((dN @ q).T, r)
                except np.linalg.LinAlgError:
                    ok = False
                    break
                xi = xi + dxi
                if np.abs(dxi).max() < 1e-12:
                    break
            if not ok or np.linalg.norm(X - sh.N(xi)[0] @ q) > 1e-7 * max(1.0, np.abs(q).max()):
                continue
            e, n = 1e-6, sh.name
            if n.startswith("hex"):
                inside = np.all(np.abs(xi) <= 1 + e)
            elif n.startswith("tet"):
                inside = np.all(xi >= -e) and xi.sum() <= 1 + e
            elif n.startswith("wedge"):
                inside = xi[0] >= -e and xi[1] >= -e and xi[0] + xi[1] <= 1 + e and abs(xi[2]) <= 1 + e
            else:
                inside = np.all(np.abs(xi[:2]) <= 1 + e) and -e <= xi[2] <= 1 + e
            if inside:
                return sh.N(xi)[0] @ self.u[c.nodes, :3], None
        return None

    def _shell(self, X):
        best = None
        for c in self.shells:
            lo, hi = self.boxes[id(c)]
            if np.any(X < lo) or np.any(X > hi):
                continue
            q, sh = self.sys.xyz[c.nodes], c.sh
            tri = sh.name.startswith("tri")
            xi = np.array([1 / 3, 1 / 3]) if tri else np.zeros(2)
            for _ in range(25):                         # closest point of the surface: Gauss-Newton
                N, dN = sh.N(xi)[0], sh.dN(xi)[0]
                A = (dN @ q).T                          # (3, 2) tangents
                r = X - N @ q
                dxi = np.linalg.lstsq(A, r, rcond=None)[0]
                xi = xi + dxi
                if np.abs(dxi).max() < 1e-12:
                    break
            e = 1e-6
            inside = (xi[0] >= -e and xi[1] >= -e and xi.sum() <= 1 + e) if tri else bool(np.all(np.abs(xi) <= 1 + e))
            if not inside:
                continue
            N = sh.N(xi)[0]
            d = X - N @ q
            dist = np.linalg.norm(d)
            if dist <= self.tol and (best is None or dist < best[0]):
                th = N @ self.u[c.nodes, 3:]
                best = (dist, N @ self.u[c.nodes, :3] + np.cross(th, d), th)
        return None if best is None else best[1:]

    def _beam(self, X):
        best = None
        for b in self.beams:
            xi_, xj_ = self.sys.xyz[b.nodes[0]] + b.o[0], self.sys.xyz[b.nodes[1]] + b.o[1]
            e = xj_ - xi_
            L = np.linalg.norm(e)
            s = min(max((X - xi_) @ e / (L * L), 0.0), 1.0)
            P = xi_ + s * e
            d = X - P
            dist = np.linalg.norm(d)
            if dist > self.tol or (best is not None and dist >= best[0]):
                continue
            dl = b.A @ self.u[b.nodes].ravel()         # local deformations of the two ends, at the member axis
            ui, ti, uj, tj = dl[0:3], dl[3:6], dl[6:9], dl[9:12]
            h = [1 - 3 * s * s + 2 * s ** 3, L * (s - 2 * s * s + s ** 3), 3 * s * s - 2 * s ** 3, L * (-s * s + s ** 3)]
            dh = [(-6 * s + 6 * s * s) / L, 1 - 4 * s + 3 * s * s, (6 * s - 6 * s * s) / L, -2 * s + 3 * s * s]
            ul = np.array([(1 - s) * ui[0] + s * uj[0],
                           h[0] * ui[1] + h[1] * ti[2] + h[2] * uj[1] + h[3] * tj[2],
                           h[0] * ui[2] - h[1] * ti[1] + h[2] * uj[2] - h[3] * tj[1]])
            tl = np.array([(1 - s) * ti[0] + s * tj[0],
                           -(dh[0] * ui[2] - dh[1] * ti[1] + dh[2] * uj[2] - dh[3] * tj[1]),
                           dh[0] * ui[1] + dh[1] * ti[2] + dh[2] * uj[1] + dh[3] * tj[2]])
            th = b.R.T @ tl
            best = (dist, b.R.T @ ul + np.cross(th, d), th)
        return None if best is None else best[1:]

    def at(self, X):
        """(displacement (3), rotation (3) or None) at the point X; None when the global model is not there."""
        X = np.asarray(X, float)
        return self._solid(X) or self._shell(X) or self._beam(X)


def prepare(am, field, nodes, warn):
    """(a copy of the Analysis Model with the boundary nodes held, {node index: (u, rotation or None)})."""
    values, missing = {}, 0
    am2 = copy.copy(am)
    sup = [dict(s or {}) for s in am.supports]
    for uid in nodes:
        i = am.node_index[uid]
        got = field.at(am.xyz[i])
        if got is None:
            missing += 1
            continue
        values[i] = got
        for k in ("x", "y", "z") + (("xx", "yy", "zz") if got[1] is not None else ()):
            sup[i][k] = "fixed"
    am2.supports = sup
    if missing:
        warn(f"submodel: {missing} boundary nodes are further than the tolerance from the global model; they are left free")
    return am2, values


def apply(sys_local, values, lc):
    pr = sys_local.prescribed.setdefault(lc, {})
    for i, (u, th) in values.items():
        for k in range(3):
            pr[6 * i + k] = float(u[k])
        if th is not None:
            for k in range(3):
                pr[6 * i + 3 + k] = float(th[k])


def beam_end_load(gsys, u, factors, beam_id, node_id):
    """(force (3), moment (3), position) that the global Beam beam_id exerts on its end node node_id."""
    b = next((b for b in gsys.beams if b.row["id"] == beam_id), None)
    if b is None:
        raise KeyError(f"submodel loads: {beam_id} is not a beam of the global model")
    i = gsys.am.node_index[node_id]
    k = b.nodes.index(i)
    f = b.A.T @ b.end_forces(u, b.local_loads(factors))       # on the element, at its node DOFs (global)
    on_node = -f[6 * k:6 * k + 6]
    return on_node[:3], on_node[3:], gsys.xyz[i]


def apply_loads(sys_local, items, lc):
    """items: [(local node indices, F, M, position)]: spreads each force and moment over the nodes."""
    P = sys_local.P.setdefault(lc, np.zeros(sys_local.ndof))
    for idx, F, M, X in items:
        pts = sys_local.xyz[idx]
        c = pts.mean(axis=0)
        r = pts - c
        Mc = M + np.cross(X - c, F)
        S = float((r * r).sum())
        for i, ri in zip(idx, r):
            P[6 * i:6 * i + 3] += F / len(idx) + (np.cross(Mc, ri) / S if S > 0 else 0.0)


def nearest_beam(gsys, X, tol):
    """(Beam, relative position s, point on the axis) of the Beam axis nearest to X within tol, or None."""
    best = None
    for b in gsys.beams:
        xi_, xj_ = gsys.xyz[b.nodes[0]] + b.o[0], gsys.xyz[b.nodes[1]] + b.o[1]
        e = xj_ - xi_
        L = np.linalg.norm(e)
        s = min(max((X - xi_) @ e / (L * L), 0.0), 1.0)
        dist = np.linalg.norm(X - (xi_ + s * e))
        if dist <= tol and (best is None or dist < best[0]):
            best = (dist, b, s, xi_ + s * e)
    return None if best is None else best[1:]


def cut_loads(gsys, u, factors, am_local, nodes, tol, warn, factor=1.0):
    """Groups the force nodes by the global Beam nearest to them and returns the items for apply_loads: the section
    forces of that Beam at the cut, as the force of the removed part on the kept part (the side of the local
    model's centre)."""
    centre = am_local.xyz.mean(axis=0)
    groups = {}
    for uid in nodes:
        i = am_local.node_index[uid]
        got = nearest_beam(gsys, am_local.xyz[i], tol)
        if got is None:
            continue
        b, s, P = got
        key = (b.index, round(s, 3))
        groups.setdefault(key, [b, [], []])
        groups[key][1].append(i)
        groups[key][2].append(s)
    items = []
    for b, idx, ss in groups.values():
        s = float(np.mean(ss))
        loads = b.local_loads(factors)
        S = b.el.section_forces(b.end_forces(u, loads), loads, [s])[0]      # j-side on i-side, local axes
        xi_, xj_ = gsys.xyz[b.nodes[0]] + b.o[0], gsys.xyz[b.nodes[1]] + b.o[1]
        P = xi_ + s * (xj_ - xi_)
        sign = 1.0 if (centre - P) @ (xj_ - xi_) < 0 else -1.0             # kept part on the i-side: +S
        items.append((np.array(idx), factor * sign * (b.R.T @ S[:3]), factor * sign * (b.R.T @ S[3:]), P))
    missing = len(nodes) - sum(len(v[1]) for v in groups.values())
    if missing:
        warn(f"submodel: {missing} force nodes are further than the tolerance from a global Beam; they are left free")
    return items
