"""Tendon forces after friction and anchor slip, and the forces a Tendon puts on the structure (prestress.md §1).

Used by the generator to turn a Tendon into loads. The same functions are in the solver osmf-solve
(`osmf_solver.concrete`), which tests them against the closed-form camber of a parabolic tendon.
"""
from __future__ import annotations

import numpy as np


def tendon_force(points, jacking_force, friction=0.0, wobble=0.0, anchor_slip=0.0, jacking_end="start", ea=None):
    """Force at the points of a Tendon path after friction and anchor slip (prestress.md §1.2).

    points       (n, 3) path points
    friction     mu; wobble k in rad/m; P(x) = P0 exp(-mu (theta(x) + k x))
    anchor_slip  draw-in in m at each jacking end; needs ea = E_p A_p in N
    Returns (x, P): the path length and the force at each point. The angle change at a point acts at that point;
    the force given there is the one just beyond it, seen from the jacking end."""
    pts = np.asarray(points, float)
    seg = np.diff(pts, axis=0)
    ln = np.linalg.norm(seg, axis=1)
    t = seg / ln[:, None]
    x = np.concatenate([[0.0], np.cumsum(ln)])
    ang = np.zeros(len(pts))
    ang[1:-1] = np.arccos(np.clip(np.einsum("ij,ij->i", t[:-1], t[1:]), -1.0, 1.0))

    def from_start(xx, aa):
        theta = np.cumsum(aa)
        P = jacking_force * np.exp(-friction * (theta + wobble * xx))
        if anchor_slip:
            if ea is None:
                raise ValueError("anchor_slip needs ea = E_p A_p")
            target = anchor_slip * ea

            def area(ls):                         # 2 * integral of (P(x) - P(ls)) over 0..ls
                xs = np.linspace(0.0, ls, 400)
                ps = np.interp(xs, xx, P)
                return 2 * np.trapezoid(ps - ps[-1], xs)
            if area(xx[-1]) <= target:
                # the slip reaches the far end: the whole curve drops; without friction by slip * ea / length everywhere
                ps_mirror = 2 * P[-1] - P
                rest = (target - area(xx[-1])) / (2 * xx[-1]) * 2
                P = ps_mirror - rest
            else:
                lo, hi = 0.0, xx[-1]
                for _ in range(80):
                    mid = 0.5 * (lo + hi)
                    lo, hi = (mid, hi) if area(mid) < target else (lo, mid)
                ls = 0.5 * (lo + hi)
                pl = np.interp(ls, xx, P)
                P = np.where(xx < ls, 2 * pl - P, P)
        return P
    if jacking_end == "start":
        P = from_start(x, ang)
    elif jacking_end == "end":
        P = from_start(x[-1] - x[::-1], ang[::-1])[::-1]
    else:
        P = np.maximum(from_start(x, ang), from_start(x[-1] - x[::-1], ang[::-1])[::-1])
    return x, P


def tendon_point_forces(points, P):
    """Forces of a stressed Tendon on the structure at its path points (n, 3): the anchor forces at the ends, and
    at every point in between the deviation force and the friction. P is the force at the points; a segment carries
    the mean of its two ends. The forces are in equilibrium with each other."""
    pts = np.asarray(points, float)
    seg = np.diff(pts, axis=0)
    t = seg / np.linalg.norm(seg, axis=1)[:, None]
    Ps = 0.5 * (np.asarray(P[:-1], float) + np.asarray(P[1:], float))
    F = np.zeros_like(pts)
    F[:-1] += Ps[:, None] * t        # each segment pulls its start point forward
    F[1:] -= Ps[:, None] * t         # and its end point back
    return F
