"""Building blocks for prestressed and time-dependent concrete: the force along a Tendon [PT1], its equivalent
forces on the structure, and creep and shrinkage by EN 1992-1-1:2004 (3.1.4 and Annex B).

These are functions, not yet part of an Analysis Type: the staged analysis that uses them is not built.
"""
from __future__ import annotations

import math

import numpy as np


# ------------------------------------------------------------------ tendons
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
        if anchor_slip and friction * (theta[-1] + wobble * xx[-1]) > 0:
            if ea is None:
                raise ValueError("anchor_slip needs ea = E_p A_p")
            target = anchor_slip * ea

            def area(ls):                         # 2 * integral of (P(x) - P(ls)) over 0..ls
                xs = np.linspace(0.0, ls, 400)
                ps = np.interp(xs, xx, P)
                return 2 * np.trapezoid(ps - ps[-1], xs)
            if area(xx[-1]) <= target:
                # the slip reaches the far end: the whole curve drops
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


# ----------------------------------------------------- creep and shrinkage
CEMENT = {"S": (3.0, 0.13, -1), "N": (4.0, 0.12, 0), "R": (6.0, 0.11, 1)}


def creep_coefficient(t, t0, fcm, rh, h0, cement="N", temperature_adjusted_t0=None):
    """phi(t, t0) by EN 1992-1-1:2004 Annex B.1. t, t0 in days; fcm in MPa; rh in %; h0 = 2 Ac / u in mm."""
    a1, a2, a3 = (35 / fcm) ** 0.7, (35 / fcm) ** 0.2, (35 / fcm) ** 0.5
    if fcm <= 35:
        phi_rh = 1 + (1 - rh / 100) / (0.1 * h0 ** (1 / 3))
        beta_h = min(1.5 * (1 + (0.012 * rh) ** 18) * h0 + 250, 1500)
    else:
        phi_rh = (1 + (1 - rh / 100) / (0.1 * h0 ** (1 / 3)) * a1) * a2
        beta_h = min(1.5 * (1 + (0.012 * rh) ** 18) * h0 + 250 * a3, 1500 * a3)
    t0e = t0 if temperature_adjusted_t0 is None else temperature_adjusted_t0
    t0e = max(t0e * (9 / (2 + t0e ** 1.2) + 1) ** CEMENT[cement][2], 0.5)      # B.9: type of cement
    phi0 = phi_rh * 16.8 / math.sqrt(fcm) / (0.1 + t0e ** 0.20)
    if math.isinf(t):
        return phi0
    return phi0 * ((t - t0) / (beta_h + t - t0)) ** 0.3 if t > t0 else 0.0


def drying_shrinkage_basic(fcm, rh, cement="N"):
    """eps_cd,0 by Annex B.2 (B.11, B.12), as a positive strain."""
    ads1, ads2, _ = CEMENT[cement]
    return 0.85 * (220 + 110 * ads1) * math.exp(-ads2 * fcm / 10) * 1e-6 * 1.55 * (1 - (rh / 100) ** 3)


def shrinkage_strain(t, ts, fck, rh, h0, cement="N"):
    """Total shrinkage eps_cs(t) = eps_cd + eps_ca by EN 1992-1-1:2004 3.1.4 (6), as a positive strain.
    t and ts (end of curing) in days; fck in MPa; h0 in mm."""
    fcm = fck + 8
    kh = float(np.interp(h0, [100, 200, 300, 500], [1.0, 0.85, 0.75, 0.70]))
    if math.isinf(t):
        bds, bas = 1.0, 1.0
    else:
        bds = (t - ts) / ((t - ts) + 0.04 * math.sqrt(h0 ** 3)) if t > ts else 0.0
        bas = 1 - math.exp(-0.2 * math.sqrt(max(t, 0.0)))
    return bds * kh * drying_shrinkage_basic(fcm, rh, cement) + bas * 2.5 * (fck - 10) * 1e-6


def effective_modulus(ecm, phi, ageing=0.8):
    """Age-adjusted effective modulus E_cm / (1 + chi phi)."""
    return ecm / (1 + ageing * phi)
