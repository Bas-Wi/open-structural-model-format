"""Cable as an exact elastic catenary [B28, B29] (beams.md §3.5).

The cable has the unstressed length L0 and the axial stiffness EA, and carries a uniform load q (N per m of
unstressed length, a global vector). With t0 the tension vector at end I (the force of the cable on Node I),
the tension vector at the unstressed arc length s is t(s) = t0 - q s, and the vector from I to J is

    d = int_0^L0 t/|t| (1 + |t|/EA) ds

which has a closed form. The element solves t0 from d with Newton's method.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq


def span(t0, q, L0, EA):
    """Vector from I to J for the end tension t0. Works with complex t0 (complex-step derivative)."""
    w = float(np.sqrt(q @ q))
    e = q / w
    v = t0 @ e
    h = t0 - v * e
    H2 = h @ h + (1e-14 * w * L0) ** 2
    H = np.sqrt(H2)
    v1 = v - w * L0
    T0, T1 = np.sqrt(H2 + v * v), np.sqrt(H2 + v1 * v1)
    return h / w * (np.arcsinh(v / H) - np.arcsinh(v1 / H)) + e * (T0 - T1) / w + (t0 * L0 - q * L0 ** 2 / 2) / EA


def flexibility(t0, q, L0, EA):
    """dd/dt0 (3x3) by the complex step."""
    G = np.zeros((3, 3))
    hstep = 1e-30
    for k in range(3):
        tc = t0.astype(complex)
        tc[k] += 1j * hstep
        G[:, k] = span(tc, q, L0, EA).imag / hstep
    return G


def solve(d, q, L0, EA, t0=None, tol=1e-12):
    """End tension t0 (force of the cable on Node I) and the stiffness K = dt0/dd for the span vector d.

    Without load (|q| L0 negligible) the cable is a straight tension-only bar."""
    l = float(np.linalg.norm(d))
    w = float(np.linalg.norm(q))
    T = EA * (l - L0) / L0
    if w == 0.0 or w * L0 <= 1e-9 * T:
        if T <= 0 or l == 0:
            return np.zeros(3), np.zeros((3, 3))
        x = d / l
        return T * x, EA / L0 * np.outer(x, x) + T / l * (np.eye(3) - np.outer(x, x))
    if t0 is None or not np.all(np.isfinite(t0)) or not np.any(t0):
        f = np.sqrt(3 * l * max(L0 - l, 1e-6 * l) / 8)
        T = max(EA * (l - L0) / L0, w * l * l / (8 * f) if f > 0 else 0.0, 0.5 * w * L0)
        t0 = T * d / max(l, 1e-30) + q * L0 / 2
    scale = max(l, L0)
    r = span(t0, q, L0, EA) - d
    for _ in range(200):
        rn = np.linalg.norm(r)
        if rn <= tol * scale:
            break
        G = flexibility(t0, q, L0, EA)
        try:
            dt = -np.linalg.solve(G, r)
        except np.linalg.LinAlgError:
            dt = -np.linalg.lstsq(G, r, rcond=None)[0]
        a = 1.0
        while True:
            tn = t0 + a * dt
            rnew = span(tn, q, L0, EA) - d
            if np.linalg.norm(rnew) < rn or a < 1e-6:
                break
            a /= 2
        t0, r = tn, rnew
    else:
        raise RuntimeError("the catenary of a cable did not converge")
    return t0, np.linalg.inv(flexibility(t0, q, L0, EA))


def tension(t0, q, L0, xi):
    """Tension at the relative unstressed positions xi."""
    return np.array([np.linalg.norm(t0 - q * x * L0) for x in np.atleast_1d(xi)])


def mean_tension(d, q, L0, EA):
    t0, _ = solve(np.asarray(d, float), q, L0, EA)
    return 0.5 * (np.linalg.norm(t0) + np.linalg.norm(t0 - q * L0))


def length_for_pretension(d, w_vec, pretension, EA):
    """Unstressed length L0 that gives the mean end tension `pretension` in the reference state: the cable alone
    between its Nodes under its own weight w_vec (N per m of unstressed length)."""
    l = float(np.linalg.norm(d))
    lo = l / (1 + pretension / EA)          # weightless bar: its tension is not below the pretension
    f = lambda L0: mean_tension(d, w_vec, L0, EA) - pretension
    if f(lo) <= 0:
        return lo
    hi = lo * 1.001
    while f(hi) > 0:
        hi = lo + 2 * (hi - lo)
        if hi > 50 * l:
            raise ValueError("the pretension of a cable is below the tension of a fully slack cable")
    return brentq(f, lo, hi, xtol=1e-13 * l)


def shape(t0, q, L0, EA, n=41):
    """Points of the cable relative to I, sag (largest distance to the chord) and stretched length."""
    s = np.linspace(0.0, L0, n)
    pts = np.array([span(t0, q, x, EA) if x > 0 else np.zeros(3) for x in s]) if np.linalg.norm(q) > 0 else np.outer(s / L0, span_bar(t0, L0, EA))
    d = pts[-1]
    l = np.linalg.norm(d)
    x = d / l if l else np.zeros(3)
    off = pts - np.outer(pts @ x, x)
    T = tension(t0, q, L0, s / L0)
    stretched = L0 + float(((T[1:] + T[:-1]) / 2 * np.diff(s)).sum()) / EA
    return pts, float(np.linalg.norm(off, axis=1).max()), float(stretched)


def span_bar(t0, L0, EA):
    T = np.linalg.norm(t0)
    return t0 / T * L0 * (1 + T / EA) if T else np.zeros(3)


def ernst_modulus(E, A, w, l_h, T0):
    """Equivalent modulus of a cable as a straight bar at the mean tension T0 [B28]."""
    if T0 <= 0:
        return 0.0
    return E / (1 + (w * l_h) ** 2 * E * A / (12 * T0 ** 3))
