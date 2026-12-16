"""Section Properties for the solver: explicit, library, parametric and geometry Sections."""
from __future__ import annotations

import math

KEYS = ("area", "i_y", "i_z", "i_t", "shear_area_y", "shear_area_z")


def _rect_torsion(a, b):
    """Torsion constant of a solid rectangle with sides a >= b."""
    if a < b:
        a, b = b, a
    r = b / a
    return a * b ** 3 * (1 / 3 - 0.21 * r * (1 - r ** 4 / 12))


def parametric(shape: dict) -> dict:
    k = shape["kind"]
    g = lambda n, d=None: shape.get(n, d)
    if k == "rectangle":
        h, b = g("h"), g("b")
        return dict(area=b * h, i_y=b * h ** 3 / 12, i_z=h * b ** 3 / 12, i_t=_rect_torsion(h, b),
                    shear_area_y=5 / 6 * b * h, shear_area_z=5 / 6 * b * h)
    if k == "circle":
        d = g("d")
        a = math.pi * d * d / 4
        i = math.pi * d ** 4 / 64
        return dict(area=a, i_y=i, i_z=i, i_t=2 * i, shear_area_y=0.9 * a, shear_area_z=0.9 * a)
    if k == "circular_hollow":
        d, t = g("d"), g("t")
        di = d - 2 * t
        a = math.pi * (d * d - di * di) / 4
        i = math.pi * (d ** 4 - di ** 4) / 64
        return dict(area=a, i_y=i, i_z=i, i_t=2 * i, shear_area_y=a / 2, shear_area_z=a / 2)
    if k == "rectangular_hollow":
        h, b, tw, tf = g("h"), g("b"), g("t_w"), g("t_f")
        hi, bi = h - 2 * tf, b - 2 * tw
        a = b * h - bi * hi
        iy = (b * h ** 3 - bi * hi ** 3) / 12
        iz = (h * b ** 3 - hi * bi ** 3) / 12
        hm, bm = h - tf, b - tw           # Bredt on the centre line
        it = 4 * (hm * bm) ** 2 / (2 * hm / tw + 2 * bm / tf)
        return dict(area=a, i_y=iy, i_z=iz, i_t=it, shear_area_y=2 * b * tf, shear_area_z=2 * h * tw)
    if k == "i_section":
        h, b, tw, tf = g("h"), g("b"), g("t_w"), g("t_f")
        hw = h - 2 * tf
        a = 2 * b * tf + hw * tw
        iy = (b * h ** 3 - (b - tw) * hw ** 3) / 12
        iz = (2 * tf * b ** 3 + hw * tw ** 3) / 12
        it = (2 * b * tf ** 3 + (h - tf) * tw ** 3) / 3
        return dict(area=a, i_y=iy, i_z=iz, i_t=it, shear_area_y=5 / 6 * 2 * b * tf, shear_area_z=h * tw)
    if k in ("t_section", "t_section_inverted", "i_section_asymmetric", "channel", "angle"):
        # built from rectangles (y0, z0, width, height) measured from the bottom left corner
        if k == "i_section_asymmetric":
            h, tw = g("h"), g("t_w")
            bt, tft, bb, tfb = g("b_top"), g("t_f_top"), g("b_bottom"), g("t_f_bottom")
            bmax = max(bt, bb)
            rects = [((bmax - bb) / 2, 0, bb, tfb), ((bmax - tw) / 2, tfb, tw, h - tfb - tft),
                     ((bmax - bt) / 2, h - tft, bt, tft)]
            asy, asz = 5 / 6 * (bt * tft + bb * tfb), h * tw
        elif k in ("t_section", "t_section_inverted"):
            h, b, tw, tf = g("h"), g("b"), g("t_w"), g("t_f")
            if k == "t_section":
                rects = [((b - tw) / 2, 0, tw, h - tf), (0, h - tf, b, tf)]
            else:
                rects = [(0, 0, b, tf), ((b - tw) / 2, tf, tw, h - tf)]
            asy, asz = 5 / 6 * b * tf, h * tw
        elif k == "channel":
            h, b, tw, tf = g("h"), g("b"), g("t_w"), g("t_f")
            rects = [(0, 0, b, tf), (0, tf, tw, h - 2 * tf), (0, h - tf, b, tf)]
            asy, asz = 5 / 6 * 2 * b * tf, h * tw
        else:
            h, b, t = g("h"), g("b"), g("t")
            rects = [(0, 0, b, t), (0, t, t, h - t)]
            asy, asz = 5 / 6 * b * t, 5 / 6 * h * t
        a = sum(w * hh for _, _, w, hh in rects)
        cy = sum(w * hh * (y + w / 2) for y, _, w, hh in rects) / a
        cz = sum(w * hh * (z + hh / 2) for _, z, w, hh in rects) / a
        iy = sum(w * hh ** 3 / 12 + w * hh * (z + hh / 2 - cz) ** 2 for _, z, w, hh in rects)
        iz = sum(hh * w ** 3 / 12 + w * hh * (y + w / 2 - cy) ** 2 for y, _, w, hh in rects)
        it = sum(max(w, hh) * min(w, hh) ** 3 / 3 for _, _, w, hh in rects)
        return dict(area=a, i_y=iy, i_z=iz, i_t=it, shear_area_y=asy, shear_area_z=asz)
    raise ValueError(f"parametric shape {k!r} is not supported")


def _geometry(geom: dict) -> dict:
    """Area and second moments of a one-material geometry Section (parts with holes, thin-walled lines)."""
    a = sy = sz = iyy = izz = 0.0

    def poly(pts, sign):
        nonlocal a, sy, sz, iyy, izz
        n = len(pts)
        aa = sum(pts[i][0] * pts[(i + 1) % n][1] - pts[(i + 1) % n][0] * pts[i][1] for i in range(n)) / 2
        s = sign * (1 if aa >= 0 else -1)
        for i in range(n):
            y0, z0 = pts[i]
            y1, z1 = pts[(i + 1) % n]
            c = (y0 * z1 - y1 * z0) * s
            a += c / 2
            sy += (y0 + y1) * c / 6
            sz += (z0 + z1) * c / 6
            izz += (y0 * y0 + y0 * y1 + y1 * y1) * c / 12   # about z: integral of y^2
            iyy += (z0 * z0 + z0 * z1 + z1 * z1) * c / 12   # about y: integral of z^2

    it = 0.0
    for p in geom.get("parts", []):
        poly(p["outline"], 1)
        for h in p.get("holes", []):
            poly(h, -1)
    for ln in geom.get("lines", []):
        t = ln["thickness"]
        pts = ln["points"] if "points" in ln else ln.get("centre_line") or ln.get("path")
        for (y0, z0), (y1, z1) in zip(pts[:-1], pts[1:]):
            L = math.hypot(y1 - y0, z1 - z0)
            if L == 0:
                continue
            da = L * t
            ym, zm = (y0 + y1) / 2, (z0 + z1) / 2
            a += da
            sy += da * ym
            sz += da * zm
            izz += da * ym * ym + t * L * ((y1 - y0) ** 2) / 12 + L * t ** 3 / 12 * ((z1 - z0) / L) ** 2
            iyy += da * zm * zm + t * L * ((z1 - z0) ** 2) / 12 + L * t ** 3 / 12 * ((y1 - y0) / L) ** 2
            it += L * t ** 3 / 3
    cy, cz = sy / a, sz / a
    out = dict(area=a, i_y=iyy - a * cz * cz, i_z=izz - a * cy * cy)
    out["i_t"] = it if it > 0 else out["i_y"] + out["i_z"]   # open thin-walled value; closed cells need `properties`
    return out


def section_properties(sec: dict, warn=None) -> dict:
    """The Section Properties a beam element needs, with modifiers applied [M18]."""
    d = sec["definition"]
    stored = dict(sec.get("properties") or {})
    if d in ("explicit", "library"):
        p = stored
    elif d == "parametric":
        p = parametric(sec["shape"])
        p.update({k: v for k, v in stored.items() if k in KEYS and v is not None})
    elif d == "geometry":
        p = _geometry(sec["geometry"])
        if "i_t" not in stored and warn:
            warn(f"Section {sec.get('name') or sec['id']}: torsion constant of a geometry Section is approximate")
        p.update({k: v for k, v in stored.items() if k in KEYS and v is not None})
    else:
        raise ValueError(f"Section definition {d!r}")
    p = {k: p.get(k) for k in KEYS}
    for key, m in (sec.get("modifiers") or {}).items():
        if key in p:
            if "value" in m:
                p[key] = m["value"]
            elif p[key] is not None:
                p[key] = p[key] * m["factor"]
    return p
