"""Section Properties for verification sheets: stored, or computed for a parametric Section.

`parametric` is a copy of the function of that name of the reference solver osmf-solve (Bas-Wi/osmf-solve,
osmf_solver/sections.py), so that a sheet sees the same values as the analysis; a change there is made here as well
(`tests/test_sheets.py` compares both when osmf-solve is installed, and the values of rolled sections with the tables).
Geometry Sections are not integrated here and need stored properties."""
from __future__ import annotations

import math

KEYS = ("area", "i_y", "i_z", "i_t", "shear_area_y", "shear_area_z", "i_yz")


FILLET_SEGMENTS = 16


def _arc(p, cy, cz, r, a0, a1):
    """Adds the points of a circular arc (degrees) to the polygon p."""
    for i in range(FILLET_SEGMENTS + 1):
        a = (a0 + (a1 - a0) * i / FILLET_SEGMENTS) * math.pi / 180
        p.append((cy + r * math.cos(a), cz + r * math.sin(a)))


def _rounded(b, h, r):
    """A rectangle centred at the origin with corner radius r (0: sharp), counterclockwise."""
    B, H = b / 2, h / 2
    r = min(max(r, 0.0), min(B, H))
    if r <= 0:
        return [(-B, -H), (B, -H), (B, H), (-B, H)]
    p = []
    _arc(p, B - r, -H + r, r, -90, 0)
    _arc(p, B - r, H - r, r, 0, 90)
    _arc(p, -B + r, H - r, r, 90, 180)
    _arc(p, -B + r, -H + r, r, 180, 270)
    return p


def _moments(p):
    """Integrals over a polygon: A, S(y), S(z), of y^2, z^2 and yz; positive when it runs counterclockwise."""
    a = sy = sz = yy = zz = yz = 0.0
    n = len(p)
    for i in range(n):
        (y0, z0), (y1, z1) = p[i], p[(i + 1) % n]
        c = y0 * z1 - y1 * z0
        a += c / 2
        sy += (y0 + y1) * c / 6
        sz += (z0 + z1) * c / 6
        yy += (y0 * y0 + y0 * y1 + y1 * y1) * c / 12
        zz += (z0 * z0 + z0 * z1 + z1 * z1) * c / 12
        yz += (y0 * z1 + 2 * y0 * z0 + 2 * y1 * z1 + y1 * z0) * c / 24
    return a, sy, sz, yy, zz, yz


def parametric(shape: dict) -> dict:
    """The properties of a parametric shape (materials-sections.md 3.3) about its centroid: the area and second moments of
    the outline with its root or corner radius `r`, the torsion constant of the ArcelorMittal catalogue (I) and
    EN 10210-2 (hollow sections), and the shear areas of EN 1993-1-1 6.2.6(3)."""
    k = shape.get("kind")

    def dim(name, required=True):
        v = shape.get(name)
        if v is None and not required:
            return 0.0
        if v is None:
            raise ValueError(f"shape {k} needs {name}")
        if v < 0 or (required and v <= 0):
            raise ValueError(f"{name} must be greater than 0")
        return float(v)

    def need(ok, message):
        if not ok:
            raise ValueError(message)

    pi = math.pi
    if k == "circle":
        d = dim("d")
        a, i = pi * d * d / 4, pi * d ** 4 / 64
        return dict(area=a, i_y=i, i_z=i, i_t=2 * i, shear_area_y=0.9 * a, shear_area_z=0.9 * a, i_yz=0.0)
    if k == "circular_hollow":
        d, t = dim("d"), dim("t")
        need(2 * t < d, "t must be less than d/2")
        di = d - 2 * t
        a, i = pi * (d * d - di * di) / 4, pi * (d ** 4 - di ** 4) / 64
        return dict(area=a, i_y=i, i_z=i, i_t=2 * i, shear_area_y=2 * a / pi, shear_area_z=2 * a / pi, i_yz=0.0)

    hole = None
    if k == "rectangle":
        h, b = dim("h"), dim("b")
        p = _rounded(b, h, 0)
    elif k == "rectangular_hollow":
        h, b, tw, tf, r = dim("h"), dim("b"), dim("t_w"), dim("t_f"), dim("r", False)
        ri = dim("r_i", False) if shape.get("r_i") is not None else max(0.0, r - (tw + tf) / 2)
        need(2 * tw < b and 2 * tf < h, "the walls must leave an opening (2 t_w < b, 2 t_f < h)")
        p = _rounded(b, h, r)
        hole = _rounded(b - 2 * tw, h - 2 * tf, ri)
    elif k == "i_section":
        h, b, tw, tf, r = dim("h"), dim("b"), dim("t_w"), dim("t_f"), dim("r", False)
        need(2 * tf < h and tw < b, "the flanges must leave a web (2 t_f < h, t_w < b)")
        need(tw / 2 + r <= b / 2 and 2 * (tf + r) <= h, "the root radius r does not fit")
        B, H, w = b / 2, h / 2, tw / 2
        p = [(-B, -H), (B, -H), (B, -H + tf)]
        if r > 0:
            _arc(p, w + r, -H + tf + r, r, -90, -180)
            _arc(p, w + r, H - tf - r, r, 180, 90)
        else:
            p += [(w, -H + tf), (w, H - tf)]
        p += [(B, H - tf), (B, H), (-B, H), (-B, H - tf)]
        if r > 0:
            _arc(p, -w - r, H - tf - r, r, 90, 0)
            _arc(p, -w - r, -H + tf + r, r, 0, -90)
        else:
            p += [(-w, H - tf), (-w, -H + tf)]
        p.append((-B, -H + tf))
    elif k == "i_section_asymmetric":
        h, tw = dim("h"), dim("t_w")
        bt, tt, bb, tb = dim("b_top"), dim("t_f_top"), dim("b_bottom"), dim("t_f_bottom")
        need(tt + tb < h and tw <= bt and tw <= bb, "the flanges must leave a web")
        w = tw / 2
        p = [(-bb / 2, 0), (bb / 2, 0), (bb / 2, tb), (w, tb), (w, h - tt), (bt / 2, h - tt), (bt / 2, h), (-bt / 2, h),
             (-bt / 2, h - tt), (-w, h - tt), (-w, tb), (-bb / 2, tb)]
    elif k in ("t_section", "t_section_inverted"):
        h, b, tw, tf = dim("h"), dim("b"), dim("t_w"), dim("t_f")
        need(tf < h and tw <= b, "the flange must leave a web (t_f < h, t_w <= b)")
        w, B = tw / 2, b / 2
        p = [(-w, 0), (w, 0), (w, h - tf), (B, h - tf), (B, h), (-B, h), (-B, h - tf), (-w, h - tf)]
        if k == "t_section_inverted":
            p = [(y, h - z) for y, z in p][::-1]
    elif k == "channel":                # web at the -y side, flanges towards +y
        h, b, tw, tf = dim("h"), dim("b"), dim("t_w"), dim("t_f")
        need(2 * tf < h and tw < b, "the flanges must leave a web (2 t_f < h, t_w < b)")
        p = [(0, 0), (b, 0), (b, tf), (tw, tf), (tw, h - tf), (b, h - tf), (b, h), (0, h)]
    elif k == "angle":                  # legs along +z (h) and +y (b) from the heel
        h, b, t = dim("h"), dim("b"), dim("t")
        need(t < h and t < b, "t must be less than h and b")
        p = [(0, 0), (b, 0), (b, t), (t, t), (t, h), (0, h)]
    else:
        raise ValueError(f"parametric shape {k!r} is not supported")

    a, sy, sz, yy, zz, yz = _moments(p)
    if hole:
        a, sy, sz, yy, zz, yz = (u - v for u, v in zip((a, sy, sz, yy, zz, yz), _moments(hole)))
    cy, cz = sy / a, sz / a
    out = dict(area=a, i_y=zz - a * cz * cz, i_z=yy - a * cy * cy, i_yz=yz - a * cy * cz)
    if abs(out["i_yz"]) < 1e-12 * (abs(out["i_y"]) + abs(out["i_z"])):
        out["i_yz"] = 0.0
    if k == "rectangle":
        c, e = max(h, b), min(h, b)
        it = c * e * e * e * (1.0 / 3 - 0.21 * e / c * (1 - (e / c) ** 4 / 12))
        asy = asz = 5.0 / 6 * a
    elif k == "rectangular_hollow":
        tm = (tw + tf) / 2
        rm = (r + ri) / 2 if shape.get("r_i") is not None else max(0.0, r - tm / 2)
        bm, hm = b - tw, h - tf
        am = bm * hm - (4 - pi) * rm * rm
        sw, sf, arc = max(0.0, hm - 2 * rm), max(0.0, bm - 2 * rm), 2 * pi * rm
        it = 4 * am * am / (2 * sw / tw + 2 * sf / tf + arc / tm) + (2 * sw * tw ** 3 + 2 * sf * tf ** 3 + arc * tm ** 3) / 3
        asy, asz = a * b / (b + h), a * h / (b + h)
    elif k == "i_section":
        al = ((r + tw / 2) * (r + tw / 2) + (r + tf) * (r + tf) - r * r) / (2 * r + tf)
        it = 2.0 / 3 * (b - 0.63 * tf) * tf ** 3 + (h - 2 * tf) * tw ** 3 / 3 + 2 * (tw / tf) * (0.145 + 0.1 * r / tf) * al ** 4
        asz = max(a - 2 * b * tf + (tw + 2 * r) * tf, (h - 2 * tf) * tw)
        asy = a - (h - 2 * tf) * tw
    elif k == "i_section_asymmetric":
        hw = h - tt - tb
        it = ((bt - 0.63 * tt) * tt ** 3 + (bb - 0.63 * tb) * tb ** 3 + hw * tw ** 3) / 3
        asy, asz = a - hw * tw, hw * tw
    elif k in ("t_section", "t_section_inverted"):
        it = ((b - 0.63 * tf) * tf ** 3 + (h - tf) * tw ** 3) / 3
        asy, asz = b * tf, tw * (h - tf / 2)
    elif k == "channel":
        it = (2 * (b - 0.63 * tf) * tf ** 3 + (h - 2 * tf) * tw ** 3) / 3
        asy, asz = 2 * b * tf, a - 2 * b * tf + tw * tf
    else:
        it = (h + b - t) * t ** 3 / 3
        asy, asz = b * t, h * t
    out.update(i_t=it, shear_area_y=asy, shear_area_z=asz)
    return out


def section_properties(sec: dict) -> dict:
    """The Section Properties of `sec` (KEYS) with modifiers applied [M18]; None where not known."""
    d = sec.get("definition")
    stored = dict(sec.get("properties") or {})
    p = parametric(sec["shape"]) if d == "parametric" else {}
    p.update({k: v for k, v in stored.items() if k in KEYS and v is not None})
    p = {k: p.get(k) for k in KEYS}
    for key, m in (sec.get("modifiers") or {}).items():
        if key in p:
            if "value" in m:
                p[key] = m["value"]
            elif p[key] is not None:
                p[key] = p[key] * m["factor"]
    return p
