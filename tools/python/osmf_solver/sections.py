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
        iw = tf * b ** 3 * (h - tf) ** 2 / 24          # thin-walled, flanges at their mid-lines
        return dict(area=a, i_y=iy, i_z=iz, i_t=it, shear_area_y=5 / 6 * 2 * b * tf, shear_area_z=h * tw, i_w=iw, shear_centre=(0.0, 0.0))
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
        out = dict(area=a, i_y=iy, i_z=iz, i_t=it, shear_area_y=asy, shear_area_z=asz)
        out.update(_thin_walled_warping(k, shape, cy, cz))
        return out
    raise ValueError(f"parametric shape {k!r} is not supported")


def _thin_walled_warping(k, shape, cy, cz):
    """Warping constant and shear centre (relative to the centroid) of open thin-walled shapes, from the wall
    mid-lines (Vlasov; Trahair, Flexural-Torsional Buckling of Structures, 1993, appendix). Shapes whose walls
    meet in one point (T, angle) have i_w = 0 to this approximation."""
    g = lambda n: shape.get(n)
    if k == "channel":
        h, b, tw, tf = g("h"), g("b"), g("t_w"), g("t_f")
        hs, bs = h - tf, b - tw / 2
        e = 3 * bs * bs * tf / (6 * bs * tf + hs * tw)               # from the web mid-line, away from the flanges
        iw = tf * bs ** 3 * hs * hs / 12 * (3 * bs * tf + 2 * hs * tw) / (6 * bs * tf + hs * tw)
        return dict(i_w=iw, shear_centre=(tw / 2 - e - cy, h / 2 - cz))
    if k == "i_section_asymmetric":
        h, bt, tft, bb, tfb = g("h"), g("b_top"), g("t_f_top"), g("b_bottom"), g("t_f_bottom")
        hs = h - tft / 2 - tfb / 2
        it_, ib = tft * bt ** 3 / 12, tfb * bb ** 3 / 12
        zs = tfb / 2 + hs * it_ / (it_ + ib)                          # from the bottom
        return dict(i_w=hs * hs * it_ * ib / (it_ + ib), shear_centre=(0.0, zs - cz))
    if k in ("t_section", "t_section_inverted", "angle"):
        if k == "angle":
            t = g("t")
            return dict(i_w=0.0, shear_centre=(t / 2 - cy, t / 2 - cz))
        h, tf = g("h"), g("t_f")
        zf = h - tf / 2 if k == "t_section" else tf / 2
        return dict(i_w=0.0, shear_centre=(0.0, zf - cz))
    return {}


def _geometry(geom: dict, ratio=None) -> dict:
    """Area and second moments of a geometry Section (parts with holes, thin-walled lines, bars).

    `ratio(material id or None)` gives the elastic modulus of a part or bar relative to that of the Beam
    Property; with it the properties are weighted by modulus (transformed section) and the bars count. A bar
    is added to the part it lies in; the concrete it displaces is not taken out. Without `ratio` every part
    counts once and the bars are left out.
    """
    a = sy = sz = iyy = izz = 0.0
    gross = 0.0

    def poly(pts, sign):
        nonlocal a, sy, sz, iyy, izz, gross
        n = len(pts)
        aa = sum(pts[i][0] * pts[(i + 1) % n][1] - pts[(i + 1) % n][0] * pts[i][1] for i in range(n)) / 2
        gross += sign * abs(aa)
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
        n = ratio(p.get("material")) if ratio else 1.0
        poly(p["outline"], n)
        for h in p.get("holes", []):
            poly(h, -n)
    for b in (geom.get("bars", []) if ratio else []):
        da = ratio(b["material"]) * b["area"]
        y, z = b["position"]
        a += da
        sy += da * y
        sz += da * z
        izz += da * y * y
        iyy += da * z * z
    for ln in geom.get("lines", []):
        t = ln["thickness"]
        pts = [ln["start"], ln["end"]]
        for (y0, z0), (y1, z1) in zip(pts[:-1], pts[1:]):
            L = math.hypot(y1 - y0, z1 - z0)
            if L == 0:
                continue
            da = L * t
            gross += da
            ym, zm = (y0 + y1) / 2, (z0 + z1) / 2
            a += da
            sy += da * ym
            sz += da * zm
            izz += da * ym * ym + t * L * ((y1 - y0) ** 2) / 12 + L * t ** 3 / 12 * ((z1 - z0) / L) ** 2
            iyy += da * zm * zm + t * L * ((z1 - z0) ** 2) / 12 + L * t ** 3 / 12 * ((y1 - y0) / L) ** 2
            it += L * t ** 3 / 3
    cy, cz = sy / a, sz / a
    out = dict(area=a, i_y=iyy - a * cz * cz, i_z=izz - a * cy * cy, centroid=(cy, cz), area_mass=gross)
    out["i_t"] = it if it > 0 else out["i_y"] + out["i_z"]   # open thin-walled value; closed cells need `properties`
    return out


def torsion_constant(geom: dict, cells_across=4, max_cells=1_500_000):
    """Saint-Venant torsion constant of a geometry Section by the Prandtl stress function on a raster.

    Closed cells are handled by filling the holes with a material without shear stiffness, so the
    stress function becomes constant there. J = 2 * integral of phi over the solid and the holes.
    """
    import numpy as np
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    from scipy import ndimage
    parts, lines = geom.get("parts", []), geom.get("lines", [])
    pts = [p for part in parts for p in part["outline"]]
    tmin = math.inf
    for ln in lines:
        t = ln["thickness"]
        tmin = min(tmin, t)
        pts += [[ln["start"][0] - t, ln["start"][1] - t], [ln["end"][0] + t, ln["end"][1] + t],
                [ln["start"][0] + t, ln["start"][1] + t], [ln["end"][0] - t, ln["end"][1] - t]]
    pts = np.array(pts, float)
    lo, hi = pts.min(axis=0), pts.max(axis=0)
    size = hi - lo
    h = (tmin / cells_across) if lines else min(size) / 60
    h = max(h, math.sqrt(size[0] * size[1] / max_cells))
    ny, nz = int(math.ceil(size[0] / h)) + 2, int(math.ceil(size[1] / h)) + 2
    Y = lo[0] + (np.arange(ny) - 0.5) * h
    Z = lo[1] + (np.arange(nz) - 0.5) * h
    yy, zz = np.meshgrid(Y, Z, indexing="ij")
    solid = np.zeros((ny, nz), bool)
    for ln in lines:
        a, b = np.array(ln["start"], float), np.array(ln["end"], float)
        L = np.linalg.norm(b - a)
        if L == 0:
            continue
        e = (b - a) / L
        s = (yy - a[0]) * e[0] + (zz - a[1]) * e[1]
        d = -(yy - a[0]) * e[1] + (zz - a[1]) * e[0]
        solid |= (s >= 0) & (s <= L) & (np.abs(d) <= ln["thickness"] / 2)

    def in_poly(poly):
        poly = np.array(poly, float)
        ins = np.zeros((ny, nz), bool)
        n = len(poly)
        for i in range(n):
            (y0, z0), (y1, z1) = poly[i], poly[(i + 1) % n]
            if z0 == z1:
                continue
            cross = ((z0 > zz) != (z1 > zz)) & (yy < (y1 - y0) * (zz - z0) / (z1 - z0) + y0)
            ins ^= cross
        return ins
    for part in parts:
        m = in_poly(part["outline"])
        for hole in part.get("holes", []):
            m &= ~in_poly(hole)
        solid |= m
    lab, _ = ndimage.label(~solid)
    outside = lab == lab[0, 0]
    hole = ~solid & ~outside
    active = solid | hole
    idx = -np.ones((ny, nz), int)
    idx[active] = np.arange(active.sum())
    c = np.where(hole, 1.0e7, 1.0)              # 1 / G, relative
    n = int(active.sum())
    rows, cols, vals = [], [], []
    diag = np.zeros(n)
    for dy, dz in ((1, 0), (0, 1)):
        a_ = active[: ny - dy, : nz - dz]
        b_ = active[dy:, dz:]
        ca, cb = c[: ny - dy, : nz - dz], c[dy:, dz:]
        ia, ib = idx[: ny - dy, : nz - dz], idx[dy:, dz:]
        both = a_ & b_
        k = 2 * ca[both] * cb[both] / (ca[both] + cb[both])
        rows += [ia[both], ib[both]]
        cols += [ib[both], ia[both]]
        vals += [-k, -k]
        np.add.at(diag, ia[both], k)
        np.add.at(diag, ib[both], k)
        only_a, only_b = a_ & ~b_, b_ & ~a_     # boundary to the outside: phi = 0 at the face
        np.add.at(diag, ia[only_a], 2 * ca[only_a])
        np.add.at(diag, ib[only_b], 2 * cb[only_b])
    rows.append(np.arange(n))
    cols.append(np.arange(n))
    vals.append(diag)
    A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    phi = spla.spsolve(A.tocsc(), np.full(n, 2.0 * h * h))
    return float(2.0 * phi.sum() * h * h)


_J_CACHE = {}


def active_section(sec: dict, states=()) -> dict:
    """The Section as it is in a Structural State: the parts, lines and bars whose `active_from` is one of
    `states` (the State and its ancestors), and those without `active_from` [M15]."""
    g = sec.get("geometry") if sec.get("definition") == "geometry" else None
    if not g or not any(q.get("active_from") for k in ("parts", "lines", "bars") for q in g.get(k, [])):
        return sec
    on = lambda q: not q.get("active_from") or q["active_from"] in states
    new = {k: [q for q in g[k] if on(q)] for k in ("parts", "lines", "bars") if k in g}
    mask = "".join("1" if on(q) else "0" for k in ("parts", "lines", "bars") for q in g.get(k, []))
    if not new.get("parts") and not new.get("lines"):
        raise ValueError(f"Section {sec.get('name', sec['id'])}: no part is active in this Structural State")
    out = dict(sec, geometry=new, id=f"{sec['id']}#{mask}")
    if "0" in mask:
        out.pop("properties", None)       # stored properties describe the final composition
    return out


def section_properties(sec: dict, warn=None, ratio=None) -> dict:
    """The Section Properties a beam element needs, with modifiers applied [M18].

    `ratio`: see _geometry. The result also has `centroid` and `area_mass` (the area that has the density of
    the Beam Property's Material) for a geometry Section."""
    d = sec["definition"]
    stored = dict(sec.get("properties") or {})
    if d in ("explicit", "library"):
        p = stored
    elif d == "parametric":
        p = parametric(sec["shape"])
        p.update({k: v for k, v in stored.items() if k in KEYS and v is not None})
    elif d == "geometry":
        g = sec["geometry"]
        composite = bool(g.get("bars")) or any(q.get("material") for q in g.get("parts", []))
        p = _geometry(g, ratio if composite else None)
        if composite and ratio is None and warn:
            warn(f"Section {sec.get('name', sec['id'])}: bars and part Materials are not counted")
        extra = {k: p[k] for k in ("centroid", "area_mass")}
        if "i_t" not in stored:
            if sec["id"] not in _J_CACHE:
                _J_CACHE[sec["id"]] = torsion_constant(sec["geometry"])
            p["i_t"] = _J_CACHE[sec["id"]]
        p.update({k: v for k, v in stored.items() if k in KEYS and v is not None})
    else:
        raise ValueError(f"Section definition {d!r}")
    warp = {k: stored.get(k, p.get(k)) for k in ("i_w", "shear_centre")}
    p = {k: p.get(k) for k in KEYS}
    p.update({k: v for k, v in warp.items() if v is not None})      # for Beams with warping [B30]
    if d == "geometry":
        p.update(extra)
    elif stored.get("centroid"):
        p["centroid"] = tuple(stored["centroid"])       # explicit and library: given, relative to the origin [B23]
    for key, m in (sec.get("modifiers") or {}).items():
        if key in p:
            if "value" in m:
                p[key] = m["value"]
            elif p[key] is not None:
                p[key] = p[key] * m["factor"]
    return p
