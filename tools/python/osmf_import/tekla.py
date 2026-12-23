"""Tekla Structures model (.tekla with a TrimBIM model, or a .trb file) -> OSMF Geometry Model and Structural Model.

    osmf-import-tekla model.tekla model.smf [--merge 0.001] [--materials STEEL]

A `.tekla` file as shared from Tekla Structures is a zip with `model.trb.br`: a brotli-compressed TrimBIM model
("TRB8", a FlatBuffers file). Trimble publishes no schema for it. The layout read here was worked out from one
model of Tekla Structures 2023 and is checked on every import: the volume of each part that follows from the
geometry is compared with the VOLUME that Tekla stored with it, and the log gives the result. A file with another
layout is refused, not guessed at.

What is in the file and is read:
- entities with a GUID, a kind (part, assembly, bolt, weld, rebar, pour, grid) and a placement (origin, x and y axis);
- property sets (PROFILE, MATERIAL, NAME, CLASS_ATTR, HEIGHT, WIDTH, LENGTH, VOLUME, WEIGHT, ...);
- per object a solid with flat faces in the coordinates of the part, in m.

What is written:
- the Geometry Model: one Geometry Import for the file and one Geometry Object per part, bolt group, weld, rebar
  and pour, with the GUID as `source_id` and a checksum of its properties, placement and solid [GM2];
- the Structural Model of the parts whose MATERIAL_TYPE is asked for (default STEEL): a flat part that is thin
  compared with its width becomes a Shell on its mid-plane with the outline of its largest face; every other part
  becomes a Beam along the direction that has the length Tekla gives (else its longest direction), through the
  centroid of its cross-section, with the cut at mid-length as a geometry Section. Each element names its Geometry
  Object in `geometry_source` [GM3].

What is not made:
- connections. This is the physical model: plates and bars end at each other's faces and are joined by welds,
  bolts and rivets. Welds and bolt groups are Geometry Objects only; so are rivets modelled as parts (profiles
  such as D22, CAP35 and BAL100);
- bent plates, plates that are not flat with a constant thickness and bars whose volume differs more than 5 %
  from area times length (cleats with a cut leg, for example). They are counted in the log;
- holes: they are not in the solids of the file;
- root radii: the solid of a rolled profile has sharp corners, so its area is some 2 to 3 % less than that of the
  profile. The name of the profile is kept, so a Section from a library can replace the outline.

The check in the log compares area times length (thickness) of each element with the VOLUME of Tekla, which is
the gross volume of the part: a part that is cut and a rolled profile are outside 2 % for that reason.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import math
import re
import struct
import uuid
import zipfile
from pathlib import Path

import numpy as np

from .ifc import _material, _uid, default_y
from .nodes import NEAR, Nodes

KINDS = {0: "part", 2: "part", 5: "part", 7: "part", 1: "assembly", 3: "bolt", 4: "weld", 6: "rebar", 8: "pour", 9: "grid"}
STEEL_GRADES = {"ST.37": "S235", "ST37": "S235", "ST.44": "S275", "ST.52": "S355", "ST52": "S355", "FE360": "S235", "FE510": "S355"}


class TrimBim:
    """The tables of a TRB8 file."""

    def __init__(self, data: bytes):
        if data[4:8] != b"TRB8":
            raise ValueError("not a TrimBIM model (TRB8)")
        self.b = data
        root = self.tab(self.u32(0))
        ent, prop, geo = (self.tab(self.ref(root[k])) for k in (0, 1, 2))
        # entities: 64 bytes each
        t = self.ref(ent[0])
        self.n_entities = self.u32(t)
        raw = np.frombuffer(data, dtype=np.dtype([("a", "<u4"), ("id", "<u4"), ("kind", "<u4"), ("b", "<u4"), ("pos", "<f8", 3), ("x", "<f4", 3), ("y", "<f4", 3)]),
                            count=self.n_entities, offset=t + 4)
        if not np.array_equal(raw["id"], np.arange(self.n_entities)):
            raise ValueError("the entity table does not have the layout this reader knows")
        self.kind, self.pos, self.x, self.y = raw["kind"], raw["pos"], raw["x"].astype(float), raw["y"].astype(float)
        t = self.ref(ent[1])
        self.relations = np.frombuffer(data, "<u4", self.u32(t), t + 4).reshape(-1, 3)        # (assembly, part, 4)
        t = self.ref(ent[2])
        self.guid = [str(uuid.UUID(bytes_le=data[t + 4 + 16 * i:t + 20 + 16 * i])) for i in range(self.u32(t))]
        # properties
        self.names = self.strings(prop[9])
        self.text = self.strings(prop[16])
        self.numbers = {ty: self.vec(prop[k], "<f8") for ty, k in ((0, 11), (1, 12), (2, 13), (3, 14))}
        self.templates = []
        for p in self.tables(prop[10]):
            v = self.vec(self.tab(p)[1], "<u4", width=2)
            self.templates.append([(int(a), int(ty)) for a, ty in v.reshape(-1, 2)])
        self.pset = {}
        for p in self.tables(prop[7]):
            f = self.tab(p)
            tpl = self.u32(f[0]) if 0 in f else 0
            vals = self.vec(f[1], "<u4")
            if 2 in f:
                for e in self.vec(f[2], "<u4"):
                    self.pset[int(e)] = (tpl, vals)
        # geometry
        t = self.ref(geo[4])
        self.instances = np.frombuffer(data, "<u4", 5 * self.u32(t), t + 4).reshape(-1, 5)      # (colour, entity, shape ref, type, layer)
        t = self.ref(geo[3])
        refs = np.frombuffer(data, dtype=np.dtype([("kind", "<u4"), ("index", "<u4"), ("box", "<f4", 6)]), count=self.u32(t), offset=t + 4)
        self.shape_ref = refs
        self._shapes = self.tables(geo[6])
        self._cache = {}

    # FlatBuffers
    def u32(self, p):
        return struct.unpack_from("<I", self.b, p)[0]

    def ref(self, p):
        return p + self.u32(p)

    def tab(self, p):
        vt = p - struct.unpack_from("<i", self.b, p)[0]
        vs = struct.unpack_from("<H", self.b, vt)[0]
        offs = struct.unpack_from(f"<{(vs - 4) // 2}H", self.b, vt + 4)
        return {k: p + o for k, o in enumerate(offs) if o}

    def vec(self, p, dtype, width=1):
        t = self.ref(p)
        return np.frombuffer(self.b, dtype, self.u32(t) * width, t + 4)

    def tables(self, p):
        t = self.ref(p)
        return [self.ref(t + 4 + 4 * i) for i in range(self.u32(t))]

    def strings(self, p):
        out = []
        for s in self.tables(p):
            out.append(self.b[s + 4:s + 4 + self.u32(s)].decode("utf8", "replace"))
        return out

    # content
    def properties(self, entity):
        if entity not in self.pset:
            return {}
        tpl, vals = self.pset[entity]
        out = {}
        for (name, ty), v in zip(self.templates[tpl], vals):
            v = int(v)
            if ty == 5:
                out[self.names[name]] = self.text[v]
            elif ty == 6:
                out[self.names[name]] = v
            elif ty in self.numbers and v < len(self.numbers[ty]):
                out[self.names[name]] = float(self.numbers[ty][v])
        return out

    def shape(self, ref):
        """Vertices (n x 3, in part coordinates, m) and faces (tuples of vertex indices) of a shape reference."""
        kind, index = int(self.shape_ref["kind"][ref]), int(self.shape_ref["index"][ref])
        if kind != 1:
            return None
        if index not in self._cache:
            f = self.tab(self._shapes[index])
            V = self.vec(f[2], "<f4", width=3).reshape(-1, 3).astype(float)
            F = [tuple(int(i) for i in self.vec(self.tab(q)[0], "<u2")) for q in self.tables(f[0])]
            self._cache[index] = (V, F)
        return self._cache[index]

    def frame(self, entity):
        """Origin and the 3 x 3 matrix whose rows are the axes of the part in global coordinates."""
        x, y = self.x[entity], self.y[entity]
        x = x / np.linalg.norm(x)
        y = y - (y @ x) * x
        y = y / np.linalg.norm(y)
        return self.pos[entity], np.array([x, y, np.cross(x, y)])


def open_model(path):
    """The TrimBIM bytes of a .tekla (zip with model.trb.br or model.trb) or a .trb file."""
    data = Path(path).read_bytes()
    if data[:2] == b"PK":
        with zipfile.ZipFile(path) as z:
            names = z.namelist()
            if "model.trb.br" in names:
                try:
                    import brotli
                except ImportError as exc:
                    raise SystemExit("reading a .tekla file needs the package brotli: pip install brotli") from exc
                return brotli.decompress(z.read("model.trb.br"))
            if "model.trb" in names:
                return z.read("model.trb")
        raise ValueError("the file holds no model.trb.br: it is not a model shared from Tekla Structures")
    return data


FASTENER = re.compile(r"^(CAP|D|BAL)\d+(\.\d+)?$")       # round shanks D22, rivet heads CAP35, balls BAL100


def _area_normal(P):
    """Area vector (Newell) of a polygon given as points n x 3."""
    return 0.5 * np.cross(P, np.roll(P, -1, axis=0)).sum(axis=0)


def _volume(V, F):
    """Volume of a closed solid with flat faces whose faces all turn the same way (divergence theorem)."""
    c = V.mean(axis=0)
    vol = 0.0
    for f in F:
        P = V[list(f)] - c
        vol += _area_normal(P) @ P[0] / 3.0
    return abs(vol)


def _slice(V, F, k, at):
    """The cut of a solid with flat faces by the plane x_k = at: closed loops of points in the other two
    directions. A face gives the pieces of its plane between successive crossings of its outline."""
    i, j = [q for q in range(3) if q != k]
    segs = []
    for f in F:
        P = V[list(f)]
        d = P[:, k] - at
        pts = []
        for a in range(len(P)):
            b = (a + 1) % len(P)
            if (d[a] > 0) != (d[b] > 0):
                t = d[a] / (d[a] - d[b])
                pts.append(P[a] + t * (P[b] - P[a]))
        if len(pts) < 2 or len(pts) % 2:
            continue
        pts = np.array(pts)[:, [i, j]]
        along = pts[np.argmax(np.linalg.norm(pts - pts[0], axis=1))] - pts[0]
        pts = pts[np.argsort(pts @ along)]
        segs += [(pts[q], pts[q + 1]) for q in range(0, len(pts), 2)]
    key = lambda p: (int(round(p[0] * 1e5)), int(round(p[1] * 1e5)))
    at_point = {}
    for n, (a, b) in enumerate(segs):
        at_point.setdefault(key(a), []).append(n)
        at_point.setdefault(key(b), []).append(n)
    if any(len(v) != 2 for v in at_point.values()):
        return None
    loops, used = [], set()
    for n0 in range(len(segs)):
        if n0 in used:
            continue
        loop, n, p = [], n0, segs[n0][0]
        while n not in used:
            used.add(n)
            a, b = segs[n]
            p = b if key(a) == key(p) else a
            loop.append(p)
            n = [q for q in at_point[key(p)] if q != n][0]
        loops.append(loop)
    return loops


def _polygon(pts, tol=1e-7):
    """A polygon in 2D without repeated and collinear points, counter-clockwise; area and centroid."""
    pts = [np.asarray(p, float) for p in pts]
    out = []
    for p in pts:
        if not out or np.linalg.norm(p - out[-1]) > 1e-6:
            out.append(p)
    if len(out) > 1 and np.linalg.norm(out[0] - out[-1]) <= 1e-6:
        out.pop()
    keep = []
    for i, p in enumerate(out):
        a, b = out[i - 1], out[(i + 1) % len(out)]
        cr = (p - a)[0] * (b - p)[1] - (p - a)[1] * (b - p)[0]
        if abs(cr) > tol * max(1.0, np.linalg.norm(p - a) * np.linalg.norm(b - p)) * 1e3:
            keep.append(p)
    P = np.array(keep)
    if len(P) < 3:
        return None
    x, y = P[:, 0], P[:, 1]
    cr = x * np.roll(y, -1) - np.roll(x, -1) * y
    A = 0.5 * cr.sum()
    if abs(A) < 1e-12:
        return None
    c = np.array([((x + np.roll(x, -1)) * cr).sum(), ((y + np.roll(y, -1)) * cr).sum()]) / (6 * A)
    if A < 0:
        P = P[::-1]
    return P, abs(A), c


def read_tekla(path, merge=1e-3, materials=("STEEL",), thin=0.25):
    """Returns (project, geometry model, structural model, log)."""
    path = Path(path)
    data = open_model(path)
    m = TrimBim(data)
    log = {"file": path.name, "entities": {}, "read": {}, "skipped": {}, "messages": []}
    warn = lambda s: log["messages"].append(s) if s not in log["messages"] else None
    for k in np.unique(m.kind):
        name = KINDS.get(int(k), f"kind {int(k)}")
        log["entities"][name] = log["entities"].get(name, 0) + int((m.kind == k).sum())

    imp = _uid("tekla-import", path.name)
    objects, merged = [], Nodes(merge, _uid)
    nodes, node = merged.items, merged.at
    mats, secs, bprops, sprops, beams, shells = {}, {}, {}, {}, [], []
    check = {"parts": 0, "within_2_percent": 0, "volume_tekla": 0.0, "volume_model": 0.0}
    skip = lambda why: log["skipped"].__setitem__(why, log["skipped"].get(why, 0) + 1)

    def material(name):
        if name not in mats:
            grade = STEEL_GRADES.get(name.upper().replace(" ", ""), name)
            if grade != name:
                warn(f"material {name!r} is read as {grade}")
            mats[name] = dict(id=_uid("material", name), type="Material", number=len(mats) + 1, name=name, **_material(grade, warn))
        return mats[name]["id"]

    number = 0
    for colour, e, ref, typ, layer in m.instances:
        e, ref = int(e), int(ref)
        kind = KINDS.get(int(m.kind[e]), "other")
        if kind in ("grid", "assembly", "other"):
            continue
        pr = m.properties(e)
        sh = m.shape(ref)
        origin, R = m.frame(e)
        h = hashlib.sha256(json.dumps(pr, sort_keys=True).encode())
        h.update(np.round(np.concatenate([origin, R.ravel()]), 6).tobytes())
        if sh is not None:
            h.update(np.round(sh[0], 5).tobytes())
        gid = _uid("tekla-object", m.guid[e])
        name = str(pr.get("NAME") or pr.get("REBAR_POS") or pr.get("POUR_NUMBER") or kind)
        objects.append(dict(id=gid, type="GeometryObject", number=len(objects) + 1, name=name[:80], **{"import": imp},
                            source_id=m.guid[e], **{"class": kind}, checksum="sha256:" + h.hexdigest()))
        if kind != "part" or sh is None:
            continue
        mtype = str(pr.get("MATERIAL_TYPE", ""))
        if materials and mtype not in materials:
            skip(f"part of material type {mtype or 'unknown'} (not asked for)")
            continue
        if FASTENER.match(str(pr.get("PROFILE", ""))):
            skip("rivet or bolt modelled as a part: shank, head or ball (Geometry Object only)")
            continue
        V, F = sh
        ext = V.max(axis=0) - V.min(axis=0)
        order = np.argsort(-ext)                      # longest, middle, shortest direction of the part
        vol = _volume(V, F)
        faces = [(f, _area_normal(V[list(f)])) for f in F]
        extra = {"tekla": {"guid": m.guid[e], "profile": pr.get("PROFILE"), "part_pos": pr.get("PART_POS"), "class": pr.get("CLASS_ATTR")}}
        made = None
        if ext[order[2]] <= thin * ext[order[1]]:
            # a plate: the largest face whose normal is the shortest direction, moved to the middle of the thickness
            k = order[2]
            cand = sorted(((abs(a[k]), f) for f, a in faces if abs(a[k]) > 0.999 * np.linalg.norm(a) > 0), key=lambda v: -v[0])
            t = float(ext[k])
            if len(cand) < 2 or abs(cand[0][0] - cand[1][0]) > 0.02 * cand[0][0] or abs(cand[0][0] * t - vol) > 0.05 * vol:
                skip("plate that is not flat with a constant thickness (bent, tapered or cut at an angle)")
                continue
            P = V[list(cand[0][1])].copy()
            P[:, k] = 0.5 * (V[:, k].max() + V[:, k].min())
            i, j = [q for q in range(3) if q != k]
            poly = _polygon(P[:, [i, j]])
            if poly is None:
                skip("plate without a usable outline")
                continue
            P2, area, _ = poly
            P3 = np.zeros((len(P2), 3))
            P3[:, i], P3[:, j], P3[:, k] = P2[:, 0], P2[:, 1], P[0, k]
            loop = [node(origin + p @ R) for p in P3]
            if len(set(loop)) < 3:
                skip("plate smaller than the merge tolerance")
                continue
            mat = material(str(pr.get("MATERIAL", "unknown")))
            key = (mat, round(t, 5))
            if key not in sprops:
                sprops[key] = dict(id=_uid("shellproperty", *key), type="ShellProperty", number=len(sprops) + 1, name=f"t = {1000 * t:g} mm {pr.get('MATERIAL', '')}".strip(),
                                   element_type="shell", material=mat, thickness=round(t, 5))
            number += 1
            shells.append(dict(id=_uid("shell", m.guid[e]), type="Shell", number=number, name=name[:80], group="G1", outline={"nodes": loop},
                               shell_property=sprops[key]["id"], geometry_source=[gid], extensions=extra))
            made, vmodel = "Shell", area * t
        else:
            # a bar: its axis is the direction that has the length Tekla gives (the x-axis of a Tekla beam),
            # the cross-section is the cut at mid-length
            k = int(order[0])
            for name in ("LENGTH_GROSS", "LENGTH_NET"):
                Lt = pr.get(name)
                hit = [q for q in range(3) if isinstance(Lt, float) and abs(ext[q] - Lt / 1000.0) <= 0.01 * ext[q]]
                if hit:
                    k = hit[0]
                    break
            i, j = [q for q in range(3) if q != k]
            if ext[j] > ext[i]:
                i, j = j, i
            loops = _slice(V, F, k, 0.5 * (V[:, k].min() + V[:, k].max()) + 1e-7)
            if not loops:
                skip("bar whose cut at mid-length is not a closed outline")
                continue
            if len(loops) > 1:
                skip("bar with a hollow or split cross-section")
                continue
            poly = _polygon(loops[0])
            if poly is None:
                skip("bar whose cut at mid-length is not a closed outline")
                continue
            P2, area, c = poly
            L = float(ext[k])
            if abs(area * L - vol) > 0.05 * vol:
                skip("bar without a constant cross-section (its volume differs more than 5 % from area times length)")
                continue
            a3 = np.zeros(3)
            a3[i], a3[j] = c
            p0, p1 = a3.copy(), a3.copy()
            p0[k], p1[k] = V[:, k].min(), V[:, k].max()
            x = R[k]
            # section axes: y along the middle direction of the part, z = x cross y
            ysec = R[i]
            zsec = np.cross(x, ysec)
            sgn = 1.0 if zsec @ R[j] > 0 else -1.0
            outline = [[round(float(q[0] - c[0]), 5), round(float(sgn * (q[1] - c[1])), 5)] for q in P2]
            if sgn < 0:
                outline = outline[::-1]
            sec = dict(definition="geometry", geometry={"parts": [{"outline": outline}]})
            skey = json.dumps(sec, sort_keys=True)
            if skey not in secs:
                secs[skey] = dict(id=_uid("section", skey), type="Section", number=len(secs) + 1, name=str(pr.get("PROFILE") or "section")[:80], **sec)
            y0 = default_y(x)
            rot = round(math.degrees(math.atan2(np.cross(y0, ysec) @ x, y0 @ ysec)), 3) % 360
            mname = str(pr.get("MATERIAL", "unknown"))
            mat = material(mname)
            pkey = (mat, skey, rot)
            if pkey not in bprops:
                bp = dict(id=_uid("beamproperty", *pkey), type="BeamProperty", number=len(bprops) + 1, name=f"{secs[skey]['name'][:60]} {mname}",
                          element_type="beam", material=mat, section_i=secs[skey]["id"])
                if rot:
                    bp["rotation"] = rot
                bprops[pkey] = bp
            ni, nj = node(origin + p0 @ R), node(origin + p1 @ R)
            if ni == nj:
                skip("bar shorter than the merge tolerance")
                continue
            number += 1
            beams.append(dict(id=_uid("beam", m.guid[e]), type="Beam", number=number, name=name[:80], group="G1", node_i=ni, node_j=nj,
                              beam_property=bprops[pkey]["id"], geometry_source=[gid], extensions=extra))
            made, vmodel = "Beam", area * L
        log["read"][made] = log["read"].get(made, 0) + 1
        vt = pr.get("VOLUME")
        if isinstance(vt, float) and vt > 0:
            check["parts"] += 1
            check["volume_tekla"] += vt
            check["volume_model"] += vmodel
            if abs(vmodel - vt) <= 0.02 * vt:
                check["within_2_percent"] += 1
    check["volume_tekla"], check["volume_model"] = round(check["volume_tekla"], 4), round(check["volume_model"], 4)
    log["volume_check"] = check
    log["nodes"] = len(nodes)
    log["loose_ends"] = merged.loose_ends([(b["node_i"], b["node_j"]) for b in beams] + [s["outline"]["nodes"] for s in shells])
    if log["loose_ends"]:
        warn(f"{log['loose_ends']} element ends do not share a Node but have a Node of another element within {NEAR * merge:g} m; "
             "a larger merge tolerance may be needed")
    for kind in ("bolt", "weld", "rebar", "pour"):
        n = sum(1 for o in objects if o["class"] == kind)
        if n:
            log["skipped"][f"{kind} (Geometry Object only)"] = n
    warn("this is the physical model: plates and bars end at each other's faces; welds and bolts are not turned into connections")
    warn("holes are not in the solids of the file; a plate has the outline of its largest face")
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    project = {"id": _uid("project", path.name), "type": "Project", "name": path.stem, "gravity": [0, 0, -9.81]}
    geometry = {"geometry_imports": [dict(id=imp, type="GeometryImport", number=1, name=path.stem[:80], format="tekla", file=path.name, sha256=sha,
                                          application="osmf-import-tekla 0.1",
                                          imported_at=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S+00:00"))],
                "geometry_objects": objects}
    model = {"nodes": nodes, "beams": beams, "shells": shells, "beam_properties": list(bprops.values()), "shell_properties": list(sprops.values()),
             "sections": list(secs.values()), "materials": list(mats.values())}
    return project, geometry, {k: v for k, v in model.items() if v}, log


def write_package(path, project, geometry, model, source, generator="osmf-import-tekla 0.1"):
    """The package; the source file is listed as an external file next to it [G12]."""
    dump = lambda o: json.dumps(o, separators=(",", ":")).encode()
    files = {"project.json": ("project", dump(project)), "geometry/geometry.json": ("geometry", dump(geometry)),
             "structural/model.json": ("structural", dump(model))}
    imp = geometry["geometry_imports"][0]
    manifest = {"format_version": "0.9.0", "project": project["id"], "generator": generator,
                "created": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S+00:00"),
                "extensions": {"tekla": {"version": "0.1", "required": False}},
                "files": [{"path": p, "domain": d, "sha256": hashlib.sha256(b).hexdigest()} for p, (d, b) in files.items()],
                "external": [{"path": imp["file"], "kind": "geometry_source", "sha256": imp["sha256"]}]}
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("manifest.json", json.dumps(manifest, indent=1))
        for p, (_d, b) in files.items():
            z.writestr(p, b)
    return path


def main(argv=None):
    ap = argparse.ArgumentParser(prog="osmf-import-tekla", description="Tekla Structures model (.tekla, TrimBIM) -> OSMF Geometry Model and Structural Model")
    ap.add_argument("tekla")
    ap.add_argument("smf")
    ap.add_argument("--merge", type=float, default=1e-3, help="points closer than this (m) share a Node")
    ap.add_argument("--materials", default="STEEL", help="MATERIAL_TYPE values that become elements, comma separated; empty for all")
    a = ap.parse_args(argv)
    project, geometry, model, log = read_tekla(a.tekla, a.merge, tuple(v for v in a.materials.split(",") if v))
    write_package(a.smf, project, geometry, model, a.tekla)
    Path(a.smf).with_suffix(".import-log.json").write_text(json.dumps(log, indent=1))
    c = log["volume_check"]
    print(f"{a.smf}: {len(model.get('shells', []))} Shells, {len(model.get('beams', []))} Beams, {len(model.get('nodes', []))} Nodes, "
          f"{len(geometry['geometry_objects'])} Geometry Objects")
    print(f"  volume check: {c['within_2_percent']} of {c['parts']} parts within 2 % of the Tekla volume; total {c['volume_model']} m3 against {c['volume_tekla']} m3")
    for k, v in log["skipped"].items():
        print(f"  skipped: {v} x {k}")
    for s in log["messages"]:
        print(f"  note: {s}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
