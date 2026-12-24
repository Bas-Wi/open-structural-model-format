"""IFC (IFC2x3, IFC4, IFC4.3) -> OSMF Structural Model: the bar-shaped members of a building model.

    osmf-import-ifc model.ifc model.smf [--merge 0.001] [--types IfcBeam,IfcColumn,IfcMember]

What is read: IfcBeam, IfcColumn, IfcMember (and IfcPile) whose body is one extruded profile, as Tekla Structures,
Revit and others write straight members. Each becomes a Beam between two Nodes on the extrusion line through the
profile origin, with a Material (from the associated material name) and a Section (parametric where the profile is a
known shape, otherwise a polygon). Member ends that coincide within the merge tolerance share a Node.

What is not read (reported in the log): members without an extruded body (BREP, curved), slabs and walls,
connections, loads and supports. An IFC building model is the physical model: member lines end at the faces of
other members and do not meet in nodes. Connecting them is the work of the Analysis Model generation, or of the
analysis model of the source program.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import math
import re
import uuid
import zipfile
from pathlib import Path

import numpy as np

from .nodes import NEAR, Nodes

NS = uuid.UUID("5a1c5c0e-9a0b-5d5e-8e55-0f6d9f0a1c11")


def _uid(*parts):
    return str(uuid.uuid5(NS, "/".join(str(p) for p in parts)))


def _axis2(p, scale):
    """4x4 matrix of an IfcAxis2Placement3D (or None)."""
    M = np.eye(4)
    if p is None:
        return M
    o = np.array(p.Location.Coordinates, float) * scale
    z = np.array(p.Axis.DirectionRatios, float) if getattr(p, "Axis", None) else np.array([0, 0, 1.0])
    x = np.array(p.RefDirection.DirectionRatios, float) if getattr(p, "RefDirection", None) else np.array([1.0, 0, 0])
    z /= np.linalg.norm(z)
    x = x - (x @ z) * z
    x /= np.linalg.norm(x)
    M[:3, 0], M[:3, 1], M[:3, 2], M[:3, 3] = x, np.cross(z, x), z, o[:3] if len(o) == 3 else np.append(o, 0)
    return M


def _placement(pl, scale):
    M = np.eye(4)
    while pl is not None:
        M = _axis2(pl.RelativePlacement, scale) @ M
        pl = getattr(pl, "PlacementRelTo", None)
    return M


def _mapping(op, scale):
    """4x4 matrix of an IfcCartesianTransformationOperator3D. Axis3 defaults to z, and Axis1 and Axis2 are made
    perpendicular to it (IfcBaseAxis); Axis2 may point either way, so a mirrored item is possible. The columns have the
    length of the scale factors."""
    axis = lambda name: None if getattr(op, name, None) is None else np.array(getattr(op, name).DirectionRatios, float)
    unit = lambda v: v / np.linalg.norm(v)
    a1, a2, a3 = axis("Axis1"), axis("Axis2"), axis("Axis3")
    z = np.array([0.0, 0.0, 1.0]) if a3 is None else unit(a3)
    if a3 is None and a1 is not None and a2 is not None and np.linalg.norm(np.cross(z, a1)) < 1e-9 * np.linalg.norm(a1):
        z = unit(np.cross(a1, a2))          # Axis1 along z: the default for Axis3 is impossible
    if a1 is None:
        a1 = np.array([1.0, 0, 0]) if abs(z[0]) < 1 - 1e-9 else np.array([0, 0, 1.0])
    x = unit(a1 - (a1 @ z) * z)
    y = np.cross(z, x)
    if a2 is not None and a2 @ y < 0:
        y = -y
    s1 = getattr(op, "Scale", None) or 1.0
    s2, s3 = getattr(op, "Scale2", None) or s1, getattr(op, "Scale3", None) or s1
    T = np.eye(4)
    T[:3, 0], T[:3, 1], T[:3, 2] = s1 * x, s2 * y, s3 * z
    T[:3, 3] = np.array(op.LocalOrigin.Coordinates, float) * scale
    return T


def _solids(item, M, scale, cuts):
    """Yields (IfcExtrudedAreaSolid, matrix) below a representation item. The Boolean operations that are passed over
    are added to `cuts`."""
    t = item.is_a()
    if t == "IfcExtrudedAreaSolid":
        yield item, M
    elif t == "IfcMappedItem":
        src = item.MappingSource
        T = np.eye(4) if item.MappingTarget is None else _mapping(item.MappingTarget, scale)
        Mo = _axis2(src.MappingOrigin, scale)
        for it in src.MappedRepresentation.Items:
            yield from _solids(it, M @ T @ Mo, scale, cuts)
    elif t in ("IfcBooleanClippingResult", "IfcBooleanResult"):
        cuts.append(item)
        yield from _solids(item.FirstOperand, M, scale, cuts)


def _profile(p, scale, warn):
    """OSMF Section fields of an IfcProfileDef and the offset of the OSMF origin (the centroid) from the profile
    origin, in profile coordinates."""
    t = p.is_a()
    g = lambda n: (getattr(p, n, None) or 0.0) * scale
    off = np.zeros(2)
    pos = getattr(p, "Position", None)
    if pos is not None:
        off = np.array(pos.Location.Coordinates, float)[:2] * scale
        rd = getattr(pos, "RefDirection", None)
        if rd is not None and abs(rd.DirectionRatios[0] - 1) > 1e-9:
            warn(f"profile {p.ProfileName or t}: rotated profile position is not applied")
    if t == "IfcIShapeProfileDef":
        sh = dict(kind="i_section", h=g("OverallDepth"), b=g("OverallWidth"), t_w=g("WebThickness"), t_f=g("FlangeThickness"))
        if g("FilletRadius"):
            sh["r"] = g("FilletRadius")
    elif t == "IfcRectangleHollowProfileDef":
        sh = dict(kind="rectangular_hollow", h=g("YDim"), b=g("XDim"), t_w=g("WallThickness"), t_f=g("WallThickness"))
        if g("OuterFilletRadius"):
            sh["r"] = g("OuterFilletRadius")
        if g("InnerFilletRadius"):
            sh["r_i"] = g("InnerFilletRadius")
    elif t in ("IfcRectangleProfileDef", "IfcRoundedRectangleProfileDef"):
        sh = dict(kind="rectangle", h=g("YDim"), b=g("XDim"))
    elif t == "IfcCircleHollowProfileDef":
        sh = dict(kind="circular_hollow", d=2 * g("Radius"), t=g("WallThickness"))
    elif t == "IfcCircleProfileDef":
        sh = dict(kind="circle", d=2 * g("Radius"))
    elif t == "IfcUShapeProfileDef":
        sh = dict(kind="channel", h=g("Depth"), b=g("FlangeWidth"), t_w=g("WebThickness"), t_f=g("FlangeThickness"))
        warn(f"profile {p.ProfileName or t}: the IFC origin of a channel is the centre of its bounding box, the OSMF origin its centroid; the difference is not applied as an offset")
    elif t == "IfcLShapeProfileDef":
        sh = dict(kind="angle", h=g("Depth"), b=g("Width") or g("Depth"), t=g("Thickness"))
        warn(f"profile {p.ProfileName or t}: the IFC origin of an angle is the centre of its bounding box, the OSMF origin its centroid; the difference is not applied as an offset")
    elif t == "IfcTShapeProfileDef":
        sh = dict(kind="t_section", h=g("Depth"), b=g("FlangeWidth"), t_w=g("WebThickness"), t_f=g("FlangeThickness"))
        warn(f"profile {p.ProfileName or t}: the IFC origin of a T is the centre of its bounding box, the OSMF origin its centroid; the difference is not applied as an offset")
    elif t == "IfcArbitraryClosedProfileDef" and p.OuterCurve.is_a("IfcPolyline"):
        pts = [list(np.array(q.Coordinates, float)[:2] * scale) for q in p.OuterCurve.Points]
        if np.allclose(pts[0], pts[-1]):
            pts = pts[:-1]
        a = 0.5 * sum(pts[i][0] * pts[(i + 1) % len(pts)][1] - pts[(i + 1) % len(pts)][0] * pts[i][1] for i in range(len(pts)))
        if a < 0:
            pts = pts[::-1]
        return dict(definition="geometry", geometry={"parts": [{"outline": pts}]}), off
    else:
        return None, off
    return dict(definition="parametric", shape=sh), off


STEEL = re.compile(r"^S\s?(\d{3})")
CONC = re.compile(r"C\s?(\d{2})\s?/\s?(\d{2,3})")
TIMBER = re.compile(r"^(GL|C|D)\s?(\d{2})[a-z]?$", re.I)


def _material(name, warn):
    n = (name or "").strip()
    m = STEEL.match(n.upper())
    if m:
        return dict(general={"category": "steel", "grade": f"S{m.group(1)}"},
                    properties={"elastic_modulus": 2.1e11, "poisson_ratio": 0.3, "density": 7850.0, "thermal_expansion": 1.2e-5},
                    strength={"f_y": float(m.group(1)) * 1e6})
    m = CONC.search(n.upper())
    if m:
        fck = float(m.group(1))
        ecm = 22e9 * ((fck + 8) / 10) ** 0.3
        return dict(general={"category": "concrete", "grade": f"C{m.group(1)}/{m.group(2)}"},
                    properties={"elastic_modulus": round(ecm, -6), "poisson_ratio": 0.2, "density": 2500.0, "thermal_expansion": 1.0e-5},
                    strength={"f_ck": fck * 1e6})
    m = TIMBER.match(n)
    if m:
        warn(f"material {n!r}: timber gets E = 11 GPa and 420 kg/m3 as placeholders; fill in the grade values")
        return dict(general={"category": "timber", "grade": n}, properties={"elastic_modulus": 1.1e10, "poisson_ratio": 0.3, "density": 420.0})
    warn(f"material {n!r} is not recognised; stored as category 'other' with the constants of steel as placeholders")
    return dict(general={"category": "other"}, properties={"elastic_modulus": 2.1e11, "poisson_ratio": 0.3, "density": 7850.0})


def _material_name(el):
    for rel in getattr(el, "HasAssociations", []) or []:
        if rel.is_a("IfcRelAssociatesMaterial"):
            m = rel.RelatingMaterial
            for attr in ("Name",):
                if getattr(m, attr, None):
                    return m.Name
            for path in (("ForLayerSet", "MaterialLayers"), ("MaterialLayers",), ("MaterialProfiles",), ("ForProfileSet", "MaterialProfiles"), ("Materials",)):
                o = m
                for a in path:
                    o = getattr(o, a, None)
                    if o is None:
                        break
                if o:
                    first = o[0]
                    mm = getattr(first, "Material", first)
                    if getattr(mm, "Name", None):
                        return mm.Name
    return None


def default_y(x):
    Z = np.array([0.0, 0.0, 1.0])
    y = np.cross(Z, x)
    if np.linalg.norm(y) < 1e-6:
        y = np.array([0.0, 1.0, 0.0])
    return y / np.linalg.norm(y)


def read_ifc(path, merge=1e-3, types=("IfcBeam", "IfcColumn", "IfcMember", "IfcPile")):
    """Returns (project, structural model, log)."""
    import ifcopenshell
    import ifcopenshell.util.unit
    f = ifcopenshell.open(str(path))
    scale = ifcopenshell.util.unit.calculate_unit_scale(f)
    log = {"file": Path(path).name, "schema": f.schema, "unit_scale_to_m": scale, "read": {}, "skipped": {}, "ignored_cuts": 0, "messages": []}
    warn = lambda m: log["messages"].append(m) if m not in log["messages"] else None
    merged = Nodes(merge, _uid)
    nodes, node = merged.items, merged.at
    mats, secs, props, beams = {}, {}, {}, []

    for typ in types:
        try:
            els = f.by_type(typ)
        except RuntimeError:
            continue
        for el in els:
            rep = el.Representation
            sol, cuts = None, []
            if rep is not None:
                M0 = _placement(el.ObjectPlacement, scale)
                bodies = [r for r in rep.Representations if (r.RepresentationIdentifier or "Body") == "Body"] or list(rep.Representations)
                found = [s for r in bodies for it in r.Items for s in _solids(it, M0, scale, cuts)]
                if len(found) == 1:
                    sol = found[0]
                elif len(found) > 1:
                    log["skipped"][typ + " (several extrusions)"] = log["skipped"].get(typ + " (several extrusions)", 0) + 1
                    continue
            if sol is None:
                log["skipped"][typ + " (no extruded body)"] = log["skipped"].get(typ + " (no extruded body)", 0) + 1
                continue
            ex, M = sol
            gram = M[:3, :3].T @ M[:3, :3]                 # the scale of the mapped items, squared, on its diagonal
            if np.abs(gram - gram[0, 0] * np.eye(3)).max() > 1e-6 * gram[0, 0]:
                log["skipped"][typ + " (mapped with a non-uniform scale)"] = log["skipped"].get(typ + " (mapped with a non-uniform scale)", 0) + 1
                continue
            size = math.sqrt(gram[0, 0]) if abs(gram[0, 0] - 1) > 1e-9 else 1.0
            if np.linalg.det(M[:3, :3]) < 0:
                warn("mirrored members: a cross-section that is not symmetric is not mirrored")
            M[:3, :3] /= size
            position = _axis2(ex.Position, scale)
            position[:3, 3] *= size
            M = M @ position
            d = np.array(ex.ExtrudedDirection.DirectionRatios, float)
            d = M[:3, :3] @ (d / np.linalg.norm(d))
            sec, off = _profile(ex.SweptArea, scale * size, warn)
            if sec is None:
                key = f"{typ} (profile {ex.SweptArea.is_a()})"
                log["skipped"][key] = log["skipped"].get(key, 0) + 1
                continue
            p0 = M[:3, 3] + M[:3, 0] * off[0] + M[:3, 1] * off[1]
            p1 = p0 + d * ex.Depth * scale * size
            if np.linalg.norm(p1 - p0) < 1e-6:
                continue
            ni, nj = node(p0), node(p1)
            if ni == nj:
                key = typ + " (shorter than the merge tolerance)"
                log["skipped"][key] = log["skipped"].get(key, 0) + 1
                continue
            x = (p1 - p0) / np.linalg.norm(p1 - p0)
            # OSMF local y = profile x, local z = profile y; rotation about local x from the default axes [B7]
            yp = M[:3, 0] - (M[:3, 0] @ x) * x
            yp /= np.linalg.norm(yp)
            y0 = default_y(x)
            rot = math.degrees(math.atan2(np.cross(y0, yp) @ x, y0 @ yp))
            rot = round(rot, 3) % 360
            mname = _material_name(el) or "unknown"
            if mname not in mats:
                mats[mname] = dict(id=_uid("material", mname), type="Material", number=len(mats) + 1, name=mname, **_material(mname, warn))
            pname = ex.SweptArea.ProfileName or json.dumps(sec, sort_keys=True)
            skey = json.dumps(sec, sort_keys=True)
            if skey not in secs:
                secs[skey] = dict(id=_uid("section", skey), type="Section", number=len(secs) + 1, name=str(pname)[:80], **sec)
            pkey = (mname, skey, rot)
            if pkey not in props:
                bp = dict(id=_uid("beamproperty", *pkey), type="BeamProperty", number=len(props) + 1, name=f"{str(pname)[:60]} {mname}",
                          element_type="beam", material=mats[mname]["id"], section_i=secs[skey]["id"])
                if rot:
                    bp["rotation"] = rot
                props[pkey] = bp
            beams.append(dict(id=_uid("beam", el.GlobalId), type="Beam", number=len(beams) + 1, name=(el.Name or typ)[:80], group="G1",
                              node_i=ni, node_j=nj, beam_property=props[pkey]["id"],
                              extensions={"ifc": {"global_id": el.GlobalId, "type": typ, "tag": getattr(el, "Tag", None)}}))
            log["ignored_cuts"] += bool(cuts)
            log["read"][typ] = log["read"].get(typ, 0) + 1
    for typ in ("IfcSlab", "IfcWall", "IfcWallStandardCase", "IfcPlate", "IfcFooting", "IfcStructuralCurveMember", "IfcStructuralSurfaceMember"):
        try:
            n = len(f.by_type(typ))
        except RuntimeError:
            n = 0
        if n:
            log["skipped"][typ + " (not read yet)"] = n
    # how many member ends stand alone
    use = {}
    for b in beams:
        for k in ("node_i", "node_j"):
            use[b[k]] = use.get(b[k], 0) + 1
    log["nodes"] = len(nodes)
    log["loose_ends"] = merged.loose_ends([(b["node_i"], b["node_j"]) for b in beams])
    if log["loose_ends"]:
        warn(f"{log['loose_ends']} element ends do not share a Node but have a Node of another element within {NEAR * merge:g} m; "
             "a larger merge tolerance may be needed")
    if log["ignored_cuts"]:
        warn(f"{log['ignored_cuts']} members have cuts or other Boolean operations on their solid; the Beam is the uncut extrusion")
    log["free_member_ends"] = sum(1 for v in use.values() if v == 1)
    if beams and log["free_member_ends"] > 0.5 * len(use):
        warn("most member ends do not share a Node with another member: this is a physical model, whose member lines stop at the faces of other members")
    proj = f.by_type("IfcProject")
    name = (proj[0].Name if proj and proj[0].Name else Path(path).stem)
    project = {"id": _uid("project", Path(path).name), "type": "Project", "name": name, "gravity": [0, 0, -9.81]}
    model = {"nodes": nodes, "beams": beams, "beam_properties": list(props.values()), "sections": list(secs.values()), "materials": list(mats.values())}
    return project, model, log


def write_package(path, project, model, generator="osmf-import-ifc 0.1"):
    dump = lambda o: json.dumps(o, separators=(",", ":")).encode()
    files = {"project.json": ("project", dump(project)), "structural/model.json": ("structural", dump(model))}
    manifest = {"format_version": "0.9.0", "project": project["id"], "generator": generator,
                "created": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S+00:00"),
                "extensions": {"ifc": {"version": "0.1", "required": False}},
                "files": [{"path": p, "domain": d, "sha256": hashlib.sha256(b).hexdigest()} for p, (d, b) in files.items()]}
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("manifest.json", json.dumps(manifest, indent=1))
        for p, (_d, b) in files.items():
            z.writestr(p, b)
    return path


def main(argv=None):
    ap = argparse.ArgumentParser(prog="osmf-import-ifc", description="IFC building model -> OSMF Structural Model (bar-shaped members)")
    ap.add_argument("ifc")
    ap.add_argument("smf")
    ap.add_argument("--merge", type=float, default=1e-3, help="member ends closer than this (m) share a Node")
    ap.add_argument("--types", default="IfcBeam,IfcColumn,IfcMember,IfcPile")
    a = ap.parse_args(argv)
    project, model, log = read_ifc(a.ifc, a.merge, tuple(a.types.split(",")))
    write_package(a.smf, project, model)
    Path(a.smf).with_suffix(".import-log.json").write_text(json.dumps(log, indent=1))
    print(f"{a.smf}: {len(model['beams'])} Beams, {len(model['nodes'])} Nodes, {len(model['sections'])} Sections, {len(model['materials'])} Materials")
    for k, v in log["skipped"].items():
        print(f"  skipped: {v} x {k}")
    for m in log["messages"]:
        print(f"  note: {m}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
