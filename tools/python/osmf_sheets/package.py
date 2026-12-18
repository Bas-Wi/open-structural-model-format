"""Add a Design Check with a sheet to an OSMF package: a List of the objects, the Design Check with the extension
`osmf_sheets`, and the sheet itself as an extension file."""
from __future__ import annotations

import hashlib
import json
import uuid
import zipfile
from pathlib import Path

from . import __version__

NS = "osmf_sheets"


def _max_number(items):
    return max((o.get("number", 0) for o in items), default=0)


def add_design_check(src, dst, sheet, objects, inputs, name="Design Check", given=None, code="eurocode"):
    """objects: UUIDs of the objects to check; inputs: Members ({'case': id}, {'combination': id}, {'envelope': id});
    sheet: path of the .osheet file. Returns the Design Check."""
    src, dst, sheet = Path(src), Path(dst), Path(sheet)
    z = zipfile.ZipFile(src)
    files = {n: z.read(n) for n in z.namelist()}
    manifest = json.loads(files.pop("manifest.json"))
    paths = {f["domain"]: f["path"] for f in manifest["files"] if f["domain"] in ("structural", "calculations")}
    structural = json.loads(files[paths["structural"]])
    if "calculations" not in paths:
        paths["calculations"] = "calculations/calculations.json"
        files[paths["calculations"]] = b"{}"
        manifest["files"].append({"path": paths["calculations"], "domain": "calculations", "sha256": ""})
    calc = json.loads(files[paths["calculations"]])
    lists = structural.setdefault("lists", [])
    lst = dict(id=str(uuid.uuid4()), type="List", number=_max_number(lists) + 1, name=f"{name}: objects",
               terms=[dict(mode="include", kind="object", ref=o) for o in objects])
    lists.append(lst)
    inner = f"extensions/{NS}/{sheet.name}"
    ext = {"sheet": inner}
    if given:
        ext["given"] = {k: (v if isinstance(v, (int, float)) else str(v)) for k, v in given.items()}
    checks = calc.setdefault("design_checks", [])
    dc = dict(id=str(uuid.uuid4()), type="DesignCheck", number=_max_number(checks) + 1, name=name, inputs=list(inputs),
              list=lst["id"], extensions={NS: ext, code: {}} if code else {NS: ext})
    checks.append(dc)
    files[paths["structural"]] = json.dumps(structural, separators=(",", ":")).encode()
    files[paths["calculations"]] = json.dumps(calc, separators=(",", ":")).encode()
    files[inner] = sheet.read_bytes()
    listed = {f["path"] for f in manifest["files"]}
    if inner not in listed:
        manifest["files"].append({"path": inner, "domain": "extension", "sha256": ""})
    for f in manifest["files"]:
        f["sha256"] = hashlib.sha256(files[f["path"]]).hexdigest()
    exts = manifest.setdefault("extensions", {})
    exts.setdefault(NS, {"version": __version__, "required": False})
    if code:
        exts.setdefault(code, {"version": "0", "required": False})
    dst.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(dst, "w", zipfile.ZIP_DEFLATED) as o:
        o.writestr("manifest.json", json.dumps(manifest, indent=1))
        for n, b in files.items():
            o.writestr(n, b)
    return dc
