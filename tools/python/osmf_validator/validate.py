"""Validation of a package (.smf or folder), loose domain files and .smr files."""

from __future__ import annotations

import hashlib
import json
import re
import zipfile
from pathlib import Path

from . import model as m
from . import rules, smr, workflow
from .findings import Report
from .schemas import DOMAIN_SCHEMAS, Schemas, default_schema_dir

# The highest major format version this validator reads [G8].
SUPPORTED_VERSION = "0.9.0"
SUPPORTED_MAJOR = int(SUPPORTED_VERSION.split(".")[0])

DOMAIN_PATHS = {
    "project.json": "project",
    "geometry/geometry.json": "geometry",
    "structural/model.json": "structural",
    "calculations/calculations.json": "calculations",
    "relationships/relationships.json": "relationships",
    "workflow/workflow.json": "workflow",
}
ANALYSIS_PATH = re.compile(r"^analysis/([0-9a-f-]{36})\.json$")


class Validator:
    def __init__(self, schema_dir: Path | None = None, strict_refs: bool | None = None) -> None:
        directory = schema_dir or default_schema_dir()
        if directory is None:
            raise FileNotFoundError("OSMF schemas not found; pass --schemas or set OSMF_SCHEMAS")
        self.schemas = Schemas(directory)
        self.strict_refs = strict_refs

    # ------------------------------------------------------------------
    # Entry points

    def validate_paths(self, paths: list[Path]) -> Report:
        report = Report()
        packages = [p for p in paths if p.suffix == ".smf" or (p.is_dir() and (p / "manifest.json").exists())]
        results = [p for p in paths if p.suffix == ".smr"]
        jsons = [p for p in paths if p not in packages and p not in results]
        for p in packages:
            self.validate_package(p, report)
        for p in results:
            smr.check_smr(p, report, str(p), supported_major=SUPPORTED_MAJOR)
        if jsons:
            self.validate_fragments(jsons, report)
        return report

    def validate_fragments(
        self, paths: list[Path], report: Report, schema_map: dict[Path, list[str]] | None = None
    ) -> Model:
        """Loose domain files, checked as one model. References to objects that are
        not in the given files are warnings unless strict_refs is set.

        schema_map optionally names the schemas for a file, in place of the schemas
        of its domain; the examples use it, because some show one schema only."""
        model = m.Model(fragments=True)
        for p in paths:
            data = self._load_json(p.read_bytes(), str(p), report)
            if data is None:
                continue
            domain = infer_domain(data)
            names = (schema_map or {}).get(p)
            if names is None:
                self._check_domain_file(report, str(p), domain, data)
            else:
                for schema in names:
                    self.schemas.check(report, data, schema, str(p))
                if domain == "analysis" and isinstance(data, dict):
                    report.guard(m.check_analysis_tables, report, self.schemas, str(p), data, file=str(p))
            model.add_file(str(p), domain, data)
        self._check_model(model, report, strict=bool(self.strict_refs))
        return model

    def validate_package(self, path: Path, report: Report) -> m.Model | None:
        files = self._read_package(path, report)
        if files is None:
            return None
        name = str(path)
        model = m.Model(fragments=False)

        raw_manifest = files.pop("manifest.json", None)
        if raw_manifest is None:
            report.error("MANIFEST_MISSING", "the package has no manifest.json [G1]", file=name)
            return None
        manifest = self._load_json(raw_manifest, f"{name}!manifest.json", report)
        if not isinstance(manifest, dict):
            return None
        mname = f"{name}!manifest.json"
        self.schemas.check(report, manifest, "manifest", mname)
        self._check_version(manifest, report, mname)

        listed = {}
        for entry in manifest.get("files") or []:
            if isinstance(entry, dict) and isinstance(entry.get("path"), str):
                if entry["path"] in listed:
                    report.error("MANIFEST_FILE_TWICE", f"{entry['path']} is listed twice", file=mname)
                listed[entry["path"]] = entry
        for p in sorted(files):
            if p not in listed:
                report.warning(
                    "MANIFEST_FILE_UNLISTED",
                    f"{p} is in the package but not in the manifest [G12]",
                    file=mname,
                )
        seen_domains: dict[str, str] = {}
        for p, entry in listed.items():
            if p not in files:
                report.error("FILE_MISSING", f"{p} is listed in the manifest but not in the package [G12]", file=mname)
                continue
            raw = files[p]
            if entry.get("sha256") and hashlib.sha256(raw).hexdigest() != entry["sha256"]:
                report.warning("CHECKSUM_MISMATCH", f"the SHA-256 of {p} does not match the manifest [G12]", file=mname)
            domain = entry.get("domain")
            expected = DOMAIN_PATHS.get(p) or ("analysis" if ANALYSIS_PATH.match(p) else None)
            if domain == "extension":
                if not p.startswith("extensions/"):
                    report.warning("DOMAIN_PATH", f"extension file {p} is not under extensions/", file=mname)
                continue
            if expected != domain:
                report.error(
                    "DOMAIN_PATH",
                    f"{p} is listed as domain '{domain}', but that path holds "
                    f"{expected or 'no domain file'} [package.md 1]",
                    file=mname,
                )
                continue
            if domain != "analysis":
                if domain in seen_domains:
                    report.error("DOMAIN_TWICE", f"domain '{domain}' has more than one file [G13]", file=mname)
                seen_domains[domain] = p
            if domain == "relationships":
                continue  # no schema yet
            fname = f"{name}!{p}"
            data = self._load_json(raw, fname, report)
            if data is None:
                continue
            self._check_domain_file(report, fname, domain, data)
            if domain == "analysis":
                am_id = m.analysis_model_id(data)
                if am_id and ANALYSIS_PATH.match(p).group(1) != am_id:
                    report.error(
                        "DOMAIN_PATH",
                        f"{p} holds Analysis Model {am_id}; the file name MUST be its UUID [G13]",
                        file=fname,
                        uuids=[am_id],
                    )
            model.add_file(fname, domain, data)
        if "project" not in seen_domains:
            report.error("PROJECT_MISSING", "the package has no project.json [G1]", file=name)

        self._check_model(model, report, strict=True if self.strict_refs is None else self.strict_refs)

        projects = model.of_type("Project")
        if projects and manifest.get("project") != projects[0].id:
            report.error(
                "MANIFEST_PROJECT",
                f"manifest project {manifest.get('project')} is not the id of project.json ({projects[0].id})",
                file=mname,
            )

        checksums = {p: hashlib.sha256(raw).hexdigest() for p, raw in files.items()}
        report.guard(workflow.check_inputs, model, report, manifest, checksums, file=name)
        report.guard(self._check_extensions, model, manifest, report, mname, file=mname)
        report.guard(self._check_external, path, manifest, model, report, mname, file=mname)
        return model

    # ------------------------------------------------------------------
    # Parts

    def _read_package(self, path: Path, report: Report) -> dict[str, bytes] | None:
        name = str(path)
        if path.is_dir():
            return {
                f.relative_to(path).as_posix(): f.read_bytes()
                for f in sorted(path.rglob("*"))
                if f.is_file()
            }
        try:
            zf = zipfile.ZipFile(path)
        except (zipfile.BadZipFile, OSError) as exc:
            report.error("PACKAGE_NOT_ZIP", f"not a readable ZIP file: {exc} [G1]", file=name)
            return None
        out = {}
        with zf:
            for info in zf.infolist():
                if info.is_dir():
                    continue
                if info.compress_type != zipfile.ZIP_DEFLATED:
                    report.warning(
                        "ZIP_METHOD",
                        f"{info.filename} is not compressed with Deflate (method {info.compress_type}) [G15]",
                        file=name,
                    )
                if info.filename in out:
                    report.error("ZIP_DUPLICATE", f"{info.filename} occurs twice in the ZIP", file=name)
                out[info.filename] = zf.read(info)
        return out

    def _load_json(self, raw: bytes, name: str, report: Report):
        try:
            text = raw.decode("utf-8")
        except UnicodeDecodeError:
            report.error("JSON_ENCODING", "file is not UTF-8 [G5]", file=name)
            return None
        try:
            return json.loads(text, parse_constant=_reject_constant)
        except ValueError as exc:
            report.error("JSON_SYNTAX", f"not valid JSON: {exc}", file=name)
            return None

    def _check_domain_file(self, report: Report, file: str, domain: str, data) -> None:
        if domain not in DOMAIN_SCHEMAS:
            return
        for schema in DOMAIN_SCHEMAS[domain]:
            self.schemas.check(report, data, schema, file)
        if isinstance(data, dict) and domain not in ("project", "manifest"):
            for key in sorted(set(data) - self.schemas.top_level_keys(domain)):
                report.warning("UNKNOWN_KEY", f"unknown top-level key '{key}' is kept [package.md 1.1]", file=file)
        if domain == "analysis" and isinstance(data, dict):
            report.guard(m.check_analysis_tables, report, self.schemas, file, data, file=file)

    def _check_model(self, model: m.Model, report: Report, strict: bool) -> None:
        m.collect(model, report)
        m.check_references(model, report, strict)
        for rule in (m.check_numbers, m.check_lists, m.check_contacts, m.check_analysis_model):
            report.guard(rule, model, report)
        report.guard(workflow.check_tasks, model, report)
        rules.run(model, report)

    def _check_version(self, manifest: dict, report: Report, name: str) -> None:
        version = manifest.get("format_version")
        if not isinstance(version, str):
            return
        try:
            major = int(version.split(".")[0])
        except ValueError:
            return  # reported by the schema
        if major > SUPPORTED_MAJOR:
            report.error(
                "VERSION_UNSUPPORTED",
                f"format_version {version} has a higher major version than this validator supports "
                f"({SUPPORTED_VERSION}) [G8]",
                file=name,
            )

    def _check_extensions(self, model: m.Model, manifest: dict, report: Report, name: str) -> None:
        declared = manifest.get("extensions") or {}
        used: set[str] = set()
        for _, _, data in model.files:
            used |= rules.used_extension_namespaces(data)
        for ns in sorted(used - set(declared)):
            report.warning("EXTENSION_UNDECLARED", f"extension namespace '{ns}' is used but not declared [G7]", file=name)
        for ns, decl in sorted(declared.items()):
            if isinstance(decl, dict) and decl.get("required"):
                report.info(
                    "EXTENSION_REQUIRED",
                    f"extension '{ns}' is marked required; this validator does not interpret it [G7]",
                    file=name,
                )

    def _check_external(self, path: Path, manifest: dict, model: m.Model, report: Report, name: str) -> None:
        # G17: relative to the folder that holds the package (the .smf file or the unpacked folder)
        base = path.parent
        case_file: dict[str, str] = {}
        for entry in manifest.get("external") or []:
            if not isinstance(entry, dict) or not isinstance(entry.get("path"), str):
                continue
            ep = entry["path"]
            cases = entry.get("cases") or []
            if entry.get("kind") == "results" and "cases" not in entry:
                report.error("EXTERNAL_CASES", f"results file {ep} has no 'cases' [G4a]", file=name)
            for cid in cases:
                if cid in case_file:
                    report.error(
                        "CASE_IN_TWO_FILES",
                        f"{cid} is listed in both {case_file[cid]} and {ep} [G4a]",
                        file=name,
                        uuids=[cid],
                    )
                case_file[cid] = ep
                target = model.objects.get(cid)
                if target is None:
                    report.error("REF_UNRESOLVED", f"external {ep} lists {cid}, which does not exist", file=name, uuids=[cid])
                elif target.type not in ("AnalysisCase", "Combination", "Envelope", "ScaledModes"):
                    report.error(
                        "REF_WRONG_TYPE",
                        f"external {ep} lists {cid}, a {target.type}; expected a Case, Combination, Envelope or Scaled Modes",
                        file=name,
                        uuids=[cid],
                    )
                elif target.type == "Combination" and rules.is_plain_combination(model, cid):
                    report.warning(
                        "PLAIN_COMBINATION_STORED",
                        f"plain Combination {cid} is listed in {ep}; its results are computed, not stored [P15]",
                        file=name,
                        uuids=[cid],
                    )
            target = (base / ep).resolve()
            if not target.exists():
                report.warning(
                    "EXTERNAL_MISSING",
                    f"external file {ep} is not found next to the package; the rest stays readable [G12]",
                    file=name,
                )
                continue
            digest = hashlib.sha256(target.read_bytes()).hexdigest()
            if entry.get("sha256") and digest != entry["sha256"]:
                report.warning("CHECKSUM_MISMATCH", f"the SHA-256 of external {ep} does not match [G12]", file=name)
            if entry.get("kind") == "results":
                smr.check_smr(
                    target,
                    report,
                    f"{base.name}/{ep}" if path.is_dir() else ep,
                    model=model,
                    manifest_cases=cases,
                    supported_major=SUPPORTED_MAJOR,
                )
            elif entry.get("kind") == "connection_envelopes":
                self._check_connection_envelopes(target, manifest, model, report, ep)

    def _check_connection_envelopes(self, target: Path, manifest: dict, model: m.Model, report: Report, name: str) -> None:
        """The envelopes of connected members [results.md 6.2, P37]."""
        try:
            data = json.loads(target.read_text(encoding="utf-8"))
        except (OSError, ValueError) as e:
            report.error("JSON_INVALID", f"not readable as JSON: {e}", file=name)
            return
        if self.schemas.check(report, data, "connection-envelopes", name):
            return
        if data["project"] != manifest.get("project"):
            report.error("PROJECT_MISMATCH", "the file belongs to another project [P37]", file=name)

        def known(uid, types, where):
            obj = model.objects.get(uid)
            if obj is None:
                report.error("REF_UNRESOLVED", f"{where}: {uid} does not exist", file=name, uuids=[uid])
            elif types and obj.type not in types:
                report.error("REF_WRONG_TYPE", f"{where}: {uid} is a {obj.type}, not one of {', '.join(types)}", file=name, uuids=[uid])

        for source in data["sources"]:
            known(source["id"], ("Combination", "Envelope", "AnalysisCase"), "sources")
        for c in data["connections"]:
            where = f"connection {c['name']}"
            known(c["analysis_model"], ("AnalysisModel",), where)
            for member in c["members"]:
                known(member["element"], (), where)
                if "beam" in member:
                    known(member["beam"], ("Beam",), where)
            n = len(c["members"])
            if len(c["values"]) != n or len(c["governing"]) != n or any(len(s["forces"]) != n for s in c["situations"]):
                report.error("CONNECTION_ROWS", f"{where}: values, governing and forces need a row for each of the {n} members [P37]", file=name)
                continue
            for values, governing in zip(c["values"], c["governing"]):
                for v, g in zip(values, governing):
                    if g is not None and (v is None or g >= len(c["situations"])):
                        report.error("CONNECTION_GOVERNING", f"{where}: governing {g} has no value or no situation [P37]", file=name)
            for s in c["situations"]:
                for t in s["terms"]:
                    known(t["case"], ("AnalysisCase",), f"{where}, situation {s['name']}")


def infer_domain(data) -> str:
    if not isinstance(data, dict):
        return "structural"
    if "format_version" in data and "files" in data:
        return "manifest"
    if data.get("type") == "Project":
        return "project"
    keys = set(data)
    if "analysis_model" in keys or "analysis_nodes" in keys:
        return "analysis"
    if keys & {"analysis_tasks", "analysis_cases", "combinations", "envelopes", "design_checks", "scaled_modes"}:
        return "calculations"
    if "items" in keys:
        return "workflow"
    if keys & {"geometry_imports", "geometry_objects", "alignments"}:
        return "geometry"
    return "structural"


def _reject_constant(name):
    raise ValueError(f"{name} is not allowed [conventions.md 5]")


Model = m.Model
