"""Loading the OSMF JSON Schemas and checking documents against them."""

from __future__ import annotations

import json
import os
from pathlib import Path

from jsonschema import Draft202012Validator
from jsonschema.exceptions import best_match
from referencing import Registry, Resource

from .findings import Report

# Which schemas apply to which domain file. The domain schemas all allow other
# top-level keys, so a file is checked against every schema of its domain.
DOMAIN_SCHEMAS = {
    "project": ["project"],
    "structural": [
        "core",
        "nodes",
        "beams",
        "shells-solids",
        "springs",
        "constraints-mass",
        "contact",
        "materials-sections",
        "loads",
        "free-loads",
        "structural-states",
        "prestress",
        "traffic",
    ],
    "geometry": ["geometry"],
    "calculations": ["calculations"],
    "analysis": ["analysis-model"],
    "manifest": ["manifest"],
}


def default_schema_dir() -> Path | None:
    env = os.environ.get("OSMF_SCHEMAS")
    if env:
        return Path(env)
    here = Path(__file__).resolve()
    for parent in here.parents:
        candidate = parent / "schemas" / "core.schema.json"
        if candidate.exists():
            return candidate.parent
    bundled = here.parent / "schemas"
    return bundled if bundled.exists() else None


class Schemas:
    def __init__(self, directory: Path) -> None:
        self.directory = Path(directory)
        self.docs: dict[str, dict] = {}
        resources = []
        for f in sorted(self.directory.glob("*.schema.json")):
            doc = json.loads(f.read_text(encoding="utf-8"))
            name = f.name[: -len(".schema.json")]
            self.docs[name] = doc
            resources.append((doc["$id"], Resource.from_contents(doc)))
        if not self.docs:
            raise FileNotFoundError(f"no *.schema.json files in {self.directory}")
        self.registry = Registry().with_resources(resources)
        self._validators: dict[str, Draft202012Validator] = {}

    def uri(self, name: str) -> str:
        return self.docs[name]["$id"]

    def validator(self, name: str, definition: str | None = None) -> Draft202012Validator:
        key = f"{name}#{definition or ''}"
        if key not in self._validators:
            if definition:
                schema = {"$ref": f"{self.uri(name)}#/$defs/{definition}"}
            else:
                schema = self.docs[name]
            self._validators[key] = Draft202012Validator(schema, registry=self.registry)
        return self._validators[key]

    def top_level_keys(self, domain: str) -> set[str]:
        keys: set[str] = set()
        for name in DOMAIN_SCHEMAS[domain]:
            keys |= set(self.docs[name].get("properties", {}))
        return keys

    def check(
        self,
        report: Report,
        instance,
        name: str,
        file: str,
        definition: str | None = None,
        path_prefix: str = "",
        limit: int = 20,
    ) -> int:
        """Check an instance against a schema and report each error. Returns the error count."""
        errors = sorted(
            self.validator(name, definition).iter_errors(instance), key=lambda e: list(e.absolute_path)
        )
        for err in errors:
            if _wrong_form(err):
                report.schema_errors.add((file, path_prefix + "".join(f"/{p}" for p in err.absolute_path) or "/"))
        for n, err in enumerate(errors):
            if n == limit:
                report.error(
                    "SCHEMA",
                    f"{len(errors) - limit} more schema error(s) against {name}.schema.json not shown",
                    file=file,
                )
                break
            detail = err
            if err.context:
                detail = best_match(err.context) or err
            path = path_prefix + "".join(f"/{p}" for p in err.absolute_path)
            msg = _short(detail.message)
            if detail is not err:
                msg = f"{_short(err.message, 80)}; closest match: {msg}"
            report.error("SCHEMA", f"{name}.schema.json: {msg}", file=file, path=path or "/")
        return len(errors)


def _wrong_form(err) -> bool:
    """Whether a value has another JSON type than the schema asks, or a required key is missing. The rules cannot read
    such an object; a value that is only out of range does not stop them."""
    if err.context:
        return any(_wrong_form(e) for e in err.context)
    if err.validator in ("enum", "const"):
        return not isinstance(err.instance, (str, bool))
    return err.validator in ("type", "required")


def _short(text: str, n: int = 240) -> str:
    return text if len(text) <= n else text[: n - 3] + "..."
