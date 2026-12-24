"""Loading the OSMF JSON Schemas and checking documents against them."""

from __future__ import annotations

import json
import os
from pathlib import Path
from urllib.parse import urljoin

from jsonschema import Draft202012Validator
from jsonschema.exceptions import best_match

try:
    import jsonschema_rs
except ImportError:  # optional: the check is the same without it, only slower
    jsonschema_rs = None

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
    "workflow": ["workflow"],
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
        for f in sorted(self.directory.glob("*.schema.json")):
            doc = json.loads(f.read_text(encoding="utf-8"))
            name = f.name[: -len(".schema.json")]
            self.docs[name] = doc
        if not self.docs:
            raise FileNotFoundError(f"no *.schema.json files in {self.directory}")
        self._by_uri = {doc["$id"]: doc for doc in self.docs.values()}
        self._inlined: dict[int, dict] = {}
        self._validators: dict[str, Draft202012Validator] = {}
        self._fast: dict[str, object] = {}
        self._registry = None

    def _inline(self, schema, doc: dict):
        """The schema with every "$ref" replaced by the schema it points to. jsonschema looks a "$ref" up again for every
        value it checks, which takes about half of the time on a large model. A schema that refers to itself becomes a
        dictionary that holds itself."""
        if isinstance(schema, list):
            return [self._inline(s, doc) for s in schema]
        if not isinstance(schema, dict):
            return schema
        if id(schema) not in self._inlined:
            out = self._inlined[id(schema)] = {}
            for key, value in schema.items():
                if key not in ("$ref", "$defs", "$id"):
                    out[key] = self._inline(value, doc)
            if isinstance(schema.get("$ref"), str):
                out["allOf"] = [self._target(schema["$ref"], doc), *out.get("allOf", [])]
        return self._inlined[id(schema)]

    def _target(self, ref: str, doc: dict) -> dict:
        uri, _, pointer = ref.partition("#")
        target = doc = self._by_uri[urljoin(doc["$id"], uri)] if uri else doc
        for part in pointer.split("/")[1:]:
            target = target[part]
        return self._inline(target, doc)

    def validator(self, name: str, definition: str | None = None) -> Draft202012Validator:
        key = f"{name}#{definition or ''}"
        if key not in self._validators:
            doc = self.docs[name]
            self._validators[key] = Draft202012Validator(self._inline(doc["$defs"][definition] if definition else doc, doc))
        return self._validators[key]

    def _accepts(self, instance, name: str, definition: str | None) -> bool:
        """Whether the compiled check of jsonschema-rs, if it is installed, finds the instance valid. False says nothing:
        jsonschema then decides and writes the messages, so they do not depend on the package."""
        if jsonschema_rs is None:
            return False
        key = f"{name}#{definition or ''}"
        try:
            if key not in self._fast:
                self._fast[key] = None  # stays so when the schema cannot be compiled
                if self._registry is None:
                    self._registry = jsonschema_rs.Registry(list(self._by_uri.items()))
                uri = self.docs[name]["$id"] + (f"#/$defs/{definition}" if definition else "")
                self._fast[key] = jsonschema_rs.Draft202012Validator({"$ref": uri}, registry=self._registry)
            fast = self._fast[key]
            return fast is not None and fast.is_valid(instance)
        except Exception:  # a value or schema that the package cannot read
            return False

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
        if self._accepts(instance, name, definition):
            return 0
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
