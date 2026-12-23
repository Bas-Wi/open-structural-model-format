"""Validation findings, as described in specification/conventions.md section 8 [G11]."""

from __future__ import annotations

import json
from dataclasses import dataclass, field

ERROR = "error"
WARNING = "warning"
INFO = "info"

_ORDER = {ERROR: 0, WARNING: 1, INFO: 2}


@dataclass
class Finding:
    severity: str
    code: str
    message: str
    file: str | None = None
    path: str | None = None
    uuids: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        d = {"severity": self.severity, "code": self.code, "message": self.message}
        if self.file:
            d["file"] = self.file
        if self.path:
            d["path"] = self.path
        if self.uuids:
            d["uuids"] = self.uuids
        return d

    def to_text(self) -> str:
        where = self.file or ""
        if self.path:
            where += f" {self.path}" if where else self.path
        where = f" [{where}]" if where else ""
        return f"{self.severity.upper():7} {self.code}{where}: {self.message}"


class Report:
    def __init__(self) -> None:
        self.findings: list[Finding] = []
        self.schema_errors: set[tuple[str, str]] = set()  # (file, JSON path) of a wrong type or missing key

    def add(self, severity, code, message, file=None, path=None, uuids=None) -> None:
        self.findings.append(Finding(severity, code, message, file, path, list(uuids or [])))

    def error(self, code, message, **kw) -> None:
        self.add(ERROR, code, message, **kw)

    def warning(self, code, message, **kw) -> None:
        self.add(WARNING, code, message, **kw)

    def info(self, code, message, **kw) -> None:
        self.add(INFO, code, message, **kw)

    def guard(self, rule, *args, file=None, path=None, uuids=None) -> None:
        """Run one rule. Data of an unexpected form that it cannot handle gives a finding, not a traceback. It is an
        error, because a package of which a rule is not checked is not known to be valid."""
        try:
            rule(*args)
        except Exception as exc:  # noqa: BLE001
            name = rule.__name__.lstrip("_")
            self.error(
                "RULE_NOT_CHECKED",
                f"rule {name} could not be checked: {type(exc).__name__}: {exc}",
                file=file, path=path, uuids=uuids,
            )

    def count(self, severity: str) -> int:
        return sum(f.severity == severity for f in self.findings)

    @property
    def has_errors(self) -> bool:
        return self.count(ERROR) > 0

    def codes(self) -> set[str]:
        return {f.code for f in self.findings}

    def sorted(self) -> list[Finding]:
        return sorted(self.findings, key=lambda f: (_ORDER[f.severity], f.file or "", f.code))

    def to_text(self) -> str:
        lines = [f.to_text() for f in self.sorted()]
        lines.append(
            f"{self.count(ERROR)} error(s), {self.count(WARNING)} warning(s), {self.count(INFO)} info"
        )
        return "\n".join(lines)

    def to_json(self) -> str:
        return json.dumps(
            {
                "summary": {s: self.count(s) for s in (ERROR, WARNING, INFO)},
                "findings": [f.to_dict() for f in self.sorted()],
            },
            indent=2,
        )
