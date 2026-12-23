"""Rules of the Workflow, the task tree of a project [workflow.md]."""

from __future__ import annotations

import hashlib
from datetime import datetime

from .findings import Report
from .model import ANALYSIS_KINDS, Model

MODEL_KINDS = {"modelling", "import", "text"}
KINDS = ANALYSIS_KINDS | MODEL_KINDS | {
    "note", "generate", "model_check", "combination", "results_viewer", "report", "program",
}


def check_tasks(model: Model, report: Report) -> None:
    """The kind and the target of a Task [W5]."""
    for task in model.of_type("Task"):
        kind = task.data["kind"]
        where = dict(file=task.file, path=task.path, uuids=[task.id])
        if kind not in KINDS and "." not in kind.strip("."):
            report.warning("WORKFLOW_KIND", f"kind '{kind}' is unknown and has no extension namespace; the Task is not run [W5]", **where)
        target = model.objects.get(task.data.get("target"))
        if kind in ANALYSIS_KINDS and target is not None and target.type == "AnalysisTask" and target.id not in model.invalid:
            other = (target.data.get("analysis_type") or {}).get("kind")
            if other != kind:
                report.error("WORKFLOW_TARGET", f"a '{kind}' Task has a target of kind '{other}' [W5]", **where)


def _switched_on(items, on=True):
    """The UUIDs of the Tasks that are on, with every Workflow Group above them [W4]."""
    for item in items if isinstance(items, list) else []:
        if isinstance(item, dict):
            active = on and item.get("active", True) is not False
            if active and item.get("type") == "Task":
                yield item.get("id")
            yield from _switched_on(item.get("items"), active)


def _time(text: str) -> datetime | None:
    """The date and time with time zone, or None."""
    try:
        at = datetime.fromisoformat(text.replace("Z", "+00:00"))
    except ValueError:
        return None
    return at if at.tzinfo else None


def check_inputs(model: Model, report: Report, manifest: dict, checksums: dict[str, str]) -> None:
    """The input files of the Tasks, and whether the Structural Model follows them [W8, W9, W10].

    checksums holds the SHA-256 of every file in the package. An external file has the one of the manifest; whether the
    file itself still has it is checked with the external files."""
    current = {
        e["path"]: e.get("sha256") for e in manifest.get("external") or [] if isinstance(e, dict) and isinstance(e.get("path"), str)
    }
    listed = set(current) | {
        e["path"] for e in manifest.get("files") or [] if isinstance(e, dict) and isinstance(e.get("path"), str)
    }
    current.update(checksums)
    on = {uid for _, domain, data in model.files if domain == "workflow" and isinstance(data, dict)
          for uid in _switched_on(data.get("items")) if isinstance(uid, str)}
    latest = None
    for task in model.of_type("Task"):
        where = dict(file=task.file, path=task.path, uuids=[task.id])
        paths = task.data.get("input") or []
        for p in paths:
            if p not in listed:
                report.error("WORKFLOW_INPUT", f"input {p} is not listed in the manifest [W8]", **where)
        run = task.data.get("last_run") or {}
        if task.data["kind"] not in MODEL_KINDS or task.id not in on:
            continue
        if "input" in run:
            before = {i.get("path"): i["sha256"] for i in run["input"]}
            now = {p: current.get(p) for p in paths}
            if task.data["kind"] == "text" and "text" in task.data:
                now[None] = hashlib.sha256(task.data["text"].encode("utf-8")).hexdigest()
            changed = sorted(p or "text" for p in before.keys() | now.keys() if before.get(p) != now.get(p))
            if changed:
                report.warning(
                    "WORKFLOW_OUTDATED",
                    f"Task {task.data['number']} is out of date: {', '.join(changed)} changed since its last run [W10]",
                    **where,
                )
        if "structural_model" in run:
            at = _time(run["run_at"])
            if at is None:
                report.error("WORKFLOW_RUN_AT", f"run_at '{run['run_at']}' is not an ISO 8601 date and time with time zone [W6]", **where)
            elif latest is None or at >= latest[0]:
                latest = (at, run["structural_model"], task, where)
    model_now = checksums.get("structural/model.json")
    if latest and model_now and latest[1] != model_now:
        report.info(
            "WORKFLOW_MODEL_CHANGED",
            f"the Structural Model was changed after the last run of Task {latest[2].data['number']}; a new run may overwrite that [W10]",
            **latest[3],
        )
