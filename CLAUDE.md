# Working in this repository

This file is for Claude sessions. It records how the work on the solver is organised, so that a new session can
continue without the history of earlier ones.

## What is where

- `specification/` is the OSMF specification. The normative text and `schemas/` are changed only on the owner's
  decision. Ideas go in `specification/proposals/` and as rows with status **Proposed** in the table "Proposed" at the
  end of `specification/decisions.md`.
- `tools/python/osmf_validator/` is the validator. `tools/python/osmf_solver/` is the solver `osmf-solve`
  (branch `claude/solver`). `tools/python/SOLVER.md` describes what it calculates, its extension keys and its limits.
- `tools/python/osmf_sheets/` is `osmf-sheet`: verification sheets (calculations with units, printed like a hand
  calculation) driven by a Design Check and the results of a solved package. `tools/python/SHEETS.md` describes the
  sheet language; the proposal is `specification/proposals/2026-12-verification-sheets.md`.
- `tools/python/benchmarks/` holds the validation: every benchmark is a function that builds a package with
  `osmf_solver.builder.Builder`, solves it and returns checks made with `common.result` (value, target, tolerance,
  source). A module lists its functions in `BENCHMARKS`.

## Commands (from `tools/python`)

- `python -m pytest -q` runs the tests (about three minutes). The fast benchmarks are in `FAST` in
  `tests/test_solver.py`.
- `python -m benchmarks.run --json out.json [names]` runs the benchmarks (all of them: about 25 minutes).
- `python -m benchmarks.report out.json report.pdf [--gsa gsa.json --bridge bridge.json]` writes the validation
  report (Dutch).
- `python -m benchmarks.examples <folder>` writes the example library: per example a folder with the packages and a
  pdf (what is in it, how it works, how to run it, what must come out). Add an example by adding a tuple to
  `EXAMPLES` in `benchmarks/examples.py` and a text to `TEXT` in `benchmarks/report.py`.

## Rules

- A new capability comes with a benchmark against a published or independently derived value, a text in the report,
  a line in `SOLVER.md`, and where it fits an example. A reference that is the solver's own earlier output is not a
  validation.
- Tolerances say how well the model can agree with the reference; they are not widened to make a check pass. A
  comparison that is not a strict validation is named as such in the text.
- Settings the format does not have go in the extension `osmf_solver` (listed in `SOLVER.md`) and, when they belong
  in the format, in a proposal.
- Benchmark packages must be valid: the tests run the validator on them.
- No pull request and no new repository without the owner asking. The solver is to move to its own repository after
  the owner has reviewed it. The end goal is a C++ core; this Python solver is the reference to validate it against.
- Text for the owner (report, examples) is Dutch; code, comments, `SOLVER.md` and the specification are English.
