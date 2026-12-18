# Working in this repository

This file is for Claude sessions. It records how the work on the format and its tools is organised, so that a new
session can continue without the history of earlier ones.

## What is where

- `specification/` is the OSMF specification. The normative text and `schemas/` are changed only on the owner's
  decision. Ideas go in `specification/proposals/` and as rows with status **Proposed** in the table "Proposed" at the
  end of `specification/decisions.md`.
- `tools/python/osmf_validator/` is the validator, `tools/python/osmf_generate/` the generator of Analysis Models and
  `tools/python/osmf_import/` the importers (IFC, Tekla).
- This repository holds the format and its tools only. The solver `osmf-solve`, its benchmarks, its validation report
  and its examples are in their own repository, `Bas-Wi/osmf-solve`, which has this repository as a submodule. Solver
  work, and work for one program or vendor (such as the IDEA StatiCa / CBFEM comparisons), goes there, not here.
- `tools/python/osmf_sheets/` is `osmf-sheet`: verification sheets (calculations with units, printed like a hand
  calculation) driven by a Design Check and the results of a solved package. `tools/python/SHEETS.md` describes the
  sheet language; the proposal is `specification/proposals/2026-12-verification-sheets.md`. It is the principle with
  two simple sheets (`osmf_sheets/library/`) and one solved example (`examples/sheets/`); further sheets are kept
  outside this repository. It does not depend on the solver.

## Commands (from `tools/python`)

- `python -m pytest -q` runs the tests of the validator, the generator and the importers.
- `python -m tests.examples` reports on the example packages.

## Rules

- Settings a program needs that the format does not have go in an extension of that program; when they belong in the
  format, in a proposal.
- Example packages must be valid: the tests run the validator on them.
- No pull request and no new repository without the owner asking.
- Text for the owner is Dutch; code, comments and the specification are English.
