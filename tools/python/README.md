# OSMF reference validator

`osmf-validate` checks OSMF packages and result files against the
specification and the JSON Schemas of this repository. It is a reference: it
shows how the rules of the specification are meant, and it is run on the
examples on every pull request.

## Install and run

```sh
pip install -e "tools/python[fast]"  # from the root of the repository; without [fast] a large model takes minutes
osmf-validate project.smf            # a package; its .smr files are found via the manifest
osmf-validate project/               # an unpacked package (a folder with manifest.json)
osmf-validate results.smr            # a result file on its own
osmf-validate model.json calc.json   # loose domain files, checked together as one model
osmf-validate project.smf --format json
```

The schemas are read from `schemas/` in the repository. Pass `--schemas DIR`
or set `OSMF_SCHEMAS` to use others. The exit code is 1 when there is at least
one `error`, otherwise 0.

With the package `jsonschema-rs` (the extra `fast`) the schema check is compiled: a model of 100 000 rows takes 4 s
instead of 96 s. It only says which objects are valid; `jsonschema` looks at the others and writes the messages, so the
findings are the same with and without it.

Loose JSON files are treated as fragments of a model: a reference to an object
that is in none of the given files is a `warning`, not an `error`, unless
`--strict-refs` is given. In a package, it is always an `error`.

## Findings

Each finding has a severity (`error`, `warning`, `info`), a stable code, the
file and JSON path, the UUIDs involved and a text, as in
[`conventions.md`](../../specification/conventions.md) §8. The decision IDs in
brackets point to [`decisions.md`](../../specification/decisions.md).

## What is checked

| Area | Checks |
|---|---|
| Package | ZIP readable, Deflate per file, `manifest.json` against its schema, `format_version` major not higher than 0, every listed file present and every file listed, SHA-256 checksums, domain paths and one file per domain, `analysis/<UUID>.json` named after its Analysis Model, `project` matches `project.json`, extension namespaces declared |
| External files | Present next to the package, checksum, `cases` for result files, each Case in at most one file, listed Cases exist and have the right type, plain Combinations not stored [P15] |
| Schemas | Each domain file against all schemas of its domain; each row of the mesh tables against `AnalysisNode` or `AnalysisElement`; unknown top-level keys and columns (`warning`) |
| Identity and references | UUIDs unique in the package [O1]; every reference resolves and points to an object of an allowed type, also in List terms and `replace` deltas; in an Analysis Model file, nodes and elements refer to analysis nodes and elements; a missing `geometry_source` target is a `warning` |
| Numbering | `number` present and unique per number sequence (one element sequence, per type, per Load type, per Analysis Model) [O3, O14, O15]; Analysis Model numbers follow the Structural Model [O16] |
| Lists | No cycles; a `group` term whose label no element uses (`warning`) |
| Analysis Model | Column lengths; nodes per shape; no repeated node; `spring2` with exactly one of `property` and `dofs`; keys that only some shapes have; `thickness` per node; Property type per shape; local axes present, unit and perpendicular within 1e-6; coupling weights |
| Specification rules | Orthotropic Material: no isotropic constants, positive-definite compliance [M17]; Plate Stiffness: symmetric and positive definite, `alignment` (`warning`) [H15]; Node Loads on a globally restrained DOF (`warning`) [AM11]; Imperfections: sway direction, `sub_index` and Analysis Model of a `shape`, offsets against their Analysis Model, same Imperfections as the initial Case [R28, R29] |
| Calculations | A Loadcase once per Case; a Case in one Task and in one stage; the States of successive stages follow one branch [R12]; no cycle of initial Cases [R14]; Combinations: f_min ≤ f_max, no Case with sub-results as a term [R24], no reference to itself; no Envelope that refers to itself [R5] |
| Structural Model | No cycle of `parent` in Structural States [T2]; different, not coinciding end Nodes of a Beam; Sections of the same definition and shape kind in a taper [B13]; the same DOF of the same Node, Beam or Shell edge not the target of two Constraints [C7] |
| Alignments | Profile Points in order, enclosing the axis, with roundings that fit [GM5]; the stations of a Carriageway on its Alignment [TR11] |
| Workflow | A calculation Task has an Analysis Task of its own kind as target [W5]; unknown kinds (`warning`); input files listed in the manifest [W8]; input changed since the last run (`warning`), Structural Model changed since the last run (`info`) [W10] |
| Results (`.smr`) | Root attributes, entity lists of lowercase UUIDs that exist in the Analysis Model, Case attributes and snapshot, known quantities with the fixed components, coordinate system and location type, value shapes, float32/float64 and int32, chunked with shuffle + gzip [P14], Beam positions 0 to 1, no infinity, NaN (`warning`) [P11], `beam_section` and `beam_force` at the same Beam positions [P17], Envelope `values`, `governing` and `configurations` [P10, P13], Cases in the file match the manifest |

An object with a value of a wrong JSON type or without a required key is reported
by the schema check, and the rules above are not applied to it. A rule that still cannot handle the data gives the `error`
`RULE_NOT_CHECKED`.

Not yet checked:

- geometric rules (coincident Nodes that are not the ends of one Beam, arcs,
  Shell outlines);
- Structural State deltas against element types;
- the State and the Analysis Model of an initial Case against those of the
  Task [R20], and the `structural_state` of a staged Task against its last stage;
- the topology of the two Sections of a tapered `geometry` Section [B13];
- Constraints whose targets share only some nodes, such as a Beam and its end
  Node, and target DOFs with a Simple Support [C7];
- whether stored `shell_stress` was needed [P18];
- the contents of extensions.

This list holds what is known to be missing; it was not derived from every
`error` in the specification.

## Assumptions about `.smr`

[`results.md`](../../specification/results.md) does not yet fix a few names.
Until it does, the validator assumes:

- The root attributes are named `format_version`, `project`, `file`,
  `generator` and `created`, as in the manifest. Missing ones are a `warning`.
- `entities/<UUID>` is a dataset of 36-character text, or a group with one
  such dataset.
- Row *k* of `values` is entity *k* of the entity list, unless the quantity has an `entity_index` [P19].
- A Case in State 0 has no `structural_state` attribute, because State 0 has
  no UUID.
- Axis 1 of `values` of `beam_force` and `beam_section` is the Beam position.

## Tests

```sh
cd tools/python
pip install -e ".[test]"
python -m pytest                 # unit tests and the examples
python -m tests.examples         # report on the examples only
```

The examples are the parts of one bridge, spread over files per domain. Each is
checked against the schemas that [`examples/README.md`](../../examples/README.md)
names for it, and all of them together as one model. Together they must give no
finding at all, not even a warning, so that every reference in the examples
resolves.

`tests/minimal.py` builds a small, complete package with a result file; the
tests change it to check that each rule is found.
