# Proposal: verification sheets for Design Checks, December 2026

**Status:** Proposed. Nothing in this file is part of OSMF until it is agreed. The specification files and the
schemas are unchanged. The decision IDs below are in [`../decisions.md`](../decisions.md) with status Proposed.

The tool `osmf-sheet` (`tools/python/osmf_sheets`, described in
[`tools/python/SHEETS.md`](../../tools/python/SHEETS.md)) already does what is proposed here, with the extension
`osmf_sheets` on a Design Check. Each proposal says which extension key it would replace.

## 1. Why

A Design Check today holds the objects to check, the results to check them for and a code extension, and the full
model is "planned for a later version" [R9]. What an engineer hands in is a calculation that can be read and
checked by hand: formulas, the values filled in, the result, and where each value came from. Programs make these
with their own, closed formats. When the calculation itself is part of the package, it travels with the model and
the results, and any program can run it again on new results.

## 2. Verification Sheet [DC1]

A Verification Sheet is a text file in the package under `calculations/sheets/<name>.osheet` (UTF-8), listed in the
manifest with the domain `calculations`. Its language is defined in a separate document, `sheets.md`, with:

- one item per line: heading, text, definition (`name := expression`, optional description and display unit),
  check (`check a <= b`), and a few directives (`@title`, `@code`, `@precision`, `@page`);
- numbers with units in brackets (`355[MPa]`), the units of [`conventions.md`](../conventions.md) §3 and their
  usual multiples; a sum of different dimensions is an error;
- a fixed set of functions (`sqrt`, `abs`, `min`, `max`, trigonometry, `ln`, `exp`, `if`);
- the model functions of §3.

Names of definitions are the interface of a sheet: values can be given for them from outside (§4).

*Open point:* whether the sheet language needs tables (look-up of a buckling curve) and user functions in the first
version. The tool has neither; a buckling curve can be written with `if`.

## 3. Values from the model [DC2]

A sheet reads the model only through four functions, evaluated for the checked object and the current input:

| Function | Value |
|---|---|
| `fem(quantity, component, reduce)` | A result quantity of [`results.md`](../results.md) §4 (or one an extension adds), over the analysis entities with `source` = the object (node quantities: the nodes of those elements), reduced by `absmax`, `max`, `min` or `extreme` |
| `section(key)` | A Section Property or a dimension of the parametric shape of the object's Section |
| `material(key)` | A key of `strength` or of `properties` of the object's Material |
| `length()` | The length of the Beam |

A reader that runs the sheet MUST record, per value from the model, the entity and the position of the extreme and
the input it came from. Because any quantity can be named, the connector utilisation and plastic strains that the
solver work adds (see the CBFEM branch) can be checked by a sheet without a change to this proposal.

*Open point:* `fem` takes the extreme over the whole object. For an interaction (M with V or N at one section) a
form that evaluates the sheet per position along the Beam is needed. Proposed for a later step: `reduce="each"`,
which makes the sheet run per position and keeps the governing one.

## 4. Design Check with a sheet [DC3]

A Design Check gets the optional properties:

| Property | Type | Description |
|---|---|---|
| `sheet` | string | Path of a Verification Sheet in the package |
| `given` | object | Values for names of the sheet, each a number in SI units or a text with a unit (`"1.1"`, `"355[MPa]"`) |

Rules:

- With `sheet`, the code extension of [R9] is no longer required: the code content is in the sheet (`error` stays
  for a Design Check with neither).
- The sheet is evaluated per member of `list` and per input. An input is a Case (each sub-result separately), a
  Combination or an Envelope, as a Member of an Envelope [R16]. A plain Combination is summed from its Cases [P15].
  A Combination with choices and an Envelope give extremes per component that are not simultaneous; the result
  says so.
- The governing input of an object is one where a check does not hold, else the one with the largest utilisation.
  The utilisation of a check `a <= b` is a/b.
- A name in `given` that the sheet does not define is a `warning`.

Replaces the extension keys `osmf_sheets.sheet` and `osmf_sheets.given`, and the place `extensions/osmf_sheets/`.

## 5. Results of a Design Check [DC4]

The outcome is stored next to the package like other results, as a JSON file `<package>_check<number>.json`
referenced from the manifest as an External File with a new `kind` `check_results`. Per object: the governing input,
the utilisation, whether every check holds, and every value of the sheet with its unit. A printed sheet (PDF) is a
view of this file and is not part of the format.

*Open point:* whether the check results belong in the `.smr` file instead, as a group `checks/<design check id>`.
A JSON file is easier to read for the tools that print or summarise checks; the `.smr` keeps all results together.

## 6. Example

The benchmark `steel_beams_sheet` (`tools/python/benchmarks/sheets.py`) builds two IPE 300 beams with a Design
Check for 1,35 G + 1,5 Q and one for G + Q, each with a sheet from `tools/python/osmf_sheets/library/`. The
example library has it as "Rekenblad gestuurd door het model: twee staalliggers", with the PDFs.
