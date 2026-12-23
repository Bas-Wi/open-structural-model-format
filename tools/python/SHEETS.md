# osmf-sheet: verification sheets driven by an OSMF model

`osmf-sheet` evaluates *verification sheets*: plain-text calculations with formulas and units that print like a
hand calculation (formula, the formula with the values filled in, result) and that take their input from an OSMF
package and its result files. A sheet is written once and run for every member of a Design Check and every Case or
Combination it names.

Status: a tool beside the format. The link to the format is the extension `osmf_sheets` on a Design Check; the
proposal to make it part of OSMF is [`specification/proposals/2026-12-verification-sheets.md`](../../specification/proposals/2026-12-verification-sheets.md).
Nothing in `specification/` or `schemas/` is changed by it.

## Commands

| Command | Does |
|---|---|
| `osmf-sheet run sheet.osheet [-o out.pdf] [--json out.json] [--set name=value]` | Evaluates a sheet on its own |
| `osmf-sheet attach in.smf out.smf --sheet s.osheet (--objects 1,2 \| --group G1) --combination NAME [--case NAME] [--envelope NAME] [--name NAME] [--set name=value]` | Adds a List, a Design Check with `osmf_sheets` and the sheet file to a package |
| `osmf-sheet check solved.smf [--check NAME] [-o out.pdf] [--json out.json] [--set name=value]` | Runs every Design Check with `osmf_sheets` of a solved package: one PDF per Design Check |

The exit code is 0 when every check holds, 1 when one does not or a line has an error.

## The sheet

A sheet is a UTF-8 text file, extension `.osheet`. One line is one item:

| Line | Meaning |
|---|---|
| `# Heading`, `## Subheading` | Heading |
| `@title …`, `@code …` | Title and code reference in the title block |
| `@precision 4` | Significant digits of the results (default 4) |
| `@page` | New page |
| `-- remark` | Not printed |
| `Description: name := expression` | Definition. The description is optional and printed in the left column. |
| `Description: name := expression in kNm` | Definition with a display unit |
| `Description: check a <= b` | Check. `a <= b` and `a >= b` also give a utilisation a/b (or b/a). |
| any other text | Text; `{name}` prints the value of `name` |

Expressions use `+ - * / ^ ( )`, comparisons, `and`, `or`, numbers with a unit in brackets (`355[MPa]`,
`628.4e3[mm^3]`, `10[kN/m]`), the functions `sqrt abs min max sin cos tan asin acos atan ln log10 exp` and
`if(condition, a, b)`, and the constant `pi`. Units: m, mm, cm, km, kg, g, t, s, min, h, d, K, N, kN, MN, Pa, kPa,
MPa, GPa, Nm, kNm, MNm, J, kJ, Hz, rad, deg, %, ‰, with powers (`mm^4`, `mm²`) and `/`. A sum of different
dimensions is an error.

A name like `M_c_Rd` prints as M with the subscript c,Rd; Greek names (`gamma_M0`, `epsilon`, `rho`, …) print as
the Greek letter. A result is printed in its display unit (`in …`), else in the unit of the first term of a sum,
else in the preferred unit of its dimension: mm, mm², mm³, mm⁴, kN, kNm, N/mm², kN/m.

### Values from the model

| Function | Value |
|---|---|
| `fem(quantity, component, reduce="absmax")` | A result of the checked object for the current input: every element with `source` = the object (node quantities: every node of those elements), every position. `reduce` is `absmax` (largest magnitude, positive), `max`, `min` or `extreme` (the signed value with the largest magnitude). Any quantity of the result file works, with the unit of its `units` attribute. |
| `section(key)` | A Section Property (`area`, `i_y`, …, computed for a parametric Section) or a dimension of the parametric shape (`h`, `b`, `t_w`, `t_f`, `r`, …) of the Beam Property of the object |
| `material(key)` | A `strength` value (`f_y`, `f_u`, `f_ck`, …) or a `properties` value (`elastic_modulus`, `density`, …) |
| `length()` | The length of the Beam |

The PDF prints, under each value from the model, where it came from: for `fem` the quantity, the element or node and
the position along the Beam where the extreme occurs, and the Case or Combination.

### Values given from outside

Every definition can be overridden by name: `--set gamma_M0=1.1`, or `given` in the Design Check extension. The
PDF marks such a value as given and prints what the sheet itself says.

## The Design Check

```json
{ "id": "…", "type": "DesignCheck", "number": 1, "name": "Staalliggers UGT",
  "inputs": [ { "combination": "…" }, { "case": "…" } ],
  "list": "…",
  "extensions": { "osmf_sheets": { "sheet": "extensions/osmf_sheets/staalligger-uls.osheet", "given": { "gamma_M0": 1.0 } },
                  "eurocode": {} } }
```

- The sheet is a file in the package under `extensions/osmf_sheets/` (domain `extension` in the manifest), or a
  path relative to the folder of the package.
- The objects are the resolved members of `list` (object, group, property and list terms).
- Each input is a Case (a Case with sub-results gives one input per sub-result), a Combination or an Envelope. A
  plain Combination is summed from its Cases, as a reader does [P15]. A Combination with choices and an Envelope are
  read from their stored extremes; their values are then not simultaneous, and the PDF says so.
- The sheet is evaluated per object and per input. The governing input is the one where a check fails, else the
  one with the largest utilisation. The PDF has an overview and the full sheet of the governing input per object;
  `--json` writes every value and check of every object.

## Library

`osmf_sheets/library/` holds sheets to start from (Dutch text):

| Sheet | Checks |
|---|---|
| `staalligger-uls.osheet` | Rolled I section, bending about y: classification of flange and web (class 1), bending (6.2.5), shear (6.2.6), shear buckling not governing, bending with shear (6.2.8). Section dimensions from a parametric `i_section` with `r`. |
| `staalligger-sls.osheet` | Largest vertical node displacement against L/n. |

## Limits

- `fem` takes the extreme over the whole object. A check that needs values at the same place (M and V at one
  section) takes the extremes together, which is safe but may be conservative. Values per position are planned.
- No vectors, tables or loops in a sheet; no user-defined functions.
- The formulas of a code are the responsibility of whoever writes the sheet. The test checks the link between
  model and sheet and the arithmetic, not a code.

## Validation

`examples/sheets/` holds a solved package (solved with `osmf-solve`, Bas-Wi/osmf-solve) and its result file: two
IPE 300 beams in S235, 6 and 8 m, under 1,35 G + 1,5 Q and G + Q, with a Design Check for each of the two library
sheets. `tests/test_sheets.py` runs the sheets on it and compares: the area,
shear area and plastic section modulus the sheet computes from the dimensions against the ArcelorMittal section
table; M_Ed, V_Ed and the deflection read from the results against qL²/8, qL/2 and 5qL⁴/(384EI); the utilisation and
the verdict against a hand calculation with the table values. The package is validated by `osmf-validate`.
