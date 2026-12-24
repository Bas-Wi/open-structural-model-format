# Inner corner radius of a rectangular hollow section, December 2026

**Status:** Proposed [M26]; not part of OSMF until it is agreed. The decision ID is in [`../decisions.md`](../decisions.md).
From issue #84 of `osmf-solve`.

## The problem

`rectangular_hollow` has one optional radius, `r`, the outer corner radius ([`../materials-sections.md`](../materials-sections.md)
§3.3). The specification does not say which inner radius belongs to it. `osmf-solve` and OSMF-ui-core take r − t, a wall of the
same thickness in the corner. That is right for cold formed tubes (EN 10219-2). The tables of hot finished tubes (EN 10210-2)
are calculated with an outer radius of 1.5 t and an inner radius of 1.0 t, which gives more steel in the corners.

| Section, r = 1.5 t | | inner radius 0.5 t (now) | inner radius 1.0 t | table EN 10210-2 |
|---|---|---|---|---|
| RHS 200×100×8 | A (cm²) | 44.33 | 44.75 | 44.8 |
| | I_y (cm⁴) | 2200 | 2233 | 2234 |
| SHS 200×10 | A (cm²) | 74.27 | 74.92 | 74.9 |
| | I (cm⁴) | 4421 | 4470 | 4471 |

IFC has both radii (`InnerFilletRadius` and `OuterFilletRadius` of `IfcRectangleHollowProfileDef`); the importer now loses the
inner one.

## Proposal [M26]

- `rectangular_hollow` has an optional `r_i`, the inner corner radius (length, ≥ 0; 0 is a sharp corner).
- Without `r_i` the inner radius is max(0, r − (t_w + t_f) / 2). This writes down what the programs do now, so existing
  packages keep their results.
- `r_i` without `r`, or an `r_i` greater than half of the smaller inner dimension, is invalid (`error`).

*Example (RHS 200×100×8, hot finished):*
`{ "kind": "rectangular_hollow", "h": 0.2, "b": 0.1, "t_w": 0.008, "t_f": 0.008, "r": 0.012, "r_i": 0.008 }`

## What changes when it is agreed

- The text and the table in `materials-sections.md` §3.3, the schema, and a check in the validator.
- The IFC importer writes `r_i` from `InnerFilletRadius`.
- OSMF-ui-core (`src/io/Sections.cpp`, also the drawing) and `osmf-solve` (`sections.py`, and the fibres in `fibre.py` and
  `fibre.cpp`), with a benchmark against the tables of EN 10210-2.

Until then the values of the table can be given as an explicit or library Section.
