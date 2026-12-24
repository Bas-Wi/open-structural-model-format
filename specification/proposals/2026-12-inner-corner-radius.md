# Proposal: the inner corner radius of a hollow section, December 2026

**Status:** Proposed. Nothing in this file is part of OSMF until it is agreed. The specification files and the schemas are
unchanged. The decision ID below is in [`../decisions.md`](../decisions.md) with status Proposed.

`rectangular_hollow` has one radius, `r`, the outer one [M13, M19]. The programs take `r - t` for the inner radius: a wall of
constant thickness, which is right for cold-formed sections (EN 10219-2). Hot-finished sections (EN 10210-2) have an outer
radius of 1.5 t and an inner one of 1.0 t for their properties, so their corners hold more steel:

| Section, r = 1.5 t | inner radius r - t: A, I_y | inner radius 1.0 t: A, I_y | difference |
|---|---|---|---|
| SHS 60x60x8 | 15.53 cm², 68.0 cm⁴ | 15.95 cm², 69.7 cm⁴ | 2.7 %, 2.5 % |
| SHS 100x100x8 | 28.33 cm², 392.9 cm⁴ | 28.75 cm², 399.5 cm⁴ | 1.5 %, 1.7 % |
| RHS 200x100x10 | 54.27 cm², 2614 cm⁴ | 54.92 cm², 2664 cm⁴ | 1.2 %, 1.9 % |
| SHS 250x250x12.5 | 116.1 cm², 10 793 cm⁴ | 117.1 cm², 10 914 cm⁴ | 0.9 %, 1.1 % |

Today the calculation is on the safe side for such a section, and the exact values can be given as explicit `properties`.

**Proposal** [M26].

- `rectangular_hollow` gets an optional `r_i`: the inner corner radius, 0 ≤ r_i ≤ half of the smallest inner dimension.
- Without `r_i` the inner radius is `r` less the wall thickness, not less than 0, as the programs do now. Existing files keep
  their meaning.
- With `t_w` ≠ `t_f` and no `r_i` the thickness is the mean of both.
- Validation: A, I_y and I_t of hot-finished sections against the tables of EN 10210-2.
