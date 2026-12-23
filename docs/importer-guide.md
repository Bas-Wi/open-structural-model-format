# Importer Guide

**Status:** Informative. This guide is not part of the specification. Where it
differs from [`specification/`](../specification/), the specification wins.

This guide collects the rules that writers of importers from analysis programs
need and that the specification leaves to them. It started from the trial
import of 30 small 2D models from Oasys GSA, and was extended with the import
of a 3D arch bridge from GSA 8.5 with construction stages, shells, grid loads
and section modifiers. GSA record names are given as examples. The same
questions come up for every program.

## 1. Packages and Analysis Models

- A program model without separate members (only analysis elements) becomes an
  Analysis Model without Structural Model. This is allowed; keep the element
  and node numbers of the program [O14, O16].
- Each variant of the mesh is its own Analysis Model, for example a perfect and
  an imperfect geometry, or a 2D and a 3D calculation of the same structure
  [AM11].
- A program setting that restrains DOFs for the whole model (GSA `SPEC` with
  structure type `PLANE`) becomes `global_restraints` of the
  Analysis Model, not a support at every node ([`analysis-model.md`](../specification/analysis-model.md) §2.1).
- Construction stages of a mesh-only model are Structural States with deltas
  on the analysis objects, on **one** Analysis Model
  ([`analysis-model.md`](../specification/analysis-model.md) §9.1) [T11]. A
  stage that changes the property of elements (GSA analysis stage with a
  property swap) is a `replace` of `property` on each element; elements that
  enter or leave are `add` and `remove`. Do not write one Analysis Model per
  stage: the Cases of the stages could then not be combined [R17].
- A load that the program defines in space and distributes itself (GSA grid
  loads on a `GRID_PLANE`) is a Free Load on a Load Plane in
  `structural/model.json`, and the distributed loads are analysis Loads with
  `source` to it [AM13]. When the file does not hold the distributed loads,
  distribute them yourself, name the method in
  `generation.free_load_algorithm` and check the resultant [F6]. For GSA
  grid loads with span type `ONE` and angle 0 the load goes one way, along
  the grid x axis, to the elements on either side (lever rule).

## 2. Cases, Combinations and Envelopes

| In the program | In OSMF |
|---|---|
| Load case (GSA `LOAD_TITLE`) | Loadcase |
| Analysis case with its own load description, also with factors (GSA `ANAL`, "1.2L1 + 1.5L2") | Analysis Case in an Analysis Task, with `loads` = Loadcase × factor [R10] |
| Combination of results (GSA `COMBINATION`, "C1 + 0.84A2") | Combination |
| "A1 or A2" | `either` with two terms |
| "(0.3 or −0.3)A20" | `either` with two terms, factors 0.3 and −0.3 |
| "C11 to C13", envelope over cases | Envelope |

- An analysis case is always a Case, also when it is only a factored sum of
  load cases. For a nonlinear Task it must be, because there the loads act
  together in one calculation.
- A Combination that is a plain sum is not stored in the `.smr` [P15]. Store
  the results of the Cases and let the reader add them.
- A load case without a type (GSA `UNDEF`) gets `category` = `unknown` [L26].
  Map the other types to the nearest category, for example GSA `DEAD` to
  `permanent`.

## 3. Local axes

OSMF computes the local axes of a Beam from its nodes ([`conventions.md`](../specification/conventions.md) §4) [B25]:

- y = (Z × x) / ‖Z × x‖, horizontal;
- for a vertical member (‖Z × x‖ < 1e-6), y = +Y;
- z = x × y.

Programs agree on this for members that are not vertical. For vertical members
they differ:

| Program | Vertical member, x up | Difference from OSMF |
|---|---|---|
| GSA, RFEM, IDEA StatiCa | y = +Y | none |
| SAP2000, ETABS | axis 2 = +X, axis 3 = +Y; in OSMF terms y = −Y, z = +X | 180° about x |
| Tekla Structural Designer | y = +X | 90° about x |

In an Analysis Model without Structural Model, store the axes of the program
in `x_axis` and `y_axis`, including an orientation node or angle (GSA `EL`
fields), and keep the Section rotation 0 [AM12]. The offsets, local loads and
element results of the program are then in the stored axes, and nothing has to
be converted. The rest of this section applies only to an import as a
Structural Model.

- When the program axes differ from the OSMF axes by a rotation about x, add
  that rotation to the Section `rotation` of the Beam Property, so that the
  section stays in place, and turn the element results with it.
- An orientation node or angle in the program gives the program axes.
  Compute them, compare with the OSMF axes and store the difference as the
  Section rotation. In GSA, y points towards the orientation node, and the
  angle turns y and z right-handed about x.
- Check the axes on a few members of each direction before importing results.

## 4. Results

- Write results against the Analysis Model UUIDs, never solver numbers [P2].
- `node_reaction` is the force of the supports on the structure [P20]. Most
  programs report it so; check the sign on a support with a known load.
- Check the sign of `my` on a simple beam: with z up, the span moment is
  negative and dM/dx = `vz` [P5, B25]. An end-of-member equilibrium check
  against the reactions at the supports catches sign and axis errors.
- A program that reports a quantity for part of the entities (only the main
  nodes, only beam elements) writes `entity_index` [P19]. Do not fill the
  other rows with NaN: NaN means a value was expected and is missing [P11].
- In a geometrically nonlinear Case, element results are in the deformed
  element axes in most programs. Write `coordinate_system` = `element_deformed`
  [P21]. A program that reports them in the stored axes writes
  `element_local`. Find out which one the program does: in GSA the end forces
  differ from those in the stored axes by N × θ.
- The modes of a buckling or modal Case are sub-results `1/`, `2/`, … with
  `load_factor` or `frequency` (Hz) [R6, P22]. Do not add other attributes:
  readers ignore them with a `warning` [P23].

- Check whether the program writes element end forces as forces **on the
  element** or as section forces. GSA writes the forces on the element in its
  GWA output (`FORCE`, `MOMENT`): at the start (s = 0) all six change sign to
  become `beam_force`, at the end (s = 1) they stay. An equilibrium check at
  a node with three or more members shows the error at once.
- Element displacements in the program can be in local axes (GSA
  `DISP_ELEM`). `node_displacement` is always global [P5]. Use the node
  results.
- The forces in rigid links or constraint equations (GSA `LINK` elements) are
  `coupling_force` on the AnalysisCoupling, in global axes on the target node
  [P25]. Check the sign: it is the force of the coupling on the target node.
- Stresses of the program are not stored where they follow from the forces
  [P18]. The program may recover them differently, for example GSA with a
  shear stress that is constant per element [P24]. That is not a reason to
  store them.

## 5. Sections

| In the program | In OSMF |
|---|---|
| Box with web and flange thickness (GSA `STD%RHS%h%b%tw%tf`) | `rectangular_hollow` with `t_w` and `t_f` [M19] |
| T with the flange at the bottom (GSA `STD%IT`) | `t_section_inverted` [M20] |
| T with the flange at the top (GSA `STD%T`) | `t_section` [M20] |
| Thin-walled section of lines with thicknesses (GSA `GEO%L`) | `geometry` with `lines` [M21] |
| Catalogue profile (GSA `CAT%…`) | `library`, with the table values in `properties` [M5] |
| Section modifier (GSA `MOD_PROP`, `TO` a value or `BY` a factor) | `modifiers` with `value` or `factor` [M18] |

- Keep the shape and use `modifiers` for a changed property. Do not turn the
  Section into `explicit`: that loses the shape and the shear areas [M12].
- A thin-walled section of lines counts the overlap at the joints twice, as
  the programs do [M21]. Do not merge the lines into one polygon: A and I then
  differ by 0.1 to 0.2 % from the program.
- Check the section origin: GSA puts the member axis through the centroid,
  so a geometry Section imported from GSA has its origin at the centroid.
- Check every section by back-calculating EA and EI from a simple load case
  where you can.

## 6. Loads

- Beam Loads act on the member axis, the node line moved by the offsets
  [B26]. GSA does the same. Self-weight acts on the centroid line [B33]; in
  GSA the two are one line. A program that applies them on the
  node line needs an extra moment from the offset.
- A beam temperature load (GSA `TEMP_BEAM`) becomes a Beam Thermal Load with
  `dt`, and gradients as `dt_y` and `dt_z` in K/m.

## 7. Imperfections

Most programs store an imperfect geometry as moved node coordinates, without
saying how it was made. Import the perfect geometry when you can, and describe
the imperfection with an Imperfection object ([`calculations.md`](../specification/calculations.md) §7). Choose the kind in this order:

1. **`sway`**: the offsets are linear in the height, in one horizontal
   direction (an inclination φ). Check that the fit is exact.
2. **`bow`**: the offsets are zero at the member ends and follow a sine or a
   parabola along the member. On a Structural Model, use a List of Beams; on
   an Analysis Model only, use the chain of `beam2` elements of the member
   [R30].
3. **`shape`**: the offsets are a mode of a buckling or modal Case **that is
   in the same package, on the same Analysis Model, with its results**. Only
   then can a reader rebuild the offsets.
4. **`offsets`**: in every other case, for example when the shape is an
   analytic function rather than the computed mode, or when the mode comes
   from another model. This kind always works.

When the program gives both the perfect and the imperfect model, import the
perfect one as the Analysis Model and put the difference in the Imperfection.
Equivalent horizontal forces are ordinary Loads, not Imperfections.

## 8. Checking an import

- Run the reference validator on every package: `python -m osmf_validator
  model.smf` ([`tools/python/`](../tools/python/)).
- An import is clean when it gives no `error` and every `warning` is
  understood. A warning that something is missing from the program (for
  example the shear-area warning [M12] for sections without shear areas) is
  correct and should stay.
- Compare a few results with the program output by hand: a reaction, a
  displacement and the moment at a known location.
- For a larger model, check per Case: the total weight, the resultant of the
  loads against the sum of the reactions, the equilibrium of the end forces
  at the nodes, and EA and EI of each section back-calculated from the
  displacements. Where members with different offsets meet, the program
  output itself is often slightly out of balance; report it rather than
  correct it.

## 9. Tekla Structures (`.tekla`)

`osmf-import-tekla model.tekla model.smf` (`pip install brotli`) reads a model
shared from Tekla Structures. The file is a zip with `model.trb.br`, a
TrimBIM model. Trimble publishes no description of it; the layout was worked
out from one model of Tekla Structures 2023, and a file with another layout
is refused. Check every import with the log `model.import-log.json` that is
written next to the package.

| In the file | In the package |
|---|---|
| The file | Geometry Import with `format` `tekla` and the checksum of the file; the file is listed as `external` in the manifest |
| Part, bolt group, weld, rebar, pour | Geometry Object: GUID as `source_id`, kind as `class`, a checksum of properties, placement and solid |
| Flat part, thin compared with its width | Shell on the mid-plane, outline of the largest face, Shell Property per material and thickness |
| Other part with a constant cross-section | Beam through the centroid of the cross-section; the cut at mid-length is a geometry Section |
| PROFILE, PART_POS, CLASS_ATTR, GUID | `extensions.tekla` of the element |

Only parts whose MATERIAL_TYPE is asked for become elements (`--materials`,
default `STEEL`). Points closer than `--merge` (default 1 mm) share a Node.

What an importer of a physical model has to say and this one does:

- It makes no connections. Plates and bars end at each other's faces; welds,
  bolts and rivets join them. They are in the Geometry Model, not in the
  Structural Model. Rivets modelled as parts (profiles such as `D22`,
  `CAP35`) are recognised by their profile and stay Geometry Objects.
- Bent plates, plates without a constant thickness and bars whose volume
  differs more than 5 % from area times length are skipped and counted.
- The solids have no holes and no root radii. The area of a rolled profile is
  therefore 2 to 3 % less than that of the profile; the profile name is kept
  so that a Section from a library can replace the outline.
- The log compares area times length of every element with the VOLUME of
  Tekla (the gross volume) and gives the totals.

