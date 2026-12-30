# Changelog

All notable changes to the OSMF specification, schemas and tools are listed here.
The format version follows SemVer [G8]: minor versions only add things, and a
reader refuses a file with a higher major version than it supports.

## [Unreleased]

Changes after the trial import of a 3D arch bridge from GSA 8.5 (4737 nodes,
beams, shells and links, two construction stages, grid loads, temperature,
Combinations and Envelopes).

### Breaking

- Springs: the DOF behaviour `lockup` with `travel_pos` and `travel_neg` is
  removed; it had the same relation as `gap` [K14] (#43). Replace
  `"behaviour": "lockup"` by `"gap"` and rename `travel_pos`/`travel_neg` to
  `gap_pos`/`gap_neg`.

- Sections: `rectangular_hollow` has `t_w` (webs) and `t_f` (flanges), both
  required, in place of `t` [M19]. Rename `t` to `t_w` and add `t_f` with the
  same value in existing files.

### Specification and schemas

- Results: quantity `beam_corner_stress`, the normal stress in the four corners of the
  rectangle around the Section of a Beam, in Combinations, Envelopes and traffic Cases
  [P35]. The extremes at the end of a member have fixed numbers from 1 (the largest `n`)
  to 20 (the smallest stress in the last corner) [P36]. An External File of kind
  `connection_envelopes` holds them for the members at a connection, with the forces that
  act in all of them at the same moment [P37]. Existing files do not change. A reader of
  before this change refuses a manifest with the new kind.
- Analysis Model: a coupling may have more than two `source_nodes`, with weights that add
  up to 1 [AM21], for a rivet that pulls at the plate around its hole and for a point inside
  an element. Existing files do not change. The validator checks the weights
  (`COUPLING_WEIGHTS`) and the place of the target node (`COUPLING_POSITION`, a warning). A
  reader of before this change refuses such a coupling.
- Shells and Solids: surface kind `torus` (`centre`, `axis_direction`,
  `major_radius`, `minor_radius`) [H3], for a fillet that runs round a corner, such
  as the notch of a weld round the rounded end of a plate. A reader of before this
  change refuses it.
- Shells and Solids: surface kind `patch` [H3], the surface of Coons between exactly
  four edges, for a surface that no other kind describes, such as a weld at a curved
  end of a plate. The schema checks the four edges and that there are no openings. A
  reader of before this change refuses it.
- Shells: a Shell Property may have `reinforcement`, the reinforcing steel of a slab or wall
  as a drawing gives it: layers per face with their direction, the cover of both faces and
  links, with rules that place the layers the same for every reader; a Shell may have its own
  in its place [H16]. It is for design checks and drawing; the stiffness does not change. The
  validator checks it (`REINFORCEMENT_MATERIAL`, `REINFORCEMENT_THICKNESS`).
- Sections: a parametric or geometry Section may have `reinforcement`, the reinforcing
  steel as a drawing gives it: bars per side (a count or a spacing), stirrups and cover,
  with rules that place the bars the same for every reader [M27]. It is for design checks
  and drawing; the Section Properties do not change, and steel in the stiffness stays
  `bars` [M14]. The validator checks it (`REINFORCEMENT_SHAPE`, `REINFORCEMENT_MATERIAL`,
  `REINFORCEMENT_PERIMETER`). Before this, OSMF-cad wrote the same object as
  `design_metadata.reinforcement`; readers of the suite still accept that place.
- Sections: `rectangular_hollow` may have `r_i`, the inner corner radius, for hot-finished
  sections (EN 10210-2); without it nothing changes [M26].
- Workflow: new optional domain `workflow` with the task tree of a project in
  `workflow/workflow.json`: Workflow Groups and Tasks in order, their last run,
  and the input a model was made from [W1–W10] (#51). New document
  `specification/workflow.md` and schema `workflow.schema.json`. The manifest has
  the domain `workflow` and the external file kind `input`; a validator of
  before this change reports both as an error. The validator checks targets,
  kinds and input files, and reports when the Structural Model does not follow
  its input or was changed after the last run (`WORKFLOW_TARGET`,
  `WORKFLOW_KIND`, `WORKFLOW_INPUT`, `WORKFLOW_RUN_AT`, `WORKFLOW_OUTDATED`,
  `WORKFLOW_MODEL_CHANGED`).

- Geometry Model: new object Alignment, an axis with stations: lines, arcs and
  clothoids in plan and a height profile with parabolic roundings [GM4, GM5]. A
  Carriageway may take its `axis` from a range of an Alignment, with `alignment`
  in place of `axis` [TR11] (#52). The validator checks the profile and the
  stations (`ALIGNMENT_PROFILE`, `CARRIAGEWAY_STATIONS`).

- Results: derived stresses (`s1`, `s2`, `s3`, `von_mises`, `tmax`) are not
  superposed. In Combinations, Envelopes and stages they follow from the summed
  components of one situation [P34] (#68). The earlier text also held for these
  components, and could give too low values.

- Loads: `dt` of a Solid Thermal Load is the temperature change at the centroid
  of the whole Solid; an analysis Load on one element has the value at the
  centroid of that element [L27] (#50).

- Beams: the self-weight of a Beam acts on its centroid line instead of on the
  member axis [B33]. Beam Loads stay on the member axis [B26]. This changes
  results only for Sections whose centroid is not at the Section origin.

- Analysis Model [AM20]: shape `pyramid13`, the quadratic pyramid in the order of
  the VTK quadratic pyramid, with the faces of `pyramid5`. It joins `hex20` to
  `tet10` in a quadratic hex-dominant mesh.

- Analysis Model [AM19]: the faces of the solid shapes (`tet4` to `pyramid5`)
  are numbered from 1 in the order of the VTK cell type, with their corners
  anticlockwise from outside, and the edges of a face as on a Loop. Solid
  Surface and Solid Edge Loads in the Analysis Model refer to faces and edges
  of analysis solid elements by these numbers; out of range is an error
  (validator: `ANALYSIS_FACE_RANGE`, `ANALYSIS_EDGE_RANGE`, also for Shell
  Edge Loads on analysis shell elements).

- Contact [K17]: new element Contact in `structural/model.json`
  (`contacts`): two Contact Surfaces of Shells and Solids, with `side`,
  Solid `faces` or a `region` (Loop of Nodes) for a part of a member,
  Coulomb `friction`, `stiffness`, `tolerance` and `sliding`. The Analysis
  Model file may hold `analysis_contacts`. New result quantity
  `contact_force`. New document `specification/contact.md` and schema
  `contact.schema.json`.

- Contact [K18]: a Contact Surface may hold Beams (`members`) and Shell
  edges (`edges`) as lines, with `offset` and `width`; `slave` and `master`
  may be the same surface (self contact); `sliding` `finite` is defined. An
  Analysis Contact Surface has `nodes` for a line of analysis nodes.

- Influence and traffic (#36): Analysis Types `influence` (unit load on a Load
  Plane at points, along a line or on a grid; results with a load-point axis)
  and `traffic` (most unfavourable placement of a Traffic Load Model, stored as
  extremes). New objects Carriageway, Vehicle and Traffic Load Model in
  `structural/model.json`; LM1 and LM2 are data [TR1–TR9]. New document
  `specification/traffic.md` and schema `traffic.schema.json`.
- Beams: element type `cable`, an elastic catenary with sag, and a Beam
  `cable` with `unstressed_length` or `pretension` [B28, B29] (#37). Linear
  calculations use the Ernst modulus; nonlinear ones the exact catenary. One
  `beam2` per cable with a `cable` column [AM16], the delta `change_cable`
  for shimming [T12] and the result quantity `cable_geometry` [P29].
- Structural States: without a Structural Model, deltas act on analysis
  objects: `add` and `remove` on analysis elements and couplings, `replace`
  with `field` = `property` on an analysis element, and `change_support` on
  an analysis node. One Analysis Model per State chain [T11].
- Analysis Model: without a Structural Model, the stored axes are
  authoritative and may be the program axes [AM12]; Load Planes and Free
  Loads may be stored with the distributed analysis Loads referring to them
  by `source` [AM13].
- Beams: Beam Loads act on the member axis, node + offset
  [B26].
- Sections: `modifiers` with a `factor` or a `value` per Section Property, for
  every definition [M18]; `t_section` has its flange at +z and the new
  `t_section_inverted` at −z [M20]; geometry Sections may have thin-walled
  `lines` (centre line and thickness, overlaps count twice) [M21].
- Results: new quantity `coupling_force` on the target node of a coupling
  [P25]; note that program stress recovery may differ from the stresses
  computed from `shell_force` [P24].

- Calculations: `nonlinear_static` has an optional `path_following` with
  load control, displacement control or arc length [R31] (#45). Nonlinear
  spring behaviours are iterated per Case also in `linear_static` and in
  linear stages, as in RFEM and GSA; superposition then does not hold, and
  loads that act together are one Case [R32] (#46). In `modal` and
  `linear_buckling` they act with their tangent stiffness [R33] (#46).
- Results: a static Case group has `completion`, `load_factor` and
  `max_load_factor`, and optionally a `path` dataset (load factor and control
  displacement per step) [P26] (#45); optional `springs_nonlinear` marks a
  Case for which superposition does not hold [P27] (#46). A reader that finds
  `completion` or `load_factor` missing takes `complete` and 1, with a
  `warning`.
- Analysis Model: shell elements may store `material_angle` from their
  `x_axis`, solid elements `material_axes`, so that a mesh without Structural
  Model keeps the material axes of orthotropic and stiffness Shells [AM14]
  (#47).
- Clarifications from the BridgeFEM solver: offsets, Section centroid and
  `element_local` Beam forces are in the axes after the Section `rotation`
  [B27] (#38); Section modifiers change the stiffness, not self-weight or mass
  [M22] (#39); a `beam2` without release columns takes the Beam Property
  releases at the ends that coincide with the source Beam [AM15] (#40); the
  `.smr` root attribute names and the entity list layout (fixed 36-byte
  NUL-padded text, any order, always read via `entity_index`) [P28] (#41);
  `external[].path` is relative to the folder that holds the package, also
  for an unpacked folder, with a recommended `.smr` name per Task [G17] (#42);
  `elastic_plastic`
  and `curve` have no history by default; `elastic_plastic` has an optional
  `history` for unloading with k and a permanent deformation over steps,
  stages and `initial_case` [K15] (#44).

### Tools

- Validator: a fast schema check with the optional package `jsonschema-rs`
  (`pip install -e "tools/python[fast]"`). A model of 100 000 rows takes 4 s
  instead of 96 s. The findings are the same with and without the package.

- `osmf-sheet`: verification sheets, calculations with units that print like a hand
  calculation, driven by a Design Check with the extension `osmf_sheets` and the
  results of a solved package. Two library sheets for steel beams and an example in
  `examples/sheets/`; described in `tools/python/SHEETS.md`. Proposal DC1–DC4.
- `osmf-sheet`: `section()` gives the values that `osmf-solve` calculates with again, with
  root and corner radii (#80). The sheet for steel beams takes the area of the web in
  EN 1993-1-1 (6.30) and says that lateral torsional buckling is not checked.
- `osmf-validate`: a wrong JSON type in a file gives findings and no longer stops
  the validator with a traceback. The rules leave out an object of which a value
  has a wrong type or a required key is missing; a rule that still fails gives the
  error `RULE_NOT_CHECKED` (#66).
- `osmf-validate` accepts the number of a Shell or Solid on its only analysis element,
  as [O16] asks; it reported `ANALYSIS_NUMBER` as an error. A number above the highest
  Structural Model number, which it accepted, is now a warning in that case. The only
  element of the slab in `analysis-model.example.json` has its number, 301.
- `osmf-validate` checks thirteen more error rules of the specification, on Cases,
  Tasks, stages, Combinations, Envelopes, Structural States, Beams, tapers and Constraints
  (`INITIAL_CASE_CYCLE`, `COMBINATION_CYCLE`, `COMBINATION_RANGE`,
  `COMBINATION_SUB_RESULTS`, `CASE_LOADCASE_TWICE`, `CASE_IN_TWO_TASKS`,
  `ENVELOPE_CYCLE`, `STAGE_CASE_TWICE`, `STAGE_STATE_ORDER`, `STATE_CYCLE`, `BEAM_NODES`,
  `TAPER_SECTIONS`, `CONSTRAINT_TARGET_TWICE`) (#65). Files that passed before can
  now give errors. The tapered Beam Property of `examples/beams.example.json` went
  from a library Section to a parametric one, against [B13]; both are parametric now.
- `osmf-validate` is faster on large models: references between schemas are
  resolved once, and the Tasks and Combinations of a Case are looked up in tables.
  `osmf-generate` finds the Nodes on a Beam faster. Unused code is removed;
  `osmf_import.tekla.write_package` no longer has the argument `source` (#71).
- `osmf-generate`: anchor slip of a Tendon without friction lowers the force by
  E·A·slip/L over its whole length; it had no effect (#69).
- `osmf-import-ifc` and `osmf-import-tekla`: points within the merge tolerance
  always share a Node, also on both sides of a rounding limit, and points further
  apart never do. Ends within 5 times the tolerance of a Node of another element
  are reported (#70).
- `osmf-import-ifc`: mapped items take their scale and a missing third axis into
  account; a non-uniform scale is skipped and reported; members with cuts are
  counted and reported (#70).
- The reference solver `osmf-solve` (`tools/python/osmf_solver`), its benchmarks,
  validation report and example library moved to their own repository,
  `Bas-Wi/osmf-solve`, with their history. This repository keeps the format, the
  validator, the generator and the importers; `osmf-solve` and `osmf-compare` are
  no longer installed from `tools/python`, and the extra `solver` is gone.
- `osmf-import-tekla` reads a model shared from Tekla Structures (`.tekla`, a TrimBIM model) into a Geometry
  Model (one Geometry Object per part, bolt group, weld, rebar and pour, with the GUID as `source_id`) and a
  Structural Model (flat plates as Shells, bars as Beams with their cross-section as a geometry Section), each
  element with `geometry_source` [GM1–GM3]. The layout of the file is not published; it was worked out from one
  model, and every import compares the volume per part with the VOLUME of Tekla. See `docs/importer-guide.md` §9.
- Validator: `source_id` of a Geometry Object is not taken for a reference when it has the form of a UUID, as a
  Tekla GUID has [GM2].
- Validator: checks deltas on analysis objects (target type, `property`
  of the right kind, one Analysis Model per State, no mixing with Structural
  Model deltas) [T11]; warns when a Combination or Envelope combines Cases of
  different Analysis Models, and when a Combination has no entity in common
  over its terms [R17]; checks zero-length Section lines [M21]; knows
  `coupling_force` [P25]; a shear area given by a modifier counts for [M12].
- Validator: checks `path_following` (control node in the Task's Analysis
  Model, control DOF not fixed) [R31]; checks `completion`, `load_factor`,
  `max_load_factor`, `springs_nonlinear` and `path` in `.smr` files, and warns
  when a Combination or Envelope uses an incomplete Case or a Combination sums
  a Case with nonlinear springs [P26, P27]; checks `material_angle` and
  `material_axes` on analysis elements and warns when a source Shell or Solid
  has material axes that the element lacks [AM14].

### Documentation

- Importer guide: stages without Structural Model, grid loads, program axes
  in a mesh-only model, GSA end forces on the element (sign at s = 0), local
  element displacements, link forces, section mapping and modifiers, loads on
  offsets, checks for large models.

## [0.9.0] - 2026-11-30

First frozen draft of the format, for testing in practice with importers and
exporters. All rules in it are Agreed decisions from
[`specification/decisions.md`](specification/decisions.md). Changes that follow
from the trial importers go into 0.x releases; 1.0.0 follows after the
practical tests.

### Specification and schemas

- Conventions: SI units, coordinate systems and local axes, naming, findings
  with `error`, `warning` and `info`, extensions and versioning.
- Core objects: UUIDs (version 7 preferred), numbering with number sequences
  and Analysis Model numbering, Group labels, Lists and their notation.
- Package: `.smf` ZIP with Deflate, compact JSON, manifest with checksums,
  external result files, Project Core with gravity and georeference.
- Structural Model: Nodes and Simple Supports; Beams (straight and arc,
  offsets, releases, taper); Shells and Solids with Plate Stiffness and
  thickness fields; Springs, Ground Springs on points, lines and faces,
  Spring Curves; Constraints and Mass; Materials (also orthotropic) and
  Sections; Tendons; Loadcases and Loads, including temperature profiles;
  Free Loads on Load Planes; Structural States as deltas.
- Analysis Model: generated mesh with nodes and elements as tables,
  couplings, mass, mapped Loads, generation settings and provenance.
- Geometry Model: references to imported source files such as IFC.
- Calculations: Analysis Tasks and Types (linear, nonlinear, staged with
  time, modal, response spectrum, buckling), Cases, Combinations,
  Envelopes, Scaled Modes and Design Checks.
- Results: `.smr` HDF5 layout, quantities and sign conventions, positions,
  Envelopes with governing configurations, storage with float32 and
  shuffle + gzip.

Added after the trial import of 30 small GSA 2D models:

- Analysis Model: `global_restraints` restrains DOFs at every analysis node,
  as GSA's structure type, for 2D models [AM11].
- Calculations: Imperfection objects of kind `sway`, `bow`, `shape` (for
  example a buckling mode) and `offsets`, chosen per Analysis Task with
  `imperfections` and copied into the Case snapshot [R28, R29].
- Results: optional `entity_index` per quantity, so a quantity can be stored
  for part of the entities without NaN rows [P19].
- Local axes of Beams and Springs written out as formulas, the same as GSA:
  y = Z × x (horizontal), +Y for a vertical member, z = x × y [B25].
- Results: a reaction is the force of the supports on the structure [P20];
  element results of a geometrically nonlinear Case are in the deformed
  element axes, `coordinate_system` = `element_deformed`, with x along the
  deformed chord and y, z as the program turns them [P21]; worked sign
  example for `my`.
- Loads: Loadcase `category` `unknown` for imports [L26].
- Calculations: a `bow` Imperfection may take a chain of `beam2` analysis
  `elements` instead of a List of Beams, for meshes without Structural Model [R30].
- Calculations: element results with Imperfections use the same local axes as
  without them (no separate rule).
- Results: a sub-result group has `load_factor` (buckling) or `frequency`
  (modal, Hz) [P22]; an unknown `.smr` attribute is kept and reported with a
  `warning` [P23].
- Sections: the shear-area warning comes once per `explicit` or `library`
  Section [M12].

### Examples

- Examples for every domain of one composite bridge, and a package with a
  manifest and Project Core.
- Fixed while building the validator: the Beams and Shell of
  `core-objects.example.json` used UUIDs that other examples use for Nodes;
  the stiffer-bearing variant in `structural-states.example.json` replaced a
  Spring Property with a Ground Spring Property (a stiffer Spring Property is
  added to `springs.example.json`); in `analysis-model.example.json` the
  slab element referred to a Shell Property that does not exist, and the
  analysis element numbers did not follow O16.
- The examples now form one complete bridge: every reference resolves. Added
  the bearing Nodes and the corner Nodes of the Shells and the Solid (a Shell
  takes its geometry from its Nodes), the temporary support of the
  construction stages, the List used by the Design Check, and the sources of
  the mapped Loads and coupling in the Analysis Model. The cantilever slab now
  lies next to the deck slab edge that its line hinge connects.
- The example manifest now has `format_version` 0.9.0.

### Tools

- Reference validator `osmf-validate` in [`tools/python/`](tools/python/),
  run on every pull request. After the GSA trial import it also:
  - Checks `entity_index`: integer, one entry per row, inside the entity list,
    no entity twice [P19].
  - Checks Imperfections (sway direction, `sub_index` of a `shape`, offsets
    against their Analysis Model, same Imperfections as the initial Case) and
    warns about Node Loads on a globally restrained DOF.
  - Checks `load_factor` and `frequency` of sub-results [P22] and warns about
    unknown `.smr` attributes [P23].
  - Warns once per Section without shear areas under a Beam of element type
    `beam` [M12].
  - Warns when the List of a `bow` holds members that are not Beams [R29, O8].

[0.9.0]: https://github.com/Bas-RWS/open-structural-model-format/releases/tag/v0.9.0
