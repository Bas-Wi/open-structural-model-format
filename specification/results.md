# OSMF Results

**Status:** Draft. All rules restate Agreed decisions from [`decisions.md`](decisions.md). The decision IDs are given in brackets.

Result values are always stored in external result files, whatever their size [P1]. They are HDF5 files with the extension `.smr`, next to the package [G3]. The description of each result is stored only in the `.smr` file, as attributes. The JSON of the package holds no result objects. The manifest records which Case is in which file, with a checksum [P8, G4a].

## 1. File layout

```
/                                   root attributes [G4]
├─ entities/<analysis-model-UUID>/  entity list of one Analysis Model
├─ cases/<case-UUID>/               one Analysis Case
│   ├─ [1/, 2/, …]                  sub-results, only when they exist [R6]
│   └─ <quantity>/                  positions, values
└─ envelopes/<UUID>/                Envelope, Combination with choices or Scaled Modes
    ├─ configurations
    └─ <quantity>/                  positions, values, accompanying, governing
```

- The root attributes are the format version, project UUID, file UUID, generator and creation date [G4]. They are named `format_version`, `project`, `file`, `generator` and `created` (ISO 8601 date and time, UTC), all text [P28].
- An entity list holds the UUIDs of the Analysis Model nodes, elements and, for `coupling_force`, couplings as 36-character text. It is stored once per file. Datasets index into it [G4, P2].
- The entity list of an Analysis Model is one dataset `entities/<analysis-model-UUID>`: a one-dimensional array of fixed-length text of 36 bytes, padded with NUL (HDF5 `H5T_STR_NULLPAD`), holding lowercase UUIDs [P28]. A reader SHOULD also accept variable-length text. The order of the list is the writer's: a reader always goes through `entity_index` (§3.1) and never assumes an order. *Example:* a writer may list the nodes, then the elements, then the couplings, each in the order of their table.
- Results refer to Analysis Model UUIDs, never to solver numbers [P2].
- By default there is one `.smr` file per Analysis Task. Combinations and Envelopes may use their own file [G4a].

## 2. Case group

`cases/<case-UUID>/` has these attributes [G4, P2]:

| Attribute | Content |
|---|---|
| `label` | Name of the Case |
| `task`, `analysis_model`, `structural_state` | UUIDs, as in the snapshot of the Case [R19] |
| `analysis_type` | The `kind` of the Analysis Type |

A response spectrum Case is stored as a Case group with the peak values, all ≥ 0 [R26].

An `influence` Case group holds `load_points` and the attributes `unit_load` and `direction`, and its quantity `values` have a leading load-point axis [TR3]. A `traffic` Case group holds extremes as §6, with its own `configurations` [TR8]. See [`traffic.md`](traffic.md) §1.1 and §5.1.

A static Case also has these attributes [P26, P27]:

| Attribute | Analysis type | Content |
|---|---|---|
| `completion` | `nonlinear_static`, required; `linear_static` and `staged` with nonlinear DOF behaviours of springs, required | `complete`, `limit_point`, `incomplete` or `not_converged`; see below |
| `load_factor` | `nonlinear_static`, required | The load factor λ of the stored results: 1 when `complete` ([`calculations.md`](calculations.md) §3.2.1) |
| `max_load_factor` | `nonlinear_static`, required with `limit_point` | The largest λ reached along the path: the limit load factor. Otherwise optional; it is never below `load_factor`. |
| `springs_nonlinear` | `linear_static`, `nonlinear_static`, `staged`; optional | Integer 1 when at least one nonlinear DOF behaviour of a spring does not act with its stiffness k in the stored result, else 0 [P27]. For a `curve`, k is the stiffness of §3.3 of [`calculations.md`](calculations.md) at zero deformation. 1 means that superposition does not hold for the Case. |

`completion` is [P26]:

- `complete`: λ = 1 was reached; for `linear_static`, the spring iteration converged.
- `limit_point`: λ passed or reached a maximum below 1, and the path did not reach λ = 1.
- `incomplete`: the path stopped at `target` or `max_steps` before λ = 1, without a limit point.
- `not_converged`: a step did not converge before λ = 1 and no limit point was found. A solver that cannot tell a limit point from a step that does not converge writes `not_converged`.

Other than `complete`, the stored results are those of the last converged step, or for `linear_static` of the last iteration. A writer MUST write the required attributes. A reader that finds `completion` or `load_factor` missing takes `complete` and 1, and reports a `warning`, so that older files stay readable. A value of `completion` outside the list, or a `load_factor` that is not a finite number, is invalid (`error`).

With a control DOF ([`calculations.md`](calculations.md) §3.2.1), a `nonlinear_static` Case group MAY hold a dataset `path`: float array steps × 2, one row per converged step in order, starting at (0, start value), with λ and the displacement of the control DOF in m or rad [P26]. It has the storage of §3 and the attribute `components` = `load_factor u`. A `path` in a Case without a control DOF gives a `warning`.

### 2.1 Sub-results

A Case with sub-results ([`calculations.md`](calculations.md) §1) has a group `1/`, `2/`, … per sub-result, numbered as the `sub_index` [R6]. The quantity groups are inside it. A sub-result group has these attributes [P22]:

| Attribute | Analysis type | Content |
|---|---|---|
| `load_factor` | `linear_buckling`, required (`error`) | Critical load factor of the mode: the factor on the `loads` of the Case at which the mode buckles. Dimensionless; negative when the mode buckles under the reversed loads. |
| `frequency` | `modal`, required (`error`) | Natural frequency of the mode in Hz. |

An attribute of the other analysis type, or a sub-result group in a Case without sub-results, gives a `warning`.

A Combination without ranges, `either`, Scaled Modes or a response spectrum Case is a plain sum. Its results MUST NOT be stored (`warning` if they are, and the stored values are ignored) [P15]. A reader computes them by superposition from the Case results: the sum of factor × Case value, per entity, position and component ([`calculations.md`](calculations.md) §4.2). The Cases may be in different `.smr` files.

This holds for components that are linear in the loads. Derived stresses, the components `s1`, `s2`, `s3`, `von_mises` and `tmax` of `shell_stress` and `solid_stress`, are never added [P34]:

- They are calculated from the summed `sx`, `sy`, … of one situation. *Example:* a bar with +P in one Case and −P in another has no stress in their sum, while adding the von Mises stresses would give twice the stress of one Case.
- In a Combination with ranges or choices and in an Envelope (§6), their extremes are those over the situations: per situation the components are summed first, and the derived stress follows from them. `governing` refers to that situation. In a staged calculation they follow from the total components after the stage.
- Where the components of a term do not occur at the same time, as the extremes of a `traffic` or `response_spectrum` Case, the derived stresses have no value (NaN) [P11].
- A program that does not search all situations of a Combination, because there are too many, reports that the extremes of the derived stresses may be exceeded (`warning`).

## 3. Quantity group

Each quantity group holds [G4, P2]:

| Item | Content |
|---|---|
| `values` | float32 array by default, float64 allowed: entities × [positions] × components. Chunked, with the shuffle filter and gzip compression [P14]. |
| `positions` | Optional: Beam positions, section points or shell layers; see §5 |
| `entity_index` | Optional: 32-bit integer array with one entry per row of `values`, see §3.1 [P19] |
| attribute `components` | The component names, in the order of the last axis |
| attribute `units` | The SI unit of each component, for information only. Values are always in the units of [`conventions.md`](conventions.md) §3 [U1]. |
| attribute `coordinate_system` | `global`, `element_local`, `element_deformed` or `node_local` [P2, P21] |
| attribute `location_type` | `node`, `element_node`, `element_centroid`, `beam_position` or `evaluation_point` [P3] |
| attribute `entities` | The Analysis Model UUID of the entity list |

### 3.1 Entity index

Without `entity_index`, row *k* of `values` belongs to entity *k* of the entity list, and the rows cover the list from its start [P19]. With `entity_index`, row *k* belongs to entity `entity_index[k]` (0-based position in the entity list). This stores a quantity for only part of the entities, for example `beam_force` for the beam elements only, or `node_displacement` for the nodes that a program reports.

- `entity_index` is one-dimensional, with as many entries as `values` has rows (`error`). Each entry is a valid position in the entity list and occurs at most once (`error`).
- An entity that has no row has no value for this quantity in this Case. This is not a missing value and gives no finding. NaN keeps its meaning of [P11]: an entity that was expected but has no value.
- In an Envelope or Combination group, `governing` has the same rows as `values`.

### 3.2 Unknown attributes

The attributes of the root, a Case group, a sub-result group and a quantity group are the ones this chapter lists. Any other attribute is unknown: a reader keeps it, ignores it and reports it with a `warning` [P23].

Element-node values are stored unaveraged. Averaging at nodes is postprocessing [P4].

Storage of every dataset [P14]:

- The value type is float32 by default. A writer MAY use float64 for a dataset that needs more than about 7 significant digits. A reader MUST accept both.
- Every dataset is chunked and compressed with the HDF5 shuffle filter followed by gzip (deflate), level 1 to 9. Both filters are part of every HDF5 library. Another filter may not be readable everywhere (`warning`).
- Integer datasets (`governing`, `entity_index`) are 32-bit integers with the same filters.

An entity without a value, for example in a Combination over different Analysis Models [R17], has NaN. The application reports it with a `warning` [P11].

## 4. Quantities

The names are short and follow the components of the Loads [P9, L17]:

| Quantity | Components | Location | Axes |
|---|---|---|---|
| `node_displacement` | `ux uy uz rx ry rz` | node | global [P5] |
| `node_reaction` | `fx fy fz mx my mz` | node | global [P5] |
| `beam_force` | `n vy vz mt my mz` | Beam positions | element local [P5] |
| `beam_corner_stress` | `c1 c2 c3 c4` | Beam positions | element local [P35]; see §4.2 |
| `beam_section` | `sx ex epl` | Beam positions × section points | section axes [P5a] |
| `spring_force` | `fx fy fz mx my mz` | element | element local [P5, K6] |
| `spring_deformation` | `dx dy dz rx ry rz` | element | element local [P5, K6] |
| `shell_force` | `nx ny nxy mx my mxy qx qy` | element node or centroid | element local [P6] |
| `shell_stress` | `sx sy txy s1 s2 von_mises` | element node or centroid × layers | element local [P6] |
| `solid_stress` | `sx sy sz txy tyz tzx s1 s2 s3 von_mises tmax` | element node or centroid | global [P7, V4] |
| `solid_strain` | `ex ey ez gxy gyz gzx` | element node or centroid | global [P7] |
| `coupling_force` | `fx fy fz mx my mz` | node (the `target_node`) | global [P25] |
| `cable_geometry` | `sag length` | element | – [P29] |
| `contact_force` | `fn ft1 ft2 pressure opening` | node (of the slave surface) | normal and tangents of the master surface [K17]; see [`contact.md`](contact.md) §4 |

Sign conventions:

- Beam forces act on the cut face with outward normal +x. They are positive in the positive local directions, so `n` > 0 is tension [P5]. With `element_local`, the local y and z are those after the Section `rotation`, so `my` and `mz` are about the Section axes [B27].
- A reaction is the sum of the Simple Support and the Ground Springs at the node [P5]. A global restraint of the Analysis Model gives no reaction [AM11].
- A reaction is the force and moment that the supports exert **on the structure**, in global axes [P20]. *Example:* a load of −10 kN in Z on a cantilever gives `fz` = +10 kN at the fixed end; a tip load of −10 kN at 4 m gives `my` = −40 kN·m there.
- With the local axes of [`conventions.md`](conventions.md) §4, a positive `my` gives tension at the +z side. A sagging beam along +X (z up) therefore has a negative `my` in the span and a positive `my` over an inner support, and dM/dx = `vz` [P5, B25].
- Spring deformation is u_J − u_I in local axes, positive for elongation. Ground Spring deformation is the node displacement along the local axis [K6].
- `beam_section` is required for Nonlinear static with material nonlinearity and optional otherwise [P5a]. In a Case, `beam_section` and `beam_force` have the same Beam positions, so that each section point has one set of Beam forces [P17].
- `sx` of `beam_section` and `sx`, `sy` of `shell_stress` include the self-equilibrating stress of a temperature profile ([`loads.md`](loads.md) §2.4) [L24, L25]. The principal and Von Mises stresses are computed from these totals.
- In a Case with geometric nonlinearity (`nonlinear_static` with `geometric`, or a nonlinear stage of a `staged` Task with `geometric`), element results are given in the **deformed element axes** and the quantity has `coordinate_system` = `element_deformed` [P21]. Local x runs along the deformed chord from I to J; local y and z turn with the element as the program computes them. The spec does not fix that rotation: programs differ in it only by terms of second order. A program that gives the results in the stored axes writes `element_local`; a reader then knows which axes apply.
- `coupling_force` is the force and moment that an AnalysisCoupling exerts on its `target_node`, in global axes, with the moment about the target node [P25]. Its entities are the couplings, and `location_type` is `node`. The source nodes receive the opposite force, distributed by the coupling. *Example:* a rigid link from a bearing node (source) to the deck (target) that carries 2 MN of the deck down to the bearing has `fz` = +2 MN under a downward load.
- `cable_geometry` is optional, for `beam2` cable elements ([`beams.md`](beams.md) §3.5) [P29]. `sag` is the largest distance in m between the deformed cable and the straight line between its deformed ends; `length` is the stretched length of the cable in m. In a linear Case both are those of the reference state, because the cable is a bar there.
- Warping bimoment, Solid plastic strain, energy and damage are stored in an extension [P5, P7].

### 4.1 Shell stresses from Shell forces

Where the stresses of a Shell follow exactly from its forces, `shell_stress` is not stored [P18]. In a Case, `shell_stress` MUST NOT be stored (`warning` if it is) when every shell element meets all of these conditions:

- The Case is not a response spectrum Case (a peak stress is not the stress of the peak forces), and its analysis has no material nonlinearity.
- The Shell Property has no `stiffness` [H15].
- No Shell Thermal Load with a `profile` acts on the element in the Case [L25].

Otherwise `shell_stress` is stored for every shell element, as before.

A reader computes the stresses at a layer position ζ (−1 bottom, +1 top, §5) from `shell_force` and the thickness t at that location, the `thickness` of the analysis element or else of the Shell Property:

- `sx` = `nx`/t + 6 ζ `mx`/t², `sy` = `ny`/t + 6 ζ `my`/t², `txy` = `nxy`/t + 6 ζ `mxy`/t².
- `s1`, `s2` are the principal stresses of (`sx`, `sy`, `txy`), with `s1` ≥ `s2`. `von_mises` = √(`sx`² − `sx`·`sy` + `sy`² + 3 `txy`²).

`shell_force` is about the middle surface of the plate, after alignment and `offset` [H8]. A positive `mx` gives tension at the +z face [P18].

*Note:* a program may recover its stresses in its own way, so its stress output can differ locally from the stresses computed here [P24]. GSA, for example, gives a membrane shear stress that is constant per element (the centroid value), while `nxy` varies over the element nodes. `shell_force` is leading. In a test with a GSA bridge deck, `sx` and `sy` matched to 1e-5, and the Von Mises stress differed by 0.3 % (median) to 7.7 % (95th percentile), more where the stress is low.

### 4.2 Stresses in the corners of a Beam

`beam_corner_stress` is the normal stress in Pa in the four corners of the rectangle around the Section of a Beam, positive for tension [P35]:

| Component | Corner, in the axes of the Section |
|---|---|
| `c1` | −y, −z |
| `c2` | +y, −z |
| `c3` | −y, +z |
| `c4` | +y, +z |

- The rectangle has its sides parallel to the Section axes and touches the outline of the Section. A corner need not lie in the material: for a tube or a T-section it is a point of reference. The largest and the smallest of the four are never less severe than the stress in any point of the Section.
- With y and z the distances from the centroid to the corner, and `n`, `my` and `mz` of `beam_force` at the same position:

  `c` = `n`/A − y (`mz` I_y + `my` I_yz)/D + z (`my` I_z + `mz` I_yz)/D, with D = I_y I_z − I_yz².

  A, I_y, I_z and I_yz are those of the Section at that position without `modifiers` ([`materials-sections.md`](materials-sections.md) §3.7, [`beams.md`](beams.md) §3.4). Shear, warping, plasticity and the self-equilibrating stress of a temperature profile are not in it.
- A Section without an outline (`explicit`, or `library` without a `shape`) and a Section with parts of different Materials, with bars or with parts that become active later (`active_from`) have no corner stresses (NaN).
- In a Case it follows exactly from `beam_force` and MUST NOT be stored (`warning` if it is); a reader computes it. The exceptions are a `traffic` Case and a `response_spectrum` Case, of which the largest `n`, `my` and `mz` do not occur together.
- The extremes of Envelopes and of Combinations with choices (§6) do not follow from the extremes of `beam_force`. A program that stores the extremes of `beam_force` SHOULD store those of `beam_corner_stress` as well.

## 5. Positions

- Beam positions are relative, 0 to 1 from Node I [P3, P5].
- Section points are `(y, z)` in section axes, in m. The solver chooses the points or fibres [P5a].
- Shell layers: at least top (+z), middle and bottom; any number is allowed [P6]. A layer position is relative through the thickness, from −1 at the bottom face to +1 at the top face, so that it stays valid where the thickness varies [H7, P12].

## 6. Extremes

Envelopes, Combinations with choices and Scaled Modes are stored under `envelopes/<UUID>/` [G4, P10]. Each quantity group holds:

| Item | Shape | Content |
|---|---|---|
| `values` | entities × [positions] × components × 2 | Maximum and minimum of each component [R5] |
| `governing` | entities × [positions] × components × 2, integer | Row of `configurations` that governs [R5, P10] |

`configurations` lists each governing situation once [P10]. It is a one-dimensional array of JSON text [P13]. Each row is one of:

- `{ "case": UUID, "sub_index": n }` for an Envelope member; `sub_index` only for a Case with sub-results.
- `{ "terms": [{ "case": UUID, "factor": f }, …], "modes": [{ "scaled_modes": UUID, "sub_index": n, "sign": 1 or -1 }] }` for a Combination: the factor chosen for each Case and the mode and sign chosen for each Scaled Modes term [R15, R18].
- `{ "sub_index": n, "sign": 1 or -1 }` for Scaled Modes.

For a nested Envelope, the row refers to the underlying Case or Combination situation, not to the nested Envelope.

Accompanying values are not stored [P16]. A reader finds the values that occur together with an extreme from `governing` and `configurations`: it reads or computes, for that one entity and position, the governing Case, Combination or mode. This works across quantities, for example the Beam forces at the minimum `sx` of a section point (§4, [P17]). The member Cases must then be readable. When a Case is in a missing file, the reader gives no accompanying values and reports a `warning` [G12].

### 6.1 Numbers of the extremes of a Beam

The extremes at one place of a Beam have fixed numbers, the same in every file, report and program [P36]:

| Number | Extreme | Number | Extreme |
|---|---|---|---|
| 1, 2 | `n` maximum, minimum | 11, 12 | `mz` maximum, minimum |
| 3, 4 | `vy` maximum, minimum | 13, 14 | `c1` (−y, −z) maximum, minimum |
| 5, 6 | `vz` maximum, minimum | 15, 16 | `c2` (+y, −z) maximum, minimum |
| 7, 8 | `mt` maximum, minimum | 17, 18 | `c3` (−y, +z) maximum, minimum |
| 9, 10 | `my` maximum, minimum | 19, 20 | `c4` (+y, +z) maximum, minimum |

- The number is 2 *k* + *m*, with *k* the position (from 0) of the component in `n vy vz mt my mz c1 c2 c3 c4` and *m* = 1 for the maximum and 2 for the minimum. It follows from the order of the axes of `values` and is not stored.
- A number keeps its meaning when an extreme is not calculated: its place then stays empty and the others do not move up.

### 6.2 Envelopes of connected members

A design of a joint, or a submodel of it, needs the extremes at the ends of the members that meet there, with the forces that act in all of them at the same moment. They are a JSON file next to the package, an External File of the kind `connection_envelopes` ([`package.md`](package.md) §2) [P37]. Its schema is [`schemas/connection-envelopes.schema.json`](../schemas/connection-envelopes.schema.json).

| Key | Type | Required | Content |
|---|---|---|---|
| `format_version`, `project`, `generator`, `created` | | the first two | As in the manifest |
| `name` | string | yes | |
| `sources` | array of `{ "id": UUID, "name": string }` | yes | The Combinations, Envelopes and Cases that were looked at. They count together, as the members of one Envelope. |
| `connections` | array of Connection | yes | |

A Connection is:

| Key | Type | Required | Content |
|---|---|---|---|
| `name` | string | yes | |
| `analysis_model` | UUID → Analysis Model | yes | The model that the forces come from |
| `members` | array of Connected Member | yes | `{ "name": string, "beam": UUID → Beam, "element": UUID, "end": "I" or "J", "position": [x, y, z] }`: the end of an analysis element at the connection. `beam` is absent for an element without a Beam. |
| `values` | members × 20 numbers | yes | The extremes by their number of §6.1, the first at place 0. `null`: not asked for, or not available. |
| `governing` | members × 20 integers | yes | The place (from 0) in `situations`. `null`: no situation, because the value was not asked for or is zero beside the other values of the connection. |
| `situations` | array of Situation | yes | Each different situation once |

A Situation is `{ "name", "terms", "forces" }`:

- `name` is the name of the member, a hyphen and the number of §6.1, for example `E18-1` for the largest normal force of member E18. A situation that governs more than one value has the name of the first, in the order of members and numbers.
- `terms` are `{ "case": UUID → Analysis Case, "factor": number }`, as in `configurations`. A Case of moving traffic is not a term; the ordinary Case with its governing placement is.
- `forces` are members × 6 numbers: `n vy vz mt my mz` of every member in this situation, in the axes and with the signs of `beam_force`.

The forces are stored here, other than for an Envelope [P16]: the reader of a joint design has no result files of the whole structure.
