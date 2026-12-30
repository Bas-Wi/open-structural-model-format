# OSMF Analysis Model

**Status:** Draft. All rules restate Agreed decisions from [`decisions.md`](decisions.md). The decision IDs are given in brackets.

Machine-readable schema: [`schemas/analysis-model.schema.json`](../schemas/analysis-model.schema.json).

An Analysis Model is the generated mesh that a solver calculates [A3, A5]. It is normally generated from the Structural Model. It may also be imported or created without one [A2]. Each Analysis Model is stored in its own file `analysis/<UUID>.json` [G2, G13].

## 1. File

The file of an Analysis Model is an object with these keys:

| Key | Content |
|---|---|
| `analysis_model` | The Analysis Model object, §2 (one object, not an array) |
| `analysis_nodes` | §3, as a table (§1.1) |
| `analysis_elements` | §4, as a table (§1.1) |
| `analysis_couplings` | §5 |
| `analysis_masses` | §6 |
| `loads` | §7 |
| `analysis_contacts` | Analysis Contacts, see [`contact.md`](contact.md) §3 [K17] |

### 1.1 Table form

A mesh has many nodes and elements, so `analysis_nodes` and `analysis_elements` are stored as tables, not as arrays of objects [G16]. A table is a JSON object with one array per property: a column. Row *k* is the analysis node or analysis element made of entry *k* of every column.

```json
"analysis_nodes": {
  "id":       ["aa000000-…-000000000001", "aa000000-…-000000000002"],
  "number":   [1, 2],
  "position": [[0, 0, 0], [10, 0, 0]],
  "source":   ["9a8b7c6d-…-1e0f9a8b7c01", null]
},
"analysis_elements": {
  "id":     ["ee000000-…-000000000001"],
  "number": [101],
  "shape":  ["beam2"],
  "nodes":  [["aa000000-…-000000000001", "aa000000-…-000000000002"]],
  …
}
```

- Every column MUST have as many entries as `id` (`error`).
- The column names are the property names of §3 and §4. `type` has no column: it is always `AnalysisNode` or `AnalysisElement`.
- `id` and each required property are required columns. An optional property may be left out as a whole column. In a column, `null` means that the row does not have the property.
- Each row MUST meet all rules of §3 or §4, as if it were written as an object. The shape-dependent rules are checked by validators.
- In `analysis_elements`, `nodes` holds the UUIDs of the analysis nodes, as everywhere else in OSMF [O1]. A row number is never a reference.
- An unknown column is preserved and reported with a `warning`, as an unknown key.

The other arrays of the file (`analysis_couplings`, `analysis_masses`, `loads`) stay arrays of objects.

Analysis Model objects have their own number sequences within each Analysis Model [O14]: one for analysis nodes, one for analysis elements, one for couplings, one for masses and one per Load type. Generation keeps the numbers of the Structural Model where it can [O16]; see [`core-objects.md`](core-objects.md) §3.1.

## 2. Analysis Model object

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"AnalysisModel"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. `number` is in the per-type sequence of the project [AM7]. |
| `status` | enum | no, default `current` | `current` or `stale`; see §8 [AM6] |
| `generation` | Generation | no | The settings used, §8 [AM6] |
| `provenance` | Provenance | no | Who generated the mesh and from what, §8 [AM6] |
| `global_restraints` | Simple Support | no | DOFs restrained at every analysis node, §2.1 [AM11] |

### 2.1 Global restraints

`global_restraints` restrains DOFs of the whole Analysis Model in the global axes [AM11]. It has the form of a Simple Support ([`nodes.md`](nodes.md) §2): one key per DOF, `"free"` or `"fixed"`, a missing key is `"free"`. It is the same as GSA's structure type and is used for 2D models.

*Example:* a plane frame in the global XZ plane:

```json
"global_restraints": { "y": "fixed", "xx": "fixed", "zz": "fixed" }
```

Rules [AM11]:

- A restrained DOF is removed at every analysis node, in every Task and Case on this Analysis Model. A solver that cannot remove a DOF MAY instead fix it at every node; the results are the same.
- A globally restrained DOF gives no reaction. `node_reaction` holds only the reactions of Simple Supports and Ground Springs ([`results.md`](results.md) §4). Displacements in a restrained DOF are 0.
- A Simple Support that also fixes a globally restrained DOF is allowed and has no effect there.
- A Load component that acts on a globally restrained DOF has no effect. A non-zero Node Load component on such a DOF is reported with a `warning`.
- A response spectrum direction along a globally restrained translation is reported with a `warning`; it gives no response.
- Every Task on the Analysis Model has the same global restraints. An initial Case and the modal Case of a response spectrum are on the same Analysis Model as their Task [R20, R26], so they have them too. A 2D and a 3D calculation of the same Structural Model are two Analysis Models.
- When the Analysis Model is generated from a Structural Model, `global_restraints` is a setting of the generation. Changing it makes the Cases on this Analysis Model `stale` [R2].

## 3. Analysis node

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `number`, `name`, `extensions` | | | `type` is `"AnalysisNode"`, implied by the table; there is no `type` column (§1.1). |
| `position` | array of 3 numbers | yes | Global `[x, y, z]` in m |
| `support` | Simple Support | no | As [`nodes.md`](nodes.md) §2, in State 0 |
| `source` | UUID → Node | no | The Node it was generated from [AM1] |

An analysis node without `source` was created by meshing. It gets a number above the highest Node number [O16].

## 4. Analysis element

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `number`, `name`, `extensions` | | | `type` is `"AnalysisElement"`, implied by the table; there is no `type` column (§1.1). |
| `shape` | enum | yes | §4.1 [AM3] |
| `nodes` | array of UUID → Analysis node | yes | In the order of §4.1 [AM3] |
| `property` | UUID | depends | The Beam, Shell, Solid, Spring or Ground Spring Property, §4.2 [AM2] |
| `dofs` | object | no | Only `spring2`: one DOF Behaviour per local DOF (`x` … `zz`, missing is `free`), in place of `property`, for a spring from a Beam release or a Constraint; §4.3 [B24, C12] |
| `factor` | number > 0 | no, default 1 | Only `spring2` and `ground_spring1`: multiplies `k`, yield and curve forces; the length or area that the node carries of a spring per m or per m²; §4.3 [N10, C12] |
| `x_axis`, `y_axis` | array of 3 numbers | for elements with local axes | Unit vectors of local x and y in global axes. Local z = x × y [AM4]. |
| `source` | UUID → element | no | The Beam, Shell, Solid, Spring, Ground Spring or Constraint it was generated from [AM1] |
| `positions` | array of 2 numbers | no | Only `beam2`: relative start and end position along the source Beam, 0 to 1 [AM8] |
| `cable` | Cable | no | Only `beam2` with a `cable` Beam Property: as the Beam `cable` of [`beams.md`](beams.md) §3.5; §4.4 [AM16] |
| `releases_i`, `releases_j` | Release | no | Only `beam2`: as [`beams.md`](beams.md) §3.3, at the ends that coincide with the source Beam ends [AM8]. Only `connected` and `released`; a DOF Behaviour becomes a `spring2`, §4.3 [B24]. |
| `thickness` | array of numbers | no | Only shell shapes: thickness in m at each node, evaluated from the Thickness Field [H7, AM9] |
| `material_angle` | number | no, default 0 | Only shell shapes: angle in degrees about local z from the stored `x_axis` to material axis 1, for an orthotropic Material or a `stiffness`; §4.2 [AM14] |
| `material_axes` | Orientation | no | Only solid shapes: the material axes, as [`springs.md`](springs.md) §3; without it the global axes; §4.2 [AM14] |

### 4.1 Shapes

| `shape` | Nodes | Kind | Local axes |
|---|---|---|---|
| `beam2` | 2 | Beam | yes |
| `spring2` | 2 | Spring | yes |
| `ground_spring1` | 1 | Ground Spring | yes |
| `tri3`, `tri6` | 3, 6 | Shell | yes |
| `quad4`, `quad8`, `quad9` | 4, 8, 9 | Shell | yes |
| `tet4`, `tet10` | 4, 10 | Solid | no, global [V4] |
| `wedge6`, `wedge15` | 6, 15 | Solid | no |
| `hex8`, `hex20` | 8, 20 | Solid | no |
| `pyramid5`, `pyramid13` | 5, 13 | Solid | no |

The node order of each shape is the order of the corresponding VTK cell type: line, triangle, quadratic triangle, quad, quadratic quad, biquadratic quad, tetra, quadratic tetra, wedge, quadratic wedge, hexahedron, quadratic hexahedron, pyramid and quadratic pyramid [AM3, AM20]. For `spring2` the first node is node I.

A wrong number of nodes for the shape is invalid (`error`).

#### 4.1.1 Faces and edges of solid shapes

The faces of a solid shape are numbered as the faces of the VTK cell type, from 1 [AM19]. A face is given by the positions of its corner nodes in `nodes`, counted from 1:

| Shapes | Faces |
|---|---|
| `tet4`, `tet10` | 1: 1 2 4 · 2: 2 3 4 · 3: 3 1 4 · 4: 1 3 2 |
| `wedge6`, `wedge15` | 1: 1 2 3 · 2: 4 6 5 · 3: 1 4 5 2 · 4: 2 5 6 3 · 5: 3 6 4 1 |
| `hex8`, `hex20` | 1: 1 5 8 4 · 2: 2 3 7 6 · 3: 1 2 6 5 · 4: 4 8 7 3 · 5: 1 4 3 2 · 6: 5 6 7 8 |
| `pyramid5`, `pyramid13` | 1: 1 4 3 2 · 2: 1 2 5 · 3: 2 3 5 · 4: 3 4 5 · 5: 4 1 5 |

- For an element with a positive volume the corners of each face run anticlockwise seen from outside: the outward normal follows from the corner order by the right-hand rule.
- The mid-side nodes of a quadratic shape lie on the edges of its faces and belong to them.
- Edge k of a face runs from its corner k to corner k + 1, and the last edge back to corner 1, as on a Loop [H14]. An edge is referenced as face number plus edge number, as on a Solid [V7].
- The corner order is also the order of `corner_values` of a Solid Surface Load on the face (`distribution` `corners`, [`loads.md`](loads.md) §3.2).

A `SolidSurfaceLoad` or `SolidEdgeLoad` in the Analysis Model (§7) refers to an analysis solid element with `solid` and to its faces and edges by these numbers. A face number above the number of faces of the shape, or an edge number above the corners of the face, is invalid (`error`).

### 4.2 Property and axes

- `property` is required for every kind except a Beam without stiffness [B4]. Its type MUST match the kind of the shape (`error`) [AM2].
- Properties, Materials and Sections are stored only in `structural/model.json`. An imported Analysis Model without a Structural Model has a `structural/model.json` that holds only these definitions and the Loadcases that its Loads refer to [AM2]. It MAY also hold Load Planes and Free Loads (§7) and Structural States (§9.1) [AM13, T11].
- `x_axis` and `y_axis` MUST be unit vectors within 1e-6 and perpendicular within 1e-6 (`error`). On a curved Shell they are the axes of that analysis element [AM4].
- Local axes are generated with the rules of the Structural Model [B8, H10, K9], and then stored. A solver uses the stored axes [AM4].
- In an Analysis Model without Structural Model, the stored axes are authoritative and MAY be the axes of the program the mesh comes from, also where they differ from [B25] [AM12]. The offsets and releases of the Beam Property, the local Loads and the results are then in these axes, and a Section rotation is usually 0. An importer stores the axes of the program, including an orientation node or angle, and converts nothing. The conversion rules of the importer guide apply only to an import as a Structural Model.
- A Beam section rotation, offsets and releases stay on the Beam Property; they are applied in the stored local axes.
- The columns `releases_i` and `releases_j` are authoritative where they have a value [AM15]. Where a `beam2` has no value in a column (the column is missing or the entry is `null`), the releases of its Beam Property apply at each end that coincides with an end of the source Beam: at the I end when the first entry of `positions` is 0, at the J end when the second is 1. Without `positions`, or without `source`, both ends coincide.
- *Example:* a Beam with a pin at J (`releases_j` on the Beam Property), meshed into three `beam2` without release columns: only the third element, with `positions` [0.667, 1], has the pin, at its J end.
- A `spring2` has exactly one of `property` and `dofs` (`error`).
- The material axes of a shell or solid element are stored on the element, so that a solver needs no Structural Model to find them [AM14]. Material axis 1 of a shell element is its stored `x_axis` rotated about its local z by `material_angle`; axis 3 is local z. A solid element uses `material_axes`, or else the global axes. A solver uses these values and does not follow `source` to the Shell or the Solid.
- Generation fills them so that the material axes are those of the Structural Model ([`materials-sections.md`](materials-sections.md) §2.2.1): `material_angle` is the `material_angle` of the Shell plus the angle about local z from the element `x_axis` to the local x of the Shell at the element. Where the element axes are the Shell axes, it is the `material_angle` of the Shell. `material_axes` is the `material_axes` of the Solid.
- `material_angle` on a shape that is not a shell shape, or `material_axes` on a shape that is not a solid shape, is invalid (`error`).
- A shell element without `material_angle` whose `source` Shell has a non-zero `material_angle`, or a solid element without `material_axes` whose `source` Solid has them, is reported with a `warning`: the solver takes axis 1 along `x_axis` or the global axes.

### 4.3 Springs from supports, hinges and line hinges

Some springs of the Structural Model are not one element each, and are worked out during generation:

| Source | Analysis elements |
|---|---|
| Ground Spring on a line or a face [N10] | One `ground_spring1` per analysis node on the line or face, with `property` the Ground Spring Property and `factor` the length (m) or area (m²) that the node carries. The axes are those of [`springs.md`](springs.md) §3 at the node. |
| Beam end with a DOF Behaviour in its release [B24] | An extra analysis node at the member end, a `beam2` that ends there, and a zero-length `spring2` from the analysis node of the Node (node I) to the extra node (node J). The `spring2` has `dofs`: `connected` as `fixed`, `released` as `free`, and each DOF Behaviour as given. Its axes are the local axes of the Beam, and `source` is the Beam. |
| Constraint with a DOF Behaviour [C12] | One `spring2` per pair of source and target node (source is node I), with `dofs` holding only the DOF Behaviours, the axes of the Constraint, `factor` the length of target Line that the target node carries (1 for a Point target), and `source` the Constraint. The coupled DOFs become an `equal` coupling, §5. |

The sum of the `factor` values of one line or face is its length or area, within the accuracy of the mesh.

### 4.4 Cables

A Beam with a `cable` Beam Property becomes exactly one `beam2`, also when the generation would split it, for example at a Node or a meshing size on it [AM16]. A Node on a cable that is not one of its ends is invalid (`error`); split the cable there into two Beams. Generation copies the `cable` of the Beam to the `cable` column. Without a value, L0 is the chord length between the two analysis nodes.

- `cable` on a `beam2` whose Property is not a `cable`, or on another shape, is invalid (`error`).
- The rules of [`beams.md`](beams.md) §3.5 apply to the element; `positions` of a cable is `[0, 1]`.

## 5. Coupling

A Constraint is worked out into couplings between analysis nodes [AM6]. A solver does not have to apply the rules of [C6] and [C8] itself.

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"AnalysisCoupling"`, `number`, `name`, `extensions` | | | |
| `source_nodes` | array of Weighted Node | yes | The master side: one node with weight 1, or more nodes with weights that add up to 1 (within 1e-9): two for an interpolated point on an edge, three or more for a point inside an element or for a rivet or bolt that pulls at the plate around its hole [C9, AM10, AM21] |
| `target_node` | UUID → Analysis node | yes | The slave node |
| `coupling` | enum | yes | `rigid` or `equal` [C3] |
| `dofs` | object | yes | As [`constraints-mass.md`](constraints-mass.md) §1.2 [C11] |
| `x_axis`, `y_axis` | array of 3 numbers | for a local coordinate system | The axes of the coupled DOFs [C4, AM4] |
| `source` | UUID → Constraint | no | [AM1] |

A Weighted Node is `{ "node": UUID, "weight": w }` with 0 < w ≤ 1.

A coupled DOF of the target node is the sum over the source nodes of `weight` times the value that the coupling to that source node alone gives [AM21]: for `equal` its DOF, for `rigid` also its rotation times the distance. The force on the target node goes to the source nodes in the same proportion. A reader that supports fewer source nodes than a coupling has refuses the coupling; it does not leave nodes out.

With `equal` and more than two source nodes the weighted mean of their positions is the position of the target node; otherwise the coupling is not in equilibrium for moments. A distance of more than 1e-3 m with a coupled translation gives a `warning`.

## 6. Mass

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"AnalysisMass"`, `number`, `name`, `extensions` | | | |
| `node` | UUID → Analysis node | yes | Mass is translational only [S1] |
| `value` | number > 0 | yes | Mass in kg |
| `origin` | enum | yes | `explicit` (from a Mass object) or `generated` (from self-weight or a Loadcase, [S4]) [AM5] |
| `source` | UUID | no | The Mass or the Loadcase it comes from [AM1, AM5] |

A Mass on a Beam is distributed over its analysis nodes [S2].

## 7. Loads

The Loads of the Structural Model are stored as worked out on the mesh [AM5]:

- An analysis Load has the same type and keys as in [`loads.md`](loads.md). `node`, `beam`, `shell`, `solid` and `ground_spring` refer to analysis nodes and analysis elements; `loadcase` refers to the Loadcase in the Structural Model.
- `source` refers to the Load it comes from [AM5]. One Load may give many analysis Loads.
- A Solid Surface Load and a Solid Edge Load are stored on the faces and edges of the analysis solid elements, numbered as in §4.1.1 [AM19]. The same holds for a Shell Edge Load on an analysis shell element: its edges are those of its outline [H14].
- A Solid Thermal Load on an analysis solid element has in `dt` the temperature change at the centroid of that element, taken from the linear field of the Solid ([`loads.md`](loads.md) §2.1), and the same gradients as the Solid. A solver then works per element, without the geometry of the Solid [L27].
- A Free Load is stored as distributed by the generation, as Node, Beam, Shell or Solid Loads with `source` to the Free Load [F6, AM5]. The resultant force and moment can then be checked afterwards.
- Without a Structural Model, the Free Loads and their Load Planes MAY be stored in `structural/model.json`, so that the original load, for example a traffic load as a polygon, is kept [AM13]. The analysis Loads distributed from it have `source` to the Free Load, and `generation.free_load_algorithm` names how they were distributed, for example by the importer. A solver uses the analysis Loads, not the Free Load. A reader MAY check the resultants [F6] or distribute the Free Load again.
- A Tendon is stored the same way, as the Loads of its prestress with `source` to the Tendon, unless `generation.tendons` is `elements` [PT1]. See [`prestress.md`](prestress.md) §2.
- Self-weight is not stored as Loads. It stays the `self_weight_factor` of the Loadcase, and the solver computes it from the density and the gravity vector [L11, U4, AM5].

## 8. Generation and provenance

`generation` records the settings used [AM6]:

| Key | Type | Description |
|---|---|---|
| `shell_shape` | enum | `tri`, `quad` or `quad_dominant` [H11] |
| `shell_order` | enum | `linear` or `quadratic` [H11] |
| `solid_shape` | enum | `tet` or `hex_dominant` |
| `solid_order` | enum | `linear` or `quadratic` |
| `max_size` | number > 0 | Default maximum element size in m, where an element gives none [H11] |
| `max_angle` | number > 0 | Default maximum angle in degrees; 10 when not given [B3] |
| `free_load_algorithm` | string | The name of the algorithm used to distribute Free Loads [F6] |
| `tendons` | enum | `loads` (default) or `elements`: whether Tendons are stored as Loads or left to the solver as elements [PT1] |
| `mass` | object | `self_weight` (boolean) and `loadcases` (array of `{ loadcase, factor }`): what was turned into mass [S4] |

`provenance` records [AM6]:

| Key | Type | Description |
|---|---|---|
| `application`, `application_version` | string | The generator |
| `generated_at` | string | Date and time, ISO 8601 with time zone |
| `structural_model_sha256` | string | Checksum of `structural/model.json` at generation [G12] |

When the Structural Model changes after generation, the Analysis Model becomes `stale` [AM6, R2].

## 9. Structural States

One Analysis Model holds the mesh of all elements that exist in any State [AM1]. What is active in a State follows from `source`:

- An analysis element is active when its source element exists and is active in the State [T3, E1]. An analysis element without `source` is active in every State.
- An analysis node is active when an active analysis element or coupling uses it [T8]. Its support in a State follows the `change_support` deltas on its source Node [T3].
- A `replace` delta on a source element or Property changes the Property of its analysis elements in that State [T10, AM2].
- A coupling, a mass and a Load are active when their source and the analysis objects they act on are active [T9].
- An Analysis Model without Structural Model has no `source`. Its States, if any, have deltas on the analysis objects themselves, §9.1 [T11].

### 9.1 States without Structural Model

An imported Analysis Model can have construction stages too, for example a mesh from a program with stages [T11]. The Structural States are then stored in `structural/model.json`, as always, but their deltas act on the analysis objects directly:

| `kind` | `object` | Meaning |
|---|---|---|
| `add`, `remove` | an analysis element or an analysis coupling | The element or coupling exists from this State on, or no longer exists |
| `replace` | an analysis element, with `field` = `property` | The element uses the Property in `value` from this State on; same Property type (`error`) |
| `replace` | a Property, with `field` `material`, `section_i` or `section_j` | As [T10] |
| `change_support` | an analysis node | The node gets this Simple Support from this State on |
| `change_cable` | a `beam2` cable element | The element gets this `cable` from this State on [T12] |

- An analysis node is active when an active analysis element or coupling uses it [T8].
- A mass or a Load is active when the analysis objects it acts on are active [T9].
- All analysis objects of the deltas of a State and of its ancestors MUST belong to one Analysis Model (`error`). A Task that uses the State MUST be on that Analysis Model (`error`).
- A package with deltas on analysis objects has no deltas on Structural Model elements or Nodes (`error`). A `replace` on a Property is allowed in both.
- The rules of [`structural-states.md`](structural-states.md) §5 apply, with analysis objects in place of elements and Nodes.

*Example:* in stage 2 the hangers of an arch bridge get another Material. The importer writes one mesh, two Beam Properties and one State with a `replace` of `property` on each hanger element. The Cases of both stages are then on the same mesh and can be combined [R17].

## 10. Example

The [`examples/analysis-model.example.json`](../examples/analysis-model.example.json) file holds its nodes and elements as tables. It shows a Beam split into two `beam2` elements, a `quad4` slab element, a Ground Spring, one node of a bedding on a tunnel wall with its `factor`, a coupling, a generated mass and a Beam Line Load mapped onto the mesh.
