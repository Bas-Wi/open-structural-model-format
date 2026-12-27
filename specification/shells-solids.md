# OSMF Shells and Solids

**Status:** Draft. All rules restate Agreed decisions from [`decisions.md`](decisions.md). The decision IDs are given in brackets.

Machine-readable schema: [`schemas/shells-solids.schema.json`](../schemas/shells-solids.schema.json).

This document defines the Shell, the Shell Property, the Solid and the Solid Property. Shells and Solids are elements: they have a `number` in the element sequence [O3], a `group` label [O12] and the `inactive` flag [E1] (see [`beams.md`](beams.md) §1).

A Shell or a Solid in the Structural Model describes an area or a volume, not a finite element. Analysis Model generation meshes it into analysis elements [A3, H1, V1].

## 1. Loop

A Loop is a closed chain of Nodes. It is used for the outline and openings of a Shell and for the faces of a Solid [H13].

| Key | Type | Required | Description |
|---|---|---|---|
| `nodes` | array of UUID → Node | yes | At least 3 corner Nodes, without repeating the first [H1]. |
| `edges` | array of Edge | no | One item per edge, in the same order. Without it, all edges are straight. |

Edge k runs from corner k to corner k + 1. The last edge runs back to corner 1 [L7, H5]. If `edges` is given, its length MUST equal the length of `nodes` (`error`).

An Edge is an object with one optional key [H2]:

| Key | Type | Description |
|---|---|---|
| `arc_point` | array of 3 numbers | A point on the arc, global `[x, y, z]` in m, strictly between the two corners. Without it, the edge is straight. The arc rules of [`beams.md`](beams.md) §2.1 apply [B2, B15]. |

Rules:

- The same Node MUST NOT occur twice in one Loop (`error`).
- A Loop MUST NOT intersect itself (`error`).

## 2. Surface

A Surface defines how the area between the edges runs [H3]. It has a `kind` and parameters in global coordinates, in m and degrees:

| `kind` | Parameters | Description |
|---|---|---|
| `plane` | none | The plane through the corner Nodes. This is the default. |
| `cylinder` | `axis_point`, `axis_direction`, `radius` | A circular cylinder |
| `sphere` | `centre`, `radius` | A sphere |
| `cone` | `apex`, `axis_direction`, `half_angle` | A circular cone; `half_angle` in degrees, 0 < angle < 90 |
| `torus` | `centre`, `axis_direction`, `major_radius`, `minor_radius` | A torus: the surface swept by a circle of `minor_radius`, in a plane through the axis, whose centre runs at `major_radius` from the axis, in the plane through `centre` normal to the axis. Both radii are greater than 0; `minor_radius` may be larger than `major_radius` |
| `patch` | none | A free surface that its four edges fix (below) |

Rules:

- A corner Node or `arc_point` that lies more than 1e-6 m from the Surface is reported with a `warning`. The Node is not moved [H4].
- Nodes that meshing adds are placed on the Surface [H4].
- Whether an analysis element can represent the curvature depends on the element type and the solver. The format does not check this; the application that meshes or solves reports it [H4].
- A `patch` has exactly four edges, straight or arcs, and no openings (`error`). It is the surface of Coons between them. With the corners *P1* to *P4* in
  the order of the Loop, *a(u)* the edge from *P1* to *P2*, *b(u)* the edge from *P4* to *P3*, *c(v)* the edge from *P1* to *P4*, *d(v)* the edge from
  *P2* to *P3*, and *u* and *v* the fraction of the length of the edge (0 to 1):
  *S(u, v)* = (1 - *v*) *a(u)* + *v* *b(u)* + (1 - *u*) *c(v)* + *u* *d(v)* - [(1 - *u*)(1 - *v*) *P1* + *u* (1 - *v*) *P2* + *u v* *P3* + (1 - *u*) *v* *P4*].
  Where another kind describes the surface, that kind SHOULD be used [H3].
- NURBS and other free-form surfaces are outside the core [H3].

## 3. Shell

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Shell"`, `number`, `name`, `extensions`, `group`, `inactive` | | | See [`beams.md`](beams.md) §1. |
| `outline` | Loop | yes | The boundary of the Shell [H1] |
| `openings` | array of Loop | no | Openings inside the outline, in either direction [H5] |
| `surface` | Surface | no | Default `{ "kind": "plane" }` [H3] |
| `shell_property` | UUID → Shell Property | yes | [H6] |
| `thickness_field` | Thickness Field | no | Overrides the thickness of the Shell Property [H7]; see §3.2 |
| `x_direction` | array of 3 numbers | no | Reference direction for local x [H10]; see §3.1 |
| `material_angle` | number | no, default 0 | Angle in degrees about local z from local x to material axis 1, for an orthotropic Material or a `stiffness` [M17, H15] |
| `reinforcement` | object | no | The reinforcement of this Shell, in place of that of its Shell Property [H16]; see §4.4 |
| `mesh` | Mesh | no | Mesh instructions [H11]; see §5 |

Rules:

- Openings MUST lie inside the outline and MUST NOT overlap each other (`error`).
- Edge numbers of the outline run from 1 to n. Edges of the openings continue the numbering, in the order of `openings` [H14]. *Example:* a quadrilateral with one quadrilateral opening has outline edges 1–4 and opening edges 5–8. A Constraint or a Load refers to an edge by this number [C5, L7].

### 3.1 Local axes

- Local z follows from the order of the outline with the right-hand rule: with the fingers along the outline, the thumb points to +z [H5]. On a curved Surface, z is the normal of the Surface on that side.
- Local x is Global X projected onto the tangent plane. If Global X is near-parallel to z (tolerance 1e-6, [B8]), Global Y is used instead [H10].
- If `x_direction` is given, it is projected onto the tangent plane instead of Global X. If it is near-parallel to z, the Shell is invalid (`error`).
- Local y = z × x. The axes are right-handed.
- On a curved Surface the rule is applied at each point.

### 3.2 Thickness field

A Thickness Field is an array of exactly three items `{ "point": [x, y, z], "thickness": t }` [H7]. The thickness is the linear field through the three values, evaluated at the projection of each point onto the plane of the three points.

- The three points MUST NOT be collinear within 1e-6 m (`error`) [F10].
- A thickness ≤ 0 anywhere in the Shell is invalid (`error`).

### 3.3 Embedded Nodes and Beams

Every Node and every Beam that lies in or on the Shell within 1e-6 m is included in the mesh. The mesh gets a node at that Node and follows that Beam [H12, B4].

## 4. Shell Property

A Shell Property is a shared definition referenced by Shells [O4, H6]. It has the common object properties and a `number` in its own sequence [O3].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"ShellProperty"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `element_type` | enum | yes | §4.1 [H6] |
| `material` | UUID → Material | yes | [H6] |
| `thickness` | number > 0 | yes | Thickness in m [H6] |
| `alignment` | enum | no, default `centre` | `centre`, `top` or `bottom` [H8]; see §4.2 |
| `offset` | number | no, default 0 | Extra offset along local z in m [H8] |
| `membrane_factor`, `bending_factor`, `shear_factor` | number > 0 | no, default 1 | Factors on the membrane, bending and transverse shear stiffness [H9] |
| `mass_factor` | number ≥ 0 | no, default 1 | Factor on the mass [H9] |
| `stiffness` | Plate Stiffness | no | Explicit stiffness in place of Material and thickness [H15]; see §4.3 |
| `reinforcement` | object | no | The reinforcement of a concrete slab or wall as a drawing gives it [H16]; see §4.4 |

### 4.1 Element types

| Value | Meaning |
|---|---|
| `shell` | Membrane and bending, with transverse shear deformation |
| `shell_no_shear` | Membrane and bending, without transverse shear deformation |
| `membrane` | In-plane forces only |
| `plate` | Bending only, with transverse shear deformation |

The element formulation (linear or quadratic, triangle or quadrilateral) is a setting of Analysis Model generation, not of the Shell Property [H11].

### 4.2 Alignment

`alignment` states which face of the plate lies on the Shell Surface. It stays there when the thickness varies [H8]:

| Value | Face on the Surface | A thicker plate grows |
|---|---|---|
| `centre` | Middle surface | to both sides |
| `top` | Face on the +z side | towards −z |
| `bottom` | Face on the −z side | towards +z |

The middle surface of the plate is then shifted by `offset` along local z. Alignments are stored as given and are not converted to offsets, because the thickness may vary [H8].


### 4.3 Plate stiffness

A Plate Stiffness gives the stiffness of the plate directly, for example for a ribbed slab, a hollow-core slab or an orthotropic steel deck [H15]. It is in the material axes: the local axes of §3.1 rotated by `material_angle`, about the Shell Surface moved by `offset`:

| Key | Type | Required | Description |
|---|---|---|---|
| `membrane` | 3×3 numbers | yes | A in N/m: [nx, ny, nxy] = A · [εx, εy, γxy] |
| `bending` | 3×3 numbers | yes | D in N·m: [mx, my, mxy] = D · [κx, κy, κxy] |
| `coupling` | 3×3 numbers | no, default zero | B in N, between membrane and bending, for example for ribs below the plate |
| `shear` | 2×2 numbers | for `shell` | In N/m: [qx, qy] = S · [γxz, γyz] |

Rules [H15]:

- Each matrix MUST be symmetric within a relative 1e-6, and the whole stiffness MUST be positive definite (`error`).
- The stiffness replaces the stiffness from `material` and `thickness`. `material` and `thickness` stay required: they give the mass, the self-weight and the thermal expansion.
- `membrane_factor`, `bending_factor` and `shear_factor` also apply to the matrices.
- `alignment` has no effect with a stiffness and gives a `warning` when it is not `centre`.
- With a stiffness, `shell_stress` results are not defined; `shell_force` is.

### 4.4 Reinforcement

`reinforcement` describes the reinforcing steel of a concrete slab or wall as a drawing does: the layers per face, their direction and the cover [H16]. A Shell Property holds it for all its Shells. A Shell may have a `reinforcement` of its own, for example over a support; it then replaces that of its Shell Property as a whole. As for a Section ([`materials-sections.md`](materials-sections.md) §3.8), it is for design checks and for drawing. It does not change the stiffness.

| Key | Type | Required | Description |
|---|---|---|---|
| `material` | UUID → Material | yes | The reinforcing steel, a Material of the category `reinforcement` (another category gives a `warning`) |
| `cover_top` | m, ≥ 0 | yes | The concrete cover at the +z face, on the outermost steel: on the links when there are any, else on the outermost bars |
| `cover_bottom` | m, ≥ 0 | yes | The same at the −z face |
| `layers` | array | no | The layers of bars, per face in the order from the face inwards |
| `links` | object | no | Vertical links over the whole area: `diameter` (m), and `spacing_x` and `spacing_y` (m), the distances of the legs along local x and local y |

Each layer has:

| Key | Type | Required | Description |
|---|---|---|---|
| `face` | enum | yes | `top` (+z) or `bottom` (−z), by the local axes of §3.1 |
| `angle` | number | no, default 0 | The direction of the bars: degrees about local z from local x, −180 < angle ≤ 180. 0 is along local x, 90 along local y. It does not depend on `material_angle` |
| `diameter` | m, > 0 | yes | The diameter of the bars |
| `spacing` | m, > 0 | yes | The centre distance of the bars, measured across them |
| `axis_distance` | m, > 0 | no | The distance of the axis of the bars to the face, when the drawing gives that and not the cover |

The description is exact: every reader finds the same places. With e = the cover of the face + the diameter of the links (0 without links):

- **Levels.** The layers of a face lie in levels. The first layer starts the first level, at e from the face. A next layer in the same direction as the layer before it (the angles differ by a multiple of 180° within 1e-6) lies in the same level: extra bars between those of that layer. A layer in another direction starts a new level, against the bars of the level before it: at the largest distance that a bar of that level reaches from the face.
- **Axis.** The axis of a layer lies at the start of its level + `diameter`/2 from the face, or at `axis_distance` when that is given.
- **Area.** The area of a layer per metre across its bars is π `diameter`²/4 / `spacing`. The links have π `diameter`²/4 / (`spacing_x` · `spacing_y`) per square metre.

Where the thickness varies (§3.2), the bars follow the faces. A layer that reaches beyond the opposite face, at the thickness of the Shell Property or the smallest thickness of the Thickness Field at the corner Nodes, is invalid (`error`). A clear distance between bars that a code does not allow is for the application to report.

*Example:* a slab of 300 mm with 35 mm cover, at the bottom bars of 16 mm every 150 mm along x and inside them bars of 12 mm every 150 mm along y. The axes lie at 35 + 8 = 43 mm and 35 + 16 + 6 = 57 mm from the bottom, with 1340 and 754 mm²/m:

```json
"reinforcement": {
  "material": "1f2e3d4c-5b6a-4798-8a7b-6c5d4e3f2a03",
  "cover_top": 0.035,
  "cover_bottom": 0.035,
  "layers": [
    { "face": "bottom", "angle": 0, "diameter": 0.016, "spacing": 0.15 },
    { "face": "bottom", "angle": 90, "diameter": 0.012, "spacing": 0.15 },
    { "face": "top", "angle": 0, "diameter": 0.012, "spacing": 0.15 },
    { "face": "top", "angle": 90, "diameter": 0.012, "spacing": 0.15 }
  ]
}
```

*Note:* a part of a slab with other bars, such as a strip over a support, is a Shell of its own.

## 5. Mesh

A Mesh object holds the mesh instructions of a Shell or a Solid [H11, V5]:

| Key | Type | Description |
|---|---|---|
| `max_size` | number > 0 | Maximum element size in m |
| `max_angle` | number > 0 | Maximum angle in degrees that an element spans on a curved edge or Surface |

Both keys are optional. Without a key, the default of the Analysis Model generation settings applies. Without a default there, `max_angle` is 10 [B3]. The element shape and formulation are project-wide settings of Analysis Model generation, not per element [H11].

## 6. Solid

A Solid is a closed volume bounded by faces [V1].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Solid"`, `number`, `name`, `extensions`, `group`, `inactive` | | | See [`beams.md`](beams.md) §1. |
| `faces` | array of Face | yes | At least 4 faces [V1] |
| `solid_property` | UUID → Solid Property | yes | [V3] |
| `material_axes` | Orientation | no | Material axes for an orthotropic Material; see §6.1 [M17] |
| `mesh` | Mesh | no | Mesh instructions [V5]; see §5 |

A Face is a Loop with two optional keys [V1]:

| Key | Type | Description |
|---|---|---|
| `nodes`, `edges` | | See §1. |
| `openings` | array of Loop | Openings in the face, for example where a hole passes through the Solid [V6] |
| `surface` | Surface | Default `{ "kind": "plane" }`; see §2 |

Rules [V2]:

- The faces MUST form a closed volume: every edge belongs to exactly two faces (`error`).
- The volume MUST NOT intersect itself (`error`).
- The direction of a face is free. Readers derive the outward normal from the closed volume.
- Face k is the k-th item of `faces`. Edges of a face are numbered as in §1, and edges of its openings continue the numbering as for a Shell [V6, H14]. This replaces the numbering per shape of [L9].
- A Solid edge is referenced as face number plus edge number [V7]. Every edge belongs to two faces, so it has two valid references; both identify the same edge.

### 6.1 Local axes

A Solid has no local axes. Loads and results of a Solid use the global axes [V4, P7].

For an orthotropic Material, `material_axes` on the Solid gives the material axes as an Orientation (`local_x`, `local_xy`), as in [`springs.md`](springs.md) §3 [M17]. Without it, the material axes are the global axes. Results stay in the global axes.

### 6.2 Embedded objects

Every Node, Beam and Shell that lies in or on the Solid within 1e-6 m is included in the mesh [V5].

## 7. Solid Property

A Solid Property is a shared definition referenced by Solids [O4, V3]. It has the common object properties and a `number` in its own sequence [O3].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"SolidProperty"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `material` | UUID → Material | yes | [V3] |
| `stiffness_factor` | number > 0 | no, default 1 | Factor on the stiffness [V3] |
| `mass_factor` | number ≥ 0 | no, default 1 | Factor on the mass [V3] |

## 8. Loads

Shell and Solid loads are specified with the Loads. A varying face load on a Shell with more than four corners cannot use the bilinear rule of [L6]; this is settled with the Loads.

## 9. Example

The [`examples/shells-solids.example.json`](../examples/shells-solids.example.json) file shows a deck slab with its reinforcement, an opening and a curved edge, a cylindrical tunnel wall, a Shell with a thickness field, three Shell Properties (one with a Plate Stiffness for a hollow-core slab), a block-shaped Solid and a Solid Property.
