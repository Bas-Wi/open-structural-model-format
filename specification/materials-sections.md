# OSMF Materials and Sections

**Status:** Draft. All rules restate Agreed decisions from [`decisions.md`](decisions.md). The decision IDs are given in brackets.

Machine-readable schema: [`schemas/materials-sections.schema.json`](../schemas/materials-sections.schema.json).

Materials and Sections are shared definitions. Beam Properties and other Properties reference them [O4]. They have the common object properties of [`core-objects.md`](core-objects.md) §1 and a `number` in their own sequence [O3]. They do not belong to a Group [O12].

## 1. Provenance

All library items are copied into the project on import as standalone objects. They are never live-linked [M5].

An object copied from a library carries a `provenance` object [M6]:

| Key | Type | Required | Description |
|---|---|---|---|
| `library` | string | yes | Library name, for example `"EN 10365"` or `"EN 1992-1-1"` |
| `version` | string | yes | Library version |
| `item_id` | string | yes | Identifier of the item in the library, for example `"HEA300"` or `"C30/37"` |

The values in the project are leading. A library update never changes them [M5].

## 2. Material

A Material has four parts [M1]. Each part is a nested object [M7].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Material"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `general` | object | yes | §2.1 |
| `properties` | object | yes | §2.2 |
| `strength` | object | no | §2.3 |
| `additional` | object | no | §2.4 |
| `provenance` | Provenance | no | §1 |

Linear elastic behaviour is the default. Nonlinear behaviour is optional and is specified in a later document [M2]. Damping belongs to the analysis, not to the Material [M4].

### 2.1 General

| Key | Type | Required | Description |
|---|---|---|---|
| `category` | enum | yes | `concrete`, `steel`, `reinforcement`, `prestressing_steel`, `cable`, `timber`, `aluminium`, `masonry`, `glass`, `frp` or `other` [M8] |
| `grade` | string | no | Grade name, for example `"S355"` or `"C30/37"` |

### 2.2 Properties

A Material is isotropic, or orthotropic with an `orthotropic` object [M9, M17].

| Key | Unit | Required | Description |
|---|---|---|---|
| `elastic_modulus` | Pa | yes | E |
| `poisson_ratio` | – | yes | ν, with −1 < ν < 0.5 |
| `shear_modulus` | Pa | no | G. If missing, G = E / (2(1 + ν)) [M9]. |
| `density` | kg/m³ | yes | ρ. Self-weight is derived as ρ·g from the project gravity and is not stored [M3, U4]. |
| `thermal_expansion` | 1/K | no | α |
| `orthotropic` | object | no | Orthotropic constants; see §2.2.1 [M17] |

`elastic_modulus` and `poisson_ratio` are required for an isotropic Material. An orthotropic Material has `orthotropic` instead, and then MUST NOT have `elastic_modulus`, `poisson_ratio`, `shear_modulus` or `thermal_expansion` (`error`). `density` is always required. Fully anisotropic materials are outside the core and use an extension.

#### 2.2.1 Orthotropic Material

| Key | Unit | Required | Description |
|---|---|---|---|
| `e_1`, `e_2`, `e_3` | Pa | yes | Elastic moduli along the material axes 1, 2 and 3 |
| `nu_12`, `nu_13`, `nu_23` | – | yes | Poisson ratios. ν_ij = −ε_j/ε_i under a stress along axis i, so ν_ji = ν_ij · E_j/E_i. |
| `g_12`, `g_13`, `g_23` | Pa | yes | Shear moduli |
| `alpha_1`, `alpha_2`, `alpha_3` | 1/K | no | Thermal expansion along the material axes |

The compliance matrix MUST be positive definite (`error`) [M17].

The material axes follow from the element [M17]:

| Element | Axis 1, 2, 3 |
|---|---|
| Beam | Local x, y and z of the Beam [B8]. Axis 1 is along the member, for example the grain of timber. The Beam uses `e_1` for axial force and bending, `g_12` for shear along y, `g_13` for shear along z, and √(`g_12` · `g_13`) for torsion. |
| Shell | Axis 1 is local x rotated about local z by the `material_angle` of the Shell; axis 3 is local z [H10]. The Shell uses `e_1`, `e_2`, `nu_12` and `g_12` in its plane, and `g_13` and `g_23` for transverse shear. |
| Solid | The `material_axes` of the Solid, or the global axes [V4]. |

In the Analysis Model, each shell or solid element stores its material axes as `material_angle` or `material_axes` ([`analysis-model.md`](analysis-model.md) §4.2) [AM14].

*Example:* glulam GL24h with the grain along the member is `"orthotropic": { "e_1": 1.15e10, "e_2": 3.0e8, "e_3": 3.0e8, "nu_12": 0.4, "nu_13": 0.4, "nu_23": 0.3, "g_12": 6.5e8, "g_13": 6.5e8, "g_23": 6.5e7 }`.

### 2.3 Strength

Design codes are not part of the base Material [M4]. `strength` holds characteristic values in Pa under fixed key names, without partial factors [M10]:

| Key | Description | Typical categories |
|---|---|---|
| `f_y` | yield strength | steel, reinforcement, aluminium |
| `f_u` | tensile strength (of the wires, for cables) | steel, reinforcement, prestressing_steel, cable |
| `f_p01` | 0.1 % proof stress | prestressing_steel |
| `f_ck` | compressive strength (cylinder) | concrete |
| `f_ctm` | mean tensile strength | concrete |
| `f_m` | bending strength | timber |

Other strength values MAY be added as extra keys in Pa. The minimum breaking force of a cable depends on its cross-section and belongs to the Section. Code-specific values (partial factors, `f_cd` and so on) belong in a code extension, for example `extensions.eurocode`.

### 2.4 Additional

`additional` is a free object for values that are not part of the analysis, for example colour or a supplier code.

## 3. Section

A Section is a reusable object. It is defined in one of four ways [B14]:

| `definition` | Content |
|---|---|
| `explicit` | Explicit section properties (§3.2) |
| `parametric` | A shape type and its dimensions (§3.3) |
| `library` | A profile from a library: its designation and its explicit properties, copied in (§3.4) |
| `geometry` | User-defined or composite geometry (§3.5) |

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Section"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `definition` | enum | yes | One of the four above |
| `properties` | Section Properties | see below | Required for `explicit` and `library`. MAY be stored for `parametric` and `geometry` as computed values. Always the values before `modifiers`. |
| `modifiers` | object | no | Changes to single properties, §3.7 [M18] |
| `shape` | object | for `parametric` | §3.3 |
| `geometry` | object | for `geometry` | §3.5 |
| `provenance` | Provenance | for `library` | §1 |
| `reinforcement` | object | no | The reinforcement of a concrete Section as a drawing gives it: bars per side, stirrups and cover, §3.8 [M27] |
| `design_metadata` | object | no | Information for design checks, such as fabrication type or section class [B14] |

### 3.1 Section axes

Each Section has its own y/z coordinate system with an **origin**. The axes are parallel to the local y and z axes of the Beam (`conventions.md` §4). The Beam axis (the line I→J plus the offset) passes through the origin [B23].

- The centroid may differ from the origin. For `geometry` it follows from the coordinates. For `explicit` and `library` it is given by `properties.centroid` (default `[0, 0]`).
- For `parametric`, the origin is at the centroid of the shape.
- Solvers account for the eccentricity between origin and centroid.
- Alignment options such as "top flush" are still converted to explicit Beam offsets [B10]. The origin is part of the Section shape, not an alignment option.

*Example:* a steel girder and the same girder with a welded cover plate both have their origin at the top of the steel. When a Structural State replaces the Section [T3], the steel stays in place and only the centroid moves.

### 3.2 Section Properties

Properties are given about axes through the centroid, parallel to the Section y and z axes, not about the principal axes. Solvers derive the principal axes from `i_yz` [M11]. This matches the local axes of Beam results [P5].

| Key | Unit | Required | Description |
|---|---|---|---|
| `area` | m² | yes | A |
| `i_y`, `i_z` | m⁴ | yes | Second moments of area about y and z |
| `i_yz` | m⁴ | no, default 0 | Product of area |
| `i_t` | m⁴ | yes | Torsion constant |
| `shear_area_y`, `shear_area_z` | m² | no | Shear areas. If missing and not computed by the application, the Section has no shear deformation in that direction. An `explicit` or `library` Section without them that a Beam with element type `beam` uses gives one `warning` per Section [M12]. |
| `i_w` | m⁶ | no | Warping constant |
| `centroid` | [y, z] in m | no, default [0, 0] | Position of the centroid relative to the Section origin [B23] |
| `shear_centre` | [y, z] in m | no, default [0, 0] | Position of the shear centre relative to the centroid |

### 3.3 Parametric

`shape` has a `kind` and dimensions in m [M13]:

| `kind` | Dimensions |
|---|---|
| `rectangle` | `h`, `b` |
| `circle` | `d` |
| `circular_hollow` | `d`, `t` |
| `rectangular_hollow` | `h`, `b`, `t_w`, `t_f` (optional `r` outer and `r_i` inner corner radius) [M19, M26] |
| `i_section` | `h`, `b`, `t_w`, `t_f` (optional `r` root radius); doubly symmetric |
| `i_section_asymmetric` | `h`, `t_w`, `b_top`, `t_f_top`, `b_bottom`, `t_f_bottom`; unequal flanges, for example plate girders |
| `t_section` | `h`, `b`, `t_w`, `t_f`; flange at +z (top) [M20] |
| `t_section_inverted` | `h`, `b`, `t_w`, `t_f`; flange at −z (bottom) [M20] |
| `channel` | `h`, `b`, `t_w`, `t_f` |
| `angle` | `h`, `b`, `t` |

`h` is measured along local z and `b` along local y. Other shapes use `geometry`.

- `t_w` is the thickness of the web or webs, the walls parallel to z. `t_f` is the thickness of the flange or flanges, the walls parallel to y. For `rectangular_hollow` both are required; a tube with one wall thickness has `t_w` = `t_f` [M19].
- Without `r_i` a `rectangular_hollow` has a wall of constant thickness in its corners: the inner radius is `r` less the mean of `t_w` and `t_f`, not less than 0. That is right for cold-formed sections (EN 10219-2). A hot-finished section (EN 10210-2) has `r` = 1.5 t and `r_i` = 1.0 t [M26].
- The flange of a `t_section` is at the +z side, and the web hangs below it. A `t_section_inverted` is the same shape mirrored in y: the flange at the −z side and the web standing on it [M20]. Both have the origin at the centroid, as every parametric shape (§3.1).

### 3.4 Library profile

A library Section is copied in with its explicit `properties` and its `provenance` [M5]. Its shape MAY be stored in `shape` for drawing. A library Section cannot taper; convert it to `parametric` first [B13].

### 3.5 Geometry

`geometry` holds `parts`, `lines` or both, and optional `bars` [M14, M21]. At least one part or line is required. Each part has:

| Key | Type | Required | Description |
|---|---|---|---|
| `outline` | array of [y, z] | yes | Closed polygon, counterclockwise, without repeating the first point |
| `holes` | array of polygons | no | Polygons inside the outline, in either direction [M16] |
| `material` | UUID → Material | no | For composite Sections. Without it, the part uses the Material of the Beam Property. |
| `active_from` | UUID → Structural State | no | The State from which the part carries load [M15]; see §3.6. |

Each bar (reinforcement or prestressing steel as a point) has:

| Key | Type | Required | Description |
|---|---|---|---|
| `position` | [y, z] in m | yes | Centre of the bar |
| `area` | m² | yes | Cross-sectional area |
| `material` | UUID → Material | yes | For example a Material with category `reinforcement` or `prestressing_steel` |
| `active_from` | UUID → Structural State | no | The State from which the bar carries load [M15]; see §3.6. |

Each line (a thin-walled segment, §3.5.1) has [M21]:

| Key | Type | Required | Description |
|---|---|---|---|
| `start`, `end` | [y, z] in m | yes | End points of the centre line of the wall |
| `thickness` | m | yes | Wall thickness t, measured perpendicular to the centre line |
| `material` | UUID → Material | no | As for a part |
| `active_from` | UUID → Structural State | no | As for a part; see §3.6 |

The coordinates are relative to the Section origin, through which the Beam axis passes (§3.1). The centroid and the section properties are computed from the parts and bars, weighted by elastic modulus. Overlapping parts are invalid (`error`). A bar that lies outside every part is reported with a `warning`, because it may be intended (for example external prestressing in a box girder) [M14].

#### 3.5.1 Thin-walled lines

A line is a wall of a thin-walled section, given by its centre line and its thickness, as in GSA and most bridge programs [M21]. Its properties follow from thin-walled theory:

- Each line is a rectangle of length L (between `start` and `end`) and width t, centred on its centre line. A, the first moments and the second moments (including the own term L·t³/12 across the wall) are summed over the lines. Lines are never merged, so where lines meet or cross, the overlap counts once per line. This is intended: it is the usual thin-walled model.
- The torsion constant `i_t` follows from the network of the lines. Lines that are joined at their end points form a network. The closed cells of the network carry torsion by shear flow (Bredt, with the wall lengths and thicknesses of the cell, and the cells solved together where they share walls). The open branches add Σ L·t³/3. For a network without cells, `i_t` = Σ L·t³/3.
- Lines MAY overlap each other and MAY overlap parts. A line that overlaps a part is counted in both. A writer that wants no double counting uses parts only.
- The shear areas are computed by the application, as for parts.
- Two lines are joined where an end point of one lies on the other, at its end or in its middle (within 1e-6 m). Lines that only cross are not joined.

*Example:* a box girder with two webs of 2000 × 20 mm and flanges of 1200 × 30 mm at the centre lines is four lines: `{ "start": [-0.6, -1.0], "end": [0.6, -1.0], "thickness": 0.03 }`, the top flange at z = +1.0, and the webs from `[-0.6, -1.0]` to `[-0.6, 1.0]` and from `[0.6, -1.0]` to `[0.6, 1.0]` with thickness 0.02. A = 2 × 1.2 × 0.03 + 2 × 2.0 × 0.02 = 0.152 m², and `i_t` follows from one cell (Bredt).

*Note:* bars contribute to the stiffness of the Section. Prestressing (tendon geometry along the Beam, prestress force, losses) is not a Section property. It is a Tendon; see [`prestress.md`](prestress.md) [PT1].

### 3.6 Construction stages within a Section

Parts, lines and bars of a geometry Section MAY be activated in a later construction stage [M15]:

- Without `active_from`, a part, line or bar is active in the base model (State 0) and in every State.
- With `active_from`, it is active in that State and in every State that has it as an ancestor [T2]. It is inactive in parallel branches.
- The Section describes the final composition. For each State, the solver uses only the active parts and bars. Because the Beam axis passes through the Section origin [B23], the existing parts keep their position when the centroid moves.
- Stress history, such as stresses locked into the steel before the slab acts compositely, belongs to the analysis type, not to the Section [T4].
- An `active_from` that references a missing State is invalid (`error`). If no part is active in a State where the Beam is used, that is an `error`.

*Example:* a steel girder with a concrete slab. The steel part has no `active_from`. The slab part and its bars have `active_from` set to the State "Slab hardened". Before that State the girder carries load as steel alone, and after it as a composite section.

### 3.7 Modifiers

`modifiers` changes single Section Properties without losing the definition of the Section [M18]. It is an object with one entry per changed property. Each entry has exactly one of:

| Key | Meaning |
|---|---|
| `factor` | number > 0: the property is multiplied by this factor |
| `value` | number: the property gets this value, in the unit of §3.2 |

- The keys are the Section Property keys `area`, `i_y`, `i_z`, `i_yz`, `i_t`, `i_w`, `shear_area_y` and `shear_area_z`. Another key is invalid (`error`). `i_yz` only takes a `value`, because 0 times a factor stays 0.
- A modifier acts on the property as given (`explicit`, `library`) or as computed from the shape or geometry (`parametric`, `geometry`), for every `definition`. The shape, the geometry and the other properties stay as they are. The centroid and the shear centre are not changed.
- Modifiers change the stiffness only. Self-weight and mass follow from the unmodified `area` (`properties`, or the shape or geometry), so a modifier on `area` does not change them [M22]. Extra mass is added as masses, extra self-weight as a Load. *Example:* an `area` factor of 10 on a stiff link member gives 10 times the axial stiffness, not 10 times the weight.
- `properties` stores the values before modifiers. A reader applies `modifiers` to them.
- A modifier with `value` on `shear_area_y` or `shear_area_z` gives that shear area, also for an `explicit` or `library` Section without it [M12].
- A tapered Beam [B13] applies the modifiers at every position: a `factor` scales the interpolated value, a `value` is the same along the Beam.
- Stresses that an application computes from the shape use the modified properties for the forces, not for the shape.

*Example:* the torsion constant of a parametric box overwritten to 0.05 m⁴ and the bending stiffness about z halved, as GSA's section modifiers `TO` and `BY`:

```json
"modifiers": { "i_t": { "value": 0.05 }, "i_z": { "factor": 0.5 } }
```

### 3.8 Reinforcement

`reinforcement` describes the reinforcing steel of a concrete Section as a drawing does: the bars per side, the stirrups and the cover [M27]. It is for design checks and for drawing the Section. It does not change the Section Properties: steel that must count in the stiffness is given as `bars` of a geometry Section (§3.5), which a writer can make from this description. A Section with `reinforcement` is `parametric` or `geometry`; on an `explicit` or `library` Section, which has no outline, it is invalid (`error`).

| Key | Type | Required | Description |
|---|---|---|---|
| `material` | UUID → Material | yes | The reinforcing steel, a Material of the category `reinforcement` (another category gives a `warning`) |
| `cover` | m, ≥ 0 | yes | The concrete cover on the outermost steel: on the stirrups when there are any, else on the bars |
| `layers` | array | no | The rows of longitudinal bars, in the order from the face inwards per side |
| `stirrups` | object | no | `diameter` (m), `spacing` along the Beam (m) and `legs` (integer ≥ 1, default 2) |
| `row_gap` | m, > 0 | no | The clear distance between two rows at one side. Default: the largest of the two bar diameters and 0.025 m |

Each layer has:

| Key | Type | Required | Description |
|---|---|---|---|
| `side` | enum | yes | `bottom` (−z), `top` (+z), `left` (−y), `right` (+y) or `perimeter` (around a round Section) |
| `diameter` | m, > 0 | yes | The diameter of its bars |
| `count` | integer ≥ 1 | one of the two | The number of bars |
| `spacing` | m, > 0 | one of the two | The centre distance of the bars, for a slab strip or a wall: the layer then has the area of width / `spacing` bars, where the width is that of the Section at the level of the layer (around a perimeter: the circumference of the circle of the bars). Not at `left` or `right` |
| `axis_distance` | m, > 0 | no | The distance of the axis of the bars to the face, when the drawing gives that and not the cover |

The description is exact: every reader places the same bars. With e = `cover` + the stirrup diameter (0 without stirrups) and the faces of the Section taken from its outline (the lowest and highest z, and the outermost y at a level z):

- **Rows.** Without `axis_distance`, the axis of the first layer of a side lies at e + `diameter`/2 from the face. The axis of a next layer of the same side lies at the axis of the layer before + half its diameter + the row gap + `diameter`/2.
- **Bottom and top.** The bars lie at one level z, between y₀ + e + `diameter`/2 and y₁ − e − `diameter`/2, where y₀ and y₁ are the outermost faces at that level: one bar in the middle, more bars with equal distances from the first position to the last. A layer by `spacing` has round(width / `spacing`) bars (at least one) that share its area, at their spacing about the middle when that fits and else spread as counted bars.
- **Left and right.** The `count` bars of a side lie at equal distances between the upper side of the highest bottom bars and the lower side of the lowest top bars (without those: between the levels e from the bottom and the top face), not at those levels themselves, each at `axis_distance` (default as for the first row) from the face at its level.
- **Perimeter.** Only in a round Section (the shape `circle`, or a geometry outline whose points lie on one circle). The bars lie on a circle at the axis distance from the face, at equal angles, the first at the bottom. In a round Section the bars of a `bottom` or `top` layer lie within the same circle.
- **Stirrups.** A closed stirrup follows the outline at `cover` + half its diameter. Its area per length of the Beam is `legs` × π `diameter`²/4 / `spacing`.
- For bending about y, the bars below mid-height are the bottom reinforcement and the bars above it the top reinforcement; the axis distance of each is that of their centroid to its face.

Bars that do not fit (a layer outside the Section, a width less than twice e plus a bar) are invalid (`error`); a reader refuses the description and does not go on without it. A clear distance between bars that a code does not allow is for the application to report.

A geometry Section MAY have both `reinforcement` and `bars`. The `bars` count in the stiffness; a design check takes the description. A writer that makes the bars from the description keeps them the same.

*Example:* a beam of 400 × 1000 mm with four bars of 25 mm at the bottom, two of 16 mm at the top and stirrups of 10 mm every 200 mm with 40 mm cover. The bottom bars lie at 40 + 10 + 12.5 = 62.5 mm from the bottom, A_s = 1963 mm², and the stirrups give 785 mm²/m:

```json
"reinforcement": {
  "material": "1f2e3d4c-5b6a-4798-8a7b-6c5d4e3f2a03",
  "cover": 0.04,
  "layers": [
    { "side": "bottom", "count": 4, "diameter": 0.025 },
    { "side": "top", "count": 2, "diameter": 0.016 }
  ],
  "stirrups": { "diameter": 0.01, "spacing": 0.2, "legs": 2 }
}
```

*Note:* the reinforcement of Shells is in [`shells-solids.md`](shells-solids.md) §4.4 [H16]. Prestressing steel is a Tendon ([`prestress.md`](prestress.md)).

## 4. Taper

Taper rules are given in [`beams.md`](beams.md) §3.4 [B13].

## 5. Example

The [`examples/materials-sections.example.json`](../examples/materials-sections.example.json) file shows a steel and a concrete Material, a library HEA300, a parametric rectangle with its reinforcement, an explicit Section and a composite geometry Section.
