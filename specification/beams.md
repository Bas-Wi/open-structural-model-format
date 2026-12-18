# OSMF Elements and Beams

**Status:** Draft. All rules restate Agreed decisions from [`decisions.md`](decisions.md). The decision IDs are given in brackets.

Machine-readable schema: [`schemas/beams.schema.json`](../schemas/beams.schema.json).

This document defines the properties all elements share, the Beam and the Beam Property. Sections and Materials have their own documents.

## 1. Common element properties

Every element (Beam, Shell, Solid, Spring, Ground Spring, Constraint) has the common object properties of [`core-objects.md`](core-objects.md) §1, a `number` in the element sequence [O3] and a `group` label [O12]. In addition:

| Property | Type | Required | Description |
|---|---|---|---|
| `inactive` | boolean | no, default `false` | An inactive element stays in the Structural Model with its properties, but is excluded from the Analysis Model. Loads and mass on it are skipped with a `warning` [E1]. |

| `geometry_source` | array of UUID → Geometry Object | no | The imported objects this element was derived from [GM3]; see [`geometry.md`](geometry.md). |

*Note:* `inactive` is not for construction stages. Those use Structural States [E1, T1].

## 2. Beam

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Beam"`, `number`, `name`, `extensions`, `group`, `inactive` | | | See §1. |
| `node_i`, `node_j` | UUID → Node | yes | Start and end Node [B1]. |
| `beam_property` | UUID → Beam Property | no | Without it the Beam has no stiffness and no mass [B4]. |
| `arc_point` | array of 3 numbers | no | A point on the arc [B15], global `[x, y, z]` in m. Without it the Beam is straight [B2]. |
| `arc_segmentation` | Arc Segmentation | no | Mesh instruction for an arc [B3]; see §2.2. |
| `cable` | Cable | no | Only for a Beam whose Beam Property has `element_type` `cable`: its unstressed length or pretension [B29]; see §3.5. |

Rules:

- `node_i` and `node_j` MUST be different Nodes, and their positions MUST NOT coincide within 1e-6 m (`error`).
- Positions along the Beam are measured from Node I, along the arc length for an arc [B9].

### 2.1 Arc

A Beam is a circular arc from Node I to Node J through `arc_point` [B2]. `arc_point` may be any point strictly between I and J on the arc [B15]. If the three points are collinear within 1e-6 m, the Beam is invalid (`error`). Splines are outside the core [B2].

### 2.2 Arc segmentation

The Analysis Model receives straight segments [B3]. Arc Segmentation is an object with exactly one of [B16]:

| Key | Type | Meaning |
|---|---|---|
| `segments` | integer ≥ 1 | Fixed number of segments |
| `max_length` | number > 0 | Maximum segment length in m |
| `max_angle` | number > 0 | Maximum angle per segment in degrees |

Without `arc_segmentation`, an arc uses `{ "max_angle": 10 }`. `arc_segmentation` on a straight Beam is ignored with a `warning`.

### 2.3 Local axes

Local axes follow [`conventions.md`](conventions.md) §4 [B7, B8]. Local x runs from I to J, along the tangent for an arc, where the rule is applied at each point.

### 2.4 Beam without Beam Property

A Beam without `beam_property` has no stiffness and no mass [B4]:

- If it lies in or on a Shell or Solid, the mesh follows it.
- Loads on it are transferred to the underlying mesh. If it lies on nothing, a load on it is an `error`.
- It can serve as a Line in Line-to-Line and Point-to-Line Constraints.

## 3. Beam Property

A Beam Property is a shared definition referenced by Beams [O4, B5]. It has the common object properties and a `number` in its own sequence [O3].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"BeamProperty"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `element_type` | enum | yes | See §3.1 [B6]. |
| `material` | UUID → Material | yes | |
| `section_i` | UUID → Section | yes | Section at Node I, or over the full length. |
| `section_j` | UUID → Section | no | Section at Node J for a tapered Beam. Missing or equal to `section_i` means prismatic [B12, B18]. |
| `rotation` | number | no, default `0` | Section rotation about local x, in degrees [U2, B7]. |
| `offset_i`, `offset_j` | array of 2 numbers | no, default `[0, 0]` | Offset `[dy, dz]` in m [B10, B19]; see §3.2. |
| `releases_i`, `releases_j` | Release | no | Simple releases at I and J [B11, B20]; see §3.3. |
| `warping` | boolean | no, default `false` | Warping torsion with a seventh DOF at each end [B30]; see §3.6. |

### 3.1 Element types

Enum values for B6 [B17]:

| Value | Meaning |
|---|---|
| `beam` | Beam with shear deformation |
| `beam_no_shear` | Beam without shear deformation |
| `bar` | Axial force only |
| `strut` | Axial force only, compression-only |
| `tie` | Axial force only, tension-only |
| `cable` | Cable with sag under its own weight, tension-only, §3.5 [B28] |

For `bar`, `strut`, `tie` and `cable`, releases are ignored with a `warning`, because these types carry only axial force. This includes a release of `x`, so the member keeps its axial stiffness [B21].

### 3.2 Offsets

An offset is the vector from the Node to the actual member end (end = node + offset), in the local y and z axes of the node line I→J [B10]. These are the local axes after the Section `rotation` ([`conventions.md`](conventions.md) §4), as in GSA: with `rotation` = 90, an offset `[0, -0.5]` lies 0.5 m along the original +y [B27]. The centroid and the shear centre of the Section are in the same axes, so a Section and its offsets turn together. There are no axial offsets. Offsets at I and J are independent. Node geometry is unchanged. Section alignments (such as "top flush") are converted to explicit offsets on input [B10].

Beam Loads and self-weight act on the member axis, the line between the member ends (node + offset), not on the node line [B26]. A load at position s acts at the point s of the node line ([`loads.md`](loads.md) §2.3), moved by the offset interpolated linearly between `offset_i` and `offset_j`. Relative to the node line, each load therefore has an extra moment: the offset × the load. A program that applies Beam Loads on the node line adds this moment.

*Example:* a main girder with `offset_i` = `offset_j` = [0, −0.46] and a wind load along global Y. The load acts 0.46 m below the node line. In GSA this is the same: GSA applies Beam Loads on the offset axis.

### 3.3 Releases

A Release is an object with one key per local DOF at that end [B20], like the Simple Support of [`nodes.md`](nodes.md) §2:

| Key | DOF (local axes) |
|---|---|
| `x`, `y`, `z` | translation along local x, y, z |
| `xx`, `yy`, `zz` | rotation about local x, y, z |
| `w` | warping, for a Beam with `warping` (§3.6) [B31] |

Each value is `"connected"`, `"released"` or a DOF Behaviour [B24]. A missing key means connected. `w` takes only `"connected"` or `"released"`.

*Example:* a pinned end about both bending axes is `"releases_j": { "yy": "released", "zz": "released" }`.

A DOF Behaviour makes the end a spring or nonlinear hinge. It has the form and units of [`springs.md`](springs.md) §4.1, for example a rotational spring about local y and a pin about local z:

```json
"releases_i": { "yy": { "behaviour": "linear", "k": 5.0e7 }, "zz": "released" }
```

The hinge acts between the Node and the member end. Its deformation is the displacement of the member end minus that of the Node, in the local axes of the Beam, with the sign convention of [`springs.md`](springs.md) §4.2 [B24]. `fixed` is the same as `connected` and `free` the same as `released`.

Rules [B11, B24]:

- Releases along the length are not possible.
- One value per DOF and end, so a simple and a spring release on the same DOF cannot conflict.
- `curve` refers to a Spring Curve. Its `kind` MUST match the DOF, as [K13] (`error`).
- Releasing `x` or `xx` at both ends creates a mechanism and is reported with a `warning` [B22]. It is not an error, because Springs, Constraints or other members may restrain it. Releasing `yy` and `zz` at both ends is a normal pin-ended member.

### 3.4 Taper

Tapering follows B13:

- Both Sections MUST use the same definition method and shape type, otherwise the Beam Property is invalid (`error`).
- Parametric: dimensions vary linearly, and properties follow from the interpolated geometry.
- User-defined: same topology, and coordinates vary linearly.
- Explicit properties: values vary linearly.
- Profile library Sections cannot taper. Convert them to parametric first.
- Non-linear haunches: split the member.

### 3.5 Cable

A Beam with `element_type` `cable` is a cable: an elastic catenary between Node I and Node J [B28]. It has axial stiffness E·A from its Material and `section_i`, no bending, shear or torsional stiffness, and it carries tension only. Under its own weight it sags, so the force differs between I and J. A cable is the element for stays, hangers and suspension cables. A `tie` is a straight tension-only bar without sag.

A Cable object on the Beam gives its length or its force, with exactly one of [B29]:

| Key | Type | Meaning |
|---|---|---|
| `unstressed_length` | number > 0 | The length L0 of the cable without force, in m |
| `pretension` | number > 0 | The mean of the tensions at I and J in the reference state, in N |

The **reference state** is the cable alone, with its ends at the positions of Node I and Node J and only its own weight acting: w = ρ·A·|g| per m of unstressed length, along the project gravity [U4, M3]. A `pretension` defines L0 as the unstressed length that gives this mean tension in the reference state. The tension decreases as L0 grows, so L0 is unique. Without `cable`, L0 is the chord length l between the Nodes.

Rules [B28, B29]:

- A cable is straight: `arc_point` on a cable is invalid (`error`). It is one analysis element, never subdivided ([`analysis-model.md`](analysis-model.md) §4.4) [AM16].
- `cable` on a Beam whose Beam Property is not a `cable` is ignored with a `warning`. A Cable object with both keys or neither is invalid (`error`).
- Releases, offsets, `section_j` and `rotation` are ignored with a `warning` on a cable.
- Loads on a cable:
  - Self-weight, as for every element.
  - A Beam Line Load with forces only, uniform over the full length. Its total is the value times the chord length l, and a program spreads it uniformly along the cable. Other Beam Line Loads and Beam Point Loads are ignored with a `warning`; to load a cable at a point, split it at a Node.
  - A Beam Thermal Load `dt` and the `ex` of a Beam Strain Load change L0 by L0·(α·`dt` + `ex`) in a nonlinear calculation, and act as that strain in a linear one.
  - A Beam Initial Force Load `n` acts in a linear calculation as the strain −`n`/(E_eq·A), so a fully restrained cable gets the force `n`. In a nonlinear calculation it is ignored with a `warning`, because L0 gives the force there.
  - The other components of these Loads are ignored with a `warning`.
- The mass of a cable is ρ·A·L0.

Behaviour per calculation [B28]:

- In `linear_static`, `modal`, `linear_buckling`, `response_spectrum` and a linear stage, the cable is a straight bar between I and J with axial stiffness E_eq·A/l, linear in tension and compression, because its result is an increment on the force of the reference state. E_eq is the Ernst modulus at the mean tension T0 of the reference state:

  E_eq = E / (1 + (w·l_h)²·E·A / (12·T0³))

  with l_h the length of the chord projected on the plane normal to gravity. The pretension is not a load in these calculations, and the results do not include T0. A cable with T0 = 0 (weightless and not taut) has no stiffness, with a `warning`. With an `initial_case`, the cable acts with the tangent stiffness of the catenary at the end of that Case in place of E_eq ([`calculations.md`](calculations.md) §2.1). To include the pretension in a linear Case, model it as a Beam Initial Force Load ([`loads.md`](loads.md) §3.4) in a Loadcase of that Case.
- In `nonlinear_static` and in a nonlinear stage, the cable is an exact elastic catenary with unstressed length L0, whatever `geometric` is: tension-only, slack without stiffness, and its force follows from L0 and the positions of its ends. L0 acts from the start of the Case, at λ = 0; the self-weight and the loads on the cable follow λ like all other loads (§3.2.1 of [`calculations.md`](calculations.md)). A program MAY approximate the catenary, for example with several bar elements or with the Ernst modulus at the current tension, and reports that with an `info`.
- `beam_force` of a cable has only `n`; the other components are 0. At relative position ξ, `n` is the tension at the unstressed arc length ξ·L0 from I. The optional quantity `cable_geometry` gives its sag and length ([`results.md`](results.md) §4) [P29].
- In a Structural State, the delta `change_cable` gives a cable a new length or force, for example to shim a stay in a construction stage ([`structural-states.md`](structural-states.md) §3.6) [T12].

*Example:* a stay with `"cable": { "pretension": 4.5e6 }` from a pylon top at 60 m height to the deck at 120 m from the pylon, in a Beam Property with `element_type` `cable`, a steel Material and a Section of 0.0075 m². In a linear traffic Case it acts as a bar with the Ernst modulus at 4.5 MN; in the staged calculation it pulls with its unstressed length from the stage in which it is added.

### 3.6 Warping torsion

Without `warping`, torsion is St Venant torsion: the torque is G·i_t times the rate of twist. Open thin-walled Sections (I-girders, channels, the steel main girders of a bridge during erection) carry much of a torque by warping when the warping is restrained, and buckle laterally at a moment that depends on it. With `warping` = `true` a Beam follows Vlasov's theory of thin-walled beams [B30]:

- The torsion is about the shear centre of the Section (`shear_centre`, [`materials-sections.md`](materials-sections.md) §3.2), with St Venant stiffness G·i_t and warping stiffness E·i_w. Bending stays about the centroid. A transverse load on the Beam axis therefore twists a Beam whose shear centre is not on the axis.
- Each end of the Beam has a seventh DOF, the warping **w**: the rate of twist dθ/dx in rad/m.
- The warping DOF belongs to the Beam end, not to the Node, because warping is only continuous where the walls of the Sections are. Beams with `warping` that meet at a Node share it when their local x axes are collinear within 1e-3 rad (in either direction) and neither releases `w` there; otherwise each end has its own [B31]. A Node does not get a seventh DOF.
- `releases_i` or `releases_j` with `w` = `released` gives that end its own warping DOF, free: the bimoment there is zero.
- A Simple Support with `w` = `fixed` restrains the warping of the Beam ends at its Node ([`nodes.md`](nodes.md) §2) [AM17]. Without it the warping is free at a support, as a fork support.
- A Section without `i_w` gives a `warning` and St Venant torsion. A tapered Beam uses the Section at I for the warping, with a `warning`.
- `warping` is ignored on `bar`, `strut`, `tie` and `cable`.
- The results have the quantity `beam_warping` ([`results.md`](results.md) §4) [P30].
- In `linear_buckling` a Beam with `warping` includes the lateral torsional terms of its bending moments, so the lowest load factor of a girder in bending is its elastic critical moment.

A program that has no warping DOF uses St Venant torsion with a `warning`.

*Example:* a steel I-girder during erection, with end plates at the supports: a Beam Property with `warping` = `true` and an `i_section` Section, and Simple Supports with `"w": "fixed"` at the bearings.

## 4. Example

The [`examples/beams.example.json`](../examples/beams.example.json) file shows a straight Beam, an arc Beam with segmentation, a Beam without Beam Property and a tapered Beam Property with an offset and releases.
