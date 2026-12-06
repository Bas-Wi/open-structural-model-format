# OSMF Springs and Ground Springs

**Status:** Draft. All rules restate Agreed decisions from [`decisions.md`](decisions.md). The decision IDs are given in brackets.

Machine-readable schema: [`schemas/springs.schema.json`](../schemas/springs.schema.json).

This document defines the Spring, the Ground Spring, their Properties and the Spring Curve. Springs and Ground Springs are elements: they have a `number` in the element sequence [O3], a `group` label [O12] and the `inactive` flag [E1] (see [`beams.md`](beams.md) §1).

## 1. Ground Spring

A Ground Spring connects a Node, a line or a face to the ground [K1, N10]. It is used for complex and angled supports [N3], for line and area supports, and for elastic bedding.

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"GroundSpring"`, `number`, `name`, `extensions`, `group`, `inactive` | | | See [`beams.md`](beams.md) §1. |
| `node` | UUID → Node | one of three | A point support |
| `line` | Line | one of three | A line support: `{ "beam": UUID }` or `{ "shell": UUID, "edge": n }`, as for Constraints [C10] |
| `face` | Face | one of three | An area support or bedding: `{ "shell": UUID }` or `{ "solid": UUID, "face": n }` |
| `ground_spring_property` | UUID → Ground Spring Property | yes | |
| `orientation` | Orientation | no | Local axes; see §3. |

Rules [N10]:

- A Ground Spring has exactly one of `node`, `line` and `face` (`error`).
- The `distribution` of its Property MUST match: `point` for `node`, `line` for `line`, `area` for `face` (`error`).
- A rigid line support is a Ground Spring on a line with `fixed` DOFs. A bedding that acts only in compression uses `compression_only` [K4].
- A Beam used as a line may have no Beam Property [B4].

## 2. Spring

A Spring connects Node I and Node J with finite stiffness [K2].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Spring"`, `number`, `name`, `extensions`, `group`, `inactive` | | | See [`beams.md`](beams.md) §1. |
| `node_i`, `node_j` | UUID → Node | yes | `node_i` and `node_j` MUST be different Nodes. They MAY coincide in position. |
| `spring_property` | UUID → Spring Property | yes | |
| `rotation` | number | no, default `0` | Rotation about local x in degrees, as for Beams [B7, K9]. |
| `orientation` | Orientation | no | Only for coincident Nodes [K9]; see §3. |

## 3. Local axes

Orientation belongs to the instance, not to the Property [K1, K2].

An Orientation is an object with two global vectors [K8]:

| Key | Type | Description |
|---|---|---|
| `local_x` | [x, y, z] | Direction of local x |
| `local_xy` | [x, y, z] | Any vector in the local x-y plane, not parallel to `local_x`. Local z = x × xy, local y = z × x. |

Both vectors are normalised by the reader. Parallel vectors are invalid (`error`).

- **Ground Spring on a Node or a Solid face:** without `orientation`, local axes are the global axes. *Example:* a bearing on a slope of 5° about Global Y has `"local_x": [0.996, 0, 0.087], "local_xy": [0, 1, 0]`.
- **Ground Spring on a Beam, a Shell edge or a Shell:** without `orientation`, local axes are the local axes of the Beam or the Shell [B8, H10] at each point [N10]. With `orientation`, the given axes apply along the whole line or face.
- **Spring, distinct positions:** local x runs from I to J and the Beam rule applies [K2, B7, B8]. `rotation` is an extra rotation about local x. `orientation` is not allowed (`error`).
- **Spring, coincident positions** (closer than 1e-6 m, for example a bearing between deck and pier): the Beam rule cannot apply. Without `orientation`, the local axes are the global axes. `rotation` is not allowed (`error`).

## 4. Spring Property and Ground Spring Property

Both Properties are shared definitions with a `number` in their own sequence [O3, O4]. They define six DOFs in the local axes, without coupled cross terms [K3].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"SpringProperty"` or `"GroundSpringProperty"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `x`, `y`, `z`, `xx`, `yy`, `zz` | DOF Behaviour | no | One key per local DOF. A missing key means `free` [K10]. |
| `distribution` | enum | no, default `point` | Only Ground Spring Property: `point`, `line` or `area` [N10]; see §4.1 |
| `provenance` | Provenance | no | For library items, for example a bearing type [M5, M6]. |

### 4.1 DOF Behaviour

A DOF Behaviour is an object with a `behaviour` and its parameters [K4, K10]:

| `behaviour` | Parameters | Meaning |
|---|---|---|
| `free` | – | No stiffness |
| `fixed` | – | Rigid |
| `linear` | `k` | Linear stiffness |
| `compression_only` | `k` | Stiffness only under compression |
| `tension_only` | `k` | Stiffness only under tension |
| `gap` | `k`, `gap_pos`, `gap_neg` | No stiffness until the gap closes, then `k` |
| `elastic_plastic` | `k`, `yield_pos`, `yield_neg`, optional `history` | Linear up to the yield force or moment, then constant; with `history` true, unloading with `k` [K15] |
| `curve` | `curve` (UUID → Spring Curve) | Piecewise-linear curve [K5] |

Units: `k` in N/m for `x`, `y`, `z` and N·m/rad for `xx`, `yy`, `zz`. Gap in m or rad. Yield in N or N·m. For a Ground Spring Property with `distribution` `line`, `k`, yield and the force or moment of a Spring Curve are per m of length; with `area`, per m² [N10]. *Example:* a bedding modulus of 50 MN/m³ is `"z": { "behaviour": "compression_only", "k": 5.0e7 }` with `distribution` `area`. `gap_pos`, `gap_neg`, `yield_pos` and `yield_neg` are magnitudes (≥ 0); the sign follows from the name [K11].

*Example:* an elastomeric bearing that is stiff vertically and only acts in compression:

```json
"z": { "behaviour": "compression_only", "k": 2.0e9 },
"x": { "behaviour": "linear", "k": 3.5e6 },
"y": { "behaviour": "linear", "k": 3.5e6 }
```

### 4.2 Sign convention

- Spring deformation is u_J − u_I in local axes; positive is elongation [K6].
- Ground Spring deformation is the Node displacement along the local axis [K6].
- Compression is negative deformation [K12]. For a Ground Spring with local z up, a Node moving down compresses it. `compression_only` therefore acts when the deformation is negative, and `tension_only` when it is positive. The direction of the local axis therefore matters: a Ground Spring with local z pointing down would see tension when the Node moves down.

A `gap` has no force between −`gap_neg` and +`gap_pos`, and beyond that `k` times the deformation past the limit. It serves both a contact that closes and a device with a free travel, such as the stroke of a bearing; there is no separate `lockup` behaviour [K14]. A `lockup` behaviour is invalid (`error`); a reader MAY read it as a `gap` with `travel_pos` and `travel_neg` as `gap_pos` and `gap_neg`, with a `warning`. Speed-dependent behaviour, such as a shock transmission unit that locks under fast loads, is outside the base format and MAY be stored in an extension [K7].

By default `elastic_plastic` and `curve` have no history [K15]. The force follows the relation on the total deformation, and unloading follows the same line, so no permanent deformation remains, also over load steps, stages and an `initial_case` ([`calculations.md`](calculations.md) §3.1) [R32].

An `elastic_plastic` DOF with `history` = `true` (default `false`) is elastic–perfectly plastic with history [K15]. It has a plastic deformation d_p, 0 at the start. The force is k (d − d_p), limited to `yield_pos` and −`yield_neg`; while the force is at a limit and the deformation grows past it, d_p grows so that the force stays at the limit. Unloading follows the slope k, so d_p remains as a permanent deformation. d_p is carried over the load steps of a Case, from stage to stage, and from the `initial_case` to the Case that starts from it. Within one step, and so in `linear_static` without `initial_case`, the result is the same as without history. `history` on another behaviour is invalid (`error`). *Example:* a friction bearing modelled as `elastic_plastic` with the friction force as yield: after a temperature stage it keeps its slip, so the next stage starts from the shifted position.

Friction and hysteresis are outside the base format [K7].

### 4.2.1 Use in a calculation

The behaviours other than `free`, `fixed` and `linear` are nonlinear. They are iterated per Case in every static calculation, also `linear_static`, and then superposition does not hold for that Case ([`calculations.md`](calculations.md) §3.1) [R32]. In `modal` and `linear_buckling` they act with their tangent stiffness ([`calculations.md`](calculations.md) §3.3, §3.4) [R33].

### 4.3 Fixed DOFs

A `fixed` DOF on a Ground Spring is a rigid support in its local axes, for example an angled support. A Simple Support and a Ground Spring on the same global DOF give a `warning` and the Simple Support wins [N9].

## 5. Spring Curve

A Spring Curve is a reusable shared definition with a `number` in its own sequence [K5].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"SpringCurve"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `kind` | enum | yes | `force_displacement` (N, m) or `moment_rotation` (N·m, rad) [K13] |
| `points` | array of [x, f] | yes | At least 3 points |
| `out_of_range` | `"hold"` or `"extrapolate"` | yes | Behaviour beyond the first and last point [K5] |

Rules [K5]:

- x is strictly increasing.
- The curve passes through (0, 0).
- The curve covers a negative and a positive range.
- Unloading follows the same curve.
- A `force_displacement` curve on a rotational DOF, or a `moment_rotation` curve on a translational DOF, is invalid (`error`) [K13].

## 6. Example

The [`examples/springs.example.json`](../examples/springs.example.json) file shows a zero-length bearing Spring between deck and pier, an angled Ground Spring, a temporary support for the construction stages, a compression-only bedding under a slab, their Properties and a Spring Curve.
