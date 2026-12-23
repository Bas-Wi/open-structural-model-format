# OSMF Loadcases and Loads

**Status:** Draft. All rules restate Agreed decisions from [`decisions.md`](decisions.md). The decision IDs are given in brackets.

Machine-readable schema: [`schemas/loads.schema.json`](../schemas/loads.schema.json).

This document defines the Loadcase and the Loads that act directly on Nodes, Beams, Shells and Solids. Free Loads and the Load Plane have their own document.

## 1. Loadcase

A Loadcase is a source of load, such as dead load, traffic or temperature [L1]. It has the common object properties of [`core-objects.md`](core-objects.md) §1 and a `number` in its own sequence [O3]. It does not belong to a Group [O12].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Loadcase"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `category` | enum | yes | `permanent`, `prestress`, `variable`, `accidental`, `seismic` or `unknown` [L13, L26]. `unknown` is for an import from a program that has no category; an application that needs the category asks the user. |
| `self_weight_factor` | number | no, default 0 | Factor on the self-weight [L11]; see §1.1 |
| `self_weight_state` | UUID → Structural State | no | Restricts the self-weight to what becomes active in that State [L12]; see §1.1 |

Code-specific data, such as combination factors or a finer kind of action (traffic, wind, snow), belongs in a code extension, for example `extensions.eurocode` [L13].

### 1.1 Self-weight

- The self-weight is ρ·g per unit volume, from the Material density and the project gravity vector [M3, U4]. It acts in the direction of gravity.
- With `self_weight_factor` = f, the Loadcase contains f times the self-weight of every active element. The self-weight of a Beam acts on its centroid line, the member axis (with its offsets) moved by the centroid of the Section, and not on the member axis itself as Beam Loads do [B26, B33]; see [`beams.md`](beams.md) §3.2. Elements without stiffness (a Beam without Beam Property) have no self-weight [B4]. Inactive elements are skipped [E1].
- The `mass_factor` of a Shell Property or Solid Property does not change the self-weight; it applies to the mass only [L20].
- With `self_weight_state`, only the self-weight of what becomes active in that State is included: elements added in that State, and parts and bars of a geometry Section whose `active_from` is that State [L12, M15, T3]. This prevents the self-weight of earlier stages from being counted twice when stages are added up.
- `self_weight_state` without a `self_weight_factor` other than 0 is ignored with a `warning`.
- The weight of wet concrete that does not yet add stiffness is an ordinary Load [L12].

## 2. Common Load properties

Every Load has the common object properties and a `number` in the sequence of its Load type [O15]. It does not belong to a Group [O12].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `loadcase` | UUID → Loadcase | yes | [L1] |
| `source` | UUID → Load | no | Only in an Analysis Model: the Load this analysis Load comes from [AM5] |

Rules:

- Several Loads of the same type on the same object and Loadcase are allowed. They add up [L2].
- A Load on an inactive element is skipped with a `warning` [E1].
- Load components are stored in an object with one key per component. A missing key means 0 [L17]. At least one component MUST be non-zero (`warning` otherwise). A Beam or Shell Thermal Load with a temperature profile (§2.4) may leave out `values`.

### 2.1 Components

| Object | Keys | Units |
|---|---|---|
| Force and moment | `fx`, `fy`, `fz`, `mx`, `my`, `mz` | N and N·m; per m for line loads |
| Force | `fx`, `fy`, `fz` | N/m for line loads, N/m² for area loads, N/m³ for body loads |
| Temperature | `dt` (K), `dt_x`, `dt_y`, `dt_z` (K/m) | [L15] |
| Strain | `ex`, `ey`, `ez`, `gxy`, `gyz`, `gzx` | – |
| Beam strain | `ex` (–), `ky`, `kz` (1/m) | [L22] |
| Beam force | `n` (N), `my`, `mz` (N·m) | [L23] |
| Displacement | `ux`, `uy`, `uz` (m), `rx`, `ry`, `rz` (rad) | [L21] |

The Beam components use the names of the Beam results [P9]. `ky` and `kz` are curvatures, the change of the rotation about local y and z along local x. An imposed Beam strain gives the strain ex + ky·z − kz·y at a point (y, z) of the section, so `ky` = α·`dt_z` and `kz` = −α·`dt_y` give the same effect as a Beam Thermal Load [L22].

`dt` is a uniform temperature change. `dt_x`, `dt_y` and `dt_z` are temperature gradients along the local x, y and z axes, in K/m. A code value given as a difference between two faces is converted by dividing it by the distance between those faces [L15].

On a Solid, `dt` is the temperature change at the centroid of the volume of the whole Solid, and the gradients act along the global axes from there: at a point p, ΔT = `dt` + `dt_x`·(x − x_c) + `dt_y`·(y − y_c) + `dt_z`·(z − z_c). The field is linear over the whole Solid and continuous between its analysis elements [L27].

### 2.2 Coordinate system

`coordinate_system` is `global` or `local` where the table in §3 allows it. Local means the local axes of the loaded element [L2, L3, L4]. Solids have no local axes, so Solid Loads are always global [V4].

### 2.3 Positions along a Beam or an edge

Beam Line, Beam Point, Beam Strain, Beam Initial Force and Edge Loads have [L14]:

| Property | Type | Required | Description |
|---|---|---|---|
| `positions` | enum | no, default `relative` | `relative`: 0 to 1 of the length. `absolute`: distance in m from the start. |

Positions on a Beam are measured from Node I, along the arc for an arc [B9]. With offsets, the load acts on the member axis, at the point s of the node line moved by the interpolated offset ([`beams.md`](beams.md) §3.2) [B26]. Positions on an edge are measured from corner k of edge k [L7]. A position outside the Beam or the edge is invalid (`error`).

### 2.4 Temperature profile

A Beam Thermal Load and a Shell Thermal Load may carry a non-linear temperature profile, for example the non-linear temperature difference of a bridge deck in EN 1991-1-5 §6.1.4.2, Fig. 6.2 [L24, L25]. A profile is an array of Profile Points:

| Property | Type | Required | Description |
|---|---|---|---|
| `z` | number | yes | Coordinate in m. For a Beam: the section coordinate (y or z) from the Section origin. For a Shell: local z from the middle surface of the plate. |
| `dt` | number | yes | Temperature change in K at that coordinate |

Rules:

- A profile has at least 2 points with strictly increasing `z` (`error` otherwise). The temperature varies linearly between points and is 0 outside the first and the last point. A step is made with two points a small distance apart.
- The profile adds to the linear components: the temperature change at a point is the sum of `dt`, the gradients times the coordinates, and the profile values. Code components such as ΔTu, ΔTM and ΔTE can therefore be given separately or together.
- The solver splits the temperature change T into an equivalent linear part, which acts on the element, and a self-equilibrating part, which only gives stresses (§2.4.1 and §2.4.2).
- A program that cannot take a profile converts it to the equivalent `dt` and gradients and reports a `warning` that the self-equilibrating stresses are lost [L24].

#### 2.4.1 Beam

`profile_z` varies with section z and is constant over y. `profile_y` varies with section y and is constant over z. The profile acts over the whole Beam [L24].

- The Section MUST have a known shape: parametric, library profile or geometry (`error` for a Section with explicit properties only) [M13, M14]. For a geometry Section, E and α are those of each part, and only the parts and bars active in the State count [M15]. A tapered Beam is evaluated at each position [B12].
- The equivalent imposed strain is the plane field e(y, z) = `ex` + `ky`·z − `kz`·y with the same meaning as a Beam Strain Load [L22]. `ex`, `ky` and `kz` follow from ∫ E·(α·T − e) dA = 0, ∫ E·(α·T − e)·y dA = 0 and ∫ E·(α·T − e)·z dA = 0 over the active section. For a linear T and one Material this is the same as `ky` = α·`dt_z` and `kz` = −α·`dt_y` (§2.1).
- The self-equilibrating stress is σE = E·(e − α·T). It has no resultant force or moment, so it does not change the Beam forces or the displacements. It is added to `sx` of the `beam_section` result ([`results.md`](results.md) §4).

#### 2.4.2 Shell

`profile` varies through the thickness, from the middle surface of the plate after alignment and `offset` [H8]. Points outside the thickness are ignored; this keeps one profile valid where the thickness varies [L25].

- The equivalent part is a uniform change and a gradient in local z, found as for a Beam over the thickness: ∫ (T − T_lin) dz = 0 and ∫ (T − T_lin)·z dz = 0 with T_lin = `dt` + `dt_z`·z. It acts as `dt` and `dt_z` of the same Load would, also on a Shell with an explicit plate stiffness [H15].
- The self-equilibrating stress is the in-plane stress of the strain α·(T_lin − T) with in-plane expansion restrained, for an isotropic Material σE = E·α·(T_lin − T)/(1 − ν) in both in-plane directions. It is added to `sx` and `sy` of the `shell_stress` result at each layer.

## 3. Load types

| Type | On | Content | `coordinate_system` |
|---|---|---|---|
| `NodeLoad` | `node` | Force and moment | `global` only, because a Node has no local axes [N1, L16] |
| `BeamLineLoad` | `beam` | §3.1 | `global` or `local` |
| `BeamPointLoad` | `beam` | `position`, Force and moment `values` | `global` or `local` |
| `BeamThermalLoad` | `beam` | `values` (`dt`, `dt_y`, `dt_z`), optional `profile_y`, `profile_z` (§2.4) | local |
| `BeamStrainLoad` | `beam` | §3.4 | local [L22] |
| `BeamInitialForceLoad` | `beam` | §3.4 | local [L23] |
| `SupportDisplacementLoad` | `node` or `ground_spring` | §3.5 | §3.5 [L21] |
| `ShellFaceLoad` | `shell` | §3.2 | `global` or `local` |
| `ShellEdgeLoad` | `shell`, `edge` | §3.3 | `global` or `local` |
| `ShellThermalLoad` | `shell` | `values` (`dt`, `dt_x`, `dt_y`, `dt_z`), optional `profile` (§2.4) | local |
| `SolidBodyLoad` | `solid` | Force `values` per volume, uniform | global |
| `SolidSurfaceLoad` | `solid`, `face` | As §3.2 on face `face` | global |
| `SolidEdgeLoad` | `solid`, `face`, `edge` | As §3.3 [V7] | global |
| `SolidThermalLoad` | `solid` | `dt`, `dt_x`, `dt_y`, `dt_z` | global |
| `SolidStrainLoad` | `solid` | Strain `values` | global |

Buoyancy and rotary loads on Solids are outside the core [L5].

### 3.1 Beam Line Load

| Property | Type | Required | Description |
|---|---|---|---|
| `coordinate_system` | enum | yes | `global` or `local` |
| `positions` | enum | no | §2.3 |
| `start`, `end` | number | no | Start and end position. Default 0 and the full length. `start` < `end`. |
| `values_start` | Force and moment | yes | Values per m at `start` [L3] |
| `values_end` | Force and moment | no | Values per m at `end`. Default equal to `values_start`. |
| `projection` | enum | no, default `true_length` | For `global`: `true_length` or `projected` onto the plane normal to the load direction, as [L8] for face loads [L19] |

Values vary linearly between `start` and `end` [L3]. The line load may contain distributed moments `mx`, `my` and `mz` in N·m/m [L18].

### 3.2 Face load distribution

A Shell Face Load and a Solid Surface Load have:

| Property | Type | Required | Description |
|---|---|---|---|
| `coordinate_system` | enum | yes for Shells | `global` or `local` |
| `area` | enum | no, default `true` | For `global`: `true` or `projected` area [L8] |
| `distribution` | enum | yes | `uniform`, `corners` or `field` [L10] |
| `values` | Force | for `uniform` | Values per m² |
| `corner_values` | array of Force | for `corners` | One item per corner, in the order of the outline [L6] |
| `field` | array of 3 Field Points | for `field` | Each `{ "point": [x, y, z], "values": Force }` [L10] |

Rules [L6, L10]:

- `corners` is allowed only on a Shell outline or Solid face with 3 or 4 corners (`error` otherwise). A triangle interpolates linearly, a quadrilateral bilinearly.
- `field` is allowed on any Shell or face. The values are the linear field through the three points, evaluated at the projection of each point onto the plane of the three points. The three points MUST NOT be collinear within 1e-6 m (`error`) [F10].
- Openings carry no load.

### 3.3 Edge load

| Property | Type | Required | Description |
|---|---|---|---|
| `edge` | integer ≥ 1 | yes | Edge number [H14] |
| `coordinate_system` | enum | yes for Shells | `global` or `local` |
| `positions`, `start`, `end` | | no | §2.3 and §3.1. Default the full edge [L7]. |
| `values_start` | Force | yes | Values per m at `start` |
| `values_end` | Force | no | Default equal to `values_start` |

### 3.4 Beam Strain and Beam Initial Force Load

| Property | Type | Required | Description |
|---|---|---|---|
| `positions`, `start`, `end` | | no | §2.3 and §3.1. Default the full length. |
| `values` | Beam strain or Beam force | yes | Uniform between `start` and `end` |

A Beam Strain Load imposes a strain and curvature, for example for shrinkage or precamber [L22]. `ex` > 0 is elongation. A free Beam deforms without internal forces; a restrained Beam gets forces.

A Beam Initial Force Load gives the Beam an initial internal force, for example a prestressing force [L23]. It uses the sign convention of the Beam results, so `n` > 0 is tension [P5]. It acts as the imposed strain ex = −n/(E·A), ky = −my/(E·Iy) and kz = −mz/(E·Iz): a fully restrained Beam keeps the force, and a free Beam loses it by deforming. In a geometrically nonlinear analysis the initial force also acts in the geometric stiffness.

### 3.5 Support Displacement Load

A Support Displacement Load moves the ground under a support, for example a settlement [L21]. It has exactly one of (`error` otherwise):

| Property | Type | Description |
|---|---|---|
| `node` | UUID → Node | A Node with a Simple Support. `values` are in global axes. |
| `ground_spring` | UUID → Ground Spring | `values` are in the local axes of the Ground Spring, and act along its whole line or face [N10]. |
| `values` | Displacement | Required. The ground displacement |

Rules [L21]:

- On a Node, a component on a DOF that is not `fixed` in the Simple Support is invalid (`error`).
- On a Ground Spring, the ground end moves and the spring deforms between the ground and the structure. A component on a `free` DOF of the Ground Spring Property has no effect (`warning`).
- `coordinate_system` follows from the target and is not stored.

## 4. Example

The [`examples/loads.example.json`](../examples/loads.example.json) file shows six Loadcases (self-weight with wet concrete, staged self-weight of the slab, traffic, temperature, settlement and prestress) and a Load of each main type, including non-linear temperature profiles on a Beam and a Shell, a Beam Strain Load, a Beam Initial Force Load and a settlement of a support.
