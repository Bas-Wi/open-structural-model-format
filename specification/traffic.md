# OSMF Influence and Traffic

**Status:** Draft. All rules restate Agreed decisions from [`decisions.md`](decisions.md). The decision IDs are given in brackets.

Machine-readable schemas: [`schemas/traffic.schema.json`](../schemas/traffic.schema.json) for Carriageways, Vehicles and Traffic Load Models, and [`schemas/calculations.schema.json`](../schemas/calculations.schema.json) for the Analysis Types `influence` and `traffic`.

This document defines influence lines and surfaces, the carriageways and lanes of a bridge deck, vehicles, traffic load models and the moving-load envelope [TR1]. The core stores traffic in a form that does not depend on a design code. The values of a code, such as Load Model 1 of EN 1991-2 with its α factors, are data in that form [TR1]. Fatigue with vehicle crossings and dynamic amplification are outside this version [TR9].

Carriageways, Vehicles and Traffic Load Models are stored in `structural/model.json` under `carriageways`, `vehicles` and `traffic_load_models`. Each has the common object properties of [`core-objects.md`](core-objects.md) §1 and a `number` in its own sequence [O3]. None of them belongs to a Group [O12].

## 1. Influence

An Analysis Task with `kind` = `influence` moves a unit load over a set of load points and stores, for each load point, the results of that load alone [TR2]. A result of one load point is the influence value: the result per newton of load at that point. Over all load points, it is an influence line (points along a line) or an influence surface (points on a grid).

| Key | Type | Required | Description |
|---|---|---|---|
| `load_plane` | UUID → Load Plane | yes | The unit load is a Free Point Load on this Load Plane, distributed to the elements as [`free-loads.md`](free-loads.md) §2 [TR2] |
| `load_points` | Load Points | yes | Where the unit load acts; see below |
| `direction` | array of 3 numbers | no | Global unit vector of the unit load, within 1e-6 (`error`). Default: the direction of the project gravity [U4]. |
| `quantities` | array of quantity names | no, default `["beam_force"]` | The result quantities to store, from [`results.md`](results.md) §4 |
| `list` | UUID → List | no | Only the entities of these elements and Nodes get influence values [TR2] |

Load Points is an object with exactly one of [TR2]:

| Key | Content |
|---|---|
| `points` | Array of global points `[x, y, z]` in m |
| `line` | `{ "points": [[x, y, z], …], "spacing": ds }`: points every `ds` m along a polyline of at least 2 points, starting at the first point and including the last; an influence line |
| `carriageways` | `{ "carriageways": [UUID, …], "spacing": [ds, dt] }`: a grid on each Carriageway (§2), every `ds` m along its axis and every `dt` m across its full width, edges included; an influence surface |

Rules [TR2]:

- The Task has exactly one Case (`error`). Its `loads` are ignored with a `warning` when not empty. The unit load is 1 N.
- The calculation is linear static ([`calculations.md`](calculations.md) §3.1). Nonlinear DOF behaviours of springs act with their stiffness k at zero deformation, as in a modal Case (§3.3 of [`calculations.md`](calculations.md)), so that influence values superpose. A program that iterates them reports so with a `warning`.
- A load point that does not reach any element of the Load Plane ([`free-loads.md`](free-loads.md) §1.2) has no influence values. It is left out of the results with an `info`.
- An `initial_case` is not allowed (`error`): influence values are always about the unloaded structure.

### 1.1 Results

The Case group of an `influence` Case ([`results.md`](results.md) §2) holds [TR3]:

| Item | Content |
|---|---|
| `load_points` | float64 array load points × 3: the global position of each load point that has values, in the order of the first axis of `values` |
| attribute `unit_load` | 1.0: the load in N |
| attribute `direction` | The global unit vector of the load, 3 numbers |
| `<quantity>/values` | load points × entities × [positions] × components: the result of the unit load at each load point |

The other items of a quantity group (`positions`, `entity_index` and the attributes) are as [`results.md`](results.md) §3. `entity_index` indexes the second axis of `values`.

*Example:* the influence surface of `my` at mid-span of a beam element is `beam_force/values[:, k, 5, 4]` with k the row of that element and position 5 of 11: one value per load point, in N·m per N.

## 2. Carriageway

A Carriageway is the part of a deck that traffic can use, with its lanes [TR4].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Carriageway"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `load_plane` | UUID → Load Plane | yes | The plane its loads act on [TR4] |
| `axis` | array of points | exactly one of `axis` and `alignment` (`error`) | At least 2 global points `[x, y, z]`: the axis as a polyline, in the direction of travel [TR4] |
| `alignment` | Alignment Range | see `axis` | The axis as a part of an Alignment [TR11]; see below |
| `width` | number > 0 | yes | Width in m, symmetric about the axis |
| `lanes` | array of Lane | no | Physical lanes; see §2.1 |

An Alignment Range is `{ "alignment": UUID → Alignment, "from": station, "to": station, "offset": number }` ([`geometry.md`](geometry.md) §5) [TR11]:

- The axis runs at `offset` (default 0) from the Alignment, from station `from` to station `to`, in the direction of travel. `from` greater than `to` is travel against the stations. The two MUST differ and lie on the Alignment (`error`).
- `offset` has the sign of the Alignment, positive to the left when looking along increasing stations. The offsets of the lanes have the sign of the Carriageway, positive to the left when looking in the direction of travel.
- The height of the axis is that of the Alignment at the same station.

Rules:

- The axis points SHOULD lie in the Load Plane; a point more than 1e-3 m from it gives a `warning`, and is projected on the plane.
- Positions across the Carriageway are offsets from the axis in m, positive to the left when looking along the axis. The width runs from −`width`/2 to +`width`/2.
- Two Carriageways of one Traffic Task share one lane numbering (§4.1). A Carriageway does not overlap another one of the same Task (`warning`).

### 2.1 Lanes

A Lane is a physical lane, for example a marked lane of an existing bridge [TR4]:

| Key | Type | Required | Description |
|---|---|---|---|
| `offset` | number | yes | Offset of the lane centre from the axis, m |
| `width` | number > 0 | yes | m |
| `loaded` | boolean | no, default `true` | `false` for a part that only takes the load of the remaining area, such as a hard shoulder |
| `direction` | enum | no, default `positive` | `positive` (along the axis) or `negative`; for information and later use [TR9] |
| `name` | string | no | |

A lane MUST lie within the Carriageway (`error`). Lanes do not overlap (`error`).

## 3. Vehicle

A Vehicle is a set of wheel loads that moves as one [TR5].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Vehicle"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `axles` | array of Axle | yes | At least one |

An Axle is `{ "position": s, "wheels": [Wheel, …] }`: `s` is the position of the axle in m along the direction of travel, from the vehicle reference point; positive is forward. A Wheel is:

| Key | Type | Required | Description |
|---|---|---|---|
| `offset` | number | yes | Offset of the wheel centre from the vehicle centre line, m, positive to the left |
| `load` | number ≥ 0 | yes | Wheel load in N, acting along the gravity direction |
| `contact` | array of 2 numbers > 0 | no | Contact area `[width across, length along]` in m. Without it, a point load. |

The vehicle reference point lies on its centre line. A load model places it on the lane centre line (§4).

*Example:* the tandem system of lane 1 of LM1 (EN 1991-2) with αQ = 1: two axles 1.2 m apart, two wheels 2.0 m apart, 150 kN per wheel on 0.4 × 0.4 m:

```json
{ "id": "…", "type": "Vehicle", "number": 1, "name": "TS lane 1",
  "axles": [
    { "position": 0.6, "wheels": [ { "offset": 1.0, "load": 150000, "contact": [0.4, 0.4] }, { "offset": -1.0, "load": 150000, "contact": [0.4, 0.4] } ] },
    { "position": -0.6, "wheels": [ { "offset": 1.0, "load": 150000, "contact": [0.4, 0.4] }, { "offset": -1.0, "load": 150000, "contact": [0.4, 0.4] } ] }
  ] }
```

## 4. Traffic Load Model

A Traffic Load Model says which loads act in which lane [TR6].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"TrafficLoadModel"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `placement` | enum | no, default `lanes` | `lanes`: loads per lane number, §4.1. `anywhere`: one Vehicle at the most unfavourable place on the Carriageway, §4.2. |
| `lanes` | array of Lane Load | for `lanes` | Lane Load of lane 1, 2, 3, …; the last entry applies to every further lane |
| `remaining_udl` | number ≥ 0 | no, default 0 | Uniform load in N/m² on the remaining area |
| `notional_lanes` | Notional Lanes | no | How lanes are formed when a Carriageway has no `lanes`; §4.1 |
| `vehicle` | UUID → Vehicle | for `anywhere` | |

A Lane Load is `{ "vehicle": UUID → Vehicle, "udl": q }`, both optional: one Vehicle in the lane, and a uniform load q in N/m² over the lane [TR6].

*Example:* LM1 with α factors 1 is `lanes` = [TS lane 1 with 9 kN/m², TS lane 2 with 2.5 kN/m², TS lane 3 with 2.5 kN/m², only 2.5 kN/m²] and `remaining_udl` = 2500. The α factors of a National Annex are in the Vehicle loads and the `udl` values.

### 4.1 Lanes and lane numbering

With `placement` = `lanes` [TR6, TR7]:

- A Carriageway with `lanes` uses those lanes. The lanes with `loaded` = `false` are remaining area.
- A Carriageway without `lanes` gets notional lanes. Notional Lanes is `{ "width": w, "rule": r }` with `w` the lane width in m (default 3.0) and `r` one of:
  - `fixed`: n = floor(`width`/w) lanes of width w.
  - `en_1991_2`: Table 4.1 of EN 1991-2 with w = 3 m: one lane of 3 m below 5.4 m; two lanes of half the width from 5.4 m to below 6 m; otherwise floor(`width`/3) lanes of 3 m.
  Without `notional_lanes`, the rule is `en_1991_2`. The rest of the width is remaining area. Notional lanes may lie anywhere across the Carriageway, side by side without overlap.
- The lane numbering is the most unfavourable one, for each result separately: the program chooses which lane gets Lane Load 1, which Lane Load 2, and so on, and for notional lanes also where they lie. Lanes of all Carriageways of the Task are numbered together.
- The Vehicle of a Lane Load runs on the centre line of its lane, at the most unfavourable position along it. A Vehicle wider than its lane is allowed.
- The `udl` of a lane and the `remaining_udl` act only where they make the result less favourable. A program that loads full lanes or areas reports so with an `info`.
- A lane may stay unloaded when that is less favourable.

### 4.2 Anywhere

With `placement` = `anywhere`, one `vehicle` is placed at the most unfavourable position and orientation (along or against the axis) within the Carriageway, without lanes [TR6]. *Example:* the single axle of LM2.

## 5. Traffic

An Analysis Task with `kind` = `traffic` finds, for each result, the most unfavourable placement of a Traffic Load Model on one or more Carriageways [TR8].

| Key | Type | Required | Description |
|---|---|---|---|
| `carriageways` | array of UUID → Carriageway | yes | At least one, all on the same Load Plane (`error`) |
| `load_model` | UUID → Traffic Load Model | yes | |
| `spacing` | array of 2 numbers > 0 | no, default `[1.0, 0.5]` | Grid of the influence surface along and across the axis, m. A program MAY use a finer grid. |
| `quantities` | array of quantity names | no, default `["beam_force"]` | As §1, and `beam_corner_stress`, of which the extremes do not follow from those of `beam_force` [P35] |
| `list` | UUID → List | no | As §1 |
| `influence_case` | UUID → Analysis Case | no | The Case of an `influence` Task to use, on the same Load Plane and Carriageways (`error`). Without it, the program computes the influence surfaces itself. |

Rules [TR8]:

- The Task has exactly one Case (`error`). Its `loads` are ignored with a `warning` when not empty.
- The calculation is linear, by influence surfaces, as §1.

### 5.1 Results

The Case group of a `traffic` Case holds extremes, as an Envelope ([`results.md`](results.md) §6) [TR8]:

| Item | Content |
|---|---|
| `<quantity>/values` | entities × [positions] × components × 2: maximum and minimum of each component |
| `<quantity>/governing` | Same shape, integer: row of `configurations` that governs |
| `<quantity>/accompanying` | Optional: entities × [positions] × components × 2 × components: all components in the governing placement of each extreme |
| `configurations` | One-dimensional array of JSON text, one row per governing placement |

A row of `configurations` is a placement [TR8]:

```json
{ "lanes": [ { "number": 1, "carriageway": "…", "offset": -2.5, "width": 3.0 } ],
  "vehicles": [ { "lane": 1, "position": [12.4, 3.0, 8.2], "heading": [1, 0, 0] } ],
  "udl": "unfavourable" }
```

`lanes` gives each loaded lane with its number and its centre offset; `vehicles` gives the reference point (global) and the direction of travel of each Vehicle; `udl` is `unfavourable` or `full` (§4.1).

In a Combination, a `traffic` Case acts as an `either` of its maximum and its minimum, per component: whichever is less favourable, times the factor of the term ([`calculations.md`](calculations.md) §4.2) [TR8]. In an Envelope it gives its maximum and minimum.

## 6. Example

The [`examples/traffic.example.json`](../examples/traffic.example.json) file shows a Carriageway of 7 m with two physical lanes on a deck Load Plane, a cycle path whose axis is taken from an Alignment, the tandem Vehicles of LM1 and the axle of LM2, the LM1 and LM2 Traffic Load Models, an `influence` Task on a grid and a `traffic` Task that uses its Case.
