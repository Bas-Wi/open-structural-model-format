# Proposal for an Alignment: the axis of a bridge with stations, December 2026

**Status:** Agreed [GM4, GM5, TR11]. The text that holds is in [`../geometry.md`](../geometry.md) §5 and
[`../traffic.md`](../traffic.md) §2. Of the open points in §6, the horizontal plane is global XY and an Alignment has no
`geometry_source`; both can be extended later.

A bridge is drawn along an axis: points and lines are given at a station and an offset. OSMF has no such axis.
BridgeFEM keeps it in its extension (issue #52), and a Carriageway has its own polyline as `axis` [TR4], so the same axis
is stored more than once and as an approximation. The owner chose the Geometry Model as the place for it.

## 1. Relation to GM1 and GM2

[GM1] limits the Geometry Model to imports and says that OSMF defines no geometry modelling of its own; [GM2] stores no
geometry. An Alignment is geometry that OSMF does define. The proposal therefore *refines GM1 and GM2* with one exception:
an Alignment, as a reference that other objects use. Solids, surfaces and other drawing objects stay out [GM4].

## 2. Alignment [GM4, GM5]

A new collection `alignments` in `geometry/geometry.json`:

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Alignment"`, `number`, `name`, `extensions` | | | See [`../core-objects.md`](../core-objects.md) §1. |
| `start` | `[x, y]` | yes | Start point in the global XY plane, m |
| `bearing` | number | yes | Direction at the start, in degrees from global X, anticlockwise seen from +Z |
| `start_station` | number | no, default 0 | Station of the start point, m |
| `segments` | array of Segment | yes | At least one; in order, each starting where the one before ends |
| `profile` | array of Profile Point | yes | At least one: the height along the axis |

A Segment is a line, an arc or a clothoid. Radii are in m, positive to the left and negative to the right.

| `kind` | Keys | Curvature in plan |
|---|---|---|
| `line` | `length` | 0 |
| `arc` | `length`, `radius` | 1/`radius` |
| `clothoid` | `length`, `radius_start`, `radius_end` | linear in the length, from 1/`radius_start` to 1/`radius_end`; `null` is a straight end |

- A station is `start_station` plus the length along the axis in plan, not along the slope.
- Successive Segments are tangent, because each starts in the direction in which the one before ends. A jump in curvature
  is allowed.
- `length` > 0, and a radius is not 0 (`error`).

A Profile Point is `{ "station", "z", "curve_length" }`. The height is linear between the points. With `curve_length` L, a
parabola of length L in plan, centred at the station of the point, rounds the change of slope.

- With one point the axis is horizontal. With more, the stations increase and the first and last point cover the whole
  axis (`error`).
- The first and last point have no `curve_length`. Two parabolas do not overlap (`error`).

A position is a station and an offset: horizontal, perpendicular to the axis in plan, in m, positive to the left when
looking along increasing stations. This is the sign of the offsets of a Carriageway [TR4].

*Example:* 40 m straight, a 30 m transition and 60 m of arc to the left with a radius of 300 m, with a crest at station 1065:

```json
{
  "id": "6b1f0c52-7d3e-4a8b-9c14-2e5f7a90b301", "type": "Alignment", "number": 1, "name": "Axis of the deck",
  "start": [0.0, 0.0], "bearing": 0.0, "start_station": 1000.0,
  "segments": [
    { "kind": "line", "length": 40.0 },
    { "kind": "clothoid", "length": 30.0, "radius_start": null, "radius_end": 300.0 },
    { "kind": "arc", "length": 60.0, "radius": 300.0 }
  ],
  "profile": [
    { "station": 1000.0, "z": 5.0 },
    { "station": 1065.0, "z": 6.3, "curve_length": 50.0 },
    { "station": 1130.0, "z": 5.0 }
  ]
}
```

## 3. Use by other objects

- **Carriageway [TR11].** In place of `axis`, a Carriageway may have `alignment`: `{ "alignment": UUID, "from": station,
  "to": station, "offset": number }`, with `offset` 0 by default. Exactly one of `axis` and `alignment` is given (`error`).
  `from` above `to` means travel against the stations. The rule that the axis lies in the Load Plane stays.
- **Structural Model.** Nodes keep their global coordinates and Beams stay straight or arcs. A change of the Alignment
  does not move them: OSMF has no dependency from geometry to structure, as for an import [GM2].

## 4. What is not in it

Cross-fall and superelevation, a link from Nodes and elements to station and offset, other transition curves, and results
along the axis. They can be added later without changing the above.

## 5. Difference with the BridgeFEM extension

The extension has `start` as `[x, y, z]`. Here the height comes only from `profile`, so that it is stored once. A
converter without a profile writes one Profile Point with that z.

## 6. Open points

1. Whether an Alignment read from an IFC 4.3 or LandXML file refers to its Geometry Object, with `geometry_source` as
   elements do [GM3].
2. Whether the horizontal plane is always global XY, as here, or perpendicular to the `gravity` of the Project.
