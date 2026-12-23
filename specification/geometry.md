# OSMF Geometry Model

**Status:** Draft. All rules restate Agreed decisions from [`decisions.md`](decisions.md). The decision IDs are given in brackets.

Machine-readable schema: [`schemas/geometry.schema.json`](../schemas/geometry.schema.json).

The Geometry Model holds references to imports from other applications, such as IFC files or Tekla models, and Alignments (§5). Apart from the Alignment, OSMF does not define its own geometry modelling [GM1, GM4]. The geometry of an import stays in the source file. OSMF stores a reference to the file and one Geometry Object per imported object, so that structural elements can refer to it and a later import can be compared [GM2].

The Geometry Model is stored in `geometry/geometry.json` [G1, G13]. It is optional.

## 1. Geometry Import

A Geometry Import describes one imported source file [GM2].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"GeometryImport"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `format` | enum | yes | `ifc`, `tekla` or `other` |
| `format_name` | string | no | For `other`: the name of the format |
| `file` | string | yes | Path of the source file, relative to the package file. The file is listed in the manifest as an external file of kind `geometry_source` [G12]. |
| `sha256` | string | yes | Checksum of the source file at import [G12] |
| `application` | string | no | The application that imported it |
| `imported_at` | string | no | Date and time, ISO 8601 with time zone |

A missing source file is reported with a `warning`. The rest of the package stays readable [G12].

## 2. Geometry Object

A Geometry Object stands for one object in the source file [GM2]. It holds no geometry.

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"GeometryObject"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `import` | UUID → Geometry Import | yes | The import it comes from |
| `source_id` | string | yes | The identifier in the source, for example the IFC `GlobalId` or the Tekla GUID |
| `class` | string | no | The class in the source, for example `IfcBeam` |
| `checksum` | string | no | A checksum of the object as defined in the source, computed by the importing application [GM2] |

- `source_id` MUST be unique within one Geometry Import (`error`).
- A checksum is only comparable between imports made by the same application, because each application may compute it differently.

## 3. Link to the Structural Model

Every element MAY have `geometry_source`: an array of UUIDs of the Geometry Objects it was derived from [GM3]. See [`beams.md`](beams.md) §1.

- One Geometry Object may give several elements, and one element may come from several Geometry Objects.
- A `geometry_source` that refers to a Geometry Object that does not exist is reported with a `warning`.

## 4. Updating an import

A new version of a source file is imported into the same Geometry Import or into a new one. Objects are matched on `source_id` [GM2]:

| Situation | Meaning |
|---|---|
| `source_id` only in the new file | New object |
| `source_id` only in the old import | Removed object. Elements that refer to it are reported with a `warning`. |
| Same `source_id`, different `checksum` | Changed object. Elements that refer to it are reported with an `info`. |
| Same `source_id`, same `checksum` | Unchanged |

The Structural Model is not changed automatically. The application decides what to do with new, removed and changed objects.

## 5. Alignment

An Alignment is an axis with stations, for example the axis of a bridge or a road. It is a reference for other objects [GM4]. Alignments are stored in the collection `alignments`.

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Alignment"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `start` | `[x, y]` | yes | Start point in the global XY plane, m |
| `bearing` | number | yes | Direction at the start, in degrees from global X, anticlockwise seen from +Z |
| `start_station` | number | no, default 0 | Station of the start point, m |
| `segments` | array of Segment | yes | At least one, in order; see §5.1 |
| `profile` | array of Profile Point | yes | At least one, the height along the axis; see §5.2 |

"In plan" means projected on the global XY plane. A station is `start_station` plus the length along the axis in plan, not along the slope [GM5].

A position is a station and an offset. The offset is horizontal and perpendicular to the axis in plan, in m, positive to the left when looking along increasing stations [GM5].

### 5.1 Segments

A Segment is a line, an arc or a clothoid [GM5]. `length` is the length in plan, in m. Radii are in m, positive to the left and negative to the right.

| `kind` | Keys | Curvature in plan |
|---|---|---|
| `line` | `length` | 0 |
| `arc` | `length`, `radius` | 1/`radius` |
| `clothoid` | `length`, `radius_start`, `radius_end` | Linear in the length, from 1/`radius_start` to 1/`radius_end`; `null` means curvature 0 |

- Each Segment starts at the point and in the direction in which the one before ends. A jump in curvature is allowed.
- `length` MUST be greater than 0 and a radius MUST NOT be 0 (`error`).

### 5.2 Profile

A Profile Point is `{ "station": number, "z": number, "curve_length": number }`; `curve_length` is optional. The height is linear between the points. With `curve_length` L, a parabola of length L in plan rounds the change of slope, from L/2 before to L/2 after the station of the point [GM5].

- With one point the axis has the same z everywhere.
- With more points, the stations MUST increase, and the first and the last point MUST enclose the whole axis (`error`).
- The first and the last point have no `curve_length`, and the parabolas MUST NOT overlap each other or pass the first or last point (`error`).

*Example:* 40 m straight, a transition of 30 m and an arc of 60 m to the left with a radius of 300 m, with a crest at station 1065:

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

### 5.3 Use

- A Carriageway may take its axis from an Alignment ([`traffic.md`](traffic.md) §2) [TR11].
- Nodes and elements of the Structural Model have their own coordinates. A change of an Alignment does not move them.
- Cross-fall, superelevation and a link from elements to a station and offset are outside this version.

## 6. Example

The [`examples/geometry.example.json`](../examples/geometry.example.json) file shows one IFC import with a girder and a deck slab, and an Alignment. The first Beam in [`examples/beams.example.json`](../examples/beams.example.json) refers to the girder with `geometry_source`.
