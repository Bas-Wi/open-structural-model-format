# OSMF Package, Manifest and Project Core

**Status:** Draft. All rules restate Agreed decisions from [`decisions.md`](decisions.md). The decision IDs are given in brackets.

Machine-readable schemas: [`schemas/manifest.schema.json`](../schemas/manifest.schema.json) and [`schemas/project.schema.json`](../schemas/project.schema.json).

## 1. Package

An OSMF project is a ZIP file with the extension `.smf` [G1]:

```
project.smf
├─ manifest.json
├─ project.json                      Project Core
├─ geometry/geometry.json            Geometry Model (optional)
├─ structural/model.json             Structural Model
├─ analysis/<analysis-model-UUID>.json   one file per Analysis Model
├─ calculations/calculations.json    Calculations
├─ workflow/workflow.json            task tree of the project (optional)
├─ relationships/relationships.json  relationship layer (optional)
└─ extensions/<namespace>/           extension files (optional)
```

- Each domain has exactly one JSON file. The Analysis Model domain has one file per Analysis Model [G13]. The Analysis Model mesh is always inside the package [G2].
- There is no `libraries/` folder [G1]. Library items are copied into the project with their provenance [M5, M6].
- Files are JSON in UTF-8. Numbers are double precision [G5].
- Every file in the ZIP MUST be compressed with Deflate (ZIP method 8). Other methods may not be readable everywhere (`warning`) [G15].
- Writers SHOULD write compact JSON, without indentation or line breaks. Readers accept any whitespace [G15].
- In an Analysis Model file, the nodes and elements are tables with one column per property [G16]; see [`analysis-model.md`](analysis-model.md) §1.1.
- Result files (`.smr`, HDF5) are stored next to the package, not inside it, and are referenced from the manifest [G3].

### 1.1 Domain files

A domain file is a JSON object with one array per object type, for example `nodes`, `beams`, `loadcases` or `analysis_tasks` [G13]. The array names are the top-level properties of the domain schemas in [`schemas/`](../schemas/). An empty array may be left out.

- A UUID MUST be unique within the whole package (`error`) [O1].
- Unknown top-level keys are preserved and reported with a `warning`.

## 2. Manifest

`manifest.json` describes the package [G1, G12]:

| Property | Type | Required | Description |
|---|---|---|---|
| `format_version` | string | yes | SemVer `MAJOR.MINOR.PATCH` [G8] |
| `project` | UUID | yes | The `id` of the Project Core |
| `generator` | string | no | The application and version that wrote the package |
| `created` | string | no | Date and time, ISO 8601 with time zone |
| `files` | array of File | yes | Every file in the package except the manifest [G12] |
| `external` | array of External File | no | Result files and other datasets outside the package [G3, G12] |
| `extensions` | object | no | One key per namespace used, with `version` (string) and `required` (boolean) [G7, G10] |

A File is:

| Key | Type | Required | Description |
|---|---|---|---|
| `path` | string | yes | Path inside the package, with `/` |
| `domain` | enum | yes | `project`, `geometry`, `structural`, `analysis`, `calculations`, `workflow`, `relationships` or `extension` |
| `sha256` | string | yes | SHA-256 checksum of the file, 64 lowercase hexadecimal characters [G12] |

An External File is:

| Key | Type | Required | Description |
|---|---|---|---|
| `path` | string | yes | Path relative to the folder that holds the package, with `/`; see the rules [G17] |
| `kind` | enum | yes | `results` for an `.smr` file, `geometry_source` for an imported source file such as an IFC file [GM2], `input` for another file that a Task of the Workflow reads [W8], `connection_envelopes` for the envelopes of connected members ([`results.md`](results.md) §6.2) [P37]; other kinds may be added in a minor version |
| `sha256` | string | yes | SHA-256 checksum of the file [G12] |
| `cases` | array of UUID | for `results` | The Cases, Combinations with choices, Envelopes and Scaled Modes in the file [G4a]. A plain Combination is never in a file [P15]. |

Rules:

- Cases may be distributed over `.smr` files in any way. By default there is one file per Analysis Task, but several Tasks in one file is allowed [G4a, G12]. Each Case, Combination, Envelope or Scaled Modes is in at most one file (`error`).
- A checksum that does not match is reported with a `warning` [G12].
- A missing external file is reported with a `warning`. The rest of the package stays readable [G12].
- `path` is relative to the folder that holds the package: the folder of the `.smf` file, or for an unpacked package the parent of the package folder. The path therefore stays the same when the folder is packed into a `.smf` next to it [G17]. *Example:* `bridge.smf` and the folder `bridge/`, both in `projects/`, refer to `projects/bridge_task1.smr` with `path` = `bridge_task1.smr`.
- The recommended name of the result file of a Task is `<package>_task<number>.smr`: the package name without extension and the `number` of the Task, for example `bridge_task1.smr` [G17].
- A reader MUST refuse a package with a higher major `format_version` than it supports [G8].
- An extension namespace that is used but not declared is reported with a `warning` [G7].

## 3. Project Core

`project.json` holds the shared foundations of the project.

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Project"`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. The Project has no `number`. |
| `description` | string | no | Free text |
| `gravity` | array of 3 numbers | no, default `[0, 0, -9.81]` | Gravity vector in m/s² [U4] |
| `preferred_units` | object | no | Display preferences only; see §3.1 [U3] |
| `group_names` | object | no | Names of Group labels; see [`core-objects.md`](core-objects.md) §4.2 [O20] |
| `georeference` | Georeference | no | §3.2 [G14] |

### 3.1 Preferred units

`preferred_units` maps a quantity to a display unit, for example `{ "length": "mm", "force": "kN" }`. It MUST NOT change stored values, which are always in the units of [`conventions.md`](conventions.md) §3.

### 3.2 Georeference

The model is calculated in its local coordinate system. The georeference places that system in a real-world coordinate reference system [G14]:

| Key | Type | Required | Description |
|---|---|---|---|
| `epsg` | integer | yes | EPSG code of the horizontal or compound system, for example 28992 (RD New) |
| `vertical_epsg` | integer | no | EPSG code of the height system, for example 5709 (NAP) |
| `origin` | array of 3 numbers | yes | Position of the local origin in the real-world system, `[easting, northing, height]` in m |
| `rotation` | number | no, default 0 | Angle in degrees from east to the local X axis, positive anticlockwise about Z |

The local Z axis is vertical. A georeference changes no stored coordinate.

## 4. Example

[`examples/package/`](../examples/package/) shows a `manifest.json` and a `project.json` for the bridge examples, with one result file that holds two Tasks. The checksums of files that are not in the example folder are illustrative.
