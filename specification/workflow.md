# OSMF Workflow

**Status:** Draft. All rules restate Agreed decisions from [`decisions.md`](decisions.md). The decision IDs are given in brackets.

Machine-readable schema: [`schemas/workflow.schema.json`](../schemas/workflow.schema.json).

The Workflow is the task tree of a project: what is done to get from input to results, and in which order. It is stored in `workflow/workflow.json` [W1].

- It describes order and intent only. The objects a Task works on stay in their own domains, and the Task refers to them by UUID [W1].
- The domain is optional. A package without it is complete, and there is no mandatory workflow. A program that does not use the Workflow writes it back unchanged [W1].

## 1. Workflow Item

The file holds `items`: an ordered array of Workflow Items. An item is a Workflow Group or a Task [W2]. A Workflow Group is an object in this tree and has nothing to do with the Group label of elements ([`core-objects.md`](core-objects.md) §4).

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. Workflow Groups and Tasks share one number sequence [W3]. |
| `type` | enum | yes | `"Group"` or `"Task"` |
| `active` | boolean | no, default `true` | Switched on. A Task runs only when it and every Workflow Group above it are on [W4]. |

A Workflow Group also has:

| Property | Type | Required | Description |
|---|---|---|---|
| `items` | array of Workflow Item | yes | Its items, in order. May be empty. |

A Task also has:

| Property | Type | Required | Description |
|---|---|---|---|
| `kind` | string | yes | What the Task does; see §2 [W5] |
| `target` | UUID | for the calculation kinds | The object the Task works on; the Analysis Task for a calculation kind |
| `settings` | object | no | Settings of the kind; see §2 |
| `text` | string | no | The commands of a `text` Task, or the text of a `note` |
| `input` | array of string | no | Paths of the files the Task reads; see §4 [W8] |
| `last_run` | Last Run | no | Written by the program that ran the Task; see §3 [W6] |

The Tasks run in the order of the tree, from top to bottom.

## 2. Kinds

| `kind` | What it does | Keys of `settings` |
|---|---|---|
| `note` | Nothing: a remark in the tree | |
| `modelling` | An interactive modelling program works on the package | `program` |
| `import` | Makes or updates the Structural Model from a file of another program | `program`, `arguments` |
| `text` | Commands as text that build or change the model; see §5 | `language` (default `osmf-cad`), `variables` |
| `generate` | Generates the Analysis Model | `settings` (text, program-specific) |
| `model_check` | Checks the package | |
| `linear_static`, `nonlinear_static`, `modal`, `linear_buckling`, `staged`, `response_spectrum`, `influence`, `traffic` | A calculation kind: runs the Analysis Task `target` | None; the Analysis Task holds the settings |
| `combination` | Calculates the Combinations and Envelopes | |
| `results_viewer` | Opens the results | |
| `report` | Puts the reports of the Tasks together | |
| `program` | Runs another program on the package | `program`, `arguments` |

Rules [W5]:

- A calculation kind MUST have a `target`, and the kind MUST be that of the Analysis Type of the target (`error`).
- `settings` may have other keys. A program keeps the keys it does not know.
- A kind outside this list starts with an extension namespace and a point, for example `sofistik.aqua` [G7]. Another unknown kind is reported with a `warning`, because a later minor version may add kinds.
- A program that meets a kind it does not know keeps the Task, does not run it and reports a `warning`.

## 3. Last Run

| Key | Type | Required | Description |
|---|---|---|---|
| `status` | enum | yes | `done` or `failed` |
| `run_at` | string | yes | Date and time, ISO 8601 with time zone |
| `duration_s` | number ≥ 0 | no | Duration in s |
| `messages` | array of string | no | The last lines of the run, for the report |
| `application`, `application_version` | string | no | The program that ran it |
| `input` | array of Input State | no | The input the run read, with its checksum at that time; see §4 [W9] |
| `structural_model` | string | no | SHA-256 checksum of `structural/model.json` as the run left it; see §4 [W9] |
| `created` | object | no | For a `text` Task: the objects the run made; see §5 [W7] |

Whether a calculation is current is not stored here. It follows from the `status` and the `input_checksum` of the Cases of the Analysis Task ([`calculations.md`](calculations.md) §1.1) [W6, R2, R19].

## 4. Tasks that make the model

A Task of kind `modelling`, `import` or `text` records how the Structural Model was made [W8]. It comes before the Tasks that generate the Analysis Model and calculate.

- `input` names the files the Task reads. Each is a file in the package, for example `extensions/bridgefem/modelcreator/<UUID>.json`, or an external file; it MUST be listed in the manifest (`error`). An external file has the kind `geometry_source` or `input` ([`package.md`](package.md) §2). The content of an input file belongs to the program that wrote it [W8].
- A `text` Task has its input in `text` and needs no file.
- An Input State is `{ "path": string, "sha256": string }`. The state of `text` has no `path`, and is the checksum of the text in UTF-8 [W9].
- A run that wrote the Structural Model stores the Input States and the checksum `structural_model` in `last_run` [W9].
- An object that a Task made keeps its UUID in the next run, so that Cases, Lists and results that refer to it stay valid.
- Mesh settings belong to the `generate` Task.

Whether the Structural Model is current is derived from these checksums, for Tasks that are on, and is not stored [W10]:

| Difference | Meaning |
|---|---|
| The input has another checksum than in `last_run.input`, or the Task has other input files | The Task is out of date: the Structural Model does not follow its input (`warning`). |
| `structural/model.json` has another checksum than in the latest run that stored one | The Structural Model was changed after that run (`info`). A program asks before a new run overwrites the change. |

## 5. Text Tasks

A `text` Task holds commands in the language of a modelling program, which may have variables, calculations, loops and conditions. OSMF fixes neither the commands nor the language; `settings.language` names it [W7].

A run replaces the objects that the previous run of the same Task made. `last_run.created` lists them, from `"<collection>:<number>"` to the UUID, for example `"beams:12"`. The new objects get the same UUIDs, so that the Task can run again without doubling the model [W7]. An object in the list may have been removed since.

## 6. Example

The [`examples/workflow.example.json`](../examples/workflow.example.json) file shows a Workflow Group with a modelling Task that has run, a text Task and the generation of the mesh, a Workflow Group with two calculations, of which one is off, and the Combinations and the report.
