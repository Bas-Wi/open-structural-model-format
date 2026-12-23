# Proposals for the project environment: the Workflow domain and Actions, December 2026

**Status:** Proposed. Nothing in this file is part of OSMF until it is agreed. The specification files and the
schemas are unchanged. The decision IDs below are in [`../decisions.md`](../decisions.md) with status Proposed.

These proposals come from OSMF-studio, the project environment of the OSMF suite: a tree of tasks (draw the model,
generate the Analysis Model, calculate, combine, report) that sets what is done and in which order, as in the
project trees of SOFiSTiK (SSD) and RFEM. Two things are missing in the format for it: a place for that tree, and
Actions above the Loadcases, which the owner asked to have in the core with the Eurocode content in its extension.

## 1. The Workflow domain [W1–W10]

A package holds the model and its calculations, but not how they were made: which text built the model, which
generation settings were used, in which order the calculations run, which tasks were switched off. A second program
that opens the package cannot repeat the work, and the work is lost when the package moves to another program.

**Proposal.**

- A new optional domain `workflow` with one file `workflow/workflow.json` [W1]. It describes order and intent only:
  the objects a task works on stay in their own domains (an Analysis Task in Calculations), and a task refers to them
  by UUID. The principle that there is no mandatory workflow (A2) stays: a package without the domain is complete,
  and a program that does not know the domain writes it back unchanged [G7].
- The file holds `items`: an ordered array of Workflow Items [W2]. An item is a Group or a Task:

| Key | Type | Required | Description |
|---|---|---|---|
| `id`, `type` (`"Group"` or `"Task"`), `number`, `name`, `extensions` | | | See [`../core-objects.md`](../core-objects.md) §1. Groups and Tasks share one number sequence [W3]. |
| `active` | boolean | no, default `true` | Switched on. A Task runs only when it and every Group above it are on [W4]. |
| `items` | array of Workflow Item | for a Group | The items of the Group, in order. |
| `kind` | string | for a Task | What the Task does, §1.1 [W5] |
| `target` | UUID | no | The object the Task works on: an Analysis Task for a calculation kind, otherwise optional |
| `settings` | object | no | Settings of the kind, §1.1 |
| `text` | string | no | The text of a `text` Task (commands) or a `note` |
| `input` | array of string | no | Paths of the files the Task reads, §1.4 [W8] |
| `last_run` | Last Run | no | Written by the program that ran the Task [W6] |

### 1.1 Kinds [W5]

| `kind` | What it does | `settings` |
|---|---|---|
| `note` | Nothing: a remark in the tree | — |
| `text` | Commands as text that build or change the model; the language is that of the program (§1.3) | `language` (default `osmf-cad`), `variables` |
| `modelling` | An interactive modelling program works on the package | `program` |
| `import` | Makes or updates the Structural Model from a file of another program | `program`, `arguments` |
| `generate` | Generates the Analysis Model | `settings` (text, program-specific) |
| `model_check` | Checks the package (schemas, validator) | — |
| an Analysis Type `kind` (`linear_static`, `modal`, …) | Runs the Analysis Task `target` | — (the Analysis Task holds them) |
| `combination` | Calculates the Combinations and Envelopes | — |
| `results_viewer` | Opens the results | — |
| `report` | Puts the reports of the Tasks together | — |
| `program` | Runs another program on the package | `program`, `arguments` |

A program that meets a kind it does not know keeps the Task and does not run it (`warning`). A kind outside the
list starts with an extension namespace, for example `sofistik.aqua` [G7].

### 1.2 Last Run [W6]

| Key | Type | Description |
|---|---|---|
| `status` | enum | `done` or `failed` |
| `run_at` | string | ISO 8601 with time zone |
| `duration_s` | number | Seconds |
| `messages` | array of string | The last lines of the run, for the report |
| `application`, `application_version` | string | The program that ran it |
| `input` | array of `{ "path", "sha256" }` | The files the run read, with their checksum at that time, §1.4 [W9] |
| `structural_model` | string | SHA-256 of `structural/model.json` as the run left it, §1.4 [W9] |
| `created` | object | `text` Tasks: `"collection:number"` → UUID of the objects the run made, so that the next run replaces them and gives the new objects the same UUIDs (§1.3) |

Whether a calculation is current is not stored in the Workflow: it follows from the `status` and the
`input_checksum` of the Cases of its Analysis Task [R2, R19].

### 1.3 Text tasks [W7]

A `text` Task holds commands in the language of a modelling program, with variables, calculations, loops and
conditions in the manner of CADINP (`let L = 30`, `{L/2}`, `loop i 0 n … endloop`, `if … else … endif`). The format
fixes neither the commands nor the language: `settings.language` names it. A run replaces what the previous run of
the same Task made (`last_run.created`), so that a text Task can be run again without doubling the model, and the
objects keep their UUIDs, so that Cases and Lists that refer to them stay valid.

### 1.4 Tasks that make the model [W8–W10]

Issue #51 asks how the format records how a Structural Model was made: drawn in an editor, imported or built by a
script. Such a *model task* is a Task of kind `modelling`, `import` or `text`, not a separate object, so that a project
has one list of tasks. It comes before the `generate` and calculation Tasks in the tree.

- `input` names the files a Task reads [W8]: a file in the package, for example
  `extensions/bridgefem/modelcreator/<UUID>.json`, or an external file listed in the manifest [G12]. The content of an
  input file belongs to the program that wrote it. A `text` Task has its input in `text`, and needs no file.
- After a run that wrote the Structural Model, `last_run` holds the checksums of the input and of the Structural Model
  [W9]. For a `text` Task, `last_run.input` has one item without `path`, with the SHA-256 of `text` in UTF-8.
- Whether the Structural Model is current is derived and not stored [W10], as for calculations:

| Compared | Meaning |
|---|---|
| An input file has another checksum than in `last_run.input` | The Task is out of date: the Structural Model does not follow the input. A program reports it with a `warning`. |
| `structural/model.json` has another checksum than in the last run of the last model task | The Structural Model was changed after the run. A new run may overwrite that change, so the program asks first (`info`). |

- An object of the Structural Model that a Task made keeps the same UUID in a next run, so that Cases, Lists and
  results that refer to it stay valid (§1.3). Mesh settings belong to the `generate` Task, not to the model task.

*From BridgeFEM.* `model_tasks` of its extension maps to this: `kind` `modelcreator` becomes `modelling` with
`settings.program`, `source` becomes `input`, `enabled` becomes `active`, and `mesh` moves to a `generate` Task.

**Why a domain and not an extension.** The tree is the part of a project that every program of a suite needs to read
(the modeller shows which text made an object, the viewer which Task made a result, a second project environment
continues the work), and its content is not specific to one program. As an extension it would be readable by one
program only [G7].

**Until it is agreed** OSMF-studio keeps the same content in `extensions/osmf_studio/workflow.json` with
`"type": "Workflow"`, so that a package stays valid now and moves to the domain without a conversion of its content.

## 2. Actions [AC1–AC5]

A Loadcase has a `category` [L13], which is enough to tell permanent from variable, but not which Loadcases belong
to one action (all traffic Loadcases are one action Q_traffic with one ψ0), which Loadcases exclude each other (wind
from the left or from the right), and which factors a design code gives them. Combinations are now written by hand
term by term [R15]. Both SOFiSTiK (Action Manager) and RFEM (Load cases and combinations, action categories) put
actions between the load cases and the combinations and generate the combinations from them.

**Proposal.**

- A new collection `actions` in the Structural Model [AC1]. An Action:

| Key | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Action"`, `number`, `name`, `extensions` | | | See [`../core-objects.md`](../core-objects.md) §1 |
| `category` | enum | yes | As the Loadcase category [L13]: `permanent`, `prestress`, `variable`, `accidental`, `seismic` |
| `loadcases` | array of UUID → Loadcase | yes | The Loadcases of the Action, each in at most one Action (`error`) [AC2] |
| `relation` | enum | no, default `together` | How its Loadcases act: `together` (all at once), `exclusive` (at most one, whichever is less favourable), `any` (any subset) [AC3] |
| `leading` | boolean | no, default `true` | Whether the Action may be the leading variable action [AC4] |

- A Loadcase keeps its `category`; it MUST equal that of its Action (`error`).
- The core has no factors [AC5]: partial factors, ψ factors, load classes and the combination rules of a code are in
  the code's extension, on the Action (`extensions.eurocode`: `gamma_sup`, `gamma_inf`, `psi_0`, `psi_1`, `psi_2`,
  `action_type` such as `traffic_gr1a`, `snow`, `wind`, `thermal`) and on the Project for the national annex. A
  program that generates Combinations from Actions writes ordinary Combinations [R15], with `source` in their
  extension, so that a reader without the extension still has every Combination.
- Loadcases without an Action are allowed: the Actions are optional, and a package without them is as now.

**What it replaces.** Nothing: Combinations stay as they are; Actions are the input from which a program generates
them.

## 3. Questions for the owner

1. Is `workflow/workflow.json` the right place (a domain next to `calculations`), or should the tree be a collection
   in `calculations/calculations.json`?
2. Should `last_run.created` be in the format, or is it the business of the program that runs the text?
3. Actions in the Structural Model (with the Loadcases) or in Calculations (with the Combinations)? The proposal
   puts them with the Loadcases, since a modeller sets them up together.
