# OSMF Calculations

**Status:** Draft. All rules restate Agreed decisions from [`decisions.md`](decisions.md). The decision IDs are given in brackets.

Machine-readable schema: [`schemas/calculations.schema.json`](../schemas/calculations.schema.json).

The Calculations domain holds Analysis Tasks, Analysis Cases, Combinations, Envelopes, Scaled Modes, Imperfections and Design Checks [A5, R18, R28]. All of them have the common object properties of [`core-objects.md`](core-objects.md) §1 and a `number` in their own sequence [O3]. None of them belongs to a Group [O12].

Result values are not stored here. They are in external result files [P1, G3].

A Task calculates an Analysis Model, not the Structural Model [R1]. Calculations therefore also work without a Structural Model, for example for an imported mesh [A2]. `structural/model.json` then holds only the definitions that the mesh and the Cases refer to: Materials, Sections, Properties and Loadcases [AM2]. Such a Task runs in State 0, or in a State with deltas on the analysis objects ([`analysis-model.md`](analysis-model.md) §9.1) [AM1, T11]. When there is a Structural Model, the Analysis Model is generated from it and becomes `stale` when it changes [AM6].

## 1. Analysis Case

An Analysis Case is one calculation and holds its results [R3, R10]. It is its own object, so it stays when the Task that calculated it is deleted [R2].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"AnalysisCase"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `loads` | array of Case Load | yes | The Loadcases of this Case, each with a factor [R10]. May be empty, for example for a modal analysis. |
| `status` | enum | no, default `not_run` | `not_run`, `current` or `stale` [R2, R19] |
| `snapshot` | Snapshot | no | Written by the application that ran the Case [R3]; see §1.1 [R19] |

A Case Load is `{ "loadcase": UUID → Loadcase, "factor": number }`. The same Loadcase MUST NOT occur twice in one Case (`error`).

The loads of a Case are applied together in one calculation. A nonlinear Case therefore gives the result of the factored sum, without superposition afterwards [R10].

A Case with several results, such as the modes of a modal analysis, has sub-results numbered from 1. A Case with one result has no sub-index [R6].

### 1.1 Snapshot and status

The snapshot records what was calculated [R3, R19]:

| Key | Type | Description |
|---|---|---|
| `task` | UUID → Analysis Task | The Task that ran the Case. It may no longer exist [R2]. |
| `analysis_model`, `structural_state` | UUID | The Analysis Model and Structural State used |
| `analysis_type` | Analysis Type | A copy of the Analysis Type of the Task at the time of the run |
| `imperfections` | array of UUID | A copy of the `imperfections` of the Task at the time of the run [R28] |
| `input_checksum` | string | Checksum of the inputs, so that a change can be detected |
| `application`, `application_version` | string | The application that ran the Case |
| `run_at` | string | Date and time of the run, ISO 8601 with time zone |

A rerun overwrites the snapshot and the results of its target Case [R2]. When an input changes after the run, including the content of a Group or a List, the Case becomes `stale` [R2].

## 2. Analysis Task

An Analysis Task runs one or more Cases on one Analysis Model and one Structural State, with one Analysis Type [R1].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"AnalysisTask"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `analysis_model` | UUID → Analysis Model | yes | [R1] |
| `structural_state` | UUID → Structural State | no | Without it, State 0 [R1, T1]. For `staged`, see §3.5. |
| `analysis_type` | Analysis Type | yes | The type and its settings, §3 [R7, R11] |
| `cases` | array of UUID → Analysis Case | for all types except `staged` | The target Cases [R1] |
| `initial_case` | UUID → Analysis Case | no | Start from the state at the end of this Case [R14]; see §2.1 |
| `imperfections` | array of UUID → Imperfection | no | Initial imperfections of the geometry, for every Case of the Task; see §7 [R28] |

Rules:

- A Case is the target of at most one Task (`error`).
- `cases` with `staged` is invalid (`error`). The Cases of a staged Task are in its stages.
- Solver-specific settings belong in a namespaced extension of the Task [R8].
- A `response_spectrum` Task has no `imperfections` (`error`). Its modal Case has them [R28].

### 2.1 Initial Case

Without `initial_case`, the Task starts from the unloaded, undeformed structure. With `initial_case`, every Case of the Task starts from the displacements, stresses and stiffness at the end of that Case [R14]. *Example:* traffic calculated nonlinearly on the bridge after the last construction stage.

- The results of a Case with an initial Case include the initial Case. They are cumulative, as for stages [R13].
- The Structural State of the Task MUST be the State of the initial Case or a descendant of it (`error`) [R20].
- The initial Case MUST use the same Analysis Model (`error`) [R20].
- A chain of initial Cases MUST NOT form a cycle (`error`).
- The Task MUST have the same `imperfections` as the Task of the initial Case (`error`), because the state it starts from is that of the imperfect geometry [R28].

A linear calculation on the final State does not need `initial_case`. Its results can be added to the final stage in a Combination [R4].

## 3. Analysis Types

`analysis_type` is an object with a `kind` and the settings of that kind [R7, R11].

| `kind` | Settings |
|---|---|
| `linear_static` | none |
| `nonlinear_static` | §3.2 |
| `modal` | §3.3 |
| `linear_buckling` | §3.4 |
| `staged` | §3.5 |
| `response_spectrum` | §3.6 |
| `influence` | [`traffic.md`](traffic.md) §1 [TR2] |
| `traffic` | [`traffic.md`](traffic.md) §5 [TR8] |

Time history and harmonic analysis are planned for later versions [R8, R26]. Creep and shrinkage are part of `staged` [R27].

### 3.1 Linear static

Every Case is calculated with its own loads. The structure is linear, except the DOF Behaviours of Springs, Ground Springs and `spring2` and `ground_spring1` elements that are not `free`, `fixed` or `linear` ([`springs.md`](springs.md) §4.1): the *nonlinear DOF behaviours*. They are iterated per Case [R32]:

- Each nonlinear DOF behaviour follows its force–deformation relation on its total deformation, without history. For `elastic_plastic` this is the loading branch: k times the deformation, limited to the yield force or moment. An `elastic_plastic` with `history` starts from the plastic deformation of the state the Case starts from ([`springs.md`](springs.md) §4.1) [K15]. The loads of the Case are applied at once, in one step.
- The solver iterates until every nonlinear DOF behaviour is on its relation. The convergence criterion is the application's.
- The result is the same as that of `nonlinear_static` with `geometric` and `material` false and one load step (§3.2).
- A Case with an `initial_case` (§2.1) starts from the state at the end of that Case; the deformation of a spring is then the total deformation.
- When a nonlinear DOF behaviour does not act with its stiffness k in a Case, superposition does not hold for that Case. The effect of several loads together is then calculated as one Case with all those loads [R10], not as a Combination of Cases. The result file marks such a Case ([`results.md`](results.md) §2) and a Combination of it gives a `warning` (§4.2).
- A cable acts as a straight bar with the Ernst modulus at the force of its reference state ([`beams.md`](beams.md) §3.5) [B28]. It is not a nonlinear DOF behaviour.
- When the iteration does not converge, for example when the structure becomes a mechanism because all compression-only supports lift, the Case is stored with `completion` = `not_converged` ([`results.md`](results.md) §2).

*Example:* a continuous beam on `compression_only` bearings where one end bearing lifts under traffic in span 2. The traffic Case gives no reaction at that bearing. Self-weight plus traffic is calculated as one Case with both Loadcases, so that the bearing may stay in contact.

### 3.2 Nonlinear static

| Key | Type | Required | Description |
|---|---|---|---|
| `geometric` | boolean | yes | Geometric nonlinearity [R7] |
| `material` | boolean | yes | Material nonlinearity [R7] |
| `load_steps` | integer ≥ 1 | no, default 1 | Number of load steps [R7] |
| `convergence` | Convergence | no | [R7]; see below |

| `path_following` | Path Following | no | How the load is applied, §3.2.1. Without it, load control [R31]. |

A Convergence object [R21] has `criterion` (`force`, `displacement` or `energy`) and `tolerance` (number > 0, relative). Without it, the application default applies.

A cable is an exact elastic catenary in every nonlinear calculation, whatever `geometric` is ([`beams.md`](beams.md) §3.5) [B28].

The nonlinear DOF behaviours of springs (§3.1) act in every static calculation, whatever `material` is. `material` concerns the Materials of Beams, Shells and Solids [R32].

#### 3.2.1 Path following

The loads of a Case are multiplied by a load factor λ; λ = 1 is the full `loads` of the Case [R31]. With an `initial_case`, λ acts on the loads of the Case only, not on the state it starts from. A Path Following object is:

| Key | Type | Required | Description |
|---|---|---|---|
| `method` | enum | yes | `load`, `displacement` or `arc_length` |
| `node` | UUID → analysis node | for `displacement` | The control node, in the Analysis Model of the Task (`error`) |
| `dof` | enum | with `node` | `ux`, `uy`, `uz`, `rx`, `ry` or `rz`, global: the control DOF |
| `target` | number ≠ 0 | for `displacement` only | Control displacement in m or rad, signed, at which the path stops |
| `max_steps` | integer ≥ 1 | no, not for `load` | Largest number of steps. Default: the application's. |

The methods [R31]:

- **`load`**: λ is raised in `load_steps` equal steps to 1. This is the same as no `path_following`. Load control cannot pass a limit point: there the path stops.
- **`displacement`**: the displacement of the control DOF is raised in `load_steps` equal steps to `target`. λ follows from equilibrium and may decrease after a limit point. The path stops when λ first reaches 1 or the control displacement reaches `target`, whichever comes first.
- **`arc_length`**: each step has a length along the path in the displacements and λ. The first step gives λ = 1/`load_steps`. λ may decrease after a limit point, so that snap-through and post-buckling are followed. The path stops when λ first reaches 1 or after `max_steps` steps. The form of the constraint (for example spherical or cylindrical) and the adaptation of the step length are the solver's and MAY be stored in an extension [R8].

Rules [R31]:

- `node` and `dof` are given together or not at all (`error`). With `load` and `arc_length` they are optional and only name the control DOF of the stored path ([`results.md`](results.md) §2).
- `target` is given with `displacement` and with no other method (`error`). `max_steps` with `load` is invalid (`error`); `load_steps` is the number of steps there.
- A control DOF that is fixed at the control node by its Simple Support or by `global_restraints` cannot be controlled (`error`).
- When the path reaches λ = 1, the last step is shortened so that the stored results are at λ = 1 exactly.

The results of each Case record how far the path came: the reached λ and a `completion` of `complete`, `limit_point`, `incomplete` or `not_converged` ([`results.md`](results.md) §2) [P26]. When λ = 1 is not reached, the stored results are those of the last converged step.

*Example:* a shallow arch that snaps through, followed by arc length with the vertical displacement at the crown as the control DOF of the stored path:

```json
"analysis_type": {
  "kind": "nonlinear_static", "geometric": true, "material": false, "load_steps": 20,
  "path_following": { "method": "arc_length", "node": "…", "dof": "uz", "max_steps": 200 }
}
```

### 3.3 Modal

| Key | Type | Required | Description |
|---|---|---|---|
| `modes` | integer ≥ 1 | yes | Number of modes [R7] |
| `mass_source` | enum | no, default `model` | [R7, R23] |

`mass_source` `model` means the Mass in the Analysis Model: explicit Mass and the mass generated from self-weight or Loadcases during generation [S4, R23]. Other values may be added in a minor version.

Each mode is a sub-result of the Case [R6]. The `loads` of a modal Case are usually empty.

A nonlinear DOF behaviour of a spring (§3.1) acts in a modal Task with its tangent stiffness at the state the Task starts from [R33]:

- With `initial_case`: the state at the end of that Case. A DOF beyond its yield force or moment, or not in contact, has tangent stiffness 0.
- Without it: the tangent stiffness at zero deformation. Where the relation has a kink at zero, the larger of the two slopes applies. So `compression_only`, `tension_only` and `elastic_plastic` act with k, a `gap` with a non-zero gap on both sides acts with 0, and one with 0 on one side acts with k. A `curve` acts with the larger slope of its two segments at zero.

A response spectrum Task uses the modes of its modal Case, and therefore the same stiffness.

### 3.4 Linear buckling

| Key | Type | Required | Description |
|---|---|---|---|
| `modes` | integer ≥ 1 | yes | Number of buckling modes [R7] |

The reference load is the `loads` of each Case [R7]. Each mode is a sub-result [R6]. A buckling Case with empty `loads` is invalid (`error`).

A nonlinear DOF behaviour of a spring (§3.1) acts in a buckling Case with its tangent stiffness at the state under the `loads` of the Case, calculated as §3.1 (from the `initial_case`, if any). A DOF at zero deformation follows the rule of §3.3 [R33].

### 3.5 Staged

A staged calculation follows a branch of the State tree [R7, R12].

| Key | Type | Required | Description |
|---|---|---|---|
| `stages` | array of Stage | yes | At least one, in the order of calculation [R12] |
| `geometric`, `material`, `load_steps`, `convergence` | | no | As §3.2, for the nonlinear stages [R22]. A nonlinear stage uses load control. |
| `time_dependent` | boolean | no, default `false` | Include creep, shrinkage and relaxation between the stages [R27] |

A Stage is:

| Key | Type | Required | Description |
|---|---|---|---|
| `state` | UUID → Structural State | yes | The State of this stage |
| `case` | UUID → Analysis Case | yes | The Case with the loads that are added in this stage |
| `nonlinear` | boolean | no, default `false` | Linear or nonlinear in this stage [R7] |
| `time` | number ≥ 0 | for `time_dependent` | Time at the end of the stage, in days from the start of construction [R27] |

Rules [R12, R13]:

- Each `state` MUST be a descendant of the `state` of the previous stage (`error`). The States follow one branch of the tree.
- The `structural_state` of the Task, if given, MUST equal the `state` of the last stage (`error`).
- The same Case MUST NOT occur in two stages (`error`).
- Each stage starts from the end of the previous stage. The results of a stage are the total state after that stage, not the increment [R13].
- A linear stage iterates its nonlinear DOF behaviours of springs as §3.1, on the total deformation [R32].
- With `time_dependent`, every stage MUST have a `time`, and the times MUST NOT decrease (`error`) [R27]. Without `time_dependent`, a `time` is kept but not used.
- The age of an element follows from the `time` of the first stage whose State contains it. Concrete cast in a stage starts its age at the time of the previous stage [R27].
- The creep, shrinkage and relaxation parameters of a Material depend on the design code and are stored in an extension of the Material [R27, M4]. The losses of a Tendon follow the same extension [PT1].
- Loads that act only on the final structure, such as traffic, are not a stage. They are calculated in a separate Task on the final State, with or without `initial_case` [R14].

### 3.6 Response spectrum

A response spectrum analysis combines the modes of a modal Case with a design spectrum per direction [R26].

| Key | Type | Required | Description |
|---|---|---|---|
| `modal_case` | UUID → Analysis Case | yes | A Case of a `modal` Task. Its Analysis Model and Structural State MUST equal those of this Task (`error`). |
| `directions` | array of Direction | yes | One to three, each direction at most once |
| `modal_combination` | enum | yes | `cqc`, `srss` or `abs` |
| `damping` | number | for `cqc` | Damping ratio, for example 0.05 |
| `directional_combination` | enum | no, default `srss` | `srss` or `rule_100_30` |

A Direction is:

| Key | Type | Required | Description |
|---|---|---|---|
| `direction` | enum | yes | `x`, `y` or `z`, global |
| `spectrum` | array of [T, a] | yes | Points of period T in s and spectral acceleration a in m/s², at least 2, T strictly increasing. Linear in between; beyond the last point the last value holds. |
| `factor` | number > 0 | no, default 1 | Factor on the spectrum |

Rules [R26]:

- A Task of this kind has exactly one Case, with empty `loads` (`error` otherwise). A second spectrum is a second Task.
- Code spectra are converted to points by the application. The code and its parameters MAY be stored in an extension.
- `rule_100_30` takes per component the largest of 1.0·E_x + 0.3·E_y + 0.3·E_z and its permutations.
- The results are peak values without a sign. In a Combination a response spectrum Case counts as plus or minus its value, whichever is less favourable, as `either` with factors f and −f. In an Envelope it gives the value as maximum and minus the value as minimum.

## 4. Combination

A Combination combines the results of Analysis Cases [R4]. It references Cases, not Loadcases.

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Combination"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `terms` | array of Term | yes | At least one. All terms are included [R15]. |

### 4.1 Terms

A Term is one of [R15]:

| Form | Meaning |
|---|---|
| `{ "case": UUID, "factor": f }` | The Case times factor f |
| `{ "case": UUID, "factor": [f_min, f_max] }` | The Case with f_min or f_max, whichever is less favourable. With f_min = 0 the Case may also be absent. |
| `{ "combination": UUID, "factor": f or [f_min, f_max] }` | Another Combination, as a nested term |
| `{ "either": [Term, …] }` | Exactly one of the terms, whichever is less favourable. At least two terms. |
| `{ "all": [Term, …] }` | All the terms together, as one term. Used as one alternative of `either`. |
| `{ "scaled_modes": UUID }` | Exactly one of the scaled modes of a Scaled Modes object, with its sign, whichever is less favourable; see §6 [R18] |

Rules:

- `factor` is optional; the default is 1.
- In a range, f_min ≤ f_max (`error` otherwise).
- `either` and `all` may be nested in each other to any depth.
- A Combination MUST NOT reference itself, directly or through nesting (`error`).
- A Case with sub-results, such as a modal Case, MUST NOT be a term (`error`) [R24].
- An `influence` Case MUST NOT be a term or an Envelope member (`error`). A `traffic` Case acts as an `either` of its maximum and its minimum ([`traffic.md`](traffic.md) §5.1) [TR8]. Mode shapes enter a Combination through Scaled Modes [R18].

*Example*, with Case names in place of UUIDs for readability: "A1 × 1.35 or 1.0; then either traffic leading with temperature accompanying, or temperature leading with traffic accompanying":

```json
"terms": [
  { "case": "A1", "factor": [1.0, 1.35] },
  { "either": [
    { "all": [ { "case": "A2", "factor": 1.35 }, { "case": "A3", "factor": [0, 0.9] } ] },
    { "all": [ { "case": "A3", "factor": 1.5 }, { "case": "A2", "factor": [0, 1.0] } ] }
  ] }
]
```

Common forms: "A2 or A3" is `either` with fixed factors. "A2 or A3 or neither" is `either` with ranges from 0. "A2 and/or A3" is two separate terms with ranges from 0.

### 4.2 Result of a Combination

- A Combination without ranges and `either` is a plain sum. It has one result. It is not stored in a result file; a reader computes it from the Case results [P15].
- A Combination with a range or an `either` has, per quantity and location, a maximum and a minimum. With each extreme, the governing choice is stored: the factor of each range and the chosen term of each `either`, and the mode and sign of each Scaled Modes term [R5, R15, R18].
- Terms MAY be calculated on different Analysis Models. This is reported with a `warning` [R17]. Results are combined per Analysis Model entity by UUID. An entity that has no result in every term is reported with a `warning` and gets no combined result; it is never skipped silently [R5, R17].
- A Combination is evaluated by superposition. A Case that was calculated nonlinearly MAY be a term; the result is then the sum, and it is the user's responsibility that this is valid.
- Principal stresses, `von_mises` and `tmax` are not superposed. They are calculated from the summed stress components of one situation ([`results.md`](results.md) §2.1) [P34].
- A term whose Case has `springs_nonlinear` = 1 in its result file ([`results.md`](results.md) §2) is reported with a `warning`: superposition does not hold for it (§3.1) [R32, P27].
- A term or an Envelope member whose Case has a `completion` other than `complete` is reported with a `warning`: its results are not those of the full loads [P26].

## 5. Envelope

An Envelope gives the extremes over a set of members. It is not a sum [R5, R16].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Envelope"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `members` | array of Member | yes | At least one [R16] |

A Member is `{ "case": UUID }`, `{ "combination": UUID }`, `{ "envelope": UUID }` or `{ "scaled_modes": UUID }` [R16, R18]. A Member that is a Case with sub-results includes all sub-results [R25].

Rules [R5]:

- Members MAY be calculated on different Analysis Models. This is reported with a `warning` [R17]. Extremes are found per Analysis Model entity by UUID, over the members that have a result for it.
- A member that has no result for a quantity is reported with a `warning`. It is never skipped silently.
- An Envelope MUST NOT reference itself, directly or through nesting (`error`).
- Per quantity and location, the Envelope stores the maximum and the minimum, the governing member with its sub-index, and for a Combination member the governing choice within it [R5, G4].

## 6. Scaled Modes

Scaled Modes takes the mode shapes of a buckling or modal Case, scales each one and gives the extremes over them. It is used, for example, for imperfections from buckling modes [R18].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"ScaledModes"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `case` | UUID → Analysis Case | yes | A Case of a `linear_buckling` or `modal` Task [R18] |
| `modes` | array of Scaled Mode | yes | At least one. Each mode at most once (`error`). |
| `signs` | enum | no, default `both` | `both`: each mode is taken positive and negative. `positive`: positive only [R18]. |

A Scaled Mode is `{ "sub_index": n, "amplitude": a }` [R18]:

- `sub_index` is the mode number, an integer ≥ 1 [R6]. A `sub_index` above the number of modes of the Case is invalid (`error`).
- `amplitude` is a number > 0 in m. The mode shape is scaled so that its largest translational displacement equals `amplitude`. This is independent of how the solver normalises the mode [R18]. *Example:* mode 1 with 0.020 and mode 2 with 0.035.

Each mode has its own amplitude [R18]. The result is, per quantity and location, the maximum and the minimum over the scaled modes and signs, with the governing mode and sign [R5, R18]. As a Combination term, Scaled Modes acts as an `either` over these modes and signs.

## 7. Imperfection

An Imperfection is an initial deviation of the geometry, for a second-order or buckling calculation [R28]. It is its own object, so that one Analysis Model can be calculated with several imperfections, for example a sway to the left and to the right, without a mesh per variant. A Task lists the Imperfections it uses in `imperfections`.

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Imperfection"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `kind` | enum | yes | `sway`, `bow`, `shape` or `offsets`, §7.2 [R29] |

The other keys depend on `kind`.

### 7.1 Use in a Task

Rules [R28]:

- Each Imperfection gives an offset (dx, dy, dz) in m, in global axes, at every analysis node. The Task calculates every Case on the analysis node positions plus the sum of the offsets of all its Imperfections. The stored positions of the Analysis Model do not change.
- The imperfect geometry is used by every kind of Analysis Type, also `linear_static`, `modal` and `linear_buckling`, and by every stage of a `staged` Task.
- `node_displacement` is the displacement from the imperfect geometry. It does not include the offsets.
- Element results use the same local axes as the same Case without Imperfections would use.
- An offset along a globally restrained translation ([`analysis-model.md`](analysis-model.md) §2.1) has no effect. A non-zero one is reported with a `warning`.
- When an Imperfection changes, the Cases of the Tasks that use it become `stale` [R2].

*Note:* equivalent horizontal forces and equivalent bow loads in place of a geometric imperfection are ordinary Loads in a Loadcase ([`loads.md`](loads.md)). They need no Imperfection. Member imperfections that a design code covers in its buckling curves belong to the Design Check [R9].

### 7.2 Kinds

**`sway`**: an initial inclination of the whole structure, linear with height [R29].

| Key | Type | Required | Description |
|---|---|---|---|
| `direction` | array of 3 numbers | yes | Global unit vector of the sway, within 1e-6 (`error`). It MUST be perpendicular to gravity within 1e-6 (`error`). |
| `inclination` | number > 0 | yes | Sway angle φ in rad, for example 1/200 |
| `base_level` | number | no | Height in m where the offset is zero. Default: the lowest analysis node. |

The height h of a node is its position along minus the gravity vector of the Project Core [U4], minus `base_level`. The offset is φ · h · `direction`. A design code factor on φ, such as α_h and α_m of EN 1993-1-1, is included in `inclination` by the application.

**`bow`**: an initial curvature of Beams [R29].

| Key | Type | Required | Description |
|---|---|---|---|
| `list` | UUID → List | one of the two | The Beams that get a bow, each its own bow. Other members of the List are skipped with a `warning` [O8]. |
| `elements` | array of UUID → analysis element | one of the two | One member as a chain of `beam2` elements in order, for an Analysis Model without Structural Model [R30]. Consecutive elements share a node (`error`). |
| `analysis_model` | UUID → Analysis Model | with `elements` | The Analysis Model of the elements; MUST be that of every Task that uses it (`error`) |
| `axis` | enum | yes | `y` or `z`: the local axis of the Beam along which the bow is positive |
| `amplitude` | number | one of the two | e0 in m at mid-length, signed along `axis` |
| `ratio` | number | one of the two | e0 / L, signed along `axis`, for example 1/300 |
| `curve` | enum | no, default `sine` | `sine`: e0 · sin(π s); `parabola`: 4 e0 · s · (1 − s) |

s is the relative position along the Beam (0 to 1 from Node I) and L its length along the arc. The offset at an analysis node of the Beam is the curve value along the local axis of the Beam at s. The `positions` of the `beam2` elements give s [AM8]. The offset at the Beam ends is zero, so neighbouring members keep their connection. With `list`, a `bow` needs the Structural Model, through the `source` of the analysis elements; on an Analysis Model without Structural Model it is invalid (`error`).

With `elements` [R30], the chain is the member: L is the sum of the element lengths, s is the length along the chain from its first node divided by L, and the axis is the local axis `axis` of the element at that node (at a node between two elements, the first of them). This is for an imported mesh without Structural Model, such as a GSA model with subdivided columns.

**`shape`**: the displaced shape of a Case, mostly a buckling mode [R29].

| Key | Type | Required | Description |
|---|---|---|---|
| `case` | UUID → Analysis Case | yes | A Case on the same Analysis Model as the Task (`error`) |
| `sub_index` | integer ≥ 1 | for a Case with sub-results | The mode number [R6]. Required for a `modal` or `linear_buckling` Case and not allowed otherwise (`error`). |
| `amplitude` | number > 0 | yes | Largest translational offset in m after scaling, as Scaled Modes [R18] |
| `sign` | 1 or −1 | no, default 1 | Direction of the shape |

The offsets are the translations `ux`, `uy`, `uz` of `node_displacement` of the Case, scaled so that the largest length of (ux, uy, uz) over all nodes equals `amplitude`, times `sign`. The rotations are not used. The Case MUST NOT be a Case of the Task itself, directly or through other Imperfections and initial Cases (`error`). When the Case has no current results, the Task cannot run (`warning`).

**`offsets`**: explicit offsets per analysis node, for example imported from a program that stores only the imperfect geometry [R29].

| Key | Type | Required | Description |
|---|---|---|---|
| `analysis_model` | UUID → Analysis Model | yes | MUST be the Analysis Model of every Task that uses it (`error`) |
| `nodes` | array of UUID → analysis node | yes | Nodes of that Analysis Model (`error`), each at most once |
| `offsets` | array of [dx, dy, dz] | yes | In m, global; as many as `nodes` (`error`). A node that is not listed has no offset. |

*Example:* a sway of 1/200 in +x and a sine bow of L/300 on the columns, for a second-order calculation:

```json
"imperfections": [
  { "id": "…", "type": "Imperfection", "number": 1, "name": "Sway +x",
    "kind": "sway", "direction": [1, 0, 0], "inclination": 0.005 },
  { "id": "…", "type": "Imperfection", "number": 2, "name": "Bow columns",
    "kind": "bow", "list": "…", "axis": "z", "ratio": 0.00333333 }
]
```

## 8. Design Check

A Design Check is separate from the Analysis Tasks [R9]. The full model is planned for a later version.

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"DesignCheck"`, `number`, `name` | | | See [`core-objects.md`](core-objects.md) §1. |
| `inputs` | array of Member | yes | Cases, Combinations or Envelopes, as §5; a Scaled Modes member is also allowed [R9] |
| `list` | UUID → List | yes | The objects to check [R9, O8] |
| `extensions` | object | yes | At least one code namespace, for example `eurocode`. All code content lives there [R9, G7]. |

## 9. Example

The [`examples/calculations.example.json`](../examples/calculations.example.json) file shows a staged bridge calculation in two stages with times for creep and shrinkage, a linear Task for traffic and temperature on the final State, a nonlinear traffic Task that starts from the last stage, a modal Task, a response spectrum Task in three directions, a buckling Task with Scaled Modes, a second-order Task with a buckling-mode and a bow Imperfection and arc-length path following, a serviceability and an ultimate Combination, an Envelope and a Design Check.
