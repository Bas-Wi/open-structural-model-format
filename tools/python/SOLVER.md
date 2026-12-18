# osmf-solve: a reference solver for OSMF

`osmf-solve` runs the Analysis Tasks of an OSMF package and writes the results as `.smr` files. It is a
reference implementation in Python (NumPy, SciPy): it shows how the calculation rules of the specification are
meant, and it is checked against closed-form solutions, published benchmarks and Oasys GSA. It is not built for
speed; a model of some 10 000 nodes solves in about a minute.

Status: proposed, on the branch `claude/solver`. Nothing in `specification/` or `schemas/` is changed by it.

## Install

```sh
python3 -m venv .venv && source .venv/bin/activate
pip install -e "tools/python[solver,test]"            # from the root of the repository
pip install -e "tools/python[solver,ifc,report,test]"  # with the IFC importer and the PDF report
```

On a Mac with Apple Silicon (M-series) this works with the Python of Homebrew (`brew install python@3.12`) or of
`uv`; NumPy, SciPy, h5py and ifcopenshell all have native arm64 wheels, so nothing is compiled. NumPy uses the
Accelerate framework of macOS for linear algebra.

## Commands

| Command | Does |
|---|---|
| `osmf-solve model.smf -o out/` | Runs every Task and writes one `.smr` per Task in `out/` |
| `osmf-compare model.smf` | Runs the package and compares with the results stored next to it |
| `osmf-generate in.smf out.smf [--max-size 1.0] [--add-cases] [--self-weight] [--plane xz] [--fix-lowest]` | Structural Model of Beams to an Analysis Model |
| `osmf-import-ifc model.ifc model.smf` | IFC (for example from Tekla Structures) to a Structural Model of Beams |
| `osmf-validate model.smf out/*.smr` | The reference validator, see [`README.md`](README.md) |
| `python -m benchmarks.run [--json bench.json] [names]` | Runs the benchmarks |
| `python -m benchmarks.report bench.json report.pdf` | Writes the validation report |
| `pytest` | The fast benchmarks and the validator tests |

From IFC to results:

```sh
osmf-import-ifc hall.ifc hall.smf
osmf-generate hall.smf hall-am.smf --max-size 1.0 --self-weight --add-cases --fix-lowest
osmf-solve hall-am.smf -o results/
```

## What it calculates

| Analysis Type | Supported |
|---|---|
| `linear_static` | Yes, with iteration of nonlinear springs, struts and ties [R32] |
| `nonlinear_static` | Second-order theory (P-delta) in one step, or large displacements and rotations with load steps; load, displacement and arc-length control; plasticity of Solids, Shells and Beams; cables as exact catenaries |
| `linear_buckling` | Yes |
| `modal` | Yes, consistent or lumped mass, rigid-body modes by a shift |
| `response_spectrum` | Yes: CQC, SRSS or absolute sum; directions by SRSS or 100/30 |
| `staged` | Linear stages that add up; adding and removing elements, changing supports and Properties; creep and shrinkage of Beams by EN 1992-1-1 with `time_dependent` |
| `influence` | Yes: a unit load on the load points of a line, of a list of points or of the grid of Carriageways; Shells and Beams (not Solids); Lists are not read |
| `traffic` | Yes, by influence surfaces: notional or marked lanes, the most unfavourable lane numbering and Vehicle positions per result, uniform loads where unfavourable, `anywhere`; no `accompanying` |

Outside the format, as functions: time history (Newmark) and harmonic response (`osmf_solver.analysis`), tendon
forces with friction and anchor slip, the creep, shrinkage and relaxation functions and the long-term loss of
prestress of EN 1992-1-1 (`osmf_solver.concrete`), and a reinforced concrete cross-section in bending with normal
force: resistance, moment-curvature and cracked stiffness (`osmf_solver.rcsection`).

### Reinforced concrete Beams

A geometry Section with `bars` (and parts with their own Material) is a composite section. In every calculation
its properties are weighted by elastic modulus relative to the Material of the Beam Property; a bar is added to
the concrete around it, which is not taken out. Mass and self-weight use the area of the parts with the density
of the Beam Property's Material. The Beam axis passes through the Section origin [B23]; the element lies on the
weighted centroid, with a rigid arm between the two.

Parts, lines and bars with `active_from` count only in that Structural State and its descendants [M15], so not
in a Task without `structural_state`. In a `staged` Task each stage uses the Section of its State; the Beam
forces of the stages are added, each about the centroid of the Section of its own stage. Stresses per part are
not written.

With `material: true` in a `nonlinear_static` Task each part and bar becomes fibres with the law of its own
Material: steel with `strength.f_y` (or `f_p01`) is elastic-plastic; concrete (category `concrete` with
`strength.f_ck`, in a Section with bars) carries no tension and follows `concrete_law` in compression. The result
`beam_fibre_strain` gives per Beam the smallest and largest strain of its fibres and the largest plastic strain
of its steel. The laws have no ultimate strain: check the strains yourself. A bar whose Material has a `prestrain`
is a bonded tendon: its prestress acts through the fibres. Do not also give it as a Tendon or as loads in the
same Case.

| Element | Shapes | Notes |
|---|---|---|
| Beam | `beam2` | Timoshenko or Euler-Bernoulli, tapered, offsets, releases, bar, strut, tie, cable |
| Spring | `spring2`, `ground_spring1` | Linear, compression-only, tension-only, gap, curves |
| Shell | `tri3`, `tri6`, `quad4`, `quad8`, `quad9` | Mindlin plate with membrane, drilling stiffness, orthotropy, Plate Stiffness |
| Shell, curved | `quad4` with `shell_formulation: "mitc4"`, `quad9` with `"mitc9"` | MITC4 (Dvorkin & Bathe 1984) and MITC9 (Bucalem & Bathe 1993): continuum based shells with a director at every node (averaged over the MITC elements at the node unless they meet at more than 20 degrees), assumed strains (MITC4: transverse shear, plus the four incompatible membrane modes of the flat `quad4` so that in-plane bending does not lock; MITC9: all components), 2 x 2 x 2 and 3 x 3 x 2 points. For warped quadrilaterals and doubly curved shells. Linear stiffness and resultants of their own; loads, mass, geometric stiffness and corotation as the flat element; with plasticity the flat element is used |
| Solid-shell | `hex8` with `solid_formulation: "solid_shell"` | One hex8 through the thickness of a thin wall; nodes 1-4 on one face, 5-8 on the other. Translations only and 3D elasticity, with assumed natural strains for the transverse shear (edge mid-points, as MITC4) and the thickness strain (corners, Betsch & Stein 1995), and five enhanced assumed strain modes (Simo & Rifai 1990) against membrane and Poisson thickness locking; 2 x 2 x 2 points. Linear; in a nonlinear calculation the hex8 with incompatible modes is used. Passes the membrane patch test; a distortion through the thickness is not reproduced exactly |
| Solid | `tet4`, `tet10`, `wedge6`, `wedge15`, `hex8` (enhanced strains), `hex20`, `pyramid5` | Plasticity |
| Coupling | rigid, equal, distributing | A prescribed displacement of a source node is passed on to its targets |

## Settings that the format does not have

They are stored in the extension `osmf_solver`, which the package declares in its manifest.

| Where | Key | Meaning |
|---|---|---|
| Task | `geometric_theory` | `second_order` or `large_displacement` for a `nonlinear_static` Task with `geometric` |
| Task | `mass_formulation` | `consistent` (default) or `lumped` |
| Task | `adaptive` | Arc length adapts its step (default `true`) |
| Task | `creep_steps` | Time steps per stage interval of a `time_dependent` staged Task (default 24) |
| Task | `submodel` | `{ nodes, driving, tolerance, force_nodes, force_factor, loads }`: see Submodelling |
| Analysis Case | `traffic_state` | `{ case, quantity, element, position, component, extreme, factor }`: the governing placement of one traffic result as a load; see How influence and traffic are calculated |
| Analysis Model | `contacts` | older form of `analysis_contacts`, still read: see Surface contact |
| Task | `sequence` | `true`: the Cases of a `nonlinear_static` Task are a load history; each Case starts from the end of the one before |
| Task | `step_growth_iterations` | Under load control a step that was cut is doubled again after a step that converged in at most this many iterations (default 6) |
| Task | `min_step_fraction` | Under load control a Case stops as `not_converged` when a step has to be cut below this fraction of a load step (default: no limit, only eight cuts in a row) |
| Task | `line_search` | `true`: every Newton correction is shortened (halved up to five times) while it does not lower the residual or while it turns an element inside out (default only with friction) |
| Spring element or Spring Property | `friction` | `{ mu }`: Coulomb friction; `x` is the normal, `y` and `z` slide when their force exceeds `mu` times the compression in `x` |
| Shell Property | `incompatible_modes` | `false`: a flat `quad4` without its four incompatible membrane modes (default `true`). The CBFEM plates set it: with spreading plasticity the inner iteration of those modes can diverge, and the Newton iteration of the whole model then stalls |
| Shell Property | `shell_formulation` | `flat` (default), `mitc4` (curved MITC4 for `quad4`) or `mitc9` (curved MITC9 for `quad9`); see What it calculates |
| Solid Property | `solid_formulation` | `standard` (default), `solid_shell` (the solid-shell `hex8`; see What it calculates) or `reduced_integration` (`hex20` with 2 x 2 x 2 points instead of 3 x 3 x 3: no volumetric locking at large plastic strains) |
| Material | `hardening_modulus` | Linear isotropic hardening after `strength.f_y`, in Pa |
| Material | `hardening_curve` | `[[equivalent plastic strain, true stress (Pa)], …]`: isotropic hardening of Solids, linear between the points and with the last slope after them; replaces `hardening_modulus` |
| Material | `finite_strain` | `true`: plasticity of Solids at large strains in a `large_displacement` Task (logarithmic strains, Miehe, Apel and Lambrecht 2002); see Ductile fracture |
| Material | `fracture` | `{ criterion: "rice_tracey", alpha, beta }` or `{ criterion: "bao_wierzbicki", C1, C2, eta0 }`: the damage index of Solids, written as `solid_damage`; see Ductile fracture |
| Material | `concrete_law` | Concrete in fibres: `en1992_nonlinear` (default; EN 1992-1-1 3.1.5 with f_cm = f_ck + 8 MPa), `parabola_rectangle` (3.1.7) or `no_tension` (linear in compression) |
| Material | `f_cd` | Peak stress of `parabola_rectangle`, in Pa (default `strength.f_ck`) |
| Material | `prestrain` | Steel in fibres: its strain when the Beam is undeformed (bonded tendon after stressing); acts only with `material: true` |
| Spring element or Spring Property (the element wins) | `connector` | `{ type: "weld", f_w, throat, length, k, hardening, strain_limit }` or `{ type: "bolt", F_t_Rd, F_v_Rd, F_v_lim, k_t, k_v, c1, c2, F_b_Rd, B_p_Rd, F_s_Rd, F_p_C }`: an elastic-plastic weld or bolt between plates; see CBFEM joints |
| Task (`solver`) | `limit` | `{ plastic_strain, connector, deformation, tolerance }`: a `nonlinear_static` Task stops where the largest plastic strain of the Shells and Solids reaches `plastic_strain`, a connector its utilisation `connector` (default 1.0; a weld counts its plastic strain against `strain_limit`), or the relative displacement of two nodes `deformation: { nodes: [a, b], dof, value }` reaches `value` (3 % of the chord width of a hollow section joint), within `tolerance` (default 0.02); the Case attribute `stopped_by` says which; see CBFEM joints |
| Task (`solver`) | `line_search` | `true`: under load control, a Newton correction that does not lower the residual is shortened (halved up to five times); for spreading plasticity (the CBFEM joints set it) |
| Material | `creep_shrinkage` | `{ f_cm (Pa), rh (%), h0 (m), cement (S, N, R), t_s (days) }` for creep and shrinkage |

## CBFEM joints

The component based finite element method (Wald et al., *Benchmark cases for advanced design of structural steel
connections*, 2020) models a steel joint as plates of `quad4` Shells with von Mises plasticity (9 layers, hardening
E/10000), welds and bolts as Spring elements with a `connector`, and contact between plates as compression-only
springs. `osmf_solver/cbfem.py` builds such joints (plates with holes, I and box members, welds, bolts, contact) with
the Builder; `benchmarks/idea_*.py` are the examples of the book.

- A weld connector links a node of the welded plate to the plate it is welded to (rigidly offset to the weld root).
  It is elastic-plastic with the directional method of EN 1993-1-8 4.5.3.2: yield when
  `3 f_x² + 2 f_y² + 2 f_z² = (f_w a l)²` with `f_w = f_u / (beta_w gamma_M2)` with `x` along the weld, nearly perfect plasticity (`hardening`), plastic
  strain = plastic slip / throat. The weld fails at 5 % plastic strain.
- A bolt connector has a tension-only axial law (ISO 898 with `c1`, `c2`) and a bilinear shear law (2/3 of
  `F_v_lim` elastic, then hardening to `F_v_lim` at three times that slip). Its utilisation is the largest of
  F_t/F_t,Rd, F_v/F_v,Rd, F_v/F_b,Rd, F_t/B_p,Rd and the interaction F_v/F_v,Rd + F_t/(1.4 F_t,Rd) (EN 1993-1-8
  Table 3.4); `F_s_Rd` makes it a slip-resistant bolt. Utilisation 100 % ends the calculation.
- A `limit` on the Task stops the load path where the first plate reaches 5 % plastic strain, a weld 5 %, or a bolt
  100 %, by shortening the last step until the criterion is met within 2 %. The design resistance is the load factor
  at the stop times the applied load. The result `connector_check` gives utilisation, plastic strain and forces per connector.
- Mesh: the book's default (3.2.2), `cbfem.default_mesh`: 8 elements over the depth of a member, 16 over an end plate
  or the largest wall of a hollow section, 10 to 50 mm. The 5 % strain is a strain at the scale of these elements:
  where strain concentrates (a web under a transverse wall, the edge of a hole) a finer mesh reaches it at a lower
  load (7.4: 364 kN with 10 mm elements, 420 kN with the default, FM 413 kN).
- A bolt is joined to its plate by a rigid washer area (radius d_w / 2) by default. `contact_edge` (block shear,
  bearing type): compression-only radial springs from the bolt axis to the edge of the hole, and the washer area
  coupled in the bolt direction only; `washer: "distributing"`: the bolt end follows the mean normal displacement of
  the washer area (a tree of two-node `equal` couplings), so that the area is not stiffened.
- Local buckling (book 3.10, chapter 6): a materially nonlinear analysis gives M_ult,k, a `linear_buckling` Task of
  the same model gives M_cr, and EN 1993-1-5 Annex B gives rho from lambda_p = sqrt(M_ult,k / M_cr) (alpha_p = 0.34,
  lambda_p0 = 0.8); M_Rd = rho M_ult,k. This is post-processing in `benchmarks/idea_buckling.py`.
- Column bases (chapter 8): the concrete is a bed of compression-only ground springs (E_c / 0.25 m per area) and the
  concrete check of the book (3.9.2) is applied to the result: the compression force over the effective area (the
  section widened by c, cut by the area in compression) against f_jd. With a constant axial force and a growing
  moment the Task is a `sequence` of Cases.
- The Newton iteration of these models stops at a residual of 1e-4 of the forces: the penalty springs of the rigid
  plate junctions leave a floor of about 1e-5, below which a tighter tolerance only cuts the steps until the path
  ends early.
- Plastic flat shells of the same shape, thickness and material are evaluated in batches (`ShellBatch`); results are
  the same as element by element. The plates are `quad4` without incompatible modes (`incompatible_modes: false`) and
  the Task uses `line_search`. A symmetric tangent is factored with a minimum degree ordering in symmetric mode, two to
  four times faster than the default on these models.

## How influence and traffic are calculated

A unit load reaches the elements of the Load Plane like this (the specification leaves the algorithm free
[F6]): a Shell under the point takes it at its nodes by its shape functions; a point on a Beam loads that Beam;
otherwise the load spans between the nearest Beams on both sides by the lever rule, along `angle` for `single`
and half along each plane axis for `two_way` and `multi_way`. With a Beam on one side only, that Beam takes
the load, which is reported.

Free Point, Line and Area Loads of a Loadcase that no analysis Load refers to by `source` are distributed the
same way when the Task is calculated: a line in pieces of at most 0.25 m, an area in cells of about 0.25 m. A
share that reaches no element is reported [F8].

A `traffic` Task always computes its own influence surfaces on `spacing` (an `influence_case` is not reused).
Between load points the surface is linear, so on a short span a coarse grid gives values that are too low: 0.5 %
with 0.5 m on a 10 m span. Lanes move across in steps of the lane width divided by a whole number near the
transverse spacing, measured from both edges. A Vehicle is on the centre line of its lane, along the axis, also
partly on the bridge; a wheel with a contact area acts as four point loads. The Vehicle of a lane and its uniform
load are each left out when they are favourable. Uniform loads act on straight strips: on a curved axis the area
is not corrected. Results are `values` with maximum and minimum, `governing` and `configurations`.

A Case of a `linear_static` Task with the extension `traffic_state` carries the governing placement of one result
of a traffic Case as an ordinary load: `case` (the traffic Case), `quantity`, `element`, `position` (index of the
result position; negative counts from the end), `component`, `extreme` (`max` or `min`) and `factor` (default 1).
The Vehicles are put back at their places and the uniform loads on the parts of their strips where the influence
surface is unfavourable (for marked lanes the remaining area outside the loaded lanes too); every load point goes
through the same distribution as the unit load. The result of that Case at the chosen position equals the
envelope value. The traffic Case must be calculated in the same run, as its influence surfaces are kept in memory
only.

## Submodelling

A `linear_static` Task on a local Analysis Model can be driven by a Case of a global model in the same package.
The Task extension names the boundary nodes and, per Case, the driving Case:

```json
"extensions": { "osmf_solver": { "submodel": {
  "nodes": ["…"], "driving": { "<Case>": "<driving Case>" }, "tolerance": 0.05 } } }
```

Each boundary node gets the global displacement at its position as a prescribed displacement: from the Solid
that contains it, else from the nearest Shell mid-surface, else from the nearest Beam axis within `tolerance`
(plane sections, so a node off the axis follows the rotation). Rotations are prescribed too where the global
element has them. Loads on the cut-out part must be given again in the local model. The global model is read
without imperfections and in its base state.

A local model that is stiffer than the Beams it replaces draws too much force when every cut is displacement
driven (a gusset plate in a truss: 1.3 to 2.2 times the member forces). Then drive one cut by displacements
(`nodes`, which also removes the rigid body motion) and the others by forces:

- `force_nodes`: boundary nodes that get the section forces of the global Beam at their place instead of a
  displacement. Nodes are grouped by nearest Beam and position along it; the force of each group is spread
  equally over its nodes and its moment linearly over their distance to the group centroid. `force_factor`
  scales these forces (0.5 when the local model is one of two symmetric halves, such as one plate of two).
- `loads`: a list of `{ beam, node, nodes, factor }`: the end force of a global Beam that ends in the cut-out part
  but is not in the local model (a cross girder, a bracing bar), applied on the local `nodes` in the same way.

A driving Case of a `linear_static` Task supplies its own load factors (also synthetic ones such as a
`traffic_state`); for other Cases the factors are read from the Case.

## Surface contact

The solver calculates the Contacts of the format (`specification/contact.md`, K17): `contacts` of the Structural
Model and `analysis_contacts` of the Analysis Model file.

```json
{ "id": "...", "type": "Contact", "number": 12, "group": "G1",
  "slave": { "members": ["<Shell>"], "side": "bottom", "region": { "nodes": ["...", "...", "...", "..."] } },
  "master": { "members": ["<Solid>"], "faces": [2] },
  "friction": 0.3, "stiffness": 4.0e14, "tolerance": 0.002 }
```

For a Contact of the Structural Model the solver takes the analysis elements whose `source` is one of the `members`.
A surface is the free faces of those Solids, or the top (`side` `top`, along the element normal) or bottom of the
Shells: the mid-surface moved by half the thickness. Without `side` the side that faces the other surface is taken.
`region` (a Loop of Nodes) and `faces` (Face numbers of one Solid) limit the surface to the element faces whose
centre lies inside the Loop or on the Face, so the mesh should follow the outline. A Contact that an Analysis
Contact names as `source` is taken from the Analysis Contact; `inactive` Contacts are skipped.

The meshes do not have to match. Every slave node is projected once, on the undeformed geometry, on the master face
under it (within `tolerance`, default half a master face size) and becomes a contact element between the node and
that point: open, or closed with `stiffness` (N/m3, default 10 E / face size) times its tributary area, and with
Coulomb friction along the face (`friction`, the stick stiffness is a quarter of the normal stiffness). For Shells
the rotations of the nodes take part in the slip of the surface. The pairing does not move with the slip: `sliding`
`small`; `finite` is read as `small` with a warning. Results per slave node are in the quantity `contact_force`
(`fn ft1 ft2 pressure opening`). Friction makes a `linear_static` Case iterate with a line search; a load history
needs `sequence`.

Finite sliding (`sliding` `finite`, K18): the pairing is made again on the deformed geometry at the start of every
iteration (the first 25 of a `linear_static` Case, the first 15 of a load step), and the contact law is linear around
the latest pairing. A node that was in contact stays connected for one iteration after its pairing moved, so that a
body held only by contact keeps its support; the next pairing lets it go if it pulls. A point that slid at the end of a step starts the next step with the sliding tangent, and when the first solve was made
with the tangent of sticking before there was pressure, the pairing waits one iteration. A long
slide without friction can be one `linear_static` Case; with friction it is a history: `nonlinear_static` with load
steps of about half an element; the convergence is then slow (the solver cuts steps: the benchmark of 18 steps
takes almost five minutes). Limits: no geometric stiffness of the contact itself, and the test that a Solid face
looks at the master uses the undeformed normal of the slave (moderate rotations).

Self contact (K18): slave and master with the same elements. Every node of the surface is tested against the faces
of that surface, except its own faces and their neighbours. Contact that arises only after deformation needs
`finite`; that combination is implemented but has no benchmark yet.

Lines (K18): Beams (`members`, or beam elements in `elements`) and Shell edges (`edges`, or `nodes`) with `offset`
and `width`. A line against a surface: the nodes of the line are slave nodes with the tributary length times `width`
as area, at `offset` from the axis; a surface named as slave against a line is turned round. Line against line:
one contact point where two segments cross (between the closest points, with both offsets), and node on segment
where the lines run along each other (within 20 degrees). Line against line is small sliding, edges are straight,
and the rotation of a Beam does not move its contact line.

`Builder.member_contact` writes a Contact of the Structural Model and `Builder.contact` an Analysis Contact, for a
mesh without Structural Model. The older extension form (`contacts` in `osmf_solver` on the Analysis Model) is still
read.

## Riveted joints

`benchmarks/rivets.py` holds the models of Rodenburg, Hengeveld and Maljaars (IABSE Ghent 2025) that the solver can make:
the rivet rows as a system of springs, a strip with an open hole, a hole loaded by a pin through compression-only springs
along the radius, and a web splice as two membranes with the rivets as springs. `riveted_joint_solid` is the solid model of one rivet column with rivets clamped by cooling and friction between
all bodies, loaded and unloaded as a load history. Contact is node to node, so for small slip and matching meshes.

`pin_loaded_flange` and `riveted_flange` model the flanges of details 1 and 2 (staggered rivets in several columns,
straps of their real outline): the first row as pins in the real ply (table 5) and the whole flange as two membranes
with the rivets as springs (table 4). The solid models of whole flanges with clamping and friction (table 6) are not
made: one rivet column of the web already takes eight minutes in this solver.

## Ductile fracture

With `finite_strain` a Solid works in logarithmic strain space: the Hencky strain 1/2 ln C is split additively into
an elastic and a plastic part, the return map is that of small strains (with `hardening_curve` solved per point by
Newton), and the stress conjugate to the Hencky strain is pulled back to the second Piola-Kirchhoff stress through the
derivative of the logarithm in the principal directions of C. For an isotropic material this is exact in uniaxial
tension and close to multiplicative plasticity elsewhere. The tangent is found by forward differences per point.
Written stresses are Cauchy stresses. A hex8 with `finite_strain` in a geometrically nonlinear Task is an F-bar
element (de Souza Neto et al. 1996, total Lagrangian form: the volume change of the element centre at every point)
with an element tangent by forward differences, instead of the incompatible modes: those lose stability at large
plastic strains and the iteration then cycles.

With `fracture` every integration point sums the damage index D = sum(d peeq / eps_f(eta)), with eta the stress
triaxiality (mean stress over von Mises stress) at the end of the step. Rice-Tracey: eps_f = alpha exp(beta eta)
(void growth model, default alpha 2.0, beta -1.5). Bao-Wierzbicki: infinite below eta = -1/3, C1 / (3 eta + 1) up
to 0, (C2 - C1)(eta / eta0)^2 + C1 up to eta0 (default 1/3), C2 eta0 / eta above. `solid_damage` gives `triaxiality`
and `damage` at the element nodes. Elements are not removed: fracture starts where D reaches 1, and the calculation
is followed up to that moment. A Task does not stop there by itself.

In a nonlinear Task the Solids of one shape, Material law and stiffness are evaluated together, vectorized over
the elements.

The bolt model of `benchmarks/fracture.py` (Yang, Veljkovic and Liu 2021; hex20 with reduced integration) has no nut: the nut
is rigid and its teeth are an elastic foundation of E / 1 mm on the loaded flanks of the bolt (Ground Springs along
the flank normal, by the flank area of each node, free to slide). Contact between the threads of bolt and nut with
friction at large strains does not converge in this solver: the pairing changes while the flanks yield.

## Combinations and Envelopes

After the Tasks, `osmf-solve` calculates every Combination with a choice (a factor range, an `either`, a traffic
Case) and every Envelope whose Cases it has just calculated, and writes them to `<package>_combinations.smr`
under `envelopes/`, with `values`, `governing` and `configurations`. Each component has its own maximum and
minimum. A Combination without choices is a plain sum and is not stored [P15]; it can be a term or a member.

## How a staged Task is read

The specification does not say when in a stage the loads act [R27]. This solver takes: the time between the
`time` of the previous stage and of this stage passes on the structure of the previous stage, and at its `time`
the changes of the State and the loads of the Case act at once. Concrete that is added in a stage starts its age
at the time of the previous stage, so it is loaded at the age `time` − previous `time`. To get the state after a
long time, add a last stage with an empty Case and a late `time`.

## Known limits

- The F-bar hex8 of `finite_strain` can become unstable in a notched part that yields over its whole section (the
  threaded bolt of `benchmarks/fracture.py`): the tangent gets negative eigenvalues and the steps shrink to a few
  micrometres. A round bar necks without trouble. Without F-bar the hex8 locks and hardly necks. The `hex20` with
  `reduced_integration` (and `wedge15` at an axis) has neither problem and is used for the bolt.

- Material nonlinearity for Solids, for Shells (von Mises in 9 layers, plane stress per layer) and for Beams (fibres, for the
  parametric Sections rectangle, i_section and rectangular_hollow; a plastic hinge needs short elements: L/8 gives a
  limit load that is 8 % too high, L/32 one that is 1.5 % too high) and for geometry Sections. Beams with releases, a taper
  or an explicit or library Section stay elastic. Concrete in fibres has no memory (it unloads along its loading curve),
  no tension stiffening and no shear failure; tendons act as loads, not as fibres with a prestrain.
  `tri3` is up to 8 % too stiff in plastic bending.
- The flat elements project every element on one plane. On warped quadrilaterals they are far too stiff or erratic:
  NAFEMS LE3 (hemisphere meshed as three patches of warped quadrilaterals) gives 37, 68, 89 and 95 % of 185 mm with
  8, 16, 32 and 48 `quad4` per patch, and the twisted beam of MacNeal & Harder is 10 to 17 % off and does not
  converge clearly. On meshes of plane quadrilaterals (the pinched hemisphere on a latitude-longitude mesh,
  Scordelis-Lo, LE2, LE5) they are good. Use `shell_formulation: "mitc4"` for warped meshes; it gives LE3 within
  1 % with 768 elements, and `mitc9` with 48. `quad8` is flat too; for a curved quadratic element use `quad9` with `mitc9`.
- Couplings keep their small-rotation form in a large-displacement calculation.
- Struts and ties act in both directions in a calculation with load steps.
- A staged Task has linear stages; creep and shrinkage act on Beams only, with the forces of an element as their
  mean, so the mesh has to follow the moment line. Relaxation and the long-term losses of Tendons are not included.
- A Tendon is calculated as the Loads that `osmf-generate` makes of it (Tendons in straight Beams); its long-term losses are not.
- Free Temperature Loads, Scaled Modes in Combinations and Envelopes, and Design Checks are not calculated.
- `osmf-generate` handles Beams and the Tendons in them only; `osmf-import-ifc` handles bar-shaped members with one extruded profile.

## Validation

`benchmarks/` holds the checks, by group: frames, solids, contact, shells, nonlinear, cables, dynamics, concrete,
staged, traffic, submodel, rivets, surface, bearings (Hertz contact, rolling), bolts (a
threaded bolt to plastic collapse), idea_welds, idea_bolts, idea_buckling, idea_hollow, idea_bases and idea_frames (CBFEM joints of the IDEA StatiCa verification book) and truss_bridge (a project with submodels). Every check has a target with its source (closed form, NAFEMS, a paper, another program) and a
tolerance. `python -m benchmarks.report` writes them into a PDF with the method, the sources and the deviations.
The NAFEMS tests in the checks are LE1, LE2, LE3 (MITC4, MITC9), LE5, LE6 (shells), LE10 (solids), FV2, FV16, FV32, FV52 and forced
vibration test 5 (dynamics), the Hertz cylinder of R0094 (contact) and NL7A/B (plastic collapse of a plate, against
the corrected bounds of Ramsay 2019). The shell problems of MacNeal & Harder (1985) in the checks are Scordelis-Lo,
the pinched hemisphere, the pinched cylinder and the twisted beam. The solid-shell is checked on a membrane patch test, a thin plate, Scordelis-Lo, the
pinched hemisphere and the twisted beam. Every elastic shell check (static, buckling, modal and the hinged
roof) also runs with `mitc4` and `mitc9`; the plastic ones do not, since plasticity uses the flat element.
