# OSMF Decision Log

This log lists the design decisions for OSMF, classified as described in
`docs/principles.md` §14:

- **Agreed** — explicitly approved. Fixed unless reopened.
- **Proposed** — presented, not yet approved.
- **Open** — requires a decision.

Each entry is one line. Detailed definitions belong in the relevant
specification file; this log is the index, not the specification.

Sources: the OSMF design baseline (transfer bundle, November 2026) and the
design review sessions of 28 November 2026. Where a later decision replaced
an earlier one, the entry states what it replaces.

---

## 1. Architecture and domains

| # | Decision | Status |
|---|----------|--------|
| A1 | Standard data path is Geometry Model → Structural Model → Analysis Model. | Agreed |
| A2 | The path is not mandatory: an Analysis Model may be imported or created without a Structural Model (`docs/principles.md` §4 retained). | Agreed |
| A3 | The Structural Model holds mesh instructions (intent and settings); the Analysis Model holds the generated mesh. | Agreed |
| A4 | The Structural Model contains no solver-generated discretization or solver element settings. | Agreed |
| A5 | A project-level domain named **Calculations** holds Analysis Tasks, Cases, Combinations, Envelopes and Design Checks. The Analysis Model is the generated representation referenced by Tasks. | Agreed |
| A6 | Roadmap order: Structural Model, then Analysis Model, then Geometry Model. Phases reflect specification priority, not data flow. | Agreed |

## 2. Units

| # | Decision | Status |
|---|----------|--------|
| U1 | All values are stored in fixed SI units per quantity: m, N, kg, s, K (a ΔT is numerically equal in K and °C). | Agreed |
| U2 | Rotations and rotational stiffness in radians. Input angles (Section rotation, Load Plane distribution angle) in degrees. | Agreed |
| U3 | Display units are an application concern. An optional preferred-units field in the Project Core never changes stored values. | Agreed |
| U4 | Global Z points up by convention. Gravity is stored in the Project Core as a vector in m/s², default (0, 0, −9.81). | Agreed |

## 3. Objects, identity, numbering, Groups and Lists

| # | Decision | Status |
|---|----------|--------|
| O1 | Objects have a UUID, an object number where appropriate, an optional name and explicit references. The UUID is the identity; references always use the UUID. | Agreed |
| O2 | Object numbers are positive integers with no encoded meaning; gaps are allowed. | Agreed |
| O3 | Beam, Shell, Solid, Spring, Ground Spring and Constraint share **one element number sequence** (e.g. Beam 3 and Shell 3 cannot coexist). Other object types (Node, Material, Section, Properties, Mass, Loads, …) each have their own sequence. | Agreed |
| O4 | Shared definitions (Materials, Sections, Properties) are separate objects referenced by instances. | Agreed |
| O5 | Copies receive new identities and numbers; selected internal relationships reconnect to the copies; unselected Nodes are recreated rather than linked; shared Materials/Sections/Properties are reused. | Agreed |
| O6 | Copying a Group creates new contained objects, reconnects internal relationships and drops external connections; the original is unchanged. | Agreed |
| O7 | Every element belongs to exactly one Group; numbering per parent, optional names; maximum three levels (e.g. G1, G1_1, G1_1_1). Parent Groups may contain elements and subgroups. *Refined by O12: only elements, and a Group is a label, not an object.* | Agreed |
| O8 | A List is a set of typed terms, each *include* or *exclude*: Object (UUID, static), Group (label, dynamic, option to include subgroups), Property (dynamic), List (dynamic, no cycles). Ranges such as `1 to 100` are expanded to static Object terms at input. No text grammar in the core. *Replaces the earlier rule that membership is copied, not dynamic.* | Agreed |
| O9 | Any structural object type may be a List member; mixed-type Lists are allowed. Where a List is used, members of non-applicable types are skipped and reported, never silently. | Agreed |
| O10 | Lists do not affect Group membership or object properties. An object may be in multiple Lists. | Agreed |
| O11 | Every object has a required `type` field with its type name in PascalCase. | Agreed |
| O12 | A Group is a label on an element (`group: "G1_2"`), not an object. Only elements (Beam, Shell, Solid, Spring, Ground Spring, Constraint) have a Group; Nodes, Mass, shared definitions, Loads and Lists do not. The hierarchy follows from the label. Without user Groups, writers use `G1`. Group names are kept in a separate table (label → name). Lists and Group copies [O6] use the label. *Refines O6, O7 and O8.* | Agreed |
| O13 | Writers generate UUID version 4 or 7; readers accept any version. *Refined by O21.* | Agreed |
| O14 | `number` is required for every type with a number sequence. Analysis Model objects have their own sequences per Analysis Model. | Agreed |
| O15 | Each Load type has its own number sequence (Node Load, Beam Line Load, …). | Agreed |
| O16 | Analysis Model generation keeps numbers: an analysis node for a Structural Model Node takes over its number, and an analysis element that corresponds one-to-one to an element takes over its number. Nodes and elements created by meshing or splitting get numbers above the highest Structural Model number. | Agreed |
| O17 | `include_subgroups` on a Group term defaults to `true`. | Agreed |
| O18 | A Property term may also reference a Material or Section; it selects objects that use it directly or through their Property. | Agreed |
| O19 | List resolution does not depend on term order: union of includes minus union of excludes, so an exclude always wins. | Agreed |
| O20 | Group names are stored in an optional map `group_names` in the Project Core, from label to name. A label without a name is allowed; a name of an unused label may be kept. | Agreed |
| O21 | Writers should generate UUID version 7, because consecutive time-ordered UUIDs compress better; version 4 stays allowed and readers accept any version. *Refines O13.* | Agreed |
| O22 | An informative text notation for Lists: `G<label>`, `Elem<n>` for every element type (one shared sequence), `Node<n>`, `List<n>`, joined with `+` (include) and `-` (exclude), for example `G1+G2-Elem17+Node3`. Lists are still stored only as terms (O8). | Agreed |

## 4. Nodes and supports

| # | Decision | Status |
|---|----------|--------|
| N1 | Node: UUID, number, optional name, global X/Y/Z, optional Simple Support. No local orientation. *Refined by O12: a Node has no Group.* | Agreed |
| N2 | Simple Support: six DOFs (X, Y, Z, XX, YY, ZZ), each Free or Fixed, stored on the Node. | Agreed |
| N3 | Complex and angled supports use Ground Springs. Simple Support and Ground Spring must not conflict on the same DOF. *Refined by N9: a conflict is a warning, not an error.* | Agreed |
| N4 | Line and area supports are not dataset entities; postprocessing reconstructs them from nodal reactions and constraints. *Replaced by N10.* | Agreed |
| N5 | Documentation uses only Simple Support, Ground Spring, Spring and Constraint. "Rigid link" is not a separate concept: use a Rigid Point-to-Point Constraint. | Agreed |
| N6 | Node coordinates are stored as `position: [x, y, z]` in m, global axes. | Agreed |
| N7 | A Simple Support is an object with keys `x`, `y`, `z`, `xx`, `yy`, `zz` and values `free` or `fixed`; a missing key means free. | Agreed |
| N8 | Nodes closer than 1e-6 m give a warning and are not merged by the format. | Agreed |
| N9 | A Simple Support and a Ground Spring on the same DOF give a warning: the Simple Support wins and the Ground Spring is ignored for that DOF. | Agreed |
| N10 | A Ground Spring is on exactly one of a Node, a line (`{beam}` or `{shell, edge}`) or a face (`{shell}` or `{solid, face}`). The Ground Spring Property has `distribution` `point`, `line` or `area`, which sets the unit of `k` (per point, per m, per m²); a mismatch is an error. Local axes default to the Beam or Shell axes, or `orientation`. The Analysis Model has one `ground_spring1` per node with a `factor` (tributary length or area) and `source`. Line and area supports and bedding are therefore stored. Replaces N4. | Agreed |

## 5. Elements: common

| # | Decision | Status |
|---|----------|--------|
| E1 | Every element has an `inactive` flag (true/false). An inactive element stays in the Structural Model with its properties but is excluded from the Analysis Model; loads or mass on it are skipped and reported. Not used for construction stages (see Structural State). *Replaces the "Auxiliary Member" candidate.* | Agreed |

## 6. Beams, Beam Properties and Sections

| # | Decision | Status |
|---|----------|--------|
| B1 | Beam: UUID, number, optional name, Node I/J, Group, optional Beam Property reference. | Agreed |
| B2 | Beam shape is straight (default) or a circular arc from Node I to Node J through a third point (coordinates, not a Node). Splines are outside the core. *Reopens the earlier "Beam is straight" rule.* | Agreed |
| B3 | Arc segmentation is a Structural Model mesh instruction (number of segments, maximum length or maximum angle); the Analysis Model receives straight segments. | Agreed |
| B4 | A Beam without a Beam Property has no stiffness and no mass. If it lies in or on a Shell or Solid, the mesh follows it; loads on it transfer to the underlying mesh (error if it lies on nothing); it can serve as a Line in Line-to-Line and Line-to-Point Constraints. | Agreed |
| B5 | Beam Property: element type, Material, Section (or Sections at I and J), rotation about local x, offsets at I/J, releases. | Agreed |
| B6 | Element types: Beam (with shear deformation), Beam (no shear deformation), Bar, Strut (compression-only), Tie (tension-only). | Agreed |
| B7 | Local x from I to J (along the tangent for arcs). Global Z is the reference for local y/z, Global Y fallback when near-parallel; deterministic right-handed axes; Section rotation is additional rotation about local x. For arcs, the same rule is applied at each point. | Agreed |
| B8 | Reference-switch tolerance is 1e-6 in the projection/parallelism test (numeric, not an angle). | Agreed |
| B9 | Positions along a Beam (loads, taper) are measured from Node I, along the arc length for arcs. | Agreed |
| B10 | Offsets are (dy, dz) only, independently at I and J; no axial offsets. The offset is a vector from the Node to the actual member end (end = node + offset), in the local axes of the node line I→J. Node geometry is unchanged; section alignments are converted to explicit offsets. *Replaces the earlier (dx, dy, dz).* | Agreed |
| B11 | Simple releases on the Beam at I/J; complex releases may use a separate Release object; no conflicting definitions per DOF/end; no along-length releases. *Refined by B24: partial and nonlinear releases are a DOF Behaviour in the release, not a separate object.* | Agreed |
| B12 | Tapered Beam: Sections at I and J; one Section applies over the full length; identical Sections mean prismatic. | Agreed |
| B13 | Taper requires the same definition method and shape type at both ends, otherwise the model is invalid (reported). Parametric: dimensions vary linearly, properties are derived from the interpolated geometry. User-defined: same topology, coordinates vary linearly. Explicit properties: values vary linearly. Profile library: not taperable (convert to parametric first). Non-linear haunches: split the member. | Agreed |
| B14 | Sections are reusable objects: explicit properties, parametric, profile library, or user-defined/composite geometry retaining design-check metadata. | Agreed |
| B15 | An arc is stored as `arc_point: [x, y, z]`, any point on the arc strictly between I and J; collinear points are an error. | Agreed |
| B16 | Arc segmentation has exactly one of `segments`, `max_length` (m) or `max_angle` (degrees); default `max_angle` 10°; ignored with a warning on a straight Beam. | Agreed |
| B17 | Element type values: `beam`, `beam_no_shear`, `bar`, `strut`, `tie`. | Agreed |
| B18 | Beam Property has a required `section_i` and an optional `section_j`; missing or equal means prismatic. | Agreed |
| B19 | Offsets are stored as `offset_i` and `offset_j`, each `[dy, dz]` in m, default `[0, 0]`. | Agreed |
| B20 | Simple releases are stored as `releases_i` and `releases_j`, objects with local DOF keys `x` … `zz` and values `connected` or `released`; a missing key means connected. *Refined by B24.* | Agreed |
| B21 | Releases on `bar`, `strut` and `tie` are ignored with a warning. | Agreed |
| B22 | Releasing `x` or `xx` at both ends of a Beam is reported as a mechanism with a warning. | Agreed |
| B23 | The Beam axis passes through the Section origin; the centroid may differ from it. A replaced Section in a Structural State therefore keeps its position. | Agreed |
| B24 | A release value per DOF is `connected`, `released` or a DOF Behaviour as for Springs (K4, K10): a spring or nonlinear hinge between Node and member end, deformation member end minus Node in Beam axes. The Analysis Model generates a zero-length `spring2` with `dofs` and `source` to the Beam. Refines B11 and B20. | Agreed |
| B25 | The local axes of B7 in formulas: y = (Z × x)/‖Z × x‖; for ‖Z × x‖ < 1e-6 (vertical) y = +Y; z = x × y. A beam along +X has y = +Y, z = +Z; a column with x = +Z has y = +Y, z = −X. Same as GSA. *Refines B7.* | Agreed |
| B26 | Beam Loads act on the member axis: the line between the member ends, node + offset [B10]. A program that applies them on the node line needs an extra moment. For self-weight see B33. *Refines B10.* | Agreed |
| B27 | Offsets, the Section centroid and shear centre, and `beam_force` with `element_local` are in the local y and z after the Section `rotation`, as in GSA. *Refines B10 and P5.* (Issue #38.) | Agreed |
| B28 | Element type `cable`: an elastic catenary between I and J with E·A, tension-only, sag under its own weight, no releases or offsets, one analysis element. Linear calculations use a straight bar with the Ernst modulus at the mean tension T0 of the reference state (cable alone between the Node positions under its own weight), in tension and compression, without T0 as a load; with an `initial_case`, the tangent of the catenary. Nonlinear calculations use the exact catenary with L0 from λ = 0, whatever `geometric` is. Loads: self-weight, uniform Beam Line Loads, `dt` and `ex` as a change of L0, `n` of a Beam Initial Force Load in linear calculations only. (Issue #37.) | Agreed |
| B29 | A cable Beam has an optional `cable` with exactly one of `unstressed_length` (m) or `pretension` (N, mean of the tensions at I and J in the reference state); without it L0 is the chord length. The cable is a Beam, not a separate object type. (Issue #37.) | Agreed |
| B33 | The self-weight of a Beam acts on its centroid line: the member axis moved by the centroid of the Section, of the parts that are active in the State. *Changes B26, which had it on the member axis; refines B23.* | Agreed |

## 7. Materials and libraries

| # | Decision | Status |
|---|----------|--------|
| M1 | Material sections: General, Properties, Strength, Additional Properties. | Agreed |
| M2 | Linear elastic is default; nonlinear behaviour optional. | Agreed |
| M3 | Density stored; self-weight derived as γ = ρ·g from project gravity; self-weight not stored separately. | Agreed |
| M4 | Damping belongs to analysis, not Material. Design codes are not part of the base Material. | Agreed |
| M5 | All library items (Materials, Sections, Properties, etc.) are copied into the project on import as standalone objects with provenance metadata (library, version, item ID); never live-linked. | Agreed |
| M6 | Library provenance is stored as `provenance` with required `library`, `version` and `item_id`. | Agreed |
| M7 | The four Material parts are nested objects `general`, `properties`, `strength` and `additional`. | Agreed |
| M8 | Material categories: `concrete`, `steel`, `reinforcement`, `prestressing_steel`, `cable`, `timber`, `aluminium`, `masonry`, `glass`, `frp`, `other`. | Agreed |
| M9 | The core Material is isotropic; `shear_modulus` is optional and defaults to E / (2(1 + ν)). Orthotropic and anisotropic materials use an extension. *Refined by M17: orthotropic materials are in the core.* | Agreed |
| M10 | `strength` holds characteristic values in Pa under fixed names (`f_y`, `f_u`, `f_p01`, `f_ck`, `f_ctm`, `f_m`) plus optional extra keys; code-specific values go in an extension. | Agreed |
| M11 | Section properties are about centroidal axes parallel to the Section y and z axes, with `i_yz`; not about principal axes. | Agreed |
| M12 | A Section without shear areas has no shear deformation; an `explicit` or `library` Section without them that a Beam of element type `beam` uses gives one warning per Section. | Agreed |
| M13 | Parametric shapes: `rectangle`, `circle`, `circular_hollow`, `rectangular_hollow`, `i_section`, `i_section_asymmetric`, `t_section`, `channel`, `angle`. | Agreed |
| M14 | Geometry Sections have `parts` (outline, holes, optional material) and optional `bars` (position, area, material). A bar outside every part gives a warning. | Agreed |
| M15 | Parts and bars of a geometry Section may have `active_from` (a Structural State); they are active in that State and its descendants. The Section describes the final composition. Complements T3. | Agreed |
| M16 | The holes of a geometry Section part may run in either direction; only the outline is counterclockwise. Readers normalize the direction where they need it. | Agreed |
| M17 | A Material may be orthotropic: `properties.orthotropic` with `e_1`–`e_3`, `nu_12`, `nu_13`, `nu_23`, `g_12`–`g_23` and optional `alpha_1`–`alpha_3`, in place of the isotropic constants; `density` stays; the compliance must be positive definite. Material axes: Beam local axes; Shell local x rotated by `material_angle` on the Shell; Solid `material_axes` or global. Refines M9 and V4. | Agreed |
| M18 | A Section may have `modifiers`: per key of Section Properties (`area`, `i_y`, `i_z`, `i_yz`, `i_t`, `i_w`, `shear_area_y`, `shear_area_z`) either `{ "factor": f }` (multiplies) or `{ "value": v }` (replaces). They act on the given or computed value, for every `definition`; the shape stays. Stored `properties` are the values before modifiers. | Agreed |
| M19 | `rectangular_hollow` has `t_w` (the two webs, parallel to z) and `t_f` (the two flanges, parallel to y), both required, in place of `t`. *Refines M13. Breaking: `t` is renamed.* | Agreed |
| M20 | `t_section` has its flange at +z (top); the new kind `t_section_inverted` has it at −z, with the same dimensions. *Refines M13.* | Agreed |
| M21 | A geometry Section may have `lines`: centre-line segments with a thickness, optional `material` and `active_from`. They are thin-walled: A, centroid and I are the sum over the segments (L·t), so overlaps at joints count twice; J follows from the open branches (Σ L·t³/3) and the closed cells (Bredt) of the line network. `lines` may be combined with `parts`. *Refines M14.* | Agreed |
| M22 | Section `modifiers` change the stiffness only; self-weight and mass follow from the unmodified area. *Refines M18.* (Issue #39.) | Agreed |
| M26 | `rectangular_hollow` may have `r_i`, the inner corner radius; without it the inner radius is `r` less the wall thickness (the mean of `t_w` and `t_f`), not less than 0. *Refines M13 and M19.* Text in [`proposals/2026-12-inner-corner-radius.md`](proposals/2026-12-inner-corner-radius.md). | Agreed |
| M27 | A parametric or geometry Section may have `reinforcement`: the reinforcing steel as a drawing gives it (`material`, `cover`, `layers` with `side`, `diameter`, `count` or `spacing` and optional `axis_distance`, `stirrups`, `row_gap`), with rules that place the bars the same for every reader. It is for design checks and drawing and does not change the Section Properties; steel in the stiffness stays `bars` [M14]. Reinforcement of Shells is H16. | Agreed |

## 8. Mass

| # | Decision | Status |
|---|----------|--------|
| S1 | Translational mass only; no rotational mass or mass moment of inertia. | Agreed |
| S2 | Mass is concentrated at a Node or uniform over a Beam; Beam Mass stores total mass, not mass per length. | Agreed |
| S3 | Mass object: UUID, number, optional name, value, target Node/Beam. *Refined by O12: Mass has no Group.* | Agreed |
| S4 | Mass may be generated during Analysis Model generation from self-weight or Loadcases with factors; generated mass is not duplicated as explicit mass. | Agreed |
| S5 | A Mass has exactly one target: `node` or `beam`. | Agreed |

## 9. Springs and Ground Springs

| # | Decision | Status |
|---|----------|--------|
| K1 | Ground Spring connects one Node to ground and references a Ground Spring Property; orientation belongs to the instance. *Refined by N10: also a line or a face.* | Agreed |
| K2 | Spring connects Nodes I/J with finite stiffness and references a Spring Property; local axes follow the Beam rule; orientation belongs to the instance. | Agreed |
| K3 | (Ground) Spring Properties define six DOFs; no coupled cross terms. | Agreed |
| K4 | Per-DOF behaviour type: Free; Fixed; Linear (k); Compression-only (k); Tension-only (k); Gap (k, gap + and −); Lockup (k, free travel + and −); Elastic-plastic (k, yield force + and −); Curve. | Agreed |
| K5 | Curve references a reusable **Spring Curve**: piecewise-linear table of (displacement, force) or (rotation, moment), strictly increasing x, passing through (0, 0), covering negative and positive range, with an explicit out-of-range rule (hold or extrapolate). Unloading follows the same curve. | Agreed |
| K6 | Sign convention: Spring deformation = u_J − u_I in local axes (positive = elongation); Ground Spring deformation = node displacement along the local axis. | Agreed |
| K7 | Friction and hysteresis are outside the base format. | Agreed |
| K8 | Orientation is stored as `local_x` and `local_xy` (global vectors); without it, a Ground Spring uses the global axes. | Agreed |
| K9 | A Spring between Nodes at different positions uses the Beam rule plus an optional `rotation` (degrees) about local x; a Spring with coincident Nodes uses the global axes or an `orientation`. `rotation` and `orientation` never apply together. | Agreed |
| K10 | Spring and Ground Spring Properties have one key per local DOF (`x` … `zz`, missing means free); each DOF is an object with `behaviour` and fixed parameter names (`k`, `gap_pos`/`gap_neg`, `travel_pos`/`travel_neg`, `yield_pos`/`yield_neg`, `curve`). | Agreed |
| K11 | Gap, travel and yield parameters are magnitudes (≥ 0); the sign follows from the name. | Agreed |
| K12 | Compression is negative deformation: `compression_only` acts when the deformation is negative, `tension_only` when it is positive. | Agreed |
| K13 | A Spring Curve has a required `kind`: `force_displacement` or `moment_rotation`; using it on the wrong kind of DOF is an error. | Agreed |
| K14 | The `lockup` behaviour (and `travel_pos`/`travel_neg`) is removed: it had the same relation as `gap`, which now covers a free travel too. `lockup` is invalid; a reader may read it as `gap`, with a warning. Speed-dependent lock-up belongs in an extension. *Replaces Lockup in K4 and K10.* (Issue #43.) | Agreed |
| K15 | By default `elastic_plastic` and `curve` have no history: unloading follows the same line, also over steps, stages and `initial_case`. `elastic_plastic` has an optional `history` (default false): elastic–perfectly plastic with a plastic deformation that remains after unloading with k and is carried over load steps, stages and `initial_case`. *Refines K4, K5 and R32.* (Issue #44.) | Agreed |

## 10. Constraints

| # | Decision | Status |
|---|----------|--------|
| C1 | Constraints are kinematic couplings: Point-to-Point, Line-to-Line, Line-to-Point. Source/master order matters. *Refined by C8: Line-to-Point is renamed Point-to-Line, with the Node as source.* | Agreed |
| C2 | Each Constraint stores its own six DOF switches and Global/Local coordinate system; no Constraint Property object. | Agreed |
| C3 | Coupling type per Constraint: **Rigid** (with lever arm) or **Equal** (selected DOFs equal, no lever arm). | Agreed |
| C4 | Local axes: Point-to-Point from vector A→B with the Beam rule (coincident nodes: Global only); Line constraints use the axes of the source Line. *Refined by C8: Point-to-Line uses the target Line.* | Agreed |
| C5 | A Line is a Beam (with or without Beam Property) or a Shell edge (Shell + edge number). | Agreed |
| C6 | Line-to-Line mapping is proportional: a target node at relative position t along the target Line couples to the source point at the same t. Lines of different length are allowed. t = 0 is at the start of each Line. | Agreed |
| C7 | Releases act between element end and Node; Constraints act on Nodes; they do not conflict. Invalid (reported): the same target DOF is slave in two Constraints; a constrained target DOF also has a Simple Support on that DOF. | Agreed |
| C8 | The Line-to-Point topology is renamed Point-to-Line (`point_to_line`): the source is a Node (master) and the target is a Line. Every node on the target Line couples to the Node; no projection. Local axes come from the target Line. Refines C1 and C4. | Agreed |
| C9 | Line-to-Line has an optional `node_matching`: `none`, `source_from_target` (default), `target_from_source` or `both`. It controls which nodes the Analysis Model generator adds so that coupled nodes lie opposite each other. The Structural Model is not changed. | Agreed |
| C10 | Each Constraint has exactly one source and one target. A Point is `{node}`; a Line is `{beam}` or `{shell, edge}`. | Agreed |
| C11 | `dofs` is an object with one key per DOF (`x`, `y`, `z`, `xx`, `yy`, `zz`) and the value `coupled` or `free`. A missing key means free; at least one DOF must be coupled. *Refined by C12: a DOF may also have a DOF Behaviour.* | Agreed |
| C12 | With `coupling` `equal`, a Constraint DOF may have a DOF Behaviour: a spring between source and target, per m of target Line for a Line target. Not with `rigid`, and not with `node_matching` `none`. The Analysis Model generates one `spring2` per node pair with `dofs`, `factor` and `source`. The axes of a Shell edge are x along the edge, z the Shell z, y = z × x. A line hinge between plates is two Shell edges with a Line-to-Line Constraint. | Agreed |
| C13 | A Line-to-Line Constraint has optional `reverse_target` (default false): source t maps to target 1 − t, for neighbouring Shells whose edges run in opposite directions. | Agreed |

## 11. Loads and Loadcases

| # | Decision | Status |
|---|----------|--------|
| L1 | Loads reference a Loadcase directly; Load Groups are not used. | Agreed |
| L2 | Node Load: FX, FY, FZ, MX, MY, MZ; Global or Local; multiple per Node and Loadcase allowed. *Refined by L16: global only.* | Agreed |
| L3 | Beam loads: Line (start/end from Node I, linear interpolation), Point (six components), Thermal (ΔT, ΔT-y, ΔT-z). | Agreed |
| L4 | Shell loads (exactly three): Face, Edge, Thermal (ΔT, ΔT-x, ΔT-y, ΔT-z). | Agreed |
| L5 | Solid loads (exactly five): Body, Surface, Edge, Thermal, Strain. Buoyancy and Rotary excluded from core. | Agreed |
| L6 | Shell corner order is counter-clockwise seen from local +z; corner values follow that order. Triangle: linear; quadrilateral: bilinear (isoparametric). *Refined by L10: corner values only for 3 or 4 corners; otherwise a linear field.* | Agreed |
| L7 | Edge k runs from corner k to corner k+1 (last edge back to corner 1); start value and positions are measured from corner k. | Agreed |
| L8 | Global face loads act on the true area (default) or the projected area. | Agreed |
| L9 | Solids: the specification fixes face and edge numbering per shape (tetrahedron, wedge, hexahedron), with the same rules. *Refined by V2: faces are numbered in the order of the Solid's face list.* | Agreed |
| L10 | A varying face load uses corner values only on a Shell outline or Solid face with 3 or 4 corners (L6). Any Shell or face may instead use a linear field with values at three global points, as the Shell `thickness_field` (H7). | Agreed |
| L11 | Self-weight is switched on per Loadcase with `self_weight_factor` (default 0); it acts on all active elements in the direction of the project gravity. | Agreed |
| L12 | An optional `self_weight_state` on the Loadcase restricts the self-weight to what becomes active in that Structural State: added elements and Section parts and bars with that `active_from`. Wet concrete without stiffness is an ordinary load. | Agreed |
| L13 | A Loadcase has a required `category`: `permanent`, `prestress`, `variable`, `accidental` or `seismic`. Finer kinds and code factors belong in a code extension. | Agreed |
| L14 | Positions along a Beam or an edge are `relative` (0–1, default) or `absolute` (m), chosen per Load. | Agreed |
| L15 | Temperature `dt` is uniform in K; `dt_x`, `dt_y` and `dt_z` are gradients in K/m along the axes, for Beams, Shells and Solids. | Agreed |
| L16 | A Node Load is global only, because a Node has no local axes (N1). *Refines L2.* | Agreed |
| L17 | Load components are stored as an object with one key per component (`fx` … `mz`, `dt` …, `ex` …); a missing key means 0. | Agreed |
| L18 | A Beam Line Load may contain distributed moments `mx`, `my` and `mz` in N·m/m. | Agreed |
| L19 | A global Beam Line Load acts on the true length (default) or the projected length, as L8 for face loads. | Agreed |
| L20 | The `mass_factor` of a Shell or Solid Property applies to the mass only, not to the self-weight. | Agreed |
| L21 | A Support Displacement Load moves the ground: on a Node with a Simple Support (global, only on fixed DOFs, otherwise error) or on a Ground Spring (its local axes, along its whole line or face). Components `ux` … `rz`. | Agreed |
| L22 | A Beam Strain Load imposes `ex` (axial strain, + elongation), `ky` and `kz` (curvatures in 1/m) in local axes, uniform over the Beam or a part (L14). | Agreed |
| L23 | A Beam Initial Force Load gives an initial internal force `n`, `my`, `mz` in local axes with the Beam result signs; it acts as the opposite imposed strain. | Agreed |
| L24 | A Beam Thermal Load may carry a non-linear temperature profile `profile_z` and/or `profile_y`: points (coordinate in m from the Section origin, ΔT in K), linear between points, 0 outside, added to `dt`, `dt_y`, `dt_z` (for example EN 1991-1-5 Fig. 6.2). The solver splits it into the E-weighted plane fit `ex`, `ky`, `kz`, acting as a Beam Strain Load, and the self-equilibrating stress σE = E·(e − α·T), which is added to the `beam_section` stresses. Requires a Section with a known shape; E and α per active part. A program without profile input uses the equivalent linear part and warns that σE is lost. | Agreed |
| L25 | A Shell Thermal Load may carry a `profile` through the thickness, with z from the middle surface of the plate; points outside the thickness are ignored. It splits into an equivalent `dt` and `dt_z` and a self-equilibrating in-plane stress, which is added to the `shell_stress` layers, as L24. | Agreed |
| L26 | Loadcase `category` may be `unknown`, for imports from programs without categories (such as GSA `UNDEF`). *Refines L13.* | Agreed |
| L27 | `dt` of a Solid Thermal Load is the temperature change at the centroid of the whole Solid, and the field is linear over the Solid. An analysis Load on one element has the value at the centroid of that element. *Refines L15.* (Issue #50.) | Agreed |

## 12. Free Loads and Load Plane

| # | Decision | Status |
|---|----------|--------|
| F1 | Free Loads are Global spatial loads projected onto elements during Analysis Model generation; each references a Load Plane and a Loadcase. | Agreed |
| F2 | Free Point Load carries forces only (FX, FY, FZ); moments deferred to a possible extension. | Agreed |
| F3 | Free Line, Area and Temperature Loads as defined in the baseline. | Agreed |
| F4 | Load Plane: three-point plane, projection direction and depth, Group selection, independent Beam/Shell/Solid Boolean filters, distribution method (Single, Two-way, Multi-way) and angle in degrees. Not duplicated in Free Loads. *Refined by F11 and F12.* | Agreed |
| F5 | Load Plane x-axis = p1→p2; normal = (p2−p1)×(p3−p1). The distribution angle is positive right-handed about the normal and applies only to Single (one-way). | Agreed |
| F6 | Conservation is normative: distributed loads must match the resultant force and moment of the Free Load. The algorithm is not fixed by the specification but is named in the Analysis Model generation settings. | Agreed |
| F7 | On Shells and Solids the load is applied directly to the face hit along the projection direction (no spanning). Spanning applies to Beams only. | Agreed |
| F8 | Load that lands on no eligible element is reported with the lost share, never silently dropped. | Agreed |
| F9 | Free Temperature Load: the linear field is evaluated at each analysis element centroid and applied as uniform ΔT; no gradients derived. | Agreed |
| F10 | Validation: the three Load Plane points must not be collinear (tolerance 1e-6); polygons are closed, non-self-intersecting and projected onto the plane. | Agreed |
| F11 | Load Plane `projection` is `positive`, `negative` or `both` (default), up to `depth` in m along the normal on each searched side. | Agreed |
| F12 | A Load Plane selects elements with an optional reference to a List (O8); without it all elements are eligible. *Replaces the Group selection of F4.* | Agreed |
| F13 | A Free Line Load is a polyline: at least two points, each with its own values, linear between points. *Refines F3.* | Agreed |
| F14 | A Free Area Load is `uniform` or a linear `field` with values at three points, as L10. *Refines F3.* | Agreed |
| F15 | The Load Plane filters `beams`, `shells` and `solids` are `true` by default. | Agreed |
| F16 | The Grid Plane is renamed Load Plane: object type `LoadPlane`, array `load_planes`, reference key `load_plane`. Applies to all earlier F decisions. | Agreed |

## 13. Structural State

| # | Decision | Status |
|---|----------|--------|
| T1 | Structural State represents cumulative deltas to the base Structural Model and lives in the Structural Model domain. The base model is implicit State 0. | Agreed |
| T2 | A State has an optional single parent, forming a tree (sequential stages and parallel variants). Its content is the ancestors' deltas plus its own; the youngest wins on conflict. | Agreed |
| T3 | Base delta types: Add (object exists from this State), Remove, Replace reference (Property, Material or Section), Change support (Simple Support DOFs). *Refined by T7 and T10.* | Agreed |
| T4 | Moving Nodes is not a base delta (possible future extension). Stress history (lock-in, creep between stages) belongs to the analysis type, not the State. | Agreed |
| T5 | Invalid (reported): a delta on an object that does not exist in that State; conflicting deltas within one State. | Agreed |
| T6 | A State is stored as `StructuralState` with an optional `parent` and an array `deltas`. Each Delta has `kind` (`add`, `remove`, `replace`, `change_support`) and `object`; `replace` adds `field` and `value`, `change_support` adds `support`. | Agreed |
| T7 | `add` and `remove` act on elements only (Beam, Shell, Solid, Spring, Ground Spring, Constraint). Nodes are never added or removed. *Refines T3.* | Agreed |
| T8 | A Node is active in a State when at least one active element in that State uses it. An inactive Node is ignored with its Simple Support, Node Loads and Mass. | Agreed |
| T9 | A Load or Mass on an object that does not exist or is not active in the State is skipped with an `info`, not a `warning`. | Agreed |
| T10 | `replace` is allowed only on reference fields: Beam `beam_property`, Shell `shell_property`, Solid `solid_property`, Spring `spring_property`, Ground Spring `ground_spring_property`, Beam Property `material`, `section_i`, `section_j`, Shell and Solid Property `material`. The new value has the same type as the old. *Refines T3.* | Agreed |
| T11 | Without a Structural Model, a Structural State may have deltas on analysis objects: `add` and `remove` on analysis elements and couplings, `replace` with `field` `property` on an analysis element, and `change_support` on an analysis node. All analysis objects of a State and its ancestors belong to one Analysis Model; a Task on another Analysis Model may not use it. Deltas on Structural Model elements or Nodes and on analysis objects are not mixed in one package. *Refines T1, T3, T7, T10 and AM1.* | Agreed |
| T12 | Delta `change_cable` on a cable Beam (or a `beam2` cable element) with `cable`: a Cable object or `length_change` (m, added to the L0 of the parent State). A `pretension` uses the reference state, not a target force in the structure; tuning to a target force is done by the application. (Issue #37.) | Agreed |

## 14. Calculations: Tasks, Cases, Combinations

| # | Decision | Status |
|---|----------|--------|
| R1 | Analysis Task references exactly one Analysis Model, one Structural State, one Analysis Type and one settings set; may run multiple calculations with target Cases. | Agreed |
| R2 | Rerun overwrites its target Case; changed inputs (including changed Group or List content) mark results stale; deleting a Task does not delete Cases. | Agreed |
| R3 | Case stores the calculation snapshot and provenance. | Agreed |
| R4 | Combinations reference Analysis Cases, not Loadcases; support factors, addition, alternatives, ranges and nesting. | Agreed |
| R5 | Envelopes are extrema, not sums; strict compatibility; no silent exclusions; governing location and configuration stored. *Compatibility relaxed by R17.* | Agreed |
| R6 | Sub-result indexing (e.g. A5_1 for modes); one-result Cases have no suffix. | Agreed |
| R7 | Base Analysis Types: Linear static; Nonlinear static (geometric y/n, material y/n, load steps, convergence criterion); Modal (number of modes, mass source); Linear buckling (number of modes, reference load); Staged (sequence of Structural States, linear or nonlinear per stage). | Agreed |
| R8 | Dynamics (time history, response spectrum, harmonic) and creep/shrinkage are planned for later versions. Solver-specific settings only in namespaced extensions. *Refined by R26 and R27: response spectrum and creep and shrinkage are now in the core.* | Agreed |
| R9 | Design Checks are separate from Analysis Tasks. A Design Check object in Calculations references Cases, Combinations or Envelopes, target objects (via a List) and a namespaced code extension (e.g. `eurocode`). All code content lives in extensions. Full model in a later version. | Agreed |
| R10 | An Analysis Case is its own object with `loads`: an array of `{loadcase, factor}`. The loads are applied together in one calculation. | Agreed |
| R11 | The Analysis Type and its settings are embedded in the Task as `analysis_type` with a `kind` and the settings of that kind. | Agreed |
| R12 | A staged Task has `stages`: each with a `state`, a `case` with the loads added in that stage, and linear or nonlinear. Each State is a descendant of the previous one; the States follow one branch of the tree. *Refines R1 and R7.* | Agreed |
| R13 | The results of a stage are cumulative: the total state after that stage. | Agreed |
| R14 | A Task may have an `initial_case`: its Cases start from the state at the end of that Case, for example traffic after the last stage. Without it, the Task starts unloaded. | Agreed |
| R15 | A Combination is a tree of terms: a Case or a nested Combination with a fixed factor or a range `[min, max]`, `either` (exactly one of the terms) and `all` (a group). With a range or `either`, it gives a maximum and a minimum with the governing choice; otherwise a plain sum. *Refines R4.* | Agreed |
| R16 | An Envelope is its own object with `members`: Cases, Combinations or other Envelopes. | Agreed |
| R17 | Combinations and Envelopes may combine Cases calculated on different Analysis Models, with a `warning`. Results are matched per Analysis Model entity by UUID; an entity missing in a member is reported, never skipped silently. *Refines R5.* | Agreed |
| R18 | A Scaled Modes object takes modes of a buckling or modal Case, each with its own amplitude in m (the largest translational displacement after scaling), positive and negative by default, and gives the extremes over them with the governing mode and sign. It is a term in Combinations and a member of Envelopes. | Agreed |
| R19 | An Analysis Case has a `status` (`not_run`, `current`, `stale`) and a `snapshot`: Task, Analysis Model, Structural State, a copy of the Analysis Type, an input checksum, the application and its version, and the run time. | Agreed |
| R20 | An initial Case uses the same Analysis Model as the Task, and the State of the Task is the State of the initial Case or a descendant of it. | Agreed |
| R21 | Nonlinear convergence is an object with `criterion` (`force`, `displacement` or `energy`) and a relative `tolerance`. | Agreed |
| R22 | A staged Task carries the nonlinear settings (`geometric`, `material`, `load_steps`, `convergence`) for its nonlinear stages. | Agreed |
| R23 | Modal `mass_source` is `model` only for now: the Mass of the Analysis Model, explicit and generated (S4). | Agreed |
| R24 | A Case with sub-results is not a Combination term; mode shapes enter through Scaled Modes (R18). | Agreed |
| R25 | An Envelope member that is a Case with sub-results includes all sub-results. | Agreed |
| R26 | Analysis type `response_spectrum`: refers to a modal Case; per global direction a spectrum as points (period, acceleration) with a factor; modal combination `cqc` (with damping), `srss` or `abs`; directional combination `srss` or `rule_100_30`. One Case per Task. Results are unsigned peaks; in a Combination the Case counts as plus or minus. Time history and harmonic stay planned. | Agreed |
| R27 | Creep and shrinkage: a stage has an optional `time` in days from the start; the staged type has `time_dependent`, which requires a non-decreasing `time` on every stage. Element age follows from the stage that adds it. Creep, shrinkage and relaxation parameters of a Material are in a code extension. | Agreed |
| R28 | Imperfections are objects in Calculations (`Imperfection`, own number sequence). A Task lists the ones it uses in `imperfections`; their offsets are added to the analysis node positions for every Case of the Task, without changing the stored geometry. Displacements are measured from the imperfect geometry. Not for `response_spectrum`. A Task with an initial Case has the same Imperfections as that Case. The Case snapshot copies the list. | Agreed |
| R29 | Imperfection kinds: `sway` (global direction, inclination φ in rad, linear with height along minus gravity from a base level), `bow` (Beams through a List, local axis y or z, e0 in m or as e0/L, sine or parabola, zero at the Beam ends), `shape` (translations of a Case, mostly a buckling mode with its sub-index, scaled to a largest offset in m, with a sign) and `offsets` (explicit offsets per analysis node). Equivalent forces are ordinary Loads. | Agreed |
| R30 | A `bow` may instead of a List of Beams take `elements`: a chain of `beam2` analysis elements in order with their `analysis_model`, as one member, for an Analysis Model without Structural Model. L is the chain length and the axis that of the element at each node. | Agreed |
| R31 | Nonlinear static has an optional `path_following`: `method` `load` (default, λ in `load_steps` steps to 1), `displacement` (control `node` and global `dof`, signed `target`) or `arc_length` (first step λ = 1/`load_steps`, `max_steps`); the path stops when λ first reaches 1. The arc-length variant is solver-specific (extension). Staged nonlinear stages use load control. (Issue #45.) | Agreed |
| R32 | Spring DOF behaviours other than `free`, `fixed` and `linear` are iterated per Case in every static calculation, also `linear_static` and linear stages (piecewise relation on the total deformation, no history, `elastic_plastic` on its loading branch), as RFEM and GSA. `linear_static` then equals `nonlinear_static` with `geometric` and `material` false and one step. Superposition does not hold for such a Case: loads that act together are one Case; a Combination of it gives a `warning`. `material` does not switch spring behaviour. (Issue #46.) | Agreed |
| R33 | In `modal` (and so `response_spectrum`) a nonlinear spring DOF acts with its tangent stiffness at the end of the `initial_case`, or else at zero deformation, where a kink at zero takes the larger slope. In `linear_buckling` it acts with its tangent stiffness under the Case loads calculated as R32. (Issue #46.) | Agreed |

## 15. Results

| # | Decision | Status |
|---|----------|--------|
| P1 | All computational result values are stored in external result datasets, regardless of size (`docs/principles.md` §12). | Agreed |
| P2 | Per result dataset OSMF stores: Case (with sub-index), quantity and components (fixed list), units (SI), coordinate system (Global, element local or node local), location type, references to Analysis Model UUIDs (never solver numbers), external file reference, checksum and provenance. | Agreed |
| P3 | Location types: node; element node; element centroid; relative positions along a Beam (0–1); user evaluation point (location ID). | Agreed |
| P4 | Unaveraged element-node values are stored; nodal averaging is postprocessing. | Agreed |
| P5 | Beam: N, Vy, Vz, Mt, My, Mz in local axes at relative positions; forces act on the cut face with outward normal +x and are positive in the positive local directions (N > 0 = tension). Node: ux, uy, uz, rx, ry, rz and reactions Rx, Ry, Rz, Mx, My, Mz, always global; reactions are the sum of Simple Support and Ground Springs at the node. Spring and Ground Spring: forces Fx…Mz and deformations in local axes, using the spring sign convention (K6). Warping bimoment via extension. | Agreed |
| P5a | Beam section results: σx, εx and plastic strain εpl per section point at each position along the Beam. Section point coordinates (y, z) in section axes are stored in the result metadata, so solvers may use their own point or fibre layout. Mandatory for Nonlinear static with material nonlinearity; optional otherwise. | Agreed |
| P6 | Shell: Nx, Ny, Nxy, Mx, My, Mxy, Qx, Qy (local axes); stresses σx, σy, τxy, σ1, σ2, Von Mises at layers through the thickness: at least top (+z), middle and bottom; any number of layers allowed, with layer positions stored in the result metadata. | Agreed |
| P7 | Solid: σx, σy, σz, τxy, τyz, τzx; σ1–σ3; Von Mises; τmax; strains εx, εy, εz, γxy, γyz, γzx. Plastic strain, energy and damage via extension. | Agreed |
| P8 | The description of results is stored only in the `.smr` file, as attributes per dataset; the manifest records which Case is in which file (G4a). The JSON holds no result objects. | Agreed |
| P9 | Result quantities and components have short names: `node_displacement` (`ux`…`rz`), `node_reaction` (`fx`…`mz`), `beam_force` (`n vy vz mt my mz`), `beam_section` (`sx ex epl`), `spring_force`, `spring_deformation` (`dx`…`rz`), `shell_force` (`nx ny nxy mx my mxy qx qy`), `shell_stress` (`sx sy txy s1 s2 von_mises`), `solid_stress` (`sx`…`tzx s1 s2 s3 von_mises tmax`), `solid_strain` (`ex`…`gzx`). | Agreed |
| P10 | Extremes store, for the maximum and minimum of each component, all components of the governing situation, with the situation in a `configurations` table. A Combination without choices is stored as a Case. *Refines G4.* *Refined by P15, P16.* | Agreed |
| P11 | An entity without a value in a result dataset has NaN and is reported with a `warning`. | Agreed |
| P12 | Shell layer positions are relative through the thickness: −1 at the bottom face, +1 at the top face. | Agreed |
| P13 | The `configurations` table of an extreme is a one-dimensional array of JSON text; each row describes one governing situation (Case and sub-index, or the factors and mode choices of a Combination). | Agreed |
| P14 | Result datasets are float32 by default; a writer may use float64 per dataset and readers accept both. Every dataset is chunked with the shuffle filter and gzip. `governing` is a 32-bit integer. *Refines G4.* | Agreed |
| P15 | A plain Combination (no ranges, `either`, Scaled Modes or response spectrum Case) is never stored in a `.smr`; a reader computes it by superposition of the Case results. *Replaces the second sentence of P10.* | Agreed |
| P16 | Envelopes, Combinations with choices and Scaled Modes store only the maximum and minimum and `governing`, no accompanying values; a reader finds those from the governing situation in the Case results, also across quantities. *Refines P10.* | Agreed |
| P17 | In a Case, `beam_section` and `beam_force` have the same Beam positions. | Agreed |
| P18 | `shell_stress` is not stored in a Case where it follows from `shell_force` for every shell element: no response spectrum, no material nonlinearity, no Plate Stiffness and no thermal profile. A reader computes σ = n/t + 6ζm/t² at layer ζ. `shell_force` is about the middle surface of the plate after alignment and offset; a positive `mx` gives tension at +z. | Agreed |
| P19 | A quantity group may have `entity_index`: one 32-bit integer per row of `values`, the 0-based position of its entity in the entity list. Without it, row k is entity k. An entity without a row has no value for that quantity in that Case, without a finding; NaN keeps the meaning of P11. | Agreed |
| P20 | `node_reaction` is the force and moment that the supports exert on the structure, in global axes. | Agreed |
| P21 | In a Case with geometric nonlinearity, element results are in the deformed element axes, with `coordinate_system` = `element_deformed`: local x along the deformed chord, y and z turned with the element as the program computes them (the rotation is not fixed). `element_local` (stored axes) stays allowed and says so. | Agreed |
| P22 | A sub-result group of a `linear_buckling` Case has the attribute `load_factor` (critical load factor on the Case `loads`); one of a `modal` Case has `frequency` (Hz). Both required. | Agreed |
| P23 | An attribute in a `.smr` that the spec does not list is kept and ignored by a reader, and reported with a `warning`. | Agreed |
| P24 | Note to P18: a program may recover stresses in its own way, for example GSA with a membrane shear stress that is constant per element. A reader that computes `shell_stress` from `shell_force` can then differ locally from the program output; `shell_force` is leading. | Agreed |
| P25 | Result quantity `coupling_force` (`fx fy fz mx my mz`, global axes, location `node` on the `target_node` of an AnalysisCoupling): the force and moment that the coupling exerts on the target node. Entities are the couplings. | Agreed |
| P26 | A static Case group has `completion` (`complete`, `limit_point`, `incomplete`, `not_converged`), required for `nonlinear_static` and for linear Cases with nonlinear springs; `nonlinear_static` also has `load_factor` (λ of the stored results) and `max_load_factor` (required with `limit_point`). When λ = 1 is not reached, the last converged step is stored. With a control DOF, an optional `path` dataset (λ, control displacement) per step. Missing attributes: a reader takes `complete` and 1, with a `warning`. (Issue #45.) | Agreed |
| P27 | Optional Case attribute `springs_nonlinear` (0 or 1): 1 when a nonlinear spring DOF does not act with its k in the result, so superposition does not hold. (Issue #46.) | Agreed |
| P28 | The root attributes of a `.smr` are `format_version`, `project`, `file`, `generator` and `created`. An entity list is one dataset `entities/<UUID>` of fixed-length 36-byte NUL-padded text; its order is the writer's and is always read through `entity_index`. *Refines G4 and P2.* (Issue #41.) | Agreed |
| P29 | Optional result quantity `cable_geometry` (`sag length`, location `element`) for cable elements: largest distance between the cable and its chord, and stretched length, in m. (Issue #37.) | Agreed |
| P34 | Derived stresses (`s1`, `s2`, `s3`, `von_mises`, `tmax`) of Combinations, Envelopes and stages follow from the summed components of one situation and are never added; their extremes are those over the situations; no value (NaN) where the components do not occur together. *Refines P15.* (Issue #68.) | Agreed |
| P35 | Result quantity `beam_corner_stress` (`c1 c2 c3 c4`): the elastic normal stress from `n`, `my` and `mz` in the four corners of the rectangle around the Section (−y −z, +y −z, −y +z, +y +z). Not stored in a Case, where it follows from `beam_force`; stored for extremes, where it does not. A `traffic` Task may ask for it. | Agreed |
| P36 | The extremes at one place of a Beam have the fixed numbers 1 to 20: the components `n vy vz mt my mz c1 c2 c3 c4`, each its maximum and then its minimum. A number keeps its meaning when others are left out. | Agreed |
| P37 | The envelopes of connected members are a JSON file, an External File of kind `connection_envelopes`: per member the 20 extremes of P36 and the situation that governs each, and per situation its Cases with factors and the forces in all members. *Refines P16 for this file.* | Agreed |

## 16. Files, serialization and versioning

| # | Decision | Status |
|---|----------|--------|
| G1 | Project package: ZIP with extension **`.smf`**. Contents: `manifest.json` (format version, project UUID, domains, file index with checksums, external references), `project.json` (Project Core), `geometry/`, `structural/`, `analysis/`, `calculations/`, `relationships/`, `extensions/<namespace>/`. No `libraries/` folder. | Agreed |
| G2 | The Analysis Model mesh is always stored inside the package. | Agreed |
| G3 | Results: HDF5 files with extension **`.smr`**, stored next to the package and referenced by relative path and checksum in the manifest. Layout outline: one group per Case, one dataset per quantity, attributes referencing OSMF UUIDs. | Agreed |
| G4 | `.smr` layout: root attributes (format version, project UUID, file UUID, generator, creation date); one entity list per Analysis Model, stored once per file with UUIDs as 36-character text; `cases/<case-UUID>/` with attributes (label, Task, Analysis Model and State UUIDs, analysis type), sub-index groups `1/`, `2/`, … only when sub-results exist, then one group per quantity holding optional `positions` (Beam positions, section points or layer positions) and `values` (entities × [positions] × components, float64, chunked and compressed) with component, unit, coordinate system and location type attributes; `envelopes/<UUID>/<quantity>/` with `values` (max and min) and `governing` (Case and sub-index). *Refined by P14, P16.* | Agreed |
| G4a | By default one `.smr` file per Analysis Task; Combinations and Envelopes may use their own file. The manifest records which Case is in which file. *Any other distribution is allowed (G12).* | Agreed |
| G5 | Serialization inside the package is JSON (UTF-8), one or more files per domain listed in the manifest; numbers are double precision. Binary mesh tables may be added in a later minor version if needed. *Refined by G13.* | Agreed |
| G6 | JSON Schema (2020-12) per domain in `schemas/`; schema and specification text are normative together. | Agreed |
| G7 | Any object may carry an `extensions` block keyed by namespace. Each namespace is declared in the manifest with a version and a `required` flag. Unknown extensions are preserved unchanged; an unknown required extension causes a warning or refusal. | Agreed |
| G8 | Format versioning uses SemVer (MAJOR.MINOR.PATCH) in the manifest. Minor versions are additive only; readers refuse a higher major version than they support. | Agreed |
| G9 | JSON property names and enumerated values use `snake_case`; object type names use PascalCase. | Agreed |
| G10 | Extension namespace names match `[a-z][a-z0-9_]*`. | Agreed |
| G11 | Validation findings have severity `error`, `warning` or `info`, and should carry a stable message code, the UUIDs involved and a human-readable text. | Agreed |
| G12 | The manifest holds `format_version`, `project`, `generator`, `created`, `files` (path, domain, SHA-256), `external` (path, kind, SHA-256 and, for results, the Cases in the file) and `extensions` (version, required). Cases may be distributed over `.smr` files in any way, including several Tasks in one file; each is in at most one file. A wrong checksum or a missing external file gives a `warning`. | Agreed |
| G13 | Each domain has exactly one JSON file (`structural/model.json`, `calculations/calculations.json`, …); the Analysis Model domain has one file per Analysis Model. A domain file holds one array per object type. *Refines G5.* *Refined by G16.* | Agreed |
| G14 | The Project Core may hold a `georeference`: EPSG code, optional vertical EPSG code, the position of the local origin and a rotation about Z from east. Calculation stays in local coordinates. | Agreed |
| G15 | Every file in the `.smf` ZIP is compressed with Deflate. Writers should write compact JSON without indentation; readers accept any whitespace. | Agreed |
| G16 | In an Analysis Model file, `analysis_nodes` and `analysis_elements` are tables: one array (column) per property, row *k* made of entry *k* of each column, no `type` column, `null` for a property a row does not have. All references stay UUIDs, including the `nodes` of an analysis element. Couplings, masses and Loads stay arrays of objects. *Refines G13.* | Agreed |
| G17 | `external[].path` is relative to the folder that holds the package (for an unpacked package the parent of its folder), so it stays the same after packing. Recommended result file name: `<package>_task<number>.smr`. *Refines G12.* (Issue #42.) | Agreed |

## 17. Shells

| # | Decision | Status |
|---|----------|--------|
| H1 | A Shell in the Structural Model is an area, not a finite element: a polygon with any number of corner Nodes (at least 3) and optional openings. Analysis Model generation meshes it. | Agreed |
| H2 | Shell edges are straight or circular arcs through an `arc_point`, with the arc rules of Beams (B2, B15). Meshing segments them. | Agreed |
| H3 | Shells may be curved. The surface is explicit: `plane` (default, no parameters), `cylinder` (`axis_point`, `axis_direction`, `radius`), `sphere` (`centre`, `radius`), `cone` (`apex`, `axis_direction`, `half_angle`), `torus` (`centre`, `axis_direction`, `major_radius`, `minor_radius`; added for the rounded corner of a welded plate with its notch) or `patch` (no parameters: the surface of Coons between exactly four edges; added for a weld that runs round a curved plate end). NURBS is outside the core. | Agreed |
| H4 | A corner Node more than 1e-6 m from the surface gives a warning; the Node is not moved. Mesh nodes are placed on the surface. Whether an element type can represent the curvature is not checked by the format; the meshing or solving application reports it. | Agreed |
| H5 | The outline is a list of Node UUIDs; its order defines local +z with the right-hand rule. Edge k runs from corner k to corner k+1. Openings are Node lists in either direction and may have arc edges. | Agreed |
| H6 | A shared Shell Property (O4) holds `element_type` (`shell`, `shell_no_shear`, `membrane`, `plate`), `material` and a constant `thickness`. | Agreed |
| H7 | A Shell may have an optional `thickness_field`: the thickness at three global points, linear, overriding the Shell Property thickness. | Agreed |
| H8 | Eccentricity: `alignment` (`centre` default, `top`, `bottom`) states which face lies on the Shell surface when the thickness varies, plus an optional `offset` along local z in m. Alignments are kept, not converted to offsets. | Agreed |
| H9 | The Shell Property has optional `membrane_factor`, `bending_factor`, `shear_factor` and `mass_factor`, default 1. | Agreed |
| H10 | Local x of a Shell is Global X projected onto the tangent plane, with Global Y as fallback (tolerance 1e-6); an optional `x_direction` on the Shell replaces Global X. On a curved surface the rule applies at each point. | Agreed |
| H11 | A Shell may have an optional `mesh` with `max_size` (m) and `max_angle` (degrees). The element shape and formulation are project-wide settings of Analysis Model generation, not per Shell. | Agreed |
| H12 | Every Node and Beam within 1e-6 m in or on a Shell is included in its mesh automatically. | Agreed |
| H13 | A Loop `{ nodes, edges }` (edges optional, one item per edge with an optional `arc_point`) is the building block for Shell outlines, Shell openings and Solid faces. | Agreed |
| H14 | Edge numbers of openings continue after the outline, in the order of the openings, so an edge reference stays a single number (C5, L7). | Agreed |
| H15 | A Shell Property may have `stiffness`: membrane A (3×3, N/m), bending D (3×3, N·m), optional coupling B (3×3, N) and shear (2×2, N/m) in the material axes. It replaces the stiffness from Material and thickness; `material` and `thickness` stay for mass, self-weight and thermal expansion. | Agreed |
| H16 | A Shell Property may have `reinforcement`: the reinforcing steel of a slab or wall as a drawing gives it (`material`, `cover_top`, `cover_bottom`, `layers` with `face`, `angle`, `diameter`, `spacing` and optional `axis_distance`, `links`), with rules that place the layers the same for every reader. A Shell may have its own, which replaces that of its Shell Property. It is for design checks and drawing and does not change the stiffness. Follows M27, the same for Sections. | Agreed |

## 18. Solids

| # | Decision | Status |
|---|----------|--------|
| V1 | A Solid in the Structural Model is a closed polyhedron bounded by faces. Each face has the build-up of a Shell outline: Nodes, optional arc edges and an optional surface. | Agreed |
| V2 | The faces must form a closed volume (every edge in exactly two faces) that does not intersect itself; otherwise `error`. The direction of a face is free. Face k is the k-th face in the list; edges per face follow L7. *Refines L9.* | Agreed |
| V3 | A shared Solid Property holds `material` and optional `stiffness_factor` and `mass_factor`, default 1. The solid element type is a meshing setting. | Agreed |
| V4 | A Solid has no local axes; loads and results use the global axes. Orthotropic materials with material axes are a planned additive extension. *Refined by M17: a Solid may have `material_axes`.* | Agreed |
| V5 | Solid meshing follows the Shell rules: optional `mesh` with `max_size` and `max_angle`; Nodes, Beams and Shells within 1e-6 m in or on the Solid are included automatically. | Agreed |
| V6 | Faces of a Solid may have openings; their edge numbers continue as for a Shell (H14). | Agreed |
| V7 | A Solid edge is referenced as face number plus edge number. Both faces that share the edge give a valid reference to the same edge. | Agreed |

## 19. Analysis Model

| # | Decision | Status |
|---|----------|--------|
| AM1 | One Analysis Model holds the mesh of all elements that exist in any Structural State. Analysis nodes, elements, couplings, masses and Loads carry a `source` (UUID of the Structural Model object). Activity per State follows from the deltas through `source`. Without a Structural Model there is no `source` and only State 0. | Agreed |
| AM2 | Materials, Sections and Properties are stored only in `structural/model.json`; the mesh references them by UUID. A standalone Analysis Model has a `structural/model.json` with only these definitions. `replace` deltas act on the mesh through `source`. | Agreed |
| AM3 | Analysis element shapes: `beam2`, `spring2`, `ground_spring1`, `tri3`, `tri6`, `quad4`, `quad8`, `quad9`, `tet4`, `tet10`, `wedge6`, `wedge15`, `hex8`, `hex20`, `pyramid5`. The node order is that of the corresponding VTK cell type. | Agreed |
| AM4 | Analysis elements with local axes store `x_axis` and `y_axis` as unit vectors; z = x × y. Solvers use the stored axes. | Agreed |
| AM5 | The Analysis Model holds the Loads worked out on the mesh, with the same Load types and a `source` to the original Load. Free Loads are stored as distributed. Mass is stored per analysis node with origin `explicit` or `generated`. Self-weight stays a Loadcase factor. | Agreed |
| AM6 | The Analysis Model records `generation` (shell and solid shape and order, default `max_size` and `max_angle`, Free Load algorithm, mass generation) and `provenance` (application, time, checksum of the Structural Model); it becomes `stale` when the Structural Model changes. Constraints are worked out into couplings between analysis nodes. | Agreed |
| AM7 | An Analysis Model has a `number` in a per-type sequence of the project. | Agreed |
| AM8 | A `beam2` element has `positions`: its relative start and end along the source Beam. Releases are stored only at the ends that coincide with the source Beam ends. | Agreed |
| AM9 | A shell element may have `thickness` per node, evaluated from the Thickness Field. | Agreed |
| AM10 | A coupling has `source_nodes` with weights: one node, or two for an interpolated point. | Agreed |
| AM11 | An Analysis Model may have `global_restraints`: a Simple Support applied at every analysis node, for every Task on it (as GSA's structure type, for 2D models). Restrained DOFs give no reactions and zero displacements; loads on them have no effect (`warning` when non-zero). | Agreed |
| AM12 | In an Analysis Model without Structural Model, the stored `x_axis` and `y_axis` are authoritative and may be the axes of the source program, also when they differ from B25; offsets, releases, loads and results are in these axes, and a Section rotation is then usually 0. The rules for converting axes in the importer guide apply only to import as a Structural Model. *Refines AM4.* | Agreed |
| AM13 | A package without Structural Model may hold Load Planes and Free Loads in `structural/model.json`. The analysis Loads distributed from a Free Load have `source` to it [AM5, F6]; the generation names the algorithm. *Refines AM2.* | Agreed |
| AM14 | Shell analysis elements may have `material_angle` (degrees about local z from the stored `x_axis` to material axis 1); solid analysis elements may have `material_axes` (Orientation). Generation fills them from the Shell or Solid; a solver uses them without following `source`. Missing: axis 1 along `x_axis`, or global axes for solids. *Refines M17 and AM4.* (Issue #47.) | Agreed |
| AM15 | The `releases_i`/`releases_j` columns are authoritative; without a value, the Beam Property releases apply at the ends that coincide with the source Beam ends (by `positions`; without `positions` or `source` both ends). *Refines AM8.* (Issue #40.) | Agreed |
| AM16 | A cable Beam is exactly one `beam2`; a Node on it other than its ends is an error. The `beam2` has a `cable` column, copied from the Beam. (Issue #37.) | Agreed |
| AM20 | Analysis Model shape `pyramid13`: the quadratic pyramid (VTK quadratic pyramid: corners 1 to 4 of the base, apex 5, mid-side nodes on the base edges 1-2, 2-3, 3-4, 4-1, then on 1-5, 2-5, 3-5, 4-5), with the faces of `pyramid5`. It joins `hex20` to `tet10` in a quadratic mesh. *Extends AM3.* | Agreed |
| AM21 | `source_nodes` of a coupling has one or more nodes with weights that add up to 1, for rivets that pull at the plate around their hole and for points inside an element. A coupled DOF is the weighted sum of what each source node alone gives; with `equal` and more than two nodes their weighted mean lies on the target node (`warning`). *Extends AM10.* | Agreed |
| AM19 | The faces of solid analysis shapes are numbered from 1 in the order of the VTK cell type (corners anticlockwise from outside), edges of a face from its corners as on a Loop. Solid Surface and Solid Edge Loads in the Analysis Model use these numbers; a number out of range is an error. *Refines AM3 and AM5.* | Agreed |

## 20. Geometry Model

| # | Decision | Status |
|---|----------|--------|
| GM1 | The Geometry Model is limited to imports from other applications (IFC, Tekla, …). OSMF defines no geometry modelling of its own. | Agreed |
| GM2 | Per import OSMF stores the source file as an external file (path, format, SHA-256) and one Geometry Object per source object with its source identifier, class, name and a checksum. No geometry or tessellation is stored. A new import is matched on the source identifier to find new, removed and changed objects. | Agreed |
| GM3 | Elements of the Structural Model have an optional `geometry_source`: an array of Geometry Object UUIDs. | Agreed |
| GM4 | The Geometry Model may hold `alignments`: an Alignment is an axis with stations, as a reference for other objects. *Refines GM1 and GM2.* (Issue #52.) | Agreed |
| GM5 | An Alignment has a start, a bearing, a start station, plan segments (`line`, `arc`, `clothoid`) and a height profile with parabolic roundings; stations are measured in plan, offsets are positive to the left. | Agreed |

## 21. Prestress

| # | Decision | Status |
|---|----------|--------|
| PT1 | A Tendon is an element in the core: path (global points, or points in a Beam or Shell with eccentricities), prestressing steel Material, area, jacking force, jacking end (`start`, `end`, `both`), friction μ, wobble k and anchor slip. Short-term losses follow from these. Creep, shrinkage and relaxation losses are in an extension. A Tendon is stressed in the State where it is added. | Agreed |

## 22. Influence and traffic

| # | Decision | Status |
|---|----------|--------|
| TR1 | Traffic is in the core, in a form that does not depend on a design code: Carriageways with lanes, Vehicles with wheel loads, and Traffic Load Models with loads per lane number. Code values (LM1, LM2, α factors) are data. (Issue #36.) | Agreed |
| TR2 | Analysis Type `influence`: a unit load of 1 N on a Load Plane at load points (`points`, a `line` with spacing, or a grid on `carriageways`), direction default along gravity, `quantities` and an optional List. Linear, springs with k, no `initial_case`, exactly one Case. | Agreed |
| TR3 | An `influence` Case group holds `load_points` (n × 3) and the attributes `unit_load` and `direction`; quantity `values` have a leading load-point axis. | Agreed |
| TR4 | Carriageway in `structural/model.json`: Load Plane, axis polyline in the direction of travel, symmetric `width`, optional physical `lanes` (offset, width, `loaded`, `direction`); offsets positive to the left. | Agreed |
| TR5 | Vehicle: axles with a position along the direction of travel and wheels with offset, load (N, along gravity) and optional contact area. | Agreed |
| TR6 | Traffic Load Model: `placement` `lanes` (Lane Load = Vehicle and/or udl per lane number, last entry for further lanes, `remaining_udl`) or `anywhere` (one Vehicle anywhere, for LM2). | Agreed |
| TR7 | Notional lanes when a Carriageway has no `lanes`: rule `en_1991_2` (default, Table 4.1) or `fixed` with a lane width; lane numbering and position most unfavourable per result; Vehicles on the lane centre line; udl only where unfavourable. | Agreed |
| TR8 | Analysis Type `traffic`: Carriageways, Traffic Load Model, influence grid `spacing`, optional `influence_case`. Its Case group holds extremes as an Envelope (values, governing, optional accompanying, `configurations` with lanes and vehicle positions). In a Combination it acts as an `either` of its maximum and minimum. | Agreed |
| TR9 | Fatigue with vehicle crossings, lane directions for traffic flows and dynamic amplification are outside this version. | Agreed |
| TR11 | A Carriageway has either an `axis` or an `alignment` with a station range and an offset. *Refines TR4.* | Agreed |

## 23. Contact

| # | Decision | Status |
|---|----------|--------|
| K17 | The Structural Model has `contacts`. A Contact is an element (number in the element sequence, `group`, `inactive`) with two Contact Surfaces, `slave` and `master`, `friction` (Coulomb, default 0), optional `stiffness` (N/m³) and `tolerance` (m), and `sliding` (`small`; `finite` reserved). A Contact Surface has `members` (Shells and Solids), for Shells an optional `side` (`top`, `bottom`), for one Solid optional `faces` (Face numbers) and an optional `region`: a Loop of Nodes that bounds the part that takes part, which is how a face of the geometry is stored. The elements of the Analysis Model find a Contact through their `source`; the Analysis Model file may hold `analysis_contacts` (Analysis Contact with `elements` and `source`), also without Structural Model. Result quantity `contact_force` (`fn ft1 ft2 pressure opening`, location `node` on the slave surface). Self contact, contact of Beams and of edges are outside the format. *Extended by K18.* Decided by the owner, 17 December 2026. | Agreed |
| K18 | Contact also covers lines, self contact and finite sliding. `members` of a Contact Surface may be Beams, and `edges` names Shell edges (`{shell, edge}`, as for a Constraint); a line has `offset` (distance from the axis or edge to the contact line) and `width` (width of the contact strip). A line can touch a surface or another line (crossing: one point; along each other: along the length). `slave` and `master` may be the same surface: self contact. `sliding` `finite` is defined: the pairing follows the deformation. An Analysis Contact Surface has `elements` (shell, solid and beam elements) and `nodes` (a line of analysis nodes), with `offset` and `width`. *Extends K17, which left these outside the format.* Decided by the owner, 17 December 2026. | Agreed |

## 24. Workflow

Issue #51. Specification: [`workflow.md`](workflow.md).

| # | Decision | Status |
|---|----------|--------|
| W1 | A new optional domain `workflow` (`workflow/workflow.json`) holds the task tree of a project: order and intent only; the objects a task works on stay in their domains. A package without it is complete (A2). | Agreed |
| W2 | The tree is an ordered array `items` of Workflow Items, each a Group (with `items`) or a Task. | Agreed |
| W3 | Groups and Tasks share one number sequence (T3). | Agreed |
| W4 | `active` per item, default `true`; a Task runs only when it and every Group above it are on. | Agreed |
| W5 | A Task has a `kind` (note, text, modelling, generate, model_check, an Analysis Type kind with `target` → Analysis Task, combination, results_viewer, report, program), `settings` and `text`; an unknown kind is kept and not run. | Agreed |
| W6 | `last_run` records status, time, duration, messages and application; whether a calculation is current follows from its Cases [R2, R19], not from the Workflow. | Agreed |
| W7 | A `text` Task holds commands with variables, loops and conditions in the language named in `settings.language`; a run replaces what the previous run made, keeping UUIDs (`last_run.created`). | Agreed |
| W8 | A Task may have `input`: the files it reads, in the package or external. A model task (issue #51) is a Task of kind `modelling`, `import` or `text`, not a separate object; `import` is a new kind. | Agreed |
| W9 | `last_run` of a model task holds the checksums of its input and of the Structural Model it left. | Agreed |
| W10 | Whether the Structural Model is current follows from these checksums and is not stored. | Agreed |

---

## Proposed, December 2026

Presented with the reference solver; text in [`proposals/2026-12-solver.md`](proposals/2026-12-solver.md) and, for B30–B32, AM17, AM18 and P30, [`proposals/2026-12-elements.md`](proposals/2026-12-elements.md). Not part of the specification files or the schemas.

| # | Decision | Status |
|---|---|---|
| R34 | `geometric` of `nonlinear_static` becomes an enum `none`, `second_order`, `large_displacement`; a boolean is still read (`true` = `second_order`). | Proposed |
| R35 | Analysis type `time_history`: linear, Newmark or modal superposition, loads per Loadcase times a Time Function, optional base acceleration, damping; one sub-result per stored step with `time`. | Proposed |
| R36 | Analysis type `harmonic`: steady-state response at given frequencies, loads as amplitudes with a phase per Loadcase, damping; one sub-result per frequency, values with a real and an imaginary part. | Proposed |
| M23 | A Material has an optional `nonlinear` object: `elastic_plastic` (yield stress, hardening), `concrete` (compression curve, tension) or `curve`; its values are those the calculation uses and are not derived from `strength`. | Proposed |
| M24 | Nonlinear Materials act in the fibres of Beams with a parametric or geometry Section, in layers of Shells and in Solids; a bar of a geometry Section may have a `prestrain`; new results `beam_fibre_strain`, `shell_plastic_strain`, `solid_plastic_strain`. | Proposed |
| R37 | An Analysis Task may have a `submodel`: boundary nodes of its (local) Analysis Model driven by the displacements of a Case on another (global) Analysis Model, found by position in Solids, Shells or Beams within a tolerance. | Proposed |
| K16 | A Spring may have `friction` `{ mu }`: Coulomb friction between the normal `x` and the tangents `y`, `z`, with the slip remembered between load steps. | Proposed |
| R38 | A `nonlinear_static` Analysis Type may have `sequence`: the Cases of the Task are steps of one load history, each starting from the end of the one before. | Proposed |
| R39 | A `submodel` may drive some cuts by the section forces of the driving Beams instead of displacements (`force_nodes`, with a factor), and may load the local model with the end forces of driving Beams that end in the cut-out part but are not in it (`loads`). | Proposed |
| TR10 | An Analysis Case of a `linear_static` Task may have `traffic_state`: the governing placement of one result (quantity, element, position, component, extreme) of a `traffic` Case, applied as an ordinary load. | Proposed |
| B30 | A Beam Property may have `warping`: Vlasov torsion about the shear centre with G·i_t and E·i_w and a seventh DOF `w` (rate of twist) at both Beam ends. | Proposed |
| B31 | The warping DOF belongs to the Beam end; Beams with `warping` share it at a Node only when their axes are collinear within 1e-3 rad. `releases` get `w`; a Simple Support may fix `w` of given Beam ends (`beam_ends`). | Proposed |
| AM17 | A Simple Support may have `beam_ends`: `{ beam, end, w: "fixed" }` to restrain warping. | Proposed |
| P30 | Results `beam_warping` (`b`, `mt_sv`, `mt_w` at Beam positions) and `beam_end_warping` (rad/m). | Proposed |
| AM18 | Analysis Model shape `beam3`: three-node quadratic Beam (I, J, middle), axis the parabola through its nodes, local axes carried along the tangent. | Proposed |
| B32 | `arc_segmentation` may have `element`: `beam2` (default) or `beam3`. | Proposed |
| M25 | The `nonlinear` object of a Material may have `strain_measure` (`small`, `logarithmic`) and `fracture` (`rice_tracey` or `bao_wierzbicki` with their constants); the damage index is a result, elements are not removed. | Proposed |
| P31 | Result `solid_damage`: stress triaxiality and damage index at the element nodes. | Proposed |

### Project environment

Presented with OSMF-studio; text in [`proposals/2026-12-workflow-actions.md`](proposals/2026-12-workflow-actions.md). Not part of the specification files or the schemas.

| # | Decision | Status |
|---|---|---|
| AC1 | A new collection `actions` in the Structural Model: an Action groups Loadcases of one origin, with `category`. | Proposed |
| AC2 | A Loadcase belongs to at most one Action; its `category` equals that of the Action. | Proposed |
| AC3 | `relation` of an Action: `together`, `exclusive` or `any`. | Proposed |
| AC4 | `leading`: whether a variable Action may lead a combination. | Proposed |
| AC5 | The core holds no factors: γ, ψ, action types and combination rules are in the code extension (`eurocode`); generated Combinations are ordinary Combinations [R15]. | Proposed |
| P33 | A Case group in a `.smr` may have the attribute `notes`: what the calculation reported, one note per line, for people. Text in [`proposals/2026-12-notes-derived-stresses.md`](proposals/2026-12-notes-derived-stresses.md). | Proposed |

### Verification sheets

Presented with `osmf-sheet`; text in [`proposals/2026-12-verification-sheets.md`](proposals/2026-12-verification-sheets.md). Not part of the specification files or the schemas.

| # | Decision | Status |
|---|---|---|
| DC1 | A Verification Sheet is a text file in the package (`calculations/sheets/*.osheet`) with headings, text, definitions with units and checks, in a language defined in `sheets.md`. | Proposed |
| DC2 | A sheet reads the model only through `fem`, `section`, `material` and `length`, for the checked object and the current input; where each value came from is recorded. | Proposed |
| DC3 | A Design Check may have `sheet` and `given`; the sheet is evaluated per member of its List and per input, and the input with a failing check or the largest utilisation governs. With `sheet` no code extension is required. | Proposed |
| DC4 | The outcome of a Design Check is a JSON file next to the package, an External File of kind `check_results`. | Proposed |
