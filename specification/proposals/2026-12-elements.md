# Proposals for elements: warping torsion and the quadratic Beam, December 2026

**Status:** §1 (warping) agreed on 18 December 2026 as B30, B31, AM17 and P30, with two simplifications: a
Simple Support restrains warping with a key `w` instead of a `beam_ends` list, and the rate of twist is the
component `w` of `beam_warping` instead of a separate quantity; the bimoment load is left out (a torque or an
eccentric load gives one). It is in [`../beams.md`](../beams.md) §3.6, [`../nodes.md`](../nodes.md) §2 and
[`../results.md`](../results.md) §4. §2 (`beam3`) is still Proposed: nothing in it is part of OSMF until it is
agreed.

These two proposals come from a comparison of the reference solver with the element library of a general
purpose program (Ansys: BEAM188/189 with a warping degree of freedom, and the quadratic BEAM189). Both change
the Analysis Model, so the solver does not calculate them yet; it would do so behind the extension `osmf_solver`
first, as with the other proposals.

## 1. Warping torsion of Beams [B30, B31, AM17, P30]

A Beam has six degrees of freedom per node, so torsion is St Venant torsion only (`i_t`). Open and thin-walled
sections (I-girders, channels, Z-sections, the steel main girders of a bridge during erection, the chords of a
truss) carry much of their torque by warping when warping is restrained at a support, an end plate or a
continuous neighbour. The axial stresses this gives (σ = B ω / I_w) can be of the order of the bending stresses;
NAFEMS LE5 is that case in a shell model. A Section already has `i_w` and `shear_centre` [materials-sections.md
§3.2], but nothing uses them.

**Proposal.**

- A Beam Property gets `warping`: boolean, default `false` [B30]. With `true` the Beam uses Vlasov's theory of
  thin-walled beams: torsion about the shear centre, St Venant stiffness G·i_t and warping stiffness E·i_w, and
  a seventh degree of freedom at both ends, the warping `w` (the rate of twist dθ/dx, in rad/m).
- The seventh DOF belongs to the Beam end, not to the Node, because warping is only continuous where the walls
  of the sections are [B31]. Beams that meet at a Node share it when their local x axes are collinear within
  1e-3 rad and both have `warping`; otherwise each end has its own `w`. A Node does not get a seventh DOF.
- `releases` of a Beam get `w` (free warping at that end, B = 0). A warping restraint at a support is the
  Simple Support DOF `w` of the Beam end: Simple Support gets an optional `beam_ends` list of `{ beam, end,
  w: "fixed" }` [AM17]. Without it warping is free at a support.
- A `bimoment` Beam load: a concentrated bimoment `b` (N·m²) at a position along a Beam with `warping`.
- Results [P30]: a new quantity `beam_warping` at Beam positions with components `b` (bimoment, N·m²), `mt_sv`
  (St Venant torque) and `mt_w` (warping torque), N·m; `mt` of `beam_force` stays their sum. The warping `w`
  of each Beam end is stored in `beam_end_warping` (rad/m).
- A Beam with `warping` and `shear_centre` ≠ [0, 0] takes its torsion about the shear centre and its bending
  about the centroid; a transverse load is applied at the axis of the Beam unless an `eccentricity` is given, so
  an eccentric load gives a torque.
- Validation: the exact solution of a cantilever with restrained warping (Vlasov; Trahair), the warping
  stresses of NAFEMS LE5 against a beam model, and lateral torsional buckling of an I-beam (M_cr with and
  without warping restraint, Timoshenko & Gere) in `linear_buckling`.

Replaces the extension note "Warping bimoment via extension" in [P5]. Schema: `warping` in `beams.schema.json`
(Beam Property), `w` in the release enum, `beam_ends` in the Simple Support, two result quantities.

*Open points:* whether a warping link between Beams at an angle (a stiffened corner, Basaglia et al.) is needed;
whether `warping` should be the default for open thin-walled parametric Sections.

## 2. The quadratic Beam `beam3` [AM18, B32]

An arc Beam [B2] is now segmented into straight `beam2` elements [B3]. A curved deck girder, an arch rib or a
curved tendon path then needs many elements, and the stresses jump at every kink. Programs offer a quadratic
(three-node) beam that follows the curve.

**Proposal.**

- A new Analysis Model shape `beam3` [AM18]: three nodes in the order of the VTK quadratic edge (node I, node J,
  then the middle node). Its axis is the parabola through the three nodes; positions along it are relative arc
  lengths from node I. It is a Beam kind: the same Beam Property, Section, `releases` (at I and J only), offsets
  and loads as `beam2`.
- Local axes: x is the tangent at each position; the orientation of the Beam (its `orientation` vector or
  angle) fixes y and z at node I and is carried along the curve by parallel transport, so a Beam on a circular
  arc in a plane keeps its z axis normal to the plane. Results are given in these local axes at their position.
- Interpolation: quadratic, Timoshenko (shear deformable), with reduced integration of shear and membrane terms
  so that it does not lock in a thin curved bar (two Gauss points). With `warping` [B30] the warping DOF is at
  the three nodes.
- `arc_segmentation` [B3] gets `element: "beam2" | "beam3"` (default `beam2`) [B32]: which shape a generator
  uses for an arc.
- Validation: a quarter circular ring under a tip load (Castigliano, exact), a circular arch under a central load
  (Timoshenko), the curved cantilever of Bathe & Bolourchi (45 degree bend, large displacements).

*Open points:* whether a cubic (four-node) Beam is needed as well; how a Tendon follows a `beam3`.
