# Proposal: a coupling with more than two source nodes, December 2026

**Status:** Agreed on 30-12-2026 as AM21 in [`../decisions.md`](../decisions.md), and part of `analysis-model.md` §5, the
schema and the validator.

An `AnalysisCoupling` has one source node, or two with weights that add up to 1 for an interpolated point on an edge
[AM10]. In a plate that is not enough for:

- **a rivet or a bolt.** Its shank pulls at the plate around the hole. A coupling to one node of the plate puts the whole
  force on that node: the plate then gives way more as the mesh gets finer, and the force in a rivet depends on the mesh.
  A coupling to the nodes on a circle around the hole spreads the force over the size of the rivet;
- **a point inside an element**, such as a Beam end or a load on a Shell that has no node there: three or four corners.

The generator of OSMF-ui-core makes such couplings for rivets and `osmf-solve` calculates them. The package is then not
valid by AM10. The example *Riveted portal* of OSMF-studio has 384 of these couplings, each with six source nodes: 192 in the
model with all plates and 96 in each of the two knees. Their weights add up to 1 within 1e-15 and their weighted mean lies
within 1e-10 m of the target, so they meet the rules below.

**Proposal** [AM21, extends AM10].

- `source_nodes` has one or more Weighted Nodes. Every weight is larger than 0 and at most 1, and together they are
  1 within 1e-9.
- The meaning does not change: a coupled DOF of the target node is the sum of `weight` times what the source node alone would give
  it. For `equal` that is the DOF of the source node; for `rigid` it is with the rotation of the source node times the distance.
- The force on the target node goes to the source nodes in the same proportion.
- `equal` with the sources around the target is in equilibrium for moments only when the weighted mean of their positions is
  the position of the target. A validator gives a `warning` when more than two source nodes have their mean more than 1e-3 m
  from the target and a translation is coupled.
- One or two source nodes keep their meaning; existing files stay valid.

**What changes**

| Place | Change |
|---|---|
| `analysis-model.md` §5 | the description of `source_nodes` |
| `schemas/analysis-model.schema.json` | `maxItems` of `source_nodes` goes |
| validator (`COUPLING_WEIGHTS`), here and in OSMF-ui-core | the sum of the weights for any number of nodes; the warning for the position |
| generators, `osmf-solve` | nothing |

It is a minor version: it only allows more. A reader that expects at most two source nodes has to refuse such a coupling; it may
not use the first two.

**Alternatives**

- *A coupling per source node.* A DOF of the target can depend on one coupling only, so this would tie the source nodes to each
  other and make the plate rigid there.
- *Stiff springs or Beams from the target to the ring.* Valid today, but the result then depends on a chosen stiffness, and the rows of
  results get elements that are not in the structure.
- *An extension.* Another program that reads the package would then see a rivet that is not attached.
