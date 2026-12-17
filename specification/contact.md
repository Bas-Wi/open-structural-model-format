# OSMF Contact

**Status:** Draft. All rules restate Agreed decisions from [`decisions.md`](decisions.md). The decision IDs are given in brackets.

Machine-readable schema: [`schemas/contact.schema.json`](../schemas/contact.schema.json); the Analysis Contact is in [`schemas/analysis-model.schema.json`](../schemas/analysis-model.schema.json).

## 1. Contact

A Contact is a pair of surfaces that can press on each other, slide along each other with friction and come apart [K17]. A surface is made of Shells and Solids, and of Beams and Shell edges as lines [K18]. It is defined in the **Structural Model**, in the collection `contacts` of `structural/model.json`, like a Constraint. It is an element: it has a `number` in the element sequence [O3], a `group` label [O12] and the `inactive` flag [E1]. There is no Contact Property; each Contact stores its own settings.

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Contact"`, `number`, `name`, `extensions`, `group`, `inactive` | | | See [`beams.md`](beams.md) §1. |
| `slave`, `master` | Contact Surface | yes | The two surfaces; see §2 |
| `friction` | number ≥ 0 | no, default 0 | Coefficient of Coulomb friction μ |
| `stiffness` | number > 0 | no | Contact stiffness in N/m³ (pressure per m of overlap). Without it the solver chooses. |
| `tolerance` | number > 0 | no | Largest initial distance between the surfaces for a point to take part, in m. Without it the solver chooses. |
| `sliding` | enum | no, default `small` | `small`: the points of the two surfaces are paired once, on the undeformed geometry. `finite`: the pairing follows the deformation, so that a surface can slide over more than an element and can come into contact where it was not at the start [K18]. |

Behaviour:

- The surfaces carry no force while they are apart and never tension.
- With `friction` the surfaces stick until the shear reaches μ times the pressure. Beyond that they slide and the shear stays on that limit, against the direction of the slip. The slip is remembered between load steps.
- An initial distance between the surfaces is a gap that closes before force is carried. An initial overlap is pressed out.
- Which surface is `slave` matters only to a solver that treats the two differently (node to surface). The surface with the finer mesh is then the better slave.
- A Contact makes a calculation nonlinear. It is iterated per Case in every static calculation, as a nonlinear spring is [R32].
- A reader that does not calculate contact treats the surfaces as not connected and gives a `warning`.

## 2. Contact Surface

A Contact Surface names members and, when needed, a part of them.

| Property | Type | Required | Description |
|---|---|---|---|
| `members` | array of UUID | yes, unless `edges` is given | Shells, Solids and Beams [K18] |
| `side` | enum | no | For Shells: `top` (the face on the +z side) or `bottom`. Without it the side that faces the other surface is taken. |
| `faces` | array of integer ≥ 1 | no | Only with exactly one Solid as member: the numbers of its Faces ([`shells-solids.md`](shells-solids.md) §6) that form the surface |
| `region` | Loop | no | A closed chain of Nodes ([`shells-solids.md`](shells-solids.md) §1) that bounds the part of the members that takes part |
| `edges` | array of `{ "shell": <UUID>, "edge": <integer ≥ 1> }` | no | Edges of Shells as lines, numbered as for a Constraint [C5, K18] |
| `offset` | number ≥ 0 | no, default 0 | For Beams and edges: the distance in m from the axis or the edge to the contact line, towards the other surface. For a Beam it is usually half the depth of its Section. |
| `width` | number > 0 | no | For Beams and edges: the width in m of the strip that is in contact. It turns the force per length into a pressure and scales the contact stiffness. Default: the square root of the area of the Section for a Beam, the thickness for an edge. |

Rules:

- The surface of a Solid is its outer faces, or the Faces named in `faces`.
- The surface of a Shell is its top or its bottom: the mid-surface moved over half the thickness, with the `alignment` and `offset` of the Shell Property.
- With `region`, only the part of the surface that lies inside the Loop takes part. The Loop is projected on the surface along its own normal, so it need not lie on the surface. This is how a Contact on a face of the geometry is stored: the Geometry Model holds references to source files and no faces of its own, so the face is given by its outline.
- `side` needs a Shell among the members (`error`). `faces` needs exactly one Solid as the only member, and each number MUST exist in that Solid (`error`).
- A Beam is a line: its axis moved over `offset` towards the other surface. An edge is the line of the Shell edge on the mid-surface, moved over `offset`. The Section of a Beam gives no shape to the contact: `offset` and `width` describe it.
- A line can be in contact with a surface and with another line. Two lines that cross have one point of contact; two lines that run along each other have contact along their length. Two lines whose axes cross in one point have no defined side; they MUST be modelled apart, with `offset` for the distance to the contact line (`warning`, and the Contact is skipped).
- `offset` and `width` need a Beam or an edge in the surface (`error`). An `edge` number MUST exist in the outline of the Shell (`error`).
- Self contact: `slave` and `master` may be the same surface. Every part of the surface can then touch every other part of it, except the element faces next to it [K18]. Contact that only arises after deformation needs `sliding` `finite`.

*Example:* a steel plate (Shell) that lies on a concrete block (Solid) over a strip of 300 mm, with friction 0.3:

```json
{
  "id": "5c4d3e2f-1a0b-4c9d-8e7f-6a5b4c3d2e01",
  "type": "Contact",
  "number": 601,
  "group": "G3",
  "slave": { "members": ["8b7a6c5d-4e3f-4a2b-9c1d-0e2f3a4b5c01"], "side": "bottom",
             "region": { "nodes": ["…", "…", "…", "…"] } },
  "master": { "members": ["8b7a6c5d-4e3f-4a2b-9c1d-0e2f3a4b5c11"], "faces": [2] },
  "friction": 0.3
}
```

## 3. Analysis Contact

The Analysis Model is the meshed model. Its elements name the Shell or Solid they were generated from (`source`), and that is how a solver finds the element faces of a Contact. A generator may also write the Contact out, and an Analysis Model without Structural Model, for example an imported mesh, needs it: the collection `analysis_contacts` of the Analysis Model file holds Analysis Contacts [K17].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"AnalysisContact"`, `number`, `name`, `extensions` | | | `number` is unique among the Analysis Contacts of the Analysis Model |
| `source` | UUID | no | The Contact it was generated from |
| `slave`, `master` | Analysis Contact Surface | yes | `{ "elements": [...], "nodes": [...], "side": "top" \| "bottom", "offset", "width" }`. `elements` are shell, solid and beam analysis elements; of a solid element the faces that no other solid element shares take part. `nodes` are the analysis nodes of a line, for an edge. At least one of `elements` and `nodes` is given. `side`, `offset` and `width` are as in §2. |
| `friction`, `stiffness`, `tolerance`, `sliding` | | no | As in §1 |

A Contact with an Analysis Contact that names it as `source` is taken from the Analysis Contact in that Analysis Model; a solver does not apply it twice. Self contact is two surfaces with the same `elements`.

## 4. Results

The quantity `contact_force` holds, per analysis node of the slave surface (for two crossing lines: the node of the slave line nearest to the crossing; for self contact: every node in contact), `fn ft1 ft2 pressure opening` in N, N, N, Pa and m ([`results.md`](results.md) §4):

- `fn` is the normal force on the node, positive in compression. `ft1` and `ft2` are the friction forces along two tangents of the master surface.
- `pressure` is `fn` divided by the area of the slave surface that belongs to the node. For a line that area is the length that belongs to the node times `width`; for two crossing lines it is the product of the two widths.
- `opening` is the distance between the surfaces at the node: positive when open, zero or slightly negative (the overlap of a penalty method) when closed.
