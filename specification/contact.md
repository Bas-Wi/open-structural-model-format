# OSMF Contact

**Status:** Draft. All rules restate Agreed decisions from [`decisions.md`](decisions.md). The decision IDs are given in brackets.

Machine-readable schema: [`schemas/contact.schema.json`](../schemas/contact.schema.json); the Analysis Contact is in [`schemas/analysis-model.schema.json`](../schemas/analysis-model.schema.json).

## 1. Contact

A Contact is a pair of surfaces of Shells and Solids that can press on each other, slide along each other with friction and come apart [K17]. It is defined in the **Structural Model**, in the collection `contacts` of `structural/model.json`, like a Constraint. It is an element: it has a `number` in the element sequence [O3], a `group` label [O12] and the `inactive` flag [E1]. There is no Contact Property; each Contact stores its own settings.

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"Contact"`, `number`, `name`, `extensions`, `group`, `inactive` | | | See [`beams.md`](beams.md) §1. |
| `slave`, `master` | Contact Surface | yes | The two surfaces; see §2 |
| `friction` | number ≥ 0 | no, default 0 | Coefficient of Coulomb friction μ |
| `stiffness` | number > 0 | no | Contact stiffness in N/m³ (pressure per m of overlap). Without it the solver chooses. |
| `tolerance` | number > 0 | no | Largest initial distance between the surfaces for a point to take part, in m. Without it the solver chooses. |
| `sliding` | enum | no, default `small` | `small`: the points of the two surfaces are paired once, on the undeformed geometry. `finite` is reserved for pairing that follows the sliding. |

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
| `members` | array of UUID | yes | Shells and Solids |
| `side` | enum | no | For Shells: `top` (the face on the +z side) or `bottom`. Without it the side that faces the other surface is taken. |
| `faces` | array of integer ≥ 1 | no | Only with exactly one Solid as member: the numbers of its Faces ([`shells-solids.md`](shells-solids.md) §6) that form the surface |
| `region` | Loop | no | A closed chain of Nodes ([`shells-solids.md`](shells-solids.md) §1) that bounds the part of the members that takes part |

Rules:

- The surface of a Solid is its outer faces, or the Faces named in `faces`.
- The surface of a Shell is its top or its bottom: the mid-surface moved over half the thickness, with the `alignment` and `offset` of the Shell Property.
- With `region`, only the part of the surface that lies inside the Loop takes part. The Loop is projected on the surface along its own normal, so it need not lie on the surface. This is how a Contact on a face of the geometry is stored: the Geometry Model holds references to source files and no faces of its own, so the face is given by its outline.
- `side` needs a Shell among the members (`error`). `faces` needs exactly one Solid as the only member, and each number MUST exist in that Solid (`error`).
- A member that is in both surfaces without `faces` or `region` is self contact, which is outside the format (`error`).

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
| `slave`, `master` | Analysis Contact Surface | yes | `{ "elements": [...], "side": "top" \| "bottom" }`: shell and solid analysis elements. Of a solid element the faces that no other solid element shares take part. `side` is as in §2. |
| `friction`, `stiffness`, `tolerance`, `sliding` | | no | As in §1 |

A Contact with an Analysis Contact that names it as `source` is taken from the Analysis Contact in that Analysis Model; a solver does not apply it twice. An element MUST NOT be in both surfaces of an Analysis Contact (`error`).

## 4. Results

The quantity `contact_force` holds, per analysis node of the slave surface, `fn ft1 ft2 pressure opening` in N, N, N, Pa and m ([`results.md`](results.md) §4):

- `fn` is the normal force on the node, positive in compression. `ft1` and `ft2` are the friction forces along two tangents of the master surface.
- `pressure` is `fn` divided by the area of the slave surface that belongs to the node.
- `opening` is the distance between the surfaces at the node: positive when open, zero or slightly negative (the overlap of a penalty method) when closed.
