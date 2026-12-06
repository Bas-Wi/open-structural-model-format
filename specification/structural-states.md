# OSMF Structural States

**Status:** Draft. All rules restate Agreed decisions from [`decisions.md`](decisions.md). The decision IDs are given in brackets.

Machine-readable schema: [`schemas/structural-states.schema.json`](../schemas/structural-states.schema.json).

A Structural State describes the model in one construction stage or variant. It stores changes (deltas) to the base Structural Model, not a copy of the model [T1].

## 1. State tree

- The base Structural Model is the implicit State 0. It is not stored as an object [T1].
- A State has an optional single `parent`. Without `parent`, its parent is State 0. The States form a tree of sequential stages and parallel variants [T2].
- The content of a State is the base model plus the deltas of all its ancestors and its own deltas, applied from the oldest to the youngest. On a conflict the youngest delta wins [T2].
- A cycle of parents is invalid (`error`).
- Stress history, such as locked-in stresses and creep between stages, belongs to the analysis type, not to the State [T4].

## 2. Structural State

A Structural State has the common object properties of [`core-objects.md`](core-objects.md) §1 and a `number` in its own sequence [O3]. It does not belong to a Group [O12].

| Property | Type | Required | Description |
|---|---|---|---|
| `id`, `type` = `"StructuralState"`, `number`, `name`, `extensions` | | | See [`core-objects.md`](core-objects.md) §1. |
| `parent` | UUID → Structural State | no | Without it, the parent is State 0 [T2]. |
| `deltas` | array of Delta | yes | The changes of this State, in any order [T6]. May be empty. |

## 3. Deltas

Every Delta has a `kind` and an `object` [T6]:

| `kind` | `object` | Extra keys | Meaning |
|---|---|---|---|
| `add` | an element | | The element exists from this State on [T3, T7]. |
| `remove` | an element | | The element no longer exists from this State on [T3, T7]. |
| `replace` | an element or a Property | `field`, `value` | The reference in `field` points to `value` from this State on [T3, T10]. |

Without a Structural Model, the `object` is an analysis object; see §3.5 [T11].
| `change_support` | a Node | `support` | The Node gets this Simple Support from this State on [T3]. |
| `change_cable` | a cable Beam | `cable` | The cable gets this length or force from this State on [T12]. |

### 3.1 Add and remove

- `add` and `remove` act on elements only: Beam, Shell, Solid, Spring, Ground Spring, Constraint and Tendon [T7, PT1]. Nodes are never added or removed.
- An element that is the `object` of an `add` in any State does not exist in State 0. It exists in that State and in its descendants, unless a later `remove` takes it out [T3].
- An element without an `add` exists in State 0.
- The `inactive` flag [E1] still applies in every State. It is not a construction stage [E1].

### 3.2 Nodes

A Node is active in a State when at least one active element in that State uses it [T8]. An element uses a Node when it references it directly (`node_i`, `node_j`, `node`, a Loop, a Constraint source or target) or when the Node is embedded in its mesh [H12, V5]. A Node that is not active is ignored in that State, with its Simple Support, its Node Loads and its Mass [T8].

### 3.3 Replace

`field` names a property of `object` whose value is a reference to a Property, Material or Section [T10]:

| `object` | Allowed `field` |
|---|---|
| Beam | `beam_property` |
| Shell | `shell_property` |
| Solid | `solid_property` |
| Spring | `spring_property` |
| Ground Spring | `ground_spring_property` |
| Beam Property | `material`, `section_i`, `section_j` |
| Shell Property, Solid Property | `material` |

`value` is the UUID of an object of the same type as the current reference. Another `field`, or a `value` of another type, is invalid (`error`).

*Note:* activating parts and bars of a geometry Section in a later stage uses `active_from` on the Section [M15], not a delta.

### 3.4 Change support

`support` is a Simple Support as in [`nodes.md`](nodes.md) §2. It replaces the Simple Support of the Node completely. An empty object `{}` makes all DOFs free [T3].

### 3.5 States of an Analysis Model without Structural Model

Without a Structural Model, deltas act on the analysis objects: `add` and `remove` on analysis elements and couplings, `replace` with `field` = `property` on an analysis element, and `change_support` on an analysis node [T11]. See [`analysis-model.md`](analysis-model.md) §9.1.

### 3.6 Change cable

`change_cable` gives a Beam with a `cable` Beam Property a new `cable` from this State on [T12]. It replaces the `cable` of the Beam completely. `cable` is a Cable object ([`beams.md`](beams.md) §3.5), or an object with only `length_change`: a change of the current unstressed length L0 in m, positive for a longer cable.

- A `pretension` in a `change_cable` uses the reference state of [`beams.md`](beams.md) §3.5: the cable alone with its ends at the Node positions. It is not a target force in the structure of that stage. Tuning a cable to a target force in the structure is a task of the application before it writes the model.
- A `length_change` adds to the L0 of the parent State, or to the L0 of the base model.
- In a staged calculation, the new L0 acts from the start of the stage of this State. The change of force that follows is part of the results of that stage.
- `change_cable` on an element that is not a cable is invalid (`error`).

*Example:* shimming a stay by 25 mm in stage 4: `{ "kind": "change_cable", "object": "<stay>", "cable": { "length_change": -0.025 } }`.

## 4. Loads and Mass in a State

- A Load or a Mass on an element or a Node that does not exist or is not active in the State is skipped with an `info` [T9]. In a staged model this is normal, so it is not a `warning`.
- For self-weight per stage, see `self_weight_state` in [`loads.md`](loads.md) §1.1 [L12].

## 5. Validation

The following are invalid (`error`) [T5]:

- an `add` of an element that already exists in that State;
- a `remove`, `replace` or `change_support` on an object that does not exist in that State;
- two deltas of the same `kind` on the same `object` (and the same `field`, for `replace`) within one State;
- an `add` and a `remove` of the same element within one State;
- a delta whose `object` has the wrong type for its `kind`;
- a `change_cable` on a Beam that is not a cable, or with a `cable` that does not have exactly one of `unstressed_length`, `pretension` and `length_change`.

## 6. Example

The [`examples/structural-states.example.json`](../examples/structural-states.example.json) file shows three sequential stages of a composite bridge: steel erected on a temporary support, slab hardened with the temporary support removed, and a variant with a stiffer bearing and a fixed support.
