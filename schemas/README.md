# OSMF Schemas

JSON Schemas (draft 2020-12), normative together with the specification text.

| Schema | Specification |
|---|---|
| [core.schema.json](core.schema.json) | [core-objects.md](../specification/core-objects.md) |
| [manifest.schema.json](manifest.schema.json) | [package.md](../specification/package.md) |
| [project.schema.json](project.schema.json) | [package.md](../specification/package.md) |
| [nodes.schema.json](nodes.schema.json) | [nodes.md](../specification/nodes.md) |
| [analysis-model.schema.json](analysis-model.schema.json) | [analysis-model.md](../specification/analysis-model.md) |
| [beams.schema.json](beams.schema.json) | [beams.md](../specification/beams.md) |
| [free-loads.schema.json](free-loads.schema.json) | [free-loads.md](../specification/free-loads.md) |
| [geometry.schema.json](geometry.schema.json) | [geometry.md](../specification/geometry.md) |
| [loads.schema.json](loads.schema.json) | [loads.md](../specification/loads.md) |
| [materials-sections.schema.json](materials-sections.schema.json) | [materials-sections.md](../specification/materials-sections.md) |
| [shells-solids.schema.json](shells-solids.schema.json) | [shells-solids.md](../specification/shells-solids.md) |
| [structural-states.schema.json](structural-states.schema.json) | [structural-states.md](../specification/structural-states.md) |
| [springs.schema.json](springs.schema.json) | [springs.md](../specification/springs.md) |
| [calculations.schema.json](calculations.schema.json) | [calculations.md](../specification/calculations.md) |
| [constraints-mass.schema.json](constraints-mass.schema.json) | [constraints-mass.md](../specification/constraints-mass.md) |
| [contact.schema.json](contact.schema.json) | [contact.md](../specification/contact.md) |
| [prestress.schema.json](prestress.schema.json) | [prestress.md](../specification/prestress.md) |
| [workflow.schema.json](workflow.schema.json) | [workflow.md](../specification/workflow.md) |
| [traffic.schema.json](traffic.schema.json) | [traffic.md](../specification/traffic.md) |
| [connection-envelopes.schema.json](connection-envelopes.schema.json) | [results.md](../specification/results.md) §6.2 |

Schemas check the structure of single objects. Rules that need the whole model, such as uniqueness, reference resolution and List cycles, are checked by validators.
