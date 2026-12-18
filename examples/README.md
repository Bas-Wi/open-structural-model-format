# OSMF Examples

| Example | Shows | Schema |
|---|---|---|
| [core-objects.example.json](core-objects.example.json) | Group labels and names, elements in Groups, a dynamic List and the List of main girders used by the Design Check | [core.schema.json](../schemas/core.schema.json) |
| [package/](package/) | Manifest with a result file holding two Tasks, and a Project Core with georeference | [manifest.schema.json](../schemas/manifest.schema.json), [project.schema.json](../schemas/project.schema.json) |
| [nodes.example.json](nodes.example.json) | Free, pinned and fixed Nodes, and the Nodes used by the other examples (bearing, Shell and Solid corners) | [nodes.schema.json](../schemas/nodes.schema.json) |
| [analysis-model.example.json](analysis-model.example.json) | Nodes and elements as tables; Beam split into two elements, slab quad, Ground Spring, bedding node with factor, coupling, generated mass, mapped Beam Line Load | [analysis-model.schema.json](../schemas/analysis-model.schema.json) |
| [beams.example.json](beams.example.json) | Straight, arc and stiffness-free Beams, tapered Beam Property | [beams.schema.json](../schemas/beams.schema.json) |
| [free-loads.example.json](free-loads.example.json) | Deck Load Plane with a List, a Free Load of each type | [free-loads.schema.json](../schemas/free-loads.schema.json) |
| [geometry.example.json](geometry.example.json) | One IFC import with a girder and a deck slab | [geometry.schema.json](../schemas/geometry.schema.json) |
| [loads.example.json](loads.example.json) | Loadcases with self-weight and staged self-weight, a Load of each main type, Beam strain, initial force and settlement | [loads.schema.json](../schemas/loads.schema.json) |
| [materials-sections.example.json](materials-sections.example.json) | Steel, concrete, reinforcement, prestressing steel and orthotropic timber Materials; library, parametric (also an inverted T with a modifier), explicit, staged composite and thin-walled line Sections | [materials-sections.schema.json](../schemas/materials-sections.schema.json) |
| [shells-solids.example.json](shells-solids.example.json) | Slab with opening and arc edge, cylindrical wall, thickness field, hollow-core slab with Plate Stiffness, block Solid | [shells-solids.schema.json](../schemas/shells-solids.schema.json) |
| [structural-states.example.json](structural-states.example.json) | Three bridge stages: temporary support, slab added and support removed, variant with stiffer bearing | [structural-states.schema.json](../schemas/structural-states.schema.json) |
| [springs.example.json](springs.example.json) | Zero-length bearing, angled Ground Spring, temporary support, area bedding, Properties (with a stiffer bearing variant) and a Spring Curve | [springs.schema.json](../schemas/springs.schema.json) |
| [calculations.example.json](calculations.example.json) | Staged bridge Task with times for creep and shrinkage, linear and nonlinear traffic Tasks, modal, response spectrum and buckling Tasks, Scaled Modes, a second-order Task with Imperfections (buckling mode and bow) and arc-length path following, SLS and ULS Combinations, Envelope, Design Check | [calculations.schema.json](../schemas/calculations.schema.json) |
| [constraints-mass.example.json](constraints-mass.example.json) | Rigid link, Beam-to-Shell-edge coupling, line hinge between plates, node and Beam Mass | [constraints-mass.schema.json](../schemas/constraints-mass.schema.json) |
| [contact.example.json](contact.example.json) | Slab on a face of the abutment block with friction, a frictionless Contact between two Shells with a given stiffness, and a Shell edge against a Shell with finite sliding | [contact.schema.json](../schemas/contact.schema.json) |
| [prestress.example.json](prestress.example.json) | Bonded Tendon with a draped path in the main girder, jacked at both ends | [prestress.schema.json](../schemas/prestress.schema.json) |
| [traffic.example.json](traffic.example.json) | Carriageway of 7 m with two physical lanes, the LM1 tandem Vehicles and the LM2 axle, LM1 and LM2 Traffic Load Models, an `influence` Task on a grid and a `traffic` Task that uses it | [traffic.schema.json](../schemas/traffic.schema.json), [calculations.schema.json](../schemas/calculations.schema.json) |

The folder [trial-imports](trial-imports/) holds packages from the trial importers (without their result files), validated on every pull request.
