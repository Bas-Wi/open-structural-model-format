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

Outside the format, as functions: time history (Newmark) and harmonic response (`osmf_solver.analysis`), tendon
forces with friction and anchor slip, the creep, shrinkage and relaxation functions and the long-term loss of
prestress of EN 1992-1-1 (`osmf_solver.concrete`), and a reinforced concrete cross-section in bending with normal
force: resistance, moment-curvature and cracked stiffness (`osmf_solver.rcsection`).

| Element | Shapes | Notes |
|---|---|---|
| Beam | `beam2` | Timoshenko or Euler-Bernoulli, tapered, offsets, releases, bar, strut, tie, cable |
| Spring | `spring2`, `ground_spring1` | Linear, compression-only, tension-only, gap, curves |
| Shell | `tri3`, `tri6`, `quad4`, `quad8`, `quad9` | Mindlin plate with membrane, drilling stiffness, orthotropy, Plate Stiffness |
| Solid | `tet4`, `tet10`, `wedge6`, `wedge15`, `hex8` (enhanced strains), `hex20`, `pyramid5` | Plasticity |
| Coupling | rigid, equal, distributing | |

## Settings that the format does not have

They are stored in the extension `osmf_solver`, which the package declares in its manifest.

| Where | Key | Meaning |
|---|---|---|
| Task | `geometric_theory` | `second_order` or `large_displacement` for a `nonlinear_static` Task with `geometric` |
| Task | `mass_formulation` | `consistent` (default) or `lumped` |
| Task | `adaptive` | Arc length adapts its step (default `true`) |
| Task | `creep_steps` | Time steps per stage interval of a `time_dependent` staged Task (default 24) |
| Material | `hardening_modulus` | Linear isotropic hardening after `strength.f_y`, in Pa |
| Material | `creep_shrinkage` | `{ f_cm (Pa), rh (%), h0 (m), cement (S, N, R), t_s (days) }` for creep and shrinkage |

## How a staged Task is read

The specification does not say when in a stage the loads act [R27]. This solver takes: the time between the
`time` of the previous stage and of this stage passes on the structure of the previous stage, and at its `time`
the changes of the State and the loads of the Case act at once. Concrete that is added in a stage starts its age
at the time of the previous stage, so it is loaded at the age `time` − previous `time`. To get the state after a
long time, add a last stage with an empty Case and a late `time`.

## Known limits

- Material nonlinearity for Solids, for Shells (von Mises in 9 layers, plane stress per layer) and for Beams (fibres, for the
  parametric Sections rectangle, i_section and rectangular_hollow; a plastic hinge needs short elements: L/8 gives a
  limit load that is 8 % too high, L/32 one that is 1.5 % too high). Beams with releases, a taper or another Section stay elastic.
  `tri3` is up to 8 % too stiff in plastic bending.
- Couplings keep their small-rotation form in a large-displacement calculation.
- Struts and ties act in both directions in a calculation with load steps.
- A staged Task has linear stages; creep and shrinkage act on Beams only, with the forces of an element as their
  mean, so the mesh has to follow the moment line. Relaxation and the long-term losses of Tendons are not included.
- A Tendon is calculated as the Loads that `osmf-generate` makes of it (Tendons in straight Beams); its long-term losses are not.
- Free Loads, traffic, Combinations, Envelopes and Design Checks are not calculated.
- `osmf-generate` handles Beams and the Tendons in them only; `osmf-import-ifc` handles bar-shaped members with one extruded profile.

## Validation

`benchmarks/` holds the checks, by group: frames, solids, contact, shells, nonlinear, cables, dynamics, concrete
and staged. Every check has a target with its source (closed form, NAFEMS, a paper, another program) and a
tolerance. `python -m benchmarks.report` writes them into a PDF with the method, the sources and the deviations.
