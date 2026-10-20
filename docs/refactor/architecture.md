# Proposed architecture after WP0

## Current system boundary

The checkout is not yet installable as presented: implementation files live
in `src/` but import as `Project.geometry` and `Project.src.*`; no package
initializers or metadata existed at WP0 entry. `pyproject.toml` now declares a
minimal setuptools distribution mapping both expected namespace paths to the
existing source directory. This is packaging scaffolding only; it does not
move or rewrite solver code. The wheel built and installed into a temporary
workspace target; the import mapping was exercised by the baseline suite.

Current runtime dependencies are NumPy, SciPy, scikit-fem, Gmsh, meshio, and
Matplotlib. Plotting is imported by core problem modules and should become an
optional layer after import-time behavior is tested. Gmsh is process-global;
mesh construction must own initialization, current model selection,
finalization, and exception cleanup explicitly.

## Target dependency graph

```mermaid
graph TD
  geom[geometry primitives and topology] --> mesh[mesh API and Gmsh backend]
  materials[materials and mesh policies] --> physics[magnetic, thermal, electrostatic]
  mesh --> physics
  common[units, labels, boundary contracts] --> materials
  common --> physics
  physics --> coupling[circuits and field transfers]
  physics --> solvers[linear, Picard, Newton, stepping]
  coupling --> solvers
  physics --> post[field evaluation and integrals]
  mesh --> post
  post --> viz[optional visualization and export]
  examples[examples and benchmark models] --> geometry
  examples --> physics
  examples --> coupling
  examples --> solvers
```

Dependency direction is one-way: generic stepping and linear algebra know
interfaces, not magnetic or thermal classes. Physics modules own weak forms,
constitutive laws and boundary terms. Coupling owns circuit blocks and
inter-mesh mappings. Postprocessing consumes solved fields and never enters
assembly. Gmsh identifiers are backend-local; physical labels and canonical
topology identities survive Boolean fragmentation.

## Public API and migration boundary

Until migrations are proven, retain a facade for `Project.geometry`,
`Project.src.general`, `Project.src.skfem_problem`, `Project.src.magnetics`,
`Project.src.heat`, `Project.src.circuits`, `Project.src.solver`,
`Project.src.magnetic_postprocessor`, and `Project.src.visu`. The API inventory
in `audit.md` is provisional; constructors and call sites must be captured by
tests before facade replacement. The initial packaging mapping supports these
legacy import paths while the module graph is reorganized.

## Physics and software invariants to carry forward

* SI internally; explicit model-unit conversion, planar depth and axisymmetric
  `2πr` integration factors.
* Separate planar `A_z` and axisymmetric `A_phi` formulations, including metric
  terms and near-axis boundary treatment.
* DC, declared-convention complex harmonic and backward-Euler transient
  magnetics; preserve circuit coupling.
* Separate stiffness and mass contributions; evaluate field/temperature
  dependent coefficients at the declared iteration state. Commit any
  history-dependent material state only after an accepted converged step.
* Declare peak/RMS phasor convention, `e^{jωt}` sign and average-power factors;
  validate energy and power balance.
* Deterministic physical-group mapping after OCC fragmentation; no leakage of
  process-global Gmsh state across solves.
* Thermal transient and staggered TEAM36 workflow remain reference behaviors.

## Approval gates

The proposed boundaries are a destination, not approval to change weak forms.
Return for an explicit decision before selecting any unresolved nonmatching
interface formulation, moving-band design, unsupported quadrilateral path,
physics convention change, or removal of behavior with a supported consumer.
No such production decision is made in WP0.
