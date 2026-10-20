# Migrated package architecture (WP0.5)

## Current package layout

The former `src/` modules now live inside the installable `scikit_femm` package.
WP0.5 moved modules and imports only: equations, constitutive laws, mesh
generation choices, solver iteration methods, TEAM36 inputs, and numerical
parameters were preserved.

```text
scikit_femm/
├── core/general.py                 units, domain enums, base material/boundary contracts
├── geometry/primitives.py          FEMM-like geometry primitives and model containers
├── mesh/problem.py                 compatibility problem facade, OCC, mesh tags and scikit-fem conversion
├── mesh/size_fields.py             existing Gmsh material mesh-field helper
├── physics/magnetic/problem.py     magnetic models, planar/axisymmetric forms, assembly
├── physics/thermal/problem.py      thermal models, forms, problem and boundary assembly
├── coupling/circuits.py            sources, field ports and circuit-network blocks
├── solvers/solver.py               linear/nonlinear solves and frequency/time stepping
├── post/magnetic.py                magnetic evaluators, integrals, forces and losses
├── visualization/plotting.py       plotting, export and temperature animation
└── legacy/                         unimported alternative thermal/visualization modules
```

The legacy alternatives are kept as source snapshots in `scikit_femm.legacy`;
examples were migrated to the main package modules. This is not an endorsement
of their public API and they are not included by package star exports. No
production formulation was removed.

## Actual dependency graph

```mermaid
graph TD
  core[core.general] --> geom[geometry.primitives]
  core --> mesh[mesh.problem]
  geom --> mesh
  circuits[coupling.circuits] --> mesh
  core --> magnetic[physics.magnetic.problem]
  circuits --> magnetic
  mesh --> magnetic
  core --> thermal[physics.thermal.problem]
  core --> solver[solvers.solver]
  magnetic --> post[post.magnetic]
  thermal --> solver
  magnetic --> solver
  viz[visualization.plotting] --> examples[examples and TEAM36]
  mesh --> examples
  magnetic --> examples
  thermal --> examples
  circuits --> examples
  solver --> examples
  post --> examples
```

`mesh.problem` remains a broad legacy facade and imports Gmsh, meshio,
scikit-fem, SciPy and Matplotlib. The current solver imports the shared domain
enum, not physics modules. Magnetic problem imports mesh and circuit modules;
the mesh module imports circuit definitions, so this dependency is directional
and importable, but still represents coupling knowledge that later work may
separate. Gmsh remains process-global; its current lifecycle finalizes a
previous session before creating new geometry and finalizes after mesh export.
Exception-safe lifecycle ownership is not addressed in WP0.5.

## Installable public API inventory

| Public module | Current public entry points |
|---|---|
| `scikit_femm.geometry` | `Geometry`, `Node`, `Line`, `CircleArc`, `Sector` and existing geometry helpers |
| `scikit_femm.core` | `Material`, `Boundary`, `BoundaryModel`, `AnalysisDomain`, `LengthUnit`, `AutoMeshOption`, `FemmFields` |
| `scikit_femm.mesh` | `skFemProblem`, mesh-related FEMM node/label classes, `get_si`, `apply_material_mesh_fields` |
| `scikit_femm.physics.magnetic` | magnetic materials/constitutive models, boundary models, `MagneticProblem` and existing formulation helpers |
| `scikit_femm.physics.thermal` | thermal materials/models, `HeatProblem`, thermal weak-form helpers |
| `scikit_femm.coupling` | `CurrentSource`, `VoltageSource`, `FieldCircuit`, `CircuitNetwork` |
| `scikit_femm.solvers` | `Solver` |
| `scikit_femm.post` | magnetic point evaluators, energy/flux/force/torque/loss postprocessors |
| `scikit_femm.visualization` | geometry/field plotting, export and thermal-history animation |

The migration does not retain old `Project.*` import paths. All tracked Python
examples now import `scikit_femm`; `rg` checks are part of final validation.
Constructor compatibility within the migrated package is maintained by moving
the original implementations, not rewriting them. Star exports remain broad
in physics modules because the original examples consume multiple constructors
there; an explicit narrow `__all__` is deferred until tested public API
deprecation work is approved.

## Runtime and reproducibility

`pyproject.toml` installs the `scikit_femm*` package and declares bounded
runtime dependencies. Gmsh API and native DLL are pinned to 4.14.1. The PyPI
wheel installed on the captured Windows host contains the Python API but lacks
the matching native DLL, so `scripts/setup-gmsh.ps1` installs the official
4.14.1 Windows SDK into the user's local application data and sets `PATH` and
`PYTHONPATH` in the invoking PowerShell session. Do not load `D:\Code\gmsh`'s
5.0.0 API against that 4.14.1 native DLL.

## Invariants and acceptance criteria

* Preserve the existing planar and axisymmetric weak forms, metric factors,
  DC/frequency/time domains, backward Euler, Picard method and circuit blocks.
* Preserve all TEAM36 benchmark arrays, including the source's 700 °C
  resistivity value `9.50e-6 Ω·m`; do not infer a corrected value from the plot.
* No new meshing algorithm, solver method, physical convention, or TEAM36
  benchmark claim is introduced in WP0.5.
* The package imports from a normal installed distribution; the Gmsh API/DLL
  pair initializes and finalizes; examples and tests import package modules.
* The analytical starter checks and all executable Gmsh-backed integration
  baselines pass with recorded tolerance and limitations.
* A full-resolution TEAM36 comparison, conservation audit, memory profiling,
  exception-safe Gmsh lifecycle, and eight-case matrix remain open where not
  explicitly captured in `baseline.md`.

WP1 and later physical/architectural decisions require separate authorization.
