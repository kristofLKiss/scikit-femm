# WP0 source and repository audit

## Scope and evidence

Audited the complete checkout on 2026-10-20: 2 tracked root files, 12 untracked
Python files under `src/`, 18 untracked Python examples, one TEAM36 PDF and two
PNG outputs. `git status` before WP0 was `main...origin/main`, with the whole
`src/` and `examples/` trees untracked; the first Git commit therefore does not
contain the implementation being audited. New WP0 work is on
`work/wp0-inventory`. No source implementation file was edited.

The import map below is from source imports and example imports. A listed
importer is evidence of an in-repository consumer; absence is not evidence that
an API has no external consumers. Every source implementation file is
therefore retained or redesigned, with no `REMOVE` decisions in WP0.

## Dependency and behavior map

```text
examples ──> Project.geometry ──> geometry primitives
         ├─> Project.src.general ──> shared model/enums
         ├─> Project.src.skfem_problem ──> gmsh, meshio, scikit-fem, geometry, circuits, general
         ├─> Project.src.magnetics ──> skfem_problem, circuits, general, scikit-fem, SciPy
         ├─> Project.src.heat ──> general, scikit-fem
         ├─> Project.src.solver ──> general, scikit-fem
         ├─> Project.src.magnetic_postprocessor ──> general, scikit-fem, SciPy
         └─> Project.src.visu ──> scikit-fem, Matplotlib

Project.src.skfem_problem ──> Project.src.circuits
Project.src.magnetics ──> Project.src.circuits and skfem_problem
Project.src.solver ──> AnalysisDomain only (physics-independent by imports)
```

No package initializer, build configuration, test suite, dependency manifest,
or CI workflow existed at audit start. Imports expect a top-level `Project`
package absent from the checkout. `magnetics.py` imports `skfem_problem.py`,
which imports Gmsh, meshio, plotting, and much of scikit-fem at module import;
this is a dependency-heavy path and creates a cycle-shaped dependency graph
through circuits/general (no direct solver-to-physics cycle found by static
inspection). `src/bin.py` has no in-repository importer, is a top-level
function rather than a class method, and refers to `gmsh` without importing
it; runtime reachability is unproven. It is not removed because external use
is unknown. `heat (3).py` and `visu_as.py` are unimported duplicate/alternate
implementations. `heat (3).py` predates radiation models present in `heat.py`;
`visu_as.py` has a different content hash from `visu.py`. Preserve pending
consumer and behavioral comparison.

Static source also exposes unfinished branches: boundary formats for mixed,
periodic/antiperiodic and airgap conditions raise `NotImplementedError` in
`bin.py`; FEMM-like metadata in `skfem_problem.py` is marked TBI; nonlinear
constitutive interfaces intentionally raise `NotImplementedError` when
subclasses omit methods; and some postprocessor types reject unsupported
domain/geometry combinations. `Solver.__init__` annotates `i_am_impatient`
with undefined name `boold`, but `from __future__ import annotations` postpones
evaluation. These are baseline risks, not changed behavior. Gmsh global model
lifecycle and determinism require runtime tests; static inspection alone does
not establish isolation.

## Per-file classification

For implementation rows, importer references name the actual modules/examples
observed in `rg` results. Proposed destinations are architectural proposals,
not moves approved or performed in WP0. Tests refer to the pending baseline
suite and acceptance work in `roadmap.md`.

| File | Class | Purpose and importers / reachable behavior | Evidence and risk | Proposed destination | Tests |
|---|---|---|---|---|---|
| `src/geometry.py` | REDESIGN | FEMM-like `Node`, `Line`, `CircleArc`, `Sector`, Bezier and `Geometry`; imported by `skfem_problem.py` and all geometry examples. | 558 lines; identity/transform/arc behavior is central; direct public API likely wider than local imports. | `geometry/primitives.py`, `geometry/model.py` | geometry identity, transformations, arc/topology regressions |
| `src/general.py` | KEEP | Shared material/boundary bases, unit and analysis enums; consumed by every physics/core module. | Tiny shared API and widespread imports; no external consumer inventory. | `materials/base.py`, `physics/common.py` | enum/unit and boundary contract smoke tests |
| `src/skfem_problem.py` | REDESIGN | Problem facade, Gmsh CAD/mesh generation, tags, basis and unit conversion; consumed by magnetic/heat classes and examples. | 1,436 lines, direct Gmsh state and broad imports; heavy integration risk. | `problem.py`, `mesh/gmsh_backend.py`, `mesh/tags.py` | deterministic region mapping and representative mesh baselines |
| `src/magnetics.py` | REDESIGN | Constitutive models, magnetic materials/BCs, planar/axisymmetric forms, problem assembly and circuit blocks; used by magnetic examples and TEAM36. | 1,847 lines, wildcard general import, duplicate dependencies and broad physics responsibilities. | `physics/magnetic/{materials,forms,problem}.py` | planar/axisymmetric DC, AC, transient, nonlinear and circuit fixtures |
| `src/heat.py` | REDESIGN | Thermal constitutive models, material/BC models, weak forms, thermal problem assembly. | 1,228 lines; includes radiation behavior absent in `heat (3).py`; used by heat and coupled examples. | `physics/thermal/{materials,boundaries,forms,problem}.py` | steady/transient and temperature-dependent regressions |
| `src/heat (3).py` | REDESIGN | Alternate thermal implementation; no importer found. | 997 lines, near duplicate but not identical. No supported-consumer evidence for removal. | Compare/migrate to `physics/thermal/`; then deprecate by decision | differential API and result comparison with `heat.py` |
| `src/circuits.py` | KEEP | Runtime source values, field circuit ports, lightweight circuit network; consumed by problem/magnetics and circuit examples. | Independent source API and explicit voltage/current convention; saddle system unvalidated. | `coupling/circuits.py` | sign, source schedule, block-system and power-balance cases |
| `src/solver.py` | REDESIGN | Linear solve, frequency/time/sweep stepping, Picard iteration and material-state update; used by all solver examples. | 920 lines; `AnalysisDomain` dependency is generic but responsibilities and convergence need audit. | `solvers/{linear,nonlinear,stepping}.py` | residual, convergence, BE, state-commit and circuit cases |
| `src/magnetic_postprocessor.py` | REDESIGN | Point fields, flux, energy, Maxwell force/torque and Ohmic loss. | Two definitions of `PointFluxDensityPostprocessor` at lines 468 and 583; later binding shadows earlier API. | `post/magnetic/{fields,integrals,forces,losses}.py` | analytic field, energy/power, force contour and axisymmetry cases |
| `src/visu.py` | REDESIGN | Matplotlib rendering, geometry drawing, VTK export and thermal animation; examples import it. | Plotting/animation packages imported with module; solver need not depend on it. | `visualization/` optional extra | headless plot/export smoke tests |
| `src/visu_as.py` | REDESIGN | Alternate visualization implementation; no importer found. | Similar to `visu.py` but distinct hash; external use unknown. | Compare/migrate to optional `visualization/` | output/API comparison before deprecation |
| `src/bin.py` | REDESIGN | Material-restricted Gmsh mesh-field helper appears intended for problem objects. | No local consumer; function is module-level, uses unbound `gmsh`, and several BC formats are explicit `NotImplementedError`. | `mesh/size_fields.py` | Gmsh integration for material restrictions and failure diagnostics |
| `README.md` | KEEP | Project description. | One-line description; public discovery entry point. | root README | packaging/build smoke test |
| `LICENSE` | KEEP | GPL v3 license text. | Existing license; retain in package metadata/distribution. | root LICENSE | distribution metadata check |

## Example and reference inventory

All examples below are imported directly by no other tracked module. Their
script entry points make them manually reachable; most have `__main__` guards.
`legacy_notes.py`, `heattest.py`, and `vers.py` have no such guard and should
not be assumed safe to import. No example is removed because examples are
documented application surface and may be copied by users.

| File | Class | Purpose / reachability | Risk and proposed destination | Tests |
|---|---|---|---|---|
| `examples/magnetics/legacy_notes.py` | KEEP | Notes and retired snippets; no production importer. | Import safety unclear; retain as historical notes under `examples/archive/` after review. | Ensure it is excluded from automated imports. |
| `examples/magnetics/solenoid/annulus.py` | KEEP | Arc-based planar annulus and flux-line example; main guarded. | Exercises arcs/plotting; keep under `examples/magnetics/`. | Geometry and analytic annulus comparison. |
| `examples/magnetics/solenoid/heattest.py` | KEEP | Wildcard-import heat/solver scratch driver; unguarded. | Import side effects/dependency assumptions; label as scratch or archive. | Manual smoke only after import cleanup. |
| `examples/magnetics/solenoid/heat_solenoid_example.py` | KEEP | Transient thermal example; main guarded. | Tests time stepping/thermal BCs. | Thermal analytical transient. |
| `examples/magnetics/solenoid/solenoid.py` | KEEP | Basic solenoid magnetic model; main guarded. | Canonical linear magnetics example. | Linear planar/axisymmetric field comparison. |
| `examples/magnetics/solenoid/solenoid_circuit_compare.py` | KEEP | Current-driven field-circuit comparison and point probes; main guarded. | Circuit signs and coupled block convention. | Circuit and energy/power balance. |
| `examples/magnetics/solenoid/solenoid_frqdomain_nonlinear.py` | KEEP | Frequency-domain nonlinear iron solenoid; main guarded. | Nonlinear Picard and AC convention. | Harmonic/nonlinear small mesh. |
| `examples/magnetics/solenoid/solenoid_nonlinear_iron_circuit_current.py` | KEEP | Nonlinear iron plus current-driven circuit and diagnostics; main guarded. | Circuit/constitutive interaction. | Circuit saddle-point baseline. |
| `examples/magnetics/solenoid/solenoid_w_core.py` | KEEP | Solenoid with iron core and material diagnostics; main guarded. | Material labeling and nonlinear response. | B-H field comparison. |
| `examples/magnetics/solenoid/TEAM32.py` | KEEP | TEAM32 geometry and waveform utilities; main guarded. | Legacy benchmark-specific code. | Benchmark geometry/output checks. |
| `examples/magnetics/solenoid/team36.py` | KEEP | TEAM36 material/geometry and separate EM/thermal problem builders; main guarded. | Reusable setup mixed with benchmark definitions. | TEAM36 mesh/material table comparison. |
| `examples/magnetics/solenoid/team36_full_coupled.py` | KEEP | Early weakly coupled TEAM36 transient; main guarded. | Superseded variants still may have consumers. | Compare against frozen coupled metrics. |
| `examples/magnetics/solenoid/team36_full_coupled_v0.py` | KEEP | Earlier large coupled TEAM36 solver and transfer logic; main guarded. | 2,300+ lines of experimental behavior. | Coupling/transfer convergence and power balance. |
| `examples/magnetics/solenoid/team36_full_coupled_v2.py` | KEEP | Later coupled TEAM36 variant; main guarded. | Duplicate evolving implementation. | Compare histories with chosen benchmark. |
| `examples/magnetics/solenoid/team36_problem_setup.py` | KEEP | TEAM36 reusable geometry and problem setup helpers; main guarded. | Candidate source for reusable builder extraction. | Geometry and subdomain labeling. |
| `examples/magnetics/solenoid/time_domain_solenoid_test.py` | KEEP | RL voltage-step and transient solenoid diagnostics; main guarded. | Imports stale `Project_quicksave0527` path and writes/plots outputs. | Backward Euler versus analytic RL history. |
| `examples/magnetics/solenoid/vers.py` | KEEP | Prints installed metadata for a `Project` distribution. | Import-time output and stale package name; archive after packaging decision. | Packaging metadata test. |
| `examples/magnetics/TEAM/TEAM36/team36_full_coupled_v3_3.py` | KEEP | Current annotated TEAM36 weakly coupled EM/thermal transient; main guarded. | Primary WP7 candidate; includes mesh transfer and assumptions. | Coupled transient and reference metrics. |
| `examples/magnetics/solenoid/team36_em_geometry.png` | KEEP | Generated EM geometry illustration. | Binary generated artifact; no provenance metadata. | Regeneration comparison if retained. |
| `examples/magnetics/solenoid/team36_heat_geometry.png` | KEEP | Generated thermal geometry illustration. | Binary generated artifact; no provenance metadata. | Regeneration comparison if retained. |
| `examples/magnetics/TEAM/TEAM36/TEAM36.pdf` | KEEP | Local TEAM36 benchmark specification. | PDF text extraction tool unavailable in this environment; geometry/tables are not reconciled yet. Do not treat example assumptions as benchmark values. | Human/table transcription check and automated parameter reconciliation. |

## Public API inventory (observed names)

This is a provisional source-level inventory; there is no `__all__`, package
initializer, or published API declaration. The consuming-example imports are
the best available evidence.

* Geometry: `Node`, `Line`, `CircleArc`, `Sector`, `CubicBezier`, `Geometry`.
* Shared model: `AutoMeshOption`, `Material`, `Boundary`, `BoundaryModel`,
  `LengthUnit`, `FemmFields`, `AnalysisDomain`.
* Problem/mesh: `skFemProblem`, `get_si`, `skfem_node`, `skfem_blocklabel`,
  `skfem_segment`, `skfem_arc`.
* Magnetic: `MagneticConstitutiveModel`, `LinearIsotropicModel`,
  `LinearOrientedModel`, `LosslessBHCurveModel`, `PreisachModel`,
  `ComplexLinearModel`, `FEMMNonlinearHysteresisBHModel`,
  `Team36TemperatureMagneticModel`, `MagneticMaterial`, magnetic boundary
  models, `MagneticProblem`, `MagneticVolumeIntegral`.
* Thermal: `ThermalConstitutiveModel`, `ConstantThermalModel`,
  `TemperatureDependentThermalModel`, `HeatMaterial`, thermal boundary
  models, `HeatProblem`.
* Circuits: `SourceKind`, `CircuitSource`, `CurrentSource`, `VoltageSource`,
  `FieldCircuit`, `CircuitNetwork`, `evaluate_runtime_value`.
* Solver/post: `Solver`, `Postprocessor`, `PointValuePostprocessor`,
  `PointFluxDensityPostprocessor` (duplicate definition), energy/flux/force/
  torque/loss postprocessors and `PostprocessorSet`.
* Visualization: plotting, geometry drawing, VTK export and animation helpers.

## Decision gates and unresolved evidence

WP0 does not choose a new weak form, mesh-interface method, moving-band model,
or compatibility break. Before those choices, obtain reference runs and settle
the target APIs. Before removing duplicate or unreferenced files, inspect Git
history once implementation is committed and ask for supported external
consumer evidence. Python is available by absolute path. The initial
environment exposed distribution metadata for meshio and Gmsh without their
importable modules/native library; a workspace-local meshio install restored
meshio imports, but the Gmsh 4.14.1 Python wheel contains no native library.
The only local Gmsh API source is 5.0.0 and fails against the absent native
library. Thus Gmsh mesh generation remains unavailable. A workspace-local
pypdf install enabled extraction of the TEAM36 PDF; reconciliation is recorded
in `baseline.md`.

## References consulted in WP0

* Local benchmark source: `examples/magnetics/TEAM/TEAM36/TEAM36.pdf`, all 11
  pages extracted using pypdf 6.21.1; DOI 10.3233/JAE-162249.
* Local Gmsh API source: `D:\Code\gmsh\api\gmsh.py`. It reports version
  5.0.0, while the installed Gmsh Python API metadata reports 4.14.1. A call to
  `gmsh.is_initialized()` reached an absent native symbol, confirming the
  source and runtime library mismatch.
* scikit-fem 11.0.0 public API exercised by the tests: `MeshTri.init_tensor`,
  `Basis`, `BilinearForm`, `asm`, `condense` and `solve`. No dependency source
  was copied or modified.
* Official Gmsh SDK and manual checked:
  <https://gmsh.info/bin/Windows/> and
  <https://gmsh.info/doc/texinfo/gmsh.html>.
