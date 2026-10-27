# WP8 thermal-front mesh inventory — 2026-10-21

This supplements the complete historical inventories. No source is removed or
moved. Recovery point: `1cef429`; first implementation checkpoint: `dd94862`.

| Source / classification | Purpose, consumers and reachable behavior | Evidence, risk, destination and tests |
|---|---|---|
| `benchmarks/team36_model.py` — KEEP / REDESIGN | Validated optional Cartesian BilletPatch seed layouts, active billet names and adjacency; consumed by fixed/adaptive runners. | Old 345 cases preserved; new layout/tag/quad tests. Default geometry generation order remains unchanged. |
| `benchmarks/team36_run.py` — KEEP / REDESIGN | Dynamic billet names in solve/profile helpers and opt-in adaptive CLI. | Routing and full fixed-mesh regression. No generic weak form changes. |
| `benchmarks/team36_adaptive.py` — KEEP (new) | Accepted-step remeshing, enthalpy transfer, complete variable-mesh checkpoint, restart and explicit solver-cache reset; used by CLI and studies. | Coupled/restart/rejection tests and real frozen-history continuation. Uses memoryless TEAM36 laws; no claim of arbitrary history-dependent material transfer. |
| `benchmarks/team36_front.py` — KEEP (new) | Local radial row monitor and mapping, unchanged external nodes, three physical FE labels, native DOF restriction and complex seeding. | Bernstein and axial-front tests, actual cold/Curie/hot cell counts, full-coil seed checks. Common row counts may over-refine some z ranges. |
| `benchmarks/team36_adaptive_study.py` — KEEP (new) | Point/P0 mu distinction, one-sided curl jumps, frozen refinement, external-history continuation and variable-mesh plots. | Three actual local/fixed EM controls, analytical jump refinement and exported PNG/PDF. Ripple indicators alone are not error estimators. |
| `mesh/remap.py` — KEEP (new) | Rectangular native maps and consistent-tangent enthalpy Galerkin projection; consumed by adaptive runner. | Constant/polynomial/nonlinear cp and planar/axisymmetric conservation. Constant density; source/overlay quadrature mismatch is separately budgeted. |
| `mesh/layered.py` — KEEP (new) | Layered bilinear inverse/native Q2 chart, convex polygon intersections and integration; consumed by remap/front diagnostics. | Analytical complex values/derivatives, overlay volume and enthalpy tests. Requires conforming horizontal layers and convex straight quads. |
| `mesh/sampling.py` — KEEP (new) | Exact convex quad containment and native Q1/Q2 sampling with physical-coordinate inverse; consumed by complex exterior seed. | Stretched/warped polynomial, exterior rejection and 20-turn geometry. Replaces neither conservative heat remap nor an interface method. |
| `examples/magnetics/TEAM/TEAM36/team36_full_coupled_v3_3.py` — KEEP / REDESIGN | Adaptive usage/docs in existing entry point. | CLI tests; original fixed-mesh default remains. |
| `tests/test_curie_remeshing.py` — KEEP (new) | 27 analytic/regression cases covering new behavior and failure semantics. | Full suite 372 passed, zero warnings/skips/failures. Earlier failures and their fixes are recorded in the report. |

Destinations are the listed paths. README, architecture, roadmap, baseline,
design note and [Hungarian per-file report](wp8-report.hu.md) cover all 17 changed
files and explicit limits. The original material tables, all generic physics
weak forms and reference repositories remain unchanged. No remote operation.

---

# WP7 mesh/material follow-up inventory — 2026-10-21

The classifications below supplement the complete historical inventories;
all paths are relative to `scikit_femm/` unless stated otherwise. No file was
removed or moved in this follow-up. The prior implementation is recoverable
at `0dfe84b`; the implementation checkpoint is `72b10a8`.

| Source / classification | Purpose, consumers and reachable behavior | Evidence, risk, destination and tests |
|---|---|---|
| `materials/mesh_policy.py`, `materials/__init__.py` — KEEP / REDESIGN | Add/export optional material-owned GradedMeshPolicy; used by TEAM36 and the Gmsh sizing adapter. Existing policies remain valid. | Invalid growth and SI scaling tests; existing material API suite. Destination unchanged; nonuniform structured-edge grading needs additional local validation. |
| `mesh/graded.py` — KEEP (new) | Gmsh Restrict/Distance/MathEval target fields; called by unstructured backend after transfinite resolution. | Generated tagged triangle/quad tests and full-resolution quality measurements. Mean edge spacing is validated for uniform transfinite distributions. |
| `mesh/unstructured.py`, `mesh/transfinite.py` — KEEP / REDESIGN | Dispatch optional graded path; expose resolved curve counts; explicitly select homogeneous triangle/quad import. | Old 10 mm sizing alias is corrected only for new graded path. Existing mesh regressions and new native Q2 coupled runs pass; mixed element families still fail explicitly. |
| `mesh/trace.py`, `mesh/conforming.py` — KEEP / REDESIGN | Exact straight-edge reference chart for native quad value traces; interface construction consumes it. | Stretched SI Q2 trace and existing orientation/flux tests; shared-DOF tolerance is preserved. Curved geometric charts are outside this adapter. |
| `mesh/quality.py` — KEEP (new) | Triangle/quad angle, Jacobian, aspect, valence and neighbor-area diagnostics, consumed by TEAM36 review. | Full-mesh metrics and synthetic meshes; geometry indicators do not estimate physical discretization error. |
| `benchmarks/team36_model.py` — KEEP / REDESIGN | Scenario-owned paper A/B magnetic and thermal laws, selected transport providers and mesh selectors; consumed by run/review/example. | Independent forward/inverse equations, low-field and Curie checks, short A/B coupling. Literal article formulas retained; harmonic energy-equivalent curve transformation is not inferred. |
| `benchmarks/team36_paper_data.py` — KEEP (new) | Approximate figure digitization, source hash, pixel calibration and transport samples; consumed by scenario laws/plots. | Pixel reconstruction, integral and hash checks. Source uncertainty and 0–1200 Celsius support are explicit; no runtime image dependency. |
| `benchmarks/team36_run.py`, `team36_assessment.py`, `team36_plots.py`, `team36_study.py` — KEEP / REDESIGN | Selected providers, CLI/checkpoint compatibility, model-aware assessment/plots and native Q2 evaluation. | Existing legacy results and exports retained; new short full-resolution run and complex Q2 interpolation pass. Triangles used for quad point lookup do not replace native FE interpolation. |
| `benchmarks/team36_review.py` — KEEP (new) | Reproducible mesh/material and frozen-temperature interventions; run as diagnostic CLI and by tests. | Eighteen converged EM solves at 0/19/62.5 s; exact requested T and independently seeded A. Medium mesh is not a substitute for full-resolution transient validation. |
| `examples/magnetics/TEAM/TEAM36/team36_full_coupled_v3_3.py` (repository root) — KEEP / REDESIGN | Thin problem entry point reexports article models and selects paper-a/paper/quad/graded defaults. | Same parameter combination executed at full resolution through 0.2 s; package API retains legacy defaults for baseline recovery. |
| `tests/test_team36_review.py` (repository root) — KEEP (new) | 23 analytical, geometry, mesh, material, checkpoint and diagnostic cases. | Complete suite: 345 passed, zero warnings/skips/failures, 140.51 s. Initial pre-asymptotic layer-test failure and corrected refinement coverage are recorded without changing reference thresholds. |

Architecture, baseline and roadmap supplements describe the actual reachable
paths. The complete 24-file change log, individual motivations, evidence and
remaining risks are in [the Hungarian report](wp7-mesh-material-report.hu.md).
Generic magnetic/thermal weak forms and original TEAM36 tables were not changed.
Reference repositories and the supplied article images remain read-only.

---

# WP6 authoritative inventory supplement — 2026-10-20

See [every-source inventory](wp6-source-inventory.md) for the complete current
classification, static consumers, reachability, risk, destination and tests.
Material/base, magnetic/thermal materials-boundaries-forms, reusable TEAM36 data
and volume transfer are extracted without changing physical definitions/data.
Three duplicate/comment-only files are explicitly retired, unreachable nested
mesh assembly and a shadowed duplicate geometry method are removed. The public
physics constructors remain; consumers migrate away from accidental exports.
Evidence, fingerprints, packaging and all test outcomes are in wp6-packaging.md;
the per-file Hungarian report covers all changes since 3517569. The full suite
passes 285 tests with zero warnings under -W error. Earlier audit sections are
historical observations, preserved for traceability.

---

Historical design/audit and measured milestone records follow.

# Source and repository audit through WP4 stationary electrostatics

## Scope, repository state and preserved source

The full original working tree, including all `src/` modules, examples,
TEAM36.pdf, and initial WP0 records, was captured before migration in local
commit `fd54099` (`Preserve legacy implementation and WP0 audit`). The WP0.5
migration and accepted WP1 were checkpointed before the current
`work/wp2-interfaces` branch. All checkpoints are local and none have been
pushed. The preservation commit is
the point of recovery for the complete unmodified original implementation.

This audit accounts for every Python source file in the migrated package,
examples and tests as enumerated by `rg --files -g '*.py'`. `KEEP`, `REMOVE`,
and `REDESIGN` classify behavior and repository role; a `REDESIGN` classification
does not mean a physical formulation was changed. No production source is
removed. The old `src/` paths are represented as moves to the package; the two
alternate modules are moved to `scikit_femm/legacy/` pending future behavior
and consumer review. Local absence of an importer is not evidence that external
consumers do not exist.

## Dependency graph and findings

```text
examples/tests
  ├── geometry.primitives ──> mesh.problem <── core.general
  ├── physics.magnetic.problem ──> mesh.problem, core.general, coupling.circuits
  ├── physics.thermal.problem ──> core.general
  ├── coupling.circuits ──> mesh.problem (circuit type use)
  ├── solvers.solver ──> core.general
  ├── post.magnetic ──> core.general
  └── visualization.plotting ──> geometry/mesh/physics result objects
```

`mesh.problem` is still the broad legacy facade for geometry-to-OCC, meshing,
physical tags, unit conversion and scikit-fem conversion. Magnetic problem
imports mesh and circuit modules; mesh imports circuit definitions. The solver
imports only `AnalysisDomain` from common code, so no direct solver/physics
cycle was found. All migrated package imports, including `scikit_femm.mesh`
and both physics packages, executed successfully. Gmsh APIs are imported at
mesh-module import time, but native initialization is explicit. `create_gmsh_geometry`
finalizes any already initialized Gmsh session, initializes a model, and mesh
export normally finalizes it. Error-path lifecycle isolation remains an open
risk.

Other findings from the original source review:

* `magnetic_postprocessor.py` had two definitions of
  `PointFluxDensityPostprocessor`; the later class shadows the earlier name.
  Both implementations remain in moved `post/magnetic.py`; no consolidation
  was attempted.
* Original `bin.py` mesh helper was module-level and referenced `gmsh` without
  importing it; the migrated `mesh/size_fields.py` now imports the dependency,
  preserving the helper's apparent intended use.
* Original `heat (3).py` and `visu_as.py` are distinct alternatives without
  local importers. They are retained in `legacy/`; unsupported external use is
  not assumed away.
* Existing TODO/unreachable work remains: mixed/periodic/airgap boundary paths
  raise `NotImplementedError`; multiple FEMM metadata fields are marked TBI;
  abstract constitutive methods fail if subclasses omit them; selected
  postprocessors reject unsupported domains. `Solver`'s postponed annotation
  for `i_am_impatient` names undefined `boold`. None were behavioral migration
  edits.
* Gmsh global state remains shared across runs. The 4.14.1 Windows SDK was
  installed and verified for this environment; the sibling Gmsh API 5.0.0 was
  not used as a runtime or modified.

## Per-file source classification

| Current file (original source) | Class | Purpose, observed importers/reachability and risks | Proposed/current destination | Evidence and tests |
|---|---|---|---|---|
| `scikit_femm/geometry/primitives.py` (`src/geometry.py`) | REDESIGN | Nodes, lines, arcs, sectors, Bezier primitives and geometry containers; imported by mesh and geometry examples. Identity, arc and transform semantics remain sensitive. | `scikit_femm.geometry` | Used in Gmsh magnetic/thermal/TEAM36 runs; dedicated geometry regression suite remains due. |
| `scikit_femm/core/general.py` (`src/general.py`) | KEEP | Units, domains, material and boundary base models; used by mesh, physics, solver and examples. | `scikit_femm.core` | Enum/unit and circuit test. |
| `scikit_femm/mesh/problem.py` (`src/skfem_problem.py`) | REDESIGN | Problem facade, CAD, fragments, labels, mesh generation/import and SI conversion. | `scikit_femm.mesh.problem`; later separate mesh layers only with authorization | Actual Gmsh meshes created by circuit, heat and TEAM36 tests. Gmsh lifecycle and stable identities remain risks. |
| `scikit_femm/physics/magnetic/problem.py` (`src/magnetics.py`) | REDESIGN | Constitutive models, magnetic BCs, planar/axisymmetric forms, magnetic problem and circuit assembly. | `scikit_femm.physics.magnetic` | Imports and TEAM36 harmonic case run; independent analytical planar, nonlinear and loss balances remain open. |
| `scikit_femm/physics/thermal/problem.py` (`src/heat.py`) | REDESIGN | Thermal models, materials, weak forms, boundary/problem assembly and transient inputs. | `scikit_femm.physics.thermal` | Production planar patch and axisymmetric backward-Euler integration baseline. |
| `scikit_femm/legacy/heat_alternative.py` (`src/heat (3).py`) | REDESIGN | Distinct alternative thermal source; no importer identified; may lack newer radiation support. | Retained in `scikit_femm.legacy` | Source hash preserved in pre-migration commit; no migration-equivalence test yet. |
| `scikit_femm/coupling/circuits.py` (`src/circuits.py`) | KEEP | Current/voltage source schedules, field ports and network blocks. | `scikit_femm.coupling` | Runtime sign/schedule checks and magnetic current equivalence test. Full block residual/power balance remains open. |
| `scikit_femm/solvers/solver.py` (`src/solver.py`) | REDESIGN | Linear solve, Picard/nonlinear iteration, frequency and BE transient stepping, material state handling. | `scikit_femm.solvers` | Thermal BE and TEAM36 coupled example execute; residual, state-commit and convergence-criterion audit remains open. |
| `scikit_femm/post/magnetic.py` (`src/magnetic_postprocessor.py`) | REDESIGN | Point fields, flux density, energy, force/torque and loss postprocessors; duplicate class name exists. | `scikit_femm.post` | Imports and circuit example probes execute. Analytical force/loss comparisons remain open. |
| `scikit_femm/visualization/plotting.py` (`src/visu.py`) | REDESIGN | Matplotlib plots, geometry drawings, export and animations. | `scikit_femm.visualization` | Imports and API retained; no headless visual baseline run. |
| `scikit_femm/legacy/visu_alternative.py` (`src/visu_as.py`) | REDESIGN | Alternate visualization implementation; no importer identified. | Retained in `scikit_femm.legacy` | Source retained; behavioral comparison not performed. |
| `scikit_femm/mesh/size_fields.py` (`src/bin.py`) | REDESIGN | Gmsh material mesh-field helper. | `scikit_femm.mesh` | Now imports Gmsh explicitly. Material restriction/transition mesh output not exercised in WP0.5. |
| `scikit_femm/__init__.py` (new) | KEEP | Distribution version and top-level package. | `scikit_femm` | Imported successfully. |
| `scikit_femm/core/__init__.py` (new) | KEEP | Common API exports. | `scikit_femm.core` | Imported successfully. |
| `scikit_femm/geometry/__init__.py` (new) | KEEP | Geometry API exports. | `scikit_femm.geometry` | Imported by migrated examples. |
| `scikit_femm/mesh/__init__.py` (new) | KEEP | Mesh facade and size-field exports. | `scikit_femm.mesh` | Import and Gmsh workflows executed. |
| `scikit_femm/physics/__init__.py` (new) | KEEP | Physics namespace. | `scikit_femm.physics` | Imported successfully. |
| `scikit_femm/physics/magnetic/__init__.py` (new) | KEEP | Magnetic public exports. | `scikit_femm.physics.magnetic` | Imports and TEAM36 solver executed. |
| `scikit_femm/physics/thermal/__init__.py` (new) | KEEP | Thermal public exports. | `scikit_femm.physics.thermal` | Imports and heat solver executed. |
| `scikit_femm/coupling/__init__.py` (new) | KEEP | Circuit public exports. | `scikit_femm.coupling` | Import and circuit integration test. |
| `scikit_femm/solvers/__init__.py` (new) | KEEP | Solver facade export. | `scikit_femm.solvers` | Import and transient tests. |
| `scikit_femm/post/__init__.py` (new) | KEEP | Postprocessing exports. | `scikit_femm.post` | Imports and sampled magnetic fields. |
| `scikit_femm/visualization/__init__.py` (new) | KEEP | Optional-facing visualization exports. | `scikit_femm.visualization` | Import smoke test. |
| `tests/test_baseline.py` | KEEP | Analytical, circuit, thermal and coupled executable regression tests. | `tests/` | 6 passed with Gmsh 4.14.1. |

### Example and benchmark Python inventory

All files below import or execute manually; no example was deleted. Migrated
package imports are based on direct import inspection. Smoke reachability for a
script was not inferred solely from its existence.

| File | Class | Purpose, consumer/reachability, risk and evidence | Destination/tests |
|---|---|---|---|
| `examples/magnetics/legacy_notes.py` | KEEP | Historical scratch notes, no package consumer; importing may execute snippets. | Retained as examples archive material; not auto-imported. |
| `examples/magnetics/solenoid/annulus.py` | KEEP | Annulus/arc magnetic and visualization example; main-guarded. | Existing example path; arc-specific regression remains open. |
| `examples/magnetics/solenoid/heat_solenoid_example.py` | KEEP | Axisymmetric transient heat problem and plotting; imports thermal, mesh, solver, visualization. | Gmsh-backed BE baseline exercised via its build function. |
| `examples/magnetics/solenoid/heattest.py` | KEEP | Scratch wildcard-import thermal driver; unguarded. | Retained; avoid automated import due side effects. |
| `examples/magnetics/solenoid/solenoid.py` | KEEP | Basic magnetic solenoid driver. | Retained; no direct run in WP0.5. |
| `examples/magnetics/solenoid/solenoid_circuit_compare.py` | KEEP | Axisymmetric impressed-J/circuit-current equivalence and point probes. | Gmsh-backed regression asserts field and current equivalence. |
| `examples/magnetics/solenoid/solenoid_frqdomain_nonlinear.py` | KEEP | Frequency-domain nonlinear magnetic solenoid. | Retained; nonlinear Picard baseline remains due. |
| `examples/magnetics/solenoid/solenoid_nonlinear_iron_circuit_current.py` | KEEP | Nonlinear iron plus circuit current. | Retained; nonlinear saddle block remains uncharacterized. |
| `examples/magnetics/solenoid/solenoid_w_core.py` | KEEP | Core/coil magnetic variant. | Retained; no direct execution. |
| `examples/magnetics/solenoid/TEAM32.py` | KEEP | TEAM32 benchmark/example. | Retained; no direct execution. |
| `examples/magnetics/solenoid/team36.py` | KEEP | TEAM36 model setup/driver. | Retained; downstream coupled v3.3 is exercised at reduced mesh. |
| `examples/magnetics/solenoid/team36_full_coupled.py` | KEEP | Coupled TEAM36 iteration. | Retained, not an importer of v3.3; no direct execution. |
| `examples/magnetics/solenoid/team36_full_coupled_v0.py` | KEEP | Historical coupled TEAM36 version. | Retained as explicit versioned source; no direct execution. |
| `examples/magnetics/solenoid/team36_full_coupled_v2.py` | KEEP | Historical coupled TEAM36 version. | Retained as explicit versioned source; no direct execution. |
| `examples/magnetics/solenoid/team36_problem_setup.py` | KEEP | TEAM36 geometry/problem setup helpers. | Retained; v3.3 has its own setup; no deletion on overlap. |
| `examples/magnetics/solenoid/time_domain_solenoid_test.py` | KEEP | Magnetic time-domain solenoid and energy probe. | Retained; analytical BE/RL comparison remains due. |
| `examples/magnetics/solenoid/vers.py` | KEEP | Environment/version diagnostic script. | Retained; manually reachable only. |
| `examples/magnetics/TEAM/TEAM36/team36_full_coupled_v3_3.py` | KEEP | Current TEAM36 harmonic EM plus staggered thermal model. | Reduced-mesh end-to-end regression passes; full reference comparison remains open. |

## Non-source tracked files

| File | Class | Purpose and evidence | Destination / checks |
|---|---|---|---|
| `README.md` | KEEP | User install, Windows Gmsh setup, package overview, links to WP0 docs. | Root; commands document Python test workflow. |
| `LICENSE` | KEEP | GPL-3.0-or-later licensing. | Root; metadata matches. |
| `pyproject.toml` | REDESIGN | Distribution/dependency/build/test configuration. | Root; `scikit_femm*` package discovery; wheel build and install checked. |
| `scripts/setup-gmsh.ps1` (new) | KEEP | Installs matching official Gmsh SDK and validates API/native lifecycle. | Windows helper; pinned URL/version; command content reviewed. |
| `docs/refactor/audit.md` | REDESIGN | Full per-file audit and migration mapping. | Updated for the migrated tree. |
| `docs/refactor/architecture.md` | REDESIGN | Current package graph, public modules, constraints and gates. | Updated to actual modules. |
| `docs/refactor/roadmap.md` | REDESIGN | WP sequence and acceptance state. | WP0.5 done; WP1 not started. |
| `docs/refactor/baseline.md` | REDESIGN | Environment, tests/results, TEAM36 cross-check and limitations. | Six tests/results and unresolved cases recorded. |
| `examples/magnetics/TEAM/TEAM36/TEAM36.pdf` | KEEP | Immutable benchmark reference. | Preserved byte-for-byte; contents reviewed for the comparison in `baseline.md`. |
| `examples/magnetics/solenoid/team36_em_geometry.png` | KEEP | Existing example visualization artifact. | Preserved; no automated image assertion. |
| `examples/magnetics/solenoid/team36_heat_geometry.png` | KEEP | Existing example visualization artifact. | Preserved; no automated image assertion. |
| `.gitignore` | KEEP | Ignores bytecode and pytest cache. | Root; prevents generated cache noise. |

## Explicit REMOVE decisions

None. The obsolete physical `src/` paths were moved, not deleted in Git terms;
their full tree is present at `fd54099`. Old `Project.*` import aliases were
not kept because the owner explicitly authorized consumer migration. The two
unimported alternative modules remain under `legacy/` because the local audit
cannot establish that external users do not rely on them.

## WP1 implementation audit and file change record

WP1 moved geometry and Gmsh responsibilities into explicit modules, then added
opt-in material-owned mesh policies after the characterization suite passed.
No file was deleted and no production physical formulation or benchmark input
was changed. `Geometry` was moved from `geometry/primitives.py` to
`geometry/model.py`; `primitives.py` re-exports it. The old
`skFemProblem` facade remains as a compatibility composition of the separated
mesh mixins.

| Path | Classification and exact change | Motivation / evidence | Tests and remaining risk |
|---|---|---|---|
| `scikit_femm/geometry/model.py` | New; canonical `Geometry` container, editing, transforms and topology methods extracted from primitives | Keep model operations separate from point/curve definitions | Transform/arc connectivity tests pass; broader topology cases remain untested |
| `scikit_femm/geometry/primitives.py` | Modified; retains Node/Line/Arc/Sector/Bezier and re-exports `Geometry` | Preserve package consumers while separating responsibilities | Primitive and arc regressions pass |
| `scikit_femm/geometry/entities.py` | New; FEMM node, block-label, segment and arc metadata adapters moved from mesh facade | Separate editable geometry metadata from Gmsh and problem state | Material label and physical-tag integration tests pass; stable IDs following arbitrary OCC fragmentation remain a risk |
| `scikit_femm/geometry/__init__.py` | Modified; exports canonical geometry model, primitives and entity adapters | Define geometry namespace API | Imports used by tests and examples; full third-party consumer inventory is unavailable |
| `scikit_femm/mesh/gmsh_geometry.py` | New; OCC point/curve creation and fragmentation methods extracted from `skFemProblem` | Isolate CAD conversion from problem orchestration | Square, grid and arc CAD integration tests pass; broad fragmented CAD cases remain open |
| `scikit_femm/mesh/tags.py` | New; named physical group and tag mapping extracted from `skFemProblem` | Keep Gmsh physical metadata independent of CAD construction | Material and named arc-boundary tags verified |
| `scikit_femm/mesh/unstructured.py` | New; existing material size fields, mesh generation and scikit-fem import; explicitly handles homogeneous triangles or quads and local Box fields | Separate meshing from geometry and tags; safely consume recombined quad output | Default triangle, quad Basis and skin-region sizing tests pass; mixed element families intentionally error |
| `scikit_femm/mesh/transfinite.py` | New; detects rectangular OCC surfaces, resolves edge count constraints, applies transfinite curves/surfaces and explicit recombination | Implement material-owned structured mesh policies without changing the default route | Four adjacent cells, shared counts and progression grading pass; recognizer is limited to four straight-sided rectangles |
| `scikit_femm/mesh/problem.py` | Modified; now composes CAD, tag, unstructured and transfinite mixins instead of containing these implementations | Reduce geometry/meshing responsibilities in the legacy facade | Existing full suite passes; facade still has unrelated broad solver/problem responsibilities |
| `scikit_femm/materials/mesh_policy.py` | New; MeshPolicy protocol, default constant policy, Box refinement, structured policy, resolution and validation | Put mesh preferences on material as required by WP1 | Legacy default and explicit mesh-policy integration pass; protocol extension compatibility is untested |
| `scikit_femm/materials/__init__.py` | New; public exports for policy API | Stable package import surface | Import and integration suite pass |
| `scikit_femm/core/general.py` | Modified; optional `Material.mesh_policy` annotation/default added | Attach policy while leaving current mesh-size constructor semantics intact | Full suite passes; callers relying on strict dataclass field lists may observe the new optional field |
| `scikit_femm/physics/magnetic/problem.py` | Modified; retains requested `polyord` for matching quadrilateral element selection | Make the requested order available to the mesh importer | Linear quad Basis tested; higher-order Gmsh imports not separately exercised |
| `tests/test_geometry_mesh.py` | New; 8 tests for geometry, arcs, transforms, labels/tags, triangle/quad import and policies | Establish regression evidence before and after the refactor | 8 passed; Gmsh 4.14.1 Windows SDK required for integration tests |
| `docs/refactor/architecture.md` | Modified; records actual WP1 module split, MeshPolicy API, conformity rules, transition-size rationale, APIs, equations and limits | Keep the design aligned with implementation; cites Gmsh and scikit-fem docs | Documentation review plus the tests listed in `baseline.md`; no independent docs linter |
| `docs/refactor/roadmap.md` | Modified; marks WP1 complete, preserves ordered next gates and explicitly states WP2 is not started | Keep package status and acceptance table current | Reviewed against local commits and test outcomes |
| `docs/refactor/baseline.md` | Modified; adds measured WP1 geometry/mesh test outcomes, tolerances, warnings and performance limitation | Preserve WP0 numerical results and append structural coverage | Values correspond to the recorded test run; full numerical baseline gaps remain |
| `docs/refactor/audit.md` | Modified; adds per-file WP1 classification, motivation, evidence and risk ledger | Preserve traceability after geometry/mesh extraction | Cross-checked against `git diff --name-status`; no tracked deletion |

No tracked source files were deleted. No external repository was modified.
The tests check the default material path and representative opt-in paths, not
all legacy geometry combinations. The complete current test results and mesh
tolerance assumptions are recorded in `baseline.md`.

## WP2 conforming stage: source audit and per-file changes

This section records the historical conforming checkpoint `2043478`.
Its pending mortar decision and then-unimplemented features are superseded
by the approved stationary-step ledger below.

WP2 adds an opt-in observation layer around existing shared topology. No
production physics, MeshPolicy implementation, benchmark data or existing
test was edited. There are no moved or deleted tracked files. Before the
implementation, the accepted suite passed 14 cases; after it, 43 cases pass
(29 new), including analytical patches and refinement. No coupling equations
for independent meshes or moving air gaps were implemented. The method
comparison and proposed mortar formulation await the owner's decision.

| Path | Class / modification and purpose | Importers, reachable behavior and evidence | Remaining risks |
|---|---|---|---|
| `scikit_femm/mesh/interface.py` | KEEP; new generator-independent interface kinds, two-sided domain/mesh/frame/facet/node/DOF metadata, geometric trace protocol and polyline implementation, explicit metric and mapping descriptors | Exported by `mesh`; consumed by conforming adapter and new tests. Validates immutable local IDs, chart geometry, scalar phase and planar/axisymmetric measures. | Stationary/moving kinds are descriptors only. Analytic circular geometry is protocol-tested, not an air-gap solver. Legacy package import still loads the existing Gmsh facade. |
| `scikit_femm/mesh/conforming.py` | KEEP; new exact-adjacency adapter, deterministic components and side IDs, common quadrature, sparse trace observation matrices, scalar/complex field and caller-supplied outward-flux diagnostics | Used by new tests via `mesh` exports. 29 tests cover H1 traces, orientation, high order, multiple/closed traces, quads and Gmsh physical material groups. Matrices and global unknown counts remain unchanged. | Straight-sided scalar H1 geometry only; no vector/DG/curved adapter. Rebuild after changing mesh or FE space. Physical flux interpretation belongs to the caller. |
| `scikit_femm/mesh/__init__.py` | KEEP; adds explicit public exports for interface descriptors and conforming observation API | Preserves existing facade imports; full 43-case suite passes. No constructor or prior export was removed. | Existing eager Gmsh/native dependency remains at package import. |
| `tests/test_interfaces.py` | KEEP; new 29 parametrized cases for topology, geometry, continuity, real/complex planar and axisymmetric analytical patches, raw-flux convergence and Gmsh integration | 29 passed, 1 existing warning in 1.19 s. JUnit properties record patch errors and a three-level refinement study; all 14 pre-existing cases also pass. | Does not validate nonmatching variational equations, multiplier stability or rotor motion. |
| `docs/refactor/wp2-interfaces.md` | KEEP; new three-use-case design, equations/assumptions, public API example, source review, method comparison and stationary mortar proposal | Created and checkpointed before implementation; reconciled after validation. The sources are primary papers, official scikit-fem docs and read-only local reference APIs. | Method tradeoffs are design assessments; empirical nonconforming conditioning/accuracy results await method selection and implementation. |
| `docs/refactor/architecture.md` | REDESIGN; adds actual interface modules, dependency edges, public API and conforming/method-decision status | Cross-checked against new modules and their test consumers. | Future interface algorithms remain explicitly deferred. |
| `docs/refactor/baseline.md` | KEEP; preserves prior reference outputs and appends current commands, measured patch errors, tolerances, refinement results and performance limits | Numbers extracted from the successful full-suite JUnit properties: 43 passed, 17 existing warnings in 2.87 s. | Timings are not controlled throughput measurements; prior full-resolution physics coverage gaps remain. |
| `docs/refactor/roadmap.md` | KEEP; marks conforming stage complete and WP2 open at nonconforming selection gate; WP3 unstarted | Matches local design and implementation checkpoints. | WP2 is not represented as fully finished. |
| `docs/refactor/audit.md` | KEEP; appends this per-file classification, evidence, motivations, supported reachability and risk record | Cross-checked against the WP1-to-WP2 Git name/status delta. | No external-consumer inventory beyond the existing accepted compatibility surface. |

All source changes are confined to the target repository. Gmsh SDK 4.14.1 and
meshio 5.3.5 were restored only as temporary test dependencies under `.wp2tmp`;
they and the raw JUnit report are not tracked. The user-provided TEAM36
Markdown/figures directory is untouched. Reference FEMM, Gmsh and scikit-fem
files were read only; no reference implementation was copied or vendored.

## WP2 approved stationary mortar step: per-file audit

The owner explicitly approved implementing the proposed mortar-Lagrange-
multiplier method. Design checkpoint `d9a1cd9` precedes implementation;
`192d6f3` checkpoints the source and tests. The final full suite passed
**79 cases, 17 existing warnings, no skips/failures, in 3.54 s**. All 43
previous tests are unchanged. The 36 new mortar cases and measured errors
are recorded in `baseline.md`; `wp2-mortar.md` specifies equations, source
links, API, assumptions and unsupported cases. No existing physical
formulation, MeshPolicy, benchmark material/input or reference result was
changed. No tracked file was deleted or renamed; common conforming helpers
were extracted to `mesh/trace.py` and re-exported at their prior data paths.

This ledger covers every created/modified file in this step (including the
pre-implementation design document). Classification concerns maintenance role,
not permission to remove a supported public API.

| Path | Classification, precise change and motivation | Consumers / executed validation | Remaining risks |
|---|---|---|---|
| `scikit_femm/mesh/trace.py` | KEEP; new home for `_ordered_components`, `_trace_matrix`, `InterfaceQuadrature`, `FieldTraces`, `FluxBalance` and shared `TraceDiagnostics`, extracted from conforming code to avoid duplicate implementations | Imported by conforming and nonconforming adapters; unchanged 43-case suite passed after extraction; all 79 pass after integration | Shared helpers remain straight-sided scalar trace utilities; no vector/curved adapter |
| `scikit_femm/mesh/conforming.py` | REDESIGN; delegates shared topology/data/integration to `trace.py`, inherits diagnostic mixin and retains prior public data imports; updates adapter docstring | Existing `mesh` exports and all 29 conforming cases remain valid, including high order and distorted quads; full suite passes | Existing eager mesh-facade dependencies remain; no added conforming constraints |
| `scikit_femm/mesh/nonconforming.py` | KEEP; new stationary P1/Q1 independent-boundary adapter, oriented components, coincident geometry/opposite-normal checks, union-break quadrature, sparse traces and physical metric | Public `mesh` constructor consumed by mortar and 36 new tests; P1/Q1 pairings, axisymmetric measure, closed/open traces and independent physical-tagged Gmsh meshes pass | Single connected coincident component, closed canonical start, no high-order/vector/DG/curved geometry or nonidentity mapping |
| `scikit_femm/mesh/__init__.py` | KEEP; exports `StationaryInterface` and `build_stationary_interface` without removing existing exports | New tests use the public imports; full 79-case suite passes | Existing Gmsh-dependent facade import remains |
| `scikit_femm/coupling/mortar.py` | KEEP; new modified-open/periodic-closed multiplier spaces, B/mass blocks, endpoint prolongation, native Dirichlet lifting, sparse saddle assembly/direct solve, rank/gauge checks and residual/jump/work/conditioning diagnostics | Public coupling API consumed by 36 new cases; analytical real/complex thermal and magnetic patches, conservation, ratio 4:5 through 4:32, refinement, endpoint/rank/singular failures pass | No automatic crosspoints, interior trace prescriptions or moving equations; dense diagnostics are opt-in and not a PDE inf-sup proof; nonzero axisymmetric magnetic traction/near-axis and nonlinear/time/circuit mortar orchestration need dedicated validation |
| `scikit_femm/coupling/__init__.py` | KEEP; lazy named mortar exports preserve eager circuit imports and avoid mesh-facade/circuit initialization cycles | New tests import mortar API here; existing circuit and coupled TEAM36 tests pass in the full run | Broad legacy circuit star exports remain; new mortar names use explicit imports |
| `tests/test_mortar.py` | KEEP; 36 new parametrized regression cases with JUnit error/conditioning/refinement properties; no saved mesh fixtures | New cases all pass in the final 79-case run; tolerances, exact solutions, sources and metrics recorded in baseline | Small analytical/integration cases, not full-scale multiphysics or moving-band validation; Gmsh integration needs compatible API/DLL |
| `docs/refactor/wp2-mortar.md` | KEEP; created before code, then reconciled with actual space/endpoint equations, API/migration, source review, test outcomes and limits | Reviewed against implementation and JUnit measurements; design exists in Git before source checkpoint | Documented supported scope only; sources do not establish arbitrary-mesh or nonlinear stability |
| `docs/refactor/wp2-interfaces.md` | KEEP; retains original method comparison; records owner approval and actual stationary implementation, block-to-endpoint reduction, validated harmonic convention and remaining motion limits | Cross-checked against implemented algebra, production-form patch and full suite | Future motion/curved/crosspoint extensions remain explicitly deferred |
| `docs/refactor/architecture.md` | REDESIGN; updates actual modules, dependency graph, public API, lazy coupling imports, trace extraction and stationary/reference-solver boundaries | Cross-checked against source imports and passing public-API consumers | Existing problem/mesh facade still broad; no implicit integration with existing time/nonlinear solver |
| `docs/refactor/roadmap.md` | KEEP; closes approved method-selection gate and records completion of supported stationary step, 79-case evidence and remaining WP2 extensions; WP3 unstarted | Reviewed against owner instruction, local checkpoints and test coverage | Historical full-resolution physics gaps and explicit interface extensions remain open |
| `docs/refactor/baseline.md` | KEEP; preserves previous values; appends actual command/environment, 79-case result, analytical errors, refinement/conditioning tables, tolerances and performance/coverage limits | Values transcribed from final successful JUnit properties; no reference updated to mask a failure | Test wall time is not a scaling benchmark; near-axis/motion/full TEAM36 claims remain excluded |
| `docs/refactor/audit.md` | KEEP; updates title and adds this complete 13-file change/classification/consumer/validation/risk ledger | Checked against `git diff --name-status 2043478` and local checkpoints | External-consumer inventory remains limited to the previously accepted compatibility surface |

Temporary Gmsh SDK 4.14.1, meshio 5.3.5 and raw JUnit files were restored
under the target repository only for validation and are not tracked. The
user-owned `examples/magnetics/TEAM/TEAM36/TEAM36_markdown_with_figures/` is
untouched. Reference FEMM, Gmsh and scikit-fem repositories remain read-only;
no dependency source was copied or vendored. All Git checkpoints are local;
no remote push and no WP3 work occurred.

## WP3 postprocessing: source audit and complete file ledger

The owner authorized the next work package, WP3. Work is on
`work/wp3-postprocessing`; the full pre-WP3 source is recoverable at `79d4496`.
The pre-implementation design/characterization checkpoint is `bac4574` and
implementation checkpoint `136f389`. WP4 is not started. All reference
repositories remain read-only; no remote operation or push was performed.

### Reachability and removal decisions

AST/source inspection found two top-level definitions of
`PointFluxDensityPostprocessor` in `post/magnetic.py`. The second replaced
the first before any external import could use the first by that name; no
alternate binding or local consumer existed. Classify the shadowed definition
REMOVE, with its public name retained by one corrected implementation.
Classify the old finite-difference derivative implementation REDESIGN:
replace it with native FE derivative matrices, retaining constructor fields
and documenting `fd_step` as a validated compatibility argument.

Private `_triangle_areas`, `_element_centers`, `_element_measures` and the
old loss-only mass forms had no supported imports or consumers outside this
module (checked with rg across package/examples/tests). Classify REMOVE as
superseded implementation details: quadrature now supplies triangle/quad
physical measures and the corrected conductor evaluator builds its induced
mass snapshot. Do not infer that all formerly star-exported dependency imports
were public API: the explicit facade preserves every supported postprocessor
constructor, MU0 and adds the new evaluator/report API. No example consumer
requires migration. Source history preserves all replaced bodies.

Intentional postprocessing corrections are backed by analytical tests: correct
axisymmetric Br/Bz, planar energy depth, exact BH antiderivative/constitutive
end behavior, direct quadrature rather than element-RMS nonlinear energy,
gradV/interference/circuit contributions to heat, explicit RMS factor=1, real
BE heat and proper physical volume factors. No field assembly or material
property is changed. Reversible BH energy explicitly rejects unsupported
lossy/history-dependent interpretations rather than inventing a state-free law.

### Per-file modifications, motivations, tests and risks

All 13 paths created/modified relative to `79d4496` are listed below. The
final full run gives **126 passed, 17 existing warnings in 5.21 s**, no skips,
failures or errors. All 79 previous cases are unchanged. The 47 new cases
comprise four public pre-extraction characterizations and 43 analytical cases.
The complete run ledger, including intermediate failures and corrections,
is in `baseline.md`; `wp3-postprocessing.md` records assumptions and migration.

| Path | Classification, exact change and motivation | Consumers / executed validation | Remaining risks |
|---|---|---|---|
| `scikit_femm/post/base.py` | KEEP; new home for existing contracts, collection, facet-basis helper, linear/quadratic evaluations and zero matrix; extracted without mathematical changes | Imported by field/integral/loss/stress modules and compatibility facade; four characterization cases pass before/after, full 126 pass | Legacy generic collection and functionals retain original behavior; no history orchestration added |
| `scikit_femm/post/fields.py` | KEEP; one scalar FE value/curl implementation, sparse direct gradient probes, one-sided cell selection, axisymmetric component/regular-axis corrections and physical measure helper | Public point constructors and new MagneticFieldEvaluator; P1/P2/Q1/Q2, complex fields, axis/boundary/quadrature points, wrong cells and graded quads validated; original Gmsh solenoid baseline passes | No cross-interface smoothing; evaluation side matters; retains isotropic r+1e-10 convention away from axis, without correcting legacy anisotropic assembly |
| `scikit_femm/post/integrals.py` | REDESIGN; moves flux/potential/energy constructors; corrects planar depth, uses exact physical radial measure and exact BH antiderivative/quadrature; adds quadrature-order control and duplicate/overlap guards | Existing examples/facade, analytical energy/flux cases and full suite; planar/axisymmetric linear and reversible BH energy errors measured | Linear energy remains a frozen assembly functional; no dispersive/hysteretic thermodynamic energy; anisotropic Aphi form remains a separate physics issue |
| `scikit_femm/post/losses.py` | KEEP; new E/J reconstruction, solved/imposed/material gradV precedence, current runtime scalar/element arrays, peak/RMS/DC/BE rules, physical volume quadrature, source-work separation and category reports; compatible Ohmic constructor/modes with explicit factor handling | Current/voltage production circuit harmonic power balance, BE storage/dissipation balance, exact DC/varying-radius/graded-Q2 losses, invalid inputs, category/double-count guards pass | No complex/tensor conductivity or inferred winding resistance for sigma=0; no modeled hysteresis heat; general arbitrary-depth/toroidal terminal conventions remain unchanged/unvalidated |
| `scikit_femm/post/stress.py` | KEEP; moves old quadratic force/torque constructors; adds explicit outward contour topology, two-sided air metadata checks, physical metric, axial force and planar harmonic-mask weighted stress with mesh ownership/residual | Lorentz force and nonzero dipole torque on three refinements, contour spread/reversal, translated centers, complex averaging, retained quadratic reference, axial traction and invalid regions/masks pass | Assumes homogeneous source-free air and suitably displaced contours; old wrappers retain assumed-air contract; no moving-band or axisymmetric weighted-volume formulation |
| `scikit_femm/post/magnetic.py` | REDESIGN; replaces monolith with compatibility facade and explicit supported exports; removes shadowed duplicate/private superseded helpers | All tracked solenoid imports remain valid, plus `post` package exports used by tests; original baseline tests unchanged and passing | Incidental dependency imports previously leaked by star import are not a supported API; deliberate corrected outputs documented |
| `tests/test_post_legacy.py` | KEEP; new four-case characterization of public planar point, collection/flux/potential, induced-only loss and closed uniform-field force/torque paths before extraction | 4 passed in 0.51 s before extraction, 4 in 0.48 s after; all included in final run | Characterizes supported planar paths, not the known erroneous old axisymmetric output |
| `tests/test_postprocessing.py` | KEEP; new 43 analytical/regression cases with JUnit field/energy/power/force/torque/refinement properties and explicit error budgets | Final full run passes all cases, including 79 prior cases; intermediate failures resolved without editing accepted reference tests | Force fields are analytical FE interpolation, not a FEMM binary comparison; generated grids stop at 128x128, no large-scale memory study |
| `docs/refactor/wp3-postprocessing.md` | KEEP; new design before code, reconciled with actual modules/API, equations, physical corrections, sources, migration and limits | Checked against constructors, tests, production conventions and primary/read-only references | Explicitly bounded physical support; no implied moving or hysteretic formulation |
| `docs/refactor/architecture.md` | REDESIGN; current post module/dependency/API inventory and compatibility, measure/field/loss/stress ownership | Cross-checked against source imports and passing public consumers | Historical facade breadth and physics/circuit convention issues remain documented |
| `docs/refactor/roadmap.md` | KEEP; marks supported WP3 implemented/validated, lists scope limits and next authorization gate | Matches owner request, local branch/checkpoints and 126-case result | WP4 and unrelated physics repairs require separate work |
| `docs/refactor/baseline.md` | KEEP; preserves accepted values, adds all WP3 run results, commands, errors, convergence, tolerances, physical assumptions and performance limits | Values transcribed from final successful JUnit properties, with intermediate failing runs recorded | Wall time is not a scaling benchmark; full TEAM36 and historical coverage gaps remain |
| `docs/refactor/audit.md` | KEEP; this 13-file classification/change/evidence/risk ledger and explicit symbol migration/removal decision | Checked against `git diff --name-status 79d4496`; no tracked file deletion or rename | External-consumer inventory remains the accepted constructor surface; private implementation bodies recoverable through Git |

There are no tracked file moves/deletions; responsibilities and definitions
were extracted from the existing magnetic module into five focused modules.
`post/__init__.py`, all physics/solver/circuit/mesh sources, prior tests and
TEAM36 inputs are unchanged. User-owned TEAM36 Markdown/figures remain
untouched. Compatible Gmsh SDK 4.14.1 and meshio 5.3.5 were restored under
target `.wp3tmp` solely for validation and are not committed. No reference or
dependency source was copied; no saved mesh fixture was added.

## WP4 stationary electrostatics: complete source/change ledger

The owner authorized the electrostatic base problem, materials/models and
postprocessor. This is the stationary WP4 milestone; frequency/time EQS is
explicitly separate and WP5 is not started. Work is on `work/wp4-electrostatics`.
Pre-change source is recoverable at `57eb0be`; design before implementation is
`9c8429d`, source and tests `98a96c0`. All checkpoints are local; no push.

The entire existing package/example/test import inventory was reviewed against
the prior audit. The reusable scalar probe/metric methods in post.fields had
magnetic-independent behavior and supported importers in integral/loss/stress
modules. Extract them to post.scalar, retain their previous helper bindings
and keep the magnetic curl implementation unchanged. The accepted 126-case
suite passed before and after extraction. No prior constructor, tracked file,
benchmark datum, physical formulation or supported functionality is removed.

New stationary modules use the existing CAD/material-label/MeshPolicy facade,
scikit-fem assembly and a generic sparse direct solve, with no physics-specific
branch in the time/Picard Solver. ElectrostaticMaterial is a core.Material
subclass; its optional mesh_policy belongs to the material. The real static
permittivity contract intentionally rejects complex/nonlinear/history response
until independently formulated. No frequency parameter is added to Poisson's
equation. Equations, SI conventions, sources, API and limitations are in
`wp4-electrostatics.md`.

The final run passed **181 tests, 17 existing warnings in 6.17 s**, no errors,
failures or skips. All 126 prior tests are unchanged, 55 electrostatic cases
are new, and the planar/axisymmetric CLI example was also executed. Intermediate
runs and measured errors are fully recorded in `baseline.md`. This ledger
covers all 18 created/modified paths relative to `57eb0be`.

| Path | Classification, exact modification and purpose | Consumers / executed validation | Remaining risks |
|---|---|---|---|
| `scikit_femm/physics/electrostatic/materials.py` | KEEP; new Material subclass with inherited MeshPolicy, model contract, relative-to-absolute SI permittivity, isotropic/rotated anisotropic/external-table models, real-SPD/range validation | Public physics API and assembler; plate/rotated/Poisson/interface/model/table/snapshot/invalid-value tests pass | Linear history-free dielectric laws only; caller defines table parameter units; no implicit extrapolation, complex or nonlinear response |
| `scikit_femm/physics/electrostatic/boundaries.py` | KEEP; new core.BoundaryModel subclasses for fixed potential, outward dielectric normal D, Robin and floating total charge | Tagged Boundary workflow in assembly, Gmsh examples and analytical boundary/conductor/gauge tests | Exterior facets only; independent conductor traces cannot touch; no periodic/open-transform boundary law |
| `scikit_femm/physics/electrostatic/forms.py` | KEEP; new real tensor Poisson, charge load and Robin bilinear forms with explicit metric | Assembler uses the same forms for planar depth and exact axisymmetric 2*pi*r; plates, source/aniso/Robin and work identities validated | No conduction/displacement time/frequency terms; constitutive coefficients are frozen per element |
| `scikit_femm/physics/electrostatic/problem.py` | KEEP; new stationary geometry-compatible facade, complete material/boundary validation, frozen assembly data, conservative reaction charge, sparse equipotential conductor map, compatibility/gauge checks and explicit solve | All 55 new cases, including P1/P2/Q1/Q2, two-gap floating conductor, disconnected Neumann components and actual Gmsh physical groups; full suite passes | Broad legacy CAD superclass retained; no frequency/time driver, curved geometry validation or large-scale preconditioner; gauge constraints must be supplied explicitly |
| `scikit_femm/physics/electrostatic/__init__.py` | KEEP; public problem/material/model/boundary/result exports | New tests/examples import through this module; all imports execute | No claim of the later EQS API |
| `scikit_femm/solvers/linear.py` | KEEP; new generic sparse direct Dirichlet elimination, singular/finite-input and scaled free-residual checks with immutable vector result | Static facade plus direct real/complex/all-fixed/singular/input tests | No nonlinear/time orchestration or iterative preconditioner; forward-error/conditioning not inferred from small backward residual |
| `scikit_femm/post/scalar.py` | KEEP; extracts scalar validation, point normalization, FE value/gradient maps and physical weights from post.fields; adds generic point result including selected cells | Used by magnetic subclass and static assembler/post; 126 accepted cases pass after extraction, new complex scalar point check passes | One-sided FE gradients, no smoothing or mesh transfer; rebuild after mesh/space mutation |
| `scikit_femm/post/fields.py` | REDESIGN; MagneticFieldEvaluator inherits shared scalar implementation and re-exports old helper bindings; removes duplicated generic methods only | Existing point constructors, integral/loss/stress consumers and all 126 accepted regressions remain valid | Magnetic curl and its already documented axis conventions are unchanged |
| `scikit_femm/post/electrostatic.py` | KEEP; new solved-snapshot V/E/D/density/energy/volume-charge/flux/reaction-charge postprocessor, two-terminal capacitance and Maxwell C matrix without problem mutation | Analytic energy/charge/interface tests, per-material selections, raw flux refinement, two-/three-terminal reciprocity/PSD/work tests and published FEMM reference pass | Reaction labels sharing corner DOFs are ambiguous; raw flux is approximate; capacitance needs charge-free linear dielectric and appropriate electrode/insulation data; no electrostatic force/torque |
| `scikit_femm/post/__init__.py` | KEEP; adds electrostatic post/result/matrix exports and updates package description | Public post imports used by tests/example; full suite shows no import cycle | Existing magnetic facade exports remain broad |
| `tests/test_electrostatic.py` | KEEP; new 55 parametrized analytical/reference/invalid-input cases and JUnit field/capacitance/conservation/refinement properties | Final 181-case full suite passes; 3 initial near-cancelled-D component-normalization failures corrected to vector-norm assessment with unchanged 1e-11 criterion | Small/reference meshes only; published FEMM comparison uses independent mesh and no FEMM binary; no EQS relaxation/RC validation yet |
| `examples/electrostatic/capacitor.py` | KEEP; new executable SI planar/circular-plate construction and JSON reporting of C/W/Q/balance/residual | CLI executed for both geometries; two example import tests pass | Ideal plates with insulating side walls; not a fringing/open-boundary approximation |
| `README.md` | KEEP; replaces outdated WP0.5-only status, documents static feature/import/solve workflow and executable example, links full assumptions | Example command executed; API imports exercised in tests | Requires existing compatible Gmsh/dependency setup due broad CAD facade imports |
| `docs/refactor/wp4-electrostatics.md` | KEEP; new pre-code equations/assumptions/source links/architecture/acceptance plan, reconciled with implemented API, units, results and limits | Checked against actual forms, tests and read-only references | Later EQS/nonlinear/open/force formulations remain outside this milestone |
| `docs/refactor/architecture.md` | REDESIGN; current static module/dependency/public API inventory, Material/MeshPolicy ownership, probe extraction and independent stationary solve path | Cross-checked with imports and all public consumers | No wholesale generic facade/solver rewrite; legacy import breadth remains |
| `docs/refactor/roadmap.md` | KEEP; marks stationary milestone validated, retains separate later EQS steps and explicit WP5 gate | Matches owner instruction and measured acceptance coverage | Full WP4 EQS scope is not falsely marked complete |
| `docs/refactor/baseline.md` | KEEP; preserves previous references, appends all WP4 runs/commands/versions, 181-case result, measured errors, refinement and reference/CLI output | Values transcribed from final JUnit properties and actual CLI output; original tests unchanged | Test wall time is not a speedup/memory benchmark; full TEAM36 and historical coverage gaps remain |
| `docs/refactor/audit.md` | KEEP; this full 18-file classification/consumer/change/validation/risk ledger, with extraction and scope decisions | Cross-checked against `git diff --name-status 57eb0be` and local checkpoints | External consumers of incidental private internals are not newly promised; supported helper aliases remain available |

No tracked file was deleted or renamed; generic methods moved inside the module
architecture. Material laws/weak forms for magnetics and thermal physics, circuit
equations, the time/Picard Solver, geometry/meshing, MeshPolicy and mortar files
are unchanged. TEAM36 inputs, its 2.48e7 J reference and user-owned Markdown/
figures are untouched. Compatible Gmsh SDK 4.14.1 and meshio 5.3.5 were restored
temporarily under target `.wp4tmp`; no dependency/reference source is vendored.
Reference FEMM/scikit-fem/Gmsh source was read only; consulted files/functions
are identified in the design note. No saved mesh fixture or remote Git operation.
# WP5 audit supplement — 2026-10-20

`solvers/solver.py`: REDESIGN completed for residual convergence, transactional
history, full circuit unknowns and optional Newton/hybrid; all Solver consumers
retain their constructor. Failure continuation is deliberately removed because
it violated accepted-state invariants. `solvers/linear.py`: KEEP with iterative
methods and matrix restrictions. `solvers/nonlinear.py`: new KEEP internal
numerical kernels, imported by Solver and regression tests. Magnetic problem's
new runtime hook prevents complex mass being cast to real after a DC setup.
`tests/test_solvers.py`: KEEP (39 new analytical/physical/control cases).
TEAM36 baseline now tests nonlinear tolerance convergence; its original
observations remain documented. Full evidence and per-file risks are in
`wp5-solvers.md`; 220 tests passed. No legacy source was deleted in WP5.

# WP4 EQS audit supplement

All new EQS source files are KEEP, with call sites and tests recorded in
`wp4-eqs.md`. The shared potential constraint solver is used by stationary and
EQS systems; static domain assembly and material tables are unchanged. New
public entry points are EQSProblem, EQSMaterial, LinearEQSModel, DebyeEQSModel,
EQSNeumannModel, EQSFloatingConductorModel, EQSRobinModel and EQSPostprocessor.
No legacy file was removed in this phase; the entire suite passed 263 tests
before the final example test.

## WP7 audit supplement — structured TEAM36

| Source | Classification | Purpose and supported consumers | Evidence / risk |
|---|---|---|---|
| `examples/magnetics/TEAM/TEAM36/team36_full_coupled_v3_3.py` | REDESIGN | Existing executable entry delegates to package CLI. | Sole supported tested scenario consumer migrated; retired implementation recoverable at `814cc52`. Internal script helpers are replaced by explicit package API. |
| `benchmarks/team36_model.py` | KEEP (new) | SI parameters, geometry, material-owned mesh policies, thermal parent mesh and batch material adapter; used by run/study/tests. | Geometry/tag/conforming-DOF, surface-loss and original-law oracle tests. Original physical tables retained. |
| `benchmarks/team36_run.py` | KEEP (new) | Fixed-mesh staggered EM–thermal orchestration, conservative source transfer, accepted-state restart and diagnostics; used by CLI/tests/plots/study. | Short coupled/restart/lock tests, completed 171-state run and accepted-output integrity validation; full temporal convergence remains unproven. |
| `benchmarks/team36_solver.py` | KEEP (new) | Scenario-only Anderson acceleration of existing Picard map; used by run. | Same-root comparison and Dirichlet-seed test; explicitly rejects history laws. |
| `benchmarks/team36_plots.py` | KEEP (new) | Optional reference-figure counterparts and saved-run reconstruction. | Automated export/B–H tests, twenty final files and fingerprint validated; final 6/7/9 figures inspected, partial reference agreement documented. |
| `benchmarks/team36_assessment.py` | KEEP (new) | cp primitive, discrete/physical energy accounting, profile fronts, Hungarian results; called by plots/tests. | Original-table integral/derivative test and short export; no claim of reference agreement. |
| `benchmarks/team36_study.py` | KEEP (new) | Independent frozen-mesh and short-time refinement studies. | Four cold meshes, frozen 25/62.5 s hot states, four time steps and complex P2 interpolation; local permeability/thermal-history convergence remains unproven. |
| `solvers/recycling.py` | KEEP (new) | Checked GMRES with last LU preconditioning/direct recovery; explicit Solver callable. | Real/complex/change/refresh/singularity tests; invalidate after mesh or DOF changes. |
| `solvers/assembly.py` | KEEP (new) | Opt-in cache of existing scalar-P0 element integrals. | Native assembly matrix/load comparisons for P1/P2/Q1/Q2 and metrics; in-place mesh edits require invalidation. |
| `mesh/gmsh_geometry.py` | KEEP / REDESIGN additive option | Explicit exact outer rectangle avoids OCC bounding-box tolerance tilting structured corners. | Invalid bounds rejected before Gmsh initialization; default old path preserved by full regression. |
| `tests/test_baseline.py` | KEEP / migrated consumer | New short SI TEAM36 tolerance study, historical old observations retained. | Full suite passes; new geometry/surface scenario is distinguished from old numerical case. |
| `tests/test_team36.py` | KEEP (new) | Analytical, geometry, material, mesh, solver, transfer, restart and plotting regressions. | Latest full suite 322 passed, including cp primitive, manufactured enthalpy and low-field illustration policy. |

Paths in the table are relative to `scikit_femm/`, except examples/tests.
No other magnetic/thermal physical source, original material table, MeshPolicy
contract or mortar equation changed. No standalone source file was deleted or
moved. Detailed per-file modifications, validation and remaining risks for
source, metadata and documentation are in `wp7-report.hu.md`.

Final WP7 validation (2026-10-21): 322 passed in 96.89 s with warnings treated
as errors, no skips/failures. The completed 70 s benchmark retains original
material arrays and weak forms. All NPZ/CSV/profile/plot artifacts were checked;
results and temporary studies are ignored local outputs. No additional source
deletion, reference-repository write, remote push or subsequent WP occurred.

## Complete adaptive TEAM36 validation additions (2026-10-21)

Paths below are relative to the repository root. Historical KEEP decisions
and numerical outputs above are retained; no file is removed or moved.

| File | Decision / purpose / consumers | Evidence, risk, destination and tests |
|---|---|---|
| `scikit_femm/benchmarks/team36_validation.py` | KEEP (new): complete-time Model A CLI, explicit observation schedule, spatial preset and failure/status ledger. Executed with `python -m`; used by its tests and plotting observation constants. | Full 80 s accepted run, schedule/CLI validation; remains benchmark infrastructure. Time-step independence is not inferred from convergence. |
| `scikit_femm/benchmarks/team36_validation_plots.py` | KEEP (new): restore native snapshots, plot/export their actual meshes and fields, compute energy diagnostics. Called by validation CLI and tests. | Fingerprint/connectivity checks, small integration regression, 60 full-run plots and 7 mesh exports. Depends on deterministic topology restoration; raster comparisons remain approximate. |
| `scikit_femm/solvers/recycling.py` | KEEP / corrected: shared callable used by TEAM36 EM/heat solves; now checks global and per-row error before accepting GMRES or direct recovery. | Two old-code failures prove weak-row defect; corrected real/complex regressions and all 388 cases pass. Extra LU cost is an explicit accuracy tradeoff; no physical change. |
| `tests/test_team36_validation.py` | KEEP (new): ten schedule/preset/CLI/native-state/plot/export regression cases. Collected by pytest. | All ten and full suite pass. The short fixture does not stand in for the complete numerical run. |
| `tests/test_recycling.py` | KEEP (new): real/complex two-equation weak-row regression. Collected by pytest. | Both fail before the correction and pass after; retains the existing smooth-matrix recycling tests. |

These modules replace no supported entry point. Full per-file source and
documentation reporting: `team36-full-validation-results.hu.md`.

## WP9 incremental audit (2026-10-21)

No file is removed or moved. All modified files, consumers, reasons, tests
and risks are recorded in `wp9-report.hu.md`. New tracked modules:

| Source | Classification / purpose / consumers | Evidence and risk |
|---|---|---|
| `scikit_femm/solvers/tangents.py` | KEEP: generic sparse chains/scatter/cache; used by both physical tangents, material derivatives and Solver. | Native-family Jv and mesh-cache tests; fallback requires local laws. |
| `scikit_femm/physics/magnetic/tangent.py` | KEEP: actual magnetic reduction derivative; called by MagneticProblem. | Scalar/tensor/complex/BE circuit tests and full-size frozen states; existing conventions retained. |
| `scikit_femm/physics/thermal/tangent.py` | KEEP: conduction/capacity/boundary derivative; called by HeatProblem. | BE/radiation/variable-density checks; custom nonlinear boundary needs a tangent. |
| `tests/test_sparse_newton.py` | KEEP: tangent and electric/Newton API regressions; pytest. | Directional differences and constrained direct/Newton comparisons. |
| `tests/test_penetration_mesh.py` | KEEP: cold surface, saturation, hot allowance and two-physics Newton restart; pytest. | Analytical bands and short coupled run; full spatial convergence remains separate. |

Original material-table and pre-extraction AST reference digests are retained.
New derivative APIs and three independently tested boundary execution fixes are
projected out of old AST equality; original material evaluation and weak forms
remain protected by the old digest. No supported consumer is removed.


WP9 integration follow-up: KEEP scikit_femm/mesh/trace.py and conforming.py;
the existing straight-facet chart is shared with native facet initialization.
Consumers remain trace builders and TEAM36 interfaces. A new stretched-quad
regression in tests/test_interfaces.py proves operation without the iterative
volume inverse and verifies complex values/gradients. Post-EM current-sigma
and cold-seed/CLI regressions extend test_penetration_mesh.py. All 520 tests
pass in 181.34 s. No source file is removed or moved. The full per-file and
failed-launch disclosure is in wp9-report.hu.md.


Final WP9 monitor follow-up modifies only team36_front.py and its penetration
tests plus documentation: retain adequate grids using per-cell density, bound
integer-count overrefinement, integrate size jumps exactly. KEEP both paths;
consumers remain the adaptive benchmark and pytest. All 526 tests pass; the
full-size 7 s restart passes. No extra source file, move or deletion.


## WP9 robust envelope follow-up

KEEP modified benchmarks/team36_front.py (analytic field-independent bound,
coverage hysteresis, labels), team36_adaptive.py (new mode and initial layout),
team36_run.py and team36_validation.py (CLI selection). Consumers are the
existing benchmark drivers, plots/restart and tests. No consumer is removed.
KEEP new tests/test_penetration_envelope.py: bound, frequency, padding, field
independence, coarsening, CLI and one-way run/restart regressions. All 534 tests
pass with warnings as errors. Both failed 14 s and Curie 63 s full-size probes
pass. No source moves/deletions or material-data changes. Detailed risks and
all source/documentation paths: penetration-envelope-report.hu.md.
