# Current status — WP8 thermal-front mesh implemented and validated, 2026-10-21

The owner authorized the next package: a moving dense mesh with cold,
Curie-transition and hot regions, plus a diagnosis of permeability ripple.
Implementation now uses z-dependent equidistributed radial rows with conforming
native Q2 cells. All region labels retain the selected continuous steel law.
The initial global radial envelope was tested and found too conservative for
the cold axial end; it remains a diagnostic comparison, not the runner's method.

Delivered: guarded local monitor, cold skin protection, validated Gmsh logical
seed partitions, exact external boundary preservation, nonlinear enthalpy
projection on old/new polygon overlaps with axisymmetric weights, complex FE
seeding, cache reset, transactional remap rejection, atomic variable-mesh restart,
unsmoothed diagnostics and plots. Fixed-mesh defaults/baselines remain usable.

Full regression: **372 passed, zero warnings/skips/failures, 146.46 s**.
Independent 62.5 s frozen-T solves reduce Bz jump RMS from 0.10609 T to
0.01048/0.00524 T. The last two powers differ by 0.01311%, demonstrating that
integral stability does not certify the local profile. Actual coupled continuation
evidence and all file changes are in `wp8-report.hu.md`; no new full adaptive
0--70 s prehistory is claimed. Only local checkpoints; no push or next WP.

---

# WP7 mesh/material follow-up completed, 2026-10-21 (historical)

The authorized follow-up adds a material-owned distance halo, native Q2 billet
rectangles and problem-owned article A/B material alternatives with separately
selectable figure-derived transport data. Full-resolution air minimum angles
improve from 0.185 degrees to 18.076 degrees for graded triangles and 24.734
degrees for quads. Stretched-layer analytical refinement tests compare P2/Q2
accuracy and conditioning without asserting an unconditional quad advantage.

Validation: **345 passed, zero warnings/skips/failures, 140.51 s**. Eighteen
frozen-state EM controls at 0/19/62.5 s isolate mesh, magnetic and transport
changes; a new complete-resolution A/Q2 coupled run reaches 0.2 s. At fixed
19 s temperature, graph-derived conductivity reduces power from 659.034 to
353.373 kW on an identical mesh with the same magnetic law. This is a controlled
instantaneous effect, not a new transient peak prediction. The old 70 s history
below remains the legacy-data baseline; no new 70 s article-data history is
claimed. See `wp7-mesh-material-report.hu.md` for all files, tests and limits.

Only local checkpoints were made on `work/wp7-mesh-material-review`. No push,
adaptive remeshing, moving-interface equations or next work package was started.

---

# WP7 completed execution — 2026-10-21 (legacy-data baseline)

The authorized structured TEAM36 rewrite and requested 0–70 s coupled run
are complete: 171 accepted states, all reference-time profiles, twenty plot
files, four cold-mesh studies, frozen 25/62.5 s radial checks and short-time
refinement. Final regression: 322 passed, zero warnings/skips/failures, 96.89 s.
The reference comparison is partial; the power peak, permeability profile and
physical/discrete energy differences are reported explicitly in
`wp7-report.hu.md` and `baseline.md`. Original physical tables remain unchanged.
Only local WP7 checkpoints were made. Adaptive remeshing and the next work
package have not started; no WP7 remote push was performed.

---

# Completed authorized sequence — 2026-10-20 (historical)

WP5 solver fixes/extensions, WP4 harmonic/transient EQS completion and WP6
validated extraction/legacy retirement/packaging are complete. The full suite
passes 285 cases with warnings treated as errors. Installed-wheel validation
passes. The owner authorized commit/push after these WP6 checks. At that
historical checkpoint WP7 had not started; its completion is reported above.
See `wp6-packaging.md` for the run ledger and source/per-file migration reports.

---

Historical design/audit and measured milestone records follow.

# Refactor roadmap

WP0.5 and WP1 are accepted. WP2's supported stationary step is complete. The full
pre-migration tree is recoverable from the local Git commit `fd54099`
(`Preserve legacy implementation and WP0 audit`); it has not been pushed.
WP2's conforming stage and owner-approved stationary mortar reference
implementation are validated (36 further cases, 79 total passing). The method
selection gate is closed by the owner's explicit instruction to implement
mortar. Scope and measured acceptance evidence are in `wp2-mortar.md` and
`baseline.md`. The owner authorized WP3 next; it is implemented and validated
on `work/wp3-postprocessing`, ready for acceptance (126 passing tests). Design,
migration, equations and limits are in `wp3-postprocessing.md`. The owner then
authorized the WP4 stationary electrostatic milestone (base problem, materials/
models and post). It is implemented and validated on `work/wp4-electrostatics`:
181 tests pass, including 55 new cases. EQS frequency/time behavior remains a
separate WP4 step. See `wp4-electrostatics.md`. WP5 is not started.

| WP | Scope | Acceptance criteria / evidence |
|---|---|---|
| 0 | Inventory, reproducibility, baseline | Completed audit, initial architecture and TEAM36 review; original state preserved in Git. |
| 0.5 | Structural migration and executable package | Completed module migration to `scikit_femm`, Gmsh 4.14.1 SDK setup, migrated examples, package metadata, and six passing tests; see `baseline.md`. The unavailable full-resolution numerical cases remain explicitly deferred rather than claimed as validated. |
| 1 | Geometry and material-owned mesh policies | Completed; canonical geometry container and metadata adapters separated; Gmsh geometry, tags, unstructured mesh and transfinite responsibilities separated; characterization/regression tests pass for primitives, arcs, transforms, material labels/tags, triangles/quads, four adjacent policy regions, shared edges, local refinement and progression grading. Default meshing path and physics unchanged; see WP1 sections in `architecture.md`, `audit.md` and `baseline.md`. |
| 2 | Structured/unstructured interface | Conforming stage and approved stationary mortar step completed for scalar P1/Q1 coincident straight-sided traces: common integration, modified/periodic multiplier spaces, endpoint/Dirichlet elimination, sparse equations and reference solve, rank/conditioning checks, real/complex planar/axisymmetric patches, flux conservation, independent Gmsh meshes and refinement. 79 tests pass. Moving interfaces remain future-ready metadata, not moving equations. Explicit scope extensions are listed below. |
| 3 | Postprocessing | Implemented: single direct FE evaluator, focused integral/loss/stress modules with compatible constructors, physical depth/radius factors, reversible BH quadrature, full induced+circuit electric field, peak/RMS/DC/BE loss, explicit copper/iron categories, checked contour force/torque and planar weighted alternative. 47 new cases, 126 total pass; analytical/reference errors, power balances, contour sensitivity and refinement recorded. Scope limits below remain explicit. |
| 4 | Electrostatics/EQS | Stationary milestone implemented: real V-based planar/axisymmetric Poisson, Material-owned MeshPolicy with isotropic/anisotropic/external-table epsilon models, volume charge, fixed-V/normal-D/Robin/floating conductors, conservative electrode charge, E/D/energy/capacitance and reciprocal Maxwell C matrix. Analytical patches, dielectric interfaces, gauges/conservation, refinement, Gmsh triangle/quad routes and FEMM square reference pass (181 total cases). Frequency/transient EQS conduction/displacement and RC/relaxation tests remain a separate milestone. |
| 5 | Nonlinear solver research | Baseline Picard and residual/state audit; derive consistent tangents; compare damped Newton/hybrid only for models with defined trial/commit state; report residual, convergence and runtime. |
| 6 | Legacy removal and packaging | Remove only after migration tests and external-consumer assessment; validated replacements and per-file migration record. |
| 7 | TEAM36 v3.3 | Retain useful model, use structured refined Curie-point domain, reconcile local TEAM36 specification and compare a coupled transient against documented benchmark metrics. |

## Later acceptance work (not started)

WP4 stationary limits: only real linear SPD, history-free dielectric response;
P1/P2 and Q1/Q2 on validated straight-sided meshes. EQS frequency/time behavior,
complex/dispersive or nonlinear/history constitutive laws, polarization models,
periodic/open-boundary transformations and electrostatic force/torque are not
implemented here. No material/formulation changes were made to magnetic/thermal
workflows. The stationary milestone is ready for acceptance; it does not close
all of WP4's later EQS requirements or authorize WP5.

WP2 extension boundaries: automatic multi-domain crosspoints, interior trace
Dirichlet splitting, higher-order/vector/DG/curved adapters, nonidentity phase
mapping, moving/finite air-gap equations, nonzero axisymmetric magnetic
traction/near-axis transmission validation, large-scale preconditioning and
end-to-end nonlinear/time/circuit mortar orchestration are not implemented.
These limits do not authorize WP3 or a change in existing physical formulations.
The generic mapping/trace metadata remains suitable for a future motion adapter.

WP3 limits: weighted stress is planar; no moving-band force, smoothing across
material interfaces, modeled hysteresis heat or history-dependent/dispersive
stored-energy law is inferred. The legacy anisotropic Aphi stiffness and circuit
measure conventions are not changed. Terminal power is validated on planar
unit-depth/unit-length cases; general toroidal/arbitrary-depth terminal power
needs a separate physics review. Near-axis fields retain the existing isotropic
regularization, with an explicit regular-axis limit. No full TEAM36 run, FEMM
binary comparison or large-mesh memory/performance benchmark was performed.

| Case | Baseline observable | Required check |
|---|---|---|
| Linear planar magnetostatics | field/energy on a simple geometry | analytical field or energy; mesh convergence |
| Axisymmetric solenoid | `A_phi`, `B`, flux/linkage | analytic/reference comparison; `2πr` factors |
| Harmonic eddy currents | complex field and losses | phasor convention and power balance |
| Transient backward Euler | field/current history | BE convergence and RL analytical history |
| Nonlinear B-H | nonlinear solution/residual | constitutive table and mesh/tolerance record |
| Circuit coupled | field and circuit unknown/current | block residual, sign and power balance |
| Heat diffusion | temperature and integrated flux | analytical steady/transient check |
| TEAM36 coupled | temperature/EM benchmark outputs | PDF values separated from assumptions; coupling power balance |

WP0.5 captures executable representative cases for circuit-coupled
axisymmetric magnetics, thermal backward Euler and reduced-mesh TEAM36 coupling.
The WP2 mortar tests add a manufactured planar complex harmonic magnetic
patch and an axisymmetric uniform-Bz patch, plus thermal interface conservation.
They do not close general harmonic eddy-current loss/power balance, nonlinear
B-H, full-resolution TEAM36 or performance/memory criteria. Extend the baseline
matrix before modifying the corresponding production formulations.

## Per-change reporting

For every change, record path, exact changes, motivation, commands and results,
and remaining risks. Physical behavior changes require analytical/reference
validation and a decision note. The WP0.5 file inventory is in `audit.md`; its
measured results and limitations are in `baseline.md`.
# Execution update — 2026-10-20

WP5 is implemented and validated (220 tests). The owner explicitly authorized
WP4 EQS completion next, then WP6 cleanup/packaging and commit/push after a green
full suite. WP7 remains unapproved. The older milestone notes below describe
historical scope; current solver acceptance is in `wp5-solvers.md`.

# WP4 completion status

Stationary, harmonic conduction/displacement and real nondispersive BE EQS are
implemented and analytically validated. WP6 cleanup/packaging is authorized
next. Transient dispersive polarization and nonlinear electric laws remain
explicit extensions, not hidden approximations. WP7 had not started at this
historical milestone; the authorization and current scope follow below.

## WP7 execution update — 2026-10-20

The owner authorized the structured TEAM36 rewrite and a fixed-mesh coupled
transient through 70 s, with dt=0.2 s up to 10 s and dt=0.5 s afterwards.
The extra ten seconds include the reference's 62.5 s profiles. Geometry,
material-owned mesh policies, conservative parent-cell heat transfer, strict
nonlinear residual diagnostics and restartable outputs are implemented.

The final regression suite passes 322 cases with warnings treated as errors
(96.89 s). The requested full transient, cold-mesh studies, frozen 25/62.5 s
checks and short-time refinements have completed. Quantitative agreement with
the reference is partial, with the power/permeability discrepancy and numerical
limits recorded explicitly. See `wp7-team36.md` and `wp7-report.hu.md`.

Adaptive remeshing is expressly reserved by the owner for the next work
package. No remeshing or new interface equations are introduced in WP7.
No subsequent work package or remote push is authorized by this update.

## Next task TODO — sparse consistent Newton for TEAM36 (2026-10-21)

Owner-requested follow-up after the current full 0--80 s adaptive Model A
validation is finished. Record the task now; do not begin its implementation
as part of the running validation.

- Derive and assemble the **sparse consistent Jacobian of the actual discrete
  residual**, including the constitutive reluctivity derivative and the
  existing element-field reduction. Preserve the accepted weak form and
  material laws. Differentiate complex harmonic fields over their real and
  imaginary components; the absolute-field-dependent law is not holomorphic.
- Connect the physics-specific tangent through the existing
  `problem.residual_jacobian` hook. Keep the generic solver free of magnetic
  branching. The current column-by-column finite-difference Jacobian remains
  a small-problem oracle, not the large TEAM36 implementation.
- Complete a practical damped Newton--Raphson path with residual-based line
  search, reliable linear solves, diagnostics, and Picard/hybrid recovery.
  Preserve boundary constraints and commit material history only after
  accepted convergence; history-dependent laws need their own validated
  tangent/state contract.
- Validate Jacobian-vector products against directional finite differences;
  compare Newton, Anderson/Picard and hybrid solutions, Joule power and energy
  under identical physical data and residual tolerances. Include saturation,
  the difficult 3 s state, the Curie front and temperature-dependent
  conductivity. Report assembly count, iterations, time and memory on the
  actual adaptive Q2 mesh.

Current validation remains the priority. The owner's subsequent instruction
will start this solver follow-up after the run and its assessment are closed.

### Full adaptive validation closed

The requested Model A adaptive_1 run completed through 80 s with 0.2 s steps
through 1 s and 0.5 s thereafter, including all article observation times.
There are 164 accepted states, 127 remeshes, 60 PNG/PDF artifacts and 7 actual
mesh exports. Final regression: 388 passing tests. Numerical convergence and
energy accounting are verified; early raw-permeability ripple, incomplete
reference agreement and unproven mesh/time independence remain recorded limits.
The article energy normalization/interval discrepancy is documented separately.
See `team36-full-validation-results.hu.md` for measured results and per-file
reporting. Sparse Newton/Jacobian implementation remains the next TODO; it has
not started during this validation.

## WP9 authorization and implementation (2026-10-21)

The owner authorized consistent Jacobian assembly and Newton for every currently
supported physics, then a fresh 80 s TEAM36 run with Newton. The prior TODO is
implemented for magnetic scalar/tensor DC/harmonic/BE, heat/radiation, and exact
affine electrostatic/EQS systems. History laws require their own validated
tangent/commit contract. Full regression: 516 passing cases; large-mesh frozen
states at 0, 3 and 62.5 s agree with accepted fields and power.

The owner corrected refinement to a field-derived penetration band, initially
at the cold outer surface, with an additional delta on its hot side. The old
temperature monitor remains reproducible. The new run uses 0.2 s through 1 s
and 0.5 s thereafter, including exact article times. Execution status and
changed files: `wp9-report.hu.md`. No subsequent work package is started.


### WP9 final integration gate

Checkpoint d570849 passes all 520 tests (181.34 s). The initial full-size
launch exposed a facet inverse initialization failure; the existing exact
straight-edge chart now handles that initialization as well. Relabeling keeps
current sigma(T) for immediate loss evaluation. A fresh corrected v2 80 s
run is launched with an explicitly checked uniform-cold magnetic initial
guess, Newton in both physics, and the penetration monitor. This is a running
validation, not a completed new energy baseline. No subsequent WP is started.


The final penetration grid-retention gate checks integral dr/h <= 1 per cell
and bounds overrefinement by the even transfinite count overhead. An exact
piecewise-constant density chart handles monitor jumps. This resolves the
full-size 7 s restart test; all 526 cases pass in 168.65 s. The final full
80 s run starts from t=0 under this one policy. See wp9-report.hu.md for
its active directory, numerical progress and preserved failed attempts.


## Owner-requested robust mesh correction

The final local-penetration v3 run stopped after 13.5 s at the eight-mesh
correction gate. The owner authorized a new less-sensitive rule using a
maximum depth. A separate penetration-envelope mode uses a fixed material/
frequency bound, 3-delta allocation, 2-delta required coverage and geometric
hysteresis. Same-time mesh/EM iterations are absent in this mode. All 534
tests and full-size 14 s / Curie probes pass. A separate fresh 80 s run will
use this policy throughout; no new work package or material law is introduced.
Design/report: penetration-envelope.md / penetration-envelope-report.hu.md.
