# Completed authorized sequence — 2026-10-20 (historical)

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
| 0.5 | Structural migration and executable package | Completed module migration to `scikit_femm`, Gmsh 4.14.1 SDK setup, migrated examples, package metadata, and six passing tests; see `baseline.md`. The unavailable full-resolution numerical cases remain explicitly deferred rather than claimed as validated. |
| 1 | Geometry and material-owned mesh policies | Completed; canonical geometry container and metadata adapters separated; Gmsh geometry, tags, unstructured mesh and transfinite responsibilities separated; characterization/regression tests pass for primitives, arcs, transforms, material labels/tags, triangles/quads, four adjacent policy regions, shared edges, local refinement and progression grading. Default meshing path and physics unchanged; see WP1 sections in `architecture.md`, `audit.md` and `baseline.md`. |
| 2 | Structured/unstructured interface | Conforming stage and approved stationary mortar step completed for scalar P1/Q1 coincident straight-sided traces: common integration, modified/periodic multiplier spaces, endpoint/Dirichlet elimination, sparse equations and reference solve, rank/conditioning checks, real/complex planar/axisymmetric patches, flux conservation, independent Gmsh meshes and refinement. 79 tests pass. Moving interfaces remain future-ready metadata, not moving equations. Explicit scope extensions are listed below. |
| 3 | Postprocessing | Implemented: single direct FE evaluator, focused integral/loss/stress modules with compatible constructors, physical depth/radius factors, reversible BH quadrature, full induced+circuit electric field, peak/RMS/DC/BE loss, explicit copper/iron categories, checked contour force/torque and planar weighted alternative. 47 new cases, 126 total pass; analytical/reference errors, power balances, contour sensitivity and refinement recorded. Scope limits below remain explicit. |
| 4 | Electrostatics/EQS | Stationary milestone implemented: real V-based planar/axisymmetric Poisson, Material-owned MeshPolicy with isotropic/anisotropic/external-table epsilon models, volume charge, fixed-V/normal-D/Robin/floating conductors, conservative electrode charge, E/D/energy/capacitance and reciprocal Maxwell C matrix. Analytical patches, dielectric interfaces, gauges/conservation, refinement, Gmsh triangle/quad routes and FEMM square reference pass (181 total cases). Frequency/transient EQS conduction/displacement and RC/relaxation tests remain a separate milestone. |
| 5 | Nonlinear solver research | Baseline Picard and residual/state audit; derive consistent tangents; compare damped Newton/hybrid only for models with defined trial/commit state; report residual, convergence and runtime. |
| 6 | Legacy removal and packaging | Remove only after migration tests and external-consumer assessment; validated replacements and per-file migration record. |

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

| Case | Baseline observable | Required check |
|---|---|---|
| Linear planar magnetostatics | field/energy on a simple geometry | analytical field or energy; mesh convergence |
| Axisymmetric solenoid | `A_phi`, `B`, flux/linkage | analytic/reference comparison; `2πr` factors |
| Harmonic eddy currents | complex field and losses | phasor convention and power balance |
| Transient backward Euler | field/current history | BE convergence and RL analytical history |
| Nonlinear B-H | nonlinear solution/residual | constitutive table and mesh/tolerance record |
| Circuit coupled | field and circuit unknown/current | block residual, sign and power balance |
| Heat diffusion | temperature and integrated flux | analytical steady/transient check |

## Per-change reporting

For every change, record path, exact changes, motivation, commands and results,
and remaining risks. Physical behavior changes require analytical/reference
validation and a decision note. The WP0.5 file inventory is in `audit.md`; its
measured results and limitations are in `baseline.md`.
# Execution update — 2026-10-20

# WP4 completion status

## WP9 authorization and implementation (2026-10-21)


### WP9 final integration gate

Checkpoint d570849 passes all 520 tests (181.34 s). The initial full-size
launch exposed a facet inverse initialization failure; the existing exact
straight-edge chart now handles that initialization as well. Relabeling keeps
current sigma(T) for immediate loss evaluation. A fresh corrected v2 80 s
run is launched with an explicitly checked uniform-cold magnetic initial
guess, Newton in both physics, and the penetration monitor. This is a running
validation, not a completed new energy baseline. No subsequent WP is started.


## Owner-requested robust mesh correction
