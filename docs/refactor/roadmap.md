# Refactor roadmap

WP0.5 and WP1 are accepted. WP2 is in progress on `work/wp2-interfaces`. The full
pre-migration tree is recoverable from the local Git commit `fd54099`
(`Preserve legacy implementation and WP0 audit`); it has not been pushed.
WP2's conforming metadata/topology stage is implemented and validated (29 new
cases, 43 total passing). Nonconforming coupling equations await the
comparison/selection gate in `wp2-interfaces.md`. WP3 has not been started.

| WP | Scope | Acceptance criteria / evidence |
|---|---|---|
| 0 | Inventory, reproducibility, baseline | Completed audit, initial architecture and TEAM36 review; original state preserved in Git. |
| 0.5 | Structural migration and executable package | Completed module migration to `scikit_femm`, Gmsh 4.14.1 SDK setup, migrated examples, package metadata, and six passing tests; see `baseline.md`. The unavailable full-resolution numerical cases remain explicitly deferred rather than claimed as validated. |
| 1 | Geometry and material-owned mesh policies | Completed; canonical geometry container and metadata adapters separated; Gmsh geometry, tags, unstructured mesh and transfinite responsibilities separated; characterization/regression tests pass for primitives, arcs, transforms, material labels/tags, triangles/quads, four adjacent policy regions, shared edges, local refinement and progression grading. Default meshing path and physics unchanged; see WP1 sections in `architecture.md`, `audit.md` and `baseline.md`. |
| 2 | Structured/unstructured interface | In progress: conforming stage complete, with exact shared adjacency, oriented traces, common scalar/complex quadrature, explicit planar/axisymmetric measures, analytical patches and refinement checks. Independent stationary and future moving descriptors exist as metadata. Nonconforming equations are gated on the owner reviewing the method comparison and mortar proposal in `wp2-interfaces.md`. |
| 3 | Postprocessing | Consolidated evaluator/integrals; force/torque restrictions explicit; Joule loss from modeled electric field; analytic, energy/power and contour sensitivity validation. |
| 4 | Electrostatics/EQS | Stationary electrostatics first; frequency and transient conduction/displacement models under one convention; planar/axisymmetric analytic RC/capacitance/interface tests. |
| 5 | Nonlinear solver research | Baseline Picard and residual/state audit; derive consistent tangents; compare damped Newton/hybrid only for models with defined trial/commit state; report residual, convergence and runtime. |
| 6 | Legacy removal and packaging | Remove only after migration tests and external-consumer assessment; validated replacements and per-file migration record. |
| 7 | TEAM36 v3.3 | Retain useful model, use structured refined Curie-point domain, reconcile local TEAM36 specification and compare a coupled transient against documented benchmark metrics. |

## Later acceptance work (not started)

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
These do not close the harmonic eddy-current, nonlinear B-H, planar magnetic,
conservation, full-resolution TEAM36, or performance/memory criteria. Extend the
baseline matrix before modifying the corresponding production formulations.

## Per-change reporting

For every change, record path, exact changes, motivation, commands and results,
and remaining risks. Physical behavior changes require analytical/reference
validation and a decision note. The WP0.5 file inventory is in `audit.md`; its
measured results and limitations are in `baseline.md`.
