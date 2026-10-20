# Refactor roadmap

## Work package ordering

WP0 is the only package authorized in this turn. Later packages require
explicit owner approval. Sequence and acceptance criteria follow the supplied
`AGENTS.md`.

| WP | Scope | Acceptance criteria / evidence |
|---|---|---|
| 0 | Inventory, reproducibility, baseline | Complete source audit and dependency/API map; install/build/test workflow; eight small numerical baselines; Python/dependency versions; TEAM36 PDF/example reconciliation; tolerances, conservation and runtime/memory records. This checkout has the audit, versions, a locally built distribution, passing starter suite and TEAM36 table review. The eight production solver runs remain open because the Gmsh native library is unavailable. |
| 1 | Geometry and material-owned mesh policies | Canonical topology and IDs; transformations/arcs; compatible shared-edge policy resolution; Gmsh transfinite/fallback diagnostics; tested triangles and quads only with appropriate scikit-fem elements; smooth size transition comparison documented. |
| 2 | Structured/unstructured interface | Generic oriented `MeshInterface`; conforming trace first; then choose mortar/Nitsche/conservative projection from conditioning and conservation evidence; continuity, flux and patch tests. |
| 3 | Postprocessing | Consolidated evaluator/integrals; force/torque restrictions explicit; Joule loss from modeled electric field; analytic, energy/power and contour sensitivity validation. |
| 4 | Electrostatics/EQS | Stationary electrostatics first; frequency and transient conduction/displacement models under one convention; planar/axisymmetric analytic RC/capacitance/interface tests. |
| 5 | Nonlinear solver research | Baseline Picard and residual/state audit; derive consistent tangents; compare damped Newton/hybrid only for models with defined trial/commit state; report residual, convergence and runtime. |
| 6 | Legacy removal and packaging | Remove only after migration tests and external-consumer assessment; package install, compatibility facade and per-file migration record. |
| 7 | TEAM36 v3.3 | Retain useful model, use structured refined Curie-point domain, reconcile local TEAM36 specification and compare a coupled transient against documented benchmark metrics. |

## Reproducibility acceptance matrix

Before production changes, capture each case using a small deterministic mesh,
fixed dependency versions, solver tolerances, mesh counts, numerical errors,
conservation metrics, wall time and peak memory. Freeze results only after
independent checks; never adjust reference values to hide a regression.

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

## Per-change reporting

For every future modified file, record path, exact changes, reason, commands
run and outcomes, and remaining risks. Physical behavior changes require
analytical/reference validation and decision notes. WP0 has not changed
production source; its file-level record is in the completion report.
