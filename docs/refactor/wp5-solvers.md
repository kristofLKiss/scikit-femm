# WP5 — residual-based nonlinear solvers

## Audit and implementation decision

The original Picard loop called the iterate difference a residual, silently
clamped fixed relaxation to 0.8, relaxed only field unknowns, and could commit
history after an unconverged step. The `boold` annotation was also invalid.
These are solver defects; material tables and physical weak forms stay intact.

For each accepted external step we solve the actual assembled system
`R(z) = A(z) z - b(z) = 0`, including circuit unknowns. In backward Euler,
`R = K(z)z + M(z)(z-z_previous)/dt - f(z)` before circuit augmentation.
Dirichlet values are imposed exactly, and every unconstrained equation,
including each circuit constraint, must satisfy a row-scaled backward error.
The scale is `abs(A) abs(z) + abs(b)` with a global roundoff floor; an iterate
change alone is never sufficient for convergence.

The general tangent is `J dz = A dz + (DA[dz])z - Db[dz]`. For isotropic
magnetics the local differential tensor is
`nu I + (dnu/dB)/B B tensor B`, whereas `nu=H/B` is only the secant.
For tabulated lossless B-H, `dnu/dB=(H' B-H)/B²`, using the same piecewise
linear interpolation and constant endpoint extrapolation as production.
The actual element RMS field evaluation must also be differentiated.
For thermal conduction the additional term is
`integral k'(T) dT grad(T) dot grad(v)`, and BE also differentiates
`rho(T) cp(T)(T-T_previous)/dt`; radiation differentiates the boundary law.
External temperature/conductivity inputs remain frozen within a step.

Optional damped Newton and Picard→Newton use a problem-provided exact residual
Jacobian when available. A central-difference Jacobian of the *whole assembled
residual* is the general memoryless fallback. It differentiates the existing
element averaging, anisotropic assembly and boundary equations consistently,
without assuming a holomorphic complex constitutive law. Complex problems use
real/imaginary block variables. Step size is machine-epsilon to the power 1/3
times the variable scale. This fallback costs O(number of free variables)
assemblies per tangent and is intended for research-sized verification cases;
it is not advertised as a scalable replacement for analytic sparse tangents.
No Newton method is allowed on history-dependent materials without an explicit
trial/commit tangent contract. Picard remains the default. Newton uses Armijo
backtracking with a Picard fallback and records actual assembly/solve counts.

Failed steps raise, retain diagnostic iterates, and restore pre-step material
state and runtime fields. They are never appended to accepted histories.
The historical `i_am_impatient` keyword remains accepted but cannot authorize
state commit or continuation after failed convergence.

## Linear systems

Direct sparse LU remains the default. GMRES supports nonsymmetric and complex
blocks. MINRES is restricted to verified real symmetric matrices, including
indefinite saddle systems; no SPD assumption is made for circuits. Singular,
nonfinite and failed iterative solves must report failure explicitly.

## References consulted

* Local `scikit-fem/skfem/utils.py`: `condense`, `solve`, iterative solver
  conventions (read-only reference).
* Local magnetic/thermal assembly and constitutive models: residual derivatives
  refer to their implemented forms, not a replacement physical formulation.
* [SciPy sparse.linalg](https://docs.scipy.org/doc/scipy/reference/sparse.linalg.html):
  direct/GMRES/MINRES APIs, tolerances and convergence status.

## Acceptance

Validate false-convergence rejection, exact constraints, complex blocks,
state rollback/commit, singular systems, finite-difference tangent directional
checks, saturating B-H and thermal nonlinear cases, circuit conservation and
Picard/Newton/hybrid comparisons. Re-run all existing baselines unchanged.
Measured results and per-file migration records follow implementation.
