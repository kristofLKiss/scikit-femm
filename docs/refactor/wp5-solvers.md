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

## Executed comparison

Python 3.12.2, NumPy 2.3.4, SciPy 1.16.2, scikit-fem 11.0.0,
Gmsh 4.14.1 (matching API/DLL), meshio 5.3.5. The original 181 tests passed
before edits. The extended suite passed 218 tests before the final runtime
frequency/fallback guards. Final totals are recorded in baseline.md.

| Case / method | Iterations | Residual | Assemblies | Linear solves | Seconds |
|---|---:|---:|---:|---:|---:|
| Saturating B-H / Picard | 29 | 7.34e-10 | 59 | 29 | 0.111 |
| Saturating B-H / Newton | 5 | 1.54e-16 | 197 | 5 | 0.279 |
| Saturating B-H / hybrid | 6 | 1.54e-16 | 124 | 6 | 0.180 |
| Nonlinear thermal BE step 2 / Picard | 11 | 9.73e-10 | 23 | 11 | 0.062 |
| Nonlinear thermal BE step 2 / Newton | 2 | 9.41e-15 | 23 | 2 | 0.057 |
| Nonlinear thermal BE step 2 / hybrid | 4 | 1.06e-10 | 18 | 4 | 0.047 |

These small-case timings are illustrative, not controlled throughput results.
Numerical Newton reduces iteration count but can increase assembly cost; retain
Picard as default. Sparse LU is the general default, GMRES is validated on
complex nonsymmetric systems, and MINRES on real symmetric indefinite systems.
No large-scale preconditioner is claimed. The exact tangent hook accepts a
real-block reduced Jacobian (`problem.residual_jacobian(z, free=..., residual=...)`).
History trial mutations are isolated and rolled back; successful time steps
commit exactly once. An impatient solver may no longer silently accept failure.

## TEAM36 stopping-rule correction

The old update-only baseline at precision 1e-4 was 14.4021249733 K temperature
rise and 120841288.0887 W/m³ maximum mapped heat source. Replaying the old
solver from Git reproduced these values. They remain historical observations,
not an analytical benchmark target. A first study tightened only EM to 1e-8
and left heat at 1e-4: 14.4194840926 K. Tightening **both** steps on the same
mesh gives:

| Precision | Rise [K] | Maximum heat source [W/m³] |
|---:|---:|---:|
| 1e-7 | 14.4536213213 | 120842655.4497 |
| 1e-9 | 14.4536883434 | 120842771.0259 |
| 1e-11 | 14.4536888779 | 120842771.9780 |

The final difference is 5.35e-7 K and 7.88e-9 relative in heat source.
The test now checks tolerance convergence (decreasing changes by >10 and
<1e-5 K / <1e-6 relative final changes), rather than freezing an unconverged
iteration. No benchmark material, table, mesh policy or weak form changed.
The published induced-energy target remains **2.48e7 J**. This is a reduced
one-second smoke case, not the full TEAM36 benchmark validation in WP7.

## File migration record

* `.gitignore`: excludes task environments, distributions and coverage caches.
* `solvers/nonlinear.py` (new): row-scaled residual, complex real blocks,
  central-difference tangent; cubic analytical derivative tests.
* `solvers/linear.py`: direct/GMRES/MINRES with constraints and failure checks;
  complex nonsymmetric and real indefinite tests.
* `solvers/solver.py`: Picard/Newton/hybrid, residual gates, backtracking,
  full circuit iterates, transactional state and step reports; finite grids,
  initial-vector and control validation. Physics remains problem-owned.
* `physics/magnetic/problem.py`: optional runtime preparation hook promotes
  forms when a solver frequency activates complex mass after a DC definition;
  tested against nonzero imaginary mass/field, without modifying its forms.
* `tests/test_solvers.py` (new): algebraic and physical cases, constraints,
  history, Curie temperatures, conductivity, nonlinear BE and circuit equations.
* `tests/test_baseline.py`: retains legacy TEAM36 observations and adds the
  measured tolerance study; all other original assertions remain unchanged.

Remaining limits: numerical tangent storage/assembly cost is unsuitable for
large meshes; no Newton history law without a validated trial tangent; legacy
anisotropic Aphi and general circuit measure conventions are unchanged. Their
physical review is not silently folded into solver refactoring.
# WP6 migration note

After the validated WP5 checkpoint, constitutive/boundary/form definitions moved
to separate physics modules with identical ASTs. Material now lives in
materials/base.py; public physics facades retain constructor names. Five further
solver cases validate backward-Euler nonlinear circuits and old/new SciPy
iterative tolerance keyword APIs. The final combined suite passes 285 tests
without warnings. See wp6-packaging.md for fingerprints and migration details.
