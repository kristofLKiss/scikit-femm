# WP4 completion — electric quasistatics

## Formulation and scope

Pure electrostatics remains stationary Poisson. EQS assumes curl E = 0,
`E=-grad V`, `D=epsilon E`, `Jc=sigma E`, and
`div(Jc + dD/dt)=s`, where `s` is prescribed injected current per volume
[A/m³]. This is not a frequency-dependent electrostatic Poisson equation.
With peak phasors `exp(+j omega t)`, `gamma=sigma+j omega epsilon` and
`-div(gamma grad V)=s`. Neumann data are total current leaving the dielectric,
`n dot Jtotal`; their weak load has a minus sign. Electrode reactions represent
current injected from a conductor into the modeled dielectric.

Frequency-domain epsilon may be a passive reciprocal complex tensor:
`epsilon=epsilon'-j epsilon''`, epsilon' positive definite and epsilon''
positive semidefinite. Conductivity is a real symmetric positive-semidefinite
tensor. A Debye model evaluates `epsilon_inf + delta_epsilon/(1+j omega tau)`.
Material-owned MeshPolicy is inherited from Material. All source and boundary
data are SI; depth and exact `2*pi*r` metrics match stationary electrostatics.

For time-independent, real epsilon/sigma the backward-Euler system is
`(Ksigma+Kepsilon/dt)V_n = f_n + Kepsilon V_previous/dt`.
Initial V specifies the discrete initial charge `Kepsilon V_initial`.
Epsilon/sigma are frozen during a transient; dispersive media require internal
polarization states and are explicitly rejected here. This avoids inventing a
time-domain law from a single complex frequency sample.

Dirichlet conductors impose V. Floating conductors impose total injected
current, including displacement current, and collapse their trace to a single
DOF. An isolated transient conductor uses zero total injected current; its
conduction current may change its surface charge. Initial conductor traces
must be equipotential and initial Dirichlet values must agree at t0. Pure
Neumann components require compatible current and an explicit potential gauge.
Robin boundary data specify `n dot Jtotal = alpha V - source` with nonnegative
real alpha, representing a passive conductance to an external voltage.

## Postprocessing and validation

Reconstruct V, E, D, conduction/displacement/total current. Integrate Ohmic
and dielectric losses separately with peak factor 1/2 (or RMS factor 1),
and compare terminal complex power `sum(V conj(I))/2`. Dispersive stored
energy is not inferred from epsilon at one frequency. Real nondispersive
transients report W=V^T Kepsilon V/2, Joule dissipation and exact BE algorithmic
dissipation `(delta V)^T Kepsilon (delta V)/(2 dt)`.
Charge continuity is checked from the entire discrete free-charge load,
including conductor DOFs, instead of discarding dielectric interface charge.

Validate homogeneous parallel plates, anisotropic patches, layered admittances,
current-driven floating electrodes, normal-current and Robin signs, volume
injection/gauges, complex power, conductive relaxation `tau=epsilon/sigma`,
RC charge/discharge, BE time refinement and spatial refinement in planar and
axisymmetric geometries for P1/P2 and Q1/Q2 where applicable.

## Read-only and external references

* Local `FEMM/manual/cflow.tex.in`, `FEMM/belasolv/prob1big.cpp` and
  `FEMM/manual/manual.tex.in`: scalar-potential material labels, conductor
  constraints and electrostatic conventions. No source is copied.
* Local `scikit-fem/skfem/assembly/form/bilinear_form.py`: complex form dtype,
  and `skfem/utils.py`: constrained sparse solves.
* [MIT, Electromagnetic Fields and Energy, 7.7](https://web.mit.edu/6.013_book/www/chapter7/7.7.html):
  derive charge relaxation from charge continuity, Gauss and Ohm laws.
* [MIT, section 7.8](https://web.mit.edu/6.013_book/www/chapter7/7.8.html):
  inhomogeneous conductors, interface charge and conduction/capacitive coupling.

No magnetic or thermal weak form, benchmark table, moving-interface method or
WP7 mesh algorithm is changed by this completion milestone.

## Executed validation and migration

The extracted conductor solver first passed all 55 stationary electrostatic
regressions. The EQS suite then passed 43 analytical cases; stationary plus
EQS passed 98 tests with complex-cast warnings treated as errors. All 263 tests
passed (15.11 s) before the final example test, with only legacy deprecations.
The final full-suite total is recorded in baseline.md. No reference data was
changed. The RC CLI ran successfully: harmonic current at 10 V and 3 rad/s
`3.54167512752e-11 + j 2.125005076512e-10 A`, final BE discharge voltage
`3.76889482873 V` at 2 s (dt=0.1 s, tau=2 s), power residual ~1e-24 W.

* `solvers/potential.py` (new KEEP): real/complex conductor condensation,
  finite gauges, disconnected-component compatibility and electrode reactions.
  Graph connectivity uses absolute matrix entries to retain purely capacitive
  connections without silently casting complex matrices to real.
* `physics/electrostatic/problem.py`: delegates its existing conductor solve
  to this shared implementation; all stationary equations and 55 tests remain.
* `physics/electrostatic/eqs_materials.py` (new KEEP): passive reciprocal
  conductivity/permittivity tensors, constant and Debye frequency laws,
  Material subclass retaining MeshPolicy ownership.
* `physics/electrostatic/eqs_boundaries.py` (new KEEP): normal total current,
  integrated floating current and passive Robin conductance, in SI.
* `physics/electrostatic/eqs.py` (new KEEP): labeled sparse harmonic and BE
  assembly, initial conditions, coefficient snapshots and conservation data.
* `post/eqs.py` (new KEEP): E/D/J, nodal free-charge loads, separated Ohmic and
  dielectric loss, peak/RMS power and BE energy/algorithmic dissipation.
* Physics/post `__init__.py`: export the new explicit EQS constructors.
* `tests/test_eqs.py` (new KEEP): 45 cases including the CLI example and zero-measure-axis Robin gauge; analytical
  P1/P2/Q1/Q2 patches, planar/axisymmetric metric, dielectric interface current,
  floating currents, Neumann/gauge/Robin signs, passive dispersion, free-charge
  relaxation, RC charging/discharging, BE and spatial refinement, invalid data.
* `examples/electrostatic/eqs_rc.py` (new KEEP): small executable harmonic/BE
  example without Gmsh output, files or GUI.

Performance: three sparse stiffness matrices plus vectors per assembly; BE
currently reassembles to evaluate time-dependent sources/BCs and to verify
unchanged epsilon/sigma. Numerical tolerances are 1e-10 default linear backward
error; patches use ~1e-12 relative/absolute field and balance thresholds.
Refinement tests compare to analytical exponentials/manufactured fields.
No large-scale throughput or memory claim is made.

Scope limits: transient dispersive polarization needs additional internal state
and is rejected, not approximated by complex epsilon. Nonlinear/history laws,
electrostatic forces and general external circuits are outside this linear
milestone. RC Robin and floating-current tests validate simple electrical
terminal behavior. `nodal_charge=Kepsilon V` is the weak free-charge load; it
includes interface charge and is not an inferred pointwise density. For general
charged media use one-sided D flux to distinguish electrode surface charge.
