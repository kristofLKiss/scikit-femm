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
