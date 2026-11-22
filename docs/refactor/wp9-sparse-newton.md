# WP9 — consistent sparse Jacobians and Newton iteration

## Authorized scope and preserved equations

The residual is the existing assembled `R(z)=A(z)z-b(z)`. Do not substitute
different quadrature, field averaging, phasors, axis regularization, material
laws, extrapolation or interface/circuit measures. No extra coupling terms
are added to shared DOFs. History laws without a defined trial/tangent
contract remain explicitly rejected by Newton: the only shipped Preisach
class is an unimplemented placeholder; existing history/Picard behavior stays.

## Sparse element chain rule

For an element coefficient c(s_e), its contribution to the Jacobian is

`J_e = A_e + (A_unit,e z_e) outer (dc/ds_e * ds_e/dz_e)`.

For BE capacity use `A_unit,e (z_e-z_previous,e)/dt`; the base A already
contains the existing K, M/dt, boundary and circuit blocks. Thermal s_e is
the unweighted mean of the native quadrature temperatures, exactly matching
`compute_T_elem`. Magnetic s_e is `sqrt(mean_q |C_q z_e|^2)`, exactly matching
`compute_Bmag_elem`. Thus

`ds_e/dRe(z_j)=mean_q Re(conj(B_q) C_q phi_j)/s_e`,
`ds_e/dIm(z_j)=-mean_q Im(conj(B_q) C_q phi_j)/s_e`.

At zero field the rank-one correction is zero. The implemented planar and
axisymmetric tensor stiffness conventions are preserved even where they
differ from the isotropic curl convention. Complex nonlinear laws are
differentiated over real and imaginary components; the resulting sparse
2-by-2 real block operator is not assumed symmetric or positive definite.

## Integration contract

Physics problems provide `assemble_residual_jacobian` using the current base
matrix and time-step context. Generic Solver performs reduced-DOF real-block
selection, sparse linear solve, fixed-scale Armijo search and Picard recovery.
The existing `residual_jacobian` hook and small numerical oracle remain usable.
Only the actual residual gate can accept convergence. Report Jacobian count,
nonzeros, assembly/linear counts, damping and fallback decisions.

Linear electrostatic/EQS systems expose residual/Jacobian operators and an
optional Newton solve through the existing conductor/gauge elimination path.
Their supported epsilon/sigma/source data are frozen with respect to V; no
new nonlinear dielectric or dispersive time law is introduced by this work.

## Validation and sources

Read-only references: `scikit-fem/skfem/assembly/form/bilinear_form.py` and
`coo_data.py` (element ordering, public local matrix API); installed scikit-fem
11 uses `Form.coo_data`, unlike the checkout's newer `elemental` name.
`FEMM/fkn/matprop.cpp::GetdHdB` and `femm/BHData.cpp::GetSlopes` distinguish
secant and differential response; no FEMM interpolation or source is copied.
`gmsh/api/gmsh.py::initialize/finalize` remains the read-only lifecycle reference.
[scikit-fem assembly API](https://scikit-fem.readthedocs.io/en/stable/api.html)
and [SciPy sparse solvers](https://docs.scipy.org/doc/scipy/reference/sparse.linalg.html)
describe the assembly and sparse solve interfaces. Actual installed versions
and executable directional checks determine the implementation used here.

## Owner correction: electromagnetic penetration band

The owner requested an additional hot-side allowance. Select
`CurieMeshControls(refinement='penetration')` or CLI `--refinement penetration`.
For each axial trace let r_front be the outermost cold location (T<Tc), with
linear interpolation of its outer crossing. Compute the local RMS |B| from
the native A_phi trace and its derivatives. With the same paper A/B secant
reluctivity nu(B,T) and conductivity sigma(T), estimate

`delta = sqrt(2*Re(nu)/(omega*sigma))`.

The fine interval is `[max(0,r_front-2*delta), min(R,r_front+delta)]`.
At a cold start r_front=R, so the cold surface is necessarily in penetration,
not core. The extra delta extends into an existing hot exterior. An entirely
hot trace has no cold penetration band. This is a local skin-depth estimate
for the existing effective harmonic law, not a new constitutive formulation
or an exact nonlinear attenuation solution. Outer/inner labels describe mesh
zones; the same steel law is applied to core, penetration and hot cells.

## Linear accuracy and globalization

The line-search scale includes the proposed increment, frozen through the
search. At zero field, unloaded rows otherwise have only an epsilon scale,
which prevents meaningful first-step acceptance. The final acceptance gate
remains the original maximum row backward error, including constraints.
Recycled LU now uses up to four classical iterative-refinement corrections
on a freshly factored matrix if weak rows exceed the existing 1e-12 linear
threshold. The same factor and current matrix are used; neither physical
equations nor nonlinear tolerances change. Report refinement counts separately.

## Full-size integration corrections

The first penetration run exposed a native volume inverse-map Newton failure
while initializing a conforming quad facet basis. The trace adapter already
used an exact affine reference-edge chart for values. Reuse that same chart
during native facet initialization, including gradients and normals, instead
of iteratively inverting a known straight edge. Native volume Jacobians,
quadrature, shared DOFs and FE functions remain unchanged. No interface
coupling equation or mesh generator is added. A stretched-quad regression
disables the iterative volume inverse and checks complex values/gradients.

Relabeling after EM must preserve current sigma(T) before losses are evaluated.
New labels now receive their actual element-temperature conductivity rather
than a cold placeholder. A targeted hot-gradient regression protects this.

`--cold-seed DIRECTORY` optionally uses an existing t=0 A as an initial guess.
All physical/discretization parameters must match (solver names may differ),
and every thermal DOF must equal the uniform initial temperature. Rebuild the
penetration mesh and solve EM again before accepting power or stepping heat.
This transfers no heated prehistory and does not freeze an old magnetic field.

## Density-based grid retention

The initial penetration run stopped after 6.5 s because an EM/mesh correction
cycle exhausted its eight-attempt budget. Requiring an identical newly rounded
radial cell count prevents retaining an otherwise adequate grid. Penetration
mode now checks each old radial cell against the new monitor:

`integral(cell) dr/h(r,z) <= 1 + floating-point roundoff`.

Integrate the sampled piecewise-constant size monitor exactly, with jumps at
midpoints between samples; use that same chart for row equidistribution.
Interpolating cumulative values only at the original samples smears a size
jump and can falsely reject a cell adjacent to it. Temperature mode remains
unchanged. This refines the density bookkeeping of the existing row mesher.

Bound retained cell count by the globally requested count plus two cells per
constant-size band on the end trace. This is the bound from even-count rounding
and the transfinite two-cell minimum, rather than a physical tolerance. Thus
slightly different integer requests do not force remeshing, underresolved
cells are rejected, and a substantially overresolved hot region is coarsened.
The eight-attempt failure gate and the nonlinear residual gate remain intact.

Validation includes underresolved/adequate/rounding-overhead/overresolved grids,
exact integration across a size jump, and an isolated full-size restart through
the previously failing 7 s state. For the final 80 s comparison, run from t=0
with the final monitor so the adaptive policy is reproducible over the entire
history; preserve the earlier accepted prefix and failed attempts separately.
