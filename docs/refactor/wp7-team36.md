# WP7 — structured TEAM36 induction heating, 0–70 seconds

## Authorized scope and reference

Rewrite the TEAM36 scenario using the accepted geometry/material-owned
MeshPolicy, solver diagnostics and magnetic/Joule postprocessing. Execute
0–10 s at dt=0.2 s and 10–70 s at dt=0.5 s (171 states / 170 steps).
Use the supplied TEAM36.md and its nine original figure crops; do not infer
new material data from the plotted conductivity curve or modify the original
700 °C resistivity entry. Reference repositories remain read-only. Local
checkpoints are used; the previous push authorization applied to completed WP6.

## Equations and modeling decisions before implementation

Use the existing isotropic axisymmetric A_phi weak form and Model A, C=20 °C,
Tc=770 °C, with RMS phasors exp(+j omega t), 2 kHz, 3500 A RMS per turn.
E_phi=-j omega A_phi and q=sigma |E_phi|² (no extra peak factor 1/2).
The coil is an impressed stranded-current source, not a resolved solid-coil
eddy-current circuit. Hollow copper-turn cross sections follow the stated
20x40 mm outside dimensions and 3 mm wall; J integrates to 3500 A per turn.
Twenty uniformly spaced turns fit the 1000 mm length, with the midplane
cutting the middle gap. This corrects the old example's half-gap/turn-spacing
bookkeeping without modifying the magnetic field formulation.

The thermal problem uses the existing temperature-dependent k/rho/cp weak
forms and backward Euler with staggered q(T_previous). Radiative and convective
losses follow reference Eqs. 9–10, using exact Celsius-to-Kelvin conversion,
2*pi*r boundary measure, h=7 W/(m² K), emissivity=0.8, ambient 70 °C at r=30 mm
and 25 °C at z=500 mm. The old combined boundary subclass has a documented
geometry-routing defect. The new scenario composes the already validated
HeatConvectionModel and HeatRadiationModel instead of altering that old class
or silently inheriting its planar routing. An analytical cylinder-surface test
will verify this scenario boundary's metric, sign and Stefan–Boltzmann loss.

## Mesh and transfer architecture

Use existing Gmsh OCC fragmentation and material-owned ConstantMeshPolicy with
StructuredMeshPolicy on four rectangular billet patches (core/outer skin,
bulk/end cap). Default outer layer width 0.5 mm, radial spacing <=0.05 mm;
interior radial spacing <=0.25 mm, bulk axial spacing <=5 mm, end-cap axial
spacing <=0.25 mm. Quadratic scalar triangles are used throughout: transfinite
surfaces generate structured triangles, with recombine=False, conforming with
the unstructured air/coil mesh. No mixed triangle/quad coercion, new mesher or
redundant interface multiplier is introduced. Shared edges/DOFs are audited.
The mesh is fixed during the transient; the refined radial interior also covers
the moving Curie front. No unvalidated moving remesh/field-history transfer is
added. Actual mesh counts, spacing, aspect ratios and sensitivity are measured.

Extract the thermal billet mesh from the same EM cell set using scikit-fem's
public Mesh.restrict API. Parent cell identities provide exact conservative
P0 heat transfer (quadrature-average q per physical cell); temperature is
evaluated on those same cells. No nearest-neighbor fallback or global power
rescale is needed. Verify equality of integrated EM and thermal source power.
All half-model integrals are multiplied by two for full-billet reporting.

## Results and validation plan

Run analytical unit/regression tests before the requested full transient.
Retain all unaffected baseline tests and benchmark data fingerprints. Retire
the old scenario implementation through Git and migrate its sole tested caller
to the new smoke case; old numerical observations remain in baseline.md.
Measure mesh/tolerance sensitivity on short/diagnostic cases, nonlinear residuals,
source-transfer conservation, thermal step balance and runtime/memory.
Save restartable numeric checkpoints, CSV diagnostics/profiles, PNG/PDF plots
corresponding to reference Figs. 1–9 and a Hungarian assessment. Model B/C=100
material plots are explanatory reference laws, not additional simulated runs.
Save the 62.5 s profile for direct time-aligned comparison. Raster curves
are not exact numerical reference data. The published 2.48e7 J energy has no
unambiguously supplied integration interval; do not equate it with E(70 s).

## Read-only APIs consulted

* gmsh/api/gmsh.py: model.mesh.setTransfiniteCurve / setTransfiniteSurface
  (public interfaces; runtime uses matching 4.14.1 API and DLL).
* scikit-fem/skfem/mesh/mesh.py: restrict, with_boundaries, with_subdomains.
* Existing post/losses.py, post/fields.py, solvers/solver.py and thermal
  convection/radiation models: physical metrics and current conventions.
* Local supplied TEAM36.md, Table 1–3 and original Figs. 1–9. No external
  numerical curve dataset is assumed and no new physical law is inferred from
  the paper's dimensionally suspect printed magnetic equations.

Implementation, executed run ledger and per-file changes follow below.

## Nonlinear and linear solve strategy

The full run uses EM precision 1e-6, thermal precision 1e-8, maximum 300
nonlinear iterations. The reported residual is Solver's maximum row backward
error, not a mesh error estimator or a dimensional residual norm. Small-mesh
1e-9 tolerance tests are distinct from the requested full transient.

Undamped/0.3 Picard failed on the structured pilot. Fixed 0.1 Picard converged
and remains the recovery route. SciPy's public Anderson mixing accelerates the
same assembled Picard map using real blocks of complex A; only the original
nonlinear residual permits acceptance. It does not introduce a new weak form,
constitutive tangent, phasor convention or history commit. See
[SciPy 1.16.2 Anderson API](https://docs.scipy.org/doc/scipy-1.16.2/reference/generated/scipy.optimize.anderson.html).
The 1e-9 small-mesh comparison checks Anderson against the converged Picard root.

TEAM36BatchedMagneticModel inherits the unchanged Model A and evaluates the
same piecewise linear inverse table in batches at nonuniform temperatures.
The original scalar implementation is retained as the independent oracle;
random/Curie/high-field/uniform cases verify agreement within floating point
roundoff. The inherited allclose shortcut, table policy and extrapolation are
preserved, including their existing limitations.

Direct LU of the full 54,843-DOF complex matrix costs about 2.3 s per solve.
Alternative fill orderings were measured, with no speed improvement, and were
not adopted. RecycledLUSolver uses the already supported GMRES method with the
last LU as a preconditioner; it always solves the current matrix and refreshes
the factor on stagnation/failure. The linear residual is checked and the outer
nonlinear residual remains mandatory. Every new problem/mesh starts with a new
cache. Equal-size remeshing/DOF reordering requires invalidate(); no transfer of
an LU between meshes is attempted. The owner explicitly reserves adaptive
remeshing for the next work package.

After the first two states a linear time extrapolation of the preceding two A
solutions supplies an initial guess only. The accepted solution, lagged thermal
source and BE integration remain governed by the same equations and tolerances.
Checkpoints store both fields to reproduce that initialization after restart.
Historical checkpoints without the older field start from their accepted field.

CellCoefficientForm optionally preintegrates the existing scalar P0-coefficient
forms on the fixed mesh. It calls public scikit-fem 11 Form.coo_data and
COOData.tolocal/fromlocal/tocsr; the read-only reference checkout calls this
newer API elemental, which is not available in the installed version. Unit
coefficient element matrices are multiplied by the current cell coefficient.
Quadrature, element order, axis regularization and weak-form functions are
unchanged. The wrapper is selected explicitly for TEAM36 nu, sigma, k and
rho*cp; unsupported shapes use the original assembly. Tests compare matrices
and loads with ordinary assembly to roundoff (2e-14 norm bound), including
P1/P2/Q1/Q2, planar/axisymmetric metrics, variable coefficients and new meshes.
No magnetic or thermal production problem/form source was changed for this.
Reusing Basis objects alone was measured and discarded without a speed gain.

The output directory has an OS-backed exclusive writer lock, released when a
process exits, including interruption. A checkpoint collision during an early
restart exposed the need for it. CRC, finite-state/history dimensions and step
consistency were checked before resuming at 1.2 s; no corrupt checkpoint was
accepted. Later restarts first stop the old execution session, verify its exit
and validate the checkpoint before launching its successor.

## Owner's interim reference observation

The owner noted that one reference model gives approximately 20 percent less
billet power than the interim result, and another gives about 300 kW. The
final comparison must align model identity and time, rather than compare
unrelated maxima. The original 700 Celsius resistivity outlier remains a
plausible explanation to investigate after this unchanged-data run; it is
not an established diagnosis and does not authorize a modified-data transient.
The paper supplies a conductivity graph, not a tabulated resistivity dataset:
the 700 Celsius value originates in the preserved legacy input table and is
not independently confirmed by the paper. Keep that provenance distinction
explicit in the final assessment.

## Completed execution and validation — 2026-10-21

Before WP7: 285 tests passed (16.76 s). The latest complete run passed 322 tests
(96.89 s), with warnings treated as errors. The cp-primitive, manufactured
enthalpy and low-field illustration tests are included. Intermediate test failures exposed boundary-metric
expectations, unsupported scikit-fem 11 APIs, loose inner linear tolerance
and restart locking; their corrections and final evidence are recorded in the
Hungarian per-file report and baseline supplement.

Four independent cold-state mesh studies and four short-time refinements have
completed; numerical tables are in `baseline.md`. Their scope is explicit:
neither establishes the hot-front spatial or full-run temporal error.
The independent 25 s frozen hot-state check also completed: radial refinement
changed billet power by -0.0008813% at residual 8.26178e-7. This confirms small
magnetic power sensitivity at that one prescribed temperature field; it does
not establish thermal-history convergence. At 62.5 s radial refinement gives
63906.432211 W versus nominal 63892.186167 W (+0.0222970%), residual 8.74788e-7
after 38 Anderson iterations, total diagnostic time 161.37 s.
The requested 70 s run completed all 171 accepted states. All seven saved
profiles, including the four reference instants, and twenty PNG/PDF files are
present. The rebuilt mesh fingerprint, finite 171x53613 history, finite complex
final field, ten NPZ CRCs and lagged energy sequence passed independent artifact
validation. Results are generated locally in
ignored `results/`; no WP7 remote push is performed.
The linear-factorization/Krylov counters in `run_summary.json` cover the last
process since resume. They are not whole-run totals across earlier restarts.

The completed run has EM/heat maximum residuals 9.99876e-7 / 9.94124e-9,
parent-cell transfer defect 2.91048e-16 and conforming jump norm 1.61670e-19.
Power peaks at 631867.794 W at 19 s, ending at 57468.088 W. The 70 s midplane
axis/surface temperatures are 729.151 / 833.426 Celsius. Induced energy is
12.686659 MJ; net outward boundary energy is 0.752487 MJ, discrete storage
11.933880 MJ and physical enthalpy rise 11.890323 MJ. Integrated discrete and
physical enthalpy balance defects are 2.30616e-5 and 0.00345635 respectively.
The maximum saved nodal temperature is 1075.427 C at 36 s near
(r,z)=(29.568,424.575) mm, outside the reference midplane probes.

These observations do not establish full temporal/thermal spatial convergence
or pointwise permeability convergence. The large power peak, lower axial
permeability and visible local ripples remain findings. The unchanged 700 C
resistivity and other preserved constitutive choices need separate diagnosis;
no corrected-data control transient is inferred from this run. Actual result
tables, approximate reference comparisons, performance scope, all executed test
stages and every file change are in `wp7-report.hu.md` and `baseline.md`.
WP7 execution is complete. Adaptive remeshing and the next WP remain unstarted.

## Reference figure reproduction and interpretation

The material panels follow reference Fig. 2's cp, k, sigma, B–H ordering. The
B–H panel shows both the literal Table 2 conversion B=mu0*mu20*H and the
preserved runtime Model A law B=mu0*(1+f(20)*mu20)*H, with a low-field inset.
They are labeled separately: the printed Model A equation adds one to the
temperature-scaled table. No new B–H law or physical correction was applied.
The runtime low-field first-positive policy is also retained in the model-law
illustrations. The raw table still contains mu20(0)=0. Tests verify both curves
and that plotting does not modify the source arrays.

Saved-run assessment labels raster-derived comparisons as approximate: the
C=20 power peak is about 350 kW in reference Fig. 6, and Fig. 7 gives roughly
717 Celsius on axis, 823–825 Celsius at the surface and a 770 Celsius crossing
around 16 mm radius at 62.5 s. These estimates are used for interpretation,
not exact numerical regression targets. Their uncertainty is kept distinct
from measured solver residuals, energy accounting and mesh sensitivity.
