# WP7 — structured TEAM36 induction heating, 0–60 seconds

## Authorized scope and reference

Rewrite the TEAM36 scenario using the accepted geometry/material-owned
MeshPolicy, solver diagnostics and magnetic/Joule postprocessing. Execute
0–10 s at dt=0.2 s and 10–60 s at dt=0.5 s (151 states / 150 steps).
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
At 60 s label the difference from reference 62.5 s explicitly. Raster curves
are not exact numerical reference data. The published 2.48e7 J energy has no
unambiguously supplied integration interval; do not equate it with E(60 s).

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
