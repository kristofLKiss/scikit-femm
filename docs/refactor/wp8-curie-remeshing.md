# WP8: temperature-following structured billet mesh

## Authorized scope and design before implementation

The owner authorizes a moving fine mesh with cold, Curie-transition and hot
regions, and asks whether the permeability ripple is a differentiation or mesh
effect. Preserve the accepted article laws, RMS harmonic convention, physical
boundary conditions and staggered backward-Euler heat solver. No rotor motion,
ALE transport, new weak form or nonmatching interface equation is needed:
remeshing changes the discretization of the same stationary workpiece.

The first implementation uses conforming, axis-aligned Q2 rectangles. A radial
envelope of the transition over the entire axial length follows the front.
The envelope can over-refine where the front is curved, but must never classify
a radial strip as safely hot/cold based on the midplane alone. Axial end
refinement and external-air grading remain active. Empty phases are allowed:
an initially cold billet cannot contain three nonempty thermal phases.

Temperature thresholds default to Tc-50 and Tc+30 Celsius, covering the steep
article A permeability change and the heat-capacity peak. They are mesh controls,
not material switches. The same continuous constitutive law applies everywhere.
The band has a geometric guard, and hysteresis retains a valid old band until
the transition approaches its guard. Cold radial size defaults to 0.2 mm,
transition to 0.05 mm, hot to 1 mm. Keep a fine exterior skin before the Curie
front appears: a cold nonlinear conductor still has a small penetration depth.
Thresholds, resolutions, guard and remesh decisions must be recorded.

## Implemented local-row design (supersedes envelope-only planning)

The first frozen-state experiment exposed why the global envelope alone is
insufficient: at 62.5 s the end is about 529--614 Celsius while the middle is
about 708--833 Celsius. Conservative bounds over every z therefore refine the
whole radius. Retain `plan_envelope` as an explicitly conservative diagnostic;
the adaptive runner instead uses `plan_mesh` / `team36_front.front_plan`.

Each axial row equidistributes the monitor integral s(r,z)=integral dr/h(r,z).
h is the requested cold/transition/hot radial size, with a geometric guard and
cold exterior-skin protection. Q2 Bernstein bounds of both adjoining cells
guard against crossings missed by point samples. The largest row integral
determines the common radial node count. All rows share node connectivity;
node radii vary with z. Q1 geometric quads are convex with positive bilinear
Jacobians whenever their horizontal widths are positive. Native Q2 solution
functions remain supported. No hanging nodes or extra coupling constraints arise.

Gmsh generates conforming logical rectangular patches with material-owned
transfinite policies. The end trace is generated with its monitor-based seed
spacing and kept bit-identical; the lateral radius and every air/coil node are
also fixed. Only interior billet row coordinates move. Actual state NPZ files
contain mapped meshes; `em.msh` is explicitly the logical Gmsh seed. The three
physical FE domain labels are reconstructed from conservative temperature
bounds: `billet_cold`, `billet_curie`, `billet_hot`. They partition the billet
and all use identical continuous constitutive laws. Logical CAD patch labels
are not advertised as the physical thermal regions.

Reject folded/nonconvex cells. The initial row count is even and seed counts
may round upward for full-quad parity. Repeated identical input must not grow
the count. Retain a mesh if identical-size row motion is at most half its guard;
an explicit 2000 radial-cell ceiling fails with diagnostics rather than silently
exhausting memory. These are discretization/lifecycle controls, not physical
or nonlinear convergence tolerances.

Validate node coordinates on every row as well as element validity: overlapping
ulp-tolerant groups from adjacent OCC surfaces must always use the original
logical coordinates. Applying a map twice can preserve positive Jacobians and
energy while violating the requested density. A regression checks all mapped
rows against their prescribed radii; earlier diagnostic runs with the double-map
bug are explicitly superseded by corrected numerical controls.

## Transfer and accepted-state lifecycle

After an accepted heat step, plan the next mesh, build a candidate, transfer
temperature conservatively, interpolate complex A only as a solver seed, then
solve the EM problem anew. Discard recycled factorizations and extrapolation
history when the mesh changes. Do not advance time or material history during
remapping. Commit the new mesh only after successful transfer/validation.

For rectangular grids use a tensor overlay. For moving layered quads use exact
convex-polygon intersections, fan-triangulated solely for integration; native
Q2 fields are still evaluated on their original quadrilaterals. Tensor Gauss
quadrature mapped by the Duffy map integrates each overlap triangle. Solve the
nonlinear enthalpy projection

    integral phi_i h(T_new) dV = integral phi_i h(T_old) dV,
    J_ij = integral phi_i cp(T_new) phi_j dV,
    dV = 2*pi*r dr dz.

The constant test function ensures total enthalpy conservation. h is the
primitive of the selected cp law; density is unchanged. This transfer is
different from the backward-Euler discretization and does not alter it. Report
projection residual, energy defect, old quadrature/overlay discrepancy and
temperature perturbation. Explicit domain checks and rejection replace any
nearest-neighbor fallback or arbitrary global temperature offset. Default
projection residual tolerance is 1e-10; eight Gauss points per coordinate are
used. Independently reject source-native/overlay energy disagreement above
1e-4. Distinguish conservation at the common quadrature from finite quadrature
error. This does not claim exact integration of piecewise cp across all knots.

Shared billet A coefficients are restricted by native element/DOF identity;
the layered inverse map interpolates them on the new billet. Exact convex-cell
containment and a bilinear inverse with a physical-coordinate stopping criterion
interpolate the untouched exterior in bounded chunks. This avoids triangulation
search failures and reference-Newton failures observed in full coil cases.
Nearest cell centers propose candidates only; every sample must pass actual
containment. The complex seed
is not a conservative magnetic-energy transfer and is always followed by a
fresh residual-validated harmonic solve.

Variable-mesh histories store each accepted state's mesh, T and A separately;
do not pretend they form one fixed-size nodal history. Keep the fixed-mesh CLI
and baseline reproducible. Adaptive checkpoints must rebuild and fingerprint
the active layout and validate the schedule/materials on restart.

## Ripple diagnosis and acceptance

The current solver differentiates native FE shape functions, not finite
differences. H1 A is continuous; its curl need not be continuous between cells.
Assembly uses cellwise RMS B and mean T; pointwise plots re-evaluate the
constitutive law on one-sided point B/T. Report these separately. A low-field
mu(T) curve is a useful material-only control, not the actual saturated mu.
Never smooth the computed profile to claim convergence.

Tests: tensor overlay and complex seed exactness; constant/polynomial and
nonlinear enthalpy transfer, axisymmetric energy; inward/outward/disappearing
front, axial envelope and nonmonotone temperature; native quad tags/conformity;
accepted-step remeshing, restart and cache reset; same-temperature EM mesh
refinement and one-sided B jumps. Preserve the entire prior regression suite.

## Consulted local primary sources

- Supplied `TEAM36_markdown_with_figures/TEAM36.md`, section 5.1, Figs. 7--9:
  coarse-grid permeability ripple and moving penetration-depth refinement.
- `D:/Code/gmsh/api/gmsh.py`, model.mesh.setTransfiniteCurve/Surface: public
  conforming rectangular CAD meshing; reference repository is read-only.
- `D:/Code/scikit-fem/skfem/assembly/basis/cell_basis.py`, project/interpolator,
  and mesh/mesh_quad_1.py: native FE projection and tensor quad conventions.
- Existing post/fields.py, scalar.py, magnetic/problem.py compute_Bmag_elem:
  actual curl, point traces and P0 constitutive inputs, checked before changes.

These are local source references; no external source URL is invented.

## Executed acceptance evidence

Final suite: **372 passed**, including the prior 345 cases and 27 new cases;
zero warnings/skips/failures, 146.46 s under `-W error`. Explicit ulp-split
row data rejects the historical double-map implementation and passes with
the corrected implementation. All mapped rows are compared to prescribed
radii, independently of convexity/energy checks.

Corrected frozen legacy-T controls at 62.5 s: fixed shell / local 0.1 mm /
halved radial targets give 64271.987 / 64296.061 / 64304.492 W and one-sided
Bz jump RMS 0.106087 / 0.010482 / 0.005239 T. No profile smoothing. Pointwise
mu differs from the explicitly exported P0 assembly coefficient.

Corrected coupled continuation: five accepted states from 62.5 to 64.5 s,
one initial transfer and four moving remeshes, all three phases present.
51587 EM DOFs, 36905 heat DOFs, 448 s measured before restart. The middle-plane
770 Celsius front moves from 16.63294 to 15.75539 mm. Every saved phase's
maximum horizontal cell width satisfies its requested 0.2/0.1/1 mm target.
All row-coordinate errors are below 7.79e-16 m. Remap overlay energy error
is at most 6.99e-14, independent native/overlay error 3.02e-7; moving-step
nodal correction at most 0.363 K (initial coarse-grid transfer 1.275 K).
Maximum EM/heat residuals 8.30e-7/4.34e-9. Complete actual restart preserves
T, A and mesh fingerprint bitwise. This is a continuation from old T, not
a new article-data 0--70 s history. Details, sources, timing and all files:
`wp8-report.hu.md`. Earlier local runs without the idempotent map are retained
as superseded diagnostics and are excluded from the accepted baseline.
