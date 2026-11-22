# Current architecture after WP6 — 2026-10-20

The canonical Material is `scikit_femm.materials.Material` in materials/base.py.
MagneticMaterial, HeatMaterial, ElectrostaticMaterial and EQSMaterial subclass it
and own MeshPolicy. Public physics facades retain constructors; material models,
boundary models and weak forms are no longer bundled in problem modules.
Legacy alternate copies and unreachable assembly are retired through Git.
See `wp6-packaging.md` and the exhaustive source inventory for validation and
the remaining physical restrictions. Historical milestone notes follow below.

---

Historical design/audit and measured milestone records follow.

# Package architecture through WP4 stationary electrostatics

WP4's stationary electrostatic milestone is implemented and validated with
181 passing tests. The modules, weak form, signs and acceptance tests were
specified before code in `wp4-electrostatics.md`. EQS frequency/time remains
a separate WP4 milestone. Historical migration/WP3 sections below are retained;
the current electrostatic layer is described at the end.

WP3 is implemented and validated (126 passing cases). The split and physical
conventions were specified before implementation in
[wp3-postprocessing.md](wp3-postprocessing.md): `post/base.py`, `fields.py`,
`integrals.py`, `losses.py`, `stress.py`, with `magnetic.py` keeping current
constructor imports. Historical migration sections remain as a record; the
current postprocessing layer is described in the WP3 section.

## WP0.5 initial package layout (superseded in WP1)

The former `src/` modules now live inside the installable `scikit_femm` package.
WP0.5 moved modules and imports. WP1 retains the legacy numerical methods and
separates geometry metadata and Gmsh mesh generation responsibilities; it adds
optional material-owned mesh policy controls. Existing materials without a
policy keep their prior unstructured material-size field behavior.

```text
scikit_femm/
├── core/general.py                 units, domain enums, base material/boundary contracts
├── geometry/primitives.py          FEMM-like geometry primitives and model containers
├── mesh/problem.py                 compatibility problem facade, OCC, mesh tags and scikit-fem conversion
├── mesh/size_fields.py             existing Gmsh material mesh-field helper
├── physics/magnetic/problem.py     magnetic models, planar/axisymmetric forms, assembly
├── physics/thermal/problem.py      thermal models, forms, problem and boundary assembly
├── coupling/circuits.py            sources, field ports and circuit-network blocks
├── solvers/solver.py               linear/nonlinear solves and frequency/time stepping
├── post/magnetic.py                magnetic evaluators, integrals, forces and losses
├── visualization/plotting.py       plotting, export and temperature animation
└── legacy/                         unimported alternative thermal/visualization modules
```

The legacy alternatives are kept as source snapshots in `scikit_femm.legacy`;
examples were migrated to the main package modules. This is not an endorsement
of their public API and they are not included by package star exports. No
production formulation was removed.

## WP1 actual geometry and mesh responsibilities

```text
geometry/primitives.py       Node, Line, CircleArc, Sector and Bezier
geometry/model.py            canonical Geometry container and editing operations
geometry/entities.py          FEMM metadata adapters for CAD selection and tags
materials/mesh_policy.py     MeshPolicy protocol, constant and structured policies
mesh/gmsh_geometry.py        OCC entities and fragmentation
mesh/tags.py                 Gmsh physical group construction and tag lookup
mesh/unstructured.py         legacy size fields, Gmsh generation, MeshTri/MeshQuad import
mesh/transfinite.py          rectangular face detection and shared edge constraints
mesh/problem.py              compatibility facade composed from these mixins
```

`Geometry` is exported from `scikit_femm.geometry`; `geometry.primitives`
re-exports it for existing package consumers. Material mesh policies are
optional. Without one, material mesh sizes and the existing distance/MathEval
background fields retain their previous behavior. `ConstantMeshPolicy` can
override size and halo and define local `BoxRefinement` regions. An opt-in
`StructuredMeshPolicy` requests transfinite rectangular surfaces, node counts,
Progression or Bump grading, and explicit recombination. It can use
`nonrectangular="unstructured"` for the documented fallback or
`nonrectangular="error"` for an actionable failure.

For four-line rectangular OCC faces, opposite sides share transfinite counts.
Across adjacent eligible faces the backend reconciles a shared edge to the
largest requested count; incompatible distribution laws fail explicitly.
Faces that are not four-line rectangles are skipped or rejected as configured.
Mixed triangle/quad output is rejected before scikit-fem import. Triangles use
`MeshTri`; quadrilaterals use `MeshQuad` and a matching `ElementQuad`.

For smooth size transitions around local refinements and material boundaries,
the Gmsh background target size is ramped with distance:
`h(d) = h_min + (h_max - h_min) min(1, max(0, d/L))`; multiple influences are
combined with Gmsh's Min field. This controls requested sizes for unstructured
meshing but does not guarantee a strict element size ratio. Transfinite curves
override background sizing along those curves. Official Gmsh documentation
confirms that a `Box` field with positive `Thickness` interpolates `VIn` and
`VOut` through a transition layer, and that `Distance`, `MathEval` and `Min`
fields can express and combine target-size profiles. This is the WP1 approach
for smooth target element-size transitions where structured curves do not
override it; it does not create a nonmatching finite-element interface, which
is WP2 scope. These APIs are documented in the [Gmsh reference
manual](https://gmsh.info/doc/texinfo/gmsh.html).
The element APIs were also checked against scikit-fem's
[MeshQuad/ElementQuad documentation](https://scikit-fem.readthedocs.io/en/stable/api.html);
the project uses Gmsh 4.14.1 and scikit-fem 11.0.0.

## Actual dependency graph

`mesh.problem` remains a broad compatibility facade. CAD construction, physical
tagging, unstructured generation/import and transfinite constraints are now
separate mixins in `mesh/gmsh_geometry.py`, `mesh/tags.py`,
`mesh/unstructured.py` and `mesh/transfinite.py`. The facade still imports
Gmsh, meshio, scikit-fem, SciPy and Matplotlib. The current solver imports the shared domain
enum, not physics modules. Magnetic problem imports mesh and circuit modules;
the mesh module imports circuit definitions, so this dependency is directional
and importable, but still represents coupling knowledge that later work may
separate. Gmsh remains process-global; its current lifecycle finalizes a
previous session before creating new geometry and finalizes after mesh export.
Exception-safe lifecycle ownership remains unaddressed in WP1.

## Installable public API inventory

| Public module | Current public entry points |
|---|---|
| `scikit_femm.geometry` | `Geometry`, `Node`, `Line`, `CircleArc`, `Sector` and existing geometry helpers |
| `scikit_femm.core` | `Material`, `Boundary`, `BoundaryModel`, `AnalysisDomain`, `LengthUnit`, `AutoMeshOption`, `FemmFields` |
| `scikit_femm.materials` | `MeshPolicy`, `ConstantMeshPolicy`, `StructuredMeshPolicy`, `BoxRefinement`, `ResolvedMeshPolicy`, `resolve_mesh_policy` |
| `scikit_femm.mesh` | `skFemProblem`, mesh-related FEMM node/label classes, `get_si`, `apply_material_mesh_fields`, triangle/quad import |
| `scikit_femm.mesh.interface` | Generator-independent `MeshInterface`, `InterfaceSide`, `InterfaceKind`, `TraceGeometry`, `PolylineTrace`, `InterfaceMapping`, `InterfaceMetric` |
| `scikit_femm.mesh.conforming` | `build_conforming_interface`, `ConformingInterface`, quadrature/field/flux observation data; zero additional DOFs or constraints |
| `scikit_femm.mesh.trace` | Shared `InterfaceQuadrature`, `FieldTraces`, `FluxBalance`, topology and scalar diagnostic helpers; conforming data imports retained |
| `scikit_femm.mesh.nonconforming` | `build_stationary_interface`, `StationaryInterface`; independent scalar P1/Q1 traces and common intersection quadrature |
| `scikit_femm.physics.magnetic` | magnetic materials/constitutive models, boundary models, `MagneticProblem` and existing formulation helpers |
| `scikit_femm.physics.thermal` | thermal materials/models, `HeatProblem`, thermal weak-form helpers |
| `scikit_femm.physics.electrostatic` | `ElectrostaticProblem/System/Solution`, `ElectrostaticMaterial`, `ElectrostaticConstitutiveModel`, `IsotropicPermittivityModel`, `AnisotropicPermittivityModel`, `TabulatedPermittivityModel`, fixed-V/normal-D/Robin boundary models, `FloatingConductorModel`, `EPSILON_0` |
| `scikit_femm.coupling` | `CurrentSource`, `VoltageSource`, `FieldCircuit`, `CircuitNetwork`; lazy mortar exports `DirichletData`, `MortarCoupling`, `MortarSystem`, `MortarSolution`, `MortarDiagnostics`, `build_mortar_coupling` |
| `scikit_femm.solvers` | `Solver` |
| `scikit_femm.solvers.linear` | generic `solve_linear_system`, `LinearSolveResult`; exact Dirichlet elimination and scaled free-residual diagnostics |
| `scikit_femm.post` | existing postprocessor constructors, `MagneticFieldEvaluator`, `JouleLossEvaluator/Report`, `ConductorSample`, `MaxwellStressEvaluator`, `WeightedStressEvaluator`, `StressResult/Mask`, `harmonic_stress_mask`; also exported by compatibility module `post.magnetic` |
| `scikit_femm.visualization` | geometry/field plotting, export and thermal-history animation |
| `scikit_femm.post.scalar` | `ScalarFieldEvaluator`, native value/gradient maps, scalar validation and physical quadrature weights |
| `scikit_femm.post.electrostatic` | `ElectrostaticPostprocessor`, `capacitance_matrix`, `CapacitanceMatrixResult`; also exported from `post` |

The migration does not retain old `Project.*` import paths. All tracked Python
examples now import `scikit_femm`; `rg` checks are part of final validation.
Constructor compatibility within the migrated package is maintained by moving
the original implementations, not rewriting them. Star exports remain broad
in physics modules because the original examples consume multiple constructors
there; an explicit narrow `__all__` is deferred until tested public API
deprecation work is approved.

## Runtime and reproducibility

`pyproject.toml` installs the `scikit_femm*` package and declares bounded
runtime dependencies. Gmsh API and native DLL are pinned to 4.14.1. The PyPI
wheel installed on the captured Windows host contains the Python API but lacks
the matching native DLL, so `scripts/setup-gmsh.ps1` installs the official
4.14.1 Windows SDK into the user's local application data and sets `PATH` and
`PYTHONPATH` in the invoking PowerShell session. Do not load `D:\Code\gmsh`'s
5.0.0 API against that 4.14.1 native DLL.

## WP1 regression acceptance and limitations

`tests/test_geometry_mesh.py` covers primitive transforms, arc selection and
connectivity, material-label/physical-tag mapping, named arc boundaries,
unstructured triangle generation, four adjacent material-owned policies,
conforming shared-edge counts, quadrilateral generation/import/Basis creation,
local skin-region refinement, and progression grading along a skin-normal edge.
The default material policy resolves the existing `mesh_size` unchanged.
No new mesh fixture files are stored.

The rectangle recognizer uses a relative geometric tolerance of `1e-6` to
account for approximately `5e-8` coordinate perturbations seen after OCC
fragmentation. This tolerance is applied to orthogonality and opposite-edge
length comparisons. It does not classify curved, nonrectangular, or fragmented
multi-loop surfaces as structured. Policy incompatibility and mixed-cell
outputs produce errors instead of silently changing element families.

## Invariants and acceptance criteria

## WP2 conforming interface layer

The approved WP2 starts with metadata and topology for already shared DOFs.
`mesh/interface.py` distinguishes same-mesh conformity, independent stationary
traces and future moving air-gap traces. Each side keeps its own mesh/domain,
frame, facet/cell/node/DOF IDs and geometric components. The geometric protocol
provides positions, directed tangents and parameter-to-line Jacobians.
`mesh/conforming.py` adapts shared scikit-fem facets to scalar trace evaluation
and physical integration without modifying production assembly.

Explicit planar depth and axisymmetric `azimuthal_span*r` metrics avoid
implicit geometric factors. Complex values are retained and diagnostic norms
use conjugate magnitudes. Normal flux is supplied by the physical caller;
the layer does not reinterpret magnetic `A_phi` as a scalar thermal field.
The moving descriptor remains metadata only; the stationary independent-mesh
implementation is described below.

The design, method comparison, sources and API example are in
[wp2-interfaces.md](wp2-interfaces.md). The conforming stage passes 29 cases
plus all 14 previous regressions. These tests remain unchanged after the
stationary implementation. WP3 requires separate authorization.

## WP2 stationary independent-mesh coupling

The owner approved the proposed mortar-Lagrange-multiplier method.
`mesh/trace.py` extracts common topology, observation data and integration
helpers from `mesh/conforming.py`; the latter retains public data re-exports.
`mesh/nonconforming.py` binds two native scalar P1/Q1 bases and physical
boundary facet groups to identical quadrature points, subdividing at the union
of both traces' arclength breaks. Position and normal checks use coordinate-
scaled machine roundoff, without snapping or fixed decimal rounding. It keeps
independent node/DOF IDs and supplies no volume meshing behavior.

`coupling/mortar.py` receives existing native physics matrices/loads, builds
physical-weighted B blocks and a multiplier mass, merges only open-trace
endpoint pairs through a Boolean prolongation P, and assembles the sparse
saddle system. Modified P1 multipliers on open traces are constant on the
endpoint intervals and retain a partition of unity; closed traces use full
periodic P1 hats. Strong Dirichlet elimination propagates endpoint values and
lifts both primal and multiplier equations. The supplied magnetic/thermal
operators retain their complex dtype, coefficients and symmetry properties.
The reference solve uses SciPy `spsolve`; rank/gauge/singularity failures are
reported without regularization. Small-system stability and condition
diagnostics are separate opt-in operations.

The dependency is from coupling to the stationary trace adapter and generic
metadata. Circuit exports keep their existing eager behavior; mortar exports
are lazy so importing the circuit module from the broad mesh facade does not
re-enter a partially initialized mesh package. No physics module imports the
new mortar implementation. There is no implicit change to existing Solver or
problem constructors; callers explicitly assemble the two-domain system.

The supported scope, equations, sign/metric conventions and usage are in
[wp2-mortar.md](wp2-mortar.md). All 79 cases pass, including 36 new mortar
cases and the unchanged 43 accepted tests. Support is scalar P1/Q1 on one
coincident straight-sided component with an identity stationary mapping.
Higher-order, vector/DG/curved, automatic crosspoint graphs, interior trace
Dirichlet prescriptions, nonlinear/time/circuit mortar orchestration and
moving/finite-gap equations require further work. Existing workflows and
MeshPolicy behavior are preserved. This records the WP2 checkpoint; WP3 follows.

## WP3 actual postprocessing architecture

```text
post/base.py          postprocessor contracts, linear/quadratic functionals
post/fields.py        native scalar FE values/curl, physical quadrature measures
post/integrals.py     flux, potential, assembled linear and reversible BH energy
post/losses.py        current-step E/J, circuit gradV, Joule categories/samples
post/stress.py        oriented air contours, planar harmonic masks/weighted stress
post/magnetic.py      compatibility facade and explicit supported exports
```

Provider-to-consumer dependencies are shown below; all implementations also
use `base`. The integral layer consults the magnetic
LosslessBHCurveModel type lazily to restrict its state-free energy law. Native
physics matrices and circuit metadata are supplied by the existing problem;
no physics-specific branch is added to the generic solver. MeshPolicy,
mesh generation and mortar are unchanged. `post/__init__.py` continues to
re-export the facade without modification.

```mermaid
graph TD
  base[post.base] --> fields[post.fields]
  fields --> integrals[post.integrals]
  fields --> losses[post.losses]
  fields --> stress[post.stress]
  losses --> stress
  magnetic[physics.magnetic LosslessBHCurveModel] --> integrals
  integrals --> facade[post.magnetic compatibility facade]
  losses --> facade
  stress --> facade
  fields --> facade
  base --> facade
```

The single point B evaluator differentiates FE shape functions directly.
It supports scalar P1/P2 triangles and Q1/Q2 quads, one-sided cell selection,
complex coefficients and valid boundary points. Axisymmetric Br/Bz now match
the isotropic Aphi assembly, including its existing `r+1e-10` away from the
axis; the regular axis uses `Bz=2*dA/dr`. Physical weights are depth and `2*pi*r`
without a minimum-radius volume clamp. Linear planar energy applies depth to
the per-unit-depth matrix. Reversible BH energy uses quadrature and the exact
antiderivative of the material's piecewise-linear H, with matching constant
end extrapolation. The underlying constitutive laws and matrices are unchanged.

The loss layer reconstructs E from induced A and solved/imposed/material gradV,
reads scalar/per-element runtime conductivity at evaluation, and separates
conduction dissipation from impressed source work. Explicit peak/RMS/DC/BE
conventions control averaging. Copper and iron labels categorize the same
conductor loss; no inferred hysteresis term is added. The legacy Ohmic scalar
constructor is retained, including its output modes; its matrix is the prepared
induced-only snapshot, while evaluation includes the full electric field.

The new stress API chooses outward normals from enclosed cells and validates
closed topology, with optional actual air-material checks on both adjacent
cells. Axisymmetric contours return net axial force. The planar weighted
alternative solves a Laplace mask only on a selected source-free air shell,
then integrates `-T*grad(w)` and its moment. Masks retain native mesh/space
ownership and immutable data; their free-system residual is reported. This
auxiliary solve does not change the magnetic mesh or field method.

The 79 prior tests remain unchanged; 47 new cases cover characterization,
analytical fields/energy, harmonic/DC/BE loss and power balance, graded quads,
air restrictions, Lorentz force, nonzero dipole torque, contour sensitivity
and weighted-stress refinement. Migration and source links are in
`wp3-postprocessing.md`, measurements in `baseline.md`, and all file changes
in `audit.md`. Remaining physical limits include the unchanged anisotropic
Aphi form/circuit measure conventions, lossy/history-dependent stored energy
and moving-band/axisymmetric weighted stress. This records the WP3 checkpoint.

## WP4 actual stationary electrostatic architecture

```text
physics/electrostatic/materials.py    Material subclass and linear dielectric laws
physics/electrostatic/boundaries.py   fixed V, normal D, Robin, charge-driven conductor
physics/electrostatic/forms.py        metric-explicit Poisson and boundary forms
physics/electrostatic/problem.py      stationary assembly, conductor/gauge topology
physics/electrostatic/__init__.py     public constructors
solvers/linear.py                    generic sparse Dirichlet solve/residual
post/scalar.py                       common scalar FE probes/physical weights
post/electrostatic.py                 solved-snapshot E/D/energy/charge/capacitance
examples/electrostatic/capacitor.py    planar and circular-plate SI examples
```

```mermaid
graph TD
  core[core.Material and Boundary] --> emat[electrostatic.materials and boundaries]
  policy[materials.mesh_policy] --> emat
  geom[existing mesh.problem CAD facade] --> estat[electrostatic.problem]
  emat --> estat
  forms[electrostatic.forms] --> estat
  scalar[post.scalar] --> estat
  linear[solvers.linear] --> estat
  scalar --> magpost[existing post.fields magnetic evaluator]
  scalar --> epost[post.electrostatic]
  estat --> snapshot[ElectrostaticSolution snapshot]
  snapshot --> epost
  epost --> example[capacitor example]
```

ElectrostaticMaterial derives directly from core.Material and inherits its
optional material-owned MeshPolicy; permittivity laws stay physics-specific.
Their output is absolute SI (n_elements,2,2) real SPD tensors, while user
constructors take relative isotropic/principal permittivities. External tables
remain linear in V; only evaluated external scalar/element fields are read.
No material history/nonlinear solver is introduced in this milestone.

ElectrostaticProblem inherits the existing CAD/label/mesh facade, including
stable physical groups and the triangle/quad MeshPolicy routes. It owns a
separate `domain='static'` assembly/solve API. No enum overloading of harmonic
electrostatics or physics-specific branch in the generic time/Picard Solver is
added. Conforming material interfaces share existing DOFs. Ideal floating
electrodes collapse exterior trace DOFs with a sparse Boolean map and prescribed
total charge; pure-Neumann components require compatible loads and explicit
gauges. A generic sparse direct Dirichlet helper provides residual/singularity
diagnostics without knowing electrostatic physics.

The stationary weak form and postprocessing use depth or exact 2*pi*r once.
Scalar V has no Aphi/r term or radius clamp. Generic scalar probe/weight code
was extracted from post.fields into post.scalar; old helper imports and all
magnetic curls remain valid. Assembly snapshots retain read-only V, dielectric
tensors, source arrays and boundary data for reproducible E/D/energy/charge
evaluation after external parameters change. Raw gradient flux is distinct
from conservative electrode reaction charge, with explicit shared-corner limits.
The Maxwell capacitance matrix reuses one assembly for unit-voltage columns,
without modifying boundaries or correcting reciprocity/row sums afterwards.

The 55 new cases and all 126 prior cases pass. Validated domains are planar/
axisymmetric real stationary linear dielectrics, isotropic/rotated anisotropic/
external-table models and scalar P1/P2/Q1/Q2 elements. Electrode/Poisson patches,
normal/tangential interface continuity, charge/energy balances, floating/gauge
conditions, multi-terminal capacitance, refinement, Gmsh tags/policies and the
FEMM square-capacitor reference are covered. Sources, usage, assumptions and
limits are in `wp4-electrostatics.md`, measurements in `baseline.md`, all file
changes in `audit.md`. EQS, history/nonlinear/complex laws, general periodic/open
boundaries, electrostatic forces and curved geometry are not claimed implemented.
# WP5 solver extension (2026-10-20)

`solvers/nonlinear.py` owns residual scaling and real-block numerical tangents;
`solvers/linear.py` owns direct/GMRES/MINRES solves. `Solver` owns transactional
steps, Picard/Newton/hybrid iteration, line search and reports. Optional problem
hooks provide runtime preparation and an exact residual Jacobian. There is no
new physics-specific branch in the solver. See `wp5-solvers.md` for contracts,
equations, measured cost and history restrictions. Fixed relaxation is honored;
failure always raises and never commits material state.

# WP4 EQS completion

Stationary electrostatics and explicit harmonic/transient `EQSProblem` share
`solvers/potential.py` for conductor constraints/gauges and `post/scalar.py`
for FE reconstruction/metrics. EQS materials/boundaries/forms remain owned by
`physics/electrostatic/`; `post/eqs.py` supplies E/D/J, losses and power/charge
balance. The generic magnetic/thermal Solver has no EQS-specific branch.
See `wp4-eqs.md` for equations, interfaces and polarization-state restrictions.

## WP8: thermal-front-following mesh (separately authorized)

The monitor equidistributes radial rows, with shared connectivity and positive
quad widths, while preserving all air-facing boundary nodes. The native FE mesh
is authoritative after mapping. Gmsh IDs describe the seed only. Exact cell/DOF
identity restricts A to the billet; exterior interpolation checks convex-cell
containment. Nearest values never replace geometric point location.

Heat remapping solves enthalpy moments with a consistent cp tangent and 2*pi*r
weights. Polygon triangulation is used solely for integration. Native Q2 basis
evaluation and existing magnetic/thermal weak forms remain in effect. Reject
remap convergence, support, geometry or quadrature failures before replacing the
accepted state. Reset linear solver caches on mesh change and recompute EM.
Atomic checkpoints contain the complete active mesh, fields and restart ledger;
variable nodal histories are not represented as a fixed rectangular array.

## Complete article-time validation and weak-row linear checks

The plotting module restores saved native mesh coordinates and connectivity,
checks the fingerprint and DOF ordering, and evaluates the saved fields without
another EM solve or field transfer. Each plotted state owns its mesh. It emits
article counterparts, field/solver/remap diagnostics, actual Gmsh mesh exports,
and separate discrete-BE versus physical-enthalpy energy accounting. The fresh
0--80 s article-data run is complete; it supersedes the earlier lack of a full
adaptive prehistory without replacing the historical frozen-state experiment.

`RecycledLUSolver` now checks both global and row-scaled linear backward error.
Weakly excited rows must satisfy the existing linear tolerance; otherwise the
current matrix is refactorized and checked again. This changes linear accuracy
validation, not assembly, material laws, nonlinear tolerances or mesh identity
rules. Consistent sparse magnetic Newton tangents remain a recorded follow-up.

## WP9: sparse Newton and field-owned penetration refinement

Physics problems expose `assemble_residual_jacobian`. Magnetic/thermal modules
own their element chain rules; `solvers/tangents.py` owns generic sparse scatter,
cache, real-block and reduced-DOF operations. Solver retains custom tangents,
the small numerical oracle, Picard recovery and strict row residual acceptance.
Electric systems use exact affine residual/Jacobian operators with existing
conductor/gauge constraints. The material-owned MeshPolicy API is unchanged.


The conforming observer reuses its existing exact straight-edge reference chart
also for native facet initialization, avoiding volume-inverse iteration on
thin quad edges. Native gradient/normal/measure assembly and shared DOFs remain
unchanged. Post-EM label updates preserve each cell's current conductivity.
An optional uniform-cold snapshot provides only an EM initial guess after
parameter/T0 checks; the new mesh and EM solution are always recomputed.


Penetration grid retention uses the actual normalized cell density integral
with an exact piecewise-constant monitor chart. Integer-count overhead is
bounded by two cells per end-trace size band, permitting later hot coarsening.
The previous temperature monitor, material MeshPolicy API, nonlinear residual
gate and eight-correction failure budget remain unchanged.


## WP9 field-independent penetration envelope
