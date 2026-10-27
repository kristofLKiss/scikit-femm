# Follow-up status

This note describes the stationary milestone. The later harmonic/transient EQS
completion is implemented and validated in [wp4-eqs.md](wp4-eqs.md); current
architecture, package validation and migration are in [wp6-packaging.md](wp6-packaging.md).

---

Historical design/audit and measured milestone records follow.

# WP4 stationary electrostatics: design, implementation and validation

The owner authorized the electrostatic base problem, materials/models and
postprocessor. This milestone is real, stationary, linear electrostatics.
Frequency-domain conduction/displacement and time-dependent EQS are separate
WP4 milestones, not an electrostatic frequency parameter. WP5 is not started.
Pre-change source is preserved at `57eb0be` on the local branch history.
Status: the stationary milestone is implemented and validated, ready for owner
acceptance. Pre-implementation design checkpoint: `9c8429d`; source/tests:
`98a96c0`. The full suite passes 181 cases (126 unchanged plus 55 new), with
17 existing warnings in 6.17 s. EQS frequency/time remains unimplemented.

## Equations, units and signs

```text
E = -grad(V),  D = epsilon E,  div(D) = rho_free
-div(epsilon grad(V)) = rho_free
a(V,v) = integral grad(v).epsilon.grad(V) dOmega
a(V,v) = integral rho_free*v dOmega - integral q_n*v dGamma
q_n = D.n_domain
Robin: q_n = alpha*V - source  ->  a += integral alpha*V*v,
                                     rhs += integral source*v
```

Use SI: V volts, E V/m, epsilon F/m, D C/m^2, rho_free C/m^3 and
surface q_n C/m^2. Geometry from the FEMM-style CAD facade uses its declared
LengthUnit; imported in-memory meshes are already SI. Physical measures are
depth*dA (planar) or 2*pi*r*dA (axisymmetric), exactly once in all forms and
postprocessing. Axisymmetric scalar V has no Aphi/r term, radius clamp or
inverse-radius singularity. The natural axis condition is symmetry; do not
force V=0 there. The material tensor is real symmetric positive definite.
Use scipy.constants.epsilon_0 (record the runtime value/version) for relative
permittivity; the public model returns absolute SI tensors.

The dielectric-domain normal points into an adjacent conductor. Consequently
electrode charge Q=-integral D.n_domain. At fixed DOFs the algebraic reaction
K*V-f is the conservative discrete electrode charge. Raw facet-gradient flux
is a separate diagnostic and converges under refinement. Shared Dirichlet
corner reactions cannot be uniquely assigned to separate electrode labels;
reject ambiguous per-electrode reaction queries instead of double counting.
The global balance uses the union of fixed DOFs once.

## Architecture and supported models

- `post/scalar.py`: extract the WP3 scalar value/gradient probe and physical
  weight helpers unchanged; magnetic evaluation delegates to them. Preserve
  old helper imports through `post/fields.py` and rerun accepted tests.
- `physics/electrostatic/materials.py`: ElectrostaticMaterial derives from
  core.Material and inherits mesh_policy; it owns a permittivity model and
  charge_density. Constant isotropic, rotated anisotropic and externally
  parameterized tabulated isotropic models are linear in the unknown V.
  The table defaults to range errors; constant end extrapolation is explicit.
  Reject complex, nonpositive, nonsymmetric, field/history-dependent laws in
  this stationary milestone. Do not add a nonlinear solver here.
- `physics/electrostatic/boundaries.py`: fixed V, outward normal D, coercive
  Robin (alpha>=0), and equipotential floating conductors with prescribed Q.
  Reuse core.Boundary and existing CAD physical labels. Allow spatial real
  boundary/source functions, not implicit time histories.
- `physics/electrostatic/problem.py`: reuse skFemProblem only for existing
  geometry, labels and meshing; own static assembly and explicit solve facade.
  Select matching P1/P2 or Q1/Q2 elements. Validate complete nonoverlapping
  material assignment, true exterior boundary facets and real evaluated data.
  Keep domain='static', with no frequency/time API. Do not route through the
  legacy time/sweep Solver or add physics branching to it.
- `solvers/linear.py`: small generic sparse Dirichlet solve with finite-value,
  singular-system and scaled free-residual checks. No constitutive knowledge.
- `post/electrostatic.py`: V/E/D at points/quadrature, stored energy
  W=integral(E.D)/2, volume charge, raw boundary flux, reaction electrode
  charge, two-terminal capacitance and a reciprocal Maxwell capacitance matrix.
  Use immutable solution coefficient/material snapshots; no field smoothing.

Floating conductors collapse their boundary DOFs to one unknown through a
sparse Boolean prolongation P. Add prescribed Q to that reduced RHS, giving
sum(KV-f)_conductor=Q. Reject touching/overlapping independent conductor traces
and fixed/floating overlap. Pure-Neumann components need charge compatibility
and an explicitly supplied gauge; a gauge must not silently absorb charge.
Diagnose every disconnected unanchored component. No penalty or redundant
multiplier is introduced for already shared dielectric DOFs.

Capacitance is defined only for charge-free linear dielectric problems with
equipotential electrodes, homogeneous insulating remaining boundaries and a
nonzero voltage difference. Multi-terminal capacitance uses repeated unit-
voltage solves without mutating user boundary conditions. Test symmetry,
zero row sums, positive semidefiniteness and W=V^T*C*V/2. Charge-driven floating
conductors are separately validated. No inferred capacitance from a charged
volume, arbitrary open boundary or spatially varying electrode voltage.

## Validation and references

Before new equations, rerun the accepted 126 cases; after extracting scalar
helpers, rerun them again. Add analytical planar/axisymmetric parallel plates,
series dielectric layers, rotated anisotropic patches, volume-charge Poisson
patches, Neumann/Robin signs, gauges/charge balance and floating conductor
tests. Verify E tangential continuity and normal D conservation across material
interfaces. Refine manufactured fields and coaxial capacitors; separate raw
flux from conservative reactions. Exercise existing Gmsh material MeshPolicy,
physical boundary tags and triangle/quad routes. Save no mesh fixtures.

FEMM inspiration is the material/label/conductor workflow and reported charge/
energy, not a source-code port. Consult read-only
`FEMM/belasolv/prob1big.cpp` (dielectric stiffness, charge and boundary terms),
`belasolv/femmedoccore.cpp` (material/conductor data),
`femm/belaviewDoc.cpp` (E/D/integrals), and `manual/eleclua.tex` (public outputs).
Public sources: [FEMM manual](https://www.femm.info/Archives/doc/manual.pdf),
[MFEM electrostatics and normal-D boundary convention](https://mfem.org/electromagnetics/),
[scikit-fem Poisson assembly/condensation](https://scikit-fem.readthedocs.io/en/stable/gettingstarted.html).
Read-only scikit-fem ex01 and cell/facet basis APIs and Gmsh api/gmsh.py are
consulted; runtime remains scikit-fem 11.0.0 and Gmsh 4.14.1, not reference API 5.
The [FEMM square-capacitor tutorial](https://www.femm.info/doku/doku.php?id=electrostaticstutorial)
reports 90.66 pF for inner/outer square sides 2/4 cm, air and depth 1 m.
Reproduce the quarter geometry, multiply charge by four, refine independently
and compare within 2%: the published default-mesh value is an approximate
reference, not an exact solution or a matching-mesh/binary comparison.

Record all tolerances, errors, wall time, full regression and per-file changes.
Existing magnetic/thermal/circuit formulations, MeshPolicy and TEAM36 data stay
unchanged. All commits are local; reference repositories remain read-only.

## Actual API and workflow

```python
import numpy as np
from skfem import MeshQuad
from scikit_femm.core import Boundary
from scikit_femm.physics.electrostatic import (
    ElectrostaticProblem, ElectrostaticMaterial, IsotropicPermittivityModel,
    ElectrostaticDirichletModel, FloatingConductorModel,
)
from scikit_femm.post import ElectrostaticPostprocessor, capacitance_matrix

mesh = MeshQuad.init_tensor(np.linspace(0, 0.02, 9), np.linspace(0, 0.01, 7))
mesh = mesh.with_subdomains({'glass': lambda x: np.ones(x.shape[1], dtype=bool)})
mesh = mesh.with_boundaries({'ground': lambda x: x[0] == 0,
                            'plate': lambda x: x[0] == 0.02})
p = ElectrostaticProblem(mesh, geomtype='planar', depth=0.1)
p.add_material(ElectrostaticMaterial('glass',
    constitutive_model=IsotropicPermittivityModel(relative_permittivity=4)))
p.add_boundary(Boundary('ground', ElectrostaticDirichletModel(0)))
p.add_boundary(Boundary('plate', ElectrostaticDirichletModel(10)))
result = p.solve()
post = ElectrostaticPostprocessor(result)
fields = post.at_points([[0.005], [0.004]])  # V, E, D, energy_density
capacitance_F = post.capacitance('plate', 'ground')
energy_J = post.energy()
charge_C = post.charge('plate')
maxwell_C = capacitance_matrix(p, ['ground', 'plate']).matrix
```

The executable `examples/electrostatic/capacitor.py` builds planar rectangular
and axisymmetric circular parallel plates. Run
`python -m examples.electrostatic.capacitor` from the repository. In-memory
coordinates are SI; depth is supplied in the declared LengthUnit (default m).
CAD workflows use the existing `create_gmsh_geometry`, `add_material`,
`define_block_label`, boundary segment/arc assignment and `create_skfem_mesh`.
An ElectrostaticMaterial inherits `Material.mesh_policy` unchanged; actual
Gmsh tests exercise material-owned structured policies and triangle/quad imports.

Unspecified exterior boundaries are zero normal D. Neumann data are outward
from the dielectric. Robin uses `q_n=alpha*V-source`, with alpha in F/m^2 and
source in C/m^2; alpha must be nonnegative. Spatial boundary and volume source
functions receive physical coordinates with shape `(2, ..., n_points)`.
Static real scalar, local/global element arrays and quadrature source arrays
are validated; no callable is interpreted as a time history. External material
parameter arrays in `p.fields` have one entry per mesh element (or are scalar).
Tabulated parameter units are chosen consistently by the caller.

Floating conductors are ideal equipotential exterior traces; remove metal
interiors from the dielectric mesh. Disconnected trace pieces may share a
single conductor name and potential. Its total charge is in C, not a density.
Independent conductors may not touch; the symmetry axis alone has zero area
and cannot be a floating electrode. Pure-Neumann solves require
`p.solve(gauges={native_dof: potential})`, one gauge for each unanchored connected
component, after charge compatibility. Robin anchors remove that gauge need.
The sparse direct solver default free-residual acceptance is 1e-10, exposed as
`residual_tolerance`; analytical tests demand less than 1e-13. No penalty or
artificial mass is inserted. ElectrostaticProblem uses its own stationary
`solve()` facade; do not use the legacy time/frequency Solver.

Results hold native FE potentials, reactions, electrode potentials/charges,
free residual, global charge balance and read-only coefficient/material arrays.
Postprocessing reads the solved snapshot, not later problem parameter edits.
At material interfaces pass `cells=...` to choose a one-sided E/D trace; do
not average different permittivities. Per-material energy/volume-charge
selections support empty selections and reject duplicates. Boundary flux is
from a selected true exterior facet set; electrode reaction charge has the
opposite sign to dielectric outward flux. Ambiguous shared-corner reaction
charges are rejected; group that electrode's facets before assembly or use
the explicitly approximate raw flux diagnostic.

Two-terminal capacitance supports reaction, energy and raw-flux methods; it
requires charge-free dielectric, equipotential terminals, nonzero voltage
difference and insulating remaining boundaries. Neutral floating electrodes
may be eliminated; separately charged ones require a different observable.
For additional voltage terminals use the Maxwell matrix. Matrix construction
assembles once, applies unit-voltage boundary snapshots and solves columns
without modifying the problem, and rejects shared electrode DOFs. No matrix
symmetrization or row-sum correction hides discretization/assembly errors.

## Executed results, limits and migration

The accepted suite passed 126 cases before implementation (9.74 s), and again
after extracting generic probes (5.20 s). The final 181-case suite has zero
failures/errors/skips; measured errors, refinement tables, intermediate runs
and CLI results are in `baseline.md`. Highlights: plate potential error
3.05e-14 V, capacitance relative error 5.18e-14, three-electrode C symmetry
error 1.78e-16, and refined FEMM-square result 90.73384 pF (0.08145% from the
published approximate default-mesh 90.66 pF). The reference 2% budget was
specified before implementation and was not changed to match the result.

`scipy.constants.epsilon_0` is 8.8541878188e-12 F/m on SciPy 1.16.2. This is
not FEMM's historical rounded constant; the relative difference is negligible
for this approximate mesh comparison. No FEMM source, mesh fixture or solver
binary is copied. Full read-only reference usage is above.

Supported physics is real linear SPD dielectric response, frozen with respect
to V, on validated straight-sided P1/P2 triangle and Q1/Q2 quad meshes in planar
or axisymmetric geometry. Real anisotropy and external-parameter tables are
supported; history, nonlinear E-dependent response, complex/dispersive epsilon,
conductivity, EQS frequency/time, polarization/remanence models, open-boundary
transformations, periodic electrostatic conditions, curved/high-order mesh
geometry and electrostatic force/torque need separate derivation/validation.
No arbitrary radius regularization appears in electrostatic assembly.

The generic scalar probes/weights moved from post.fields into post.scalar;
old helper imports remain available and the magnetic curl is unchanged.
No old constructor, tracked source file or benchmark input was removed. The
old broad mesh facade is reused for CAD only; its magnetic/thermal/time code
is unchanged. No large-scale performance/memory benchmark or full TEAM36 run
is claimed. All 18 file changes and remaining risks are listed in `audit.md`.
