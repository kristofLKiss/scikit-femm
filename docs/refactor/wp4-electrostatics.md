# WP4 stationary electrostatics: design and validation

The owner authorized the electrostatic base problem, materials/models and
postprocessor. This milestone is real, stationary, linear electrostatics.
Frequency-domain conduction/displacement and time-dependent EQS are separate
WP4 milestones, not an electrostatic frequency parameter. WP5 is not started.
Pre-change source is preserved at `57eb0be` on the local branch history.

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
