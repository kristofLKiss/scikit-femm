# WP2: mesh interfaces, method comparison and stationary coupling

Status: conforming metadata/topology and the owner-approved stationary
mortar-Lagrange-multiplier implementation are validated. All 79 cases pass:
29 conforming cases, 36 mortar cases and 14 prior baseline cases. The original
comparison below informed the owner's selection; the implemented spaces,
endpoint equations, API and limits are in [wp2-mortar.md](wp2-mortar.md).
No WP3 work is included.

## Three separate interface contracts

| Use case | Topology / unknowns | Mapping | Current implementation scope |
|---|---|---|---|
| Conforming, one mesh | Both domains reference the same mesh facets, nodes and continuous scalar FE trace DOFs | Identity in one physical frame | Detect and orient topology; evaluate both traces and normals; integrate diagnostics. Add zero unknowns and zero constraints. |
| Stationary nonconforming | Independent mesh and DOF identifiers on the two sides | Coincident geometric traces with independently sampled parameters | Common trace-intersection quadrature and mortar coupling for scalar P1/Q1, modified open/periodic closed multipliers, endpoint identification, sparse saddle solve and diagnostics. |
| Future moving air gap | Independent rotor/stator traces, mesh IDs and frames; traces may lie at different radii | Angular parameter, offset, period and complex phase metadata | Reserve this representation; do not identify a finite air-gap band with a zero-thickness continuity interface. No motion equation, band element or torque formula is selected here. |

`mesh/interface.py` contains generator-independent descriptors:
`MeshInterface`, `InterfaceKind`, `InterfaceSide`, `TraceGeometry`,
`PolylineTrace`, `InterfaceMapping` and `InterfaceMetric`. Each side owns
its domain, mesh and frame IDs, local facets/cells/nodes/trace DOFs and
geometric trace components. Independent sides need not share node numbers,
coordinates or discretization. A geometric trace protocol permits a later
analytic circular trace without replacing the interface contract. The
protocol supplies position, directed unit tangent and the line Jacobian
`ds/dparameter`, so an angular chart can carry its own geometric measure.

`mesh/conforming.py` binds a scikit-fem Basis to this metadata via
`build_conforming_interface`. Material subdomain membership and `mesh.f2t`
determine true shared facets; coordinate proximity is never used to pair
independent meshes. Disconnected components and closed loops are retained;
branched traces require explicit splitting. Each component has an ordered
node chain and facet direction signs. Physical normals point outward from
each named domain and are independent of chain traversal direction.

The adapter supports continuous scalar H1 traces, initially validated with
P1/P2 triangles and Q1/Q2 quads. Sparse trace evaluation matrices map the
existing global DOFs to common physical quadrature points. These are
observation operators, not coupling equations. The two trace maps must agree
up to roundoff; discontinuous or vector-valued spaces fail explicitly.
Rebuild the descriptor/adapter after changing the mesh or FE space. Default
side IDs use `mesh_id/domain_id` and remain unchanged when side order is
reversed. Callers should supply stable mesh/interface IDs in larger models.
The legacy `mesh` package facade still eagerly imports its Gmsh-dependent
problem constructors; the new metadata module itself neither queries Gmsh
nor uses CAD tags. Removing that pre-existing import behavior is outside
this interface change.

### Conforming API example

```python
from skfem import Basis, ElementTriP2
from scikit_femm.mesh import InterfaceMetric, build_conforming_interface

# mesh.subdomains must contain the two nonoverlapping material groups.
basis = Basis(mesh, ElementTriP2())
interface = build_conforming_interface(
    basis, "left", "right", interface_id="material-contact",
    mesh_id="model-mesh", metric=InterfaceMetric(depth=0.01),
)
traces = interface.evaluate(global_solution)  # one existing global vector
jump_norm = interface.l2_norm(traces.jump)
# For thermal conductivity k0/k1; magnetic fluxes must be supplied from
# their own formulation instead of assuming this diffusion expression.
q0 = -k0 * (traces.gradients[0] * interface.quadrature.normals[0]).sum(axis=0)
q1 = -k1 * (traces.gradients[1] * interface.quadrature.normals[1]).sum(axis=0)
balance = interface.flux_balance(q0, q1)
```

The default quadrature integrates degree `2*p+1`: two p-order traces and a
linear radial metric factor. The adapter checks agreement of the two sparse
trace maps with a `128*float64-epsilon` roundoff budget. This check does not
snap coordinates, identify new nodes or alter coefficients. Mapping phase
validation allows a `32*epsilon` roundoff budget around unit modulus.

## Measures, complex fields and diagnostics

All coordinates are SI. Line quadrature weights contain `ds`; a separate
explicit metric gives `dGamma = depth*ds` for a planar model or
`dGamma = azimuthal_span*r*ds` for an axisymmetric model (full revolution:
`azimuthal_span=2*pi`). At `r=0` the measure is zero; negative radii fail.
No inverse-radius approximation or production weak form is changed. The
metric must be applied exactly once. Production thermal axisymmetric forms
currently use `r+1e-12`; that existing regularization is left untouched.

For an existing global scalar coefficient vector `U`, evaluate `u_0=T_0 U`
and `u_1=T_1 U`. The conforming jump is `j=u_0-u_1`. Its diagnostic norm is
`sqrt(sum(w*abs(j)**2))`, with complex conjugation supplied by `abs(...)**2`.
Complex coefficients keep their dtype and no phasor averaging factor is
silently introduced. With caller-supplied outward fluxes `q_0.n_0` and
`q_1.n_1`, report their signed integral sum and the weighted L2 norm of their
sum. Raw continuous-Galerkin gradient fluxes need not match pointwise on an
arbitrary finite mesh; refinement tests must distinguish this from exact
algebraic continuity and weak equilibrium.

The diagnostic layer does not infer a magnetic flux from `-k*grad(u)`.
`A_z` and `A_phi` retain their current formulations and metric terms. Test
fixtures use the existing thermal diffusion forms for analytical patches.

## Nonconforming methods: project-specific comparison

The assessments below are engineering judgments for this scalar research
solver, informed by the cited sources; they are not measured performance
results from a new implementation.

| Method | Accuracy and conservation | Conditioning | Implementation and scikit-fem compatibility |
|---|---|---|---|
| Mortar with a stable Lagrange-multiplier trace space | Weak trace continuity; multiplier represents an equilibrated interface flux. Constants in the admissible multiplier space give integral conservation. Optimal rates require stable primal/multiplier spaces and adequate intersection quadrature. | Saddle-point system; scaling and inf-sup stability matter. Sparse direct solve is a suitable first reference. | Explicit B blocks and common trace quadrature fit scikit-fem/scipy sparse assembly. Endpoint/Dirichlet/crosspoint treatment is necessary. Dual mortar can localize elimination but adds basis construction work. |
| Symmetric weighted Nitsche | Consistent and potentially optimally convergent. Conservation is expressed through the consistent numerical flux, not just raw element gradients. | Coercive for suitable real elliptic problems with a justified penalty; excessive penalty worsens conditioning. Complex harmonic operators are not generally Hermitian/SPD. | No multiplier unknowns, but requires physics-specific flux consistency and penalty scaling with coefficients, h and p. scikit-fem has facet/supermesh examples, but not an automatic multiphysics interface solver. |
| Pointwise/nodal Lagrange constraints without mortar integration | May reproduce nodal values but does not establish conservative weak matching on nonmatching traces; can overconstrain. | Redundant constraints or an unstable multiplier choice can cause rank loss. | Simple to construct; not proposed as the general interface method. |
| One-way L2 projection / interpolation | Useful for transferring data. L2 projection can preserve tested moments; one-way transfer alone does not supply reciprocal transmission equilibrium. Nearest-neighbor transfer is not a conservative coupling formulation. | Trace mass solves; conditioning depends on the trace space and measure. | Fits scikit-fem projections, but needs a variational two-way formulation before it becomes a domain coupling method. |

Wohlmuth describes mortar weak matching with multiplier spaces and the
localization/diagonal map available with dual spaces; the stability-qualified
conservation and implementation assessment above is our application of that
framework: [SIAM paper, DOI 10.1137/S0036142999350929](https://epubs.siam.org/doi/10.1137/S0036142999350929).
Chernov and Hansbo give an explicit lower penalty bound and h/p error analysis
for nonmatched triangular/parallelogram interfaces:
[hp-Nitsche paper](https://research.chalmers.se/en/publication/216315).

### Selected and implemented first stationary method

Use a mortar Lagrange-multiplier formulation for scalar P1/Q1 traces on
stationary coincident interfaces. Use a literature-stable modified trace
multiplier space, with explicit treatment of Dirichlet endpoints and
crosspoints. Prefer the coarser trace as the initial multiplier side, but do
not treat mesh coarseness alone as proof of stability. Verify rank and a
scaled discrete inf-sup indicator for the supported mesh ratios. Keep dual
biorthogonal elimination as a later optimization after the reference saddle
form passes validation.

The initial block proposal, before endpoint identification and boundary
elimination, with the complex variational convention explicit, is

```text
[ A0   0    B0^H ] [ U0 ]   [ f0 ]
[ 0    A1  -B1^H ] [ U1 ] = [ f1 ]
[ B0  -B1   0    ] [ L  ]   [ 0  ]
```

Here `Bi` integrates multiplier tests against the side-i field trace using
the same physical intersections and metric; `H` denotes the conjugate
transpose under a sesquilinear convention. Existing real trace bases give
real B blocks. The implementation preserves supplied harmonic production
blocks exactly, without conjugating or symmetrizing them, and validates this
with a manufactured complex magnetic patch. Open endpoints use a Boolean
prolongation on this initial system; the full equations and Dirichlet lifting
are specified in `wp2-mortar.md`.

This approach keeps subdomain physics operators intact, exposes a flux
unknown for conservation checks and avoids choosing a generic penalty for
both thermal and magnetic formulations. Costs are the extra unknowns and
stable multiplier construction. The owner explicitly approved this method.
Unequal mesh ratios, orientation, Dirichlet endpoint elimination, real/complex
patches, axisymmetric measure, flux moments, refinement, conditioning and
constraint rank have now been tested; measurements are in `baseline.md`.
The discrete trace L2 indicator is a validation diagnostic, not a general
proof of PDE inf-sup stability.

## Future motion compatibility and reference usage

FEMM's air-gap treatment keeps rotor/stator meshes fixed and uses independent
angular offsets and a band interpolation. This motivates separate frames,
angular charts, period/phase and mapping revision metadata; it does not
justify applying stationary zero-gap continuity to finite-gap boundaries.
Source: [FEMM rotor motion](https://femm.info/doku/doku.php?id=rotormotion).
Read-only local references consulted: `FEMM/femm/Problem.h::CAirGapElement`,
`FEMM/femm/writepoly.cpp` air-gap metadata/discretization section, and
`FEMM/manual/magnlua.tex` air-gap parameters. No FEMM source is copied.

Read-only scikit-fem references: `skfem/assembly/basis/facet_basis.py`,
`interior_facet_basis.py`, `docs/examples/ex04.py`, `ex07.py`, `ex22.py` and
`skfem/supermeshing.py`. Reference checkout: `12.0.2-12-g57583cd3`; runtime:
11.0.0. Runtime 11.0.0 signatures for InteriorFacetBasis, get_dofs,
supermeshing.intersect and elementwise_quadrature were checked separately.
The official example 4 calls its code mortar but its displayed variational
form is Nitsche-type contact; it is not copied as a validated thermal or
magnetic multiplier solver. [scikit-fem API](https://scikit-fem.readthedocs.io/en/stable/api.html),
[examples 4/7/22](https://scikit-fem.readthedocs.io/en/stable/listofexamples.html).
Read-only Gmsh reference: `gmsh/api/gmsh.py::model.getBoundary/getAdjacencies`;
the new descriptor itself has no Gmsh dependency or tag assumption.

## Completed conforming acceptance checks

1. Recover shared triangle/quad interfaces from material subdomains; verify
   domain adjacency, components, edge orientation, normals, trace DOFs and
   no added constraints. Include higher-order traces and invalid-input cases.
2. Solve analytical two-material planar and axisymmetric thermal patches
   through the unchanged production forms; report solution/jump/flux errors.
3. Verify complex trace evaluation, exact geometric measures, a closed loop
   and opposite domain ordering.
4. Run a manufactured smooth-solution refinement study, report L2 and energy
   errors and raw one-sided flux-jump convergence.
5. Exercise actual Gmsh physical-material tagging and material MeshPolicy
   output through the adapter, then run the accepted WP0.5/WP1 baseline suite.
6. Record timing as test wall time only. No mesh fixtures or new runtime
   dependencies are required by the interface implementation.

All six checks above have been executed. Additional cases cover P3/P4
triangles, hierarchical Q3, distorted bilinear quads, shuffled cell ordering,
multiple components, branching diagnostics and immutable metadata. Analytical
and refinement measurements are recorded in `baseline.md`.

The stationary implementation now supplies intersection quadrature,
endpoint-modified/periodic P1 multipliers, rank/conditioning diagnostics and
coupling matrices; see `wp2-mortar.md`. It adds 36 passing tests without
changing these conforming checks. The moving descriptor is tested with two
analytic circular trace implementations at distinct radii, frames and complex
phase metadata; it does not simulate rotor motion or an air-gap band. Moving
equations, curved/high-order/vector adapters, automatic crosspoint graphs and
nonlinear/time/circuit mortar orchestration remain outside the validated scope.
