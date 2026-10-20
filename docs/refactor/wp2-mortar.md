# WP2 stationary mortar implementation

The owner approved the mortar-Lagrange-multiplier proposal after the conforming
stage. This note specifies the implementation before code changes. WP3 and
moving air-gap equations remain outside this step.

## Discrete spaces and endpoint treatment

Use independent scalar P1 triangle or Q1 quadrilateral spaces on two
nonoverlapping domains with coincident boundary traces. The initial adapter
supports one connected, straight-sided polyline component per interface.
Curved or geometrically separated traces require another adapter. The same
mesh/shared-DOF case must continue to use the conforming implementation.

On an open multiplier-side trace with n segments and nodal hats phi_0,...,
phi_n, use the continuous modified trace space of dimension n-1: associate
each interior hat with a multiplier; add phi_0 to the first interior hat and
phi_n to the last. For n=2 this is a single constant. Require n>=2. Thus the
functions are constant on the first/last intervals and sum to one. On a
closed trace use the full periodic P1 trace space instead, with no endpoints.
The default multiplier side has fewer trace segments; users can explicitly
select a side, with rank/stability diagnostics still required.

For open traces, identify the two geometrically corresponding endpoint DOF
pairs by a sparse Boolean prolongation P from merged primal coefficients to
the two independent coefficient vectors. This is the classical endpoint
continuity associated with the modified multiplier space. It adds no nodal
Lagrange equations. Propagate Dirichlet data through the same endpoint map;
reject conflicting prescribed values. Interior trace Dirichlet DOFs require
explicit splitting and are rejected in this first implementation. Multi-domain
crosspoint graphs are not assembled automatically.

Reference for the endpoint-modified space and endpoint continuity:
[Danek and Kutakova, The mortar finite element method in 2D](https://www.humusoft.cz/docs/papers/tcp2008/023_danek.pdf),
sections 2-3. Implementation is independent; no source code is copied.

## Common integration, orientation and metric

Extract named boundary facets and their true outward normals using the public
scikit-fem FacetBasis API. Order each trace as in the conforming adapter, align
geometric orientation, and integrate on the union of arclength breakpoints.
Both side basis functions and multiplier functions are evaluated at identical
physical quadrature points, including all breakpoints from both meshes.
This is trace intersection quadrature, not a new volume meshing algorithm.

Only floating-point roundoff is allowed in geometric matching:
`128*eps*max(trace_length, max_abs_coordinate)`. Do not round all coordinates
to a fixed number of decimal places or use nearest-neighbor field transfer.
Require coincident positions and opposite normals. Existing scikit-fem 11
one-dimensional supermeshing rounds coordinates to ten decimals; it was
consulted, but is not used to change the model geometry here. Gauss quadrature
of degree at least 3 integrates P1 trace products with a linear radius factor.

Apply InterfaceMetric exactly once: planar depth or azimuthal_span*r, with
2*pi for a full revolution. Reject a zero-measure interface. Scalar and
complex coefficients share the same real geometric basis. No phasor average
or constitutive coefficient is hidden in the coupling measure.

## Coupled algebra and boundary conditions

Let T_i evaluate the independent primal trace, Psi evaluate multiplier hats,
and W contain physical interface weights. Set B_i=Psi^H W T_i and
M_mu=Psi^H W Psi. Constants belong to the multiplier space. Assemble

```text
A = P^H diag(A0,A1) P
C = [B0,-B1] P
K = [ A   C^H ]       rhs = [ P^H (f0,f1) ]
    [ C    0  ]             [      0      ]
```

The supplied physics blocks A_i are never conjugated, symmetrized or modified
internally. Real trace bases make B_i real, so transpose and conjugate
transpose coincide here. This preserves the existing complex harmonic
scikit-fem matrix convention without asserting that a harmonic operator is
Hermitian. Strong Dirichlet elimination subtracts K_free,fixed*g from every
free row, including multiplier rows. Restore independent field vectors using
P after the sparse direct solve. No penalty or stabilization is added.

For diffusion q=-k*grad(u), the sign convention above gives lambda=q0.n0 and
-lambda=q1.n1. General physics callers must supply the actual conjugate flux;
in particular A_phi is not interpreted as a thermal scalar. Endpoint sharing
can also transfer equal/opposite nodal reactions. Distributed multiplier flux,
raw element-gradient flux and endpoint reactions are distinct diagnostics.

Report the free-system residual, weak jump moments B0*U0-B1*U1, their mass-dual
norm, raw trace-jump L2, multiplier flux integrals and algebraic interface work.
Distributed multiplier flux is equal/opposite by assembly; this alone is not
a claim of pointwise conservation of raw finite-element gradients.

## Rank, stability and conditioning validation

After endpoint and Dirichlet elimination, check numerical row independence of
C_free without dropping constraints or adding a regularization. Rank thresholds
scale with float64 epsilon and matrix dimensions. An explicit small-system
diagnostic computes a trace L2 inf-sup indicator from whitened C_free, using
the multiplier mass and the two-sided primal trace mass. This indicator checks
the discrete L2 pairing; it is not a proof of the PDE H1/H(-1/2) inf-sup bound.
Also report the reduced saddle matrix condition number for small systems.
Large-system dense condition estimates are opt-in and bounded by a caller
limit. Sparse direct solves fail visibly on singular/ungauged systems.

Validate nonmatching ratios, reversed orientation/domain order, P1/Q1 and
mixed side families, real and complex analytical patches, nonzero Dirichlet
lifting, axisymmetric measures, constant-flux conservation, endpoint conflicts,
constraint rank, a closed stationary loop and mesh refinement. Preserve all
43 existing tests and production material/physics data.

Read-only references consulted: scikit-fem `supermeshing.py`,
`assembly/basis/facet_basis.py`, `assembly/form/bilinear_form.py` and example
04. The runtime remains scikit-fem 11.0.0, Gmsh 4.14.1, NumPy 2.3.4 and SciPy
1.16.2. Public APIs are checked against [scikit-fem documentation](https://scikit-fem.readthedocs.io/en/stable/api.html)
and [SciPy spsolve](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.spsolve.html).
