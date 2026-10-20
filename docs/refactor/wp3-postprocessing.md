# WP3 postprocessing design and validation plan

Status: implementation authorized by the owner's request to execute the next
work package after the completed WP2 stationary mortar step. Only WP3 is in
scope. The original implementation is preserved at `79d4496`. A fresh run of
the accepted suite gives 79 passed, no failures/errors/skips (JUnit 8.726 s).

## Audit and intended module boundaries

`post/magnetic.py` currently contains all postprocessors and two definitions
of `PointFluxDensityPostprocessor`. Python exposes only the second definition;
neither definition is imported under an alternate name. The first is dead
by name replacement. Supported consumers in solenoid examples import the
module's public constructors. Retain them through a compatibility facade.
Split reusable base classes, field evaluation, energy/flux integrals,
conductor loss reconstruction and stress integration into `post/base.py`,
`fields.py`, `integrals.py`, `losses.py` and `stress.py`. Existing physics,
solver, MeshPolicy, mortar and benchmark data remain unchanged.

The active point B evaluator currently uses finite differences of probes;
its axisymmetric components are incorrect. Replace duplicate implementations
with one direct FE-gradient evaluator using public element `gbasis` and mapping
APIs. Verify the signatures against runtime scikit-fem 11.0.0. On an element
edge the gradient is the one-sided value of the cell chosen by element_finder;
callers may select cells explicitly. No smoothing across material boundaries.
Keep `fd_step` accepted/validated as a legacy constructor argument, while exact
FE differentiation replaces offset probing and permits boundary queries.

## Fields, measures and energy

Coordinates are SI. Planar Az: B=(dA/dy,-dA/dx). Axisymmetric Aphi in (r,z):
Br=-dA/dz, Bz=dA/dr+A/(r+1e-10), matching existing isotropic assembly.
At the axis, require the regular Aphi=0 trace; use the physical limit
Bz=2*dA/dr at r=0. Negative radii and nonregular axis traces fail explicitly.
Use exact physical measures depth*dS and 2*pi*r*dS, with no arbitrary minimum
radius in volume factors. No production weak form or constitutive state changes.

Retain `LinearMagneticEnergyPostprocessor`'s assembled-matrix convention:
factor 1/2 for static, 1/4 for cycle-average peak phasors, 1/2 for RMS. This
reports the energy associated with the supplied assembly; it does not repair
the separately identified legacy anisotropic axisymmetric form in WP3.
For reversible scalar B-H energy integrate W(B)=integral_0^B H(beta) dbeta
at FE quadrature, using the exact antiderivative of piecewise-linear H.
The existing helper linearly interpolates cumulative energy inside segments
and extrapolates H with an end slope, unlike LosslessBHCurveModel's constant
end extrapolation. Align postprocessing with that unchanged constitutive law;
reject history-dependent/complex nonlinear energy interpretations. Exercise
triangles and quads instead of using triangle-only element areas.

## Electric field and Joule heat

The existing conductor model uses exp(+j*omega*t):

```text
E = -j*omega*A - gradV                  (harmonic)
E = -(A_new-A_old)/dt - gradV           (backward Euler)
J_conduction = sigma*E
p = Re(J_conduction*conj(E))/2          (peak phasors)
p = Re(J_conduction*conj(E))            (RMS phasors)
p = J_conduction*E                     (real instantaneous fields)
```

Recover gradV from solved current-driven circuit values, imposed voltage
circuit values, or evaluated material runtime data, in the same precedence as
the source assembly. Missing current-driven circuit values must fail rather
than silently assuming zero. Support scalar and per-element runtime sigma
and gradV. Evaluate current-step values at evaluation time, not a stale prepare
snapshot. Preserve the existing axisymmetric model's scalar gradV convention;
do not replace it with a new voltage/radius model.

Joule heat excludes separately impressed J: J_impressed*E is source work,
not an extra conductor dissipation term. Optional explicit material categories
separate copper ohmic and iron eddy loss. Hysteresis/complex-permeability loss
is not inferred or added, avoiding double counting. Reject nonreal/negative
conductivity, unresolved runtime callables and complex instantaneous histories.
Retain the OhmicLoss public constructor and scalar output; provide a richer
new evaluator/report with per-material/category totals and quadrature fields.
Legacy factor and explicit peak/RMS conventions must be unambiguous.

## Force, torque and assumptions

In air/vacuum T=(Re(B tensor conj(B))-|B|^2 I/2)/mu0, scaled by 1/2 for
cycle-average peak phasors or 1 for static/RMS. Integrate F=integral T*n dGamma
and planar torque integral ((x-c) cross (T*n))_z dGamma. Normals must point
outward from the enclosed target. Closed contours must be separated from
material interfaces and singular sources; support explicit outward cell
selection for interior mesh facets. Open paths return traction integrals,
not a whole-body force. Validate a closed contour's orientation/topology.
Axisymmetric Aphi supports net axial force; integrated Cartesian radial
force and axial torque are zero by symmetry, not a meridional radial resultant.

Add a planar weighted stress alternative:
F_i=-integral T_ij*(dw/dx_j) dV, with w=1 at the target and w=0 at the outer
air boundary. Its torque is the same contraction with the moment arm.
A harmonic scalar mask is solved only on a caller-selected source-free air
shell; this is an auxiliary postprocessing solve, not a changed field method.
Report the mask residual and verify its boundary values. Restrict this initial
weighted implementation to planar geometry; do not use a planar radial-force
formula in axisymmetry. Keep old airgap force/torque constructors available.

These methods assume homogeneous real air permeability and no conducting,
magnetized or current-carrying material in the integration region. Validate
material assumptions where problem metadata is available; standalone low-level
evaluators require explicit caller confirmation. No moving-band force formula.

## Acceptance tests and sources

Characterize legacy public planar point/flux/energy/loss/stress paths before
extraction. Validate corrected axisymmetric components and near-axis behavior;
P1/P2 and Q1/Q2 exact fields; analytical B-H integrals; gradV-only DC loss,
interference with induced E, peak/RMS scaling, real BE histories, varying sigma,
current/voltage circuit reconstruction and integrated field/source power balance.
For stress compare a line current in an external uniform field with Lorentz
force, translated torque, reversed orientation, several contours and mesh
refinement. Compare weighted-shell and contour results and test axisymmetric
axial stress. Run all accepted tests without changing their reference values.
Record numerical errors, solver residuals, test wall time and per-file changes.

Read-only references: scikit-fem `assembly/basis/cell_basis.py::probes`,
`facet_basis.py`, `interior_facet_basis.py`, `element/element.py::gbasis`;
Gmsh `api/gmsh.py` existing integration/physical-group APIs; FEMM
`femm/femmviewDoc.cpp::BlockIntegral/HenrotteVector` and `manual/magnlua.tex`.
No dependency or FEMM code is copied. Sources: [FEMM weighted stress derivation](https://www.femm.info/doku/doku.php?id=weightedstresstensor),
[FEMM peak AC convention](https://www.femm.info/doku/doku.php?id=acforceexample),
[FEMM manual and contour restrictions](https://www.femm.info/Archives/doc/manual.pdf),
[scikit-fem public APIs](https://scikit-fem.readthedocs.io/en/stable/api.html).
The web docs describe 12.0.2; implementations are checked against installed 11.0.0.
