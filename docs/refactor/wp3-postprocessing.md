# WP3 postprocessing design, implementation and validation

Status: WP3 is implemented and validated, ready for owner acceptance. WP4 is
not started. The pre-implementation specification and four characterization
tests were committed as `bac4574`; source and analytical tests as `136f389`.
The original implementation remains recoverable at `79d4496`. Before changes
the accepted suite passed 79 cases (JUnit 8.726 s). The final run passes 126
cases, no skips/failures, in 5.21 s with 17 unchanged deprecation warnings.
Detailed measurements and the complete run ledger are in `baseline.md`.

## Pre-implementation audit and module boundaries

At the pre-WP3 checkpoint, `post/magnetic.py` contained all postprocessors and two definitions
of `PointFluxDensityPostprocessor`. Python exposes only the second definition;
neither definition is imported under an alternate name. The first is dead
by name replacement. Supported consumers in solenoid examples import the
module's public constructors. Retain them through a compatibility facade.
Split reusable base classes, field evaluation, energy/flux integrals,
conductor loss reconstruction and stress integration into `post/base.py`,
`fields.py`, `integrals.py`, `losses.py` and `stress.py`. Existing physics,
solver, MeshPolicy, mortar and benchmark data remain unchanged.

The former active point B evaluator used finite differences of probes;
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
The implementation additionally multiplies planar assembly energy by the
physical depth: production planar stiffness is per unit depth and the previous
postprocessor omitted this factor. This is a postprocessing correction only.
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
Use `convention='dc'` for a constant real DC field (`omega=0`), without a
cycle-average half factor. Transient outputs use `instantaneous` and require
the previous field and positive dt. A complex storage dtype with exactly zero
imaginary values is accepted for real transient fields; genuinely complex
instantaneous data fail. Default Joule quadrature uses degree
`2*element.maxdeg+2`, including the linear radial metric, with an explicit
`intorder` override. Reports own immutable snapshots of quadrature arrays.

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

With a supplied problem, the new contour evaluator checks both adjacent cells
and rejects a contour on a material interface. Without metadata the explicit
`air_confirmed=True` asserts the same assumption. Keeping at least two layers
of air elements away from material interfaces is still a modeling requirement;
the API does not infer a globally safe contour automatically. The old
AirgapMaxwellForce/Torque constructors retain their assumed-air behavior and
oriented-facet contract for compatibility; prefer the new evaluator for checked
topology and explicit enclosed-cell orientation.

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

## Implemented public usage

All previous public postprocessor constructors remain importable from
`scikit_femm.post.magnetic` and `scikit_femm.post`. New applications can use
the focused modules or these exports:

```python
from scikit_femm.post import (
    MagneticFieldEvaluator, JouleLossEvaluator, MaxwellStressEvaluator,
    WeightedStressEvaluator, harmonic_stress_mask,
)

field = MagneticFieldEvaluator(basis, geomtype=problem.geomtype, depth=problem.depth)
point_data = field.at_points(u, points)  # A, B=(Bx,By) or (Br,Bz), Bmag

loss = JouleLossEvaluator(
    problem, materials=['copper', 'iron'],
    categories={'copper': 'copper_ohmic', 'iron': 'iron_eddy'},
).evaluate(u, convention='peak')
power_W = loss.total
# loss.samples[name] contains E, conduction J, impressed J/source work,
# power density and physical weights at the selected material quadrature.

stress = MaxwellStressEvaluator(
    basis, geomtype=problem.geomtype, depth=problem.depth,
    air_confirmed=True, problem=problem,
)
result = stress.on_facets(
    u, closed_air_facets, enclosed_elements=target_and_enclosed_air_cells,
    convention='peak', center=(cx, cy),
)

# Planar weighted alternative on a shell containing only source-free air:
mask = harmonic_stress_mask(basis, shell_cells, inner_dofs, outer_dofs)
weighted = WeightedStressEvaluator(
    basis, depth=problem.depth, air_confirmed=True, problem=problem,
).evaluate(u, mask, convention='peak', center=(cx, cy))
```

Use native field vectors: call the existing problem's `split_solution` for an
augmented circuit solve first. Current-driven gradV must be solved/stored before
loss evaluation; voltage-driven gradV is evaluated from the circuit's current
step context. Optional explicit `gradients={material: value}` overrides are
available to the low-level Joule evaluator. Rebuild evaluators after mesh,
space or material-selection changes. Runtime sigma/gradV values are read on
every evaluation. `OhmicLossPostprocessor.matrix` is only the prepared snapshot
of the induced quadratic term; its scalar `evaluate` also includes constant
and interference terms and refreshed runtime parameters.

## Migration decisions and remaining limits

- Remove the shadowed duplicate B class and private triangle-only area helpers;
  their supported functionality is replaced by the shared FE evaluator and
  physical quadrature. No tracked file or supported constructor is removed.
- Point derivatives are now one-sided native FE derivatives, including valid
  boundary points. `fd_step` stays accepted/validated but no longer changes the
  derivative. On element interfaces select the evaluation cell explicitly when
  the side matters. Axisymmetric B labels now agree with the isotropic solver;
  previously exported wrong Br/Bz values are deliberately corrected.
- Linear planar energy now includes depth exactly once. Linear energy keeps
  the existing frozen-assembly interpretation; use factors 0.5 static/RMS and
  0.25 peak-average. Do not interpret lossy/dispersive material quadratic forms
  as a general thermodynamic stored-energy law.
- BH energy is restricted to reversible `LosslessBHCurveModel` (including its
  subclasses) and real fields. Its exact piecewise antiderivative follows that
  model's constant end H extrapolation; quadrature replaces element-RMS B.
  `intorder` is exposed for convergence studies. History-dependent/hysteretic
  energy requires a separate state-aware formulation and is not approximated.
- Default Ohmic loss remains peak-averaged in frequency mode. Explicit
  `factor=1` now means RMS rather than being overwritten to 0.5. The wrapper's
  legacy output modes remain available; imaginary dissipated power is zero.
  Transient data use factor 1. Conflicting factors/conventions fail explicitly.
- Only scalar real nonnegative conductivity is modeled, with scalar/per-element
  evaluated runtime arrays. Copper/iron categories are explicit labels on the
  same conductor dissipation, not additional sums. A fixed-J, sigma=0 ideal
  excitation does not contain a winding resistance model and contributes no
  inferred copper heat. Modeled hysteresis/permeability losses are not calculated
  or added. Impressed source work and BE algorithmic dissipation are separate
  from heat; no double counting.
- The legacy axisymmetric scalar-gradV circuit approximation, planar terminal-
  current scaling convention and anisotropic axisymmetric stiffness remain
  untouched. Terminal power balances are validated for planar depth=length=1;
  postprocessing depth/radius integration is independently validated. No general
  arbitrary-depth or toroidal-terminal circuit power claim is made. The known
  anisotropic Aphi stiffness convention needs a separately authorized physics
  review; the new field evaluator follows the validated isotropic curl.
- Weighted stress is planar only; axisymmetric contours support net axial force
  and return zero Cartesian radial force/axial torque by symmetry. No moving-band,
  magnetostriction or nonlinear-permeability stress formulation is introduced.
  Force/torque references use FE interpolation of analytical line-current fields,
  not a new magnetic field solve or a FEMM binary comparison.
- No large-mesh scaling/memory study, full TEAM36 run or general smooth-field
  recovery is claimed. The original 79 baseline tests and benchmark material
  data remain unchanged. Reference repositories are read-only; no push occurs.
