# WP7 follow-up: mesh transition and article-owned TEAM36 laws

## Authorized scope and decisions

The owner requested a working fine-to-coarse halo, true rectangular billet
elements, a numerical check of stretched triangles, and new material laws
derived from the supplied article in the TEAM36 problem definition. This is
a follow-up to WP7; adaptive remeshing and the next WP remain out of scope.
The accepted legacy inputs and completed 70 s outputs remain recoverable at
`0dfe84b`. No remote push or reference-repository modification is performed.

New benchmark laws belong to `benchmarks/team36_model.py`, the reusable TEAM36
problem script used by the example CLI. They do not belong to the generic
magnetic material library. Original laws/tables remain selectable for the
accepted baseline. Article A uses Eqs. (1)–(3), with mu_initial=600, Bs=2.05 T,
a=0.5, Tc=770 C and C=20/100 C. Article B uses Eq. (4), alpha=6/16, and the
same Eq. (3) room-temperature curve; above Tc its ferromagnetic contribution
vanishes. Literal Eq. (1) gives a low-field value near 601 rather than 600
at room temperature; that one-unit convention is recorded explicitly.
Constitutive inversion is monotone and checked against the forward equation.
No harmonic energy-equivalent BH transformation is inferred from the paper.

The paper has graphs rather than exact tables for cp, k and sigma. Independent
digitized graph samples will carry pixel calibration, source hash and accuracy
limits. They are distinct from the unchanged legacy resistivity table.
No extrapolation outside the graph's temperature interval is implicit.

## Halo and quadrilateral architecture

The old default far size is 10 model units: this causes an excessive size
gradient for an SI millimeter model. An opt-in material-owned graded policy
will use h(d)=min(h_far,h_edge+growth*d), exact per-material interior sizes,
and a far cap from actual requested material sizes. Structured exterior edge
sizes come from reconciled transfinite counts; internal structured edges do
not radiate fictitious refinement into the air. Existing default policies
remain executable for comparison with the accepted fixed-mesh baseline.

The existing single-basis facade rejects mixed triangles/quads. Prefer a
homogeneous quad mesh: explicit transfinite rectangles in the billet and
Gmsh's documented full-quad recombination in air/coil. Verify actual element
types and Jacobians. Do not split quads into triangles or silently change the
interface formulation. If the public Gmsh full-quad path cannot produce a
valid conforming mesh, report the concrete blocker before a different coupling
architecture is implemented.

Small minimum angles alone do not establish a wrong solution: these aligned
right triangles have a maximum angle of 90 degrees. Large aspect ratios still
affect conditioning and directional interpolation; switching to rectangles
does not remove that anisotropy. Compare P2 triangles and Q2 rectangles on an
analytical thin-layer problem at matched coordinate resolution, then validate
actual TEAM36 tags, shared DOFs, source transfer and short coupled solves.

## Read-only sources and validation plan

* Supplied TEAM36.md, Table 2, Eqs. (1)–(4), Fig. 2; no PDF parsing or invented URL.
* `gmsh/tutorials/python/t10.py`: distance/threshold fields and controlled sizes.
* `gmsh/tutorials/python/t11.py`: full-quad recombination algorithms 2/3 and
  subdivision behavior; `gmsh/api/gmsh.py` public meshing functions.
* `scikit-fem/skfem/mesh/mesh_quad_1.py` and ElementQuad2: native quad basis,
  restriction and point evaluation. Installed version remains scikit-fem 11.

Tests will cover policy validation, actual generated transition quality,
tri/quad thin-layer refinement, material forward/inverse limits and Curie
joins, source-table preservation, physical tags/shared DOFs, conserved Joule
transfer, restart metadata and short nonlinear coupled runs. Mesh and material
changes will be measured separately. The complete prior suite will be rerun.
Per-file changes, actual results, performance and limits follow after execution.

## Implemented equations and executed evidence

With x=mu0*H and y=x*(mu_initial-1)/Bs, the rationalized Eq. (3) magnetization is
M=2*Bs*y/(y+1+sqrt((y-1)^2+4*a*y)). Model A uses B=(1+f)*x+f*M;
Model B uses B=x+g*M, g=max(1-(T/Tc)^alpha,0). The secant reluctivity is obtained
by monotone bracketed inversion (56 halvings); the B=0 limit is analytical.
Tests compare independent forward equations, a Brent root, units and the Curie
join. These are memoryless scenario laws, not additions to generic physics.

The new sizing path also removes the legacy CharacteristicLengthMin alias's
10 mm floor in an SI model. Exact Restrict interior fields avoid relying on a
sampled surface-distance field to represent a constant material interior.
The new global floor is zero, with strictly positive policy values; far size
comes from actual requested sizes (15 mm in TEAM36). Exterior structured edge
targets use reconciled mean spacing. Uniform transfinite edges were validated;
strong nonuniform progression/bump requires separate local assessment.

Gmsh's full-quad 8/3 path generated 17,455 native quads / 70,151 Q2 DOFs.
Billet corners are 90 degrees, with positive Jacobians; core/skin aspect ratios
remain approximately 20/120. The old air minimum angle/maximum valence/maximum
neighbor-size ratio were 0.185 degrees/77/31.30; graded triangles give
18.076/9/1.833, graded quads 24.734/7/3.864. Full-mesh comparison plots and
native quality data are saved under `results/wp7-review/mesh/`.

The quad conforming adapter exposed an existing inverse-map tolerance issue:
native volume Newton maps leaked roughly 1e-12 interior shape contributions
onto a straight facet. Evaluating scalar traces on the exact affine reference
edge fixes this without relaxing the 128*eps guard, modifying volume forms or
adding constraints. Existing orientation/distorted-quad tests also pass.

An analytical thin-layer problem with aspect ratio about 110 was refined four
times on matching P2/Q2 coordinate grids. Both converge. Finest relative
L2/H1 errors are 2.49735e-5/3.00896e-4 for triangles and
2.78933e-6/3.07430e-5 for quads. The coarse reduced matrix condition number
is 385.30 versus 908.53: rectangles improve accuracy here, not conditioning.

The complete suite passes **345 tests in 140.51 s**, with no warnings/skips or
failures. Twenty-three cases supplement the prior 322. The initial two-grid
triangle convergence check failed; adding finer grids demonstrated the expected
asymptotic reduction without relaxing its successive-grid threshold. Full
history and per-file results are in `wp7-mesh-material-report.hu.md`.

Eighteen independent medium-grid frozen-state solves separate halo, cell family,
magnetic model and transport inputs at 0, 19 and 62.5 s. The article-magnetism and
article-transport cases have bit-identical quad geometry and temperature vectors.
On the fixed 19 s legacy T field, changing sigma alone with article A reduces
power from 659034.04 to 353372.56 W (-46.38%). This is a direct instantaneous
effect; it does not predict the peak of a new self-consistent thermal history.
At T=717 C, H->0, article A/C20 gives mu_r=558.609, versus the old low-field
table behavior; the reference figure is approximately 550--560 there.

A complete-resolution new A/quad/graph-data run through 0.2 s passed with initial
power 185820.22 W, final 191298.42 W, surface 48.4441 C, source-transfer defect
1.98e-15 and EM/thermal residuals below 1e-6/1e-8. Its elapsed counter is
321.75 s. No new 70 s coupled run or adaptive remeshing was performed.

## Migration and replay

The example script now selects paper-a/paper/quad/graded and a separate default
output directory. Package-level parameters/CLI retain legacy defaults for the
accepted 70 s baseline. Selectors are explicit, serialized and checked on
restart; missing selectors in old checkpoints normalize to legacy defaults.
New material choices cannot resume an old material history. Plots show native
quad edges, selected constitutive/transport sources and clear reference scope.
Quad-to-triangle conversion is used only to locate points for native Q2
diagnostic interpolation, never to change physical assembly or DOFs.

CLI examples and all 24 changed files, tests, performance and remaining limits
are documented in `wp7-mesh-material-report.hu.md`. Reference image hash and
pixel calibration are in `benchmarks/team36_paper_data.py`. The original
arrays, accepted 70 s outputs, generic weak forms and reference repositories
remain unchanged. Local implementation checkpoint: `72b10a8`; no remote push.
