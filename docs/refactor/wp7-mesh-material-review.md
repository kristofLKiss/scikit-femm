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
