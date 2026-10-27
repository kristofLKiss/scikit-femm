# WP8 temperature-following mesh — 2026-10-21

The separately authorized WP8 implements conforming, z-dependent radial quad
rows, cold/Curie/hot FE labels with identical continuous constitutive laws,
conservative enthalpy remapping and variable-mesh checkpoints. Final regression:
**372 passed, zero warnings/skips/failures, 146.46 s**, including all 345 previous
cases and 27 new analytical/lifecycle cases. Source-native/overlay quadrature
error is recorded separately from the nonlinear enthalpy projection residual.

Frozen 62.5 s legacy T, article Model A and paper transport, newly solved EM:

| Mesh | EM DOFs | Full power [W] | One-sided Bz jump RMS [T] | mu excess variation |
|---|---:|---:|---:|---:|
| Fixed shell, medium quad | 14867 | 64271.987034 | 0.106087044 | 388.52965 |
| Local rows, 0.1 mm transition target | 51587 | 64296.061205 | 0.010481805 | 282.97652 |
| All radial targets halved | 93585 | 64304.492410 | 0.005239080 | 108.68098 |

Successive local powers differ by 0.01311%; local Bz jumps still halve. This
supports a substantial spatial-discretization contribution to the ripple,
despite already stable integrated power. Native FE shape derivatives are used;
there is no finite-difference step to adjust. Pointwise constitutive mu and
the cellwise assembly mu are exported separately without smoothing. Variation
and jump indicators alone do not prove physical saturation is absent.

The local grids contain 9060/18120 thermal cells, with cold/Curie/hot counts
3160/5055/845 and 6330/10095/1695. Whole-mesh minimum angles are 10.35/20.19
degrees, with positive scaled Jacobians. End/bulk anisotropic size jumps remain
explicit. Solver times are 20.13/108.18/176.53 s for the three cases under shared
local load; this is an accuracy comparison, not an equal-error performance claim.

Corrected coupled continuation, 62.5--64.5 s at dt=0.5 s: five accepted states,
one initial transfer and four moving remeshes, 51587 EM DOFs. Final power is
63766.325 W, axis/surface 714.35560/832.66848 Celsius. The middle-plane Curie
front moves 16.63294 -> 15.75539 mm. Maximum EM/heat residuals are
8.295e-7/4.333e-9, remap overlay energy error 6.99e-14, independent native/
overlay error 3.02e-7. All saved phases meet the requested radial sizes;
row-coordinate error <7.79e-16 m. Actual restart is bit-identical in T, A and
mesh fingerprint. Runtime before restart: 447.96 s. Moving-step nodal remap
correction <=0.363 K; initial coarse-grid transfer 1.275 K. Actual artifacts:
`results/wp8-curie-local-corrected/` and `wp8-curie-continuation-corrected/`;
earlier local double-map runs are superseded, not accepted baselines.

Full transfer/restart evidence is in `wp8-report.hu.md`.
A continuation from the old T field is not a new self-consistent
article-data prehistory. No new 0--70 s adaptive benchmark result is asserted.
The original 70 s and 0.2 s results below are preserved as separate baselines.
Local primary sources and equations: `wp8-curie-remeshing.md`.

---

# WP7 mesh/material follow-up — 2026-10-21

The authorized follow-up adds opt-in graded halos, native Q2 TEAM36 cells and
article-defined scenario materials. **345 tests pass, zero warnings/skips or
failures, 140.51 s.** The original 70 s results below remain legacy-data results.
New article coupling was executed through 0.2 s at complete resolution; eighteen
independent frozen-state solves separate mesh and material effects. A new
70 s article-data history has not been simulated. Results and all file changes:
`wp7-mesh-material-report.hu.md`. No adaptive remeshing or next WP was started.

---

# WP7 completed execution — 2026-10-21 (legacy-data baseline)

The requested fixed-mesh TEAM36 transient completed all 171 states through
70 s. Final regression: **322 passed, no warnings/skips/failures, 96.89 s**.
The unchanged-data run gives 12.686659 MJ induced energy, 57.4681 kW at 70 s,
729.1512 Celsius on the midplane axis and 833.4259 Celsius on its surface.
Reference agreement is partial; the excessive power peak and local permeability
differences remain explicit findings. Full metrics, mesh/time studies and
limitations are in the WP7 section below and `wp7-report.hu.md`.

---

# WP6 final regression and packaging status — 2026-10-20

**285 passed, zero skipped/failed, zero warnings, 16.16 s**, using
`python -m pytest -q -W error --junitxml=.wp4tmp/final.xml -o junit_family=xunit1`.
The source/AST audit imports every package module without unresolved global
names. All 55 extracted physical definitions and all TEAM36 data arrays match
their pre-extraction versions (fingerprints in `wp6-packaging.md`). No mesh
fixtures were added. Fixed-mesh TEAM36 tolerance convergence and its WP5 limit
are both checked. The published energy reference remains **2.48e7 J**.

The installable wheel built successfully, contains 68 archive entries without
legacy/cache/native SDK files, and passed a separate installed-package EQS solve
with free residual 2.6563e-17; Gmsh 4.14.1 native initialize/finalize also passed.
See `wp6-packaging.md` for staged results, timings, migration and scope limits.
WP5 and linear stationary/harmonic/transient WP4 were complete at this
historical milestone; WP7 completion is reported above.

---

Historical design/audit and measured milestone records follow.

# Baseline and reproducibility record through WP4 stationary electrostatics

## Environment

WP4 stationary electrostatics is implemented and validated. Pre-implementation
source is `57eb0be`, design checkpoint `9c8429d`, source checkpoint `98a96c0`.
The equations/API/limits are in `wp4-electrostatics.md`; measured results follow
the historical WP3 section below.

WP3 pre-change rerun on the same host: 79 passed, zero failures/errors/skips,
JUnit wall time 8.726 s. Compatible SDK and meshio were restored under target
`.wp3tmp`; production code is unchanged at this checkpoint. The WP3 design and
validation plan is in `wp3-postprocessing.md`.

Captured on Windows x64, 2026-10-20, using
`C:\Users\krist\AppData\Local\Programs\Python\Python312\python.exe`:

| Component | Version |
|---|---:|
| Python | 3.12.2 |
| Gmsh API + native SDK | 4.14.1 |
| NumPy | 2.3.4 |
| SciPy | 1.16.2 |
| scikit-fem | 11.0.0 |
| meshio | 5.3.5 |
| Matplotlib | 3.10.7 |
| pytest | 8.1.1 |
| setuptools | 69.5.1 |

The installed Gmsh wheel exposed API metadata and `gmsh.py`, but no matching
native DLL. The SDK from
`https://gmsh.info/bin/Windows/gmsh-4.14.1-Windows64-sdk.zip` contains the
matching `gmsh.py` and `gmsh-4.14.dll`; API initialization/finalization was
verified successfully. `scripts/setup-gmsh.ps1` repeats that setup in the
user's local application data. The SDK archive and extracted DLL used during
this session were temporary and are not committed. The reference repository
`D:\Code\gmsh` has API 5.0.0 and was not used as a runtime substitution or
modified.

Dependency bounds in `pyproject.toml` avoid forcing unrelated upgrades. A
direct build and installable package test was completed with the available
setuptools and disabled build isolation; network access is needed for a fresh
isolated install to resolve build requirements.

## Executed tests and measured numerical results

Command, with `PYTHONPATH` and `PATH` set to the compatible SDK for this shell:

```powershell
python -m pytest -q
```

Result: **6 passed, 17 warnings in 2.46 s**. Warnings: one existing NumPy
`numpy.matlib` pending deprecation and scikit-fem's existing `.value`
deprecation notices. No tests were skipped.

The starter analytical tests retain three WP0 checks:

1. P1 unit-square patch `u=x`: max nodal error `<1e-12`, energy `1` within
   relative/absolute tolerance `1e-12`.
2. Circuit current schedule, voltage gradient `-30 V/m`, and enum/unit values.
3. Production planar thermal stiffness: exact-field energy `k*depth=7.5`
   within relative tolerance `1e-12`; constant thermal material evaluation.

Three Gmsh-backed integration regressions were added for WP0.5:

| Workflow | Mesh / settings | Result and tolerance |
|---|---|---|
| Axisymmetric low-frequency coil, fixed J vs circuit | 2 turns, `w=h=1 cm`, radius 3 cm, gap 0.5 cm, `I_turn=1 A`, target total 2 A; mesh size 1 cm; P1 | Circuit-current result `2.0 A` within `1e-12`; relative difference of three sampled `A_phi` values `<1e-10`. Earlier run at 0.2 cm mesh measured relative difference `3.8541e-22` and point `A_phi` values `[1.60145517e-7, 3.60099957e-7, 5.31393940e-7] Wb/m`. |
| Axisymmetric thermal backward Euler | 43 nodes, 68 triangles, 3 time values from 0 to 1 s, 2 turns, coarse mesh | Shape `(3,43)`; final temperature min `292.7846781076 K`, max `295.2596684176 K`, each relative tolerance `1e-8`. |
| TEAM36 staggered harmonic EM → thermal | Full benchmark geometry/excitation/material tables; 2 of half-domain turns for coarse execution; 1 s, 2 thermal values; EM 1139 nodes, heat 248 nodes; EM/thermal Picard max 60, `precision=1e-4` | `T_hist` shape `(2,248)`, `q_hist` shape `(1,394)`; maximum temperature increase `14.4021249733 K` and maximum transferred source `120841288.0887 W/m³`, relative tolerance `1e-6`. |

The TEAM36 test proves the example remains executable with a reduced mesh and
short horizon. It is not a reproduction of the published TEAM36 mesh or
reference transient. Runtime and peak memory were not separately measured;
pytest wall time above is the suite duration, not a per-case benchmark.

Gmsh SDK package/native import, initialization, and finalization was separately
smoke-tested. Package imports and byte-compilation of `scikit_femm`, examples
and tests also completed successfully.

## TEAM36 PDF and example reconciliation

`examples/magnetics/TEAM/TEAM36/TEAM36.pdf` is retained unchanged. Di Barba et
al., *A benchmark problem of induction heating analysis*, International
Journal of Applied Electromagnetics and Mechanics 53 (2017), S139–S149,
DOI 10.3233/JAE-162249, specifies a weakly coupled axisymmetric harmonic EM and
transient thermal problem. It agrees with the v3.3 example on:

| Input | PDF | Example | Assessment |
|---|---:|---:|---|
| Billet length/radius | 1000 mm / 30 mm | 100 cm / 3 cm | Match |
| Coil length/inner radius | 1000 mm / 48 mm | 100 cm / 4.8 cm | Match |
| Turn axial/radial size | 40 mm / 20 mm | 4 cm / 2 cm | Match |
| Turns represented | 20 | `turn_count_half=10` | Half-domain symmetry assumption |
| Excitation | 2 kHz, 3500 A RMS | 2 kHz, 3500 A RMS | Match |
| Magnetic temperature model | Model A, recommended `C=20 °C` (also Model B `α=6`) | Model A, `C=20` | Match |
| Curie temperature | 770 °C | 770 °C | Match |
| Convection/emissivity | 7 W m⁻² K⁻¹ / 0.8 | Same | Match |
| External temperatures | lateral 70 °C, end 25 °C | Same | Match |
| Table 3 induced energy | `2.48e7 J` Model A C=20; `2.42e7 J` C=100; `2.42e7 J` Model B α=6; `2.45e7 J` α=16 | Not captured from example | Corrected to the owner-provided TEAM36.md transcription; not yet numerically compared |

The paper's copper conductor wall is 3 mm. The model represents turns as solid
impressed-current regions, assigns copper conductivity zero and omits tube
wall geometry, so copper eddy losses are not represented. The source keeps the
700 °C resistivity as `9.50e-6 Ω·m`; WP0.5 deliberately preserves this input.
The paper plots several thermal material curves but does not tabulate all
example arrays. The example's approximately 0.2 mm billet shell mesh,
nearest-center EM-to-thermal transfer, optional power rescaling and 25 s
default horizon are modeling choices; they are not all benchmark prescriptions.
The paper's illustrated temperature profiles include 62.5 s and plots extend
to about 80 s, so time histories cannot be equated directly.

## Coverage status and limits

The structural package and the executable circuit, thermal and reduced TEAM36
paths are restored. WP0.5 did not make a baseline claim for a linear planar
magnetic case, harmonic eddy-current power balance, transient magnetic
backward-Euler comparison to an analytic RL history, nonlinear B-H convergence,
full-resolution TEAM36 values, conservation residuals, runtime per solve or
peak memory. These remain explicit follow-up baseline work before production
refactoring of those behaviors. No result has been changed to make a test
pass.

No new physical formulation or numerical method was introduced. No mesh
fixtures are saved; integration tests generate their small meshes in a
temporary directory at test time.

## WP1 geometry and mesh regressions

The existing baseline remains the reference for production physics. WP1 added
opt-in geometry/mesh tests without changing TEAM36 materials or any physical
weak form. On Python 3.12.2, Gmsh API/native 4.14.1, meshio 5.3.5 and
scikit-fem 11.0.0, the complete suite reports **14 passed, 17 warnings** in
approximately 3 seconds. Warnings are the existing NumPy `numpy.matlib`
pending deprecation and scikit-fem `.value` deprecation notices.

Geometry/mesh-specific command:

```powershell
python -m pytest tests/test_geometry_mesh.py -q
```

Result: **8 passed, 1 warning** in approximately 1 second. Coverage includes:

| Regression | Observed assertion |
|---|---|
| Geometry primitives and transforms | Rotation/mirror coordinates, stable IDs, line selection/distance, arc midpoint selection and node connectivity after rotation |
| Material labels and physical tags | Gmsh material group dimension/name, named boundary group, assigned block face, nonempty MeshTri and valid triangular Basis |
| Arc/Gmsh mapping | OCC arc entity remains a circle and appears in the named physical boundary group |
| Four adjacent material policies | Four physical materials survive in a pure MeshQuad mesh; quadrilateral Basis assembles; shared vertical interfaces resolve to 4 and 5 distinct nodes, the maximum respective adjacent request |
| Local skin refinement | Median generated edge length in the local skin box is less than in the far region |
| Transfinite progression | Nine nodes on the skin-normal curve; positive spacing varies by more than 1.2:1 |
| Legacy default policy | A material without an explicit policy resolves to its prior `mesh_size` |

OCC fragmentation perturbed some nominal shared corner coordinates by about
`5e-8`; the rectangle-recognition relative tolerance is `1e-6`. It is only
used to classify right angles and equal opposite lengths. The unstructured
size transition retains the existing linear distance ramp and Gmsh Min field;
this controls the target-size field, not a strict element-by-element growth
ratio. Transfinite curves override background size fields along the curves.
Mixed triangle/quad output fails explicitly because the current scikit-fem
facade imports one element family at a time.

No performance benchmark was added; the recorded ~3 s is pytest wall time for
the whole suite and must not be interpreted as solver or meshing throughput.
No production equations, constitutive values, material tables, or TEAM36
reference values were changed in WP1.

## WP2 conforming interface validation

The accepted suite was run before implementation: **14 passed, 17 warnings
in 6.72 s**. After the conforming interface addition, without changing any
existing test or reference value:

```powershell
python -m pytest tests/test_interfaces.py -q
# 29 passed, 1 warning in 1.19 s
python -m pytest -q --junitxml=.wp2tmp/wp2-results.xml -o junit_family=xunit1
# 43 passed, 17 warnings in 2.87 s
```

No tests were skipped. The warning categories are unchanged. The official
Gmsh 4.14.1 Windows SDK and meshio 5.3.5 were temporarily restored under the
target repository to run these commands; no runtime dependencies or reference
repositories were changed. Solver baseline coverage/limitations above remain
in force. Temporary SDK/dependency and JUnit files are not committed.

### Analytical patches and conservation

Planar patch: `[0,2] x [0,1]`, material interface `x=1`, `k0=2`, `k1=5`,
depth `0.4`. With unit boundary temperature difference, exact flux magnitude
is `q=1/(1/k0+1/k1)` and the temperature is piecewise linear. P1/P2 and Q1/Q2
meshes solve the unchanged production thermal form with exact Dirichlet data
on the external boundary. Both real and `(1+2j)` amplitudes are tested.
Axisymmetric patch: `r in [1,3]`, `z in [0,1]`, interface `z=0.5`, the same
conductivities, amplitude `(1.7-0.3j)`, and exact axial flux magnitude
`1/(0.5/k0+0.5/k1)`. Full-revolution interface area is `8*pi`. Complex
amplitudes check scalar algebra and conjugate norms; they do not add a
frequency-domain thermal formulation. Sparse direct solves use scikit-fem
`condense`/`solve` (no iterative stopping tolerance).

Worst errors measured from JUnit properties across these cases:

| Metric | Planar (8 cases) | Axisymmetric (2 cases) | Acceptance |
|---|---:|---:|---|
| Maximum nodal solution error | `3.9721e-15` | `3.3766e-15` | `<1e-12` |
| Weighted trace jump L2 | `8.2751e-17` | `0` | `<1e-12` |
| Absolute integrated outward-flux sum | `5.6023e-15` | `4.6679e-14` | `<1e-12` planar; `<1e-10` axisymmetric |
| Weighted normal-flux jump L2 | `1.2599e-14` | `9.3093e-14` | `<1e-11` planar; `<1e-10` axisymmetric |
| Scaled free-DOF residual | `1.7036e-17` | not separately recorded | `<1e-13` planar |
| Interface area absolute error | not separately recorded | `3.5528e-15` | relative `<1e-14` |

The scaled free residual is `norm((K*U)[free]) / (norm(K.data)*norm(U))`.
These patch tolerances allow floating-point assembly/direct-solve errors on
small exactly representable fields. The adapter separately checks equality
of scalar trace operators against `128*float64-epsilon`; it changes neither
the coefficients nor the production stiffness. Assembly before and after
constructing the interface is identical and global DOF count is unchanged.

### Mesh refinement study

On `[0,2] x [0,1]` with unit conductivity/depth and zero external Dirichlet
conditions, use
`u=(sin(pi*x/2)+0.3*sin(pi*x))*sin(pi*y)` and its exact `-Laplacian(u)` source.
P1 triangles are refined uniformly, keeping the interface at `x=1`. The
energy error below is the gradient error seminorm without a `1/2` factor.

| n (nominal h=1/n) | L2 error | Energy error | Raw flux-jump L2 | Absolute signed flux sum |
|---:|---:|---:|---:|---:|
| 4 | `7.26030e-2` | `7.92956e-1` | `5.79060e-1` | `3.60043e-1` |
| 8 | `1.89176e-2` | `4.03747e-1` | `3.26933e-1` | `1.92207e-1` |
| 16 | `4.78084e-3` | `2.02812e-1` | `1.68585e-1` | `9.76550e-2` |

Observed orders are approximately `1.94/1.98` in L2, `0.97/0.99` in energy
and `0.82/0.96` in the raw one-sided flux jump. Tests require refinement error
ratios greater than `3.0`, `1.8` and `1.6`, respectively, consistent with the
expected asymptotic P1 orders. Algebraic trace jumps stay below `1e-12`.
The nonzero raw gradient flux mismatch on a finite CG mesh is explicitly
reported rather than treated as a redundant constraint to enforce.

### Topology, compatibility and performance limits

Tests additionally cover P3/P4 triangles, hierarchical Q3 traces, distorted
bilinear quads, shuffled element ordering, reverse side ordering, deterministic
side IDs, open/multiple/closed components, outward normals, exact polyline
charts, immutable metadata, axis/per-radian measures, invalid domains and
discontinuous/vector spaces. A Gmsh material-owned-policy case produces pure
quads with 4 shared interface facets and 5 shared nodes/DOFs after physical
material tagging. No saved mesh fixtures were added.

The moving descriptor is only a contract test using two analytic circles at
different radii and frames with angular offset/period/complex phase metadata.
At this conforming checkpoint no rotor motion, nonmatching coupling,
multiplier solve or conditioning experiment was claimed; stationary mortar
results follow below. Curved mesh geometry, vector fields and branched
interface graphs still require dedicated adapters or explicit splitting.

The 2.87 s measurement is suite wall time, not an interface scaling or solver
performance benchmark; the before/after timings are not controlled comparisons.
Trace operators are sparse observations of existing DOFs. Per-case memory and
large-mesh scaling were not measured. Production magnetic/thermal forms,
MeshPolicy and TEAM36 inputs remain byte-for-byte unchanged by WP2.

## WP2 stationary mortar validation

The owner approved the mortar-Lagrange-multiplier proposal. The discrete-space
and endpoint specification was committed before implementation (`d9a1cd9`);
the code and 36 new tests are checkpointed in `192d6f3`. Mathematical
assumptions, sign conventions, sources, API and scope limits are in
[wp2-mortar.md](wp2-mortar.md).

Final command on 2026-10-20 from the target repository, after restoring the
compatible SDK and meshio under temporary `.wp2tmp`:

```powershell
$sdk = (Resolve-Path '.wp2tmp/gmsh-4.14.1-Windows64-sdk/lib').Path
$env:PYTHONPATH = "$((Resolve-Path '.').Path);$sdk;.wp2tmp/deps"
$env:PATH = "$sdk;$env:PATH"
& 'C:\Users\krist\AppData\Local\Programs\Python\Python312\python.exe' -m pytest -q --junitxml=.wp2tmp/mortar-results.xml -o junit_family=xunit1
```

**79 passed, 17 warnings in 3.54 s; zero failures, errors or skips.** The full
JUnit suite time is 3.543 s. All 43 previously accepted cases are unchanged;
36 mortar cases are new. The warnings remain one NumPy `numpy.matlib` pending
deprecation and 16 scikit-fem `.value` deprecations. The runtime/dependency
versions above are unchanged. No new runtime dependency or mesh fixture was
added. Temporary SDK/dependency/report files are not committed.

### Analytical patches and conservation

Sixteen planar thermal cases cover triangle/triangle, quad/quad and both
mixed orders, amplitudes `1` and `1+2j`, and prescribed/free interface
endpoints. Independent trace grids have 3 and 5 segments. The two conductivities
are 2 and 5, planar depth 0.4, with piecewise-linear exact potential and
constant flux magnitude `1/(1/2+1/5)`. The interface uses endpoint-modified P1
multipliers and exact strong endpoint continuity. Existing production thermal
forms are used unchanged.

| Metric | Maximum measured over 16 planar cases | Test threshold |
|---|---:|---:|
| Nodal solution error | `8.6889e-15` | `<1e-12` |
| Weak jump, multiplier-mass dual norm | `4.3697e-15` | `<1e-12` |
| Raw trace-jump L2 | `4.7672e-15` | `<1e-12` |
| Absolute integrated raw outward-flux sum | `4.1045e-15` | `<1e-12` |
| Scaled reduced-system residual | `3.2215e-17` | `<1e-13` |
| Absolute complex algebraic interface work | `5.7732e-15` | `<1e-12` |
| Endpoint jump | `0` | exactly `0` |

The multiplier reproduces the exact signed flux within absolute `1e-12`;
the raw normal-flux jump L2 is checked below `1e-11`. Distributed multiplier
flux integrals are equal/opposite by construction, and the independent raw
gradient flux is separately checked against the analytic solution. For fixed
endpoints, the reduced multiplier RHS is explicitly nonzero: lifting is not
silently omitted. The residual normalization is
`norm(K_free*x-f_free)/(norm(K_free.data)*norm(x)+norm(f_free))`.
The weak-jump norm is `sqrt(j^H M_mu^-1 j)` for
`j=B0*U0-B1*U1`; it is distinct from the unprojected trace-jump norm.

Additional production-form validations:

| Case | Measured result | Acceptance / interpretation |
|---|---|---|
| Axisymmetric thermal, both mixed element orders, complex amplitude `1.7-0.3j`, radial trace `[1,3]`, 4 vs 7 segments | Max nodal error `1.8691e-14`; max weak-jump norm `2.6269e-14`; max flux-integral error `6.1328e-11`; L2 pairing indicator `1.27198` | Solution/jump `<1e-11`, residual `<1e-13`; exact interface area `8*pi` relative `1e-14`; analytic flux relative `5e-12`. Existing thermal `r+1e-12` regularization is retained while interface measure is exactly `r`, accounting for the small flux difference. |
| Complex planar harmonic magnetic, production stiffness plus `+j*omega*sigma` mass, `omega=7`, `nu=(2,5)`, `sigma=(0.3,0.8)` | Nodal error `1.0474e-15`; scaled residual `2.3534e-17` | Error `<1e-11`, residual `<1e-13`, jump/work `<1e-12`; non-Hermitian matrix is preserved. Manufactured source `j*omega*sigma*u_exact`, not a loss/power benchmark. |
| Axisymmetric magnetic uniform Bz, different reluctivities, radial trace 4 vs 7 segments | Nodal error `8.8818e-16`; weak-jump norm `2.8847e-15` | `A_phi=0.3*(r+1e-10)` respects the current production regularization; `Bz=0.6`, `Br=0`, multiplier near zero within `1e-10`. Does not establish nonzero magnetic interface traction or near-axis behavior. |

No new physical weak form or phasor average is introduced. Raw and multiplier
flux diagnostics use the declared outward orientation. Strong endpoint
identification can also carry equal/opposite nodal reactions; these should not
be confused with the distributed multiplier flux alone.

### Independent-mesh refinement

Use the same exact manufactured field/source as the conforming study above
on `[0,2] x [0,1]`, unit conductivity/depth, interface `x=1`. For nominal
`h=1/n`, the left trace has n segments, right trace `3*n/2+1`, with n cells in
the x direction per subdomain. Exact interface flux is
`lambda=0.3*pi*sin(pi*y)`. Volume quadrature order is 5; common interface
quadrature order is 6. Energy error is the gradient seminorm, not stored
physical energy. The sparse direct solve has no iterative stopping tolerance.

| Families | n | Field L2 error | Energy error | Multiplier-flux L2 error | Raw jump L2 | Weak jump norm |
|---|---:|---:|---:|---:|---:|---:|
| P1 / P1 | 4 | `6.39603e-2` | `7.39593e-1` | `2.15546e-1` | `1.85544e-2` | `5.8643e-16` |
| P1 / P1 | 8 | `1.68872e-2` | `3.78723e-1` | `7.93128e-2` | `4.41000e-3` | `1.5925e-15` |
| P1 / P1 | 16 | `4.29503e-3` | `1.90888e-1` | `2.76361e-2` | `1.10251e-3` | `7.4585e-15` |
| P1 / Q1 | 4 | `5.78590e-2` | `6.92884e-1` | `1.91646e-1` | `1.93627e-2` | `7.5376e-16` |
| P1 / Q1 | 8 | `1.52242e-2` | `3.53718e-1` | `7.51671e-2` | `4.48269e-3` | `3.6294e-15` |
| P1 / Q1 | 16 | `3.86359e-3` | `1.78053e-1` | `2.68859e-2` | `1.10873e-3` | `4.0714e-15` |

Observed field L2 orders are `1.92-1.98`, energy `0.97-0.99`, multiplier
flux `1.35-1.52`; raw jumps decrease on every refinement. Tests require
successive error ratios `>3.0`, `>1.7` and `>1.3`, respectively, and monotone
raw-jump decrease. Each weak jump/work is `<1e-11` and scaled residual
`<1e-13`. Weak matching does not assert pointwise trace equality on a finite
nonmatching mesh; the nonzero raw jump is measured explicitly.

### Rank, mesh ratio and conditioning

Keep four multiplier-side segments (three modified multipliers), four
volume cells in x and homogeneous external Dirichlet data; vary the other
trace. After endpoint and boundary elimination all three constraints retain
full numerical rank. The trace L2 indicator uses Cholesky-whitened constraint
and trace/multiplier mass matrices. It is not an H1/H(-1/2) PDE inf-sup proof.
Numbers below are measured without penalty or diagonal regularization.

| Trace segments | Discrete trace L2 indicator | Trace pairing condition | Unscaled saddle condition (2-norm) |
|---|---:|---:|---:|
| 4 / 5 | `1.25700` | `1.10972` | `411.920` |
| 4 / 8 | `1.28684` | `1.09898` | `375.803` |
| 4 / 16 | `1.30908` | `1.08031` | `740.664` |
| 4 / 32 | `1.32006` | `1.07132` | `1498.813` |

Tests require full rank, indicator `>sqrt(eps)` and finite condition, without
freezing these unscaled condition numbers as universal reference bounds.
The reverse-order case also explicitly selects the finer 7-segment trace
and retains six independent multipliers. Closed-loop square coupling uses
16 periodic multipliers with no endpoint elimination and reproduces a
constant complex solution. These checks do not guarantee stability for every
geometry, coefficient contrast or mesh ratio.

The remaining new cases verify four element pairings at common quadrature,
separate Gmsh meshes with physical surface/boundary tags, exact linear
transmission, and explicit rejection of shared-mesh duplicate coupling,
geometric mismatch, overlapping normals, unsupported P2 traces, missing
boundaries, endpoint conflicts, interior trace Dirichlet data, ungauged pure
Neumann systems, nonidentity phase, insufficient open multiplier segments,
invalid side IDs, duplicate constraint rows and singular physics blocks.

### Performance and remaining coverage

The full 3.54 s is test wall time, not a controlled performance comparison.
Production assembly and direct solve use sparse operators. The constraint
rank check uses row-scaled sparse Gram factorization on active trace columns;
epsilon/dimension-scaled pivots reject numerical dependence. Explicit
`diagnostics()` performs trace-sized dense factorizations and computes full
reduced-system conditioning only within `max_dense_dofs` (default 512; 0 omits
that estimate). Large-scale memory, preconditioning and throughput are not
measured. No persistent mesh fixtures were added.

Nonlinear/transient/circuit end-to-end mortar solves, near-axis or nonzero
axisymmetric magnetic traction, higher-order/vector/DG/curved coupling,
automatic crosspoints, moving air-gap equations and phase-periodic coupling
are not validated by this step. The existing circuit, backward-Euler and
reduced TEAM36 tests all still pass. Historical full-resolution TEAM36 and
other physics coverage gaps above remain open. The benchmark energy remains
`2.48e7 J` and material properties are untouched. This records the WP2 checkpoint.

## WP3 postprocessing validation

WP3 is implemented on `work/wp3-postprocessing`. The design and initial
characterization precede implementation (`bac4574`); production postprocessing
and analytical tests are checkpointed in `136f389`. Physical assembly, solver,
circuit equations, geometry/mesh policies, mortar, TEAM36 data and all 79
accepted tests are unchanged. Prior WP2 sections are historical checkpoints.

Final executed command (same Python/dependency versions as above):

```powershell
$sdk = (Resolve-Path '.wp3tmp/gmsh-4.14.1-Windows64-sdk/lib').Path
$env:PYTHONPATH = "$((Resolve-Path '.').Path);$sdk;.wp3tmp/deps"
$env:PATH = "$sdk;$env:PATH"
& 'C:\Users\krist\AppData\Local\Programs\Python\Python312\python.exe' -m pytest -q --junitxml=.wp3tmp/all-results.xml -o junit_family=xunit1
```

**126 passed, 17 existing warnings in 5.21 s**, no errors/failures/skips;
JUnit wall time 5.212 s. There are 47 new cases: four pre-extraction public
characterization cases and 43 analytical/regression cases. Warnings remain
one NumPy matlib pending deprecation and 16 existing scikit-fem `.value`
deprecations. Temporary SDK/meshio/JUnit files are not tracked; no mesh
fixtures, runtime dependency changes or reference-result updates were made.

### Fields and energy

P1/P2 triangle and Q1/Q2 quad cases evaluate native FE derivatives at interior,
boundary and axis points and at quadrature, including complex coefficients.
Planar `A=(2*x+3*y)*(1+2j)` has `(Bx,By)=(3,-2)*(1+2j)`. Axisymmetric
`Aphi=0.3*r*(1+2j)` uses the unchanged isotropic regularization away from the
axis; regular `r=0` gives `Bz=2*dA/dr`. Quadratic polynomial fields and explicitly
selected one-sided cells, invalid mappings and graded quads are also covered.

| Observable | Worst measured error | Acceptance / interpretation |
|---|---:|---|
| Planar point B, four element families | `3.1777e-14` | Exact analytical FE field; quadrature comparison absolute `2e-13` |
| Axisymmetric point B relative to unregularized uniform B | `2.9167e-10` | `<4e-10`; explicit `O(1e-10/r)` effect at smallest positive probe radius 0.23 |
| Axisymmetric quadrature B vs regularized analytic formula | checked, not separately recorded | absolute `<2e-13`; expected `Bz=0.3*(1+r/(r+1e-10))*(1+2j)` |
| Linear planar energy | `8.8818e-16` | Expected `0.4 J` on area 2, depth 0.4, B=1 and nu=1 |
| Reversible planar BH energy | `1.6654e-15` | Expected `0.8 J` with H=2B and W=B^2 |
| Linear axisymmetric energy | `6.2835e-10` | Expected physical `4*pi J`, relative `<8e-11`; retained matrix `r+1e-10` causes `2*pi*1e-10` difference |
| Reversible axisymmetric BH energy | `4.9738e-14` | Expected `8*pi J` on r=[1,3], z=[0,1]; exact physical volume weights |

Linear energy retains a frozen constitutive matrix with factor 0.5 static/RMS
or 0.25 peak-average; planar depth is now applied once because production
planar stiffness is per unit depth. BH energy uses quadrature, not an element
RMS B surrogate, and is restricted to real reversible LosslessBHCurveModel.
The exact antiderivative test includes interior segment values and the
unchanged model's constant end-H extrapolation: energies at
B=[0,0.5,1,1.5,2,3] are [0,0.25,1,2.5,5,11] for H=[0,2,6] at B=[0,1,2].
No constitutive data, state commit or field equation is changed.

### Joule heat and power balance

Tests use `E=-j*omega*A-gradV`, conduction `J=sigma*E`, peak factor 0.5,
RMS/DC factor 1 and real BE instantaneous factor 1. Runtime sigma and gradV
are refreshed; full/local element arrays and a nonzero interference term are
checked. A cancelling gradV yields zero heat. Impressed source work is exposed
separately, without adding it to Joule heat. Copper/iron categories cannot
introduce a hysteresis term or double-count overlapping selections. Complex
instantaneous data, missing current-circuit gradV and conflicting factors fail.
Exactly real values stored in a complex dtype by the circuit solver remain valid.

| Case | Measured result / error | Test bound |
|---|---|---|
| DC conductor, gradV=-3, sigma=5, area 1, depth 0.2 | `P=9 W` | pytest scalar approximation; all legacy output modes checked |
| Constant complex E, planar and axisymmetric, peak/RMS | matches `factor*sigma*abs(E)^2*volume` | relative `1e-13` |
| Axisymmetric A=r*(1+2j), gradV=-0.7+0.4j, sigma=3, omega=2 | `P=1395*pi W`, four element families | relative `2e-14`; validates cubic radial integrand |
| Graded Q2 mesh, A=x^2, sigma=3, omega=2, depth 0.7 | `P=0.84 W` | relative `1e-13`, explicit degree-6 quadrature |
| Existing planar current-driven harmonic circuit | `abs(P_Joule-Re(V*conj(I))/2)=2.4981e-16 W` | absolute `<2e-12` |
| Existing planar voltage-driven harmonic circuit | balance error `1.1103e-16 W` | absolute `<2e-12` |
| Existing current-driven BE step | balance error `5.2736e-16 W` | absolute `<2e-12`, current error `<1e-12` |

Circuit balances use actual production assembly/augmentation, zero-A exterior
constraints and planar depth=length=1. BE separately checks
`P_in=P_Joule+(W_new-W_old)/dt+delta_A^H*K*delta_A/(2*dt)` with dt=0.1;
the last term is algorithmic dissipation, not physical heat. The existing sparse
direct solve has no iterative stopping tolerance. General nonunit-depth/toroidal
terminal-current conventions are not reformulated or claimed validated. Loss
integration includes physical depth and exact `2*pi*r` once, with default
quadrature degree `2*element.maxdeg+2` and optional explicit order.

### Maxwell force, torque and weighted alternative

Use unit permeability to normalize the kernel, depth 0.4 and uniform Bx=0.7.
An analytical line current I=2*pi at the origin gives exact
`Fy=I*Bx*depth=1.7592918860102842`, Fx=0. The field is FE interpolation of
`A=0.7*y-log(r)`, regularized only inside the excluded source core. Three square
air contours have half-widths 0.75, 1 and 1.25. Normals come from enclosed cells;
normal reversal reverses force. A translated center checks moment-arm signs,
and complex `(1+j)*A` with peak averaging reproduces static force.

The harmonic weight is 1 on the square of half-width 0.5 and 0 on half-width
1.5; the volume integral uses only that source-free shell. n denotes cells
across the whole width-4 domain (h=4/n). This is analytical postprocessor
validation, not a new magnetic field PDE solve; only the auxiliary mask is solved.

| Family | n | Max absolute contour Fy error | Weighted Fy error | Spread over three contours |
|---|---:|---:|---:|---:|
| P1 | 32 | `9.59289e-2` | `1.31515e-3` | `3.89954e-2` |
| P1 | 64 | `4.73149e-2` | `3.18559e-4` | `1.90816e-2` |
| P1 | 128 | `2.34954e-2` | `7.85963e-5` | `9.43704e-3` |
| Q1 | 32 | `9.59289e-2` | `1.27872e-3` | `3.89954e-2` |
| Q1 | 64 | `4.73149e-2` | `3.14872e-4` | `1.90816e-2` |
| Q1 | 128 | `2.34954e-2` | `7.82338e-5` | `9.43704e-3` |

Contour errors converge at about first order; weighted errors at about second
order. At n=128 worst contour relative error is 1.34%, weighted 0.00447%.
Both must decrease at every refinement; finest contour error `<2%`, weighted
`<0.5%`. Mask scaled free residual stays below `8.025e-18` (test `<1e-13`),
with exact imposed boundary values. Masks retain native mesh/space ownership.

A second reference uses opposite currents +/-2*pi at x=+/-0.25, giving zero
net force and nonzero intrinsic torque
`Tz=2*0.25*2*pi*0.7*0.4=0.8796459430051421`.

| Family | n | Contour torque absolute error | Weighted torque absolute error |
|---|---:|---:|---:|
| P1 | 32 | `3.58782e-2` | `4.26401e-3` |
| P1 | 64 | `1.79421e-2` | `1.13069e-3` |
| P1 | 128 | `8.96890e-3` | `2.87121e-4` |
| Q1 | 32 | `3.49331e-2` | `5.49204e-4` |
| Q1 | 64 | `1.72959e-2` | `1.36605e-4` |
| Q1 | 128 | `8.60534e-3` | `3.40562e-5` |

Torque errors decrease with the same 2%/0.5% finest-grid budgets. Axisymmetric
Aphi=(r+1e-10)/2 gives Bz=1: open top-surface axial traction on r=[1,3] is
`4*pi` within relative `1e-13`; net Cartesian radial force and axial torque
are zero by symmetry. Direct stress also matches retained quadratic force/
torque forms on a complex open path. Metadata-backed tests reject conducting/
non-air cells and contours on an air/iron boundary. Topology, mask and mapping
failures are covered. No FEMM binary or moving-band result is claimed.

### Complete WP3 test-run ledger

| Stage | Executed result | Action / interpretation |
|---|---|---|
| Before production changes | 79 passed, JUnit 8.726 s | Captured accepted baseline unchanged |
| Initial public characterization | 4 passed in 0.51 s | Committed before extraction |
| Immediately after extraction | 4 passed in 0.48 s | Constructor paths preserved |
| First analytical suite | 9 failed, 22 passed in 1.93 s | Four failures exposed omitted planar depth; one exposed inverse-quad exception handling; two near-axis expectations needed the retained regularized analytic formula; two force cases needed a finer mesh to meet the unchanged 2% budget |
| After corrections | 31 passed in 2.19 s | Fixed implementation; used exact regularized formula and refined to n=128, without changing accepted references or loosening the force budget |
| Added DC/BE/mask cases | 34 passed in 2.32 s | Real circuit storage dtype and temporal balance covered |
| First full integration | 1 failed, 116 passed in 5.17 s | Overbroad negative-node rejection blocked existing Gmsh axis roundoff; confined radius validation to evaluated physical points/weights, without changing mesh or reference outputs |
| Compatibility/graded cases | 119 passed in 4.75 s | Original 79 cases all pass |
| Varying-radius power cases | 123 passed in 4.67 s | Quadrature includes radial metric |
| Nonzero torque reference | 125 passed in 5.20 s | Intrinsic torque validated |
| Real-storage/factor consistency | 125 passed in 5.27 s | Zero-imaginary storage accepted; instantaneous factor checked |
| Final interface guard | 126 passed in 5.21 s | Final source result; zero skips/failures/errors |

Only trailing blank-line normalization and documentation updates followed the
final numerical run. `git diff --check` is clean. These times include import/
cache effects and are not a controlled speedup comparison. Sparse mask solves
and FE probe maps are used; large-scale memory/throughput and nonlinear/history-
aware recovery were not benchmarked. At most 128x128 generated grids are used;
no reusable mesh fixture is saved.

Remaining scope and migration restrictions are explicit in
`wp3-postprocessing.md`. Full-resolution TEAM36 and historical physics-baseline
gaps remain open. No material property was altered, and the benchmark energy
remains `2.48e7 J`. This records the WP3 checkpoint; the subsequent WP4 step follows.

## WP4 stationary electrostatic validation

Final command on the same pinned Windows/Python environment:

```powershell
$sdk = (Resolve-Path '.wp4tmp/gmsh-4.14.1-Windows64-sdk/lib').Path
$env:PYTHONPATH = "$((Resolve-Path '.').Path);$sdk;.wp4tmp/deps"
$env:PATH = "$sdk;$env:PATH"
& 'C:\Users\krist\AppData\Local\Programs\Python\Python312\python.exe' -m pytest -q --junitxml=.wp4tmp/all-results.xml -o junit_family=xunit1
```

**181 passed, 17 existing warnings in 6.17 s** (JUnit 6.167 s), no failures,
errors or skips. All 126 prior cases are unchanged; 55 cases in
`tests/test_electrostatic.py` are new. Warnings remain the NumPy matlib pending
deprecation and 16 existing scikit-fem `.value` notices. Python 3.12.2, SciPy
1.16.2, scikit-fem 11.0.0, NumPy 2.3.4, Gmsh 4.14.1 and meshio 5.3.5 remain
unchanged. Runtime `epsilon_0=8.8541878188e-12 F/m` was printed and verified.
SDK/meshio/JUnit artifacts are temporary under the target, not tracked.

### Analytical plates, dielectric interfaces and constitutive laws

Eight P1/P2/Q1/Q2 planar/axisymmetric plate cases have V=3 across a gap,
epsilon_r=4, with exact linear potential. Planar dimensions: gap 2, width 1,
depth 0.4; `C=4*epsilon_0*0.4/2`. Axisymmetric plates span r=[0,2], gap 1;
`C=4*epsilon_0*4*pi`. Axis potential is not artificially set to zero.

| Observable | Worst measured error | Test threshold |
|---|---:|---|
| Plate nodal V | `3.0421e-14 V` | absolute `<2e-12` |
| Reaction capacitance | relative `5.1775e-14` | relative `2e-12`; raw-flux and energy definitions also checked |
| Global charge balance, normalized by C*3 | `7.0440e-14` | `<2e-12` |
| Free-system scaled residual | checked `<1e-13` | default solver acceptance `1e-10` |
| Rotated anisotropic D-vector norm | relative `1.4448e-14` | `<1e-11` |
| Three-electrode C symmetry | relative `1.7735e-16` | `<1e-13` |
| Three-electrode C row sum | relative `3.5122e-15` | `<1e-12` |

Four two-layer dielectric cases use epsilon_r=2/5 with equal unit thicknesses,
exact series capacitance `depth/(1/epsilon_1+1/epsilon_2)`. Shared FE DOFs are
unchanged. Interface potential/tangential-E continuity and opposite normal-D
balance are checked against 1e-11/1e-12 normalized roundoff budgets. Per-material
energy sums to the total; empty selections give zero. No redundant coupling
constraint or new meshing method is used.

Eight rotated-anisotropic patches use principal epsilon_r=(2,7), angle 30 deg
and V=2*x+3*y. Axisymmetric rho=D_r/r on r=[1,3] supplies the exact source.
The near-cancelled D_r component is assessed using the whole vector norm,
not division by its near-zero component. Four quadratic P2/Q2 planar/axisymmetric
Poisson patches have V=x^2+y^2 and rho=-4*epsilon or -6*epsilon, respectively.
They verify the physical energy and source/electrode-work identity. The latter
is `2W=V^T*(rhs+reaction)` for these no-Robin cases, with error/epsilon_0 <1e-11.

The external-parameter table case freezes epsilon_r(T), then changes T after
solving: old postprocessing remains unchanged and the new capacitance scales
4/3 as expected. Material inherits core.Material and mesh_policy unchanged.
Tests reject negative/zero/nonfinite/complex or nonsymmetric/non-SPD material
data, absent/out-of-range table inputs, nonlinear/history laws, incomplete/
overlapping domains and mismatched FE types. Constant table-end extrapolation
is tested only when explicitly requested; no default extrapolation is added.

### Boundary, conductor, gauge and matrix checks

Normal D signs and Robin `q_n=alpha*V-source` are checked with V=x, both with
fixed and Robin left reference. Pure-Neumann V=x needs an explicit gauge;
incompatible charge is rejected even with a gauge. Disconnected components
require separate references. Fixed/floating overlap, conflicting corner V,
negative Robin alpha, ambiguous corner reaction queries and a zero-area floating
axis are rejected. The generic sparse solver also validates complex algebra,
all-fixed systems, singular blocks and invalid residual/DOF inputs.

The floating-conductor reference consists of two unit-width dielectric gaps
separated by an excluded ideal conductor. With outer potentials 0 and 2 and
epsilon_r=4, the neutral conductor is at V=1. Imposing
Q=0.6*epsilon*depth shifts it to V=1.3, with charge absolute error <1e-24 C and
global balance/epsilon_0 <1e-12. A two-electrode matrix equals
`C*[[1,-1],[-1,1]]`. A three-electrode two-hole geometry verifies symmetry,
positive semidefiniteness (two positive eigenvalues and one gauge mode), zero
row sums, `Q=C*V`, `W=V^T*C*V/2`, and no mutation of original boundary data.
No symmetry/row-sum correction or penalty hides an assembly error.

Two actual Gmsh cases use centimeter CAD geometry and physical depth 1 m,
ElectrostaticMaterial-owned structured policies, named material/boundary groups,
and P2 triangle or Q2 quad import. Capacitance matches epsilon_0*0.01/0.02
within relative 2e-12. Default quadrature degree is `2*element.maxdeg+2`,
with explicit order override. Direct solves have no iterative stopping rule;
the free residual is normalized by `||A_free.data||*||u_free||+||lifted_rhs||`.

### Manufactured refinement

On the unit square use V=sin(pi*x)*sin(pi*y), epsilon_r=4,
rho=2*epsilon*pi^2*V and zero exterior potential. Errors below are unweighted
potential L2 and gradient seminorm, with nominal h=1/n.

| Family | n | L2 error | Gradient error | Scaled free residual |
|---|---:|---:|---:|---:|
| P1 | 4 | `7.90946e-2` | `8.38546e-1` | `3.4755e-17` |
| P1 | 8 | `2.11339e-2` | `4.31798e-1` | `2.0883e-17` |
| P1 | 16 | `5.37750e-3` | `2.17536e-1` | `8.9862e-18` |
| Q1 | 4 | `3.03921e-2` | `5.01368e-1` | `3.6728e-17` |
| Q1 | 8 | `7.60100e-3` | `2.51514e-1` | `2.1207e-17` |
| Q1 | 16 | `1.90057e-3` | `1.25874e-1` | `1.4495e-17` |

Successive L2 error ratios must exceed 3, gradient ratios 1.8: approximately
second- and first-order convergence. Axisymmetric coaxial capacitors on r=[1,2],
length 1 use V=log(r)/log(2) and `C=2*pi*epsilon/log(2)`. Four cells are retained
in z while refining r; reaction capacitance and raw boundary gradient flux
are reported separately.

| Family | radial n | V L2 error | C relative error | Raw electrode flux relative error |
|---|---:|---:|---:|---:|
| P1 | 8 | `1.18285e-3` | `7.01785e-4` | `3.33255e-2` |
| P1 | 16 | `3.05272e-4` | `1.75794e-4` | `1.62374e-2` |
| P1 | 32 | `8.45006e-5` | `4.39703e-5` | `8.01528e-3` |
| Q1 | 8 | `1.17489e-3` | `7.02547e-4` | `3.29833e-2` |
| Q1 | 16 | `2.94620e-4` | `1.75991e-4` | `1.60518e-2` |
| Q1 | 32 | `7.37116e-5` | `4.40201e-5` | `7.91838e-3` |

Tests require ratios >3 for L2/capacitance, >1.8 for raw flux, finest C error
<1e-4. Algebraic charge balance remains near roundoff while raw flux converges
more slowly. No Aphi metric/axis regularization is imported into this scalar V
formulation; it uses the exact 2*pi*r measure.

### FEMM reference and executable example

The [FEMM electrostatics tutorial](https://www.femm.info/doku/doku.php?id=electrostaticstutorial)
reports approximately 90.66 pF for concentric square conductors of side 2/4 cm,
air and depth 1 m. Reproduce the quarter L-shaped dielectric with symmetry
boundaries, then multiply charge by four. P1 results are:

| Grid n across 2 cm | Full capacitance | Scaled free residual |
|---:|---:|---:|
| 16 | `91.3924081 pF` | `9.8707e-18` |
| 32 | `90.9180893 pF` | `4.9655e-18` |
| 64 | `90.7338365 pF` | `2.7097e-18` |

The finest result differs by about 0.08145% from the published approximate
default-mesh value; the predeclared comparison bound is 2%. Refinement changes
decrease. This is an independently meshed numerical reference comparison, not
a FEMM executable or identical-mesh comparison. FEMM's historical epsilon_0
rounding is not substituted for SciPy's recorded constant.

`python -m examples.electrostatic.capacitor` was executed successfully for both
geometries (two additional importable example tests are included above):

| Geometry | C [F] | W [J] at 10 V | Plate Q [C] | Scaled free residual |
|---|---:|---:|---:|---:|
| Planar | `5.31251269128e-11` | `2.65625634564e-9` | `5.31251269128e-10` | `9.6987e-18` |
| Axisymmetric | `8.34487542151e-11` | `4.17243771076e-9` | `8.34487542151e-10` | `9.2836e-18` |

### Complete WP4 run ledger and limits

| Stage | Executed result | Interpretation |
|---|---|---|
| Accepted suite before new source | 126 passed, 17 warnings, 9.74 s | Source checkpoint 57eb0be |
| Scalar probe extraction | 126 passed, 17 warnings, 5.20 s | Magnetic behavior preserved before electrostatic equations |
| First electrostatic suite | 3 failed, 34 passed, 1 warning, 1.98 s | Near-cancelled anisotropic D_r caused component-relative error normalization to overstate roundoff; vector-norm error is the appropriate criterion |
| Norm-scaled D and invalid-input/coax/matrix cases | 49 passed, 1 warning, 1.88 s | Same 1e-11 vector error threshold; no production/reference/material change to mask failure |
| Full suite and CLI examples | 177 passed, 17 warnings, 6.27 s; CLI exit 0 | Original 126 regressions unchanged |
| Reconfiguration/axis/table/scalar guards | 181 passed, 17 warnings, 6.38 s | Additional validation and physical zero-measure rejection |
| Final per-material energy checks | 181 passed, 17 warnings, 6.17 s | Final numerical source/tests; zero skips/errors/failures |

Times include imports/cache and are not a controlled performance comparison.
All forms, solves and conductor maps are sparse. C matrices use one physical
assembly followed by unit-voltage solves; no large-scale memory/conditioning
or throughput benchmark was performed. Largest new reference grid has 6144
triangles. No reusable mesh fixture or dependency source was saved.

Current scope is the stationary real SPD dielectric milestone. Nonlinear/
history/complex response, EQS conductivity/frequency/time, general open or
periodic boundaries, electrostatic forces/torques and curved mesh geometry are
not claimed validated. Existing physical formulations, MeshPolicy, mortar,
TEAM36 data and its `2.48e7 J` reference remain unchanged. Remaining API and
migration limits are in `wp4-electrostatics.md`. WP5 has not been started.

## WP5 — superseding solver validation (2026-10-20)

The user authorized WP5 first, followed by WP4 completion and WP6. WP5 final:
**220 passed, zero skips/failures, 451 deprecation warnings, 15.10 s**.
Warnings arise from legacy NumPy matlib and scikit-fem `.value` calls and are
scheduled for WP6 cleanup. Dependency versions match the prior baseline.
The 39 new cases validate residual gates, exact constraints, history isolation,
complex/indefinite linear algebra, nonlinear B-H, thermal BE, Curie models,
temperature conductivity, complex circuits and runtime frequency promotion.

`wp5-solvers.md` records equations, timings, per-file changes and limitations.
The original TEAM36 update-only observations are retained above. A new
fixed-mesh tolerance study at 1e-7/1e-9/1e-11 produces temperature rises
14.4536213213 / 14.4536883434 / 14.4536888779 K and heat-source maxima
120842655.4497 / 120842771.0259 / 120842771.9780 W/m³. Successive errors shrink
by more than ten, with final changes 5.35e-7 K and 7.88e-9 relative.
The test checks convergence rather than replacing the old observation with an
arbitrary new target. Physical tables and the **2.48e7 J** reference are unchanged.
# WP4 EQS completion — 2026-10-20

After WP5, all 55 stationary electrostatic regressions passed following shared
conductor extraction. Then 43 EQS cases passed, and the full suite passed
**263 tests, zero skips/failures, 451 legacy deprecations, 15.11 s**. An additional
importable CLI regression is included in the final WP6 full-suite run below.
Analytical coverage: harmonic plate admittance/loss/power for P1/P2/Q1/Q2 in
planar/axisymmetric geometry; complex floating current; layered total-current
continuity and free interface charge; Neumann/Robin/gauges, passive Debye law;
RC current charging/discharging, series-Robin RC, charge relaxation and BE
refinement, manufactured complex source spatial refinement. Source links,
equations, SI/phasor conventions and per-file risks are in `wp4-eqs.md`.

## WP7 measured validation (completed 2026-10-21)

The pre-WP7 suite passed **285 tests in 16.76 s**. After structured TEAM36,
conservative coupling, restart/locking, opt-in assembly and linear acceleration,
the final complete suite passed **322 tests in 96.89 s**, no failures/skips and
warnings treated as errors. JUnit uses `-o junit_family=xunit1` because the
existing `record_property` fixtures intentionally report numerical metrics.
The exact cp-primitive, manufactured uniform-billet enthalpy and low-field
material illustration tests are included. The enthalpy integration reproduces
the analytical cylinder mass and original cp integral within 2e-14 relative.
Earlier complete checkpoints passed 319 tests (95.65 s) and 320 (90.89 s).
Runtime includes concurrent long-run work and is not a controlled comparison.

Environment: Python 3.12.2, NumPy 2.3.4, SciPy 1.16.2, scikit-fem 11.0.0,
Gmsh Python/API and native SDK 4.14.1, meshio 5.3.5, Matplotlib 3.10.7.

The requested full run has 171 states, 0–10 s at dt=0.2 s and 10–70 s at
dt=0.5 s. It uses Model A, C=20 Celsius, 3500 A RMS, 2 kHz, unchanged
material tables, EM residual threshold 1e-6 and heat threshold 1e-8.
Its fixed mesh has 27,294 triangles / 54,843 P2 magnetic DOFs and
26,574 triangles / 53,613 P2 thermal DOFs. Maximum radial sizes are
250 micrometers in the core and 45.455 micrometers in the outer 0.5 mm;
bulk axial size is 4.995 mm. Four interfaces share nodes/DOFs. No remeshing.

### Independent frozen cold-state mesh study

| Mesh | EM DOFs | Full-billet power [W] | Change from nominal |
|---|---:|---:|---:|
| Nominal | 54,843 | 180729.497254442 | — |
| Coarser radial/axial/air/coil | 15,150 | 181676.845063641 | +0.5242% |
| Finer radial | 107,967 | 180349.048466169 | -0.2105% |
| Finer axial | 106,759 | 180726.580116257 | -0.001614% |
| Finer air/coil | 54,950 | 181623.310731078 | +0.4946% |

All four independent solves met the unchanged 1e-6 nonlinear residual gate.
This measures cold-state spatial sensitivity, not hot Curie-front convergence.
Diagnostic meshes are generated outputs rather than committed fixtures.
Native FE shape functions evaluate initialization on each diagnostic mesh;
this operation does not transfer or alter the full transient's history.

### Independent frozen hot state at 25 s

The nominal 25 s state gives 239293.990050179 W. With the same continuous
temperature field initialized on the finer radial mesh (107,967 magnetic
DOFs), the independent magnetic solve gives **239291.881089916 W**,
**-0.0008813%** relative change. It accepted residual 8.26178e-7 after
33 Anderson iterations without Picard fallback; solve time 303.60 s,
total setup/interpolation/solve time 322.72 s. This checks a frozen hot-state
magnetic problem and does not rerun the thermal history on the finer mesh.
The 25 s nominal midplane T=770 crossing is at r=26.5734 mm. The local
homogeneous estimate delta=sqrt(2/(omega*mu0*mu_r*sigma)) has a minimum
about 0.4017 mm along that profile; the surface value is about 11.967 mm.
The local skin-depth expression is diagnostic, not a new constitutive model.

### Independent frozen hot state at 62.5 s

The nominal power is **63892.186166709 W**; radial refinement gives
**63906.432210794 W**, a **+0.0222970%** change. The nonlinear residual is
8.7478772e-7, with 38 Anderson iterations and 161.37 s total study time.
Both hot studies prescribe the saved temperature field and do not integrate
a finer-mesh thermal history. These small power differences do not establish
pointwise permeability convergence or eliminate the visible local ripples.

### Independent short-time refinement

A coarser full-20-turn P2 model ran to 0.4 s with EM/heat precision
1e-8/1e-10. The physical geometry and material data were unchanged.

| dt [s] | Midplane surface [C] | Induced energy [J] |
|---:|---:|---:|
| 0.2 | 73.9329855060 | 80791.1777031 |
| 0.1 | 76.5757355661 | 82159.5514540 |
| 0.05 | 77.9943596143 | 82889.3572659 |
| 0.025 | 78.7267158684 | 83266.1112047 |

Successive temperature differences are 2.64275, 1.41862 and 0.732356 K;
the ratios approach two, consistent with first-order staggered BE. The maximum
discrete step-balance defect was 2.98e-8. This does not establish time-step
convergence of the full 70 s transient or its Curie crossing.

### Migrated short smoke case

The tested two-half-turn coarse SI case uses the corrected coil packing and
axisymmetric surface-loss composition. It is a new scenario and does not
silently replace the legacy observations recorded above. At nonlinear
tolerances 1e-5/1e-7/1e-9 the 0.2 s maximum rises are
3.15285177359 / 3.15285221383 / 3.15285220768 K; final powers are
9714.39752664 / 9714.39929925 / 9714.39929533 W. Successive differences
decrease, with no material-table change. The old example implementation is
recoverable from Git at `814cc52`.

### Reference interpretation

The reference induced energy remains **2.48e7 J**. Its integration interval is
not unambiguously specified by the supplied document. The 700 Celsius
resistivity remains **9.50e-6 ohm m**; no decimal correction or smoothing was
introduced. Raster-figure values are approximate observations and do not
provide an exact numerical regression dataset. The completed run's reference
comparison is below; successful unit tests do not by themselves prove reference
agreement. See `wp7-team36.md` for modeling conventions and scope.

### Completed requested 70 s transient

All 170 steps accepted the original nonlinear residual criteria, with 171
finite saved states, no Anderson-to-Picard recovery and no adaptive remeshing.

| Time [s] | Full-billet power [W] | Midplane axis [C] | Midplane surface [C] | Midplane T=770 crossing [mm] |
|---:|---:|---:|---:|---:|
| 0 | 180729.497254 | 20 | 20 | none |
| 10 | 287766.862393 | 73.773345 | 445.494969 | none |
| 12.5 | 309883.150731 | 112.127545 | 532.558219 | none |
| 25 | 239293.990050 | 342.909489 | 841.476494 | 26.573402 |
| 49.5 | 86575.662182 | 640.090111 | 835.562629 | 20.740842 |
| 62.5 | 63892.186167 | 707.714014 | 833.008175 | 16.632756 |
| 70 | 57468.088289 | 729.151204 | 833.425855 | 13.788017 |

The power maximum is 631867.793981 W at 19 s. The maximum saved P2 nodal
temperature over the entire history is 1075.426851 C at 36 s, r=29.568182 mm,
z=424.575 mm. The global maximum at 70 s is 958.026788 C. These are distinct
from the reference midplane probes and have no supplied local reference.

| Whole-run metric | Observed value |
|---|---:|
| Full billet mass | 22.1953520976 kg |
| Lagged-source induced energy | 12686658.9999077 J |
| Net outward boundary energy | 752486.7386272 J |
| Discrete BE storage | 11933879.6871877 J |
| Physical cp-integrated enthalpy rise | 11890322.7246110 J |
| Relative integrated discrete energy defect | 2.3061556e-5 |
| Relative physical enthalpy defect | 0.0034563502 |
| Maximum single-step discrete balance defect | 9.0567999e-5 |
| Maximum EM row backward residual | 9.9987639e-7 |
| Maximum heat row backward residual | 9.9412390e-9 |
| Maximum parent-cell power-transfer defect | 2.9104779e-16 |
| Maximum conforming trace jump L2 | 1.6167032e-19 |

The finite-element endpoint/cellwise cp discretization is preserved; its
discrete storage need not equal the physical cp primitive. Both defects are
reported without changing the equations or compensating the source afterwards.
The source convention is RMS and full-billet power includes the symmetry factor
two. Energy is reconstructed from preceding-state power times the actual dt.

Artifact validation rebuilt the deterministic mesh/fingerprint and checked
the 171x53613 thermal history, finite complex final field, ten NPZ CRCs
(including one recovery backup), seven 601-point profiles and twenty PNG/PDF
files. The source-to-preceding-power difference is at most 4.50e-11 relative,
including the retained thermal r+1e-12 regularization. Evidence is saved locally
in `results/wp7-team36-70s/artifact_validation.json` and `assessment.json`.
Generated outputs and scratch/cache files remain Git-ignored.

The elapsed counter is 11431.47 s (about 3 h 10 min), including accumulated
resume phases; it is not the total development campaign or a controlled timing
comparison. Median recorded EM/heat times are 35.64/7.26 s. EM iterations
min/median/max are 21/26/67, with 5617 assemblies over accepted-state records.
LU/Krylov counters cover only the final process since resume: EM 965/76278,
heat 2/16991. A working-set snapshot near 31 s was about 698 MB; no whole-run
peak-memory measurement is claimed.

### Quantitative reference findings and remaining limitations

Reference Fig. 6 visually suggests about 350 kW for C=20 and 300 kW for C=100;
the computed C=20 maximum is about 81% above the 350 kW estimate. The falling
power trend agrees. At 62.5 s, reference Fig. 7 suggests about 717 C on axis,
823–825 C at the surface and a 770 C crossing near 16 mm; the computed values
are 707.714 C, 833.008 C and 16.633 mm. These are raster estimates, not exact
regression targets. The computed axial permeability is 335.46 versus roughly
550–560 in the figure, and local permeability ripples remain visible.

The unchanged legacy 700 C resistivity gives sigma=0.1053 MS/m and conflicts
with the paper's smooth plotted conductivity trend. The paper has no resistivity
table. Its role in the power discrepancy is a hypothesis; no modified-data
control run was executed. Low-field material interpolation and the
paper's alternative B–H parameterization also require separate assessment.
The paper's 2.48e7 J is retained without assigning it an unsupported 70 s horizon.
No full-run temporal/thermal spatial convergence, pointwise permeability
convergence or off-midplane hotspot validation is claimed. Adaptive remeshing
and the next work package remain unstarted.

## WP7 follow-up: halo, rectangular cells and article material observations

Source checkpoint `0dfe84b` preserves the accepted run. The legacy defaults and
old checkpoint interpretation remain tested. New choices are explicit in
parameters and restart metadata: material_model, property_source, mesh_sizing,
mesh_cell_type, growth rate and Model B alpha. The example now selects
paper-a/paper/quad/graded; the package API retains legacy defaults.

Three sizing issues were addressed in the opt-in path: a 10 m far target,
the CharacteristicLengthMin alias's 10 mm global floor, and the absence of an
explicit constant material-interior field. New Restrict interiors and exterior
h=min(h_far,h_edge+growth*d) use an actual 15 mm far cap and growth=0.3. Exterior
structured edge means use reconciled node counts; interior structured edges
do not radiate unnecessary air refinement. No clipping of measured errors or
reference-data replacement was used.

### Complete-resolution air geometry quality

| Case | EM cells / DOFs | Min angle [degrees] | Max vertex valence | Max adjacent sqrt(area) ratio |
|---|---:|---:|---:|---:|
| Accepted legacy triangles | 27294 / 54843 | 0.185399 | 77 | 31.30298 |
| Graded triangles | 34479 / 69286 | 18.07630 | 9 | 1.833158 |
| Graded quads | 17455 / 70151 | 24.73446 | 7 | 3.863724 |

Billet quad angles are 90 degrees and corner scaled Jacobians are one. Core/
skin aspect ratios are about 20/120; rectangles do not remove anisotropy.
All measured cells were convex/nondegenerate. A thin-layer analytical Poisson
problem, u=exp(-x/0.0002)*cos(2*pi*y/0.05), used matching 11x10 grids and three
successive uniform refinements. Relative P2 triangle L2 errors are
0.0044136664, 0.0009344246, 0.0001802178, 0.0000249735; Q2 errors are
0.0014630738, 0.0001797236, 0.0000223372, 0.00000278933.
Finest relative H1 errors are 0.0003008960 versus 0.0000307430. Coarse reduced
2-norm condition numbers are 385.2984 and 908.5339. This establishes convergence
on that stretched-grid case and a Q2 accuracy advantage there, without claiming
universal conditioning improvement. The first two-grid triangle ratio failed;
finer grids met the same successive-grid requirement without lowering it.

### Article constitutive alternatives and source accuracy

All new laws live in `benchmarks/team36_model.py`, outside generic physics.
Article A uses literal Eqs. (1)--(3), mu_initial=600, Bs=2.05 T, a=0.5,
Tc=770 C, C=20/100 C; B uses Eq. (4), alpha=6/16 and a nonmagnetic branch
above Tc. Forward/inverse agreement is checked to 2e-13 relative, including
independent Brent roots. A/C20 low-H mu_r is 601 at 20 C and 558.609272 at
717 C; B/alpha6 approaches 600 at 20 C. Legacy low-H behavior is 351.

The new k/cp/sigma curves are independently digitized Fig. 2 data with stored
pixel calibration and source SHA256. They are approximate, not exact tables.
Two-pixel reading scales are roughly 6 C, 9 J/kg/K, 0.16 W/m/K and 0.037 MS/m,
plus interpolation/source uncertainty. No implicit extrapolation beyond
0--1200 C is allowed. The unchanged legacy sigma at 700 C is 105263.1579 S/m;
the digitized graph gives 990740.7407 S/m. The original 9.50e-6 ohm m entry
and all legacy arrays remain unchanged.

### Independent frozen-temperature controls (medium diagnostic grids)

| Case | P at cold [W] | P on saved 19 s T [W] | P on saved 62.5 s T [W] |
|---|---:|---:|---:|
| Legacy | 190908.8615 | 633270.6024 | 65011.7327 |
| Halo only | 191251.2209 | 635193.4286 | 65329.0004 |
| Halo and Q2 | 198544.1100 | 636107.1538 | 65047.7924 |
| Article A magnetism, legacy transport | 203674.9696 | 659034.0373 | 64868.6707 |
| Article A and graph transport | 203776.8554 | 353372.5569 | 63620.2157 |
| Article B/alpha6 and graph transport | 202412.3734 | 248971.4729 | 61940.7357 |

The last three cases have identical quad coordinates/connectivity and thermal
vectors, checked independently. The sigma-only power change is +0.0500%,
-46.3802%, -1.92459% at the three states. This is an instantaneous constitutive
effect on prescribed temperatures, not a prediction of a new thermal history.
All eighteen solves met residual <=1e-6. For 19 s the exact saved T was used;
A from 25 s served as an initial guess only. These medium cold grids are
underresolved relative to the complete model; their absolute powers do not
replace full-resolution baselines.

### Complete-resolution article A/Q2 coupling through 0.2 s

The actual 70151-DOF setup completed both EM states and one BE heat step.
Initial/final powers are 185820.21924 / 191298.41850 W; final midplane
axis/surface temperatures are 20.0000024 / 48.4440951 C. Energy is
37164.04385 J. Maximum EM/heat residuals are 7.60402e-7 / 2.92592e-9,
parent-cell transfer error 1.97780e-15 and discrete step balance defect
1.71719e-5. Elapsed counter 321.75 s, initial EM 48 iterations/255.7 s,
next EM 22 iterations/about 40 s; observed working set approximately
1.1--1.24 GB. Timings include parallel load. The 9.7% medium/full cold power
difference is explicitly retained as a resolution limitation.

Source reports are under ignored `results/wp7-review/`: mesh_quality.json,
material_checks.json, three frozen_comparison.json files, full short-run
diagnostics and controlled_interventions.json (source hash and bit-identical
control checks). Figures include mesh, material and frozen-profile comparisons.
The original 70 s dataset was not overwritten or relabeled. Full new temporal/
thermal refinement and harmonic energy-equivalent BH transformation are not
claimed. Final tests and per-file evidence are in `wp7-mesh-material-report.hu.md`.

## Fresh article-data adaptive TEAM36 A, complete 0--80 s (2026-10-21)

The requested run completed from uniform 20 C with paper Model A (C=20),
paper transport data, conforming adaptive Q2 and cold/Curie/hot radial targets
0.2/0.1/1 mm. Time steps: 0.2 s through 1 s, then 0.5 s through 80 s;
12.5/25/49.5/62.5 s are exact accepted states. There are 164 states and
127 remeshes. This is a new self-consistent article-data thermal prehistory,
distinct from the previous frozen legacy-temperature refinement study.

Peak power: 373271.98994 W at 17.5 s. Final full-billet power: 53738.77613 W;
midplane axis/surface temperatures: 741.45228145 / 822.22238810 C. Full-billet
induced energy: 12788804.14721 J; boundary outflow: 813462.08579 J;
discrete BE storage: 11974704.08470 J; physical enthalpy rise: 11908901.24765 J.
Relative integrated discrete/physical energy defects: 4.98856e-5 / 5.19523e-3.
Full mass: 22.19535210 kg. P and E both include the axial factor two.

Maximum EM/heat residuals: 9.99985e-7 / 9.99302e-9, below their 1e-6/1e-8
limits. Maximum source-transfer error: 2.82635e-15; shared-DOF jump norm:
3.20276e-21. Maximum remap enthalpy error: 1.14466e-11; overlay/native
quadrature discrepancy: 1.00080e-7. Final EM/thermal DOFs: 51587 / 36905.

During recovery, the global-only recycled linear solve check was shown to
miss unresolved weak rows. Global plus row-scaled checks now require fresh
LU when needed, at the unchanged 1e-12 linear tolerance. Real/complex failing
counterexamples and the existing baselines pass: final full suite **388 tests
in 187.43 s**, warnings treated as errors. No material or weak-form change.

Limits: reference agreement is partial. At 62.5 s, Taxis/Tsurface are
695.42536 / 814.94091 C, with the 770 C crossing at 18.12363 mm. The article
raster suggests about 717 / 823--825 C and 16 mm. Early 12.5/25 s raw mu_r
profiles still ripple. This single time grid does not establish temporal or
spatial independence. The Table 3 energy (24.8 MJ) and visually integrated
Fig. 6(a) area (about 13 MJ over 0--80 s) have an unresolved source
normalization/integration-interval discrepancy; no reference value was altered.

Artifacts: ignored `results/team36-a-adaptive1-80s-dt0p5/`; 60 verified
PNG/PDF plots and 7 actual mapped mesh exports. Details, performance and
per-file reporting: `team36-full-validation-results.hu.md`.


## WP9 sparse Newton validation (2026-10-21)

Historical references above remain unchanged. Full regression: **516 passed
in 187.62 s**, warnings as errors, zero failures/skips. Coverage adds native
P1/P2/Q1/Q2 tangents, both metrics, complex/circuit blocks, BE/radiation,
electric constraints, penetration bands and short adaptive Newton restart.
The original TEAM36 material-table hash remains unchanged.

Frozen large-mesh checks start from 90% of the accepted A field. These are
warm-start solver comparisons, not cold-start timing or mesh independence:

| Time (s) | EM DOFs | Iterations | Row residual | Relative field L2 | Power (W) | Solve (s) |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 30489 | 4 | 5.44961e-7 | 4.00805e-8 | 185351.9658 | 11.62 |
| 3 | 31375 | 4 | 6.76250e-7 | 7.30934e-8 | 227691.2792 | 11.56 |
| 62.5 | 44421 | 5 | 1.44490e-9 | 6.50034e-8 | 64805.3599 | 21.18 |

All use sparse element tangents without Picard fallback. Jacobian nonzeros:
1,553,728 / 1,589,744 / 2,374,880. Relative power differences from accepted
states are below 1.30e-7. The new penetration-mode run includes the requested
extra hot-side delta allowance and is a separate spatial experiment.
Full-run status and limitations: `wp9-report.hu.md`.


### WP9 integration follow-up

Final source checkpoint d570849: **520 passed in 181.34 s**, warnings as errors,
zero failures/skips. Additional regressions cover current conductivity after
post-EM relabeling, stretched native facet initialization without volume inverse,
validated uniform-cold magnetic seeding and both-physics CLI routing. The first
full-size launch failed at facet initialization before accepting a state; it
is preserved separately and is not a numerical reference. The corrected v2
run starts with uniform 20 C and only uses old t=0 A as a Newton initial guess.
It rebuilds the penetration mesh and re-solves EM. See wp9-report.hu.md.


### WP9 final monitor checkpoint

Final density retention and exact piecewise-constant monitor integration:
**526 passed in 168.65 s**, warnings as errors, zero failures/skips. A copied
full-size 6.5 s checkpoint advances through the previously failing 7 s state
with EM residual 7.28835e-11 and heat residual 6.25691e-9. The 80 s reference
is restarted from uniform T0 with the final monitor to preserve reproducible
adaptive history. Earlier attempts remain separate, not complete baselines.


## Field-independent envelope validation

The local-penetration v3 attempt stopped after 13.5 s, at its mesh-loop budget;
its full 80 s duration is unknown. New explicit penetration-envelope mode:
**534 passed in 228.11 s**, warnings as errors, no failures/skips. The previous
533-case full run passed in 213.22 s before the main CLI regression was added.
The original numerical references and table hashes remain unchanged.
At 2000 Hz the existing material skin-depth estimate is bounded by 12.915466 mm
using mu>=mu0 and sigma>=759259.25926 S/m over the supported paper range.
Full-size copied-checkpoint 14 s probe: EM residual 5.83301e-7, heat residual
6.28467e-16, P=339079.9653 W. Frozen Curie continuation 62.5..63 s:
EM residual 1.97450e-8, heat residual 1.06766e-9, P(63)=64030.0658 W,
heat balance relative=3.40438e-6. This is not a fresh 80 s prehistory. See
penetration-envelope-report.hu.md for run status and per-file changes.
