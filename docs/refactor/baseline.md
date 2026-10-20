# Baseline and reproducibility record through WP2 stationary mortar coupling

## Environment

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
`2.48e7 J` and material properties are untouched. WP3 has not been started.
