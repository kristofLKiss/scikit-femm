# WP0/WP0.5 baseline and reproducibility record

## Environment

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
