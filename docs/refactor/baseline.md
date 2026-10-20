# WP0 baseline and reproducibility record

## Environment and checkout

Audit date: 2026-10-20. Git commit at entry: `1e4615d` (`Initial commit`),
branch `main`. Initial tracked files: `LICENSE`, `README.md` only. The source
and examples were untracked before this work. WP0 work is on
`work/wp0-inventory`; the initial untracked implementation remains intact.

The Windows Store `python` alias does not launch and `py -0p` reports no
registered interpreters, but the Python 3.12.2 installation used by `pytest`
is directly runnable at
`C:\Users\krist\AppData\Local\Programs\Python\Python312\python.exe`.
Resolved environment versions: Python 3.12.2, Gmsh Python API metadata 4.14.1,
scikit-fem 11.0.0, SciPy 1.16.2, NumPy 2.3.4, meshio 5.3.5, Matplotlib
3.10.7, pytest 8.1.1, setuptools 69.5.1. Gmsh's 4.14.1 wheel contains the
Python wrapper but not its native DLL; the only reference API source under
`D:\Code\gmsh\api` is 5.0.0 and cannot call the absent 4.14 DLL. Therefore no
Gmsh mesh could be generated. A workspace-local pypdf 6.21.1 install extracted
the 11-page `TEAM36.pdf` (1,217,370 bytes).

## Captured numerical results

No full production solver result is frozen in this record. The initial `pytest`
collection exposed the absent `Project` import mapping; after adding the
setuptools mapping, a local target install built successfully. The starter
suite then exposed and corrected a bad full-vector Dirichlet fixture. The
suite is now executable, and the production planar heat form has an analytical
patch check. Exact solver tolerances, conservation residuals, runtime and peak
memory are still **not measured**. The eight-case
reproducibility matrix and required metrics are listed in `roadmap.md`; do not
use illustrative numbers as a substitute.

## Starter executable suite

Added `tests/test_baseline.py` with three deterministic checks:

1. P1 triangular scikit-fem unit-square Dirichlet patch (`u=x`), checking
   nodal error and energy against 1 with absolute/relative tolerance `1e-12`.
2. Existing circuit runtime source and voltage-gradient convention, plus
   public analysis-domain and length-unit values.
3. The production planar thermal stiffness form and constant thermal model,
   checking the exact linear-field energy `k × depth`.

These tests are intentionally small and in-memory. They do **not** constitute
the eight production solver baselines. `pytest --version` reported 8.1.1. The
distribution built and installed to a local target with
`python.exe -m pip install --no-cache-dir --no-deps --no-build-isolation
--target .wp0site .`. The initial isolated pip build attempted network access
for setuptools, so validation used already installed setuptools 69.5.1 with
build isolation disabled. `pytest -q` from the checkout then reported
**3 passed in 0.40 s**. The suite's local import shim keeps this command
independent of an editable install. A wheel build also succeeded with
`python.exe -m pip wheel --no-cache-dir --no-deps --no-build-isolation
--wheel-dir .wp0dist .` (164,174 bytes). The test suite does not generate a
mesh or touch Gmsh.

## TEAM36 reconciliation

`TEAM36.pdf` by Di Barba et al., *A benchmark problem of induction heating
analysis* (International Journal of Applied Electromagnetics and Mechanics,
53 (2017), S139–S149, DOI 10.3233/JAE-162249), describes a weakly coupled,
axisymmetric harmonic EM and transient thermal benchmark. Its key published
values reconcile with `team36_full_coupled_v3_3.py` as follows:

| Benchmark item | PDF | Example | Reconciliation |
|---|---:|---:|---|
| Billet length / radius | 1000 mm / 30 mm | 100 cm / 3 cm | match |
| Coil length / inner radius | 1000 mm / 48 mm | 100 cm / 4.8 cm | match |
| Each turn axial / radial size | 40 mm / 20 mm | 4 cm / 2 cm | match |
| Coil turns | 20 | `turn_count_half=10` on the modeled half-domain | consistent with axial symmetry if the half model represents mirrored turns |
| Supply | 2 kHz, 3500 A RMS | 2 kHz, 3500 A RMS | match |
| Magnetic temperature model | Model A, recommended `C=20 °C` (Model B `α=6` also recommended) | Model A with `C=20` | match |
| Curie temperature | 770 °C | 770 °C | match |
| Convection | 7 W m⁻² K⁻¹ | 7 W m⁻² K⁻¹ | match |
| Radiation emissivity | 0.8 | 0.8 | match |
| External temperatures | lateral 70 °C; end 25 °C | same | match |
| Induced energy (Table 3) | 2.48×10⁷ J for Model A C=20; 2.42×10⁷ J C=100; 2.42×10⁷ J Model B α=6; 2.45×10⁷ J α=16 | no comparison recorded | not yet validated |

The paper's coil conductor thickness is 3 mm, but the example models each turn
as a solid rectangular impressed-current region, sets copper conductivity to
zero, and omits the 3 mm tube wall. This is a stranded-current simplification;
coil eddy loss and tube-wall geometry are not represented. The example uses a
3 mm billet shell and fixed approximately 0.2 mm shell mesh size rather than a
mesh that follows the moving Curie front. The paper recommends a structured,
time-updated cold/hot mesh (roughly 0.2 mm cold penetration scale and 11 mm
hot scale in its example). The example's default transient is 25 s, while the
paper's illustrated profiles include 62.5 s and the power/temperature plots
extend to roughly 80 s; these are not directly comparable time horizons.

The paper gives magnetic `μ20(H)` values in Table 2, and those pairs are
identical to `TEAM36_H_TABLE` / `TEAM36_MU20_TABLE` in the example. Its `cp`,
thermal conductivity and electrical conductivity are plotted rather than
tabulated in the extracted paper; the example's arrays are digitized/model
input values and cannot be certified as exact paper table values. In
particular, the resistivity list has a sharp isolated value at 700 °C
(`9.50e-6 Ω·m` versus `7.55e-7` at 600 °C and `1.11e-6` at 800 °C); verify
that point against the plotted conductivity before using it as an accepted
benchmark datum. It is preserved as source behavior, not corrected here.

The example's apparent nearest-center transfer and optional rescaling are
implementation assumptions, not explicit paper benchmark prescriptions. No
published numerical run has been reproduced yet.

`team36_full_coupled_v3_3.py` describes a full axisymmetric EM solve on a
billet/inductor/air domain, a billet-only transient thermal solve, and staggered
EM-to-thermal heat transfer. It also declares modeling choices such as a
billet core/shell split, skin-depth mesh sizing, temperature-dependent
properties, nearest-center interpolation and optional power rescaling. Those
are example assumptions and now distinguished above from the paper's stated
geometry, material/magnetic model, excitation and boundary data.

## Gaps and next baseline capture

Run the starter suite against the local package installation and then add
small-mesh builders and reference metrics for each row in `roadmap.md`. Restore
a matching Gmsh 4.14 native library before collecting any Gmsh-backed result.
Measure solver residuals and conservation errors alongside solution values;
record mesh size, element family/order, solver tolerance, wall time and peak
memory for each run. Extract the TEAM36 tables from the PDF and distinguish
published data from modeling assumptions in a reviewed parameter file.
