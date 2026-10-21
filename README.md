# scikit-femm

A FEMM-inspired Python 2D finite-element multiphysics solver using
Gmsh and scikit-fem. The current package contains migrated magnetic, thermal,
circuit, postprocessing and visualization workflows, plus the existing TEAM36
weakly coupled example. Stationary electrostatics and harmonic/transient electric
quasistatics (EQS) are supported with analytical charge and power validations.

## Install and run

Python 3.10 or newer is required. On Windows, use a 64-bit Python interpreter
and install the Gmsh 4.14.1 API with its matching native SDK in the same
PowerShell session:

```powershell
scripts\setup-gmsh.ps1 -PythonPath (Get-Command python).Source
python -m pip install -e ".[test]"
python -m pytest -q
```

The setup script installs the official Gmsh 4.14.1 Windows SDK under
`%LOCALAPPDATA%\scikit-femm\gmsh\4.14.1` and adds its `lib` directory to the
current PowerShell session's `PATH` and `PYTHONPATH`. Use that shell to install
the package, run tests, and execute examples. On systems where the PyPI Gmsh
wheel already provides its matching native library, the SDK step can be
skipped. Do not combine the Gmsh 5.0 API in the sibling reference repository
with the 4.14 native DLL.

Run an example from the repository root, for example:

```powershell
python examples\magnetics\solenoid\solenoid_circuit_compare.py
```

## Package map

The import package is `scikit_femm` (distribution name `scikit-femm`). Core
modules are under `core`, `geometry`, `mesh`, `physics`, `coupling`, `solvers`,
`post`, and `visualization`. See [the migrated architecture](docs/refactor/architecture.md),
[the baseline record](docs/refactor/baseline.md), and [the source audit](docs/refactor/audit.md).

The accepted migration and WP1/WP2/WP3 features are recorded in the roadmap.
The WP4 stationary electrostatic milestone adds real scalar-potential problems
with material-owned mesh policies, isotropic/anisotropic/external-parameter
permittivity, volume charge, fixed-potential/normal-D/Robin boundaries and
charge-driven floating conductors. Postprocessing provides V, E, D, energy,
electrode charge and capacitance matrices. Run the SI-unit examples with:

```powershell
python -m examples.electrostatic.capacitor
```

Construct the problem/materials from `scikit_femm.physics.electrostatic`, then
call `result = problem.solve()` and
`ElectrostaticPostprocessor(result)` from `scikit_femm.post`. Use this stationary
solve API; the legacy time/frequency `Solver` is not the electrostatic driver.
Frequency/time conduction and displacement use the separate `EQSProblem`:

```powershell
python -m examples.electrostatic.eqs_rc
```

Use `EQSMaterial` with `LinearEQSModel` (passive scalar/tensor epsilon and sigma)
or `DebyeEQSModel` (frequency dispersion). Call `solve_frequency(omega=...)` for
peak phasors with `exp(+j omega t)`, or `solve_transient(times, initial_solution)`
for real nondispersive backward Euler. `EQSPostprocessor` provides E, D,
conduction/displacement currents, separated losses, charge continuity and power
balance. Transient dispersive polarization requires an additional state law and
is explicitly rejected. See [EQS equations and limits](docs/refactor/wp4-eqs.md).

## Materials and solver

The physics-independent `Material` base class is defined in
`scikit_femm/materials/base.py`, exported by `scikit_femm.materials` and also
available through `scikit_femm.core`. Its physical subclasses are
`physics/magnetic/materials.py`, `physics/thermal/materials.py` and
`physics/electrostatic/materials.py` / `eqs_materials.py`. Each material owns
its optional MeshPolicy; a problem assembles labeled regions using those
materials. Boundary laws and weak forms have separate modules. Prefer public
imports from `scikit_femm.physics.magnetic`, `.thermal` and `.electrostatic`.

`Solver(problem, nonlinear_method='picard'|'newton'|'hybrid', ...)` supports the
existing magnetic/thermal workflows. Every accepted nonlinear step checks the
scaled residual and circuit constraints. Failed steps raise and roll back
history; `i_am_impatient` no longer permits invalid continuation. Fixed
relaxation is honored. `step_reports` records residual, iteration/assembly/solve
counts and elapsed time. Optional Newton uses a problem-supplied reduced
real-block Jacobian or a numerical residual tangent, and rejects history laws
without a validated trial/commit tangent. Numerical tangents cost O(N)
assemblies and are intended for small research cases. See
[WP5 comparisons and limitations](docs/refactor/wp5-solvers.md).

TEAM36 material tables and existing volume transfers are reusable from
`scikit_femm.benchmarks.team36` and `scikit_femm.coupling.transfer`. The original
weak coupling and optional nonconservative sampling fallback are preserved;
they do not replace the conservative mortar interface. Historical examples
remain in `examples/`; retired duplicate implementations remain in Git history.
Optional DXF input requires `pip install ".[dxf]"`.

Numerical limitations and unvalidated cases remain in the baseline record.
Original source is recoverable in Git history at `fd54099`. See the
[WP6 migration and packaging record](docs/refactor/wp6-packaging.md) and the
[Hungarian per-file report](docs/refactor/wp5-wp4-wp6-report.hu.md).

## Structured TEAM36 benchmark (WP7)

The TEAM36 example now defaults to article Model A, digitized article transport,
graded size transitions and a native quadrilateral billet/air/coil mesh:

```powershell
python -m examples.magnetics.TEAM.TEAM36.team36_full_coupled_v3_3 --end .2 --plots
```

Use `--material paper-a|paper-b|legacy`, `--properties paper|legacy`,
`--mesh quad|triangle`, `--sizing graded|legacy`, `--model-c 20`, `--alpha 6`
and `--growth-rate .3` to select alternatives. The example's default output is
`results/wp7-team36-paper-quad`. Its unqualified schedule still extends to 70 s;
the new article setup has so far been validated through 0.2 s at full resolution,
plus independent frozen-state controls. It has not replaced the accepted 70 s
legacy-data result. See the
[Hungarian mesh/material follow-up report](docs/refactor/wp7-mesh-material-report.hu.md).

The reusable package API and the following CLI retain the accepted legacy
defaults for reproducibility:

```powershell
python -m scikit_femm.benchmarks.team36_run --end 70 --output results/wp7-team36-70s --plots
# Resume with the identical mesh, parameters and time grid:
python -m scikit_femm.benchmarks.team36_run --end 70 --output results/wp7-team36-70s --resume --plots
```

The existing `examples/magnetics/TEAM/TEAM36/team36_full_coupled_v3_3.py`
entry point delegates to this CLI with the article/quad defaults above.
`Team36Parameters` and `build_team36` in
`scikit_femm.benchmarks.team36_model` construct the SI model. The default grid
has 171 states: dt=0.2 s through 10 s, then dt=0.5 s through 70 s. Model A,
C=20 degrees Celsius uses RMS phasors and unchanged benchmark material tables.
Material-owned policies create four conforming structured billet regions,
with radial refinement and coarser axial spacing. The mesh stays fixed.
Exact parent-cell identities conserve transferred Joule power.

Restart checkpoints, diagnostics, time-aligned reference profiles and PNG/PDF
counterparts of reference Figs. 1–9 are saved under the ignored `results/`
directory. Model B and C=100 material illustrations are labeled separately
from the single simulated Model A, C=20 transient. See the
[WP7 equations, validation and limitations](docs/refactor/wp7-team36.md).

The original requested 70 s legacy-data run is complete. Its measurements, partial reference
agreement, material-data questions and complete file/test log are recorded in
the [Hungarian WP7 report](docs/refactor/wp7-report.hu.md). The 322-case final
regression suite passed; generated plot/profile data remain local in `results/`.

## Temperature-following TEAM36 mesh (WP8)

The opt-in adaptive runner uses z-dependent radial node rows and three FE region
labels: cold, Curie transition and hot. Every label uses the same selected steel
law. A geometric guard protects the front; the cold exterior skin stays refined.
The native Q2 mesh is conforming and air/coil nodes remain fixed on each seed.

```powershell
python -m examples.magnetics.TEAM.TEAM36.team36_full_coupled_v3_3 --adaptive --end .2 --output results/wp8-short --plots
# Resume requires identical controls and schedule:
python -m examples.magnetics.TEAM.TEAM36.team36_full_coupled_v3_3 --adaptive --end .2 --output results/wp8-short --resume --plots
```

Radial controls: `--cold-dr .0002 --transition-dr .00005 --hot-dr .001` [m],
`--front-guard .0003` [m], `--transition-below 50 --transition-above 30` [C].
They control meshing, not material switches. Nonlinear enthalpy projection
preserves heat on old/new polygon overlaps with the axisymmetric metric.
Complex A is a native FE initial guess for a new harmonic solve. Mesh changes
reset recycled linear factorizations. Checkpoints and each state store their
own actual mapped mesh; `em.msh` is the logical Gmsh seed.

Frozen-state diagnostics distinguish pointwise raw mu, cellwise assembly mu and
one-sided B jumps. Generated plots are unsmoothed. See the
[WP8 design](docs/refactor/wp8-curie-remeshing.md) and
[Hungarian results and per-file report](docs/refactor/wp8-report.hu.md).
