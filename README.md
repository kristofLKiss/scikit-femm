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

Generic nodal/P0 sampling helpers are available from
`scikit_femm.coupling.transfer`; conservative applications require an
explicit conservative transfer. Optional DXF input requires
`pip install ".[dxf]"`.

Numerical limitations and unvalidated cases remain in the baseline record.
Original source is recoverable in Git history at `fd54099`. See the
[WP6 migration and packaging record](docs/refactor/wp6-packaging.md) and the
[Hungarian per-file report](docs/refactor/wp5-wp4-wp6-report.hu.md).

## TEAM36 single-file example

The complete induction-heating example is
[`examples/team36/team36.py`](examples/team36/team36.py). It defines the
materials, material-owned mesh policies, geometry, fixed thermal mesh,
moving electromagnetic mesh, conservative handshake and time loop.
The 44 digitized published reference curves are embedded as data.

```powershell
python examples/team36/team36.py
```

The default run covers 300 s and prints temperatures and full-billet power
at every accepted step. It automatically writes PNG/SVG plots, DAT exports
and checkpoints to `results/team36-single-300s`. Options include `--resume`,
`--export-only`, and `--end 0.4 --output results/team36-check` for a short
check. Install the normal project dependencies before running the example.
Earlier scenario modules, experiments and generated measurements have been
removed; future outputs are created only when the example is run.
