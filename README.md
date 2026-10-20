# scikit-femm

A FEMM-inspired Python 2D finite-element magnetics and thermal solver using
Gmsh and scikit-fem. The current package contains migrated magnetic, thermal,
circuit, postprocessing and visualization workflows, plus the existing TEAM36
weakly coupled example.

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
Frequency/time electroquasistatic conduction/displacement is a separate WP4
milestone. See [equations, API and limits](docs/refactor/wp4-electrostatics.md).

Numerical limitations and unvalidated cases remain in the baseline record.
Original source is recoverable in local Git history at `fd54099`; no push was made.
