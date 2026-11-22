# WP6 — validated extraction, legacy retirement and packaging

## Scope and audit decision before implementation

## Physical limits retained deliberately

The legacy anisotropic Aphi curl and general circuit measure conventions are
not corrected as an accidental consequence of file movement. The thermal
convection/radiation subclass also has historical routing/runtime conventions;
its live equations are moved unchanged rather than silently replaced during
cleanup. Tests characterize these existing conventions. A later physical
revision must have its own reference validation and migration decision.

## Acceptance and publication

Final per-file classifications, migration/tests and performance notes follow
implementation. No dependency reference repository is modified.

## Implemented architecture and retirement evidence

Canonical Material/AutoMeshOption live in `materials/base.py`; `core` reexports
the identical classes, avoiding duplicate state/type identity. Physics-specific
materials, boundaries and forms have separate modules, with explicit public
facades. All supported repository callers use those facades. Obsolete accidental
exports from problem modules (NumPy, scikit-fem internals and material classes
unneeded by assembly) are no longer a supported import contract.

The mesh size helper now delegates to the existing material-policy backend,
removing a second obsolete mesh-field implementation. Nested assembly functions
after its unconditional return were unreachable and referenced undefined
NuModel/Basis/np; they were removed. Geometry's first append_node definition was
identical to and overridden by the second; exactly one implementation remains.
DXF now lazily imports its optional dependency with an actionable installation
error. Adapter and missing-dependency behavior are tested; real ezdxf parsing
was not executed in this environment (no optional parser was installed).

### Preservation checks

### Executed test/build ledger

| Stage | Executed result |
|---|---|
| Before all new work | 181 passed, 17 warnings, 12.07 s |
| WP5 complete | 220 passed, 451 legacy warnings, 15.10 s |
| WP4 EQS complete before example guard | 263 passed, 451 warnings, 15.11 s |
| Initial WP6 extraction | 264 passed, zero warnings, 15.71 s |
| API/transfer/base/optional-dependency guards | 278 passed, warnings as errors, 15.45 s |
| Expanded suite | 284 passed, warnings as errors, 16.21 s |
| Final zero-measure-axis gauge guard | **285 passed**, warnings as errors, **16.16 s** |
| Separate solver/package target run | 58 passed, warnings as errors, 6.04 s |
| Wheel build | Successful, scikit_femm-0.1.0-py3-none-any.whl |
| Wheel archive inspection | 68 entries; no legacy/cache/SDK/dependency source |
| Installed-wheel solve | Successful from .wp4tmp/install; residual 2.6563e-17 |

Initial wheel build failed because pip attempted to write a sandbox-protected
user cache. Retrying with --no-cache-dir succeeded. No dependency upgrade was
needed. Installed versions: Python 3.12.2, NumPy 2.3.4, SciPy 1.16.2,
scikit-fem 11.0.0, meshio 5.3.5, matching Gmsh API/native 4.14.1.
The GMRES/MINRES adapter preserves older SciPy tol versus rtol signatures;
both keyword paths have automated tests. Native Windows DLL initialization and
finalization were executed. Build outputs/dependencies remain ignored locally.

The Windows CI matrix (Python 3.10/3.12) installs the matching SDK, runs the
full suite with warnings as errors, builds a wheel and checks it after install.
It is added but has not been executed locally as a remote GitHub Actions job.

## Complete source and per-file ledgers

See `wp6-source-inventory.md` for every tracked Python source classification,
purpose, static importers, reachability, destination, risks and validation.
The owner's Hungarian report `wp5-wp4-wp6-report.hu.md` records **every changed,
created and deleted file since the accepted stationary WP4 checkpoint**,
including precise changes, motivation, tests/results and remaining risks.

### Additional package and gauge checks

The zero-measure symmetry-axis Robin law must not falsely anchor an otherwise
pure-Neumann component; the shared potential solver now checks alpha times the
actual boundary measure. The added EQS test verifies explicit-gauge rejection
and a successful zero-field solution with a gauge. The final suite is 285 cases.

For precision about retained thermal risk: the historical
HeatConvectionRadiationModel subclass selects its geometry using problem_type,
whereas HeatProblem supplies geomtype. Its live axisymmetric routing therefore
requires a separate physical review. Its runtime-parameter conventions also
remain historical. Moving the definitions does not silently correct this
because doing so would change the accepted physical/numerical baseline. The
AST preservation test records this explicitly; it does not claim that every
legacy physical convention is correct.
