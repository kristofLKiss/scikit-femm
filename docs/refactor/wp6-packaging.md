# WP6 — validated extraction, legacy retirement and packaging

## Scope and audit decision before implementation

WP5 and stationary/harmonic/transient WP4 are implemented. The entire suite
passes 263 tests before the final RC example regression. WP6 reorganizes
validated implementations without changing magnetic/thermal material tables,
forms, metrics or interpolation rules. WP7 remains unstarted.

1. Split magnetic and thermal materials, boundary laws and weak forms out of
   their problem modules; use explicit physics facade exports and migrate all
   internal/example/test consumers. Keep constructor names and public physics
   facade imports. No duplicate implementation is retained.
2. Extract TEAM36 data/material functions into an importable benchmark module
   and existing mesh-to-mesh transfer helpers into coupling. Keep the benchmark
   scenario/geometry/time loop in its example for the later WP7 rewrite.
   The existing optional nearest-element fallback is preserved and documented
   as nonconservative sampling; it is not an interface coupling formulation.
3. Retire `legacy/heat_alternative.py`, `legacy/visu_alternative.py` and
   `examples/magnetics/legacy_notes.py`. Repository-wide import searches show
   no supported callers; the first two are unpublished alternative copies,
   the third is comments only. Public supported consumers use the validated
   thermal/visualization/geometry facades. Explicit migration decision: those
   internal alternate module paths are retired; implementations remain
   recoverable from Git (including the complete original checkpoint fd54099).
   No external use is assumed impossible; this is the documented retirement
   of unadvertised duplicate modules under the user's WP6 authorization.
4. Remove stale commented implementation blocks and unused imports after AST
   and consumer inspection. Replace deprecated FE `.value` access by ndarray
   access, preserving values. Remove obsolete example monkeypatch support now
   provided by HeatProblem. Do not remove supported historical examples merely
   because another example exists.
5. Validate installation from a built wheel, dependency versions/imports,
   public API, examples, full regressions and absence of temp/cache artifacts.
   Add a reproducible CI workflow. Do not vendor runtime dependency sources.

## Physical limits retained deliberately

The legacy anisotropic Aphi curl and general circuit measure conventions are
not corrected as an accidental consequence of file movement. The thermal
convection/radiation subclass also has historical routing/runtime conventions;
its live equations are moved unchanged rather than silently replaced during
cleanup. Tests characterize these existing conventions. A later physical
revision must have its own reference validation and migration decision.

## Acceptance and publication

Maintain dedicated branch/local checkpoints; build and test before final commit
and push. The owner explicitly authorized pushing after WP6 and a green full
suite, superseding previous work packages' no-push restriction. Push only the
dedicated branch, never force/update the default branch. Explicitly stage
requested files; exclude dependency SDKs, caches, generated meshes, wheel/build
outputs and the owner's preexisting untracked TEAM36 Markdown/figures folder.
Inspect all outgoing tree objects for historical temp artifacts before push.

Final per-file classifications, migration/tests and performance notes follow
implementation. No dependency reference repository is modified.

## Implemented architecture and retirement evidence

Canonical Material/AutoMeshOption live in `materials/base.py`; `core` reexports
the identical classes, avoiding duplicate state/type identity. Physics-specific
materials, boundaries and forms have separate modules, with explicit public
facades. All supported repository callers use those facades. Obsolete accidental
exports from problem modules (NumPy, scikit-fem internals and material classes
unneeded by assembly) are no longer a supported import contract.

`benchmarks/team36.py` contains the unchanged tables and temperature/skin-depth
helpers. `coupling/transfer.py` contains the existing nodal/P0 volume sampling,
selection/localization and volume measures. The scenario retains its geometry,
heat-source calculation, power correction and staggered time loop. Its no-op
monkeypatch fallback is removed because HeatProblem already accepts u_iter.
No WP7 structured Curie-region rewrite or full benchmark run was performed.

The mesh size helper now delegates to the existing material-policy backend,
removing a second obsolete mesh-field implementation. Nested assembly functions
after its unconditional return were unreachable and referenced undefined
NuModel/Basis/np; they were removed. Geometry's first append_node definition was
identical to and overridden by the second; exactly one implementation remains.
DXF now lazily imports its optional dependency with an actionable installation
error. Adapter and missing-dependency behavior are tested; real ezdxf parsing
was not executed in this environment (no optional parser was installed).

### Preservation checks

* All 55 extracted magnetic/thermal material, boundary and weak-form definitions
  match the pre-extraction AST after normalizing deprecated FE `.value` access.
  SHA-256: `7e92843dad3f89cd7bbbedc1110bf75b9705fcb674f6483ad51374757272871f`.
* All original TEAM36 arrays match element by element. Name-ordered little-endian
  float64 SHA-256: `df453cb0b4537698a3a49876e81454592724a0af6814810b9cc1302837ebd680`.
  The 700 °C resistivity entry remains 9.50e-6 ohm m, and benchmark energy remains
  2.48e7 J.
* WP5's residual-converged reduced TEAM36 reference is now also frozen before
  extraction: 14.4536888779 K and 120842771.9780 W/m³, relative tolerance 1e-7.
  The tolerance refinement check and all original unaffected regressions remain.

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

Timings are small-case wall times, not controlled performance comparisons.
The full suite now exercises three solver methods, extra physical patches and
three TEAM36 tolerance runs; its total cannot be compared as solver throughput
to the original shorter suite. No large-mesh memory benchmark is claimed.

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

The source archive builds successfully and was inspected (143 entries before
the final generated ledgers; final inspection includes those ledgers). It
contains the immutable TEAM36 PDF and no temporary/cache/legacy files. The
setuptools exclude-pattern messages mean there were no matching forbidden
files to remove; they are build notices, not pytest warnings.

For precision about retained thermal risk: the historical
HeatConvectionRadiationModel subclass selects its geometry using problem_type,
whereas HeatProblem supplies geomtype. Its live axisymmetric routing therefore
requires a separate physical review. Its runtime-parameter conventions also
remain historical. Moving the definitions does not silently correct this
because doing so would change the accepted physical/numerical baseline. The
AST preservation test records this explicitly; it does not claim that every
legacy physical convention is correct.
