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
