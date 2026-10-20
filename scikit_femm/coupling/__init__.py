"""Circuit ports and multiphysics coupling contracts."""

from .circuits import *

_MORTAR_EXPORTS = {
    "DirichletData", "MortarCoupling", "MortarDiagnostics", "MortarSolution",
    "MortarSystem", "build_mortar_coupling",
}


def __getattr__(name):
    # Keep circuit-only imports independent of the mesh facade's import path.
    if name in _MORTAR_EXPORTS:
        from importlib import import_module
        value = getattr(import_module(".mortar", __name__), name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
