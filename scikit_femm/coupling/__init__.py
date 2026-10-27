"""Circuit ports and multiphysics coupling contracts."""

from .circuits import (
    SourceKind, CircuitSource, CurrentSource, VoltageSource, FieldCircuit,
    CircuitNetwork, evaluate_runtime_value,
)

_MORTAR_EXPORTS = {
    "DirichletData", "MortarCoupling", "MortarDiagnostics", "MortarSolution",
    "MortarSystem", "build_mortar_coupling",
}

_TRANSFER_EXPORTS = {
    'NodalFieldToSelectedElementCenters', 'ElementwiseP0ToElementCenters',
    'element_centers', 'element_measures', 'triangle_areas',
    'subdomain_elements', 'as_full_element_array', 'localize_element_array',
}

__all__ = ['SourceKind', 'CircuitSource', 'CurrentSource', 'VoltageSource',
           'FieldCircuit', 'CircuitNetwork', 'evaluate_runtime_value'] + sorted(_MORTAR_EXPORTS | _TRANSFER_EXPORTS)


def __getattr__(name):
    # Keep circuit-only imports independent of the mesh facade's import path.
    if name in _MORTAR_EXPORTS or name in _TRANSFER_EXPORTS:
        from importlib import import_module
        module = '.mortar' if name in _MORTAR_EXPORTS else '.transfer'
        value = getattr(import_module(module, __name__), name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
