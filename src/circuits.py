from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Callable, Iterable, Optional, Sequence

import numpy as np


class SourceKind(Enum):
    """Type of ideal source connected to a field conductor port."""

    CURRENT = "current"
    VOLTAGE = "voltage"


RuntimeValue = Any


def evaluate_runtime_value(
    value: RuntimeValue,
    *,
    step_index: int = 0,
    step_value: float = 0.0,
    fields: Optional[dict[str, Any]] = None,
    default: complex = 0.0,
):
    """
    Evaluate a scalar runtime value in a domain-independent way.

    Accepted values:
        - scalar real/complex
        - callable(step_value), callable(step_value, fields), or callable(fields)
        - 1D list/tuple/ndarray indexed by step_index
        - dict keyed by step_index or step_value

    This intentionally mirrors the solver's material runtime input handling,
    but keeps circuit inputs independent from magnetic material classes.
    """
    if value is None:
        return default

    if fields is None:
        fields = {}

    if callable(value):
        for args in ((step_value, fields), (step_value,), (fields,)):
            try:
                return value(*args)
            except TypeError:
                continue
        return value()

    if isinstance(value, np.ndarray):
        if value.ndim == 0:
            return value.item()
        return value[step_index]

    if isinstance(value, (list, tuple)):
        return value[step_index]

    if isinstance(value, dict):
        if step_index in value:
            return value[step_index]
        if step_value in value:
            return value[step_value]
        raise KeyError(
            f"Runtime circuit value has no key for step_index={step_index} "
            f"or step_value={step_value}."
        )

    return value


@dataclass(kw_only=True)
class CircuitSource:
    """
    Domain-independent ideal source.

    The source value may be a constant, an array/list/dict over solver steps,
    or a callable. In time domain the callable receives physical time as
    step_value. In sweep/frequency workflows it receives the solver step value.
    """

    name: str
    value: RuntimeValue = 0.0
    kind: SourceKind | str = SourceKind.CURRENT
    enabled: bool = True

    def __post_init__(self):
        if isinstance(self.kind, str):
            self.kind = SourceKind(self.kind)

    def value_at(self, *, step_index: int = 0, step_value: float = 0.0, fields=None):
        if not self.enabled:
            return 0.0
        return evaluate_runtime_value(
            self.value,
            step_index=step_index,
            step_value=step_value,
            fields=fields,
            default=0.0,
        )

    @property
    def is_current_source(self) -> bool:
        return self.enabled and self.kind == SourceKind.CURRENT

    @property
    def is_voltage_source(self) -> bool:
        return self.enabled and self.kind == SourceKind.VOLTAGE


@dataclass(kw_only=True)
class CurrentSource(CircuitSource):
    kind: SourceKind | str = SourceKind.CURRENT


@dataclass(kw_only=True)
class VoltageSource(CircuitSource):
    kind: SourceKind | str = SourceKind.VOLTAGE


@dataclass(kw_only=True)
class FieldCircuit:
    """
    Field-side one-port connected to one or more material regions.

    This is not yet a full external circuit network. It is the stable coupling
    boundary between the FEM magnetic problem and future MNA elements.

    Solid conductor convention:
        J_total = J - sigma*dA/dt - sigma*gradV       (time domain)
        J_total = J - j*omega*sigma*A - sigma*gradV  (frequency domain)

    For a voltage source, the known terminal voltage is converted to gradV by
        gradV = -orientation * V / length
    so a positive voltage produces positive current for the default orientation.

    For a current source, gradV is promoted to one unknown and the terminal
    current equation is appended to the FE system.
    """

    name: str
    materials: list[str] = field(default_factory=list)
    source: CircuitSource = field(default_factory=lambda: CurrentSource(name="I", value=0.0))
    length: float = 1.0
    orientation: float = 1.0
    conductor_model: str = "solid"
    enabled: bool = True

    def __post_init__(self):
        self.materials = list(self.materials)
        if self.length <= 0.0:
            raise ValueError("FieldCircuit.length must be positive.")
        if self.conductor_model != "solid":
            raise NotImplementedError(
                "Only solid FieldCircuit conductors are implemented now. "
                "Stranded conductors should be added as a separate model."
            )

    @property
    def is_current_driven(self) -> bool:
        return self.enabled and self.source.is_current_source

    @property
    def is_voltage_driven(self) -> bool:
        return self.enabled and self.source.is_voltage_source

    def source_value(self, *, step_index: int = 0, step_value: float = 0.0, fields=None):
        return self.source.value_at(
            step_index=step_index,
            step_value=step_value,
            fields=fields,
        )

    def imposed_gradV(self, *, step_index: int = 0, step_value: float = 0.0, fields=None):
        if not self.is_voltage_driven:
            return None
        voltage = self.source_value(
            step_index=step_index,
            step_value=step_value,
            fields=fields,
        )
        return -float(self.orientation) * voltage / float(self.length)


@dataclass
class CircuitNetwork:
    """
    Lightweight container for future external circuits.

    It deliberately does not assemble full MNA yet. It stores field ports and
    independent sources using the same objects that the magnetic problem can
    already consume directly. Later R, L, coupled-L, switch, star/delta, and
    inverter topology assembly can be built around this container without
    changing the FieldCircuit port contract.
    """

    field_circuits: dict[str, FieldCircuit] = field(default_factory=dict)
    sources: dict[str, CircuitSource] = field(default_factory=dict)

    def add_source(self, source: CircuitSource):
        self.sources[source.name] = source
        return source

    def add_current_source(self, name: str, value: RuntimeValue = 0.0):
        return self.add_source(CurrentSource(name=name, value=value))

    def add_voltage_source(self, name: str, value: RuntimeValue = 0.0):
        return self.add_source(VoltageSource(name=name, value=value))

    def add_field_circuit(self, circuit: FieldCircuit):
        self.field_circuits[circuit.name] = circuit
        self.sources[circuit.source.name] = circuit.source
        return circuit

    def __iter__(self):
        return iter(self.field_circuits.values())
