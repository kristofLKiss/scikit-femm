"""Generator-independent interface geometry and side metadata.

Only the conforming adapter currently supplies field evaluation. Independent
stationary and moving descriptors carry no implicit coupling equations.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Protocol, runtime_checkable

import numpy as np


class InterfaceError(ValueError):
    """Invalid interface topology, geometry, or field space."""


def _readonly(values, dtype=None):
    result = np.array(values, dtype=dtype, copy=True)
    result.setflags(write=False)
    return result


def _identifiers(values, name):
    values = np.asarray(values)
    if values.ndim != 1 or values.dtype.kind not in "iu" or np.any(values < 0):
        raise InterfaceError(f"{name} must contain non-negative integer local identifiers.")
    return _readonly(values, int)


class InterfaceKind(Enum):
    CONFORMING = "conforming"
    STATIONARY_NONCONFORMING = "stationary_nonconforming"
    MOVING_AIR_GAP = "moving_air_gap"


@runtime_checkable
class TraceGeometry(Protocol):
    """One directed geometric component, in its side's reference frame.

    A later circular trace may use an angular chart. Coincident physical
    positions are not required for the two sides of a finite air-gap band.
    """

    parameter_name: str
    closed: bool

    @property
    def parameter_bounds(self) -> tuple[float, float]: ...

    def position(self, parameter: np.ndarray) -> np.ndarray: ...

    def tangent(self, parameter: np.ndarray) -> np.ndarray: ...

    def line_jacobian(self, parameter: np.ndarray) -> np.ndarray:
        """Return ds/dparameter; tangent returns the directed unit tangent."""
        ...


@dataclass(frozen=True)
class PolylineTrace:
    """Directed mesh-edge chain with arclength parameter in SI meters.

    Closed chains repeat their first vertex at the end. ``orientation`` is
    +1/-1 relative to the original mesh facet's vertex ordering.
    """

    coordinates: np.ndarray
    node_ids: np.ndarray
    facet_ids: np.ndarray
    orientation: np.ndarray
    closed: bool = False
    parameter_name: str = field(default="arclength", init=False)
    _arclength: np.ndarray = field(init=False, repr=False)

    def __post_init__(self):
        coordinates = _readonly(self.coordinates, float)
        nodes = _identifiers(self.node_ids, "node_ids")
        facets = _identifiers(self.facet_ids, "facet_ids")
        orientation = np.asarray(self.orientation)
        if orientation.dtype.kind not in "iu" or not np.all(np.isin(orientation, [-1, 1])):
            raise InterfaceError("Trace directions must be integer +/-1.")
        orientation = _readonly(orientation, int)
        if coordinates.ndim != 2 or coordinates.shape[0] != 2:
            raise InterfaceError("PolylineTrace coordinates must have shape (2, n_vertices).")
        if nodes.ndim != 1 or len(nodes) < 2 or coordinates.shape[1] != len(nodes):
            raise InterfaceError("PolylineTrace requires one coordinate per ordered node.")
        if facets.shape != (len(nodes) - 1,) or orientation.shape != facets.shape:
            raise InterfaceError("PolylineTrace requires one facet and direction per edge.")
        if not np.all(np.isfinite(coordinates)):
            raise InterfaceError("Trace coordinates must be finite.")
        if self.closed != bool(nodes[0] == nodes[-1]):
            raise InterfaceError("Only closed traces must repeat their first node at the end.")
        lengths = np.linalg.norm(np.diff(coordinates, axis=1), axis=0)
        if np.any(lengths <= 0.0):
            raise InterfaceError("A trace cannot contain zero-length edges.")
        for name, value in (("coordinates", coordinates), ("node_ids", nodes),
                            ("facet_ids", facets), ("orientation", orientation)):
            object.__setattr__(self, name, value)
        object.__setattr__(self, "_arclength", _readonly(np.r_[0.0, np.cumsum(lengths)]))

    @property
    def parameter_bounds(self):
        return 0.0, float(self._arclength[-1])

    @property
    def arclength(self):
        return self._arclength

    def _locate(self, parameter):
        parameter = np.asarray(parameter, dtype=float)
        if (not np.all(np.isfinite(parameter)) or np.any(parameter < 0.0)
                or np.any(parameter > self._arclength[-1])):
            raise InterfaceError("Trace parameter is outside its arclength interval.")
        index = np.minimum(np.searchsorted(self._arclength, parameter, side="right") - 1,
                           len(self.facet_ids) - 1)
        return parameter, index

    def position(self, parameter):
        parameter, index = self._locate(parameter)
        fraction = ((parameter - self._arclength[index])
                    / (self._arclength[index + 1] - self._arclength[index]))
        return (self.coordinates[:, index]
                + fraction * (self.coordinates[:, index + 1] - self.coordinates[:, index]))

    def tangent(self, parameter):
        _, index = self._locate(parameter)
        return ((self.coordinates[:, index + 1] - self.coordinates[:, index])
                / (self._arclength[index + 1] - self._arclength[index]))

    def line_jacobian(self, parameter):
        parameter, _ = self._locate(parameter)
        return np.ones(parameter.shape)


@dataclass(frozen=True)
class InterfaceMapping:
    """Chart relation metadata, not a field interpolation/coupling operator.

    Angular offsets are radians; phase permits periodic/antiperiodic or
    complex phase relations. Revision can identify a later motion state.
    """

    parameter_name: str = "arclength"
    offset: float = 0.0
    period: float | None = None
    phase: complex = 1.0
    revision: int = 0

    def __post_init__(self):
        if not self.parameter_name or not np.isfinite(self.offset):
            raise InterfaceError("Mapping requires a chart name and a finite offset.")
        if self.period is not None and (not np.isfinite(self.period) or self.period <= 0.0):
            raise InterfaceError("Mapping period must be positive and finite.")
        if not np.isfinite(self.phase) or abs(abs(self.phase) - 1.0) > 32 * np.finfo(float).eps:
            raise InterfaceError("Periodic mapping phase must have unit modulus.")
        if isinstance(self.revision, bool) or not isinstance(self.revision, int) or self.revision < 0:
            raise InterfaceError("Mapping revision must be a non-negative integer.")


@dataclass(frozen=True)
class InterfaceMetric:
    """Convert line measure to planar depth or axisymmetric surface measure.

    No phasor averaging, constitutive factor or inverse-radius correction is
    included. Apply the metric once; geometry and depth are in meters.
    """

    coordinate_system: str = "planar"
    depth: float = 1.0
    radial_axis: int = 0
    azimuthal_span: float = 2.0 * np.pi

    def __post_init__(self):
        if self.coordinate_system not in {"planar", "axisymmetric"}:
            raise InterfaceError("Interface metric must be planar or axisymmetric.")
        if not np.isfinite(self.depth) or self.depth <= 0.0:
            raise InterfaceError("Planar depth must be positive and finite.")
        if self.radial_axis not in (0, 1):
            raise InterfaceError("radial_axis must be 0 or 1 in a 2D geometry.")
        if not np.isfinite(self.azimuthal_span) or self.azimuthal_span <= 0.0:
            raise InterfaceError("Azimuthal span must be positive and finite.")

    def factor(self, coordinates):
        coordinates = np.asarray(coordinates, dtype=float)
        if coordinates.ndim < 1 or coordinates.shape[0] != 2 or not np.all(np.isfinite(coordinates)):
            raise InterfaceError("Metric coordinates must be finite with first dimension 2.")
        if self.coordinate_system == "planar":
            return np.full(coordinates.shape[1:], self.depth)
        radius = coordinates[self.radial_axis]
        if np.any(radius < 0.0):
            raise InterfaceError("Axisymmetric interface has negative radius.")
        return self.azimuthal_span * radius


@dataclass(frozen=True)
class InterfaceSide:
    """One domain's trace identifiers, local to its mesh and FE space."""

    side_id: str
    domain_id: str
    mesh_id: str
    frame_id: str
    facet_ids: np.ndarray
    element_ids: np.ndarray
    node_ids: np.ndarray
    dof_ids: np.ndarray
    traces: tuple[TraceGeometry, ...]
    element_name: str
    trace_degree: int

    def __post_init__(self):
        if not all((self.side_id, self.domain_id, self.mesh_id, self.frame_id, self.element_name)):
            raise InterfaceError("Side, domain, mesh, frame and element IDs must be nonempty.")
        for name in ("facet_ids", "element_ids", "node_ids", "dof_ids"):
            values = _identifiers(getattr(self, name), name)
            if len(values) == 0:
                raise InterfaceError(f"{name} cannot be empty.")
            object.__setattr__(self, name, values)
        if len(self.facet_ids) != len(self.element_ids):
            raise InterfaceError("Each side facet must identify its adjacent domain element.")
        if not self.traces or not all(isinstance(trace, TraceGeometry) for trace in self.traces):
            raise InterfaceError("Each interface side requires geometric trace components.")
        if (isinstance(self.trace_degree, bool) or not isinstance(self.trace_degree, int)
                or self.trace_degree < 1):
            raise InterfaceError("Trace degree must be a positive integer.")
        object.__setattr__(self, "traces", tuple(self.traces))


@dataclass(frozen=True)
class MeshInterface:
    """Two-sided interface descriptor, independent of any mesh generator.

    Shared DOFs need no additional variational coupling. The independent
    stationary and moving kinds describe geometry only until a separate
    coupling implementation is explicitly selected and validated.
    """

    interface_id: str
    kind: InterfaceKind
    sides: tuple[InterfaceSide, InterfaceSide]
    metric: InterfaceMetric = field(default_factory=InterfaceMetric)
    mapping: InterfaceMapping = field(default_factory=InterfaceMapping)

    def __post_init__(self):
        if not self.interface_id or not isinstance(self.kind, InterfaceKind):
            raise InterfaceError("An interface requires a name and an InterfaceKind.")
        if len(self.sides) != 2 or self.sides[0].side_id == self.sides[1].side_id:
            raise InterfaceError("An interface requires exactly two distinct side IDs.")
        if self.kind is InterfaceKind.CONFORMING:
            first, second = self.sides
            if first.mesh_id != second.mesh_id or first.frame_id != second.frame_id:
                raise InterfaceError("Conforming sides must share the same mesh and frame.")
            if first.domain_id == second.domain_id:
                raise InterfaceError("Conforming sides must identify distinct adjacent domains.")
            if np.any(first.element_ids == second.element_ids):
                raise InterfaceError("An interior interface must have two distinct adjacent elements.")
            if first.element_name != second.element_name or first.trace_degree != second.trace_degree:
                raise InterfaceError("Shared DOFs require the same trace element on both sides.")
            for name in ("facet_ids", "node_ids", "dof_ids"):
                if not np.array_equal(getattr(first, name), getattr(second, name)):
                    raise InterfaceError(f"Conforming sides must share {name}.")
            if self.mapping != InterfaceMapping():
                raise InterfaceError("Shared-DOF interfaces require the identity mapping.")
        object.__setattr__(self, "sides", tuple(self.sides))

    @property
    def requires_coupling(self):
        return self.kind is not InterfaceKind.CONFORMING
