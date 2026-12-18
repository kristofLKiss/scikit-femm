"""Gmsh-backed geometry-to-mesh problem facade and mesh utilities."""

from .problem import skFemProblem, get_si
from .size_fields import apply_material_mesh_fields
from .interface import (
    InterfaceError, InterfaceKind, InterfaceMapping, InterfaceMetric,
    InterfaceSide, MeshInterface, PolylineTrace, TraceGeometry,
)
from .conforming import (
    ConformingInterface, FieldTraces, FluxBalance, InterfaceQuadrature,
    build_conforming_interface,
)
from .nonconforming import StationaryInterface, build_stationary_interface
from .quad_strip import quad_strip_mesh
