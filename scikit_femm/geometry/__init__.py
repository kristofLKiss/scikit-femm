"""Canonical FEMM-like geometry primitives, topology and entity metadata."""

from .entities import skfem_arc, skfem_blocklabel, skfem_node, skfem_segment
from .model import Geometry
from .primitives import CircleArc, CubicBezier, Line, Node, Sector

__all__ = [
    "CircleArc",
    "CubicBezier",
    "Geometry",
    "Line",
    "Node",
    "Sector",
    "skfem_arc",
    "skfem_blocklabel",
    "skfem_node",
    "skfem_segment",
]
