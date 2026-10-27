"""Physics-independent material identity and material-owned mesh policy."""

from abc import ABC
from dataclasses import dataclass
from enum import Enum

from .mesh_policy import MeshPolicy


class AutoMeshOption(Enum):
    CUSTOM_MESH = 0
    AUTOMESH = 1


@dataclass
class Material(ABC):
    material_name: str
    auto_mesh: AutoMeshOption = AutoMeshOption.AUTOMESH
    mesh_size: float = 0.0
    mesh_policy: MeshPolicy | None = None
    b = None
    h = None
    material_positions: list = None
    remanence_angle = None
