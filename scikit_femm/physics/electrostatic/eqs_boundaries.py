"""EQS currents use dielectric outward normals; conductor injection is positive."""

from dataclasses import dataclass
from typing import Any
from ...core import BoundaryModel


@dataclass(frozen=True)
class EQSNeumannModel(BoundaryModel):
    normal_current: Any = 0.0


@dataclass(frozen=True)
class EQSFloatingConductorModel(BoundaryModel):
    current: Any = 0.0
    boundary_type = 'floating'


@dataclass(frozen=True)
class EQSRobinModel(BoundaryModel):
    conductance: Any = 0.0
    source: Any = 0.0
