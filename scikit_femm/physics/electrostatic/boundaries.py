"""Electrostatic exterior data; normal displacement uses the dielectric normal."""

from dataclasses import dataclass
from typing import Any

from ...core import BoundaryModel


@dataclass(frozen=True)
class ElectrostaticDirichletModel(BoundaryModel):
    potential: Any = 0.0
    boundary_type = 'constraint'


@dataclass(frozen=True)
class ElectrostaticNeumannModel(BoundaryModel):
    normal_displacement: Any = 0.0


@dataclass(frozen=True)
class ElectrostaticRobinModel(BoundaryModel):
    alpha: Any = 0.0
    source: Any = 0.0


@dataclass(frozen=True)
class FloatingConductorModel(BoundaryModel):
    charge: float = 0.0
    boundary_type = 'floating'
