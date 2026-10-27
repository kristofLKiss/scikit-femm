from abc import ABC
from enum import Enum
from dataclasses import dataclass, field
from typing import List
from ..materials.base import Material, AutoMeshOption

@dataclass
class Boundary(ABC):
    name: str
    model: "BoundaryModel"
    boundary_edges: List[int] = field(default_factory=list)
class BoundaryModel:
    boundary_type = "weak"  # "weak" or "constraint" or "probe".
    time_dependent_parameters: tuple[str, ...] = ()
    # If the type is weak, lhs and rhs contribution is given by the assemble method
    # Constraint sets the values themselves
    # fields optional for the case of specific dependencies later, like rotor angle.
    def assemble(self, fbasis, **fields):
        return None, None # (as in lhs contribution, rhs contribution)
    def constraint_values(self, dofs, **fields):
        return None
class LengthUnit(Enum):
    INCHES = "inches"
    MILLIMETERS = "millimeters"
    CENTIMETERS = "centimeters"
    MILS = "mils"
    METERS = "meters"
    MICROMETERS = "micrometers"

class FemmFields(Enum):
    CURRENT_FLOW = "current_flow"
    ELECTROSTATIC = "electrostatic"
    MAGNETIC = "magnetic"
    HEAT_FLOW = "heat_flow"

class AnalysisDomain(Enum):
    FREQUENCY = 0
    TIME = 1
    SWEEP = 2
