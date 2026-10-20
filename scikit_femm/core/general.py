from abc import ABC, abstractmethod
from enum import Enum
from dataclasses import dataclass, field
from typing import Optional, List, Any
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ..materials.mesh_policy import MeshPolicy
class AutoMeshOption(Enum):
    CUSTOM_MESH = 0
    AUTOMESH = 1
@dataclass
class Material(ABC):
    material_name: str
    auto_mesh: AutoMeshOption = AutoMeshOption.AUTOMESH
    mesh_size: float = 0.0
    mesh_policy: "MeshPolicy | None" = None
    b = None
    h = None
    material_positions: list = None
    remanence_angle = None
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


## Unused legacy
#

#
#     def input_to_string(self):
#         if self == FemmFields.CURRENT_FLOW:
#             return "ci"
#         elif self == FemmFields.ELECTROSTATIC:
#             return "ei"
#         elif self == FemmFields.MAGNETIC:
#             return "mi"
#         elif self == FemmFields.HEAT_FLOW:
#             return "hi"
#         else:
#             raise ValueError("Invalid FemmFields value")
#
#     def output_to_string(self):
#         if self == FemmFields.CURRENT_FLOW:
#             return "co"
#         elif self == FemmFields.ELECTROSTATIC:
#             return "eo"
#         elif self == FemmFields.MAGNETIC:
#             return "mo"
#         elif self == FemmFields.HEAT_FLOW:
#             return "ho"
#         else:
#             raise ValueError("Invalid FemmFields value")
