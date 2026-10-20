"""Stationary real electrostatics; spectral/time EQS is a separate formulation."""

from .materials import (
    EPSILON_0, ElectrostaticMaterial, ElectrostaticConstitutiveModel,
    IsotropicPermittivityModel, AnisotropicPermittivityModel, TabulatedPermittivityModel,
)
from .boundaries import (
    ElectrostaticDirichletModel, ElectrostaticNeumannModel,
    ElectrostaticRobinModel, FloatingConductorModel,
)
from .problem import ElectrostaticProblem, ElectrostaticSystem, ElectrostaticSolution
from .eqs_materials import EQSMaterial, LinearEQSModel, DebyeEQSModel
from .eqs_boundaries import EQSNeumannModel, EQSFloatingConductorModel, EQSRobinModel
from .eqs import EQSProblem, EQSSystem, EQSSolution, EQSTransientResult

__all__ = [
    'EPSILON_0', 'ElectrostaticMaterial', 'ElectrostaticConstitutiveModel',
    'IsotropicPermittivityModel', 'AnisotropicPermittivityModel', 'TabulatedPermittivityModel',
    'ElectrostaticDirichletModel', 'ElectrostaticNeumannModel', 'ElectrostaticRobinModel',
    'FloatingConductorModel', 'ElectrostaticProblem', 'ElectrostaticSystem', 'ElectrostaticSolution',
    'EQSMaterial', 'LinearEQSModel', 'DebyeEQSModel', 'EQSNeumannModel',
    'EQSFloatingConductorModel', 'EQSRobinModel', 'EQSProblem', 'EQSSystem',
    'EQSSolution', 'EQSTransientResult',
]
