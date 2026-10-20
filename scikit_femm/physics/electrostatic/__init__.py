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

__all__ = [
    'EPSILON_0', 'ElectrostaticMaterial', 'ElectrostaticConstitutiveModel',
    'IsotropicPermittivityModel', 'AnisotropicPermittivityModel', 'TabulatedPermittivityModel',
    'ElectrostaticDirichletModel', 'ElectrostaticNeumannModel', 'ElectrostaticRobinModel',
    'FloatingConductorModel', 'ElectrostaticProblem', 'ElectrostaticSystem', 'ElectrostaticSolution',
]
