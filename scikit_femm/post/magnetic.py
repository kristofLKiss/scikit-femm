"""Compatibility facade for stable magnetic postprocessor constructors."""

from .base import (
    MU0, Postprocessor, LinearPostprocessor, QuadraticPostprocessor,
    NonlinearPostprocessor, PostprocessorSet,
)
from .fields import MagneticFieldEvaluator, PointValuePostprocessor, PointFluxDensityPostprocessor
from .integrals import (
    BoundaryNormalFluxPostprocessor, DomainAIntegralPostprocessor,
    LinearMagneticEnergyPostprocessor, NonlinearBHCurveEnergyPostprocessor,
)
from .losses import ConductorSample, JouleLossReport, JouleLossEvaluator, OhmicLossPostprocessor
from .stress import (
    AirgapMaxwellForcePostprocessor, AirgapMaxwellTorquePostprocessor,
    StressResult, StressMask, MaxwellStressEvaluator, WeightedStressEvaluator,
    harmonic_stress_mask,
)

__all__ = [
    'MU0', 'Postprocessor', 'LinearPostprocessor', 'QuadraticPostprocessor',
    'NonlinearPostprocessor', 'PostprocessorSet', 'MagneticFieldEvaluator',
    'PointValuePostprocessor', 'PointFluxDensityPostprocessor',
    'BoundaryNormalFluxPostprocessor', 'DomainAIntegralPostprocessor',
    'LinearMagneticEnergyPostprocessor', 'NonlinearBHCurveEnergyPostprocessor',
    'ConductorSample', 'JouleLossReport', 'JouleLossEvaluator', 'OhmicLossPostprocessor',
    'AirgapMaxwellForcePostprocessor', 'AirgapMaxwellTorquePostprocessor',
    'StressResult', 'StressMask', 'MaxwellStressEvaluator', 'WeightedStressEvaluator',
    'harmonic_stress_mask',
]
