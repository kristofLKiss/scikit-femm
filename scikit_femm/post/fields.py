"""Scalar FE potential and exact one-sided magnetic field evaluation."""

from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np
from skfem import Basis

from .base import Postprocessor
from .scalar import ScalarFieldEvaluator, scalar_coefficients, volume_weights, _points


def magnetic_components(values, gradients, points, geomtype):
    if geomtype == 'planar':
        return np.array([gradients[1], -gradients[0]])
    if geomtype != 'axi':
        raise ValueError("geomtype must be 'planar' or 'axi'.")
    r = np.asarray(points)[0]
    if np.any(r < 0):
        raise ValueError('Axisymmetric coordinates must have nonnegative radius.')
    axis = r == 0
    if np.any(np.asarray(values)[axis] != 0):
        raise ValueError('Regular axisymmetric Aphi must vanish on the axis.')
    bz = gradients[0] + values / (r + 1e-10)
    bz = np.where(axis, 2 * gradients[0], bz)
    return np.array([-gradients[1], bz])


class MagneticFieldEvaluator(ScalarFieldEvaluator):
    """Native scalar H1 fields; gradients are never averaged across cells."""


    def at_points(self, u, points, *, cells=None):
        u = scalar_coefficients(self.basis, u)
        points, (p, d0, d1) = self.point_operators(points, cells=cells)
        a = p @ u
        b = magnetic_components(a, np.array([d0 @ u, d1 @ u]), points, self.geomtype)
        return {'points': points, 'A': a, 'B': b, 'Bmag': np.sqrt(np.sum(abs(b)**2, axis=0))}

    def at_quadrature(self, u, *, basis=None):
        basis = basis if basis is not None else self.basis
        u = scalar_coefficients(basis, u)
        value = basis.interpolate(u)
        return magnetic_components(np.asarray(value), value.grad, basis.global_coordinates(), self.geomtype)


@dataclass
class PointValuePostprocessor(Postprocessor):
    points: Any = None
    probe_matrix: Any = field(default=None, init=False)
    points_array: Any = field(default=None, init=False)

    def prepare(self, problem):
        evaluator = MagneticFieldEvaluator(Basis(problem.skmesh, problem.elemtype), geomtype=problem.geomtype)
        self.points_array, operators = evaluator.point_operators(self.points)
        self.probe_matrix = operators[0]
        self.prepared = True
        return self

    def evaluate(self, u, problem=None):
        if self.probe_matrix is None:
            raise RuntimeError(f"Postprocessor '{self.name}' is not prepared.")
        u = np.asarray(u)
        if u.shape != (self.probe_matrix.shape[1],) or not np.all(np.isfinite(u)):
            raise ValueError('Invalid point-evaluation coefficient vector.')
        return self.probe_matrix @ u


@dataclass
class PointFluxDensityPostprocessor(Postprocessor):
    """Direct FE curl; fd_step is retained only for constructor compatibility."""
    points: Any = None
    fd_step: Optional[float] = None
    real_output: bool = False
    include_A: bool = True
    points_array: Any = field(default=None, init=False)
    P: Any = field(default=None, init=False)
    D0: Any = field(default=None, init=False)
    D1: Any = field(default=None, init=False)

    def prepare(self, problem):
        if self.fd_step is not None and (not np.isfinite(self.fd_step) or self.fd_step <= 0):
            raise ValueError('fd_step must be positive and finite.')
        evaluator = MagneticFieldEvaluator(Basis(problem.skmesh, problem.elemtype), geomtype=problem.geomtype)
        self.points_array, (self.P, self.D0, self.D1) = evaluator.point_operators(self.points)
        self.prepared = True
        return self

    def evaluate(self, u, problem=None):
        if self.P is None:
            raise RuntimeError(f"Postprocessor '{self.name}' is not prepared.")
        if problem is None:
            raise ValueError('PointFluxDensityPostprocessor.evaluate() requires problem.')
        u = np.asarray(u)
        if u.shape != (self.P.shape[1],) or not np.all(np.isfinite(u)):
            raise ValueError('Invalid magnetic coefficient vector.')
        a = self.P @ u
        b = magnetic_components(a, np.array([self.D0 @ u, self.D1 @ u]), self.points_array, problem.geomtype)
        if self.real_output:
            a, b = a.real, b.real
        labels = ('Bx', 'By') if problem.geomtype == 'planar' else ('Br', 'Bz')
        result = {'points': self.points_array, labels[0]: b[0], labels[1]: b[1],
                  'Bmag': np.sqrt(np.sum(abs(b)**2, axis=0))}
        if self.include_A:
            result['A'] = a
        return result
