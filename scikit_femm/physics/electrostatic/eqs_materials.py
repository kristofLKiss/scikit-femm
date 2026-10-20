"""Passive reciprocal linear electric quasistatic material laws in SI."""

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from ...core import Material
from .materials import EPSILON_0, readonly


def tensor_array(value, n_elements, name, *, positive=False, complex_allowed=False):
    array = np.asarray(value)
    if array.dtype.kind not in ('fciu' if complex_allowed else 'fiu') or not np.all(np.isfinite(array)):
        raise ValueError(f'{name} must be finite numeric tensors.')
    if array.ndim == 0:
        array = array*np.eye(2)
    if array.shape == (2, 2):
        array = np.broadcast_to(array, (n_elements, 2, 2))
    if array.shape != (n_elements, 2, 2):
        raise ValueError(f'{name} must be scalar, 2x2 or (n_elements,2,2).')
    scale = np.max(abs(array), axis=(1, 2))
    tolerance = 128*np.finfo(float).eps*scale
    if np.any(np.max(abs(array-array.swapaxes(1, 2)), axis=(1, 2)) > tolerance):
        raise ValueError(f'{name} must be reciprocal symmetric tensors.')
    eigenvalues = np.linalg.eigvalsh(array.real)
    if (np.any(eigenvalues <= 0) if positive else np.any(eigenvalues < -tolerance[:, None])):
        raise ValueError(f'{name} must have positive definite real part.' if positive else f'{name} must be positive semidefinite.')
    if complex_allowed and np.any(np.linalg.eigvalsh(-array.imag) < -tolerance[:, None]):
        raise ValueError('Passive permittivity requires negative semidefinite imaginary part for exp(+j omega t).')
    return readonly(array)


class LinearEQSModel:
    """Constant epsilon_r and sigma; scalars or reciprocal 2x2 tensors."""
    is_linear, is_history_dependent, is_dispersive = True, False, False
    required_fields = ()

    def __init__(self, relative_permittivity=1., conductivity=0.):
        self.relative_permittivity = readonly(relative_permittivity)
        self.sigma = readonly(conductivity)
        tensor_array(self.relative_permittivity, 1, 'Relative permittivity', positive=True, complex_allowed=True)
        tensor_array(self.sigma, 1, 'Conductivity')

    def permittivity(self, *, n_elements, omega=0., **fields):
        return EPSILON_0*tensor_array(self.relative_permittivity, n_elements, 'Relative permittivity',
                                     positive=True, complex_allowed=True)

    def conductivity(self, *, n_elements, **fields):
        return tensor_array(self.sigma, n_elements, 'Conductivity')


class DebyeEQSModel(LinearEQSModel):
    """Single passive isotropic Debye relaxation; frequency domain only."""
    is_dispersive = True

    def __init__(self, epsilon_infinity, delta_epsilon, relaxation_time, *, conductivity=0.):
        super().__init__(epsilon_infinity, conductivity)
        values = np.asarray([delta_epsilon, relaxation_time], dtype=float)
        if values.shape != (2,) or not np.all(np.isfinite(values)) or values[0] < 0 or values[1] <= 0:
            raise ValueError('Debye delta_epsilon must be nonnegative and relaxation_time positive.')
        self.delta_epsilon, self.relaxation_time = map(float, values)

    def permittivity(self, *, n_elements, omega=0., **fields):
        return super().permittivity(n_elements=n_elements, omega=omega, **fields)+(
            EPSILON_0*self.delta_epsilon/(1+1j*omega*self.relaxation_time))*np.eye(2)[None]


@dataclass
class EQSMaterial(Material):
    constitutive_model: LinearEQSModel = field(default_factory=LinearEQSModel)
    current_density: Any = 0.0

    @property
    def required_fields(self):
        return self.constitutive_model.required_fields
