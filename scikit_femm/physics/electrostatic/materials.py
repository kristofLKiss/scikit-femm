"""Real stationary dielectric laws; tensors returned in absolute SI F/m."""

from dataclasses import dataclass, field
from typing import Any

import numpy as np
from scipy.constants import epsilon_0 as EPSILON_0

from ...core import Material


def real_array(value, name):
    array = np.asarray(value)
    if array.dtype.kind not in 'fiu' or not np.all(np.isfinite(array)):
        raise ValueError(f'{name} must contain finite real numeric values.')
    return np.asarray(array, dtype=float)


def readonly(value):
    array = np.array(value, copy=True)
    array.setflags(write=False)
    return array


def validate_permittivity(value, n_elements):
    tensor = real_array(value, 'Absolute permittivity')
    if tensor.shape != (n_elements, 2, 2):
        raise ValueError('Permittivity must have shape (n_elements, 2, 2).')
    scale = np.max(abs(tensor), axis=(1, 2))
    if np.any(np.max(abs(tensor-tensor.swapaxes(1, 2)), axis=(1, 2)) > 128*np.finfo(float).eps*scale):
        raise ValueError('Stationary permittivity must be symmetric.')
    if np.any(np.linalg.eigvalsh(tensor) <= 0):
        raise ValueError('Stationary permittivity must be positive definite.')
    return readonly(tensor)


class ElectrostaticConstitutiveModel:
    """Linear in V, with optional external (already evaluated) parameters."""
    is_linear = True
    is_history_dependent = False
    required_fields = ()

    def permittivity(self, *, n_elements, **fields):
        raise NotImplementedError


class IsotropicPermittivityModel(ElectrostaticConstitutiveModel):
    def __init__(self, relative_permittivity=1.0):
        value = real_array(relative_permittivity, 'Relative permittivity')
        if value.ndim or value <= 0:
            raise ValueError('Relative permittivity must be a positive scalar.')
        self.relative_permittivity = float(value)

    def permittivity(self, *, n_elements, **fields):
        return np.broadcast_to(EPSILON_0*self.relative_permittivity*np.eye(2), (n_elements, 2, 2)).copy()


class AnisotropicPermittivityModel(ElectrostaticConstitutiveModel):
    """Principal relative epsilons rotated CCW in (x,y) or (r,z), in degrees."""
    def __init__(self, epsilon_1, epsilon_2, *, angle_degrees=0.0):
        values = real_array([epsilon_1, epsilon_2, angle_degrees], 'Anisotropic parameters')
        if values.shape != (3,) or np.any(values[:2] <= 0):
            raise ValueError('Principal relative permittivities must be positive scalars.')
        angle = np.deg2rad(values[2])
        rotation = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
        self.relative_tensor = readonly(rotation @ np.diag(values[:2]) @ rotation.T)

    def permittivity(self, *, n_elements, **fields):
        return np.broadcast_to(EPSILON_0*self.relative_tensor, (n_elements, 2, 2)).copy()


class TabulatedPermittivityModel(ElectrostaticConstitutiveModel):
    """Isotropic epsilon_r of an external scalar parameter; no V dependence."""
    def __init__(self, parameter, values, relative_permittivities, *, extrapolation='error'):
        if not isinstance(parameter, str) or not parameter:
            raise ValueError('Name the external parameter field.')
        x = real_array(values, 'Parameter table')
        y = real_array(relative_permittivities, 'Permittivity table')
        if (x.ndim != 1 or len(x) < 2 or y.shape != x.shape or np.any(np.diff(x) <= 0)
                or np.any(y <= 0)):
            raise ValueError('Use increasing parameter values and positive relative permittivities.')
        if extrapolation not in ('error', 'constant'):
            raise ValueError("extrapolation must be 'error' or explicitly 'constant'.")
        self.parameter, self.required_fields = parameter, (parameter,)
        self.values, self.relative_permittivities = readonly(x), readonly(y)
        self.extrapolation = extrapolation

    def permittivity(self, *, n_elements, **fields):
        if self.parameter not in fields:
            raise ValueError(f'Missing external parameter {self.parameter!r}.')
        parameter = real_array(fields[self.parameter], self.parameter)
        if parameter.ndim == 0:
            parameter = np.full(n_elements, float(parameter))
        if parameter.shape != (n_elements,):
            raise ValueError('External parameter must be scalar or one value per material element.')
        if self.extrapolation == 'error' and np.any((parameter < self.values[0]) | (parameter > self.values[-1])):
            raise ValueError('External parameter is outside the permittivity table range.')
        epsilon = EPSILON_0*np.interp(parameter, self.values, self.relative_permittivities)
        return epsilon[:, None, None]*np.eye(2)[None]


@dataclass
class ElectrostaticMaterial(Material):
    constitutive_model: ElectrostaticConstitutiveModel = field(default_factory=IsotropicPermittivityModel)
    charge_density: Any = 0.0

    @property
    def required_fields(self):
        return self.constitutive_model.required_fields

    @property
    def is_stiffness_linear(self):
        return self.constitutive_model.is_linear

    @property
    def is_mass_linear(self):
        return True
