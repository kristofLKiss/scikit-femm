"""Conductor electric fields and dissipated Joule heat, including circuit drive."""

from dataclasses import dataclass, field
from typing import Any, Optional, Sequence

import numpy as np
from skfem import Basis, BilinearForm, asm

from ..core import AnalysisDomain
from .base import QuadraticPostprocessor, _zero_matrix
from .fields import scalar_coefficients, volume_weights


def phasor_factor(convention):
    try:
        return {'peak': 0.5, 'rms': 1.0, 'instantaneous': 1.0, 'dc': 1.0}[convention]
    except KeyError as error:
        raise ValueError("Convention must be 'peak', 'rms', 'dc' or 'instantaneous'.") from error


def _real_instantaneous(value):
    if np.iscomplexobj(value) and np.any(np.imag(value) != 0):
        raise ValueError('Instantaneous fields must be real.')
    return np.real(value)


@dataclass(frozen=True)
class ConductorSample:
    points: np.ndarray
    weights: np.ndarray
    electric_field: np.ndarray
    conduction_current: np.ndarray
    impressed_current: np.ndarray
    power_density: np.ndarray
    impressed_source_work_density: np.ndarray

    def __post_init__(self):
        for name in self.__dataclass_fields__:
            values = np.array(getattr(self, name), copy=True)
            values.setflags(write=False)
            object.__setattr__(self, name, values)


@dataclass(frozen=True)
class JouleLossReport:
    total: float
    by_material: dict[str, float]
    by_category: dict[str, float]
    samples: dict[str, ConductorSample]


def _element_values(problem, name, key, basis, *, override=None):
    value = override if override is not None else getattr(problem, 'material_runtime', {}).get(name, {}).get(
        key, getattr(problem.materials[name], key, 0.0))
    value = np.asarray(0.0 if value is None else value)
    if value.dtype.kind not in 'biufc' or not np.all(np.isfinite(value)):
        raise ValueError(f'{name}.{key} requires finite evaluated runtime data, not a callable/history.')
    if value.ndim == 0:
        return np.broadcast_to(value, basis.dx.shape)
    elements = problem.skmesh.subdomains[name]
    if value.shape == (problem.skmesh.nelements,):
        value = value[elements]
    elif value.shape != (len(elements),):
        raise ValueError(f'{name}.{key} must be scalar or a local/global element array.')
    return np.broadcast_to(value[:, None], basis.dx.shape)


class JouleLossEvaluator:
    """Evaluate current-step sigma and gradV without changing constitutive state.

    Categories describe only conduction loss; no hysteresis/permeability loss
    is inferred or added. Explicitly impressed J is reported as source work.
    """

    def __init__(self, problem, *, materials=None, categories=None, intorder=None):
        self.problem = problem
        self.materials = tuple(materials) if materials is not None else tuple(problem.materials)
        if len(set(self.materials)) != len(self.materials):
            raise ValueError('Duplicate material selection would double count Joule heat.')
        self.categories = dict(categories or {})
        if intorder is None:
            # A^2 times the linear axisymmetric radius needs one degree more
            # than the default scalar mass rule; use a positive higher rule.
            intorder = 2 * problem.elemtype.maxdeg + 2
        if set(self.categories).difference(self.materials):
            raise ValueError('Loss categories must name selected materials.')
        if any(category not in ('ohmic', 'copper_ohmic', 'iron_eddy', 'other_ohmic')
               for category in self.categories.values()):
            raise ValueError('Joule categories must describe conduction loss, not modeled hysteresis.')
        occupied = set()
        self.bases = {}
        for name in self.materials:
            if name not in problem.materials or name not in (problem.skmesh.subdomains or {}):
                raise KeyError(f'Unknown material subdomain {name!r}.')
            cells = set(map(int, problem.skmesh.subdomains[name]))
            if cells.intersection(occupied):
                raise ValueError('Overlapping material selections would double count Joule heat.')
            occupied.update(cells)
            self.bases[name] = Basis(problem.skmesh, problem.elemtype, elements=name, intorder=intorder)
        self.basis = Basis(problem.skmesh, problem.elemtype)

    def _gradient(self, name, overrides):
        p = self.problem
        if overrides is not None and name in overrides:
            return overrides[name]
        if hasattr(p, '_material_unknown_circuit_name'):
            circuit_name = p._material_unknown_circuit_name(name)
            if circuit_name is not None:
                values = getattr(p, 'circuit_gradV', {})
                if circuit_name not in values:
                    raise ValueError(f'Current-driven circuit {circuit_name!r} has no solved gradV.')
                return values[circuit_name]
        if hasattr(p, '_material_imposed_gradV'):
            imposed = p._material_imposed_gradV(name, default=None)
            if imposed is not None:
                return imposed
        return None

    def evaluate(self, u, *, omega=None, previous=None, dt=None, convention='peak', gradients=None):
        p = self.problem
        u = scalar_coefficients(self.basis, u)
        factor = phasor_factor(convention)
        transient = AnalysisDomain(p.domain) == AnalysisDomain.TIME
        if transient:
            if convention != 'instantaneous':
                raise ValueError('Transient loss requires the instantaneous convention.')
            if previous is None or dt is None or not np.isfinite(dt) or dt <= 0:
                raise ValueError('Backward-Euler loss requires previous coefficients and positive dt.')
            previous = scalar_coefficients(self.basis, previous)
            u, previous = _real_instantaneous(u), _real_instantaneous(previous)
        else:
            if convention == 'instantaneous':
                raise ValueError('Frequency-domain loss requires peak or RMS phasors.')
            omega = float(getattr(p, 'fields', {}).get('omega', getattr(p, 'omega', 0.0)) if omega is None else omega)
            if not np.isfinite(omega):
                raise ValueError('omega must be finite.')
            if convention == 'dc':
                if omega != 0:
                    raise ValueError('DC convention requires omega=0.')
                u = _real_instantaneous(u)
        if gradients is not None and set(gradients).difference(self.materials):
            raise ValueError('Gradient overrides must name selected materials.')
        totals, categories, samples = {}, {}, {}
        for name, basis in self.bases.items():
            sigma = _element_values(p, name, 'Sigma', basis)
            if np.iscomplexobj(sigma) or np.any(sigma < 0):
                raise ValueError('Joule heat requires real nonnegative conductivity.')
            gradient = _element_values(p, name, 'gradV', basis, override=self._gradient(name, gradients))
            impressed = _element_values(p, name, 'J', basis)
            if transient or convention == 'dc':
                gradient, impressed = _real_instantaneous(gradient), _real_instantaneous(impressed)
            if transient:
                electric = -np.asarray(basis.interpolate((u - previous) / dt)) - gradient
            else:
                electric = -1j * omega * np.asarray(basis.interpolate(u)) - gradient
            current = sigma * electric
            density = factor * np.real(current * np.conj(electric))
            source_work = factor * np.real(impressed * np.conj(electric))
            weights = volume_weights(basis, p.geomtype, getattr(p, 'depth', 1.0))
            totals[name] = float(np.sum(weights * density))
            category = self.categories.get(name, 'ohmic')
            categories[category] = categories.get(category, 0.0) + totals[name]
            samples[name] = ConductorSample(np.asarray(basis.global_coordinates()), weights,
                                            electric, current, impressed, density, source_work)
        return JouleLossReport(sum(totals.values()), totals, categories, samples)


@dataclass
class OhmicLossPostprocessor(QuadraticPostprocessor):
    """Compatible scalar output with full E=-dA/dt-gradV reconstruction.

    factor=None selects peak phasors (1/2); an explicit factor=1 selects RMS.
    The matrix is the induced-only quadratic part, retained for inspection;
    evaluate also includes the gradient's constant and interference terms.
    """
    factor: Optional[float] = None
    materials: Optional[Sequence[str]] = None
    omega: Optional[float] = None
    convention: Optional[str] = None
    _problem: Any = field(default=None, init=False, repr=False)
    _explicit_factor: bool = field(default=False, init=False, repr=False)

    def __post_init__(self):
        self._explicit_factor = self.factor is not None
        if self.factor is not None and self.factor not in (0.5, 1.0):
            raise ValueError('Ohmic loss factor must be 0.5 (peak) or 1 (RMS/instantaneous).')
        if self.convention is not None:
            value = phasor_factor(self.convention)
            if self.factor is not None and self.factor != value:
                raise ValueError('Conflicting factor and phasor convention.')
            self.factor = value
        if self.factor is None:
            self.factor = 0.5

    def _convention(self, problem):
        if self.convention is not None:
            return self.convention
        if AnalysisDomain(problem.domain) == AnalysisDomain.TIME:
            if self._explicit_factor and self.factor != 1.0:
                raise ValueError('Instantaneous loss requires factor=1, not a phasor averaging factor.')
            return 'instantaneous'
        return 'peak' if not self._explicit_factor or self.factor == 0.5 else 'rms'

    def prepare(self, problem):
        self._problem = problem
        self.factor = phasor_factor(self._convention(problem))
        evaluator = JouleLossEvaluator(problem, materials=self.materials)
        omega = float(problem.fields.get('omega', getattr(problem, 'omega', 0.0)) if self.omega is None else self.omega)
        total = _zero_matrix(problem)

        @BilinearForm
        def induced_mass(u, v, w):
            return w.measure * w.sigma * u * v

        for name, basis in evaluator.bases.items():
            sigma = _element_values(problem, name, 'Sigma', basis)
            if np.iscomplexobj(sigma) or np.any(sigma < 0):
                raise ValueError('Joule heat requires real nonnegative conductivity.')
            measure = (float(getattr(problem, 'depth', 1.0)) if problem.geomtype == 'planar'
                       else 2 * np.pi * basis.global_coordinates()[0])
            total = total + omega**2 * asm(induced_mass, basis, measure=measure, sigma=sigma)
        self.matrix = total
        self.prepared = True
        return self

    def evaluate(self, u, problem=None, *, previous=None, dt=None):
        if self._problem is None:
            raise RuntimeError(f"Postprocessor '{self.name}' is not prepared.")
        problem = problem if problem is not None else self._problem
        convention = self._convention(problem)
        total = JouleLossEvaluator(problem, materials=self.materials).evaluate(
            u, omega=self.omega, previous=previous, dt=dt, convention=convention).total
        if self.mode in ('real', 'abs'):
            return total
        if self.mode == 'imag':
            return 0.0
        if self.mode == 'complex':
            return complex(total)
        raise ValueError("mode must be 'real', 'imag', 'abs', or 'complex'.")
