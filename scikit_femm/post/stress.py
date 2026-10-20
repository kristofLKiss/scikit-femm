"""Air-contour Maxwell stress and planar weighted-stress integration."""
from dataclasses import dataclass, field
from typing import Any
import numpy as np
from skfem import Basis, FacetBasis, InteriorFacetBasis, BilinearForm, asm, condense, solve
from skfem.helpers import grad, dot
from .base import MU0, Postprocessor, QuadraticPostprocessor, _make_probe_fbasis, _quadratic_value
from .fields import MagneticFieldEvaluator, scalar_coefficients, volume_weights
from .losses import phasor_factor, _element_values, _real_instantaneous


def _stress_tensor(b, permeability, convention):
    factor = phasor_factor(convention)
    if convention in ('instantaneous', 'dc'):
        b = _real_instantaneous(b)
    tensor = np.real(b[:, None] * b[None, :].conj())
    for axis in range(2):
        tensor[axis, axis] -= 0.5 * np.sum(abs(b)**2, axis=0)
    return factor / permeability * tensor


def _cell_ids(mesh, cells):
    values = np.asarray(cells)
    if (values.ndim != 1 or not values.size or values.dtype.kind not in 'iu'
            or np.any(values < 0) or np.any(values >= mesh.nelements)
            or len(np.unique(values)) != len(values)):
        raise ValueError('Provide unique valid integer cell identifiers.')
    return values


def _check_air(problem, cells, permeability):
    """Check selected material data when a problem is supplied."""
    covered = set()
    for name, material in problem.materials.items():
        elements = problem.skmesh.subdomains.get(name, np.empty(0, dtype=int))
        selected = np.intersect1d(cells, elements)
        if not len(selected):
            continue
        basis = Basis(problem.skmesh, problem.elemtype, elements=name)
        local = np.isin(elements, selected)
        mu = getattr(getattr(material, 'constitutive_model', None), 'mu', None)
        if (mu is None or not np.isreal(mu) or not np.isfinite(mu)
                or abs(mu - permeability) > 128 * np.finfo(float).eps * permeability):
            raise ValueError('Stress integration requires homogeneous real isotropic air permeability.')
        for key in ('Sigma', 'J'):
            if np.any(_element_values(problem, name, key, basis)[local] != 0):
                raise ValueError('Stress integration region must contain no conductor or impressed current.')
        covered.update(map(int, selected))
    if covered != set(map(int, cells)):
        raise ValueError('Stress integration cells must have verified air material labels.')


@dataclass(frozen=True)
class StressResult:
    force: np.ndarray
    torque: float
    measure: float


class MaxwellStressEvaluator:
    """Outward contour stress in air; axisymmetry returns net axial force.

    Standalone bases require air_confirmed=True. With problem metadata the
    evaluation cells are additionally checked for air properties. Interior
    contours require enclosed_elements to choose the outward normal.
    """

    def __init__(self, basis, *, geomtype='planar', depth=1.0, permeability=MU0,
                 air_confirmed=False, problem=None):
        if not air_confirmed:
            raise ValueError('Confirm a homogeneous source-free air integration region.')
        if not np.isfinite(permeability) or permeability <= 0:
            raise ValueError('Air permeability must be positive and finite.')
        self.evaluator = MagneticFieldEvaluator(basis, geomtype=geomtype, depth=depth)
        self.basis, self.geomtype, self.depth = basis, geomtype, depth
        self.permeability, self.problem = float(permeability), problem

    def on_facets(self, u, facets, *, enclosed_elements=None, closed=True,
                  center=(0.0, 0.0), convention='instantaneous', normal_sign=1, intorder=None):
        mesh = self.basis.mesh
        u = scalar_coefficients(self.basis, u)
        facets = np.asarray(mesh.normalize_facets(facets))
        if (facets.ndim != 1 or not len(facets) or facets.dtype.kind not in 'iu'
                or np.any(facets < 0) or np.any(facets >= mesh.nfacets)
                or len(np.unique(facets)) != len(facets)):
            raise ValueError('Provide unique valid interface facet identifiers.')
        if normal_sign not in (-1, 1) or np.asarray(center).shape != (2,) or not np.all(np.isfinite(center)):
            raise ValueError('Provide a finite planar center and normal_sign +/-1.')
        if closed:
            _, degree = np.unique(mesh.facets[:, facets], return_counts=True)
            if np.any(degree != 2):
                raise ValueError('A whole-body stress contour must be closed and unbranched.')
        side = np.zeros(len(facets), dtype=int)
        if enclosed_elements is None:
            if np.any(mesh.f2t[1, facets] >= 0):
                raise ValueError('Interior contour orientation requires enclosed_elements.')
        else:
            cells = _cell_ids(mesh, enclosed_elements)
            first = np.isin(mesh.f2t[0, facets], cells)
            second = (mesh.f2t[1, facets] >= 0) & np.isin(mesh.f2t[1, facets], cells)
            if np.any(first == second):
                raise ValueError('Each contour facet must separate exactly one enclosed cell.')
            side = (~first).astype(int)
        total_force, total_torque, measure = np.zeros(2), 0.0, 0.0
        for index in (0, 1):
            selected = facets[side == index]
            if not len(selected):
                continue
            if self.problem is not None:
                adjacent = mesh.f2t[:, selected]
                _check_air(self.problem, np.unique(adjacent[adjacent >= 0]), self.permeability)
            fbasis = FacetBasis(mesh, self.basis.elem, facets=selected, side=index,
                                mapping=self.basis.mapping, dofs=self.basis.dofs, intorder=intorder)
            b = self.evaluator.at_quadrature(u, basis=fbasis)
            tensor = _stress_tensor(b, self.permeability, convention)
            normals = np.asarray(fbasis.normals) * ((-1)**index * normal_sign)
            traction = np.einsum('ij...,j...->i...', tensor, normals)
            weights = volume_weights(fbasis, self.geomtype, self.depth)
            force = np.sum(traction * weights[None], axis=(1, 2))
            if self.geomtype == 'planar':
                x = fbasis.global_coordinates() - np.asarray(center)[:, None, None]
                total_torque += float(np.sum(weights * (x[0] * traction[1] - x[1] * traction[0])))
                total_force += force
            else:
                total_force[1] += force[1]
            measure += float(np.sum(weights))
        return StressResult(total_force, total_torque, measure)


@dataclass(frozen=True)
class StressMask:
    basis: Any = field(repr=False, compare=False)
    values: np.ndarray
    elements: np.ndarray
    scaled_free_residual: float

    def __post_init__(self):
        for name in ('values', 'elements'):
            values = np.array(getattr(self, name), copy=True)
            values.setflags(write=False)
            object.__setattr__(self, name, values)


def harmonic_stress_mask(basis, elements, inner_dofs, outer_dofs):
    """Planar harmonic shell mask, 1 at target and 0 at exterior boundary."""
    elements = _cell_ids(basis.mesh, elements)
    inner, outer = np.asarray(inner_dofs), np.asarray(outer_dofs)
    for ids in (inner, outer):
        if (ids.ndim != 1 or not ids.size or ids.dtype.kind not in 'iu' or np.any(ids < 0)
                or np.any(ids >= basis.N) or len(np.unique(ids)) != len(ids)):
            raise ValueError('Mask boundaries require unique valid integer DOFs.')
    if np.intersect1d(inner, outer).size:
        raise ValueError('Stress mask inner and outer boundaries must be disjoint.')
    shell = Basis(basis.mesh, basis.elem, elements=elements, mapping=basis.mapping, dofs=basis.dofs)
    adjacent = np.isin(basis.mesh.f2t, elements)
    boundary = np.flatnonzero(adjacent.sum(axis=0) == 1)
    boundary_dofs = basis.get_dofs(facets=boundary).all()
    if not np.array_equal(np.union1d(inner, outer), boundary_dofs):
        raise ValueError('Assign all and only the air-shell boundary DOFs to inner/outer mask values.')

    @BilinearForm
    def laplace(u, v, w):
        return dot(grad(u), grad(v))

    matrix = asm(laplace, shell)
    active = np.unique(shell.element_dofs)
    prescribed = np.zeros(basis.N)
    prescribed[inner] = 1.0
    fixed = np.union1d(np.union1d(inner, outer), np.setdiff1d(np.arange(basis.N), active))
    values = solve(*condense(matrix, np.zeros(basis.N), x=prescribed, D=fixed))
    free = np.setdiff1d(active, fixed)
    residual = matrix[free] @ values
    scale = np.linalg.norm(matrix.data) * np.linalg.norm(values)
    scaled = float(np.linalg.norm(residual) / scale) if scale else 0.0
    if not np.all(np.isfinite(values)):
        raise ValueError('Singular stress mask: every shell component needs boundary constraints.')
    return StressMask(basis, values, elements, scaled)


class WeightedStressEvaluator(MaxwellStressEvaluator):
    """Planar air-shell volume stress; mask=1 inside and 0 outside."""

    def evaluate(self, u, mask, *, center=(0.0, 0.0), convention='instantaneous', intorder=None):
        if self.geomtype != 'planar':
            raise NotImplementedError('Weighted stress currently supports planar geometry only.')
        if not isinstance(mask, StressMask):
            raise ValueError('Use an explicit harmonic_stress_mask result.')
        if (mask.basis.mesh is not self.basis.mesh or mask.basis.elem is not self.basis.elem
                or not np.array_equal(mask.basis.element_dofs, self.basis.element_dofs)):
            raise ValueError('Stress mask and magnetic field must use the same native mesh, element and DOFs.')
        u = scalar_coefficients(self.basis, u)
        scalar_coefficients(self.basis, mask.values)
        elements = _cell_ids(self.basis.mesh, mask.elements)
        if self.problem is not None:
            _check_air(self.problem, elements, self.permeability)
        if np.asarray(center).shape != (2,) or not np.all(np.isfinite(center)):
            raise ValueError('Provide a finite planar torque center.')
        basis = Basis(self.basis.mesh, self.basis.elem, elements=elements,
                       mapping=self.basis.mapping, dofs=self.basis.dofs, intorder=intorder)
        b = self.evaluator.at_quadrature(u, basis=basis)
        tensor = _stress_tensor(b, self.permeability, convention)
        gradient = basis.interpolate(mask.values).grad
        density = -np.einsum('ij...,j...->i...', tensor, gradient)
        weights = volume_weights(basis, self.geomtype, self.depth)
        force = np.sum(density * weights[None], axis=(1, 2))
        x = basis.global_coordinates() - np.asarray(center)[:, None, None]
        torque = float(np.sum(weights * (x[0] * density[1] - x[1] * density[0])))
        return StressResult(force, torque, float(np.sum(weights)))


@BilinearForm
def _planar_maxwell_fx(u, v, w):
    """
    Qx such that:

        Fx = u^T Qx u

    Maxwell stress in air:

        f = (1/mu0) * ((B.n) B - 0.5 * |B|^2 n)
    """
    gu = grad(u)
    gv = grad(v)

    Bx_u = gu[1]
    By_u = -gu[0]

    Bx_v = gv[1]
    By_v = -gv[0]

    nx = w.n[0]
    ny = w.n[1]

    fx = (
        0.5 * nx * Bx_u * Bx_v
        + 0.5 * ny * (Bx_u * By_v + By_u * Bx_v)
        - 0.5 * nx * By_u * By_v
    )

    return w.depth * fx / w.mu0



@BilinearForm
def _planar_maxwell_fy(u, v, w):
    gu = grad(u)
    gv = grad(v)

    Bx_u = gu[1]
    By_u = -gu[0]

    Bx_v = gv[1]
    By_v = -gv[0]

    nx = w.n[0]
    ny = w.n[1]

    fy = (
        0.5 * nx * (Bx_u * By_v + By_u * Bx_v)
        - 0.5 * ny * Bx_u * Bx_v
        + 0.5 * ny * By_u * By_v
    )

    return w.depth * fy / w.mu0



@BilinearForm
def _planar_maxwell_torque_z(u, v, w):
    """
    Tz = int_Gamma (x-cx)*fy - (y-cy)*fx ds
    """
    gu = grad(u)
    gv = grad(v)

    Bx_u = gu[1]
    By_u = -gu[0]

    Bx_v = gv[1]
    By_v = -gv[0]

    nx = w.n[0]
    ny = w.n[1]

    fx = (
        0.5 * nx * Bx_u * Bx_v
        + 0.5 * ny * (Bx_u * By_v + By_u * Bx_v)
        - 0.5 * nx * By_u * By_v
    ) / w.mu0

    fy = (
        0.5 * nx * (Bx_u * By_v + By_u * Bx_v)
        - 0.5 * ny * Bx_u * Bx_v
        + 0.5 * ny * By_u * By_v
    ) / w.mu0

    x = w.x[0] - w.cx
    y = w.x[1] - w.cy

    return w.depth * (x * fy - y * fx)



@dataclass
class AirgapMaxwellForcePostprocessor(Postprocessor):
    """
    Maxwell-stress force on a fixed contour in air.

    Output:
        {"Fx": ..., "Fy": ...}

    Assumptions:
        - planar Az formulation
        - contour/probe is in linear air/vacuum
        - contour/probe is fixed
        - material on the contour/probe is effectively mu0

    For time-harmonic peak phasors:
        time_average=True gives 0.5 * Re(u^H Q u)
    """
    facets: Any = None
    interior: bool = False
    mu0: float = MU0
    time_average: bool = False
    mode: str = "real"

    Qx: Any = field(default=None, init=False)
    Qy: Any = field(default=None, init=False)

    def prepare(self, problem):
        if problem.geomtype != "planar":
            raise NotImplementedError(
                "AirgapMaxwellForcePostprocessor is currently implemented "
                "only for planar problems."
            )

        fbasis = _make_probe_fbasis(
            problem,
            self.facets,
            interior=bool(self.interior),
        )

        depth = float(getattr(problem, "depth", 1.0))

        self.Qx = _planar_maxwell_fx.assemble(
            fbasis,
            mu0=float(self.mu0),
            depth=depth,
        )

        self.Qy = _planar_maxwell_fy.assemble(
            fbasis,
            mu0=float(self.mu0),
            depth=depth,
        )

        self.prepared = True
        return self

    def evaluate(self, u, problem=None):
        if self.Qx is None or self.Qy is None:
            raise RuntimeError(f"Postprocessor '{self.name}' is not prepared.")

        factor = 0.5 if self.time_average else 1.0

        Fx = _quadratic_value(
            self.Qx,
            u,
            mode=self.mode,
            factor=factor,
        )

        Fy = _quadratic_value(
            self.Qy,
            u,
            mode=self.mode,
            factor=factor,
        )

        return {
            "Fx": Fx,
            "Fy": Fy,
        }



@dataclass
class AirgapMaxwellTorquePostprocessor(QuadraticPostprocessor):
    """
    Maxwell-stress torque around center=(cx, cy) on a fixed air contour/probe.

    Tz = u^H Q_T u

    Assumptions:
        - planar Az formulation
        - contour/probe is in linear air/vacuum
        - contour/probe is fixed

    For time-harmonic peak phasors:
        set factor=0.5
    """
    facets: Any = None
    interior: bool = False
    center: tuple[float, float] = (0.0, 0.0)
    mu0: float = MU0

    def prepare(self, problem):
        if problem.geomtype != "planar":
            raise NotImplementedError(
                "AirgapMaxwellTorquePostprocessor is currently implemented "
                "only for planar problems."
            )

        fbasis = _make_probe_fbasis(
            problem,
            self.facets,
            interior=bool(self.interior),
        )

        depth = float(getattr(problem, "depth", 1.0))

        self.matrix = _planar_maxwell_torque_z.assemble(
            fbasis,
            mu0=float(self.mu0),
            depth=depth,
            cx=float(self.center[0]),
            cy=float(self.center[1]),
        )

        self.prepared = True
        return self

