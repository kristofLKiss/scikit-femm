"""Harmonic and backward-Euler conduction/displacement scalar potentials."""

from dataclasses import dataclass
from inspect import signature

import numpy as np
from skfem import Basis, FacetBasis, BilinearForm, LinearForm, MeshQuad

from ...post.scalar import volume_weights
from ...solvers.potential import solve_potential_constraints
from .problem import ElectrostaticProblem, ElectrostaticBoundaryData, identifiers
from .materials import readonly, real_array
from .boundaries import ElectrostaticDirichletModel
from .eqs_boundaries import EQSNeumannModel, EQSFloatingConductorModel, EQSRobinModel
from .eqs_materials import EQSMaterial, tensor_array
from .forms import dielectric_stiffness, charge_load, robin_stiffness


def eqs_data(value, points, step_value, *, cells=None, total=None, real=False):
    """Callbacks accept (points, step_value) or (points); internal errors propagate."""
    if callable(value):
        try:
            signature(value).bind(points, step_value)
        except TypeError:
            value = value(points)
        else:
            value = value(points, step_value)
    array = np.asarray(value)
    if array.dtype.kind not in ('fiu' if real else 'fciu') or not np.all(np.isfinite(array)):
        raise ValueError('EQS data must be finite numeric values (real for a transient).')
    shape = points.shape[1:]
    if array.ndim == 0:
        return np.full(shape, array.item())
    if array.shape == shape:
        return array.copy()
    if cells is not None and array.ndim == 1:
        if array.shape == (total,):
            array = array[cells]
        if array.shape == (len(cells),):
            return np.broadcast_to(array[:, None], shape).copy()
    raise ValueError(f'EQS data must be scalar or match evaluation shape {shape}.')


@dataclass(frozen=True)
class EQSSystem:
    basis: Basis
    geomtype: str
    depth: float
    permittivity: np.ndarray
    conductivity: np.ndarray
    dielectric_matrix: object
    conduction_matrix: object
    boundary_matrix: object
    rhs: np.ndarray
    current_density: np.ndarray
    material_elements: dict
    boundaries: dict
    intorder: int
    omega: float | None
    time: float
    dispersive: bool = False

    def jacobian(self, potential=None, *, dt=None):
        """Exact frozen conduction/displacement operator, complex or BE real."""
        if self.omega is not None:
            return (self.conduction_matrix+self.boundary_matrix+1j*self.omega*self.dielectric_matrix).tocsr()
        if dt is None or not np.isfinite(dt) or dt <= 0:
            raise ValueError('Transient Jacobian requires positive finite dt.')
        return (self.conduction_matrix+self.boundary_matrix+self.dielectric_matrix/dt).tocsr()

    def residual(self, potential, *, previous=None, dt=None):
        value = np.asarray(potential)
        if value.shape != self.rhs.shape or not np.all(np.isfinite(value)):
            raise ValueError('Potential must be finite and match the native basis.')
        matrix = self.jacobian(dt=dt)
        rhs = self.rhs
        if self.omega is None:
            if previous is None or np.shape(previous) != value.shape or not np.all(np.isfinite(previous)):
                raise ValueError('Transient residual requires a finite previous potential.')
            rhs = rhs+self.dielectric_matrix @ previous/dt
        return matrix @ value-rhs

    def solve(self, *, previous=None, dt=None, gauges=None, residual_tolerance=1e-10,
              nonlinear_method='direct', initial_solution=None):
        if self.omega is not None:
            if previous is not None or dt is not None:
                raise ValueError('Harmonic solves do not accept time history.')
            matrix = self.jacobian()
            rhs = self.rhs
        else:
            if (previous is None or dt is None or not np.isfinite(dt) or dt <= 0
                    or np.shape(previous) != (self.basis.N,) or not np.all(np.isfinite(previous))
                    or np.iscomplexobj(previous)):
                raise ValueError('Backward Euler requires a finite real previous vector and positive dt.')
            matrix = self.jacobian(dt=dt)
            rhs = self.rhs+self.dielectric_matrix @ previous/dt
        result = solve_potential_constraints(matrix, rhs, self.boundaries, gauges=gauges,
            residual_tolerance=residual_tolerance, nonlinear_method=nonlinear_method,
            initial_solution=initial_solution)
        v = result.potential
        normal_flux = 0.
        for boundary in self.boundaries.values():
            if boundary.kind == 'neumann':
                normal_flux += np.sum(boundary.weights*boundary.values)
            elif boundary.kind == 'robin':
                fb = FacetBasis(self.basis.mesh, self.basis.elem, facets=boundary.facets,
                    mapping=self.basis.mapping, dofs=self.basis.dofs, intorder=self.intorder)
                normal_flux += np.sum(boundary.weights*(boundary.alpha*np.asarray(fb.interpolate(v))-boundary.values))
        weights = volume_weights(self.basis, self.geomtype, self.depth)
        balance = np.sum(result.reactions[result.constrained_dofs])+np.sum(weights*self.current_density)-normal_flux
        return EQSSolution(self, v, readonly(self.dielectric_matrix @ v), result.reactions,
            result.conductor_potentials, result.conductor_reactions, result.scaled_free_residual,
            np.asarray(balance).item(), None if previous is None else readonly(previous), dt,
            result.nonlinear_report)


@dataclass(frozen=True)
class EQSSolution:
    system: EQSSystem
    potential: np.ndarray
    nodal_charge: np.ndarray
    native_reactions: np.ndarray
    conductor_potentials: dict
    conductor_currents: dict
    scaled_free_residual: float
    current_balance: complex | float
    previous_potential: np.ndarray | None = None
    dt: float | None = None
    nonlinear_report: dict | None = None


@dataclass(frozen=True)
class EQSTransientResult:
    times: np.ndarray
    initial_potential: np.ndarray
    steps: tuple

    @property
    def potentials(self):
        return readonly(np.vstack([self.initial_potential]+[step.potential for step in self.steps]))


class EQSProblem(ElectrostaticProblem):
    """Material-label geometry facade; explicit frequency and transient solves.

    Frequency callbacks receive angular frequency; transient callbacks receive
    time. No magnetic/thermal Solver or frequency-dependent Poisson is involved.
    """

    def assemble(self, *, omega=None, time=0., voltages=None, intorder=None):
        if omega is not None and (not np.isscalar(omega) or not np.isfinite(omega) or omega < 0):
            raise ValueError('Angular frequency must be nonnegative and finite.')
        if not np.isfinite(time):
            raise ValueError('Time must be finite.')
        if self.skmesh is None:
            raise ValueError('Create or assign a mesh before EQS assembly.')
        mesh = self.skmesh
        # Same supported scalar elements as stationary electrostatics.
        expected = (type(self._element(isinstance(mesh, MeshQuad), 1)), type(self._element(isinstance(mesh, MeshQuad), 2)))
        if type(self.elemtype) not in expected or mesh.dim() != 2:
            raise ValueError('Use matching P1/P2 triangle or Q1/Q2 quadrilateral elements.')
        intorder = 2*self.elemtype.maxdeg+2 if intorder is None else intorder
        basis = Basis(mesh, self.elemtype, intorder=intorder)
        if np.unique(basis.element_dofs).size != basis.N:
            raise ValueError('Use a complete scalar mesh without unused DOFs.')
        weights = volume_weights(basis, self.geomtype, self.depth)
        metric, real = weights/basis.dx, omega is None
        dtype = float if real else complex
        epsilon = np.zeros((mesh.nelements, 2, 2), dtype=dtype)
        sigma = np.zeros((mesh.nelements, 2, 2))
        density = np.zeros_like(basis.dx, dtype=dtype)
        assigned, material_elements = np.zeros(mesh.nelements, dtype=int), {}
        step_value = time if real else omega
        for name, material in self.materials.items():
            if not isinstance(material, EQSMaterial) or name not in (mesh.subdomains or {}):
                raise ValueError(f'EQS material {name!r} needs a named subdomain and EQSMaterial.')
            model = material.constitutive_model
            if not model.is_linear or model.is_history_dependent or (real and model.is_dispersive):
                raise ValueError('Use a linear memoryless model; dispersive polarization is frequency-only.')
            cells = identifiers(mesh.subdomains[name], mesh.nelements, 'Material cells')
            if not len(cells):
                raise ValueError('EQS material subdomains must not be empty.')
            assigned[cells] += 1
            fields = self._gather_fields(material, cells)
            eps = tensor_array(model.permittivity(n_elements=len(cells), omega=omega or 0., **fields),
                len(cells), 'Absolute permittivity', positive=True, complex_allowed=True)
            if real and np.any(eps.imag != 0):
                raise ValueError('Complex permittivity needs a polarization state law in time domain.')
            epsilon[cells] = eps.real if real else eps
            sigma[cells] = tensor_array(model.conductivity(n_elements=len(cells), **fields), len(cells), 'Conductivity')
            local = basis.with_elements(cells)
            source = self.material_runtime.get(name, {}).get('current_density', material.current_density)
            density[cells] = eqs_data(source, np.asarray(local.global_coordinates()), step_value,
                                     cells=cells, total=mesh.nelements, real=real)
            material_elements[name] = readonly(cells)
        if np.any(assigned != 1):
            raise ValueError('Every EQS element must belong to exactly one material.')
        stiffness = BilinearForm(dielectric_stiffness.form, dtype=dtype)
        load = LinearForm(charge_load.form, dtype=dtype)
        robin = BilinearForm(robin_stiffness.form, dtype=dtype)
        ke = stiffness.assemble(basis, metric=metric, epsilon=epsilon.transpose(1, 2, 0)[:, :, :, None])
        ks = stiffness.assemble(basis, metric=metric, epsilon=sigma.transpose(1, 2, 0)[:, :, :, None])
        kb = 0*ke
        rhs = load.assemble(basis, metric=metric, density=density)
        boundaries, occupied = {}, set()
        voltages = dict(voltages or {})
        if any(name not in self.boundaries or not isinstance(self.boundaries[name].model, ElectrostaticDirichletModel) for name in voltages):
            raise ValueError('Voltage overrides must name fixed-potential boundaries.')
        for name, boundary in self.boundaries.items():
            facets = identifiers(mesh.normalize_facets(name), mesh.nfacets, 'Boundary facets')
            if not len(facets) or np.any(mesh.f2t[1, facets] >= 0) or occupied.intersection(map(int, facets)):
                raise ValueError('EQS boundaries require disjoint true exterior facets.')
            occupied.update(map(int, facets))
            fb = FacetBasis(mesh, self.elemtype, facets=facets, mapping=basis.mapping, dofs=basis.dofs, intorder=intorder)
            sw = volume_weights(fb, self.geomtype, self.depth)
            dofs, points = basis.get_dofs(facets=facets).all(), np.asarray(fb.global_coordinates())
            model, alpha = boundary.model, None
            if isinstance(model, ElectrostaticDirichletModel):
                kind = 'dirichlet'
                values = eqs_data(voltages.get(name, model.potential), basis.doflocs[:, dofs], step_value, real=real)
            elif isinstance(model, EQSFloatingConductorModel):
                kind = 'floating'
                values = eqs_data(model.current, np.zeros((2,)), step_value, real=real)
                if np.sum(sw) <= 0:
                    raise ValueError('Floating conductor requires positive boundary measure.')
            elif isinstance(model, EQSNeumannModel):
                kind = 'neumann'
                values = eqs_data(model.normal_current, points, step_value, real=real)
                rhs -= load.assemble(fb, metric=sw/fb.dx, density=values)
            elif isinstance(model, EQSRobinModel):
                kind = 'robin'
                alpha = eqs_data(model.conductance, points, step_value, real=True)
                values = eqs_data(model.source, points, step_value, real=real)
                if np.any(alpha < 0):
                    raise ValueError('EQS Robin conductance must be nonnegative.')
                kb += robin.assemble(fb, metric=sw/fb.dx, alpha=alpha)
                rhs += load.assemble(fb, metric=sw/fb.dx, density=values)
            else:
                raise ValueError('Use EQS current boundaries; electrostatic displacement/charge data have different units.')
            boundaries[name] = ElectrostaticBoundaryData(kind, readonly(facets), readonly(dofs),
                readonly(values), readonly(sw), None if alpha is None else readonly(alpha))
        return EQSSystem(basis, self.geomtype, self.depth, readonly(epsilon), readonly(sigma),
            ke.tocsr(), ks.tocsr(), kb.tocsr(), readonly(rhs), readonly(density), material_elements,
            boundaries, intorder, omega, float(time),
            any(material.constitutive_model.is_dispersive for material in self.materials.values()))

    def solve(self, **kwargs):
        raise ValueError('Choose solve_frequency(omega=...) or solve_transient(times=..., initial_solution=...).')

    def solve_frequency(self, omega, *, voltages=None, gauges=None, intorder=None, residual_tolerance=1e-10,
                        nonlinear_method='direct', initial_solution=None):
        return self.assemble(omega=omega, voltages=voltages, intorder=intorder).solve(
            gauges=gauges, residual_tolerance=residual_tolerance,
            nonlinear_method=nonlinear_method, initial_solution=initial_solution)

    def solve_transient(self, times, initial_solution, *, gauges=None, intorder=None, residual_tolerance=1e-10,
                        nonlinear_method='direct'):
        times = real_array(times, 'Times')
        if times.ndim != 1 or len(times) < 2 or np.any(np.diff(times) <= 0):
            raise ValueError('Use at least two finite increasing times.')
        initial = real_array(initial_solution, 'Initial potential')
        first = self.assemble(time=times[0], intorder=intorder)
        if initial.shape != (first.basis.N,):
            raise ValueError('Initial potential must match the FE basis.')
        for boundary in first.boundaries.values():
            values = initial[boundary.dofs]
            target = boundary.values if boundary.kind == 'dirichlet' else values[0]
            if boundary.kind in ('dirichlet', 'floating') and not np.allclose(values, target,
                    rtol=128*np.finfo(float).eps, atol=128*np.finfo(float).eps*max(np.max(abs(values)), np.max(abs(target)))):
                raise ValueError('Initial potential must satisfy fixed and equipotential conductor traces.')
        previous, steps = initial.copy(), []
        for k in range(1, len(times)):
            system = self.assemble(time=times[k], intorder=intorder)
            if not np.array_equal(first.permittivity, system.permittivity) or not np.array_equal(first.conductivity, system.conductivity):
                raise ValueError('Transient epsilon/sigma must be time-independent; polarization/parameter evolution needs a separate law.')
            step = system.solve(previous=previous, dt=float(times[k]-times[k-1]),
                gauges=gauges, residual_tolerance=residual_tolerance,
                nonlinear_method=nonlinear_method, initial_solution=previous if nonlinear_method == 'newton' else None)
            steps.append(step)
            previous = step.potential
        return EQSTransientResult(readonly(times), readonly(initial), tuple(steps))
