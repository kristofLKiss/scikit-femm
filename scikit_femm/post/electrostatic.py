"""Stationary V/E/D, dielectric energy, conservative charge and capacitance."""

from dataclasses import dataclass, replace

import numpy as np
from skfem import FacetBasis

from .scalar import ScalarFieldEvaluator, volume_weights


def _readonly(values):
    array = np.array(values, copy=True)
    array.setflags(write=False)
    return array


class ElectrostaticPostprocessor:
    """Postprocess a solved material snapshot; no mutable problem fields read."""
    def __init__(self, solution):
        self.solution, self.system = solution, solution.system
        self.evaluator = ScalarFieldEvaluator(self.system.basis, geomtype=self.system.geomtype, depth=self.system.depth)

    def at_points(self, points, *, cells=None):
        data = self.evaluator.at_points(self.solution.potential, points, cells=cells)
        electric = -data['gradient']
        displacement = np.einsum('nij,jn->in', self.system.permittivity[data['cells']], electric)
        return {'points': data['points'], 'cells': data['cells'], 'V': data['value'], 'E': electric,
                'D': displacement, 'energy_density': 0.5*np.sum(electric*displacement, axis=0)}

    def _cells(self, materials):
        if materials is None:
            return np.arange(self.system.basis.mesh.nelements)
        if len(set(materials)) != len(materials):
            raise ValueError('Duplicate material selection would double count an integral.')
        if any(name not in self.system.material_elements for name in materials):
            raise KeyError('Unknown electrostatic material selection.')
        return np.concatenate([self.system.material_elements[name] for name in materials]) if materials else np.empty(0, dtype=int)

    def at_quadrature(self, *, materials=None):
        cells = self._cells(materials)
        basis = self.system.basis.with_elements(cells)
        value = basis.interpolate(self.solution.potential)
        electric = -value.grad
        displacement = np.einsum('nij,jnq->inq', self.system.permittivity[cells], electric)
        return {'points': np.asarray(basis.global_coordinates()), 'V': np.asarray(value), 'E': electric,
                'D': displacement, 'energy_density': 0.5*np.sum(electric*displacement, axis=0),
                'weights': volume_weights(basis, self.system.geomtype, self.system.depth)}

    def energy(self, *, materials=None):
        data = self.at_quadrature(materials=materials)
        return float(np.sum(data['energy_density']*data['weights']))

    def volume_charge(self, *, materials=None):
        cells = self._cells(materials)
        weights = volume_weights(self.system.basis, self.system.geomtype, self.system.depth)
        return float(np.sum(weights[cells]*self.system.charge_density[cells]))

    def boundary_fields(self, boundary):
        if isinstance(boundary, str):
            if boundary in self.system.boundaries:
                facets = self.system.boundaries[boundary].facets
            else:
                facets = self.system.basis.mesh.normalize_facets(boundary)
        else:
            facets = self.system.basis.mesh.normalize_facets(boundary)
        mesh = self.system.basis.mesh
        facets = np.asarray(facets)
        if (facets.ndim != 1 or not len(facets) or facets.dtype.kind not in 'iu' or np.any(facets < 0)
                or np.any(facets >= mesh.nfacets) or len(np.unique(facets)) != len(facets)
                or np.any(mesh.f2t[1, facets] >= 0)):
            raise ValueError('Boundary flux requires unique valid exterior facets; interior traces need an explicit side adapter.')
        basis = self.system.basis
        fb = FacetBasis(mesh, basis.elem, facets=facets, mapping=basis.mapping, dofs=basis.dofs, intorder=self.system.intorder)
        value = fb.interpolate(self.solution.potential)
        electric = -value.grad
        displacement = np.einsum('nij,jnq->inq', self.system.permittivity[fb.tind], electric)
        normal = np.asarray(fb.normals)
        return {'points': np.asarray(fb.global_coordinates()), 'V': np.asarray(value), 'E': electric,
                'D': displacement, 'normal': normal,
                'normal_displacement': np.sum(displacement*normal, axis=0),
                'weights': volume_weights(fb, self.system.geomtype, self.system.depth)}

    def boundary_flux(self, boundary):
        data = self.boundary_fields(boundary)
        return float(np.sum(data['weights']*data['normal_displacement']))

    def charge(self, boundary, *, method='reaction'):
        if method == 'flux':
            return -self.boundary_flux(boundary)
        if method != 'reaction':
            raise ValueError("Charge method must be 'reaction' or 'flux'.")
        if boundary not in self.solution.conductor_charges:
            raise ValueError('Reaction charge needs a fixed/floating boundary with unambiguous DOFs; combine shared electrode labels or use flux.')
        return self.solution.conductor_charges[boundary]

    def _capacitor(self, high, low):
        if high == low or high not in self.solution.conductor_potentials or low not in self.solution.conductor_potentials:
            raise ValueError('Capacitance needs two distinct equipotential electrodes.')
        if np.any(self.system.charge_density != 0):
            raise ValueError('Capacitance requires a charge-free dielectric volume.')
        for name, boundary in self.system.boundaries.items():
            if boundary.kind == 'dirichlet' and name not in (high, low):
                raise ValueError('Use a capacitance matrix for additional voltage electrodes.')
            if boundary.kind == 'floating' and float(boundary.values) != 0:
                raise ValueError('Capacitance cannot include a separately charged floating conductor.')
            if boundary.kind in ('neumann', 'robin') and (np.any(boundary.values != 0)
                    or boundary.alpha is not None and np.any(boundary.alpha != 0)):
                raise ValueError('Remaining capacitor boundaries must be homogeneously insulating.')
        difference = self.solution.conductor_potentials[high]-self.solution.conductor_potentials[low]
        if difference == 0:
            raise ValueError('Capacitance needs a nonzero voltage difference.')
        return difference

    def capacitance(self, high, low, *, method='reaction'):
        difference = self._capacitor(high, low)
        if method == 'energy':
            return 2*self.energy()/difference**2
        return self.charge(high, method=method)/difference


@dataclass(frozen=True)
class CapacitanceMatrixResult:
    conductors: tuple[str, ...]
    matrix: np.ndarray
    relative_symmetry_error: float
    relative_row_sum_error: float


def capacitance_matrix(problem, conductors, *, intorder=None):
    """Maxwell C matrix from unit-voltage solves on one immutable assembly.

    Supply all fixed-voltage electrode names; remaining boundaries must be
    insulating, and volumes charge-free. No problem boundary/state mutation.
    """
    conductors = tuple(conductors)
    if len(conductors) < 2 or len(set(conductors)) != len(conductors):
        raise ValueError('Name at least two distinct voltage conductors.')
    system = problem.assemble(intorder=intorder)
    fixed = {name for name, data in system.boundaries.items() if data.kind == 'dirichlet'}
    if set(conductors) != fixed or np.any(system.charge_density != 0):
        raise ValueError('Capacitance matrix requires all voltage electrodes and a charge-free volume.')
    used = set()
    for name, boundary in system.boundaries.items():
        if boundary.kind == 'dirichlet':
            if used.intersection(map(int, boundary.dofs)):
                raise ValueError('Independent capacitance electrodes must not share DOFs.')
            used.update(map(int, boundary.dofs))
        elif boundary.kind == 'floating' or np.any(boundary.values != 0) or boundary.alpha is not None and np.any(boundary.alpha != 0):
            raise ValueError('Other capacitance-matrix boundaries must be homogeneously insulating.')
    matrix = np.zeros((len(conductors), len(conductors)))
    for column, excited in enumerate(conductors):
        boundaries = dict(system.boundaries)
        for name in conductors:
            data = boundaries[name]
            boundaries[name] = replace(data, values=_readonly(np.full(len(data.dofs), float(name == excited))))
        result = replace(system, boundaries=boundaries).solve()
        matrix[:, column] = [result.conductor_charges[name] for name in conductors]
    norm = float(np.linalg.norm(matrix))
    symmetry = float(np.linalg.norm(matrix-matrix.T)/norm) if norm else 0.0
    rows = float(np.linalg.norm(matrix.sum(axis=1))/(norm*np.sqrt(len(conductors)))) if norm else 0.0
    return CapacitanceMatrixResult(conductors, _readonly(matrix), symmetry, rows)
