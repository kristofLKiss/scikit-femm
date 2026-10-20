"""Real stationary Poisson problem with material labels and ideal conductors."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components
from skfem import Basis, FacetBasis, MeshQuad, ElementTriP1, ElementTriP2, ElementQuad1, ElementQuad2, asm

from ...core import LengthUnit, FemmFields
from ...mesh.problem import skFemProblem, get_si
from ...post.scalar import volume_weights
from ...solvers.linear import solve_linear_system
from .materials import ElectrostaticMaterial, real_array, readonly, validate_permittivity
from .boundaries import (
    ElectrostaticDirichletModel, ElectrostaticNeumannModel,
    ElectrostaticRobinModel, FloatingConductorModel,
)
from .forms import dielectric_stiffness, charge_load, robin_stiffness


def data_at(value, points, *, elements=None, total_elements=None):
    value = value(points) if callable(value) else value
    array = real_array(value, 'Static source/boundary data')
    shape = points.shape[1:]
    if array.ndim == 0:
        return np.full(shape, float(array))
    if array.shape == shape:
        return array.copy()
    if elements is not None and array.ndim == 1:
        if array.shape == (total_elements,):
            array = array[elements]
        if array.shape == (len(elements),):
            return np.broadcast_to(array[:, None], shape).copy()
    raise ValueError(f'Static data must be scalar or match evaluation shape {shape}.')


def identifiers(values, upper, name):
    array = np.asarray(values)
    if (array.ndim != 1 or array.dtype.kind not in 'iu' or np.any(array < 0)
            or np.any(array >= upper) or len(np.unique(array)) != len(array)):
        raise ValueError(f'{name} must be unique valid integer identifiers.')
    return array


@dataclass(frozen=True)
class ElectrostaticBoundaryData:
    kind: str
    facets: np.ndarray
    dofs: np.ndarray
    values: np.ndarray
    weights: np.ndarray
    alpha: np.ndarray | None = None


@dataclass(frozen=True)
class ElectrostaticSolution:
    system: 'ElectrostaticSystem'
    potential: np.ndarray
    native_reactions: np.ndarray
    conductor_potentials: dict[str, float]
    conductor_charges: dict[str, float]
    scaled_free_residual: float
    charge_balance: float


@dataclass(frozen=True)
class ElectrostaticSystem:
    basis: Basis
    geomtype: str
    depth: float
    matrix: csr_matrix
    rhs: np.ndarray
    permittivity: np.ndarray
    charge_density: np.ndarray
    material_elements: dict[str, np.ndarray]
    boundaries: dict[str, ElectrostaticBoundaryData]
    intorder: int

    def solve(self, *, gauges=None, residual_tolerance=1e-10):
        n = self.basis.N
        representatives = np.arange(n)
        fixed, floating, robin_anchors = {}, {}, []
        for name, boundary in self.boundaries.items():
            if boundary.kind == 'dirichlet':
                for dof, value in zip(boundary.dofs, boundary.values):
                    if dof in fixed and abs(fixed[dof]-value) > 128*np.finfo(float).eps*max(abs(value), abs(fixed[dof])):
                        raise ValueError('Conflicting Dirichlet potentials at a shared node.')
                    fixed[int(dof)] = float(value)
            elif boundary.kind == 'floating':
                floating[name] = boundary.dofs
            elif boundary.kind == 'robin' and np.any(boundary.alpha > 0):
                robin_anchors.extend(boundary.dofs)
        used = set(fixed)
        for dofs in floating.values():
            if used.intersection(map(int, dofs)):
                raise ValueError('Independent fixed/floating conductors must not touch or overlap.')
            used.update(map(int, dofs))
            representatives[dofs] = dofs[0]
        _, index_map = np.unique(representatives, return_inverse=True)
        p = coo_matrix((np.ones(n), (np.arange(n), index_map)), shape=(n, int(index_map.max())+1)).tocsr()
        matrix = (p.T @ self.matrix @ p).tocsr()
        rhs = np.asarray(p.T @ self.rhs)
        for name, dofs in floating.items():
            rhs[index_map[dofs[0]]] += float(self.boundaries[name].values)
        prescribed = {int(index_map[dof]): value for dof, value in fixed.items()}
        _, labels = connected_components(matrix, directed=False)
        anchor_ids = list(prescribed) + list(index_map[np.array(robin_anchors, dtype=int)])
        anchored = set(labels[anchor_ids])
        gauge_map = {}
        for dof, value in (gauges or {}).items():
            identifiers(np.asarray([dof]), n, 'Gauge DOFs')
            value = real_array(value, 'Gauge potential')
            if value.ndim:
                raise ValueError('Gauge potential must be scalar.')
            reduced = int(index_map[dof])
            label = labels[reduced]
            if label in anchored or label in gauge_map:
                raise ValueError('Supply exactly one gauge per unanchored component only.')
            gauge_map[label] = (reduced, float(value))
        for label in np.unique(labels):
            if label in anchored:
                continue
            selected = labels == label
            load = rhs[selected]
            tolerance = 128*np.finfo(float).eps*int(np.sum(selected))*np.sum(abs(load))
            if abs(np.sum(load)) > tolerance:
                raise ValueError('Incompatible charge/normal flux on a pure-Neumann component; a gauge cannot absorb charge.')
            if label not in gauge_map:
                raise ValueError('Pure-Neumann component requires an explicit potential gauge.')
            dof, value = gauge_map[label]
            prescribed[dof] = value
        linear = solve_linear_system(matrix, rhs, prescribed=prescribed, residual_tolerance=residual_tolerance)
        potential = readonly(p @ linear.solution)
        reactions = readonly(self.matrix @ potential-self.rhs)
        potentials, charges = {}, {}
        fixed_counts = np.zeros(n, dtype=int)
        for boundary in self.boundaries.values():
            if boundary.kind == 'dirichlet':
                fixed_counts[boundary.dofs] += 1
        normal_flux = 0.0
        for name, boundary in self.boundaries.items():
            if boundary.kind in ('dirichlet', 'floating'):
                values = potential[boundary.dofs]
                scale = float(np.max(abs(values)))
                if np.ptp(values) <= 128*np.finfo(float).eps*scale:
                    potentials[name] = float(values[0])
                if boundary.kind == 'floating' or np.all(fixed_counts[boundary.dofs] == 1):
                    charges[name] = float(np.sum(reactions[boundary.dofs]))
            elif boundary.kind == 'neumann':
                normal_flux += float(np.sum(boundary.weights*boundary.values))
            elif boundary.kind == 'robin':
                fb = FacetBasis(self.basis.mesh, self.basis.elem, facets=boundary.facets,
                                 mapping=self.basis.mapping, dofs=self.basis.dofs, intorder=self.intorder)
                normal_flux += float(np.sum(boundary.weights*(boundary.alpha*np.asarray(fb.interpolate(potential))-boundary.values)))
        constrained = np.array(sorted(used), dtype=int)
        weights = volume_weights(self.basis, self.geomtype, self.depth)
        balance = float(np.sum(reactions[constrained])+np.sum(weights*self.charge_density)-normal_flux)
        return ElectrostaticSolution(self, potential, reactions, potentials, charges,
                                     linear.scaled_free_residual, balance)


class ElectrostaticProblem(skFemProblem):
    """Stationary facade reusing existing geometry/meshing, with its own solve API.

    In-memory meshes use SI coordinates. CAD nodes use the declared LengthUnit.
    Use solve(), not the legacy frequency/time Solver.
    """
    def __init__(self, mesh=None, element=None, *, geomtype='planar', depth=1.0,
                 unit=LengthUnit.METERS, polyord=1, mesh_file='electrostatic.msh'):
        super().__init__(mesh_file=mesh_file)
        self.define_problem(unit=unit, geomtype=geomtype, depth=depth, polyord=polyord)
        if mesh is not None:
            self.skmesh = mesh
            self.elemtype = element if element is not None else self._element(isinstance(mesh, MeshQuad), polyord)
        elif element is not None:
            self.elemtype = element

    @staticmethod
    def _element(quad, order):
        if order not in (1, 2):
            raise ValueError('Electrostatic FE order must be 1 or 2.')
        return (ElementQuad1(), ElementQuad2())[order-1] if quad else (ElementTriP1(), ElementTriP2())[order-1]

    def define_problem(self, *, unit=LengthUnit.METERS, geomtype='planar', depth=1.0, polyord=1):
        if geomtype not in ('planar', 'axi'):
            raise ValueError("Geometry must be 'planar' or 'axi'.")
        self.unit = get_si(unit)
        self.depth = float(real_array(depth, 'Depth'))*self.unit
        if not np.isfinite(self.depth) or self.depth <= 0:
            raise ValueError('Depth must be positive and finite.')
        self.geomtype, self.polyord = geomtype, polyord
        self.field, self.domain, self.dtype = FemmFields.ELECTROSTATIC, 'static', float
        self.elemtype = self._element(isinstance(self.skmesh, MeshQuad), polyord)

    def _requires_complex(self):
        return False

    def assemble(self, *, voltages=None, intorder=None):
        if self.domain != 'static':
            raise ValueError('ElectrostaticProblem is stationary; EQS frequency/time needs a separate formulation.')
        if self.skmesh is None:
            raise ValueError('Create or assign a mesh before electrostatic assembly.')
        mesh = self.skmesh
        allowed = (ElementQuad1, ElementQuad2) if isinstance(mesh, MeshQuad) else (ElementTriP1, ElementTriP2)
        if type(self.elemtype) not in allowed:
            raise ValueError('Use a matching scalar P1/P2 triangle or Q1/Q2 quadrilateral element.')
        if intorder is None:
            intorder = 2*self.elemtype.maxdeg+2
        basis = Basis(mesh, self.elemtype, intorder=intorder)
        if mesh.dim() != 2 or np.unique(basis.element_dofs).size != basis.N:
            raise ValueError('Use a complete scalar 2D mesh without unused FE DOFs.')
        weights = volume_weights(basis, self.geomtype, self.depth)
        metric = weights/basis.dx
        assigned = np.zeros(mesh.nelements, dtype=int)
        tensors = np.zeros((mesh.nelements, 2, 2))
        density = np.zeros_like(basis.dx)
        material_elements = {}
        for name, material in self.materials.items():
            if not isinstance(material, ElectrostaticMaterial) or name not in (mesh.subdomains or {}):
                raise ValueError(f'Material {name!r} needs an ElectrostaticMaterial and a named subdomain.')
            model = material.constitutive_model
            if not model.is_linear or model.is_history_dependent:
                raise ValueError('This stationary milestone supports history-free laws linear in V only.')
            cells = identifiers(mesh.subdomains[name], mesh.nelements, 'Material cells')
            if not len(cells):
                raise ValueError('Electrostatic material subdomains must not be empty.')
            assigned[cells] += 1
            tensors[cells] = validate_permittivity(model.permittivity(n_elements=len(cells), **self._gather_fields(material, cells)), len(cells))
            local = basis.with_elements(cells)
            source = self.material_runtime.get(name, {}).get('charge_density', material.charge_density)
            density[cells] = data_at(source, np.asarray(local.global_coordinates()), elements=cells, total_elements=mesh.nelements)
            material_elements[name] = readonly(cells)
        if np.any(assigned != 1):
            raise ValueError('Every dielectric element must belong to exactly one material.')
        matrix = asm(dielectric_stiffness, basis, metric=metric, epsilon=tensors.transpose(1, 2, 0)[:, :, :, None])
        rhs = asm(charge_load, basis, metric=metric, density=density)
        boundary_data, occupied_facets = {}, set()
        voltages = dict(voltages or {})
        if any(name not in self.boundaries or not isinstance(self.boundaries[name].model, ElectrostaticDirichletModel)
               for name in voltages):
            raise ValueError('Voltage overrides must name fixed-potential boundaries.')
        for name, boundary in self.boundaries.items():
            facets = identifiers(mesh.normalize_facets(name), mesh.nfacets, 'Boundary facets')
            if not len(facets) or np.any(mesh.f2t[1, facets] >= 0):
                raise ValueError('Electrostatic boundary labels must select true exterior facets.')
            if occupied_facets.intersection(map(int, facets)):
                raise ValueError('Boundary conditions must not overlap on a facet.')
            occupied_facets.update(map(int, facets))
            fb = FacetBasis(mesh, self.elemtype, facets=facets, mapping=basis.mapping, dofs=basis.dofs, intorder=intorder)
            surface_weights = volume_weights(fb, self.geomtype, self.depth)
            surface_metric = surface_weights/fb.dx
            dofs = basis.get_dofs(facets=facets).all()
            points = np.asarray(fb.global_coordinates())
            model, alpha = boundary.model, None
            if isinstance(model, ElectrostaticDirichletModel):
                kind = 'dirichlet'
                values = data_at(voltages.get(name, model.potential), basis.doflocs[:, dofs])
            elif isinstance(model, FloatingConductorModel):
                kind, values = 'floating', real_array(model.charge, 'Conductor charge')
                if values.ndim:
                    raise ValueError('Prescribed conductor charge must be scalar.')
                if np.sum(surface_weights) <= 0:
                    raise ValueError('Floating conductor needs a positive-measure boundary, not the symmetry axis alone.')
            elif isinstance(model, ElectrostaticNeumannModel):
                kind = 'neumann'
                values = data_at(model.normal_displacement, points)
                rhs -= asm(charge_load, fb, metric=surface_metric, density=values)
            elif isinstance(model, ElectrostaticRobinModel):
                kind = 'robin'
                alpha, values = data_at(model.alpha, points), data_at(model.source, points)
                if np.any(alpha < 0):
                    raise ValueError('Coercive electrostatic Robin alpha must be nonnegative.')
                matrix += asm(robin_stiffness, fb, metric=surface_metric, alpha=alpha)
                rhs += asm(charge_load, fb, metric=surface_metric, density=values)
            else:
                raise ValueError('Unsupported electrostatic boundary model.')
            boundary_data[name] = ElectrostaticBoundaryData(kind, readonly(facets), readonly(dofs),
                readonly(values), readonly(surface_weights), None if alpha is None else readonly(alpha))
        return ElectrostaticSystem(basis, self.geomtype, self.depth, matrix.tocsr(), readonly(rhs),
            readonly(tensors), readonly(density), material_elements, boundary_data, intorder)

    def solve(self, *, gauges=None, voltages=None, intorder=None, residual_tolerance=1e-10):
        return self.assemble(voltages=voltages, intorder=intorder).solve(gauges=gauges, residual_tolerance=residual_tolerance)
