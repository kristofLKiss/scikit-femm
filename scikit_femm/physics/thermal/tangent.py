"""Sparse thermal P0-temperature chain rules, including nonlinear boundaries."""
import numpy as np
from scipy.sparse import csr_matrix
from skfem import Basis
from ...mesh.conforming import straight_facet_basis as FacetBasis

from ...solvers.tangents import element_matrix, scatter_local


def assemble_jacobian(problem, vector, *, matrix, transient=False, u_prev=None, dt=None):
    if np.iscomplexobj(vector):
        raise ValueError('The supported thermal formulation requires real temperature.')
    jacobian = matrix.copy().tocsr()
    for name, material in problem.materials.items():
        if material.is_stiffness_linear and material.is_mass_linear:
            continue
        if material.is_history_dependent:
            raise ValueError('Newton requires a validated trial/commit tangent contract.')
        unsupported = set(material.iteration_fields)-{'T'}
        if unsupported:
            raise NotImplementedError(f'Thermal tangent needs field derivatives for {sorted(unsupported)}.')
        if 'T' not in material.iteration_fields:
            continue
        cells = problem.skmesh.subdomains[name]
        if not len(cells):
            continue
        basis = Basis(problem.skmesh, problem.elemtype, elements=name)
        fields = problem._gather_fields(material, cells)
        dk, dc = material.constitutive_model.temperature_derivatives(
            n_elements=len(cells), state=material.state, **fields)
        local_value = np.asarray(vector)[basis.element_dofs].T
        average = np.array([np.mean(np.asarray(v[0]), axis=-1) for v in basis.basis]).T
        force = np.zeros_like(local_value)
        if not material.is_stiffness_linear:
            unit = element_matrix(problem, problem.stiffness, basis,
                                  k=np.ones((len(cells), 1)), depth=problem.depth)
            force += np.einsum('eij,ej->ei', unit, local_value)*np.asarray(dk).reshape(-1, 1)
        if not material.is_mass_linear:
            unit = element_matrix(problem, problem.mass, basis,
                                  rho_cp=np.ones((len(cells), 1)), depth=problem.depth)
            difference = local_value
            if transient:
                if u_prev is None or dt is None or dt <= 0:
                    raise ValueError('Thermal BE tangent requires previous field and positive dt.')
                difference = (local_value-np.asarray(u_prev)[basis.element_dofs].T)/dt
            force += np.einsum('eij,ej->ei', unit, difference)*np.asarray(dc).reshape(-1, 1)
        jacobian += scatter_local(basis, force[:, :, None]*average[:, None, :])
    for name, boundary in problem.boundaries.items():
        model = boundary.model
        if not getattr(model, 'is_nonlinear', False):
            continue
        provider = getattr(model, 'jacobian_correction', None)
        if provider is None:
            raise NotImplementedError(f'Nonlinear boundary {name!r} requires jacobian_correction.')
        fb = FacetBasis(problem.skmesh, problem.elemtype, facets=name)
        fields = {**problem.fields, **problem.boundary_runtime.get(name, {}),
                  'depth': problem.depth, 'geomtype': problem.geomtype, 'u_iter': vector}
        jacobian += provider(fb, **fields)
    return csr_matrix(jacobian)
