"""Consistent sparse derivative of the existing P0 magnetic material assembly."""
import numpy as np
from scipy.sparse import csr_matrix
from skfem import Basis

from ...solvers.tangents import element_matrix, scatter_local, real_block_jacobian


def field_magnitude_gradient(basis, value, geomtype):
    """Differentiate sqrt(unweighted quadrature mean |curl(A)|^2)."""
    field = basis.interpolate(value)
    if geomtype == 'planar':
        flux = np.array([field.grad[1], -field.grad[0]])
        curls = np.array([[v[0].grad[1], -v[0].grad[0]] for v in basis.basis])
    elif geomtype == 'axi':
        radius = np.asarray(basis.global_coordinates())[0]+1e-10
        flux = np.array([-field.grad[1], field.grad[0]+np.asarray(field)/radius])
        curls = np.array([[-v[0].grad[1], v[0].grad[0]+np.asarray(v[0])/radius] for v in basis.basis])
    else:
        raise ValueError('Magnetic tangent requires planar or axi coordinates.')
    magnitude = np.sqrt(np.mean(np.sum(abs(flux)**2, axis=0), axis=-1))
    product = np.mean(np.sum(np.conj(flux)[None]*curls, axis=1), axis=-1).T
    dx = np.divide(product.real, magnitude[:, None], out=np.zeros_like(product.real), where=magnitude[:, None] != 0)
    dy = np.divide(-product.imag, magnitude[:, None], out=np.zeros_like(product.real), where=magnitude[:, None] != 0)
    return magnitude, dx, dy


def assemble_jacobian(problem, vector, *, matrix, **context):
    """Add coefficient chain rules to the existing field/circuit base matrix."""
    n = matrix.shape[0]
    dx = csr_matrix((n, n), dtype=matrix.dtype)
    dy = csr_matrix((n, n), dtype=matrix.dtype)
    complex_field = np.iscomplexobj(vector)
    keys = ('nu_xx', 'nu_xy', 'nu_yx', 'nu_yy')
    for name, material in problem.materials.items():
        if material.is_stiffness_linear:
            continue
        if material.is_history_dependent:
            raise ValueError('Newton requires a validated trial/commit tangent contract.')
        unsupported = set(material.iteration_fields)-{'Bmag'}
        if unsupported:
            raise NotImplementedError(f'Magnetic tangent needs field derivatives for {sorted(unsupported)}.')
        if 'Bmag' not in material.iteration_fields:
            continue
        cells = problem.skmesh.subdomains[name]
        if not len(cells):
            continue
        basis = Basis(problem.skmesh, problem.elemtype, elements=name)
        value = np.asarray(vector[:basis.N])
        b, dbx, dby = field_magnitude_gradient(basis, value, problem.geomtype)
        fields = {**problem._gather_fields(material, cells), 'Bmag': b}
        local_value = value[basis.element_dofs].T
        model = material.constitutive_model
        if material.coefficient_type == 'scalar':
            derivative = model.reluctivity_derivative(n_elements=len(cells), state=material.state, **fields)
            unit = element_matrix(problem, problem.stiffness, basis, nu=np.ones((len(cells), 1)))
            force = np.einsum('eij,ej->ei', unit, local_value)*np.asarray(derivative).reshape(-1, 1)
        else:
            derivative = model.reluctivity_tensor_derivative(n_elements=len(cells), state=material.state, **fields)
            force = np.zeros_like(local_value, dtype=np.result_type(matrix.dtype, vector.dtype))
            for key in keys:
                parameters = {k: np.full((len(cells), 1), float(k == key)) for k in keys}
                unit = element_matrix(problem, problem.stiffness_tensor, basis, **parameters)
                force += np.einsum('eij,ej->ei', unit, local_value)*np.asarray(derivative[key]).reshape(-1, 1)
        dx += scatter_local(basis, force[:, :, None]*dbx[:, None, :], n)
        if complex_field:
            dy += scatter_local(basis, force[:, :, None]*dby[:, None, :], n)
    return real_block_jacobian(matrix, dx, dy, complex_field=complex_field)
