"""Sparse local chain rules shared by physics-owned residual Jacobians."""
import numpy as np
from scipy.sparse import bmat, coo_matrix, csr_matrix


def interpolation_slope(x, axis, values):
    """Derivative of np.interp, zero outside, right derivative at inner knots."""
    x = np.asarray(x)
    i = np.clip(np.searchsorted(axis, x, side='right')-1, 0, len(axis)-2)
    slope = (np.asarray(values)[i+1]-np.asarray(values)[i])/(np.asarray(axis)[i+1]-np.asarray(axis)[i])
    return np.where((x < axis[0]) | (x >= axis[-1]), 0., slope)


def local_derivative(evaluate, values):
    """Batched derivative of a memoryless element-local coefficient.

    Used only for custom laws without an explicit derivative. Every output
    element must depend on its own input element, not a nonlocal reduction.
    """
    x = np.asarray(values, dtype=float)
    scale = np.maximum(abs(x), np.max(abs(x), initial=0)*np.sqrt(np.finfo(float).eps))
    scale = np.where(scale == 0, 1., scale)
    h = np.cbrt(np.finfo(float).eps)*scale
    return (np.asarray(evaluate(x+h))-np.asarray(evaluate(x-h)))/(2*h)


def element_matrix(problem, form, basis, **parameters):
    """Cache unchanged integrals; return (cell, test, trial) local matrices."""
    identity = (problem.skmesh, problem.elemtype)
    stored = getattr(problem, '_jacobian_element_cache', None)
    if stored is None or stored[0] is not identity[0] or stored[1] is not identity[1]:
        stored = (identity[0], identity[1], {})
        problem._jacobian_element_cache = stored
    raw = getattr(form, 'form', form)
    # CellCoefficientForm wraps a BilinearForm, whereas BilinearForm.form is
    # the underlying Python callable. Unwrap only the optimization wrapper.
    if not hasattr(form, 'coo_data'):
        form = raw
    key = (id(form), basis.element_dofs.tobytes(), basis.X.tobytes(), basis.W.tobytes(),
           tuple((k, np.asarray(v).shape, np.asarray(v).tobytes()) for k, v in sorted(parameters.items())))
    if key not in stored[2]:
        stored[2][key] = form.coo_data(basis, **parameters).tolocal().swapaxes(1, 2)
    return stored[2][key]


def scatter_local(basis, local, size=None):
    """Assemble a (cell,test,trial) array without any dense global matrix."""
    n = basis.N if size is None else size
    dofs = basis.element_dofs.T
    rows = np.broadcast_to(dofs[:, :, None], local.shape).ravel()
    cols = np.broadcast_to(dofs[:, None, :], local.shape).ravel()
    result = coo_matrix((local.ravel(), (rows, cols)), shape=(n, n)).tocsr()
    result.eliminate_zeros()
    return result


def real_block_jacobian(matrix, dx=None, dy=None, *, complex_field=False):
    """Derivative of A(z)z-b(z), given extra derivatives w.r.t. Re/Im(z)."""
    matrix = csr_matrix(matrix)
    dx = csr_matrix(matrix.shape) if dx is None else csr_matrix(dx)
    if not complex_field:
        return (matrix+dx).tocsr()
    dy = csr_matrix(matrix.shape) if dy is None else csr_matrix(dy)
    return bmat([[matrix.real+dx.real, -matrix.imag+dy.real],
                 [matrix.imag+dx.imag, matrix.real+dy.imag]], format='csr')


def reduced_jacobian(matrix, free, *, complex_field=False):
    free = np.asarray(free, dtype=int)
    if complex_field:
        free = np.r_[free, free+matrix.shape[0]//2]
    return matrix[free][:, free].tocsr()
