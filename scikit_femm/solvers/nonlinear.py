"""Residual diagnostics and real-block numerical tangents for memoryless laws."""

import numpy as np
from scipy.sparse import csr_matrix


def scaled_residual(matrix, vector, rhs, fixed=()):
    """Maximum row backward error, including differently scaled constraints."""
    residual = matrix @ vector - rhs
    scale = np.asarray(abs(matrix) @ abs(vector)) + abs(rhs)
    floor = np.finfo(float).eps * max(float(np.max(scale, initial=0)), np.finfo(float).tiny)
    free = np.setdiff1d(np.arange(len(vector)), np.asarray(fixed, dtype=int))
    return float(np.max(abs(residual[free]) / np.maximum(scale[free], floor), initial=0))


def real_blocks(vector):
    vector = np.asarray(vector)
    return np.r_[vector.real, vector.imag] if np.iscomplexobj(vector) else vector.copy()


def from_real_blocks(vector, complex_field):
    if complex_field:
        n = len(vector)//2
        return vector[:n] + 1j*vector[n:]
    return vector


def numerical_tangent(residual, vector, *, variable_scale=None):
    """Central differences; complex laws are differentiated over R, not C.

    This intentionally trades assembly count for consistency with the complete
    residual. Supply a sparse analytic problem tangent for large systems.
    """
    vector = np.asarray(vector, dtype=float)
    scale = np.maximum(abs(vector), max(float(np.max(abs(vector), initial=0)), 1.0))
    if variable_scale is not None:
        scale = np.broadcast_to(variable_scale, vector.shape)
        if np.any(~np.isfinite(scale)) or np.any(scale <= 0):
            raise ValueError('Tangent variable scales must be positive and finite.')
    steps = np.cbrt(np.finfo(float).eps)*scale
    columns = []
    for j, step in enumerate(steps):
        delta = np.zeros(len(vector))
        delta[j] = step
        columns.append((residual(vector+delta)-residual(vector-delta))/(2*step))
    return csr_matrix(np.column_stack(columns))


def solve_affine_newton(matrix, rhs, *, prescribed=None, initial_solution=None,
                        residual_tolerance=1e-10, max_iter=4):
    """Exact sparse Newton for a frozen linear potential system and constraints."""
    from .linear import solve_linear_system, LinearSolveResult
    matrix, rhs = csr_matrix(matrix), np.asarray(rhs)
    if (matrix.shape[0]!=matrix.shape[1] or rhs.shape!=(matrix.shape[0],)
            or not np.all(np.isfinite(matrix.data)) or not np.all(np.isfinite(rhs))):
        raise ValueError('Provide a finite square matrix and compatible load vector.')
    if max_iter < 1 or residual_tolerance <= 0 or not np.isfinite(residual_tolerance):
        raise ValueError('Newton needs a positive iteration budget and tolerance.')
    fixed = dict(prescribed or {})
    for dof,target in fixed.items():
        if (isinstance(dof,bool) or not isinstance(dof,(int,np.integer)) or not 0<=dof<len(rhs)
                or not np.isscalar(target) or not np.isfinite(target)):
            raise ValueError('Invalid prescribed DOF/value.')
    dtype = np.result_type(matrix.dtype, rhs.dtype,
        np.asarray(initial_solution).dtype if initial_solution is not None else float,
        *(np.asarray(v).dtype for v in fixed.values()),float)
    value = np.zeros(len(rhs), dtype=dtype) if initial_solution is None else np.asarray(initial_solution, dtype=dtype).copy()
    if value.shape != rhs.shape or not np.all(np.isfinite(value)):
        raise ValueError('Initial potential must be finite and match the constrained system.')
    for dof, target in fixed.items():
        value[dof] = target
    constrained = np.array(sorted(fixed), dtype=int)
    free = np.setdiff1d(np.arange(len(value)), constrained)
    iterations = 0
    history = [scaled_residual(matrix, value, rhs, constrained)]
    while history[-1] > residual_tolerance and iterations < max_iter:
        delta = solve_linear_system(matrix, -(matrix @ value-rhs),
            prescribed={dof: 0 for dof in fixed}, residual_tolerance=residual_tolerance).solution
        value += delta
        iterations += 1
        history.append(scaled_residual(matrix, value, rhs, constrained))
    if history[-1] > residual_tolerance:
        raise RuntimeError(f'Affine Newton did not converge; residual={history[-1]:.3e}.')
    reaction = matrix @ value-rhs
    for array in (value, reaction, free): array.setflags(write=False)
    return (LinearSolveResult(value, reaction, history[-1], free),
            dict(method='newton', converged=True, iterations=iterations, jacobians=iterations,
                 jacobian_nnz=int(matrix.nnz), residual=history[-1], residual_history=history,
                 jacobian_source='affine-exact'))
