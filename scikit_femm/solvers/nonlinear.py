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
