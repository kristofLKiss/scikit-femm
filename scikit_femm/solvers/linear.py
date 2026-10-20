"""Generic sparse direct solve with exact Dirichlet elimination and residual."""

from dataclasses import dataclass
from inspect import signature
import warnings

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import MatrixRankWarning, spsolve, gmres, minres


@dataclass(frozen=True)
class LinearSolveResult:
    solution: np.ndarray
    reactions: np.ndarray
    scaled_free_residual: float
    free_dofs: np.ndarray


def solve_linear_system(matrix, rhs, *, prescribed=None, residual_tolerance=1e-10,
                        method='direct', maxiter=None, preconditioner=None):
    matrix, rhs = csr_matrix(matrix), np.asarray(rhs)
    if (matrix.shape[0] != matrix.shape[1] or rhs.shape != (matrix.shape[0],)
            or not np.all(np.isfinite(matrix.data)) or not np.all(np.isfinite(rhs))):
        raise ValueError('Provide a finite square matrix and compatible load vector.')
    if not np.isfinite(residual_tolerance) or residual_tolerance <= 0:
        raise ValueError('Residual tolerance must be positive and finite.')
    if method not in ('direct', 'gmres', 'minres'):
        raise ValueError('Linear method must be direct, gmres or minres.')
    fixed = dict(prescribed or {})
    for index, value in fixed.items():
        if (isinstance(index, bool) or not isinstance(index, (int, np.integer))
                or index < 0 or index >= matrix.shape[0] or not np.isscalar(value) or not np.isfinite(value)):
            raise ValueError('Invalid prescribed DOF/value.')
    dtype = np.result_type(matrix.dtype, rhs.dtype, *(np.asarray(v).dtype for v in fixed.values()), float)
    vector = np.zeros(len(rhs), dtype=dtype)
    indices = np.array(sorted(fixed), dtype=int)
    vector[indices] = [fixed[i] for i in indices]
    free = np.setdiff1d(np.arange(len(rhs)), indices)
    reduced = matrix[free][:, free].tocsc()
    lifted = rhs[free]-matrix[free][:, indices] @ vector[indices]
    if len(free):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('error', MatrixRankWarning)
                if method == 'direct':
                    vector[free] = spsolve(reduced, lifted)
                else:
                    if method == 'minres':
                        difference = reduced-reduced.T
                        if (np.iscomplexobj(reduced.data) or np.iscomplexobj(lifted)
                                or np.linalg.norm(difference.data) > 128*np.finfo(float).eps*np.linalg.norm(reduced.data)):
                            raise ValueError('MINRES requires a real symmetric matrix and RHS.')
                        tolerance_key = 'rtol' if 'rtol' in signature(minres).parameters else 'tol'
                        vector[free], info = minres(reduced, lifted, **{tolerance_key: residual_tolerance},
                                                   maxiter=maxiter, M=preconditioner)
                    else:
                        tolerance_key = 'rtol' if 'rtol' in signature(gmres).parameters else 'tol'
                        vector[free], info = gmres(reduced, lifted, **{tolerance_key: residual_tolerance},
                                                  atol=0, maxiter=maxiter, M=preconditioner)
                    if info != 0:
                        raise ValueError(f'{method} did not converge (info={info}).')
        except (MatrixRankWarning, RuntimeError) as error:
            raise ValueError('Singular linear system; check constraints and gauges.') from error
    if not np.all(np.isfinite(vector)):
        raise ValueError('Linear solve returned nonfinite coefficients.')
    reactions = matrix @ vector-rhs
    scale = np.linalg.norm(reduced.data)*np.linalg.norm(vector[free])+np.linalg.norm(lifted)
    residual = float(np.linalg.norm(reactions[free])/scale) if scale else 0.0
    if residual > residual_tolerance:
        raise ValueError(f'Linear solve residual {residual:g} exceeds {residual_tolerance:g}.')
    for array in (vector, reactions, free):
        array.setflags(write=False)
    return LinearSolveResult(vector, reactions, residual, free)
