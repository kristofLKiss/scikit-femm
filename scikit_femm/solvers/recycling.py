"""GMRES with a reusable sparse LU preconditioner and checked direct recovery."""

from dataclasses import dataclass
from inspect import signature
from time import perf_counter
import warnings
import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import LinearOperator, MatrixRankWarning, gmres, splu

from .nonlinear import scaled_residual


class _Refresh(Exception):
    pass


@dataclass
class RecycledLUSolver:
    """Callable for Solver.linear_solver; works on its Dirichlet-reduced matrix.

    Reuse affects only preconditioning. Every solve uses the current matrix,
    checks global and row-scaled residuals, and refactorizes if GMRES stagnates
    or leaves weak rows unresolved. No SPD
    assumption is made. The instance belongs to one problem/DOF ordering.
    """

    rtol: float = 1e-12
    max_krylov: int = 25
    factorizations: int = 0
    krylov_iterations: int = 0
    direct_recoveries: int = 0
    refinement_steps: int = 0
    solve_seconds: float = 0.

    def __post_init__(self):
        if not 0 < self.rtol < 1 or self.max_krylov<1:
            raise ValueError('Require 0 < rtol < 1 and positive max_krylov.')
        self._factor = None
        self._shape = None
        self._dtype = None

    def invalidate(self):
        """Discard the factor after any mesh/DOF reordering, even at equal size."""
        self._factor,self._shape,self._dtype=None,None,None

    def _direct(self, matrix, rhs):
        with warnings.catch_warnings():
            warnings.simplefilter('error',MatrixRankWarning)
            try:
                self._factor=splu(matrix)
            except (RuntimeError,MatrixRankWarning) as error:
                raise ValueError('Singular matrix in recycled LU solve.') from error
        self.factorizations+=1
        self._shape,self._dtype=matrix.shape,matrix.dtype
        solution=self._factor.solve(rhs)
        # Sparse LU corrections may be inaccurate on weak rows despite a tiny
        # normwise error. Classical iterative refinement uses the same factor
        # and current matrix; it does not relax the row acceptance threshold.
        for _ in range(4):
            if scaled_residual(matrix,solution,rhs)<=self.rtol:break
            solution+=self._factor.solve(rhs-matrix@solution)
            self.refinement_steps+=1
        return solution

    def __call__(self, matrix, rhs):
        started=perf_counter()
        matrix=csc_matrix(matrix)
        rhs=np.asarray(rhs)
        if (matrix.shape[0]!=matrix.shape[1] or rhs.shape!=(matrix.shape[0],)
                or not np.all(np.isfinite(matrix.data)) or not np.all(np.isfinite(rhs))):
            raise ValueError('Require a finite square matrix and compatible RHS.')
        matrix=matrix.astype(np.result_type(matrix.dtype,rhs.dtype,float),copy=False)
        fresh=self._factor is None or matrix.shape!=self._shape or matrix.dtype!=self._dtype
        if fresh:
            solution=self._direct(matrix,rhs)
        else:
            count=0
            def callback(residual):
                nonlocal count
                count+=1
                self.krylov_iterations+=1
                if count>self.max_krylov:
                    raise _Refresh()
            operator=LinearOperator(matrix.shape,matvec=self._factor.solve,dtype=matrix.dtype)
            try:
                tolerance_key='rtol' if 'rtol' in signature(gmres).parameters else 'tol'
                solution,info=gmres(matrix,rhs,M=operator,**{tolerance_key:self.rtol},atol=0.,
                    restart=min(self.max_krylov,30),maxiter=2,
                    callback=callback,callback_type='pr_norm')
                if info!=0:
                    raise _Refresh()
            except _Refresh:
                self.direct_recoveries+=1
                solution=self._direct(matrix,rhs)
        def error_of(value):
            if not np.all(np.isfinite(value)):
                return np.inf
            scale=np.linalg.norm(matrix.data)*np.linalg.norm(value)+np.linalg.norm(rhs)
            global_error=np.linalg.norm(matrix@value-rhs)/max(scale,np.finfo(float).tiny)
            # A small global norm can hide inaccurate weakly excited rows,
            # especially inside a skin-depth problem. Use the same row scale
            # as the nonlinear acceptance gate, with its floating-point floor.
            return max(global_error,scaled_residual(matrix,value,rhs))
        error=error_of(solution)
        if not np.all(np.isfinite(solution)) or error>self.rtol:
            if fresh:
                raise ValueError(f'Recycled linear residual {error:g} exceeds {self.rtol:g}.')
            self.direct_recoveries+=1
            solution=self._direct(matrix,rhs)
            error=error_of(solution)
            if not np.all(np.isfinite(solution)) or error>self.rtol:
                raise ValueError(f'Direct recovery residual {error:g} exceeds {self.rtol:g}.')
        self.solve_seconds+=perf_counter()-started
        return solution
