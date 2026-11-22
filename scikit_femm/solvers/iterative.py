"""Equilibrated ILU-preconditioned GMRES with checked sparse-LU recovery."""
from dataclasses import dataclass
from time import perf_counter
import numpy as np
from scipy.sparse import csc_matrix, diags
from scipy.sparse.linalg import LinearOperator, gmres, spilu
from .nonlinear import scaled_residual
from .recycling import RecycledLUSolver


@dataclass
class ILUGMRESSolver:
    """Callable on the current Dirichlet-reduced matrix, real or complex.

    Reuses an incomplete factor as a preconditioner, never as the operator.
    Checks the original system's row-scaled backward error. Failed reuse
    triggers one ILU refresh, then optional checked LU recovery. After LU
    recovery this mesh uses recycled LU, avoiding repeated unsuccessful ILUs.
    Call invalidate after any mesh or DOF-order change, even at equal size.
    """
    rtol: float = 1e-12
    drop_tol: float = 1e-4
    fill_factor: float = 10.
    restart: int = 40
    max_krylov: int = 120
    direct_fallback: bool = True

    def __post_init__(self):
        if (not 0<self.rtol<1 or not 0<=self.drop_tol<=1 or
                not np.isfinite(self.fill_factor) or self.fill_factor<1 or
                self.restart<1 or self.max_krylov<1):
            raise ValueError('Invalid ILU/GMRES controls.')
        self.factorizations=0; self.krylov_iterations=0; self.direct_recoveries=0; self.refinement_steps=0
        self.preconditioner_seconds=0.; self.solve_seconds=0.; self.reports=[]
        self._fallback=RecycledLUSolver(rtol=self.rtol)
        self.invalidate()

    def invalidate(self):
        self._factor=None; self._shape=None; self._dtype=None
        self._use_direct=False; self._fallback.invalidate()

    def _build(self, matrix):
        started=perf_counter()
        row=np.asarray(abs(matrix).max(axis=1).toarray()).ravel()
        if np.any(row==0):raise ValueError('Zero row in linear system.')
        self._row=1/row
        scaled=diags(self._row)@matrix
        column=np.asarray(abs(scaled).max(axis=0).toarray()).ravel()
        if np.any(column==0):raise ValueError('Zero column in linear system.')
        self._column=1/column
        scaled=csc_matrix(scaled@diags(self._column))
        try:
            self._factor=spilu(scaled,drop_tol=self.drop_tol,fill_factor=self.fill_factor)
        finally:
            self.preconditioner_seconds+=perf_counter()-started
        self.factorizations+=1; self._shape=matrix.shape; self._dtype=matrix.dtype

    def __call__(self, matrix, rhs):
        started=perf_counter(); matrix=csc_matrix(matrix); rhs=np.asarray(rhs)
        if (matrix.shape[0]!=matrix.shape[1] or rhs.shape!=(matrix.shape[0],) or
                not np.all(np.isfinite(matrix.data)) or not np.all(np.isfinite(rhs))):
            raise ValueError('Require a finite square matrix and compatible RHS.')
        matrix=matrix.astype(np.result_type(matrix.dtype,rhs.dtype,float),copy=False)
        if self._shape is not None and (matrix.shape!=self._shape or matrix.dtype!=self._dtype):
            self.invalidate()
        before=self.krylov_iterations; failure=None; solution=None; route='ilu-gmres'
        if not self._use_direct:
            for attempt in range(2):
                fresh=self._factor is None or bool(attempt)
                try:
                    if fresh:self._build(matrix)
                    operator=csc_matrix(diags(self._row)@matrix@diags(self._column))
                    preconditioner=LinearOperator(matrix.shape,matvec=self._factor.solve,dtype=matrix.dtype)
                    def count(_):self.krylov_iterations+=1
                    value,info=gmres(operator,self._row*rhs,M=preconditioner,
                        rtol=self.rtol,atol=0.,restart=min(self.restart,self.max_krylov),
                        maxiter=self.max_krylov,callback=count,callback_type='legacy')
                    candidate=self._column*value
                    error=scaled_residual(matrix,candidate,rhs)
                    # Normwise convergence can leave a weak row inaccurate.
                    # Solve its actual residual with the same ILU before
                    # paying for a new factor or direct recovery.
                    if info==0 and np.isfinite(error) and error>self.rtol:
                        correction,info=gmres(operator,self._row*(rhs-matrix@candidate),M=preconditioner,
                            rtol=self.rtol,atol=0.,restart=min(self.restart,self.max_krylov),
                            maxiter=self.max_krylov,callback=count,callback_type='legacy')
                        candidate+=self._column*correction
                        self.refinement_steps+=1
                        error=scaled_residual(matrix,candidate,rhs)
                    if info==0 and np.all(np.isfinite(candidate)) and error<=self.rtol:
                        solution=candidate; break
                    failure=f'GMRES info={info}, original row-scaled residual={error:g}'
                except RuntimeError as error:
                    failure=str(error)
                if fresh:break
        if solution is None:
            if not self.direct_fallback:raise ValueError(f'ILU-GMRES failed: {failure}')
            route='recycled-lu-after-recovery' if self._use_direct else 'recycled-lu-recovery'
            if not self._use_direct:self.direct_recoveries+=1
            self._use_direct=True
            solution=self._fallback(matrix,rhs)
        seconds=perf_counter()-started; self.solve_seconds+=seconds
        self.reports.append(dict(method=route,iterations=self.krylov_iterations-before,
            residual=float(scaled_residual(matrix,solution,rhs)),seconds=seconds,failure=failure))
        return solution
