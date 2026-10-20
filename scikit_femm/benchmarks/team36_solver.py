"""Memoryless harmonic TEAM36 acceleration of the existing Picard map.

The assembled equations, field reduction and direct linear solve are provided
by Solver. SciPy Anderson mixing only accelerates their fixed-point map. Every
candidate is checked against the original row-scaled nonlinear residual.
"""

from time import perf_counter
import numpy as np
from scipy.optimize import anderson, NoConvergence

from ..solvers.nonlinear import scaled_residual, real_blocks, from_real_blocks


class _Converged(Exception):
    def __init__(self, field, residual):
        self.field, self.residual = field.copy(), residual


def solve_harmonic_anderson(solver, *, memory=10):
    """RMS complex harmonic, memoryless law; no material state is committed here."""
    if any(material.is_history_dependent for material in solver.problem.materials.values()):
        raise ValueError('TEAM36 Anderson acceleration requires memoryless materials.')
    started = perf_counter()
    solver.prepare_step(0)
    solver.linear_solve_count = 0
    evaluations, iterations = 0, 0
    seed = solver.initial_vector().astype(complex)
    fixed=solver.D
    if fixed is not None:
        seed[fixed]=0 if solver.x is None else solver.x[fixed]
    accepted = seed.copy()

    def fixed_point(y):
        nonlocal evaluations
        field = from_real_blocks(y, True)
        solver.update_iteration_fields(field)
        matrix, rhs, fixed, prescribed = solver.assemble_system(u_iter=field)
        evaluations += 1
        error = scaled_residual(matrix, field, rhs, fixed)
        if error <= solver.tol:
            raise _Converged(field,error)
        candidate = solver.solve_algebraic_system(matrix,rhs,D=fixed,x=prescribed)
        return real_blocks(candidate-field)

    def callback(y, residual):
        nonlocal accepted, iterations
        accepted = from_real_blocks(y,True).copy()
        iterations += 1

    try:
        anderson(fixed_point,real_blocks(seed),alpha=.1,M=memory,w0=.01,
            maxiter=solver.max_iter,line_search='armijo',f_tol=np.finfo(float).tiny,
            callback=callback)
    except _Converged as result:
        solver.update_iteration_fields(result.field)
        return result.field, dict(converged=True,iterations=iterations,residual=result.residual,
            assemblies=evaluations,linear_solves=solver.linear_solve_count,
            seconds=perf_counter()-started,method='anderson',fallback=False)
    except NoConvergence:
        pass
    # Recover with the established damped Picard solver, preserving its strict
    # residual acceptance/failure semantics. Never accept an optimizer flag alone.
    solver.initial_solution = accepted
    field = solver.solve_step(0)
    report = dict(solver.step_reports[-1])
    report.update(method='anderson+picard',fallback=True,seconds=perf_counter()-started,
        assemblies=evaluations+report['assemblies'])
    return field,report
