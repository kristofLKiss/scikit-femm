"""Reused linear factors must resolve weak rows as well as the global norm."""
import numpy as np
import pytest
from scipy.sparse import diags, eye

from scikit_femm.solvers.nonlinear import scaled_residual
from scikit_femm.solvers.recycling import RecycledLUSolver


@pytest.mark.parametrize('complex_field', [False, True])
def test_recycling_refreshes_when_global_residual_hides_weak_row(complex_field):
    linear = RecycledLUSolver()
    dtype = complex if complex_field else float
    linear(eye(2, format='csc', dtype=dtype), np.ones(2, dtype=dtype))
    matrix = diags(np.array([1e-9, 1.], dtype=dtype), format='csc')
    rhs = np.array([1e-14, 1.], dtype=dtype)
    if complex_field:
        matrix = matrix*(1+2j)
        rhs = rhs*(1+2j)
    solution = linear(matrix, rhs)
    np.testing.assert_allclose(solution, [1e-5, 1.], rtol=2e-14, atol=0)
    assert scaled_residual(matrix, solution, rhs) <= linear.rtol
    assert linear.factorizations == 2 and linear.direct_recoveries == 1


def test_direct_factor_refines_inaccurate_weak_rows(monkeypatch):
    from scikit_femm.solvers import recycling
    original=recycling.splu
    class InexactFirstSolve:
        def __init__(self,matrix):self.factor=original(matrix);self.calls=0
        def solve(self,rhs):
            self.calls+=1
            result=self.factor.solve(rhs)
            if self.calls==1:result[0]+=1e-7
            return result
    monkeypatch.setattr(recycling,'splu',InexactFirstSolve)
    matrix=diags([1e-9,1.],format='csc');rhs=np.array([1e-14,1.])
    linear=RecycledLUSolver()
    value=linear(matrix,rhs)
    np.testing.assert_allclose(value,[1e-5,1.],rtol=2e-14,atol=0)
    assert linear.refinement_steps==1 and linear.factorizations==1
    assert scaled_residual(matrix,value,rhs)<=linear.rtol
