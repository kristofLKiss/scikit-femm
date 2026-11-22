"""Iterative solves must resolve nonsymmetric, complex and weak-row systems."""
import numpy as np
import pytest
from scipy.sparse import diags
from scikit_femm.solvers import ILUGMRESSolver
from scikit_femm.solvers.nonlinear import scaled_residual


@pytest.mark.parametrize('complex_field',[False,True])
def test_ilu_reuse_on_nonsymmetric_equilibrated_system(complex_field):
    n=150
    matrix=diags([-np.ones(n-1),4*np.ones(n),-.3*np.ones(n-1)],[-1,0,1],format='csc')
    matrix=diags(np.geomspace(1e-12,1,n))@matrix
    if complex_field:matrix=matrix*(1+2j)
    truth=np.sin(np.arange(n)+.3)
    linear=ILUGMRESSolver(direct_fallback=False)
    for factor in (1.,1.01):
        current=matrix*factor;rhs=current@truth
        actual=linear(current,rhs)
        np.testing.assert_allclose(actual,truth,rtol=1e-9,atol=1e-10)
        assert scaled_residual(current,actual,rhs)<=linear.rtol
    assert linear.factorizations==1 and linear.krylov_iterations>0
    assert linear.direct_recoveries==0
    linear.invalidate();linear(matrix,matrix@truth)
    assert linear.factorizations==2


def test_failed_ilu_recovers_with_checked_lu(monkeypatch):
    import scikit_femm.solvers.iterative as module
    def fail(*args,**kwargs):raise RuntimeError('factor deliberately unavailable')
    monkeypatch.setattr(module,'spilu',fail)
    matrix=diags([1e-9,1.],format='csc');rhs=np.array([1e-14,1.])
    linear=ILUGMRESSolver()
    np.testing.assert_allclose(linear(matrix,rhs),[1e-5,1.],rtol=1e-14)
    assert linear.direct_recoveries==1
    assert linear.reports[-1]['residual']<=linear.rtol
    with pytest.raises(ValueError,match='ILU-GMRES failed'):
        ILUGMRESSolver(direct_fallback=False)(matrix,rhs)


def test_normwise_convergence_still_refines_weak_rows(monkeypatch):
    import scikit_femm.solvers.iterative as module
    original=module.gmres
    calls=[]
    def inaccurate_first(*args,**kwargs):
        value,info=original(*args,**kwargs)
        calls.append(info)
        if len(calls)==1:value[0]+=1e-7
        return value,info
    monkeypatch.setattr(module,'gmres',inaccurate_first)
    matrix=diags([1e-9,1.],format='csc');rhs=np.array([1e-14,1.])
    linear=ILUGMRESSolver(direct_fallback=False)
    value=linear(matrix,rhs)
    np.testing.assert_allclose(value,[1e-5,1.],rtol=1e-14)
    assert linear.refinement_steps==1 and linear.direct_recoveries==0
