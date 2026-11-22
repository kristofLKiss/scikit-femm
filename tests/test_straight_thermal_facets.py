"""Boundary integration and thermal residuals on very thin native quads."""
import numpy as np
import pytest
from skfem import MeshQuad,ElementQuad2,Basis
from scikit_femm.mesh.conforming import straight_facet_basis


def test_exact_boundary_chart_retains_measure_value_and_gradient(monkeypatch):
    mesh=MeshQuad.init_tensor([.029,.029000001,.03],[.46,.48,.5]).with_boundaries({
        'top':lambda x:np.isclose(x[1],.5)})
    basis=Basis(mesh,ElementQuad2())
    def unavailable(*args,**kwargs):raise RuntimeError('iterative volume inverse disabled')
    monkeypatch.setattr(type(basis.mapping),'invF',unavailable)
    fb=straight_facet_basis(mesh,basis.elem,facets='top')
    assert fb.dx.sum()==pytest.approx(.001,abs=1e-14)
    temperature=300+10*basis.doflocs[0]+20*basis.doflocs[1]
    field=fb.interpolate(temperature)
    np.testing.assert_allclose(field,300+10*fb.global_coordinates()[0]+20*fb.global_coordinates()[1],atol=1e-10)
    np.testing.assert_allclose(field.grad[0],10,atol=1e-4)
    np.testing.assert_allclose(field.grad[1],20,atol=1e-4)
