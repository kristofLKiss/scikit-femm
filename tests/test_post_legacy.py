"""Characterize supported planar postprocessor constructors before extraction."""

from types import SimpleNamespace

import numpy as np
import pytest
from skfem import Basis, ElementTriP1, MeshTri

from scikit_femm.core import AnalysisDomain
from scikit_femm.post.magnetic import (
    AirgapMaxwellForcePostprocessor, AirgapMaxwellTorquePostprocessor,
    BoundaryNormalFluxPostprocessor, DomainAIntegralPostprocessor,
    OhmicLossPostprocessor, PointFluxDensityPostprocessor,
    PointValuePostprocessor, PostprocessorSet,
)


def planar_problem():
    mesh = MeshTri.init_tensor(np.linspace(0, 1, 5), np.linspace(0, 1, 5))
    mesh = mesh.with_subdomains({"conductor": lambda x: np.ones(x.shape[1], dtype=bool)})
    material = SimpleNamespace(Sigma=3.0)
    return SimpleNamespace(skmesh=mesh, elemtype=ElementTriP1(), geomtype="planar",
                           depth=0.4, domain=AnalysisDomain.FREQUENCY,
                           fields={"omega": 2.0}, material_runtime={},
                           materials={"conductor": material})


def test_legacy_planar_point_public_constructors():
    problem = planar_problem()
    basis = Basis(problem.skmesh, problem.elemtype)
    u = (2 * basis.doflocs[0] + 3 * basis.doflocs[1]) * (1 + 2j)
    points = np.array([[0.23, 0.71], [0.37, 0.63]])
    point = PointValuePostprocessor("A", points=points).prepare(problem)
    flux = PointFluxDensityPostprocessor("B", points=points).prepare(problem)
    np.testing.assert_allclose(point.evaluate(u), (2 * points[0] + 3 * points[1]) * (1 + 2j))
    result = flux.evaluate(u, problem)
    np.testing.assert_allclose(result["Bx"], 3 * (1 + 2j), atol=1e-8)
    np.testing.assert_allclose(result["By"], -2 * (1 + 2j), atol=1e-8)


def test_legacy_integral_collection_and_closed_flux():
    problem = planar_problem()
    basis = Basis(problem.skmesh, problem.elemtype)
    u = basis.doflocs[0]
    collection = PostprocessorSet()
    collection.add(DomainAIntegralPostprocessor("integral"))
    collection.add(BoundaryNormalFluxPostprocessor("flux", facets=problem.skmesh.boundary_facets()))
    result = collection.prepare(problem).evaluate(u, problem)
    assert result["integral"] == pytest.approx(0.2, abs=1e-13)
    assert result["flux"] == pytest.approx(0.0, abs=1e-13)


def test_legacy_induced_only_peak_ohmic_scalar_output():
    problem = planar_problem()
    basis = Basis(problem.skmesh, problem.elemtype)
    pp = OhmicLossPostprocessor("loss").prepare(problem)
    assert pp.evaluate(np.ones(basis.N), problem) == pytest.approx(0.5 * 4 * 3 * 0.4)


def test_legacy_closed_uniform_field_force_and_torque():
    problem = planar_problem()
    basis = Basis(problem.skmesh, problem.elemtype)
    u = basis.doflocs[1]
    facets = problem.skmesh.boundary_facets()
    force = AirgapMaxwellForcePostprocessor("force", facets=facets).prepare(problem).evaluate(u)
    torque = AirgapMaxwellTorquePostprocessor("torque", facets=facets).prepare(problem).evaluate(u)
    assert abs(force["Fx"]) < 1e-9
    assert abs(force["Fy"]) < 1e-9
    assert abs(torque) < 1e-9
