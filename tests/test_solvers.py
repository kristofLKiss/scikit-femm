"""WP5 residual, transaction, tangent and physical solver regressions."""

from types import SimpleNamespace
from typing import get_type_hints

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from skfem import MeshTri, ElementTriP1, Basis

from scikit_femm.core import AnalysisDomain, LengthUnit, Boundary
from scikit_femm.solvers import Solver
from scikit_femm.solvers.linear import solve_linear_system
from scikit_femm.solvers.nonlinear import numerical_tangent, real_blocks, from_real_blocks
from scikit_femm.physics.magnetic import (
    MagneticProblem, MagneticMaterial, LosslessBHCurveModel, MagneticDirichletModel,
    Team36TemperatureMagneticModel,
)
from scikit_femm.physics.thermal import (
    HeatProblem, HeatMaterial, TemperatureDependentThermalModel, HeatDirichletModel,
)


class AlgebraicProblem:
    """A scalar cubic, a constrained DOF and an independently scaled port."""
    domain, precision = AnalysisDomain.TIME, 1e-9
    Klinearproblem, Mlinearproblem, linearproblem = False, True, False

    def __init__(self, *, history=False, impossible=False, complex_field=False):
        self.skmesh = MeshTri().with_subdomains({'solid': lambda x: np.ones(x.shape[1], bool)})
        self.elemtype = ElementTriP1()
        self.fields, self.boundaries = {}, {}
        self.materials = {'solid': SimpleNamespace(iteration_fields=('u',), state={'accepted': 0},
            is_history_dependent=history, commit_fields=(), state_update_fields=(),
            update_state=self.commit)}
        self.complex_field, self.impossible = complex_field, impossible

    def commit(self, **fields):
        self.materials['solid'].state['accepted'] += 1

    def _gather_fields(self, *args, **kwargs):
        return {}

    def compute_u_elem(self, u):
        return u.copy()

    def assemble_stiffness_linear(self):
        self.K_linear = csr_matrix(np.zeros((4, 4)))

    def assemble_mass_linear(self):
        self.M_linear = self.M_nonlinear = None

    def assemble_source_rhs(self):
        self.rhs_total = np.array([1, 2+1j if self.complex_field else 2, 3, 1e-12])

    def assemble_boundaries(self):
        return None, None, np.array([0]), np.array([1, 0, 0, 0])

    def assemble_stiffness_nonlinear(self):
        if self.materials['solid'].is_history_dependent:
            # A misbehaving trial evaluator must not mutate accepted history.
            self.materials['solid'].state['trial'] = True
        u = self.fields['u']
        coeff = 1+abs(u)**2
        coeff[-1] = 1e-12
        if self.impossible:
            coeff[1] = 0
        self.K_nonlinear = csr_matrix(np.diag(coeff))


@pytest.mark.parametrize('method', ['picard', 'newton', 'hybrid'])
@pytest.mark.parametrize('complex_field', [False, True])
def test_cubic_and_small_constraint_residual(method, complex_field, record_property):
    p = AlgebraicProblem(complex_field=complex_field)
    s = Solver(p, times=[0, 1], nonlinear_method=method, relaxation=.5, max_iter=150)
    u = s.solve()[-1]
    assert s.converged and s.residual_history[-1] < p.precision
    assert u[0] == 1
    assert u[1]*(1+abs(u[1])**2) == pytest.approx(2+1j if complex_field else 2, rel=2e-9)
    assert u[-1] == pytest.approx(1, rel=2e-9)
    record_property('report', str(s.step_reports[-1]))


def test_tiny_update_cannot_fake_convergence_and_history_rolls_back():
    p = AlgebraicProblem(history=True)
    s = Solver(p, times=[0, 1], relaxation=1e-12, max_iter=2)
    with pytest.raises(RuntimeError, match='did not converge'):
        s.solve()
    assert not s.converged and len(s.solutions) == 1
    assert p.materials['solid'].state == {'accepted': 0}
    assert p.fields == {}


def test_history_commits_once_per_accepted_step_and_newton_rejected():
    p = AlgebraicProblem(history=True)
    s = Solver(p, times=[0, 1, 2], relaxation=.5, max_iter=150)
    s.solve()
    assert p.materials['solid'].state == {'accepted': 2}
    with pytest.raises(ValueError, match='trial/commit'):
        Solver(p, times=[0, 1], nonlinear_method='newton').solve()


def test_singular_failure_rolls_back_and_annotation_and_relaxation():
    p = AlgebraicProblem(impossible=True)
    s = Solver(p, times=[0, 1])
    assert s.relaxation == 1
    assert get_type_hints(Solver.__init__)['i_am_impatient'] is bool
    with pytest.raises(ValueError, match='Singular'):
        s.solve()
    assert p.fields == {} and not s.converged


@pytest.mark.parametrize('method', ['direct', 'gmres', 'minres'])
def test_indefinite_linear_system(method):
    matrix = csr_matrix([[2., 0, 1], [0, 3, 1], [1, 1, 0]])
    exact = np.array([1., 2, 3])
    result = solve_linear_system(matrix, matrix @ exact, method=method)
    np.testing.assert_allclose(result.solution, exact, atol=1e-10)
    assert result.scaled_free_residual < 1e-10


@pytest.mark.parametrize('method', ['direct', 'gmres'])
def test_complex_nonsymmetric_linear_system(method):
    a = csr_matrix([[1+2j, 3], [-1j, 4-1j]])
    exact = np.array([1+1j, 2-3j])
    np.testing.assert_allclose(solve_linear_system(a, a @ exact, method=method).solution, exact, atol=1e-10)


def test_minres_rejects_complex_or_nonsymmetric_and_iterative_failure():
    for a in (csr_matrix([[1, 2], [0, 1]]), csr_matrix([[1j, 0], [0, 1]])):
        with pytest.raises(ValueError, match='MINRES'):
            solve_linear_system(a, np.ones(2), method='minres')
    rng = np.random.default_rng(5)
    with pytest.raises(ValueError, match='did not converge'):
        solve_linear_system(csr_matrix(rng.normal(size=(40, 40))), np.ones(40), method='gmres', maxiter=1)


def test_real_block_tangent_for_nonholomorphic_complex_law():
    z = np.array([1.2+.7j, -.3+1.5j])
    def residual(y):
        value = from_real_blocks(y, True)
        return real_blocks((1+abs(value)**2)*value)
    y = real_blocks(z)
    jac = numerical_tangent(residual, y).toarray()
    x, b = z.real, z.imag
    exact = np.block([[np.diag(1+3*x*x+b*b), np.diag(2*x*b)],
                      [np.diag(2*x*b), np.diag(1+x*x+3*b*b)]])
    np.testing.assert_allclose(jac, exact, rtol=2e-9, atol=2e-9)


def magnetic_case():
    mesh = MeshTri.init_tensor(np.linspace(0, 1, 5), np.linspace(0, 1, 5))
    mesh = mesh.with_subdomains({'solid': lambda x: np.ones(x.shape[1], bool)})
    mesh = mesh.with_boundaries({'outer': mesh.boundary_facets()})
    p = MagneticProblem()
    p.define_problem(0, LengthUnit.METERS, 'planar', precision=1e-9)
    p.skmesh, p.elemtype = mesh, ElementTriP1()
    p.materials = {'solid': MagneticMaterial(material_name='solid', J=5,
        constitutive_model=LosslessBHCurveModel([0, .2, .5, 1, 10], [0, .2, 1, 5, 100]))}
    p.boundaries = {'outer': Boundary('outer', MagneticDirichletModel(0))}
    return p


@pytest.mark.parametrize('method', ['picard', 'newton', 'hybrid'])
def test_saturating_bh_residual_and_method_agreement(method, record_property):
    p = magnetic_case()
    s = Solver(p, nonlinear_method=method, relaxation=.4, max_iter=200)
    u = s.solve()
    reference_solver = Solver(magnetic_case(), nonlinear_method='newton')
    reference = reference_solver.solve()
    np.testing.assert_allclose(u, reference, rtol=2e-7, atol=1e-10)
    assert s.residual_history[-1] < p.precision
    assert np.all(p.fields['Bmag'] >= 0)
    record_property('report', str(s.step_reports[-1]))


@pytest.mark.parametrize('method', ['picard', 'newton', 'hybrid'])
def test_temperature_dependent_conduction_and_capacity(method, record_property):
    mesh = MeshTri.init_tensor(np.linspace(0, 1, 4), np.linspace(0, 1, 4))
    mesh = mesh.with_subdomains({'solid': lambda x: np.ones(x.shape[1], bool)})
    mesh = mesh.with_boundaries({'outer': mesh.boundary_facets()})
    p = HeatProblem(skmesh=mesh, elemtype=ElementTriP1(), materials={})
    p.domain, p.precision = AnalysisDomain.TIME, 1e-9
    p.materials = {'solid': HeatMaterial(material_name='solid', q=5,
        constitutive_model=TemperatureDependentThermalModel(Tax_lambda=[0, 100], lambdaval=[1, 3],
            Tax_cp=[0, 100], cpval=[1, 2], rho=1, temperature_unit='C'))}
    p.boundaries = {'outer': Boundary('outer', HeatDirichletModel(20))}
    s = Solver(p, times=[0, .1, .2], initial_solution=np.full(16, 20.),
        nonlinear_method=method, relaxation=.7, max_iter=100)
    u = s.solve()[-1]
    assert 20 < u.max() < 21
    assert s.residual_history[-1] < p.precision
    record_property('report', str(s.step_reports[-1]))


@pytest.mark.parametrize('temperature', [750., 770., 790.])
@pytest.mark.parametrize('method', ['picard', 'newton', 'hybrid'])
def test_curie_model_external_temperature_and_conductivity(temperature, method):
    from scikit_femm.benchmarks.team36 import (
        TEAM36_H_TABLE, TEAM36_MU20_TABLE, steel_sigma_from_temperature_c,
    )
    p = magnetic_case()
    model = Team36TemperatureMagneticModel(TEAM36_H_TABLE, TEAM36_MU20_TABLE)
    p.materials['solid'].constitutive_model = model
    p.materials['solid'].Sigma = float(steel_sigma_from_temperature_c(temperature))
    p.materials['solid'].J = 1000
    p.fields['T'] = temperature
    s = Solver(p, nonlinear_method=method, relaxation=.5, max_iter=200)
    s.solve()
    assert s.converged and s.residual_history[-1] < p.precision
    assert p.fields['T'] == temperature
    assert p.material_runtime['solid']['Sigma'] == pytest.approx(float(steel_sigma_from_temperature_c(temperature)))


@pytest.mark.parametrize('method', ['picard', 'newton', 'hybrid'])
def test_nonlinear_complex_current_constraint_is_not_relaxed_away(method):
    from scikit_femm.coupling import CurrentSource, FieldCircuit
    p = magnetic_case()
    p.define_problem(3/(2*np.pi), LengthUnit.METERS, 'planar', precision=1e-9)
    p.materials['solid'].Sigma = 2
    p.materials['solid'].J = 0
    p.materials['solid'].circuit = 'coil'
    p.add_circuit(FieldCircuit(name='coil', materials=['solid'],
                              source=CurrentSource(name='drive', value=1+2j)))
    s = Solver(p, omega=3, nonlinear_method=method, relaxation=.5, max_iter=200)
    u = s.solve()
    assert p.evaluate_circuit_currents(u)['coil'] == pytest.approx(1+2j, rel=3e-9)
    assert s.residual_history[-1] < p.precision


@pytest.mark.parametrize('times', [[0, float('nan')], [0, float('inf')], [1, 0]])
def test_invalid_time_grid(times):
    with pytest.raises(ValueError):
        Solver(AlgebraicProblem(), times=times)


def test_runtime_frequency_promotes_real_forms_before_assembly():
    p = magnetic_case()
    p.materials['solid'].Sigma = 2
    s = Solver(p, omega=3, nonlinear_method='newton')
    u = s.solve()
    assert np.linalg.norm(u.imag) > 0
    assert np.linalg.norm(p.M_linear.imag.data) > 0
    assert s.residual_history[-1] < p.precision


def test_failed_newton_tangent_falls_back_to_picard():
    p = AlgebraicProblem()
    p.residual_jacobian = lambda z, **kw: csr_matrix((8, 8)) if np.iscomplexobj(z) else csr_matrix((len(z)-1, len(z)-1))
    s = Solver(p, times=[0, 1], nonlinear_method='newton', relaxation=.5, max_iter=150)
    s.solve()
    assert s.converged


@pytest.mark.parametrize('method', ['gmres', 'minres'])
def test_legacy_scipy_iterative_tolerance_keyword(monkeypatch, method):
    import scikit_femm.solvers.linear as linear
    received = []
    def old_solver(matrix, rhs, *, tol, maxiter, M, atol=None):
        received.append(tol)
        return np.linalg.solve(matrix.toarray(), rhs), 0
    monkeypatch.setattr(linear, method, old_solver)
    result = linear.solve_linear_system(csr_matrix([[2., 1.], [1., 0.]]), np.array([1., 2.]), method=method)
    assert received == [1e-10]
    assert result.scaled_free_residual < 1e-14


@pytest.mark.parametrize('method', ['picard', 'newton', 'hybrid'])
def test_nonlinear_backward_euler_current_circuit(method):
    from scikit_femm.coupling import CurrentSource, FieldCircuit
    p = magnetic_case()
    p.define_problem(0, LengthUnit.METERS, 'planar', domain=AnalysisDomain.TIME, precision=1e-9)
    p.materials['solid'].Sigma, p.materials['solid'].J = 2., 0.
    p.materials['solid'].circuit = 'coil'
    p.add_field_circuit(FieldCircuit(name='coil', materials=['solid'],
        source=CurrentSource(name='ramp', value=lambda time: time)))
    times = [0, .1, .3]
    s = Solver(p, times=times, nonlinear_method=method, relaxation=.5, max_iter=200)
    previous = s.initial_vector()
    for k in range(1, len(times)):
        u = s.solve_step(k, u_prev=previous, transient=True)
        current = p.evaluate_circuit_currents(u, u_prev=previous, dt=times[k]-times[k-1], transient=True)['coil']
        assert current == pytest.approx(times[k], rel=3e-9)
        assert s.converged and s.residual_history[-1] < p.precision
        previous = u
