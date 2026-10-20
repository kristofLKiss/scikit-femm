"""EQS analytical patches, interface currents, charge and RC validation."""

import numpy as np
import pytest
from skfem import Basis, MeshTri, MeshQuad, ElementTriP1, ElementTriP2, ElementQuad1, ElementQuad2

from scikit_femm.core import Boundary
from scikit_femm.materials import ConstantMeshPolicy
from scikit_femm.physics.electrostatic import (
    EPSILON_0, EQSProblem, EQSMaterial, LinearEQSModel, DebyeEQSModel,
    EQSNeumannModel, EQSFloatingConductorModel, EQSRobinModel,
    ElectrostaticDirichletModel, ElectrostaticNeumannModel,
)
from scikit_femm.post import EQSPostprocessor


FAMILIES = [(MeshTri, ElementTriP1()), (MeshTri, ElementTriP2()),
            (MeshQuad, ElementQuad1()), (MeshQuad, ElementQuad2())]


def make_problem(mesh_type=MeshTri, element=None, *, geomtype='planar', n=6, epsilon=4., sigma=2*EPSILON_0):
    mesh = mesh_type.init_tensor(np.linspace(0, 2, n+1), np.linspace(0, 1, n+1))
    mesh = mesh.with_subdomains({'solid': lambda x: np.ones(x.shape[1], bool)}).with_boundaries({
        'left': lambda x: x[0] == 0, 'right': lambda x: x[0] == 2,
        'bottom': lambda x: x[1] == 0, 'top': lambda x: x[1] == 1,
        'all': lambda x: np.ones(x.shape[1], bool),
    })
    p = EQSProblem(mesh, element or (ElementQuad1() if mesh_type is MeshQuad else ElementTriP1()),
                   geomtype=geomtype, depth=.4)
    p.add_material(EQSMaterial('solid', constitutive_model=LinearEQSModel(epsilon, sigma),
                              mesh_policy=ConstantMeshPolicy(.2)))
    return p


def electrodes(p, *, floating=None, voltage=3.):
    low, high = ('left', 'right') if p.geomtype == 'planar' else ('bottom', 'top')
    p.add_boundary(Boundary(low, ElectrostaticDirichletModel(0)))
    model = ElectrostaticDirichletModel(voltage) if floating is None else EQSFloatingConductorModel(floating)
    p.add_boundary(Boundary(high, model))
    return low, high


@pytest.mark.parametrize('mesh_type,element', FAMILIES)
@pytest.mark.parametrize('geomtype', ['planar', 'axi'])
@pytest.mark.parametrize('epsilon', [4., 4-.3j])
def test_plate_admittance_currents_losses_and_complex_power(mesh_type, element, geomtype, epsilon):
    p = make_problem(mesh_type, element, geomtype=geomtype, epsilon=epsilon)
    low, high = electrodes(p)
    omega, gamma = 7., 2*EPSILON_0+7j*epsilon*EPSILON_0
    solution = p.solve_frequency(omega)
    b = solution.system.basis
    exact = 1.5*b.doflocs[0] if geomtype == 'planar' else 3*b.doflocs[1]
    np.testing.assert_allclose(solution.potential, exact, atol=2e-12)
    geometry = .4/2 if geomtype == 'planar' else 4*np.pi
    current = gamma*geometry*3
    pp = EQSPostprocessor(solution)
    assert pp.conductor_current(high) == pytest.approx(current, rel=3e-12)
    assert pp.conductor_current(high, method='flux') == pytest.approx(current, rel=3e-12)
    assert pp.conductor_current(low) == pytest.approx(-current, rel=3e-12)
    losses = pp.losses()
    assert losses['ohmic'] == pytest.approx(.5*2*EPSILON_0*geometry*9, rel=2e-12)
    assert losses['dielectric'] == pytest.approx(.5*7*(-np.imag(epsilon))*EPSILON_0*geometry*9, abs=1e-23)
    balance = pp.power_balance()
    assert abs(balance['residual'])/abs(balance['supplied']) < 2e-12
    assert balance['field'] == pytest.approx(1.5*np.conj(current), rel=2e-12)
    assert pp.power_balance(convention='rms')['supplied'] == pytest.approx(2*balance['supplied'])
    assert abs(solution.current_balance)/abs(current) < 3e-12
    np.testing.assert_allclose(pp.charge_continuity(), solution.native_reactions, atol=1e-22)
    if np.iscomplex(epsilon):
        with pytest.raises(ValueError, match='energy law'):
            pp.energy()
    else:
        assert losses['dielectric'] == 0
        assert pp.energy() == pytest.approx(.25*4*EPSILON_0*geometry*9, rel=2e-12)


@pytest.mark.parametrize('geomtype', ['planar', 'axi'])
def test_complex_floating_electrode_and_point_current(geomtype):
    p = make_problem(geomtype=geomtype)
    current = 1e-9+2e-9j
    low, high = electrodes(p, floating=current)
    solution = p.solve_frequency(3.)
    geometry = .4/2 if geomtype == 'planar' else 4*np.pi
    expected = current/(geometry*(2+12j)*EPSILON_0)
    assert solution.conductor_potentials[high] == pytest.approx(expected, rel=2e-12)
    assert solution.conductor_currents[high] == pytest.approx(current, rel=2e-12)
    data = EQSPostprocessor(solution).at_points(np.array([[.2, .8], [.3, .7]]))
    axis = 0 if geomtype == 'planar' else 1
    assert np.max(abs(data['J_total'][axis]+current/(.4 if axis == 0 else 4*np.pi))) < 1e-21


@pytest.mark.parametrize('mesh_type,element', FAMILIES)
def test_layered_total_current_continuity_and_interface_charge(mesh_type, element):
    p = make_problem(mesh_type, element)
    p.skmesh = p.skmesh.with_subdomains({'first': lambda x: x[0] < 1, 'second': lambda x: x[0] > 1})
    p.materials = {name: EQSMaterial(name, constitutive_model=LinearEQSModel(eps, sig*EPSILON_0))
        for name, eps, sig in [('first', 2, 1), ('second', 5, 4)]}
    electrodes(p)
    solution = p.solve_frequency(3.)
    gamma = EPSILON_0*np.array([1+6j, 4+15j])
    slope = 3/(1/gamma).sum()/gamma
    data = EQSPostprocessor(solution).at_points(np.array([[.5, 1.5], [.42, .42]]))
    np.testing.assert_allclose(data['E'][0], -slope, atol=1e-12)
    np.testing.assert_allclose(data['J_total'][0, 0], data['J_total'][0, 1], atol=1e-23)
    assert abs(data['D'][0, 0]-data['D'][0, 1]) > 1e-13  # free interface charge is allowed
    assert abs(EQSPostprocessor(solution).power_balance()['residual']) < 1e-22


def test_neumann_robin_and_pure_neumann_gauge_signs():
    p = make_problem()
    omega, gamma = 3., (2+12j)*EPSILON_0
    p.boundaries = {'left': Boundary('left', ElectrostaticDirichletModel(0)),
                    'right': Boundary('right', EQSNeumannModel(-1.5*gamma))}
    solution = p.solve_frequency(omega)
    np.testing.assert_allclose(solution.potential, 1.5*solution.system.basis.doflocs[0], atol=2e-12)
    p.boundaries['left'] = Boundary('left', EQSNeumannModel(1.5*gamma))
    with pytest.raises(ValueError, match='gauge'):
        p.solve_frequency(omega)
    solution = p.solve_frequency(omega, gauges={0: 0})
    np.testing.assert_allclose(solution.potential, 1.5*solution.system.basis.doflocs[0], atol=2e-12)
    p.boundaries['right'] = Boundary('right', EQSNeumannModel(0))
    with pytest.raises(ValueError, match='Incompatible'):
        p.solve_frequency(omega, gauges={0: 0})
    sigma = 2*EPSILON_0
    p.boundaries = {'left': Boundary('left', ElectrostaticDirichletModel(0)),
        'right': Boundary('right', EQSRobinModel(2*sigma, 7.5*sigma))}
    solution = p.solve_frequency(0)
    np.testing.assert_allclose(solution.potential, 1.5*solution.system.basis.doflocs[0], atol=2e-12)
    assert abs(EQSPostprocessor(solution).power_balance()['residual']) < 1e-23


@pytest.mark.parametrize('geomtype', ['planar', 'axi'])
@pytest.mark.parametrize('charging', [False, True])
def test_rc_transient_exact_be_charge_current_and_energy_balance(geomtype, charging):
    p = make_problem(geomtype=geomtype, n=3)
    current = 1e-9 if charging else 0.
    low, high = electrodes(p, floating=current)
    basis = Basis(p.skmesh, p.elemtype)
    axis = basis.doflocs[0]/2 if geomtype == 'planar' else basis.doflocs[1]
    initial = np.zeros(basis.N) if charging else 3*axis
    times = np.array([0, .1, .3, .8, 1.])
    result = p.solve_transient(times, initial)
    geometry = .4/2 if geomtype == 'planar' else 4*np.pi
    capacitance, conductance = 4*EPSILON_0*geometry, 2*EPSILON_0*geometry
    expected = 0 if charging else 3.
    for k, step in enumerate(result.steps, 1):
        dt = times[k]-times[k-1]
        expected = (capacitance*expected/dt+current)/(capacitance/dt+conductance)
        assert step.conductor_potentials[high] == pytest.approx(expected, rel=3e-12)
        np.testing.assert_allclose(step.potential, expected*axis, atol=3e-12)
        assert step.conductor_currents[high] == pytest.approx(current, abs=2e-22)
        pp = EQSPostprocessor(step)
        assert pp.conductor_current(high, method='flux') == pytest.approx(current, abs=2e-22)
        assert pp.energy() == pytest.approx(.5*capacitance*expected**2, rel=4e-12)
        report = pp.power_balance()
        scale = abs(report['supplied'])+report['joule']+abs(report['energy_rate'])
        assert abs(report['residual'])/scale < 2e-12
        assert report['algorithmic'] >= 0
        np.testing.assert_allclose(pp.charge_continuity(), step.native_reactions, atol=2e-22)
    assert result.potentials.shape == (5, basis.N)
    assert not result.potentials.flags.writeable


@pytest.mark.parametrize('geomtype', ['planar', 'axi'])
def test_conductive_free_charge_relaxation_and_be_refinement(geomtype, record_property):
    p = make_problem(geomtype=geomtype, n=3)
    p.boundaries = {'all': Boundary('all', ElectrostaticDirichletModel(0))}
    basis = Basis(p.skmesh, p.elemtype)
    initial = np.sin(np.pi*basis.doflocs[0]/2)*np.sin(np.pi*basis.doflocs[1])
    initial[basis.get_dofs().all()] = 0
    errors = []
    for n in (10, 20, 40):
        result = p.solve_transient(np.linspace(0, 2, n+1), initial)
        final = result.steps[-1]
        factor = (1+1/n)**(-n)
        np.testing.assert_allclose(final.potential, initial*factor, atol=2e-14)
        charge = final.system.dielectric_matrix @ initial
        np.testing.assert_allclose(final.nodal_charge, charge*factor, atol=2e-24)
        errors.append(np.max(abs(final.potential-initial*np.exp(-1))))
    assert np.all(np.array(errors[:-1])/errors[1:] > 1.8)
    record_property('BE_errors', str(errors))


def test_debye_passivity_dispersion_and_transient_rejection():
    p = make_problem()
    p.materials['solid'].constitutive_model = DebyeEQSModel(2, 3, .25, conductivity=EPSILON_0)
    electrodes(p)
    for omega in (0, 1, 100):
        solution = p.solve_frequency(omega)
        epsilon = EPSILON_0*(2+3/(1+1j*omega*.25))
        np.testing.assert_allclose(solution.system.permittivity[:, 0, 0], epsilon, rtol=1e-13)
        post = EQSPostprocessor(solution)
        assert post.losses()['dielectric'] >= 0
        assert abs(post.power_balance()['residual']) < 1e-22
        with pytest.raises(ValueError, match='energy law'):
            post.energy()
    with pytest.raises(ValueError, match='frequency-only'):
        p.solve_transient([0, 1], np.zeros(Basis(p.skmesh, p.elemtype).N))


@pytest.mark.parametrize('mesh_type,element', FAMILIES)
def test_rotated_anisotropic_harmonic_patch(mesh_type, element):
    p = make_problem(mesh_type, element)
    epsilon = np.array([[4, 1], [1, 3]])-.1j*np.array([[2, .2], [.2, 1]])
    sigma = EPSILON_0*np.array([[2, .3], [.3, 1]])
    p.materials['solid'].constitutive_model = LinearEQSModel(epsilon, sigma)
    p.boundaries = {'all': Boundary('all', ElectrostaticDirichletModel(lambda x: (2*x[0]+x[1])*(1+2j)))}
    solution = p.solve_frequency(4)
    np.testing.assert_allclose(solution.potential, (2*solution.system.basis.doflocs[0]+solution.system.basis.doflocs[1])*(1+2j), atol=5e-12)
    assert abs(EQSPostprocessor(solution).power_balance()['residual']) < 1e-21


def test_manufactured_complex_volume_source_spatial_refinement(record_property):
    errors = []
    for n in (4, 8, 16):
        p = make_problem(n=n)
        p.boundaries = {'all': Boundary('all', ElectrostaticDirichletModel(0))}
        gamma = (2+12j)*EPSILON_0
        p.materials['solid'].current_density = lambda x: 1.25*np.pi**2*gamma*np.sin(np.pi*x[0]/2)*np.sin(np.pi*x[1])
        solution = p.solve_frequency(3)
        data = EQSPostprocessor(solution).at_quadrature()
        exact = np.sin(np.pi*data['points'][0]/2)*np.sin(np.pi*data['points'][1])
        errors.append(np.sqrt(np.sum(data['weights']*abs(data['V']-exact)**2)))
        assert abs(EQSPostprocessor(solution).power_balance()['residual']) < 1e-22
    assert np.all(np.array(errors[:-1])/errors[1:] > 3.4)
    record_property('spatial_errors', str(errors))


@pytest.mark.parametrize('epsilon,sigma', [(0, 1), (1+.1j, 1), (1, -1), ([[1, 2], [0, 1]], 1)])
def test_invalid_passive_material(epsilon, sigma):
    with pytest.raises(ValueError):
        LinearEQSModel(epsilon, sigma)


def test_invalid_time_initial_conditions_boundary_units_and_callback_errors():
    p = make_problem(n=2)
    electrodes(p)
    n = Basis(p.skmesh, p.elemtype).N
    for times in ([0], [0, 0], [0, np.nan]):
        with pytest.raises(ValueError):
            p.solve_transient(times, np.zeros(n))
    with pytest.raises(ValueError, match='Initial potential'):
        p.solve_transient([0, 1], np.zeros(n))
    p.boundaries['right'] = Boundary('right', ElectrostaticNeumannModel(0))
    with pytest.raises(ValueError, match='different units'):
        p.solve_frequency(1)
    with pytest.raises(ValueError, match='Choose'):
        p.solve()
    p.boundaries = {}
    def invalid_callback(points, time):
        raise TypeError('internal callback failure')
    p.materials['solid'].current_density = invalid_callback
    with pytest.raises(TypeError, match='internal callback failure'):
        p.solve_frequency(1)


@pytest.mark.parametrize('geomtype', ['planar', 'axi'])
def test_series_resistor_capacitor_robin_step_response(geomtype):
    p = make_problem(geomtype=geomtype, n=3, sigma=0.)
    low, high = ('left', 'right') if geomtype == 'planar' else ('bottom', 'top')
    length = 2 if geomtype == 'planar' else 1
    alpha = 4*EPSILON_0/length  # tau = (epsilon/length)/alpha = 1 second
    p.boundaries = {low: Boundary(low, ElectrostaticDirichletModel(0)),
        high: Boundary(high, EQSRobinModel(alpha, 3*alpha))}
    basis = Basis(p.skmesh, p.elemtype)
    axis = basis.doflocs[0]/2 if geomtype == 'planar' else basis.doflocs[1]
    result = p.solve_transient([0, .2, .4, .6], np.zeros(basis.N))
    for n, step in enumerate(result.steps, 1):
        voltage = 3*(1-(1+.2)**(-n))
        np.testing.assert_allclose(step.potential, voltage*axis, atol=2e-12)
        report = EQSPostprocessor(step).power_balance()
        assert abs(report['residual'])/report['supplied'] < 3e-12


def test_pure_displacement_gauge_and_complex_gauge():
    p = make_problem(sigma=0.)
    gamma = 12j*EPSILON_0
    p.boundaries = {'left': Boundary('left', EQSNeumannModel(1.5*gamma)),
                    'right': Boundary('right', EQSNeumannModel(-1.5*gamma))}
    result = p.solve_frequency(3, gauges={0: 2j})
    np.testing.assert_allclose(result.potential, 1.5*result.system.basis.doflocs[0]+2j, atol=2e-12)


def test_importable_rc_example():
    from examples.electrostatic.eqs_rc import run
    harmonic, history = run()
    assert harmonic.scaled_free_residual < 1e-12
    assert history.steps[-1].conductor_potentials['electrode'] == pytest.approx(10/1.05**20, rel=2e-12)


def test_zero_measure_axis_robin_does_not_remove_potential_gauge():
    p = make_problem(geomtype='axi', sigma=0.)
    p.boundaries = {'left': Boundary('left', EQSRobinModel(1.))}
    with pytest.raises(ValueError, match='explicit potential gauge'):
        p.solve_frequency(3)
    solution = p.solve_frequency(3, gauges={0: 0})
    np.testing.assert_array_equal(solution.potential, 0)
