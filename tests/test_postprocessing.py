"""WP3 analytical fields, conductor power and stress reference validation."""

import json
from dataclasses import replace

import numpy as np
import pytest
from skfem import Basis, ElementTriP1, ElementTriP2, ElementQuad1, ElementQuad2, MeshTri, MeshQuad, condense, solve

from scikit_femm.core import AnalysisDomain, LengthUnit
from scikit_femm.coupling import CurrentSource, VoltageSource, FieldCircuit
from scikit_femm.physics.magnetic.problem import (
    MagneticProblem, MagneticMaterial, LinearIsotropicModel, LosslessBHCurveModel,
)
from scikit_femm.post import (
    MagneticFieldEvaluator, PointFluxDensityPostprocessor, JouleLossEvaluator,
    OhmicLossPostprocessor, LinearMagneticEnergyPostprocessor,
    NonlinearBHCurveEnergyPostprocessor, MaxwellStressEvaluator,
    WeightedStressEvaluator, harmonic_stress_mask, MU0,
    DomainAIntegralPostprocessor, AirgapMaxwellForcePostprocessor,
    AirgapMaxwellTorquePostprocessor,
)
from scikit_femm.post.integrals import _bh_energy_density


FAMILIES = [(MeshTri, ElementTriP1()), (MeshTri, ElementTriP2()),
            (MeshQuad, ElementQuad1()), (MeshQuad, ElementQuad2())]


def problem_for(mesh, element, *, geomtype='planar', sigma=3.0, omega=2.0, depth=0.4):
    problem = MagneticProblem()
    problem.define_problem(omega/(2*np.pi), LengthUnit.METERS, geomtype, depth=depth)
    problem.skmesh = mesh.with_subdomains({'solid': lambda x: np.ones(x.shape[1], dtype=bool)})
    problem.elemtype = element
    problem.materials = {'solid': MagneticMaterial(material_name='solid', Sigma=sigma,
                                                  constitutive_model=LinearIsotropicModel(mu=1.0))}
    problem.fields['omega'] = omega
    return problem


@pytest.mark.parametrize('mesh_type,element', FAMILIES)
@pytest.mark.parametrize('geomtype', ['planar', 'axi'])
def test_exact_fe_fields_points_quadrature_and_axis(mesh_type, element, geomtype, record_property):
    mesh = mesh_type.init_tensor(np.linspace(0, 2, 6), np.linspace(0, 1, 5))
    basis = Basis(mesh, element, intorder=5)
    evaluator = MagneticFieldEvaluator(basis, geomtype=geomtype)
    if geomtype == 'planar':
        u = (2*basis.doflocs[0]+3*basis.doflocs[1])*(1+2j)
        expected = np.array([3, -2])*(1+2j)
    else:
        u = 0.3*basis.doflocs[0]*(1+2j)
        expected = np.array([0, 0.6])*(1+2j)
    # Boundary and axis points no longer require finite-difference offsets.
    points = np.array([[0.0, 0.23, 2.0], [0.37, 0.61, 0.83]])
    result = evaluator.at_points(u, points)
    error = float(np.max(abs(result['B']-expected[:, None])))
    # Away from the axis the retained assembly r+1e-10 has O(eps/r) error.
    assert error < 4e-10
    quadrature = evaluator.at_quadrature(u)
    expected_quadrature = np.broadcast_to(expected[:, None, None], quadrature.shape).copy()
    if geomtype == 'axi':
        r = np.asarray(basis.global_coordinates())[0]
        expected_quadrature[1] = 0.3*(1+r/(r+1e-10))*(1+2j)
    np.testing.assert_allclose(quadrature, expected_quadrature, atol=2e-13, rtol=0)
    problem = problem_for(mesh, element, geomtype=geomtype)
    pp = PointFluxDensityPostprocessor('B', points=points, fd_step=1e-2).prepare(problem)
    output = pp.evaluate(u, problem)
    labels = ('Bx', 'By') if geomtype == 'planar' else ('Br', 'Bz')
    np.testing.assert_allclose(output[labels[0]], result['B'][0], atol=1e-13)
    np.testing.assert_allclose(output[labels[1]], result['B'][1], atol=1e-13)
    record_property('field_error', error)


@pytest.mark.parametrize('mesh_type,element', FAMILIES[1::2])
def test_quadratic_point_gradient_exact_and_one_sided_selection(mesh_type, element):
    mesh = mesh_type.init_tensor(np.linspace(0, 1, 5), np.linspace(0, 1, 5))
    basis = Basis(mesh, element)
    u = basis.doflocs[0]**2 + 3*basis.doflocs[0]*basis.doflocs[1]
    points = np.array([[0.37, 0.73], [0.42, 0.68]])
    evaluator = MagneticFieldEvaluator(basis)
    cells = mesh.element_finder()(*points)
    b = evaluator.at_points(u, points, cells=cells)['B']
    np.testing.assert_allclose(b, np.array([3*points[0], -2*points[0]-3*points[1]]), atol=2e-13)
    with pytest.raises(ValueError, match='selected cell'):
        evaluator.at_points(u, points, cells=np.zeros(2, dtype=int))


@pytest.mark.parametrize('mesh_type,element', FAMILIES)
@pytest.mark.parametrize('geomtype', ['planar', 'axi'])
def test_linear_energy_and_reversible_bh_quadrature(mesh_type, element, geomtype, record_property):
    mesh = mesh_type.init_tensor(np.linspace(1, 3, 5), np.linspace(0, 1, 5))
    problem = problem_for(mesh, element, geomtype=geomtype, sigma=0.0)
    basis = Basis(problem.skmesh, element, intorder=5)
    u = basis.doflocs[1] if geomtype == 'planar' else 0.5*(basis.doflocs[0]+1e-10)
    volume = 2*0.4 if geomtype == 'planar' else 8*np.pi
    energy = LinearMagneticEnergyPostprocessor('energy').prepare(problem).evaluate(u)
    assert energy == pytest.approx(volume/2, rel=8e-11, abs=1e-12)
    peak = LinearMagneticEnergyPostprocessor('energy', factor=0.25).prepare(problem).evaluate(u*(1+1j))
    assert peak == pytest.approx(energy, rel=1e-12)
    # H=2*B: W=B**2, including interior-of-segment values.
    problem.materials['solid'].constitutive_model = LosslessBHCurveModel([0, 0.7, 2], [0, 1.4, 4])
    nonlinear = NonlinearBHCurveEnergyPostprocessor('BH').prepare(problem).evaluate(u, problem)
    assert nonlinear == pytest.approx(volume, rel=8e-11, abs=1e-12)
    assert NonlinearBHCurveEnergyPostprocessor('BH').evaluate(u.astype(complex), problem) == pytest.approx(nonlinear)
    record_property('linear_energy_error', float(abs(energy-volume/2)))
    record_property('bh_energy_error', float(abs(nonlinear-volume)))


def test_bh_antiderivative_matches_constitutive_interpolation_and_rejects_lossy_state():
    values = _bh_energy_density(np.array([0, 0.5, 1, 1.5, 2, 3]), [0, 1, 2], [0, 2, 6])
    np.testing.assert_allclose(values, [0, 0.25, 1, 2.5, 5, 11], atol=1e-14)
    for b, h in (([0, 0], [0, 1]), ([0, 1], [1, 2]), ([0, 1], [0, -1])):
        with pytest.raises(ValueError):
            _bh_energy_density(np.array([0.5]), b, h)
    p = problem_for(MeshTri(), ElementTriP1())
    with pytest.raises(ValueError, match='reversible'):
        NonlinearBHCurveEnergyPostprocessor('BH').evaluate(np.ones(4), p)
    with pytest.raises(ValueError, match='real'):
        NonlinearBHCurveEnergyPostprocessor('BH').evaluate(np.ones(4)*(1+1j), p)


@pytest.mark.parametrize('geomtype', ['planar', 'axi'])
@pytest.mark.parametrize('convention,factor', [('peak', 0.5), ('rms', 1.0)])
def test_joule_induction_gradient_cross_term_and_runtime_refresh(geomtype, convention, factor):
    mesh = MeshQuad.init_tensor(np.linspace(1, 3, 5), np.linspace(0, 1, 5))
    problem = problem_for(mesh, ElementQuad1(), geomtype=geomtype, sigma=3, omega=2)
    basis = Basis(problem.skmesh, problem.elemtype)
    u = np.full(basis.N, 1+2j)
    problem.material_runtime = {'solid': {'gradV': 3-1j, 'J': 1000.0}}
    evaluator = JouleLossEvaluator(problem, categories={'solid': 'copper_ohmic'})
    result = evaluator.evaluate(u, convention=convention)
    volume = 0.8 if geomtype == 'planar' else 8*np.pi
    electric = -2j*(1+2j)-(3-1j)
    expected = factor*3*abs(electric)**2*volume
    assert result.total == pytest.approx(expected, rel=1e-13)
    assert result.by_category['copper_ohmic'] == result.total
    assert np.all(result.samples['solid'].power_density >= 0)
    # Impressed J is source work, not a spurious extra heating contribution.
    assert np.any(result.samples['solid'].impressed_source_work_density != 0)
    problem.material_runtime['solid']['Sigma'] = np.full(mesh.nelements, 6.0)
    assert evaluator.evaluate(u, convention=convention).total == pytest.approx(2*expected)
    pp = OhmicLossPostprocessor('P', factor=factor).prepare(problem)
    assert pp.evaluate(u, problem) == pytest.approx(2*expected)
    problem.material_runtime['solid']['gradV'] = 4-2j  # E cancels exactly
    assert pp.evaluate(u, problem) == pytest.approx(0.0, abs=1e-26)


def test_real_backward_euler_loss_and_invalid_inputs():
    p = problem_for(MeshTri(), ElementTriP1(), sigma=2, depth=0.3)
    p.domain = AnalysisDomain.TIME
    p.material_runtime = {'solid': {'gradV': -3.0}}
    e = JouleLossEvaluator(p)
    previous, u = np.zeros(4), np.ones(4)
    result = e.evaluate(u, previous=previous, dt=0.5, convention='instantaneous')
    assert result.total == pytest.approx(0.6)
    pp = OhmicLossPostprocessor('P').prepare(p)
    assert pp.factor == 1.0
    assert pp.evaluate(u, previous=previous, dt=0.5) == pytest.approx(0.6)
    with pytest.raises(ValueError, match='factor=1'):
        OhmicLossPostprocessor('P', factor=0.5).prepare(p)
    assert not result.samples['solid'].power_density.flags.writeable
    with pytest.raises(ValueError, match='previous'):
        e.evaluate(u, convention='instantaneous')
    with pytest.raises(ValueError, match='real'):
        e.evaluate(u+1j, previous=previous, dt=1, convention='instantaneous')
    with pytest.raises(ValueError, match='instantaneous'):
        e.evaluate(u, previous=previous, dt=1)
    for sigma in (-1.0, 1+1j, lambda: 1):
        p.material_runtime['solid']['Sigma'] = sigma
        with pytest.raises(ValueError):
            e.evaluate(u, previous=previous, dt=1, convention='instantaneous')
    with pytest.raises(ValueError, match='Duplicate'):
        JouleLossEvaluator(p, materials=['solid', 'solid'])
    with pytest.raises(ValueError, match='categories'):
        JouleLossEvaluator(p, categories={'solid': 'hysteresis'})
    with pytest.raises(ValueError, match='Conflicting'):
        OhmicLossPostprocessor('P', factor=1, convention='peak')


def test_material_loss_categories_and_elementwise_conductivity():
    mesh = MeshQuad.init_tensor(np.linspace(0, 1, 5), np.linspace(0, 1, 5))
    p = problem_for(mesh, ElementQuad1(), depth=1)
    p.skmesh = mesh.with_subdomains({'copper': lambda x: x[0] < 0.5, 'iron': lambda x: x[0] > 0.5})
    p.materials = {name: MagneticMaterial(material_name=name, Sigma=sigma,
                                         constitutive_model=LinearIsotropicModel(1))
                   for name, sigma in [('copper', 2), ('iron', 4)]}
    p.material_runtime = {'copper': {'gradV': -1, 'Sigma': np.full(8, 2)},
                          'iron': {'gradV': -1, 'Sigma': np.full(16, 4)}}
    result = JouleLossEvaluator(p, categories={'copper': 'copper_ohmic', 'iron': 'iron_eddy'}).evaluate(np.zeros(25), convention='rms')
    assert result.by_category == pytest.approx({'copper_ohmic': 1.0, 'iron_eddy': 2.0})
    assert result.total == pytest.approx(3.0)
    p.skmesh = p.skmesh.with_subdomains({'duplicate': p.skmesh.subdomains['iron']})
    p.materials['duplicate'] = p.materials['iron']
    with pytest.raises(ValueError, match='Overlapping'):
        JouleLossEvaluator(p)


@pytest.mark.parametrize('drive', ['current', 'voltage'])
def test_existing_circuit_solution_recovers_joule_and_terminal_power(drive, record_property):
    mesh = MeshTri.init_tensor(np.linspace(0, 1, 9), np.linspace(0, 1, 9))
    p = problem_for(mesh, ElementTriP1(), sigma=4, depth=1)
    source = CurrentSource(name='I', value=1.0) if drive == 'current' else VoltageSource(name='V', value=0.7)
    p.add_field_circuit(FieldCircuit(name='port', materials=['solid'], source=source, length=1))
    basis = Basis(p.skmesh, p.elemtype)
    p.assemble_stiffness_linear()
    p.assemble_mass_linear()
    rhs = p.assemble_source_rhs()
    p.assemble_circuit_terms()
    matrix = p.K_linear + p.M_total
    boundary = basis.get_dofs().all()
    matrix, rhs, d, prescribed = p.apply_circuits_to_system(matrix, rhs, D=boundary, x=np.zeros(basis.N, dtype=complex))
    augmented = solve(*condense(matrix, rhs, D=d, x=prescribed))
    u = p.split_solution(augmented)
    if drive == 'current':
        current = p.evaluate_circuit_currents(u)['port']
        gradient = p.circuit_gradV['port']
        assert current == pytest.approx(1.0, abs=1e-12)
    else:
        gradient = p._material_imposed_gradV('solid')
        sample = JouleLossEvaluator(p).evaluate(u).samples['solid']
        current = np.sum(sample.conduction_current * sample.weights)
    report = JouleLossEvaluator(p).evaluate(u)
    terminal_power = 0.5*np.real(-gradient*np.conj(current))
    error = float(abs(report.total-terminal_power))
    assert report.total > 0
    assert error < 2e-12
    record_property('terminal_power_balance_error', error)
    if drive == 'current':
        p.circuit_gradV.clear()
        with pytest.raises(ValueError, match='no solved gradV'):
            JouleLossEvaluator(p).evaluate(u)


def _square(basis, halfwidth):
    mesh = basis.mesh
    centers = mesh.p[:, mesh.t].mean(axis=1)
    enclosed = np.flatnonzero(np.max(abs(centers), axis=0) < halfwidth)
    member = np.isin(mesh.f2t, enclosed)
    facets = np.flatnonzero(member.sum(axis=0) == 1)
    return enclosed, facets


def _line_current(basis):
    x, y = basis.doflocs
    radius = np.sqrt(x*x+y*y)
    # Unit mu, I=2*pi, uniform Bx=0.7; regular core is outside integration shell.
    return 0.7*y - np.log(np.maximum(radius, 0.1))


@pytest.mark.parametrize('mesh_type,element', [(MeshTri, ElementTriP1()), (MeshQuad, ElementQuad1())])
def test_contour_and_weighted_stress_lorentz_force_refinement(mesh_type, element, record_property):
    rows = []
    exact_force, center = 2*np.pi*0.7*0.4, (0.2, -0.1)
    for n in (32, 64, 128):
        mesh = mesh_type.init_tensor(np.linspace(-2, 2, n+1), np.linspace(-2, 2, n+1))
        basis = Basis(mesh, element, intorder=5)
        u = _line_current(basis)
        evaluator = MaxwellStressEvaluator(basis, permeability=1, depth=0.4, air_confirmed=True)
        contours = []
        for halfwidth in (0.75, 1.0, 1.25):
            enclosed, facets = _square(basis, halfwidth)
            result = evaluator.on_facets(u, facets, enclosed_elements=enclosed, center=center, intorder=5)
            contours.append(result.force[1])
            reversed_result = evaluator.on_facets(u, facets, enclosed_elements=enclosed, normal_sign=-1, center=center)
            np.testing.assert_allclose(reversed_result.force, -result.force, atol=1e-12)
            assert result.torque == pytest.approx(-center[0]*result.force[1] + center[1]*result.force[0], abs=2e-12)
        inner_cells, inner_facets = _square(basis, 0.5)
        outer_cells, outer_facets = _square(basis, 1.5)
        shell = np.setdiff1d(outer_cells, inner_cells)
        mask = harmonic_stress_mask(basis, shell, basis.get_dofs(facets=inner_facets).all(),
                                    basis.get_dofs(facets=outer_facets).all())
        weighted = WeightedStressEvaluator(basis, permeability=1, depth=0.4, air_confirmed=True).evaluate(u, mask, center=center, intorder=5)
        assert mask.scaled_free_residual < 1e-13
        assert abs(weighted.force[0]) < 1e-12
        assert weighted.torque == pytest.approx(-center[0]*weighted.force[1], abs=2e-12)
        rows.append([n, max(abs(np.array(contours)-exact_force)), abs(weighted.force[1]-exact_force),
                     float(np.ptp(contours)), mask.scaled_free_residual])
        peak = evaluator.on_facets((1+1j)*u, outer_facets, enclosed_elements=outer_cells, convention='peak')
        static = evaluator.on_facets(u, outer_facets, enclosed_elements=outer_cells)
        np.testing.assert_allclose(peak.force, static.force, atol=2e-12)
    record_property('stress_refinement', json.dumps(rows))
    errors = np.array(rows)
    assert np.all(errors[:-1, 1] > errors[1:, 1])
    assert np.all(errors[:-1, 2] > errors[1:, 2])
    assert errors[-1, 1] < 0.02*exact_force
    assert errors[-1, 2] < 0.005*exact_force


def test_axisymmetric_axial_traction_and_restricted_air_metadata():
    mesh = MeshQuad.init_tensor(np.linspace(1, 3, 5), np.linspace(0, 1, 5))
    basis = Basis(mesh, ElementQuad1())
    u = 0.5*(basis.doflocs[0]+1e-10)
    evaluator = MaxwellStressEvaluator(basis, geomtype='axi', permeability=1, air_confirmed=True)
    top = mesh.facets_satisfying(lambda x: x[1] == 1.0)
    result = evaluator.on_facets(u, top, closed=False)
    assert result.force[0] == 0.0
    assert result.force[1] == pytest.approx(4*np.pi, rel=1e-13)
    assert result.torque == 0.0
    with pytest.raises(ValueError, match='closed'):
        evaluator.on_facets(u, top)
    with pytest.raises(ValueError, match='Confirm'):
        MaxwellStressEvaluator(basis)
    p = problem_for(mesh, ElementQuad1(), geomtype='axi', sigma=0)
    p.materials['solid'].constitutive_model = LinearIsotropicModel(1)
    strict = MaxwellStressEvaluator(basis, geomtype='axi', permeability=1, air_confirmed=True, problem=p)
    strict.on_facets(u, top, closed=False)
    p.materials['solid'].Sigma = 1
    with pytest.raises(ValueError, match='conductor'):
        strict.on_facets(u, top, closed=False)
    p.materials['solid'].Sigma = 0
    p.materials['solid'].constitutive_model = LinearIsotropicModel(2)
    with pytest.raises(ValueError, match='permeability'):
        strict.on_facets(u, top, closed=False)


def test_invalid_axis_and_stress_orientation_and_mask_boundaries():
    mesh = MeshTri.init_tensor(np.linspace(0, 1, 5), np.linspace(0, 1, 5))
    basis = Basis(mesh, ElementTriP1())
    with pytest.raises(ValueError, match='axis'):
        MagneticFieldEvaluator(basis, geomtype='axi').at_points(np.ones(basis.N), [0.0, 0.3])
    with pytest.raises(ValueError, match='nonnegative'):
        MagneticFieldEvaluator(Basis(mesh.translated(np.array([-1., 0.])), ElementTriP1()), geomtype='axi')
    evaluator = MaxwellStressEvaluator(basis, air_confirmed=True)
    interior = np.flatnonzero(mesh.f2t[1] >= 0)[:1]
    with pytest.raises(ValueError, match='enclosed_elements'):
        evaluator.on_facets(np.zeros(basis.N), interior, closed=False)
    with pytest.raises(ValueError, match='disjoint'):
        harmonic_stress_mask(basis, np.arange(mesh.nelements), np.array([0]), np.array([0]))
    with pytest.raises(ValueError, match='all and only'):
        harmonic_stress_mask(basis, np.arange(mesh.nelements), np.array([0]), np.array([1]))
    with pytest.raises(ValueError, match='Instantaneous'):
        evaluator.on_facets((1+1j)*basis.doflocs[0], mesh.boundary_facets())


def test_dc_gradient_only_and_ohmic_legacy_modes():
    p = problem_for(MeshQuad(), ElementQuad1(), omega=0, sigma=5, depth=0.2)
    p.material_runtime = {'solid': {'gradV': -3.0}}
    expected = 5*9*0.2
    report = JouleLossEvaluator(p).evaluate(np.zeros(4), convention='dc')
    assert report.total == pytest.approx(expected)
    for mode, result in [('real', expected), ('abs', expected), ('imag', 0.0), ('complex', complex(expected))]:
        pp = OhmicLossPostprocessor('P', convention='dc', mode=mode).prepare(p)
        assert pp.evaluate(np.zeros(4)) == pytest.approx(result)
    with pytest.raises(ValueError, match='omega=0'):
        JouleLossEvaluator(p).evaluate(np.zeros(4), omega=1, convention='dc')


def test_backward_euler_circuit_power_includes_storage_and_algorithmic_dissipation(record_property):
    mesh = MeshTri.init_tensor(np.linspace(0, 1, 9), np.linspace(0, 1, 9))
    p = problem_for(mesh, ElementTriP1(), sigma=4, depth=1, omega=0)
    p.domain = AnalysisDomain.TIME
    p.dtype = float
    p.init_problem()
    p.add_field_circuit(FieldCircuit(name='port', materials=['solid'], source=CurrentSource(name='I', value=1)))
    basis = Basis(p.skmesh, p.elemtype)
    previous, dt = np.zeros(basis.N), 0.1
    p.assemble_stiffness_linear()
    p.assemble_mass_linear()
    rhs = p.assemble_source_rhs() + p.M_total @ previous/dt
    p.assemble_circuit_terms()
    matrix, rhs, boundary, prescribed = p.apply_circuits_to_system(
        p.K_linear+p.M_total/dt, rhs, D=basis.get_dofs().all(), x=np.zeros(basis.N),
        u_prev=previous, dt=dt, transient=True)
    u = p.split_solution(solve(*condense(matrix, rhs, D=boundary, x=prescribed)))
    # Existing circuit augmentation can retain a complex dtype for real data.
    assert np.max(abs(np.imag(u))) == 0.0
    current = p.evaluate_circuit_currents(u, u_prev=previous, dt=dt, transient=True)['port']
    power = JouleLossEvaluator(p).evaluate(u, previous=previous, dt=dt, convention='instantaneous').total
    input_power = float(np.real(-p.circuit_gradV['port']*current))
    delta = u-previous
    storage_rate = float(np.real(np.vdot(u, p.K_linear@u)-np.vdot(previous, p.K_linear@previous)))/(2*dt)
    be_dissipation = float(np.real(np.vdot(delta, p.K_linear@delta)))/(2*dt)
    error = abs(input_power-power-storage_rate-be_dissipation)
    assert error < 2e-12
    assert current == pytest.approx(1.0, abs=1e-12)
    record_property('be_power_balance_error', error)


def test_weighted_mask_mesh_ownership_and_axisymmetric_restriction():
    mesh = MeshQuad.init_tensor(np.linspace(-2, 2, 17), np.linspace(-2, 2, 17))
    basis = Basis(mesh, ElementQuad1())
    inner, inner_facets = _square(basis, 0.5)
    outer, outer_facets = _square(basis, 1.5)
    mask = harmonic_stress_mask(basis, np.setdiff1d(outer, inner), basis.get_dofs(facets=inner_facets).all(),
                                basis.get_dofs(facets=outer_facets).all())
    assert not mask.values.flags.writeable
    foreign = Basis(mesh.translated(np.array([0.1, 0])), basis.elem)
    with pytest.raises(ValueError, match='same native'):
        WeightedStressEvaluator(foreign, air_confirmed=True).evaluate(np.zeros(basis.N), mask)
    positive_mesh = MeshQuad.init_tensor(np.linspace(1, 2, 3), np.linspace(0, 1, 3))
    axi = WeightedStressEvaluator(Basis(positive_mesh, ElementQuad1()), geomtype='axi', air_confirmed=True)
    with pytest.raises(NotImplementedError, match='planar'):
        axi.evaluate(np.zeros(9), mask)


def test_empty_and_duplicate_integral_selections_and_public_stress_reference():
    mesh = MeshQuad.init_tensor(np.linspace(0, 1, 5), np.linspace(0, 1, 5))
    p = problem_for(mesh, ElementQuad1(), sigma=0, depth=0.4)
    basis = Basis(p.skmesh, p.elemtype)
    u = basis.doflocs[0]*basis.doflocs[1]
    for constructor in (LinearMagneticEnergyPostprocessor, DomainAIntegralPostprocessor):
        assert constructor('empty', materials=[]).prepare(p).evaluate(u) == 0.0
        with pytest.raises(ValueError, match='Duplicate'):
            constructor('duplicate', materials=['solid', 'solid']).prepare(p)
    # Compare the new direct stress tensor with the retained quadratic forms,
    # including complex conjugation, planar depth and a translated moment arm.
    u = u*(0.7+0.4j)
    facets = p.skmesh.facets_satisfying(lambda x: x[0] == 1)
    direct = MaxwellStressEvaluator(basis, depth=0.4, air_confirmed=True).on_facets(
        u, facets, closed=False, convention='peak', center=(0.2, -0.1))
    old_force = AirgapMaxwellForcePostprocessor('force', facets=facets, time_average=True).prepare(p).evaluate(u)
    old_torque = AirgapMaxwellTorquePostprocessor('torque', facets=facets, factor=0.5,
                                                 center=(0.2, -0.1)).prepare(p).evaluate(u)
    np.testing.assert_allclose(direct.force, [old_force['Fx'], old_force['Fy']], rtol=1e-13, atol=1e-10)
    assert direct.torque == pytest.approx(old_torque, rel=1e-13)


def test_graded_quad_field_and_power_quadrature():
    # Existing material-owned mesh grading creates nonuniform straight cells;
    # the evaluator must use physical derivatives and measures on them.
    x = np.r_[0.0, np.geomspace(1e-3, 1.0, 12)]
    mesh = MeshQuad.init_tensor(x, np.linspace(0, 1, 7))
    p = problem_for(mesh, ElementQuad2(), sigma=3, depth=0.7)
    basis = Basis(p.skmesh, p.elemtype)
    u = basis.doflocs[0]**2
    points = np.array([[0.0004, 0.037, 0.73], [0.13, 0.63, 0.33]])
    b = MagneticFieldEvaluator(basis).at_points(u, points)['B']
    np.testing.assert_allclose(b[0], 0, atol=1e-13)
    np.testing.assert_allclose(b[1], -2*points[0], atol=1e-13)
    loss = JouleLossEvaluator(p, intorder=6).evaluate(u, convention='peak')
    # E=-j*2*x^2, integral x^4 dx=1/5.
    assert loss.total == pytest.approx(0.5*3*4*0.7/5, rel=1e-13)


@pytest.mark.parametrize('mesh_type,element', FAMILIES)
def test_axisymmetric_varying_field_power_integrates_radial_metric(mesh_type, element):
    mesh = mesh_type.init_tensor(np.linspace(1, 3, 3), np.linspace(0, 1, 3))
    p = problem_for(mesh, element, geomtype='axi', sigma=3, omega=2)
    p.material_runtime = {'solid': {'gradV': -0.7+0.4j}}
    basis = Basis(p.skmesh, element)
    u = basis.doflocs[0]*(1+2j)
    # p=3/2*(20*r^2+7.2*r+0.65), dV=2*pi*r dr dz.
    expected = 1395*np.pi
    result = JouleLossEvaluator(p).evaluate(u)
    assert result.total == pytest.approx(expected, rel=2e-14)


@pytest.mark.parametrize('mesh_type,element', [(MeshTri, ElementTriP1()), (MeshQuad, ElementQuad1())])
def test_nonzero_dipole_torque_reference_and_shell_refinement(mesh_type, element, record_property):
    rows = []
    # Opposite line currents +/-2*pi at x=+/-a in uniform Bx: net F=0,
    # torque=2*a*I*Bx*depth. Mutual-current forces exert no net torque.
    a, exact_torque = 0.25, 2*0.25*2*np.pi*0.7*0.4
    for n in (32, 64, 128):
        mesh = mesh_type.init_tensor(np.linspace(-2, 2, n+1), np.linspace(-2, 2, n+1))
        basis = Basis(mesh, element, intorder=5)
        x, y = basis.doflocs
        first = np.maximum(np.hypot(x-a, y), 0.05)
        second = np.maximum(np.hypot(x+a, y), 0.05)
        u = 0.7*y-np.log(first)+np.log(second)
        enclosed, facets = _square(basis, 1.0)
        result = MaxwellStressEvaluator(basis, permeability=1, depth=0.4, air_confirmed=True).on_facets(
            u, facets, enclosed_elements=enclosed, intorder=5)
        inner, inner_facets = _square(basis, 0.5)
        outer, outer_facets = _square(basis, 1.5)
        mask = harmonic_stress_mask(basis, np.setdiff1d(outer, inner), basis.get_dofs(facets=inner_facets).all(),
                                    basis.get_dofs(facets=outer_facets).all())
        weighted = WeightedStressEvaluator(basis, permeability=1, depth=0.4, air_confirmed=True).evaluate(u, mask, intorder=5)
        np.testing.assert_allclose(result.force, 0.0, atol=2e-11)
        np.testing.assert_allclose(weighted.force, 0.0, atol=2e-11)
        rows.append([n, abs(result.torque-exact_torque), abs(weighted.torque-exact_torque)])
    record_property('torque_refinement', json.dumps(rows))
    errors = np.array(rows)
    assert np.all(errors[:-1, 1] > errors[1:, 1])
    assert np.all(errors[:-1, 2] > errors[1:, 2])
    assert errors[-1, 1] < 0.02*exact_torque
    assert errors[-1, 2] < 0.005*exact_torque


def test_strict_stress_rejects_contours_on_material_interfaces():
    mesh = MeshQuad.init_tensor(np.linspace(0, 1, 5), np.linspace(0, 1, 5))
    p = problem_for(mesh, ElementQuad1(), sigma=0)
    p.skmesh = mesh.with_subdomains({'air': lambda x: x[0] < 0.5, 'iron': lambda x: x[0] > 0.5})
    p.materials = {name: MagneticMaterial(material_name=name, Sigma=0, constitutive_model=LinearIsotropicModel(mu))
                   for name, mu in [('air', 1), ('iron', 2)]}
    basis = Basis(p.skmesh, p.elemtype)
    facets = p.skmesh.facets_satisfying(lambda x: x[0] == 0.5)
    strict = MaxwellStressEvaluator(basis, air_confirmed=True, permeability=1, problem=p)
    with pytest.raises(ValueError, match='permeability'):
        strict.on_facets(basis.doflocs[0], facets, enclosed_elements=p.skmesh.subdomains['air'], closed=False)
