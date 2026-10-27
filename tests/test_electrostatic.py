"""Stationary electrostatic analytical, conservation and reference validation."""

import json

import numpy as np
import pytest
from skfem import Basis, MeshTri, MeshQuad, ElementTriP1, ElementTriP2, ElementQuad1, ElementQuad2

from scikit_femm.core import Boundary, Material, LengthUnit
from scikit_femm.materials import ConstantMeshPolicy, StructuredMeshPolicy
from scikit_femm.physics.electrostatic import (
    EPSILON_0, ElectrostaticProblem, ElectrostaticMaterial, ElectrostaticConstitutiveModel,
    IsotropicPermittivityModel, AnisotropicPermittivityModel, TabulatedPermittivityModel,
    ElectrostaticDirichletModel, ElectrostaticNeumannModel, ElectrostaticRobinModel, FloatingConductorModel,
)
from scikit_femm.post import ElectrostaticPostprocessor, capacitance_matrix
from scikit_femm.mesh import build_conforming_interface


FAMILIES = [(MeshTri, ElementTriP1()), (MeshTri, ElementTriP2()),
            (MeshQuad, ElementQuad1()), (MeshQuad, ElementQuad2())]


def make_problem(mesh_type=MeshTri, element=None, *, geomtype='planar', nx=8, ny=6, x=(0., 2.), depth=0.4):
    mesh = mesh_type.init_tensor(np.linspace(*x, nx+1), np.linspace(0, 1, ny+1)).with_boundaries({
        'left': lambda q: q[0] == x[0], 'right': lambda q: q[0] == x[1],
        'bottom': lambda q: q[1] == 0, 'top': lambda q: q[1] == 1,
        'all': lambda q: np.ones(q.shape[1], dtype=bool),
    }).with_subdomains({'dielectric': lambda q: np.ones(q.shape[1], dtype=bool)})
    element = element or (ElementQuad1() if mesh_type is MeshQuad else ElementTriP1())
    p = ElectrostaticProblem(mesh, element, geomtype=geomtype, depth=depth)
    p.add_material(ElectrostaticMaterial('dielectric', constitutive_model=IsotropicPermittivityModel(4)))
    return p


def plates(p, axis='x', voltage=3.):
    low, high = ('left', 'right') if axis == 'x' else ('bottom', 'top')
    p.add_boundary(Boundary(low, ElectrostaticDirichletModel(0)))
    p.add_boundary(Boundary(high, ElectrostaticDirichletModel(voltage)))
    return low, high


@pytest.mark.parametrize('mesh_type,element', FAMILIES)
@pytest.mark.parametrize('geomtype', ['planar', 'axi'])
def test_parallel_plates_field_charge_energy_capacitance(mesh_type, element, geomtype, record_property):
    p = make_problem(mesh_type, element, geomtype=geomtype)
    low, high = plates(p, axis='x' if geomtype == 'planar' else 'z')
    result = p.solve()
    basis = result.system.basis
    exact = 1.5*basis.doflocs[0] if geomtype == 'planar' else 3*basis.doflocs[1]
    c = 4*EPSILON_0*0.4/2 if geomtype == 'planar' else 4*EPSILON_0*4*np.pi
    post = ElectrostaticPostprocessor(result)
    error = float(np.max(abs(result.potential-exact)))
    assert error < 2e-12
    for method in ('reaction', 'energy', 'flux'):
        assert post.capacitance(high, low, method=method) == pytest.approx(c, rel=2e-12)
    assert post.energy() == pytest.approx(0.5*c*9, rel=2e-12)
    assert post.charge(high) == pytest.approx(3*c, rel=2e-12)
    assert post.charge(low) == pytest.approx(-3*c, rel=2e-12)
    assert abs(result.charge_balance)/(3*c) < 2e-12
    assert result.scaled_free_residual < 1e-13
    points = np.array([[0.0, 0.7, 1.9], [0.4, 0.6, 0.8]])
    fields = post.at_points(points)
    expected_e = np.array([-1.5, 0]) if geomtype == 'planar' else np.array([0, -3.0])
    np.testing.assert_allclose(fields['E'], np.broadcast_to(expected_e[:, None], (2, 3)), atol=2e-12)
    np.testing.assert_allclose(fields['D'], fields['E']*4*EPSILON_0, atol=1e-23)
    assert not result.potential.flags.writeable
    record_property('potential_error', error)
    record_property('capacitance_relative_error', abs(post.capacitance(high, low)-c)/c)
    record_property('charge_balance_relative', abs(result.charge_balance)/(3*c))


@pytest.mark.parametrize('mesh_type,element', FAMILIES)
def test_layered_dielectric_shared_interface_and_series_capacitance(mesh_type, element):
    p = make_problem(mesh_type, element)
    p.skmesh = p.skmesh.with_subdomains({'first': lambda x: x[0] < 1, 'second': lambda x: x[0] > 1})
    p.materials = {name: ElectrostaticMaterial(name, constitutive_model=IsotropicPermittivityModel(eps))
                   for name, eps in [('first', 2), ('second', 5)]}
    low, high = plates(p)
    solution = p.solve()
    post = ElectrostaticPostprocessor(solution)
    c = 0.4/(1/(2*EPSILON_0)+1/(5*EPSILON_0))
    assert post.capacitance(high, low) == pytest.approx(c, rel=2e-12)
    parts = post.energy(materials=['first'])+post.energy(materials=['second'])
    assert parts == pytest.approx(post.energy(), rel=1e-12)
    assert post.energy(materials=[]) == 0
    assert post.volume_charge(materials=[]) == 0
    trace = build_conforming_interface(solution.system.basis, 'first', 'second')
    fields = trace.evaluate(solution.potential)
    assert trace.l2_norm(fields.jump) < 1e-12
    fluxes = [-eps*np.sum(g*n, axis=0) for eps, g, n in zip(
        (2*EPSILON_0, 5*EPSILON_0), fields.gradients, trace.quadrature.normals)]
    assert trace.l2_norm(fluxes[0]+fluxes[1])/EPSILON_0 < 1e-11
    assert trace.l2_norm(fields.gradients[0][1]-fields.gradients[1][1]) < 1e-11
    assert solution.system.basis.N == Basis(p.skmesh, p.elemtype).N


@pytest.mark.parametrize('mesh_type,element', FAMILIES)
@pytest.mark.parametrize('geomtype', ['planar', 'axi'])
def test_rotated_anisotropic_patch_and_energy(mesh_type, element, geomtype, record_property):
    p = make_problem(mesh_type, element, geomtype=geomtype, x=(1, 3))
    model = AnisotropicPermittivityModel(2, 7, angle_degrees=30)
    material = p.materials['dielectric']
    material.constitutive_model = model
    gradient = np.array([2., 3.])
    tensor = model.permittivity(n_elements=1)[0]
    displacement = -tensor@gradient
    if geomtype == 'axi':
        material.charge_density = lambda x: displacement[0]/x[0]
    p.add_boundary(Boundary('all', ElectrostaticDirichletModel(lambda x: 2*x[0]+3*x[1])))
    result = p.solve()
    post = ElectrostaticPostprocessor(result)
    assert np.max(abs(result.potential-(2*result.system.basis.doflocs[0]+3*result.system.basis.doflocs[1]))) < 1e-11
    fields = post.at_points([[1.37, 2.61], [0.39, 0.73]])
    expected = np.broadcast_to(displacement[:, None], (2, 2))
    # The rotated tensor nearly cancels Dr; scale by the vector norm rather
    # than dividing by that near-zero component alone.
    error = float(np.linalg.norm(fields['D']-expected)/np.linalg.norm(expected))
    assert error < 1e-11
    record_property('relative_displacement_error', error)
    volume = 0.8 if geomtype == 'planar' else 8*np.pi
    assert post.energy() == pytest.approx(0.5*gradient@tensor@gradient*volume, rel=1e-12)
    assert abs(result.charge_balance)/EPSILON_0 < 1e-10


@pytest.mark.parametrize('mesh_type,element', FAMILIES[1::2])
@pytest.mark.parametrize('geomtype', ['planar', 'axi'])
def test_quadratic_volume_charge_poisson_patch(mesh_type, element, geomtype):
    p = make_problem(mesh_type, element, geomtype=geomtype, x=(0, 1), depth=0.7)
    epsilon = 4*EPSILON_0
    p.materials['dielectric'].charge_density = -epsilon*(4 if geomtype == 'planar' else 6)
    p.add_boundary(Boundary('all', ElectrostaticDirichletModel(lambda x: x[0]**2+x[1]**2)))
    result = p.solve()
    exact = np.sum(result.system.basis.doflocs**2, axis=0)
    assert np.max(abs(result.potential-exact)) < 2e-12
    post = ElectrostaticPostprocessor(result)
    expected_energy = 4/3*epsilon*0.7 if geomtype == 'planar' else 5*np.pi/3*epsilon
    assert post.energy() == pytest.approx(expected_energy, rel=1e-12)
    # Green's identity includes volume-charge and electrode source work.
    work = result.potential@(result.system.rhs+result.native_reactions)
    assert abs(2*post.energy()-work)/EPSILON_0 < 1e-11
    assert abs(result.charge_balance)/EPSILON_0 < 1e-11
    with pytest.raises(ValueError, match='equipotential'):
        post.capacitance('all', 'all')


@pytest.mark.parametrize('left_robin', [False, True])
def test_robin_normal_displacement_sign_and_reference(left_robin):
    p = make_problem(x=(0, 1))
    epsilon = 4*EPSILON_0
    left = ElectrostaticRobinModel(epsilon, -epsilon) if left_robin else ElectrostaticDirichletModel(0)
    p.add_boundary(Boundary('left', left))
    p.add_boundary(Boundary('right', ElectrostaticRobinModel(epsilon, 2*epsilon)))
    result = p.solve()
    assert np.max(abs(result.potential-result.system.basis.doflocs[0])) < 2e-12
    assert abs(result.charge_balance)/epsilon < 1e-12


def test_neumann_charge_compatibility_and_explicit_gauge():
    p = make_problem(x=(0, 1))
    epsilon = 4*EPSILON_0
    p.add_boundary(Boundary('left', ElectrostaticNeumannModel(epsilon)))
    p.add_boundary(Boundary('right', ElectrostaticNeumannModel(-epsilon)))
    with pytest.raises(ValueError, match='explicit potential gauge'):
        p.solve()
    result = p.solve(gauges={0: 0.0})
    assert np.max(abs(result.potential-result.system.basis.doflocs[0])) < 2e-12
    p.materials['dielectric'].charge_density = epsilon
    with pytest.raises(ValueError, match='Incompatible charge'):
        p.solve(gauges={0: 0.0})


def two_gaps():
    mesh = MeshQuad.init_tensor(np.linspace(0, 3, 13), np.linspace(0, 1, 5))
    centers = mesh.p[:, mesh.t].mean(axis=1)
    mesh = mesh.remove_elements(np.flatnonzero((centers[0] > 1) & (centers[0] < 2)))
    return mesh.with_boundaries({'left': lambda x: x[0] == 0, 'right': lambda x: x[0] == 3,
        'floating': lambda x: (x[0] == 1) | (x[0] == 2)}).with_subdomains({
        'dielectric': lambda x: np.ones(x.shape[1], dtype=bool)})


@pytest.mark.parametrize('relative_charge', [0., 0.6])
def test_floating_conductor_potential_charge_and_global_balance(relative_charge):
    p = ElectrostaticProblem(two_gaps(), ElementQuad1(), depth=0.4)
    p.add_material(ElectrostaticMaterial('dielectric', constitutive_model=IsotropicPermittivityModel(4)))
    plates(p, voltage=2)
    charge = relative_charge*4*EPSILON_0*0.4
    p.add_boundary(Boundary('floating', FloatingConductorModel(charge)))
    result = p.solve()
    assert result.conductor_potentials['floating'] == pytest.approx(1+relative_charge/2, abs=1e-12)
    assert result.conductor_charges['floating'] == pytest.approx(charge, abs=1e-24)
    assert abs(result.charge_balance)/EPSILON_0 < 1e-12
    post = ElectrostaticPostprocessor(result)
    if relative_charge == 0:
        assert post.capacitance('right', 'left') == pytest.approx(0.5*4*EPSILON_0*0.4, rel=1e-12)
    else:
        with pytest.raises(ValueError, match='charged floating'):
            post.capacitance('right', 'left')


def test_disconnected_neumann_components_require_each_gauge():
    p = ElectrostaticProblem(two_gaps(), ElementQuad1())
    p.add_material(ElectrostaticMaterial('dielectric'))
    basis = Basis(p.skmesh, p.elemtype)
    first = int(np.flatnonzero(basis.doflocs[0] == 0)[0])
    second = int(np.flatnonzero(basis.doflocs[0] == 3)[0])
    with pytest.raises(ValueError, match='explicit potential gauge'):
        p.solve(gauges={first: 0})
    result = p.solve(gauges={first: 0, second: 1})
    np.testing.assert_allclose(result.potential[basis.doflocs[0] < 1.5], 0, atol=1e-13)
    np.testing.assert_allclose(result.potential[basis.doflocs[0] > 1.5], 1, atol=1e-13)


def test_material_model_policy_and_external_parameter_snapshots():
    policy = ConstantMeshPolicy(mesh_size=0.1)
    material = ElectrostaticMaterial('dielectric', mesh_policy=policy,
        constitutive_model=TabulatedPermittivityModel('T', [0, 100], [2, 4]))
    assert isinstance(material, Material) and material.mesh_policy is policy
    p = make_problem()
    p.materials['dielectric'] = material
    plates(p)
    p.fields['T'] = np.full(p.skmesh.nelements, 50.)
    result = p.solve()
    old = ElectrostaticPostprocessor(result)
    assert old.capacitance('right', 'left') == pytest.approx(3*EPSILON_0*0.4/2)
    p.fields['T'][:] = 100
    new = ElectrostaticPostprocessor(p.solve())
    assert new.capacitance('right', 'left')/old.capacitance('right', 'left') == pytest.approx(4/3)
    assert not result.system.permittivity.flags.writeable
    with pytest.raises(ValueError, match='table range'):
        material.constitutive_model.permittivity(n_elements=1, T=200)
    explicit = TabulatedPermittivityModel('T', [0, 100], [2, 4], extrapolation='constant')
    assert explicit.permittivity(n_elements=1, T=200)[0, 0, 0] == pytest.approx(4*EPSILON_0)


def test_maxwell_capacitance_matrix_reciprocity_energy_and_no_mutation():
    p = make_problem()
    plates(p)
    original = p.boundaries['right'].model
    matrix = capacitance_matrix(p, ['left', 'right'])
    c = 4*EPSILON_0*0.4/2
    np.testing.assert_allclose(matrix.matrix, c*np.array([[1, -1], [-1, 1]]), rtol=2e-12)
    assert matrix.relative_symmetry_error < 1e-13
    assert matrix.relative_row_sum_error < 1e-12
    potential = np.array([1.3, -0.7])
    result = p.solve(voltages=dict(zip(matrix.conductors, potential)))
    assert ElectrostaticPostprocessor(result).energy() == pytest.approx(0.5*potential@matrix.matrix@potential, rel=1e-12)
    assert p.boundaries['right'].model is original and original.potential == 3


@pytest.mark.parametrize('family', ['tri', 'quad'])
def test_manufactured_solution_mesh_refinement(family, record_property):
    rows = []
    for n in (4, 8, 16):
        p = make_problem(MeshTri if family == 'tri' else MeshQuad, nx=n, ny=n, x=(0, 1))
        p.materials['dielectric'].charge_density = lambda x: 8*EPSILON_0*np.pi**2*np.sin(np.pi*x[0])*np.sin(np.pi*x[1])
        p.add_boundary(Boundary('all', ElectrostaticDirichletModel(0)))
        result = p.solve()
        b = result.system.basis
        x, y = b.global_coordinates()
        value = b.interpolate(result.potential)
        exact = np.sin(np.pi*x)*np.sin(np.pi*y)
        gradient = np.array([np.pi*np.cos(np.pi*x)*np.sin(np.pi*y), np.pi*np.sin(np.pi*x)*np.cos(np.pi*y)])
        l2 = np.sqrt(np.sum(b.dx*abs(value-exact)**2))
        h1 = np.sqrt(np.sum(b.dx*np.sum(abs(value.grad-gradient)**2, axis=0)))
        rows.append([n, float(l2), float(h1), result.scaled_free_residual])
    record_property('refinement', json.dumps(rows))
    values = np.asarray(rows)
    assert np.all(values[:-1, 1]/values[1:, 1] > 3)
    assert np.all(values[:-1, 2]/values[1:, 2] > 1.8)


def test_femm_square_capacitor_published_reference(record_property):
    rows = []
    for n in (16, 32, 64):
        mesh = MeshTri.init_tensor(np.linspace(0, 0.02, n+1), np.linspace(0, 0.02, n+1))
        center = mesh.p[:, mesh.t].mean(axis=1)
        mesh = mesh.remove_elements(np.flatnonzero((center[0] < 0.01) & (center[1] < 0.01)))
        mesh = mesh.with_subdomains({'air': lambda x: np.ones(x.shape[1], dtype=bool)}).with_boundaries({
            'inner': lambda x: ((x[0] == 0.01) & (x[1] <= 0.01)) | ((x[1] == 0.01) & (x[0] <= 0.01)),
            'outer': lambda x: (x[0] == 0.02) | (x[1] == 0.02),
        })
        p = ElectrostaticProblem(mesh, depth=1)
        p.add_material(ElectrostaticMaterial('air'))
        p.add_boundary(Boundary('inner', ElectrostaticDirichletModel(1)))
        p.add_boundary(Boundary('outer', ElectrostaticDirichletModel(0)))
        result = p.solve()
        capacitance = 4*ElectrostaticPostprocessor(result).capacitance('inner', 'outer')
        rows.append([n, capacitance, result.scaled_free_residual])
    record_property('femm_square_capacitance', json.dumps(rows))
    assert abs(rows[-1][1]/90.66e-12-1) < 0.02
    assert abs(rows[-1][1]-rows[-2][1]) < abs(rows[-2][1]-rows[-3][1])


@pytest.mark.integration
@pytest.mark.parametrize('recombine', [False, True])
def test_gmsh_material_owned_policy_and_boundary_tags(tmp_path, monkeypatch, recombine):
    from scikit_femm.geometry import Geometry, Node, Line

    monkeypatch.chdir(tmp_path)
    p = ElectrostaticProblem(unit=LengthUnit.CENTIMETERS, depth=100, polyord=2,
                             mesh_file=str(tmp_path/'capacitor.msh'))
    nodes = [Node(0, 0), Node(2, 0), Node(2, 1), Node(0, 1)]
    lines = [Line(nodes[i], nodes[(i+1)%4]) for i in range(4)]
    geometry = Geometry()
    for line in lines:
        geometry.add_line(line)
    p.create_gmsh_geometry(geometry)
    material = ElectrostaticMaterial('air', mesh_size=0.2, mesh_policy=ConstantMeshPolicy(
        mesh_size=0.2, prefer_structured=True,
        structured=StructuredMeshPolicy(nodes_x=7, nodes_y=5, recombine=recombine)))
    p.add_material(material)
    p.define_block_label(Node(1, 0.5), material)
    plates(p, voltage=1)
    p.set_boundary_definition_segment(lines[3].selection_point(), p.boundaries['left'])
    p.set_boundary_definition_segment(lines[1].selection_point(), p.boundaries['right'])
    p.create_skfem_mesh(verbose=0)
    result = p.solve()
    assert p.mesh_cell_type == ('quad' if recombine else 'triangle')
    assert {'left', 'right'}.issubset(p.skmesh.boundaries)
    assert 'air' in p.skmesh.subdomains
    assert ElectrostaticPostprocessor(result).capacitance('right', 'left') == pytest.approx(EPSILON_0*0.01/0.02, rel=2e-12)


@pytest.mark.parametrize('mesh_type', [MeshTri, MeshQuad])
def test_axisymmetric_coaxial_capacitor_refinement_and_raw_flux(mesh_type, record_property):
    rows = []
    for n in (8, 16, 32):
        p = make_problem(mesh_type, geomtype='axi', nx=n, ny=4, x=(1, 2))
        low, high = plates(p, voltage=1)  # Vleft=0, Vright=1
        result = p.solve()
        post = ElectrostaticPostprocessor(result)
        c = 2*np.pi*4*EPSILON_0/np.log(2)
        actual_c = post.capacitance(high, low)
        r = result.system.basis.global_coordinates()[0]
        exact = np.log(r)/np.log(2)
        value = result.system.basis.interpolate(result.potential)
        l2 = np.sqrt(np.sum(result.system.basis.dx*(value-exact)**2))
        raw_error = abs(post.charge(high, method='flux')/c-1)
        rows.append([n, float(l2), abs(actual_c/c-1), raw_error, abs(result.charge_balance)/c])
    record_property('coaxial_refinement', json.dumps(rows))
    values = np.asarray(rows)
    assert np.all(values[:-1, 1]/values[1:, 1] > 3)
    assert np.all(values[:-1, 2]/values[1:, 2] > 3)
    assert np.all(values[:-1, 3]/values[1:, 3] > 1.8)
    assert values[-1, 2] < 1e-4


def test_three_electrode_matrix_reciprocity_charge_and_psd(record_property):
    mesh = MeshQuad.init_tensor(np.linspace(-2, 2, 33), np.linspace(-1, 1, 17))
    center = mesh.p[:, mesh.t].mean(axis=1)
    holes = (np.abs(center[1]) < 0.25) & ((np.abs(center[0]-0.75) < 0.25) | (np.abs(center[0]+0.75) < 0.25))
    mesh = mesh.remove_elements(np.flatnonzero(holes))
    def hole(x, c):
        return (((x[0] == c-0.25) | (x[0] == c+0.25)) & (abs(x[1]) <= 0.25)) | ((abs(x[1]) == 0.25) & (abs(x[0]-c) <= 0.25))
    mesh = mesh.with_boundaries({'left': lambda x: hole(x, -0.75), 'right': lambda x: hole(x, 0.75),
        'ground': lambda x: (abs(x[0]) == 2) | (abs(x[1]) == 1)}).with_subdomains({
            'air': lambda x: np.ones(x.shape[1], dtype=bool)})
    p = ElectrostaticProblem(mesh, ElementQuad1())
    p.add_material(ElectrostaticMaterial('air'))
    for name in ('left', 'right', 'ground'):
        p.add_boundary(Boundary(name, ElectrostaticDirichletModel(0)))
    result = capacitance_matrix(p, ['left', 'right', 'ground'])
    assert result.relative_symmetry_error < 1e-13
    assert result.relative_row_sum_error < 1e-12
    eig = np.linalg.eigvalsh(result.matrix)
    assert eig.min() > -1e-13*np.linalg.norm(result.matrix)
    assert np.count_nonzero(eig > 1e-12*np.max(eig)) == 2
    voltage = np.array([1, -0.5, 0.3])
    solution = p.solve(voltages=dict(zip(result.conductors, voltage)))
    np.testing.assert_allclose([solution.conductor_charges[name] for name in result.conductors], result.matrix@voltage, atol=1e-24)
    assert ElectrostaticPostprocessor(solution).energy() == pytest.approx(0.5*voltage@result.matrix@voltage, rel=1e-12)
    record_property('matrix_symmetry_error', result.relative_symmetry_error)
    record_property('matrix_row_sum_error', result.relative_row_sum_error)


@pytest.mark.parametrize('value', [0, -1, np.nan, np.inf, 2+1j])
def test_invalid_isotropic_material_values(value):
    with pytest.raises(ValueError):
        IsotropicPermittivityModel(value)


def test_invalid_tensor_laws_history_and_assignment():
    class Custom(ElectrostaticConstitutiveModel):
        tensor = np.array([[2., 0.], [0., 2.]])
        def permittivity(self, *, n_elements, **fields):
            return np.broadcast_to(self.tensor, (n_elements, 2, 2))*EPSILON_0
    p = make_problem()
    model = Custom()
    p.materials['dielectric'].constitutive_model = model
    plates(p)
    for tensor, match in [(np.array([[2, 1], [0, 2]]), 'symmetric'), (np.diag([2, -1]), 'positive definite'),
                           (np.eye(2)*(1+1j), 'real numeric')]:
        model.tensor = tensor
        with pytest.raises(ValueError, match=match):
            p.solve()
    model.tensor = np.eye(2)
    model.is_linear = False
    with pytest.raises(ValueError, match='linear in V'):
        p.solve()
    model.is_linear, model.is_history_dependent = True, True
    with pytest.raises(ValueError, match='history-free'):
        p.solve()
    model.is_history_dependent = False
    p.materials['second'] = ElectrostaticMaterial('second')
    p.skmesh = p.skmesh.with_subdomains({'second': p.skmesh.subdomains['dielectric']})
    with pytest.raises(ValueError, match='exactly one'):
        p.solve()
    p.materials.clear()
    with pytest.raises(ValueError, match='exactly one'):
        p.solve()


def test_invalid_sources_boundaries_constraints_and_stationary_scope():
    from skfem import ElementTriP0
    p = make_problem()
    plates(p)
    with pytest.raises(ValueError, match='unanchored'):
        p.solve(gauges={0: 0})
    p.materials['dielectric'].charge_density = 1j
    with pytest.raises(ValueError, match='real numeric'):
        p.solve()
    p.materials['dielectric'].charge_density = 0
    p.boundaries['right'] = Boundary('right', ElectrostaticDirichletModel(1j))
    with pytest.raises(ValueError, match='real numeric'):
        p.solve()
    p.boundaries = {'left': Boundary('left', ElectrostaticDirichletModel(0)),
                     'top': Boundary('top', ElectrostaticDirichletModel(1))}
    with pytest.raises(ValueError, match='Conflicting'):
        p.solve()
    p.boundaries['top'] = Boundary('top', ElectrostaticDirichletModel(0))
    result = p.solve()
    with pytest.raises(ValueError, match='unambiguous'):
        ElectrostaticPostprocessor(result).charge('left')
    p.boundaries = {'left': Boundary('left', FloatingConductorModel()),
                     'top': Boundary('top', FloatingConductorModel())}
    with pytest.raises(ValueError, match='touch or overlap'):
        p.solve(gauges={0: 0})
    p.boundaries = {'right': Boundary('right', ElectrostaticRobinModel(-1, 0))}
    with pytest.raises(ValueError, match='nonnegative'):
        p.solve()
    p.boundaries.clear()
    p.domain = 'frequency'
    with pytest.raises(ValueError, match='stationary'):
        p.solve()
    p.domain, p.elemtype = 'static', ElementTriP0()
    with pytest.raises(ValueError, match='matching scalar'):
        p.solve()


def test_capacitance_rejects_volume_charge_and_ambiguous_electrodes():
    p = make_problem()
    low, high = plates(p)
    p.materials['dielectric'].charge_density = EPSILON_0
    post = ElectrostaticPostprocessor(p.solve())
    with pytest.raises(ValueError, match='charge-free'):
        post.capacitance(high, low)
    with pytest.raises(ValueError, match='charge-free'):
        capacitance_matrix(p, [low, high])
    p.materials['dielectric'].charge_density = 0
    p.boundaries['right'] = Boundary('right', ElectrostaticDirichletModel(0))
    with pytest.raises(ValueError, match='nonzero voltage'):
        ElectrostaticPostprocessor(p.solve()).capacitance(high, low)
    with pytest.raises(ValueError, match='distinct'):
        capacitance_matrix(p, [low, low])


def test_generic_sparse_linear_dirichlet_solver_real_complex_and_singularity():
    from scipy.sparse import csr_matrix
    from scikit_femm.solvers.linear import solve_linear_system
    matrix = csr_matrix([[2., -1.], [-1., 2.]])
    result = solve_linear_system(matrix, np.array([0, 3]), prescribed={0: 1+2j})
    np.testing.assert_allclose(result.solution, [1+2j, 2+1j])
    assert result.scaled_free_residual < 1e-14
    assert not result.solution.flags.writeable
    all_fixed = solve_linear_system(matrix, np.zeros(2), prescribed={0: 1, 1: 2})
    np.testing.assert_allclose(all_fixed.solution, [1, 2])
    with pytest.raises(ValueError, match='Singular'):
        solve_linear_system(csr_matrix((2, 2)), np.zeros(2))
    with pytest.raises(ValueError, match='prescribed'):
        solve_linear_system(matrix, np.zeros(2), prescribed={0.5: 0})


@pytest.mark.parametrize('geomtype', ['planar', 'axi'])
def test_public_capacitor_example(geomtype):
    from examples.electrostatic.capacitor import build_capacitor
    result = build_capacitor(geomtype=geomtype, n=4).solve()
    area = 0.1*0.2 if geomtype == 'planar' else np.pi*0.1**2
    assert ElectrostaticPostprocessor(result).capacitance('plate', 'ground') == pytest.approx(3*EPSILON_0*area/0.01, rel=1e-12)


def test_reconfiguring_quad_problem_keeps_matching_basis():
    p = make_problem(MeshQuad)
    p.define_problem(polyord=2, depth=0.4)
    assert isinstance(p.elemtype, ElementQuad2)
    plates(p)
    assert ElectrostaticPostprocessor(p.solve()).capacitance('right', 'left') == pytest.approx(4*EPSILON_0*0.4/2)


def test_zero_measure_floating_axis_is_rejected():
    p = make_problem(geomtype='axi')
    p.add_boundary(Boundary('left', FloatingConductorModel()))
    p.add_boundary(Boundary('right', ElectrostaticDirichletModel(1)))
    with pytest.raises(ValueError, match='positive-measure'):
        p.solve()


def test_material_table_invalid_input_and_missing_external_fields():
    for parameters in [('', [0, 1], [1, 2]), ('T', [0, 0], [1, 2]), ('T', [0, 1], [1, -2])]:
        with pytest.raises(ValueError):
            TabulatedPermittivityModel(*parameters)
    with pytest.raises(ValueError, match='Principal'):
        AnisotropicPermittivityModel(-1, 2)
    p = make_problem()
    p.materials['dielectric'].constitutive_model = TabulatedPermittivityModel('T', [0, 100], [1, 2])
    plates(p)
    with pytest.raises(ValueError, match='Missing field'):
        p.solve()


def test_shared_scalar_probe_and_generic_residual_input_validation():
    from scikit_femm.post.scalar import ScalarFieldEvaluator
    from scikit_femm.solvers.linear import solve_linear_system
    from scipy.sparse import eye
    basis = Basis(MeshTri(), ElementTriP1())
    evaluator = ScalarFieldEvaluator(basis)
    result = evaluator.at_points(basis.doflocs[0]*(1+2j), [[0.2], [0.3]])
    np.testing.assert_allclose(result['value'], [0.2+0.4j])
    np.testing.assert_allclose(result['gradient'][:, 0], [1+2j, 0])
    with pytest.raises(ValueError, match='scalar FE coefficients'):
        evaluator.at_points(np.zeros(3), [[0.2], [0.3]])
    with pytest.raises(ValueError, match='tolerance'):
        solve_linear_system(eye(2), np.zeros(2), residual_tolerance=0)
