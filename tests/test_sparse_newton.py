"""Actual-discrete-residual directional checks and scalable Newton regressions."""
import numpy as np
import pytest
from scipy.sparse import issparse
from skfem import Basis, MeshTri, MeshQuad, ElementTriP1, ElementTriP2, ElementQuad1, ElementQuad2

from scikit_femm.core import Boundary, AnalysisDomain, LengthUnit
from scikit_femm.solvers import Solver
from scikit_femm.solvers.nonlinear import real_blocks
from scikit_femm.physics.magnetic import (
    MagneticProblem, MagneticMaterial, MagneticDirichletModel, LosslessBHCurveModel,
    LinearOrientedModel, FEMMNonlinearHysteresisBHModel, Team36TemperatureMagneticModel,
)
from scikit_femm.physics.magnetic.materials import MagneticConstitutiveModel
from scikit_femm.physics.thermal import HeatProblem, HeatMaterial, TemperatureDependentThermalModel
from scikit_femm.physics.thermal.boundaries import HeatConvectionRadiationModel, HeatRadiationModel
from scikit_femm.benchmarks.team36_model import Team36PaperModelA, Team36PaperModelB, Team36PaperThermalModel, SurfaceLoss
from scikit_femm.benchmarks.team36 import TEAM36_H_TABLE, TEAM36_MU20_TABLE


FAMILIES = [(MeshTri, ElementTriP1()), (MeshTri, ElementTriP2()),
            (MeshQuad, ElementQuad1()), (MeshQuad, ElementQuad2())]


def mesh_basis(family):
    mesh_type, element = family
    mesh = mesh_type.init_tensor(np.linspace(.01, .03, 4), np.linspace(0, .02, 4))
    mesh = mesh.with_subdomains({'solid': lambda x: np.ones(x.shape[1], bool)})
    mesh = mesh.with_boundaries({'outer': mesh.boundary_facets()})
    return mesh, element


def check_direction(solver, vector, *, previous=None, transient=False, rtol=2e-6):
    solver.prepare_step(1 if transient else 0)
    solver.current_step = 1 if transient else 0
    def assembly(value):
        solver.update_iteration_fields(value[:Basis(solver.problem.skmesh, solver.problem.elemtype).N])
        return solver.assemble_system(u_iter=value, u_prev=previous, transient=transient)
    matrix, rhs, fixed, _ = assembly(vector)
    if len(vector) != len(rhs):
        vector = np.r_[vector, np.full(len(rhs)-len(vector), .1+.2j)]
        matrix, rhs, fixed, _ = assembly(vector)
    jacobian = solver.problem.assemble_residual_jacobian(vector, matrix=matrix,
        u_prev=previous, transient=transient, dt=.3 if transient else None)
    assert issparse(jacobian)
    rng = np.random.default_rng(72)
    direction = rng.normal(size=len(vector))*max(np.max(abs(vector)), 1e-3)
    if np.iscomplexobj(vector): direction = direction+1j*rng.normal(size=len(vector))*max(np.max(abs(vector)), 1e-3)
    if fixed is not None: direction[fixed] = 0
    h = 2e-6
    residuals = []
    for trial in (vector+h*direction, vector-h*direction):
        a, b, _, _ = assembly(trial)
        residuals.append(a @ trial-b)
    measured = real_blocks((residuals[0]-residuals[1])/(2*h))
    exact = jacobian @ real_blocks(direction)
    error = np.linalg.norm(measured-exact)/max(np.linalg.norm(exact), np.finfo(float).tiny)
    assert error < rtol, error
    assert jacobian.nnz < 200*len(vector)
    return error


class TensorLaw(MagneticConstitutiveModel):
    stiffness_linear = False
    coefficient_type = 'tensor'
    iteration_fields = ('Bmag',)
    def reluctivity_tensor(self, *, n_elements, **fields):
        b = np.asarray(fields['Bmag'])
        return dict(nu_xx=1+.2*b*b, nu_xy=.1+.03*b*b,
                    nu_yx=.12+.02*b*b, nu_yy=2+.3*b*b)


@pytest.mark.parametrize('family', FAMILIES)
@pytest.mark.parametrize('geomtype', ['planar', 'axi'])
@pytest.mark.parametrize('kind', ['bh', 'paper-a', 'paper-b', 'legacy', 'tensor', 'oriented', 'hysteretic'])
def test_magnetic_sparse_jacobian_direction(family, geomtype, kind):
    mesh, element = mesh_basis(family)
    problem = MagneticProblem()
    problem.define_problem(3/(2*np.pi), LengthUnit.METERS, geomtype, precision=1e-9)
    problem.skmesh, problem.elemtype = mesh, element
    models = dict(bh=LosslessBHCurveModel([0, .3, 1, 3], [0, .06, .4, 4]),
        **{'paper-a': Team36PaperModelA(), 'paper-b': Team36PaperModelB()},
        legacy=Team36TemperatureMagneticModel(TEAM36_H_TABLE, TEAM36_MU20_TABLE),
        tensor=TensorLaw(), oriented=LinearOrientedModel(2, 3, 37),
        hysteretic=FEMMNonlinearHysteresisBHModel([0, .3, 1, 3], [0, .06, .4, 4], phi_hmax=20))
    problem.materials = {'solid': MagneticMaterial('solid', constitutive_model=models[kind], Sigma=.4, J=1)}
    problem.fields['T'] = np.linspace(700, 820, mesh.nelements)+273.15
    b = Basis(mesh, element)
    x, y = b.doflocs
    vector = (.3+.2j)*x+(2-3j)*x*y+(.1-.05j)*y*y
    check_direction(Solver(problem, omega=3), vector)


@pytest.mark.parametrize('family', FAMILIES)
@pytest.mark.parametrize('geomtype', ['planar', 'axi'])
@pytest.mark.parametrize('kind', ['tables', 'paper'])
def test_thermal_sparse_be_and_boundary_jacobian(family, geomtype, kind):
    mesh, element = mesh_basis(family)
    model = (Team36PaperThermalModel() if kind == 'paper' else
        TemperatureDependentThermalModel(Tax_lambda=[0, 500, 1200], lambdaval=[10, 20, 15],
            Tax_cp=[0, 500, 1200], cpval=[400, 800, 700], rho=7850, temperature_unit='K'))
    problem = HeatProblem(skmesh=mesh, elemtype=element, geomtype=geomtype,
        materials={'solid': HeatMaterial('solid', constitutive_model=model, q=2e4)},
        boundaries={'outer': Boundary('outer', SurfaceLoss(70))})
    b = Basis(mesh, element)
    value = 650+20*b.doflocs[0]/.03+40*b.doflocs[1]/.02
    check_direction(Solver(problem, times=[0, .3]), value, previous=value-8, transient=True)


@pytest.mark.parametrize('kind', ['a', 'b'])
def test_paper_analytic_reluctivity_derivative_including_low_field(kind):
    model = Team36PaperModelA() if kind == 'a' else Team36PaperModelB()
    b = np.array([1e-7, .01, .3, 1., 2., 4.])
    t = np.array([20, 700, 750, 770, 780, 900])+273.15
    h = np.maximum(b*1e-4, 1e-9)
    expected = (model.reluctivity(n_elements=6, Bmag=b+h, T=t)-model.reluctivity(n_elements=6, Bmag=b-h, T=t))/(2*h)
    actual = model.reluctivity_derivative(n_elements=6, Bmag=b, T=t)
    np.testing.assert_allclose(actual, expected, rtol=3e-4, atol=1e-3)


def test_real_transient_magnetic_circuit_jacobian():
    from scikit_femm.coupling import CurrentSource, FieldCircuit
    mesh, element = mesh_basis(FAMILIES[1])
    p = MagneticProblem()
    p.define_problem(0, LengthUnit.METERS, 'axi', domain=AnalysisDomain.TIME)
    p.skmesh, p.elemtype = mesh, element
    p.materials = {'solid': MagneticMaterial('solid', Sigma=2,
        constitutive_model=LosslessBHCurveModel([0, 1, 3], [0, 1, 10]), circuit='port')}
    p.add_circuit(FieldCircuit(name='port', materials=['solid'], source=CurrentSource(name='I', value=.1)))
    b = Basis(mesh, element)
    value = (.2+.1j)*b.doflocs[0]  # Circuit augmentation is complex even for BE.
    check_direction(Solver(p, times=[0, .3]), value, previous=value*.9, transient=True)


@pytest.mark.parametrize('geomtype', ['planar', 'axi'])
@pytest.mark.parametrize('combined', [False, True])
@pytest.mark.parametrize('clamped', [False, True])
def test_radiation_boundary_derivative_matches_actual_routing(geomtype, combined, clamped):
    from scikit_femm.physics.thermal import ConstantThermalModel
    mesh, element = mesh_basis(FAMILIES[3])
    model = HeatConvectionRadiationModel() if combined else HeatRadiationModel()
    p = HeatProblem(skmesh=mesh, elemtype=element, geomtype=geomtype,
        materials={'solid': HeatMaterial('solid', constitutive_model=ConstantThermalModel(k=.1, rho=.01, cp=.1))},
        boundaries={'outer': Boundary('outer', model)})
    # Combined boundary has historically used problem_type, not geomtype.
    p.fields['problem_type'] = geomtype
    b = Basis(mesh, element)
    value = np.full(b.N, .5 if clamped else 700.)
    check_direction(Solver(p, times=[0, .3]), value, previous=value-1, transient=True)


@pytest.mark.parametrize('family', FAMILIES)
@pytest.mark.parametrize('geomtype', ['planar', 'axi'])
@pytest.mark.parametrize('physics', ['electrostatic', 'harmonic', 'transient', 'debye'])
def test_electric_exact_jacobian_and_newton_with_floating_conductor(family, geomtype, physics):
    from scikit_femm.physics.electrostatic import (
        ElectrostaticProblem, ElectrostaticMaterial, IsotropicPermittivityModel,
        ElectrostaticDirichletModel, FloatingConductorModel,
        EQSProblem, EQSMaterial, LinearEQSModel, DebyeEQSModel, EQSFloatingConductorModel,
    )
    mesh, element = mesh_basis(family)
    mesh = mesh.with_boundaries({'left': lambda x: np.isclose(x[0], .01),
                                  'right': lambda x: np.isclose(x[0], .03)})
    if physics == 'electrostatic':
        p = ElectrostaticProblem(mesh, element, geomtype=geomtype)
        p.add_material(ElectrostaticMaterial('solid', constitutive_model=IsotropicPermittivityModel(4)))
        floating = FloatingConductorModel(2e-10)
    else:
        p = EQSProblem(mesh, element, geomtype=geomtype)
        law = DebyeEQSModel(2, 4, .2, conductivity=.01) if physics == 'debye' else LinearEQSModel(4, .01)
        p.add_material(EQSMaterial('solid', constitutive_model=law))
        floating = EQSFloatingConductorModel(2e-3)
    p.add_boundary(Boundary('left', ElectrostaticDirichletModel(.4)))
    p.add_boundary(Boundary('right', floating))
    system = p.assemble() if physics == 'electrostatic' else p.assemble(omega=None if physics == 'transient' else 7.)
    n = system.basis.N
    initial = np.linspace(.1, 2., n)
    kwargs = dict(previous=np.full(n, .4), dt=.3) if physics == 'transient' else {}
    direct = system.solve(**kwargs)
    newton = system.solve(nonlinear_method='newton', initial_solution=initial, **kwargs)
    np.testing.assert_allclose(newton.potential, direct.potential, rtol=3e-12, atol=3e-10)
    assert newton.nonlinear_report['converged'] and newton.nonlinear_report['iterations'] == 1
    direction = np.random.default_rng(43).normal(size=n)
    if physics in ('harmonic', 'debye'): direction = direction+1j*direction[::-1]
    h = 1e-5
    jac = system.jacobian(dt=.3) if physics == 'transient' else system.jacobian()
    measured = (system.residual(initial+h*direction, **kwargs)-system.residual(initial-h*direction, **kwargs))/(2*h)
    np.testing.assert_allclose(jac @ direction, measured, rtol=3e-8, atol=1e-18)


def test_newton_potential_neumann_gauge_and_electric_rc_transient():
    from scikit_femm.physics.electrostatic import (
        EQSProblem, EQSMaterial, LinearEQSModel, ElectrostaticDirichletModel,
    )
    mesh, element = mesh_basis(FAMILIES[1])
    p = EQSProblem(mesh, element)
    p.add_material(EQSMaterial('solid', constitutive_model=LinearEQSModel(4, 2e-11)))
    n = Basis(mesh, element).N
    # Pure Neumann: Newton uses the same explicitly selected gauge.
    result = p.solve_frequency(2., gauges={0: .3}, nonlinear_method='newton')
    np.testing.assert_allclose(result.potential, .3, atol=1e-12)
    p.add_boundary(Boundary('outer', ElectrostaticDirichletModel(.4)))
    initial = np.full(n, .4); initial[10] = .41
    # Select an interior perturbation to preserve the initial boundary trace.
    initial[:] = .4
    inner = np.setdiff1d(np.arange(n), Basis(mesh, element).get_dofs('outer').all())
    initial[inner] += .01
    reference = p.solve_transient([0, .1, .2], initial)
    newton = p.solve_transient([0, .1, .2], initial, nonlinear_method='newton')
    np.testing.assert_allclose(reference.potentials, newton.potentials, atol=2e-13)
    assert all(v.nonlinear_report['iterations'] == 1 for v in newton.steps)


@pytest.mark.parametrize('temperature',[293.15,1023.15,1043.15,1173.15])
def test_paper_strong_field_derivative(temperature):
    law=Team36PaperModelA()
    b=np.array([.01,.5,1.,1.5,2.,2.5,3.,10.]);t=np.full(len(b),temperature)
    h=1e-5
    actual=law.reluctivity_derivative(n_elements=len(b),Bmag=b,T=t)
    expected=(law.reluctivity(n_elements=len(b),Bmag=b+h,T=t)-
              law.reluctivity(n_elements=len(b),Bmag=b-h,T=t))/(2*h)
    np.testing.assert_allclose(actual,expected,rtol=2e-6,atol=1e-5)


def test_affine_newton_validates_inputs_and_keeps_complex_seed():
    from scipy.sparse import eye
    from scikit_femm.solvers.nonlinear import solve_affine_newton
    result,report=solve_affine_newton(eye(2),np.array([1.,2.]),initial_solution=np.array([2+3j,4j]))
    np.testing.assert_allclose(result.solution,[1,2],atol=1e-14)
    assert report['iterations']==1
    for changes in (dict(initial_solution=[np.nan,1]),dict(prescribed={-1:1}),
                    dict(prescribed={0:np.inf}),dict(residual_tolerance=0)):
        with pytest.raises(ValueError):solve_affine_newton(eye(2),np.ones(2),**changes)
    with pytest.raises(ValueError):solve_affine_newton(eye(2),np.ones(3))


def test_custom_temperature_dependent_density_and_capacity_chain_rule():
    from scikit_femm.physics.thermal.materials import ThermalConstitutiveModel
    class Law(ThermalConstitutiveModel):
        iteration_fields=('T',)
        stiffness_linear=False
        mass_linear=False
        def conductivity(self,*,n_elements,**f):return 2+.01*f['T']
        def heat_capacity(self,*,n_elements,**f):return 3+.02*f['T']
        def density(self,*,n_elements,**f):return 4+.03*f['T']
    mesh,element=mesh_basis(FAMILIES[3])
    problem=HeatProblem(skmesh=mesh,elemtype=element,geomtype='axi',
        materials={'solid':HeatMaterial('solid',constitutive_model=Law(),q=5)})
    b=Basis(mesh,element);t=600+100*b.doflocs[0]
    check_direction(Solver(problem,times=[0,.3]),t,previous=t-8,transient=True)


def test_zero_field_and_mesh_identity_invalidate_local_tangent_cache():
    from dataclasses import replace
    mesh,element=mesh_basis(FAMILIES[3])
    p=MagneticProblem();p.define_problem(2,LengthUnit.METERS,'axi')
    p.skmesh,p.elemtype=mesh,element
    p.materials={'solid':MagneticMaterial('solid',constitutive_model=Team36PaperModelA(),Sigma=1)}
    p.fields['T']=293.15
    check_direction(Solver(p),np.zeros(Basis(mesh,element).N,dtype=complex))
    old=p._jacobian_element_cache
    points=mesh.p.copy();points[0]*=1.05
    p.skmesh=replace(mesh,doflocs=points)
    check_direction(Solver(p),(.2+.1j)*Basis(p.skmesh,element).doflocs[0])
    assert p._jacobian_element_cache[0] is p.skmesh and p._jacobian_element_cache is not old
