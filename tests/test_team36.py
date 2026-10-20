"""WP7 geometry, conservative transfer and coupled-execution acceptance."""

from dataclasses import replace
import json

import gmsh
import numpy as np
import pytest
from skfem import Basis, FacetBasis, MeshTri, ElementTriP1

from scikit_femm.benchmarks.team36_model import (
    Team36Parameters, BILLET_NAMES, SurfaceLoss, build_team36,Team36BatchedMagneticModel,
)
from scikit_femm.benchmarks.team36_run import (
    requested_times, transfer_joule_source, run_team36, solve_magnetic_state,
)
from scikit_femm.post.losses import JouleLossEvaluator
from scikit_femm.post.scalar import volume_weights


def coarse_parameters(**options):
    values = dict(core_dr_m=.005,skin_dr_m=.00025,bulk_dz_m=.05,
        end_dz_m=.0005,copper_size_m=.01,air_size_m=.05,order=1,half_turns=2)
    values.update(options)
    return replace(Team36Parameters(),**values)


@pytest.fixture
def setup(tmp_path):
    return build_team36(coarse_parameters(),output_directory=tmp_path)


def test_requested_70_second_grid_contains_all_reference_times():
    times = requested_times()
    assert len(times)==171
    np.testing.assert_allclose(np.diff(times[:51]),.2,rtol=0,atol=2e-15)
    np.testing.assert_array_equal(np.diff(times[50:]),.5)
    assert times[0]==0 and times[-1]==70
    for time in (12.5,25.,49.5,62.5):
        assert np.count_nonzero(times==time)==1
    with pytest.raises(ValueError):
        requested_times(10.1)


def test_reference_coil_dimensions_and_integrated_current():
    p=Team36Parameters()
    starts=.5*p.turn_gap_m+np.arange(p.half_turns)*(p.turn_axial_length_m+p.turn_gap_m)
    assert starts[-1]+p.turn_axial_length_m==pytest.approx(.5)
    assert p.copper_area_m2==pytest.approx(.000324)
    assert (p.current_rms_a/p.copper_area_m2)*p.copper_area_m2==pytest.approx(3500.)
    assert sum((b[2]-b[0])*(b[3]-b[1]) for b in p.patches.values())==pytest.approx(.015)


def test_structured_billet_tags_exact_bounds_and_shared_dofs(setup):
    assert not gmsh.isInitialized()
    p, em, heat = setup.params, setup.em, setup.heat
    assert em.mesh_cell_type=='triangle'
    assert set(BILLET_NAMES)<=set(em.skmesh.subdomains)
    assert set(heat.skmesh.boundaries)=={'axis','midplane','surface','end'}
    assert all(len(facets)>0 for facets in heat.skmesh.boundaries.values())
    assert heat.skmesh.p.min()==0.
    assert heat.skmesh.p[0].max()==pytest.approx(p.radius_m,abs=1e-14)
    assert heat.skmesh.p[1].max()==pytest.approx(p.half_length_m,abs=1e-14)
    for name, patch in setup.mesh_report['patches'].items():
        assert patch['dr_max_m']<= (p.skin_dr_m if 'skin' in name else p.core_dr_m)*(1+1e-8)
        assert patch['dz_max_m']<= (p.end_dz_m if 'end' in name else p.bulk_dz_m)*(1+1e-8)
    assert setup.mesh_report['patches']['billet_skin']['dz_max_m']>100*p.skin_dr_m
    basis=Basis(em.skmesh,em.elemtype)
    u=basis.doflocs[0]*(1+2j)+basis.doflocs[1]
    for interface in setup.interfaces:
        assert interface.l2_norm(interface.evaluate(u).jump)<1e-13
        difference=interface.trace_operators[0]-interface.trace_operators[1]
        assert np.max(abs(difference.data),initial=0)<2e-13
    np.testing.assert_allclose(heat.skmesh.p[:,heat.skmesh.t].mean(axis=1),
                              em.skmesh.p[:,em.skmesh.t[:,setup.em_cells]].mean(axis=1),atol=0)


@pytest.mark.parametrize('order',[1,2])
def test_parent_cell_transfer_conserves_full_axisymmetric_power(tmp_path,order):
    setup=build_team36(coarse_parameters(order=order),output_directory=tmp_path)
    basis=Basis(setup.em.skmesh,setup.em.elemtype)
    u=(.003+.002j)*basis.doflocs[0]
    losses=JouleLossEvaluator(setup.em,materials=BILLET_NAMES)
    report=losses.evaluate(u,omega=2*np.pi*2000,convention='rms')
    error=transfer_joule_source(setup,report)
    assert error<2e-14
    sigma=setup.em.materials[BILLET_NAMES[0]].Sigma
    # Half-cylinder integral of sigma*omega^2*|c*r|^2 * 2*pi*r dr dz.
    p=setup.params
    expected=sigma*(2*np.pi*2000)**2*abs(.003+.002j)**2*2*np.pi*p.half_length_m*p.radius_m**4/4
    assert report.total==pytest.approx(expected,rel=1e-12)
    assert setup.source.values.min()>0


@pytest.mark.parametrize('temperature',[293.15,1100.])
@pytest.mark.parametrize('surface',['side','end'])
def test_composite_boundary_matches_analytical_cylinder_loss(temperature,surface):
    radius,height=.03,.5
    mesh=MeshTri.init_tensor(np.linspace(0,radius,5),np.linspace(0,height,5)).with_boundaries({
        'side':lambda x: np.isclose(x[0],radius),'end':lambda x: np.isclose(x[1],height)})
    basis=Basis(mesh,ElementTriP1())
    fb=FacetBasis(mesh,ElementTriP1(),facets=mesh.boundaries[surface])
    model=SurfaceLoss(70 if surface=='side' else 25)
    u=np.full(basis.N,temperature)
    kb,rb=model.assemble(fb,geomtype='axi',u_iter=u)
    area=2*np.pi*radius*height if surface=='side' else np.pi*radius**2
    expected=area*(7*(temperature-model.Tinf)+.8*5.670374419e-8*(temperature**4-model.Tinf**4))
    # Preserve the established thermal forms' r+1e-12 regularization. Its
    # analytical relative effect is eps/R on the side, 2*eps/R on the end.
    regularization=1e-12/radius*(1 if surface=='side' else 2)
    assert float(np.sum(kb@u-rb))==pytest.approx(expected*(1+regularization),rel=1e-11,abs=1e-10)


@pytest.mark.integration
def test_short_staggered_run_balances_and_restart(tmp_path):
    p=coarse_parameters(em_precision=1e-7,heat_precision=1e-9)
    result=run_team36(p,times=[0.,.2,.4],output_directory=tmp_path,verbose=False,profile_points=11)
    assert result.T_hist.shape==(3,result.setup.mesh_report['thermal_dofs'])
    assert np.all(np.isfinite(result.T_hist))
    assert result.T_hist[-1].max()>result.T_hist[0].max()
    assert result.diagnostics[-1]['energy_j']>0
    assert max(row['em_residual'] for row in result.diagnostics)<=p.em_precision
    assert max(row['heat_residual'] for row in result.diagnostics)<=p.heat_precision
    assert max(row['transfer_relative'] for row in result.diagnostics)<1e-12
    assert max(row['balance_relative'] for row in result.diagnostics)<2e-5
    before=result.T_hist.copy()
    resumed=run_team36(p,times=[0.,.2,.4],output_directory=tmp_path,resume=True,verbose=False,profile_points=11)
    np.testing.assert_array_equal(resumed.T_hist,before)
    assert json.loads((tmp_path/'progress.json').read_text())['completed']
    assert (tmp_path/'profile_000.0s.csv').exists()
    with pytest.raises(FileExistsError):
        run_team36(p,times=[0.,.2,.4],output_directory=tmp_path,verbose=False)


def test_anderson_and_picard_solve_the_same_magnetic_equations(setup):
    initial=np.full(setup.mesh_report['thermal_dofs'],293.15)
    setup.params=replace(setup.params,em_precision=1e-9,em_method='picard')
    setup.em.precision=setup.params.em_precision
    picard,report_p=solve_magnetic_state(setup,initial)
    setup.params=replace(setup.params,em_method='anderson')
    accelerated,report_a=solve_magnetic_state(setup,initial)
    basis=Basis(setup.em.skmesh,setup.em.elemtype)
    a=basis.interpolate(accelerated); b=basis.interpolate(picard)
    weights=volume_weights(basis,'axi')
    relative=np.sqrt(np.sum(weights*abs(a-b)**2)/np.sum(weights*abs(b)**2))
    assert relative<2e-7
    for report in (report_p,report_a):
        assert report['converged'] and report['residual']<=1e-9


def test_plotting_exports_reference_counterparts(tmp_path):
    from scikit_femm.benchmarks.team36_plots import create_plots,load_result
    result=run_team36(coarse_parameters(),times=[0.,.2],output_directory=tmp_path,
                      verbose=False,profile_points=11)
    # Plot layout coverage at reference instants; these copies are layout-only
    # test data, never reference curves or simulated long-time results.
    for time in (12.5,25.,49.5,62.5):
        (tmp_path/f'profile_{time:05.1f}s.csv').write_bytes((tmp_path/'profile_000.0s.csv').read_bytes())
    restored=load_result(tmp_path)
    np.testing.assert_array_equal(restored.T_hist,result.T_hist)
    files=create_plots(restored)
    assert len(files)==20
    assert all(__import__('pathlib').Path(name).stat().st_size>1000 for name in files)


@pytest.mark.parametrize('unit',['K','C'])
def test_batched_model_matches_scalar_oracle_for_curie_and_high_fields(unit):
    from scikit_femm.benchmarks.team36 import TEAM36_H_TABLE,TEAM36_MU20_TABLE
    from scikit_femm.physics.magnetic import Team36TemperatureMagneticModel
    rng=np.random.default_rng(36)
    t=np.r_[np.linspace(0,1000,300),np.full(100,770.),rng.uniform(740,800,100)]
    b=np.r_[np.geomspace(1e-14,20.,300),rng.uniform(0,5,200)]
    if unit=='K':
        t=t+273.15
    fields=dict(T=t,Bmag=b)
    reference=Team36TemperatureMagneticModel(TEAM36_H_TABLE,TEAM36_MU20_TABLE,temperature_unit=unit)
    batch=Team36BatchedMagneticModel(TEAM36_H_TABLE,TEAM36_MU20_TABLE,temperature_unit=unit)
    np.testing.assert_allclose(batch.reluctivity(n_elements=len(t),**fields),
        reference.reluctivity(n_elements=len(t),**fields),rtol=3e-15,atol=0)
    fields['T']=np.full(len(t),t[0])
    np.testing.assert_array_equal(batch.reluctivity(n_elements=len(t),**fields),
        reference.reluctivity(n_elements=len(t),**fields))


@pytest.mark.parametrize('complex_field',[False,True])
def test_recycled_linear_solver_checks_current_matrix_and_refreshes(complex_field):
    from scipy.sparse import diags
    from scipy.sparse.linalg import spsolve
    from scikit_femm.solvers.recycling import RecycledLUSolver
    n=100
    matrix=diags([-np.ones(n-1),3*np.ones(n),-np.ones(n-1)],[-1,0,1],format='csc')
    if complex_field:
        matrix=matrix+1j*diags(np.linspace(.1,1,n))
    rhs=np.linspace(0,1,n)
    linear=RecycledLUSolver()
    linear(matrix,rhs)
    changed=matrix+diags(np.linspace(0,.01,n))
    np.testing.assert_allclose(linear(changed,rhs),spsolve(changed,rhs),rtol=2e-11,atol=2e-12)
    assert linear.factorizations==1 and linear.krylov_iterations>0
    linear.invalidate()  # Required for equal-size remeshing or DOF reordering.
    linear(changed,rhs)
    assert linear.factorizations==2
    linear.max_krylov=1
    changed=matrix+diags(np.linspace(1,100,n))
    np.testing.assert_allclose(linear(changed,rhs),spsolve(changed,rhs),rtol=2e-11,atol=2e-12)
    assert linear.direct_recoveries>=1
    with pytest.raises(ValueError):
        linear(diags(np.zeros(n),format='csc'),rhs)


def test_output_lock_prevents_concurrent_checkpoint_writers(tmp_path):
    from scikit_femm.benchmarks.team36_run import _output_lock
    with _output_lock(tmp_path):
        with pytest.raises(FileExistsError,match='Another TEAM36 writer'):
            run_team36(coarse_parameters(),times=[0.,.2],output_directory=tmp_path,verbose=False)
    with _output_lock(tmp_path):
        pass  # Lock is reusable after normal or exceptional exit.


@pytest.mark.parametrize('physics',['em','heat'])
def test_element_templates_preserve_assembled_system_to_roundoff(setup,physics):
    from scikit_femm.solvers import Solver
    from scikit_femm.solvers.assembly import CellCoefficientForm
    p=getattr(setup,physics)
    basis=Basis(p.skmesh,p.elemtype)
    stiffness,mass=p.stiffness,p.mass
    if physics=='em':
        value=(.001+.002j)*basis.doflocs[0]
        p.fields['T']=np.linspace(700,1100,p.skmesh.nelements)
        solver=Solver(p)
        solver.prepare_step(0)
        options=dict(u_iter=value)
    else:
        value=293.15+500*basis.doflocs[0]/setup.params.radius_m
        solver=Solver(p,times=[0.,.2])
        solver.current_step=1
        solver.prepare_step(1)
        options=dict(u_iter=value,u_prev=np.full(basis.N,293.15),transient=True)
    matrices=[]
    for enabled in (False,True):
        p.stiffness=stiffness if enabled else stiffness.form
        p.mass=mass if enabled else mass.form
        solver.update_iteration_fields(value)
        matrix,rhs,_,_=solver.assemble_system(**options)
        matrices.append((matrix.copy(),rhs.copy()))
    delta=matrices[0][0]-matrices[1][0]
    assert np.linalg.norm(delta.data)/np.linalg.norm(matrices[0][0].data)<2e-14
    np.testing.assert_allclose(matrices[0][1],matrices[1][1],rtol=2e-14,atol=2e-14)


@pytest.mark.parametrize('element_name',['ElementTriP1','ElementTriP2','ElementQuad1','ElementQuad2'])
@pytest.mark.parametrize('axisymmetric',[False,True])
def test_cellwise_form_matches_quadrature_and_invalidates_on_new_mesh(element_name,axisymmetric):
    import skfem
    from scikit_femm.solvers.assembly import CellCoefficientForm
    from scikit_femm.physics.thermal.forms import heat_stiffness_planar,heat_stiffness_axisym
    mesh_type=skfem.MeshTri if 'Tri' in element_name else skfem.MeshQuad
    mesh=mesh_type.init_tensor(np.linspace(.01,.03,4),np.linspace(0,.02,5))
    element=getattr(skfem,element_name)()
    form=skfem.BilinearForm(heat_stiffness_axisym if axisymmetric else heat_stiffness_planar)
    cached=CellCoefficientForm(form,'k')
    for selected_mesh in (mesh,mesh.scaled([1.1,1.])):
        basis=Basis(selected_mesh,element)
        for coefficient in (.0,2.,np.linspace(1,100,basis.nelems)[:,None],
                            np.linspace(1,10,basis.nelems*basis.dx.shape[1]).reshape(basis.dx.shape)):
            expected=form.assemble(basis,k=coefficient,depth=.7)
            actual=cached.assemble(basis,k=coefficient,depth=.7)
            error=np.linalg.norm((actual-expected).data)
            assert error<=2e-14*max(np.linalg.norm(expected.data),1.)
    cached.invalidate()
    assert not cached._cache


@pytest.mark.parametrize('bounds',[(0,0,0,1),(0,1,1,0),(0,0,np.nan,1),(0,0,1)])
def test_explicit_enclosing_rectangle_validation_precedes_gmsh_session(bounds):
    from scikit_femm.physics.magnetic import MagneticProblem
    from scikit_femm.geometry import Geometry
    from scikit_femm.core import LengthUnit
    p=MagneticProblem()
    p.define_problem(0,LengthUnit.METERS,'axi')
    with pytest.raises(ValueError):
        p.create_gmsh_geometry(Geometry(),enclosing_bounds=bounds)
    assert not gmsh.isInitialized()


def test_mesh_study_changes_resolution_and_preserves_reference_physics():
    from dataclasses import asdict
    from scikit_femm.benchmarks.team36_study import mesh_variants
    p=Team36Parameters()
    variants=mesh_variants(p)
    assert len(variants)==4
    mesh_keys={'core_dr_m','skin_dr_m','bulk_dz_m','copper_size_m','air_size_m'}
    original={key:value for key,value in asdict(p).items() if key not in mesh_keys}
    for parameters in variants.values():
        assert {key:value for key,value in asdict(parameters).items() if key not in mesh_keys}==original
    assert variants['fine_radial'].skin_dr_m==p.skin_dr_m/2
    assert variants['fine_axial'].bulk_dz_m==p.bulk_dz_m/2


def test_anderson_enforces_prescribed_axis_even_with_incompatible_initial_guess(setup):
    basis=Basis(setup.em.skmesh,setup.em.elemtype)
    seed=np.zeros(basis.N,dtype=complex)
    prescribed=basis.get_dofs('a0').all()
    seed[prescribed]=1+2j
    temperature=np.full(setup.mesh_report['thermal_dofs'],293.15)
    field,report=solve_magnetic_state(setup,temperature,seed)
    assert report['converged']
    np.testing.assert_array_equal(field[prescribed],0)


def test_chunked_native_interpolation_preserves_real_and_complex_fields():
    from scikit_femm.benchmarks.team36_study import interpolate_chunks
    from skfem import ElementTriP2
    mesh=MeshTri.init_tensor(np.linspace(0,.03,8),np.linspace(0,.5,9))
    basis=Basis(mesh,ElementTriP2())
    r,z=np.meshgrid(np.linspace(0,.03,11),np.linspace(0,.5,11))
    points=np.vstack([r.ravel(),z.ravel()])
    for factor in (1.,1+2j):
        field=factor*(basis.doflocs[0]**2+basis.doflocs[1])
        result=interpolate_chunks(basis,field,points,chunk_size=7)
        np.testing.assert_allclose(result,factor*(points[0]**2+points[1]),rtol=3e-15,atol=1e-16)
    with pytest.raises(ValueError):
        interpolate_chunks(basis,field,points,chunk_size=0)


def test_heat_capacity_primitive_matches_original_table_and_endpoint_extension():
    from scikit_femm.benchmarks.team36 import TEAM36_CP_T_C, TEAM36_CP_J_KGK
    from scikit_femm.benchmarks.team36_assessment import heat_capacity_primitive
    knots, values = TEAM36_CP_T_C, TEAM36_CP_J_KGK
    expected = np.r_[0., np.cumsum(np.diff(knots)*(values[:-1]+values[1:])/2)]
    np.testing.assert_allclose(heat_capacity_primitive(knots), expected, rtol=2e-15)
    midpoint = (knots[:-1]+knots[1:])/2
    epsilon = 1e-3
    derivative = (heat_capacity_primitive(midpoint+epsilon)
                  - heat_capacity_primitive(midpoint-epsilon))/(2*epsilon)
    np.testing.assert_allclose(derivative, (values[:-1]+values[1:])/2, rtol=5e-9)
    np.testing.assert_allclose(heat_capacity_primitive([knots[0]-10, knots[-1]+10]),
                               [-10*values[0], expected[-1]+10*values[-1]])


def test_material_illustration_uses_runtime_low_field_policy():
    from scikit_femm.benchmarks.team36 import TEAM36_MU20_TABLE
    from scikit_femm.benchmarks.team36_plots import reference_mu20
    np.testing.assert_allclose(reference_mu20([0.,250.,500.,1000.]),[350.,350.,350.,500.])
    assert TEAM36_MU20_TABLE[0]==0  # Raw benchmark input remains untouched.
    from scikit_femm.benchmarks.team36_plots import material_bh_table
    h,raw_b,runtime_b=material_bh_table()
    mu0=4*np.pi*1e-7
    np.testing.assert_allclose(raw_b,mu0*h*TEAM36_MU20_TABLE,rtol=2e-15)
    np.testing.assert_allclose(runtime_b[1:]-raw_b[1:],mu0*h[1:],rtol=5e-14)
    assert raw_b[0]==runtime_b[0]==0


def test_assessment_recovers_uniform_billet_enthalpy_and_labels_reference_estimates(setup,tmp_path):
    from scikit_femm.benchmarks.team36_assessment import assess_run,heat_capacity_primitive
    from scikit_femm.benchmarks.team36_run import Team36Result
    # Manufactured accounting case, not a simulated reference-temperature curve.
    p=setup.params
    final_c=500.
    mass=p.density_kg_m3*np.pi*p.radius_m**2*(2*p.half_length_m)
    energy=float(mass*(heat_capacity_primitive(final_c)-heat_capacity_primitive(p.initial_temperature_c)))
    common=dict(power_w=energy/62.5,center_c=final_c,surface_c=final_c,max_c=final_c,
        boundary_loss_w=0.,storage_w=energy/62.5,em_residual=0.,heat_residual=0.,
        transfer_relative=0.,balance_relative=0.,interface_jump_l2=0.)
    rows=[dict(common,time_s=0.,energy_j=0.),dict(common,time_s=62.5,energy_j=energy)]
    history=np.full((2,setup.mesh_report['thermal_dofs']),final_c+273.15)
    history[0]=p.initial_temperature_c+273.15
    np.savetxt(tmp_path/'profile_062.5s.csv',[[0.,final_c,350.],[p.radius_m,final_c,350.]],
        delimiter=',',header='radius_m,temperature_c,mu_r',comments='')
    result=Team36Result(setup,np.array([0.,62.5]),history,
        np.zeros(setup.mesh_report['em_dofs'],dtype=complex),rows,tmp_path)
    metrics=assess_run(result)
    assert metrics['mass_kg']==pytest.approx(mass,rel=2e-14)
    assert metrics['physical_enthalpy_rise_j']==pytest.approx(energy,rel=2e-14)
    assert abs(metrics['enthalpy_defect_relative'])<2e-14
    assert metrics['profiles']['62.5']['curie_crossings_mm']==[]
    report=(tmp_path/'assessment.hu.md').read_text(encoding='utf-8')
    assert 'nem pontos referencia-adatsorhoz' in report
    assert 'Azonos időponthoz tartozó összevetés' in report

