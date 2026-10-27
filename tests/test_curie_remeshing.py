"""Moving Curie mesh, conservative native Q2 remap and accepted-state lifecycle."""
from dataclasses import replace
import json

import numpy as np
import pytest
from skfem import Basis,MeshQuad,ElementQuad1,ElementQuad2

from scikit_femm.mesh.remap import RectangularGrid,project_enthalpy
from scikit_femm.benchmarks.team36_adaptive import (
    CurieMeshControls,initial_plan,plan_mesh,plan_envelope,run_adaptive_team36,remesh_state,
)
from scikit_femm.benchmarks.team36_model import Team36Parameters,build_team36,BilletPatch
from scikit_femm.benchmarks.team36_paper_data import CP_T_C,CP_VALUES
from scikit_femm.benchmarks.team36_model import paper_cp_primitive


def basis(x,y,element=None):
    return Basis(MeshQuad.init_tensor(np.asarray(x),np.asarray(y)),element or ElementQuad2())


def coarse():
    return replace(Team36Parameters(),material_model='paper-a',property_source='paper',
        mesh_cell_type='quad',mesh_sizing='graded',core_dr_m=.005,skin_dr_m=.00025,
        bulk_dz_m=.05,end_dz_m=.0005,copper_size_m=.01,air_size_m=.05,half_turns=2)


def controls():
    return CurieMeshControls(cold_dr_m=.003,transition_dr_m=.0005,hot_dr_m=.006,guard_m=.001)


@pytest.mark.parametrize('element',[ElementQuad1(),ElementQuad2()])
def test_rectangular_maps_complex_exactness_and_bernstein_bounds(element):
    b=basis([0,.01,.03],[0,.2,.5],element)
    grid=RectangularGrid(b)
    x,y=np.meshgrid(np.linspace(0,.03,29),np.linspace(0,.5,31))
    points=np.array([x.ravel(),y.ravel()])
    def f(x): return (2+3j)*(1+x[0]+x[0]*x[1])
    np.testing.assert_allclose(grid.sample(f(b.doflocs),points),f(points),rtol=2e-14,atol=2e-14)
    low,high=grid.bounds(f(b.doflocs).real)
    assert low.min()>=2-1e-14 and high.max()<=2.09+1e-14
    with pytest.raises(ValueError,match='outside'):
        grid.matrix(np.array([[.031],[0]]))


def test_bernstein_bounds_detect_hidden_interior_peak():
    b=basis([0,1],[0,1]); grid=RectangularGrid(b)
    t=600+250*16*b.doflocs[0]*(1-b.doflocs[0])*b.doflocs[1]*(1-b.doflocs[1])
    assert np.max(t[b.nodal_dofs])==600
    low,high=grid.bounds(t)
    assert low[0]==pytest.approx(600) and high[0]>=850


def test_rectangular_transfer_rejects_holes():
    mesh=MeshQuad.init_tensor(np.linspace(0,1,4),np.linspace(0,1,4)).remove_elements([4])
    with pytest.raises(ValueError,match='Cartesian'):
        RectangularGrid(Basis(mesh,ElementQuad2()))


@pytest.mark.parametrize('metric',['axi','planar'])
def test_enthalpy_transfer_polynomial_and_nonlinear_conservation(metric):
    old=basis([0,.003,.009,.017,.03],[0,.1,.3,.5])
    new=basis([0,.007,.016,.027,.03],[0,.08,.25,.42,.5])
    t=600+500*old.doflocs[0]/.03+100*old.doflocs[1]**2
    result=project_enthalpy(old,new,t,enthalpy=lambda t: t**2/2,
        capacity=lambda t:t,geomtype=metric,density=7850,depth=.4,bounds=(273.15,1473.15))
    expected=600+500*new.doflocs[0]/.03+100*new.doflocs[1]**2
    np.testing.assert_allclose(result.temperature,expected,rtol=1e-12,atol=1e-9)
    assert result.report['energy_relative']<1e-12
    assert result.report['quadrature_relative']<1e-12


def test_article_cp_transfer_conserves_on_nonmatching_grids():
    old=basis(np.linspace(0,.03,28),np.linspace(0,.5,8))
    new=basis(np.r_[np.linspace(0,.01,5),np.linspace(.011,.021,41),np.linspace(.022,.03,4)],np.linspace(0,.5,12))
    t=700+180*(old.doflocs[0]/.03)**2+25*old.doflocs[1]/.5+273.15
    result=project_enthalpy(old,new,t,enthalpy=lambda t:paper_cp_primitive(t-273.15),
        capacity=lambda t:np.interp(t-273.15,CP_T_C,CP_VALUES),density=7850,bounds=(273.15,1473.15))
    assert result.report['residual']<1e-10
    assert result.report['energy_relative']<1e-10
    assert result.report['quadrature_relative']<1e-4
    assert result.report['max_nodal_correction_k']<.1


@pytest.mark.parametrize('temperature,phase',[(20,'cold'),(750,'curie'),(900,'hot')])
def test_uniform_plans_do_not_invent_empty_phases(temperature,phase):
    p=replace(coarse(),initial_temperature_c=temperature)
    plan=initial_plan(p,controls())
    assert {v.phase for v in plan.patches}=={phase}
    assert all(v.bounds[0]<v.bounds[2] for v in plan.patches)


@pytest.mark.parametrize('change',[dict(guard_m=1e-6),dict(cold_dr_m=0),dict(transition_dr_m=.01),dict(hot_dr_m=np.nan)])
def test_invalid_controls(change):
    with pytest.raises(ValueError): CurieMeshControls(**change)


def test_front_envelope_axial_guard_hysteresis_and_disappearance(tmp_path):
    p=coarse(); c=controls(); setup=build_team36(p,output_directory=tmp_path)
    b=Basis(setup.heat.skmesh,setup.heat.elemtype)
    def temperature(shift=0): return 650+250*b.doflocs[0]/p.radius_m+20*b.doflocs[1]/p.half_length_m+shift+273.15
    plan=plan_envelope(setup,temperature(),c)
    assert {v.phase for v in plan.patches}=={'cold','curie','hot'}
    # End heating moves the inner envelope farther inward than a midplane-only front.
    a,z=plan.transition_bounds_m
    assert a<=p.radius_m*(720-650-20)/250
    assert z>=p.radius_m*(800-650)/250
    retained=plan_envelope(setup,temperature(),c,previous=plan)
    assert retained.signature==plan.signature
    inward=plan_envelope(setup,temperature(50),c,previous=plan)
    assert inward.transition_bounds_m[0]<=a
    hot=plan_envelope(setup,np.full(b.N,1173.15),c,previous=plan)
    assert hot.transition_bounds_m is None and {v.phase for v in hot.patches}=={'hot'}
    cold=plan_envelope(setup,np.full(b.N,293.15),c,previous=hot)
    assert {v.phase for v in cold.patches}=={'cold'}


def test_custom_quad_partition_conformity_and_enthalpy_remap(tmp_path):
    p=coarse(); c=controls(); old=build_team36(p,output_directory=tmp_path/'old')
    b=Basis(old.heat.skmesh,old.heat.elemtype)
    t=650+250*b.doflocs[0]/p.radius_m+273.15
    a=Basis(old.em.skmesh,old.em.elemtype); field=(1+2j)*a.doflocs[0]
    plan=plan_mesh(old,t,c)
    new,new_t,seed,report=remesh_state(old,t,field,plan,c,output_directory=tmp_path/'new')
    assert report['energy_relative']<1e-10
    assert new.em.skmesh.t.shape[0]==4
    assert set(new.billet_names)=={'billet_cold','billet_curie','billet_hot'}
    for interface in new.interfaces:
        assert interface.l2_norm(interface.evaluate(seed).jump)<1e-13
    np.testing.assert_allclose(seed,(1+2j)*Basis(new.em.skmesh,new.em.elemtype).doflocs[0],atol=1e-14)
    assert len(new_t)==new.mesh_report['thermal_dofs']
    with pytest.raises(ValueError,match='partition'):
        build_team36(p,output_directory=tmp_path/'invalid',billet_patches=[BilletPatch('billet_bad',(0,0,.01,.5),.001,.01)])


def test_adaptive_short_run_restart_and_material_mismatch(tmp_path):
    p=coarse(); c=controls()
    result=run_adaptive_team36(p,controls=c,times=[0,.1,.2],output_directory=tmp_path,verbose=False)
    assert len(result.diagnostics)==3
    assert max(v['em_residual'] for v in result.diagnostics)<=p.em_precision
    assert max(v['heat_residual'] for v in result.diagnostics)<=p.heat_precision
    (tmp_path/'ledger.json').unlink()  # atomic restart payload is self-contained
    resumed=run_adaptive_team36(p,controls=c,times=[0,.1,.2],output_directory=tmp_path,resume=True,verbose=False)
    np.testing.assert_array_equal(resumed.temperature,result.temperature)
    with pytest.raises(ValueError,match='configuration'):
        run_adaptive_team36(replace(p,material_model='paper-b'),controls=c,times=[0,.1,.2],
                            output_directory=tmp_path,resume=True,verbose=False)
    with np.load(tmp_path/'checkpoint.npz') as saved:
        assert saved['heat_t'].shape[0]==4
        assert len(json.loads(str(saved['restart_data']))['rows'])==3


def test_external_hot_front_continuation_restart_and_plot(tmp_path):
    from scikit_femm.benchmarks.team36_adaptive_study import create_adaptive_plots,radial_diagnostics
    p=coarse();c=controls();setup=build_team36(p,output_directory=tmp_path/'seed')
    b=Basis(setup.heat.skmesh,setup.heat.elemtype)
    t=650+250*b.doflocs[0]/p.radius_m+273.15
    a=np.zeros(Basis(setup.em.skmesh,setup.em.elemtype).N,dtype=complex)
    result=run_adaptive_team36(p,controls=c,times=[62.5,62.6],initial_state=(setup,t,a),
                              output_directory=tmp_path/'run',verbose=False)
    assert result.remesh_events
    assert any(v['step']>0 and v['em_factorizations_discarded']>0 for v in result.remesh_events)
    assert all(v['transfer']['energy_relative']<1e-9 for v in result.remesh_events)
    report,profile=radial_diagnostics(result.setup,result.temperature,result.field,count=101)
    assert np.all(np.isfinite(profile['mu_assembled']))
    assert np.isfinite(report['bz_jump_relative'])
    assert len(create_adaptive_plots(result))==4
    resumed=run_adaptive_team36(p,controls=c,times=[62.5,62.6],output_directory=tmp_path/'run',resume=True,verbose=False)
    np.testing.assert_array_equal(result.temperature,resumed.temperature)


def test_q2_native_gradient_jump_refines_without_finite_differences():
    errors=[]
    for n in (8,16,32):
        b=basis(np.linspace(0,.03,n+1),[0,.5]);grid=RectangularGrid(b)
        # Aphi=r^4 is smooth; native Q2 interpolation has one-sided curl jumps.
        a=(1+2j)*b.doflocs[0]**4
        points=np.array([grid.axes[0][1:-1],np.full(n-1,.2)])
        sides=[]
        for selected in (grid.cells[:n-1],grid.cells[1:n]):
            value,dr,dz=grid.operators(points,cells=selected)
            sides.append(dr@a+(value@a)/points[0])
        errors.append(float(np.max(abs(sides[1]-sides[0]))))
    assert errors[-1]<errors[-2]/7 and errors[-2]<errors[0]/7


def test_cli_routes_adaptive_controls_without_running_full_schedule(monkeypatch,tmp_path):
    from scikit_femm.benchmarks import team36_run,team36_adaptive
    seen={}
    def capture(p,**kwargs): seen.update(parameters=p,**kwargs);return 'adaptive'
    monkeypatch.setattr(team36_adaptive,'run_adaptive_team36',capture)
    result=team36_run.main(['--adaptive','--end','.2','--cold-dr','.0003','--transition-dr','.00008',
                           '--output',str(tmp_path)])
    assert result=='adaptive' and seen['parameters'].mesh_cell_type=='quad'
    assert seen['parameters'].mesh_sizing=='graded'
    assert seen['controls'].transition_dr_m==.00008


def warped_basis(n=8,amplitude=.002):
    b=basis(np.linspace(0,.03,n+1),np.linspace(0,.5,5))
    p=b.mesh.p.copy()
    p[0]+=amplitude*np.sin(np.pi*p[0]/.03)*np.sin(2*np.pi*p[1]/.5)
    return Basis(replace(b.mesh,doflocs=p),ElementQuad2())


def test_layered_native_values_derivatives_and_conservative_overlay():
    from scikit_femm.mesh.layered import LayeredQuadGrid,overlay_quadrature
    old,new=warped_basis(8,.002),warped_basis(11,-.003)
    g=LayeredQuadGrid(old)
    def exact(x):return (1+2j)*(2+x[0]+3*x[1]+x[0]*x[1])
    xx,yy=np.meshgrid(np.linspace(0,.03,25),np.linspace(0,.5,27))
    points=np.array([xx.ravel(),yy.ravel()])
    value,dr,dz=g.operators(points)
    field=exact(old.doflocs)
    np.testing.assert_allclose(value@field,exact(points),atol=1e-13)
    np.testing.assert_allclose(dr@field,(1+2j)*(1+points[1]),atol=2e-11)
    np.testing.assert_allclose(dz@field,(1+2j)*(3+points[0]),atol=2e-12)
    volume=0.
    for a,b,x,w in overlay_quadrature(g,LayeredQuadGrid(new),8):
        volume+=np.sum(w*2*np.pi*x[0])
    assert volume==pytest.approx(np.pi*.03**2*.5,rel=2e-13)
    t=600+300*old.doflocs[0]/.03+40*old.doflocs[1]
    result=project_enthalpy(old,new,t,enthalpy=lambda t:t**2/2,capacity=lambda t:t,density=7850)
    assert result.report['overlay']=='convex polygon'
    assert result.report['energy_relative']<1e-11
    np.testing.assert_allclose(result.temperature,600+300*new.doflocs[0]/.03+40*new.doflocs[1],atol=1e-8)


@pytest.mark.parametrize('ulp_split',[False,True])
def test_local_front_moves_axially_without_deforming_air(tmp_path,ulp_split):
    from scikit_femm.benchmarks.team36_front import apply_front_coordinates
    from scikit_femm.mesh.layered import LayeredQuadGrid
    from scikit_femm.mesh.remap import merged_axis
    p=coarse();c=controls();setup=build_team36(p,output_directory=tmp_path/'source')
    b=Basis(setup.heat.skmesh,setup.heat.elemtype)
    t=680+200*b.doflocs[0]/p.radius_m-120*b.doflocs[1]/p.half_length_m+273.15
    plan=plan_mesh(setup,t,c)
    assert plan.row_r and not np.allclose(plan.row_r[0],plan.row_r[-1])
    candidate=build_team36(p,output_directory=tmp_path/'candidate',billet_patches=plan.patches)
    if ulp_split:
        # Reproduce adjacent OCC surfaces rounding one shared level into two
        # decimal bins, while both bins remain in the geometric tolerance.
        level=round(plan.row_z[len(plan.row_z)//2],14)
        for problem in (candidate.em,candidate.heat):
            coordinates=problem.skmesh.p.copy()
            selected=np.isclose(coordinates[1],level,rtol=0,atol=3e-14)
            coordinates[1,selected]=level+np.where(coordinates[0,selected]<p.radius_m/2,-6e-15,6e-15)
            problem.skmesh=replace(problem.skmesh,doflocs=coordinates)
    before=candidate.em.skmesh.p.copy()
    outside=np.unique(candidate.em.skmesh.t[:,np.r_[candidate.em.skmesh.subdomains['air'],candidate.em.skmesh.subdomains['copper']]])
    apply_front_coordinates(candidate,plan)
    np.testing.assert_array_equal(candidate.em.skmesh.p[:,outside],before[:,outside])
    LayeredQuadGrid(Basis(candidate.heat.skmesh,candidate.heat.elemtype))
    # Geometry validity/conservation alone do not prove the requested density.
    # Check every actual row, including ulp-different levels on OCC surfaces.
    for value,target in zip(plan.row_z,plan.row_r):
        points=candidate.heat.skmesh.p
        selected=np.isclose(points[1],value,rtol=0,atol=3e-14)
        actual=merged_axis(points[0,selected],3e-14)
        np.testing.assert_allclose(actual,target,rtol=0,atol=2e-13)
    assert candidate.mesh_report['quality']['minimum_scaled_jacobian']>0
    still=plan_mesh(setup,t,c,previous=plan)
    assert still.signature==plan.signature
    moved=plan_mesh(setup,t+80,c,previous=plan)
    assert moved.signature!=plan.signature


def test_warped_axisymmetric_flux_and_shared_dofs():
    from skfem import FacetBasis
    from scikit_femm.post.fields import MagneticFieldEvaluator
    from scikit_femm.mesh import build_conforming_interface,InterfaceMetric
    b=warped_basis(12,.004);mesh=b.mesh
    centers=mesh.p[:,mesh.t].mean(axis=1)
    mesh=mesh.with_subdomains({'bottom':np.flatnonzero(centers[1]<.25),
                               'top':np.flatnonzero(centers[1]>.25)})
    b=Basis(mesh,ElementQuad2());field=(.3+.4j)*b.doflocs[0]
    interface=build_conforming_interface(b,'bottom','top',metric=InterfaceMetric('axisymmetric'))
    assert interface.l2_norm(interface.evaluate(field).jump)<1e-14
    fb=FacetBasis(mesh,b.elem,intorder=8)
    magnetic=MagneticFieldEvaluator(b,geomtype='axi').at_quadrature(field,basis=fb)
    flux=np.sum(fb.dx*2*np.pi*fb.global_coordinates()[0]*np.sum(magnetic*fb.normals,axis=0))
    assert abs(flux)<1e-12


def test_projection_failure_leaves_accepted_state_unchanged(tmp_path,monkeypatch):
    from scikit_femm.benchmarks import team36_adaptive as adaptive
    p=coarse();c=controls();setup=build_team36(p,output_directory=tmp_path/'source')
    b=Basis(setup.heat.skmesh,setup.heat.elemtype)
    t=650+250*b.doflocs[0]/p.radius_m+273.15
    points=setup.em.skmesh.p.copy();original=t.copy();plan=plan_mesh(setup,t,c)
    def fail(*args,**kwargs):raise RuntimeError('intentional rejected remap')
    monkeypatch.setattr(adaptive,'project_enthalpy',fail)
    with pytest.raises(RuntimeError,match='rejected'):
        remesh_state(setup,t,None,plan,c,output_directory=tmp_path/'candidate')
    np.testing.assert_array_equal(points,setup.em.skmesh.p)
    np.testing.assert_array_equal(original,t)


def test_complex_seed_on_full_coil_exterior_uses_exact_cell_lookup(tmp_path):
    from scikit_femm.benchmarks.team36_front import magnetic_seed,apply_front_coordinates
    p=replace(coarse(),half_turns=10,core_dr_m=.001,skin_dr_m=.0001,bulk_dz_m=.02,
              copper_size_m=.004,air_size_m=.02)
    old=build_team36(p,output_directory=tmp_path/'source')
    b=Basis(old.heat.skmesh,old.heat.elemtype)
    t=650+250*b.doflocs[0]/p.radius_m+273.15
    plan=plan_mesh(old,t,controls())
    new=build_team36(p,output_directory=tmp_path/'target',billet_patches=plan.patches)
    apply_front_coordinates(new,plan)
    source=Basis(old.em.skmesh,old.em.elemtype);target=Basis(new.em.skmesh,new.em.elemtype)
    seed=magnetic_seed(old,(1+2j)*source.doflocs[0],target)
    np.testing.assert_allclose(seed,(1+2j)*target.doflocs[0],atol=2e-13,rtol=2e-13)


def test_native_quad_sampler_stretched_cells_holes_and_complex_polynomial():
    from scikit_femm.mesh.sampling import NativeQuadSampler
    b=warped_basis(13,.004)
    def f(x):return (1+2j)*(x[0]**2+x[1]**2)
    x,y=np.meshgrid(np.linspace(0,.03,35),np.linspace(0,.5,37))
    points=np.array([x.ravel(),y.ravel()])
    sampled=NativeQuadSampler(b)(f(b.doflocs),points)
    np.testing.assert_allclose(sampled,f(points),atol=2e-13,rtol=2e-13)
    b=basis([0,1e-7,.03],[0,.5])
    sampled=NativeQuadSampler(b)(f(b.doflocs),np.array([[5e-8],[.25]]))
    np.testing.assert_allclose(sampled,f(np.array([[5e-8],[.25]])),atol=1e-13)
    with pytest.raises(ValueError,match='outside'):
        NativeQuadSampler(b)(f(b.doflocs),np.array([[.031],[.25]]))
