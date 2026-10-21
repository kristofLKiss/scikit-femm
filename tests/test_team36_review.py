"""Article material laws, controlled halos and native rectangular billet cells."""
from dataclasses import replace
import json

import numpy as np
import pytest
from scipy.optimize import brentq
from skfem import Basis,MeshTri,MeshQuad,ElementTriP2,ElementQuad2,BilinearForm,LinearForm,asm,condense,solve
from skfem.helpers import dot,grad

from scikit_femm.benchmarks.team36_model import (
    Team36Parameters,Team36PaperModelA,Team36PaperModelB,Team36PaperThermalModel,
    build_team36,paper_conductivity,paper_cp_primitive,BILLET_NAMES,
)
from scikit_femm.materials import GradedMeshPolicy,MeshPolicyError
from scikit_femm.mesh.graded import graded_size
from scikit_femm.mesh.quality import mesh_quality
from scikit_femm.mesh import build_conforming_interface

MU0=4*np.pi*1e-7


def coarse(**kwargs):
    return replace(Team36Parameters(),core_dr_m=.005,skin_dr_m=.00025,bulk_dz_m=.05,
        end_dz_m=.0005,copper_size_m=.01,air_size_m=.05,order=2,half_turns=2,**kwargs)


@pytest.mark.parametrize('model',[Team36PaperModelA(C=20,temperature_unit='C'),
    Team36PaperModelA(C=100,temperature_unit='C'),Team36PaperModelB(alpha=6,temperature_unit='C'),
    Team36PaperModelB(alpha=16,temperature_unit='C')])
def test_article_forward_equations_and_inverse(model):
    h=np.geomspace(1,1e7,150); t=np.linspace(20,1200,150)
    ha=MU0*h*599/2.05
    room=MU0*h+2.05*(ha+1-np.sqrt((ha+1)**2-2*ha))
    if isinstance(model,Team36PaperModelA):
        t1=770+model.C*np.log(.9); t2=t1+.1*model.C*np.log(.1)
        f=np.empty_like(t); low=t<t1
        f[low]=1-np.exp((t[low]-770)/model.C)
        f[~low]=np.exp(10*(t2-t[~low])/model.C)
        expected=MU0*h+f*room
    else:
        expected=MU0*h+(1-np.minimum(t/770,1)**model.alpha)*(room-MU0*h)
    np.testing.assert_allclose(model.forward_b(h,t),expected,rtol=5e-13,atol=1e-14)
    b=model.forward_b(h,t)
    nu=model.reluctivity(n_elements=len(h),Bmag=b,T=t)
    np.testing.assert_allclose(b*nu,h,rtol=2e-13)
    for field,temp in ((1e-8,20),(1.,760),(2.,770),(5.,1000)):
        root=brentq(lambda hh:model.forward_b(hh,temp)-field,0,field/MU0,xtol=1e-12)
        actual=field*model.reluctivity(n_elements=1,Bmag=field,T=temp)[0]
        assert actual==pytest.approx(root,rel=2e-12,abs=1e-12)


def test_article_low_field_and_curie_join_kelvin_conversion():
    a=Team36PaperModelA(temperature_unit='C')
    b=Team36PaperModelB(temperature_unit='C')
    assert a.relative_permeability(0,20)==pytest.approx(601)
    assert b.relative_permeability(0,20)==pytest.approx(600,rel=1e-9)
    assert a.relative_permeability(0,717)>550
    assert b.relative_permeability(0,770)==1
    assert b.relative_permeability(0,1000)==1
    t1=770+20*np.log(.9)
    assert a.f_temperature(t1)==pytest.approx(.1,rel=1e-14)
    assert a.f_temperature(t1-1e-8)==pytest.approx(a.f_temperature(t1+1e-8),abs=1e-9)
    k=Team36PaperModelA(temperature_unit='K')
    np.testing.assert_allclose(a.reluctivity(n_elements=3,Bmag=[0,1,3],T=[20,717,1000]),
        k.reluctivity(n_elements=3,Bmag=[0,1,3],T=np.array([20,717,1000])+273.15))


def test_digitized_transport_and_exact_cp_integral_preserve_legacy_input():
    from scikit_femm.benchmarks.team36_paper_data import CP_T_C,CP_VALUES,SIGMA_VALUES,K_VALUES
    from scikit_femm.benchmarks.team36 import TEAM36_RHOEL_OHM_M
    assert np.all(CP_VALUES>0) and np.all(K_VALUES>0) and np.all(SIGMA_VALUES>0)
    assert paper_conductivity(973.15)>9e5
    assert TEAM36_RHOEL_OHM_M[7]==9.50e-6
    model=Team36PaperThermalModel()
    t=np.linspace(.1,1199.9,99); epsilon=1e-4
    derivative=(paper_cp_primitive(t+epsilon)-paper_cp_primitive(t-epsilon))/(2*epsilon)
    np.testing.assert_allclose(derivative,np.interp(t,CP_T_C,CP_VALUES),rtol=5e-9)
    assert model.density(n_elements=1)[0]==7850
    with pytest.raises(ValueError,match='no extrapolation'):
        paper_conductivity(273.14)
    with pytest.raises(ValueError,match='no extrapolation'):
        model.heat_capacity(n_elements=1,T=1473.16)


def test_digitized_samples_reproduce_documented_pixel_calibration():
    from scikit_femm.benchmarks import team36_paper_data as data
    for name in ('CP','K','SIGMA'):
        left,right,top,bottom,minimum,maximum=getattr(data,name+'_PIXEL_CALIBRATION')
        rows=np.array(getattr(data,name+'_PIXEL_SAMPLES'))[:,1]
        expected=minimum+(bottom-rows)/(bottom-top)*(maximum-minimum)
        np.testing.assert_allclose(getattr(data,name+'_VALUES'),expected,atol=6e-6,rtol=0)
    assert len(data.SOURCE_SHA256)==64


@pytest.mark.parametrize('growth',[0.,-1.,np.nan,np.inf])
def test_graded_policy_rejects_invalid_growth(growth):
    with pytest.raises(MeshPolicyError):
        GradedMeshPolicy(mesh_size=.01,growth_rate=growth).resolve(.1)


def test_graded_size_units_and_bounded_slope():
    d=np.linspace(0,1,101)
    sizes=graded_size(d,.01,.1,.3)
    assert sizes[0]==.01 and sizes[-1]==.1
    assert np.max(np.diff(sizes)/np.diff(d))<=.3+1e-14
    np.testing.assert_allclose(graded_size(1000*d,10,100,.3),1000*sizes)


@pytest.mark.parametrize('kind',['triangle','quad'])
def test_graded_team36_shared_geometry_and_conservative_transfer(tmp_path,kind):
    from scikit_femm.benchmarks.team36_run import transfer_joule_source
    from scikit_femm.post.losses import JouleLossEvaluator
    setup=build_team36(coarse(mesh_sizing='graded',mesh_cell_type=kind),output_directory=tmp_path)
    assert setup.em.mesh_cell_type==kind
    assert setup.em.skmesh.t.shape[0]==(4 if kind=='quad' else 3)
    assert setup.em.mesh_transition_report['far_size_m']==pytest.approx(.05)
    assert setup.em.mesh_transition_report['global_min_size_m']==0
    quality=mesh_quality(setup.em.skmesh,setup.em.skmesh.subdomains['air'])
    assert quality['minimum_scaled_jacobian']>0
    if kind=='quad':
        for name in BILLET_NAMES:
            q=mesh_quality(setup.em.skmesh,setup.em.skmesh.subdomains[name])
            assert q['min_angle_degrees'][0]==pytest.approx(90,abs=1e-8)
    basis=Basis(setup.em.skmesh,setup.em.elemtype)
    field=(.003+.002j)*basis.doflocs[0]
    for interface in setup.interfaces:
        assert interface.l2_norm(interface.evaluate(field).jump)<1e-14
    losses=JouleLossEvaluator(setup.em,materials=BILLET_NAMES).evaluate(field,convention='rms')
    assert transfer_joule_source(setup,losses)<2e-14


def test_slender_quad_trace_uses_exact_edge_chart():
    mesh=MeshQuad.init_tensor(np.array([0,.0295,.03]),np.array([0,.4995,.5]))
    centers=mesh.p[:,mesh.t].mean(axis=1)
    mesh=mesh.with_subdomains({'left':np.flatnonzero(centers[0]<.0295),
                               'right':np.flatnonzero(centers[0]>.0295)})
    basis=Basis(mesh,ElementQuad2())
    adapter=build_conforming_interface(basis,'left','right')
    field=np.random.default_rng(36).normal(size=basis.N)*(1+2j)
    assert adapter.l2_norm(adapter.evaluate(field).jump)<1e-14


@pytest.mark.parametrize('mesh_type,element',[(MeshTri,ElementTriP2()),(MeshQuad,ElementQuad2())])
def test_thin_layer_refinement_on_high_aspect_cells(mesh_type,element,record_property):
    width,height,delta=.0005,.05,.0002
    wave=2*np.pi/height
    errors=[]
    for refinement in (1,2,4,8):
        mesh=mesh_type.init_tensor(np.linspace(0,width,11*refinement+1),np.linspace(0,height,10*refinement+1))
        basis=Basis(mesh,element,intorder=8)
        def exact(x): return np.exp(-x[0]/delta)*np.cos(wave*x[1])
        @BilinearForm
        def stiffness(u,v,w): return dot(grad(u),grad(v))
        @LinearForm
        def source(v,w): return -(1/delta**2-wave**2)*exact(w.x)*v
        matrix,load=asm(stiffness,basis),asm(source,basis)
        boundary=basis.get_dofs().all()
        result=solve(*condense(matrix,load,x=exact(basis.doflocs),D=boundary))
        field=basis.interpolate(result); x=basis.global_coordinates(); truth=exact(x)
        l2=np.sqrt(np.sum(basis.dx*(field-truth)**2)/np.sum(basis.dx*truth**2))
        gradient=np.array([-truth/delta,-wave*np.exp(-x[0]/delta)*np.sin(wave*x[1])])
        h1=np.sqrt(np.sum(basis.dx*np.sum((field.grad-gradient)**2,axis=0))/np.sum(basis.dx*np.sum(gradient**2,axis=0)))
        errors.append((l2,h1))
        if refinement==1:
            interior=np.setdiff1d(np.arange(basis.N),boundary)
            record_property('coarse_condition',float(np.linalg.cond(matrix[interior][:,interior].toarray())))
    record_property('L2_H1_errors',errors)
    assert errors[-1][0]<errors[-2][0]/5
    assert errors[-1][1]<errors[-2][1]/3
    assert errors[0][0]<.005 and errors[0][1]<.05


@pytest.mark.parametrize('model',['paper-a','paper-b'])
def test_short_article_quad_coupling(tmp_path,model):
    from scikit_femm.benchmarks.team36_run import run_team36
    p=coarse(mesh_sizing='graded',mesh_cell_type='quad',material_model=model,property_source='paper')
    result=run_team36(p,times=[0,.1,.2],output_directory=tmp_path,verbose=False,profile_points=11)
    assert result.T_hist[-1].max()>293.15
    assert all(row['em_residual']<=p.em_precision for row in result.diagnostics)
    assert max(row['transfer_relative'] for row in result.diagnostics)<1e-12
    from scikit_femm.benchmarks.team36_assessment import assess_run
    metrics=assess_run(result)
    assert metrics['physical_enthalpy_rise_j']>0
    if model=='paper-a':
        from scikit_femm.benchmarks.team36_plots import create_plots
        assert len(create_plots(result))==18


def test_native_quad_chunked_interpolation():
    from scikit_femm.benchmarks.team36_study import interpolate_chunks
    mesh=MeshQuad.init_tensor(np.linspace(0,.03,7),np.linspace(0,.5,8))
    basis=Basis(mesh,ElementQuad2())
    def polynomial(x): return (1+2j)*(x[0]**2+x[1]+x[0]**2*x[1]**2)
    xx,yy=np.meshgrid(np.linspace(0,.03,15),np.linspace(0,.5,19))
    points=np.vstack([xx.ravel(),yy.ravel()])
    actual=interpolate_chunks(basis,polynomial(basis.doflocs),points,chunk_size=11)
    np.testing.assert_allclose(actual,polynomial(points),atol=2e-13,rtol=2e-13)


def test_review_reports_and_plots_are_executable(tmp_path):
    from scikit_femm.benchmarks.team36_review import compare_meshes,compare_materials
    rows=compare_meshes(coarse(),tmp_path/'mesh')
    assert len(rows)==3
    assert rows[-1]['mesh']['cell_type']=='quad'
    assert all(row['quality']['air']['minimum_scaled_jacobian']>0 for row in rows)
    materials=compare_materials(tmp_path/'materials')
    assert materials['A_C20']['mu_low_717']>550
    assert materials['sigma_700']['paper']>8*materials['sigma_700']['legacy']
    assert (tmp_path/'mesh/mesh_comparison.pdf').stat().st_size>1000
    assert (tmp_path/'materials/article_materials.png').stat().st_size>1000


def test_old_checkpoint_defaults_migrate_but_new_material_is_rejected(tmp_path):
    from scikit_femm.benchmarks.team36_run import run_team36
    p=coarse()
    first=run_team36(p,times=[0,.1],output_directory=tmp_path,verbose=False,profile_points=11)
    checkpoint=tmp_path/'checkpoint.npz'
    with np.load(checkpoint,allow_pickle=False) as saved:
        contents={key:saved[key] for key in saved.files}
    metadata=json.loads(str(contents['metadata']))
    for key in ('material_model','property_source','mesh_sizing','mesh_cell_type','mesh_growth_rate','model_alpha'):
        metadata['parameters'].pop(key)
    contents['metadata']=json.dumps(metadata,sort_keys=True)
    np.savez_compressed(checkpoint,**contents)
    resumed=run_team36(p,times=[0,.1],output_directory=tmp_path,resume=True,verbose=False,profile_points=11)
    np.testing.assert_array_equal(first.T_hist,resumed.T_hist)
    with pytest.raises(ValueError,match='do not match'):
        run_team36(replace(p,material_model='paper-a'),times=[0,.1],output_directory=tmp_path,
                   resume=True,verbose=False,profile_points=11)


def test_frozen_history_uses_requested_temperature_not_initial_guess_temperature(tmp_path):
    from types import SimpleNamespace
    from scikit_femm.benchmarks.team36_review import load_frozen_state
    np.savez(tmp_path/'fields_000.0s.npz',field=np.array([1j]))
    np.savez(tmp_path/'fields_025.0s.npz',field=np.array([2j]))
    reference=SimpleNamespace(times=np.array([0,19,25]),T_hist=np.array([[293.15],[1000],[1100]]),
                              output_directory=tmp_path)
    temperature,field,seed_time=load_frozen_state(reference,19)
    assert temperature[0]==1000 and field[0]==2j and seed_time==25
    with pytest.raises(ValueError,match='absent'):
        load_frozen_state(reference,20)
