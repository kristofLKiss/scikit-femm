"""Conservative frequency envelope and geometric mesh hysteresis."""
from collections import Counter
from dataclasses import replace

import numpy as np
import pytest
from skfem import Basis

from scikit_femm.benchmarks.team36_adaptive import CurieMeshControls,initial_plan,plan_mesh
from scikit_femm.benchmarks.team36_front import envelope_band,maximum_paper_skin_depth,label_regions
from scikit_femm.benchmarks.team36_model import (
    MU0,Team36Parameters,Team36PaperModelA,Team36PaperModelB,build_team36,paper_conductivity,
)


def parameters():
    return replace(Team36Parameters(),material_model='paper-a',property_source='paper',
        em_method='newton',heat_method='newton',mesh_cell_type='quad',mesh_sizing='graded',
        core_dr_m=.005,skin_dr_m=.00025,bulk_dz_m=.05,end_dz_m=.0005,
        copper_size_m=.01,air_size_m=.05,half_turns=2)


def controls():
    return CurieMeshControls(cold_dr_m=.003,transition_dr_m=.0005,hot_dr_m=.006,
                             guard_m=.001,refinement='penetration-envelope')


@pytest.mark.parametrize('kind',['paper-a','paper-b'])
def test_envelope_bounds_actual_material_skin_estimates(kind):
    p=replace(parameters(),material_model=kind)
    bound=maximum_paper_skin_depth(p)
    law=Team36PaperModelA() if kind=='paper-a' else Team36PaperModelB()
    b,t=np.meshgrid([0.,.01,.5,1.,2.,3.,10.,1000.],np.linspace(0,1200,49)+273.15)
    nu=law.reluctivity(n_elements=b.size,Bmag=b.ravel(),T=t.ravel())
    actual=np.sqrt(2*nu/(2*np.pi*p.frequency_hz*paper_conductivity(t.ravel())))
    assert np.max(actual)<=bound*(1+32*np.finfo(float).eps)
    assert bound==pytest.approx(.012915466145380373,rel=1e-13)
    assert maximum_paper_skin_depth(replace(p,frequency_hz=4*p.frequency_hz))==pytest.approx(bound/2)


def test_envelope_does_not_claim_a_bound_for_legacy_transport():
    with pytest.raises(ValueError,match='paper'):
        maximum_paper_skin_depth(Team36Parameters())


def test_allocated_required_and_expanded_padding_and_clipping():
    p=parameters();r=np.linspace(0,p.radius_m,301)
    t=p.curie_c+273.15+10000*(r-.02)
    assert envelope_band(r,t,p,delta=.001)==pytest.approx((.018,.021))
    assert envelope_band(r,t,p,delta=.001,region='required')==pytest.approx((.0185,.0205))
    assert envelope_band(r,t,p,delta=.001,region='expanded')==pytest.approx((.0175,.0215))
    assert envelope_band(r,np.full_like(r,293.15),p,delta=.001)==pytest.approx((.028,.03))
    assert envelope_band(r,np.full_like(r,1173.15),p) is None
    with pytest.raises(ValueError):envelope_band(r,t,p,region='unknown')
    with pytest.raises(ValueError):envelope_band(r,t,p,delta=-.001)
    with pytest.raises(ValueError):envelope_band(r,np.full_like(r,1500.),p)


def test_cold_seed_has_conservative_width_without_field_evaluation():
    p=parameters();c=controls();plan=initial_plan(p,c)
    assert plan.transition_bounds_m==pytest.approx((p.radius_m-2*maximum_paper_skin_depth(p),p.radius_m))
    assert {v.phase for v in plan.patches}=={'core','penetration'}


def test_problem_script_cli_routes_the_envelope(monkeypatch,tmp_path):
    from scikit_femm.benchmarks import team36_run as runner
    from scikit_femm.benchmarks import team36_adaptive as adaptive
    seen={}
    def capture(p,**kwargs):seen.update(parameters=p,**kwargs);return 'envelope'
    monkeypatch.setattr(adaptive,'run_adaptive_team36',capture)
    result=runner.main(['--adaptive','--material','paper-a','--properties','paper',
        '--em-method','newton','--heat-method','newton','--refinement','penetration-envelope',
        '--end','.2','--output',str(tmp_path)])
    assert result=='envelope' and seen['controls'].refinement=='penetration-envelope'


def test_field_independence_padding_retention_front_move_and_hot_coarsening(tmp_path,monkeypatch):
    p=parameters();c=controls();setup=build_team36(p,output_directory=tmp_path)
    b=Basis(setup.heat.skmesh,setup.heat.elemtype)
    cold=np.full(b.N,293.15)
    law=setup.em.materials[setup.billet_names[0]].constitutive_model
    def forbidden(*args,**kwargs):raise AssertionError('A local magnetic law must not determine this mesh.')
    monkeypatch.setattr(law,'reluctivity',forbidden)
    first=plan_mesh(setup,cold,c)
    arbitrary=np.full(Basis(setup.em.skmesh,setup.em.elemtype).N,1000+3000j)
    assert plan_mesh(setup,cold,c,field=arbitrary).signature==first.signature
    # Front moves by 2 mm, within the 6.46 mm edge reserve: retain the mesh.
    shifted=p.curie_c+273.15+10000*(b.doflocs[0]-.028)
    retained=plan_mesh(setup,shifted,c,previous=first)
    assert retained.signature==first.signature
    # A much larger movement exits the inner fine coverage and needs a move.
    inward=p.curie_c+273.15+10000*(b.doflocs[0]-.02)
    assert plan_mesh(setup,inward,c,previous=first).signature!=first.signature
    hot=plan_mesh(setup,np.full(b.N,1173.15),c,previous=first)
    assert hot.signature!=first.signature
    assert len(hot.row_r[0])<len(first.row_r[0])
    label_regions(setup,cold,c,field=arbitrary)
    assert 'billet_penetration' in setup.billet_names
    assert setup.mesh_report['penetration_envelope']['same_time_mesh_iterations']==0


@pytest.mark.integration
def test_runner_has_one_em_solve_per_state_and_one_remesh_per_step(tmp_path,monkeypatch):
    from scikit_femm.benchmarks import team36_adaptive as adaptive
    from scikit_femm.benchmarks.team36_validation_plots import load_saved_state
    p=parameters();c=controls();calls=[];original=adaptive.solve_magnetic_state
    def counted(*args,**kwargs):
        calls.append(1)
        return original(*args,**kwargs)
    monkeypatch.setattr(adaptive,'solve_magnetic_state',counted)
    result=adaptive.run_adaptive_team36(p,controls=c,times=[0,.1,.2],output_directory=tmp_path,verbose=False)
    assert len(calls)==3
    assert max(Counter(event['step'] for event in result.remesh_events).values(),default=0)<=1
    assert all('EM penetration monitor correction'!=e['reason'] for e in result.remesh_events)
    assert max(v['em_residual'] for v in result.diagnostics)<=p.em_precision
    assert max(v['heat_residual'] for v in result.diagnostics)<=p.heat_precision
    assert max(v['balance_relative'] for v in result.diagnostics)<1e-5
    setup,t,a=load_saved_state(tmp_path,2)
    np.testing.assert_array_equal(a,result.field)
    assert setup.billet_names==result.setup.billet_names
    resumed=adaptive.run_adaptive_team36(p,controls=c,times=[0,.1,.2],output_directory=tmp_path,resume=True,verbose=False)
    np.testing.assert_array_equal(resumed.temperature,t)
