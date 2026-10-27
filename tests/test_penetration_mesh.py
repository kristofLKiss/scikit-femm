"""Field-owned skin-depth bands, including the explicitly requested hot margin."""
from dataclasses import replace

import numpy as np
import pytest
from skfem import Basis

from scikit_femm.benchmarks.team36_front import penetration_band
from scikit_femm.benchmarks.team36_model import (
    MU0,Team36Parameters,Team36PaperModelA,build_team36,paper_conductivity,
)
from scikit_femm.benchmarks.team36_adaptive import (
    CurieMeshControls,initial_plan,plan_mesh,run_adaptive_team36,
)


class ConstantLaw:
    def reluctivity(self,*,n_elements,**fields):return np.full(n_elements,1/(MU0*20))


@pytest.mark.parametrize('cells,retained',[(29,False),(30,True),(31,True),(32,True),(40,False)])
def test_density_retention_resolves_cells_and_bounds_overrefinement(cells,retained):
    from scikit_femm.benchmarks.team36_front import _penetration_density_retained
    r=np.linspace(0,.03,301)
    samples=[(np.full(len(r),.001),r/.001)]*2
    rows=np.tile(np.linspace(0,.03,cells+1),(2,1))
    assert _penetration_density_retained(r,samples,rows,30)==retained


def test_density_chart_integrates_monitor_jumps_exactly():
    from scikit_femm.benchmarks.team36_front import _density_chart,_penetration_density_retained
    r=np.array([0.,.01,.02,.03]);h=np.array([.01,.01,.005,.005])
    edges,cumulative=_density_chart(r,h)
    assert cumulative[-1]==pytest.approx(4.5)
    # End-trace seed: two coarse cells, four fine cells. Every cell resolves
    # the exact monitor, including those adjacent to the 15 mm size jump.
    row=np.r_[np.linspace(0,.015,3)[:-1],np.linspace(.015,.03,5)]
    assert _penetration_density_retained(r,[(h,np.zeros_like(r))],[row],6)
    equidistributed=np.interp(np.linspace(0,4.5,7),cumulative,edges)
    np.testing.assert_allclose(np.diff(np.interp(equidistributed,edges,cumulative)),.75,atol=1e-14)


def test_exact_cold_band_and_hot_side_allowance():
    p=Team36Parameters();r=np.linspace(0,p.radius_m,301)
    sigma=lambda t:np.full(np.shape(t),2e6)
    delta=np.sqrt(2/(2*np.pi*p.frequency_hz*MU0*20*2e6))
    cold=np.full(len(r),293.15)
    a,b=penetration_band(r,cold,np.zeros_like(r),ConstantLaw(),sigma,p)
    assert a==pytest.approx(p.radius_m-2*delta) and b==p.radius_m
    # A front at 20 mm: two delta inward AND an additional delta outward.
    temperature=273.15+p.curie_c+10000*(r-.02)
    a,b=penetration_band(r,temperature,np.zeros_like(r),ConstantLaw(),sigma,p)
    assert a==pytest.approx(.02-2*delta) and b==pytest.approx(.02+delta)
    assert penetration_band(r,np.full(len(r),1173.15),r,ConstantLaw(),sigma,p) is None


def test_saturation_expands_cold_penetration_without_temperature_change():
    p=Team36Parameters();r=np.linspace(0,p.radius_m,301);t=np.full(len(r),293.15)
    law=Team36PaperModelA()
    low=penetration_band(r,t,np.zeros_like(r),law,paper_conductivity,p)
    saturated=penetration_band(r,t,np.full(len(r),3.),law,paper_conductivity,p)
    assert saturated[0]<low[0] and saturated[1]==low[1]==p.radius_m


def test_cold_seed_validates_temperature_and_physical_parameters(monkeypatch):
    from types import SimpleNamespace
    from scikit_femm.benchmarks.team36_validation import cold_magnetic_seed,validation_parameters
    from scikit_femm.benchmarks import team36_validation_plots as plots
    p=validation_parameters('newton');old=replace(p,em_method='anderson',heat_method='picard')
    t=np.full(3,293.15);a=np.ones(3,dtype=complex)
    setup=SimpleNamespace(params=old)
    monkeypatch.setattr(plots,'load_saved_state',lambda *args:(setup,t,a))
    seeded=cold_magnetic_seed('unused',p)
    assert seeded[0].params==p and seeded[2] is a
    t[0]+=1
    with pytest.raises(ValueError,match='uniform'):cold_magnetic_seed('unused',p)
    t[:]=293.15;setup.params=replace(p,current_rms_a=100)
    with pytest.raises(ValueError,match='identical'):cold_magnetic_seed('unused',p)


def test_cli_selects_newton_both_physics_and_penetration(monkeypatch,tmp_path):
    from scikit_femm.benchmarks import team36_validation as validation
    from scikit_femm.benchmarks import team36_validation_plots as plots
    seen={}
    def capture(parameters,**kwargs):seen.update(parameters=parameters,**kwargs)
    monkeypatch.setattr(validation,'run_adaptive_team36',capture)
    monkeypatch.setattr(plots,'create_validation_plots',lambda *args,**kwargs:None)
    validation.main(['--method','newton','--refinement','penetration','--step','.5','--output',str(tmp_path)])
    assert seen['parameters'].em_method==seen['parameters'].heat_method=='newton'
    assert seen['controls'].refinement=='penetration'
    assert set(validation.PAPER_PROFILE_TIMES).issubset(seen['times'])
    assert np.max(np.diff(seen['times']))==.5


def test_penetration_seed_has_cold_surface_in_fine_region():
    p=replace(Team36Parameters(),material_model='paper-a',property_source='paper')
    c=CurieMeshControls(refinement='penetration')
    plan=initial_plan(p,c)
    assert {v.phase for v in plan.patches}=={'core','penetration'}
    edge=[v for v in plan.patches if v.bounds[2]==p.radius_m]
    assert all(v.phase=='penetration' and v.dr_m==c.transition_dr_m for v in edge)
    with pytest.raises(ValueError):CurieMeshControls(refinement='unknown')


def test_relabel_keeps_current_conductivity_for_postsolve_losses(tmp_path):
    from scikit_femm.benchmarks.team36_front import label_regions
    p=replace(Team36Parameters(),material_model='paper-a',property_source='paper',
        mesh_cell_type='quad',mesh_sizing='graded',core_dr_m=.005,skin_dr_m=.00025,
        bulk_dz_m=.05,end_dz_m=.0005,copper_size_m=.01,air_size_m=.05,half_turns=2)
    setup=build_team36(p,output_directory=tmp_path)
    b=Basis(setup.heat.skmesh,setup.heat.elemtype)
    t=273.15+650+200*b.doflocs[0]/p.radius_m
    c=CurieMeshControls(refinement='penetration')
    label_regions(setup,t,c,field=np.zeros(Basis(setup.em.skmesh,setup.em.elemtype).N,dtype=complex))
    values=setup.heat.compute_T_elem(t)
    for name in setup.billet_names:
        cells=setup.heat.skmesh.subdomains[name]
        np.testing.assert_allclose(setup.em.materials[name].Sigma,setup.conductivity(values[cells]),rtol=0,atol=0)


@pytest.mark.integration
def test_newton_both_physics_penetration_run_and_restart(tmp_path):
    from scikit_femm.benchmarks.team36_validation_plots import load_saved_state
    p=replace(Team36Parameters(),material_model='paper-a',property_source='paper',
        em_method='newton',heat_method='newton',mesh_cell_type='quad',mesh_sizing='graded',
        core_dr_m=.005,skin_dr_m=.00025,bulk_dz_m=.05,end_dz_m=.0005,
        copper_size_m=.01,air_size_m=.05,half_turns=2)
    c=CurieMeshControls(cold_dr_m=.003,transition_dr_m=.0005,hot_dr_m=.006,
                       guard_m=.001,refinement='penetration')
    result=run_adaptive_team36(p,controls=c,times=[0,.1,.2],output_directory=tmp_path,verbose=False)
    assert len(result.diagnostics)==3
    assert max(v['em_residual'] for v in result.diagnostics)<=p.em_precision
    assert max(v['heat_residual'] for v in result.diagnostics)<=p.heat_precision
    assert result.diagnostics[0]['em_jacobians']>0
    assert result.diagnostics[1]['heat_jacobians']>0
    assert 'billet_penetration' in result.setup.billet_names
    setup,t,a=load_saved_state(tmp_path,2)
    np.testing.assert_array_equal(a,result.field)
    assert setup.billet_names==result.setup.billet_names
    resumed=run_adaptive_team36(p,controls=c,times=[0,.1,.2],output_directory=tmp_path,resume=True,verbose=False)
    np.testing.assert_array_equal(resumed.temperature,t)

