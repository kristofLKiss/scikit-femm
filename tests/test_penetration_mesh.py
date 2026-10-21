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


def test_penetration_seed_has_cold_surface_in_fine_region():
    p=replace(Team36Parameters(),material_model='paper-a',property_source='paper')
    c=CurieMeshControls(refinement='penetration')
    plan=initial_plan(p,c)
    assert {v.phase for v in plan.patches}=={'core','penetration'}
    edge=[v for v in plan.patches if v.bounds[2]==p.radius_m]
    assert all(v.phase=='penetration' and v.dr_m==c.transition_dr_m for v in edge)
    with pytest.raises(ValueError):CurieMeshControls(refinement='unknown')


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

