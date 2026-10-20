"""WP7 geometry, conservative transfer and coupled-execution acceptance."""

from dataclasses import replace
import json

import gmsh
import numpy as np
import pytest
from skfem import Basis, FacetBasis, MeshTri, ElementTriP1

from scikit_femm.benchmarks.team36_model import (
    Team36Parameters, BILLET_NAMES, SurfaceLoss, build_team36,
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

