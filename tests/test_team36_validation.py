"""Full-time validation schedule, snapshot restoration and plotting regressions."""
from dataclasses import replace
import json

import numpy as np
import pytest

from scikit_femm.benchmarks.team36_validation import (
    PAPER_PROFILE_TIMES, validation_times, validation_parameters, validation_controls,
)


def test_greedy_schedule_contains_exact_paper_times_and_full_interval():
    times = validation_times()
    np.testing.assert_allclose(times[:6], np.arange(6)*.2, rtol=0, atol=1e-15)
    assert times[0] == 0 and times[-1] == 80 and len(times) == 88
    assert np.all(np.diff(times) > 0) and np.max(np.diff(times)) == 1
    for target in PAPER_PROFILE_TIMES:
        assert target in times
    # Extra profile instants split, rather than displace, the integer grid.
    assert set(range(1, 81)).issubset(times)
    assert 12.5 in times and 12 in times and 13 in times


@pytest.mark.parametrize('options', [dict(end=0), dict(end=np.nan), dict(step=-1),
                                    dict(warmup_step=0), dict(warmup_end=np.inf)])
def test_schedule_rejects_invalid_limits(options):
    with pytest.raises(ValueError, match='positive and finite'):
        validation_times(**options)


def test_schedule_truncated_endpoint_and_alternate_step():
    np.testing.assert_array_equal(validation_times(.35), [0, .2, .35])
    times = validation_times(13.2, step=.4)
    assert times[-1] == 13.2 and 12.5 in times and np.all(np.diff(times) > 0)


def test_selected_material_and_mesh_match_accepted_adaptive_one():
    p, c = validation_parameters(), validation_controls()
    assert p.material_model == 'paper-a' and p.property_source == 'paper' and p.model_c == 20
    assert p.half_turns == 10 and p.current_rms_a == 3500 and p.frequency_hz == 2000
    assert p.mesh_cell_type == 'quad' and p.order == 2 and p.bulk_dz_m == .02
    assert (c.cold_dr_m, c.transition_dr_m, c.hot_dr_m) == (.0002, .0001, .001)


def test_cli_routes_schedule_and_full_plotting(monkeypatch, tmp_path):
    from scikit_femm.benchmarks import team36_validation as validation
    from scikit_femm.benchmarks import team36_validation_plots as plotting
    seen = {}
    def capture(p, **kwargs):
        seen.update(parameters=p, **kwargs)
        return 'accepted-result'
    def plots(directory, **kwargs): seen['plot_result'] = kwargs['result']
    monkeypatch.setattr(validation, 'run_adaptive_team36', capture)
    monkeypatch.setattr(plotting, 'create_validation_plots', plots)
    assert validation.main(['--output', str(tmp_path)]) == 'accepted-result'
    np.testing.assert_array_equal(seen['times'], validation_times())
    assert seen['parameters'].material_model == 'paper-a'
    assert seen['plot_result'] == 'accepted-result'
    plan = json.loads((tmp_path/'validation_plan.json').read_text())
    assert plan['profile_times_s'] == list(PAPER_PROFILE_TIMES)
    assert json.loads((tmp_path/'validation_status.json').read_text())['completed']


@pytest.mark.integration
def test_native_saved_state_and_all_validation_plots(tmp_path):
    import meshio
    from scikit_femm.benchmarks.team36_adaptive import run_adaptive_team36, CurieMeshControls
    from scikit_femm.benchmarks.team36_validation_plots import load_saved_state, create_validation_plots
    from scikit_femm.benchmarks.team36_run import _fingerprint
    p = replace(validation_parameters(), half_turns=2, core_dr_m=.005,
                skin_dr_m=.00025, bulk_dz_m=.05, end_dz_m=.0005,
                copper_size_m=.01, air_size_m=.05)
    c = CurieMeshControls(cold_dr_m=.003, transition_dr_m=.0005,
                         hot_dr_m=.006, guard_m=.001)
    result = run_adaptive_team36(p, controls=c, times=[0, .2], output_directory=tmp_path, verbose=False)
    setup, t, a = load_saved_state(tmp_path, 1)
    assert _fingerprint(setup) == _fingerprint(result.setup)
    np.testing.assert_array_equal(t, result.temperature)
    np.testing.assert_array_equal(a, result.field)
    metrics = create_validation_plots(tmp_path, result=result)
    assert metrics['end_time_s'] == .2 and metrics['states'] == 2
    assert metrics['max_em_residual'] <= p.em_precision
    assert metrics['max_heat_residual'] <= p.heat_precision
    assert metrics['max_interface_jump_l2'] < 1e-12
    files = json.loads((tmp_path/'plots/validation_manifest.json').read_text())
    assert len(files) >= 28
    assert all(__import__('pathlib').Path(name).stat().st_size > 100 for name in files)
    exported = meshio.read(tmp_path/'plots/actual_em_000.2s.msh')
    np.testing.assert_array_equal(exported.points[:, :2].T, result.setup.em.skmesh.p)
    np.testing.assert_array_equal(exported.cells_dict['quad'].T, result.setup.em.skmesh.t)
