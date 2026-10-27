"""Full article-time TEAM36 A validation with explicit observation steps.

The article Fig. 6 ends at 80 s. Figs. 7/9 observe 12.5, 25, 49.5 and
62.5 s. Observation times split the requested time grid; they are never
interpolated states. No constitutive or integration method is changed.
"""
import argparse
from dataclasses import asdict,replace
from datetime import datetime, timezone
import hashlib
from pathlib import Path
import traceback

import numpy as np

from .team36_adaptive import CurieMeshControls, run_adaptive_team36
from .team36_model import Team36Parameters
from .team36_run import _write_json


PAPER_END_S = 80.
PAPER_PROFILE_TIMES = (12.5, 25., 49.5, 62.5)


def validation_times(end=PAPER_END_S, *, warmup_end=1., warmup_step=.2, step=1.):
    """Prescribed two-stage grid, split at every article profile time."""
    if any(not np.isfinite(v) or v <= 0 for v in (end, warmup_end, warmup_step, step)):
        raise ValueError('Time limits and steps must be positive and finite.')
    early_end = min(end, warmup_end)
    early = np.arange(int(np.ceil(early_end / warmup_step))) * warmup_step
    late = warmup_end + np.arange(1, int(np.ceil(max(0., end-warmup_end) / step))+1)*step
    values = np.r_[early[early < early_end], early_end, late[late < end], end,
                   [t for t in PAPER_PROFILE_TIMES if t <= end]]
    return np.unique(np.round(values, 12))


def validation_parameters(method='anderson'):
    """Same geometry/order/axial sizing as accepted adaptive_1 frozen study."""
    return Team36Parameters(material_model='paper-a', property_source='paper',
        mesh_cell_type='quad', mesh_sizing='graded', core_dr_m=.001,
        skin_dr_m=.0001, bulk_dz_m=.02, copper_size_m=.004, air_size_m=.02,
        em_method=method, heat_method=method if method in ('newton','hybrid') else 'picard')


def validation_controls(refinement='temperature'):
    return CurieMeshControls(cold_dr_m=.0002, transition_dr_m=.0001,
                             hot_dr_m=.001, guard_m=.0003,refinement=refinement)


def cold_magnetic_seed(directory,parameters):
    """Reuse only an initial EM guess, with independently checked uniform T0.

    Geometry, physical data, tolerances and discretization parameters must
    match; nonlinear solver selections may differ. The new mesh is rebuilt
    and EM is solved again before any power is accepted or heat advanced.
    """
    from .team36_validation_plots import load_saved_state
    setup,temperature,field=load_saved_state(directory,0)
    normalized=replace(setup.params,em_method=parameters.em_method,heat_method=parameters.heat_method)
    if normalized!=parameters or not np.all(temperature==parameters.initial_temperature_c+273.15):
        raise ValueError('Cold magnetic seed requires identical parameters and uniform initial temperature.')
    setup.params=parameters
    return setup,temperature,field


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results/team36-a-adaptive1-80s-dt1'))
    parser.add_argument('--end', type=float, default=PAPER_END_S)
    parser.add_argument('--warmup-end', type=float, default=1.)
    parser.add_argument('--warmup-step', type=float, default=.2)
    parser.add_argument('--step', type=float, default=1.)
    parser.add_argument('--method', choices=('anderson','picard','newton','hybrid'), default='anderson')
    parser.add_argument('--refinement', choices=('temperature','penetration','penetration-envelope'), default='temperature')
    parser.add_argument('--cold-seed',type=Path,help='Optional saved t=0 EM guess; uniform initial T is checked.')
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--plots-only', action='store_true')
    args = parser.parse_args(argv)
    from .team36_validation_plots import create_validation_plots
    if args.plots_only:
        return create_validation_plots(args.output)
    times = validation_times(args.end, warmup_end=args.warmup_end,
                             warmup_step=args.warmup_step, step=args.step)
    p, c = validation_parameters(args.method), validation_controls(args.refinement)
    initial=None if args.cold_seed is None or args.resume else cold_magnetic_seed(args.cold_seed,p)
    args.output.mkdir(parents=True, exist_ok=True)
    if not args.resume and (args.output/'checkpoint.npz').exists():
        raise FileExistsError('Use --resume or a new output directory.')
    article = Path(__file__).resolve().parents[2]/'examples/magnetics/TEAM/TEAM36/TEAM36_markdown_with_figures/TEAM36.md'
    plan = dict(parameters=asdict(p), controls=asdict(c), times_s=times.tolist(),
        warmup_end_s=args.warmup_end, warmup_step_s=args.warmup_step,
        main_step_s=args.step, article_end_s=PAPER_END_S,
        profile_times_s=[t for t in PAPER_PROFILE_TIMES if t <= args.end],
        source='Local TEAM36.md and original figure crops, Figs. 6, 7, 9.',
        cold_magnetic_seed=None if args.cold_seed is None else str(args.cold_seed),
        article_sha256=hashlib.sha256(article.read_bytes()).hexdigest() if article.exists() else None,
        note='Fresh uniform 20 C initial state; paper A C=20; adaptive_1 spatial targets; no inherited legacy temperature.')
    _write_json(args.output/'validation_plan.json', plan)
    print(f'Model A C=20, 0..{times[-1]:g} s, {len(times)-1} intervals; explicit article observations.', flush=True)
    started = datetime.now(timezone.utc).isoformat()
    status = dict(started_utc=started, stage='solving', completed=False)
    _write_json(args.output/'validation_status.json', status)
    try:
        result = run_adaptive_team36(p, controls=c, times=times,
                                    output_directory=args.output, resume=args.resume,initial_state=initial)
        status.update(stage='plotting', numerical_run_completed=True)
        _write_json(args.output/'validation_status.json', status)
        create_validation_plots(args.output, result=result)
    except Exception:
        status.update(stage=status['stage']+'_failed', error=traceback.format_exc())
        _write_json(args.output/'validation_status.json', status)
        raise
    status.update(stage='completed', completed=True, finished_utc=datetime.now(timezone.utc).isoformat())
    _write_json(args.output/'validation_status.json', status)
    return result


if __name__ == '__main__':
    main()
