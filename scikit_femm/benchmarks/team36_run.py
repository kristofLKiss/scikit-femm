"""Reproducible staggered TEAM36 run with conservative parent-cell transfer.

All reported powers and energies refer to the full (mirrored) billet. Phasors
are RMS, exp(+j omega t). Heat uses the preceding state's Joule source.
"""

from dataclasses import asdict, dataclass
from contextlib import contextmanager
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
from time import perf_counter

import numpy as np
from skfem import Basis

from ..post.fields import MagneticFieldEvaluator
from ..post.scalar import ScalarFieldEvaluator, volume_weights
from ..post.losses import JouleLossEvaluator
from ..solvers import Solver
from .team36 import steel_sigma_from_temperature_k
from .team36_model import BILLET_NAMES, MU0, Team36Parameters, build_team36

PROFILE_TIMES = (0., 10., 12.5, 25., 49.5, 62.5, 70.)


def requested_times(end=70.):
    """0..10 at 0.2 s, then 10..end at 0.5 s; include an exact endpoint."""
    if not np.isfinite(end) or end <= 0:
        raise ValueError('end must be positive and finite.')
    early = np.arange(int(round(min(end, 10.)/.2))+1)*.2
    late = 10.+np.arange(1, int(round(max(0.,end-10.)/.5))+1)*.5
    grid = np.r_[early, late]
    if not np.isclose(grid[-1], end, rtol=0, atol=1e-12):
        raise ValueError('end must lie on the requested time grid.')
    return grid


def transfer_joule_source(setup, report):
    """Volume-average on each parent cell, preserving its integrated power."""
    values = np.zeros(setup.em.skmesh.nelements)
    for name, sample in report.samples.items():
        values[setup.em.skmesh.subdomains[name]] = np.sum(
            sample.weights*sample.power_density, axis=1)/np.sum(sample.weights, axis=1)
    setup.source.values = values[setup.em_cells]
    basis = Basis(setup.heat.skmesh, setup.heat.elemtype)
    thermal_power = float(np.sum(volume_weights(basis, 'axi')*setup.source.values[:,None]))
    error = abs(thermal_power-report.total)/max(abs(report.total), np.finfo(float).tiny)
    if error > 1e-10:
        raise RuntimeError(f'Parent-cell Joule transfer lost power: {error:.3e}.')
    return error


def solve_magnetic_state(setup, temperature, previous=None, *, linear_solver=None):
    em, p = setup.em, setup.params
    temperatures = np.full(em.skmesh.nelements, p.initial_temperature_c+273.15)
    temperatures[setup.em_cells] = setup.heat.compute_T_elem(temperature)
    em.fields['T'] = temperatures
    for name in setup.billet_names:
        em.materials[name].Sigma = setup.conductivity(
            temperatures[em.skmesh.subdomains[name]])
    solver = Solver(em, initial_solution=previous, max_iter=p.max_iter,
        relaxation=.1, adaptive_relaxation=False,linear_solver=linear_solver,
        nonlinear_method=p.em_method if p.em_method in ('newton','hybrid') else 'picard')
    if p.em_method=='anderson':
        from .team36_solver import solve_harmonic_anderson
        return solve_harmonic_anderson(solver)
    field = solver.solve_step(0)
    return field, solver.step_reports[-1]


def thermal_balance(setup, old, new, dt):
    """Accepted backward-Euler algebraic balance, without claiming enthalpy exactness."""
    heat = setup.heat
    mass = heat.M_linear+heat.M_nonlinear
    storage = float(np.sum(mass @ ((new-old)/dt)))
    kb, rb, _, _ = heat.assemble_boundaries(u_iter=new)
    loss = float(np.sum(kb @ new-rb))
    power = float(np.sum(heat.rhs_total))
    return dict(storage_w=2*storage, boundary_loss_w=2*loss,
        source_w=2*power, balance_relative=abs(storage+loss-power)/max(abs(power),1.))


def radial_profile(setup, temperature, field, *, count=601):
    r = np.linspace(0, setup.params.radius_m, count)
    points = np.array([r, np.zeros_like(r)])
    thermal = ScalarFieldEvaluator(Basis(setup.heat.skmesh,setup.heat.elemtype),geomtype='axi')
    tq = thermal.at_points(temperature, points)['value']
    # Select the billet side explicitly on its surface, never the adjacent air.
    local_cells = setup.heat.skmesh.element_finder()(*points)
    bq = MagneticFieldEvaluator(Basis(setup.em.skmesh,setup.em.elemtype),geomtype='axi').at_points(
        field, points, cells=setup.em_cells[local_cells])['Bmag']
    model = setup.em.materials[setup.billet_names[0]].constitutive_model
    mu = 1/(MU0*model.reluctivity(n_elements=count, Bmag=bq,T=tq))
    return dict(radius_m=r, temperature_c=tq-273.15, mu_r=mu, b_rms_t=bq)


@dataclass
class Team36Result:
    setup: object
    times: np.ndarray
    T_hist: np.ndarray
    A_last: np.ndarray
    diagnostics: list
    output_directory: Path


def _write_json(path, content):
    temporary = path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(content, indent=2, allow_nan=False),encoding='utf-8')
    temporary.replace(path)


def _fingerprint(setup):
    digest = hashlib.sha256()
    for value in (setup.em.skmesh.p,setup.em.skmesh.t,setup.heat.skmesh.p,setup.heat.skmesh.t):
        digest.update(np.ascontiguousarray(value).tobytes())
    return digest.hexdigest()


@contextmanager
def _output_lock(directory):
    """OS-released single-writer lock, including after an interrupted process."""
    directory=Path(directory)
    directory.mkdir(parents=True,exist_ok=True)
    with (directory/'.run.lock').open('a+b') as stream:
        if stream.tell()==0:
            stream.write(b'0'); stream.flush()
        stream.seek(0)
        try:
            if os.name=='nt':
                import msvcrt
                msvcrt.locking(stream.fileno(),msvcrt.LK_NBLCK,1)
            else:
                import fcntl
                fcntl.flock(stream.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        except OSError as error:
            raise FileExistsError(f'Another TEAM36 writer is using {directory}.') from error
        try:
            yield
        finally:
            stream.seek(0)
            if os.name=='nt':
                msvcrt.locking(stream.fileno(),msvcrt.LK_UNLCK,1)
            else:
                fcntl.flock(stream.fileno(),fcntl.LOCK_UN)


def run_team36(params=None, *, times=None, output_directory='results/wp7-team36-70s',
               resume=False, verbose=True, profile_points=601):
    with _output_lock(output_directory):
        return _run_team36(params,times=times,output_directory=output_directory,
                          resume=resume,verbose=verbose,profile_points=profile_points)


def _run_team36(params=None, *, times=None, output_directory='results/wp7-team36-70s',
               resume=False, verbose=True, profile_points=601):
    """Run/continue the requested schedule; failure leaves the last accepted checkpoint."""
    p = params or Team36Parameters()
    times = requested_times() if times is None else np.asarray(times,dtype=float)
    if (times.ndim != 1 or len(times)<2 or times[0] != 0
            or not np.all(np.isfinite(times)) or np.any(np.diff(times)<=0)):
        raise ValueError('Provide finite, increasing times starting at zero.')
    destination = Path(output_directory)
    destination.mkdir(parents=True,exist_ok=True)
    if not resume and (destination/'checkpoint.npz').exists():
        raise FileExistsError('Output contains a checkpoint. Use resume or a new output directory.')
    started = perf_counter()
    setup = build_team36(p,output_directory=destination)
    fingerprint = _fingerprint(setup)
    metadata = dict(parameters=asdict(p),times=times.tolist(),mesh=setup.mesh_report,
                    mesh_sha256=fingerprint,phasors='RMS exp(+j omega t)',integrals='full billet')
    first, diagnostics, previous, older = 0, [], None, None
    elapsed_prior=0.
    history = np.full((len(times),setup.mesh_report['thermal_dofs']),np.nan)
    history[0] = p.initial_temperature_c+273.15
    energy, balance = 0., dict(storage_w=0.,boundary_loss_w=0.,source_w=0.,balance_relative=0.,
                              heat_iterations=0,heat_residual=0.,heat_seconds=0.)
    checkpoint = destination/'checkpoint.npz'
    if resume:
        with np.load(checkpoint,allow_pickle=False) as saved:
            recorded=json.loads(str(saved['metadata']))
            # Additive selectors default explicitly to the accepted legacy model.
            recorded['parameters']=asdict(Team36Parameters(**recorded['parameters']))
            if json.dumps(recorded,sort_keys=True) != json.dumps(metadata,sort_keys=True):
                raise ValueError('Checkpoint parameters, times or generated mesh do not match.')
            first = int(saved['step'])
            history[:first+1] = saved['temperature']
            previous = saved['field']
            older = saved['field_previous'] if 'field_previous' in saved else None
            diagnostics = json.loads(str(saved['diagnostics']))
            energy = float(saved['energy_j'])
            balance = json.loads(str(saved['balance']))
            elapsed_prior=float(saved['elapsed_s']) if 'elapsed_s' in saved else json.loads(
                (destination/'progress.json').read_text(encoding='utf-8'))['elapsed_s']
    _write_json(destination/'metadata.json',metadata)
    from ..solvers.recycling import RecycledLUSolver
    em_linear,heat_linear=RecycledLUSolver(),RecycledLUSolver()
    heat_solver = Solver(setup.heat,times=times,initial_solution=history[first],
        max_iter=p.max_iter, relaxation=.7,adaptive_relaxation=True,linear_solver=heat_linear,
        nonlinear_method=p.heat_method)
    losses = JouleLossEvaluator(setup.em,materials=BILLET_NAMES,
        categories={name:'iron_eddy' for name in BILLET_NAMES})
    probe = ScalarFieldEvaluator(Basis(setup.heat.skmesh,setup.heat.elemtype),geomtype='axi')
    probes = np.array([[0.,p.radius_m],[0.,0.]])
    _,operators = probe.point_operators(probes)
    for k in range(first,len(times)):
        step_started = perf_counter()
        seed=previous
        if k>=2 and older is not None and not (resume and k==first):
            seed=previous+(times[k]-times[k-1])/(times[k-1]-times[k-2])*(previous-older)
        field,em_report = solve_magnetic_state(setup,history[k],seed,linear_solver=em_linear)
        loss = losses.evaluate(field,convention='rms')
        transfer_error = transfer_joule_source(setup,loss)
        probe_t = operators[0] @ history[k]-273.15
        jump = max(interface.l2_norm(interface.evaluate(field).jump) for interface in setup.interfaces)
        row = dict(step=k,time_s=float(times[k]),power_w=2*loss.total,energy_j=energy,
            center_c=float(probe_t[0]),surface_c=float(probe_t[1]),
            min_c=float(history[k].min()-273.15),max_c=float(history[k].max()-273.15),
            em_iterations=em_report['iterations'],em_residual=em_report['residual'],
            em_seconds=em_report['seconds'],em_method=em_report['method'],
            em_assemblies=em_report['assemblies'],transfer_relative=transfer_error,interface_jump_l2=jump,
            **balance)
        if resume and k==first and k<len(diagnostics):
            for key,value in diagnostics[k].items():
                if key.startswith('em_'):
                    row[key]=value
        diagnostics = [item for item in diagnostics if item['step']<k]+[row]
        with (destination/'diagnostics.csv').open('w',newline='',encoding='utf-8') as stream:
            writer = csv.DictWriter(stream,fieldnames=list(row))
            writer.writeheader(); writer.writerows(diagnostics)
        if any(np.isclose(times[k],target,rtol=0,atol=1e-10) for target in PROFILE_TIMES):
            profile = radial_profile(setup,history[k],field,count=profile_points)
            np.savetxt(destination/f'profile_{times[k]:05.1f}s.csv',np.column_stack(list(profile.values())),
                delimiter=',',header=','.join(profile),comments='')
            np.savez_compressed(destination/f'fields_{times[k]:05.1f}s.npz',temperature=history[k],field=field)
        if resume and k==first:
            previous=field
        else:
            older,previous = previous,field
        # Save only accepted states; restart repeats their EM solve deterministically.
        temporary = destination/'checkpoint.tmp.npz'
        np.savez_compressed(temporary,metadata=json.dumps(metadata,sort_keys=True),step=k,
            temperature=history[:k+1],field=field,diagnostics=json.dumps(diagnostics),
            energy_j=energy,balance=json.dumps(balance),
            field_previous=older if older is not None else field,
            elapsed_s=elapsed_prior+perf_counter()-started)
        temporary.replace(checkpoint)
        _write_json(destination/'progress.json',dict(step=k,time_s=float(times[k]),
            completed=k==len(times)-1,power_w=row['power_w'],center_c=row['center_c'],
            surface_c=row['surface_c'],elapsed_s=elapsed_prior+perf_counter()-started))
        if verbose:
            print(f"{k:3d}/{len(times)-1}: t={times[k]:5.1f} s, P={row['power_w']/1000:8.3f} kW, "
                  f"Taxis={row['center_c']:7.2f} C, Ts={row['surface_c']:7.2f} C, "
                  f"EM={em_report['iterations']} it/{em_report['residual']:.2e}, "
                  f"{perf_counter()-step_started:.1f} s",flush=True)
        if k == len(times)-1:
            break
        dt = times[k+1]-times[k]
        history[k+1] = heat_solver.solve_step(k+1,u_prev=history[k],transient=True)
        balance = thermal_balance(setup,history[k],history[k+1],dt)
        thermal_report = heat_solver.step_reports[-1]
        balance.update(heat_iterations=thermal_report['iterations'],heat_residual=thermal_report['residual'],
                       heat_seconds=thermal_report['seconds'])
        # Keep a stable CSV schema for the initial state too.
        energy += row['power_w']*dt
    np.savez_compressed(destination/'history.npz',times=times,temperature=history,field_last=previous,
        mesh_p=setup.heat.skmesh.p,mesh_t=setup.heat.skmesh.t)
    _write_json(destination/'run_summary.json',dict(completed=True,states=len(times),steps=len(times)-1,
        end_time_s=float(times[-1]),elapsed_s=elapsed_prior+perf_counter()-started,energy_j=energy,
        final_center_c=diagnostics[-1]['center_c'],final_surface_c=diagnostics[-1]['surface_c'],
        max_transfer_relative=max(row['transfer_relative'] for row in diagnostics),
        max_balance_relative=max(row['balance_relative'] for row in diagnostics),
        max_em_residual=max(row['em_residual'] for row in diagnostics),
        linear_solvers=dict(em=dict(factorizations=em_linear.factorizations,krylov_iterations=em_linear.krylov_iterations),
                            heat=dict(factorizations=heat_linear.factorizations,krylov_iterations=heat_linear.krylov_iterations))))
    return Team36Result(setup,times,history,previous,diagnostics,destination)


def main(argv=None,*,defaults=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',default='results/wp7-team36-70s')
    parser.add_argument('--end',type=float,default=70.)
    parser.add_argument('--resume',action='store_true')
    parser.add_argument('--plots',action='store_true')
    parser.add_argument('--material',choices=('legacy','paper-a','paper-b'),default='legacy')
    parser.add_argument('--properties',choices=('legacy','paper'),default='legacy')
    parser.add_argument('--mesh',choices=('triangle','quad'),default='triangle')
    parser.add_argument('--sizing',choices=('legacy','graded'),default='legacy')
    parser.add_argument('--growth-rate',type=float,default=.3)
    parser.add_argument('--model-c',type=float,default=20.)
    parser.add_argument('--alpha',type=float,default=6.)
    parser.add_argument('--em-method', choices=('anderson','picard','newton','hybrid'), default='anderson')
    parser.add_argument('--heat-method', choices=('picard','newton','hybrid'), default='picard')
    parser.add_argument('--adaptive',action='store_true',help='Follow the thermal transition with conforming quads.')
    parser.add_argument('--refinement',choices=('temperature','penetration','penetration-envelope'),default='temperature')
    parser.add_argument('--cold-dr',type=float,default=.0002)
    parser.add_argument('--transition-dr',type=float,default=.00005)
    parser.add_argument('--hot-dr',type=float,default=.001)
    parser.add_argument('--front-guard',type=float,default=.0003)
    parser.add_argument('--transition-below',type=float,default=50.)
    parser.add_argument('--transition-above',type=float,default=30.)
    parser.set_defaults(**(defaults or {}))
    args = parser.parse_args(argv)
    p=Team36Parameters(material_model=args.material,property_source=args.properties,
        mesh_cell_type='quad' if args.adaptive else args.mesh,
        mesh_sizing='graded' if args.adaptive else args.sizing,mesh_growth_rate=args.growth_rate,
        model_c=args.model_c,model_alpha=args.alpha,em_method=args.em_method,heat_method=args.heat_method)
    if args.adaptive:
        from .team36_adaptive import CurieMeshControls,run_adaptive_team36
        controls=CurieMeshControls(cold_dr_m=args.cold_dr,transition_dr_m=args.transition_dr,
            hot_dr_m=args.hot_dr,guard_m=args.front_guard,below_curie_c=args.transition_below,
            above_curie_c=args.transition_above,refinement=args.refinement)
        result=run_adaptive_team36(p,controls=controls,times=requested_times(args.end),
            output_directory=args.output,resume=args.resume)
        if args.plots:
            from .team36_adaptive_study import create_adaptive_plots
            create_adaptive_plots(result)
        return result
    result = run_team36(p,times=requested_times(args.end),output_directory=args.output,resume=args.resume)
    if args.plots:
        from .team36_plots import create_plots
        create_plots(result)


if __name__ == '__main__':
    main()
