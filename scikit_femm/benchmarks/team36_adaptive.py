"""Temperature-following conforming TEAM36 mesh, with conservative heat remap.

Cold/Curie/hot are mesh labels for one continuous material law. The radial
envelope covers all axial cells, including the end; it may deliberately
over-refine a curved front. This module does not model material motion.
"""
from dataclasses import asdict,dataclass,replace
import csv
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from skfem import Basis

from ..mesh.remap import RectangularGrid,project_enthalpy
from ..post.losses import JouleLossEvaluator
from ..solvers import Solver
from ..solvers.recycling import RecycledLUSolver
from .team36_model import Team36Parameters,BilletPatch,build_team36
from .team36_run import (_fingerprint,_output_lock,_write_json,requested_times,
                        radial_profile,solve_magnetic_state,thermal_balance,transfer_joule_source)
from .team36_study import interpolate_chunks


@dataclass(frozen=True)
class CurieMeshControls:
    cold_dr_m: float = .0002
    transition_dr_m: float = .00005
    hot_dr_m: float = .001
    below_curie_c: float = 50.
    above_curie_c: float = 30.
    guard_m: float = .0003
    remap_rtol: float = 1e-10
    remap_quadrature_rtol: float = 1e-4
    refinement: str = 'temperature'

    def __post_init__(self):
        if self.refinement not in ('temperature','penetration','penetration-envelope'):
            raise ValueError('Refinement must be temperature, penetration or penetration-envelope.')
        if any(not np.isfinite(v) or v<=0 for k,v in asdict(self).items() if k!='refinement'):
            raise ValueError('Adaptive controls must be positive and finite.')
        if (self.transition_dr_m>min(self.cold_dr_m,self.hot_dr_m)
                or self.guard_m<2*self.transition_dr_m or self.remap_rtol>=1
                or self.remap_quadrature_rtol>=1):
            raise ValueError('Fine band must resolve its guard and be finer than both outer regions.')


@dataclass(frozen=True)
class CurieMeshPlan:
    patches: tuple
    transition_bounds_m: tuple | None
    required_bounds_m: tuple | None
    reason: str
    row_z: tuple = ()
    row_r: tuple = ()

    @property
    def signature(self):
        return (tuple((p.name,p.bounds,p.dr_m,p.dz_m,p.phase) for p in self.patches),self.row_z,self.row_r)


def _patches(p,bands):
    patches=[]
    for label,r0,r1,dr,phase in bands:
        for end,z0,z1,dz in ((False,0.,p.half_length_m-p.end_width_m,p.bulk_dz_m),
                             (True,p.half_length_m-p.end_width_m,p.half_length_m,p.end_dz_m)):
            patches.append(BilletPatch('billet_'+label+('_end' if end else ''),
                (float(r0),z0,float(r1),z1),float(dr),dz,phase))
    return tuple(patches)


def initial_plan(p,controls,*,temperature_c=None):
    """Resolve a uniform initial temperature without inventing absent phases."""
    t=p.initial_temperature_c if temperature_c is None else temperature_c
    if controls.refinement in ('penetration','penetration-envelope'):
        from .team36_front import penetration_band,envelope_band
        from .team36_model import Team36PaperModelA,Team36PaperModelB,paper_conductivity
        if p.material_model not in ('paper-a','paper-b') or p.property_source!='paper':
            raise ValueError('Penetration refinement currently requires the validated paper A/B laws.')
        law=(Team36PaperModelA(C=p.model_c,Tc=p.curie_c) if p.material_model=='paper-a'
             else Team36PaperModelB(alpha=p.model_alpha,Tc=p.curie_c))
        r=np.array([0.,p.radius_m]); temperatures=np.full(2,t+273.15)
        band=(envelope_band(r,temperatures,p) if controls.refinement=='penetration-envelope' else
              penetration_band(r,temperatures,np.zeros(2),law,paper_conductivity,p))
        bands=[]
        if band is None:
            bands=[('hot',0.,p.radius_m,controls.hot_dr_m,'hot')]
        else:
            a,b=band
            if a>0:bands.append(('core',0.,a,controls.cold_dr_m,'core'))
            bands.append(('penetration',a,b,controls.transition_dr_m,'penetration'))
            if b<p.radius_m:bands.append(('hot',b,p.radius_m,controls.hot_dr_m,'hot'))
        reason=('fixed material/frequency penetration envelope' if controls.refinement=='penetration-envelope'
                else 'low-field penetration seed; EM correction follows')
        return CurieMeshPlan(_patches(p,bands),band,band,reason)
    if t<p.curie_c-controls.below_curie_c:
        r=p.radius_m-p.skin_width_m
        bands=[('cold',0.,r,controls.cold_dr_m,'cold'),
               ('cold_skin',r,p.radius_m,min(p.skin_dr_m,controls.transition_dr_m),'cold')]
        bounds=None
    elif t>p.curie_c+controls.above_curie_c:
        bands=[('hot',0.,p.radius_m,controls.hot_dr_m,'hot')]; bounds=None
    else:
        bands=[('curie',0.,p.radius_m,controls.transition_dr_m,'curie')]
        bounds=(0.,p.radius_m)
    return CurieMeshPlan(_patches(p,bands),bounds,bounds,'uniform initial temperature')


def plan_envelope(setup,temperature,controls,previous=None):
    """Use conservative Q2 cell bounds, then a radial envelope over every z."""
    p=setup.params
    grid=RectangularGrid(Basis(setup.heat.skmesh,setup.heat.elemtype))
    minimum,maximum=grid.bounds(temperature)
    nx,ny=[len(v)-1 for v in grid.axes]
    lower=(minimum[grid.cells].reshape(ny,nx).min(axis=0)-273.15)
    upper=(maximum[grid.cells].reshape(ny,nx).max(axis=0)-273.15)
    cold=upper<p.curie_c-controls.below_curie_c
    hot=lower>p.curie_c+controls.above_curie_c
    if np.all(cold):
        return initial_plan(p,controls,temperature_c=p.curie_c-controls.below_curie_c-1)
    if np.all(hot):
        return CurieMeshPlan(_patches(p,[('hot',0.,p.radius_m,controls.hot_dr_m,'hot')]),
                             None,None,'all axial cells safely hot')
    # Only a contiguous cold core and hot exterior are allowed to be coarse.
    left=next((i for i,value in enumerate(cold) if not value),nx)
    right=next((nx-i for i,value in enumerate(hot[::-1]) if not value),0)
    required=(float(grid.axes[0][left]),float(grid.axes[0][right]))
    snap=2*controls.transition_dr_m
    a=max(0.,np.floor((required[0]-controls.guard_m)/snap)*snap)
    b=min(p.radius_m,np.ceil((required[1]+controls.guard_m)/snap)*snap)
    if previous is not None and previous.transition_bounds_m is not None:
        old_a,old_b=previous.transition_bounds_m
        if (required[0]>=old_a+controls.guard_m/2 or old_a==0) and (
                required[1]<=old_b-controls.guard_m/2 or old_b==p.radius_m):
            if old_b-old_a<=b-a+4*controls.guard_m:
                return CurieMeshPlan(previous.patches,previous.transition_bounds_m,required,'front retained within guard')
    bands=[]
    if a>0: bands.append(('cold',0.,a,controls.cold_dr_m,'cold'))
    bands.append(('curie',a,b,controls.transition_dr_m,'curie'))
    if b<p.radius_m: bands.append(('hot',b,p.radius_m,controls.hot_dr_m,'hot'))
    return CurieMeshPlan(_patches(p,bands),(float(a),float(b)),required,'transition envelope moved')


def plan_mesh(setup,temperature,controls,previous=None,*,field=None):
    """Follow the local front with conforming z-dependent radial node rows."""
    from .team36_front import front_plan
    return front_plan(setup,temperature,controls,previous,field=field)


def remesh_state(setup,temperature,field,plan,controls,*,output_directory):
    """Build a candidate; failures leave the caller's accepted state untouched."""
    candidate=build_team36(setup.params,output_directory=output_directory,billet_patches=plan.patches)
    from .team36_front import apply_front_coordinates,label_regions,magnetic_seed
    apply_front_coordinates(candidate,plan)
    old=Basis(setup.heat.skmesh,setup.heat.elemtype)
    new=Basis(candidate.heat.skmesh,candidate.heat.elemtype)
    from .team36_assessment import heat_capacity_primitive
    primitive=setup.cp_primitive or heat_capacity_primitive
    model=next(iter(setup.heat.materials.values())).constitutive_model
    def cp(t):
        shape=np.asarray(t).shape
        return model.heat_capacity(n_elements=np.size(t),T=np.asarray(t).ravel()).reshape(shape)
    remap=project_enthalpy(old,new,temperature,enthalpy=lambda t:primitive(t-273.15),capacity=cp,
        density=setup.params.density_kg_m3,rtol=controls.remap_rtol,
        bounds=(273.15,1473.15) if setup.params.property_source=='paper' else None)
    if remap.report['quadrature_relative']>controls.remap_quadrature_rtol:
        raise RuntimeError('Enthalpy overlay/native quadrature discrepancy exceeds remap budget; retain old mesh.')
    seed=None if field is None else magnetic_seed(setup,field,Basis(candidate.em.skmesh,candidate.em.elemtype))
    label_regions(candidate,remap.temperature,controls,field=seed)
    return candidate,remap.temperature,seed,remap.report


@dataclass
class AdaptiveTeam36Result:
    setup: object
    temperature: np.ndarray
    field: np.ndarray
    diagnostics: list
    remesh_events: list
    output_directory: Path


def _save_state(path,setup,t,field,plan,step,*,restart_data=None):
    temporary=path.with_suffix('.tmp.npz')
    np.savez_compressed(temporary,step=step,temperature=t,field=field,
        em_p=setup.em.skmesh.p,em_t=setup.em.skmesh.t,
        heat_p=setup.heat.skmesh.p,heat_t=setup.heat.skmesh.t,
        layout=json.dumps([asdict(v) for v in plan.patches]),mesh_sha256=_fingerprint(setup),
        row_z=np.asarray(plan.row_z),row_r=np.asarray(plan.row_r),
        phase_cells=json.dumps({name:setup.heat.skmesh.subdomains[name].tolist() for name in setup.billet_names}),
        mesh_report=json.dumps(setup.mesh_report),
        restart_data=json.dumps(restart_data))
    temporary.replace(path)


def run_adaptive_team36(params=None,*,controls=None,times=None,output_directory='results/wp8-team36',
                        resume=False,verbose=True,initial_state=None):
    """Accepted-state adaptive staggered run; per-state files have their own mesh.

    Optional (setup,T,A) initial_state supports explicit frozen-state continuation
    studies. It is not labeled as a new self-consistent article-data prehistory.
    """
    p=params or Team36Parameters(material_model='paper-a',property_source='paper',
                                mesh_cell_type='quad',mesh_sizing='graded')
    c=controls or CurieMeshControls()
    times=requested_times() if times is None else np.asarray(times,dtype=float)
    if (times.ndim!=1 or len(times)<2 or not np.all(np.isfinite(times)) or np.any(np.diff(times)<=0)
            or (initial_state is None and not resume and times[0]!=0) or (resume and initial_state is not None)):
        raise ValueError('Provide increasing times; nonzero start requires explicit initial_state.')
    if p.mesh_cell_type!='quad' or p.mesh_sizing!='graded':
        raise ValueError('Adaptive TEAM36 requires native quads and graded exterior sizing.')
    destination=Path(output_directory)
    with _output_lock(destination):
        return _run(p,c,times,destination,resume,verbose,initial_state)


def _run(p,c,times,destination,resume,verbose,initial_state):
    started=perf_counter(); checkpoint=destination/'checkpoint.npz'
    config=dict(parameters=asdict(p),controls=asdict(c),times=times.tolist(),
                phasors='RMS exp(+j omega t)',integrals='full billet',
                initial_state='external accepted temperature' if initial_state is not None else 'uniform')
    if not resume and checkpoint.exists(): raise FileExistsError('Use resume or a new output directory.')
    rows=[]; events=[]; first=0; energy=0.; elapsed=0.
    if resume:
        recorded=json.loads((destination/'metadata.json').read_text())
        recorded['parameters']=asdict(Team36Parameters(**recorded['parameters']))
        recorded['controls']=asdict(CurieMeshControls(**recorded['controls']))
        config['initial_state']=recorded['initial_state']
        if recorded!=config: raise ValueError('Adaptive checkpoint configuration does not match.')
        with np.load(checkpoint,allow_pickle=False) as z:
            first=int(z['step']); t=z['temperature'].copy(); seed=z['field'].copy()
            patches=tuple(BilletPatch(**{**v,'bounds':tuple(v['bounds'])}) for v in json.loads(str(z['layout'])))
            curie=[v for v in patches if v.phase=='curie']
            bounds=None if not curie else (min(v.bounds[0] for v in curie),max(v.bounds[2] for v in curie))
            plan=CurieMeshPlan(patches,bounds,bounds,'restart',tuple(z['row_z'].tolist()),
                               tuple(tuple(row) for row in z['row_r'].tolist()))
            setup=build_team36(p,output_directory=destination/f'mesh_restart_{first:04d}',billet_patches=patches)
            from .team36_front import label_regions
            setup.em.skmesh=replace(setup.em.skmesh,doflocs=z['em_p'].copy())
            setup.heat.skmesh=replace(setup.heat.skmesh,doflocs=z['heat_p'].copy())
            label_regions(setup,t,c,field=seed)
            if _fingerprint(setup)!=str(z['mesh_sha256']): raise ValueError('Adaptive checkpoint mesh changed.')
            ledger=json.loads(str(z['restart_data']))
        rows=ledger['rows'][:first+1]; events=[v for v in ledger['events'] if v['step']<=first]
        energy=rows[-1]['energy_j']; elapsed=ledger['elapsed_s']
    else:
        plan=initial_plan(p,c)
        if initial_state is None:
            setup=build_team36(p,output_directory=destination/'mesh_0000',billet_patches=plan.patches)
            t=np.full(Basis(setup.heat.skmesh,setup.heat.elemtype).N,p.initial_temperature_c+273.15); seed=None
            from .team36_front import label_regions
            label_regions(setup,t,c)
        else:
            old,t,seed=initial_state
            if old.params!=p: raise ValueError('External state must use the selected parameters/materials.')
            plan=plan_mesh(old,t,c,field=seed)
            setup,t,seed,report=remesh_state(old,t,seed,plan,c,output_directory=destination/'mesh_0000')
            events.append(dict(step=0,time_s=float(times[0]),reason='external initial state',transfer=report))
    _write_json(destination/'metadata.json',config)
    em_linear,heat_linear=RecycledLUSolver(),RecycledLUSolver()
    balance=dict(storage_w=0.,boundary_loss_w=0.,source_w=0.,balance_relative=0.,heat_residual=0.,
                 heat_iterations=0,heat_seconds=0.,heat_jacobians=0,heat_jacobian_nnz=0)
    for k in range(first,len(times)):
        field,em_report=solve_magnetic_state(setup,t,seed,linear_solver=em_linear)
        if c.refinement=='penetration':
            # Resolve field-dependent density at the same physical time before
            # accepting power or advancing heat. A low-field seed is not a
            # saturated cold-billet mesh estimate.
            for mesh_iteration in range(8):
                corrected=plan_mesh(setup,t,c,previous=plan,field=field)
                if corrected.signature==plan.signature:break
                setup,t,seed,report=remesh_state(setup,t,field,corrected,c,
                    output_directory=destination/f'mesh_{k:04d}_em_{mesh_iteration:02d}')
                events.append(dict(step=k,time_s=float(times[k]),reason='EM penetration monitor correction',
                    transfer=report))
                plan=corrected
                em_linear,heat_linear=RecycledLUSolver(),RecycledLUSolver()
                field,em_report=solve_magnetic_state(setup,t,seed,linear_solver=em_linear)
            else:
                raise RuntimeError('Penetration mesh did not stabilize in eight corrections at one time; state not accepted.')
            from .team36_front import label_regions
            label_regions(setup,t,c,field=field)
        loss=JouleLossEvaluator(setup.em,materials=setup.billet_names).evaluate(field,convention='rms')
        transfer=transfer_joule_source(setup,loss)
        profile=radial_profile(setup,t,field)
        row=dict(step=k,time_s=float(times[k]),power_w=2*loss.total,energy_j=float(energy),
            center_c=float(profile['temperature_c'][0]),surface_c=float(profile['temperature_c'][-1]),
            em_residual=em_report['residual'],em_iterations=em_report['iterations'],
            em_seconds=em_report['seconds'],thermal_dofs=len(t),em_dofs=len(field),
            em_method=em_report['method'],em_jacobians=em_report.get('jacobians',0),
            em_jacobian_nnz=em_report.get('jacobian_nnz',0),
            em_newton_fallbacks=em_report.get('newton_fallbacks',0),
            transfer_relative=transfer,interface_jump_l2=max((i.l2_norm(i.evaluate(field).jump) for i in setup.interfaces),default=0.),
            **balance)
        if resume and k==first:
            row={**row,**rows[-1]}
        # Historical checkpoints predate additive Newton diagnostics.
        for prior in rows:
            for key in ('em_jacobians','em_jacobian_nnz','em_newton_fallbacks',
                        'heat_iterations','heat_seconds','heat_jacobians','heat_jacobian_nnz'):
                prior.setdefault(key,0)
            prior.setdefault('em_method',p.em_method)
        rows=rows[:k]+[row]
        _save_state(destination/f'state_{k:04d}.npz',setup,t,field,plan,k)
        _save_state(checkpoint,setup,t,field,plan,k,restart_data=dict(
            rows=rows,events=events,elapsed_s=elapsed+perf_counter()-started))
        np.savetxt(destination/f'profile_{k:04d}.csv',np.column_stack(list(profile.values())),
                   delimiter=',',header=','.join(profile),comments='')
        _write_json(destination/'ledger.json',dict(rows=rows,events=events,elapsed_s=elapsed+perf_counter()-started))
        _write_json(destination/'progress.json',dict(step=k,time_s=float(times[k]),completed=k==len(times)-1,
                                                     em_dofs=len(field),power_w=row['power_w']))
        with (destination/'diagnostics.csv').open('w',newline='',encoding='utf-8') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(row));writer.writeheader();writer.writerows(rows)
        if verbose: print(f"adaptive {k}/{len(times)-1} t={times[k]:g} s, P={row['power_w']/1000:.3f} kW, DOFs={len(field)}, remeshes={len(events)}",flush=True)
        if k==len(times)-1: break
        dt=float(times[k+1]-times[k])
        heat_solver=Solver(setup.heat,times=times[k:k+2],initial_solution=t,max_iter=p.max_iter,
                           relaxation=.7,adaptive_relaxation=True,linear_solver=heat_linear,
                           nonlinear_method=p.heat_method)
        new_t=heat_solver.solve_step(1,u_prev=t,transient=True)
        balance=thermal_balance(setup,t,new_t,dt)
        balance['heat_residual']=heat_solver.step_reports[-1]['residual']
        heat_report=heat_solver.step_reports[-1]
        balance.update(heat_iterations=heat_report['iterations'],heat_seconds=heat_report['seconds'],
            heat_jacobians=heat_report.get('jacobians',0),heat_jacobian_nnz=heat_report.get('jacobian_nnz',0))
        new_plan=plan_mesh(setup,new_t,c,previous=plan,field=field)
        seed=field
        if new_plan.signature!=plan.signature:
            candidate,new_t,seed,report=remesh_state(setup,new_t,field,new_plan,c,
                output_directory=destination/f'mesh_{k+1:04d}')
            events.append(dict(step=k+1,time_s=float(times[k+1]),reason=new_plan.reason,
                required_bounds_m=new_plan.required_bounds_m,transition_bounds_m=new_plan.transition_bounds_m,
                old_em_dofs=len(field),new_em_dofs=candidate.mesh_report['em_dofs'],transfer=report,
                em_factorizations_discarded=em_linear.factorizations,
                heat_factorizations_discarded=heat_linear.factorizations))
            setup=candidate
            em_linear,heat_linear=RecycledLUSolver(),RecycledLUSolver()
        else:
            from .team36_front import label_regions
            label_regions(setup,new_t,c,field=field)
        t,plan=new_t,new_plan
        energy+=row['power_w']*dt
    _write_json(destination/'run_summary.json',dict(completed=True,states=len(rows),remeshes=len(events),
        end_time_s=float(times[-1]),elapsed_s=elapsed+perf_counter()-started,energy_j=energy,
        initial_state=config['initial_state'],max_em_residual=max(v['em_residual'] for v in rows),
        max_heat_residual=max(v['heat_residual'] for v in rows),
        final_mesh=setup.mesh_report,
        max_remap_energy_relative=max((v['transfer']['energy_relative'] for v in events),default=0.)))
    return AdaptiveTeam36Result(setup,t,field,rows,events,destination)
