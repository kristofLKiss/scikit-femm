"""Unsmoothed permeability/gradient diagnostics and moving-mesh validation CLI."""
from dataclasses import replace
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from skfem import Basis

from ..mesh.layered import LayeredQuadGrid
from ..post.fields import magnetic_components
from ..post.losses import JouleLossEvaluator
from ..solvers.recycling import RecycledLUSolver
from .team36_model import Team36Parameters,build_team36,MU0
from .team36_run import radial_profile,solve_magnetic_state,_write_json
from .team36_study import interpolate_chunks
from .team36_adaptive import CurieMeshControls,plan_mesh,run_adaptive_team36


def radial_diagnostics(setup,temperature,field,*,count=2401):
    """Separate point constitutive reconstruction, P0 assembly and raw B jumps.

    Total variation is an indicator, not an error estimate: physical saturation
    can also make mu nonmonotone. Bz jumps are evaluated from both FE sides at
    identical geometric points; no smoothing or finite difference is applied.
    """
    basis=Basis(setup.heat.skmesh,setup.heat.elemtype)
    grid=LayeredQuadGrid(basis)
    profile=radial_profile(setup,temperature,field,count=count)
    em_basis=Basis(setup.em.skmesh,setup.em.elemtype)
    from .team36_front import billet_coefficients
    heat_a=billet_coefficients(setup,field)
    midplane_cells=grid.layers[0];nx=len(midplane_cells)
    radial_nodes=np.r_[grid.r0[midplane_cells[0]],grid.r1[midplane_cells]]
    cells=grid.cell_indices(np.array([profile['radius_m'],np.zeros(count)]))
    actual_t=setup.heat.compute_T_elem(temperature)
    actual_b=setup.em.compute_Bmag_elem(field)[setup.em_cells]
    model=setup.em.materials[setup.billet_names[0]].constitutive_model
    actual_mu=1/(MU0*model.reluctivity(n_elements=len(actual_t),Bmag=actual_b,T=actual_t))
    profile['mu_assembled']=actual_mu[cells]
    profile['mu_low_field']=1/(MU0*model.reluctivity(n_elements=count,Bmag=np.zeros(count),T=profile['temperature_c']+273.15))
    points=np.array([radial_nodes[1:-1],np.zeros(nx-1)])
    sides=[]
    for selected in (midplane_cells[:-1],midplane_cells[1:]):
        value,dr,dz=grid.operators(points,cells=selected)
        b=magnetic_components(value@heat_a,np.array([dr@heat_a,dz@heat_a]),points,'axi')
        sides.append(b[1])
    difference=sides[1]-sides[0]
    rms=float(np.sqrt(np.mean(abs(difference)**2))) if len(difference) else 0.
    reference=float(np.sqrt(np.mean(abs(np.r_[sides[0],sides[1]])**2))) if len(difference) else 0.
    mu=profile['mu_r']
    report=dict(bz_jump_rms_t=rms,bz_jump_relative=rms/max(reference,np.finfo(float).tiny),
        mu_total_variation=float(np.sum(abs(np.diff(mu)))),
        mu_variation_excess=float(np.sum(abs(np.diff(mu)))-abs(mu[-1]-mu[0])),
        max_point_vs_assembled_mu=float(np.max(abs(profile['mu_r']-profile['mu_assembled']))),
        radial_cells=nx,profile_points=count)
    return report,profile


def create_adaptive_plots(result):
    """Plot variable-mesh states without projecting them to a fake fixed history."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection,PolyCollection
    output=result.output_directory/'plots'; output.mkdir(exist_ok=True)
    files=[]
    def save(fig,name):
        fig.tight_layout()
        for extension in ('png','pdf'):
            path=output/f'{name}.{extension}';fig.savefig(path,dpi=170);files.append(str(path))
        plt.close(fig)
    rows=result.diagnostics
    times=np.array([v['time_s'] for v in rows])
    fig,axes=plt.subplots(1,3,figsize=(14,4))
    axes[0].plot(times,[v['power_w']/1000 for v in rows]);axes[0].set(ylabel='Full billet power [kW]')
    for key,label in (('center_c','axis'),('surface_c','surface')):
        axes[1].plot(times,[v[key] for v in rows],label=label)
    axes[1].legend();axes[1].set(ylabel='T [C]')
    axes[2].step(times,[v['em_dofs'] for v in rows],where='post');axes[2].set(ylabel='EM DOFs')
    for ax in axes: ax.set(xlabel='t [s]');ax.grid(alpha=.25)
    fig.suptitle('Adaptive coupled evolution; each state owns its mesh')
    save(fig,'power_temperature_dofs')
    selected=sorted(set([0,len(rows)//2,len(rows)-1]))
    fig,axes=plt.subplots(2,len(selected),figsize=(5*len(selected),8),squeeze=False)
    colors={'cold':'#4c78a8','curie':'#e45756','hot':'#f2cf5b'}
    for column,k in enumerate(selected):
        row=rows[k]
        with np.load(result.output_directory/f'state_{k:04d}.npz') as z:
            p,t=z['heat_p'],z['heat_t']
            segments=np.stack([p[:,t],p[:,np.roll(t,-1,axis=0)]],axis=2).transpose(3,1,2,0).reshape(-1,2,2)
            axes[0,column].add_collection(LineCollection(segments*1000,linewidths=.25,colors='#555555'))
            for name,cells in json.loads(str(z['phase_cells'])).items():
                polygons=p[:,t[:,cells]].transpose(2,1,0)*1000
                axes[0,column].add_collection(PolyCollection(polygons,facecolors=colors[name.removeprefix('billet_')],
                                                           alpha=.2,edgecolors='none'))
        axes[0,column].set(xlim=(0,30),ylim=(0,500),xlabel='r [mm]',ylabel='z [mm]',title=f"t={row['time_s']:g} s")
        profile=np.genfromtxt(result.output_directory/f'profile_{k:04d}.csv',delimiter=',',names=True)
        axes[1,column].plot(profile['radius_m']*1000,profile['mu_r'])
        axes[1,column].set(xlabel='r [mm]',ylabel='raw mu_r');axes[1,column].grid(alpha=.25)
    save(fig,'mesh_and_raw_permeability')
    _write_json(output/'manifest.json',files)
    return files


def frozen_refinement(reference_directory,output_directory,*,state_time=62.5,levels=(1.,.5)):
    """Identical prescribed old T field; compare fixed shell and adaptive meshes."""
    from .team36_plots import load_result
    from .team36_review import load_frozen_state
    output=Path(output_directory);output.mkdir(parents=True,exist_ok=True)
    reference=load_result(reference_directory,mesh_directory=output/'old_reference_mesh')
    old_t,old_a,seed_time=load_frozen_state(reference,state_time)
    p=replace(reference.setup.params,material_model='paper-a',property_source='paper',mesh_cell_type='quad',
        mesh_sizing='graded',core_dr_m=.001,skin_dr_m=.0001,bulk_dz_m=.02,copper_size_m=.004,air_size_m=.02)
    old_heat=Basis(reference.setup.heat.skmesh,reference.setup.heat.elemtype)
    old_em=Basis(reference.setup.em.skmesh,reference.setup.em.elemtype)
    base=build_team36(p,output_directory=output/'fixed_shell')
    temperature=interpolate_chunks(old_heat,old_t,Basis(base.heat.skmesh,base.heat.elemtype).doflocs)
    rows=[];profiles=[]
    for level in (None,*levels):
        started=perf_counter()
        name='fixed_shell' if level is None else f'adaptive_{level:g}'
        if level is None: setup=base;plan=None
        else:
            controls=CurieMeshControls(cold_dr_m=.0002*level,transition_dr_m=.0001*level,
                                       hot_dr_m=.001*level,guard_m=.0003)
            plan=plan_mesh(base,temperature,controls)
            setup=build_team36(p,output_directory=output/name,billet_patches=plan.patches)
            from .team36_front import apply_front_coordinates
            apply_front_coordinates(setup,plan)
        t=interpolate_chunks(old_heat,old_t,Basis(setup.heat.skmesh,setup.heat.elemtype).doflocs)
        if level is not None:
            from .team36_front import label_regions
            label_regions(setup,t,controls)
        seed=interpolate_chunks(old_em,old_a,Basis(setup.em.skmesh,setup.em.elemtype).doflocs)
        field,solver=solve_magnetic_state(setup,t,seed,linear_solver=RecycledLUSolver())
        report,profile=radial_diagnostics(setup,t,field)
        power=2*JouleLossEvaluator(setup.em,materials=setup.billet_names).evaluate(field,convention='rms').total
        row=dict(case=name,time_s=state_time,initial_guess_time_s=seed_time,power_w=power,solver=solver,
                 mesh=setup.mesh_report,ripple=report,seconds=perf_counter()-started)
        rows.append(row);profiles.append(profile)
        np.savez_compressed(output/name/'frozen_fields.npz',temperature=t,field=field)
        np.savetxt(output/name/'profile.csv',np.column_stack(list(profile.values())),
                   delimiter=',',header=','.join(profile),comments='')
        _write_json(output/'refinement.json',rows)
        print(name,power,report,solver,flush=True)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,3,figsize=(16,5))
    for row,profile in zip(rows,profiles):
        r=1000*profile['radius_m']
        axes[0].plot(r,profile['temperature_c'],label=row['case'])
        axes[1].plot(r,profile['mu_r'],label=row['case'])
        axes[2].plot(r,profile['mu_assembled'],label=row['case'])
    for ax,label in zip(axes,['Prescribed T [C]','Pointwise raw mu_r','P0 assembly mu_r']):
        ax.set(xlabel='r [mm]',ylabel=label);ax.grid(alpha=.25);ax.legend()
    fig.suptitle(f'Frozen {state_time:g} s legacy T; article A, new EM solves, no smoothing')
    fig.tight_layout()
    for extension in ('png','pdf'):fig.savefig(output/f'raw_refinement.{extension}',dpi=170)
    plt.close(fig)
    return rows


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=('frozen','continuation'))
    parser.add_argument('--reference',default='results/wp7-team36-70s')
    parser.add_argument('--output',default='results/wp8-curie-study')
    parser.add_argument('--state',type=float,default=62.5)
    parser.add_argument('--duration',type=float,default=2.)
    args=parser.parse_args(argv)
    if args.mode=='frozen':return frozen_refinement(args.reference,args.output,state_time=args.state)
    from .team36_plots import load_result
    from .team36_review import load_frozen_state
    output=Path(args.output)
    reference=load_result(args.reference,mesh_directory=output/'legacy_mesh')
    old_t,old_a,_=load_frozen_state(reference,args.state)
    _write_json(output/'continuation_source.json',dict(reference=str(Path(args.reference).resolve()),
        temperature_time_s=args.state,duration_s=args.duration,
        temperature_origin='Saved legacy-data T; this is not a new article-data prehistory.',
        continued_material_model='paper-a',continued_property_source='paper'))
    p=replace(reference.setup.params,material_model='paper-a',property_source='paper',mesh_cell_type='quad',
        mesh_sizing='graded',core_dr_m=.001,skin_dr_m=.0001,bulk_dz_m=.02,copper_size_m=.004,air_size_m=.02)
    setup=build_team36(p,output_directory=output/'seed_mesh')
    t=interpolate_chunks(Basis(reference.setup.heat.skmesh,reference.setup.heat.elemtype),old_t,
                         Basis(setup.heat.skmesh,setup.heat.elemtype).doflocs)
    a=interpolate_chunks(Basis(reference.setup.em.skmesh,reference.setup.em.elemtype),old_a,
                         Basis(setup.em.skmesh,setup.em.elemtype).doflocs)
    times=args.state+np.arange(int(round(args.duration/.5))+1)*.5
    result=run_adaptive_team36(p,controls=CurieMeshControls(transition_dr_m=.0001),times=times,
        initial_state=(setup,t,a),output_directory=output/'continuation')
    create_adaptive_plots(result)
    return result


if __name__=='__main__':main()
