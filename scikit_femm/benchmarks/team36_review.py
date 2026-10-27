"""Reproducible WP7 mesh-quality and article-law diagnostics; no remeshing."""
from dataclasses import replace
import argparse
from pathlib import Path
import numpy as np
from skfem import Basis

from ..mesh.quality import mesh_quality
from ..post.losses import JouleLossEvaluator
from ..solvers.recycling import RecycledLUSolver
from .team36_model import (Team36Parameters,Team36PaperModelA,Team36PaperModelB,
    build_team36,paper_conductivity,BILLET_NAMES)
from .team36 import steel_sigma_from_temperature_k
from .team36_run import _write_json,solve_magnetic_state,radial_profile
from .team36_study import interpolate_chunks


def compare_meshes(parameters,output_directory):
    """Keep physical inputs fixed while changing halo and element family."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    destination=Path(output_directory); destination.mkdir(parents=True,exist_ok=True)
    rows=[]
    fig,axes=plt.subplots(2,3,figsize=(13,9))
    for column,(name,sizing,family) in enumerate((('legacy','legacy','triangle'),
            ('graded_triangles','graded','triangle'),('graded_quads','graded','quad'))):
        p=replace(parameters,mesh_sizing=sizing,mesh_cell_type=family,
                  material_model='legacy',property_source='legacy')
        setup=build_team36(p,output_directory=destination/name)
        groups={material:mesh_quality(setup.em.skmesh,cells)
                for material,cells in setup.em.skmesh.subdomains.items()}
        rows.append(dict(case=name,mesh=setup.mesh_report,quality=groups))
        lines=setup.em.skmesh.p[:,setup.em.skmesh.facets].transpose(2,1,0)*1000
        for row in (0,1):
            ax=axes[row,column]
            ax.add_collection(LineCollection(lines,linewidths=.25,colors='#222222'))
            ax.set(xlabel='r [mm]',ylabel='z [mm]',title=name)
        axes[0,column].set(xlim=(0,1000*p.air_radius_m),ylim=(0,1000*p.air_height_m))
        axes[1,column].set(xlim=(25,80),ylim=(480,515))
        _write_json(destination/'mesh_quality.json',rows)
    fig.tight_layout()
    for suffix in ('png','pdf'):
        fig.savefig(destination/f'mesh_comparison.{suffix}',dpi=180)
    plt.close(fig)
    return rows


def compare_materials(output_directory):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from .team36_paper_data import CP_T_C,CP_VALUES,K_T_C,K_VALUES
    destination=Path(output_directory); destination.mkdir(parents=True,exist_ok=True)
    models={'A_C20':Team36PaperModelA(C=20,temperature_unit='C'),
            'A_C100':Team36PaperModelA(C=100,temperature_unit='C'),
            'B_alpha6':Team36PaperModelB(alpha=6,temperature_unit='C'),
            'B_alpha16':Team36PaperModelB(alpha=16,temperature_unit='C')}
    t=np.linspace(20,1000,600); h=np.r_[0.,np.geomspace(1,6e5,250)]
    fig,axes=plt.subplots(2,3,figsize=(13,8)); rows={}
    for name,model in models.items():
        axes[0,0].plot(h,model.forward_b(h,20),label=name)
        axes[0,1].plot(t,model.relative_permeability(0,t),label=name)
        axes[0,2].plot(t,model.relative_permeability(1500,t),label=name)
        rows[name]=dict(mu_low_20=float(model.relative_permeability(0,20)),
            mu_low_717=float(model.relative_permeability(0,717)),
            mu_low_770=float(model.relative_permeability(0,770)))
    axes[0,0].set(xlabel='H [A/m]',ylabel='B [T] at 20 C')
    axes[0,1].set(xlabel='T [C]',ylabel='mu_r, H -> 0')
    axes[0,2].set(xlabel='T [C]',ylabel='mu_r, H=1500 A/m')
    transport_t=np.linspace(0,1200,601)
    axes[1,0].plot(transport_t,steel_sigma_from_temperature_k(transport_t+273.15)/1e6,label='unchanged legacy')
    axes[1,0].plot(transport_t,paper_conductivity(transport_t+273.15)/1e6,label='digitized Fig. 2(c)')
    axes[1,0].set(xlabel='T [C]',ylabel='sigma [MS/m]')
    axes[1,1].plot(CP_T_C,CP_VALUES,'.-'); axes[1,1].set(xlabel='T [C]',ylabel='cp [J/kg/K]')
    axes[1,2].plot(K_T_C,K_VALUES,'.-'); axes[1,2].set(xlabel='T [C]',ylabel='k [W/m/K]')
    for ax in axes.flat:
        ax.grid(alpha=.25)
        if ax.get_legend_handles_labels()[0]: ax.legend(fontsize=8)
    fig.suptitle('Article equations and approximate digitized transport; no fitted correction')
    fig.tight_layout()
    for suffix in ('png','pdf'): fig.savefig(destination/f'article_materials.{suffix}',dpi=180)
    plt.close(fig)
    rows['sigma_700']=dict(legacy=float(steel_sigma_from_temperature_k(973.15)),paper=float(paper_conductivity(973.15)))
    _write_json(destination/'material_checks.json',rows)
    return rows


def load_frozen_state(reference,state_time):
    """Exact saved T history; nearest saved A is an initial guess only."""
    matches=np.flatnonzero(np.isclose(reference.times,state_time,rtol=0,atol=1e-10))
    if len(matches)!=1:
        raise ValueError('Requested frozen time is absent from the saved thermal history.')
    paths=list(reference.output_directory.glob('fields_*s.npz'))
    if not paths:
        raise ValueError('No saved magnetic initial guess is available.')
    def time(path): return float(path.stem.removeprefix('fields_').removesuffix('s'))
    selected=min(paths,key=lambda path:(abs(time(path)-state_time),time(path)))
    with np.load(selected) as saved:
        field=saved['field'].copy()
    return reference.T_hist[matches[0]].copy(),field,time(selected)


def compare_frozen_states(reference_directory,output_directory,*,state_time=0.):
    """Independent medium-grid EM solves at one fixed legacy temperature field.

    They are not new coupled histories and do not claim reproduction of the
    reference's time evolution. Constitutive, halo and cell-family changes are
    introduced one at a time before the complete article alternative.
    """
    from .team36_plots import load_result
    destination=Path(output_directory); destination.mkdir(parents=True,exist_ok=True)
    reference=load_result(reference_directory,mesh_directory=destination/'reference_mesh')
    p=replace(reference.setup.params,core_dr_m=.001,skin_dr_m=.0001,bulk_dz_m=.01,
              copper_size_m=.004,air_size_m=.02)
    old_t,old_a,seed_time=load_frozen_state(reference,state_time)
    em_basis=Basis(reference.setup.em.skmesh,reference.setup.em.elemtype)
    heat_basis=Basis(reference.setup.heat.skmesh,reference.setup.heat.elemtype)
    cases=(('legacy','legacy','triangle','legacy','legacy'),
        ('halo_only','graded','triangle','legacy','legacy'),
        ('quad_only','graded','quad','legacy','legacy'),
        ('article_magnetism','graded','quad','paper-a','legacy'),
        ('article_all_A','graded','quad','paper-a','paper'),
        ('article_all_B','graded','quad','paper-b','paper'))
    rows=[]
    for name,sizing,family,material,properties in cases:
        setup=build_team36(replace(p,mesh_sizing=sizing,mesh_cell_type=family,
            material_model=material,property_source=properties),output_directory=destination/name)
        temperature=interpolate_chunks(heat_basis,old_t,Basis(setup.heat.skmesh,setup.heat.elemtype).doflocs)
        seed=interpolate_chunks(em_basis,old_a,Basis(setup.em.skmesh,setup.em.elemtype).doflocs)
        field,report=solve_magnetic_state(setup,temperature,seed,linear_solver=RecycledLUSolver())
        power=2*JouleLossEvaluator(setup.em,materials=BILLET_NAMES).evaluate(field,convention='rms').total
        np.savez_compressed(destination/name/'frozen_fields.npz',temperature=temperature,field=field)
        profile=radial_profile(setup,temperature,field)
        np.savetxt(destination/name/'frozen_profile.csv',np.column_stack(list(profile.values())),
            delimiter=',',header=','.join(profile),comments='')
        rows.append(dict(case=name,time_s=state_time,initial_guess_time_s=seed_time,mesh=setup.mesh_report,
                         power_w=power,solver=report,mu_axis=float(profile['mu_r'][0])))
        _write_json(destination/'frozen_comparison.json',rows)
        print(name,power,report,flush=True)
    return rows


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=('mesh','materials','frozen'))
    parser.add_argument('--output',default='results/wp7-review')
    parser.add_argument('--reference',default='results/wp7-team36-70s')
    parser.add_argument('--state',type=float,default=0.)
    args=parser.parse_args(argv)
    if args.mode=='mesh': compare_meshes(Team36Parameters(),Path(args.output)/'mesh')
    elif args.mode=='materials': compare_materials(Path(args.output)/'materials')
    else: compare_frozen_states(args.reference,Path(args.output)/f'frozen_{args.state:g}s',state_time=args.state)


if __name__=='__main__': main()
