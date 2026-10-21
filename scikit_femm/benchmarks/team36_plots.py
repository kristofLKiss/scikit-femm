"""Scientific PNG/PDF counterparts to TEAM36 reference Figures 1--9."""

import csv
import json
from pathlib import Path

import numpy as np

from .team36 import (TEAM36_H_TABLE,TEAM36_MU20_TABLE,TEAM36_LAMBDA_T_C,
    TEAM36_LAMBDA_W_MK,TEAM36_CP_T_C,TEAM36_CP_J_KGK,
    TEAM36_RHOEL_T_C,TEAM36_RHOEL_OHM_M)
from .team36_model import Team36Parameters,build_team36


def reference_mu20(field_strength):
    """Runtime first-positive low-field policy, without modifying input tables."""
    from ..physics.magnetic import Team36TemperatureMagneticModel
    model=Team36TemperatureMagneticModel(TEAM36_H_TABLE,TEAM36_MU20_TABLE)
    return np.interp(field_strength,model.H_table,model.mu20_table)


def material_bh_table():
    """Distinguish the literal mu20 table from the preserved Model A runtime law."""
    from ..physics.magnetic import Team36TemperatureMagneticModel
    model=Team36TemperatureMagneticModel(TEAM36_H_TABLE,TEAM36_MU20_TABLE)
    mu0=4*np.pi*1e-7
    raw=mu0*model.H_table*TEAM36_MU20_TABLE
    runtime=mu0*model.H_table*(1+model.f_temperature(np.array([20.]))[0]*model.mu20_table)
    return model.H_table,raw,runtime


def load_result(directory,*,mesh_directory=None):
    """Rebuild deterministic geometry for plotting a completed numeric checkpoint."""
    from .team36_run import Team36Result,_fingerprint
    directory=Path(directory)
    metadata=json.loads((directory/'metadata.json').read_text(encoding='utf-8'))
    mesh_directory=directory/'plot_mesh' if mesh_directory is None else Path(mesh_directory)
    setup=build_team36(Team36Parameters(**metadata['parameters']),output_directory=mesh_directory)
    if _fingerprint(setup)!=metadata['mesh_sha256']:
        raise ValueError('Regenerated plot mesh differs from the recorded simulation mesh.')
    with np.load(directory/'history.npz') as saved:
        times,temperatures,field=saved['times'],saved['temperature'],saved['field_last']
    with (directory/'diagnostics.csv').open(encoding='utf-8',newline='') as stream:
        diagnostics=list(csv.DictReader(stream))
    return Team36Result(setup,times,temperatures,field,diagnostics,directory)


def create_plots(result):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    from matplotlib.collections import LineCollection
    from ..physics.magnetic import Team36TemperatureMagneticModel
    from .team36_model import Team36PaperModelA,Team36PaperModelB
    from .team36_paper_data import CP_T_C,CP_VALUES,K_T_C,K_VALUES,SIGMA_T_C,SIGMA_VALUES

    destination=result.output_directory/'plots'
    destination.mkdir(exist_ok=True)
    setup,p=result.setup,result.setup.params
    run_label=(f'Model B, alpha={p.model_alpha:g}' if p.material_model=='paper-b'
               else f'Model A, C={p.model_c:g} °C')
    paper=p.material_model!='legacy'
    cp_t,cp=(CP_T_C,CP_VALUES) if p.property_source=='paper' else (TEAM36_CP_T_C,TEAM36_CP_J_KGK)
    k_t,k=(K_T_C,K_VALUES) if p.property_source=='paper' else (TEAM36_LAMBDA_T_C,TEAM36_LAMBDA_W_MK)
    sigma_t,sigma=(SIGMA_T_C,SIGMA_VALUES) if p.property_source=='paper' else (TEAM36_RHOEL_T_C,1/TEAM36_RHOEL_OHM_M)
    def draw_mesh(ax):
        lines=setup.em.skmesh.p[:,setup.em.skmesh.facets].transpose(2,1,0)*1000
        ax.add_collection(LineCollection(lines,linewidths=.3,colors='#333333'))
    plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.25,'savefig.dpi':180})
    files=[]
    def save(fig,name):
        fig.tight_layout()
        for extension in ('png','pdf'):
            path=destination/f'{name}.{extension}'
            fig.savefig(path)
            files.append(str(path))
        plt.close(fig)

    fig,ax=plt.subplots(figsize=(5,7))
    ax.add_patch(Rectangle((0,-500),30,1000,facecolor='lightgray',edgecolor='black'))
    for r0,z0,r1,z1 in setup.coil_boxes:
        for sign in (-1,1):
            bottom=1000*(z0 if sign>0 else -z1)
            ax.add_patch(Rectangle((r0*1000,bottom),(r1-r0)*1000,(z1-z0)*1000,
                facecolor='#bb7744',edgecolor='black'))
            ax.add_patch(Rectangle(((r0+p.turn_wall_m)*1000,bottom+p.turn_wall_m*1000),
                (r1-r0-2*p.turn_wall_m)*1000,(z1-z0-2*p.turn_wall_m)*1000,
                facecolor='white',edgecolor='black'))
    ax.set(xlim=(-2,80),ylim=(-520,520),xlabel='r [mm]',ylabel='z [mm]',
        title='Fig. 1 — TEAM36 geometry (full mirrored cross section)')
    save(fig,'fig01_geometry')

    fig,axes=plt.subplots(2,2,figsize=(10,7))
    shown=cp_t<=1200
    axes[0,0].plot(cp_t[shown],cp[shown],'.-')
    axes[0,0].set(ylabel='cp [J/(kg K)]',xlabel='T [°C]',xlim=(0,1200))
    shown=k_t<=1200
    axes[0,1].plot(k_t[shown],k[shown],'.-')
    axes[0,1].set(ylabel='k [W/(m K)]',xlabel='T [°C]',xlim=(0,1200))
    axes[1,0].plot(sigma_t,sigma/1e6,'.-')
    axes[1,0].set(ylabel='σ [MS/m]',xlabel='T [°C]',xlim=(0,1200),
        title='Digitized Fig. 2(c), approximate' if p.property_source=='paper' else 'Original table (700 °C entry preserved)')
    h,raw_b,runtime_b=material_bh_table()
    axes[1,1].plot(h,raw_b,'o-',ms=3,label='Table 2: μ0 μ20 H')
    actual_model=setup.em.materials['billet_core'].constitutive_model
    if paper:
        runtime_b=actual_model.forward_b(h,293.15)
    axes[1,1].plot(h,runtime_b,'--',label=f'{run_label} at 20 °C')
    axes[1,1].set(xlabel='H [A/m]',ylabel='B [T]',xlim=(0,600000))
    axes[1,1].legend(fontsize=8,loc='upper left')
    inset=axes[1,1].inset_axes([.5,.12,.46,.42])
    inset.plot(h,raw_b,'o-',ms=2)
    inset.plot(h,runtime_b,'--')
    inset.set(xlim=(0,40000),ylim=(0,2.5))
    inset.tick_params(labelsize=7)
    fig.suptitle(f'Fig. 2 — Transport: {p.property_source}; magnetic law: {p.material_model}')
    save(fig,'fig02_materials')

    hs=np.linspace(0,8000,90); ts=np.linspace(20,850,100)
    mu20=reference_mu20(hs)
    hh,tt=np.meshgrid(hs,ts)
    fig=plt.figure(figsize=(12,5))
    for i,c in enumerate((20.,100.)):
        ax=fig.add_subplot(1,2,i+1,projection='3d')
        model=(Team36PaperModelA(C=c,temperature_unit='C') if paper
               else Team36TemperatureMagneticModel(TEAM36_H_TABLE,TEAM36_MU20_TABLE,C=c))
        values=model.relative_permeability(hh,tt) if paper else 1+model.f_temperature(ts)[:,None]*mu20
        ax.plot_surface(hh,tt,values,cmap='viridis',rasterized=True)
        ax.set(xlabel='H [A/m]',ylabel='T [°C]',zlabel='μr',title=f'Model A, C={c:g} °C')
    fig.suptitle(f'Fig. 3 — Model A illustrations (coupled run: {run_label})')
    save(fig,'fig03_model_a')

    fig=plt.figure(figsize=(12,5)); ts_b=np.linspace(20,p.curie_c,100)
    hh,tb=np.meshgrid(hs,ts_b)
    for i,alpha in enumerate((6,16)):
        ax=fig.add_subplot(1,2,i+1,projection='3d')
        values=(Team36PaperModelB(alpha=alpha,temperature_unit='C').relative_permeability(hh,tb)
                if paper else 1+(mu20-1)[None,:]*(1-(tb/p.curie_c)**alpha))
        ax.plot_surface(hh,tb,values,cmap='viridis',rasterized=True)
        ax.set(xlabel='H [A/m]',ylabel='T [°C]',zlabel='μr',title=f'Model B, α={alpha} (illustration only)')
    fig.suptitle(f'Fig. 4 — Model B law illustrations (coupled run: {run_label})')
    save(fig,'fig04_model_b_reference_laws')

    mesh=setup.em.skmesh
    fig,axes=plt.subplots(1,3,figsize=(12,6))
    for ax in axes:
        draw_mesh(ax)
        ax.set(xlabel='r [mm]',ylabel='z [mm]')
    axes[0].set(title='EM domain',xlim=(0,p.air_radius_m*1000),ylim=(0,p.air_height_m*1000))
    axes[1].set(title='Billet mesh',xlim=(0,30),ylim=(0,500))
    axes[2].set(title='Billet end/skin detail',xlim=(27.5,30.5),ylim=(495,500.5))
    fig.suptitle(f'Fig. 5 — Conforming {p.mesh_cell_type} mesh, order {p.order}')
    save(fig,'fig05_em_mesh')

    times=np.array([float(row['time_s']) for row in result.diagnostics])
    power=np.array([float(row['power_w']) for row in result.diagnostics])
    fig,axes=plt.subplots(1,2,figsize=(11,4.5))
    axes[0].plot(times,power/1000,label=run_label)
    axes[0].set(xlabel='t [s]',ylabel='Full billet induced power [kW]')
    for key,label in (('center_c','r=0, z=0'),('surface_c','r=30 mm, z=0')):
        axes[1].plot(times,[float(row[key]) for row in result.diagnostics],label=label)
    axes[1].axhline(p.curie_c,color='gray',ls=':',label='Curie temperature')
    axes[1].set(xlabel='t [s]',ylabel='T [°C]')
    for ax in axes:
        ax.legend(); ax.set_xlim(0,result.times[-1])
    fig.suptitle(f'Fig. 6 — Coupled heating; {p.property_source} transport data')
    save(fig,'fig06_power_temperature')

    path=result.output_directory/'profile_062.5s.csv'
    if path.exists():
        profile=np.genfromtxt(path,delimiter=',',names=True)
        fig,axes=plt.subplots(1,2,figsize=(11,4.5))
        axes[0].plot(profile['radius_m']*1000,profile['mu_r'])
        axes[0].set(ylabel='μr')
        axes[1].plot(profile['radius_m']*1000,profile['temperature_c'])
        axes[1].axhline(p.curie_c,color='gray',ls=':')
        axes[1].set(ylabel='T [°C]')
        for ax in axes:
            ax.set(xlabel='r [mm]',xlim=(0,30))
        fig.suptitle('Fig. 7 — Midplane profiles at exactly 62.5 s')
        save(fig,'fig07_profiles_62_5s')

    fig,ax=plt.subplots(figsize=(9,5))
    draw_mesh(ax)
    ax.axvline(1000*(p.radius_m-p.skin_width_m),ls='--',color='tab:red',label='0.5 mm skin layer')
    ax.set(xlim=(27,30.05),ylim=(0,20),xlabel='r [mm]',ylabel='z [mm]',
        title='Fig. 8 — Fine radial, coarse axial structured skin mesh')
    ax.legend(); save(fig,'fig08_structured_skin')

    fig,ax=plt.subplots(figsize=(8,5))
    for time in (12.5,25.,49.5,62.5):
        path=result.output_directory/f'profile_{time:05.1f}s.csv'
        if path.exists():
            profile=np.genfromtxt(path,delimiter=',',names=True)
            ax.plot(profile['radius_m']*1000,profile['mu_r'],label=f'{time:g} s')
    ax.set(xlim=(0,30),xlabel='r [mm]',ylabel='μr',title='Fig. 9 — Moving Curie front on a fixed radial mesh')
    if ax.lines:
        ax.legend()
    save(fig,'fig09_permeability_history')

    fig,axes=plt.subplots(1,2,figsize=(11,4))
    axes[0].plot(times,[float(row['energy_j'])/1e6 for row in result.diagnostics])
    axes[0].set(xlabel='t [s]',ylabel='Integrated induced energy [MJ]')
    for key in ('em_residual','heat_residual','balance_relative'):
        axes[1].semilogy(times,np.maximum([float(row[key]) for row in result.diagnostics],1e-16),label=key)
    axes[1].set(xlabel='t [s]',ylabel='Relative error'); axes[1].legend()
    save(fig,'energy_residuals')
    (destination/'manifest.json').write_text(json.dumps(files,indent=2),encoding='utf-8')
    from .team36_assessment import assess_run
    assess_run(result)
    return files


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory')
    create_plots(load_result(parser.parse_args().directory))
