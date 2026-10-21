"""Independent frozen-state mesh and short-time sensitivity studies for WP7.

These are separate diagnostic problems. The requested 70 s run has one fixed
mesh and never remeshes or transfers accepted transient history.
"""

from dataclasses import replace
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from skfem import Basis

from ..post.losses import JouleLossEvaluator
from ..solvers.recycling import RecycledLUSolver
from .team36_model import Team36Parameters,build_team36,BILLET_NAMES
from .team36_run import solve_magnetic_state,run_team36,_write_json,_fingerprint


def interpolate_chunks(basis,field,points,*,chunk_size=64):
    """Native triangular FE values using bounded, explicit geometric point location.

    TriFinder selects original cell IDs; scikit-fem evaluates its own shape
    functions. This avoids the native finder's point-by-candidate Cartesian
    workspace and strict barycentric epsilon on long thin boundary triangles.
    """
    from matplotlib.tri import Triangulation
    points=np.asarray(points,dtype=float)
    if (points.ndim!=2 or points.shape[0]!=2 or not np.all(np.isfinite(points))
            or int(chunk_size)!=chunk_size or chunk_size<1):
        raise ValueError('Require finite (2,n) points and positive integral chunk_size.')
    field=np.asarray(field)
    if basis.mesh.t.shape[0] not in (3,4) or field.shape!=(basis.N,) or not np.all(np.isfinite(field)):
        raise ValueError('Require a finite scalar field on a triangle/quad mesh.')
    lo,hi=basis.mesh.p.min(axis=1),basis.mesh.p.max(axis=1)
    scale=max(float(np.max(abs(basis.mesh.p))),float(np.max(hi-lo)))
    tolerance=64*np.finfo(float).eps*scale
    if np.any(points<lo[:,None]-tolerance) or np.any(points>hi[:,None]+tolerance):
        raise ValueError('Diagnostic probe lies outside the source mesh bounds.')
    # Only remove floating-point roundoff outside the enclosing bounds. This
    # never extends a material law or projects a genuinely exterior point.
    points=np.minimum(np.maximum(points,lo[:,None]),hi[:,None])
    triangles=basis.mesh.t if basis.mesh.t.shape[0]==3 else basis.mesh.to_meshtri().t
    triangulation=Triangulation(*basis.mesh.p,triangles=triangles.T.copy())
    finder=triangulation.get_trifinder()
    values=np.empty(points.shape[1],dtype=field.dtype)
    for first in range(0,points.shape[1],int(chunk_size)):
        last=min(first+int(chunk_size),points.shape[1])
        local_points=points[:,first:last]
        cells=np.asarray(finder(*local_points),dtype=int)
        if np.any(cells<0):
            raise ValueError('Diagnostic probe lies outside the source triangulation.')
        if basis.mesh.t.shape[0]==4:
            cells=cells%basis.mesh.nelements
        reference=basis.mapping.invF(local_points[:,:,None],tind=cells)
        values[first:last]=0
        for k in range(basis.Nbfun):
            shape=np.asarray(basis.elem.gbasis(basis.mapping,reference,k,tind=cells)[0])[:,0]
            values[first:last]+=shape*field[basis.element_dofs[k,cells]]
    return values


def mesh_variants(p):
    return {
        'coarse':replace(p,core_dr_m=2*p.core_dr_m,skin_dr_m=2*p.skin_dr_m,
            bulk_dz_m=2*p.bulk_dz_m,copper_size_m=2*p.copper_size_m,air_size_m=2*p.air_size_m),
        'fine_radial':replace(p,core_dr_m=p.core_dr_m/2,skin_dr_m=p.skin_dr_m/2),
        'fine_axial':replace(p,bulk_dz_m=p.bulk_dz_m/2),
        'fine_air_coil':replace(p,copper_size_m=p.copper_size_m/2,air_size_m=p.air_size_m/2),
    }


def mesh_study(reference_directory,output_directory,*,state_time=0.,cases=None):
    reference_directory,output_directory=Path(reference_directory),Path(output_directory)
    metadata=json.loads((reference_directory/'metadata.json').read_text(encoding='utf-8'))
    p=Team36Parameters(**metadata['parameters'])
    reference=build_team36(p,output_directory=output_directory/'reference_mesh')
    if _fingerprint(reference)!=metadata['mesh_sha256']:
        raise ValueError('Reference mesh changed.')
    with np.load(reference_directory/f'fields_{state_time:05.1f}s.npz') as saved:
        old_field,old_temperature=saved['field'],saved['temperature']
    old_basis=Basis(reference.em.skmesh,reference.em.elemtype)
    old_heat_basis=Basis(reference.heat.skmesh,reference.heat.elemtype)
    configurations=mesh_variants(p)
    rows=[]
    for name,parameters in configurations.items():
        if cases is not None and name not in cases:
            continue
        started=perf_counter()
        setup=build_team36(parameters,output_directory=output_directory/name)
        basis=Basis(setup.em.skmesh,setup.em.elemtype)
        # Native FE interpolation only initializes this independent frozen solve.
        seed=interpolate_chunks(old_basis,old_field,basis.doflocs)
        heat_basis=Basis(setup.heat.skmesh,setup.heat.elemtype)
        temperature=interpolate_chunks(old_heat_basis,old_temperature,heat_basis.doflocs)
        linear=RecycledLUSolver()
        field,report=solve_magnetic_state(setup,temperature,seed,linear_solver=linear)
        power=2*JouleLossEvaluator(setup.em,materials=BILLET_NAMES).evaluate(field,convention='rms').total
        rows.append(dict(case=name,time_s=state_time,mesh=setup.mesh_report,power_w=power,residual=report['residual'],
                         iterations=report['iterations'],seconds=perf_counter()-started))
        _write_json(output_directory/'mesh_study.json',rows)
        print(name,power,report,flush=True)
    return rows


def time_study(output_directory):
    output_directory=Path(output_directory)
    p=replace(Team36Parameters(),core_dr_m=.002,skin_dr_m=.0001,bulk_dz_m=.025,
        end_dz_m=.0005,copper_size_m=.006,air_size_m=.03,em_precision=1e-8,heat_precision=1e-10)
    rows=[]
    for dt in (.2,.1,.05,.025):
        times=np.arange(round(.4/dt)+1)*dt
        result=run_team36(p,times=times,output_directory=output_directory/f'dt_{dt:g}',verbose=False,
                          profile_points=11)
        row=dict(dt_s=dt,center_c=result.diagnostics[-1]['center_c'],
                 surface_c=result.diagnostics[-1]['surface_c'],energy_j=result.diagnostics[-1]['energy_j'],
                 balance_relative=max(item['balance_relative'] for item in result.diagnostics))
        rows.append(row)
        _write_json(output_directory/'time_study.json',rows)
        print(row,flush=True)
    return rows


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference',default='results/wp7-team36-70s')
    parser.add_argument('--output',default='results/wp7-sensitivity')
    parser.add_argument('--mode',choices=('mesh','time'),required=True)
    parser.add_argument('--state',type=float,default=0.)
    parser.add_argument('--cases',nargs='+',choices=tuple(mesh_variants(Team36Parameters())))
    args=parser.parse_args()
    if args.mode=='mesh':
        mesh_study(args.reference,Path(args.output)/f'mesh_{args.state:g}s',state_time=args.state,cases=args.cases)
    else:
        time_study(Path(args.output)/'time')
