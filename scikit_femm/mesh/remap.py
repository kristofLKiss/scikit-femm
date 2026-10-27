"""Conservative enthalpy remapping between coincident rectangular Q1/Q2 grids.

This is a volume remap of a stationary body, not a mortar interface or ALE
equation. Source integration uses the tensor overlay, never nearest neighbors.
"""
from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from skfem import Basis, BilinearForm, LinearForm, asm

from ..post.scalar import volume_weights


def merged_axis(values, tolerance):
    values=np.sort(np.asarray(values,dtype=float))
    return values[np.r_[True,np.diff(values)>tolerance]]


class RectangularGrid:
    """Native scalar shape maps on a complete Cartesian rectangular grid."""

    def __init__(self,basis):
        mesh=basis.mesh
        if mesh.t.shape[0]!=4 or basis.tind is not None:
            raise ValueError('Remapping requires a complete scalar rectangular quad basis.')
        self.basis=basis
        self.tolerance=256*np.finfo(float).eps*max(float(np.ptp(mesh.p,axis=1).max()),float(abs(mesh.p).max()))
        self.axes=[merged_axis(mesh.p[a],self.tolerance) for a in (0,1)]
        nx,ny=[len(v)-1 for v in self.axes]
        if nx*ny!=mesh.nelements:
            raise ValueError('Mesh must form a complete Cartesian tensor grid.')
        corners=mesh.p[:,mesh.t]
        lo,hi=corners.min(axis=1),corners.max(axis=1)
        # Check actual affine rectangles and a unique cell at every tensor slot.
        if (np.any(hi<=lo) or np.any(np.minimum(abs(corners-lo[:,None]),abs(corners-hi[:,None]))>self.tolerance)
                or np.any(abs(corners[:,0]+corners[:,2]-corners[:,1]-corners[:,3])>self.tolerance)):
            raise ValueError('Remapping requires axis-aligned affine rectangles.')
        center=(lo+hi)/2
        ix=np.searchsorted(self.axes[0],center[0])-1
        iy=np.searchsorted(self.axes[1],center[1])-1
        slots=ix+nx*iy
        if len(np.unique(slots))!=mesh.nelements:
            raise ValueError('Tensor grid contains overlaps or missing rectangles.')
        self.cells=np.empty(nx*ny,dtype=int)
        self.cells[slots]=np.arange(mesh.nelements)
        expected_lo=np.array([self.axes[0][ix],self.axes[1][iy]])
        expected_hi=np.array([self.axes[0][ix+1],self.axes[1][iy+1]])
        if np.any(abs(lo-expected_lo)>self.tolerance) or np.any(abs(hi-expected_hi)>self.tolerance):
            raise ValueError('Tensor grid contains spanning or incomplete cells.')

    def operators(self,points,*,cells=None,gradients=True):
        """Value and exact physical derivatives, optionally from a chosen side."""
        points=np.asarray(points,dtype=float)
        lo=np.array([v[0] for v in self.axes])[:,None]
        hi=np.array([v[-1] for v in self.axes])[:,None]
        if (points.ndim!=2 or points.shape[0]!=2 or not np.all(np.isfinite(points))
                or np.any(points<lo-self.tolerance) or np.any(points>hi+self.tolerance)):
            raise ValueError('Remap sample lies outside the source body.')
        points=np.clip(points,lo,hi)
        ix=np.clip(np.searchsorted(self.axes[0],points[0],side='right')-1,0,len(self.axes[0])-2)
        iy=np.clip(np.searchsorted(self.axes[1],points[1],side='right')-1,0,len(self.axes[1])-2)
        cells=self.cells[ix+(len(self.axes[0])-1)*iy] if cells is None else np.asarray(cells,dtype=int)
        if cells.shape!=(points.shape[1],) or np.any(cells<0) or np.any(cells>=self.basis.mesh.nelements):
            raise ValueError('One valid cell per sample is required.')
        corners=self.basis.mesh.p[:,self.basis.mesh.t[:,cells]]
        if np.any(points<corners.min(axis=1)-self.tolerance) or np.any(points>corners.max(axis=1)+self.tolerance):
            raise ValueError('Sample does not belong to the selected rectangle.')
        v,w=corners[:,1]-corners[:,0],corners[:,3]-corners[:,0]
        delta=points-corners[:,0]
        det=v[0]*w[1]-v[1]*w[0]
        reference=np.array([(delta[0]*w[1]-delta[1]*w[0])/det,
                            (v[0]*delta[1]-v[1]*delta[0])/det])
        shapes=[self.basis.elem.lbasis(reference,k) for k in range(self.basis.Nbfun)]
        n=points.shape[1]
        rows=np.tile(np.arange(n),self.basis.Nbfun)
        cols=self.basis.element_dofs[:,cells].ravel()
        data=[np.array([value for value,d in shapes])]
        if gradients:
            data.extend([np.array([(w[1]*d[0]-v[1]*d[1])/det for value,d in shapes]),
                         np.array([(-w[0]*d[0]+v[0]*d[1])/det for value,d in shapes])])
        return tuple(coo_matrix((values.ravel(),(rows,cols)),shape=(n,self.basis.N)).tocsr() for values in data)

    def matrix(self,points):
        return self.operators(points,gradients=False)[0]

    def sample(self,field,points):
        field=np.asarray(field)
        if field.shape!=(self.basis.N,) or not np.all(np.isfinite(field)):
            raise ValueError('Require finite native FE coefficients.')
        return self.matrix(points)@field

    def bounds(self,field):
        """Conservative cellwise Bernstein bounds for scalar Q1/Q2 values."""
        field=np.asarray(field,dtype=float)
        if field.shape!=(self.basis.N,) or not np.all(np.isfinite(field)):
            raise ValueError('Require finite native scalar coefficients.')
        if self.basis.Nbfun not in (4,9):
            raise ValueError('Bernstein bounds require Q1 or tensor Q2 elements.')
        x,y=np.meshgrid([0.,.5,1.],[0.,.5,1.],indexing='ij')
        reference=np.array([x.ravel(),y.ravel()])
        shapes=np.array([self.basis.elem.lbasis(reference,k)[0] for k in range(self.basis.Nbfun)])
        samples=(shapes.T@field[self.basis.element_dofs]).reshape(3,3,-1)
        samples[1,:,:]=2*samples[1,:,:]-.5*(samples[0,:,:]+samples[2,:,:])
        samples[:,1,:]=2*samples[:,1,:]-.5*(samples[:,0,:]+samples[:,2,:])
        return samples.min(axis=(0,1)),samples.max(axis=(0,1))


@dataclass
class RemapResult:
    temperature: np.ndarray
    report: dict


def project_enthalpy(source_basis,target_basis,temperature,*,enthalpy,capacity,
                     geomtype='axi',density=1.,depth=1.,bounds=None,rtol=1e-10,
                     max_iter=20,gauss_points=8):
    """Solve integral phi*(h(Tnew)-h(Told)) dV=0 with a consistent cp tangent.

    h and cp use the same temperature unit as coefficients. Density is constant
    and cancels from the solve, but is included in reported energies. The source
    and destination describe exactly the same rectangular stationary body.
    Quadrature/overlay disagreement is reported independently of solve residual.
    """
    try:
        old,new=RectangularGrid(source_basis),RectangularGrid(target_basis)
        rectangular=True
    except ValueError:
        from .layered import LayeredQuadGrid
        old,new=LayeredQuadGrid(source_basis),LayeredQuadGrid(target_basis)
        rectangular=False
    if (not np.isfinite(density) or density<=0 or not 0<rtol<1 or max_iter<1
            or gauss_points<3 or int(gauss_points)!=gauss_points):
        raise ValueError('Invalid enthalpy remap controls.')
    old_bounds=old.axes if rectangular else [old.radius_bounds,old.z]
    new_bounds=new.axes if rectangular else [new.radius_bounds,new.z]
    for a,b in zip(old_bounds,new_bounds):
        a,b=np.asarray(a),np.asarray(b)
        if not np.allclose(a[[0,-1]],b[[0,-1]],rtol=0,atol=max(old.tolerance,new.tolerance)):
            raise ValueError('Source and destination must cover the same body.')
    temperature=np.asarray(temperature,dtype=float)
    seed=old.sample(temperature,target_basis.doflocs)
    def checked(values):
        if not np.all(np.isfinite(values)) or (bounds is not None and
                (np.min(values)<bounds[0] or np.max(values)>bounds[1])):
            raise ValueError('Transferred temperature is outside material support.')
        return values
    checked(seed)
    rhs=np.zeros(target_basis.N)
    def accumulate(points,weights,source_cells=None,target_cells=None):
        nonlocal rhs
        if geomtype=='axi': weights*=2*np.pi*points[0]
        elif geomtype=='planar':
            if not np.isfinite(depth) or depth<=0: raise ValueError('Positive planar depth required.')
            weights*=depth
        else: raise ValueError('geomtype must be planar or axi.')
        src=old.matrix(points) if source_cells is None else old.operators(points,cells=source_cells,gradients=False)[0]
        dst=new.matrix(points) if target_cells is None else new.operators(points,cells=target_cells,gradients=False)[0]
        values=checked(src@temperature)
        rhs+=dst.T@(weights*enthalpy(values))
    if rectangular:
        # Exact Cartesian overlay; bounded temporary workspace.
        axes=[merged_axis(np.r_[a,b],max(old.tolerance,new.tolerance)) for a,b in zip(old.axes,new.axes)]
        xx,yy=np.meshgrid(axes[0][:-1],axes[1][:-1]);dx,dy=np.meshgrid(np.diff(axes[0]),np.diff(axes[1]))
        starts=np.array([xx.ravel(),yy.ravel()]);widths=np.array([dx.ravel(),dy.ravel()])
        q,w=np.polynomial.legendre.leggauss(gauss_points)
        qx,qy=np.meshgrid((q+1)/2,(q+1)/2)
        quad=np.array([qx.ravel(),qy.ravel()]);qw=np.outer(w,w).ravel()/4
        for first in range(0,starts.shape[1],128):
            origin=starts[:,first:first+128];size=widths[:,first:first+128]
            points=(origin[:,:,None]+size[:,:,None]*quad[:,None,:]).reshape(2,-1)
            accumulate(points,(np.prod(size,axis=0)[:,None]*qw).ravel())
    else:
        from .layered import overlay_quadrature
        batches=[]
        def flush():
            source,target,points,weights=zip(*batches)
            accumulate(np.concatenate(points,axis=1),np.concatenate(weights),
                np.concatenate([np.full(p.shape[1],s,dtype=int) for s,p in zip(source,points)]),
                np.concatenate([np.full(p.shape[1],s,dtype=int) for s,p in zip(target,points)]))
        for item in overlay_quadrature(old,new,gauss_points):
            batches.append(item)
            if len(batches)==64:flush();batches=[]
        if batches:flush()
    basis=Basis(target_basis.mesh,target_basis.elem,intorder=2*gauss_points-2)
    weights=volume_weights(basis,geomtype,depth)
    metric=weights/basis.dx
    @LinearForm
    def load(v,w): return v*w.enthalpy*w.metric
    @BilinearForm
    def tangent(u,v,w): return u*v*w.capacity*w.metric
    norm=max(float(np.linalg.norm(rhs)),np.finfo(float).tiny)
    def residual(t):
        tq=checked(np.asarray(basis.interpolate(t)))
        h=np.asarray(enthalpy(tq))
        result=asm(load,basis,enthalpy=h,metric=metric)-rhs
        return result,tq,h
    current=seed.copy()
    for iteration in range(max_iter+1):
        error,tq,h=residual(current)
        scaled=float(np.linalg.norm(error)/norm)
        if scaled<=rtol: break
        if iteration==max_iter: raise RuntimeError('Enthalpy remap did not converge.')
        cp=np.asarray(capacity(tq))
        if np.any(cp<=0) or not np.all(np.isfinite(cp)):
            raise ValueError('Positive finite heat capacity required for conservative remap.')
        matrix=asm(tangent,basis,capacity=cp,metric=metric)
        delta=spsolve(matrix,-error)
        accepted=False
        for backtrack in range(24):
            trial=current+2.**(-backtrack)*delta
            try:
                checked(trial)
                trial_error,_,_=residual(trial)
            except ValueError: continue
            if np.linalg.norm(trial_error)<np.linalg.norm(error):
                current=trial; accepted=True; break
        if not accepted: raise RuntimeError('Enthalpy remap line search failed; retain old mesh.')
    native=Basis(source_basis.mesh,source_basis.elem,intorder=2*gauss_points-2)
    old_native=float(np.sum(volume_weights(native,geomtype,depth)*enthalpy(checked(np.asarray(native.interpolate(temperature))))))
    source_energy=float(np.sum(rhs))*density
    target_energy=float(np.sum(weights*h))*density
    scale=max(abs(source_energy),np.finfo(float).tiny)
    return RemapResult(current,dict(iterations=iteration,residual=scaled,
        source_overlay_j=source_energy,source_native_j=old_native*density,target_j=target_energy,
        energy_relative=abs(target_energy-source_energy)/scale,
        quadrature_relative=abs(old_native*density-source_energy)/scale,
        native_energy_relative=abs(target_energy-old_native*density)/max(abs(old_native*density),np.finfo(float).tiny),
        max_nodal_correction_k=float(np.max(abs(current-seed))),gauss_points=gauss_points,
        overlay='tensor' if rectangular else 'convex polygon'))
