"""Exact native Q1/Q2 value sampling on convex straight-sided quads.

Nearest centers only propose candidate cells. Containment is checked against
every edge; there is no nearest-value fallback or geometric extrapolation.
"""
import numpy as np
from scipy.spatial import cKDTree


class NativeQuadSampler:
    def __init__(self,basis):
        if basis.mesh.t.shape[0]!=4 or basis.Nbfun not in (4,9) or basis.tind is not None:
            raise ValueError('Require a complete scalar Q1/Q2 quad basis.')
        self.basis=basis
        self.p=basis.mesh.p[:,basis.mesh.t]
        self.edge=np.roll(self.p,-1,axis=1)-self.p
        self.scale=max(float(np.max(abs(self.p))),float(np.ptp(basis.mesh.p,axis=1).max()))
        self.tolerance=256*np.finfo(float).eps*self.scale
        cross=self.edge[0]*np.roll(self.edge[1],-1,axis=0)-self.edge[1]*np.roll(self.edge[0],-1,axis=0)
        self.sign=np.sign(cross[0])
        if np.any(self.sign[None,:]*cross<=0):raise ValueError('Require nondegenerate convex quads.')
        self.tree=cKDTree(self.p.mean(axis=1).T)
        self.lo=self.p.min(axis=1);self.hi=self.p.max(axis=1)

    def _contains(self,point,cells):
        delta=point[:,None,None]-self.p[:,:,cells]
        signed=(self.edge[0,:,cells].T*delta[1]-self.edge[1,:,cells].T*delta[0])*self.sign[cells]
        margin=self.tolerance*np.linalg.norm(self.edge[:,:,cells],axis=0)
        return np.all(signed>=-margin,axis=0)

    def locate(self,points):
        result=[];n=self.basis.mesh.nelements
        for point in np.asarray(points).T:
            found=None
            for k in (min(16,n),min(64,n)):
                candidates=np.atleast_1d(self.tree.query(point,k=k)[1]).astype(int)
                inside=self._contains(point,candidates)
                if np.any(inside):found=int(candidates[np.flatnonzero(inside)[0]]);break
            if found is None:
                candidates=np.flatnonzero(np.all(point[:,None]>=self.lo-self.tolerance,axis=0)&
                                          np.all(point[:,None]<=self.hi+self.tolerance,axis=0))
                inside=self._contains(point,candidates)
                if not np.any(inside):raise ValueError('Quad sample lies outside the source mesh.')
                found=int(candidates[np.flatnonzero(inside)[0]])
            result.append(found)
        return np.array(result,dtype=int)

    def __call__(self,field,points,*,chunk_size=128):
        field=np.asarray(field);points=np.asarray(points,dtype=float)
        if (field.shape!=(self.basis.N,) or points.ndim!=2 or points.shape[0]!=2
                or not np.all(np.isfinite(field)) or not np.all(np.isfinite(points))):
            raise ValueError('Require finite native coefficients and (2,n) sample points.')
        output=np.empty(points.shape[1],dtype=field.dtype)
        for start in range(0,points.shape[1],chunk_size):
            ids=slice(start,min(start+chunk_size,points.shape[1]));x=points[:,ids]
            cells=self.locate(x);p=self.p[:,:,cells]
            a=p[:,0];b=p[:,1]-a;c=p[:,3]-a;d=p[:,2]-p[:,1]-p[:,3]+a
            uv=np.full(x.shape,.5)
            for iteration in range(24):
                u,v=uv
                error=a+b*u+c*v+d*u*v-x
                if np.max(abs(error),initial=0)<=self.tolerance:break
                du=b+d*v;dv=c+d*u
                det=du[0]*dv[1]-du[1]*dv[0]
                uv-=np.array([(error[0]*dv[1]-error[1]*dv[0])/det,
                              (du[0]*error[1]-du[1]*error[0])/det])
            else:raise RuntimeError('Physical quad inverse did not converge.')
            # Physical stopping error is relative to the SI geometry. Unlike a
            # fixed reference tolerance it remains meaningful on thin cells.
            output[ids]=0
            for j in range(self.basis.Nbfun):
                shape=self.basis.elem.lbasis(uv,j)[0]
                output[ids]+=shape*field[self.basis.element_dofs[j,cells]]
        return output
