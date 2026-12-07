"""Exact native Q1/Q2 value sampling on convex straight-sided quads.

Nearest centers only propose candidate cells. Containment is checked against
every edge; there is no nearest-value fallback or geometric extrapolation.
"""
import numpy as np
from scipy.sparse import coo_matrix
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
        points=np.asarray(points,dtype=float)
        result=np.full(points.shape[1],-1,dtype=int)
        n=self.basis.mesh.nelements
        for count in (min(16,n),min(64,n)):
            missing=np.flatnonzero(result<0)
            if not len(missing):break
            candidates=np.asarray(self.tree.query(points[:,missing].T,k=count)[1]).reshape(len(missing),count)
            delta=points[:,None,missing,None]-self.p[:,:,candidates]
            edges=self.edge[:,:,candidates]
            signed=(edges[0]*delta[1]-edges[1]*delta[0])*self.sign[candidates][None]
            margin=self.tolerance*np.linalg.norm(edges,axis=0)
            inside=np.all(signed>=-margin,axis=0)
            found=inside.any(axis=1)
            result[missing[found]]=candidates[np.flatnonzero(found),inside[found].argmax(axis=1)]
        # Highly anisotropic cells can have distant centers; bounding boxes
        # provide an exact, geometry-checked fallback for those few samples.
        for i in np.flatnonzero(result<0):
            point=points[:,i]
            candidates=np.flatnonzero(np.all(point[:,None]>=self.lo-self.tolerance,axis=0)&
                                      np.all(point[:,None]<=self.hi+self.tolerance,axis=0))
            inside=self._contains(point,candidates)
            if not np.any(inside):raise ValueError('Quad sample lies outside the source mesh.')
            result[i]=int(candidates[np.flatnonzero(inside)[0]])
        return result

    def operators(self,points,*,cells=None,gradients=True):
        """Native value/physical-gradient maps, including one-sided traces.

        An explicitly supplied cell chooses a side of an interface. The
        bilinear geometry is inverted, rather than approximated by a triangle.
        """
        points=np.asarray(points,dtype=float)
        if points.ndim!=2 or points.shape[0]!=2 or not np.all(np.isfinite(points)):
            raise ValueError('Require finite (2,n) sample points.')
        cells=self.locate(points) if cells is None else np.asarray(cells,dtype=int)
        if cells.shape!=(points.shape[1],) or np.any(cells<0) or np.any(cells>=self.basis.mesh.nelements):
            raise ValueError('Require one valid native cell per sample.')
        p=self.p[:,:,cells]
        a=p[:,0];b=p[:,1]-a;c=p[:,3]-a;d=p[:,2]-p[:,1]-p[:,3]+a
        uv=np.full(points.shape,.5)
        for _ in range(24):
            u,v=uv
            error=a+b*u+c*v+d*u*v-points
            if np.max(abs(error),initial=0)<=self.tolerance:break
            du=b+d*v;dv=c+d*u
            det=du[0]*dv[1]-du[1]*dv[0]
            uv-=np.array([(error[0]*dv[1]-error[1]*dv[0])/det,
                          (du[0]*error[1]-du[1]*error[0])/det])
        else:raise RuntimeError('Physical quad inverse did not converge.')
        if np.any(uv < -1e-8) or np.any(uv > 1+1e-8):
            raise ValueError('Sample lies outside its selected quad.')
        du=b+d*uv[1];dv=c+d*uv[0]
        det=du[0]*dv[1]-du[1]*dv[0]
        shapes=[self.basis.elem.lbasis(uv,j) for j in range(self.basis.Nbfun)]
        data=[np.array([value for value,derivative in shapes])]
        if gradients:
            data.extend([np.array([(dv[1]*derivative[0]-du[1]*derivative[1])/det
                                   for value,derivative in shapes]),
                         np.array([(-dv[0]*derivative[0]+du[0]*derivative[1])/det
                                   for value,derivative in shapes])])
        n=points.shape[1]
        rows=np.tile(np.arange(n),self.basis.Nbfun)
        cols=self.basis.element_dofs[:,cells].ravel()
        return tuple(coo_matrix((v.ravel(),(rows,cols)),shape=(n,self.basis.N)).tocsr() for v in data)

    def matrix(self,points):return self.operators(points,gradients=False)[0]
    def sample(self,field,points):return self(field,points)
    def cell_indices(self,points):return self.locate(points)

    @property
    def z(self):
        """Axial rows on the outer surface of a rectangular body."""
        mesh=self.basis.mesh
        return np.unique(mesh.p[1,abs(mesh.p[0]-mesh.p[0].max())<self.tolerance])

    def trace(self,z):
        """Cells and radial intervals on the upper side of a horizontal cut."""
        probe=np.clip(z+4*self.tolerance,self.lo[1].min()+4*self.tolerance,
                      self.hi[1].max()-4*self.tolerance)
        cells=np.flatnonzero((self.lo[1]<=probe)&(self.hi[1]>probe))
        p=self.p[:,:,cells];q=np.roll(p,-1,axis=1)
        dz=q[1]-p[1]
        fraction=np.divide(z-p[1],dz,out=np.full_like(dz,np.nan),where=dz!=0)
        crossing=(fraction>=-1e-12)&(fraction<=1+1e-12)
        x=p[0]+fraction*(q[0]-p[0])
        left=np.min(np.where(crossing,x,np.inf),axis=0)
        right=np.max(np.where(crossing,x,-np.inf),axis=0)
        keep=right-left>self.tolerance
        cells,left,right=cells[keep],left[keep],right[keep]
        order=np.argsort(left)
        return cells[order],left[order],right[order]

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
