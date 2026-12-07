"""Native scalar maps and conservative overlays for layered straight quads.

Radial node positions may change with z. Each cell has horizontal top/bottom
and straight lateral edges; positive widths make its bilinear map invertible.
"""
import numpy as np
from scipy.sparse import coo_matrix


class LayeredQuadGrid:
    def __init__(self,basis):
        from .remap import merged_axis
        self.basis=basis;mesh=basis.mesh
        if mesh.t.shape[0]!=4 or basis.tind is not None or basis.Nbfun not in (4,9):
            raise ValueError('Layered remap requires complete scalar Q1/Q2 quads.')
        self.tolerance=256*np.finfo(float).eps*max(float(np.ptp(mesh.p,axis=1).max()),float(abs(mesh.p).max()))
        self.z=merged_axis(mesh.p[1],self.tolerance)
        p=mesh.p[:,mesh.t]
        zlo,zhi=p[1].min(axis=0),p[1].max(axis=0)
        bottom=abs(p[1]-zlo)<self.tolerance
        top=abs(p[1]-zhi)<self.tolerance
        if np.any(bottom.sum(axis=0)!=2) or np.any(top.sum(axis=0)!=2):
            raise ValueError('Each layered cell must have two horizontal edges.')
        n=mesh.nelements;ar=np.arange(n)
        bl=np.argmin(np.where(bottom,p[0],np.inf),axis=0)
        br=np.argmax(np.where(bottom,p[0],-np.inf),axis=0)
        tl=np.argmin(np.where(top,p[0],np.inf),axis=0)
        tr=np.argmax(np.where(top,p[0],-np.inf),axis=0)
        self.r0=p[0,bl,ar];self.r1=p[0,br,ar]
        self.r2=p[0,tr,ar];self.r3=p[0,tl,ar]
        self.z0,self.z1=zlo,zhi
        if np.any(self.r1<=self.r0) or np.any(self.r2<=self.r3) or np.any(zhi<=zlo):
            raise ValueError('Positive radial widths and axial heights required.')
        # Physical BL/BR/TL expressed in the element's own reference ordering.
        ref=mesh.refdom.p
        self.origin=ref[:,bl];self.u=ref[:,br]-self.origin;self.v=ref[:,tl]-self.origin
        if np.any(np.abs(self.u[0]*self.v[1]-self.u[1]*self.v[0])!=1):
            raise ValueError('Quad vertices must follow native cyclic ordering.')
        iz=np.searchsorted(self.z,(zlo+zhi)/2)-1
        if np.any(abs(zlo-self.z[iz])>self.tolerance) or np.any(abs(zhi-self.z[iz+1])>self.tolerance):
            raise ValueError('All cells must respect the shared axial layers.')
        self.layers=[]
        for k in range(len(self.z)-1):
            cells=np.flatnonzero(iz==k)
            cells=cells[np.argsort(self.r0[cells])]
            if len(cells)==0: raise ValueError('Missing axial layer.')
            if (np.any(abs(self.r1[cells[:-1]]-self.r0[cells[1:]])>self.tolerance)
                    or np.any(abs(self.r2[cells[:-1]]-self.r3[cells[1:]])>self.tolerance)):
                raise ValueError('Layer has a gap or overlapping cells.')
            self.layers.append(cells)
        first=self.layers[0]
        self.radius_bounds=(float(self.r0[first[0]]),float(self.r1[first[-1]]))
        for k,cells in enumerate(self.layers):
            if any(abs(v-w)>self.tolerance for v,w in zip(
                    [self.r0[cells[0]],self.r3[cells[0]],self.r1[cells[-1]],self.r2[cells[-1]]],
                    [*self.radius_bounds[:1],*self.radius_bounds[:1],*self.radius_bounds[1:],*self.radius_bounds[1:]])):
                raise ValueError('Layered grid must cover one rectangular body.')
            if k:
                old=self.layers[k-1]
                if len(old)!=len(cells) or np.any(abs(self.r2[old]-self.r1[cells])>self.tolerance):
                    raise ValueError('Layered grid requires conforming shared row nodes.')

    def cell_indices(self,points):
        points=np.asarray(points,dtype=float)
        if points.ndim!=2 or points.shape[0]!=2 or not np.all(np.isfinite(points)):
            raise ValueError('Require finite (2,n) samples.')
        if (np.any(points[0]<self.radius_bounds[0]-self.tolerance)
                or np.any(points[0]>self.radius_bounds[1]+self.tolerance)
                or np.any(points[1]<self.z[0]-self.tolerance) or np.any(points[1]>self.z[-1]+self.tolerance)):
            raise ValueError('Layered sample outside the stationary body.')
        layers=np.clip(np.searchsorted(self.z,points[1],side='right')-1,0,len(self.z)-2)
        result=np.empty(points.shape[1],dtype=int)
        # Points have different z: search monotonically ordered linear edges.
        for k in np.unique(layers):
            selected=np.flatnonzero(layers==k);cells=self.layers[k]
            alpha=(points[1,selected]-self.z[k])/(self.z[k+1]-self.z[k])
            left=np.zeros(len(selected),dtype=int);right=np.full(len(selected),len(cells)-1,dtype=int)
            while np.any(left<right):
                mid=(left+right)//2
                edge=(1-alpha)*self.r1[cells[mid]]+alpha*self.r2[cells[mid]]
                lower=points[0,selected]>=edge
                left=np.where(lower,np.minimum(mid+1,right),left)
                right=np.where(lower,right,mid)
            result[selected]=cells[left]
        return result

    def trace(self,z):
        """Native cells and radial intervals on a horizontal cut."""
        k=np.clip(np.searchsorted(self.z,z,side='right')-1,0,len(self.layers)-1)
        cells=self.layers[k]
        f=(z-self.z[k])/(self.z[k+1]-self.z[k])
        return cells,(1-f)*self.r0[cells]+f*self.r3[cells],(1-f)*self.r1[cells]+f*self.r2[cells]

    def operators(self,points,*,cells=None,gradients=True):
        points=np.asarray(points,dtype=float)
        cells=self.cell_indices(points) if cells is None else np.asarray(cells,dtype=int)
        if cells.shape!=(points.shape[1],) or np.any(cells<0) or np.any(cells>=self.basis.mesh.nelements):
            raise ValueError('One valid native cell per sample required.')
        dz=self.z1[cells]-self.z0[cells]
        v=(points[1]-self.z0[cells])/dz
        left=(1-v)*self.r0[cells]+v*self.r3[cells]
        width=(1-v)*(self.r1[cells]-self.r0[cells])+v*(self.r2[cells]-self.r3[cells])
        u=(points[0]-left)/width
        if (np.any(u<-self.tolerance/width) or np.any(u>1+self.tolerance/width)
                or np.any(v<-self.tolerance/dz) or np.any(v>1+self.tolerance/dz)):
            raise ValueError('Layered point does not belong to its selected cell.')
        ref=self.origin[:,cells]+self.u[:,cells]*u+self.v[:,cells]*v
        values=[];dr=[];dzz=[]
        slope=self.r3[cells]-self.r0[cells]+u*(self.r2[cells]-self.r3[cells]-self.r1[cells]+self.r0[cells])
        for j in range(self.basis.Nbfun):
            value,d=self.basis.elem.lbasis(ref,j);values.append(value)
            if gradients:
                du=np.sum(d*self.u[:,cells],axis=0);dv=np.sum(d*self.v[:,cells],axis=0)
                dr.append(du/width);dzz.append((dv-slope*du/width)/dz)
        n=points.shape[1];rows=np.tile(np.arange(n),self.basis.Nbfun);cols=self.basis.element_dofs[:,cells].ravel()
        return tuple(coo_matrix((np.asarray(data).ravel(),(rows,cols)),shape=(n,self.basis.N)).tocsr()
                     for data in ([values,dr,dzz] if gradients else [values]))

    def matrix(self,points):return self.operators(points,gradients=False)[0]
    def sample(self,field,points):return self.matrix(points)@np.asarray(field)

    def bounds(self,field):
        ref=np.array(np.meshgrid([0.,.5,1.],[0.,.5,1.],indexing='ij')).reshape(2,-1)
        shapes=np.array([self.basis.elem.lbasis(ref,k)[0] for k in range(self.basis.Nbfun)])
        b=(shapes.T@np.asarray(field)[self.basis.element_dofs]).reshape(3,3,-1)
        b[1]=2*b[1]-.5*(b[0]+b[2]);b[:,1]=2*b[:,1]-.5*(b[:,0]+b[:,2])
        return b.min(axis=(0,1)),b.max(axis=(0,1))


def _clip(subject,clip,tolerance):
    """Intersection of two CCW convex polygons; no geometry modification."""
    result=list(subject)
    for a,b in zip(clip,np.roll(clip,-1,axis=0)):
        if not result:break
        edge=b-a
        def side(p):return edge[0]*(p[1]-a[1])-edge[1]*(p[0]-a[0])
        old=result;result=[];start=old[-1];ds=side(start)
        for end in old:
            de=side(end)
            inside_start=ds>=0;inside_end=de>=0
            if inside_start!=inside_end:
                result.append(start+(end-start)*ds/(ds-de))
            if inside_end:result.append(end)
            start,ds=end,de
        if result:
            result=[v for i,v in enumerate(result) if np.linalg.norm(v-result[i-1])>tolerance]
    return np.asarray(result)


def overlay_quadrature(old,new,gauss_points):
    """Yield native cell IDs, points and area weights of exact polygon overlaps."""
    from .remap import merged_axis
    tolerance=max(old.tolerance,new.tolerance)
    zs=merged_axis(np.r_[old.z,new.z],tolerance)
    q,w=np.polynomial.legendre.leggauss(gauss_points);q=(q+1)/2;w=w/2
    s,t=np.meshgrid(q,q,indexing='ij');weights=np.outer(w,w)*(1-s)
    for za,zb in zip(zs[:-1],zs[1:]):
        ia=np.clip(np.searchsorted(old.z,(za+zb)/2)-1,0,len(old.layers)-1)
        ib=np.clip(np.searchsorted(new.z,(za+zb)/2)-1,0,len(new.layers)-1)
        def polygon(g,c):
            v=(np.array([za,zb])-g.z0[c])/(g.z1[c]-g.z0[c])
            left=(1-v)*g.r0[c]+v*g.r3[c];right=(1-v)*g.r1[c]+v*g.r2[c]
            return np.array([[left[0],za],[right[0],za],[right[1],zb],[left[1],zb]])
        nc=new.layers[ib]
        nb=[polygon(new,c) for c in nc]
        lower=np.array([v[:,0].min() for v in nb]);upper=np.array([v[:,0].max() for v in nb])
        for source in old.layers[ia]:
            p=polygon(old,source)
            for k in np.flatnonzero((lower<p[:,0].max()-tolerance)&(upper>p[:,0].min()+tolerance)):
                poly=_clip(p,nb[k],tolerance)
                if len(poly)<3:continue
                for j in range(1,len(poly)-1):
                    a,b,c=poly[0],poly[j],poly[j+1]
                    determinant=abs((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]))
                    if determinant<=tolerance**2:continue
                    points=a[:,None]+(b-a)[:,None]*s.ravel()+(c-a)[:,None]*((1-s)*t).ravel()
                    yield source,int(nc[k]),points,determinant*weights.ravel()


def rectangular_target_overlay(source,target,gauss_points=4):
    """Convex source quads against a rectangular tensor target.

    Target tensor slots restrict polygon clipping to overlapping bounding
    boxes. Integration still uses exact polygon intersections, including
    the non-horizontal transition edges of an adaptive quad strip.
    """
    from .remap import RectangularGrid
    grid=RectangularGrid(target)
    axes=grid.axes;nx=len(axes[0])-1
    tolerance=grid.tolerance
    q,w=np.polynomial.legendre.leggauss(gauss_points);q=(q+1)/2;w=w/2
    s,t=np.meshgrid(q,q,indexing='ij');weights=np.outer(w,w)*(1-s)
    for cell,poly in enumerate(source.mesh.p[:,source.mesh.t].transpose(2,1,0)):
        area=np.sum(poly[:,0]*np.roll(poly[:,1],-1)-poly[:,1]*np.roll(poly[:,0],-1))
        if area<0:poly=poly[::-1]
        lo,hi=poly.min(axis=0),poly.max(axis=0)
        lower=[max(0,np.searchsorted(a,lo[i]+tolerance,side='right')-1) for i,a in enumerate(axes)]
        upper=[min(len(a)-2,np.searchsorted(a,hi[i]-tolerance,side='left')-1) for i,a in enumerate(axes)]
        for iy in range(lower[1],upper[1]+1):
            for ix in range(lower[0],upper[0]+1):
                x0,x1=axes[0][ix:ix+2];y0,y1=axes[1][iy:iy+2]
                clipped=_clip(poly,np.array([[x0,y0],[x1,y0],[x1,y1],[x0,y1]]),tolerance)
                for j in range(1,len(clipped)-1):
                    a,b,c=clipped[0],clipped[j],clipped[j+1]
                    determinant=abs((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]))
                    if determinant<=tolerance**2:continue
                    points=a[:,None]+(b-a)[:,None]*s.ravel()+(c-a)[:,None]*((1-s)*t).ravel()
                    yield cell,int(grid.cells[ix+nx*iy]),points,determinant*weights.ravel()
