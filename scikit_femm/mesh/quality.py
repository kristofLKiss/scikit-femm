"""Geometry diagnostics; aligned anisotropic cells are reported separately."""
import numpy as np


def mesh_quality(mesh, cells=None):
    if mesh.t.shape[0] not in (3,4):
        raise ValueError('Straight triangle/quad geometry is required.')
    cells=np.arange(mesh.nelements) if cells is None else np.asarray(cells,dtype=int)
    if cells.ndim!=1 or not len(cells) or np.any(cells<0) or np.any(cells>=mesh.nelements):
        raise ValueError('Provide a nonempty valid cell selection.')
    p=mesh.p[:,mesh.t]
    following=np.roll(p,-1,axis=1)-p
    previous=np.roll(p,1,axis=1)-p
    lengths=np.linalg.norm(following,axis=0)
    areas=.5*np.sum(p[0]*np.roll(p[1],-1,axis=0)-p[1]*np.roll(p[0],-1,axis=0),axis=0)
    cross=following[0]*previous[1]-following[1]*previous[0]
    scale=lengths*np.linalg.norm(previous,axis=0)
    if np.any(scale[:,cells]<=0) or np.any(areas[cells]==0):
        raise ValueError('Degenerate mesh cells.')
    signed=np.sign(areas)[None,:]*cross/scale
    if np.any(signed[:,cells]<=0):
        raise ValueError('Folded or nonconvex mesh cells.')
    angles=np.degrees(np.arccos(np.clip(np.sum(following*previous,axis=0)/scale,-1,1)))
    aspect=lengths.max(axis=0)/lengths.min(axis=0)
    membership=np.zeros(mesh.nelements,dtype=bool); membership[cells]=True
    facets=np.flatnonzero(mesh.f2t[1]>=0)
    a,b=mesh.f2t[:,facets]
    keep=membership[a]&membership[b]
    ratio=np.sqrt(np.abs(areas[a[keep]]/areas[b[keep]]))
    ratio=np.maximum(ratio,1/ratio)
    valence=np.bincount(mesh.t[:,cells].ravel(),minlength=mesh.nvertices)
    return dict(cells=len(cells),min_angle_degrees=np.percentile(angles[:,cells].min(axis=0),[0,5,50]).tolist(),
        aspect_ratio=np.percentile(aspect[cells],[50,95,100]).tolist(),
        minimum_scaled_jacobian=float(signed[:,cells].min()),max_vertex_valence=int(valence.max()),
        neighbor_size_ratio_p95=float(np.percentile(ratio,95)) if len(ratio) else 1.,
        neighbor_size_ratio_max=float(ratio.max()) if len(ratio) else 1.)
