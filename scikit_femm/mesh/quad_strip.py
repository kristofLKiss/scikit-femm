"""Conforming all-quad strips with independently sized axial rows.

Rows describe a coarse scaffold. Equal-count rows join as quads; different
counts join through triangles. Splitting every scaffold edge at its midpoint
and each face at its centroid converts both to convex, conforming quads.
Consequently the output boundary has twice the scaffold edge count. No
hanging nodes, constraints or mixed finite-element spaces are introduced.
"""
import numpy as np
from skfem import MeshQuad


def quad_strip_mesh(z, rows):
    """Join monotone radial rows, then split each face into native quads."""
    z=np.asarray(z,dtype=float)
    rows=[np.asarray(row,dtype=float) for row in rows]
    if len(z)<2 or len(z)!=len(rows) or not np.all(np.isfinite(z)) or np.any(np.diff(z)<=0):
        raise ValueError('Supply one radial row at each increasing axial coordinate.')
    if any(len(row)<2 or not np.all(np.isfinite(row)) or np.any(np.diff(row)<=0) or
           not np.allclose(row[[0,-1]],rows[0][[0,-1]],rtol=0,atol=1e-14) for row in rows):
        raise ValueError('Radial rows must increase across the same rectangular body.')
    vertices=[];ids=[]
    for zz,row in zip(z,rows):
        ids.append(np.arange(len(vertices),len(vertices)+len(row)))
        vertices.extend((float(r),float(zz)) for r in row)
    faces=[]
    for lower,upper in zip(ids[:-1],ids[1:]):
        n,m=len(lower)-1,len(upper)-1
        i=j=0
        while i<n or j<m:
            a=(i+1)/n if i<n else np.inf
            b=(j+1)/m if j<m else np.inf
            if abs(a-b)<1e-12:
                faces.append([lower[i],lower[i+1],upper[j+1],upper[j]])
                i+=1;j+=1
            elif a<b:
                faces.append([lower[i],lower[i+1],upper[j]])
                i+=1
            else:
                faces.append([lower[i],upper[j+1],upper[j]])
                j+=1
    midpoints={};quads=[]
    for face in faces:
        center=len(vertices)
        vertices.append(tuple(np.mean([vertices[i] for i in face],axis=0)))
        mids=[]
        for a,b in zip(face,np.roll(face,-1)):
            key=tuple(sorted((int(a),int(b))))
            if key not in midpoints:
                midpoints[key]=len(vertices)
                vertices.append(tuple((np.array(vertices[a])+vertices[b])/2))
            mids.append(midpoints[key])
        for i,vertex in enumerate(face):
            quads.append([vertex,mids[i],center,mids[i-1]])
    return MeshQuad(np.ascontiguousarray(np.asarray(vertices).T),
                    np.ascontiguousarray(np.asarray(quads,dtype=np.int32).T))
