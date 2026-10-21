"""Material interior sizes and bounded exterior size growth using public Gmsh fields."""

from collections import defaultdict
from math import ceil

import gmsh
import numpy as np

from ..materials.mesh_policy import MeshPolicyError, resolve_mesh_policy


def graded_size(distance, edge_size, far_size, growth_rate):
    """h(d)=min(h_far,h_edge+growth*d); lengths use one consistent unit."""
    distances=np.asarray(distance,dtype=float)
    if (not np.all(np.isfinite(distances)) or np.any(distances<0)
            or not all(np.isfinite(v) and v>0 for v in (edge_size,far_size,growth_rate))
            or edge_size>far_size):
        raise MeshPolicyError('Require nonnegative finite distances, 0 < edge_size <= far_size and positive growth.')
    return np.minimum(far_size,edge_size+growth_rate*distances)


def apply_graded_fields(problem, *, size_max_model=None):
    """Use reconciled mean transfinite spacing and physical material domains.

    Curves entirely between structured faces do not seed an exterior halo.
    Restrict fields preserve material interior sizes; per-edge Distance fields
    use sufficiently dense sampling for the requested tangential spacing.
    """
    gmsh.model.occ.synchronize()
    faces=defaultdict(set)
    for label in problem.blocklabels.values():
        if label.blockname is not None and label.onface is not None:
            faces[label.blockname].add(int(label.onface))
    if not faces:
        raise MeshPolicyError('No material-assigned faces for graded sizing.')
    policies={name:resolve_mesh_policy(problem.materials[name]) for name in faces}
    far_model=max(policy.mesh_size for policy in policies.values()) if size_max_model is None else float(size_max_model)
    if not np.isfinite(far_model) or far_model<=0:
        raise MeshPolicyError('Far mesh size must be positive and finite.')
    far=far_model*problem.unit
    fields=[]
    structured=getattr(problem,'transfinite_surfaces',set())
    counts=getattr(problem,'transfinite_curve_nodes',{})
    groups=defaultdict(set)
    lengths={}
    report=[]
    for name,tags in sorted(faces.items()):
        policy=policies[name]
        size=min(policy.mesh_size*problem.unit,far)
        constant=gmsh.model.mesh.field.add('MathEval')
        gmsh.model.mesh.field.setString(constant,'F',repr(size))
        restricted=gmsh.model.mesh.field.add('Restrict')
        gmsh.model.mesh.field.setNumber(restricted,'InField',constant)
        gmsh.model.mesh.field.setNumbers(restricted,'SurfacesList',sorted(tags))
        gmsh.model.mesh.field.setNumber(restricted,'IncludeBoundary',1)
        fields.append(restricted)
        if policy.growth_rate is not None:
            curves={abs(tag) for dim,tag in gmsh.model.getBoundary(
                [(2,tag) for tag in sorted(tags)],combined=True,oriented=False) if dim==1}
            for curve in sorted(curves):
                adjacent=set(map(int,gmsh.model.getAdjacencies(1,curve)[0]))
                if adjacent and adjacent.issubset(structured):
                    continue
                length=float(gmsh.model.occ.getMass(1,curve))
                lengths[curve]=length
                if curve in counts:
                    edge_size=min(length/(counts[curve]-1),far)
                else:
                    edge_size=size
                groups[(edge_size,policy.growth_rate)].add(curve)
                report.append(dict(material=name,curve=curve,size_m=edge_size,
                                   growth_rate=policy.growth_rate,length_m=length))
        for refinement in policy.refinements:
            box=gmsh.model.mesh.field.add('Box')
            x0,y0,x1,y1=refinement.bounds
            values=dict(VIn=refinement.mesh_size*problem.unit,VOut=far,
                        XMin=x0*problem.unit,XMax=x1*problem.unit,
                        YMin=y0*problem.unit,YMax=y1*problem.unit,
                        ZMin=-.5*problem.unit,ZMax=.5*problem.unit,
                        Thickness=refinement.thickness*problem.unit)
            for key,value in values.items():
                gmsh.model.mesh.field.setNumber(box,key,value)
            fields.append(box)
    for (edge_size,growth),curves in sorted(groups.items()):
        distance=gmsh.model.mesh.field.add('Distance')
        gmsh.model.mesh.field.setNumbers(distance,'CurvesList',sorted(curves))
        samples=max(32,max(ceil(4*lengths[curve]/edge_size)+1 for curve in curves))
        gmsh.model.mesh.field.setNumber(distance,'Sampling',samples)
        influence=gmsh.model.mesh.field.add('MathEval')
        gmsh.model.mesh.field.setString(influence,'F',
            f'Min({far!r}, {edge_size!r}+{growth!r}*F{distance})')
        fields.append(influence)
    combined=gmsh.model.mesh.field.add('Min')
    gmsh.model.mesh.field.setNumbers(combined,'FieldsList',fields)
    gmsh.model.mesh.field.setAsBackgroundMesh(combined)
    problem.mesh_transition_report=dict(far_size_m=far,edges=report,
        global_min_size_m=float(gmsh.option.getNumber('Mesh.MeshSizeMin')))
    return combined
