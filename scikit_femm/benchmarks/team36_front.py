"""Equidistributed radial rows for the stationary TEAM36 thermal front.

The exterior billet boundary nodes stay fixed on each generated seed mesh:
air and coil cells are never deformed. Interior row nodes follow temperature.
"""
from copy import deepcopy
from dataclasses import replace

import numpy as np
from skfem import Basis

from ..mesh.layered import LayeredQuadGrid
from ..mesh.quality import mesh_quality
from ..mesh import build_conforming_interface,InterfaceMetric


def maximum_paper_skin_depth(params):
    """Bound the paper A/B skin-depth estimate over all B and 0..1200 C."""
    from .team36_model import MU0
    from .team36_paper_data import SIGMA_VALUES
    if params.material_model not in ('paper-a','paper-b') or params.property_source!='paper':
        raise ValueError('Penetration envelope requires the validated real paper A/B transport laws.')
    return float(np.sqrt(2/(2*np.pi*params.frequency_hz*MU0*np.min(SIGMA_VALUES))))


def envelope_band(r,temperature,params,*,region='allocated',delta=None):
    """Fixed material/frequency bound and a deliberately imprecise front edge."""
    widths={'allocated':(2.,1.),'required':(1.5,.5),'expanded':(2.5,1.5)}
    if region not in widths:raise ValueError('Unknown penetration envelope region.')
    r=np.asarray(r);temperature=np.asarray(temperature)
    if (temperature.shape!=r.shape or not np.all(np.isfinite(temperature))
            or np.any(temperature<273.15) or np.any(temperature>1473.15)):
        raise ValueError('Penetration envelope uses finite paper temperatures in 0..1200 C.')
    cold=temperature<params.curie_c+273.15
    if not np.any(cold):return None
    k=np.flatnonzero(cold)[-1];front=float(r[k])
    if k<len(r)-1:
        front=float(np.interp(params.curie_c+273.15,temperature[k:k+2],r[k:k+2]))
    delta=maximum_paper_skin_depth(params) if delta is None else delta
    if not np.isfinite(delta) or delta<=0:raise ValueError('Envelope depth must be positive and finite.')
    inward,outward=widths[region]
    return max(0.,front-inward*delta),min(params.radius_m,front+outward*delta)


def _envelope_grid_retained(r,required,expanded,rows,requested,fine_size):
    """Geometric coverage hysteresis, with a padding-derived coarsening bound."""
    rows=np.asarray(rows)
    bands=1+np.count_nonzero(expanded[-1][0][1:]!=expanded[-1][0][:-1])
    if rows.shape[0]!=len(required) or rows.shape[1]-1>requested+2*bands:return False
    tolerance=64*np.finfo(float).eps*max(float(r[-1]),fine_size)
    for row,band in zip(rows,required):
        if band is None:continue
        intersects=(row[:-1]<band[1])&(row[1:]>band[0])
        if np.any(np.diff(row)[intersects]>fine_size+tolerance):return False
    return True


def penetration_band(r,temperature,bmag,law,conductivity,params):
    """Secant skin depth at the outermost cold trace, in SI units.

    A uniform hot row has no cold-current band. Otherwise refine two skin
    depths inward and one outward into the hot material. Temperature locates
    the front only; the harmonic field and transport laws determine width.
    """
    r=np.asarray(r);temperature=np.asarray(temperature)
    cold=temperature<params.curie_c+273.15
    if not np.any(cold):return None
    k=np.flatnonzero(cold)[-1]
    front=float(r[k])
    if k<len(r)-1:
        front=float(np.interp(params.curie_c+273.15,temperature[k:k+2],r[k:k+2]))
    nu=np.asarray(law.reluctivity(n_elements=1,Bmag=np.asarray(bmag)[k:k+1],T=temperature[k:k+1]))
    sigma=np.asarray(conductivity(temperature[k:k+1]))
    if np.any(~np.isfinite(nu)) or np.any(nu.real<=0) or np.any(~np.isfinite(sigma)) or np.any(sigma<=0):
        raise ValueError('Penetration monitor requires positive finite secant reluctivity and conductivity.')
    delta=float(np.sqrt(2*nu.real[0]/(2*np.pi*params.frequency_hz*sigma[0])))
    return max(0.,front-2*delta),min(params.radius_m,front+delta)


def _density_chart(r,h):
    """Exact integral of the sampled piecewise-constant size monitor."""
    edges=np.r_[r[0],(r[:-1]+r[1:])/2,r[-1]]
    cumulative=np.r_[0.,np.cumsum(np.diff(edges)/h)]
    return edges,cumulative


def _penetration_density_retained(r,samples,rows,requested):
    """Accept only a resolved grid, allowing transfinite integer rounding.

    Each old cell may span at most one unit of the new density integral.
    Two extra cells per end-trace size band bound even-count rounding and
    its two-cell minimum. Beyond that budget, coarsening remains necessary.
    """
    rows=np.asarray(rows)
    end_h=samples[-1][0]
    bands=1+np.count_nonzero(end_h[1:]!=end_h[:-1])
    if rows.shape[0]!=len(samples) or rows.shape[1]-1>requested+2*bands:return False
    for row,(h,_) in zip(rows,samples):
        edges,cumulative=_density_chart(r,h)
        tolerance=64*np.finfo(float).eps*max(1.,cumulative[-1])
        if np.max(np.diff(np.interp(row,edges,cumulative)))>1+tolerance:return False
    return True


def front_plan(setup,temperature,controls,previous=None,*,field=None):
    from .team36_adaptive import CurieMeshPlan,_patches
    p=setup.params;c=controls
    grid=LayeredQuadGrid(Basis(setup.heat.skmesh,setup.heat.elemtype))
    # Four samples per requested finest radial cell; actual Q2 cell bounds below
    # protect against a transition hidden between these monitor samples.
    count=max(257,int(np.ceil(4*p.radius_m/c.transition_dr_m))+1)
    r=np.linspace(0,p.radius_m,count)
    z=grid.z
    lo,hi=grid.bounds(temperature)
    robust=c.refinement=='penetration-envelope'
    delta=maximum_paper_skin_depth(p) if robust else None
    magnetic=None if field is None or robust else billet_coefficients(setup,field)
    law=setup.em.materials[setup.billet_names[0]].constitutive_model
    required_bands=[];expanded_samples=[]
    def size_monitor(band):
        h=np.full(count,c.hot_dr_m)
        if band is not None:
            a,b=band
            h[r<a]=c.cold_dr_m
            h[(r>=a)&(r<=b)]=c.transition_dr_m
        return h,np.r_[0.,np.cumsum(.5*(1/h[:-1]+1/h[1:])*np.diff(r))]
    def monitor(zvalue):
        points=np.array([r,np.full(count,zvalue)])
        t=grid.sample(temperature,points)-273.15
        if robust:
            temperature_k=t+273.15
            required_bands.append(envelope_band(r,temperature_k,p,region='required',delta=delta))
            expanded_samples.append(size_monitor(envelope_band(r,temperature_k,p,region='expanded',delta=delta)))
            return size_monitor(envelope_band(r,temperature_k,p,delta=delta))
        if c.refinement=='penetration':
            if magnetic is None:
                raise ValueError('An accepted EM field is required for penetration refinement.')
            value,dr,dz=grid.operators(points)
            av=value@magnetic
            radial=dr@magnetic
            axial=dz@magnetic
            # Regular A_phi vanishes on axis; its limiting B_z is 2*dA/dr.
            bz=radial+np.divide(av,r,out=radial.copy(),where=r!=0)
            bmag=np.sqrt(abs(axial)**2+abs(bz)**2)
            band=penetration_band(r,t+273.15,bmag,law,setup.conductivity,p)
            h=np.full(count,c.hot_dr_m)
            if band is not None:
                a,b=band
                h[r<a]=c.cold_dr_m
                h[(r>=a)&(r<=b)]=c.transition_dr_m
            cumulative=np.r_[0.,np.cumsum(.5*(1/h[:-1]+1/h[1:])*np.diff(r))]
            return h,cumulative
        h=np.where(t<p.curie_c-c.below_curie_c,c.cold_dr_m,
                   np.where(t>p.curie_c+c.above_curie_c,c.hot_dr_m,c.transition_dr_m))
        # Cell bounds cover the complete adjoining axial cells, not just their
        # boundary samples. Refine all radial projections of possible crossings.
        adjacent=np.flatnonzero((grid.z[:-1]<=zvalue+grid.tolerance)&(grid.z[1:]>=zvalue-grid.tolerance))
        for k in adjacent:
            cells=grid.layers[k]
            selected=cells[(hi[cells]>=p.curie_c-c.below_curie_c+273.15)&
                           (lo[cells]<=p.curie_c+c.above_curie_c+273.15)]
            for cell in selected:
                a=min(grid.r0[cell],grid.r3[cell]);b=max(grid.r1[cell],grid.r2[cell])
                h[(r>=a)&(r<=b)]=c.transition_dr_m
        fine=h==c.transition_dr_m
        width=min(count-1,int(np.ceil(c.guard_m/(r[1]-r[0]))))
        if np.any(fine):
            guarded=np.convolve(fine.astype(int),np.ones(2*width+1,dtype=int),mode='same')>0
            h[guarded]=c.transition_dr_m
        if t[-1]<p.curie_c-c.below_curie_c:
            h[r>=p.radius_m-p.skin_width_m]=min(p.skin_dr_m,c.transition_dr_m)
        cumulative=np.r_[0.,np.cumsum(.5*(1/h[:-1]+1/h[1:])*np.diff(r))]
        return h,cumulative
    samples=[monitor(value) for value in z]
    required=max(v[-1] for h,v in samples)
    requested=int(2*np.ceil(required/2))
    if requested>2000:
        raise RuntimeError('Front monitor requests more than 2000 radial cells; revise mesh controls explicitly.')
    if (robust and previous is not None and previous.row_r
            and len(previous.row_z)==len(z)
            and np.max(abs(np.asarray(previous.row_z)-z))<=grid.tolerance
            and _envelope_grid_retained(r,required_bands,expanded_samples,previous.row_r,
                int(2*np.ceil(max(v[-1] for h,v in expanded_samples)/2)),c.transition_dr_m)):
        return replace(previous,reason='required penetration envelope retained within allocated padding')
    if (c.refinement=='penetration' and previous is not None and previous.row_r
            and len(previous.row_z)==len(z)
            and np.max(abs(np.asarray(previous.row_z)-z))<=grid.tolerance
            and _penetration_density_retained(r,samples,previous.row_r,requested)):
        return replace(previous,reason='penetration density satisfied within integer-count budget')
    # The end trace is generated by Gmsh itself. Its piecewise constant monitor
    # becomes material-owned rectangular seed policies, with compatible counts.
    end_h,end_cumulative=samples[-1]
    cuts=np.flatnonzero(end_h[1:]!=end_h[:-1])+1
    bounds=np.r_[0.,.5*(r[cuts-1]+r[cuts]),p.radius_m]
    bands=[];seed=[]
    factor=max(1.,requested/end_cumulative[-1])
    for j,(a,b) in enumerate(zip(bounds[:-1],bounds[1:])):
        size=end_h[min(np.searchsorted(r,(a+b)/2),count-1)]
        n=max(2,int(2*np.ceil((b-a)/size*factor/2)))
        bands.append((f'logical_{j}',a,b,np.nextafter((b-a)/n,np.inf),'logical'))
        seed.extend(np.linspace(a,b,n+1)[:-1])
    seed=np.r_[seed,p.radius_m];n=len(seed)-1
    rows=[]
    for h,cumulative in samples:
        chart_r,chart_c=(_density_chart(r,h) if c.refinement in ('penetration','penetration-envelope') else (r,cumulative))
        rows.append(np.interp(np.linspace(0,chart_c[-1],n+1),chart_c,chart_r))
    # Keeping this trace fixed preserves the conforming untouched air mesh.
    rows[-1]=seed
    candidate=CurieMeshPlan(_patches(p,bands),None,None,'local axial front moved',
                           tuple(float(v) for v in z),tuple(tuple(float(v) for v in row) for row in rows))
    if c.refinement=='temperature' and previous is not None and previous.row_r and previous.row_z==candidate.row_z:
        old=np.asarray(previous.row_r);new=np.asarray(candidate.row_r)
        if old.shape==new.shape and np.max(abs(old-new))<=c.guard_m/2:
            return replace(previous,reason='local front retained within motion guard')
    return candidate


def apply_front_coordinates(setup,plan):
    """Map only billet interior nodes; native Q2 uses the resulting bilinear cells."""
    if not plan.row_r:return
    em,heat=setup.em,setup.heat
    p=setup.params;z=np.asarray(plan.row_z);rows=np.asarray(plan.row_r)
    logical=rows[-1]
    def mapped(mesh,vertices):
        coordinates=mesh.p.copy()
        # Keep every node on the air-facing boundary bit-identical. Moving a
        # collinear boundary vertex by one ulp can invalidate a search overlay.
        fixed=(abs(coordinates[0,vertices]-p.radius_m)<256*np.finfo(float).eps*p.radius_m)|(
               abs(coordinates[1,vertices]-p.half_length_m)<256*np.finfo(float).eps*p.half_length_m)
        vertices=vertices[~fixed]
        for value in np.unique(np.round(coordinates[1,vertices],14)):
            selected=vertices[np.isclose(coordinates[1,vertices],value,rtol=0,atol=256*np.finfo(float).eps*p.half_length_m)]
            k=np.clip(np.searchsorted(z,value,side='right')-1,0,len(z)-2)
            t=(value-z[k])/(z[k+1]-z[k]);target=(1-t)*rows[k]+t*rows[k+1]
            # Neighboring OCC surfaces can encode one axial level a few ulps
            # apart. Tolerance groups may overlap: always map original logical
            # coordinates, never coordinates already modified by a prior group.
            coordinates[0,selected]=np.interp(mesh.p[0,selected],logical,target)
        return replace(mesh,doflocs=coordinates)
    em.skmesh=mapped(em.skmesh,np.unique(em.skmesh.t[:,setup.em_cells]))
    heat.skmesh=mapped(heat.skmesh,np.arange(heat.skmesh.nvertices))
    quality=mesh_quality(em.skmesh)
    LayeredQuadGrid(Basis(heat.skmesh,heat.elemtype))
    for problem in (em,heat):
        for form in (problem.stiffness,problem.mass):form.invalidate()
    setup.mesh_report['mapped_rows']=len(z)
    setup.mesh_report['quality']=quality
    setup.mesh_report['seed_mesh_note']='em.msh is the Gmsh logical seed; state NPZ contains the actual mapped mesh.'


def billet_coefficients(setup,field):
    """Restrict shared native DOFs by element identity, without interpolation."""
    em=Basis(setup.em.skmesh,setup.em.elemtype)
    heat=Basis(setup.heat.skmesh,setup.heat.elemtype)
    mapping=np.full(heat.N,-1,dtype=int)
    mapping[heat.element_dofs.ravel()]=em.element_dofs[:,setup.em_cells].ravel()
    if np.any(mapping<0) or not np.allclose(heat.doflocs,em.doflocs[:,mapping],rtol=0,atol=256*np.finfo(float).eps):
        raise ValueError('Thermal cells must be an exact native restriction of the EM billet.')
    return np.asarray(field)[mapping]


def magnetic_seed(setup,field,target_basis):
    """Native complex interpolation; no nearest-point transfer or differentiation."""
    points=target_basis.doflocs;p=setup.params
    inside=(points[0]<=p.radius_m+64*np.finfo(float).eps)&(points[1]<=p.half_length_m+64*np.finfo(float).eps)
    result=np.empty(target_basis.N,dtype=np.asarray(field).dtype)
    heat=Basis(setup.heat.skmesh,setup.heat.elemtype)
    result[inside]=LayeredQuadGrid(heat).sample(billet_coefficients(setup,field),points[:,inside])
    # Restrict to the unchanged exterior. Exact convex-cell containment and a
    # physical-coordinate inverse avoid both a fragile triangulation overlay
    # and reference-Newton failures at full-size coil boundaries.
    em=Basis(setup.em.skmesh,setup.em.elemtype)
    exterior=np.setdiff1d(np.arange(setup.em.skmesh.nelements),setup.em_cells)
    mesh=setup.em.skmesh.restrict(exterior,skip_boundaries=True)
    external=Basis(mesh,setup.em.elemtype)
    mapping=np.full(external.N,-1,dtype=int)
    mapping[external.element_dofs.ravel()]=em.element_dofs[:,exterior].ravel()
    if np.any(mapping<0):raise ValueError('Exterior native DOF restriction is incomplete.')
    from ..mesh.sampling import NativeQuadSampler
    result[~inside]=NativeQuadSampler(external)(np.asarray(field)[mapping],points[:,~inside])
    return result


def label_regions(setup,temperature,controls,*,field=None):
    """Disjoint FE domains; the same steel law applies to every phase label."""
    em,heat=setup.em,setup.heat
    grid=LayeredQuadGrid(Basis(heat.skmesh,heat.elemtype))
    low,high=grid.bounds(temperature)
    cold=high<setup.params.curie_c-controls.below_curie_c+273.15
    hot=low>setup.params.curie_c+controls.above_curie_c+273.15
    groups={'billet_cold':np.flatnonzero(cold),'billet_curie':np.flatnonzero(~cold&~hot),'billet_hot':np.flatnonzero(hot)}
    if controls.refinement in ('penetration','penetration-envelope'):
        r=np.linspace(0,setup.params.radius_m,max(257,int(np.ceil(4*setup.params.radius_m/controls.transition_dr_m))+1))
        robust=controls.refinement=='penetration-envelope'
        delta=maximum_paper_skin_depth(setup.params) if robust else None
        coefficients=None if field is None or robust else billet_coefficients(setup,field)
        law=em.materials[setup.billet_names[0]].constitutive_model
        phase=np.full(grid.basis.mesh.nelements,2,dtype=int)
        for k,cells in enumerate(grid.layers):
            z=(grid.z[k]+grid.z[k+1])/2
            points=np.array([r,np.full(len(r),z)])
            t=grid.sample(temperature,points)
            bmag=np.zeros_like(r)
            if coefficients is not None:
                value,dr,dz=grid.operators(points)
                av=value@coefficients;radial=dr@coefficients
                bz=radial+np.divide(av,r,out=radial.copy(),where=r!=0)
                bmag=np.sqrt(abs(dz@coefficients)**2+abs(bz)**2)
            band=(envelope_band(r,t,setup.params,delta=delta) if robust else
                  penetration_band(r,t,bmag,law,setup.conductivity,setup.params))
            if band is not None:
                a,b=band
                left=np.minimum(grid.r0[cells],grid.r3[cells])
                right=np.maximum(grid.r1[cells],grid.r2[cells])
                phase[cells[right<a]]=0
                phase[cells[(right>=a)&(left<=b)]]=1
        groups={name:np.flatnonzero(phase==i) for i,name in enumerate(
            ('billet_core','billet_penetration','billet_hot'))}
    groups={name:cells for name,cells in groups.items() if len(cells)}
    em_template=deepcopy(em.materials[setup.billet_names[0]])
    heat_template=deepcopy(next(iter(heat.materials.values())))
    old=set(setup.billet_names)
    em_tags={name:cells for name,cells in em.skmesh.subdomains.items() if name not in old}
    em_materials={name:material for name,material in em.materials.items() if name not in old}
    thermal_materials={}
    cell_temperature=heat.compute_T_elem(temperature)
    for name,cells in groups.items():
        em_tags[name]=setup.em_cells[cells]
        mat=deepcopy(em_template);mat.material_name=name
        # Relabeling may also occur after the EM solve. Preserve current
        # transport coefficients for loss evaluation before the next solve.
        mat.Sigma=setup.conductivity(cell_temperature[cells])
        em_materials[name]=mat
        thermal=deepcopy(heat_template);thermal.material_name=name;thermal.q=setup.source
        thermal_materials[name]=thermal
    em.skmesh=replace(em.skmesh,_subdomains=em_tags)
    heat.skmesh=replace(heat.skmesh,_subdomains=groups)
    em.materials,heat.materials=em_materials,thermal_materials
    em.material_runtime.clear();heat.material_runtime.clear()
    setup.billet_names=tuple(groups)
    setup.interfaces=[]
    names=setup.billet_names;basis=Basis(em.skmesh,em.elemtype)
    for i,a in enumerate(names):
        for b in names[i+1:]:
            f=em.skmesh.f2t
            interior=f[1]>=0
            shared=(np.isin(f[0],em_tags[a])&np.isin(f[1],em_tags[b]))|(
                    np.isin(f[0],em_tags[b])&np.isin(f[1],em_tags[a]))
            if np.any(shared&interior):
                setup.interfaces.append(build_conforming_interface(basis,a,b,metric=InterfaceMetric('axisymmetric')))
    setup.mesh_report['phase_cells']={name:len(cells) for name,cells in groups.items()}
    widths=np.maximum(grid.r1-grid.r0,grid.r2-grid.r3)
    setup.mesh_report['phase_radial_size_max_m']={name:float(np.max(widths[cells])) for name,cells in groups.items()}
    if controls.refinement=='penetration-envelope':
        from .team36_paper_data import SIGMA_VALUES
        setup.mesh_report['penetration_envelope']=dict(delta_max_m=delta,
            conductivity_lower_s_m=float(np.min(SIGMA_VALUES)),mu_r_lower=1.,
            allocated_width_delta=3.,required_width_delta=2.,same_time_mesh_iterations=0)
