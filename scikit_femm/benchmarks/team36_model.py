"""TEAM36 Model A with material-owned anisotropic structured billet meshing."""

from dataclasses import dataclass
from math import ceil
from pathlib import Path

import gmsh
import numpy as np
from skfem import Basis, ElementTriP1, ElementTriP2

from ..core import Boundary, LengthUnit
from ..geometry import Geometry, Line, Node
from ..materials import ConstantMeshPolicy, GradedMeshPolicy, StructuredMeshPolicy
from ..mesh import build_conforming_interface, InterfaceMetric
from ..solvers.assembly import CellCoefficientForm
from ..physics.magnetic import MagneticProblem, MagneticMaterial, LinearIsotropicModel, MagneticDirichletModel, Team36TemperatureMagneticModel
from ..physics.thermal import HeatProblem, HeatMaterial, HeatFluxModel, HeatConvectionModel, HeatRadiationModel, TemperatureDependentThermalModel
from ..physics.magnetic import MagneticConstitutiveModel
from ..physics.thermal.materials import ThermalConstitutiveModel
from .team36_paper_data import CP_T_C, CP_VALUES, K_T_C, K_VALUES, SIGMA_T_C, SIGMA_VALUES
from .team36 import (TEAM36_H_TABLE, TEAM36_MU20_TABLE, TEAM36_LAMBDA_T_C,
    TEAM36_LAMBDA_W_MK, TEAM36_CP_T_C, TEAM36_CP_J_KGK, steel_sigma_from_temperature_k)

MU0 = 4*np.pi*1e-7
BILLET_NAMES = ('billet_core', 'billet_skin', 'billet_end_core', 'billet_end_skin')


class _PaperMagneticModel(MagneticConstitutiveModel):
    """Article Eq. (3) and monotone constitutive inversion, owned by this scenario.

    No equivalent harmonic BH transformation is inferred. Bmag follows the
    selected run's declared phasor convention, as in the accepted formulation.
    """
    external_fields, iteration_fields = ('T',), ('Bmag',)

    def __init__(self, *, Tc=770., mu_initial=600., Bs=2.05, a=.5, temperature_unit='K'):
        if (not all(np.isfinite(v) for v in (Tc,mu_initial,Bs,a))
                or Tc<=0 or mu_initial<=1 or Bs<=0 or not 0<a<1
                or temperature_unit not in ('K','C')):
            raise ValueError('Invalid article magnetic parameters or temperature unit.')
        self.Tc,self.mu_initial,self.Bs,self.a=Tc,mu_initial,Bs,a
        self.temperature_unit=temperature_unit

    def _temperature_c(self,temperature):
        t=np.asarray(temperature,dtype=float)
        if not np.all(np.isfinite(t)):
            raise ValueError('Temperature must be finite.')
        return t-273.15 if self.temperature_unit=='K' else t

    def _magnetization(self,x):
        y=x*(self.mu_initial-1)/self.Bs
        # Rationalized Eq. (3): avoid subtracting nearly equal numbers at H=0.
        return self.Bs*(2*y/(y+1+np.sqrt((y-1)**2+4*self.a*y)))

    def _coefficients(self,temperature_c):
        raise NotImplementedError

    def forward_b(self,field_strength,temperature):
        h,t=np.broadcast_arrays(np.asarray(field_strength,dtype=float),self._temperature_c(temperature))
        if not np.all(np.isfinite(h)):
            raise ValueError('Field strength must be finite.')
        c,d=self._coefficients(t)
        x=MU0*abs(h)
        return np.sign(h)*(c*x+d*self._magnetization(x))

    def relative_permeability(self,field_strength,temperature):
        h,t=np.broadcast_arrays(np.asarray(field_strength,dtype=float),self._temperature_c(temperature))
        c,d=self._coefficients(t)
        slope=c+d*(self.mu_initial-1)
        return np.divide(self.forward_b(h,temperature),MU0*h,out=np.array(slope,copy=True),where=h!=0)

    def reluctivity_derivative(self, *, n_elements, state=None, **fields):
        """Implicit Eq. (3) derivative, including the Model A/B coefficients."""
        b = abs(self._as_element_array('Bmag', fields['Bmag'], n_elements))
        t = self._temperature_c(self._as_element_array('T', fields['T'], n_elements))
        c, d = self._coefficients(t)
        nu = self.reluctivity(n_elements=n_elements, state=state, **fields)
        x = MU0*b*nu
        y = x*(self.mu_initial-1)/self.Bs
        root = np.sqrt((y-1)**2+4*self.a*y)
        denominator = y+1+root
        mp = 2*(self.mu_initial-1)*(1+(1+(2*self.a-1)*y)/root)/denominator**2
        # Stable M-x*M': avoid subtracting nearly equal values at low field.
        ratio = MU0*nu*(self.mu_initial-1)/self.Bs
        derivative = (d*2*self.Bs*ratio**2*(1+(y+2*self.a-1)/root)/
                      (denominator**2*(c+d*mp)*MU0))
        return derivative

    def reluctivity(self,*,n_elements,state=None,**fields):
        if 'Bmag' not in fields or 'T' not in fields:
            raise ValueError('Article magnetic laws require Bmag and T.')
        b=abs(self._as_element_array('Bmag',fields['Bmag'],n_elements))
        t=self._temperature_c(self._as_element_array('T',fields['T'],n_elements))
        if not np.all(np.isfinite(b)):
            raise ValueError('Bmag must be finite.')
        c,d=self._coefficients(t)
        slope=c+d*(self.mu_initial-1)
        lower,upper=b/slope,b/c
        # Monotone B(x), bracketed by its initial and vacuum slopes. 56 halvings
        # resolve the worst 601:1 bracket to approximately floating-point error.
        for _ in range(56):
            middle=(lower+upper)/2
            below=c*middle+d*self._magnetization(middle)<b
            lower=np.where(below,middle,lower)
            upper=np.where(below,upper,middle)
        x=(lower+upper)/2
        return np.divide(x,MU0*b,out=1/(MU0*slope),where=b!=0)


class Team36PaperModelA(_PaperMagneticModel):
    """Literal Eqs. (1)--(3), including the printed +1 in mu_r.

    The room-temperature low-field limit is about 601. The source Eq. (3)
    parameter mu_initial=600 is not silently adjusted to cancel that +1.
    """
    def __init__(self,*,C=20.,**kwargs):
        super().__init__(**kwargs)
        if not np.isfinite(C) or C<=0:
            raise ValueError('C must be positive and finite.')
        self.C=C

    def f_temperature(self,temperature):
        t=self._temperature_c(temperature)
        t1=self.Tc+self.C*np.log(.9)
        t2=t1+.1*self.C*np.log(.1)
        f=np.empty_like(t)
        low=t<t1
        f[low]=-np.expm1((t[low]-self.Tc)/self.C)
        f[~low]=np.exp(10*(t2-t[~low])/self.C)
        return f

    def _coefficients(self,temperature_c):
        temperature=temperature_c+273.15 if self.temperature_unit=='K' else temperature_c
        f=self.f_temperature(temperature)
        return 1+f,f


class Team36PaperModelB(_PaperMagneticModel):
    """Eq. (4) with the Eq. (3) room-temperature curve; nonmagnetic above Tc."""
    def __init__(self,*,alpha=6.,**kwargs):
        super().__init__(**kwargs)
        if not np.isfinite(alpha) or alpha<=0:
            raise ValueError('alpha must be positive and finite.')
        self.alpha=alpha

    def _coefficients(self,temperature_c):
        if np.any(temperature_c<0):
            raise ValueError('Article Model B uses Celsius T>=0 in (T/Tc)^alpha.')
        fraction=np.minimum(temperature_c/self.Tc,1.)
        return np.ones_like(fraction),1-fraction**self.alpha


def _paper_temperature(temperature_k):
    t=np.asarray(temperature_k,dtype=float)-273.15
    if not np.all(np.isfinite(t)) or np.any(t<0) or np.any(t>1200):
        raise ValueError('Digitized Fig. 2 transport laws support 0..1200 Celsius; no extrapolation.')
    return t


def paper_conductivity(temperature_k):
    """Direct sigma(T) digitization; no inversion/correction of legacy resistivity."""
    return np.interp(_paper_temperature(temperature_k),SIGMA_T_C,SIGMA_VALUES)


def paper_cp_primitive(temperature_c):
    t=_paper_temperature(np.asarray(temperature_c)+273.15)
    x,y=CP_T_C,CP_VALUES
    accumulated=np.r_[0.,np.cumsum((y[1:]+y[:-1])*np.diff(x)/2)]
    i=np.clip(np.searchsorted(x,t,side='right')-1,0,len(x)-2)
    delta=t-x[i]
    return accumulated[i]+y[i]*delta+.5*(y[i+1]-y[i])/(x[i+1]-x[i])*delta**2


class Team36PaperThermalModel(ThermalConstitutiveModel):
    """Article Fig. 2 cp/k digitization, SI, with explicit finite source range."""
    stiffness_linear=mass_linear=False
    iteration_fields=('T',)

    def __init__(self,*,rho=7850.):
        if not np.isfinite(rho) or rho<=0:
            raise ValueError('Density must be positive and finite.')
        self.rho=rho

    def _temperature(self,n_elements,fields):
        if 'T' not in fields:
            raise ValueError('Article thermal law requires T in Kelvin.')
        return _paper_temperature(self._as_element_array('T',fields['T'],n_elements))

    def conductivity(self,*,n_elements,state=None,**fields):
        return np.interp(self._temperature(n_elements,fields),K_T_C,K_VALUES)

    def heat_capacity(self,*,n_elements,state=None,**fields):
        return np.interp(self._temperature(n_elements,fields),CP_T_C,CP_VALUES)

    def density(self,*,n_elements,state=None,**fields):
        return np.full(n_elements,self.rho)

    def temperature_derivatives(self, *, n_elements, state=None, **fields):
        from ..solvers.tangents import interpolation_slope
        t = self._temperature(n_elements, fields)
        return (interpolation_slope(t, K_T_C, K_VALUES),
                self.rho*interpolation_slope(t, CP_T_C, CP_VALUES))


class Team36BatchedMagneticModel(Team36TemperatureMagneticModel):
    """Same Model A interpolation, evaluated in batches for nonuniform T.

    The parent implementation remains the scalar oracle. This changes neither
    table entries, uniform-temperature shortcut, extrapolation nor field norms.
    """

    def reluctivity(self, *, n_elements, state=None, **fields):
        if 'Bmag' not in fields or 'T' not in fields:
            return super().reluctivity(n_elements=n_elements,state=state,**fields)
        b=self._as_element_array('Bmag',fields['Bmag'],n_elements)
        t=self._as_element_array('T',fields['T'],n_elements)
        ft=self.f_temperature(t)
        if np.allclose(ft,ft[0]):
            return super().reluctivity(n_elements=n_elements,state=state,**fields)
        safe=np.maximum(abs(b),self.eps_B)
        mu=1+ft[:,None]*self.mu20_table
        table=MU0*mu*self.H_table
        if np.any(np.diff(table,axis=1)<=0):
            raise ValueError('B_table is not strictly increasing. The transformed TEAM36 magnetic table cannot be inverted safely.')
        right=np.clip(np.sum(safe[:,None]>table,axis=1),1,len(self.H_table)-1)
        rows=np.arange(n_elements)
        left=right-1
        slope=(self.H_table[right]-self.H_table[left])/(table[rows,right]-table[rows,left])
        h=self.H_table[left]+slope*(safe-table[rows,left])
        outside=safe>table[:,-1]
        h[outside]=safe[outside]/(MU0*mu[outside,-1])
        return h/safe


@dataclass(frozen=True)
class Team36Parameters:
    radius_m: float = .03
    half_length_m: float = .5
    coil_inner_radius_m: float = .048
    turn_radial_width_m: float = .02
    turn_axial_length_m: float = .04
    turn_wall_m: float = .003
    half_turns: int = 10
    frequency_hz: float = 2000.
    current_rms_a: float = 3500.
    initial_temperature_c: float = 20.
    density_kg_m3: float = 7850.
    curie_c: float = 770.
    model_c: float = 20.
    skin_width_m: float = .0005
    skin_dr_m: float = .00005
    core_dr_m: float = .00025
    bulk_dz_m: float = .005
    end_width_m: float = .0005
    end_dz_m: float = .00025
    air_radius_m: float = .18
    air_height_m: float = .65
    air_size_m: float = .015
    copper_size_m: float = .003
    order: int = 2
    em_precision: float = 1e-6
    heat_precision: float = 1e-8
    max_iter: int = 300
    em_method: str = 'anderson'
    heat_method: str = 'picard'
    material_model: str = 'legacy'
    property_source: str = 'legacy'
    mesh_sizing: str = 'legacy'
    mesh_cell_type: str = 'triangle'
    mesh_growth_rate: float = .3
    model_alpha: float = 6.

    def __post_init__(self):
        positive = ('radius_m','half_length_m','turn_radial_width_m','turn_axial_length_m',
            'turn_wall_m','frequency_hz','current_rms_a','density_kg_m3','skin_width_m',
            'skin_dr_m','core_dr_m','bulk_dz_m','end_width_m','end_dz_m','air_size_m','copper_size_m')
        if any(not np.isfinite(getattr(self, name)) or getattr(self, name) <= 0 for name in positive):
            raise ValueError('Geometry, mesh controls and excitation must be positive and finite.')
        if (self.order not in (1, 2) or self.em_method not in ('picard','anderson','newton','hybrid')
                or self.heat_method not in ('picard','newton','hybrid')
                or self.half_turns < 1 or self.skin_width_m >= self.radius_m
                or self.end_width_m >= self.half_length_m
                or 2*self.turn_wall_m >= min(self.turn_radial_width_m, self.turn_axial_length_m)
                or self.half_turns*self.turn_axial_length_m >= self.half_length_m):
            raise ValueError('Invalid TEAM36 geometry/order.')
        if (self.material_model not in ('legacy','paper-a','paper-b')
                or self.property_source not in ('legacy','paper')
                or self.mesh_sizing not in ('legacy','graded')
                or self.mesh_cell_type not in ('triangle','quad')
                or not np.isfinite(self.mesh_growth_rate) or self.mesh_growth_rate<=0
                or not np.isfinite(self.model_alpha) or self.model_alpha<=0):
            raise ValueError('Invalid TEAM36 mesh/material selection.')

    @property
    def turn_gap_m(self):
        # Half the central gap plus (n-1) complete gaps in the half model.
        return (self.half_length_m-self.half_turns*self.turn_axial_length_m)/(self.half_turns-.5)

    @property
    def copper_area_m2(self):
        w, h, t = self.turn_radial_width_m, self.turn_axial_length_m, self.turn_wall_m
        return w*h-(w-2*t)*(h-2*t)

    @property
    def patches(self):
        r, z = self.radius_m-self.skin_width_m, self.half_length_m-self.end_width_m
        return dict(zip(BILLET_NAMES, [(0., 0., r, z), (r, 0., self.radius_m, z),
            (0., z, r, self.half_length_m), (r, z, self.radius_m, self.half_length_m)]))


class SurfaceLoss:
    """Compose validated convection/radiation with the correct axi metric."""
    boundary_type, is_nonlinear = 'weak', True
    time_dependent_parameters = ('h', 'emissivity', 'Tinf', 'Tlin0')

    def __init__(self, ambient_c):
        self.h, self.emissivity = 7., .8
        self.Tinf, self.Tlin0 = ambient_c+273.15, 293.15
        self.convection = HeatConvectionModel(self.h, self.Tinf)
        self.radiation = HeatRadiationModel(emissivity=self.emissivity, Tinf=self.Tinf, Tlin0=self.Tlin0)

    def jacobian_correction(self, basis, **fields):
        radiation_fields = {**fields, 'Tinf': np.full(basis.dx.shape, fields.get('Tinf', self.Tinf))}
        return self.radiation.jacobian_correction(basis, **radiation_fields)

    def assemble(self, basis, **fields):
        kc, fc = self.convection.assemble(basis, **fields)
        # scikit-fem 11 rejects zero-dimensional ndarray form parameters.
        radiation_fields = dict(fields)
        radiation_fields['Tinf'] = np.full(basis.dx.shape, fields.get('Tinf',self.Tinf))
        kr, fr = self.radiation.assemble(basis, **radiation_fields)
        return kc+kr, fc+fr


class HeatSource:
    def __init__(self, n):
        self.values = np.zeros(n)

    def __call__(self, *args):
        return self.values


@dataclass
class Team36Setup:
    params: Team36Parameters
    em: MagneticProblem
    heat: HeatProblem
    em_cells: np.ndarray
    source: HeatSource
    geometry: Geometry
    coil_boxes: list
    interfaces: list
    mesh_report: dict
    conductivity: object = steel_sigma_from_temperature_k
    cp_primitive: object = None
    billet_names: tuple = BILLET_NAMES
    patch_layout: tuple = ()


@dataclass(frozen=True)
class BilletPatch:
    """A mesh region of the same steel, never a phase-specific material law."""
    name: str
    bounds: tuple
    dr_m: float
    dz_m: float
    phase: str = 'cold'


def validate_billet_patches(p, patches):
    """Require a complete Cartesian partition, before touching Gmsh state."""
    patches=tuple(patches)
    if not patches or len({v.name for v in patches})!=len(patches):
        raise ValueError('Billet patch names must be nonempty and unique.')
    for v in patches:
        if (not v.name.startswith('billet_') or len(v.bounds)!=4
                or not np.all(np.isfinite(v.bounds)) or not np.isfinite(v.dr_m)
                or not np.isfinite(v.dz_m) or min(v.dr_m,v.dz_m)<=0
                or not (0<=v.bounds[0]<v.bounds[2]<=p.radius_m)
                or not (0<=v.bounds[1]<v.bounds[3]<=p.half_length_m)):
            raise ValueError('Require positive mesh sizes and valid billet rectangles.')
    xs=sorted({x for v in patches for x in (v.bounds[0],v.bounds[2])})
    zs=sorted({z for v in patches for z in (v.bounds[1],v.bounds[3])})
    expected={(a,b,c,d) for a,c in zip(xs[:-1],xs[1:]) for b,d in zip(zs[:-1],zs[1:])}
    if (xs[0]!=0 or xs[-1]!=p.radius_m or zs[0]!=0 or zs[-1]!=p.half_length_m
            or len(patches)!=len(expected) or {tuple(v.bounds) for v in patches}!=expected):
        raise ValueError('Billet patches must tile a complete Cartesian partition without overlap.')
    return patches


def _rectangle(geometry, bounds):
    r0, z0, r1, z1 = bounds
    nodes = [Node(r0, z0), Node(r1, z0), Node(r1, z1), Node(r0, z1)]
    lines = [Line(nodes[i], nodes[(i+1) % 4]) for i in range(4)]
    for line in lines:
        geometry.add_line(line)
    return lines


def mesh_policy(p, bounds, *, radial_size=None, axial_size=None):
    r0, z0, r1, z1 = bounds
    dr = p.skin_dr_m if r0 > 0 else p.core_dr_m
    dz = p.end_dz_m if z0 > 0 else p.bulk_dz_m
    dr=dr if radial_size is None else radial_size
    dz=dz if axial_size is None else axial_size
    nx,ny=ceil((r1-r0)/dr),ceil((z1-z0)/dz)
    if p.mesh_cell_type=='quad':
        nx,ny=2*ceil(nx/2),2*ceil(ny/2)
    policy=GradedMeshPolicy if p.mesh_sizing=='graded' else ConstantMeshPolicy
    extra=dict(growth_rate=p.mesh_growth_rate) if p.mesh_sizing=='graded' else {}
    return policy(mesh_size=p.bulk_dz_m, halo_factor=3., prefer_structured=True,
        structured=StructuredMeshPolicy(nodes_x=nx+1,nodes_y=ny+1,
            recombine=p.mesh_cell_type=='quad', nonrectangular='error'),**extra)


def build_team36(params=None, *, output_directory='.', verbose=0, billet_patches=None):
    p = params or Team36Parameters()
    layout=() if billet_patches is None else validate_billet_patches(p,billet_patches)
    patches={v.name:v.bounds for v in layout} if layout else p.patches
    custom={v.name:v for v in layout}
    billet_names=tuple(patches)
    sigma=paper_conductivity if p.property_source=='paper' else steel_sigma_from_temperature_k
    def magnetic_model():
        if p.material_model=='paper-a':
            return Team36PaperModelA(C=p.model_c,Tc=p.curie_c)
        if p.material_model=='paper-b':
            return Team36PaperModelB(alpha=p.model_alpha,Tc=p.curie_c)
        return Team36BatchedMagneticModel(TEAM36_H_TABLE,TEAM36_MU20_TABLE,
            temperature_unit='K',Tc=p.curie_c,C=p.model_c)
    policy=GradedMeshPolicy if p.mesh_sizing=='graded' else ConstantMeshPolicy
    extra=dict(growth_rate=p.mesh_growth_rate) if p.mesh_sizing=='graded' else {}
    destination = Path(output_directory)
    destination.mkdir(parents=True, exist_ok=True)
    geometry, boxes = Geometry(), []
    far = _rectangle(geometry, (0, 0, p.air_radius_m, p.air_height_m))
    # A conforming 2x2 rectangular decomposition, with no duplicated interior edges.
    r, z = p.radius_m-p.skin_width_m, p.half_length_m-p.end_width_m
    edges=[((0,p.half_length_m),(p.radius_m,p.half_length_m)),
                 ((p.radius_m,0),(p.radius_m,p.half_length_m)),
                 ((r,0),(r,p.half_length_m)), ((0,z),(p.radius_m,z))]
    if layout:
        xs=sorted({v.bounds[0] for v in layout if v.bounds[0]>0})
        zs=sorted({v.bounds[1] for v in layout if v.bounds[1]>0})
        edges=edges[:2]+[((x,0),(x,p.half_length_m)) for x in xs]+[
            ((0,y),(p.radius_m,y)) for y in zs]
    for a,b in edges:
        geometry.add_line(Line(Node(*a), Node(*b)))
    copper_labels, air_labels = [], []
    for i in range(p.half_turns):
        r0, z0 = p.coil_inner_radius_m, .5*p.turn_gap_m+i*(p.turn_axial_length_m+p.turn_gap_m)
        r1, z1 = r0+p.turn_radial_width_m, z0+p.turn_axial_length_m
        _rectangle(geometry, (r0,z0,r1,z1))
        _rectangle(geometry, (r0+p.turn_wall_m,z0+p.turn_wall_m,r1-p.turn_wall_m,z1-p.turn_wall_m))
        boxes.append((r0,z0,r1,z1))
        copper_labels.append(Node((r0+r1)/2,z0+p.turn_wall_m/2))
        air_labels.append(Node((r0+r1)/2,(z0+z1)/2))
    em = MagneticProblem(mesh_file=str(destination/'em.msh'), out_file=str(destination/'em.csv'))
    em.define_problem(p.frequency_hz, LengthUnit.METERS, 'axi', dtype=complex,
                      precision=p.em_precision, polyord=p.order)
    try:
        em.create_gmsh_geometry(geometry, enclosing_bounds=(0,0,p.air_radius_m,p.air_height_m))
        gmsh.option.setNumber('General.Terminal', int(bool(verbose)))
        a0 = Boundary('a0', MagneticDirichletModel(0))
        em.add_boundary(a0)
        for line in (far[1], far[2], far[3]):
            em.set_boundary_definition_segment(line.selection_point(), a0)
        for name, bounds in patches.items():
            sizing={} if name not in custom else dict(radial_size=custom[name].dr_m,axial_size=custom[name].dz_m)
            mat = MagneticMaterial(material_name=name, constitutive_model=magnetic_model(),
                Sigma=float(sigma(p.initial_temperature_c+273.15)),
                mesh_size=p.bulk_dz_m, mesh_policy=mesh_policy(p,bounds,**sizing))
            em.add_material(mat)
            em.define_block_label(Node((bounds[0]+bounds[2])/2,(bounds[1]+bounds[3])/2), mat)
        copper = MagneticMaterial(material_name='copper', constitutive_model=LinearIsotropicModel(MU0),
            Sigma=0, J=p.current_rms_a/p.copper_area_m2, mesh_size=p.copper_size_m,
            mesh_policy=policy(p.copper_size_m, halo_factor=3,**extra))
        air = MagneticMaterial(material_name='air', constitutive_model=LinearIsotropicModel(MU0),
            mesh_size=p.air_size_m, mesh_policy=policy(p.air_size_m, halo_factor=3,**extra))
        for mat in (copper, air):
            em.add_material(mat)
        for point in copper_labels:
            em.define_block_label(point, copper)
        for point in air_labels+[Node(.8*p.air_radius_m,.8*p.air_height_m)]:
            em.define_block_label(point, air)
        em.fields['T'] = p.initial_temperature_c+273.15
        em.create_skfem_mesh(verbose=verbose,cell_type=p.mesh_cell_type)
        em.stiffness=CellCoefficientForm(em.stiffness,'nu')
        em.mass=CellCoefficientForm(em.mass,'sigma')
    finally:
        if gmsh.isInitialized():
            gmsh.finalize()
        em.gmsh_initialised = False
    cells = np.sort(np.concatenate([em.skmesh.subdomains[name] for name in billet_names]))
    thermal_mesh = em.skmesh.restrict(cells, skip_boundaries=True)
    thermal_mesh = thermal_mesh.with_boundaries({
        'axis': lambda x: np.isclose(x[0],0,rtol=0,atol=1e-10),
        'midplane': lambda x: np.isclose(x[1],0,rtol=0,atol=1e-10),
        'surface': lambda x: np.isclose(x[0],p.radius_m,rtol=0,atol=1e-10),
        'end': lambda x: np.isclose(x[1],p.half_length_m,rtol=0,atol=1e-10)})
    source = HeatSource(len(cells))
    materials = {name: HeatMaterial(material_name=name,
        constitutive_model=Team36PaperThermalModel(rho=p.density_kg_m3) if p.property_source=='paper' else TemperatureDependentThermalModel(Tax_lambda=TEAM36_LAMBDA_T_C,
            lambdaval=TEAM36_LAMBDA_W_MK, Tax_cp=TEAM36_CP_T_C, cpval=TEAM36_CP_J_KGK,
            rho=p.density_kg_m3, temperature_unit='K'), q=source,
        mesh_size=p.bulk_dz_m, mesh_policy=em.materials[name].mesh_policy) for name in billet_names}
    boundaries = {'axis': Boundary('axis', HeatFluxModel(0)), 'midplane': Boundary('midplane', HeatFluxModel(0)),
        'surface': Boundary('surface', SurfaceLoss(70)), 'end': Boundary('end', SurfaceLoss(25))}
    heat = HeatProblem(skmesh=thermal_mesh, elemtype=em.elemtype, materials=materials,
        boundaries=boundaries, geomtype='axi', precision=p.heat_precision)
    heat.fields['T'] = p.initial_temperature_c+273.15
    heat.stiffness=CellCoefficientForm(heat.stiffness,'k')
    heat.mass=CellCoefficientForm(heat.mass,'rho_cp')
    basis = Basis(em.skmesh, em.elemtype)
    pairs=[('billet_core','billet_skin'), ('billet_end_core','billet_end_skin'),
           ('billet_core','billet_end_core'), ('billet_skin','billet_end_skin')]
    if layout:
        pairs=[]
        for i,a in enumerate(billet_names):
            x0,y0,x1,y1=patches[a]
            for b in billet_names[i+1:]:
                u0,v0,u1,v1=patches[b]
                if (((x1==u0 or u1==x0) and min(y1,v1)>max(y0,v0)) or
                    ((y1==v0 or v1==y0) and min(x1,u1)>max(x0,u0))):
                    pairs.append((a,b))
    interfaces = [build_conforming_interface(basis,a,b,metric=InterfaceMetric('axisymmetric')) for a,b in pairs]
    report = {'em_cells': int(em.skmesh.nelements), 'em_dofs': int(basis.N),
        'thermal_cells': len(cells), 'thermal_dofs': int(Basis(thermal_mesh,heat.elemtype).N),
        'order': p.order, 'cell_type':em.mesh_cell_type, 'patches':{}}
    for name,bounds in patches.items():
        nodes = em.skmesh.p[:,np.unique(em.skmesh.t[:,em.skmesh.subdomains[name]])]
        axes = [np.unique(np.round(nodes[axis],12)) for axis in (0,1)]
        report['patches'][name] = {'radial_cells':len(axes[0])-1,'axial_cells':len(axes[1])-1,
            'dr_max_m':float(np.max(np.diff(axes[0]))),'dz_max_m':float(np.max(np.diff(axes[1])))}
    if p.mesh_sizing=='graded':
        report['transition']=em.mesh_transition_report
    if layout:
        report['layout']=[dict(name=v.name,bounds=v.bounds,dr_m=v.dr_m,dz_m=v.dz_m,phase=v.phase) for v in layout]
    return Team36Setup(p,em,heat,cells,source,geometry,boxes,interfaces,report,
                       sigma,paper_cp_primitive if p.property_source=='paper' else None,billet_names,layout)
