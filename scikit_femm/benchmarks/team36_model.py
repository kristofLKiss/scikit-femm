"""TEAM36 Model A with material-owned anisotropic structured billet meshing."""

from dataclasses import dataclass
from math import ceil
from pathlib import Path

import gmsh
import numpy as np
from skfem import Basis, ElementTriP1, ElementTriP2

from ..core import Boundary, LengthUnit
from ..geometry import Geometry, Line, Node
from ..materials import ConstantMeshPolicy, StructuredMeshPolicy
from ..mesh import build_conforming_interface, InterfaceMetric
from ..solvers.assembly import CellCoefficientForm
from ..physics.magnetic import MagneticProblem, MagneticMaterial, LinearIsotropicModel, MagneticDirichletModel, Team36TemperatureMagneticModel
from ..physics.thermal import HeatProblem, HeatMaterial, HeatFluxModel, HeatConvectionModel, HeatRadiationModel, TemperatureDependentThermalModel
from .team36 import (TEAM36_H_TABLE, TEAM36_MU20_TABLE, TEAM36_LAMBDA_T_C,
    TEAM36_LAMBDA_W_MK, TEAM36_CP_T_C, TEAM36_CP_J_KGK, steel_sigma_from_temperature_k)

MU0 = 4*np.pi*1e-7
BILLET_NAMES = ('billet_core', 'billet_skin', 'billet_end_core', 'billet_end_skin')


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

    def __post_init__(self):
        positive = ('radius_m','half_length_m','turn_radial_width_m','turn_axial_length_m',
            'turn_wall_m','frequency_hz','current_rms_a','density_kg_m3','skin_width_m',
            'skin_dr_m','core_dr_m','bulk_dz_m','end_width_m','end_dz_m','air_size_m','copper_size_m')
        if any(not np.isfinite(getattr(self, name)) or getattr(self, name) <= 0 for name in positive):
            raise ValueError('Geometry, mesh controls and excitation must be positive and finite.')
        if (self.order not in (1, 2) or self.em_method not in ('picard','anderson')
                or self.half_turns < 1 or self.skin_width_m >= self.radius_m
                or self.end_width_m >= self.half_length_m
                or 2*self.turn_wall_m >= min(self.turn_radial_width_m, self.turn_axial_length_m)
                or self.half_turns*self.turn_axial_length_m >= self.half_length_m):
            raise ValueError('Invalid TEAM36 geometry/order.')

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


def _rectangle(geometry, bounds):
    r0, z0, r1, z1 = bounds
    nodes = [Node(r0, z0), Node(r1, z0), Node(r1, z1), Node(r0, z1)]
    lines = [Line(nodes[i], nodes[(i+1) % 4]) for i in range(4)]
    for line in lines:
        geometry.add_line(line)
    return lines


def mesh_policy(p, bounds):
    r0, z0, r1, z1 = bounds
    dr = p.skin_dr_m if r0 > 0 else p.core_dr_m
    dz = p.end_dz_m if z0 > 0 else p.bulk_dz_m
    return ConstantMeshPolicy(mesh_size=p.bulk_dz_m, halo_factor=3., prefer_structured=True,
        structured=StructuredMeshPolicy(nodes_x=ceil((r1-r0)/dr)+1,
            nodes_y=ceil((z1-z0)/dz)+1, recombine=False, nonrectangular='error'))


def build_team36(params=None, *, output_directory='.', verbose=0):
    p = params or Team36Parameters()
    destination = Path(output_directory)
    destination.mkdir(parents=True, exist_ok=True)
    geometry, boxes = Geometry(), []
    far = _rectangle(geometry, (0, 0, p.air_radius_m, p.air_height_m))
    # A conforming 2x2 rectangular decomposition, with no duplicated interior edges.
    r, z = p.radius_m-p.skin_width_m, p.half_length_m-p.end_width_m
    for a, b in [((0,p.half_length_m),(p.radius_m,p.half_length_m)),
                 ((p.radius_m,0),(p.radius_m,p.half_length_m)),
                 ((r,0),(r,p.half_length_m)), ((0,z),(p.radius_m,z))]:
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
        for name, bounds in p.patches.items():
            mat = MagneticMaterial(material_name=name, constitutive_model=Team36BatchedMagneticModel(
                TEAM36_H_TABLE, TEAM36_MU20_TABLE, temperature_unit='K', Tc=p.curie_c, C=p.model_c),
                Sigma=float(steel_sigma_from_temperature_k(p.initial_temperature_c+273.15)),
                mesh_size=p.bulk_dz_m, mesh_policy=mesh_policy(p,bounds))
            em.add_material(mat)
            em.define_block_label(Node((bounds[0]+bounds[2])/2,(bounds[1]+bounds[3])/2), mat)
        copper = MagneticMaterial(material_name='copper', constitutive_model=LinearIsotropicModel(MU0),
            Sigma=0, J=p.current_rms_a/p.copper_area_m2, mesh_size=p.copper_size_m,
            mesh_policy=ConstantMeshPolicy(p.copper_size_m, halo_factor=3))
        air = MagneticMaterial(material_name='air', constitutive_model=LinearIsotropicModel(MU0),
            mesh_size=p.air_size_m, mesh_policy=ConstantMeshPolicy(p.air_size_m, halo_factor=3))
        for mat in (copper, air):
            em.add_material(mat)
        for point in copper_labels:
            em.define_block_label(point, copper)
        for point in air_labels+[Node(.8*p.air_radius_m,.8*p.air_height_m)]:
            em.define_block_label(point, air)
        em.fields['T'] = p.initial_temperature_c+273.15
        em.create_skfem_mesh(verbose=verbose)
        em.stiffness=CellCoefficientForm(em.stiffness,'nu')
        em.mass=CellCoefficientForm(em.mass,'sigma')
    finally:
        if gmsh.isInitialized():
            gmsh.finalize()
        em.gmsh_initialised = False
    cells = np.sort(np.concatenate([em.skmesh.subdomains[name] for name in BILLET_NAMES]))
    thermal_mesh = em.skmesh.restrict(cells, skip_boundaries=True)
    thermal_mesh = thermal_mesh.with_boundaries({
        'axis': lambda x: np.isclose(x[0],0,rtol=0,atol=1e-10),
        'midplane': lambda x: np.isclose(x[1],0,rtol=0,atol=1e-10),
        'surface': lambda x: np.isclose(x[0],p.radius_m,rtol=0,atol=1e-10),
        'end': lambda x: np.isclose(x[1],p.half_length_m,rtol=0,atol=1e-10)})
    source = HeatSource(len(cells))
    materials = {name: HeatMaterial(material_name=name,
        constitutive_model=TemperatureDependentThermalModel(Tax_lambda=TEAM36_LAMBDA_T_C,
            lambdaval=TEAM36_LAMBDA_W_MK, Tax_cp=TEAM36_CP_T_C, cpval=TEAM36_CP_J_KGK,
            rho=p.density_kg_m3, temperature_unit='K'), q=source,
        mesh_size=p.bulk_dz_m, mesh_policy=em.materials[name].mesh_policy) for name in BILLET_NAMES}
    boundaries = {'axis': Boundary('axis', HeatFluxModel(0)), 'midplane': Boundary('midplane', HeatFluxModel(0)),
        'surface': Boundary('surface', SurfaceLoss(70)), 'end': Boundary('end', SurfaceLoss(25))}
    heat = HeatProblem(skmesh=thermal_mesh, elemtype=em.elemtype, materials=materials,
        boundaries=boundaries, geomtype='axi', precision=p.heat_precision)
    heat.fields['T'] = p.initial_temperature_c+273.15
    heat.stiffness=CellCoefficientForm(heat.stiffness,'k')
    heat.mass=CellCoefficientForm(heat.mass,'rho_cp')
    basis = Basis(em.skmesh, em.elemtype)
    interfaces = [build_conforming_interface(basis,a,b,metric=InterfaceMetric('axisymmetric')) for a,b in
        [('billet_core','billet_skin'), ('billet_end_core','billet_end_skin'),
         ('billet_core','billet_end_core'), ('billet_skin','billet_end_skin')]]
    report = {'em_cells': int(em.skmesh.nelements), 'em_dofs': int(basis.N),
        'thermal_cells': len(cells), 'thermal_dofs': int(Basis(thermal_mesh,heat.elemtype).N),
        'order': p.order, 'cell_type':em.mesh_cell_type, 'patches':{}}
    for name,bounds in p.patches.items():
        nodes = em.skmesh.p[:,np.unique(em.skmesh.t[:,em.skmesh.subdomains[name]])]
        axes = [np.unique(np.round(nodes[axis],12)) for axis in (0,1)]
        report['patches'][name] = {'radial_cells':len(axes[0])-1,'axial_cells':len(axes[1])-1,
            'dr_max_m':float(np.max(np.diff(axes[0]))),'dz_max_m':float(np.max(np.diff(axes[1])))}
    return Team36Setup(p,em,heat,cells,source,geometry,boxes,interfaces,report)
