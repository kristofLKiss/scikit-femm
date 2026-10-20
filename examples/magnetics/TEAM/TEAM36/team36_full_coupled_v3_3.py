"""TEAM36 coupled induction-heating example, v3.

This example imports the migrated scikit_femm package.

It contains:
    - TEAM36 geometry generation
    - EM frequency-domain eddy-current problem on the full axisymmetric domain
    - transient thermal problem on the billet only
    - weak EM -> thermal coupling through induced heat density q [W/m^3]
    - EM solver warm-start from the previous EM solution
    - EM billet core/shell split with skin-depth-based shell mesh size
    - thermal billet core/shell split matching the EM billet topology
    - explicit shell-corner block labels so no billet face is unlabelled
    - GIF export using scikit_femm.visualization.animate_temperature_history

Coupling strategy
-----------------
For every thermal time step k:

    T_heat[k-1]
        -> interpolate to EM billet element centers
        -> update sigma(T) and mu(B,T) input field
        -> solve AC magnetic problem
        -> compute q_em = sigma*abs(-j*omega*Aphi - gradV)^2
        -> transfer q_em to thermal element centers
        -> optional power-conserving rescale
        -> solve thermal step

This is a weak/staggered coupling.  It is the simplest useful starting point
before implementing a strong fixed-point loop inside each thermal time step.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional

from scikit_femm.benchmarks.team36 import TEAM36_H_TABLE, TEAM36_MU20_TABLE, TEAM36_LAMBDA_T_C, TEAM36_LAMBDA_W_MK, TEAM36_CP_T_C, TEAM36_CP_J_KGK, steel_sigma_from_temperature_k, steel_sigma_from_temperature_c, team36_min_skin_depth_cm
from scikit_femm.coupling.transfer import element_centers, element_measures, subdomain_elements, NodalFieldToSelectedElementCenters, ElementwiseP0ToElementCenters, localize_element_array

import matplotlib.pyplot as plt
import numpy as np

from skfem import Basis, ElementTriP1, ElementTriP2, ElementTriP3, ElementTriP4

from scikit_femm.geometry.primitives import Geometry, Line, Node
from scikit_femm.core.general import Boundary, FemmFields, LengthUnit, AnalysisDomain
from scikit_femm.mesh.problem import skFemProblem, get_si
from scikit_femm.solvers import Solver
from scikit_femm.physics.magnetic import (
    MagneticProblem,
    MagneticMaterial,
    MagneticDirichletModel,
    LinearIsotropicModel,
    Team36TemperatureMagneticModel,
)
from scikit_femm.physics.thermal import HeatMaterial, HeatProblem, HeatFluxModel, TemperatureDependentThermalModel, HeatConvectionRadiationModel

MU0 = 4.0 * np.pi * 1e-7
STEFAN_BOLTZMANN = 5.670374419e-8


# -----------------------------------------------------------------------------
# TEAM36 tabulated data
# -----------------------------------------------------------------------------






# -----------------------------------------------------------------------------
# Parameters and geometry helpers
# -----------------------------------------------------------------------------

@dataclass(frozen=True)
class Team36Parameters:
    # Benchmark geometry, cm.
    billet_length_cm: float = 100.0
    coil_length_cm: float = 100.0
    billet_radius_cm: float = 3.0
    coil_inner_radius_cm: float = 4.8
    turn_axial_length_cm: float = 4.0
    turn_radial_width_cm: float = 2.0

    # The benchmark drawing shows a multi-turn coil, but the table does not
    # explicitly give turn count.  This value is therefore kept parametric.
    turn_count_half: int = 10

    # EM billet shell refinement.
    #
    # The shell is an L-shaped 5 mm band along:
    #   - the outer radius r = billet_radius_cm
    #   - the end plane z = half_length_cm
    #
    # The external billet radius and axial half-length remain unchanged.
    billet_shell_thickness_cm: float = 0.3

    # If None, the shell element size is computed from the smallest skin depth
    # implied by the material tables.  At 2 kHz this is about 0.0193 cm
    # (= 0.193 mm), using max(mu_r) and max(sigma).
    em_billet_shell_mesh_size_cm: Optional[float] = 0.02
    skin_depth_elements_per_delta: float = 1.0

    # Air box, cm.
    air_radius_cm: float = 18.0
    air_zmax_cm: float = 65.0

    # Excitation.
    frequency_hz: float = 2000.0
    current_rms_a: float = 3500.0

    # Material constants.
    copper_sigma_s_m: float = 58.0e6
    steel_density_kg_m3: float = 7850.0
    initial_temperature_c: float = 20.0

    # TEAM36 thermal BC.
    convection_h_w_m2K: float = 7.0
    radiation_emissivity: float = 0.8
    lateral_external_temperature_c: float = 70.0
    end_external_temperature_c: float = 25.0

    # Thermal transient.
    thermal_duration_s: float = 25.0
    thermal_steps: int = 50

    # Mesh sizes in cm.
    em_billet_core_mesh_size_cm: float = 0.25
    em_copper_mesh_size_cm: float = 0.35
    em_air_mesh_size_cm: float = 2.0
    heat_billet_mesh_size_cm: float = 0.5
    heat_billet_core_mesh_size_cm: Optional[float] = None
    heat_billet_shell_mesh_size_cm: Optional[float] = None

    precision: float = 1e-4
    polyord: int = 1

    # Solver parameters.
    em_max_iter: int = 60
    em_relaxation: float = 0.7
    heat_max_iter: int = 60
    heat_relaxation: float = 0.7

    @property
    def half_length_cm(self) -> float:
        return 0.5 * self.billet_length_cm

    @property
    def coil_outer_radius_cm(self) -> float:
        return self.coil_inner_radius_cm + self.turn_radial_width_cm

    @property
    def initial_temperature_k(self) -> float:
        return self.initial_temperature_c + 273.15

    @property
    def billet_core_radius_cm(self) -> float:
        return self.billet_radius_cm - self.billet_shell_thickness_cm

    @property
    def billet_core_half_length_cm(self) -> float:
        return self.half_length_cm - self.billet_shell_thickness_cm

    @property
    def min_skin_depth_cm(self) -> float:
        return team36_min_skin_depth_cm(self.frequency_hz)

    @property
    def effective_em_billet_shell_mesh_size_cm(self) -> float:
        if self.em_billet_shell_mesh_size_cm is not None:
            return float(self.em_billet_shell_mesh_size_cm)

        n = max(float(self.skin_depth_elements_per_delta), 1.0e-12)
        return self.min_skin_depth_cm / n

    @property
    def effective_heat_billet_core_mesh_size_cm(self) -> float:
        if self.heat_billet_core_mesh_size_cm is not None:
            return float(self.heat_billet_core_mesh_size_cm)
        return float(self.heat_billet_mesh_size_cm)

    @property
    def effective_heat_billet_shell_mesh_size_cm(self) -> float:
        if self.heat_billet_shell_mesh_size_cm is not None:
            return float(self.heat_billet_shell_mesh_size_cm)

        # The thermal skin does not need EM skin-depth resolution.  A smaller
        # default in the 5 mm shell gives a few thermal elements through the
        # shell while keeping the heat problem much smaller than the EM problem.
        return 0.5 * float(self.heat_billet_mesh_size_cm)

    @property
    def turn_gap_cm(self) -> float:
        if self.turn_count_half <= 1:
            return 0.0

        free = self.half_length_cm - self.turn_count_half * self.turn_axial_length_cm

        if free < 0.0:
            raise ValueError("turn_count_half and turn_axial_length_cm exceed half coil length.")

        return free / (self.turn_count_half - 1)

    def validate(self):
        if self.billet_shell_thickness_cm <= 0.0:
            raise ValueError("billet_shell_thickness_cm must be positive.")

        if self.billet_core_radius_cm <= 0.0:
            raise ValueError("billet shell is thicker than billet radius.")

        if self.billet_core_half_length_cm <= 0.0:
            raise ValueError("billet shell is thicker than billet half-length.")

        if self.effective_em_billet_shell_mesh_size_cm <= 0.0:
            raise ValueError("effective EM shell mesh size must be positive.")

        if self.effective_heat_billet_core_mesh_size_cm <= 0.0:
            raise ValueError("effective heat core mesh size must be positive.")

        if self.effective_heat_billet_shell_mesh_size_cm <= 0.0:
            raise ValueError("effective heat shell mesh size must be positive.")



@dataclass
class Team36GeometryData:
    geometry: Geometry
    named_lines: dict[str, Line]
    turn_centers: list[Node]


@dataclass
class Team36Setup:
    params: Team36Parameters
    em_problem: MagneticProblem
    heat_problem: HeatProblem
    em_geometry: Team36GeometryData
    heat_geometry: Team36GeometryData
    magnetic_boundaries: dict[str, Boundary]
    thermal_boundaries: dict[str, Boundary]


@dataclass
class Team36Z0Profile:
    time_s: float
    rho_cm: np.ndarray
    T_C: np.ndarray
    mu_r: np.ndarray
    Jind_abs_A_m2: np.ndarray
    Bmag_T: np.ndarray
    Aphi_abs: np.ndarray
    sigma_S_m: np.ndarray
    P_em_W: float
    P_heat_W: float


@dataclass
class Team36CoupledResult:
    setup: Team36Setup
    times: np.ndarray
    T_hist: list[np.ndarray]
    q_hist: list[np.ndarray]
    coupler: "Team36WeakHeatSourceCoupler"
    heat_solver: Solver
    gif_path: Optional[str]
    z0_profiles: Optional[list[Team36Z0Profile]] = None
    z0_profile_csv_path: Optional[str] = None


def element_from_polyord(polyord: int):
    return {
        1: ElementTriP1(),
        2: ElementTriP2(),
        3: ElementTriP3(),
        4: ElementTriP4(),
    }.get(int(polyord), ElementTriP1())


def rectangle_lines(r0: float, z0: float, r1: float, z1: float):
    a = Node(r0, z0)
    b = Node(r1, z0)
    c = Node(r1, z1)
    d = Node(r0, z1)

    return [a, b, c, d], {
        "bottom": Line(a, b),
        "right": Line(b, c),
        "top": Line(c, d),
        "left": Line(d, a),
    }


def add_line(geo: Geometry, named: dict[str, Line], name: str, line: Line):
    geo.lines.append(line)
    named[name] = line
    return line


def add_rectangle_boundary(
    geo: Geometry,
    named: dict[str, Line],
    prefix: str,
    r0: float,
    z0: float,
    r1: float,
    z1: float,
    *,
    bottom=True,
    right=True,
    top=True,
    left=True,
):
    nodes, lines = rectangle_lines(r0, z0, r1, z1)
    geo.nodes += nodes

    if bottom:
        add_line(geo, named, f"{prefix}_bottom", lines["bottom"])
    if right:
        add_line(geo, named, f"{prefix}_right", lines["right"])
    if top:
        add_line(geo, named, f"{prefix}_top", lines["top"])
    if left:
        add_line(geo, named, f"{prefix}_left", lines["left"])

    return nodes, lines


def build_team36_em_geometry(params: Team36Parameters) -> Team36GeometryData:
    """Half-axisymmetric EM geometry: air + billet core/shell + copper turns."""
    params.validate()

    geo = Geometry()
    named: dict[str, Line] = {}
    centers: list[Node] = []

    R = params.billet_radius_cm
    H = params.half_length_cm
    s = params.billet_shell_thickness_cm
    Rc = params.billet_core_radius_cm
    Hc = params.billet_core_half_length_cm

    # Outer air box.
    add_rectangle_boundary(
        geo,
        named,
        "air",
        0.0,
        0.0,
        params.air_radius_cm,
        params.air_zmax_cm,
    )

    named["axis"] = named["air_left"]
    named["symmetry_z0"] = named["air_bottom"]
    named["far_outer_radius"] = named["air_right"]
    named["far_top"] = named["air_top"]

    # External billet boundary: unchanged external radius and axial length.
    # Do not duplicate axis and z=0 lines.
    add_rectangle_boundary(
        geo,
        named,
        "billet",
        0.0,
        0.0,
        R,
        H,
        bottom=False,
        left=False,
    )
    named["billet_outer_radius"] = named["billet_right"]
    named["billet_top"] = named["billet_top"]

    # Internal core/shell interface.  The shell is an L-shaped 5 mm band:
    #
    #   core:        0 <= r <= R-s, 0 <= z <= H-s
    #   shell top:   0 <= r <= R-s, H-s <= z <= H
    #   shell radial:R-s <= r <= R, 0 <= z <= H
    #
    # Multiple block labels below assign the two shell parts to the same
    # material name, "billet_shell".
    add_rectangle_boundary(
        geo,
        named,
        "billet_core",
        0.0,
        0.0,
        Rc,
        Hc,
        bottom=False,
        left=False,
    )
    named["billet_core_outer_radius"] = named["billet_core_right"]
    named["billet_core_top"] = named["billet_core_top"]

    # Complete the vertical core/shell split through the top shell.
    p0 = Node(Rc, Hc)
    p1 = Node(Rc, H)
    geo.nodes += [p0, p1]
    add_line(
        geo,
        named,
        "billet_shell_split_vertical",
        Line(p0, p1),
    )

    # Complete the horizontal split into the radial shell.
    p2 = Node(Rc, Hc)
    p3 = Node(R, Hc)
    geo.nodes += [p2, p3]
    add_line(
        geo,
        named,
        "billet_shell_split_horizontal",
        Line(p2, p3),
    )

    # Coil turns.
    pitch = params.turn_axial_length_cm + params.turn_gap_cm
    z = 0.5 * params.turn_gap_cm

    for i in range(params.turn_count_half):
        r0 = params.coil_inner_radius_cm
        r1 = params.coil_outer_radius_cm
        z0 = z
        z1 = z + params.turn_axial_length_cm

        add_rectangle_boundary(geo, named, f"turn_{i:02d}", r0, z0, r1, z1)
        centers.append(Node(0.5 * (r0 + r1), 0.5 * (z0 + z1)))
        z += pitch

    return Team36GeometryData(geo, named, centers)


def build_team36_heat_geometry(params: Team36Parameters) -> Team36GeometryData:
    """Half-billet thermal geometry with the same core/shell topology as EM."""
    params.validate()

    geo = Geometry()
    named: dict[str, Line] = {}

    R = params.billet_radius_cm
    H = params.half_length_cm
    Rc = params.billet_core_radius_cm
    Hc = params.billet_core_half_length_cm

    # External billet boundary: unchanged external radius and axial half-length.
    add_rectangle_boundary(
        geo,
        named,
        "billet",
        0.0,
        0.0,
        R,
        H,
    )

    named["axis"] = named["billet_left"]
    named["symmetry_z0"] = named["billet_bottom"]
    named["billet_outer_radius"] = named["billet_right"]
    named["billet_top"] = named["billet_top"]

    # Internal core/shell interface, matching the EM billet split.
    add_rectangle_boundary(
        geo,
        named,
        "billet_core",
        0.0,
        0.0,
        Rc,
        Hc,
        bottom=False,
        left=False,
    )
    named["billet_core_outer_radius"] = named["billet_core_right"]
    named["billet_core_top"] = named["billet_core_top"]

    # Complete the vertical core/shell split through the top shell.
    p0 = Node(Rc, Hc)
    p1 = Node(Rc, H)
    geo.nodes += [p0, p1]
    add_line(
        geo,
        named,
        "billet_shell_split_vertical",
        Line(p0, p1),
    )

    # Complete the horizontal split into the radial shell.
    p2 = Node(Rc, Hc)
    p3 = Node(R, Hc)
    geo.nodes += [p2, p3]
    add_line(
        geo,
        named,
        "billet_shell_split_horizontal",
        Line(p2, p3),
    )

    return Team36GeometryData(geo, named, [])


# -----------------------------------------------------------------------------
# Plotting helpers
# -----------------------------------------------------------------------------

def plot_geometry_wire(geometry: Team36GeometryData, *, title="TEAM36 geometry", save_path=None):
    fig, ax = plt.subplots(figsize=(8, 7))

    for name, line in geometry.named_lines.items():
        x = [line.start_pt.x, line.end_pt.x]
        y = [line.start_pt.y, line.end_pt.y]
        lw = 1.8 if name in {"billet_outer_radius", "billet_top", "axis", "symmetry_z0"} else 1.0
        ax.plot(x, y, linewidth=lw)

    for center in geometry.turn_centers:
        ax.plot(center.x, center.y, marker="o", markersize=3)

    ax.set_aspect("equal")
    ax.set_xlabel("r [cm]")
    ax.set_ylabel("z [cm]")
    ax.set_title(title)
    ax.grid(True, linewidth=0.3)
    plt.tight_layout()

    if save_path is not None:
        fig.savefig(save_path, dpi=200, bbox_inches="tight")

    return fig, ax


def plot_problem_mesh(problem, *, title="TEAM36 mesh", save_path=None):
    fig, ax = plt.subplots(figsize=(8, 7))

    p = problem.skmesh.p
    t = problem.skmesh.t

    ax.triplot(p[0], p[1], t.T, linewidth=0.2)
    ax.set_aspect("equal")
    ax.set_xlabel("r [m]")
    ax.set_ylabel("z [m]")
    ax.set_title(title)
    plt.tight_layout()

    if save_path is not None:
        fig.savefig(save_path, dpi=200, bbox_inches="tight")

    return fig, ax


# -----------------------------------------------------------------------------
# Runtime compatibility helpers
# -----------------------------------------------------------------------------



# -----------------------------------------------------------------------------
# Problem builders
# -----------------------------------------------------------------------------

def build_team36_em_problem(
    params: Optional[Team36Parameters] = None,
    *,
    mesh_file="team36_em.msh",
    out_file="team36_em.csv",
    create_mesh=True,
    verbose=1,
):
    """Build the time-harmonic EM/eddy-current problem on the full EM domain."""
    params = params or Team36Parameters()
    params.validate()

    geom = build_team36_em_geometry(params)

    problem = MagneticProblem(out_file=out_file, mesh_file=mesh_file)
    problem.define_problem(
        params.frequency_hz,
        LengthUnit.CENTIMETERS,
        "axi",
        dtype=np.complex128,
        precision=params.precision,
        domain=AnalysisDomain.FREQUENCY,
        polyord=params.polyord,
    )
    problem.create_gmsh_geometry(geom.geometry)

    a0 = Boundary(name="a0", model=MagneticDirichletModel(A0=0.0))
    magnetic_boundaries = {"a0": a0}
    problem.add_boundary(a0)

    # Aphi=0 on axis and far truncation boundaries.  z=0 is a natural symmetry
    # plane for the EM problem.
    for line_name in ("axis", "far_outer_radius", "far_top"):
        problem.set_boundary_definition_segment(
            geom.named_lines[line_name].selection_point(),
            a0,
        )

    T0_c = params.initial_temperature_c
    T0_k = params.initial_temperature_k
    sigma0 = float(steel_sigma_from_temperature_c(T0_c))

    def make_billet_material(name: str, mesh_size_cm: float):
        return MagneticMaterial(
            material_name=name,
            constitutive_model=Team36TemperatureMagneticModel(
                TEAM36_H_TABLE,
                TEAM36_MU20_TABLE,
                temperature_unit="K",
                Tc=770.0,
                C=20.0,
            ),
            Sigma=sigma0,
            J=0.0,
            gradV=0.0,
            mesh_size=mesh_size_cm,
        )

    billet_core = make_billet_material(
        "billet_core",
        params.em_billet_core_mesh_size_cm,
    )
    billet_shell = make_billet_material(
        "billet_shell",
        params.effective_em_billet_shell_mesh_size_cm,
    )

    unit = problem.unit
    turn_area_si = (params.turn_radial_width_cm * unit) * (params.turn_axial_length_cm * unit)
    J_phi = params.current_rms_a / turn_area_si

    copper = MagneticMaterial(
        material_name="copper",
        constitutive_model=LinearIsotropicModel(mu=MU0),

        # Impressed stranded-current coil for the TEAM36 validation model.
        # The billet is the eddy-current conductor; the coil is a prescribed
        # RMS current-density source.
        Sigma=0.0,

        J=J_phi,
        gradV=0.0,
        mesh_size=params.em_copper_mesh_size_cm,
    )

    air = MagneticMaterial(
        material_name="air",
        constitutive_model=LinearIsotropicModel(mu=MU0),
        Sigma=0.0,
        J=0.0,
        gradV=0.0,
        mesh_size=params.em_air_mesh_size_cm,
    )

    for mat in (billet_core, billet_shell, copper, air):
        problem.add_material(mat)

    # Core block.
    problem.define_block_label(
        Node(
            0.5 * params.billet_core_radius_cm,
            0.5 * params.billet_core_half_length_cm,
        ),
        billet_core,
    )

    # L-shaped shell.  The internal split creates three shell faces:
    #   1) radial shell below the top band,
    #   2) top shell left of the radial band,
    #   3) the corner overlap face.
    # All three must be labelled as billet_shell; otherwise the unlabelled
    # corner face is removed before meshing.
    problem.define_block_label(
        Node(
            0.5 * (params.billet_core_radius_cm + params.billet_radius_cm),
            0.5 * params.billet_core_half_length_cm,
        ),
        billet_shell,
    )
    problem.define_block_label(
        Node(
            0.5 * params.billet_core_radius_cm,
            0.5 * (params.billet_core_half_length_cm + params.half_length_cm),
        ),
        billet_shell,
    )
    problem.define_block_label(
        Node(
            0.5 * (params.billet_core_radius_cm + params.billet_radius_cm),
            0.5 * (params.billet_core_half_length_cm + params.half_length_cm),
        ),
        billet_shell,
    )

    problem.define_block_label(
        Node(0.75 * params.air_radius_cm, 0.85 * params.air_zmax_cm),
        air,
    )

    for center in geom.turn_centers:
        problem.define_block_label(center, copper)

    # External thermal field for the first nonlinear magnetic assembly.
    problem.fields["T"] = T0_k

    if create_mesh:
        problem.create_skfem_mesh(verbose=verbose)

    return problem, geom, magnetic_boundaries


def build_team36_heat_problem(
    params: Optional[Team36Parameters] = None,
    *,
    mesh_file="team36_heat.msh",
    out_file="team36_heat.csv",
    create_mesh=True,
    verbose=1,
):
    """Build the transient thermal problem on the half billet only."""
    params = params or Team36Parameters()
    geom = build_team36_heat_geometry(params)

    geom_problem = skFemProblem(out_file=out_file, mesh_file=mesh_file)
    geom_problem.field = FemmFields.HEAT_FLOW
    geom_problem.domain = AnalysisDomain.TIME
    geom_problem.geomtype = "axi"
    geom_problem.unit = get_si(LengthUnit.CENTIMETERS)
    geom_problem.elemtype = element_from_polyord(params.polyord)
    geom_problem.precision = params.precision
    geom_problem.dtype = np.float64
    geom_problem.depth = 1.0

    geom_problem.create_gmsh_geometry(geom.geometry)

    thermal_boundaries = {
        "axis": Boundary(name="axis", model=HeatFluxModel(qn=0.0)),
        "symmetry_z0": Boundary(name="symmetry_z0", model=HeatFluxModel(qn=0.0)),
        "billet_outer_radius": Boundary(
            name="billet_outer_radius",
            model=HeatConvectionRadiationModel(
                h=params.convection_h_w_m2K,
                emissivity=params.radiation_emissivity,
                Tinf=params.lateral_external_temperature_c+273,
                Tlin0=params.initial_temperature_c+273,
            ),
        ),
        "billet_top": Boundary(
            name="billet_top",
            model=HeatConvectionRadiationModel(
                h=params.convection_h_w_m2K,
                emissivity=params.radiation_emissivity,
                Tinf=params.end_external_temperature_c+273,
                Tlin0=params.initial_temperature_c+273,
            ),
        ),
    }

    for bc in thermal_boundaries.values():
        geom_problem.add_boundary(bc)

    geom_problem.set_boundary_definition_segment(
        geom.named_lines["axis"].selection_point(),
        thermal_boundaries["axis"],
    )
    geom_problem.set_boundary_definition_segment(
        geom.named_lines["symmetry_z0"].selection_point(),
        thermal_boundaries["symmetry_z0"],
    )
    geom_problem.set_boundary_definition_segment(
        geom.named_lines["billet_outer_radius"].selection_point(),
        thermal_boundaries["billet_outer_radius"],
    )
    geom_problem.set_boundary_definition_segment(
        geom.named_lines["billet_top"].selection_point(),
        thermal_boundaries["billet_top"],
    )

    def make_thermal_model():
        return TemperatureDependentThermalModel(
            Tax_lambda=TEAM36_LAMBDA_T_C,
            lambdaval=TEAM36_LAMBDA_W_MK,
            Tax_cp=TEAM36_CP_T_C,
            cpval=TEAM36_CP_J_KGK,
            rho=params.steel_density_kg_m3,
            temperature_unit="K",
        )

    billet_core_heat = HeatMaterial(
        material_name="billet_core",
        constitutive_model=make_thermal_model(),
        q=0.0,
        mesh_size=params.effective_heat_billet_core_mesh_size_cm,
    )

    billet_shell_heat = HeatMaterial(
        material_name="billet_shell",
        constitutive_model=make_thermal_model(),
        q=0.0,
        mesh_size=params.effective_heat_billet_shell_mesh_size_cm,
    )

    for mat in (billet_core_heat, billet_shell_heat):
        geom_problem.add_material(mat)

    # Core block.
    geom_problem.define_block_label(
        Node(
            0.5 * params.billet_core_radius_cm,
            0.5 * params.billet_core_half_length_cm,
        ),
        billet_core_heat,
    )

    # L-shaped shell.  The internal split creates three shell faces:
    # radial shell, top shell, and the corner overlap face.
    geom_problem.define_block_label(
        Node(
            0.5 * (params.billet_core_radius_cm + params.billet_radius_cm),
            0.5 * params.billet_core_half_length_cm,
        ),
        billet_shell_heat,
    )
    geom_problem.define_block_label(
        Node(
            0.5 * params.billet_core_radius_cm,
            0.5 * (params.billet_core_half_length_cm + params.half_length_cm),
        ),
        billet_shell_heat,
    )
    geom_problem.define_block_label(
        Node(
            0.5 * (params.billet_core_radius_cm + params.billet_radius_cm),
            0.5 * (params.billet_core_half_length_cm + params.half_length_cm),
        ),
        billet_shell_heat,
    )

    if create_mesh:
        geom_problem.create_skfem_mesh(verbose=verbose)

    heat_problem = HeatProblem(
        geom_problem,
        materials={
            "billet_core": billet_core_heat,
            "billet_shell": billet_shell_heat,
        },
        boundaries=geom_problem.boundaries,
        precision=params.precision,
        dtype=np.float64,
    )
    heat_problem.fields["T"] = params.initial_temperature_k

    return heat_problem, geom, thermal_boundaries


def build_team36_problems(
    params: Optional[Team36Parameters] = None,
    *,
    create_mesh=True,
    verbose=1,
    plot_geometry=True,
):
    """Build both TEAM36 problem containers."""
    params = params or Team36Parameters()

    em_problem, em_geom, magnetic_boundaries = build_team36_em_problem(
        params,
        create_mesh=create_mesh,
        verbose=verbose,
    )
    heat_problem, heat_geom, thermal_boundaries = build_team36_heat_problem(
        params,
        create_mesh=create_mesh,
        verbose=verbose,
    )

    if plot_geometry:
        plot_geometry_wire(
            em_geom,
            title="TEAM36 EM geometry: half billet + half inductor + air",
            save_path="team36_em_geometry.png",
        )
        plot_geometry_wire(
            heat_geom,
            title="TEAM36 thermal geometry: half billet core/shell",
            save_path="team36_heat_geometry.png",
        )

        if create_mesh:
            plot_problem_mesh(em_problem, title="TEAM36 EM mesh", save_path="team36_em_mesh.png")
            plot_problem_mesh(heat_problem, title="TEAM36 heat mesh", save_path="team36_heat_mesh.png")

    return Team36Setup(
        params=params,
        em_problem=em_problem,
        heat_problem=heat_problem,
        em_geometry=em_geom,
        heat_geometry=heat_geom,
        magnetic_boundaries=magnetic_boundaries,
        thermal_boundaries=thermal_boundaries,
    )


# -----------------------------------------------------------------------------
# EM -> heat-source coupling
# -----------------------------------------------------------------------------

















def magnetic_material_runtime_value(problem, material_name: str, key: str, default=0.0):
    mat = problem.materials[material_name]
    return problem.material_runtime.get(material_name, {}).get(
        key,
        getattr(mat, key, default),
    )


def compute_eddy_heat_density_on_em_mesh(
    em_problem,
    u_em,
    *,
    material_name=None,
    material_names=None,
    omega=None,
    phasor_convention="rms",
    gradV=None,
):
    """Compute elementwise eddy heat density q [W/m^3] on the EM mesh.

    Frequency-domain formulation:

        E = -j*omega*A - gradV
        q = sigma*abs(E)^2       for RMS phasors
        q = 0.5*sigma*abs(E)^2   for peak phasors

    The returned array has length n_em_elements and is zero outside the
    selected material regions.
    """
    if material_names is None:
        if material_name is None:
            material_names = ("billet_core", "billet_shell")
        elif isinstance(material_name, str):
            material_names = (material_name,)
        else:
            material_names = tuple(material_name)
    elif isinstance(material_names, str):
        material_names = (material_names,)
    else:
        material_names = tuple(material_names)

    if omega is None:
        omega = float(em_problem.fields.get("omega", getattr(em_problem, "omega", 0.0)))

    if abs(float(omega)) < 1.0e-15:
        return np.zeros(em_problem.skmesh.t.shape[1], dtype=float)

    basis = Basis(em_problem.skmesh, em_problem.elemtype)
    q_full = np.zeros(em_problem.skmesh.t.shape[1], dtype=float)

    convention = str(phasor_convention).lower()
    if convention == "rms":
        factor = 1.0
    elif convention == "peak":
        factor = 0.5
    else:
        raise ValueError("phasor_convention must be 'rms' or 'peak'.")

    for mat_name in material_names:
        elems = subdomain_elements(em_problem, mat_name)
        centers = element_centers(em_problem.skmesh)[:, elems]

        P_A = basis.probes(centers)
        A_centers = np.asarray(P_A @ np.asarray(u_em).reshape(-1)).reshape(-1)

        sigma_raw = magnetic_material_runtime_value(em_problem, mat_name, "Sigma", 0.0)
        sigma = localize_element_array(em_problem, mat_name, sigma_raw, default=0.0)

        if gradV is None:
            gradV_local = magnetic_material_runtime_value(em_problem, mat_name, "gradV", 0.0)

            mat = em_problem.materials[mat_name]
            circuit_name = getattr(mat, "circuit", None)

            if circuit_name is not None:
                gradV_local = getattr(em_problem, "circuit_gradV", {}).get(
                    circuit_name,
                    gradV_local,
                )
        else:
            gradV_local = gradV

        gradV_local = localize_element_array(
            em_problem,
            mat_name,
            gradV_local,
            default=0.0,
        )

        E = -1j * float(omega) * A_centers - gradV_local
        q_full[elems] = factor * sigma * np.abs(E) ** 2

    return q_full

# -----------------------------------------------------------------------------
# TEAM36 z=0 radial profile postprocessor
# -----------------------------------------------------------------------------

def _probe_nodal_field_si(problem, u, points_si):
    """Evaluate a nodal FE field at SI-coordinate probe points."""
    basis = Basis(problem.skmesh, problem.elemtype)
    P = basis.probes(np.asarray(points_si, dtype=float))
    return np.asarray(P @ np.asarray(u).reshape(-1)).reshape(-1)


def _safe_z0_profile_points_si(params: Team36Parameters, n_points=None):
    """Return safe probe points along z=0 inside the billet.

    Reported coordinate:
        rho_cm in [0, billet_radius_cm]

    Actual probe coordinate:
        r is clipped away from r=0 and r=R,
        z is shifted slightly above z=0,

    so scikit-fem's element finder does not fail exactly on boundaries.
    """
    unit = get_si(LengthUnit.CENTIMETERS)

    if n_points is None:
        n_points = int(getattr(params, "z0_profile_points", 301))

    rho_cm = np.linspace(0.0, params.billet_radius_cm, int(n_points))

    R_m = params.billet_radius_cm * unit
    H_m = params.half_length_cm * unit

    eps_m = max(1.0e-12, 1.0e-9 * max(R_m, H_m, 1.0))

    r_m = np.clip(rho_cm * unit, eps_m, R_m - eps_m)
    z_m = np.full_like(r_m, eps_m)

    return rho_cm, r_m, z_m, eps_m, R_m, H_m, unit


def _team36_profile_material_model(em_problem):
    """Pick the TEAM36 magnetic material model used for mu_r(B,T)."""
    for name in ("billet_shell", "billet_core", "billet"):
        if name in em_problem.materials:
            return em_problem.materials[name].constitutive_model

    raise KeyError(
        "No billet magnetic material found. Expected one of: "
        "'billet_shell', 'billet_core', 'billet'."
    )


def sample_team36_z0_profile(
    *,
    coupler: "Team36WeakHeatSourceCoupler",
    T_heat,
    u_em,
    time_s: float,
    n_points=None,
    P_em_W=None,
    P_heat_W=None,
):
    """Sample T, mu_r and induced current density along z=0 inside the billet.

    The axisymmetric unknown is Aphi(r,z).

    Magnetic field:
        B_r = -dAphi/dz
        B_z = dAphi/dr + Aphi/r

    Induced current density magnitude:
        J_ind = sigma * abs(-j*omega*Aphi - gradV)

    In this TEAM36 current-driven billet model gradV is zero in the billet.
    """
    params = coupler.params
    em_problem = coupler.em_problem
    heat_problem = coupler.heat_problem

    rho_cm, r_m, z_m, eps_m, R_m, H_m, unit = _safe_z0_profile_points_si(
        params,
        n_points=n_points,
    )

    points = np.vstack([r_m, z_m])

    # Temperature from the thermal mesh.
    T_k = np.real(_probe_nodal_field_si(heat_problem, T_heat, points))
    T_c = T_k - 273.15

    # Aphi from the EM mesh.
    A0 = _probe_nodal_field_si(em_problem, u_em, points)

    # Finite-difference step for B reconstruction.
    shell_h_cm = getattr(params, "effective_em_billet_shell_mesh_size_cm", 0.05)
    fd_step_m = 0.25 * float(shell_h_cm) * unit
    fd_step_m = max(fd_step_m, 10.0 * eps_m)
    fd_step_m = min(fd_step_m, 0.05 * R_m, 0.05 * H_m)

    # One-sided derivative from the symmetry plane into the domain.
    z_plus = np.minimum(z_m + fd_step_m, H_m - eps_m)
    A_z_plus = _probe_nodal_field_si(
        em_problem,
        u_em,
        np.vstack([r_m, z_plus]),
    )
    dA_dz = (A_z_plus - A0) / np.maximum(z_plus - z_m, eps_m)

    # Radial derivative: central inside, one-sided near r=0 and r=R.
    r_minus = np.maximum(r_m - fd_step_m, eps_m)
    r_plus = np.minimum(r_m + fd_step_m, R_m - eps_m)

    A_r_minus = _probe_nodal_field_si(
        em_problem,
        u_em,
        np.vstack([r_minus, z_m]),
    )
    A_r_plus = _probe_nodal_field_si(
        em_problem,
        u_em,
        np.vstack([r_plus, z_m]),
    )

    dA_dr = (A_r_plus - A_r_minus) / np.maximum(r_plus - r_minus, eps_m)

    B_r = -dA_dz
    B_z = dA_dr + A0 / np.maximum(r_m, eps_m)

    # On the axis: if Aphi ~= a*r, then Bz = dA/dr + A/r ~= 2a.
    near_axis = r_m <= 2.0 * fd_step_m
    if np.any(near_axis):
        B_z[near_axis] = 2.0 * dA_dr[near_axis]

    Bmag = np.sqrt(np.abs(B_r) ** 2 + np.abs(B_z) ** 2)

    sigma = steel_sigma_from_temperature_k(T_k)

    omega = float(
        getattr(
            em_problem,
            "omega",
            2.0 * np.pi * float(params.frequency_hz),
        )
    )

    # In the present billet model gradV = 0. Keep the term explicit.
    gradV_profile = np.zeros_like(A0, dtype=complex)
    Ephi = -1j * omega * A0 - gradV_profile
    Jind_abs = sigma * np.abs(Ephi)

    mat_model = _team36_profile_material_model(em_problem)
    nu = mat_model.reluctivity(
        n_elements=len(Bmag),
        Bmag=np.asarray(Bmag, dtype=float),
        T=np.asarray(T_k, dtype=float),
    )
    mu_r = 1.0 / (MU0 * np.asarray(np.real(nu), dtype=float))

    if P_em_W is None:
        P_em_W = coupler.last_power_em_w

    if P_heat_W is None:
        P_heat_W = coupler.last_power_heat_w

    return Team36Z0Profile(
        time_s=float(time_s),
        rho_cm=np.asarray(rho_cm, dtype=float),
        T_C=np.asarray(T_c, dtype=float),
        mu_r=np.asarray(mu_r, dtype=float),
        Jind_abs_A_m2=np.asarray(Jind_abs, dtype=float),
        Bmag_T=np.asarray(Bmag, dtype=float),
        Aphi_abs=np.asarray(np.abs(A0), dtype=float),
        sigma_S_m=np.asarray(sigma, dtype=float),
        P_em_W=float(P_em_W),
        P_heat_W=float(P_heat_W),
    )


def export_team36_z0_profiles_csv(
    profiles: list[Team36Z0Profile],
    path="team36_z0_profiles.csv",
):
    """Save all z=0 profiles into one long-format CSV file."""
    if profiles is None or len(profiles) == 0:
        return None

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)

        writer.writerow([
            "time_s",
            "rho_cm",
            "T_C",
            "mu_r",
            "Jind_abs_A_m2",
            "Bmag_T",
            "Aphi_abs",
            "sigma_S_m",
            "P_em_W",
            "P_heat_W",
        ])

        for prof in profiles:
            for i in range(len(prof.rho_cm)):
                writer.writerow([
                    prof.time_s,
                    prof.rho_cm[i],
                    prof.T_C[i],
                    prof.mu_r[i],
                    prof.Jind_abs_A_m2[i],
                    prof.Bmag_T[i],
                    prof.Aphi_abs[i],
                    prof.sigma_S_m[i],
                    prof.P_em_W,
                    prof.P_heat_W,
                ])

    return str(path)

class CachedHeatSource:
    """Callable heat-source container usable as HeatMaterial.q."""

    def __init__(self, q_initial):
        self.q_current = np.asarray(q_initial, dtype=float).reshape(-1)

    def set(self, q_new):
        self.q_current = np.asarray(q_new, dtype=float).reshape(-1)

    def __call__(self, *args, **kwargs):
        return self.q_current


class Team36WeakHeatSourceCoupler:
    """Weak one-way EM -> heat source coupling for TEAM36.

    v3 improvement:
        the EM solver is warm-started from the previous EM solution.
    """

    def __init__(
        self,
        *,
        em_problem,
        heat_problem,
        params: Team36Parameters,
        em_materials=None,
        em_material=None,
        heat_materials=None,
        heat_material=None,
        phasor_convention="rms",
        conserve_power=True,
        em_solver_factory: Optional[Callable] = None,
    ):
        self.em_problem = em_problem
        self.heat_problem = heat_problem
        self.params = params

        if em_materials is None:
            if em_material is None:
                em_materials = ("billet_core", "billet_shell")
            elif isinstance(em_material, str):
                em_materials = (em_material,)
            else:
                em_materials = tuple(em_material)
        elif isinstance(em_materials, str):
            em_materials = (em_materials,)
        else:
            em_materials = tuple(em_materials)

        if heat_materials is None:
            if heat_material is None:
                heat_materials = ("billet_core", "billet_shell")
            elif isinstance(heat_material, str):
                heat_materials = (heat_material,)
            else:
                heat_materials = tuple(heat_material)
        elif isinstance(heat_materials, str):
            heat_materials = (heat_materials,)
        else:
            heat_materials = tuple(heat_materials)

        self.em_materials = tuple(em_materials)
        self.heat_materials = tuple(heat_materials)
        self.phasor_convention = phasor_convention
        self.conserve_power = bool(conserve_power)

        self.em_elems_by_material = {
            mat_name: subdomain_elements(em_problem, mat_name)
            for mat_name in self.em_materials
        }
        self.em_elems = np.concatenate(
            [self.em_elems_by_material[name] for name in self.em_materials]
        )

        self.heat_elems_by_material = {
            mat_name: subdomain_elements(heat_problem, mat_name)
            for mat_name in self.heat_materials
        }
        self.heat_elems = np.concatenate(
            [self.heat_elems_by_material[name] for name in self.heat_materials]
        )

        self.T_heat_to_em_billet = NodalFieldToSelectedElementCenters(
            src_problem=heat_problem,
            dst_problem=em_problem,
            dst_elements=self.em_elems,
        )

        self.q_em_to_heat = ElementwiseP0ToElementCenters(
            src_mesh=em_problem.skmesh,
            dst_mesh=heat_problem.skmesh,
            dst_elements=self.heat_elems,
            src_elements=self.em_elems,
            allow_nearest_fallback=False,
        )

        self.em_solver_factory = em_solver_factory or self._default_em_solver_factory

        self.last_u_em = None
        self.last_q_em_full = None
        self.last_q_heat_full = None
        self.last_power_em_w = None
        self.last_power_heat_w = None

        # EM field recomputed after the thermal solve, for diagnostic profiles.
        # This is not used as the heat source of the already completed step.
        self.last_post_u_em = None
        self.last_post_q_em_full = None
        self.last_post_power_em_w = None

    def _default_em_solver_factory(self):
        return Solver(
            self.em_problem,
            omega=getattr(self.em_problem, "omega", 0.0),
            max_iter=self.params.em_max_iter,
            relaxation=self.params.em_relaxation,
            adaptive_relaxation=True,
            initial_solution=self.last_u_em,
        )

    def update_em_temperature_and_sigma(self, T_heat_prev):
        T_em_local_all = self.T_heat_to_em_billet(T_heat_prev)

        n_em = self.em_problem.skmesh.t.shape[1]
        T0 = float(np.mean(np.asarray(T_heat_prev, dtype=float)))

        T_em_full = np.full(n_em, T0, dtype=float)
        T_em_full[self.em_elems] = T_em_local_all

        sigma_local_all = steel_sigma_from_temperature_k(T_em_local_all)
        sigma_full = np.zeros(n_em, dtype=float)
        sigma_full[self.em_elems] = sigma_local_all

        self.em_problem.fields["T"] = T_em_full

        offset = 0
        for mat_name in self.em_materials:
            elems = self.em_elems_by_material[mat_name]
            n = elems.size
            self.em_problem.materials[mat_name].Sigma = sigma_local_all[offset:offset + n]
            offset += n

        return T_em_full, sigma_full

    def solve_em(self):
        solver = self.em_solver_factory()

        # If a custom factory is used and it did not pass initial_solution,
        # still warm-start the solver whenever possible.
        if self.last_u_em is not None and getattr(solver, "initial_solution", None) is None:
            solver.initial_solution = self.last_u_em

        u_em = solver.solve()
        self.last_u_em = np.asarray(u_em).copy()
        return u_em

    def compute_q_heat(self, T_heat_prev):
        self.update_em_temperature_and_sigma(T_heat_prev)
        u_em = self.solve_em()

        q_em_full = compute_eddy_heat_density_on_em_mesh(
            self.em_problem,
            u_em,
            material_names=self.em_materials,
            omega=getattr(self.em_problem, "omega", 0.0),
            phasor_convention=self.phasor_convention,
        )

        q_heat_local = self.q_em_to_heat(q_em_full)

        q_heat_full = np.zeros(self.heat_problem.skmesh.t.shape[1], dtype=float)
        q_heat_full[self.heat_elems] = q_heat_local

        if self.conserve_power:
            em_meas = element_measures(self.em_problem)
            heat_meas = element_measures(self.heat_problem)

            P_em = float(np.sum(q_em_full * em_meas))
            P_heat = float(np.sum(q_heat_full * heat_meas))

            if abs(P_heat) > 1.0e-30:
                q_heat_full *= P_em / P_heat
                P_heat = float(np.sum(q_heat_full * heat_meas))

            self.last_power_em_w = P_em
            self.last_power_heat_w = P_heat

        self.last_q_em_full = q_em_full
        self.last_q_heat_full = q_heat_full

        return q_heat_full

    def recompute_em_for_temperature(self, T_heat_current):
        """Recompute the EM solution from the current thermal state.

        This is a diagnostic/postprocessing EM solve.

        It is intentionally separate from compute_q_heat(...), because the heat
        source of the current thermal step has already been computed from T_prev.

        The returned EM field and power are consistent with T_heat_current.
        """
        self.update_em_temperature_and_sigma(T_heat_current)
        u_em = self.solve_em()

        q_em_full = compute_eddy_heat_density_on_em_mesh(
            self.em_problem,
            u_em,
            material_names=self.em_materials,
            omega=getattr(self.em_problem, "omega", 0.0),
            phasor_convention=self.phasor_convention,
        )

        em_meas = element_measures(self.em_problem)
        P_em = float(np.sum(q_em_full * em_meas))

        self.last_post_u_em = np.asarray(u_em).copy()
        self.last_post_q_em_full = q_em_full
        self.last_post_power_em_w = P_em

        return u_em, q_em_full, P_em
def solve_weakly_coupled_heat_steps(
    *,
    heat_solver: Solver,
    coupler: Team36WeakHeatSourceCoupler,
    q_provider: CachedHeatSource,
    T0,
    verbose=True,
    z0_profile_points=301,
):
    """Manual heat time loop with EM-derived heat source and z=0 profiles."""
    T_prev = np.asarray(T0, dtype=float).reshape(-1)
    T_hist = [T_prev.copy()]
    q_hist = []
    z0_profiles = []

    for k in range(1, heat_solver.n_steps):
        time_s = float(heat_solver.steps[k])

        q_heat = coupler.compute_q_heat(T_prev)
        q_provider.set(q_heat)

        T_new = heat_solver.solve_step(
            k,
            u_prev=T_prev,
            transient=True,
        )

        T_new = np.asarray(T_new, dtype=float).copy()
        T_hist.append(T_new)
        q_hist.append(q_heat.copy())

        # Diagnostic recomputation:
        # The heat step used q(T_prev), but the reported z=0 profile should belong
        # to the new thermal state T_new.  Therefore recompute the EM solution here.
        u_profile, q_em_profile, P_em_profile = coupler.recompute_em_for_temperature(T_new)

        z0_profile = sample_team36_z0_profile(
            coupler=coupler,
            T_heat=T_new,
            u_em=u_profile,
            time_s=time_s,
            n_points=z0_profile_points,
            P_em_W=P_em_profile,
            P_heat_W=coupler.last_power_heat_w,
        )
        z0_profiles.append(z0_profile)

        T_prev = T_new

        if verbose:
            Tmin_c = float(np.min(T_new) - 273.15)
            Tmax_c = float(np.max(T_new) - 273.15)

            z0_Tmin = float(np.min(z0_profile.T_C))
            z0_Tmax = float(np.max(z0_profile.T_C))

            z0_murmin = float(np.min(z0_profile.mu_r))
            z0_murmax = float(np.max(z0_profile.mu_r))

            z0_Jmin = float(np.min(z0_profile.Jind_abs_A_m2))
            z0_Jmax = float(np.max(z0_profile.Jind_abs_A_m2))

            P_em = float(z0_profile.P_em_W)
            P_heat = float(z0_profile.P_heat_W)

            print(
                f"[TH step {k:04d}/{heat_solver.n_steps - 1:04d}] "
                f"t={time_s:.3f} s, "
                f"Tmin={Tmin_c:.2f} degC, Tmax={Tmax_c:.2f} degC, "
                f"z0_Tmin={z0_Tmin:.2f} degC, z0_Tmax={z0_Tmax:.2f} degC, "
                f"z0_murmin={z0_murmin:.6g}, z0_murmax={z0_murmax:.6g}, "
                f"z0_Jmin={z0_Jmin:.6g} A/m2, "
                f"z0_Jmax={z0_Jmax:.6g} A/m2, "
                f"P_em={P_em:.6g} W, P_heat={P_heat:.6g} W"
            )

    heat_solver.solutions = T_hist
    heat_solver.solution = T_hist[-1]

    return T_hist, q_hist, z0_profiles


# -----------------------------------------------------------------------------
# GIF output
# -----------------------------------------------------------------------------

def save_temperature_gif_from_visu(
    heat_problem,
    T_hist,
    times,
    *,
    save_path="team36_temperature.gif",
    fps=8,
    interval=150,
    in_celsius=True,
):
    """Save transient temperature animation using scikit_femm.visualization."""
    try:
        from scikit_femm.visualization import animate_temperature_history
    except ImportError as exc:
        raise ImportError(
            "scikit_femm.visualization.animate_temperature_history is not available. "
            "Add the previously generated visu temperature animation snippet "
            "to the migrated visualization package first."
        ) from exc

    fig, ax, anim = animate_temperature_history(
        heat_problem,
        T_hist,
        times=times,
        save_path=save_path,
        interval=interval,
        fps=fps,
        title_prefix="TEAM36 heat-up",
        in_celsius=in_celsius,
    )

    return fig, ax, anim


# -----------------------------------------------------------------------------
# Complete coupled run
# -----------------------------------------------------------------------------

def run_team36_weak_coupled(
    params: Optional[Team36Parameters] = None,
    *,
    create_mesh=True,
    verbose_mesh=1,
    plot_geometry=True,
    save_gif=True,
    gif_path="team36_temperature.gif",
    gif_fps=8,
    verbose_steps=True,
    save_z0_profile_csv=True,
    z0_profile_csv_path="team36_z0_profiles.csv",
    z0_profile_points=301,
):
    """Build and run the weakly coupled TEAM36 model."""
    params = params or Team36Parameters()

    setup = build_team36_problems(
        params,
        create_mesh=create_mesh,
        verbose=verbose_mesh,
        plot_geometry=plot_geometry,
    )

    heat_problem = setup.heat_problem
    em_problem = setup.em_problem

    basis_h = Basis(heat_problem.skmesh, heat_problem.elemtype)
    T0 = np.full(basis_h.N, params.initial_temperature_k, dtype=float)

    q0 = np.zeros(heat_problem.skmesh.t.shape[1], dtype=float)
    q_provider = CachedHeatSource(q0)

    # Important: set q_provider before constructing the heat solver, because
    # Solver snapshots material runtime inputs during __init__.
    for mat_name in ("billet_core", "billet_shell"):
        heat_problem.materials[mat_name].q = q_provider

    times = np.linspace(0.0, params.thermal_duration_s, params.thermal_steps)

    heat_solver = Solver(
        heat_problem,
        times=times,
        initial_solution=T0,
        max_iter=params.heat_max_iter,
        relaxation=params.heat_relaxation,
        adaptive_relaxation=True,
    )

    coupler = Team36WeakHeatSourceCoupler(
        em_problem=em_problem,
        heat_problem=heat_problem,
        params=params,
        em_materials=("billet_core", "billet_shell"),
        heat_materials=None,
        heat_material=None,
        phasor_convention="rms",
        conserve_power=True,
    )

    T_hist, q_hist, z0_profiles = solve_weakly_coupled_heat_steps(
        heat_solver=heat_solver,
        coupler=coupler,
        q_provider=q_provider,
        T0=T0,
        verbose=verbose_steps,
        z0_profile_points=z0_profile_points,
    )

    saved_z0_csv = None
    if save_z0_profile_csv:
        saved_z0_csv = export_team36_z0_profiles_csv(
            z0_profiles,
            path=z0_profile_csv_path,
        )
        print(f"Saved z=0 profile CSV: {saved_z0_csv}")

    saved_gif = None

    if save_gif:
        save_temperature_gif_from_visu(
            heat_problem,
            T_hist,
            times,
            save_path=gif_path,
            fps=gif_fps,
            interval=150,
            in_celsius=True,
        )
        saved_gif = gif_path

    return Team36CoupledResult(
        setup=setup,
        times=times,
        T_hist=T_hist,
        q_hist=q_hist,
        coupler=coupler,
        heat_solver=heat_solver,
        gif_path=saved_gif,
        z0_profiles=z0_profiles,
        z0_profile_csv_path=saved_z0_csv,
    )


if __name__ == "__main__":
    result = run_team36_weak_coupled(
        Team36Parameters(),
        create_mesh=True,
        verbose_mesh=1,
        plot_geometry=True,
        save_gif=True,
        gif_path="team36_temperature.gif",
        gif_fps=8,
        verbose_steps=True,
    )

    print("TEAM36 weakly coupled run finished.")
    print(f"TEAM36 table-based min skin depth [mm]: {10.0 * result.setup.params.min_skin_depth_cm:.6g}")
    print(f"EM billet shell thickness [mm]: {10.0 * result.setup.params.billet_shell_thickness_cm:.6g}")
    print(f"EM billet shell mesh size [mm]: {10.0 * result.setup.params.effective_em_billet_shell_mesh_size_cm:.6g}")
    print(f"Heat billet core mesh size [mm]: {10.0 * result.setup.params.effective_heat_billet_core_mesh_size_cm:.6g}")
    print(f"Heat billet shell mesh size [mm]: {10.0 * result.setup.params.effective_heat_billet_shell_mesh_size_cm:.6g}")
    print(f"q_em -> q_heat transfer mode: {result.coupler.q_em_to_heat.transfer_mode}")
    print(f"Final min T [degC]: {np.min(result.T_hist[-1]) - 273.15:.6g}")
    print(f"Final max T [degC]: {np.max(result.T_hist[-1]) - 273.15:.6g}")
    print(f"Last EM power [W]: {result.coupler.last_power_em_w:.6g}")
    print(f"Last heat power [W]: {result.coupler.last_power_heat_w:.6g}")

    if result.gif_path is not None:
        print(f"Saved GIF: {result.gif_path}")

    plt.show()
