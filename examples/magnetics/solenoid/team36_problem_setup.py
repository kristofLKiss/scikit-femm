"""TEAM Workshop Problem 36 problem setup.

This example imports the migrated scikit_femm package.

It builds two independent scikit-fem/FEMM-like problem containers:

1) Electromagnetic eddy-current problem on the full axisymmetric domain:
   half billet + half inductor + surrounding air.

2) Thermal problem on the half billet only, with convection+radiation on
   the billet surface.

No EM-TH coupling loop is implemented here yet.  The returned objects are the
starting point for the next step: projecting EM losses to the thermal mesh and
feeding temperature-dependent material fields back to the EM solve.
"""

from __future__ import annotations

from dataclasses import dataclass
from types import MethodType
from typing import Any, Optional
import inspect

import matplotlib.pyplot as plt
import numpy as np

from skfem import Basis, FacetBasis, ElementTriP1, ElementTriP2, ElementTriP3, ElementTriP4

from scikit_femm.geometry.primitives import Geometry, Line, Node
from scikit_femm.core.general import Boundary, BoundaryModel, FemmFields, LengthUnit, AnalysisDomain
from scikit_femm.mesh.problem import skFemProblem, get_si
from scikit_femm.physics.magnetic import (
    MagneticProblem,
    MagneticMaterial,
    MagneticDirichletModel,
    LinearIsotropicModel,
    Team36TemperatureMagneticModel,
)
from scikit_femm.physics.thermal import (
    HeatMaterial,
    HeatProblem,
    HeatFluxModel,
    TemperatureDependentThermalModel,
    HeatConvectionRadiationModel
)

MU0 = 4.0 * np.pi * 1e-7



# -----------------------------------------------------------------------------
# TEAM36 tabulated data
# -----------------------------------------------------------------------------

TEAM36_H_TABLE = np.array([
    0.0,
    500.0,
    1000.0,
    1500.0,
    2000.0,
    2500.0,
    3000.0,
    4000.0,
    8000.0,
    15900.0,
    23900.0,
    39900.0,
    79700.0,
    159400.0,
    239100.0,
    318800.0,
    358700.0,
    398500.0,
    477000.0,
    557000.0,
], dtype=float)

TEAM36_MU20_TABLE = np.array([
    0.0,
    350.0,
    500.0,
    600.0,
    525.0,
    450.0,
    390.0,
    305.0,
    164.0,
    89.2,
    62.3,
    39.7,
    21.0,
    11.1,
    7.80,
    6.10,
    5.50,
    5.10,
    4.40,
    3.90,
], dtype=float)

TEAM36_RHOEL_T_C = np.array([
    0.0, 100.0, 200.0, 300.0, 400.0, 500.0, 600.0, 700.0,
    800.0, 900.0, 1000.0, 1100.0, 1200.0, 1400.0, 1470.0, 1500.0,
], dtype=float)

TEAM36_RHOEL_OHM_M = np.array([
    1.77e-7, 2.38e-7, 3.12e-7, 4.00e-7, 5.10e-7, 6.35e-7, 7.55e-7, 9.50e-6,
    1.11e-6, 1.16e-6, 1.19e-6, 1.22e-6, 1.24e-6, 1.25e-6, 1.30e-6, 1.30e-6,
], dtype=float)

TEAM36_LAMBDA_T_C = np.array([
    0.0, 100.0, 200.0, 300.0, 400.0, 500.0, 600.0, 700.0, 750.0,
    800.0, 900.0, 1000.0, 1100.0, 1200.0, 1400.0, 1470.0, 1800.0,
], dtype=float)

TEAM36_LAMBDA_W_MK = np.array([
    48.1, 48.1, 46.5, 44.0, 41.0, 38.5, 36.0, 31.4, 28.5,
    26.7, 25.9, 26.7, 28.0, 29.8, 35.0, 39.0, 39.0,
], dtype=float)

TEAM36_CP_T_C = np.array([
    0.0, 50.0, 100.0, 200.0, 300.0, 400.0, 500.0, 600.0,
    650.0, 700.0, 710.0, 720.0, 730.0, 747.0, 760.0, 770.0,
    775.0, 780.0, 785.0, 787.0, 790.0, 800.0, 850.0, 900.0,
    1000.0, 1100.0, 1200.0, 1300.0, 1302.0, 1304.0, 1306.0, 1308.0,
    1310.0, 1312.0, 1314.0, 1316.0, 1318.0, 1320.0, 1322.0, 1324.0,
    1326.0, 1328.0, 1330.0, 1332.0, 1334.0, 1336.0, 1338.0, 1340.0,
    1342.0, 1344.0, 1346.0, 1348.0, 1350.0, 1352.0, 1354.0, 1356.0,
    1358.0, 1360.0, 1362.0, 1364.0, 1366.0, 1368.0, 1370.0, 1372.0,
    1374.0, 1376.0, 1378.0, 1380.0, 1382.0, 1384.0, 1386.0, 1388.0,
    1390.0, 1392.0, 1394.0, 1396.0, 1398.0, 1400.0, 1402.0, 1404.0,
    1406.0, 1408.0, 1410.0, 1412.0, 1414.0, 1416.0, 1418.0, 1420.0,
    1422.0, 1424.0, 1426.0, 1428.0, 1430.0, 1432.0, 1434.0, 1436.0,
    1438.0, 1440.0, 1442.0, 1444.0, 1446.0, 1448.0, 1450.0, 1452.0,
    1454.0, 1456.0, 1458.0, 1460.0, 1462.0, 1464.0, 1466.0, 1468.0,
    1470.0, 1472.0, 1474.0, 1476.0, 1478.0, 1480.0, 1482.0, 1484.0,
    1486.0, 1488.0, 1490.0, 1492.0, 1494.0, 1496.0, 1498.0, 1500.0,
    1600.0, 1700.0, 1800.0,
], dtype=float)

TEAM36_CP_J_KGK = np.array([
    481.06, 486.09, 494.04, 522.93, 561.03, 599.13, 669.89, 720.13,
    749.86, 808.89, 870.02, 919.84, 1170.0, 1470.0, 1620.2, 1699.8,
    1660.2, 1630.7, 1589.7, 1520.7, 1459.7, 1353.0, 979.40, 766.15,
    658.02, 655.97, 661.93, 709.69, 709.72, 709.75, 709.78, 709.81,
    709.85, 709.89, 709.93, 709.99, 710.05, 710.12, 710.21, 710.33,
    710.48, 710.68, 710.93, 711.27, 711.72, 712.30, 713.07, 714.07,
    715.37, 717.05, 719.21, 721.98, 725.49, 729.92, 735.47, 742.39,
    750.94, 761.45, 774.26, 789.77, 808.42, 830.68, 857.04, 888.05,
    924.25, 966.18, 1014.4, 1069.4, 1131.6, 1201.5, 1279.3, 1365.3,
    1459.5, 1561.7, 1671.8, 1789.1, 1913.0, 2042.6, 2176.8, 2314.3,
    2453.4, 2592.5, 2729.7, 2863.1, 2990.8, 3110.5, 3220.5, 3318.7,
    3403.6, 3473.4, 3527.0, 3563.3, 3581.6, 3581.6, 3563.4, 3527.1,
    3473.6, 3403.8, 3319.1, 3220.9, 3111.0, 2991.2, 2863.7, 2730.3,
    2593.1, 2454.1, 2315.0, 2177.6, 2043.5, 1913.9, 1790.1, 1672.8,
    1562.8, 1460.6, 1366.5, 1280.6, 1202.8, 1133.0, 1070.8, 1015.9,
    967.70, 925.83, 889.69, 858.73, 832.42, 810.22, 791.63, 776.17,
    820.00, 890.11, 900.16,
], dtype=float)


def steel_sigma_from_temperature_c(T_c: Any) -> np.ndarray:
    rho = np.interp(np.asarray(T_c, dtype=float), TEAM36_RHOEL_T_C, TEAM36_RHOEL_OHM_M)
    return 1.0 / rho


def steel_lambda_from_temperature_c(T_c: Any) -> np.ndarray:
    return np.interp(np.asarray(T_c, dtype=float), TEAM36_LAMBDA_T_C, TEAM36_LAMBDA_W_MK)


def steel_cp_from_temperature_c(T_c: Any) -> np.ndarray:
    return np.interp(np.asarray(T_c, dtype=float), TEAM36_CP_T_C, TEAM36_CP_J_KGK)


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

    turn_count_half: int = 10

    # Air box, cm.  Chosen large enough to keep far-field Dirichlet away from
    # the billet/coil region; tune later if needed.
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

    # Mesh sizes in cm.
    em_billet_mesh_size_cm: float = 0.25
    em_copper_mesh_size_cm: float = 0.35
    em_air_mesh_size_cm: float = 2.0
    heat_billet_mesh_size_cm: float = 0.5

    precision: float = 1e-8
    polyord: int = 1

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
    def turn_gap_cm(self) -> float:
        if self.turn_count_half <= 1:
            return 0.0
        free = self.half_length_cm - self.turn_count_half * self.turn_axial_length_cm
        if free < 0.0:
            raise ValueError("turn_count_half and turn_axial_length_cm exceed half coil length.")
        return free / (self.turn_count_half - 1)




def element_from_polyord(polyord: int):
    return {
        1: ElementTriP1(),
        2: ElementTriP2(),
        3: ElementTriP3(),
        4: ElementTriP4(),
    }.get(int(polyord), ElementTriP1())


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
    """Half-axisymmetric EM geometry: air + billet + copper turns."""
    geo = Geometry()
    named: dict[str, Line] = {}
    centers: list[Node] = []

    # Outer air box: r in [0, R_air], z in [0, z_air].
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

    # Billet material interfaces.  The axis and z=0 symmetry plane already
    # exist as outer-air lines; do not duplicate those coincident curves.
    add_rectangle_boundary(
        geo,
        named,
        "billet",
        0.0,
        0.0,
        params.billet_radius_cm,
        params.half_length_cm,
        bottom=False,
        left=False,
    )
    named["billet_outer_radius"] = named["billet_right"]
    named["billet_top"] = named["billet_top"]

    # Half coil turns from z=0 to z=h/2.  Start with half a gap so the mirror
    # plane is centered between the two middle turns.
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
    """Half-billet thermal geometry only."""
    geo = Geometry()
    named: dict[str, Line] = {}
    add_rectangle_boundary(
        geo,
        named,
        "billet",
        0.0,
        0.0,
        params.billet_radius_cm,
        params.half_length_cm,
    )
    named["axis"] = named["billet_left"]
    named["symmetry_z0"] = named["billet_bottom"]
    named["billet_outer_radius"] = named["billet_right"]
    named["billet_top"] = named["billet_top"]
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
# Heat compatibility helper for setups where heat.py was not patched yet
# -----------------------------------------------------------------------------

def make_heat_problem_nonlinear_boundary_ready(problem: HeatProblem):
    """Attach instance-level nonlinear-boundary support if the source lacks it.

    This does not modify the thermal package implementation.  It only makes the returned object
    compatible with Solver._has_nonlinear_boundaries() and with the optional
    assemble_boundaries(u_iter=...) call.
    """

    if not hasattr(problem, "has_nonlinear_boundaries"):
        def _has_nonlinear_boundaries(self):
            return any(
                bool(getattr(bc.model, "is_nonlinear", False))
                for bc in self.boundaries.values()
            )
        problem.has_nonlinear_boundaries = MethodType(_has_nonlinear_boundaries, problem)

    sig = inspect.signature(problem.assemble_boundaries)
    if "u_iter" in sig.parameters:
        return problem

    def _assemble_boundaries_with_u_iter(self, *, u_iter=None):
        basis = Basis(self.skmesh, self.elemtype)
        Kb_total = None
        rb_total = None
        D_all = []
        x = np.zeros(basis.N, dtype=self.dtype)

        for name, bc in self.boundaries.items():
            model = bc.model
            runtime = self.boundary_runtime.get(name, {})
            fields = {
                **self.fields,
                **runtime,
                "depth": self.depth,
                "geomtype": self.geomtype,
                "u_iter": u_iter,
            }

            if model.boundary_type == "probe":
                continue

            if model.boundary_type == "weak":
                fbasis = FacetBasis(self.skmesh, self.elemtype, facets=name)
                Kb, rb = model.assemble(fbasis, **fields)
                if Kb is not None:
                    Kb_total = Kb if Kb_total is None else Kb_total + Kb
                if rb is not None:
                    rb_total = rb if rb_total is None else rb_total + rb

            elif model.boundary_type == "constraint":
                dofs = basis.get_dofs(name)
                val = model.constraint_values(dofs, **fields)
                if val is None:
                    continue
                idx = dofs.all()
                x[idx] = val
                D_all.extend(idx)

            else:
                raise ValueError(
                    f"Unknown heat boundary_type={model.boundary_type!r} "
                    f"on boundary {name!r}."
                )

        D_all = np.unique(np.asarray(D_all, dtype=int)) if D_all else None
        return Kb_total, rb_total, D_all, x

    problem.assemble_boundaries = MethodType(_assemble_boundaries_with_u_iter, problem)
    return problem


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
    """Build the time-harmonic EM/eddy-current problem on full EM domain."""
    params = params or Team36Parameters()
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

    # Aphi=0 on axis and distant truncation boundaries.
    # z=0 symmetry plane remains natural: normal flux lines.
    for line_name in ("axis", "far_outer_radius", "far_top"):
        problem.set_boundary_definition_segment(
            geom.named_lines[line_name].selection_point(),
            a0,
        )

    T0_c = params.initial_temperature_c
    T0_k = params.initial_temperature_k

    billet = MagneticMaterial(
        material_name="billet",
        constitutive_model=Team36TemperatureMagneticModel(
            TEAM36_H_TABLE,
            TEAM36_MU20_TABLE,
            temperature_unit="K",
            Tc=770.0,
            C=20.0,
        ),
        Sigma=float(steel_sigma_from_temperature_c(T0_c)),
        J=0.0,
        gradV=0.0,
        mesh_size=params.em_billet_mesh_size_cm,
    )

    unit = problem.unit
    turn_area_si = (params.turn_radial_width_cm * unit) * (params.turn_axial_length_cm * unit)
    J_phi = params.current_rms_a / turn_area_si

    copper = MagneticMaterial(
        material_name="copper",
        constitutive_model=LinearIsotropicModel(mu=MU0),
        Sigma=params.copper_sigma_s_m,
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

    for mat in (billet, copper, air):
        problem.add_material(mat)

    problem.define_block_label(
        Node(0.5 * params.billet_radius_cm, 0.5 * params.half_length_cm),
        billet,
    )
    problem.define_block_label(
        Node(0.75 * params.air_radius_cm, 0.85 * params.air_zmax_cm),
        air,
    )
    for center in geom.turn_centers:
        problem.define_block_label(center, copper)

    # External field for the first uncoupled nonlinear magnetic assembly.
    # Later this will be replaced by the heat solution projected to EM elements.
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
    """Build the transient thermal problem on half billet only."""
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
                Tinf_c=params.lateral_external_temperature_c,
                Tlin0_c=params.initial_temperature_c,
            ),
        ),
        "billet_top": Boundary(
            name="billet_top",
            model=HeatConvectionRadiationModel(
                h=params.convection_h_w_m2K,
                emissivity=params.radiation_emissivity,
                Tinf_c=params.end_external_temperature_c,
                Tlin0_c=params.initial_temperature_c,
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

    thermal_model = TemperatureDependentThermalModel(
        Tax_lambda=TEAM36_LAMBDA_T_C,
        lambdaval=TEAM36_LAMBDA_W_MK,
        Tax_cp=TEAM36_CP_T_C,
        cpval=TEAM36_CP_J_KGK,
        rho=params.steel_density_kg_m3,
        temperature_unit="K",
    )

    billet_heat = HeatMaterial(
        material_name="billet",
        constitutive_model=thermal_model,
        q=0.0,
        mesh_size=params.heat_billet_mesh_size_cm,
    )

    geom_problem.add_material(billet_heat)
    geom_problem.define_block_label(
        Node(0.5 * params.billet_radius_cm, 0.5 * params.half_length_cm),
        billet_heat,
    )

    if create_mesh:
        geom_problem.create_skfem_mesh(verbose=verbose)

    heat_problem = HeatProblem(
        geom_problem,
        materials={"billet": billet_heat},
        boundaries=geom_problem.boundaries,
        precision=params.precision,
        dtype=np.float64,
    )
    heat_problem.fields["T"] = params.initial_temperature_k
    make_heat_problem_nonlinear_boundary_ready(heat_problem)

    return heat_problem, geom, thermal_boundaries


def build_team36_problems(
    params: Optional[Team36Parameters] = None,
    *,
    create_mesh=True,
    verbose=1,
    plot_geometry=True,
):
    """Build both uncoupled TEAM36 problem containers."""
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
            title="TEAM36 thermal geometry: half billet",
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


if __name__ == "__main__":
    setup = build_team36_problems(create_mesh=True, verbose=1, plot_geometry=True)

    print("TEAM36 setup created")
    print("EM materials:", list(setup.em_problem.materials.keys()))
    print("TH materials:", list(setup.heat_problem.materials.keys()))
    print("EM boundaries:", list(setup.em_problem.boundaries.keys()))
    print("TH boundaries:", list(setup.heat_problem.boundaries.keys()))
    print("Saved figures:")
    print("  team36_em_geometry.png")
    print("  team36_heat_geometry.png")
    print("  team36_em_mesh.png")
    print("  team36_heat_mesh.png")
    plt.show()
