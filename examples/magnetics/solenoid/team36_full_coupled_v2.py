"""TEAM36 coupled induction-heating example.

This example imports the migrated scikit_femm package.

It contains:
    - TEAM36 geometry generation
    - EM frequency-domain eddy-current problem on the full axisymmetric domain
    - transient thermal problem on the billet only
    - weak EM -> thermal coupling through induced heat density q [W/m^3]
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
from types import MethodType
from typing import Any, Callable, Optional
import inspect

import matplotlib.pyplot as plt
import numpy as np

from scipy.sparse import bmat, csr_matrix
from skfem import (
    Basis,
    FacetBasis,
    ElementTriP0,
    ElementTriP1,
    ElementTriP2,
    ElementTriP3,
    ElementTriP4,
    BilinearForm,
    LinearForm,
)

from scikit_femm.geometry.primitives import Geometry, Line, Node
from scikit_femm.core.general import Boundary, BoundaryModel, FemmFields, LengthUnit, AnalysisDomain
from scikit_femm.mesh.problem import skFemProblem, get_si
from scikit_femm.solvers import Solver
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
    heat_convection_lhs,
    heat_convection_rhs,
    heat_convection_lhs_axisym,
    heat_convection_rhs_axisym,
)

MU0 = 4.0 * np.pi * 1e-7
STEFAN_BOLTZMANN = 5.670374419e-8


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


def steel_sigma_from_temperature_k(T_k: Any) -> np.ndarray:
    T_c = np.asarray(T_k, dtype=float) - 273.15
    rho = np.interp(T_c, TEAM36_RHOEL_T_C, TEAM36_RHOEL_OHM_M)
    return 1.0 / rho


def steel_sigma_from_temperature_c(T_c: Any) -> np.ndarray:
    rho = np.interp(np.asarray(T_c, dtype=float), TEAM36_RHOEL_T_C, TEAM36_RHOEL_OHM_M)
    return 1.0 / rho



# -----------------------------------------------------------------------------
# Local convection+radiation weak forms
# -----------------------------------------------------------------------------

@BilinearForm
def team36_convection_radiation_lhs(u, v, w):
    Tlin = np.maximum(w.Tlin, 1.0)
    Tinf = w.Tinf
    h_rad = w.emissivity * w.sigma_sb * (Tlin + Tinf) * (Tlin**2 + Tinf**2)
    h_total = w.h + h_rad
    return w.depth * h_total * u * v


@LinearForm
def team36_convection_radiation_rhs(v, w):
    Tlin = np.maximum(w.Tlin, 1.0)
    Tinf = w.Tinf
    h_rad = w.emissivity * w.sigma_sb * (Tlin + Tinf) * (Tlin**2 + Tinf**2)
    h_total = w.h + h_rad
    return w.depth * h_total * Tinf * v


@BilinearForm
def team36_convection_radiation_lhs_axisym(u, v, w):
    r = w.x[0] + 1.0e-12
    Tlin = np.maximum(w.Tlin, 1.0)
    Tinf = w.Tinf
    h_rad = w.emissivity * w.sigma_sb * (Tlin + Tinf) * (Tlin**2 + Tinf**2)
    h_total = w.h + h_rad
    return 2.0 * np.pi * r * h_total * u * v


@LinearForm
def team36_convection_radiation_rhs_axisym(v, w):
    r = w.x[0] + 1.0e-12
    Tlin = np.maximum(w.Tlin, 1.0)
    Tinf = w.Tinf
    h_rad = w.emissivity * w.sigma_sb * (Tlin + Tinf) * (Tlin**2 + Tinf**2)
    h_total = w.h + h_rad
    return 2.0 * np.pi * r * h_total * Tinf * v


# -----------------------------------------------------------------------------
# Local radiation boundary model
# -----------------------------------------------------------------------------

class Team36HeatConvectionRadiationModel(BoundaryModel):
    """Convection + Picard-linearized radiation boundary.

    Outward heat loss:
        q_loss = h*(T - Tinf) + eps*sigma_sb*(T^4 - Tinf^4)

    Picard form:
        q_loss ~= h_total*(T - Tinf)

    with:
        h_total = h + eps*sigma_sb*(Tlin + Tinf)*(Tlin^2 + Tinf^2)

    T, Tinf, Tlin are Kelvin internally.

    Important scikit-fem detail
    ---------------------------
    Do not precompute h_total as a raw numpy array and pass it to assemble().
    If u_iter is available, Tlin is passed as a DiscreteField and h_rad is
    computed inside the BilinearForm/LinearForm.
    """

    boundary_type = "weak"
    is_nonlinear = True
    time_dependent_parameters = ("h", "emissivity", "Tinf", "Tlin0")

    def __init__(
        self,
        *,
        h: float,
        emissivity: float,
        Tinf_c: float,
        Tlin0_c: float,
        sigma_sb: float = STEFAN_BOLTZMANN,
    ):
        self.h = float(h)
        self.emissivity = float(emissivity)
        self.Tinf = float(Tinf_c) + 273.15
        self.Tlin0 = float(Tlin0_c) + 273.15
        self.sigma_sb = float(sigma_sb)

        if self.h < 0.0:
            raise ValueError("h must be non-negative.")
        if not (0.0 <= self.emissivity <= 1.0):
            raise ValueError("emissivity must be in [0, 1].")
        if self.sigma_sb <= 0.0:
            raise ValueError("sigma_sb must be positive.")

    @staticmethod
    def _as_float(value, name: str):
        arr = np.asarray(value, dtype=float)

        if arr.ndim != 0:
            raise ValueError(
                f"{name} must be scalar for this boundary model; got shape {arr.shape}."
            )

        return float(arr)

    def _linearization_temperature(self, fbasis, fields):
        u_iter = fields.get("u_iter", None)

        if u_iter is not None:
            # Return a scikit-fem DiscreteField, not .value.  The weak forms
            # will evaluate it at boundary quadrature points.
            return fbasis.interpolate(u_iter)

        return self._as_float(fields.get("Tlin0", self.Tlin0), "Tlin0")

    def assemble(self, fbasis, **fields):
        h = self._as_float(fields.get("h", self.h), "h")
        emissivity = self._as_float(
            fields.get("emissivity", self.emissivity),
            "emissivity",
        )
        Tinf = self._as_float(fields.get("Tinf", self.Tinf), "Tinf")
        Tlin = self._linearization_temperature(fbasis, fields)

        geomtype = fields.get("geomtype", "planar")

        if geomtype == "axi":
            Kb = team36_convection_radiation_lhs_axisym.assemble(
                fbasis,
                h=h,
                emissivity=emissivity,
                sigma_sb=self.sigma_sb,
                Tinf=Tinf,
                Tlin=Tlin,
            )
            rb = team36_convection_radiation_rhs_axisym.assemble(
                fbasis,
                h=h,
                emissivity=emissivity,
                sigma_sb=self.sigma_sb,
                Tinf=Tinf,
                Tlin=Tlin,
            )
            return Kb, rb

        depth = self._as_float(fields.get("depth", 1.0), "depth")
        Kb = team36_convection_radiation_lhs.assemble(
            fbasis,
            h=h,
            emissivity=emissivity,
            sigma_sb=self.sigma_sb,
            Tinf=Tinf,
            Tlin=Tlin,
            depth=depth,
        )
        rb = team36_convection_radiation_rhs.assemble(
            fbasis,
            h=h,
            emissivity=emissivity,
            sigma_sb=self.sigma_sb,
            Tinf=Tinf,
            Tlin=Tlin,
            depth=depth,
        )
        return Kb, rb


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

    # Air box, cm.
    air_radius_cm: float = 18.0
    air_zmax_cm: float = 65.0

    # Excitation.
    frequency_hz: float = 2000.0
    current_rms_a: float = 3500.0

    # Material constants.
    copper_sigma_s_m: float = 0
    steel_density_kg_m3: float = 7850.0
    initial_temperature_c: float = 20.0

    # TEAM36 thermal BC.
    convection_h_w_m2K: float = 7.0
    radiation_emissivity: float = 0.8
    lateral_external_temperature_c: float = 70.0
    end_external_temperature_c: float = 25.0

    # Thermal transient.
    thermal_duration_s: float = 250.0
    thermal_steps: int = 101

    # Mesh sizes in cm.
    em_billet_mesh_size_cm: float = 0.25
    em_copper_mesh_size_cm: float = 0.35
    em_air_mesh_size_cm: float = 2.0
    heat_billet_mesh_size_cm: float = 0.5

    precision: float = 1e-5
    polyord: int = 1

    # Solver parameters.
    em_max_iter: int = 90
    em_relaxation: float = 0.7
    heat_max_iter: int = 90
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
    def turn_gap_cm(self) -> float:
        if self.turn_count_half <= 1:
            return 0.0

        free = self.half_length_cm - self.turn_count_half * self.turn_axial_length_cm

        if free < 0.0:
            raise ValueError("turn_count_half and turn_axial_length_cm exceed half coil length.")

        return free / (self.turn_count_half - 1)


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
class Team36CoupledResult:
    setup: Team36Setup
    times: np.ndarray
    T_hist: list[np.ndarray]
    q_hist: list[np.ndarray]
    coupler: "Team36WeakHeatSourceCoupler"
    heat_solver: Solver
    gif_path: Optional[str]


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
    """Half-axisymmetric EM geometry: air + billet + copper turns."""
    geo = Geometry()
    named: dict[str, Line] = {}
    centers: list[Node] = []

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

    # Billet material interface.  Do not duplicate axis and z=0 lines.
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
# Runtime compatibility helpers
# -----------------------------------------------------------------------------

def make_heat_problem_nonlinear_boundary_ready(problem: HeatProblem):
    """Attach nonlinear-boundary support to a HeatProblem instance.

    This does not modify the thermal package implementation.  It only patches the returned object
    if its source class does not yet accept assemble_boundaries(u_iter=...).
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
                    f"Unknown boundary_type={model.boundary_type!r} "
                    f"on boundary {name!r}."
                )

        D_all = np.unique(np.asarray(D_all, dtype=int)) if D_all else None
        return Kb_total, rb_total, D_all, x

    problem.assemble_boundaries = MethodType(_assemble_boundaries_with_u_iter, problem)
    return problem


class Team36Solver(Solver):
    """Solver subclass with nonlinear-boundary Picard support.

    This keeps team36.py usable independently of the shared solver module.
    patched with nonlinear-boundary reassembly.
    """

    def _has_nonlinear_boundaries(self):
        has_nonlinear_boundaries = getattr(
            self.problem,
            "has_nonlinear_boundaries",
            False,
        )

        if callable(has_nonlinear_boundaries):
            has_nonlinear_boundaries = has_nonlinear_boundaries()

        return bool(has_nonlinear_boundaries)

    def prepare_step(self, k: int):
        p = self.problem

        self.update_fields_for_step(k)
        self.update_runtime_inputs_for_step(k)

        p.assemble_stiffness_linear()
        p.assemble_mass_linear()
        p.assemble_source_rhs()

        has_circuits = getattr(p, "has_circuits", False)
        if callable(has_circuits):
            has_circuits = has_circuits()

        if has_circuits:
            p.assemble_circuit_terms()

        if self._has_nonlinear_boundaries():
            self.Kb, self.rb, self.D, self.x = p.assemble_boundaries(u_iter=None)
        else:
            self.Kb, self.rb, self.D, self.x = p.assemble_boundaries()

    def assemble_system(self, *, u_prev=None, transient=False, u_iter=None):
        p = self.problem

        if getattr(p, "K_linear", None) is None:
            raise RuntimeError("K_linear is None. Did you call prepare_step()?")

        if getattr(p, "rhs_total", None) is None:
            raise RuntimeError("rhs_total is None. Did you call assemble_source_rhs()?")

        K = p.K_linear.copy()
        rhs = p.rhs_total.copy()

        if not getattr(p, "Klinearproblem", True):
            p.assemble_stiffness_nonlinear()

            if getattr(p, "K_nonlinear", None) is not None:
                K = K + p.K_nonlinear

        if not getattr(p, "Mlinearproblem", True):
            p.assemble_mass_nonlinear()

        M = self._combine_matrices(
            getattr(p, "M_linear", None),
            getattr(p, "M_nonlinear", None),
        )

        if M is not None:
            if transient:
                if u_prev is None:
                    raise RuntimeError("Transient assembly requires u_prev.")

                dt = self.step_dt(self.current_step)
                K = K + M / dt
                rhs = rhs + (M @ u_prev) / dt

            else:
                K = K + M

        if self._has_nonlinear_boundaries():
            self.Kb, self.rb, self.D, self.x = p.assemble_boundaries(u_iter=u_iter)

        if self.Kb is not None:
            K = K + self.Kb

        if self.rb is not None:
            rhs = rhs + self.rb

        if hasattr(p, "apply_circuits_to_system"):
            dt = self.step_dt(self.current_step) if transient else None
            K, rhs, D, x = p.apply_circuits_to_system(
                K,
                rhs,
                self.D,
                self.x,
                u_prev=u_prev,
                dt=dt,
                transient=transient,
            )
            return K, rhs, D, x

        return K, rhs, self.D, self.x

    def solve_step(self, k: int, *, u_prev=None, transient=False):
        self.current_step = int(k)
        self.prepare_step(k)

        if self.problem.linearproblem and not self._has_nonlinear_boundaries():
            K, rhs, D, x = self.assemble_system(
                u_prev=u_prev,
                transient=transient,
            )

            u = self.solve_algebraic_system(K, rhs, D=D, x=x)
            u = self.unpack_field_solution(u)

            self.solution = u
            self.converged = True
            self.n_iter = 1
            self.residual_history = []

            self._finish_step()
            return u

        if u_prev is None:
            u_old = self.initial_vector()
        else:
            u_old = np.asarray(u_prev).copy()

        self.update_iteration_fields(u_old)

        self.residual_history = []
        self.converged = False

        for it in range(1, self.max_iter + 1):
            K, rhs, D, x = self.assemble_system(
                u_prev=u_prev,
                transient=transient,
                u_iter=u_old,
            )

            u_new = self.solve_algebraic_system(K, rhs, D=D, x=x)
            u_new = self.unpack_field_solution(u_new)
            u_picard = u_new

            alpha = self.relaxation
            u_trial = alpha * u_picard + (1.0 - alpha) * u_old

            if D is not None:
                u_trial[D] = x[D]

            err = np.linalg.norm(u_trial - u_old) / max(np.linalg.norm(u_trial), 1.0)

            if self.adaptive_relaxation and self.residual_history:
                prev_err = self.residual_history[-1]

                if err > prev_err and self.reject_worse_steps:
                    while alpha > self.relaxation_min:
                        alpha = max(self.relaxation_min, alpha * self.relaxation_shrink)
                        u_trial = alpha * u_picard + (1.0 - alpha) * u_old

                        if D is not None:
                            u_trial[D] = x[D]

                        err = np.linalg.norm(u_trial - u_old) / max(np.linalg.norm(u_trial), 1.0)

                        if err <= prev_err:
                            break

                    self.relaxation = alpha

                else:
                    if err < 0.7 * prev_err:
                        self.relaxation = min(
                            self.relaxation_max,
                            alpha * self.relaxation_growth,
                        )
                    elif err > 0.95 * prev_err:
                        self.relaxation = max(
                            self.relaxation_min,
                            alpha * self.relaxation_shrink,
                        )
                    else:
                        self.relaxation = alpha

            u_new = u_trial

            if hasattr(self.problem, "update_circuit_solution_from_field"):
                self.problem.update_circuit_solution_from_field(
                    u_new,
                    u_prev=u_prev,
                    dt=self.step_dt(self.current_step) if transient else None,
                    transient=transient,
                )

            self.relaxation_history.append(alpha)
            self.residual_history.append(err)

            self.update_iteration_fields(u_new)

            if err < self.tol:
                self.converged = True
                self.n_iter = it
                self.solution = u_new
                self._finish_step()
                return u_new

            u_old = u_new

        self.solution = u_old
        self.n_iter = self.max_iter

        raise RuntimeError(
            f"Picard iteration did not converge in {self.max_iter} iterations. "
            f"Last relative update norm: {self.residual_history[-1]:.3e}"
        )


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
            model=Team36HeatConvectionRadiationModel(
                h=params.convection_h_w_m2K,
                emissivity=params.radiation_emissivity,
                Tinf_c=params.lateral_external_temperature_c,
                Tlin0_c=params.initial_temperature_c,
            ),
        ),
        "billet_top": Boundary(
            name="billet_top",
            model=Team36HeatConvectionRadiationModel(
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


# -----------------------------------------------------------------------------
# EM -> heat-source coupling
# -----------------------------------------------------------------------------

def element_centers(mesh):
    """Return element centers with shape (dim, n_elements)."""
    return mesh.p[:, mesh.t].mean(axis=1)


def triangle_areas(mesh):
    """Return 2D triangle areas for MeshTri-like meshes."""
    p = mesh.p
    t = mesh.t

    x0 = p[0, t[0]]
    y0 = p[1, t[0]]
    x1 = p[0, t[1]]
    y1 = p[1, t[1]]
    x2 = p[0, t[2]]
    y2 = p[1, t[2]]

    return 0.5 * np.abs(
        (x1 - x0) * (y2 - y0)
        - (x2 - x0) * (y1 - y0)
    )


def element_measures(problem):
    """Return physical element measures.

    planar:
        area * depth

    axi:
        2*pi*r_center*area
    """
    area = triangle_areas(problem.skmesh)

    if problem.geomtype == "planar":
        return float(getattr(problem, "depth", 1.0)) * area

    if problem.geomtype == "axi":
        centers = element_centers(problem.skmesh)
        r = np.maximum(centers[0], 1.0e-12)
        return 2.0 * np.pi * r * area

    raise NotImplementedError(
        f"element_measures is not implemented for geomtype={problem.geomtype!r}."
    )


def subdomain_elements(problem, material_name: str):
    if material_name not in problem.skmesh.subdomains:
        raise KeyError(f"Subdomain {material_name!r} not found in mesh.")

    return np.asarray(problem.skmesh.subdomains[material_name], dtype=int)


@dataclass
class NodalFieldToSelectedElementCenters:
    """Interpolate a nodal field to selected destination element centers."""

    src_problem: object
    dst_problem: object
    dst_elements: Optional[np.ndarray] = None

    def __post_init__(self):
        centers = element_centers(self.dst_problem.skmesh)

        if self.dst_elements is not None:
            centers = centers[:, np.asarray(self.dst_elements, dtype=int)]

        basis_src = Basis(self.src_problem.skmesh, self.src_problem.elemtype)
        self.P = basis_src.probes(centers)

    def __call__(self, u_src):
        return np.asarray(self.P @ np.asarray(u_src).reshape(-1)).reshape(-1)


@dataclass
class ElementwiseP0ToElementCenters:
    """Interpolate elementwise P0 values to destination element centers."""

    src_mesh: object
    dst_mesh: object
    dst_elements: Optional[np.ndarray] = None

    def __post_init__(self):
        centers = element_centers(self.dst_mesh)

        if self.dst_elements is not None:
            centers = centers[:, np.asarray(self.dst_elements, dtype=int)]

        basis_src_p0 = Basis(self.src_mesh, ElementTriP0())
        self.P = basis_src_p0.probes(centers)

    def __call__(self, values_src_elem):
        return np.asarray(self.P @ np.asarray(values_src_elem).reshape(-1)).reshape(-1)


def as_full_element_array(problem, material_name: str, values_local, *, fill=0.0):
    n_total = problem.skmesh.t.shape[1]
    elems = subdomain_elements(problem, material_name)
    values = np.asarray(values_local, dtype=float).reshape(-1)

    if values.size != elems.size:
        raise ValueError(
            f"Expected {elems.size} local values for {material_name!r}, "
            f"got {values.size}."
        )

    out = np.full(n_total, fill, dtype=float)
    out[elems] = values
    return out


def localize_element_array(problem, material_name: str, values, *, default=0.0):
    elems = subdomain_elements(problem, material_name)
    n_total = problem.skmesh.t.shape[1]
    n_local = elems.size

    if values is None:
        return np.full(n_local, default, dtype=float)

    if np.isscalar(values):
        return np.full(n_local, float(values), dtype=float)

    arr = np.asarray(values, dtype=float).reshape(-1)

    if arr.size == n_total:
        return arr[elems]

    if arr.size == n_local:
        return arr

    raise ValueError(
        f"Cannot localize array of length {arr.size}; expected {n_total} "
        f"total elements or {n_local} local elements."
    )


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
    material_name="billet",
    omega=None,
    phasor_convention="rms",
    gradV=None,
):
    """Compute elementwise eddy heat density q [W/m^3] on the EM mesh.

    Frequency-domain formulation:

        E = -j*omega*A - gradV
        q = sigma*abs(E)^2       for RMS phasors
        q = 0.5*sigma*abs(E)^2   for peak phasors

    The returned array has length n_em_elements and is zero outside material_name.
    """
    if omega is None:
        omega = float(em_problem.fields.get("omega", getattr(em_problem, "omega", 0.0)))

    if abs(float(omega)) < 1.0e-15:
        return np.zeros(em_problem.skmesh.t.shape[1], dtype=float)

    elems = subdomain_elements(em_problem, material_name)
    centers = element_centers(em_problem.skmesh)[:, elems]

    basis = Basis(em_problem.skmesh, em_problem.elemtype)
    P_A = basis.probes(centers)
    A_centers = np.asarray(P_A @ np.asarray(u_em).reshape(-1)).reshape(-1)

    sigma_raw = magnetic_material_runtime_value(em_problem, material_name, "Sigma", 0.0)
    sigma = localize_element_array(em_problem, material_name, sigma_raw, default=0.0)

    if gradV is None:
        gradV = magnetic_material_runtime_value(em_problem, material_name, "gradV", 0.0)

        mat = em_problem.materials[material_name]
        circuit_name = getattr(mat, "circuit", None)

        if circuit_name is not None:
            gradV = getattr(em_problem, "circuit_gradV", {}).get(circuit_name, gradV)

    gradV = localize_element_array(em_problem, material_name, gradV, default=0.0)

    E = -1j * float(omega) * A_centers - gradV

    convention = str(phasor_convention).lower()
    if convention == "rms":
        factor = 1.0
    elif convention == "peak":
        factor = 0.5
    else:
        raise ValueError("phasor_convention must be 'rms' or 'peak'.")

    q_local = factor * sigma * np.abs(E) ** 2
    return as_full_element_array(em_problem, material_name, q_local, fill=0.0)


class CachedHeatSource:
    """Callable heat-source container usable as HeatMaterial.q."""

    def __init__(self, q_initial):
        self.q_current = np.asarray(q_initial, dtype=float).reshape(-1)

    def set(self, q_new):
        self.q_current = np.asarray(q_new, dtype=float).reshape(-1)

    def __call__(self, *args, **kwargs):
        return self.q_current


class Team36WeakHeatSourceCoupler:
    """Weak one-way EM -> heat source coupling for TEAM36."""

    def __init__(
        self,
        *,
        em_problem,
        heat_problem,
        params: Team36Parameters,
        em_material="billet",
        heat_material="billet",
        phasor_convention="rms",
        conserve_power=True,
        em_solver_factory: Optional[Callable] = None,
    ):
        self.em_problem = em_problem
        self.heat_problem = heat_problem
        self.params = params
        self.em_material = em_material
        self.heat_material = heat_material
        self.phasor_convention = phasor_convention
        self.conserve_power = bool(conserve_power)

        self.em_elems = subdomain_elements(em_problem, em_material)
        self.heat_elems = subdomain_elements(heat_problem, heat_material)

        self.T_heat_to_em_billet = NodalFieldToSelectedElementCenters(
            src_problem=heat_problem,
            dst_problem=em_problem,
            dst_elements=self.em_elems,
        )

        self.q_em_to_heat = ElementwiseP0ToElementCenters(
            src_mesh=em_problem.skmesh,
            dst_mesh=heat_problem.skmesh,
            dst_elements=self.heat_elems,
        )

        self.em_solver_factory = em_solver_factory or self._default_em_solver_factory

        self.last_u_em = None
        self.last_q_em_full = None
        self.last_q_heat_full = None
        self.last_power_em_w = None
        self.last_power_heat_w = None

    def _default_em_solver_factory(self):
        return Team36Solver(
            self.em_problem,
            omega=getattr(self.em_problem, "omega", 0.0),
            max_iter=self.params.em_max_iter,
            relaxation=self.params.em_relaxation,
            adaptive_relaxation=True,
        )

    def update_em_temperature_and_sigma(self, T_heat_prev):
        T_em_local = self.T_heat_to_em_billet(T_heat_prev)

        n_em = self.em_problem.skmesh.t.shape[1]
        T0 = float(np.mean(np.asarray(T_heat_prev, dtype=float)))

        T_em_full = np.full(n_em, T0, dtype=float)
        T_em_full[self.em_elems] = T_em_local

        sigma_local = steel_sigma_from_temperature_k(T_em_local)
        sigma_full = as_full_element_array(
            self.em_problem,
            self.em_material,
            sigma_local,
            fill=0.0,
        )

        self.em_problem.fields["T"] = T_em_full
        self.em_problem.materials[self.em_material].Sigma = sigma_full

        return T_em_full, sigma_full

    def solve_em(self):
        solver = self.em_solver_factory()
        u_em = solver.solve()
        self.last_u_em = u_em
        return u_em

    def compute_q_heat(self, T_heat_prev):
        self.update_em_temperature_and_sigma(T_heat_prev)
        u_em = self.solve_em()

        q_em_full = compute_eddy_heat_density_on_em_mesh(
            self.em_problem,
            u_em,
            material_name=self.em_material,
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


def solve_weakly_coupled_heat_steps(
    *,
    heat_solver: Team36Solver,
    coupler: Team36WeakHeatSourceCoupler,
    q_provider: CachedHeatSource,
    T0,
    verbose=True,
):
    """Manual heat time loop with EM-derived heat source."""
    T_prev = np.asarray(T0, dtype=float).reshape(-1)
    T_hist = [T_prev.copy()]
    q_hist = []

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
        T_prev = T_new

        if verbose:
            Tmax_c = float(np.max(T_new) - 273.15)
            Tmin_c = float(np.min(T_new) - 273.15)
            P_em = coupler.last_power_em_w
            P_heat = coupler.last_power_heat_w
            print(
                f"[TH step {k:04d}/{heat_solver.n_steps - 1:04d}] "
                f"t={time_s:.3f} s, "
                f"Tmin={Tmin_c:.2f} degC, Tmax={Tmax_c:.2f} degC, "
                f"P_em={P_em:.6g} W, P_heat={P_heat:.6g} W"
            )

    heat_solver.solutions = T_hist
    heat_solver.solution = T_hist[-1]

    return T_hist, q_hist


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
    heat_problem.materials["billet"].q = q_provider

    times = np.linspace(0.0, params.thermal_duration_s, params.thermal_steps)

    heat_solver = Team36Solver(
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
        em_material="billet",
        heat_material="billet",
        phasor_convention="rms",
        conserve_power=True,
    )

    T_hist, q_hist = solve_weakly_coupled_heat_steps(
        heat_solver=heat_solver,
        coupler=coupler,
        q_provider=q_provider,
        T0=T0,
        verbose=verbose_steps,
    )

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
    )


if __name__ == "__main__":
    result = run_team36_weak_coupled(
        Team36Parameters(
            # For a first smoke test, reduce these values.
            # thermal_duration_s=10.0,
            # thermal_steps=6,
            thermal_duration_s=250.0,
            thermal_steps=101,
        ),
        create_mesh=True,
        verbose_mesh=1,
        plot_geometry=True,
        save_gif=True,
        gif_path="team36_temperature.gif",
        gif_fps=8,
        verbose_steps=True,
    )

    print("TEAM36 weakly coupled run finished.")
    print(f"Final min T [degC]: {np.min(result.T_hist[-1]) - 273.15:.6g}")
    print(f"Final max T [degC]: {np.max(result.T_hist[-1]) - 273.15:.6g}")
    print(f"Last EM power [W]: {result.coupler.last_power_em_w:.6g}")
    print(f"Last heat power [W]: {result.coupler.last_power_heat_w:.6g}")

    if result.gif_path is not None:
        print(f"Saved GIF: {result.gif_path}")

    plt.show()
