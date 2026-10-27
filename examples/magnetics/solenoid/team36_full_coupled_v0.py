"""TEAM36 coupled induction-heating example.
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

from dataclasses import dataclass, field
from types import MethodType
from typing import Any, Callable, Optional
from pathlib import Path
import csv
import inspect
import warnings

import matplotlib.pyplot as plt
import numpy as np

from scipy.sparse import bmat, csr_matrix
from scipy.spatial import cKDTree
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
# Local TEAM36 thermal boundary model
# -----------------------------------------------------------------------------

@BilinearForm
def team36_heat_convection_radiation_lhs(u, v, w):
    h_rad = (
        w.emissivity
        * w.sigma_sb
        * (w.Tlin + w.Tinf)
        * (w.Tlin**2 + w.Tinf**2)
    )
    h_total = w.h + h_rad
    return w.depth * h_total * u * v


@LinearForm
def team36_heat_convection_radiation_rhs(v, w):
    h_rad = (
        w.emissivity
        * w.sigma_sb
        * (w.Tlin + w.Tinf)
        * (w.Tlin**2 + w.Tinf**2)
    )
    h_total = w.h + h_rad
    return w.depth * h_total * w.Tinf * v


@BilinearForm
def team36_heat_convection_radiation_lhs_axisym(u, v, w):
    r = np.maximum(w.x[0], 1.0e-12)
    h_rad = (
        w.emissivity
        * w.sigma_sb
        * (w.Tlin + w.Tinf)
        * (w.Tlin**2 + w.Tinf**2)
    )
    h_total = w.h + h_rad
    return 2.0 * np.pi * r * h_total * u * v


@LinearForm
def team36_heat_convection_radiation_rhs_axisym(v, w):
    r = np.maximum(w.x[0], 1.0e-12)
    h_rad = (
        w.emissivity
        * w.sigma_sb
        * (w.Tlin + w.Tinf)
        * (w.Tlin**2 + w.Tinf**2)
    )
    h_total = w.h + h_rad
    return 2.0 * np.pi * r * h_total * w.Tinf * v


class Team36HeatConvectionRadiationModel(BoundaryModel):
    """Linearized convection+radiation Robin boundary for TEAM36.

    Boundary law:

        q_loss = h*(T - Tinf) + eps*sigma_sb*(T**4 - Tinf**4)

    Picard linearization around Tlin:

        q_loss ~= h_total*(T - Tinf)
        h_total = h + eps*sigma_sb*(Tlin + Tinf)*(Tlin**2 + Tinf**2)

    Tinf and Tlin0 are supplied in Celsius by default because the TEAM36
    statement gives them that way.  The solution vector u_iter is Kelvin.
    """

    boundary_type = "weak"
    time_dependent_parameters = ("h", "Tinf", "emissivity")
    is_nonlinear = True

    def __init__(
        self,
        *,
        h=10.0,
        emissivity=0.8,
        Tinf=20.0,
        Tlin0=20.0,
        temperature_unit="C",
        sigma_sb=STEFAN_BOLTZMANN,
    ):
        self.h = h
        self.emissivity = emissivity
        self.Tinf = Tinf
        self.Tlin0 = Tlin0
        self.temperature_unit = temperature_unit
        self.sigma_sb = sigma_sb

    def _to_kelvin(self, value):
        if str(self.temperature_unit).upper().startswith("C"):
            return np.asarray(value, dtype=float) + 273.15
        return value

    def assemble(self, fbasis, **fields):
        h = fields.get("h", self.h)
        emissivity = fields.get("emissivity", self.emissivity)
        Tinf = self._to_kelvin(fields.get("Tinf", self.Tinf))
        sigma_sb = fields.get("sigma_sb", self.sigma_sb)
        geomtype = fields.get("geomtype", "planar")

        u_iter = fields.get("u_iter", None)
        if u_iter is None:
            Tlin = self._to_kelvin(fields.get("Tlin0", self.Tlin0))
        else:
            # The thermal unknown is stored in Kelvin.  Passing the DiscreteField
            # directly avoids sending a raw ndarray to scikit-fem assembly.
            Tlin = fbasis.interpolate(u_iter)

        common = dict(
            h=h,
            Tinf=Tinf,
            Tlin=Tlin,
            emissivity=emissivity,
            sigma_sb=sigma_sb,
        )

        if geomtype == "axi":
            Kb = team36_heat_convection_radiation_lhs_axisym.assemble(
                fbasis,
                **common,
            )
            rb = team36_heat_convection_radiation_rhs_axisym.assemble(
                fbasis,
                **common,
            )
            return Kb, rb

        depth = fields.get("depth", 1.0)
        Kb = team36_heat_convection_radiation_lhs.assemble(
            fbasis,
            depth=depth,
            **common,
        )
        rb = team36_heat_convection_radiation_rhs.assemble(
            fbasis,
            depth=depth,
            **common,
        )
        return Kb, rb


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


def team36_min_skin_depth_m(frequency_hz: float) -> float:
    """Smallest skin depth implied by the TEAM36 material tables.

    Conservative estimate:
        delta = sqrt(2/(omega*mu*sigma))

    using:
        mu = mu0*max(mu_r_20C_table)
        sigma = max(1/rho_el(T))

    This intentionally uses the largest tabulated relative permeability and
    largest tabulated conductivity, therefore it gives the smallest plausible
    skin depth from the available tables.
    """
    omega = 2.0 * np.pi * float(frequency_hz)
    if omega <= 0.0:
        raise ValueError("frequency_hz must be positive.")

    mu_r_max = float(np.max(TEAM36_MU20_TABLE[TEAM36_MU20_TABLE > 0.0]))
    sigma_max = float(np.max(1.0 / TEAM36_RHOEL_OHM_M))

    return float(np.sqrt(2.0 / (omega * MU0 * mu_r_max * sigma_max)))


def team36_min_skin_depth_cm(frequency_hz: float) -> float:
    return 100.0 * team36_min_skin_depth_m(frequency_hz)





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
    # Coil turn outer dimensions and count in the half-model.
    # The full benchmark coil has 20 visible turns; the half-model therefore
    # contains 10 turns.  The pitch is half_length_cm / turn_count_half, so the
    # inter-turn axial gap follows implicitly from the coil height and count.
    turn_axial_length_cm: float = 4.0
    turn_radial_width_cm: float = 2.0
    turn_count_half: int = 10

    # Hollow/windowed turn model.
    # The turn is built from two rectangles:
    #   - an outer copper turn rectangle of size wc x hc,
    #   - an inner air rectangle.
    # By default, tc=3 cm is used as the target copper axial thickness from the
    # TEAM36 table, so the actual copper area becomes approximately wc*tc.
    # The inner-air radial width is derived from this copper-area target unless
    # turn_inner_air_radial_width_cm is provided explicitly.
    turn_copper_thickness_cm: float = 0.3
    turn_inner_air_axial_length_cm: Optional[float] = None
    turn_inner_air_radial_width_cm: Optional[float] = None

    # EM billet shell refinement.
    #
    # The shell is an L-shaped 5 mm band along:
    #   - the outer radius r = billet_radius_cm
    #   - the end plane z = half_length_cm
    #
    # The external billet radius and axial half-length remain unchanged.
    billet_shell_thickness_cm: float = 0.2

    # If None, the shell element size is computed from the smallest skin depth
    # implied by the material tables.  At 2 kHz this is about 0.0193 cm
    # (= 0.193 mm), using max(mu_r) and max(sigma).
    em_billet_shell_mesh_size_cm: Optional[float] = 0.05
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

    # Benchmark/postprocessing output.
    z0_profile_points: int = 301
    profile_recompute_em_after_heat_step: bool = False
    benchmark_output_dir: Optional[str] = "team36_benchmark_outputs"

    @property
    def half_length_cm(self) -> float:
        return 0.5 * self.billet_length_cm

    @property
    def coil_outer_radius_cm(self) -> float:
        return self.coil_inner_radius_cm + self.turn_radial_width_cm

    @property
    def turn_pitch_cm(self) -> float:
        if self.turn_count_half <= 0:
            raise ValueError("turn_count_half must be positive.")
        return self.half_length_cm / float(self.turn_count_half)

    @property
    def turn_gap_cm(self) -> float:
        return self.turn_pitch_cm - self.turn_axial_length_cm

    @property
    def effective_turn_inner_air_axial_length_cm(self) -> float:
        return self.turn_axial_length_cm-2*float(self.turn_copper_thickness_cm)

    @property
    def effective_turn_inner_air_radial_width_cm(self) -> float:
        return self.turn_radial_width_cm-2*self.turn_copper_thickness_cm

    @property
    def turn_copper_area_cm2(self) -> float:
        outer_area = self.turn_radial_width_cm * self.turn_axial_length_cm
        inner_area = (
            self.effective_turn_inner_air_radial_width_cm
            * self.effective_turn_inner_air_axial_length_cm
        )
        return outer_area - inner_area

    def turn_inner_air_bounds_cm(self, r0: float, z0: float):
        r_air = self.effective_turn_inner_air_radial_width_cm
        z_air = self.effective_turn_inner_air_axial_length_cm

        dr = 0.5 * (self.turn_radial_width_cm - r_air)
        dz = 0.5 * (self.turn_axial_length_cm - z_air)

        return (
            r0 + dr,
            z0 + dz,
            r0 + dr + r_air,
            z0 + dz + z_air,
        )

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

        if self.turn_count_half <= 0:
            raise ValueError("turn_count_half must be positive.")

        if self.turn_gap_cm < 0.0:
            raise ValueError(
                "turn_axial_length_cm is larger than the implicit pitch "
                "half_length_cm / turn_count_half."
            )

        if self.effective_turn_inner_air_axial_length_cm <= 0.0:
            raise ValueError("turn inner-air axial length must be positive.")

        if self.effective_turn_inner_air_radial_width_cm <= 0.0:
            raise ValueError("turn inner-air radial width must be positive.")

        if self.effective_turn_inner_air_axial_length_cm >= self.turn_axial_length_cm:
            raise ValueError("turn inner-air axial length must be smaller than turn_axial_length_cm.")

        if self.effective_turn_inner_air_radial_width_cm >= self.turn_radial_width_cm:
            raise ValueError("turn inner-air radial width must be smaller than turn_radial_width_cm.")

        if self.turn_copper_area_cm2 <= 0.0:
            raise ValueError("turn copper area must be positive.")

        if self.z0_profile_points < 2:
            raise ValueError("z0_profile_points must be at least 2.")



@dataclass
class Team36GeometryData:
    geometry: Geometry
    named_lines: dict[str, Line]
    # Copper label points.  For hollow turns there are usually four labels per turn.
    turn_centers: list[Node]
    # Inner air-window label points, one per hollow turn.
    turn_air_centers: list[Node] = field(default_factory=list)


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
    P_total_W: float
    P_heat_W: float
    P_core_W: float
    P_shell_W: float


@dataclass
class Team36CoupledResult:
    setup: Team36Setup
    times: np.ndarray
    T_hist: list[np.ndarray]
    q_hist: list[np.ndarray]
    coupler: "Team36WeakHeatSourceCoupler"
    heat_solver: Solver
    gif_path: Optional[str]
    z0_profiles: list[Team36Z0Profile] = field(default_factory=list)
    power_history: list[dict[str, float]] = field(default_factory=list)
    benchmark_output_dir: Optional[str] = None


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
    # Each turn is represented by an outer copper rectangle and an inner air
    # rectangle.  The mesher fragments these curves into one inner air face and
    # four copper-wall faces, therefore the copper material needs multiple block
    # labels per turn.
    pitch = params.turn_pitch_cm
    z = 0.5 * params.turn_gap_cm
    air_centers: list[Node] = []

    for i in range(params.turn_count_half):
        r0 = params.coil_inner_radius_cm
        r1 = params.coil_outer_radius_cm
        z0 = z
        z1 = z + params.turn_axial_length_cm

        add_rectangle_boundary(geo, named, f"turn_{i:02d}_outer", r0, z0, r1, z1)

        ai0, az0, ai1, az1 = params.turn_inner_air_bounds_cm(r0, z0)
        add_rectangle_boundary(geo, named, f"turn_{i:02d}_inner_air", ai0, az0, ai1, az1)

        # Copper-wall block labels: left, right, bottom, top pieces.
        centers.extend(
            [
                Node(0.5 * (r0 + ai0), 0.5 * (z0 + z1)),
                Node(0.5 * (ai1 + r1), 0.5 * (z0 + z1)),
                Node(0.5 * (ai0 + ai1), 0.5 * (z0 + az0)),
                Node(0.5 * (ai0 + ai1), 0.5 * (az1 + z1)),
            ]
        )
        air_centers.append(Node(0.5 * (ai0 + ai1), 0.5 * (az0 + az1)))

        z += pitch

    return Team36GeometryData(geo, named, centers, air_centers)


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
    turn_area_si = params.turn_copper_area_cm2 * unit**2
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

    for center in geom.turn_air_centers:
        problem.define_block_label(center, air)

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
                Tinf=params.lateral_external_temperature_c,
                Tlin0=params.initial_temperature_c,
            ),
        ),
        "billet_top": Boundary(
            name="billet_top",
            model=Team36HeatConvectionRadiationModel(
                h=params.convection_h_w_m2K,
                emissivity=params.radiation_emissivity,
                Tinf=params.end_external_temperature_c,
                Tlin0=params.initial_temperature_c,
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


def validate_team36_symmetry_and_subdomains(setup: Team36Setup):
    """Fail early if TEAM36 symmetry/subdomain assumptions are violated."""
    heat_problem = setup.heat_problem
    em_problem = setup.em_problem

    for mat_name in ("billet_core", "billet_shell"):
        if mat_name not in heat_problem.skmesh.subdomains:
            raise RuntimeError(f"Heat mesh has no subdomain {mat_name!r}.")
        if len(heat_problem.skmesh.subdomains[mat_name]) == 0:
            raise RuntimeError(f"Heat subdomain {mat_name!r} is empty.")

        if mat_name not in em_problem.skmesh.subdomains:
            raise RuntimeError(f"EM mesh has no subdomain {mat_name!r}.")
        if len(em_problem.skmesh.subdomains[mat_name]) == 0:
            raise RuntimeError(f"EM subdomain {mat_name!r} is empty.")

    if "symmetry_z0" not in setup.thermal_boundaries:
        raise RuntimeError("Missing thermal z=0 symmetry boundary.")

    z0_model = setup.thermal_boundaries["symmetry_z0"].model
    if not isinstance(z0_model, HeatFluxModel) or abs(float(getattr(z0_model, "qn", 1.0))) > 1.0e-30:
        raise RuntimeError("Thermal z=0 boundary must be HeatFluxModel(qn=0.0).")

    # The magnetic z=0 boundary must remain natural.  In this construction we
    # only assign A=0 to axis, far radius and far top; never to symmetry_z0.
    if "symmetry_z0" in setup.magnetic_boundaries:
        raise RuntimeError("Magnetic z=0 symmetry boundary must not be a Dirichlet boundary.")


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




def element_integral_by_material(problem, values, material_names):
    values = np.asarray(values, dtype=float).reshape(-1)
    measures = element_measures(problem)
    out = {}
    for mat_name in material_names:
        elems = subdomain_elements(problem, mat_name)
        out[mat_name] = float(np.sum(values[elems] * measures[elems]))
    return out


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
    """Interpolate elementwise P0 values to destination element centers.

    The preferred path uses scikit-fem's exact element finder through
    ``Basis(..., ElementTriP0()).probes(points)``.

    In coupled calculations the source mesh may contain only the physical
    groups written by gmsh/meshio.  If one or more destination element centers
    are numerically outside that source mesh, scikit-fem raises:

        ValueError: Point is outside of the mesh.

    For q_em -> q_heat this should not stop the run: both meshes describe the
    same billet, but small geometry/physical-group mismatches can occur after
    splitting the EM billet into a skin shell.  In that case this class falls
    back to nearest-source-element-center sampling.  The fallback can be
    restricted to selected source elements, e.g. billet_core + billet_shell,
    so it does not accidentally sample air or copper.
    """

    src_mesh: object
    dst_mesh: object
    dst_elements: Optional[np.ndarray] = None
    src_elements: Optional[np.ndarray] = None
    allow_nearest_fallback: bool = True

    def __post_init__(self):
        centers = element_centers(self.dst_mesh)

        if self.dst_elements is not None:
            centers = centers[:, np.asarray(self.dst_elements, dtype=int)]

        self.centers = centers
        self.P = None
        self.nearest_src_elements = None
        self.transfer_mode = "p0_probe"

        try:
            basis_src_p0 = Basis(self.src_mesh, ElementTriP0())
            self.P = basis_src_p0.probes(centers)
            return
        except ValueError as exc:
            if not self.allow_nearest_fallback:
                raise

            message = str(exc)
            if "outside of the mesh" not in message:
                raise

        src_centers = element_centers(self.src_mesh)

        if self.src_elements is None:
            candidate_elements = np.arange(self.src_mesh.t.shape[1], dtype=int)
        else:
            candidate_elements = np.asarray(self.src_elements, dtype=int)

        if candidate_elements.size == 0:
            raise ValueError("Nearest fallback requested, but src_elements is empty.")

        tree = cKDTree(src_centers[:, candidate_elements].T)
        _, nearest_local = tree.query(centers.T)

        self.nearest_src_elements = candidate_elements[np.asarray(nearest_local, dtype=int)]
        self.transfer_mode = "nearest_element_center"

        warnings.warn(
            "ElementwiseP0ToElementCenters: scikit-fem probes failed because "
            "at least one destination point was outside the source mesh. "
            "Using nearest source element-center fallback.  This is acceptable "
            "as a robust q_em -> q_heat fallback, but check the EM/thermal "
            "geometry overlap if it happens unexpectedly.",
            RuntimeWarning,
            stacklevel=2,
        )

    def __call__(self, values_src_elem):
        values = np.asarray(values_src_elem).reshape(-1)

        if self.transfer_mode == "p0_probe":
            return np.asarray(self.P @ values).reshape(-1)

        return values[self.nearest_src_elements].reshape(-1)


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


class CachedHeatSource:
    """Full-element heat-source container."""

    def __init__(self, q_initial):
        self.q_current = np.asarray(q_initial, dtype=float).reshape(-1)

    def set(self, q_new):
        self.q_current = np.asarray(q_new, dtype=float).reshape(-1)

    def __call__(self, *args, **kwargs):
        return self.q_current


class MaterialHeatSource:
    """Material-local view of a full-element heat-source container.

    This avoids any ambiguity in HeatProblem source assembly: each HeatMaterial
    receives an array whose length matches its own subdomain.  The L-shaped
    billet_shell therefore receives its own nonzero q values explicitly.
    """

    def __init__(self, cache: CachedHeatSource, problem, material_name: str):
        self.cache = cache
        self.problem = problem
        self.material_name = material_name

    def __call__(self, *args, **kwargs):
        return localize_element_array(
            self.problem,
            self.material_name,
            self.cache.q_current,
            default=0.0,
        )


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
        self.last_power_em_by_material_w = {}
        self.last_power_heat_by_material_w = {}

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

        em_meas = element_measures(self.em_problem)
        heat_meas = element_measures(self.heat_problem)

        P_em = float(np.sum(q_em_full * em_meas))
        P_heat = float(np.sum(q_heat_full * heat_meas))

        if self.conserve_power and abs(P_heat) > 1.0e-30:
            q_heat_full *= P_em / P_heat
            P_heat = float(np.sum(q_heat_full * heat_meas))

        self.last_power_em_w = P_em
        self.last_power_heat_w = P_heat
        self.last_power_em_by_material_w = element_integral_by_material(
            self.em_problem,
            q_em_full,
            self.em_materials,
        )
        self.last_power_heat_by_material_w = element_integral_by_material(
            self.heat_problem,
            q_heat_full,
            self.heat_materials,
        )

        self.last_q_em_full = q_em_full
        self.last_q_heat_full = q_heat_full

        return q_heat_full



# -----------------------------------------------------------------------------
# TEAM36 z=0 benchmark profiles
# -----------------------------------------------------------------------------

def _probe_nodal_field_si(problem, u, points_si):
    basis = Basis(problem.skmesh, problem.elemtype)
    P = basis.probes(np.asarray(points_si, dtype=float))
    return np.asarray(P @ np.asarray(u).reshape(-1)).reshape(-1)


def _safe_z0_profile_points_si(params: Team36Parameters):
    unit = get_si(LengthUnit.CENTIMETERS)
    n = int(params.z0_profile_points)
    rho_cm = np.linspace(0.0, params.billet_radius_cm, n)

    R_m = params.billet_radius_cm * unit
    H_m = params.half_length_cm * unit
    eps_m = max(1.0e-12, 1.0e-9 * max(R_m, H_m, 1.0))

    r_m = np.clip(rho_cm * unit, eps_m, R_m - eps_m)
    z_m = np.full_like(r_m, eps_m)

    return rho_cm, r_m, z_m, eps_m, R_m, H_m, unit


def sample_team36_z0_profile(
    *,
    coupler: "Team36WeakHeatSourceCoupler",
    T_heat,
    u_em,
    time_s: float,
):
    """Sample T, mu_r and induced current density along z=0.

    Coordinates in the CSV/status are reported as rho_cm, but probes are built
    in SI mesh coordinates.  The z=0 and rho=0/R boundary points are nudged by
    eps_m only to avoid element-finder roundoff on the boundary.
    """
    params = coupler.params
    em_problem = coupler.em_problem
    heat_problem = coupler.heat_problem

    rho_cm, r_m, z_m, eps_m, R_m, H_m, unit = _safe_z0_profile_points_si(params)
    points = np.vstack([r_m, z_m])

    T_k = _probe_nodal_field_si(heat_problem, T_heat, points)
    T_c = np.real(T_k) - 273.15

    A0 = _probe_nodal_field_si(em_problem, u_em, points)

    fd_step_m = 0.25 * params.effective_em_billet_shell_mesh_size_cm * unit
    fd_step_m = max(fd_step_m, 10.0 * eps_m)
    fd_step_m = min(fd_step_m, 0.05 * R_m, 0.05 * H_m)

    # One-sided dA/dz from the symmetry plane into the half-domain.
    z_plus = np.minimum(z_m + fd_step_m, H_m - eps_m)
    A_z_plus = _probe_nodal_field_si(em_problem, u_em, np.vstack([r_m, z_plus]))
    dA_dz = (A_z_plus - A0) / np.maximum(z_plus - z_m, eps_m)

    # dA/dr: central inside, one-sided near the axis and outer radius.
    r_minus = np.maximum(r_m - fd_step_m, eps_m)
    r_plus = np.minimum(r_m + fd_step_m, R_m - eps_m)
    A_r_minus = _probe_nodal_field_si(em_problem, u_em, np.vstack([r_minus, z_m]))
    A_r_plus = _probe_nodal_field_si(em_problem, u_em, np.vstack([r_plus, z_m]))
    dA_dr = (A_r_plus - A_r_minus) / np.maximum(r_plus - r_minus, eps_m)

    B_r = -dA_dz
    B_z = dA_dr + A0 / np.maximum(r_m, eps_m)

    near_axis = r_m <= 2.0 * fd_step_m
    if np.any(near_axis):
        B_z[near_axis] = 2.0 * dA_dr[near_axis]

    Bmag = np.sqrt(np.abs(B_r) ** 2 + np.abs(B_z) ** 2)

    sigma = steel_sigma_from_temperature_k(T_k)
    omega = float(getattr(em_problem, "omega", 2.0 * np.pi * params.frequency_hz))
    Jind_abs = sigma * omega * np.abs(A0)

    # The billet core and shell use the same TEAM36 model, so either one gives
    # the intended local nu(B,T) relation.
    mat_model = em_problem.materials["billet_shell"].constitutive_model
    nu = mat_model.reluctivity(
        n_elements=len(Bmag),
        Bmag=np.asarray(Bmag, dtype=float),
        T=np.asarray(T_k, dtype=float),
    )
    mu_r = 1.0 / (MU0 * np.asarray(nu, dtype=float))

    return Team36Z0Profile(
        time_s=float(time_s),
        rho_cm=np.asarray(rho_cm, dtype=float),
        T_C=np.asarray(T_c, dtype=float),
        mu_r=np.asarray(mu_r, dtype=float),
        Jind_abs_A_m2=np.asarray(Jind_abs, dtype=float),
        Bmag_T=np.asarray(Bmag, dtype=float),
        Aphi_abs=np.asarray(np.abs(A0), dtype=float),
        sigma_S_m=np.asarray(sigma, dtype=float),
        P_total_W=float(coupler.last_power_em_w),
        P_heat_W=float(coupler.last_power_heat_w),
        P_core_W=float(coupler.last_power_heat_by_material_w.get("billet_core", np.nan)),
        P_shell_W=float(coupler.last_power_heat_by_material_w.get("billet_shell", np.nan)),
    )


def export_team36_benchmark_history(result: Team36CoupledResult, output_dir=None):
    if output_dir is None:
        output_dir = result.setup.params.benchmark_output_dir

    if output_dir is None:
        return None

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    profile_path = output_dir / "team36_z0_profiles.csv"
    with profile_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow([
            "time_s",
            "rho_cm",
            "T_C",
            "mu_r",
            "Jind_abs_A_m2",
            "Bmag_T",
            "Aphi_abs",
            "sigma_S_m",
            "P_total_W",
            "P_heat_W",
            "P_core_W",
            "P_shell_W",
        ])
        for prof in result.z0_profiles:
            for i in range(len(prof.rho_cm)):
                w.writerow([
                    prof.time_s,
                    prof.rho_cm[i],
                    prof.T_C[i],
                    prof.mu_r[i],
                    prof.Jind_abs_A_m2[i],
                    prof.Bmag_T[i],
                    prof.Aphi_abs[i],
                    prof.sigma_S_m[i],
                    prof.P_total_W,
                    prof.P_heat_W,
                    prof.P_core_W,
                    prof.P_shell_W,
                ])

    power_path = output_dir / "team36_power_vs_time.csv"
    with power_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["time_s", "P_total_W", "P_heat_W", "P_core_W", "P_shell_W"])
        for row in result.power_history:
            w.writerow([
                row.get("time_s", np.nan),
                row.get("P_total_W", np.nan),
                row.get("P_heat_W", np.nan),
                row.get("P_core_W", np.nan),
                row.get("P_shell_W", np.nan),
            ])

    return str(output_dir)


def solve_weakly_coupled_heat_steps(
    *,
    heat_solver: Solver,
    coupler: Team36WeakHeatSourceCoupler,
    q_provider: CachedHeatSource,
    T0,
    verbose=True,
    profile_recompute_em_after_heat_step=False,
):
    """Manual heat time loop with EM-derived heat source."""
    T_prev = np.asarray(T0, dtype=float).reshape(-1)
    T_hist = [T_prev.copy()]
    q_hist = []
    z0_profiles: list[Team36Z0Profile] = []
    power_history: list[dict[str, float]] = []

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

        P_em = float(coupler.last_power_em_w)
        P_heat = float(coupler.last_power_heat_w)
        P_core = float(coupler.last_power_heat_by_material_w.get("billet_core", np.nan))
        P_shell = float(coupler.last_power_heat_by_material_w.get("billet_shell", np.nan))

        power_history.append(
            {
                "time_s": time_s,
                "P_total_W": P_em,
                "P_heat_W": P_heat,
                "P_core_W": P_core,
                "P_shell_W": P_shell,
            }
        )

        if profile_recompute_em_after_heat_step:
            coupler.update_em_temperature_and_sigma(T_new)
            u_profile = coupler.solve_em()
        else:
            u_profile = coupler.last_u_em

        z0_profile = sample_team36_z0_profile(
            coupler=coupler,
            T_heat=T_new,
            u_em=u_profile,
            time_s=time_s,
        )
        z0_profiles.append(z0_profile)

        T_prev = T_new

        if verbose:
            Tmin_z0 = float(np.min(z0_profile.T_C))
            Tmax_z0 = float(np.max(z0_profile.T_C))
            mur_min = float(np.min(z0_profile.mu_r))
            mur_max = float(np.max(z0_profile.mu_r))
            Iind_min = float(np.min(z0_profile.Jind_abs_A_m2))
            Iind_max = float(np.max(z0_profile.Jind_abs_A_m2))
            print(
                f"[TH step {k:04d}/{heat_solver.n_steps - 1:04d}] "
                f"t={time_s:.3f} s, "
                f"z0_Tmin={Tmin_z0:.2f} degC, z0_Tmax={Tmax_z0:.2f} degC, "
                f"z0_murmin={mur_min:.6g}, z0_murmax={mur_max:.6g}, "
                f"z0_Imin={Iind_min:.6g} A/m2, z0_Imax={Iind_max:.6g} A/m2, "
                f"P_total={P_em:.6g} W, P_heat={P_heat:.6g} W, "
                f"P_core={P_core:.6g} W, P_shell={P_shell:.6g} W"
            )

    heat_solver.solutions = T_hist
    heat_solver.solution = T_hist[-1]

    return T_hist, q_hist, z0_profiles, power_history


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
    save_benchmark_csv=True,
    benchmark_output_dir=None,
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
    validate_team36_symmetry_and_subdomains(setup)

    heat_problem = setup.heat_problem
    em_problem = setup.em_problem

    basis_h = Basis(heat_problem.skmesh, heat_problem.elemtype)
    T0 = np.full(basis_h.N, params.initial_temperature_k, dtype=float)

    q0 = np.zeros(heat_problem.skmesh.t.shape[1], dtype=float)
    q_provider = CachedHeatSource(q0)

    # Important: set q providers before constructing the heat solver, because
    # Solver snapshots material runtime inputs during __init__.  Use one
    # material-local provider per heat subdomain so the L-shaped shell receives
    # its own nonzero source values explicitly.
    heat_q_providers = {}
    for mat_name in ("billet_core", "billet_shell"):
        heat_q_providers[mat_name] = MaterialHeatSource(
            q_provider,
            heat_problem,
            mat_name,
        )
        heat_problem.materials[mat_name].q = heat_q_providers[mat_name]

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

    T_hist, q_hist, z0_profiles, power_history = solve_weakly_coupled_heat_steps(
        heat_solver=heat_solver,
        coupler=coupler,
        q_provider=q_provider,
        T0=T0,
        verbose=verbose_steps,
        profile_recompute_em_after_heat_step=params.profile_recompute_em_after_heat_step,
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

    result = Team36CoupledResult(
        setup=setup,
        times=times,
        T_hist=T_hist,
        q_hist=q_hist,
        coupler=coupler,
        heat_solver=heat_solver,
        gif_path=saved_gif,
        z0_profiles=z0_profiles,
        power_history=power_history,
        benchmark_output_dir=None,
    )

    if save_benchmark_csv:
        outdir = benchmark_output_dir if benchmark_output_dir is not None else params.benchmark_output_dir
        result.benchmark_output_dir = export_team36_benchmark_history(result, output_dir=outdir)
        if result.benchmark_output_dir is not None:
            print(f"Saved TEAM36 benchmark CSV outputs: {result.benchmark_output_dir}")

    return result


if __name__ == "__main__":
    result = run_team36_weak_coupled(
        Team36Parameters(),
        create_mesh=True,
        verbose_mesh=1,
        plot_geometry=True,
        save_gif=True,
        gif_path="team36_temperature.gif",
        gif_fps=8,
        save_benchmark_csv=True,
        benchmark_output_dir=None,
        verbose_steps=True,
    )

    print("TEAM36 weakly coupled run finished.")
    print(f"TEAM36 table-based min skin depth [mm]: {10.0 * result.setup.params.min_skin_depth_cm:.6g}")
    print(f"EM billet shell thickness [mm]: {10.0 * result.setup.params.billet_shell_thickness_cm:.6g}")
    print(f"EM billet shell mesh size [mm]: {10.0 * result.setup.params.effective_em_billet_shell_mesh_size_cm:.6g}")
    print(f"Heat billet core mesh size [mm]: {10.0 * result.setup.params.effective_heat_billet_core_mesh_size_cm:.6g}")
    print(f"Heat billet shell mesh size [mm]: {10.0 * result.setup.params.effective_heat_billet_shell_mesh_size_cm:.6g}")
    print(f"q_em -> q_heat transfer mode: {result.coupler.q_em_to_heat.transfer_mode}")
    print(f"Turn pitch [cm]: {result.setup.params.turn_pitch_cm:.6g}")
    print(f"Turn axial gap [cm]: {result.setup.params.turn_gap_cm:.6g}")
    print(f"Turn copper area [cm2]: {result.setup.params.turn_copper_area_cm2:.6g}")
    print(f"Final min T [degC]: {np.min(result.T_hist[-1]) - 273.15:.6g}")
    print(f"Final max T [degC]: {np.max(result.T_hist[-1]) - 273.15:.6g}")
    print(f"Last EM power [W]: {result.coupler.last_power_em_w:.6g}")
    print(f"Last heat power [W]: {result.coupler.last_power_heat_w:.6g}")
    print(f"Last heat core power [W]: {result.coupler.last_power_heat_by_material_w.get('billet_core', np.nan):.6g}")
    print(f"Last heat shell power [W]: {result.coupler.last_power_heat_by_material_w.get('billet_shell', np.nan):.6g}")

    if result.gif_path is not None:
        print(f"Saved GIF: {result.gif_path}")

    if result.benchmark_output_dir is not None:
        print(f"Saved benchmark CSV outputs: {result.benchmark_output_dir}")

    plt.show()
