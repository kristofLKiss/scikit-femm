"""TEAM Workshop Problem 36 setup.

First construction stage:
    - define the 2D axisymmetric geometry,
    - build the electromagnetic problem on the full domain,
    - build the thermal problem on the billet material domain only.

The model uses centimetres for the CAD-like geometry parameters because the
benchmark table gives dimensions in cm.  The skFemProblem converts them to SI
internally via LengthUnit.CENTIMETERS.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from scikit_femm.geometry.primitives import Geometry, Line, Node
from scikit_femm.core.general import Boundary, BoundaryModel, LengthUnit, AnalysisDomain
from scikit_femm.physics.thermal import HeatMaterial, HeatProblem
from scikit_femm.physics.magnetic import (
    MagneticConstitutiveModel,
    MagneticDirichletModel,
    MagneticMaterial,
    LinearIsotropicModel,
)
from scikit_femm.mesh.problem import skFemProblem

MU0 = 4.0 * np.pi * 1e-7


# -----------------------------------------------------------------------------
# TEAM36 tabulated data needed by the first coupled setup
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

# Electrical resistivity [ohm*m].  The benchmark text gives 9.50e-6 at 700 C.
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
], dtype=float)

TEAM36_CP_J_KGK = np.array([
    481.06, 486.09, 494.04, 522.93, 561.03, 599.13, 669.89, 720.13,
], dtype=float)


def steel_sigma_from_temperature(T_c: Any) -> np.ndarray:
    """Return steel electrical conductivity sigma(T) [S/m]."""
    rho = np.interp(np.asarray(T_c, dtype=float), TEAM36_RHOEL_T_C, TEAM36_RHOEL_OHM_M)
    return 1.0 / rho


def steel_lambda_from_temperature(T_c: Any) -> np.ndarray:
    """Return steel thermal conductivity lambda(T) [W/(m*K)]."""
    return np.interp(np.asarray(T_c, dtype=float), TEAM36_LAMBDA_T_C, TEAM36_LAMBDA_W_MK)


def steel_cp_from_temperature(T_c: Any) -> np.ndarray:
    """Return steel heat capacity cp(T) [J/(kg*K)]."""
    return np.interp(np.asarray(T_c, dtype=float), TEAM36_CP_T_C, TEAM36_CP_J_KGK)


# -----------------------------------------------------------------------------
# Temperature-dependent reluctivity model
# -----------------------------------------------------------------------------

class Team36TemperatureMagneticModel(MagneticConstitutiveModel):
    """TEAM36 steel reluctivity model using table inversion.

    The benchmark gives mu20 as a function of H at room temperature.  For the
    finite element Picard update we know Bmag, so each call builds the local
    B(H,T) table and interpolates H(B,T).  The returned coefficient is the
    secant reluctivity:

        nu = H / B
    """

    is_linear = False
    is_history_dependent = False
    coefficient_type = "scalar"

    external_fields = ("T",)
    iteration_fields = ("Bmag",)
    state_update_fields = ()

    def __init__(
        self,
        H_table=TEAM36_H_TABLE,
        mu20_table=TEAM36_MU20_TABLE,
        *,
        Tc=770.0,
        C=20.0,
        temperature_unit="C",
        eps_B=1e-12,
    ):
        self.H_table = np.asarray(H_table, dtype=float)
        self.mu20_table = np.asarray(mu20_table, dtype=float)

        if self.H_table.ndim != 1 or self.mu20_table.ndim != 1:
            raise ValueError("H_table and mu20_table must be 1D arrays.")
        if self.H_table.size != self.mu20_table.size:
            raise ValueError("H_table and mu20_table must have the same length.")
        if self.H_table.size < 2:
            raise ValueError("At least two magnetic table points are required.")

        order = np.argsort(self.H_table)
        self.H_table = self.H_table[order]
        self.mu20_table = self.mu20_table[order]

        if np.any(np.diff(self.H_table) <= 0.0):
            raise ValueError("H_table must be strictly increasing.")
        if np.any(self.mu20_table < 0.0):
            raise ValueError("mu20_table values must be non-negative.")

        positive = np.flatnonzero(self.mu20_table > 0.0)
        if positive.size:
            self.mu20_table = self.mu20_table.copy()
            self.mu20_table[0] = self.mu20_table[positive[0]]

        self.Tc = float(Tc)
        self.C = float(C)
        self.temperature_unit = str(temperature_unit).upper()
        self.eps_B = float(eps_B)

        if self.C <= 0.0:
            raise ValueError("C must be positive.")
        if self.temperature_unit not in ("C", "K"):
            raise ValueError("temperature_unit must be 'C' or 'K'.")

    def _as_element_array(self, name, value, n_elements):
        arr = np.asarray(value, dtype=float)

        if arr.ndim == 0:
            return np.full(n_elements, float(arr), dtype=float)
        if arr.ndim != 1:
            raise ValueError(f"Field '{name}' must be scalar or 1D array. Got shape {arr.shape}.")
        if arr.size != n_elements:
            raise ValueError(f"Field '{name}' has size {arr.size}, expected {n_elements}.")

        return arr

    def _temperature_celsius(self, T):
        T = np.asarray(T, dtype=float)
        if self.temperature_unit == "K":
            return T - 273.15
        return T

    def f_temperature(self, T):
        T = self._temperature_celsius(T)
        T1 = self.Tc + self.C * np.log(0.9)
        T2 = T1 + 0.1 * self.C * np.log(0.1)

        f = np.empty_like(T, dtype=float)
        low = T < T1
        high = ~low

        f[low] = 1.0 - np.exp((T[low] - self.Tc) / self.C)
        f[high] = np.exp(10.0 * (T2 - T[high]) / self.C)

        return np.maximum(f, 0.0)

    def _build_B_table(self, fT):
        mu_r_table = 1.0 + float(fT) * self.mu20_table
        B_table = MU0 * mu_r_table * self.H_table

        if np.any(np.diff(B_table) <= 0.0):
            raise ValueError(
                "Transformed TEAM36 magnetic table is not strictly increasing; "
                "cannot invert B(H,T) safely."
            )

        return B_table, mu_r_table

    def reluctivity(self, *, n_elements: int, state: Any = None, **fields) -> np.ndarray:
        if "Bmag" not in fields:
            raise ValueError("Team36TemperatureMagneticModel requires Bmag.")
        if "T" not in fields:
            raise ValueError("Team36TemperatureMagneticModel requires T.")

        Bmag = self._as_element_array("Bmag", fields["Bmag"], n_elements)
        T = self._as_element_array("T", fields["T"], n_elements)
        Bsafe = np.maximum(np.abs(Bmag), self.eps_B)
        fT = self.f_temperature(T)
        H = np.empty_like(Bsafe)

        if np.allclose(fT, fT[0]):
            B_table, mu_r_table = self._build_B_table(fT[0])
            inside = Bsafe <= B_table[-1]
            H[inside] = np.interp(Bsafe[inside], B_table, self.H_table)
            H[~inside] = Bsafe[~inside] / (MU0 * mu_r_table[-1])
        else:
            for i in range(n_elements):
                B_table, mu_r_table = self._build_B_table(fT[i])
                if Bsafe[i] <= B_table[-1]:
                    H[i] = np.interp(Bsafe[i], B_table, self.H_table)
                else:
                    H[i] = Bsafe[i] / (MU0 * mu_r_table[-1])

        return H / Bsafe

    def __str__(self):
        return (
            "Team36TemperatureMagneticModel("
            f"n_points={self.H_table.size}, Tc={self.Tc}, C={self.C}, "
            f"temperature_unit='{self.temperature_unit}', "
        )


# -----------------------------------------------------------------------------
# Geometry parameters and builders
# -----------------------------------------------------------------------------

@dataclass(frozen=True)
class Team36Parameters:
    # Geometry, benchmark values in cm.
    billet_length_cm: float = 100.0
    coil_length_cm: float = 100.0
    billet_radius_cm: float = 3.0
    coil_inner_radius_cm: float = 4.8
    turn_axial_length_cm: float = 4.0
    turn_radial_width_cm: float = 2.0
    turn_count_half: int = 8

    # Air-box extension, in cm.
    air_radius_cm: float = 18.0
    air_zmax_cm: float = 65.0

    # Excitation.
    frequency_hz: float = 2000.0
    current_rms_a: float = 3500.0

    # Material constants used for the initial uncoupled setup.
    copper_sigma_s_m: float = 58.0e6
    steel_density_kg_m3: float = 7850.0
    initial_temperature_c: float = 20.0

    # Mesh sizes, in cm because the geometry is passed in centimetres.
    billet_mesh_size_cm: float = 0.6
    copper_mesh_size_cm: float = 0.35
    air_mesh_size_cm: float = 2.0

    precision: float = 1e-8
    polyord: int = 1

    @property
    def half_length_cm(self) -> float:
        return 0.5 * self.billet_length_cm

    @property
    def turn_gap_cm(self) -> float:
        if self.turn_count_half <= 1:
            return 0.0
        available_gap = self.half_length_cm - self.turn_count_half * self.turn_axial_length_cm
        return available_gap / (self.turn_count_half - 1)

    @property
    def coil_outer_radius_cm(self) -> float:
        return self.coil_inner_radius_cm + self.turn_radial_width_cm


@dataclass
class Team36Problems:
    em_problem: skFemProblem
    heat_problem: HeatProblem
    params: Team36Parameters
    geometry: Geometry
    magnetic_boundaries: dict[str, Boundary]
    thermal_boundaries: dict[str, Boundary]


def rectangle_open(r0, z0, r1, z1, *, include_bottom=True, include_right=True, include_top=True, include_left=True):
    """Return rectangle nodes and selectable line dictionary in model units."""
    a = Node(r0, z0)
    b = Node(r1, z0)
    c = Node(r1, z1)
    d = Node(r0, z1)

    lines = {}
    if include_bottom:
        lines["bottom"] = Line(a, b)
    if include_right:
        lines["right"] = Line(b, c)
    if include_top:
        lines["top"] = Line(c, d)
    if include_left:
        lines["left"] = Line(d, a)

    return [a, b, c, d], lines


def turn(r_inner, z0, w_radial, h_axial):
    """Return one rectangular copper turn cross-section."""
    nodes, lines = rectangle_open(
        r_inner,
        z0,
        r_inner + w_radial,
        z0 + h_axial,
    )
    return nodes, list(lines.values())


def build_team36_geometry(params: Team36Parameters):
    """Build the half-axisymmetric TEAM36 wire geometry."""
    geo = Geometry()
    named_lines = {}
    turn_centers = []

    # Outer air box: r in [0, air_radius], z in [0, air_zmax].
    nodes, lines = rectangle_open(
        0.0,
        0.0,
        params.air_radius_cm,
        params.air_zmax_cm,
    )
    geo.nodes += nodes
    geo.lines += list(lines.values())
    named_lines["air_bottom_symmetry"] = lines["bottom"]
    named_lines["air_outer_radius"] = lines["right"]
    named_lines["air_top"] = lines["top"]
    named_lines["axis"] = lines["left"]

    # Billet uses the symmetry plane and axis from the air box; only add its
    # internal material-interface cuts.
    nodes, lines = rectangle_open(
        0.0,
        0.0,
        params.billet_radius_cm,
        params.half_length_cm,
        include_bottom=False,
        include_left=False,
    )
    geo.nodes += nodes
    geo.lines += list(lines.values())
    named_lines["billet_outer_radius"] = lines["right"]
    named_lines["billet_top"] = lines["top"]

    # Copper turns in the half coil.
    pitch = params.turn_axial_length_cm + params.turn_gap_cm
    z0 = 0.5 * params.turn_gap_cm
    for i in range(params.turn_count_half):
        nodes, lines = turn(
            params.coil_inner_radius_cm,
            z0,
            params.turn_radial_width_cm,
            params.turn_axial_length_cm,
        )
        geo.nodes += nodes
        geo.lines += lines
        turn_centers.append(Node(
            params.coil_inner_radius_cm + 0.5 * params.turn_radial_width_cm,
            z0 + 0.5 * params.turn_axial_length_cm,
        ))
        z0 += pitch

    return geo, named_lines, turn_centers


# -----------------------------------------------------------------------------
# Problem builders
# -----------------------------------------------------------------------------

def build_team36_em_problem(
    params: Team36Parameters | None = None,
    *,
    mesh_file="team36.msh",
    out_file="team36.csv",
    create_mesh=True,
    verbose=1,
):
    """Create the TEAM36 electromagnetic problem on the full EM domain."""
    params = params or Team36Parameters()

    problem = skFemProblem(out_file=out_file, mesh_file=mesh_file)
    problem.magnetic_problem(
        params.frequency_hz,
        LengthUnit.CENTIMETERS,
        "axi",
        dtype=complex,
        precision=params.precision,
        domain=AnalysisDomain.FREQUENCY,
        polyord=params.polyord,
    )

    geometry, named_lines, turn_centers = build_team36_geometry(params)
    problem.create_gmsh_geometry(geometry)

    magnetic_boundaries = {
        "a0": Boundary(name="a0", model=MagneticDirichletModel(A0=0.0)),
    }

    # Tag-only thermal boundaries; these are not assembled in the EM solve.
    thermal_boundaries = {
        "billet_outer_radius": Boundary(name="billet_outer_radius", model=BoundaryModel()),
        "billet_top": Boundary(name="billet_top", model=BoundaryModel()),
    }

    for boundary in [*magnetic_boundaries.values(), *thermal_boundaries.values()]:
        problem.add_boundary(boundary)

    # Magnetic Dirichlet boundary on the symmetry axis and far-field box.
    a0 = magnetic_boundaries["a0"]
    problem.set_boundary_definition_segment(named_lines["axis"].selection_point(), a0)
    problem.set_boundary_definition_segment(named_lines["air_outer_radius"].selection_point(), a0)
    problem.set_boundary_definition_segment(named_lines["air_top"].selection_point(), a0)

    # Thermal interface tags for the later TH solve/post-processing.
    problem.set_boundary_definition_segment(
        named_lines["billet_outer_radius"].selection_point(),
        thermal_boundaries["billet_outer_radius"],
    )
    problem.set_boundary_definition_segment(
        named_lines["billet_top"].selection_point(),
        thermal_boundaries["billet_top"],
    )

    unit = problem.unit
    turn_area_si = (
        params.turn_radial_width_cm * unit
        * params.turn_axial_length_cm * unit
    )
    J_phi = params.current_rms_a / turn_area_si

    billet = MagneticMaterial(
        material_name="billet",
        constitutive_model=Team36TemperatureMagneticModel(temperature_unit="C"),
        Sigma=steel_sigma_from_temperature(params.initial_temperature_c).item(),
        J=0.0,
        gradV=0.0,
        mesh_size=params.billet_mesh_size_cm,
    )

    copper = MagneticMaterial(
        material_name="copper",
        constitutive_model=LinearIsotropicModel(mu=MU0),
        Sigma=params.copper_sigma_s_m,
        J=J_phi,
        gradV=0.0,
        mesh_size=params.copper_mesh_size_cm,
    )

    air = MagneticMaterial(
        material_name="air",
        constitutive_model=LinearIsotropicModel(mu=MU0),
        Sigma=0.0,
        J=0.0,
        gradV=0.0,
        mesh_size=params.air_mesh_size_cm,
    )

    problem.add_material(billet)
    problem.add_material(copper)
    problem.add_material(air)

    problem.define_block_label(
        Node(0.5 * params.billet_radius_cm, 0.5 * params.half_length_cm),
        billet,
    )
    problem.define_block_label(
        Node(0.75 * params.air_radius_cm, 0.75 * params.air_zmax_cm),
        air,
    )
    for center in turn_centers:
        problem.define_block_label(center, copper)

    if create_mesh:
        problem.create_skfem_mesh(verbose=verbose)

    # Only the magnetic boundary should be active during EM assembly.  The
    # thermal boundary tags remain in the mesh as named facet groups.
    problem.boundaries = magnetic_boundaries

    # Nonlinear mu(T,B) needs an external temperature field even for the first
    # uncoupled EM solve.
    problem.fields["T"] = float(params.initial_temperature_c)

    return problem, geometry, magnetic_boundaries, thermal_boundaries


def build_team36_heat_problem(
    em_problem: skFemProblem,
    params: Team36Parameters | None = None,
    thermal_boundaries: dict[str, Boundary] | None = None,
):
    """Create the TEAM36 thermal problem, assembled only on the billet region."""
    params = params or Team36Parameters()
    T0 = params.initial_temperature_c

    billet_heat = HeatMaterial(
        material_name="billet",
        k=steel_lambda_from_temperature(T0).item(),
        rho=params.steel_density_kg_m3,
        cp=steel_cp_from_temperature(T0).item(),
        q=0.0,
        mesh_size=params.billet_mesh_size_cm,
    )

    heat_problem = HeatProblem(
        em_problem,
        materials={"billet": billet_heat},
        precision=params.precision,
    )

    heat_problem.boundaries = thermal_boundaries or {}
    heat_problem.fields["T"] = float(T0)

    return heat_problem


def build_team36_problems(
    params: Team36Parameters | None = None,
    *,
    mesh_file="team36.msh",
    out_file="team36.csv",
    create_mesh=True,
    verbose=1,
):
    """Build EM and TH problem containers for TEAM36."""
    params = params or Team36Parameters()

    em_problem, geometry, magnetic_boundaries, thermal_boundaries = build_team36_em_problem(
        params,
        mesh_file=mesh_file,
        out_file=out_file,
        create_mesh=create_mesh,
        verbose=verbose,
    )
    heat_problem = build_team36_heat_problem(
        em_problem,
        params,
        thermal_boundaries=thermal_boundaries,
    )

    return Team36Problems(
        em_problem=em_problem,
        heat_problem=heat_problem,
        params=params,
        geometry=geometry,
        magnetic_boundaries=magnetic_boundaries,
        thermal_boundaries=thermal_boundaries,
    )


if __name__ == "__main__":
    setup = build_team36_problems(create_mesh=True, verbose=1)
    print("TEAM36 setup created")
    print("EM materials:", list(setup.em_problem.materials.keys()))
    print("TH materials:", list(setup.heat_problem.materials.keys()))
    print("EM active boundaries:", list(setup.em_problem.boundaries.keys()))
    print("TH active/tag boundaries:", list(setup.heat_problem.boundaries.keys()))
