"""Axisymmetric heat-problem smoke example on a solenoid-like geometry.

Geometry units are centimetres, converted to SI by skFemProblem through
LengthUnit.CENTIMETERS.  The thermal solve itself uses SI units:
    T    [K]
    k    [W/(m*K)]
    rho  [kg/m^3]
    cp   [J/(kg*K)]
    q    [W/m^3]

Boundary choice in this example:
    - copper turns: volumetric heat source q_copper
    - surrounding material: iron
    - left boundary r=0: symmetry / insulated, qn = 0
    - top and bottom: insulated, qn = 0
    - right outer radius: fixed temperature T_outer

This is intentionally a small standalone test case for HeatProblem, not a
coupled EM-TH model yet.
"""

from __future__ import annotations

from dataclasses import dataclass

import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
from skfem import Basis, ElementTriP1

from scikit_femm.geometry.primitives import Geometry, Line, Node
from scikit_femm.core.general import Boundary, FemmFields, LengthUnit, AnalysisDomain
from scikit_femm.physics.thermal import (
    HeatDirichletModel,
    HeatFluxModel,
    HeatMaterial,
    HeatProblem,
)
from scikit_femm.mesh.problem import skFemProblem, get_si
from scikit_femm.solvers import Solver
from scikit_femm.visualization import draw_problem_geometry
from scikit_femm.visualization import animate_temperature_history

@dataclass(frozen=True)
class HeatSolenoidParams:
    n_turns: int = 8
    turn_w_cm: float = 2.0
    turn_h_cm: float = 2.0
    radius_cm: float = 6.0
    gap_cm: float = 1.0

    # Outer iron box, relative to coil dimensions.
    outer_radius_factor: float = 3.0
    outer_z_factor: float = 1.0

    # Thermal material data.
    q_copper_w_m3: float = 2.0e7
    T_initial_K: float = 293.15
    T_outer_K: float = 293.15

    copper_k_w_mK: float = 385.0
    copper_rho_kg_m3: float = 8960.0
    copper_cp_j_kgK: float = 385.0

    iron_k_w_mK: float = 35.0
    iron_rho_kg_m3: float = 7850.0
    iron_cp_j_kgK: float = 500.0

    # Mesh sizes are in geometry units, i.e. cm.
    copper_mesh_cm: float = 0.25
    iron_mesh_cm: float = 0.60

    # Time integration.
    t_end_s: float = 9000.0
    n_time_points: int = 120

    precision: float = 1.0e-8


def turn(radius: float, z0: float, w: float, h: float):
    """Return one rectangular turn cross-section in model units."""
    a = Node(radius - w / 2.0, z0)
    b = Node(radius + w / 2.0, z0)
    c = Node(radius + w / 2.0, z0 + h)
    d = Node(radius - w / 2.0, z0 + h)

    return [a, b, c, d], [Line(a, b), Line(b, c), Line(c, d), Line(d, a)]


def plot_temperature(problem: HeatProblem, T, *, save_prefix: str | None = None, title: str | None = None):
    """Plot nodal temperature on a triangular mesh."""
    T = np.asarray(T, dtype=float).reshape(-1)
    p = problem.skmesh.p
    t = problem.skmesh.t

    triang = mtri.Triangulation(p[0], p[1], triangles=t.T)

    fig, ax = plt.subplots(figsize=(8, 6))
    im = ax.tripcolor(
        triang,
        T,
        shading="gouraud",
    )
    fig.colorbar(im, ax=ax, label="T [K]")

    draw_problem_geometry(
        problem,
        ax,
        color="k",
        linewidth=1.2,
        alpha=1.0,
    )

    if problem.geomtype == "axi":
        ax.set_xlabel("r [m]")
        ax.set_ylabel("z [m]")
    else:
        ax.set_xlabel("x [m]")
        ax.set_ylabel("y [m]")

    ax.set_aspect("equal")
    ax.set_title(title or "Temperature field")
    plt.tight_layout()

    if save_prefix is not None:
        fig.savefig(f"{save_prefix}_temperature.png", dpi=200, bbox_inches="tight")

    return fig, ax


def build_heat_solenoid_problem(params: HeatSolenoidParams | None = None):
    """Build only the thermal FE problem on a solenoid-like axisymmetric geometry."""
    params = params or HeatSolenoidParams()

    # Use skFemProblem only as geometry/mesh container.  HeatProblem receives
    # the mesh, element type, boundaries, and geometry references afterwards.
    geom_problem = skFemProblem(
        out_file="heat_solenoid.csv",
        mesh_file="heat_solenoid.msh",
    )
    geom_problem.field = FemmFields.HEAT_FLOW
    geom_problem.domain = AnalysisDomain.TIME
    geom_problem.geomtype = "axi"
    geom_problem.unit = get_si(LengthUnit.CENTIMETERS)
    geom_problem.elemtype = ElementTriP1()
    geom_problem.precision = params.precision
    geom_problem.dtype = np.float64
    geom_problem.depth = 1.0

    geo = Geometry()

    # Copper turns, centred around z=0.
    z0 = -(params.turn_h_cm + params.gap_cm) * params.n_turns / 2.0
    turn_centres: list[Node] = []

    for _ in range(params.n_turns):
        nodes, lines = turn(
            params.radius_cm,
            z0,
            params.turn_w_cm,
            params.turn_h_cm,
        )
        geo.nodes += nodes
        geo.lines += lines
        turn_centres.append(Node(params.radius_cm, z0 + 0.5 * params.turn_h_cm))
        z0 += params.turn_h_cm + params.gap_cm

    # Outer iron domain.
    z_extent = params.outer_z_factor * (params.turn_h_cm + params.gap_cm) * params.n_turns
    r_outer = params.outer_radius_factor * params.radius_cm

    a = Node(0.0, -z_extent)
    b = Node(r_outer, -z_extent)
    c = Node(r_outer, z_extent)
    d = Node(0.0, z_extent)

    bottom = Line(a, b)
    right = Line(b, c)
    top = Line(c, d)
    left = Line(d, a)

    geo.nodes += [a, b, c, d]
    geo.lines += [bottom, right, top, left]

    geom_problem.create_gmsh_geometry(geo)

    # Boundaries.  Insulation is explicit zero Neumann.  It would be natural
    # even without a boundary tag, but explicit tags are useful for checking.
    b_left_sym = Boundary("left_symmetry", HeatFluxModel(qn=0.0))
    b_bottom_ins = Boundary("bottom_insulated", HeatFluxModel(qn=0.0))
    b_top_ins = Boundary("top_insulated", HeatFluxModel(qn=0.0))
    b_right_T = Boundary("outer_fixed_temperature", HeatDirichletModel(T0=params.T_outer_K))

    for bc in (b_left_sym, b_bottom_ins, b_top_ins, b_right_T):
        geom_problem.add_boundary(bc)

    geom_problem.set_boundary_definition_segment(left.selection_point(), b_left_sym)
    geom_problem.set_boundary_definition_segment(bottom.selection_point(), b_bottom_ins)
    geom_problem.set_boundary_definition_segment(top.selection_point(), b_top_ins)
    geom_problem.set_boundary_definition_segment(right.selection_point(), b_right_T)

    # Thermal materials.  Copper has an imposed volumetric heat source.
    copper = HeatMaterial(
        material_name="copper",
        k=params.copper_k_w_mK,
        rho=params.copper_rho_kg_m3,
        cp=params.copper_cp_j_kgK,
        q=params.q_copper_w_m3,
        mesh_size=params.copper_mesh_cm,
    )
    iron = HeatMaterial(
        material_name="iron",
        k=params.iron_k_w_mK,
        rho=params.iron_rho_kg_m3,
        cp=params.iron_cp_j_kgK,
        q=0.0,
        mesh_size=params.iron_mesh_cm,
    )

    geom_problem.add_material(copper)
    geom_problem.add_material(iron)

    # One background block label for iron and one label per copper turn.
    geom_problem.define_block_label(Node(0.25 * params.radius_cm, 0.0), iron)

    for centre in turn_centres:
        geom_problem.define_block_label(centre, copper)

    geom_problem.create_skfem_mesh()

    heat_problem = HeatProblem(
        geom_problem,
        materials={
            "copper": copper,
            "iron": iron,
        },
        boundaries=geom_problem.boundaries,
        precision=params.precision,
        dtype=np.float64,
    )

    return heat_problem, params


def solve_heat_solenoid(params: HeatSolenoidParams | None = None):
    heat_problem, params = build_heat_solenoid_problem(params)

    basis = Basis(heat_problem.skmesh, heat_problem.elemtype)
    T0 = np.full(basis.N, params.T_initial_K, dtype=float)

    times = np.linspace(0.0, params.t_end_s, params.n_time_points)

    solver = Solver(
        heat_problem,
        times=times,
        max_iter=1,
        initial_solution=T0,
    )

    T_hist = solver.solve()
    T_final = T_hist[-1]

    plot_temperature(
        heat_problem,
        T_final,
        save_prefix="heat_solenoid",
        title=f"Temperature after {times[-1]:.1f} s",
    )

    print("[heat diagnostics]")
    print(f"nodes        = {basis.N}")
    print(f"elements     = {heat_problem.skmesh.t.shape[1]}")
    print(f"time steps   = {len(times)}")
    print(f"T min [K]    = {np.min(T_final):.6g}")
    print(f"T max [K]    = {np.max(T_final):.6g}")
    print(f"T mean [K]   = {np.mean(T_final):.6g}")

    plt.show()

    # T_hist is the return value of solver.solve() in TIME domain.
    # times is the same numpy array/list that you passed to Solver(..., times=times).
    fig, ax, anim = animate_temperature_history(
        heat_problem,
        T_hist,
        times=times,
        save_path="heat_solenoid_temperature.gif",
        interval=150,
        fps=6,
        title_prefix="Heat-up",
        in_celsius=False,
    )

    return heat_problem, solver, T_hist


if __name__ == "__main__":
    solve_heat_solenoid()

