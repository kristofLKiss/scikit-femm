import numpy as np
import matplotlib.pyplot as plt

from scikit_femm.geometry.primitives import Geometry, Line, Node
from scikit_femm.mesh.problem import skFemProblem
from scikit_femm.core.general import Boundary, LengthUnit, AnalysisDomain
from scikit_femm.physics.magnetic import (
    MagneticMaterial,
    MagneticDirichletModel,
    LinearIsotropicModel,
)
from scikit_femm.visualization import draw_problem_geometry

MU0 = 4.0 * np.pi * 1e-7


def rectangle(x0, y0, w, h):
    """
    Create a closed rectangular contour from lower-left corner.

    Coordinates are in the active problem unit.
    For TEAM32 here: millimeters.
    """
    a = Node(x0, y0)
    b = Node(x0 + w, y0)
    c = Node(x0 + w, y0 + h)
    d = Node(x0, y0 + h)

    l1 = Line(a, b)
    l2 = Line(b, c)
    l3 = Line(c, d)
    l4 = Line(d, a)

    return [a, b, c, d], [l1, l2, l3, l4]
def add_rectangle_to_geometry(geo, x0, y0, w, h):
    nodes, lines = rectangle(x0, y0, w, h)
    geo.nodes += nodes
    geo.lines += lines
    return nodes, lines
def build_team32_geometry(*,mesh_file="team32.msh",out_file="team32.csv",airbox_margin=60.0,mesh_size_iron=2.0,mesh_size_air=3.0,mesh_size_copper=2.0):
    problem = skFemProblem(
        out_file=out_file,
        mesh_file=mesh_file,
    )

    problem.magnetic_problem(
        0.0,
        LengthUnit.MILLIMETERS,
        "planar",
        domain=AnalysisDomain.TIME,
        polyord=1,
        depth=2.4,  # 5 * 0.48 mm laminations
    )

    geo = Geometry()

    # ------------------------------------------------------------------
    # Core geometry
    # ------------------------------------------------------------------
    core_x0 = -87.25
    core_y0 = -87.5
    core_w = 174.5
    core_h = 175.0

    core_nodes, core_lines = add_rectangle_to_geometry(
        geo,
        core_x0,
        core_y0,
        core_w,
        core_h,
    )

    # Left air window
    left_window_x0 = core_x0 + 30.0
    left_window_y0 = core_y0 + 25.0
    window_w = 42.25
    window_h = 120.0

    left_window_nodes, left_window_lines = add_rectangle_to_geometry(
        geo,
        left_window_x0,
        left_window_y0,
        window_w,
        window_h,
    )

    # Right air window
    right_window_x0 = core_x0 + 102.25
    right_window_y0 = core_y0 + 25.0

    right_window_nodes, right_window_lines = add_rectangle_to_geometry(
        geo,
        right_window_x0,
        right_window_y0,
        window_w,
        window_h,
    )

    # ------------------------------------------------------------------
    # Coil geometry
    # ------------------------------------------------------------------
    coil_w = 5.0
    coil_h = 115.0
    coil_y0 = -60
    airgap = 1

    coil_x0s = [core_x0-airgap-coil_w,core_x0+30+airgap,51.25,88.25]

    coil_rects = []
    for x0 in coil_x0s:
        nodes, lines = add_rectangle_to_geometry(
            geo,
            x0,
            coil_y0,
            coil_w,
            coil_h,
        )
        coil_rects.append((nodes, lines))


    xmin = min(core_x0, min(coil_x0s)) - airbox_margin
    xmax = max(core_x0 + core_w, max(x + coil_w for x in coil_x0s)) + airbox_margin
    ymin = min(core_y0, coil_y0) - airbox_margin
    ymax = max(core_y0 + core_h, coil_y0 + coil_h) + airbox_margin

    airbox_nodes, airbox_lines = add_rectangle_to_geometry(
            geo,
            xmin,
            ymin,
            xmax - xmin,
            ymax - ymin,
        )

    # ------------------------------------------------------------------
    # Create gmsh wire geometry
    # ------------------------------------------------------------------
    problem.create_gmsh_geometry(geo)

    # ------------------------------------------------------------------
    # Boundary condition on external airbox or core box
    # ------------------------------------------------------------------
    a0 = Boundary(
        name="a0",
        model=MagneticDirichletModel(A0=0.0),
    )
    problem.add_boundary(a0)

    boundary_lines = airbox_lines

    for line in boundary_lines:
        problem.set_boundary_definition_segment(
            line.selection_point(),
            a0,
        )

    # ------------------------------------------------------------------
    # Materials
    # ------------------------------------------------------------------
    iron = MagneticMaterial(
        material_name="iron",
        constitutive_model=LinearIsotropicModel(mu=MU0 * 1000.0),
        J=0.0,
        Sigma=0.0,
        mesh_size=mesh_size_iron,
    )

    air = MagneticMaterial(
        material_name="air",
        constitutive_model=LinearIsotropicModel(mu=MU0),
        J=0.0,
        Sigma=0.0,
        mesh_size=mesh_size_air,
    )

    c_in = MagneticMaterial(
        material_name="c_in",
        constitutive_model=LinearIsotropicModel(mu=MU0),
        J=0.0,
        Sigma=0.0,
        mesh_size=mesh_size_copper,
    )

    c_out = MagneticMaterial(
        material_name="c_out",
        constitutive_model=LinearIsotropicModel(mu=MU0),
        J=0.0,
        Sigma=0.0,
        mesh_size=mesh_size_copper,
    )

    problem.add_material(iron)
    problem.add_material(air)
    problem.add_material(c_in)
    problem.add_material(c_out)

    # ------------------------------------------------------------------
    # Material labels requested by user
    # ------------------------------------------------------------------
    problem.define_block_label(Node(0.0, 0.0), iron)

    problem.define_block_label(Node(-40.0, 0.0), air)
    problem.define_block_label(Node(40.0, 0.0), air)

    problem.define_block_label(Node(-92.0, 0.0), c_in)
    problem.define_block_label(Node(-55.0, 0.0), c_out)
    problem.define_block_label(Node(52.25, 0.0), c_in)
    problem.define_block_label(Node(89.25, 0.0), c_out)
    problem.define_block_label(Node(0.0, core_y0 + core_h + 0.5 * airbox_margin), air)
    return problem, geo
def draw_team32_geometry():
    fig, ax = plt.subplots(figsize=(9, 7))
    draw_problem_geometry(
        problem,
        ax,
        color="k",
        linewidth=1.2,
        alpha=1.0,
        draw_blocklabels=True,
        blocklabel_color="tab:red",
        blocklabel_size=8,
    )

    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title("TEAM 32 CASE2 geometry skeleton")

    plt.tight_layout()
    plt.show()

    return problem
def case2_voltage_waveform(times,*,frequency=10.0,v1_peak=11.8,v5_peak=11.8,):
    omega = 2.0 * np.pi * float(frequency)
    return (
        float(v1_peak) * np.sin(omega * times)
        + float(v5_peak) * np.sin(5.0 * omega * times)
    )
def team32_gradV_from_voltage_divider(times,*,unit,turns=90,depth_mm=2.4,width_mm=5.0,Rw=0.32,Rconn=11.1,frequency=10.0,v1_peak=11.8,v5_peak=11.8):
    Us = team32_voltage_waveform(
        times,
        frequency=frequency,
        v1_peak=v1_peak,
        v5_peak=v5_peak,
    )
    Uw = Us * float(Rw) / (float(Rconn) + 2.0 * float(Rw))
    depth = float(depth_mm) * unit
    width = float(width_mm) * unit
    l_turn = 2.0 *(depth +  coil_w + 32*unit)
    gradw = Uw / (float(turns) * l_turn)
    A_coil = coil_w * coil_h
    sigma_eff = float(turns)**2 * l_turn / (float(Rw) * A_coil)
    return {
        "gradw": gradw,
        "sigma_eff":sigma_eff,
    }

if __name__ == "__main__":
    problem, geo = build_team32_geometry()
    draw_team32_geometry()
    tiprof = team32_gradV_from_voltage_divider(
        times,
        unit=problem.unit,
        turns=90,
        depth_mm=2.4,
        width_mm=5.0,
        Rw=0.32,
        Rconn=11.1,
        frequency=10.0,
        v1_peak=11.8,
        v5_peak=11.8,
    )

    problem.materials["c_in"].J = 0.0
    problem.materials["c_out"].J = 0.0
    sigma_eff =float(turns) * float(l_turn) / (float(Rw) * float(side_area))
    problem.materials["c_in"].Sigma = tiprof["sigma_eff"]
    problem.materials["c_out"].Sigma = tiprof["sigma_eff"]

    problem.materials["c_in"].gradV = +tiprof["gradw"]
    problem.materials["c_out"].gradV = -tiprof["gradw"]