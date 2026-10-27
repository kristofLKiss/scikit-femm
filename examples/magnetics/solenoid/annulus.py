import math
import numpy as np
import matplotlib
# matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

from scikit_femm.geometry.primitives import Geometry, CircleArc, Node
from scikit_femm.core.general import Boundary, LengthUnit, AnalysisDomain, AutoMeshOption
from scikit_femm.physics.magnetic import (
    MagneticProblem,
    MagneticMaterial,
    LinearIsotropicModel,
    MagneticArcSineTangentialHModel,
    MagneticDirichletModel,
)
from scikit_femm.solvers import Solver
from scikit_femm.visualization import draw_problem_geometry, plot_solution


MU0 = 4.0 * np.pi * 1e-7


def add_circle_as_four_arcs(geo, center, radius, reverse=False):
    """
    Full circle from four CircleArc objects.

    Coordinates are in the model unit used by define_problem().
    Here: centimeters.
    """
    p0 = Node(+radius, 0.0)
    p1 = Node(0.0, +radius)
    p2 = Node(-radius, 0.0)
    p3 = Node(0.0, -radius)

    pts = [p0, p1, p2, p3]
    if reverse:
        pts = [p0, p3, p2, p1]

    for pt in pts:
        geo.add_node(pt)

    for a, b in zip(pts, pts[1:] + pts[:1]):
        geo.add_arc(CircleArc(a, center, b))


def annulus_with_arcs(r_inner_cm=2.0, r_outer_cm=5.0):
    """
    Gyuru domain: ket koncentrikus kor.
    A center node-ot explicit hozzaadjuk, mert CircleArc.add_arc csak
    a start/end pontokat menti automatikusan.
    """
    center = Node(0.0, 0.0)

    geo = Geometry()
    geo.add_node(center)

    add_circle_as_four_arcs(geo, center, r_outer_cm, reverse=False)
    add_circle_as_four_arcs(geo, center, r_inner_cm, reverse=True)

    return geo


def arc_ids_at_radius(problem, radius_cm, tol=1e-9):
    """
    Kivalogatja azokat a gmsh arc id-kat, amelyek geometriai sugara radius_cm.
    Azert nem select_arc_segment-et hasznalok, mert az jelenleg a centrum
    tavolsaga alapjan valaszt, ez koncentrikus iveknel nem egyertelmu.
    """
    ids = []

    for arc_id, arc in problem.arcs.items():
        r0 = math.hypot(
            arc.start_pt.x - arc.center_pt.x,
            arc.start_pt.y - arc.center_pt.y,
        )
        r1 = math.hypot(
            arc.end_pt.x - arc.center_pt.x,
            arc.end_pt.y - arc.center_pt.y,
        )

        if abs(r0 - radius_cm) < tol and abs(r1 - radius_cm) < tol:
            ids.append(arc_id)

    if len(ids) != 4:
        raise RuntimeError(
            f"Expected 4 arcs at radius {radius_cm} cm, got {len(ids)}: {ids}"
        )

    return ids


def plot_planar_flux_lines(
    problem,
    u,
    *,
    nlevels=25,
    show_mesh=False,
    show_geometry=True,
    filename="annulus_planar_flux.png",
):
    """
    Planar Az formulation:
    flux lines are Az contour lines.
    """
    if problem.geomtype != "planar":
        raise ValueError("This plotter is for planar Az problems only.")

    p = problem.skmesh.p
    t = problem.skmesh.t
    triang = mtri.Triangulation(p[0], p[1], triangles=t.T)

    A = np.real(np.asarray(u).reshape(-1))
    Bmag = problem.compute_Bmag_elem(u)

    fig, ax = plt.subplots(figsize=(7.0, 6.0))

    pc = ax.tripcolor(
        triang,
        facecolors=Bmag,
        shading="flat",
    )
    fig.colorbar(pc, ax=ax, label="|B| [T]")

    if np.ptp(A) > 0.0:
        ax.tricontour(
            triang,
            A,
            levels=nlevels,
            colors="white",
            linewidths=0.8,
        )

    if show_mesh:
        ax.triplot(triang, linewidth=0.25, alpha=0.35)

    if show_geometry:
        draw_problem_geometry(problem, ax=ax)

    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    # ax.set_title("Planar annulus: |B| and Az flux lines")
    fig.tight_layout()
    fig.savefig(filename, dpi=400)
    plt.close(fig)


def magnetic_annulus_arc_example(
    *,
    r_inner_cm=2.0,
    r_outer_cm=5.0,
    depth_cm=1.0,
    mesh_size_cm=0.25,
    H0=1000.0,
    mode=2,
    phase=0.0,
):
    problem = MagneticProblem(
        out_file="annulus_arc_planar.csv",
        mesh_file="annulus_arc_planar.msh",
    )

    problem.define_problem(
        freq=0.0,
        unit=LengthUnit.CENTIMETERS,
        type="planar",
        depth=depth_cm,
        domain=AnalysisDomain.FREQUENCY,
        polyord=1,
        precision=1e-8,
    )

    geo = annulus_with_arcs(
        r_inner_cm=r_inner_cm,
        r_outer_cm=r_outer_cm,
    )
    problem.create_gmsh_geometry(geo)

    outer_h = Boundary(
        name="outer_sine_tangential_H",
        model=MagneticArcSineTangentialHModel(
            center=(0.0, 0.0),  # SI coords; origin miatt cm/m ugyanaz
            H0=H0,
            mode=mode,
            phase=phase,
        ),
    )

    inner_dirichlet = Boundary(
        name="inner_A0",
        model=MagneticDirichletModel(A0=0.0),
    )

    problem.add_boundary(outer_h)
    problem.add_boundary(inner_dirichlet)

    outer_arc_ids = arc_ids_at_radius(problem, r_outer_cm)
    inner_arc_ids = arc_ids_at_radius(problem, r_inner_cm)

    problem.selected1d = outer_arc_ids
    problem.set_arc_segment_prop(
        maxsegdeg=3.0,
        propname=outer_h.name,
        hide=0,
        group=0,
    )
    problem.clear_selected()

    problem.selected1d = inner_arc_ids
    problem.set_arc_segment_prop(
        maxsegdeg=3.0,
        propname=inner_dirichlet.name,
        hide=0,
        group=0,
    )
    problem.clear_selected()

    air = MagneticMaterial(
        material_name="air",
        constitutive_model=LinearIsotropicModel(mu=MU0),
        J=0.0,
        Sigma=0.0,
        auto_mesh=AutoMeshOption.CUSTOM_MESH,
        mesh_size=mesh_size_cm,
    )
    problem.add_material(air)

    # Any point inside the annulus, not inside the hole.
    label_radius_cm = 0.5 * (r_inner_cm + r_outer_cm)
    problem.define_block_label(Node(label_radius_cm, 0.0), air)

    problem.create_skfem_mesh()

    solver = Solver(problem, omega=0.0, max_iter=1)
    u = solver.solve()

    plot_solution(
        problem,
        u,
        show_mesh=False,
        show_geometry=True,
        save_prefix="annulus_arc_planar",
    )

    plot_planar_flux_lines(
        problem,
        u,
        nlevels=30,
        show_mesh=True,
        show_geometry=True,
        filename="annulus_planar_flux.png",
    )

    return problem, u


if __name__ == "__main__":
    problem, u = magnetic_annulus_arc_example()