from skfem.visuals.matplotlib import draw
import numpy as np
from scikit_femm.geometry.primitives import Geometry, Line, Node
from scikit_femm.mesh.problem import skFemProblem,get_si
from scikit_femm.core.general import Boundary,FemmFields,LengthUnit,AnalysisDomain
from scikit_femm.physics.magnetic import MagneticMaterial, MagneticDirichletModel, LinearIsotropicModel, MagneticProblem
from scikit_femm.solvers import Solver
from scikit_femm.visualization import *
MU0 = 4.0 * np.pi * 1e-7

def turn(radius, z0, w, h):
    a = Node(radius - w / 2, z0)
    b = Node(radius + w / 2, z0)
    c = Node(radius + w / 2, z0 + h)
    d = Node(radius - w / 2, z0 + h)

    l1 = Line(a, b)
    l2 = Line(b, c)
    l3 = Line(c, d)
    l4 = Line(d, a)

    return [a, b, c, d], [l1, l2, l3, l4]


def solenoid(n, w, h, radius, gap):
    """
    :param n:  number of the turns
    :param w:  width of a single turn
    :param h:  height of a turn
    :param radius: the mean radius of the turn
    :return: the inductance of the coil
    """

    problem = MagneticProblem(out_file="../solenoid.csv")
    problem.define_problem(0, LengthUnit.CENTIMETERS, "axi",domain=0,polyord=1)

    geo = Geometry()

    z0 = -(h + gap) * n / 2
    for i in range(n):
        nodes, lines = turn(radius, z0, w, h)

        geo.nodes += nodes
        geo.lines += lines

        z0 += gap + h

    # set boundary
    z = (h + gap) * n
    a = Node(0, -z)
    b = Node(10 * radius, -z)
    c = Node(10 * radius, z)
    d = Node(0, z)

    l1 = Line(a, b)
    l2 = Line(b, c)
    l3 = Line(c, d)
    l4 = Line(d, a)

    geo.nodes += [a, b, c, d]
    geo.lines += [l1, l2, l3, l4]

    problem.create_gmsh_geometry(geo)

    # Boundary conditions
    a0 = Boundary(
        name="a0",
        model=MagneticDirichletModel(A0=0.0),
    )
    problem.add_boundary(a0)
    problem.set_boundary_definition_segment(l1.selection_point(), a0)
    problem.set_boundary_definition_segment(l2.selection_point(), a0)
    problem.set_boundary_definition_segment(l3.selection_point(), a0)
    problem.set_boundary_definition_segment(l4.selection_point(), a0)

    # Materials
    unit = problem.unit
    turn_area_si = (w * unit) * (h * unit)
    J_phi = 10 / turn_area_si
    copper = MagneticMaterial(
        material_name="copper",
        constitutive_model=LinearIsotropicModel(mu=MU0),
        J=J_phi,
        Sigma=58.0e6,
        mesh_size=0.2,
    )
    air = MagneticMaterial(
        material_name="air",
        constitutive_model=LinearIsotropicModel(mu=MU0),
        J=0.0,
        Sigma=0.0,
        mesh_size=0.2,
    )
    problem.add_material(copper)
    problem.add_material(air)
    air_block = Node(radius / 4.0, 0.0)
    problem.define_block_label(air_block, air)
    # turns
    z0 = -(h + gap) * n / 2 + h / 2
    for i in range(n):
        problem.define_block_label(Node(radius, z0), copper)
        z0 += gap + h

    # Create our mesh...
    problem.create_skfem_mesh()
    # Some visibility commands
    # ax = draw(problem.skmesh,subdomain = "air")
    # ax.show()

    solver = Solver(
        problem,
        omega=0.0,
        max_iter=1,
    )

    u = solver.solve()

    plot_solution(
        problem,
        u,
        show_mesh=False,
        show_geometry=True,
        save_prefix="solenoid",
    )

    plot_flux_lines_axisym(
        problem,
        u,
        nlevels=25,
        show_mesh=False,
        show_geometry=True,
        background="Bmag",
    )

    pps = PostprocessorSet()

    pps.add(
        PointValuePostprocessor(
            name="A_at_probe_points",
            points=np.array([
                [0.010, 0.020, 0.030],  # x or r
                [0.000, 0.000, 0.000],  # y or z
            ]),
        )
    )
if __name__ == '__main__':

    problem = solenoid(8, 2, 2, 6, 1)

