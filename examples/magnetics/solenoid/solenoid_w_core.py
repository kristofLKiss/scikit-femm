from skfem.visuals.matplotlib import draw
import numpy as np

from scikit_femm.geometry.primitives import Geometry, Line, Node
from scikit_femm.mesh.problem import skFemProblem, get_si
from scikit_femm.core.general import Boundary, FemmFields, LengthUnit, AnalysisDomain
from scikit_femm.physics.magnetic import (
    MagneticMaterial,
    MagneticDirichletModel,
    LinearIsotropicModel,
    LosslessBHCurveModel, MagneticProblem,
)
from scikit_femm.solvers import Solver
from scikit_femm.visualization import *


MU0 = 4.0 * np.pi * 1e-7

IRON_B = [
    0.00,
    0.02,
    0.05,
    0.08,
    0.10,
    0.15,
    0.20,
    0.30,
    0.40,
    0.50,
    0.60,
    0.70,
    0.80,
    0.90,
    1.00,
    1.05,
    1.10,
    1.15,
    1.20,
    1.25,
    1.30,
    1.35,
    1.40,
    1.45,
    1.50,
    1.55,
    1.60,
    1.65,
    1.70,
    1.75,
    1.80,
    1.85,
    1.90,
    1.95,
    2.00,
    2.20,
    2.50,
    3.00,
    4.00,
    5.00,
]

IRON_H = [
    0.000,
    9.360,
    20.000,
    26.506,
    30.000,
    37.955,
    45.000,
    57.406,
    70.000,
    83.902,
    99.482,
    120.000,
    149.624,
    192.087,
    250.000,
    290.498,
    345.574,
    415.363,
    500.000,
    613.934,
    770.053,
    966.145,
    1200.000,
    1498.919,
    1895.118,
    2393.757,
    3000.000,
    3822.610,
    4948.529,
    6350.184,
    8000.000,
    10141.085,
    12944.853,
    16276.195,
    20000.000,
    179154.943,
    417887.358,
    815774.716,
    1611549.431,
    2407324.146,
]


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


def rectangle(r0, z0, r1, z1):
    a = Node(r0, z0)
    b = Node(r1, z0)
    c = Node(r1, z1)
    d = Node(r0, z1)

    l1 = Line(a, b)
    l2 = Line(b, c)
    l3 = Line(c, d)
    l4 = Line(d, a)

    return [a, b, c, d], [l1, l2, l3, l4]


def solenoid_nonlinear_iron(
    n,
    w,
    h,
    radius,
    gap,
    *,
    current=10.0,
    core_r0=0.0,
    core_r1=None,
    core_z_margin=0.5,
):
    """
    Axisymmetric nonlinear material + solver test.

    Units of geometry input:
        centimeters, because problem.magnetic_problem(... LengthUnit.CENTIMETERS ...)

    The added iron region is a rectangular annular core inside the coil:
        core_r0 <= r <= core_r1
    """

    problem = MagneticProblem(out_file="../solenoid_nonlinear_iron.csv")
    problem.define_problem(
        0,
        LengthUnit.CENTIMETERS,
        "axi",
        domain=0,
        polyord=1,
    )

    geo = Geometry()

    # ------------------------------------------------------------------
    # Coil turns
    # ------------------------------------------------------------------

    coil_z0 = -(h + gap) * n / 2
    z0 = coil_z0

    for i in range(n):
        nodes, lines = turn(radius, z0, w, h)
        geo.nodes += nodes
        geo.lines += lines
        z0 += gap + h

    coil_z_min = coil_z0
    coil_z_max = coil_z0 + n * h + (n - 1) * gap

    # ------------------------------------------------------------------
    # Nonlinear iron core inside the coil
    # ------------------------------------------------------------------

    if core_r1 is None:
        # Put the iron inside the inner radius of the winding.
        core_r1 = radius - w / 2 - 0.5

    if core_r1 <= core_r0:
        raise ValueError("core_r1 must be larger than core_r0.")

    core_z0 = coil_z_min + core_z_margin
    core_z1 = coil_z_max - core_z_margin

    if core_z1 <= core_z0:
        raise ValueError("core_z_margin is too large for the coil height.")

    core_nodes, core_lines = rectangle(
        core_r0,
        core_z0,
        core_r1,
        core_z1,
    )

    geo.nodes += core_nodes
    geo.lines += core_lines

    # ------------------------------------------------------------------
    # Outer boundary
    # ------------------------------------------------------------------

    z = (h + gap) * n
    a = Node(0, -z)
    b = Node(10 * radius, -z)
    c = Node(10 * radius, z)
    d = Node(0, z)

    l1 = Line(a, b)  # bottom
    l2 = Line(b, c)  # right truncation
    l3 = Line(c, d)  # top
    l4 = Line(d, a)  # symmetry axis r=0

    geo.nodes += [a, b, c, d]
    geo.lines += [l1, l2, l3, l4]

    problem.create_gmsh_geometry(geo)

    # ------------------------------------------------------------------
    # Boundary conditions
    # ------------------------------------------------------------------

    a0 = Boundary(
        name="a0",
        model=MagneticDirichletModel(A0=0.0),
    )

    problem.add_boundary(a0)

    problem.set_boundary_definition_segment(l1.selection_point(), a0)
    problem.set_boundary_definition_segment(l2.selection_point(), a0)
    problem.set_boundary_definition_segment(l3.selection_point(), a0)
    problem.set_boundary_definition_segment(l4.selection_point(), a0)

    # ------------------------------------------------------------------
    # Materials
    # ------------------------------------------------------------------

    unit = problem.unit
    turn_area_si = (w * unit) * (h * unit)
    J_phi = current / turn_area_si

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
        mesh_size=0.3,
    )

    iron = MagneticMaterial(
        material_name="iron",
        constitutive_model=LosslessBHCurveModel(
            b=IRON_B,
            h=IRON_H,
        ),
        J=0.0,
        Sigma=0.0,
        mesh_size=0.15,
    )

    problem.add_material(copper)
    problem.add_material(air)
    problem.add_material(iron)

    # Air label: must be outside copper and outside iron.
    air_block = Node(2.0 * radius, 0.0)
    problem.define_block_label(air_block, air)

    # Iron label.
    iron_block = Node(
        0.5 * (core_r0 + core_r1),
        0.5 * (core_z0 + core_z1),
    )
    problem.define_block_label(iron_block, iron)

    # Copper labels.
    z0 = coil_z0 + h / 2
    for i in range(n):
        problem.define_block_label(Node(radius, z0), copper)
        z0 += gap + h

    # ------------------------------------------------------------------
    # Mesh
    # ------------------------------------------------------------------

    problem.create_skfem_mesh()

    print("Subdomains:", problem.skmesh.subdomains.keys())
    print("Boundaries :", problem.skmesh.boundaries.keys())

    # ------------------------------------------------------------------
    # Nonlinear Picard solve
    # ------------------------------------------------------------------

    for tol in [1e-4]: #if testing multiple
        problem.precision = tol
        solver = Solver(
            problem,
            omega=0.0,
            max_iter=500,
            relaxation=0.08,
            adaptive_relaxation=True,
            relaxation_min=1e-4,
            relaxation_max=0.5,
        )

        u = solver.solve()

        Bmag = problem.compute_Bmag_elem(u)
        B_iron = Bmag[problem.skmesh.subdomains["iron"]]

        print("\ntol =", tol)
        print("iterations =", solver.n_iter)
        print("final update =", solver.residual_history[-1])
        print("max B iron =", B_iron.max())
        print("mean B iron =", B_iron.mean())
        print("solution norm =", np.linalg.norm(u))

    print("Solved nonlinear iron test.")
    print("  linearproblem:", problem.linearproblem)
    print("  converged    :", solver.converged)
    print("  iterations   :", solver.n_iter)
    print("  final residual:",
          solver.residual_history[-1] if solver.residual_history else None)
    print("  solution norm:", np.linalg.norm(u))

    plot_solution(
        problem,
        u,
        show_mesh=False,
        show_geometry=True,
        save_prefix="solenoid_nonlinear_iron",
    )

    plot_flux_lines_axisym(
        problem,
        u,
        nlevels=35,
        show_mesh=False,
        show_geometry=True,
        background="Bmag",
        save_prefix="solenoid_nonlinear",

    )

    return problem, solver, u


def print_B_stats_by_material(problem, u):
    Bmag = problem.compute_Bmag_elem(u)

    p = problem.skmesh.p
    t = problem.skmesh.t

    rc = np.mean(p[0, t], axis=0)
    zc = np.mean(p[1, t], axis=0)

    for mat_name, elems in problem.skmesh.subdomains.items():
        vals = Bmag[elems]

        i_min = elems[np.argmin(vals)]
        i_max = elems[np.argmax(vals)]

        print(f"\nMaterial: {mat_name}")
        print(f"  min |B|  = {vals.min():.6e} T at r={rc[i_min]:.6e}, z={zc[i_min]:.6e}")
        print(f"  max |B|  = {vals.max():.6e} T at r={rc[i_max]:.6e}, z={zc[i_max]:.6e}")
        print(f"  mean |B| = {vals.mean():.6e} T")

        iron = problem.materials["iron"]
        elems = problem.skmesh.subdomains["iron"]
        B_iron = Bmag[elems]

        nu_iron = iron.reluctivity(
            n_elements=len(elems),
            Bmag=B_iron,
        )

        mu_eff = 1.0 / nu_iron
        mur_eff = mu_eff / MU0

        print("iron mur_eff min :", mur_eff.min())
        print("iron mur_eff mean:", mur_eff.mean())
        print("iron mur_eff max :", mur_eff.max())


if __name__ == "__main__":
    problem, solver, u = solenoid_nonlinear_iron(
        8,
        2,
        2,
        6,
        1,
        current=1000.0,
    )

    print_B_stats_by_material(problem, u)