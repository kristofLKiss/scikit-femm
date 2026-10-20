from __future__ import annotations

import numpy as np

from scikit_femm.geometry.primitives import Geometry, Line, Node
from scikit_femm.mesh.problem import skFemProblem
from scikit_femm.core.general import Boundary, LengthUnit, AnalysisDomain
from scikit_femm.physics.magnetic import MagneticMaterial, MagneticDirichletModel, LinearIsotropicModel, MagneticProblem
from scikit_femm.coupling.circuits import FieldCircuit, CurrentSource
from scikit_femm.solvers import Solver
from scikit_femm.post.magnetic import PointValuePostprocessor, PointFluxDensityPostprocessor

MU0 = 4.0 * np.pi * 1e-7


def turn(radius, z0, w, h):
    a = Node(radius - w / 2, z0)
    b = Node(radius + w / 2, z0)
    c = Node(radius + w / 2, z0 + h)
    d = Node(radius - w / 2, z0 + h)
    return [a, b, c, d], [Line(a, b), Line(b, c), Line(c, d), Line(d, a)]


def build_solenoid_problem(
    *,
    n=8,
    w=2.0,
    h=2.0,
    radius=6.0,
    gap=1.0,
    mode="fixed_j",
    I_turn=10.0,
    sigma_circuit=58.0e6,
    mesh_size=0.2,
):
    """
    Build the same axisymmetric solenoid in two excitation modes.

    mode="fixed_j":
        Sigma = 0, J = I_turn / turn_area.

    mode="circuit_current":
        Sigma = sigma_circuit, J = 0, one solid FieldCircuit over all copper
        regions.  Because all n turns share the same material/subdomain name,
        the source current must be n*I_turn to reproduce J = I_turn/A in every
        turn at omega=0.
    """
    problem = MagneticProblem(out_file=f"../solenoid_{mode}.csv", mesh_file=f"mesh_{mode}.msh")
    problem.define_problem(
        0,
        LengthUnit.CENTIMETERS,
        "axi",
        domain=AnalysisDomain.FREQUENCY,
        polyord=1,
    )

    geo = Geometry()

    z0 = -(h + gap) * n / 2
    for _ in range(n):
        nodes, lines = turn(radius, z0, w, h)
        geo.nodes += nodes
        geo.lines += lines
        z0 += gap + h

    z = (h + gap) * n
    a = Node(0, -z)
    b = Node(10 * radius, -z)
    c = Node(10 * radius, z)
    d = Node(0, z)
    l1, l2, l3, l4 = Line(a, b), Line(b, c), Line(c, d), Line(d, a)
    geo.nodes += [a, b, c, d]
    geo.lines += [l1, l2, l3, l4]

    problem.create_gmsh_geometry(geo)

    a0 = Boundary(name="a0", model=MagneticDirichletModel(A0=0.0))
    problem.add_boundary(a0)
    for line in (l1, l2, l3, l4):
        problem.set_boundary_definition_segment(line.selection_point(), a0)

    unit = problem.unit
    turn_area_si = (w * unit) * (h * unit)

    if mode == "fixed_j":
        J_phi = I_turn / turn_area_si
        Sigma = 0.0
        circuit_name = None
    elif mode == "circuit_current":
        J_phi = 0.0
        Sigma = sigma_circuit
        circuit_name = "coil"
    else:
        raise ValueError("mode must be 'fixed_j' or 'circuit_current'.")

    copper = MagneticMaterial(
        material_name="copper",
        constitutive_model=LinearIsotropicModel(mu=MU0),
        J=J_phi,
        Sigma=Sigma,
        circuit=circuit_name,
        mesh_size=mesh_size,
    )
    air = MagneticMaterial(
        material_name="air",
        constitutive_model=LinearIsotropicModel(mu=MU0),
        J=0.0,
        Sigma=0.0,
        mesh_size=mesh_size,
    )
    problem.add_material(copper)
    problem.add_material(air)

    problem.define_block_label(Node(radius / 4.0, 0.0), air)

    z0 = -(h + gap) * n / 2 + h / 2
    for _ in range(n):
        problem.define_block_label(Node(radius, z0), copper)
        z0 += gap + h

    if mode == "circuit_current":
        problem.add_field_circuit(
            FieldCircuit(
                name="coil",
                materials=["copper"],
                source=CurrentSource(name="I_coil_total", value=n * I_turn),
                length=1.0,  # irrelevant for current source; kept for future voltage ports
            )
        )

    problem.create_skfem_mesh()
    return problem


def solve_problem(problem):
    solver = Solver(problem, omega=0.0, max_iter=1)
    return solver.solve()


def probe(problem, u):
    points = np.array([
        [0.010, 0.020, 0.030],
        [0.000, 0.000, 0.000],
    ])

    pp_A = PointValuePostprocessor(name="A", points=points).prepare(problem)
    pp_B = PointFluxDensityPostprocessor(name="B", points=points).prepare(problem)
    return {
        "A": pp_A.evaluate(u, problem=problem),
        "B": pp_B.evaluate(u, problem=problem),
    }


def run_compare(n=8, w=2.0, h=2.0, radius=6.0, gap=1.0, I_turn=10.0):
    p_j = build_solenoid_problem(
        n=n, w=w, h=h, radius=radius, gap=gap,
        mode="fixed_j", I_turn=I_turn,
    )
    u_j = solve_problem(p_j)
    out_j = probe(p_j, u_j)

    p_c = build_solenoid_problem(
        n=n, w=w, h=h, radius=radius, gap=gap,
        mode="circuit_current", I_turn=I_turn,
    )
    u_c = solve_problem(p_c)
    out_c = probe(p_c, u_c)
    I_eval = p_c.evaluate_circuit_currents(u_c)["coil"]

    print("fixed-J probe A:", out_j["A"])
    print("circuit probe A:", out_c["A"])
    print("relative A error:", np.linalg.norm(out_c["A"] - out_j["A"]) / max(np.linalg.norm(out_j["A"]), 1.0))
    print("fixed-J probe Bmag:", out_j["B"]["Bmag"])
    print("circuit probe Bmag:", out_c["B"]["Bmag"])
    print("evaluated total circuit current:", I_eval)
    print("target total current:", n * I_turn)

    return p_j, u_j, p_c, u_c


if __name__ == "__main__":
    run_compare()
