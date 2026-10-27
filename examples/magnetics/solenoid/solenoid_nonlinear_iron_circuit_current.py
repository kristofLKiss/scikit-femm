from skfem.visuals.matplotlib import draw
import numpy as np

from scikit_femm.geometry.primitives import Geometry, Line, Node
from scikit_femm.mesh.problem import skFemProblem, get_si
from scikit_femm.core.general import Boundary, FemmFields, LengthUnit, AnalysisDomain
from scikit_femm.physics.magnetic import (
    MagneticMaterial,
    MagneticDirichletModel,
    LinearIsotropicModel,
    LosslessBHCurveModel,
    FEMMNonlinearHysteresisBHModel,
)
from scikit_femm.coupling.circuits import FieldCircuit, CurrentSource
from scikit_femm.solvers import Solver
from scikit_femm.visualization import *
from scikit_femm.post.magnetic import OhmicLossPostprocessor
from scipy.sparse.linalg import norm as sparse_norm

MU0 = 4.0 * np.pi * 1e-7

IRON_B = [
    0,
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
    freq_hz=0.0,
    copper_sigma=58.0e6,
    excitation="circuit_current",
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

    excitation:
        "circuit_current"  -> solid conductor current constraint; J=0, Sigma=copper_sigma
        "j_source"         -> old impressed-J model; J=current/turn_area, Sigma=copper_sigma
        "stranded_fixed_j" -> simple stranded approximation; J=current/turn_area, Sigma=0

    In this geometry all turns use the same material name "copper".  Therefore
    a single FieldCircuit attached to ["copper"] constrains the total current
    of all copper subdomains.  To represent current per turn, the source value
    is n*current.
    """

    problem = skFemProblem(out_file="../solenoid_nonlinear_iron.csv")
    omega = 2.0 * np.pi * freq_hz
    problem.magnetic_problem(
        freq_hz,
        LengthUnit.CENTIMETERS,
        "axi",
        domain=AnalysisDomain.FREQUENCY,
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

    excitation = str(excitation).lower()
    if excitation not in {"circuit_current", "j_source", "stranded_fixed_j"}:
        raise ValueError(
            "excitation must be one of: 'circuit_current', 'j_source', 'stranded_fixed_j'."
        )

    if excitation == "circuit_current":
        # The terminal current is imposed by the field-circuit constraint.
        # Do not also impose J, otherwise the excitation is counted twice.
        copper_J = 0.0
        copper_Sigma = copper_sigma
        copper_circuit = "coil"
    elif excitation == "j_source":
        # Old model: impressed current density plus conducting mass term.
        copper_J = J_phi
        copper_Sigma = copper_sigma
        copper_circuit = None
    else:  # stranded_fixed_j
        # Simple stranded approximation: homogenized imposed J, no conductor eddy currents.
        copper_J = J_phi
        copper_Sigma = 0.0
        copper_circuit = None

    copper = MagneticMaterial(
        material_name="copper",
        constitutive_model=LinearIsotropicModel(mu=MU0),
        J=copper_J,
        Sigma=copper_Sigma,
        circuit=copper_circuit,
        mesh_size=0.05,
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
        constitutive_model=FEMMNonlinearHysteresisBHModel(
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

    if excitation == "circuit_current":
        # One material name covers n disconnected copper turn regions, so the
        # circuit source is the total current through all copper regions.
        problem.add_field_circuit(
            FieldCircuit(
                name="coil",
                materials=["copper"],
                source=CurrentSource(
                    name="I_coil_total",
                    value=n * current,
                ),
            )
        )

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
    print("Excitation :", excitation)
    print("current per turn [A] =", current)
    print("target total circuit current [A] =", n * current if excitation == "circuit_current" else None)

    # ------------------------------------------------------------------
    # Nonlinear Picard solve
    # ------------------------------------------------------------------

    for tol in [1e-6]: #if testing multiple
        problem.precision = tol
        solver = Solver(
            problem,
            omega=omega,
            max_iter=500,
            relaxation=0.08,
            adaptive_relaxation=True,
            relaxation_min=1e-4,
            relaxation_max=0.5,
        )

        u = solver.solve()
        print_ac_diagnostics(problem, solver, u, freq_hz)
        print_circuit_diagnostics(problem, u)
        print_ac_balance(problem, u)
        print_free_dof_residual(problem, solver, u)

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

def print_ac_diagnostics(problem, solver, u, freq_hz):
        omega = 2.0 * np.pi * freq_hz

        u_norm = np.linalg.norm(u)
        u_re_norm = np.linalg.norm(np.real(u))
        u_im_norm = np.linalg.norm(np.imag(u))
        im_ratio = u_im_norm / max(u_norm, 1e-300)

        print("\n[AC diagnostics]")
        print("freq_hz      =", freq_hz)
        print("omega        =", omega)
        print("u dtype      =", u.dtype)
        print("is complex   =", np.iscomplexobj(u))
        print("||u||        =", u_norm)
        print("||Re(u)||    =", u_re_norm)
        print("||Im(u)||    =", u_im_norm)
        print("Im/Re ratio  =", u_im_norm / max(u_re_norm, 1e-300))
        print("Im/total     =", im_ratio)

        if problem.M_total is not None:
            print("||M_total||  =", sparse_norm(problem.M_total))

        if problem.K_linear is not None:
            K_eff = problem.K_linear.copy()
            if problem.K_nonlinear is not None:
                K_eff = K_eff + problem.K_nonlinear
            print("||K_eff||    =", sparse_norm(K_eff))

        try:
            pp = OhmicLossPostprocessor(
                name="P_eddy_copper",
                materials=["copper"],
                omega=omega,
            )
            pp.prepare(problem)
            print("P_eddy_copper =", pp.evaluate(u, problem=problem))
        except Exception as exc:
            print("P_eddy_copper unavailable:", exc)

def field_system_parts(problem, solver=None):
    K = problem.K_linear.copy()

    if problem.K_nonlinear is not None:
        K = K + problem.K_nonlinear

    if problem.M_total is not None:
        K = K + problem.M_total

    rhs = problem.rhs_total.copy()

    if solver is not None and getattr(solver, "Kb", None) is not None:
        K = K + solver.Kb

    if solver is not None and getattr(solver, "rb", None) is not None:
        rhs = rhs + solver.rb

    return K, rhs


def field_circuit_column_contribution(problem):
    if not getattr(problem, "circuit_terms", None):
        return 0.0

    contrib = None
    for term in problem.circuit_terms:
        name = term["name"]
        g = problem.circuit_gradV.get(name, 0.0)
        S_field = term.get("S_field", term.get("S"))
        c = S_field * g
        contrib = c if contrib is None else contrib + c

    return 0.0 if contrib is None else contrib


def print_circuit_diagnostics(problem, u):
    if not getattr(problem, "circuit_terms", None):
        return

    print("\n[circuit diagnostics]")
    print("circuit gradV =", getattr(problem, "circuit_gradV", {}))

    try:
        currents = problem.evaluate_circuit_currents(u)
        print("circuit currents =", currents)
        for term in problem.circuit_terms:
            name = term["name"]
            print(f"target current {name} =", term.get("target_current", "?"))
    except Exception as exc:
        print("circuit current evaluation unavailable:", exc)


def print_free_dof_residual(problem, solver, u):
    K, rhs = field_system_parts(problem, solver)

    # FE equation includes the circuit gradV column contribution.
    r = K @ u + field_circuit_column_contribution(problem) - rhs

    n = rhs.size
    if solver.D is None:
        I = np.arange(n)
    else:
        D = np.asarray(solver.D, dtype=int)
        I = np.setdiff1d(np.arange(n), D)

    print("\n[free dof residual, field rows only]")
    print("||r_all||/||rhs||  =", np.linalg.norm(r) / max(np.linalg.norm(rhs), 1e-300))
    print("||r_free||/||rhs_free|| =",
          np.linalg.norm(r[I]) / max(np.linalg.norm(rhs[I]), 1e-300))

def print_ac_balance(problem, u):
    K = problem.K_linear.copy()

    if problem.K_nonlinear is not None:
        K = K + problem.K_nonlinear

    M = problem.M_total
    rhs = problem.rhs_total

    Ku = K @ u
    Mu = M @ u if M is not None else 0.0
    Cgu = field_circuit_column_contribution(problem)

    residual = Ku + Mu + Cgu - rhs

    print("\n[AC balance, field rows only]")
    print("||K u||       =", np.linalg.norm(Ku))
    print("||M u||       =", np.linalg.norm(Mu))
    print("||C g||       =", np.linalg.norm(Cgu) if not np.isscalar(Cgu) else abs(Cgu))
    print("||rhs||       =", np.linalg.norm(rhs))
    print("||M u||/||K u|| =",
          np.linalg.norm(Mu) / max(np.linalg.norm(Ku), 1e-300))

    print("||res||/||rhs|| =",
          np.linalg.norm(residual) / max(np.linalg.norm(rhs), 1e-300))

    print("||Re(rhs)||   =", np.linalg.norm(np.real(rhs)))
    print("||Im(rhs)||   =", np.linalg.norm(np.imag(rhs)))
    print("rhs Im/Re     =",
          np.linalg.norm(np.imag(rhs)) / max(np.linalg.norm(np.real(rhs)), 1e-300))

    print("||Re(Ku)||    =", np.linalg.norm(np.real(Ku)))
    print("||Im(Ku)||    =", np.linalg.norm(np.imag(Ku)))
    print("||Re(Mu)||    =", np.linalg.norm(np.real(Mu)))
    print("||Im(Mu)||    =", np.linalg.norm(np.imag(Mu)))
    print("||Re(Cg)||    =", np.linalg.norm(np.real(Cgu)) if not np.isscalar(Cgu) else abs(np.real(Cgu)))
    print("||Im(Cg)||    =", np.linalg.norm(np.imag(Cgu)) if not np.isscalar(Cgu) else abs(np.imag(Cgu)))

if __name__ == "__main__":
    problem, solver, u = solenoid_nonlinear_iron(
        8,
        1,
        1,
        6,
        1,
        current=1000.0,
        freq_hz=50.0,
        copper_sigma=58.0e6,
        excitation="circuit_current",
    )

    Bmag = problem.compute_Bmag_elem(u)
    B_iron = Bmag[problem.skmesh.subdomains["iron"]]


    print("max B iron =", B_iron.max())
    print("mean B iron =", B_iron.mean())
    print("||Im(u)|| / ||u|| =", np.linalg.norm(np.imag(u)) / max(np.linalg.norm(u), 1e-300))