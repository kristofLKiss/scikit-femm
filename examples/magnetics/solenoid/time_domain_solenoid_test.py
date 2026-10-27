from scikit_femm.physics.magnetic import MagneticProblem
from skfem.visuals.matplotlib import draw
from skfem import Basis, LinearForm
import numpy as np
import matplotlib.pyplot as plt

from scikit_femm.geometry.primitives import Geometry, Line, Node
from scikit_femm.mesh.problem import skFemProblem, get_si
from scikit_femm.core.general import Boundary, FemmFields, LengthUnit, AnalysisDomain
from scikit_femm.physics.magnetic import (
    MagneticMaterial,
    MagneticDirichletModel,
    LinearIsotropicModel,
)
from scikit_femm.post.magnetic import LinearMagneticEnergyPostprocessor
from scikit_femm.solvers import Solver
from scikit_femm.visualization import *

MU0 = 4.0 * np.pi * 1e-7


@LinearForm
def axisym_cross_section_integral(v, w):
    """
    Current through an axisymmetric coil cross-section.
    This is NOT 2*pi*r weighted.
    """
    return v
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
def rl_backward_euler_current(times, U_profile, R, L, I0=0.0):
    """
    Discrete R-L reference using the same implicit Euler idea as the FEM solver.

        L*(I_k - I_{k-1})/dt + R*I_k = U_k

    Therefore:

        I_k = (I_{k-1} + dt/L*U_k) / (1 + dt*R/L)
    """

    times = np.asarray(times, dtype=float)
    U_profile = np.asarray(U_profile, dtype=float)

    I = np.zeros_like(times)
    I[0] = I0

    for k in range(1, len(times)):
        dt = times[k] - times[k - 1]
        I[k] = (I[k - 1] + dt * U_profile[k] / L) / (1.0 + dt * R / L)

    return I
def rl_exact_piecewise_constant_current(times, U_profile, R, L, I0=0.0):
    """
    Exact R-L current for piecewise-constant voltage over each time interval.

        I(t_k) = I_inf + (I(t_{k-1}) - I_inf)*exp(-dt/tau)

    with

        I_inf = U_k/R
    """

    times = np.asarray(times, dtype=float)
    U_profile = np.asarray(U_profile, dtype=float)

    I = np.zeros_like(times)
    I[0] = I0

    tau = L / R

    for k in range(1, len(times)):
        dt = times[k] - times[k - 1]
        I_inf = U_profile[k] / R
        I[k] = I_inf + (I[k - 1] - I_inf) * np.exp(-dt / tau)

    return I
def measure_axisym_series_current(problem, u_now, u_prev, dt, material_name, n_turns):
    """
    Measure the series current from the conducting coil domains.

    The copper material is used on all turns, therefore integrating over the
    full 'copper' subdomain gives approximately n_turns * I_turn.
    We divide by n_turns to get the series current.

    Current density model:

        J_phi = J - sigma*gradV - sigma*dA_phi/dt

    For this voltage-driven test J = 0.
    """

    basis = Basis(problem.skmesh, problem.elemtype, elements=material_name)
    c = axisym_cross_section_integral.assemble(basis)

    mat = problem.materials[material_name]
    runtime = problem.material_runtime.get(material_name, {})

    sigma = float(runtime.get("Sigma", getattr(mat, "Sigma", 0.0)) or 0.0)
    J = float(runtime.get("J", getattr(mat, "J", 0.0)) or 0.0)
    gradV = float(runtime.get("gradV", getattr(mat, "gradV", 0.0)) or 0.0)

    u_now = np.asarray(u_now).reshape(-1)
    u_prev = np.asarray(u_prev).reshape(-1)

    dA_dt = (u_now - u_prev) / float(dt)

    area_total = float(c @ np.ones_like(u_now))

    I_source_all_turns = (J - sigma * gradV) * area_total
    I_induced_all_turns = -sigma * float(c @ dA_dt)

    I_all_turns = I_source_all_turns + I_induced_all_turns

    return I_all_turns / float(n_turns)
def analytic_coil_resistance(n, w, h, radius, sigma, unit):
    """
    Series resistance of N circular turns.

        R = N*2*pi*r / (sigma*S)

    where:

        S = w*h

    Geometry inputs are in problem units.
    The unit argument converts them to SI.
    """

    r_si = radius * unit
    w_si = w * unit
    h_si = h * unit

    turn_area_si = w_si * h_si
    mean_turn_length = 2.0 * np.pi * r_si

    R = n * mean_turn_length / (sigma * turn_area_si)

    return {
        "R": R,
        "r_si": r_si,
        "turn_area_si": turn_area_si,
        "mean_turn_length": mean_turn_length,
    }
def make_voltage_profile(times, Uapp):
    U = np.zeros_like(times, dtype=float)
    U[:len(times) // 2] = float(Uapp)
    return U
def compute_Lref_from_dc_energy(problem, *, I_test, turn_area_si):
    """
    Compute reference inductance from a DC current-driven FEM solve.

        L_ref = 2*Wm/I_test^2

    The same current I_test is imposed in every turn.
    Therefore the magnetic energy corresponds to the complete N-turn coil.

    This modifies the problem temporarily, then restores the relevant fields.
    """

    copper = problem.materials["copper"]

    saved = {
        "domain": problem.domain,
        "frequency": getattr(problem, "frequency", 0.0),
        "omega": getattr(problem, "omega", 0.0),
        "fields": dict(getattr(problem, "fields", {})),
        "copper_J": copper.J,
        "copper_Sigma": copper.Sigma,
        "copper_gradV": copper.gradV,
        "material_runtime": dict(getattr(problem, "material_runtime", {})),
        "boundary_runtime": dict(getattr(problem, "boundary_runtime", {})),
        "K_linear": getattr(problem, "K_linear", None),
        "K_nonlinear": getattr(problem, "K_nonlinear", None),
        "M_total": getattr(problem, "M_total", None),
        "rhs_total": getattr(problem, "rhs_total", None),
        "linearproblem": getattr(problem, "linearproblem", True),
    }

    try:
        # Static DC magnetic solve.
        # No eddy current mass term, no voltage gradient.
        problem.domain = AnalysisDomain.FREQUENCY
        problem.frequency = 0.0
        problem.omega = 0.0
        problem.fields = {}

        copper.J = float(I_test) / float(turn_area_si)
        copper.Sigma = 0.0
        copper.gradV = 0.0

        dc_solver = Solver(
            problem,
            omega=0.0,
        )

        u_dc = dc_solver.solve()

        pp_energy = LinearMagneticEnergyPostprocessor(
            name="Wm_dc",
            materials=None,
            use_real_matrix=True,
        ).prepare(problem)

        Wm = pp_energy.evaluate(u_dc, problem=problem)
        L_ref = 2.0 * Wm / (float(I_test) ** 2)

        return {
            "L_ref": L_ref,
            "Wm": Wm,
            "u_dc": u_dc,
            "I_test": float(I_test),
        }

    finally:
        problem.domain = saved["domain"]
        problem.frequency = saved["frequency"]
        problem.omega = saved["omega"]
        problem.fields = saved["fields"]

        copper.J = saved["copper_J"]
        copper.Sigma = saved["copper_Sigma"]
        copper.gradV = saved["copper_gradV"]

        problem.material_runtime = saved["material_runtime"]
        problem.boundary_runtime = saved["boundary_runtime"]

        problem.K_linear = saved["K_linear"]
        problem.K_nonlinear = saved["K_nonlinear"]
        problem.M_total = saved["M_total"]
        problem.rhs_total = saved["rhs_total"]
        problem.linearproblem = saved["linearproblem"]

def solenoid_voltage_step_test(
    n,
    w,
    h,
    radius,
    gap,
    *,
    Uapp=1.0,
    t_end=0.2,
    n_steps=100,
    sigma_cu=58.0e6,
    I_test_dc=1.0,
    plot=True,
    plot_field=False,
):
    """
    Voltage-driven transient test of an axisymmetric air-core solenoid.

    Workflow:
        1. Build geometry and mesh.
        2. Compute R_ref analytically from copper path length and cross-section.
        3. Compute L_ref from DC FEM magnetic energy.
        4. Run transient voltage-driven solve.
        5. Compare measured FEM current to lumped R-L reference.
    """

    problem = MagneticProblem(out_file="../solenoid_voltage_step.csv")

    problem.define_problem(
        0,
        LengthUnit.CENTIMETERS,
        "axi",
        domain=AnalysisDomain.TIME,
        polyord=1,
    )

    geo = Geometry()

    z0 = -(h + gap) * n / 2
    for i in range(n):
        nodes, lines = turn(radius, z0, w, h)

        geo.nodes += nodes
        geo.lines += lines

        z0 += gap + h

    # Outer boundary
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

    # Time and voltage profile
    times = np.linspace(0.0, float(t_end), int(n_steps))
    U_profile = make_voltage_profile(times,Uapp)
    r_si = radius * problem.unit
    # Terminal voltage Uapp is distributed over N series turns.
    # Per turn:
    #     U_turn = Uapp/N
    # Circumferential electric field:
    #     E_phi = U_turn/(2*pi*r)
    # Now:
    #     J_phi = J - sigma*gradV - sigma*dA_phi/dt
    # Positive applied voltage is represented by negative gradV.
    gradV_profile = -U_profile / (n * 2.0 * np.pi * r_si)

    # Materials
    copper = MagneticMaterial(
        material_name="copper",
        constitutive_model=LinearIsotropicModel(mu=MU0),
        J=0.0,
        Sigma=sigma_cu,
        gradV=gradV_profile,
        mesh_size=0.2,
    )

    air = MagneticMaterial(
        material_name="air",
        constitutive_model=LinearIsotropicModel(mu=MU0),
        J=0.0,
        Sigma=0.0,
        gradV=0.0,
        mesh_size=0.2,
    )

    problem.add_material(copper)
    problem.add_material(air)

    air_block = Node(radius / 4.0, 0.0)
    problem.define_block_label(air_block, air)

    # Turns
    z0 = -(h + gap) * n / 2 + h / 2
    for i in range(n):
        problem.define_block_label(Node(radius, z0), copper)
        z0 += gap + h

    # Mesh
    problem.create_skfem_mesh()

    # ------------------------------------------------------------
    # 1) Reference resistance from copper geometry
    # ------------------------------------------------------------
    rdata = analytic_coil_resistance(
        n=n,
        w=w,
        h=h,
        radius=radius,
        sigma=sigma_cu,
        unit=problem.unit,
    )

    R_ref = rdata["R"]
    turn_area_si = rdata["turn_area_si"]

    # ------------------------------------------------------------
    # 2) Reference inductance from DC FEM magnetic energy
    # ------------------------------------------------------------
    dc_data = compute_Lref_from_dc_energy(
        problem,
        I_test=I_test_dc,
        turn_area_si=turn_area_si,
    )

    L_ref = dc_data["L_ref"]
    Wm_dc = dc_data["Wm"]
    tau_ref = L_ref / R_ref

    # ------------------------------------------------------------
    # 3) Restore transient voltage excitation
    # ------------------------------------------------------------
    problem.domain = AnalysisDomain.TIME
    problem.frequency = 0.0
    problem.omega = 0.0
    problem.fields = {}

    copper = problem.materials["copper"]
    copper.J = 0.0
    copper.Sigma = sigma_cu
    copper.gradV = gradV_profile

    air = problem.materials["air"]
    air.J = 0.0
    air.Sigma = 0.0
    air.gradV = 0.0

    # ------------------------------------------------------------
    # 4) Transient solve
    # ------------------------------------------------------------
    solver = Solver(
        problem,
        times=times,
        max_iter=1,
    )

    solutions = solver.solve()

    # ------------------------------------------------------------
    # 5) Lumped references using FEM-energy L_ref
    # ------------------------------------------------------------
    I_be = rl_backward_euler_current(
        times,
        U_profile,
        R=R_ref,
        L=L_ref,
        I0=0.0,
    )

    I_exact = rl_exact_piecewise_constant_current(
        times,
        U_profile,
        R=R_ref,
        L=L_ref,
        I0=0.0,
    )

    # ------------------------------------------------------------
    # 6) FEM current measurement
    # ------------------------------------------------------------
    I_fem = np.zeros_like(times)

    for k in range(1, len(times)):
        dt = times[k] - times[k - 1]

        # After solver.solve(), problem.material_runtime stores only the
        # last step. Re-evaluate runtime inputs for the measurement step.
        solver.update_fields_for_step(k)
        solver.update_runtime_inputs_for_step(k) #this adds a new gradV

        I_fem[k] = measure_axisym_series_current(
            problem,
            solutions[k],
            solutions[k - 1],
            dt,
            material_name="copper",
            n_turns=n,
        )

    # ------------------------------------------------------------
    # 7) Diagnostics
    # ------------------------------------------------------------
    err_be = np.linalg.norm(I_fem - I_be) / max(np.linalg.norm(I_be), 1e-30)
    err_exact = np.linalg.norm(I_fem - I_exact) / max(np.linalg.norm(I_exact), 1e-30)

    print("[Reference parameters]")
    print(f"R_ref              = {R_ref:.6e} ohm")
    print(f"L_ref from DC FEM  = {L_ref:.6e} H")
    print(f"Wm_dc              = {Wm_dc:.6e} J at I_test={dc_data['I_test']:.6e} A")
    print(f"tau_ref            = {tau_ref:.6e} s")
    print(f"I_inf              = {Uapp / R_ref:.6e} A for Uapp={Uapp} V")

    print("[Comparison]")
    print(f"I_fem final        = {I_fem[-1]:.6e} A")
    print(f"I_BE final         = {I_be[-1]:.6e} A")
    print(f"I_exact final      = {I_exact[-1]:.6e} A")
    print(f"rel_error_BE       = {err_be:.6e}")
    print(f"rel_error_exact    = {err_exact:.6e}")

    # ------------------------------------------------------------
    # 8) Plots
    # ------------------------------------------------------------
    if plot:
        plt.figure(figsize=(8, 5))
        plt.plot(times, U_profile, label="Uapp(t) [V]")
        plt.xlabel("t [s]")
        plt.ylabel("Voltage [V]")
        plt.title("Applied voltage profile")
        plt.grid(True)
        plt.legend()
        plt.tight_layout()

        plt.figure(figsize=(8, 5))
        plt.plot(times, I_fem, label="FEM measured current")
        plt.plot(times, I_be, "--", label="R-L backward Euler reference")
        plt.plot(times, I_exact, ":", label="R-L exact piecewise reference")
        plt.xlabel("t [s]")
        plt.ylabel("I [A]")
        plt.title("Voltage-driven solenoid current buildup")
        plt.grid(True)
        plt.legend()
        plt.tight_layout()

        plt.show()

    if plot_field:
        plot_solution(
            problem,
            solutions[-1],
            show_mesh=False,
            show_geometry=True,
            save_prefix="solenoid_transient_final",
        )

        plot_flux_lines_axisym(
            problem,
            solutions[-1],
            nlevels=25,
            show_mesh=False,
            show_geometry=True,
            background="Bmag",
        )
    save_time_current_plot(
        times,
        I_fem=I_fem,
        I_be=I_be,
        I_exact=I_exact,
        U_profile=U_profile,
        save_path="figures/time_current_plot.png",
    )
    return {
        "problem": problem,
        "solver": solver,
        "times": times,
        "U_profile": U_profile,
        "solutions": solutions,
        "I_fem": I_fem,
        "I_be": I_be,
        "I_exact": I_exact,
        "R_ref": R_ref,
        "L_ref": L_ref,
        "tau_ref": tau_ref,
        "Wm_dc": Wm_dc,
        "dc_data": dc_data,
        "rdata": rdata,
        "rel_error_BE": err_be,
        "rel_error_exact": err_exact,
    }

from pathlib import Path

def save_time_current_plot(
    times,
    I_fem,
    I_be=None,
    I_exact=None,
    U_profile=None,
    *,
    save_path="time_current_plot.png",
    title="Voltage-driven coil transient",
):
    save_path = Path(save_path)
    save_path.parent.mkdir(parents=True, exist_ok=True)

    fig, ax1 = plt.subplots(figsize=(7.5, 4.5))

    ax1.plot(times, I_fem, label="FEM current")
    if I_be is not None:
        ax1.plot(times, I_be, "--", label="R-L backward Euler")
    if I_exact is not None:
        ax1.plot(times, I_exact, ":", label="R-L exact")

    ax1.set_xlabel("time [s]")
    ax1.set_ylabel("current [A]")
    ax1.grid(True, linewidth=0.3)
    ax1.legend(loc="best")

    if U_profile is not None:
        ax2 = ax1.twinx()
        ax2.plot(times, U_profile, alpha=0.35, label="applied voltage")
        ax2.set_ylabel("voltage [V]")

    # ax1.set_title(title)

    fig.tight_layout()
    fig.savefig(save_path, dpi=1000, bbox_inches="tight")
    plt.close(fig)

    return str(save_path)

if __name__ == "__main__":
    result = solenoid_voltage_step_test(
        n=8,
        w=2,
        h=2,
        radius=6,
        gap=1,
        Uapp=1.0e-3,
        t_end=0.2,
        n_steps=100,
        sigma_cu=58.0e6,
        I_test_dc=1.0,
        plot=True,
        plot_field=False,
    )


