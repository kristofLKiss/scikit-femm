"""Small executable checks that anchor the dependency and FEM baseline.

These tests intentionally use tiny in-memory meshes.  They do not generate
files or launch a GUI.  The analytical patch case characterizes scikit-fem's
linear scalar assembly and solve path; domain-model checks exercise public
objects that are already consumed by the examples.
"""

import numpy as np
import pytest
from dataclasses import replace
from skfem import Basis, BilinearForm, ElementTriP1, MeshTri, asm, condense, solve
from skfem.helpers import dot, grad

from scikit_femm.coupling.circuits import CurrentSource, FieldCircuit, VoltageSource
from scikit_femm.core.general import AnalysisDomain, LengthUnit
from scikit_femm.physics.thermal import ConstantThermalModel, heat_stiffness_planar


@pytest.mark.integration
@pytest.mark.baseline
def test_axisymmetric_solenoid_circuit_matches_fixed_current(tmp_path, monkeypatch):
    """The circuit block reproduces the impressed-current low-frequency case."""
    pytest.importorskip("gmsh")
    monkeypatch.chdir(tmp_path)
    from examples.magnetics.solenoid.solenoid_circuit_compare import (
        build_solenoid_problem,
        probe,
        solve_problem,
    )

    options = dict(n=2, w=1.0, h=1.0, radius=3.0, gap=0.5, I_turn=1.0, mesh_size=1.0)
    fixed = build_solenoid_problem(**options, mode="fixed_j")
    fixed_solution = solve_problem(fixed)
    circuit = build_solenoid_problem(**options, mode="circuit_current")
    circuit_solution = solve_problem(circuit)

    fixed_probe = probe(fixed, fixed_solution)
    circuit_probe = probe(circuit, circuit_solution)
    relative_error = np.linalg.norm(circuit_probe["A"] - fixed_probe["A"]) / np.linalg.norm(fixed_probe["A"])
    evaluated_current = circuit.evaluate_circuit_currents(circuit_solution)["coil"]

    assert fixed.skmesh.p.shape[1] == circuit.skmesh.p.shape[1]
    assert relative_error < 1.0e-10
    assert evaluated_current == pytest.approx(2.0, rel=1.0e-12, abs=1.0e-12)


@pytest.mark.integration
@pytest.mark.baseline
def test_axisymmetric_thermal_backward_euler_smoke(tmp_path, monkeypatch):
    """A short Gmsh-backed thermal transient remains executable."""
    pytest.importorskip("gmsh")
    monkeypatch.chdir(tmp_path)
    from skfem import Basis
    from scikit_femm.solvers import Solver
    from examples.magnetics.solenoid.heat_solenoid_example import (
        HeatSolenoidParams,
        build_heat_solenoid_problem,
    )

    params = HeatSolenoidParams(
        n_turns=2,
        turn_w_cm=1.0,
        turn_h_cm=1.0,
        radius_cm=3.0,
        gap_cm=0.5,
        copper_mesh_cm=2.0,
        iron_mesh_cm=5.0,
        t_end_s=1.0,
        n_time_points=3,
    )
    problem, params = build_heat_solenoid_problem(params)
    basis = Basis(problem.skmesh, problem.elemtype)
    initial = np.full(basis.N, params.T_initial_K)
    history = np.asarray(
        Solver(problem, times=np.linspace(0.0, 1.0, 3), initial_solution=initial, max_iter=1).solve()
    )

    assert history.shape == (3, basis.N)
    assert history[0] == pytest.approx(initial)
    assert float(history[-1].min()) == pytest.approx(292.7846781076, rel=1.0e-8)
    assert float(history[-1].max()) == pytest.approx(295.2596684176, rel=1.0e-8)


@pytest.mark.integration
@pytest.mark.baseline
def test_team36_weak_coupling_reduced_mesh_smoke(tmp_path, monkeypatch, record_property):
    """The existing harmonic-to-thermal staggered coupling runs end to end."""
    pytest.importorskip("gmsh")
    monkeypatch.chdir(tmp_path)
    from examples.magnetics.TEAM.TEAM36.team36_full_coupled_v3_3 import (
        Team36Parameters,
        run_team36_weak_coupled,
    )

    params = Team36Parameters(
        turn_count_half=2,
        em_billet_shell_mesh_size_cm=1.0,
        em_billet_core_mesh_size_cm=2.0,
        em_copper_mesh_size_cm=2.0,
        em_air_mesh_size_cm=10.0,
        heat_billet_mesh_size_cm=2.0,
        thermal_duration_s=1.0,
        thermal_steps=2,
        em_max_iter=60,
        heat_max_iter=60,
        precision=1e-4,
    )
    observations = []
    for precision in (1e-7, 1e-9, 1e-11):
        params = replace(params, precision=precision)
        result = run_team36_weak_coupled(
            params, verbose_mesh=0, plot_geometry=False, save_gif=False,
            verbose_steps=False, save_z0_profile_csv=False, z0_profile_points=5,
        )
        observations.append([float(np.max(result.T_hist[-1])-np.max(result.T_hist[0])),
                             float(np.max(result.q_hist))])
    temperatures = np.asarray(result.T_hist)
    heat_sources = np.asarray(result.q_hist)

    assert temperatures.shape == (2, 248)
    assert heat_sources.shape == (1, 394)
    rise = float(temperatures[-1].max() - temperatures[0].max())
    # The old 1e-4 update-only stopping rule froze a nonconverged endpoint.
    # Preserve that observation; test the residual-converged limit separately.
    record_property('legacy_update_only_rise_K', 14.4021249733)
    record_property('legacy_update_only_qmax_W_m3', 120841288.0887)
    record_property('tolerance_study', str(observations))
    record_property('rise_K', rise)
    record_property('qmax_W_m3', float(heat_sources.max()))
    changes = abs(np.diff(np.asarray(observations), axis=0))
    assert np.all(changes[1] < changes[0]/10)
    assert changes[-1, 0] < 1e-5  # K, tolerance convergence on a fixed mesh
    assert changes[-1, 1]/heat_sources.max() < 1e-6
    # Residual-converged reference established in WP5 before WP6 extraction.
    assert rise == pytest.approx(14.4536888779, rel=1e-7)
    assert float(heat_sources.max()) == pytest.approx(120842771.9780, rel=1e-7)


@BilinearForm
def _unit_diffusion(u, v, w):
    return dot(grad(u), grad(v))


@pytest.mark.baseline
def test_linear_triangular_patch_has_exact_unit_gradient():
    """A linear Dirichlet field is exactly represented by P1 triangles."""
    mesh = MeshTri.init_tensor(np.linspace(0.0, 1.0, 5), np.linspace(0.0, 1.0, 5))
    basis = Basis(mesh, ElementTriP1())
    stiffness = asm(_unit_diffusion, basis)
    boundary = basis.get_dofs().all()
    prescribed = np.zeros(basis.N)
    prescribed[boundary] = mesh.p[0, boundary]
    solution = solve(*condense(stiffness, np.zeros(basis.N), x=prescribed, D=boundary))

    assert np.max(np.abs(solution - basis.doflocs[0])) < 1.0e-12
    energy = float(solution @ (stiffness @ solution))
    assert energy == pytest.approx(1.0, rel=1.0e-12, abs=1.0e-12)


@pytest.mark.baseline
def test_runtime_circuit_sources_and_field_port_sign_convention():
    source = CurrentSource(name="coil-current", value=[2.0, 3.0])
    assert source.value_at(step_index=1, step_value=0.25) == pytest.approx(3.0)

    voltage = VoltageSource(name="terminal-voltage", value=12.0)
    port = FieldCircuit(name="coil", source=voltage, length=0.4, orientation=1.0)
    assert port.imposed_gradV() == pytest.approx(-30.0)
    assert AnalysisDomain.TIME.value == 1
    assert LengthUnit.METERS.value == "meters"


@pytest.mark.baseline
def test_production_planar_heat_form_reproduces_linear_bar_energy():
    """The thermal weak form gives k*depth for the exact field u=x."""
    mesh = MeshTri.init_tensor(np.linspace(0.0, 1.0, 5), np.linspace(0.0, 1.0, 5))
    basis = Basis(mesh, ElementTriP1())
    k = 7.5
    stiffness = asm(BilinearForm(heat_stiffness_planar), basis, k=k, depth=1.0)
    boundary = basis.get_dofs().all()
    prescribed = np.zeros(basis.N)
    prescribed[boundary] = mesh.p[0, boundary]
    solution = solve(*condense(stiffness, np.zeros(basis.N), x=prescribed, D=boundary))

    assert np.max(np.abs(solution - basis.doflocs[0])) < 1.0e-12
    assert float(solution @ (stiffness @ solution)) == pytest.approx(k, rel=1.0e-12)

    material = ConstantThermalModel(k=k, rho=3.0, cp=4.0)
    np.testing.assert_allclose(material.conductivity(n_elements=2), [k, k])
    np.testing.assert_allclose(material.density(n_elements=2), [3.0, 3.0])
    np.testing.assert_allclose(material.heat_capacity(n_elements=2), [4.0, 4.0])
