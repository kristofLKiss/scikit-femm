"""Stationary mortar transmission patches, conservation and stability."""

import json
from dataclasses import replace

import numpy as np
import pytest
from skfem import (
    Basis, BilinearForm, ElementQuad1, ElementTriP1, LinearForm,
    MeshQuad, MeshTri, asm,
)

from scikit_femm.mesh import (
    InterfaceError, InterfaceMapping, InterfaceMetric,
    build_conforming_interface, build_stationary_interface,
)
from scikit_femm.coupling import DirichletData, build_mortar_coupling
from scikit_femm.physics.thermal.problem import heat_stiffness_planar, heat_stiffness_axisym


def _pair(n0=3, n1=5, families=("tri", "quad"), *, x0=(0.0, 1.0), x1=(1.0, 2.0), nx=None):
    bases = []
    for index, (n, family, extent) in enumerate(zip((n0, n1), families, (x0, x1))):
        mesh_type, element = (MeshTri, ElementTriP1()) if family == "tri" else (MeshQuad, ElementQuad1())
        mesh = mesh_type.init_tensor(np.linspace(*extent, (nx or n) + 1),
                                     np.linspace(0.0, 1.0, n + 1))
        mesh = mesh.with_boundaries({"interface": lambda x: x[0] == 1.0})
        bases.append(Basis(mesh, element, intorder=5))
    return tuple(bases)


def _external_dofs(basis, *, endpoints_free=False):
    if endpoints_free:
        return basis.get_dofs(lambda x: (x[0] == 0.0) | (x[0] == 2.0)).all()
    facets = np.setdiff1d(basis.mesh.boundary_facets(), basis.mesh.boundaries["interface"])
    return basis.get_dofs(facets=facets).all()


@pytest.mark.parametrize("families", [("tri", "tri"), ("quad", "quad"), ("tri", "quad"), ("quad", "tri")])
def test_nonmatching_common_quadrature_and_complex_linear_traces(families):
    bases = _pair(families=families)
    interface = build_stationary_interface(bases[0], "interface", bases[1], "interface",
                                            metric=InterfaceMetric(depth=0.3))
    fields = [(2.0 + 3.0 * b.doflocs[0] - 4.0 * b.doflocs[1]) * (1.0 + 1.0j) for b in bases]
    evaluated = interface.evaluate(*fields)
    assert interface.interface.requires_coupling
    assert interface.integrate(1.0) == pytest.approx(0.3, abs=1e-14)
    np.testing.assert_allclose(interface.breakpoints, np.unique(np.r_[np.linspace(0, 1, 4), np.linspace(0, 1, 6)]), atol=1e-14)
    assert interface.l2_norm(evaluated.jump) < 1e-12
    for gradient in evaluated.gradients:
        np.testing.assert_allclose(gradient[0], 3.0 + 3.0j, atol=1e-12)
        np.testing.assert_allclose(gradient[1], -4.0 - 4.0j, atol=1e-12)
    np.testing.assert_allclose(interface.quadrature.normals[0][0], 1.0, atol=1e-14)
    np.testing.assert_allclose(interface.quadrature.normals[1][0], -1.0, atol=1e-14)


@pytest.mark.parametrize("families", [("tri", "tri"), ("quad", "quad"), ("tri", "quad"), ("quad", "tri")])
@pytest.mark.parametrize("amplitude", [1.0, 1.0 + 2.0j])
@pytest.mark.parametrize("endpoints_free", [False, True])
def test_nonmatching_two_material_patch_exact_flux_and_endpoint_handling(families, amplitude, endpoints_free, record_property):
    bases = _pair(families=families)
    trace = build_stationary_interface(bases[0], "interface", bases[1], "interface", metric=InterfaceMetric(depth=0.4))
    coupling = build_mortar_coupling(trace)
    assert coupling.multiplier_side == 0
    assert coupling.multiplier_count == 2
    np.testing.assert_allclose(coupling.multiplier_values @ np.ones(coupling.multiplier_count), 1.0, atol=1e-14)
    matrices = tuple(asm(BilinearForm(heat_stiffness_planar), basis, k=k, depth=0.4)
                     for basis, k in zip(bases, (2.0, 5.0)))
    flux = 1.0 / (1.0 / 2.0 + 1.0 / 5.0)
    expected = tuple(amplitude * flux * np.where(b.doflocs[0] <= 1.0, b.doflocs[0] / 2.0,
                                                0.5 + (b.doflocs[0] - 1.0) / 5.0) for b in bases)
    conditions = []
    for basis, values in zip(bases, expected):
        dofs = _external_dofs(basis, endpoints_free=endpoints_free)
        conditions.append(DirichletData(dofs, values[dofs]))
    system = coupling.assemble_system(matrices, dirichlet=conditions)
    solution = system.solve()
    if not endpoints_free:
        assert np.any(abs(system.reduced_rhs[-coupling.multiplier_count:]) > 0.0)
    error = max(np.max(np.abs(field - exact)) for field, exact in zip(solution.fields, expected))
    assert error < 1e-12
    assert solution.endpoint_jump == 0.0
    assert solution.weak_jump_norm < 1e-12
    assert solution.raw_jump_l2 < 1e-12
    assert solution.scaled_free_residual < 1e-13
    assert abs(solution.interface_work) < 1e-12
    assert solution.multiplier_flux_integrals[0] == pytest.approx(-0.4 * flux * amplitude, abs=1e-12)
    assert sum(solution.multiplier_flux_integrals) == 0.0
    np.testing.assert_allclose(coupling.evaluate_multiplier(solution.multiplier), -flux * amplitude, atol=1e-12)
    evaluated = trace.evaluate(*solution.fields)
    raw_flux = [-k * np.sum(g * n, axis=0) for k, g, n in zip((2.0, 5.0), evaluated.gradients, trace.quadrature.normals)]
    balance = trace.flux_balance(*raw_flux)
    assert abs(balance.total) < 1e-12
    assert balance.jump_l2 < 1e-11
    assert coupling.endpoint_prolongation.shape[1] == sum(b.N for b in bases) - 2
    for name, value in (("max_nodal_error", error), ("weak_jump_norm", solution.weak_jump_norm),
                        ("raw_jump_l2", solution.raw_jump_l2), ("raw_flux_balance_abs", abs(balance.total)),
                        ("scaled_residual", solution.scaled_free_residual), ("interface_work_abs", abs(solution.interface_work))):
        record_property(name, float(value))


@pytest.mark.parametrize("families", [("tri", "quad"), ("quad", "tri")])
def test_axisymmetric_nonmatching_patch_and_radial_measure(families, record_property):
    bases = []
    for index, (n, family) in enumerate(zip((4, 7), families)):
        mesh_type, elem = (MeshTri, ElementTriP1()) if family == "tri" else (MeshQuad, ElementQuad1())
        mesh = mesh_type.init_tensor(np.linspace(1.0, 3.0, n + 1), np.linspace(index / 2.0, (index + 1) / 2.0, 5))
        mesh = mesh.with_boundaries({"interface": lambda x: x[1] == 0.5})
        bases.append(Basis(mesh, elem, intorder=5))
    trace = build_stationary_interface(bases[0], "interface", bases[1], "interface", metric=InterfaceMetric("axisymmetric"))
    mortar = build_mortar_coupling(trace)
    flux, amplitude = 1.0 / (0.5 / 2.0 + 0.5 / 5.0), 1.7 - 0.3j
    matrices = tuple(asm(BilinearForm(heat_stiffness_axisym), b, k=k) for b, k in zip(bases, (2.0, 5.0)))
    exact = tuple(amplitude * flux * np.where(b.doflocs[1] <= 0.5, b.doflocs[1] / 2.0,
                                             0.25 + (b.doflocs[1] - 0.5) / 5.0) for b in bases)
    conditions = tuple(DirichletData(_external_dofs(b), u[_external_dofs(b)]) for b, u in zip(bases, exact))
    system = mortar.assemble_system(matrices, dirichlet=conditions)
    solution = system.solve()
    error = max(np.max(abs(u - expected)) for u, expected in zip(solution.fields, exact))
    assert trace.integrate(1.0) == pytest.approx(8.0 * np.pi, rel=1e-14)
    assert error < 1e-11
    assert solution.weak_jump_norm < 1e-11
    # Existing production thermal forms use r+1e-12; interface measure is r.
    assert solution.multiplier_flux_integrals[0] == pytest.approx(-amplitude * flux * 8.0 * np.pi, rel=5e-12)
    assert solution.scaled_free_residual < 1e-13
    assert sum(solution.multiplier_flux_integrals) == 0.0
    diagnostic = system.diagnostics()
    assert diagnostic.constraint_rank == mortar.multiplier_count
    assert diagnostic.trace_l2_inf_sup > np.sqrt(np.finfo(float).eps)
    for name, value in (("max_nodal_error", error), ("weak_jump_norm", solution.weak_jump_norm),
                        ("trace_l2_inf_sup", diagnostic.trace_l2_inf_sup),
                        ("flux_integral_error", abs(solution.multiplier_flux_integrals[0] + amplitude * flux * 8.0 * np.pi))):
        record_property(name, float(value))


def test_complex_harmonic_production_blocks_are_preserved(record_property):
    from scikit_femm.physics.magnetic.problem import magnetic_stiffness_planar, magnetic_mass_frqdomain_planar

    bases = _pair(4, 7)
    trace = build_stationary_interface(bases[0], "interface", bases[1], "interface")
    mortar = build_mortar_coupling(trace)
    omega, amplitude = 7.0, 0.7 + 1.3j
    flux = 1.0 / (1.0 / 2.0 + 1.0 / 5.0)

    def exact(x):
        return amplitude * flux * np.where(x[0] <= 1.0, x[0] / 2.0, 0.5 + (x[0] - 1.0) / 5.0)

    matrices, loads, conditions = [], [], []
    for basis, nu, sigma in zip(bases, (2.0, 5.0), (0.3, 0.8)):
        stiffness = asm(BilinearForm(magnetic_stiffness_planar, dtype=complex), basis, nu=nu)
        mass = asm(BilinearForm(magnetic_mass_frqdomain_planar, dtype=complex), basis, sigma=sigma, omega=omega)
        matrices.append(stiffness + mass)

        @LinearForm(dtype=complex)
        def source(v, w):
            return 1j * omega * w.sigma * exact(w.x) * v

        loads.append(asm(source, basis, sigma=sigma))
        dofs = _external_dofs(basis)
        conditions.append(DirichletData(dofs, exact(basis.doflocs[:, dofs])))
        assert np.linalg.norm((matrices[-1] - matrices[-1].conj().T).data) > 0.1
    system = mortar.assemble_system(matrices, loads, dirichlet=conditions)
    solution = system.solve()
    error = max(np.max(abs(u - exact(b.doflocs))) for u, b in zip(solution.fields, bases))
    assert error < 1e-11
    assert solution.scaled_free_residual < 1e-13
    assert solution.weak_jump_norm < 1e-12
    assert abs(solution.interface_work) < 1e-12
    np.testing.assert_allclose(mortar.evaluate_multiplier(solution.multiplier), -amplitude * flux, atol=1e-11)
    record_property("max_nodal_error", float(error))
    record_property("scaled_residual", solution.scaled_free_residual)


@pytest.mark.parametrize("fine_segments", [5, 8, 16, 32])
def test_mesh_ratio_rank_inf_sup_and_conditioning(fine_segments, record_property):
    bases = _pair(4, fine_segments, nx=4)
    trace = build_stationary_interface(bases[0], "interface", bases[1], "interface")
    mortar = build_mortar_coupling(trace)
    matrices = tuple(asm(BilinearForm(heat_stiffness_planar), b, k=1.0, depth=1.0) for b in bases)
    conditions = tuple(DirichletData(_external_dofs(b), 0.0) for b in bases)
    system = mortar.assemble_system(matrices, dirichlet=conditions)
    diagnostic = system.diagnostics()
    assert diagnostic.constraint_rank == diagnostic.multiplier_count == 3
    assert diagnostic.trace_l2_inf_sup > np.sqrt(np.finfo(float).eps)
    assert np.isfinite(diagnostic.system_condition)
    assert system.diagnostics(max_dense_dofs=0).system_condition is None
    record_property("fine_segments", fine_segments)
    record_property("trace_l2_inf_sup", diagnostic.trace_l2_inf_sup)
    record_property("condition", diagnostic.system_condition)
    record_property("pairing_condition", diagnostic.trace_pairing_condition)


def test_reverse_domain_order_and_explicit_multiplier_side():
    bases = _pair(3, 7)
    trace = build_stationary_interface(bases[1], "interface", bases[0], "interface")
    mortar = build_mortar_coupling(trace, multiplier_side=0)
    assert mortar.multiplier_count == 6
    reversed_bases = bases[::-1]
    matrices = tuple(asm(BilinearForm(heat_stiffness_planar), b, k=1.0, depth=1.0) for b in reversed_bases)
    conditions = tuple(DirichletData(_external_dofs(b), b.doflocs[0, _external_dofs(b)]) for b in reversed_bases)
    system = mortar.assemble_system(matrices, dirichlet=conditions)
    solution = system.solve()
    for field, basis in zip(solution.fields, reversed_bases):
        np.testing.assert_allclose(field, basis.doflocs[0], atol=1e-12)
    np.testing.assert_allclose(mortar.evaluate_multiplier(solution.multiplier), 1.0, atol=1e-12)
    assert system.diagnostics().constraint_rank == 6


@pytest.mark.parametrize("families", [("tri", "tri"), ("tri", "quad")])
def test_nonmatching_manufactured_refinement(families, record_property):
    rows = []

    def exact(x):
        return (np.sin(np.pi * x[0] / 2.0) + 0.3 * np.sin(np.pi * x[0])) * np.sin(np.pi * x[1])

    @LinearForm
    def source(v, w):
        return ((1.25 * np.pi ** 2 * np.sin(np.pi * w.x[0] / 2.0)
                 + 0.6 * np.pi ** 2 * np.sin(np.pi * w.x[0])) * np.sin(np.pi * w.x[1]) * v)

    for n in (4, 8, 16):
        bases = _pair(n, 3 * n // 2 + 1, families=families, nx=n)
        trace = build_stationary_interface(bases[0], "interface", bases[1], "interface", intorder=6)
        mortar = build_mortar_coupling(trace)
        matrices = tuple(asm(BilinearForm(heat_stiffness_planar), b, k=1.0, depth=1.0) for b in bases)
        conditions = tuple(DirichletData(_external_dofs(b), exact(b.doflocs[:, _external_dofs(b)])) for b in bases)
        solution = mortar.assemble_system(matrices, tuple(asm(source, b) for b in bases), dirichlet=conditions).solve()
        l2_squared, energy_squared = 0.0, 0.0
        for b, field in zip(bases, solution.fields):
            coordinates = np.asarray(b.global_coordinates())
            x, y = coordinates
            evaluated = b.interpolate(field)
            l2_squared += np.sum(b.dx * abs(evaluated - exact(coordinates)) ** 2)
            gradient = np.array([
                (0.5 * np.pi * np.cos(np.pi * x / 2.0) + 0.3 * np.pi * np.cos(np.pi * x)) * np.sin(np.pi * y),
                np.pi * (np.sin(np.pi * x / 2.0) + 0.3 * np.sin(np.pi * x)) * np.cos(np.pi * y),
            ])
            energy_squared += np.sum(b.dx * np.sum(abs(evaluated.grad - gradient) ** 2, axis=0))
        exact_flux = 0.3 * np.pi * np.sin(np.pi * trace.quadrature.points[1])
        flux_error = trace.l2_norm(mortar.evaluate_multiplier(solution.multiplier) - exact_flux)
        assert solution.weak_jump_norm < 1e-11
        assert solution.scaled_free_residual < 1e-13
        assert abs(solution.interface_work) < 1e-11
        rows.append([n, float(np.sqrt(l2_squared)), float(np.sqrt(energy_squared)),
                     flux_error, solution.raw_jump_l2, solution.weak_jump_norm])
    record_property("refinement", json.dumps(rows))
    print("mortar refinement", families, rows)
    values = np.asarray(rows)
    assert np.all(values[:-1, 1] / values[1:, 1] > 3.0)
    assert np.all(values[:-1, 2] / values[1:, 2] > 1.7)
    assert np.all(values[:-1, 3] / values[1:, 3] > 1.3)
    assert np.all(values[:-1, 4] > values[1:, 4])


def test_closed_stationary_interface_uses_periodic_multiplier_hats():
    original = MeshTri.init_tensor(np.linspace(0.0, 3.0, 13), np.linspace(0.0, 3.0, 13))
    centers = original.p[:, original.t].mean(axis=1)
    hole = (centers[0] > 1.0) & (centers[0] < 2.0) & (centers[1] > 1.0) & (centers[1] < 2.0)
    outer = original.remove_elements(np.flatnonzero(hole)).with_boundaries({
        "interface": lambda x: (((x[0] == 1.0) | (x[0] == 2.0)) & (x[1] >= 1.0) & (x[1] <= 2.0))
                                | (((x[1] == 1.0) | (x[1] == 2.0)) & (x[0] >= 1.0) & (x[0] <= 2.0)),
    })
    inner = MeshQuad.init_tensor(np.linspace(1.0, 2.0, 7), np.linspace(1.0, 2.0, 7)).with_boundaries({
        "interface": lambda x: np.ones(x.shape[1], dtype=bool),
    })
    bases = (Basis(outer, ElementTriP1()), Basis(inner, ElementQuad1()))
    trace = build_stationary_interface(bases[0], "interface", bases[1], "interface")
    mortar = build_mortar_coupling(trace)
    assert trace.interface.sides[0].traces[0].closed
    assert mortar.multiplier_count == 16
    assert mortar.endpoint_prolongation.shape[1] == sum(b.N for b in bases)
    np.testing.assert_allclose(mortar.multiplier_values @ np.ones(mortar.multiplier_count), 1.0, atol=1e-14)
    matrices = tuple(asm(BilinearForm(heat_stiffness_planar), b, k=k, depth=1.0) for b, k in zip(bases, (2.0, 5.0)))
    conditions = tuple(DirichletData(_external_dofs(b), 3.0 + 2.0j) for b in bases)
    system = mortar.assemble_system(matrices, dirichlet=conditions)
    solution = system.solve()
    for field in solution.fields:
        np.testing.assert_allclose(field, 3.0 + 2.0j, atol=1e-11)
    assert np.max(abs(solution.multiplier)) < 1e-10
    assert solution.weak_jump_norm < 1e-11
    assert system.diagnostics(max_dense_dofs=0).constraint_rank == 16


def test_invalid_geometry_spaces_and_shared_mesh_are_rejected():
    from skfem import ElementTriP2

    bases = _pair(families=("tri", "tri"))
    with pytest.raises(InterfaceError, match="shared mesh"):
        build_stationary_interface(bases[0], "interface", bases[0], "interface")
    shifted = Basis(bases[1].mesh.translated(np.array([1e-5, 0.0])), ElementTriP1())
    with pytest.raises(InterfaceError, match="coincident"):
        build_stationary_interface(bases[0], "interface", shifted, "interface")
    with pytest.raises(InterfaceError, match="P1"):
        build_stationary_interface(Basis(bases[0].mesh, ElementTriP2()), "interface", bases[1], "interface")
    overlapping = _pair(families=("tri", "tri"), x1=(0.0, 1.0))
    with pytest.raises(InterfaceError, match="opposite"):
        build_stationary_interface(overlapping[0], "interface", overlapping[1], "interface")
    with pytest.raises(InterfaceError, match="boundary"):
        build_stationary_interface(bases[0], "absent", bases[1], "interface")


def test_endpoint_conflicts_interior_constraints_gauge_and_phase_errors():
    bases = _pair()
    trace = build_stationary_interface(bases[0], "interface", bases[1], "interface")
    mortar = build_mortar_coupling(trace)
    matrices = tuple(asm(BilinearForm(heat_stiffness_planar), b, k=1.0, depth=1.0) for b in bases)
    first_endpoint, second_endpoint = (int(dofs[0]) for dofs in mortar.endpoint_dofs)
    with pytest.raises(InterfaceError, match="Conflicting"):
        mortar.assemble_system(matrices, dirichlet=(DirichletData([first_endpoint], 0.0), DirichletData([second_endpoint], 1.0)))
    interior = bases[0].nodal_dofs[0, trace.interface.sides[0].traces[0].node_ids[1]]
    with pytest.raises(InterfaceError, match="Interior trace"):
        mortar.assemble_system(matrices, dirichlet=(DirichletData([interior], 0.0), None))
    with pytest.raises(InterfaceError, match="gauge"):
        mortar.assemble_system(matrices)
    changed = replace(trace, interface=replace(trace.interface, mapping=InterfaceMapping(phase=-1.0)))
    with pytest.raises(InterfaceError, match="identity"):
        build_mortar_coupling(changed)
    coarse = _pair(1, 3)
    coarse_trace = build_stationary_interface(coarse[0], "interface", coarse[1], "interface")
    with pytest.raises(InterfaceError, match="at least two"):
        build_mortar_coupling(coarse_trace)
    with pytest.raises(InterfaceError, match="multiplier_side"):
        build_mortar_coupling(trace, multiplier_side=0.5)
    mesh = MeshTri.init_tensor(np.linspace(0, 2, 9), np.linspace(0, 1, 5)).with_subdomains({
        "left": lambda x: x[0] < 1.0, "right": lambda x: x[0] > 1.0,
    })
    conforming = build_conforming_interface(Basis(mesh, ElementTriP1()), "left", "right")
    with pytest.raises(InterfaceError, match="shared DOFs"):
        build_mortar_coupling(conforming)


def test_rank_deficiency_and_singular_physics_fail_without_regularization():
    from scipy.sparse import csr_matrix, vstack

    bases = _pair()
    trace = build_stationary_interface(bases[0], "interface", bases[1], "interface")
    mortar = build_mortar_coupling(trace)
    matrices = tuple(asm(BilinearForm(heat_stiffness_planar), b, k=1.0, depth=1.0) for b in bases)
    conditions = tuple(DirichletData(_external_dofs(b), 0.0) for b in bases)
    duplicated = replace(mortar, blocks=tuple(vstack([block[0], block[0]], format="csr") for block in mortar.blocks))
    with pytest.raises(InterfaceError, match="rank deficient|dependent"):
        duplicated.assemble_system(matrices, dirichlet=conditions)
    zero = tuple(csr_matrix((b.N, b.N)) for b in bases)
    system = mortar.assemble_system(zero, dirichlet=conditions)
    with pytest.raises(InterfaceError, match="Singular"):
        system.solve()


def test_axisymmetric_magnetic_uniform_bz_patch(record_property):
    from scikit_femm.physics.magnetic.problem import magnetic_stiffness_axisym

    bases = []
    for index, n in enumerate((4, 7)):
        mesh = MeshTri.init_tensor(np.linspace(1.0, 3.0, n + 1), np.linspace(index / 2.0, (index + 1) / 2.0, 5))
        mesh = mesh.with_boundaries({"interface": lambda x: x[1] == 0.5})
        bases.append(Basis(mesh, ElementTriP1(), intorder=5))
    trace = build_stationary_interface(bases[0], "interface", bases[1], "interface", metric=InterfaceMetric("axisymmetric"))
    mortar = build_mortar_coupling(trace)
    matrices = tuple(asm(BilinearForm(magnetic_stiffness_axisym), b, nu=nu) for b, nu in zip(bases, (2.0, 5.0)))
    # With the existing r+1e-10 regularization, A_phi=C*(r+eps) gives Bz=2*C.
    expected = tuple(0.3 * (b.doflocs[0] + 1e-10) for b in bases)
    conditions = tuple(DirichletData(_external_dofs(b), u[_external_dofs(b)]) for b, u in zip(bases, expected))
    solution = mortar.assemble_system(matrices, dirichlet=conditions).solve()
    error = max(np.max(abs(u - exact)) for u, exact in zip(solution.fields, expected))
    assert error < 1e-11
    assert solution.weak_jump_norm < 1e-11
    assert np.max(abs(solution.multiplier)) < 1e-10
    traces = trace.evaluate(*solution.fields)
    for values, gradient in zip(traces.values, traces.gradients):
        np.testing.assert_allclose(gradient[0] + values / (trace.quadrature.points[0] + 1e-10), 0.6, atol=1e-11)
        np.testing.assert_allclose(-gradient[1], 0.0, atol=1e-11)
    record_property("max_nodal_error", float(error))
    record_property("weak_jump_norm", solution.weak_jump_norm)


@pytest.mark.integration
def test_independent_gmsh_physical_boundary_meshes_couple(tmp_path, monkeypatch):
    import gmsh

    monkeypatch.chdir(tmp_path)
    bases = []
    for index, size in enumerate((0.24, 0.14)):
        if gmsh.is_initialized():
            gmsh.finalize()
        gmsh.initialize()
        try:
            gmsh.option.setNumber("General.Terminal", 0)
            gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
            surface = gmsh.model.occ.addRectangle(float(index), 0.0, 0.0, 1.0, 1.0)
            gmsh.model.occ.synchronize()
            material = gmsh.model.addPhysicalGroup(2, [surface])
            gmsh.model.setPhysicalName(2, material, f"material-{index}")
            interface_curves = []
            for _, curve in gmsh.model.getBoundary([(2, surface)], oriented=False):
                center = gmsh.model.occ.getCenterOfMass(1, curve)
                if center[0] == 1.0:
                    interface_curves.append(curve)
            physical = gmsh.model.addPhysicalGroup(1, interface_curves)
            gmsh.model.setPhysicalName(1, physical, "interface")
            gmsh.model.mesh.setSize(gmsh.model.getEntities(0), size)
            gmsh.model.mesh.generate(2)
            path = tmp_path / f"independent-{index}.msh"
            gmsh.write(str(path))
        finally:
            gmsh.finalize()
        mesh = MeshTri.load(path)
        assert f"material-{index}" in mesh.subdomains
        assert "interface" in mesh.boundaries
        bases.append(Basis(mesh, ElementTriP1()))
    trace = build_stationary_interface(bases[0], "interface", bases[1], "interface")
    assert len(trace.interface.sides[0].facet_ids) != len(trace.interface.sides[1].facet_ids)
    mortar = build_mortar_coupling(trace)
    matrices = tuple(asm(BilinearForm(heat_stiffness_planar), b, k=1.0, depth=1.0) for b in bases)
    conditions = tuple(DirichletData(_external_dofs(b), b.doflocs[0, _external_dofs(b)]) for b in bases)
    solution = mortar.assemble_system(matrices, dirichlet=conditions).solve()
    for field, basis in zip(solution.fields, bases):
        np.testing.assert_allclose(field, basis.doflocs[0], atol=1e-11)
    np.testing.assert_allclose(mortar.evaluate_multiplier(solution.multiplier), -1.0, atol=1e-11)
    assert solution.weak_jump_norm < 1e-12
