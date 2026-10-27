"""Analytical and topology regressions for shared-DOF mesh interfaces."""

from dataclasses import dataclass, replace
import json

import numpy as np
import pytest
from skfem import (
    Basis, BilinearForm, ElementQuad1, ElementQuad2, ElementQuadP,
    ElementTriP1, ElementTriP2, ElementTriP3, ElementTriP4, ElementTriP1DG,
    ElementVector, LinearForm, MeshQuad, MeshTri, asm, condense, solve,
)

from scikit_femm.mesh import (
    InterfaceError, InterfaceKind, InterfaceMapping, InterfaceMetric,
    MeshInterface, PolylineTrace, build_conforming_interface,
)
from scikit_femm.physics.thermal import heat_stiffness_axisym, heat_stiffness_planar


def _split_mesh(mesh_type=MeshTri, n=4):
    return mesh_type.init_tensor(np.linspace(0.0, 2.0, 2 * n + 1),
                                 np.linspace(0.0, 1.0, n + 1)).with_subdomains({
        "left": lambda x: x[0] < 1.0,
        "right": lambda x: x[0] > 1.0,
    })


def test_stretched_quad_interface_uses_exact_edge_chart_before_native_basis(monkeypatch):
    mesh=MeshQuad.init_tensor([.029,.029000001,.03],[.46,.48,.5])
    points=mesh.p.copy()
    points[0]+=.0003*np.sin(np.pi*(points[0]-.029)/.001)*np.sin(np.pi*(points[1]-.46)/.04)
    mesh=replace(mesh,doflocs=points).with_subdomains({
        'left':lambda x:x[0]<.0290001,'right':lambda x:x[0]>.0290001})
    basis=Basis(mesh,ElementQuad2())
    # Facet construction must work even when the native iterative volume
    # inverse is unavailable. The actual native gradients/metric remain used.
    def unavailable(*args,**kwargs):raise RuntimeError('volume inverse unavailable')
    monkeypatch.setattr(type(basis.mapping),'invF',unavailable)
    interface=build_conforming_interface(basis,'left','right',metric=InterfaceMetric('axisymmetric'))
    field=(1+2j)*(basis.doflocs[0]+3*basis.doflocs[1])
    observed=interface.evaluate(field)
    assert interface.l2_norm(observed.jump)<1e-12
    for gradient in observed.gradients:
        np.testing.assert_allclose(gradient[0],1+2j,rtol=1e-6,atol=1e-6)
        np.testing.assert_allclose(gradient[1],3+6j,rtol=1e-6,atol=1e-6)


@pytest.mark.parametrize("mesh_type,element,degree", [
    (MeshTri, ElementTriP1(), 1), (MeshTri, ElementTriP2(), 2),
    (MeshTri, ElementTriP3(), 3), (MeshTri, ElementTriP4(), 4),
    (MeshQuad, ElementQuad1(), 1), (MeshQuad, ElementQuad2(), 2),
    (MeshQuad, ElementQuadP(3), 3),
])
def test_shared_topology_high_order_dofs_orientation_and_complex_traces(mesh_type, element, degree):
    mesh = _split_mesh(mesh_type)
    basis = Basis(mesh, element)
    adapter = build_conforming_interface(basis, "left", "right", metric=InterfaceMetric(depth=0.4))
    first, second = adapter.interface.sides
    assert adapter.interface.kind is InterfaceKind.CONFORMING
    assert not adapter.interface.requires_coupling
    assert adapter.global_dof_count == basis.N
    np.testing.assert_array_equal(first.dof_ids, second.dof_ids)
    assert len(first.dof_ids) == 4 * degree + 1
    assert first.trace_degree == degree
    assert np.all(np.isin(first.element_ids, mesh.subdomains["left"]))
    assert np.all(np.isin(second.element_ids, mesh.subdomains["right"]))
    trace, = first.traces
    np.testing.assert_array_equal(trace.node_ids[[0, -1]],
                                  np.array([np.argmin(np.linalg.norm(mesh.p - [[1.0], [0.0]], axis=0)),
                                            np.argmin(np.linalg.norm(mesh.p - [[1.0], [1.0]], axis=0))]))
    assert not trace.closed
    np.testing.assert_allclose(trace.position(adapter.quadrature.parameters), adapter.quadrature.points, atol=1e-14)
    np.testing.assert_allclose(adapter.quadrature.tangents[1], 1.0, atol=1e-14)
    np.testing.assert_allclose(adapter.quadrature.normals[0][0], 1.0, atol=1e-14)
    np.testing.assert_array_equal(adapter.quadrature.normals[0], -adapter.quadrature.normals[1])
    assert adapter.integrate(1.0) == pytest.approx(0.4, abs=1e-14)
    # Interface endpoint Dirichlet DOFs remain the same global unknowns.
    assert len(np.intersect1d(first.dof_ids, basis.get_dofs().all())) == 2
    coefficients = np.random.default_rng(21).normal(size=basis.N) * (1.0 + 2.0j)
    evaluated = adapter.evaluate(coefficients)
    assert np.iscomplexobj(evaluated.values[0])
    assert adapter.l2_norm(evaluated.jump) < 1e-12
    reversed_adapter = build_conforming_interface(basis, "right", "left", metric=InterfaceMetric(depth=0.4))
    assert reversed_adapter.interface.sides[1].side_id == first.side_id
    np.testing.assert_array_equal(reversed_adapter.interface.sides[0].facet_ids, first.facet_ids)
    np.testing.assert_allclose(reversed_adapter.quadrature.normals[0], -adapter.quadrature.normals[0])
    np.testing.assert_allclose(reversed_adapter.evaluate(coefficients).gradients[0], evaluated.gradients[1])
    assert not first.node_ids.flags.writeable
    assert not adapter.quadrature.weights.flags.writeable


@pytest.mark.parametrize("mesh_type,element", [
    (MeshTri, ElementTriP1()), (MeshTri, ElementTriP2()),
    (MeshQuad, ElementQuad1()), (MeshQuad, ElementQuad2()),
])
@pytest.mark.parametrize("amplitude", [1.0, 1.0 + 2.0j])
def test_two_material_planar_patch_continuity_and_flux_conservation(mesh_type, element, amplitude, record_property):
    mesh = _split_mesh(mesh_type)
    basis = Basis(mesh, element)
    k0, k1, depth = 2.0, 5.0, 0.4
    k = np.where(mesh.p[:, mesh.t].mean(axis=1)[0] < 1.0, k0, k1)
    stiffness = asm(BilinearForm(heat_stiffness_planar), basis, k=k[:, None], depth=depth)
    flux = 1.0 / (1.0 / k0 + 1.0 / k1)

    def exact(x):
        return amplitude * flux * np.where(x[0] <= 1.0, x[0] / k0,
                                           1.0 / k0 + (x[0] - 1.0) / k1)

    prescribed = exact(basis.doflocs)
    boundary = basis.get_dofs().all()
    solution = solve(*condense(stiffness, np.zeros(basis.N, dtype=prescribed.dtype),
                               x=prescribed, D=boundary))
    adapter = build_conforming_interface(basis, "left", "right", metric=InterfaceMetric(depth=depth))
    # Creating interface observations cannot change assembly or introduce DOFs.
    assembled_again = asm(BilinearForm(heat_stiffness_planar), basis, k=k[:, None], depth=depth)
    assert (assembled_again - stiffness).nnz == 0
    assert stiffness.shape == (adapter.global_dof_count, adapter.global_dof_count)
    assert np.max(np.abs(solution - prescribed)) < 1e-12
    traces = adapter.evaluate(solution)
    np.testing.assert_allclose(traces.values[0], exact(adapter.quadrature.points), atol=1e-12)
    assert adapter.l2_norm(traces.jump) < 1e-12
    outward = [-coefficient * np.sum(gradient * normal, axis=0)
               for coefficient, gradient, normal in zip((k0, k1), traces.gradients,
                                                         adapter.quadrature.normals)]
    balance = adapter.flux_balance(*outward)
    assert balance.side_integrals[0] == pytest.approx(-amplitude * depth * flux, abs=1e-12)
    assert abs(balance.total) < 1e-12
    assert balance.jump_l2 < 1e-11
    free = np.setdiff1d(np.arange(basis.N), boundary)
    residual = np.linalg.norm((stiffness @ solution)[free])
    scale = np.linalg.norm(stiffness.data) * np.linalg.norm(solution)
    assert residual / scale < 1e-13
    for name, value in (("max_nodal_error", np.max(np.abs(solution - prescribed))),
                        ("jump_l2", adapter.l2_norm(traces.jump)),
                        ("flux_imbalance_abs", abs(balance.total)),
                        ("flux_jump_l2", balance.jump_l2),
                        ("scaled_free_residual", residual / scale)):
        record_property(name, float(value))


@pytest.mark.parametrize("mesh_type,element", [(MeshTri, ElementTriP1()), (MeshQuad, ElementQuad2())])
def test_axisymmetric_two_material_patch_metric_and_complex_flux(mesh_type, element, record_property):
    mesh = mesh_type.init_tensor(np.linspace(1.0, 3.0, 9), np.linspace(0.0, 1.0, 5)).with_subdomains({
        "lower": lambda x: x[1] < 0.5,
        "upper": lambda x: x[1] > 0.5,
    })
    basis = Basis(mesh, element)
    k0, k1, amplitude = 2.0, 5.0, 1.7 - 0.3j
    k = np.where(mesh.p[:, mesh.t].mean(axis=1)[1] < 0.5, k0, k1)
    stiffness = asm(BilinearForm(heat_stiffness_axisym), basis, k=k[:, None])
    flux = 1.0 / (0.5 / k0 + 0.5 / k1)
    z = basis.doflocs[1]
    prescribed = amplitude * flux * np.where(z <= 0.5, z / k0, 0.5 / k0 + (z - 0.5) / k1)
    solution = solve(*condense(stiffness, np.zeros(basis.N, dtype=complex),
                               x=prescribed, D=basis.get_dofs().all()))
    adapter = build_conforming_interface(basis, "lower", "upper",
                                         metric=InterfaceMetric("axisymmetric"))
    assert adapter.integrate(1.0) == pytest.approx(8.0 * np.pi, rel=1e-14)
    assert np.max(np.abs(solution - prescribed)) < 1e-12
    traces = adapter.evaluate(solution)
    outward = [-coefficient * np.sum(gradient * normal, axis=0)
               for coefficient, gradient, normal in zip((k0, k1), traces.gradients,
                                                         adapter.quadrature.normals)]
    balance = adapter.flux_balance(*outward)
    assert balance.side_integrals[0] == pytest.approx(-amplitude * flux * 8.0 * np.pi, abs=1e-10)
    assert abs(balance.total) < 1e-10
    assert balance.jump_l2 < 1e-10
    assert adapter.l2_norm(traces.jump) < 1e-12
    for name, value in (("max_nodal_error", np.max(np.abs(solution - prescribed))),
                        ("jump_l2", adapter.l2_norm(traces.jump)),
                        ("flux_imbalance_abs", abs(balance.total)),
                        ("flux_jump_l2", balance.jump_l2),
                        ("area_error_abs", abs(adapter.integrate(1.0) - 8.0 * np.pi))):
        record_property(name, float(value))


def test_closed_loop_components_and_outward_normals():
    mesh = MeshTri.init_tensor(np.linspace(0.0, 2.0, 9), np.linspace(0.0, 2.0, 9))
    centers = mesh.p[:, mesh.t].mean(axis=1)
    inside = ((centers[0] > 0.5) & (centers[0] < 1.5)
              & (centers[1] > 0.5) & (centers[1] < 1.5))
    mesh = mesh.with_subdomains({"inside": np.flatnonzero(inside), "outside": np.flatnonzero(~inside)})
    adapter = build_conforming_interface(Basis(mesh, ElementTriP2()), "inside", "outside")
    loop, = adapter.interface.sides[0].traces
    assert loop.closed and loop.node_ids[0] == loop.node_ids[-1]
    assert loop.parameter_bounds[1] == pytest.approx(4.0, abs=1e-14)
    assert adapter.integrate(1.0) == pytest.approx(4.0, abs=1e-14)
    displacement = adapter.quadrature.points - np.array([1.0, 1.0])[:, None, None]
    assert np.all(np.sum(displacement * adapter.quadrature.normals[0], axis=0) > 0.0)
    assert adapter.integrate(adapter.quadrature.normals[0][0]) == pytest.approx(0.0, abs=1e-14)


def test_metric_zero_axis_negative_radius_and_per_radian_measure():
    points = np.array([[0.0, 2.0], [1.0, 1.0]])
    np.testing.assert_allclose(InterfaceMetric("axisymmetric").factor(points), [0.0, 4.0 * np.pi])
    np.testing.assert_allclose(InterfaceMetric("axisymmetric", azimuthal_span=1.0).factor(points), [0.0, 2.0])
    with pytest.raises(InterfaceError, match="negative radius"):
        InterfaceMetric("axisymmetric").factor(np.array([[-0.1], [1.0]]))


def test_independent_and_future_air_gap_descriptors_keep_separate_frames():
    base = build_conforming_interface(Basis(_split_mesh(), ElementTriP1()), "left", "right").interface
    independent = replace(base.sides[1], mesh_id="other-mesh", dof_ids=base.sides[1].dof_ids + 1000)
    stationary = MeshInterface("independent", InterfaceKind.STATIONARY_NONCONFORMING,
                                (base.sides[0], independent))
    assert stationary.requires_coupling
    assert stationary.sides[0].mesh_id != stationary.sides[1].mesh_id

    @dataclass(frozen=True)
    class CircleTrace:
        radius: float
        parameter_name: str = "angle"
        closed: bool = True
        parameter_bounds: tuple = (0.0, 2.0 * np.pi)

        def position(self, parameter):
            return self.radius * np.array([np.cos(parameter), np.sin(parameter)])

        def tangent(self, parameter):
            return np.array([-np.sin(parameter), np.cos(parameter)])

        def line_jacobian(self, parameter):
            return np.full(np.asarray(parameter).shape, self.radius)

    rotor = replace(base.sides[0], frame_id="rotor", traces=(CircleTrace(1.0),))
    stator = replace(independent, frame_id="stator", traces=(CircleTrace(1.1),))
    moving = MeshInterface("gap", InterfaceKind.MOVING_AIR_GAP, (rotor, stator),
                           mapping=InterfaceMapping("angle", offset=0.2, period=2.0 * np.pi,
                                                     phase=np.exp(0.3j), revision=1))
    assert moving.requires_coupling
    assert moving.mapping.offset == 0.2
    assert moving.sides[0].traces[0].position(0.0)[0] != moving.sides[1].traces[0].position(0.0)[0]
    with pytest.raises(InterfaceError, match="same mesh"):
        MeshInterface("bad-shared", InterfaceKind.CONFORMING, stationary.sides)


@pytest.mark.parametrize("element", [ElementTriP1DG(), ElementVector(ElementTriP1())])
def test_discontinuous_and_vector_spaces_are_not_shared_scalar_interfaces(element):
    with pytest.raises(InterfaceError, match="continuous scalar"):
        build_conforming_interface(Basis(_split_mesh(), element), "left", "right")


def test_invalid_domains_overlap_no_adjacency_and_field_shape():
    mesh = _split_mesh()
    basis = Basis(mesh, ElementTriP1())
    with pytest.raises(InterfaceError, match="Unknown"):
        build_conforming_interface(basis, "left", "absent")
    with pytest.raises(InterfaceError, match="distinct"):
        build_conforming_interface(basis, "left", "left")
    overlapping = mesh.with_subdomains({"overlap": np.arange(mesh.nelements)})
    with pytest.raises(InterfaceError, match="overlap"):
        build_conforming_interface(Basis(overlapping, ElementTriP1()), "left", "overlap")
    separated = mesh.with_subdomains({"farleft": lambda x: x[0] < 0.5,
                                     "farright": lambda x: x[0] > 1.5})
    with pytest.raises(InterfaceError, match="no shared"):
        build_conforming_interface(Basis(separated, ElementTriP1()), "farleft", "farright")
    adapter = build_conforming_interface(basis, "left", "right")
    with pytest.raises(InterfaceError, match="coefficients"):
        adapter.evaluate(np.zeros(basis.N + 1))
    with pytest.raises(InterfaceError, match="quadrature"):
        adapter.integrate(np.zeros(3))


def test_disconnected_components_and_alternating_native_side_order():
    mesh = MeshTri.init_tensor(np.linspace(0.0, 3.0, 13), np.linspace(0.0, 1.0, 5))
    # Shuffle cells so f2t's native side does not follow material ordering.
    permutation = np.random.default_rng(14).permutation(mesh.nelements)
    mesh = MeshTri(mesh.p, mesh.t[:, permutation]).with_subdomains({
        "outer": lambda x: (x[0] < 1.0) | (x[0] > 2.0),
        "middle": lambda x: (x[0] > 1.0) & (x[0] < 2.0),
    })
    basis = Basis(mesh, ElementTriP2())
    adapter = build_conforming_interface(basis, "outer", "middle")
    assert len(adapter.interface.sides[0].traces) == 2
    assert set(adapter.quadrature.component_ids) == {0, 1}
    assert adapter.integrate(1.0) == pytest.approx(2.0, abs=1e-14)
    for index, expected_normal in enumerate((1.0, -1.0)):
        selected = adapter.quadrature.component_ids == index
        np.testing.assert_allclose(adapter.quadrature.normals[0][0, selected], expected_normal, atol=1e-14)
        trace = adapter.interface.sides[0].traces[index]
        np.testing.assert_allclose(trace.position(adapter.quadrature.parameters[selected]),
                                   adapter.quadrature.points[:, selected], atol=1e-14)
    coefficients = basis.doflocs[0] ** 2 + basis.doflocs[1]
    traces = adapter.evaluate(coefficients)
    assert adapter.l2_norm(traces.jump) < 1e-12
    np.testing.assert_allclose(traces.gradients[0][0], 2.0 * adapter.quadrature.points[0], atol=1e-12)
    np.testing.assert_allclose(traces.gradients[1][1], 1.0, atol=1e-12)


def test_branched_interface_requires_explicit_splitting():
    mesh = MeshQuad.init_tensor(np.arange(3.0), np.arange(3.0)).with_subdomains({
        "a": lambda x: (x[0] < 1.0) == (x[1] < 1.0),
        "b": lambda x: (x[0] < 1.0) != (x[1] < 1.0),
    })
    with pytest.raises(InterfaceError, match="Branched"):
        build_conforming_interface(Basis(mesh, ElementQuad1()), "a", "b")


def test_distorted_bilinear_quads_preserve_shared_trace_and_geometric_measure():
    original = _split_mesh(MeshQuad)
    points = original.p.copy()
    points[0] += 0.07 * np.sin(np.pi * points[1]) * points[0] * (2.0 - points[0])
    mesh = MeshQuad(points, original.t, _subdomains=original.subdomains)
    basis = Basis(mesh, ElementQuad2())
    adapter = build_conforming_interface(basis, "left", "right")
    coefficients = np.random.default_rng(5).normal(size=basis.N)
    assert adapter.l2_norm(adapter.evaluate(coefficients).jump) < 1e-12
    trace, = adapter.interface.sides[0].traces
    assert adapter.integrate(1.0) == pytest.approx(trace.parameter_bounds[1], abs=1e-13)
    np.testing.assert_allclose(np.sum(adapter.quadrature.normals[0] ** 2, axis=0), 1.0, atol=1e-13)
    np.testing.assert_allclose(np.sum(adapter.quadrature.normals[0] * adapter.quadrature.tangents, axis=0),
                               0.0, atol=1e-13)


def test_polyline_chart_and_invalid_identifier_diagnostics():
    trace = PolylineTrace([[0.0, 1.0, 1.0], [0.0, 0.0, 2.0]], [3, 4, 5], [0, 1], [1, -1])
    np.testing.assert_allclose(trace.position([0.5, 1.5, 3.0]), [[0.5, 1.0, 1.0], [0.0, 0.5, 2.0]])
    np.testing.assert_allclose(trace.tangent([0.5, 1.5]), [[1.0, 0.0], [0.0, 1.0]])
    np.testing.assert_array_equal(trace.line_jacobian([0.0, 3.0]), [1.0, 1.0])
    with pytest.raises(InterfaceError, match="outside"):
        trace.position(3.1)
    with pytest.raises(InterfaceError, match="integer"):
        replace(trace, node_ids=[3.0, 4.5, 5.0])


def test_manufactured_solution_refinement_and_raw_flux_jump(record_property):
    results = []
    for n in (4, 8, 16):
        mesh = _split_mesh(n=n)
        basis = Basis(mesh, ElementTriP1(), intorder=6)
        x, y = np.asarray(basis.global_coordinates())
        mode0 = np.sin(np.pi * x / 2.0) * np.sin(np.pi * y)
        mode1 = 0.3 * np.sin(np.pi * x) * np.sin(np.pi * y)

        @LinearForm
        def source(v, w):
            return ((1.25 * np.pi ** 2 * np.sin(np.pi * w.x[0] / 2.0)
                     + 0.6 * np.pi ** 2 * np.sin(np.pi * w.x[0]))
                    * np.sin(np.pi * w.x[1]) * v)

        stiffness = asm(BilinearForm(heat_stiffness_planar), basis, k=1.0, depth=1.0)
        solution = solve(*condense(stiffness, asm(source, basis), D=basis.get_dofs().all()))
        field = basis.interpolate(solution)
        l2 = np.sqrt(np.sum(basis.dx * (field - mode0 - mode1) ** 2))
        gradient = np.array([
            (0.5 * np.pi * np.cos(np.pi * x / 2.0) + 0.3 * np.pi * np.cos(np.pi * x)) * np.sin(np.pi * y),
            np.pi * (np.sin(np.pi * x / 2.0) + 0.3 * np.sin(np.pi * x)) * np.cos(np.pi * y),
        ])
        energy_error = np.sqrt(np.sum(basis.dx * np.sum((field.grad - gradient) ** 2, axis=0)))
        adapter = build_conforming_interface(basis, "left", "right", intorder=6)
        traces = adapter.evaluate(solution)
        outward = [-np.sum(g * normal, axis=0)
                   for g, normal in zip(traces.gradients, adapter.quadrature.normals)]
        balance = adapter.flux_balance(*outward)
        assert adapter.l2_norm(traces.jump) < 1e-12
        results.append((n, float(l2), float(energy_error), balance.jump_l2, abs(balance.total)))
    print("interface refinement (n, L2, energy, flux-jump-L2, signed-flux-abs):", results)
    record_property("refinement", json.dumps(results))
    results = np.asarray(results)
    # P1 expectations: O(h^2) in L2, O(h) in energy and raw interface flux jump.
    assert np.all(results[:-1, 1] / results[1:, 1] > 3.0)
    assert np.all(results[:-1, 2] / results[1:, 2] > 1.8)
    assert np.all(results[:-1, 3] / results[1:, 3] > 1.6)


@pytest.mark.integration
def test_gmsh_material_policy_quad_mesh_has_a_shared_interface(tmp_path, monkeypatch):
    import gmsh
    from scikit_femm.core.general import AnalysisDomain, LengthUnit, Material
    from scikit_femm.geometry import Geometry, Line, Node
    from scikit_femm.materials import ConstantMeshPolicy, StructuredMeshPolicy
    from scikit_femm.physics.magnetic import MagneticProblem

    monkeypatch.chdir(tmp_path)
    geometry = Geometry()
    points = [Node(0.0, 0.0), Node(1.0, 0.0), Node(2.0, 0.0),
              Node(0.0, 1.0), Node(1.0, 1.0), Node(2.0, 1.0)]
    for a, b in ((0, 1), (1, 2), (2, 5), (5, 4), (4, 3), (3, 0), (1, 4)):
        geometry.add_line(Line(points[a], points[b]))
    problem = MagneticProblem(mesh_file=str(tmp_path / "interface.msh"))
    problem.define_problem(0.0, LengthUnit.METERS, "planar", domain=AnalysisDomain.FREQUENCY)
    try:
        problem.create_gmsh_geometry(geometry)
        for index, name in enumerate(("left", "right")):
            material = Material(material_name=name, mesh_size=0.3,
                                mesh_policy=ConstantMeshPolicy(prefer_structured=True,
                                    structured=StructuredMeshPolicy(nodes_x=4, nodes_y=3 + 2 * index,
                                                                      recombine=True)))
            problem.add_material(material)
            problem.define_block_label(Node(0.5 + index, 0.5), material)
        problem.create_skfem_mesh(verbose=0)
    finally:
        if gmsh.is_initialized():
            gmsh.finalize()
    adapter = build_conforming_interface(Basis(problem.skmesh, problem.elemtype), "left", "right")
    assert problem.mesh_cell_type == "quad"
    assert len(adapter.interface.sides[0].facet_ids) == 4
    assert len(adapter.interface.sides[0].node_ids) == 5
    assert len(adapter.interface.sides[0].dof_ids) == 5
    assert adapter.integrate(1.0) == pytest.approx(1.0, abs=1e-12)
    np.testing.assert_array_equal(adapter.interface.sides[0].dof_ids, adapter.interface.sides[1].dof_ids)
