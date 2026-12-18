"""Characterization tests for the pre-WP1 geometry and Gmsh pipeline."""

import math

import gmsh
import meshio
import numpy as np
import pytest
from skfem import Basis, MeshTri

from scikit_femm.core.general import AnalysisDomain, Boundary, LengthUnit, Material
from scikit_femm.geometry.primitives import CircleArc, Geometry, Line, Node
from scikit_femm.materials.mesh_policy import (
    BoxRefinement,
    ConstantMeshPolicy,
    MeshRegion,
    StructuredMeshPolicy,
    resolve_mesh_policy,
)
from scikit_femm.physics.magnetic import MagneticProblem


def test_node_rotation_mirror_and_line_selection():
    point = Node(2.0, 0.0, id="p", precision=12)
    rotated = point.rotate_about(Node(1.0, 0.0), 90.0, degrees=True)

    assert rotated.as_tuple() == pytest.approx((1.0, 1.0), abs=1.0e-12)
    assert rotated.id == point.id
    assert point.mirror(0).as_tuple() == (-2.0, 0.0)
    assert point.mirror(1).as_tuple() == (2.0, 0.0)

    line = Line(Node(0.0, 0.0), Node(2.0, 0.0))
    assert line.selection_point().as_tuple() == (1.0, 0.0)
    assert line.distance_to_point(1.0, 3.0) == pytest.approx(3.0)


def test_arc_selection_point_and_geometry_rotation_preserve_connectivity():
    start, center, end = Node(1.0, 0.0), Node(0.0, 0.0), Node(0.0, 1.0)
    arc = CircleArc(start, center, end)
    selected = arc.selection_point()
    assert selected.as_tuple() == pytest.approx((math.sqrt(0.5), math.sqrt(0.5)), abs=1.0e-2)

    geometry = Geometry()
    geometry.add_line(Line(start, end))
    geometry.nodes.append(center)
    geometry.add_arc(arc)
    start_id, end_id = start.id, end.id
    geometry.rotate_about(Node(0.0, 0.0), 90.0, degrees=True)

    start_after = geometry.find_node(start_id)
    end_after = geometry.find_node(end_id)
    assert start_after.as_tuple() == pytest.approx((0.0, 1.0), abs=1.0e-6)
    assert end_after.as_tuple() == pytest.approx((-1.0, 0.0), abs=1.0e-6)
    assert geometry.lines[0].start_pt is start_after
    assert geometry.lines[0].end_pt is end_after
    assert geometry.circle_arcs[0].start_pt is start_after
    assert geometry.circle_arcs[0].center_pt is geometry.find_node(center.id)
    assert geometry.circle_arcs[0].end_pt is end_after


def _square_geometry():
    points = [Node(0.0, 0.0, meshsize=0.25), Node(1.0, 0.0, meshsize=0.25),
              Node(1.0, 1.0, meshsize=0.25), Node(0.0, 1.0, meshsize=0.25)]
    geometry = Geometry()
    lines = [Line(points[i], points[(i + 1) % 4]) for i in range(4)]
    for line in lines:
        geometry.add_line(line)
    return geometry, lines


@pytest.mark.integration
@pytest.mark.parametrize("unit", [LengthUnit.METERS, LengthUnit.MILLIMETERS])
def test_one_material_policy_creates_structured_seed_faces(tmp_path, unit):
    """The caller supplies one region/label; policy subdivisions stay internal."""
    geometry, _ = _square_geometry()
    problem = MagneticProblem(mesh_file=str(tmp_path / "policy_regions.msh"))
    problem.define_problem(0., unit, "planar", polyord=1)
    try:
        problem.create_gmsh_geometry(geometry, enclosing_bounds=(0., 0., 1., 1.))
        gmsh.option.setNumber("General.Terminal", 0)
        regions = tuple(
            MeshRegion(bounds, ConstantMeshPolicy(
                mesh_size=.2, prefer_structured=True,
                structured=StructuredMeshPolicy(nodes_x=nx, nodes_y=9, recombine=True),
            ).resolve(.2))
            for bounds, nx in (((0., 0., .4, 1.), 5), ((.4, 0., 1., 1.), 7))
        )
        steel = Material("steel", mesh_size=.2,
                         mesh_policy=ConstantMeshPolicy(mesh_size=.2, regions=regions))
        problem.add_material(steel)
        problem.define_block_label(Node(.5, .5), steel)
        assert len(problem.blocklabels) == 1
        problem.create_skfem_mesh(verbose=0, cell_type="quad")

        assert tuple(problem.materials) == ("steel",)
        assert tuple(problem.skmesh.subdomains) == ("steel",)
        assert len(problem.skmesh.subdomains["steel"]) == problem.skmesh.nelements == 80
        assert len(problem.transfinite_surfaces) == 2
        # Both requested face widths survived material-level grouping.
        x = np.unique(np.round(problem.skmesh.p[0] / problem.unit, 12))
        np.testing.assert_allclose(x, np.linspace(0., 1., 11), atol=1e-12)
    finally:
        if gmsh.isInitialized():
            gmsh.finalize()


@pytest.mark.integration
def test_material_label_boundary_physical_tags_and_triangle_mesh(tmp_path, monkeypatch):
    """The legacy OCC pipeline maps named labels and boundaries into a P1 mesh."""
    monkeypatch.chdir(tmp_path)
    geometry, lines = _square_geometry()
    problem = MagneticProblem(mesh_file=str(tmp_path / "square.msh"))
    problem.define_problem(
        0.0,
        LengthUnit.METERS,
        "planar",
        domain=AnalysisDomain.FREQUENCY,
        polyord=1,
    )
    problem.create_gmsh_geometry(geometry)
    gmsh.option.setNumber("General.Terminal", 0)

    material = Material(material_name="air", mesh_size=0.25)
    problem.add_material(material)
    label = Node(0.5, 0.5, meshsize=0.25)
    problem.define_block_label(label, material)

    boundary = Boundary(name="outer", model=object())
    problem.add_boundary(boundary)
    for line in lines:
        problem.set_boundary_definition_segment(line.selection_point(), boundary)

    problem.create_skfem_mesh(verbose=0)

    assert problem.mesh_location.exists()
    assert isinstance(problem.skmesh, MeshTri)
    assert problem.skmesh.p.shape[0] == 2
    assert problem.skmesh.t.shape[0] == 3
    assert problem.skmesh.t.shape[1] > 0
    assert Basis(problem.skmesh, problem.elemtype).N > 0
    assert "air" in problem.skmesh.subdomains
    assert len(problem.skmesh.subdomains["air"]) == problem.skmesh.t.shape[1]

    gmsh_mesh = meshio.read(problem.mesh_location)
    assert gmsh_mesh.field_data["outer"][1] == 1
    assert gmsh_mesh.field_data["air"][1] == 2
    assert boundary.physical_tag == int(gmsh_mesh.field_data["outer"][0])
    assert problem.blocklabels[label.id].onface is not None
    assert "air" in problem.skmesh.subdomains


@pytest.mark.integration
def test_gmsh_arc_entity_and_named_physical_boundary(tmp_path, monkeypatch):
    """The Gmsh backend retains an OCC circular arc in its named boundary group."""
    monkeypatch.chdir(tmp_path)
    if gmsh.is_initialized():
        gmsh.finalize()
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    try:
        start, center, end = Node(1.0, 0.0), Node(0.0, 0.0), Node(0.0, 1.0)
        geometry = Geometry()
        geometry.nodes.append(center)  # OCC arcs refer to their center as a point entity.
        arc = CircleArc(start, center, end)
        geometry.add_arc(arc)

        problem = MagneticProblem()
        problem.unit = 1.0
        problem.create_gmsh_geometry(geometry)
        gmsh.model.occ.synchronize()
        arc_tag = next(iter(problem.arcs))
        assert gmsh.model.getType(1, arc_tag) == "Circle"

        boundary = Boundary(name="arc-boundary", model=object())
        problem.add_boundary(boundary)
        problem.selected1d = [arc_tag]
        problem.set_arc_segment_prop(15.0, "arc-boundary", hide=0, group=0)
        problem.build_gmsh_boundaries()

        physical_tag = problem.get_physical_tag_by_name(1, "arc-boundary")
        assert physical_tag == boundary.physical_tag
        assert list(gmsh.model.getEntitiesForPhysicalGroup(1, physical_tag)) == [arc_tag]
    finally:
        if gmsh.is_initialized():
            gmsh.finalize()


def _rectangular_grid(nx, ny):
    geometry = Geometry()
    nodes = {(i, j): Node(float(i), float(j), meshsize=0.5)
             for i in range(nx + 1) for j in range(ny + 1)}
    edges = set()
    for i in range(nx):
        for j in range(ny):
            corners = ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1))
            for index, first in enumerate(corners):
                second = corners[(index + 1) % 4]
                edge_key = tuple(sorted((first, second)))
                if edge_key not in edges:
                    geometry.add_line(Line(nodes[first], nodes[second]))
                    edges.add(edge_key)
    return geometry


def test_four_adjacent_material_policies_reconcile_conforming_quad_edges(tmp_path, monkeypatch):
    """Different material sizes/counts share resolved transfinite interfaces."""
    monkeypatch.chdir(tmp_path)
    problem = MagneticProblem(mesh_file=str(tmp_path / "four-materials.msh"))
    problem.define_problem(0.0, LengthUnit.METERS, "planar", domain=AnalysisDomain.FREQUENCY)
    problem.create_gmsh_geometry(_rectangular_grid(2, 2))

    policies = [
        StructuredMeshPolicy(nodes_x=3, nodes_y=3, recombine=True),
        StructuredMeshPolicy(nodes_x=4, nodes_y=4, recombine=True),
        StructuredMeshPolicy(nodes_x=5, nodes_y=3, recombine=True),
        StructuredMeshPolicy(nodes_x=3, nodes_y=5, recombine=True),
    ]
    sizes = [0.8, 0.6, 0.5, 0.7]
    materials = []
    for index, (size, structured) in enumerate(zip(sizes, policies)):
        material = Material(
            material_name=f"region-{index}",
            mesh_size=size,
            mesh_policy=ConstantMeshPolicy(
                mesh_size=size,
                prefer_structured=True,
                structured=structured,
            ),
        )
        problem.add_material(material)
        problem.define_block_label(Node(index % 2 + 0.5, index // 2 + 0.5), material)
        materials.append(material)

    problem.create_skfem_mesh(verbose=0)

    assert problem.mesh_cell_type == "quad"
    assert problem.skmesh.p.shape[0] == 2
    assert problem.skmesh.t.shape[0] == 4
    assert set(problem.skmesh.subdomains) == {mat.material_name for mat in materials}
    assert all(len(problem.skmesh.subdomains[mat.material_name]) > 0 for mat in materials)
    mesh = meshio.read(problem.mesh_location)
    assert mesh.cells_dict["quad"].shape[0] == problem.skmesh.t.shape[1]
    assert Basis(problem.skmesh, problem.elemtype).N > 0
    assert all(mesh.field_data[mat.material_name][1] == 2 for mat in materials)

    points = problem.skmesh.p
    for y0, expected_count in ((0.0, 4), (1.0, 5)):
        interface_nodes = np.flatnonzero(
            (np.abs(points[0] - 1.0) < 1.0e-10)
            & (points[1] >= y0 - 1.0e-10)
            & (points[1] <= y0 + 1.0 + 1.0e-10)
        )
        assert len(interface_nodes) == expected_count
        assert len(np.unique(np.round(points[1, interface_nodes], 10))) == expected_count


def test_material_box_refinement_generates_finer_skin_region(tmp_path, monkeypatch):
    """A material-local box policy refines near a designated skin region."""
    monkeypatch.chdir(tmp_path)
    geometry, _ = _square_geometry()
    # Stretch the square while retaining straight-sided faces.
    for node in geometry.nodes:
        node.x *= 4.0
    for line in geometry.lines:
        line.start_pt = next(n for n in geometry.nodes if n.id == line.start_pt.id)
        line.end_pt = next(n for n in geometry.nodes if n.id == line.end_pt.id)

    problem = MagneticProblem(mesh_file=str(tmp_path / "skin-refinement.msh"))
    problem.define_problem(0.0, LengthUnit.METERS, "planar", domain=AnalysisDomain.FREQUENCY)
    problem.create_gmsh_geometry(geometry)
    material = Material(
        material_name="conductor",
        mesh_size=0.5,
        mesh_policy=ConstantMeshPolicy(
            refinements=(BoxRefinement((0.0, 0.0, 0.8, 1.0), mesh_size=0.12, thickness=0.2),),
        ),
    )
    problem.add_material(material)
    problem.define_block_label(Node(2.0, 0.5), material)
    problem.create_skfem_mesh(verbose=0)

    centers = problem.skmesh.p[:, problem.skmesh.t].mean(axis=1)
    left = problem.skmesh.t[:, centers[0] < 0.8]
    right = problem.skmesh.t[:, centers[0] > 2.0]
    left_sizes = np.linalg.norm(
        problem.skmesh.p[:, left[:, 0]] - problem.skmesh.p[:, left[:, 1]], axis=0
    )
    right_sizes = np.linalg.norm(
        problem.skmesh.p[:, right[:, 0]] - problem.skmesh.p[:, right[:, 1]], axis=0
    )
    assert len(left_sizes) > 0 and len(right_sizes) > 0
    assert float(np.median(left_sizes)) < float(np.median(right_sizes))


def test_mesh_policy_defaults_to_legacy_material_size():
    material = Material(material_name="air", mesh_size=0.35)
    resolved = resolve_mesh_policy(material)
    assert resolved.mesh_size == pytest.approx(0.35)
    assert resolved.prefer_structured is False
    assert resolved.refinements == ()


def test_transfinite_progression_creates_graded_skin_normal_nodes(tmp_path, monkeypatch):
    """A progression policy grades the structured mesh toward the billet skin."""
    monkeypatch.chdir(tmp_path)
    problem = MagneticProblem(mesh_file=str(tmp_path / "graded-skin.msh"))
    problem.define_problem(0.0, LengthUnit.METERS, "planar", domain=AnalysisDomain.FREQUENCY)
    problem.create_gmsh_geometry(_rectangular_grid(1, 1))
    material = Material(
        material_name="billet",
        mesh_size=0.25,
        mesh_policy=ConstantMeshPolicy(
            prefer_structured=True,
            structured=StructuredMeshPolicy(
                nodes_x=9,
                nodes_y=3,
                recombine=True,
                distribution_x="Progression",
                coefficient_x=1.5,
            ),
        ),
    )
    problem.add_material(material)
    problem.define_block_label(Node(0.5, 0.5), material)
    problem.create_skfem_mesh(verbose=0)

    points = problem.skmesh.p
    skin_nodes = points[:, np.abs(points[1]) < 1.0e-6]
    skin_nodes = skin_nodes[:, np.argsort(skin_nodes[0])]
    assert len(skin_nodes[0]) == 9
    spacing = np.diff(skin_nodes[0])
    assert np.all(spacing > 0.0)
    assert float(np.max(spacing) / np.min(spacing)) > 1.2
