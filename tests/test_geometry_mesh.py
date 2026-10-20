"""Characterization tests for the pre-WP1 geometry and Gmsh pipeline."""

import math

import gmsh
import meshio
import numpy as np
import pytest
from skfem import MeshTri

from scikit_femm.core.general import AnalysisDomain, Boundary, LengthUnit, Material
from scikit_femm.geometry.primitives import CircleArc, Geometry, Line, Node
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
