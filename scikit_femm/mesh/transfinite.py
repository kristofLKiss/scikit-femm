"""Validated conforming transfinite constraints for rectangular OCC faces."""

from __future__ import annotations

from dataclasses import dataclass
from math import ceil, hypot

import gmsh

from ..materials.mesh_policy import (
    MeshPolicyError,
    StructuredMeshPolicy,
    resolve_mesh_policy,
)


@dataclass(frozen=True)
class _Rectangle:
    surface: int
    corners: tuple[int, int, int, int]
    edges: tuple[int, int, int, int]
    x_pair: tuple[int, int]
    y_pair: tuple[int, int]
    x_length: float
    y_length: float


class TransfiniteMeshMixin:
    """Build compatible Gmsh curve counts before any transfinite meshing."""

    @staticmethod
    def _surface_rectangle(surface: int) -> _Rectangle | None:
        curve_tags = [abs(tag) for dim, tag in gmsh.model.getBoundary(
            [(2, surface)], combined=False, oriented=False, recursive=False
        ) if dim == 1]
        if len(curve_tags) != 4 or len(set(curve_tags)) != 4:
            return None

        endpoint_map: dict[int, tuple[int, int]] = {}
        coordinates: dict[int, tuple[float, float]] = {}
        for curve in curve_tags:
            if gmsh.model.getType(1, curve) != "Line":
                return None
            points = [abs(tag) for dim, tag in gmsh.model.getBoundary(
                [(1, curve)], combined=False, oriented=False, recursive=False
            ) if dim == 0]
            if len(points) != 2 or points[0] == points[1]:
                return None
            endpoint_map[curve] = (points[0], points[1])
            for point in points:
                if point not in coordinates:
                    value = gmsh.model.getValue(0, point, [])
                    coordinates[point] = (float(value[0]), float(value[1]))

        if len(coordinates) != 4:
            return None

        # Order the four edges into a closed cycle, independent of OCC tags.
        first_curve = curve_tags[0]
        first_points = endpoint_map[first_curve]
        ordered_corners = [first_points[0], first_points[1]]
        ordered_edges = [first_curve]
        used = {first_curve}
        while len(ordered_edges) < 4:
            current = ordered_corners[-1]
            next_curve = next(
                (curve for curve in curve_tags
                 if curve not in used and current in endpoint_map[curve]),
                None,
            )
            if next_curve is None:
                return None
            a, b = endpoint_map[next_curve]
            next_point = b if a == current else a
            ordered_edges.append(next_curve)
            ordered_corners.append(next_point)
            used.add(next_curve)
        if ordered_corners[-1] != ordered_corners[0]:
            return None
        ordered_corners.pop()

        vectors = []
        lengths = []
        for i, point in enumerate(ordered_corners):
            following = ordered_corners[(i + 1) % 4]
            p0, p1 = coordinates[point], coordinates[following]
            vector = (p1[0] - p0[0], p1[1] - p0[1])
            length = hypot(*vector)
            if length <= 0.0:
                return None
            vectors.append(vector)
            lengths.append(length)

        scale = max(lengths)
        # OCC fragmentation can introduce coordinate offsets around 5e-8 in
        # otherwise shared CAD corners; use a relative tolerance above that
        # backend rounding while remaining strict on the rectangle shape.
        tol = 1.0e-6
        for i in range(4):
            vx, vy = vectors[i]
            wx, wy = vectors[(i + 1) % 4]
            if abs(vx * wx + vy * wy) > tol * lengths[i] * lengths[(i + 1) % 4]:
                return None
        for i in range(4):
            if abs(lengths[i] - lengths[(i + 2) % 4]) > tol * scale:
                return None

        pair0_horizontal = sum(abs(vectors[i][0]) for i in (0, 2))
        pair1_horizontal = sum(abs(vectors[i][0]) for i in (1, 3))
        if pair0_horizontal >= pair1_horizontal:
            x_pair, y_pair = (0, 2), (1, 3)
        else:
            x_pair, y_pair = (1, 3), (0, 2)
        return _Rectangle(
            surface=int(surface),
            corners=tuple(ordered_corners),
            edges=tuple(ordered_edges),
            x_pair=x_pair,
            y_pair=y_pair,
            x_length=0.5 * (lengths[x_pair[0]] + lengths[x_pair[1]]),
            y_length=0.5 * (lengths[y_pair[0]] + lengths[y_pair[1]]),
        )

    def apply_transfinite_mesh(self):
        """Apply policies after OCC fragmentation and before `mesh.generate`.

        Opposite edges of every transfinite rectangle are unioned in a
        constraint graph.  Each connected group receives the largest
        requested node count, preserving identical shared-edge discretization
        throughout adjacent material regions.
        """
        if not self.gmsh_initialised:
            raise RuntimeError("Gmsh is not initialized!")
        gmsh.model.occ.synchronize()

        self.transfinite_curve_nodes = {}
        self.transfinite_surfaces = set()

        face_materials: dict[int, set[str]] = {}
        for label in self.blocklabels.values():
            if label.blockname is not None and label.onface is not None:
                face_materials.setdefault(int(label.onface), set()).add(label.blockname)

        active: dict[int, tuple[StructuredMeshPolicy, float]] = {}
        for face, material_names in face_materials.items():
            for name in material_names:
                material = self.materials.get(name)
                if material is None:
                    continue
                label = next(label for label in self.blocklabels.values()
                             if label.onface == face and label.blockname == name)
                resolved = resolve_mesh_policy(
                    material, point=(label.x / self.unit, label.y / self.unit)
                )
                if not resolved.prefer_structured:
                    continue
                settings = resolved.structured or StructuredMeshPolicy()
                active[face] = (settings, resolved.mesh_size)

        if not active:
            return []

        rectangles: dict[int, _Rectangle] = {}
        settings_by_face: dict[int, tuple[StructuredMeshPolicy, float]] = {}
        for face, (settings, size) in active.items():
            rectangle = self._surface_rectangle(face)
            if rectangle is None:
                if settings.nonrectangular == "error":
                    raise MeshPolicyError(
                        f"Material face {face} requests transfinite meshing but is not a four-line rectangle. "
                        "Use nonrectangular='unstructured' or provide a rectangular CAD region."
                    )
                continue
            rectangles[face] = rectangle
            settings_by_face[face] = (settings, size)

        if not rectangles:
            return []

        parent: dict[int, int] = {}

        def find(curve: int) -> int:
            parent.setdefault(curve, curve)
            if parent[curve] != curve:
                parent[curve] = find(parent[curve])
            return parent[curve]

        def union(first: int, second: int) -> None:
            a, b = find(first), find(second)
            if a != b:
                parent[b] = a

        for face, rectangle in rectangles.items():
            for edge in rectangle.edges:
                find(edge)
            union(rectangle.edges[rectangle.x_pair[0]], rectangle.edges[rectangle.x_pair[1]])
            union(rectangle.edges[rectangle.y_pair[0]], rectangle.edges[rectangle.y_pair[1]])

        desired_nodes: dict[int, int] = {}
        curve_distributions: dict[int, tuple[str, float]] = {}
        for face, rectangle in rectangles.items():
            settings, base_size = settings_by_face[face]
            nx = settings.nodes_x or max(2, int(ceil(rectangle.x_length / base_size)) + 1)
            ny = settings.nodes_y or max(2, int(ceil(rectangle.y_length / base_size)) + 1)
            for pair, count, distribution, coefficient in (
                (rectangle.x_pair, nx, settings.distribution_x, settings.coefficient_x),
                (rectangle.y_pair, ny, settings.distribution_y, settings.coefficient_y),
            ):
                for edge_index in pair:
                    curve = rectangle.edges[edge_index]
                    root = find(curve)
                    desired_nodes[root] = max(desired_nodes.get(root, 2), int(count))
                    requested = (distribution, float(coefficient))
                    previous = curve_distributions.get(curve)
                    if previous is not None and (
                        previous[0] != requested[0]
                        or abs(previous[1] - requested[1]) > 1.0e-12
                    ):
                        raise MeshPolicyError(
                            f"Shared curve {curve} has incompatible material mesh distributions "
                            f"{previous} and {requested}; choose matching progression/bump settings."
                        )
                    curve_distributions[curve] = requested

        applied = []
        for face, rectangle in rectangles.items():
            gmsh.model.mesh.setTransfiniteSurface(
                rectangle.surface,
                cornerTags=list(rectangle.corners),
            )
            settings, _ = settings_by_face[face]
            if settings.recombine:
                gmsh.model.mesh.setRecombine(2, rectangle.surface)
            applied.append(rectangle.surface)

        resolved_by_curve: dict[int, int] = {}
        for curve in parent:
            root = find(curve)
            resolved_by_curve[curve] = desired_nodes.get(root, 2)
        for curve, (distribution, coefficient) in curve_distributions.items():
            gmsh.model.mesh.setTransfiniteCurve(
                curve,
                resolved_by_curve[curve],
                distribution,
                coefficient,
            )
        self.transfinite_curve_nodes = resolved_by_curve
        self.transfinite_surfaces = set(applied)
        return applied
