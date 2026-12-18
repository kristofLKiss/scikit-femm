"""Internal CAD subdivisions requested by a single material mesh policy."""

from collections import defaultdict
from copy import copy
from math import isclose

import gmsh

from ..materials.mesh_policy import MeshPolicyError, resolve_mesh_policy


def prepare_policy_regions(problem):
    """Expand rectangular policy layouts without creating physical materials.

    Called before OCC fragmentation. User geometry and material dictionaries
    retain one physical region; auxiliary cuts and labels are backend details.
    """
    if getattr(problem, "_policy_regions_prepared", False):
        return
    gmsh.model.occ.synchronize()
    points = {}
    for _, tag in gmsh.model.getEntities(0):
        value = gmsh.model.getValue(0, tag, [])
        points[tuple(round(float(v), 12) for v in value[:2])] = tag

    def point_tag(x, y):
        key = (round(x * problem.unit, 12), round(y * problem.unit, 12))
        if key not in points:
            points[key] = gmsh.model.occ.addPoint(x * problem.unit, y * problem.unit, 0)
        return points[key]

    for name, material in problem.materials.items():
        regions = resolve_mesh_policy(material).regions
        if not regions:
            continue
        labels = [label for label in problem.blocklabels.values() if label.blockname == name]
        if not labels:
            continue
        x0 = min(r.bounds[0] for r in regions)
        y0 = min(r.bounds[1] for r in regions)
        x1 = max(r.bounds[2] for r in regions)
        y1 = max(r.bounds[3] for r in regions)
        area = (x1 - x0) * (y1 - y0)
        covered = sum((r.bounds[2] - r.bounds[0]) * (r.bounds[3] - r.bounds[1]) for r in regions)
        overlap = any(
            min(a.bounds[2], b.bounds[2]) > max(a.bounds[0], b.bounds[0])
            and min(a.bounds[3], b.bounds[3]) > max(a.bounds[1], b.bounds[1])
            for i, a in enumerate(regions) for b in regions[i + 1:]
        )
        if overlap or not isclose(area, covered, rel_tol=1e-10, abs_tol=area * 1e-12):
            raise MeshPolicyError("Policy seed regions must tile one rectangle without overlaps or gaps.")
        if any(not (x0 <= label.x / problem.unit <= x1
                    and y0 <= label.y / problem.unit <= y1) for label in labels):
            raise MeshPolicyError("Material labels must lie inside their policy seed layout.")

        # Merge collinear region edges, avoiding duplicate internal curves.
        cuts = defaultdict(set)
        for region in regions:
            a, b, c, d = region.bounds
            for x in (a, c):
                if x0 < x < x1:
                    cuts[(0, x)].add((b, d))
            for y in (b, d):
                if y0 < y < y1:
                    cuts[(1, y)].add((a, c))
        for (axis, coordinate), intervals in sorted(cuts.items()):
            merged = []
            for start, end in sorted(intervals):
                if merged and start <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], end)
                else:
                    merged.append([start, end])
            for start, end in merged:
                p = (coordinate, start) if axis == 0 else (start, coordinate)
                q = (coordinate, end) if axis == 0 else (end, coordinate)
                gmsh.model.occ.addLine(point_tag(*p), point_tag(*q))

        # Keep the caller's label properties, but use an interior label per
        # seed face. All face labels refer to the SAME material/physical group.
        for label in labels:
            del problem.blocklabels[label.id]
        for i, region in enumerate(regions):
            label = copy(labels[0])
            a, b, c, d = region.bounds
            label.id = f"mesh-policy:{name}:{i}"
            label.x, label.y = ((a + c) * problem.unit / 2, (b + d) * problem.unit / 2)
            label.onface = None
            problem.blocklabels[label.id] = label
    gmsh.model.occ.synchronize()
    problem._policy_regions_prepared = True
