"""Coincident stationary boundary traces with common intersection quadrature."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix
from skfem import ElementQuad1, ElementTriP1, FacetBasis
from skfem.quadrature import get_quadrature_line

from .interface import (
    InterfaceError, InterfaceKind, InterfaceMetric, InterfaceSide,
    MeshInterface, PolylineTrace, _identifiers, _readonly,
)
from .trace import (
    FieldTraces, InterfaceQuadrature, TraceDiagnostics,
    _ordered_components, _trace_matrix,
)


@dataclass(frozen=True)
class StationaryInterface(TraceDiagnostics):
    """Independent P1/Q1 traces at common physical integration points.

    This adapter supplies geometry and observations. Mortar variational
    coupling is implemented separately in ``coupling.mortar``.
    """

    interface: MeshInterface
    quadrature: InterfaceQuadrature
    trace_operators: tuple[csr_matrix, csr_matrix]
    bases: tuple
    breakpoints: np.ndarray
    geometric_tolerance: float
    _facet_bases: tuple[FacetBasis, FacetBasis]

    def evaluate(self, coefficients0, coefficients1):
        fields = []
        for coefficients, basis in zip((coefficients0, coefficients1), self.bases):
            coefficients = np.asarray(coefficients)
            if coefficients.shape != (basis.N,) or not np.all(np.isfinite(coefficients)):
                raise InterfaceError(f"Expected {basis.N} finite independent scalar coefficients.")
            fields.append(coefficients)
        values = tuple(_readonly((matrix @ field).reshape(self.quadrature.weights.shape))
                       for matrix, field in zip(self.trace_operators, fields))
        gradients = tuple(_readonly(fbasis.interpolate(field).grad)
                          for fbasis, field in zip(self._facet_bases, fields))
        return FieldTraces(values, gradients)


def _boundary_component(basis, boundary):
    mesh = basis.mesh
    if type(basis.elem) not in (ElementTriP1, ElementQuad1):
        raise InterfaceError("Stationary mortar traces currently support scalar P1 triangles or Q1 quads.")
    if mesh.dim() != 2 or mesh.facets.shape[0] != 2 or mesh.elem().facet_dofs != 0:
        raise InterfaceError("Stationary traces require straight-sided 2D mesh geometry.")
    try:
        facets = _identifiers(mesh.normalize_facets(boundary), "boundary facets")
    except (KeyError, ValueError, TypeError) as error:
        raise InterfaceError(f"Unknown or invalid interface boundary: {boundary!r}.") from error
    if (facets.ndim != 1 or not len(facets) or np.any(facets < 0)
            or np.any(facets >= mesh.nfacets) or len(np.unique(facets)) != len(facets)):
        raise InterfaceError("Interface boundary must contain unique valid mesh facets.")
    if np.any(mesh.f2t[1, facets] >= 0):
        raise InterfaceError("Independent interface sides must be boundary facets; use the conforming adapter for shared facets.")
    components = _ordered_components(mesh, facets)
    if len(components) != 1:
        raise InterfaceError("Select one connected interface component at a time.")
    return components[0]


def build_stationary_interface(basis0, boundary0, basis1, boundary1, *,
                               interface_id="stationary-contact",
                               mesh_ids=("mesh0", "mesh1"),
                               domain_ids=("domain0", "domain1"),
                               frame_id="world", metric=None, intorder=3):
    """Build a coincident polyline trace pair without snapping model geometry.

    Quadrature is subdivided at every arclength breakpoint from either mesh.
    Position agreement is allowed only a scale-dependent roundoff budget.
    A closed trace requires the same canonical starting vertex on both sides.
    """
    if basis0.mesh is basis1.mesh:
        raise InterfaceError("A shared mesh must use build_conforming_interface; mortar would duplicate existing DOFs.")
    if len(mesh_ids) != 2 or mesh_ids[0] == mesh_ids[1] or len(domain_ids) != 2:
        raise InterfaceError("Independent traces require two distinct mesh IDs and two domain IDs.")
    if isinstance(intorder, bool) or not isinstance(intorder, int) or intorder < 3:
        raise InterfaceError("Mortar quadrature intorder must be at least 3 for P1 products and radial measure.")
    components = [_boundary_component(basis, boundary)
                  for basis, boundary in ((basis0, boundary0), (basis1, boundary1))]
    first, second = components
    if first.closed != second.closed:
        raise InterfaceError("Stationary sides must both be open or both be closed traces.")
    lengths = [component.parameter_bounds[1] for component in components]
    scale = max(*lengths, *(float(np.max(np.abs(component.coordinates))) for component in components))
    tolerance = 128 * np.finfo(float).eps * scale
    if any(np.min(np.diff(component.arclength)) <= tolerance for component in components):
        raise InterfaceError("Trace edges are unresolved at the coordinate roundoff scale.")
    if abs(lengths[0] - lengths[1]) > tolerance:
        raise InterfaceError("Stationary traces are not coincident: their lengths differ beyond roundoff.")
    if not first.closed:
        same = np.linalg.norm(first.coordinates[:, 0] - second.coordinates[:, 0])
        reversed_distance = np.linalg.norm(first.coordinates[:, 0] - second.coordinates[:, -1])
        if reversed_distance < same:
            second = PolylineTrace(second.coordinates[:, ::-1], second.node_ids[::-1],
                                   second.facet_ids[::-1], -second.orientation[::-1], False)
            components[1] = second
    if np.linalg.norm(first.coordinates[:, 0] - second.coordinates[:, 0]) > tolerance:
        raise InterfaceError("Stationary traces need coincident endpoints or a common closed-chart starting vertex.")

    candidates = np.sort(np.r_[first.arclength, second.arclength])
    breaks = [0.0]
    for value in candidates[1:]:
        if value - breaks[-1] > tolerance:
            breaks.append(float(value))
    breaks[-1] = lengths[0]
    breaks = np.asarray(breaks)
    if len(breaks) < 2 or np.any(np.diff(breaks) <= tolerance):
        raise InterfaceError("Trace contains intervals unresolved at the coordinate roundoff scale.")
    for component in components:
        other_points = component.position(np.clip(breaks, 0.0, component.parameter_bounds[1]))
        if np.max(np.linalg.norm(other_points - first.position(breaks), axis=0)) > tolerance:
            raise InterfaceError("Stationary traces are not geometrically coincident; repair the CAD or use a different geometric adapter.")

    reference_points, reference_weights = get_quadrature_line(intorder)
    segment_lengths = np.diff(breaks)
    parameters = breaks[:-1, None] + segment_lengths[:, None] * reference_points[0]
    midpoints = 0.5 * (breaks[:-1] + breaks[1:])
    facet_bases, sides = [], []
    for index, (basis, component) in enumerate(zip((basis0, basis1), components)):
        segment = np.searchsorted(component.arclength, midpoints, side="right") - 1
        segment = np.minimum(segment, len(component.facet_ids) - 1)
        local_lengths = np.diff(component.arclength)[segment]
        local = (parameters - component.arclength[segment, None]) / local_lengths[:, None]
        local = np.where(component.orientation[segment, None] > 0, local, 1.0 - local)
        weights = reference_weights * (segment_lengths / local_lengths)[:, None]
        facet_bases.append(FacetBasis(basis.mesh, basis.elem, mapping=basis.mapping,
                                     facets=component.facet_ids[segment], dofs=basis.dofs,
                                     quadrature=(local[None, :, :], weights), disable_doflocs=True))
        facets = component.facet_ids
        sides.append(InterfaceSide(f"{mesh_ids[index]}/{domain_ids[index]}", domain_ids[index],
                                   mesh_ids[index], frame_id, facets, basis.mesh.f2t[0, facets],
                                   np.unique(component.node_ids), basis.get_dofs(facets=facets).all(),
                                   (component,), type(basis.elem).__name__, 1))

    points = [np.asarray(fbasis.global_coordinates()) for fbasis in facet_bases]
    if np.max(np.linalg.norm(points[0] - points[1], axis=0)) > tolerance:
        raise InterfaceError("Side quadrature positions are not coincident within geometric roundoff.")
    normals = tuple(np.asarray(fbasis.normals) for fbasis in facet_bases)
    minimum_edge = min(float(np.min(np.diff(component.arclength))) for component in components)
    normal_tolerance = 256 * np.finfo(float).eps * max(1.0, scale / minimum_edge)
    if normal_tolerance >= 1.0:
        raise InterfaceError("Trace normals are unresolved at this coordinate scale.")
    if np.max(np.linalg.norm(normals[0] + normals[1], axis=0)) > normal_tolerance:
        raise InterfaceError("Stationary interface normals must point in opposite directions; domains may overlap.")
    line_weights = reference_weights * segment_lengths[:, None]
    descriptor = MeshInterface(interface_id, InterfaceKind.STATIONARY_NONCONFORMING,
                               tuple(sides), metric or InterfaceMetric())
    physical_weights = line_weights * descriptor.metric.factor(points[0])
    if np.sum(physical_weights) <= 0.0:
        raise InterfaceError("Mortar coupling requires a positive-measure interface, not the axis itself.")
    quadrature = InterfaceQuadrature(points[0], line_weights, physical_weights, normals,
                                     first.tangent(parameters), parameters,
                                     np.zeros(len(segment_lengths), dtype=int))
    return StationaryInterface(descriptor, quadrature, tuple(_trace_matrix(fbasis) for fbasis in facet_bases),
                                (basis0, basis1), _readonly(breaks), tolerance, tuple(facet_bases))
