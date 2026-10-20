"""scikit-fem adapter for existing shared-node, shared-DOF interfaces."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, diags
from skfem import InteriorFacetBasis
from skfem.element import ElementH1

from .interface import (
    InterfaceError, InterfaceKind, InterfaceMetric, InterfaceSide,
    MeshInterface, PolylineTrace, _identifiers, _readonly,
)


def _ordered_components(mesh, facets):
    """Walk true shared mesh edges; no coordinate matching or Gmsh tag use."""
    adjacency = {}
    for facet in facets:
        for node in mesh.facets[:, facet]:
            adjacency.setdefault(int(node), []).append(int(facet))
    if any(len(edges) > 2 for edges in adjacency.values()):
        raise InterfaceError("Branched interface topology: split the domain pair into simple traces.")

    def node_key(node):
        return (*mesh.p[:, node], node)

    remaining = set(map(int, facets))
    components = []
    while remaining:
        seed = min(remaining)
        component_edges, component_nodes, pending = set(), set(), [seed]
        while pending:
            edge = pending.pop()
            if edge in component_edges:
                continue
            component_edges.add(edge)
            for node in mesh.facets[:, edge]:
                node = int(node)
                component_nodes.add(node)
                pending.extend(adjacent for adjacent in adjacency[node]
                               if adjacent not in component_edges)
        endpoints = [node for node in component_nodes if len(adjacency[node]) == 1]
        if len(endpoints) not in (0, 2):
            raise InterfaceError("Interface component must be an open chain or a closed loop.")
        closed = not endpoints
        start = min(endpoints or component_nodes, key=node_key)
        chain, ordered, used = [start], [], set()
        while len(used) < len(component_edges):
            current = chain[-1]
            candidates = [edge for edge in adjacency[current] if edge not in used]
            if not candidates:
                raise InterfaceError("Disconnected edge found while ordering an interface component.")

            def other_node(edge):
                a, b = map(int, mesh.facets[:, edge])
                return b if a == current else a

            edge = min(candidates, key=lambda edge: node_key(other_node(edge)))
            chain.append(other_node(edge))
            ordered.append(edge)
            used.add(edge)
        if closed:
            points = mesh.p[:, chain]
            area2 = np.sum(points[0, :-1] * points[1, 1:]
                           - points[1, :-1] * points[0, 1:])
            if area2 < 0.0:
                chain = chain[::-1]
                ordered = ordered[::-1]
        directions = [1 if mesh.facets[0, edge] == chain[i] else -1
                      for i, edge in enumerate(ordered)]
        components.append(PolylineTrace(mesh.p[:, chain], chain, ordered, directions, closed))
        remaining.difference_update(component_edges)
    return tuple(sorted(components, key=lambda component: node_key(int(component.node_ids[0]))))


def _trace_matrix(fbasis):
    nf, nq = fbasis.dx.shape
    rows = np.arange(nf * nq)
    all_rows, all_columns, all_values = [], [], []
    for local, entry in enumerate(fbasis.basis):
        values = np.asarray(entry[0])
        if values.shape != (nf, nq):
            raise InterfaceError("Conforming interfaces currently require a scalar H1 element.")
        all_rows.append(rows)
        all_columns.append(np.repeat(fbasis.element_dofs[local], nq))
        all_values.append(values.reshape(-1))
    matrix = coo_matrix((np.concatenate(all_values),
                         (np.concatenate(all_rows), np.concatenate(all_columns))),
                        shape=(nf * nq, fbasis.N)).tocsr()
    matrix.eliminate_zeros()
    return matrix


@dataclass(frozen=True)
class InterfaceQuadrature:
    """Common physical points with separate line and physical measure weights.

    Scalar arrays use (n_facets, n_quadrature_points). Coordinate, tangent and
    normal arrays prepend the spatial dimension. Parameters reset for each
    geometric component; no quadrature-point permutation is required.
    """

    points: np.ndarray
    line_weights: np.ndarray
    weights: np.ndarray
    normals: tuple[np.ndarray, np.ndarray]
    tangents: np.ndarray
    parameters: np.ndarray
    component_ids: np.ndarray

    def __post_init__(self):
        for name in ("points", "line_weights", "weights", "tangents", "parameters", "component_ids"):
            object.__setattr__(self, name, _readonly(getattr(self, name)))
        object.__setattr__(self, "normals", tuple(_readonly(normal) for normal in self.normals))


@dataclass(frozen=True)
class FieldTraces:
    values: tuple[np.ndarray, np.ndarray]
    gradients: tuple[np.ndarray, np.ndarray]

    @property
    def jump(self):
        return self.values[0] - self.values[1]


@dataclass(frozen=True)
class FluxBalance:
    side_integrals: tuple[complex | float, complex | float]
    total: complex | float
    jump_l2: float


@dataclass(frozen=True)
class ConformingInterface:
    """Observation adapter; it never changes a matrix, load vector or DOF set.

    ``trace_operators`` evaluate existing DOFs and are not coupling blocks.
    ``evaluate`` takes one shared global coefficient vector, including its
    prescribed Dirichlet entries. Flux diagnostics accept outward normal
    scalar fluxes supplied by the caller's own physical formulation.
    """

    interface: MeshInterface
    quadrature: InterfaceQuadrature
    trace_operators: tuple[csr_matrix, csr_matrix]
    global_dof_count: int
    _native_bases: tuple[InteriorFacetBasis, InteriorFacetBasis]
    _left_is_native0: np.ndarray

    def evaluate(self, coefficients):
        coefficients = np.asarray(coefficients)
        if coefficients.shape != (self.global_dof_count,) or not np.all(np.isfinite(coefficients)):
            raise InterfaceError(f"Expected {self.global_dof_count} finite global scalar coefficients.")
        shape = self.quadrature.weights.shape
        values = tuple(_readonly((matrix @ coefficients).reshape(shape))
                       for matrix in self.trace_operators)
        native = [basis.interpolate(coefficients).grad for basis in self._native_bases]
        mask = self._left_is_native0[None, :, None]
        gradients = (_readonly(np.where(mask, native[0], native[1])),
                     _readonly(np.where(mask, native[1], native[0])))
        return FieldTraces(values, gradients)

    def _scalar_values(self, values):
        values = np.asarray(values)
        if values.ndim == 0:
            values = np.broadcast_to(values, self.quadrature.weights.shape)
        if values.shape != self.quadrature.weights.shape or not np.all(np.isfinite(values)):
            raise InterfaceError("Expected finite scalar values at the interface quadrature points.")
        return values

    def integrate(self, values):
        return np.sum(self.quadrature.weights * self._scalar_values(values)).item()

    def l2_norm(self, values):
        values = self._scalar_values(values)
        return float(np.sqrt(np.sum(self.quadrature.weights * np.abs(values) ** 2)))

    def flux_balance(self, outward_flux0, outward_flux1):
        first, second = map(self._scalar_values, (outward_flux0, outward_flux1))
        return FluxBalance((self.integrate(first), self.integrate(second)),
                           self.integrate(first + second), self.l2_norm(first + second))


def build_conforming_interface(basis, domain0: str, domain1: str, *,
                               interface_id: str | None = None, mesh_id: str = "mesh",
                               frame_id: str = "world", metric: InterfaceMetric | None = None,
                               intorder: int | None = None) -> ConformingInterface:
    """Bind two material subdomains of one shared mesh to scalar H1 traces.

    Facet selection uses exact adjacency. Geometrically coincident but
    independently numbered nodes are not conforming and must use a future
    nonconforming adapter. Scalar nodal H1 elements with edge modes are
    supported on straight-sided 2D triangle/quad mesh geometry.
    """
    mesh, elem = basis.mesh, basis.elem
    if mesh.dim() != 2 or mesh.facets.shape[0] != 2 or mesh.elem().facet_dofs != 0:
        raise InterfaceError("Use straight-sided 2D triangle/quad geometry; curved traces need a parametric adapter.")
    if not isinstance(elem, ElementH1) or elem.nodal_dofs != 1:
        raise InterfaceError("Conforming interface evaluation requires continuous scalar nodal H1 DOFs.")
    if domain0 == domain1:
        raise InterfaceError("Choose two distinct material subdomains.")
    subdomains = mesh.subdomains or {}
    missing = {domain0, domain1}.difference(subdomains)
    if missing:
        raise InterfaceError(f"Unknown interface material subdomains: {sorted(missing)}.")
    cells = [_identifiers(subdomains[name], f"subdomain '{name}'") for name in (domain0, domain1)]
    if any(group.ndim != 1 or np.any(group < 0) or np.any(group >= mesh.nelements) for group in cells):
        raise InterfaceError("Material subdomains contain invalid element identifiers.")
    if np.intersect1d(*cells).size:
        raise InterfaceError("Interface material subdomains must not overlap.")
    membership = [np.isin(np.arange(mesh.nelements), group) for group in cells]
    interior = np.flatnonzero(mesh.f2t[1] >= 0)
    native0, native1 = mesh.f2t[:, interior]
    selected = ((membership[0][native0] & membership[1][native1])
                | (membership[1][native0] & membership[0][native1]))
    facets = interior[selected]
    if len(facets) == 0:
        raise InterfaceError("Domains have no shared interior mesh facets; independent meshes need nonconforming coupling.")

    components = _ordered_components(mesh, facets)
    facets = np.concatenate([component.facet_ids for component in components])
    left_is_native0 = membership[0][mesh.f2t[0, facets]]
    elements0 = np.where(left_is_native0, mesh.f2t[0, facets], mesh.f2t[1, facets])
    elements1 = np.where(left_is_native0, mesh.f2t[1, facets], mesh.f2t[0, facets])
    node_ids = np.unique(mesh.facets[:, facets])
    dof_ids = basis.get_dofs(facets=facets).all()
    trace_degree = int(elem.facet_dofs + 1)
    sides = tuple(InterfaceSide(f"{mesh_id}/{domain}", domain, mesh_id, frame_id,
                                facets, elements, node_ids, dof_ids, components,
                                type(elem).__name__, trace_degree)
                  for domain, elements in ((domain0, elements0), (domain1, elements1)))
    descriptor = MeshInterface(interface_id or f"{domain0}:{domain1}", InterfaceKind.CONFORMING,
                               sides, metric or InterfaceMetric())
    if intorder is None:
        intorder = 2 * trace_degree + 1  # products of p-traces and one radial factor
    if isinstance(intorder, bool) or not isinstance(intorder, int) or intorder < 1:
        raise InterfaceError("Interface quadrature intorder must be a positive integer.")
    native_bases = tuple(InteriorFacetBasis(mesh, elem, mapping=basis.mapping,
                                           facets=facets, dofs=basis.dofs,
                                           side=side, intorder=intorder)
                         for side in (0, 1))
    native_matrices = tuple(_trace_matrix(fbasis) for fbasis in native_bases)
    nf, nq = native_bases[0].dx.shape
    select0 = diags(np.repeat(left_is_native0.astype(float), nq), format="csr")
    select1 = diags(np.repeat((~left_is_native0).astype(float), nq), format="csr")
    trace_matrices = (select0 @ native_matrices[0] + select1 @ native_matrices[1],
                      select1 @ native_matrices[0] + select0 @ native_matrices[1])
    difference = trace_matrices[0] - trace_matrices[1]
    tolerance = 128 * np.finfo(float).eps
    if difference.nnz and np.max(np.abs(difference.data)) > tolerance:
        raise InterfaceError("The selected FE space does not have a shared continuous trace on these facets.")

    points = np.asarray(native_bases[0].global_coordinates())
    normals0 = np.asarray(native_bases[0].normals) * np.where(left_is_native0, 1, -1)[None, :, None]
    tangents = np.empty_like(points)
    parameters = np.empty((nf, nq))
    component_ids = np.empty(nf, dtype=int)
    offset = 0
    for index, component in enumerate(components):
        count = len(component.facet_ids)
        lengths = np.diff(component.arclength)
        directions = np.diff(component.coordinates, axis=1) / lengths
        tangents[:, offset:offset + count] = directions[:, :, None]
        parameters[offset:offset + count] = (
            component.arclength[:-1, None]
            + np.sum((points[:, offset:offset + count] - component.coordinates[:, :-1, None])
                     * directions[:, :, None], axis=0))
        component_ids[offset:offset + count] = index
        offset += count
    line_weights = native_bases[0].dx
    quadrature = InterfaceQuadrature(points, line_weights,
                                     line_weights * descriptor.metric.factor(points),
                                     (normals0, -normals0), tangents, parameters, component_ids)
    return ConformingInterface(descriptor, quadrature, trace_matrices, basis.N,
                                native_bases, _readonly(left_is_native0))
