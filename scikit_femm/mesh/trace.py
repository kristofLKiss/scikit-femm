"""Shared trace topology, quadrature and scalar interface diagnostics."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix

from .interface import InterfaceError, PolylineTrace, _readonly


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


def _straight_facet_reference(mesh,element,facets,cells,points):
    """Exact reference edge chart from shared straight-edge vertex identity."""
    nodes=mesh.facets[:,facets]
    first,second=mesh.p[:,nodes[0]],mesh.p[:,nodes[1]]
    direction=second-first
    parameter=np.sum((points-first[:,:,None])*direction[:,:,None],axis=0)/np.sum(direction**2,axis=0)[:,None]
    corners=mesh.t[:,cells]
    local0=np.argmax(corners==nodes[0][None,:],axis=0)
    local1=np.argmax(corners==nodes[1][None,:],axis=0)
    r0=element.refdom.p[:,local0];r1=element.refdom.p[:,local1]
    return r0[:,:,None]+(r1-r0)[:,:,None]*parameter[None,:,:]


def _trace_matrix(fbasis,*,straight_geometry=False):
    nf, nq = fbasis.dx.shape
    reference=None
    if straight_geometry:
        # A straight edge has an exact affine reference chart. Avoid a quad
        # volume inverse-map Newton tolerance leaking tiny interior modes onto
        # a shared edge, especially for highly stretched physical cells.
        reference=_straight_facet_reference(fbasis.mesh,fbasis.elem,fbasis.find,fbasis.tind,
                                            np.asarray(fbasis.global_coordinates()))
    rows = np.arange(nf * nq)
    all_rows, all_columns, all_values = [], [], []
    for local, entry in enumerate(fbasis.basis):
        values = np.asarray(entry[0]) if reference is None else fbasis.elem.lbasis(reference,local)[0]
        if values.shape != (nf, nq):
            raise InterfaceError("Interface traces currently require a scalar H1 element.")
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


class TraceDiagnostics:
    """Integration and caller-supplied flux checks on interface quadrature."""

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
