"""scikit-fem adapter for existing shared-node, shared-DOF interfaces."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix, diags
from skfem import InteriorFacetBasis,FacetBasis
from skfem.element import ElementH1

from .interface import (
    InterfaceError, InterfaceKind, InterfaceMetric, InterfaceSide,
    MeshInterface, PolylineTrace, _identifiers, _readonly,
)

from .trace import (
    FieldTraces, FluxBalance, InterfaceQuadrature, TraceDiagnostics,
    _ordered_components, _trace_matrix,
    _straight_facet_reference,
)


class _StraightFacetMapping:
    """Use the existing exact edge chart during native facet initialization.

    Only the selected straight facets are bound to this adapter. Volume
    Jacobians, normals, measures and basis gradients remain native scikit-fem.
    This avoids a volume-Newton inverse on very thin mapped quad edges.
    """
    def __init__(self,mapping,mesh,element,facets):
        self._mapping=mapping;self._mesh=mesh;self._element=element;self._facets=facets

    def __getattr__(self,name):return getattr(self._mapping,name)

    def invF(self,x,tind=None,**kwargs):
        if tind is None or np.shape(x)[1]!=len(self._facets):
            raise InterfaceError('Straight facet inverse requires its bound facets and adjacent cells.')
        return _straight_facet_reference(self._mesh,self._element,self._facets,tind,x)


def straight_facet_basis(mesh,element,*,facets=None,**kwargs):
    """Native boundary integration with an exact chart on straight quad edges.

    Curved geometry and explicit user mappings retain the native constructor.
    This changes only inversion of known edge points, not quadrature, normals,
    gradients, material laws or weak forms.
    """
    if (mesh.dim()==2 and mesh.t.shape[0]==4 and mesh.elem().facet_dofs==0
            and 'mapping' not in kwargs):
        selected=mesh.boundary_facets() if facets is None else mesh.normalize_facets(facets)
        mapping=_StraightFacetMapping(mesh.mapping(),mesh,element,selected)
        return FacetBasis(mesh,element,facets=selected,mapping=mapping,**kwargs)
    return FacetBasis(mesh,element,facets=facets,**kwargs)


@dataclass(frozen=True)
class ConformingInterface(TraceDiagnostics):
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


def build_conforming_interface(basis, domain0: str, domain1: str, *,
                               interface_id: str | None = None, mesh_id: str = "mesh",
                               frame_id: str = "world", metric: InterfaceMetric | None = None,
                               intorder: int | None = None) -> ConformingInterface:
    """Bind two material subdomains of one shared mesh to scalar H1 traces.

    Facet selection uses exact adjacency. Geometrically coincident but
    independently numbered nodes are not conforming and must use the
    stationary nonconforming adapter. Scalar nodal H1 elements with edge modes are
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
    mapping=(_StraightFacetMapping(basis.mapping,mesh,elem,facets)
             if mesh.t.shape[0]==4 else basis.mapping)
    native_bases = tuple(InteriorFacetBasis(mesh, elem, mapping=mapping,
                                           facets=facets, dofs=basis.dofs,
                                           side=side, intorder=intorder)
                         for side in (0, 1))
    native_matrices = tuple(_trace_matrix(fbasis,straight_geometry=mesh.t.shape[0]==4)
                            for fbasis in native_bases)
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
