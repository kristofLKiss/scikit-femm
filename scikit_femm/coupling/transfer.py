"""Existing nodal/P0 volume-field transfer; sampling is not a mortar interface.

The optional nearest-element fallback is legacy volume sampling and is not
conservative by itself. TEAM36's explicit global power correction remains in
the benchmark coupler. No new interpolation algorithm is introduced here.
"""
from dataclasses import dataclass
from typing import Optional
import warnings
import numpy as np
from scipy.spatial import cKDTree
from skfem import Basis, ElementTriP0

def element_centers(mesh):
    """Return element centers with shape (dim, n_elements)."""
    return mesh.p[:, mesh.t].mean(axis=1)


def triangle_areas(mesh):
    """Return 2D triangle areas for MeshTri-like meshes."""
    p = mesh.p
    t = mesh.t

    x0 = p[0, t[0]]
    y0 = p[1, t[0]]
    x1 = p[0, t[1]]
    y1 = p[1, t[1]]
    x2 = p[0, t[2]]
    y2 = p[1, t[2]]

    return 0.5 * np.abs(
        (x1 - x0) * (y2 - y0)
        - (x2 - x0) * (y1 - y0)
    )


def element_measures(problem):
    """Return physical element measures.

    planar:
        area * depth

    axi:
        2*pi*r_center*area
    """
    area = triangle_areas(problem.skmesh)

    if problem.geomtype == "planar":
        return float(getattr(problem, "depth", 1.0)) * area

    if problem.geomtype == "axi":
        centers = element_centers(problem.skmesh)
        r = np.maximum(centers[0], 1.0e-12)
        return 2.0 * np.pi * r * area

    raise NotImplementedError(
        f"element_measures is not implemented for geomtype={problem.geomtype!r}."
    )


def subdomain_elements(problem, material_name: str):
    if material_name not in problem.skmesh.subdomains:
        raise KeyError(f"Subdomain {material_name!r} not found in mesh.")

    return np.asarray(problem.skmesh.subdomains[material_name], dtype=int)


@dataclass
class NodalFieldToSelectedElementCenters:
    """Interpolate a nodal field to selected destination element centers."""

    src_problem: object
    dst_problem: object
    dst_elements: Optional[np.ndarray] = None

    def __post_init__(self):
        centers = element_centers(self.dst_problem.skmesh)

        if self.dst_elements is not None:
            centers = centers[:, np.asarray(self.dst_elements, dtype=int)]

        basis_src = Basis(self.src_problem.skmesh, self.src_problem.elemtype)
        self.P = basis_src.probes(centers)

    def __call__(self, u_src):
        return np.asarray(self.P @ np.asarray(u_src).reshape(-1)).reshape(-1)


@dataclass
class ElementwiseP0ToElementCenters:
    """Interpolate elementwise P0 values to destination element centers.

    The preferred path uses scikit-fem's exact element finder through
    ``Basis(..., ElementTriP0()).probes(points)``.

    In coupled calculations the source mesh may contain only the physical
    groups written by gmsh/meshio.  If one or more destination element centers
    are numerically outside that source mesh, scikit-fem raises:

        ValueError: Point is outside of the mesh.

    For q_em -> q_heat this should not stop the run: both meshes describe the
    same billet, but small geometry/physical-group mismatches can occur after
    splitting the EM billet into a skin shell.  In that case this class falls
    back to nearest-source-element-center sampling.  The fallback can be
    restricted to selected source elements, e.g. billet_core + billet_shell,
    so it does not accidentally sample air or copper.
    """

    src_mesh: object
    dst_mesh: object
    dst_elements: Optional[np.ndarray] = None
    src_elements: Optional[np.ndarray] = None
    allow_nearest_fallback: bool = True

    def __post_init__(self):
        centers = element_centers(self.dst_mesh)

        if self.dst_elements is not None:
            centers = centers[:, np.asarray(self.dst_elements, dtype=int)]

        self.centers = centers
        self.P = None
        self.nearest_src_elements = None
        self.transfer_mode = "p0_probe"

        try:
            basis_src_p0 = Basis(self.src_mesh, ElementTriP0())
            self.P = basis_src_p0.probes(centers)
            return
        except ValueError as exc:
            if not self.allow_nearest_fallback:
                raise

            message = str(exc)
            if "outside of the mesh" not in message:
                raise

        src_centers = element_centers(self.src_mesh)

        if self.src_elements is None:
            candidate_elements = np.arange(self.src_mesh.t.shape[1], dtype=int)
        else:
            candidate_elements = np.asarray(self.src_elements, dtype=int)

        if candidate_elements.size == 0:
            raise ValueError("Nearest fallback requested, but src_elements is empty.")

        tree = cKDTree(src_centers[:, candidate_elements].T)
        _, nearest_local = tree.query(centers.T)

        self.nearest_src_elements = candidate_elements[np.asarray(nearest_local, dtype=int)]
        self.transfer_mode = "nearest_element_center"

        warnings.warn(
            "ElementwiseP0ToElementCenters: scikit-fem probes failed because "
            "at least one destination point was outside the source mesh. "
            "Using nonconservative nearest source element-center fallback. "
            "Check geometry overlap and apply an explicit power correction "
            "when using this legacy volume sampler for heat transfer.",
            RuntimeWarning,
            stacklevel=2,
        )

    def __call__(self, values_src_elem):
        values = np.asarray(values_src_elem).reshape(-1)

        if self.transfer_mode == "p0_probe":
            return np.asarray(self.P @ values).reshape(-1)

        return values[self.nearest_src_elements].reshape(-1)


def as_full_element_array(problem, material_name: str, values_local, *, fill=0.0):
    n_total = problem.skmesh.t.shape[1]
    elems = subdomain_elements(problem, material_name)
    values = np.asarray(values_local, dtype=float).reshape(-1)

    if values.size != elems.size:
        raise ValueError(
            f"Expected {elems.size} local values for {material_name!r}, "
            f"got {values.size}."
        )

    out = np.full(n_total, fill, dtype=float)
    out[elems] = values
    return out


def localize_element_array(problem, material_name: str, values, *, default=0.0):
    elems = subdomain_elements(problem, material_name)
    n_total = problem.skmesh.t.shape[1]
    n_local = elems.size

    if values is None:
        return np.full(n_local, default, dtype=float)

    if np.isscalar(values):
        return np.full(n_local, float(values), dtype=float)

    arr = np.asarray(values, dtype=float).reshape(-1)

    if arr.size == n_total:
        return arr[elems]

    if arr.size == n_local:
        return arr

    raise ValueError(
        f"Cannot localize array of length {arr.size}; expected {n_total} "
        f"total elements or {n_local} local elements."
    )
