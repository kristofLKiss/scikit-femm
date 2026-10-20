from __future__ import annotations
from pathlib import Path
from dataclasses import dataclass, field
from typing import Any, Optional, Sequence
import numpy as np
from scipy.sparse import csr_matrix
from skfem import Basis, FacetBasis, BilinearForm, LinearForm, InteriorFacetBasis
from skfem.helpers import grad
from Project.src.general import AnalysisDomain

MU0 = 4.0 * np.pi * 1e-7


# ---------------------------------------------------------------------------
# Utility helpers
# ---------------------------------------------------------------------------

def _as_1d_array(u):
    return np.asarray(u).reshape(-1)


def _make_probe_fbasis(problem, facets, *, interior: bool = False):
    """
    Create the facet basis used by boundary/probe postprocessors.

    Parameters
    ----------
    problem:
        FE problem object with skmesh and elemtype.
    facets:
        Boundary/probe facet name, facet index array, or oriented facet object.
    interior:
        False -> exterior boundary FacetBasis
        True  -> interior/interface InteriorFacetBasis

    Notes
    -----
    For force and torque calculations the sign depends on the orientation of
    the normal. If the contour is internal, pass an oriented facet set when the
    default orientation is not the intended one.
    """
    if interior:
        return InteriorFacetBasis(problem.skmesh, problem.elemtype, facets=facets)

    return FacetBasis(problem.skmesh, problem.elemtype, facets=facets)


def _quadratic_value(Q, u, *, mode="real", factor=1.0):
    """
    Compute factor * u^H Q u.

    For real static problems:
        factor = 1.0

    For stored magnetic energy:
        factor = 0.5

    For time-harmonic average of quadratic peak phasors:
        factor = 0.5
    """
    u = _as_1d_array(u)
    value = factor * np.vdot(u, Q @ u)

    if mode == "real":
        return float(np.real(value))
    if mode == "imag":
        return float(np.imag(value))
    if mode == "abs":
        return float(np.abs(value))
    if mode == "complex":
        return value

    raise ValueError("mode must be 'real', 'imag', 'abs', or 'complex'.")


def _linear_value(c, u):
    """
    Compute c^T u, not c^H u.

    This is the natural finite-element linear functional evaluation.
    """
    u = _as_1d_array(u)
    return c @ u


def _zero_matrix(problem, dtype=float):
    n = Basis(problem.skmesh, problem.elemtype).N
    return csr_matrix((n, n), dtype=dtype)


def _triangle_areas(mesh):
    """
    Element areas for MeshTri-like meshes.
    """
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


def _element_centers(mesh):
    p = mesh.p
    t = mesh.t
    x = np.mean(p[0, t], axis=0)
    y = np.mean(p[1, t], axis=0)
    return x, y


def _element_measures(problem):
    """
    Returns element measure.

    planar:
        area * depth

    axi:
        2*pi*r*area
    """
    area = _triangle_areas(problem.skmesh)

    if problem.geomtype == "planar":
        return float(getattr(problem, "depth", 1.0)) * area

    if problem.geomtype == "axi":
        r, _ = _element_centers(problem.skmesh)
        return 2.0 * np.pi * np.maximum(r, 1e-12) * area

    raise NotImplementedError(
        f"Element measures are not implemented for geomtype='{problem.geomtype}'."
    )


def _bh_energy_density(B, b, h):
    """
    Magnetic energy density from a BH curve:

        w(B) = int_0^B H(beta) d beta

    Uses piecewise-linear interpolation of H(B).
    """
    B = np.asarray(B, dtype=float)
    Babs = np.abs(B)

    b = np.asarray(b, dtype=float)
    h = np.asarray(h, dtype=float)

    if b.ndim != 1 or h.ndim != 1:
        raise ValueError("BH arrays must be one-dimensional.")

    if len(b) != len(h):
        raise ValueError("BH arrays must have the same length.")

    if len(b) < 2:
        raise ValueError("BH curve must have at least two points.")

    order = np.argsort(b)
    b = b[order]
    h = h[order]

    if np.any(np.diff(b) <= 0.0):
        raise ValueError("BH b values must be strictly increasing.")

    if b[0] > 0.0:
        b = np.r_[0.0, b]
        h = np.r_[0.0, h]

    cumulative = np.zeros_like(b)
    db = np.diff(b)
    cumulative[1:] = np.cumsum(0.5 * (h[:-1] + h[1:]) * db)

    W = np.interp(
        np.minimum(Babs, b[-1]),
        b,
        cumulative,
    )

    high = Babs > b[-1]
    if np.any(high):
        slope = (h[-1] - h[-2]) / (b[-1] - b[-2])
        dB = Babs[high] - b[-1]
        W[high] = (
            cumulative[-1]
            + h[-1] * dB
            + 0.5 * slope * dB**2
        )

    return W


# ---------------------------------------------------------------------------
# Linear forms
# ---------------------------------------------------------------------------

@LinearForm
def _planar_boundary_normal_flux(v, w):
    """
    c^T u = int_Gamma B.n ds

    For planar Az:
        Bx = dA/dy
        By = -dA/dx
    """
    gv = grad(v)
    Bx_v = gv[1]
    By_v = -gv[0]

    return w.depth * (Bx_v * w.n[0] + By_v * w.n[1])


@LinearForm
def _axisym_boundary_normal_flux(v, w):

    r = w.x[0] + 1e-10
    gv = grad(v)

    Bz_v = gv[0] + v / r
    Br_v = -gv[1]

    return 2.0 * np.pi * r * (Br_v * w.n[0] + Bz_v * w.n[1])


@LinearForm
def _planar_A_integral(v, w):
    return w.depth * v


@LinearForm
def _axisym_A_integral(v, w):
    r = w.x[0] + 1e-12
    return 2.0 * np.pi * r * v


# ---------------------------------------------------------------------------
# Maxwell stress tensor quadratic forms, planar only
# ---------------------------------------------------------------------------

@BilinearForm
def _planar_maxwell_fx(u, v, w):
    """
    Qx such that:

        Fx = u^T Qx u

    Maxwell stress in air:

        f = (1/mu0) * ((B.n) B - 0.5 * |B|^2 n)
    """
    gu = grad(u)
    gv = grad(v)

    Bx_u = gu[1]
    By_u = -gu[0]

    Bx_v = gv[1]
    By_v = -gv[0]

    nx = w.n[0]
    ny = w.n[1]

    fx = (
        0.5 * nx * Bx_u * Bx_v
        + 0.5 * ny * (Bx_u * By_v + By_u * Bx_v)
        - 0.5 * nx * By_u * By_v
    )

    return w.depth * fx / w.mu0


@BilinearForm
def _planar_maxwell_fy(u, v, w):
    gu = grad(u)
    gv = grad(v)

    Bx_u = gu[1]
    By_u = -gu[0]

    Bx_v = gv[1]
    By_v = -gv[0]

    nx = w.n[0]
    ny = w.n[1]

    fy = (
        0.5 * nx * (Bx_u * By_v + By_u * Bx_v)
        - 0.5 * ny * Bx_u * Bx_v
        + 0.5 * ny * By_u * By_v
    )

    return w.depth * fy / w.mu0


@BilinearForm
def _planar_maxwell_torque_z(u, v, w):
    """
    Tz = int_Gamma (x-cx)*fy - (y-cy)*fx ds
    """
    gu = grad(u)
    gv = grad(v)

    Bx_u = gu[1]
    By_u = -gu[0]

    Bx_v = gv[1]
    By_v = -gv[0]

    nx = w.n[0]
    ny = w.n[1]

    fx = (
        0.5 * nx * Bx_u * Bx_v
        + 0.5 * ny * (Bx_u * By_v + By_u * Bx_v)
        - 0.5 * nx * By_u * By_v
    ) / w.mu0

    fy = (
        0.5 * nx * (Bx_u * By_v + By_u * Bx_v)
        - 0.5 * ny * Bx_u * Bx_v
        + 0.5 * ny * By_u * By_v
    ) / w.mu0

    x = w.x[0] - w.cx
    y = w.x[1] - w.cy

    return w.depth * (x * fy - y * fx)


# ---------------------------------------------------------------------------
# Mass forms for losses
# ---------------------------------------------------------------------------

@BilinearForm
def _mass_planar_for_loss(u, v, w):
    return w.depth * w.sigma * u * v


@BilinearForm
def _mass_axisym_for_loss(u, v, w):
    r = w.x[0] + 1e-12
    return 2.0 * np.pi * r * w.sigma * u * v


def _normalize_probe_points(points, dim: int):
    """
    Normalize point input to shape (dim, n_points).

    Accepted:
        (dim, n_points)
        (n_points, dim)
        (dim,)
    """
    pts = np.asarray(points, dtype=float)

    if pts.ndim == 1:
        if pts.size != dim:
            raise ValueError(
                f"1D point input must have length {dim}; got {pts.size}."
            )
        pts = pts.reshape(dim, 1)

    elif pts.ndim == 2:
        if pts.shape[0] == dim:
            pass
        elif pts.shape[1] == dim:
            pts = pts.T
        else:
            raise ValueError(
                f"points must have shape ({dim}, n_points) or "
                f"(n_points, {dim}); got {pts.shape}."
            )

    else:
        raise ValueError("points must be a 1D or 2D array.")

    return pts


# ---------------------------------------------------------------------------
# Base classes
# ---------------------------------------------------------------------------

@dataclass
class Postprocessor:
    name: str
    prepared: bool = field(default=False, init=False)

    def prepare(self, problem):
        raise NotImplementedError

    def evaluate(self, u, problem=None):
        raise NotImplementedError


@dataclass
class LinearPostprocessor(Postprocessor):
    """
    y = c^T u
    """
    vector: Any = field(default=None, init=False)

    def evaluate(self, u, problem=None):
        if self.vector is None:
            raise RuntimeError(f"Postprocessor '{self.name}' is not prepared.")

        return _linear_value(self.vector, u)

@dataclass
class PointValuePostprocessor(Postprocessor):
    """
    Point evaluation of the scalar FE solution.

    For magnetic problems this evaluates:
        planar: Az(x, y)
        axi:    Aphi(r, z)

    Result:
        values = P @ u
    """
    points: Any = None
    probe_matrix: Any = field(default=None, init=False)
    points_array: Any = field(default=None, init=False)

    def prepare(self, problem):
        basis = Basis(problem.skmesh, problem.elemtype)

        pts = np.asarray(self.points, dtype=float)
        dim = problem.skmesh.p.shape[0]

        if pts.ndim != 2:
            raise ValueError(
                "points must be a 2D array with shape (dim, n_points) "
                "or (n_points, dim)."
            )

        if pts.shape[0] != dim and pts.shape[1] == dim:
            pts = pts.T

        if pts.shape[0] != dim:
            raise ValueError(
                f"points has incompatible shape {pts.shape}; expected first "
                f"dimension {dim}."
            )

        self.points_array = pts
        self.probe_matrix = basis.probes(pts)
        self.prepared = True
        return self

    def evaluate(self, u, problem=None):
        if self.probe_matrix is None:
            raise RuntimeError(f"Postprocessor '{self.name}' is not prepared.")

        u = _as_1d_array(u)
        return np.asarray(self.probe_matrix @ u)



@dataclass
class PointFluxDensityPostprocessor(Postprocessor):
    """
    Point evaluation of magnetic flux density.
    """
    points: Any = None
    fd_step: Optional[float] = None
    real_output: bool = False
    include_A: bool = True

    points_array: Any = field(default=None, init=False)
    P: Any = field(default=None, init=False)
    D0: Any = field(default=None, init=False)
    D1: Any = field(default=None, init=False)

    def prepare(self, problem):
        basis = Basis(problem.skmesh, problem.elemtype)

        dim = problem.skmesh.p.shape[0]
        if dim != 2:
            raise NotImplementedError(
                "PointFluxDensityPostprocessor currently supports 2D meshes only."
            )

        pts = _normalize_probe_points(self.points, dim=dim)

        if self.fd_step is None:
            bbox_min = np.min(problem.skmesh.p, axis=1)
            bbox_max = np.max(problem.skmesh.p, axis=1)
            span = float(np.max(bbox_max - bbox_min))
            h = 1e-6 * max(span, 1.0)
        else:
            h = float(self.fd_step)

        if h <= 0.0:
            raise ValueError("fd_step must be positive.")

        e0 = np.zeros_like(pts)
        e1 = np.zeros_like(pts)

        e0[0, :] = h
        e1[1, :] = h

        self.points_array = pts

        try:
            self.P = basis.probes(pts)
            self.D0 = (basis.probes(pts + e0) - basis.probes(pts - e0)) / (2.0 * h)
            self.D1 = (basis.probes(pts + e1) - basis.probes(pts - e1)) / (2.0 * h)
        except Exception as exc:
            raise RuntimeError(
                "Could not build point B probes. Check that all probe points and "
                "their finite-difference offsets are inside the mesh. If a point is "
                "near a boundary, reduce fd_step or move the point slightly inward."
            ) from exc

        self.prepared = True
        return self

    def evaluate(self, u, problem=None):
        if self.P is None or self.D0 is None or self.D1 is None:
            raise RuntimeError(f"Postprocessor '{self.name}' is not prepared.")

        if problem is None:
            raise ValueError(
                "PointFluxDensityPostprocessor.evaluate() requires problem."
            )

        u = _as_1d_array(u)

        A = self.P @ u
        dA_d0 = self.D0 @ u
        dA_d1 = self.D1 @ u

        if problem.geomtype == "planar":
            B0 = dA_d1
            B1 = -dA_d0

            labels = ("Bx", "By")

        elif problem.geomtype == "axi":
            r = self.points_array[0, :]
            rsafe = np.maximum(np.abs(r), 1e-12)

            B0 = dA_d0 + A / rsafe
            B1 = -dA_d1

            labels = ("Br", "Bz")

        else:
            raise NotImplementedError(
                f"PointFluxDensityPostprocessor is not implemented "
                f"for geomtype='{problem.geomtype}'."
            )

        if self.real_output:
            A = np.real(A)
            B0 = np.real(B0)
            B1 = np.real(B1)

        Bmag = np.sqrt(np.abs(B0) ** 2 + np.abs(B1) ** 2)

        result = {
            "points": self.points_array,
            labels[0]: np.asarray(B0),
            labels[1]: np.asarray(B1),
            "Bmag": np.asarray(Bmag),
        }

        if self.include_A:
            result["A"] = np.asarray(A)

        return result


@dataclass
class PointFluxDensityPostprocessor(Postprocessor):
    """
    Point evaluation of magnetic flux density.

    planar:
        A = Az
        Bx = dA/dy
        By = -dA/dx

    axi:
        A = Aphi
        Br = dA/dz + A/r
        Bz = -dA/dr

    The derivative operators are built from finite differences of
    Basis.probes(). This gives fixed linear operators:

        dA_dx ~= Dx @ u
        dA_dy ~= Dy @ u

    Notes:
        - Probe points must be inside the mesh.
        - Avoid placing points exactly on element edges.
        - fd_step is in mesh coordinates.
    """
    points: Any = None
    fd_step: Optional[float] = None
    real_output: bool = False
    include_A: bool = True

    points_array: Any = field(default=None, init=False)
    P: Any = field(default=None, init=False)
    D0: Any = field(default=None, init=False)
    D1: Any = field(default=None, init=False)

    def prepare(self, problem):
        basis = Basis(problem.skmesh, problem.elemtype)

        dim = problem.skmesh.p.shape[0]
        if dim != 2:
            raise NotImplementedError(
                "PointFluxDensityPostprocessor currently supports 2D meshes only."
            )

        pts = _normalize_probe_points(self.points, dim=dim)

        if self.fd_step is None:
            bbox_min = np.min(problem.skmesh.p, axis=1)
            bbox_max = np.max(problem.skmesh.p, axis=1)
            span = float(np.max(bbox_max - bbox_min))
            h = 1e-6 * max(span, 1.0)
        else:
            h = float(self.fd_step)

        if h <= 0.0:
            raise ValueError("fd_step must be positive.")

        e0 = np.zeros_like(pts)
        e1 = np.zeros_like(pts)

        e0[0, :] = h
        e1[1, :] = h

        self.points_array = pts

        try:
            self.P = basis.probes(pts)
            self.D0 = (basis.probes(pts + e0) - basis.probes(pts - e0)) / (2.0 * h)
            self.D1 = (basis.probes(pts + e1) - basis.probes(pts - e1)) / (2.0 * h)
        except Exception as exc:
            raise RuntimeError(
                "Could not build point B probes. Check that all probe points and "
                "their finite-difference offsets are inside the mesh. If a point is "
                "near a boundary, reduce fd_step or move the point slightly inward."
            ) from exc

        self.prepared = True
        return self

    def evaluate(self, u, problem=None):
        if self.P is None or self.D0 is None or self.D1 is None:
            raise RuntimeError(f"Postprocessor '{self.name}' is not prepared.")

        if problem is None:
            raise ValueError(
                "PointFluxDensityPostprocessor.evaluate() requires problem."
            )

        u = _as_1d_array(u)

        A = self.P @ u
        dA_d0 = self.D0 @ u
        dA_d1 = self.D1 @ u

        if problem.geomtype == "planar":
            B0 = dA_d1
            B1 = -dA_d0

            labels = ("Bx", "By")

        elif problem.geomtype == "axi":
            r = self.points_array[0, :]
            rsafe = np.maximum(np.abs(r), 1e-12)

            B0 = dA_d1 + A / rsafe
            B1 = -dA_d0

            labels = ("Br", "Bz")

        else:
            raise NotImplementedError(
                f"PointFluxDensityPostprocessor is not implemented "
                f"for geomtype='{problem.geomtype}'."
            )

        if self.real_output:
            A = np.real(A)
            B0 = np.real(B0)
            B1 = np.real(B1)

        Bmag = np.sqrt(np.abs(B0) ** 2 + np.abs(B1) ** 2)

        result = {
            "points": self.points_array,
            labels[0]: np.asarray(B0),
            labels[1]: np.asarray(B1),
            "Bmag": np.asarray(Bmag),
        }

        if self.include_A:
            result["A"] = np.asarray(A)

        return result

@dataclass
class QuadraticPostprocessor(Postprocessor):
    """
    y = factor * u^H Q u
    """
    matrix: Any = field(default=None, init=False)
    factor: float = 1.0
    mode: str = "real"

    def evaluate(self, u, problem=None):
        if self.matrix is None:
            raise RuntimeError(f"Postprocessor '{self.name}' is not prepared.")

        return _quadratic_value(
            self.matrix,
            u,
            mode=self.mode,
            factor=self.factor,
        )


@dataclass
class NonlinearPostprocessor(Postprocessor):
    """
    y = f(u, problem)

    This class is for outputs that cannot be represented as a fixed vector
    or a fixed matrix.
    """

    def prepare(self, problem):
        self.prepared = True
        return self


# ---------------------------------------------------------------------------
# Linear postprocessors
# ---------------------------------------------------------------------------

@dataclass
class BoundaryNormalFluxPostprocessor(LinearPostprocessor):
    """
    Flux through a fixed boundary or probe line:

        Phi = int_Gamma B.n ds

    planar:
        line integral through a 2D contour, multiplied by depth

    axi:
        surface integral generated by rotating the contour around the symmetry axis
    """
    facets: Any = None
    interior: bool = False

    def prepare(self, problem):
        fbasis = _make_probe_fbasis(
            problem,
            self.facets,
            interior=bool(self.interior),
        )

        if problem.geomtype == "planar":
            depth = float(getattr(problem, "depth", 1.0))
            self.vector = _planar_boundary_normal_flux.assemble(
                fbasis,
                depth=depth,
            )

        elif problem.geomtype == "axi":
            self.vector = _axisym_boundary_normal_flux.assemble(fbasis)

        else:
            raise NotImplementedError(
                f"BoundaryNormalFluxPostprocessor is not implemented "
                f"for geomtype='{problem.geomtype}'."
            )

        self.prepared = True
        return self


@dataclass
class DomainAIntegralPostprocessor(LinearPostprocessor):
    """
    Integral of vector potential over selected material subdomains:

        y = int_Omega A dOmega

    This is useful as a building block for flux linkage-like quantities.
    """
    materials: Optional[Sequence[str]] = None

    def prepare(self, problem):
        selected = (
            list(self.materials)
            if self.materials is not None
            else list(problem.materials.keys())
        )

        c_total = None

        for mat_name in selected:
            if mat_name not in problem.skmesh.subdomains:
                raise KeyError(f"Material '{mat_name}' not found in mesh subdomains.")

            basis = Basis(problem.skmesh, problem.elemtype, elements=mat_name)

            if problem.geomtype == "planar":
                depth = float(getattr(problem, "depth", 1.0))
                c = _planar_A_integral.assemble(basis, depth=depth)

            elif problem.geomtype == "axi":
                c = _axisym_A_integral.assemble(basis)

            else:
                raise NotImplementedError(
                    f"DomainAIntegralPostprocessor is not implemented "
                    f"for geomtype='{problem.geomtype}'."
                )

            c_total = c if c_total is None else c_total + c

        self.vector = c_total
        self.prepared = True
        return self


# ---------------------------------------------------------------------------
# Quadratic postprocessors
# ---------------------------------------------------------------------------

@dataclass
class LinearMagneticEnergyPostprocessor(QuadraticPostprocessor):
    """
    Magnetic energy in linear material regions:

        W = 0.5 * u^H K_region u

    Use only for linear material regions.

    For time-harmonic phasors, choose the convention explicitly:
        - peak phasor average energy: factor = 0.25
        - static / real solution energy: factor = 0.5
    """
    materials: Optional[Sequence[str]] = None
    use_real_matrix: bool = True

    def __post_init__(self):
        if self.factor == 1.0:
            self.factor = 0.5

    def prepare(self, problem):
        selected = (
            list(self.materials)
            if self.materials is not None
            else list(problem.materials.keys())
        )

        Q_total = None

        for mat_name in selected:
            if mat_name not in problem.materials:
                raise KeyError(f"Material '{mat_name}' not found in problem.materials.")

            if mat_name not in problem.skmesh.subdomains:
                raise KeyError(f"Material '{mat_name}' not found in mesh subdomains.")

            mat = problem.materials[mat_name]

            if not getattr(mat, "is_stiffness_linear", False):
                raise ValueError(
                    f"Material '{mat_name}' is nonlinear. "
                    "Use a nonlinear energy postprocessor for nonlinear materials."
                )

            elems = problem.skmesh.subdomains[mat_name]
            basis = Basis(problem.skmesh, problem.elemtype, elements=mat_name)

            fields = problem._gather_fields(mat, elems)

            Q = problem.assemble_material_stiffness(
                basis=basis,
                mat=mat,
                elems=elems,
                fields=fields,
            )

            if self.use_real_matrix:
                Q = Q.real

            Q_total = Q if Q_total is None else Q_total + Q

        if Q_total is None:
            Q_total = _zero_matrix(problem)

        self.matrix = Q_total
        self.prepared = True
        return self


@dataclass
class AirgapMaxwellForcePostprocessor(Postprocessor):
    """
    Maxwell-stress force on a fixed contour in air.

    Output:
        {"Fx": ..., "Fy": ...}

    Assumptions:
        - planar Az formulation
        - contour/probe is in linear air/vacuum
        - contour/probe is fixed
        - material on the contour/probe is effectively mu0

    For time-harmonic peak phasors:
        time_average=True gives 0.5 * Re(u^H Q u)
    """
    facets: Any = None
    interior: bool = False
    mu0: float = MU0
    time_average: bool = False
    mode: str = "real"

    Qx: Any = field(default=None, init=False)
    Qy: Any = field(default=None, init=False)

    def prepare(self, problem):
        if problem.geomtype != "planar":
            raise NotImplementedError(
                "AirgapMaxwellForcePostprocessor is currently implemented "
                "only for planar problems."
            )

        fbasis = _make_probe_fbasis(
            problem,
            self.facets,
            interior=bool(self.interior),
        )

        depth = float(getattr(problem, "depth", 1.0))

        self.Qx = _planar_maxwell_fx.assemble(
            fbasis,
            mu0=float(self.mu0),
            depth=depth,
        )

        self.Qy = _planar_maxwell_fy.assemble(
            fbasis,
            mu0=float(self.mu0),
            depth=depth,
        )

        self.prepared = True
        return self

    def evaluate(self, u, problem=None):
        if self.Qx is None or self.Qy is None:
            raise RuntimeError(f"Postprocessor '{self.name}' is not prepared.")

        factor = 0.5 if self.time_average else 1.0

        Fx = _quadratic_value(
            self.Qx,
            u,
            mode=self.mode,
            factor=factor,
        )

        Fy = _quadratic_value(
            self.Qy,
            u,
            mode=self.mode,
            factor=factor,
        )

        return {
            "Fx": Fx,
            "Fy": Fy,
        }


@dataclass
class AirgapMaxwellTorquePostprocessor(QuadraticPostprocessor):
    """
    Maxwell-stress torque around center=(cx, cy) on a fixed air contour/probe.

    Tz = u^H Q_T u

    Assumptions:
        - planar Az formulation
        - contour/probe is in linear air/vacuum
        - contour/probe is fixed

    For time-harmonic peak phasors:
        set factor=0.5
    """
    facets: Any = None
    interior: bool = False
    center: tuple[float, float] = (0.0, 0.0)
    mu0: float = MU0

    def prepare(self, problem):
        if problem.geomtype != "planar":
            raise NotImplementedError(
                "AirgapMaxwellTorquePostprocessor is currently implemented "
                "only for planar problems."
            )

        fbasis = _make_probe_fbasis(
            problem,
            self.facets,
            interior=bool(self.interior),
        )

        depth = float(getattr(problem, "depth", 1.0))

        self.matrix = _planar_maxwell_torque_z.assemble(
            fbasis,
            mu0=float(self.mu0),
            depth=depth,
            cx=float(self.center[0]),
            cy=float(self.center[1]),
        )

        self.prepared = True
        return self


@dataclass
class OhmicLossPostprocessor(QuadraticPostprocessor):
    """
    Approximate eddy-current loss for frequency-domain Az problems with gradV=0:

        P = factor * omega^2 * u^H M_sigma u

    Typical peak phasor convention:
        factor = 0.5

    RMS phasor convention:
        factor = 1.0

    This assumes:
        E = -j*omega*A
        gradV = 0
    """
    materials: Optional[Sequence[str]] = None
    omega: Optional[float] = None

    def __post_init__(self):
        if self.factor == 1.0:
            self.factor = 0.5

    def prepare(self, problem):
        if problem.domain == AnalysisDomain.TIME:
            raise ValueError(
                "OhmicLossPostprocessor is intended for frequency-domain outputs."
            )

        if self.omega is None:
            omega = float(problem.fields.get("omega", getattr(problem, "omega", 0.0)))
        else:
            omega = float(self.omega)

        selected = (
            list(self.materials)
            if self.materials is not None
            else list(problem.materials.keys())
        )

        Q_total = None

        for mat_name in selected:
            if mat_name not in problem.skmesh.subdomains:
                raise KeyError(f"Material '{mat_name}' not found in mesh subdomains.")

            mat = problem.materials[mat_name]
            basis = Basis(problem.skmesh, problem.elemtype, elements=mat_name)

            params = problem.material_runtime.get(mat_name, {})
            sigma_raw = params.get("Sigma", getattr(mat, "Sigma", 0.0))
            sigma = 0.0 if sigma_raw is None else float(sigma_raw)

            if sigma == 0.0 or abs(omega) < 1e-15:
                continue

            if problem.geomtype == "planar":
                depth = float(getattr(problem, "depth", 1.0))
                M = _mass_planar_for_loss.assemble(
                    basis,
                    sigma=sigma,
                    depth=depth,
                )

            elif problem.geomtype == "axi":
                M = _mass_axisym_for_loss.assemble(
                    basis,
                    sigma=sigma,
                )

            else:
                raise NotImplementedError(
                    f"OhmicLossPostprocessor is not implemented "
                    f"for geomtype='{problem.geomtype}'."
                )

            Q = (omega**2) * M
            Q_total = Q if Q_total is None else Q_total + Q

        if Q_total is None:
            Q_total = _zero_matrix(problem, dtype=float)

        self.matrix = Q_total
        self.prepared = True
        return self


# ---------------------------------------------------------------------------
# Nonlinear postprocessors
# ---------------------------------------------------------------------------

@dataclass
class NonlinearBHCurveEnergyPostprocessor(NonlinearPostprocessor):
    """
    Nonlinear magnetic energy from BH curve data:

        W = int_Omega int_0^|B| H(beta) d beta dOmega

    This uses element-averaged Bmag from problem.compute_Bmag_elem(u).

    This is not a fixed matrix postprocessor.
    """
    materials: Optional[Sequence[str]] = None

    def evaluate(self, u, problem=None):
        if problem is None:
            raise ValueError(
                "NonlinearBHCurveEnergyPostprocessor.evaluate() requires problem."
            )

        if not hasattr(problem, "compute_Bmag_elem"):
            raise RuntimeError(
                "problem.compute_Bmag_elem(u) is required for nonlinear BH energy."
            )

        Bmag_all = problem.compute_Bmag_elem(u)
        measures = _element_measures(problem)

        selected = (
            list(self.materials)
            if self.materials is not None
            else list(problem.materials.keys())
        )

        total = 0.0

        for mat_name in selected:
            if mat_name not in problem.materials:
                raise KeyError(f"Material '{mat_name}' not found in problem.materials.")

            if mat_name not in problem.skmesh.subdomains:
                raise KeyError(f"Material '{mat_name}' not found in mesh subdomains.")

            mat = problem.materials[mat_name]
            model = getattr(mat, "constitutive_model", None)

            b = getattr(model, "b", None)
            h = getattr(model, "h", None)

            if b is None or h is None:
                raise ValueError(
                    f"Material '{mat_name}' has no BH curve on its constitutive model."
                )

            elems = problem.skmesh.subdomains[mat_name]
            Bmag = Bmag_all[elems]

            W_density = _bh_energy_density(Bmag, b, h)
            total += float(np.sum(W_density * measures[elems]))

        return total


# ---------------------------------------------------------------------------
# Postprocessor collection
# ---------------------------------------------------------------------------

@dataclass
class PostprocessorSet:
    postprocessors: list[Postprocessor] = field(default_factory=list)

    def add(self, pp: Postprocessor):
        self.postprocessors.append(pp)
        return pp

    def prepare(self, problem):
        for pp in self.postprocessors:
            pp.prepare(problem)
        return self

    def evaluate(self, u, problem=None):
        results = {}

        for pp in self.postprocessors:
            results[pp.name] = pp.evaluate(u, problem=problem)

        return results
