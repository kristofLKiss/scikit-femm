"""Shared scalar H1 values, gradients and physical planar/axisymmetric weights."""
import numpy as np
from scipy.sparse import coo_matrix
from skfem.element import ElementH1

def scalar_coefficients(basis, u):
    u = np.asarray(u)
    if u.shape != (basis.N,) or not np.all(np.isfinite(u)):
        raise ValueError(f"Expected {basis.N} finite native scalar FE coefficients.")
    return u


def volume_weights(basis, geomtype, depth=1.0):
    if geomtype == 'planar':
        if not np.isfinite(depth) or depth <= 0:
            raise ValueError('Planar depth must be positive and finite.')
        return basis.dx * depth
    if geomtype == 'axi':
        r = np.asarray(basis.global_coordinates())[0]
        if np.any(r < 0):
            raise ValueError('Axisymmetric coordinates must have nonnegative radius.')
        return basis.dx * (2 * np.pi * r)
    raise ValueError("geomtype must be 'planar' or 'axi'.")


def _points(points):
    points = np.asarray(points, dtype=float)
    if points.shape == (2,):
        points = points[:, None]
    elif points.ndim == 2 and points.shape[0] != 2 and points.shape[1] == 2:
        points = points.T
    if points.ndim != 2 or points.shape[0] != 2 or not points.shape[1] or not np.all(np.isfinite(points)):
        raise ValueError('Points must be a finite (2, n) or (n, 2) array.')
    return points


class ScalarFieldEvaluator:
    """Native scalar FE probes with explicit one-sided cell selection."""

    def __init__(self, basis, *, geomtype='planar', depth=1.0):
        if basis.mesh.dim() != 2 or not isinstance(basis.elem, ElementH1) or basis.elem.nodal_dofs != 1:
            raise ValueError('Scalar evaluation requires a scalar 2D H1 basis.')
        self.basis, self.geomtype, self.depth = basis, geomtype, depth
        volume_weights(basis, geomtype, depth)


    def point_operators(self, points, *, cells=None):
        """Assemble value/gradient maps from native physical shape functions."""
        points = _points(points)
        b = self.basis
        if cells is None:
            cells = b.mesh.element_finder(mapping=b.mapping)(*points)
        else:
            cells = np.asarray(cells)
            if (cells.shape != (points.shape[1],) or cells.dtype.kind not in 'iu'
                    or np.any(cells < 0) or np.any(cells >= b.mesh.nelements)):
                raise ValueError('Provide one valid integer cell per point.')
        try:
            local = b.mapping.invF(points[:, :, None], tind=cells)
        except Exception as error:
            raise ValueError('A probe point cannot be mapped into its selected cell.') from error
        # Explicit cells choose the one-sided gradient; the point must lie in it.
        if cells is not None:
            ref = local[:, :, 0]
            tolerance = 128 * np.finfo(float).eps
            outside = np.any((ref < -tolerance) | (ref > 1 + tolerance))
            if b.mesh.t.shape[0] == 3:
                outside = outside or np.any(ref.sum(axis=0) > 1 + tolerance)
            if outside:
                raise ValueError('A probe point does not belong to its selected cell.')
        shapes = [b.elem.gbasis(b.mapping, local, k, tind=cells)[0] for k in range(b.Nbfun)]
        rows = np.tile(np.arange(points.shape[1]), b.Nbfun)
        cols = b.element_dofs[:, cells].ravel()
        operators = []
        for values in ([np.asarray(shape)[:, 0] for shape in shapes],
                       [shape.grad[0, :, 0] for shape in shapes],
                       [shape.grad[1, :, 0] for shape in shapes]):
            operators.append(coo_matrix((np.asarray(values).ravel(), (rows, cols)),
                                         shape=(points.shape[1], b.N)).tocsr())
        return points, tuple(operators)


    def at_points(self, u, points, *, cells=None):
        u = scalar_coefficients(self.basis, u)
        points = _points(points)
        if cells is None:
            cells = self.basis.mesh.element_finder(mapping=self.basis.mapping)(*points)
        points, (value, d0, d1) = self.point_operators(points, cells=cells)
        return {'points': points, 'cells': np.asarray(cells), 'value': value @ u,
                'gradient': np.array([d0 @ u, d1 @ u])}
