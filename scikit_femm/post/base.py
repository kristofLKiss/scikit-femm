"""Reusable postprocessor contracts and finite-element functionals."""
from dataclasses import dataclass, field
from typing import Any
import numpy as np
from scipy.sparse import csr_matrix
from skfem import Basis, FacetBasis, InteriorFacetBasis

MU0 = 4.0 * np.pi * 1e-7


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

