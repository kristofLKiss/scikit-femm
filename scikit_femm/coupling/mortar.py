"""Stationary scalar mortar coupling with endpoint-modified P1 multipliers.

Subdomain matrices are supplied by their existing physics assemblers. This
module adds only transmission constraints and exact endpoint identification.
"""

from __future__ import annotations

from dataclasses import dataclass
import warnings

import numpy as np
from scipy.linalg import solve_triangular, svdvals
from scipy.sparse import block_diag, bmat, coo_matrix, csr_matrix, diags, eye
from scipy.sparse.linalg import MatrixRankWarning, splu, spsolve

from ..mesh.interface import InterfaceError, InterfaceKind, InterfaceMapping, _identifiers, _readonly
from ..mesh.nonconforming import StationaryInterface


@dataclass(frozen=True)
class DirichletData:
    """Native side DOF IDs and prescribed scalar values (possibly complex)."""

    dofs: np.ndarray
    values: np.ndarray

    def __post_init__(self):
        raw = np.asarray(self.dofs)
        dofs = _identifiers(raw if raw.size else np.empty(0, dtype=int), "Dirichlet DOFs")
        if len(np.unique(dofs)) != len(dofs):
            raise InterfaceError("Dirichlet DOF IDs must be unique.")
        values = np.asarray(self.values)
        if values.ndim == 0:
            values = np.broadcast_to(values, dofs.shape)
        if values.shape != dofs.shape or not np.all(np.isfinite(values)):
            raise InterfaceError("Provide one finite prescribed value per Dirichlet DOF.")
        object.__setattr__(self, "dofs", dofs)
        object.__setattr__(self, "values", _readonly(values))


@dataclass(frozen=True)
class MortarDiagnostics:
    constraint_rank: int
    multiplier_count: int
    trace_l2_inf_sup: float
    trace_pairing_condition: float
    system_condition: float | None
    reduced_unknowns: int


@dataclass(frozen=True)
class MortarSolution:
    fields: tuple[np.ndarray, np.ndarray]
    multiplier: np.ndarray
    scaled_free_residual: float
    weak_jump_norm: float
    raw_jump_l2: float
    endpoint_jump: float
    multiplier_flux_integrals: tuple[complex | float, complex | float]
    interface_work: complex | float


def _check_constraint_rank(constraint):
    """Check row independence using a row-scaled sparse Gram factorization."""
    constraint = constraint[:, np.unique(constraint.indices)]
    if constraint.shape[0] > constraint.shape[1]:
        raise InterfaceError("Mortar has more multiplier constraints than free primal unknowns.")
    norms = np.sqrt(np.asarray(abs(constraint).power(2).sum(axis=1)).ravel())
    if np.any(norms == 0.0):
        raise InterfaceError("Mortar constraint row is empty after Dirichlet elimination.")
    normalized = diags(1.0 / norms) @ constraint
    gram = (normalized @ normalized.conj().T).tocsc()
    try:
        factor = splu(gram)
    except RuntimeError as error:
        raise InterfaceError("Mortar constraints are rank deficient; inspect fixed trace DOFs and multiplier space.") from error
    pivots = np.abs(factor.U.diagonal())
    tolerance = np.finfo(float).eps * max(constraint.shape) * float(np.max(pivots))
    if np.min(pivots) <= tolerance:
        raise InterfaceError("Mortar constraints are numerically dependent; no regularization was applied.")


@dataclass(frozen=True)
class MortarCoupling:
    trace: StationaryInterface
    multiplier_side: int
    multiplier_values: csr_matrix
    blocks: tuple[csr_matrix, csr_matrix]
    multiplier_mass: csr_matrix
    endpoint_prolongation: csr_matrix
    primal_index_map: np.ndarray
    endpoint_dofs: tuple[np.ndarray, np.ndarray]

    @property
    def multiplier_count(self):
        return self.blocks[0].shape[0]

    def evaluate_multiplier(self, coefficients):
        coefficients = np.asarray(coefficients)
        if coefficients.shape != (self.multiplier_count,) or not np.all(np.isfinite(coefficients)):
            raise InterfaceError("Expected one finite coefficient per mortar multiplier.")
        return (self.multiplier_values @ coefficients).reshape(self.trace.quadrature.weights.shape)

    def jump_moments(self, coefficients0, coefficients1):
        # Validate the native field sizes/dtypes using the same trace API.
        self.trace.evaluate(coefficients0, coefficients1)
        return self.blocks[0] @ coefficients0 - self.blocks[1] @ coefficients1

    def weak_jump_norm(self, coefficients0, coefficients1):
        moments = self.jump_moments(coefficients0, coefficients1)
        represented = spsolve(self.multiplier_mass.tocsc(), moments)
        return float(np.sqrt(max(0.0, np.vdot(moments, represented).real)))

    def assemble_system(self, matrices, loads=None, *, dirichlet=None):
        """Assemble the sparse saddle system and lift strong Dirichlet data.

        Open-trace endpoint pairs share one primal unknown via prolongation.
        Prescribing either endpoint fixes that shared value; incompatible
        prescriptions fail. Interior interface prescriptions require splitting.
        """
        if len(matrices) != 2:
            raise InterfaceError("Mortar assembly requires two subdomain matrices.")
        sizes = tuple(basis.N for basis in self.trace.bases)
        matrices = tuple(csr_matrix(matrix) for matrix in matrices)
        for matrix, size in zip(matrices, sizes):
            if matrix.shape != (size, size) or not np.all(np.isfinite(matrix.data)):
                raise InterfaceError("Subdomain matrix shape or coefficients are invalid.")
        if loads is None:
            loads = tuple(np.zeros(size, dtype=matrix.dtype) for size, matrix in zip(sizes, matrices))
        if len(loads) != 2:
            raise InterfaceError("Mortar assembly requires two subdomain loads.")
        loads = tuple(np.asarray(load) for load in loads)
        if any(load.shape != (size,) or not np.all(np.isfinite(load)) for load, size in zip(loads, sizes)):
            raise InterfaceError("Subdomain load shape or coefficients are invalid.")
        if dirichlet is None:
            dirichlet = (None, None)
        if len(dirichlet) != 2:
            raise InterfaceError("Provide Dirichlet data for both independent sides.")
        conditions = tuple(data if data is not None else DirichletData([], []) for data in dirichlet)
        for condition, size, side, endpoints in zip(conditions, sizes, self.trace.interface.sides, self.endpoint_dofs):
            if not isinstance(condition, DirichletData) or np.any(condition.dofs >= size):
                raise InterfaceError("Invalid native Dirichlet DOF identifiers.")
            fixed_trace = np.intersect1d(condition.dofs, side.dof_ids)
            if np.setdiff1d(fixed_trace, endpoints).size:
                raise InterfaceError("Interior trace Dirichlet DOFs require explicit interface splitting.")

        dtype = np.result_type(*(matrix.dtype for matrix in matrices),
                               *(load.dtype for load in loads), *(data.values.dtype for data in conditions), float)
        prolongation = self.endpoint_prolongation
        primal = (prolongation.conj().T @ block_diag(matrices, format="csr") @ prolongation).tocsr()
        constraint = (bmat([[self.blocks[0], -self.blocks[1]]], format="csr") @ prolongation).tocsr()
        matrix = bmat([[primal, constraint.conj().T], [constraint, None]], format="csr", dtype=dtype)
        rhs = np.r_[prolongation.conj().T @ np.concatenate(loads), np.zeros(self.multiplier_count)].astype(dtype)
        fixed = {}
        all_values = np.concatenate([condition.values for condition in conditions])
        value_scale = float(np.max(np.abs(all_values))) if all_values.size else 0.0
        tolerance = 128 * np.finfo(float).eps * value_scale
        offset = 0
        for condition, size in zip(conditions, sizes):
            for dof, value in zip(condition.dofs, condition.values):
                merged = int(self.primal_index_map[offset + dof])
                if merged in fixed and abs(fixed[merged] - value) > tolerance:
                    raise InterfaceError("Conflicting Dirichlet values at identified mortar endpoints.")
                fixed[merged] = value
            offset += size
        fixed_dofs = np.array(sorted(fixed), dtype=int)
        prescribed = np.zeros(matrix.shape[0], dtype=dtype)
        prescribed[fixed_dofs] = np.array([fixed[dof] for dof in fixed_dofs], dtype=dtype)
        free = np.setdiff1d(np.arange(matrix.shape[0]), fixed_dofs)
        free_primal = free[free < primal.shape[0]]
        if not fixed_dofs.size:
            constant = np.ones(primal.shape[0])
            scale = np.linalg.norm(primal.data) * np.linalg.norm(constant)
            if np.linalg.norm(primal @ constant) <= 128 * np.finfo(float).eps * scale:
                raise InterfaceError("Mortar system has a constant gauge mode; supply a physical gauge or Dirichlet condition.")
        _check_constraint_rank(constraint[:, free_primal])
        reduced = matrix[free][:, free].tocsr()
        lifted = rhs[free] - matrix[free][:, fixed_dofs] @ prescribed[fixed_dofs]
        return MortarSystem(self, matrix, rhs, reduced, _readonly(lifted),
                             _readonly(free), _readonly(fixed_dofs), _readonly(prescribed), constraint)


@dataclass(frozen=True)
class MortarSystem:
    coupling: MortarCoupling
    matrix: csr_matrix
    rhs: np.ndarray
    reduced_matrix: csr_matrix
    reduced_rhs: np.ndarray
    free_dofs: np.ndarray
    fixed_dofs: np.ndarray
    prescribed: np.ndarray
    constraint: csr_matrix

    def solve(self):
        """Reference sparse direct solve; retain complex, nonsymmetric blocks."""
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("error", MatrixRankWarning)
                free_solution = spsolve(self.reduced_matrix.tocsc(), self.reduced_rhs)
        except (MatrixRankWarning, RuntimeError) as error:
            raise InterfaceError("Singular mortar system: check gauges, Dirichlet data and multiplier rank.") from error
        if not np.all(np.isfinite(free_solution)):
            raise InterfaceError("Mortar direct solve returned non-finite values.")
        vector = np.array(self.prescribed, dtype=np.result_type(self.prescribed.dtype, free_solution.dtype), copy=True)
        vector[self.free_dofs] = free_solution
        coupling = self.coupling
        merged_size = coupling.endpoint_prolongation.shape[1]
        independent = coupling.endpoint_prolongation @ vector[:merged_size]
        size0 = coupling.trace.bases[0].N
        fields = (_readonly(independent[:size0]), _readonly(independent[size0:]))
        multiplier = _readonly(vector[merged_size:])
        residual = self.reduced_matrix @ free_solution - self.reduced_rhs
        scale = (np.linalg.norm(self.reduced_matrix.data) * np.linalg.norm(free_solution)
                 + np.linalg.norm(self.reduced_rhs))
        scaled_residual = float(np.linalg.norm(residual) / scale) if scale else 0.0
        endpoint_jump = 0.0
        if len(coupling.endpoint_dofs[0]):
            endpoint_jump = float(np.max(np.abs(fields[0][coupling.endpoint_dofs[0]]
                                                 - fields[1][coupling.endpoint_dofs[1]])))
        flux = coupling.trace.integrate(coupling.evaluate_multiplier(multiplier))
        work = (np.vdot(fields[0], coupling.blocks[0].conj().T @ multiplier)
                - np.vdot(fields[1], coupling.blocks[1].conj().T @ multiplier)).item()
        return MortarSolution(fields, multiplier, scaled_residual, coupling.weak_jump_norm(*fields),
                               coupling.trace.l2_norm(coupling.trace.evaluate(*fields).jump),
                               endpoint_jump, (flux, -flux), work)

    def diagnostics(self, *, max_dense_dofs=512):
        """Small-system trace L2 pairing indicator and saddle conditioning.

        This is not the PDE H1/H(-1/2) inf-sup constant. Full saddle condition
        estimates are omitted beyond the caller's explicit dense-size limit.
        Trace-sized dense factorizations remain a validation-only operation.
        """
        coupling = self.coupling
        weights = diags(coupling.trace.quadrature.weights.ravel())
        masses = [matrix.conj().T @ weights @ matrix for matrix in coupling.trace.trace_operators]
        prolongation = coupling.endpoint_prolongation
        trace_mass = prolongation.conj().T @ block_diag(masses, format="csr") @ prolongation
        native_trace = np.r_[coupling.trace.interface.sides[0].dof_ids,
                             coupling.trace.interface.sides[1].dof_ids + coupling.trace.bases[0].N]
        free_trace = np.setdiff1d(np.unique(coupling.primal_index_map[native_trace]), self.fixed_dofs)
        primal_mass = trace_mass[free_trace][:, free_trace].toarray()
        multiplier_mass = coupling.multiplier_mass.toarray()
        try:
            lm = np.linalg.cholesky(multiplier_mass)
            lp = np.linalg.cholesky(primal_mass)
        except np.linalg.LinAlgError as error:
            raise InterfaceError("Trace norm matrices are not positive definite.") from error
        whitened = solve_triangular(lm, self.constraint[:, free_trace].toarray(), lower=True)
        whitened = solve_triangular(lp.conj(), whitened.T, lower=True).T
        singular = svdvals(whitened)
        threshold = np.finfo(float).eps * max(whitened.shape) * singular[0]
        rank = int(np.count_nonzero(singular > threshold))
        condition = None
        if self.reduced_matrix.shape[0] <= max_dense_dofs:
            condition = float(np.linalg.cond(self.reduced_matrix.toarray()))
        return MortarDiagnostics(rank, coupling.multiplier_count, float(singular[-1]),
                                  float(singular[0] / singular[-1]), condition,
                                  self.reduced_matrix.shape[0])


def build_mortar_coupling(trace: StationaryInterface, *, multiplier_side=None):
    """Use the coarser trace by default and preserve the constant multiplier.

    Open traces use the standard codimension-two space (at least two edges),
    with strong endpoint identification. Closed traces use periodic P1 hats.
    """
    if not isinstance(trace, StationaryInterface) or trace.interface.kind is not InterfaceKind.STATIONARY_NONCONFORMING:
        raise InterfaceError("Mortar requires independent stationary traces; shared DOFs need no coupling constraints.")
    if trace.interface.mapping != InterfaceMapping():
        raise InterfaceError("Stationary mortar currently requires the identity chart/phase mapping.")
    components = [side.traces[0] for side in trace.interface.sides]
    if multiplier_side is None:
        multiplier_side = int(len(components[1].facet_ids) < len(components[0].facet_ids))
    if (isinstance(multiplier_side, bool) or not isinstance(multiplier_side, (int, np.integer))
            or multiplier_side not in (0, 1)):
        raise InterfaceError("multiplier_side must be 0 or 1, or None for the coarser trace.")
    component = components[multiplier_side]
    basis = trace.bases[multiplier_side]
    nodes = component.node_ids[:-1] if component.closed else component.node_ids
    native_dofs = basis.nodal_dofs[0, nodes]
    hats = trace.trace_operators[multiplier_side][:, native_dofs]
    if component.closed:
        extension = eye(len(nodes), format="csr")
    else:
        if len(nodes) < 3:
            raise InterfaceError("Open endpoint-modified mortar needs at least two multiplier-side segments.")
        count = len(nodes) - 2
        rows = np.r_[0, np.arange(1, len(nodes) - 1), len(nodes) - 1]
        columns = np.r_[0, np.arange(count), count - 1]
        extension = coo_matrix((np.ones(len(rows)), (rows, columns)), shape=(len(nodes), count)).tocsr()
    values = (hats @ extension).tocsr()
    weights = diags(trace.quadrature.weights.ravel())
    blocks = tuple((values.conj().T @ weights @ matrix).tocsr() for matrix in trace.trace_operators)
    mass = (values.conj().T @ weights @ values).tocsr()
    sizes = tuple(basis.N for basis in trace.bases)
    representatives = np.arange(sum(sizes))
    endpoints = (np.empty(0, dtype=int), np.empty(0, dtype=int))
    if not component.closed:
        endpoints = tuple(basis.nodal_dofs[0, c.node_ids[[0, -1]]]
                          for basis, c in zip(trace.bases, components))
        for first, second in zip(endpoints[0], endpoints[1]):
            representatives[sizes[0] + second] = first
    _, index_map = np.unique(representatives, return_inverse=True)
    prolongation = coo_matrix((np.ones(sum(sizes)), (np.arange(sum(sizes)), index_map)),
                              shape=(sum(sizes), int(np.max(index_map)) + 1)).tocsr()
    return MortarCoupling(trace, int(multiplier_side), values, blocks, mass, prolongation,
                           _readonly(index_map), tuple(_readonly(dofs) for dofs in endpoints))
