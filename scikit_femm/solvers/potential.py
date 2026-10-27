"""Shared real/complex scalar-potential conductor constraints and gauges."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .linear import solve_linear_system


@dataclass(frozen=True)
class PotentialConstraintResult:
    potential: np.ndarray
    reactions: np.ndarray
    conductor_potentials: dict
    conductor_reactions: dict
    constrained_dofs: np.ndarray
    scaled_free_residual: float
    nonlinear_report: dict | None = None


def solve_potential_constraints(matrix, rhs, boundaries, *, gauges=None, residual_tolerance=1e-10,
                                nonlinear_method='direct', initial_solution=None):
    """Collapse floating traces and impose their integrated reaction load.

    Loads/reactions have caller-owned units (charge for Poisson, current for
    EQS). No redundant multiplier is introduced for shared conductor DOFs.
    """
    n = matrix.shape[0]
    representatives = np.arange(n)
    fixed, floating, robin_anchors = {}, {}, []
    for name, boundary in boundaries.items():
        if boundary.kind == 'dirichlet':
            for dof, value in zip(boundary.dofs, boundary.values):
                if dof in fixed and abs(fixed[dof]-value) > 128*np.finfo(float).eps*max(abs(value), abs(fixed[dof])):
                    raise ValueError('Conflicting Dirichlet potentials at a shared node.')
                fixed[int(dof)] = np.asarray(value).item()
        elif boundary.kind == 'floating':
            floating[name] = boundary.dofs
        elif boundary.kind == 'robin' and np.any(boundary.alpha*boundary.weights > 0):
            robin_anchors.extend(boundary.dofs)
    used = set(fixed)
    for dofs in floating.values():
        if used.intersection(map(int, dofs)):
            raise ValueError('Independent fixed/floating conductors must not touch or overlap.')
        used.update(map(int, dofs))
        representatives[dofs] = dofs[0]
    _, index_map = np.unique(representatives, return_inverse=True)
    p = coo_matrix((np.ones(n), (np.arange(n), index_map)), shape=(n, int(index_map.max())+1)).tocsr()
    reduced_matrix = (p.T @ matrix @ p).tocsr()
    reduced_rhs = np.asarray(p.T @ rhs).copy()
    for name, dofs in floating.items():
        reduced_rhs[index_map[dofs[0]]] += np.asarray(boundaries[name].values).item()
    prescribed = {int(index_map[dof]): value for dof, value in fixed.items()}
    graph = abs(reduced_matrix)
    graph.eliminate_zeros()
    _, labels = connected_components(graph, directed=False)
    anchor_ids = list(prescribed)+list(index_map[np.array(robin_anchors, dtype=int)])
    anchored = set(labels[anchor_ids])
    gauge_map = {}
    for dof, value in (gauges or {}).items():
        if (isinstance(dof, bool) or not isinstance(dof, (int, np.integer)) or not 0 <= dof < n
                or not np.isscalar(value) or not np.isfinite(value)):
            raise ValueError('Gauge DOFs and potentials must be valid and finite.')
        reduced = int(index_map[dof])
        label = labels[reduced]
        if label in anchored or label in gauge_map:
            raise ValueError('Supply exactly one gauge per unanchored component only.')
        gauge_map[label] = (reduced, value)
    for label in np.unique(labels):
        if label in anchored:
            continue
        selected = labels == label
        load = reduced_rhs[selected]
        tolerance = 128*np.finfo(float).eps*int(np.sum(selected))*np.sum(abs(load))
        if abs(np.sum(load)) > tolerance:
            raise ValueError('Incompatible charge/normal flux on a pure-Neumann component; a gauge cannot absorb charge/current.')
        if label not in gauge_map:
            raise ValueError('Pure-Neumann component requires an explicit potential gauge.')
        dof, value = gauge_map[label]
        prescribed[dof] = value
    report = None
    if nonlinear_method == 'direct':
        linear = solve_linear_system(reduced_matrix, reduced_rhs, prescribed=prescribed,
                                     residual_tolerance=residual_tolerance)
    elif nonlinear_method == 'newton':
        from .nonlinear import solve_affine_newton
        initial = None
        if initial_solution is not None:
            initial_solution = np.asarray(initial_solution)
            if initial_solution.shape != (n,) or not np.all(np.isfinite(initial_solution)):
                raise ValueError('Initial potential must be finite and match the native basis.')
            initial = np.asarray(p.T @ initial_solution)/np.asarray(p.sum(axis=0)).ravel()
        linear, report = solve_affine_newton(reduced_matrix, reduced_rhs, prescribed=prescribed,
            initial_solution=initial, residual_tolerance=residual_tolerance)
    else:
        raise ValueError('Potential nonlinear_method must be direct or newton.')
    potential = np.asarray(p @ linear.solution)
    reactions = matrix @ potential-rhs
    potentials, electrode_reactions = {}, {}
    fixed_counts = np.zeros(n, dtype=int)
    for boundary in boundaries.values():
        if boundary.kind == 'dirichlet':
            fixed_counts[boundary.dofs] += 1
    for name, boundary in boundaries.items():
        if boundary.kind in ('dirichlet', 'floating'):
            values = potential[boundary.dofs]
            scale = float(np.max(abs(values)))
            if np.max(abs(values-values[0])) <= 128*np.finfo(float).eps*scale:
                potentials[name] = values[0].item()
            if boundary.kind == 'floating' or np.all(fixed_counts[boundary.dofs] == 1):
                electrode_reactions[name] = np.sum(reactions[boundary.dofs]).item()
    constrained = np.array(sorted(used), dtype=int)
    for array in (potential, reactions, constrained):
        array.setflags(write=False)
    return PotentialConstraintResult(potential, reactions, potentials, electrode_reactions,
                                     constrained, linear.scaled_free_residual, report)
