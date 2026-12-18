"""Material-owned seed settings and state-dependent element-size targets."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from math import isfinite
from typing import Mapping, Protocol, runtime_checkable

import numpy as np


class MeshPolicyError(ValueError):
    """Raised for invalid material mesh settings or directional targets."""


@dataclass(frozen=True)
class RemeshAssessment:
    """Facts about a proposed mesh, evaluated only at an accepted state.

    ``max_size_ratio`` compares actual full element widths with policy targets.
    Counts must describe the same thing on both sides (e.g. radial cells).
    ``redistribution_required`` means that moving coordinates or changed
    constraints must be followed even without an increase in element count.
    ``plan_changed=False`` prevents rebuilding an identical mesh. This object
    contains no solver, Gmsh session, or mutable iteration state.
    """

    max_size_ratio: float = 1.0
    current_count: int | None = None
    requested_count: int | None = None
    plan_changed: bool = True
    redistribution_required: bool = False

    def __post_init__(self):
        if not isfinite(self.max_size_ratio) or self.max_size_ratio < 0:
            raise MeshPolicyError("max_size_ratio must be finite and nonnegative.")
        counts = (self.current_count, self.requested_count)
        if (self.current_count is None) != (self.requested_count is None):
            raise MeshPolicyError("Supply both current_count and requested_count, or neither.")
        if any(c is not None and (isinstance(c, bool) or c < 1 or int(c) != c) for c in counts):
            raise MeshPolicyError("Remesh counts must be positive integers.")


@dataclass(frozen=True)
class RemeshDecision:
    """A recommendation with a reason; the coordinator performs the remesh."""

    remesh: bool
    reason: str


@dataclass(frozen=True)
class RemeshTrigger:
    """Material-owned size trigger with coarsening hysteresis.

    Refinement is requested when size/target exceeds ``max_size_ratio``;
    coarsening only when current_count > coarsening_ratio * requested_count.
    Set ``follow_distribution`` for moving grids that must track every changed
    proposal. A required redistribution also overrides count hysteresis.
    Evaluate only at accepted time states, never inside Newton iterations.
    Decisions are pure: a coordinator may check before and after planning.
    """

    max_size_ratio: float = 1.0
    coarsening_ratio: float = 1.5
    follow_distribution: bool = False

    def __post_init__(self):
        if not isfinite(self.max_size_ratio) or self.max_size_ratio <= 0:
            raise MeshPolicyError("Remesh max_size_ratio must be positive and finite.")
        if not isfinite(self.coarsening_ratio) or self.coarsening_ratio < 1:
            raise MeshPolicyError("Remesh coarsening_ratio must be finite and at least one.")

    def decide(self, assessment: RemeshAssessment) -> RemeshDecision:
        if not assessment.plan_changed:
            return RemeshDecision(False, "mesh proposal unchanged")
        if assessment.redistribution_required or self.follow_distribution:
            return RemeshDecision(True, "follow changed mesh distribution")
        if assessment.max_size_ratio > self.max_size_ratio:
            return RemeshDecision(True, "element size exceeds policy target")
        if (assessment.current_count is not None
                and assessment.current_count > self.coarsening_ratio * assessment.requested_count):
            return RemeshDecision(True, "coarsening hysteresis exceeded")
        return RemeshDecision(False, "sizes resolved within coarsening hysteresis")


@dataclass(frozen=True)
class BoxRefinement:
    """Local Gmsh box refinement, expressed in model coordinates and units."""

    bounds: tuple[float, float, float, float]
    mesh_size: float
    thickness: float = 0.0

    def __post_init__(self):
        x_min, y_min, x_max, y_max = self.bounds
        if not (x_min < x_max and y_min < y_max):
            raise MeshPolicyError("BoxRefinement bounds must have positive width and height.")
        if not isfinite(self.mesh_size) or self.mesh_size <= 0.0:
            raise MeshPolicyError("BoxRefinement mesh_size must be a positive finite value.")
        if not isfinite(self.thickness) or self.thickness < 0.0:
            raise MeshPolicyError("BoxRefinement thickness must be a finite non-negative value.")


@dataclass(frozen=True)
class StructuredMeshPolicy:
    """Optional transfinite settings for rectangular material faces.

    Node counts include both end points. ``distribution_x`` and
    ``distribution_y`` apply to opposing edge pairs; progression coefficients
    use Gmsh's curve orientation. Curves shared by multiple materials must
    request the same distribution; their node count is reconciled globally.
    """

    nodes_x: int | None = None
    nodes_y: int | None = None
    recombine: bool = False
    distribution_x: str = "Progression"
    distribution_y: str = "Progression"
    coefficient_x: float = 1.0
    coefficient_y: float = 1.0
    nonrectangular: str = "unstructured"

    def __post_init__(self):
        for name, count in (("nodes_x", self.nodes_x), ("nodes_y", self.nodes_y)):
            if count is not None and (isinstance(count, bool) or count < 2):
                raise MeshPolicyError(f"{name} must be at least 2 nodes, including both end points.")
        for axis, kind, coefficient in (
            ("x", self.distribution_x, self.coefficient_x),
            ("y", self.distribution_y, self.coefficient_y),
        ):
            if kind not in {"Progression", "Bump"}:
                raise MeshPolicyError(f"distribution_{axis} must be 'Progression' or 'Bump'.")
            if not isfinite(coefficient) or coefficient <= 0.0:
                raise MeshPolicyError(f"coefficient_{axis} must be a positive finite value.")
        if self.nonrectangular not in {"unstructured", "error"}:
            raise MeshPolicyError("nonrectangular must be 'unstructured' or 'error'.")


@dataclass(frozen=True)
class ResolvedMeshPolicy:
    """Validated policy values resolved against a legacy material mesh size."""

    mesh_size: float
    halo_factor: float = 10.0
    refinements: tuple[BoxRefinement, ...] = ()
    prefer_structured: bool = False
    structured: StructuredMeshPolicy | None = None
    growth_rate: float | None = None
    regions: tuple[MeshRegion, ...] = ()

    def __post_init__(self):
        if not isfinite(self.mesh_size) or self.mesh_size <= 0.0:
            raise MeshPolicyError("Resolved mesh_size must be a positive finite value.")
        if not isfinite(self.halo_factor) or self.halo_factor < 0.0:
            raise MeshPolicyError("halo_factor must be a finite non-negative value.")
        if self.structured is not None and not self.prefer_structured:
            raise MeshPolicyError("A structured policy requires prefer_structured=True.")
        if self.growth_rate is not None and (
            not isfinite(self.growth_rate) or self.growth_rate <= 0
        ):
            raise MeshPolicyError("growth_rate must be positive and finite.")

    def at(self, point) -> ResolvedMeshPolicy:
        """Select seed settings at a point in model coordinates."""
        x, y = point
        for region in self.regions:
            x0, y0, x1, y1 = region.bounds
            if x0 <= x <= x1 and y0 <= y <= y1:
                return region.settings
        return self


@dataclass(frozen=True)
class MeshRegion:
    """A rectangular seed region inside one physical material.

    Regions describe meshing geometry and per-face structured settings, never material
    names or constitutive interfaces. Regions supplied by one policy must
    tile a rectangle. The backend creates their internal cuts and face labels
    while keeping one material object and one physical group.
    The settings select edge counts and their fallback seed size. Background
    size fields and exterior growth remain properties of the parent policy.
    """

    bounds: tuple[float, float, float, float]
    settings: ResolvedMeshPolicy

    def __post_init__(self):
        x0, y0, x1, y1 = self.bounds
        if not all(isfinite(v) for v in self.bounds) or x1 <= x0 or y1 <= y0:
            raise MeshPolicyError("MeshRegion bounds must describe a finite positive-area rectangle.")
        if self.settings.regions:
            raise MeshPolicyError("MeshRegion settings cannot contain nested seed regions.")


@runtime_checkable
class MeshPolicy(Protocol):
    """Protocol for policies owned by a material.

    Implementations resolve their settings against the material's existing
    ``mesh_size`` so legacy materials keep their current behavior by default.
    """

    def resolve(self, legacy_mesh_size: float) -> ResolvedMeshPolicy:
        """Return validated mesh settings in model units."""


@dataclass(frozen=True)
class MeshState:
    """Sampled accepted state supplied to a material's adaptive mesh policy.

    ``points`` has shape (dimension, samples), in model length units. Named
    ``fields`` contain values at those points (for example T, Bmag or mu_r);
    their names and tensor shapes are agreed by the caller and the policy.
    ``time`` is optional and uses the caller's time unit. Arrays are borrowed:
    policies must treat them as read-only. No solver or Gmsh object is needed.
    """

    points: np.ndarray
    fields: Mapping[str, object] = field(default_factory=dict)
    time: float | None = None

    def __post_init__(self):
        points = np.asarray(self.points, dtype=float)
        if points.ndim != 2 or not all(points.shape) or not np.all(np.isfinite(points)):
            raise MeshPolicyError("MeshState points must be a nonempty finite (dimension, samples) array.")
        object.__setattr__(self, "points", points)


@dataclass(frozen=True)
class MeshSizeTargets:
    """Axis-aligned full element widths, with the same shape as state.points.

    Targets are backend-independent requests, not a conforming mesh or an
    error estimate. A coordinator handles topology, rounding and remeshing.
    Optional diagnostics describe the policy's bands/fronts or other monitors.
    These are element widths, not distances between high-order FE nodes.
    """

    element_sizes: np.ndarray
    diagnostics: Mapping[str, object] = field(default_factory=dict)


@runtime_checkable
class StatefulMeshPolicy(MeshPolicy, Protocol):
    """Optional extension; existing resolve-only policies remain valid.

    Evaluation is explicitly invoked by the adaptive coordinator, never by
    Newton coefficient updates or the static Gmsh backend. The same object
    supplies seed settings through resolve() and physical targets through
    evaluate(). Neither method may alter the accepted solution.
    """

    def evaluate(self, state: MeshState) -> MeshSizeTargets:
        """Return directional element sizes for the supplied accepted state."""


@dataclass(frozen=True)
class ConstantMeshPolicy:
    """Constant material size with optional local refinement or structure."""

    mesh_size: float | None = None
    halo_factor: float = 10.0
    refinements: tuple[BoxRefinement, ...] = ()
    prefer_structured: bool = False
    structured: StructuredMeshPolicy | None = None
    regions: tuple[MeshRegion, ...] = field(default=(), kw_only=True)
    remesh_trigger: RemeshTrigger | None = field(default=None, kw_only=True)

    def resolve(self, legacy_mesh_size: float) -> ResolvedMeshPolicy:
        size = float(legacy_mesh_size if self.mesh_size is None else self.mesh_size)
        return ResolvedMeshPolicy(
            mesh_size=size,
            halo_factor=float(self.halo_factor),
            refinements=tuple(self.refinements),
            prefer_structured=bool(self.prefer_structured),
            structured=self.structured,
            regions=tuple(self.regions),
        )


@dataclass(frozen=True)
class GradedMeshPolicy(ConstantMeshPolicy):
    """Size growth dh/dd outside material boundaries, in consistent units.

    ``growth_rate=0.3`` grows a 1 mm target to 4 mm over 10 mm distance.
    Structured exterior edges use reconciled mean tangential node spacing.
    The inherited halo_factor is retained for API compatibility; growth_rate
    controls this policy's transition, rather than a far-size-dependent width.
    """

    growth_rate: float = 0.3

    def resolve(self, legacy_mesh_size: float) -> ResolvedMeshPolicy:
        return replace(super().resolve(legacy_mesh_size), growth_rate=float(self.growth_rate))


def resolve_mesh_policy(material, *, point=None) -> ResolvedMeshPolicy:
    """Resolve a material's optional policy, preserving the legacy default."""
    policy = getattr(material, "mesh_policy", None)
    if policy is None:
        policy = ConstantMeshPolicy()
    if not isinstance(policy, MeshPolicy):
        raise MeshPolicyError(
            f"Material '{material.material_name}' mesh_policy must implement resolve(legacy_mesh_size)."
        )
    resolved = policy.resolve(float(material.mesh_size))
    if not isinstance(resolved, ResolvedMeshPolicy):
        raise MeshPolicyError(
            f"Material '{material.material_name}' mesh policy returned {type(resolved).__name__}; "
            "expected ResolvedMeshPolicy."
        )
    return resolved if point is None else resolved.at(point)


def evaluate_mesh_policy(material, state: MeshState) -> MeshSizeTargets:
    """Evaluate material-owned size targets without constructing a mesh.

    Resolve-only policies fall back to their constant regional mesh_size,
    isotropically. Their static boxes/structured settings are still consumed
    separately by the Gmsh backend; this fallback does not sample those fields.
    """
    policy = getattr(material, "mesh_policy", None)
    if isinstance(policy, StatefulMeshPolicy):
        targets = policy.evaluate(state)
    else:
        size = resolve_mesh_policy(material).mesh_size
        targets = MeshSizeTargets(np.full(state.points.shape, size))
    if not isinstance(targets, MeshSizeTargets):
        raise MeshPolicyError("Stateful mesh policies must return MeshSizeTargets.")
    sizes = np.asarray(targets.element_sizes, dtype=float)
    if sizes.shape != state.points.shape or not np.all(np.isfinite(sizes) & (sizes > 0)):
        raise MeshPolicyError("Mesh size targets must be positive, finite and match state.points.")
    return replace(targets, element_sizes=sizes)


def evaluate_remesh_policy(material, assessment: RemeshAssessment) -> RemeshDecision:
    """Ask the material's optional trigger; never construct or accept a field.

    A resolve-only legacy policy without a trigger does not request remeshing.
    Custom triggers may implement the same ``decide(assessment)`` contract.
    """
    trigger = getattr(getattr(material, "mesh_policy", None), "remesh_trigger", None)
    if trigger is None:
        return RemeshDecision(False, "material has no remesh trigger")
    decision = trigger.decide(assessment)
    if not isinstance(decision, RemeshDecision):
        raise MeshPolicyError("Remesh triggers must return RemeshDecision.")
    return decision
