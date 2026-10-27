"""Material-owned controls for Gmsh element sizes and structured surfaces."""

from __future__ import annotations

from dataclasses import dataclass, replace
from math import isfinite
from typing import Protocol, runtime_checkable


class MeshPolicyError(ValueError):
    """Raised when material mesh policies cannot produce a conforming mesh."""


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


@runtime_checkable
class MeshPolicy(Protocol):
    """Protocol for policies owned by a material.

    Implementations resolve their settings against the material's existing
    ``mesh_size`` so legacy materials keep their current behavior by default.
    """

    def resolve(self, legacy_mesh_size: float) -> ResolvedMeshPolicy:
        """Return validated mesh settings in model units."""


@dataclass(frozen=True)
class ConstantMeshPolicy:
    """Constant material size with optional local refinement or structure."""

    mesh_size: float | None = None
    halo_factor: float = 10.0
    refinements: tuple[BoxRefinement, ...] = ()
    prefer_structured: bool = False
    structured: StructuredMeshPolicy | None = None

    def resolve(self, legacy_mesh_size: float) -> ResolvedMeshPolicy:
        size = float(legacy_mesh_size if self.mesh_size is None else self.mesh_size)
        return ResolvedMeshPolicy(
            mesh_size=size,
            halo_factor=float(self.halo_factor),
            refinements=tuple(self.refinements),
            prefer_structured=bool(self.prefer_structured),
            structured=self.structured,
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


def resolve_mesh_policy(material) -> ResolvedMeshPolicy:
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
    return resolved
