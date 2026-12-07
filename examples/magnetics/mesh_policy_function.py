"""A custom MeshPolicy defined by a Python h(x, y) function.

Run from the repository root:
    python -m examples.magnetics.mesh_policy_function

The same geometry is meshed with a simple policy and a function-based policy.
The PNG and Gmsh meshes are written to results/mesh-policy/.
"""

from dataclasses import dataclass, replace
from typing import Callable

import matplotlib.pyplot as plt
import numpy as np

from scikit_femm.materials import BoxRefinement, GradedMeshPolicy

from examples.magnetics.mesh_policy import OUTPUT, build_mesh, plot_mesh


@dataclass(frozen=True, kw_only=True)
class FunctionMeshPolicy(GradedMeshPolicy):
    """Sample a positive size function into the existing box-refinement API.

    h(x, y) and bounds use model units (metres in this example). The result
    is piecewise constant on sample boxes, not an exact continuous field.
    Increase samples to represent a more rapidly varying function.
    """

    size_function: Callable
    bounds: tuple
    samples: int = 21

    def resolve(self, legacy_mesh_size):
        base = super().resolve(legacy_mesh_size)
        x0, y0, x1, y1 = self.bounds
        xs = np.linspace(x0, x1, self.samples + 1)
        ys = np.linspace(y0, y1, self.samples + 1)

        # resolve() is the MeshPolicy contract. The standard mesher consumes
        # these boxes; the example does not call Gmsh's size-field API itself.
        boxes = tuple(
            BoxRefinement(
                bounds=(a, c, b, d),
                mesh_size=float(self.size_function((a + b) / 2, (c + d) / 2)),
            )
            for a, b in zip(xs[:-1], xs[1:])
            for c, d in zip(ys[:-1], ys[1:])
        )
        return replace(base, refinements=base.refinements + boxes)


def local_size(x, y):
    """Fine near (1.5, 0.5), gradually coarser farther away; lengths in m."""
    distance = np.hypot(x - 1.5, y - 0.5)
    return min(0.20, 0.02 + 0.8 * distance**2)


def main():
    simple = GradedMeshPolicy(mesh_size=0.20, growth_rate=0.5)
    functional = FunctionMeshPolicy(
        mesh_size=0.20,             # Background size; boxes can only refine it.
        growth_rate=0.5,
        bounds=(1, 0, 2, 1),        # Sample the function in the right rectangle.
        size_function=local_size,   # A lambda with the same signature also works.
    )

    fig, axes = plt.subplots(2, 1, figsize=(9, 8))
    for policy, ax, name, title in (
        (simple, axes[0], "simple_policy", "Constant regional targets"),
        (functional, axes[1], "function_policy", "Additional h(x, y) refinement"),
    ):
        problem = build_mesh(name, policy)
        plot_mesh(problem, ax, title)
    axes[1].plot(1.5, 0.5, "+", color="tab:red", markersize=10)
    fig.tight_layout()
    filename = OUTPUT / "mesh_policy_function.png"
    fig.savefig(filename, dpi=180)
    print(f"Comparison plot: {filename.resolve()}")
    plt.show()


if __name__ == "__main__":
    main()
