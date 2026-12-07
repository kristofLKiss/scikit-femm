"""Two rectangles, two material-owned mesh sizes. No field solve is needed.

Run from the repository root:
    python -m examples.magnetics.mesh_policy

The PNG and Gmsh mesh are written to results/mesh-policy/.
"""

from math import pi
from pathlib import Path

import gmsh
import matplotlib.pyplot as plt

from scikit_femm.core import LengthUnit
from scikit_femm.geometry import Geometry, Line, Node
from scikit_femm.materials import GradedMeshPolicy
from scikit_femm.physics.magnetic import (
    LinearIsotropicModel,
    MagneticMaterial,
    MagneticProblem,
)


OUTPUT = Path("results/mesh-policy")


def build_mesh(name, right_policy):
    """Left rectangle: fine. Right rectangle: the supplied policy. Units: m."""
    OUTPUT.mkdir(parents=True, exist_ok=True)

    # A 2 x 1 rectangle, split by the vertical line x=1.
    points = [Node(0, 0), Node(1, 0), Node(2, 0),
              Node(2, 1), Node(1, 1), Node(0, 1)]
    geometry = Geometry()
    for i in range(6):
        geometry.add_line(Line(points[i], points[(i + 1) % 6]))
    geometry.add_line(Line(points[1], points[4]))

    problem = MagneticProblem(mesh_file=str(OUTPUT / f"{name}.msh"))
    problem.define_problem(0, LengthUnit.METERS, "planar")
    try:
        problem.create_gmsh_geometry(geometry, enclosing_bounds=(0, 0, 2, 1))
        gmsh.option.setNumber("General.Terminal", 0)

        # The physical law is identical: only the requested mesh sizes differ.
        # growth_rate controls how quickly the fine size grows outside a region.
        left = MagneticMaterial(
            "left", constitutive_model=LinearIsotropicModel(4e-7 * pi),
            mesh_policy=GradedMeshPolicy(mesh_size=0.05, growth_rate=0.5),
        )
        right = MagneticMaterial(
            "right", constitutive_model=LinearIsotropicModel(4e-7 * pi),
            mesh_policy=right_policy,
        )
        for material, x in ((left, 0.5), (right, 1.5)):
            problem.add_material(material)
            problem.define_block_label(Node(x, 0.5), material)

        problem.create_skfem_mesh(verbose=0, cell_type="triangle")
    finally:
        if gmsh.isInitialized():
            gmsh.finalize()

    for region, cells in problem.skmesh.subdomains.items():
        print(f"{name}: {region} = {len(cells)} triangles")
    return problem


def plot_mesh(problem, ax, title):
    mesh = problem.skmesh
    ax.triplot(mesh.p[0], mesh.p[1], mesh.t.T, color="0.25", linewidth=0.4)
    ax.axvline(1, color="tab:orange", linewidth=1.5)
    ax.set(xlabel="x [m]", ylabel="y [m]", title=title, xlim=(0, 2), ylim=(0, 1))
    ax.set_aspect("equal")


def main():
    # Change these numbers and rerun to see the material policy take effect.
    right_policy = GradedMeshPolicy(mesh_size=0.20, growth_rate=0.5)
    problem = build_mesh("mesh_policy", right_policy)
    fig, ax = plt.subplots(figsize=(9, 4))
    plot_mesh(problem, ax, "Material policies: left h=0.05 m, right h=0.20 m")
    fig.tight_layout()
    filename = OUTPUT / "mesh_policy.png"
    fig.savefig(filename, dpi=180)
    print(f"Mesh plot: {filename.resolve()}")
    plt.show()


if __name__ == "__main__":
    main()
