"""Stationary parallel plates: planar strip and axisymmetric circular plates.

Run from the repository with the installed package/dependencies:
    python -m examples.electrostatic.capacitor
All mesh coordinates and parameters below are SI; no files or GUI are needed.
"""

import json

import numpy as np
from skfem import MeshQuad

from scikit_femm.core import Boundary
from scikit_femm.physics.electrostatic import (
    ElectrostaticProblem, ElectrostaticMaterial, IsotropicPermittivityModel,
    ElectrostaticDirichletModel,
)
from scikit_femm.post import ElectrostaticPostprocessor


def build_capacitor(*, geomtype='planar', voltage=10.0, relative_permittivity=3.0,
                    width_or_radius=0.1, gap=0.01, depth=0.2, n=12):
    mesh = MeshQuad.init_tensor(np.linspace(0, width_or_radius, n+1), np.linspace(0, gap, n+1))
    mesh = mesh.with_subdomains({'dielectric': lambda x: np.ones(x.shape[1], dtype=bool)}).with_boundaries({
        'ground': lambda x: x[1] == 0, 'plate': lambda x: x[1] == gap,
    })
    problem = ElectrostaticProblem(mesh, geomtype=geomtype, depth=depth)
    problem.add_material(ElectrostaticMaterial('dielectric', constitutive_model=IsotropicPermittivityModel(relative_permittivity)))
    problem.add_boundary(Boundary('ground', ElectrostaticDirichletModel(0)))
    problem.add_boundary(Boundary('plate', ElectrostaticDirichletModel(voltage)))
    return problem


def main():
    for geometry in ('planar', 'axi'):
        result = build_capacitor(geomtype=geometry).solve()
        post = ElectrostaticPostprocessor(result)
        print(json.dumps({'geometry': geometry, 'capacitance_F': post.capacitance('plate', 'ground'),
            'energy_J': post.energy(), 'plate_charge_C': post.charge('plate'),
            'charge_balance_C': result.charge_balance,
            'scaled_free_residual': result.scaled_free_residual}))


if __name__ == '__main__':
    main()
