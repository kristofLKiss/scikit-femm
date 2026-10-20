"""Homogeneous leaky capacitor: harmonic admittance and BE discharge, in SI."""

import numpy as np
from skfem import MeshTri, Basis

from scikit_femm.core import Boundary
from scikit_femm.physics.electrostatic import (
    EPSILON_0, EQSProblem, EQSMaterial, LinearEQSModel,
    ElectrostaticDirichletModel, EQSFloatingConductorModel,
)
from scikit_femm.post import EQSPostprocessor


def run():
    mesh = MeshTri.init_tensor(np.linspace(0, .01, 5), np.linspace(0, .02, 5))
    mesh = mesh.with_subdomains({'dielectric': lambda x: np.ones(x.shape[1], bool)}).with_boundaries({
        'ground': lambda x: x[0] == 0, 'electrode': lambda x: x[0] == .01})
    problem = EQSProblem(mesh, depth=.1)
    problem.add_material(EQSMaterial('dielectric', constitutive_model=LinearEQSModel(4, 2*EPSILON_0)))
    problem.add_boundary(Boundary('ground', ElectrostaticDirichletModel(0)))
    problem.add_boundary(Boundary('electrode', ElectrostaticDirichletModel(10)))
    harmonic = problem.solve_frequency(omega=3)
    post = EQSPostprocessor(harmonic)
    print('Harmonic current [A]:', post.conductor_current('electrode'))
    print('Separated losses [W]:', post.losses())
    print('Complex power residual [VA]:', post.power_balance()['residual'])
    problem.boundaries['electrode'] = Boundary('electrode', EQSFloatingConductorModel(0))
    initial = 10*Basis(mesh, problem.elemtype).doflocs[0]/.01
    history = problem.solve_transient(np.linspace(0, 2, 21), initial)
    final = history.steps[-1]
    print('Discharge V at t=2 s:', final.conductor_potentials['electrode'])
    print('BE energy balance [W]:', EQSPostprocessor(final).power_balance()['residual'])
    return harmonic, history


if __name__ == '__main__':
    run()
