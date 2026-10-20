from scikit_femm.physics.thermal import *
from scikit_femm.solvers import *
import numpy as np

heat_problem = HeatProblem(
    skmesh=thermal_mesh,
    elemtype=ElementTriP1(),
    geomtype="axi",
    materials={
        "billet": HeatMaterial(
            material_name="billet",
            k=48.1,
            rho=7850.0,
            cp=481.06,
            q=0.0,
        ),
    },
    boundaries=thermal_boundaries,
    precision=1e-8,
)

heat_solver = Solver(
    heat_problem,
    times=np.linspace(0.0, 250.0, 251),
    initial_solution=np.full(Basis(heat_problem.skmesh, heat_problem.elemtype).N, 20.0),
)

T_solutions = heat_solver.solve()