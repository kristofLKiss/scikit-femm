"""Exercise the installed wheel without importing the working tree."""

import argparse
from importlib.metadata import version
from pathlib import Path
import json

import numpy as np
import gmsh
from skfem import MeshTri
import scikit_femm
from scikit_femm.core import Boundary
from scikit_femm.materials import Material
from scikit_femm.physics.magnetic import MagneticMaterial
from scikit_femm.physics.thermal import HeatMaterial
from scikit_femm.physics.electrostatic import (
    EQSProblem, EQSMaterial, LinearEQSModel, EPSILON_0, ElectrostaticDirichletModel,
)
from scikit_femm.post import EQSPostprocessor
from scikit_femm.benchmarks.team36 import TEAM36_RHOEL_OHM_M


parser = argparse.ArgumentParser()
parser.add_argument('--package-root', type=Path)
args = parser.parse_args()
location = Path(scikit_femm.__file__).resolve()
if args.package_root is not None:
    assert location.is_relative_to(args.package_root.resolve()), str(location)
else:
    assert 'site-packages' in location.parts, str(location)
assert issubclass(MagneticMaterial, Material) and issubclass(HeatMaterial, Material)
assert not (location.parent/'legacy').exists()
assert TEAM36_RHOEL_OHM_M[7] == 9.50e-6
mesh = MeshTri.init_tensor(np.linspace(0, 1, 4), np.linspace(0, 1, 4))
mesh = mesh.with_subdomains({'solid': lambda x: np.ones(x.shape[1], bool)})
mesh = mesh.with_boundaries({'left': lambda x: x[0] == 0, 'right': lambda x: x[0] == 1})
problem = EQSProblem(mesh)
problem.add_material(EQSMaterial('solid', constitutive_model=LinearEQSModel(4, EPSILON_0)))
problem.add_boundary(Boundary('left', ElectrostaticDirichletModel(0)))
problem.add_boundary(Boundary('right', ElectrostaticDirichletModel(1)))
result = problem.solve_frequency(3)
assert np.max(abs(result.potential-result.system.basis.doflocs[0])) < 1e-12
assert abs(EQSPostprocessor(result).power_balance()['residual']) < 1e-23
gmsh.initialize()
gmsh.finalize()
print(json.dumps(dict(package=str(location), versions={name: version(name) for name in
    ('scikit-femm', 'numpy', 'scipy', 'scikit-fem', 'meshio')}, gmsh=gmsh.__version__,
    residual=result.scaled_free_residual), indent=2))
