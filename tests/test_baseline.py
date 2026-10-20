"""Small executable checks that anchor the dependency and FEM baseline.

These tests intentionally use tiny in-memory meshes.  They do not generate
files or launch a GUI.  The analytical patch case characterizes scikit-fem's
linear scalar assembly and solve path; domain-model checks exercise public
objects that are already consumed by the examples.
"""

import numpy as np
import pytest
from skfem import Basis, BilinearForm, ElementTriP1, MeshTri, asm, condense, solve
from skfem.helpers import dot, grad

from Project.src.circuits import CurrentSource, FieldCircuit, VoltageSource
from Project.src.general import AnalysisDomain, LengthUnit
from Project.src.heat import ConstantThermalModel, heat_stiffness_planar


@BilinearForm
def _unit_diffusion(u, v, w):
    return dot(grad(u), grad(v))


@pytest.mark.baseline
def test_linear_triangular_patch_has_exact_unit_gradient():
    """A linear Dirichlet field is exactly represented by P1 triangles."""
    mesh = MeshTri.init_tensor(np.linspace(0.0, 1.0, 5), np.linspace(0.0, 1.0, 5))
    basis = Basis(mesh, ElementTriP1())
    stiffness = asm(_unit_diffusion, basis)
    boundary = basis.get_dofs().all()
    prescribed = np.zeros(basis.N)
    prescribed[boundary] = mesh.p[0, boundary]
    solution = solve(*condense(stiffness, np.zeros(basis.N), x=prescribed, D=boundary))

    assert np.max(np.abs(solution - basis.doflocs[0])) < 1.0e-12
    energy = float(solution @ (stiffness @ solution))
    assert energy == pytest.approx(1.0, rel=1.0e-12, abs=1.0e-12)


@pytest.mark.baseline
def test_runtime_circuit_sources_and_field_port_sign_convention():
    source = CurrentSource(name="coil-current", value=[2.0, 3.0])
    assert source.value_at(step_index=1, step_value=0.25) == pytest.approx(3.0)

    voltage = VoltageSource(name="terminal-voltage", value=12.0)
    port = FieldCircuit(name="coil", source=voltage, length=0.4, orientation=1.0)
    assert port.imposed_gradV() == pytest.approx(-30.0)
    assert AnalysisDomain.TIME.value == 1
    assert LengthUnit.METERS.value == "meters"


@pytest.mark.baseline
def test_production_planar_heat_form_reproduces_linear_bar_energy():
    """The thermal weak form gives k*depth for the exact field u=x."""
    mesh = MeshTri.init_tensor(np.linspace(0.0, 1.0, 5), np.linspace(0.0, 1.0, 5))
    basis = Basis(mesh, ElementTriP1())
    k = 7.5
    stiffness = asm(BilinearForm(heat_stiffness_planar), basis, k=k, depth=1.0)
    boundary = basis.get_dofs().all()
    prescribed = np.zeros(basis.N)
    prescribed[boundary] = mesh.p[0, boundary]
    solution = solve(*condense(stiffness, np.zeros(basis.N), x=prescribed, D=boundary))

    assert np.max(np.abs(solution - basis.doflocs[0])) < 1.0e-12
    assert float(solution @ (stiffness @ solution)) == pytest.approx(k, rel=1.0e-12)

    material = ConstantThermalModel(k=k, rho=3.0, cp=4.0)
    np.testing.assert_allclose(material.conductivity(n_elements=2), [k, k])
    np.testing.assert_allclose(material.density(n_elements=2), [3.0, 3.0])
    np.testing.assert_allclose(material.heat_capacity(n_elements=2), [4.0, 4.0])
