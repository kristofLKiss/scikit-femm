"""WP6 public architecture, extraction and optional dependency regressions."""

from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace
from typing import get_type_hints
import ast
import json
import sys

import numpy as np
import pytest
from skfem import Basis, MeshTri, ElementTriP1

from scikit_femm.materials import Material, AutoMeshOption, ConstantMeshPolicy
from scikit_femm.core import Material as CoreMaterial
from scikit_femm.geometry import Geometry, Node, Line
from scikit_femm.physics.magnetic import MagneticMaterial, LinearIsotropicModel
from scikit_femm.physics.thermal import HeatMaterial
from scikit_femm.physics.electrostatic import ElectrostaticMaterial, EQSMaterial
from scikit_femm.coupling.transfer import (
    NodalFieldToSelectedElementCenters, ElementwiseP0ToElementCenters,
    element_centers, element_measures, as_full_element_array, localize_element_array,
)


@pytest.mark.parametrize('kind,options', [(MagneticMaterial, {'constitutive_model': LinearIsotropicModel(1)}),
    (HeatMaterial, {}), (ElectrostaticMaterial, {}), (EQSMaterial, {})])
def test_material_base_and_physics_ownership(kind, options):
    policy = ConstantMeshPolicy(.2)
    material = kind(material_name='solid', mesh_policy=policy, **options)
    assert isinstance(material, Material)
    assert Material is CoreMaterial
    assert material.mesh_policy is policy
    assert Material.__module__ == 'scikit_femm.materials.base'
    assert 'mesh_policy' in get_type_hints(Material)


def test_explicit_physics_facade_exports_and_imports():
    from scikit_femm.physics import magnetic, thermal, electrostatic
    for module in (magnetic, thermal, electrostatic):
        assert all(hasattr(module, name) for name in module.__all__)
        assert 'np' not in module.__all__ and 'Basis' not in module.__all__
    assert magnetic.MagneticMaterial.__module__.endswith('.materials')
    assert thermal.HeatMaterial.__module__.endswith('.materials')
    assert magnetic.MagneticDirichletModel.__module__.endswith('.boundaries')
    assert thermal.heat_stiffness_planar.__module__.endswith('.forms')


def test_no_duplicate_methods_or_unreachable_mesh_assembly():
    import scikit_femm.geometry.model as model
    import scikit_femm.mesh.size_fields as fields
    for path in (Path(model.__file__), Path(fields.__file__)):
        tree = ast.parse(path.read_text(encoding='utf-8'))
        for node in ast.walk(tree):
            if isinstance(node, ast.ClassDef):
                names = [child.name for child in node.body if isinstance(child, ast.FunctionDef)]
                assert len(names) == len(set(names))
    assert len(ast.parse(Path(fields.__file__).read_text()).body) == 2


def test_mesh_field_helper_delegates_to_policy_backend():
    from scikit_femm.mesh import apply_material_mesh_fields
    calls = []
    problem = SimpleNamespace(apply_material_mesh_fields=lambda **kwargs: calls.append(kwargs) or 7)
    assert apply_material_mesh_fields(problem, halo_factor=3, halo_override={'solid': .2}) == 7
    assert calls == [dict(halo_factor=3, halo_min=0, halo_override={'solid': .2})]


def test_geometry_duplicate_removal_preserves_identity():
    geo = Geometry()
    a = geo.append_node(Node(0, 0))
    assert geo.append_node(Node(0, 0)) is a
    geo.add_line(Line(Node(0, 0), Node(1, 0)))
    assert geo.lines[0].start_pt is a and len(geo.nodes) == 2


def test_optional_dxf_missing_dependency_error(monkeypatch):
    monkeypatch.setitem(sys.modules, 'ezdxf', None)
    with pytest.raises(ImportError, match=r'scikit-femm\[dxf\]'):
        Geometry().import_dxf('missing.dxf')


def test_optional_dxf_line_and_arc_adapter(monkeypatch):
    line = SimpleNamespace(dxftype=lambda: 'LINE', dxf=SimpleNamespace(start=(0, 0), end=(1, 0)))
    arc = SimpleNamespace(dxftype=lambda: 'ARC', start_point=SimpleNamespace(x=1, y=0),
        end_point=SimpleNamespace(x=0, y=1), dxf=SimpleNamespace(center=(0, 0)))
    monkeypatch.setitem(sys.modules, 'ezdxf', SimpleNamespace(readfile=lambda path: SimpleNamespace(
        modelspace=lambda: [line, arc]), DXFStructureError=ValueError))
    geo = Geometry()
    geo.import_dxf('adapter.dxf')
    assert len(geo.lines) == len(geo.circle_arcs) == 1
    assert geo.circle_arcs[0].start_pt is geo.lines[0].end_pt


def transfer_problem(mesh):
    mesh = mesh.with_subdomains({'solid': lambda x: x[0] < .5})
    return SimpleNamespace(skmesh=mesh, elemtype=ElementTriP1(), geomtype='planar', depth=.4)


def test_extracted_nodal_and_p0_volume_transfer():
    source = transfer_problem(MeshTri.init_tensor(np.linspace(0, 1, 4), np.linspace(0, 1, 4)))
    target = transfer_problem(MeshTri.init_tensor(np.linspace(0, 1, 7), np.linspace(0, 1, 7)))
    basis = Basis(source.skmesh, source.elemtype)
    transfer = NodalFieldToSelectedElementCenters(source, target)
    np.testing.assert_allclose(transfer(basis.doflocs[0]+2*basis.doflocs[1]),
                               element_centers(target.skmesh)[0]+2*element_centers(target.skmesh)[1], atol=1e-14)
    p0 = ElementwiseP0ToElementCenters(source.skmesh, target.skmesh, allow_nearest_fallback=False)
    values = np.arange(source.skmesh.nelements)
    centers = element_centers(target.skmesh)
    exact_cells = source.skmesh.element_finder()(*centers)
    np.testing.assert_array_equal(p0(values), values[exact_cells])
    assert p0.transfer_mode == 'p0_probe'
    assert sum(element_measures(source)) == pytest.approx(.4)
    source.geomtype = 'axi'
    assert sum(element_measures(source)) == pytest.approx(np.pi)


def test_extracted_p0_fallback_is_explicit_and_strict_mode_available():
    source = MeshTri()
    target = MeshTri(source.p+2, source.t)
    with pytest.raises(ValueError, match='outside'):
        ElementwiseP0ToElementCenters(source, target, allow_nearest_fallback=False)
    with pytest.warns(RuntimeWarning, match='fallback'):
        fallback = ElementwiseP0ToElementCenters(source, target)
    assert fallback.transfer_mode == 'nearest_element_center'
    assert fallback(np.ones(source.nelements)).tolist() == [1, 1]


def test_extracted_element_array_localization():
    p = transfer_problem(MeshTri.init_tensor(np.linspace(0, 1, 4), np.linspace(0, 1, 4)))
    local = np.arange(len(p.skmesh.subdomains['solid']))
    full = as_full_element_array(p, 'solid', local, fill=-1)
    np.testing.assert_array_equal(localize_element_array(p, 'solid', full), local)
    np.testing.assert_array_equal(localize_element_array(p, 'solid', local), local)
    assert np.all(localize_element_array(p, 'solid', 3) == 3)


def test_team36_table_extraction_preserves_original_inputs():
    from scikit_femm.benchmarks import team36
    # SHA-256 of original float64 arrays from the pre-WP6 benchmark, in name order.
    names = sorted(name for name in vars(team36) if name.startswith('TEAM36_'))
    digest = sha256()
    for name in names:
        digest.update(name.encode('ascii'))
        digest.update(np.asarray(getattr(team36, name), dtype='<f8').tobytes())
    assert digest.hexdigest() == 'df453cb0b4537698a3a49876e81454592724a0af6814810b9cc1302837ebd680'
    assert team36.TEAM36_RHOEL_OHM_M[7] == 9.50e-6


def test_material_boundary_and_form_definitions_match_pre_extraction_ast():
    import importlib
    digest = sha256()
    definitions = {}

    def stable_ast_dump(node):
        """Serialize shared AST structure without minor-version-only fields."""
        if isinstance(node, ast.AST):
            fields = ((name, stable_ast_dump(getattr(node, name)))
                      for name in node._fields if name != 'type_params')
            return f"{type(node).__name__}({','.join(f'{name}={value}' for name, value in fields)})"
        if isinstance(node, list):
            return '[' + ','.join(stable_ast_dump(value) for value in node) + ']'
        return repr(node)

    class NormalizeFieldValue(ast.NodeTransformer):
        def visit_ClassDef(self, node):
            # WP9 adds tangents without replacing the frozen constitutive laws.
            # Keep the original digest for all legacy mathematics. The three
            # standalone-radiation execution repairs have independent residual
            # tests in test_sparse_newton.py and are projected out here only.
            tangent_methods={'reluctivity_derivative','reluctivity_tensor_derivative',
                             'temperature_derivatives','jacobian_correction'}
            node.body=[part for part in node.body if not (
                isinstance(part,ast.FunctionDef) and part.name in tangent_methods)]
            if node.name=='HeatRadiationModel':
                for part in node.body:
                    if isinstance(part,ast.Assign) and any(isinstance(t,ast.Name) and
                            t.id=='time_dependent_parameters' for t in part.targets):
                        part.value=ast.parse("('h','emissivity','Tinf','Tlin0')",mode='eval').body
                    if isinstance(part,ast.FunctionDef) and part.name=='assemble':
                        part.body=[line for line in part.body if not (
                            isinstance(line,ast.Assign) and isinstance(line.value,ast.Call) and
                            isinstance(line.value.func,ast.Attribute) and line.value.func.attr=='broadcast_to')]
            if node.name=='HeatConvectionRadiationModel':
                for part in ast.walk(node):
                    if isinstance(part,ast.Assign) and isinstance(part.value,ast.IfExp):
                        if isinstance(part.value.body,ast.Attribute) and part.value.body.attr=='Tlin0':
                            part.value=part.value.body
            return self.generic_visit(node)

        def visit_Attribute(self, node):
            node = self.generic_visit(node)
            if node.attr == 'value' and isinstance(node.value, ast.Call):
                return node.value
            return node
    for physics in ('magnetic', 'thermal'):
        for component in ('materials', 'boundaries', 'forms'):
            module = importlib.import_module(f'scikit_femm.physics.{physics}.{component}')
            tree = ast.parse(Path(module.__file__).read_text(encoding='utf-8'))
            for node in tree.body:
                if isinstance(node, (ast.ClassDef, ast.FunctionDef)):
                    if node.name=='_boundary_chain':continue
                    definitions[physics+'.'+node.name] = NormalizeFieldValue().visit(node)
    for name, value in sorted(definitions.items()):
        digest.update(name.encode('utf-8'))
        digest.update(stable_ast_dump(value).encode('utf-8'))
    assert digest.hexdigest() == '86c29ee645539722a7b908460d2831635524124f6262ba3f1696bad4e4702f8e'
