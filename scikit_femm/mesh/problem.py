"""
The goal of this module is to write out the given geometry into a FEMM's lua
script.  The code generated one snapshot from the created model, which can be
run during the Optimization.

The original FEMM code has separate scripting commands for the geometry
generation in different subfields

"""
import csv
import math
import time
from email.policy import default
from pickletools import float8

import gmsh
import meshio
# from fontTools.merge.util import first
from skfem.io import from_meshio
from copy import copy
from enum import Enum
from math import asin, degrees
from pathlib import Path
from string import Template
from typing import Union
from collections import defaultdict
from typing import List, Tuple, Any
import numpy as np
from scipy.sparse import bmat, csr_matrix
from numpy.ma.core import empty_like, equal
from numpy.matlib import empty
from ..geometry.primitives import Geometry, Node, Line, CircleArc
from ..coupling.circuits import FieldCircuit, CircuitNetwork, SourceKind
from ..core.general import Material, AutoMeshOption, Boundary, LengthUnit, FemmFields, AnalysisDomain
from skfem import *
import matplotlib.pyplot as plt

## ---------------------------------- GEOMETRY CLASSES------------------------------------------------------------- ##
from ..geometry.entities import skfem_arc, skfem_blocklabel, skfem_node, skfem_segment
from .gmsh_geometry import GmshGeometryMixin
from .tags import PhysicalTagMixin
from .unstructured import UnstructuredMeshMixin
from .transfinite import TransfiniteMeshMixin

##----------------------------------- PROBLEM --------------------------------------------------------------------- ##
class skFemProblem(GmshGeometryMixin, PhysicalTagMixin, UnstructuredMeshMixin, TransfiniteMeshMixin):
    """Our main class that contains everything that is needed for calculation. Settings, geometry, materials,
    boundary conditions, mesh, postprocessing requests and results. Most of the things are TBI"""

    def __init__(self, out_file="fem_data.csv",mesh_file="mesh.msh"):
        self.field = None
        self.geometry = []
        self.domain = AnalysisDomain.FREQUENCY
        self.dtype = None
        self.out_file = out_file
        self.unit = 1
        self.integral_counter = 0
        self.mesh_file = mesh_file
        self.mesh_location = 0
        self.skmesh = None
        self.node_file = "node.csv"
        self.node_nr = "node_nr"
        self.element_nr = "element_nr"
        self.gmsh_initialised = False
        self.geomtype = "planar"
        self.frequency = 0 # frequency is 0 if otherwise not defined
        self.omega = 0 # frequency is 0 if otherwise not defined
        self.depth  = 1 # depth in the 3rd dimension. only makes sense for 2D planar
        ### Geometry element dictionary as reported by gmsh api
        self.nodes = {} #unique keys can be uuids or ints
        self.lines = {} #unique keys are exclusively ints
        self.arcs = {} #unique keys are exclusively ints
        self.blocklabels = {} #unique keys can be uuids or ints
        self.faces = {}
        ### Material properties
        self.materials = {} # a dictionary that contains elements of Material class. Key is Material.material_name
        self.circuits = {} # MagneticCircuit objects keyed by circuit name
        self.circuit_terms = None
        self.circuit_solution = {}
        self.circuit_gradV = {}
        self.bhcurves = {}
        self.Klinearproblem = True
        self.Mlinearproblem = True
        self.K_linear = None
        self.K_nonlinear = None
        self.M_linear = None
        self.M_nonlinear = None
        self.M_total = None
        self.rhs_total = None
        self.static_assembled = False
        self.fields = {} # fields that are required by material models.
        ### Boundaries
        self.boundaries = {}
        ### FE-Element type
        self.elemtype = None
        ### Solution parameters
        self.material_runtime = {} # Current material properties
        self.boundary_runtime = {} # Current boundary properties
        ### Post processing
        self.nodal_coords = []
        self.element_coords = []
        ### Selection
        self.selectedlabels = []
        self.selected0d = []
        self.selected1d = [] # due to gmsh: a distinction between dimensionality is inherent, a selection must be accordingly separated
        self.selected2d = []
        self.selectedgroup = [] # What is this used for?
    def _requires_complex(self):
        domain = AnalysisDomain(self.domain)

        if domain == AnalysisDomain.TIME:
            return False

        if domain == AnalysisDomain.FREQUENCY:
            return abs(getattr(self, "omega", 0.0)) > 1e-15

        if domain == AnalysisDomain.SWEEP:
            return True

     ## ------------------------------------ GEOMETRY STUFF --------------------------------------------------------- ##
    # Strongly intertwined with gmsh as of now...
    def delete_selected(self):
        """Delete all selected objects"""
        if self.selected0d:
            self.delete_selected_nodes()
        if self.selected1d:
            self.delete_selected_segments()
            self.delete_selected_arc_segments()
        if self.selectedlabels:
            self.delete_selected_labels()
        return
    def delete_selected_nodes(self):
        """Delete all selected nodes"""
        entities_to_remove = []
        for key in self.selected0d:
            node = self.nodes.get(key)
            if node:
                entities_to_remove.append((0, node.map2gmsh)) #collect entities
        if entities_to_remove:
            gmsh.model.removeEntities(entities_to_remove) # single API call
            for key in self.selected0d:  # another loop may not be the best for runtime, but safer if removeEntities fails.
                node = self.nodes.get(key)
                if node:
                    del self.nodes[key]
            self.selected0d.clear()
        return
    def delete_selected_labels(self):
        for key in list(self.selectedlabels):
            if key in self.blocklabels:
                del self.blocklabels[key]
        self.selectedlabels.clear()
        return
    def delete_selected_segments(self):
        """Delete all selected line segments"""
        entities_to_remove = []
        removed_indices = []
        for index,key in enumerate(self.selected1d):
            segment = self.lines.get(key)
            if segment:
                entities_to_remove.append((1, key)) #collect entities
                removed_indices.append(index)

        if entities_to_remove:
            gmsh.model.removeEntities(entities_to_remove) # single API call
            for index in sorted(removed_indices,reverse=True):  # another loop may not be the best for runtime, but safer if removeEntities fails.
                    del self.lines[self.selected1d[index]]
                    del self.selected1d[index]
        return
    def delete_selected_arc_segments(self):
        """Delete all selected arc segments"""
        entities_to_remove = []
        removed_indices = []
        for index,key in enumerate(self.selected1d):
            segment = self.arcs.get(key)
            if segment:
                entities_to_remove.append((1, key)) #collect entities
                removed_indices.append(index)

        if entities_to_remove:
            gmsh.model.removeEntities(entities_to_remove) # single API call
            for index in sorted(removed_indices,reverse=True):  # another loop may not be the best for runtime, but safer if removeEntities fails.
                    del self.arcs[self.selected1d[index]]
                    del self.selected1d[index]
        return
    def clear_selected(self):
        """Clears all selected nodes, blocks, segments, and arc segments."""
        self.selectedlabels.clear()
        self.selected1d.clear()
        self.selected0d.clear()
        self.selectedgroup.clear()
    def select_segment(self, *args):
        """
        Select a segment by:
        - ID (int)
        - Node object of its selection point
        - (x, y) coordinates of its selection point
        Returns ID and adds it to current selection.
        """
        if len(args) == 1:
            arg = args[0]
            # If type is int → ID
            if isinstance(arg, int):
                if arg in self.lines:
                    self.selected1d.append(arg)
                    return arg
                else:
                    raise KeyError(f"Segment with ID {arg} not found.")
            # If type is Node -> get x and y
            elif hasattr(arg, "x") and hasattr(arg, "y"):
                x, y = arg.x, arg.y
            else:
                raise TypeError("Single argument must be int (ID) or Node object.")
        elif len(args) == 2:
            x, y = args
            if not (isinstance(x, (int, float)) and isinstance(y, (int, float))): # x and y must be numbers
                raise TypeError("Two arguments must be numeric (x, y).")
        else:
            raise ValueError("Invalid number of arguments. Use ID, Node, or (x, y).")

        # Got x,y -> get nearest selection point
        closest_id = None
        min_dist = float("inf")
        for ln_id, seg in self.lines.items():
            dist = seg.distance_to_point(x, y)
            if dist < 1e-6:  # If we are reasonably near...
                self.selected1d.append(ln_id)
                return ln_id
            if dist < min_dist: #We still get nearer by each step
                min_dist = dist
                closest_id = ln_id
        if closest_id is not None: # We *will* eventually find a nearby segment...
            self.selected1d.append(closest_id)
            return closest_id
        else: #unless it does  not exist at all..
            raise ValueError("No segments found.")
    def select_arc_segment(self, *args):
        """
        Select an arc segment by:
        - ID (int)
        - Node object of its selection point
        - (x, y) coordinates of its selection point
        Returns ID and adds it to current selection.
        """
        if len(args) == 1:
            arg = args[0]
            # If type is int → ID
            if isinstance(arg, int):
                if arg in self.arcs:
                    self.selected1d.append(arg)
                    return arg
                else:
                    raise KeyError(f"Arc segment with ID {arg} not found.")
            # If type is Node -> get x and y
            elif hasattr(arg, "x") and hasattr(arg, "y"):
                x, y = arg.x, arg.y
            else:
                raise TypeError("Single argument must be int (ID) or Node object.")
        elif len(args) == 2:
            x, y = args
            if not (isinstance(x, (int, float)) and isinstance(y, (int, float))): # x and y must be numbers
                raise TypeError("Two arguments must be numeric (x, y).")
        else:
            raise ValueError("Invalid number of arguments. Use ID, Node, or (x, y).")

        # Got x,y -> get nearest selection point
        point_node = Node(x,y)
        closest_id = None
        min_dist = float("inf")
        for arc_id, arc in self.arcs.items():
            dist = arc.center_pt.distance_to(point_node)
            if dist < 1e-6:  # If we are reasonably near...
                self.selected1d.append(arc_id)
                return arc_id
            if dist < min_dist: #We still get nearer by each step
                min_dist = dist
                closest_id = arc_id
        if closest_id is not None: # We *will* eventually find a nearby segment...
            self.selected1d.append(closest_id)
            return closest_id
        else: #unless it does  not exist at all..
            raise ValueError("No arc segments found.")
    def select_node(self, *args):
        """
                Select a point by:
                - ID (int)
                - (x, y) coordinates of its selection point
                Returns ID and adds it to current selection.
                """
        if len(args) == 1:
            arg = args[0]
            # If type is int → ID
            if isinstance(arg, int):
                if arg in self.nodes:
                    self.selected0d.append(arg)
                    return arg
                else:
                    raise KeyError(f"Point with ID {arg} not found.")
            # If type is Node -> get x and y
            elif hasattr(arg, "x") and hasattr(arg, "y"):
                x, y = arg.x, arg.y
            else:
                raise TypeError("Single argument must be int (ID) or Node object.")
        elif len(args) == 2:
            x, y = args
            if not (isinstance(x, (int, float)) and isinstance(y, (int, float))):  # x and y must be numbers
                raise TypeError("Two arguments must be numeric (x, y).")
        else:
            raise ValueError("Invalid number of arguments. Use ID, Node, or (x, y).")

        # Got x,y -> get nearest selection point
        point_node = Node(x, y)
        closest_id = None
        min_dist = float("inf")
        for node_id,node in self.nodes.items():
            dist = node.distance_to(point_node)
            if dist < 1e-6:  # If we are reasonably near...
                self.selected0d.append(node_id)
                return node_id
            if dist < min_dist:  # We still get nearer by each step
                min_dist = dist
                closest_id = node_id
        if closest_id is not None:  # We *will* eventually find a nearby segment...
            self.selected0d.append(closest_id)
            return closest_id
        else:  # unless it does  not exist at all..
            raise ValueError("No nodes found.")
    def select_label(self, *args):
        """
                Select a point by:
                - ID (int)
                - (x, y) coordinates of its selection point
                Returns ID and adds it to current selection.
                """
        if len(args) == 1:
            arg = args[0]
            # If type is int → ID
            if isinstance(arg, int):
                if arg in self.blocklabels:
                    self.selectedlabels.append(arg)
                    return arg
                else:
                    raise KeyError(f"Point with ID {arg} not found.")
            # If type is Node -> get x and y
            elif hasattr(arg, "x") and hasattr(arg, "y"):
                x, y = arg.x, arg.y
            else:
                raise TypeError("Single argument must be int (ID) or Node object.")
        elif len(args) == 2:
            x, y = args
            if not (isinstance(x, (int, float)) and isinstance(y, (int, float))):  # x and y must be numbers
                raise TypeError("Two arguments must be numeric (x, y).")
        else:
            raise ValueError("Invalid number of arguments. Use ID, Node, or (x, y).")

        # Got x,y -> get nearest selection point
        point_node = Node(x, y)
        closest_id = None
        min_dist = float("inf")
        for node_id,node in self.blocklabels.items():
            dist = node.distance_to(point_node)
            if dist < 1e-6:  # If we are reasonably near...
                self.selectedlabels.append(node_id)
                return node_id
            if dist < min_dist:  # We still get nearer by each step
                min_dist = dist
                closest_id = node_id
        if closest_id is not None:  # We *will* eventually find a nearby segment...
            self.selectedlabels.append(closest_id)
            return closest_id
        else:  # unless it does  not exist at all..
            raise ValueError("No nodes found.")
    def select_group(self, n):
        """
        Select the n-th group of nodes, segments, arc segments, and block labels.
        """
        self.selectedgroup = n
        return self.selectedgroup
    def select_circle(self, x, y, R, editmode):
        """
        Select circle selects objects within a circle of radius R centered
        at(x, y).If only x, y, and R paramters are given, the current edit mode
        is used.If the editmode parameter is used, 0 denotes nodes, 2 denotes
        block labels, 2 denotes segments, 3 denotes arcs, and 4 specifies that
        all entity types are to be selected.
        """
        Rsq = R**2
        if editmode == 0 or editmode==4:
            for node_key in self.nodes:
                if (self.nodes[node_key].x-x)**2+(self.nodes[node_key].y-y)**2<=Rsq:
                    self.selected0d.append(node_key)
        if editmode == 1 or editmode==4:
            for label_key in self.blocklabels:
                if (self.blocklabels[label_key].x-x)**2+(self.blocklabels[label_key].y-y)**2<=Rsq:
                    self.selectedlabels.append(label_key)
        if editmode ==2 or editmode==4:
            for line_id in self.lines:
                if (((self.lines[line_id].end_pt.x-x)**2+(self.lines[line_id].end_pt.y-y)**2<=Rsq)
                    and
                    ((self.lines[line_id].start_pt.x - x) ** 2 + (self.lines[line_id].start_pt.y - y) ** 2 <= Rsq)):
                    self.selected1d.append(line_id)
        if editmode ==3 or editmode==4:
            for arc_id in self.arcs:
                if (((self.arcs[arc_id].end_pt.x-x)**2+(self.arcs[arc_id].end_pt.y-y)**2<=Rsq)
                    and
                    ((self.arcs[arc_id].center_pt.x - x) ** 2 + (self.arcs[arc_id].center_pt.y - y) ** 2 <= Rsq)
                    and
                    ((self.arcs[arc_id].start_pt.x - x) ** 2 + (self.arcs[arc_id].start_pt.y - y) ** 2 <= Rsq)):
                    self.selected1d.append(arc_id)
    def select_rectangle(self, x1, y1, x2, y2, editmode):
        """
        This command selects objects within a rectangle definedby points (x1,y1) and (x2,y2).
        If no editmode parameter is supplied, the current edit mode isused. If the editmode parameter is used,
        0 denotes nodes, 2 denotes block labels, 2 denotessegments, 3 denotes arcs, and 4 specifies that all
        entity types are to be selected.
        """
        if editmode == 0 or editmode == 4:
            for node_key in self.nodes:
                nx, ny = self.nodes[node_key].x, self.nodes[node_key].y
                if x1 <= nx <= x2 and y1 <= ny <= y2:
                    self.selected0d.append(node_key)

        if editmode == 1 or editmode == 4:
            for label_key in self.blocklabels:
                lx, ly = self.blocklabels[label_key].x, self.blocklabels[label_key].y
                if x1 <= lx <= x2 and y1 <= ly <= y2:
                    self.selectedlabels.append(label_key)

        if editmode == 2 or editmode == 4:
            for line_id in self.lines:
                sx, sy = self.lines[line_id].start_pt.x, self.lines[line_id].start_pt.y
                ex, ey = self.lines[line_id].end_pt.x, self.lines[line_id].end_pt.y
                if (x1 <= sx <= x2 and y1 <= sy <= y2 and
                        x1 <= ex <= x2 and y1 <= ey <= y2):
                    self.selected1d.append(line_id)

        if editmode == 3 or editmode == 4:
            for arc_id in self.arcs:
                sx, sy = self.arcs[arc_id].start_pt.x, self.arcs[arc_id].start_pt.y
                ex, ey = self.arcs[arc_id].end_pt.x, self.arcs[arc_id].end_pt.y
                cx, cy = self.arcs[arc_id].center_pt.x, self.arcs[arc_id].center_pt.y
                if (x1 <= sx <= x2 and y1 <= sy <= y2 and
                        x1 <= ex <= x2 and y1 <= ey <= y2 and
                        x1 <= cx <= x2 and y1 <= cy <= y2):
                    self.selected1d.append(arc_id)
    def set_pointprop(self, propname, groupno=0, inductor="<None>"):
        """
        :param propname: Set the selected nodes to have the nodal property 'propname'
        :param groupno: Set the selected nodes to have the group number 'groupno'
        :param inductor: Specifies which conductor the node belongs to. Default value is '<None>'
        """
        for key in self.selected0d:
            self.nodes[key].propname = propname
            self.nodes[key].groupno = groupno
            self.nodes[key].inductor = inductor
    def set_segment_prop(self,propname,elementsize=1,automesh=1,hide=0,group=0,inductor=None,):
        """
        :param propname: boundary property
        :param elementsize: Local element size along segment no greater than
                            elementsize.
        :param automesh: mesher defers to the element constraint defined by
                         elementsize, 1 = mesher automatically chooses mesh
                         size along the selected segments
        :param hide: 0 = not hidden in post-processor, 1 == hidden in post
                     processor
        :param group: A member of group number group
        :param inductor: A member of the conductor specified by the string
                         "inconductor". If the segment is not part of a
                         conductor, this parameter can be specified as
                         "<None>".
        """
        if propname not in self.boundaries and propname is not None:
            raise RuntimeError("Boundary property not yet added to the project!")
        localselection = []
        for seg_id in self.selected1d:
            if seg_id in self.lines:
                self.lines[seg_id].propname = propname
                self.lines[seg_id].elementsize = elementsize
                self.lines[seg_id].automesh = automesh
                self.lines[seg_id].hide = hide
                self.lines[seg_id].group = group
                self.lines[seg_id].inductor = inductor
    def set_arc_segment_prop(self, maxsegdeg, propname, hide, group):
        """
        :param maxsegdeg: Meshed with elements that span at most maxsegdeg degrees per element
        :param propname: boundary property
        :param hide: 0 = not hidden in post-processor, 1 == hidden in post processor
        :param group: a member of group number group
        """
        if propname not in self.boundaries and propname is not None:
            raise RuntimeError("Boundary property not yet added to the project!")
        localselection = []
        for arc_id in self.selected1d:
            if arc_id in self.arcs:
                arc = self.arcs[arc_id]
                arc.maxsegdeg = maxsegdeg
                arc.propname = propname
                arc.hide = hide
                arc.group = group
    def set_blockprop(self, blockname, automesh: AutoMeshOption = AutoMeshOption.AUTOMESH, meshsize=1, group=0,**kwargs):
        """
        :param meshsize: default value is None -> invokes automesh
            this command will use automesh option as the default, if the mesh size is not defined

        # these parameters used only in the case of magnetic field

        :param magdirection:

            The magnetization is directed along an angle in measured in degrees denoted by the
            parameter magdirection. Alternatively, magdirection can be a string containing a
            formula that prescribes the magnetization direction as a function of element position.
            In this formula theta and R denotes the angle in degrees of a line connecting the center
            each element with the origin and the length of this line, respectively; x and y denote
            the x- and y-position of the center of the each element. For axisymmetric problems, r
            and z should be used in place of x and y.

        :param group: None, mebmer of the named group

        """
        circuit_name = kwargs.get("circuit_name", None)
        magdirection = kwargs.get("magdirection", 0)
        turns = kwargs.get("turns", 0)
        for key in self.selectedlabels:
            if key in self.blocklabels:
                self.blocklabels[key].blockname = blockname
                self.blocklabels[key].automesh = automesh
                self.blocklabels[key].meshsize = meshsize
                self.blocklabels[key].group = group
                self.blocklabels[key].circuit_name = circuit_name
                self.blocklabels[key].magdirection = magdirection
                self.blocklabels[key].turns = turns
    def define_block_label(self, label: Node, material: Material):
        # Add a material definition to a certain point of the geometry utilizing a nodal label.
        # Please note that a closed geometry with 2D faces is required.
        # If you have not yet called build_gmsh_faces(), this function won't work.
        # Also the Material must already be added to the problem beforehand.
        if material.material_name not in self.materials:
            raise RuntimeError("Material not yet added to the project!")
        lbl_id = self.add_blocklabel(label)
        self.selectedlabels = [lbl_id]
        self.set_blockprop(
            blockname=material.material_name,
            automesh=material.auto_mesh,
            meshsize=material.mesh_size,
            )
        self.clear_selected()
    def add_boundary(self, boundary: Boundary):
        """
        :param boundary:
        """
        self.boundaries[boundary.name] = boundary
    def add_material(self, material: Material):
        """
        Add a material definition to the problem.
        """
        self.materials[material.material_name]=material
        # self.add_bh_curve(material_name=material.material_name, data_b=material.b, data_h=material.h) # It is nonsense like this

        # if the material definitions contains the nodal informations, it will be automatically defined
        if material.material_positions:
            for position in material.material_positions:
                self.define_block_label(position, material)

        return self.materials[material.material_name]
    #TODO:
    def set_boundary_definition_segment(self, selection_point: Node, boundary: Union[Boundary, None], elementsize=None):
        self.select_segment(selection_point.x, selection_point.y)
        if elementsize is None:
            automesh = AutoMeshOption.CUSTOM_MESH.value
            elementsize = 1
        else:
            automesh = AutoMeshOption.CUSTOM_MESH.value

        self.set_segment_prop(boundary.name, automesh=automesh, elementsize=elementsize)
        self.clear_selected()
    def set_boundary_definition_arc(self, selection_point: Node, boundary: Union[Boundary, None], maxsegdeg=None):
        self.select_arc_segment(selection_point.x, selection_point.y)

        if maxsegdeg:
            maxsegdeg = maxsegdeg

        else:
            maxsegdeg = 1

        self.set_arc_segment_prop(propname=boundary.name or None, maxsegdeg=maxsegdeg, hide=0, group=0)
        self.clear_selected()
    def get_entity_by_name(self, entity_type: str, name: str):
        """
       looks for geometric entities (nodes/blocklabels/lines/arcs at the time) by their name and returns their id
        """
        if entity_type == "node":
            for node in self.nodes.values():
                if getattr(node, "name", "") == name:
                    return node.id
        if entity_type == "blocklabel":
            for node in self.blocklabels.values():
                if getattr(node, "name", "") == name:
                    return node.id
        elif entity_type == "line":
            for line in self.lines.values():
                if getattr(line, "name", "") == name:
                    return line.id
        elif entity_type == "arc":
            for arc in self.arcs.values():
                if getattr(arc, "name", "") == name:
                    return arc.id
        else:
            raise ValueError(f"Unknown entity type: {entity_type}")
## ---------------------------------------- MESHING ---------------------------------------------------------------##
    def _gather_fields(self, mat, elems, field_names=None):
        """
        Collect field quantities for a material model.

        By default, gathers mat.required_fields for assembly.
        For history/state commit, pass mat.commit_fields.
        """
        fields = {}
        n_total_elements = self.skmesh.t.shape[1]
        if field_names is None:
            field_names = mat.required_fields
        for name in field_names:
            if name not in self.fields:
                raise ValueError(
                    f"Missing field '{name}' for material '{mat.material_name}'. "
                    f"Available: {list(self.fields.keys())}"
                )
            val = self.fields[name]
            if np.isscalar(val):
                fields[name] = val
            elif isinstance(val, np.ndarray):
                if val.ndim == 0:
                    fields[name] = val.item()
                    continue
                if val.ndim != 1:
                    raise ValueError(
                        f"Field '{name}' for material '{mat.material_name}' must be scalar "
                        f"or a 1D element-wise array. Got shape {val.shape}."
                    )
                if val.shape[0] != n_total_elements:
                    raise ValueError(
                        f"Field '{name}' for material '{mat.material_name}' has length "
                        f"{val.shape[0]}, expected total element count {n_total_elements}."
                    )
                fields[name] = val[elems]
            else:
                raise TypeError(
                    f"Field '{name}' for material '{mat.material_name}' must be scalar "
                    f"or NumPy array. Got {type(val).__name__}."
                )
        return fields
    def _material_runtime_value(self, mat_name, mat, key, default=0.0):
        return self.material_runtime.get(mat_name, {}).get(
            key,
            getattr(mat, key, default),
        )
    def _material_runtime_array(self, mat_name, mat, attr, default=0.0):
        """
        Return material runtime value for assembly.
        Accepted:
            scalar
            full elementwise array, shape (n_total_elements,)
            local elementwise array, shape (n_local_elements,)
        Returned:
            scalar, or local array with shape (n_local_elements, 1)
        """
        value = self._material_runtime_value(mat_name, mat, attr, default)
        elems = self.skmesh.subdomains[mat_name]
        n_total = self.skmesh.t.shape[1]
        n_local = len(elems)
        if np.isscalar(value):
            return value
        arr = np.asarray(value)
        if arr.ndim == 0:
            return arr.item()
        if arr.ndim != 1:
            raise ValueError(
                f"Material runtime value '{mat_name}.{attr}' must be scalar "
                f"or a 1D element-wise array. Got shape {arr.shape}."
            )
        if arr.size == n_total:
            return arr[elems].reshape(-1, 1)
        if arr.size == n_local:
            return arr.reshape(-1, 1)
        raise ValueError(
            f"Material runtime value '{mat_name}.{attr}' has length {arr.size}; "
            f"expected {n_total} total elements or {n_local} local elements."
        )
    def assemble_boundaries(self):
        """
        Assemble weak boundary terms and collect strong constraints.

        Returns:
            Kb_total, rb_total, D_all, x
        """
        basis = Basis(self.skmesh, self.elemtype)

        Kb_total = None
        rb_total = None
        D_all = []
        dtype = self.dtype
        x = np.zeros(basis.N, dtype=dtype)
        for name, bc in self.boundaries.items():
            model = bc.model
            runtime = self.boundary_runtime.get(name, {})
            fields = {
                **self.fields,
                **runtime,
            }
            if model.boundary_type == "probe":
                continue
            if model.boundary_type == "weak":
                fbasis = FacetBasis(self.skmesh, self.elemtype, facets=name)
                Kb, rb = model.assemble(
                    fbasis,
                    **fields,
                )
                if Kb is not None:
                    Kb_total = Kb if Kb_total is None else Kb_total + Kb
                if rb is not None:
                    rb_total = rb if rb_total is None else rb_total + rb
            elif model.boundary_type == "constraint":
                dofs = basis.get_dofs(name)
                val = model.constraint_values(
                    dofs,
                    **fields,
                )
                if val is None:
                    continue
                idx = dofs.all()
                x[idx] = val
                D_all.extend(idx)
            else:
                raise ValueError(
                    f"Boundary '{name}' has unknown boundary_type "
                    f"'{model.boundary_type}'. Expected 'weak' or 'constraint'."
                )

        D_all = np.unique(np.asarray(D_all, dtype=int)) if D_all else None

        return Kb_total, rb_total, D_all, x
    @property
    def has_circuits(self) -> bool:
        return False
    @property
    def has_nonlinear_boundaries(self) -> bool:
        return False

    # # problem commands for the magnetic problem
    # def magnetic_problem(self, freq, unit: LengthUnit, type,*,dtype=None, precision=1e-6, depth=1, acsolver=0, domain=0,polyord=1):
    #     """
    #      Definition of the magnetic problem, like probdef(0,'inches','axi',1e-8,0,30);
    #
    #      :param freq: Frequency in Hertz (required)
    #      :param unit: "inches","millimeters","centimeters","mils","meters, and"micrometers" (required)
    #      :param type: "planar", "axi" (required)
    #      :param dtype: expected datatype of the calculation. If not explicitly given, it'll be pulled from domain and freq info
    #      :param precision: 1e-8 (required)
    #      :param depth: depth of the analysis (not mandatory)
    #      :param acsolver: the selected acsolver for the problem TODO:TBI - currently only successive approx using Picard with adaptive under-relaxation
    #      :param domain: 0 - frequency domain solution, 1 - time domain solution
    #      :param polyord: polynomial order of the element type
    #
    #     """
    #     self.unit = get_si(unit)
    #     self.field = FemmFields.MAGNETIC
    #     self.domain = (domain if isinstance(domain, AnalysisDomain) else AnalysisDomain(domain))
    #     self.elemtype = {1: ElementTriP1(),2: ElementTriP2(),3:ElementTriP3(),4:ElementTriP4()}.get(polyord,ElementTriP1())
    #     self.geomtype = type
    #     self.frequency = float(freq)
    #     self.omega = 2.0 * np.pi * self.frequency
    #     self.depth = depth*self.unit
    #     self.precision = precision
    #     self.init_problem(out_file=self.out_file)



## -------------------------------------- PHYSICAL PROBLEM ------------------------------------------------------- ##

def get_si(unit: LengthUnit) -> float:
    """
    Get the conversion factor to SI (meters).
    :param unit: LengthUnit enum value
    :return: float conversion factor
    """
    conversion_factors = {
        "meters": 1.0,
        "millimeters": 1e-3,
        "centimeters": 1e-2,
        "micrometers": 1e-6,
        "inches": 0.0254,
        "mils": 2.54e-5,
    }

    if unit.value not in conversion_factors:
        raise ValueError(
            f"Unknown unit: {unit.value}; use one of: {list(conversion_factors.keys())}"
        )
    return conversion_factors[unit.value]
