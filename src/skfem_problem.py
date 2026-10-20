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
from Project.geometry import Geometry, Node, Line, CircleArc
from Project.src.circuits import FieldCircuit, CircuitNetwork, SourceKind
from Project.src.general import Material, AutoMeshOption, Boundary, LengthUnit, FemmFields, AnalysisDomain
from skfem import *
import matplotlib.pyplot as plt

## ---------------------------------- GEOMETRY CLASSES------------------------------------------------------------- ##
class skfem_node(Node):
    def __init__(self, id, map2gmsh, x, y, meshsize=1, propname=None, groupno=0, inductor=None, name =""):
        """
        These parameters are mostly a copy of femm4.2 parameters. Not necessarily have an effect yet (TBI: functionality to be implemented)
        :param id: identification inherited from the geometry Node class
        :param map2gmsh: When mapped to a gmsh node, this parameter stores the node tag.
        :param x: x coordinate, inherited from the geometry Node class
        :param y: y coordinate, inherited from the Node class
        :param meshsize: optional, no effect (TBI)
        :param propname: optional, no effect
        :param groupno: optional, no effect
        :param inductor: optional, no effect
        :param name: optional, no effect
        """
        super().__init__(
            x=x,
            y=y,
            id=id,
            label=name,
            meshsize=meshsize,
        )
        self.map2gmsh = map2gmsh  # as long as we are using gmsh, the API IDs and our IDs need to be synced
        self.propname = propname
        self.proptag = None
        self.groupno = groupno
        self.inductor = inductor  # TBI
        self.name = name
class skfem_blocklabel(Node):

    def __init__(
        self,
        id,
        x,
        y,
        meshsize=1,
        automesh=None,
        propname=None,
        groupno=0,
        inductor=None,
        name="",
        incircuit=None,
        magdirection=None,
        turns=None,
    ):
        """
        Block labels are similar to nodes, but they are not directly mapped to gmsh.
        They serve to identify material blocks in the geometry.

        :param id: identification inherited from the geometry Node class
        :param x: x coordinate, inherited from the geometry Node class
        :param y: y coordinate, inherited from the Node class
        :param meshsize: optional, no effect (TBI)
        :param automesh: optional, no effect (TBI)
        :param propname: material name
        :param groupno: optional, no effect (TBI)
        :param inductor: optional, no effect (TBI)
        :param name: optional, no effect (TBI)
        :param incircuit: optional, no effect (TBI)
        :param magdirection: orientation of remanent magnetization.
                             This will align with mu_x in the material description,
                             its perpendicular with mu_y
        :param turns: optional, no effect (TBI)
        """
        super().__init__(
            x=x,
            y=y,
            id=id,
            label=name,
            meshsize=meshsize,
        )
        self.automesh = automesh          # TBI
        self.blockname = propname
        self.proptag = None
        self.groupno = groupno
        self.inductor = inductor          # TBI
        self.name = name
        self.incircuit = incircuit        # TBI
        self.magdirection = magdirection
        self.turns = turns                # TBI
        self.onface = None
class skfem_segment(Line):
    def __init__(
        self,
        gmsh_id: int,
        geom_line: Line,
        propname=None,
        elementsize=1,
        automesh=1,
        hide=0,
        group=0,
        inductor=None,
        name=""
    ):
        super().__init__(
            start_pt=geom_line.start_pt,
            end_pt=geom_line.end_pt
        )
        self.id = gmsh_id
        self.propname = propname
        self.proptag = None
        self.elementsize = elementsize
        self.automesh = automesh
        self.hide = hide
        self.group = group
        self.inductor = inductor
        self.name = name
class skfem_arc(CircleArc):
    def __init__(
        self,
        gmsh_id: int,
        geom_arc: CircleArc,
        maxsegdeg: float = 10,
        propname=None,
        hide: int = 0,
        group: int = 0,
        name: str = "",
    ):
        super().__init__(
            start_pt=geom_arc.start_pt,
            center_pt=geom_arc.center_pt,
            end_pt=geom_arc.end_pt,
        )
        self.id = gmsh_id
        self.maxsegdeg = maxsegdeg
        self.propname = propname
        self.proptag = None
        self.hide = hide
        self.group = group
        self.name = name
##----------------------------------- PROBLEM --------------------------------------------------------------------- ##
class skFemProblem:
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
    def create_gmsh_geometry(self, geometry: Geometry):
        """Assembles geometry using gmsh.

        Building patterns can be:
            - nodes,
            - line segments
            - circle_arcs.

        """
        if gmsh.is_initialized(): #close previous session if it were still running
            gmsh.finalize()

        gmsh.initialize()
        self.gmsh_initialised = True
        gmsh.model.add("model")
        # 1 - generate the nodes
        for i, node in enumerate(geometry.nodes):
            self.add_gmsh_node(node)

        for line in geometry.lines:
            self.add_gmsh_segment(line)

        for arc in geometry.circle_arcs:
            self.add_gmsh_arc(arc)
    def build_gmsh_faces(self):
        """
        Create faces from existing segments and arc segments using gmsh bounding box and fragment API calls
        """
        if self.gmsh_initialised:
            edges = gmsh.model.getEntities(1)
            xmin = ymin  = float('inf')
            xmax = ymax = float('-inf')
            for dim, tag in edges:
                bxmin, bymin, bzmin, bxmax, bymax, bzmax = gmsh.model.occ.getBoundingBox(dim, tag)
                xmin = min(xmin, bxmin);
                ymin = min(ymin, bymin);
                xmax = max(xmax, bxmax);
                ymax = max(ymax, bymax);
            surf = gmsh.model.occ.addRectangle(xmin,ymin,0,xmax-xmin,ymax-ymin,-1,0)
            gmsh.model.occ.synchronize()
            outDimTags, outDimTagsMap =gmsh.model.occ.fragment([(2,surf)],edges,-1,True,True)
            self.remap_boundaries_after_fragment(outDimTagsMap,[(2,surf)],edges,debug = False)
            self.set_gmsh_materials()
        else:
            raise RuntimeError("Gmsh is not initialized!")
    def remap_boundaries_after_fragment(self, outDimTagsMap, objectDimTags, toolDimTags, *, debug=True):
        if not self.gmsh_initialised:
            raise RuntimeError("Gmsh is not initialized!")

        gmsh.model.occ.synchronize()

        # teljes curve remap az osszes regi bemeneti dimtag alapjan
        all_inputs = list(objectDimTags) + list(toolDimTags)
        if len(outDimTagsMap) < len(all_inputs):
            raise RuntimeError(
                f"outDimTagsMap too short: len={len(outDimTagsMap)}, need at least {len(all_inputs)}"
            )

        curve_map = {}
        for (old_dim, old_tag), new_list in zip(all_inputs, outDimTagsMap[:len(all_inputs)]):
            if int(old_dim) != 1:
                continue
            curve_map[int(old_tag)] = [int(t) for (d, t) in new_list if int(d) == 1]

        for bname, bobj in self.boundaries.items():
            old_edges = list(getattr(bobj, "boundary_edges", []) or [])
            if not old_edges:
                continue

            new_edges = []
            missing = []

            for old in old_edges:
                mapped = curve_map.get(int(old))
                if mapped is None:
                    # ha nem szerepel a mapben, lehet hogy az el nem valtozott curve megmaradt
                    # ezt explicit ellenorizzuk
                    try:
                        ent = gmsh.model.getEntities(1)
                        existing_1d = {tag for dim, tag in ent if dim == 1}
                    except:
                        existing_1d = set()

                    if int(old) in existing_1d:
                        new_edges.append(int(old))
                    else:
                        missing.append(int(old))
                else:
                    new_edges.extend(mapped)

            # dedup
            seen = set()
            new_edges = [e for e in new_edges if not (e in seen or seen.add(e))]

            old_pg = getattr(bobj, "physical_tag", None)

            if old_pg is not None:
                try:
                    gmsh.model.removePhysicalGroups([(1, old_pg)])
                except:
                    pass

            bobj.boundary_edges = new_edges

            if new_edges:
                pg = gmsh.model.addPhysicalGroup(1, new_edges, tag=old_pg if old_pg is not None else -1)
                gmsh.model.setPhysicalName(1, pg, bname)
                bobj.physical_tag = pg
            else:
                bobj.physical_tag = None

            if debug:
                print(f"[remap] boundary '{bname}': old={old_edges} -> new={new_edges}, missing={missing}")
    def add_gmsh_node(self, node: Node):
        """Adds a node to the given point (x,y)"""
        if self.gmsh_initialised:
            x = self.unit * node.x
            y = self.unit * node.y
            meshSize = self.unit * node.meshsize
            nod = gmsh.model.occ.addPoint(
                x=x,
                y=y,
                z=0,
                meshSize=meshSize,
                tag = -1) #tag=(node.id if isinstance(node.id, int) else -1))  # nod is the return value of the gmsh api. Node.id, if passed, may cause FUBAR.
            self.nodes[node.id] = skfem_node(id=node.id, map2gmsh=nod, x=x, y=y, meshsize=meshSize, propname=None,
                                             groupno=int(0), inductor=None)
            return node.id
        else:
            raise RuntimeError("Gmsh is not initialized!")
    def add_gmsh_segment(self, line: Line):
        """
        Add a new line segment by node ID from start_pt to end_pt.
        If lnid is provided, it will be used as the tag. Otherwise, gmsh will assign one automatically.
        Raises TypeError if lnid is not an int when provided.
        Returns the line identifier in gmsh.
        """
        if self.gmsh_initialised:
            start_pt = line.start_pt
            end_pt = line.end_pt
            tag = -1  # Let gmsh assign the tag
            ln = gmsh.model.occ.addLine(self.nodes[start_pt.id].map2gmsh, self.nodes[end_pt.id].map2gmsh, tag=tag)
            self.lines[ln] = skfem_segment(ln, line)
            return ln
        else:
            raise RuntimeError("Gmsh is not initialized!")
    def add_gmsh_arc(self, arc: CircleArc):
        """ TODO:TEST
        Add a new arc segment from by node ID from start_pt to end_pt with center mid_pt.
        """
        if self.gmsh_initialised:
            start_pt = arc.start_pt
            end_pt = arc.end_pt
            mid_pt = arc.center_pt
            tag = -1  # Let gmsh assign the tag
            arcid = gmsh.model.occ.addCircleArc(self.nodes[start_pt.id].map2gmsh, self.nodes[mid_pt.id].map2gmsh,
                                              self.nodes[end_pt.id].map2gmsh, tag=tag)
            self.arcs[arcid] = skfem_arc(arcid, arc)
            return arc
        else:
            raise RuntimeError("Gmsh is not initialized!")
    def add_blocklabel(self, label: Node):
        """Add a new block label at (x,y)"""
        x = self.unit * label.x
        y = self.unit * label.y
        # print("ADD_BLOCKLABEL:", label.id, "at", x, y, "pre-blockname=None")
        meshSize = self.unit * label.meshsize
        self.blocklabels[label.id] = skfem_blocklabel(id=label.id, x=x, y=y, meshsize=meshSize,
                                                          propname=None, groupno=int(0), inductor=None)
        return label.id
    def show_gmsh_geometry(self):
        """Shows current geometry in Gmsh GUI"""
        if self.gmsh_initialised:
            gmsh.model.occ.synchronize()
            gmsh.fltk.run()
        else:
            print("Gmsh is not initialized")
        return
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
    def get_physical_tag_by_name(self,dim, name):
        groups = gmsh.model.getPhysicalGroups(dim)
        for d, tag in groups:
            if d == dim:
                if gmsh.model.getPhysicalName(d, tag) == name:
                    return tag
        return None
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
    def modify_gmsh_boundary(self, boundary: Boundary):
        """
        :param boundary:
        """
        if self.gmsh_initialised:
            gmsh.model.occ.synchronize()
            boundary_tag = self.get_physical_tag_by_name(1, boundary.name)
            if boundary_tag is not None:
                gmsh.model.removePhysicalGroups([(1,boundary_tag)])
            boundary_tag = gmsh.model.addPhysicalGroup(dim=1, tags=self.selected1d, tag=boundary_tag, name=boundary.name)

            for entity in self.selected1d:
                if entity in self.lines:
                    self.lines[entity].propname = boundary.name
                    self.lines[entity].proptag = boundary_tag
                elif entity in self.arcs:
                    self.arcs[entity].propname = boundary.name
                    self.arcs[entity].proptag = boundary_tag
                else:
                    raise RuntimeError("Selection is neither an arc nor a segment. This should not happen...")
            return boundary_tag
        else:
            raise RuntimeError("Gmsh is not initialized!")
    def build_gmsh_boundaries(self):
        """
        Add physical groups and name them in gmsh API. Call this after setting all boundary properties.
        I have originally built this in set_arc_segment_prop() and set_segment_prop(), but it failed to set names beyond the first unique occurrence.
        Gmsh does not seem to like setting an already existing physical name to a new boundary.
        """
        if self.gmsh_initialised:
            gmsh.model.occ.synchronize()
            for bdryname in self.boundaries:
                matching_lines = [lin.id for lin in self.lines.values() if lin.propname == bdryname]
                matching_arcs = [arc.id for arc in self.arcs.values() if arc.propname == bdryname]
                boundary_tag = gmsh.model.addPhysicalGroup(dim=1, tags=matching_lines+matching_arcs, tag=-1)
                self.boundaries[bdryname].physical_tag = boundary_tag
                gmsh.model.setPhysicalName(1, boundary_tag, bdryname)
                for seg in matching_lines:
                    self.lines[seg].proptag = boundary_tag
                    self.boundaries[bdryname].boundary_edges.append(seg)
                for arc in matching_arcs:
                    self.arcs[arc].proptag = boundary_tag
                    self.boundaries[bdryname].boundary_edges.append(arc)


            pg = gmsh.model.getPhysicalGroups()
            for dim, tag in pg:
                if dim == 1:
                    name = gmsh.model.getPhysicalName(dim, tag)
                    entities = gmsh.model.getEntitiesForPhysicalGroup(dim, tag)
                    print(f"Boundary tag: {tag}, Name: '{name}', Entities: '{entities}'")

        else:
            raise RuntimeError("Gmsh is not initialized!")
    def set_gmsh_materials(self):
        """
        Add physical groups and name them in gmsh API. Call this after setting all material properties.
        """
        if self.gmsh_initialised:
            gmsh.model.occ.synchronize()
            faces = gmsh.model.getEntities(2)
            for materialname in self.materials: # for each material in the project
                tags_TBA = []
                for label in self.blocklabels.values(): # for each block label
                    # print("label", label.id, label.blockname, label.x, label.y)
                    if label.blockname == materialname: #collect the block labels with this material
                        for dim, tag in faces: # find on which face this block label is
                            inside = gmsh.model.isInside(dim, tag, (label.x, label.y, 0))
                            if inside:
                                # print("  inside surface", tag)
                                self.blocklabels[label.id].onface = tag # assign face to block label
                                tags_TBA.append(tag)

                material_tag = gmsh.model.addPhysicalGroup(2, tags_TBA, -1)
                gmsh.model.setPhysicalName(2, material_tag, materialname)

            pg = gmsh.model.getPhysicalGroups()
            for dim, tag in pg:
                if dim == 2:
                    name = gmsh.model.getPhysicalName(dim, tag)
                    entities = gmsh.model.getEntitiesForPhysicalGroup(dim, tag)
                    print(f"Material tag: {tag}, Name: '{name}', Entities: '{entities}'")
        else:
            raise RuntimeError("Gmsh is not initialized!")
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
    def create_gmsh_mesh(self,closeApiAfterDone=0):

        # Collect all faces on each physical group
        keep = set()
        for dim, pg in gmsh.model.getPhysicalGroups(dim=2):
            for ent in gmsh.model.getEntitiesForPhysicalGroup(dim, pg):
                keep.add(ent)
        # Remove all 2D entities without a physical group
        all_faces = gmsh.model.getEntities(dim=2)
        to_remove = []
        for dim, tag in all_faces:
            if tag not in keep:
                to_remove.append((dim, tag))
        if to_remove:
            gmsh.model.occ.remove(to_remove, recursive=True)
            gmsh.model.occ.synchronize()

        # Mesh settings
        gmsh.option.setNumber("Mesh.Algorithm", 6)
        gmsh.option.setNumber("Mesh.Optimize", 1)
        gmsh.option.setNumber("Mesh.OptimizeNetgen", 1)
        gmsh.option.setNumber("Mesh.Smoothing", 20)
        # We do not want to have too much automatic mess
        gmsh.option.setNumber("Mesh.CharacteristicLengthFromPoints", 0)
        gmsh.option.setNumber("Mesh.CharacteristicLengthFromCurvature", 0)
        gmsh.option.setNumber("Mesh.CharacteristicLengthExtendFromBoundary", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFactor", 1.0)
        gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        gmsh.option.setNumber("Mesh.MeshSizeMin", 1e-12)  # SI
        gmsh.option.setNumber("Mesh.MeshSizeMax", 1e+12)
        gmsh.option.setNumber("Mesh.CharacteristicLengthMin", 0.01*self.unit)
        gmsh.option.setNumber("Mesh.CharacteristicLengthMax", 5.0*self.unit)
        # We want to set mesh controlled by settings in the material:
        # NOTE: we could possibly account for material properties (nu) as well to avoid ill-conditioned matrices
        self.apply_material_mesh_fields(halo_factor=self.compute_halo(50))
        gmsh.model.occ.synchronize()
        # gmsh.option.setNumber("Mesh.SaveAll", 1)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        if self.geomtype == 'axi' or self.geomtype == 'planar':
            #need to generate each dimension one by one
            # gmsh.model.mesh.generate(0)
            gmsh.model.mesh.generate(1)
            gmsh.model.mesh.generate(2)
        else: # not yet
            # gmsh.model.generate(1)
            # gmsh.model.mesh.generate(2)
            # gmsh.model.mesh.generate(3)
            raise NotImplementedError("Only axisymmetric and planar geometries are supported now")
        filename = Path(self.mesh_file)
        if filename.suffix.lower() != ".msh":
            filename = filename.with_suffix(".msh")
        gmsh.write(str(filename))
        self.mesh_location = filename
        if closeApiAfterDone:
            gmsh.finalize()
            self.gmsh_initialised = 0
    def create_skfem_mesh(self,verbose=1):
        # m = meshio.read("mesh.msh")
        # print(m.cells_dict.keys())
        # Get raw meshio data
        #data[0] : point data
        #data[1] : cell data
        #data[2] : field data with tag names
        #data[3] : cell data in dictionary format
        # Be done with the gmsh part: --------------------------------------
        self.build_gmsh_boundaries()
        self.build_gmsh_faces()  # This is needed to create taggable faces from the wireframe model.
        self.create_gmsh_mesh(closeApiAfterDone=1)
        # Now we have a gmsh mesh at self.mesh_location, but we need an skmesh...
        if not(verbose):
            self.skmesh = MeshTri.load(self.mesh_location)
        else:
            data = ['point_data', 'cell_data', 'field_data','cell_data_dict']
            self.skmesh = MeshTri.load(self.mesh_location, out=data)
            n_nodes_s=self.skmesh.p.shape[1]
            n_tri_s=self.skmesh.t.shape[1]
            # Access raw tags directly
            elements_tag = data[3]['gmsh:physical']['triangle']
            field_data = data[2]  # Contains tag-to-name mapping
            print("[scikit-fem]")
            print("  nodes:", n_nodes_s)
            print("  tris :", n_tri_s)
            if self.gmsh_initialised:
                gmsh_nodetags, _, _ = gmsh.model.mesh.getNodes();
                n_nodes_gmsh = len(gmsh_nodetags)
                elemTypes, elemTags, elemNodeTags = gmsh.model.mesh.getElements(dim=2)
                n_tri_gmsh = 0
                for etype, etags in zip(elemTypes, elemTags):
                    name, dim, order, numNodes, *_ = gmsh.model.mesh.getElementProperties(etype)
                    if dim == 2 and name.lower().startswith("triangle"):
                        n_tri_gmsh += len(etags)
                print("[gmsh]")
                print("  nodes:", n_nodes_gmsh)
                print("  tris :", n_tri_gmsh)

                # --- comparison ---
                print("[compare]")
                print("  nodes diff:", n_nodes_s - n_nodes_gmsh)
                print("  tris  diff:", n_tri_s - n_tri_gmsh)
        return
    def compute_halo(self,base_factor: float = 10.0,alpha: float = 0.8,min_ratio: float = 1.0,max_factor: float | None = None) -> float:
        """
        Nonlinear halo scaling.

        halo_factor = base_factor * (ratio ** alpha)
        where ratio = max(mesh_size)/min(mesh_size)
        - alpha in (0,1) boosts small/medium ratios without exploding for huge ones.
        """

        mesh_sizes = [
            float(mat.mesh_size)
            for mat in self.materials.values()
            if getattr(mat, "mesh_size", None) not in (None, 0)
        ]
        if len(mesh_sizes) < 2:
            return base_factor

        h_min = min(mesh_sizes)
        h_max = max(mesh_sizes)
        if h_min <= 0:
            raise RuntimeError("Material mesh_size must be > 0")

        ratio = max(h_max / h_min, float(min_ratio))
        halo = base_factor * (ratio ** float(alpha))

        if max_factor is not None:
            halo = min(halo, float(max_factor))

        return halo
    def apply_material_mesh_fields(self,halo_factor: float = 10.0,halo_min: float = 0.0,halo_override: dict | None = None,size_max_model: float | None = None):
        """
        Mesh size fields per material, using Distance + MathEval (linear decay).

        Assumptions:
          - Every 2D face has exactly one material (via blocklabel.onface)
          - Every material has a valid mesh_size in *model units* (same units as geometry coordinates)
          - No "background material" is needed: all faces are material-tagged.

        Result:
          - Inside each material: size -> mat.mesh_size
          - Outside: linearly relaxes toward size_max (default = 10*self.unit) over a halo distance
          - Global background = Min(all material fields)

        Parameters:
          halo_factor: multiplier that sets halo thickness relative to mesh_size (unless overridden)
          halo_min: minimum halo thickness (model units)
          halo_override: dict {material_name: halo_thickness_in_model_units}
          size_max_model: far-field target mesh size in *model units* (default: 10 * unit_in_model_units)
                          NOTE: self.unit is the conversion factor to meters; if you want "10*unit"
                          in *model units*, pass size_max_model explicitly. By default we interpret
                          "10*self.unit" as meters, so we convert properly below.
        """
        gmsh.model.occ.synchronize()

        if halo_override is None:
            halo_override = {}

        # Use ONLY the background field (avoid accidental boundary-driven refinement)
        # --- collect faces per material ---
        faces_by_material: dict[str, set[int]] = {}
        for lbl in self.blocklabels.values():
            if lbl.blockname is None or lbl.onface is None:
                continue
            faces_by_material.setdefault(lbl.blockname, set()).add(int(lbl.onface))

        if not faces_by_material:
            raise RuntimeError("No material-assigned faces found (blocklabel.onface missing).")

        # Determine far-field max size
        # User request: "10*self.unit maximum".
        # Your mesh field values must be in meters (since you multiply mesh_size by self.unit elsewhere).
        # - mat.mesh_size is in model units, so mat.mesh_size*self.unit is meters.
        # - "10*self.unit" is 10 meters *if self.unit=1; but you stated self.unit is meters-per-model-unit.
        #   Interpreting "10*self.unit maximum" literally as meters => size_max_m = 10*self.unit.
        #   If you meant 10*(model unit) -> pass size_max_model=10.0
        if size_max_model is None:
            size_max_m = 10.0 * float(self.unit)
        else:
            size_max_m = float(size_max_model) * float(self.unit)

        all_fields: list[int] = []

        # Robust surface key handling across gmsh versions
        surface_keys = ("SurfacesList", "FacesList")

        def set_surfaces(fid: int, faces: list[int]) -> None:
            last_err = None
            for key in surface_keys:
                try:
                    gmsh.model.mesh.field.setNumbers(fid, key, faces)
                    return
                except Exception as e:
                    last_err = e
            raise RuntimeError(f"Cannot set surface list on field {fid}; last error: {last_err}")

        for matname, faces in faces_by_material.items():
            mat = self.materials.get(matname)
            if mat is None or getattr(mat, "mesh_size", None) is None:
                raise RuntimeError(f"Material '{matname}' has no mesh_size")

            faces = list(map(int, faces))

            # Base size inside this material (meters)
            size_min_m = float(mat.mesh_size) * float(self.unit)

            # Halo thickness (meters): allow override in *model units* like everything else
            halo_th_model = halo_override.get(matname, halo_factor * float(mat.mesh_size))
            halo_th_model = max(float(halo_th_model), float(halo_min))
            halo_th_m = halo_th_model * float(self.unit)

            # 1) Distance to the material region (distance to its boundary)
            f_dist = gmsh.model.mesh.field.add("Distance")
            set_surfaces(f_dist, faces)
            # Optional sampling for robustness on curved boundaries (works for CurvesList/PointsList, ignored otherwise)
            try:
                gmsh.model.mesh.field.setNumber(f_dist, "Sampling", 100)
            except Exception:
                pass

            # 2) Linear decay MathEval:
            #    h(d) = size_min_m + (size_max_m - size_min_m) * clamp(d/halo_th_m, 0, 1)
            # Distance field value is accessible as F{f_dist}
            # Use Min/Max to clamp: Min(1, Max(0, Fdist/halo))
            if halo_th_m <= 0.0:
                # Degenerate: no halo -> constant at size_min
                f_eval = gmsh.model.mesh.field.add("MathEval")
                gmsh.model.mesh.field.setString(f_eval, "F", str(size_min_m))
            else:
                f_eval = gmsh.model.mesh.field.add("MathEval")
                expr = (
                    f"{size_min_m} + ({size_max_m} - {size_min_m})"
                    f"*Min(1, Max(0, F{f_dist}/{halo_th_m}))"
                )
                gmsh.model.mesh.field.setString(f_eval, "F", expr)

            # IMPORTANT: We want this material influence to apply everywhere (so it can refine nearby air),
            # but the Min across all materials will ensure the smallest size wins locally.
            all_fields.append(f_eval)

        # Combine all material influences
        f_final = gmsh.model.mesh.field.add("Min")
        gmsh.model.mesh.field.setNumbers(f_final, "FieldsList", all_fields)
        gmsh.model.mesh.field.setAsBackgroundMesh(f_final)

        return f_final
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
