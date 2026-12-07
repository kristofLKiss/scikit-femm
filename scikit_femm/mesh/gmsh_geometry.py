"""Gmsh CAD construction from canonical FEMM-style geometry."""

import gmsh
from math import isfinite

from ..geometry.entities import skfem_arc, skfem_blocklabel, skfem_node, skfem_segment
from ..geometry.primitives import CircleArc, Geometry, Line, Node


class GmshGeometryMixin:
    def create_gmsh_geometry(self, geometry: Geometry, *, enclosing_bounds=None):
        """Assembles geometry using gmsh.

        Building patterns can be:
            - nodes,
            - line segments
            - circle_arcs.

        ``enclosing_bounds=(xmin, ymin, xmax, ymax)`` optionally supplies an
        exact rectangular domain in model length units. This avoids using
        tolerance-expanded OCC bounding boxes for a known rectangular domain.
        The default retains the historical automatic bounding box behavior.
        """
        self._enclosing_bounds = None
        self._policy_regions_prepared = False
        if enclosing_bounds is not None:
            bounds = tuple(float(value)*self.unit for value in enclosing_bounds)
            if (len(bounds) != 4 or not all(isfinite(value) for value in bounds)
                    or bounds[2] <= bounds[0] or bounds[3] <= bounds[1]):
                raise ValueError('enclosing_bounds must be a finite, positive-area rectangle.')
            self._enclosing_bounds = bounds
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
            from .policy_regions import prepare_policy_regions
            prepare_policy_regions(self)
            edges = gmsh.model.getEntities(1)
            xmin = ymin  = float('inf')
            xmax = ymax = float('-inf')
            for dim, tag in edges:
                bxmin, bymin, bzmin, bxmax, bymax, bzmax = gmsh.model.occ.getBoundingBox(dim, tag)
                xmin = min(xmin, bxmin);
                ymin = min(ymin, bymin);
                xmax = max(xmax, bxmax);
                ymax = max(ymax, bymax);
            if self._enclosing_bounds is not None:
                xmin, ymin, xmax, ymax = self._enclosing_bounds
            surf = gmsh.model.occ.addRectangle(xmin,ymin,0,xmax-xmin,ymax-ymin,-1,0)
            gmsh.model.occ.synchronize()
            outDimTags, outDimTagsMap =gmsh.model.occ.fragment([(2,surf)],edges,-1,True,True)
            self.remap_boundaries_after_fragment(outDimTagsMap,[(2,surf)],edges,debug = False)
            self.set_gmsh_materials()
        else:
            raise RuntimeError("Gmsh is not initialized!")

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
