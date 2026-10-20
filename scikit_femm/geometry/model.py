"""Canonical geometry container and topology editing operations."""

import sys
from copy import copy

from .primitives import CircleArc, CubicBezier, Line, Node


class Geometry:
    precision = 1e-5

    def __init__(self):
        self.nodes = []
        self.lines = []
        self.circle_arcs = []
        self.cubic_beziers = []

    def __add__(self, g):
        """Geometry(g1+g2) means that the nodes and the arcs added"""

        geo = Geometry()
        geo.nodes = self.nodes + g.nodes
        geo.lines = self.lines + g.lines
        geo.circle_arcs = self.circle_arcs + g.circle_arcs

        return geo

    def duplicate(self):

        duplo = Geometry()

        for g in self.lines:
            duplo.add_line(Line(g.start_pt, g.end_pt))

        for arc in self.circle_arcs:
            duplo.add_arc(CircleArc(arc.start_pt, arc.center_pt, arc.end_pt))

        for bez in self.cubic_beziers:
            duplo.add_cubic_bezier(CubicBezier(bez.start_pt, bez.control1, bez.control2, bez.end_pt))

        return duplo

    def update_nodes(self, node: Node):
        """Update all of the deprecated node ids after rotating the points """

        # lines
        for line in self.lines:
            if line.start_pt.id == node.id:
                line.start_pt = node
            if line.end_pt.id == node.id:
                line.end_pt = node

        # arcs
        for arc in self.circle_arcs:
            if arc.start_pt.id == node.id:
                arc.start_pt = node

            if arc.center_pt.id == node.id:
                arc.center_pt = node

            if arc.end_pt.id == node.id:
                arc.end_pt = node

        # bezier
        for bez in self.cubic_beziers:
            if bez.start_pt.id == node.id:
                bez.start_pt = node

            if bez.end_pt.id == node.id:
                bez.end_pt = node

            if bez.control1.id == node.id:
                bez.control1 = node

            if bez.control2.id == node.id:
                bez.control2 = node
        return

    def rotate_about(self, node: Node, angle: float, degrees=False):
        for index, item in enumerate(self.nodes):
            self.nodes[index] = item.rotate_about(node, angle, degrees=degrees)
            self.update_nodes(self.nodes[index])

    def append_node(self, new_node):
        """Appends the node to the node list only if its not exists, gives back that node object"""
        for i in range(len(self.nodes)):
            if self.nodes[i].distance_to(new_node) < self.precision:
                return self.nodes[i]

        self.nodes.append(new_node)
        return new_node

    def add_node(self, node):
        # self.nodes.append(copy(node))
        self.append_node(node)
        return node

    def add_line(self, line):
        # save every start and end points for the geoemtry
        line.start_pt = self.append_node(line.start_pt)
        line.end_pt = self.append_node(line.end_pt)

        if line not in self.lines:
            self.lines.append(line)

    def add_arc(self, arc):
        # save every start and end points for the geoemtry if they are not exists
        arc.start_pt = self.append_node(arc.start_pt)
        arc.end_pt = self.append_node(arc.end_pt)

        if arc not in self.circle_arcs:
            self.circle_arcs.append(arc)

    def add_sector(self, sector):
        self.add_arc(sector.convert())

    def add_cubic_bezier(self, cb):
        # save every start and end points for the geoemtry if they are not exists
        cb.start_pt = self.append_node(cb.start_pt)
        cb.end_pt = self.append_node(cb.end_pt)

        if cb not in self.cubic_beziers:
            self.cubic_beziers.append(cb)

    def delete_hanging_nodes(self):
        """Delete all nodes, which not part of a another object (Line, Circle, etc)"""
        temp = []
        for node in self.nodes:
            hanging = True
            for line in self.lines:
                if node.id == line.start_pt.id or node.id == line.end_pt.id:
                    hanging = False

            for arc in self.circle_arcs:
                if node.id == arc.start_pt.id or node.id == arc.end_pt.id:
                    hanging = False

            if not hanging:
                temp.append(node)

        del self.nodes
        self.nodes = temp

    def append_node(self, new_node):
        """Appends the node to the node list only if its not exists, gives back that node object"""
        for i in range(len(self.nodes)):
            if self.nodes[i].distance_to(new_node) < self.precision:
                return self.nodes[i]

        self.nodes.append(new_node)
        return new_node

    def merge_geometry(self, other):

        for ni in other.nodes:
            self.add_node(copy(ni))

        for li in other.lines:
            self.add_line(copy(li))

        for i, ca in enumerate(other.circle_arcs):
            self.add_arc(copy(ca))

        for cb in other.cubic_beziers:
            self.add_cubic_bezier(copy(cb))

    def merge_lines(self):
        lines = self.lines.copy()
        self.lines.clear()

        for li in lines:
            if li not in self.lines:
                self.add_line(li)

    def meshi_it(self, mesh_strategy):
        mesh = mesh_strategy(self.nodes, self.lines, self.circle_arcs, self.cubic_beziers)
        return mesh

    def delete_line(self, x: float, y: float):
        """
        This functin deletes the line from the geometry closest to the x, y coordinates.
        """
        closest_line = min(self.lines, key=lambda li: li.distance_to_point(x, y))
        idx = self.lines.index(closest_line)
        self.lines.pop(idx)

    def find_node(self, id: int):
        """Finds and gives back a node with the given id"""
        return next((x for x in self.nodes if x.id == id), None)

    def import_dxf(self, dxf_file):
        try:
            doc = ezdxf.readfile(str(dxf_file))
        except OSError:
            print("Not a DXF file or a generic I/O error.")
            sys.exit(1)
        except ezdxf.DXFStructureError:
            print("Invalid or corrupted DXF file.")
            sys.exit(2)

        # iterate over all entities in modelspace
        # id start from the given number
        id = 0

        msp = doc.modelspace()
        for e in msp:
            if e.dxftype() == "LINE":
                start = Node(e.dxf.start[0], e.dxf.start[1])
                end = Node(e.dxf.end[0], e.dxf.end[1])
                self.add_line(Line(start, end))
                id += 3

            if e.dxftype() == "ARC":
                start = Node(e.start_point.x, e.start_point.y)
                end = Node(e.end_point.x, e.end_point.y)
                center = Node(e.dxf.center[0], e.dxf.center[1])

                self.add_arc(CircleArc(start, center, end))

                id += 4

            if e.dxftype() == "POLYLINE":
                print(e.__dict__)

    @staticmethod
    def approx_circle(circle: CircleArc):
        """
        This function gets a circle arc and divides it 10 lines, which approximates the outline of the curve.
        :return: list of the lines
        """

        divisions = 10
        lines = []
        start_pt = copy(circle.start_pt)
        for i in range(1, divisions + 1):
            new_node = copy(circle.start_pt.rotate_about(circle.center_pt, i * circle.theta / 180.0 * 3.14 / divisions))
            lines.append(Line(start_pt, new_node))
            start_pt = copy(new_node)
        return lines

    @staticmethod
    def casteljau(bezier: CubicBezier):
        """
        Gets a Bezier object and makes only one Casteljau's iteration step on it without the recursion.

        The algorithm splits the bezier into two, smaller parts denoted by r is the 'right-sides' and l denotes the
        'left sided' one. The algorithm is limited to use cubic beziers only.

        :return: 2 bezier objects, the right and the left one

        """
        # calculating the mid point [m]
        m = (bezier.control1 + bezier.control2) * 0.5

        l0 = bezier.start_pt
        r3 = bezier.end_pt

        l1 = (bezier.start_pt + bezier.control1) * 0.5
        r2 = (bezier.control2 + bezier.end_pt) * 0.5

        l2 = (l1 + m) * 0.5
        r1 = (r2 + m) * 0.5

        l3 = (l2 + r1) * 0.5
        r0 = l3

        r = CubicBezier(start_pt=r0, control1=r1, control2=r2, end_pt=r3)
        l = CubicBezier(start_pt=l0, control1=l1, control2=l2, end_pt=l3)

        return r, l

    def mirror(self, coord: int = 0):
        """ param coord: case 0 is the x index, while case 1 is the y index """

        for index, node in enumerate(self.nodes):
            self.nodes[index] = node.mirror(coord)
            self.update_nodes(self.nodes[index])
