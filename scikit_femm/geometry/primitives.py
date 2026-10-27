import math
from dataclasses import dataclass, field
import uuid
# import ezdxf
from itertools import pairwise

from numpy import linspace

"""
This class defines the basic entities, which can be used for the geometry description in FEMM. 
In this concept does not need to define a different geometry for electrostatic-magnetic and thermal fields.
"""


class Node:
    """
    A Node identified by (x,y) coordinates, optionally it can contains an id number or a label. The id_number and
    the label can be important to rotate and copy and rotate the selected part of the geometry.
    """

    def __init__(self, x=0.0, y=0.0, id=None, label=None, precision=6, meshsize = 0.1):
        self.x = x
        self.y = y
        self.label = label  # can be used to denote a group of the elements and make some operation with them
        self.precision = precision  # number of the digits, every coordinate represented in the same precision
        self.meshsize = meshsize # mesh size in the same unit class as the model
        if id is None:
            self.id = uuid.uuid4()  # a node has to got a unique id to be translated or moved
        else:
            self.id = id

    def __add__(self, p):
        """Point(x1+x2, y1+y2)"""
        return Node(self.x + p.x, self.y + p.y)

    def __sub__(self, p):
        """Point(x1-x2, y1-y2)"""
        return Node(self.x - p.x, self.y - p.y)

    def __mul__(self, scalar):
        """Point(x1*x2, y1*y2)"""
        return Node(self.x * scalar, self.y * scalar)

    def __str__(self):
        return f"({self.x}, {self.y}, id={self.id},label={self.label})"

    def __repr__(self):
        return f"{self.__class__.__name__}({self.x!r}, {self.y!r}, id={self.id!r},label={self.label!r})"

    def length(self):
        return math.sqrt(self.x ** 2 + self.y ** 2)

    def distance_to(self, p):
        """Calculate the distance between two points."""
        return (self - p).length()

    def as_tuple(self):
        """(x, y)"""
        return (self.x, self.y)

    def clone(self):
        """Return a full copy of this point."""
        return Node(self.x, self.y, self.id, self.label, self.precision)

    def move_xy(self, dx, dy):
        """Move to new (x+dx,y+dy)."""
        self.x = round(self.x + dx, self.precision)
        self.y = round(self.y + dy, self.precision)

    def rotate(self, rad, degrees=False):
        """Rotate counter-clockwise by rad radians.

        Positive y goes *up,* as in traditional mathematics.

        Interestingly, you can use this in y-down computer graphics, if
        you just remember that it turns clockwise, rather than
        counter-clockwise.

        The new position is returned as a new Point.
        """
        if degrees:
            rad = math.radians(rad)

        s, c = [f(rad) for f in (math.sin, math.cos)]
        x, y = (c * self.x - s * self.y, s * self.x + c * self.y)

        return Node(round(x, self.precision), round(y, self.precision), id=self.id)

    def rotate_about(self, p, theta, degrees=False):
        """Rotate counter-clockwise around a point, by theta degrees. The new position is returned as a new Point."""
        result = self.clone()
        result.move_xy(-p.x, -p.y)
        result = result.rotate(theta, degrees)
        result.move_xy(p.x, p.y)
        return result

    def mirror(self, coord=0):
        result = self.clone()

        if coord == 0:
            result.x = -self.x
        if coord == 1:
            result.y = -self.y

        return result


@dataclass
class Line:
    start_pt: Node
    end_pt: Node
    id: uuid.UUID = field(default_factory=uuid.uuid4)

    def selection_point(self):
        m_x = (self.start_pt.x + self.end_pt.x) * 0.5
        m_y = (self.start_pt.y + self.end_pt.y) * 0.5
        return Node(m_x, m_y)

    def distance_to_point(self, px, py):
        """
        This function calculates the minimum distance between a line segment and a point
        https://www.geeksforgeeks.org/minimum-distance-from-a-point-to-the-line-segment-using-vectors/
        """
        # p = Node(px, py)
        # center_pt = (self.start_pt + self.end_pt) / 2
        # d1 = self.start_pt.distance_to(p)
        # d2 = center_pt.distance_to(p)
        # d3 = self.end_pt.distance_to(p)
        # return min(d1, d2, d3)

        A = (self.start_pt.x, self.start_pt.y)
        B = (self.end_pt.x, self.end_pt.y)
        E = (px, py)

        # vector AB
        AB = [None, None]
        AB[0] = B[0] - A[0]
        AB[1] = B[1] - A[1]

        # vector BP
        BE = [None, None]
        BE[0] = E[0] - B[0]
        BE[1] = E[1] - B[1]

        # vector AP
        AE = [None, None]
        AE[0] = E[0] - A[0]
        AE[1] = E[1] - A[1]

        # Variables to store dot product

        # Calculating the dot product
        AB_BE = AB[0] * BE[0] + AB[1] * BE[1]
        AB_AE = AB[0] * AE[0] + AB[1] * AE[1]

        # Minimum distance from
        # point E to the line segment
        reqAns = 0

        # Case 1
        if AB_BE > 0:

            # Finding the magnitude
            y = E[1] - B[1]
            x = E[0] - B[0]
            reqAns = math.sqrt(x * x + y * y)

        # Case 2
        elif AB_AE < 0:
            y = E[1] - A[1]
            x = E[0] - A[0]
            reqAns = math.sqrt(x * x + y * y)

        # Case 3
        else:

            # Finding the perpendicular distance
            x1 = AB[0]
            y1 = AB[1]
            x2 = AE[0]
            y2 = AE[1]
            mod = math.sqrt(x1 * x1 + y1 * y1)
            reqAns = abs(x1 * y2 - y1 * x2) / mod

        return reqAns


@dataclass
class CircleArc:
    start_pt: Node
    center_pt: Node
    end_pt: Node
    id: uuid.UUID = field(default_factory=uuid.uuid4)

    def selection_point(self):
        clamp = self.start_pt.distance_to(self.end_pt) / 2.0
        self.radius = self.start_pt.distance_to(self.center_pt)

        theta = round(math.asin(clamp / self.radius) * 180 / math.pi * 2, 2)
        selection_pt = self.start_pt.rotate_about(self.center_pt, math.radians(theta / 2))
        return selection_pt


@dataclass
class Sector:
    start_pt: Node
    end_pt: Node
    degree: float
    id = uuid.uuid4()

    def convert(self):
        """Converts back the sector into a circle arc. """
        midpoint = Node((self.start_pt.x + self.end_pt.x) / 2, (self.start_pt.y + self.end_pt.y) / 2)
        distance = math.sqrt(((self.end_pt.x - self.start_pt.x) ** 2) + ((self.end_pt.y - self.start_pt.y) ** 2))
        theta = math.atan2(self.end_pt.y - self.start_pt.y, self.end_pt.x - self.start_pt.x) + math.pi / 2
        radius = distance / (2 * math.tan(math.radians(self.degree / 2)))
        center_x = midpoint.x + radius * math.cos(theta)
        center_y = midpoint.y + radius * math.sin(theta)

        return CircleArc(self.start_pt, Node(center_x, center_y), self.end_pt)


class CubicBezier:
    def __init__(
            self,
            start_pt,
            control1,
            control2,
            end_pt,
            attributes: dict = {},
            n_segment=51,
    ):
        self.start_pt = start_pt
        self.control1 = control1
        self.control2 = control2
        self.end_pt = end_pt
        self.id = uuid.uuid4()
        self.attributes = attributes.copy()
        self.n_segment = attributes.get("meshScaling", n_segment)
        self.precision = 1e-5

    def approximate(self):
        X, Y = zip(*(self(ti) for ti in linspace(0, 1, self.n_segment + 1)))

        for Xi, Yi in zip(pairwise(X), pairwise(Y)):
            n0 = Node(Xi[0], Yi[0])
            n1 = Node(Xi[1], Yi[1])
            yield Line(n0, n1)

    def __call__(self, t: float):
        assert (0 <= t) and (t <= 1), f"t [0, 1] not {t}"
        X = (
                (1 - t) ** 3 * self.start_pt.x
                + 3 * (1 - t) ** 2 * t * self.control1.x
                + 3 * (1 - t) * t ** 2 * self.control2.x
                + t ** 3 * self.end_pt.x
        )

        Y = (
                (1 - t) ** 3 * self.start_pt.y
                + 3 * (1 - t) ** 2 * t * self.control1.y
                + 3 * (1 - t) * t ** 2 * self.control2.y
                + t ** 3 * self.end_pt.y
        )

        return X, Y

    def __eq__(self, other):
        """
        If 2 Bezier-Curves have the same set of points, then they are equal.
        """

        if math.dist(self.start_pt, other.start_pt) > self.precision:
            return False

        if math.dist(self.control1, other.control1) > self.precision:
            return False

        if math.dist(self.control2, other.control2) > self.precision:
            return False

        if math.dist(self.end_pt, other.end_pt) > self.precision:
            return False

        return True


# Keep the historical module-level import available during migration.
from .model import Geometry
