"""FEMM-style entity metadata used by the mesh compatibility facade."""

from ..geometry.primitives import CircleArc, Line, Node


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
