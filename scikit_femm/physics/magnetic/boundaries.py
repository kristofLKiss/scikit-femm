"""Magnetic boundary constraints and prescribed tangential fields."""
from ...core.general import BoundaryModel
from .forms import magnetic_neumann_rhs, magnetic_arc_sine_Ht_rhs


class MagneticNeumannModel(BoundaryModel):
    boundary_type = "weak"
    time_dependent_parameters = ("g",)
    def __init__(self, g=0.0):
        self.g = g
    def assemble(self, fbasis, **fields):
        g = fields.get("g",self.g) # reads it if explicitly given in a time-stepping solver. Otherwise the stored parameter is used
        rb = magnetic_neumann_rhs.assemble(fbasis, g=g)
        return None, rb


class MagneticDirichletModel(BoundaryModel):
    boundary_type = "constraint"
    time_dependent_parameters = ("A0",)
    def __init__(self, A0=0.0):
        self.A0 = A0
    def constraint_values(self, dofs, **fields):
        return fields.get("A0", self.A0)


class MagneticArcSineTangentialHModel(BoundaryModel):
    boundary_type = "weak"
    time_dependent_parameters = ("H0", "phase")
    def __init__(
        self,
        *,
        center,
        H0,
        mode=1,
        phase=0.0,
    ):
        """
        Prescribe tangential H on a circular arc:

            H_t(theta) = H0 * sin(mode * theta + phase)

        Parameters
        ----------
        center:
            (cx, cy), circle center in model coordinates after unit conversion.
            this should be SI-coordinate consistent with self.skmesh.p.
        H0:
            Amplitude of tangential magnetic field strength [A/m].
        mode:
            Harmonic index along angular coordinate.
        phase:
            Phase in radians.
        """
        self.cx = float(center[0])
        self.cy = float(center[1])
        self.H0 = H0
        self.mode = float(mode)
        self.phase = phase

    def assemble(self, fbasis, **fields):
        H0 = fields.get("H0", self.H0)
        phase = fields.get("phase", self.phase)
        rb = magnetic_arc_sine_Ht_rhs.assemble(
            fbasis,
            cx=self.cx,
            cy=self.cy,
            H0=H0,
            mode=self.mode,
            phase=float(phase),
        )
        return None, rb


class ProbeBoundaryModel(BoundaryModel):
    """
    Boundary model used only for postprocessing/probing. It will force a mesh contribution.
    It does not create a named boundary upon assembly, but it can be assembled upon postprocessing.
    """
    boundary_type = "probe"
    time_dependent_parameters = ()

    def assemble(self, fbasis, **fields):
        return None, None
