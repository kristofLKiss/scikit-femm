"""Thermal boundary models; existing equations and routing retained."""
from __future__ import annotations
import numpy as np
from skfem import BilinearForm, LinearForm
from ...core.general import BoundaryModel

STEFAN_BOLTZMANN = 5.670374419e-8


@BilinearForm
def _boundary_chain(u, v, w):
    return w.metric*w.coefficient*u*v

from .forms import (
    heat_flux_rhs,
    heat_convection_lhs,
    heat_convection_rhs,
    heat_flux_rhs_axisym,
    heat_convection_lhs_axisym,
    heat_convection_rhs_axisym,
)


class HeatDirichletModel(BoundaryModel):
    boundary_type = "constraint"
    time_dependent_parameters = ("T0",)

    def __init__(self, T0=293.15):
        self.T0 = T0

    def constraint_values(self, dofs, **fields):
        return fields.get("T0", self.T0)


class HeatFluxModel(BoundaryModel):
    """Prescribed inward heat flux qn [W/m^2]. Positive qn heats the domain."""

    boundary_type = "weak"
    time_dependent_parameters = ("qn",)

    def __init__(self, qn=0.0):
        self.qn = qn

    def assemble(self, fbasis, **fields):
        qn = fields.get("qn", self.qn)
        geomtype = fields.get("geomtype", "planar")

        if geomtype == "axi":
            return None, heat_flux_rhs_axisym.assemble(fbasis, qn=qn)

        return None, heat_flux_rhs.assemble(
            fbasis,
            qn=qn,
            depth=fields.get("depth", 1.0),
        )


class HeatConvectionModel(BoundaryModel):
    """Linear Robin cooling: -k dT/dn = h*(T - Tinf)."""

    boundary_type = "weak"
    time_dependent_parameters = ("h", "Tinf")

    def __init__(self, h=10.0, Tinf=293.15):
        self.h = h
        self.Tinf = Tinf

    def assemble(self, fbasis, **fields):
        h = fields.get("h", self.h)
        Tinf = fields.get("Tinf", self.Tinf)
        geomtype = fields.get("geomtype", "planar")

        if geomtype == "axi":
            Kb = heat_convection_lhs_axisym.assemble(fbasis, h=h)
            rb = heat_convection_rhs_axisym.assemble(fbasis, h=h, Tinf=Tinf)
            return Kb, rb

        depth = fields.get("depth", 1.0)
        Kb = heat_convection_lhs.assemble(fbasis, h=h, depth=depth)
        rb = heat_convection_rhs.assemble(fbasis, h=h, Tinf=Tinf, depth=depth)
        return Kb, rb


def _temperature_to_kelvin(value, unit: str):
    """Convert scalar/array temperature to Kelvin if unit is Celsius."""
    arr = np.asarray(value, dtype=float)
    unit = str(unit).upper()

    if unit in ("K", "KELVIN"):
        return arr
    if unit in ("C", "CELSIUS"):
        return arr + 273.15

    raise ValueError("temperature_unit must be 'K' or 'C'.")


class HeatRadiationModel(BoundaryModel):
    """linearized thermal radiation boundary condition.
    https://www.electronics-cooling.com/2024/09/tech-brief-radiation-basics-when-does-it-matter/
    Outward heat loss:
        q_rad = eps * sigma_sb * (T^4 - Tinf^4)

    linearization around Tlin:
        q_rad ~= h_rad(Tlin) * (T - Tinf)

    where:
        h_rad = eps * sigma_sb * (Tlin + Tinf) * (Tlin^2 + Tinf^2)

    This gives the same weak-form structure as a Robin condition:
        Kb += int_Gamma h_rad * T * v dGamma
        rb += int_Gamma h_rad * Tinf * v dGamma

    All radiation calculations are performed in Kelvin.
    """

    boundary_type = "weak"
    is_nonlinear = True
    iteration_fields = ("T",)
    time_dependent_parameters = ("emissivity", "Tinf", "Tlin0")

    def __init__(
        self,
        *,
        emissivity=0.8,
        Tinf=293.15,
        Tlin0=None,
        sigma_sb=STEFAN_BOLTZMANN,
        temperature_unit="K",
    ):
        self.emissivity = emissivity
        self.Tinf = Tinf
        self.Tlin0 = Tlin0
        self.sigma_sb = float(sigma_sb)
        self.temperature_unit = str(temperature_unit).upper()

        if self.sigma_sb <= 0.0:
            raise ValueError("sigma_sb must be positive.")

    def _linearization_temperature(self, fbasis, fields, Tinf):
        u_iter = fields.get("u_iter", None)

        if u_iter is not None:
            # Boundary quadrature temperature from the current Picard iterate.
            return np.asarray(fbasis.interpolate(u_iter), dtype=float)

        Tlin0 = fields.get("Tlin0", self.Tlin0)
        if Tlin0 is None:
            return Tinf

        return _temperature_to_kelvin(Tlin0, self.temperature_unit)

    def _radiation_h(self, Tlin, Tinf, emissivity):
        Tlin = np.maximum(np.asarray(Tlin, dtype=float), 1.0)
        Tinf = np.asarray(Tinf, dtype=float)
        eps = np.asarray(emissivity, dtype=float)

        if np.any(eps < 0.0) or np.any(eps > 1.0):
            raise ValueError("Radiation emissivity must be in [0, 1].")

        return eps * self.sigma_sb * (Tlin + Tinf) * (Tlin**2 + Tinf**2)

    def jacobian_correction(self, fbasis, **fields):
        """D(h(T)*(T-Tinf)) minus the already assembled Picard coefficient."""
        raw = np.asarray(fbasis.interpolate(fields['u_iter']), dtype=float)
        t = np.maximum(raw, 1.)
        ti = _temperature_to_kelvin(fields.get('Tinf', self.Tinf), self.temperature_unit)
        eps = np.asarray(fields.get('emissivity', self.emissivity))
        coefficient = np.where(raw > 1., eps*self.sigma_sb*(3*t*t+2*t*ti+ti*ti)*(raw-ti), 0.)
        metric = (2*np.pi*(fbasis.global_coordinates()[0]+1e-12)
                  if fields.get('geomtype', 'planar') == 'axi' else fields.get('depth', 1.))
        return _boundary_chain.assemble(fbasis, coefficient=coefficient, metric=metric)

    def assemble(self, fbasis, **fields):
        emissivity = fields.get("emissivity", self.emissivity)
        Tinf = _temperature_to_kelvin(
            fields.get("Tinf", self.Tinf),
            self.temperature_unit,
        )
        Tinf = np.broadcast_to(Tinf, fbasis.dx.shape)
        Tlin = self._linearization_temperature(fbasis, fields, Tinf)
        h_rad = self._radiation_h(Tlin, Tinf, emissivity)

        geomtype = fields.get("geomtype", "planar")

        if geomtype == "axi":
            Kb = heat_convection_lhs_axisym.assemble(fbasis, h=h_rad)
            rb = heat_convection_rhs_axisym.assemble(fbasis, h=h_rad, Tinf=Tinf)
            return Kb, rb

        depth = fields.get("depth", 1.0)
        Kb = heat_convection_lhs.assemble(fbasis, h=h_rad, depth=depth)
        rb = heat_convection_rhs.assemble(fbasis, h=h_rad, Tinf=Tinf, depth=depth)
        return Kb, rb


class HeatConvectionRadiationModel(HeatRadiationModel):
    """Combined third-kind convection + linearized radiation boundary.

    Outward heat loss:
        q_loss = h * (T - Tinf)
               + eps * sigma_sb * (T^4 - Tinf^4)

    Picard form:
        q_loss ~= (h + h_rad(Tlin)) * (T - Tinf)
    """

    boundary_type = "weak"
    is_nonlinear = True
    iteration_fields = ("T",)
    time_dependent_parameters = ("h", "emissivity", "Tinf", "Tlin0")

    def __init__(
        self,
        *,
        h=10.0,
        emissivity=0.8,
        Tinf=293.15,
        Tlin0=None,
        sigma_sb=STEFAN_BOLTZMANN,
        temperature_unit="K",
    ):
        super().__init__(
            emissivity=emissivity,
            Tinf=Tinf,
            Tlin0=Tlin0,
            sigma_sb=sigma_sb,
            temperature_unit=temperature_unit,
        )
        self.h = h

    @BilinearForm
    def heat_convection_radiation_lhs(u, v, w):
        h_rad = (
                w.emissivity
                * w.sigma_sb
                * (w.Tlin + w.Tinf)
                * (w.Tlin ** 2 + w.Tinf ** 2)
        )
        h_total = w.h + h_rad
        return w.depth * h_total * u * v

    @LinearForm
    def heat_convection_radiation_rhs(v, w):
        h_rad = (
                w.emissivity
                * w.sigma_sb
                * (w.Tlin + w.Tinf)
                * (w.Tlin ** 2 + w.Tinf ** 2)
        )
        h_total = w.h + h_rad
        return w.depth * h_total * w.Tinf * v

    @BilinearForm
    def heat_convection_radiation_lhs_axisym(u, v, w):
        r = w.x[0] + 1.0e-12
        h_rad = (
                w.emissivity
                * w.sigma_sb
                * (w.Tlin + w.Tinf)
                * (w.Tlin ** 2 + w.Tinf ** 2)
        )
        h_total = w.h + h_rad
        return 2.0 * np.pi * r * h_total * u * v

    @LinearForm
    def heat_convection_radiation_rhs_axisym(v, w):
        r = w.x[0] + 1.0e-12
        h_rad = (
                w.emissivity
                * w.sigma_sb
                * (w.Tlin + w.Tinf)
                * (w.Tlin ** 2 + w.Tinf ** 2)
        )
        h_total = w.h + h_rad
        return 2.0 * np.pi * r * h_total * w.Tinf * v

    def jacobian_correction(self, fbasis, **fields):
        # Preserve this class's existing problem_type routing, raw Kelvin
        # values, constant sigma and lack of a clamp; do not repair its physics.
        t = np.asarray(fbasis.interpolate(fields['u_iter']), dtype=float)
        ti = self.Tinf
        coefficient = self.emissivity*STEFAN_BOLTZMANN*(3*t*t+2*t*ti+ti*ti)*(t-ti)
        axisymmetric = str(fields.get('problem_type', None)).lower() in ('axi', 'axisym', 'axisymmetric')
        metric = 2*np.pi*(fbasis.global_coordinates()[0]+1e-12) if axisymmetric else fields.get('depth', 1.)
        return _boundary_chain.assemble(fbasis, coefficient=coefficient, metric=metric)

    def assemble(self, fbasis, **fields):
        h = self.h
        Tinf = self.Tinf

        if "u_iter" in fields and fields["u_iter"] is not None:
            Tlin = fbasis.interpolate(fields["u_iter"])
        else:
            Tlin = self.Tlin0 if self.Tlin0 is not None else self.Tinf

        common = dict(
            h=h,
            Tinf=Tinf,
            Tlin=Tlin,
            emissivity=self.emissivity,
            sigma_sb=STEFAN_BOLTZMANN,
        )

        problem_type = fields.get("problem_type", None)

        if str(problem_type).lower() in ("axi", "axisym", "axisymmetric"):
            Kb = self.heat_convection_radiation_lhs_axisym.assemble(
                fbasis,
                **common,
            )
            rb = self.heat_convection_radiation_rhs_axisym.assemble(
                fbasis,
                **common,
            )
        else:
            depth = fields.get("depth", 1.0)
            Kb = self.heat_convection_radiation_lhs.assemble(
                fbasis,
                depth=depth,
                **common,
            )
            rb = self.heat_convection_radiation_rhs.assemble(
                fbasis,
                depth=depth,
                **common,
            )

        return Kb, rb
