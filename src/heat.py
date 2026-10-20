from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Optional, Sequence

import numpy as np
from skfem import Basis, FacetBasis, BilinearForm, LinearForm
from skfem.helpers import grad, dot

from Project.src.general import Material, BoundaryModel, AnalysisDomain, FemmFields

STEFAN_BOLTZMANN = 5.670374419e-8

# -----------------------------------------------------------------------------
# Thermal constitutive models and materials
# -----------------------------------------------------------------------------


class ThermalConstitutiveModel:
    """Base class for thermal material laws.

    The thermal assembler calls only these coefficient providers:
        - conductivity(...): returns lambda/k per element
        - density(...): returns rho per element
        - heat_capacity(...): returns cp per element
        - update_state(...): optional history update after convergence

    Linearity flags mean linearity with respect to the current thermal Picard
    unknown, not spatial constancy.  For example, k(x) is still stiffness-linear;
    k(T_iter) is stiffness-nonlinear.
    """

    stiffness_linear: bool = True
    mass_linear: bool = True
    is_history_dependent: bool = False

    external_fields: tuple[str, ...] = ()
    iteration_fields: tuple[str, ...] = ()
    state_update_fields: tuple[str, ...] = ()

    @property
    def required_fields(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(self.external_fields + self.iteration_fields))

    @property
    def commit_fields(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(
            self.external_fields
            + self.iteration_fields
            + self.state_update_fields
        ))

    def initialize_state(self, n_elements: int, **kwargs) -> Any:
        return None

    def conductivity(self, *, n_elements: int, state: Any = None, **fields) -> np.ndarray:
        raise NotImplementedError(
            f"{self.__class__.__name__}.conductivity() is not implemented."
        )

    def heat_capacity(self, *, n_elements: int, state: Any = None, **fields) -> np.ndarray:
        raise NotImplementedError(
            f"{self.__class__.__name__}.heat_capacity() is not implemented."
        )

    def density(self, *, n_elements: int, state: Any = None, **fields) -> np.ndarray:
        return np.ones(n_elements, dtype=float)

    def update_state(self, *, state: Any = None, **fields) -> Any:
        if self.is_history_dependent:
            raise NotImplementedError(
                f"{self.__class__.__name__}.update_state() is not implemented, "
                "but the model is marked history-dependent."
            )
        return state

    def _as_element_array(self, name: str, value: Any, n_elements: int) -> np.ndarray:
        arr = np.asarray(value, dtype=float)

        if arr.ndim == 0:
            return np.full(n_elements, float(arr), dtype=float)

        if arr.ndim != 1:
            raise ValueError(
                f"Field '{name}' must be scalar or 1D array. Got shape {arr.shape}."
            )

        if arr.size != n_elements:
            raise ValueError(
                f"Field '{name}' has size {arr.size}, expected {n_elements}."
            )

        return arr


class ConstantThermalModel(ThermalConstitutiveModel):
    """Constant isotropic thermal model."""

    stiffness_linear = True
    mass_linear = True

    def __init__(self, *, k: float, rho: float = 1.0, cp: float = 1.0):
        self.k0 = float(k)
        self.rho0 = float(rho)
        self.cp0 = float(cp)

        if self.k0 <= 0.0:
            raise ValueError("k must be positive.")
        if self.rho0 <= 0.0:
            raise ValueError("rho must be positive.")
        if self.cp0 <= 0.0:
            raise ValueError("cp must be positive.")

    def conductivity(self, *, n_elements: int, state: Any = None, **fields) -> np.ndarray:
        return np.full(n_elements, self.k0, dtype=float)

    def heat_capacity(self, *, n_elements: int, state: Any = None, **fields) -> np.ndarray:
        return np.full(n_elements, self.cp0, dtype=float)

    def density(self, *, n_elements: int, state: Any = None, **fields) -> np.ndarray:
        return np.full(n_elements, self.rho0, dtype=float)

    def __str__(self):
        return f"ConstantThermalModel(k={self.k0}, rho={self.rho0}, cp={self.cp0})"


class TemperatureDependentThermalModel(ThermalConstitutiveModel):
    """Temperature-dependent isotropic thermal material model.

    Tables are interpreted as functions of temperature in Celsius by default:

        k  = k(T)
        cp = cp(T)
        rho = constant rho0

    Returned arrays are elementwise arrays of shape (n_elements,).
    """

    stiffness_linear = False
    mass_linear = False
    is_history_dependent = False

    external_fields = ()
    iteration_fields = ("T",)
    state_update_fields = ()

    def __init__(
        self,
        *,
        Tax_lambda: Sequence[float],
        lambdaval: Sequence[float],
        Tax_cp: Sequence[float],
        cpval: Sequence[float],
        rho: float = 7850.0,
        temperature_unit: str = "C",
    ):
        self.rho0 = float(rho)
        if self.rho0 <= 0.0:
            raise ValueError("rho must be positive.")

        self.temperature_unit = str(temperature_unit).upper()
        if self.temperature_unit not in ("C", "K"):
            raise ValueError("temperature_unit must be 'C' or 'K'.")

        self.Tax_lambda = np.asarray(Tax_lambda, dtype=float)
        self.lambdaval = np.asarray(lambdaval, dtype=float)
        self.Tax_cp = np.asarray(Tax_cp, dtype=float)
        self.cpval = np.asarray(cpval, dtype=float)

        self._validate_table(self.Tax_lambda, self.lambdaval, "lambda")
        self._validate_table(self.Tax_cp, self.cpval, "cp")

        order = np.argsort(self.Tax_lambda)
        self.Tax_lambda = self.Tax_lambda[order]
        self.lambdaval = self.lambdaval[order]

        order = np.argsort(self.Tax_cp)
        self.Tax_cp = self.Tax_cp[order]
        self.cpval = self.cpval[order]

        if np.any(np.diff(self.Tax_lambda) <= 0.0):
            raise ValueError("Tax_lambda must contain strictly increasing unique values.")
        if np.any(np.diff(self.Tax_cp) <= 0.0):
            raise ValueError("Tax_cp must contain strictly increasing unique values.")

    @staticmethod
    def _validate_table(Tax, values, name: str):
        if Tax.ndim != 1 or values.ndim != 1:
            raise ValueError(f"{name} table arrays must be 1D.")
        if Tax.size != values.size:
            raise ValueError(
                f"{name} table axis and values must have the same length: "
                f"got {Tax.size} and {values.size}."
            )
        if Tax.size < 2:
            raise ValueError(f"{name} table must contain at least two points.")
        if not np.all(np.isfinite(Tax)):
            raise ValueError(f"{name} temperature axis contains non-finite values.")
        if not np.all(np.isfinite(values)):
            raise ValueError(f"{name} table contains non-finite values.")
        if np.any(values <= 0.0):
            raise ValueError(f"{name} values must be positive.")

    def _temperature_celsius(self, T: Any) -> np.ndarray:
        T = np.asarray(T, dtype=float)
        if self.temperature_unit == "K":
            return T - 273.15
        return T

    def conductivity(self, *, n_elements: int, state: Any = None, **fields) -> np.ndarray:
        if "T" not in fields:
            raise ValueError("TemperatureDependentThermalModel requires field 'T'.")

        T = self._as_element_array("T", fields["T"], n_elements)
        T_c = self._temperature_celsius(T)
        return np.interp(T_c, self.Tax_lambda, self.lambdaval)

    def heat_capacity(self, *, n_elements: int, state: Any = None, **fields) -> np.ndarray:
        if "T" not in fields:
            raise ValueError("TemperatureDependentThermalModel requires field 'T'.")

        T = self._as_element_array("T", fields["T"], n_elements)
        T_c = self._temperature_celsius(T)
        return np.interp(T_c, self.Tax_cp, self.cpval)

    def density(self, *, n_elements: int, state: Any = None, **fields) -> np.ndarray:
        return np.full(n_elements, self.rho0, dtype=float)

    def __str__(self):
        return (
            "TemperatureDependentThermalModel("
            f"n_lambda={self.Tax_lambda.size}, "
            f"n_cp={self.Tax_cp.size}, "
            f"rho={self.rho0}, "
            f"temperature_unit='{self.temperature_unit}')"
        )


@dataclass(kw_only=True)
class HeatMaterial(Material):
    """Thermal material wrapper used by HeatProblem."""

    constitutive_model: ThermalConstitutiveModel | None = None

    k: Any = 1.0
    rho: Any = 1.0
    cp: Any = 1.0
    q: Any = 0.0

    state: Any = None
    runtime_parameters: tuple[str, ...] = ("k", "rho", "cp", "q")

    @property
    def is_stiffness_linear(self) -> bool:
        if self.constitutive_model is None:
            return True
        return bool(self.constitutive_model.stiffness_linear)

    @property
    def is_mass_linear(self) -> bool:
        if self.constitutive_model is None:
            return True
        return bool(self.constitutive_model.mass_linear)

    @property
    def is_stiffness_nonlinear(self) -> bool:
        return not self.is_stiffness_linear

    @property
    def is_mass_nonlinear(self) -> bool:
        return not self.is_mass_linear

    @property
    def is_linear(self) -> bool:
        return self.is_stiffness_linear and self.is_mass_linear

    @property
    def is_history_dependent(self) -> bool:
        if self.constitutive_model is None:
            return False
        return bool(self.constitutive_model.is_history_dependent)

    @property
    def external_fields(self):
        if self.constitutive_model is None:
            return ()
        return self.constitutive_model.external_fields

    @property
    def iteration_fields(self):
        if self.constitutive_model is None:
            return ()
        return self.constitutive_model.iteration_fields

    @property
    def state_update_fields(self):
        if self.constitutive_model is None:
            return ()
        return self.constitutive_model.state_update_fields

    @property
    def required_fields(self):
        if self.constitutive_model is None:
            return ()
        return self.constitutive_model.required_fields

    @property
    def commit_fields(self):
        if self.constitutive_model is None:
            return ()
        return self.constitutive_model.commit_fields

    def initialize_state(self, n_elements: int, **fields) -> None:
        if self.constitutive_model is None:
            self.state = None
            return

        self.state = self.constitutive_model.initialize_state(
            n_elements=n_elements,
            **fields,
        )

    def conductivity(self, *, n_elements: int, **fields):
        if self.constitutive_model is None:
            return self.k
        if self.state is None and self.is_history_dependent:
            self.initialize_state(n_elements=n_elements, **fields)
        return self.constitutive_model.conductivity(
            n_elements=n_elements,
            state=self.state,
            **fields,
        )

    def heat_capacity(self, *, n_elements: int, **fields):
        if self.constitutive_model is None:
            return self.cp
        if self.state is None and self.is_history_dependent:
            self.initialize_state(n_elements=n_elements, **fields)
        return self.constitutive_model.heat_capacity(
            n_elements=n_elements,
            state=self.state,
            **fields,
        )

    def density(self, *, n_elements: int, **fields):
        if self.constitutive_model is None:
            return self.rho
        if self.state is None and self.is_history_dependent:
            self.initialize_state(n_elements=n_elements, **fields)
        return self.constitutive_model.density(
            n_elements=n_elements,
            state=self.state,
            **fields,
        )

    def update_state(self, **fields) -> None:
        if self.constitutive_model is None:
            return
        self.state = self.constitutive_model.update_state(
            state=self.state,
            **fields,
        )


# -----------------------------------------------------------------------------
# Boundary models
# -----------------------------------------------------------------------------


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
    time_dependent_parameters = ("h", "emissivity", "Tinf", "Tlin0")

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
            return np.asarray(fbasis.interpolate(u_iter).value, dtype=float)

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

    def assemble(self, fbasis, **fields):
        emissivity = fields.get("emissivity", self.emissivity)
        Tinf = _temperature_to_kelvin(
            fields.get("Tinf", self.Tinf),
            self.temperature_unit,
        )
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

    def assemble(self, fbasis, **fields):
        h = self.h
        Tinf = self.Tinf

        if "u_iter" in fields and fields["u_iter"] is not None:
            Tlin = fbasis.interpolate(fields["u_iter"])
        else:
            Tlin = self.Tlin0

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
# -----------------------------------------------------------------------------
# Weak forms
# -----------------------------------------------------------------------------


def heat_stiffness_planar(u, v, w):
    return w.depth * w.k * dot(grad(u), grad(v))


def heat_capacity_planar(u, v, w):
    return w.depth * w.rho_cp * u * v


def heat_source_planar(v, w):
    return w.depth * w.q * v


def heat_stiffness_axisym(u, v, w):
    r = w.x[0] + 1e-12
    return 2.0 * np.pi * r * w.k * dot(grad(u), grad(v))


def heat_capacity_axisym(u, v, w):
    r = w.x[0] + 1e-12
    return 2.0 * np.pi * r * w.rho_cp * u * v


def heat_source_axisym(v, w):
    r = w.x[0] + 1e-12
    return 2.0 * np.pi * r * w.q * v


@LinearForm
def heat_flux_rhs(v, w):
    return w.depth * w.qn * v


@BilinearForm
def heat_convection_lhs(u, v, w):
    return w.depth * w.h * u * v


@LinearForm
def heat_convection_rhs(v, w):
    return w.depth * w.h * w.Tinf * v


@LinearForm
def heat_flux_rhs_axisym(v, w):
    r = w.x[0] + 1e-12
    return 2.0 * np.pi * r * w.qn * v


@BilinearForm
def heat_convection_lhs_axisym(u, v, w):
    r = w.x[0] + 1e-12
    return 2.0 * np.pi * r * w.h * u * v


@LinearForm
def heat_convection_rhs_axisym(v, w):
    r = w.x[0] + 1e-12
    return 2.0 * np.pi * r * w.h * w.Tinf * v


# -----------------------------------------------------------------------------
# Heat problem
# -----------------------------------------------------------------------------


class HeatProblem:
    """Scalar transient thermal problem compatible with Solver.

    Supports both constructor styles:

        HeatProblem(skmesh=..., elemtype=..., materials=...)

    and the legacy convenience style:

        HeatProblem(existing_problem, materials=...)
    """

    def __init__(
        self,
        problem=None,
        *,
        skmesh=None,
        elemtype=None,
        materials: dict[str, HeatMaterial],
        boundaries: Optional[dict[str, Any]] = None,
        geomtype: str | None = None,
        depth: float | None = None,
        precision: float = 1e-8,
        dtype=np.float64,
    ):
        self.field = FemmFields.HEAT_FLOW
        self.domain = AnalysisDomain.TIME
        self.precision = float(precision)

        if problem is not None:
            skmesh = problem.skmesh if skmesh is None else skmesh
            elemtype = problem.elemtype if elemtype is None else elemtype
            geomtype = getattr(problem, "geomtype", "planar") if geomtype is None else geomtype
            depth = float(getattr(problem, "depth", 1.0)) if depth is None else depth

            # Geometry references are useful for visualization overlays.
            self.unit = getattr(problem, "unit", 1.0)
            self.nodes = getattr(problem, "nodes", {})
            self.lines = getattr(problem, "lines", {})
            self.arcs = getattr(problem, "arcs", {})
            self.blocklabels = getattr(problem, "blocklabels", {})
        else:
            self.unit = 1.0
            self.nodes = {}
            self.lines = {}
            self.arcs = {}
            self.blocklabels = {}

        self.skmesh = skmesh
        self.elemtype = elemtype
        self.geomtype = "planar" if geomtype is None else geomtype
        self.depth = 1.0 if depth is None else float(depth)

        self.boundaries = boundaries or {}
        self.materials = materials

        self.fields: dict[str, Any] = {}
        self.material_runtime: dict[str, dict[str, Any]] = {}
        self.boundary_runtime: dict[str, dict[str, Any]] = {}

        self.Klinearproblem = True
        self.Mlinearproblem = True
        self.linearproblem = True

        self.K_linear = None
        self.K_nonlinear = None
        self.M_linear = None
        self.M_nonlinear = None
        self.rhs_total = None
        self.dtype = dtype

        # Keep compatibility with the current Solver.prepare_step(), which may
        # still inspect circuit_terms before calling assemble_circuit_terms().
        self.circuit_terms = []

        if self.skmesh is None:
            raise RuntimeError("HeatProblem requires skmesh.")
        if self.elemtype is None:
            raise RuntimeError("HeatProblem requires elemtype.")

        if self.geomtype == "planar":
            self.stiffness = BilinearForm(heat_stiffness_planar, dtype=self.dtype)
            self.mass = BilinearForm(heat_capacity_planar, dtype=self.dtype)
            self.rhs = LinearForm(heat_source_planar, dtype=self.dtype)
        elif self.geomtype == "axi":
            self.stiffness = BilinearForm(heat_stiffness_axisym, dtype=self.dtype)
            self.mass = BilinearForm(heat_capacity_axisym, dtype=self.dtype)
            self.rhs = LinearForm(heat_source_axisym, dtype=self.dtype)
        else:
            raise NotImplementedError(
                f"HeatProblem not implemented for geomtype={self.geomtype!r}."
            )

    @property
    def has_circuits(self) -> bool:
        return False

    @property
    def has_nonlinear_boundaries(self) -> bool:
        return any(
            bool(getattr(bc.model, "is_nonlinear", False))
            for bc in self.boundaries.values()
        )

    def assemble_circuit_terms(self):
        self.circuit_terms = []
        return None

    @classmethod
    def from_problem(
        cls,
        problem,
        materials: dict[str, HeatMaterial],
        *,
        boundaries: Optional[dict[str, Any]] = None,
        precision: float = 1e-8,
        dtype=np.float64,
    ):
        return cls(
            problem,
            materials=materials,
            boundaries=problem.boundaries if boundaries is None else boundaries,
            precision=precision,
            dtype=dtype,
        )

    # ------------------------------------------------------------------
    # Local element values and runtime values
    # ------------------------------------------------------------------

    def _localize_element_value(self, value, elems, *, name: str, dtype=float):
        n_total = self.skmesh.t.shape[1]
        n_local = len(elems)

        if np.isscalar(value):
            return dtype(value)

        arr = np.asarray(value, dtype=dtype)

        if arr.ndim == 0:
            return arr.item()

        if arr.ndim != 1:
            raise ValueError(
                f"Element value '{name}' must be scalar or 1D array. "
                f"Got shape {arr.shape}."
            )

        if arr.size == n_total:
            return arr[elems].reshape(-1, 1)

        if arr.size == n_local:
            return arr.reshape(-1, 1)

        raise ValueError(
            f"Element value '{name}' has length {arr.size}; expected "
            f"{n_total} total elements or {n_local} local elements."
        )

    def _subdomain_value(self, mat_name: str, value, quantity_name: str):
        elems = self.skmesh.subdomains[mat_name]
        return self._localize_element_value(
            value,
            elems,
            name=f"{mat_name}.{quantity_name}",
            dtype=float,
        )

    def _runtime_value(self, value, *, default=None):
        """Evaluate scalar/callable/dict runtime values without breaking arrays.

        Arrays/lists are intentionally returned unchanged because in thermal
        coupling they often represent elementwise fields, not time series.
        The generic Solver may still pre-evaluate time series in
        material_runtime once it is generalized.
        """

        if value is None:
            return default

        fields = self.fields
        step_index = int(fields.get("step_index", fields.get("time_index", 0)))
        step_value = float(fields.get("step_value", fields.get("physical_time", 0.0)))

        if callable(value):
            for args in ((step_value, fields), (step_value,), (fields,)):
                try:
                    return value(*args)
                except TypeError:
                    continue
            return value()

        if isinstance(value, dict):
            if step_index in value:
                return value[step_index]
            if step_value in value:
                return value[step_value]
            raise KeyError(
                f"Runtime value has no key for step_index={step_index} "
                f"or step_value={step_value}."
            )

        return value

    def _gather_fields(self, mat, elems, field_names=None):
        fields = {}

        if field_names is None:
            field_names = getattr(mat, "required_fields", ())

        for name in field_names:
            if name not in self.fields:
                raise ValueError(
                    f"Missing field '{name}' for heat material "
                    f"'{mat.material_name}'. Available fields: {list(self.fields.keys())}."
                )

            value = self._localize_element_value(
                self.fields[name],
                elems,
                name=name,
                dtype=float,
            )

            fields[name] = np.asarray(value, dtype=float).reshape(-1)

        return fields

    def _as_element_coefficient(self, name: str, value, n_elements: int, mat_name: str):
        arr = np.asarray(value, dtype=float)

        if arr.ndim == 0:
            return np.full(n_elements, float(arr), dtype=float)

        arr = arr.reshape(-1)

        if arr.size != n_elements:
            raise ValueError(
                f"Heat material '{mat_name}' returned '{name}' with size "
                f"{arr.size}, expected {n_elements}."
            )

        return arr

    def zero_stiffness_like(self, basis):
        return 0 * self.stiffness.assemble(
            basis,
            k=np.ones((basis.nelems, 1)),
            depth=self.depth,
        )

    def zero_mass_like(self, basis):
        return 0 * self.mass.assemble(
            basis,
            rho_cp=np.ones((basis.nelems, 1)),
            depth=self.depth,
        )

    # ------------------------------------------------------------------
    # Material operator assembly
    # ------------------------------------------------------------------

    def assemble_material_stiffness(self, *, basis, mat, elems, fields=None):
        if fields is None:
            fields = {}

        n_elements = len(elems)
        k = mat.conductivity(n_elements=n_elements, **fields)
        k = self._as_element_coefficient("k", k, n_elements, mat.material_name)

        return self.stiffness.assemble(
            basis,
            k=k.reshape(-1, 1),
            depth=self.depth,
        )

    def assemble_material_mass(self, *, basis, mat, elems, fields=None):
        if fields is None:
            fields = {}

        n_elements = len(elems)

        rho = mat.density(n_elements=n_elements, **fields)
        cp = mat.heat_capacity(n_elements=n_elements, **fields)

        rho = self._as_element_coefficient("rho", rho, n_elements, mat.material_name)
        cp = self._as_element_coefficient("cp", cp, n_elements, mat.material_name)

        rho_cp = rho * cp

        return self.mass.assemble(
            basis,
            rho_cp=rho_cp.reshape(-1, 1),
            depth=self.depth,
        )

    def _refresh_linearity_flags(self):
        self.Klinearproblem = all(
            getattr(mat, "is_stiffness_linear", True)
            for mat in self.materials.values()
        )
        self.Mlinearproblem = all(
            getattr(mat, "is_mass_linear", True)
            for mat in self.materials.values()
        )
        self.linearproblem = self.Klinearproblem and self.Mlinearproblem

    def assemble_stiffness_linear(self):
        self.K_linear = None
        self.K_nonlinear = None
        self._refresh_linearity_flags()

        for name, mat in self.materials.items():
            if name not in self.skmesh.subdomains:
                raise KeyError(f"Heat material '{name}' not found in mesh subdomains.")

            elems = self.skmesh.subdomains[name]
            basis = Basis(self.skmesh, self.elemtype, elements=name)

            if mat.is_stiffness_linear:
                fields = self._gather_fields(mat, elems)
                K = self.assemble_material_stiffness(
                    basis=basis,
                    mat=mat,
                    elems=elems,
                    fields=fields,
                )
            else:
                K = self.zero_stiffness_like(basis)

            self.K_linear = K if self.K_linear is None else self.K_linear + K

        return self.K_linear

    def assemble_stiffness_nonlinear(self):
        self.K_nonlinear = None

        for name, mat in self.materials.items():
            if name not in self.skmesh.subdomains:
                raise KeyError(f"Heat material '{name}' not found in mesh subdomains.")

            if mat.is_stiffness_linear:
                continue

            elems = self.skmesh.subdomains[name]
            basis = Basis(self.skmesh, self.elemtype, elements=name)
            fields = self._gather_fields(mat, elems)

            K = self.assemble_material_stiffness(
                basis=basis,
                mat=mat,
                elems=elems,
                fields=fields,
            )

            self.K_nonlinear = K if self.K_nonlinear is None else self.K_nonlinear + K

        return self.K_nonlinear

    def assemble_mass_linear(self):
        self.M_linear = None
        self.M_nonlinear = None
        self._refresh_linearity_flags()

        for name, mat in self.materials.items():
            if name not in self.skmesh.subdomains:
                raise KeyError(f"Heat material '{name}' not found in mesh subdomains.")

            elems = self.skmesh.subdomains[name]
            basis = Basis(self.skmesh, self.elemtype, elements=name)

            if mat.is_mass_linear:
                fields = self._gather_fields(mat, elems)
                M = self.assemble_material_mass(
                    basis=basis,
                    mat=mat,
                    elems=elems,
                    fields=fields,
                )
            else:
                M = self.zero_mass_like(basis)

            self.M_linear = M if self.M_linear is None else self.M_linear + M

        return self.M_linear

    def assemble_mass_nonlinear(self):
        self.M_nonlinear = None

        for name, mat in self.materials.items():
            if name not in self.skmesh.subdomains:
                raise KeyError(f"Heat material '{name}' not found in mesh subdomains.")

            if mat.is_mass_linear:
                continue

            elems = self.skmesh.subdomains[name]
            basis = Basis(self.skmesh, self.elemtype, elements=name)
            fields = self._gather_fields(mat, elems)

            M = self.assemble_material_mass(
                basis=basis,
                mat=mat,
                elems=elems,
                fields=fields,
            )

            self.M_nonlinear = M if self.M_nonlinear is None else self.M_nonlinear + M

        return self.M_nonlinear

    def assemble_mass(self):
        """Backward-compatible wrapper."""
        return self.assemble_mass_linear()

    def assemble_source_rhs(self):
        self.rhs_total = None

        for name, mat in self.materials.items():
            if name not in self.skmesh.subdomains:
                raise KeyError(f"Heat material '{name}' not found in mesh subdomains.")

            basis = Basis(self.skmesh, self.elemtype, elements=name)

            runtime = self.material_runtime.get(name, {})
            q_value = runtime.get("q", mat.q)
            q_value = self._runtime_value(q_value, default=mat.q)
            q = self._subdomain_value(name, q_value, "q")

            r = self.rhs.assemble(
                basis,
                q=q,
                depth=self.depth,
            )

            self.rhs_total = r if self.rhs_total is None else self.rhs_total + r

        return self.rhs_total

    # ------------------------------------------------------------------
    # Boundary assembly
    # ------------------------------------------------------------------

    def assemble_boundaries(self, *, u_iter=None):
        basis = Basis(self.skmesh, self.elemtype)
        Kb_total = None
        rb_total = None
        D_all = []
        x = np.zeros(basis.N, dtype=self.dtype)

        for name, bc in self.boundaries.items():
            model = bc.model
            runtime = self.boundary_runtime.get(name, {})
            fields = {
                **self.fields,
                **runtime,
                "depth": self.depth,
                "geomtype": self.geomtype,
                "u_iter": u_iter,
            }

            if model.boundary_type == "probe":
                continue

            if model.boundary_type == "weak":
                fbasis = FacetBasis(self.skmesh, self.elemtype, facets=name)
                Kb, rb = model.assemble(fbasis, **fields)

                if Kb is not None:
                    Kb_total = Kb if Kb_total is None else Kb_total + Kb
                if rb is not None:
                    rb_total = rb if rb_total is None else rb_total + rb

            elif model.boundary_type == "constraint":
                dofs = basis.get_dofs(name)
                val = model.constraint_values(dofs, **fields)
                if val is None:
                    continue

                idx = dofs.all()
                x[idx] = val
                D_all.extend(idx)

            else:
                raise ValueError(
                    f"Unknown heat boundary_type={model.boundary_type!r} "
                    f"on boundary {name!r}."
                )

        D_all = np.unique(np.asarray(D_all, dtype=int)) if D_all else None
        return Kb_total, rb_total, D_all, x

    # ------------------------------------------------------------------
    # Iteration field providers
    # ------------------------------------------------------------------

    def compute_T_elem(self, u):
        """Return elementwise temperature from the current FE solution."""
        basis = Basis(self.skmesh, self.elemtype)
        uh = basis.interpolate(u)
        Tq = np.asarray(uh.value, dtype=float)

        if Tq.ndim == 1:
            return Tq.astype(float)

        return np.mean(Tq, axis=-1).astype(float)
