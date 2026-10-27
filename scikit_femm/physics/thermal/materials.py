"""Thermal constitutive laws and material-owned meshing policy wrappers."""
from __future__ import annotations
from dataclasses import dataclass
from typing import Any, Sequence
import numpy as np
from ...core.general import Material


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

    def temperature_derivatives(self, *, n_elements, state=None, **fields):
        """Derivatives (dk/dT, d(rho*cp)/dT) of an element-local law."""
        from ...solvers.tangents import local_derivative
        if self.is_history_dependent:
            raise ValueError('Newton requires a validated trial/commit tangent contract.')
        if 'T' not in self.iteration_fields:
            return np.zeros(n_elements), np.zeros(n_elements)
        def evaluate(t, capacity=False):
            kwargs = dict(n_elements=n_elements, state=state, **{**fields, 'T': t})
            if capacity:
                return self.density(**kwargs)*self.heat_capacity(**kwargs)
            return self.conductivity(**kwargs)
        return (local_derivative(evaluate, fields['T']),
                local_derivative(lambda t: evaluate(t, True), fields['T']))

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

    def temperature_derivatives(self, *, n_elements, state=None, **fields):
        from ...solvers.tangents import interpolation_slope
        t = self._temperature_celsius(self._as_element_array('T', fields['T'], n_elements))
        return (interpolation_slope(t, self.Tax_lambda, self.lambdaval),
                self.rho0*interpolation_slope(t, self.Tax_cp, self.cpval))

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
