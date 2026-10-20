import warnings
from dataclasses import dataclass, field
from enum import Enum
from string import Template
from typing import Any, Callable, Dict, List, Optional
import numpy as np
from ...core.general import *
from ...coupling.circuits import FieldCircuit, CircuitNetwork
from skfem import BilinearForm, LinearForm
from skfem.helpers import grad, dot
from ...mesh.problem import skFemProblem, get_si
from skfem import Basis, BilinearForm, LinearForm, ElementTriP1, ElementTriP2, ElementTriP3, ElementTriP4
from pathlib import Path
from scipy.sparse import bmat, csr_matrix


MU0 = 4.0 * np.pi * 1e-7
#---------------------- Magnetic constitutive models ----------------------------------------------------------- #
class MagneticConstitutiveModel:
    """
    Base class for magnetic constitutive models.
    The FE assembler should only call:
        - initialize_state(...)
        - reluctivity(...)
        - update_state(...)
    This should make BH curves, Preisach models, and multi-parameter models pluggable....
    The constitutive model defines the magnetic reluctivity as a function
    of the local electromagnetic field and optional internal state
    (history-dependent behavior).

    Notes
    -----
    - ``reluctivity`` **must** return an array of shape ``(n_elements,)``.
    - ``required_fields`` specifies which field quantities must be provided
      by the solver.
    - History-dependent models must NOT modify the state inside
      ``reluctivity``.
    - Internal memory is evolved exclusively in ``update_state``.
    - ``update_state`` must be called once per **time step**, not per Picard
      or Newton iteration.

    Examples
    --------
    Minimal nonlinear material model (memory-less):

    >>> class MyNonlinearModel(MagneticConstitutiveModel):
    ...     stiffness_linear = False
    ...     required_fields = ("Bmag",)
    ...
    ...     def __init__(self, alpha):
    ...         self.alpha = alpha
    ...
    ...     def reluctivity(self, *, n_elements, state=None, **fields):
    ...         B = fields["Bmag"]
    ...         return 1.0 / (1.0 + self.alpha * B**2)

    Usage:

    >>> mat = MagneticMaterial(
    ...     material_name="custom",
    ...     constitutive_model=MyNonlinearModel(alpha=0.1),
    ... )

    History-dependent material model with a single state variable:

    >>> class MyHysteresisModel(MagneticConstitutiveModel):
    ...     stiffness_linear = False
    ...     is_history_dependent = True
    ...     required_fields = ("Hmag",)
    ...
    ...     def initialize_state(self, n_elements, **kwargs):
    ...         return np.zeros(n_elements)
    ...
    ...     def reluctivity(self, *, n_elements, state=None, **fields):
    ...         H = fields["Hmag"]
    ...         return 1.0 / (1.0 + np.abs(H))
    ...
    ...     def update_state(self, *, state=None, **fields):
    ...         H = fields["Hmag"]
    ...         return H

    Advanced example with multiple internal state variables:

    >>> class MyHysteresisWithMemory(MagneticConstitutiveModel):
    ...     stiffness_linear = False
    ...     is_history_dependent = True
    ...     required_fields = ("Hmag",)
    ...
    ...     def initialize_state(self, n_elements, **kwargs):
    ...         return {
    ...             "H_prev": np.zeros(n_elements),
    ...             "H_max": np.full(n_elements, -np.inf),
    ...             "H_min": np.full(n_elements, +np.inf),
    ...         }
    ...
    ...     def reluctivity(self, *, n_elements, state=None, **fields):
    ...         H = fields["Hmag"]
    ...         span = state["H_max"] - state["H_min"] + 1e-12
    ...         return 1.0 / (1.0 + 0.1 * span + 0.05 * np.abs(H))
    ...
    ...     def update_state(self, *, state=None, **fields):
    ...         H = fields["Hmag"]
    ...         return {
    ...             "H_prev": H.copy(),
    ...             "H_max": np.maximum(state["H_max"], H),
    ...             "H_min": np.minimum(state["H_min"], H),
    ...         }
    """
    stiffness_linear: bool = False
    mass_linear: bool = True # alway true for sigma !=f(B)
    is_history_dependent: bool = False
    coefficient_type = "scalar"
    external_fields: tuple[str, ...] = ()
    iteration_fields: tuple[str, ...] = ()
    state_update_fields: tuple[str, ...] = ()
    @property
    def required_fields(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(
            self.external_fields
            + self.iteration_fields
        ))
    @property
    def commit_fields(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(
            self.external_fields
            + self.iteration_fields
            + self.state_update_fields
        ))
    def initialize_state(self, n_elements: int, **kwargs) -> Any:
        return None
    def reluctivity(self, *, n_elements: int, state: Any = None, **fields) -> np.ndarray:
        missing = [f for f in self.required_fields if f not in fields]
        if missing:
            raise ValueError(
                f"{self.__class__.__name__}.reluctivity() missing required fields: {missing}\n"
                f"Provided fields: {list(fields.keys())}"
            )
        raise NotImplementedError(
            f"{self.__class__.__name__}.reluctivity() is not implemented.\n"
            "You are using the base MagneticConstitutiveModel directly, which is not allowed.\n\n"
            "Fix:\n"
            "  - Provide a concrete model (e.g. LinearIsotropicModel, LosslessBHCurveModel), or\n"
            "  - Subclass MagneticConstitutiveModel and implement:\n"
            "        def reluctivity(self, *, n_elements, **fields)\n\n"
            "Example:\n"
            "  class MyModel(MagneticConstitutiveModel):\n"
            "      def reluctivity(self, *, n_elements, Bmag):\n"
            "          return 1.0 / mu(Bmag)\n"
        )
    def reluctivity_tensor(self, *, n_elements: int, state=None, **fields):
        raise NotImplementedError(
            f"{self.__class__.__name__}.reluctivity_tensor() is not implemented. "
            "Use this only for tensor-valued anisotropic models."
        )
    def tangent_coefficients(self, *, n_elements: int, state=None, **fields):
        raise NotImplementedError(
            f"{self.__class__.__name__}.tangent_coefficients() is not implemented."
        )
    def update_state(self, *, state: Any = None, **fields) -> Any:
        if self.is_history_dependent:
            raise NotImplementedError(
                f"{self.__class__.__name__}.update_state() is not implemented.\n"
                "This model is marked as history-dependent, but no state update is defined.\n\n"
                "Fix:\n"
                "  Implement:\n"
                "      def update_state(self, *, state, **fields)\n"
            )
        return state
    def _as_element_array(self, name, value, n_elements):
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

#Simple models
class LinearIsotropicModel(MagneticConstitutiveModel):
    stiffness_linear = True
    external_fields = ()
    iteration_fields = ()
    state_update_fields = ()
    def __init__(self, mu: float):
        if mu <= 0.0:
            raise ValueError("mu must be positive.")
        self.mu = float(mu)
    def reluctivity(self, *, n_elements: int, state: Any = None, **fields) -> np.ndarray:
        return np.full(n_elements, 1.0 / self.mu, dtype=float)
    def __str__(self):
        return f"LinearIsotropicModel(mu={self.mu})"
class LinearOrientedModel(MagneticConstitutiveModel):
    stiffness_linear = True
    external_fields = ()
    iteration_fields = ()
    state_update_fields = ()
    coefficient_type = "tensor"
    def __init__(self, mu_x, mu_y, orientation=0.0):
        if mu_x <= 0.0 or mu_y <= 0.0:
            raise ValueError("mu_x and mu_y must be positive.")

        self.mu_x = float(mu_x)
        self.mu_y = float(mu_y)
        self.orientation = float(orientation)
    def reluctivity_tensor(self, *, n_elements: int, state: Any = None, **fields):
        Nu = self.rotated_reluctivity_tensor(
            self.mu_x,
            self.mu_y,
            self.orientation,
        )
        return {
            "nu_xx": np.full(n_elements, Nu[0, 0], dtype=float),
            "nu_xy": np.full(n_elements, Nu[0, 1], dtype=float),
            "nu_yx": np.full(n_elements, Nu[1, 0], dtype=float),
            "nu_yy": np.full(n_elements, Nu[1, 1], dtype=float),
        }
    def __str__(self):
        return f"LinearOrientedModel(mux={self.mu_x},muy={self.mu_y})"

    @staticmethod
    def rotated_reluctivity_tensor(mu_x, mu_y, theta_deg):
        theta = np.deg2rad(theta_deg)

        c = np.cos(theta)
        s = np.sin(theta)

        R = np.array([
            [c, -s],
            [s,  c],
        ])

        Nu_local = np.array([
            [1.0 / mu_x, 0.0],
            [0.0, 1.0 / mu_y],
        ])

        return R @ Nu_local @ R.T
class LosslessBHCurveModel(MagneticConstitutiveModel):
    stiffness_linear = False
    is_history_dependent = False
    external_fields = ()
    iteration_fields = ("Bmag",)
    state_update_fields = ()

    def __init__(self, b: List[float], h: List[float], eps_B: float = 1e-12):
        if b is None or h is None:
            raise ValueError("b and h must be provided.")
        if len(b) != len(h):
            raise ValueError("b and h must have the same length.")
        if len(b) < 2:
            raise ValueError("BH curve must contain at least two points.")

        self.b = np.asarray(b, dtype=float)
        self.h = np.asarray(h, dtype=float)
        self.eps_B = float(eps_B)

        order = np.argsort(self.b)
        self.b = self.b[order]
        self.h = self.h[order]
        if self.b[0] > 0.0:
            self.b = np.r_[0.0, self.b]
            self.h = np.r_[0.0, self.h]

        if np.any(np.diff(self.b) <= 0.0):
            raise ValueError("b values must be strictly increasing.")

    def reluctivity(self, *, n_elements: int, state: Any = None, **fields) -> np.ndarray:
        if "Bmag" not in fields:
            raise ValueError("LosslessBHCurveModel requires Bmag.")
        Bmag = self._as_element_array("Bmag", fields["Bmag"], n_elements)
        Bsafe = np.maximum(np.abs(Bmag), self.eps_B)
        H = np.interp(Bsafe, self.b, self.h)
        return H / Bsafe

    def __str__(self):
        return f"LosslessBHCurveModel(n_points={len(self.b)})"
#TODO
class PreisachModel(MagneticConstitutiveModel):
    """
    Placeholder interface for future Preisach model.
    Preisach needs history-dependent state, ideally per integration point.
    """
    stiffness_linear = False
    is_history_dependent = True
    external_fields = ()
    iteration_fields = ("Bmag",)
    state_update_fields = ()
    def __init__(self, n_relays: int):
        self.n_relays = int(n_relays)

    def initialize_state(self, n_elements: int, **kwargs) -> Dict[str, np.ndarray]:
        return {
            "relay_states": np.zeros((n_elements, self.n_relays), dtype=np.int8),
            "previous_Hmag": np.zeros(n_elements, dtype=float),
        }

    def reluctivity(self, *, n_elements: int, state: Any = None, **fields) -> np.ndarray:
        raise NotImplementedError(
            "PreisachModel.reluctivity is only an interface placeholder for now."
        )

    def update_state(self, *, state: Any = None, **fields) -> Any:
        raise NotImplementedError(
            "PreisachModel.update_state is only an interface placeholder for now."
        )
#Models copied from femm4.2 for frequency domain use
class ComplexLinearModel(MagneticConstitutiveModel):
    """
    HOW TO USE COMPLEX PERMEABILITY (FEMM-STYLE)
    ============================================

    This model implements AC magnetic losses using complex permeability,
    following FEMM's approach based on hysteresis phase angles.

    THEORY
    ------
    In AC problems, FEMM represents magnetic losses via a phase lag between
    B and H using a complex permeability:

        mu_complex = mu_real * exp(-j * theta)

    where:
        mu_real  = real permeability (energy storage)
        theta    = hysteresis angle [rad] (loss representation)

    The corresponding reluctivity is:

        nu = 1 / mu_complex

    This results in a complex-valued stiffness matrix, where:
        Re(...) -> stored magnetic energy
        Im(...) -> magnetic losses (approx. proportional to B^2)

    LINEAR MATERIALS (FEMM)
    -----------------------
    FEMM uses directional hysteresis angles:

        mu_x = mu_x_real * exp(-j * theta_hx)
        mu_y = mu_y_real * exp(-j * theta_hy)

    For isotropic materials:
        theta_hx = theta_hy

    Typical values:
        theta ≈ 1–5 degrees (soft magnetic materials)

    NONLINEAR MATERIALS (FEMM "O'Kelly kludge")
    ------------------------------------------
    FEMM modifies the BH curve:

        H <- H * exp(j * B * theta_hmax / (H * mu_max))

    This approximates:
        theta ~ (B / (H * mu_max)) * theta_hmax

    → loss increases with flux density

    This model does NOT implement this nonlinear behavior.

    FREQUENCY DEPENDENCE
    --------------------
    Complex permeability is applied only if:

        omega != 0

    For DC:
        mu = mu_real (purely real)

    IMPORTANT LIMITATIONS
    ---------------------
    - Linear model (no saturation)
    - No hysteresis loop (no memory)
    - Loss ~ B^2 approximation
    - Not suitable for time-domain hysteresis

    RELATION TO CONDUCTIVITY (Sigma)
    --------------------------------
    This model represents magnetic (core) losses.

    Eddy-current losses should still be modeled via:

        j * omega * sigma * u * v   (mass matrix)

    Do NOT replace sigma with complex mu.

    USAGE
    -----
    mat = MagneticMaterial(
        material_name="core",
        constitutive_model=ComplexLinearModel(
            mu_real=mu0 * mur,
            theta_hx=2.0,   # degrees
            theta_hy=2.0
        ),
        Sigma=sigma_value  # optional eddy currents
    )

    REQUIREMENTS
    ------------
    - Solver must support complex matrices
    - omega must be passed in fields for AC problems

    """

    stiffness_linear = True
    coefficient_type = "scalar"
    external_fields = ("omega",)
    iteration_fields = ()
    state_update_fields = ()
    def __init__(self, mu_real: float, theta_hx: float = 0.0, theta_hy: float = 0.0):
        self.mu_real = float(mu_real)
        self.theta_hx = np.deg2rad(theta_hx)
        self.theta_hy = np.deg2rad(theta_hy)

    def reluctivity(self, *, n_elements: int, state=None, **fields):
        omega = fields.get("omega", 0.0)

        if abs(omega) < 1e-15:
            return np.full(n_elements, 1.0 / self.mu_real, dtype=float)

        mu_complex_x = self.mu_real * np.exp(-1j * self.theta_hx)
        mu_complex_y = self.mu_real * np.exp(-1j * self.theta_hy)

        mu_complex = 0.5 * (mu_complex_x + mu_complex_y)

        return np.full(n_elements, 1.0 / mu_complex, dtype=complex)
class FEMMNonlinearHysteresisBHModel(MagneticConstitutiveModel):
    """
    FEMM-style nonlinear BH model with optional AC hysteresis lag.
    It follows the FEMM idea for nonlinear harmonic problems: (O'Kelly: Hysteresis and eddy current losses in steel plates with nonlinear magnetization
    characteristics,” Proceedings of the IEE, 119(11):1675-1676, November 1972, see also femm4.2 manual)
        1. Use a nonlinear BH curve:
              H = H(B)
        2. For AC problems, apply an O'Kelly-type complex phase lag:
              H_complex = H * exp(j * theta(B))
        3. The hysteresis angle is proportional to effective permeability:
              theta(B) = phi_hmax * mu_eff(B) / mu_eff_max

           where:
              mu_eff(B) = B / H(B)
    Then:
        nu(B) = H_complex / B
    Notes:
        - Use this only for frequency-domain AC problems.
        - For DC, the model reduces to the real BH curve.
        - For Picard iteration, this returns secant reluctivity H/B.
        - differential_reluctivity() is provided for future Newton use.
    """
    stiffness_linear = False
    is_history_dependent = False
    external_fields = ("omega",)
    iteration_fields = ("Bmag",)
    state_update_fields = ()
    coefficient_type = "scalar"
    def __init__(
        self,
        b: List[float],
        h: List[float],
        phi_hmax: float = 0.0,
        frequency_dependent: bool = True,
        eps_B: float = 1e-12,
        eps_H: float = 1e-12,
    ):
        if b is None or h is None:
            raise ValueError("b and h must be provided.")
        if len(b) != len(h):
            raise ValueError("b and h must have the same length.")
        if len(b) < 2:
            raise ValueError("BH curve must contain at least two points.")

        self.b = np.asarray(b, dtype=float)
        self.h = np.asarray(h, dtype=float)

        self.phi_hmax = float(phi_hmax)
        self.frequency_dependent = bool(frequency_dependent)
        self.eps_B = float(eps_B)
        self.eps_H = float(eps_H)

        order = np.argsort(self.b)
        self.b = self.b[order]
        self.h = self.h[order]

        if np.any(np.diff(self.b) <= 0.0):
            raise ValueError("b values must be strictly increasing.")
        if np.any(self.h < 0.0):
            raise ValueError("h values must be non-negative.")

        # If the curve starts at (0, 0), the initial small-signal nu
        # should be the first segment slope dH/dB.
        if self.b[0] == 0.0 and self.h[0] == 0.0:
            self.nu_initial = (self.h[1] - self.h[0]) / (self.b[1] - self.b[0])
        else:
            self.nu_initial = self.h[0] / max(self.b[0], self.eps_B)

        self.dhdb = np.gradient(self.h, self.b)

        mu_eff = self.b / np.maximum(self.h, self.eps_H)
        self.mu_eff_max = np.max(mu_eff[1:]) if len(mu_eff) > 1 else np.max(mu_eff)

        if self.mu_eff_max <= 0.0:
            raise ValueError("Invalid BH curve: maximum effective permeability is non-positive.")

    def _get_h(self, Bmag: np.ndarray) -> np.ndarray:
        return np.interp(np.abs(Bmag), self.b, self.h)

    def differential_reluctivity(self, Bmag: np.ndarray) -> np.ndarray:
        """
        Approximate dH/dB for future Newton iterations.
        Not used by Picard assembly.
        """
        return np.interp(np.abs(Bmag), self.b, self.dhdb)

    def _apply_okelly_hysteresis(self, Bmag: np.ndarray, H: np.ndarray, omega: float):
        if (
            abs(omega) < 1e-15
            or not self.frequency_dependent
            or abs(self.phi_hmax) < 1e-15
        ):
            return H

        Babs = np.abs(Bmag)
        Hsafe = np.maximum(np.abs(H), self.eps_H)

        mu_eff = Babs / Hsafe
        theta = np.deg2rad(self.phi_hmax) * mu_eff / self.mu_eff_max

        return H * np.exp(1j * theta)

    def reluctivity(self, *, n_elements: int, state: Any = None, **fields) -> np.ndarray:
        Bmag = np.asarray(fields["Bmag"], dtype=float)

        if Bmag.size != n_elements:
            raise ValueError(f"Bmag has size {Bmag.size}, expected {n_elements}.")

        omega = float(fields["omega"])
        Bsafe = np.maximum(np.abs(Bmag), self.eps_B)
        H = self._get_h(Bsafe)
        H_complex = self._apply_okelly_hysteresis(Bsafe, H, omega)



        return H_complex / Bsafe

    def __str__(self):
        return (
            f"FEMMNonlinearHysteresisBHModel("
            f"n_points={len(self.b)}, "
            f"phi_hmax={self.phi_hmax}, "
            f"frequency_dependent={self.frequency_dependent})"
        )
class Team36TemperatureMagneticModel(MagneticConstitutiveModel):
    """TEAM36 steel model using table inversion B(H,T) -> H(B,T)."""

    stiffness_linear = False
    is_history_dependent = False
    coefficient_type = "scalar"

    external_fields = ("T",)
    iteration_fields = ("Bmag",)
    state_update_fields = ()

    def __init__(
        self,
        H_table,
        mu20_table,
        *,
        Tc=770.0,
        C=20.0,
        temperature_unit="C",
        eps_B=1e-12,
        zero_mu20_policy="first_positive",
    ):
        self.H_table = np.asarray(H_table, dtype=float)
        self.mu20_table = np.asarray(mu20_table, dtype=float)

        if self.H_table.ndim != 1 or self.mu20_table.ndim != 1:
            raise ValueError("H_table and mu20_table must be 1D arrays.")

        if self.H_table.size != self.mu20_table.size:
            raise ValueError("H_table and mu20_table must have the same length.")

        order = np.argsort(self.H_table)
        self.H_table = self.H_table[order]
        self.mu20_table = self.mu20_table[order]

        if np.any(np.diff(self.H_table) <= 0.0):
            raise ValueError("H_table must be strictly increasing.")

        if zero_mu20_policy not in ("table", "first_positive"):
            raise ValueError("zero_mu20_policy must be 'table' or 'first_positive'.")

        self.zero_mu20_policy = zero_mu20_policy

        if zero_mu20_policy == "first_positive":
            positive = np.flatnonzero(self.mu20_table > 0.0)
            if positive.size:
                self.mu20_table = self.mu20_table.copy()
                self.mu20_table[0] = self.mu20_table[positive[0]]

        self.Tc = float(Tc)
        self.C = float(C)
        self.temperature_unit = str(temperature_unit).upper()
        self.eps_B = float(eps_B)

        if self.temperature_unit not in ("C", "K"):
            raise ValueError("temperature_unit must be 'C' or 'K'.")


    def _temperature_celsius(self, T):
        T = np.asarray(T, dtype=float)

        if self.temperature_unit == "K":
            return T - 273.15

        return T

    def f_temperature(self, T):
        T = self._temperature_celsius(T)

        T1 = self.Tc + self.C * np.log(0.9)
        T2 = T1 + 0.1 * self.C * np.log(0.1)

        f = np.empty_like(T, dtype=float)

        low = T < T1
        high = ~low

        f[low] = 1.0 - np.exp((T[low] - self.Tc) / self.C)
        f[high] = np.exp(10.0 * (T2 - T[high]) / self.C)

        return np.maximum(f, 0.0)

    def _H_from_B_for_temperature(self, Bmag, fT):
        mu_r_table = 1.0 + fT * self.mu20_table
        B_table = MU0 * mu_r_table * self.H_table

        if np.any(np.diff(B_table) <= 0.0):
            raise ValueError(
                "B_table is not strictly increasing. "
                "The transformed TEAM36 magnetic table cannot be inverted safely."
            )

        B = np.maximum(float(abs(Bmag)), self.eps_B)

        if B <= B_table[-1]:
            return np.interp(B, B_table, self.H_table)

        # High-field extrapolation using the last tabulated permeability.
        mu_r_last = mu_r_table[-1]
        return B / (MU0 * mu_r_last)

    def reluctivity(self, *, n_elements: int, state: Any = None, **fields):
        if "Bmag" not in fields:
            raise ValueError("Team36TemperatureMagneticModel requires Bmag.")

        if "T" not in fields:
            raise ValueError("Team36TemperatureMagneticModel requires T.")

        Bmag = self._as_element_array("Bmag", fields["Bmag"], n_elements)
        T = self._as_element_array("T", fields["T"], n_elements)

        Bsafe = np.maximum(np.abs(Bmag), self.eps_B)
        fT = self.f_temperature(T)

        H = np.empty_like(Bsafe)

        # Fast path: uniform temperature.
        if np.allclose(fT, fT[0]):
            mu_r_table = 1.0 + fT[0] * self.mu20_table
            B_table = MU0 * mu_r_table * self.H_table

            if np.any(np.diff(B_table) <= 0.0):
                raise ValueError(
                    "B_table is not strictly increasing. "
                    "The transformed TEAM36 magnetic table cannot be inverted safely."
                )

            inside = Bsafe <= B_table[-1]
            H[inside] = np.interp(Bsafe[inside], B_table, self.H_table)

            mu_r_last = mu_r_table[-1]
            H[~inside] = Bsafe[~inside] / (MU0 * mu_r_last)

        else:
            for i in range(n_elements):
                H[i] = self._H_from_B_for_temperature(Bsafe[i], fT[i])

        return H / Bsafe

    def __str__(self):
        return (
            f"Team36TemperatureMagneticModel("
            f"n_points={self.H_table.size}, "
            f"Tc={self.Tc}, C={self.C}, "
            f"temperature_unit='{self.temperature_unit}', "
            f"zero_mu20_policy='{self.zero_mu20_policy}')"
        )
@dataclass(kw_only=True)
class MagneticMaterial(Material):
    J: float = 0.0
    Sigma: Any = 0.0
    gradV: float = 0.0
    circuit: Optional[str] = None
    constitutive_model: MagneticConstitutiveModel
    state: Any = None
    runtime_parameters: tuple[str, ...] = ("Sigma", "J", "gradV")

    @property
    def is_stiffness_linear(self) -> bool:
        return self.constitutive_model.stiffness_linear
    @property
    def is_mass_linear(self) -> bool:
        return self.constitutive_model.mass_linear
    @property
    def is_stiffness_nonlinear(self) -> bool:
        return not self.is_stiffness_linear
    @property
    def is_mass_nonlinear(self) -> bool:
        return not self.is_mass_linear
    @property
    def is_history_dependent(self) -> bool:
        return self.constitutive_model.is_history_dependent
    @property
    def coefficient_type(self):
        return self.constitutive_model.coefficient_type
    @property
    def external_fields(self):
        return self.constitutive_model.external_fields
    @property
    def iteration_fields(self):
        return self.constitutive_model.iteration_fields
    @property
    def required_fields(self):
        return self.constitutive_model.required_fields
    @property
    def state_update_fields(self):
        return self.constitutive_model.state_update_fields
    @property
    def commit_fields(self):
        return self.constitutive_model.commit_fields
    def initialize_state(self, n_elements: int, **fields) -> None:
        self.state = self.constitutive_model.initialize_state(
            n_elements=n_elements,
            **fields,
        )
    def reluctivity(self, *, n_elements: int, **fields) -> np.ndarray:
        if self.state is None and self.is_history_dependent:
            self.initialize_state(n_elements=n_elements, **fields)
        return self.constitutive_model.reluctivity(
            n_elements=n_elements,
            state=self.state,
            **fields,
        )
    def reluctivity_tensor(self, *, n_elements: int, **fields):
        return self.constitutive_model.reluctivity_tensor(
            n_elements=n_elements,
            state=self.state,
            **fields,
        )
    def update_state(self, **fields) -> None:
        self.state = self.constitutive_model.update_state(
            state=self.state,
            **fields,
        )

    def __str__(self):
        cmd = Template(
            "material($materialname, model=$model, "
            "coefficient_type=$coefficient_type, stiffness_linear=$stiffness_linear, "
            "is_history_dependent=$is_history_dependent, J=$J, Sigma=$Sigma, gradV=$gradV) added"
        )

        return cmd.substitute(
            materialname=f"'{self.material_name}'",
            model=f"'{str(self.constitutive_model)}'",
            coefficient_type=f"'{self.coefficient_type}'",
            stiffness_linear=self.is_stiffness_linear,
            mass_linear=self.is_mass_linear,
            is_history_dependent=self.is_history_dependent,
            J=self.J,
            Sigma=self.Sigma,
            gradV=self.gradV,
        )
# --------------------- Magnetic boundary models ---------------------------------------------------------------- #
#TODO: more complex boundaries, periodic, antiperiodic, airgap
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
# --------------------- Magnetic forms -------------------------------------------------------------------------- #
def magnetic_stiffness_planar(u, v, w):
    return w.nu * dot(grad(u), grad(v))

def magnetic_stiffness_axisym(u, v, w):
    """ 2D magnetic vector potential with only Aphi component.
    Stolen from https://forum.ngsolve.org/t/magnetic-vector-potential-in-2d-cylindrical-coordinates-ampere-law-does-not-hold/3404
    """
    r = w.x[0] + 1e-10
    gradu = grad(u)
    gradv = grad(v)
    Br_u = -gradu[1]
    Bz_u = gradu[0] + u / r
    Br_v = -gradv[1]
    Bz_v = gradv[0] + v / r
    return 2 * np.pi * r * w.nu * (Br_u * Br_v + Bz_u * Bz_v)
def magnetic_stiffness_planar_tensor(u, v, w):
    """
    2D planar magnetic vector potential Az with anisotropic reluctivity tensor.

    Uses:
        grad(v)^T @ Nu @ grad(u)

    where:
        Nu = [[nu_xx, nu_xy],
              [nu_yx, nu_yy]]
    """
    gradu = grad(u)
    gradv = grad(v)

    return (
        w.nu_xx * gradu[1] * gradv[1]
        + w.nu_xy * gradu[0] * gradv[1]
        + w.nu_yx * gradu[1] * gradv[0]
        + w.nu_yy * gradu[0] * gradv[0]
    )
def magnetic_stiffness_axisym_tensor(u, v, w):
    """
    Axisymmetric Aphi formulation with anisotropic reluctivity tensor
    applied to the effective curl components.

    curl(Aphi) = [dA/dr + A/r, -dA/dz]
    """
    r = w.x[0] + 1e-10

    gradu = grad(u)
    gradv = grad(v)

    cu0 = gradu[1] + u / r
    cu1 = -gradu[0]

    cv0 = gradv[1] + v / r
    cv1 = -gradv[0]

    return 2 * np.pi * r * (
        w.nu_xx * cu0 * cv0
        + w.nu_xy * cu1 * cv0
        + w.nu_yx * cu0 * cv1
        + w.nu_yy * cu1 * cv1
    )
def magnetic_mass_frqdomain_planar(u, v, w):
    omega = w["omega"]
    if omega == 0:
        return 0
    return 1j * omega * w.sigma * u * v
def magnetic_mass_frqdomain_axisym(u, v, w):
    omega = w["omega"]
    if omega == 0:
        return 0
    return 1j * omega * w.sigma * 2 * np.pi * (w.x[0] + 1e-10) * u * v
def magnetic_mass_tidomain_planar(u, v, w):
    return w.sigma * u * v
def magnetic_mass_tidomain_axisym(u, v, w):
    return w.sigma * 2 * np.pi * (w.x[0] + 1e-10) * u * v
def magnetic_rhs_planar(v, w):
    return (w.J - w.sigma * w.gradV) * v
def magnetic_rhs_axisym(v, w):
    r = w.x[0] + 1e-10
    return 2 * np.pi * r * (w.J - w.sigma * w.gradV) * v

@LinearForm
def magnetic_sigma_integral_planar(v, w):
    # Field-equation coupling vector for planar Az.
    # The total-current interpretation is handled by problem.depth elsewhere.
    return w.sigma * v

@LinearForm
def magnetic_sigma_integral_axisym(v, w):
    # Field-equation coupling vector for axisymmetric Aphi.
    # The weak form volume measure contains 2*pi*r.
    r = w.x[0] + 1e-10
    return 2 * np.pi * r * w.sigma * v

@LinearForm
def magnetic_j_integral_planar(v, w):
    # Field-equation source vector for planar Az.
    return w.J * v

@LinearForm
def magnetic_j_integral_axisym(v, w):
    # Field-equation source vector for axisymmetric Aphi.
    r = w.x[0] + 1e-10
    return 2 * np.pi * r * w.J * v

@LinearForm
def magnetic_sigma_current_integral_planar(v, w):
    # Terminal-current integral vector over the conductor cross-section.
    # Total planar current is obtained by multiplying by problem.depth.
    return w.sigma * v

@LinearForm
def magnetic_sigma_current_integral_axisym(v, w):
    # Terminal-current integral for azimuthal current density J_phi over
    # the meridional conductor cross-section.  Do not include 2*pi*r here.
    return w.sigma * v

@LinearForm
def magnetic_j_current_integral_planar(v, w):
    # Terminal-current integral of impressed J over cross-section.
    return w.J * v

@LinearForm
def magnetic_j_current_integral_axisym(v, w):
    # Terminal-current integral of impressed J_phi over meridional cross-section.
    # Do not include 2*pi*r here.
    return w.J * v

@LinearForm
def magnetic_neumann_rhs(v, w):
    return w.g * v # integrál? -> kell-e külön planar w.depth*w.g*v és 2*np.pi*r*w.g*v?
@LinearForm
def magnetic_arc_sine_Ht_rhs(v, w):
    theta = np.arctan2(w.x[1] - w.cy, w.x[0] - w.cx)
    Ht = w.H0 * np.sin(w.mode * theta + w.phase)
    return Ht * v

# TODO: postprocessing point/line/volume integrals
class MagneticVolumeIntegral(Enum):
    AJ = 0
    A = 1
    Energy = 2
    HysteresysLoss = 3
    ResistiveLoss = 4
    CrossSection = 5
    TotalLosses = 6
    TotalCurrent = 7
    IntegralBx = 8
    IntegralBy = 9
    Volume = 10
    Fx = 11
    Fy = 12
    Fxx = 13
    Fyy = 14
    Torque = 15
    DTorque = 16
    CoEnergy = 17
    wFx = 18
    wFy = 19
    wFxx = 20
    wFyy = 21
    wTorque = 22
    wDTorque = 23
    inertia_m = 24
    wxFstress = 25
    wyFstress = 26
    wStTorque = 27
    FxL = 28
    FyL = 29
    LorentzT = 30


class MagneticProblem(skFemProblem):
    def __init__(self, out_file="fem_data.csv", mesh_file="mesh.msh"):
        super().__init__(out_file=out_file, mesh_file=mesh_file)

        self.field = FemmFields.MAGNETIC
        self.circuits = {}
        self.circuit_terms = None
        self.circuit_solution = {}
        self.circuit_gradV = {}

    def define_problem(
        self,
        freq,
        unit: LengthUnit,
        type,
        *,
        dtype=None,
        precision=1e-6,
        depth=1,
        acsolver=0,
        domain=0,
        polyord=1,
    ):
        self.unit = get_si(unit)
        self.field = FemmFields.MAGNETIC
        self.domain = domain if isinstance(domain, AnalysisDomain) else AnalysisDomain(domain)
        self.elemtype = {
            1: ElementTriP1(),
            2: ElementTriP2(),
            3: ElementTriP3(),
            4: ElementTriP4(),
        }.get(polyord, ElementTriP1())
        self.polyord = polyord

        self.geomtype = type
        self.frequency = float(freq)
        self.omega = 2.0 * np.pi * self.frequency
        self.depth = depth * self.unit
        self.precision = precision
        self.dtype = dtype if dtype is not None else (complex if self._requires_complex() else float)

        self.init_problem(out_file=self.out_file)

    @property
    def has_circuits(self) -> bool:
        return any(
           getattr(mat, "circuit", None) is not None
            for mat in self.materials.values())

    def init_problem(self, out_file="femm_data.csv", elements=False):
        """
        Initialize the problem by choosing relevant field, geometry and ti/frqdomain types.
        """
        self.out_file = str(Path(out_file).resolve().as_posix())
        if self.dtype is None: #if not explicitly given by the user.
            self.dtype =  np.complex128 if self._requires_complex() else np.float64
        if self.field == FemmFields.MAGNETIC:
            if self.geomtype == 'planar':
                self.stiffness = BilinearForm(magnetic_stiffness_planar, dtype=self.dtype)
                self.stiffness_tensor = BilinearForm(magnetic_stiffness_planar_tensor, dtype=self.dtype)
                self.rhs = LinearForm(magnetic_rhs_planar, dtype=self.dtype)
                self.circuit_sigma_integral = LinearForm(magnetic_sigma_integral_planar, dtype=self.dtype)
                self.circuit_j_integral = LinearForm(magnetic_j_integral_planar, dtype=self.dtype)
                self.circuit_sigma_current_integral = LinearForm(
                    magnetic_sigma_current_integral_planar,
                    dtype=self.dtype,
                )
                self.circuit_j_current_integral = LinearForm(
                    magnetic_j_current_integral_planar,
                    dtype=self.dtype,
                )
                if self.domain == AnalysisDomain.TIME:
                    self.mass = BilinearForm(magnetic_mass_tidomain_planar,dtype=self.dtype)
                else:
                    self.mass = BilinearForm(magnetic_mass_frqdomain_planar, dtype=self.dtype)

            elif self.geomtype == 'axi':
                self.stiffness = BilinearForm(magnetic_stiffness_axisym, dtype=self.dtype)
                self.stiffness_tensor = BilinearForm(magnetic_stiffness_axisym_tensor, dtype=self.dtype)
                self.rhs = LinearForm(magnetic_rhs_axisym, dtype=self.dtype)
                self.circuit_sigma_integral = LinearForm(magnetic_sigma_integral_axisym, dtype=self.dtype)
                self.circuit_j_integral = LinearForm(magnetic_j_integral_axisym, dtype=self.dtype)
                self.circuit_sigma_current_integral = LinearForm(
                    magnetic_sigma_current_integral_axisym,
                    dtype=self.dtype,
                )
                self.circuit_j_current_integral = LinearForm(
                    magnetic_j_current_integral_axisym,
                    dtype=self.dtype,
                )
                if self.domain == AnalysisDomain.TIME:
                    self.mass = BilinearForm(magnetic_mass_tidomain_axisym, dtype=self.dtype)
                else:
                    self.mass = BilinearForm(magnetic_mass_frqdomain_axisym, dtype=self.dtype)
            else:
                raise NotImplementedError("This type is not implemented yet")
        if self.field == FemmFields.ELECTROSTATIC:
            raise NotImplementedError("This type is not implemented yet")
        if self.field == FemmFields.HEAT_FLOW:
            raise NotImplementedError("This type is not implemented yet")
        if self.field == FemmFields.CURRENT_FLOW:
            raise NotImplementedError("This type is not implemented yet")
        return

    def add_field_circuit(self, circuit: FieldCircuit):
        """Register a field-side circuit port."""
        if not isinstance(circuit, FieldCircuit):
            raise TypeError("add_field_circuit expects a FieldCircuit instance.")
        self.circuits[circuit.name] = circuit
        return circuit

    def set_circuit_network(self, network: CircuitNetwork):
        """Register all field circuits stored in a CircuitNetwork container."""
        if not isinstance(network, CircuitNetwork):
            raise TypeError("set_circuit_network expects a CircuitNetwork instance.")
        for circuit in network:
            self.add_field_circuit(circuit)
        self.circuit_network = network
        return network

    def add_circuit(self, circuit):
        """
        Backward-compatible alias.
        """
        if isinstance(circuit, FieldCircuit):
            return self.add_field_circuit(circuit)

        if hasattr(circuit, "current") and hasattr(circuit, "materials"):
            from ...coupling.circuits import CurrentSource
            converted = FieldCircuit(
                name=circuit.name,
                materials=list(circuit.materials),
                source=CurrentSource(name=f"I_{circuit.name}", value=circuit.current),
                enabled=getattr(circuit, "enabled", True),
            )
            return self.add_field_circuit(converted)

        raise TypeError("add_circuit expects a FieldCircuit instance.")

    def _active_circuits(self):
        return [c for c in self.circuits.values() if getattr(c, "enabled", True)]

    def _current_driven_circuits(self):
        return [c for c in self._active_circuits() if c.is_current_driven]

    def _voltage_driven_circuits(self):
        return [c for c in self._active_circuits() if c.is_voltage_driven]

    def _circuit_step_context(self):
        return {
            "step_index": int(self.fields.get("step_index", 0)),
            "step_value": float(self.fields.get("step_value", self.fields.get("physical_time", 0.0))),
            "fields": self.fields,
        }

    def _material_unknown_circuit_name(self, mat_name):
        mat = self.materials[mat_name]
        cname = getattr(mat, "circuit", None)
        if cname is None:
            for circuit in self._current_driven_circuits():
                if mat_name in circuit.materials:
                    return circuit.name
            return None
        circuit = self.circuits.get(cname)
        if circuit is not None and circuit.is_current_driven:
            return cname
        return None

    def _material_voltage_circuit(self, mat_name):
        mat = self.materials[mat_name]
        cname = getattr(mat, "circuit", None)
        if cname is not None:
            circuit = self.circuits.get(cname)
            if circuit is not None and circuit.is_voltage_driven:
                return circuit
        for circuit in self._voltage_driven_circuits():
            if mat_name in circuit.materials:
                return circuit
        return None

    def _material_imposed_gradV(self, mat_name, default=0.0):
        circuit = self._material_voltage_circuit(mat_name)
        if circuit is None:
            return default
        return circuit.imposed_gradV(**self._circuit_step_context())

    def _circuit_material_names(self, circuit: FieldCircuit):
        names = list(circuit.materials)
        names.extend(
            mat_name for mat_name, mat in self.materials.items()
            if getattr(mat, "circuit", None) == circuit.name
        )
        names = list(dict.fromkeys(names))
        if not names:
            raise ValueError(f"Circuit '{circuit.name}' has no material regions.")
        for mat_name in names:
            if mat_name not in self.materials:
                raise KeyError(f"Circuit '{circuit.name}' references unknown material '{mat_name}'.")
            if mat_name not in self.skmesh.subdomains:
                raise KeyError(f"Circuit '{circuit.name}' material '{mat_name}' not found in mesh subdomains.")
        return names

    def assemble_circuit_terms(self):
        """
        Assemble field-circuit coupling data for current-driven FieldCircuit ports.

        Frequency domain:
            I = I_J - j*omega*S_I^T*A - C_I*g

        Time domain, backward Euler:
            I = I_J - (S_I^T*(A_new - A_prev))/dt - C_I*g

        The field equation gets the column +S_F*g, where S_F is assembled
        with the magnetic weak-form measure.  The current equation uses S_I,
        assembled over the conductor current cross-section.
        """
        circuits = self._current_driven_circuits()
        if not circuits:
            self.circuit_terms = None
            return None

        domain = AnalysisDomain(self.domain)
        if domain in (AnalysisDomain.FREQUENCY, AnalysisDomain.SWEEP):
            if "omega" not in self.fields:
                raise RuntimeError("Circuit assembly requires problem.fields['omega'].")
            omega = float(self.fields["omega"])
        else:
            omega = 0.0

        basis_all = Basis(self.skmesh, self.elemtype)
        n = basis_all.N
        current_scale = float(getattr(self, "depth", 1.0)) if self.geomtype == "planar" else 1.0
        ctx = self._circuit_step_context()

        terms = []
        for circuit in circuits:
            S_field_total = np.zeros(n, dtype=self.dtype)
            S_current_total = np.zeros(n, dtype=self.dtype)
            I_J_base = 0.0 + 0.0j

            for mat_name in self._circuit_material_names(circuit):
                mat = self.materials[mat_name]
                sigma = self._material_runtime_array(mat_name, mat, "Sigma", 0.0)
                sigma_arr = np.asarray(sigma)
                if np.any(sigma_arr <= 0.0):
                    raise ValueError(
                        f"Current-driven circuit '{circuit.name}' contains material '{mat_name}' "
                        "with non-positive Sigma. Use fixed-J stranded excitation instead, or set Sigma > 0."
                    )

                J = self._material_runtime_value(mat_name, mat, "J", 0.0)
                basis = Basis(self.skmesh, self.elemtype, elements=mat_name)

                S_field = self.circuit_sigma_integral.assemble(basis, sigma=sigma)
                S_current = self.circuit_sigma_current_integral.assemble(basis, sigma=sigma)
                IJ_vec = self.circuit_j_current_integral.assemble(basis, J=J)

                S_field_total += np.asarray(S_field, dtype=self.dtype)
                S_current_total += np.asarray(S_current, dtype=self.dtype)
                I_J_base += np.sum(np.asarray(IJ_vec, dtype=self.dtype))

            C_current = current_scale * np.sum(S_current_total)
            if abs(C_current) < 1e-30:
                raise ValueError(f"Circuit '{circuit.name}' has zero integrated conductivity.")

            I_target = circuit.source_value(**ctx)
            terms.append({
                "name": circuit.name,
                "S_field": S_field_total,
                "S_current": current_scale * S_current_total,
                "C": C_current,
                "omega": omega,
                "target_current": complex(I_target),
                "I_J": current_scale * I_J_base,
            })

        self.circuit_terms = terms
        return terms

    def apply_circuits_to_system(self, K, rhs, D=None, x=None, *, u_prev=None, dt=None, transient=False):
        """Return the FE system augmented by current-driven circuit equations."""
        terms = self.circuit_terms
        if not terms:
            return K, rhs, D, x

        n = K.shape[0]
        m = len(terms)
        dtype = np.result_type(K.dtype, rhs.dtype, self.dtype, complex)

        B = np.zeros((n, m), dtype=dtype)
        R = np.zeros((m, n), dtype=dtype)
        G = np.zeros((m, m), dtype=dtype)
        rhs_c = np.zeros(m, dtype=dtype)

        for k, term in enumerate(terms):
            S_field = np.asarray(term["S_field"], dtype=dtype)
            S_current = np.asarray(term["S_current"], dtype=dtype)

            # Field equation: + int sigma*gradV*v dOmega
            B[:, k] = S_field
            G[k, k] = -term["C"]

            if transient:
                if u_prev is None or dt is None:
                    raise RuntimeError("Transient circuit assembly requires u_prev and dt.")
                R[k, :] = -(1.0 / float(dt)) * S_current
                rhs_c[k] = (
                    term["target_current"]
                    - term["I_J"]
                    - (S_current @ np.asarray(u_prev, dtype=dtype)) / float(dt)
                )
            else:
                omega = term["omega"]
                R[k, :] = -1j * omega * S_current
                rhs_c[k] = term["target_current"] - term["I_J"]

        K_aug = bmat(
            [[K.astype(dtype), csr_matrix(B)],
             [csr_matrix(R), csr_matrix(G)]],
            format="csr",
            dtype=dtype,
        )
        rhs_aug = np.concatenate([np.asarray(rhs, dtype=dtype), rhs_c])

        if x is not None and len(x) != K_aug.shape[0]:
            x_aug = np.zeros(K_aug.shape[0], dtype=dtype)
            x_aug[:len(x)] = x
            x = x_aug

        return K_aug, rhs_aug, D, x

    def split_solution(self, u):
        """Store circuit unknowns and return the FE vector-potential part."""
        basis = Basis(self.skmesh, self.elemtype)
        n = basis.N
        u = np.asarray(u)
        if u.size == n:
            self.circuit_solution = {}
            self.circuit_gradV = {}
            return u

        terms = self.circuit_terms or []
        extra = u[n:]
        self.circuit_solution = {
            term["name"]: extra[k]
            for k, term in enumerate(terms)
        }
        self.circuit_gradV = dict(self.circuit_solution)
        return u[:n]

    def update_circuit_solution_from_field(self, u, *, u_prev=None, dt=None, transient=False):
        """
        Recompute current-source gradV unknowns from the terminal-current equation.
        Useful after Picard relaxation, where the augmented algebraic solution is
        relaxed in A-space only.
        """
        terms = self.circuit_terms or []
        if not terms:
            return {}

        values = {}
        u = np.asarray(u)
        for term in terms:
            C = term["C"]
            if transient:
                if u_prev is None or dt is None:
                    continue
                drive = (term["S_current"] @ (u - np.asarray(u_prev))) / float(dt)
            else:
                drive = 1j * term["omega"] * (term["S_current"] @ u)
            g = (term["I_J"] - drive - term["target_current"]) / C
            values[term["name"]] = g

        self.circuit_solution = values
        self.circuit_gradV = dict(values)
        return values

    def evaluate_circuit_currents(self, u=None, *, u_prev=None, dt=None, transient=False):
        """Evaluate measurable terminal currents for all current-driven circuits."""
        if u is None:
            raise ValueError("evaluate_circuit_currents requires a vector-potential solution u.")
        terms = self.circuit_terms or self.assemble_circuit_terms()
        result = {}
        for term in terms or []:
            name = term["name"]
            g = self.circuit_gradV.get(name, 0.0)
            if transient:
                if u_prev is None or dt is None:
                    raise RuntimeError("Transient current evaluation requires u_prev and dt.")
                dA = np.asarray(u) - np.asarray(u_prev)
                I = term["I_J"] - (term["S_current"] @ dA) / float(dt) - term["C"] * g
            else:
                I = term["I_J"] - 1j * term["omega"] * (term["S_current"] @ u) - term["C"] * g
            result[name] = I
        return result

    def add_bh_curve(self, material_name, data_b: list, data_h: list):
        if isinstance(data_b, list):
            assert len(data_b) == len(data_h), "B and H should have the same length"
            self.materials[material_name].h=data_h
            self.materials[material_name].b = data_b

## ---------------------- MATRIX ASSEMBLY ---------------------------------------------------------------------##
    def assemble_material_stiffness(self, basis, mat, elems, fields=None):
        """
        Assemble the stiffness contribution of one material subdomain.
        basis:
            scikit-fem Basis restricted to the material subdomain.
        mat:
            MagneticMaterial instance.
        elems:
            Element indices belonging to this material.
        fields:
            Dict of material model inputs, e.g. {"Bmag": ..., "omega": ...}.
        K:
            Sparse stiffness matrix contribution of this material.
        """

        if fields is None:
            fields = {}

        n_elements = len(elems)

        if mat.coefficient_type == "scalar":
            nu = mat.reluctivity(
                n_elements=n_elements,
                **fields,
            )

            nu = np.asarray(nu)

            if nu.size != n_elements:
                raise ValueError(
                    f"Material '{mat.material_name}' returned scalar reluctivity "
                    f"with size {nu.size}, expected {n_elements}."
                )

            return self.stiffness.assemble(
                basis,
                nu=nu.reshape(-1, 1),
            )

        elif mat.coefficient_type == "tensor":
            coeffs = mat.reluctivity_tensor(
                n_elements=n_elements,
                **fields,
            )

            required = ("nu_xx", "nu_xy", "nu_yx", "nu_yy")
            missing = [name for name in required if name not in coeffs]

            if missing:
                raise ValueError(
                    f"Material '{mat.material_name}' returned incomplete tensor "
                    f"reluctivity. Missing: {missing}"
                )

            tensor_coeffs = {}

            for name in required:
                arr = np.asarray(coeffs[name])

                if arr.size != n_elements:
                    raise ValueError(
                        f"Material '{mat.material_name}' returned '{name}' "
                        f"with size {arr.size}, expected {n_elements}."
                    )

                tensor_coeffs[name] = arr.reshape(-1, 1)

            return self.stiffness_tensor.assemble(
                basis,
                **tensor_coeffs,
            )

        else:
            raise ValueError(
                f"Material '{mat.material_name}' has unknown coefficient_type "
                f"'{mat.coefficient_type}'. Expected 'scalar' or 'tensor'."
            )



    def prepare_runtime_assembly(self):
        """Promote forms before a runtime frequency activates complex eddy terms."""
        if (AnalysisDomain(self.domain) != AnalysisDomain.TIME
                and abs(self.fields.get('omega', 0)) > 0
                and not np.issubdtype(np.dtype(self.dtype), np.complexfloating)):
            self.dtype = complex
            self.init_problem(out_file=self.out_file)

    def assemble_stiffness_linear(self):
        """
        Assemble stiffness of linear materials
        This is what we should call first in assembly. It sets the flag 'linearproblem' neatly if there is no nonlinear material,
        which in turn laters allows choosing a linear solver.
        """
        if self.skmesh is None:
            raise RuntimeError("Mesh is missing (self.skmesh is None).")
        if self.elemtype is None:
            raise RuntimeError("Element type is missing (self.elemtype is None).")
        self.K_linear = None
        self.Klinearproblem = all(mat.is_stiffness_linear for mat in self.materials.values())
        self.Mlinearproblem = all(mat.is_mass_linear for mat in self.materials.values())
        self.linearproblem = self.Mlinearproblem and self.Klinearproblem # if every material is linear, we don't need to iterate the solution...
        for mat_name, mat in self.materials.items():
            if mat_name not in self.skmesh.subdomains:
                raise KeyError(f"Material '{mat_name}' not found in mesh subdomains.")
            elems = self.skmesh.subdomains[mat_name]
            basis = Basis(self.skmesh, self.elemtype, elements=mat_name)
            if mat.is_stiffness_linear:
                fields = self._gather_fields(mat, elems)
                K = self.assemble_material_stiffness(
                    basis=basis,
                    mat=mat,
                    elems=elems,
                    fields=fields,
                )
            else:
                # zero stiffness contribution for nonlinear materials here;
                K = 0 * self.stiffness.assemble(
                    basis,
                    nu=np.ones((basis.nelems, 1)),
                )
            self.K_linear = K if self.K_linear is None else self.K_linear + K
        self.static_assembled = True
        return self.K_linear

    def assemble_mass_linear(self):
        """
        Assemble mass contribution of mass-linear materials.
        """
        if self.skmesh is None:
            raise RuntimeError("Mesh is missing (self.skmesh is None).")
        if self.elemtype is None:
            raise RuntimeError("Element type is missing (self.elemtype is None).")
        self.M_linear = None
        self.M_nonlinear = None

        for mat_name, mat in self.materials.items():
            if mat_name not in self.skmesh.subdomains:
                raise KeyError(f"Material '{mat_name}' not found in mesh subdomains.")
            basis = Basis(self.skmesh, self.elemtype, elements=mat_name)
            if mat.is_mass_linear:
                sigma = self._material_runtime_array(mat_name, mat, "Sigma", 0.0)
                if self.domain == AnalysisDomain.TIME:
                    M = self.mass.assemble(
                        basis,
                        sigma=sigma,
                    )
                else:
                    if "omega" not in self.fields:
                        raise RuntimeError(
                            "Frequency-domain mass assembly requires "
                            "problem.fields['omega']. Call through Solver or set "
                            "omega explicitly."
                        )
                    omega = float(self.fields["omega"])
                    if abs(omega) < 1e-15:
                        M = 0 * self.stiffness.assemble(
                            basis,
                            nu=np.ones((basis.nelems, 1)),
                        )
                    else:
                        M = self.mass.assemble(
                            basis,
                            omega=omega,
                            sigma=sigma,
                        )
            else:
                # Zero mass contribution for nonlinear-mass materials here.
                # Their contribution belongs to assemble_mass_nonlinear().
                M = 0 * self.stiffness.assemble(
                    basis,
                    nu=np.ones((basis.nelems, 1)),
                )
            self.M_linear = M if self.M_linear is None else self.M_linear + M
        self.M_total = self.M_linear
        return self.M_linear

    def assemble_mass_nonlinear(self):
        self.M_nonlinear = None

        for mat_name, mat in self.materials.items():
            if mat_name not in self.skmesh.subdomains:
                raise KeyError(f"Material '{mat_name}' not found in mesh subdomains.")

            if mat.is_mass_linear:
                continue

            raise NotImplementedError(
                "Nonlinear magnetic mass assembly is not implemented yet."
            )

        return self.M_nonlinear
    #
    # def assemble_mass(self):
    #     self.M_total = None
    #     for mat_name, mat in self.materials.items():
    #
    #         if mat_name not in self.skmesh.subdomains:
    #             raise KeyError(f"Material '{mat_name}' not found in mesh subdomains.")
    #         basis = Basis(self.skmesh, self.elemtype, elements=mat_name)
    #         sigma = self._material_runtime_array(mat_name, mat, "Sigma", 0.0)
    #         if self.domain == AnalysisDomain.TIME:
    #             M = self.mass.assemble(
    #                 basis,
    #                 sigma=sigma,
    #             )
    #         else:
    #             if "omega" not in self.fields:
    #                 raise RuntimeError(
    #                     "Frequency-domain mass assembly requires problem.fields['omega']. "
    #                     "Call through Solver or set omega explicitly."
    #                 )
    #             omega = float(self.fields["omega"])
    #             if abs(omega) < 1e-15:
    #                 M = 0 * self.stiffness.assemble(
    #                     basis,
    #                     nu=np.ones((basis.nelems, 1)),
    #                 )
    #             else:
    #                 M = self.mass.assemble(
    #                     basis,
    #                     omega=omega,
    #                     sigma=sigma,
    #                 )
    #         self.M_total = M if self.M_total is None else self.M_total + M
    #     return self.M_total
    def assemble_source_rhs(self):
        """
        Assemble source vector using current runtime material parameters.
        User-defined material parameters may be scalar, callable, or time series.
        The solver evaluates them for the current timestep and stores the
        evaluated scalar values in self.material_runtime.
        """
        self.rhs_total = None
        for mat_name, mat in self.materials.items():
            if mat_name not in self.skmesh.subdomains:
                continue
            basis = Basis(self.skmesh, self.elemtype, elements=mat_name)
            params = self.material_runtime.get(mat_name, {})
            sigma = self._material_runtime_array(mat_name, mat, "Sigma", 0.0)
            J = self._material_runtime_value(mat_name, mat, "J", 0.0)
            gradV = self._material_runtime_value(mat_name, mat, "gradV", 0.0)
            imposed_gradV = self._material_imposed_gradV(mat_name, default=None)
            if imposed_gradV is not None:
                gradV = imposed_gradV
            if self._material_unknown_circuit_name(mat_name) is not None:
                gradV = 0.0
            rhs = self.rhs.assemble(
                basis,
                J=J,
                sigma=sigma,
                gradV=gradV,
            )
            self.rhs_total = rhs if self.rhs_total is None else self.rhs_total + rhs
        return self.rhs_total
    def assemble_stiffness_nonlinear(self):
        """
        Assemble stiffness contribution of nonlinear materials.
        This is called during iterations.
        Returns K_nonlinear: Sparse stiffness matrix contribution from nonlinear materials.
        """
        self.K_nonlinear = None
        for mat_name, mat in self.materials.items():
            if mat_name not in self.skmesh.subdomains:
                raise KeyError(f"Material '{mat_name}' not found in mesh subdomains.")
            if mat.is_stiffness_linear:
                continue # We have done this during init. Linear materials' matrices are not to be updated.
            else:
                elems = self.skmesh.subdomains[mat_name]
                basis = Basis(self.skmesh, self.elemtype, elements=mat_name)
                fields = self._gather_fields(mat, elems)
                K = self.assemble_material_stiffness(
                    basis=basis,
                    mat=mat,
                    elems=elems,
                    fields=fields,
                )
            self.K_nonlinear = K if self.K_nonlinear is None else self.K_nonlinear + K
        return self.K_nonlinear

## ---------------------- POST-PROCESSING --------------------------------------------------------------------- ##
    def compute_Bmag_elem(self, u):
        """
        Compute element-wise magnetic flux density magnitude from the current
        vector potential solution.
        Returns
        -------
        Bmag : np.ndarray
            Array of shape (n_elements,).
        Notes
        -----
        For planar Az formulation:
            Bx = dA/dy
            By = -dA/dx
        For axisymmetric Aphi formulation, the same curl convention is used as in
        magnetic_stiffness_axisym().
        """
        basis = Basis(self.skmesh, self.elemtype)
        uh = basis.interpolate(u)
        gradA = np.asarray(uh.grad)
        if self.geomtype == "planar":
            Bx = gradA[1]
            By = -gradA[0]
        elif self.geomtype == "axi":
            # Coordinate convention:
            # x[0] = r
            # x[1] = z
            # Use the same effective curl components as in
            # magnetic_stiffness_axisym():
            # curl_u = (dA/dz + A/r, -dA/dr)
            X = basis.global_coordinates()
            r = np.asarray(X[0]) + 1e-10
            A = np.asarray(uh.value)
            Bx = -gradA[1]
            By = gradA[0] + A / r

        else:
            raise NotImplementedError(
                f"compute_Bmag_elem is not implemented for geomtype='{self.geomtype}'."
            )
        B2 = np.abs(Bx) ** 2 + np.abs(By) ** 2
        # B2 usually has shape (n_elements, n_qp).
        # Current material model expects one scalar per element, so average over
        # quadrature points.
        if B2.ndim == 1:
            return np.sqrt(B2).astype(float)
        return np.sqrt(np.mean(B2, axis=-1)).astype(float)



# Legacy / TODO: create models with similar / same functionality
# @dataclass(kw_only=True)
# class MagneticBoundaryBaseClass(Boundary):
#     boundary_format: int = 0
#     A0: float = 0
#     A1: float = 0
#     A2: float = 0
#     Phi: float = 0
#     Mu: float = 0
#     Sig: float = 0
#     c0: float = 0
#     c1: float = 0
#     ia: float = 0
#     oa: float = 0
#
#     def __str__(self):
#         cmd = Template(
#             "mi_addboundprop($propname, $A0, $A1, $A2, $Phi, $Mu, "
#             "$Sig, $c0, $c1, $boundary_format, $ia, $oa)"
#         )
#         return cmd.substitute(
#             propname="'" + self.name + "'",
#             A0=self.A0,
#             A1=self.A1,
#             A2=self.A2,
#             Phi=self.Phi,
#             Mu=self.Mu,
#             Sig=self.Sig,
#             c0=self.c0,
#             c1=self.c1,
#             boundary_format=self.boundary_format,
#             ia=self.ia,
#             oa=self.oa,
#         )
#
#
# @dataclass
# class MagneticDirichlet(MagneticBoundaryBaseClass):
#     def __post_init__(self):
#         self.boundary_format = 0
#
#
# class MagneticMixed(MagneticBoundaryBaseClass):
#     def __init__(self, name, c_0=0.0, c_1=0.0):
#         self.name = name
#         self.c0 = c_0
#         self.c1 = c_1
#         self.boundary_format = 2
#
#
# class MagneticAnti(MagneticBoundaryBaseClass):
#     def __init__(self, name):
#         self.name = name
#         self.boundary_format = 5
#
#
# class MagneticPeriodic(MagneticBoundaryBaseClass):
#     def __init__(self, name):
#         self.name = name
#         self.boundary_format = 4
#
#
# class MagneticAntiPeriodicAirgap(MagneticBoundaryBaseClass):
#     def __init__(self, name):
#         self.name = name
#         self.boundary_format = 7
#
#
# class MagneticPeriodicAirgap(MagneticBoundaryBaseClass):
#     def __init__(self, name):
#         self.name = name
#         self.boundary_format = 6
#
#
# @dataclass
# class MagneticBoundaryModification(Boundary):
#     propnum: float = 0
#     value: float = 0
#
#     def __str__(self):
#         cmd = Template("mi_modifyboundprop($propname, $propnum, $value)")
#         return cmd.substitute(
#             propname="'" + self.name + "'",
#             propnum=self.propnum,
#             value=self.value,
#         )
