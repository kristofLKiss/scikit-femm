"""Magnetic constitutive laws and material-owned meshing policy wrappers."""
from dataclasses import dataclass
from typing import (
    Any,
    Dict,
    List,
    Optional,
)
from string import Template
import numpy as np
from ...core.general import Material

MU0 = 4.0 * np.pi * 1e-7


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

    def reluctivity_derivative(self, *, n_elements, state=None, **fields):
        """d(nu)/d(Bmag) for a memoryless element-local custom law."""
        from ...solvers.tangents import local_derivative
        if self.is_history_dependent:
            raise ValueError('Newton requires a validated trial/commit tangent contract.')
        if 'Bmag' not in self.iteration_fields:
            return np.zeros(n_elements)
        return local_derivative(lambda b: self.reluctivity(
            n_elements=n_elements, state=state, **{**fields, 'Bmag': b}), fields['Bmag'])

    def reluctivity_tensor_derivative(self, *, n_elements, state=None, **fields):
        from ...solvers.tangents import local_derivative
        if self.is_history_dependent:
            raise ValueError('Newton requires a validated trial/commit tangent contract.')
        keys = ('nu_xx', 'nu_xy', 'nu_yx', 'nu_yy')
        if 'Bmag' not in self.iteration_fields:
            return {key: np.zeros(n_elements) for key in keys}
        return {key: local_derivative(lambda b: self.reluctivity_tensor(
            n_elements=n_elements, state=state, **{**fields, 'Bmag': b})[key], fields['Bmag']) for key in keys}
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

    def reluctivity_derivative(self, *, n_elements, state=None, **fields):
        from ...solvers.tangents import interpolation_slope
        b = self._as_element_array('Bmag', fields['Bmag'], n_elements)
        safe = np.maximum(abs(b), self.eps_B)
        h = np.interp(safe, self.b, self.h)
        derivative = (interpolation_slope(safe, self.b, self.h)*safe-h)/safe**2
        return np.where(abs(b) > self.eps_B, derivative*np.sign(b), 0.)

    def __str__(self):
        return f"LosslessBHCurveModel(n_points={len(self.b)})"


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

    def reluctivity_derivative(self, *, n_elements, state=None, **fields):
        from ...solvers.tangents import interpolation_slope
        b = np.asarray(fields['Bmag'], dtype=float)
        safe = np.maximum(abs(b), self.eps_B)
        h = self._get_h(safe)
        hp = interpolation_slope(safe, self.b, self.h)
        result = (hp*safe-h)/safe**2
        omega = float(fields['omega'])
        if abs(omega) >= 1e-15 and self.frequency_dependent and abs(self.phi_hmax) >= 1e-15:
            hs = np.maximum(abs(h), self.eps_H)
            hsp = np.where(abs(h) > self.eps_H, np.sign(h)*hp, 0.)
            factor = np.deg2rad(self.phi_hmax)/self.mu_eff_max
            theta = factor*safe/hs
            theta_prime = factor*(hs-safe*hsp)/hs**2
            result = np.exp(1j*theta)*(result+1j*h/safe*theta_prime)
        return np.where(abs(b) > self.eps_B, result*np.sign(b), 0.)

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

    def reluctivity_derivative(self, *, n_elements, state=None, **fields):
        b = self._as_element_array('Bmag', fields['Bmag'], n_elements)
        t = self._as_element_array('T', fields['T'], n_elements)
        ft = self.f_temperature(t)
        if np.allclose(ft, ft[0]):
            ft = np.full(n_elements, ft[0])  # Match the production shortcut.
        mu = 1+ft[:, None]*self.mu20_table
        table = MU0*mu*self.H_table
        safe = np.maximum(abs(b), self.eps_B)
        right = np.clip(np.sum(safe[:, None] >= table, axis=1), 1, len(self.H_table)-1)
        left = right-1; rows = np.arange(n_elements)
        slope = (self.H_table[right]-self.H_table[left])/(table[rows, right]-table[rows, left])
        h = self.H_table[left]+slope*(safe-table[rows, left])
        derivative = (slope*safe-h)/safe**2
        return np.where((safe >= table[:, -1]) | (abs(b) <= self.eps_B), 0., derivative*np.sign(b))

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
