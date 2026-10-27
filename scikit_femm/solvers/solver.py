from __future__ import annotations

from typing import Callable, Optional
from copy import deepcopy
from time import perf_counter
import numpy as np

from skfem import Basis, condense

from ..core.general import AnalysisDomain
from .linear import solve_linear_system
from .nonlinear import scaled_residual, real_blocks, from_real_blocks, numerical_tangent


class Solver:
    """
    Minimal FEM solver.

    Responsibilities:
        - step/time/sweep handling
        - runtime source and boundary evaluation
        - external fields, currently omega
        - linear or residual-validated Picard/Newton/hybrid solve
        - history-dependent material state update after convergence

    The problem object must provide:
        - assemble_stiffness_linear()
        - assemble_stiffness_nonlinear()
        - assemble_mass_linear()
        - assemble_mass_nonlinear()
        - assemble_source_rhs()
        - assemble_boundaries()
        - _gather_fields(mat, elems)
        - optional compute_<field>_elem(u) methods, e.g. compute_Bmag_elem(u)
    """

    def __init__(
        self,
        problem,
        *,
        omega=None,
        steps=None,
        times=None,
        t_start: float = 0.0,
        t_end: float = 0.0,
        dt: Optional[float] = None,
        max_iter: int = 50,
        relaxation: float = 1.0,
        linear_solver: Optional[Callable] = None,
        initial_solution=None,
        adaptive_relaxation: bool = False,
        relaxation_min: float = 0.02,
        relaxation_max: float = 0.8,
        relaxation_growth: float = 1.15,
        relaxation_shrink: float = 0.5,
        reject_worse_steps: bool = True,
        i_am_impatient: bool = True,
        nonlinear_method: str = 'picard',
        hybrid_picard_steps: int = 3,
        newton_fallback: bool = True,
        armijo: float = 1e-4,
        max_backtracks: int = 20,
    ):
        self.problem = problem
        self.domain = AnalysisDomain(problem.domain)

        self.omega = omega
        self.tol = problem.precision
        self.max_iter = int(max_iter)
        self.relaxation = float(relaxation)
        self.adaptive_relaxation = bool(adaptive_relaxation)
        self.relaxation_min = float(relaxation_min)
        self.relaxation_max = float(relaxation_max)
        self.relaxation_growth = float(relaxation_growth)
        self.relaxation_shrink = float(relaxation_shrink)
        self.reject_worse_steps = bool(reject_worse_steps)
        self.impatientsolver = bool(i_am_impatient)
        self.nonlinear_method = nonlinear_method
        self.hybrid_picard_steps = int(hybrid_picard_steps)
        self.newton_fallback = bool(newton_fallback)
        self.armijo, self.max_backtracks = float(armijo), int(max_backtracks)
        if nonlinear_method not in ('picard', 'newton', 'hybrid'):
            raise ValueError('nonlinear_method must be picard, newton or hybrid.')
        if self.max_iter < 1 or not np.isfinite(self.tol) or self.tol <= 0:
            raise ValueError('max_iter and problem.precision must be positive.')
        if (not 0 < self.relaxation_min <= self.relaxation_max <= 1
                or not 0 < self.relaxation_shrink < 1 or self.relaxation_growth < 1
                or not 0 < self.armijo < 1 or self.max_backtracks < 1
                or self.hybrid_picard_steps < 0):
            raise ValueError('Invalid relaxation or line-search controls.')

        if not (0.0 < self.relaxation <= 1.0):
            raise ValueError("relaxation must satisfy 0 < relaxation <= 1.")
        if self.adaptive_relaxation and not (self.relaxation_min <= self.relaxation <= self.relaxation_max):
            self.relaxation = min(max(self.relaxation, self.relaxation_min), self.relaxation_max)
        self.relaxation_history = []
        self.linear_solver = linear_solver
        self.initial_solution = initial_solution

        self.steps = self.setup_steps(
            steps=steps,
            times=times,
            t_start=t_start,
            t_end=t_end,
            dt=dt,
        )
        self.n_steps = len(self.steps)

        if not hasattr(self.problem, "fields") or self.problem.fields is None:
            self.problem.fields = {}

        if not hasattr(self.problem, "material_runtime"):
            self.problem.material_runtime = {}

        if not hasattr(self.problem, "boundary_runtime"):
            self.problem.boundary_runtime = {}

        self.solution = None
        self.solutions = []

        self.converged = False
        self.n_iter = 0
        self.residual_history = []

        self.step_reports = []
        self.jacobian_count = 0
        self.jacobian_nnz = 0
        self.jacobian_source = None
        self.newton_fallback_count = 0

        self._snapshot_runtime_inputs()
        self._validate_runtime_inputs()

    # ------------------------------------------------------------------
    # Step handling
    # ------------------------------------------------------------------

    def setup_steps(self, *, steps=None, times=None, t_start=0.0, t_end=0.0, dt=None):
        if steps is not None:
            step_array = np.asarray(steps, dtype=float)

        elif times is not None:
            step_array = np.asarray(times, dtype=float)

        elif dt is not None:
            dt = float(dt)
            if dt <= 0.0:
                raise ValueError("dt must be positive.")

            step_array = np.arange(
                float(t_start),
                float(t_end) + 0.5 * dt,
                dt,
                dtype=float,
            )

        else:
            step_array = np.asarray([0.0], dtype=float)

        if step_array.ndim != 1:
            raise ValueError("steps must be a one-dimensional sequence.")

        if len(step_array) == 0:
            raise ValueError("Step sequence is empty.")

        if not np.all(np.isfinite(step_array)):
            raise ValueError('Step values must be finite.')

        if self.domain == AnalysisDomain.TIME:
            if len(step_array) > 1 and np.any(np.diff(step_array) <= 0.0):
                raise ValueError("times must be strictly increasing in TIME domain.")

        return step_array

    def step_dt(self, k: int) -> float:
        if self.domain != AnalysisDomain.TIME:
            raise RuntimeError("step_dt() is only meaningful in time domain.")

        if k <= 0:
            raise RuntimeError("Transient solve starts from k=1.")

        return float(self.steps[k] - self.steps[k - 1])

    # ------------------------------------------------------------------
    # Runtime input handling
    # ------------------------------------------------------------------

    def _material_runtime_parameter_names(self, mat):
        """Return the runtime parameter names declared by a material.

        Physics-specific material classes should declare e.g.
            runtime_parameters = ("Sigma", "J", "gradV")
        or
            runtime_parameters = ("k", "rho", "cp", "q")

        The fallback keeps older material classes usable while the refactor is
        being completed.
        """
        declared = getattr(mat, "runtime_parameters", None)

        if declared is not None:
            return tuple(declared)

        fallback_candidates = (
            "Sigma",
            "J",
            "gradV",
            "k",
            "rho",
            "cp",
            "q",
        )

        return tuple(
            name for name in fallback_candidates
            if hasattr(mat, name)
        )

    def _snapshot_runtime_inputs(self):
        """Store original user-defined material and boundary runtime values.

        The solver is deliberately physics-agnostic here.  It asks each
        material which attributes are runtime-controlled through its
        ``runtime_parameters`` tuple and stores only those values.
        """

        self._material_inputs = {}

        for mat_name, mat in self.problem.materials.items():
            values = {}

            for attr in self._material_runtime_parameter_names(mat):
                if not hasattr(mat, attr):
                    raise AttributeError(
                        f"Material '{mat_name}' declares runtime parameter "
                        f"'{attr}', but this attribute does not exist."
                    )

                values[attr] = getattr(mat, attr)

            self._material_inputs[mat_name] = values

        self._boundary_inputs = {}

        for bc_name, bc in self.problem.boundaries.items():
            model = getattr(bc, "model", None)

            if model is None:
                raise TypeError(
                    f"Boundary '{bc_name}' has no model. "
                    "Expected Boundary(name=..., model=...)."
                )

            values = {}

            for attr in getattr(model, "time_dependent_parameters", ()):
                if not hasattr(model, attr):
                    raise AttributeError(
                        f"Boundary model '{model.__class__.__name__}' declares "
                        f"time-dependent parameter '{attr}', but this attribute does not exist."
                    )

                values[attr] = getattr(model, attr)

            self._boundary_inputs[bc_name] = values

    def _elementwise_lengths_for_material(self, mat_name):
        lengths = set()
        mesh = getattr(self.problem, "skmesh", None)

        if mesh is None:
            return lengths

        try:
            lengths.add(int(mesh.t.shape[1]))
        except Exception:
            pass

        try:
            elems = mesh.subdomains[mat_name]
            lengths.add(int(len(elems)))
        except Exception:
            pass

        return lengths

    def _looks_like_elementwise_array(self, value, *, mat_name=None) -> bool:
        if mat_name is None:
            return False

        arr = np.asarray(value)

        if arr.ndim != 1:
            return False

        return int(arr.size) in self._elementwise_lengths_for_material(mat_name)

    def _validate_runtime_value(self, value, name: str, *, mat_name=None, allow_elementwise=False):
        """Validate scalar, callable, time-series, or elementwise runtime input.

        Accepted material values:
            scalar
            callable
            1D elementwise array, length n_total_elements or n_local_elements
            1D time series, length n_steps
            2D time series, shape (n_steps, n_values) or (n_values, n_steps)
            dict keyed by step index or step value

        Boundary values use the same rules, except elementwise arrays are not
        accepted by default.
        """
        if value is None:
            return

        if callable(value):
            return

        if isinstance(value, (int, float, complex, np.number)):
            return

        if isinstance(value, dict):
            # Step-keyed dictionaries are intentionally validated lazily: keys
            # may be physical step values, not necessarily integer indices.
            return

        if isinstance(value, (list, tuple, np.ndarray)):
            arr = np.asarray(value, dtype=object if isinstance(value, (list, tuple)) else None)

            if arr.ndim == 0:
                return

            if arr.ndim == 1:
                if allow_elementwise and self._looks_like_elementwise_array(value, mat_name=mat_name):
                    return

                if len(value) == self.n_steps:
                    return

                raise ValueError(
                    f"Runtime input '{name}' has length {len(value)}. "
                    f"Expected {self.n_steps} time steps"
                    + (
                        " or an elementwise array matching the material subdomain."
                        if allow_elementwise else "."
                    )
                )

            if arr.ndim == 2:
                if arr.shape[0] == self.n_steps or arr.shape[1] == self.n_steps:
                    return

                raise ValueError(
                    f"Runtime input '{name}' has shape {arr.shape}. "
                    f"Expected a time-dependent array with one axis of length {self.n_steps}."
                )

            raise ValueError(
                f"Runtime input '{name}' must be scalar, callable, dict, 1D array, "
                f"or 2D time-dependent array. Got shape {arr.shape}."
            )

        raise TypeError(
            f"Unsupported runtime input '{name}' of type {type(value).__name__}."
        )

    def _validate_runtime_inputs(self):
        for mat_name, values in self._material_inputs.items():
            for attr, value in values.items():
                self._validate_runtime_value(
                    value,
                    f"{mat_name}.{attr}",
                    mat_name=mat_name,
                    allow_elementwise=True,
                )

        for bc_name, values in self._boundary_inputs.items():
            for attr, value in values.items():
                self._validate_runtime_value(value, f"{bc_name}.{attr}")

        if self.omega is not None:
            self._validate_runtime_value(self.omega, "omega")

    def _eval_callable_runtime_value(self, value, *, step_value, step_index, fields):
        for args in (
            (step_value, fields),
            (step_value,),
            (fields,),
            (step_index, step_value, fields),
            (step_index, step_value),
            (step_index,),
        ):
            try:
                return value(*args)
            except TypeError:
                continue

        return value()

    def _eval_runtime_value(self, value, k: int, default=0.0, *, mat_name=None):
        """Evaluate a runtime value for step ``k``.

        1D elementwise material arrays are returned unchanged so the problem's
        localizer can slice them by subdomain.  2D arrays are interpreted as
        time-dependent scalar/elementwise values and indexed by the step axis.
        """
        if value is None:
            return default

        step_value = self.steps[k]
        fields = getattr(self.problem, "fields", {})

        if callable(value):
            return self._eval_callable_runtime_value(
                value,
                step_value=step_value,
                step_index=int(k),
                fields=fields,
            )

        if isinstance(value, dict):
            if k in value:
                return value[k]
            if step_value in value:
                return value[step_value]
            if float(step_value) in value:
                return value[float(step_value)]
            raise KeyError(
                f"Runtime value has no key for step_index={k} "
                f"or step_value={step_value}."
            )

        if isinstance(value, np.ndarray):
            arr = value

            if arr.ndim == 0:
                return arr.item()

            if arr.ndim == 1:
                if self._looks_like_elementwise_array(arr, mat_name=mat_name):
                    return arr

                if arr.size == self.n_steps:
                    return arr[k]

                return arr

            if arr.ndim == 2:
                if arr.shape[0] == self.n_steps:
                    return arr[k]
                if arr.shape[1] == self.n_steps:
                    return arr[:, k]

            return arr

        if isinstance(value, (list, tuple)):
            if self._looks_like_elementwise_array(value, mat_name=mat_name):
                return value

            if len(value) == self.n_steps:
                return value[k]

            return value

        return value
    # ------------------------------------------------------------------
    # Step preparation
    # ------------------------------------------------------------------

    def update_fields_for_step(self, k: int):
        p = self.problem

        p.fields["step_index"] = int(k)
        p.fields["step_value"] = self.steps[k]

        if self.domain == AnalysisDomain.TIME:
            p.fields["time_index"] = int(k)
            p.fields["physical_time"] = float(self.steps[k])
            p.fields.pop("omega", None)

        elif self.domain in (AnalysisDomain.FREQUENCY, AnalysisDomain.SWEEP):
            if self.omega is None:
                omega = getattr(p, "omega", 0.0)
            else:
                omega = self._eval_runtime_value(self.omega, k, default=0.0)

            p.fields["omega"] = float(omega)
            if not np.isfinite(p.fields['omega']):
                raise ValueError('Angular frequency must be finite.')

        else:
            raise ValueError(
                f"Unknown domain {self.domain}. "
                "Expected FREQUENCY, TIME, or SWEEP."
            )

    def update_runtime_inputs_for_step(self, k: int):
        p = self.problem

        p.material_runtime = {}

        for mat_name, mat in p.materials.items():
            original = self._material_inputs.get(mat_name, {})

            p.material_runtime[mat_name] = {
                attr: self._eval_runtime_value(
                    value,
                    k,
                    default=getattr(mat, attr, None),
                    mat_name=mat_name,
                )
                for attr, value in original.items()
            }

        p.boundary_runtime = {}

        for bc_name in p.boundaries:
            original = self._boundary_inputs[bc_name]

            p.boundary_runtime[bc_name] = {
                attr: self._eval_runtime_value(value, k, default=value)
                for attr, value in original.items()
            }

    def _has_nonlinear_boundaries(self):
        has_nonlinear_boundaries = getattr(self.problem, "has_nonlinear_boundaries", False)

        if callable(has_nonlinear_boundaries):
            has_nonlinear_boundaries = has_nonlinear_boundaries()

        return bool(has_nonlinear_boundaries)

    def prepare_step(self, k: int):
        """
        Called exactly once per external step.

        This updates:
            - p.fields
            - p.material_runtime
            - p.boundary_runtime
            - p.K_linear
            - p.M_linear and p.M_nonlinear
            - p.rhs_total
            - boundary contributions
        """

        p = self.problem
        self.update_fields_for_step(k)
        self.update_runtime_inputs_for_step(k)
        if hasattr(p, 'prepare_runtime_assembly'):
            p.prepare_runtime_assembly()
        p.assemble_stiffness_linear()
        p.assemble_mass_linear()
        p.assemble_source_rhs()
        has_circuits = getattr(p, "has_circuits", False)
        if callable(has_circuits):
            has_circuits = has_circuits()

        if has_circuits:
            p.assemble_circuit_terms()
        if self._has_nonlinear_boundaries():
            self.Kb, self.rb, self.D, self.x = p.assemble_boundaries(u_iter=None)
        else:
            self.Kb, self.rb, self.D, self.x = p.assemble_boundaries()


    # ------------------------------------------------------------------
    # Iteration-dependent fields
    # ------------------------------------------------------------------

    def _iteration_field_names(self):
        names = set()
        for mat in self.problem.materials.values():
            for name in getattr(mat, "iteration_fields", ()):
                names.add(name)
        return tuple(sorted(names))

    def update_iteration_fields(self, u):
        """
        Called inside Picard iteration.

        Naming convention:
            Bmag    -> problem.compute_Bmag_elem(u)
            Hmag    -> problem.compute_Hmag_elem(u)
        """

        p = self.problem

        for name in self._iteration_field_names():
            provider_name = f"compute_{name}_elem"
            provider = getattr(p, provider_name, None)

            if provider is None:
                raise RuntimeError(
                    f"Missing provider for iteration field '{name}'. "
                    f"Expected method: problem.{provider_name}(u)."
                )

            p.fields[name] = provider(u)

    # ------------------------------------------------------------------
    # Assembly and solve
    # ------------------------------------------------------------------

    @staticmethod
    def _copy_matrix_or_none(matrix):
        return None if matrix is None else matrix.copy()

    @staticmethod
    def _combine_matrices(*matrices):
        result = None

        for matrix in matrices:
            if matrix is None:
                continue
            result = matrix.copy() if result is None else result + matrix

        return result

    def assemble_system(self, *, u_prev=None, transient=False, u_iter=None):
        p = self.problem

        if getattr(p, "K_linear", None) is None:
            raise RuntimeError("K_linear is None. Did you call prepare_step()?")

        if getattr(p, "rhs_total", None) is None:
            raise RuntimeError("rhs_total is None. Did you call assemble_source_rhs()?")

        K = p.K_linear.copy()
        rhs = p.rhs_total.copy()

        if not getattr(p, "Klinearproblem", True):
            p.assemble_stiffness_nonlinear()
            if getattr(p, "K_nonlinear", None) is not None:
                K = K + p.K_nonlinear

        if not getattr(p, "Mlinearproblem", True):
            p.assemble_mass_nonlinear()

        M = self._combine_matrices(
            getattr(p, "M_linear", None),
            getattr(p, "M_nonlinear", None),
        )

        if M is not None:
            if transient:
                if u_prev is None:
                    raise RuntimeError("Transient assembly requires u_prev.")

                dt = self.step_dt(self.current_step)
                K = K + M / dt
                rhs = rhs + (M @ u_prev) / dt

            else:
                K = K + M

        # Reassemble nonlinear boundary terms around the current iteration step result.
        if self._has_nonlinear_boundaries():
            self.Kb, self.rb, self.D, self.x = p.assemble_boundaries(u_iter=u_iter)

        if self.Kb is not None:
            K = K + self.Kb

        if self.rb is not None:
            rhs = rhs + self.rb

        if hasattr(p, "apply_circuits_to_system"):
            dt = self.step_dt(self.current_step) if transient else None
            K, rhs, D, x = p.apply_circuits_to_system(
                K,
                rhs,
                self.D,
                self.x,
                u_prev=u_prev,
                dt=dt,
                transient=transient,
            )
            return K, rhs, D, x

        return K, rhs, self.D, self.x

    def solve_algebraic_system(self, K, rhs, D=None, x=None):
        self.linear_solve_count += 1
        if self.linear_solver is None:
            prescribed = {} if D is None else {int(i): x[i] if x is not None else 0 for i in D}
            return solve_linear_system(K, rhs, prescribed=prescribed).solution.copy()
        if D is None:
            result = self.linear_solver(K, rhs)
        else:
            Kc, rhsc, xc, I = condense(K, rhs, D=D, x=x)
            result = xc.copy()
            result[I] = self.linear_solver(Kc, rhsc)
        if not np.all(np.isfinite(result)):
            raise RuntimeError('Custom linear solver returned nonfinite values.')
        return result

    def unpack_field_solution(self, u):
        if hasattr(self.problem, "split_solution"):
            return self.problem.split_solution(u)
        return u

    def initial_vector(self):
        if self.initial_solution is not None:
            vector = np.asarray(self.initial_solution)
            size = Basis(self.problem.skmesh, self.problem.elemtype).N
            if vector.shape != (size,) or not np.all(np.isfinite(vector)):
                raise ValueError('initial_solution must be a finite vector matching the FE basis.')
            return vector.copy()

        basis = Basis(self.problem.skmesh, self.problem.elemtype)

        dtype = complex if self.domain in (AnalysisDomain.FREQUENCY,AnalysisDomain.SWEEP) else float
        return np.zeros(basis.N, dtype=dtype)
    # ------------------------------------------------------------------
    # One step
    # ------------------------------------------------------------------
    def _finish_step(self):
        if self.domain == AnalysisDomain.TIME:
            self.update_material_states()

    def solve_step(self, k: int, *, u_prev=None, transient=False):
        """Transactional external step; failure never commits history."""
        saved = {name: deepcopy(getattr(self.problem, name)) for name in
                 ('fields', 'material_runtime', 'boundary_runtime', 'circuit_solution', 'circuit_gradV')
                 if hasattr(self.problem, name)}
        states = {name: deepcopy(mat.state) for name, mat in self.problem.materials.items()
                  if hasattr(mat, 'state')}
        previous_solution = self.solution
        self.assembly_count = self.linear_solve_count = 0
        self.jacobian_count = self.jacobian_nnz = self.newton_fallback_count = 0
        self.jacobian_source = None
        self.residual_history, self.update_history, self.relaxation_history = [], [], []
        self.converged = False
        self.n_iter = 0
        started = perf_counter()
        try:
            result = self._solve_step(k, u_prev=u_prev, transient=transient)
            self._finish_step()
            return result
        except Exception:
            self.failed_solution = None if self.solution is None else self.solution.copy()
            self.solution = previous_solution
            self.converged = False
            for name, value in saved.items():
                setattr(self.problem, name, value)
            for name, value in states.items():
                self.problem.materials[name].state = value
            raise
        finally:
            self.step_reports.append(dict(step=k, converged=self.converged, iterations=self.n_iter,
                residual=self.residual_history[-1] if self.residual_history else None,
                assemblies=self.assembly_count, linear_solves=self.linear_solve_count,
                seconds=perf_counter()-started, method=self.nonlinear_method,
                jacobians=self.jacobian_count, jacobian_nnz=self.jacobian_nnz,
                jacobian_source=self.jacobian_source, newton_fallbacks=self.newton_fallback_count))

    def _solve_step(self, k, *, u_prev=None, transient=False):
        self.current_step = int(k)
        self.prepare_step(k)
        nfield = Basis(self.problem.skmesh, self.problem.elemtype).N
        history = any(getattr(m, 'is_history_dependent', False) for m in self.problem.materials.values())
        if history and self.nonlinear_method != 'picard':
            raise ValueError('Newton requires a memoryless law or a validated trial/commit tangent contract.')

        def assemble(z):
            self.update_iteration_fields(z[:nfield])
            self.assembly_count += 1
            snapshots = {}
            for name, mat in self.problem.materials.items():
                if getattr(mat, 'is_history_dependent', False):
                    if getattr(mat, 'state', None) is None and hasattr(mat, 'initialize_state'):
                        cells = self.problem.skmesh.subdomains[name]
                        mat.initialize_state(n_elements=len(cells), **self.problem._gather_fields(mat, cells))
                    snapshots[name] = deepcopy(mat.state)
            try:
                return self.assemble_system(u_prev=u_prev, transient=transient, u_iter=z[:nfield])
            finally:
                for name, state in snapshots.items():
                    self.problem.materials[name].state = state

        seed = self.initial_vector() if u_prev is None else np.asarray(u_prev).copy()
        K, rhs, D, x = assemble(seed)
        z = np.zeros(len(rhs), dtype=np.result_type(K.dtype, rhs.dtype, seed.dtype))
        z[:nfield] = seed
        D = np.array([], dtype=int) if D is None else np.asarray(D, dtype=int)
        if len(D):
            z[D] = 0 if x is None else x[D]
        free = np.setdiff1d(np.arange(len(z)), D)
        is_linear = self.problem.linearproblem and not self._has_nonlinear_boundaries()

        def accept(value, iteration, error):
            self.update_iteration_fields(value[:nfield])
            self.solution = self.unpack_field_solution(value).copy()
            self.converged, self.n_iter = True, iteration
            if not self.residual_history or self.residual_history[-1] != error:
                self.residual_history.append(error)
            return self.solution

        if is_linear:
            z = self.solve_algebraic_system(K, rhs, D=D, x=x)
            error = scaled_residual(K, z, rhs, D)
            if error > max(self.tol, 128*np.finfo(float).eps):
                raise RuntimeError(f'Linear residual {error:g} exceeds tolerance.')
            return accept(z, 1, error)

        for it in range(1, self.max_iter+1):
            K, rhs, current_D, x = assemble(z)
            normalized_D = np.array([], dtype=int) if current_D is None else np.asarray(current_D, dtype=int)
            if not np.array_equal(normalized_D, D):
                raise ValueError('Iteration-dependent Dirichlet topology is unsupported.')
            old_error = scaled_residual(K, z, rhs, D)
            if old_error <= self.tol:
                return accept(z, it-1, old_error)
            use_newton = self.nonlinear_method == 'newton' or (
                self.nonlinear_method == 'hybrid' and it > self.hybrid_picard_steps)
            alpha = self.relaxation

            def picard_direction():
                return self.solve_algebraic_system(K, rhs, D=D, x=x)-z

            if use_newton:
                complex_field = np.iscomplexobj(z)
                def residual_real(y):
                    trial = z.copy()
                    trial[free] = from_real_blocks(y, complex_field)
                    A, b, _, _ = assemble(trial)
                    return real_blocks((A @ trial-b)[free])
                y = real_blocks(z[free])
                provider = getattr(self.problem, 'residual_jacobian', None)
                sparse_provider = getattr(self.problem, 'assemble_residual_jacobian', None)
                if provider is not None:
                    J = provider(z, free=free, residual=residual_real)
                    self.jacobian_source = 'custom'
                elif sparse_provider is not None:
                    from .tangents import reduced_jacobian
                    full = sparse_provider(z, matrix=K, transient=transient, u_prev=u_prev,
                        dt=self.step_dt(self.current_step) if transient else None)
                    J = reduced_jacobian(full, free, complex_field=complex_field)
                    self.jacobian_source = 'sparse-element'
                else:
                    J = numerical_tangent(residual_real, y)
                    self.jacobian_source = 'numerical-oracle'
                self.jacobian_count += 1
                self.jacobian_nnz = max(self.jacobian_nnz, int(J.nnz))
                try:
                    delta = self.solve_algebraic_system(J, -real_blocks((K @ z-rhs)[free]))
                    direction = np.zeros_like(z)
                    direction[free] = from_real_blocks(delta, complex_field)
                    alpha = 1.0
                except ValueError:
                    if not self.newton_fallback:
                        raise
                    direction = picard_direction()
                    alpha = self.relaxation
                    self.newton_fallback_count += 1
            else:
                direction = picard_direction()

            # A fixed residual scale avoids accepting steps merely by inflating A(z).
            # A zero field has no flux scale on unloaded rows. Include the
            # proposed increment so their first nonzero residual does not get
            # divided by machine epsilon. Freeze this scale during the search.
            scales = np.asarray(abs(K) @ (abs(z)+abs(direction))) + abs(rhs)
            scales = np.maximum(scales, np.finfo(float).eps*max(float(np.max(scales)), np.finfo(float).tiny))
            old_merit = np.linalg.norm((K @ z-rhs)[free]/scales[free])
            accepted = False
            error = old_error
            for attempt in range(2 if use_newton and self.newton_fallback else 1):
                if attempt:
                    direction, alpha = picard_direction(), self.relaxation
                    self.newton_fallback_count += 1
                for backtrack in range(self.max_backtracks+1):
                    trial = z+alpha*direction
                    if len(D):
                        trial[D] = 0 if x is None else x[D]
                    try:
                        A, b, _, _ = assemble(trial)
                    except ValueError:
                        # Out-of-range constitutive trials may be rejected by
                        # line search; they never become an accepted state.
                        if use_newton:
                            alpha *= self.relaxation_shrink
                            continue
                        raise
                    error = scaled_residual(A, trial, b, D)
                    merit = np.linalg.norm((A @ trial-b)[free]/scales[free])
                    needs_search = use_newton or (self.adaptive_relaxation and self.reject_worse_steps)
                    if error <= self.tol or not needs_search or merit <= (1-self.armijo*alpha)*old_merit:
                        accepted = True
                        break
                    alpha *= self.relaxation_shrink
                if accepted:
                    break
            if not accepted:
                self.solution, self.n_iter = trial[:nfield].copy(), it
                self.residual_history.append(error)
                raise RuntimeError(f'Nonlinear line search failed; residual={error:.3e}.')
            self.update_history.append(float(np.linalg.norm(trial-z)/max(np.linalg.norm(trial), 1)))
            self.relaxation_history.append(alpha)
            self.residual_history.append(error)
            if self.adaptive_relaxation and not use_newton:
                self.relaxation = min(self.relaxation_max, max(self.relaxation_min, alpha*self.relaxation_growth))
            z = trial
            if error <= self.tol:
                return accept(z, it, error)
        self.solution, self.n_iter = z[:nfield].copy(), self.max_iter
        raise RuntimeError(f'{self.nonlinear_method} did not converge in {self.max_iter} iterations; '
                           f'nonlinear residual={self.residual_history[-1]:.3e}.')

    # ------------------------------------------------------------------
    # Material state commit
    # ------------------------------------------------------------------
    def _commit_field_names(self):
        names = set()
        for mat in self.problem.materials.values():
            if not getattr(mat, "is_history_dependent", False):
                continue
            for name in getattr(mat, "iteration_fields", ()):
                names.add(name)
            for name in getattr(mat, "state_update_fields", ()):
                names.add(name)
        return tuple(sorted(names))

    def update_commit_fields(self, u):
        p = self.problem
        for name in self._commit_field_names():
            provider_name = f"compute_{name}_elem"
            provider = getattr(p, provider_name, None)
            if provider is None:
                raise RuntimeError(
                    f"Missing provider for commit field '{name}'. "
                    f"Expected method: problem.{provider_name}(u)."
                )

            p.fields[name] = provider(u)
    def update_material_states(self):
        p = self.problem

        if self.solution is not None:
            self.update_commit_fields(self.solution)

        for mat_name, mat in p.materials.items():
            if not getattr(mat, "is_history_dependent", False):
                continue

            if mat_name not in p.skmesh.subdomains:
                raise KeyError(f"Material '{mat_name}' not found in mesh subdomains.")

            elems = p.skmesh.subdomains[mat_name]
            fields = p._gather_fields(mat, elems, field_names=mat.commit_fields)

            mat.update_state(**fields)
    # ------------------------------------------------------------------
    # Main entry point
    # ------------------------------------------------------------------
    def _validate_domain_material_compatibility(self):
        if self.domain == AnalysisDomain.FREQUENCY and self.n_steps != 1:
            raise RuntimeError(
                "FREQUENCY domain expects exactly one step. "
                "Use AnalysisDomain.SWEEP for multiple frequency/load points."
            )
        has_history = any(
            getattr(mat, "is_history_dependent", False)
            for mat in self.problem.materials.values()
        )

        if has_history and self.domain != AnalysisDomain.TIME:
            raise RuntimeError(
                "History-dependent materials are only supported in TIME domain. "
                "Frequency and sweep solves should be memory-less."
            )

    def solve(self):
        self._validate_domain_material_compatibility()
        if self.domain == AnalysisDomain.FREQUENCY:
            self.solutions = []

            u = self.solve_step(
                0,
                u_prev=None,
                transient=False,
            )

            self.solutions.append(u)
            self.solution = u

            return u

        if self.domain == AnalysisDomain.TIME:
            if self.n_steps < 2:
                raise RuntimeError("Time-domain solve requires at least two time points.")

            self.solutions = []

            u_prev = self.initial_vector()
            self.solutions.append(u_prev)

            for k in range(1, self.n_steps):
                u = self.solve_step(
                    k,
                    u_prev=u_prev,
                    transient=True,
                )

                self.solutions.append(u)
                u_prev = u

            self.solution = self.solutions[-1]
            return self.solutions

        if self.domain == AnalysisDomain.SWEEP:
            self.solutions = []

            for k in range(self.n_steps):
                u = self.solve_step(
                    k,
                    u_prev=None,
                    transient=False,
                )

                self.solutions.append(u)

            self.solution = self.solutions[-1]
            return self.solutions

        raise ValueError(
            f"Unknown domain {self.domain}. "
            "Expected AnalysisDomain.FREQUENCY, TIME, or SWEEP."
        )
