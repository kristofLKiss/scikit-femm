"""Thermal assembly and transient scalar problem facade."""
from __future__ import annotations
from typing import Any, Optional
import numpy as np
from skfem import (
    Basis,
    BilinearForm,
    LinearForm,
)
from ...mesh.conforming import straight_facet_basis as FacetBasis
from ...core.general import AnalysisDomain, FemmFields
from .materials import HeatMaterial
from .forms import (
    heat_stiffness_planar,
    heat_capacity_planar,
    heat_source_planar,
    heat_stiffness_axisym,
    heat_capacity_axisym,
    heat_source_axisym,
)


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

    def assemble_residual_jacobian(self, vector, *, matrix, **context):
        from .tangent import assemble_jacobian
        return assemble_jacobian(self, vector, matrix=matrix, **context)

    def compute_T_elem(self, u):
        """Return elementwise temperature from the current FE solution."""
        basis = Basis(self.skmesh, self.elemtype)
        uh = basis.interpolate(u)
        Tq = np.asarray(uh, dtype=float)

        if Tq.ndim == 1:
            return Tq.astype(float)

        return np.mean(Tq, axis=-1).astype(float)
