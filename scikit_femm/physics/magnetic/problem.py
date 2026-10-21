"""Magnetic assembly and field/circuit problem facade."""
from pathlib import Path
from enum import Enum
import numpy as np
from scipy.sparse import bmat, csr_matrix
from skfem import (
    Basis,
    BilinearForm,
    LinearForm,
    ElementTriP1,
    ElementTriP2,
    ElementTriP3,
    ElementTriP4,
)
from ...core.general import AnalysisDomain, FemmFields, LengthUnit
from ...coupling.circuits import FieldCircuit, CircuitNetwork
from ...mesh.problem import skFemProblem, get_si
from .forms import (
    magnetic_stiffness_planar,
    magnetic_stiffness_axisym,
    magnetic_stiffness_planar_tensor,
    magnetic_stiffness_axisym_tensor,
    magnetic_mass_frqdomain_planar,
    magnetic_mass_frqdomain_axisym,
    magnetic_mass_tidomain_planar,
    magnetic_mass_tidomain_axisym,
    magnetic_rhs_planar,
    magnetic_rhs_axisym,
    magnetic_sigma_integral_planar,
    magnetic_sigma_integral_axisym,
    magnetic_j_integral_planar,
    magnetic_j_integral_axisym,
    magnetic_sigma_current_integral_planar,
    magnetic_sigma_current_integral_axisym,
    magnetic_j_current_integral_planar,
    magnetic_j_current_integral_axisym,
)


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
    def assemble_residual_jacobian(self, vector, *, matrix, **context):
        """Sparse chain rule for the actual element-reduced constitutive law."""
        from .tangent import assemble_jacobian
        return assemble_jacobian(self, vector, matrix=matrix, **context)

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
            A = np.asarray(uh)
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
