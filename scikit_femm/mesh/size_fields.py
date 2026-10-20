import gmsh


def apply_material_mesh_fields(
        self,
        halo_factor: float = 10.0,
        halo_min: float = 0.0,
        halo_override: dict | None = None,
):
    """
    Assumptions:
      - Every 2D face has exactly one material (via blocklabel.onface)
      - Every material has a valid mesh_size (model units)

    Result:
      - Inside each material face: its own mesh_size enforced (via Restrict)
      - Around each material: halo refinement in surrounding space (via Distance+Threshold)
      - Mesh size = min of all fields
    """
    gmsh.model.occ.synchronize()

    if halo_override is None:
        halo_override = {}

    # Use the SAME options as tutorial t10
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)

    # Field-heavy setups often behave better with Delaunay (5)
    # (tutorial note)
    gmsh.option.setNumber("Mesh.Algorithm", 5)

    # --- collect faces per material ---
    faces_by_material: dict[str, set[int]] = {}
    for lbl in self.blocklabels.values():
        if lbl.blockname is None or lbl.onface is None:
            continue
        faces_by_material.setdefault(lbl.blockname, set()).add(int(lbl.onface))

    if not faces_by_material:
        raise RuntimeError("No material-assigned faces found.")

    all_fields: list[int] = []

    def constant_field(value_m: float) -> int:
        f = gmsh.model.mesh.field.add("MathEval")
        gmsh.model.mesh.field.setString(f, "F", str(float(value_m)))
        return f

    def set_surfaces(fid: int, faces: list[int]):
        # Most gmsh versions use SurfacesList for Restrict
        gmsh.model.mesh.field.setNumbers(fid, "SurfacesList", faces)

    for matname, faces_set in faces_by_material.items():
        mat = self.materials.get(matname)
        if mat is None or getattr(mat, "mesh_size", None) is None:
            raise RuntimeError(f"Material '{matname}' has no mesh_size")

        faces = list(map(int, faces_set))
        size_m = float(mat.mesh_size) * self.unit  # model units -> meters

        # --- 1) inside material surface: constant size, restricted to faces
        f_const = constant_field(size_m)

        f_reg = gmsh.model.mesh.field.add("Restrict")
        gmsh.model.mesh.field.setNumber(f_reg, "IField", f_const)  # <-- FIX
        set_surfaces(f_reg, faces)
        all_fields.append(f_reg)

        # --- 2) halo around material: distance to boundary curves of the faces
        curves = set()
        for face in faces:
            for dim, ctag in gmsh.model.getBoundary([(2, face)], oriented=False, recursive=False):
                if dim == 1:
                    curves.add(int(ctag))
        curves = list(curves)

        f_dist = gmsh.model.mesh.field.add("Distance")
        if curves:
            gmsh.model.mesh.field.setNumbers(f_dist, "CurvesList", curves)
            gmsh.model.mesh.field.setNumber(f_dist, "Sampling", 100)
        else:
            # Fallback: use faces if no curves found (rare)
            gmsh.model.mesh.field.setNumbers(f_dist, "SurfacesList", faces)

        dist_max_model = halo_override.get(matname, halo_factor * float(mat.mesh_size))
        dist_max_m = float(dist_max_model) * self.unit  # <-- FIX (no double unit)

        f_th = gmsh.model.mesh.field.add("Threshold")
        gmsh.model.mesh.field.setNumber(f_th, "InField", f_dist)  # <-- FIX
        gmsh.model.mesh.field.setNumber(f_th, "SizeMin", size_m)
        gmsh.model.mesh.field.setNumber(f_th, "SizeMax", 1e9)  # <-- FIX (halo must decay)
        gmsh.model.mesh.field.setNumber(f_th, "DistMin", float(halo_min) * self.unit)
        gmsh.model.mesh.field.setNumber(f_th, "DistMax", dist_max_m)
        all_fields.append(f_th)

    # --- combine all influences ---
    f_final = gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.setNumbers(f_final, "FieldsList", all_fields)
    gmsh.model.mesh.field.setAsBackgroundMesh(f_final)

    return f_final


    def assemble_material_stiffness(self):

        if not self.Bmag_elem: #if empty --> first call
            firstcall = 1
            nt = self.skmesh.t.shape[1]
            Bmag_elem = np.zeros(nt)
            # Create empty basis
            A_total = 0
            M_total = 0
            rhs_total = 0
            self.linearproblem = int(all(
                hasattr(mat, "model") and mat.model.value in (0, 1)
                for mat in self.materials.values()
            ))


        if firstcall and self.skmesh is None:
            raise RuntimeError("Mesh is missing (self.skmesh is None).")
        if firstcall and self.elemtype is None:
            raise RuntimeError("Element type is missing (self.elemtype is None).")


        for mat_name, mat in self.materials.items():
            basis = Basis(self.skmesh,self.elemtype,elements=mat_name)
            if firstcall and (mat_name not in self.skmesh.subdomains): # Should not happen...
                raise KeyError(f"Material '{mat_name}' not in self.skmesh.subdomains.")
            elems = self.skmesh.subdomains[mat_name]
            nu_f = getattr(mat, "_nu_func", None)
            if firstcall and not callable(nu_f):
                raise AttributeError(f"Material '{mat_name}' has no callable _nu_func.")
            nu_elem= mat._nu_func(Bmag_elem[elems]) # Element-size array
            nu_elem_2d = nu_elem.reshape(-1, 1)
            A = self.stiffness.assemble(basis,nu=nu_elem_2d)
            A_total = A_total+A

            # Assemble mass matrix
            if self.omega < 1e-15:
                M = 0*A
            else: # omega is not used in time domain.
                M = self.mass.assemble(basis, omega=self.omega, sigma=sigma_elem)
            M_total = M_total + M

            # Assemble right hand side
            sigma_elem = float(mat.Sigma)
            J_elem = float(mat.J)
            gradV_elem = float(mat.gradV)
            rhs = self.rhs.assemble(basis, J=J_elem, sigma=sigma_elem, gradV=gradV_elem)
            rhs_total = rhs_total + rhs

        # Boundary handling
        dirichlet_names = [
            name for name, bc in self.boundaries.items()
            if getattr(bc, "boundary_format", None) == 0
        ]

        if dirichlet_names:
            D = basis.get_dofs(dirichlet_names)

            # FEMM-style: A0 prescribed, homogeneous if not specified
            x = basis.zeros()
            for name in dirichlet_names:
                A0 = getattr(self.boundaries[name], "A0", 0.0)
                dofs = basis.get_dofs(name)
                x[dofs.all()] = A0

            A_total, rhs_total = condense(A_total, rhs_total, D=D, x=x, expand = False)

        # Mixed / periodic etc.
        for name, bc in self.boundaries.items():
            fmt = getattr(bc, "boundary_format", None)

            if fmt in (2,):  # Mixed (Robin)
                # TODO: FacetBasis + bilinear/linear boundary terms
                raise NotImplementedError("Mixed magnetic BC (boundary_format=2) not implemented yet.")

            if fmt in (4, 5):  # periodic / anti-periodic
                # TODO: DOF identification
                raise NotImplementedError("Periodic / antiperiodic BC not implemented yet.")

            if fmt in (6, 7):
                raise NotImplementedError("Airgap periodic BC not implemented yet.")



        plt.spy(A_total, markersize=1)
        plt.title('Sparsity Pattern of Stiffness Matrix')
        plt.show()
        plt.savefig('sparsity_pattern.png', dpi=300, bbox_inches='tight')
        plt.close()  # Close the figure to free memory
        self.A_total = A_total
        self.M_total = M_total
        self.rhs_total = rhs_total
        return

    def assemble_static_parts(self):
        """
        Assemble all material-independent or linear material-dependent parts once.
        """

        self.K_linear = None
        self.M_total = None
        self.rhs_total = None

        for mat_name, mat in self.materials.items():

            basis = Basis(self.skmesh, self.elemtype, elements=mat_name)

            sigma_elem = float(mat.Sigma)
            J_elem = float(mat.J)
            gradV_elem = float(mat.gradV)

            # Mass matrix is linear in sigma
            if self.omega < 1e-15:
                M = 0 * self.stiffness.assemble(
                    basis,
                    nu=np.ones((basis.nelems, 1))
                )
            else:
                M = self.mass.assemble(
                    basis,
                    omega=self.omega,
                    sigma=sigma_elem
                )

            rhs = self.rhs.assemble(
                basis,
                J=J_elem,
                sigma=sigma_elem,
                gradV=gradV_elem
            )

            if mat.model in (NuModel.LINEAR_NON_ORIENTED, NuModel.LINEAR_ORIENTED):
                elems = self.skmesh.subdomains[mat_name]

                # For linear material, B is irrelevant; only shape matters
                dummy_B = np.ones(len(elems))
                nu_elem = mat._nu_func(dummy_B).reshape(-1, 1)

                K = self.stiffness.assemble(basis, nu=nu_elem)
            else:
                K = 0 * self.stiffness.assemble(
                    basis,
                    nu=np.ones((basis.nelems, 1))
                )

            self.K_linear = K if self.K_linear is None else self.K_linear + K
            self.M_total = M if self.M_total is None else self.M_total + M
            self.rhs_total = rhs if self.rhs_total is None else self.rhs_total + rhs

        self.static_assembled = True

    def apply_boundary_conditions(self, K, rhs):
        """
        Apply magnetic boundary conditions.

        Currently implemented:
            boundary_format == 0: Dirichlet / prescribed A
        """

        basis = Basis(self.skmesh, self.elemtype)

        dirichlet_names = [
            name for name, bc in self.boundaries.items()
            if getattr(bc, "boundary_format", None) == 0
        ]

        if dirichlet_names:
            D = basis.get_dofs(dirichlet_names)

            x = basis.zeros()

            for name in dirichlet_names:
                A0 = getattr(self.boundaries[name], "A0", 0.0)
                dofs = basis.get_dofs(name)
                x[dofs.all()] = A0

            K, rhs = condense(K, rhs, D=D, x=x, expand=False)

        for name, bc in self.boundaries.items():
            fmt = getattr(bc, "boundary_format", None)

            if fmt == 2:
                raise NotImplementedError("Mixed magnetic BC is not implemented yet.")

            if fmt in (4, 5):
                raise NotImplementedError("Periodic / antiperiodic BC is not implemented yet.")

            if fmt in (6, 7):
                raise NotImplementedError("Airgap periodic BC is not implemented yet.")

        return K, rhs


    def analyze(self,solver=0,timestep=0,length=0):
        """
        The flag parameter controls whether the fkern window is visible or
        minimized. For a visible window, either specify no value for flag or
        specify 0. For a minimized window, flag should be set to 1.
        """
        if self.domain: # Time domain solution
            if self.linearproblem: # Linear solver can be used
                assert (1)
            else:
                assert (1)
        else: # Frequency domain solution
            if self.linearproblem:
                assert(1)
            else:
                assert(1)


