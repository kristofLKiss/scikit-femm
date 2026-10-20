"""Existing unstructured Gmsh mesh generation and scikit-fem import."""

from pathlib import Path

import gmsh
from skfem import MeshTri


class UnstructuredMeshMixin:
    def create_gmsh_mesh(self,closeApiAfterDone=0):

        # Collect all faces on each physical group
        keep = set()
        for dim, pg in gmsh.model.getPhysicalGroups(dim=2):
            for ent in gmsh.model.getEntitiesForPhysicalGroup(dim, pg):
                keep.add(ent)
        # Remove all 2D entities without a physical group
        all_faces = gmsh.model.getEntities(dim=2)
        to_remove = []
        for dim, tag in all_faces:
            if tag not in keep:
                to_remove.append((dim, tag))
        if to_remove:
            gmsh.model.occ.remove(to_remove, recursive=True)
            gmsh.model.occ.synchronize()

        # Mesh settings
        gmsh.option.setNumber("Mesh.Algorithm", 6)
        gmsh.option.setNumber("Mesh.Optimize", 1)
        gmsh.option.setNumber("Mesh.OptimizeNetgen", 1)
        gmsh.option.setNumber("Mesh.Smoothing", 20)
        # We do not want to have too much automatic mess
        gmsh.option.setNumber("Mesh.CharacteristicLengthFromPoints", 0)
        gmsh.option.setNumber("Mesh.CharacteristicLengthFromCurvature", 0)
        gmsh.option.setNumber("Mesh.CharacteristicLengthExtendFromBoundary", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFactor", 1.0)
        gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        gmsh.option.setNumber("Mesh.MeshSizeMin", 1e-12)  # SI
        gmsh.option.setNumber("Mesh.MeshSizeMax", 1e+12)
        gmsh.option.setNumber("Mesh.CharacteristicLengthMin", 0.01*self.unit)
        gmsh.option.setNumber("Mesh.CharacteristicLengthMax", 5.0*self.unit)
        # We want to set mesh controlled by settings in the material:
        # NOTE: we could possibly account for material properties (nu) as well to avoid ill-conditioned matrices
        self.apply_material_mesh_fields(halo_factor=self.compute_halo(50))
        gmsh.model.occ.synchronize()
        # gmsh.option.setNumber("Mesh.SaveAll", 1)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        if self.geomtype == 'axi' or self.geomtype == 'planar':
            #need to generate each dimension one by one
            # gmsh.model.mesh.generate(0)
            gmsh.model.mesh.generate(1)
            gmsh.model.mesh.generate(2)
        else: # not yet
            # gmsh.model.generate(1)
            # gmsh.model.mesh.generate(2)
            # gmsh.model.mesh.generate(3)
            raise NotImplementedError("Only axisymmetric and planar geometries are supported now")
        filename = Path(self.mesh_file)
        if filename.suffix.lower() != ".msh":
            filename = filename.with_suffix(".msh")
        gmsh.write(str(filename))
        self.mesh_location = filename
        if closeApiAfterDone:
            gmsh.finalize()
            self.gmsh_initialised = 0

    def create_skfem_mesh(self,verbose=1):
        # m = meshio.read("mesh.msh")
        # print(m.cells_dict.keys())
        # Get raw meshio data
        #data[0] : point data
        #data[1] : cell data
        #data[2] : field data with tag names
        #data[3] : cell data in dictionary format
        # Be done with the gmsh part: --------------------------------------
        self.build_gmsh_boundaries()
        self.build_gmsh_faces()  # This is needed to create taggable faces from the wireframe model.
        self.create_gmsh_mesh(closeApiAfterDone=1)
        # Now we have a gmsh mesh at self.mesh_location, but we need an skmesh...
        if not(verbose):
            self.skmesh = MeshTri.load(self.mesh_location)
        else:
            data = ['point_data', 'cell_data', 'field_data','cell_data_dict']
            self.skmesh = MeshTri.load(self.mesh_location, out=data)
            n_nodes_s=self.skmesh.p.shape[1]
            n_tri_s=self.skmesh.t.shape[1]
            # Access raw tags directly
            elements_tag = data[3]['gmsh:physical']['triangle']
            field_data = data[2]  # Contains tag-to-name mapping
            print("[scikit-fem]")
            print("  nodes:", n_nodes_s)
            print("  tris :", n_tri_s)
            if self.gmsh_initialised:
                gmsh_nodetags, _, _ = gmsh.model.mesh.getNodes();
                n_nodes_gmsh = len(gmsh_nodetags)
                elemTypes, elemTags, elemNodeTags = gmsh.model.mesh.getElements(dim=2)
                n_tri_gmsh = 0
                for etype, etags in zip(elemTypes, elemTags):
                    name, dim, order, numNodes, *_ = gmsh.model.mesh.getElementProperties(etype)
                    if dim == 2 and name.lower().startswith("triangle"):
                        n_tri_gmsh += len(etags)
                print("[gmsh]")
                print("  nodes:", n_nodes_gmsh)
                print("  tris :", n_tri_gmsh)

                # --- comparison ---
                print("[compare]")
                print("  nodes diff:", n_nodes_s - n_nodes_gmsh)
                print("  tris  diff:", n_tri_s - n_tri_gmsh)
        return

    def compute_halo(self,base_factor: float = 10.0,alpha: float = 0.8,min_ratio: float = 1.0,max_factor: float | None = None) -> float:
        """
        Nonlinear halo scaling.

        halo_factor = base_factor * (ratio ** alpha)
        where ratio = max(mesh_size)/min(mesh_size)
        - alpha in (0,1) boosts small/medium ratios without exploding for huge ones.
        """

        mesh_sizes = [
            float(mat.mesh_size)
            for mat in self.materials.values()
            if getattr(mat, "mesh_size", None) not in (None, 0)
        ]
        if len(mesh_sizes) < 2:
            return base_factor

        h_min = min(mesh_sizes)
        h_max = max(mesh_sizes)
        if h_min <= 0:
            raise RuntimeError("Material mesh_size must be > 0")

        ratio = max(h_max / h_min, float(min_ratio))
        halo = base_factor * (ratio ** float(alpha))

        if max_factor is not None:
            halo = min(halo, float(max_factor))

        return halo

    def apply_material_mesh_fields(self,halo_factor: float = 10.0,halo_min: float = 0.0,halo_override: dict | None = None,size_max_model: float | None = None):
        """
        Mesh size fields per material, using Distance + MathEval (linear decay).

        Assumptions:
          - Every 2D face has exactly one material (via blocklabel.onface)
          - Every material has a valid mesh_size in *model units* (same units as geometry coordinates)
          - No "background material" is needed: all faces are material-tagged.

        Result:
          - Inside each material: size -> mat.mesh_size
          - Outside: linearly relaxes toward size_max (default = 10*self.unit) over a halo distance
          - Global background = Min(all material fields)

        Parameters:
          halo_factor: multiplier that sets halo thickness relative to mesh_size (unless overridden)
          halo_min: minimum halo thickness (model units)
          halo_override: dict {material_name: halo_thickness_in_model_units}
          size_max_model: far-field target mesh size in *model units* (default: 10 * unit_in_model_units)
                          NOTE: self.unit is the conversion factor to meters; if you want "10*unit"
                          in *model units*, pass size_max_model explicitly. By default we interpret
                          "10*self.unit" as meters, so we convert properly below.
        """
        gmsh.model.occ.synchronize()

        if halo_override is None:
            halo_override = {}

        # Use ONLY the background field (avoid accidental boundary-driven refinement)
        # --- collect faces per material ---
        faces_by_material: dict[str, set[int]] = {}
        for lbl in self.blocklabels.values():
            if lbl.blockname is None or lbl.onface is None:
                continue
            faces_by_material.setdefault(lbl.blockname, set()).add(int(lbl.onface))

        if not faces_by_material:
            raise RuntimeError("No material-assigned faces found (blocklabel.onface missing).")

        # Determine far-field max size
        # User request: "10*self.unit maximum".
        # Your mesh field values must be in meters (since you multiply mesh_size by self.unit elsewhere).
        # - mat.mesh_size is in model units, so mat.mesh_size*self.unit is meters.
        # - "10*self.unit" is 10 meters *if self.unit=1; but you stated self.unit is meters-per-model-unit.
        #   Interpreting "10*self.unit maximum" literally as meters => size_max_m = 10*self.unit.
        #   If you meant 10*(model unit) -> pass size_max_model=10.0
        if size_max_model is None:
            size_max_m = 10.0 * float(self.unit)
        else:
            size_max_m = float(size_max_model) * float(self.unit)

        all_fields: list[int] = []

        # Robust surface key handling across gmsh versions
        surface_keys = ("SurfacesList", "FacesList")

        def set_surfaces(fid: int, faces: list[int]) -> None:
            last_err = None
            for key in surface_keys:
                try:
                    gmsh.model.mesh.field.setNumbers(fid, key, faces)
                    return
                except Exception as e:
                    last_err = e
            raise RuntimeError(f"Cannot set surface list on field {fid}; last error: {last_err}")

        for matname, faces in faces_by_material.items():
            mat = self.materials.get(matname)
            if mat is None or getattr(mat, "mesh_size", None) is None:
                raise RuntimeError(f"Material '{matname}' has no mesh_size")

            faces = list(map(int, faces))

            # Base size inside this material (meters)
            size_min_m = float(mat.mesh_size) * float(self.unit)

            # Halo thickness (meters): allow override in *model units* like everything else
            halo_th_model = halo_override.get(matname, halo_factor * float(mat.mesh_size))
            halo_th_model = max(float(halo_th_model), float(halo_min))
            halo_th_m = halo_th_model * float(self.unit)

            # 1) Distance to the material region (distance to its boundary)
            f_dist = gmsh.model.mesh.field.add("Distance")
            set_surfaces(f_dist, faces)
            # Optional sampling for robustness on curved boundaries (works for CurvesList/PointsList, ignored otherwise)
            try:
                gmsh.model.mesh.field.setNumber(f_dist, "Sampling", 100)
            except Exception:
                pass

            # 2) Linear decay MathEval:
            #    h(d) = size_min_m + (size_max_m - size_min_m) * clamp(d/halo_th_m, 0, 1)
            # Distance field value is accessible as F{f_dist}
            # Use Min/Max to clamp: Min(1, Max(0, Fdist/halo))
            if halo_th_m <= 0.0:
                # Degenerate: no halo -> constant at size_min
                f_eval = gmsh.model.mesh.field.add("MathEval")
                gmsh.model.mesh.field.setString(f_eval, "F", str(size_min_m))
            else:
                f_eval = gmsh.model.mesh.field.add("MathEval")
                expr = (
                    f"{size_min_m} + ({size_max_m} - {size_min_m})"
                    f"*Min(1, Max(0, F{f_dist}/{halo_th_m}))"
                )
                gmsh.model.mesh.field.setString(f_eval, "F", expr)

            # IMPORTANT: We want this material influence to apply everywhere (so it can refine nearby air),
            # but the Min across all materials will ensure the smallest size wins locally.
            all_fields.append(f_eval)

        # Combine all material influences
        f_final = gmsh.model.mesh.field.add("Min")
        gmsh.model.mesh.field.setNumbers(f_final, "FieldsList", all_fields)
        gmsh.model.mesh.field.setAsBackgroundMesh(f_final)

        return f_final
