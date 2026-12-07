"""Stable named Gmsh physical groups for boundaries and materials."""

import gmsh
from ..core.general import Boundary


class PhysicalTagMixin:
    def remap_boundaries_after_fragment(self, outDimTagsMap, objectDimTags, toolDimTags, *, debug=True):
        if not self.gmsh_initialised:
            raise RuntimeError("Gmsh is not initialized!")

        gmsh.model.occ.synchronize()

        # teljes curve remap az osszes regi bemeneti dimtag alapjan
        all_inputs = list(objectDimTags) + list(toolDimTags)
        if len(outDimTagsMap) < len(all_inputs):
            raise RuntimeError(
                f"outDimTagsMap too short: len={len(outDimTagsMap)}, need at least {len(all_inputs)}"
            )

        curve_map = {}
        for (old_dim, old_tag), new_list in zip(all_inputs, outDimTagsMap[:len(all_inputs)]):
            if int(old_dim) != 1:
                continue
            curve_map[int(old_tag)] = [int(t) for (d, t) in new_list if int(d) == 1]

        for bname, bobj in self.boundaries.items():
            old_edges = list(getattr(bobj, "boundary_edges", []) or [])
            if not old_edges:
                continue

            new_edges = []
            missing = []

            for old in old_edges:
                mapped = curve_map.get(int(old))
                if mapped is None:
                    # ha nem szerepel a mapben, lehet hogy az el nem valtozott curve megmaradt
                    # ezt explicit ellenorizzuk
                    try:
                        ent = gmsh.model.getEntities(1)
                        existing_1d = {tag for dim, tag in ent if dim == 1}
                    except:
                        existing_1d = set()

                    if int(old) in existing_1d:
                        new_edges.append(int(old))
                    else:
                        missing.append(int(old))
                else:
                    new_edges.extend(mapped)

            # dedup
            seen = set()
            new_edges = [e for e in new_edges if not (e in seen or seen.add(e))]

            old_pg = getattr(bobj, "physical_tag", None)

            if old_pg is not None:
                try:
                    gmsh.model.removePhysicalGroups([(1, old_pg)])
                except:
                    pass

            bobj.boundary_edges = new_edges

            if new_edges:
                pg = gmsh.model.addPhysicalGroup(1, new_edges, tag=old_pg if old_pg is not None else -1)
                gmsh.model.setPhysicalName(1, pg, bname)
                bobj.physical_tag = pg
            else:
                bobj.physical_tag = None

            if debug:
                print(f"[remap] boundary '{bname}': old={old_edges} -> new={new_edges}, missing={missing}")

    def get_physical_tag_by_name(self,dim, name):
        groups = gmsh.model.getPhysicalGroups(dim)
        for d, tag in groups:
            if d == dim:
                if gmsh.model.getPhysicalName(d, tag) == name:
                    return tag
        return None

    def modify_gmsh_boundary(self, boundary: Boundary):
        """
        :param boundary:
        """
        if self.gmsh_initialised:
            gmsh.model.occ.synchronize()
            boundary_tag = self.get_physical_tag_by_name(1, boundary.name)
            if boundary_tag is not None:
                gmsh.model.removePhysicalGroups([(1,boundary_tag)])
            boundary_tag = gmsh.model.addPhysicalGroup(dim=1, tags=self.selected1d, tag=boundary_tag, name=boundary.name)

            for entity in self.selected1d:
                if entity in self.lines:
                    self.lines[entity].propname = boundary.name
                    self.lines[entity].proptag = boundary_tag
                elif entity in self.arcs:
                    self.arcs[entity].propname = boundary.name
                    self.arcs[entity].proptag = boundary_tag
                else:
                    raise RuntimeError("Selection is neither an arc nor a segment. This should not happen...")
            return boundary_tag
        else:
            raise RuntimeError("Gmsh is not initialized!")

    def build_gmsh_boundaries(self):
        """
        Add physical groups and name them in gmsh API. Call this after setting all boundary properties.
        I have originally built this in set_arc_segment_prop() and set_segment_prop(), but it failed to set names beyond the first unique occurrence.
        Gmsh does not seem to like setting an already existing physical name to a new boundary.
        """
        if self.gmsh_initialised:
            gmsh.model.occ.synchronize()
            for bdryname in self.boundaries:
                matching_lines = [lin.id for lin in self.lines.values() if lin.propname == bdryname]
                matching_arcs = [arc.id for arc in self.arcs.values() if arc.propname == bdryname]
                boundary_tag = gmsh.model.addPhysicalGroup(dim=1, tags=matching_lines+matching_arcs, tag=-1)
                self.boundaries[bdryname].physical_tag = boundary_tag
                gmsh.model.setPhysicalName(1, boundary_tag, bdryname)
                for seg in matching_lines:
                    self.lines[seg].proptag = boundary_tag
                    self.boundaries[bdryname].boundary_edges.append(seg)
                for arc in matching_arcs:
                    self.arcs[arc].proptag = boundary_tag
                    self.boundaries[bdryname].boundary_edges.append(arc)


            pg = gmsh.model.getPhysicalGroups()
            for dim, tag in pg:
                if dim == 1:
                    name = gmsh.model.getPhysicalName(dim, tag)
                    entities = gmsh.model.getEntitiesForPhysicalGroup(dim, tag)
                    print(f"Boundary tag: {tag}, Name: '{name}', Entities: '{entities}'")

        else:
            raise RuntimeError("Gmsh is not initialized!")

    def set_gmsh_materials(self):
        """
        Add physical groups and name them in gmsh API. Call this after setting all material properties.
        """
        if self.gmsh_initialised:
            gmsh.model.occ.synchronize()
            faces = gmsh.model.getEntities(2)
            for materialname in self.materials: # for each material in the project
                tags_TBA = []
                for label in self.blocklabels.values(): # for each block label
                    # print("label", label.id, label.blockname, label.x, label.y)
                    if label.blockname == materialname: #collect the block labels with this material
                        for dim, tag in faces: # find on which face this block label is
                            inside = gmsh.model.isInside(dim, tag, (label.x, label.y, 0))
                            if inside:
                                # print("  inside surface", tag)
                                self.blocklabels[label.id].onface = tag # assign face to block label
                                tags_TBA.append(tag)

                material_tag = gmsh.model.addPhysicalGroup(2, sorted(set(tags_TBA)), -1)
                gmsh.model.setPhysicalName(2, material_tag, materialname)

            pg = gmsh.model.getPhysicalGroups()
            for dim, tag in pg:
                if dim == 2:
                    name = gmsh.model.getPhysicalName(dim, tag)
                    entities = gmsh.model.getEntitiesForPhysicalGroup(dim, tag)
                    print(f"Material tag: {tag}, Name: '{name}', Entities: '{entities}'")
        else:
            raise RuntimeError("Gmsh is not initialized!")
