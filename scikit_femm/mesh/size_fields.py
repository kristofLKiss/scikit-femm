"""Compatibility helper for the authoritative material-policy mesh backend."""


def apply_material_mesh_fields(problem, halo_factor=10., halo_min=0., halo_override=None):
    """Use the problem's material-owned policy implementation (model units)."""
    return problem.apply_material_mesh_fields(halo_factor=halo_factor, halo_min=halo_min,
                                              halo_override=halo_override)
