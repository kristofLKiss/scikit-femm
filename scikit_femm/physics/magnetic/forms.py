"""Existing magnetic weak forms, extracted without numerical changes."""
import numpy as np
from skfem import LinearForm
from skfem.helpers import grad, dot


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
