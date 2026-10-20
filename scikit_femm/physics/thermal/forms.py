"""Existing thermal weak forms, extracted without numerical changes."""
import numpy as np
from skfem import BilinearForm, LinearForm
from skfem.helpers import grad, dot


def heat_stiffness_planar(u, v, w):
    return w.depth * w.k * dot(grad(u), grad(v))


def heat_capacity_planar(u, v, w):
    return w.depth * w.rho_cp * u * v


def heat_source_planar(v, w):
    return w.depth * w.q * v


def heat_stiffness_axisym(u, v, w):
    r = w.x[0] + 1e-12
    return 2.0 * np.pi * r * w.k * dot(grad(u), grad(v))


def heat_capacity_axisym(u, v, w):
    r = w.x[0] + 1e-12
    return 2.0 * np.pi * r * w.rho_cp * u * v


def heat_source_axisym(v, w):
    r = w.x[0] + 1e-12
    return 2.0 * np.pi * r * w.q * v


@LinearForm
def heat_flux_rhs(v, w):
    return w.depth * w.qn * v


@BilinearForm
def heat_convection_lhs(u, v, w):
    return w.depth * w.h * u * v


@LinearForm
def heat_convection_rhs(v, w):
    return w.depth * w.h * w.Tinf * v


@LinearForm
def heat_flux_rhs_axisym(v, w):
    r = w.x[0] + 1e-12
    return 2.0 * np.pi * r * w.qn * v


@BilinearForm
def heat_convection_lhs_axisym(u, v, w):
    r = w.x[0] + 1e-12
    return 2.0 * np.pi * r * w.h * u * v


@LinearForm
def heat_convection_rhs_axisym(v, w):
    r = w.x[0] + 1e-12
    return 2.0 * np.pi * r * w.h * w.Tinf * v
