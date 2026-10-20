"""Stationary Poisson forms with an explicit physical volume/surface metric."""

import numpy as np
from skfem import BilinearForm, LinearForm


@BilinearForm
def dielectric_stiffness(u, v, w):
    return w.metric*np.einsum('i...,ij...,j...->...', v.grad, w.epsilon, u.grad)


@LinearForm
def charge_load(v, w):
    return w.metric*w.density*v


@BilinearForm
def robin_stiffness(u, v, w):
    return w.metric*w.alpha*u*v
