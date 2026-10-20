"""EQS fields, separated losses, charge continuity and discrete power balance."""

import numpy as np
from skfem import FacetBasis

from .scalar import ScalarFieldEvaluator, volume_weights


class EQSPostprocessor:
    def __init__(self, solution):
        self.solution, self.system = solution, solution.system
        self.evaluator = ScalarFieldEvaluator(self.system.basis, geomtype=self.system.geomtype,
                                               depth=self.system.depth)

    def _fields(self, electric, epsilon, sigma, previous_electric=None):
        displacement = np.einsum('nij,jn...->in...', epsilon, electric)
        conduction = np.einsum('nij,jn...->in...', sigma, electric)
        if self.system.omega is not None:
            displacement_current = 1j*self.system.omega*displacement
        elif previous_electric is not None:
            displacement_current = np.einsum('nij,jn...->in...', epsilon,
                                             (electric-previous_electric)/self.solution.dt)
        else:
            raise ValueError('Transient displacement current requires a previous potential.')
        return dict(E=electric, D=displacement, J_conduction=conduction,
                    J_displacement=displacement_current, J_total=conduction+displacement_current)

    def at_points(self, points, *, cells=None):
        values = self.evaluator.at_points(self.solution.potential, points, cells=cells)
        cells = values['cells']
        previous = None
        if self.solution.previous_potential is not None:
            previous = -self.evaluator.at_points(self.solution.previous_potential, points, cells=cells)['gradient']
        return dict(points=values['points'], cells=cells, V=values['value'], **self._fields(
            -values['gradient'], self.system.permittivity[cells], self.system.conductivity[cells], previous))

    def at_quadrature(self):
        basis, solution = self.system.basis, self.solution
        value = basis.interpolate(solution.potential)
        previous = None if solution.previous_potential is None else -basis.interpolate(solution.previous_potential).grad
        return dict(points=np.asarray(basis.global_coordinates()), V=np.asarray(value),
            weights=volume_weights(basis, self.system.geomtype, self.system.depth),
            **self._fields(-value.grad, self.system.permittivity, self.system.conductivity, previous))

    def boundary_fields(self, boundary):
        basis, mesh = self.system.basis, self.system.basis.mesh
        facets = mesh.normalize_facets(boundary)
        if not len(facets) or np.any(mesh.f2t[1, facets] >= 0):
            raise ValueError('Boundary current requires a true exterior trace.')
        fb = FacetBasis(mesh, basis.elem, facets=facets, mapping=basis.mapping,
                        dofs=basis.dofs, intorder=self.system.intorder)
        value = fb.interpolate(self.solution.potential)
        previous = None if self.solution.previous_potential is None else -fb.interpolate(self.solution.previous_potential).grad
        fields = self._fields(-value.grad, self.system.permittivity[fb.tind], self.system.conductivity[fb.tind], previous)
        return dict(V=np.asarray(value), normal=np.asarray(fb.normals),
                    weights=volume_weights(fb, self.system.geomtype, self.system.depth), **fields)

    def conductor_current(self, name, *, method='reaction'):
        if method == 'reaction':
            if name not in self.solution.conductor_currents:
                raise ValueError('Reaction current needs an unambiguous fixed/floating conductor.')
            return self.solution.conductor_currents[name]
        if method != 'flux':
            raise ValueError('Current method must be reaction or flux.')
        data = self.boundary_fields(name)
        return -np.sum(data['weights']*np.sum(data['normal']*data['J_total'], axis=0)).item()

    def energy(self, *, convention='peak'):
        if self.system.dispersive or np.any(self.system.permittivity.imag != 0):
            raise ValueError('Stored energy of a dispersive/lossy dielectric requires a separate energy law.')
        if convention not in ('peak', 'rms'):
            raise ValueError('Phasor convention must be peak or rms.')
        factor = .5 if self.system.omega is None or convention == 'rms' else .25
        return float(factor*np.real(np.vdot(self.solution.potential, self.system.dielectric_matrix @ self.solution.potential)))

    def losses(self, *, convention='peak'):
        if convention not in ('peak', 'rms'):
            raise ValueError('Phasor convention must be peak or rms.')
        data = self.at_quadrature()
        factor = .5 if self.system.omega is not None and convention == 'peak' else 1.
        ohmic = factor*np.sum(data['weights']*np.real(np.sum(data['E']*np.conj(data['J_conduction']), axis=0)))
        dielectric = 0.
        if self.system.omega is not None:
            # Evaluate epsilon'' directly so a lossless dielectric has exactly
            # zero loss, without cancellation of purely reactive power.
            loss_displacement = np.einsum('nij,jnq->inq', -self.system.permittivity.imag, data['E'])
            dielectric = factor*self.system.omega*np.sum(data['weights']*np.real(
                np.sum(np.conj(data['E'])*loss_displacement, axis=0)))
        return dict(ohmic=float(ohmic), dielectric=float(dielectric), total=float(ohmic+dielectric))

    def power_balance(self, *, convention='peak'):
        solution, system = self.solution, self.system
        v = solution.potential
        if convention not in ('peak', 'rms'):
            raise ValueError('Phasor convention must be peak or rms.')
        if system.omega is not None:
            factor = .5 if convention == 'peak' else 1.
            supplied = factor*np.dot(v, np.conj(system.rhs+solution.native_reactions))
            data = self.at_quadrature()
            field = factor*np.sum(data['weights']*np.sum(data['E']*np.conj(data['J_total']), axis=0))
            boundary = factor*np.conj(np.vdot(v, system.boundary_matrix @ v))
            return dict(supplied=supplied.item(), field=field.item(), boundary=boundary.item(),
                        residual=(supplied-field-boundary).item())
        delta = v-solution.previous_potential
        joule = float(v @ (system.conduction_matrix @ v))
        boundary = float(v @ (system.boundary_matrix @ v))
        change = float((v @ (system.dielectric_matrix @ v)-solution.previous_potential @ (
            system.dielectric_matrix @ solution.previous_potential))/(2*solution.dt))
        algorithmic = float(delta @ (system.dielectric_matrix @ delta)/(2*solution.dt))
        supplied = float(v @ (system.rhs+solution.native_reactions))
        return dict(supplied=supplied, joule=joule, boundary=boundary, energy_rate=change,
                    algorithmic=algorithmic, residual=supplied-joule-boundary-change-algorithmic)

    def charge_continuity(self):
        """Native weak charge balance; constrained entries equal terminal currents."""
        if self.system.omega is not None:
            displacement = 1j*self.system.omega*self.solution.nodal_charge
        else:
            displacement = self.system.dielectric_matrix @ (
                self.solution.potential-self.solution.previous_potential)/self.solution.dt
        return displacement+(self.system.conduction_matrix+self.system.boundary_matrix) @ self.solution.potential-self.system.rhs
