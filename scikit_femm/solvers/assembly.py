"""Cache unchanged element integrals for a scalar cellwise coefficient.

This is an opt-in assembly optimization, not a different quadrature or weak
form. The supplied form must be linear in the named P0 coefficient. Other
arguments must be scalar constants. Unhandled coefficient shapes use the
original form. New mesh/element objects discard all cached geometry.
"""

import numpy as np


class CellCoefficientForm:
    def __init__(self,form,coefficient):
        self.form,self.coefficient=form,coefficient
        self._mesh,self._element=None,None
        self._cache={}

    def invalidate(self):
        self._mesh,self._element=None,None
        self._cache.clear()

    def assemble(self,basis,**parameters):
        if self.coefficient not in parameters:
            return self.form.assemble(basis,**parameters)
        values=np.asarray(parameters[self.coefficient])
        if values.ndim==0:
            values=np.full(basis.nelems,values.item())
        elif values.shape==(basis.nelems,1):
            values=values[:,0]
        else:
            return self.form.assemble(basis,**parameters)
        other={key:value for key,value in parameters.items() if key!=self.coefficient}
        if any(not np.isscalar(value) for value in other.values()):
            return self.form.assemble(basis,**parameters)
        if self._mesh is not basis.mesh or self._element is not basis.elem:
            self.invalidate()
            self._mesh,self._element=basis.mesh,basis.elem
        # Include actual cell/DOF ordering and quadrature: equal element counts
        # alone never establish an interchangeable assembly template.
        key=(basis.element_dofs.tobytes(),basis.X.tobytes(),basis.W.tobytes(),
             None if basis.tind is None else basis.tind.tobytes(),tuple(sorted(other.items())))
        if key not in self._cache:
            # Public scikit-fem 11 API (called elemental in newer reference source).
            template=self.form.coo_data(basis,**other,**{self.coefficient:np.ones((basis.nelems,1))})
            self._cache[key]=(template,template.tolocal())
        template,local=self._cache[key]
        return template.fromlocal(local*values[:,None,None]).tocsr()
