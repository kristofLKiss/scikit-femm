"""Public magnetic models, boundaries, forms and problem constructors."""

from .materials import (
    MagneticConstitutiveModel,
    LinearIsotropicModel,
    LinearOrientedModel,
    LosslessBHCurveModel,
    PreisachModel,
    ComplexLinearModel,
    FEMMNonlinearHysteresisBHModel,
    Team36TemperatureMagneticModel,
    MagneticMaterial,
    MU0,
)
from .boundaries import (
    MagneticNeumannModel,
    MagneticDirichletModel,
    MagneticArcSineTangentialHModel,
    ProbeBoundaryModel,
)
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
    magnetic_neumann_rhs,
    magnetic_arc_sine_Ht_rhs,
)
from .problem import MagneticVolumeIntegral, MagneticProblem

__all__ = ['MagneticConstitutiveModel', 'LinearIsotropicModel', 'LinearOrientedModel', 'LosslessBHCurveModel', 'PreisachModel', 'ComplexLinearModel', 'FEMMNonlinearHysteresisBHModel', 'Team36TemperatureMagneticModel', 'MagneticMaterial', 'MagneticNeumannModel', 'MagneticDirichletModel', 'MagneticArcSineTangentialHModel', 'ProbeBoundaryModel', 'magnetic_stiffness_planar', 'magnetic_stiffness_axisym', 'magnetic_stiffness_planar_tensor', 'magnetic_stiffness_axisym_tensor', 'magnetic_mass_frqdomain_planar', 'magnetic_mass_frqdomain_axisym', 'magnetic_mass_tidomain_planar', 'magnetic_mass_tidomain_axisym', 'magnetic_rhs_planar', 'magnetic_rhs_axisym', 'magnetic_sigma_integral_planar', 'magnetic_sigma_integral_axisym', 'magnetic_j_integral_planar', 'magnetic_j_integral_axisym', 'magnetic_sigma_current_integral_planar', 'magnetic_sigma_current_integral_axisym', 'magnetic_j_current_integral_planar', 'magnetic_j_current_integral_axisym', 'magnetic_neumann_rhs', 'magnetic_arc_sine_Ht_rhs', 'MagneticVolumeIntegral', 'MagneticProblem', 'MU0']
