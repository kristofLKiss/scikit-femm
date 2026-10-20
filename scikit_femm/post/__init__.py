"""Field evaluation and magnetic/electrostatic integral postprocessing."""

from .magnetic import *
from .electrostatic import ElectrostaticPostprocessor, CapacitanceMatrixResult, capacitance_matrix
from .eqs import EQSPostprocessor
