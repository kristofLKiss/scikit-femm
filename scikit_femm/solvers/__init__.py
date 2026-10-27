"""Linear, nonlinear, and time-stepping solver orchestration."""

from .solver import Solver
from .linear import LinearSolveResult, solve_linear_system

__all__ = ["Solver", "LinearSolveResult", "solve_linear_system"]
