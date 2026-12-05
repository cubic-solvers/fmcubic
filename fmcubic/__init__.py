"""
fmcubic — Fernández Molina cubic equation solver.

Reference:
  Fernández Molina, R. A., Sigalotti, L. Di G., Rendón, O., & Mejías, A. J.
  (2022). "A rapidly convergent method for solving third-order polynomials."
  AIP Advances 12(4), 045002. https://doi.org/10.1063/5.0073851

Public API:
  solve_cubic(A, B, C, D, tol=1e-12, max_terms=200) -> SolveResult
  solve_quartic(A, B, C, D, E) -> QuarticResult   (resolvent cubic solved
      with the FM series; after R. A. Fernández Molina's 2006 program)
"""
from .core import (
    solve_cubic,
    SolveResult,
    Complex,
    depress,
    classify_stability,
    vieta_residuals,
)
from .quartic import solve_quartic, QuarticResult
from .benchmark import (
    PATEL_TEJA_CASES,
    run_patel_teja_validation,
)

__all__ = [
    "solve_cubic",
    "solve_quartic",
    "QuarticResult",
    "SolveResult",
    "Complex",
    "depress",
    "classify_stability",
    "vieta_residuals",
    "PATEL_TEJA_CASES",
    "run_patel_teja_validation",
]

__version__ = "0.2.1"
