# Changelog

## 0.2.0 (2026-12-05)

### Added
- `solve_quartic(A, B, C, D, E)`: fourth-degree solver that splits the
  quartic into two quadratics through a resolvent cubic, following
  R. A. Fernández Molina's 2006 QuickBASIC program. The resolvent is solved
  with the Fernández Molina series (`solve_cubic`). Returns a
  `QuarticResult` with the roots, the resolvent's `SolveResult`, the
  resolvent root and the two quadratic factors.
- Tests for the quartic solver, including 3,000 random quartics checked
  against the polynomial and 1,000 compared with `numpy.roots`.

## 0.1.1 (2026-12-05)

### Fixed
- Cubics with three real roots (Δ<0) are now solved with the paper's real
  series, Eq. (17) or Eq. (30), instead of a Viète fallback. This
  reproduces the Patel-Teja Z, ρ and V results of Table I; before, the
  physical roots of Z and V were wrong (≈1500 % and ≈35 % off).
- The other two roots use Eqs. (48)-(53) with c = -D/x1, avoiding the
  cancellation that destroyed small roots.
- Δ≈0 is detected relative to the size of q²/4 and p³/27 instead of with a
  fixed 1e-14 threshold.
- Buffer-zone Newton is seeded with a 60-term series instead of the
  inflection point, where it could fail to converge; a series that hits
  `max_terms` is polished with Newton.
- Package docstring cited the wrong author initials and title.

### Added
- `CITATION.cff`, BibTeX in the README, PyPI URLs, keywords and classifiers.
- `examples/reproduce_paper.py` comparing every root with Table I.
- Tests: Patel-Teja against the paper and 2,000 random cubics.
