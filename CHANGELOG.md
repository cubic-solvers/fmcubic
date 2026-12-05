# Changelog

## 0.2.1 (2026-12-05)

### Fixed
- Small roots next to a much larger one (e.g. x³ + 1e6 x² + x − 1e-6) lost
  about six digits: the deflated quadratic's coefficient B + A x₁ cancels.
  Deflation now also tries Vieta's relations (x₂x₃ = −D/(A x₁),
  x₂ + x₃ = (C/A − x₂x₃)/x₁) and keeps the candidate with the smallest
  residual; those roots are now exact to double precision.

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

### Fixed
- Cubics with a zero (or nearly zero) root, such as x³ + x² − 10x, lost the
  other two roots: the deflation used c = −D/x₁ even when x₁ ≈ 0. Both forms
  of c are now tried and the one with the smaller residual is kept.
- Very small or very large coefficients (e.g. x³ − 1e-30) were misread as a
  triple root because some thresholds were absolute. `solve_cubic` now
  rescales x by an exact power of two first, so results no longer depend on
  the units; for coefficients of order 1 nothing changes.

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
