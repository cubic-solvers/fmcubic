# Changelog

## 0.2.2 (2026-12-05)

Fixes from an independent audit, re-checked on 6,900 cubics and quartics
against mpmath at 60 digits.

### Fixed
- Coefficients spanning ~180 orders of magnitude (e.g. 1e56 next to
  1e-126) raised OverflowError in the residual check; float powers are now
  plain products and the residual is scaled by the root size. A deflation
  candidate whose residual overflowed (NaN) could also be kept over a good
  one, turning small roots into 0 when the roots span ~250 orders. Checked
  on 4,000 random cubics with coefficients ±10^(−150…150): no exceptions
  and every root within 1e-9 of a 500-digit mpmath reference.
- A small root next to much larger ones could lose most of its digits,
  because x₁ = y₁ − B/(3A) cancels (x³ + 1e10 x² + 1e20 x − 1e20 gave
  0.9907 instead of 0.9999999999; one case even changed sign). Every root
  now gets a final Newton polish (Aberth-Ehrlich, all roots at once) on
  the original polynomial, kept only where it lowers |f(x)|. Ordinary
  cubics also gain digits (3x³ − 9x² + 20x − 1 had only 10 correct).
- Coefficients that are all huge or all tiny (1e110, 1e-150) raised
  OverflowError or ZeroDivisionError: the cubic is now divided by A before
  rescaling, and `depress` works on the monic coefficients.
- Roots 1 and 1 ± 2⁻²⁰ were merged into a triple root: `FM_TOL_P` is now
  1e-14 (it acts after normalisation).
- A double root such as (3x+1)(x−1)² came out as 1 ± 8e-9: a round-off
  level discriminant in the deflation is now treated as zero.
- Quartics: a tiny complex pair (1e-20 ± 1e-20 i) came out as a real
  double root (absolute threshold), and some quartics with roots from
  1e-11 to 1e11 lost a root. Same polish and a relative threshold.
- `classify_stability` uses relative tests (x³ − 8 is a closed form, not
  a critical zone).
- Coefficients of 1e200 and beyond (e.g. x³ − 1e200 x) raised
  OverflowError when p, q, Δ were scaled back for display; they now
  saturate to ±inf.
- Roots 100+ orders of magnitude apart (1e-150, 1e-50, 1e100): the small
  ones came out as 0 because the scaled coefficients underflowed. The
  cubic is deflated again from x₁ with the unscaled coefficients.
- `Complex.is_real(tol)` is relative (|im| ≤ tol·|re|), so tiny complex
  pairs such as 1e-75 i are no longer reported as real.

### Changed
- "Mejias" spelled as in the paper (no accent) in the package metadata.
- Tests against a 60-digit mpmath reference (`tests/test_audit.py`).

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
