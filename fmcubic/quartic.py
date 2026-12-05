"""
fmcubic.quartic
===============

Quartic (fourth-degree) solver built on the Fernández Molina cubic method.

The approach follows R. A. Fernández Molina's QuickBASIC program
"PROGRAMAS PARA POLINOMIOS DE 4TO GRADO" (2006): the quartic is split into
two quadratics through an auxiliary (resolvent) cubic. In 2006 the program
found the resolvent's root by a digit-by-digit sign search; here the
resolvent is solved with :func:`fmcubic.solve_cubic`, i.e. with the series
method of the 2022 AIP Advances paper.

Normalise to x⁴ + b x³ + c x² + d x + e = 0 and look for a factorisation

    (x² + p₁ x + q₁)(x² + p₂ x + q₂),

with p₁ + p₂ = b, q₁ + q₂ = c − L, q₁ q₂ = e and L = p₁ p₂. Then

    (p₁ − p₂)² = b² − 4L          (program: Z6)
    (q₁ − q₂)² = (c − L)² − 4e    (program: Z7)

and the remaining condition p₁ q₂ + p₂ q₁ = d turns into the resolvent cubic
used by the program (lines 200-330):

    L³ − 2c L² + (c² + bd − 4e) L + (d² + b²e − bcd) = 0.

For real coefficients this cubic always has a real root with both Z6 ≥ 0
and Z7 ≥ 0, which gives two quadratics with real coefficients.

Practical additions (not in the 2006 program): the pairing of the signs is
chosen by the residual of p₁ q₂ + p₂ q₁ = d (the program compares
b(c − L) ± √(Z6·Z7) with 2d, line 8795); p₂ = L/p₁ and q₂ = e/q₁ avoid
cancellation; and each root gets up to two Newton steps on the original
quartic, kept only if they lower |f(x)|.
"""

from __future__ import annotations

import cmath
from dataclasses import dataclass, field
from math import sqrt, copysign, isfinite
from typing import List, Tuple

from .core import Complex, SolveResult, solve_cubic


@dataclass
class QuarticResult:
    """Outcome of :func:`solve_quartic`.

    Attributes
    ----------
    roots : list[Complex]
        The four roots of A x⁴ + B x³ + C x² + D x + E = 0.
    resolvent : SolveResult
        Result of the resolvent cubic, solved with the Fernández Molina
        method (branch, series terms, convergence trace, ...).
    L : float
        Resolvent root used for the factorisation.
    factors : tuple[tuple[float, float], tuple[float, float]]
        (p₁, q₁), (p₂, q₂) of the monic quadratic factors
        x² + p x + q.
    notes : str
        Free-form diagnostics.
    """
    roots: List[Complex]
    resolvent: SolveResult
    L: float
    factors: Tuple[Tuple[float, float], Tuple[float, float]]
    notes: str = ""


def _quadratic_roots(p: float, q: float) -> List[complex]:
    """Roots of x² + p x + q = 0 without cancellation."""
    disc = p * p - 4.0 * q
    if disc >= 0.0:
        s = sqrt(disc)
        big = -0.5 * (p + copysign(s, p)) if (p != 0.0 or s != 0.0) else 0.0
        if big == 0.0:
            return [0j, 0j]
        return [complex(big), complex(q / big)]
    s = sqrt(-disc)
    return [complex(-p / 2.0, s / 2.0), complex(-p / 2.0, -s / 2.0)]


def _polish(coeffs: Tuple[float, ...], z: complex, steps: int = 2) -> complex:
    """Up to `steps` Newton steps on the quartic, kept only if |f| drops."""
    a, b, c, d, e = coeffs

    def f(x):
        return (((a * x + b) * x + c) * x + d) * x + e

    def fp(x):
        return ((4 * a * x + 3 * b) * x + 2 * c) * x + d

    fz = abs(f(z))
    for _ in range(steps):
        der = fp(z)
        if der == 0 or fz == 0:
            break
        nz = z - f(z) / der
        fn = abs(f(nz))
        if not fn < fz:
            break
        z, fz = nz, fn
    return z


def _split(b: float, c: float, d: float, e: float, L: float):
    """Quadratic factors (p1, q1), (p2, q2) for resolvent root L."""
    z6 = max(b * b - 4.0 * L, 0.0)
    z7 = max((c - L) ** 2 - 4.0 * e, 0.0)
    s, t = sqrt(z6), sqrt(z7)
    best = None
    for sigma in (1.0, -1.0):
        # p's: p1 + p2 = b, p1 p2 = L
        p1 = 0.5 * (b + copysign(s, b) if b != 0.0 else s)
        p2 = L / p1 if p1 != 0.0 else b - p1
        # q's: q1 + q2 = c - L, q1 q2 = e, with sign pairing sigma
        m = c - L
        q1 = 0.5 * (m + sigma * t)
        q2 = 0.5 * (m - sigma * t)
        # stable: recompute the smaller from the product when possible
        if abs(q1) >= abs(q2) and q1 != 0.0:
            q2 = e / q1
        elif q2 != 0.0:
            q1 = e / q2
        err = abs(p1 * q2 + p2 * q1 - d)
        if best is None or err < best[0]:
            best = (err, (p1, q1), (p2, q2))
    return best


def solve_quartic(
    A: float, B: float, C: float, D: float, E: float,
    tol: float = 1e-12,
    max_terms: int = 200,
    polish: bool = True,
) -> QuarticResult:
    """Solve A x⁴ + B x³ + C x² + D x + E = 0.

    The resolvent cubic is solved with :func:`fmcubic.solve_cubic`
    (Fernández Molina series); see the module docstring for the method.

    Parameters
    ----------
    A, B, C, D, E : float
        Real coefficients, A ≠ 0.
    tol, max_terms : passed to ``solve_cubic`` for the resolvent.
    polish : bool, default True
        Apply up to two Newton steps per root on the original quartic.

    Returns
    -------
    QuarticResult
    """
    if A == 0.0:
        raise ValueError("A must be non-zero (this is a quartic solver).")
    b, c, d, e = B / A, C / A, D / A, E / A

    # Resolvent cubic (Fernández Molina, 2006 program, lines 200-330).
    rc = (1.0, -2.0 * c, c * c + b * d - 4.0 * e, d * d + b * b * e - b * c * d)
    res = solve_cubic(*rc, tol=tol, max_terms=max_terms)

    # Real resolvent roots; prefer the one giving real quadratic factors.
    cands = [r.re for r in res.roots if r.is_real(1e-7 * max(1.0, abs(r.re)))]
    if not cands:  # cannot happen for a real cubic; defensive
        cands = [min(res.roots, key=lambda r: abs(r.im)).re]

    best = None
    for L in cands:
        z6 = b * b - 4.0 * L
        z7 = (c - L) ** 2 - 4.0 * e
        # Feasibility relative to each discriminant's own terms (no absolute
        # floor, so tiny coefficients are judged on their own scale).
        neg6 = max(0.0, -z6) / max(b * b, 4 * abs(L)) if z6 < 0 else 0.0
        neg7 = max(0.0, -z7) / max((c - L) ** 2, 4 * abs(e)) if z7 < 0 else 0.0
        _, (p1, q1), (p2, q2) = _split(b, c, d, e, L)
        # Rebuild x⁴+bx³+cx²+dx+e from the factors and compare term by term.
        rebuilt = (
            (p1 + p2, b, abs(p1) + abs(p2)),
            (q1 + q2 + p1 * p2, c, abs(q1) + abs(q2) + abs(p1 * p2)),
            (p1 * q2 + p2 * q1, d, abs(p1 * q2) + abs(p2 * q1)),
            (q1 * q2, e, abs(q1 * q2)),
        )
        err = max(
            abs(got - want) / m if (m := max(abs(want), mag)) > 0 else 0.0
            for got, want, mag in rebuilt
        )
        f1, f2 = (p1, q1), (p2, q2)
        key = (max(neg6, neg7) > 1e-9, err)
        if best is None or key < best[0]:
            best = (key, L, f1, f2)
    _, L, (p1, q1), (p2, q2) = best

    raw = _quadratic_roots(p1, q1) + _quadratic_roots(p2, q2)
    coeffs = (1.0, b, c, d, e)
    out: List[Complex] = []
    for z in raw:
        if polish:
            z = _polish(coeffs, z)
        im = z.imag if abs(z.imag) > 1e-14 * max(1.0, abs(z)) else 0.0
        out.append(Complex(z.real, im))

    notes = (
        f"Resolvent cubic solved by {res.method} ({res.branch}); "
        f"L = {L:.17g}; factors x² + ({p1:.6g})x + ({q1:.6g}) and "
        f"x² + ({p2:.6g})x + ({q2:.6g})."
    )
    return QuarticResult(
        roots=out, resolvent=res, L=L,
        factors=((p1, q1), (p2, q2)), notes=notes,
    )
