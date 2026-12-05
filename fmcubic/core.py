"""
fmcubic.core
============

Fernández Molina cubic equation solver — honest, defensible reference
implementation in IEEE-754 double precision.

Branch order:

    B1.  p≈0 ∧ q≈0          → triple root y = 0                   [closed form]
    B2.  p≈0 ∧ q≠0           → Eq. (57): y³ + q = 0                [closed form]
    B3.  Δ≈0  (p,q ≠ 0)      → y₁ = -(4q)^{1/3}, then deflation    [closed form]
    B4.  p³ + 27q²/2 ≈ 0     → Eq. (37) + (58) special curve       [closed form]
    B6.  ||ratio|−1| < δ      → BUFFER ZONE: series-seeded Newton-Raphson
    B7.  otherwise           → Series A (Eq. 17) or Series B (Eq. 30), for
                                either sign of Δ, via incremental binomial
                                recurrence

After x₁ is known, the other two roots come from Eqs. (48)-(53) with
c = -D/x₁. (B5, a Viète fallback for Δ<0, was removed in 0.1.1: the paper
solves Δ<0 with the same real series.)

Faithful to paper:  B1, B2, B3, B4, B7.
Practical additions: B6, normalisation by A and a power of 2, and a final
Newton polish of all roots on the original polynomial.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from math import cbrt as _math_cbrt, sqrt, acos, cos, pi, isfinite, copysign, frexp, ldexp
from typing import List, Literal, Optional, Tuple

from ._polish import polish_roots

# ---------------------------------------------------------------------------
# Tolerances (mirror the TS demo so behaviour is comparable across stacks).
# ---------------------------------------------------------------------------
FM_TOL_P      = 1e-14   # after normalisation (roots of size ~1), well above round-off
FM_TOL_Q      = 1e-15
FM_TOL_DELTA  = 1e-14   # kept for backwards compatibility (no longer used)
FM_DELTA_REL_EPS = 8 * 2.220446049250313e-16  # |Δ| ≤ this · max(q²/4, |p|³/27) ⇒ Δ≈0
FM_TOL_CURVE  = 1e-12
FM_BUFFER_DELTA = 0.05   # half-width of buffer around |ratio|=1


# ---------------------------------------------------------------------------
# Lightweight complex container — kept separate so callers do not need to
# round-trip through Python's `complex` (which loses the explicit "is real?"
# semantic the paper's branches rely on).
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Complex:
    re: float
    im: float = 0.0

    def is_real(self, tol: float = 1e-8) -> bool:
        """True when |im| ≤ tol·|re| (relative, so 1e-20 ± 1e-20i is complex)."""
        return abs(self.im) <= tol * abs(self.re)

    def __repr__(self) -> str:
        if abs(self.im) <= 1e-12 * abs(self.re):
            return f"{self.re:.12g}"
        sign = "+" if self.im >= 0 else "-"
        return f"{self.re:.12g} {sign} {abs(self.im):.12g}i"


BranchTag = Literal[
    "triple-root",         # B1
    "p-axis-Eq57",         # B2
    "delta-zero",          # B3
    "curve-Eq37-58",       # B4
    "trig-viete",          # B5 (unused since 0.1.1; kept for compatibility)
    "buffer-newton",       # B6
    "series-A-Eq17",       # B7-A
    "series-B-Eq30",       # B7-B
]


@dataclass
class SolveResult:
    """Outcome of solve_cubic.

    Attributes
    ----------
    roots : list[Complex]
        Three roots (real and/or complex-conjugate pair) of the original
        cubic Ax³ + Bx² + Cx + D = 0 — already shifted back from the
        depressed variable.
    method : str
        Human-readable label of the branch actually used.
    branch : BranchTag
        Machine-readable branch identifier for downstream diagnostics.
    iterations : int
        Number of series terms (B7) or Newton iterations (B6). Closed-form
        branches report 0.
    convergence_trace : list[float]
        Per-step approximation of the first real root x₁. Useful for
        plotting convergence.
    p, q, delta : float
        Depressed-cubic invariants (cached for diagnostics).
    ratio : float
        |q² / (4Δ)| — the series convergence ratio. NaN if undefined.
    notes : str
        Free-form annotations: why this branch fired, known precision
        caveats, etc.
    """
    roots: List[Complex]
    method: str
    branch: BranchTag
    iterations: int = 0
    convergence_trace: List[float] = field(default_factory=list)
    p: float = float("nan")
    q: float = float("nan")
    delta: float = float("nan")
    ratio: float = float("nan")
    notes: str = ""


# ---------------------------------------------------------------------------
# Numeric helpers
# ---------------------------------------------------------------------------
def _safe_cbrt(x: float) -> float:
    """Real cube root that preserves sign — math.cbrt is correct on Py>=3.11."""
    return _math_cbrt(x)


def _signed_cbrt(x: float) -> float:
    """Sign-preserving real cube root for arbitrary x (incl. negative)."""
    if x == 0.0:
        return 0.0
    return copysign(_math_cbrt(abs(x)), x)


def depress(A: float, B: float, C: float, D: float) -> Tuple[float, float, float, float]:
    """Depress Ax³+Bx²+Cx+D into y³ + p y + q = 0 via x = y - B/(3A).

    Returns (p, q, delta, shift) where delta = q²/4 + p³/27.

    NOTE on numerics:
        For polynomials whose q²/4 and p³/27 are both huge and nearly equal
        (e.g. Patel-Teja case V), this Δ suffers catastrophic cancellation
        and may carry only ~2 significant digits. The series method itself
        only needs the *ratio* 4Δ/q², which is far less sensitive — but
        any caller using Δ directly should be aware.
    """
    if A == 0.0:
        raise ValueError("A must be non-zero (this is a cubic solver).")
    # From the monic coefficients: same values, but A³ is never formed, so
    # 1e110·x³ … does not overflow.
    b, c, d = B / A, C / A, D / A
    p = c - b * b / 3.0
    q = 2.0 * b * b * b / 27.0 - b * c / 3.0 + d
    delta = (q * q) / 4.0 + (p * p * p) / 27.0
    shift = b / 3.0
    return p, q, delta, shift


# ---------------------------------------------------------------------------
# Trigonometric (Viète) — exact for Δ<0. Not used by solve_cubic since 0.1.1.
# ---------------------------------------------------------------------------
def _solve_trig(A: float, B: float, C: float, D: float) -> List[Complex]:
    p, q, _delta, shift = depress(A, B, C, D)
    # When this is called we already know Δ<0 ⇒ p<0.
    r = sqrt(-(p * p * p) / 27.0)
    arg = max(-1.0, min(1.0, -q / (2.0 * r)))
    phi = acos(arg)
    m = 2.0 * _safe_cbrt(r)
    out: List[Complex] = []
    for k in range(3):
        y = m * cos((phi + 2 * pi * k) / 3.0)
        out.append(Complex(y - shift, 0.0))
    return out


# ---------------------------------------------------------------------------
# Newton-Raphson — used by B6 buffer zone; deflates to a quadratic.
# ---------------------------------------------------------------------------
def _solve_newton(
    A: float, B: float, C: float, D: float,
    tol: float = 1e-12, max_iter: int = 200,
    x0: Optional[float] = None,
) -> Tuple[List[Complex], int, List[float]]:
    f  = lambda x: ((A * x + B) * x + C) * x + D
    fp = lambda x: (3 * A * x + 2 * B) * x + C

    # Seed: caller's estimate (truncated series) or the inflection point.
    x = -B / (3.0 * A) if x0 is None else x0
    trace: List[float] = []
    iterations = 0
    for iterations in range(max_iter):
        fx, fpx = f(x), fp(x)
        trace.append(x)
        if abs(fx) < tol:
            break
        if abs(fpx) < 1e-18:
            x += 1e-6
            continue
        nxt = x - fx / fpx
        if abs(nxt - x) < tol:
            x = nxt
            trace.append(x)
            break
        x = nxt

    # Deflate Ax³+Bx²+Cx+D = (x - x1)(A x² + b1 x + c1)
    b1 = B + A * x
    c1 = C + b1 * x
    disc = b1 * b1 - 4 * A * c1
    roots: List[Complex] = [Complex(x, 0.0)]
    if disc >= 0:
        s = sqrt(disc)
        roots.append(Complex((-b1 + s) / (2 * A), 0.0))
        roots.append(Complex((-b1 - s) / (2 * A), 0.0))
    else:
        s = sqrt(-disc)
        roots.append(Complex(-b1 / (2 * A),  s / (2 * A)))
        roots.append(Complex(-b1 / (2 * A), -s / (2 * A)))
    return roots, iterations + 1, trace


# ---------------------------------------------------------------------------
# Stabilized deflation — paper Eq. (51)-(53), used after the series finds x₁.
# ---------------------------------------------------------------------------
def _quadratic_after(A: float, b: float, c: float, root1: float) -> List[Complex]:
    """[x1, x2, x3] where x2, x3 are the roots of A x² + b x + c (Eqs. 51-53)."""
    R = b * b - 4 * A * c
    # A discriminant at round-off level is a double root: without this, a
    # double root such as (3x+1)(x-1)² comes out as 1 ± 8e-9.
    if abs(R) <= 64 * 2.220446049250313e-16 * max(b * b, abs(4 * A * c)):
        R = 0.0
    out: List[Complex] = [Complex(root1, 0.0)]
    if R == 0.0:
        x23 = -b / (2 * A)
        out.append(Complex(x23, 0.0))
        out.append(Complex(x23, 0.0))
    elif R > 0:
        sgn = 1.0 if b >= 0 else -1.0
        Gamma = -0.5 * (b + sgn * sqrt(R))
        if Gamma != 0.0:
            out.append(Complex(Gamma / A, 0.0))
            out.append(Complex(c / Gamma, 0.0))
        else:
            x23 = -b / (2 * A)
            out.append(Complex(x23, 0.0))
            out.append(Complex(x23, 0.0))
    else:
        s = sqrt(-R)
        out.append(Complex(-b / (2 * A),  s / (2 * A)))
        out.append(Complex(-b / (2 * A), -s / (2 * A)))
    return out


def _rel_residual(A: float, B: float, C: float, D: float, z: Complex) -> float:
    x = complex(z.re, z.im)
    m = abs(x)
    if m > 1.0 and m == m and m != float("inf"):
        # Divide through by m³ so a huge root does not overflow f or the
        # scale (B m² alone can pass 1e308 when the roots span ~250 orders).
        u = x / m
        b, c, d = B / m, C / m / m, D / m / m / m
        f = ((A * u + b) * u + c) * u + d
        scale = abs(A) + abs(b) + abs(c) + abs(d)
    else:
        f = ((A * x + B) * x + C) * x + D
        scale = abs(A) * m * m * m + abs(B) * m * m + abs(C) * m + abs(D)
    res = abs(f) / scale if scale > 0 else abs(f)
    # inf/inf (a candidate root whose cube overflows) must rank last, never
    # as NaN: min() and < treat NaN as "not larger" and would keep it.
    return res if res == res else float("inf")


def _deflate_stable(
    A: float, B: float, C: float, root1: float, D: Optional[float] = None,
) -> List[Complex]:
    """Remaining two roots after x1, via paper Eqs. (48)-(53).

    The quadratic is A x² + b x + c with b = B + A x1 and, as noted below
    Eq. (48), c = A x1² + B x1 + C = -D/x1. The -D/x1 form avoids the
    cancellation in A x1² + B x1 + C that destroys the small physical roots
    of the Patel-Teja Z and V cases, but it breaks down when x1 is a tiny
    approximation of a zero root (D ≈ 0). Both forms are computed and the
    one whose roots leave the smaller cubic residual is kept. A third
    candidate builds the quadratic from Vieta's relations, which keeps the
    small roots accurate when x1 dominates (e.g. x³ + 1e6 x² + x − 1e-6).
    """
    b = B + A * root1
    c_syn = C + B * root1 + A * root1 * root1
    syn = _quadratic_after(A, b, c_syn, root1)
    if D is None or root1 == 0.0:
        return syn
    P = -D / (A * root1)
    div = _quadratic_after(A, b, A * P, root1)
    # Vieta without the cancellation in B + A x1 (x1 much larger than x2, x3):
    # x2 x3 = -D/(A x1),  x2 + x3 = (C/A - x2 x3)/x1.
    vieta = _quadratic_after(A, -A * ((C / A - P) / root1), A * P, root1)
    err = lambda rs: max(_rel_residual(A, B, C, D, z) for z in rs[1:])
    return min((div, vieta, syn), key=err)


def _series_root(
    q: float, delta: float, shift: float, ratio: float,
    tol: float, max_terms: int,
) -> Tuple[float, List[float], int, bool]:
    """Real root y1 of y³ + py + q = 0 from the paper's series.

    Series A (Eq. 17) when |q²/(4Δ)| < 1, Series B (Eq. 30) otherwise.
    Both are real for either sign of Δ. Returns (y1, trace of x1, terms,
    use_A).
    """
    use_A = abs(ratio) < 1.0
    z = (q * q) / (4.0 * delta) if use_A else (4.0 * delta) / (q * q)

    # Sign-stable prefactor: prefactor = -sign(4q) * |4q|^{1/3}
    prefactor = -_signed_cbrt(4.0 * q)

    S = 0.0
    partials: List[float] = []
    terms = 0
    cc = 1.0   # incremental binomial coefficient C(1/3, idx)
    k_idx = 0
    factor = _signed_cbrt(z) if use_A else 1.0
    offset = 1 if use_A else 0   # Eq. 17 sums odd indices, Eq. 30 even
    for kAcc in range(max_terms):
        target = 2 * kAcc + offset
        while k_idx < target:
            cc *= (1.0 / 3.0 - k_idx) / (k_idx + 1)
            k_idx += 1
        term = cc * (z ** kAcc)
        S += term
        partials.append(prefactor * factor * S - shift)
        terms = kAcc + 1
        if abs(term) < tol and kAcc > 2:
            break
    return prefactor * factor * S, partials, terms, use_A


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------
def _ldexp(x: float, k: int) -> float:
    """ldexp that saturates to ±inf instead of raising OverflowError."""
    try:
        return ldexp(x, k)
    except OverflowError:
        return copysign(float("inf"), x)


def _root_scale(b: float, c: float, d: float) -> int:
    """Exponent k such that 2**k is about the size of the roots.

    Uses max(|b|, |c|^(1/2), |d|^(1/3)) of the monic cubic. Substituting
    x = 2**k · y is exact in binary floating point, so the solver works on
    coefficients of order 1 and its fixed thresholds (FM_TOL_P, FM_TOL_Q,
    FM_TOL_CURVE) act relative to the polynomial's own scale.
    """
    S = max(abs(b), sqrt(abs(c)), _math_cbrt(abs(d)))
    if S == 0.0 or not isfinite(S):
        return 0
    return frexp(S)[1]


def solve_cubic(
    A: float, B: float, C: float, D: float,
    tol: float = 1e-12,
    max_terms: int = 200,
) -> SolveResult:
    """Solve Ax³ + Bx² + Cx + D = 0 with the Fernández Molina branch tree.

    The coefficients are first divided by A and rescaled by an exact power
    of two (x = 2**k · y), so tiny or huge coefficients (1e-150, 1e110) are
    handled like ones of order 1; the roots, trace and p, q, Δ are scaled
    back. Every root then gets a final Newton polish on the original
    polynomial (practical addition, not in the paper), which recovers the
    digits lost in x₁ = y₁ − B/(3A) when the roots differ a lot in size.

    Parameters
    ----------
    A, B, C, D : float
        Cubic coefficients (A ≠ 0).
    tol : float, default 1e-12
        Series convergence tolerance (also passed to Newton when B6 fires).
    max_terms : int, default 200
        Hard cap on series terms / Newton iterations.

    Returns
    -------
    SolveResult
    """
    if A == 0.0:
        raise ValueError("A must be non-zero (this is a cubic solver).")
    b0, c0, d0 = B / A, C / A, D / A
    k = _root_scale(b0, c0, d0)
    b, c, d = ldexp(b0, -k), ldexp(c0, -2 * k), ldexp(d0, -3 * k)
    r = _solve_cubic_core(1.0, b, c, d, tol, max_terms)
    raw = [complex(z.re, z.im) for z in r.roots]
    pol, _ = polish_roots((1.0, b, c, d), raw)
    roots = [complex(_ldexp(z.real, k), _ldexp(z.imag, k)) for z in pol]
    # When the roots span ~100 orders of magnitude, the scaled coefficients
    # c/4^k, d/8^k can underflow to 0 and the small roots come out as 0.
    # Where the original monic cubic can be evaluated without overflow,
    # deflate again from x1 with the unscaled coefficients and polish there.
    # (Roots whose cube overflows are left as they are: their residual is
    # inf before and after, so the polish keeps them.)
    if all(isfinite(v) for v in (b0, c0, d0)) and isfinite(roots[0].real):
        alt = [complex(z.re, z.im) for z in _deflate_stable(1.0, b0, c0, roots[0].real, d0)]

        def err(rs):
            vals = [_rel_residual(1.0, b0, c0, d0, Complex(z.real, z.imag)) for z in rs[1:]]
            return max(v if v == v else float("inf") for v in vals)
        if err(alt) < err(roots):
            roots = alt
        roots, _ = polish_roots((1.0, b0, c0, d0), roots)
    if any(complex(z.re, z.im) != w for z, w in zip(r.roots, roots)):
        r.notes += (" Final Newton polish on the original polynomial "
                    "(practical addition, not in the paper).")
    r.roots = [Complex(z.real, z.imag) for z in roots]
    r.convergence_trace = [_ldexp(t, k) for t in r.convergence_trace]
    # p, q, Δ are only reported; beyond the double range they become ±inf.
    r.p, r.q, r.delta = _ldexp(r.p, 2 * k), _ldexp(r.q, 3 * k), _ldexp(r.delta, 6 * k)
    return r


def _solve_cubic_core(
    A: float, B: float, C: float, D: float, tol: float, max_terms: int,
) -> SolveResult:
    p, q, delta, shift = depress(A, B, C, D)
    pAbs, qAbs, dAbs = abs(p), abs(q), abs(delta)
    curve = p * p * p + (27.0 * q * q) / 2.0

    # Common diagnostics for every branch.
    ratio = float("nan")
    if dAbs > 0:
        try:
            ratio = (q * q) / (4.0 * delta)
        except (OverflowError, ZeroDivisionError):
            ratio = float("nan")

    # ------------------------------------------------------------------ B1
    if pAbs < FM_TOL_P and qAbs < FM_TOL_Q:
        r = -shift
        return SolveResult(
            roots=[Complex(r), Complex(r), Complex(r)],
            method="Fernández Molina (closed form: triple root)",
            branch="triple-root",
            p=p, q=q, delta=delta, ratio=ratio,
            convergence_trace=[r],
            notes="p≈0, q≈0 ⇒ y³ = 0 (faithful to paper).",
        )

    # ------------------------------------------------------------------ B2
    if pAbs < FM_TOL_P:
        cq = _signed_cbrt(q)         # real cube root of q
        y1 = -cq
        re = cq / 2.0
        im = (sqrt(3.0) / 2.0) * cq
        return SolveResult(
            roots=[
                Complex(y1 - shift, 0.0),
                Complex(re - shift,  im),
                Complex(re - shift, -im),
            ],
            method="Fernández Molina (closed form: q-axis, Eq. 57)",
            branch="p-axis-Eq57",
            p=p, q=q, delta=delta, ratio=ratio,
            convergence_trace=[y1 - shift],
            notes="p≈0 ⇒ y³ + q = 0 (faithful to paper Eq. 57).",
        )

    # ------------------------------------------------------------------ B3
    # Δ is "zero" when it is below the rounding noise of q²/4 + p³/27.
    delta_scale = max(q * q / 4.0, (pAbs * pAbs * pAbs) / 27.0)
    if dAbs <= FM_DELTA_REL_EPS * delta_scale:
        y1 = -_signed_cbrt(4.0 * q)
        roots = _deflate_stable(A, B, C, y1 - shift, D)
        return SolveResult(
            roots=roots,
            method="Fernández Molina (closed form: Δ≈0)",
            branch="delta-zero",
            p=p, q=q, delta=delta, ratio=ratio,
            convergence_trace=[y1 - shift],
            notes=(
                f"Δ is below the round-off of q²/4 (|4Δ/q²| = {dAbs / max(q * q / 4.0, 5e-324):.1e}), "
                "so Eq. (30) reduces to its first term: y1 = -(4q)^(1/3), then "
                "Eqs. (48)-(53) (faithful to paper)."
            ),
        )

    # ------------------------------------------------------------------ B4
    curve_norm = abs(curve) / max((pAbs * pAbs * pAbs), 13.5 * qAbs * qAbs)
    if curve_norm < FM_TOL_CURVE:
        qOver4 = q / 4.0
        c = _signed_cbrt(qOver4)
        y1 = -c * (1.0 + sqrt(3.0))
        root1 = y1 - shift
        roots = _deflate_stable(A, B, C, root1, D)
        return SolveResult(
            roots=roots,
            method="Fernández Molina (closed form: curve Eq. 37/58)",
            branch="curve-Eq37-58",
            p=p, q=q, delta=delta, ratio=ratio,
            convergence_trace=[root1],
            notes="p³ + 27q²/2 ≈ 0 (faithful to paper Eq. 37 + 58).",
        )

    # ------------------------------------------------------------------ B6
    if isfinite(ratio) and abs(abs(ratio) - 1.0) < FM_BUFFER_DELTA:
        y_seed, _tr, _n, _ = _series_root(q, delta, shift, ratio, tol, 60)
        roots, iters, trace = _solve_newton(
            1.0, B / A, C / A, D / A, tol, max_terms, x0=y_seed - shift)
        return SolveResult(
            roots=roots,
            method="Fernández Molina (BUFFER fallback: Newton, |ratio|≈1)",
            branch="buffer-newton",
            p=p, q=q, delta=delta, ratio=ratio,
            iterations=iters,
            convergence_trace=trace,
            notes=(
                f"Buffer zone |ratio−1|<{FM_BUFFER_DELTA}: series convergence "
                "is too slow; 60-term series used as seed for Newton-Raphson."
            ),
        )

    # ------------------------------------------------------------------ B7
    x1, partials, terms, use_A = _series_root(q, delta, shift, ratio, tol, max_terms)
    polish_note = ""
    if terms >= max_terms:
        # Series did not reach `tol` within max_terms (slow zone near
        # |ratio| = 1): polish the truncated sum with Newton-Raphson.
        nroots, nit, ntrace = _solve_newton(
            1.0, B / A, C / A, D / A, tol, max_terms, x0=x1 - shift)
        x1 = nroots[0].re + shift
        partials += ntrace
        polish_note = f" Series truncated at {max_terms} terms; polished with {nit} Newton step(s)."
    if use_A:
        method_label = "Fernández Molina (Series A, Eq. 17)"
        branch: BranchTag = "series-A-Eq17"
    else:
        method_label = "Fernández Molina (Series B, Eq. 30)"
        branch = "series-B-Eq30"

    root1 = x1 - shift
    roots = _deflate_stable(A, B, C, root1, D)

    return SolveResult(
        roots=roots,
        method=method_label,
        branch=branch,
        iterations=terms,
        convergence_trace=partials,
        p=p, q=q, delta=delta, ratio=ratio,
        notes=(
            f"|q²/(4Δ)| = {abs(ratio):.3e}; Δ {'<' if delta < 0 else '>'} 0; "
            f"{terms} series term(s); other roots from Eqs. (48)-(53)."
            + polish_note
        ),
    )


# ---------------------------------------------------------------------------
# Stability / diagnostics
# ---------------------------------------------------------------------------
Stability = Literal["green", "yellow", "red"]


def classify_stability(A: float, B: float, C: float, D: float) -> dict:
    """Classify expected series convergence quality (mirrors the web demo).

    Uses the same normalisation as ``solve_cubic``, so the tests are relative.
    """
    b0, c0, d0 = B / A, C / A, D / A
    k = _root_scale(b0, c0, d0)
    p, q, delta, _shift = depress(1.0, ldexp(b0, -k), ldexp(c0, -2 * k), ldexp(d0, -3 * k))
    if not all(isfinite(v) for v in (p, q, delta)):
        return {"level": "red", "ratio": float("nan"), "reason": "Non-finite coefficients"}
    if abs(p) < FM_TOL_P:
        return {"level": "green", "ratio": float("nan"),
                "reason": "Triple root: closed form" if abs(q) < FM_TOL_Q
                else "p ≈ 0: closed form (Eq. 57)"}
    delta_scale = max(q * q / 4.0, (abs(p) * abs(p) * abs(p)) / 27.0)
    if abs(delta) <= FM_DELTA_REL_EPS * delta_scale:
        return {"level": "yellow", "ratio": float("inf"),
                "reason": "Δ ≈ 0 relative to q²/4: a double root, or two roots "
                          "very close together compared with the largest one"}
    r = abs((q * q) / (4 * delta))
    if abs(r - 1) < FM_BUFFER_DELTA:
        return {"level": "yellow", "ratio": r,
                "reason": "Near convergence boundary |r|≈1: series seeds Newton"}
    if r < 0.7 or r > 1.5:
        return {"level": "green", "ratio": r, "reason": "Series converges quickly"}
    return {"level": "yellow", "ratio": r, "reason": "Slow convergence zone (more series terms)"}


def vieta_residuals(A: float, B: float, C: float, D: float,
                    roots: List[Complex]) -> dict:
    """Check Vieta consistency: tells whether a returned triplet is a real
    factorization of the input polynomial or a numerical artifact.

    Returns absolute residuals of the three Vieta identities, normalised
    by the corresponding coefficient ratio (so they are dimensionless).
    """
    if len(roots) != 3:
        raise ValueError("Need exactly three roots.")
    # Use Python complex for the arithmetic — preserves im parts.
    c = [complex(r.re, r.im) for r in roots]
    s1 = c[0] + c[1] + c[2]
    s2 = c[0] * c[1] + c[0] * c[2] + c[1] * c[2]
    s3 = c[0] * c[1] * c[2]

    target1 = -B / A
    target2 =  C / A
    target3 = -D / A

    def rel(v: complex, t: float) -> float:
        scale = max(1.0, abs(t))
        return abs(v - t) / scale

    return {
        "sum":     rel(s1, target1),
        "sum_pairs": rel(s2, target2),
        "product": rel(s3, target3),
    }
