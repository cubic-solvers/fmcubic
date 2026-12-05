"""Final polish of all roots of a real polynomial at once.

Newton's method with the Aberth-Ehrlich correction, which keeps the roots
apart so two of them cannot converge onto the same one. Same algorithm as
``src/lib/polish.ts`` in the web demo.

Why: the series gives x1 = y1 - B/(3A). When the roots have very different
sizes, y1 and B/(3A) nearly cancel and a small root can lose most of its
digits (x³ + 1e10 x² + 1e20 x - 1e20 gave 0.9907 instead of 0.9999999999).
A few Newton steps on the original polynomial recover full precision.

A root whose |f| is already at round-off level is left alone, and a root
keeps its new value only if |f| got smaller, so exact roots and double roots
are never disturbed.
"""
from __future__ import annotations

from math import isfinite
from typing import List, Sequence, Tuple

_EPS = 2.220446049250313e-16


def _eval(co: Sequence[float], z: complex) -> Tuple[complex, complex]:
    f, df = complex(co[0]), 0j
    for a in co[1:]:
        df = df * z + f
        f = f * z + a
    return f, df


def _roundoff_scale(co: Sequence[float], z: complex) -> float:
    m, acc = abs(z), 0.0
    for a in co:
        acc = acc * m + abs(a)
    return acc


def residual_abs(co: Sequence[float], z: complex) -> float:
    return abs(_eval(co, z)[0])


def polish_roots(co: Sequence[float], roots: Sequence[complex],
                 max_iter: int = 30) -> Tuple[List[complex], int]:
    """Return (polished roots, iterations). ``co`` is highest degree first."""
    z = list(roots)
    steps = 0
    for it in range(max_iter):
        moved = 0.0
        nxt: List[complex] = []
        for i, zi in enumerate(z):
            f, df = _eval(co, zi)
            if abs(f) <= 4 * _EPS * _roundoff_scale(co, zi) or df == 0:
                nxt.append(zi)
                continue
            N = f / df
            S = 0j
            for j, zj in enumerate(z):
                if j != i and zi != zj:   # repeated root: no repulsion
                    S += 1.0 / (zi - zj)
            den = 1 - N * S
            w = N if den == 0 else N / den
            if not (isfinite(w.real) and isfinite(w.imag)):
                nxt.append(zi)
                continue
            nz = complex(zi.real - w.real, 0.0) if zi.imag == 0 else zi - w
            moved = max(moved, abs(nz - zi) / max(abs(nz), 5e-324))
            nxt.append(nz)
        z = nxt
        steps = it + 1
        if moved <= 4 * _EPS:
            break
    out = [zp if residual_abs(co, zp) < residual_abs(co, r) else r
           for r, zp in zip(roots, z)]
    return out, steps
