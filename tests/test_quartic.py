"""Tests for fmcubic.solve_quartic (resolvent cubic solved by the FM series)."""
import cmath
import random

import pytest

from fmcubic import solve_quartic


def _as_complex(res):
    return [complex(r.re, r.im) for r in res.roots]


def _residual(co, z):
    a, b, c, d, e = co
    f = (((a * z + b) * z + c) * z + d) * z + e
    scale = abs(a * z ** 4) + abs(b * z ** 3) + abs(c * z * z) + abs(d * z) + abs(e)
    return abs(f) / scale if scale else abs(f)


def _poly_from_roots(rs):
    # monic coefficients of prod (x - r)
    co = [1 + 0j]
    for r in rs:
        co = [x - r * y for x, y in zip(co + [0], [0] + co)]
    return [c.real for c in co]


def _match(ours, ref, tol):
    ref = list(ref)
    for z in ours:
        i = min(range(len(ref)), key=lambda k: abs(ref[k] - z))
        assert abs(ref[i] - z) <= tol * max(1.0, abs(ref[i])), (ours, ref)
        ref.pop(i)


@pytest.mark.parametrize("roots", [
    [1, 2, 3, 4],
    [-2, -1, 1, 2],
    [0.5, 0.5, -3, 7],
    [1j, -1j, 2, -5],
    [1 + 2j, 1 - 2j, -0.5 + 1j, -0.5 - 1j],
    [1e-3, 1, 1e2, -1e3],
])
def test_known_roots(roots):
    co = _poly_from_roots(roots)
    res = solve_quartic(*co)
    _match(_as_complex(res), roots, 1e-7)


def test_classic_cases():
    _match(_as_complex(solve_quartic(1, 0, 0, 0, -1)), [1, -1, 1j, -1j], 1e-12)
    w = cmath.exp(1j * cmath.pi / 4)
    _match(_as_complex(solve_quartic(1, 0, 0, 0, 1)),
           [w, w.conjugate(), -w, -w.conjugate()], 1e-12)
    _match(_as_complex(solve_quartic(1, -4, 6, -4, 1)), [1, 1, 1, 1], 1e-9)


def test_non_monic_leading_coefficient():
    co = [3 * c for c in _poly_from_roots([2, -1, 0.25, 4])]
    _match(_as_complex(solve_quartic(*co)), [2, -1, 0.25, 4], 1e-9)


def test_resolvent_is_fernandez_molina_2006():
    # Resolvent of the 2006 program: L³ − 2c L² + (c² + bd − 4e) L + (d² + b²e − bcd)
    b, c, d, e = -10.0, 35.0, -50.0, 24.0
    res = solve_quartic(1, b, c, d, e)
    L = res.L
    val = L ** 3 - 2 * c * L ** 2 + (c * c + b * d - 4 * e) * L + (d * d + b * b * e - b * c * d)
    assert abs(val) < 1e-8 * max(1.0, abs(L) ** 3)
    assert res.resolvent.branch.startswith(("series", "buffer", "delta", "triple", "p-axis", "curve"))
    (p1, q1), (p2, q2) = res.factors
    assert p1 + p2 == pytest.approx(b)
    assert q1 * q2 == pytest.approx(e)


def test_zero_leading_coefficient_raises():
    with pytest.raises(ValueError):
        solve_quartic(0, 1, 1, 1, 1)


def test_random_quartics_satisfy_polynomial():
    rng = random.Random(2026)
    for _ in range(3000):
        co = [rng.choice([-1, 1]) * 10 ** rng.uniform(-2, 2)] + \
             [rng.uniform(-10, 10) for _ in range(4)]
        res = solve_quartic(*co)
        for z in _as_complex(res):
            assert _residual(co, z) < 1e-10, (co, z)


def test_against_numpy_roots():
    np = pytest.importorskip("numpy")
    rng = random.Random(7)
    for _ in range(1000):
        rs = [rng.uniform(-10, 10) for _ in range(4)]
        co = list(np.poly(rs))
        _match(_as_complex(solve_quartic(*co)), list(np.roots(co)), 1e-6)


def test_tiny_coefficients_are_scale_invariant():
    # x⁴ + 1e-12: all four roots have modulus 1e-3 (not zero).
    for e in (1e-12, 1e-20, 1e20):
        r = solve_quartic(1, 0, 0, 0, e)
        for z in r.roots:
            assert abs(abs(complex(z.re, z.im)) - e ** 0.25) <= 1e-9 * e ** 0.25


def test_random_quartics_any_scale():
    rng = random.Random(11)
    for _ in range(2000):
        s = 10 ** rng.uniform(-12, 12)
        co = [rng.uniform(-1, 1) * s ** i for i in range(5)]
        co[0] = co[0] or 1.0
        roots = [complex(z.re, z.im) for z in solve_quartic(*co).roots]
        R = max(abs(x) for x in roots) or 1.0
        for x in roots:
            f = (((co[0] * x + co[1]) * x + co[2]) * x + co[3]) * x + co[4]
            scale = sum(abs(a) * R ** (4 - i) for i, a in enumerate(co))
            assert abs(f) <= 1e-9 * scale
