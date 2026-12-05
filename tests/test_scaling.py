"""Zero roots and extreme coefficient scales (cubic)."""
import random

from fmcubic import solve_cubic


def test_zero_constant_keeps_other_roots():
    # x³ + x² - 10x = x (x² + x - 10)
    got = sorted(z.re for z in solve_cubic(1, 1, -10, 0).roots)
    want = [-3.7015621187164243, 0.0, 2.7015621187164243]
    for g, w in zip(got, want):
        assert abs(g - w) < 1e-9


def test_tiny_cubic_is_not_a_triple_root():
    # x³ - 1e-30: one real root 1e-10 and a complex pair.
    r = solve_cubic(1, 0, 0, -1e-30)
    assert any(abs(z.re - 1e-10) < 1e-19 and z.im == 0 for z in r.roots)
    assert sum(1 for z in r.roots if z.im != 0) == 2


def test_random_cubics_any_scale():
    rng = random.Random(5)
    for _ in range(3000):
        s = 10 ** rng.uniform(-12, 12)
        co = [rng.uniform(-1, 1) * s ** i for i in range(4)]
        co[0] = co[0] or 1.0
        if rng.random() < 0.2:
            co[3] = 0.0
        roots = [complex(z.re, z.im) for z in solve_cubic(*co).roots]
        R = max(abs(x) for x in roots) or 1.0
        for x in roots:
            f = ((co[0] * x + co[1]) * x + co[2]) * x + co[3]
            scale = sum(abs(a) * R ** (3 - i) for i, a in enumerate(co))
            assert abs(f) <= 1e-9 * scale


def test_small_roots_next_to_a_huge_one():
    # x³ + 1e6 x² + x − 1e-6; exact roots from mpmath (40 digits).
    exact = [-999999.999999, -1.6180339887517892e-6, 6.180339887497893e-7]
    got = sorted(z.re for z in solve_cubic(1, 1e6, 1, -1e-6).roots)
    for g, w in zip(got, exact):
        assert abs(g - w) <= 1e-12 * abs(w)
