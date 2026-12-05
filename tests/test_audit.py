"""Regression tests for the independent audit of 2026-12-05."""
import itertools
import json
from pathlib import Path

import pytest

from fmcubic import classify_stability, run_patel_teja_validation, solve_cubic, solve_quartic

REF = json.loads((Path(__file__).parent / "data" / "mpmath_reference.json").read_text())


def max_rel_diff(got, ref):
    """Largest per-root relative difference over the best pairing."""
    R = [complex(*r) for r in ref]
    scale = max(abs(z) for z in R)
    best = float("inf")
    for perm in itertools.permutations(range(len(R))):
        worst = 0.0
        for i, r in enumerate(R):
            g = got[perm[i]]
            den = abs(r) if r != 0 else scale
            worst = max(worst, abs(g - r) / den)
        best = min(best, worst)
    return best


def roots(r):
    return [complex(z.re, z.im) for z in r.roots]


def real_roots(r):
    return sorted(z.re for z in r.roots if z.im == 0)


def test_small_root_next_to_huge_ones():
    assert real_roots(solve_cubic(1, 1e10, 1e20, -1e20)) == pytest.approx([0.9999999999], rel=1e-14)
    r = real_roots(solve_cubic(1, 41720492453.14916, 1.1281785904126778e21, -1183280239.7557747))
    assert r == pytest.approx([1.0488412471317517e-12], rel=1e-13)


def test_ordinary_cubic_full_precision():
    assert real_roots(solve_cubic(3, -9, 20, -1)) == pytest.approx([0.05115761291277911], rel=1e-14)


@pytest.mark.parametrize("f", [1e110, 1e-150, 1e-105, 1e300, 1e-300])
def test_huge_or_tiny_coefficients(f):
    assert real_roots(solve_cubic(f, -6 * f, 11 * f, -6 * f)) == pytest.approx([1, 2, 3], abs=1e-13)


def test_close_roots_not_merged_into_triple_root():
    r = real_roots(solve_cubic(1, -3, 3 - 2 ** -40, -(1 - 2 ** -40)))
    assert r == pytest.approx([1 - 2 ** -20, 1, 1 + 2 ** -20], abs=1e-14)


def test_exact_double_root_stays_exact():
    r = real_roots(solve_cubic(3, -5, 1, 1))
    assert r[1:] == [1.0, 1.0]


def test_stability_labels():
    assert classify_stability(1, 0, 0, -8)["level"] == "green"
    assert "|r|≈1" in classify_stability(1, 0, 0.1, 1)["reason"]
    assert solve_cubic(1, 0, 0.1, 1).branch == "buffer-newton"


def test_patel_teja_matches_60_digit_reference():
    rep = run_patel_teja_validation()
    fm = {c.case.id: c.methods[0].picked for c in rep.cases}
    assert fm["rho"] == pytest.approx(0.9410637546022087, rel=1e-14)
    assert fm["V"] == pytest.approx(1.062627002211862, rel=1e-14)
    assert fm["Z"] == pytest.approx(8.765491034121679e-10, rel=1e-12)


def test_tiny_complex_pair_in_quartic():
    small = [z for z in roots(solve_quartic(1, -3, 2, -4e-20, 4e-40)) if abs(z) < 1]
    assert len(small) == 2
    for z in small:
        assert z.real == pytest.approx(1e-20, rel=1e-12)
        assert abs(z.imag) == pytest.approx(1e-20, rel=1e-12)


@pytest.mark.parametrize("case", REF["cubic"], ids=lambda c: c["fam"])
def test_cubic_against_mpmath(case):
    assert max_rel_diff(roots(solve_cubic(*case["co"])), case["ref"]) < 1e-11


@pytest.mark.parametrize("case", REF["quartic"], ids=lambda c: c["fam"])
def test_quartic_against_mpmath(case):
    assert max_rel_diff(roots(solve_quartic(*case["co"])), case["ref"]) < 1e-11


@pytest.mark.parametrize("co", [(1, 0, -1e200, 0), (1, 1e200, 1, 1), (1e300, 1, 1, 1), (1, -1e300, 1, -1)])
def test_coefficients_beyond_1e200_do_not_raise(co):
    r = solve_cubic(*co)
    assert len(r.roots) == 3
    assert all(abs(z.re) < float("inf") and abs(z.im) < float("inf") for z in r.roots)


def test_x3_minus_1e200x():
    assert sorted(z.re for z in solve_cubic(1, 0, -1e200, 0).roots) == pytest.approx([-1e100, 0, 1e100])


@pytest.mark.parametrize("rs", [(1e-150, 1e-50, 1e100), (1e-150, 1e-50, 1e150), (1e-300, 1.0, 1e300)])
def test_roots_hundreds_of_orders_apart(rs):
    a, b, c = rs
    co = (1, -(a + b + c), a * b + a * c + b * c, -a * b * c)
    got = sorted(z.re for z in solve_cubic(*co).roots)
    assert got == pytest.approx(sorted(rs), rel=1e-12)


def test_complex_pair_far_below_a_huge_root():
    r = solve_cubic(1, 1e200, 1, 1).roots
    small = [z for z in r if abs(z.re) < 1]
    assert len(small) == 2 and all(not z.is_real() for z in small)
    assert abs(small[0].im) == pytest.approx(1e-100, rel=1e-12)


def test_quartic_tiny_constant():
    r = solve_quartic(1, 0, 0, 0, -1e-300).roots
    assert sorted(abs(complex(z.re, z.im)) for z in r) == pytest.approx([1e-75] * 4, rel=1e-12)
    assert sum(z.is_real() for z in r) == 2


def test_is_real_is_relative():
    from fmcubic import Complex
    assert not Complex(1e-20, 1e-20).is_real()
    assert Complex(1e10, 1e-3).is_real()
