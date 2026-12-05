# fmcubic

[![PyPI](https://img.shields.io/pypi/v/fmcubic.svg)](https://pypi.org/project/fmcubic/)
[![Python](https://img.shields.io/pypi/pyversions/fmcubic.svg)](https://pypi.org/project/fmcubic/)
[![Paper DOI](https://img.shields.io/badge/DOI-10.1063%2F5.0073851-blue.svg)](https://doi.org/10.1063/5.0073851)
[![Software DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24854385.svg)](https://doi.org/10.5281/zenodo.24854385)

A serious, honest Python implementation of the **Fernández Molina** series
method for cubic equations, plus a quartic solver built on it.

> **Reference:** Fernández Molina, R. A., Sigalotti, L. Di G., Rendón, O.,
> & Mejias, A. J. (2022). *A rapidly convergent method for solving
> third-order polynomials.* AIP Advances **12**(4), 045002.
> https://doi.org/10.1063/5.0073851 (open access, CC BY 4.0)

**Authors of the mathematical method:**
Ramón A. Fernández Molina (first author, [ORCID 0000-0001-8399-2647](https://orcid.org/0000-0001-8399-2647)) · Leonardo Di G. Sigalotti
(corresponding author) · Otto Rendón · Antonio J. Mejias

Reference Python implementation of the method. Explicit about what is
faithful to the paper and what is a practical fallback in IEEE-754 double
precision.

**Try it in the browser:** https://cubic-clarity-engine.vercel.app
(interactive demo: cubic and quartic solvers, convergence plot and the
Patel-Teja benchmark of Table I).

---

## Install

```bash
pip install fmcubic
```

From a clone of this repository: `pip install -e .`

Requires Python ≥ 3.11 (uses `math.cbrt`).

## Usage

```python
from fmcubic import solve_cubic

res = solve_cubic(1, -6, 11, -6)
print(res.method)        # → "Fernández Molina (Series A, Eq. 17)"
print(res.branch)        # → "series-A-Eq17"
print(res.iterations)    # → 4
for r in res.roots:
    print(r)             # → 2, 3, 1 (order is not sorted)
print(res.notes)
```

`solve_cubic` returns a `SolveResult` with:

| field                | meaning                                          |
|----------------------|--------------------------------------------------|
| `roots`              | three `Complex(re, im)` roots                    |
| `method`             | human-readable branch label                      |
| `branch`             | machine tag (`series-A-Eq17`, `series-B-Eq30`, …) |
| `iterations`         | series terms or Newton iterations                |
| `convergence_trace`  | per-step approximation of x₁                     |
| `p`, `q`, `delta`    | depressed-cubic invariants                       |
| `ratio`              | `q²/(4Δ)` — the series convergence ratio         |
| `notes`              | free-form caveats                                |

## Quartic equations

`solve_quartic` solves A x⁴ + B x³ + C x² + D x + E = 0 by splitting it
into two quadratics through a resolvent cubic. The method follows
Ramón A. Fernández Molina's QuickBASIC program *Programas para polinomios
de 4to grado* (2006). There, the resolvent's root was found by a
digit-by-digit sign search; here it is solved with the Fernández Molina
series (`solve_cubic`).

```python
from fmcubic import solve_quartic

res = solve_quartic(1, -10, 35, -50, 24)   # (x-1)(x-2)(x-3)(x-4)
print(res.roots)               # → [4, 3, 2, 1]
print(res.resolvent.branch)    # → "series-B-Eq30"
print(res.factors)             # → ((-7, 12), (-3, 2)): (x²-7x+12)(x²-3x+2)
```

With b = B/A, c = C/A, d = D/A, e = E/A the resolvent of the 2006
program is

    L³ − 2c L² + (c² + bd − 4e) L + (d² + b²e − bcd) = 0,

where L = p₁p₂ for the factorisation (x² + p₁x + q₁)(x² + p₂x + q₂).
A real root with b² − 4L ≥ 0 and (c − L)² − 4e ≥ 0 gives real quadratic
factors. Practical additions over the 2006 program: the factors are formed
without cancellation (p₂ = L/p₁, q₂ = e/q₁) and each root gets up to two
Newton steps on the original quartic, kept only if they reduce |f(x)|.

`QuarticResult` holds `roots`, `resolvent` (the full `SolveResult` of the
cubic), `L`, `factors` and `notes`. Tested against 3,000 random quartics
(residual < 1e-10 of the polynomial's scale) and 1,000 compared with
`numpy.roots`.

## Branch tree

| Tag             | Condition                | Origin in paper        | Status                |
|-----------------|--------------------------|------------------------|-----------------------|
| `triple-root`   | p≈0 ∧ q≈0                | trivial                | **paper-faithful**    |
| `p-axis-Eq57`   | p≈0, q≠0                 | Eq. (57)               | **paper-faithful**    |
| `delta-zero`    | Δ≈0                      | closed form            | **paper-faithful**    |
| `curve-Eq37-58` | p³ + 27q²/2 ≈ 0          | Eq. (37) + (58)        | **paper-faithful**    |
| `series-A-Eq17` | |q²/(4Δ)| < 1 (any sign of Δ) | Eq. (17)           | **paper-faithful**    |
| `series-B-Eq30` | |4Δ/q²| < 1 (any sign of Δ)  | Eq. (30)           | **paper-faithful**    |
| `buffer-newton` | ||ratio|−1| < 0.05       | —                      | practical fallback     |

Both series are real for either sign of Δ, so three-real-root cubics
(Δ<0) go through Eq. (17) or Eq. (30) exactly as in the paper. The other
two roots come from the quadratic of Eqs. (48)-(53), with its constant
term taken as c = -D/x1 (the identity stated below Eq. 48), which avoids
cancellation. If a series has not reached `tol` after `max_terms` terms
(near |ratio| = 1), the truncated sum is polished with Newton-Raphson and
`notes` says so.

Two practical additions run around the branch tree, and `notes` says when
the second one changed anything:

* the coefficients are divided by A and rescaled by a power of 2, so
  1e110 or 1e-150 coefficients behave like ones of order 1;
* every root gets a final Newton polish (Aberth-Ehrlich, all roots at once)
  on the original polynomial. It recovers the digits lost in
  x₁ = y₁ − B/(3A) when the roots differ a lot in size: without it,
  x³ + 1e10 x² + 1e20 x − 1e20 gave 0.9907 instead of 0.9999999999.

## Numerical honesty

The `solve_cubic` docstring spells this out, and the Patel-Teja benchmark
demonstrates it:

* `Δ = q²/4 + p³/27` suffers **catastrophic cancellation** when q²/4 ≈
  −p³/27 (e.g. Patel-Teja case V: ~10⁵¹ + ~10⁵¹ → ~10³⁷). In double
  precision this leaves ~2 significant digits of Δ.
* The series method consumes the *ratio* 4Δ/q², which is far less
  sensitive — but any caller using Δ directly should be aware.
* For Z and V, 4Δ/q² ≈ -5e-15, so only the first one or two series terms
  matter and the 2-digit Δ does not hurt the result (paper Sec. VI).
* Use `vieta_residuals(A, B, C, D, roots)` to check that a returned
  triplet really factors the input polynomial.

## Patel-Teja benchmark

```python
from fmcubic import run_patel_teja_validation

report = run_patel_teja_validation()
print("OK?" , report.overall_pass)
for cr in report.cases:
    print(cr.case.id, "Δ=", cr.delta, "pass=", cr.pass_overall)
    for m in cr.methods:
        print(" ", m.method, m.picked, "vieta-sum=", m.vieta["sum"])
```

| Case | Conditioning      | Validation criterion               |
|------|-------------------|------------------------------------|
| Case | Conditioning        | FM vs experimental | Cardano (double) |
|------|---------------------|--------------------|------------------|
| Z    | severe (Δ ≈ 10⁻¹⁸)  | 3.7e-7 %           | fails (~1500 %)  |
| ρ    | well conditioned    | 1.7e-7 %           | correct          |
| V    | extreme (10⁵¹+10⁵¹) | 2.5e-5 %           | fails (~35 %)    |

Every case must match the paper's physical root to < 1e-4 %, as in
Table II of the paper.

## Reproducing the paper

[`examples/reproduce_paper.py`](examples/reproduce_paper.py) checks the
paper's two central claims against this implementation:

```bash
pip install -e .   # or: pip install fmcubic
python examples/reproduce_paper.py
```

**1. The series converges rapidly.** For x³ + 3x + 1 = 0 (p = 3, q = 1,
q²/(4Δ) = 0.2) the Eq. (17) series gains almost one correct digit per term,
as the ratio test of Eqs. (21)-(23) predicts:

```
x^3 + 3x + 1 = 0   branch=series-A-Eq17   q^2/(4*Delta)=0.2
  terms= 1  x1=-0.3094392555741852  |error|=1.3e-02
  terms= 2  x1=-0.3208999687435995  |error|=1.3e-03
  terms= 3  x1=-0.3220205718090533  |error|=1.6e-04
  ...
  terms=10  x1=-0.3221853541298217  |error|=5.0e-10
  ...
  terms=15  x1=-0.3221853546259906  |error|=9.5e-14
```

**2. Patel-Teja / propylene benchmark (Table I).** All three cases use
the Eq. (30) series, as in the paper. Output of the script, comparing
each root with the value published in Table I:

```
  case quantity                        paper                  fmcubic  rel. diff
  Z    4*Delta/q^2    -4.665761448845171e-15   -4.268071360649246e-15    8.5e-02
  Z    x1                 0.9999999715138052        0.999999971518809    5.0e-12
  Z    x2              2.716768562318761e-08    2.716768557169842e-08    1.9e-09
  Z    x3              8.765491017508983e-10    8.765491034121679e-10    1.9e-09
       branch                  series-B-Eq30
  rho  4*Delta/q^2      -0.00729034632609947    -0.007290346326099271    2.7e-14
  rho  x1              8.248886115354737e-10     8.24888612280705e-10    9.0e-10
  rho  x2                0.03036285829525549      0.03036285829525548    3.4e-16
  rho  x3                 0.9410637546022087       0.9410637546022091    4.7e-16
       branch                  series-B-Eq30
  V    4*Delta/q^2    -4.665761448845184e-15   -4.884486077313512e-15    4.7e-02
  V    x1                  1212284889.271456        1212284889.271456    2.0e-16
  V    x2                  32.93497569549508        32.93497595430519    7.9e-09
  V    x3                  1.062627261021974        1.062627002211862    2.4e-07
       branch                  series-B-Eq30
```

All roots match Table I. The physical root x3 is within 2e-9 (Z),
5e-16 (ρ) and 2.4e-7 (V) of the published value, and fmcubic agrees with a
60-digit mpmath solve of the same coefficients for all three
(Z = 8.765491034121679e-10, V = 1.062627002211862): the remaining
differences are in the paper's last digits. The 4Δ/q² row differs because
Δ keeps only ~2 digits in double for Z and V; the series result does not
depend on them.

## Tests

```bash
python -m pip install pytest
python -m pytest -q
```

Covers: triple root, p=0/q≠0, Δ=0, three real roots, complex conjugates,
extreme coefficients, buffer zone, Patel-Teja Z/ρ/V against the paper,
Vieta consistency, 2,000 random cubics checked against the polynomial,
the quartic solver (known roots, random quartics, `numpy.roots`), and
cubics and quartics checked root by root against a 60-digit mpmath
reference (`tests/data/mpmath_reference.json`).

## What's faithful and what isn't (one-page summary)

**Faithful to the paper:**
- Depression to `y³ + py + q = 0` and shift recovery.
- All four closed-form special cases (B1-B4) including the special
  curve `p³ + 27q²/2 = 0` (Eqs. 37 + 58).
- Series A (Eq. 17) and Series B (Eq. 30) with **incremental binomial
  recurrence** `c_{i+1} = c_i · (1/3 − i)/(i+1)`.
- Both series used for either sign of Δ, including Δ<0 (Sec. III, VI).
- Stabilized Eq. (51)-(53) deflation Γ for the other two roots, with
  c = -D/x1.

**Practical additions (not in the paper):**
- A small **buffer zone** around |ratio|=1 where a 60-term series is
  polished with Newton-Raphson, because convergence there is too slow.
- The same polish if a series hits `max_terms` without reaching `tol`.

## Releasing (maintainers)

1. Bump `version` in `pyproject.toml`, `fmcubic/__init__.py` and
   `CITATION.cff`, and add a `CHANGELOG.md` entry.
2. Publish a GitHub release whose tag is `v<version>` (e.g. `v0.1.1`).
3. The `publish to PyPI` workflow tests, builds and uploads the package
   through PyPI Trusted Publishing (no API token needed).

## How to cite

If you use this package, please cite the original article. GitHub's
"Cite this repository" button reads [`CITATION.cff`](CITATION.cff).

The software itself is archived on Zenodo:
[10.5281/zenodo.24854385](https://doi.org/10.5281/zenodo.24854385)
(all versions; each release also gets its own DOI, e.g. v0.1.1 is
[10.5281/zenodo.24854386](https://doi.org/10.5281/zenodo.24854386)).

```bibtex
@article{FernandezMolina2022,
  author  = {Fern{\'a}ndez Molina, Ram{\'o}n A. and Sigalotti, Leonardo Di G. and
             Rend{\'o}n, Otto and Mejias, Antonio J.},
  title   = {A rapidly convergent method for solving third-order polynomials},
  journal = {AIP Advances},
  volume  = {12},
  number  = {4},
  pages   = {045002},
  year    = {2022},
  doi     = {10.1063/5.0073851}
}
```

---

Mathematical method © Fernández Molina, Sigalotti, Rendón & Mejias (2022),
published under CC BY 4.0. https://doi.org/10.1063/5.0073851
