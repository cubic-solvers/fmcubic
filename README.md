# fmcubic

[![PyPI](https://img.shields.io/pypi/v/fmcubic.svg)](https://pypi.org/project/fmcubic/)
[![Python](https://img.shields.io/pypi/pyversions/fmcubic.svg)](https://pypi.org/project/fmcubic/)
[![Paper DOI](https://img.shields.io/badge/DOI-10.1063%2F5.0073851-blue.svg)](https://doi.org/10.1063/5.0073851)

A serious, honest Python implementation of the **Fernández Molina** series
method for cubic equations.

> **Reference:** Fernández Molina, R. A., Sigalotti, L. Di G., Rendón, O.,
> & Mejias, A. J. (2022). *A rapidly convergent method for solving
> third-order polynomials.* AIP Advances **12**(4), 045002.
> https://doi.org/10.1063/5.0073851 (open access, CC BY 4.0)

**Authors of the mathematical method:**
Ramón A. Fernández Molina (first author) · Leonardo Di G. Sigalotti
(corresponding author) · Otto Rendón · Antonio J. Mejias

Reference Python implementation of the method. Explicit about what is
faithful to the paper and what is a practical fallback in IEEE-754 double
precision.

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
print(res.method)        # → "Fernández Molina (trigonometric fallback, Δ<0)"
print(res.branch)        # → "trig-viete"
print(res.iterations)    # → 1
for r in res.roots:
    print(r)             # → 3, 1, 2 (approximately; order is not sorted)
print(res.notes)
```

`solve_cubic` returns a `SolveResult` with:

| field                | meaning                                          |
|----------------------|--------------------------------------------------|
| `roots`              | three `Complex(re, im)` roots                    |
| `method`             | human-readable branch label                      |
| `branch`             | machine tag (`series-A-Eq17`, `trig-viete`, …)   |
| `iterations`         | series terms or Newton iterations                |
| `convergence_trace`  | per-step approximation of x₁                     |
| `p`, `q`, `delta`    | depressed-cubic invariants                       |
| `ratio`              | `q²/(4Δ)` — the series convergence ratio         |
| `notes`              | free-form caveats                                |

## Branch tree

| Tag             | Condition                | Origin in paper        | Status                |
|-----------------|--------------------------|------------------------|-----------------------|
| `triple-root`   | p≈0 ∧ q≈0                | trivial                | **paper-faithful**    |
| `p-axis-Eq57`   | p≈0, q≠0                 | Eq. (57)               | **paper-faithful**    |
| `delta-zero`    | Δ≈0                      | closed form            | **paper-faithful**    |
| `curve-Eq37-58` | p³ + 27q²/2 ≈ 0          | Eq. (37) + (58)        | **paper-faithful**    |
| `series-A-Eq17` | Δ>0, |q²/(4Δ)| < 1       | Eq. (17)               | **paper-faithful**    |
| `series-B-Eq30` | Δ>0, |q²/(4Δ)| > 1       | Eq. (30)               | **paper-faithful**    |
| `buffer-newton` | ||ratio|−1| < 0.05       | —                      | practical fallback     |
| `trig-viete`    | Δ < 0                    | Viète                  | numerical equivalent   |

For **Δ<0** (three real roots) the paper uses the real series of
Eq. (30), which converges whenever |4Δ/q²| < 1 (Sec. III, Fig. 2). All
three Patel-Teja polynomials of Table I are in this region. This package
does *not* apply Eq. (30) there yet: it uses Viète's trigonometric form,
which is mathematically exact but is a substitution, not a faithful
execution. See [Reproducing the paper](#reproducing-the-paper) for what
this means in practice.

## Numerical honesty

The `solve_cubic` docstring spells this out, and the Patel-Teja benchmark
demonstrates it:

* `Δ = q²/4 + p³/27` suffers **catastrophic cancellation** when q²/4 ≈
  −p³/27 (e.g. Patel-Teja case V: ~10⁵¹ + ~10⁵¹ → ~10³⁷). In double
  precision this leaves ~2 significant digits of Δ.
* The series method consumes the *ratio* 4Δ/q², which is far less
  sensitive — but any caller using Δ directly should be aware.
* Some polynomials evaluate to `f(x) == 0.0` exactly in IEEE-754 at a
  point that **does not satisfy Vieta's relations** (spurious zero).
  Use `vieta_residuals(A, B, C, D, roots)` to detect this.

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
| Z    | severe (Δ ≈ 10⁻¹⁸) | FM↔Cardano consensus               |
| ρ    | well conditioned  | FM matches paper to <1e-7 %         |
| V    | extreme (10⁵¹+10⁵¹)| FM↔Cardano consensus + Vieta check |

A consensus pass for Z and V only means that this package and Cardano
agree with each other. It does **not** mean the physical root matches the
paper: for those two cases it currently does not (next section).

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

**2. Patel-Teja / propylene benchmark (Table I).** Output of the script,
comparing each root with the value published in Table I:

```
  case quantity                        paper                  fmcubic  rel. diff
  Z    4*Delta/q^2    -4.665761448845171e-15   -4.742301511832499e-15    1.6e-02
  Z    x1                 0.9999999715138052       0.9999999715188088    5.0e-12
  Z    x2              2.716768562318761e-08    1.402211752266069e-08    4.8e-01
  Z    x3              8.765491017508983e-10    1.402211752266069e-08    1.5e+01
       branch                     delta-zero
  rho  4*Delta/q^2      -0.00729034632609947    -0.007290346326099525    7.5e-15
  rho  x1              8.248886115354737e-10    8.248887684025874e-10    1.9e-07
  rho  x2                0.03036285829525549      0.03036285829525542    2.2e-15
  rho  x3                 0.9410637546022087       0.9410637546022085    2.4e-16
       branch                     trig-viete
  V    4*Delta/q^2    -4.665761448845184e-15   -4.884486077313512e-15    4.7e-02
  V    x1                  1212284889.271456        1212284889.271456    2.0e-16
  V    x2                  32.93497569549508        33.30505698919296    1.1e-02
  V    x3                  1.062627261021974       0.6925455927848816    3.5e-01
       branch                     trig-viete
```

What this shows today:

* **ρ (density):** all three roots match Table I; the physical root
  x3 = 0.9410637546022087 is reproduced to the last digit.
* **Z and V:** the largest root x1 matches, but the physical root x3
  (the one the paper is about) does **not**. The paper obtains it with the
  Eq. (30) series plus Eqs. (51)-(56); this package takes the Viète /
  closed-form path for these inputs. Implementing Eq. (30) for Δ<0 is the
  open item needed to reproduce the paper's headline result.

## Tests

```bash
python -m pip install pytest
python -m pytest -q
```

Covers: triple root, p=0/q≠0, Δ=0, three real roots, complex conjugates,
extreme coefficients, buffer zone, Patel-Teja Z/ρ/V, and Vieta consistency.

## What's faithful and what isn't (one-page summary)

**Faithful to the paper:**
- Depression to `y³ + py + q = 0` and shift recovery.
- All four closed-form special cases (B1-B4) including the special
  curve `p³ + 27q²/2 = 0` (Eqs. 37 + 58).
- Series A (Eq. 17) and Series B (Eq. 30) with **incremental binomial
  recurrence** `c_{i+1} = c_i · (1/3 − i)/(i+1)`.
- Stabilized Eq. (51)-(53) deflation Γ for the other two roots.

**Practical / equivalent:**
- Trigonometric (Viète) form for **Δ<0** — the paper uses the real
  series of Eq. (30) there; we substitute the closed form.
- A small **buffer zone** around |ratio|=1 that switches to
  Newton-Raphson because the series convergence is impractically slow
  there.

**Not yet implemented:**
- The Eq. (30) series for Δ<0 with |4Δ/q²| < 1 (the region of all
  three Patel-Teja cases).
- Extended-precision (≥128-bit) mode required to reproduce Patel-Teja
  cases Z and V exactly.

## How to cite

If you use this package, please cite the original article. GitHub's
"Cite this repository" button reads [`CITATION.cff`](CITATION.cff).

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
