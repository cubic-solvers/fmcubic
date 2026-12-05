"""Compare fmcubic with the published results of Fernández Molina et al. (2022).

Paper: R. A. Fernández Molina, L. Di G. Sigalotti, O. Rendón, A. J. Mejias,
"A rapidly convergent method for solving third-order polynomials",
AIP Advances 12, 045002 (2022). https://doi.org/10.1063/5.0073851

Run from the repository root (after `pip install -e .` or `pip install fmcubic`):
    python examples/reproduce_paper.py
"""
from fmcubic import PATEL_TEJA_CASES, solve_cubic

# ---------------------------------------------------------------------------
# 1. "Rapidly convergent": the series of Eq. (17) converges geometrically, with
#    successive terms shrinking by about |q^2/(4*Delta)| (Eqs. 21-23).
#    x^3 + 3x + 1 = 0  ->  p = 3, q = 1, Delta = 1.25, q^2/(4*Delta) = 0.2
# ---------------------------------------------------------------------------
EXACT = -0.32218535462608559291  # real root, mpmath at 30 digits
res = solve_cubic(1, 0, 3, 1)
print(f"x^3 + 3x + 1 = 0   branch={res.branch}   q^2/(4*Delta)={res.ratio}")
for n, x in enumerate(res.convergence_trace):
    print(f"  terms={n + 1:2d}  x1={x:.16f}  |error|={abs(x - EXACT):.1e}")

# ---------------------------------------------------------------------------
# 2. Patel-Teja / propylene polynomials, paper Table I (liquid phase).
#    The paper's physical root is x3 = xl(P); each fmcubic root is matched to
#    the closest root reported in the paper.
# ---------------------------------------------------------------------------
TABLE_I = {
    #       4*Delta/q^2               x1                     x2                     x3 = xl(P)
    "Z":   (-4.665761448845171e-15, (0.9999999715138051,    2.716768562318761e-8,  8.765491017508983e-10)),
    "rho": (-7.290346326099470e-3,  (8.248886115354737e-10, 3.036285829525549e-2,  0.9410637546022087)),
    "V":   (-4.665761448845184e-15, (1.212284889271456e9,   3.293497569549508e1,   1.062627261021974)),
}
print("\nPaper Table I vs fmcubic")
print(f"  {'case':4} {'quantity':12} {'paper':>24} {'fmcubic':>24} {'rel. diff':>10}")
for tc in PATEL_TEJA_CASES:
    r = solve_cubic(tc.A, tc.B, tc.C, tc.D)
    ratio_paper, roots_paper = TABLE_I[tc.id]
    ours = [z.re for z in r.roots]
    rows = [("4*Delta/q^2", ratio_paper, 1.0 / r.ratio)]
    for i, xp in enumerate(roots_paper, start=1):
        rows.append((f"x{i}", xp, min(ours, key=lambda v: abs(v - xp))))
    for name, paper, mine in rows:
        rel = abs(mine - paper) / abs(paper)
        print(f"  {tc.id:4} {name:12} {paper:24.16g} {mine:24.16g} {rel:10.1e}")
    print(f"  {'':4} {'branch':12} {r.branch:>24}")
