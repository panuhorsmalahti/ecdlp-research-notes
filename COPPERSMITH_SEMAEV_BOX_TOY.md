# Multivariate Coppersmith/Howgrave-Graham lattice experiment on the Semaev box

Code: `coppersmith_semaev_box_toy.py` · output: `coppersmith_semaev_box_output.txt`

## What was implemented

A concrete square triangular Howgrave-Graham/Coppersmith lattice for a dense
box polynomial `f(x1,...,xn)` mod `p` with leading componentwise degree
`beta=(d,...,d)` (for Semaev `S3(x1,x2,T)` in bivariate `x1,x2`, `d=2`).

For integer `M >= 1` (power of `f`), let

```
D_j = (M+1)*d_j - 1,
columns = all monomials mu with 0 <= mu_j <= D_j.
For each column monomial mu:
    i(mu) = min_j floor(mu_j / d_j)  in [0,M],
    alpha = mu - i(mu)*beta >= 0,
    row(mu) = p^(M-i(mu)) * x^alpha * f(x)^i(mu).
```

Every row polynomial vanishes modulo `p^M` at any small root (`f(x0)≡0 mod p`).
The leading monomial of `row(mu)` is `x^mu` (assuming the componentwise top
monomial coefficient of `f` is nonzero), so the square basis is triangular
after monomial ordering. Columns are scaled by `X^(sum mu)` where `|x_i|<=X`;
LLL (SymPy `Matrix.lll`) returns short vectors. If a reduced row has scaled
`norm < p^M/sqrt(Ncols)`, its unscaled polynomial vanishes over `Z` at the
root (Howgrave-Graham condition).

## Executed validation: large-prime smooth curve with small S3 root

Toy curve over `F_p`, `p=1,000,000,007`:
`y^2 = x^3 + 192800 x + 999822335` (i.e. `a=192800`, `b=-177672 mod p`),
with points `P=(1,123)`, `Q=(2,456)` (generic y-values, curve smooth).
`T = x(P+Q) = 110886`; `(x1,x2)=(1,2)` is a root of
`S3(x1,x2,T)≡0 (mod p)`. This is a curve-equation/Semaev-box test, **not** a
claimed prime-order DLP instance (group order not checked).

Parameters `X=4`, `M=2`:

- lattice dimension `N=36`; LLL time `~1.07 s`;
- threshold `p^M/sqrt(N) = 1.667e17`;
- minimum reduced norm `2.887e15`;
- **34/36 reduced rows** had norm below threshold; all 34 unscaled
  polynomials vanish at the planted root `(1,2)`;
- shortest polynomial degree 10, 36 terms;
- **root recovery:** resultant of the two shortest polynomials in `x2`
  (degree 50 in `x1`) -> `ground_roots` -> substitute each integer `x1`,
  gcd in `x2`, `ground_roots` -> recovered `(2,1)`, which is the symmetric
  swap of `{1,2}` (S3 is symmetric in `x1,x2`); checked `f(2,1)≡0 mod p` and
  `|coords|<=X`.

This validates the lattice construction, scaling, LLL short-vector condition,
and a concrete root-recovery path on a generic large-prime curve instance.

## Prime-order T1009 finite-`M` test (negative at feasible dimension)

T1009: `p=1009, a=1, b=14, n=1013` (prime-order). Both `x=1` and `x=2` lie
on the curve; take `P=(1,4)`, `Q=(2,348)`, `T=x(P+Q)=280`, root `(1,2)`,
`X=2`. This is a genuine prime-order toy curve.

| M | dimension N | LLL time | threshold p^M/sqrt(N) | min reduced norm | rows below threshold |
|---:|---:|---:|---:|---:|---:|
| 2 | 36 | 0.19 s | 1.697e5 | 7.813e5 | 0 |
| 3 | 64 | 2.19 s | 1.284e8 | 5.980e8 | 0 |

At feasible finite `M`, LLL produced **no vector below the Howgrave-Graham
threshold**; the actual root is not certified by this lattice at these
parameters. Note: the determinant-only condition already holds at `X=2` for
`M=2,3` (determinant-only bounds `p^{1/9}≈2.16` and `p^{1/8}≈2.37`; asymptotic
`p^{1/6}≈3.17>2`), so the failure is caused by the omitted LLL approximation
factor / `sqrt(N)` margin at tiny `N`, not by determinant infeasibility.
Increasing `M` grows dimension as `((M+1)d)^m=(2(M+1))^2` (4× per M here) and
the omitted LLL factor `2^{N/4}` grows much faster than the determinant gain,
so simply taking larger `M` at fixed small `p=1009` need not help. The
asymptotic determinant bound for `m=2` is only `p^{1/6}`, below the
factor-base box `p^{1/3}` needed for the free-oracle `m=2` tradeoff. The
validation on the large-prime smooth curve worked because its `p=1e9` makes
`p^{1/6}≈31.6` much larger than the absolute root 1,2, not because the
exponent matches the decomposition regime.

## Determinant/LLL-bound scaling for Semaev boxes

The triangular diagonal entries are `p^{M-i(mu)} X^{sum mu}`; ignoring the LLL
approximation factor, the determinant condition `det^{1/N} < p^M` gives

```
X^{EX/N} p^{Ep/N} < p^M,   Ep = sum_mu (M-i(mu)),   EX = sum_mu sum(mu).
```

For `n=m` variables, `d=2^{m-1}` (degree per variable of `S_{m+1}`), as
`M -> infinity` the box average gives

```
X < p^{ 2 / (m(m+1) 2^{m-1}) }
```

(equivalently `beta_max = 1/(2^{m-2} m(m+1))`), matching the earlier
Coppersmith proxy and making its multivariate origin explicit.

| m | d=2^(m-1) | vars m | lattice X-exp | needed free-oracle beta=1/(m+1) | gap |
|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 2 | 1/6 = 0.166667 | 1/3 = 0.333333 | 2× |
| 3 | 4 | 3 | 1/24 = 0.041667 | 1/4 = 0.250000 | 6× |
| 4 | 8 | 4 | 1/80 = 0.012500 | 1/5 = 0.200000 | 16× |
| 5 | 16 | 5 | 1/240 = 0.004167 | 1/6 = 0.166667 | 40× |
| 6 | 32 | 6 | 1/672 = 0.001488 | 1/7 = 0.142857 | 96× |

Finite-`M` dimensions and determinant-only bounds (computed exactly by
enumerating box monomials where feasible):

| m | M | dimension N | Ep/N | EX/N | determinant-only X < p^exp |
|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 16 | 0.750 | 3.0 | p^0.08333 |
| 2 | 2 | 36 | 1.444 | 5.0 | p^0.11111 |
| 2 | 3 | 64 | 2.125 | 7.0 | p^0.12500 |
| 3 | 1 | 512 | 0.875 | 10.5 | p^0.01190 |
| 3 | 2 | 1728 | 1.667 | 16.5 | p^0.02020 |
| 3 | 3 | 4096 | 2.438 | 22.5 | p^0.02500 |
| 4 | 1 | 65536 | 0.938 | 30.0 | p^0.00208 |
| 4 | 2 | 331776 | — | — | not enumerated |

For `m=3` (`S4`, the first prime-field relation above m=2), `S4` has the
complete box `5^3=125` monomials including its componentwise top term, so the
square-box construction applies directly; it already needs dimension
`8^3=512` at `M=1` and `12^3=1728` at `M=2`; full SymPy LLL was not run. For
`m=4` (`S5`) the dense-box dimension would be `16^4=65536` at `M=1`. Note
that actual `S5`/`S6`/`S7` supports were earlier assumed not full boxes; CORRECTION: fixed nonzero-T S5 is the full `[0,8]^4` box (6561=9^4 over Z at T=40,55,65,32,6; T=0 5961) and includes `(8,8,8,8)`; S6/S7 remain uncomputed. The `m>=4` rows are dense-box proxies only, not executed lattices.


conservative dense box-degree proxy (individual degree bound `2^{m-1}`), not
an executed triangular lattice for the actual sparse Semaev support. For the
two directly applicable cases `S3`/`S4`, and for the dense-box proxy, the
determinant-only exponent is `p^{1/24}` at `m=3` vs needed `p^{1/4}`;
`p^{1/240}` at `m=5` vs needed `p^{1/6}`; `p^{1/672}` at `m=6` vs `p^{1/7}`
(or fixed `p^{1/6}` for cubic-root factor-base size). This matches the prior
Coppersmith failure proxy; it is a concrete lattice experiment for S3 with a
dense-box scaling analysis, not a new algorithm.

## Accounting and limitations

- Lattice build: `N` columns/rows, each row polynomial sparse-to-dense from
  `f^i`; matrix has `N^2` integer entries (toy N<=64); memory O(N^2).
  LLL cost measured via SymPy on toy matrices; no structured/fast LLL.
- Validation instance is a smooth curve over F_p with planted small root, not
  a prime-order DLP instance; T1009 is prime-order but finite-M failed the
  threshold. S4/S5/S6/S7 lattices are not run (S4 dimension =512 at M=1 and
  1728 at M=2; analytic determinant bounds only).
- No relation collection, linear algebra over F_n, preprocessing reuse, or
  full DLP; this is a local bounded-decomposition box/lattice solver component
  test. The determinant bound ignores the LLL approximation factor, so actual
  finite-M feasibility is stricter (as the T1009 rows show); no cryptographic
  scale estimate is implied.
- Standard Coppersmith/Howgrave-Graham and Jochemsz–May multivariate lattice
  theory; the explicit square box construction and prime-field Semaev test are
  our implementation.

**Verdict:** the multivariate Coppersmith box lattice works on an
easy large-prime S3 validation instance (34 short vectors, recovered root
`{1,2}`), but its determinant bound decays as
`p^{2/(m(m+1)2^{m-1})}` and dimensions explode (`512` at m=3 M=1); it falls
far short of the prime-field bounded-decomposition box needed for `n^{1/3}`.
No sub-`B^3` solver or sub-rho algorithm follows; the practical
non-Bernstein prime-field `O(n^{1/3})` objective remains unmet.
