# Complete Edwards-coordinate algebraic representation test

Code: `edwards_chain_toy.py` · output: `edwards_chain_output.txt`

## Setup

Complete Edwards curve `x²+y² = 1 + d x² y²` with `d` a nonsquare (complete
addition law, no exceptional points).  Toy fixtures with prime-order subgroup:

- `p=101, d=27`: full Edwards order 92 = 4·23, subgroup order `n=23`, `m=3`.
- `p=149, d=11`: full order 172 = 4·43, subgroup order `n=43`, `m=3`.

Factor base = points in the prime-order subgroup with y-coordinate in `S`
(`|S|=B`).  On Edwards curves `y(-P)=y(P)`, so y-coordinates mirror Weierstrass
x-orbits; the curve equation `x_i²=(1-y_i²)/(1-d y_i²)` lets `x_i = ±` be
chosen automatically.  Target condition is `Y_m = T_y` (same for `±R`).

Complete Edwards addition (cleared denominators):
```
X'(1 + d x1 x2 y1 y2) - (x1 y2 + y1 x2) = 0
Y'(1 - d x1 x2 y1 y2) - (y1 y2 - x1 x2) = 0
```
System for `m=3`: variables `(x1,y1,x2,y2,x3,y3,X2,Y2)` = **8 variables**;
equations: 3 curve quartics + 3 `L_S(y_i)` + 2 addition equations for state
`(X2,Y2)` + 1 final `Y` equation (**9 equations**, max 4 terms/equation,
total degrees up to 5).  Solved with the same sparse F4-style solver
(`f4_chain_scaling_toy.py`), 20 s limit, and compared with the reachable-y
ground truth from exhaustive enumeration of the `(2B)^m` signed sums.

## Results

| p,d,n | m,B | target | vars/eqs | F4 result | rows | maxcols | basis | time | truth/unit |
|---|---|:--|:--|:--|--:|--:|--:|--:|:--|
| 101,27,23 | 3,2 | reachable y=10 | 8/9 | qdim 20, unit False | 776 | 331 | 108 | 1.264 s | True / ok |
| 101,27,23 | 3,2 | nonreach y=76 | 8/9 | unit True | 562 | 254 | 116 | 0.421 s | False / ok |
| 101,27,23 | 3,3 | reachable y=1 | 8/9 | qdim 6, unit False | 2180 | 695 | 293 | 13.162 s | True / ok |
| 149,11,43 | 3,2 | reachable y=50 | 8/9 | qdim 20, unit False | 776 | 329 | 108 | 0.962 s | True / ok |
| 149,11,43 | 3,2 | nonreach y=26 | 8/9 | unit True | 562 | 254 | 116 | 0.371 s | False / ok |

All reachable/non-reachable unit-ideal results matched exhaustive truth.

## Comparison and verdict

At `m=3` on the same Weierstrass T101 toy (`semaev_direct_vs_chain_toy.py`):

| representation | vars | B=2 time | B=3 time | maxcols B=3 |
|---|--:|--:|--:|--:|
| Weierstrass x-only S3-chain | 4 | 0.013 s | 0.276 s | 101 |
| Weierstrass direct expanded `f4` | 3 | 0.018 s | 0.097 s | 125 |
| **Complete Edwards addition chain** | **8** | **1.264 s** | **13.162 s** | **695** |

- Completeness removes denominator/case-splitting issues, but the Edwards chain
  needs **8 variables and degree-5 polynomial equations** (`x' * x1 x2 y1 y2`
  terms), vs 4 variables/degree-4 chain or 3 variables/direct `f4`.
  F4 matrix sizes explode: at `B=3`, Edwards has 2180 rows / 695 max columns /
  293 basis polys / 13.16 s vs 220 rows / 101 cols / 40 basis / 0.276 s for
  the Weierstrass chain (~48× slower) and 126 rows / 125 cols / 0.097 s for
  direct `f4` (~136× slower).
- Increasing subgroup size `p=101→149` (`n=23→43`) at fixed `m=3,B=2`
  changes F4 time only weakly (1.26→0.96 s); the bottleneck is variable
  count/equation degree from the coordinate representation, not field size.
- Full-cost/accounting: all systems are exact zero-dimensional elimination
  for fixed factor base/target; complete Edwards coordinates introduce more
  variables/intermediates and higher-degree sparse terms, worsening the
  Macaulay/F4 matrix growth.  Random-encoding controls are not applicable to
  the coordinate algebraic system (no x/y map in a random group); generic
  baselines remain rho `n^{1/2}` and MITM `n^{2/3}`.  No sub-`B³`
  single-target decomposition or exponent improvement; theta-coordinate /
  projective incidence representations were not implemented and no claim is
  made beyond the tested complete-Edwards one.

**Verdict:** negative for complete Edwards representation; the algebraic
elimination bottleneck persists and worsens (more variables/terms).
