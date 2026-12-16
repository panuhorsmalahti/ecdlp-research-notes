# Structured norm / 3SUM-Indexing query experiments (m=6 split pair-sum algebra)

Code: `structured_norm_query_toy.py` · output: `structured_norm_query_output.txt`
(companion to `SPLIT_ALGEBRA_NORM_M6_TOY.md`; see also `STRUCTURED_NORM_ALGORITHMS.md`
for the subagent's candidate-algorithm analysis).

## Setup

`A = F_p[Y]/(R2(Y))`, `dim A = N ≈ B^2`; `C = Roots(R2)` are the distinct
x-coordinates of all signed pair sums of the factor-base x-orbits `S`.
For target x-coordinate `T`:

```
H_T(Y1,Y2) = prod_{c in C} S4(Y1,Y2,c,T)  in A (x) A
T is 6-decomposable <=> exists a,b in C with H_T(a,b)=0
                     <=> exists a,b,c in C with S4(a,b,c,T)=0.
```

The exact `S4(a,b,c,T)` evaluation uses the quadratic-resultant formula
`Res_U(S3(a,b,U), S3(c,T,U))` (verified against SymPy; `S3` symmetric in all
three arguments).

## 1. Matrix structure on the C x C grid

`M_T[a,b] = H_T(a,b)` (mod p), for one target; `rank` = F_p rank,
`disp` = rank of the Toeplitz displacement `M[i,j]-M[i-1,j-1]`,
`slice` = rank of a single factor `S4(a,b,c0,T)`.

| fixture | B | C | target | rank / disp / slice | comment |
|---|--:|--:|---|---|---|
| T101 | 2 | 4 | reachable / nonreach | 4 / 3 / 4 | full rank (N=4) |
| T101 | 3 | 9 | reachable | 9 / 8 / 5 | slice rank = 5 (degree 4 in a,b) |
| T101 | 4 | 14 | reachable | 14 / 13 / 5 | full rank |
| T101 | 5 | 20 | reachable (16 reachable targets) | 17 / 18 / 5 | near-full (rank defect from zeros) |
| T211 | 2,3 | 4,9 | reachable | 4/3/4, 9/8/5 | full rank |
| T211 | 4 | 15 | reachable | 15 / 14 / 5 | full rank |
| T1009 | 2,3,4 | 4,9,16 | reachable/random | 4/3/4, 9/8/5, 16/15/5 | full rank |

* Each individual factor `S4(a,b,c,T)` is a bivariate polynomial of degree ≤4
  in each variable, so its evaluation matrix on `C x C` has rank ≤5 (observed
  5 for N≥5). This is the only low-rank structure.
* The product `H_T` has degree ≤4N in each variable, and its grid matrix is
  full (or near-full) rank and has near-full Toeplitz displacement rank.
  Low-rank / Toeplitz-displacement zero-entry shortcuts are therefore ruled
  out on the toy data.

## 2. Exact query algorithms (all verified against brute-force reachability)

Every reachable target returned True and every non-reachable target False
for both the structured gcd query and the generic pair-table hash query
(`ok=True` in all rows; `T101/T211` checked against exhaustive signed 6-sum
reachability; `T1009` cross-checked between the two independent algorithms).

**(a) Naive grid product.** `|C|^2` pairs x `|C|` factors = `|C|^3` S4
evaluations per target. At `B=n^{1/6}`, `|C|~N=B^2`, this is `Θ(N^3)` naive
(with fast bivariate product/FFT it is `\tilde O(N^2)` since `H_T` has
`(4N+1)^2 = Θ(N^2)` coefficients, cf. `SPLIT_ALGEBRA_NORM_M6_TOY.md`).

**(b) Structured per-a product tree + gcd (exact algebra query).**
For each `a in C`:
```
Q_a(c) = prod_{b in C} S4(a,b,c,T)    (poly in c of degree <= 4|C|)
found  <=> gcd(Q_a mod R2, R2) != 1.
```
Measured work (deterministic, independent of target):
`|C|` iterations, each multiplying `|C|` degree-≤4 polynomials (product tree)
and one gcd with R2. Total polynomial-multiplication count `|C|^2`:
`4, 16, 81, 196, 400` factors for `B=2,3,4,5` T101; total gcds `4,9,14,20`.
Wall time is small on toys (`0.001–0.02 s`) but the operation count is
`Θ(N^2)` polynomial work (`Θ(N^2)` or `Θ(N^2 log N)` with fast polynomial
multiplication); there is no sub-`N^2` batching across `a`.

**(c) Generic pair-table 3SUM join (baseline).** Build a hash table of
x-coordinates of all `±Q_a ± Q_b` for `a<=b in C` (`≈N^2/2` entries in the
sparse regime); query `T` scans `c in C` and checks `x(R ± Q_c)` in the
table (`O(N)` group additions + lookups per target). Verified exact. On tiny
groups (`n=107..1013`) the table saturates at 10–96 distinct x-keys, but at
cryptographic scale (`n=N^3`) the table has `Θ(N^2)` entries.
For `B=N^{1/2}` targets: build `Θ(N^2)` + `B*O(N)` queries = `Θ(N^2) =
Θ(B^4)=n^{2/3}`, i.e. the full 4-sum-table generic exponent (worse than rho
`n^{1/2}`); per-query cost is `Θ(N)`.

## 3. Additive-structure control

`C = V+V` is a sumset, so its pair-sum collision count exceeds a random
subset of the same size on several toys (e.g. T1009 B=4: C collisions 331
vs random 50). This excess is explained by trivial regroupings of 4-sums of
`V` (different pairings of the same 4 factor-base summands) and small-group
saturation; the number of distinct pair-sums of `C` is still `Θ(N^2)` in the
sparse regime (`N^2/2` ignoring permutation symmetries; only constant-factor
reduction `~1/3` from pairings). It does not give a sub-`N^2` query or table.

## 4. Verdict and exact gap

* Current exact structured-algebra query: `Θ(N^2)` polynomial ops per target
  (or `Θ(N)` query only after `Θ(N^2)` preprocessing in the generic table).
* Targets to beat rho: per-target `o(N)` after `O(N)` preprocessing gives
  total `B * o(N) = o(B^3) = o(n^{1/2})`; per-target `O(B)=O(N^{1/2})` gives
  total `O(N)=O(n^{1/3})`.
* No low-rank, displacement-rank, product-tree, gcd, or sumset-regrouping
  mechanism tested here reaches per-target `o(N)`; the remaining required
  breakthrough is a genuinely subquadratic structured zero-coordinate test
  (a specialized 3SUM-Indexing data structure for the pair-sum set
  `C = V+V`). The companion subagent note `STRUCTURED_NORM_ALGORITHMS.md`
  analyzes candidate algebraic mechanisms and their exact costs.
