# Structured alternatives for the `A (x) A` norm zero-divisor bottleneck

Code: `structured_norm_alt_toy.py` · output: `structured_norm_alt_output.txt`
(runtime ~1 s; stdlib only; self-contained; no generic matrix-rank / naive-grid /
query-scaling benchmark).

## 0. Object and exact baseline

Factor base `S` of `B` x-orbits (`B = n^{1/6}` at the cube-root parameters),
`N = B^2 = n^{1/3}`:

```
R2(Y) = prod_{s<=t in S} S3(s,t,Y),  monic deg N,  A = F_p[Y]/(R2),
C = Roots(R2)  (x-coordinates of signed pair sums of S; multiset of size N),
S4(X1,X2,X3,X4) = Res_U(S3(X1,X2,U), S3(X3,X4,U)),  bidegree (4,4),
H_T(Y1,Y2) = prod_{c in C} S4(Y1,Y2,c,T) in A (x) A.
```

`T` is 6-decomposable iff `H_T` has a zero coordinate in `A (x) A`, equivalently
`H_T(a,b)=0` for some `a,b in C`.  Naive dense test: `(4N+1)^2 ~ 16N^2`
coefficients, `N^2 = B^4` grid pairs; cost `Theta(B^4)` per target
(`Theta(n^{2/3})` per target, total `Theta(B^5)=n^{5/6}` for `B` targets with
`O(N)` preprocessing).  Generic 3+3 meet-in-the-middle on `S` (not using R2)
already gives `B^3 = N^{3/2}` per target (below `N^2`) with an `O(B^3)` table,
total `B^4 = n^{2/3}` for `B` targets.

## 1. Exact wedge identity and ternary compression (candidate A)

Let `v(X,Y)=(A,B,C)` be the coefficients of `S3(X,Y,U)` as a quadratic in `U`:

```
A=(X-Y)^2,
B=-2[(X+Y)(XY+a)+2b],
C=(XY-a)^2-4b(X+Y).
```

For `w=(A,B,C)`, `u=(A',B',C')` define the Plucker/wedge coordinates

```
W20 = A C' - C A',   W21 = A B' - B A',   W10 = B C' - C B',
Q(W20,W21,W10) = W20^2 - W21 W10.
```

Then exactly (verified over F_p on 8/8 random points and by expansion):

```
S4(a,b,c,T) = Q( v(a,b) wedge v(c,T) ).
```

Consequences:

* `q(W,u)=Q(W wedge u)` is a homogeneous quadratic form in the 3 coordinates
  of `W` (6 monomials), quadratic in `u`.
* `H_T(a,b) = P_T(v(a,b))` where
  `P_T(W) = prod_{c in C} q(W, v(c,T))` is a **homogeneous ternary form of
  degree 2N** in 3 variables.  Its monomial support is bounded by
  `C(2N+2,2) = 2N^2 + 3N + 1`, asymptotically **8x smaller** than the bivariate
  `(4N+1)^2 = 16N^2 + 8N + 1`.
* Exact build cost: `N` degree-2 ternary factors; balanced product tree with
  bivariate FFT at the top is `O(N^2 log N)` field ops and `O(N^2)` memory;
  schoolbook sequential multiplication is `sum_k 12k^2 ~ 4N^3` field ops.
* Zero test still requires `Theta(N^2)` grid points `(a,b) in C^2` (direct
  evaluation of dense `P_T` at all `N^2` points is `Theta(N^4)` term-ops at toy
  sizes; converting/composing to bivariate `H_T` and using tensor multipoint is
  `Theta(N^2 polylog)`).  **Exponent remains `N^2=B^4`; only a constant 8x
  compression.**

Measured (T101, `S_pool=[85,73,81,94,40]`, `T=x(Q)=28`):

| B | N | distinct | P_terms | max C(2N+2,2) | H_bivar_theo (4N+1)^2 | P/H | P_build (s) |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 2 | 4 | 4 | 45 | 45 | 289 | 0.156 | 0.0001 |
| 3 | 9 | 9 | 189 | 190 | 1369 | 0.138 | 0.0010 |
| 4 | 16 | 14 | 521 | 561 | 4225 | 0.123 | 0.0064 |
| 5 | 25 | 22 | 1261 | 1326 | 10201 | 0.124 | 0.0182 |

`P_terms` log-log slope vs B is `3.617` at toy sizes (asymptotic 4 in B = 2 in
N); the actual split-toy bivariate terms were `289,1349,4169,10089` for
`B=2..5`, so the gain is the predicted constant ~6.4–8x.

## 2. Candidate mechanisms and exact cost models

All per-target costs below assume `O(N)=O(B^2)` preprocessing/target-independent
data; total for `B` targets is `max(B^2, B * per_target)`.

| # | Mechanism | Build / query field ops | Per target in B,N | Storage | Verdict |
|--:|:--|:--|:--|:--|:--|
| 1 | Dense bivariate `H_T` + grid test (split toy baseline) | build `O(N^2 log N)` FFT / evaluate `N^2` grid points (worst direct `N^4` term-ops); exact count `(4N+1)^2` coeffs, `N^2` evals | `B^4 = N^2` | `N^2` | baseline; total `B^5=n^{5/6}` |
| 2 | Wedge ternary `P_T` (candidate A) | build `O(N^2 log N)` FFT (schoolbook `4N^3`); grid test `Theta(N^2)` points | `B^4 = N^2` (constant ~8x smaller than #1) | `~2N^2` coeffs | negative exponent; positive 8x compression |
| 3 | Scalar nested norm / product tree (candidate B) | per `a in C`: `N` quartics -> `P_a(b)` degree `4N` via product tree `O(M(N) log N) = O(N log^2 N)`, then resultant/product over `C` `O(N log^2 N)`. All `N` values `a`: `O(N^2 log^2 N)`. Schoolbook toy: `N` quartics per `a` -> `O(N^2)` per `a`, `O(N^3)` per target plus `N` evaluations of degree `4N` at `N` points (`4N^2` per `a`) | `B^4 log^2 N = N^2 log^2 N` (same exponent) | `O(N)` | negative exponent; positive space `N^2 -> N` |
| 4 | Block factorization `R2=prod S3(s_i,s_j,.)` + 2SUM (candidate C) | `<=2N` 2SUM membership queries `U in C (+) C`; with hash of `C` each query `Theta(N)` quadratic root checks -> `Theta(N^2)`; exact worst-case `<= 2N * |C_distinct|` pair checks | `B^4 = N^2` | `O(N)` | negative; exact reduction to 2SUM-Indexing queries |
| 5 | Resultant/subresultant towers over R2 | `Res_{Y3}(R2, S4)` has bidegree `(4N,4N)` = `N^2` coefficients; any PRS over `F_p[Y1,Y2]` has intermediate/output size `>=N^2`; nested scalar norm `N(T)=prod_{triples} S4` costs `O(N^2 polylog)` via product trees | `N^2 = B^4` | `N^2` (or `N` scalar stream) | negative; no sub-`N^2` |
| 6 | Frobenius / `x^p-x` unit test in `A (x) A` | `A` is split over `F_p`, so Frobenius is the identity on `A` and `A (x) A`; `x^p-x` reveals no roots. Unit iff `H_T^{p-1}=1` coordinatewise: `O(log p)` multiplications in `N^2`-dim algebra, each `O(N^2 log N)` via 2-d FFT/reduction -> `O(N^2 log N log p)`; mult-by-`H_T` determinant of `(N^2)x(N^2)` matrix is far worse | `N^2 polylog` | `N^2` | negative |
| 7 | Random sampling / algebraic certificates | reachable target: expected `Theta(1)` zero pairs among `N^2` pairs (unconditional expected triples `4N^3/p ~ O(1)`), so a random pair succeeds with probability `Theta(1/N^2)` -> `Omega(N^2)` samples for constant confidence. Non-reachable: inverse of `H_T` in `A (x) A` has `N^2` coordinates; product-tree representation has `~N^2` coefficients and verification costs `N^2` | `N^2` | `N^2` certificate | negative; randomization gives only log factors |
| 8 | Low-rank slices / matrix multiplication | each factor has slice rank `<=5` (bidegree `(4,4)`), but the entrywise product over `N` factors is dense; no `N x N` matrix-multiplication embedding found; processing blocks still `N` blocks x `Theta(N)` = `N^2` | `>=N^2` | `N^2` | negative |
| 9 | 3SUM-Indexing / kSUM-Indexing specialized to `C=V+V` | target is `T in 3C = 6V` on `|V|=B`; generic 3+3 MITM builds a `B^3` table (or workspace) and has worst-case/full-scan query `B^3=N^{3/2}` per target; random-order early-stop expected query is `~n/B^3`, giving total `B^3+n/B^2` optimized `n^{3/5}` at `b=1/5` (`n^{2/3}` at fixed `b=1/6`/full scan); 3SUM-Indexing at space `N` conjectures query `Omega(N)` for a 2SUM membership query, and each target needs `~2N` such queries; Fiat-Naor/Golovnev et al. improved tradeoffs use space `>>N` or preprocessing `Omega(N^2)` | worst-case/full-scan `B^3=N^{3/2}` per target, early-stop expected `~n/B^3`; total `n^{3/5}` optimized, `n^{2/3}` fixed `b=1/6` | `B^3` table (not `O(N)`) | no `O(N)`-space sub-`N^2` structured candidate; best fixed-`m=6` generic full table remains `n^{6/11}` (still >rho) |

### Candidate B details (scalar nested norm)

For each `a in C`:

```
P_a(b) = prod_{c in C} S4(a,b,c,T) in F_p[b],  deg <= 4N,
f(a)   = prod_{b in C} P_a(b) = Res_b(R2(b), P_a(b)).
```

`f(a)=0` iff there is a witness with first coordinate `a`; `T` reachable iff
some `f(a)=0`. With fast polynomial multiplication/remainder trees:
`O(M(N) log N)=O(N log^2 N)` per `a`, hence `O(N^2 log^2 N)=O(B^4 log^2 N)`
for all `a`, memory `O(N)`.  The toy implementation uses schoolbook poly
multiplication (per target `N` quartics per `a`, product tree plus `N`
evaluations of degree `4N` at `N` points, ~`O(N^3)` scalar ops), and confirms
exactness while measuring `N^2` quartic factors `N_a * N_c` and `N^2` evaluation
points.

### Candidate C details (block / 2SUM reduction)

`R2(Y)=prod_{blocks (s_i,s_j)} S3(s_i,s_j,Y)` with `B(B+1)/2` blocks and total
`N` roots counting multiplicity.  For a root `c` of a block and target `T`,
let `U` range over the `<=2` roots of `S3(c,T,U)=0`.  By symmetry/resultant:

```
S4(a,b,c,T)=0  <=>  S3(U,a,b)=0 for some such U.
```

Thus the test is `<=2N` 2SUM membership queries `U in C (+) C` on `C`.  Each
query is `O(N)` with a hash table of `C` (loop over `b in C`, solve the
quadratic `S3(U,b,.)` and check membership); exact worst-case `2N * N = 2N^2`
quadratic root checks per target (`Theta(B^4)`).  Non-reachable targets must
execute all queries; reachable targets exit early on average only by a constant
factor (expected number of witness blocks among `N/2` blocks is `O(1)`).  In
the toy at `B=3`, non-reachable targets perform exactly `18` U-queries x `9`
pair checks = `162` checks per target.

## 3. Falsifiable toy predictions and results

Predictions checked by `structured_norm_alt_toy.py`:

1. Wedge identity `S4(a,b,c,T)=Q(v(a,b) wedge v(c,T))` holds exactly.
2. `P_T` terms `<= C(2N+2,2) ~ 2N^2`, roughly `8x` fewer than bivariate
   `~16N^2`; measured `45,189,521,1261` for `N=4,9,16,25`.
3. All three mechanisms (ternary grid, scalar nested norm, block 2SUM) agree
   exactly with brute 6-sum reachability `R6` on `T101`, `T211`, `T1009` at
   `B=3` (12 reachable + 12 non-reachable targets; all 24/24 correct).
4. Work scales as `Theta(N^2)=Theta(B^4)` per target for every structured
   candidate; scalar method trades `N^2` space for `N` space at the same
   exponent; block method performs `Theta(N^2)` 2SUM pair checks.

Output highlights (`structured_norm_alt_output.txt`):

* Fixtures `B=3`: `T101 S=[85,73,81] |R6|=35/53` x-orbits; `T211`
  `S=[30,113,28] |R6|=88/113`; `T1009 S=[501,842,565] |R6|=115/506`.
* Reachable-target ternary zero pairs range `1..67` of `81` (toy finite-size
  dense regime); non-reachable all `0/81`; block non-reachable all `18,162`;
  scalar zero-`a` counts match ternary/block predictions.
* All equivalence checks passed: `True (24 targets; 12 reachable)`.

## 4. Lower-bound/verdict summary and precise breakthrough needed

* **No structured algebraic mechanism beats `N^2=B^4` per target.**  Wedge
  compression gives `8x`; scalar/resultant towers preserve the `N^2` exponent
  (and `N^2 log^2 N` with fast poly arithmetic); block factorization lands on
  `Theta(N^2)` via `~2N` 2SUM queries of cost `N`; Frobenius is trivial on split
  `A (x) A`; random sampling needs `Omega(N^2)` samples because zero-pair
  density is `Theta(1/N^2)`.
* **Generic MITM already beats `N^2` per query:** 3+3 on `S` has worst-case
  / full-scan cost `B^3=N^{3/2}` per target (vs `B^4=N^2` for the algebraic
  norm), but requires an `O(B^3)` table or workspace.  With random-order
  early-stop scanning the expected query is `~n/B^3`, giving total
  `B^3+n/B^2` optimized `n^{3/5}` at `b=1/5` (`n^{2/3}` at fixed `b=1/6` /
  full scan for `B` targets)—still far above the `n^{1/3}=B^2` target and
  above rho `n^{1/2}`.  Best fixed-`m=6` full table remains `n^{6/11}`.
* **Conditional lower bound (6SUM):** a single target with factor base size
  `B` is exactly 6SUM on `B` elements (the curve group is cyclic; `S` is an
  arbitrary subset of `B` group points).  Any algorithm with preprocessing
  `P=O(N)=O(B^2)` and per-target `Q=B^c` with `c<3` would solve one 6SUM
  instance in `P+Q=o(B^3)` field ops, refuting the 6SUM conjecture
  (`Omega(B^{3-o(1)})`).  Hence `Omega(B^3)=Omega(N^{3/2})` per target is
  conditionally unavoidable with `O(N)` preprocessing; the worst-case /
  full-scan fixed-`b=1/6` total for `B` targets is `Omega(B^4)=n^{2/3-o(1)}`
  (random-order early-stop gives expected total `n^{3/5}` at `b=1/5`, still
  needing average-case multi-target hardness for a matching lower bound).
  In particular the desired total
  `n^{1/3}=B^2` total (with `B` targets and `O(N)=O(B^2)` preprocessing)
  requires per-target `O(B)=O(N^{1/2})` work; even `O(N)=B^2` per target only
  gives total `B*N=B^3=n^{1/2}` (rho parity), and single-target `O(B^2)`
  6SUM is far beyond the 6SUM conjecture.  The `3SUM-Indexing` (2SUM
  membership on C) `S*T=Omega(N^2)` conjecture is consistent with the
  observed `S=N, T_2sum=Omega(N)` barrier for the `~2N` 2SUM queries; see
  `SUM_INDEXING_TRADEOFFS_TOY.md` for the correct k=3 vs k=4 bookkeeping.
* **Precise breakthrough still needed:** either (i) a genuinely new
  sub-`B^3` single-query 6SUM / structured zero-divisor algorithm exploiting
  EC/algebraic structure beyond the group law (which would refute 6SUM
  conjecture), or (ii) a preprocessing/space-time tradeoff with
  `P+BQ=o(B^4)` and `P+Q>=B^3` — e.g. 6SUM-Indexing with space `B^3` and query
  `o(B^3)` (a linear-space 2SUM-Indexing breakthrough on `3V`) — or a compact
  evaluation certificate for `H_T` of size `o(N^2)`.  None is provided here;
  all tested structured algebraic routes are honestly negative in exponent.
