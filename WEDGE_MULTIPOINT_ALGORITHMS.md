# Wedge/ternary multipoint, resultant, and modular-composition algorithms

Code: `wedge_multipoint_toy.py` · output: `wedge_multipoint_output.txt`
(runtime ~0.8 s; stdlib only; fast polynomial multiplication by Kronecker
big-int substitution; **no** line-by-line incidence benchmark — that is
`wedge_line_incidence_toy.py`).

Context: `B` factor-base x-orbits, `N = B^2`, `C = Roots(R2)` (multiset size
`N`; `M <= N` distinct roots), target x-coordinate `T`. With
`v(X,Y)=(A,B,C)` the coefficients of `S3(X,Y,U)` as a quadratic in `U`,

```
S4(a,b,c,T) = Q(v(a,b) wedge v(c,T)),     Q(W20,W21,W10)=W20^2-W21 W10,
H_T(a,b) = prod_{c in C} S4(a,b,c,T) = P_T(v(a,b)),
P_T(W) = prod_{c in C} Q(W wedge v(c,T))   (homogeneous ternary, degree 2N).
```

`T` is 6-decomposable iff `P_T(v(a,b))=0` for some `a,b in C`.
Asymptotically `M ~ N = B^2 = n^{1/3}`; `P_T` has at most
`C(2N+2,2)=2N^2+3N+1` coefficients versus `(4N+1)^2 ~ 16N^2` for dense
`H_T`. All costs below use `M_poly(n)` (written `M(n)`) for univariate field
polynomial multiplication: `M(n)=n log n` (FFT) or `n log^2 n`; the explicit
log powers quoted are for `M(n)=n log n`.

## 0. Structural facts proved/verified (no exponent change by themselves)

1. **Symmetry and distinct roots.** `v(a,b)=v(b,a)` and `S4(a,b,c,T)` is
   symmetric in `a,b`; the ordered grid `C x C` has `N^2` pairs and only
   `N(N+1)/2 ~ N^2/2` distinct `v`-points (`M(M+1)/2` for distinct roots).
   This is a constant 2x saving.
2. **Rank-2 factors / line factorization.** Each `q_u(W)=Q(W wedge u)` is a
   quadratic form of rank 2 with radical `span(u)`; over `F_{p^2}` it factors
   as two linear forms in `W`, both vanishing at `W=u`. Hence `P_T` is a
   product of `2N` linear forms over `F_{p^2}` (or `N` rank-2 quadratics over
   `F_p`), giving an `O(N)`-size product circuit despite its `Theta(N^2)`
   dense coefficient count. Pulling a linear form back by `W=v(a,b)` gives a
   bidegree `(2,2)` curve `S3(a,b,U)=0`; its intersection with `C x C` is
   equivalent to the 2SUM membership query `U in C (+) C`. This is the exact
   factorization giving the `2N`-query 2SUM-Indexing reduction; the
   line-incidence implementation itself is out of scope here.
3. **The special zeros on the surface.** `v(a,b)` lies on a rational surface
   parametrised by the elementary symmetric functions `s1=a+b, s2=ab`
   (one weighted algebraic relation among `A,B,C`), so composing with
   `v` reduces 3 variables to 2 (`H_T`). Also `P_T(v(c,T))=0` for all `c in C`
   (since `Q(v(c,T) wedge v(c,T))=0`), but these known zeros lie on
   `C x {T}`, not on the query grid `C x C`. Neither fact lowers the
   `Theta(N^2)` coefficient count of the restriction to the grid.
4. **Pair-sum root formulation (new exact candidate).** Let
   `R_T(U)=prod_{c in C} S3(c,T,U)` (degree `<=2M`; roots are the
   `2M` signed sums `C (+) T`) and
   `R_C(U)=prod_{(a,b) in C x C} S3(a,b,U)` (degree `<=2M^2`; roots are
   `C (+) C` with multiplicities). Then

   ```
   T 6-decomposable  <=>  gcd(R_T(U), R_C(U) mod R_T(U)) != 1.
   ```

   `R_C mod R_T` can be computed without building the `M x M` grid, in `O(M)`
   memory, by streaming over `a in C`:
   `P_a(U)=prod_{b in C} S3(a,b,U)`, reduce `P_a mod R_T`, multiply into an
   accumulator mod `R_T`. This is a genuinely different exact query route but
   still has `Theta(M^2 log^2 M)` field-op count (see §1, row 5).

## 1. Mechanism inventory and exact cost models

Notation: preproc is target-independent; `Q` is per-target query; total for
`B_targets = B` targets is `P + B Q` (`B` here also the factor-base size under
the cube-root parametrisation; roughly `B` targets are considered). Unless
stated, memory is the largest polynomial/grid materialised.

| # | Mechanism | Preproc | Per-target `Q` | Memory | Exponent in `N`/`B` | Verdict |
|--:|:--|:--|:--|:--|:--|:--|
| 0 | Dense bivariate `H_T` + grid test (baseline) | `O(N polylog)` for `R2,C` | build `O(M(N^2))`, eval `O(N^2 polylog)` | `N^2` coeffs | `N^2 = B^4` | baseline; total for `B` targets `B^5` (worse than generic MITM) |
| 1 | Dense ternary `P_T` build + direct term evaluation on `Vset` | `O(N polylog)` | `P_T` build `O(M(N^2))=O(N^2 log N)`; eval `2N^2 * N^2 = 2N^4` term-ops | `2N^2` | `N^4` | negative; removes the 8x coeffs but evaluation explodes; toy confirms slope `M^4` |
| 2 | Compressed `P_T` build, then **convert/compose** to `H_T`, reduce mod `R2(a),R2(b)`, tensor multipoint | `O(N polylog)` | `P_T` build `O(N^2 log N)` (or direct `H_T` product `O(N^2 log N)` with ~8x larger constant); reduce `O(N^2 log N)`; `2N` univariate multipoint evals of degree `<N` at `N` points: `2N * O(M(N) log N) = O(N^2 log^2 N)` | `N^2` (or `O(N)` streaming row/scalar) | `N^2 = B^4` | **fastest concrete exact route tested**, still `N^2`; fast multipoint only removes log/naive exponents |
| 3 | Remainder/product tree in `A (x) A` (reduce at tree nodes) | `O(N polylog)` | quotient dim `N^2`; product tree cost level `k`: `(N/k) M(k^2)` for `4k<N`, capped nodes `N/k` for `4k>=N`; total `O(N^2 log N)`; zero test via entry product/resultant `O(N^2 log^2 N)` (ring resultant `O(M(N)^2 log N)=N^2 log^3 N`) | `N^2` | `N^2` | negative; reducing early does not beat top-dominated dense tree |
| 4 | Scalar nested norm / product tree: for each `a in C`, `P_a(b)=prod_c S4(a,b,c,T)` (deg `4N`), multipoint eval at `C`, product | `O(N polylog)` | per `a`: product tree `O(M(N) log N)` + multipoint `O(M(N) log N)`; all `N`: `O(N^2 log^2 N)` | `O(N)` | `N^2` | negative exponent; positive memory `N^2 -> N` |
| 5 | **Root-intersection GCD** `gcd(R_T, R_C mod R_T)` (new): streaming rows `P_a(U)=prod_b S3(a,b,U)` mod `R_T` | `O(N polylog)` (R2,C, product trees of C reusable) | `M` row product trees of `M` quadratics: `O(N M(N) log N)=O(N^2 log^2 N)`; `M` mods + `M` ring mults `O(N M(N))=O(N^2 log N)`; 1 gcd `O(M(N) log N)` | `O(N)` (row + accumulator + tree level) | `N^2 = B^4` | exact, new formulation, best memory; still `N^2`, no sub-`N^2` |
| 6 | Fast low-degree resultant tower: eliminate one variable via `Res_b(R2(b), S4(a,b,c,T))` since `deg_b S4<=4`, etc. | `O(N polylog)` | per fixed `c`: inner resultant `O(M(N) log N)`, outer resultant `O(M(N) log N)` -> `O(N log^2 N)`; over `N` values of `c`: `O(N^2 log^2 N)` | `O(N)` | `N^2` | negative; no sub-`N^2`; eliminating a second variable creates bivariate degree `<=4N` = `Theta(N^2)` coeffs |
| 7 | Direct triple resultant `Res_a(R2,Res_b(R2,Res_c(R2,S4)))` symbolic | `O(N polylog)` | after eliminating one variable intermediate has bidegree `<= (4N,4N)`: `Theta(N^2)` coeffs; explicit construction `>=Omega(N^2)`, fast algorithms `O(N^2 polylog)` | `N^2` | `N^2` | negative; generic low-degree triple resultant is 3SUM-hard (see §3) |
| 8 | Modular composition / Paterson-Stockmeyer / Brent-Kung on ternary `P_T` | `O(N polylog)` | input and output of composition lie in `A (x) A`, dimension `N^2`; explicit composition `>=Omega(N^2)`; univariate Brent-Kung `n^{(omega+1)/2}`, Kedlaya-Umans `n^{1+o(1)}` in `n=N^2` gives `(N^2)^{1+o(1)}`; baby-step/giant-step on exponents still touches all `~2N^2` coeffs / `N^2` points; matrix-mult formulation `O(N^omega)` (or `N^2` reads) | `N^2` | `N^2` | negative; cannot beat reading/outputting `N^2` dense data; no exponent mechanism found |
| 9 | Fast rectangular matrix multiplication / grid transform `E_a H E_b^T` | `O(N polylog)` | `E_a,E_b` are `N x N` Vandermonde-type multipoint matrices; structured multipoint `O(N^2 log^2 N)` beats dense MM `O(N^omega)` since `omega~2.37>2`; batching `B` targets via MM on `N^2 x N^2` evaluation matrix costs `>=` structured per-target total | `N^2` | `N^2` | negative; MM cannot improve a quasi-linear-in-`N^2` read/output task |
| 10 | Low-rank slices / Hadamard product of rank-`<=5` matrices | `O(N polylog)` | each factor `S4(a,b,c,T)` has evaluation matrix rank `<=5` (bidegree `(4,4)`); Hadamard product of `N` such matrices is full rank `~N`; forming/tests `N^2` entries; no rank collapse observed (query toy ranks full) | `N^2` | `N^2` | negative; tensor-rank/constant sparsity does not persist under `N`-fold Hadamard product |
| 11 | Product trees of line/quadratic factors + batching 2SUM queries | preproc on `C` (hash `N`, or pair table `N^2`, or 3SUM table) | `2N` lines/queries `U_i in C (+) C`; each query `O(N)` with hash `C` -> `O(N^2)`; batching does not improve without 3SUM-Indexing structure | `O(N)` hash, `O(N^2)` pair table | `N^2` | negative; exactly 3SUM-Indexing/6SUM-Indexing barrier (line-incidence benchmark separate) |
| 12 | Weighted-degree / surface / symmetry exploitation | `O(N polylog)` | surface restriction already `H_T`; `v` weights `(2,3,4)` change only constants; `a<->b` symmetry saves 2x; known zeros on `C x {T}` do not lie on grid | `N^2` | `N^2` | negative; constant/log factors only |
| 13 | Transposed multipoint / dual evaluation | `O(N polylog)` | transposed grid evaluation applies `E^T` in `O(N^2 log^2 N)`; useful for linear functionals, but zero test is nonlinear; product certificate via transposed/product route still `O(N^2 log^2 N)` | `N^2`/`O(N)` | `N^2` | negative |
| 14 | Random sampling / scalar certificate | `O(N)` | zero-pair density is `Theta(1/N^2)` for reachable targets -> constant-confidence sampling needs `Omega(N^2)` grid pairs; scalar `Z(T)=prod_{a,b}H_T(a,b)` is a 1-field-element certificate but computing it costs `Theta-tilde(N^2)` from the compact circuit; explicit `P_T` certificate is `2N^2` coeffs | `O(1)` scalar / `N^2` explicit | `N^2` | negative; compact proof has `Theta-tilde(N^2)` verification cost |

### Exact counts for the two concrete toy routes

Let `M <= N` be the number of distinct roots of `C` (`M~N` asymptotically).

* **Route A (tensor-grid)**: build `P_T` dehomogenised degree `2M` via product
  tree: at level with `k` factors, `M/k` bivariate multiplications of total
  degree `2k`, cost `(M/k) M(k^2)` -> sum `O(M^2 log M)`, output `P_T` terms
  `<= C(2M+2,2) ~ 2M^2`. Build dense `H_T` similarly: bidegree `(4M,4M)`,
  `(4M+1)^2 ~ 16M^2` coeffs, cost `O(M^2 log M)` (measured build constant
  ~6x `P_T` due to the 8x larger support). Reduce `H_T` mod `R2d(a),R2d(b)`:
  `(4M+1)+M` univariate fast remainders of degrees `4M`/`M` -> `O(M^2 log M)`.
  Tensor multipoint: `2M` evaluations of degree `<M` polynomials at `M`
  points; each fast multipoint `O(M(M) log M)=O(M log^2 M)`, total
  `O(M^2 log^2 M)`. Memory `O(M^2)` dense or `O(M)` row streaming.
* **Route B (root-intersection GCD)**: `R_T` product of `M` quadratics:
  `O(M log^2 M)`. For each of `M` rows `a`: product of `M` quadratics
  `O(M log^2 M)`, one remainder mod `R_T` `O(M log M)`, one ring multiply
  `O(M log M)`. Total `O(M^2 log^2 M)` field ops, `O(M)` peak memory beyond
  the reusable product tree; one final gcd `O(M log^2 M)`.

Measured on `T1009` (`p=1009`, `T=x(Q)=779`, `B=2..6`, `M=4,9,13,22,33`):

| B | N | M | P_terms / max | H_terms / max | P_build (s) | H_build (s) | reduce (s) | tensor eval (s) | GCD route (s) |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 2 | 4 | 4 | 45/45 | 289/289 | 0.0002 | 0.0008 | 0.0003 | 0.0001 | 0.0002 |
| 3 | 9 | 9 | 190/190 | 1367/1369 | 0.0005 | 0.0028 | 0.0064 | 0.0010 | 0.0022 |
| 4 | 16 | 13 | 378/378 | 2805/2809 | 0.0013 | 0.0059 | 0.0184 | 0.0022 | 0.0042 |
| 5 | 25 | 22 | 1035/1035 | 7917/7921 | 0.0032 | 0.0173 | 0.0563 | 0.0138 | 0.0131 |
| 6 | 36 | 33 | 2270/2278 | 17667/17689 | 0.0089 | 0.0538 | 0.1099 | 0.0351 | 0.0333 |

Log-log slopes vs `M` (toy sizes, noisy): `P_terms 1.86`, `H_terms 1.95`
(asymptotic 2); `P_build 1.92`, `H_build 1.98`; `eval 2.77`, `gcd 2.38`
(asymptotic `2 + log` factors). Direct dense `P_T` term evaluation (run only
`M<=20`) scales as `P_terms * M^2 ~ M^4`; e.g. `M=13` has `63,882` term
evaluations and takes 0.019 s versus 0.0022 s for tensor multipoint.

Correctness checks: bivariate `S4` factor equals the quadratic resultant
12/12 random points; `P_T(v(a,b))=H_T(a,b)` 12/12 random points; Route A
dense-`P` grid test, Route A tensor-multipoint grid test, and Route B GCD
agree exactly with brute signed 6-sum reachability on T101/T211/T1009 at `B=3`
(18 targets: 9 reachable, 9 non-reachable; all passes; GCD degree equals
number of common-root multiplicity, `0` exactly for non-reachable). At
`T1009 B=4..6` both fast routes agree on the query outcome (all reachable in
this specific `T=779` run, with grid zero counts `84,287,595` and GCD degrees
`17,43,65`).

## 2. What actually changed and what did not

* **Proved/verified constants:** wedge compression reduces dense form size by
  about `8x` (`~2N^2` vs `~16N^2` coefficients; measured ratio
  `0.128..0.156` at `M=4..33`), and symmetry halves grid points. Fast
  multipoint/tensor reduction removes the naive `N^4` evaluation exponent down
  to `N^2 log^2 N` (quasi-linear in the `N^2` grid/coefficient count). The
  GCD route removes the `N^2` grid storage (memory `O(N)`) and is a new exact
  algebraic test.
* **Not changed:** every exact route remains `Theta-tilde(N^2) = Theta-tilde(B^4)`
  per target. No candidate multipoint, resultant, modular-composition,
  baby-step/giant-step, transposed-multipoint, matrix-multiplication, or
  line-factor batching mechanism found here obtains a sub-`N^2` per-target
  *exponent*. In particular even a hypothetical `N^{2-eps}` algebraic query
  with `O(N)` preprocessing would only beat the existing generic 3+3 MITM
  (`B^3=N^{1.5}` per target) if `2-eps < 1.5`, i.e. `eps > 0.5`.

## 3. Space-time tradeoff and conditional lower-bound notes

Let `P` be preprocessing/space (must be at least `O(N)=O(B^2)` to store
`R2,C`) and `Q` per-target query, for `B` targets (`B=N^{1/2}`).

* **Generic baselines, proved:** 3+3 MITM table `P=B^3` and query
  `Q=B^3` -> `P+B Q = Theta(B^4)`. Pair table `C (+) C` of size
  `P=N^2=B^4` gives `Q=O(N)=O(B^2)` -> `P+BQ=Theta(B^4)`. Algebraic
  route `P=O(N)` with `Q=Theta-tilde(N^2)=Theta-tilde(B^4)` gives total
  `Theta-tilde(B^5)`, worse than the generic table routes.
* **Necessary shape of any `o(B^4)` tradeoff (simple algebra):** if
  `P+BQ=o(B^4)` and `P>=B^2`, then necessarily `P=o(B^4)` and
  `Q=o(B^3)=o(N^{3/2})`. Thus any successful tradeoff must beat the generic
  3+3 MITM **per-target query exponent** `B^3`, not merely improve the
  algebraic `N^2=B^4` test to `N^{2-eps}`.
* **6SUM conjecture (conditional):** with `P=O(N)=O(B^2)` preprocessing,
  `Q=o(B^3)` would solve a single arbitrary 6SUM instance on `B` elements in
  `P+Q=o(B^3)`, refuting the 6SUM `Omega(B^{3-o(1)})` conjecture. Hence at
  linear-in-`N` space, `P+BQ >= B^{4-o(1)}`; the desired `n^{1/3}=B^2` total
  would require single-target `O(B^2)` 6SUM, far beyond 6SUM.
* **3SUM-Indexing / 3SUM (conditional):** Route 11 reduces each target to
  `~2N` 2SUM membership queries `U in C (+) C` on a set `C` of size `N`
  (equivalently 3SUM on `C`, or 6SUM on the underlying factor base `S`).
  With linear space in `C` (`S_2=O(N)`), the standard 3SUM-Indexing
  conjecture predicts query `Omega(N)` per membership query, i.e.
  `Omega(N^2)` per target. Route 5's GCD formulation is an algebraic
  restatement of the same intersection problem; computing a generic
  triple resultant of low-degree `f(a,b,c)` over roots of a degree-`N`
  polynomial is 3SUM-hard (take `f=a+b+c`), so no sub-`N^2` generic algebraic
  elimination is expected. Tradeoffs with `P` between `N` and `N^2` are
  governed by the open 3SUM-Indexing/kSUM-Indexing conjectures; no new
  data-structure tradeoff was obtained here, and the simple table/MITM
  tradeoffs all bottom out at `Theta(B^4)` total.
* **Heuristic/empirical caveat:** the toy sizes `M<=33` do not resolve
  log factors or the asymptotic transition to cryptographic parameters; the
  slopes are consistent with the proved `Theta-tilde(M^2)` model and with
  the exact operation counts above.

## 4. Verdict and next steps

* **Verdict (i):** no sub-`N^2` per-target query mechanism found among the
  wedge/ternary multipoint, resultant, modular-composition, matrix-multiplication,
  transposed/BSGS, or line-factor batching avenues. The wedge compression is
  a proved constant `~8x` representation win plus a convenient product-circuit
  representation; fast multipoint evaluation realizes `O(N^2 log^2 N)` (already
  quasi-linear in the `N^2` grid) and the new GCD route realizes `O(N)` memory
  at the same `N^2` exponent. Both are negative in exponent relative to the
  `N^2=B^4` algebraic baseline and also worse per target than generic 3+3
  MITM (`B^3=N^{1.5}`).
* **Verdict (ii):** no `P+BQ=o(B^4)` space-time tradeoff found. Any such
  tradeoff with `P=o(B^4)` needs `Q=o(B^3)` (sub-MITM per-target query), which
  is blocked by 6SUM at `O(N)` space and by 3SUM-Indexing/3SUM barriers for
  larger space; the simple tradeoffs give `Theta(B^4)`.
* **Next steps:** (a) attack the 2SUM-Indexing data structure for `C=V+V`
  directly (the line-incidence/`wedge_line_incidence_toy.py` direction);
  (b) look for a compact `o(N^2)`-size circuit or evaluation certificate for
  the product `P_T` on `Vset` that does not materialize the `N^2` dense
  coefficient/point grid (would require exploiting pair-sum structure beyond
  the surface restriction); (c) explore 6SUM-Indexing tradeoffs with space
  between `B^2` and `B^3` and sub-`B^3` queries, which would refute/refine
  standard kSUM-Indexing conjectures; none is provided here.
