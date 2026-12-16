# Split pair-sum algebra / norm zero-divisor test for m=6 (toy)

Code: `split_algebra_norm_m6_toy.py` · output: `split_algebra_norm_m6_output.txt`
Curve: T101 (`p=101, a=59, b=6, n=107, G=(78,4), Q=(28,28)`).

## Mechanism

Factor base = set `S` of `B` x-coordinates (each representing a ± pair of
curve points). Define

```
R2(Y) = prod_{s in S} S3(s,s,Y) * prod_{s<t} S3(s,t,Y)
```

so `R2` is monic of degree `N = B + 2*C(B,2) = B^2` and its roots are the
x-coordinates of all signed sums/differences of pairs of factor-base
x-orbits (with multiplicity when pair sums collide mod p). Over `F_p` the
polynomial splits (all factors split since `S` comes from actual curve
points), so `A = F_p[Y]/(R2)` is an `N`-dimensional split algebra.

For a target x-coordinate `T`, define the norm element

```
H_T(Y1,Y2) = prod_{alpha: R2(alpha)=0} S4(Y1,Y2,alpha,T)  in F_p[Y1,Y2],
```

where `S4(X1,X2,X3,X4) = Res_U(S3(X1,X2,U), S3(U,X3,X4))` has degree 4 in
each variable and total degree 12. This is the `m=6` grouping
`(P1+P2)+(P3+P4)+(P5+P6)=R`.

Exact equivalence (verified in §2):

```
exists 6-term decomposition of T into factor-base x-orbits
  <=> exists y1,y2 in Roots(R2) with H_T(y1,y2) = 0
  <=> H_T has a zero coordinate in A (x) A.
```

## Non-generic property exploited

Only the group law on the curve (pair sums of factor-base points). The set
of `N = B^2` pair sums behaves like a pseudorandom subset of the group; no
additional coordinate structure is used. This is therefore a candidate
algebraic data-structure question for the split norm element, not a
non-generic concentration mechanism.

## Cost model and necessary breakthrough

Let `B = n^beta` and let the per-target zero-divisor test cost `B^c`.

* Building `R2` (size `N = B^2`): `~B^2` field operations and memory. At
  `beta = 1/6`, this is `n^{1/3}`, within a cube-root budget.
* Per target, the naive test evaluates `H_T` (or the norm/unit test) on
  `N^2 = B^4` coordinates; `H_T` itself has `(4N+1)^2 = Theta(B^4)`
  coefficients. Thus naive `c = 4`.
* Total with `B` relations, linear algebra `B^2`, and preprocessing
  `B^2`: `max(B^2, B * B^c) = n^{max(1/3, (1+c)/6)}` at `beta=1/6`.
  * `c = 1 + o(1)` -> `n^{1/3+o(1)}` (needed for the primary target).
  * `c = 1.5` -> `n^{5/12+o(1)}` (still beats rho).
  * `c >= 2` -> no improvement over `n^{1/2}`.
* Breakthrough needed: decide whether the structured norm element `H_T`
  has a zero coordinate in `A (x) A` in time `O(N^{1/2+o(1)}) =
  O(B^{1+o(1)})` without listing `N^2` coordinates. Equivalently, solve
  the 3SUM-Indexing-like problem on the `N` pair sums
  `(y1,y2,y3) in Roots(R2)^3` with `S4(y1,y2,y3,T)=0`.

## Measured scaling (T101, target `T = x(Q)`)

`S_pool = [85, 73, 81, 94, 40]` (random multiples of `G` with distinct x).

| B | N=B^2 | distinct roots | H_terms | (4N+1)^2 | bidegree | H time (s) | naive pair evals |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 2 | 4 | 4 | 289 | 289 | (16,16) | 1.78 | 16 |
| 3 | 9 | 9 | 1349 | 1369 | (36,36) | 3.61 | 81 |
| 4 | 16 | 14 | 4169 | 4225 | (64,64) | 3.47 | 256 |
| 5 | 25 | 22 | 10089 | 10201 | (100,100) | 6.02 | 625 |

* `log-log slope` of `H_terms` vs `B`: **3.876** (expected 4).
* Number of evaluations in the naive test is exactly `N^2 = B^4`; timing is
  noisy at these tiny sizes (dominated by fixed per-factor symbolic work).
* `R2` is not always squarefree when pair sums collide mod p; the product
  `H_T` is over roots with multiplicity and the equivalence still holds.

## Equivalence check (`B=3`, `S=[85,73,81]`, `|R6|=35` of `n=107`)

* 4 reachable targets (`23, 63, 97, 98`): `H_T` had 39–77 zero pairs
  (counting multiplicities) -> predicted True = truth True.
* 4 non-reachable targets (`47, 13, 52, 18`): 0 zero pairs -> predicted
  False = truth False.
* All 8 checks passed.

## Negative result and next step

The exact reformulation is valid and the pair-sum algebra `R2` fits the
`B^2 = n^{1/3}` budget, but the natural norm/zero-divisor test is
`Theta(B^4)` in representation size and evaluation count. No sub-`B^2`
per-target test is known; the only route to `n^{1/3}` is a genuinely new
structured unit/zero-divisor algorithm (a 3SUM-Indexing-type breakthrough),
not a Gröbner/resultant variant. Rejected as a practical algorithm for now;
record as a precise open problem.
