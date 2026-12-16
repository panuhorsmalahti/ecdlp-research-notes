# Wedge line-incidence and pair-root membership experiment (m=6)

Code: `wedge_line_incidence_toy.py` · output: `wedge_line_incidence_output.txt`

## Mechanism

Using the exact wedge identity

```
S4(a,b,c,T) = Q( v(a,b) wedge v(c,T) ),   Q(W20,W21,W10)=W20^2 - W21 W10,
```

fix a target x-coordinate `T` and `c in C`. Then `u=v(c,T)` and
`q_u(W)=Q(W wedge u)` is a quadratic form in `W` with radical `span(u)`.
Because `c` and `T` are x-coordinates of actual F_p-points, `S3(c,T,U)`
splits over `F_p` (roots are `x(P_c +- P_T)`), and `q_u` splits into two
F_p linear forms:

```
q_u(W) = const * (U - w1)(U - w2) evaluated at U:  S3(c,T,U) = A U^2 + B U + C,
so the two lines are L_w(W) = A w^2 + B w + C  for w in {w1,w2} = Roots(S3(c,T,.))
```

(measured: every one of the `2|C|` factors split over F_p on all toy targets;
the anisotropic/radical fallback code was never triggered for valid `T`;
extra spot-check on T16 `p=65353` and T20 `p=550813`: 8 lines, 0 radical;
edge case `c=T`: 2 lines, 0 radical).
Consequently

```
P_T(W) = prod_{c in C} q_{v(c,T)}(W) = const * prod_{w in Wset} L_w(W)
```

is a product of exactly `2N` F_p linear forms, where
`Wset = {x(R +- Q_c) : c in C}` (size <=2N).  Although `P_T` is a dense
homogeneous ternary form with ~`2N^2` coefficients, it has an **O(N)-size
arithmetic circuit** (product of 2N linear forms).

Equivalently, `T` is 6-decomposable iff there exist `a,b in C` and
`w in Wset` with

```
S3(a,b,w)=0   <=>   w is one of the two roots of A W^2 + B W + C, with
                   (A,B,C)=v(a,b).
```

All three exact tests below were implemented and verified against each other
and brute-force reachability on T101/T211 (and cross-checked on T1009),
reachable and non-reachable targets, for B=2..4: **every check passed**
(`ok=True` in every row).

## Algorithms and measured work

### L1: per-line resultant/gcd (no N^2 point table, O(N) memory)

For a line `L`, `g_L(a,b)=L(v(a,b))` has bidegree <=(2,2) (quadratic in each
of `a,b`).  For fixed `a`, it is a quadratic in `b`; thus

```
h_L(b) = prod_{a in C} g_L(a,b)   (product tree of |C| quadratics, deg <= 2|C|)
line meets C x C  <=>  gcd(h_L mod R2, R2) != 1.
```

Each line costs `O(|C|)` quadratic factors and `O(M(N) log N)` field ops with
fast polynomial multiplication (`O(N log^2 N)`), or `O(N^2)` schoolbook.
At most `2N` lines => per target **`O(N^2 log^2 N)`** fast (or `O(N^3)`
schoolbook), memory `O(N)`.  Measured factor counts were exactly
`2N^2`: T101 B=2,3,4 gave `32, 162, 392` factors (`N=4,9,14`); T211 B=2,3
gave `32, 98` (`N=4,7`); T1009 B=2,3 gave `32, 162` (`N=4,9`).

### L2: anisotropic/radical fallback

If a binary quotient form were anisotropic over F_p, `q_u(W)=0` would force
`W` proportional to `u`, checked algebraically by two linear forms
`phi1(v(a,b))=phi2(v(a,b))=0`.  Implemented and unit-tested; on all valid
targets in this experiment the number of anisotropic cases was **0** (as
explained by the splitting of `S3(c,T,U)`).

### L3: pair-root membership (simplest exact structured query)

```
Wset = union_{c in C} Roots(S3(c,T,W))         # target-dependent set, size <= 2N
for a <= b in C:
    Roots(S3(a,b,W)) = {w1,w2}                  # roots are x-coords of 4-sums
    if w1 or w2 in Wset:  return True
```

Per target: `N(N+1)/2` pairs, `<= N(N+1)` quadratic root solves and hash
lookups (each root solve uses a modular square root, `O(log p)` field ops),
**memory `O(N)`**.  Measured pair/root counts:
T101 B=2,3,4: pairs `10, 45, 105`; roots `16, 81, 196` (`N=4,9,14`);
T211 B=2,3: `10, 28` pairs; T1009 B=2,3: `10, 45` pairs.  This is the same
`Theta(N^2)` exponent as L1 but with a much smaller constant (no polynomial
product/gcd; it is the structured version of `<=2N` 2SUM membership queries
on `C`).

### L0: direct line-point incidence

Test all `N^2` grid points `V(a,b)` against all `2N` lines: `Theta(N^3)`
point checks.  Used only as verification/reference.

## Space-time tradeoff (all costs counted; `N~B^2`)

| Method | preprocessing / memory | per-target query | total exponents (B targets / attempts) |
|---|---|---|---|
| L3 on-the-fly pair-root membership | `O(N)` preproc, `O(N)` memory | `Theta(N^2)` field ops (sqrt) | sparse: attempts `n^{1-5b}`, query `n^{4b}` => `n^{1-b}`; at `b=1/6`: `n^{5/6}`; memory `n^{1/3}` |
| Precomputed X4 table (roots of S3(a,b,.)) | `Theta(N^2)` preproc, `Theta(N^2)` memory | `O(N)` (scan Wset, hash lookups) | preproc `n^{4b}`, attempts*`n^{2b}` = `n^{1-3b}`; balance `b=1/7` => `n^{4/7}` (same as full j=4 table) |
| L1 per-line gcd | `O(N)` preproc, `O(N)` memory | `tilde O(N^2)` | at `b=1/6`: `n^{5/6}` |
| Generic 3+3 MITM | `Theta(B^3)` table | expected `~n/B^3=O(B^2)` at optimum (early stop; full scan `B^3` worst-case) | optimized `n^{3/5}` at `b=1/5`; fixed `b=1/6` / full-scan `n^{2/3}` |
| Generic full j-sum table (fixed m=6, j<=6) | `Theta(B^j)` table | early-stop scan `(6-j)`-sums, expected `~n/B^j` (worst-case `B^{6-j}`) | j=3: `3/5` optimized early-stop (`2/3` fixed `b=1/6`/full scan); j=4: `4/7`; j=5: `5/9`; j=6 (full table): `6/11`; `n^{1/2+o(1)}` needs unbounded arity m |
| Hypothetical cube-root target (not achieved) | `n^{1/3}` | per target `O(n^{1/6})=O(N^{1/2})` at `b=1/6` | `n^{1/3}` |

Partial tabulation of X4 is linear/convex: storing a fraction `f` of the
`Theta(N^2)` pair-roots costs `Theta(f N^2)` preprocessing; the remaining
fraction must still be enumerated per target, so no interior `f` improves the
endpoint exponents.  The root-membership view therefore reproduces the known
`n^{4/7}` full-table tradeoff and the `O(N)`-space `Theta(N^2)` query, but
does **not** give a sub-`N^2` per-target query or a total below `B^4=n^{2/3}`
at cube-root factor-base size.

## Verdict

* The wedge identity yields an exact **O(N)-circuit** factorization of the
  dense ternary form `P_T` into `2N` F_p linear forms, plus a simple exact
  `Theta(N^2)`-field-op / `O(N)`-memory query (L3) for `T` decomposability.
* No sub-`N^2` query or sub-`B^4` total tradeoff is obtained.  The gap to the
  `n^{1/3}` target is the same sharp one: a sub-`B^3` single-target 6SUM /
  structured incidence algorithm or a table tradeoff beating `B^4` total
  (conditional on 6SUM/3SUM-Indexing barriers).
