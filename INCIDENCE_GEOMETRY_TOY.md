# Incidence geometry toy: conic/cubic pencils on toy ECDLP curves

**Files:** `incidence_geometry_toy.py`, captured stdout `incidence_geometry_output.txt`.
**Runtime:** 69.8 s total on toy fixtures T101, T211, T1009, T16, T20.
**Verdict:** conic pencils are tautological group-law matchings. They give a valid
**O(n)** relation-collection/DLP algorithm (worse than Pollard rho `O(n^(1/2))`),
no non-generic speedup, and no sublinear index-calculus route. Higher-degree curves
have the same `Omega(n)` barrier with worse constants.

## 1. Exact mathematical mechanism

Curve `E: y^2 = x^3 + a x + b` over `F_p`, prime order `n = #E(F_p) ~ p`.

A plane conic restricted to `E` is a function in `L(6O)`:
`f(x,y) = A(x) + y B(x)`, `deg A <= 3`, `deg B <= 1` (basis pole orders
`0,2,4,6,3,5` at `O`). Conversely every such `f` lifts to a plane conic
`C = a3 y^2 + b1 xy + a2 x^2 + (a1-a3 a)x + b0 y + (a0-a3 b)`.
Its intersection divisor with `E` has degree `6` and sums to `O` in `E`.

Intersection points are found from `R(x) = A(x)^2 - (x^3+a x+b) B(x)^2`
(degree `<= 6`); finite zeros plus `O` multiplicity `6 - deg R` total 6.
Subtlety handled in code: `x`-polynomial splitting is weaker than point-level
splitting. If `A(r)=B(r)=0` and `C(r)=r^3+ar+b` is a nonsquare, the two points
over `x=r` are conjugate over `F_{p^2}` (vertical-line component); such parameters
are **not** fully split divisors. If one branch has higher tangency (`dval=0` at a
base `x`), the branch order is recovered from `ord_r((A1)^2 - C (B1)^2)`.

**Pencil through 4 factor-base points `Q1..Q4`.** Conics through them form a
2-dimensional vector space, i.e. `P^1`. On `E` the pencil is the complete linear
system of degree-2 divisors with fixed sum `T = -(Q1+Q2+Q3+Q4)`; `lambda in P^1(F_p)`
bijects with rational effective degree-2 divisors `{X,T-X}`:
- `(n+1)/2` rational/spit pairs: `(n-3)/2` pairs of distinct finite points,
  1 double point `2X=T`, 1 pair `{O, -T}` (linear case; O allowed);
- `p+1-(n+1)/2` inert conjugate pairs over `F_{p^2}`;
- no collisions among residual pairs; residual pair set equals `{{X,T-X}}`.

So the conic pencil is an algebraic parametrization of the abstract cyclic-group
**perfect matching** `X <-> T-X`. Every edge is the tautology
`Q1+Q2+Q3+Q4 + X + (T-X) = O`.

**k<4 factor points.** Two plane conics through `k` points on `E` intersect in
4 plane points, but the other `4-k` intersection points are generically **off `E`**.
Restricted to `E`, the pencil base locus is just the `k` points, and the moving
residual divisor has degree `6-k`. Its full-splitting probability is `~1/(6-k)!`
(measured), like a random conic through `k` points. k=4 is special because
`deg = 2` has splitting probability `~1/2` and fills the entire `|2O|` system.

**Higher-degree curves.** Degree-`d` plane curves span `L(3dO)`, `dim = 3d`
(`A(x)` deg `<= floor(3d/2)`, `B(x)` deg `<= floor((3d-3)/2)`). A pencil through
`3d-2` base points again has residual degree 2 and reproduces the same matching
(`3d-2` F points + 2 LP per edge). A generic degree-`d` pencil has splitting
probability `~1/(3d)!`; random degree-`d` curves through `k` points split with
probability `~1/(3d-k)!`.

## 2. Non-generic property (if any)

None specific to elliptic-curve conic geometry. The pencil residual hypergraph is
**exactly** the abstract cyclic-group matching hypergraph:
`random cyclic-group control` (random logs, same `Z/n` matchings) reproduces
`E, V_LP, rank_LP, nullity, imgF` exactly on T101/T211
(`E=108,V=100,rank=100,nullity=8,imgF=5`; `E=228,V=220,rank=220,nullity=8,imgF=5`).

Compared with a uniform random 2-LP hypergraph with the same `E ~ n, V_LP ~ n`,
the matching union is connected at `M=2` because composing two reflections
`X -> T1-X -> T2-X = X+(T1-T2)` is a translation of order `n` in prime order;
this gives one long cycle, `rank=V`, nullity `~B`, and enough cycles to span all
`B-1` true relations among factor-base logs. A uniform random 2-LP graph at
`E~V` (average degree 2) is disconnected: control `rank=85 < V=100`, nullity 23,
and with fixed quad labels only `imgF=1/5`; random F labels reach `imgF=5/5` only
because the equations are arbitrary, not true (`true=False`). That connectivity
gain is generic cyclic-group matching structure (log-factor in edge count at best),
not an ECDLP-specific incidence phenomenon.

## 3. Symbolic cost model and exponent

Let factor base size `B = n^beta`, group order `n`, `p ~ n`.  Large-prime universe
`V_LP = n - 1 - B ~ n` for `beta < 1`.

- **k=4 pencil:** costs `p+1 = O(n)` curve evaluations; yields `~(n+1)/2`
  rational edges `(4 F + 2 LP)`.
- **Elimination:** LP-incidence matrix `M_LP` has `E` columns, `V_LP ~ n` rows.
  Linear relations among F-logs come from `ker(M_LP)` mapped to `F_n^B`.
  For `E < rank(M_LP) ~ n`, kernel is 0/negligible: **need `E = Omega(n)` edges**.
- **M=2 pencils:** `E ~ n`, cost `2(p+1) ~ 2n` evaluations; nullity `~B` (special
  case: union of two matchings on `n` points is one alternating cycle; deleting
  `B+1` vertices O/F leaves `B+1` path pieces, giving `B+1`-ish kernel vectors);
  `imgF = B-1` = all true relations among the `B` logs. With `B=6` (include `G,Q`),
  solving the `B x B` system recovers `alpha` (verified T101 `alpha=37`, T211
  `alpha=73`). Graph extraction costs `O(n B)` field ops, final LA `O(B^3)`.
  With `B=O(1)`: **total `O(n)`, exponent 1.0**, worse than rho/full j-sum
  `n^(1/2+o(1))` (generic full j-sum baseline: `j=3: n^3/5`, `j=4: n^4/7`,
  `j=5: n^5/9 -> n^(1/2+o(1))`).
- **Window restriction does not help:** restrict large primes to a window `W` of
  size `V0`. One pencil has only `~V0^2/(2n)` edges with both endpoints in `W`;
  need `M * V0^2/(2n) > V0` => `M ~ n/V0` pencils; scanning `W` per pencil costs
  `M*V0 = Omega(n)` evaluations. Same conclusion if enumerating full pencils.
- **k<4 pencils:** fully split edge yield per pencil is `~p/(6-k)!`; need
  `M ~ (6-k)!` pencils to get `E > V_LP ~ n`; cost `~(6-k)! * n` evaluations, and
  each edge carries `6-k` LP (not 2), so strictly worse. Measured e.g. T211 k=3
  needed `M=8` pencils (`evals=1696`, `E=325>V_LP=220`, `imgF=5/5`, solved,
  `rel/eval=0.0029` vs k=4 `0.0118` at `M=2`).
- **Degree d:** 3d-2 base-point pencil -> residual pair matching, cost `O(n)` per
  pencil, same barrier; generic pencil gives `~n/(3d)!` split edges; random curves
  through k points give `~p^(3d-k-1)/(3d-k)!` split curves in parameter space
  size `~p^(3d-k-1)`, so collecting `Omega(n)` edges costs `Omega(n*(3d-k)!)`.
  Higher `d` is strictly worse (more F points and more LP per edge).

## 4. Falsifiable predictions (all tested)

1. Every k=4 pencil has exactly `(n+1)/2` rational residual pairs:
   `(n-3)/2` distinct-finite, 1 double, 1 linear `{O,-T}`; remaining
   `p+1-(n+1)/2` inert; distinct residual count = rational count (collisions 0);
   set equals direct `{X,T-X}`.
2. k<4 pencil full-split frequency equals random-conic frequency `~1/(6-k)!`.
3. Random cyclic-group matching has identical incidence ranks/nullity/imgF to conic.
4. Uniform random 2-LP hypergraph same `E,V` is disconnected at `E~V`
   (`rank < V`, cycles/paths structure different).
5. Cubic k=7 pencil reproduces conic k=4 matching with 7 F + 2 LP per edge;
   random cubic splitting follows `S_9` (`P(K=k)=C(9,k) D_{9-k}/9!`), full split
   `~1/9!` (0 observed in 1200 samples, expected ~0.003).

## 5. Measured results (from output file)

**Conic divisor sum `= O` over algebraic closure** (extension-field EC sum over
irreducible factors): T101 24/24, T211 24/24, T1009 12/12 verified; degrees
1..6 seen. Random conic degree-6 full split: T101 3/3000 (0.00100), T211 10/3000
(0.00333), T1009 1/900 (0.00111) vs `1/720=0.00139`.

**k=4 complete lambda enumeration:**

| fixture | p | n | lam p+1 | rational | split2 | double | linear | inert | distinct | coll | pureF | touchF |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 | 101 | 107 | 102 | 54 | 52 | 1 | 1 | 48 | 54 | 0 | 0 | 6 |
| T211 | 211 | 227 | 212 | 114 | 112 | 1 | 1 | 98 | 114 | 0 | 0 | 6 |
| T1009 | 1009 | 1013 | 1010 | 507 | 505 | 1 | 1 | 503 | 507 | 0 | 0 | 6 |
| T16 | 65353 | 65003 | 65354 | 32502 | 32500 | 1 | 1 | 32852 | 32502 | 0 | 0 | 6 |
| T20 | 550813 | 550657 | 550814 | 275329 | 275327 | 1 | 1 | 275485 | 275329 | 0 | 0 | 6 |

All equal direct pair sets (match=True, difference 0). `rational=(n+1)/2`.

**LP elimination, k=4, B=6 (T101/T211):**

| case | evals | E | V_LP | rankL | nullity | imgF/5 | solved | rel/eval |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| T101 M=1 | 102 | 54 | 100 | 53 | 1 | 1 | no | .0098 |
| T101 M=2 | 204 | 108 | 100 | 100 | 8 | 5 | alpha=37 | .0245 |
| T101 M=3 | 306 | 162 | 100 | 100 | 62 | 5 | alpha=37 | .0163 |
| T211 M=1 | 212 | 114 | 220 | 114 | 0 | 0 | no | 0 |
| T211 M=2 | 424 | 228 | 220 | 220 | 8 | 5 | alpha=73 | .0118 |
| T211 M=3 | 636 | 342 | 220 | 220 | 122 | 5 | alpha=73 | .0079 |

(M=1 T101 happened to have one pure-F residual edge, giving 1 relation; not
generic, cannot solve. Random cyclic control M=2 matches ranks/nullity/imgF
exactly; random 2-LP fixed-quads has rank 85/100 (T101), 190/220 (T211), imgF 1.)

**k=1..4 pencil splitting (all collisions 0; residual degree `6-k`):**

| fixture | k | lam total | full split | freq | `1/(6-k)!` |
|---|---:|---:|---:|---:|---:|
| T101 (4 pencils) | 1 | 408 | 5 | .01225 | .00833 |
| | 2 | 408 | 24 | .05882 | .04167 |
| | 3 | 408 | 76 | .18627 | .16667 |
| | 4 | 408 | 216 | .52941 | .50000 |
| T211 (4 pencils) | 1 | 848 | 10 | .01179 | .00833 |
| | 2 | 848 | 48 | .05660 | .04167 |
| | 3 | 848 | 171 | .20165 | .16667 |
| | 4 | 848 | 456 | .53774 | .50000 |
| T1009 (2 pencils) | 1 | 2020 | 23 | .01139 | .00833 |
| | 2 | 2020 | 76 | .03762 | .04167 |
| | 3 | 2020 | 335 | .16584 | .16667 |
| | 4 | 2020 | 1014 | .50198 | .50000 |

Random non-pencil conics through k fixed points (N=2500 T101/T211, 700 T1009):
frequencies match `1/(6-k)!`: T211 k=0..4:
0.00200, 0.01040, 0.05040, 0.20120, 0.52360; T101: 0.00120, 0.01240, 0.05680,
0.19320, 0.51560; T1009: 0.00286, 0.00143, 0.03571, 0.16857, 0.51714.
Pencil/random ratios are all ~1 (range 0.96-1.13 for T101/T211), i.e. no
splitting bias from being a pencil.

**Hypergraph elimination k<4 (T101/T211):** because split yields fall by `1/(6-k)!`,
at fixed `M=2` or `3` edges are far below `V_LP` => `rankL=E`, nullity 0,
`imgF=0/5`. k=3 only reaches `imgF=5/5` at `M=8` (T101: E=151, V=100, evals=816,
rel/eval .0061; T211: E=325, V=220, evals=1696, rel/eval .0029), confirming the
`(6-k)!` overhead. k=2/k=1 need ~24/~120 pencils at T101 (`E << V_LP` at M<=3:
T101 k=2 E=11/17, k=1 E=2/1; T211 k=2 E=18/35, k=1 E=4/6).

**Cubics:** extension-field divisor sum verified T101 8/8, T211 8/8, T1009 4/4.
Random cubic rational-root distribution matches `S_9`: e.g. T101 N=500 mean
K=1.036 (theory 1.0), P(K=0)=.372 vs .368, P(K=1)=.336 vs .368, P(K=2)=.202 vs
.184, full_split=0 (expected 0.00138). Cubic pencil through 7 base points:
T101 102 lam/54 rational/54 distinct/0 coll/direct match; T211 212/114/114/0;
T1009 1010/507/507/0; pureF=0, touchF=8 (B=8), all verified sum `=O`.

## 6. Explicit negative results and explanations

- **Tautology, not new relations.** k=4 pencil edges all have the same fixed sum
  `T`; residual pairs enumerate all `{X,T-X}`. Any LP-eliminating combination of
  edges is a combination of formal identities `Q_i + X + (T_i-X) = O`; it only
  encodes relations among the base sums `T_i` (cycles) and residual-hit F labels.
  No information beyond the group law is used.
- **k<4 pencils are sparse.** Full-split probability is `~1/(6-k)!`, not `1/2`;
  each pencil gives only `p/(6-k)!` usable edges and edges have `6-k` LP, so
  cycles require `(6-k)! x` more evaluations. `k=4` is optimal because residual
  degree 2 is the only case with constant `1/2` split probability and 2 LP/edge.
- **Collisions are absent / only sampling repeats.** Within a pencil,
  `lambda in P^1(F_p)` maps injectively to projective conics and residual
  divisors, so collisions=0 in all pencil runs. In random-conic sampling (Section
  5 of script), collisions at k=3/k=4 are birthday repeats in the projective
  parameter space `P^{5-k}(F_p)` (e.g. T101 k=4: `P^1` has only `p+1=102` conics,
  so 1289 split draws give 54 distinct residual pairs and 1235 repeats; k=3
  `P^2` has 10303 conics, 483 split draws give 53 repeats). For fixed `k` base
  points, residual divisor uniquely determines the conic, so distinct conics never
  collide — no hidden collision source.
- **Random hypergraph comparison is not a win.** Uniform random 2-LP hypergraph
  with same `E,V` has rank `<V` and fewer cycles (disconnected); conic matchings
  are connected due to prime-order translation, but that is generic cyclic-group
  behavior and still needs `E~n` edges / `Omega(n)` curve evaluations.
- **Higher degree makes constants worse.** Cubic generic full split probability
  `1/9! ~ 2.8e-6`; 0 observed in 1200 random cubics (expected ~0.003). Cubic k=7
  pencil gives the same matching with 7 F + 2 LP per edge; no exponent gain.
- **No sublinear regime found.** To eliminate `V_LP ~ n` large primes one needs
  `Omega(n)` true edges; each edge costs at least one curve evaluation (or a
  window scan whose total is still `Omega(n)`). That gives exponent 1 versus
  rho's `1/2` and full j-sum `1/2+o(1)`.

## 7. Follow-up recommendation

**No follow-up recommended** for conic/cubic pencils on prime-field curves as an
ECDLP speedup. The mechanism is fully understood and reduces to generic cyclic
group matchings; it yields at best an `O(n)` relation-collection method (already
verified end-to-end on T101/T211 with B=6, M=2), worse than Pollard rho. The only
conceivable way incidence geometry could help is if a family could generate
`Omega(V)` true edges with both endpoints inside a small large-prime window `W`
(size `V << n`) at cost `o(n)` per pencil—i.e. a family that naturally restricts
residual points to a subset rather than sweeping all `E(F_p)`. Conic pencils
through fixed points do the opposite: they sweep the entire group. Higher-degree
curves and non-pencil families only lower split probabilities. No such restricted
family is known; this direction is closed negatively.
