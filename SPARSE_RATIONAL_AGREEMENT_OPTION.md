# Sparse rational agreement with the scalar label: divisor bound, hypotheses and small exact diagnostics

Diagnostic code: `sparse_rational_agreement_toy.py` · output:
`sparse_rational_agreement_output.txt` (runtime ~22 s, exact arithmetic on
T101/T211).

**Status.** This is a Direction-2 option/diagnostic note, not a candidate
algorithm.  The divisor bound below is **proved** under explicit hypotheses;
the sharpness/constructibility questions are **open**; all finite experiments
are **diagnostic** and use known labels.  No `n^{1/3}` or ECDLP claim is made.

## 1. Setting and question

Let `E/F_p` be a nonsingular short Weierstrass curve (`p>3`) over a prime field
and let `G in E(F_p)` have prime order `n`.  Write `P_k=[k]G` for `k in Z/n`
and let the scalar label be

```
ell(k) = k mod p  in F_p,     k = 0,...,n-1.
```

For a nonconstant rational function `f in \bar F_p(E)` of total pole degree

```
D = deg(f)_infty = sum_{Q} ord_Q^-(f),
```

define the agreement set and its size

```
A_f = { k in Z/n : f(P_k) is finite and f(P_k) = ell(k) },
K   = |A_f|.
```

Points where `f` has a pole or takes the value infinity are not agreements.
The function need not be defined over `F_p`; only its values at the rational
points in `A_f` must equal the rational labels.  The target scale is
`D = n^{1/3}`, where an agreement fraction `K/n` of order `n^{-1/3}` would
make random translates `Q+[r]G` succeed with probability about `n^{-1/3}`.

**Constant functions.**  A constant `f=c` is nonconstant-free and is handled
separately: it can agree only at indices with `k mod p = c`, so
`K <= ceil(n/p)`.  Since `#E(F_p)=n` satisfies the Hasse bound
`n <= p+1+2 sqrt(p) < 2p` for `p>=7`, a constant function agrees at at most
two of the `n` indices (one if `n<p`).  Thus constants cannot explain
nonconstant extremal agreement.  Note `n` need not equal `p`: in the fixtures
`T101` has `(p,n)=(101,107)` and `T211` has `(p,n)=(211,227)`; labels repeat
for `k` and `k+p` (six values on T101, sixteen on T211).  The proof below
handles both scalar wraparound modulo `n` and label reduction modulo `p`.

## 2. Proved divisor bound

**Theorem (pairwise agreement bound).**  Let `E/F_p` be as above, `G` have
prime order `n`, and let `f` be a nonconstant rational function on `E` of
total pole degree `D`.  Assume either

* (non-anomalous prime order) `p != n` and `D < 2n`, or
* (anomalous `n=p` included) `D < n`.

Then for every `h in Z/n`, `h != 0`, writing `h` and `h-n` for their images
in `F_p`,

```
g_h(P)     = f(P+[h]G) - f(P) - h,
g_{h-n}(P) = f(P+[h]G) - f(P) - (h-n) = g_h(P) + n,
```

both `g_h` and `g_{h-n}` are nonzero rational functions of pole degree at most
`2D`.  On agreement pairs without integer wraparound (`k+h<n`,
`k,k+h in A_f`), `g_h(kG)=0`; on pairs with wraparound (`k+h>=n`,
`k,k+h-n in A_f`), `g_{h-n}(kG)=0`.  Hence

```
|A_f cap (A_f - h)| <= 4D          for every h in Z/n \ {0},
```

and summing over `h` (each ordered pair of distinct agreement indices has a
unique nonzero difference) gives

```
K(K-1) <= 4D (n-1),
K <= (1 + sqrt(1 + 16 D (n-1)))/2 = 2 sqrt(D n) + O(1).
```

At `D = n^{1/3}` this is

```
K <= 2 n^{2/3} + O(1) = O(n^{2/3}).
```

In the anomalous case `n=p` the constants `h` and `h-n` are equal in `F_p`,
so `g_{h-n}=g_h`; the same zero count yields the stronger
`|A_f cap (A_f-h)| <= 2D` and `K(K-1) <= 2D(n-1)` when `D<n`.  Anomalous
curves are a positive control (Smart's attack), not the target; the factor-2
improvement does not change the exponent.

### 2.1 Why the difference functions cannot vanish identically

If `g_h == 0` identically with constant `c = h mod p`, then

```
f(P + [h]G) = f(P) + c        as rational functions on E.
```

* **Case `c != 0` and `p` does not divide `n`.**  Iterating the translation
  `n` times gives `f(P+[nh]G)=f(P)+n c`.  Since `G` has order `n`,
  `[nh]G=O`, so `f=f+n c`; this requires `n c=0` in `F_p`, impossible because
  `p` is prime, `p ∤ n`, and `c != 0`.  (Here `n` prime and `p != n` means
  `p ∤ n`.)
* **Case `c = 0` (or `h == 0 mod p`).**  Then `g_h == 0` says `f` is invariant
  under translation by the nonzero point `T=[h]G`.  Since `n` is prime and
  `h != 0 mod n`, `T` has order `n` and its translation action on `E(\bar
  F_p)` is free: every orbit has size `n`, and the nonempty pole divisor of
  nonconstant `f` is a union of such orbits, so `n | D`.  Sharper: `f`
  descends through the separable quotient isogeny `E -> E/<T>` of degree `n`
  to a rational function on an elliptic curve, so
  `D = deg(f) = n * deg(g)` with `deg(g) >= 2` (no degree-1 map from genus 1
  to `P^1`), hence `D >= 2n`.  Thus `D < 2n` rules this out.
* **Anomalous `n=p`, `c != 0`.**  Iteration gives `p c=0` in `F_p`, which is
  vacuous.  However `f(P+[h]G)-f(P)=c` has no poles, so the pole divisor of
  `f(P+[h]G)` equals that of `f(P)`; it is invariant under translation by
  `T` of order `p=n`, hence `n | D`, so `D<n` rules it out.  (Also the pole
  orbit argument does not need `c=0`.)
* **Wraparound and zero constants.**  If `h == 0 mod p` (possible when `n>p`,
  e.g. `h=101` on T101) or `h-n == 0 mod p`, the corresponding constant is
  zero in `F_p`; the iteration argument is inapplicable, but the translation
  invariance argument still rules out `g_h == 0` under `D<2n` (or `D<n` in the
  anomalous case).  For nonzero constants the wraparound uses the *different*
  constant `h-n`, not `h`; omitting this second function would lose a factor
  2 in the bound.  When `p != n`, `h` and `h-n` differ by the nonzero element
  `n in F_p`, so the two functions are genuinely distinct.
* **Degree hypothesis is necessary.**  For `D >= 2n` a nonconstant function can
  be invariant under translation by `G` (pullback of a degree-2 function on
  the quotient `E/<G>`), and then `g_h == 0` is possible; the bound is not
  asserted in that regime.  At the target `D=n^{1/3} << n` both `D<n` and
  `D<2n` hold comfortably.

**Zero counting.**  If `g_h` is nonzero, its pole divisor is bounded by the
sum of the pole divisor of `f(P+[h]G)` (a translate of `(f)_infty`) and
`(f)_infty`, of total degree at most `2D`.  On a genus-1 curve a principal
divisor has degree zero, so its zero divisor also has degree at most `2D`;
the number of distinct zeros is at most that total multiplicity.  Agreement
points are not poles of either translate, so this applies to every point of
`B_h^+` and `B_h^-`.  This proves the theorem.

**What is proved vs assumed.**  Everything through `K(K-1)<=4D(n-1)` is
unconditional under the stated smooth/nonsingular, prime-order, nonconstant,
`D` hypotheses and (`p != n`, `D<2n`) or anomalous `D<n`.  No heuristic
assumption on `f`, its coefficients, the curve's endomorphism ring, or the
distribution of labels is used.  The only empirical input in this note is
the finite T101/T211 search data of §4.

## 3. Can the bound be sharpened, or achieved?

### 3.1 Autocorrelation / energy viewpoint

Let `r(h)=|A_f cap (A_f-h)|` for `h != 0` and `r(0)=K`.  The theorem says
`r(h)<=4D` for all `h != 0`.  Equivalently the additive energy satisfies

```
E(A_f) = sum_h r(h)^2 <= K^2 + (4D) sum_{h != 0} r(h)
       = K^2 + 4D K(K-1) <= 4D K^2 + K^2,
```

while Cauchy-Schwarz gives `E(A_f) >= K^4 / n`; combining recovers
`K^2 <= 4D + O(DK^2/n)` up to the same constants.  At the bound scale
`K ~ 2 sqrt(Dn)` the average of `r(h)` over `n-1` nonzero shifts is
`K(K-1)/(n-1) ~ 4D`, i.e. the bound is saturated on average.  Thus the
pairwise divisor argument is internally tight as an autocorrelation bound;
there is no purely combinatorial second-moment improvement in the exponent.
(At exactly this density a random set has typical `r(h) ~ 4D` but maximum
over `n` shifts of order `4D log n`, so extremal sets near `2 sqrt(Dn)` would
have to be very uniform, like difference-set-like configurations; this
rigidity is not known to be impossible for agreement sets of rational
functions.)

### 3.2 Higher-order differences and three-way compatibility

For `r>=2` define the `r`-th forward difference along shift `h`:

```
Delta_h^r f(P) = sum_{j=0}^r (-1)^{r-j} C(r,j) f(P+[jh]G).
```

At an `(r+1)`-term arithmetic progression `k,k+h,...,k+rh in A_f` without
integer wraparound, the labels are linear in `k`, so `Delta_h^r f(kG)=0`.
The pole degree of `Delta_h^r f` is at most `2^r D` (each translate has pole
degree `D`), hence it has at most `2^r D` zeros unless it is identically zero.
In the small-degree regime an identically-zero `Delta_h^r f` would make a
lower-order difference invariant under translation `T_h` (or constant), which
the same quotient/orbit argument rules out when the relevant pole degree is
below `2n`; even if such degeneracy occurred it would only remove the zero
count for that `h` and weaken this heuristic constraint.  Summing over `h`
bounds the number of `(r+1)`-term APs in `A_f` by `O(n D 2^r)`.

This does **not** improve the exponent.  For a random-like set of size
`K ~ 2 sqrt(Dn)` the expected number of `(r+1)`-APs is
`K^{r+1}/n^{r-1} = 2^{r+1} D^{(r+1)/2} n^{(3-r)/2}`, while the bound is
`n 2^r D`; the ratio bound/expectation is
`(1/2)(n/D)^{(r-1)/2} >> 1` for `r>=2` (for `r=2`, `(1/2)sqrt(n/D)`).  In
other words, higher differences are weakest precisely at the target scale.
Moreover, for fixed `r` there exist `(r+1)`-AP-free subsets of `Z/n` of size
`n^{1-o(1)} >> n^{2/3}` (Behrend/Rankin constructions); hence pure
AP-supersaturation counting cannot rule out `K=n^{2/3}` sets of this
density.  Mixed parallelogram differences
`f(P+h1+h2)-f(P+h1)-f(P+h2)+f(P)` (pole degree `<=4D`) likewise only recode
additive energy and give the same exponent with worse constants.  A
power-saving improvement would need a genuinely global algebraic-geometric
constraint on all `g_h` simultaneously, beyond individual zero counts; no
such argument is known here.

### 3.3 Abel equality rigidity

For a shift `h` attaining the full `2D` zeros, the zero divisor of `g_h`
equals its pole divisor as a degree-`2D` divisor, so Abel's theorem forces
the sum of the zero points to equal the sum of the pole points in `E`.
Since `g_h` and `g_{h-n}` are translates/constant shifts of one another, many
shifts near equality would impose many congruence relations among the
indices in `A_f` and the pole class of `f`.  This can at best give
constant-factor or logarithmic refinements near the boundary; no power-saving
consequence has been derived, and the finite experiments below show the
individual `g_h` zero bound can be attained (`2D` zeros on affine rational
points) without violating anything.

### 3.4 Inversion and Frobenius

* **Inversion `P -> -P`.**  Put `F(P)=f(P)+f(-P)-n` (as an element of `F_p`).
  Its pole degree is at most `2D`.  If `k in A_f`, `k != 0`, and `-k in A_f`
  (indices modulo `n`), then `f(kG)=k mod p` and
  `f(-kG)=(n-k) mod p`, so `F(kG)=0`.  Hence at most `2D` affine rational
  points lie in `A_f cap (-A_f)` (at most `D` symmetric unordered pairs).
  More generally for each reflection `P -> [t]G-P`, the sum
  `f(P)+f([t]G-P)` equals either `t` or `t-n mod p` on wrap/no-wrap pairs,
  and each branch has pole degree `<=2D`.  This constrains symmetric
  agreement patterns (a random-like extremal set of size `2 sqrt(Dn)` would
  have about `K^2/(2n)=2D` symmetric pairs, above the bound `D`), but an
  agreement set can be highly asymmetric and the total bound obtained by
  summing over reflections is again `K^2 <= O(Dn)`.  No exponent improvement
  is proved.
* **Frobenius.**  Rational points of `E(F_p)` are fixed by Frobenius, so for
  `f` defined over `F_p`, `f(P)^p=f(P)` and `f^sigma=f` give no new
  equation; superficially promising Frobenius identities degenerate on
  rational points (the Direction-3 trap).  If `f` is defined over an extension
  `F_{p^m}` but takes rational values on `A_f`, then each conjugate `f^{sigma^j}`
  agrees with the label on the same `A_f`, and (when `p ∤ m`) the trace
  `m^{-1} sum_j f^{sigma^j}` is an `F_p`-rational function of pole degree at
  most `mD` agreeing on `A_f`.  Thus descent can only inflate `D` by the
  extension degree; it does not improve the bound (and if `p | m`, the usual
  char-`p` degeneracy appears).  No inversion/Frobenius compression of the
  agreement problem is known.

### 3.5 Riemann-Roch dimension and random-label / permutation baselines

Let `L(D[O])` be the Riemann-Roch space of functions with a single pole of
order at most `D` at the identity.  On genus 1, `dim L(D[O]) = D` for `D>=1`
(basis `1, x, y, x^2, xy, x^3, ...`, one monomial of each pole order `2..D`;
`D=1` contains only constants, the first nonconstant functions have degree 2,
such as `x`).

* **`f in L(D[O])`.**  A nonzero `f` is determined by `D` field coefficients;
  prescribing values at `D` generic points gives a square linear system, so
  interpolation typically achieves `K >= D` (plus about one accidental
  extra match).  The map from coefficients to the `N=n-1` affine values is a
  `D`-dimensional linear code; for generic points/labels, `K>D` constraints
  are overdetermined.
* **Ratios `f=A/B` with `A,B in L(D[O])`.**  Projectivized pairs form a
  `(2D-1)`-dimensional family over `F_p` (about `p^{2D-1}` functions); this
  is a fixed line-bundle-class slice of all pole-degree-`<=D` functions.
  Since `(A,B)` has `2D` homogeneous coefficients, `2D-1` generic point-value
  constraints always have a nonzero kernel solution (with `B(P_i) != 0`
  generically), giving `K >= 2D-1` by interpolation.  The full space of
  rational functions of pole degree `<=D` has dimension `2D` over the
  algebraic closure: the line bundle `f^*O(1)` of degree `D` varies in
  `Pic^D` (about `n` rational classes), and for each class the pair of
  sections lives in `P^{2D-1}`.  Thus there are about `n * p^{2D-1}` functions
  over `F_p` for `D>=2`.
* **Random-label baseline.**  For a fixed nonconstant function of degree `D`,
  if the labels are a random permutation of the label multiset (or uniform
  independent elements of `F_p`), the number of agreements is approximately
  `Binomial(n,1/p)` with mean `n/p = 1 + O(1/sqrt(p))` (by Hasse), i.e.
  Poisson(1); the `D=5` histograms in the output match this.  Maximizing over
  all functions of pole degree `<=D` raises the maximum.  A union-bound
  estimate over `~n p^{2D-1}` functions gives the random-label threshold
  `K_rand(D)` where
  `log(n p^{2D-1}) + log P(Bin(n,1/p) >= K) ~ 0`; asymptotically for
  `p ~ n` and `D=n^{1/3}` this is `K_rand = Theta(D)` with leading constant
  about 6 (from `K(log K - 1) ~ 2D log p`), i.e. `Theta(n^{1/3})`, far below
  the divisor boundary `2n^{2/3}`.  In the small fixtures the numerical
  thresholds are e.g. T101 `D=5`: `K_rand~20` versus divisor bound 46 and
  `n^{2/3}=22.5`; T211 `D=7`: `K_rand~29` versus bound 80 and
  `n^{2/3}=37.2`.  The proximity at these tiny sizes is a small-`n`
  coincidence; asymptotically `n^{1/3} << n^{2/3}`.
* **What near-extremal agreement would require.**  `K ~ n^{2/3}` with
  `D=n^{1/3}` is enormously above both the typical interpolation value
  `Theta(D)` and the entire-moduli random-label threshold `Theta(D log p/log D)`.
  It would require the cyclic scalar labels on a large subset to satisfy an
  overdetermined system of about `K` linear equations in `D` (or `2D`)
  unknowns.  No curve/endomorphism/special-generator construction of such a
  function is known; the divisor bound permits it but does not construct it.

### 3.6 Cost accounting (why even existence would not yet be an algorithm)

For construction cost `C_build` and per-query evaluation cost `C_eval`, the
inversion procedure needs

```
T = C_build + O_tilde((n/K) C_eval),   with C_build <= n^{1/3+o(1)},
                                             C_eval = n^{o(1)}.
```

A dense rational function of degree `D=n^{1/3}` has `Omega(D)` coefficients;
naive evaluation at each of `n/K ~ n^{1/3}` randomized targets costs
`n^{1/3} * n^{1/3} = n^{2/3}` field operations (already in Codex's note).
An escape would require (i) an explicit small-description representation of
size `O(D)` (e.g. numerator/denominator in `x,y`) supporting batched
multipoint evaluation on all `T` targets in `O_tilde(D+T)` field operations,
and (ii) a construction from `(E,G,n)` alone within `n^{1/3+o(1)}` work.  Any
construction that learns/selects the function by querying scalar-labelled
points on `A_f` needs about `K ~ n^{2/3}` labels (or exponential search over
coefficient space), which is hidden `Theta(n^{2/3})` preprocessing and is
disqualified.  The toy experiments below use all labels and are strictly
diagnostic.

## 4. Small exact experiments (T101/T211)

Fixtures (verified in script: `#E(F_p)=n` prime by direct point count,
`G` on curve, `ord(G)=n`):

```
T101: p=101, a=59,  b=6,   n=107, G=(78,4),   n mod p=6
T211: p=211, a=166, b=158, n=227, G=(155,121), n mod p=16
```

All agreement counts below use the `N=n-1` nonidentity rational points
`k=1,...,n-1`; functions in `L(D[O])` or `x^d` have a pole at `O=k=0`, so
this omission only decreases `K`.  Random-label controls permute the actual
label multiset on these points (preserving repeated labels), using seed
`20261215`.

### 4.1 Direct verification of the divisor bound

For every best function found in the exhaustive families, the script counts
directly on all affine points the zeros of `g_h` and `g_{h-n}` for every
`h=1,...,n-1` and asserts `<=2D` for each and `r(h)<=4D`.  All assertions
pass; the zero bound is often attained on affine rational points:

| Fixture | Best family | exact `D` | `K` | max `r(h)` | max zeros `g_h` | max zeros wrap `g_{h-n}` |
|---|---|---:|---:|---:|---:|---:|
| T101 | `a x+b` (`d=1`) `(a,b)=(44,61)` | 2 | 7 | 3 | 4 (=2D) | 4 (=2D) |
| T101 | `a x+b y+c` `(17,20,9)` | <=3 | 8 | 2 | 4 | 4 |
| T101 | Mobius-in-x `(21,42,1,14)` | <=2 | 9 | 3 | 4 (=2D) | 4 (=2D) |
| T211 | `a x^4+b` `(52,57)` | 8 | 8 | 2 | 4 | 4 |
| T211 | `a x+b y+c` `(31,22,40)` | <=3 | 10 | 2 | 6 (=2D) | 6 (=2D) |
| T211 | Mobius-in-x `(30,154,1,109)` | <=2 | 10 | 2 | 4 (=2D) | 4 (=2D) |

All satisfy `K(K-1) <= 4D(n-1)` with large slack because `K` is small; the
individual difference-function zero counts attain `2D` exactly, confirming
the local tightness of the proof mechanism.

### 4.2 Exhaustive restricted families vs permutation controls

* `f = a x^d + b`, `a != 0`, `1<=d<=ceil(n^{1/3})` (actual pole degree `2d`,
  not `d`; this is the Codex preliminary family, reproduced):
  - T101 (`d<=5`): true maxima by `d=1..5`: `7,6,6,7,6`; overall 7 versus
    permutation null (200 perms) mean 7.51, 95% quantile 9, max 9,
    family-wise `p=0.990`.
  - T211 (`d<=7`): true maxima by `d=1..7`: `7,7,7,8,8,8,7`; overall 8
    versus null (100 perms) mean 8.30, 95% quantile 9, max 10,
    family-wise `p=0.970`.
  The true maxima are indistinguishable from random label permutations.
* All of `L(3[O])`: `f=a x + b y + c`, exhausting `(a,b) in F_p^2` and
  optimizing `c` by histogram.
  - T101: true max 8, null mean 8.84, 95% 10, max 11, `p=1.000` (80 perms).
  - T211: true max 10, null mean 10.00, 95% 11, max 12, `p=0.808` (25 perms).
* Mobius-in-`x`: `f=(a x+b)/(c x+d)`, exhausting projective `(c,d)` and
  optimizing `(a,b)`: this is every pole-degree-`<=2` function with pole
  divisor in the class `O(2O)` (a codimension-1 slice of all degree-2
  functions; not all of `Rat_2`).
  - T101: true max 9, null mean 8.79, 95% 10, max 11, `p=0.654`.
  - T211: true max 10, null mean 9.96, 95% 10.8, max 12, `p=0.846`.

The observed maxima are 7–10, while the divisor bounds for the relevant
`D=2,3,8` are 29/43, 36/52, 58/85 on T101/T211 respectively.

### 4.3 Riemann-Roch spaces and linear-constraint interpolation

For `D=2..8`, on both fixtures:

* **Random coefficient sampling** (`600` functions per `D` per family):
  - Mean `K` is `1.0–1.2` for both `L(D[O])` and ratios `A/B`, matching
    `Binomial(n-1,1/p)` / Poisson(1).  At `D=5` the empirical `K` histograms
    match the binomial expectation (e.g. T101 `L(D[O])`: counts
    `203,240,101,45,7,3,1,0` for `K=0,1,2,3,4,5,6,>6`; binomial expected
    `209,222,116,40,10,2,0,0`).
  - Maxima over samples on true labels are `5–7`; the same statistic on
    random label permutations (30 perms, same sampled functions) has mean
    `5.1–5.5` and max `6–9`; true `p`-values are all between `0.097` and
    `1.000` (one nominal `p≈0.10` at T211 `L(3[O])` among 28 tests, not
    significant; true max 7 is below the null max 8).
* **Linear-constraint interpolation** (`D` random points for `L(D[O])`;
  `2D-1` random points for ratios):
  - `L(D[O])` true means are `D + ~1` (e.g. T101 `D=5`: mean `5.96`,
    max `9`; `D=8`: mean `8.84`, max `11`); ratio slice means are
    `2D-1 + ~1` (`D=5`: T101 mean `9.78`, max `13`; T211 mean `10.02`, max
    `13`; `D=8`: T101 mean `15.68`, max `19`; T211 mean `15.85`, max `18`).
  - True-label maxima lie inside the random-label-permutation ranges (same
    number of trials per permutation; 12 perms T101, 6 T211): e.g. T101
    ratio `D=8` true max 19 versus null mean max 18.75 (range 18–20,
    `p=0.69`); T211 ratio `D=8` true max 18 versus null mean 19.17 (range
    19–20, `p=1.00`); T101 `L(D[O])` `D=8` true 11 versus null 11–14,
    `p=1.00`.  The largest nominal deviation is T211 `L(D[O])` `D=4`: true
    max 10 versus null 7–9 (`p=0.14`, 6 perms) — one of 28 tests, not
    evidence of structure.
  - At the target degrees, observed best `K` is far below both the divisor
    bound and `n^{2/3}`: T101 `D=5` ratio max 13 (bound 46, `n^{2/3}=22.5`);
    T211 `D=7` ratio max 17 (bound 80, `n^{2/3}=37.2`).  Even the full
    moduli random-label thresholds are only 20 and 29 at these small sizes.

**Caveats of the diagnostics.**  Sampling/interpolation is not an exhaustive
search over `Rat_D` (whose full space has an additional Picard-class
parameter over `F_p`); exhaustive optimization was done only for the listed
restricted families.  The permutation controls test only whether the true
cyclic labels produce larger agreement than random relabeling of the same
points; powerful algebraic special families not included here remain
untested.  All functions were chosen using the known labels (diagnostic
only), and no target-dependent cost accounting is satisfied by any of them.

## 5. Verdict, proved/empirical/open, and what would refute

**Proved.**
1. Under the smooth prime-order hypotheses, nonconstant `f` of total pole
   degree `D`, and (`p != n`, `D<2n`) or anomalous `D<n`:
   `|A_f cap (A_f-h)| <= 4D` for all nonzero `h` (2D anomalous), hence
   `K(K-1) <= 4D(n-1)` and `K <= 2 sqrt(Dn)+O(1)`.
2. At `D=n^{1/3}`, `K <= 2n^{2/3}+O(1) = O(n^{2/3})`.
3. Constant functions agree on at most two points for `p>=7`; wraparound
   constants and zero-constant shifts are handled by the two difference
   functions; translation invariance requires `D>=2n`; higher-order
   difference, inversion-symmetric, and Frobenius-trace constraints do not
   improve the exponent in the analyzed forms.
4. `L(D[O])` has dimension `D`; ratios `A/B` with `A,B in L(D[O])` have
   `2D` homogeneous parameters and `2D-1` generic point-value constraints
   interpole; full `Rat_D` has dimension `2D` and about `n p^{2D-1}`
   functions over `F_p`.

**Empirical (T101/T211 only).**
Restricted-family and random/interpolation searches show agreement maxima
scattered around the random-label permutation null, with no systematic
excess over random labels; observed best `K` at target `D` is ~9–17, far
below the divisor bound ~46–80 and below `n^{2/3}` (~23–37); direct zero
checks of `g_h` and `g_{h-n}` pass and hit `2D` on individual shifts.
Random functions show `K ~ Binomial(n,1/p)`/Poisson(1).

**Open.**
1. Whether any ordinary prime-field `(E,G)` admits `f` of degree
   `D=n^{1/3}` with `K` near `sqrt(Dn)` (or any `K` materially above the
   random-label scale `Theta(D)`), i.e. sharpness of the divisor bound for
   actual rational functions.
2. Whether a power-saving strengthening `K <= (Dn)^{1/2-delta}` (or
   `K <= n^{2/3-delta}` in the relevant degree regime) can be proved using
   global algebraic geometry of `f`, higher-order compatibility, Abel
   rigidity or Frobenius/inversion, beyond the pairwise bound.
3. Efficient construction/evaluation (`C_build <= n^{1/3+o(1)}`,
   `C_eval=n^{o(1)}`, no hidden labelled preprocessing) even if a
   near-extremal `f` existed.

**What would refute / close.**
* A theorem proving a power-saving improvement over `sqrt(Dn)` in the
  relevant non-anomalous `D<n` regime (per Codex's stopping rule) would
  close this route.
* A reproducible construction or exact search on independent curves (and on
  unseen randomized targets) producing `K` systematically above the
  permutation null and approaching the near-extremal scale, together with
  `C_build <= n^{1/3+o(1)}` and `C_eval=n^{o(1)}`, would refute the
  diagnostic negative and constitute a candidate.
* Conversely, any claimed candidate that learns `f` from `~n^{2/3}`
  labelled points, stores an `n^{2/3}` table, or evaluates an `Omega(D)`
  dense function per trial is refuted by the accounting in §3.6.

**Verdict.** The elementary divisor bound is rigorous, correctly handles
wraparound, constants, `n>p`, anomalous curves and nonconstant increments,
and lands exactly at the cube-root/`n^{2/3}` scale of the proposed inversion
procedure.  Higher-order translation compatibility, inversion and Frobenius
do not currently sharpen its exponent; random-label and permutation baselines
put generic agreement at `Theta(D)` (far below `sqrt(Dn)`), and small exact
T101/T211 searches over restricted families and Riemann-Roch/interpolation
models show no excess over random labels and no near-extremal agreement.
The direction remains a clean open mathematical question (principally
sharpness/existence and constructibility), **not** an algorithmic candidate
and **not** a breakthrough.

## Audit note (`SPARSE_RATIONAL_AGREEMENT_AUDIT.md`)

Main divisor bound rigorous/complete under hypotheses (wraparound, constants,
n>p, anomalous2D improvement); toy rerun18.9s matches stored output except
elapsed. Corrections:
- §3.4 inversion "at most 2D points in A∩(-A)" false as stated because
  F=f(P)+f(-P)-n can vanish identically. Counterexample p23 E:y2=x3+19x+9,
  n31 G=(0,20), f=y+4 (D=3): K=8, -A=A, |A∩(-A)|=8>2D=6.
- Reflection branch constant should be t or t+n mod p, not t-n.
- Energy inequality typo: correct K^2<=(4D+1)n, not 4D+O(DK^2/n).
- Parallelogram zero-count gives worse exponent O(D^{1/4}n^{3/4})=O(n^{5/6})
  at target, not same exponent/worse constants.
- Hidden-preprocessing claim "needs about K labels" not established; generic
  interpolation uses O(D) or O(2D) values.
- Minor range/wording §4.3 and random-set max heuristic 4D+O(sqrt(D log n))
  not 4D log n. Negative diagnostic verdict stands.
