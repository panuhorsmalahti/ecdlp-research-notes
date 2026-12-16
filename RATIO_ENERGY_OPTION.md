# Multiplicative scalar-coordinate ratio energy: independent diagnostic, controls and small-curve scaling

Diagnostic code: `ratio_energy_toy.py` · deterministic output:
`ratio_energy_output.txt` (seed `20261216`, `B=99` permutation controls per
curve, internal runtime `26.35 s`, wall `26.52 s` on the saved run).
Existing workspace files were read only; this note and the two
`ratio_energy_*` artifacts are the only created files.

**Status / verdict.** This is an independent reproduction and modest extension
of the Rank-1 diagnostic in `CODEX_NEXT_IDEAS_8.md` / `RESEARCH_LOG.md`
Sec. 231, not an algorithm or candidate. It reproduces all six Codex fixture
statistics: exact `H/n` values agree at displayed precision (one 3-dp
double-rounding discrepancy on F5, documented below), and all six largest
buckets match. On the six fixtures plus 22 additional prime-order curves
(10 structured curves up to `n=250091` and 12 seeded random small-field
curves), `H/n` stays near `2` (`1.8768..2.0254`, mean `1.9870` over all 28),
the largest bucket stays `5..8`, and the top-`ceil(n^(2/3))` mass fraction
decreases from about `0.25` at `n~2.1e3` to `0.068` at `n~2.5e5`. The
marginal-preserving random-permutation controls have mean `H/n~2.000` and
show no systematic excess or deficit of the observed energy. The planted
`X_k=k` control gives the exact extreme `H=(n-1)^2`. Generator changes
`G'=[u]G` only permute slope buckets by a unit (`b'_s=b_{us}`), leaving all
reported statistics invariant. **Small `H` alone supplies no algorithm, and no
`O(n^(1/3))` or ECDLP claim is made.** Finite evidence is consistent with
`H~2n` but cannot prove an asymptotic law or rule out other families.

## 1. Formalization, bounds and distinction from additive residual energy

Let `E/F_p` be a nonsingular short Weierstrass curve `y^2=x^3+a x+b` over a
prime field, with prime group order `n=#E(F_p)` and `n!=p` (ordinary,
non-anomalous). Let `G in E(F_p)` be nonzero; since `n` is prime,
`E(F_p)=<G>` and `k -> [k]G` is an isomorphism from additive `F_n` to
`E(F_p)`. For `k in F_n`, let `tilde{x}_k in {0,...,p-1}` be the canonical
integer lift of `x([k]G) in F_p`, and define

```
X_k = tilde{x}_k mod n  in F_n,
D   = { k in F_n^* : X_k != 0 },       N = |D|,
b_s = #{ k in D : k == s X_k (mod n) },   s in F_n,
H   = sum_{s in F_n} b_s^2.
```

Since `x` on affine short Weierstrass has no finite poles, the only undefined
case is `k=0` (`[0]G=O`, point at infinity), which is omitted. All `k` with
`X_k=0` are also omitted. For `k in D`, `X_k` is a unit in `F_n`, so
`s = k X_k^{-1} mod n` is unique; hence `b_0=0`, `sum_s b_s=N`, and

```
H = N + #{(k,l) in D^2 : k != l, k X_l == l X_k (mod n)}.
```

Because `x(-P)=x(P)`, one has `X_{n-k}=X_k` exactly (including canonical
lifts), so `k in D iff n-k in D`, `N` is even, and the slope of `n-k` is
`-s`, giving exact bucket symmetry

```
b_s = b_{-s}   for all s in F_n.
```

The omitted count from all `n` scalar values is

```
n - N = 1 + 2c,
```

where the `1` is `k=0` and `2c` counts the `k in {1,...,n-1}` with `X_k=0`.
Here `c` is the number of multiples of `n` in `[0,p-1]` that occur as affine
`x`-coordinates of `E(F_p)`. Because `n` is odd prime, `E(F_p)` has no
2-torsion/y=0 point; each such `x` yields two points `+-[k]G`. For `p<n` only
`x=0` can contribute; for `p>n` the candidates are `0,n,2n,...<=p-1`.
The script verifies this independent `c`-formula against the actual omitted
lifts and checks `n-N` accordingly.

### Coverage bound and success ceiling

For any slope set `S subset F_n` of size `M`, let
`B_s={k in D: s=k X_k^{-1}}` and `K=|union_{s in S} B_s|`. By the union bound
and Cauchy-Schwarz,

```
K <= sum_{s in S} b_s <= sqrt(M * sum_{s in S} b_s^2) <= sqrt(M H).   (1)
```

The same bound holds for the sum of the `M` largest buckets (top-`M` mass).
Consequently, if `M = n^(2/3+o(1))` and `H=O(n^(4/3-epsilon))`, then
`K/n <= n^{-epsilon/2+o(1)}`; this excludes another coordinate-dependent
collision class even with an omniscient choice of the best `M` slopes.

For a hypothetical restricted algorithm producing at most `M=T^2+1` distinct
slope outcomes/candidates, apart from `O(1)` trivial or excluded scalars its
successful target labels lie in the union of at most `T^2+1` buckets, so by
(1) at most `sqrt((T^2+1)H)` scalar classes are covered. For uniform target
scalar this gives the ceiling

```
P_success <= O(1/n) + sqrt((T^2+1) H) / n.                             (2)
```

Thus if also `T^2+1 <= n^(2/3+o(1))`, the conjectured `H` bound would make the
success probability `n^{-epsilon/2+o(1)}`. This is an omniscient ceiling on
what any such slope-outcome family can cover, not an algorithm.

### Diagnostic cost (excluded as solver preprocessing)

Enumerating the orbit `k=1,...,n-1` takes `n-1` group additions; building
`b_s`/inverses and explicitly sorting the histogram costs `O(p+n log n)`
time and `O(p+n)` space (Hasse gives `p=Theta(n)` for these prime-order
curves; the script's extra exact character-sum order check is `O(p)` and is
only verification). This **exhaustive diagnostic is excluded as solver
preprocessing**: it traverses the full scalar orbit and constructs a
size-`n` scalar-to-slope table/histogram, exactly what a sublinear solver
cannot do. It also makes no advantage claim over generic `O(sqrt n)` search.

### Difference from additive parallel-line residual energy

The earlier `ORBIT_POLE_COLLISION_ENERGY_*` / `RESIDUAL_COLLISION_SEARCH_*`
programme studies residual maps such as
`R(P_k)=[k - tilde{f}(P_k)]G` for a low-degree rational function `f`. There a
collision `R(P_k)=R(P_l)` with `h=l-k mod n` is the additive difference
condition

```
tilde{f}(P_l) - tilde{f}(P_k) == l - k (mod n):
```

in the `(k, tilde{f}(P_k))` plane, equal residuals mean pairs lying on
**parallel lines of slope 1** (different intercepts). Summing over lags `h`
reduces the count to rational roots of `f(P+[h]G)-f(P)-c`, whose pole degree
is `<=2D`, yielding the additive bound `C=O(D n)` (`C=O(n^{4/3})` at
`D~n^{1/3}`) and, for fixed degree, a trivial collision ceiling.

The ratio energy here instead counts `k X_l == l X_k (mod n)`, a **mixed
modulus determinant congruence** `k X_l - l X_k == 0 mod n`: points `(k,X_k)`
are **collinear with the origin**, i.e. lie on lines through a common origin
with varying slopes `s` (`k == s X_k mod n`). The existing additive
difference/pole-counting argument does not transfer: putting `l=k+h` gives
`(k+h)X_k - k X_{k+h} == 0 mod n`, where the coefficient `k` itself remains
present in the congruence and the canonical lift modulo `p` is mixed with the
scalar modulus `n`. There is no fixed univariate rational function
`f(P+[h]G)-f(P)-c` independent of the scalar label `k` (recovering `k` from a
point is the ECDLP, and a hidden coordinate-to-scalar table is forbidden).
The structural symmetry `b_s=b_{-s}` is also special to the `x`-coordinate
ratio setup.

## 2. Independent verification of the six Codex fixtures

For each fixture, `a` and `G` are given; `b` is then **uniquely forced** by
requiring `G` on `y^2=x^3+a x+b`:

```
b = (G_y^2 - G_x^3 - a G_x) mod p.
```

This yields `b = [6, 38, 1, 7, 7, 7]` for F1..F6, with no search ambiguity.
For each resulting curve the script independently verifies: `p` prime, `n`
prime, `n!=p`, nonsingularity, `G` on the curve, exact `#E(F_p)=n` by the
quadratic-character sum (using a full `F_p` quadratic-residue table), `G` has
order `n` (`[n]G=O`, `n` prime), every enumerated orbit point lies on the
curve, and adding `G` after `k=n-1` returns `O` (orbit closure). All checks
pass.

Exact fixture values:

| lbl | p | n | rel | a | b | N | omit total (X0 pts) | H | H/n (exact) | max b | M=ceil(n^(2/3)) | top-M mass | top-M/n | top-M/sqrt(MH) |
|---|---:|---:|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| F1 | 2089 | 2153 | p<n | 1 | 6 | 2150 | 3 (2) | 4246 | 1.972132 | 6 | 167 | 539 | 0.250348 | 0.640089 |
| F2 | 8209 | 8111 | p>n | 1 | 38 | 8108 | 3 (2) | 15956 | 1.967205 | 6 | 404 | 1366 | 0.168413 | 0.538019 |
| F3 | 32803 | 32533 | p>n | 1 | 1 | 32528 | 5 (4) | 65256 | 2.005840 | 8 | 1020 | 3848 | 0.118280 | 0.471655 |
| F4 | 2089 | 2143 | p<n | 0 | 7 | 2142 | 1 (0) | 4022 | 1.876808 | 5 | 167 | 504 | 0.235184 | 0.614966 |
| F5 | 8209 | 8293 | p<n | 0 | 7 | 8292 | 1 (0) | 16756 | 2.020499 | 6 | 410 | 1440 | 0.173640 | 0.549396 |
| F6 | 32803 | 32497 | p>n | 0 | 7 | 32494 | 3 (2) | 65106 | 2.003446 | 6 | 1019 | 3805 | 0.117088 | 0.467151 |

Multiples of `n` that occur as `x`-lifts (hence the `X_k=0` omissions):
`F1 [0]`, `F2 [0]`, `F3 [0,32533]`, `F4 []`, `F5 []`, `F6 [32497]`.
So `omit total = n-N = 1 + 2*len(mult_lifts)`: F1 3, F2 3, F3 5, F4 1,
F5 1, F6 3, exactly matching `N`.

**Diff versus Codex table.** Codex (`CODEX_NEXT_IDEAS_8.md`, Sec. 3 Rank 1)
prints `(H/n, largest bucket)` = `(1.972,6)`, `(1.967,6)`, `(2.006,8)`,
`(1.877,5)`, `(2.021,6)`, `(2.003,6)`. Our exact `H/n` values differ from
those displayed numbers by `+0.000132, +0.000205, -0.000160, -0.000192,
-0.000501, +0.000446`, respectively; all six largest buckets are **exact
matches**. Five of six agree after standard 3-dp rounding. The single
exception F5 has exact `16756/8293 = 2.020499...`, which rounds to `2.020` at
3 dp, whereas Codex prints `2.021` (difference `-0.000501`, consistent with a
double-rounding `2.0205 -> 2.021`); the exact `H=16756` and `n=8293` are
verified by independent enumeration.

## 3. Controls

### 3.1 Random permutation of `X` values with same marginal

For each curve, the script randomly permutes the multiset of nonzero `X`
values among the half-domain labels (equivalently among `+-` pairs), keeping
the exact full-domain marginal multiset and the exact structural symmetry
`X_{n-k}=X_k`. This is the appropriate null for the multiplicative relation
`s=k/X_k`: it preserves both the marginal law of `X` and the universal
negation symmetry, while destroying the arithmetic pairing of `k` with its
coordinate. With `B=99` independent shuffles per curve (deterministic seed
`20261216`), the control mean `H/n` is near `2` on every row, as expected for
`N` balls in `n-1` nonzero buckets (`E[H]=N+N(N-1)/(n-1)~2n`).

| lbl | ctrl mean H/n | sd(H) | z(H) | ctrl mean max b (range) |
|---|---:|---:|---:|---:|
| F1 | 2.0047 | 79.54 | -0.880 | 5.646 (4..8) |
| F2 | 2.0011 | 210.42 | -1.307 | 6.263 (5..8) |
| F3 | 2.0005 | 302.63 | +0.579 | 6.899 (6..9) |
| F4 | 2.0017 | 94.17 | -2.843 | 5.535 (4..7) |
| F5 | 2.0015 | 171.30 | +0.920 | 6.263 (5..8) |
| F6 | 1.9996 | 346.66 | +0.361 | 6.929 (6..10) |

F4 is the largest fixture deviation (`H/n=1.8768`, `z=-2.84`); across all 16
structured rows the mean `z(H)` is `-0.026` with range `[-2.84,+2.22]`, and
observed `H` is below the control mean on `9/16` structured rows and `15/28`
rows including random small curves (mean `z=-0.167`). There is no systematic
energy **excess** over the same-marginal random-shuffle baseline; the finite
`z` values are consistent with ordinary sampling fluctuations, though `B=99`
and the curve count are small.

### 3.2 Planted positive control `X_k=k`

For synthetic rows `X_k=k (mod n)` on `k=1,...,n-1`, every `k` has slope
`s=k/X_k=1`, so `b_1=n-1` and all other buckets are zero:

```
H = (n-1)^2,   max bucket = n-1,   top-M mass = n-1   (for any M>=1).
```

This exact identity was verified for `n=2153` (`H=4,631,104`, `H/n=2151.0`),
`n=32497` (`H=1,055,990,016`, `H/n=32495.0`), and `n=249607`
(`H=62,303,155,236`, `H/n=249605.0`), with `topM=n-1` and `topM^2<=M H`.
The planted row illustrates that the statistic can detect extreme
concentration; it is a combinatorial control, not an elliptic-curve orbit.

### 3.3 Generator changes `G'=[u]G`

Let `G'=[u]G` with `u in F_n^*`. Then `[k]G'=[uk]G`, so putting `j=uk mod n`
gives `X'_k=X_{uk}` and

```
slope'_k = k / X_{uk} = u^{-1} (uk / X_{uk}) = u^{-1} slope_{uk} (mod n).
```

Therefore `b'_s = b_{u s}`: changing the generator merely permutes the slope
buckets by the unit `u`, leaving the sorted bucket multiset, `H`, `max b`,
top-`M` mass and omitted count **exactly invariant**. This was checked by
full recomputation on all six fixtures for `u=2,3,5`, asserting
`b'_s==b_{us}` for every `s`, equality of sorted buckets, `H`, `max b`,
top-`M` and omitted totals. Since `E(F_p)` has prime order, every nonzero
point is a generator, so no generator choice can reduce the reported
statistics; only unit relabeling of slopes occurs.

## 4. Extension to additional prime-order curves

### 4.1 Structured additional curves (`a=1` and `j=0` controls)

Additional curves were found by deterministic small-`(a,b)` scans over primes
`p` with exact character-sum order counting, then re-verified in full at
runtime (primality, nonsingularity, `#E=n`, every orbit point on curve,
closure). `G` is the deterministic first affine point (smallest `x`, Tonelli
root) on each curve. Exact values (`B=99` controls):

| lbl | p | n | rel | a | b | N | omit (X0) | H | H/n | max b | M | top-M | top-M/n | ctrl H/n | z(H) |
|---|---:|---:|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| A1 | 40009 | 39901 | p>n | 1 | 12 | 39896 | 5 (4) | 79568 | 1.994135 | 6 | 1168 | 4416 | 0.110674 | 1.9979 | -0.403 |
| A2 | 40009 | 40111 | p<n | 1 | 46 | 40108 | 3 (2) | 81016 | 2.019795 | 7 | 1172 | 4504 | 0.112288 | 1.9987 | +2.223 |
| A3 | 100003 | 99707 | p>n | 1 | 5 | 99704 | 3 (2) | 199336 | 1.999218 | 7 | 2151 | 8741 | 0.087667 | 2.0010 | -0.258 |
| A4 | 100003 | 100363 | p<n | 1 | 25 | 100360 | 3 (2) | 201940 | 2.012096 | 7 | 2160 | 9022 | 0.089894 | 1.9996 | +2.017 |
| A5 | 250007 | 249607 | p>n | 1 | 49 | 249604 | 3 (2) | 500972 | 2.007043 | 8 | 3965 | 16928 | 0.067819 | 1.9997 | +1.569 |
| A6 | 250007 | 250091 | p<n | 1 | 90 | 250090 | 1 (0) | 499626 | 1.997777 | 8 | 3970 | 16982 | 0.067903 | 1.9999 | -0.529 |
| J1 | 55009 | 54541 | p>n | 0 | 7 | 54540 | 1 (0) | 108344 | 1.986469 | 7 | 1439 | 5525 | 0.101300 | 1.9998 | -1.704 |
| J2 | 55057 | 55243 | p<n | 0 | 10 | 55242 | 1 (0) | 110694 | 2.003765 | 8 | 1451 | 5665 | 0.102547 | 1.9993 | +0.571 |
| J3 | 140053 | 139939 | p>n | 0 | 5 | 139936 | 3 (2) | 279836 | 1.999700 | 7 | 2696 | 11358 | 0.081164 | 2.0005 | -0.137 |
| J4 | 140197 | 140893 | p<n | 0 | 6 | 140892 | 1 (0) | 281436 | 1.997516 | 8 | 2708 | 11406 | 0.080955 | 2.0007 | -0.585 |

Control mean max-bucket values on these rows lie in `6.909..7.970`, matching
the observed `6..8` scale.

### 4.2 Seeded random small-field curves

`generate_random_small_curves` uses seed `20261216 ^ 0x5A5A`, random prime
`p in [500,6000)`, random `(a,b)`, and keeps 12 curves with prime order
`n!=p`; all are re-verified exactly by the same full checks. Summary from the
12 rows in the output (individual rows are lines 117-128 of
`ratio_energy_output.txt`):

```
H/n: min=1.8896, mean=1.9811, max=2.0254
z(H): mean=-0.355, range [-1.55, +0.93]
max b: 5..7;  top-M/n: 0.1906..0.3122
```

Together with the structured rows, the full 28-curve table supports the same
`H~2n` finite-scale picture across `j=0`, `a=1`, `p<n`, `p>n` and random
small-field curves.

### 4.3 `p>n` canonical-lift reduction effect

For `p>n`, reducing the canonical lift modulo `n` is non-injective on the
`x`-lifts; the script records, per half-domain, how many canonical lifts are
`>= n` (`halfRed`) and how many duplicate `X mod n` values occur among
distinct half `x`-lifts beyond the exact `+-` pairing (`extraXdup`). It also
checks which multiples of `n` in `[0,p-1]` are `x`-lifts and hence cause
`X_k=0` omissions. On the 8 structured `p>n` rows:

| lbl | p | n | p-n | omit | X0 pts | multiples of n as x-lifts | halfRed | extraXdup | H/n | ctrl H/n |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| F2 | 8209 | 8111 | 98 | 3 | 2 | [0] | 47 | 19 | 1.9672 | 2.0011 |
| F3 | 32803 | 32533 | 270 | 5 | 4 | [0,32533] | 152 | 86 | 2.0058 | 2.0005 |
| F6 | 32803 | 32497 | 306 | 3 | 2 | [32497] | 129 | 59 | 2.0034 | 1.9996 |
| A1 | 40009 | 39901 | 108 | 5 | 4 | [0,39901] | 57 | 28 | 1.9941 | 1.9979 |
| A3 | 100003 | 99707 | 296 | 3 | 2 | [99707] | 148 | 74 | 1.9992 | 2.0010 |
| A5 | 250007 | 249607 | 400 | 3 | 2 | [0] | 202 | 96 | 2.0070 | 1.9997 |
| J1 | 55009 | 54541 | 468 | 1 | 0 | [] | 240 | 111 | 1.9865 | 1.9998 |
| J3 | 140053 | 139939 | 114 | 3 | 2 | [139939] | 53 | 28 | 1.9997 | 2.0005 |

Structured `p<n` rows (`8` rows): `extraXdup` is exactly `0` on all rows,
mean `H/n=1.9875`, mean `z(H)=+0.112`. Structured `p>n` rows (`8` rows):
mean `extraXdup=62.62`, mean `H/n=1.9954`, mean `z(H)=-0.163`. The omitted
counts (`1,3,5`) are fully explained by the `x`-lifts that are multiples of
`n`; the `p>n` reduction creates duplicate `X` residues but they are included
in the marginal-preserving permutation null, and no systematic energy shift
is visible (`H/n~2` on both sides). This is finite-sample evidence, not a
proof that reduction effects are asymptotically negligible.

### 4.4 Scaling fits (descriptive only)

Over the 16 structured rows (fixtures + A/J curves, `n=2143..250091`):

```
log(H/n) vs log n : slope = +0.0071, R^2 = 0.3734   (expected ~0 for H~2n)
log H    vs log n : slope = +1.0071, R^2 = 0.9999   (expected ~1 for H~2n)
log(topM/n) vs log n : slope = -0.2656, R^2 = 0.9981
H/n range: 1.8768..2.0205, mean 1.9915
z(H) mean=-0.026, range [-2.84,+2.22]; H below ctrl mean 9/16
max b range 5..8; ctrl mean max b 5.54..7.97
topM/n range 0.0678..0.2503; all topM^2 <= M H = True
```

Including the 12 random small curves (`m=28`), `log(H/n)` vs `log n` slope is
`+0.0049` (`R^2=0.2113`), mean `H/n=1.9870`, range `1.8768..2.0254`, mean
`z(H)=-0.167`, observed `H` below control mean `15/28`. Thus `H~2n` persists
with no detectable upward power-law trend; the observed energy sits at or
slightly below the single-marginal permutation baseline. The top-`M` mass
fraction decays roughly as a weak power (fitted exponent `-0.27`, slower than
`-1/3` because the extreme bucket threshold grows slowly with `n`), and the
Cauchy-Schwarz bound `topM <= sqrt(MH)` holds on every row. These are finite
fits over tiny `n` with `B=99`, not asymptotic theorems.

## 5. Cost, runtime and determinism

The full script performs exact order verification, 28 orbit traversals with
per-point curve-membership assertions and closure checks, generator-change
invariance tests (`6*3` extra orbit traversals on fixtures), planted controls,
and `99` random-permutation controls per curve. On the saved run:

```
internal runtime: 26.35 s; wall measured: 26.52 s; rows measured: 28;
control trials per row B=99; base seed: 20261216.
```

All non-timing output is deterministic for the fixed seed and curve list;
only the runtime line varies on rerun. The diagnostic's asymptotic cost is
`O(p+n log n)` time and `O(p+n)` space (exhaustive orbit + histogram sorting;
`p=Theta(n)` here), which is explicitly excluded as solver preprocessing.

## 6. Stopping rule and scope

This note is consistent with Codex's Rank-1 scope and stopping conditions.
The empirical diagnostics were small and fast, and the main mathematical
obstacle remains proving cancellation in the mixed-modulus determinant
congruence

```
k X_l - l X_k == 0 (mod n)
```

without assuming random scalar labels; the additive parallel-line root-count
machinery does not apply. **Small observed `H` alone is not an algorithm**:
there is no inexpensive advantageous slope-set construction or candidate
coverage mechanism here. The exhaustive `O(p+n log n)` diagnostic is excluded
as preprocessing, and no `O(n^(1/3))` or ECDLP claim is made. Per the Codex
stopping rule, stop if an argument requires an unproved randomness assumption
equivalent to the conclusion, exhaustive scalar-orbit enumeration, summing
over all dilations without a power saving, or a hidden coordinate-to-scalar
lookup table. The observed `H~2n` across these curves is compatible with the
stronger conjectural `n^{1+o(1)}` scale and does not falsify
`H=O(n^{4/3-epsilon})`; it is weak finite evidence only. F5's 3-dp
`2.021` vs exact `2.020499` discrepancy is a display/double-rounding caveat,
not a mismatch in the independently recomputed `H=16756`.
