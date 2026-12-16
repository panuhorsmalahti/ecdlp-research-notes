# Residual-collision energy search over low-degree rational/coordinate functions

Diagnostic code: `residual_collision_search.py` · deterministic output:
`residual_collision_search_output.txt` (seed `20261215`, runtime `28.89 s`
internal, wall `29.04 s`).  Existing workspace files were read only; new files
are this note and the two `residual_collision_search*` artifacts.

**Status / verdict.** This is a Direction-1 diagnostic follow-up to
`ORBIT_POLE_COLLISION_ENERGY_OPTION.md` (Codex `CODEX_NEXT_IDEAS_2.md`), not an
algorithm or candidate.  On `T101,T211,T1009` (and six independent small
control curves) an exact systematic search over low-degree affine/L(D)
functions, all nonconstant Mobius functions in `x`, exhaustive `y/(x-r)+c`
quotients, sampled line ratios `(a x+b)/(y-c)+c0`, random `L(D[O])` elements
through `D=10`, monomial powers, and `x([k]P), y([k]P)` multiplier coordinates
finds **no subpower collision excess and no material image compression**.
All exact `C/n` are constant-scale extreme values (`1.12–1.94` on the primary
curves; the smallest `n=107` and largest searched family has the largest value
`1.944`), matching random-map/permutation tails after accounting for family
size; `C/(nD)` tracks `~1/D` and decays with `D`; all values lie far below the
proved low-degree ceiling `C/(nD) <= O(1)` (`< 4` on these curves).  One raw
single-function permutation hit (`y([5]P)` on `T1009`, `C/n=1.133`,
`p_perm=0.004`) is calibrated by the all-`k` multiplier scan: `y([1009]P)` has
`C/n=1.256`, and the Bonferroni-over-`2(n-1)` value for the scan maximum is
`1.000`; it is not replicated on `T101/T211/controls` and is far below any
energy target (`C/(nD)=0.015`).  **Negative stopping for the tested low-degree
families.**  No `O(n^{1/3})` or ECDLP claim is made.

## 1. Residual map, exact counting, and proved constraint geometry

Let `E/F_p` be nonsingular short Weierstrass, `G` prime order `n != p`, and
`P_k=[k]G` for `k in Z/n`.  For a nonconstant rational function `f` over
`F_p(E)` with total pole degree `D` (over the algebraic closure) define

```
tilde(f(P)) in {0,...,p-1}       (canonical residue in F_p)
R(P_k) = [k - tilde(f(P_k))] G    (scalar reduced mod n)
```

On the domain `Omega = {k in Z/n : f(P_k) finite}`, `N=|Omega| <= n`, let
`F_k=tilde(f(P_k))`.  For distinct `k,l in Omega`, put `h=(l-k) mod n in
{1,...,n-1}`.  Then

```
R(P_k)=R(P_l)  <=>  F_l - F_k = c  for some c in C(h),
C(h) = { c in [-(p-1),p-1] : c == h (mod n) },   |C(h)| <= Q,
Q = floor(2(p-1)/n)+1.                       (1)
```

This is the constraint geometry `f(P_l)-f(P_k) == k_l-k_k (mod n)` with the
integer canonical-lift branch.  For each `c in C(h)` put
`G_{h,c}(P)=f(P+[h]G)-f(P)-c` (viewing `c` in `F_p`).  If `p != n` and
`D < 2n`, none of these functions is identically zero: for `c != 0 mod p`
iterating translation by `[h]G` `n` times gives `n c=0` in `F_p`, impossible;
if `c == 0 mod p`, `f` would be invariant under a free order-`n` translation,
forcing `D = n deg(g) >= 2n` via the quotient isogeny `E -> E/<[h]G>` (no
degree-1 map from genus 1 to `P^1`).  A nonzero rational function on genus 1
has at most its pole degree `<=2D` distinct zeros, hence for every `h`:

```
z_h = #{k in Omega : k+h in Omega, R(P_k)=R(P_{k+h})}
    <= sum_{c in C(h)} #{k : G_{h,c}(P_k)=0} <= 2 D |C(h)| <= 2 D Q.
```

Therefore, with `C = #{(k,l) in Omega^2 : k != l, R(P_k)=R(P_l)}
 = sum_b b(b-1) = sum_{h=1}^{n-1} z_h`,

```
C <= 2 D Q (n-1),       C/(nD) <= 2 Q (n-1)/n = O(1).       (2)
```

On all three primary curves `Q=2`, so the proved ceiling is
`C/(nD) < 3.963, 3.982, 3.996` for `T101,T211,T1009` respectively.  Further
consequences for any bucket decomposition:

```
max bucket b:  b(b-1) <= C <= 2 D Q (n-1)
               => b <= (1 + sqrt(1 + 8 D Q (n-1)))/2 = O(sqrt(Dn)),
#residual images M >= N^2 / (C+N) >= N^2 / (2DQ(n-1)+N),
               so M = Omega(n/D) for N=Theta(n), Q=O(1).      (3)
```

Thus a fixed low-degree function (`D=O(1)`) has `C=O(Dn)`, `C/(nD)=O(1)`
ceiling but random-scale typical `C/n ~ 1`, `C/(nD) ~ 1/D`; it cannot produce
`C = Omega(n^{4/3})` unless `D` grows at least `Omega(n^{1/3})`.  Even at
`D=n^{1/3}`, reaching the `C/(nD)=Theta(1)` ceiling requires a constant
fraction of the `2D` zeros of a constant fraction of the `~2n` branch
functions `G_{h,c}` to land on rational collision points simultaneously.
There is no algebraic mechanism in these low-degree coordinate families for
such saturation; it would mean the translated-difference equations encode the
scalar labels systematically, which is essentially the original hard problem.
Image compression is bounded by (3): for fixed `D` the image has at least
`c n/D` values, not a constant fraction or exponential compression; max-bucket
growth is at most `O(sqrt(Dn))` combinatorially, and in the data is only
`5–10` on the primary curves (random-map scale).

**Exhaustive constant-term sweep (proved exact).**  For a fixed base function
`g`, all `p` shifts `f_c=g+c` (`c in F_p`) can be evaluated in `O(N+p)` rather
than `O(Np)`: since the common `-c mod n` shift does not affect collisions,
only the binary wrap state `1_{g_k+c >= p}` in the canonical lift matters; as
`c` increases, labels enter the wrapped set once at `c=p-g_k`, and `C(c)` is
updated from counts of `z_k=(k-g_k) mod n` in the wrapped/unwrapped sets with
the fixed offset `p mod n`.  `sweep_best` was checked against brute force on
120 random small `(p,n,domain,g)` instances (all pass); every reported best
`C` is independently re-evaluated by exact `Counter` bucketing and asserted.

## 2. Searched families, exact coverage, and cost accounting

For every function, `C = sum_b b(b-1)` is exact on all known-label orbit points
`Omega`; bucket histogram, `maxb`, image size `|Im R|`, `C/n`, `C/(nD)` and
`C_perm` (shuffling the function-value array among the fixed domain labels,
`B=999` on primary, `B=399` on controls) are recorded.

Primary exhaustive / sampled families (`T101 / T211 / T1009`):

* **`L(2[O])` `a x+b`**: exhaustive over all `p(p-1)` nonconstant functions
  via `p-1` sweeps of all `b`: `10,100 / 44,310 / 1,017,072` functions.
* **`L(3[O])` `a x+b y+c`**: exhaustive on `T101` (`1,030,200` functions) and
  `T211` (`9,393,720` functions); on `T1009` 2,500 sampled nonzero `(a,b)`
  bases with all `c` swept (`2,522,500` functions; not exhaustive over the
  `p^2` bases).
* **Mobius in `x`** `(a x+b)/(c x+d)`: all nonconstant functions with
  denominator normalized `c=1`, i.e. `r in F_p, lam in F_p^*, c0 in F_p`
  (`f=c0+lam*h_r`, `h_r=x/(x-r)` for `r!=0` and `1/x` for `r=0`), exact
  exhaustive on `T101/T211` (`1,020,100 / 9,349,410` functions; the affine
  `c=0` slice is `L(2)`); on `T1009` 1,500 sampled `(r,lam)` bases with all
  `c0` swept (`1,513,500` functions).  `O` value included; rational poles
  excluded; degree `D=2`.
* **`y/(x-r)+c`**: exhaustive all `r,c in F_p^2` on all three curves
  (`10,201 / 44,521 / 1,018,081` functions); `D=3`, or `D=2` when `r` is an
  `x`-coordinate of a rational 2-torsion point (basepoint/pole handled as a
  pole, matching the simplified function).
* **line ratios `(a x+b)/(y-c)+c0`**: sampled base `(a,b,c)` with all `c0`
  swept (`250 / 250 / 400` bases, `x p` functions); bases with rational
  common zero of numerator/denominator skipped; `D=3` for accepted bases;
  `O` included.
* **Random `L(D[O])`** for `D in {4,5,6,8,10}`: canonical basis monomials of
  unique pole orders `2..D` (`x^i` for even order, `x^i y` for odd), sampled
  nonconstant coefficients (`120/120/100` bases per `D`; top coefficient
  nonzero so exact `D`) with all constant terms swept.
* **Monomial powers**: `lam*x^d+c` for `d=2..floor(n^{1/3})` (`d=1` is `L2`)
  exhaustive over all `lam in F_p^*, c in F_p` (`D=2d`); `lam*y*x^i+c` for
  `i=0..3` exhaustive similarly (`D=2i+3`).  On `T1009` this is `9` and `4`
  full `(lam,c)` grids, each about `1.02M` functions.
* **Multiplier coordinates**: pure `x([k]P), y([k]P)` for `k=1..6` (`D=2k^2`,
  `3k^2`); exhaustive `a x([k]P)+b` for `k=2..5` (all `a,b`, `~1.02M`
  functions per `k` on `T1009`); sampled `a x([k]P)+b y([k]P)+c` (`25` bases
  per `k=2..4` with all `c` swept); plus an **all-`k` pure scan**
  `k=1..n-1` for calibration (diagnostic; for large `k` `D>=2n`, so the
  nonvanishing proof (2) is not asserted for those single orbit functions,
  only their finite collision counts are compared).

**Controls.**  Six independent small curves `E11_13,E13_19,E17_11 (n<p),
E17_23,E19_23,E23_31` were validated and searched with exhaustive `L2,L3`,
Mobius, `y/(x-r)+c`, sampled line ratios/L(D), exhaustive monomial powers,
and small-`k` multiplier families.  **Orbit-pole controls**
`f=y H'(x)/H(x)` at target `M=max(2,floor(n^{1/3}))` were recomputed on the
three primary curves and reproduce the prior values (`T101: C=106`,
`T211: 208`, `T1009: 932`).

**Cost accounting / hidden preprocessing.**  All evaluations enumerate the
full known-label orbit and evaluate every candidate on it; the sweep merely
removes the `p` factor for constant shifts and still costs
`O(M_base (N+p))` field operations (`M_base` up to tens of thousands; total
functions scanned up to `~1e7` on `T211`, `~3e7` across primary rows).
The script uses all scalar labels to compute exhaustive histograms and to
select the best coefficient vector; it therefore **fails** the algorithmic
gate `C_build <= n^{1/3+o(1)}`, `C_eval=n^{o(1)}` and contains no hidden
label-free construction.  No candidate algorithm is proposed; no known-label
preprocessing is claimed as an attack.  The only positive computational trick
is the exact `O(N+p)` constant-sweep, which is diagnostic.

## 3. Key measurements

### 3.1 Primary summary (exact known-label diagnostics)

`max C/n` and `max tracked C/(nD)` are over all searched rows including
best-C and family-max-normalized functions; `p_perm` is the raw single-best
permutation value with resolution floor `1/1000`; `p_bonf` multiplies by the
number of functions evaluated in that row (conservative, correlated within
constant sweeps).  `Q=2` on all three curves; proved ceiling `C/(nD)<4`.

| curve | p | n | rows | max `C/n` (family, D) | max tracked `C/(nD)` (family, D) | orbit-pole `C/n`, `C/(nD)` | rows with `p_bonf<=.01` |
|---|---:|---:|---:|---|---|---|---:|
| T101 | 101 | 107 | 36 | 1.944 (L3 exhaustive, D=3) | 0.8692 (Mobius, D=2) | 0.991, 0.1981 | 0 |
| T211 | 211 | 227 | 38 | 1.551 (L3 exhaustive, D=3) | 0.7533 (Mobius, D=2) | 0.916, 0.1309 | 0 |
| T1009 | 1009 | 1013 | 42 | 1.268 (power `y x^3+c`, D=9) | 0.6012 (Mobius, D=2) | 0.920, 0.0836 | 1 nominal (`y([5]P)`) |

Selected exact rows at target degree `D~n^{1/3}` / higher `D`:

| curve / family | D | C | `C/n` | `C/(nD)` | maxb | image/N |
|---|---:|---:|---:|---:|---:|---:|
| T101 `L(4)` sampled + all c | 4 | 156 | 1.458 | 0.3645 | 7 | 59/106 |
| T101 `L(10)` sampled + all c | 10 | 154 | 1.439 | 0.1439 | 6 | 60/106 |
| T211 `L(6)` sampled + all c | 6 | 308 | 1.357 | 0.2261 | 5 | 129/226 |
| T211 `L(10)` sampled + all c | 10 | 312 | 1.374 | 0.1374 | 9 | 134/226 |
| T1009 `L(10)` sampled + all c | 10 | 1194 | 1.179 | 0.1179 | 7 | 617/1012 |
| T1009 `x^10` exhaustive `lam,c` | 20 | 1174 | 1.159 | 0.0579 | 6 | 609/1012 |
| T1009 `y x^3` exhaustive `lam,c` | 9 | 1284 | 1.268 | 0.1408 | 8 | 607/1012 |
| T1009 Mobius sampled + all c | 2 | 1218 | 1.202 | 0.6012 | 6 | 605/1013 |
| T1009 `y/(x-r)` exhaustive | 3 | 1258 | 1.242 | 0.4140 | 6 | 596/1010 |

For `L(D)` random bases the full `D=4,5,6,8,10` trajectories of `C/(nD)` are:

```
T101 : 0.3645, 0.2953, 0.2555, 0.1963, 0.1439   (C/n 1.46,1.48,1.53,1.57,1.44)
T211 : 0.3811, 0.2714, 0.2261, 0.1674, 0.1374   (C/n 1.52,1.36,1.36,1.34,1.37)
T1009: 0.2966, 0.2310, 0.1882, 0.1441, 0.1179   (C/n 1.19,1.16,1.13,1.15,1.18)
```

Thus `D * C/(nD) = C/n` stays flat near `1.1–1.6`; `C/(nD)` decays like
`~1/D`, not a positive constant or subpower floor.  Max buckets are `5–10`
(random-map scale), and image sizes are `~0.49–0.61 N`, near the random-map
image fraction `1-e^{-1} ~ 0.632`; no image compression beyond ordinary
collision fluctuation.  Exhaustive `L3/Mobius` maxima on `T101/T211` have
`p_perm` at the `1/1000` floor and `p_bonf=1.000`; their `C/n~1.5–1.9` is the
expected extreme over `1e6–1e7` random-map draws (e.g. for the T101 best L3
value `C=208` on the best function's own value multiset, 100,000 permutations
gave mean `104.0`, max `194`; an independent batch of 20,000 random L3
functions had max `198`; the exhaustive family of `1.03M` functions reaches
`208`).  These are known-label selection maxima, not signal.

### 3.2 Nominal single-function hit and all-`k` calibration

On `T1009`, pure `f=y([5]P)` has `C=1148`, `C/n=1.133`, `C/(nD)=0.0151`,
`D=75`, `p_perm=0.0040`.  The all-`k` pure multiplier scan finds:

```
T101 : x max C/n=1.364 (k=44); y max C/n=1.570 (k=45), p_bonf over 2(n-1)=0.212
T211 : x max C/n=1.286 (k=11); y max C/n=1.392 (k=195), p_bonf over 2(n-1)=0.452
T1009: x max C/n=1.131 (k=159); y max C/n=1.256 (k=1009), p_bonf over 2(n-1)=1.000;
       y([5]P) C/n=1.133 is below this 1.256 maximum
```

So `y([5]P)` is one of many multiplier permutations of the same `y`-coordinate
multiset; it is not an anomaly, does not replicate across curves, and is not a
high-energy function (`C/(nD)=0.015`, `maxb=5`).  No other primary row has
`p_bonf<=0.01`.

### 3.3 Control curves

All six small control curves (`p=11..23`, `n=11..31`) satisfy the same
qualitative behavior across exhaustive `L2,L3`, Mobius, `y/(x-r)+c`, sampled
line ratios/L(D), monomials, and small-`k` multipliers.  On these tiny curves
raw exhaustive maxima are larger (`C/n ~ 1.7–2.7`, `C/(nD)` up to `~1.13`,
both still below the corresponding proved ceiling `2Q(n-1)/n`, with `Q=3`
when `n<p`, e.g. `E17_11`), exactly because `n` is tiny and `10^2–10^4`
functions were searched; all are within permutation/Bonferroni controls
(`p_bonf` mostly `1.000`, no systematic family excess).  The `n<p` case
`E17_11` and the `n>p` controls (`E11_13,E13_19,E17_23,E19_23,E23_31`) all
pass the same exact counting and show no structural family difference.

## 4. Proved vs empirical vs open; stopping verdict

**Proved (under smooth `E/F_p`, prime-order `n!=p`, nonconstant `f`, `D<2n`,
over the algebraic closure).**
1. Collision equivalence (1); nonzero translated branch functions `G_{h,c}`;
   pole-degree zero bound yields `z_h <= 2D |C(h)| <= 2DQ` and
   `C <= 2DQ(n-1)`, `C/(nD) <= 2Q(n-1)/n = O(1)`; bucket and image bounds (3).
   On primary curves `Q=2`, so `C/(nD)<4`.
2. Consequently any fixed low-degree family has `C=O(Dn)` and cannot yield
   `n^{4/3}` unless `D=Omega(n^{1/3})`; at `D=n^{1/3}` ceiling saturation would
   require a constant fraction of all branch zeros `f(P+[h]G)-f(P)=c` to be
   rational collisions simultaneously, a very strong algebraic condition not
   met by any searched family.
3. Exact `O(N+p)` constant-term sweep identity and verification; all reported
   counts are exact finite orbit enumerations with asserted self-consistency.

**Empirical (finite exact diagnostics, known-label; primary and 6 controls).**
1. On `T101,T211,T1009` no low-degree family shows statistical excess beyond
   its search-size/permutation null; family-max `C/n` is constant-scale
   (`1.12–1.94`, decreasing with `n` and with search size), `C/(nD)` decays as
   `~1/D` (table in §3.1), max buckets `5–10`, images `~0.5–0.6 N`, and all
   values are far below the proved `C/(nD)<4` ceiling.
2. Exhaustive `L2`, `L3`, Mobius, `y/(x-r)+c` and full `(lam,c)` monomial
   grids on the primary curves, plus exhaustive low-degree families on six
   controls, find no anomalous family; the single nominal `T1009 y([5]P)` hit
   is explained by the all-`k` multiplier scan (`C/n=1.133 < 1.256`,
   family-adjusted `p=1.000`).
3. Orbit-pole controls reproduce prior values and remain random-scale
   (`T101/T211/T1009 C/n = 0.991/0.916/0.920`).

**Open / not proved.**  Whether some *different* explicit rational function of
degree `D=n^{1/3}` (not in the tested low-degree/L(D)/Mobius/simple-quotient/
small-multiplier families) can saturate a positive fraction of branch-function
zeros and reach `C=Theta(Dn)=Theta(n^{4/3})`, or whether a global algebraic
obstruction bounds saturation below that; and whether any such function could
be constructed and batch-evaluated within `n^{1/3+o(1)}`/`n^{o(1)}` cost
without known-label preprocessing.  The finite searches are not a proof of
impossibility for all rational functions; they are a negative stopping result
for the tested low-degree families.

**Stopping verdict.**  For the tested low-degree and simple-quotient families,
normalized collision energy decays at the random-control rate `~1/D`, raw
`C/n` stays at constant-scale random-extreme values, and permutation/search-
size controls find no excess; abandon these families as collision-energy
candidates.  No `O(n^{1/3})`, cube-root, or ordinary prime-field ECDLP claim is
made.

## 5. Files and reproducibility

* `residual_collision_search.py` -- self-contained diagnostic script
  (`python residual_collision_search.py`; ~29 s, deterministic seed
  `20261215`).
* `residual_collision_search_output.txt` -- UTF-8 captured output (383 lines,
  all tables, controls, and summary).
* `RESIDUAL_COLLISION_SEARCH_OPTION.md` -- this note.

Existing workspace files were not modified.

## Audit note (`RESIDUAL_COLLISION_SEARCH_AUDIT.md`)

Core math/exact sweep/primary measurements/L(D) decay/orbit-pole/determinism
verified; rerun30.17s wall all non-timing lines identical; negative stopping
supported/no O(n^(1/3)). Corrections:
- y([1009]P) calibration wrong: p_bonf=1.000 Monte-Carlo floor artifact. Rerun
  B=100,000 permutations: C=1272 has0 exceedances (null max1238), p~1e-5,
  Bonferroni over2024 ~0.020 not1.000. Still outside D<2n theorem
  (D=3*1009^2), negligible C/(nD).
- y([5]P) nonanomaly holds empirically (rank15/1012 all-k y scan, z2.20), not
  via invalid k=1009 p_bonf; finer null p~0.0020 vs0.004 at B999.
- Bonferroni saturation: large sweeps p_bonf=1.000 whenever p_perm hits floor;
  cannot read as no-effect evidence. Control bestLD undercounts five-D
  selection by factor5.
- Ranges: primary non-pure maxb5..11 (T101 yx2=11) not5..10; image fractions
  ~0.49-0.62 non-pure up to0.698 incl pure multipliers; no image-null test.
- T1009 L3 "sampled" bases deterministic structured slice b in{0,1,2},a<=833
  not random sample.
- Controls: undisclosed p_bonf=0.010 rows E11_13 y([4]P), E23_31 y([1]P);
  max control C/n=3.273 not1.7-2.7; some control multiplier rows D>=2n; k=5
  never tested on controls.
- Auxiliary numbers max194,198 not in script/output; replications max188/206
  conclusion unchanged. Cost sum~46M functions not~3e7.
