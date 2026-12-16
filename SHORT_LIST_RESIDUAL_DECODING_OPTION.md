# Short-list residual decoding (Codex priority 3): cost accounting, contiguous/polynomial tests, controls and verdict

Code: `short_list_residual_toy.py` · output:
`short_list_residual_output.txt` (exact arithmetic/full-orbit diagnostics;
runtime 14.4 s on this machine). Existing workspace files were not modified.

**Status / verdict.** This is a diagnostic/option note, **not an algorithm or
candidate**. The decoder/cost reduction is elementary and proved: if a public
feature `v(P) in Z/n` and public set `S` of `M` scalars capture
`K = |{k : k - v([k]G) in S}|` residue classes, then with a table of `[s]G`
(`s in S`) the DLP of a randomized target `Q+[a]G` is recovered in
`\tilde O(M + n/K)` expected time and space (plus evaluation of `v`).
At `M=n^{1/3}` and `K=n^{2/3-o(1)}` this is `n^{1/3+o(1)}`, but **no such
public `(v,S)` was found**. On seven ordinary prime-field fixtures
(`n=107` to `65003`), with `M=ceil(n^{1/3})`, `S={0,...,M-1}`:

* the direct coordinate feature `v=x_lift mod n` captures `K ~ M`
  (random baseline), with sign-pair control `p=0.09..0.96`;
* the degree-`M-1` polynomial interpolating the `M` public block-start
  anchors `iM` captures only its `M` forced anchors plus background
  (`K~2M`); held-out hits in the `M^2` anchored window are `0..4`
  (sum 9) against target `sum M^2=2526`, indistinguishable from controls
  (individual nominal `p=0.02` at T16 with 4 hits vs target 1640, one
  nominal value among many tests);
* an oracle top-`M` residual set learned from all labels is still far below
  `M^2` (largest fixture: 255 vs 1681 for `x`, 278 vs 1681 for the
  polynomial) and requires hidden full-orbit preprocessing.

The stopping rule (only anchors/background hits, no excess over shuffled
sign-pair controls) is triggered for this family. The existence of any public
`(v,S)` with `K ~ n^{2/3}` remains open; **no `O(n^{1/3})` or ECDLP claim is
made.**

## 1. Decoder and proved cost accounting

Let `E/F_p` have prime order `n`, generator `G`, `P_k=[k]G`, and let
`v: E(F_p)\{O} -> Z/n` be a public feature evaluable from coordinates.
Fix a public set `S subset Z/n` of size `M` and define

```
A_S = { k in {1,...,n-1} : k - v(P_k) mod n in S },     K = |A_S|.
```

**Decoder.** Precompute the table `T = {([s]G -> s) : s in S}` using `M-1`
sequential additions (`O(M)` group ops, `O(M)` space). For target
`Q=[x]G`, sample uniform `a in Z/n`, set `T_a = Q + [a]G = [x+a]G`.
If `k=x+a` lies in `A_S` with `s = k - v(T_a) in S`, then

```
R = T_a - [v(T_a)]G = [k - v(T_a)]G = [s]G
```

is in the table; retrieve `s`, output `x* = v(T_a) + s - a mod n`, and
verify `[x*]G = Q`. Conversely, any table hit forces `k-v=s mod n` because
`ord(G)=n`, so `x* = k-v+s-a = k-a = x mod n`; lookup success is exact
(no false positives on a verified hit).

**Cost.** For uniform `a`, `k=x+a` is uniform in `Z/n`, so one trial hits
with probability `K/n`; expected trials are `n/K` (and
`Pr[no hit in t trials] <= exp(-tK/n)`). One trial costs one scalar
multiplication `[v]G` (`O(log n)` group ops), a table lookup and evaluation
of `v`. If `v` is evaluated on a batch of `B` randomized targets:

```
T = \tilde O( M + C_v(B) + (n/K) ),        B ~ n/K,
S = \tilde O( M + B )     (or O(M) sequential; B=1).
```

For `v(P)=x(P)_lift mod n`, `C_v(B)=O(B)`. For a polynomial
`v(P)=P(x(P)_lift mod n)` over `F_n` of degree `d`, **batch multipoint
evaluation** of `P` at `B` points costs `\tilde O(d+B)` field operations, so
`T=\tilde O(M+d+n/K)`; naive per-target evaluation `O(d)` gives
`O(d n/K)` and is **not** sufficient when `d~M~n^{1/3}, K~n^{2/3}`
(`d n/K ~ n^{2/3}`, losing the cube root). For `d <= O(M)` the total is
`\tilde O(M+n/K)` time/space.

**Parameter tradeoff (proved, conditional on public `(v,S)` with capture
`K`).** Write `M=n^mu`, `K=n^kappa`. The total is
`\tilde O(n^{max(mu,1-kappa)})` (assuming `d <= O(M)` and public
construction of `v,S` in `O(M)` or less). To reach `n^{1/3+o(1)}` one needs
simultaneously

```
M <= n^{1/3+o(1)}   and   K >= n^{2/3-o(1)}.
```

At `K < n^{2/3-eps}` the expected number of trials alone is `n/K >
n^{1/3+eps}`; at `M > n^{1/3+eps}` the table build/space already exceeds
the budget. The target `K=n^{2/3-o(1)}` with `M=n^{1/3}` gives
`O(M)=O(n^{1/3})`, `n/K=n^{1/3+o(1)}`: the claimed cube-root shape can only
come from a public residual map with an `n^{1/3}`-fold excess in captured
density over the random baseline `E[K]=M` (each residual class has average
size `K/M ~ n^{1/3}`, not `~1`).

**Arbitrary learned `S`: budget failure.** If `S` is not fixed publicly but
chosen from the scalar-labelled residuals `{k-v(P_k)}` (e.g. the top-`M`
residual classes), constructing it is hidden preprocessing:

* Exhaustive histogram: walking `[k]G` for `k=1..n-1` costs `Theta(n)` group
  operations and either `Theta(n)` space or `Theta(n)` time with an `O(M)`
  heap. `n >> n^{1/3}`; total exponent is `1`, not `1/3`.
* Public sampling: pick uniform `k`, compute `[k]G` in `O(log n)` and
  `r=k-v([k]G)`. Each sample hits `A_S` with probability `K/n`. Even at the
  hypothetical target `K=M^2=n^{2/3}`, observing all `M` values of a
  balanced `S` takes expected `~ (n/c) log M = (M n/K) log M ~
  n^{2/3} log n` samples, already `n^{1/3}` above `M`; with an irregular
  `S` it is at least as large. This sampling/coupon argument is a
  black-box-learning heuristic, not an unconditional lower bound: a
  compact algebraic rule that publicly defines a heavy `S` would itself be
  the sought-for construction, and would then be tested as a public `v`
  (sampling bounds do not rule out such a rule).
* A target-dependent `S` (e.g. `s=x-v(Q)`) requires knowing `x=log_G Q`
  already, or an auxiliary oracle; rejected.
* Storing `K` captured points/labels or all `n` residuals as preprocessing
  violates the `\tilde O(M+n/K)` space/time budget; only the `M`-entry
  `[s]G` table is permitted.

## 2. Proposed contiguous `S` and public anchor polynomial

Take `S={0,...,M-1}` (`M=ceil(n^{1/3})`), so a hit is
`k - v(P_k) mod n < M`. Two public features were tested.

1. **Direct integer-lift coordinate:** `v(P) = x(P)_lift mod n`, where
   `x(P)_lift in {0,...,p-1}` is the canonical integer lift and reduction
   is modulo `n` (not `p`).
2. **Block-start anchor polynomial over `F_n`:** for `M` nonzero block
   starts `k_i = iM`, `i=1..M`, form points

   ```
   ( X_i = x([iM]G)_lift mod n,  Y_i = iM mod n ) in F_n^2
   ```

   and interpolate the unique polynomial `P` of degree `<r` through the
   distinct abscissae. Then `v(P) = P(x(P)_lift mod n) mod n`.

   **Duplicate abscissae.** Distinct `x` values in `[0,p-1]` can collide
   after reduction mod `n` when `p>n` (there are `|p-n|=O(\sqrt p)` wrap
   values); `iM` and `jM` do not give the same point because
   `iM+jM < 2n^{2/3} << n`. The script handles duplicates exactly:
   identical-`Y` duplicates are redundant; conflicting-`Y` duplicates
   cannot both be interpolated, so later ones are dropped and counted
   (self-test on synthetic conflicts and identical duplicates passes; all
   seven true fixtures had `kept=M`, zero conflicts, so `deg P=M-1`).
   Shuffled controls occasionally produced a mod-`n` collision, which was
   handled and recorded (e.g. T4001 control anchor-hit null mean 15.99,
   min 15 vs `M=16`). If conflicts occurred systematically, exact
   interpolation over `F_n` would fail and dropped anchors would not be
   automatic hits.

The public construction cost of `v_poly` fits the `M` budget: `[iM]G` for
`i=1..M` costs `O(M)` sequential additions (compute `[M]G`, then add
`[M]G`), Newton interpolation `O(M^2)` naive or `\tilde O(M)` fast, and
batch multipoint evaluation at `T` targets `\tilde O(M+T)`. **No scalar
labels or hidden preprocessing are used** in defining `v_poly`; it is a
legitimate public candidate whose only failing is the capture count `K`.

**Anchors vs held-out.** The `M` anchored blocks `i=1..M`,
`k=iM+d` (`d=0..M-1`), cover exactly `M^2` scalars (the target
`n^{2/3}` window). At every kept anchor `d=0`, `v_poly(P_{iM})=iM`, so
`k-v=0 in S`: all `M` anchors are *forced* hits. Success requires the
`M^2-M` held-out points (`d=1..M-1`) to be captured too, i.e. `K` near
`M^2` (equivalently `P(x(P_k)_lift mod n)` must be the block start `iM`,
or within the `M`-wide backward window of `k`, for essentially every
held-out point). Hits by distance `d` from the anchor and hits outside
the anchored window were counted separately, and never mixed with anchors.

**Integer-lift regularity / failure.** `x([k]G)` along the cyclic orbit is
a highly nonlinear pseudorandom coordinate sequence up to the exact
symmetry `x(-P)=x(P)`; there is no known low-degree relation between
`x([k]G)_lift mod n` and the block index `floor(k/M)`. A degree-`M-1`
polynomial can always fit the `M` anchors exactly, but at held-out
`x`-values its value is a Lagrange interpolation of unrelated ordinates,
statistically indistinguishable from a random residual. Reduction mod `n`
of an integer lift in `[0,p-1]` also mixes the field `F_p` with the scalar
modulus `n` (`p != n`), so `v` is not even an algebraic rational function
on `E/F_p`; no smooth block structure is expected or observed.

**Proved upper bound for the direct feature.** For `v=x_lift mod n` and
any fixed residual `r in Z/n`, let `c_r = |{k: k-v(P_k) = r mod n}|`.
Since `p != n` and `p<2n` on the fixtures (Hasse), write
`v_k = x(P_k)_lift - eps_k n` with `eps_k in {0,1}` when `p>n` (and
`eps_k=0` when `p<n`). The congruence `k-v_k = r mod n` splits into at
most 3 branches (2 when `p<n`)

```
x(P_k) = k - r + e n   in F_p,     e in {0,1} or {0,1,2}.
```

On each branch, `x(P)` agrees with the shifted scalar label `k + C` at
rational points. Applying the sparse-rational-agreement divisor bound
(`SPARSE_RATIONAL_AGREEMENT_OPTION.md`, `D=2` double pole of `x` at `O`,
constant shift does not change pole degree) gives at most
`2 sqrt(2n)+O(1)` agreements per branch, hence

```
c_r <= C_0 sqrt(n)   for every r,     and
K(S) = sum_{r in S} c_r <= C_0 M sqrt(n) = O(M sqrt(n)) = O(n^{5/6})
```

at `M=n^{1/3}` (`C_0 <= 6 sqrt(2)+o(1)`). This is a proved unconditional
bound, but it is weaker than `n^{2/3}`: it does not rule out a hypothetical
`K=n^{2/3}` for the direct feature (which would need average bin size
`n^{1/3}`, far above the random `~1` and below the divisor ceiling
`~sqrt(n)`). For `v_poly=P(x_lift mod n)` the mod-`n` reduction similarly
prevents a direct rational-agreement bound; its assessment is empirical.

## 3. Exact toy measurements

Fixtures (all verified in the script: `p,n` prime, curve nonsingular,
`#E(F_p)=n` by direct point count, `ord(G)=n`): the six standard fixtures
`T101(107), T211(227), T1009(1013), T2003(2039), T3001(3019),
T4001(3917)` plus `T16(65003)` for one decade of scaling. `M=ceil(n^{1/3})`,
`M^2` is the target captured count (`n^{2/3}` scale). Controls: 99
sign-pair-shuffled assignments of the `x`-value multiset (preserving
`x(-P)=x(P)` and the exact multiset; 49 controls for `T16`), rerunning the
full direct/polynomial pipeline. All full-orbit counts use known labels and
are strictly diagnostic.

Summary (true vs controls; `held` = held-out hits in the `M^2` anchored
window, excluding the `M` anchors):

| fixture | n | M | M² | direct K | ctrl direct mean/q95 | p | poly K | anchors | poly held | ctrl held mean/q95 | p_held | oracle topM x / poly |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 | 107 | 5 | 25 | 3 | 5.16 / 10 | .94 | 14 | 5 | 2 | 0.96 / 3 | .22 | 17 / 18 |
| T211 | 227 | 7 | 49 | 6 | 7.31 / 12 | .74 | 18 | 7 | 2 | 1.14 / 3 | .33 | 27 / 27 |
| T1009 | 1013 | 11 | 121 | 15 | 10.76 / 15 | .14 | 24 | 11 | 0 | 1.07 / 3 | 1.00 | 48 / 54 |
| T2003 | 2039 | 13 | 169 | 13 | 12.62 / 19 | .50 | 26 | 13 | 0 | 1.05 / 3 | 1.00 | 62 / 72 |
| T3001 | 3019 | 15 | 225 | 9 | 14.81 / 20 | .96 | 31 | 15 | 1 | 1.08 / 3 | .67 | 77 / 89 |
| T4001 | 3917 | 16 | 256 | 23 | 15.78 / 24 | .09 | 30 | 16 | 0 | 0.80 / 2 | 1.00 | 78 / 94 |
| T16 | 65003 | 41 | 1681 | 38 | 41.12 / 52 | .72 | 78 | 41 | 4 | 1.04 / 2 | .02* | 255 / 278 |

`*` T16 held-out true count is 4 hits out of 1640 held-out points vs
control mean 1.04 (max 3 in 49 controls), nominal `p=0.02`; this is one
nominal value among many tests and is `0.24%` of the required 1640 hits
(hits at scattered distances 3, 11, 21, 38), so it is background noise, not
capture. Another nominal `p=0.02` is T101 poly total (14 vs control mean
9.2, but its held-out `p=.22`); T211 poly total gives `p=.06`, T4001
direct held-out `p=.07` and direct total `p=.09`. These scattered nominal
values are far from `M^2`; all remaining tests are `>=.14`.

Key aggregate/scaling observations:

* **Direct `x_lift mod n`:** true total `K` is `3..38`, summing to 107
  across the seven fixtures, versus control mean sum 107.6; it tracks
  `E[K]≈M=n^{1/3}`, i.e. `K/M^2` decays like `n^{-1/3}` (from `0.12` at
  T101 to `0.023` at T16; target ratio is 1). Window held-out hits are 0
  in five fixtures and 4/240 at T4001 (control held mean 1.37), no excess.
* **Polynomial `P(x_lift mod n)`:** anchors always hit (`5,7,11,13,15,16,41`
  = 108 total); held-out window hits total **9** out of 2418 held-out points
  across fixtures (target sum `M^2=2526`; 108 anchors forced, so 2418
  held-out captures would be required to reach `M^2`), essentially
  identical to controls (control held mean sum 7.1).
  Total poly `K` sums to 221 vs control mean sum 214.5; apart from the
  forced anchor contribution it is pure background `~M`. Hit-rate by
  distance `d` shows no trend (scattered isolated hits; e.g. T211 held
  hits at `d=2,4`; T101 at `d=4`; T16 at `d=3,11,21,38`); the full
  per-distance lists are in the output file.
* **Oracle top-`M` residual `S` (hidden full scan):** sums to 564
  (direct) and 632 (poly) vs target 2526; on T16 only 255/1681 = 15.2%
  (direct) and 278/1681 = 16.5% (poly). The largest residual bin is only
  4..9 (Poisson-scale) for `x`; for `P(x)` the largest bin is the forced
  anchor bin `=M`, next bins are 4..7. The ratio `K_topM/M^2` decreases
  with `n`. The script prints the idealized balanced-sampling cost
  `M n / K_topM` (e.g. 10451 for T16 direct vs `M=41` and target `n/M=1585`
  even if `K` were `M^2`); exhaustive learning remains `Theta(n)`.
* **Decoder validation:** for every fixture, the table `[s]G`, randomized
  `Q+[a]G`, lookup `R` and `x*=v+s-a mod n` were verified on all captured
  points (107 direct, 221 poly across fixtures), 20 uncaptured points per
  fixture per feature were confirmed to miss the table, and 1500 direct /
  500 poly Monte-Carlo trials per fixture recovered every hit with **0
  errors**; observed hit counts match `trials*K/n` (e.g. T101 direct 37 vs
  expected 41.7, T4001 direct 10 vs 8.8, T16 direct 2 vs 0.88, T16 poly 2
  vs 0.60). Predicted `E[trials]=n/K` ranges from ~6 to ~1711, purely
  reflecting the small `K~M`/`2M`; it is `~n^{2/3}` at target scale, not
  `n^{1/3}`, proving empirically no speedup.

## 4. Hidden-preprocessing red flags (checklist)

1. **Learning `S` from labels / residual histogram / top-`M` bins:** costs
   `Theta(n)` exhaustive walk (or `n^{2/3}`-scale sampling at hypothetical
   target), hidden time/space; not constructible from `(E,G,n)` in
   `O(M)` unless a compact algebraic rule exists (which would be the open
   construction). Reject unscored "oracle" S.
2. **Anchor inflation:** using all `B≈n/M≈n^{2/3}` block starts `iM` as
   anchors makes `B` points automatic hits (`K>=B=n^{2/3}`), but the
   interpolating polynomial has degree `B-1`, so construction/interpolation
   and batch multipoint evaluation cost `\tilde O(B)=n^{2/3+o(1)}` (and
   dense storage `B`), over the `n^{1/3}` budget; held-out points are still
   background. Always count anchors separately and include polynomial
   degree in `C_build`/`C_v`.
3. **Naive per-target polynomial evaluation:** degree `M=n^{1/3}` times
   `n/K=n^{1/3}` targets is `n^{2/3}` field ops. Only batch multipoint
   evaluation gives `\tilde O(M+n/K)`.
4. **Storing captured points/labels or all residuals:** `K≈n^{2/3}` or `n`
   records exceeds `\tilde O(M+n/K)`/table budget. Only the `M`-entry
   `[s]G` table plus `O(n/K)` batch workspace is allowed.
5. **Target-dependent or sign-breaking preprocessing:** using `x(Q)` or
   residual of the target assumes the DLP; a permutation control that does
   not preserve `x(-P)=x(P)` is not a valid null (ours preserves the exact
   sign-pair multiset and re-interpolates the polynomial on every control).
6. **Verification is free only as rejection:** checking `[x*]G=Q` is
   `O(log n)` group ops; it does not supply labels or improve capture.

## 5. Proved vs empirical vs open, and stopping rule

**Proved.** Decoder correctness and expected `n/K` trials; total
`\tilde O(M + d + B + n/K)` with batch evaluation (`\tilde O(M+n/K)` when
`d<=O(M)` and `S` public); necessity `M<=n^{1/3+o(1)}` and
`K>=n^{2/3-o(1)}` for cube-root time/space; table construction `O(M)`;
anchor interpolation through unique abscissae (with exact duplicate-conflict
handling); `M` anchors force `M` hits; for `v=x_lift mod n` every residual
bin has `<=C_0 sqrt(n)` points by the sparse-agreement divisor bound, so
any `S` of size `M` captures `K(S)=O(M sqrt(n))=O(n^{5/6})` at
`M=n^{1/3}`; exhaustive histogram learning costs `Theta(n)`.

**Empirical (T101..T4001 plus T16; full orbit, known labels for
diagnostics).** Direct `v=x mod n` gives `K~M` (sum 107 vs control mean
107.6; all direct-total p>=.09). Degree-`M-1` anchor polynomial gives `M`
anchors plus background only (total sum 221 vs control mean 214.5; window
held-out sum 9 vs required 2418; no distance trend; one nominal p=.02 at
T16 and one at T101 poly total out of many tests). Top-`M` oracle S remains
far below `M^2` and decreases in ratio
with `n`. Decoder table/lookup/verification works exactly on all captured
points and randomized trials (0 errors).

**Open.** (i) Whether any public feature `(v,S)` (contiguous or not,
coordinate-based or otherwise) with `M<=n^{1/3+o(1)}` can capture
`K>=n^{2/3-o(1)}` inputs on an ordinary prime-field curve; (ii) whether
`v=x_lift mod n` can be proved below `n^{2/3}` (the proved `O(n^{5/6})`
leaves a gap; random-model expectation and toys are `~M`); (iii) whether a
compact algebraic rule can construct a heavy residual set `S` in
`O(M)` without scanning/sampling `n^{2/3}`; (iv) non-heuristic lower
bounds for arbitrary learned `S` or for non-algebraic mod-`n` polynomial
features such as `P(x_lift mod n)`.

**Stopping rule.** For the public contiguous-`S` coordinate and
block-anchor-polynomial family: stop when the true held-out hit count lies
inside the sign-pair-shuffled control null and only the `M` forced anchors
plus background hits appear (`K=O(M polylog n)` rather than
`M^2=n^{2/3}`), even if individual nominal p-values fluctuate. This
condition is met on all seven fixtures. Do not count anchors, do not tune
`S`/degree using labels without charging preprocessing, and do not claim
cube-root ECDLP. Only reconsider if a public `S`/`v` constructible in
`\tilde O(M)` yields `K>=n^{2/3-o(1)}` (or held-out hits far above controls)
with full cost accounting and exact verification.

## Audit note (`SHORT_LIST_RESIDUAL_DECODING_AUDIT.md`)

Core math/empirical conclusions hold; full rerun13.2s matches output; independent
T101/T211/T4001 counts/oracle bins match; decoder/cost O~(M+d+n/K) d<=O(M),
cube-root M,K conditions, hidden-S Theta(n)/n^{2/3}log n sampling, sparse bound
c_r<=(6sqrt2+o(1))sqrt n -> K(S)<=O(M sqrt n)=O(n^{5/6}), fixtures/controls/
duplicate/oracle sums564/632/decoder0 errors/aggregate totals verified.
Corrections:
- Direct held-out hits are0 in four fixtures not five; nonzero T211 3/42 d3,
  T3001 1/210 d4, T4001 4/240 -> total8/2418 vs control held mean sum8.54.
- T16 poly held-out distances 3,11,20,38 not3,11,21,38.
- Anchor residual-0 bin 13/14/16 T1009/T2003/T3001 M11/13/15 not=M; oracle
  poly top-M includes forced anchors.
- E[trials]=n/K~n^{2/3} applies at observed K~M, not at capture target K=M^2
  (then n^{1/3}).
- Minor arbitrary-S table build O(M log n)=O~(M); B=1 sequential space nuance;
  toy naive O(nM) eval/O(M^2) interpolation; quantify28 nominal p-values (two
  p=.02, multiple-testing non-significant).
