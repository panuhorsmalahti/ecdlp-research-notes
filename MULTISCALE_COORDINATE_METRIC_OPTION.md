# Multiscale coordinate metrics and scalar localization (Priority 5)

**Verdict: negative; stopped by the stated stopping rule.** On the six public
ordinary prime-order toy curves `T101,T211,T1009,T2003,T3001,T4001`, all tested
coordinate metrics have hidden nearest-neighbour scalar distances, multiscale
distortions, coordinate-ball scalar radii, and `r=8` hierarchy localization
success **indistinguishable from random-label permutations, negation-compatible
label permutations, and negation-compatible random coordinate encodings**.
Changing the generator produces changes of the same size as random label
controls. A positive planted scalar-ordered encoding is detected immediately
(`NN 42/42`, hierarchy joint top-1 `41/42`), so the diagnostics are sensitive.

This is a **known-label toy diagnostic only** (full orbit enumerated to supply
labels and anchors); it is not an ECDLP algorithm and makes **no `O(n^(1/3))`
or other complexity claim**. No existing files were modified.

**Files:** `multiscale_metric.py`, `multiscale_metric_output.txt` (full
per-fixture/per-metric tables, rerun ~29.6 s, exit 0, all assertions pass),
this report.

---

## 1. Prespecified metrics

For affine `P=(x,y)` use canonical integers `x,y in [0,p-1]`; the infinity
point `O` uses sentinel `(p,p)`. Distances are genuine symmetric zero-diagonal
metrics/tree distances; all are computed without using scalar labels.

| metric | definition from integer coordinate encodings |
|---|---|
| `bin_y` | binary-prefix trie distance on `b`-bit `y`: `2 * bit_length(y1 xor y2)` |
| `bin_xy` | sum of the same binary-prefix trie distances on `x` and `y` |
| `cf_y` | continued-fraction / Stern-Brocot quotient-run tree distance on `y/p`: Euclidean quotients `(q_1,...)` are run lengths; tree distance `depth_1+depth_2-2*lcp_depth` with partial shared run `min(q_i,r_i)` |
| `cf_xy` | sum of the `cf` tree distances on `x` and `y` |
| `quot10_xy` | base-10 repeated integer-quotient digit trie distance on zero-padded digits of `x` and `y` (sum) |
| `abs_xy` | `|x1-x2| + |y1-y2|` on canonical representatives |
| `mix` | mean of the six component distances after dividing each by its fixture-specific median random-pair distance (a label-free normalization constant) |

Thus binary-prefix, Euclidean quotient/Stern-Brocot, base-10 quotient-digit,
absolute-value, and combined-coordinate encodings are all covered as a fixed
seven-metric family (no search over variants).

## 2. Fixtures, scales, controls

- Fixtures: existing prime-order curves `T101,T211,T1009,T2003,T3001,T4001`
  (`n=107,227,1013,2039,3019,3917`), orbit membership/order verified.
- Scalar scales `R=ceil(n^alpha)` for `alpha=1/4,1/3,1/2,2/3`. Largest `R` is
  `< n/2`; `m=min(n,2R+1)` coordinate ball size. Example `T4001`:
  `R=[8,16,63,249]`, `m=[17,33,127,499]`.
- Hidden metric: `d_G(i,j)=min(|L_i-L_j|, n-|L_i-L_j|)` on scalar labels `L`.
- Sampling/seed: `SEED=20261215`, `160` fixed anchor points per fixture
  (all `n` for `T101`), `100000` fixed label-free random pairs for median
  distance normalization.
- Controls, per fixture:
  - `true`: original generator `G`;
  - `gen1..gen3`: three random generators `G'=u^{-1}G`, `u in {2..n-2}`
    (multiplicative decimation of scalar labels);
  - `perm1..perm3`: uniform random label permutations;
  - `permneg1..permneg3`: negation-compatible random label permutations
    (`L[-k]=-L[k] mod n`, `O->0`, random pairing of scalar `±` orbits);
  - `randenc1..2` (one for `n>=2040`): negation-compatible random coordinate
    encodings on the same points (`x(-P)=x(P)`, `y(-P)=p-y(P)`, `O=(p,p)`,
    distinct random `x` per `±` pair, random `y` orientations);
  - `planted`: positive control with monotone scalar-ordered integer encoding
    `x=y=1+floor(k(p-1)/(n-1))` on true labels, plus `perm1` and `gen1`
    collapse controls. Its `abs_xy` is a 1-D scalar-circular metric.

## 3. Measured quantities

All diagnostics are computed in the known-label setting (the full toy orbit is
enumerated; labels are not available in the real problem):

1. **Coordinate nearest-neighbour hidden distance**: for each point, the
   hidden circular distance to its metric nearest neighbour, averaged over
   distance ties; reported median/mean/q90 divided by `n`, plus fractions
   `<= R` at the four scalar scales.
2. **Scale distortion** at `R=ceil(n^alpha)`:
   - `Dist(R) = median d_C(pair) / median d_C(random pair)` over scalar pairs
     with `1 <= d_G <= R`. Random labels give `~1`; an ideal 1-D circle metric
     gives `~2R/n`.
   - `recall(R)`: fraction of the hidden `R`-ball (size `2R+1`) inside the
     coordinate `m`-ball of size `m=2R+1` (threshold-inclusive ties).
   - `ballrad(R)`: median over anchors of the maximum hidden distance in that
     coordinate `m`-ball, divided by `n` (random `~0.5`; ideal `~R/n`).
3. **Hierarchical localization**: scalar intervals `[0,n)` split uniformly
   into `r=8` contiguous children per level until singleton (`depth=3` or
   `4`). Each child has midpoint anchor `[a]G`. For query `Q=[k]G` (known-label
   diagnostic), children are ranked by coordinate metric distance to anchors;
   the true child is the child interval containing `k`. Report per-level
   top-1 retention, joint full-path success `s(w)` when retaining top `w` in
   `1..8`, minimal `w` for joint success `>=0.5` and `>=0.9`, and total leaf
   regions `w^depth`.

## 4. Results

### 4.1 Aggregate across the six fixtures (mean over fixture x metric)

`T` = true labels, `NL` = all 9 label controls pooled (`gen+perm+permneg`),
`RE` = random encodings with true labels, `P` = planted positive control.

| quantity | scale | T | NL | RE | P |
|---|---:|---:|---:|---:|---:|
| NN hidden median `/n` | - | 0.2559 | 0.2507 | 0.2535 | **0.0035** |
| NN hidden q90 `/n` | - | 0.4290 | 0.4243 | 0.4317 | **0.0949** |
| NN frac `<=R` | `n^1/4` | 0.0135 | 0.0147 | 0.0188 | **0.9001** |
| NN frac `<=R` | `n^1/3` | 0.0189 | 0.0226 | 0.0273 | **0.9141** |
| NN frac `<=R` | `n^1/2` | 0.0598 | 0.0595 | 0.0667 | **0.9169** |
| NN frac `<=R` | `n^2/3` | 0.1853 | 0.1893 | 0.1929 | **0.9303** |
| `Dist(R)` | `n^1/4` | 0.9927 | 0.9935 | 1.0035 | **0.3921** |
| `Dist(R)` | `n^1/3` | 0.9885 | 0.9937 | 1.0026 | **0.4538** |
| `Dist(R)` | `n^1/2` | 0.9915 | 0.9932 | 0.9986 | **0.5820** |
| `Dist(R)` | `n^2/3` | 0.9942 | 0.9924 | 1.0010 | **0.7224** |
| `recall(R)` | `n^1/4` | 0.1061 | 0.1104 | 0.1076 | **0.7864** |
| `recall(R)` | `n^1/3` | 0.0938 | 0.0968 | 0.0950 | **0.7798** |
| `recall(R)` | `n^1/2` | 0.1435 | 0.1414 | 0.1446 | **0.7735** |
| `recall(R)` | `n^2/3` | 0.3230 | 0.3205 | 0.3191 | **0.7636** |
| `ballrad(R)/n` | `n^1/4` | 0.4764 | 0.4758 | 0.4770 | **0.0867** |
| `ballrad(R)/n` | `n^1/3` | 0.4855 | 0.4855 | 0.4863 | **0.1048** |
| `ballrad(R)/n` | `n^1/2` | 0.4951 | 0.4948 | 0.4952 | **0.1575** |
| `ballrad(R)/n` | `n^2/3` | 0.4983 | 0.4982 | 0.4982 | **0.3057** |
| hierarchy top-1 per-level ret. | avg | 0.4857 | 0.4847 | 0.4868 | **0.8634** |
| hierarchy joint `s(1)` | full path | 0.0567 | 0.0478 | 0.0474 | **0.6026** |
| `min w` for joint `.5` | full path | 5.45 | 5.59 | 5.57 | **1.81** |
| `min w` for joint `.9` | full path | 7.33 | 7.36 | 7.30 | **4.36** |
| leaf regions `w90^depth` | full path | 2290.5 | 2324.1 | 2282.4 | **1154.4** |

Hidden NN distances are at the uniform-circular random scale (`median=mean
=n/4=0.25n`, `q90~0.45n`). `Dist` is flat near `1` at all four scalar scales
(no scale-dependent localization), `recall` and `ballrad` match random-label
controls, and hierarchy success is the random-top-w curve: retaining all `w=8`
children is needed for reliable localisation, giving `w^depth ~ n` leaf
regions. The tiny `s(1)` differences (`0.0567` vs `0.0478`) are within control
spread, do not replicate metric-by-metric against all controls, and change
`min w` / leaf counts by essentially nothing.

### 4.2 Per-metric aggregate (6 fixtures each)

`NN` = median NN hidden distance `/n`; `Dist` is the 4-vector at
`n^1/4,n^1/3,n^1/2,n^2/3`; `s1` = hierarchy joint top-1 success; `w90` = min
`w` for 0.9 joint success.

| metric | NN T / NL / P | Dist T | Dist NL | recall T / NL (n^1/2) | s1 T / NL / P | w90 T / NL |
|---|---|---|---|---|---|---|
| `bin_y` | .2540/.2499/.0026 | [1.000,.969,.986,1.000] | [.996,.998,.990,.989] | .150/.146 | .0608/.0531/.5841 | 6.33/6.37 |
| `bin_xy` | .2541/.2511/.0026 | [1.000,1.000,1.008,1.008] | [1.002,1.004,1.002,1.000] | .133/.130 | .0466/.0420/.5841 | 7.17/7.26 |
| `cf_y` | .2595/.2488/.0026 | [.994,.994,.994,.994] | [.991,.991,.993,.992] | .126/.122 | .0561/.0401/.3697 | 8.00/7.96 |
| `cf_xy` | .2548/.2525/.0026 | [.988,.992,.984,.985] | [.987,.984,.987,.985] | .113/.112 | .0388/.0343/.3697 | 8.00/7.98 |
| `quot10_xy` | .2532/.2508/.0090 | [1.000,1.000,1.000,1.000] | [1.000,1.000,1.000,1.000] | .266/.267 | .1124/.0941/.8034 | 5.83/5.94 |
| `abs_xy` | .2471/.2515/.0026 | [.974,.973,.978,.982] | [.986,.985,.988,.988] | .109/.107 | .0393/.0358/.9876 | 8.00/7.98 |
| `mix` | .2683/.2506/.0026 | [.993,.991,.990,.991] | [.994,.993,.994,.993] | .108/.105 | .0429/.0354/.5196 | 8.00/8.00 |

`quot10_xy` has a higher baseline recall and slightly lower `w90` in **both**
true and null rows due to coarse decimal-prefix cells/ties; controls confirm
this is metric structure, not scalar information. `abs_xy` shows a weak
`1-3%` flat `Dist` offset on some small fixtures (`T101,T211`; null label
controls on `T4001` also sit at `0.95-0.96` because anchor-pooled medians
differ slightly from the global random-pair median); it is flat across scalar
scales, absent in NN/recall/ballrad/hierarchy, and changes sign across
fixtures, so it does not localize scalars.

### 4.3 Controls, detection counts and generator stability

- **True beats all 9 label controls** (42 metric x fixture cases; chance
  expectation `4.2` per statistic): NN median `6/42`, `Dist` at four scales
  `[0,1,1,5]/42`, `recall` `[1,0,0,8]/42`, hierarchy `s(1)` `5/42`. Counts are
  at chance; no metric/fixture/scales combination reproduces across
  statistics. Random negation-compatible encodings give the same null values
  (see `NULL_RANDENC` rows, e.g. pooled `NN 0.2535`, `s1 0.0474`,
  `w90 7.30`).
- **Generator changes (`gen1..3`)** move every summary to the random-control
  range; ratios to true have ranges matching random permutations (median
  ~1.0):
  - `gen`: NN median ratio `0.538..1.273` (med `0.990`), `Dist(n^1/2)`
    `0.900..1.100`, `recall(n^1/2)` `0.880..1.116`, `s(1)` `0.304..1.833`
    (med `0.875`);
  - `perm`: NN `0.581..1.364` (med `0.988`), `Dist` `0.900..1.094`,
    `recall` `0.882..1.107`, `s(1)` `0.350..1.917`;
  - `permneg`: NN `0.615..1.500` (med `0.988`), `Dist` `0.900..1.100`,
    `recall` `0.855..1.104`, `s(1)` `0.353..2.083`.
  Thus generator changes do not reveal or preserve any structure; the tiny
  true-vs-null fluctuations are of the same size as random-generator and
  random-label decimation.
- **Positive planted control**: NN median beats both `perm1` and `gen1` in
  `42/42` cases; hierarchy `s(1)` beats both in `41/42` cases (sole exception
  `quot10_xy` on `T101`, `s(1)=0.860` vs lucky `gen1=0.916`, still far above
  `perm1=0.449`; NN `0.032` vs `0.256/0.252`). For `abs_xy` planted:
  NN median `0.0003-0.009` vs null `~0.25`, `Dist` close to ideal `2R/n`
  (pooled `[.021,.036,.081,.208]`), `recall` `0.95-0.99`, hierarchy `s(1)`
  `0.96-1.00`, `w90=1`, leaf regions `1`; under `perm1` and `gen1` the
  hierarchy collapses to `s(1) ~0.002-0.12`. `bin_xy` and `mix` positive
  detection is also strong (pooled `s(1) .584/.520`); `cf` is only moderately
  aligned with a monotone scalar encoding (`s(1) .370`) but still clearly
  separated from null (`~.03`). The diagnostic therefore detects genuine
  scalar localization when present.

## 5. Hierarchy cost depth/width/eval and disqualifications

For a hierarchy of depth `d`, local branching `r_i`, local retained width
`w_i` per active parent, per-child evaluation cost `C_i` (coordinate-metric
evaluation plus any anchor generation), active regions `W_0=1`,
`W_{i+1}=w_i W_i`, and terminal cost `T_term(m)` per retained leaf region of
size `m ≈ n / prod_i r_i`:

```text
T_attempt = sum_{i=0}^{d-1} W_i * r_i * C_i + W_d * T_term(m)
T_total   = T_construction + (T_attempt + W_d * T_verify)/s + T_verify(target)
```

Here `s` is one-attempt success probability. If the Codex expression uses
`w_i` as the **total** retained width at level `i`, then level-`i` work is
`w_{i-1} r_i C_i` and `W_i=w_i`; if `w_i` children are retained **per active
parent**, widths compound as `w^i` and the linear sum `sum w_i r_i C_i`
undercounts unless this compounding is included. Both conventions are shown
explicitly; the toy diagnostic uses per-parent top-`w`.

For our `r=8` diagnostic, `d=ceil(log_8 n)=3` (`T101,T211`) or `4`
(`T1009` and larger). Anchors are interval-midpoint multiples `[a]G` with known public
scalar `a`; they can be computed on demand by one scalar multiplication
(`C_mul=O(log n)` group ops) or precomputed. Consequences:

1. **Ideal localization** (`w=1`, `s` bounded away from 0) would give
   `T_total = O(d r (C_eval+C_mul) + T_verify) = polylogarithmic in n`
   (since `d=O(log n)`, `r` constant, `C_mul=O(log n)`, metric evaluation
   polynomial in `log p`), with `O(dr)` memory on-the-fly — even stronger
   than `n^(1/3)`. This is not observed; no such claim is made. This also
   shows the proposal is genuinely non-generic: any useful multiscale
   localization would already be an extraordinary ECDLP mechanism.
2. **Full sorting / labeled n-point tables / trained n-parameter embeddings**
   require `T_construction=Omega(n)` (or `Omega(n log n)` for sorting) and
   `Omega(n)` memory; they are immediately disqualified and already worse
   than generic `O(sqrt n)` BSGS/Pollard-rho.
3. **Precomputed full hierarchy**: a depth-`d` `r`-ary tree has
   `sum_{i=0}^d r^i = (r^{d+1}-1)/(r-1) = Theta(n)` anchor nodes, hence
   `T_construction=Omega(n)` group ops/memory, disqualified. A partial tree
   with `R` leaves has `Omega(R)` preprocessing/memory; trading `R` against
   terminal search `n/R` gives `min_R (R+n/R)=2 sqrt(n)` (or with `rho`
   terminal, `min_R (R+sqrt(n/R))=Theta(n^{2/3})`), not `n^(1/3)`.
4. **On-the-fly anchors** avoid `T_construction` but pay
   `sum_i W_i r_i` anchor evaluations per attempt and `W_d` terminal checks.
   In the measured random-like regime, `s(1)` is tiny (pooled `~.057`, e.g.
   `T4001` per-metric `.0031-.011`), and attaining `s>=0.9` needs `w90 ~ 8`
   (`T4001 w90=8`, leaf regions `8^4=4096 ≈ n`), with anchor evaluation work
   `8(1+8+64+512)=4680` per attempt (plus terminal verification); at `w=7`,
   `T4001` leaf regions `2401` and anchors `8(1+7+49+343)=3200`; at smaller
   `w`, joint success decays roughly exponentially in depth. This is
   brute-force/table-scale work, not sub-rho improvement.

## 6. Stopping rule, limitations, scope

- **Stop triggered on both clauses:** (i) multiscale distortion, NN scalar
  distance, ball recall/radius, and hierarchy retention are statistically
  indistinguishable from random label permutations/negation-compatible random
  encodings (only random-scale fluctuations and a flat 1-3% `abs_xy` baseline
  offset that does not localize), and (ii) arbitrary generator changes
  decimate the scalar ordering and yield the same random-control statistics;
  no structure survives or needs destroying.
- **Known-label diagnostics only:** the toy orbit (`O(n)` points) is
  enumerated to obtain labels and to evaluate anchors; construction is
  disqualified in §5 and no executable ECDLP recovery test is justified. No
  `O(n^(1/3))` claim, no failure of all conceivable non-arithmetic metrics is
  claimed: this closes the specified arithmetic coordinate metric families
  (binary prefixes, continued-fraction/integer-quotient trees, decimal
  quotient digits, absolute coordinates, and their normalized mix) on these
  six prime-order toy curves.
- **Reproducibility:** `python multiscale_metric.py` regenerates
  `multiscale_metric_output.txt` deterministically; runtime `~29.6 s`
  (`<60 s`), peak matrices are `O(n^2)` float32 at `n<=3917` (toy diagnostic
  only, not proposed algorithm memory).

## Audit note (`MULTISCALE_COORDINATE_METRIC_AUDIT.md`)

Negative experimental verdict supported/reproduced (rerun33.4s all numeric rows
identical; metric defs/brute checks T101 0 mismatch; tables/detection/planted
counts match). Corrections:
1. §5 cost algebra: min_R(R+sqrt(n/R)) is Theta(n^{1/3}) not Theta(n^{2/3});
   with rho per each of R leaves terminal cost sqrt(nR) not sqrt(n/R). No
   O(n^(1/3)) algorithm claim made, but formula must fix.
2. Planted abs_xy ranges: per-fixture recall.8902-1.0000 not.95-.99; perm1/gen1
   hierarchy s1 .00166-.28972 not~.002-.12; outlier T101 gen1=.28972.
3. T4001 example: true s1 range.0031-.0227 not.0031-.011; w90=[7,7,8,8,6,8,8]
   by metric so w90=8/leaf4096 not all metrics (bin_y/bin_xy7/2401,
   quot10_xy6/1296).
4. bin_y/cf_y pseudometrics: distinct points can share y (T101 56 unordered
   off-diag pairs), off-diagonal zero distances; genuine metrics wording wrong.
5. Planted encoding x=y makes abs_xy linear not scalar-circular; bin_xy=2bin_y,
   cf_xy=2cf_y; 42 planted cases reduce to30 distinct metric rankings. Pooled-NL
   hidden group structure/permneg closest for s1; minor terminology.
