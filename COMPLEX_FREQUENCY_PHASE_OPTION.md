# Single-frequency complex phase recovery: hypothesis, small-field diagnostics, verdict

**Code:** `complex_frequency_phase_toy.py` · **Output:** `complex_frequency_phase_output.txt`
(runtime ~1.7 s, deterministic except the timing line; no existing file was modified).

**Verdict.** Negative small-field diagnostic for the preregistered features and
controls; no near-max coherence and no algorithmic gain over the random baseline.
The phase-recovery mechanism itself is **conditionally sound**: if a public
bounded feature had `|mu| >= n^{-1/6-o(1)}` at a known frequency, shifted-mean
Monte-Carlo estimates plus `O(log n)` phase-unwrapping steps would recover the
scalar in `soft-O(build + D + |mu|^{-2})` time/memory, i.e. conditionally
`soft-O(n^{1/3})` without an `O(n)` table. **No feature tested exhibits such
coherence; existence of any such public feature is open. No `O(n^{1/3})` or
ECDLP claim/breakthrough is made.** All finite computations are known-label
diagnostics on ten small curves (`p=101..64007`).

## 1. Hypothesis, exact shift identity and character-sum ceiling

Let `E/F_p` be ordinary prime-field, `G` of prime order `n`, `E(F_p)=<G>`,
`P_a=[a]G`, and let `F:E(F_p)->C` be public with `|F(P)|<=1` (we set `F=0` at
poles/`O`). For a known frequency `xi in Z/n` define

```
mu_xi       = (1/n) sum_{a=0}^{n-1} F(P_a) exp(-2*pi*i*xi*a/n),
mu_xi(Q)    = (1/n) sum_{a=0}^{n-1} F(P_a+Q) exp(-2*pi*i*xi*a/n).
```

For `Q=[k]G`, substituting `b=a+k mod n` gives the exact identity

```
mu_xi(Q) = exp(2*pi*i*xi*k/n) * mu_xi.                         (1)
```

If `mu_xi` is public (or estimated once) and `hat mu_xi(Q)` is a Monte-Carlo
average over `r` uniform `a`, then `E hat mu = mu_xi(Q)` and
`Var = (mean_a |F(P_a+Q)|^2 - |mu_xi|^2)/r <= 1/r`. Thus the phase noise
(cycles) has std about `1/(2*pi*|mu|*sqrt(2r))`; `r = C/|mu|^{-2}` samples per
shifted mean give constant phase accuracy. One measurement of `Q` gives the top
`Theta(log(1/delta))` bits of `k`; `O(log n)` further shifted means
`[M_j](Q-[s]G)` (adaptive residual unwrapping) or `[2^i]Q` (nonadaptive
doubling-map interval unwrapping) determine `k` exactly with overwhelming
probability; final verification is `[k]G=Q`.

**Rigorous character-sum ceiling (Kohel-Shparlinski, ANTS 2000, Theorem 1 /
Corollary 1).** For a nonconstant `f in F_p(E)` of total pole degree
`D=deg(f)_infty`, any subgroup `H` (here `H=E(F_p)`) and any group character
`omega` on `H`,

```
| sum_{P in H, f(P) finite} omega(P) exp(2*pi*i*tr(alpha f(P))/p) |
        <= 2 D sqrt(p).
```

For `F(P)=exp(2*pi*i*f(P)/p)` (prime field, trace identity) and
`omega(P_a)=exp(-2*pi*i*xi*a/n)`, (1) gives for **every** frequency `xi`
(including `xi=0`):

```
|mu_xi| <= 2 D sqrt(p)/n,    R(F,xi):=|mu_xi| sqrt(n)/D <= R_KS:=2 sqrt(p/n) ~ 2.
```

The hypothesis `|mu_xi| >= n^{-1/6-o(1)}` therefore **forces**
`D >= (1/2) n^{1/3-o(1)}` (since `n~p`): fixed small-degree features cannot
reach the threshold. At `D~n^{1/3}`, `|mu|~n^{-1/6}` means `R~1`, i.e. sitting
at the character-sum ceiling. The random-phase baseline is
`E|mu|~0.886/sqrt(n)` (std `1/sqrt(n)`), so `R~0.886/D ~ n^{-1/3}` for
`D~n^{1/3}`. Thus `R~1` vs `R~1/D` is the sharp empirical discriminator.

## 2. Preregistered features, controls and numerator build

Ten prime-order prime-field fixtures `T101,T211,T1009,T2003,T3001,T4001`
(workspace fixtures) plus deterministic larger `T8009,T16001,T32003,T64007`;
all verified prime `p,n`, nonsingular, `#E(F_p)=n` by direct point count, and
`[n]G=O`. For each fixture let `M=floor(n^{1/3}/2)`, `D=2M+1` (here `M=2..20`,
`D=5..41`). Tested features `F(P)=exp(2*pi*i*f(P)/p)`:

* `x` (`D=2`), `y` (`D=3`);
* orbit-pole `f(P)=y(P) sum_{j=1}^M w_j/(x(P)-x([j]G))` with
  `H(X)=prod_{j=1}^M (X-x([j]G))`, `A(X)=sum_j w_j H(X)/(X-x_j)`,
  `f=y A(x)/H(x)` and pole degree `D=2M+1` (`O`, `+- [j]G` all simple poles);
  preregistered residues `w_j = j (lin)`, `j^2 (quad)`, `1 (unif; log
  derivative H'/H)`, `j^{-1} (invj)`.

For every fixture and each orbit-pole feature the script builds `H` (degree `M`)
and `A` (degree `<=M-1`) over `F_p`, checks `H(x_j)=0`, `A(x_j)=w_j H'(x_j)`,
support `n-D` (`F=0` at the `D` poles/`O`), and exact agreement of
`y*A(x)/H(x)` with the partial-fraction definition on sampled nonpole points:
all pass. Build cost in the toy is naive `O(M^2)=O(D^2)` field ops; asymptotically
product-tree/interpolation is `soft-O(D)` field ops. Controls per fixture
(16 total per fixture): 8 random residues on the same orbit poles (`RW`), and
8 random pole locations `J` (distinct `j` in `1..(n-1)/2`) with weights `j`
(`RP`).

## 3. Measurements at frequency `xi=1` and all frequencies

`R = |mu_1|*sqrt(n)/D`; `R_KS=2*sqrt(p/n)`; `R_rand=0.886/D`; hypothesis
requires `R>=n^{1/3}/D~1` for orbit-pole features (for `x,y` with fixed `D`,
thresholds are `n^{1/3}/2`, `n^{1/3}/3`, still far above observed). Selected
rows (full ten-size tables in the output, including raw `|mu|`, frequency 0,
and all-frequency maxima):

| fixture | n | D | n^{-1/6} | R_x | R_y | R_lin | R_quad | R_unif | R_invj | RW med/max | RP med/max | R_KS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---:|
| T101 | 107 | 5 | 0.459 | 0.524 | 0.355 | 0.380 | 0.099 | 0.104 | 0.155 | 0.204/0.354 | 0.077/0.222 | 1.943 |
| T211 | 227 | 7 | 0.405 | 0.437 | 0.428 | 0.042 | 0.010 | 0.101 | 0.007 | 0.093/0.298 | 0.156/0.326 | 1.928 |
| T1009 | 1013 | 11 | 0.316 | 0.138 | 0.038 | 0.187 | 0.014 | 0.080 | 0.032 | 0.010/0.177 | 0.041/0.150 | 1.996 |
| T2003 | 2039 | 13 | 0.281 | 0.518 | 0.304 | 0.042 | 0.025 | 0.054 | 0.094 | 0.040/0.152 | 0.067/0.170 | 1.982 |
| T3001 | 3019 | 15 | 0.263 | 0.485 | 0.330 | 0.030 | 0.105 | 0.022 | 0.009 | 0.054/0.125 | 0.045/0.095 | 1.994 |
| T4001 | 3917 | 15 | 0.252 | 0.557 | 0.368 | 0.058 | 0.001 | 0.021 | 0.009 | 0.063/0.161 | 0.048/0.130 | 2.021 |
| T8009 | 7963 | 19 | 0.224 | 0.394 | 0.002 | 0.028 | 0.088 | 0.018 | 0.020 | 0.036/0.124 | 0.033/0.128 | 2.006 |
| T16001 | 16193 | 25 | 0.199 | 0.318 | 0.004 | 0.029 | 0.003 | 0.053 | 0.020 | 0.020/0.046 | 0.012/0.036 | 1.988 |
| T32003 | 31699 | 31 | 0.178 | 0.396 | 0.301 | 0.006 | 0.004 | 0.000 | 0.011 | 0.029/0.068 | 0.032/0.066 | 2.010 |
| T64007 | 64153 | 41 | 0.158 | 0.600 | 0.257 | 0.044 | 0.040 | 0.018 | 0.033 | 0.008/0.033 | 0.013/0.034 | 1.998 |

* Preregistered orbit-pole `R` over all 40 feature-fixture cells: range
  `0.0001..0.3799`, median `0.0295`; all 160 random controls: range
  `0.0001..0.3535`, median `0.0370`. At `n=64153`, `|mu_lin|=0.0071` versus
  `n^{-1/6}=0.158` and `R_lin=0.044` versus threshold `~0.98` (factor ~22).
  Orbit-pole nonuniform residues show no systematic advantage over either control
  family.
* **Kohel-Shparlinski check:** all feature and control frequencies satisfy the
  proved ceiling; observed all-frequency max `R/R_KS` is `0.492..0.723` across
  sizes (never exceeds 1). Note small fixed-degree `x,y` can approach a constant
  fraction of the ceiling when maximizing over all `n` frequencies, still
  consistent with the bound and far from `n^{-1/6}`.
* **Scaling slopes** (`log|mu|` vs `log n` over 10 sizes): `lin -0.570`,
  `quad -0.374`, `unif -0.791`, `invj -0.327`, `x -0.479`, `y -0.786`;
  `RW` median `-0.522`, `RP` median `-0.508`. Random baseline is `-0.5`;
  hypothesis is `-1/6=-0.167`. For orbit-pole `R`, slopes are `-0.384 (lin),
  -0.189 (quad), -0.606 (unif), -0.142 (invj)` versus random `-1/3` and
  hypothesis `0`. Scatter at ten small sizes is visible, but no family trends
  toward coherence.

## 4. Estimators, sample budget and unwrapping diagnostics

* **Shift identity / estimator:** (1) verified on all ten fixtures for
  `k in {1,7,37}` with max error `7.0e-17`. Monte-Carlo RMSE on `T211/T1009`
  (`lin`, `k=37`, 300 trials, `r=64,256,1024,4096`) matches
  `sqrt((s-|mu|^2)/r)` to ratios `0.969..1.052`.
* **Sample budget:** with `r_req=(1-|mu|^2)/(2 eps^2 |mu|^2)` at phase std
  `eps=0.1 rad`, the measured `lin` feature needs e.g. `r_req≈1.4e3` on T101
  (`13.4 n`, `302 n^{1/3}` vs hypothesis `~39 n^{1/3}`) and `r_req≈9.9e5` on
  T64007 (`15.4 n`, `2.47e4 n^{1/3}` vs hypothesis `~49 n^{1/3}`); on T211
  `r_req≈1.29e5` (`567 n`). Actual features need `>=~n` or far more samples
  versus `~|mu|^{-2}`; random-scale coherence gives no sampling advantage over
  direct enumeration.
* **Conditional phase unwrapping (synthetic Gaussian phase noise, hypothesis
  `|mu|=n^{-1/6}`, `r0=ceil(128/|mu|^2)` per mean, ratio-phase std `0.0141`
  cycles, tolerance `0.075` cycles):**
  - adaptive residual unwrapping with growing multipliers: `12/12` successes at
    every size, average target means `1.33..5.25`, total samples (incl. one
    public reference) `/n` decreasing `13.26` (T101) to `0.499` (T64007);
  - nonadaptive `[2^i]Q` backward interval/doubling-map unwrapping:
    `12/12` unique `k` at every size with `L_obs=9..18`, total samples `/n`
    `56.8` (T101) down to `1.518` (T64007).
* **Planted-feature end-to-end (actual Monte-Carlo sampling on toy curves):**
  `F_plant[a]=u e^{2pi i a/n}+sqrt(1-u^2)e^{2pi i phi_a}` with `u=n^{-1/6}`
  and random `phi_a`; measured `|mu_1|=0.497/0.439/0.319`, `r0=518/664/1258`,
  adaptive decoder `8/8` on T101/T211/T1009 (`avg_rounds 1.25/1.38/2.62`).
  This validates the conditional estimator/unwrapper/cost pipeline, not any
  actual coherence.

## 5. Cost accounting (conditional), proved vs empirical vs open

**Conditional cost.** For a public feature with numerator/denominator of degree
`D` and a known-frequency coherent mean `mu`:

* Build `H,A` / coefficients: `soft-O(D)` field ops (toy uses `O(D^2)` naive).
* Public reference `mu` plus `O(log n)` shifted means, each using
  `r=O(|mu|^{-2})` samples: `O(|mu|^{-2} log n)` samples/field evaluations.
  Batched multipoint evaluation at all sample points costs `soft-O(D+|mu|^{-2})`
  field ops; evaluating rational `A/H` pointwise is `O(D)` per sample naively.
  Orbit sample points can be generated consecutively with one EC addition per
  sample after a scalar-multiplication start (random access `O(log n)` group ops
  per sample). Total field/group work `soft-O(build + D + |mu|^{-2})` up to
  logarithmic factors (the `log n` from the shifts and scalar/group overhead is
  `n^{o(1)}`).
* Memory `soft-O(D+|mu|^{-2})` (or `O(D)` plus streaming samples); **no `O(n)`
  table**.
* If `|mu|>=n^{-1/6-o(1)}` and `D~n^{1/3}` (forced by K-S), this is
  `soft-O(n^{1/3})` time/memory **conditional on the unproven coherence
  hypothesis**; the observed random-scale `|mu|~n^{-1/2}` instead makes
  `|mu|^{-2}~n` (no gain over direct/`O(n)` work).

**Proved.** Exact shifted-mean identity (1); unbiased Monte-Carlo estimator with
variance `<=1/r`; Kohel-Shparlinski bound `|mu_xi|<=2D sqrt(p)/n` for every
frequency, forcing `D>=n^{1/3-o(1)}/2` for the hypothesis; rational
numerator/denominator construction and pole/support counts; conditional
soft-O cost and correctness of phase unwrapping under bounded phase noise
(unwrapping verified numerically with explicit tolerance/noise model).

**Empirical (ten small curves only).** All preregistered orbit-pole features and
random pole controls have random-phase sizes; no feature approaches
`|mu|>=n^{-1/6}` or `R~1`; normalized scaling follows random `n^{-1/2}` (and
`R~n^{-1/3}` for `D~n^{1/3}`); estimator RMSE matches theory; example unwrapping
succeeds at the planted/ synthetic hypothesis coherence level; K-S bound holds
with large margin (`max R/R_KS<=0.723`). Toy sampling uses the precomputed orbit
sequence to emulate `F` evaluation; this is a known-label diagnostic, not a
label-free construction.

**Open / not refuted.** Whether any public bounded feature outside the tested
families (e.g. other rational functions, non-phase features, higher-degree or
non-orbit poles, extension-field data) attains `|mu|>=n^{-1/6-o(1)}` at a known
frequency, or whether a theorem proves an averaged/global upper bound below
`n^{-1/6}` for all bounded features, is open. Even existence would still require
a label-free `soft-O(n^{1/3})` construction and batched evaluation satisfying
the cost gate above.

**Files:** `COMPLEX_FREQUENCY_PHASE_OPTION.md` (this note),
`complex_frequency_phase_toy.py`, `complex_frequency_phase_output.txt`.

## Audit note (`COMPLEX_FREQUENCY_PHASE_AUDIT.md`)

Core math/tables/negative diagnostic verify; rerun1.75s vs1.71s; independent
fixtures/polys/full-spectrum KS/shift/RMSE/decoder counts12/12,12/12,8/8.
Corrections:
1. Adaptive cost undercounts initial Q measurement: corrected totals
   18.941..0.579 n, not13.259..0.499 n.
2. Planted "feature" not bounded by1 (max|F|1.347/1.319/1.264, about half >1);
   only synthetic unit-power signal.
3. Typo r=C/|mu|^{-2} -> r=C|mu|^{-2}.
4. Fixed-D hypothesis slope annotation +0.167 -> +1/3.
5. Conditional cost needs explicit D=Theta~(n^{1/3}); KS only lower bound.
   Slope/Rayleigh std wording softened/corrected. Negative verdict/conditional
   status unchanged.
