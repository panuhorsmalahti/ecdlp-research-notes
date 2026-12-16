# Small-x / shifted-interval factor bases on prime-field toy curves

Code: `interval_factor_base_toy.py` · output: `interval_factor_base_output.txt`

## Motivation / hypothesis

Semaev's original prime-field factor-base proposal uses a short **abscissa
interval** `V = {x >= 0 : x < p^(1/m)}` on `E/F_p`. The earlier structured
factor-base scan (`structured_factor_base_scan_toy.py`) covered multiplicative
subgroups, Möbius images, Dickson/Chebyshev fibres, torsion, Lattès pullbacks,
rational fibres, CM/GLV cosets, torus projections and random controls, but
omitted this canonical interval family and shifted/wrapped short intervals.

Falsifiable question: does a short x-interval (or a shifted short interval)
give a non-generic advantage in (i) signed `m`-sum target coverage, (ii) the
natural factor-base polynomial `L_S(X)=prod_{s in S}(X-s)` (sparsity / small
integer coefficients), or (iii) `S3`-chain lex Gröbner elimination?

## Toy setup

Fixtures `T101` (`p=101,n=107`), `T211` (`p=211,n=227`), `T1009`
(`p=1009,n=1013`), prime-order curves; factor base = `B` x-orbits
(`B=2,3,4` on T101/T211; `B=2,3` on T1009). Families:

- `interval_0`: first `B` on-curve x-values scanning upward from `0` (a
  same-size adaptation of Semaev's set, not the literal full-size
  `{0<=x<p^{1/m}}`);
- `interval_half`: first `B` on-curve x-values scanning symmetrically around
  `p/2`;
- `interval_shift_0..4`: 5 random wrapped short-interval starts (scan upward
  from a random start collecting the first `B` on-curve x-values; duplicate
  sets can occur, e.g. T101 B=3 `shift_1=shift_4=[62,63,65]`, T101 B=4
  `shift_1=shift_4=[81,82,83,84]`, T1009 B=2 `shift_4=interval_0=[0,1]`);
- `random_0..23`: 24 random `B`-subsets drawn from one RNG stream per
  fixture/B (the same 24 subsets are reused for `m=3` and `m=4`, so rows are
  correlated; these are 24 subsets, not 24 independent seeds).

Scans skip non-on-curve x-values, so intervals are generally non-contiguous
with widths larger than `B` (e.g. T101 B=4 `shift_2=[89,94,97,98]` width 9;
T211 B=4 `shift_1=[136,138,143,149]` width 13; T1009 B=3 `shift_1=[219,224,230]`
width 11). Coverage counts finite x-coordinates only (infinity excluded from
numerator and denominator `(n-1)/2`); repetitions are allowed, so factor-base
points themselves are trivially reachable for odd `m` or via cancellations.

Metrics: exact signed `m`-sum x-coordinate coverage (`m=3,4`; repetitions and
both signs allowed, global sign quotient via point sums); exact `L_S`
degree/terms/centered coefficient magnitude; SymPy lex Gröbner on the
auxiliary `S3` chain for T101 `B=2,3`, `m=3,4` with timeout 8 s per job
(reusing the worker in `structured_factor_base_scan_toy.py`).

## Measured coverage vs random control (representative)

| fixture | B | m | random mean±sd (24 seeds) | interval_0 cov | interval_half cov | other intervals |
|---|---:|---:|---:|---:|---:|---|
| T101 | 2 | 3 | 7.79 ± 0.72 | 6 | 8 | 6–8 |
| T101 | 2 | 4 | 11.54 ± 1.44 | 8 | 12 | 8–12 |
| T101 | 3 | 4 | 32.75 ± 6.31 | 35 | 34 | 28–42 |
| T101 | 4 | 3 | 32.21 ± 6.36 | 41 | 40 | 33–34 |
| T101 | 4 | 4 | 46.29 ± 8.37 | 52 | 53 | 48–52 |
| T211 | 2 | 3 | 7.88 ± 0.61 | 8 | 8 | 5–8 |
| T211 | 3 | 4 | 36.71 ± 4.80 | 40 | 38 | 25–42 |
| T211 | 4 | 3 | 41.96 ± 5.65 | 39 | 46 | 36–47 |
| T211 | 4 | 4 | 78.12 ± 15.02 | 60 | 87 | 62–91 |
| T1009 | 2 | 4 | 11.92 ± 0.41 | 12 | 12 | 6–12 (the 6 is `P=3Q`) |
| T1009 | 3 | 4 | 41.25 ± 2.44 | 42 | 42 | 37–42 |

No interval family exceeds the random-control range by a meaningful margin
(largest positive z is about `+1.47`; most are within `±1`). Several intervals
fall below the mean (some still inside the 24-subset range). The extreme
negative outliers are finite-toy *accidental small-multiple collisions*
between the two/three chosen points, not an interval-specific penalty.
Examples checked by scalar logs in `E(F_p)`:

- T211 `interval_shift_3 = [130,132]`: logs `4, 12` relative to `G`
  (`Q = 3P`), giving coverage `5` at `m=3` and `6` at `m=4` (vs random means
  `7.88` and `11.75`).
- T101 `interval_shift_4 = [73,76]`: logs `16, 8` (`P = 2Q`), coverage `6/8`.
- T101 `interval_0 = [0,2]`: logs `3, 52` with `2*52=104 ≡ -3 (mod 107)`,
  i.e. `P = -2Q`; coverage `6/8`.
- T1009 `interval_shift_3 = [933,934]`: logs `394, 469` with
  `3*469 = 1407 ≡ 394 (mod 1013)`, i.e. `P = 3Q`; coverage `5` at `m=3`
  (where all 24 controls are saturated at 8, so the script now prints
  `z=n/a (sd=0)` rather than `z=0`) and `6` at `m=4` (mean `11.92±0.41`).

These are checked examples, not an exhaustive diagnosis of every low row
(e.g. T211 B=4 `interval_0` m=4 cov 60 vs mean 78 is not individually
diagnosed). Extreme normal z-scores from 24 discrete/correlated counts are
descriptive only, not p-values; no multiple-comparison adjustment is made.
No interval is systematically better than random.

## Exact factor-base polynomial `L_S`

On T1009 (`B=2..5`), roots of the unshifted small-x interval are nearly
consecutive (`{0,1}`, `{0,1,2}`, `{0,1,2,4}`, `{0,1,2,4,5}`), so `L_S` is a
shifted falling factorial with **small integer coefficients** and, when `0∈S`,
no constant term:

| B | family | degree | terms | max abs centered coeff | sum abs centered |
|---:|---|---:|---:|---:|---:|
| 2 | interval_0 | 2 | 2 | 1 | 2 |
| 2 | random (typical) | 2 | 3 | ~287–476 | ~427–593 |
| 3 | interval_0 | 3 | 3 | 3 | 6 |
| 3 | random typical | 3 | 4 | ~307–471 | ~468–1182 |
| 4 | interval_0 | 4 | 4 | 14 | 30 |
| 4 | random typical | 4 | 5 | ~206–501 | ~430–1327 |
| 5 | interval_0 | 5 | 5 | 78 | 180 |
| 5 | random typical | 5 | 6 | ~396–495 | ~999–1605 |

So small-x interval gives genuinely small integer coefficients (and one fewer
term when `0` is a root), unlike a random factor base. This is shown only for
`interval_0` on T1009, `B=2..5`, against 5 random controls per `B` (the random
ranges are illustrative, not exhaustive). Over `F_p`, however, the degree is
still `B` for any `B` distinct roots; the 12-job GB comparison below is
empirical evidence of no observed elimination advantage, not a theorem. It
could matter only to integer/lattice lifting:
the standard Coppersmith/Howgrave-Graham box-bound proxy for `S_{m+1}` degree
`2^{m-1}` per variable gives desired bound `p^{1/(m+1)}` vs univariate
`p^{1/2^{m-1}}` (`m=5`: `p^{1/6}` vs `p^{1/16}`; `m=6`: `p^{1/7}` vs
`p^{1/32}`), well short of the needed box. That proxy is not a theorem ruling
out all multivariate lattice constructions; a concrete multivariate lattice
experiment remains untested.

## S3-chain lex Gröbner (T101, SymPy, 8 s timeout)

Representative reachable-target jobs (same worker/serialization as the prior
structured scan):

| B | m | family | gb_status/time | polys | maxdeg | elimdeg | max terms |
|---:|---:|---|---|---:|---:|---:|---:|
| 2 | 3 | interval_0 | done / 0.0075 s | 5 | 3 | 3 | 5 |
| 2 | 3 | random_0 / 1 | done / 0.0073, 0.0085 s | 5 /5 | 2/3 | 2/3 | 4/6 |
| 2 | 4 | interval_0 | done / 0.0436 s | 9 | 4 | 3 | 13 |
| 2 | 4 | random_0 / 1 | done / 0.1231, 0.0953 s | 11/7 | 4/2 | 4/2 | 10/6 |
| 3 | 3 | interval_0 | done / 0.0239 s | 5 | 5 | 5 | 7 |
| 3 | 3 | random_0 / 1 | done / 0.0403, 0.0286 s | 5/4 | 2/1 | 2/1 | 4/2 |
| 3 | 4 | interval_0 | done / 2.284 s | 10 | 5 | 5 | 19 |
| 3 | 4 | random_0 / 1 | done / 3.286, 3.623 s | 10/8 | 6/3 | 6/3 | 25/11 |

Results interleave with random controls; interval has no consistent elimination
advantage (e.g., at `B=3,m=4` interval is faster than the two random jobs but
has higher elimination degree than `random_1`; 12 toy jobs only). Times drift
run-to-run; no job hit the 8 s timeout (`gb_status=done` for all 12). Major
caveats: (i) the Groebner target is chosen per factor base as the smallest
reachable x-value, so targets are not matched across families (interval_0 on
T101 has `T=0`, a factor-base point trivially reachable with signs/repetitions,
while random targets differ), confounding timing/degree; (ii) only T101,
`B=2,3`, `m=3,4`, one interval family and two random controls per row are
tested; (iii) all jobs are reachable-target jobs returning `unit=False`, a
one-sided consistency check with no unreachable-target `unit=True` control.
"Same exponential regime" is a scope remark for these tiny jobs, not a theorem.
No systematic interval advantage is claimed.

## Accounting and limitations

- Factor-base construction: scan upward from a start, `O(B + p)` worst-case but
  `O(B)` for dense small-x starts; random control `O(B)`; toy only.
- Coverage enumeration: exact signed `m`-sum DP over `F_p` points, cost
  `O(min(p,(2B)^m))` group additions per family; all 24 random `B`-subsets
  (from one RNG stream, reused across `m=3,4`) and all interval families counted;
  duplicate interval sets are kept and noted, not treated as independent.
- `L_S` computation: schoolbook root product `O(B^2)` field ops.
- Gröbner: SymPy lex `S3` chain + exact `L_S` equations, per-job timeout 8 s,
  subprocess startup excluded from compute time; toy sizes `B<=3`, 12 jobs.
- Saturation: T101 `B=4,m=4` reaches `53/53` x-orbits for `interval_half`
  (random range `24..53`) and T1009 `B=2,m=3` all 24 random controls are
  saturated at `8/8`; differences shrink against the ceiling, so "no advantage"
  is partly a finite-toy saturation effect. All results are `p<=1009`, B<=4
  (coverage) / B<=3 (GB), `m in {3,4}`, tiny samples; no asymptotic or large-p
  extrapolation is justified.
- No preprocessing reuse, no multiple-target amortization, no special curves
  beyond the prime-order toy fixtures, no large-prime variation. No DLP
  relation-matrix rank/end-to-end benchmark is run in this script; the negative
  verdict rests on coverage, `L_S` degree/counting, and the toy GB sample.
- This is a **negative structured-factor-base test**. The small-x interval
  does have small integer coefficients in `L_S`, but `L_S` degree over `F_p`
  remains `B`; the observed elimination inertness is empirical at toy scale,
  and no sub-`B^3` solver, sub-rho result, or `n^{1/3}` algorithm follows.

**Verdict:** canonical small-x and shifted-interval factor bases do not beat
random factor bases in coverage or elimination; the small-coefficient effect is
real but inert over `F_p` at the tested toy scale. Practical non-Bernstein
prime-field `O(n^{1/3})` ECDLP remains open.
