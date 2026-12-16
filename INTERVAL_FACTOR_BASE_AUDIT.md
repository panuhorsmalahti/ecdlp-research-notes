# Independent adversarial audit: small-x / interval factor-base toy

Audited files: `interval_factor_base_toy.py`, `interval_factor_base_output.txt`,
`INTERVAL_FACTOR_BASE_TOY.md`, plus the reused helpers in
`structured_factor_base_scan_toy.py` (`make_fixtures`, `pfrom_roots`,
`signed_sum_table`, `run_gb_job`/worker). Read-only; only tiny inline checks
were run.

## Bottom line

The implementation is essentially correct for what it claims to compute: exact
signed `m`-sum x-orbit coverage, exact monic `L_S(X)=prod(X-s)` coefficients,
and SymPy lex `S_3`-chain Groebner jobs on reachable targets. The headline
negative result is supported at the toy scale: no interval family exceeds the
24-subset random-control maximum; the small-x interval does have small integer
`L_S` coefficients, but its degree over `F_p` is still `B`; and the tiny GB
sample shows no interval advantage. The overall objective status is unchanged:
negative structured-factor-base toy, with no `n^{1/3}` or sub-rho algorithm.

The note has been updated to correct the T1009 `[933,934]` explanation
(`P=3Q` from logs 394,469), add the GB target-selection caveat, and tighten the
`unit=False` wording. Remaining issues/caveats: the output still prints
`z=+0.00` when `sd=0` (hiding T1009 B=2 m=3 cov=5 vs all-8 controls), `status=None`
is not a real status field, the "24-seed" wording and non-independent/duplicate
interval families are imprecise, and interval bases are non-contiguous on-curve
scans with widths larger than `B`, not contiguous length-`B` intervals.

## Verified items

- **Fixtures/orbits:** `make_fixtures()` asserts prime group order
  `count_points(p,a,b)==n` and builds `orbit_xs` from scalar multiples
  `k=1..(n-1)/2` of `G`, asserting size `(n-1)/2`. Counts are 53 (T101, n=107),
  113 (T211, n=227), 506 (T1009, n=1013). Each x-orbit has two affine points
  (prime order is odd, so no `y=0`/2-torsion). Interval families are selected
  from `fx["orbit_set"]`; all printed x-values are on-curve x-orbits.
- **Signed m-sum coverage:** `signed_sum_table` starts from `{O: ()}`, adds
  each base point with both `y` signs for exactly `m` summands, with repetition
  allowed, deduplicating by group point. `reach_x` is the set of x-coordinates
  of finite reached points, so coverage is exact (no sampling). The point at
  infinity is tracked in `states` but excluded from `reach_x`; denominator
  `num_x_orbits=(n-1)/2` counts affine x-orbits only, so numerator/denominator
  are consistent. The `states` column includes infinity when reached.
- **L_S:** `pfrom_roots` multiplies `[(-r) mod p, 1]` low-to-high, monic degree
  `B`; `lpoly_stats` uses the same low-to-high convention, and the GB worker's
  `Lp(z)` uses `enumerate(coeffs)` low-to-high consistently. Centered
  coefficients use `c if c<=p//2 else c-p`. Output table entries match the
  printed random controls exactly. Example checked by hand: T1009
  `interval_0` B=5 roots `[0,1,2,4,5]` gives
  `X^5 - 12X^4 + 49X^3 - 78X^2 + 40X` (`max|coeff|=78`, `sum|coeff|=180`,
  zero constant term, `terms=5`).
- **Small integer coefficients:** For T1009 `interval_0` B=2..5, the output
  gives `(terms,max,sum)=(2,1,2),(3,3,6),(4,14,30),(5,78,180)`, while the 5
  random controls per B have much larger centered coefficients (ranges in the
  MD match the output exactly). The qualitative claim is real on this fixture;
  it is also only tested for `interval_0` on T1009 with 5 random seeds per B.
- **Cited collision logs:** Brute scalar logs relative to `G` confirm:
  - T211 `[130,132]`: logs `[4,12]`, so `12=3*4` (`Q=3P`); coverage `5` (m=3),
    `6` (m=4); output z = `-4.69` in both cases.
  - T101 `[73,76]`: logs `[16,8]`, so `16=2*8`; coverage `6` (m=3), `8`
    (m=4).
  - Additional spot check: T101 `interval_0` `[0,2]` has logs `[3,52]` and
    `2*52 = 104 = -3 mod 107`, i.e. a small-multiple collision too; coverage
    `6/8`.
- **GB mechanics/table:** For T101 (`p=101,a=59,b=6`), the worker uses the
  standard symmetric `S_3` chain (`m-1` `S3` equations linking `s_i` and
  target `T`) plus `L(x_i)` for each factor-base variable; this matches
  x-coordinate signed-sum reachability up to sign choices (appropriate since
  `reach_x` is already sign-quotiented). Representative MD table values match
  the output (times, `n_polys`, `max_deg`, `elim_deg`, `max_terms`). All 12
  printed jobs have numeric times, longest 3.662 s, under the 8 s per-job
  timeout; no timeout/error occurred in this output.
- **No coverage advantage (descriptive):** No interval row exceeds the
  corresponding random-control maximum; several tie the maximum (e.g. T101
  B=4 m=4 `interval_half` 53 = random max 53; T101 B=4 m=3 `interval_0` 41 =
  max 41; T211 B=3 m=4 `interval_shift_1` 42 = max 42; T1009 B=3 m=4 many 42
  = max 42). Largest positive printed z is `+1.47` (T101 B=3 m=4
  `interval_shift_2`), as stated. "Most" rows are within `±1` (96/105 by my
  count, or 89/98 if the seven `z=0.00` sd=0 rows are excluded), so that
  descriptive statement survives once the sd=0 artifact is noted.
- **GB non-advantage (descriptive):** Interval jobs are not consistently
  better; at B=3,m=3 interval `max_deg/elim_deg=5/5` versus random `2/2` and
  `1/1`; at B=3,m=4 interval is faster than both random jobs but has higher
  elimination degree (`5`) than `random_1` (`3`). "No systematic interval
  advantage" is consistent with the 12 jobs.

## Errors, overclaims, and missing caveats

1. **T1009 `[933,934]` — resolved in the updated note; keep labels explicit.**
   Output has m=3 coverage `5` and m=4 coverage `6`; the updated MD now gives
   logs `394,469` with `3*469 = 1407 ≡ 394 (mod 1013)` (`P=3Q`), matching the
   audit's independent check. Its "`5/6`" shorthand means `5` at m=3 and `6`
   at m=4, not one m=4 coverage fraction; the table entry `6–12 (the 6 is
   P=3Q)` correctly identifies the m=4 value. No remaining mathematical error
   here, just keep the m=3/m=4 convention explicit so `5/6` is not read as a
   fraction or as m=4 alone.
2. **`z = 0.0` when `sd = 0` is misleading.** T1009 B=2 m=3: all 24 controls
   have coverage `8` (`sd=0.00`), while `interval_shift_3=[933,934]` has
   coverage `5`; the code prints `z_vs_random=+0.00`, hiding a below-control
   result. With zero variance the z-score is undefined/infinite, not zero.
   T1009 B=2 m=4 instead uses `sd=0.41` and reports `z=-14.49`; such extreme
   normal z-scores from 24 bounded/discrete counts are unstable and should be
   treated descriptively, not as p-values. Also, interval family rows are
   correlated/duplicated (below), and no multiple-comparison adjustment is
   made.
3. **`status=None` is not a status field.** `run_gb_job`'s worker output has
   no `"status"` key; `res.get('status')` always prints `None`, including on
   success. It is not an error indicator, but the output format is ambiguous:
   timeout results also lack `t` (so `t=None` is the actual timeout tell).
   "All jobs completed" is true for this output (all `t` values numeric), but
   the reporting should print `timeout`/`error` explicitly and distinguish
   per-job compute time from subprocess wall time.
4. **Duplicate/non-independent interval families and misnamed "24 seeds".**
   - `make_families` draws duplicate interval sets in several rows: T101 B=3
     `interval_shift_1 = interval_shift_4 = [62,63,65]`; T101 B=4
     `interval_shift_1 = interval_shift_4 = [81,82,83,84]`; T1009 B=2
     `interval_shift_4 = interval_0 = [0,1]`. So there are fewer than 7
     distinct interval families in those rows and z rows are not independent.
   - The "24-seed random control" is 24 `rng.sample` B-subsets drawn from one
     RNG stream per fixture/B, not 24 separate seeds; the same 24 random
     families are reused for m=3 and m=4 (correlated rows). Phrase as "24
     random B-subsets", not "24 seeds".
5. **Intervals are not contiguous length-B intervals; widths/gaps vary.**
   `interval_from` scans integer x-values and keeps only on-curve x-orbits
   until B are collected; widths `max-min` are often much larger than B
   (e.g., T101 B=4 `interval_shift_2` width 9; T211 B=4 `interval_shift_1`
   width 13; T1009 B=3 `interval_shift_1` width 11). The code comment "random
   wrapped intervals of length ~B" is false. `interval_half` scans outward
   from `p//2`, also skipping gaps. Also `interval_0` is the first B on-curve
   x-values from 0, not literally the Semaev set `{0 <= x < p^{1/m}}` with its
   full size; it is a same-`B` adaptation. The MD acknowledges same-size B but
   should explicitly flag gaps/widths and duplicates, and fix the comment.
   `interval_from(..., step=-1)` is supported syntactically but no negative-step
   family is used (all `step=1`), and nonwrapped scanning breaks at boundaries.
6. **GB target-selection confound and tiny sample (caveat now added to MD).**
   `find_reachable_x` chooses `min(reach_x)`. Because T101 `interval_0`
   contains x=0, every interval GB job has target `T=0`; random jobs have
   targets 16, 9, 5, 10, 8, 8, 0, 2. Thus GB timings/degrees compare different
   target values, and `T=0` is a factor-base element (trivially reachable with
   repetitions/signs), not a matched non-base target. The updated MD now
   states this caveat, so the residual point is scope: only T101, B=2/3, m=3/4,
   one interval family (`interval_0`), and two random controls per row are
   tested; "same exponential regime" remains a broad phrase for 12 toy jobs,
   not a general theorem.
7. **`unit=False` interpretation (wording now tightened in MD).** All targets
   were chosen reachable and all jobs returned `unit=False`, which is the
   expected non-unit case for a reachable target in the algebraic-closure
   ideal. It validates consistency, not the converse: a non-unit ideal only
   says the variety is nonempty, and no `unit=True` control (unreachable
   target) was run here. The updated MD's "consistent with sign/multiplicity
   branches" wording is acceptable; keep the limitation that this is a
   one-sided consistency check.
8. **Small-coefficient effect and "inert over F_p" scope.** "Degree remains B
   over F_p" is exact for any B distinct roots, so rational-integer coefficient
   size alone cannot lower the polynomial degree in the `S_3`-chain over
   `F_p`. But "does not reduce elimination complexity" is supported only by
   the 12 toy GB jobs; it is not a theorem. `L_S` smallness is demonstrated
   only for T1009 `interval_0` (B=2..5, 5 random controls); shifted intervals
   and other fixtures are not reported for `L_S`. The random ranges in the MD
   are explicitly "typical" from 5 samples, which is fine but should stay
   labeled illustrative.
9. **"Accidental small-multiple collisions" not exhaustively verified.** The
   cited T211/T101/T101-interval_0/T1009 cases are verified above. Other low
   interval rows (e.g., T211 B=4 m=4 `interval_0` cov 60 vs mean 78, z=-1.21;
   T211 B=4 m=3 `interval_shift_3` cov 36; T211 B=3 m=4
   `interval_shift_2/3`; T211 B=2 m=4 `interval_shift_0` cov 9, z=-2.25) are
   not individually explained in the MD. The updated wording "the extreme
   negative outliers" is appropriately narrower than claiming all below-mean
   rows; still keep this as "examples checked; not every low row diagnosed"
   and note that `interval_0` T101 `[0,2]` (logs 3,52, `P=-2Q`) is another
   verified small-multiple case.
10. **Finite-toy saturation and generality caveats missing/understated.**
    T101 B=4 m=4 is near saturation: random range `[24,53]`, `frac` up to
    `1.0000` (53/53) for `interval_half`; T1009 B=2 m=3 is saturated at 8/8
    for every random control. Coverage differences shrink against the ceiling,
    so "no advantage" is partially a saturation effect. All results are
    p<=1009, prime-order only, B<=4 (coverage) / B<=3 (GB), m in {3,4}, tiny
    samples. No large-p or asymptotic extrapolation is justified; MD says
    prime-field toy and "no n^{1/3}", which is correct, but saturation should
    be listed with the accounting limits.
11. **Minor output artifact:** `interval_factor_base_output.txt` is UTF-16 LE
    with BOM (likely PowerShell redirection), not UTF-8; the read tool rejects
    it as binary. Prefer UTF-8 for portability/reproducibility. Not a math
    error.
12. **Coverage wording:** "x-coordinate coverage" excludes the point at
    infinity (consistent with denominator); state this explicitly. Signed sums
    allow repetitions, so base points themselves are trivially reachable with
    odd m (or via cancellations), which affects GB target selection as above.
    No algorithm or DLP relation-rank test is run in the interval script; the
    "no n^{1/3} route" verdict rests on coverage + GB toy evidence and the
    degree/counting argument, not on an end-to-end sub-rho benchmark.

## Proved / exact vs heuristic / empirical

**Exact or directly verified:**
- Prime-order fixtures and orbit counts (code asserts; counts consistent with
  printed fractions).
- Exact signed m-sum DP with repetitions/both signs, sign-quotiented x-orbits,
  infinity excluded from coverage numerator and denominator consistently.
- `L_S` construction is the exact monic product of roots, conventional
  low-to-high ordering, correct mod-p reduction in the GB worker; printed
  `L_S` statistics and random ranges match the output; T1009 `interval_0`
  small coefficients checked explicitly.
- Scalar-log collision examples: T211 `[130,132]` (4,12; Q=3P), T101 `[73,76]`
  (16,8; P=2Q), T101 `[0,2]` (3,52; P=-2Q), T1009 `[933,934]` (394,469;
  P=3Q mod 1013).
- Representative GB table numbers match output; 12/12 jobs have numeric
  completion times under 8 s (no timeout in this output).

**Empirical / heuristic / not proved:**
- "No interval coverage advantage": descriptive comparison to 24 random
  B-subsets on three tiny curves; no formal hypothesis test, multiplicity
  correction, or large-p evidence; saturation at B=4 affects sensitivity.
- "Same regime/no systematic elimination advantage": 12 jobs, one fixture,
  B<=3, mismatched min-x targets, no timeout stress cases (8 s never hit), no
  unreachable-target `unit=True` control; not evidence about asymptotic
  complexity.
- "Small coefficients inert over F_p": degree-B fact is algebraic; claims
  about elimination complexity/solver difficulty remain empirical and
  heuristic. Coppersmith proxy numbers quoted from prior work were not
  re-derived here.
- "Negative deviations are accidental small-multiple collisions": verified
  for cited examples; not exhaustively diagnosed for every low row; no
  ensemble-level proof that interval bases have no systematic finite-toy
  penalty.

## Objective status

**Unchanged / negative.** This is a structured-factor-base toy negative
result: canonical small-x and shifted/wrapped interval families show no
coverage or Groebner advantage over random controls at these tiny prime-order
toys, and their small integer `L_S` coefficients do not change the degree-`B`
algebraic problem over `F_p`. The audited files provide no `n^{1/3}` algorithm
and no sub-rho result; the MD's own verdict that practical non-Bernstein
prime-field `O(n^{1/3})` ECDLP remains open is consistent with the evidence.
