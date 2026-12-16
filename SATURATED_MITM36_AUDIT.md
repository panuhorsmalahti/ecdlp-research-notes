# Independent audit: saturated/early-stop 3+3 MITM for fixed arity `m=6`

Audited artifacts (current versions, 15 Dec 2026 ~04:47):
`saturated_mitm36_toy.py`, `saturated_mitm36_output.txt`,
`SATURATED_MITM36_CORRECTION.md`, and the patched sections of
`SUM_INDEXING_TRADEOFFS_TOY.md`, `BATCHED_WEDGE_QUERY_TOY.md`,
`EXT3_AND_REPRESENTATION_AUDIT.md`, plus remaining claims in
`RESEARCH_LOG.md`, `WEDGE_ADVERSARIAL_REVIEW.md`,
`WEDGE_LINE_INCIDENCE_TOY.md`, `sum_indexing_tradeoffs_toy.py` / `_output.txt`,
`STRUCTURED_NORM_ALGORITHMS.md`.

## Bottom line

**The early-stop correction is mathematically correct.** For fixed `m=6`, an
unlabelled random factor base of size `B`, and random targets
`R = uG + vQ`, generic 3+3 MITM with a full unordered triple-sum table `T3`
(`|T3| ~ B^3/6`) and early-stop random-order scanning has expected total
group-operation cost

```
build  Theta(B^3/6)  +  B relations * Theta(n/|T3|)  =  Theta~(B^3 + n/B^2),
```

balancing at `B = Theta(n^{1/5})` and giving **`Theta~(n^{3/5})`**. The
earlier `n^{2/3}` claim (and the "b=1/5 is invalid saturated" wording in
`SUM_INDEXING_TRADEOFFS_TOY.md` old lines 68-74, `BATCHED_WEDGE_QUERY_TOY.md`
old lines 55-66, `EXT3...` old lines 314-316, `RESEARCH_LOG.md` §36 old
lines 977-985 and the §38 "Reviewer erratum" lines 1054-1058) came from
charging a **full `B^3` table scan per target**, which is not the cost of the
early-stop protocol. It remains a valid *worst-case / non-early-stopping*
upper bound and gives `n^{2/3}` at fixed `b=1/6` (and at `b=1/5` the full-scan
model gives `B^4 = n^{4/5}`, not `n^{3/5}`).

For fixed `m=6`, the optimized generic full-table exponent over splits
`j=3,4,5,6` is `j/(2j-1)`: `3/5, 4/7, 5/9, 6/11`. **The best fixed-`m=6`
exponent remains `6/11 = 0.5455` (j=6, full 6-sum table), still worse than
Pollard rho `n^{1/2}` and far from `n^{1/3}`.** The `SUM_INDEXING` row
"full 3-sum table + scan 3-sums (3+3)" should therefore change from
`2/3 at b=1/6, space 1/2` to `3/5 at b=1/5, space 3/5` under the early-stop
protocol; the `j=4,5,6` rows (`4/7, 5/9, 6/11`) are unchanged (their optima
are in the sparse regime `b<=1/6`, where failed targets pay full scans and
early-stop gives the same exponent).

The current toy is a **generic prime-order group** 6SUM table baseline (no
Semaev polynomial, no algebraic oracle, no curve-specific decomposition).
It proves/demonstrates nothing about an `n^{1/3}` prime-field algorithm and
does not beat rho. All 12/12 current runs solve end-to-end, recover all
factor logs and `alpha`, and verify every witness; rerunning the current
script took ~8.1 s and reproduced all discrete output (only timings drift).

## Why the conflict arose: the four accountings

**(a) One relation per target, full-table scan `Q=B^3`, `A` targets.**
`A = n^{max(b,1-5b)}` random target attempts for `B` relations. Charging
`Q=B^3` per attempt gives `A*Q = max(n^{4b}, n^{1-2b})`.
For `b=1/6`, `A=B=n^{1/6}`, so `A*Q=B^4=n^{2/3}`. For the formal balance
`3b=1-2b` (`b=1/5`), `A=B=n^{1/5}` and full scan gives `B^4=n^{4/5}`.
So the old "b=1/5 invalid saturated -> best at b=1/6 -> 2/3" statement is
correct **only inside the full-scan-per-target model**. It is not the cost of
the early-stop algorithm. (In the sparse regime `b<1/6`, failures dominate
and `A*Q=n^{1-2b}` is tight up to constants because almost every attempt
exhausts the table; at `b=1/6` the two models agree numerically since
`n/B^3 = B^3 = n^{1/2}`.)

**(b) Early-stop scanning, including failed targets.** For a random target,
each scanned table key `a in T3` satisfies `R-a in T3` with probability
`|T3|/n`. If a target is representable, the matching keys form a set of
mean size `M^2/n` (`M=|T3|`), so the expected number of scanned entries to
first match is `~ M/(M^2/n) = n/M = 6n/B^3` (up to constants). A failed
target pays a full `M` scan; its failure probability is
`exp(-Theta(C(B+5,6)/n))` (equivalently `~exp(-Theta(B^6/(720n)))` in the
random-sumset model), so failed attempts cost `M * exp(+Theta(C(B+5,6)/n))`
per relation. At the optimum `B~n^{1/5}`, `C(B+5,6)/n ~ B/20 >> 1`, failures
are exponentially rare, and per-relation expected scan cost is `~n/|T3|`.
Multiplying by `B` relations gives `n/B^2`, balancing `B^3` at `B^5=Theta(n)`
and total `Theta~(n^{3/5})`. In the sparse regime `b<1/6`, failures dominate:
attempts per relation `~C(B+5,6)^{-1} n` and each failed scan costs `M`, which
also yields `Theta~(n/M)` per relation (different constant, same exponent).
In both regimes the total exponent formula `max(B^3, n/B^2)` (or
`max(n^{3b}, n^{1-2b})`) is right for early-stop random targets. The naive
`n/|T3|` per relation has a constant-size correction (order 20) in the sparse
regime from multiset partitions of 6-sums; constants do not affect the
exponent or the `Bopt` derivation at the saturated optimum.

**(c) Multiple witnesses per target / rank-gauge.** In the current toy each
attempt draws fresh independent `u,v in Z_n^*`; distinct `v` values mean
each row has an independent `-v` coefficient on `alpha`. Full rank `B+1` is
achieved on all 12 runs. If one instead collected many witnesses for the
*same* `(u,v)` target, all rows would share the same `-v` alpha coefficient
and the same RHS `u`; their coefficient vectors lie on the affine hyperplane
`w . logs = u + v alpha`, so their span has dimension `<= B < B+1` and the
system is singular (null vector `(logs, alpha + u/v)`), failing to determine
`alpha`. Even with the same group target R but fresh `(u,v)` decompositions,
generic rows can be full rank, but this is unnecessary; fresh random `(u,v)`
per relation is the clean fix, and the toy does that. Multiple witnesses per
target are not needed for the `n^{3/5}` bound: one witness per random target
is enough, and failures are handled by new attempts.

**(d) Effect on tables.** The `full 3-sum table + scan 3-sums` row changes
`2/3 -> 3/5` for early-stop random targets (best `b=1/5`, space `3/5`).
`j=4,5,6` rows stay `4/7 at 1/7`, `5/9 at 1/9`, `6/11 at 1/11`; fixed-`m=6`
best remains `6/11`. In `SUM_INDEXING`, the general early-stop formula is
`build B^j + B*(n/B^j) = B^j + n/B^{j-1}`, balanced at `B^{2j-1}=n`,
exponent `j/(2j-1)`; equivalently `max(n^{jb}, n^{1-(j-1)b})`, not
`max(P, A*Q)` with `Q=B^{6-j}` (for j=3 that gave `2/3`). Batched wedge 4+2
stays `4/7`, Fiat-Naor k=4 `6/11`, FN k=3 via `<=2N` queries `4/7`, DG k=4
`0.6316`, DG k=3 `0.75`; none is sub-rho or sub-`6/11` for fixed `m=6`, and
none reaches `n^{1/3}`. Oracle-frontier and other wedge/algebraic claims are
unaffected; only statements calling the generic optimized 3+3 baseline
`2/3` need the `3/5` qualification (fixed-beta/full-scan still `2/3`).

## Verified numbers and code audit (current files)

- **Reproducibility:** `python saturated_mitm36_toy.py` ran in ~8.1 s, exit 0;
  all discrete fields match the current output file; only timing columns
  differ slightly.
- **Current `B_mode=opt` (`B=ceil((36n)^{1/5})`):** 6/6 solved, ranks
  `B+1/B+1`, `logs_ok=True`, all witnesses verified:
  - T101 n=107 B=6 |T3|=51 build=77 att=7 succ/fail=7/0 scans=12 scan/succ=1.7 scans/row=1.7 match_mean=24.31 succ_rate=1.000
  - T211 n=227 B=7 |T3|=73 build=112 att=8 8/0 scans=25 scan/succ=3.1 scans/row=3.1 match_mean=23.48 succ_rate=1.000
  - T1009 n=1013 B=9 |T3|=159 build=210 att=10 10/0 scans=96 scan/succ=9.6 scans/row=9.6 match_mean=24.96 succ_rate=1.000
  - T16 n=65003 B=19 |T3|=1320 build=1520 att=25 23/2 scans=4023 scan/succ=60.1 scans/row=174.9 match_mean=26.80 succ_rate=0.920 verify=23/23
  - T20 n=550657 B=29 |T3|=4479 build=4930 att=34 30/4 scans=23854 scan/succ=197.9 scans/row=795.1 match_mean=36.43 succ_rate=0.882 verify=30/30
  - T24a n=16782299 B=58 |T3|=34186 build=35931 att=62 59/3 scans=132434 scan/succ=506.4 scans/row=2244.6 match_mean=69.64 succ_rate=0.952 verify=59/59
- **Current `B_mode=sixth` (`B=ceil(n^{1/6})`):** 6/6 solved, ranks full,
  logs/alpha verified; T24a B=17 |T3|=969 att=3211 succ/fail=18/3193
  scans=3095750 scan/succ=96.3 scans/row=171986 match_mean=0.06 rank 18/18.
  (T20 has 12 successes for 11 columns: two dependent rows are correctly
  skipped by the incremental reduction while `len(basis)<ncols`; loop still
  ends at full rank 11/11. Not a bug, but `successes` can exceed rank.)
- **Lexicographic ordering bias fixed:** current `keys = list(table.keys())`
  followed by one `rng.shuffle(keys)` (lines 185-192) removes the earlier
  lexicographic first-witness clustering. The old unshuffled output had
  scan/succ ~30-4x larger than `n/M`; current `scan/succ_tgt` matches
  `n/|T3|` closely at large fixtures (T24a: 506.4 vs `n/M=491`, `B^2/6=561`;
  T20 197.9 vs `n/M=123`; T16 60.1 vs `n/M=49`). A single fixed shuffle plus
  random cyclic start is still not a fresh random permutation per target
  (matching keys may cluster within the shuffled order, and starts correlate
  across targets), but the shuffle removes the structural bias and the
  measured values are consistent with the random-order expectation. Cost is
  only one O(M) shuffle.
- **Witness verification:** every found pair `(aa, rem)` is re-summed from the
  six stored factor indices and compared to `R`; all current runs show
  `verify=N/N`. Note: the code records `verified_ok` but does not reject a
  failed witness before adding the row; on these fixtures none fail, but a
  robust implementation should assert/continue on verification failure.
- **Failed targets are included:** `total_scans` contains all scans for
  failed targets; `scans/row` = `total_scans/successes` includes them, while
  `scan/succ_tgt` excludes them (`scans_success/successes`). The patched
  output labels both clearly. T16/T20/T24a failures are genuine (random
  target not in the 6-fold sumset; coverage probability
  `~1-exp(-C(B+5,6)/n)` gives expected failure fractions at these B; e.g.
  T24a `C(63,6)/n=67.9M/16.78M=4.05`, `exp(-4.05)=1.7%` vs observed 4.8%
  with small sample, T20 `C(34,6)/n=2.44`, `8.7%` vs 11.8%, T16
  `C(24,6)/n=2.07`, `12.6%` vs 8%). These failures dominate T24a scans
  (3 failed targets cost `3*34186=102,558` of 132,434 scans), so the
  asymptotic `n/|T3|` estimate is not yet cleanly visible in total scans;
  `scan/succ_tgt` isolates it.
- **`build_adds` counting:** `build_triple_table` computes `Pi+Fj` once per
  `i<=j` (C(B+1,2) adds) and `Pij+Fk` once per `i<=j<=k` (C(B+2,3) adds),
  including duplicate sums skipped from the hash table. Total
  `C(B+2,3)+C(B+1,2) ~ B^3/6`; e.g. B=58: 34,220+1,711=35,931 (matches
  output), table distinct keys 34,186 (collisions match random expectation).
  So it is **1 add per unordered triple-with-repetition plus 1 per pair**, not
  "2 adds per unordered triple" as `SATURATED_MITM36_CORRECTION.md` line 138
  says.
- **`Bopt=ceil((36n)^{1/5})`:** with `|T3|~B^3/6` and saturated expected
  scans/relation `n/|T3| = 6n/B^3`, `B` relations cost `6n/B^2`; balancing
  `B^3/6 = 6n/B^2` gives `B^5=36n`, `B=ceil((36n)^{1/5})`. Correct; the
  `36` comes from `(1/6)*(6)`, i.e. one factor 6 from unordered triples and
  one from `M/(M^2/n)`. (Sparse-regime failed-attempt constant is ~20x
  larger, but the optimum is saturated so the balance constant is the
  saturated one.)
- **Target generation estimate:** `target_mul_adds += 2*(2*floor(log2 n)+2)`
  per attempt (all attempts, including failed). `mul` does `bit_length(k)`
  doublings and `popcount(k)` additions per scalar multiplication, so two
  scalars average ~`3 log2 n` adds vs estimate `4 log2 n + 4`; the extra
  final point addition is not counted. This is a slight overestimate for
  large n and omits hash costs / modular inversions (all hidden by `tilde-O`
  and by group-add counting). It is not an undercount; linear algebra and
  key-list/shuffle costs are omitted (small in the toy).
- **Slopes:** current opt slope is `0.548` (previous unshuffled run 0.572),
  both below asymptotic `0.600`; over the three largest fixtures the pairwise
  slopes are noisy (T16->T24a ~0.575, T20->T24a ~0.501, T16->T20 ~0.695),
  driven by ceil(B), finite-size constants, the `B^3/6` vs `B^6/720`
  corrections, and failure-scan terms. Not evidence against `3/5`; the toy
  range is too small for a clean exponent fit. Sixth-mode slope is `0.707`,
  asymptotic fixed-`b=1/6` exponent is `2/3=0.667` (ceil/finite-size inflate
  it). **Script line 324 prints `(asymptotic 3/5=0.600)` for both modes**;
  in `B_mode=sixth` this label is wrong and should read `(asymptotic fixed
  b=1/6: 2/3=0.667)`.
- **Linear algebra/gauge:** rows are `sum_i c_i e_i - v*alpha = u mod n`
  with `c_i` multiplicities of the six indices. Incremental `reduce_row`
  eliminates existing pivots in sorted column order, normalizes pivot to 1;
  `solve_from_basis` back-substitutes descending pivots. At full rank
  `B+1` all columns are pivots, so there are no free columns; `sol` is the
  unique solution and `logs_ok` checks all `B` factor logs against
  `true_logs`, plus `[alpha]G=Q` and `alpha==alpha_true`. All 12 runs pass
  `solved=True, logs_ok=True, rank=ncols`. Distinct random `v` per row
  fixes the all-ones/alpha gauge; `v` is nonzero mod prime `n` so `-v` is
  invertible. Fixture orders `n` are used as prime moduli (all tests pass
  inverses/solves).

## Errors / remaining inconsistencies and exact edits

1. **`SATURATED_MITM36_CORRECTION.md` line 138 (scope/cost bullet):**
   says "triple-table build additions (2 adds per unordered triple)". Change
   to: "triple-table build additions: one add per pair `(i,j)` (`C(B+1,2)`)
   plus one add per unordered triple `i<=j<=k` (`C(B+2,3)`), total
   `~B^3/6`, including duplicate sums skipped by the table". Also optional
   precision at lines 87-90: replace "`~e^{-B/20}` failure probability" with
   "failure probability `~exp(-C(B+5,6)/n) = exp(-Theta(B/6! * n^{-1}...))`,
   leading `~e^{-B/20}` asymptotic at `B=(36n)^{1/5}`; observed failures
   (2/25, 4/34, 3/62) are consistent with this finite-size coverage" and
   note failed scans dominate T24a total scans, while `scan/succ_tgt`
   matches `n/|T3|`.
2. **`saturated_mitm36_toy.py` line 324:** mode-independent label
   `(asymptotic 3/5=0.600)` is wrong for `sixth`; print mode-specific
   `asymptotic 3/5=0.600` for `opt` and `asymptotic fixed b=1/6: 2/3=0.667`
   for `sixth` (and regenerate output line for sixth). Also consider
   asserting `S==R` before row insertion (currently only counted).
3. **`sum_indexing_tradeoffs_toy.py` lines 203-209, 265-272 and
   `sum_indexing_tradeoffs_output.txt` lines 38, 43:** still implement/print
   the old full-scan `Q=B^{6-j}` model (`full 3-sum ... 2/3 at b=1/6`,
   "full_jsum j=3 giving 3/5 is for 3-summand relations"). Update the scheme
   query exponent for `j<=5` to early-stop
   `min((6-j)*b, max(0, 1-j*b))` (equivalently cap per-relation query by
   `n/B^j`), which yields j=3: `3/5 at b=1/5, space 3/5`; j=4: `4/7`;
   j=5: `5/9`; j=6: `6/11`. Change printed lines 266-272 to state the
   early-stop formula and that `3/5` is valid for both 3-summand full table
   and fixed-m=6 3+3 early-stop, while `2/3` is fixed `b=1/6`/full-scan.
   Regenerate the output. (The prose `SUM_INDEXING_TRADEOFFS_TOY.md` lines
   58 and 68-85 is already patched, but its opening model line 51
   `Total time = max(P_time, A*Q)` still describes the old full-scan model;
   change to "Total time = build + early-stop expected query per target,
   with failed targets exhausting the table; `A*Q` only for full scans."
4. **`WEDGE_LINE_INCIDENCE_TOY.md` lines 109-110:** update the two table
   rows: Generic 3+3 MITM: `Theta(B^3)` table, expected query `~n/B^3 =
   O(B^2)` at optimum (early stop; full scan `B^3` worst-case), total
   `n^{3/5}` optimized at `b=1/5`, and `n^{2/3}` at fixed `b=1/6`/full scan.
   Full j-sum row: `j=3: 3/5 (optimized early-stop; 2/3 fixed b=1/6/full
   scan); j=4: 4/7; j=5: 5/9; j=6: 6/11`.
5. **`RESEARCH_LOG.md`:**
   - §34 lines 929-930 currently say "generic 3+3 optimizes n^{3/5} (b=1/5)
     better" in a sentence whose earlier version had "better" reversed;
     clarify "worse than 4+7/4/7": replace with "generic 3+3 early-stop
     optimizes to `n^{3/5}` at `b=1/5` (`n^{2/3}` at fixed `b=1/6`/full
     scan), which is worse than 4+2 `n^{4/7}`, not better."
   - §36 lines 977-985: replace the old claim with the corrected accounting:
     "full j-sum table + early-stop scan: `max(B^j, n/B^{j-1})`, balance
     `b=1/(2j-1)`, exponent `j/(2j-1)`; j=3 -> 3/5 at b=1/5, j=4 -> 4/7,
     j=5 -> 5/9, j=6 -> 6/11; 2/3 was fixed b=1/6/full-scan; best fixed m=6
     remains 6/11; see saturated_mitm36_toy.py." Delete old sentence lines
     984-985 claiming b=1/5 invalid.
   - §38 line 1027: change "j=3..6 exponents 2/3,4/7,5/9,6/11" to
     "j=3..6 early-stop exponents 3/5,4/7,5/9,6/11 (j=3 fixed-b/full-scan
     2/3)".
   - §38 lines 1054-1058: remove/replace the "Reviewer erratum" block. It is
     the incorrect old claim; replace with an erratum note that early-stop
     3+3 for fixed m=6 is `3/5` at `b=1/5`, `2/3` only fixed-b/full-scan,
     and `WEDGE_ADVERSARIAL_REVIEW` lines 35/84 should be read in that
     corrected sense.
6. **`WEDGE_ADVERSARIAL_REVIEW.md`:** line 9 is consistent (`n^{3/5}`
   optimized, `n^{2/3}` fixed-beta). Line 35 already has the correct
   early-stop formula `max(n^{3b}, n^{1-2b}) -> 3/5`, but add "(expected
   early-stop random order; full scan gives `2/3` at `b=1/6`, `4/5` at
   `b=1/5`)" and note query cost is expected `n/B^3`, not worst-case.
   Line 40/63 "total `B` targets `Omega(B^4)=n^{2/3-o(1)}`" holds only at
   fixed `b=1/6`/worst-case full scan; under early-stop randomized relation
   collection at `b=1/5` total is `n^{3/5}` (so qualify the conditional
   lower-bound sentence, not the per-target 6SUM statement). Line 73: the
   parenthetical "best full-table exponent should be n^{4/7} (for j=4;
   5/9 for j=5, 6/11 for j=6), not n^{3/5} if optimizing j" is internally
   wrong because `6/11 < 4/7`; change to "best fixed-m=6 full-table exponent
   is `6/11` (j=6); j=4 gives `4/7`, j=5 `5/9`, j=3 `3/5` early-stop".
   Line 84: replace "generic 3+3 threshold `B^3` per target" with
   "worst-case/full-scan threshold `B^3` per target; random-order early-stop
   expected query `~n/B^3 = 6n/B^3` (at `b=1/5`, `~B^2`), total `n^{3/5}`".
7. **`STRUCTURED_NORM_ALGORITHMS.md` lines 96, 166-177** (and any "generic
   baseline remains `n^{2/3}` total" wording): qualify as "`n^{2/3}` at
   fixed `b=1/6` / worst-case full scan; `n^{3/5}` optimized early-stop 3+3
   at `b=1/5`"; best fixed-m=6 is still `6/11`; no sub-rho/cube-root change.
8. **`BATCHED_WEDGE_QUERY_TOY.md` lines 52-54:** the fixed-`b=1/6` sentence
   "per-target scan `B^3`, attempts `~B`, total `B^4=n^{2/3}`" is correct at
   fixed `b=1/6` (there `n/B^3=B^3`), but it should say "full-scan/worst-case
   per-target `B^3`; early-stop expected scan at `b=1/6` is also `n/B^3=B^3`";
   lines 55-72 and verdict 83-85 are already consistent. `EXT3...` erratum
   lines 530-544 is consistent with the correction; no change needed there.

## Exact recommended log update (for `RESEARCH_LOG.md`, replace §38 erratum block lines 1054-1058 with):

```
- **Erratum (3+3 early-stop, post-review audit):** the earlier statement
  that fixed-m=6 generic 3+3 minimizes at b=1/6 with n^{2/3} assumed a full
  B^3 table scan per target.  With a full unordered triple-sum table
  (|T3|~B^3/6) and random targets scanned in random order with early stop,
  expected scanned entries per relation is ~n/|T3| = 6n/B^3 (failed targets
  that exhaust the table included), so total work B^3 + B*(6n/B^3)
  balances at B^3/6 = 6n/B^2 => B^5=36n (b=1/5) and gives Theta~(n^{3/5}).
  The n^{2/3} figure is the fixed b=1/6 value or the full-scan-per-target
  cost.  For fixed m=6, optimal splits j=3..6 give 3/5 (at b=1/5),
  4/7 (b=1/7), 5/9 (b=1/9), 6/11 (b=1/11); best fixed-m=6 remains 6/11,
  still worse than rho n^{1/2} and far from n^{1/3}.  Verified end-to-end by
  saturated_mitm36_toy.py (12/12 solved, full rank/logs/alpha, all
  witnesses verified; generic group baseline, no Semaev/algebraic oracle).
  See SATURATED_MITM36_AUDIT.md and SATURATED_MITM36_CORRECTION.md.
```

## Proved vs heuristic / scope

**Proved or directly verified**
- `build_adds = C(B+2,3)+C(B+1,2) ~ B^3/6`; triple-table distinct-key
  count/collisions and all per-fixture ranks, logs, alpha, witness
  verifications in the current output (and reproduced by rerunning).
- Incremental reduction/back-substitution solves the full-rank system over
  `Z_n` correctly on all 12 runs; distinct random `v` fixes the alpha gauge;
  same-`(u,v)` multi-witness collection is rank-deficient (`rank<=B`).
- Deterministic exponent algebra for the early-stop protocol:
  `max(n^{3b}, n^{1-2b})` balances at `b=1/5 -> n^{3/5}`; general split
  `j` gives `j/(2j-1)`; fixed-m=6 min over `j<=6` is `6/11`.
- Full-scan-per-target model gives `2/3` at fixed `b=1/6` and `4/5` at
  `b=1/5`; it is an upper bound, not the expected cost of early-stop.
- The toy is generic (no Semaev polynomial, no algebraic oracle, no
  preprocessing beyond the shared table); `n^{3/5} > n^{1/2} > n^{1/3}`.

**Heuristic / expected / not proved**
- Expected scan count `~n/|T3|` and failure probability
  `exp(-C(B+5,6)/n)` assume random-sumset / independent-sum behavior of the
  factor-base `T3` and random targets (not a worst-case guarantee). For
  adversarial or structured factor bases, scan time can be as large as a
  full `|T3|` scan per target; the toy uses random nonzero multiples of `G`
  and random `u,v`.
- The constant `Bopt=ceil((36n)^{1/5})` uses saturated constants
  `|T3|~B^3/6` and mean matches `M^2/n~B`; finite-size corrections shift
  constants and measured slopes. Slopes 0.548/0.707 over toy sizes are not
  asymptotic exponent proofs; the exponent claim is analytic/model-level.
- The single fixed shuffle plus random cyclic start approximates random
  order; it is not an independent random permutation per target. Residual
  order clustering could affect constant factors (not the exponent); a
  per-target shuffle/random permutation would remove that caveat.
- `target_mul_adds` is a rough estimate (slightly high for large n, omits
  hash/inversion costs and final point add); total_adds is a group-add proxy,
  not wall-clock or strict field-multiplication accounting.
- No claim is made that `n^{3/5}` is optimal among all generic algorithms or
  that any generic method beats rho; fixed `m=6` best full-table `6/11` is
  still > `1/2`; prime-field `n^{1/3}` remains open and would require
  algebraic/Semaev structure not present in this baseline.
