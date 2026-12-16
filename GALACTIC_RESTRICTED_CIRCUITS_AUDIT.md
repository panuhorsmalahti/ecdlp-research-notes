# Adversarial audit: `GALACTIC_RESTRICTED_CIRCUITS_OPTION.md`

**Audited files:** `GALACTIC_RESTRICTED_CIRCUITS_OPTION.md`, `galactic_restricted_circuits_toy.py`,
`galactic_restricted_circuits_output.txt` (captured output is UTF-16LE, reported ~17 s).

**Audit artifacts:** full rerun `python -B galactic_restricted_circuits_toy.py` (exit 0, **13.0 s** wall),
independent naive integer convolutions for the main and mixed fixtures, independent actual-curve
brute force for the tiny fixtures, target-generation replay, and a log-coordinate sparse-DP timing
control. Output was written only to the approved temp directory. No existing repo file was modified;
this audit is the only new file.

## Bottom line

**The core claim is correct and the main exactness/accounting results reproduce.** For
`R = [d](P1+...+P6)` on cyclic `Z/n`, `d=2^j | n`, the output lies in `<[d]G>` of size `n'=n/d`;
preprocessing needs only an `n'`-entry subgroup log table (`n'` additions), `B*j` leaf-projection
doublings, and a length-`n'` 6-fold cyclic convolution. On the main x-interval fixture the
independent naive convolution equals the NTT distribution on all 128 quotient labels, sums to
`96^6 = 782,757,789,696`, and all 96 targets match. The mixed `[128]/[64]` case also checks out
independently on all 128 labels/targets. All rerun rows printed `exact=True`; every deterministic
operation count and byte count matched the captured output exactly; times and ratios vary with host
load but preserve every qualitative winner.

There are **no numerical or exactness errors in the main/mixed/tiny-count results**, and scope
language is honest (no practical ECDLP, no `O(n^(1/3))`, no Kaarelson/Anthropic claim). However,
several **overstatements/corrections** should be recorded: a wrong `n'=8` label for the tiny mixed
test (actual `16`), doc wording claiming actual-curve brute force where the script uses log
arithmetic, inflated headline speedups from a weak unprojected `DPfull` baseline and asymmetric
primitive costs, an invalid/inconsistent "MITM build floor", and several analytic barriers presented
in the table without being measured here.

## Verified

- **Curve/fixture facts.** `p=8191=2^13-1` prime, `E: y^2=x^3+x`, `G=(6,4555)` on curve, order
  `8192`; `build_group_table` enumerates all 8192 points and closes at `O`. `H=[64]G=(1227,2592)`
  has order `n'=128`; subgroup enumeration costs 128 adds and returns `O` at index 0.
  `x_interval_factor_base(8191,1,85)` has `B=96` distinct points. For random `F`, `F32` reproduces
  from seed `20261215`.
- **Quotient identity.** Independently checked `log_H([64]P) == log_G(P) mod 128` for all 96
  leaves. Projection cost is `96*6=576` additions; subgroup table 128; generator 6; total
  `710 gadd`, matching the output.
- **Main fixture (`x<85_j6`, B=96, j=6, n'=128).** Independent naive integer 6-fold cyclic
  convolution on the quotient histogram equals `QuotientFourierCounter.dist` on **all 128**
  entries; sum `= 96^6 = 782,757,789,696`; max bin `6,120,170,706 > q1 = 998,244,353`, so the
  second NTT prime is genuinely needed here (CRT product `~1.0028e18 > B^6 ~7.83e11`). Replaying
  seed `7300` reproduces 96 targets, all in the subgroup (`log_G(R) % 64 == 0`), all positive, and
  `count(R) == dist[log_G(R)//64]`. Captured numbers match the doc: DPproj 49.91 ms / 56,928 adds /
  80.0 KB; MITM 208.38 ms / 169,616 adds / 71.6 KB; NTT 1.63 ms / 710 gadd + 4,864 modmuls /
  48.8 KB (1792 butterflies); DPfull 4,219.31 ms / 2,754,528 adds / 5,901.7 KB; ratios 30.6x,
  127.8x, 2588.5x are arithmetically correct from those timings. `DPfull` entries 36,373 and
  `ops = 2,705,376` check out (layers `[1,96,3508,8192,8192,8192,8192]`), pushforward 49,152 adds.
- **Mixed gates (`[128]` left, `[64]` right, B=32, K=32).** `jg=6, n'=128, e=(2,1)`; independent
  naive convolution of `fL` (weight 2) and `fR` (weight 1) matches `qmix.dist` on all 128 entries,
  sum `=32^6=1,073,741,824` (max 8,406,879), and all 32 seed-7500 targets match via `log_G(R)//64`.
  Captured: NTT 1.79 ms, 326 gadd + 6,656 modmuls, 43.6 KB; MITM 19.68 ms, 15,296 adds (13,024
  build + 32*64 query + 224 projection), 42.7 KB; DPproj 16.98 ms, 13,408 adds, 93.3 KB; ratios
  9.5x / 11.0x correct.
- **Remaining rows.** Re-run reproduced all exact rows, deterministic adds/entries/bytes/gadd/
  modmuls/butterflies. Random dense control (B=96): 47.7x DP / 230.1x MITM captured. Sparse flip
  B=16: `j=0` MITM 10.07 ms beats NTT 113.05 ms; `j=6` NTT 1.04 ms beats MITM 3.48 ms and DPproj
  4.86 ms; doc numbers match. Rerun (slower host state): main NTT 1.98 ms vs MITM 279.59 ms
  (141.4x) vs DPproj 75.02 ms (37.9x) vs DPfull 4,937.24 ms (2,496.5x); sparse B=16 `j=0` MITM
  22.39 ms < NTT 108.66 ms; `j=6` NTT 1.02 ms vs MITM 4.65 ms vs DPproj 8.04 ms; mixed NTT 1.82 ms
  vs MITM 22.11 ms vs DPproj 18.57 ms. All winners unchanged.
- **Tiny fixtures.** Independent brute force using `brute_actual_points` (actual curve additions)
  matches `brute_distribution_logs` and NTT/DP/MITM on all 32 points for x-interval `X=7,B=6`
  (`d=1`, `d=4`, sum 46,656) and for random `|F|=4` mixed gates `[4],[2]` (sum 4,096). Note the
  script itself does **not** call `brute_actual_points`; the independent run closes that gap.
- **Shared doubling DAG.** `S=P1+P2, R=[2]S` brute distribution differs from naive independent
  4-leaf convolution on 14 of 32 points (`sum 16` vs `sum 256`); the naive expansion is indeed a
  different count, not merely slower. The doc's negative claim is verified as a counterexample.
- **Prime-order / scope claims.** In prime order `n`, every nonzero `[d]` is an automorphism
  (image all of `G`), so no nontrivial low-rank scalar gate exists; the mechanism needs
  `gcd(d,n)>1`, i.e. composite order. The doc repeatedly disclaims practical ECDLP, smooth-order
  weakness (Pohlig-Hellman), info loss to the image subgroup, and any `O(n^(1/3))` claim. These
  statements are correct and appropriately scoped.

## Errors and corrections

1. **Wrong tiny mixed quotient size (minor output/doc error).** `tiny_verification` prints
   `mixed gates [4],[2] (n'=8)`, but with `j1=2,j2=1,jg=1,n=32`, `n'=32/2=16`; `qmix.nprime` is
   actually 16 (`e=(2,1)`). All comparisons are still exact on all 32 points; only the hard-coded
   label `8` in the print at script line 548 is wrong. The captured output inherits the error.
2. **"Brute over curve additions" wording (minor doc/implementation mismatch).** Doc lines 137-143
   say tiny brute force uses actual curve additions over all `46,656` / `4,096` tuples. The script
   only calls `brute_distribution_logs` (integer log sums via the cyclic table); `brute_actual_points`
   is defined but unused. I independently ran actual-curve brute force and it agrees on all points,
   so the counts are right, but the doc should either say "log-table brute force (independently
   cross-checked against actual-curve additions)" or call `brute_actual_points`.
3. **"Coefficient-aware == brute" tiny check is near-tautological (presentation).** The script
   builds `pair_double` directly by brute force, then recomputes `pair_dist` and pushes it through
   `[2]`, comparing back to `pair_double`. That checks consistency of a direct pushforward with
   itself, not an independent coefficient-aware algorithm. The meaningful negative test is
   `naive4 != pair_double`, which is valid.
4. **`2588x` vs `DPfull` is not the fair exhaustive-baseline comparison (substantive framing).**
   `DPfull` is deliberately kept on the full 8,192-state group with an explicit 49,152-add
   pushforward; it does not exploit the quotient projection, while NTT/DPproj/MITM do. It is a
   legitimate exhaustive contraction of the original circuit, but not the strongest one. The
   strongest exhaustive baseline is `DPproj` (49.91 ms, 30.6x), which already performs the quotient
   collapse. Most of the `2,588x` is the quotient-collapse effect (8192 -> 128) plus an unprojected
   DP, not an NTT-vs-best-exhaustive speedup. Headline should be **30.6x vs projected DP, 127.8x vs
   projected MITM**; `2,588x` should be explicitly labeled "vs unprojected full-group DP only".
5. **Wall-clock speedups are inflated by asymmetric primitive costs (substantive cost-model
   caveat).** DPproj/MITM as implemented add elliptic-curve points (each a modular inverse in
   `add`), while NTT does modular multiplies; the doc acknowledges this in "Honest limits" but the
   verdict still quotes 30.6x/127.8x as total-work wins. Once the `n'=128` quotient log table exists,
   a baseline can also compute in `Z/n'` with cheap integer additions. A quick fair log-coordinate
   sparse DP (paying the same 128-add subgroup table + 576 projections, then integer dict convolution)
   ran in **~6.7 ms** on this host, versus captured NTT 1.63 ms: roughly **4x**, not 30.6x.
   Deterministically, NTT uses `710 + 4,864 = 5,574` counted primitives vs DPproj 56,928 (10.2x) and
   MITM 169,616 (30.4x), not 30.6x/127.8x. The NTT win remains real on every judged metric, but its
   magnitude is cost-model dependent.
6. **"Holds in both wall time and deterministic counts on every winning row" is false for raw
   counts (minor overclaim).** At sparse `B=16, j=6`, NTT counts `230 gadd + 4,864 modmuls = 5,094`
   primitives versus MITM `3,048 gadd`; unweighted MITM has fewer counted operations (NTT wins only
   because a Python modmul is much cheaper than an EC addition, and on wall time 1.04 vs 3.48 ms).
   vs DPproj 7,424 NTT still has fewer raw ops. The claim needs "under the weighted cost model"
   qualification.
7. **MITM/support "floor" formula is inconsistent / not achieved by the implementation (analytic).**
   Section "Structural view" says the balanced cut gives `min(B^3/6, |H_S|)` build work, but the
   implemented `Sigma3Counter` always enumerates `C(B+2,3)+C(B+1,2) = 156,752` additions at B=96 even
   though the triple table has only `n'=128` entries. `min(B^3/6, |H_S|)` is a cardinality cap on
   the table, not a bound on the work needed to construct it without convolution/Fourier (which is
   the competing method). The doc's threshold `n' log n' < B^3/6 + K*min(B^3/6,n')` then uses the
   uncapped `B^3/6` for build, inconsistent with its own floor text. The NTT-win condition and the
   main-row conclusion survive either way, but the "MITM floor" should be stated as an enumeration
   cost `~B^3/6`, with `min(...,|H_S|)` only for table support/query work.
8. **Unmeasured/analytic rows in "Explored families and status" (minor overclaim by presentation).**
   No code/output here measures: repeated-DAG memoization, multi-target prefix sharing, bounded
   treewidth, one-sided low-rank gates, coset-union factor bases, or negation symmetry. The one-sided
   parenthetical "`B=32` one-sided full-`n` NTT remains more expensive than MITM" is not in this
   script; note also the captured `B32_j0` row has plain full-`n` NTT 94.8 ms *faster* than two-sided
   MITM 185.7 ms, so that sentence is only defensible for a hybrid one-sided MITM and needs data.
   These rows should be explicitly marked analytic/prior, not benchmarked here.
9. **Memory accounting is post-hoc and misses transient NTT temporaries (minor).** `deep_size` on
   returned `residues`/`f` lists reproduces captured bytes, but `cyclic_power_ntt` / 
   `cyclic_mixed3_ntt` temporary `arr`/`aL`/`aR` arrays are freed before `working_bytes` is measured;
   peak NTT working memory is higher than reported (especially mixed: NTT 43.6 KB is already larger
   than MITM 42.7 KB and would grow with temporaries). Main fixture margin (48.8 vs 71.6/80.0 KB)
   is large enough that the memory verdict there is unaffected. NTT op counts are likewise an
   analytic formula (excludes twiddle `pow` setup, input reductions, some Python ops), not
   instrumented operations; immaterial to the verdict but worth stating.
10. **Minor terminology/consistency.** Doc line 38 writes `n/gcd(128,64)=128` (intended
    `n/gcd(128,64,n)`; numerically right). "Rerun took 13.0 s" vs "~17 s" is normal host variance.
    Byte/entry counts and `exact=True` flags reproduced identically; only timings changed.

## Proved vs heuristic

- **Proved / algebraically established and independently verified:** low-rank collapse
  `R=[d](sum P_i) in <[d]G>`, quotient log formula, mixed weights `(e1,e2)=(d1/g,d2/g)` on
  `Z/(n/g)`, CRT exactness under `q1*q2 > B^6`, prime-order non-existence of nontrivial low-rank
  scalar gates, and the shared-wire vs independent-copy distinction (concrete counterexample).
- **Verified computationally on finite fixtures:** all NTT/DP/MITM distributions and targets above;
  subgroup order/log identities; operation and byte accounting; exact sums `B^6`; tiny actual-curve
  brute agreement.
- **Heuristic / argument only (not theorems or not benchmarked here):** the "support lower bound"
  for generic `F`; the claim that any sparse cut must carry `s(k)` states; the treewidth
  `Omega(n^w)` barrier; "DAG memoization cannot beat optimal distinct-leaf MITM/Fourier"; prefix
  amortization bounds; one-sided partial-reduction thresholds; coset-union algebra (the formula
  `N_coset(R)*|H|^5` is correct for a subgroup-coset factor base, but it is not tested in this
  script); negation-symmetry constant-factor prior. Also, sharing alone can itself create a
  low-rank gate when shared coefficients have a common factor with `n` (e.g. `R=[2](P1+P2)` on
  even `n`), which is really the earlier quotient-collapse phenomenon and should be kept distinct
  from the "sharing alone" barrier.

## Summary

| Item | Verdict |
|---|---|
| Low-rank quotient collapse / preprocessing / NTT+CRT length `n'` | **Correct and verified** |
| Main fixture captured numbers, exactness on 128 quotient labels & 96 targets, sum `B^6` | **Verified** (independent naive convolution and target replay agree) |
| Random dense, mixed `[128]/[64]`, sparse flip rows | **Verified**, all `exact=True`; deterministic counts/bytes reproduce |
| Rerun runtime/speedups | 13.0 s; all qualitative winners hold; ratios noisy (`141.4x/37.9x/2496.5x` main rerun) |
| Repeated/shared DAG counterexample | **Verified** (naive independent copies wrong); memoization no-beat is analytic only |
| Prime-order / scope statements | **Correct and appropriately disclaimed** |
| Errors/overclaims | Tiny mixed prints `n'=8` (should be 16); brute-force wording mismatch; `2588x` vs weak unprojected DP; 30.6x/127.8x inflated by EC-add-vs-modmul asymmetry (~4x on a log-coordinate DP control); "both counts on every row" fails raw count at B16_j6; MITM build-floor formula inconsistent/not achieved; several table rows unmeasured; transient NTT memory omitted |

**Audit verdict:** core result **stands as a correct, restricted toy exact-counting win** for
low-rank scalar gates on composite/smooth-order groups, strongest honest headline being **~30x vs
projected DP and ~128x vs projected MITM under this EC-add cost model (or ~4x vs a log-coordinate
sparse DP implementation), with exactness independently confirmed**. The `2588x` headline and
several analytic barriers need the corrections above; nothing found supports a practical ECDLP or
`O(n^(1/3))` claim, and the document does not make one.
