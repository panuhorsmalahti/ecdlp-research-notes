# C11-26 Audit: sparse circle/norm-fiber option and measured reference schedule

**Date:** 16 Dec 2026
**Audit target:** `C11_SPARSE_CIRCLE_OPTION.md`, `c11_sparse_circle_toy.py`, `c11_sparse_circle_output.txt`, `RESEARCH_LOG.md` Sec. 396.
**External references:** `.../kzoacn-binary-v1.3/experiments/binary-dlog/reference/{adaptive,circles,action}.py`, `tests/check_adaptive.py`, `tests/check_action.py`, and `fast.tex` Sec. `sec:walsh` (lines 218-254).

**Only new workspace file:** `C11_SPARSE_CIRCLE_AUDIT.md` (no existing file modified).

---

## 0. Verdict

**The stopping rule is supported: do not add a full-transform circle engine to the adaptive witness/per-query solver; retain direct sparse row accumulation (optionally descriptor/center caching) and reserve WHT for dense nonadaptive/batched phases.**

The core measurement, finite-field identity, and zero-qualifying-states conclusion survive independent verification. I found **one real cost-model implementation bug** (inverse-WHT memory is charged twice in the full-inverse path, inflating all reported fully charged full-WHT costs/break-evens), several smaller accounting/wording errors, and several weak/tautological "verification" checks. None reverses the verdict: under corrected accounting the measured full-WHT penalty is still **13.45x cached / 23.40x fresh**, partial transforms still choose **0** transforms, and `K_r <= 63`, `Q_norm <= 721` remain far below the corrected thresholds (`K_r* >= 161`, `Q*_steady = 2581` fully charged; `128` / `2048` adds-only).

| Area | Audit result |
|---|---|
| Script rerun / determinism | PASS. Exit 0, 282 lines, identical to saved output except runtime line; internal runtime 0.185-0.235 s (recorded 0.177 s; wall ~0.28 s). |
| Finite-field direct-vs-WHT / pruned equality | PASS genuinely: 4,336 direct-vs-WHT entries, 1,274 pruned outputs, all exact mod 45; cross-checked convention against official `action._Observations` on sampled forms. |
| Tangent / trace / boundary checks | **Weak/partially tautological**; counts pass but much of the code compares an expression with itself or a duplicated formula. Details in Sec. 2. |
| Measured reference schedule | **Reproduced exactly** by an independent instrumentation of the official reference on all 18 runs (fresh `SecantData` per run), including all aggregate counters/configurations and per-state extrema. Definitions caveats in Sec. 3. |
| Cost-model arithmetic | Reported ratios/thresholds match the script's formulas, but the full-inverse WHT memory term is **double-charged**; synthetic tables also contain smaller setup/double-charge/asymmetry issues. Corrected numbers in Sec. 4. |
| Wording / overclaims | Several: q16 full action "favorable" claim contradicts table; adversarial ratio range "100x-1,200x" wrong magnitude; `max_upd_run_rows=300` contradicts embedded max 588; pruned geometry independence false; per-run sums described as global uniques; etc. Sec. 5. |
| No `O(n^(1/3))`/ECDLP/runtime claim | Confirmed; caveats state this explicitly. |

---

## 1. Reproduction and script rerun

- `python c11_sparse_circle_toy.py` exits 0, Python 3.13 stdlib only. Saved output has 282 lines; rerun output matches all 282 lines except `Total internal runtime: 0.177 s` vs observed `0.185-0.235 s` (wall 0.28-0.38 s including interpreter start). Runtime claim is plausible; the runtime line is explicitly noted as variable.
- Part 1 assertions all pass. Part 2-5 use only embedded JSON plus analytic formulas; no external package needed.
- Output and script are deterministic with seed `20261216`.

---

## 2. Independent finite-field and transform checks

Verified counts match the saved output and report:

| q | N | norm direct-vs-WHT entries (diff 0) | pruned equality checks | trace lines | incidences |
|---:|---:|---:|---:|---:|---:|
| 4 | 16 | 48 | 78 | 20 | 80 |
| 8 | 64 | 448 | 262 | 72 | 576 |
| 16 | 256 | 3840 | 934 | 272 | 4352 |
| **Total** | | **4336** | **1274** | **364** | **5008** |

- **Genuine checks.**
  - `direct_norm_all` sums `p[a^z]` over all `q+1` fiber points for every nonzero radius; `wht_norm_all` uses unnormalized WHT mod 45 with `N^{-1}`, so it independently tests additive convolution on `k2` at all `q^2(q-1)` entries. 4,336 checks are real.
  - `pruned_inverse_wht` equality against full inverse at 1,274 random target outputs is real (including K=1,2,3,5,8,N/4,N/2,N). The `K=1` / power-of-two contiguous-add formula assertions also pass.
  - I cross-checked the toy field encoding/convention against official `reference/action.py::_Observations` (`Quadratic`, `_Observations.sums`, `_trace_line`) on sampled plane forms at q=4,8,16 (125 circle forms, 20 trace forms): norms match, centers/radii match, direct sums mod 45 and trace-line sums match. So the toy's direct-vs-WHT identity is aligned with `action.py`, not merely self-consistent.
  - Fiber-size assertions (q+1 for each nonzero radius, |fiber 0|=1) pass; incidence check verifies every finite point lies on q+1 lines and line directions have q distinct points.

- **Weak or tautological checks (flag; doesn't invalidate the true identity).**
  1. **Tangent controls are nearly vacuous.** The loop computes `weighted = (h*p[a])%mod`, `direct_weighted = (h*p[a])%mod` (identical expression), then increments a mismatch counter if `weighted != p[a]`. It does not compare a tangent WHT/direct sum or a reference grid row, and never explicitly tests the infinity tangent `(q+1)p_inf` (only p_inf is used inside line sums). The `g_0(0)=q+1` weight itself is consistent with `action.py` lines 74-78, but the toy's 336 "tangent weighted controls" are not substantive verification.
  2. **Trace-line sum check is tautological.** `pts = [shift ^ z for z in dirs[slope]]`; `s` sums over `pts`, `s2` sums over `shift ^ z` in the same order, so `assert s == s2 % mod` compares the same sum. Likewise the 48 "hybrid checks" for trace lines (lines 481-483) literally assert an expression equals itself. The real trace checks are the incidence coverage and direction distinctness (plus my external `_trace_line` cross-check).
  3. **Boundary/scalar check is an algebraic identity, not a reference-row check.** It builds `coeff` with two boundary points deducted `(h-1)` and compares literal summation to the factored expansion `h*raw - (h-1)*sum(bpts) - psi*scalar`; this is just distributivity, not a check of `SecantData.matrix`'s actual boundary corrections/scalar psi. 60 "checks" are therefore weak.
  4. **Measured-shape hybrid count:** of 106, 58 are genuine pruned-vs-full checks on radius 1; the 48 trace-line checks are tautological as above. The 721 norm checks against `via_wht` are genuine.
  5. **Pruned-cost geometry claim is false.** Script docstring/output say pruned cost is independent of target geometry and "(exact, N=256/1024, contiguous/spread targets identical)". The formula `N(1+log2 K)-K` holds for the contiguous low-bit target set `{0,...,K-1}` used by `pruned_cost`, not arbitrary targets. Independent test, N=256:
     - K=4: contiguous minimal dependency adds = 764; random sample mean ≈637 (range 308-764); spread `{0,64,128,192}` = 260.
     - Also the script's `pruned_inverse_wht` implementation computes full butterflies (e.g., K=1 performs 510 adds), whereas the model's 255 is the optimized dependency-cone minimum (compute only needed outputs). The model's count is a legitimate optimized algorithm count for contiguous targets, but not "exact" for arbitrary geometries and not the count of the script's own pruned loop.
     - This only biases the pruned side (never selected by partial transforms in any state) and cannot overturn any verdict because even K=1 costs N-1 adds + N pointwise mults versus q adds direct.

---

## 3. Independent verification of the measured reference schedule

I wrote an independent instrumentation (outside the workspace) monkeypatching `SecantData.matrix/equations`, `Grid.circle`, `adaptive.evaluate`, `adaptive.clear`, running all six `check_adaptive.geometric()` cases × batch widths 1,2,4 with a fresh `SecantData` and fresh `Counter` per run.

**All embedded per-run summary fields and all per-state metrics reproduced exactly** (mat grids/rows/uniques/types/radii/centers/dup histogram, eval calls/zero/dups/distinct rows/descs, col total/nz, updates/upd_from/upd_to, counts, and every `cols` state tuple: calls, distinct rows, distinct descriptors, types, `k_r` vector, distinct centers, center reuse count, duplicate-descriptor rows, nonzero calls). Verified aggregates:

- `mat_rows = 14,450`, per-run `mat_uniq` sum `= 13,510`; per-grid split `256 N + 16 T + 17 L = 289 = (q+1)^2`; d=8 family 4 grids = `1024 N + 64 T + 68 L = 1156`.
- `eval_calls = 39,167`; `eval_rows = 11,652` (distinct `(grid,row)` **ignoring modulus**); `eval_descs = 11,068`; `eval_zero = 38,807` (nonzero `= 360`); `eval_dups = 3,811` keyed by `(modulus, vector_content, grid,row)`.
- `col_total = 266` evaluated content states incl. zero vector, `col_nz = 254` nonzero content states; `updates = 140`, `upd_from = 140`, `upd_to = 136`.
- Counter totals: `batches=31, group_tests=77, witness_grids=77, final_grids=45, pivots=44, early=15, small=18, pruned=12, initial_branches=33`; exact match.
- Worst fixed-vector state: 877 rows / 817 descriptors / 721 norm / 48 tangents / 48 lines; `K_r` vector `[58,56,56,55,55,54,54,52,48,48,46,44,38,30,27]`; 236 distinct centers, 222 with ≥2 norm circles, 60 duplicate-descriptor extra rows. Global max `K_r = 63` (d=16,b=4); max `Q_norm = 721`; `721/256 = 2.816` -> "<=2.82 norm-grid equivalents".
- Witness max 588 rows/566 descriptors reproduced (d=8,b=1 fixed-content state). Zero-row-request runs: d=12,b=1 and d=24,b=1 reproduced.

### 3.1 Definitions/clarifications that matter

1. **`eval_calls = 39,167` is not "witness row requests".** By call site independent instrumentation gives the exact tagged breakdown:
   - 28,591 calls from `_restrict` scanning a row across columns until the first nonzero (`adaptive.py` line 128; only 46 nonzero);
   - 9,923 calls from sequential witness scans (line 184; only 44 nonzero = pivot count);
   - 252 assertion calls (58 pair-assert line 194 + 194 column-assert line 199);
   - 44 normalized-pivot scale evaluations (line 189);
   - 311 evaluations inside `clear` (line 103).
   - Sum 39,167. Excluded are 1,342 projection/`choose` evaluations. Most "row evaluations" are therefore the final small-projection `_restrict` column scans plus witness scans; the report's wording "tagged row-eval calls" is accurately named, but readers should not equate it with 39,167 circle-row queries.
   - Note `4,777` tagged calls lie in the 12 zero-vector content states excluded from the cost model (`39,167 - 34,390 = 4,777` where 34,390 is the sum of nonzero-state column `calls`). Calling these "trivial"/zero cost assumes the solver recognizes a zero column and skips `evaluate`; the reference `evaluate` does not short-circuit and still loops the sparse row. Excluding them slightly favors the transform side (by making direct cost smaller), but does not affect the verdict.

2. **"Unique" aggregate counts are sums of per-run uniques, not global dedup across 18 runs.** Because the protocol uses fresh `SecantData` per run, the same d-family grids are re-materialized/re-requested in each batch-width run. Also actual `tests/check_adaptive.py::geometric()` constructs one `SecantData` per (d,m) and reuses it for batches 1,2,4; the report's fresh-per-run protocol is explicitly stated and internally consistent, but the wording "unique descriptors=13,510"/"ever requested=11,068" refers to per-run sums, not global unique sets (and materializations would be lower under the actual test's shared-object loop). Fresh-per-run does not change the per-state schedule/cost analysis.

3. **`updates = 140` counts all nonzero `clear` calls, not 140 actual `cols`-array replacements.**
   Independent call-site breakdown: 86 nonzero batch column clears (`_select` line 198), 50 nonzero `_restrict` column clears (line 134), and 4 nonzero local candidate clears (`_select` line 176); all 18 pair-vector clears (line 191) have `d=0`. Thus 136 of 140 are replacements of a `cols` list, and 4 are local candidate-vector clears; all 140 do compute a new vector content that could invalidate a transform keyed to that vector. `upd_from=140` means old content was already evaluated before the update; `upd_to=136` matches counting new content that is evaluated at any point in the run (my final-set check matched 136; an update-time check did not), so "later-evaluated" should be read as "eventually evaluated in that run", not necessarily strictly after the update.

4. **Minor measurement/wording discrepancies.**
   - The report/output say max contiguous run interrupted only by update/materialize `= 300` (line 104). Embedded JSON has `max_upd_run_rows` up to **588** (d=16,b=1/2; 586 for d=20,b=1/2); 300 is only the d=8,b=1 value. `max_run_rows = 289` (interrupted by any count/test/update/materialize) is correct.
   - "108 duplicate circle descriptors" (from histogram `{1:940, 2:108}`) conflates types: unique N=920 vs occurrences 1024 gives **104** duplicate norm-circle descriptors; unique L=64 vs occurrences 68 gives **4** duplicate trace-line descriptors; tangents have 0 duplicates. Total 108 duplicated descriptors, not 108 circles.
   - "Eight runs have batches=0 and go straight to final_grids" is true among the 16 row-requesting runs, but 10 runs total have `batches=0` (the two early-exit runs d=12,b=1 and d=24,b=1 also have `batches=0`, `final_grids=0`).
   - The line-56 code summary says all rows cached in `_grid` "forever" independent of modulus; verified by source and by multi-branch runs (4 grids materialized once despite 2 modulus branches). Summary claim accurate.
   - `action.py` description and `adaptive.py` flow description match source. (Note the batch assert checks `evaluate(r,z,m) == int(i==j)`, i.e. off-diagonal 0 and diagonal 1, slightly stronger than "==0 for every pair row".)

---

## 4. Cost ratios, thresholds, and accounting audit

### 4.1 Reported numbers reproduced from the script's model

From embedded JSON + declared weights, the script's reported totals reproduce exactly:

- Direct literal 1,581,293 (`1.007x`), direct descriptor-cached 1,570,644 (`1.000`), grouped centers 1,563,500 (`0.995`), partial 1,570,644 (`1.000`, 0 transforms chosen in all 254 nonzero states), full cached 28,564,024 (`18.186x`), full fresh 44,185,144 (`28.132x`).
- Per-run ranges cached `8.32x-37.07x`, fresh `12.42x-58.64x`; grouped saves 0.455%, literal extra 0.68% (descriptor cache saves 0.68% vs literal) — wording "0.5%"/"0.7%" acceptable, though `grouped_state` also adds `index_maps` for each extra and its "2 read saving" is not tied to a separately charged center-lookup term.
- Adds-only and arith thresholds verified by hand and numerically: q=16 adds-only `K_r* marg/stand/fresh = 128/256/384`, `Q* steady/fresh = 2048/3968`; arith `160/320/448`, `2560/4480`. Adds-only/arith are unaffected by memory-weight issues and 0 measured states qualify (`max K_r=63`, `max Q_norm=721`).
- Reported fully charged thresholds (227.1/392.3/540.9; Q* 3572 steady / 5801 fresh) and ratios 18.19x/28.13x match the script's current formulas, **but those formulas contain the error below**.

### 4.2 Flagged cost-model bug: inverse WHT memory is double-charged

- `forward_cost` and `kernel_setup_cost` charge butterfly memory as `N log N` reads + `N log N` writes (correct in-place WHT count). `transform_radius_cost(..., mode="full")` charges `2N log N` reads **and** `2N log N` writes for the inverse WHT (lines 599-601); `pruned_cost`'s `K>=N` special branch has the same double charge (lines 254-255). A length-N WHT has `N/2` butterflies per stage × `log N` stages, reading 2 and writing 2 per butterfly = `N log N` reads and `N log N` writes total, not `2N log N` each.
- Effect under `full_charged` weights (reads/writes 0.5 each): extra `N log N` weight per transformed radius. At q=16, N=256, log N=8: **2048 per radius**, 30,720 per norm-requesting state, over 242 such states = **7,434,240** extra weighted units.
- Corrected anchor numbers (same model otherwise):
  - Aggregate full cached `21,129,784 / 1,570,644 = 13.45x` (not 18.19x); full fresh `36,750,904 / 1,570,644 = 23.40x` (not 28.13x).
  - q=16 fully charged `K_r* marg/stand/fresh = 161.0 / 326.2 / 474.8` (not 227.1/392.3/540.9).
  - q=16 `Q* steady = 2581` rows = 67.2% of 3840, `Q* fresh = 4810` rows = 125.3%; grids `10.08 / 18.79` (not 3572/93.0%, 5801/151.1%, 13.95/22.66). Across q=16/32/64 corrected grid thresholds are roughly `10.1-18.8 / 11.9-22.8 / 13.9-26.8` instead of `14-23 / 17-28 / 20-33`.
  - Still **0** measured states qualify (`63 < 161`, `721 < 2581`); adds-only remains the tightest metric (`63 < 128`, `721 < 2048`); full WHT still loses by >13x cached / >23x fresh.

### 4.3 Other accounting issues (minor, mostly conservative/biased against WHT)

1. **Section 5.3 double-charges descriptor normalization for full/partial fresh.** `full_fresh`/`partial_fresh` add `desc_norms` once in `direct_c_parts["f_f"/"p_f"]` and again at lines 1217-1218. Extra weighted cost: q16 +7,680, q32 +63,488, q64 +516,096. Corrected all-norm fresh q16 full/direct = 222,080/192,000 = **1.157x** (still loses fresh), q32 = 2,072,064/2,603,008 = **0.796x** (wins), q64 = 18,823,168/37,675,008 = **0.500x** (wins). So the qualitative statement "fresh loses q16, wins q32/q64" survives; only numbers shift.
2. **Section E `C*` setup inconsistency.** `C* = (desc_norms_direct - kernel_setup_full)/(ff-dd)` subtracts direct's descriptor normalization from full's setup but does not charge descriptor normalization to full, although both sides need plane-to-descriptor normalization once. Charging both gives q16 `C* = 69,120/(184,320-176,000) = 8.31` (not 7.38), q32 0.766 (not 0.70), q64 0.299 (not 0.28) before the inverse-memory fix; with both fixes q16 `C*≈1.77`. Qualitative "large cached-kernel column batches eventually favor WHT" remains true, but the quoted crossovers are model-artifact-dependent.
3. **Section 5.4 / synthetic D issues.** (a) `R_rows = q^3+q^2+q+1` (4369 at q16) is one more than the component row sum `3840+256+272=4368` used for direct-row charges, and RHS/`desc_norms`/sort use the +1 row inconsistently. (b) Direct all-row charges `small_ops=q^2` both inside `d_all` and in `setup_d` (double charged), while full per-column charges it per column. (c) Sort/join output work is charged only to the WHT full-action side, not to the direct all-row side (conservative against WHT). (d) Most importantly as a description/reference match: the official `action.py` instance on the measured q=16,d=8,L=257 single-grid system has **`observations.count = 1156` circle rows** (1024 norm + 64 tangents + 68 trace lines, matching 4 grids×289) plus 145 fiber rows; it has **all 15 radii** but only these 1156 plane-divisor rows, not `3840 norm + 256 tang + 272 lines`. The toy's Section D is an analytic all-plane-sections model (paper-style `O(q^3)` full action), not the measured reference `Action` instance row count. Keep the "reconstructed/analytic" label strict and do not cite Section D ratios as measured reference schedules.
4. **Partial cached-kernel setup omission (latent only).** In `measured_cost_analysis`, `partial_state(..., kernel_cache=True)` does not add cached kernel setup and `state_setup_cost(...,"partial")` adds only `desc_norms`; since partial chooses 0 transforms in every measured state, no numeric error occurs here, but the accounting would undercharge cached partial transforms if any state ever selected one.
5. **Cache/space accounting.** The model charges recomputation once per distinct nonzero content state (254) under the assumption of content-addressable transform caching or immediate recompute; it does not charge storage/eviction/hash-key cost for retaining transforms across all 254 states, nor explicitly for recognizing zero columns. Kernel storage is noted qualitatively (`(q-1)N` words streamed/cached) but space capacity is not part of the weighted objective; memory traffic is charged. Grid-row cache `_grid` is never invalidated, verified from source and multi-branch runs. Descriptor caching across rows/states is modeled but descriptor normalization is charged once per run per requested descriptor; direct root generation is charged per-row as index reads (declared proxy).

---

## 5. Synthetic schedules and wording errors

- **Section 5.1 adversarial one-row-at-a-time.** Values in the table match script output. However the text "100x-1,200x more expensive than direct even after amortizing cached kernels" is wrong in magnitude. From the same table:
  - pruned/full-radius forced C=100: q16 6702/50 = 134x; q32 30945/82 = 377x; q64 277547/146 = **1901x**;
  - full-all-radii forced C=100: 111,413/50 = 2,228x; 1,094,986/82 = 13,353x; 10,374,678/146 = **71,060x** (C=1 larger still).
  - Direction (strongly against per-query transforms) is reinforced, not weakened. Also at q64 the "radius_pruned" column uses a full inverse (N=4096>1024, `use_pruned=False`), despite the header.
- **Section 5.2 witness/dense scan.** Ratios 13.30/6.87/4.72/3.65 (q16), 20.66/10.46/7.06/5.36 (q32), 28.03/14.09/9.44/7.12 (q64), partial 0 chosen everywhere, all match script. "Grouped reduces <0.5% in all these states" is slightly false at q16,g=1: 13,897/13,970 = 0.523% saving. Break-even grid range shifts from 14-23/17-28/20-33 to ~10-19/12-23/14-27 under the inverse-memory fix; still well above measured <=2.82 norm-grid equivalents.
- **Section 5.3 all-norm batched columns.** Numbers match script as written; corrected for double descriptor norm and inverse-memory bug ratios become q16 fresh 1.16x (loses), q32 0.80x, q64 0.50x; cached-kernel crossovers shift (see 4.3). Qualitative conclusion preserved: fresh all-norm full WHT loses at q16, wins at q>=32 in this model; batched columns eventually favor full WHT.
- **Section 5.4 full action and q16 "favorable" claim.** Under the report's own table D, q16 full action loses at C=1 (`1.45x`) and at C=10 (`1.10x`), and its asymptotic per-column cost (174,975) exceeds direct per-column (164,990) while its setup (77,858) also exceeds direct setup (8,866), so full action **never** wins at q16 in the reported model. Therefore §5.4's "and (at q>=32 fresh / q=16 with enough cached-kernel columns) practically favorable" is false as written for q16. The `0.96x` q16 figure in the verdict table belongs to Section C's all-norm-only cached batch (C=100), not full action D. (Ironically, after fixing the inverse-memory double-charge, D's per-column full cost drops to ~144,255 and wins for C≥~3.3, so the sentence anticipates the corrected model rather than matches the printed table.) Q32 fresh ratio 0.98x vs C's 0.94x; q64 D 0.61x vs C 0.60x: verdict line 33 mixes C and D numbers ("0.94x q32, 0.60x q64" from C; "steady all-row q16 0.96x" from C C=100).
- **Trace-line statements.** Counts 8,840/68,112/534,560 and one-line rounded costs 42/82/162 match script; "crossover exactly all lines" is not derived from a genuine optimization (tabulation uses a different read/index formula than `direct_one`), but trace lines are correctly identified as non-WHT/O(q) direct rows.
- **Verdict/stopping rule and claim discipline.** No `O(n^(1/3))`, ECDLP, cryptographic-runtime claim appears; caveats about toy q<=16/D=45, regression curves, parameter arithmetic are present and accurate. Correcting the accounting errors changes headline fully charged numbers but not the STOP decision.

---

## 6. Bottom line

1. **Finite-field transform validity:** confirmed mathematically and numerically for the checked small fields/mod 45; the WHT identity is the one already in `fast.tex` `sec:walsh` and matches official `action.py`. Replace/qualify the weak tangent, trace-sum, boundary, and pruned-geometry claims if this report is cited as verification evidence.
2. **Measured reference schedule:** independently reproduced exactly (all 18 runs, aggregate counters and state extrema) under the stated fresh-`SecantData`-per-run protocol. Treat `eval_calls` as tagged row evaluations across witness scans + `_restrict` scans + clears/assertions, not just circle-row requests; treat `updates=140` as nonzero `clear` calls (136 actual `cols` updates); clarify per-run aggregate uniques and the 140/136/588/300 discrepancies.
3. **Cost model:** fix the full-inverse WHT memory double-count (and the smaller synthetic setup double-charges/asymmetries) before quoting exact fully charged ratios/thresholds. Even after correction, full WHT loses massively on measured schedules (13.45x cached / 23.40x fresh), partial chooses 0, and 0 measured states reach any threshold.
4. **Decision:** **support STOP for adaptive full-transform implementation; reserve dense nonadaptive/batched WHT as stated.** File: `C11_SPARSE_CIRCLE_AUDIT.md`.
