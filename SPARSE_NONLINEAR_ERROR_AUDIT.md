# Independent audit: Sparse nonlinear-error decoding (Codex6 Priority 4)

**Audit date:** 16 December 2026  
**Artifacts audited:** `SPARSE_NONLINEAR_ERROR_OPTION.md`, `sparse_nonlinear_error_toy.py`, `sparse_nonlinear_error_output.txt`, `RESEARCH_LOG.md` Sec. 207.  
**Audit file:** `SPARSE_NONLINEAR_ERROR_AUDIT.md` (only file created; no existing files modified).

## Verdict

**The negative/stopped verdict stands.** The model, circuit functionality, linearization, decoder accounting, reported key tables, variants, and positive/negative controls were reproduced. Rerunning the script produced **414 lines identical to the saved output except the wall-clock runtime** (`9.55 s` here versus saved `11.22 s`). The corrections below are reporting/accounting/statistical wording defects and one under-counted simplification column; none changes the negative conclusion or the stopping-rule trigger.

No `O(n^(1/3))` algorithm, no ECDLP speedup, and no claim beyond finite multiplicative-group toys `b<=7` is made by the artifacts, and none is made here.

---

## 1. Verified items

### Formalization and circuit correctness
- Complete Boolean scalar circuits over GF(2) with input bits `x`, linear XOR/NOT/fanout, and `N` 2-input AND gates; baseline predictor `p_j` affine in preceding wires; correction `e_j = y_j XOR p_j`; substitution gives `A_x x + A_e e = d(Q)`; x-elimination gives fixed `H e = s(Q)`. This matches the implementation (`build_forms`, `make_system`).
- Circuit arithmetic verified independently: polynomial-basis `GF(2^m)^*` squaring and multiplication by a constant are GF(2)-linear; MSB and LSB exponentiation recurrences are correct; the first MSB bit is handled linearly; `H e=s(Q)` is asserted on every genuine witness for every fixture/baseline.
- Toys use prime orders `n=2^m-1 in {7,31,127}` (`b=m=3,5,7`) with `g` nonzero/nonidentity (hence order `n` because `n` prime) and `gcd(3,n)=1`; outputs are redundant two-group-element targets `(g^k,(g^3)^k)`, `nout=2m`. This is a prime-order multiplicative group, not an elliptic curve; the caveat in Sec. 7.3 is correct. Scalar encoding is exact: `k` ranges over `b` bits, `k=0..n-1` canonical, and the duplicate all-ones pattern `k=n` (which maps to `Q=1`) is rejected by the `k<n` domain check. Exact functionality over all `2^b` inputs includes `k=n`.
- Predictors: `zero`, `localAND (a XOR b XOR 1)`, `const`, `local_affine`, `sparse_affine2`, `shared1/2/4` are affine functions of preceding wires; `zero` and `localAND` are label-free formulas. `build_forms` correctly substitutes each AND output by `p_j XOR e_j`.
- Rank/elimination: for all primary baselines checked, `rank([A_x|A_e])=nout=2b`, so `r=rank(H)=nout-rank(A_x)` and all reported `rH`, `rAx`, and `H` ranks are exact. No non-zero dropped zero-row RHS exists in these systems.
- Validation/reconstruction is exact: top rows solve `x=x0(e)+null(A_x)`, all free-bit branches are tried, all AND gate equations are checked, and `k<n` is enforced. Uniqueness of a valid `e` per target follows from unique canonical realization of `Q`; `Q=1` has only `k=0` after domain rejection of `k=n`.
- False syndrome solutions are explicitly charged by subset enumeration, x tries, and gate checks. The erasure-recovery vs unknown-error-location distinction in §1.3 correctly separates fixed-location value peeling from unknown-support syndrome decoding.

### Rerun and numerical comparisons
- All key numbers in the option document match the output and were reproduced:
  - Sizes/functionality: `N=9,36,76`; linear gates `29,100,232`; wires `41,141,315`; `8/8, 32/32, 128/128` exact.
  - Zero-baseline `w/N = 0.259, 0.259, 0.231`; `localAND = 0.204, 0.235, 0.267`; `sparse_affine2` in-sample `0.074, 0.103, 0.120`; honest split held-out `0.259, 0.296, 0.251`.
  - Mean entropy `N H2(w/N) = 6.14, 27.22, 55.36` bits versus budget `b/3 = 1.00, 1.67, 2.33`; even in-sample oracle entropy `3.02, 15.92, 38.23`.
  - Minimum-weight rows: F5 zero `786` candidates / `5` valid / `781` false, `12,508` x tries, `48,084` gate checks; F7 zero `8,351` / `2` / `8,349`, `133,586` x tries, `680,332` gate checks. `t*` is 0..4 (zero targets included), true weight is much larger on average.
  - Budget decoder `t_b=floor(b/3)=1,1,2`: zero baseline successes `3/7, 2/31, 2/127`; F5/F7 zero successes are only the `w=0` targets `k=0,2^(b-1)`; exact exhaustive log2 work `3.32, 5.21, 11.52`, MITM `4.17, 5.86, 11.15`, all far above `b/3`.
  - Variants: all 18 rebuilt and functionality-checked; indices/ranks/weights in §6 match output, e.g. `gen3` F7 `minCand0=23,416/minValid0=4`; `lsb_order` F7 `minCand0=427,009,877/minValid0=9`; `rev_gates` reproduces primary weights/ranks; alt-poly/basis/g5 values match.
  - Controls: planted linear-code `t=1,2,3` recovered with `nsol=1` and works `37/667/7807` (MITM `58/536/3156`); planted circuit `t=1,2,3` all seed `1`, scalar `k=13` recovered; random circuits `w/N ~ 0.25`; random corrections have zero `other_valid` hits. Truth-table baseline scan costs are charged in Sec. 8 (`scan_evals=8,32,128`; `scan_gate_ops=304,4352,39424`).
- Exact vs expected-scale labels are mostly correct: N<=36 all-weight counts are exact int64 DP; N=76 min-weight/budget counts are exact DP; explicit validation is done when `max t*<=4`; `skip` variant rows use exact DP min counts and exact valid counts via uniqueness; N=76 weight-`w` false counts use expected `C(N,w)/2^r` and are marked `~`.

---

## 2. Corrections needed

### Factual/numeric errors
1. **F5 primary polynomial typo (§2.1 table):** line 79 says `0b101001 (37)`. `0b101001` is decimal **41**; the script and output use **`0b100101` (37)**. `0b101001` is only the m=5 `alt_poly` variant. Correct to `0b100101 (37)`.
2. **Entropy ratios mislabelled (§3.1 bullet):** line 138 reports entropy `6.1/27.2/55.4` versus budget and then “ratios `5.2x, 15.2x, 22.7x`”. Those ratios are the **mean log2 exhaustive work** ratios from the table/output (`5.24/1`, `25.35/1.667`, `52.87/2.333`); entropy ratios are **`6.1x, 16.3x, 23.7x`** (as output Sec. 11.4). Relabel or correct.
3. **int64 overflow threshold wrong:** lines 221/286 and script/output summary say N=76 int64 DP “overflows above weight 18.” Actual first overflow is at **weight 23**: `C(76,22)=7.27e18 < 2^63`, `C(76,23)=1.71e19 > 2^63`; `weight_counts` asserts through `t=22` and fails at `t=23`. Conclusions are unaffected because N=76 only uses exact DP through weight 5.
4. **“Millions of lower-weight false syndrome solutions” overstated (§4.3):** F7 zero exact small-weight (1..min(5,w)) syndrome-solution mean is **7,880** (mostly false), not millions. The millions/false-at-w figures are F5 zero `~3.32e6` mean at true weight and F7 zero expected `~1.57e17` at weight `w`. Reword to separate exact small-weight counts from expected true-weight counts.
5. **`removed` column under-counts simplified AND gates (§2.1 table; script `add_and`):** the script increments `removed` only in the zero-input branch, not the full-input branches. Potential gates `2*m*(b-1) = 12,40,84` minus actual `N=9,36,76` gives **3,4,8** simplified gates (`F3: 2 full-input +1 zero`; `F5: 4 zero`; `F7: 6 zero +2 full-input`), not the printed `1,4,6`. `N`, functionality, and results are unaffected; fix counter or relabel column “zero-input removed.”
6. **Budget-success wording (§4.2 bullet):** line 198 says `localAND`/`local_affine`/`shared4` successes are “dominated by zero-correction targets or false-free small cases.” Actual valid targets are: F3 localAND `(k=3,w=0),(k=5,w=1)`; F5 localAND `(k=15,w=0),(k=27,w=1)`; F7 localAND `(k=63,w=0)`; local_affine/shared4 F5/F7 are `k=0,2^(b-1)` (`w=0`), and F3 additionally `k=2,5` (`w=1`). Thus F5 localAND has a genuine `w=1` budget success (`k=27`); successes coincide with true `w<=t_b`, not necessarily with zero-correction-only or false-free cases. The zero-baseline statement is correct.
7. **Minor range/range-wording issues:** §4.1/§7.1 say `t* = 1-4`, but `t*` ranges **0..4** including `k=0,2^(b-1)`; §3.1 says shared predictors stay `0.199-0.240`, but F3 shared rows are `0.185` (range **0.185-0.240**); §6 says variant b=5,7 held-out split test is `~0.25-0.30`, actual range **0.181-0.313** (`lsb_order` F5 `0.198`, F7 `0.181`; overall `0.181-0.444`).

### Math/inequality wording
8. **Rank-H statement (§2.1 line 74):** “`rank H >= nout - b = b` when `A_x` has full column rank” is mis-stated. From §1.1, the general bound is `r <= nout - rank(A_x)`; full column rank alone gives only `r <= b`. The verified fact is that `rank([A_x|A_e])=nout=2b` for all checked rows, giving `r = nout - rank(A_x) >= nout-b = b`, with **equality `r=b` when `rank(A_x)=b`**. State this identity/combined-rank condition instead of the current parenthetical; reported numerical ranks are correct.

### Accounting/fairness caveats
9. **Full truth-table use in circuit construction/simplification:** `build_circuit` computes truth-table masks over all `2^b` scalar inputs for every wire and uses them to simplify constant-input AND gates (and for functionality checks). Some simplified input wires are not literally the `c0/c1` constant wires, so the code does rely on full truth-table evaluation, while Sec. 8 charges `scan_evals=0` for zero/localAND. The simplified circuits can instead be specified explicitly or compiled symbolically without labels; moreover charging a full `2^b` construction scan to zero baseline would still leave F7 zero total at log2 ~15.6 (versus `14.36` reported), far above `b/3=2.33`. Qualify “no hidden full-label scan”/zero scan columns accordingly.
10. **C_recode formula:** `C_recode = len(wires)+linear_gates+N = b+2(linear+N)` double-counts each gate and includes input wires; it is a conservative proxy, not a tightly “measured primitive operation count.” Scan cost is also charged in full per single target though the truth-table fit is setup shared across targets — conservative, so harmless to the negative direction.
11. **MITM wording and counting:** `S1+S2+lookups` is an exact operation count only for the specified split decoder, which §7.3 caveats correctly; it counts subset/hash operations, not bit-level syndrome computation or memory. Calling the MITM reduction a “constant/subexponential factor” (§4.4) is inaccurate: at these toys it cuts mean log2 work by about 15–19 bits versus exhaustive, a `2^{Theta(w)}`-scale reduction, and still grows like `Theta(b^2)` far above `b/3`.
12. **False-at-weight labels include the genuine error:** for N<=36 `false_at_w` is DP count of all syndrome solutions at weight `w` including the genuine `e`; `false_wt<=min(5,w)` also includes the genuine solution when `w<=5`. Off by one per target and negligible, but label as “syndrome solutions” or subtract the genuine solution.
13. **“Deterministic runtime”:** wall-clock time varies (`11.22 s` saved, `9.55 s` rerun); the script prints `Deterministic runtime`. Replace with “recorded wall-clock runtime”; §7.2’s “exact seed/runtime command” should not call runtime exact.
14. **Planted-circuit positive-control wording:** the b=5 `t=1` planted control is weight-budget-compatible (`t_b=1`) only; its exhaustive work is `log2 3.70 > b/3=1.67`, and its MITM log2 is `4.46`. No b=7 planted circuit was actually built/run; the b=7 `t<=2` statement is an extrapolation from the decoder logic. Reword and note the b=7 control was not executed.

### Statistical/control caveats
15. **Expected syndrome hits printout:** output Sec. 11.3 prints `trials/2^r` as expected hits; for F3 `w=1` the syndrome is a single column with multiplicity (observed hits `694` vs printed `187.5`). This is not a sampler bug, but `trials/2^r` is not the correct expected count for small fixed-weight subsets with nonuniform columns. The document correctly avoids claiming F3 matches this expectation and limits the “matching trials/2^r” statement to F5/F7, where counts are only 1–4 hits (weak Poisson power); uniqueness plus `other_valid=0` still supports the sanity check. Random-circuit control uses 12 independent random-affine-gate trials, a coarse baseline check, not arithmetic circuits; it is appropriately described as a random control.
16. **Split-fit structure:** `split_fit_sparse2` trains on `k<2^(b-1)` (MSB=0 for primary MSB order) and tests on `k in [2^(b-1),n-1]` (MSB=1); this is a deterministic structural split rather than an i.i.d. random split. Held-out weight returning to random scale is still valid evidence of overfit.

---

## 3. Stopping-rule support

Independent checks confirm the four stopping-rule pillars:

1. **Weight comparable to random controls:** zero-baseline `w/N=0.259,0.259,0.231` around `1/4`; no-scan `localAND=0.204,0.235,0.267`; random circuits `~0.25`; honest split-fit `0.259,0.296,0.251`; in-sample `sparse_affine2` `0.074,0.103,0.120` overfits tiny truth tables. No sparsity concentration appears as `N` grows `9->36->76`.
2. **Entropy/search volume far above budget:** `N H2(w/N)=6.14,27.22,55.36` bits versus `b/3=1.00,1.67,2.33`; true-weight exhaustive log2 means `5.24,25.35,52.87` (MITM `5.28,17.91,35.74` for zero baseline; F3/F5/F7).
3. **False syndrome solutions dominate min-weight decoding:** F5/F7 zero `786/8351` min-weight candidates with only `5/2` valid; F7 zero’s only valid min-weight targets are the zero-correction `k=0,64`; x tries and gate checks explicitly charged.
4. **Budget decoder fails the exponent budget:** `t_b=1,1,2` exact work log2 `3.32,5.21,11.52` exhaustive / `4.17,5.86,11.15` MITM, already above `b/3` before nonlinear charges; F5/F7 zero-baseline budget decoder finds no positive-weight target (only `w=0` targets `k=0,2^(b-1)`; F3 zero additionally succeeds on genuine `w=1` target `k=2`).

The reported negative/stopped conclusion is robust to all corrections above. The only wording that should be avoided is any implication of an `O(n^(1/3))` algorithm or ECDLP consequence; the artifacts themselves explicitly disclaim both.
