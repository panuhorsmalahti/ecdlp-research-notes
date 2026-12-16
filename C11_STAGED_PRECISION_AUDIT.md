# C11_STAGED_PRECISION_AUDIT.md

**Audit date:** 16 December 2026  
**Audited artifacts:** `C11_STAGED_PRECISION_OPTION.md`, `c11_staged_precision_toy.py`, `c11_staged_precision_output.txt`, and `RESEARCH_LOG.md` Sec. 386.  
**Reference sources:** Zhang official TeX `gaussian.tex`, `arithmetic.tex`, `windows.tex`; `C11_SECTION8_ORACLE.md`, `c11_section8_oracle.py`, `c11_section8_oracle_output.txt`, and `C11_SECTION8_ORACLE_AUDIT.md`. No existing repository file was modified; only this audit was created.

## Verdict

**PASS on the substantive construction, certification chain, reported numbers, and STOP/retain recommendation, with non-fatal wording and certification caveats.** I found no arithmetic or implementation error that changes any output, assertion, ratio, or the verdict. The rerun produced the same 7050 assertions (0 failed), the same peak traced memory, and byte-identical non-timing output. Stage-1 rejection is based on certified interval upper bounds and a global fair-share/reserve ledger, not local error heuristics; Stage-2 acceptance is a global certified-radius ledger; the final rounding checks pass. The main correction is that the top-line paragraph overstates the scope of some savings and calls the auxiliary reference-containment check "certified"; the P-mode final certificate is a componentwise bound, and the output's `mean_dps(S)` is term-weighted over all charged attempts, not "per accepted child." Details and exact numbers follow.

---

## 1. Reproduction

- Reran exactly `python -u c11_staged_precision_toy.py` from `workspace` with Python 3.13.14 / mpmath 1.3.0: **exit code 0**.
- Rerun tail: **`Assertions: 7050 passed, 0 failed`**; **`Peak traced Python memory: 74.793 MiB`** (identical to saved `74.79 MiB`).
- Compared saved and rerun transcripts line-by-line: **all lines agree except the two timing lines**:
  - saved: `Ran 130 cases in 59.009 s`, total `78.607 s` (note says 78.61 s);
  - rerun: `Ran 130 cases in 70.427 s`, total `94.115 s` (slower only from machine load; all numeric/certificate lines identical).
- Environment claims verified: Python 3.13.14, mpmath 1.3.0, `gmpy2` and `flint` not installed.
- Assertion count decomposition is consistent with the script: 56 symmetric + 28 leading tuning checks, 1 parity check, 780 base per-case checks, 102 level-cap checks (the 28 all-rejected threshold/lead-below cases skip the vacuous cap check), 5320 rejected-mask share checks (`3335+1985`), 182 family-specific threshold/lead checks, 390 containment checks, 102 positive-`n_open` reserve-invariant checks, 42 threshold-detail checks, 2 stopping-rule checks, 3 ledger/rounding summary checks = **7050**.

---

## 2. Technical audit

### 2.1 TeX extraction and C11-04 damping comparison

Checked Sec. 1 of the note against `gaussian.tex`, `arithmetic.tex`, and `windows.tex`:

- `gaussian.tex` §§ "Absolute precision in doubling" and "Quadratic phases by a single recursive call per level": the quoted constants/formulas `v=r+3u+12`, `B_0=1+R(t+u+5v+16)`, `J=max(6,2ceil(log2 B_0))`, `p_0=t+(J+5)v`, `eta=2^{-p_0}`, amplification `10*2^r U^3 <= 2^v`, final error `2^{Jv}eta=2^{-t-5v}`, target `2^{-m}` with `delta=2^{-m}`, `J_0=2^s`, `tau=delta/(16J_0)`, `p_G=2m+2s+10`, selected-child error `tau/4=delta/(64J_0)`, accumulated error `J_0 tau+delta/4<delta`, zero test `|A_*|<=4tau^2`, depth `m_k=P+(s+6)k`, `H_0=N+h+P+s+8`, and stopping bound `exp(-8pi(s+m+1)^2)(1+sqrt(2/mu_k))^s<2^{-m-6}` are faithful.
  - Minor convention point: the note writes the toy's `Q(z)=1/2 z^T C z+b^Tz` child formula; `gaussian.tex` writes `Q(2x+eps)=4x^t C x+...` for its symmetric quadratic form convention (`C=C^t`). Both agree after rescaling `C`; the toy's `C` matrices are symmetric.
- `arithmetic.tex` §"Damped congruences": `B_*`, `P_f`, `L_i'`, leakage `B_*A_*^h exp(-3pi P_f h)<2^{-P_0-5}`, `N_f`, `W_f`, `eta`, `theta`, summed error `N_f eta(B_*+W_f+1)<=2^{-P_0-8}`, `q_*`, and Taylor-degree budget are faithful. Minor: TeX says take Taylor terms through degree `j-1` with `j>=max(6|w_hat|,q_*)`; the note says "Taylor degree `j>=...`" (off-by-one wording only).
- `windows.tex`: `T_0=M+b+d+32`, `A_0^2>=4T_0`, `N_G=prod(1+2J_i)`, `Lambda_0`, `l_0=1024 Lambda_0`, extrapolation/interpolation errors, reciprocal error `2B_2(5/9)^{l_1+1}<2^{-P-6}`, grid error `d2^{b+d-2R}`, and final rounding `2^{-M-2}` summing to `<2^{-M}` match the TeX ledger; the note correctly gives the summed-over-groups scale `N_G`.
- Sec. 1.4 C11-04 damping quotes match `c11_section8_oracle.py` and its output: `h=2,m=4,L'=80`, `B_*=60(1+ceil sqrt10)^4=37,500` (16 bits), `P_0=20/22`, `P_f=60/64`, `Delta_tail=3.29329e-81/1.14848e-86` (printed `3.29e-81/1.15e-86`), `max |H_int| delta(30+delta)=6.10894e-45` (printed `6.11e-45<1/4`), 387 X-points, zero mismatches, one charged failed `dps=25` attempt (`error bound 1.19e87`), and `dps=120` used uniformly for all points. The C11-04 decision is a global maximum threshold, as stated.

### 2.2 Precision ladder, accounting, and reference precision

- Verified in the script/output: ladder exactly `(10,1),(18,2),(32,3),(56,4),(90,5)` (about 33.22/59.79/106.30/186.03/298.97 bits); Stage-1 geometric bounds at `GEO_DPS=60`; scalar accounting at `mp.mp.dps=140`; reference at `dps=70`, `R=14` diagonal / `R=7` correlated; Mode R `E=1/4`; Mode P `P=32`, `E=2^{-33}`.
- **No recurrence of the Section-8 endpoint extraction bug.** In the Section-8 oracle, `mp.mpf(x.b)` truncated an interval endpoint at default 15-digit scalar precision. Here scalar precision is 140 dps (~465 bits), while every interval context used for stored endpoints has precision at most 90 dps (~300 bits); conversion of zero-width iv endpoints to scalar `mpf` is therefore exact. I also verified that `sym_iv_from_up` preserves high-precision `mpf` endpoints on reinsertion at low iv dps, and that the `1e-90` relative/absolute safety factor in `iv_radius_upper` dwarfs 140-digit scalar rounding (~`1e-140` relative) for radii down to `1e-20` and below. Non-directed scalar midpoint/radius arithmetic is therefore covered by the stated margin.

### 2.3 Stage-1 geometric bounds and interval enclosures

- Formula (2.1) is a valid upper bound for `sum_{k in Z} exp(-pi lam (k-s)^2)` for `|s|<=1/2`: the nearest term is bounded by `exp(-pi lam s^2)`, each side's tail starts at distance `>=1-|s|` and successive squared distances differ by `>=2`, giving ratio `<=exp(-2 pi lam)`; the factor 2 over both sides is conservative. For correlated `A`, `lambda_lo=1/max_i sum_j |(A_child^{-1})_{ij}|` is a valid rational lower bound on `lambda_min` (symmetric positive definite), and the product of 1-D bounds bounds the Euclidean-norm Gaussian mass, hence `|S_i|`.
- Independently recomputed the Stage-1 bound in high-precision scalar arithmetic for representative cases across all regime types (`G_s3_R`, `N_s4_P`, `W_s2_R`, `C_exact_s4_P`, `C_near_s3_R`, `X2/X3_corr_R/P`): stored interval `[lo,up]` brackets the scalar formula in every mask tested, with interval widths ~`1e-60` relative, and direct 1-D truncations lie below the bound. The Stage-1 certificates are conservative upper bounds, not heuristic local errors.
- Verified the 1-D box tail `2 exp(-pi lam R^2)/(1-exp(-pi lam(2R+1)))` and correlated tail `s * Tail_1D(lambda_lo,R) * S_1D(lambda_lo)^{s-1}` with `S_1D=1+2exp(-pi lambda_lo/4)/(1-exp(-2pi lambda_lo))`: outside the box every coordinate has distance `>R`, consecutive squared distances differ by `>2R+1`, and the union bound is valid. Independent high-precision scalar box sums at levels 0 and 2 for diagonal and correlated children all lay inside the script's interval rectangles and within the reported radii (`rad>=dev` in every sample). Rigor still ultimately trusts `mpmath.iv` outward rounding (no formal verification of mpmath; disclosed).

### 2.4 Global ledger, acceptance, and rounding certificates

- Stage-1 order/fair-share rejection is certified: `B_i^+ <= R_budget/n_open` with `n_open` open items and reserve `eta_floor=E/(4J0)`; the code maintains `R_budget >= n_open eta_floor` (checked with tolerance `1e-120`; all positive-`n_open` cases pass). Every one of the 5320 rejected-mask assertions checks the recorded charge `<=` the decision share.
- Stage-2 acceptance uses the global sum `Tsum=A_rej+sum_active r_i` against `E`, refining the largest certified radius among eligible active children, never above `k_uni`; all 102 active cases satisfy the cap. R-mode cell certification is checked inside the loop; I verified there are **117 rounding-cell-driven refinements** in R (`W_s7_R`: 47, `W_s8_R`: 70) inside the 813 total R recomputations; the remaining 696 R recomputations are budget-driven. All 3544 P recomputations are budget-driven (P has no cell-check). Final R cell margins checked in samples are robust (minimum observed about `0.0010`, far above 140-digit rounding); all 130 uniform and 130 staged R/P rounding assertions pass.
- Global budget: max uniform `T/E=0.1222250643`; max staged `T/E=0.9999999242` (`TL_below_s8_R`; output matches the note). All final `T<=E` assertions pass.
- **Minor rigor caveat:** the refinement loop tests `need_budget = Tsum > E` (raw sum) while the final certified `T` is `Tsum*(1+1e-90)+1e-90`, and the loop's cell check uses the safety-adjusted `T_est`. In principle a raw `Tsum` within `1e-90` of `E` could exit the loop with final `T>E`; no case is remotely that close (all-rejected threshold cases have margins ~`1e-8` or larger relative, active cases have larger margins), and the final assertion `st["charge"]<=E` would catch it. The loop should compare `T_est>E` for strict consistency.
- **Mode P final-certificate scope:** `T` is a Euclidean complex-ball radius, so it also bounds each component separately. Rounding each of Re and Im to `P` bits adds `<=2^{-(P+1)}` per component, giving the stated **componentwise** bound `T+2^{-(P+1)}<=2^{-P}`. For a Euclidean complex-modulus target `2^{-P}`, the final rounding contribution would be `sqrt(2)*2^{-(P+1)}`, not `2^{-(P+1)}`. The note/script should say "componentwise" explicitly. Mode R certifies only the real-part nearest-integer cell (as stated); no imaginary rounding is certified.
- Reference containment is **auxiliary/empirical**, not a certified proof step: the reference enclosures use the same `mpmath.iv` routines at `dps=70` and are checked with tolerance `1e-60`. All 260 result-ball containment checks and 130 R reference-interval checks passed; exact-cancel reference residual `2.72901e-72` matches the note's `2.73e-72`.

### 2.5 Cost accounting model

- Script's charged model is explicit: 1 call per child evaluation; separable terms = sum of 1-D box lengths per child call (`sum_j L_j`), correlated terms = product of box lengths; `term_dps = terms * interval dps`. 1-D factors are cached across children and across the uniform/staged runs in wall time, while charged counts are unshared per child for both strategies. This is consistent with the note's disclosure, but it is a **factorized separable cost model**, not full `s`-dimensional lattice enumeration; raw term and term·dps ratios should be read under that model.
- Independently recomputed generic P-mode costs directly from the rational case definitions and final level assignments: `U.terms=28656`, `S.terms=35840`, `U.term_dps=916320`, `S.term_dps=530432`, giving `saved terms=-0.2507` (+25.07%) and `saved term·dps=+0.42113` (-42.11%), matching the output. Also independently recomputed correlated P costs (`U.terms=1872`, `S.terms=2448`, `saved term·dps=-0.17094`), matching the family row. Calling terms are arithmetic-checked from per-case rows (`S.calls=S.act+refine`, `S.rej+S.act=J0` for all 130 rows).
- **Stage-1 work is not charged** in calls/terms/term·dps or certificate bytes. Stage 1 performs `2s` geometric-factor evaluations (each with three interval exponentials, so `6s` `iv.exp` calls) plus `O(2^s s)` interval multiplications per case. "Zero-evaluation drops" means zero Stage-2 child evaluations, not zero computation. This matters when judging practical savings in threshold/narrow cases.

---

## 3. Reported numbers verified

All per-case tables parse cleanly; per-case invariants hold for all 130 rows; family/dimension/total aggregates reproduce the note and output arithmetic.

### 3.1 Headline call/term/term·dps ratios

| Claim | Verified value |
|---|---|
| R overall saved calls / terms / term·dps | `0.5502` / `0.4951` / `0.4084` (U calls 4584, S 2062; U terms 148016, S 74737; U TD 2251232, S TD 1331770) |
| R generic / narrow / cancel_exact / cancel_near / correlated saved calls | `0.8602` / `0.9862` / `0.8661` / `0.8661` / `0` |
| R wide | saved calls `-1.6004` (1321/508 = **2.600×**, +160.0% calls); saved terms `-0.9048`; saved TD `-0.2335` |
| P overall | calls `-0.3401` (**34.0% more**; 6143/4584); terms `-0.3770` (+37.7%); term·dps `-0.3678` (+36.8%) |
| P narrow saved calls / terms / TD | `0.9114` / `0.9556` / `0.9722` |
| P generic calls / terms / TD | calls `-1.000` (2× uniform; +100%), terms `-0.2507` (+25.07%), TD **`+0.4211`** (42.11% saved) |
| P cancel_exact / cancel_near | calls `-1.000` (2×); terms `-0.6667` (1.67×); TD `-0.3704` (1.37×) |
| P wide | calls `-3.9429` (2511/508 = **4.943×**, +394.3%); terms `-2.285`; TD `-0.8438` |
| P correlated | calls `-1.000`; terms `-0.3077`; TD `-0.1709` |
| Threshold / leading below | 0 calls, saved calls/terms/TD = 1.000 (14+14 cases) |
| Threshold above | unchanged calls/terms/TD = 0 savings (14 cases) |
| Leading above | 1 call vs `J0`, exactly `J0-1` satellites rejected; saved calls `0.9862` aggregate |

### 3.2 Dimension table s=2..8

Matches the output exactly (`n`: 10,10,9,9,9,9,9 per mode):
- R saved calls: `.4000, .3750, .5000, .5521, .6094, .5391, .5525`; R rejects: `20,38,88,191,418,840,1740`; R final cert ratio: `1.040,1.059,1.026,1.012,.992,.997,.999`.
- P saved calls: `-.4250, -.4375, -.3542, -.3507, -.3420, -.3368, -.3342`; P rejects: `14,27,58,121,248,503,1014`; P final cert ratio: `1.072,1.095,1.090,1.094,1.094,1.093,1.093`.

### 3.3 Difficult controls, thresholds, counts, certificates

- Difficult set `wide + cancel_exact + cancel_near` both modes: **n=42**, staged calls > uniform calls on **28/42** (all 7 R wide, 7 P wide, 7 P cancel_exact, 7 P cancel_near; R cancels are better on 14/42), mean saved calls exactly `-23/24 = -0.958333`.
- Threshold symmetric gaps: output/tuning gives certified endpoint gaps ~`1.68e-8` to `5.05e-6` (note rounds to `1.6e-8` to `5.1e-6`; trivial rounding looseness). Above-threshold first child bound > initial share; below-threshold all children rejected; leading above/below controls behave as asserted; `TL_above_s2_P` gap `1.58e-8` rounds to note's `1.6e-8`.
- Counts: Stage-1 rejects **3335 (R) / 1985 (P)**; recomputations **813 (R) / 3544 (P)** (117 R cell-driven, 696 R budget-driven); failed coarse passes **7 (R) / 35 (P)** (P: 5 narrow + 7 generic + 7 cancel_exact + 7 cancel_near + 7 wide + 2 correlated). All match output table rows.
- Certificate bytes from JSON: uniform `315283` (R), `313307` (P); staged full trace `499587` (R), `663784` (P); staged final-only `315686` (R), `342393` (P). Exact ratios: R trace **`1.58457×`** (output `1.585×`; note says `1.59×`, a minor rounding slip; 1.5846 rounds to 1.58 at 2 dp), R final `1.00128×`; P trace `2.11864×`, P final `1.09284×`. Final-only/full ratios are exact JSON byte counts for the chosen schema; comparison is schema-dependent (staged final carries rejected-bound fields `b` absent from uniform records).
- Final rounding: 130/130 uniform and 130/130 staged pass; max staged `T/E=0.9999999242`; exact-cancel reference residual `2.72901e-72`.

---

## 4. Verdict / stopping-rule assessment

The STOP/retain recommendation is supported by these controls within the toy model:

- **Supported:** staged coarse acceptance plus Stage-1 rejection clearly helps R-mode generic/narrow/cancel cases (`86.0–98.6%` calls saved aggregate, up to `99.6%` per case in narrow/threshold controls) and P-mode narrow (`91.1%`) and threshold/leading-below controls (100% call savings); it loses on difficult controls (wide both modes, exact/near cancel P, correlated P, generic P calls/terms), and the designated difficult-control stopping rule fires (`28/42` worse, mean `-0.9583`). The threshold controls show the decision boundary is a sharp certified global inequality, not a local-magnitude heuristic.
- **Supported with qualification:** retaining Stage-1 geometric rejection and global-budget coarse acceptance "in localized/rounding-scale regimes" is the conservative reading. One nuance is that generic P-mode still gains `42.1%` in term·dps while losing calls/terms; the recommendation is about general calls/work replacement, not that coarse acceptance has no P-mode term-dps value.
- **No overclaim about uniform baseline / general P-certificate:** the uniform baseline is the explicitly defined conservative same-library baseline with per-child radius `<=E/(4J0)` (max uniform `T/E=0.1222`), not the smallest common level satisfying a global sum bound; ratios are relative to that baseline and should be read that way. The P final certificate is componentwise (see 2.4), and Mode R certifies the real rounding cell only.
- **No overclaim about general Stage-1 zero-eval:** zero-eval claims are true for Stage-2 child calls in rejected masks; Stage-1 itself still does `O(2^s s)` certified bound work, which is not included in the charged call/term/term·dps ratios. The note's scope section correctly states the toy splits once into `2^s` parity children, evaluates leaves by certified truncation, is not Zhang's one-child Gram recursion, uses separable diagonal surrogates with only `s=2,3` correlated controls, and uses the factorized separable cost model.
- **No `O(n^(1/3))`, ECDLP, asymptotic, or leading-constant claim** appears in the note, script, or output; non-claims are explicit. Non-fatal overstatements in the top summary are listed below.

---

## 5. Findings to correct or clarify (none changes any result)

1. **Top-line "reference-containment check certified" is wrong (note line 10).** Reference enclosures are auxiliary/empirical (`dps=70`, tolerance `1e-60`), as Sec. 4.5 itself says. Reword to "final rounding certificates passed; auxiliary reference-containment checks passed."
2. **Top-line savings range is overbroad (note line 10).** "86–99.6% of child calls on generic/narrow/rounding-mode cases" omits that **P-mode generic loses 100% more calls** (it only saves term·dps), and P cancel/wide/correlated lose too. Qualify: R-mode generic/narrow/cancel, P-mode narrow, plus threshold/leading-below controls.
3. **P-mode final-error bound is componentwise (note lines 143, 230).** With Euclidean ball radius `T`, `T+2^{-(P+1)}<=2^{-P}` certifies each component separately; a complex-modulus target needs `sqrt(2)` on the rounding term. State the componentwise convention (also useful for the script's `final_error_bound` label).
4. **Line 227 mislabels `mean_dps(S)` as "mean interval dps per accepted child."** The script computes `term_dps/terms`, a term-weighted mean over **all charged term evaluations including failed coarse passes/refinements**. E.g. `G_s8_P` accepted children are all at level 1 (`dps=18`), not `14.8`; `W_s8_P` final levels are `{3:9, 4:247}` (`dps 56/90`), while `50.69` includes lower-level attempts. Relabel as "term-weighted mean dps over charged terms (including recomputation attempts)."
5. **Line 226 "all active terms are recomputed one level higher" applies only to P generic/cancel/correlated.** P generic/cancel/correlated each refine every active child once from level 0 to level 1 (for generic s>=3 this is still below uniform `k_uni=2`, explaining the term·dps gain); P wide performs repeated greedy refinements up to `k_uni=4` (e.g. `W_s8_P`: 1271 calls, 1015 refinements).
6. **R full-trace certificate ratio is `1.5846×`, not `1.59×`** (line 223/229 and RESEARCH_LOG Sec. 386). Output/script's `1.585` is 4-significant-digit rounding; exact `499587/315283=1.58457`. Other ratios are correct (`1.00128`, `2.11864`, `1.09284`). Also note the byte comparison depends on the chosen JSON schemas/fields.
7. **"Exact rational parity-split identities over all cases/masks" is weaker than claimed (line 234; `verify_child_decomposition`).** It evaluates the identity at one sample point `xvec=(i%3)-1` per mask, not symbolically at all quadratic coefficients; it would miss some coefficient errors. I independently checked the full quadratic/linear/constant coefficients for representative/all R masks and the formulas are correct, but the script test should be strengthened or reworded as a sanity check.
8. **Global-ledger consistency details.** (a) In `run_staged` the stopping test is `Tsum>E` on the raw sum, while the final charge adds the `1e-90` safety (`T=Tsum*(1+1e-90)+1e-90`); compare `T_est>E` inside the loop. (b) Script asserts uniform `charge<E` (not `<=E/4`); uniform `T<=E/4` follows from the baseline construction up to the safety term and observed max is `0.1222E`, but line 234 calls it part of the asserted proof chain. (c) The reserve invariant check is skipped when all children are rejected (`n_open=0`), harmless because final `T<=E` is asserted.
9. **Stage-1 cost/certificate wording.** Line 110's "2s exponential factor evaluations" actually means `2s` geometric factors, each using three interval exponentials (`6s` `iv.exp` calls), plus `O(2^s s)` interval multiplications; none of this Stage-1 work is charged in the reported calls/terms/term·dps/cert bytes. Also the stored rejection certificate records `mask`, `act="rej_geo"`, `b` (and `share` only in the full trace), not an explicit `B^-` or inequality flag as line 110 describes; the final certificate is a valid upper-bound certificate but its fields differ from the prose.
10. **Minor threshold/item wording.** Symmetric threshold gap min/max from output are ~`1.68e-8`/`5.05e-6` (note `1.6e-8`/`5.1e-6`); line 216's "rounding cell certified" for the 14 below-threshold cases should say "final rounding certificate" for the 7 P cases as well as the 7 R cases.
