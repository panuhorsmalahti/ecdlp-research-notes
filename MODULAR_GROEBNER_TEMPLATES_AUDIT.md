# Adversarial audit: modular Groebner elimination templates toy

**Audited files:** `MODULAR_GROEBNER_TEMPLATES_OPTION.md`,
`MODULAR_GROEBNER_TEMPLATES_TOY.py`, `MODULAR_GROEBNER_TEMPLATES_OUTPUT.txt`.
**Audit action:** read-only inspection, full toy rerun, arithmetic checks, and independent spot checks of interpolation/rank. **Only this file was created.**

## Bottom line

**Pass with corrections; the main negative practical conclusion is supported.**
The toy reruns in **34.74 s** (within budget) and reproduces every deterministic
count, rank, certificate, and decision in `MODULAR_GROEBNER_TEMPLATES_OUTPUT.txt`
exactly. The reduced-multiplication template is mathematically exact, the q=3
exhaustive certificate claims are real, q=5 d<=3 gives no certificate on the two
spot controls, and the measured per-target costs do not support any practical
speedup over truth-table/MITM/BSGS or fresh F4. The work is explicitly
family-specific and makes no prime-field/ECDLP or practical speedup claim.

The significant correction is the **S_3-chain Macaulay size table**: the note
uses homogeneous monomials in 23 variables instead of the standard affine or
homogenized 24-variable Macaulay dimensions. Corrected D=8 sizes are
**7,888,725 columns / 421,200 rows / 105,300 last-link rows**, not
5,852,925 / 358,800 / 89,700. This makes the obstruction larger, not smaller.
Several smaller wording/scope corrections are listed below.

## Verified claims

### Reachable x_R sets (exact for the two toy curves)
- q=3: 729 targets, 252 signed 5-multisets, **73 distinct reachable x_R**, 378 curve x-values; all 73 are on the curve and are a strict subset of the 378 curve x-values. Fraction of q^6 = 0.1001, of q^5 = 0.300.
- q=5: 15,625 targets, 2,002 signed 5-multisets, **500 distinct reachable x_R**, 7,809 curve x-values; all 500 are on the curve and are a strict subset. Fraction of q^6 = 0.0320, of q^5 = 0.160.
- Reach-set vs truth-table zero-solution classification: 0 mismatches. Rerun reproduced 73/500 exactly.
- The `(2/15)Bx^5` asymptotic row values (32.4, 416.7) and ratios are arithmetically correct.

### Degree / size accounting
- S_3 chain: **23 variables, 24 scalar quartic equations; 18 are x_R-independent, last 6 depend on x_R and are quadratic in its 6 coordinates: 1+6+21 = 28 coefficient slots.** Correct (each `S_3` is degree 2 in each argument, degree 4 total).
- Direct descended S_6: degree **<=16 in the field element x_R**, hence total degree <=16 in six F_q coordinates and at most **C(22,6) = 74,613** monomials per scalar coefficient. Correct. (The formula `2^{m-1}=16` is consistent with m=5 and S_6 = S_{m+1}.)
- Reduced-template dense sizes: q=3 full 243x1458 = 354,294, d=2 243x126 = 30,618; q=5 full 3125x18,750 = **58,593,750**, d=2 393,750, d=3 1,050,000. Partial multiplier counts `6*|{deg <= d}|` (q=3: 6,36,126,306,576,882; q=5: 6,36,126,336) and full columns 1458/18,750 are correct.
- Symbolic coefficient table: q=3 6*243*729 = **1,062,882**; q=5 6*3125*15,625 = **292,968,750** = 6q^11 entries. Correct.
- Corrected chain Macaulay table (affine degree <=D in 23 variables, equivalently homogeneous degree D in 24 homogenized variables): columns `C(23+D,D)`, rows `24*C(D+19,D-4)`, last-link rows `6*C(D+19,D-4)`:

| D | corrected cols | corrected rows | corrected last-link rows | note's (undercounted) values |
|---:|---:|---:|---:|---|
| 4 | 17,550 | 24 | 6 | 14,950 / 24 / 6 |
| 8 | **7,888,725** | **421,200** | **105,300** | 5,852,925 / 358,800 / 89,700 |
| 12 | **834,451,800** | **189,329,400** | **47,332,350** | 548,354,040 / 140,470,200 / 35,117,550 |

  The note's values are exactly the counts of homogeneous degree-D monomials in **23** variables (and homogeneous degree D-4 shifts in 23 variables). That convention cannot contain the inhomogeneous quartic chain equations at D=4 without a homogenizing variable (or affine degree <=D basis). The qualitative conclusions (huge constants, Schur split only a factor <=4 in rows, still >10^5 changed rows at D=8) stand and are actually stronger.

### q=3 reduced multiplication template (exhaustive 729 targets)
- Template `M(x_R): A^6 -> A`, rows q^5=243, d=2 columns 126 (21 multipliers x 6 components): **0 false positives on all 73 reachable targets** (cert counts `{False:73}`; d=2 ranks 112..122).
- **597/656 unreachable certified at d=2**; the 59 misses are all unreachable (`{True:597, False:59}` in output; first misses x_R=15,24,28,30,40). d=3 (306 columns) applied to those 59: **59/59 certified**, certificate ranks 211..240. Since any unit certificate is impossible at a reachable target (evaluation at a common zero gives 0=1), the d=2/d=3 union is verified to be an **exact decision rule on all 729 targets of this curve**. Exhaustive, not sampled.
- **Certificate reconstruction:** unreachable x_R=4, 79 nonzero multiplier coefficients, recomputed product equals constant vector 1 (`verified=True`). Rerun confirms.
- **Full-multiplier sanity checks:** reachable x_R=0 has N_zero=61, rank_full=182=243-61, unit_cert=False. Unreachable x_R=4 has N_zero=0, rank_full=243=243-0, unit_cert=True. Both confirmed. Independent interpolation evaluation at all 243 points matched truth-table values; independent Gaussian rank on the 126-column matrix matched template ranks (sample x_R=0:113 reachable, x_R=4:123 certified, x_R=15:122 miss).
- **Costs:** original output: truth-table 11.39 ms/target, template 35.95 ms/target, free coefficient lookup cols+rank 18.98 ms/target, all-x_R table construction ~12.37 s / 1,062,882 entries. Rerun: 11.67 ms, 36.29 ms, 18.85 ms, 12.71 s. All support the stated ~3x slower total and still-slower-with-free-lookup conclusions.
- **Exact rank identity:** over `A = F_q[x_1..x_5]/(x_i^q-x_i) ~= F_q^(q^5)`, image dimension is q^5 - N_zero because at a common zero every product vanishes and at a non-common zero one generator is invertible pointwise. Correct; full-multiplier unit certificate existence is equivalent. Partial-degree certificates remain exact one-sided tests (no false positives possible).

### q=5 spot controls and baselines
- Output: reachable x_R=5756, N_zero=90; unreachable x_R=854, N_zero=0. For both, d=1,2,3 give rank = 36,126,336 = number of columns and unit_cert=False (1 not in column span). Rerun reproduces exactly. Thus **no certificate at d<=3 on these two controls**; the full template is 3125x18,750 / 58.6M entries; symbolic estimate ~293M entries.
- Fresh MITM rerun: q=3 11 attempts, 8 relations, 47 triple entries/22 keys, verified=True; q=5 75 attempts, 9 relations, 195 entries/90 keys, verified=True. Deterministic counts match output. Timings vary strongly with machine load (see below).
- Prior baselines checked against `m5_ext6_output.txt`: F4 q=3 15.063 s / qdim 45, F4 q=5 timeout at 23.928 s (>23 s), BSGS 0.21 ms / 0.59 ms, prior truth 12.19 / 134.24 ms per attempt. All consistent with the note. Prior symmetrized estimates (~139,389,580 cols at D=238; ~230,300 at D=46) also match `m5_symmetrized_output.txt`.

## Errors and corrections

1. **Chain Macaulay dimensions undercounted (substantive).** Section 2.2 table, three mentions of 89,700, and 5.85M columns / 358,800 rows in Section 6/7 and the output all use 23-variable homogeneous counts. Replace with the corrected table above (D=8: **7,888,725 columns, 421,200 rows, 105,300 last-link rows**). The note/output's `row-column entries` is also a typo for row x column entries. No conclusion changes qualitatively.
2. **"Reachable x_R are all curve x-values"** (Section 2.4) is false if read as equality: 73 of 378 and 500 of 7,809. The output correctly says they are a **subset** of curve x-values; reword the note accordingly.
3. **"Break-even is ~729 targets"** (Section 3) is misleading if read as break-even against the truth table. Even with free coefficient lookup the template costs ~18.9-19.0 ms/target vs truth ~11.4-11.7 ms/target, so total template cost never beats truth for any number of targets. 729 is only where upfront table construction (sum of vals+interp over all targets) equals doing that preprocessing on demand for 729 targets. Clarify or delete.
4. **"rank full" for q=5 d<=3** (output verdict and Section 4.2 discussion) must mean **full column rank** (36/126/336 = number of columns), not full row rank q^5=3125. The markdown table is numerically right; the wording "rank full" is ambiguous/incorrect.
5. **q=5 "no certificate at d<=3" is only two spot controls.** "A q=3 phenomenon, not a general q=5 shortcut" and "at q=5 d<=3 yields no unit certificate at all" overstate what was tested: one reachable and one unreachable target out of 15,625, with only that unreachable target's d<=3 certificate status checked. Reword to "no certificate on the two tested q=5 controls; universal q=5 absence not established."
6. **q=5 truth-table per-target time upper endpoint.** Section 4.3 lists truth-table q=5 as "~0.12-0.3 s"; the measured fresh values are 0.110-0.131 s (prior toy 0.134 s). 0.28-0.47 s is the d=3 rank time, not truth-table evaluation. The template is still ~0.6-0.8 s/target total and slower than truth; fix the range.
7. **Non-affine does not by itself prove "no Woodbury/rank-1/Schur update."** Degree 2/degree <=16 rules out an affine (degree-1) dependence, but a polynomial matrix could still have low-rank coefficient structure or a nonlinear low-rank factorization; nothing in the toy proves general low-rank impossibility. The supported statement is: x_R is nonlinear with 28 (chain) or up to 74,613 (direct) coefficient slots, ranks/pivots vary across targets (q=3 d=2 ranks 112..126), no compact low-rank/Schur update was found, and the natural Schur block is large and x_R-dependent. Mark as argument/empirical obstruction, not theorem. Likewise "Schur complement changes nonlinearly" follows from bilinear dependence and constant fixed block, but its rank/size is not measured.
8. **Early-rejection/component statements (Section 5) are heuristic/prior-probe evidence**, not proof for every subset: the digit-stage counts are for sequential components on the prior toy; "any 5 or fewer components have positive quotient dimension" is an expectation/uniform-density argument, and no exhaustive subset/linear-combination search at q=3/q=5 is reported here. The Frobenius-conjugate span statement (invertible recombination of the same six components) is linear algebra and correct.
9. **Timing stability.** The MITM single-run timing in the original output (0.623 ms/attempt q=3, 1.175 ms q=5) did not reproduce in my rerun under load (6.257 ms and 2.262 ms/attempt, totals 0.084 s and 0.468 s); the note's "~50x slower than MITM" is correspondingly load-sensitive (still slower by a wide margin; e.g. ~6x vs the loaded q=3 MITM run, still >100x in total for 729 targets). Deterministic counts and all qualitative cost orderings are stable; original timings should be treated as illustrative single-run values, as the note partly acknowledges.

## Proved vs empirical

**Proved / exact finite verification**
- Counts 73/729 and 500/15,625 reachable x_R for these curves via exact signed 5-multiset enumeration and independent truth-table zero scans.
- Chain algebra: 23 vars, 24 quartic scalar equations, 18 x_R-independent, last 6 quadratic in x_R (28 slots); direct S_6 degree <=16 and C(22,6)=74,613 coordinate monomials.
- Multiplication-map rank identity `rank M = q^5 - N_zero` and impossibility of false-positive unit certificates on reachable targets.
- Dense template dimensions and entry counts (other than the corrected chain Macaulay table).
- q=3 exhaustive decision rule over all 729 x_R: 0 FP, 597/656 at d=2, 59/59 remaining at d=3; exact certificate reconstruction at x_R=4; full ranks 182/243 at x_R=0/4.
- q=5 two spot controls: full column rank and no certificate at d<=3; full template/symbolic sizes.
- Family-specific scope and absence of prime-field/practical-speedup claims are explicit and consistent.

**Empirical / heuristic, not proved**
- `Theta(q^5)` scaling and the `(2/15)Bx^5` formula: two small q values plus a uniform-distribution/collision heuristic; only the combinatorial O(q^5) upper bound is immediate. The note should label Theta scaling as heuristic.
- General d=2 coverage 597/656 and d=3 coverage of misses are measurements at q=3 only; exactness of d=2/d=3 union is proved only for this curve's 729 targets.
- q=5 absence of d<=3 certificates and the claim that low-degree certificates are a q=3-only phenomenon: two controls, not exhaustive.
- No low-rank/Woodbury/Schur update and pivot-pattern change: structural argument plus observed rank variation, not an impossibility theorem; no exhaustive search for a clever low-rank decomposition.
- Early-rejection/common-zero expectations for <=5 components: heuristic and prior-probe statistics, not exhaustive over subsets/targets.
- All timing comparisons: single-run, machine-load dependent; relative ranking (template slower than truth/MITM/BSGS, comparable/generic F4 far slower) is robust.

## Final assessment

The core scientific claim is sound: in this family-specific m=5,d=6 extension-field setting, exact reduced-ring multiplication templates certify inconsistency exactly at q=3 (after d=2 then d=3) but are **slower per target than the plain q^5 truth-table scan and MITM/BSGS**, and at q=5 the low-degree certificate phenomenon disappears on the tested controls while the full template/symbolic table is enormous (58.6M dense / 293M symbolic entries). No practical O(n^{1/3}) or prime-field claim is made.

**Required before citing:** correct the chain Macaulay counts (1), fix the reachable-wording (2), break-even wording (3), "rank full" wording (4), q=5 universal wording (5), q=5 truth-time range (6), and label the non-affine/low-rank and <=5-component arguments as heuristic rather than proved (7-8). With those edits, the note and output are reliable and the toy is reproducible in ~34 s.
