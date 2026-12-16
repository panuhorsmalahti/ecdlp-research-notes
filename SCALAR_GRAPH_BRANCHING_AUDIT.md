# Independent audit: Codex5 Priority 1 scalar-graph branching deliverables

**Files audited:** `SCALAR_GRAPH_BRANCHING_OPTION.md`, `scalar_graph_branching_toy.py`, `scalar_graph_branching_output.txt`, `RESEARCH_LOG.md` Sec.179.  
**Audit date:** 16 Dec 2026. **Scope:** exact finite-field diagnostic toys only; no ECDLP or asymptotic claim is made or supported here.

## 1. Rerun and reproducibility

- Ran the unchanged script twice with output redirected to temp files (a temp-dir copy and a direct workspace invocation). Exit code 0 both times.
- Both reruns produced 322 lines; **319/322 lines matched byte-for-byte**. The only differences were the two DP timing fields (lines 171, 176) and total runtime (line 321): original 93.37 s; temp-copy rerun 90.92 s; direct rerun 86.09 s. All numerical, fixture, seed, count, and verdict lines were identical.
- No existing workspace file was modified by this audit.

## 2. Verified items

**Formal/mathematical core (modulo the encoding wording correction in Sec.3.1):**

- Fixture checks (`nG=O`, distinct orbit, curve equation, `#E(F_p)=n`), injective `n`-codeword sets, and bit widths are correct for T101, T211, E11_13, E17_11, E23_31.
- For prefix cut `A_t={u_1,...,u_t}`, the factorization `H_{A_t}=U V^T` gives `rank H_{A_t} <= W`; hence `W >= max_t rank H_{A_t} >= max_t R_t`, and `W >= R_floor(m/2)`. The direction of the min/max argument is correct.
- Prefix contraction replaces unpinned scalar factors by `M_i(0)+M_i(1)`; uniqueness of `k` makes each prefix count 0/1 (also modulo 2), and at most `b` adaptive bit queries recover `k`.
- Deterministic residual-support count `d(A)` is distinct nonzero row supports, not nonzero row count; `rank_F(H_A) <= d(A)` can be strict. Reporting `d(A)` without the zero sink is explicitly stated; balanced primary cuts do have zero rows (`2^7>107`, `2^8>227`).
- Complete-ordering subset DP recurrence, empty-set initialization, complement handling (`H_{A^c}=H_A^T`), reconstructed ordering check, and brute-force `5!=120` check are correct. DP values reproduce: T101 54/54 (rank/rows), T211 113/114, small controls 7/6/13 (rank; rows 7/6/14).
- Triangular-minor/unique-restricted-matching value is exact via leaf stripping plus exact core DFS; I additionally checked the core DFS against brute-force triangular minors on 300 random `<=4x4` matrices and 100 random supports, with no mismatch. The greedy induced-matching quantity is only a **lower bound** and is labelled as such; the report correctly distinguishes it from maximum induced matching and does not use the invalid leaf-edge shortcut.

**Main numerical claims reproduced (all exact unless marked sampled):**

| Check | T101 | T211 |
|---|---:|---:|
| Primary balanced cuts | 6,435 | 24,310 |
| Min rank F2/F3/F101 | 46/46/46 | 92/92/92 |
| Max / avg rank | 107 / 68.486 | 227 / 140.450 |
| Min `rows_sup` | 46 | 92 |
| Cuts with rank `< rows_sup` | 2,730 (all fields) | 17,390 F2; 17,389 F3/F101 |
| Exact triangular-min min | 46 | 92 |
| Greedy induced-matching LB min | 42 | 80 |
| Field-dependent cuts | 0 | 7 |
| Random seed 163 min rank/rows | 54/54 | 114/114 |
| Generator 2G / 3G min rank | 46 / 45 | 94 / 96 |
| Fixed-ordering block / interleave / bit-reversal max ranks | 107 / 76,66 / 70 | 227 / 146,155 / 134 |
| Positive controls | transducer min rank/rows 2, ordering max 3 | low-rank cut rank 8 vs 50 supports, 70 field-dependent cuts; width-8 ABP rank 8 with 77 distinct rows |

Alternative compressed encodings match the table for T101/T211 (minima 46/47/47 and 92/92/92/92, with greedy 39/42/42 and 80/83/80/80). Sampled uncompressed T101/T211 rows reproduce 87 and 198 at 2,000 cuts each and are explicitly marked partial in output. The fixed/alt/control minima and all reported counts/quantiles/field-diff counts in the option match the output. No hidden target-dependent construction or stored factorization was found; all diagnostic matrices are built from the enumerated orbit, and construction cost is correctly identified as `Omega(n)`.

## 3. Corrections and issues

1. **Formalization/encoding ambiguity (must correct wording; computation unaffected).** `e(P)` in Option Sec.1.1 already contains the scalar bits `s`, yet Sec.1.1 writes `F_G(s,z)=1` iff `z=e([s]G)`: `e(P)` has `2b+1` bits, so `(s,z)` would have `3b+1` bits, while the report then says the domain is `2b+1` bits. Also Sec.1.5 says to fix coordinate variables to `q=e(Q)`, but `e(Q)` contains `k`; fixing the full `e(Q)` would reveal `k` and collapse the function to a delta. Correct formulation: let `z_pt(P)=(x-bits, sigma)` (or the chosen point-only encoding; it is already injective with the `x=p` sentinel), let the codeword be `(s, z_pt(P))`, and define `F_G(s,z_pt)=1` iff `0<=s<n` and `z_pt=z_pt([s]G)`. Then the target uses public `z_pt(Q)`, and scalar variables remain unfixed. The script builds exactly these `(s,z_pt)` codewords, so all matrices/ranks are right; the report's arity and "public encoding `e(P)`" wording are not.

2. **Small-control balanced minima in Option Sec.5 table (factual error).** The primary entries for E11_13/E17_11/E23_31 in Sec.5 are actually DP maxima, not balanced-cut minima. Exhaustive recomputation gives:

| Fixture | Balanced cuts | Min rank F2/F3/F101 | Min `rows_sup` | Min exact triangular | DP max rank / rows |
|---|---:|---:|---:|---:|---:|
| E11_13 primary | 126 | **5/5/5** | **5** | **5** | 7 / 7 |
| E17_11 primary | 126 | **5/5/5** | **6** | **5** | 6 / 6 |
| E23_31 primary | 462 | **12/12/12** | **12** | **12** | 13 / 14 |

The current table has 7/7/7, 6/6/6, 13/13/13 for rank and 7/6/14 for `rows_sup`, which conflates DP optima with balanced minima. Also, Option line 265 says these primary balanced minima "are in `scalar_graph_branching_output.txt`"; they are **not printed there** (only their DP optima are). Uncompressed small-control entries in the table are correct.

3. **Sparse-realization argument in Sec.6 needs repair (conclusion survives).** Having `n` ones in each diagnostic cut matrix does not by itself lower-bound nonzero entries `L` of a sparse representation; the width-8 ABP control is an explicit counterexample of a small representation whose cut matrix has 15,463 ones. Likewise, citing dense `L` is not a proof against sparse representations. A correct short argument is available: at any prefix cut `t`, the reachable states from `a` span every row `U(u)`, so `rank H_{A_t} <= |R_t|`; each reachable state needs a distinct incoming nonzero entry in `M_t(0)` or `M_t(1)`, hence `L >= |R_t| >= rank H_{A_t} >= R_t^min`. At the balanced cut this gives `L >= 46/92 > B=4.75/6.10`, directly excluding the sparse target `L<=B^{1+o(1)}`. The report should state this (or omit the invalid cut-weight inference); the stopping conclusion is unchanged and actually strengthened.

4. **Uncompressed T101/T211 sampling logic (overstatement).** `min(sample) >= min(full)`, so the sampled minima 87 and 198 are **upper bounds** on the exact minima. They show the sample is far above threshold, but cannot prove the exact minimum is far above threshold, nor that full-scan uncompressed minima cannot fall below 45/92. The report acknowledges "exact minimum is not known/partial" in places, but bottom-line/Sec.5/Sec.6 wording ("even the sampled minimum is far above thresholds", "alternative encodings only 45–198") should explicitly restrict those statements to the sampled/observed values. The negative verdict does not rely on the sampled uncompressed rows because primary/compressed encodings are exhaustive.

5. **Random-control direction/stopping wording (sign is reversed).** Elliptic minima 46/92 are **smaller** than random-control minima 54/114. For representation width, smaller is favorable (the elliptic graph is modestly narrower), not "no width advantage" in the compactness sense. Option line 222 and the output stopping line `no advantage vs seed-163 random control=yes` (script line 1366) describe this backwards: the script prints "no advantage" precisely when `rowsmin < random_target`, which is actually a modest width advantage. The correct statement is: there is no near-affordable width and no elliptic *obstruction* gap (the elliptic minima are modestly lower than random, the opposite direction of an obstruction advantage). Stopping should rest on the huge gap to threshold, not on a literal claim of "no advantage." Also, the random-control 54/114 figures are **balanced-cut minima**, not complete-ordering optima; calling them "optimum" in the bottom line is misleading because no random-control subset DP was run.

6. **Location of T211 greedy minimum (minor factual error).** Option line 187 says global greedy minima 42/80 are "at other cuts." Recheck shows T101's greedy 42 is at another cut (bits `(2,7,8,9,10,12,13)`, rank 47), but T211's greedy 80 is at the **same** rank-minimizing cut (bits `(2,5,8,10,12,13,14,15)`). Correct to "42 at another cut (T101) and 80 at the same minimizer (T211)."

7. **Wording/scope issues (minor).**
   - Option line 206 says "all field ranks equal to row counts on primary"; literally false: fields agree along the tested fixed orders, but rank can differ from `rows_sup` (e.g. T101 `interleave_MSB` max rows 70 vs rank 66; T211 bit-reversal max rows 143 vs rank 134).
   - Option line 52 gives uncompressed `m=3b`; for E17_11 `xbits=5`, `m=14`, not `3b=12` (the table correctly uses 14).
   - "Consistent scaling" rests on two primary fixtures; closure is valid only for these fixtures/fields/encodings/orderings, not an asymptotic family or all weighted branching programs. Condition 4 ("no construction mechanism") is an absence in this study, not a proof of impossibility.
   - `RESEARCH_LOG.md` Sec.179 matches the output on the main numbers. Minor imprecisions there: "interleaved/reversed ~66-155" does not cover `reverse_all` maxima 107/227 (the option correctly separates it); "2490 cuts rank<supports" is the F2 count (F3/F101 are 2450); the small-control DP summary should note E23_31 rows_sup DP is 14 while rank DP is 13.

## 4. Verdict

**The negative/stopped verdict stands for the tested cut-rank model on T101/T211 over F2, F3, F101, the tested encodings, and complete-ordering optimization.** Primary exhaustive balanced minima 46 and 92 (and observed/affordable comparisons 45–96 for compressed/generator alternatives) remain far above `n^(1/6)` and even `n^(1/3)`; the DP optima 54/113 (T101/T211) confirm no ordering escapes this; no sparse realization or public construction is supplied, and diagnostic construction from the full orbit is `Omega(n)` and disqualified. The required changes are to wording/formalization, the small-control table/output, the sparse argument, and the random-control/sampling interpretation; none changes the primary lower bounds or the decision. No `O(n^(1/3))`, sublinear, or ECDLP claim is made.

**Audit file:** `SCALAR_GRAPH_BRANCHING_AUDIT.md`
