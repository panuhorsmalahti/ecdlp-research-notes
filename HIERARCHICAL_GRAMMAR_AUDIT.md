# Independent audit: `HIERARCHICAL_GRAMMAR_OPTION.md` (Codex5 Priority 7)

Audited files: `HIERARCHICAL_GRAMMAR_OPTION.md`, `hierarchical_grammar_toy.py`,
`hierarchical_grammar_output.txt`, and `RESEARCH_LOG.md` Sec. 184.
Only this audit file was created; no existing workspace file was modified.

## Bottom line

**The negative / stopped verdict stands for the tested scope, subject to the
wording and count corrections below.** The core empirical facts reproduce:
exact CNF grammars and CYK parsing are correct; DFA/tree grammar sizes are
linear in `n` under all six orderings; the box control is `O(b)`; the
palindrome control has an exact `5r`-production CNF while a fixed linear cut
has rank `n`; target and exhaustive-validation checks show zero spurious
accepts. Nothing here claims or supports `O(n^(1/3))` or an ECDLP algorithm.
No false claim was found that balanced-cut/fooling-set ranks bound
unrestricted CFGs; the note repeatedly disclaims that reading. However,
several statements about *what* the palindrome control shows, about
context-class "lower bounds", and a number of counts/ranges are wrong and
should be corrected (none overturns the negative verdict).

## Re-run and output comparison

- Copied the script to a temp directory and ran it directly with Python
  3.13.14 and Z3 5.5.0 (so the workspace output was not overwritten).
  Exit code 0; elapsed ~59.3 s (`Total runtime: 58.96 s`) versus the recorded
  43.31 s (host/load timing only).
- Both files have 753 lines. 18 lines differ, all in the timing columns of
  Section 5 rows `N=5` and in `Total runtime`; **zero substantive/result
  differences** (same 57,861 bytes, same statuses and counts).
  Recorded Section 5 query max is 0.04 s; temp rerun max is 0.12 s (timing
  only, all UNSAT/SAT statuses identical). Reproducibility is deterministic
  apart from timings.

## Verified items (independent recomputation / output parsing)

- **Fixtures/language**: All 7 fixtures are smooth prime-order toy curves;
  independent orbit rebuild gives `nG=O`, distinct points, correct curve
  membership, correct `bw=ceil(log2 n)`, `cw=ceil(log2(p+1))`, `m=bw+2cw`,
  and 6 valid position orderings. `|L_G|=n`, fixed word length `m`.
- **Grammar correctness**: For canonical TRUE grammars, independent residual
  counting reproduces `DFA_part`; independent prefix/tree counts reproduce
  `prod_ENUM` and `prod_TREE`; explicit yield-set computation for DFA and
  tree-DAG grammars equals `L_G` exactly (no extra words); rules are CNF,
  no epsilon/unit, all nonterminals reachable/productive. Box grammars are
  exhaustively exact against `{s<n,0<=x<=p,0<=y<=p}` for `m<=12` (F3, F5,
  F11, F13; 256/512/4096/4096 words) and sampled exact for larger fixtures.
  Palindrome grammars have exactly `5r` productions and `4r` nonterminals
  (`20/16`, `25/20`, `35/28`), all `2^r` valid words accepted; structure is
  exact (independent checks for R7 included).
- **CYK/parser**: The bitmask CYK recurrence and chart-search witness
  recovery are correct; CNF guarantees fixed-length membership. The
  documented `O(L m^3)` time (more precisely `O(P_bin m^3+P_term m)`) and
  `O(L m^2)` bits chart memory are the right bounds; acyclic trimmed
  grammars have `|N|=O(L)`.
- **Canonical upper bounds** (match output and note):
  - F11/F17/F31/T101: `prod_DFA = 86/160/252/1116`,
    `prod_ENUM = 112/208/373/1715`, `prod_TREE = 43/77/123/418`;
    `DFA_part = 75/143/221/1009`.
  - Box T101: `box_part=38`, `box_prod=67` versus graph `1009/1116`.
    Box sizes F3..T101: part `12,14,18,20,26,20,38`, prod
    `21,24,32,36,42,39,67` (O(b)).
- **Orderings/permutation**: 42 TRUE rows (7 × 6). Ranges in the note
  (T101 `pDFA 1013–1116` vs `pENUM 1606–1715`; F31 `214–259` vs
  `326–373`; F17 `134–160` vs `178–208`; F11 `74–86` vs `98–112`) match.
  In block orders `SXY_BLOCK`/`XYS_BLOCK`, `DFA_part` and `prod_DFA` are
  exactly invariant across TRUE/RAND1/GEN_u2/GEN_u3 (where computed):
  all fixtures match; this is expected because block order factors the
  minimized DFA into scalar-prefix states plus coordinate-suffix states.
  Interleaved controls stay in the same ~linear band. Reversal check is
  invariant on all 7 fixtures as reported.
- **Ranks/context counts**: T101 SXY cut-rank profile matches
  `[2,4,7,14,27,54,107,107,105,...]`; `maxBndRk=107`, root cut and
  `rootTreeRk=105`, `maxNodeRk=105`, `maxNodeFool=105` (greedy LB for
  `>15` ones), `maxCtx=105` (max over orderings 105; F31/F17/F13/F11
  maxCtx `31/17/13/11`). `T101 SLICE_SXY` max cut rank `104`. GF(2) rank
  and fooling-set implementations are sound (fooling set exact for `<=15`
  ones via branch-and-bound, greedy otherwise, clearly marked).
- **Exact covers (count correction)**: Output does **not** contain only 74
  cover rows; it contains **107** numeric `cov` rows: 37 cuts (F3/F5/F11/F13)
  + 70 tree nodes (F3 7, F5 8, F11 11, F13 11, F17 11, F31 9, T101 13).
  All 107 satisfy `cov = max(rank,fool)`. An independent exhaustive search
  for disjoint all-1 rectangle partitions found an explicit partition of
  size `max(rank,fool)` for every one of the 107 rows, so cover = partition
  = `max(rank,fool)` on this data. The exact-cover/branch-and-bound code is
  otherwise consistent with the output.
- **Membership, target pins, controls**: Exhaustive length-`m` canonical
  membership F3/F5/F11/F13 gives 256/512/4096/4096 words, accepted
  `3/5/11/13`, spurious 0, missed 0. Target-pin rows: 42 TRUE rows, totals
  `405` tested, `405` recovered with exact scalar/point and independent
  `ec_mul` check, `0` spurious accepts; `n<=17` tests every mismatch
  `n(n-1)` per ordering (6/20/110/156/272), F31/T101 seeded subsets.
  Control witness rows (63): RAND1 all 6 orderings, GEN_u2
  SXY/SLICE_SXY/MIRROR_IO, all recovered, 0 spurious.
- **Bounded CNF synthesis**: The acyclic ordered-CNF reduction is valid for
  finite languages in CNF (productive reachable binary cycle pumps lengths).
  Z3 encoding is faithful for positive derivability (existential) and exact
  for negative non-derivability. 43 rows: sanity `{01,10}` UNSAT at `L=3`,
  SAT at `L=4` with 4 productions; F3 N=4 UNSAT for all `L=4..22` (19 rows;
  22 is the maximum possible production count with 4 ordered NTs); F3 N=5
  UNSAT for all `L=4..25` (22 rows); no SAT candidate/timeout. F3 words are
  `00101101,01011001,10011100`; all six listed negatives are not in `L`.
  This is only a bounded statement on that ordered-CNF class and finite
  sample (in fact 5 of 6 negatives are box-valid graph-invalid words,
  1 violates scalar range), not a global lower bound.

## Corrections needed (in priority order)

1. **Palindrome "balanced-cut" claims are false as stated.** For
   `PAL_R4/5/7` (and CMPAL), the rank-n cut is the fixed linear cut
   `i=r=m/3` (the `w | rev(w)0^r` boundary): cut-rank profiles for PAL_R7 are
   `[2,4,8,16,32,64,128,64,32,16,8,4,2,1,1,1,1,1,1,1]` (rank 128 only at
   `i=7`). The balanced root cut `floor(3r/2)` and every balanced-tree node
   have rank only `4/8/16` (`rootCutRk=rootTreeRk=maxNodeRk=4/8/16`), not
   `n`. The exact explicit CNF is tiny (`5r`), so the valid lesson is:
   **a fixed linear cut (including the non-balanced cut `i=r`) can have
   rank/fooling bound `n` while the unrestricted CFG is tiny**; this is
   still enough to show cut-rank bounds at fixed cuts are not general CFG
   lower bounds, but not "every single balanced cut is full-rank" or
   "balanced-split lower bounds equal n". Correct:
   - `HIERARCHICAL_GRAMMAR_OPTION.md` lines 23–26, 159–163, 385–389, 475–478;
   - `hierarchical_grammar_output.txt` lines 206–208 ("balanced-split
     tree/cut ranks can still equal n");
   - `RESEARCH_LOG.md` Sec. 184 ("balanced-cut ranks still reach n").
   Also the table column `maxBndRk` is the maximum over all `m-1` linear
   cuts, not a balanced-root rank.
2. **Context-class counts are diagnostics, not lower bounds.** `maxNodeCtx`
   is not proved to bound grammar nonterminals/productions and is false as
   a general nonterminal lower bound: `PAL_R7` has `maxNodeCtx=32` while its
   exact explicit grammar has only `4r=28` nonterminals. A shared
   nonterminal only forces every *context in which that nonterminal is
   used* to accept both yields; it does not force the global context sets
   `C(u)` (which may be witnessed by other nonterminals) to coincide.
   Remove "Balanced context lower bounds" from the stopping-rule row
   (`HIERARCHICAL_GRAMMAR_OPTION.md` line 196) and treat `maxCtx` as a
   structural diagnostic; keep only the fixed-cut/node rectangle
   rank/fooling/cover bounds as aligned-grammar production lower bounds.
   `HIERARCHICAL_GRAMMAR_OPTION.md` line 290–292's conditional substitution
   statement is itself true, but the count is not a lower bound.
3. **Exact-cover count: 74 → 107.** `HIERARCHICAL_GRAMMAR_OPTION.md` line
   413 and `RESEARCH_LOG.md` Sec. 184 say "74" computed cut/node rows; the
   output actually displays 107 computed `cov` rows (37 cuts + 70 nodes),
   all 107 match `max(rank,fool)`. (74 is only the complete-fixture subset
   F3+F5+F11+F13 = 37 cuts + 37 nodes; small nodes in F17/F31/T101 add 33
   more computed rows.) Also the inference "`cov=max(rank,fool)` implies
   partition number = cov" is not valid as stated: in general
   `rank <= cover <= partition`, so `partition >= cov` is all that follows.
   The equality *is* true on this data (independent exact partition search
   gives partition = cov = max(rank,fool) for all 107 rows), but the
   option/output wording (option lines 278–285; output lines 219–220)
   should either claim only the lower bound `partition >= cov` or cite the
   partition check. Clean up the garbled sentence in option lines 278–280
   ("... and `<=` cover? rank is a partition lower bound"): rank is a lower
   bound on both cover and partition.
4. **Numeric range corrections**:
   - Verdict (option lines 12–14) says `prod_DFA` is "within a constant
     factor 0.65–0.8" of `prod_ENUM`; false. Canonical SXY ratios are
     0.651–0.920; across all 42 TRUE fixture/orderings they are
     **0.615–0.958** (min F31 BITREV `225/366`, max F3 BITREV `23/24`;
     controls stay inside this range). Stopping table line 195's
     "0.65–0.92x across fixtures/orderings" is also wrong; use
     "0.65–0.92 canonical SXY; 0.615–0.958 all tested orderings".
   - Tree-DAG "~3.7–4.7n" is true only canonically (3.69–4.67n); across
     all TRUE orderings it is **3.65–5.20n** (F31 MIRROR 113/31;
     F5 XYS 26/5). Qualify line 195 / line 356.
   - "Interleavings sometimes reduce DFA states by ~10–15% at T101"
     (line 466–468): at T101 the max reduction is ~10.2%
     (`SLICE_XSY`: 906 vs 1009); ~17% occurs at F31 MIRROR (183 vs 221).
   - "`SLICE_SXY` still peaks at `n` for F11/F13/F17/F31" (line 405–406):
     F13 `SLICE_SXY` peaks at **12**, not `n=13` (profile
     `[2,4,6,8,11,12,10,10,6,4,2]`); F11/F17/F31 do peak at `n`.
5. **Scope wording (minor, no number changes)**:
   - Exhaustive length-`m` membership is only for the **canonical
     `SXY_BLOCK`** grammar (output heading says so; option lines 310 and
     422–426 should say canonical-only, not all orderings).
   - Recorded palindrome membership checks cover only **r=4,5** (output
     4.4); the R7 grammar is construction/statistics-only in the recorded
     output. Independent checking confirms R7 exact on all 128 valid words
     plus random negatives, but option lines 435–437 should say "r=4,5" or
     include R7 in the check.
   - Section 4.3 witness tests are only RAND1 (6 orderings) and GEN_u2
     (3 orderings); **GEN_u3 is never witness-tested**. Also "T101 RAND1
     8/8 per ordering" (option lines 433–435) is actually 7/7 for
     `SLICE_XSY` (8/8 for the other five; F31 GEN_u2 is 8/8, 7/7, 7/7).
   - For `n>17`, fixed targets are deterministic but invalid mismatched
     pairs are seeded-random only (no deterministic fixed invalid pairs);
     phrase lines 314–315/430–432 accordingly.
6. **Bounded-synthesis wording (minor)**: State explicitly that the
   acyclicity/topological argument is for **CNF** grammars after
   epsilon/unit elimination (general CFGs can have harmless unit cycles);
   the note already qualifies "within tested class". Also note the
   negative sample is 5 box-valid graph-invalid words + 1 scalar-out-of-range
   word (still fine, but 3 positives + 6 negatives is a very small sample).

## Final assessment

- **Verified as sound**: language formalization, exact CNF constructions,
  CYK/witness logic, DFA/trie/tree/box/palindrome sizes, 42 ordering rows,
  T101/F31/F17/F11/F13 rank/context maxima (105–107 for T101), 405/405
  target recovery with 0 spurious accepts, exhaustive 0/0 checks, box
  exactness, permutation-invariance in block orders, and all bounded-Z3
  statuses. No prohibited `O(n^(1/3))`/ECDLP claim appears.
- **Does the negative/stopped verdict stand?** **Yes, within the tested
  scope.** The corrections affect interpretation/counts/wording, not the
  main evidence: no ordering gives sublinear grammar size; box/format
  sharing is separated; exact parsing rejects spurious combinations; the
  tiny bounded probe gives no compact grammar; and no cheap public compact
  construction is exhibited. It remains a finite toy negative study, not a
  proof of general impossibility.
