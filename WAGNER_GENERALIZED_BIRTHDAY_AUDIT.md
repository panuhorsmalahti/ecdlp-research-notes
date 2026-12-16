# Adversarial audit: Wagner / generalized birthday option

**Audited files:** `WAGNER_GENERALIZED_BIRTHDAY_OPTION.md`, `wagner_ksum_toy.py`,
`wagner_ksum_toy_output.txt` (read-only; no existing file modified).
**Date:** 15 Dec 2026. **Rerun:** `python wagner_ksum_toy.py`, 0.45 s, line-for-line
match with the stored output ignoring the elapsed-time line.

## Bottom line

**Sound negative conclusion; exponents and memory tradeoffs verified.** The
prime-order lifting reduction, Wagner thresholds, critical-density frontiers,
saturated `k>m` cases, full-table exponents, and toy numbers are correct as
stated. The `O(n^(1/3))` objective remains unattained by the studied
merging/dissection/full-table methods, and the lower-bound discussion is
correctly conditional. Findings are reporting/wording defects, not changes to any
exponent or to the verdict:

1. **Part C overclaim (factual under the printed metric):** "even a successful
   repeat costs more operations than MITM" is false on the reported run:
   conditional on success, Wagner-repeat averages **77.6** ops vs MITM **90.0**
   ops on solvable `n=12` instances. Only the all-trial average is larger
   (121.2 vs 102.2). The Wagner op counter also omits bucket-build/lookup loops
   that MITM counts, so the two op counts are not apples-to-apples.
2. **Minor theory/text slips:** the saturated 6-tree "both 3-subtrees zero
   prefix" wording only hits targets `T = 0 mod B` (use complementary prefixes
   `s_A+s_B = T mod B`, or a shifted target); the m=5 full-3-sum sentence
   "per-decomposition time is still Theta(B^3)" conflicts with its own online
   `Q_eff=B^2`; the Section 3.4 claim `P>=B^3, Q>=B^2` fails at `j=2,5,6`
   (though `P+BQ_eff>=B^4` still holds for every `j`).
3. **Minor toy-reporting nits:** Part C "MITM mem 64" is hardcoded `L^2`, not
   the measured table occupancy (sample average ~61 at `n=9`, ~64 at `n=12`);
   Part B calls the MITM table "`B^3`" though distinct-key storage is
   `C(B+2,3)=20,35,56,120` as correctly tabulated.

## Verified

- **Prime cyclic group lift (Sec. 1.1).** Prefix matching is homomorphic only
  in a 2-group; `Z/n` for prime `n` has no proper subgroup/quotient, so low bits
  of residues mod `n` are not a homomorphism. With `M=2^L > k(n-1)`, every
  integer `k`-sum lies in `[0,k(n-1)] < M`, so congruence mod `n` is exact
  equality to one of `T+ell*n`, `ell in {0,...,k-1}`, and low-bit constraints in
  `Z/M` are ordinary integer bit congruences. Any valid lift satisfies
  `T+ell*n <= k(n-1) < M`. At most `k` lifts are tested, and
  `M < 2k(n-1) < 2kn`: exact `O(k)`-lift, `O(log n)`-bit overhead. The
  interval-matching remark over `Z/n` costs a fixed `O_k(1)` factor (2 per
  level), consistent with the claim.
- **Wagner thresholds (Sec. 2.2, 2.4).** `L=N^(1/3)` for `k=4`; `k=5,6,7` via
  fixing arbitrary elements in the `k-k'` extra lists and running the `k'=4`
  tree (`k'=2^floor(log2 k)`), still `L=N^(1/3)` with
  `T=M=tilde-Theta(N^(1/3))`; `L=N^(1/4)` for `k=8`. At density 1,
  `L=N^(1/k)` is strictly below threshold for every `k>=4`; the k-tree LP forces
  all pre-root filtering to zero, giving `T=M=tilde-Theta(N^(1/2))` (MITM).
  Minder-Sinclair `T=N/L^2` for `k=4`, `L in [N^(1/4),N^(1/3)]`, matches MITM
  at `L=N^(1/4)` and Wagner at `L=N^(1/3)`. At critical `n=B^m`, `L=B` is far
  below threshold (`B < B^(5/3)` for m=5; `B < B^2` for m=6). Dinur's dense
  `K=6` memory `N^(1/6)` does not rescue density 1: it needs leaf lists of size
  about `N^(1/3)`, not `B=N^(1/6)`.
- **Critical frontier and memory (Sec. 2.3, 3.1, 3.2).**
  - m=5,k=5: query `B^3`, memory `B^2` (2+3 MITM); loop+SS4 gives time `B^3`
    memory `B`. m=5,k=4: query `B^2`, memory `B^2` (SS `B`), `W=B^3`.
  - m=6,k=6: time `B^3`, memory `B^3` (MITM); 3+3 prefix-bucket dissection
    `(B^3,B^2)`; loop one element + 5-list dissection `(B^4,B)`. The 3+3
    dissection cost check (`Q=L` buckets, `L^2` work per head, `L^2` peak
    storage) is correct. m=6,k=5: query `B^3`, memory `B^2` (SS `B`), `W=B^4`.
  - Shared/full tables at fixed `beta=1/6`: 3+3 streaming P=`B^3`, B relations
    total `B^4=n^(2/3)`; full 4-sum P=`B^4`, Q=`B^2`, total `B^4=n^(2/3)`;
    full 5-sum total `n^(5/6)`; full 6-sum `n`. `T_j=B^j+n/B^(j-1)+B^2`
    balances at `beta=1/(2j-1)`, exponent `j/(2j-1)`.
  - Optimized full-table exponents verified: m=5 best `5/9` (`j=5`, beta
    `1/9`, memory `5/9`); m=6 best `6/11` (`j=6`, beta `1/11`, memory `6/11`);
    other m=6 values `3/5,4/7,5/9,6/11` at `1/5,1/7,1/9,1/11`; m=5 values
    `2/3,3/5,4/7,5/9` at `1/3,1/5,1/7,1/9`. Neither reaches `n^(1/2)`.
  - Saturated `k>m`: m=5,k=6 `(T,M,W)=(B^2,B^2,B^2)` (split 6 as two
    3-subtrees, filter `log B` bits each, root remaining `4 log B`; one
    independent subtree prefix among the `B` solutions leaves O(1) survivors;
    density `rho=B`). m=5,k=8 `B^(3/2)` verified by LP
    `P1=1/10,P2=2/5,b1=b2=3/10`. m=6,k=8 `B^2` verified by LP
    `P1=0,P2=1/3,b1=b2=1/3,b3=0`. These solve `k`-sum over `k` copies of `F`,
    not the bounded `m`-decomposition.
  - Generalized k=6 tree optimized at `beta=1/5` (m=6): query and memory
    `B^2=n^(2/5)`, B relations total `n^(3/5)`; ties the j=3 full-table
    early-stop exponent with less memory, does not reach `6/11`.
  - Cube-root budget: at m=6 beta=1/6, `P=O(B^2), Q=O(B)` with B relations and
    LA would be `O(B^2)=O(n^(1/3))`. No studied method attains it; all rows
    satisfy `P+B Q_eff = Omega(B^4)`. For m=5 the LA floor at critical beta is
    `B^2=n^(2/5)>n^(1/3)`.
- **Conditional status (Sec. 5).** 6SUM (`n=Theta(B^6)`) and 5SUM
  (`n=Theta(B^5)`) barriers (query `B^(3-o(1))`), dense Wagner/Dinur optimality
  (Dinur-Keller-Klein, dense `L>>N^(1/k)` only), and 3SUM/3SUM-indexing on
  `C=F+F` are stated as conditional. No unconditional lower bound for arbitrary
  algorithms or multi-target `Omega(B^4)` is claimed. Cross-check:
  `SUM_INDEXING_TRADEOFFS_TOY.md` indeed bottoms at `6/11` for full 6-sum and
  Fiat-Naor k=4 at delta=0; Dinur-Golovnev and k=3 rows are worse.
- **Toy Part A.** Rerun matches: 480/480 targets verified (120 per B: 60/60
  reachable + 60/60 unreachable). Build ops `B^2*6 = 96,216,384,600`; MITM
  memory `B(B+1)/2 = 10,21,36,55`; totals `1356,2822,5128,8249`; SS4 heap
  memory `B = 4,6,8,10`, totals `16870,36869,74298,117000`; SS4 ops higher due
  to up to 4 lifts and two heap streams. `O(B)` vs `O(B^2)` memory and no time
  gain confirmed. Primes `257,1297,4099,10007 >= B^4` prime.
- **Toy Part B.** Rerun matches: 240/240 verified (72,72,48,48; reach/unreach
  36/36,36/36,24/24,24/24). MITM build `B^3*seeds = 384,750,864,2048`, table
  sizes `20,35,56,120`, totals `3308,6090,6971,16173`. Dissection `Q=4,8,8,8`,
  totals `71229,166329,203803,417179`, peak stored **10,8,21,21** vs MITM
  **20,35,56,120** — finite-B confirmation of `(B^3,B^2)` vs `(B^3,B^3)`, not
  an asymptotic timing claim. Correctness asserts every witness and brute-force
  reachability controls.
- **Toy Part C counts.** `L=8=2^3`; `n=9=3t` is dense threshold `N^(1/3)`,
  `n=12=4t` is critical `N^(1/4)`. Counts match output: exists 200/200 vs 136;
  MITM success 200 vs 136 (exact whenever solution exists); Wagner single-run
  success 123 vs 24, avg ops 20.0 vs 22.0, max pair list 16 both; repeat<=L
  success 198 vs 111, avg ops 40.0 vs 121.2. All witnesses verified. Dense
  asymptotic speedup (`O(L)` vs `O(L^2)`) and critical-density Wagner weakness
  are real.

## Errors / corrections

1. **Part C conditional-op sentence (line 436) is false as written.** Exact
   rerun instrumentation: at `n=12`, random-repeat successful runs average
   **77.6** ops (111 successes), while MITM on the 136 solvable instances
   averages **90.0** ops (102.2 is the all-200 average including 64
   unreachable-scan instances). Correct replacement: "the overall repeat
   average (121.2 ops, including failed repeats) exceeds MITM's overall average
   (102.2), but on solvable instances a successful repeat is cheaper than MITM;
   the no-advantage conclusion rests on false negatives (25/136 after 8 repeats)
   and on uniform-cost accounting." Also state that Wagner's op counter omits
   bucket-build/lookup loops included in MITM's count (functions `merge_pairs` /
   `wagner4_xor_once`), so raw 20.0 vs 72.4 overstates the tiny-`L` gap; the
   asymptotic `O(L)` vs `O(L^2)` conclusion is unaffected.
2. **Saturated 6-tree zero-prefix wording (lines 217-224; same for zero-target
   tree in 2.3).** Forcing zero low `log B` bits in *both* 3-subtrees makes
   every cross-sum `0 mod B`, so it finds only targets `T=0 mod B`. For general
   `T`, choose prefixes `s_A` and `s_B=T-s_A mod B` (e.g. zero-target by
   shifting one leaf list by `-T`, which places `-T` in one subtree prefix).
   Costs, LP exponents, and tuple counting are unchanged; the count should say
   one independent subtree-prefix constraint on solutions (or equivalently two
   compound prefix constraints plus the reduced root).
3. **Line 267 "per-decomposition time is still Theta(B^3)" contradicts row
   m=5 full 3-sum (`Q_eff=B^2`).** With the full table built (`P=B^3`), online
   query is `B^2`; for B relations total is `B^3+B^3=Theta(B^3)=n^(3/5)`,
   amortized `Theta(B^2)` per relation. The intended statement is presumably
   "streaming 2+3 remains `Theta(B^3)` per target; the full table only moves
   that work into `P=B^3`."
4. **Section 3.4 "the j-sum rows have `P>=B^3` and online `Q>=B^2`" is false
   for `j=2,5,6`.** At beta=1/6: `j=2` has `P=B^2,Q=B^4`; `j=5` `P=B^5,Q=B`;
   `j=6` `P=B^6,Q=1`. The inequality `P+B Q_eff>=B^4` holds for every
   `j in {1,...,6}`. Narrow the sentence to `j=3,4` (or state the inequality
   directly). Related minor omission: Section 3.1's "Best query Q=B^3" for
   m=6,k=6 ignores the `P=B^4`, online `Q=B^2` full 4-sum table already listed
   in 3.2; no total saving, so only a completeness nit.
5. **Part C memory reporting (line 541).** The MITM `mem` column prints
   `L*L=64`, not the computed `len(tab)` (`mm` is discarded). Measured
   occupancy in a 4000-trial sample averages ~61.0 (`n=9`) and ~63.6 (`n=12`).
   Label it capacity `L^2` or print measured occupancy.
6. **Scope wording.** "No method gives ... / no method beats B^3 at critical
   `O(B^2)` budget" (lines 20-22) should stay explicitly scoped to the studied
   merging/dissection/full-table algorithms or to the conditional kSUM barriers;
   Section 5 correctly disclaims unconditional lower bounds for arbitrary
   algorithms. Likewise Part B "MITM6 builds all ordered triples (`B^3` table)"
   is work `B^3`; distinct stored keys are `C(B+2,3)` as tabulated.

## Proved vs conditional

- **Proved / exact (within model):** prime-group lift reduction and `O(k)`
  overhead; all LP/merging exponents and memory tradeoffs; full-table balance;
  correctness of toy algorithms (exact witnesses + brute-force reachability);
  measured finite-B op/storage counts.
- **Conditional:** 5SUM/6SUM time barriers, dense-regime optimality of
  Wagner/Dinur k-trees, 3SUM/3SUM-indexing hardness on `C=F+F`, and hence the
  claim that no better generic method exists at critical density. No
  unconditional average-case multi-target `Omega(B^4)` proof is claimed or
  supplied.

## Summary

| Area | Verdict |
|---|---|
| Prime cyclic lift / target enumeration | Verified exact, `O(k)` lifts, `O(log n)` bits |
| Wagner thresholds k=4..8 and elimination k=5..7 | Verified |
| Critical m=5,6 query/memory frontiers | Verified (`B^3` time; `B^2`/`B` memory) |
| Saturated k>m rows and LPs | Verified exponents; fix complementary-prefix wording |
| Shared-table / optimized beta exponents | Verified `6/11` (m6), `5/9` (m5), `3/5` tree optimum |
| Cube-root impossibility within methods / LB status | Verified; lower bounds conditional |
| Toy rerun 0.45 s, 480/480, 240/240, storage counts | Content matches exactly |
| Part C repeat-vs-MITM sentence and op metric | Needs correction; conclusion unchanged |
