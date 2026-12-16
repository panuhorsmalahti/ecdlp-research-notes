# Non-Mechanism Audit 1: SGGM Applicability and Coordinate-Aware Lower-Bound Survey

**Date:** 16 December 2026  
**Scope:** independent adversarial audit of `COORDINATE_AWARE_LOWER_BOUNDS_SURVEY.md`, `SGGM_APPLICABILITY_ANALYSIS.md`, `sggm_applicability_toy.py`, `sggm_applicability_output.txt`, and `RESEARCH_LOG.md` Sec. 224-225 against the supplied SGGM extraction `temp/opencode/SGGM.txt` (and targeted live source checks where noted).  
**Deliverable:** this file only; no existing workspace file was modified.

## Verdict

The main conclusions stand:

- SGGM's formal body (supplied 36-page extraction) gives integer-lift/smooth-integer and smooth-polynomial applications (`Z_p^*`, `F_{2^n}^*`), not a formal ordinary prime-field elliptic-curve coordinate model. The abstract's "elliptic-curve points" sentence is not backed by an EC `(L, ⋆)`, `δ` calculation, or theorem in the available body; Sec. 5.3 explicitly lists special-case ECDLP among algorithms "we have not yet attempted to model."
- SGGM does not model genuine `F_p` coordinate arithmetic (`+`, `×`, inversion, comparisons, rational maps on `(x_P, y_P)` registers). Its free structure is one partial binary `⋆` on group-element labels; dense coordinate structure makes `δ` large/vacuous, and sparse point-addition stars only grant free group additions on the star domain.
- The toy script reruns deterministically with exit code 0; its exact counts, threshold tables, F_47* formula, E/F_41 table, associativity-failure witness, and Z_5 labeling counts are verified. Output matches the delivered file except the printed elapsed time (0.081 s delivered vs 0.082 s rerun).
- No correction found changes the no-ECDLP-claim conclusion or the toy numerical results. Corrections are required for one Maurer constant, one overstatement about admissible labelings, one source-bound attribution (`B/p` vs `B/(p−1)`), several wording/cross-reference points, and a blanket RESEARCH_LOG phrasing that should be qualified for sparse coordinate-box stars.

## 1. SGGM definitions, theorems, bounds, and source caveats

Verified against `SGGM.txt`:

- **Defs. 2.1-2.4, 3.1** are stated correctly. Def. 2.2 monoid/UF conditions and the source's associativity typo are replicated accurately. Def. 3.1 edge cases are right: identity-only star constrains only `e` via (a), giving `δ=1/n` (not `0`); a product equal to an operand does not trigger (b); non-commutative one-sided tests are diagnostic only.
- **Theorem 3.2** exact: `DLAdv ≤ δn(3T+2)/q + (3T+1)^2/q + 1/n`, `q` the largest prime divisor of `n`; prime-order specialization `δ(3T+2)+((3T+1)^2+1)/N` is exact. The script's explicit `T ≥ min{ε/(10δ), sqrt(εN/34)}` and tighter split bound are algebraically correct for `T ≥ 1`.
- **Prime vs composite:** the analysis correctly notes the theorem is stated for general `n`; the linear branch weakens by `n/q`, giving `Ω(min{√q, q/(nδ)})`. Example `n=46,q=23,δ=1/5,T=2` gives `1231/230`, verified independently.
- **Theorem B.1:** exact statement, `Õ(ST^2/q + δT)`, prime order, advice length `S`, `|L| ≥ q`; the analysis correctly flags the source proof's `k=δq` substitution when `|L|>q` (true parameter should be `k/q`; moot for `|L|=q=N`) and the compression regime `kT=o(εq/log q)` / `δT=o(1/log q)` for constant `ε`.
- **Tightness:** B.5 is the tightness theorem; B.4 is the compression lemma (minor typo in analysis line 74).
- **`δ` threshold at `T≈N^{1/3}`:** exact `δ_max=[ε−((3T+1)^2+1)/N]/(3T+2)`, `m_max=δ_max N ~ (ε/3)N^{2/3}`; numerical table values verified.
- **Source caveat re elliptic-curve points:** verified by grep of the whole extraction: "elliptic" appears only in the abstract claim (line 17), background generic-EC references, and Sec. 5.3's "not yet attempted to model" list (lines 862-868, ref. [69] is Smart's anomalous-curve attack). Survey's caveat is accurate.
- **Small-x box bounds:** `δ_cl ≤ (1+|S_B|)/N` with `|S_B|≤min(2B,N−1)`, hence `T=Ω(min{√N, N/(1+2B)})`; `δ_in` union bound `{O}∪S_B∪(S_B+S_B)` is valid. At `B=cN^{2/3}`, linear term `≈6c`; vacuity above `c≈ε/6` is correct. Minor clarification: write `δ_cl ≤ min(1,(1+2B)/N)`, since `(1+2B)/N>1` at `B=p`.
- **Monoid/associativity failures:** verified at `B=10` on `E/F_41`; left chain `((7,1)⋆(7,1))⋆(7,40)` is defined and equals `(7,1)` while `(7,1)⋆(7,40)` is undefined (`P+(−P)=O`). Associativity fails for exactly 5 of the 11 tested `B` values (10,14,20,30,41). Full prime-order addition has no primes under strict Def. 2.2; the proof of Thm. 3.2 indeed uses only agreement/existence and constrained count, not UF/associativity.
- **No-nontrivial-bound claim:** correct for genuine `F_p` coordinate-arithmetic algorithms and dense coordinate access, including auxiliary-label encodings with dense constraints (`δ=Θ(1)`, vacuous). **Qualification needed:** SGGM does give a nontrivial restricted bound for an algorithm whose only non-generic feature is a sparse closed x-box star with `B=o(N^{2/3})` (yielding super-`N^{1/3}` lower bound). Thus the unqualified RESEARCH_LOG statement "SGGM gives no nontrivial lower bound against coordinate-aware prime-field ECDLP algorithms" is too broad; it should say "against algorithms using genuine/dense `F_p` coordinate arithmetic" (or note the restricted sparse-star exception, which the analysis itself states).

## 2. Toy script and output verification

- **Rerun:** `python sggm_applicability_toy.py` exit 0, Python 3.13.14, internal elapsed 0.082 s, wall clock 0.2096 s; only difference from saved output is elapsed `0.081` vs `0.082`. Deterministic (no randomness, stdlib only).
- **Theorem algebra section:** independent recomputation confirms `T_crit`, explicit lower bounds, split bounds, `δ` threshold table (including `N=2^61−1: m=2.9089e11≈N^{2/3}/6`), composite example, and B.1 proxy checks.
- **Def. 3.1 tests:** optimized decomposition matches literal ordered-pair definition on all printed synthetic stars; edge-case counts (`empty 0/5`, `identity-only 1/5`, `1⋆2=3 4/5`, `1⋆2=1 3/5`, asymmetric `2/5`) verified.
- **Additive small-sum stars:** exhaustive formula `|C|=1` for `B≤2`, `|C|=B` for `3≤B≤N` verified independently for tested primes/N; monoid+UF checks on `N=31` correct (primes are `1` and labels `≥B`).
- **Model 1 (F_47*):** exact formula `|C|=1+max(0,⌊B/2⌋−1)+#{composite k∈(B/2,B]}` is correct for `B≤p−1`; all selected values independently reproduced (`B=10→9/46`, `B=23→19/46`, `B=46→41/46`). Script adds the identity row omitted by the source's literal `i·j≤B` definition for `j>B`; this does not change `|C|`, and monoid/UF hold after adding it. **Attribution error:** the paper's proof text states `δ=B/p` (line 729), not `B/(p−1)`. `B/(p−1)` is a valid normalized upper bound from `|C|≤B`; output line 137 and analysis line 273 call `B/(p−1)` "the paper's upper bound," while analysis line 212 correctly quotes `B/p`. Fix wording.
- **Tiny curve E/F_41:** `#E(F_41)=53` (curve `y²=x³+x+20`), basepoint `(0,15)` order 53, closure verified; closed-box and input-box tables and `T_crit` values independently reproduced; `|S_B|≤2B` is in fact trivial for all `B` (at most two `y` per `x`), not just tested `B`.
- **Brute force Z_5:** counts 8, 0, 4 verified by hand/reasoning; controls behave as stated.
- **Wording/mathematical error:** analysis line 184 says "Both stars agree with elliptic addition by construction, so every labeling `σ` is an admissible agreement labeling at the defined pairs." False: only group isomorphisms `σ(i)=[i]G` (for a generator `G`, with `σ(0)=O`) satisfy `O_σ` agreement with point addition. Existence of one admissible `σ_0` is all Theorem 3.2 needs; replace "every labeling" with "there exists an admissible labeling `σ_0(i)=[i]G`."

## 3. Survey reference and claim checks

**Verified live / against primary text:**
- **Groth–Shoup EC-GGM (2021/1330):** ePrint abstract and author PDF quotes verified exactly ("even though we do not at all use the group law of an elliptic curve"; "we shall not be making any use of the usual group law for E, but simply treat E as a set"; cofactor-1/"secp" scope; random identity/inverse-preserving encoding `π`). Survey summary and no-coordinate-arithmetic claim are accurate.
- **2025/1930 (Wang et al.):** ePrint abstract matches survey's four bullets: sparse GGM separation for CDH-secure AE-compatible groups; EC-GGM strictly stronger than sparse GGM under indifferentiability; dense-group separation; sparse GBM extension. Metadata authors/venue match.
- **MPZ 2020/996:** title/authors/abstract match; hierarchy/game-reduction summary accurate.
- **AHPP 2023/808:** title/authors/abstract match; geometric-search reductions via Yun, bit-fixing/preprocessing extension, and listed problems accurate. Minor: "decisional oracles" is not explicit in the abstract but not contradicted.
- **Zhandry 2022/226:** abstract matches the labeling clarification exactly.
- **NSS 2003/191:** abstract matches the projective-coordinate leakage summary nearly verbatim.
- **Yokoyama et al. 2020:** Crossref verifies authors/title/journal/volume/pages/DOI; solver-specific, statistical-assumption characterization is consistent with the cited abstract, though the full PDF was not re-extracted here.
- **Shoup 1997:** survey claims align with SGGM's restatement (`Ω(√q)`, `O(m²/q)`); original revised PDF not re-extracted here.
- **SGGM metadata/provenance:** supplied extraction matches all quoted SGGM text; author-PDF SHA-256 claim, ePrint 403 claim, slides, and LNCS pages/DOI were not independently reverified in this audit.

**Corrections / flags:**
1. **Maurer 2005 Theorem 1 constant (survey line 55):** Maurer's PDF Theorem 1 states success probability upper-bounded by `(1/4) k²/|S|` (and `km/|S|` with memory `m`), not `4k²/|S|`. This is a factor-of-16 misquote (confirmed from page 5 extraction and Corollary 1's `(1/4)k²2^{-ℓ}`). Theorem 2 `(1/2)k²/q` and Theorem 3 `Ω(q^{1/3})` are consistent.
2. **Survey line 145 gloss:** "when `γ` is large (so `δ=1/k` is not small)" is imprecise/wrong: `δ` is the constrained-label fraction, not generally `1/k`; in the concrete models `δ` is roughly smoothness density (`≈B/p` or `L(p)^{-1/2}`). Reword to: lower bound is weak when the star's constrained density `δ` is not small.
3. **Survey executive point 5 (line 28):** "SGGM's star unless `δ=1`" is confusing; SGGM never models field arithmetic, and at `δ=1` its bound is vacuous, not applicable. Reword to "SGGM's small-`δ` star model" or "SGGM (vacuous at dense `δ`)".
4. **SGGM Corollary 5.5 display vs density:** survey correctly notes the source's displayed `T ≥ exp(\tilde Ω(√log n))` is inconsistent with its own `B=√n` density term, which forces `T ≥ 2^{Θ(√n log n)}`; Cor 5.6's `2^{\tilde O(√n)}` matches the density. Treat the source displayed text as a likely source typo, as the survey effectively does.
5. **Survey Theorem B.1 tightness (line 136):** source Theorem B.5 quantifies "for every distribution `D`"; add that quantifier for exactness. "Theorems B.5/B.4" wording should be "Theorem B.5 (using Lemma B.4)."

## 4. Exact correction list

- `COORDINATE_AWARE_LOWER_BOUNDS_SURVEY.md`: line 55 replace `4k^2/|S|` with `k^2/(4|S|)`. Line 145 fix `δ=1/k` gloss. Line 28 fix "SGGM's star unless δ=1" wording. Line 136 add "for every D" / "Theorem B.5 (with Lemma B.4)".
- `SGGM_APPLICABILITY_ANALYSIS.md`: line 38 "Sec. 1.6" → "Sec. 1.5 item 3". Line 74 "Theorems B.5/B.4" → "Theorem B.5 (with Lemma B.4)". Line 184 replace "every labeling `σ` is admissible" with "there exists an admissible labeling `σ_0(i)=[i]G`". Line 187/191 clarify `δ_cl≤min(1,(1+2B)/N)`. Lines 212/273 and `sggm_applicability_toy.py` lines 675-676 / output line 137: distinguish source's printed `B/p` from normalized `B/(p−1)`; don't call `B/(p−1)` the paper's bound. Line 72 note `δT=o(ε/log q)` if keeping ε explicit; line 143 note hidden polylog affects both terms of B.1.
- `RESEARCH_LOG.md` line 5921: qualify "no nontrivial lower bound against coordinate-aware prime-field ECDLP algorithms" as applying to genuine/dense `F_p` coordinate arithmetic; note sparse x-box stars give only restricted SGGM bounds (as analysis already states).
- No numerical or script-code bug found; corrections above are wording/attribution/proof-hypothesis clarifications.

## 5. Bottom line

The survey and SGGM analysis are substantively sound on the central scientific claim: no result in SGGM (or the other surveyed models) proves a lower bound against ordinary prime-field coordinate-aware ECDLP algorithms using genuine `F_p` coordinate arithmetic; SGGM's supplied body has no formal EC-coordinate instantiation, and the toy computations are diagnostics only. The required corrections are bounded and do not overturn that conclusion.
