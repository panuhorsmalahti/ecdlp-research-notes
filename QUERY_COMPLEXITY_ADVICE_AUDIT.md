# Audit: QUERY_COMPLEXITY_ADVICE_OPTION.md

Audited files: `QUERY_COMPLEXITY_ADVICE_OPTION.md`, `query_complexity_advice_toy.py`,
`query_complexity_advice_output.txt`, relevant parts of `RESEARCH_LOG.md` Sec. 240 and
`SGGM_APPLICABILITY_ANALYSIS.md`, and Appendix B of the SGGM extraction. Read-only;
only this new file was created. Audit date: 16 Dec 2026.

## Verdict

**The central verdict stands.** The SGGM B.1 algebra/tradeoffs, the restricted Model F
decision-tree theorem/proof (with the qualifications below), and the Model S
sample-complexity accounting are correct for the stated models. The document does
**not** claim an `O(n^(1/3))` ECDLP algorithm, an ECDLP break, or a general
coordinate-aware lower bound. The diagnostics reproduce with `TOTAL VIOLATIONS: 0`.

The corrections below are wording/accounting issues and one overstatement in the
Model F table bit-accounting paragraph; none changes the qualitative conclusions or
the model-gap verdict. The main correction is that `S = Ω(N log N)` bits for a
table-alone constant-success fraction is an explicit-list storage cost, not an
information-theoretic consequence of arbitrary advice bits.

## Verified

1. **Model G (SGGM with advice).**
   - B.1 statement `DLAdv <= Õ(S T^2/q + δ T)` and the prime-order specialization
     `|L| = q = N`, `k = δq` match the source extraction (Theorem B.1, Lemma B.4).
     `S` is consistently treated as advice **bit length**, not entries, and the
     identity-only star's `δ = 1/N` (identity label constrained, not zero) is right.
   - Thresholds checked: at `S = O(n^(1/3))` bits, fixed `α > 0` gives
     `S T^(1/3-α)^2/n = O(n^(-2α))`; `T = n^(1/3)/g` gives `O(1/g^2)` up to hidden
     polylogs; `S = T = ceil(n^(1/3))` has `S T^2/n = Θ(1)` and B.1 is genuinely
     **inconclusive** there because of hidden polylogs/constants. The `T = n^α`
     (`α < 1/3`) implication `S = Ω̃(n^(1-2α))` bits is algebraically correct.
   - Bit-vs-entry and distinguished-point scaling: `M` entries cost `M log2 n` bits;
     `P ≈ sqrt(nM)`, `T ≈ sqrt(n/M)`, `S_bits T^2 ≈ n log2 n`; `M = n^(1/3)` entries
     gives `T ≈ n^(1/3)`, `P ≈ n^(2/3)`; `S_bits = n^(1/3)` gives
     `M ≈ n^(1/3)/log n`, `T ≈ n^(1/3) sqrt(log n)` — only a `sqrt(log n)` factor.
     Numeric values at `q = 2^61-1` match the script.
   - Full-table arithmetic `q log2 q` bits and ratio `~1.065e14` over `q^(1/3)` bits
     are correct; a single answer costs `log n` bits only if advice could depend on
     the challenge, which B.1 forbids.
   - Charged preprocessing: from concrete `P` operations and `S ≤ O(P)` (or
     `S ≤ O(P log N)` for bounded transcript output), combining with B.1 gives
     `P T^2 >= Ω(εN/polylog N)`, hence `P+T >= Ω((εN/polylog N)^(1/3)) =
     N^(1/3+o(1))` (minimizer `T=(2N)^(1/3)`, `P=N^(1/3)/2^(2/3)`). The document
     correctly calls this weak and explicitly states **no** uniform `N^(2/3)`
     preprocessing lower bound and no ruling-out of a hypothetical
     `P=T=N^(1/3+o(1))` algorithm. `δT` is correctly distinguished from the
     arbitrary-advice `ST^2/q` term (list-hit construction; `L=δq=Θ(q^(2/3))`
     entries needed for `δT=Θ(1)` at `T=q^(1/3)`).
   - The 160-check proof-line equivalence is exact for the displayed proxy
     inequality; 315-point split grid has 0 violations; 75 Section-1 checks pass.

2. **Model F (bounded-degree zero-test decision trees).**
   - Lemma F0: the `3D` bivariate bound (Bézout against the degree-3 smooth curve,
     provided the polynomial is not a multiple of the curve equation) and the `2D`
     x-only bound (at most `D` x-roots times fibre size ≤2) are correct, as is the
     constant-test observation for multiples of `Y^2-X^3-AX-B`.
   - Theorem F1 proof is correct: the all-nonzero path plus at most one correct input
     at its leaf gives `KT+1`; the refined `1+Σ_{j=0}^{T-1} min(K,2^j)` bound follows
     by charging inputs diverging at depth `d` to the `2^(T-d-1)` leaves below.
     Advice `st` independent of the challenge selects a fixed tree for each `st`;
     averaging over `st` and random coins preserves the same per-tree bound, so
     advice gives no improvement in the pure model. Table-augmented count
     `L+KT+1` is valid. Script's explicit `N=20,K=3,T=4` tree attains
     `1+1+2+3+3=10`, and `N_aff=52` minima (`D=1→10, D=2→6, D=3→6, D=9→5`) match.
   - Scope is accurately stated: only low-degree zero tests on the challenge point's
     coordinates (plus the bounded-multiplier effective-degree remark `D·m²`);
     arbitrary coordinate arithmetic, rational evaluation/returned values on other
     points, circuits, and polynomial-system solving are expressly outside it.

3. **Model S (sample complexity).**
   - Lemma `Pr[a_i ∉ span(S)] <= D/(s+1)` is the standard coloop/rank argument
     (verified in `SAMPLE_COMPLEXITY_VERIFY.md`); the simultaneous kernel statement
     `a_i ∈ span(S) ⇒ ∀c ∈ K_S, c·a_i = 0` is correct for homogeneous relations.
   - Advice-bit counts: `D = n^(1/9)`, `s=2D` gives failure `D/(2D+1) < 1/2`;
     training rows `2D² log2 n = O(n^(2/9) log n) = o(n^(1/3))` bits; kernel vector
     `D log2 n` bits; values at `log2 n = 256` (`2^65.9`, `2^36.4` vs `2^85.3`) match.
   - Limitations are correctly stated: no feature space, no guaranteed nonzero kernel
     relation, no extraction, no adaptivity robustness; adaptive `F_2, N=4, s=1, D=1`
     counterexample fails `12/12` vs nonadaptive bound `1/2`. The "vanishes on a
     constant fraction" wording is an average over random `(S,i)` (not every fixed
     `S`), which the document's parenthetical states.

4. **Diagnostics.**
   - Re-ran the script both from a temp copy and directly: exit code 0 both times,
     `TOTAL VIOLATIONS: 0`; two runs produced identical 193-line outputs modulo the
     elapsed-time line, matching `query_complexity_advice_output.txt` line-for-line
     (0 diffs after dropping the timing line). Script-internal runtime here
     `2.36–2.42 s`, wall `2.57–2.58 s` (recorded `3.124 s`/`3.305 s` is plausible
     machine-load variation; not an error).
   - Confirmed counts: Section-1 `75` exact checks; Section-2 `21` checks plus
     `315` grid points and `160` equivalences (max diff `4.55e-13`); `E/F_41`
     zero-set tests (`1680`, `68920` x-only polys; `1723` linear forms; 2000/600
     seeded bivariate; explicit `F`, `2F` vanish on all 52 affine points); peeling
     tests; table examples; sample exhaustive counts `30699` matrices / `95200`
     comparisons / `445893` `(S,i)` tests; `12/12` adaptive counterexample; q=5
     stars (`120` bijections, `24/8/8/4` valid, family sizes `24/2/1/1`, inconsistent
     star `0`). These are finite diagnostics only and do not establish general
     theorems; the document says so.

5. **References and no-claim check.**
   - Relevant statements in `RESEARCH_LOG.md` Sec. 240 and
     `SGGM_APPLICABILITY_ANALYSIS.md` agree with the option document. The repeated
     disclaimers are present and no `O(n^(1/3))` ECDLP algorithm, break, or general
     coordinate-aware lower bound is claimed.

## Corrections and qualifications

1. **Model F table bit accounting (main correction; affects lines 27, 86, 111, 118,
   232, 274 and script 3.5).**
   - If advice merely encodes `L` distinct answers `x_j` and `Q_j=[x_j]G` is
     publicly computable with free matching, the minimal advice length for an
     arbitrary `L`-subset is `ceil(log2 binom(N-1,L)) ≈ L log2((N-1)/L)`, not
     necessarily `L log2 N`. For `L = Θ(N)` this is `Θ(N)` bits, not `Θ(N log N)`.
   - Therefore: (i) the claim `S >= (1-o(1)) L log2 N` asymptotically for all
     `L = o(N)` is false — it holds for `L = N^{o(1)}`; e.g. `L = N^(1/3)` gives
     `≈ (2/3) L log2 N`; (ii) `L <= S/log2 N` is valid for an explicit fixed-width
     list (each entry charged `log2 N` bits), whereas the combinatorial bound gives
     only `L ≲ S/(log2 N - log2 L)`, a constant factor (~3/2 at
     `L ≈ N^(1/3)/log N`), so the qualitative conclusion
     `L = O(N^(1/3)/log N) = o(N)` for `S = O(N^(1/3))` bits survives; (iii) the
     statement that table-alone success `1/2` "requires `S = Ω(N log N)` bits" is
     only the cost of an uncompressed explicit list; the information-theoretic
     minimum under arbitrary advice encoding is `Ω(N)` bits (while `L = Ω(N)`
     answers are still needed). If literally all answers are listed, the subset is
     unique, so the "free matching + publicly computable points" model is degenerate
     as an unrestricted advice model; it should be defined explicitly as an
     explicit-table storage convention charging `log2 N` bits per entry.
   - The script's `need_bits_half = (q//2)*61` tests the explicit-list arithmetic
     only; the qualitative verdict (an `S = O(N^(1/3))` table covers only
     `O(N^(1/3)/log N)` points, far from constant success) is unaffected.

2. **Model F Riemann–Roch remark (line 125).**
   - Bivariate total-degree-`≤D` polynomials do span the `3D`-dimensional
     `L(3D·O)` and can vanish on any prescribed subset of fewer than `3D` affine
     points.
   - x-only degree-`≤D` polynomials span a `(D+1)`-dimensional subspace of the
     `2D`-dimensional `L(2D·O)` (not "the `(D+1)`-dimensional `L(2D·O)`"); such a
     polynomial can vanish on any prescribed subset of **at most `D`** distinct
     x-values (not only "fewer than `D`"), i.e. up to `2D` points. Minor off-by-one
     wording; the `2D` zero-set bound is unaffected.

3. **Minor wording/quantifier issues.**
   - Line 46: Theorem 3.2's quantifiers are reversed; the source says there exists
     one distribution `D` such that **all** `T`-query algorithms have the bound
     (not "for every algorithm there exists `D`"). The lower-bound consequence is
     the same, but the statement should match the source.
   - Line 63: Lemma B.4's condition is `kT = o(εq/log q)`; with `k=δq` it is
     `δT = o(ε/log q)`, and the source's `δT = o(1/log q)` suppresses `ε` (fine for
     constant advantage, worth stating).
   - Line 68: the `+2` in the explicit compression proxy replaces `1 + O(1)` from
     combining the `-1` rounding loss and the lemma's `O(1)`; it is a diagnostic
     proxy, not an exact theorem constant. The 160-check equivalence is exact for
     that proxy inequality, and the text already labels it diagnostic.
   - Line 84/92: testing `A/B = 0` is a zero-test of numerator `A` and needs a
     denominator-nonzero/domain convention; the formal query is defined as
     `P(x_Q,y_Q)=0`, so the theorem is unaffected.
   - Line 125: "test membership in an arbitrary subset" is loose: the zero test may
     include additional zeros (up to `3D`); only vanishing on the prescribed subset
     and the `3D` cap are proved.
   - Line 204: "no total-time improvement over generic N^(1/3) total is delivered"
     is garbled. Known generic BSGS total is `N^(1/2)`; BL-type `T=N^(1/3)` online
     has total `P+T≈N^(2/3)` (online improvement at the cost of worse total and
     uncharged preprocessing). The intended conclusion (the B.1 lower bound is only
     `N^(1/3+o(1))` total, and known constructions do not reach it) is correct.
   - Line 212: "`S=T=n^(1/3)` beats `sqrt n` online" should be read via the BL
     construction: `S=O(n^(1/3))` bits gives `T=n^(1/3) sqrt(log n) = o(sqrt n)`
     online, not a proved constant-advantage algorithm at the exact B.1 boundary.
   - Line 86 typo "Storing L distinct L log2 N bits" (missing "answers costs ...");
     script output line "multiples of curve eq: 0 (zeros=N_aff=52, ...)" is a
     confusing print for the `D=3` random sample (explicit `F`, `2F` are the tests
     that vanish on all 52 points).

## Bottom line

The analysis and its no-claim verdict stand. Correct the Model F table-bit
statements to distinguish explicit fixed-width table storage (`L log2 N` bits per
entry; naive `Ω(N log N)` for a half-table) from arbitrary advice encoding
(`log2 binom(N-1,L)`, only `Ω(N)` bits for a half-table), and fix the minor
Riemann–Roch/quantifier/wording slips above. The verified core results
(`Õ(S T²/q + δT)` tradeoff and boundary inconclusive; `(KT+1)/(N−1)` and
`(L+KT+1)/(N−1)` Model F bounds with `K≤3D`/`2D`; Model S lemma and bit counts;
finite-diagnostic counts) are unchanged.
