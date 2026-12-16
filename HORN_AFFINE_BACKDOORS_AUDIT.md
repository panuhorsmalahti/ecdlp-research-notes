# Independent audit: HORN_AFFINE_BACKDOORS_OPTION.md (Priority 7)

Audited artifacts: `HORN_AFFINE_BACKDOORS_OPTION.md`,
`horn_affine_backdoors_toy.py`, `horn_affine_backdoors_output.txt`, and
`RESEARCH_LOG.md` Sec.147. Read-only audit; the only new file is this document.
No existing file was modified.

## Bottom line

**The finite negative result survives, but the discovery-based stop at slope
exactly `1/3` is a model-dependent stopping decision, not an unconditional
lower bound, and several documentation claims need correction.**

- Independent brute-force re-derivation of all 22 encodings (own truth-table
  builders and own semantic closure tests, with the six known zero ancillas
  removed for the reversible multiplier) reproduced **all 88 minimum strong-
  backdoor values** exactly. There are 78 `(encoding,language)` cells with
  `r>0`: **zero have slope `r/w < 1/3`**, 16 sit exactly at `1/3` (listed
  below), and the tested multiplication and ripple/serial-addition encodings
  all have `r/w >= 1/2`.
- The packing/additivity theorem
  `minBD_L(product of k disjoint copies) = k rho` is correct (proof valid);
  it makes the tested multiplication/ripple lower bounds exact and linear in
  `k`. Those encodings already fail even free enumeration at `k=1`.
- A clean rerun reproduced the output line-for-line (only elapsed time differs:
  20.14 s internal vs recorded 22.98 s; 396 lines, 38,344 bytes; cache and
  membership counters identical). The script is deterministic.
- The verdict "stopped for all structured mixed arithmetic encodings tested"
  is acceptable **only with the qualifications below**: the lone arithmetic
  equality case (FA-Tseitin RH/B/A at `1/3`) is at zero slack, and its rejection
  by `3^r`/global subset discovery assumes a generic discovery procedure that
  does not exploit the visible block decomposition. No `<1/3` claim, no
  `O(n^(1/3))`, and no ECDLP algorithm is claimed or implied.

## Verified

### Definitions and checking algorithms
- Strong L-backdoor definition is standard; testing only satisfying
  assignments `alpha` is equivalent because inconsistent residuals (empty
  model set) lie in all four languages.
- **Horn**: exact coordinatewise AND closure over unordered pairs; correct.
- **Renamable Horn**: existence of a flip vector `s` with `R xor s` AND-closed.
  The pair filter identity
  `((x xor s) & (y xor s)) xor s = (x&y) | (s & (x xor y))` is correct; the
  search covers all `2^m - 1` nonzero flips by exact filtering, and the
  surviving `s` is explicitly rechecked with `_horn`. Early `t<=2` return is
  correct (any <=2-tuple relation is renamable Horn).
- **2-SAT/bijunctive**: majority closure. Checking distinct triples only is
  correct because repeated arguments are idempotent (`maj(x,y,x)=x`); `t<=2`
  relations are always bijunctive.
- **Affine/XOR**: translated pair-XOR closure is equivalent to ternary XOR
  closure for nonempty relations; empty/singleton accepted; correct.
- Constant-column and free-product-factor reduction preserves membership in
  all four languages and minimum backdoor size (re-derived; also tested on
  random relations with appended free/constant columns). The max-throughput
  `m <= 12` statement is nevertheless wrong (see corrections).
- Semantic-vs-syntactic caveat: the engine tests semantic closure of each
  residual *solution set*, not whether the residual constraint list is
  syntactically Horn/2-CNF/affine. This is a generous valid semantic backdoor
  notion (equivalent to existence of an L-definition), but `2^r poly(S)`
  solving presumes an explicit L-representation/solver; the toy only obtains
  residuals from enumerated small-block truth tables. Treating residuals as
  tractable only strengthens the candidate method, so this does not undermine
  the negative result.

### Independent computations and output numbers
- Own brute force reproduced all 22 encoding tables: e.g. mul2 direct
  `(H,RH,B,A)=(3,3,3,3)`; mul2 negated `(4,3,3,3)`; mul2 Tseitin
  `(2,2,3,3)`; mul2 reversible `(2,2,3,3)`; ripple direct/aux `(5,4,4,4)`;
  full-adder direct `(3,2,2,2)`; Tseitin `(3,1,1,1)`; mux/Fredkin
  `(1,1,1,1)`; Toffoli direct `(2,1,2,1)`, Tseitin `(2,1,1,1)`.
- 22 encoding rows in Section 1; 88 rows each in Sections 2 and 3; 9 product
  rows in Section 5; 68 literal-vs-engine membership comparisons (17 relations
  x 4 languages); 44 literal brute-force minima (11 gadgets x 4); 6 positive
  controls; 15 random controls. All counts match.
- Threshold arithmetic verified: `1/(3 log2 3)=0.2103099`, `log2 3=1.584963`,
  `3^{b/3}=2^{0.528321 b}`, `alpha*log2 3 >= 0.5283 > 1/3` for positive cells.
- Every Section 2 `full_le = sum_{i<=r} C(m_eff,i)`, `cand`/`slices` bounds,
  and every Section 3 exponent row recomputed without mismatch. Minimum
  exhaustive-subset exponent is `1.0817` (mux_direct all four languages **and
  toffoli_direct RH/A**); `1.4495` FA-Tseitin; `1.9501` Tseitin/reversible
  multiplier H/RH. All 78 positive cells have brute exponent `> 1/3`.
- Slopes: 10 cells have `r=0` (language-degenerate gates); 16 cells sit exactly
  at `1/3`: FA-Tseitin RH/B/A, mux all four, Toffoli-direct RH/A,
  Toffoli-Tseitin RH/B/A, Fredkin all four; 62 positive cells exceed `1/3`;
  **0 are below `1/3`**.
- Packing proof is valid: failure in copy `i` gives a non-L slice; extending
  with any solutions of the other copies gives a global satisfying assignment
  whose residual projects to that non-L slice. Closure under projection and
  product holds for H, RH, B, A. Converse is immediate. Output additivity on
  nine products matches; independent recheck reproduced the 7 smaller product
  cases, all positive controls, and all six `n=5`/`n=8` random relations.
- Reversible wire mapping `rev_to_tse` is correct and reproduces the Tseitin
  solution set and minima; six zero ancillas reduce 18 raw to 12 effective
  variables.
- Rerun: `python` copy in temp reproduced all numerical output identically
  (elapsed 20.14 s vs 22.98 s; deterministic drift only).

## Corrections and caveats needed

1. **Discovery stop at `alpha = 1/3` is model-dependent (most substantive).**
   Charging `3^r` or global `C(k m_eff, k rho)` subset enumeration to `k`
   disjoint copies assumes discovery does not use the decomposition. For a
   known disjoint product, one can find each block's local backdoor separately
   in `O(k)` block searches; total cost is then `2^{k rho} + O(k) poly(S)`.
   When `rho/w = 1/3` this is `2^{b/3} + poly(b) = 2^{b/3+o(b)}` — at the
   target boundary, **not** exponentially above it. Thus:
   - the unconditional facts are: no tested structured encoding has positive
     slope `<1/3`; multiplication/ripple encodings (`>=1/2`) fail enumeration
     at `k=1`;
   - mux/Fredkin/Toffoli and FA-Tseitin RH/B/A at `1/3` have zero enumeration
     slack and are stopped by the *chosen generic discovery accounting*
     (`3^1=3>2`, full subset count `5+2=7` etc.), not by a proven lower bound
     on all discovery algorithms.
   Fix the wording in the option verdict/Sec. 2/Sec. 5.2/Sec. 7.2 and in
   `RESEARCH_LOG.md` Sec.147 to say "under generic/global discovery
   accounting"; also "as `k` grows the gaps `2^{k rho}` ... are exponential" is
   false at `alpha=1/3` for enumeration (exact equality) and for per-copy
   discovery (only additive polynomial).
2. **`m <= 12` is false globally.** Instrumentation shows renamable-Horn
   membership is called with reduced `m` up to **16** and up to **256** tuples
   during two-copy product checks (`mul2_direct x2`, `full_adder_tseitin x2`).
   `m <= 12` holds only for the encoding table; correct option line 25 and the
   script docstring (`<=16` overall; `<=12` for single blocks). Correctness is
   unaffected.
3. **Reduction-verification claim is overstated.** The 68 literal-vs-engine
   membership tests and 44 literal min tests involve no nontrivial constant or
   free-column reductions (only the reversible 18->12 constant drop is
   exercised separately); free-factor removal is never cross-checked against
   literal definitions in the script, and the cited "§5" cross-reference is
   wrong (self-tests are Section 8). The reduction is mathematically correct,
   and this audit independently checked it, but the option should not say it is
   verified by those self-tests.
4. **"Every claimed minimum is verified two ways" is inaccurate.** Exhaustive
   increasing-size search covers all minima; the independent literal brute
   force covers only 11 small gadgets (44 minima) and 17 relations for
   membership. This audit's independent all-22 brute force is additional, not
   script self-testing. Reword option Sec. 6.
5. **Random-baseline wording contradicts the table.** For `randrel_n8t16`
   seeds 1–3, `A=3,3,4` (and `H=4,5,4`), not `(3,3,3)` for RH/B/A; random
   permutations k4 do give `(4,3,3,3)`. Say "comparable to the random
   baseline (RH/B=3, A=3–4; permutations 3)" rather than "indistinguishable"
   or "B/A stay at random-baseline 3". Likewise only `randcirc_s5` has
   `RH=B=A=1` simultaneously; `s2` has `(RH,B,A)=(1,2,1)` and `s10` has
   `(1,2,2)`. `randrel_n5t8_s3` having `r=0` in RH and B (A=3) is confirmed.
6. **Scope/terminology imprecisions.** (i) "global relations are enumerated
   only for <=5-input blocks (<=32 tuples)" conflicts with the product
   verification (up to 16 variables, 8 inputs, 256 tuples; reversible block has
   18 raw variables before constant elimination). Distinguish single-block
   diagnostics from two-copy product checks. (ii) "Every mixed arithmetic
   encoding is stopped" includes mux/Fredkin/Toffoli/FA-Tseitin, which are
   simple gates / selector / adder blocks, not all multiplication/serial
   addition; separate the enumeration-fail cases from the `1/3` zero-slack
   gates. (iii) Option line 69 names `1.0817` only for mux; Toffoli-direct
   RH/A ties it. (iv) `C_find ~ sum C(k m_eff,i)` omits the per-candidate
   residual-slice cost (`<=2^k` slices), so it is a conservative lower bound on
   discovery work; the `>1/3` conclusion is unaffected. (v) `h2(p)` returns 0
   at `p>=1`, which would misreport the `rho=m_eff` edge case (not hit by any
   tested block); `assert ... or True` at script line 755 is vacuous. (vi)
   `RESEARCH_LOG.md` Sec.147 should add "tested" to "No mixed arithmetic
   encoding slope<1/3", specify the `r=0` seed is RH/B only, and note the
   product-enumeration scope; the recorded 22.98 s is consistent with the
   audit rerun's 20.14 s.

## Verdict on the negative result

**The negative verdict stands for what was actually proved, with tightened
wording:**

- Unconditionally (finite exhaustive facts for the 22 tested encodings, all
  independently reproduced): no tested encoding with `r>0` has `r/w < 1/3`.
  All tested 2-bit multiplier variants and the 2-bit ripple/serial adders have
  slopes `>=1/2`; by the valid disjoint-product additivity theorem their
  `k`-copy backdoor size is `k rho` and enumeration alone exceeds `2^{b/3}` at
  every `k>=1`.
- The `1/3`-slope simple gates and FA-Tseitin RH/B/A are at the exact
  enumeration boundary (zero slack); stopping them additionally requires the
  generic/global discovery-cost model and is not an unconditional lower bound
  if per-copy local discovery is allowed. This is a research stopping decision,
  not a proof of impossibility for arbitrary discovery/recoding.
- Accordingly the correct summary is: **no tested structured arithmetic
  encoding achieves slope `<1/3`, and all multiplication/serial-addition
  encodings are ruled out under disjoint-copy packing by enumeration alone;
  `1/3`-boundary gates are stopped only under the stated generic discovery
  accounting; the result does not cover arbitrary encodings, shared-variable
  compositions, or real scalar-multiplication circuits, and makes no
  `O(n^(1/3))`/ECDLP claim.**

Audit file: `HORN_AFFINE_BACKDOORS_AUDIT.md`
