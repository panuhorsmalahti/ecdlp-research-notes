# Independent adversarial audit — Priority 8 permutation-sign deliverables

**Audited files:** `PERMUTATION_SIGN_OPTION.md`, `permutation_sign_toy.py`,
`permutation_sign_output.txt`, and `RESEARCH_LOG.md` §141.
**Audit file created:** `PERMUTATION_SIGN_AUDIT.md` (no existing file
was modified).

**Verdict: PASS with minor corrections.** The exact identity, the even-circuit
obstruction theorem, the finite verification counts, and the negative/stopping
conclusion all stand. The corrections below concern one factual slip about which
wire is idle, scope/labeling precision around "V-preserving gates" and the
restricted-sign-to-scalar reduction, and informal wording in the stopping-rule
discussion. None changes a number or the verdict. No `O(n^(1/3))` algorithm or
ECDLP claim is made by the deliverables or by this audit.

---

## 1. Reproduction and independent checks

- Re-ran `python permutation_sign_toy.py` with Python 3.13.14. Output matches
  `permutation_sign_output.txt` line-for-line after stripping the runtime line
  (the stored file is UTF-16LE with BOM, from PowerShell 5.1 `>` redirection; my
  run produced the same encoding). Stored runtime `0.0380 s`; re-run
  `0.0424 s`, consistent with the stated "about 0.04 s" / `0.036–0.045 s`.
  Final line: `ALL SECTIONS: total assertion/result mismatches = 0`.
- Independently reimplemented (separate temporary scripts, not in the repo):
  the Section 5 gate enumeration and signs, restricted-sign formulas, GF(2)
  ranks, Section 6 factorization, Section 4 circuit signs for every `k`, and the
  Section 1 sampled counts. All matched the reported values with 0 mismatches.

### Verified identity and counts

- `Pi_{Q,h}(s,t) = (s, t xor ([s]G=Q) h(s))`: since `s -> [s]G` is a bijection
  from `{0,...,n-1}` onto `<G>`, `[s]G=Q` holds only at `s=k`; hence `Pi` is the
  identity if `h(k)=0` and exactly the transposition `((k,0),(k,1))` if
  `h(k)=1`, with sign `(-1)^{h(k)}`. The proof is correct and needs only that
  `G` have order `n` and `Q=[k]G`, not primality or elliptic specifics.
- Section 1 counts: sampled `9+20+35+55+65 = 184` checks; exhaustive
  `24+160+896 = 1080` `(h,k)` pairs for `n=3,5,7`; EC toy `E/F_5:
  y^2=x^3+2x+1` has 7 points (6 affine plus infinity; checked by hand and by
  script), `G=(0,1)` has 7 distinct multiples, 14 checks. For the identity
  extension outside `D`, valid sign = `(-1)^{h(k)}`, complement sign `+1`,
  full sign = valid sign. All confirmed.

### Verified theorem, hypotheses, and edge cases

- **Support/idle-wire replication:** a gate `g = g_S x id_{S^c}` with
  `|S|=w<m` is `2^{m-w}` block-diagonal copies of `g_S`, so
  `sgn(g)=sgn(g_S)^{2^{m-w}}=+1`; `w=m` allows either parity. The proof is
  correct. "Support" means the set of wires read/changed; every gate must leave
  at least one of the `m` register wires idle (not merely fail to touch some
  wire collectively across the circuit).
- **Theorem 3/4:** sign multiplicativity gives `ε(F)=Σ ε(g_i)=0` for any
  circuit whose every gate has an idle wire. Correct for all `m≥1`.
- **`m=3` vs `m≥4`:** every NOT/CNOT/3-bit-Toffoli circuit is even on `m≥4`;
  on `m=3` a 3-bit Toffoli is a single transposition (odd). Embedded in `m=4`
  it is 2 disjoint transpositions (moves 4, even); in `m=5`, 4 transpositions
  (moves 8, even). Verified by toy and independent check. The `m=3` exception
  is genuinely a full-support-gate exception, not an idle-wire exception.
- **Full-support generalized Toffoli:** with `m-1` controls on a fixed
  assignment and one target it is a single transposition (odd) touching all
  `m` wires; it is unbounded fan-in and global. The document correctly states
  that touching all wires is necessary but not sufficient for oddness (e.g.
  CNOT = two disjoint transpositions on `m=2`; product of two disjoint
  transpositions can have full support and be even). No false claim is made
  that all full-support gates or circuits collectively touching all wires are
  odd.
- **Sign migration:** if `F` preserves `V`, `ε(F)=ε(F|_V)+ε(F|_{X\V})`.
  Section 2/4 verified: `g x id_a` has full even, `V` odd, complement odd; the
  controlled version has full odd, `V` odd, complement even and touches all
  bits. The Section 4 compute–Toffoli–uncompute circuit for `h≡1` has every
  gate support `≤b+1=m-1`, full sign even, `V` sign odd, complement sign odd,
  both ancilla-slice signs odd (`ε_0=ε_1` follows also from full even plus
  slice invariance), `F|_V = Pi` with 0 mismatches, exactly 3 `V`-preserving
  gates per `(n,k)` each of restricted sign `+1`, and the other 4–12 gates
  (the X gates) leak out of `V`. Local restricted signs therefore do not
  multiply to the composite odd sign. Verified for all `k` in `n=3,5,7`.
- **Section 5 numbers (independently recomputed):** total gates `108/405`;
  full-sign-odd `32/80/80`; lemma mismatches `0`; `V`-preserving
  `60/243/255`; odd full and preserving `22/60/60`; odd restricted
  `20/56/64`; odd full and odd restricted `7/15/25`; odd restricted with even
  full `13/41/39`. All match the document table exactly.
- **Restricted-sign formula:** the `O(b)` digit-DP formula for target `t`
  (parity of valid scalar matches), target scalar bit `j` (parity of
  transposition endpoints `s<n-2^j` matching the other bits, times active
  `t`-slices `1` if `t`-controlled else `2`), and target ancilla / `a=1`
  control (identity on `V`) is correct and matched exhaustive restricted-sign
  enumeration on all `60/243/255` preserving gates, 0 mismatches. The
  `t`-control case is correct regardless of whether it requires `t=0` or
  `t=1`, because exactly one `t`-slice is active.
- **GF(2) span:** partial scalar-pattern cylinders (missing at least one of
  the `b` scalar bits) have counts `5/19/19` and ranks `3/5/7 = n`, with every
  singleton `e_k` in the span. General argument verified: for `b≥2` these
  cylinders span the even-weight subspace of `F_2^{2^b}` (orthogonal
  conditions on codimension-2 faces force a function constant), and when
  `n<2^b` the projection onto `n` coordinates is surjective because an omitted
  code absorbs the parity bit. This is a statement about the span of functions
  on `[0,n)`, not about arbitrary gate signs.
- **Section 6 factorizations:** for every `k` in `n=3,5,7`, the Hamming-path
  edge cylinders XOR to `e_k` on valid scalars (telescoping to `e_k+e_z`,
  `z=2^b-1` invalid), produce at most `2/3/3 ≤ b` gates, each support
  `b=m-2` (full even), each `V`-preserving with cheap restricted sign, composite
  matching `Pi` on `V` with 0 mismatches, odd sign product, and odd-count scalar
  set exactly `{k}`. All independently confirmed. Since the pattern list
  determines the odd-count valid scalar `k`, public construction of this list
  from `(E,G,Q,h)` would recover `k`/solve the inverse problem.
- **§141 of `RESEARCH_LOG.md`:** the summary matches these verified findings
  (counts, theorem scope, sign migration, cheap restricted signs, `k`-encoding
  factor list, stopping rule, finite-toy caveat). Nothing there needs factual
  correction.

---

## 2. Corrections and clarifications needed (non-fatal)

1. **Factual slip — wrong idle wire (§3.2, lines 248–250).** The text says the
   `(b+1)`-bit Toffoli "controlled on all scalar bits embedded in `m=b+2` with
   the ancilla idle". In the actual layout (bits `0..b-1` scalar, `b=t`,
   `b+1=a`), that Toffoli has all scalar bits as controls and the ancilla `a`
   as its **target**; the idle wire is the target bit `t` (bit `b`). The
   Section 4 code and output confirm this (`target=a`, `max_support=b+1=m-1`).
   The evenness conclusion (support `m-1<m`) is unaffected. The separate
   Section 6 statement that support `b=m-2` gates have one scalar bit + the
   ancilla idle is correct.
2. **Scope of "all V-preserving gates" and "efficiently computable restricted
   sign" (§1 item 4, lines 54–59; §4.3, lines 362–380).** The verified claim is
   only for the enumerated **Toffoli-type gates** (one target, each other wire
   absent/`0`/`1`; `108/405` total) on the specific slice
   `V={s<n, t∈{0,1}, a=0}`. It is not a claim about arbitrary reversible gates
   or arbitrary permutations preserving `V`. "60 of 108 ... 255 of 405" should
   always be read as "of the Toffoli-type enumeration". Also `O(b)` is in
   digit-count/word-operation terms (a `b`-iteration DP on `b`-bit counters);
   in strict bit complexity it is `O(b^2)` bit operations. Cheap polynomial
   cost is enough for the argument, but "O(b)" should carry the unit-cost
   convention.
3. **Which circuit gives the bits of `k` (§1 item 4, §5.1/§5.2(B) lines
   514–519, §5.3, §5.4, §6.1).** The Section 4 toy circuit implements only
   `h≡1`; its restricted sign is identically odd for every `k` and reveals no
   bit of `k`. The reduction "restricted sign gives the bits of `k`" applies to
   the **`h_j`-parameterized circuits** implementing `Pi_{Q,h_j}` (e.g.,
   computing `([s]G=Q) ∧ bit_j(s)` into an ancilla, copying to `t`,
   uncomputing), which are not explicitly built or toy-tested; only the
   identity for `h=bit0/bit1` is checked in Section 1. The text is defensible
   if read as `F_b = F_b(h)`, but §5.2(B) should say "the public
   compute–uncompute circuit for `Pi_{Q,h_j}`" explicitly. Likewise "its
   valid-domain sign equals its complement sign (odd)" in §1 item 4 holds for
   the `h≡1` circuits; for `h_j` with `h_j(k)=0` both signs are even (still
   equal).
4. **Theorem vs. "hidden global controlled operation" (§1 item 3, §3.3,
   Corollary 5, §5.2 condition 3).** What is proved is: an odd full-cube
   permutation requires at least one odd (hence full-support) factor; the
   theorem does **not** prove that every full-support odd gate is a "global
   controlled operation", nor that no compact full-support factorization or
   clever restricted-sign algorithm exists. The natural `k`-selecting /
   predicate-controlled gates are indeed global controlled operations, and the
   document's §5.2 and §6 caveats acknowledge the remaining open question. But
   the summary/corollary wording should be read as heuristic classification of
   natural constructions, not a complexity lower bound. Also clause 3 of the
   open question ("none ... equivalently, the methods do not enumerate `V_b` or
   solve the discrete logarithm") is informal; "equivalently" is not a formal
   equivalence. Summary item 3 should add "provided `F` preserves `V`" when
   writing `ε(F)=ε(F|_V)ε(F|_{X\V})=+1` (the body does state this hypothesis).
5. **Cost-accounting nits (§5.3).** The `+O(1)` term is really `O(b^3)` field
   operations (`O(b)` group operations for the final check); Priority 8 wrote
   `\widetilde O(1)`. This is acknowledged in the next bullet but should be
   written consistently. `C_domain=Ω(n)` means `Ω(n)` circuit evaluations
   (each `poly(b)` bit operations), so `T=Θ(bn)=n^{1+o(1)}` up to `poly(b)`
   factors. "Restricted-sign correction equivalent to the original inverse
   problem" is best stated as "as hard as extracting the relevant predicates /
   `k` for this circuit family", not a proved equivalence for arbitrary
   succinct circuits; the stopping rule is a research decision rule, not a
   lower-bound theorem.
6. **Boundary case `n=2` and invalid-code precondition.** The claims
   "partial cylinders span all functions when `n<2^b`" and Section 6's
   `z=2^b-1` invalid code require `n<2^b`. This holds for every odd prime `n≥3`
   with `b=ceil(log2 n)` (the toys use `n=3,5,7,11,13`). For `n=2`,
   `b=ceil(log2 2)=1` gives `n=2^b`, no invalid code, pattern rank `1<2`, and
   the `assert z>=n` in Section 6 would fail. If `n=2` is in scope, either
   exclude it explicitly, choose `b=2`, or use the single full-pattern gate
   (which still works with `b=1`). Also, the Section 4 Toffolis act as identity
   on `V` only because the all-ones scalar code `2^b-1` is invalid — true for
   the tested odd primes `n<2^b`, but worth stating as a precondition.
7. **Minor artifact/reporting notes.** `permutation_sign_output.txt` is
   UTF-16LE (BOM) rather than UTF-8; content is fine but Unix tooling may treat
   it as binary. In the output's Section 5 diagnostic row "V-preserving odd
   gates by #distinct scalars whose t flips", scalar-target gates are included
   and the count is actually the number of moved `(t=0,a=0)` states, not
   literal `t` flips; the markdown claims do not depend on this row. No toy
   tests `m=3` inside the clean-ancilla `m=b+2` layout or `n=2`, both outside
   the stated finite-toy scope.

---

## 3. Stopping rule and final assessment

The stopping rule is **supported for the natural public constructions**:

- The only odd full-cube factors are full-support gates; the natural
  `k`-selecting/full-pattern Toffoli and the predicate-controlled gate are
  global controlled operations (trigger 1).
- Computing the valid-domain sign of the public compute–uncompute circuit by
  cycle decomposition requires `Θ(|V|)=Θ(n)` evaluations (trigger 2).
- For the even full-cube circuit, `ε(F|_V)=ε(F|_{X\V})`; the complement /
  ancilla-slice correction carries the same unknown predicate bit, and for the
  `h_j` circuit family an `o(n)` sign method would extract the bits of `k`
  (trigger 3, in the as-hard-as/conditional sense above).
- The compact cheap-sign `V`-preserving factorization exists only with
  `k`-oracle data; its pattern list determines `k`, so public construction is
  the inverse problem.

The rigorous obstruction and the negative verdict ("no exponent-changing
mechanism found; stop") stand. The open question in §5.2 is honestly left
open; no universal lower bound on restricted-sign algorithms, no
`O(n^(1/3))` method, and no ECDLP claim is established or made.
