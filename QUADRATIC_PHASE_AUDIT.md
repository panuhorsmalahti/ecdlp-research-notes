# Independent adversarial audit — Priority 9 quadratic-phase option

**Audited files:** `QUADRATIC_PHASE_OPTION.md`, `quadratic_phase_toy.py`,
`quadratic_phase_output.txt`, and `RESEARCH_LOG.md` Sec. 142
**Audit method:** source inspection, re-execution of an unmodified temp copy,
targeted independent probes in temp files.
**Verdict:** **Negative/stopped verdict stands** for the tested standard
arithmetic multiplier encodings. The exact indicator/Gauss-sum/hitting-set
machinery is sound, the explicit anti-diagonal packing bound \(r\ge w\) is
correct in its stated coordinate-basis/independent-multiplier scope, and the
stopping rule is properly triggered there. Several expository/mathematical
qualifications below should be corrected; none changes the stopping verdict.
No \(O(n^{1/3})\) or DLP claim is made or supported.

## 1. Reproduction and numbers

A temp copy of `quadratic_phase_toy.py` ran under Python 3.13.14 with exit 0:
internal reported `total runtime: 2.881 s`, external wall 3.102 s (original
output records 2.499 s; same order, timing noise only). Normalizing the
`total runtime` line, the rerun output is character-for-character identical to
`quadratic_phase_output.txt` (which is UTF-16LE with BOM, not UTF-8/ASCII;
content is valid).

Verified against the output and documents:

- Engine checks: quadratic GF(2) Gauss sums vs brute force **210/210** exact;
  hypergraph min vertex cover vs brute force **80/80** exact.
- Affine positive control: vars 8, constraints 4, phase \(N=12\), cubic 0,
  \(r=0\); unspecialised signed sum 16; target count 1 = exhaustive 1.
- Standard truncated multiplier `std_majority` \(w=2,3,4\): cubic terms
  \(4,11,22\), \(N=14,32,58\), exact \(r=3,6,10\), greedy packing \(2,5,8\);
  ratios \(r/w=1.5,2.0,2.5\) at these three sizes.
- Alternative encodings at \(w=2,3,4\): all table rows in Sec. 3.2 and 3.3
  match output, including `andgate_carry` \(r=3,7,13\),
  `redundant3` \(r=4,9,14\), `duplicate` \(r=3,6,10\); no tested encoding
  lowers \(r\) below standard at \(w\le4\).
- **27/27** multiplier restriction checks (9 instances: 4 encodings at \(w=2\),
  4 at \(w=3\), `std_majority` at \(w=4\); times 3 restrictions:
  `out_bit0=1`, `full_output=0`, `full_output=1`) match exhaustive counts.
- Wire elimination: \(w=2,3,4\) target-0 counts \(8,20,48\) match exhaustive;
  \(r\) stays \(3,6,10\), while \(N\) falls \(14\to12,32\to24,58\to40\)
  (cubic monomial counts are \(4,13,32\), i.e. cubic terms increase at
  \(w=3,4\) even though \(N\) and \(r\) do not worsen).
- Linear substitutions: output matches Sec. 3.5 exactly for all 12 rows
  (\(3\ w\)-values \(\times\) 4 substitutions). Only \(w=2\) evaluates the
  substituted signed sums; all four equal 16, checked against \(2^{2w}\), not
  against an independently enumerated substituted truth table. Substitutions
  tested are exactly: triangular \(a\)-mix, triangular \(b\)-mix, both mixes,
  and one disjoint-pair multiplier shear; no search over general affine or
  nonlinear changes.
- Elliptic toys: E/F3 (\(y^2=x^3+2x+1\), order 7, \(G=(0,1)\)): vars 8,
  constraints 5, AND gates 2, \(N=13\), cubic 2, \(r=2\), pack 2; exhaustive
  index counts show index 0 has 2 preimages (\(k=0,7\)), indices 1–6 have 1;
  full-target and 2-bit prefix checks for \(k=1,\dots,6\) all pass; all 8 full
  scalar prefixes for \(k=4\) give 1 only at binary `100`. E/F7
  (\(y^2=x^3+x+6\), order 11, \(G=(1,1)\)): vars 23, constraints 19, AND
  gates 8, \(N=42\), cubic 8, \(r=3\), pack 2; five output indices have 2
  preimages (indices 0–4 from \(k\ge11\)), \(k=5,\dots,10\) unique; checks pass;
  all 16 full scalar prefixes for \(k=8\) give 1 only at `1000`.

## 2. Verified mathematical items

- **Signed-witness identity.** For each fixed input \(s\), the gate relations
  are triangular with a unique output wire (XOR/NOT/AND/majority, including
  `MAJ2`), so there is a unique witness \(z(s)\). The identity
  \(\mathbf 1_{\{C=0\}}=2^{-m}\sum_\lambda(-1)^{\lambda\cdot C}\) and the
  normalisation \(2^{-m}\) are correct; `drops` of identically-zero
  constraints preserve the identity. Independent probe: for all four
  encodings at \(w=2,3,4\), every constraint has degree \(\le2\), every
  circuit evaluation satisfies every constraint, and outputs equal
  \((ab)\bmod 2^w\); exhaustive enumeration of all wire assignments at \(w=2\)
  confirms exactly one witness per input for all four encodings. The elliptic
  ANF synthesis is a correct Möbius/ANF transform with deterministic gates.
- **Quadratic GF(2) Gauss sums.** The polar matrix \(A\), kernel \(K\),
  vanishing test \(Q(v)=0\) on a kernel basis, symplectic complement, and
  formula \((-1)^{c+\sum_\ell Q(e_\ell)Q(f_\ell)}2^{k+\rho/2}\) are correct.
  Independent probe: all quadratic ANF forms for \(n=1,2,3,4\) (4, 16, 128,
  2048 forms) match brute force. Exact `Fraction` accumulation is correct.
- **Cubic elimination / hypergraph cover.** In a fixed ANF coordinate basis,
  setting variables in \(S\) removes all degree-3 monomials iff \(S\) hits
  every cubic support; distinct unhit cubic monomials cannot cancel. Thus
  \(r=\tau(H)\) is exact in that basis. The solver's component splitting,
  packing lower bound, and branch-and-bound preserve exactness; independent
  probe matched brute force on another 200 random 3-uniform hypergraphs
  (3–8 vertices, 1–8 edges).
- **Counting semantics vs inversion.** The toy explicitly distinguishes
  aggregate full-target counts, output-bit aggregate counts, and
  scalar-coordinate-restricted counts; scalar-prefix constraints are actually
  added to the phase and checked against exhaustive counts. **There is no
  hidden assumption that counting for a fixed output yields \(k\).** The
  elliptic prefix checks genuinely verify a 0/1 inverse predicate on the
  tested unique targets.
- **Anti-diagonal packing \(r\ge w\).** The proof is valid: for each
  \(i=0,\dots,w-1\), \(p_{i,w-1-i}=a_i\wedge b_{w-1-i}\) is present since
  \(i+(w-1-i)=w-1<w\); each AND constraint has its own fresh multiplier
  \(\lambda_p\), and the pairs \(\{a_i,b_{w-1-i}\}\) are disjoint across
  \(i\). Hence the \(w\) hyperedges are pairwise vertex-disjoint and any cover
  has size at least \(w\). The script constructs, asserts membership in the
  phase hypergraph, and asserts disjointness for \(w=2,3,4\). The stated scope
  (original coordinate basis, no linear substitutions/wire elimination,
  independent multipliers) is the right scope for the proof.

## 3. Corrections and qualifications needed

1. **“Full-target count is 1 for every reachable target” is too broad for the
   bit-domain elliptic map.** The map \(k\mapsto[k]G\) is injective on
   canonical scalars \(\mathbb Z/n\mathbb Z\), but `scalar_forward(k)` in the
   script is \(k\bmod n\) on the \(b\)-bit input cube of size \(2^b>n\), which
   is **not injective**: the toy itself records count 2 at index 0 for E/F3
   (preimages 0 and 7) and count 2 at five indices for E/F7 (preimages
   \(k\) and \(k+11\) for \(k=0,\dots,4\)). Sec. 1.2, Sec. 5.3, and
   RESEARCH_LOG Sec. 142 should say: count is 1 for injective maps on the
   domain / for all but wrap-collision targets; on the \(b\)-bit cube a
   reachable target can have count 2. The toy's actual checks are correctly
   restricted to unique-preimage targets (except full-prefix checks, where the
   full scalar pins \(k\)); the exposition should match that.
2. **Query-count claim \(b\) “or \(\log b\)” is wrong for an exact
   prefix-constraint oracle.** A point query “does \(k\) have prefix \(p\)?”
   returns one bit; recovering a \(b\)-bit \(k\) requires \(\ge b\) adaptive
   queries, and bit-by-bit prefix extension achieves \(b\) queries. Doubling
   the prefix length from \(L\) to \(2L\) leaves \(2^L\) candidate extensions,
   not one query. Nonadaptive prefix-pattern queries would need exponentially
   many candidates unless arbitrary coordinate-subset counts are allowed
   (singleton-bit queries would then give \(b\) nonadaptive queries). Replace
   “\(b\) (or \(\log b\))” with “\(b\) adaptive prefix queries” and note that
   the \(b\) factor in the cost formula is appropriate. Also note that the
   script's “2-bit prefix” uses positions \(\{0,1\}\) (low bits in circuit
   order), and arbitrary coordinate restrictions work equally well; for
   non-injective bit-domain elliptic maps a restricted count can be 2 unless
   the prefix/target separates preimages.
3. **Scope of the stopping-rule application to elliptic/field circuits.**
   The rigorous bound \(r\ge w\) is for the **standard truncated integer
   multiplier** in the displayed coordinate basis with independent constraint
   multipliers and the anti-diagonal AND constraints retained. In particular
   the tested alternative encodings also retain those AND gates (so the bound
   still applies to them and measured larger \(r\) is consistent), but the
   bound is not proved for arbitrary field multipliers, modular reduction
   architectures, Karatsuba/Toom/NTT/carry-save encodings, nonlinear
   encodings, or after coordinate mixing. The sentence “field operands have
   width \(w\asymp b\), hence \(r\ge b\)” in Sec. 4 should be phrased
   conditionally: a standard \(b\)-bit truncated-multiplier subcircuit with
   independent constraints embedded in the scalar-multiplication circuit gives
   \(r\ge b\); general elliptic arithmetic circuits are not covered. The doc's
   caveats in Sec. 3.4 and Sec. 5 mostly say this; tighten the stopping-rule
   paragraph so it is not read as a general ECDLP lower bound.
4. **Finite-size trend language.** “\(r/w=1.5,2.0,2.5\) (growing, not
   shrinking toward \(b/3\))” and “measured min cover grows superlinearly
   (3,6,10 for \(w=2,3,4\))” are finite observations; \(3,6,10\) happens to fit
   \(w(w+1)/2\), but three points establish no asymptotic growth law.
   Prefer “at \(w=2,3,4\), \(r/w=1.5,2.0,2.5\); no asymptotic trend is
   claimed.” Also in Sec. 3.2 the comparison should be \(w/3\) (or explicitly
   say \(w\approx b\)) rather than \(b/3\).
5. **Cost accounting details.** Construction \(O(N^3)\) phase terms
   worst-case, reduction currently \(O(3^r\operatorname{poly}(N))\)
   branch-and-bound (correctly flagged as needing polynomial cover
   construction for a deployable \(r\le b/3\) method), and evaluation
   \(b\,2^r\,\operatorname{poly}(N)\) with claimed \(O(N^3)\) bit operations
   per branch are reasonable target-model bounds. Two minor caveats:
   the toy's on-the-fly symplectic Gram–Schmidt computes \(B(u,v)\) repeatedly
   and is up to \(O(N^4)\) bit operations in the worst case as coded (still
   polynomial, standard dense linear algebra can achieve \(O(N^3)\));
   storing a worst-case phase with \(O(N^3)\) monomials as \(N\)-bit masks is
   \(O(N^4)\) bits, not \(O(N^2)\)–\(O(N^3)\) (in the toy the phase is sparse,
   \(O(N)\) terms). Memory remains polynomial, so the conclusion is unchanged.
   “Verification by forward circuit evaluation” certifies a claimed positive
   witness/candidate scalar (a 1-count); it does not by itself certify a
   claimed 0-count or exactness of a sum.
6. **Minor wording/output items.** Sec. 3.5's “wire elimination reduces
   circuit/phase size” should note cubic term count rises at \(w=3,4\) even
   though \(N\) and \(r\) stay/fall; the summary line “all exact Gauss sums
   matched exhaustive witness counts in every verified instance” loosely
   includes the \(w=2\) substituted sums checked against \(16=2^{2w}\) rather
   than an exhaustive substituted enumeration; label that check separately
   (still a valid invariance check). `quadratic_phase_output.txt` is
   UTF-16LE BOM (Windows redirect); content matches the rerun, but UTF-8 would
   be more portable. `RESEARCH_LOG.md` Sec. 142 lists the same numbers as the
   deliverables (210/210, 80/80, \(r=3,6,10\), 27 checks, elliptic counts,
   \(r\ge w\) scope); it says audit pending and repeats the “1 for reachable
   target” wording that needs the unique-preimage/\(\mathbb Z/n\mathbb Z\)
   qualification. No numerical discrepancy found in Sec. 142.

## 4. Stopping-rule verdict

The stopping rule is correctly triggered for Priority 9 as scoped: the exact
quadratic-phase/Gauss-sum/cubic-cover machinery works on every tiny test
(including genuine tiny elliptic forward maps), but for the standard truncated
multiplier representation the explicit disjoint AND-term packing proves
\(r\ge w\) for every width \(w\) in the original coordinate basis with
independent multipliers, and the measured values \(r=3,6,10\) for \(w=2,3,4\)
already exceed \(w/3\) (and grow at least as fast as \(w\)). In the stated
standard \(w\approx b\) application this gives branching factor
\(2^r\ge2^b\asymp n\), which cannot meet the target threshold and is worse
than generic square-root search; no \(O(n^{1/3})\) claim is involved. The
tested alternative encodings, wire elimination, and four affine substitutions
at \(w\le4\) do not lower \(r\). The result is negative/stopped **conditional
on the stated encoding/coordinate/multiplier scope**, not a universal lower
bound against arbitrary arithmetic representations or nonlinear
coordinate changes; the negative/stopped verdict therefore stands without
overclaiming.
