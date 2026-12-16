# Independent audit: `DISJOINTNESS_REPRESENTATION_OPTION.md` / `disjointness_representation_toy.py` / `disjointness_representation_output.txt` (Codex6 Priority 3, Research Log Sec. 198)

**Audit verdict:** negative/stopped verdict stands for the tested scope. No
mathematical or implementation error was found that changes any toy result,
the all-\(d\) infeasibility certificates, or the stopping decision. Several
non-fatal wording/counting errors should be corrected if the deliverables are
reused.

## 1. Verified

### Formalization and normal form
- Exact-cover acceptance
  \(\bigsqcup_j S_j(i_j)=[d]\) is equivalent, for every \(t\in[d]\), to
  \(\sum_j \mathbf 1[i_j\in A_{t,j}]=1\) where
  \(A_{t,j}=\{i:t\in S_j(i)\}\). Conversely any \(d\) unary exact-one
  constraints define masks \(S_j(i)=\{t:i\in A_{t,j}\}\). The proof handles
  arbitrary coordinate labels, repeated coordinates (duplicate constraints),
  empty sets, unused/padded coordinates, and auxiliary coordinates (extra
  coordinates simply increase \(d\)). "Aux registers" depending on the whole
  tuple rather than a single list element are outside the explicit
  per-element-mask model.
- Safe constraints \(C\supseteq R\), exclusion sets
  \(E(C)=([L]^r\setminus R)\setminus C\). Exact synthesis for some \(d\) iff
  the union of safe exclusions is all of \([L]^r\setminus R\); minimum \(d\) is
  exactly minimum set cover over safe exclusion sets. Duplicates and strict
  subsets are safely dominated; the script deduplicates by exclusion bitset
  and keeps inclusion-maximal masks.
- One-sided false positives: every chosen constraint must still be safe
  (contain all of \(R\)); minimizing
  \(F=|R^+\setminus R|=\text{invalid}\setminus\bigcup_t E(C_t)\) is exact
  maximum coverage by \(d\) safe exclusion sets. \(F_\infty\) is the exact
  global floor, attainable with all safe exclusions (equivalently all maximal
  ones); \(F_\infty>0\) certifies infeasibility for every \(d\). The \(d=0\)
  empty-universe/all-accepting baseline is correct.
- Prescribed-union equivalence to exact cover on the active universe is sound.
- Bounded union: for fixed \(d\), exact \(R=\bigcup_{\ell\le a}R^{(\ell)}\)
  with \(R^{(\ell)}\subseteq R\) is a set cover of \(R\) by nonempty accepted
  sets representable by at most \(d\) constraints. The script's enumeration
  for \(d=1\) (single constraints \(\subseteq R\)) and \(d=2\) (nonempty
  intersections of two constraints \(\subseteq R\)) is exact; all recovered
  reps were asserted subset-of-\(R\) and union \(=R\).
- Pairwise test: if acceptance is **pairwise disjointness alone** (no union
  requirement), \(R=\bigcap_{j<k}\pi_{jk}^{-1}(C_{jk})\), hence
  \(\pi_{jk}(R)\subseteq C_{jk}\) gives \(R\subseteq J(R)\subseteq R\).
  Conversely forbidden pairs give a valid universe-element construction
  accepting exactly \(J(R)\); so \(R=J(R)\) iff purely pairwise-disjointness
  representable with arbitrary universe. The guess "=R" in the displayed
  chain uses the pairwise-only assumption; exact cover can have \(R\ne J(R)\)
  (\(M_1\)), so this is correctly only a cheap necessary test for small-\(d\)
  exact cover, not a test for exact cover.

### Re-run and independent recomputation
- Direct rerun (`python disjointness_representation_toy.py`, stdout captured
  without PowerShell re-encoding): return code 0, runtime `11.780s` (wall
  `12.1s`), all **255 non-timing output lines identical** to the saved file.
  The saved runtime `12.509s` is consistent.
- Independent implementation (separate EC point counting/addition, tensor
  construction with full scalar-vs-EC assertion, separate unary-constraint
  enumeration, brute-combination cover, exhaustive mask enumeration) reproduced:
  - Main fixtures: M1 \(|R|=4\), join extra 3 (example \((1,1,2,2)\)), safe
    parameterizations 48, nonzero exclusions 29, maximal 17, max exclusion 61,
    \(d_{\min}=3\), \(F_\infty=0\); M2 \(|R|=3\), join extra 0,
    \(d_{\min}=3\), \(F_\infty=0\); M3 \(|R|=5\), join extra 2, exclusions 8,
    maximal 8, \(d_{\min}=\mathrm{NONE}\), \(F_\infty=10\); M4 \(|R|=15\),
    join extra 43, exclusions 0, \(d_{\min}=\mathrm{NONE}\), \(F_\infty=241\).
  - Curve orders/generators/ordinary checks: \(E_{13}:y^2=x^3+2\), \(n=19\),
    \(G=(1,4)\); \(E_{11}:y^2=x^3+x+6\), \(n=13\), \(G=(2,4)\);
    \(E_{23}:y^2=x^3+x+4\), \(n=29\), \(G=(0,2)\); all scalar tensors equal
    direct EC tensors on every tuple. All list coefficients match output.
  - One-sided exact tables: M1 \(F_{\min}(0,1,2,3)=77,16,3,0\) (combos
    \(0,17,136,680\)); M2 \(78,24,6,0\) (\(0,66,2145,45760\)); M3
    \(76,31,10\) (\(0,8,28\)) attaining \(F_\infty=10\); M4 \(241\). False
    examples are rejected by both scalar and EC equations.
  - Planted controls P1-P4: \(|R|=3,4,5,15\), join extras \(0,1,2,4\),
    \(d_{\min}=2\) all, no false witnesses; recovered masks match output
    (P2,P4 equal planted; P1,P3 alternatives); Z3 and subset convolution
    agree (rerun assertions all pass).
  - Random controls RND1-RND4: join extras \(0,3,2,15\); safe/exclusion/
    maximal counts \(192/142/76\), \(48/29/17\), \(18/8/8\), \(4/0/0\);
    \(d_{\min}=\mathrm{NONE},3,\mathrm{NONE},\mathrm{NONE}\);
    \(F_\infty=1,0,10,241\).
  - Bounded unions: M1/M2/M3/M5 (M5 \(E_{23}:n=29,k=3,s=1,R=\{(1,0,0,1)\}\),
    \(d_{\min}=2\)) give \(d=1\) infeasible and \(d=2\) min \(a=2,2,3,1\).
  - Exhaustive tiny synthesis T1/T2: T1 \(R=\{(0,0,0)\}\), \(d_{\min}=2\),
    ordered mask hits \(0/64\), \(96/4096\), \(6906/262144\); T2
    \(R=\{(0,0,1,1)\}\), \(d_{\min}=2\), hits \(0/256\), \(420/65536\);
    Z3 agrees.
  - Target scan \(k=1,2,5,8,11,18\) and fresh-list seeds 4,5 match all
    \(|R|/d_{\min}/F_\infty/\)join entries in note Sec. 2.8. Generator
    relabeling \(G_2=[2]G\), \(2^{-1}=10\pmod{19}\), \(k'=10\) leaves tensor
    identical. Cost numbers match output (list/Q/tensor EC-add counters; note
    tensor adds are \(L^r\cdot r\) by the script's counter, see below).

### Diagnostics, cost and stopping
- Exact synthesis genuinely evaluates the full \(L^r\) truth tensor (and
  direct-EC-verifies every tuple) and enumerates all \(2^{rL}\) parameterized
  unary constraints; tiny exhaustive mask search costs \(2^{rLd}\). The note
  repeatedly and clearly labels this diagnostic and states no public
  affordable encoding construction is supplied; planted controls explicitly
  assume masks are public.
- No asymptotic lower bound, ECDLP algorithm, or \(O(n^{1/3})\) claim is made;
  caveats in Sec. 3.3 correctly scope results to the enumerated tiny
  instances. Cost formula \(\widetilde O(rL+2^d)\) with \(d\le b/3+o(b)\)
  follows with tilde suppressing \(\operatorname{poly}(d)\); the script's
  actual convolution is \(O(r d^2 2^d)\) naive, matching that tilde bound.
  Affordability caveat and stopping triggers (all-\(d\) infeasibility plus
  full-tensor/\(2^{rL}\) synthesis, no public mask formula) are explicit and
  supported by the output. Note even small \(d=2\) toys numerically exceed
  \(b/3\) at \(b=4,5\); the note does not claim they are within budget, only
  "feasible" as exact cover, and disclaims asymptotic conclusions.

## 2. Corrections needed (non-fatal wording/counting)

1. **Parameterizations vs distinct constraints.** Sec. 1.2 says "There are
   exactly \(2^{rL}\) possible unary constraints." There are \(2^{rL}\)
   parameter tuples \((A_1,\dots,A_r)\), but fewer distinct constraint sets:
   independently counted \(3374\) for \((r,L)=(4,3)\) (not 4096), \(62190\)
   for \((4,4)\) (not 65536), \(34\) for \((3,2)\), \(126\) for \((4,2)\).
   Consequently the reported "safe constraints" are safe parameterizations:
   M1 48 (30 distinct), M2 96 (70), M3 20 (9), M4 4 (1 distinct universal
   constraint, with four parameterizations). M4's "only the four universal
   safe constraints exist" should read "one universal constraint with four
   parameterizations." The script correctly deduplicates before exclusion
   masks/cover search, so all \(d_{\min}\), \(F_\infty\), and infeasibility
   results are unaffected. Suggested edits: relabel the "safe constraints"
   column as safe parameterizations and add the distinct count if desired;
   change "exactly \(2^{rL}\) possible unary constraints" to "\(2^{rL}\)
   parameterized unary constraints (possibly coinciding sets)."
2. **Asymptotic typo in saved output/script text (not in option note).**
   Output line 246 says "\(2^{rL}\) is \(n^{\Theta(n^{1/3})}\)." For fixed
   \(r\), \(L\asymp n^{1/3}\), \(2^{rL}=2^{\Theta(n^{1/3})}
   =n^{\Theta(n^{1/3}/\log n)}\), not \(n^{\Theta(n^{1/3})}\). The
   qualitative "far beyond \(B\)" conclusion is unchanged. Correct in the
   script string/output if revised.
3. **EC add-count wording.** Note Sec. 2.9/output says tensor building costs
   \(L^r(r-1)\) EC additions, while reported counters are \(324=81\cdot4\) and
   \(1024=256\cdot4\), i.e. \(r\) `add_calls` per tuple because the script's
   accumulator calls `add(None, P_1)` and counts it. Arithmetic cost is
   \(r-1\) true additions; the recorded counter includes the dummy accumulator
   call. Cosmetic, but text and counter should be reconciled.
4. **Minor accounting/phrasing.** (a) A bounded union multiplies not only the
   convolution term by \(a\) but also mask-histogram work \(O(rL)\) and
   reconstruction per representation; the full term is
   \(\widetilde O(a(rL+2^d))\) plus per-rep encoding. (b) The parenthetical
   "(or \(\widetilde O(r d 2^d)\) with fast polynomial multiplication)"
   is misleading: ranked-zeta layers already cost \(O(r d^2 2^d)\);
   the final \(\widetilde O(rL+2^d)\) is still valid because tilde suppresses
   \(\operatorname{poly}(d)\). (c) Sec. 2.5's "sparse ones sometimes feasible
   at \(d=2,3\)" for random controls is slightly broad: among RND1-RND4 only
   RND2 is feasible (\(d=3\)); \(d=2\) occurs in planted/singleton controls.
   RND3 matches M3's exclusion/maximal/\(F_\infty\) counts (8/8/10) but safe
   parameterizations differ (18 vs 20). (d) `make_scalars` samples \(rL\)
   distinct scalars globally when \(rL\le n-1\) (true for all fixtures), not
   merely independently per list; note wording "without replacement per list"
   is weaker than the implementation.

## 3. Bottom line

All substantive claims and numbers audited reproduce exactly and
independently: normal form/set-cover/max-coverage/pairwise proofs,
\(M_1\)-\(M_4\) values (\(d_{\min}=3,3,\mathrm{NONE},\mathrm{NONE}\);
\(F_\infty=0,0,10,241\)), planted and random controls, one-sided tables
(including M1 \(77,16,3,0\)), bounded unions \(a=2,2,3,1\), tiny exhaustive
T1/T2, target/fresh-list/generator invariance, and the diagnostic
full-tensor/\(2^{rL}\) cost caveat. The corrections above are counting/labeling
or wording issues; they do not change the negative/stopped verdict. On the
evidence presented, the option should remain stopped under the advisory rule,
subject to the explicit tiny-toy/no-asymptotic-lower-bound caveat.

Audit file path: `DISJOINTNESS_REPRESENTATION_AUDIT.md`
