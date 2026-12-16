# Independent audit: Priority 6 determinantal summation

**Audited files:** `DETERMINANTAL_SUMMATION_OPTION.md`, `determinantal_summation_toy.py`,
`determinantal_summation_output.txt`, and `RESEARCH_LOG.md` Sec.169.  
**Date:** 16 Dec 2026.  
**Scope:** exact finite-field/tiny-fixture claims only; no cryptographic-scale claim is
audited or made here.

## Verdict

**The negative verdict within the tested public families stands.** The formal identities,
enumeration counts, positive controls, and candidate-family failures reproduce. Several
statements need correction or qualification: one change-of-basis formula is wrong, one
odd-characteristic sign is wrong in the prose, one F3 prefix diagnostic uses parity instead
of F3 sums, and some scope/evidence wording is too broad. None of these changes flips any
test outcome or creates a public construction.

**No \(O(n^{1/3})\), sub-rho, or ECDLP algorithm is claimed or supported.**

## 1. Reproduction

- A copy of the script was run from
  `temp/opencode/det_audit\` with Python 3.13.14.
- Output has **277 lines**. All non-timing lines are identical to the delivered
  `determinantal_summation_output.txt`; two reruns were also identical to each other.
- External wall time on the timed rerun: **3.811 s**. Internal timers on two reruns:
  **5.091 s** and **3.635 s**. The delivered 3.843 s / ~4.0 s is consistent; timing is
  load-dependent and irrelevant to the deterministic checks.
- No existing workspace file was modified.

## 2. Verified mathematics and computations

### 2.1 Formalization

- Multilinearity of \(\det(A_Q+U S V^\top)\) in \(s_i\), the degree bound
  \(\deg_s D_Q\le\min(b,D)\), and the \(\mathbb F_2\) identity
  \(\sum_{s\in\{0,1\}^b}D_Q(s)=c_{[b]}(Q)\) are correct.
- Prefix sums over low bits work when \(D_Q(s)=\delta_k(s)\) on the whole cube
  \(\{0,1\}^b\), including zero values for invalid scalars \(s\ge n\). The adaptive rule
  recovers \(k\) in at most \(b\) queries (or \(b-1\) with the total sum known).
- The degree argument \(D\ge b\) is valid for exact singleton indicators: \(\delta_k\) has
  total degree \(b\) and nonzero top coefficient. Exhaustive checks cover all 32 pencils
  for \(b=2,D=1\) and all 65,536 for \(b=3,D=2\); the 180 random \(D=b-1\) trials are
  supporting checks, not needed for the proof. Since \(b=O(\log n)=n^{o(1)}\), this bound
  alone does not violate the asymptotic dimension budget.
- The invertible-base determinant lemma and
  \(c_T=\det(A)\det((V^\top A^{-1}U)[T,T])\) are correct. The 1,344 lemma evaluations and
  144 top-coefficient checks match; 94 cases have zero top coefficient but some nonzero
  Boolean value, correctly illustrating why a zero top coefficient is not an identity test.
- The singular-base adjugate identity and the inclusion-exclusion formula for \(c_T\) are
  correct. For every nonzero target, \(\delta_k(0)=0\) forces \(\det A_Q=0\), so the
  invertible-base lemma cannot be applied at the root. The \(31/496\) and \(31/80\)
  diagonal-prefix rank counts are correct.
- The \(D=b\) diagonal diagnostic over \(\mathbb F_2\) is correct and is clearly marked
  disallowed. Its 286 target pencils and 8,384 \((target,s)\) values are verified.

### 2.2 Reproduced counts

- 286/286 target indicators, Möbius coefficients, prefix recoveries; data and coefficient
  matrices have rank \(n\) on all 14 fixtures.
- Positive controls: F2 planted pencil \(k^*=11\), F3 planted pencil \(k^*=7\), synthetic
  public family 208/208 with 13/13 recoveries, shared rank-\(b\) control 208/208 with 13/13
  recoveries.
- Random affine-entry failures: F2 3/390 exact targets, per-entry rate 0.6554, max 3/13
  prefix successes, 0/30 full seeds; F3 0/104 exact targets, per-entry rate 0.4014, 0/8
  full seeds (prefix caveat in Sec. 3).
- Candidate A: no fixture has all scalar bits affine; direct best-affine diagonal families
  fail full simultaneous fitting on all 14 fixtures. Minimal degrees are 2--4; 12/14
  fixtures have feature rank \(n\) (interpolation-vacuous). The two rank-\(<n\) cases are
  E11_11 at \(d=2\) (\(F_2=16>11\), rank 10) and E23_31 at \(d=3\) (\(F_3=42>31\), rank
  30); both are overparameterized and fitted from all \(n\) scalar labels.
- Candidate B: the function-space rank argument \(2^r\ge n\), hence
  \(r\ge\lceil\log_2 n\rceil=b\), is valid for fixed shared rank-one target updates with
  scalar public features. The coordinate-pattern table matches; attaining the dimension
  bound is correctly not claimed to be sufficient.
- Candidate C: independent re-enumeration of all AND/XOR straight-line circuits up to three
  gates from inputs and constants reproduces the cumulative sizes
  \(6,22,78,294\) (\(m=4\)), \(7,32,152,802\) (\(m=5\)),
  \(8,44,264,1804\) (\(m=6\)) and the fixture-by-fixture minimum-gate table. All 14 fixtures
  have at least one forced scalar bit not matching any \(\le3\)-gate function on the target
  points.
- Principal minors: independent enumeration reproduces 512 matrices / 120 patterns for
  \(b=3\), 65,536 / 11,904 for \(b=4\), all 8 and 16 target patterns realizable, and
  exactly 543 \(4\times4\) matrices per target pattern.

## 3. Corrections and qualifications

1. **Wrong \(C_Q\) formula (mathematical, needs text correction).** The report defines
   \(C_Q=V^{-1}A_Q U^{-T}\) and writes \(D_Q(s)=\det(\operatorname{diag}(s)+C_Q)\).
   The correct normalization is
   \[
   C_Q=U^{-1}A_Q V^{-T},\qquad
   D_Q(s)=\det(U)\det(V)\det(\operatorname{diag}(s)+C_Q).
   \]
   Over \(\mathbb F_2\), invertible \(U,V\) have \(\det U=\det V=1\), so the stated
   principal-minor constraint \(\det C_Q[T,T]=1[T\cap\operatorname{ones}(k)=\varnothing]\)
   and \(C_Q[i,i]=1-k_i\) remain correct *with the corrected \(C_Q\)*. Explicit F2
   counterexample to the printed formula: take \(b=D=2\),
   \(A=\begin{pmatrix}0&0\\1&0\end{pmatrix}\), \(U=I\),
   \(V=\begin{pmatrix}1&1\\0&1\end{pmatrix}\), \(S=\operatorname{diag}(s_1,s_2)\).
   Then \(D_Q(s)=s_1s_2\) and \(\det(S+U^{-1}AV^{-T})=s_1s_2\), while
   \(\det(S+V^{-1}AU^{-T})=s_1s_2+s_2\). The exhaustive principal-minor enumeration is
   unaffected because it enumerates abstract matrices directly. Over odd fields the scalar
   factor \(\det U\det V\) and signs must be retained.

2. **Wrong sign in the odd-characteristic diagonal diagnostic (prose only).** For
   \(A=\operatorname{diag}(1-k_i)\), the coefficient must be \(2k_i-1\), i.e.
   \(u_i=(2k_i-1)e_i\), \(v_i=e_i\). This gives factors \(1-s_i\) for \(k_i=0\) and
   \(s_i\) for \(k_i=1\), hence \(\delta_k\). The printed \(u_i=(1-2k_i)e_i\) has the
   opposite sign and does not give \(\delta_k\) (it would give factors \(1+s_i\) or
   \(-s_i\)). Its parenthetical description ("\(1\) when \(k_i=1\), \(-1\) when
   \(k_i=0\)") is the correct \(2k_i-1\) rule. This does not affect F2 code or checks; the
   F3 planted pencil in the code already uses the correct \(+1/-1\) sign.

3. **Singular-base test is tautological and only checks the top coefficient.** In
   `check_lemmas`, `coeff=top_coeff_mod(Vals,b,q)` and `alt` recompute the same
   inclusion-exclusion sum over the same values (`part[T]==Vals[T]`), so "144 checks, 0
   mismatches" is consistency of duplicate code, not independent confirmation of all
   subset coefficients \(c_T\). Equation (9) itself is correct. The later diagonal-entry
   "forced" loop in `check_principal_minors` is likewise tautological; the exhaustive
   pattern enumeration independently establishes the diagonal constraint.

4. **F3 random-family prefix diagnostic uses F2 parity.** `check_random_family` calls
   `prefix_recover_f2([v % 2 for v in vals], b)` for the F3 family. This is not F3 prefix
   summation. Recomputing with sums modulo 3 and the indicator decision rule
   (\(C(p0)=1\Rightarrow 0\), otherwise \(1\)) gives per-seed recovery counts
   `[0,0,2,1,0,0,0,0]` (max 2/13), versus the code's parity counts
   `[0,1,1,0,1,1,0,2]` (also max 2/13). The exact-target failure **0/104 is unchanged**,
   and the reported maximum happens to remain 2/13, but the diagnostic should be labelled
   parity-based or changed to field-correct F3 arithmetic.

5. **Circuit bound scope needs narrowing.** The \(\le3\)-gate obstruction applies to the
   forced entries of the normalized matrix \(C_Q\) (equivalently \(U=V=I\) / direct
   bit-entry families). With general fixed invertible \(U,V\), entries of \(C_Q\) are XOR
   combinations of multiple entries of \(A_Q\); even if each \(A_Q\) entry has a
   \(\le3\)-gate circuit, a diagonal entry of \(C_Q\) can require more gates. The phrase
   "a \(D=b\) family with all entries computed by \(\le3\)-gate circuits cannot represent
   all targets" should specify normalized \(C_Q\) entries. The result does not rule out
   larger circuits, other bases, or \(D>b\).

6. **Wording about higher-degree fits.** The two rank-\(<n\) higher-degree cases are not
   interpolation-vacuous in the feature-rank sense, but are overparameterized (\(F_d>n\))
   and label-fitted; "the only non-vacuous tested case (affine, rank < n)" should say
   "the only non-vacuous, non-overparameterized class tested." Also the minimum degree does
   not monotonically grow with \(m\) (it is 3 at \(m=6\) and 4 for some \(m=5\) tables);
   "up to 4 in these tiny fixtures, not uniformly small" is safer than "grows from 2 to 4
   as \(m\) grows to 6."

7. **Exact-indicator versus generic weighted-predicate scope.** \(D\ge b\) and the
   principal-minor constraints rely on \(D_Q(s)=\delta_k(s)\) on the full Boolean cube.
   The report shows equivalence for that exact formulation and prefix recovery from unit
   counts; it does not rule out a different field-valued weighted predicate with another
   valid recovery rule. That broader Priority-6 formulation is untested and should be
   named explicitly in the caveats.

8. **Do not overread "no public family at \(D>b\)."** The caveat correctly says general
   \(D>b\) nonlinear affine-entry determinants were not exhaustively searched. The cost
   section's "no public family at \(D=b\) or \(D>b\) survives the other tests" should read
   "no *tested* public family ..."; the negative theorem is family/scope-limited.

## 4. Cost accounting and stopping rule

- \(T=C_{\rm family}+C_{\rm instantiate}+O(bD^3)\) and dense memory \(O(D^2)\) are
  consistent for \(b\) determinant/prefix queries. \(D\le n^{1/9+o(1)}\) is the correct
  straightforward dense-evaluation threshold for an \(O(n^{1/3+o(1)})\) target cost; it is
  asymptotic (not satisfied by the tiny fixtures, e.g. \(11^{1/9}\approx1.3\)).
- If \(r\) variables must be handled by external enumeration, the formula
  \(C+O(2^r bD^3)\) is right. \(r\le b/3+o(b)\) is compatible with the remaining size
  requirement \(D\ge b-r=O(b)\), which makes \(D^3=n^{o(1)}\) and
  \(2^r\lesssim n^{1/3}\); if a larger \(D\) is used, the allowed \(r\) is stricter.
- The Priority-6 stopping triggers are supported for the tested families:
  solution-specific/planted coefficients, failed simultaneous fits, growing shared-update
  rank \(r\ge b\), and interpolation/label-fitting. The dimension trigger is correctly not
  fired by \(D\ge b\) alone. Construction and all-target fitting cost \(O(n)\) are not
  hidden: the report explicitly disqualifies fits using all \(n\) scalar labels.

## 5. Research-log note

`RESEARCH_LOG.md` Sec.169 accurately summarizes the reproduced counts and the negative
scope. Its phrase "exact for ... \(\le3\)-gate family" should inherit the normalized-\(C_Q\)
qualification in Sec. 3.5, and the log's "independent audit pending" is now resolved by
this file (the log itself was not modified, per instructions).

**Audit file:** `DETERMINANTAL_SUMMATION_AUDIT.md`
