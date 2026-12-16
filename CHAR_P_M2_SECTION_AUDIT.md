# Adversarial audit: \(m=2\) characteristic-\(p\) section/extraction follow-up

**Scope:** read-only audit of `CHAR_P_M2_SECTION_OPTION.md`,
`char_p_m2_toy.py`, `char_p_m2_output.txt`; re-ran the toy and performed
independent checks with Python/sympy. This is the only file created.

**Bottom line.** The main algebraic identities, dimensions, degree-growth
mechanisms, resultant decision, symmetry/subgroup observations, and all toy
output rows are correct, and the negative/order-level conclusions stand.
The toy reproduces deterministically in **0.36 s wall / 0.33 s reported**
(captured: 0.43 s); all substantive output lines match. No unconditional
lower bound is claimed and no \(O(n^{1/3})\) algorithm is claimed or implied.
Corrections are needed in three places: (i) the exact curve-reciprocal
denominator degree \(2(n+1)\) is asserted too broadly—it fails at \(T=0\), and
for \(T\ne0\) equality is empirical rather than proved; (ii) the
\(\widetilde O(pB^2)\) sequential-BM claim applies to extracting the proper
fraction \(N_0/H_T\) via the \(\le4\)-term \(\alpha\)-split, not to the toy's
direct `Num/H` trace whose numerator has bidegree \(\sim2p\); (iii) the
partial-fraction grid formula omits \(0\in A\) and collision/nondegeneracy
hypotheses. These are fixable qualifications; the linear-in-\(p\) conclusion
of the partial-fraction route survives.

---

## 1. Verified correct

- **\(S_3\), reversal, symmetry, identity.** The displayed \(S_T\) is
  symmetric in \(x,y,T\) (checked symbolically), has bidegree \((2,2)\) in
  \(x,y\), and \(S_T^*(0,0)=1\). The zero-indicator identity
  \(\Sigma_T=\sum_{A^2}S_T^{p-1}\) and
  \(C_T\equiv B^2-\Sigma_T\pmod p\) are correct (residue only).
- **Coefficient/Cartier formula.** The coefficient formula
  \([z_1^{2p-2}z_2^{2p-2}]\,P_A(z_1)P_A(z_2)S_T^*(z_1^p,z_2^p)/H_T\)
  and the Cartier form with \(r=(p-2,p-2)\) and exponents
  \(1-\alpha_i\) (\(\alpha_i<2\)) have the correct indices. Here \(H_T(0)=1\),
  so the formal-series step is valid.
- **Ambient state and dense box.** For \(0\notin A\) and the generic
  nondegenerate leading terms,
  \(D=(B+2)^2\), the symmetric residue subspace has dimension
  \(D_{\rm sym}=(B+2)(B+3)/2\), and the direct dense box is
  \(((p-1)(B+2)+1)^2=\Theta(p^2B^2)\). The simultaneous sign-halving and
  sequential degree multipliers are correct; the printed trace
  \(3\to6\to12\to24\) (three halvings at \(p=5,B=1,\delta=3\)) matches output.
- **Sequential BM exactness.** All six rows of the toy match brute force.
  The \(z_1\)-decimation trace has denominator \(\deg_{z_2}=4,8,16,32,64\)
  and final univariate denominator degree \(\Theta(pB)\). The proper-fraction
  split was independently checked at \(p=7,B=2,T=1\):
  \(\sum_{\alpha_1,\alpha_2<2}c_\alpha[z^{2(p-1)-p\alpha}]\,(N_0/H_T)=4\),
  matching brute force.
- **Partial fractions.** For \(a\in\mathbb F_p^*\), \(a^{p-2}=a^{-1}\) and
  \(a^{2p-2}=1\). \(S_T^*(\cdot,z_2)\) is quadratic in \(z_1\); its roots
  \(\lambda(z_2)\) satisfy \(S_T^*(\lambda^p,z_2^p)=0\), so Frobenius does
  not identify \(\lambda^p\) with the conjugate root over \(\mathbb F_p(z_2)\).
  The recurrence \(c_0h_n+c_1h_{n-1}+c_2h_{n-2}=0\), \(h_n=u_n/c_0^{n+1}\),
  is correct. At \(T=1\), the printed reduced-degree table
  \((6,8),(16,18),(10,12),(24,26),(17,20),(40,42),(21,24),(48,50)\) is
  reproduced; denominator equals \(2(n+1)\) in those rows.
- **Diagonal/Furstenberg and BCD.** Bivariate rational diagonals are
  algebraic; the generic exponential size of the minimal polynomial is
  consistent with Bostan–Dumont–Salvy (2015, *Algebraic Diagonals and
  Walks*). Bostan–Christol–Dumas (2016) indeed computes the \(N\)-th term in
  complexity linear in \(\log N\) after precomputation quasi-linear in \(p\);
  the equation is target-specific here, so it is \(\widetilde O(p)\) per
  target and not amortisable across \(T\).
- **Creative telescoping / BSGS.** Creative telescoping for the fixed-degree
  rational input produces a target-specific P-recursive recurrence; generic
  Chudnovsky/BSGS evaluation is \(\widetilde O(\sqrt p\,\mathrm{poly}(B))\)
  field operations. At \(p\sim B^6\) this is \(\gtrsim B^3\), larger than the
  \(B^2\) direct grid and the \(\widetilde O(B)\) resultant baseline. The
  document correctly labels this as a theoretical comparison, not an
  implementation.
- **Symmetry and subgroup support.** The diagonal-section orbit dimensions
  match output: \(10,9,8,8\) out of \(D_{\rm sym}=10\). For
  \(p=7,B=2\), \(H_T^{p-1}\) supports are \(490\) for the subgroup
  \(\{1,6\}\) versus \(544\) for the interval \(\{1,2\}\), as stated; this is
  a constant-factor support effect, not an order change.
- **Resultant decision.** \(R_T(x)=\prod_{b\in A}S_T(x,b)\) and
  \(\gcd(R_T,g_A)\ne1\) correctly decide existence of an \(A^2\) zero in
  \(\widetilde O(B)\) field operations, \(p\)-independently. Exact counting
  can also be done in \(\widetilde O(B)\) by batched gcds or by solving
  \(B\) quadratics and hash-checking roots in \(A\). Output has zero
  mismatches on all four tiny cases (all \(T\)) and on T101
  \(p=101,a=59,b=6,B=5,A=[0,2,5,6,8]\), \(T=0,\ldots,11\).
- **Caveats and claims.** The mod-\(p\) ambiguity, signed/repeated-coordinate
  caveat, witness-recovery distinction, and the final "no unconditional lower
  bound / no \(O(n^{1/3})\)" disclaimers are correct.

---

## 2. Errors, overclaims, and required corrections

1. **Curve reciprocal denominator degree is false at \(T=0\), and equality
   is empirical for \(T\ne0\).** In fact
   \(c_0(z_2)=S_T^*(0,z_2)=(1-Tz_2)^2\). Thus \(T=0\pmod p\) gives
   \(c_0=1\), so \(h_n\) is a polynomial, not a rational function with
   denominator degree \(2(n+1)\). Independent check:
   - \(p=5,T=0,n=8:\ (\deg\mathrm{num},\deg\mathrm{den})=(16,0)\);
   - \(p=7,T=0,n=12:\ (24,0)\);
   - \(p=11,T=0,n=20:\ (40,0)\).

   The numerator degree is \(2n=\Theta(p)\), so the p-linear obstruction
   remains, but through numerator degree rather than denominator degree.
   For \(T\ne0\), the proof only gives the unreduced bound
   \(\deg c_0^{n+1}=2(n+1)\); reduced denominator equal to \(2(n+1)\)
   (gcd \(=1\)) is verified at \(T=1\) in the table and for all \(T\ne0\) at
   \(p=5,7\), but is not proved in general (the Open section itself says
   cancellation is not ruled out). Also the full curve contribution from
   \(W_A/S_T^*\) carries the \(Q_A(\lambda)\)-resultant factor of degree
   \(O(B)\), so its rational degree is \(\Theta(p+B)\), not exactly
   \(2(n+1)\). **Correction:** state
   \(\deg(\text{unreduced denom})\le 2(n+1)\), equality \(2(n+1)\) for
   \(T\ne0\), and describe reduced-degree equality as empirical; state the
   \(T=0\) polynomial case and keep the conclusion as \(\widetilde O(p+B)\)
   in either case. Downgrade Verdict item 2 and the corresponding "proved"
   bullet in §5 accordingly.

2. **Sequential-BM trace/cost mismatch between the toy and the claimed
   \(\widetilde O(pB^2)\) algorithm.** The toy calls
   `bicoeff_seq(Num,H,n,n,p)` with
   `Num` \(=N_0S_T^*(z_1^p,z_2^p)\). At \(p=7,B=2\) its initial numerator
   bidegree is \((15,15)\) (visible in the printed trace), not
   \((\delta_1-1,\delta_2-1)=(3,3)\), and its final univariate
   numerator/denominator degrees are \((75,64)\). Running dense sequential BM
   on this direct `Num/H` has an \(\Omega(p^2)\)-scale early box/transient,
   not the claimed \(\widetilde O(pB^2)\). The \(\widetilde O(pB^2)\) bound is
   valid for the **proper** fraction \(G_T=N_0/H_T\), using linearity:
   \[
   \Sigma_T=\sum_{\alpha_1,\alpha_2<2}c_\alpha
   [z_1^{2(p-1)-p\alpha_1}z_2^{2(p-1)-p\alpha_2}]\,G_T,
   \]
   i.e. at most four proper-fraction sequential BM calls. I verified the
   \(\alpha\)-split at \(p=7,B=2,T=1\), and for proper \(G_T\) the final
   \((75,64)\) becomes \((61,64)\), with numerator degrees
   \((1,1)\to(2,5)\to(3,13)\to(3,29)\to(3,61)\) across the \(z_1\)
   decimation. **Correction:** say the trace and six exactness rows use
   direct `Num/H`; either report the proper-\(G_T\) trace or state explicitly
   that the cost proof uses the at-most-four \(\alpha\)-split. Also qualify
   "multidegree exactly \((\delta_1,2^t\delta_2)\)" as denominator/proper-G
   behavior, generically (no leading cancellation).

3. **Partial-fraction grid formula omits \(0\in A\) and nondegeneracy
   hypotheses.** \(W_A=\sum_{a\in A}1/(1-az)\) has no pole at \(1/a\) when
   \(a=0\); the \(a=0\) term is the constant \(1\), whose coefficient against
   \(1/S_T^*\) is exactly \(h_n(z_2)\), i.e. curve-type. The toy even uses
   \(A=[0,1]\) elsewhere, though not in the partial-fraction table. With
   \(0\in A\), the common grid denominator has degree \(2(B-1)\) and the
   total is \(3B+O(1)\) (still the same order). In addition, writing
   \(D(z_2)=\prod_{a\in A}S_T^*(1/a,z_2)\) assumes every factor is nonzero;
   on a singular curve they can vanish identically (e.g. \(p=7,a=b=T=2\)
   gives \(S_3(2,y,2)\equiv0\) and \(S_T^*(1/2,z_2)\equiv0\)), producing a
   double grid/curve pole. **Correction:** state \(a\in A^*\) explicitly,
   handle \(a=0\) as a curve term, and add the nonsingular/no-collision
   hypothesis (or mention the multiple-pole case). The order-level
   \(\widetilde O(p+B)\) conclusion is unaffected.

4. **Minor precision issues.**
   - \(D=(B+2)^2\) requires \(0\notin A\) and nonvanishing top terms; if
     \(0\in A\), \(\delta=B+1\) and \(D=(B+1)^2\) (the toy output indeed
     shows `delta=[3,3]` for \(A=[0,1]\)). Asymptotically harmless.
   - For simultaneous halving, \(\lceil\log_2(2p)\rceil\) steps give a
     per-variable degree ratio up to \(4\) and hence a dense-box ratio up to
     \(16\), not merely \(4\); both remain \(\Theta(p^2B^2)\), so only the
     parenthetical factor should be clarified.
   - "State dimension \(\Theta(B^2)\)" in Verdict item 4 / §2.7 should remain
     explicitly "ambient invariant numerator-space dimension"; reachable
     dimension is not proved equal to it (the Open section correctly says
     no compressed module is ruled out).
   - The creative-telescoping/BSGS estimate is a generic theoretical bound:
     over \(\mathbb F_p\) at \(N\sim p\) it presumes the recurrence leading
     coefficient is invertible at the traversed steps (or is desingularized)
     and that interpolation degrees stay \(<p\). This caveat does not change
     the \(p\sim B^6\) comparison \(\sqrt p=B^3>B^2\), but the text's
     "genuinely sublinear-in-\(p\) scalar evaluation" should remain
     conditional/theoretical (as the no-implementation note mostly does).
   - "Tiny exact agreement" is listed under "Proved (algebraic/exact)" in
     §5; it is computational verification, so it fits better under
     Empirical/verified. The reduced curve-degree table and the assertion
     "curve part's denominator is \(\Theta(p)\)" in Verdict/§2.3 are
     likewise empirical/conditional until the gcd/noncancellation is proved.

---

## 3. Summary assessment

| Item | Audit result |
|---|---|
| Exact identities, Cartier indices, \(D=(B+2)^2\), \(D_{\rm sym}\), dense box | Correct (with \(0\in A\)/generic qualifications) |
| Sequential BM exactness and \(\widetilde O(pB^2)\) | Six rows exact; cost valid via proper-\(G_T\) \(\alpha\)-split, not direct `Num/H` trace |
| Partial-fraction grid/curve split and Frobenius argument | Algebra correct; \(T=0\) and \(0\in A\)/collision hypotheses need correction |
| Curve denominator degree \(2(n+1)=\Theta(p)\) | Only upper bound/generic for \(T\ne0\); fails at \(T=0\) (numerator degree \(2n\)) |
| Diagonal/Furstenberg, BCD \(\widetilde O(p)\), creative telescoping/BSGS \(\widetilde O(\sqrt p\,\mathrm{poly}(B))\) | Correct order/claims with generic/theoretical caveat; \(\gtrsim B^3\) at \(p\sim B^6\) |
| Symmetry factor 2, orbit \(8\!-\!10/10\), subgroup support 490 vs 544 | Matches output and stated scope |
| Resultant \(\widetilde O(B)\) decision, 0 mismatches | Correct; exact count also \(\widetilde O(B)\) via batched gcds |
| Proof / empirical / open labels | Mostly sound; curve-degree equality and tiny agreement need downgrading as above |
| No unconditional lower bound; no \(O(n^{1/3})\) claim | Passes; disclaimers explicit and consistent |

**Recommendation:** retain the option's negative/order-level verdict and the
toy, but revise the three substantive items above (curve \(T=0\)/empirical
degree wording, sequential-BM proper-\(G_T\) distinction, partial-fraction
grid hypotheses) plus the minor precision fixes. No formula error was found
in the coefficient/Cartier identities, no mismatch was found in any toy row,
and the main conclusion—no sublinear-in-\(p\) Cartier transition or \(B^2/2\)
state compression is obtained, with no unconditional lower bound and no
\(O(n^{1/3})\) algorithm claimed—remains valid.
