# Adversarial audit: characteristic-\(p\) coefficient extraction option

**Scope:** read-only audit of `CHAR_P_COEFFICIENT_EXTRACTION_OPTION.md`,
`char_p_coeff_toy.py`, `char_p_coeff_output.txt`; re-ran the toy and checked the
formulas, dimensions, complexity claims, and output table. This file is the
only file created.

**Bottom line.** The algebraic identities (zero indicator, \(W_A=P_A/Q_A\),
reversed \(S_T^*\), coefficient/Cartier formula for \(p>d_i\)), the ambient
section-numerator bound, the \(B^m\) vs \(p^mB^m\) box dimensions, the
univariate Bostan–Mori qualification, the sign-halving degree multiplier, the
mod-\(p\) ambiguities, and all 15 toy rows are correct. The toy reruns
deterministically in ~8–10 s and matches the captured output line-for-line
apart from the runtime line. The main defects are **overclaims**: the
\(\Theta_m(B^m)\) "state dimension" is only a proved upper bound for the
fixed-denominator ambient space (the toy's m=3 rank spans are misreported and
capped by \(p^m\)); the resultant baseline is cited as an *exact count* though
the cited source only supports an \(\widetilde O(B^{m-1})\) zero/nonzero
product-tree decision/norm; and a required non-vanishing condition
\(H_T(0)=S_T^*(0)\neq0\) is omitted from the general Cartier/power-series
statement. The Bostan–Mori numerator-reduction nuance and the m=2/m≥3
"worse dense box" distinction should also be stated. No \(O(n^{1/3})\)
algorithm is claimed or implied; that check passes.

---

## 1. Verified correct

- **Exact count identity.** For \(x\in\mathbb F_p^m\),
  \(S_T(x)^{p-1}\in\{0,1\}\) is the nonzero indicator, so
  \(C_T\equiv B^m-\Sigma_T\pmod p\) with
  \(\Sigma_T=\sum_{A^m}S_T(x)^{p-1}\). Only the residue is recovered.
- **\(W_A\) and reversal.** \(P_A=\sum_{a\in A}\prod_{b\neq a}(1-bz)\),
  \(Q_A=\prod_{a\in A}(1-az)\), \(W_A=P_A/Q_A=\sum_{j\ge0}(\sum_{a\in A}a^j)z^j\);
  \(Q_A(0)=1\), \(\deg Q_A=B\) if \(0\notin A\) and \(B-1\) if \(0\in A\);
  subgroup \(Q_A=1-c^Bz^B\), \(W_A=B/(1-c^Bz^B)\). Reversal
  \(S_T^*(z)=z^dS_T(z^{-1})\) gives
  \(\sum_{x\in A^m}F(x)=\mathrm{CT}[\prod_iW_A(z_i)F(z^{-1})]\), and the boxed
  coefficient formula follows from Frobenius \(S(z)^p=S(z^p)\) (checked
  algebraically; the polynomial identity \(S^* S^{*(p-1)}=S^*(z^p)\) and
  the coefficient formula agree with brute force in all toy cases).
- **Cartier formula indices.** With
  \(\Lambda_r(\sum c_nz^n)=\sum_k c_{pk+r}z^k\), for \(p>d_i\) and
  \(r_i=p-d_i\),
  \[
  [z^{d(p-1)-p\alpha}]G=[z^{d-1-\alpha}]\Lambda_{p-d}(G)
  \]
  is correct componentwise:
  \(p(d_i-1-\alpha_i)+(p-d_i)=d_i(p-1)-p\alpha_i\).
  \(\Lambda_r(N/H)=\Lambda_r(NH^{p-1})/H\) is correct for
  \(H\in\mathbb F_p[z]\) and \(H(0)\neq0\); the terms \(\alpha_i=d_i\) in
  the sum vanish as negative-exponent coefficients when \(G\) is a formal
  power series. No index error found.
- **Ambient state and box dimensions.** For proper \(N/H_T\) with
  \(\deg_{z_i}N<\delta_i=\deg_{z_i}H_T\), \(U=\Lambda_r(NH_T^{p-1})\) has
  \(\deg_{z_i}U\le\delta_i-1\) because
  \(\deg_{z_i}(NH_T^{p-1})<p\delta_i\). Thus
  \(V_{H_T}=\{N:\deg_{z_i}N<\delta_i\}\) is invariant under the \(p^m\)
  sections, with \(\dim V_{H_T}=\prod_i\delta_i\asymp(B+d_1)\cdots(B+d_m)\)
  (and \(\sim B^m\) for \(B\gg d_i\)). The dense polynomial
  \(H_T^{p-1}\) lies in the box \(\prod_i((p-1)\delta_i+1)\asymp p^mB^m\).
  At \(B=n^{1/6}\sim p^{1/6}\) (so \(p\sim n\sim B^6\)), \(D_{\rm state}=n^{m/6}\)
  and \(V_{\rm dense}=n^{7m/6}\) (m=2: \(n^{1/3},n^{7/3}\); m=3:
  \(n^{1/2},n^{7/2}\); m=5: \(n^{5/6},n^{35/6}\); m=6: \(n,n^7\)). Budget
  comparison \(B^m\gg B^{o(1)},B^{1+o(1)}\) is correct.
- **Univariate Bostan–Mori qualification.** The rational coefficient for
  \(m=1\) can indeed be extracted in \(\widetilde O(B\log p)\) field
  operations with denominator degree \(B+d\) independent of \(p\), so a
  universal \(\Theta(p)\) lower bound is false. (Caveat in §2 below.)
- **Sign-halving degree.** Multiplying \(H\) by all \(2^m-1\) nonzero sign
  variants makes the product even in every variable; in \(w_i=z_i^2\) the
  multidegree is \(2^{m-1}\delta_i\), so each parity-halving step multiplies
  per-variable degree by \(2^{m-1}\), and \(\sim\log_2p\) steps give
  \(\sim p^{m-1}\delta_i\) generically (no leading-term cancellation for odd
  \(p\)). Toy first step \([3,3]\to[6,6]\) verified.
- **Mod-\(p\) examples.** Re-ran both: \(p=11,m=2,A=\mathbb F_{11},T=0\)
  has exact zeros \(12\), residue \(1\), difference \(11>0\) a multiple of
  \(p\); \(p=5,m=3,A=\{1,2,3,4\},T=1\) has exact zeros \(10\equiv0\pmod5\),
  \(10=2p\), so residue \(0\) cannot distinguish \(10\) zeros from none.
- **Toy reproduction.** Re-ran `char_p_coeff_toy.py`: 8.25 s (captured
  output says 9.22 s; doc says ~9.4 s; only the runtime line differs).
  Output matches the document table exactly: all 15 section cases have
  `ok=True`, T101 identity 3/3 for m=2 and 3/3 for m=3 (6/6), signed-sum
  targets \(x=2,63\) each `zeros=2`, polynomial identity True (9 terms),
  sign-halving `[3,3] -> [6,6]`, and all box/`Hpow_terms`/rank/orbit values
  match. I also independently checked the section residues for several
  cases and the top coefficient \(S_T^*(0)=1\) for synthetic \(S_3,S_4\)
  across \(p=5,\dots,17\), all tested \(T\).
- **No \(O(n^{1/3})\) claim.** The text consistently disclaims such an
  algorithm/mechanism and only lists \(O(B^2)=n^{1/3+o(1)}\) as a target
  preprocessing budget.

---

## 2. Errors, omissions, and overclaims to correct

1. **"State dimension \(\Theta_m(B^m)\)" / "state space (proved)" is only
   an ambient upper bound, not a proved lower bound.** What is proved is
   \(\dim V_{H_T}=\prod_i(\deg Q_A+d_i)\) for the fixed-denominator
   rational representation. Reachable orbit dimension is not shown equal to
   this; Section 6 correctly calls it open, but the Verdict bullet and
   "unavoidable ambient state bound" phrasing read stronger than proved.
   Rephrase as "invariant ambient numerator space of dimension
   \(\prod_i\delta_i\) (proved upper bound); no smaller invariant subspace
   found in tiny tests; reachable dimension is empirical/open." Also
   \(\prod_i(B+d_i)\), not \(B^m\), is the exact toy state dimension.

2. **Misreported m=3 span fractions / cap by \(p^m\).** In the toy,
   \(m=3,B=1\) has \(D_{\rm state}=125\) while \(B^m=1\); \(m=3,B=2\) has
   \(D_{\rm state}=216\) while \(B^m=8\). The one-step ranks at \(m=3,B=2\)
   are \(125,91,119\) out of **216** states (58%, 42%, 55%), not "125 of
   125 states"; 125 is only the number of sections \(p^m=125\), which caps
   `rank1` whenever \(p^m<D_{\rm state}\). The claim "substantial fraction
   of the full \(B^m\) state space" is wrong at these toy sizes. Orbit spans
   were computed for only three m=2 rows (p=7,11,13: 16,12,14 of 16), not
   p=5 or p=17 and not m=3, so "reachable spans 12–16 of 16" should be
   labelled as those three selected rows. The "no small invariant subspace"
   conclusion is empirical and weakened where \(p^m<D_{\rm state}\).

3. **Missing non-vanishing condition \(H_T(0)=S_T^*(0)\neq0\).** The
   power-series Cartier expansion \(\Lambda_r(N/H_T)\) and the boxed
   coefficient formula require \(H_T(0)\neq0\) (equivalently the top
   \(x_1^{d_1}\cdots x_m^{d_m}\) coefficient of \(S_T\) nonzero mod \(p\));
   the toy's `pow_star_pminus1` explicitly raises if `c0==0`. For synthetic
   \(S_3,S_4\) with \(a=b=1\), \(S_T^*(0)=1\) in all tested cases (and
   symbolically for \(S_3,S_4\)), so the tests are valid, but the general
   statement in §1.1–1.2 omits this hypothesis. If the coefficient vanishes
   mod \(p\), one must use actual degrees/shift or a Laurent-series
   treatment. Also the case \(p\le d_i\) ("more base-\(p\) digits/sections")
   is asserted but neither proved nor exercised (all toy cases have
   \(p>d_i\): \(d=2\) or \(4\), \(p\ge5\)).

4. **Resultant "exact count" claim is unsupported / overstated.** The
   cited `INCONSISTENCY_CERTIFICATES_OPTION.md` uses product-tree/resultant
   elimination for the norm/zero-detection baseline: \(R=\prod_{a\in A}
   F(\cdots,a)\) has output size \(\Theta_m(B^{m-1})\), so computing it
   costs \(\widetilde O(B^{m-1})\) field operations independent of \(p\)
   (true as a **decision/norm** baseline). A raw resultant/product detects
   whether a projection point has *at least one* root; it does not directly
   give exact pair/tuple counts when multiplicities or multiple roots over
   \(A\) occur. For \(m=2\), exact counting can be repaired in
   \(\widetilde O(B)\) by squarefree parts/root multiplicities/gcd with
   \(G_A\), not by the "ordinary resultant" alone; for \(m\ge3\), the claim
   "computes the exact count in \(\widetilde O(B^{m-1})\)" is not proved in
   the cited source (only zero/nonzero norm is). Qualify as decision/norm,
   or supply the multiplicity-counting argument separately. The complexity
   and \(p\)-independence for the product-tree polynomial itself are fine.

5. **Bostan–Mori numerator nuance.** The rational function for \(m=1\) has
   numerator \(P_A(z)S^*(z^p)\) of degree \(\sim pB\) (well \(\sim pd+B\)),
   not degree \(<B+d\). Standard BM keeping \(\deg P<\deg Q\) costs
   \(\widetilde O(B\log p)\) only after reducing the numerator modulo
   \(H_T\) (e.g. compute \(z^p\bmod H_T\) by binary powering; this is
   \(\widetilde O(B\log p)\) since \(S^*\) has constant degree) and
   requires \(H_T(0)\neq0\) (or a shift). Without this reduction, naive BM
   on the unreduced numerator pays an extra \(\sim p\) factor. The conclusion
   (no universal \(\Theta(p)\) lower bound) stands; add the reduction
   condition to be precise.

6. **"For \(m\ge2\) ... at least \(p^{m-1}\)-degree growth (and worse dense
   box volume)."** For the stated naive sign-halving product this degree
   growth is an exact generic statement for that route (not a lower bound
   for all multivariate coefficient extractors; the document's Open section
   correctly says the general lower bound is unknown, so "at least" should
   be explicitly route-scoped). "Worse dense box volume" holds for
   \(m\ge3\), where the halved box is \(\sim p^{m(m-1)}B^m\) vs direct
   \(\sim p^mB^m\); at \(m=2\) the final box scale \((pB)^2=p^2B^2\) equals
   the direct box scale, not worse. Also direct Frobenius numerator scale is
   \(p^mB^m\), not merely \(p^m\).

7. **Toy observations wording.** `Hpow_terms`/box ratios are ~0.79–0.94 in
   the tiny table, so "nearly full box" and "grows like \(p^m\)" are
   empirical tiny-\(p\) observations, not proofs of full support; the
   document mostly labels this empirical in §6, but the Verdict/§3 wording
   should retain the qualifier. "Subgroup sparsity barely changes rank" is
   true for the explicitly cited p=13,B=3 pair (rank 25 both; terms 3151 vs
   3427), but not general in the table: m=3,p=5,B=2 interval rank 125 vs
   subgroup 91, and contains-0 drops Dstate to 9 and rank to 8/9; scope the
   statement to the cited comparison. The claim that the dense transition
   is \(\Theta(p^mB^m)\) is also a box/dense-construction upper bound, not
   a universal lower bound on sparse storage/transition cost; §2.2/§6 mostly
   qualify this as "for the explicit construction," which should be kept in
   the Verdict.

8. **Minor edge cases not covered.** If \(p\mid B\) (e.g. \(A=\mathbb F_p\),
   \(B=p\)) then \(W_A(0)=B\equiv0\pmod p\) and \(P_A\) can drop degree;
   rational identities remain valid with \(Q_A(0)=1\), but the toy section
   tests never include \(B\ge p\) (Caveat1 only uses brute-force
   `eval_grid`). Not a counterexample to the identities, just outside the
   tested section-code domain.

---

## 3. Proved vs empirical vs open (document assessment)

- **Proved/algebraically exact:** zero-indicator congruence; \(W_A\) and
  reversal; coefficient formula; Cartier identity and index relation for
  \(p>d_i\) with the non-vanishing condition; invariance of
  \(V_{H_T}\) and its dimension \(\prod_i\delta_i\) as an upper bound; box
  volume formula; univariate BM complexity (with numerator reduction);
  sign-halving degree multiplier \(2^{m-1}\); mod-\(p\) ambiguity; toy
  algebra/output agreement.
- **Empirical only:** near-full \(H_T^{p-1}\) support and ~\(p^m\) scaling;
  large one-step ranks/orbit sizes and absence of small invariant subspace;
  all reported span comparisons and target/field fluctuations; toy timing.
- **Not proved / open (correctly mostly stated in §6, but overclaimed in
  spots):** reachable orbit dimension \(=\prod_i\delta_i\) generically;
  any \(\Omega(B^m)\) or \(\Omega(p^mB^m)\) lower bound for arbitrary
  algorithms; sublinear-in-\(p\), sub-\(B^m\) coefficient extraction for
  \(m\ge3\); a compressed Cartier module with cheap constructible transition;
  exact-count interpretation of the resultant baseline for \(m\ge3\).

**Recommendation:** keep the option's negative verdict, but downgrade
"state dimension \(\Theta(B^m)\)" to "ambient invariant numerator space
dimension \(\prod_i(\deg Q+d_i)\)", correct the m=3 span denominators
(/216 and p^m cap), state \(S_T^*(0)\neq0\), qualify the resultant line as
decision/norm (or give the multiplicity-counting argument), add the BM
numerator-reduction caveat, and scope "worse box" to \(m\ge3\). These are
wording/qualification fixes; no formula or toy-output error was found.
