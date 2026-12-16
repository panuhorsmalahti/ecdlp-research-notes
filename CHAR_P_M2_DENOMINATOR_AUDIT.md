# Adversarial audit: `CHAR_P_M2_DENOMINATOR_PROOF.md`

**Scope.** Read-only audit of `CHAR_P_M2_DENOMINATOR_PROOF.md`,
`char_p_m2_denom.py`, `char_p_m2_denom_output.txt`. Re-ran the script;
independent symbolic checks (sympy) and a separate modular-polynomial
implementation. Only this audit file was created in the repository.
No existing file was edited.

**Bottom line.** For the stated target exponent range
\(p\ge 5\), \(n\in\{p-2,2p-2\}\), the classification, recurrence indexing,
square-factor factorizations, point-evaluation lemma, \(T=0\) polynomial
degrees, and pole orders are **correct as algebra**, and the main
order-level conclusion (smooth-curve \(h_n\) degree \(\Theta(p)\); no
sublinear-in-\(p\) degree from \(h_n\); no \(O(n^{1/3})\) claim) is sound.
The re-run matches the recorded output exactly except the runtime line
(recorded 4.85 s; rerun 4.51 s internal / 4.55 s wall); the 7992/728/7264
counts are confirmed and all 7992 target cases pass an independent check
including exact reduced denominator forms (up to scalar), numerator
degrees, and leading coefficients. The corrections below concern an
overbroad \(n\ge1\) scope statement, one omitted collision subcase, and
several grid/partial-fraction precision points; none changes the
\(\Theta(p)\) target conclusion. No algebra error was found in the
target-case formulas.

---

## 1. Verified correct

- **Coefficients.** From
  \(S_T^*=z_1^2z_2^2S_T(1/z_1,1/z_2)\),
  \(c_0=(1-Tz_2)^2\),
  \(c_1=-2T+(-2T^2-2a)z_2+(-2aT-4b)z_2^2\),
  \(c_2=T^2+(-2aT-4b)z_2+(a^2-4bT)z_2^2\), all checked symbolically
  against `sstar_terms`.
- **Recurrence indexing.** \([z_1^n]1/(c_0+c_1z_1+c_2z_1^2)\) gives
  \(c_0h_n+c_1h_{n-1}+c_2h_{n-2}=0\) with \(h_{-1}=0\), hence
  \(h_n=u_n/c_0^{n+1}\), \(u_0=1\), \(u_1=-c_1\),
  \(u_n=-c_1u_{n-1}-c_0c_2u_{n-2}\) for \(n\ge2\); \(\deg u_n\le2n\).
  This matches the script's loop starting from \(u_{-1}=0,u_0=1\).
- **Point lemma.** \(c_1(1/T)=-4f(T)/T^2\) and \(c_0(1/T)=0\) give
  \(u_n(1/T)=(4f(T)/T^2)^n\). For \(T\ne0,f(T)\ne0\) this is nonzero,
  so \(1-Tz_2\nmid u_n\) and the reduced denominator is exactly
  \((1-Tz_2)^{2(n+1)}\), degree \(2(n+1)\), pole order \(2(n+1)\) at
  \(1/T\). (Fermat is not needed for nonvanishing, only field
  arithmetic.)
- **Square factorization at \(f(T)=0\).** With \(b=-T^3-aT\),
  \(S_T^*=L^2\), \(L=Az_1+B\), \(A=T+(2T^2+a)z_2\), \(B=Tz_2-1\);
  all three coefficients checked. \(A(1/T)=f'(T)/T\). Closed form
  \(h_n=(-1)^n(n+1)A^n/B^{n+2}\) and
  \(u_n=(-1)^n(n+1)(AB)^n\) are correct. For \(f'(T)\ne0\),
  \(\gcd(A,B)=1\), giving reduced denominator \(B^{n+2}\) degree \(n+2\)
  (numerator degree \(n\), or \(0\) when \(2T^2+a=0\)). For
  \(f'=T=0\): \(a=-3T^2,b=2T^3,\operatorname{disc}=0\), \(A=-TB\),
  \(S^*=(1-Tz_1)^2(1-Tz_2)^2\), and
  \(h_n=(n+1)T^n/(1-Tz_2)^2\), degree \(2\), for target \(n\).
- **\(T=0\).** \(c_0=1,c_1=-2az_2-4bz_2^2,c_2=a^2z_2^2-4bz_2\).
  For \(b\ne0\), induction gives \(\deg h_n=2n\) and
  \(\operatorname{lc}(h_n)=(4b)^n\ne0\), all \(a\) (including singular
  curves with \(b\ne0\)). For \(b=0,a\ne0\),
  \(S^*=(1-az_1z_2)^2\) and \(h_n=(n+1)a^nz_2^n\), degree \(n\) for
  \(n+1\ne0\). For \(a=b=0\), \(h_n=0\) for \(n\ge1\), \(h_0=1\).
- **Target \(n=p-2,2p-2\) table.** \(n+1\equiv-1\pmod p\), so every
  smooth-curve \(T\) falls into exactly one of: generic \(T\ne0,f\ne0\)
  (den \(2(n+1)\)), simple 2-torsion \(T\ne0,f=0,f'\ne0\) (den \(n+2\)),
  or \(T=0,b\ne0\) (poly deg \(2n\)) / \(T=0,b=0,a\ne0\) (poly deg \(n\)).
  Rational degree is \(\Theta(p)\) in every smooth case; the only
  degree-2 collapse is the singular double-root \(T\ne0\) case
  (\(a=b=0\) gives the zero function, not degree 2). Example
  \(a=b=1\) has discriminant \(31\), smooth at \(p=5,7,11,13\) and
  singular at \(p=31\).
- **Grid algebra, in its intended sense.** For
  \(W_A(z)=P_A/Q_A=\mathbf1_{0\in A}+\sum_{a\in A^*}1/(1-az)\):
  \(a=0\) is not a grid pole; nonzero grid poles \(1/a\) are distinct;
  \(a^{p-2}=a^{-1}\), \(a^{2p-2}=1\);
  \(D_A(z_2)=\prod_{a\in A^*}S_T^*(1/a,z_2)\) has degree
  \(\le2|A^*|\) when all factors are nonzero
  (\(2B\) if \(0\notin A\), \(2(B-1)\) if \(0\in A\)).
  \(S^*(1/a,1/T)=(1/a)(c_1(1/T)+c_2(1/T)/a)\).
  \(W_A(0)=|A|\ne0\) for \(0<|A|<p\). For \(A=\mathbb F_p\),
  \(Q_A=1-z^{p-1}\), \(P_A=-z^{p-1}\),
  \(W_A=-z^{p-1}/(1-z^{p-1})\) (verified), and
  \([z_1^{2p-2}]W_A/S^*=-h_{p-1}-h_0\); generically \(h_{p-1}\) has
  reduced denominator degree \(2p\), while at \(f(T)=0\) it vanishes
  because \(n+1=p\). This is outside the \(B\ll p\) regime.
- **Output and checks.** Recorded output is UTF-16LE; decoded and compared.
  Counts: \(250+686+2662+4394=7992\) denominator cases, 0 mismatches;
  \(50+98+242+338=728\) closed-form checks, 0 bad;
  \(200+588+2420+4056=7264\) point-lemma checks, 0 bad. The \(p=13\)
  category split \(3744/288/24/312/24/2\) matches the counting formulas.
  Prior table rows, special rows, and both grid examples match the text.
  My independent implementation (separate polynomial arithmetic) also
  passed all 7992 target cases for exact reduced denominator form up to
  a unit, numerator degrees, leading coefficient \((4b)^n\), and the
  closed form; special-row numbers and the grid examples reproduced.

---

## 2. Errors, corrections, and missing cases

1. **The table's "\(p\ge5,n\ge1\)" scope is too broad for the two
   \(T\ne0,f(T)=0\) rows (and the \(T=0,b=0,a\ne0\) pole statement).**
   When \(n+1\equiv0\pmod p\), the closed form has the scalar
   \(n+1=0\), so \(h_n\equiv0\) and the reduced denominator is \(1\),
   degree \(0\), not \(n+2\) or \(2\). Counterexamples:
   \(p=5,a=2,b=2,T=1\) (double root), \(n=4=p-1\): reduced pair
   \((0,1)\), not degree \(2\);
   \(p=5,a=0,b=1,T=4\) (simple 2-torsion, since \(f(4)=0,f'(4)=3\)),
   \(n=4\): reduced pair \((0,1)\), not degree \(6\).
   The text notes this parenthetically in §2.2, but the verdict table
   heading and §6 "proved ... table for \(p\ge5,n\ge1\)" are strictly
   false without adding \(n+1\ne0\) to the simple-2-torsion and
   double-root rows (or restricting the table to target \(n\)). For the
   target \(n\in\{p-2,2p-2\}\), \(n+1\equiv-1\ne0\), so no target case is
   affected. The \(T=0,b=0,a\ne0\) row correctly qualifies degree \(n\)
   by \(n+1\ne0\), but its "pole at infinity order \(n\)" also becomes
   "zero function" at \(n+1=0\).

2. **Missing collision subcase \(f(T)=0\) in the \(z_2=1/T\) grid
   analysis (§4, and the corresponding verdict bullet).** The displayed
   formula and "at most one nonzero \(a\)" statement assume
   \(c_1(1/T)\ne0\), i.e. \(f(T)\ne0\). If \(f(T)=0\) (and \(T\ne0\)),
   \(c_1(1/T)=0\), \(c_2(1/T)=(f'(T)/T)^2\), and
   \(S^*(1/a,1/T)=(f'(T)/T)^2/a^2\). Thus:
   - simple 2-torsion: no nonzero grid factor vanishes at \(z_2=1/T\);
   - double root: **every** \(a\in\mathbb F_p^*\) has
     \(S^*(1/a,z_2)=(1-T/a)^2(1-Tz_2)^2\), so every grid factor shares
     \((1-Tz_2)^2\) with \(h_n\)'s denominator and
     \(D_A\) contains \((1-Tz_2)^{2|A^*|}\).

   This is still only \(O(B)\) multiplicity/common-factor bookkeeping and
   does not change the order conclusion, but the proof should state the
   \(c_1(1/T)=0\) branch. Also note the \(T=0\) case has no \(1/T\);
   grid factors can still collide at other finite \(z_2\) (e.g.
   \(b=0\): \(S^*(1/a,z_2)=(1-a_{\rm curve}z_2/a)^2\), vanishing at
   \(z_2=a/a_{\rm curve}\)), again within the \(2|A^*|\) degree bound.

3. **Precision: "\(a=0\) contributes exactly \(h_n(z_2)\)" is true only
   before the \(S_T^*(z_1^p,z_2^p)\) convolution, not for the displayed
   \(\Sigma_T\) coefficient.** For \([z_1^n]\,W_A(z_1)/S_T^*(z_1,z_2)\),
   the a=0 summand \(1\) contributes exactly \(h_n(z_2)\). In the actual
   formula with numerator \(S_T^*(z_1^p,z_2^p)\), coefficient
   \([z_1^{2p-2}]\) from the a=0 term is
   \[
   c_0(z_2^p)\,h_{2p-2}(z_2)+c_1(z_2^p)\,h_{p-2}(z_2)
   \]
   (only \(\alpha_1=0,1\) contribute), before multiplying by
   \(W_A(z_2)\) and extracting \(z_2^{2p-2}\). It is still curve-type,
   with no grid pole. For \(T\ne0,f(T)\ne0\), at \(z_2=1/T\) both terms
   have pole order \(2p-2\), with leading coefficients
   \(1\) and \((c_1(1/T))(4f/T^2)^{p-2}=-1\), so the leading polar term
   cancels (order drops by at least one; degree remains \(\Theta(p)\)).
   Thus "exactly \(h_n\)" should be stated for the un-convolved
   coefficient, or replaced by the displayed two-term expression.

   Relatedly, the displayed grid principal part
   \(\frac1{1-az_1}\frac1{S_T^*(1/a,z_2)}\) is the principal part of
   \(W_A/S_T^*\), not of the full integrand
   \(W_A S_T^*(z_1^p,z_2^p)/S_T^*\): the full integrand's grid residue
   carries \(S_T^*(1/a,z_2^p)\) and the full rational function in \(z_1\)
   also has a polynomial part at infinity (numerator degree \(2p\)).
   The later \(\alpha_1\)-convolution argument on the formal series of
   the proper fraction \(W_A/S_T^*\) is valid, but the text should say
   explicitly that the partial-fraction step is applied to
   \(W_A/S_T^*\) before convolution.

4. **\(Q_A\)-factors in the curve part, and the constant-branch claim.**
   In the curve partial-fraction terms the weight is
   \(W_A(\lambda)=P_A(\lambda)/Q_A(\lambda)\); its norm over the two
   \(z_1\)-roots satisfies
   \[
   Q_A(\lambda_1)Q_A(\lambda_2)
   =\Big(\prod_{a\in A^*}a^2\Big)\,
     \frac{D_A(z_2)}{c_2(z_2)^{|A^*|}},
   \qquad D_A=\prod_{a\in A^*}S_T^*(1/a,z_2),
   \]
   so the \(O(B)\)-degree \(D_A\) factor also appears in the curve part,
   not only in the \(z_1\)-grid-pole terms. The total curve contribution
   therefore has degree \(\Theta(p+B)\), not exactly the denominator
   degree of \(h_n\) alone; this matches the earlier audit correction and
   does not alter the \(\tilde O(p+B)\) upper bound. Also \(W_A(z_2)\)
   contributes its own \(Q_A(z_2)\) denominator of degree \(O(B)\).

   The claim that \(P_A(\lambda)\equiv0\) on a curve branch forces a
   constant linear factor of \(S^*\) and hence "the zero-polynomial
   collision above" needs two qualifications. For this \(S_T^*\)
   (\(p\ge5\)) the only constant-root case is the singular double root
   \(T\ne0\), with constant root \(\lambda=1/T\); a constant irreducible
   quadratic factor cannot occur (if \(c_0,c_1,c_2\) were proportional,
   comparison forces \(a=-3T^2,b=2T^3\), where \(S^*\) already splits as
   \((1-Tz_1)^2\)). But \(P_A(1/T)\) can vanish even when
   \(1/T\notin A\) (e.g. \(p=5\), double root \(a=2,b=2,T=1\), and
   \(A=\{3,4\}\): \(W_A(1)=0\)), cancelling the curve branch without a
   grid zero-polynomial collision. This is again confined to the
   singular double-root case, where the curve part is only degree 2 and
   the grid part is \(O(B)\), so the smooth-curve \(\Theta(p)\) conclusion
   is unchanged. A one-line justification that nonconstant branches
   cannot satisfy \(P_A(\lambda)\equiv0\) (since \(P_A\ne0\) has
   coefficients in \(\mathbb F_p\), making \(\lambda\) algebraic over
   \(\mathbb F_p\), hence constant) would close the proof gap.

5. **Minor script/comment issue.** `char_p_m2_denom.py` line 180 says
   "single point at \((a,b,T)=(2,2,2)\) mod 7" for the zero-polynomial
   collision. That is one example, not a unique point: at \(p=7\) there
   are \(p-1=6\) such collisions, namely for every \(T\in\mathbb F_7^*\)
   the double-root curve \(a=-3T^2,\ b=2T^3\) with grid \(a_{\rm grid}=T\);
   \((2,2,2)\) is the \(T=2\) member. Enumeration at
   \(p=5,7,11,13\) gives exactly \(p-1\) collisions in each case, all of
   this form. The document itself only calls it an example, so this is a
   comment/terminology correction; the output line remains correct.

6. **Empirical-check scope.** The exhaustive loop tests only the reduced
   denominator **degree** (plus the closed-form \(u_n\) and point-lemma
   identities); numerator degrees, leading coefficients, and pole orders
   are not exhaustively tested there, only in selected special rows.
   The document's "0 denominator-classification mismatches" is accurate,
   and the numerator/leading-coefficient claims are proved in the text;
   my independent check additionally verified numerator degrees, the
   \((4b)^n\) leading coefficient, and exact reduced denominator forms
   for all 7992 target cases. The tiny checks remain computational
   verification, not proof, as §6 correctly labels them.

---

## 3. Summary assessment

| Item | Audit result |
|---|---|
| \(c_0,c_1,c_2\), recurrence \(u_n\), point lemma, closed form at \(f(T)=0\), square factorizations | Correct (sympy + independent modular check) |
| Classification for \(p\ge5\), \(n=p-2,2p-2\) | Correct for all six cases, including numerator degrees and pole orders |
| Table stated for all \(n\ge1\) | Overbroad at \(n\equiv-1\pmod p\) for the \(T\ne0,f=0\) rows: \(h_n=0\), denominator degree 0 |
| \(T=0\) degrees/leading coefficient, singular double root, disc \(=0\) | Correct; \(a=b=0\) gives zero function for \(n\ge1\) |
| Grid \(a=0\), distinct grid poles, exponent collapse, \(D_A\) degree, subgroups, \(A=\mathbb F_p\) formula | Structurally correct; grid principal-part/convex wording needs clarification |
| Grid collisions | \(f(T)\ne0\) formula correct; \(f(T)=0\) branch omitted (all grid factors collide at double root, none at simple 2-torsion) |
| \(Q_A\)/curve-part factors, constant-branch cancellation | \(O(B)\) factors also enter curve part; singular double-root \(A\) can cancel curve branch without grid zero collision; order conclusion unchanged |
| Output/re-run: 7992, 728, 7264 | Confirmed, 0 mismatches; rerun text identical except runtime (4.51/4.55 s vs recorded 4.85 s) |
| Proved vs empirical vs open; no unconditional lower bound; no \(O(n^{1/3})\) claim | Labels sound after the scope fixes; disclaimers explicit and consistent |

**Recommendation.** Keep the target-case classification and the
order-level negative conclusion. Fix the \(n\ge1\) table qualification,
add the \(f(T)=0\) grid-collision branch and the \(a=0\)/partial-fraction
nuance, and add the \(Q_A\)-factor/constant-branch qualifications. The
smooth-curve result—\(h_n\) has rational degree \(\Theta(p)\) at the
target exponents, with only the singular double-root case collapsing to
degree 2—remains valid, and no \(O(n^{1/3})\) algorithm or unconditional
lower bound is claimed or implied.
