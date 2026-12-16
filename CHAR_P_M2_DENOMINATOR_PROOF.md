# Exact reduced denominator and pole structure of \(h_n(z_2)\) for \(m=2\)

**Status:** theory follow-up to `CHAR_P_M2_SECTION_AUDIT.md` (15 Dec 2026).
No existing file was modified. Companion tiny exact script/output:
`char_p_m2_denom.py` / `char_p_m2_denom_output.txt` (deterministic,
runtime ~4.9 s, exact mod \(p\), \(p=5,7,11,13\), all \(a,b,T\)).
Scope: \(p\ge5\), ordinary prime field, \(m=2\), synthetic Semaev \(S_3\) on
\(y^2=x^3+ax+b\), \(f(T)=T^3+aT+b\), \(f'(T)=3T^2+a\). **No DLP algorithm,
no unconditional lower bound, and no \(O(n^{1/3})\) claim is made or implied.**

---

## Verdict

1. **The empirical denominator equality is now proved, and the audit's
   \(T=0\) exception is only one case of a complete elementary
   classification.** Write
   \[
   S_T^*(z_1,z_2)=c_0(z_2)+c_1(z_2)z_1+c_2(z_2)z_1^2,
   \]
   so \(c_0(z_2)=S_T^*(0,z_2)=(1-Tz_2)^2\). For
   \[
   h_n(z_2)=[z_1^n]\,\frac1{S_T^*(z_1,z_2)}
          =\frac{u_n(z_2)}{(1-Tz_2)^{2(n+1)}},
   \qquad
   u_n=-c_1u_{n-1}-c_0c_2u_{n-2},\quad u_0=1,\quad u_1=-c_1,
   \]
   the reduced denominator is a pure power of \(1-Tz_2\) when \(T\ne0\)
   (and equals \(1\) when \(T=0\)). The exact reduced denominator degree for
   \(p\ge5\), \(n\ge1\), is:

   | case | exact reduced denominator degree | exact form / pole order |
   |---|---|---|
   | \(T\ne0,\ f(T)\ne0\) | \(2(n+1)=\Theta(p)\) | \((1-Tz_2)^{2(n+1)}\), pole order \(2(n+1)\) at \(z_2=1/T\); \(u_n(1/T)=(4f(T)/T^2)^n\ne0\) |
   | \(T\ne0,\ f(T)=0,\ f'(T)\ne0\) (simple 2-torsion) | \(n+2=\Theta(p)\) | \(h_n=(-1)^n(n+1)A^n/B^{n+2}\), \(A=T+(2T^2+a)z_2\), \(B=Tz_2-1\); pole order \(n+2\) at \(1/T\) |
   | \(T\ne0,\ f(T)=f'(T)=0\) (double root, singular curve) | \(2\) | \(h_n=(n+1)T^n/(1-Tz_2)^2\); pole order \(2\) at \(1/T\) |
   | \(T=0,\ b=f(0)\ne0\) | \(0\) (denominator is \(1\)) | \(h_n\in\mathbb F_p[z_2]\) has exact degree \(2n\), leading coeff. \((4b)^n\); pole at \(\infty\) only, order \(2n\) |
   | \(T=0,\ b=0,\ a\ne0\) (simple 2-torsion at \(0\)) | \(0\) (denominator is \(1\)) | \(h_n=(n+1)a^n z_2^n\); degree \(n\) for \(n+1\ne0\); pole at \(\infty\) order \(n\) |
   | \(T=0,\ a=b=0\) (triple root/degenerate) | \(0\) (zero function for \(n\ge1\)) | \(h_n=0\) for \(n\ge1\), \(h_0=1\) |

   For the target exponents \(n=p-2\) and \(n=2p-2\), the scalar
   \(n+1\equiv-1\pmod p\) never vanishes. Thus on every smooth curve
   (\(\operatorname{disc}=4a^3+27b^2\ne0\)), every \(T\) has
   \(h_n\) rational degree \(\Theta(p)\): denominator degree
   \(2(n+1)\), \(n+2\), or \(0\) (with numerator degree \(2n\) or \(n\)).
   None of these cases gives sublinear-in-\(p\) degree for \(h_n\).

2. **Only a singular curve at its double-root \(T\) collapses \(h_n\) to
   degree \(2\).** If \(f(T)=f'(T)=0\) and \(T\ne0\), then
   \(a=-3T^2\), \(b=2T^3\), \(\operatorname{disc}=0\), and
   \(S_T^*=(1-Tz_1)^2(1-Tz_2)^2\), so
   \(h_n=(n+1)T^n/(1-Tz_2)^2\). This requires discriminant \(0\); for a
   fixed nonsingular curve it never occurs (e.g. \(a=b=1\) is smooth for
   \(p=5,7,11,13\), singular only at \(p=31\)). It is not a route for the
   elliptic-curve setting.

3. **\(T=0\) is fully resolved, not just an exception.** At \(T=0\),
   \(c_0=1\) and \(h_n\) is a polynomial; for \(b\ne0\) its degree is
   exactly \(2n\ne0\) (all \(a\), even on singular curves with \(b\ne0\)),
   with exact leading coefficient \((4b)^n\). At \(T=0,b=0,a\ne0\)
   (smooth \(j=1728\) curve, \(2\)-torsion x-coordinate \(0\)),
   \(S^*=(1-az_1z_2)^2\) and \(h_n=(n+1)a^nz_2^n\) has degree \(n\).
   So the \(T=0\) obstruction is numerator degree/infinity pole, still
   \(\Theta(p)\), as the audit suspected.

4. **\(A\) does not enter \(h_n\) at all; grid/\(a=0\) issues are
   separate and do not reduce the \(p\)-linear \(h_n\) obstruction.**
   In \(W_A(z)=P_A/Q_A=\sum_{a\in A}1/(1-az)\):
   - \(a=0\in A\) is **not** a grid pole; its summand is the constant \(1\)
     and contributes exactly \(h_n(z_2)\) (curve-type).
   - For \(a\in A^*\), grid poles \(z_1=1/a\) are distinct, exponents
     \(a^n\) collapse mod \(p\) for \(n=p-2,2p-2\) (values
     \(a^{-1},1\)), and the grid common denominator has degree
     \(\le2|A^*|\le2B\) (degree \(\le2(B-1)\) if \(0\in A\)), provided
     \(S^*(1/a,z_2)\not\equiv0\).
   - If \(S^*(1/a,z_2)\equiv0\) in \(\mathbb F_p[z_2]\), the grid pole
     collides with a factor of \(S^*\) (multiple pole; example
     \(p=7,a=b=T=2\)). If \(S^*(1/a,1/T)=0\) for a particular nonzero
     \(a\), the grid factor shares the root \(z_2=1/T\) with \(h_n\)'s
     denominator (e.g. \(p=13,a=b=T=1\) gives \(a=8\)); this adds
     multiplicity/common-factor bookkeeping but only \(O(B)\) grid degree.
   - Proper subsets/subgroups have \(0<|A|<p\), so
     \(W_A(0)=|A|\not\equiv0\pmod p\): no leading constant vanishing at
     \(\lambda=0\). Subgroup sparsity affects supports only, not \(h_n\).
     The extreme \(A=\mathbb F_p\) (size \(p\), outside the \(B\ll p\)
     target regime) has \(W_A(z)=-z^{p-1}/(1-z^{p-1})\) and extra special
     cancellations at 2-torsion, but still no target-budget sublinear route.

5. **Proved vs empirical vs open.** The classification table, recurrence,
   closed form at \(f(T)=0\), point lemma, \(T=0\) degree proof, and the
   grid/\(a=0\) algebra are **proved exactly**. The exhaustive tiny checks
   below are **computational verification**, not proof. What remains
   **open** is only the broader complexity picture: no unconditional lower
   bound rules out some other algorithm for the scalar count, and a full
   cancellation classification of the entire target-specific
   \(\Sigma_T\) linear combination (including \(W_A(\lambda)\),
   \(W_A(z_2)\), and \(S_T^*(z_1^p,z_2^p)\)) for every \(A,T\) is not
   claimed. The char-\(p\) section/partial-fraction order-level conclusion
   is unchanged: the curve reciprocal part costs \(\Theta(p)\) rational
   degree, so the partial-fraction extraction is \(\widetilde O(p+B)\)
   (fast arithmetic), still linear in \(p\); the \(p\)-independent
   \(\widetilde O(B)\) resultant decision remains the best \(m=2\)
   scalar baseline. **No \(O(n^{1/3})\) algorithm is claimed or implied.**

---

## 1. Exact coefficient formulas and recurrence

From
\[
S_T(x,y)=(x-y)^2T^2-2\big((x+y)(xy+a)+2b\big)T+(xy-a)^2-4b(x+y)
\]
and \(S_T^*(z_1,z_2)=z_1^2z_2^2S_T(1/z_1,1/z_2)\):
\[
\begin{aligned}
c_0(z_2)&=(1-Tz_2)^2,\\
c_1(z_2)&=-2T+(-2T^2-2a)z_2+(-2aT-4b)z_2^2,\\
c_2(z_2)&=T^2+(-2aT-4b)z_2+(a^2-4bT)z_2^2.
\end{aligned}
\]
These agree with `sstar_terms` in `char_p_m2_toy.py` (checked at
\(p=11,a=b=T=1\), etc.). Note \(c_0(z_2)\) has the **double** zero
\(z_2=1/T\) when \(T\ne0\), not a simple zero; this square is why the
generic denominator exponent is \(2(n+1)\).

Define \(h_n=[z_1^n]1/(c_0+c_1z_1+c_2z_1^2)\). The recurrence
\(c_0h_n+c_1h_{n-1}+c_2h_{n-2}=0\) with \(h_{-1}=0,\ h_0=1/c_0\)
gives, with \(h_n=u_n/c_0^{n+1}\),
\[
u_0=1,\quad u_1=-c_1,\quad
u_n=-c_1u_{n-1}-c_0c_2u_{n-2}\quad(n\ge2),
\]
and therefore \(\deg u_n\le2n\). Since \(c_0^{n+1}\) has degree
\(2(n+1)\) for \(T\ne0\),
\[
\deg(\text{reduced denom. of }h_n)
=2(n+1)-v_n,\qquad
v_n=\min\!\big(\operatorname{ord}_{z_2=1/T}u_n,\ 2(n+1)\big).
\]
For \(T=0\), \(c_0=1\) and \(h_n=u_n\in\mathbb F_p[z_2]\).

Also, evaluating \(c_1\) at \(z_2=1/T\):
\[
c_1(1/T)=-\frac{4(T^3+aT+b)}{T^2}=-\frac{4f(T)}{T^2}.
\]
At \(z_2=1/T\), \(c_0=0\), so the recurrence gives
\[
u_n(1/T)=-c_1(1/T)u_{n-1}(1/T)
\quad\Longrightarrow\quad
\boxed{\,u_n(1/T)=\left(\frac{4f(T)}{T^2}\right)^n\quad(T\ne0).\,}
\]
This is the point-evaluation lemma.

---

## 2. Proof of the classification

### 2.1 \(T\ne0,\ f(T)\ne0\)

Here \(c_0^{n+1}\) has the single irreducible factor \(1-Tz_2\).
By the point lemma and Fermat,
\[
u_n(1/T)=\left(\frac{4f(T)}{T^2}\right)^n\ne0.
\]
Hence \(1-Tz_2\nmid u_n\), so \(\gcd(u_n,c_0^{n+1})=1\) and the reduced
denominator is
\[
(1-Tz_2)^{2(n+1)},\qquad \deg=2(n+1)=\Theta(p).
\]
This proves the audit's empirical equality for **all** \(a,b,T\) with
\(T\ne0,\ f(T)\ne0\), no smoothness/\(A\) hypothesis needed. Since
\(\deg u_n\le2n<2(n+1)\), \(h_n\) is proper at infinity: its only finite
pole is \(z_2=1/T\), of exact order \(2(n+1)\), and it has a zero at
\(\infty\) of order at least \(2\) (no pole at infinity).

### 2.2 \(T\ne0,\ f(T)=0\)

Use \(b=-T^3-aT\). Direct expansion (checked symbolically) gives the
factorization
\[
S_T^*(z_1,z_2)
 =\big(T(z_1+z_2)+(2T^2+a)z_1z_2-1\big)^2
 =L(z_1,z_2)^2,
\]
with \(L=A(z_2)z_1+B(z_2)\),
\[
A(z_2)=T+(2T^2+a)z_2,\qquad B(z_2)=Tz_2-1.
\]
(Geometrically, \(T\) is the x-coordinate of a 2-torsion point, and
\(S_3(x,y,T)\) becomes a square.) In \(\mathbb F_p(z_2)\),
\[
\frac1{L^2}
 =\frac1{B^2}\left(1+\frac{A}{B}z_1\right)^{-2}
 =\sum_{n\ge0}(-1)^n(n+1)\frac{A^n}{B^{n+2}}\,z_1^n,
\]
so
\[
\boxed{\ h_n(z_2)=(-1)^n(n+1)\frac{A(z_2)^n}{B(z_2)^{n+2}}.\ }
\]
Since \(c_0=(1-Tz_2)^2=(Tz_2-1)^2=B^2\), this gives the polynomial
identity
\[
\boxed{\ u_n(z_2)=(-1)^n(n+1)\big(A(z_2)B(z_2)\big)^n.\ }
\]

Now \(B=Tz_2-1\) has the simple zero \(z_2=1/T\) when \(T\ne0\), and
\[
A(1/T)=\frac{3T^2+a}{T}=\frac{f'(T)}{T}.
\]
Also \(n+1\equiv-1\pmod p\) for \(n=p-2,2p-2\), hence nonzero.

* If \(f'(T)\ne0\), then \(B\nmid A\), so \(\gcd(A,B)=1\). Therefore
  \[
  \gcd(u_n,B^{2n+2})=B^n,\qquad
  \text{reduced denom.}=B^{n+2}=(Tz_2-1)^{n+2},
  \]
  of degree \(n+2\). The pole at \(z_2=1/T\) has exact order \(n+2\)
  (factor \((n+1)\ne0\) and \(A(1/T)^n\ne0\)). If \(2T^2+a=0\), \(A=T\)
  is constant and the reduced numerator degree is \(0\); otherwise the
  numerator has degree \(n\). The denominator degree is always \(n+2\).
* If \(f'(T)=0\) and \(T\ne0\), then \(a=-3T^2\), \(b=2T^3\),
  \(\operatorname{disc}=4a^3+27b^2=0\), and
  \(A=T-T^2z_2=-T B\). Thus
  \[
  h_n=(-1)^n(n+1)\frac{(-T B)^n}{B^{n+2}}
      =\frac{(n+1)T^n}{(1-Tz_2)^2},
  \]
  numerator constant, denominator degree \(2\), pole order \(2\). For
  \(n=p-2,2p-2\), \(n+1\ne0\) and \(T\ne0\), so this is nonzero.
* (If \(n+1\equiv0\pmod p\), e.g. \(n=p-1\), the closed form gives
  \(h_n\equiv0\). The target exponents avoid this.)

### 2.3 \(T=0\)

Now \(c_0=1\) and \(h_n=u_n\) is a polynomial. Also
\[
c_1=-2az_2-4bz_2^2,\qquad c_2=a^2z_2^2-4bz_2,
\]
and \(h_n=-c_1h_{n-1}-c_2h_{n-2}\).

* **\(b\ne0\).** \(h_1=-c_1=2az_2+4bz_2^2\) has degree \(2\) and leading
  coefficient \(4b\). If \(\deg h_{n-1}=2(n-1)\) with leading
  coefficient \((4b)^{n-1}\), then \(-c_1h_{n-1}\) has degree \(2n\)
  leading coefficient \(4b\cdot(4b)^{n-1}=(4b)^n\ne0\), while
  \(-c_2h_{n-2}\) has degree at most \(2+2(n-2)=2n-2\). Hence
  \[
  \deg h_n=2n,\qquad \operatorname{lc}(h_n)=(4b)^n\ne0
  \quad(n\ge1).
  \]
  No finite poles; pole at \(\infty\) of order \(2n\). This covers all
  \(a\), including singular curves with \(b\ne0\).
* **\(b=0,\ a\ne0\).** Then \(f(T)=T^3+aT\); at \(T=0\), \(f(0)=0\),
  \(f'(0)=a\ne0\), a simple 2-torsion root, and \(S_0^*=(1-az_1z_2)^2\).
  The general formula with \(A=az_2\), \(B=-1\) gives
  \[
  h_n=(n+1)a^nz_2^n,\qquad \deg=n \quad(n+1\ne0).
  \]
  For target \(n\), \(n+1\equiv-1\ne0\); degree \(n=\Theta(p)\). Pole at
  \(\infty\) order \(n\).
* **\(a=b=0\).** \(S_0^*=1\), so \(h_0=1\) and \(h_n=0\) for \(n\ge1\);
  the rational function is identically zero for the target \(n\).

This completes the proof of the table.

---

## 3. Frobenius and recurrence interpretation

The earlier Frobenius argument remains valid: for a root
\(\lambda(z_2)\) of \(S_T^*(\cdot,z_2)=0\),
\(\lambda(z_2)^p\) satisfies \(S_T^*(\cdot,z_2^p)=0\), not
\(S_T^*(\cdot,z_2)=0\), so \(z_1\)-grid roots \(1/a\) with \(a\in\mathbb F_p^*\)
collapse via \(a^p=a\) while the algebraic root does not. The exact
recurrence makes the \(z_2\)-pole structure transparent: for \(T\ne0\) the
only possible finite pole of \(h_n\) is \(z_2=1/T\), and the point lemma
shows \(u_n(1/T)\ne0\) whenever \(f(T)\ne0\). When \(f(T)=0\), both
\(z_1\)-roots of \(S^*\) vanish at \(z_2=1/T\) (the square \(L^2\)), and the
closed form gives the exact pole order \(n+2\) or \(2\). At \(T=0\) there is
no finite curve pole at all; the degree sits in the polynomial numerator.
Thus no Frobenius cancellation limits the \(z_2\)-degree in the generic
\(T\ne0\) or \(T=0\) smooth cases.

---

## 4. Special \(A\), subgroups, \(a=0\), grid collisions

Write
\[
W_A(z)=\frac{P_A(z)}{Q_A(z)}=\sum_{a\in A}\frac1{1-az}
      =\mathbf 1_{0\in A}+\sum_{a\in A^*}\frac1{1-az}.
\]
The exact coefficient formula is
\[
\Sigma_T=[z_1^{2p-2}z_2^{2p-2}]\,
W_A(z_1)W_A(z_2)\frac{S_T^*(z_1^p,z_2^p)}{S_T^*(z_1,z_2)}.
\]
For fixed \(z_2\), partial fraction in \(z_1\):

* **\(a=0\).** The term \(1\) in \(W_A\) is holomorphic at finite \(z_1\);
  it contributes \(\mathbf 1_{0\in A}\,h_n(z_2)\) to the \(z_1\)-coefficient.
  It is **not** a grid pole. If \(0\in A\), \(A^*=A\setminus\{0\}\) and
  the grid common denominator uses only \(A^*\), so its degree is at most
  \(2(B-1)\) (not \(2B\)); asymptotically \(O(B)\).
* **\(a\in A^*\).** Grid pole at \(z_1=1/a\) has principal part
  \[
  \frac1{1-az_1}\cdot\frac1{S_T^*(1/a,z_2)}.
  \]
  The coefficient \(a^n\) with \(n\in\{p-2,2p-2\}\) (from the
  \(S_T^*(z_1^p,z_2^p)\) convolution: \(n=2p-2-p\alpha_1\), only
  \(\alpha_1=0,1\) contribute) is \(a^{-1}\) or \(1\) for every
  \(a\in\mathbb F_p^*\), independent of \(p\). The grid denominator
  \(D_A(z_2)=\prod_{a\in A^*}S_T^*(1/a,z_2)\) has factors of degree
  \(\le2\) in \(z_2\); if no factor is the zero polynomial,
  \(\deg D_A\le2|A^*|\le2B\).
* **Grid-grid collisions.** Distinct nonzero \(a\in A^*\) give distinct
  \(1/a\in\mathbb F_p^*\); no grid-grid collision. \(a=0\) is not a grid
  pole.
* **Grid-curve collision in \(z_1\).** If
  \(S_T^*(1/a,z_2)\equiv0\) as a polynomial in \(z_2\), then \(1-az_1\)
  divides \(S_T^*\) over \(\mathbb F_p[z_1,z_2]\) and the grid pole
  coincides with an algebraic curve pole (higher-order pole; formula
  above is singular). Verified example:
  \(p=7,a=b=T=2\), where \(S_T^*(1/2,z_2)=0\) identically. This is a
  nondegeneracy hypothesis to state explicitly; it is not present for
  generic \((a,b,T,A)\).
* **Grid-curve collision at \(z_2=1/T\).** For nonzero \(a\),
  \[
  S_T^*(1/a,1/T)=\frac1a\left(c_1(1/T)+\frac{c_2(1/T)}a\right).
  \]
  When \(c_1(1/T)\ne0\) (generic \(f(T)\ne0\)), at most one
  \(a=-c_2(1/T)/c_1(1/T)\in\mathbb F_p^*\) makes this vanish; if that
  \(a\in A^*\), the grid factor and \(h_n\)'s denominator share the
  root \(z_2=1/T\), producing a repeated pole/common factor in the sum
  (degree bookkeeping \(O(p+B)\), no reduction of the \(p\)-linear
  \(h_n\) denominator). Verified example: \(p=13,a=b=T=1\),
  \(c_1(1/T)=1,c_2(1/T)=5\), special \(a=8\), and
  \(S^*(1/8,1)=0\).
* **Subgroups / proper \(A\).** \(|A|=B<p\) in the target regime, so
  \(W_A(0)=B\not\equiv0\pmod p\). Multiplicative-subgroup structure makes
  \(Q_A\) 2-sparse, only changing support constants; \(h_n\) itself is
  independent of \(A\), and no proper \(A\) changes its denominator.
  \(W_A(\lambda)\) cannot vanish identically along a curve branch unless
  \(P_A(\lambda)\equiv0\), i.e. \(S^*\) has a constant linear factor
  (the zero-polynomial collision above).
* **Extreme \(A=\mathbb F_p\) (\(B=p\), outside the target \(B\ll p\)
  regime).** Here \(Q_A=1-z^{p-1}\), \(P_A=-z^{p-1}\), so
  \(W_A(z)=-z^{p-1}/(1-z^{p-1})=-\sum_{j\ge1}z^{j(p-1)}\). Then
  \([z_1^{2p-2}]W_A/S^*=-h_{p-1}-h_0\). For generic \(T\)
  (\(f(T)\ne0\)), \(h_{p-1}\) still has reduced denominator degree \(2p\)
  because \(u_{p-1}(1/T)=(4f/T^2)^{p-1}=1\ne0\). At \(f(T)=0\), the
  closed form gives \(h_{p-1}=0\) (factor \(n+1=p\)); this is a genuine
  extra cancellation for the full-field factor base at 2-torsion, but it
  requires \(B=p\), far outside the \(B\sim p^{1/6}\) subset regime, and
  does not provide a target-budget sublinear-in-\(p\) route.

In all cases the grid part has \(O(B)\) degree and the curve reciprocal
\(h_n\) part has \(\Theta(p)\) degree on smooth curves; collisions can add
multiplicities/common factors but do not shrink the \(p\)-linear
denominator of \(h_n\).

---

## 5. Exact tiny checks (\(p=5,7,11,13\))

`char_p_m2_denom.py` computes \(u_n\) via the recurrence, reduces
\(h_n=u_n/c_0^{n+1}\) in \(\mathbb F_p[z_2]\), and compares to the
classification above. `char_p_m2_denom_output.txt` records:

- **Exhaustive cover** of all \(a,b,T\in\mathbb F_p\) and
  \(n\in\{p-2,2p-2\}\):
  \(p=5\): 250 cases, \(p=7\): 686, \(p=11\): 2662, \(p=13\): 4394;
  total **7992 cases, 0 denominator-classification mismatches**.
  Category counts split as expected (e.g. at \(p=13\): generic
  \(T\ne0,f\ne0\): 3744; simple 2-torsion \(T\ne0\): 288; double-root
  singular \(T\ne0\): 24; \(T=0,b\ne0\): 312; \(T=0,b=0,a\ne0\): 24;
  \(T=0,a=b=0\): 2).
- **Closed form** \(u_n=(-1)^n(n+1)(AB)^n\) checked on every \(f(T)=0\)
  case: **728 checks, 0 bad**.
- **Point lemma** \(u_n(1/T)=(4f(T)/T^2)^n\) checked on every \(T\ne0\)
  case: **7264 checks, 0 bad**.
- Prior table reproduced for \(a=b=1,T=1\):
  \[
  \begin{array}{c|cc}
  p & n=p-2:\ (\deg\mathrm{num},\deg\mathrm{den}) &
        n=2p-2:\ (\deg\mathrm{num},\deg\mathrm{den})\\ \hline
  5 &(6,8)&(16,18)\\
  7 &(10,12)&(24,26)\\
  11&(17,20)&(40,42)\\
  13&(21,24)&(48,50)
  \end{array}
  \]
- Special rows: \(T=0,b\ne0\) gives \((2n,0)\) for \(p=5,7,11,13\)
  (e.g. \(p=13,n=11:(22,0)\), \(n=24:(48,0)\));
  \(T=0,b=0,a\ne0\) gives \((n,0)\);
  \(T=0,a=b=0\) gives zero; simple 2-torsion at
  \((p,a,b,T)=(13,0,1,4)\) gives \((11,13),(24,26)\);
  double-root singular \((13,1,3,2)\) gives \((0,2)\) for both \(n\);
  simple 2-torsion with constant \(A\) \((p,a,b,T)=(5,3,1,1)\) gives
  \((0,5),(0,10)\), confirming denominator \(n+2\) even when numerator
  degree drops to \(0\).
- Grid checks output the zero-polynomial collision
  \(S^*(1/2,z_2)=0\) at \(p=7,a=b=T=2\), and the special colliding
  \(a=8\) with \(S^*(1/8,1)=0\) at \(p=13,a=b=T=1\).

Runtime ~4.9 s (well under 60 s), exact arithmetic mod \(p\), no existing
file modified.

---

## 6. Proved vs empirical vs open; implications

**Proved.**
- Exact recurrence \(u_n\), \(u_n(1/T)=(4f/T^2)^n\), and the complete
  denominator degree/pole classification in the table for \(p\ge5\),
  \(n\ge1\).
- \(T=0\) polynomial degrees \(2n\) (for \(b\ne0\), leading \((4b)^n\))
  and \(n\) (for \(b=0,a\ne0\)); \(a=b=0\) zero case.
- Factorization \(S_T^*=L^2\) whenever \(f(T)=0\); closed form
  \(h_n=(-1)^n(n+1)A^n/B^{n+2}\) and
  \(u_n=(-1)^n(n+1)(AB)^n\).
- Grid algebra: \(a=0\) is not a grid pole and contributes \(h_n\);
  nonzero grid poles distinct, exponents collapse; grid denominator
  degree \(\le2|A^*|\); collision criteria; \(A=\mathbb F_p\) formula.
- No sublinear-in-\(p\) degree in \(h_n\) on a smooth curve at target
  \(n=p-2,2p-2\); the only degree-\(2\) collapse requires
  discriminant \(0\) and double-root \(T\).

**Empirical/computational.**
- The exhaustive 7992-case agreement, 728 closed-form checks, 7264
  point-lemma checks, prior table reproduction, and special/collision
  examples (exact mod \(p\) for \(p\le13\)).

**Open / not claimed.**
- No unconditional complexity lower bound for arbitrary scalar/curve
  extraction algorithms; a full noncancellation proof for the entire
  target-specific \(\Sigma_T\) combination with arbitrary \(A,T\)
  (beyond the model \(h_n\) and identified special cases) is not asserted.
- Characters \(p=2,3\) (inseparable cubic derivative/discriminant
  degeneracies) are outside the \(p\ge5\) proof; not needed for the tiny
  checks here.
- No \(O(n^{1/3})\) algorithm or improved \(m=2\) target-budget claim.

**Implication for the char-\(p\) section/partial-fraction route.**
The audit correction is now a theorem: do not state
\(2(n+1)\) unconditionally; state the four-case table. For the target
\(n=p-2,2p-2\), smooth curves have only \(\Theta(p)\) rational degree
(denominator \(2(n+1)\), \(n+2\), or \(0\) with numerator \(2n\) or
\(n\)), so the partial-fraction extraction remains
\(\widetilde O(p+B)\) (fast polynomial arithmetic), linear in \(p\).
Special \(T\) (2-torsion) changes the constant only; \(T=0\) moves the
\(\Theta(p)\) degree to the numerator; the double-root singular case is
degenerate/not an elliptic curve. Special \(A\)/subgroups do not affect
\(h_n\), and \(a=0\)/grid collisions affect only the \(O(B)\) grid part
(subject to stated nondegeneracy/multiplicity handling). Thus the
order-level conclusion of `CHAR_P_M2_SECTION_OPTION.md` and
`CHAR_P_M2_SECTION_AUDIT.md` stands, and the \(p\)-independent
\(\widetilde O(B)\) resultant decision remains the useful \(m=2\) scalar
baseline. **No \(O(n^{1/3})\) claim is made.**

---

**Files created (no existing files modified):**
`CHAR_P_M2_DENOMINATOR_PROOF.md`, `char_p_m2_denom.py`,
`char_p_m2_denom_output.txt`.

## Audit note (`CHAR_P_M2_DENOMINATOR_AUDIT.md`)

Target-case classification p>=5,n in{p-2,2p-2} algebraically correct incl
recurrence indexing, point lemma, square factorizations, T=0 degrees/pole
orders; rerun4.51s/4.55s matches; 7992/728/7264 confirmed; independent
implementation passes all7992. Corrections:
- Table stated for all n>=1 fails at n=-1 mod p for T!=0,f(T)=0 rows: h_n=0,
  reduced denominator degree0 not n+2 or2. Target n unaffected.
- Grid-collision formula at z2=1/T omits f(T)=0 branch: simple 2-torsion no grid
  factor vanishing there; double root every grid factor vanishes there with
  (1-Tz2)^2 factor.
- "a=0 contributes exactly h_n" true only before S_T*(z1^p,z2^p) convolution;
  actual c0(z2^p)h_{2p-2}+c1(z2^p)h_{p-2}, leading polar cancellation at1/T.
- Q_A(lambda) norms place O(B) factors in curve part too; double-root A cancels
  constant curve branch via W_A(1/T)=0 without grid zero-polynomial collision.
- Script comment "single point" p7 inaccurate: p-1=6 zero-poly collisions all
  double-root pairs.
Smooth-curve Theta(p)/no O(n^(1/3)) conclusion unchanged.
