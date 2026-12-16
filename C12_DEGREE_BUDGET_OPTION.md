# C12-12: Quantitative degree budget for the fixed-CM \(\sqrt6\) route

**Task:** `CODEX_NEXT_IDEAS_12.md` direction 12.  
**Published baseline:** `C:\dev\ecdlp-cm-matrix-gate-sqrt6\NOTE.md`; Zhang December 2026 TeX (`nets.tex`, `search.tex`, `tate.tex`, `shells.tex`, `lifting.tex`, `arithmetic.tex`, `windows.tex`, `gaussian.tex`, `cost.tex`); prior degree-3 case `C12_ODD_DEGREE_COVARIANCE_OPTION.md`.  
**Deliverables (only these files were created):** `C12_DEGREE_BUDGET_OPTION.md`, `c12_degree_budget_toy.py`, `c12_degree_budget_output.txt`. No existing file was modified.

---

## 0. Bottom line

| Item | Verdict |
|---|---|
| General odd-degree covariance | **PROVEN algebraically** for a separable odd-degree isogeny/endomorphism \(\phi:E\to E'\) of degree \(D_0=2k+1\), \(p\nmid D_0\), kernel \(\ker\phi=\{O,\pm K_1,\dots,\pm K_k\}\), monic kernel polynomial \(\psi(x)=\prod_{i=1}^k(x-x_i)\), \(\phi^*\omega'=c\omega\): the regular covariance factor is \(c^{1-D_v}K(v)\), \(K(v)=\prod_{i=1}^k(X_v-x_iW_v^2)\). On paired columns with an endomorphism, \(W_{Jv}=M_J(v)K(v)W_v\), \(J=\begin{pmatrix}0&-D_0\\1&t\end{pmatrix}\), \(|t|\le2\sqrt{D_0}\), so \(\|J\|=O(D_0)\). |
| Kernel expansion | Exactly \(k+1=(D_0+1)/2\) ordinary-net monomials after collecting homogeneous powers of \(Y=W_v^2\) and \(Z=W_{v+e}W_{v-e}\), not \(2^k\): \(K(v)=\sum_{j=0}^k A_j Y^{k-j}Z^j\). Coefficient computation is \(O(k^2)\) field operations from the \(k+1\) coefficients of \(\psi\); no roots are needed. |
| Gate term count | At most \(t_I+(k+1)t_J\le\frac{D_0+1}{2}t_{\max}=O(D_0d)\) summands per query, **linear in \(D_0\)** (not exponential). |
| Per-term \(h_0/h_1\) | \(h_1\le m\le\lceil d/2\rceil\) is **unchanged** by \(D_0\) (the scalar quotient \(C_{|d_h|,v}\) occurs once per Ward summand). \(h_0\le 2t_{\max}+D_0-2=8m+D_0-2=\Theta(d+D_0)\), i.e. \(+2k=D_0-1\) ordinary-net factors with multiplicity per \(J\)-step summand. |
| Repeated vs distinct nets | A \(J\)-step kernel monomial has only **3 distinct** ordinary-net index values (\(w,w+e,w-e\)), but **\(2k=D_0-1\) factors with multiplicity** (e.g. \(W_w^{2k}\)). Evaluation reuse saves exponentiations/queries; in Zhang's normal form and theta expansion each factor with multiplicity contributes an angle coordinate with \(g\) base-\(B\) levels. Thus the multiplicity, not the distinct count, drives the dimension. |
| Polynomial factors (terms, heights, \(e_0,K,N,W\), fixed bases, preprocessing) | All \(D_0\)-dependences are at most polynomial (linear/quadratic) in \(D_0\); \(\log_2\) of their cost is \(O(\log D_0+\log n)\) or \(O(g\log D_0)\) for the low-table frequency factor. They are absorbed in \(D_*=2^{O(\sqrt n)}\) for every \(D_0\le 2^{O(\sqrt n)}\) (in particular for \(3,5,\log n,d,\sqrt n,n\)); the frequency factor is later, requiring only \(\log D_0=O(\sqrt n/g)\). |
| **First unabsorbed factor** | **Local Gaussian / lattice dimension.** Explicitly from `shells.tex`, \(s_{\rm var}=a+h_0(2g+1)+h_1(6g+3)+O(1)=O(a+g(d+D_0))\), so relative to degree 1, \(\Delta s=(D_0-1)(2g+1)\). The TeX local time has a factor \(2^{C_G\Delta s}\) for a positive absolute constant \(C_G\) (implicit in the \(2^{O(s)}\)-dependence of `windows.tex`/`gaussian.tex`; no numerical value is supplied by the TeX). Since \(g\sim\sqrt{\log_2 n}/\alpha\) with \(\alpha=\sqrt{24}\), absorption in \(D_*=2^{O(\sqrt n)}\) requires \(\Delta s=O(\sqrt n)\), i.e. \(D_0=O(\sqrt n/g)=O(\sqrt{n/\log_2 n})\). |
| Leading constants | For fixed \(\alpha=d/\sqrt{n/\log_2 n}\), the bound becomes \(\max\{10/\alpha,\;6/\alpha+\alpha/4+C_G\Delta s/X_n\}\). For \(D_0=\kappa\sqrt n\), \(\Delta s/X_n\to2\kappa/\alpha\); optimizing gives \(\sqrt{6+2C_G\kappa}\) (so \(\sqrt6\) for \(\kappa\to0\), \(\sqrt{12}\) at \(\kappa=3/C_G\), unbounded for growing \(\kappa\)). For \(D_0=o(\sqrt n)\), \(\Delta s/X_n\to0\), so the leading constant remains \(\sqrt6\) (and strictly beats scalar \(\sqrt{12}\)), although outside \(D_0=O(\sqrt n/g)\) the factor is no longer absorbed in \(D_*=2^{O(\sqrt n)}\). |
| Uniform range / ceiling | **Conditional uniform range that keeps the clean \(D_*=2^{O(\sqrt n)}\) form and leading \(\sqrt6\): \(D_0=O(\sqrt{n/\log_2 n})\)** (constant multiple of \(d\) with constant depending on \(C_G\)). Intermediate \(D_0=d\cdot\omega(1)\) but \(o(\sqrt n)\): first unabsorbed \(D_*\) factor \(2^{\omega(\sqrt n)}\), but leading constant still \(\sqrt6\) asymptotically. At \(D_0=\Theta(\sqrt n)\), leading constant degrades; at \(D_0=n\), the bound is super-\(L[1/2]\) (not \(L[1/2,c]\)). |
| Toy checks | **854 assertions, 0 failures**, deterministic stdlib runtime ~0.39 s. Exact degree-3 and new degree-5 covariance/\(J\)-covariance/gate checks, both scalar-composition orders, expansion identities \(D_0=3,5,7,9\), cost counters, anti-double-counting. |
| Scope | Conditional on Zhang's framework and on an available \(\mathbb F_p\)-rational endomorphism/kernel polynomial. No all-CM, generic-curve, \(O(n^{1/3})\), or practical claim. |

---

## 1. Exact degree-\(D_0\) covariance and regular kernel factor

Let \(E=\mathbb C/\Lambda\), \(E'=\mathbb C/\Lambda'\), \(\phi:E\to E'\) separable of odd degree \(D_0=2k+1\), with \(\phi^*\omega'=c\omega\). Since the kernel is Frobenius-stable and odd, write
\[
\ker\phi=\{O,\pm K_1,\ldots,\pm K_k\},\qquad
\psi(x)=\prod_{i=1}^k(x-x_i),\quad x_i=x(K_i)\in\mathbb F_p.
\]

### 1.1 Sigma identity

The same divisor comparison as in `C12_ODD_DEGREE_COVARIANCE_OPTION.md` §1, now with \(D_0=2k+1\), gives
\[
\boxed{\ \sigma_{E'}(cz)=c\,\exp(qz^2)\,\psi(z)\,\sigma_E(z)^{D_0}\ } \tag{1}
\]
because the zero of \(\sigma_{E'}(cz)\) at each nonzero kernel coset is cancelled by one simple zero of \(\psi\) (each \(\pm K_i\) pair gives two distinct points with distinct \(x_i\)), the order-\(D_0\) zero of \(\sigma_E(z)^{D_0}\) at \(O\) cancels the pole of \(\psi\) of order \(2k=D_0-1\), and the leading terms at \(z=0\) give \(c z\) on both sides. If \(\psi_\kappa=\kappa\psi\) is used, the constant is \(c/\kappa\); below take monic \(\psi\).

### 1.2 Net covariance and regular factor

Applying (1) to \(z_j\), \(z_i+z_j\) and \(\sum_jv_jz_j\) as in the degree-3 case, the quadratic exponent cancels identically:
\[
W_v^{E'}(\phi(R))
=c^{1-D_v}\,W_v^E(R)^{D_0}\,
\frac{\psi(R_v)}
     {\prod_j\psi(R_j)^{A_j(v)}\prod_{i<j}\psi(R_i+R_j)^{B_{ij}(v)}}. \tag{2}
\]
With \(X_v=x_1W_v^2-W_{v+e}W_{v-e}=x(R_v)W_v^2\) (on \(W_v\ne0\), and regularly by the polar identity),
\[
\psi(R_v)=\prod_{i=1}^k(x(R_v)-x_i)
        =\prod_{i=1}^k\frac{X_v-x_iW_v^2}{W_v^2}
        =W_v^{-2k}K(v), \tag{3}
\]
where
\[
K(v)=\prod_{i=1}^k(X_v-x_iW_v^2).
\]
Since \(D_0-2k=1\), (2) becomes the exact regular covariance identity
\[
\boxed{\
W_v^{E'}(\phi(R))
=c^{1-D_v}\,K(v)\,W_v^E(R)\,
\prod_j\psi(R_j)^{-A_j(v)}
\prod_{i<j}\psi(R_i+R_j)^{-B_{ij}(v)}
\ } \tag{4}
\]
on the admissible open set where the fixed bases \(\psi(R_j),\psi(R_i+R_j)\) are nonzero. Both sides are polynomial in net values and fixed field elements, so (4) extends regularly through \(W_v=0\). The exponent \(1-D_v\) on \(c\) is **independent of \(D_0\)**; only the regular polynomial \(K(v)\) depends on \(D_0\).

At \(W_v=0\) (\(R_v=O\)), \(X_v=-W_{v+e}W_{v-e}\ne0\) by admissibility, so \(K(v)=X_v^k\ne0\). On \(W_v\ne0\), \(K(v)=0\iff R_v\in\ker\phi\setminus\{O\}\). For \(D_0=3\) (\(k=1\)), \(K(v)=X_v-x(K)W_v^2=(x_1-x(K))W_v^2-W_{v+e}W_{v-e}\), recovering `C12_ODD_DEGREE_COVARIANCE_OPTION.md` eq. (3).

**Even \(D_0\) is not covered by this regular form.** For \(D_0=2\) the nonzero kernel point is 2-torsion and \(x-x(K)\) has a double zero at \(K\); (3) would give \(W_{Jv}=M_J(v)(X_v-x_0W_v^2)\) with no \(W_v\) factor, so \(W_{Jv}/W_v\) has a pole at \(v=0\). Direction 11's oddification is the appropriate route for even generators; the ledger below assumes odd \(D_0\).

### 1.3 Paired-column \(J\)-covariance

For an endomorphism \(\phi:E\to E\) with trace \(t\) (\(\phi^2-t\phi+D_0=0\), \(|t|\le2\sqrt{D_0}\)), use paired columns \(R=(P,\phi(P),Q,\phi(Q))\) and index blocks
\[
J(u,v)=(-D_0v,\;u+tv),\qquad
J=\begin{pmatrix}0&-D_0\\1&t\end{pmatrix}. \tag{5}
\]
On paired columns \(R_{Jv}=\phi(R_v)\). Zhang's change of variables \(W_{Jv}(R)=\mathcal J_J(v)W_v^{E'}(\phi(R))\) combined with (4) gives
\[
\boxed{\
W_{Jv}(R)=M_J(v)\,K(v)\,W_v(R)\ } \tag{6}
\]
with
\[
M_J(v)=\mathcal J_J(v)\,c^{1-D_v}\,
\prod_j\psi(R_j)^{-A_j(v)}
\prod_{i<j}\psi(R_i+R_j)^{-B_{ij}(v)}. \tag{7}
\]
Here \(\mathcal J_J(v)=\prod_jW_{t_j}^{A_j(v)}\prod_{i<j}W_{t_i+t_j}^{v_iv_j}\) uses the columns \(t_j\) of \(J\); their sizes are bounded by \(\|J\|_1\le D_0+2\sqrt{D_0}+1=O(D_0)\). The fixed \(W\)-bases \(W_{t_j},W_{t_i+t_j}\) require indices of size \(O(D_0)\) and are computed once by the polynomial-time net algorithm. On the admissible paired locus, \(M_J(v)K(v)=W_{Jv}/W_v\) is regular, nonzero at \(v=0\) and at \(R_v=O\), with zeros exactly at \(R_v\in\ker\phi\setminus\{O\}\). At \(v=0\), \(K(0)=1\), \(\mathcal J_J(0)=1\), so the quotient limit is \(c\), the differential multiplier of \(\phi\), for every odd \(D_0\).

The Ward telescope of `NOTE.md` §3.2 now uses (6) for each \(J\)-step; the extra factor \(K(w)\) is nonzero at every solution endpoint \(R_v=O\) and at all intermediate endpoints \(R_{T_hv}=O\). Thus the support statement \(\Omega(v)\ne0\iff R_v=O\) has the same proof, conditional on the fixed bases being nonzero.

---

## 2. Kernel expansion, Ward summands, and scalar composition

### 2.1 Expansion into ordinary-net monomials

Write \(\psi(x)=\sum_{r=0}^k c_r x^r\) with \(c_k=1\). Put \(Y=W_v^2\), \(Z=W_{v+e}W_{v-e}\), so \(X_v=x_1Y-Z\). Then
\[
K(v)=W_v^{2k}\psi(X_v/W_v^2)
=\sum_{r=0}^k c_r(x_1Y-Z)^rY^{k-r}
=\sum_{j=0}^k A_j(x_1;\psi)\,Y^{k-j}Z^j, \tag{8}
\]
where
\[
A_j(x_1;\psi)=(-1)^j\sum_{r=j}^k c_r\binom rj x_1^{r-j}\in\mathbb F_p. \tag{9}
\]
This is a homogeneous binary form of degree \(k\) in \(Y,Z\), so it has **exactly \(k+1=(D_0+1)/2\) monomials** after collecting, not \(2^k\). For each \(j\),
\[
Y^{k-j}Z^j
=W_w^{2(k-j)}\,W_{w+e}^{\,j}\,W_{w-e}^{\,j}\quad(w=d_hv) \tag{10}
\]
is a product of \(2(k-j)+j+j=2k=D_0-1\) ordinary-net factors counted with multiplicity, but uses only the **three distinct net arguments** \(w,w+e,w-e\) for generic \(v\). If \(x_i\) are retained, \(K(v)=\prod_i((x_1-x_i)Y-Z)\) is the same polynomial; however (8) works entirely with the coefficients \(c_r\) and needs no root extraction. For \(D_0=3\), (8) gives the familiar two terms \((x_1-x(K))W_w^2-W_{w+e}W_{w-e}\).

### 2.2 Per-term \(h_0\), \(h_1\), and number of terms

Let \(T=(A-1)I+BJ\), with \(A-1,B\) expanded in odd base \(Y\) with even digits split. Let \(m=\lceil\log_Y\max(|A-1|,|B|)\rceil\le\lceil d/2\rceil\le d/2+O(1)\) be the number of base-\(Y\) places as in `NOTE.md` §3.3, and let \(t=t_I+t_J\le4m\) be the total number of chain steps (at most \(2m\) steps per coefficient, two coefficients). Note here \(m\) is the TeX symbol in `search.tex`/`NOTE.md`; it is bounded by \(d/2+O(1)\).

For a \(J\)-step \(\Delta_h=d_hJ\), put \(w=d_hv\). From (6),
\[
\frac{W_{d_hJv}}{W_v}
=\operatorname{sgn}(d_h)\,M_J(w)\,K(w)\,C_{|d_h|,v}. \tag{11}
\]
Expanding \(K(w)\) by (8) gives \(k+1\) summands, each still containing the **single** scalar quotient product \(C_{|d_h|,v}\). By Zhang's chain identity, \(C_{|d_h|,v}\) has at most \(j+1\le m\) small factors \(C_{b,w'}\) with \(b\le Y\). Therefore:

* **Terms per query:** at most
  \[
  N_{\rm term}\le t_I+(k+1)t_J\le(k+1)t\le\frac{D_0+1}{2}\,4m=O(D_0d). \tag{12}
  \]
  This is linear in \(D_0\). For \(D_0=3\): \(\le t_I+2t_J\le2t\), matching `C12_ODD_DEGREE_COVARIANCE_OPTION.md`.
* **Ordinary nets per term:** the baseline Ward term has at most \(2t-1\) ordinary-net factors (counting multiplicity, worst at \(h=0\): one \(W_{(T_{h+1}+T_h)v+2e}\) plus \(2(t-1)\) squared factors \(p_j\)). A \(J\)-step expansion term adds \(2k=D_0-1\) ordinary-net factors, so
  \[
  h_0(D_0)\le(2t-1)+2k=2t+D_0-2\le8m+D_0-2. \tag{13}
  \]
  For \(D_0=3\): \(h_0\le8m+1\); for \(D_0=5\): \(h_0\le8m+3\). In `d,m`: \(h_0=4d+D_0+O(1)\) (baseline \(4d-1\)).
* **Quotient factors per term:** \(h_1\le m\le\lceil d/2\rceil\) is **independent of \(D_0\)**. The kernel factor contributes only ordinary nets, not a new \(C_{b,w}\) quotient and not a new interval. If instead one kept \(C_{\phi,v}=K(v)M_J(v)\) as a new quotient factor, it would add a direction/interval per \(J\)-step and could double \(h_1\) back toward \(d\), losing the \(\sqrt6\) improvement; the ordinary-net expansion avoids this.

### 2.3 Expansion before versus after scalar composition

The identity (11) is the **after-scalar-composition** expansion: first write \(w=d_hv\), substitute \(W_w=W_vC_{|d_h|,v}\), and expand the kernel factor at the scaled index \(w\). The ordinary nets are \(W_w,W_{w+e},W_{w-e}\) (indices at the scaled \(w\)), and the quotient factors are \(C_{b,Y^\ell v}\) with unscaled base indices; the two orders are both exact identities:
\[
\begin{aligned}
\text{(after)}\quad
\frac{W_{d_hJv}}{W_v}
&=\operatorname{sgn}(d_h)\,M_J(d_hv)\,K(d_hv)\,C_{|d_h|,v},\\
\text{(before)}\quad
\frac{W_{d_hJv}}{W_v}
&=\operatorname{sgn}(d_h)\,M_J(v)\,K(v)\,C_{|d_h|,Jv}.
\end{aligned} \tag{14}
\]
The second equality uses \(J(d_hv)=d_h(Jv)\) and \(W_{d_h(Jv)}=W_{Jv}C_{|d_h|,Jv}\). Both were verified on the degree-5 toy (§5).

| Order | Ordinary-net indices | Quotient indices | Consequences |
|---|---|---|---|
| After composition (used) | \(w=d_hv,\ w\pm e\); same \(H_W\le YD_*\) as in Zhang after the column encoding | \(Y^\ell v\), so \(H_C\le D_*\) | \(h_1\) unchanged; \(e_0,K,N\) grow linearly with \(h_0\); clean \checkmark |
| Before composition | \(v,v\pm e\) (smaller) | \(J\,Y^\ell v\), so \(\|Jv\|_1\le O(D_0)\|v\|_1\) picks up a factor \(O(D_0)\) in \(H_C\) unless the quotient is rewritten | \(h_1\) still \(\le m\), but \(H_C\le O(D_0)D_*\), so \(e_0\) gets an extra \(D_0^2\) in the \((H_C+2)^2\sum b_\nu^2\) term, \(K,N\) extra polynomial factors, and fixed-base exponents via `search.tex` (eq. changeq) acquire \(Jcal(v)^{b^2-1}\) with \(b\le Y\) (degree-2 polynomial bit length \(O(\log Y)=O(X_n)\), still polynomial in \(n\)) |
| Worse: compose \(x([d_h]\cdot)\) through the multiplication map before factoring \(W_w\) | rational function of degree \(\asymp d_h^2D_0\) in \(x\)-coordinates | would create degree \(d_h^2D_0\) polynomials, not normal form | \(\log d_h=O(X_n)\) so degree \(2^{O(X_n)}\), unabsorbed; not used |

Thus both polynomial-order expansions in (14) give four-term-per-\(J\)-step linear term growth and unchanged \(h_1\), but **after-composition** is the one that preserves the published \(H_C\le D_*\) and avoids extra polynomial factors from \(\|J\|=O(D_0)\). The TeX cost ledger below uses after-composition.

---

## 3. Exact \(D_0\)-dependence ledger (actual TeX inequalities)

Notation from `search.tex`/`NOTE.md`: \(n=3+\lceil\log_2q\rceil\), \(L=\lceil\log_2n\rceil\), \(X_n=\sqrt{nL}\);
\[
a=\lceil\sqrt n\rceil,\quad
d=\left\lceil\sqrt{\frac{24n}{L}}\right\rceil,\quad
g=\left\lceil\frac ad\right\rceil,\quad
A_{\rm rad}=2^{\lceil n/(2a)\rceil},\quad
B=A_{\rm rad}^2+1,\quad
Y=B^g,
\]
so \(\log_2Y=g\log_2B=g(n/a+O(1))=n/d+O(\sqrt n)\), \(m=\lceil\log_Y\max(|A-1|,|B|)\rceil\le\lceil d/2\rceil\), and \(t\le4m\). For \(d\sim\alpha\sqrt{n/L}\), \(\log_2Y/X_n\to1/\alpha\), \(g\sim\sqrt L/\alpha\).

| Quantity | Exact/inherited bound with \(D_0\) | \(D_0\)-dependence | Status |
|---|---|---|---|
| Kernel degree | \(k=(D_0-1)/2\) | linear | PROVEN algebra |
| Regular factor | \(K(v)=\prod_{i=1}^k(X_v-x_iW_v^2)=\sum_{j=0}^kA_jW_v^{2(k-j)}(W_{v+e}W_{v-e})^j\) | \(k+1=(D_0+1)/2\) monomials | PROVEN algebra; exact toy for \(D_0=3,5\) |
| Expansion coefficients \(A_j\) | \(c_r\in\mathbb F_p\), \(k+1\) coefficients each \(O(n)\) bits; \(A_j\) in \(O(k^2)\) field ops | total \(O(D_0n)\) bits; \(O(k^2n^2)\) bit ops bound | PROVEN algebra (no root extraction needed) |
| Gate terms/query | \(N_{\rm term}\le t_I+(k+1)t_J\le\frac{D_0+1}{2}4m=O(D_0d)\) | linear | PROVEN algebra + chain count |
| Ordinary nets/term \(h_0\) | \(h_0\le2t_{\max}+D_0-2=8m+D_0-2=4d+D_0+O(1)\) | \(+D_0-1\) over baseline | PROVEN algebra |
| Quotient factors/term \(h_1\) | \(h_1\le m\le\lceil d/2\rceil\le d/2+1\) | **none** | PROVEN algebra; source of \(\sqrt6\) |
| Tate \(e_0\) (`tate.tex` (2.4)) | \(e_0=h_0H_W^2+(H_C+2)^2\sum_{\nu=1}^{h_1}b_\nu^2\le(h_0+c_CH_C^2\,h_1Y^2)D_*^2\); after-order \(c_C=1\), \(H_C\le D_*\) | factor \(\le1+\frac{D_0-1}{h_0(1)+h_1}\sim1+D_0/d\) | CONDITIONAL on Zhang + admissible bases |
| Lifted degree \(K\) (`tate.tex` (2.5)) | \(K\ge\max(4Y^2,128s_{\rm rank}^2(e_0+1))\), \(K\le Y^2D_*\), \(\deg G\le K\) | linear in \(e_0\), hence \(O(1+D_0/d)\); absorbed in \(D_*\) if \(\log D_0=O(\sqrt n)\) | CONDITIONAL on Zhang |
| Lifting polynomial degree \(N\), \(W\) (`lifting.tex` (3.2), `arithmetic.tex`) | \(N=1+E_*+3Kr_0J_0\le Y^2D_*\); \(E_*\le Y^2D_*\), \(J_0\le D_*\); \(r_0\) = shifted unit-base pairs: \(O(s_{\rm rank}^2+\#\text{fixed bases})=O(1)\) if equal bases are combined into one integer-valued quadratic exponent, or conservatively \(O(h_0+h_1)=O(d+D_0)\) if uncombined; \(W\le D_*\) | polynomial \(D_0\) (linear to quadratic), absorbed if \(\log D_0=O(\sqrt n)\) | CONDITIONAL on Zhang |
| Integer-variable bound \(C\), arithmetic \(D_Z,\log_2U_Z\) | \(C\le D_*\), \(D_Z\le D_*\), bit length \(U_Z\le D_*\); \(s_{\rm var}\) below | polynomial/log factors in \(D_0\); \(s_{\rm var}\log C\) can grow but remains \(2^{O(\sqrt n)}\) when \(D_0\le2^{O(\sqrt n)}\) | CONDITIONAL on Zhang |
| Fixed external bases | rank2: \(3W+3\psi+c=7\); rank4: \(10W+10\psi+c=21\) (baseline rank2 \(3+\beta=4\), rank4 \(10+\beta=11\)); one \(\psi(R_j)\) per column, one \(\psi(R_i+R_j)\) per pair | count **independent of \(D_0\)**; evaluating \(\psi\) at a fixed base is Horner \(O(k)\) field ops | PROVEN count; values nonzero by admissibility |
| Fixed \(W\)-bases from \(J\) | \(W_{t_j},W_{t_i+t_j}\) with \(\|t_j\|_1\le O(D_0)\); \(s_{\rm rank}(s_{\rm rank}+1)/2\) bases (3 or 10) | count independent; evaluation preprocessing \(O(\mathrm{poly}(D_0))\) | CONDITIONAL on computing net bases |
| Frequency tuple count \(N_f\) (`arithmetic.tex` Prop.) | \(N_f\le D_*Y^4\); low tables \(\le B^2n^{O(1)}\), number tables \(\le2g+2\) | low-table coordinate count \(h_j=O(h_0+3h_1)=O(d+D_0)\) gives extra \(D_0^{O(g)}\) in \(N_f\) (log\(_2\) factor \(O(g\log D_0)\)); absorbed until \(\log D_0=O(\sqrt n/g)\); high tables polynomial \(D_0\) absorbed in \(D_*\) | CONDITIONAL on Zhang |
| Local Gaussian dimension (`shells.tex`, `windows.tex`, `gaussian.tex`) | From the digit parametrization \(y=\sum_{j<m_y}B^j(v_{yj}+uw_{yj})+B^{m_y}z_y\): each active coordinate has \(2m_y+1\) variables; each ordinary-net theta index \(l\) has \(m_l=g\) levels; each quotient contributes \(\le3\) coordinates with total levels \(\le3g\) (table in `shells.tex`), so \(s_{\rm var}=a+h_0(2g+1)+h_1(6g+3)+O(1)=O(a+g(h_0+h_1))\). Window/Gaussian dimension adds \(O(h_1(1+\log\log(n+4)))\), independent of \(D_0\). Thus \(\Delta s_{\rm var}=(D_0-1)(2g+1)\). | local factor \(2^{C_G\Delta s_{\rm var}}\), \(C_G>0\) absolute constant implicit in `2^{O(s)}`; **first unabsorbed factor** | Explicit variable count PROVEN from TeX digit parametrization; \(C_G\) numeric not specified; overall CONDITIONAL on Zhang |
| Hidden exponentials | \(2^s\) branch choices in `tate.tex` have \(s=\text{rank}\in\{2,4\}\) (independent of \(D_0\)); slope/sign choices \(\le(2g+4)^{h_1}\), interval groups \(\prod(1+2J_i)\) with \(h_1\) intervals (independent of \(D_0\)); Gaussian \(2^{O(s_{\rm var}+h_1\log\log n)}\); no other \(2^{O(D_0)}\) term in the normal form | dimension above is the only exponential in growing \(D_0\) | CONDITIONAL; all hidden constants stated |
| Preprocessing: endomorphism + kernel descent | If \(\phi\) or its kernel polynomial is supplied: verify degree/norm, compute \(c\), trace \(t\), \(J\), fixed bases; kernel polynomial/kernel roots via equal-degree factorization of degree \(k\) over \(\mathbb F_p\) (randomized Cantor–Zassenhaus or deterministic under GRH/nonresidue hypothesis) costs \(\mathrm{poly}(k,\log p)\) field ops; Vélu/rational map construction costs \(O(D_0^2)\) field ops naive | \(\mathrm{poly}(D_0,n)\) bit ops, absorbed in \(D_*\) when \(\log D_0=O(\sqrt n)\); **deterministic \(O(p)\) root search/Berlekamp without fast splitting is \(2^{\Theta(n)}\), not absorbed even for \(D_0=O(1)\)** | CONDITIONAL on polynomial-time factoring/supplied kernel data |
| Preprocessing: finding \(\phi\) in CM order | Norm equation \(t^2-v^2\Delta=4D_0\) on \([\sqrt{-D_0},\sqrt{D_0}]\); enumeration \(O(\sqrt{D_0})\) candidates / Cornacchia-type algorithms given \(\sqrt\Delta\bmod D_0\) and factoring (randomized \(\mathrm{poly}(\log D_0,\log|\Delta|)\)) plus ideal/class-group or Vélu map construction; uniform cost across growing discriminants not established here | charged as external \(P_{\rm pre}(D_0,n)\); absorbed only if \(\log_2P_{\rm pre}=O(\sqrt n)\) | CONDITIONAL; all-CM uniformity OPEN |

### 3.1 Substitution into the actual TeX inequalities

The script `c12_degree_budget_toy.py` evaluates the exact integer parameters \(a,d,g,B\) (logs to double precision; huge integers handled in log form) and prints the full ledger at \(n=10^{10000}\), plus threshold trends at \(n=10^6,10^{100},10^{10000}\). At \(n=10^{10000}\): \(L=33220\), \(a\approx2^{16609.64}\), \(d\approx2^{16604.42}\), \(g=38\), \(m\approx2^{16603.42}\), \(X_n\approx2^{16617.15}\) (all logarithms base 2 in this table; `terms/J` means \(k+1\), and \(\Delta s/\sqrt n\), \(\Delta s/X_n\) are for \(C_G=1\); multiplying by \(C_G\) only scales these two columns):

| Scenario | \(D_0\) | terms/\(J\)-step \(k+1\) | \(h_0\) | \(\Delta s/\sqrt n\) | \(\Delta s/X_n\) | \(D_*=2^{O(\sqrt n)}\) absorption | Leading constant |
|---|---:|---:|---:|---:|---:|---|---|
| Baseline degree 1 | \(1\) | \(1\) | \(8m-1\) | \(0\) | \(0\) | yes | \(\sqrt6\) (fixed CM) |
| Degree 3 (C12-10) | \(3\) | \(2\) | \(8m+1\) | \(2^{-16602.37}\) | \(2^{-16609.88}\) | yes | \(\sqrt6\) |
| Degree 5 (tested) | \(5\) | \(3\) | \(8m+3\) | \(2^{-16601.37}\) | \(2^{-16608.88}\) | yes | \(\sqrt6\) |
| \(D_0=L=\lceil\log_2n\rceil\) | \(33220\) | \(16610\) | \(8m+33218\) | \(2^{-16588.35}\) | \(2^{-16595.86}\) | yes | \(\sqrt6\) |
| \(D_0=d=\lceil\sqrt{n/L}\rceil\) | \(2^{16604.4}\) | \(2^{16603.42}\) | \(2^{16606.75}\) | \(2.07\) | \(0.01136\) | yes (changed \(D_*\) constant; \(\Delta s/\sqrt n\to2\)) | \(\sqrt6\) (\(\Delta s/X_n\to0\)) |
| intermediate \(D_0\approx a/L^{1/4}\) | \(2^{16605.9}\) | \(2^{16604.94}\) | \(2^{16607.20}\) | \(5.92\) | \(0.0325\) | **NO** (\(2^{\omega(\sqrt n)}\)) | \(\sqrt6\) asymptotically (\(\Delta s/X_n\to0\) slowly) |
| \(D_0=a=\lceil\sqrt n\rceil\) | \(2^{16609.6}\) | \(2^{16608.64}\) | \(2^{16609.79}\) | \(77\) | \(0.4225\) (\(\to2/\sqrt{24}=0.4082\)) | **NO** (\(2^{(2C_G/\alpha)X_n}\)) | \(\sqrt{6+2C_G}\) for \(\kappa=1\) |
| \(D_0=n\) | \(2^{33219.3}\) | \(2^{33218.28}\) | \(2^{33219.29}\) | \(2^{16615.91}\) | \(2^{16608.40}\) | **NO** (\(2^{\Theta(n\sqrt{\log n})}\)) | not \(L[1/2,c]\) (super-\(L[1/2]\)) |

Relative log\(_2\) growth factors from the same anchor run (columns `log2(term)`, `log2(e0)`, `log2(N)`, `log2(freq)` in `c12_degree_budget_output.txt`):

| Scenario | log\(_2\)(term factor) | log\(_2\)(\(e_0\) factor) | log\(_2\)(\(N/K\) factor, conservative uncombined \(r_0\)) | log\(_2\)(frequency factor) |
|---|---:|---:|---:|---:|
| \(D_0=3\) | \(1.00\) | \(0.00\) | \(0.00\) | \(0.00\) |
| \(D_0=L=33220\) | \(14.02\) | \(0.00\) | \(0.00\) | \(0.00\) |
| \(D_0=d=2^{16604.4}\) | \(16603.42\) | \(0.29\) | \(0.77\) | \(18.80\) |
| intermediate \(a/L^{1/4}\) | \(16604.94\) | \(0.71\) | \(1.92\) | \(47.14\) |
| \(D_0=a=\sqrt n\) | \(16608.64\) | \(3.21\) | \(9.13\) | \(230.64\) |
| \(D_0=n\) | \(33218.28\) | \(16612.69\) | \(49837.48\) | \(1295767.08\) |

Every entry in the second table is a bit-count offset \(\ll\sqrt n=2^{16609.64}\) (indeed even the \(D_0=n\) frequency offset \(1.3\times10^6\) is tiny compared with \(\sqrt n\)), so all polynomial/preprocessing/frequency factors remain absorbed in \(D_*=2^{O(\sqrt n)}\). By contrast the dimension column \(\Delta s\) itself reaches \(77\sqrt n\) at \(D_0=\sqrt n\) and \(2^{16615.9}\sqrt n\) at \(D_0=n\).

Threshold trend across \(n\) (from the script, \(C_G=1\) reference; exact ceilings inflate small-\(n\) constants, while the limits are visible as \(n\) grows):

| \(n\) | \(L\) | \(g\) | \(D_0=d:\ \Delta s/\sqrt n\) | \(D_0=\sqrt n:\ \Delta s/\sqrt n\) | \(D_0=\sqrt n:\ \Delta s/X_n\) | \(D_0=n:\ \Delta s/\sqrt n\) |
|---|---:|---:|---:|---:|---:|---:|
| \(10^6\) | 20 | 1 | 3.285 | 2.997 | 0.6701 | 3000 |
| \(10^{100}\) | 333 | 4 | 2.416 | 9 | 0.4932 | \(2^{169.27}\) |
| \(10^{10000}\) | 33220 | 38 | 2.07 | 77 | 0.4225 | \(2^{16615.91}\) |

### 3.2 Leading-constant calculation

With \(d\sim\alpha\sqrt{n/L}\), the TeX clock (4.1 in `NOTE.md`) becomes
\[
\limsup\frac{\log_2T}{X_n}
\le
\max\left\{\frac{10}{\alpha},\;
\frac6\alpha+\frac\alpha4+\frac{C_G\Delta s}{X_n}\right\},\qquad
\Delta s=(D_0-1)(2g+1). \tag{15}
\]
Since \(g\sim\sqrt L/\alpha\), for \(D_0=\kappa\sqrt n\):
\[
\frac{\Delta s}{X_n}\longrightarrow\frac{2\kappa}{\alpha},
\]
so (15) is \(\max\{10/\alpha,(6+2C_G\kappa)/\alpha+\alpha/4\}\), minimized at \(\alpha=2\sqrt{6+2C_G\kappa}\) with value
\[
\sqrt{6+2C_G\kappa}. \tag{16}
\]
For \(D_0=o(\sqrt n)\), \(\Delta s/X_n\to0\) (even if \(D_0=\omega(\sqrt{n/L})\) so the factor is not absorbed in \(D_*\)), and the optimized constant remains \(\sqrt6\). For \(D_0=O(\sqrt{n/L})\), the factor is absorbed in \(D_*\) and the published \(\sqrt6\) bound stands with a larger hidden constant. Scalar Zhang baseline \(\sqrt{12}\) is recovered at \(\sqrt{6+2C_G\kappa}=\sqrt{12}\), i.e. \(\kappa=3/C_G\), i.e. \(D_0=(3/C_G)\sqrt n\), **conditional on the numerical value of \(C_G\)**; for larger \(D_0\) the bound exceeds \(\sqrt{12}\), and for \(D_0=n\) it is super-\(L[1/2]\) (normalized shift \(\sim2\sqrt n/\alpha\to\infty\)). The TeX only supplies \(C_G=O(1)\) as an unspecified positive absolute constant; no numerical \(C_G\) is claimed here. Script table [1d] illustrates with \(C_G=1\): \(\kappa=0,0.1,1,3\) gives constants \(2.44949,2.48998,2.82843,3.46410\).

---

## 4. Repeated ordinary nets and hidden exponentials in dimension

Although \(W_w^{2(k-j)}(W_{w+e}W_{w-e})^j\) has only three distinct net arguments, the TeX normal form (`search.tex` eq. (4.6)) is a product of \(h_0\) ordinary-net factors \(W_{v_\mu(x)}\) counted with multiplicity. Under `tate.tex` each factor becomes a theta series \(\Theta(Z_{v_\mu}^*,t)\) with an independent angle index; under `shells.tex` each angle coordinate gets its own base-\(B\) digit variables (\(2m_y+1\) variables, ordinary theta levels \(g\)). For a repeated power \(W_w^m\), the product \(\Theta(Z_w,t)^m\) has \(m\) summation indices \(l_1,\dots,l_m\) with exponent \(\sum T_{l_i}\); it cannot be reduced to one angle variable with a quadratic exponent of the same form without a new convolution/powering lemma and table (not present in Zhang's TeX). Therefore the multiplicity \(2k\) in (10) is charged in \(s_{\rm var}\), giving
\[
\Delta s_{\rm var}=(D_0-1)(2g+1),\qquad
\text{local Gaussian factor }2^{C_G\Delta s_{\rm var}}. \tag{17}
\]
Counting only distinct nets would be an unproved optimistic model; within the stated TeX pipeline, the first unabsorbed factor is (17).

Other hidden exponential factors checked:
* \(2^s\) branch choices in `tate.tex`: \(s=\text{rank}\in\{2,4\}\), independent of \(D_0\).
* Slope/sign choices \((2g+4)^{h_1}\), tubes/paths from `windows.tex`: \(h_1\le m\le\lceil d/2\rceil\), independent of \(D_0\); their logarithms contribute \(O(h_1\log g)=O(\sqrt{n/\log n}\log\log n)=o(\sqrt n)\).
* Frequency count \(N_f\): extra low-table coordinate count \(D_0^{O(g)}\) is a later obstruction at \(\log D_0=\omega(\sqrt n/g)\), i.e. \(D_0=2^{\omega(\sqrt{n/\log n})}\), far beyond the dimension obstruction.
* Constants \(C\), \(U_Z\), \(D_Z\) in `arithmetic.tex`: polynomial/log in \(D_0\) inside \(D_*\), absorbed for \(D_0\le2^{O(\sqrt n)}\).

---

## 5. Exact toy checks and cost counters

`c12_degree_budget_toy.py` (standard library, deterministic) ran in 0.386 s with **854 assertions, 0 failures**; saved output is `c12_degree_budget_output.txt`.

### 5.1 Algebraic expansion and anti-double-counting
* For \(D_0=3,5,7,9\) (\(k=1,2,3,4\)), verified the collected expansion (8)–(9) against both direct evaluation of \(\psi\) and the root-product form over \(\mathbb F_{1009}\): term count \(k+1=2,3,4,5\) versus naive uncollected \(2^k=2,4,8,16\); ordinary-net multiplicity \(2k=2,4,6,8\); distinct net arguments \(3\); coefficients \(A_0,\dots,A_k\).
* Cost counters on the \(t=4\) chain with \(n_I=3,n_J=1\): \(D_0=3\) gives terms \(5\), \(h_0\le9\) (matching `C12-10`); \(D_0=5\) gives terms \(6\), \(h_0\le11\); \(h_1\) unchanged.
* Anti-double-counting invariants checked: \(W_w,W_{w+e},W_{w-e}\) are 3 net evaluations shared by all \(k+1\) monomials; \(C_{|d|,v}\) is one factor per Ward step, not \(k+1\); fixed \(\psi\)-bases are \(3\) (rank 2) or \(10\) (rank 4), not multiplied by \(k+1\); expansion \(A_j\) costs \(O(k^2)\) field ops, not \(k+1\) exponentiations; powers \(Y^{k-j}Z^j\) are generated incrementally in \(O(k)\) multiplications.

### 5.2 Degree-3 finite-field instance
\(E:y^2=x^3+4/\mathbb F_{13}\), \(\phi=1-\zeta\), \(K=(0,2)\), \(x(K)=0\), \(c=11\), \(\operatorname{tr}\phi=3\), paired \(R=((2,5),(8,10))\). On the grid \([-3,3]^2\): 49 vectors, \(R_v=O\): 3, kernel hits: 4, negatives: 33, \(v=0\): 1, 0 failures; \(J\)-covariance, kernel expansion, both scalar-composition orders \(d=1,3\), gate chain \((-3I,-J)\) support 25 checks/1 solution/0 failures; \(T=-3I-J=\pi_{13}-1\) annihilates all \(E(\mathbb F_{13})\) points.

### 5.3 Degree-5 finite-field instance (new)
\(E:y^2=x^3+x/\mathbb F_{101}\), \(i=10\pmod{101}\) (\(i^2=-1\)), \(\phi=1+2i\) of norm 5, trace \(t=2\), \(c=1+2i=21\), \(\#E(\mathbb F_{101})=100\). Kernel points \((23,26),(23,75),(78,43),(78,58)\), \(x\)-roots \(23,78\), \(\psi(x)=x^2+77\) (trace zero: \(23+78\equiv0\), \(23\cdot78\equiv77\)), paired \(R=((3,38),(44,40))\). On \([-3,3]^2\): 49 vectors, \(R_v=O\): 1, kernel hits: 4, negatives: 33, \(v=0\): 1, 0 failures; verified (6), (8)–(9), (11), both scalar-composition orders \(d=1,3,5\), \(v=0\) limit \(c=21\), gate support for chain \((-5I,+5J)\) (25 grid vectors, 1 solution, 0 failures), and \(T=-5I+5J=10i=\pi-1\) annihilates all 100 points. Wrong controls: \(c=1\) mismatches 24/24, dropping one kernel root mismatches 24/24.

---

## 6. What is proved, conditional, or only toy

**Proved (algebra / exact identities):**
1. Sigma identity (1), general odd-\(D_0\) covariance (2)–(4), paired \(J\)-identity (6)–(7) under the stated separable/rational-kernel/nonzero-fixed-base hypotheses.
2. Kernel expansion (8)–(10): exactly \(k+1\) monomials, \(2k\) ordinary-net multiplicity, three distinct net arguments, \(O(k^2)\) coefficient computation from \(\psi\); Ward formula (11), term count (12), \(h_0/h_1\) (13), both scalar-composition identities (14), fixed-base counts independent of \(D_0\).
3. Exact finite-field checks only at \(D_0=3\) (\(\mathbb F_{13}\)) and \(D_0=5\) (\(\mathbb F_{101}\)), plus algebraic expansion tests \(D_0\le9\).

**Conditional on Zhang's framework and hypotheses:**
1. All `tate.tex`/`shells.tex`/`lifting.tex`/`arithmetic.tex`/`windows.tex`/`gaussian.tex` cost inequalities (e.g. \(e_0,K,N,W,N_f\), \(s_{\rm var}\) dimension count) and the resulting \(D_*\) ledger; Zhang's Theorem 1.2 analytic pipeline is not independently verified here.
2. Existence of an \(\mathbb F_p\)-rational odd-degree endomorphism/kernel polynomial for the curve family, nonzero admissibility/fixed bases, \(p\nmid D_0\), \(p\nmid Y\); polynomial-time kernel factoring (randomized Cantor–Zassenhaus or GRH/supplied kernel polynomial); finding/constructing \(\phi\) in a growing CM order/class group is charged as \(P_{\rm pre}(D_0,n)\) and uniform bounds across growing discriminants are **not** established.
3. The constant \(C_G>0\) in the Gaussian dimension bound \(2^{O(s)}\) is implicit in the TeX; its numerical value is not supplied. Consequently statements like "leading constant becomes \(\sqrt{6+2C_G\kappa}\)" and "equals \(\sqrt{12}\) at \(D_0=(3/C_G)\sqrt n\)" are symbolic until a numerical \(C_G\) is extracted.

**Toy/illustrative only:** all finite-field examples (small primes \(p\le101\), rank 2 only in this script), numerical anchor values at \(n=10^{10000}\) with \(C_G=1\) illustrations, and any suggestion that repeated nets could be combined to avoid dimension growth (not proved; outside the TeX normal form).

**Non-claims:** No all-CM theorem, no uniform growing-discriminant endomorphism theorem, no generic-curve improvement, no \(O(n^{1/3})\) bound, no practical attack, no Lean formalization.

---

## 7. Files

* `C12_DEGREE_BUDGET_OPTION.md` — this derivation, degree budget ledger, substitutions, verdict, scope.
* `c12_degree_budget_toy.py` — deterministic standard-library ledger + finite-field toy script (runtime <1 s).
* `c12_degree_budget_output.txt` — saved output (`checks=854, fails=0`, runtime 0.386 s).
