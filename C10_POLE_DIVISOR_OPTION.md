# C10 Idea 4 — Exact pole-divisor accounting for net denominators

**Date:** 16 Dec 2026  
**Scope:** Ordinary prime-field ECDLP, Zhang `ec-dlog-sqrt12` §§3.1–3.3, 4.3, 5, 7, 8.  
**Deliverables:** this note, `c10_pole_divisor_toy.py`, `c10_pole_divisor_output.txt`.

## 0. Bottom line

Exact pole-divisor accounting **does** remove the universal \(D^{H^2}\)-style overclearing of the net factors:

* For a net weight \(W_v\) (with \(m_i=|v_i|\), \(\varepsilon_i=\operatorname{sgn}(v_i)\)):
  * every \(E_j=Z_j^2\) exponent is **0**, not \(H^2\);
  * for each pair \(p<q\), the minimal base-ring exponent of \(x_q-x_p\) is
    \[
      e_{pq}(v)=[v_pv_q]_+-\mathbf 1\{\operatorname{supp}(v)=\{p,q\},\ v_p=v_q\},
    \]
    interpreted as \(0\) if the right side is \(\le 0\).  The indicator is a genuine numerator-zero exception: at \(R_p+R_q=O\) with \(v_p=v_q=m\) and no other active coordinate, the sigma numerator vanishes simply and the pole order drops from \(m^2\) to \(m^2-1\).
* For the regularized quotient \(C_{b,v}\), every \(E_j\) exponent is **0** and the pair exponent is
  \[
      e^{C}_{pq}(v,b)=(b^2-1)[v_pv_q]_+.
  \]
  The pair-equal exception cancels between \(W_{bv}\) and \(W_v\).

This replaces the universal per-factor exponent \(H^2\) (for \(W_v\)) or \((H+2)^2b^2\) (for \(C_{b,v}\)) by a sparse, locally computed vector.  The resulting common clearing polynomial has weighted degree \(\le e_{0,\mathrm{loc}}/2\) and cleared products have weighted degree \(O(e_{0,\mathrm{loc}})\), with **no \(s^2\) multiplier**; compare the paper's \(30s^2e_0\) weighted-degree bound and \(K\ge128s^2(e_0+1)\).

**Cost verdict.** This is a real algebraic cleanup and reduces \(K\), the interpolation degree, node counts and \(K\)-dependent CRT parameters by polynomial-in-\(s\) factors (leading \(K\) factor \(\approx s^2\), \(N\) factor \(\approx s^6\)).  It does **not** touch the catastrophic secp256k1 denominator blow-up:
\[
   H_1=\left\lfloor\frac{(4B)^2}{12}\right\rfloor=5{,}726{,}797{,}825,
\]
its \(\sim 1.97\times10^{11}\)-bit (tens of GB) level-1 determinant denominator bound, \(D_{\mathrm w}\), \(M_0\), the \(Y^4\) frequency count, the \(Y\)-powers in \(T\le D_*(Y^{10}+Y^6n^{d/2})\), or the leading constant \(\sqrt{12}\).  Those come from Lemma 6.1's rational weight system, whose dimensions depend only on \(B\) and per-level coordinate counts, not on net denominators or \(K\).  Exact pole accounting therefore **does not rescue practical secp256k1** and changes only lower-order/constant factors in the asymptotic \(D_*\) envelope.  No \(O(n^{1/3})\) or ECDLP improvement is claimed.

---

## 1. Exact denominator algebra

### 1.1 Source correction to the extracted PDF

The official TeX (`zhang_tex/nets.tex`, eq. `eq:conf`) has the factor
\(\prod_i(-\varepsilon_i Z_i)^{h_i}\) in the **numerator**:
\[
 W_v=(-1)^{\sum_i h_i}\prod_i\varepsilon_i^{m_i u+\sum_{j>i}m_i m_j}
 \frac{\det\mathcal M\prod_i(-\varepsilon_iZ_i)^{h_i}}
 {\prod_{i<j,\ \varepsilon_i=\varepsilon_j}(x_j-x_i)^{m_im_j}},
\tag{1.1}
\]
where \(m_i=|v_i|\), \(h_i=\binom{m_i}{2}\), \(u=\sum_i m_i\), and \(\mathcal M\) is the confluent matrix
\(\mathcal M_{(i,h),j}=[w^h]f_j(x_i+w,\eta_i(w))\).
The plain-text PDF extraction put \(\prod(-\varepsilon_iZ_i)^{h_i}\) in the denominator; all derivations below use (1.1).

The coefficients \(b_h\) of \(\eta_i(w)=\sum_h b_hw^h\) satisfy
\[
 b_h=\frac{\varepsilon_iZ_i}{E_i}\Bigl([w^h]N(x_i+w)-a_1b_{h-1}-\sum_{j=1}^{h-1}b_jb_{h-j}\Bigr)
 =\frac{\varepsilon_i}{Z_i}\Bigl(\cdots\Bigr).
\]
In the generic characteristic-zero function field \(b_h\) has exact \(Z_i\)-denominator \(Z_i^{2h-1}\) (hence \(E_i\)-denominator exponent \(h\)), although the paper's induction uses the looser \(E_i^{2h-1}\).

### 1.2 Valuation at \(E_j=0\) (\(2\)-torsion points)

At a generic point of the divisor \(Z_j=0\) (with all other points generic), the original sigma formula
\[
 W_v=\frac{\sigma(\sum_k v_kz_k)}
 {\prod_k\sigma(z_k)^{A_k(v)}\prod_{i<k}\sigma(z_i+z_k)^{v_iv_k}}
\]
has no vanishing \(\sigma(z_j)\) or \(\sigma(z_j+z_k)\), and the numerator does not vanish generically because the other \(R_k\) are generic.  Thus \(W_v\) is **regular** along \(Z_j=0\).  The apparent \(Z_j\)-poles of \(\det\mathcal M\) are exactly canceled by the numerator \(\prod(-\varepsilon_jZ_j)^{h_j}\) in (1.1).  Algebraically,
\[
 N_v:=\det\mathcal M\prod_i(-\varepsilon_iZ_i)^{h_i}\in\mathcal A
 \quad\text{(or in the localized affine net ring)},\qquad
 E_j\text{-exponent of }W_v=0.
\]
For rank 1, \(W_{me}=\psi_m\): \(\psi_m=P_m(x)\) for odd \(m\), \(Z P_m(x)\) for even \(m\), with no \(Z\)-denominator at all.  For \(C_{b,v}\), both \(W_{bv}\) and \(W_v\) have the same parity at \(Z_j=0\) because \(b\) is odd; their zero orders cancel and the quotient is regular.  Hence all \(E_j\) exponents of \(C_{b,v}\) are also \(0\).

### 1.3 Pair divisors: collision vs negation, and the pair-equal exception

For \(p<q\), the base factor \(x_q-x_p\) vanishes on two components in the product curve:

* **collision** \(C^+_{pq}: R_p=R_q\) (same branch);
* **negation** \(C^-_{pq}: R_p+R_q=O\), i.e. \(x_p=x_q\), \(y_p+y_q+L(x_p)=0\).

**Collision.** Along \(C^+_{pq}\) (generic point, \(2R_p\ne O\)), the sigma formula is regular.  The confluent determinant vanishes to order \(m_pm_q\), canceling the \((x_q-x_p)^{m_pm_q}\) in (1.1).  Thus \(W_v\) has no pole on \(C^+_{pq}\); if \(v_p=-v_q\) and the support is \(\{p,q\}\), it even has a zero there.

**Negation.** Along \(C^-_{pq}\), \(z_q=-z_p\) and
\[
 \sum_kv_kz_k=(v_p-v_q)z_p+\sum_{k\ne p,q}v_kz_k .
\]
Generically this does not vanish: the denominator factor \(\sigma(z_p+z_q)^{v_pv_q}\) gives a pole of order \(v_pv_q\) when \(v_pv_q>0\).  The one exception is
\[
 \operatorname{supp}(v)=\{p,q\},\qquad v_p=v_q=m>0
\]
(or both \(=-m\)): then \(\sum_kv_kz_k=m(z_p+z_q)\), so the numerator \(\sigma\) vanishes simply, and the pole order is \(m^2-1\), not \(m^2\).  Consequently
\[
 \operatorname{ord}_{C^-_{pq}}(W_v)
 =-\Bigl([v_pv_q]_+-\mathbf 1\{\operatorname{supp}(v)=\{p,q\},\ v_p=v_q\}\Bigr).
\tag{1.2}
\]
When the pair is inactive or opposite-sign, the order on \(C^-_{pq}\) is zero or positive.

**Minimal base-ring pair exponent.** A polynomial in the base ring cannot distinguish \(C^+_{pq}\) from \(C^-_{pq}\): both lie in \(x_q-x_p=0\).  The exact minimal exponent of the base factor \(x_q-x_p\) in a denominator clearing \(W_v\) is therefore
\[
 e_{pq}(v)=\max\!\Bigl(0,\ [v_pv_q]_+-\mathbf 1\{\operatorname{supp}(v)=\{p,q\},\ v_p=v_q\}\Bigr).
\tag{1.3}
\]
(Using the \(y\)-dependent factor \(Z_p+Z_q\) would distinguish the negation component, but it has extra zeros where \(W_v\) has no pole, depends on the branch, and is not a base polynomial; it can also vanish at \(S=1\).  The paper's base factor \(x_q-x_p\) is the right one for the common degeneration.)

Thus
\[
 Q_v:=\prod_{p<q}(x_q-x_p)^{e_{pq}(v)},\qquad Q_vW_v\in\mathcal A,\qquad
 \text{all }E_j\text{ exponents}=0.
\tag{1.4}
\]
For \(v=(2,2)\) on two points, (1.1) has raw denominator \((x_2-x_1)^4\), but numerator order 1 on \(R_2=-R_1\), so \(e_{12}=3\).

**Exact quotient exponents.** From the sigma quotient,
\[
 C_{b,v}=\frac{W_{bv}}{W_v}
 =\frac{\sigma(bZ_v)/\sigma(Z_v)}
 {\prod_j\sigma(z_j)^{(b^2-1)A_j(v)}
  \prod_{i<j}\sigma(z_i+z_j)^{(b^2-1)v_iv_j}}.
\tag{1.5}
\]
On \(C^-_{pq}\) the \(\sigma(bf\cdot)\) ratio is finite nonzero generically, including the pair-equal support case (where \(\sigma(bms)/\sigma(ms)\to b\)), so
\[
 e^C_{pq}(v,b)=(b^2-1)[v_pv_q]_+,\qquad
 Q_{C,b,v}:=\prod_{p<q}(x_q-x_p)^{e^C_{pq}(v,b)},\qquad Q_{C,b,v}C_{b,v}\in\mathcal A.
\tag{1.6}
\]
No pair-equal \(-1\) correction survives in \(C_{b,v}\).  The \(E_j\) exponents are again zero.

### 1.4 Cleared weighted degrees

Use the paper's weights: base indeterminates weight 1, \(y_j\) weight 2; \(E_j=4N(x_j)+L(x_j)^2\) has weighted degree 3, and each pair factor \(x_q-x_p\) weight 1.

* For \(W_v\) with \(u=\|v\|_1=\sum_i|v_i|\), the raw denominator in (1.1) is canceled by \(Q_v\) up to the possible single factor \(x_q-x_p\) in the pair-equal exception.  The paper's row scaling (rows multiplied by \(E_i^{2h}\), entries weighted degree \(\le16u\), determinant \(u\) rows) gives
  \[
   \operatorname{wt\,deg}(Q_vW_v)\le 16u^2\le 16H^2
  \tag{1.7}
  \]
  independently of the ambient rank \(s\) and of all zero coordinates.  (The bound is conservative; toy exact local weighted degrees are much smaller, e.g. \(5\) for \(v=(2,2)\), \(s=2,H=4\).)
* For \(C_{b,v}\), writing \(N_w=Q_wW_w\in\mathcal A\),
  \[
   Q_{C,b,v}C_{b,v}=\frac{N_{bv}}{N_v}
  \]
  is regular on the affine product (the quotient formula extends through zeros of \(W_v\) by (3.7)).  Hence
  \[
   \operatorname{wt\,deg}(Q_{C,b,v}C_{b,v})\le 16(b\|v\|_1)^2.
  \tag{1.8}
  \]

Compare the universal bounds:
\[
 D^{H^2}W_v,\qquad D^{(H+2)^2b^2}C_{b,v},\qquad
 D=\prod_jE_j\prod_{i<j}(x_j-x_i).
\]
For \(D^{e}\) the weighted degree is
\[
 e\Bigl(3s+\binom{s}{2}\Bigr)=O(e\,s^2),
\]
so the universal clearing charges \(H^2\) (or \((H+2)^2b^2\)) to every one of the \(s+\binom{s}{2}\) factors, whereas (1.4)/(1.6) charge \(s\) zero exponents and only active same-sign pair exponents summing to at most \(u^2/2\).

### 1.5 Actual §4.3 point columns

In §4.3 the new net has rank \(s=O(a+gd)=O(\sqrt n)\) (for secp256k1 \(a+gd\le36\); the paper does not fix the numerical constant in \(O(\cdot)\)).  Its columns are
\[
 t_1=e_1,\quad
 t_j=(B^{\,j-1}+c_j)e_1\ \text{(ordinary)},\quad
 t_j=Y^{\,j-1}e_2+c_je_1\ \text{(quotient)},
\]
with shifts \(c_j\in\{0,\dots,2j-1\}\) chosen so that all new points
\[
 R'_j=[t_j]P\quad\text{or}\quad [t_j]Q=[Y^{j-1}]Q+[c_j]P
\]
are distinct, none is \(O\), none is the negative of a previous point, and \(Z_j'\ne0\) in the odd block.  The coefficient of the first column is correspondingly shifted so the represented original index is unchanged.

Consequences for the denominator vector:

1. At the specialization \(S=1\), all \(R'_j\) have distinct \(x\)-coordinates and are nonzero non-2-torsion points.  Therefore all factors \(x_p(1)-x_q(1)\) and \(E_j(1)=Z_j'(1)^2\) are units in \(k\); there is no numerical pole at the answer point.
2. The polynomial family \(x_j(S)=\xi_j+(x_j-\xi_j)S\) has distinct values at \(S=0\) (by \(u_j\) distinct up to inversion) and at \(S=1\).  Each \(x_p(S)-x_q(S)\) is linear in \(S\); its root lies where the two curves collide or negate along a branch.  The branch-independent clearing factor \(x_p(S)-x_q(S)\) covers both possibilities, with exponent \(M_{pq}\) below.
3. The index vector in new coordinates, \(v_\mu(x)=v_{\mu,0}+\sum_jx_jv'_{\mu,j}\), depends on the convolution of the endpoint base-\(Y\) digits with the input base-\(B\) digits.  The exact local exponents are read directly from its coordinates; the shifted-multiple choices \(t_j\) affect only the affine forms \(v_\mu(x)\) (and the first coordinate shift), not the valuation formulas (1.3)/(1.6).  The paper's sphere bound is formed coordinatewise; for each factor with coordinate bounds \(A_p\ge\max_{\|x\|_2=\sqrt J}|v_p(x)|\),
   \[
    \sum_p A_p\le\|v_0\|_1+\sqrt J\sum_j\|v'_j\|_1\le H_W
   \]
   (and analogously \(\le H_C\) for quotient indices \(w_\nu(x)\)).  This is the same coordinatewise bound recipe as in §4.3, and it yields the sum bound used next without iterating the sphere.

---

## 2. Common clearing of one query sum and modified \(K\)

Fix one sum of the form (4.6):
\[
 \sum_{\|x\|^2=J}\prod_{\mu=1}^{h_0}W_{v_\mu(x)}
 \prod_{\nu=1}^{h_1}C_{b_\nu,w_\nu(x)}\prod_\rho c_\rho^{Q_\rho(x)} .
\tag{2.1}
\]
For a term \(x\), let
\[
 E_{pq}(x)=\sum_{\mu=1}^{h_0}e^{W}_{pq}(v_\mu(x))
 +\sum_{\nu=1}^{h_1}(b_\nu^2-1)[(w_\nu)_p(x)(w_\nu)_q(x)]_+,
\]
and set
\[
 M_{pq}=\max_{\|x\|^2=J}E_{pq}(x),\qquad
 Q(S)=\prod_{p<q}\bigl(x_q(S)-x_p(S)\bigr)^{M_{pq}}.
\tag{2.2}
\]
No \(E_j(S)\) factors are included.  Since \(M_{pq}\ge E_{pq}(x)\), every term \(Q(S)\prod W\prod C\) lies in the free \(\mathcal A\)-basis (the constants \(c_\rho^{Q_\rho(x)}\) are kept as constants in \(k\), exactly as in §5.1).

Use \(e\le[v_pv_q]_+\) for every factor (ignoring the helpful pair-equal \(-1\)) and the coordinate bounds \(A_p,B_p\):
\[
 \sum_{p<q}M_{pq}
 \le \sum_{\mu}\sum_{p<q}A_p^\mu A_q^\mu
    +\sum_\nu b_\nu^2\sum_{p<q}B_p^\nu B_q^\nu
 \le \frac12\Bigl(h_0H_W^2+H_C^2\sum_\nu b_\nu^2\Bigr).
\]
Define
\[
 e_{0,\mathrm{loc}}:=h_0H_W^2+H_C^2\sum_{\nu=1}^{h_1}b_\nu^2
 \ \le\ e_0=h_0H_W^2+(H_C+2)^2\sum_\nu b_\nu^2 .
\tag{2.3}
\]
Then \(\operatorname{wt\,deg}Q(S)\le e_{0,\mathrm{loc}}/2\).  For each term \(x\), writing \(D_x\) for its individual local pair denominator (exponents \(E_{pq}(x)\)), (1.7)–(1.8) give
\[
 \operatorname{wt\,deg}(D_x\prod W\prod C)\le 16e_{0,\mathrm{loc}}.
\]
Hence
\[
 \operatorname{wt\,deg}\Bigl(Q(S)\prod W_{v_\mu(x)}\prod C_{b_\nu,w_\nu(x)}\Bigr)
 \le \frac12e_{0,\mathrm{loc}}+16e_{0,\mathrm{loc}}=16.5\,e_{0,\mathrm{loc}}.
\tag{2.4}
\]
After summing over \(x\), projecting to the free basis, and substituting \(S\) (each base indeterminate becomes a polynomial of degree at most 2 in \(S\)):
\[
 G_{\mathrm{loc}}(S)=Q(S)\cdot(\text{sum \eqref{2.1}}),\qquad
 \deg G_{\mathrm{loc}}\le 33\,e_{0,\mathrm{loc}}.
\tag{2.5}
\]
Therefore one may replace (5.2) by
\[
 K_{\mathrm{loc}}=\left\lceil\max\bigl(4Y^2,\ 34(e_{0,\mathrm{loc}}+1)\bigr)\right\rceil,
 \qquad \deg G_{\mathrm{loc}}\le K_{\mathrm{loc}},
\tag{2.6}
\]
and \(K_{\mathrm{loc}}\le K_{\mathrm{paper}}\) since \(34\le128s^2\) and \(e_{0,\mathrm{loc}}\le e_0\).

**Branch interpolation and final division.**  Put
\[
 W_{\varepsilon,\mathrm{loc}}(S)
 =Q(S)\prod_{i=1}^s\frac{y_i-Y_i^{-\varepsilon_i}(S)}
 {Y_i^{\varepsilon_i}(S)-Y_i^{-\varepsilon_i}(S)}.
\]
Nothing in the two-point interpolation proof uses \(D^{e_0}\) except that the multiplier is independent of the ordinates \(Y_i\) and nonzero at \(S=1\); \(Q(S)\) satisfies both.  Thus
\[
 G_{\mathrm{loc}}=\sum_\varepsilon W_{\varepsilon,\mathrm{loc}}H_\varepsilon,
 \qquad
 \text{answer}=\frac{G_{\mathrm{loc}}(1)}{Q(1)},\qquad
 Q(1)=\prod_{p<q}(x_q-x_p)^{M_{pq}}\ne0
\]
because the shifts keep all \(x_q(1)-x_p(1)\ne0\).  The final division is in \(k^\times\).

**Important distinction.**  \(e_{0,\mathrm{loc}}\) is essentially \(e_0\): only the harmless \(+2\) in \((H_C+2)^2\) is removed.  The paper's worst-case norm bounds \(H_W\asymp YD_*\), \(H_C\le D_*\), \(h_0\le4d-1\), \(h_1\le d\), \(b_\nu\le Y\) are unchanged.  The gain is that \(K\) no longer has the factor \(128s^2\) attached to \(e_0\) and the degree is \(O(e_{0,\mathrm{loc}})\) rather than \(O(s^2e_0)\).

---

## 3. Exact toy computations

`c10_pole_divisor_toy.py` runs deterministically in ~40 s (recorded in `c10_pole_divisor_output.txt`; under the 2-minute cap).  It separates:

### 3.1 Symbolic identity over \(\mathbb Q\)

Curve \(y^2=x^3-x\) (two-torsion roots \(0,\pm1\)).  All \(W_v\) are built from the official TeX confluent determinant (1.1), with exact SymPy rational arithmetic; cleared polynomials are reduced modulo \(y_i^2=x_i^3-x_i\) to the free basis and weighted degrees/coefficient bit heights are computed.

Selected outcomes (full table in the output file):

| rank | \(v\) | \(H\) | raw den. exp. | exact local exp. | local \(Q\) wt | local cleared wt / bits | universal exp. \(H^2\) | universal cleared wt / bits |
|---|---:|---:|---|---|---:|---:|---:|---:|
| 1 | (1,) | 1 | 0 | 0 | 0 | 0 / 1 | 1 | 3 / 3 |
| 1 | (4,) | 4 | 0 | 0 | 0 | 8 / 5 | 16 | 56 / 49 |
| 2 | (1,1) | 2 | 01:1 | 0 | 0 | 0 / 1 | 4 | 28 / 24 |
| 2 | (2,1) | 3 | 01:2 | 01:2 | 2 | 4 / 2 | 9 | 65 / 58 |
| 2 | (2,2) | 4 | 01:4 | 01:3 | 3 | 5 / 3 | 16 | 114 / 104 |
| 2 | (3,1) | 4 | 01:3 | 01:3 | 3 | 7 / 4 | 16 | 116 / - |
| 3 | (1,1,1) | 3 | 01:1,02:1,12:1 | same | 3 | 3 / 1 | 9 | 108 / - |
| 3 | (2,2,1) | 5 | 01:4,02:2,12:2 | same | 8 | 9 / 5 | 25 | 301 / - |

* All 36 symbolic checks pass: every local \(Q_vW_v\) reduces to a polynomial in \(\mathcal A\), and the normalized identities \(W_v=L_v/Q_v=(D^{H^2}W_v)/D^{H^2}\) hold.  The "universal cleared wt/bits" entries for rank1/selected rank2 are fully expanded SymPy checks; rank3 entries use the exact product identity \(D^{H^2}W_v=(D^{H^2}/Q_v)L_v\) and its weighted degree.  The bit count is the maximum coefficient bit length of the reduced polynomial.
* **Collision/negation branch controls** (substitute \(x_2=x_1+\delta\) and the curve series branch \(y_2(\delta)\) for \(y_2(0)=\pm y_1\)): all 6 rank-2 cases pass.  For example \(v=(2,1)\): denominator order 2, numerator order 0 on negation \(\Rightarrow\) pole 2, matching local exponent 2; on collision numerator order 2 and denominator order 2 \(\Rightarrow\) pole 0.  For \(v=(2,2)\): raw denominator order 4, numerator order 1 on negation \(\Rightarrow\) pole 3, local exponent 3; collision pole 0.  For \(v=(1,1)\): both numerator/denominator order 1 on negation \(\Rightarrow\) pole 0, matching \(W_{e_1+e_2}=1\).  This verifies the pair-equal exception and the "distinct vs negated" distinction.
* Tangent/double-point control: \(W_{2e_i}=Z_i\) was also checked over \(\mathbb F_{13}\) and \(\mathbb F_{101}\).

### 3.2 Symbolic \(C_{b,v}\)

For fixed curve \(y^2=x^3-x\), the division-free definition (3.5) was evaluated exactly:

| case | \(b\) | \(H\) | raw/quotient denominator | exact local \(Q_C\) exp. | universal exponent \((H+2)^2b^2\) | local cleared wt / bits |
|---|---:|---:|---|---:|---:|---:|
| rank1 \(v=(1,)\) | 3 | 1 | 1 | 0 | 81 | 4 / 3 |
| rank1 \(v=(1,)\) | 5 | 1 | 1 | 0 | 225 | 12 / 9 |
| rank2 \(v=(1,1)\) | 3 | 2 | \((x_1-x_2)^8\) | 01:8 | 144 | 13 / 10 |

All 6 symbolic C checks pass: \(Q_CC\in\mathcal A\) reduces to a polynomial and \(C=(Q_CC)/Q_C\).  For rank2 \(v=(1,1)\), \(b=3\), the raw quotient denominator is exactly \((x_1-x_2)^8=(b^2-1)v_1v_2\) and the local \(Q_C\) clears it; the universal exponent is \(144\) on all factors of \(D\).

### 3.3 Finite-field checks (ranks 1–3, Prop. 3.2, zero/tangent controls)

All 65 checks pass:

* **Example 3.3, \(E/\mathbb F_{13}:y^2=x^3+x+1\), \(P=(4,2)\), order 9.**  The EDS values agree with the confluent determinant for \(-5\le n\le5\); \(W_n=0\iff nP=O\) for \(0\le n\le100\).  The chain endpoints \(0,1,4,9\) reproduce the TeX table exactly:
  \[
  \begin{array}{c|rrr|r}
   i&T_0(b=1)&T_1(b=3)&T_2(b=5)&\Omega(i)\\\hline
   0&4&12&7&10\\
   1&12&9&5&0\\
   8&9&4&0&0\\
   9&12&10&8&4
  \end{array}
  \]
  and \(\Omega(i)\ne0\iff iP=O\) for \(0\le i\le30\) (including the \(i=8\) partial-product zero).
* **T101, \(E/\mathbb F_{101}:y^2=x^3+59x+6\), \(G=(78,4)\), order 107.**  Rank-1 EDS values agree with the confluent determinant for \(n=1,\dots,5\); \(W_n=0\iff nG=O\) for \(0\le n\le217\).  On points \(G,2G,3G\) the rank-2/3 addition identity (3.3) and cyclic Ward identity (3.4) pass; \(W_v=0\iff R_v=O\) passes on 24 rank-2 and 47 rank-3 small vectors, including the relation vector \(v=(1,1,-1)\) where \(G+2G-3G=O\) and \(W_v=0\).
* **\(C_{b,v}\) identities.**  On T101 rank2 \(v=(1,1)\), \(b=3,5,9\): \(W_{bv}=W_vC_{b,v}\) with nonzero values \(W_v=1, C=54,37,92\); composition \(C_{9,v}=C_{3,3v}C_{3,v}\) passes.  On E13 rank2 \(v=(2,-1)\) (where \(2P-Q=O\), \(W_v=0\)), (3.7) gives \(C_{3,v}=3X_v^4=3\).  On T101 rank3 \(v=(1,1,-1)\) (relation, \(W_v=0\)), \(C_{3,v}=3X_v^4=3\).
* **Proposition 3.2 support in ranks 2 and 3.**  On E/F13 with points \(P,2P,3P\) killed by \(M=9\) and chain \(0,1,4,9\), \(\Omega(v)\ne0\iff R_v=O\) on all 16 tested rank-2/3 vectors (including zero relations \(v=(2,-1,0)\), \((1,1,2)\), \((2,2,1)\), \((1,1,-1)\) and nonrelations).

### 3.4 Equality after normalization

For every symbolic case the test is
\[
 W_v=\frac{Q_vW_v}{Q_v},\qquad
 D^{H^2}W_v=D^{H^2}\frac{Q_vW_v}{Q_v}
 \quad\text{in the function field of }A\otimes\mathbb Q,
\]
and the reduced free-basis polynomials agree.  For \(C_{b,v}\) the corresponding normalized identities are \(C=(Q_{C,b,v}C)/Q_{C,b,v}\) and, on finite fields, \(W_{bv}=W_vC_{b,v}\) and \(C_{3,v}=3X_v^4\) at zeros.  Thus local clearing does not alter any weight; it only removes spurious universal factors.

---

## 4. Cost accounting

### 4.1 What shrinks

Let \(e_{0,\mathrm{loc}}\le e_0\) be as in (2.3).  In the leading regime \(e_0\gg Y^2\) (certainly at secp256k1 with its \(D_*\)), compare (2.6) with (5.2):
\[
 \frac{K_{\mathrm{loc}}}{K_{\mathrm{paper}}}
 \approx \frac{34}{128s^2}=\frac{0.265625}{s^2},
 \qquad
 \rho:=\frac{K_{\mathrm{paper}}}{K_{\mathrm{loc}}}\approx\frac{128s^2}{34}\approx3.765\,s^2.
\tag{4.1}
\]
The exact constant depends on the weighted-degree bound (we used the safe \(16u^2\) row-scale bound); the essential gain is the removal of the entire \(s^2\) from \(K\) and the constant drop \(128\to34\) in the \(e_0\) bound.  For \(e_0\) itself the change is only \(e_0\mapsto e_{0,\mathrm{loc}}\) (the \((H_C+2)^2\to H_C^2\) boundary term), negligible for large \(H_C\).

Downstream effects (all polynomial factors inside the paper's \(D_*\)):

* **Cleared degree:** paper \(\deg G\le60s^2e_0\); local \(\deg G_{\mathrm{loc}}\le33e_{0,\mathrm{loc}}\), a factor \(\sim1.8s^2\) reduction.
* **Interpolation nodes:** \(N=1+E_*+3Kr_0J_0\), \(C\ge\lfloor K/(2B^2)\rfloor\), \(J_0=C^2+1\).  In the dominant term \(3Kr_0J_0\sim K^3/B^4\), \(N\) shrinks by up to \(\rho^3\sim s^6\) (the \(E_*\) term shrinks less; the worst-case upper bound \(N\le Y^2D_*\) is unchanged).
* **Node arithmetic degree bounds:** \(J_0\propto K^2/B^4\) shrinks by up to \(\rho^2\); the weighted \(W=3J_0r\) and integer-reconstruction degree \(D_Z=(m-1)W\) shrink by up to \(\rho^2\) when the quadratic/top-variable bounds proportional to \(K\) dominate.
* **CRT registers:** \(U_Z=(2C+1)^sM_0^h(mM_0)^W\).  Since \(M_0\) and its bit length are unchanged, \(\log_2 U_Z\) and the number of auxiliary primes shrink by up to \(\rho^2\) in the dominant \(W\log_2(mM_0)\) term (if the \(M_0\)-term dominates); the total CRT register length \(O((D_Z+1)(\log_2(2U_Z)+\log_2\ell_{\max}+1))\) can shrink by up to \(\rho^4\sim s^8\) in the same dominant regime.  If other lower-order terms dominate, the reduction is correspondingly smaller/additive.
* **Series/linear-algebra work:** \(K^4\), \(NK\), \(N^3\) decrease by polynomial factors \(\rho^{O(1)}\).
* **Lookup/computation cost of the maxima:** computing the coordinate bounds \(A_p^\mu,B_p^\nu\) and the pair maxima costs \(O(s^2(h_0+h_1))\) scalar operations per sum (4.6), with no sphere iteration (use \(\|v_0\|_1+\lceil\sqrt J\rceil\sum_j\|v'_j\|_1\) and coordinate products).  This is negligible compared with \(K,N\) and does not offset the algebraic savings.

### 4.2 What does not shrink

* **\(e_0\) scale and norm bounds:** \(H_W\le YD_*\), \(H_C\le D_*\le D_*\), \(h_0\le4d-1\), \(h_1\le d\), \(b_\nu\le Y\) are unchanged; \(e_{0,\mathrm{loc}}\approx e_0\), only the \(+2\) constant is removed.
* **Lemma 6.1 weight denominators \(D_{\mathrm w},M_0\):** they are common denominators of the universal shell weights in \(\mathbb Q[X]/(X^{H_h+1})\oplus\mathbb Q\), with
  \[
   H_h=\left\lfloor\frac{(4B)^2h}{12}\right\rfloor=\left\lfloor\frac{4hB^2}{3}\right\rfloor,
  \]
  and determinant bit-length bound
  \[
   O\!\left((H_h+2)\,2h\log_2(1+2\sqrt{H_h})\right)
   =O(h^2B^2\log B)
  \]
  per level.  These depend only on \(B,h\) and the per-level active-coordinate counts \(h_j\), which are determined by the number of factors/quotients and digit levels \(O(\sqrt n)\), not by the net clearing exponent or \(K\).  Hence \(D_{\mathrm w}\), \(M_0\), the \(p\)-adic precision and the linear-system dimensions are **unchanged** by exact pole accounting.
* **Frequencies:** Proposition 8.1 gives \(N_f\le D_*(B^2n^{O(1)})^{2g}\le D_*Y^4\); the table sizes and level counts are tied to \(B,h_j,g\), not to the net denominator exponents.  The leading \(Y^4\) frequency factor is unchanged (some \(K\)-dependent interval lengths may shrink by polynomial factors inside \(D_*\), but no \(Y\)-power reduction is obtained).  For a worst-case frequency bound, the \(K\)-dependent factors are polynomial in \(n\) and absorbed in \(D_*\) either way.
* **\(Y\)-powers and leading constant:** \(T\le D_*(Y^{10}+Y^6n^{d/2})\) has the same \(Y^{10}\), \(Y^6n^{d/2}\) exponents; \(Y=B^g\) is fixed by (4.1); the optimization \(\max\{10/\alpha,6/\alpha+\alpha/2\}\) at \(\alpha=\sqrt{12}\) is unchanged.  Replacing \(K\) by \(K/\rho\) with \(\log_2\rho=O(\log n)=o(\sqrt n)\) changes only \(o(X_n)\) in the logarithm, so the leading constant \(\sqrt{12}\) is unchanged.
* **Phase-2 / early-abort or structural heights:** the clearing modestly lowers polynomial degrees/coefficient bit lengths of the outer cleared polynomial (toy: W rank2 (2,2) local cleared wt5/bits3 vs universal wt114/bits104; C rank2 (1,1) local wt13/bits10 vs universal clearing weighted degree ~1013), but does not affect the first-level lemma-6.1 rational systems that cause the secp denominator blow-up.

### 4.3 secp256k1 concrete numbers

From (4.1) at \(n=3+\lceil\log_2p\rceil=259\), \(p=2^{256}-2^{32}-977\):

\[
 a=17,\quad d=19,\quad g=1,\quad A_{\rm rad}=256,\quad
 B=Y=65537,\quad N_0=4B=262148,
\]
\[
 H_1=\left\lfloor\frac{N_0^2}{12}\right\rfloor=5{,}726{,}797{,}825,\qquad
 H_1+2=5{,}726{,}797{,}827.
\]
The Lemma-6.1 determinant bit-length upper bound is \(\approx1.97\times10^{11}\) bits (\(\sim24.6\) GB) at level \(h=1\), \(\approx8.11\times10^{11}\) bits (\(\sim101\) GB) at \(h=2\), and grows with \(h\).  All of this is independent of Idea 4 and remains.

The paper states \(s=O(a+gd)=O(\sqrt n)\) and does not fix the numerical constant in \(s\); \(a+gd=36\) at secp256k1.  Using the conditional audit lower bounds \(K_0=3.3188941423396572\times10^{22}\) (\(\log_2K_0=74.8131\)) and \(N_{\min}=1.4862615262787314\times10^{48}\) (\(\log_2N_{\min}=160.0242\)), the illustrative reductions from (4.1) are:

| illustrative \(s\) | \(\rho\approx K_{\rm old}/K_{\rm new}\) | \(\log_2\rho\) | \(K_0/\rho\) | \(N_{\min}/\rho^3\) | \(\log_2(N_{\rm new})\) |
|---:|---:|---:|---:|---:|---:|
| 36 | 4.88e3 | 12.25 | 6.80e18 | 1.28e37 | 123.27 |
| 72 | 1.95e4 | 14.25 | 1.70e18 | 2.00e35 | 117.27 |
| 144 | 7.81e4 | 16.25 | 4.25e17 | 3.12e33 | 111.27 |

Even the optimistic \(s=36\) case leaves \(K>6\times10^{18}\), \(N>10^{36}\), \(H_1=5.7\times10^9\), and \(M_0/D_{\mathrm w}\) bit lengths \(\sim10^{11}\) bits.  The illustrative numbers are conditional on the paper's assumptions and on the audit's interpretation of the \(C\) lower bound; they are not a new ECDLP estimate.

### 4.4 Stopping rule and practical verdict

The stopping rule in Idea 4 asks to stop if actual worst-vector exponents still saturate the uniform exponent for nearly every divisor, or if removing apparent poles requires equally expensive normalization, or if local gains are offset by lookup cost.

* **Not triggered on the algebra itself:** the local exponents are strictly and cheaply computable; they remove all \(E_j\) factors, remove inactive/opposite-sign pairs, and cap pair exponents by \(v_pv_q\) (plus the single cancellation).  The worst-case sum of local pair exponents is \(\le e_{0,\mathrm{loc}}/2\), independent of the \(s^2\) factor.  The normalization cost is low (coordinate bound products) and no branch-by-branch division is required.
* **Triggered as a fix for the huge denominator blow-up and practical ECDLP:** the \(H_1\approx5.7\times10^9\) rational system and \(D_{\mathrm w},M_0\) bit lengths are untouched.  The improvement in \(K\) and node counts is a polynomial-in-\(s\) factor (leading \(\rho\approx3.76s^2\)), i.e. \(O(\log n)\) bits in \(\log_2K,\log_2N\), absorbed in \(D_*=2^{O(\sqrt n)}\).  It cannot lower the leading constant \(\sqrt{12}\), cannot make secp256k1 remotely practical, and does not help the \(O(n^{1/3})\) target.

**Recommendation.** Record the exact local exponent formulas (1.3), (1.6) and modified \(K\) bound (2.6) as a clean constant/polynomial-factor cleanup in the §3–§5 net algebra.  Do **not** pursue Idea 4 as a standalone lever for the denominator blow-up, secp256k1 practicality, or leading-constant improvement; stop that line.  The real obstructions remain the Lemma 6.1 shell-weight dimensions and the over-\(Y^6/Y^{10}\) outer costs, not the net denominator clearing.

---

## 5. Corrections, caveats, and non-claims

1. **TeX vs PDF correction:** eq. (3.2) has \(Z_i^{h_i}\) in the numerator (TeX); the extracted PDF text misplaced it into the denominator.  All toy computations use the TeX formula and reproduce the Example 3.3 table.
2. **Pair-equal exception:** the raw confluent denominator exponent \(m_pm_q\) is not always minimal; for support exactly \(\{p,q\}\) and \(v_p=v_q\), the numerator \(\sigma((v_p-v_q)z_p+\cdots)\) contributes a simple zero at \(R_p+R_q=O\), giving exponent \(m^2-1\).  This is invisible if one only counts formula denominator factors; it is verified symbolically and by branch series in the toy.
3. **Collision vs negation:** \(x_p-x_q\) vanishes on both components; only the negation component is a pole divisor of \(W_v\).  A base polynomial clearing factor cannot separate them without \(y\)-dependent factors that have extra zeros and fail at \(S=1\); hence the minimal base exponent equals the negation-order formula (1.3).
4. **\(E_j\) factors are not needed:** the universal \(E_j^{H^2}\) charges in \(D^{H^2}\) are entirely spurious for \(W_v\) and \(C_{b,v}\); this is separate from the Lemma 6.1 \(D_{\mathrm w},M_0\) denominators, which are not net denominators and remain.
5. **Constants:** the weighted-degree bound \(16u^2\) is conservative and inherited from the paper's row scaling; the exact toy numerators/heights are far smaller.  The \(K\)-reduction constant \(34\) comes from the bounds (2.4)–(2.6); tighter constant tracking can improve the constant but not the \(s^2\) scaling or any asymptotic leading constant.
6. **Symbolic vs size extrapolation:** §§1–3 and the toy output are exact finite identities/checks.  §4.3's secp256k1 numbers combine exact parameter arithmetic, the paper's bounds, and conditional audit lower bounds with an explicitly unresolved constant in \(s=O(a+gd)\); they are size extrapolation, not a proof of an ECDLP lower bound or an \(O(n^{1/3})\) algorithm.
7. **No overclaim:** exact pole accounting gives a genuine reduction of net clearing exponent vectors and \(K\)-dependent polynomial factors, but no practical secp256k1 improvement and no asymptotic leading-constant reduction.  No \(O(n^{1/3})\)/ECDLP claim is made.
