# C12-28 — Audit: signed dyadic interval dual as an asymptotic bounded-coefficient test

**Date:** 17 Dec 2026  
**Task:** `CODEX_NEXT_IDEAS_12.md` Idea 28 ("Audit — turn the finite interval dual into an asymptotic test").  
**Predecessors consulted:** `C12_UNBOUNDED_SIGN_LOWERBOUND_OPTION.md` (Idea 20), `C11_INTERVAL_LOWERBOUND_OPTION.md` (Idea 18), `C11_INTERVAL_LOWERBOUND_AUDIT.md`, `C11_FIRST_PREFIX_OPTION.md`, and the dictionary formulas in `windows.tex` §9.2 cited there. The finite bounded-amplification results of C11-18 are used as the starting point; C12-20's unbounded-sign obstruction is respected, not overturned.

**Deliverables (only these three new files were created):**
- `C12_INTERVAL_DUAL_ASYMPTOTIC_AUDIT_OPTION.md` (this report),
- `c12_interval_dual_asymptotic_toy.py` (deterministic standard-library Python; fixed-point rational interval arithmetic at \(P=200\) decimal digits),
- `c12_interval_dual_asymptotic_output.txt` (saved transcript: **137 assertions passed, 0 failed; 3.68 s**).

No existing file was modified. No subagent or Codex request was launched.

**Evidence labels.** **PROVEN** = exact algebra or uniform analytic bound valid for all \(K\ge4\), all integer shifts and stated coefficient class. **CERT** = rigorous finite computation using fixed-point rational interval endpoints on explicit dual correlations/expansion. **TOY** = finite empirical/control computation or finite-threshold observation. **UNPROVEN** = any unbounded-sign, unrestricted-algorithm, general-curve, or leading-constant claim (none is made).

**Scope statement.** This is a restricted lower-bound audit inside the one-dimensional localized Gaussian-difference dictionary \(D_K\) extracted from `windows.tex` §9.2 and used in C11-18/C12-20, for **bounded coefficient vectors** (explicit cap \(|c_{\mathrm{col}}|\le C\), including the coarse column). It is not a lower bound for arbitrary algorithms, arbitrary affine interval systems, Zhang's full evaluator, dependent affine forms, general curves, or unbounded signed coefficients. **No \(O(n^{1/3})\), practical-ECDLP, generic-curve, all-coefficient, or leading-constant claim is made.**

---

## 0. Bottom line

| Question | Result |
|---|---|
| **Explicit dual \(y\)** (PROVEN) | Put \(L=2^K\), \(J=K+3\), \(D_K=\{0\}\cup\{2^m:0\le m\le K-2\}\) (size \(K\)). For interval \([a,a+L)\) and every \(d\in D_K\), set \(y(a+d)=+1\), \(y(a-1-d)=-1\), \(y(a+L-1-d)=+1\), \(y(a+L+d)=-1\). These \(4K\) rows are distinct for \(K\ge4\); \(\|y\|_1=4K\), and \(y^TT=2K\) exactly. This is a signed boundary difference at each dyadic distance from each endpoint. |
| **Localized correlations** (PROVEN + CERT) | \(y^Tr_j=-y^Tb_j\) exactly by reflection. Write \(g(x)=F(x)-F(x/2)\). Then \(y^Tb_j=2\sum_{d\in D_K}g(2^j(d+\tfrac12)/L)+T_j\), where \(T_j\) is the opposite-endpoint cross term. Elementary dyadic geometric estimates give \(|y^Tb_j|\le M_{\rm loc}^{\rm prov}=4\) for every \(K\ge4\) and \(1\le j\le K+3\). Interval-certified values: max localized \(|y^Tb_j|\) is \(0.883569681\) (K=4), \(1.036434899\) (K=8), \(1.036434899\) (K=16); it does **not** grow with \(K\). |
| **Coarse window** (PROVEN + CERT) | \(y^TE_0=2\sum_{d\in D_K}\phi((d+\tfrac12)/L)\) with \(\phi(t)=2F(t)+F(1-t)-F(1+t)\). Since \(0\le\phi(t)\le2t\) for \(0\le t\le9/32\) and \(\sum_{d\in D_K}(d+\tfrac12)/L\le9/16\), \(|y^TE_0|\le M_0^{\rm prov}=3\) (the elementary estimate gives \(\le9/4\)). CERT: \(2.020808368\) (K=4), \(1.867716928\) (K=8), \(1.825664178\) (K=16). It is bounded, not order \(K\), because the signed differences telescope the coarse transition across dyadic scales. |
| **Uniform bounded-coefficient theorem** (PROVEN all \(K\ge4\); CERT constants for K=4,8,16) | If \(|c_{\mathrm{col}}|\le C\) for all columns, the support has \(e\in\{0,1\}\) copies of \(E_0\) and \(m_{\rm loc}\) localized columns, then \(\|A_Sc-T\|_\infty\ge [2K-C(eM_0+m_{\rm loc}M_{\rm loc})]/(4K)\). With the proven \(M_0=3,\ M_{\rm loc}=4\), the bound is positive when \(m_{\rm loc}<K/(2C)-3/(4C)\) (for \(e=1\)); in particular \(m_{\rm loc}=\Theta(K/C)=\Theta(\log L/C)\) localized columns are necessary for uniform error below the certified positive level. Certified \(C=1,e=1\) thresholds: \(m_{\rm loc}\le6,13,29\) out of \(14,22,38\) available for K=4,8,16. |
| **Exact full expansion** (CERT) | \(E_0+\sum_{j=1}^J(b_j-r_j)=E_{\sigma_J}\) is verified on every support row (0 overlap failures out of 16/32/64 rows for K=4,8,16). The paper-sign pairing \(y^T(E_0+\sum b_j-\sum r_j)\) and \(y^TE_{\sigma_J}\) overlap with 0 gap; \(y^T(T-E_{\sigma_J})\) has upper bound \(2.331208\times10^{-23}\le4K\cdot5.828019\times10^{-24}\). The exact \(\pm1\) paper vector has full-grid residual \(\le5.828019\times10^{-24}\) at K=4 (20 rows) and K=8 (260 rows). |
| **K=4,8,16 checks** (CERT) | All columns \(j=1,\ldots,K+3\) included. \(y^TT=8,16,32\); \(\|y\|_1=16,32,64\); \(M_0=2.020808,1.867717,1.825664\); \(M_{\rm loc}=0.883570,1.036435,1.036435\). Max column interval width \(1.037635\times10^{-87}\); max correlation interval width \(2.075269\times10^{-87}\); all signs and inequalities certified with 80+ digits to spare. |
| **Shifted endpoints** (CERT + PROVEN) | Shifts \(a=1,7,-5,L-7\) at K=4,8,16: all 15/23/39 column correlation intervals are **identical** to shift 0; support remains \(4K\), \(y^TT=2K\), \(\|y\|_1=4K\). Translation invariance is exact because only relative rows \(u-a\) enter the columns. |
| **Stopping condition “single column accumulates order K”** | **Not triggered for the signed-difference dual**: all single-column correlations are bounded as K=4→8→16 (localized max/K: \(0.221,0.130,0.065\); \(E_0/K:0.505,0.234,0.114\)). **Triggered in the naive equal-weight (plus-pair) control**: \(E_0\) correlation \(7.835,15.755,31.561\) is \(1.96K,1.97K,1.97K\), and \(b_1\) grows \(0.082,0.123,0.219\). Signed exterior weights \(-1\) are essential. |
| **Cost / precision / cap ledger** | Sample size is only \(4K=O(\log L)\) rows (16/32/64 vs full grids 20/260/65,540; no full-grid iteration is needed for the dual bound). \(O(K^2)\) dictionary entries at support rows (240/736/2496). Fixed-point interval precision \(P=200\) digits, Machin \(\pi\) width \(2.22\times10^{-198}\), \(F\) Taylor cutoff \(|x|\le9\) with tail width \(10^{-110}\) for \(|x|>9\). Cap is essential: at \(C\ge2\) the uniform bound becomes nonpositive for the tested full support when all columns are counted; at \(C=4\) even the K=4 bound with E0 is nonpositive. The dual is tight against paper \(\pm1\) signs: \(\sum|c_{\mathrm{corr}}|=2K\) up to \(2.33\times10^{-23}\). |
| **Stopping verdict** | **PASS within the bounded-coefficient class; STOP outside it.** The signed dyadic dual turns the finite C11-18 dual into a uniform all-\(K\) asymptotic test with an explicit conservative constant \(m_{\rm crit}\ge K/(2C)-O(1)\), plus sharper CERT thresholds ~\(1.93K/C-O(1)\) at K=4,8,16. It does **not** handle unbounded signs (C12-20's obstruction remains), arbitrary algorithms, or general curves. No further unbounded/asymptotic claim is made. |

---

## 1. Dictionary, dual, and exact pairings

### 1.1 Dictionary and target (same restricted objects as C11-18/C12-20)

For \(L=2^K\) and \(J=K+3\) (\(A_0=4\)), let \(F(x)=\int_0^x e^{-\pi v^2}dv=\Phi(x)-\tfrac12\) (odd) and, on integer rows \(u\), with \(\beta=a-\tfrac12\) for an integer interval start \(a\):
\[
\begin{aligned}
E_0^{(a)}(u)&=F\!\Bigl(\frac{u-a+\tfrac12}{L}\Bigr)-F\!\Bigl(\frac{u-a+\tfrac12-L}{L}\Bigr),\\
b_j^{(a)}(u)&=F\!\Bigl(\frac{2^j(u-a+\tfrac12)}{L}\Bigr)-F\!\Bigl(\frac{2^{j-1}(u-a+\tfrac12)}{L}\Bigr),\\
r_j^{(a)}(u)&=F\!\Bigl(\frac{2^j(u-a+\tfrac12-L)}{L}\Bigr)-F\!\Bigl(\frac{2^{j-1}(u-a+\tfrac12-L)}{L}\Bigr),
\qquad 1\le j\le J .
\end{aligned}
\tag{1.1}
\]
\(D_K=\{E_0\}\cup\{b_j,r_j:1\le j\le J\}\), \(|D_K|=2K+7\). The target is \(T_a(u)=\mathbf 1_{a\le u<a+L}\). The exact telescoping identity is
\[
E_0^{(a)}+\sum_{j=1}^J\bigl(b_j^{(a)}-r_j^{(a)}\bigr)=E_{\sigma_J}^{(a)},
\qquad
E_{\sigma_j}^{(a)}(u)=F\!\Bigl(\frac{2^j(u-a+\tfrac12)}{L}\Bigr)-F\!\Bigl(\frac{2^j(u-a+\tfrac12-L)}{L}\Bigr).
\tag{1.2}
\]

### 1.2 Signed boundary-difference dual

Let
\[
D_K^{\rm dy}=\{0\}\cup\{2^m:0\le m\le K-2\},\qquad |D_K^{\rm dy}|=K.
\tag{1.3}
\]
For every \(d\in D_K^{\rm dy}\), define the four-row signed difference
\[
y_{a,d}=\delta_{a+d}-\delta_{a-1-d}+\delta_{a+L-1-d}-\delta_{a+L+d}.
\tag{1.4}
\]
Let \(y=y_{K,a}=\sum_{d\in D_K^{\rm dy}}y_{a,d}\).

**PROVEN (support and target pairing).** For \(K\ge4\), all \(4K\) rows are distinct: left interior \(0\le d\le L/4\), left exterior \(-L/4-1\le -1-d\le-1\), right interior \(3L/4-1\le L-1-d\le L-1\), right exterior \(L\le L+d\le5L/4\). Each weight is \(\pm1\), so
\[
\#\operatorname{supp}(y)=4K,\qquad \|y\|_1=4K,\qquad y^TT_a=2K
\tag{1.5}
\]
(the two positive inside rows contribute \(+1\) for each of the \(K\) distances; all negative rows lie outside the target). These are exact integer identities for every integer shift \(a\) and every \(K\ge4\).

### 1.3 Bounded-coefficient dual lemma

**Lemma 1.1 (PROVEN).** Let \(A_S\) be the evaluation matrix of any support \(S\subseteq D_K\), target \(t=T_a|_{\rm rows}\), and \(c\) any real coefficient vector supported on \(S\) with \(|c_{\rm col}|\le C\). For \(y\) in (1.4),
\[
\|A_Sc-t\|_\infty\ge \frac{|y^Tt-\sum_{\rm col\in S}c_{\rm col}(y^TA_{\rm col})|}{\|y\|_1}
\ge \frac{2K-\sum_{\rm col\in S}|c_{\rm col}|\,|y^TA_{\rm col}|}{4K}.
\tag{1.6}
\]
*Proof.* \(y^T(A_Sc-t)=\sum c_{\rm col}(y^TA_{\rm col})-y^Tt\); take absolute values, use \(|y^T(A_Sc-t)|\le\|y\|_1\|A_Sc-t\|_\infty\), and insert (1.5). \(\square\)

The coefficient cap is essential: this is a **bounded-amplification** statement. If \(C\) is absent, no triangle bound on the sum is available; C12-20's unbounded-sign annihilation obstruction remains untouched. The coarse coefficient is included in the cap \(C\); if the coarse coefficient has a separate cap \(C_0\), replace \(CM_0\) by \(C_0M_0\).

---

## 2. Uniform correlation bounds (PROVEN)

Throughout this section write relative coordinates \(v=u-a\); all columns depend on \(u\) only through \(v\). Set
\[
g(x)=F(x)-F(x/2)=\int_{x/2}^{x}e^{-\pi v^2}dv\quad(x\ge0),\qquad
h(v)=E_0(v).
\]

### 2.1 Localized columns: exact oddness, dyadic sum, cross term

**Reflection identities (PROVEN).** Direct substitution in (1.1) gives
\[
b_j(-1-v)=-b_j(v),\qquad r_j(v)=-b_j(L-1-v) .
\tag{2.1}
\]
The dual support is invariant under the centre reflection \(v\mapsto L-1-v\) (left pairs map to right pairs with the same weights). Therefore
\[
y^Tr_j=-y^Tb_j\qquad\text{exactly for every }j.
\tag{2.2}
\]

**Exact formula for \(y^Tb_j\).** For \(d\in D_K^{\rm dy}\) put \(c=2^{j-K}\), \(\varepsilon_d=c(d+\tfrac12)\), and \(r=2^j\). The left pair contributes \(b_j(d)-b_j(-1-d)=2g(\varepsilon_d)\), while the right pair contributes \(b_j(L-1-d)-b_j(L+d)=g(r-\varepsilon_d)-g(r+\varepsilon_d)\). Hence
\[
y^Tb_j=B_j:=2S_j+T_j,\qquad
S_j=\sum_{d\in D_K^{\rm dy}}g(\varepsilon_d),\qquad
T_j=\sum_{d\in D_K^{\rm dy}}\bigl[g(r-\varepsilon_d)-g(r+\varepsilon_d)\bigr].
\tag{2.3}
\]

**Elementary estimates (PROVEN).** We use:
\[
0\le g(x)\le \frac{x}{2},\qquad
g(x)\le f(x):=\frac{x}{2}e^{-\pi x^2/4}\quad(x>0),
\tag{2.4}
\]
where the first uses integrand \(\le1\) on an interval of length \(x/2\), and the second uses that \(e^{-\pi v^2}\) is decreasing on \([x/2,x]\) so the maximum is at \(v=x/2\). The points \(\varepsilon_d=c(d+\tfrac12)\), ordered by \(d=0,1,2,4,\ldots\), have consecutive ratios \(3,\,5/3,\,1.8,\ldots\), hence every consecutive ratio is at least \(5/3\).

1. **Small terms \(\varepsilon_d\le\tfrac12\):** by (2.4), \(g(\varepsilon_d)\le\varepsilon_d/2\); the sum of a geometric progression with ascending ratio \(\ge5/3\) and largest term \(\le\tfrac12\) is at most \((5/2)(\tfrac12)=\tfrac54\), so this part is at most \(5/8=0.625\).
2. **Middle terms \(\tfrac12<\varepsilon_d\le1\):** at most two such points (three would force ratio product \(\ge(5/3)^2>2\)); on \([\tfrac12,1]\), \(f(x)\le 0.25\) (its maximum is at \(x=\sqrt{2/\pi}\), value \(0.242\)), so this part is at most \(0.5\).
3. **Large terms \(\varepsilon_d\ge1\):** \(f\) is strictly decreasing for \(x\ge1\), and for consecutive points \(y/x\ge5/3\),
\[
\frac{f(y)}{f(x)}=\frac{y}{x}e^{-\pi(y^2-x^2)/4}\le \frac53 e^{-4\pi/9}<0.42.
\]
Thus the sum is at most \(f(1)/(1-0.42)\le0.39\).
4. Consequently \(S_j\le 0.625+0.5+0.39=1.515<1.6\), and \(2S_j<3.2\).
5. **Cross term \(T_j\):** \(g'(x)=e^{-\pi x^2}-\tfrac12 e^{-\pi x^2/4}\).
   - For \(j=1\) (\(r=2\)), the arguments lie in \([1.4375,2.5625]\), where \(|g'|\le e^{-\pi x^2}+\tfrac12 e^{-\pi x^2/4}\le0.11\); and \(\sum_{d\in D_K^{\rm dy}}\varepsilon_d=(r/L)(L/2+K/2-1)\le 9/8\) for \(K\ge4\). Mean value gives \(|T_1|\le2(0.11)(9/8)<0.26\).
   - For \(j\ge2\), \(r\ge4\) and \(r-\varepsilon_d\ge(23/32)r\ge2.875\). On this range \(|g'|\le1.5e^{-\pi(23r/32)^2/4}=1.5e^{-0.4057r^2}\), and \(\sum\varepsilon_d\le0.625r\). Hence \(|T_j|\le 1.875r e^{-0.4057r^2}\le0.012\) (maximum at \(r=4\), decreasing thereafter).
   - Thus \(|T_j|\le0.28\) uniformly.

Combining, \(|y^Tb_j|=|B_j|\le 3.2+0.28=3.48<4\). This proves
\[
\boxed{\ |y^Tb_j|=|y^Tr_j|\le M_{\rm loc}^{\rm prov}=4\quad\text{for all }K\ge4,\ 1\le j\le K+3.\ }
\tag{2.5}
\]
The bounds are deliberately conservative; certified maxima in Section 4 are \(\le1.036435\). The risky failure mode — a single localized scale accumulating \(\Theta(K)\) — does not occur because dyadic sampling of a single-scale bump sums a geometric progression.

### 2.2 Coarse window \(E_0\) separately

Using \(h(v)=F((v+\tfrac12)/L)-F((v+\tfrac12-L)/L)\), for \(t_d=(d+\tfrac12)/L\),
\[
h(d)-h(-1-d)=h(L-1-d)-h(L+d)=\phi(t_d),\qquad
\phi(t)=2F(t)+F(1-t)-F(1+t).
\tag{2.6}
\]
Hence
\[
y^TE_0=2\sum_{d\in D_K^{\rm dy}}\phi(t_d).
\tag{2.7}
\]
For \(0\le t\le9/32<1/3\) (the largest is at K=4: \(t=(4+\tfrac12)/16=9/32\)):
\[
F(1+t)-F(1-t)\le2t\,e^{-\pi(1-t)^2}\le2t\,e^{-\pi t^2}\le 2F(t),
\]
so \(0\le\phi(t)\le2F(t)\le2t\). Also
\[
\sum_{d\in D_K^{\rm dy}}t_d
=\frac1L\Bigl(\frac12+\sum_{m=0}^{K-2}\bigl(2^m+\tfrac12\bigr)\Bigr)
=\frac12+\frac{K}{2L}-\frac1L\le\frac9{16}
\quad(K\ge4).
\tag{2.8}
\]
Therefore
\[
\boxed{\ |y^TE_0|\le 4\cdot\frac9{16}=\frac94< M_0^{\rm prov}:=3\ }
\tag{2.9}
\]
for every \(K\ge4\) and shift \(a\). This is the required separate coarse-window bound.

### 2.3 Uniform theorem

**Theorem 2.1 (PROVEN, all \(K\ge4\), all integer shifts \(a\)).** Let \(S\subseteq D_K\) have \(e\in\{0,1\}\) copies of \(E_0\) and \(m_{\rm loc}\) localized columns \(b_j,r_j\), and let \(|c_{\rm col}|\le C\) for all columns in \(S\). Then
\[
\|A_Sc-T_a\|_\infty\;\ge\;
\frac{2K-C\bigl(e\,M_0^{\rm prov}+m_{\rm loc}M_{\rm loc}^{\rm prov}\bigr)}{4K}
=\frac{2K-C(3e+4m_{\rm loc})}{4K}.
\tag{2.10}
\]
In particular, for \(e=1\) the right side is strictly positive whenever
\[
m_{\rm loc}<\frac{K}{2C}-\frac{3}{4C}.
\tag{2.11}
\]
Consequently, in the restricted bounded-coefficient class \(|c_j|\le C\), every uniform approximation achieving error below the positive level in (2.10) must use \(m_{\rm loc}=\Omega(K/C)=\Omega(\log L/C)\) localized columns. This is an all-\(K\) uniform statement, not a fit to the tested \(K=4,8,16\) cells.

*Proof.* Combine Lemma 1.1 with (2.5) and (2.9). \(\square\)

**Remarks.** (i) The bound is valid on all of \(\mathbb Z\) because the dual tests only the \(4K\) support rows. (ii) The dual is tight for the paper \(\pm1\) vector: all localized correlations are positive (and \(r_j\) negative), and \(y^T(E_0+\sum b_j-\sum r_j)=y^TE_{\sigma_J}\approx2K\). Hence \(\sum|c_{\mathrm{corr}}|=2K\) up to \(2.3\times10^{-23}\); the theorem necessarily has a constant depending on \(C\) and cannot rule out paper-like full support at cap 1. The certified support-aware thresholds therefore approach the full column count as the margin threshold decreases (Section 4). (iii) The cap on \(E_0\) is needed for (2.10) as written; without a cap its bounded correlation \(O(1)\) could still be multiplied by an unbounded coefficient.

---

## 3. Finite interval certificate engine

All finite checks use fixed-point rational intervals at \(P=200\) decimal digits (scale \(S=10^{200}\)):

- \(\pi\) is bracketed by Machin's formula \(16\arctan(1/5)-4\arctan(1/239)\) with exact alternating fractions; scaled interval width is \(222\) units \(=2.22\times10^{-198}\).
- For rational \(x\) with \(|x|\le9\), \(F(x)=\sum_{n\ge0}(-\pi)^n x^{2n+1}/(n!(2n+1))\) is summed with outward-rounded intervals until the term is below \(10^{-150}\) and the geometric tail ratio is \(\le1/2\), then a rigorous remainder is added outward. For \(|x|>9\), odd symmetry and the Gaussian tail bound give the enclosure \([1/2-10^{-110},1/2]\) (and its negative). All input denominators are powers of two dividing \(10^{200}\).
- Columns \(E_0,b_j,r_j\) are evaluated directly at each support row from (1.1); the dual pairing is formed with exact integer weights \(\pm1\). No floating-point decision is used for any sign or inequality.

Max dictionary-column interval width at support rows is \(1.037635\times10^{-87}\) (all tested K); max correlation interval width is \(2.075269\times10^{-87}\). Every certified margin is of order \(1\) or at worst \(\sim10^{-7}\), so the \(80+\) digits of slack are more than sufficient. The certified boundary tail \(|E_{\sigma_J}-T|\) at rows \(-1,0,L-1,L\) is \(5.828019\times10^{-24}\); the support residual \(y^T(T-E_{\sigma_J})\) has upper bound \(2.331208\times10^{-23}=4\cdot5.828019\times10^{-24}\) for all three K.

---

## 4. Certified results at K=4, 8, 16

### 4.1 Main table (CERT, \(a=0\))

| \(K\) | \(L\) | \(J\) | cols | support rows \(4K\) | \(y^TT=2K\) | \(\|y\|_1\) | \(M_0\) upper | max localized \(|y^Tb_j|\) | argmax \(j\) | max col width | max corr width |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 16 | 7 | 15 | 16 | 8 | 16 | 2.020808368 | 0.883569681 | 1 | 1.037635e-87 | 2.075269e-87 |
| 8 | 256 | 11 | 23 | 32 | 16 | 32 | 1.867716928 | 1.036434899 | 4 | 1.037635e-87 | 2.075269e-87 |
| 16 | 65536 | 19 | 39 | 64 | 32 | 64 | 1.825664178 | 1.036434899 | 12 | 1.037635e-87 | 2.075269e-87 |

All correlations \(y^Tb_j\) are strictly positive (certified lower endpoint \(>0\)); \(y^Tr_j=-y^Tb_j\) holds as exact interval equality; \(y^TE_0>0\) is certified.

**Localized correlation sequences (CERT, same for \(r_j\) up to sign):**

- K=4, \(j=1..7\): \(0.883569681,\ 0.882768867,\ 0.630532585,\ 0.382463325,\ 0.198072476,\ 0.012188347,\ 5.352\times10^{-7}\).
- K=8, \(j=1..11\): \(0.861121935,\ 1.013482880,\ 1.034484701,\ 1.036434899,\ 1.007024768,\ 0.890334984,\ 0.630532685,\ 0.382463325,\ 0.198072476,\ 0.012188347,\ 5.352\times10^{-7}\).
- K=16, \(j=1..19\): \(0.841889274,\ 0.988248874,\ 1.000625471,\ 1.001129917,\ 1.002015593,\ 1.003542500,\ 1.006106826,\ 1.010254107,\ 1.016576562,\ 1.025241583,\ 1.034485184,\ 1.036434899,\ 1.007024768,\ 0.890334984,\ 0.630532685,\ 0.382463325,\ 0.198072476,\ 0.012188347,\ 5.352\times10^{-7}\).

The identical peak \(1.036434899\) at K=8 (\(j=4\)) and K=16 (\(j=12\)) is the same relative dyadic alignment (\(j=K-4\), where \((2^m+\tfrac12)/16\) appears), confirming the geometric sampling explanation rather than growth with K. The finest scale \(j=K+3\) has \(x=2^{K+3}(0+\tfrac12)/L=4\) and correlation \(5.35\times10^{-7}\), constant for all three K.

### 4.2 Exact full expansion check (CERT)

For each K, on every support row the interval sum \(E_0+\sum_{j=1}^J b_j-\sum_{j=1}^J r_j\) overlaps \(E_{\sigma_J}\) with **0 failures** (16, 32, 64 rows). The aggregated support pairing satisfies:
\[
y^T\bigl(E_0+\sum_j b_j-\sum_j r_j\bigr)=y^TE_{\sigma_J},
\]
the two intervals overlap with lower gap 0; the residual upper bound is \(2.331208\times10^{-23}\le4K\cdot5.828019\times10^{-24}\). This covers the exact full dictionary including all \(J=K+3\) scales and the finest entries. As an additional control, the exact \(\pm1\) paper vector evaluated on every full-grid integer row \(u\in[-2,L+1]\) gives maximum residual upper bound \(5.828019\times10^{-24}\) at \(u=-1\) for K=4 (20 rows) and K=8 (260 rows). The K=16 full grid (65,540 rows) is not needed for the dual (which only reads 64 support rows) and is omitted for runtime; no uniform all-integer claim depends on enumerating it.

### 4.3 Certified thresholds and caps

Using the certified constants \(M_0^{\rm ub},M_{\rm loc}^{\rm ub}\) in place of the conservative proven constants:

| \(K\) | C | positive bound if \(m_{\rm loc}\le\) (with \(E_0\)) | without \(E_0\) | localized cols available | support-aware \(C=1\): largest \(m_{\rm loc}\) with bound \(>0\) / \(>10^{-4}\) / \(>10^{-2}\) |
|---:|---:|---:|---:|---:|---|
| 4 | 0.5 | all (\(\ge14\)) | all | 14 | — |
| 4 | 1 | 6 | 9 | 14 | 14 / 11 / 9 |
| 4 | 2 | 2 | 4 | 14 | — |
| 4 | 4 | none | 2 | 14 | — |
| 8 | 0.5 | all (\(\ge22\)) | all | 22 | — |
| 8 | 1 | 13 | 15 | 22 | 22 / 19 / 16 |
| 8 | 2 | 5 | 7 | 22 | — |
| 8 | 4 | 2 | 3 | 22 | — |
| 16 | 0.5 | all (\(\ge38\)) | all | 38 | — |
| 16 | 1 | 29 | 30 | 38 | 38 / 35 / 31 |
| 16 | 2 | 13 | 15 | 38 | — |
| 16 | 4 | 5 | 7 | 38 | — |

For comparison, the all-\(K\) proven bound (2.10) gives positive margin at \(C=1,e=1\) for \(m_{\rm loc}\le1,3,7\) at K=4,8,16 respectively, growing as \(K/2-3/4\).

**Support-aware tightness.** Since \(\sum |y^TA_{\rm col}|=2K\) up to the \(2.33\times10^{-23}\) smoothing residual, at \(C=1\) even the full support leaves only the tiny tail margin (printed \(2.331\times10^{-23}\), i.e. \(2.33\times10^{-23}/(4K)\) after normalization). The support-aware threshold \(>0\) is therefore all columns. For a margin threshold \(>10^{-4}\), the largest \(m_{\rm loc}\) is \(11,19,35\) out of \(14,22,38\) at K=4,8,16, i.e. omitting 3 localized columns still leaves \(>10^{-4}\). This is consistent with the C11-18 LP observation (threshold near \(2K+3\) columns) and confirms honestly that the dual certifies *linear* omission/threshold behavior, not an exponential gap.

**Cap failure control (CERT/TOY).** At \(C\ge2\) the uniform bound using the global \(M_{\rm loc}\) becomes nonpositive on the full support for all three K; at \(C=4\) even K=4 with \(E_0\) is nonpositive (\(2K-C(M_0+m_{\rm loc}M_{\rm loc})<0\)). Thus the certificate is genuinely a bounded-amplification theorem and cannot be quoted as an unrestricted lower bound.

---

## 5. Shifted endpoints, exact controls, and stopping condition

### 5.1 Shifted endpoints (CERT, all K=4,8,16)

For shifts \(a=1,7,-5,L-7\) (i.e. \(a=9\) at K=4, \(249\) at K=8, \(65529\) at K=16), the script constructs \(y_{K,a}\) at shifted absolute rows \(a+d,a-1-d,a+L-1-d,a+L+d\) and evaluates every column at absolute row \(u\) using (1.1) with the shift (not by copying shift-0 values). In all 12 cases:
- support \(=4K\) distinct rows, \(\|y\|_1=4K\), \(y^TT_a=2K\);
- every one of the \(15/23/39\) column correlation intervals is **identically equal** to the shift-0 interval.

This is exact translation invariance. The proof is immediate from (1.1): each column depends only on \(u-a\), and the dual rows depend on \(u-a\) with the same relative offsets. Hence the theorem (2.10) applies uniformly to every integer interval start \(a\).

### 5.2 Naive plus-pair control and the “single column accumulates order K” stop

If one instead uses equal-weight boundary pairs
\[
y^{\rm plus}=\sum_{d\in D_K^{\rm dy}}\bigl(\delta_{a+d}+\delta_{a-1-d}+\delta_{a+L-1-d}+\delta_{a+L+d}\bigr),
\]
then still \(y^TT_a=2K\) and \(\|y\|_1=4K\), but the left/right pair sums replace the difference \(h(d)-h(-1-d)\) by \(h(d)+h(-1-d)\approx1\). The coarse correlation accumulates \(2K\cdot0.987\approx2K\), and the opposite-endpoint \(b_1\) term also accumulates \(\Theta(K)\):

| \(K\) | \(y^TT\) | \(E_0\) corr upper | \(E_0/K\) | \(b_1\) corr upper | \(b_1/K\) | max column/K |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 8 | 7.834762 | 1.959 | 0.082447 | 0.0206 | 1.959 |
| 8 | 16 | 15.754768 | 1.969 | 0.122517 | 0.0153 | 1.969 |
| 16 | 32 | 31.560934 | 1.973 | 0.219434 | 0.0137 | 1.973 |

The stopping condition (“stop if a single column accumulates order K”) is **triggered** here: \(E_0/K>1.95\) and the ratio \(y^TT/\max_j|y^TA_j|\) stays \(\approx1.0\) instead of growing like K, so no asymptotic lower bound follows. In contrast, the signed-difference dual has \(E_0/K=0.505,0.234,0.114\) and max localized/K \(=0.221,0.130,0.065\), so it does **not** trigger the stop.

### 5.3 Other controls

1. **Small artifacts / sign exactness.** For all K and j, \(r_j\) correlation equals \(-b_j\) correlation exactly as intervals (not just numerically); \(b_j\) correlations have strictly positive certified lower endpoints; the \(j=J=K+3\) finest-scale column is included and has nonzero certified correlation \(5.352\times10^{-7}\).
2. **Interval precision.** At P=200 the worst column width \(1.04\times10^{-87}\) and worst correlation width \(2.08\times10^{-87}\); the smallest used localized correlation upper is \(5.35\times10^{-7}\) (and its interval lower is positive); all inequalities are at least 80 digits away from the interval floor, so no threshold decision is near the precision boundary. The \(|x|>9\) tail interval width is \(10^{-110}\), and the boundary Gaussian tail \(5.83\times10^{-24}\) is independently bracketed at the four boundary rows.
3. **Exact expansion / telescoping.** Verified per support row and in aggregate; the paper \(\pm1\) vector full-grid residual is \(5.828019\times10^{-24}\) at K=4,8, matching the theoretical boundary tail and the C11-18/C12-20 values. Sums of absolute correlations equal \(2K\) to \(2.33\times10^{-23}\), confirming no hidden sign cancellation error in the correlation table.

---

## 6. Charged ledger: sample size, tail, precision, coefficient cap, storage

| Item | K=4 | K=8 | K=16 | General / charge |
|---|---:|---:|---:|---|
| \(L=2^K,\ J=K+3\), columns \(2K+7\) | 15 | 23 | 39 | \(2K+7\) |
| Dual support rows \(4K\) | 16 | 32 | 64 | \(O(K)=O(\log L)\), vs full grid \(L+4=20,260,65{,}540\) |
| Dictionary entries at support rows | 240 | 736 | 2,496 | \(4K(2K+7)=O(K^2)\), vs full grid \(O(LK)\) |
| Unique F arguments (whole transcript) | — | — | — | 8,016 total (includes K=4,8 full-grid control); cache not required for theorem |
| Max column interval width | 1.037635e-87 | 1.037635e-87 | 1.037635e-87 | \(P=200\), Taylor remainder \(10^{-150}\), tail \(|x|>9\) width \(10^{-110}\) |
| Max correlation width | 2.075269e-87 | 2.075269e-87 | 2.075269e-87 | signs/margins of order \(1\) (or \(\ge5.35\times10^{-7}\) smallest column) |
| Boundary Gaussian tail upper | 5.828019e-24 | 5.828019e-24 | 5.828019e-24 | \(A_0=4\); \(|E_{\sigma_J}-T|\le\) this at boundary rows |
| Support expansion residual UB | 2.331208e-23 | 2.331208e-23 | 2.331208e-23 | \(4K\cdot5.83\times10^{-24}\) |
| Certified \(M_0^{\rm ub}\) | 2.020808 | 1.867717 | 1.825664 | proven bound \(9/4<3\) |
| Certified \(M_{\rm loc}^{\rm ub}\) | 0.883570 | 1.036435 | 1.036435 | proven bound \(4\) |
| Paper \(\pm1\) full-grid residual | 5.828019e-24 (20 rows) | 5.828019e-24 (260 rows) | not enumerated (64 support rows checked) | exact interval K=4,8 |
| Certificate storage | \(4K=16\) row/weight pairs + 15 correlations | 32 + 23 | 64 + 39 | \(O(K)\) rows + \(O(K)\) interval entries; no large matrix or MILP |
| Runtime / assertions | — | — | — | 3.68 s, 137 passed, 0 failed; interval counters iadd=829,853, isub=39,009, imul=1,604,636, idiv=0 |

The coefficient-cap charge is explicit in (2.10): for cap \(C\), the certified threshold scales as \(m_{\rm crit}=\Theta(K/C)\); the proven all-\(K\) constant is \(1/(2C)\) in front of \(K\), and the certified constants at K=4,8,16 are \(M_0+M_{\rm loc}\) dependent (roughly \(1.9K\) at \(C=1\)). The \(E_0\) coefficient must also be capped; if one wants a separate cap \(C_0\) on \(E_0\), the formula becomes \([2K-C_0M_0-Cm_{\rm loc}M_{\rm loc}]/(4K)\).

---

## 7. Stopping verdict and scope limits

1. **Stopping condition check.** No single column in the signed-difference dual accumulates order K: all localized columns are bounded by \(1.036435\) across K=4,8,16 (proven all-K bound 4), and the coarse window is bounded by \(2.020808\) (proven all-K bound \(9/4<3\)). The stopping rule "stop if a single column accumulates order K" is therefore **not triggered** for this construction. It *is* triggered for the naive equal-weight pair construction (control in §5.2), where \(E_0\) and \(b_1\) grow linearly with K.
2. **What is established (PROVEN + CERT).** The signed boundary-difference dual yields a uniform all-\(K\), all-shift lower bound in the restricted dictionary for bounded coefficients: any coefficient vector with \(|c_{\rm col}|\le C\) supported on \(m_{\rm loc}\) localized columns plus \(E_0\) and having positive margin must satisfy \(m_{\rm loc}=\Omega(K/C)=\Omega(\log L/C)\). This extends C11-18's finite LP/response observations and goes beyond four fitted cells: the all-\(K\) constants are proved; K=4,8,16 give sharper interval-certified instances and full-expansion checks.
3. **What is not established.** The result is **not** an unrestricted or unbounded-sign lower bound. The paper \(\pm1\) vector, which uses all \(2K+6\) localized columns and \(E_0\) at cap 1, approximates \(T\) with error \(\le5.83\times10^{-24}\); the dual is tight against it (\(\sum|c_{\rm corr}|=2K\) up to \(2.3\times10^{-23}\)), and the certified support-aware margin drops to \(2.33\times10^{-23}\) at full support. C12-20's exact-annihilator obstruction for unbounded coefficients is untouched. No claim is made for arbitrary algorithms, Zhang's full evaluator, dependent affine forms, higher-dimensional tensor products, practical ECDLP, ordinary prime-field \(O(n^{1/3})\), generic curves, or leading constants.
4. **Resumption / stop rule.** Stop asymptotic claims outside the bounded-coefficient restricted-dictionary class. Resuming toward unbounded signs would require a new exact/structural mechanism (as in C12-20) or a different dictionary; improving the constant inside the bounded class is optional and does not change the exponent claim. No further K values are needed to validate the uniform theorem, though K=32 would only add a routine interval check.

---

## 8. Reproducibility and file map

```
python c12_interval_dual_asymptotic_toy.py > c12_interval_dual_asymptotic_output.txt
```

- `C12_INTERVAL_DUAL_ASYMPTOTIC_AUDIT_OPTION.md` — this audit report.
- `c12_interval_dual_asymptotic_toy.py` — deterministic standard-library Python 3; fixed-point rational interval engine at \(P=200\), explicit signed-difference dual, K=4,8,16 correlation and expansion certificates, shifted-endpoint controls, full-grid K=4,8 paper-residual control, naive plus-pair stopping control, coefficient-cap thresholds, precision/tail ledger.
- `c12_interval_dual_asymptotic_output.txt` — saved transcript; **137 assertions passed, 0 failed; 3.68 s** (Python 3.13.14, this machine; deterministic apart from printed timings).

No existing file was modified; only the three new files above were created. No subagent or Codex request was launched.
