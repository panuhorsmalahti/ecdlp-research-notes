# C10-1 — Deterministic large-characteristic ball aggregation

**Date:** 16 December 2026  
**Task:** C10-1 (CODEX_NEXT_IDEAS_10.md Idea 1, lines ~160–340)  
**Sources:** Zhang, *Elliptic Curve Discrete Logarithms in L[1/2] Time*, full extracted text (`ec_dlog_sqrt12_full.txt`), especially §3.1, §3.3, §4.2, §5–§8; `RESEARCH_LOG.md` §301.  
**Deliverables:** this note, `c10_ball_aggregation_toy.py`, `c10_ball_aggregation_output.txt`. No existing file was modified.

**Bottom line.** Conditional on the paper's own exact evaluator identities, the ball-aggregation identity
\[
F(C,J)=\sum_{\|x\|^2\le J}\Omega(C+\operatorname{val}(x))
      =m(i_0-C,J)\,\Omega(i_0)
\]
is **correct** whenever (i) the ball's represented-integer set contains at most one solution integer \(i_0\), (ii) the exact transformed summand carries the column-normalization factors \(J_T(u)\) and shared lifts, and (iii) \(p\nmid m(i_0-C,J)\). The weight genuinely depends only on the represented scalar integer in the **old** net before the column change; the raw transformed **new**-net summand is *not* constant on a scalar fiber because \(J_T(u)\) varies there and compensates the new-net factors. The multiplicity bound \(m\le L^{k-1}\), \(L=\lfloor 2R/B\rfloor+1\), is proved and is tight in small probes. For the logarithm phase, the paper's fixed-\(k_0\) center ball has span \(<r\), so one solution integer per ball is proved. **Correction to the paper/Codex10:** the order-phase center family does **not** have at most one solution integer per ball: high-\(k_0\)/large-\(A\) balls can be far outside \((0,2r)\) and contain many multiples of \(r\). Order recovery still survives via the "least extracted witness" argument if prefix extraction (not ball nonmembership or moments) is used on possibly multi-solution balls. The saving is a **finite-size hidden/subdominant factor** (about \(34.09\) bits of radius-query multiplicity at 256-bit parameters, with a realistic net saving of roughly \(30\)–\(34\) bits depending on extraction), **not a leading constant**: \(\sqrt{12}\) is unchanged and no \(O(n^{1/3})\) or ECDLP claim is made.

---

## 1. Formalization of the original weight, columns, and signs

### 1.1 Notation and the original weight

Let \(k=\mathbb F_q\) have characteristic \(p\), with the paper's bit parameter
\[
n_{\rm paper}=3+\lceil\log_2 q\rceil,\qquad
a=\lceil\sqrt{n_{\rm paper}}\rceil,\qquad
A_{\rm rad}=2^{\lceil n_{\rm paper}/(2a)\rceil},\qquad
B=A_{\rm rad}^2+1,\qquad
J_*=\frac{a(B-1)^2}{4}.
\]
(Here \(n_{\rm paper}\) is a bit length, not the group order; \(B\) is odd and \(J_*\in\mathbb Z\).)

Let \(R_1,\dots,R_s\) be admissible affine points on a smooth Weierstrass curve, \(s\in\{1,2\}\), with \(Z_i\ne0\), and \(R_v=\sum_j[v_j]R_j\) for \(v\in\mathbb Z^s\). The paper normalizes the rank-\(s\) elliptic net \(W_v\) by (3.1), giving
\[
W_0=0,\quad W_{-v}=-W_v,\quad W_{e_i}=W_{e_i+e_j}=1\;(i\ne j),\quad W_{2e_i}=Z_i.
\]
The algebraic form over a field of arbitrary characteristic is Lemma 3.1: \(W_v=0\iff R_v=O\) on the admissible smooth locus. The regularized multiplication quotient \(C_{\beta,v}\) (3.5) satisfies (3.6)–(3.7):
\[
W_{\beta v}=W_v\,C_{\beta,v},\qquad
C_{\beta,v}=\beta X_v^{(\beta^2-1)/2}\quad\text{if }W_v=0,\qquad
X_v=x_1W_v^2-W_{v+e}W_{v-e}.
\]
No inverse of \(\beta\) is used at zeros.

For an odd annihilator \(M\) prime to \(p\), a chain
\[
0=A_0<A_1<\dots<A_t=M,\qquad b_j=A_{j+1}-A_j\ \text{odd},
\]
and the standard basis vector \(e\), define
\[
\boxed{\;\Omega(v)=\sum_{j=0}^{t-1}
 C_{b_j,v}\,W_{(A_{j+1}+A_j)v+2e}
 \prod_{\substack{0\le h\le t\\ h\ne j,j+1}} W_{A_h v+e}^{\,2}.\;}
\tag{1}
\]
**Normalization/sign check (important).** In the extracted text the superscript `2` is flattened, so `W2 Ahv+e` can be misread as \(W_{2A_hv+e}\). The factor is the **square** \(W_{A_hv+e}^{\,2}\), dual to the three-term net relation (3.4)
\[
\sum_{\rm cyc}W_{u+v}W_{u-v}W_w^{\,2}=0.
\]
With \(W_{2A_hv+e}\) instead of the square, telescoping and the support criterion fail already on Example 3.3: our toy finds \(\Omega(1)\ne0\) at a non-solution. With the squared factor, the toy reproduces Example 3.3 exactly: \(\Omega(0)=10,\ \Omega(9)=4,\ \Omega(i)=0\) for \(1\le i\le8\), and the individual term values \((12,9,5)\) at \(i=1\) sum to \(0\). This is an extraction/normalization correction, not a change to the paper's mathematics.

Proposition 3.2 then gives, under the annihilation and odd-chain hypotheses,
\[
\Omega(v)\ne0\iff R_v=O.
\tag{2}
\]
For order search use rank \(1\), \(R_1=P\), \(v(i)=i\,e_1\); then \(\Omega(v(i))\) is supported on \(i\in r\mathbb Z\), where \(r=\operatorname{ord}(P)\). For logarithm search use rank \(2\), \(R_1=P,R_2=Q\), \(v(i)=i\,e_1-e_2\); then \(\Omega(v(i))\) is supported on integers \(i\) with \([i]P=Q\) (all \(i\equiv x\pmod r\) if \(Q=[x]P\); none otherwise).

### 1.2 Weight depends only on the represented integer scalar, and column normalization

Fix the curve, points, and chain. For the outer query the original mathematical summand is
\[
\Omega(v(i)),\qquad i=C+\operatorname{val}(x),\qquad
\operatorname{val}(x)=\sum_{j=0}^{k_0-1}B^j x_j .
\]
Thus \(\Omega(v(C+\operatorname{val}(x)))\) is a function of the integer \(i=C+\operatorname{val}(x)\) alone.

The paper evaluates this by choosing \(s'\times s\) integer columns
\[
t_1,\dots,t_{s'}\in\mathbb Z^s\qquad (s'=O(a+gd)=O(\sqrt{n_{\rm paper}}))
\]
(columns \(B^je_1\), and if needed \(Y^je_2\), with shifts by small multiples of \(e_1\) to avoid \(O\), previous points, and negatives), forming the new net \(\widetilde W_u\) on the points \(\widetilde R_l=R_{t_l}\), and using the change of variables (4.4)–(4.5):
\[
W_{Tu}=J_T(u)\,\widetilde W_u,\qquad
J_T(u)=\prod_{l}W_{t_l}^{A_l(u)}\prod_{l<m}W_{t_l+t_m}^{u_lu_m},
\qquad A_l(u)=2u_l^2-u_l\sum_m u_m,
\tag{3}
\]
\[
C_{\beta,Tu}=J_T(u)^{\beta^2-1}\,\widetilde C_{\beta,u}.
\tag{4}
\]
On the admissible open set every column point is nonzero, so \(W_{t_l},W_{t_l+t_m}\in k^\times\) and integer exponents (including negative ones) are well defined as powers/inverses.

For a fixed outer digit vector \(x\), all factor indices in (1) are collected into the linear map \(T\), and all other variables (theta indices, redundant low-level digits, signed-difference parameters, frequency indices) are summed internally. Substituting (3)–(4) and using the exact identities (3.9), (5.6)–(5.8), (6.1), (7.1) gives the exact old weight \(\Omega(v(C+\operatorname{val}(x)))\) for that \(x\). Therefore:

**Proposition 1 (scalar-fiber identity).** *Assume:*
1. *fixed columns \(T\) (independent of the outer digit vector) are admissible;*
2. *the chain is odd, \(M\) annihilates the columns, and \(p\nmid M\);*
3. *the transformation (3)–(4) is included with the correct exponents in the \(J_T\) factors and quotient powers \(\beta^2-1\);*
4. *the Section 5–8 evaluator computes the exact sum for each fixed outer \(x\) (shared lifts, late division, exact integer reconstruction).*

*Then for every \(x\in\mathbb Z^{k_0}\), the evaluated inner sum equals \(\Omega(v(C+\operatorname{val}(x)))\). In particular, if \(x,x'\) represent the same integer \(C+\operatorname{val}(x)=C+\operatorname{val}(x')\), both contribute the same old weight, even though*
\[
J_T(u(x))\ne J_T(u(x'))\quad\text{in general, and}\quad
\widetilde\Omega(u(x))\ne\widetilde\Omega(u(x')).
\]
*The \(J_T\)-variation is exactly compensated by the new-net weights. The equality fails if \(J_T\) is dropped, mis-signed, or if different lifts are chosen for different representations.*

**Toy confirmation.** On Example 3.3 (\(E:y^2=x^3+x+1/\mathbb F_{13}\), \(P=(4,2)\), order 9):
- the rank-one scaling check \(T=[2]\) and new point \(2P=(8,1)\) verifies (3) for \(u=1,\dots,9\) and (4) for \(\beta=3,5,7\) at all 27 test points;
- using columns \(t=[1,5]\), the two digit vectors \(u=(4,1)\) and \(u'=(-1,2)\) (base 5) both represent scalar \(9\), give old \(\Omega(9)=4\), but have \(J_T(u)=8\) and \(J_T(u')=12\pmod{13}\). Thus "same scalar" does **not** mean the raw new-net weight is identical; it means the complete transformed summand (with \(J_T\)) is identical. This refines Codex10's phrase "All representations of the same scalar therefore have the same weight after exact reconstruction."

Our toy implements the rank-one net directly and does not implement the paper's rank-2 new net or Sections 5–8 evaluator; the multi-column \(J_T\) check is an exact finite identity check of the normalization factors, not a proof of the analytic evaluator.

### 1.3 Ball sum theorem

Let
\[
S(C,J,k_0)=\{x\in\mathbb Z^{k_0}:\|x\|^2\le J\},
\]
and define
\[
F(C,J)=\sum_{x\in S(C,J,k_0)}\Omega\bigl(v(C+\operatorname{val}(x))\bigr),\qquad
m(t,J)=\#\{x\in\mathbb Z^{k_0}:\operatorname{val}(x)=t,\ \|x\|^2\le J\}.
\]
Using Proposition 1 and (2),
\[
F(C,J)=\sum_{t\in\mathbb Z}m(t-C,J)\,\Omega(v(t)) .
\tag{5}
\]
Note \(F\) depends only on the multiset of **represented integers** \(C+\operatorname{val}(x)\), with multiplicity.

**Theorem 2 (ball aggregation under one-solution isolation).** *Suppose the represented integer set \(\{C+\operatorname{val}(x):\|x\|^2\le J\}\) contains at most one solution integer \(i_0\) (i.e. at most one \(t\) with \(R_{v(t)}=O\)). Then*
\[
F(C,J)=m(i_0-C,J)\,\Omega(v(i_0)).
\tag{6}
\]
*If \(p\nmid m(i_0-C,J)\), then the right side is nonzero by Proposition 3.2, so*
\[
F(C,J)\ne0\iff \text{the ball contains a solution integer.}
\tag{7}
\]
*Conversely if the ball contains no solution, every term in (5) is zero by (2), so \(F=0\).*

The theorem is an **exact identity in \(k\)**; it does not require the paper's analytic evaluator to preserve positivity or exact counts beyond computing \(F\) correctly mod \(p\). The condition is \(p\nmid m\), weaker than \(p>m\); \(p>m_{\max}\) is a clean uniform sufficient condition. **If the ball contains two or more solution integers, (6) fails**; different weights \(\Omega(v(t))\) need not cancel or combine to a single multiple. The toy control in §2.5 shows both non-single-weight and a moment ratio that is not a solution.

### 1.4 Multiplicity bound

For \(t\in\mathbb Z\), \(J\ge0\), let \(R=\lfloor\sqrt J\rfloor\), \(k=k_0\), and
\[
m(t,J)=\#\{(x_0,\dots,x_{k-1})\in\mathbb Z^k:\sum_{j=0}^{k-1}B^j x_j=t,\ \sum_j x_j^2\le J\}.
\]
Define the count-only digit DP
\[
D_0(t,J)=\mathbf 1_{t=0},\qquad
D_{j+1}(t,J)=\sum_{\substack{x\in\mathbb Z,\ x^2\le J\\ x\equiv t\pmod B}}
 D_j\!\left(\frac{t-x}{B},J-x^2\right),
\tag{8}
\]
so \(D_j(t,J)\) counts length-\(j\) digit representations with norm \(\le J\), and \(m(t,J)=D_k(t,J)\).

**Proposition 3 (digit multiplicity bound).** *Let \(L=\lfloor 2R/B\rfloor+1\). Then*
\[
m(t,J)\le L^{k-1}\qquad(k\ge1).
\tag{9}
\]
*Proof.* The least digit \(x_0\) satisfies \(x_0\equiv t\pmod B\) and \(|x_0|\le\sqrt J\le R\), so there are at most \(L\) choices in \([-R,R]\). For each, \(t_1=(t-x_0)/B\) and the remaining \(k-1\) digits have squared norm \(\le J-x_0^2\le J\). Repeating gives at most \(L\) choices for \(x_0,\dots,x_{k-2}\); once these are fixed, \(x_{k-1}\) is uniquely determined by \(t-\sum_{j<k-1}B^j x_j=B^{k-1}x_{k-1}\). \(\square\)

At \(J\le J_*\), \(\sqrt{J_*}=\sqrt a\,(B-1)/2\), so
\[
\frac{2R}{B}\le \frac{\sqrt a\,(B-1)}{B}<\sqrt a,\qquad L\le \lfloor\sqrt a\rfloor+1.
\]
Hence
\[
\log_2 m(t,J_*)\le (k-1)\log_2(\lfloor\sqrt a\rfloor+1)=O(\sqrt{n_{\rm paper}}\log n_{\rm paper})=o(n_{\rm paper}).
\tag{10}
\]
At \(n_{\rm paper}=259\) (\(256\)-bit \(q\)): \(a=17,B=65537,J_*=17\cdot2^{30}=18\,253\,611\,008\), \(R=135\,105\), \(L=\lfloor 270210/65537\rfloor+1=5\), so
\[
m(t,J_*)\le 5^{k-1}\le 5^{16}=152\,587\,890\,625<2^{38}.
\]
(If one sets \(n_{\rm paper}=256\) directly, \(a=16,J_*=2^{34},L=4,m\le4^{15}=2^{30}\).) Therefore **large characteristic** means \(p\nmid m\) for the actual multiplicity, or uniformly \(p>\lfloor\sqrt a\rfloor+1^{\,k-1}\); in particular prime fields with \(p\sim2^{256}\) easily satisfy it, while small characteristic can fail (actual \(\mathbb F_{81}\), \(p=3,m=3\) control in §2.6).

---

## 2. Exact finite diagnostics (`c10_ball_aggregation_toy.py` / `_output.txt`)

All numbers below are reproduced deterministically in `c10_ball_aggregation_output.txt`; runtime was **0.54 s** in the saved run (well under 2 minutes) and 1195 exact assertions passed. This is a **finite diagnostic**, not the paper's theta/Gaussian evaluator. The script implements:
- exact count-only DP (8) and full distribution DP;
- an actual rank-one elliptic net \(W_n=\psi_n(P)\) via division-polynomial recurrences, including the regularized quotient \(C_{\beta,v}\), with Example 3.3 validation;
- actual rank-one weights for toy curves over \(\mathbb F_{1009}\) and \(\mathbb F_{3^4}\);
- exact ball/sphere/moment/prefix arithmetic.

### 2.1 Count DP grid

Grid convention \(J=J_*\) with \(a=k\) in each row, \(J=k(B-1)^2/4\). The four Codex10 rows are reproduced **exactly** (this identifies their implicit \(J\) convention):

| \(B\) | \(k\) | \(J\) | ball vectors | distinct \(t\) | max \(m\) | argmax examples | \(L\) | \(L^{k-1}\) |
|---:|---:|---:|---:|---:|---:|---|---:|---:|
| 5 | 2 | 8 | 25 | 25 | 1 | 0, \(\pm1,\pm2\) | 1 | 1 |
| 5 | 3 | 12 | 179 | 143 | 2 | \(\pm2,\pm3\) | 2 | 4 |
| 5 | 4 | 16 | 1,281 | 789 | 3 | \(\pm8,\pm12\) | 2 | 8 |
| 9 | 2 | 32 | 101 | 91 | 2 | \(\pm4,\pm5\) | 2 | 2 |
| 9 | 3 | 48 | 1,365 | 941 | 3 | \(\pm24,\pm32\) | 2 | 4 |
| 9 | 4 | 64 | 20,185 | 9,623 | 5 | \(\pm212,\pm276\) | 2 | 8 |
| 17 | 2 | 128 | 405 | 347 | 2 | \(\pm6,\pm7\) | 2 | 2 |
| 17 | 3 | 192 | 11,075 | 6,871 | 4 | \(\pm110,\pm126\) | 2 | 4 |
| 17 | 4 | 256 | 323,721 | 132,611 | 8 | \(\pm2150,\pm2168\) | 2 | 8 |

Checks/corrections:
- The bound \(L^{k-1}\) is **tight** at \(B=17,k=4\) (max \(m=8=2^3\)) and at \(B=17,k=3\) (max \(m=4=2^2\)); at small \(B=5,9\) it is loose.
- \(B=9\) is **not a legal paper radix** (\(B=A_{\rm rad}^2+1\) with even \(A_{\rm rad}\) gives \(5,17,37,65,\dots\)); it is a stress radix.
- \(B=17,k=4,J=256\) is the legal paper row for \(n_{\rm paper}=16\) (\(a=4,A_{\rm rad}=4,B=17\)).
- DP (8) was cross-checked against full distribution and independent brute enumeration on `(5,2,12)`, `(5,3,12)`, `(9,2,48)` (491 DP assertions).

### 2.2 Actual rank-one net validation (Example 3.3)

For \(E:y^2=x^3+x+1/\mathbb F_{13}\), \(P=(4,2)\) order 9, chain \([0,1,4,9]\):
\[
\Omega(0)=10,\quad \Omega(1)=\dots=\Omega(8)=0,\quad \Omega(9)=4,\quad \Omega(18)\ne0,
\]
matching the paper's Example 3.3 and support criterion (2). Ward's recurrence and the three-term relation \(\sum_{\rm cyc}W_{u+v}W_{u-v}W_w^2=0\) hold on the tested range. Column scaling check \(T=[2]\) (new point \(2P=(8,1)\)): (3) passed 9 cases, (4) passed 27 cases. Two base-5 representations of scalar 9, \(u=(4,1)\) and \(u'=(-1,2)\), give old \(\Omega(9)=4\) identically but \(J_T(u)=8\), \(J_T(u')=12\pmod{13}\), confirming Proposition 1's compensation point.

### 2.3 Main prime-field toy: \(p=1009\), \(E:y^2=x^3+x+1\), \(P=(0,1)\), \(r=517\)

Verified order \(r=517\), chain \([0,1,4,517]\), \(\Omega(r)=396\), \(\Omega(2r)=935\pmod{1009}\) (distinct nonzero weights), and \(\Omega(v)=0\) on sampled non-solutions.

**Single-solution ball** \(B=5,k=3,J=12\), center \(C=500\), \(i_0=r=517\), \(t_0=17\):
- Representations in the ball: \((2,-2,1)\) norm \(9\), and \((-3,-1,1)\) norm \(11\); both have \(C+\operatorname{val}(x)=517\) and weight \(396\).
- Sphere sums: \(J=9\): \(m_{\rm sphere}=1\), sum \(396\); \(J=11\): \(m_{\rm sphere}=1\), sum \(396\); other \(J\le12\) zero. Original radius scan first succeeds at \(J=9\) after 10 sphere queries (worst case \(J_*+1=13\) queries at this toy center).
- Ball query at \(J=12\): one query yields \(F=2\cdot396=792\ne0\pmod{1009}\).
- Scalar moment: \(G=\sum(C+\operatorname{val}(x))\Omega=819\), so \(G/F=819\cdot792^{-1}=517\pmod{1009}\), recovering \(i_0\) uniquely because the interval width \(<p\).
- Prefix ball search: 12 slice queries, recovered high-to-low digits \([1,-2,2]\), scalar \(517\).
- At \(J=16\) the same center has \(m=3\) (representations norms \(9,11,13\)): \(F=3\cdot396=179\ne0\) since \(p=1009\nmid3\); moment still recovers \(517\). This is the **multiplicity below characteristic** control.

**Two-solution-in-ball failure control** \(B=5,k=4,J=16\), center \(C=625\):
- The ball interval has width about \(1020>r=517\) and contains two solution integers: \(r=517\) (\(t=-108,m=3\)) and \(2r=1034\) (\(t=409,m=1\)).
- \(F=3\,\Omega(r)+\Omega(2r)=3\cdot396+935=105\pmod{1009}\ne0\), but it is **not** \(m\Omega(i_0)\) for any single \(i_0\); the moment ratio \(G/F=316\pmod{1009}\) is neither \(517\) nor \(1034\). The one-solution hypothesis is essential.

**Coverage / centre-outside-coverage controls** (fixed log-style \(k_0=1\) grid with toy \(a=4,B=5,J_*=16\)):
- All integers in \([0,517)\) are covered by a balanced one-digit ball around \(A\cdot5\), \(A=0,\dots,104\); each ball interval has width \(2\sqrt{J_*}=8<r\).
- Center \(C=475\) (grid multiple 25, \(k=2,J=12\)) has represented range \([459,491]\), contains no multiple of \(517\), ball sum \(0\).
- Nearest balanced center \(C=525\) represents \(t=-8\) with \(m=2\), giving \(F=792\ne0\).
- **Representability gap:** center \(C=500\) with \(k=2,J=12\) has crude radius half-width \(\approx17.66>|517-500|=17\), yet \(m(17,12)=0\), so the ball sum is zero. Coverage must use the balanced-digit nearest-center argument, not merely a crude continuous interval bound.

### 2.4 Small-characteristic negative control on an actual curve over \(\mathbb F_{81}\)

Field \(\mathbb F_{81}=\mathbb F_3[\alpha]/(\alpha^4+\alpha^3+\alpha^2+1)\); curve \(y^2=x^3+x+\alpha^2\); \(P=(0,\alpha)\) has verified order \(r=91\) (odd, prime to 3). Chain \([0,91]\), \(\Omega(91)=46\in\mathbb F_{81}^\times\); sampled non-solutions zero.

Take \(B=5,k=2,J=29\), center \(C=86\), \(t=5\), solution integer \(91\). Representations of \(t=5\): \((0,1)\) norm 1, \((5,0)\) norm 25, \((-5,2)\) norm 29; so \(m_{\rm sphere}(J=1)=1\), \(m_{\rm ball}(J=29)=3\). Then:
\[
\text{sphere sum at }J=1:\ \Omega(91)=46\ne0,\qquad
\text{ball sum at }J=29:\ 3\,\Omega(91)=0\in\mathbb F_{81}.
\]
Thus in characteristic \(3\) a solution in the ball yields \(F=0\): nonmembership via \(F=0\) is false, and moment extraction fails because \(F\) is not invertible. Small-characteristic fields must retain exact-sphere isolation.

---

## 3. Center construction, order vs logarithm, isolation, and extraction

### 3.1 Logarithm phase (rank 2): isolation holds

After order recovery, \(r\) and \(k_0^*\) are fixed, with \(k_0^*\) the largest integer satisfying
\[
8aB^{k_0^*}\le r
\]
(after direct enumeration of multiples \(\le8aB\); \(1\le k_0^*<a\) because \(B^a>2^{n_{\rm paper}}>r\)). Try
\[
C=A B^{k_0^*},\qquad 0\le A\le \lceil r/B^{k_0^*}\rceil,\qquad 0\le J\le J_*.
\]
For any digit vector in the ball,
\[
|\operatorname{val}(x)|\le \sqrt J\sqrt{\sum_{j<k_0^*}B^{2j}}
<\frac{\sqrt a}{2}B^{k_0^*},
\]
so the ball's integer interval has width at most
\[
\sqrt a\,(B^{k_0^*}-1)<r/(8\sqrt a)<r.
\tag{11}
\]
If \(Q=[x]P\), all solution integers are \(x+tr\); any two differ by at least \(r\). Hence each fixed-\(k_0^*\) ball contains **at most one** solution integer. Every \(x\in[0,r)\) has a nearest center \(A^*B^{k_0^*}\) with integer error \(\le(B^{k_0^*}-1)/2\) (since \(B^{k_0^*}\) is odd), hence balanced digits with \(|\text{digit}|\le(B-1)/2\) and squared norm \(\le k_0^*(B-1)^2/4\le J_*\); so the allowed centers cover all \(x\in[0,r)\). Consequently:

- if \(Q\in\langle P\rangle\), one ball contains its unique solution \(i_0=x\), and \(F=m(i_0-C,J)\Omega(i_0)\ne0\) whenever \(p\nmid m\);
- if \(Q\notin\langle P\rangle\), no integer represents a solution, \(\Omega(v(t))=0\) for every \(t\), and every ball gives \(F=0\);
- therefore, with \(p\nmid m_{\max}\), **zero ball sum certifies nonmembership in the log phase**, and nonzero detects a solution.

### 3.2 Order phase (rank 1): correction to "only \(r\) can contribute"

The paper tries rank-one \(v=i\) on \(P\), direct multiples up to \(8aB\), then
\[
1\le k_0<a,\qquad 4a\le A\le 8aB+1,\qquad C=AB^{k_0},\qquad 0\le J\le J_*.
\tag{12}
\]
The true \(k_0^*,A^*\) exists, is allowed, and its ball contains \(r\) (balanced digits) and has width \(<r\), so it contains only \(r\). But the paper's sentence *"This entire family of spheres lies in \((0,2r)\). Only \(r\) can contribute"* is **false** as written for (12):

- For \(k_0>k_0^*\) or large \(A\), \(C=AB^{k_0}\) can hugely exceed \(2r\), and the interval width \(\sqrt a(B^{k_0}-1)\) can hugely exceed \(r\), so many multiples of \(r\) can lie in one ball.
- Example at 256-bit parameters: \(k_0=16,A=8aB+1\) gives \(C\gtrsim 2^{279}\), while \(r<2^{256}\), and the width is \(\gtrsim2^{258}>r\).
- Toy control: \(C=625,B=5,k_0=4,J=16,r=517\) has width \(\approx1020>517\) and contains \(r\) and \(2r\), with distinct weights \(\Omega(r)\ne\Omega(2r)\).

What survives is the **least-witness** argument: every represented integer in (12) is positive because \(C\ge4aB^{k_0}\) and \(|\operatorname{val}(x)|<\frac{\sqrt a}{2}B^{k_0}\); any nonzero sphere/ball and any terminating prefix slice yields a digit vector \(x\) with \(\Omega(C+\operatorname{val}(x))\ne0\), hence a positive solution integer, hence a positive multiple of \(r\). The true \(k_0^*,A^*\) ball contains \(r\) uniquely and is nonzero, so the least extracted witness over all nonzero balls is exactly \(r\). However:
- a ball sum \(F=0\) at a high-\(k_0\) center does **not** certify absence of solutions (cancellation between multiples is possible);
- moment extraction is not valid on multi-solution balls (the ratio is a weight-weighted average);
- for order phase use prefix-ball extraction (or the original sphere method as a cleaner option); order recovery does not require nonmembership per ball.

### 3.3 Witness extraction

**Prefix ball search.** Given a nonzero ball \((C,k_0,J)\) with one-solution property, iterate on the top digit \(x_{k_0-1}\): for each integer \(x\) with \(x^2\le J\), query the lower \((k_0-1)\)-digit ball centred at \(C+xB^{k_0-1}\) with bound \(J-x^2\). Slices inherit at-most-one-solution and \(p\nmid m_{\rm slice}\); nonzero iff the slice contains the solution. Pick any nonzero slice and continue to \(k_0=0\), where the singleton weight is nonzero. Worst-case query count per extracted witness:
\[
\sum_{\ell=1}^{k_0}\bigl(2\sqrt{J_\ell}+1\bigr)
\le k_0(2\sqrt{J_*}+1)=O(k_0\sqrt{J_*}).
\tag{13}
\]
At \(b=259\): \(2\sqrt{J_*}+1\approx270\,211\); with \(k_0\le16\), at most \(4\,323\,376\) ball queries (with \(k_0\le17\), \(4\,593\,587\)).

**Scalar moment extraction.** Define
\[
G(C,J)=\sum_{\|x\|^2\le J}(C+\operatorname{val}(x))\,\Omega(C+\operatorname{val}(x)).
\]
Under Theorem 2 with unique \(i_0\) and \(p\nmid m\), \(G=i_0m\Omega(i_0)\), \(F=m\Omega(i_0)\); hence
\[
G/F=i_0\pmod p
\quad\text{(viewed in the prime subfield of \(k\)).}
\tag{14}
\]
If the known interval containing \(i_0\) has width \(<p\), recover the integer \(i_0\) uniquely from \(i_0\bmod p\). **Correction/precision to Codex10:** this width-\(<p\) condition is essential. In a prime field \(p\sim q\), the log-phase interval width is \(<r/(8\sqrt a)<p\) at deployed sizes, so this works. In an extension field \(k=\mathbb F_{p^m}\), (14) gives only \(i_0\bmod p\), not the integer modulo \(q\); if the interval width \(\ge p\) (or \(p\) is small), scalar moments are insufficient and prefix search (or additional digit information) is needed. Also \(G/F\) is undefined when \(F=0\) (small characteristic or multiple-solution cancellation), and for multi-solution balls it is a weighted average, not a solution.

**Weighted evaluator accounting.** One moment query adds a linear amplitude \(C+\operatorname{val}(x)\) to the unweighted ball sum. In the paper's final sum (8.1) the scalar digits are linear functions of the summation variables \(z\); multiplying the integrand by an affine polynomial in \(z\) should be implementable by first-moment table/Fourier entries (or differentiating a source in the quadratic phase) at the same frequency periods, with constant-factor extra arithmetic and \(O(\log J_*)\) extra precision bits. Codex10's warning is right that this is **not yet verified through the exact Section 8 representation**, and that a naive implementation decomposing into \(k\) weighted evaluations or a new signed-digit table costs extra. Charge a factor \(c_{\rm mom}\ge1\) (expected \(O(1)\), worst implementation \(O(k)\) or more); even \(c_{\rm mom}=k\le17\) is negligible against \(J_*\).

### 3.4 Does the ball predicate fit Section 8?

In (8.1) the paper already says: *"The scalar sphere uses a point mass, the top ball uses constant one and the cleared weights use their chosen representatives reduced modulo \(\ell\)."* Replacing the scalar exact-sphere point mass by the all-ones prefix \(1_{\{\|x\|^2\le J\}}\) is the same type of constraint as the paper's existing top ball. It does not change the number of variables, the quadratic restriction \(J_i(z)\), the bound \(m_i\), or the periods \(L_i'=8h(m_i+1)\); no additional large period is introduced. The table inner sum
\[
\sum_{j=0}^{m_i}a_{i,j}e^{\pi P_f j/(m_i+1)}e(-b_{ij}/L_i')
\]
changes from one nonzero entry to a prefix of entries. For the unweighted scalar ball (\(a_{i,j}=1_{j\le J}\)) this is a geometric series, evaluable in \(O(1)\) ring operations per frequency (handle ratio \(=1\) separately); for the weighted moment it is the corresponding derivative/first-moment geometric sum. **Gap to verify in the real Section 8 implementation:** (a) the exact precision/error propagation and denominator nonvanishing of this closed form in the dyadic/CRT arithmetic; (b) if instead one sums the prefix table naively over all \(J+1\) entries at every frequency tuple, the cost per query acquires a factor \(\sim J_*\) and the radius saving is erased (stopping condition). Also the exact-sphere equality used for the optional exponent-lattice reduction in CODEX_NEXT_IDEAS_10 Idea 15 is lost for a ball inequality; the base degree bounds in §7.2 use only support bounds and do not require the equality.

---

## 4. Cost accounting at 256-bit parameters

Use \(n_{\rm paper}=259\) (a 256-bit prime field \(q\approx2^{256}\), since \(n_{\rm paper}=3+\lceil\log_2 q\rceil\)):
\[
a=17,\quad A_{\rm rad}=256,\quad B=65537,\quad J_*=17\cdot2^{30}=18\,253\,611\,008,
\]
\[
J_*+1=18\,253\,611\,009,\quad \log_2(J_*+1)=34.087463,\quad
R=\lfloor\sqrt{J_*}\rfloor=135\,105,\quad L=5.
\]

### 4.1 Radius scan vs ball detection and extraction

Let \(T_{\rm sph}\) be one exact-sphere query cost, \(T_{\rm ball}\) one unweighted ball query, \(T_{\rm mom}\) one weighted moment query, \(T_{\rm pref}\) one prefix ball query (comparable to \(T_{\rm ball}\) barring the table-prefix overhead above).

- **Original radius scan:** for each center, worst-case \(J_*+1\approx1.8254\times10^{10}\) sphere queries (up to early stop at the first nonzero sphere; no-solution centers always pay \(J_*+1\)).
- **Ball detection:** one unweighted ball query per center for detection/nonmembership; in the log phase moment/prefix extraction is needed only for nonzero balls.
- **Number of log-phase centers:** \(N_C\le\lceil r/B^{k_0^*}\rceil+1\le 8aB+O(1)=8\,913\,034\approx8.91\times10^6\) (worst boundary of a \(k_0^*\) band; for \(r\approx2^{256}\), \(k_0^*=15\) and \(N_C\le2^{16}=65\,536\)). The crude worst-case \(N_C\approx8.91\times10^6\) is safe over all \(r\).
- **Number of order-phase centers (12):** \(N_{\rm ord}\le(a-1)(8aB-4a+2)=142\,607\,456\approx1.43\times10^8\).

**Worst-case detection query totals (ignoring per-query constant factors):**

| Stage | Original sphere scan | Ball only | Ball + prefix extraction (even if all balls nonzero) | Ball + moment (one weighted query per nonzero ball) |
|---|---:|---:|---:|---:|
| Log, \(N_C\approx8.91\times10^6\) | \(1.63\times10^{17}\) (\(\approx2^{57.17}\)) | \(8.91\times10^6\) (\(\approx2^{23.09}\)) | \(4.09\times10^{13}\) (\(\approx2^{45.22}\)) | \(N_C\) unweighted + \(O(\sqrt a)\) weighted (only centers covering the solution) |
| Order, \(N_{\rm ord}\approx1.43\times10^8\) | \(2.60\times10^{18}\) (\(\approx2^{61.17}\)) | \(1.43\times10^8\) (\(\approx2^{27.09}\)) | \(6.55\times10^{14}\) (\(\approx2^{49.22}\)) | not valid per high-\(k_0\) ball; prefix extraction for nonzero balls |

- **Prefix extraction per witness:** at most \(k_0(2\sqrt{J_*}+1)\) queries; for \(k_0\le16\) this is \(4\,323\,376\approx2^{22.04}\) queries, versus \(J_*+1\approx2^{34.09}\) for a full radius scan per center. Even worst-case extraction from **every** center leaves a factor \(\approx4222\approx2^{12.04}\) saving per center. In typical runs only \(O(\sqrt a)\) log centers covering the solution are nonzero (ball half-width/grid ratio \(\approx\sqrt a/2\), so at most about \(\sqrt a+1\approx6\) centers for \(a=17\)), and extraction is negligible relative to \(N_C\).
- **Moment extraction:** one weighted ball query per selected center instead of prefix search. With \(c_{\rm mom}=T_{\rm mom}/T_{\rm ball}=O(1)\) (or even \(O(k)\le17\)), success cost is \(N_C+O(\sqrt a)c_{\rm mom}\) weighted/unweighted queries and no-solution cost is just \(N_C\) unweighted queries (no moments on zero balls). This realizes nearly the full \(\approx34\)-bit detection saving; with prefix extraction worst-case all balls the net finite saving is about \(34.09-22.13\approx11.96\) bits per center (or \(\approx12.04\) bits using \(k_0\le16\)).
- **Order phase complication:** because high-\(k_0\) balls can contain multiple multiples of \(r\), moment extraction cannot be trusted there without verification, and \(F=0\) is not a nonmembership certificate. Using prefix-ball extraction on every nonzero order ball still saves \(\approx12\) bits per center versus the radius scan; alternatively keep the original sphere scan for order and apply ball aggregation only to the log phase. The true-\(k_0^*\) ball still provides a guaranteed witness for \(r\).

### 4.2 Extra frequency, lattice, and table work

- **Periods/frequency count:** the scalar ball table has the same \(m_i\), \(L_i'\), and total \(N_f\le D_*Y^4\) as the scalar sphere; no new quadratic constraint dimension, no new large period. The top-ball treatment already uses constant-one tables.
- **Table Fourier sums:** prefix indicator and its first moment have \(O(1)\) closed-form geometric sums per frequency; charge one extra precomputation/geometric formula per frequency tuple and \(O(\log J_*)=O(\sqrt{n_{\rm paper}})\) extra precision/coefficient bits (within the polynomial-in-\(n_{\rm paper}\) bit budgets already allowed by \(D_*\)). If implemented as naive prefix summation at each frequency, charge a factor \(J_*\) and **stop**.
- **Weighted moment evaluator:** expected constant factor \(c_{\rm mom}\) (first-moment table amplitudes / derivative of Gaussian phase), at most \(O(k)\) if split by digit; no new frequency variable. Must be checked in the exact Section 8 CRT/dyadic accumulator scheme; charge its factor honestly.
- **Section 9 lattice intervals:** unchanged; no additional lattice dimension or interval constraints. Section 7 interpolation degree bounds unchanged (inequality removes the optional exact-sphere exponent reduction of Idea 15, a possible small loss if that optimization were later used, not needed here).
- **Column/table preprocessing:** ball radius \(J\) only selects a prefix of the scalar table; no new center-dependent column construction, no change to \(K,e_0,D^e\) denominator clearing except that the moment's linear amplitude increases bit lengths by \(O(\log J_*)\). Nonmembership scanning cost is \(N_C T_{\rm ball}\), as tabulated.

### 4.3 Leading constant and stopping rule

**Verdict: real finite-size hidden-factor saving, not a leading-constant improvement.**

- Baseline: \(T\le D_*(Y^{10}+Y^6b^{d/2})\). \(J_*\) is part of \(D_*=2^{O(\sqrt{n_{\rm paper}})}\): \(\log_2 J_*=O(\sqrt{n_{\rm paper}})\) while \(X_n=\sqrt{n_{\rm paper}\log_2 n_{\rm paper}}\), so \(J_*\) is subexponential/\(o(X_n)\). Removing a factor \(J_*\) changes only the hidden constant inside \(D_*\) (at 256 bits, removes about \(34.09\) bits of **query multiplicity** from the radius-scan part of the detection stage), not the leading constant \(\sqrt{12}\) in \(L_q[1/2,\sqrt{12}]\).
- At practical 256-bit sizes the \(Y^{10}\) array operations and other \(D_*\) factors dominate; this does not close the practical gap, does not give a practical ECDLP algorithm, and makes no \(O(n^{1/3})\) claim.
- **Stopping rule:** stop/do not integrate if any of the following occurs:
  1. **Representation weights differ in the old net** — ruled out in exact arithmetic by Proposition 1; it fails only if the Section 8 implementation drops \(J_T\), uses inconsistent/signed lifts, or mishandles \(C_{\beta,Tu}=J_T^{\beta^2-1}\widetilde C_{\beta,u}\).
  2. **Ball isolation fails** — log phase fixed-\(k_0^*\) holds by (11); order phase high-\(k_0\) fails per-ball uniqueness, but least-witness recovery with prefix extraction survives. If one requires per-ball nonmembership/moments in order phase too, stop using ball there and retain spheres, or change the center family.
  3. **Ball evaluator needs a new large period or dense table cost per frequency** — unchanged periods, but the exact Section 8 prefix/geometric-sum implementation must be verified; if naive table summation adds a \(\sim J_*\) factor per frequency, stop.
  4. **Weighted moment extraction costs as much as the radius saving** — unlikely since \(c_{\rm mom}=O(1)\) or \(O(k)\) vs \(J_*\sim2^{34}\); stop if a new frequency family or factor \(\gtrsim J_*\) is required.
  5. **Characteristic condition fails** (\(p\mid m\) or \(p\le m_{\max}\)) — observed in actual \(\mathbb F_{81}\), \(p=3,m=3\): retain exact-sphere isolation for small-characteristic fields and fields with \(p\) not large enough.
  6. **Moment residue is ambiguous** — interval width \(\ge p\) (possible in extension fields with small \(p\)); use prefix-ball extraction instead of moments.
  7. **Goal requires a leading-constant reduction** — this direction is hidden/subdominant only; stop if leading-constant tuning is the target.

---

## 5. Status summary and corrections to Codex10

| Item | Status |
|---|---|
| Old weight depends only on represented scalar integer \(t=\operatorname{val}(x)+C\) | **Proved/supported (Prop. 1)**: old net weight identical on scalar fibers; requires fixed columns, correct \(J_T\) and quotient exponents, shared lifts |
| Multiplicity bound \(m\le L^{k-1}\), \(L=\lfloor2R/B\rfloor+1\) | **Proved (Prop. 3)**; tight at \((B,k)=(17,3),(17,4)\) |
| Large-characteristic non-cancellation \(0<m<p\Rightarrow F\ne0\) | **Correct**, sharpened to \(p\nmid m\); \(p>5^{16}\) at 256-bit parameters; fails at \(p=3,m=3\) actual curve |
| Ball sum \(F=m(i_0-C,J)\Omega(i_0)\) | **Correct under one-solution hypothesis**; fails for multi-solution balls (toy \(C=625\): \(F=3\Omega(r)+\Omega(2r)\), moment ratio \(316\notin\{517,1034\}\)) |
| Log-phase one-solution isolation | **Proved** from width \(<r\) and coverage; nonmembership valid |
| Order-phase "entire family in \((0,2r)\), only \(r\) contributes" | **Paper claim false as written**; true center ball has unique \(r\), high-\(k_0\)/large-\(A\) balls do not. Least-witness/prefix extraction still recovers \(r\) |
| Prefix extraction cost \(O(k\sqrt{J_*})\) | **Correct**; \(4.32\times10^6\) queries/witness at \(b=259\) (≤16 digits), \(4.59\times10^6\) (≤17) |
| Scalar moment \(G/F=i_0\bmod p\) | **Correct**; requires \(F\ne0\) and interval width \(<p\) for exact integer recovery; extension fields only mod \(p\) |
| Ball fits Section 8 table machinery | **Plausible/no new period** (same table length/period; scalar ball replaces point mass by prefix like existing top ball); exact geometric-prefix and first-moment implementation still to verify; naive per-frequency summation would erase saving |
| Codex10 \(34.09\) bits at 256-bit parameters | **Correct for \(n_{\rm paper}=259\)**; directly at \(n_{\rm paper}=256\) it is \(34.000\) bits (\(J_*=2^{34},L=4,m\le4^{15}\)) |
| Codex10 probe table | **Reproduced exactly** with \(J=J_*(a=k)\); \(B=9\) illegal paper radix; added \(k=4\) rows |
| Leading constant / practical impact | **Unchanged \(\sqrt{12}\); hidden/subdominant finite-size factor only**; no practical ECDLP break, no \(O(n^{1/3})\) claim |

**Files delivered:** `C10_BALL_AGGREGATION_OPTION.md`, `c10_ball_aggregation_toy.py`, `c10_ball_aggregation_output.txt`. No existing files modified.
