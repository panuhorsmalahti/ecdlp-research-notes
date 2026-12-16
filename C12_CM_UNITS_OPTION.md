# C12-15: CM units in the joint base-\(Y\) digit expansion of \(T=(A-1)I+BJ\)

**Task:** `CODEX_NEXT_IDEAS_12.md` direction 15.  
**Published baseline:** `ecdlp-cm-lhalf-improvements/NOTE.md` (paired CM matrix gate, odd-block/admissibility hypotheses, conditional \(\sqrt6\) constant).  
**Related predecessors:** `C12_ODD_DEGREE_COVARIANCE_OPTION.md` (degree-3 covariance), `C12_ODD_GENERATOR_OPTION.md` (even-degree obstruction / \(1+i\) nonunit for Gaussian), `C10_SIGNED_CHAIN_OPTION.md` (signed odd-step chains).  
**Deliverables (only these files were created):** `C12_CM_UNITS_OPTION.md`, `c12_cm_units_toy.py`, `c12_cm_units_output.txt`. No existing file was modified.

---

## 0. Bottom line

| Item | Verdict |
|---|---|
| Eisenstein units and diagonal direction | Units are \(\{\pm I,\pm J,\pm J^2\}=\{\pm I,\pm J,\pm(I+J)\}\) since \(J^2+J+I=0\) and \(I+J=-J^2\). The diagonal \((1,1)=I+J\) is a **unit direction**: a common digit \(d\) on \(I,J\) is **one** step \(d(I+J)=-dJ^2\), not two steps. |
| Gaussian units and \(1+i\) exclusion | Units are \(\{\pm I,\pm J\}\) since \(J^2+I=0\). The diagonal \(1+i=I+J\) and \(1-i=I-J\) have norm \(2\) and determinant \(2\); they are **nonunits and must be excluded**. They are not automorphism directions, their covariance is an even-degree (2-torsion kernel) problem excluded by `C12-11`, and the illegal unit-style covariance fails numerically. |
| Unit-step gate factorization | For a unit direction \(U=aI+bJ\) and odd \(d\ne0\), \(W_{dY^h Uv}=M_U(dY^h v)\,\operatorname{sgn}(d)C_{|d|Y^h,v}W_v\). \(M_U\) is a fixed-base quadratic monomial: rank 2 has one base \(\beta\) shared by every nonidentity unit direction; rank 4 has ten fixed \(W\)-bases per nonidentity direction. Each step is one gate summand with \(h_0=2t-1\), \(q_i=j_i+\mathbf 1_{|d_i|>1}\), \(\max h_1=\max_i q_i\), and no kernel-polynomial ordinary-net expansion. |
| Exact DP | Backward layered Pareto DP over residual/carry pairs \((X_h,Y_h)\), places \(h=0,\dots,3\), at most four steps per place, signed odd digits \(|d|\le Y-2\), reconstructing all intermediate endpoints. Exhaustive over \(x=A-1,y=B\in[-6,6]^2\) (169 endpoints), \(Y\in\{5,7,9\}\), rank 2 and 4: **12 DP runs**, all 169 endpoints represented, **1,847 assertions, 0 failures**, **runtime 3.229 s** (`c12_cm_units_output.txt`). |
| Headline finite savings (Eisenstein unit DP vs pure-axis DP) | Rank 2: steps strictly lower on **88/102/110** of 169 endpoints for \(Y=5/7/9\), never higher; total steps **374/360/352 vs 468**; at \(Y=5\) average \(t\) \(2.213\) vs \(2.769\) (\(-20.1\%\)), average \(h_0\) \(3.432\) vs \(4.544\), average term weight \(11.22\) vs \(17.01\). Rank 4: steps lower on **80/96/106** endpoints, totals **382/366/356 vs 468**; at \(Y=5\) average \(t\) \(2.260\) vs \(2.769\), average term weight \(24.15\) vs \(29.47\), but average covariance bases \(10.01\) vs \(9.23\) (using both \(J,D\) adds 3 rank-4 bases: 10 \(\to\) 13). |
| Gaussian allowed vs illegal \(1+i\) control | Allowed Gaussian unit DP is pure-axis \((I,J)\) DP: it does **not** obtain Eisenstein's diagonal step saving. An explicitly illegal \((1,1)=1+i\) DP control would reduce steps (e.g. endpoint \((1,1)\): 1 vs 2; actual Frobenius endpoint \((-4,2)\) at \(p=13\): 3 vs 4, rank 2) but is **rejected**: norm \(2\), nonunit, 2-torsion kernel \(\{O,(0,0)\}\) on \(E/\mathbb F_{29}:y^2=x^3+4x\), affine image size 20 of 39, and unit-style covariance fails on 14 of 20 non-skipped grid vectors. |
| Controls where fewer steps increase downstream cost | **A:** \((-6,-1),Y=5\), rank 2: 2-step unit chain \(D(-1),I(-1)\) has \(E_{\max}=12.00\) (\(h_1=1\)) vs 3-step chain \(2I(-3)+J(-1)\) with \(E_{\max}=8.24\); lift-first picks 3 steps. **B:** \((3,0),Y=5\): 1 step \(I(3)\) has \(\max h_1=1\) vs 3 steps \(3I(1)\) with \(\max h_1=0\); H1-first picks 3 steps because window factor depends on \(n^{h_1/2}\). **C:** \((-3,-2),Y=5\), rank 4: 2-step unit chain \(J(1)+D(-3)\) has \(C=13\) bases, \(H_1=1,E_{\max}=6.24\), \(W_{\rm sum}=27\) vs 3-step \(I(-1)+2D(-1)\) with \(C=10,H_1=0,E_{\max}=5.00,W_{\rm sum}=35\); balanced/lift pick 3 steps (fewer steps raise bases, \(H_1\), and \(E_{\max}\)). |
| Cost ceiling and stopping rule | **Finite, input-dependent CM savings only.** Worst-case base-\(Y\) place count and \(\max h_1\le \lceil d/2\rceil+O(1)\) are **not** changed (arbitrary large \(A-1,B\) still span the same number of base-\(Y\) places); no \(Y\)-power, interval exponent, or leading constant changes. Stop/reject a unit move if the direction is nonunit (notably Gaussian \(1+i,1-i\)), a digit is even zero or divisible by \(p\), fixed covariance bases vanish, or if the recommended weighted downstream cost (term count, \(h_0\), max \(h_1\), lift proxy, term weight, extra bases) increases despite fewer steps. Conditional on Zhang's framework; no generic-curve, \(O(n^{1/3})\), or practical ECDLP claim. |

---

## 1. Formal model: pure steps vs joint CM-unit steps

### 1.1 CM orders, units, and directions

Let \(J\) be the matrix of multiplication by the CM automorphism on coefficient pairs of \((P,\phi(P))\) (block-diagonal repeated on \((P,\phi(P),Q,\phi(Q))\) in rank 4):

* **Eisenstein \(j=0\):** \(J(u,v)=(-v,u-v)\), \(J^2+J+I=0\). Units are the six elements of norm \(N(a+bJ)=a^2-ab+b^2=1\):
  \[
  \pm I=( \pm1,0),\qquad \pm J=(0,\pm1),\qquad \pm(I+J)=(\pm1,\pm1)=\mp J^2.
  \]
  The diagonal direction \(D=(1,1)=I+J=-J^2\) is a unit: \(J(u,v)+ (u,v) = -J^2(u,v)\). Nonunits exist too (e.g. \(1-J\) has norm 3, handled by degree-3 covariance in C12-10, not a unit).
* **Gaussian \(j=1728\):** \(J(u,v)=(-v,u)\), \(J^2+I=0\). Units are only the four elements of norm \(a^2+b^2=1\):
  \[
  \pm I=(\pm1,0),\qquad \pm J=(0,\pm1).
  \]
  Both diagonals \(1+i=I+J=(1,1)\) and \(1-i=I-J=(1,-1)\) have norm \(2\) and matrix determinant \(2\); they are nonunits. \(1+i\) has kernel \(\{O,T_2\}\) with \(T_2\) the rational 2-torsion point (e.g. \((0,0)\) on \(y^2=x^3+4x\)), so it is a degree-2 isogeny, not an automorphism; even-degree covariance needs the excluded 2-torsion/theta correction of C12-11.

### 1.2 Pure-step base-\(Y\) signed/odd-digit chains

Write the endpoint coefficients as \(x=A-1\), \(y=B\), so \(T=xI+yJ\). Fix odd base \(Y\) (the paper's \(Y=B^g\), odd) and require \(p\nmid Y\) and \(p\nmid d_h\) for every step digit \(d_h\).

A **pure-step chain** is a sequence \(T_0=0,T_1,\dots,T_t=T\) with increments
\[
\Delta_h=d_hY^{j_h}U_h,\qquad U_h\in\{I,J\},\qquad d_h\in\{0\}\cup\{\text{odd }d:0<|d|\le Y-2\},
\]
one or more odd steps per coordinate and base place. This includes:

* **NOTE unsigned split:** expand each coordinate in base \(Y\) with digits \(0,\dots,Y-1\), split each nonzero even digit \(c\) into \((c-1)+1\), and emit one step \(dY^hI\) or \(dY^hJ\) per resulting odd digit; negative coordinates use a global sign on digits. This is the published NOTE construction.
* **C10 scalar signed chain:** for each coordinate iterate \(r=m\bmod Y\), take \(c=r\) if \(r\) odd, \(c=r-Y\) if \(r>0\) even, \(c=0\) if \(r=0\), \(m\leftarrow(m-c)/Y\); digits are signed odd with \(|c|\le Y-2\), plus a possible top carry \(\pm1\). One step per nonzero coordinate digit.
* **Pure-axis DP:** allows arbitrary joint carries \((X_h,Y_h)\) and up to four odd steps per place along \(I\) or \(J\), which includes NOTE splits, signed carries, and mixed representations beyond either fixed schedule. It is the allowed Gaussian unit model (since Gaussian has no diagonal unit) and the Eisenstein control.

### 1.3 Joint CM-unit expansion

Allow every increment direction to be an allowed **unit** \(U_h=a_hI+b_hJ\) in the unit set:
\[
\Delta_h=d_hY^{j_h}U_h,\qquad U_h\in\mathcal U,\quad \mathcal U=
\begin{cases}
\{\pm I,\pm J,\pm(I+J)\},&\text{Eisenstein},\\
\{\pm I,\pm J\},&\text{Gaussian},
\end{cases}
\]
with the overall sign absorbed into the signed odd digit \(d_h\). Equivalently each step vector at place \(h\) is \(d_hY^h(a_h,b_h)\) with \(d_h\) odd nonzero, supported on one of the unit lines. The chain is
\[
T=\sum_{h} d_hY^{j_h}(I\text{-}J\text{ coordinates of }U_h),\qquad T_0=0,\quad T_s=\sum_{l<s}\Delta_l.
\]
In the Eisenstein case a common digit \(d\) on \(I\) and \(J\) is the single step \(d(I+J)=-dJ^2\) instead of two steps \(dI\) and \(dJ\). Carries \((X_h,Y_h)\) can be chosen so that the residual pair aligns along a unit line (e.g. \(X_h\equiv Y_h\pmod Y\) exposes a diagonal digit at place \(h\)). In the Gaussian case the only unit lines are the coordinate axes; allowing \((1,1)\) or \((1,-1)\) is **not** a CM-unit expansion and is excluded from all legal variants.

**Admissibility constraints retained in DP and reconstruction:**
1. every digit is odd, nonzero, \(|d|\le Y-2\);
2. \(p\nmid Yd\) (prime-to-\(p\)); negative digits are allowed;
3. every step direction has CM norm \(1\);
4. intermediate endpoints \(T_s\) are tracked; intermediate endpoints equal to \(O\) modulo the base column order are permitted (as in C10, partial products \(p_j\) may vanish and the regular identity still holds); exact final reconstruction \(T_t=T\) is verified;
5. fixed covariance bases and \(J\)-change bases must be nonzero on the admissible paired locus; finite-field tests check this explicitly.

### 1.4 Unit-step gate factorization and counting

Let \(U=aI+bJ\) be an allowed unit direction and \(w=dY^h v\). Since \(U\) is an automorphism (degree \(1\)), elliptic-net covariance gives
\[
W_{Uw}=M_U(w)W_w,\qquad W_{dY^hUv}=W_{U(dY^h v)}
=\underbrace{M_U(dY^h v)}_{\Gamma_h(v)}\underbrace{\operatorname{sgn}(d)C_{|d|Y^h,v}}_{Q_h(v)}W_v. \tag{1.1}
\]
Here \(M_U(w)\) is a fixed-base quadratic monomial in the components of \(w\) (and fixed small-index net values), and
\[
C_{|d|Y^h,v}=\operatorname{sgn}(d)\,C_{|d|,Y^hv}\prod_{j=0}^{h-1}C_{Y,Y^jv},\qquad
q_h:= h+\mathbf 1_{|d|>1}\quad\text{quotient factors per term}. \tag{1.2}
\]
For \(I\) (identity), \(M_I=1\) and no fixed bases are added. For \(J\) and diagonal \(D=I+J=-J^2\):
* **rank 2:** \(M_U(w)\) simplifies from \(\mathcal J_U(w)c_U^{1-D_w}\) to a sign times a power of \(\beta\) (the root of \(J^2+J+I=0\) or \(i^2+1=0\)); \(\beta\) is one fixed base, shared by every nonidentity unit direction (including \(D\), whose differential is \(1+\beta=-\beta^2\) in Eisenstein). Effective extra covariance bases over \(I\): **1** if any non-\(I\) direction is used, **0** if only \(I\).
* **rank 4:** \(\mathcal J_{J_U}(w)=\prod_{j=1}^4 W_{t_j}^{A_j(w)}\prod_{i<j}W_{t_i+t_j}^{w_iw_j}\), where \(t_j\) are the columns of the block-diagonal matrix of \(U\) and \(c_U=U^*\omega/\omega\). For \(U\ne I\) this uses **10 fixed \(W\)-bases** (4 columns + 6 pairwise sums, counted up to sign). For Eisenstein \(J\) and \(D\), the sets overlap; using both costs **13 distinct bases** (10 for \(J\) alone, 3 new for \(D\)); using \(D\) alone costs 10. For Gaussian illegal \(D=(1,1)\), the hypothetical union \(J\cup D\) has 18 bases, but this move is forbidden.

The generalized matrix Ward gate (NOTE §3.2) applies to any finite sequence of integer endpoint matrices \(T_h\), with
\[
\Omega(v)=\sum_{h=0}^{t-1}\Gamma_h(v)Q_h(v)\,
W_{(T_{h+1}+T_h)v+2e}\prod_{\substack{0\le j\le t\\j\ne h,h+1}}p_j,
\qquad p_j=W_{T_jv+e}^2,\quad p_0=W_e^2=1, \tag{1.3}
\]
and telescopes to \(\frac{W_{Tv}}{W_v}W_{Tv+2e}\prod_{j=1}^{t-1}p_j\), with the same support/regularization proof as NOTE under annihilation and admissibility. At \(v=0\), each term contributes \(c_{U_h}d_hY^{j_h}W_{2e}\), whose sum is the differential \((A-1)+B\beta=-1\) times \(W_{2e}=-Z_1\), so \(\Omega(0)=-Z_1\) independently of the chosen legal unit chain.

### 1.5 Exact cost vector and objective

For a chain of \(t\) steps \((j_i,U_i,d_i)\), with direction-dependent per-step fixed-base factor count \(b_{U_i}\) (rank 2: \(0\) for \(I\), \(1\) otherwise; rank 4: \(0\) for \(I\), \(10\) otherwise), define:
\[
h_0=2t-1,\qquad q_i=j_i+\mathbf 1_{|d_i|>1},\qquad
S_i=j_iY^2+\mathbf 1_{|d_i|>1}d_i^2,
\]
\[
H_1=\max_i q_i,\qquad E_{\max}=\frac{h_0Y^2+9\max_iS_i}{Y^2},\qquad
W_{\rm sum}=\sum_{i=1}^t\bigl(h_0+q_i+b_{U_i}\bigr),\qquad
W_{\max}=h_0+\max_i(q_i+b_{U_i}),
\]
\[
C=\#\bigl\{\text{distinct fixed covariance bases used}\bigr\},\qquad
\text{coefficient height}=\max_i|d_i|,\quad \max_s\|T_s\|_\infty. \tag{1.4}
\]
Here \(E_{\max}\) is the C10 lift-degree proxy \(e_0=h_0H_W^2+(H_C+2)^2\sum_\nu b_\nu^2\) evaluated at \(H_W=Y,H_C=1\) on the worst term; \(W_{\rm sum}\) is the total normal-form factor count (ordinary-net sites \(h_0\), quotient factors \(q_i\), fixed-base monomial factors \(b_{U_i}\)) and \(W_{\max}\) the heaviest term weight. Unlike C12-10's degree-3 kernel polynomial, a unit step does **not** create extra ordinary-net monomials; it adds fixed bases counted by \(C\) and \(b_U\).

The exact **Pareto objective vector** is
\[
\mathcal V=(t,H_1,E_{\max},W_{\rm sum},W_{\max},C). \tag{1.5}
\]
For scalar optimization we evaluate the following keys on the exact Pareto front:
* `steps`: lexicographic \((t,H_1,E_{\max},W_{\rm sum},C,W_{\max})\);
* `h1`: \((H_1,t,E_{\max},W_{\rm sum},C,W_{\max})\);
* `lift`: \((E_{\max},t,H_1,W_{\rm sum},C,W_{\max})\);
* `weight`: \((W_{\rm sum},t,H_1,E_{\max},C,W_{\max})\);
* **default balanced:** \(J_{\rm def}=t+H_1+\frac18E_{\max}+\frac18W_{\rm sum}+\frac12C\).

This prices a unit step by its actual ordinary-net, quotient, and fixed-base/covariance-basis impact, not by step count alone. Different weights are appropriate in different regimes: \(H_1\) controls the separated window exponent \(n^{h_1/2}\), \(E_{\max}\) the lift degree, \(C\) setup covariance bases, and \(W_{\rm sum}\) per-query term work.

---

## 2. Dynamic programming over residual/carry pairs

At base place \(h\), write the unrepresented residual/carry as \(R_h=(X_h,Y_h)\in\mathbb Z^2\). An action at place \(h\) is a multiset of \(k\in\{0,\dots,K\}\) steps \((U_i,d_i)\) with allowed unit directions and signed odd digits \(|d_i|\le Y-2\), total digit vector \(s_h=\sum d_i(a_i,b_i)\). The transition is
\[
R_{h+1}=\frac{R_h-s_h}{Y}\in\mathbb Z^2,\qquad R_0=(A-1,B),\qquad R_L=(0,0). \tag{2.1}
\]
For an action at place \(h\), the local contributions are
\[
H_1^{\rm act}=h+\mathbf 1_{\exists |d_i|>1},\quad
E^{\rm act}_q=hY^2+\max_{|d_i|>1}d_i^2,\quad
q^{\rm act}=kh+\#\{|d_i|>1\},
\]
\[
b^{\rm act}=\sum b_{U_i},\quad
M^{\rm act}=h+\max_i(\mathbf 1_{|d_i|>1}+b_{U_i}),\quad
\text{mask}=\bigvee_i \operatorname{bit}(U_i). \tag{2.2}
\]
Suffix cost combines by additive \(t,q,b\), max \(H_1,E_q,M\), and bitwise-OR mask. The Pareto front at each layer is pruned by componentwise dominance with mask inclusion; actions are deduplicated/dominance-pruned per digit vector. The backward layered DP starts from \(R_L=(0,0)\) and computes all endpoints in the box simultaneously:
\[
\mathrm{dp}[h][R]=\text{Pareto front of } \mathrm{dp}[h+1][R'] \text{ combined with all actions } s_h+Y R'=R. \tag{2.3}
\]
Parameters: \(R_0\in[-6,6]^2\), \(Y\in\{5,7,9\}\), \(L=4\) places \(0..3\), \(K=4\) steps/place, residual box \(|R_h|\le12\). The cap \(K=4\) contains every pure NOTE signed split for endpoints in this box (each coordinate needs at most two odd pieces per place) and every baseline signed chain; it is a finite-box action model, not a claim about all \(K\) or all endpoints. All intermediate endpoints are reconstructed and verified exactly, with oddness, negative digits, unit norm, and endpoint sum checked from scratch.

**Observed DP complexity (saved output):** action counts per place range from 213 (two directions, \(Y=5\)) to 3,811 (three directions, \(Y=9\)); states per layer are at most 625; maximum Pareto front over all layers is **17**; maximum raw transitions per layer is **73,997**; total DP preparation+run wall time **2.953 s**. All 12 runs represent all 169 endpoints. The script's full deterministic runtime including finite-field net checks is **3.229 s** (well under 2 min).

---

## 3. Exhaustive small-endpoint results

All numbers below are exact from `c12_cm_units_output.txt`. Variants compared:
* `EU`: Eisenstein unit DP (directions \(I,J,D\)), balanced \(J_{\rm def}\);
* `EA`: pure-axis \((I,J)\) DP, balanced (also Gaussian allowed `GA`);
* `GI*`: Gaussian illegal \(1+i=(1,1)\) DP control (hypothetical, **excluded**);
* `NOTE`: pure NOTE unsigned base-\(Y\) split;
* `SIGN`: C10 scalar signed odd-digit chains.

### 3.1 Summary at \(Y=5\) (169 endpoints each)

| rank | variant | avg \(t\) | avg \(h_0\) | avg \(H_1\) | avg \(E_{\max}\) | avg \(W_{\rm sum}\) | avg \(C\) | max \(t\) | max \(H_1\) | max \(E_{\max}\) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | `EU` Eisenstein units | 2.213 | 3.432 | 0.888 | 8.693 | 11.22 | 0.92 | 4 | 1 | 14.00 |
| 2 | `EA` axes / Gaussian allowed | 2.769 | 4.544 | 0.852 | 8.941 | 17.01 | 0.92 | 4 | 1 | 14.00 |
| 2 | `GI*` illegal \(1+i\) | 2.213 | 3.432 | 0.888 | 8.693 | 11.22 | 0.92 | 4 | 1 | 14.00 |
| 2 | `NOTE` unsigned split | 2.769 | 4.544 | 0.852 | 10.304 | 16.75 | 0.92 | 4 | 1 | 16.00 |
| 2 | `SIGN` C10 signed | 2.769 | 4.544 | 0.947 | 12.520 | 17.36 | 0.92 | 4 | 1 | 16.00 |
| 4 | `EU` Eisenstein units | 2.260 | 3.527 | 0.840 | 8.635 | 24.15 | 10.01 | 4 | 1 | 14.00 |
| 4 | `EA` axes / Gaussian allowed | 2.769 | 4.544 | 0.852 | 8.941 | 29.47 | 9.23 | 4 | 1 | 14.00 |
| 4 | `GI*` illegal \(1+i\) | 2.521 | 4.047 | 0.840 | 8.406 | 27.05 | 9.23 | 4 | 1 | 14.00 |
| 4 | `NOTE` unsigned split | 2.769 | 4.544 | 0.852 | 10.304 | 29.21 | 9.23 | 4 | 1 | 16.00 |
| 4 | `SIGN` C10 signed | 2.769 | 4.544 | 0.947 | 12.520 | 29.82 | 9.23 | 4 | 1 | 16.00 |

### 3.2 Step/total comparisons over all three bases

`EU vs EA` paired counts `<,=,>` over the 169 endpoints:

| Y | rank | t (`<,=,>`) | total t EU/EA | \(E_{\max}\) (`<,=,>`) | \(W_{\rm sum}\) (`<,=,>`) | \(C\) (`<,=,>`) |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 2 | 88, 81, 0 | 374 / 468 | 60, 81, 28 | 88, 81, 0 | 0, 169, 0 |
| 5 | 4 | 80, 89, 0 | 382 / 468 | 60, 85, 24 | 84, 85, 0 | 0, 125, 44 |
| 7 | 2 | 102, 67, 0 | 360 / 468 | 66, 67, 36 | 102, 67, 0 | 0, 169, 0 |
| 7 | 4 | 96, 73, 0 | 366 / 468 | 64, 71, 34 | 98, 71, 0 | 0, 115, 54 |
| 9 | 2 | 110, 59, 0 | 352 / 468 | 88, 59, 22 | 110, 59, 0 | 0, 169, 0 |
| 9 | 4 | 106, 63, 0 | 356 / 468 | 86, 61, 22 | 108, 61, 0 | 0, 109, 60 |

Thus the Eisenstein diagonal direction **never increases steps** in the box and saves steps on roughly half to two-thirds of inputs; the saving is finite and input-dependent (integer parity/carry patterns), not an exponent reduction. In rank 4 it sometimes uses both \(J\) and \(D\), raising covariance-base union \(C\) from 10 to 13 on 44/54/60 endpoints at \(Y=5/7/9\); average \(C\) rises from 9.23 to 10.01/10.19/10.30, while average \(W_{\rm sum}\) still falls.

Other paired comparisons (all \(Y\), both ranks):
* `EU vs SIGN`: steps lower on the same counts as `EU vs EA` (88/102/110 rank 2, 80/96/106 rank 4); `EU` has lower \(E_{\max}\) on 114/126/126 endpoints (Y=5/7/9, rank 2; 114/126/126 rank 4) and equal on the rest, never higher. `EU` has lower \(W_{\rm sum}\) on 96/114/122 endpoints and equal on 59/47/47; on 14/8/0 endpoints (Y=5/7/9) the balanced `EU` chain has larger \(W_{\rm sum}\) than `SIGN` despite never using more steps (a finite weight-vs-other-costs tradeoff).
* `EA vs SIGN`: steps equal on all 169; `EA` improves \(E_{\max}\) on 96/120/120 endpoints (Y=5/7/9, 0 worse) and improves or ties/varies \(W_{\rm sum}\) (Y=5 `<,=,>` 48,89,32; Y=9 100,69,0).
* `SIGN vs NOTE`: step counts equal on all 169 in this small box; signed recoding worsens \(E_{\max}\) on 56/120/120 endpoints (Y=5/7/9) and improves none because the top-carry/quotient-square tradeoff dominates at small digits; this is an honest small-box observation, not a general refutation of C10's larger-\(d\) results.
* `GA vs SIGN/NOTE`: identical to `EA`, since Gaussian allowed units are only \(I,J\); no diagonal saving exists.
* `GI* vs GA` (illegal control, hypothetical): fewer steps on 88/102/110 rank 2 and 36/42/46 rank 4 endpoints; cannot be used because \((1,1)=1+i\) is a nonunit. For rank 2 the illegal row coincides numerically with Eisenstein `EU` under the hypothetical base count; rank 4 illegal balanced optima differ because the hypothetical union base penalty is 18. All illegal rows are flagged `*` and excluded from every legal conclusion.

### 3.3 Objective conflict counts (fewer steps vs downstream cost)

Counts over 169 endpoints where the `steps`-optimal chain differs from another objective (Y=5/7/9):
* Eisenstein `EU`, rank 2: `step_t_lt_lift_t` = 82/64/22; on all of those (`step_fewer_Emax_higher`) the fewer-step chain has **strictly higher \(E_{\max}\)** than the lift-optimal chain. `step_H1_gt_h1min` = 42/42/42; `step_Wsum_gt_wmin` = 28/26/22.
* Eisenstein `EU`, rank 4: `step_t_lt_lift_t` = 82/64/22 and `step_fewer_Emax_higher` same; `step_H1_gt_h1min` = 42/42/42; `step_Wsum_gt_wmin` = 28/26/22; `step_C_gt_minC` = 52/60/64; `step_fewer_C_higher` = 30/28/12; and **8/6/4 endpoints where the `steps`-optimal chain is worse than the balanced optimum and actually takes fewer steps** (`step_t_lt_bal_t_bal_worse` = 8/6/4).
* Gaussian allowed `GA`/axes `EA`: only steps equal to axes; conflicts only from carry/digit splitting (`step_H1_gt_h1min` = 16/16/16, `step_Wsum_gt_wmin` = 40/40/40, `step_fewer_Emax_higher` = 20/0/0); no extra unit direction is available.

### 3.4 Exact reconstructed controls (all Y=5)

All chains below were reconstructed from the DP front, exact endpoint sums and prefixes verified, and match the metrics formulas (1.4).

**A. Fewer steps increase lift proxy \(E_{\max}\) (Eisenstein rank 2, endpoint \((-6,-1)\)):**

| rule | steps \((h,U,d)\) | prefixes \((I,J)\) | \(t,h_0\) | \(H_1\) | \(E_{\max}\) | \(W_{\rm sum},W_{\max}\) | \(C\) |
|---|---|---|---:|---:|---:|---:|---:|
| `steps` | \((0,D,-1),(1,I,-1)\) | \((0,0),(-1,-1),(-6,-1)\) | 2, 3 | 1 | **12.00** (300/25) | 8, 4 | 1 |
| `lift` | \((0,I,-3),(0,I,-3),(0,J,-1)\) | \((0,0),(-3,0),(-6,0),(-6,-1)\) | 3, 5 | 1 | **8.24** (206/25) | 18, 6 | 1 |
| `balanced` | same as `steps` | — | 2, 3 | 1 | 12.00 | 8, 4 | 1 |

The 2-step unit chain uses the diagonal \(D(-1)\) then a place-1 step; its lift proxy is higher (12.00 vs 8.24) because of \(S_i=25\) from the place-1 digit. Lift-first chooses 3 steps; balanced stays with 2 steps because \(W_{\rm sum}\) is much lower (8 vs 18). This is exactly the stopping-rule tradeoff.

**B. Fewer steps increase \(\max h_1\) (Gaussian/axes rank 2, endpoint \((3,0)\)):**

| rule | steps | \(t,h_0\) | \(H_1\) | \(E_{\max}\) | \(W_{\rm sum},W_{\max}\) | \(C\) |
|---|---|---|---:|---:|---:|---:|
| `steps` | \((0,I,3)\) | 1, 1 | **1** | 4.24 (106/25) | 2, 2 | 0 |
| `h1` | \((0,I,1),(0,I,1),(0,I,1)\) | 3, 5 | **0** | 5.00 (125/25) | 15, 5 | 0 |
| `balanced` | same as `steps` | 1, 1 | 1 | 4.24 | 2, 2 | 0 |

A single digit-3 step is one term and has lower \(E_{\max}\) and weight, but its quotient \(C_3\) gives \(h_1=1\) and hence a separated window factor \(n^{1/2}\); splitting into three unit digits at place 0 gives \(h_1=0\) at cost \(t=3,h_0=5,W_{\rm sum}=15\). An \(h_1\)-sensitive objective (or large-\(n\) window cost) chooses the 3-step chain despite more terms.

**C. Fewer steps increase covariance bases, \(H_1\), and lift proxy (Eisenstein rank 4, endpoint \((-3,-2)\)):**

| rule | steps | prefixes | \(t,h_0\) | \(H_1\) | \(E_{\max}\) | \(W_{\rm sum},W_{\max}\) | \(C\) (mask) |
|---|---|---|---:|---:|---:|---:|---:|
| `steps` | \((0,J,1),(0,D,-3)\) | \((0,0),(0,1),(-3,-2)\) | 2, 3 | **1** | **6.24** (156/25) | 27, 14 | **13** (\(J|D\)) |
| `balanced` | \((0,I,-1),(0,D,-1),(0,D,-1)\) | \((0,0),(-1,0),(-2,-1),(-3,-2)\) | 3, 5 | **0** | **5.00** (125/25) | 35, 15 | **10** (\(I|D\)) |
| `weight` | same as `steps` | — | 2, 3 | 1 | 6.24 | 27, 14 | 13 |
| `lift` | same as `balanced` | — | 3, 5 | 0 | 5.00 | 35, 15 | 10 |

The 2-step chain has lower term weight but uses both \(J\) and \(D\), so its covariance-base union rises from 10 to 13 and its \(H_1,E_{\max}\) are higher; balanced and lift choose the 3-step chain. (At endpoint \((1,2)\), \(|d|=1\) steps are also a clean measure-only comparison: `steps` picks 2-step \(J(1)+D(1)\) with \(C=13,W_{\rm sum}=26,E_{\max}=3\), while axes uses 3-step \(I(1)+J(1)+J(1)\) with \(C=10,W_{\rm sum}=35,E_{\max}=5\).)

**D. Pure finite diagonal saving (Eisenstein rank 2, endpoint \((1,1)\)):**

| variant | steps | \(t,h_0\) | \(H_1\) | \(E_{\max}\) | \(W_{\rm sum},W_{\max}\) | \(C\) |
|---|---|---|---:|---:|---:|---:|
| Eisenstein `EU` | \((0,D,1)\) | 1, 1 | 0 | 1.00 | 2, 2 | 1 |
| axes / Gaussian allowed | \((0,I,1),(0,J,1)\) | 2, 3 | 0 | 3.00 | 7, 4 | 1 |

Rank 2 diagonal is free covariance-wise (same single \(\beta\) base) and halves terms, \(h_0\), lift proxy, and term weight. In rank 4 the diagonal step uses 10 bases and, combined with \(J\) on other endpoints, can raise the union to 13 (control C), which is the main reason the rank-4 saving is smaller and not uniform.

**E. Gaussian illegal \(1+i\) control (excluded):**

* Endpoint \((1,1)\), rank 2: allowed Gaussian `I(1),J(1)` has \(t=2,h_0=3,E_{\max}=3,W_{\rm sum}=7\); illegal one-step \(D(1)=1+i\) would have \(t=1,h_0=1,E_{\max}=1,W_{\rm sum}=2\).
* Actual Frobenius endpoint \((-4,2)\) of \(E/\mathbb F_{13}:y^2=x^3+x\) (\(i=8\)): allowed balanced 4-step chain \((0,I,-3),(0,I,-1),(0,J,1),(0,J,1)\) has \(t=4,h_0=7,H_1=1,E_{\max}=10.24,W_{\rm sum}=31,C=1\); illegal 3-step chain \((0,I,-3),(0,J,3),(0,I+J,-1)\) would have \(t=3,h_0=5,H_1=1,E_{\max}=8.24,W_{\rm sum}=19,C=1\). The apparent gain is rejected because \(1+i\) is a nonunit and its covariance is even-degree/2-torsion, not a fixed-base unit monomial.

---

## 4. Finite-field net verification

The script reuses/adapts the confluent determinant net \(W_{\det}\), Ward-recurrence `Net`, division-polynomial `C_regular`, and standard curve arithmetic from C12-10/published scripts. All arithmetic is exact in \(\mathbb F_p\); no random choices. On each case we built an actual small CM curve, paired columns, verified orientation \((A-1)+B\beta\equiv -1\pmod p\) (differential \(-1\)), verified \(T=\pi-1\) annihilates every rational point, reconstructed the DP chain, and checked:

1. **Unit covariance:** \(W_{Uw}=M_U(w)W_w\) with explicit fixed-base monomial \(M_U\); all fixed bases nonzero.
2. **Step factorization:** \(W_{dY^hUv}=M_U(dY^hv)\operatorname{sgn}(d)C_{|d|Y^h,v}W_v\) for every chain step on the grid.
3. **\(C\)-composition:** \(C_{|d|Y^h,v}=\operatorname{sgn}(d)C_{|d|,Y^hv}\prod_{j<h}C_{Y,Y^jv}\) cross-checked against \(C_{\text{regular}}\) where the scalar degree is small.
4. **Gate support/telescope:** \(\Omega(v)\ne0\iff R_v=O\) on the test grid plus extra solution vectors; no failures, solution \(p_j\) zeros 0, intermediate partial-zero nonsolutions observed and harmless.
5. **\(v=0\) value:** \(\Omega(0)=-Z_1=-2y_1\) for both ranks and both CM families.
6. **Non-annihilating telescope identity:** tested with a shorter unit chain (including diagonal \(D\) in Eisenstein) and RHS \(W_{Tv}/W_v\cdot W_{Tv+2e}\prod p_j\); all non-skipped vectors matched.
7. **Gaussian \(1+i\) exclusion:** verified norm/det 2, kernel \(T_2=(0,0)\) on \(E/\mathbb F_{29}:y^2=x^3+4x\), image size 20 of 39, and failure of unit-style covariance.

| Case | Curve | Rank | Endpoint \(T\) | DP chain \((h,U,d)\) | Unit cov. checks | Step factor checks | C-comp. checks | Gate vecs (sols/nons) | Support fails | \(v=0\) (expected) | Nonann. telescope |
|---|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
| `j0 E/F7 rank2` | \(y^2=x^3+1,\ \beta=2\) | 2 | \((-4,-2)\) | \(I(-3),J(-1),D(-1)\) at \(h=0\) | 48 | 75 | 27 | 25 (3/22) | 0 | 1 (1) | 22 ok, 3 skip |
| `j0 E/F13 rank4` | \(y^2=x^3+2,\ \beta=3\) | 4 | \((-5,-3)\) | \(2I(-1),D(-3)\) at \(h=0\) | 160 | 243 | 27 | 113 (33/80) | 0 | 5 (5) | 80 ok, 33 skip |
| `j1728 E/F13 rank2` | \(y^2=x^3+x,\ i=8\) | 2 | \((-4,2)\) | \(I(-3),I(-1),2J(1)\) | 24 | 100 | 36 | 25 (1/24) | 0 | 1 (1) | 24 ok, 1 skip |
| `j1728 E/F29 rank4` | \(y^2=x^3+4x,\ i=17\) | 4 | \((-6,2)\) | \(2I(-3),2J(1)\) | 80 | 324 | 36 | 107 (25/82) | 0 | 7 (7) | 82 ok, 25 skip |

Intermediate partial-zero nonsolutions occurred in all cases (`nons_pzero` = 2, 9, 2, 12) with 0 gate failures; solution \(p_j\) zeros = 0. The Eisenstein rank-2 and rank-4 gate chains both use the diagonal unit \(D\); the Gaussian gate chains use only \(I,J\).

**Illegal Gaussian \(1+i\) finite-field witness:** on \(E/\mathbb F_{29}:y^2=x^3+4x\), \(i=17\), \(\#E=40\); \(T_2=(0,0)\) is rational 2-torsion and \([1+i]T_2=O\); the affine image of \([1+i]\) has size 20 (< 39 affine points), so it is not injective/automorphism. For paired rank-2 columns \([(1,11),(28,13)]\), the unit-style covariance formula with \(c_{1+i}=1+i=18\) and \(\mathcal J_{I+J}\cdot c^{1-D}\) gives 6 matches, **14 failures**, 5 zero-\(W_w\) skips (example \(((-2,-2), \text{LHS}=16, \text{RHS}=14)\)). Thus \(1+i\) is not merely forbidden by convention; the actual unit covariance identity fails.

**Aggregate:** `TOTAL ASSERTIONS: checks=1847 fails=0`; `Runtime: 3.229 s`; `VERDICT: ALL C12-15 CM-UNIT CHECKS PASSED`. The 1,847 assertions include all DP endpoint-representation checks, algebra checks, unit covariance, step factorization, \(C\)-composition, gate support/telescope, \(v=0\), non-annihilating telescopes, illegal \(1+i\) checks, and control-chain checks.

---

## 5. Cost accounting, stopping rule, and scope

### 5.1 What changes and what does not

| Quantity | Effect of allowed CM-unit steps | Verdict |
|---|---|---|
| DP / setup | finite exact DP over \((X_h,Y_h)\) residual pairs; observed action profiles 213–3,811, states \(\le625\), max front 17, total DP wall 2.953 s. No online DP needed in the gate; it is an offline digit-planning optimization for a given endpoint \((A-1,B)\), base \(Y\), rank and objective. | Finite planning cost; not asymptotic. |
| Terms \(t\), \(h_0=2t-1\) | Diagonal unit combines common \(I,J\) digits into one step; in finite box saves \(t\) on 80–110/169 endpoints, average rank-2 \(t\) 2.213 vs 2.769 at \(Y=5\). | Finite input-dependent saving; worst case unchanged \(O(d)\) terms, \(h_0=O(d)\). |
| \(\max h_1\) | A unit step still has scalar quotient \(C_{|d|Y^h,v}\) with \(q_h=h+\mathbf 1_{|d|>1}\); diagonal uses one scalar quotient, not two, but worst-case base-\(Y\) places and top carry remain \(\lceil d/2\rceil+O(1)\). | Leading bound **unchanged**; no interval-exponent reduction \(n^{d/4}\to\cdots\); finite ties possible. |
| Lift proxy \(E_{\max}\) | Same proxy \(e_0/Y^2=h_0+9\max\sum b_\nu^2/Y^2\). Unit covariance adds no ordinary-net expansion (unlike degree-3 kernel factor); fewer steps can raise \(E_{\max}\) by moving a digit to a higher place (control A: 12.00 vs 8.24). | Example-dependent; lift-first may reject a fewer-step chain. |
| Term weights \(W_{\rm sum},W_{\max}\) | Each term \(h_0+q_i+b_{U_i}\) factors; \(b_U=1\) rank 2 non-\(I\), \(b_U=10\) rank 4 non-\(I\). Average \(W_{\rm sum}\) falls at \(Y=5\) rank 2 (11.22 vs 17.01) and rank 4 (24.15 vs 29.47); it is not uniformly lower on every endpoint/objective (on 14/169 small-box endpoints the balanced Eisenstein chain trades a different weighted cost for larger \(W_{\rm sum}\) than signed chains). | Finite per-query saving; must be priced with bases, not steps alone. |
| Extra covariance bases \(C\) | Rank 2: all non-\(I\) unit directions share one \(\beta\) base; extra over \(I\)-only is at most 1 (no increase vs \(J\)). Rank 4: each non-\(I\) direction contributes 10 fixed \(W\)-bases; Eisenstein \(J+D\) union is 13 (3 new) vs \(J\)-only 10; a chain using only \(I\) has 0. No new columns or \(Y\)-levels. | Finite constant extra bases for fixed CM/rank; absorbed in \(D_*\); charged explicitly in objective and can make fewer steps worse (control C). |
| Coefficient heights / admissibility | DP digits \(|d|\le Y-2\) (controls use \(|d|\le3\)); intermediate endpoints \(T_s\) stay bounded in box (\(\max\|T_s\|_\infty\le6\) in controls); negative digits used; all increments odd nonzero; \(p\nmid Yd\) required; fixed covariance bases nonzero; intermediate \(O\)/partial zeros allowed and verified harmless. | No new admissibility beyond NOTE + fixed-base nonzero; no coefficient blowup in tested box. |
| Columns, frequencies, nodes, memory, leading constant | No new column family; rank 2/4 columns remain \(O(a+gd)\); all \(Y\)-powers (\(Y^{10},Y^6,Y^4,Y^8,Y^2\)), node count, local Gaussian dimension and conditional \(\sqrt6\) constant are unchanged. | **No leading-constant or exponent change.** |

### 5.2 Stopping rule

Use the legal unit expansion only when all of the following hold:
1. **Unit norm condition:** \(N(U)=1\). Reject Gaussian \((1,1)=1+i\) and \((1,-1)=1-i\) (norm 2), Eisenstein nonunits such as \(1-J\) (norm 3), and any nonunit matrix direction. A nonunit step belongs to even-degree/degree-\(>1\) covariance, not to unit covariance, and is out of scope (C12-10/C12-11).
2. **Digit/prime conditions:** \(d_i\) odd nonzero, \(|d_i|\le Y-2\) (or declared top carry), \(p\nmid Yd_i\); reject even/zero digits or steps introducing p-primary factors.
3. **Admissibility/fixed-base condition:** all fixed covariance bases and \(J\)-change bases nonzero; if a failed fixed-base test yields a small relation with nonzero coefficient on \(Q\), use the existing fallback; otherwise reject/alternative input.
4. **Weighted downstream stop:** compare against the pure-axis/signed/NOTE baseline on the actual objective vector (terms/\(h_0\), max \(h_1\), \(E_{\max}\), \(W_{\rm sum}\), \(C\)). **Stop and keep the baseline if fewer steps increase the weighted downstream cost** (controls A–C: e.g. \(E_{\max}\) 8.24 \(\to\) 12.00, \(\max h_1\) 0 \(\to\) 1, or bases 10 \(\to\) 13 with balanced cost worse on 8/6/4 rank-4 endpoints). If the \(h_1\)-sensitive window cost \(n^{h_1/2}\) or covariance setup dominates, prefer more steps with lower \(h_1\)/bases; if per-query term weight/lift dominates, the fewer-step unit chain can win. No universal step-count rule is claimed.
5. **Finite-box DP stop:** the DP result is exact only for the declared box \([-6,6]^2\), \(Y\in\{5,7,9\}\), \(L=4\), \(K=4\); outside this box re-run the DP with appropriate bounds, not extrapolate the counts.

### 5.3 What is proved vs toy evidence vs non-claims

**Exact algebra (proved):**
* Unit classifications and norm identities for both CM orders; \(I+J=-J^2\) is a unit in Eisenstein; \(1\pm i\) have norm/det 2 and are nonunits in Gaussian.
* Unit-step covariance factorization (1.1)–(1.2) on the admissible locus; fixed-base monomial structure and base counts (rank 2 one shared \(\beta\); rank 4 ten per nonidentity direction, union 13 for \(J,D\)).
* Generalized Ward gate (1.3) with unit increments, support/regularization and \(v=0\) value \(-Z_1\) under the NOTE odd-block/admissibility and annihilation hypotheses.
* Exact cost formulas (1.4) and exactness of the backward Pareto DP within its finite box/action model.

**Toy / finite evidence only:**
* Exhaustive DP comparison over 169 endpoints, \(Y=5,7,9\), rank 2/4, 12 runs, 1,847 assertions 0 failures, saved output runtime 3.229 s.
* Finite-field net checks on four small curves (\(p=7,13,13,29\)), rank 2 and 4, including diagonal unit gate chains, partial-zero nonsolutions, \(v=0\), non-annihilating telescope, and Gaussian \(1+i\) failure. These verify the formulas on tested instances, not as a machine-checked proof for all curves/characteristics.
* The finite-box averages are small-instance statistics (with \(K=4\), \(L=4\)), not asymptotic performance predictions.

**Non-claims:** no generic-curve ECDLP improvement, no \(O(n^{1/3})\) or practical attack claim, no numerical claim for deployed curves, no change to the conditional \(\sqrt6\) leading constant or any \(Y\)-power/interval exponent, no claim for growing-degree CM covariance, no Lean formalization, and no assertion that the DP counts extend beyond the tested box or beyond fixed CM \(j=0,1728\) degree-1 units. Everything remains conditional on Zhang's Theorem 1.2 framework as in `NOTE.md`.

---

## 6. Files

* `C12_CM_UNITS_OPTION.md` — this derivation, DP/cost accounting, exhaustive results, controls, verdict.
* `c12_cm_units_toy.py` — deterministic standard-library script (DP, exhaustive comparison, controls, finite-field nets; runtime 3.229 s saved).
* `c12_cm_units_output.txt` — saved output (`TOTAL ASSERTIONS: checks=1847 fails=0`; `Runtime: 3.229 s`; `VERDICT: ALL C12-15 CM-UNIT CHECKS PASSED`).

Run:
```text
python c12_cm_units_toy.py > c12_cm_units_output.txt
```
