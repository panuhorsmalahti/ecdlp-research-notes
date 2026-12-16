# C10 Idea 18 — Joint elliptic-net column/ordinate planning: exact small-scale study

**Date:** 16 Dec 2026  
**Track:** Ordinary prime-field ECDLP, Zhang `ec-dlog-sqrt12` official TeX: `nets.tex` Sec. 3, `search.tex` Sec. 4, `tate.tex` Sec. 5, `lifting.tex` Sec. 7, `arithmetic.tex` Sec. 8, `cost.tex` Sec. 10.  
**Deliverables (only these created):** `C10_COLUMN_PLANNING_OPTION.md`, `c10_column_planning_toy.py`, `c10_column_planning_output.txt`. No existing file was modified.  
**Script:** deterministic stdlib Python, **~0.24 s** runtime, no O(n^(1/3)) or practical-ECDLP claim.

---

## 0. Verdict

1. **Section 4 construction extracted exactly.** The new net's rank is the number of chosen column/base points \(s\) (not the \(\mathbb Q\)-rank of \(T\), which is the old rank 1 or 2). The unshifted columns are \(B^l e_1\) from the base-\(Y\)-digit \(\times\) base-\(B\)-digit convolution without carries, plus, for rank-2 quotient indices \(Y^s v\), columns \(Y^s e_2\). Each non-first column is shifted by \(c_j e_1\), \(c_j\in\{0,\ldots,2j-1\}\), avoiding \(O\) and previous points/negatives, and the first column's coefficient absorbs \(-\sum c_j u_j\). Total columns are \(O(a+gd)\), branches \(2^s\), column exclusions at most \(s^2-1\).
2. **Exact no-log identities.** Besides the known net axioms \(W_e=1,W_{-v}=-W_v,W_{2e}=Z_1\), \(C_{1,v}=1,C_{b,-v}=C_{b,v}\), \(C_{bc,v}=C_{b,cv}C_{c,v}\) and the radix chain \(C_{cY^h,v}=C_{c,Y^hv}\prod_{j<h}C_{Y,Y^jv}\), the annihilator gives **\(W_{Mv+e}=W_e=1\)** (and \(W_{Mv+2e}=W_{2e}=Z_1\) if a middle coefficient \(A_j+A_{j+1}=M\)). In the \(t=3\) test chains this removes 4 of the 5 raw ordinary factors per term, reducing effective \(h_0=2t-1=5\) to max \(3\) and saving **2.15–2.48 bits** in the declared nominal proxy even before column changes. None of these identities uses an unknown discrete log; \(M\) is the known odd annihilator from point counting/order search.
3. **Joint planning is a height-vs-rank trade-off, with losing controls.** Reexpressing all required query indices on subsets of canonical columns and verifying the change-of-net identity \(W_{Tv}=J_T(v)\widetilde W_v\), \(C_{b,Tv}=J_T(v)^{b^2-1}\widetilde C_{b,v}\) exactly in rank 1 and rank 2 (144 finite-field net checks, **0 failures**), **every scenario has rank reductions that lose**: e.g. E/F101 search \(s:5\to3\) raises \(H_W:128\to10{,}464\), \(H_C:6\to902\), \(K:2.16\times10^8\to6.50\times10^{11}\), losing \(+42.89\) proxy bits despite branches \(32\to8\); E/F1009 search \(s:8\to4\) loses \(+67.70\) bits; E/F13 order \(s:4\to2\) loses \(+10.55\) bits.
4. **Some small/structured/boundary instances do win hidden-factor proxy bits.** On the tiny \(t=3\) fixtures, dropping a boundary column carrying only small constant/centre digits reduces \(s\) with modest height growth: F13 order \(4\to3\) (\(-4.04\) bits), F13 search \(4\to2\) (\(-5.58\)), F1009 order \(5\to4\) (\(-3.22\)), F1009 search \(8\to6\) (\(-4.10\)). E/F101 search and order stress show **no** winning reduction. These are support-adaptive finite-size effects (here \(k_0=1\) or a short centre), not generic large-order rank reduction; \(H_J\) (normalization exponent norm) often rises even when the proxy wins.
5. **Collision/compression laws and stopping rule.** Deterministic negation pairs \(\{t,-t\}\) give one \(x\)-class per pair; structured moduli \(r\mid B^m\pm1\) produce deterministic column collisions/negations (e.g. \(17^4\equiv-1\pmod{41761}\) and \(5^4\equiv-1\pmod{313}\): 3 negation pairs each, 3 columns shifted), while 24 random primes of the same size had **0** collisions and 0 shifts; 12 actual random small curves had 3 negation pairs (at small orders 15/65/3) and one failure only at \(r=3\le 2s-1\), outside the paper's \(r>8aB\) regime. Rank-2 random targets on E/F101 and E/F1009 need zero shifts on average 0.75 and 0.91 columns respectively; E/F13 order 9 is tight. Generic large-order inputs do **not** admit height-free rank reduction: dropping a load-bearing \(B^l e_1\) (or \(Y^s e_2\)) multiplies a coefficient by \(B^{l-e}\) (or \(Y^{s-t}\)), so \(K\propto s^2 H^2\) grows by about \(B^{2(l-e)}((s-1)/s)^2\gg1\) while branches only halve. **Stop the generic rank-reduction search**; retain only support-adaptive zero/boundary-column pruning and constant-factor \(W_e=1\) removal as hidden-factor engineering, with no leading-constant or \(Y\)-power change.

---

## 1. Exact Section 4/3 extraction

### 1.1 Columns and admissibility (`search.tex` §4.3, lines 73–109)

Let \(M\) be an odd annihilator prime to \(p\). Write \(M\) in base \(Y=B^g\); split each nonzero even digit \(c\) as \((c-1)+1\), order by increasing place with the two pieces consecutive. This gives \(0=A_0<A_1<\cdots<A_t=M\) with positive odd steps \(b_j=A_{j+1}-A_j\), \(t\le 2d\) (sharp \(2d-1\) by parity). Each \(\Omega\) summand has \(h_0=2t-1\le4d-1\) ordinary factors and \(h_1\le d\) quotients, using
\[
\Omega(v)=\sum_{j<t} C_{b_j,v}W_{(A_{j+1}+A_j)v+2e}
 \prod_{0\le h\le t,\ h\ne j,j+1}W_{A_hv+e}^2,
\qquad
C_{cY^h,v}=C_{c,Y^hv}\prod_{j<h}C_{Y,Y^jv}.
\]

For each ordinary index, write its multiplier \(A\) in base \(Y\) digits \(a_r\) and the input scalar \(i=C+\sum_{p<k_0}B^p x_p\) in base-\(B\) digits \(c_p\) plus variables \(x_p\). Retaining the convolution without carries gives coefficients on columns
\[
t_{\rm raw}=B^l e_1,\qquad l=g\,r+p,\qquad
\text{coefficient at }l:\ \sum_{r,p:\ gr+p=l}a_r(c_p+x_p),
\]
plus \(\varepsilon\) on \(B^0e_1\) for index \(A i+\varepsilon\) (\(\varepsilon=1\) squared endpoint, \(=2\) middle). Endpoint base-\(Y\) digits are \(O(Y)\), input/centre digits are at most \(D_*\); fixed centres after extraction have \(O(a)\) base-\(B\) digits since \(|C|\le(10aB+2)B^a\). Since \(A\le2M<2Y^d\) has \(O(d)\) base-\(Y\) digits and \(p\) has \(O(a)\) positions, \(l=O(a+gd)\) positions suffice. For rank 2, old e2 coordinate \(-A\) is written in base-\(Y\) digits on columns \(Y^s e_2\); for quotient indices \(w=Y^s v\), this is exactly one column \(Y^s e_2\) with coefficient \(-1\), which is why quotient bounds are \(H_C\le D_*\) rather than \(Y^d\). Rank 1 needs no e2 columns. "If needed" means rank-2 quotient/ordinary e2 digits; support-adaptive pruning removes columns with zero coefficient on the factors actually kept.

**Shifts.** Keep \(t_1=e_1\). For column \(j\ge2\), test shifts \(c_j=0,1,\ldots,2j-1\) and take the first whose point \(R_{t_j}+c_jP\) is not \(O\) and has an \(x\)-coordinate distinct from all previous column points. There are at most \(2j-1\) exclusions (\(O\) plus \(j-1\) previous points and negatives); each exclusion forbids at most one shift modulo \(r\). Since candidates are distinct when \(r>2j-1\) (eventually because \(r>8aB\), \(j=O(a)\)), a valid shift exists. In the odd block every nonidentity point has \(Z_j\ne0\). Replace the old coefficients \(w\) by
\[
u_1=w_1-\sum_{j\ge2}c_jw_j,\qquad u_j=w_j\ (j\ge2).
\]
The shifted columns are admissible with distinct ordinates; total exclusion budget is \(\sum_{j=2}^s(2j-1)=s^2-1\).

**Change of variables (`search.tex` (4.4)–(4.5)).**
\[
W_{Tv}=J_T(v)\widetilde W_v,\qquad
J_T(v)=\prod_l W_{t_l}^{A_l(v)}\prod_{i<j}W_{t_i+t_j}^{v_iv_j},\qquad
C_{b,Tv}=J_T(v)^{b^2-1}\widetilde C_{b,v},
\]
with \(A_l(v)=2v_l^2-v_l\sum_m v_m\). In the new net every column point is nonzero and distinct up to sign, so \(W_{t_l},W_{t_i+t_j}\in k^\times\). In the query sum (4.6),
\[
\sum_{\|x\|^2=J}\prod_{\mu=1}^{h_0}W_{v_\mu(x)}
 \prod_{\nu=1}^{h_1}C_{b_\nu,w_\nu(x)}\prod_\rho c_\rho^{Q_\rho(x)},
\]
the \(J_T(u(x))\) and \(J_T(w(x))^{b_\nu^2-1}\) exponents become the external quadratic \(c_\rho^{Q_\rho(x)}\) factors. The paper's index-norm recipe is
\[
H(v)=\|v_0\|_1+\lceil\sqrt J\rceil\sum_j\|v_J'\|_1
\]
(coordinatewise triangle inequality, no sphere iteration), with \(H_W\le YD_*\), \(H_C\le D_*\).

### 1.2 Branches and normalization (`tate.tex` §5, `lifting/arithmetic/cost.tex`)

With one ordinary net \(\widetilde W\) of rank \(s\), Tate projection chooses \(s\) ordinates and two formal branches per ordinate. The branch count and weight are
\[
\#\{\varepsilon\in\{\pm1\}^s\}=2^s,\qquad
W_\varepsilon(S)=D(S)^{e_0}\prod_{i=1}^s
 \frac{y_i-Y_i^{-\varepsilon_i}(S)}{Y_i^{\varepsilon_i}(S)-Y_i^{-\varepsilon_i}(S)},
\]
\[
e_0=h_0H_W^2+(H_C+2)^2\sum_{\nu=1}^{h_1}b_\nu^2,\qquad
K\ge\max\{4Y^2,\,128s^2(e_0+1)\},
\]
\[
N=1+E_*+3Kr_0J_0,\quad N_f\le D_*Y^4,\quad
W_{\rm total}\le3J_0r\quad(\text{positivity pairs}),
\]
and final \(T\le D_*(Y^{10}+Y^6n^{d/2})\). Thus column planning affects: \(s\), \(2^s\), \(H_W,H_C\), \(e_0\), \(K\), \(N\), the \(s(s+1)/2\) normalization bases \(W_{t_l},W_{t_i+t_j}\) and \(s(s+1)/2\) Tate bases/directions, the quadratic exponent heights \(Q_\rho\) (our \(H_J\)), and positivity pair count \(r\) (\(\sim s(s+1)\) column-dependent slots). It does **not** affect the displayed \(Y\)-powers, the \(d/2\) interval exponent, or the leading \(\sqrt{12}\).

### 1.3 Exact no-discrete-log identities extracted and used

| Identity | Source / use in planning |
|---|---|
| \(W_e=1,\ W_{-v}=-W_v,\ W_{2e}=Z_1,\ W_0=0\) | net normalization; \(W_e\) factors are constants; negation pairing |
| \(C_{1,v}=1,\ C_{b,0}=b,\ C_{b,-v}=C_{b,v},\ C_{bc,v}=C_{b,cv}C_{c,v}\) | quotient chain expansion; evenness pairs \(\pm w\) |
| \(C_{cY^h,v}=C_{c,Y^hv}\prod_{j<h}C_{Y,Y^jv}\) | exact radix-chain overlap: \(C_{Y,Y^0v}\) repeated across terms \(j\) with \(h>j\) |
| \(W_{Mv+e}=W_e=1\) for odd annihilator \(M\) | removes endpoint \(h=0\) and \(h=t\) squared factors (multiplicity 2 each) |
| \(W_{Mv+2e}=W_{2e}=Z_1\) if \(A_j+A_{j+1}=M\) | removes such a middle variable factor into a nonzero constant \(Z_1\) |
| \(B^l e_1=B^{l-e}(B^e e_1)\), \(Y^s e_2=Y^{s-t}(Y^t e_2)\) | integer lattice reexpression when columns are dropped; no group relation/log used |
| point equality/negation \(R_{t_j}+cP\notin\{O,\pm R_{t_i}\}\) | admissibility test only, uses coordinates/point arithmetic; no log(Q) |

**No circularity.** The paper obtains its annihilator \(M\) from the known odd part of \(\#E(k)\) (Schoof) and retains the actual base order after order search; only \(M\mathbf P=O\) is used. In the toy, \(M=r\) is used as a convenient known annihilator; no identity requires knowing a logarithm of \(Q\). For rank 2 in these tiny fixtures \(Q\in\langle P\rangle\), so cross-axis point equalities would expose \(x\) if deliberately searched; the planner never uses such equalities to choose/merge columns—only integer-vector identities and the paper's admissibility scan.

---

## 2. Exact small-scale experiment

### 2.1 Fixtures and canonical supports

All arithmetic is exact in \(\mathbb F_p\); all shifts and exact net checks are verified. `a_paper` is the loose \(a+gd\) count from (4.1) for comparison. The extracted chain uses the TeX split \((c-1)+1\); for \(M=9,Y=5\) it gives steps \([3,1,5]\), endpoints \([0,3,4,9]\) (the Example 3.3 curve has an alternative illustrative chain \([0,1,4,9]\); counts are identical in structure).

| Fixture | Curve, \(P,Q\), order | Params \((B,g,Y,d;k_0,C,J)\) | Chain steps / endpoints; quotients \((\beta,s)\) per term | Canonical columns \(s_0\) (loose \(a+gd\)) | Raw/effective \(h_0\) per term |
|---|---|---|---|---|---|
| `F13_order_compact` | \(E/\mathbb F_{13}:y^2=x^3+x+1\), \(P=(4,2)\), \(r=9\), rank 1 | \((5,1,5,2;2,25,4)\) | \([3,1,5]\), \([0,3,4,9]\); \([(3,0)],[],[(5,0)]\) | `e1[0,1,2,3]` \(s_0=4\) (9) | \([5,5,5]\to[3,1,3]\) |
| `F101_order_paper_stress` | \(E/\mathbb F_{101}:y^2=x^3+59x+6\), \(P=(78,4)\), \(r=107\), rank 1 | \((17,1,17,6;2,30923,1)\) | \([5,85,17]\), \([0,5,90,107]\); \([(5,0)],[(5,1),(17,0)],[(17,0)]\) | `e1[0,1,2,3,4]` \(s_0=5\) (10) | \([5,5,5]\to[3,1,3]\) |
| `F13_search_compact` | Example 3.3, \(Q=2P=(8,1)\), \(r=9\), rank 2 | \((5,1,5,2;1,0,4)\) | same chain; same quotients | `e1[0,1]+e2[0,1]` \(s_0=4\) (9) | \([5,5,5]\to[3,1,3]\) |
| `F101_search_paper` | T101, \(P=(78,4)\), \(Q=53P=(16,20)\), \(r=107\), rank 2 | \((17,1,17,6;1,51,4)\) | same chain; same quotients | `e1[0,1,2]+e2[0,1]` \(s_0=5\) (10) | \([5,5,5]\to[3,1,3]\) |
| `F1009_order_paper` | \(E/\mathbb F_{1009}:y^2=x^3+x+1\), \(P=(0,1)\), \(r=517\), rank 1 | \((17,1,17,7;1,340,4)\) | \([7,221,289]\), \([0,7,228,517]\); \([(7,0)],[(13,1),(17,0)],[(17,0),(17,1)]\) | `e1[0,1,2,3,4]` \(s_0=5\) (11) | \([5,5,5]\to[3,1,3]\) |
| `F1009_search_paper` | E/F1009, \(Q=342P=(830,839)\), \(r=517\), rank 2 | \((17,1,17,7;1,340,4)\) | same chain; same quotients | `e1[0..4]+e2[0,1,2]` \(s_0=8\) (11) | \([5,5,5]\to[3,1,3]\) |

The actual supports are smaller than the loose \(a+gd\) bound because \(r\ll B^a\) and \(d\) has trailing zero base-\(Y\) places in these tiny curves; this is exactly the support-adaptive effect, not a large-order guarantee. Symbolic old-index forms have 8–9 distinct classes among 11–14 factor records (repeated endpoint factors across terms, and shared quotient \(C_{Y,Y^0v}\) in terms \(j=1,2\) for F101/F1009).

### 2.2 Bounded plan search, exact spectral results, and losing controls

Search space in the toy: every subset of canonical columns containing mandatory first `e1[0]` (and `e2[0]` for rank 2), canonical order (first `e1`, remaining e1 ascending, e2 ascending), greedy shift \(c_j\in\{0,\ldots,2j-1\}\); 4–64 plans per fixture. Each dropped canonical column is reexpressed by the integer identity above, all factor indices are reexpressed, old vector reconstruction is checked (0 failures), and shifts are searched on actual curve points. Metrics below use **effective factors** (after removing \(W_e=1\) constants), paper height recipe; raw baseline included where relevant.

| Fixture | Full baseline \(s\), branches, \(H_W,H_C\), \(e_0\), \(K\), \(N_{\rm nom}\), \(W_{\rm nom}\), log2 proxy | Best reduction (plan, \(s\), branches, \(H_W,H_C\), \(e_0\), \(K\), log2 proxy, \(\Delta\)) | Losing-merge control (plan, \(s\), branches, \(H_W,H_C\), \(e_0\), \(K\), \(\Delta\)) |
|---|---|---|---|
| F13 order | \(s=4,16; H_W=31,H_C=5; e_0=4108; K=8{,}415{,}232; N=25{,}245{,}697; W=60; 101.925\) (raw \(h_0=5\): \(e_0=6030,K=12{,}351{,}488,104.140\)) | `e1[0,1,2]`: \(s=3,8; H_W=35,H_C=5; e_0=4900; K=5{,}645{,}952; 97.885;\ \Delta=-4.040\) | `e1[0,3]`: \(s=2,4; H_W=229,H_C=37; e_0=195{,}348; K=100{,}018{,}688;\ \Delta=+10.548\) |
| F101 order stress | \(s=5,32; H_W=275,H_C=13; e_0=291{,}900; K=934{,}083{,}200; N=2{,}802{,}249{,}601; W=90; 130.688\) (raw 133.170) | none (full \(s=5\), \(\Delta=0\); all 15 reductions lose) | `e1[0]`: \(s=1,2; H_W=6{,}095{,}379,H_C=525{,}997; e_0=1.9142\times10^{14}; K=2.4502\times10^{16};\ \Delta=+90.672\) |
| F13 search | \(s=4,16; H_W=21,H_C=3; e_0=1948; K=3{,}991{,}552; N=11{,}974{,}657; W=60; 97.621\) (raw 99.775) | `e1[0]+e2[0]`: \(s=2,4; H_W=41,H_C=3; e_0=5668; K=2{,}902{,}528; 92.045;\ \Delta=-5.576\) | `e1[0]+e2[0,1]`: \(s=3,8; H_W=37,H_C=3; e_0=4732; K=5{,}452{,}416;\ \Delta=+0.063\) |
| F101 search | \(s=5,32; H_W=128,H_C=6; e_0=67{,}648; K=216{,}476{,}800; N=649{,}430{,}401; W=90; 122.250\) (raw 124.621) | none (full \(s=5\), \(\Delta=0\); all 7 reductions lose) | `e1[0]+e2[0,1]`: \(s=3,8; H_W=10{,}464,H_C=902; e_0=5.6466\times10^8; K=6.5049\times10^{11};\ \Delta=+42.890\) |
| F1009 order | \(s=5,32; H_W=164,H_C=6; e_0=117{,}680; K=376{,}579{,}200; N=1{,}129{,}737{,}601; W=90; 125.445\) (raw 127.618) | `e1[0,1,2,3]`: \(s=4,16; H_W=184,H_C=6; e_0=138{,}560; K=283{,}772{,}928; 122.228;\ \Delta=-3.218\) | `e1[0,4]`: \(s=2,4; H_W=87{,}752,H_C=5814; e_0=4.2653\times10^{10}; K=2.1838\times10^{13};\ \Delta=+57.972\) |
| F1009 search | \(s=8,256; H_W=191,H_C=7; e_0=156{,}261; K=1{,}280{,}098{,}304; N=3{,}840{,}294{,}913; W=216; 136.769\) (raw 138.980) | `e1[0,1,2,3]+e2[0,1]`: \(s=6,64; H_W=241,H_C=7; e_0=221{,}061; K=1{,}018{,}653{,}696; 132.673;\ \Delta=-4.096\) | `e1[0]+e2[0,1,2]`: \(s=4,16; H_W=254{,}817,H_C=5815; e_0=2.1435\times10^{11}; K=4.38995\times10^{14};\ \Delta=+67.702\) |

Rank-reducing winners/losers per fixture: F13 order 2/5 (all 8 subsets admissible), F101 order 0/15, F13 search 2/1, F101 search 0/7, F1009 order 1/14, F1009 search 3/60. The winning reductions all drop **top boundary columns** whose coefficients on effective factors are small or only constant/centre digits: e.g. F1009 search drops e1[4] and e2[2] (only small high-place terms; \(H_W\) rises 191\(\to\)241), whereas dropping a load-bearing low-place column (e.g. `e1[0]+e2[0,1,2]` or F101 search `e1[0,1,2]+e2[0]`, \(+6.69\) bits) explodes convolution coefficients by powers of \(B\). Note even some single-column drops can increase \(H_W\) by 10–40% yet win proxy bits because \(2^s\) and \(s^2\) both fall; this is a finite-size threshold, not asymptotic.

### 2.3 Normalization changes and exact identity checks

`H_J` below is \(\max_f \sum_l\|A_l(u^{(f)})\|_1+\sum_{i<j}\|u_i^{(f)}u_j^{(f)}\|_1\), the l1 coefficient norm of all quadratic exponent polynomials in \(J_T(u)\), for the chosen plan. Normalization bases count \(s(s+1)/2\) drops with \(s\), but \(H_J\) can grow:

| Fixture | Full baseline \(H_J\), bases | Best reduction \(H_J\), bases | Losing control \(H_J\), bases |
|---|---:|---:|---:|
| F13 order | 406, 10 | 566, 6 | 22495, 3 |
| F101 order stress | 58764, 15 | (none) | 37153645153641, 1 |
| F13 search | 247, 10 | 979, 3 | 653, 6 |
| F101 search | 8572, 15 | (none) | 105626125, 6 |
| F1009 order | 12534, 15 | 20238, 10 | 7570044031, 3 |
| F1009 search | 18938, 36 | 33800, 21 | 64558931843, 10 |

Exact finite-field checks use the confluent determinant \(W_v\) (rank 2, E/F13) and division-polynomial EDS \(W_v\) (rank 1, E/F13 and E/F101). For each tested plan define \(\widetilde W_u=W_{Tu}/J_T(u)\) and verify \(W_0=0\), \(W_{e_i}=1\), \(W_{e_i+e_j}=1\), \(W_{2e_i}=Z_i\), antisymmetry, and Ward relations on small random triples (deterministic seed). Results: rank-2 baseline/winner/loser s=4/2/3: **23/12/17 checks, 0 failures** (old \(W\) evaluations 46/14/31, normalization bases 10/3/6); rank-1 F13 baseline/winner/loser/min-s s=4/3/2/1: **22/16/11/7 checks, 0 failures** (max old index 258/57/256/2); F101 order stress baseline \(s=5\) 29 checks and loser \(s=1\) 7 checks, **0 failures** (max old index 172,278). Total **144/144 checks pass**; exact shifts are verified to keep old index vectors unchanged (reconstruction failures 0 in all plans).

### 2.4 Full cost accounting (point operations, search, normalization, \(K,N,W\))

Nominal quantities declared explicitly (not paper-exact hidden constants): \(e_0,h_0,H_W,H_C\) as in Sec. 1.2 with \(\lceil\sqrt J\rceil\) bound recipe; \(K=\max(4Y^2,128s^2(e_0+1))\); \(N_{\rm nom}=1+3K\) (proxy \(r_0=J_0=1,E_*=0\)); \(W_{\rm nom}=3s(s+1)\) (column-dependent positivity slots: \(s\) theta + \(s(s-1)/2\) pair bases plus same count of \(J_T\) normalizers, \(J_0\)-proxy 1; for comparison raw baseline \(W_{\rm nom}=60,90,60,90,90,216\)); outer proxy \(O=K^4+NK+N^3+K+N\); \(\text{cost proxy}=2^s O W_{\rm nom}\), log2 reported in tables. Negative \(\Delta\) means proxy smaller than full baseline; leading displayed \(Y\)-powers/constant are untouched.

Column-construction point cost and bounded search cost per fixture (actual counts over all evaluated plans; baseline full-plan counts in parentheses):

| Fixture | Plans ok/eval | Integer forms checked | Candidate point tests total (baseline) | Point additions total (baseline) | Prev-point comparisons total (baseline) | Best proxy saving factor |
|---|---:|---:|---:|---:|---:|---:|
| F13 order | 8/8 | 220 | 26 (7) | 14 (4) | 47 (18) | 16.45 |
| F101 order stress | 16/16 | 624 | 32 (4) | 0 (0) | 56 (10) | 1 (none) |
| F13 search | 4/4 | 132 | 12 (5) | 4 (2) | 23 (12) | 47.69 |
| F101 search | 8/8 | 364 | 20 (4) | 0 (0) | 38 (10) | 1 (none) |
| F1009 order | 16/16 | 672 | 32 (4) | 0 (0) | 56 (10) | 9.304 |
| F1009 search | 64/64 | 4480 | 256 (7) | 0 (0) | 688 (28) | 17.1 |

Per-construction deterministic exclusion budget is \(s(s+1)-2\) candidate tests and \(s^2-1\) exclusions. Exhaustive subset search in the toy (max 64 plans; 4,480 affine-form checks) is tiny compared with one query's \(K^4\)/outer work and saved proxy factor (up to ~48x at F13 search). For production, do **not** use an unbounded \(2^s\) search: test only (i) zero-coefficient columns on effective factors (free, always safe), (ii) single-column drops with coefficient-growth threshold, (iii) optionally pairs, all charged \(O(s^2)\) plans; the toy's exhaustive results already show only boundary columns can win. Raw baseline vs effective baseline also charges the exact \(W_e=1\) removal: raw→effective log2 proxy drops 104.140→101.925, 133.170→130.688, 99.775→97.621, 124.621→122.250, 127.618→125.445, 138.980→136.769 (2.15–2.48 bits), driven by \(h_0:5\to3\) and \(K\).

---

## 3. Collision/compression laws: random vs structured parameters

### 3.1 Exact laws

* **Deterministic negation pairing.** In an odd-order group \(x(R)=x(-R)\); nonzero points form \(x\)-classes \(\{t,-t\}\) of size 2, so a cyclic odd group of order \(r\) has \((r-1)/2\) admissible \(x\)-classes. A rank-1 column scalar \(t\) is inadmissible iff \(t\equiv0\) or \(\pm t\) was used. Shifting by \(cP\) walks an arithmetic progression of classes; column \(j\) has at most \(2j-1\) forbidden \(c\bmod r\), so greedy succeeds when \(r>2j-1\).
* **Repeated multiple/radix-chain classes.** Required factor indices across chain terms share endpoint factors and quotient factors: for our \(t=3\) chains, symbolic old-vector forms give 8–9 classes among 11–14 factor records; quotient \(C_{Y,Y^0v}\) appears in terms \(j=1,2\) for F101/F1009; within one term no two endpoint indices coincide symbolically because \(A_h\) are distinct and the middle \(A_j+A_{j+1}\) lies strictly between consecutive endpoints. Actual small-\(r\) digit samples show 3.2–3.7 distinct \(x\)-classes per digit vector on E/F13 vs 6.7–7.7 on E/F101/F1009, with zero-point occurrences when an index is a multiple of \(r\).
* **Structured modulus vs random.** Collisions/negations among distinct unshifted columns require modular relations such as \(r\mid B^m\pm1\) (or rank-2 cross relations involving \(\log Q\)). For \(B=17,d=4,k_0=4,C=0,M=r\):
  * structured \(r=41761=17^4+1)/2\), \(17^4\equiv-1\pmod r\): 7 columns, **3 negation pairs**, greedy greedy succeeds but shifts 3 columns (`[0,0,0,0,3,1,1]`);
  * 24 random primes \(r\in(20000,83000)\): 7–8 columns, **0 equal/negation pairs**, 0 columns shifted, 0 failures;
  * structured \(B=5,r=313\), \(5^4\equiv-1\pmod{313}\): 7 columns, 3 negation pairs, 3 columns shifted.
  Actual Example 3.3 E/F13 \(r=9,B=5\): \(5^3\equiv-1\pmod9\), giving the unshifted negation pair columns \(l=0,3\) in `F13_order_compact`; in `F13_search_compact` \(Q=2P\) makes e2 column \(s=1\) collide with e1[0] (exact equal point), baseline shift \(c=2\) repairs it. Such dense collisions are a tiny-order artifact.
* **Actual random small curves.** 12 deterministic random curves over \(\mathbb F_{101}\) and \(\mathbb F_{1009}\) with random affine points, odd parts of point order \(r\), radix \(5,k_0=2,C=0\): 53 total columns, **0 equal pairs, 3 negation pairs** (orders \(15,65,3\)), 2 columns shifted; 11/12 admissible, the only failure at \(r=3\le2s-1\), outside the paper's \(r>8aB\) guarantee.
* **Rank-2 random target log.** On fixed canonical columns in a cyclic group \(\mathbb Z/r\mathbb Z\), 100 random target logs per fixture:
  * F13 search \(r=9,s=4\): average 1.34 shifted columns, average shift sum 2.77, max 5, 0 failures (fixture \(x=2\): shifts `[0,0,0,2]`);
  * F101 search \(r=107,s=5\): average 0.25 shifted columns, shift sum 0.39, max 5, 0 failures (fixture \(x=53\): all zero);
  * F1009 search \(r=517,s=8\): average 0.09 shifted columns, shift sum 0.11, max 5, 0 failures (fixture \(x=342\): all zero).
* **Compression law.** Only integer lattice reexpression can reduce \(s\) without changing \(W_{old_v}\) (mod-\(r\) point coincidences do not make \(W_v\) invariant: \(W_{v+r}\ne W_v\) in general). Dropping \(B^l e_1\) into \(B^e e_1\) (\(e<l\)) or \(Y^s e_2\) into \(Y^t e_2\) (\(t<s\)) is exact but multiplies coefficients by \(B^{l-e}\) or \(Y^{s-t}\); generic dense supports therefore have no height-free rank reduction. Free prunings are only identically zero columns (e.g. trailing base-\(Y\) digits of \(M\) or absent centre digits) and constant \(W_e=1\) factors. All rank reductions observed on generic large-order parameters either fail to lower \(K\) or raise it; only the structured/boundary small fixtures above win, and even there \(H_J\) rises.

---

## 4. Stopping rule and non-claims

* **Stopping rule check.** Random large-order parameters show effectively no useful column collisions/compression (0 collisions in 24 random primes and in all non-small random curves), and every load-bearing rank reduction increases \(H_W/H_C\) enough to raise \(K\) and the proxy (up to +10 to +91 bits in the controls). This matches the stopping condition: stop generic joint rank-reduction search. Keep as optional hidden-factor engineering only: (a) exact removal of \(W_e=1\) endpoint factors (and \(W_{2e}=Z_1\) if \(A_j+A_{j+1}=M\)); (b) zero/boundary-column pruning when coefficients are tiny/identically zero on effective factors; (c) exact shift admissibility is already guaranteed for \(r>2s-1\), so no search beyond greedy is needed on large-order inputs.
* **Leading constant unchanged.** No change to \(\sqrt{12}\), \(Y^{10},Y^6,Y^2,Y^4,Y^8\), \(d/2\), or the \(D_*(Y^{10}+Y^6n^{d/2})\) envelope; all effects are inside \(D_*=2^{O(\sqrt n)}\) (branches \(2^s\), \(K,N,W\), normalization) or polynomial factors. No \(O(n^{1/3})\) or ECDLP improvement is claimed; small toys are for exact identity/cost verification only.
* **Caveats.** \(H_W,H_C\) use the paper's triangle-inequality sphere bound, not exact sphere maxima; \(N_{\rm nom},W_{\rm nom}\) are declared proxies (paper's hidden \(r_0,J_0,E_*\) not fixed by the query expressions); \(H_J\) tracks quadratic exponent coefficient heights, not the full CRT/denominator bit ledger; the rank-2 fixtures have \(Q\in\langle P\rangle\) and tiny order so collision/negation classes there are not generic; the toy does not evaluate Sections 5–10 analytically, only exact net identities \(W_v,J_T\) and the paper's bound formulas.
