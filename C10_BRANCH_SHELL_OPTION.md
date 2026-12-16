# C10 Ideas 8/9 — Branch negation pairing and local Lemma 6.1 shell weights

**Date:** 16 Dec 2026  
**Track:** Ordinary prime-field ECDLP, Zhang `ec-dlog-sqrt12` §§3, 4.3, 6.1, 6.3, 7, 8.  
**Deliverables:** this note, `c10_branch_shell_toy.py`, `c10_branch_shell_output.txt` (deterministic exact run: **162/162 assertions passed, 0 failed, 2.55 s**; well under the 2-minute target).  
**Evidence labels:** **PROOF** = local algebra over commutative rings / the paper's setup; **TOY** = exact finite computation on small fields/matrices/series. No `O(n^(1/3))`, practical-ECDLP, or new leading-constant claim is made.

---

## 0. Bottom line

### 0.1 Idea 8 — simultaneous elliptic negation

1. **The Tex sign identities are exact (PROOF).** With
   \[
     A_j(v)=2v_j^2-v_j\sum_i v_i,\quad B_{ij}(v)=v_iv_j,\quad
     D_v=\sum_j A_j(v)+\sum_{i<j}B_{ij}(v),
   \]
   one has the useful simplification
   \[
     D_v=\sum_j v_j^2-\sum_{i<j}v_iv_j=Q_v-e_2(v),
   \qquad
     D_v\bmod 2=\sum_j \bar v_j+\sum_{i<j}\bar v_i\bar v_j \pmod 2,
   \]
   depending **only on the parity vector** \(\bar v=v\bmod 2\). Under \(R_i\mapsto -R_i\) for all \(i\),
   \[
     W_v(-R)=(-1)^{1-D_v}W_v(R),\qquad
     X_v(-R)=X_v(R),\qquad C_{b,v}(-R)=C_{b,v}(R)\quad(b\ {\rm odd}).
   \]
   The ratio formula gives \(W_{bv}/W_v\) sign
   \((-1)^{(1-b^2)D_v}=+1\) for odd \(b\), consistent with the manifestly even \(C_{b,v}\) formula.

2. **Parity reduction through the actual telescoping product (PROOF).**
   In Proposition 3.2, the single unsquared factor has index
   \(u_j=(A_{j+1}+A_j)v+2e\). Since \(A_{j+1}-A_j=b_j\) is odd,
   \(A_{j+1}+A_j\) is odd and \(u_j\equiv v\pmod 2\), so \(D_{u_j}\equiv D_v\pmod2\).
   Every squared \(W^2\) factor contributes an even sign, and every odd-step
   \(C_{b_j,v}\) is even. Hence every summand of \(\Omega(v)\) transforms by
   \[
     (-1)^{1-D_v}.
   \]
   * **Rank-two search \(v=(i,-1)\):** \(D_{(i,-1)}=i^2+1+i\equiv1\pmod2\) for every \(i\).
     Therefore the sign is **constant \(+1\)** for every digit vector, sphere and radius.
   * **Rank-one order \(v=i\):** \(D_i=i^2\equiv i\pmod2\), sign \(=(-1)^{1-i}\).
     Because the paper's radices \(B,Y\) are odd,
     \(\operatorname{val}(x)=\sum_jB^jx_j\equiv\sum_jx_j\pmod2\), and on the sphere
     \(\sum_jx_j^2=J\) we have \(\sum_jx_j\equiv J\pmod2\). Thus
     \(i=C+\operatorname{val}(x)\equiv C+J\pmod2\), so the sign is
     \[
       (-1)^{1-C-J},
     \]
     **determined by center/radius parity and constant on each query sphere**. It is not a
     digit-dependent quadratic character requiring a second twisted sum.

3. **Column representation including change-of-basis (PROOF).**
   For \(W^{(2)}_{Tv}=J(v)\widetilde W^{(s)}_v\),
   \[
     \sigma_J(v)=\sum_k A_k^{(s)}(v)\bigl(1-D^{(2)}_{t_k}\bigr)
       +\sum_{i<j}v_iv_j\bigl(1-D^{(2)}_{t_i+t_j}\bigr)
       \equiv D^{(2)}_{Tv}+D^{(s)}_v\pmod2.
   \]
   Thus the \(J\)-factor sign and the new-net sign cancel:
   \[
     (-1)^{\sigma_J(v)}(-1)^{1-D^{(s)}_v}=(-1)^{1-D^{(2)}_{Tv}}.
   \]
   Quotient factors get \(J(v)^{b^2-1}\) with \(b^2-1\) even, hence sign \(+1\); \(\widetilde C\)
   is even. Total product sign is therefore again \(\sum_\mu(1-D^{(2)}_{Tw_\mu})\bmod2\),
   reducing to the original-index sign. For the query vector \(v=(i,-1)\) this is \(+1\)
   independent of the chosen column-coordinate representative.

4. **Branch pairing (PROOF + TOY).** The map \(\epsilon\mapsto-\epsilon\) is an involution without
   fixed points on \(\{ \pm1\}^s\), giving \(2^{s-1}\) pairs. On branch \(-\epsilon\) all points are the
   elliptic negatives of those on branch \(\epsilon\):
   \(x_i(S)\) is the same and \(Y_i^{-\epsilon_i}(S)=-Y_i^{\epsilon_i}(S)-L_S(x_i(S))\).
   Consequently for actual query spheres
   \[
      H_{-\epsilon}(S)=(-1)^{1-D^{(2)}_{Tv_{\rm orig}}}\,H_\epsilon(S)
      \quad\text{in }k[[S]]/(S^{K+1}),
   \]
   with sign \(+1\) for rank-two search and \((-1)^{1-C-J}\) (known per sphere) for rank-one order.
   One can combine the two branch interpolation weights
   \((W_\epsilon+(-1)^{1-D}W_{-\epsilon})\) times one evaluated \(H_\epsilon\).
   **No second parity-twisted sum is needed for the actual query types.**
   Pairing is genuine, but saves only a factor \(2\) in branch-dependent work — **one bit**.
   \(K,N,N_f,Y^4,Y^{10},Y^6n^{d/2}\), leading constant \(\sqrt{12}\), and practical secp256k1
   impossibility are unchanged.

### 0.2 Idea 9 — characteristic-local shell weights

1. **All 30 requested cells have \(e=0\) and even an integral solution (TOY).**
   For \(B=5,17\), \(h=1,2,3\), at the paper cutoffs
   \(H_h=\lfloor h(4B)^2/12\rfloor=\lfloor4hB^2/3\rfloor\), the exact column Hermite
   basis of the shell matrix gives integer coordinates \(x=H^{-1}\mathbf1\) in all six cases.
   Hence
   \[
     \mathbf1\in A\mathbb Z^N\subset A\mathbb Z_{(p)}^N
     \quad\text{for every prime }p,
   \]
   in particular for \(p=2,3,5,7,11\): minimal precision \(e_p=0\) in **30/30** cells,
   no obstruction \(v_p((U\mathbf1)_i)<v_p(s_i)\).

2. **Mandatory characteristic-three control (TOY).** For Example 6.2
   (\(A=2,B=5,h=2,H=66\)), the published weights \(c=(1,-15,1/3)\) indeed have
   denominator \(3\), cleared weights \((3,-45,1)\), and per-level \(e=1\) (two levels:
   \(D_{\rm w}=9=3^2\), \(M_0=3^{e+1}=27\)). But the full \(H=66\) system has the integral
   alternative \(c_0=c_2=1\), \(c_{\rm other}=0\) (support \(2/67\), denominator \(1\)).
   Even on the published three-shell set \(\{0,2,66\}\), all 24 nonzero labels have the same
   row \((0,1,48)\), so \(c_2=1-48t,\ c_{66}=t\) is integral for \(t=1\); the \(1/3\) is an
   artifact of a particular theta-derived normalization, not intrinsic to \(Ac=\mathbf1\).
   Example 7.1's early-node-division failure remains true for any vector with genuine
   \(p\)-denominator, but disappears for these alternative integral shell weights.

3. **C9-3 cross-check and cutoff effect.** Our HNF reproduces the C9-3 minimal cutoffs and
   support sizes: \((H_{\min},{\rm support})=(1,2),(2,2),(3,4),(5,4),(10,5),(31,31)\).
   At \(H_{\min}=31\), \(B=17,h=3\), the rational weights have maximum denominator \(48=2^4\cdot3\)
   (6 bits), so they are not \(2\)- or \(3\)-integral. At the paper cutoff \(H=1156\) the extra
   shells remove this: an exact integer solution exists (HNF-tracked witness: support
   \(45/1157\), coefficients up to 2690 bits). Smaller p-integral solutions for \(p=3,5,7,11\)
   are obtained on selected unit minors with supports \(33,31,31,31\) and denominators \(94\)
   and \(48\); \(p=2\) has rank drop \(34\to30\) but augmented rank \(30\) and the HNF
   integer witness proves solvability.

4. **Large-\(p\) automatic triviality (PROOF + quantified TOY).** If \(p\) does not divide
   the gcd \(\Delta\) of maximal \(r\times r\) minors (equivalently \(p\nmid\det\) of the
   HNF pivot block), a unit minor gives a solution on at most \(r\) columns with \(e_p=0\).
   In particular \(p>\max|{\rm nonzero\ minor}|\) suffices; size of entries alone does not
   logically suffice unless \(p>|\Delta|\). On the tested grid \(\Delta\in\{1,1,1,1,1,32\}\),
   so every \(p>32\) is automatically trivial, and in fact every prime is trivial because
   integer solutions exist. For real secp256k1 parameters \(B=65537,H_1\approx5.73\times10^9\)
   the Lemma-6.1 determinant bit bound is already \(\sim1.97\times10^{11}\) bits at level 1
   (C10/C9 reports), far larger than \(256\) bits; hence the size criterion alone does not
   certify \(e=0\) at scale, and the small-grid integer solutions cannot be extrapolated.

5. **Cost/stopping verdict.** On the tested grid construction is cheap (orbit HNF total
   \(<3\) s; full \(B^h\) labels are reduced exactly to at most 35 orbit rows), solutions are
   sparse and \(p\)-integral, and the identity \(e=0\) would reduce \(M_0=p^{e+1}\) to \(p\)
   (one base-\(p\) digit, no \(p^e\) late division). This confirms Idea 9's hypothesis
   strongly as a finite/structural warning against reading denominators off a chosen theta
   weight vector. However at realistic \(B=65537,H\sim5.7\times10^9\) the explicit shell
   matrix/HNF construction is enormous and exceeds carrying the original lift; without a
   uniform structural small-support identity for large \(B,h\), stop the dense/local-Hermite
   preprocessing as a practical or leading-constant lever. All changes here live inside
   \(D_*=2^{O(\sqrt n)}\) factors.

---

## 1. Part A — proofs and formulas

### 1.1 Source identities and \(D_v\)

From `zhang_tex/nets.tex` eqs. (3.1)–(3.7) and `tate.tex` (7.5):
\[
W_v=\frac{\sigma(\sum_jv_jz_j)}
 {\prod_j\sigma(z_j)^{A_j(v)}\prod_{i<j}\sigma(z_i+z_j)^{B_{ij}(v)}} ,
\qquad D_v=\sum_jA_j(v)+\sum_{i<j}B_{ij}(v).
\]
Writing \(Q_v=\sum_jv_j^2\), \(S_v=\sum_jv_j\), \(e_2(v)=\sum_{i<j}v_iv_j\):
\[
\sum_jA_j=2Q_v-S_v^2=Q_v-2e_2(v)
\quad\Longrightarrow\quad D_v=Q_v-e_2(v).
\tag{A.1}
\]
Because \(x^2\equiv x\pmod2\), \(D_v\bmod2=\sum_j\bar v_j+\sum_{i<j}\bar v_i\bar v_j\pmod2\),
so it depends only on \(\bar v\in\mathbb F_2^s\).

Under \(z_j\mapsto-z_j\) (all \(R_j\mapsto-R_j\)), \(\sigma(-z)=-\sigma(z)\):
numerator contributes \(-1\), denominator contributes \((-1)^{D_v}\), hence
\[
W_v(-R)=(-1)^{1-D_v}W_v(R).
\tag{A.2}
\]
For \(X_v=x_1W_v^2-W_{v+e}W_{v-e}\): \(W_v^2\) is even; and
\(D_{v+e}+D_{v-e}=2D_v+2D_e=2D_v+2\) is even (since \(D_e=1\)), because \(D\) is a
quadratic form. Thus \(X_v(-R)=X_v(R)\). The regularized quotient
\(C_{b,v}=\sum_{j=0}^{l_b}c_jX_v^j(W_v^2)^{l_b-j}\) is therefore even for odd \(b\):
\[
C_{b,v}(-R)=C_{b,v}(R).
\tag{A.3}
\]
Also \(W_{bv}/W_v\) has sign
\((-1)^{1-D_{bv}}/(-1)^{1-D_v}=(-1)^{D_{bv}+D_v}=(-1)^{(b^2-1)D_v}=+1\)
for odd \(b\), matching (A.3) with exact exponent \((1-b^2)D_v\) even.

### 1.2 Telescoping product and parity of \(D\)

For the Proposition 3.2 term
\[
T_j(v)=C_{b_j,v}\,W_{(A_{j+1}+A_j)v+2e}\prod_{h\ne j,j+1}W_{A_hv+e}^2,
\]
(A.2)–(A.3) give:
* \(C_{b_j,v}\): sign \(+1\) (\(b_j\) odd);
* each squared factor: sign squared \(=1\);
* the single unsquared factor: index \(u_j=(A_{j+1}+A_j)v+2e\);
since \(b_j=A_{j+1}-A_j\) is odd, \(A_{j+1}+A_j\equiv1\pmod2\), so
\(u_j\equiv v\pmod2\), and \(D_{u_j}\equiv D_v\pmod2\).

Thus \(T_j(-R)=(-1)^{1-D_v}T_j(R)\) uniformly in \(j\), and
\[
\Omega(-R)=\bigl((-1)^{1-D_v}\bigr)\Omega(R).
\tag{A.4}
\]
For a general product (4.6), the same calculation gives the sign exponent
\(\sum_\mu(1-D_{v_\mu(x)})\bmod2\), which for the telescoping representation reduces
to \(1-D_v\) mod 2. The two actual query types are:

* **Rank-two search** \(v(x)=(i(x),-1)\), \(i(x)=C+\operatorname{val}(x)\):
  \[
    D_{(i,-1)}=i^2+1+i\equiv i+1+i\equiv1\pmod2
    \ \Longrightarrow\ (-1)^{1-D_v}=+1
  \]
  for every \(i,x\), and sphere.
* **Rank-one order** \(v(i)=i\): \(D_i=i^2\equiv i\pmod2\), so sign
  \(=(-1)^{1-i}\). With odd base \(B\),
  \(\operatorname{val}(x)=\sum_jB^jx_j\equiv\sum_jx_j\equiv\sum_jx_j^2=J\pmod2\)
  on the sphere \(\|x\|^2=J\); hence \(i\equiv C+J\pmod2\) and the sign is the known
  constant \((-1)^{1-C-J}\) on each sphere. It is radius/center-parity determined,
  not a digit-dependent extra character.

### 1.3 Column representation and change-of-basis factors

Let \(T\) have columns \(t_k\) and define
\[
J(v)=\prod_k W^{(2)}_{t_k}{}^{A_k^{(s)}(v)}
      \prod_{i<j}W^{(2)}_{t_i+t_j}{}^{v_iv_j},\qquad
W^{(2)}_{Tv}=J(v)\widetilde W^{(s)}_v,\qquad
C^{(2)}_{b,Tv}=J(v)^{b^2-1}\widetilde C^{(s)}_{b,v}.
\tag{A.5}
\]
Under all-point negation, the sign of \(J(v)\) is
\[
(-1)^{\sigma_J(v)},\quad
\sigma_J(v)=\sum_kA_k^{(s)}(v)(1-D^{(2)}_{t_k})
 +\sum_{i<j}v_iv_j(1-D^{(2)}_{t_i+t_j})\pmod2.
\tag{A.6}
\]
Because both sides of (A.5) transform by their respective sigma parity,
\[
\sigma_J(v)\equiv D^{(2)}_{Tv}+D^{(s)}_v\pmod2,
\tag{A.7}
\]
so \(\operatorname{sign}(J)\operatorname{sign}(\widetilde W_v)
=(-1)^{1-D^{(2)}_{Tv}}\). For quotient factors \(J(v)^{b^2-1}\) has even exponent and
\(\widetilde C\) is even, giving sign \(+1\). Consequently the total product sign in
column coordinates is \(\sum_\mu(1-D^{(2)}_{Tw_\mu})\bmod2\), identical to the original
index sign; individual \(D^{(s)}_{w_\mu}\) may vary between digit representations but
the \(J\)-sign compensates exactly. The toy test with \(t_1=(1,0),t_2=(0,2),
t_3=(1,1)\) exhibits this: for \(i=4\), the two representatives
\(w=(3,-1,1)\) and \(w'=(5,0,-1)\) of the same \(Tw=(4,-1)\) have
\(D^{(3)}_w=0,1\) respectively (sign_new \(-1,+1\) and sigma_J \(1,0\)), while
`sign_J * sign_new = +1 = sign_old` in both cases.

### 1.4 Branch pairing, weights, and paired Tate data

The formal branches at \(S=0\) satisfy
\(Y_i^{-\epsilon_i}(S)=-Y_i^{\epsilon_i}(S)-L_S(x_i(S))\) because both sides solve
the same Weierstrass equation with the same \(x_i(S)\) and opposite nodal ordinates;
this is checked to \(S^5\) over \(\mathbb F_{13}\) in the toy. Hence branch \(-\epsilon\)
is the simultaneous elliptic negation of branch \(+\epsilon\). For a fixed query sphere
and group term,
\[
H_{-\epsilon}(S)=(-1)^{1-D^{(2)}_{v_{\rm orig}}}H_\epsilon(S)
\]
(\(+1\) for rank-two search; \((-1)^{1-C-J}\) for rank-one order on the sphere), so one
evaluation \(H_\epsilon\) determines \(H_{-\epsilon}\) without another Gaussian/sphere sum.
Since
\[
G(S)=\sum_\epsilon W_\epsilon(S)H_\epsilon(S)\bmod S^{K+1},
\]
pairing gives
\[
G(S)=\sum_{\{\epsilon,-\epsilon\}}
 \Bigl(W_\epsilon(S)+(-1)^{1-D^{(2)}_{v_{\rm orig}}}W_{-\epsilon}(S)\Bigr)
 H_\epsilon(S).
\tag{A.8}
\]
The branch weights remain branch-dependent units; computing \(W_{-\epsilon}\) from
\(W_\epsilon\) needs only the negation formula above and shared series products/inverses
per column. There are \(2^{s-1}\) pairs, no fixed points.

### 1.5 Exact toy verification for Part A (TOY)

All tests are exact in \(\mathbb F_{13},\mathbb F_{101}\), rational integer formulas, or
truncated formal series over \(\mathbb F_{13}\) (`c10_branch_shell_toy.py`):

* **\(D_v\) identity/parity-only dependence:** 178 vector/shift checks pass on
  \(D_v=\sum_jA_j+\sum_{i<j}B_{ij}=Q_v-e_2\), and adding even shifts
  \(v\mapsto v+2(\cdot)\) never changes \(D_v\bmod2\).
* **\(W_v(-R)\) sign identity:** **336/336** across six suites — E13 rank1 \(n\in[-10,10]\setminus\{0\}\) (20/20), rank2 \(P,2P\) box \([-2,2]^2\setminus0\) (24/24), rank3 \(P,2P,3P\) box \([-2,2]^3\setminus0\) (124/124), and the same three suites on T101 points \(G,2G,3G\) (20/20, 24/24, 124/124). E13 rank1 EDS vs confluent determinant also matches for \(n=\pm1,\dots,\pm10\), with \(W_{-n}=-W_n\).
* **Controls:** relation vectors \(v=(2,-1)\) on E13 rank2 and \(v=(1,1,-1)\) on T101 rank3 vanish with both signs; collision/negation \(x_1=x_2\) is rejected by the open-chart guard (`None`) while regularized distinct-\(x\) \(W_{(1,1)}=1\); tangent \(W_{2e}=Z\) flips sign on both curves (`D_(2)=4`, sign \(-1\)).
* **\(C_{b,v}\) evenness:** **16/16** for \(b=3,5\) across rank 1,2,3 on E13/T101, including relation vectors; both \(C\) and \(X_v\) agree on \(R\) and \(-R\).
* **Telescoping parity:** E13 rank1 chain \(A=[0,1,4,9], b=[1,3,5]\) for \(i=0,\dots,9\): term sign ratio \((-1)^{1-i}\) **30/30**, parity reduction \(1-D_u\equiv1-D_i\) **30/30**. Sphere control over odd \(B=3,5\), \(k_0\le3,J\le6\) (214 tuples) confirms \(\operatorname{val}(x)\equiv J\pmod2\), hence fixed \(i\equiv C+J\pmod2\). E13 rank2 search chain \(A=[0,1,4],b=[1,3]\), \(v=(i,-1)\), \(i=0..3\): term\((-R)=\)term\((R)\) **8/8**, with \(D_{(i,-1)}\equiv1\).
* **Column representation:** on T columns \(t_1=(1,0),t_2=(0,2),t_3=(1,1)\) and new rank3 points \(P,4P,3P\) (distinct \(x\)), change identity \(W_{\rm old}(Tw)=J(w)W_{\rm new}(w)\) **26/26** on \([-1,1]^3\setminus0\), and sign decomposition \(\sigma_J\equiv D^{(2)}_{Tw}+D^{(3)}_w\) **26/26**. Query representatives of \(v=(i,-1)\) show \(D^{(2)}=1\) always and \(D^{(3)}\) varying at \(i=4\) with \(J\) compensating; quotient identity \(C_{\rm old}(3,Tw)=J(w)^8 C_{\rm new}(3,w)\) **6/6**.
* **Formal branches at the nodal family \(E_S\):** over \(\mathbb F_{13}\) to \(S^5\), branches satisfy
  \(y^-=-L_S(x)-y^+\) exactly (rank1 \(u=2,x_{\rm in}=4\) and rank2 \(u=2,3\) at \(P,2P\));
  \(W_2(-R)=-W_2(R)\), \(W_3(-R)=W_3(R)\), \(W_1=1\) on both signs. For the rank2
  representative product \(W_{(3,-1)}W_{(2,-1)}^2C_{3,(1,-1)}\), all three factor
  parities are \(D\equiv1\), and
  \(H_{(+,+)}=H_{(-,-)}\) exactly while mixed branches \((+,-),(-,+)\) differ; product
  nonzero. Both signs \((+,+)\) and \((-,-)\) therefore pass.

---

## 2. Part A — cost accounting, stopping rule, and limits

Let \(s=O(a+gd)=O(\sqrt n)\) be the column rank/branch count. Pairing replaces \(2^s\)
branches by \(2^{s-1}\) pairs (**one bit** in branch-dependent work).

| Quantity | Effect of pairing |
|---|---|
| Branch count | \(2^s\to2^{s-1}\) pairs, no fixed points |
| Per-pair work | One \(H_\epsilon\) evaluation instead of two; combine \(W_\epsilon+(-1)^{1-D}W_{-\epsilon}\) |
| Branch weights | Both \(W_\epsilon,W_{-\epsilon}\) still formed (cheap \(O(sK)\)-type unit-series products/inverses per pair); reused across groups |
| Paired Tate/branch data | \(-\epsilon\) obtained from \(Y^-=-L_S(x)-Y^+\) and \(U\mapsto U^{-1}\); no independent branch solve or second sum |
| \(K\), cleared degree | Unchanged; same query sum degree bounds and shell denominators |
| \(N=1+E_*+3Kr_0J_0\) or C9-1 \(N'\) | Unchanged per evaluation; number of branch interpolations/nodes halved |
| Frequency calls \(N_f\le D_*Y^4\) | Unchanged per node; total branch-dependent calls halved |
| \(Y\) powers, leading constant | \(Y^{10},Y^6n^{d/2},Y^4\) and \(\sqrt{12}\) unchanged |
| \(W\)/CRT/ring work | Branch-loop factor2 saving only; hidden inside \(D_*\) |

**Stopping rule check.** Stop if the parity requires two equally expensive numerical
evaluations or if the companion branch must be reconstructed independently. For the
actual query types neither occurs: sign is \(+1\) (rank-two search) or known
\((-1)^{1-C-J}\) per sphere (rank-one order), and companion branch data come from
algebraic negation. However the maximum straightforward saving is one bit; stop it as a
leading-constant or practical-ECDLP lever. If a future variant has a genuinely
digit-dependent nonconstant parity character on a fixed sphere, then one branch
evaluation would not give the twisted companion without a second sum, and the saving
would vanish (stop rule triggered).

---

## 3. Part B — shell matrix, localized Hermite criterion, and proof structure

### 3.1 Matrix definition and orbit reduction

For even \(A\ge2\), \(B=A^2+1\), \(N_0=4B\), and \(h\ge1\),
\[
a_j(z)=\#\{(v,w)\in\mathbb Z^{2h}:v+Aw\equiv z\bmod B,\ \|v\|^2+\|w\|^2=j\},
\]
\[
H_h=\left\lfloor\frac{hN_0^2}{12}\right\rfloor=\left\lfloor\frac{4hB^2}{3}\right\rfloor,
\qquad A_{z,j}=a_j(z),\quad 0\le j\le H_h.
\]
The paper system is \(Ac=\mathbf1\) for all \(B^h\) labels
\(z\in(\mathbb Z/B)^h\). Since the one-coordinate polynomials
\(P_r(X)=\sum_j a_j^{(1)}(r)X^j\) satisfy \(P_{Ar}=P_r\) (rotation
\((v,w)\mapsto(-w,v)\) preserves norm and multiplies \(v+Aw\) by \(A\)), and
\[
P_z(X)=\prod_{i=1}^hP_{z_i}(X)\pmod{X^{H_h+1}}
\]
is commutative, rows depend only on the multiset of coordinate rotation-orbits.
For \(B=5\) (\(m=2\) orbit types) distinct rows are \(2,3,4\); for \(B=17\) (\(m=5\)
orbit types) they are \(5,15,35\), versus full-label counts
\(5,25,125\) and \(17,289,4913\). The toy verifies rotation invariance and that the
orbit-multiset label partition sums to \(B^h\), so replacing the repeated full-label
matrix by the distinct orbit rows is exact over every ring. The largest matrix is
only \(35\times1157\); no dense \(B^h\)-row elimination is needed.

### 3.2 Localized Hermite basis and minimal precision

Let \(L=\operatorname{col}_{\mathbb Z}(A)\subset\mathbb Z^R\). The script computes
an exact integer column Hermite/row-echelon basis \(H\in\mathbb Z^{R\times r}\)
(\(r=\operatorname{rank}_{\mathbb Q}A\)) using unimodular integer column operations
only (Euclidean insertion at pivots). Thus \(H\) is a \(\mathbb Z\)-basis of \(L\);
the nonzero columns are independent and triangular on their pivot rows. Solve the
unique rational coordinates \(x\in\mathbb Q^r\) from \(Hx=\mathbf1\) on the pivot
block and verify all \(R\) rows. Then
\[
\mathbf1\in L\otimes_{\mathbb Z}\mathbb Z_{(p)}
\iff x\in\mathbb Z_{(p)}^r,
\qquad
e_p^{\min}=\max_i\max\bigl(0,-v_p(x_i)\bigr).
\tag{B.1}
\]
This is equivalent to the Smith obstruction: if
\(UAV=\operatorname{diag}(s_1,\dots,s_r,0,\dots)\), then solvability over
\(\mathbb Z_{(p)}\) is exactly \(v_p((U\mathbf1)_i)\ge v_p(s_i)\) for \(i\le r\)
with exact zero for dependent rows; (B.1) tests the same membership directly in a
\(\mathbb Z\)-basis of \(L\). The tracked HNF also records each basis column as an
integer combination of the original \(N\) columns; from integer \(x_i\) the script forms
an explicit original-column solution \(c=\sum_ix_i(\text{coefficient vector of }H_i)\)
and verifies \(Ac=\mathbf1\) row by row. For primes with
\(\operatorname{rank}_{\mathbb F_p}A=r\), a separate selected-column solve finds a
small-support p-integral rational solution on \(r\) unit-minor columns.

### 3.3 Mandatory characteristic-three control

* **Example 6.2 enumeration:** totals by norm shell \(R=0,2,66\) are
  \(1,24,1152\); zero label has \((a_0,a_2,a_{66})=(1,0,0)\); all 24 nonzero labels
  have \((0,1,48)\). Thus \(c=(1,-15,1/3)\) gives cleared weights \((3,-45,1)\)
  with cleared sum \(3\) on all 25 labels. One level has denominator \(3\)
  (\(e=1\) for that vector); two levels give \(D_{\rm w}=3\cdot3=9=3^2\),
  \(M_0=3^{e+1}=27\), matching `CODEX9_INTERPOLATION_OPTION.md` and
  `lifting.tex` Example 7.1.
* **Example 7.1 late-division check:** in \(\mathbb Z/9\mathbb Z\), \(K=2\),
  \(P(t)=3+t^3\) has low coefficients \((3,0,0)\) divisible by \(3\), while the
  node value \(P(1)=4\not\equiv0\pmod3\). Dividing node values early is invalid.
* **But the shell system itself is integral here:** full \(H=66\) has
  \(c_0=c_2=1\), \(c_{\text{other}}=0\) with denominator \(1\), support \(2/67\);
  even on the three-shell support \(\{0,2,66\}\), all nonzero labels share row
  \((0,1,48)\), so \(c_2=1-48t,\ c_{66}=t\) is integral for any integer \(t\).
  Thus the characteristic-three \(1/3\) is a property of one chosen theta weight
  vector, not of the linear system \(Ac=\mathbf1\).

---

## 4. Part B — exact results for the requested grid

### 4.1 Paper cutoffs, six systems, 30 local cells

For all six systems, HNF coordinates \(x_i\) have denominators \(\{1\}\); hence
integer shell solutions exist, \(e_p=0\) for all \(p\), and
\(\mathbf1\in A\mathbb Z_{(p)}^N\) in **30/30** cells. Sizes and witnesses:

| \(B\) | \(h\) | \(H_h\) | distinct rows \(R\) | \(N=H+1\) | rank \(r\) | \(\Delta\) (pivot det) | HNF explicit integer witness (support / max coeff bits) | ranks \(p=2,3,5,7,11\) | selected-column p-integral solution(s) |
|---:|---:|---:|---:|---:|---:|---:|---|---|---|
| 5 | 1 | 33 | 2 | 34 | 2 | 1 | 2/34, 1 bit | all 2 | support 2/34, denom 1 |
| 5 | 2 | 66 | 3 | 67 | 3 | 1 | 2/67, 1 bit | all 3 | support 2/67, denom 1 |
| 5 | 3 | 100 | 4 | 101 | 4 | 1 | 7/101, 7 bits | all 4 | support 4/101, denom 1, numbits 2 |
| 17 | 1 | 385 | 5 | 386 | 5 | 1 | 2/386, 1 bit | all 5 | support 4/386, denom 1 |
| 17 | 2 | 770 | 15 | 771 | 15 | 1 | 7/771, 6 bits | all 15 | support 5/771, denom 1 |
| 17 | 3 | 1156 | 35 | 1157 | 34 | 32 | 45/1157, 2690 bits | \(p=2:30\), others 34 | \(p=3\): support 33, max den 94 (7 bits), numbits 14; \(p=5,7,11\): support 31, max den 48 (6 bits), numbits 10; \(p=2\): rank drop, HNF integer witness used |

For every \((B,h,p)\), the augmented rank equals the rank of \(A\) (so the system is
consistent mod \(p\)); for 29/30 cells, the rank mod \(p\) equals \(r\) and selected
columns give an explicit p-integral solution with small support/denominators. In the
remaining cell \(B=17,h=3,p=2\), \(\operatorname{rank}_{\mathbb F_2}A=30<34=r\)
and augmented rank is also 30; this is **not** an obstruction because the exact HNF
coordinates are integers, so an integral solution exists (explicit witness support
45/1157, coefficient bits 2690, verified on all 35 orbit rows). The HNF pivot
determinant \(\Delta=32=2^5\) is the only nontrivial pivot determinant among the six
cases; \(p=2\) divides it, which explains the mod-2 rank drop while integer coordinates
still lie in \(L\).

### 4.2 C9-3 minimal-cutoff cross-check

Solving the exact system on columns \(0,\dots,H_{\min}\) gives the same minimal cutoffs
and support sizes as `CODEX9_INTERVAL_PRUNING_OPTION.md`:

| \(A\) | \(B\) | \(h\) | \(H_{\min}\) | columns / rank | weight support | max denominator | max numerator bits |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 5 | 1 | 1 | 2 / 2 | 2/2 | 1 | 1 |
| 2 | 5 | 2 | 2 | 3 / 3 | 2/3 | 1 | 1 |
| 2 | 5 | 3 | 3 | 4 / 4 | 4/4 | 1 | 2 |
| 4 | 17 | 1 | 5 | 6 / 5 | 4/6 | 1 | 1 |
| 4 | 17 | 2 | 10 | 11 / 11 | 5/11 | 1 | 1 |
| 4 | 17 | 3 | 31 | 32 / 32 | 31/32 | 48 (\(2^4\cdot3\), 6 bits) | 10 |

For \(B=17,h=3\), the minimal-cutoff rational weights have denominator \(48\), so they
are not \(2\)- or \(3\)-integral at \(H_{\min}=31\). Padding with zero weights does not
make them p-integral, but the larger paper cutoff \(H=1156\) adds columns whose
lattice admits integer coordinates; this shows the cutoff choice can also remove
denominators (not only the chosen vector).

### 4.3 Large primes: exact criterion and quantification

* If \(r=\operatorname{rank}_{\mathbb Q}A\) and some \(r\times r\) minor has determinant
  \(d\ne0\) with \(p\nmid d\), selecting those columns gives a square invertible system
  over \(\mathbb Z_{(p)}\) and \(e_p=0\) with support at most \(r\). In particular, if
  \(p>\max|d|\) over nonzero maximal minors (or \(p>|\Delta|\) for the HNF pivot
  determinant), the denominator lift is automatically trivial.
* On the tested grid, \(\Delta\in\{1,32\}\), all matrix entries are at most \(89{,}760\),
  and the stronger statement \(x_i\in\mathbb Z\) holds, so **all** primes, not only
  large ones, have \(e_p=0\). Even if one only uses the size bound, \(p>32\) (and
  entries bound \(89{,}760\)) certifies triviality in all six systems.
* For actual ordinary 256-bit parameters, \(p\approx2^{256}\) is much larger than
  shell coefficients but the Lemma 6.1 determinant bounds at \(B=65537,h=1\) are
  \(\sim1.97\times10^{11}\) bits (C10-4/C9-3), so \(p>|\Delta|\) is not guaranteed by
  the general size bound. Existence of a unit minor (equivalently \(p\nmid\Delta\)
  up to saturation) or a direct integer/local construction is still sufficient; random
  heuristic divisibility of a large integer minor by a 256-bit prime is negligible, but
  that is not a deterministic proof at scale. No uniform \(e=0\) theorem for large
  \(B,h\) follows from these toys.

---

## 5. Part B — cost accounting, stopping rule, and verdict

Let a level have cleared weights with common denominator
\(D_{\rm w}=p^eD'\), \(p\nmid D'\), and ring modulus \(M_0=p^{e+1}\). Writing
\(d_{\rm p}=e+1\) for the number of base-\(p\) digits:

| Item | Original lift (chosen rational weights) | Local p-integral weights if \(e=0\) |
|---|---|---|
| Modulus / digits | \(M_0=p^{e+1}\), \(e+1\) base-\(p\) digits; \(p^e\) late division after interpolation | \(M_0=p\), one base-\(p\) digit; no \(p^e\) division (only multiply by unit \(D'^{-1}\bmod p\) if needed) |
| Ring widths / memory | Width proportional to \(M_0\) / \(e+1\) digits; saving factor \(p^e\) in value, \(e+1\to1\) in digit count | Minimal |
| \(\log_2U_Z\), CRT primes, register length | \(U_Z=(2C+1)^sM_0^h(mM_0)^W\); \(\log_2U_Z\) drops by \(O((h+W)e\log_2p)\); total CRT length shrinks accordingly | Lower-order hidden gain inside \(D_*\) |
| Preprocessing | Choose theta weights directly (no shell HNF) | Must build matrix/compressed product-span and localized basis; cost \(\operatorname{poly}(B,h,H)\) bit ops |
| Toy grid cost | Example 6.2 two levels \(D_{\rm w}=9,e=2,M_0=27\) for published weights | Orbit HNF total \(<3\) s; integer weights support \(2\!-\!45\), often denominator \(1\); for Example 6.2 two levels \(D_{\rm w}=1,e=0,M_0=3\) |
| Real secp scale | Carrying one extra base-\(p\) digit of width \(e\) | \(B=65537,H_1\approx5.73\times10^9\) columns; even product-span needs \(H\)-sized tables and huge rational bit lengths (\(\sim10^{11}\) bits at h1); dense/HNF construction is prohibitive |

**Why orbit/compressed construction matters.** Full labels \(B^h\) (up to \(4913\) here;
astronomical at \(B=65537\)) must never be materialized densely. The exact orbit
reduction collapses rows to \(\binom{m+h-1}{h}\) (35 at \(B=17,h=3\)); product-span
representation from Lemma 6.1/C9-3 uses at most retained product-span vectors and costs
\(O(hB(H+2))\) truncated polynomial products, avoiding dense label elimination but still
requiring \(H\)-sized tables. At our toy sizes the exact HNF tracked basis is fast and
explicit coefficients remain sparse for small cases; at \(B=17,h=3\) the HNF integer
witness has large 2690-bit coefficients (though selected unit-minor solutions for
\(p\ge3\) are much smaller), showing that sparsity/size is not uniform even at modest
parameters.

**Stopping-rule verdict (Idea 9).**
* *Intrinsic valuation:* **not triggered on the requested grid** — every \((B,h,p)\)
  cell has \(e_p=0\), even an integral solution; the characteristic-three control
  confirms the warning that a published rational vector's denominator can be an
  artifact. A secondary exact certificate is the HNF coordinate denominator/\(e_p\)
  computation (B.1), which yields minimal required precision for any instance.
* *Construction versus carrying lift:* **triggered for practical large-parameter
  use** — at \(B=5,17\), \(h\le3\), construction is cheap and beats the original
  Example 6.2 two-level modulus (3 digits \(M_0=27\) vs 1 digit \(M_0=3\)); at real
  secp256k1 parameters \(B=65537,H\sim5.7\times10^9\), explicitly constructing a
  localized shell basis/preprocessing is far more expensive than carrying one more
  \(p\)-adic digit, unless a uniform structural low-cost construction is proved. Also
  all savings are inside \(D_*=2^{O(\sqrt n)}\); the leading \(\sqrt{12}\) constant,
  \(Y\)-powers, frequency count, and practical ECDLP impossibility are unchanged.

---

## 6. Reproducibility

```text
python c10_branch_shell_toy.py > c10_branch_shell_output.txt
```

Self-contained standard Python + numpy integer convolutions; fixed curves, points and
matrices; no randomness. Saved run: **162/162 assertions passed, 0 failed, 2.55 s**
(`c10_branch_shell_output.txt`). The script output records all per-case ranks,
determinants, HNF timings, support/denominator metrics, sign tables, formal branch
checks, Example 6.2/7.1 control, and the final runtime. No existing workspace file was
modified.
