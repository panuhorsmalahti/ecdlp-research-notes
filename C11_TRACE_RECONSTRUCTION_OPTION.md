# C11_TRACE_RECONSTRUCTION_OPTION.md

**Assignment:** C11-21 (`CODEX_NEXT_IDEAS_11.md`, lines 1490-1542) — test whether Hexagon's single-coordinate scalar reconstruction can be applied to Zhang's EC extension-ring output.

**Date:** 16 December 2026.

**Deliverables (only these three files were created; no existing file was modified):**
- `C11_TRACE_RECONSTRUCTION_OPTION.md` (this note)
- `c11_trace_reconstruction_toy.py` (deterministic standard-library-only exact script)
- `c11_trace_reconstruction_output.txt` (saved run: **236/236 assertions passed, 0 failed, 0.814 s**)

**Evidence labels.** **PROOF**: algebra over the rings stated in the papers. **TOY**: exact finite computation in this workspace, useful for falsification/confirmation only, not verification of Zhang's full Sections 7-10. No asymptotic settling beyond the explicit accounting in Section 6 is claimed; **no \(O(n^{1/3})\), practical-ECDLP, or leading-clock claim is made.**

---

## 0. Verdict summary

1. **Hexagon theorem/hypothesis extracted (PROOF from `reconstruction.tex`).** Hexagon reconstructs an unknown scalar \(s\in\mathbb Z/q\mathbb Z\) from single scalar values \(Z(t_r)\bmod r\), one root per auxiliary prime \(r\), by multiplying the remainder \(z=Z\bmod F_\nu\) by a product \(A=\prod_W U_W\) of short lattice annihilators, taking one coefficient \(c=[Y^j](Az\bmod F_\nu)\), and CRT-reconstructing the single integer \(c\). The essential hypothesis is **\(z\bmod q\) is scalar in the coefficient ring** (all nonconstant power-basis coordinates vanish modulo the input modulus \(q\)); then \(c\equiv a'_j s\pmod q\) and \(c\equiv a'_j Z(t_r)\pmod r\). Without scalarity, one coordinate \(c\) is only one \(R_0\)-linear functional/trace coordinate of the remainder, not the remainder or the final answer.

2. **Zhang EC pipeline extracted (PROOF from `lifting.tex`, `arithmetic.tex`, `tate.tex`, `cost.tex`; C11-08/C11-04).** Zhang's ring is \(R=(\mathbb Z/M_0\mathbb Z)[X]/(\widetilde f)\) with \(M_0=p^{e+1}\), free rank \(m\) over \(R_0=\mathbb Z/M_0\mathbb Z\), residue field \(k=R/pR\simeq\mathbb F_{p^m}\). At each node \(\lambda\), Section 8 reconstructs an **arbitrary** ring element \(\widehat H(\lambda)\in R\) by forming an ordinary integer polynomial \(Z_\lambda(X)\) of degree up to \(D_Z=(m-1)W\), evaluating it at \(D_Z+1\) auxiliary field points **per prime**, and CRT-reconstructing all coefficients until the prime product exceeds \(2U_Z\). After all \(N\) nodes are reconstructed independently, Zhang interpolates in \(R[t]\), extracts low coefficients \(c_0,\ldots,c_K\), divides by \(p^e\) and reduces mod \(p\), sums groups, substitutes \(t(S)\), multiplies by the branch factor \(W_\epsilon(S)\), sums branches, and evaluates at \(S=1\).

3. **Final scalar functional (PROOF).** By C11-08 transposition, for one group/branch
   \[
   Y=\delta_{p^e}\!\left(\sum_{j=0}^{N-1}\omega_j\widehat H(\lambda_j)\right)\in k,
   \qquad \omega_j\in R,
   \]
   where \(\delta_{p^e}:p^eR\to k\) is coordinatewise division by \(p^e\) modulo \(p\). Using the dual trace basis \(\gamma_0,\ldots,\gamma_{m-1}\in R\) (with \(\operatorname{Tr}_{R/R_0}(\gamma_iX^j)=\delta_{ij}\bmod M_0\)), each of the \(m\) \(\mathbb F_p\)-coordinates of \(Y\) is
   \[
   Y_c=\frac{\operatorname{Tr}_{R/R_0}\!\bigl(\widetilde\gamma_c\sum_{j=0}^{N-1}\omega_j\widehat H(\lambda_j)\bigr)}{p^e}\bmod p,\qquad c=0,\ldots,m-1.
   \]
   Thus a single output coordinate is a trace of the **global sum over all \(N\) independently reconstructed node values**; the whole output \(Y\in k\) needs \(m\) independent trace coordinates. It is **not** known pre-reconstruction as a scalar modulo \(M_0\), and cannot be written as one \(\operatorname{Tr}_{R/R_0}(\gamma Z)\) at one node before reconstruction (except the degenerate \(N=1\), one-\(\mathbb F_p\)-component case, where the single remainder is still non-scalar modulo \(M_0\)). The toy verifies that all individual transposed terms \(\omega_jH_j\) fail early division by 3 while only the global sum lies in \(3R\) (3/3 nodes for \(m=2,3,4\)).

4. **Toy verdict (TOY, \(m=1,2,3,4\)).** On genuine separated node sums over \(R=\mathrm{GR}(9,m)\):
   - **Scalar positive controls pass**: when the remainder modulo 9 is scalar (synthetic \(Z_{\mathrm{scalar}}=2+9Z_\lambda\), and one genuine scalar node at \(m=2,\lambda=1+X\) with \(H=(2,0)\)), Hexagon's one-coordinate multiplier reconstruction recovers the scalar exactly;
   - **arbitrary non-scalar node values fail one-coordinate recovery** (as does every generic primary node): one coordinate gives only one trace functional \(\operatorname{Tr}(\gamma_i A\widehat H)\bmod 9\), a scalar in \(R_0\), not the \(m\)-coordinate element \(\widehat H\);
   - **generalized all-\(m\)-coordinate recovery works** (reconstruct all \(m\) coordinates of \(L=Az\bmod F_\nu\) from the *same* single evaluation per prime, then invert the unit \(A\bmod(M_0,\widetilde f)\)), but costs \(m\) CRT registers, inversion, LLL blocks/metadata, and an inflated prime product \(P\ge 2^{2m(H+3)}\);
   - **no scalar-call saving at toy scale**: for the \(N=3\) pipeline, Zhang full interpolation uses **18, 26, 26** scalar evaluations (\(m=2,3,4\)) versus generalized one-eval-per-prime Hex **21, 48, 81**; scalar positive controls use **10 vs 9, 16 vs 15, 27 vs 15**; the genuine scalar node at \(m=2\) uses 7 evals. The inflation is because the toy degree \(D_Z\in\{2,4\}\) is tiny while the prime-product requirement rises by roughly \(2m(H+3)\) bits.
   - **\(m=1\)**: no extension coordinate, no shifts/lattices, \(D_Z=(m-1)W=0\); full and Hex both use **1 point/prime** (2 vs 3 primes under the different stopping rules: full \(P>2|Z|\), Hex remark \(H+3\) retained bits); absence of extension-coordinate saving confirmed.

5. **Bottom line for C11-21.** The C11-21 hypothesis — that the desired final EC scalar is available pre-reconstruction as a fixed scalar coordinate / trace output and can be recovered with Hexagon's short-multiplier single-coordinate method — **fails**. The exact algebra shows why: Zhang node outputs are general extension-ring elements, the final answer lives in the degree-\(m\) residue field, and it is produced only after combining all \(N\) independently reconstructed nodes and postprocessing. The only valid generalization found is an exact but costlier per-node vector reconstruction (all \(m\) coordinates of \(L\) plus inversion of \(A\)); it is a conditional rearrangement of Section 8 interpolation, not a reduction of node calls, final functional complexity, or the leading clock. For \(m=1\) the stopping rule is met immediately (one coordinate equals the full scalar interpolation).

---

## 1. Hexagon single-coordinate reconstruction: exact hypothesis and mechanism

Source: `hexagon_2612_01628v2/src/reconstruction.tex` (`\section{One scalar evaluation per auxiliary prime}`, Proposition `prop:blocks`, Lemma `lem:mult`, equations `eq:annihilate`-`eq:small`, `eq:center`, `eq:answer`, `eq:scalar`, `rem:prime`).

**Setting.** \(p\) prime characteristic, \(m\) residue degree, \(q=p^m\) (Hexagon uses \(q\) both for the field size and coefficient modulus), \(F(Y)\in\mathbb Z[Y]\) monic degree \(m\) lifting an irreducible \(f\) mod \(p\), \(R=(\mathbb Z/q\mathbb Z)[Y]/(F)\) with residue field \(\mathbb F_q\). An ordinary integer polynomial \(Z(Y)\) (implicit, large coefficients) has remainder \(z=Z\bmod F_\nu\), \(F_\nu=F-\nu q\), with height bound \(\|z\|_1<2^H\).

**Hypothesis (H-scalar).** Modulo the input modulus \(q\), the remainder is scalar in the coefficient ring:
\[
z\bmod q \in (\mathbb Z/q\mathbb Z)\cdot 1_R\subset R,
\qquad\text{i.e. all coefficients of }Y^1,\ldots,Y^{m-1}\text{ vanish mod }q.
\]
Write the unknown scalar as \(s\in\mathbb Z/q\mathbb Z\). (In Hexagon \(s=-\mathcal H(U)\), a count in \([0,q)\); its value is unknown before reconstruction, but its *form* as a scalar is known.)

**Short multiplier / local lattice.** For a block of auxiliary primes \(r\) with product \(W\), CRT the chosen roots \(t_r\) to \(T_W\bmod W\), form
\[
C_W(Y)=\frac{F_\nu(Y)-F_\nu(T_W)}{Y-T_W}\pmod W
\quad(\text{monic degree }m-1),
\]
and reduce the rank-\(m\) lattice with basis
\[
W,\;WY,\;\ldots,\;WY^{m-2},\;C_W(Y)
\]
(LLL parameter \(3/4\)). The first reduced vector \(U_W\) satisfies
\[
(Y-t_r)U_W\equiv0\pmod{(F_\nu,r)}\quad(r\mid W),
\qquad
A_\nu^{2m-2}\|U_W\|_1\le W^{1-1/(2m)}.
\]
With blocks of credit \(\ge h_0=2mD_0\), \(D_0=m+\lceil\log_2 m\rceil+(2m-2)\lceil\log_2 A_\nu\rceil\), and retained total credit \(\ge G_0=2m(H+3)\), set \(A=\prod_W U_W\bmod F_\nu\), \(L=Az\bmod F_\nu\). Then
\[
\|L\|_1<2^H P^{1-1/(2m)}\le P/8,
\qquad P=\prod_{r\mid P}r\ge2^{G_0}.
\]
Choose \(j\) with \(a'_j=[Y^j]A\) coprime to \(p\) and put \(c=[Y^j]L\). The two key identities are
\[
c\equiv -a'_j\mathcal H(U)\;(=a'_j s)\pmod q,
\qquad
c\equiv a'_j Z(t_r)\pmod r\quad(r\mid P).
\]
The second identity holds **for any remainder** \(z\) (because modulo \(r\), \(A\equiv\lambda C_W\) and \(C_Wz\equiv z(t_r)C_W\bmod(F_\nu,r)\)). The **first identity uses (H-scalar)**: modulo \(q\), \(Az\) is scalar times \(A\), so its \(j\)-coordinate is \(a'_js\). Since \(|c|<P/2\), the residues at one root per prime determine the single integer \(c\), and \(s=c(a'_j)^{-1}\bmod q\) is output. Each scalar value \(Z(t_r)\bmod r\) is called once.

**Remark `rem:prime`.** For \(m=1\), \(A=1\), \(c=Z\), no shifts or lattices; use odd primes and \(H+3\) bits of retained credit.

**What fails without (H-scalar).** For arbitrary \(z\bmod q\), \(c=[Y^j](Az\bmod F_\nu)\) is only one \(R_0\)-linear functional of \(z\), namely (using the dual trace basis \(\gamma_i\) with \(\operatorname{Tr}(\gamma_iY^j)=\delta_{ij}\))
\[
c\equiv \operatorname{Tr}_{R/R_0}\!\bigl(\gamma_j A z\bigr)\pmod q.
\]
One such scalar coordinate cannot determine \(z\in R\) when \(m>1\). Recovering all of \(z\) requires either \(m\) coordinates of the single product \(L=Az\) (possible from the same root evaluations, then invert the unit \(A\bmod q\)) or \(m\) independent multipliers \(A\) (with separate lattice/metadata work). No property of the final output supplies (H-scalar) unless the remainder is actually scalar modulo \(q\).

---

## 2. Zhang EC extension-ring pipeline and the final functional

Sources: `lifting.tex` §7 (`eq:cleared`, `eq:positives`, `eq:nodes`, §7.3); `arithmetic.tex` §8.1 (`eq:integer`, degree/height bounds \(D_Z,U_Z\)); `tate.tex` (`eq:K`, `eq:branch`); `cost.tex` Lemmas `lem:arrays`, `lem:nodeinput`, `lem:nodework`; plus C11-04 (`C11_SECTION8_ORACLE.md`) and C11-08 (`C11_FINAL_FUNCTIONAL_OPTION.md`, RESEARCH_LOG Sec.360/364).

**Ring.** \(D_{\rm w}=p^eD'\), \(p\nmid D'\), \(M_0=p^{e+1}\), \(R=(\mathbb Z/M_0\mathbb Z)[X]/(\widetilde f)\), \(\widetilde f\) monic lift of irreducible \(f\) of degree \(m\) over \(\mathbb F_p\). \(R\) is free of rank \(m\) over \(R_0=\mathbb Z/M_0\mathbb Z\); reduction mod \(p\) gives \(k=R/pR\simeq\mathbb F_{p^m}\); elements of \(R\) are units iff nonzero mod \(p\), with inverse \(b\sum_{j=0}^e(1-ab)^j\) after inversion mod \(p\).

**Local §8 node reconstruction.** At a node \(\lambda\in R\), express the bases (unit powers at \(\lambda\), possibly \(\lambda^{-1}\)) by polynomials in \(X\) of degree \(<m\) with integer coefficients in \([0,M_0)\). Expanding the separated sum gives an ordinary integer polynomial \(Z_\lambda(X)\) with
\[
\deg Z_\lambda\le D_Z=(m-1)W,\qquad
\|Z_\lambda\|_1\le U_Z=(2C+1)^sM_0^h(mM_0)^W.
\]
Zhang reconstructs **all coefficients of \(Z_\lambda\)** (not a scalar projection): choose odd auxiliary primes \(\ell>D_Z+\sum_j\deg V_j+2\) not killing any base \(V_j\); at each prime evaluate \(Z_\lambda\) at \(D_Z+1\) field points avoiding base roots and interpolate modulo \(\ell\); take primes until the product exceeds \(2U_Z\); signed CRT recovers all integer coefficients exactly; then reduce coefficients modulo \(M_0\) and modulo \(\widetilde f\) to get \(\widehat H(\lambda)\in R\). There is one call to the local evaluator at each of \(N\le Y^2\mathrm{SM}\) nodes; the returned record is the full \(R\)-element before \(p^e\)-division.

**Interpolation / reduction / final scalar.** Interpolate \(\widehat H(t)\in R[t]\) degree \(<N\) from the \(N\) node values; keep coefficients \(c_r=[t^r]\widehat H\in R\), \(r=0,\ldots,K\). By `eq:cleared`, each power-basis coordinate of each \(c_r\) is divisible by \(p^e\) modulo \(M_0\); divide coordinatewise by \(p^e\), reduce mod \(p\), multiply by \((D'\bmod p)^{-1}\) to get \(h_r\in k\). Sum groups, substitute \(t(S)\), multiply by branch factor \(W_\epsilon(S)\bmod S^{K+1}\), sum branches, evaluate at \(S=1\), divide by \(D(1)^{e_0}\). The result is \(Y\in k=\mathbb F_{p^m}\).

**Trace coordinates and pre-reconstruction availability.** Let \(\gamma_0,\ldots,\gamma_{m-1}\) be the dual trace basis of \(R/R_0\) (nondegenerate because the trace pairing modulo \(p\) is the separable field trace pairing; toy computes it exactly, Section 3.1). Then:
- For any \(z\in R\), its coordinates are \(z_i=\operatorname{Tr}_{R/R_0}(\gamma_i z)\bmod M_0\). A node value \(\widehat H(\lambda)\in R\) is an arbitrary \(m\)-tuple over \(R_0\); it is not scalar modulo \(M_0\).
- The final scalar is \(Y\in k\), an \(m\)-tuple over \(\mathbb F_p\), not a scalar in \(R_0\) or even in \(\mathbb F_p\) when \(m>1\). The identity
  \[
  Y=\sum_{c=0}^{m-1}\operatorname{Tr}_{k/\mathbb F_p}(\gamma_cY)\,X^c
  \]
  shows that **\(m\) independent trace coordinates** are needed to specify/output \(Y\) (unless \(m=1\)).
- By transposition (C11-08), \(Y=\delta_{p^e}(\sum_{j<N}\omega_j\widehat H(\lambda_j))\) with \(\omega_j\in R\) depending on branch/group/node set. Each \(\mathbb F_p\)-coordinate is
  \[
  Y_c=\frac{\operatorname{Tr}_{R/R_0}(\widetilde\gamma_c\sum_{j<N}\omega_j\widehat H(\lambda_j))}{p^e}\bmod p.
  \]
  This is a functional of the **sum of all \(N\) reconstructed node values**, not of one implicit polynomial before reconstruction. The weights \(\omega_j\) themselves require the node set, Lagrange basis, \(p^e\)-division, \(t(S)\), \(W_\epsilon(S)\), and branch data. Full lifted precision mod \(M_0\) is required; reducing node values or weights mod \(p\) before accumulation loses the quotient (C11-08 negative controls).

**When could a fixed scalar coordinate be written before reconstruction?**
- Globally for the final output: never as one \(R_0\)-scalar unless \(m=1\); for \(m>1\) at best one obtains one of the \(m\) trace coordinates \(Y_c\), and only after the global sum over all \(N\) nodes.
- At a single node for a fixed trace functional \(\varphi(z)=\operatorname{Tr}_{R/R_0}(\gamma z)\): \(\varphi(Z_\lambda\bmod(M_0,\widetilde f))\) is an \(R_0\)-scalar functional of the remainder. But \(\varphi\) must be *prescribed* (from \(\gamma_c\) and weights \(\omega_j\)), whereas the local lattice of Hexagon realizes arbitrary-looking functionals \(\operatorname{Tr}(\gamma_j A\cdot)\) governed by the LLL-selected multiplier \(A\), not a prescribed one modulo \(M_0\). More fundamentally, the remainder modulo \(M_0\) is general, not scalar, so Hexagon's (H-scalar) hypothesis fails. The toy includes both the genuine non-scalar node values and explicit arbitrary non-scalar targets as negative controls.

---

## 3. Exact toy: rings, dual trace elements, genuine separated node values

Script: `c11_trace_reconstruction_toy.py`; transcript: `c11_trace_reconstruction_output.txt`; **236 passed, 0 failed, 0.814 s** (deterministic, standard library only).

### 3.1 Rings and dual trace bases

Set \(p=3\), \(e=1\), \(M_0=9\), \(R_0=\mathbb Z/9\mathbb Z\), \(R=(\mathbb Z/9\mathbb Z)[X]/(\widetilde f_m)\), \(k=R/3R=\mathbb F_{3^m}\):

| \(m\) | \(\widetilde f_m(X)\) | \(\|R\|\) | \(k\) | dual trace \(\gamma_i\) (coeffs of \(1,X,\ldots,X^{m-1}\)) | \(\operatorname{Tr}(X^{i+j})\bmod9\) matrix |
|---:|---|---:|---|---|---|
| 1 | \(X\) (base ring only) | 9 | \(\mathbb F_3\) | \((1)\) | \([[1]]\) |
| 2 | \(X^2+1\) | 81 | \(\mathbb F_9\) | \((5,0),\ (0,4)\) | \([[2,0],[0,7]]\) |
| 3 | \(X^3+2X^2+1\) (C11-04 polynomial) | 729 | \(\mathbb F_{27}\) | \((5,1,6),\ (1,5,4),\ (6,4,2)\) | \([[3,7,4],[7,4,7],[4,7,6]]\) |
| 4 | \(X^4+X^3+X^2+1\) | 6561 | \(\mathbb F_{81}\) | \((0,4,3,4),\ (4,3,4,0),\ (3,4,8,0),\ (4,0,0,1)\) | \([[4,8,8,2],[8,8,2,4],[8,2,4,4],[2,4,4,2]]\) |

All four are verified exactly: each \(f_m\) is irreducible over \(\mathbb F_3\), and \(\operatorname{Tr}_{R/R_0}(\gamma_iX^j)=\delta_{ij}\bmod9\) for all \(i,j\); the trace matrix is invertible mod 3 (nondegenerate field trace pairing).

### 3.2 Separated node fixture (faithful Zhang intermediates)

For \(m=2,3,4\): \(a=1+X\) (unit), \(U(t)=1+at\), and the separated sum is
\[
\widehat H(t)=\sum_{(w,P,E)\in\mathrm{TERMS}} w\,(1+at)^Pt^E,
\qquad
\mathrm{TERMS}=\{(1,1,0),(1,2,0),(1,0,0),(1,0,1),(2,0,1)\},
\]
so
\[
\widehat H(t)=3+3(a+1)t+a^2t^2\in R[t].
\]
All individual weights are units \(1,2\); the low coefficients \(c_0=3\), \(c_1=3(a+1)\) are divisible by \(3\) (cleared identity, \(D_{\rm w}=3\)); the high coefficient \(c_2=a^2\) is a unit (not divisible by 3), faithfully realizing the Zhang phenomenon that `eq:cleared` constrains only degrees \(\le K=1\) while node values may fail early \(p^e\)-division. Nodes are \(\lambda=1,X,1+X\); for each node the script builds the ordinary integer polynomial
\[
Z_\lambda(X)=\sum_{(w,P,E)} w\,\bigl(U(\lambda)_{\rm rep}(X)\bigr)^P\bigl(\lambda_{\rm rep}(X)\bigr)^E\in\mathbb Z[X]
\]
from the coordinate representatives in \([0,9)\), verifies its reduction mod \((9,\widetilde f_m)\) equals both the separated sum and \(\widehat H(\lambda)\), and records \(Z_\lambda\). Node values are non-scalar at all three nodes for \(m=3,4\), and at 2/3 nodes for \(m=2\) (the node \(\lambda=1+X\) at \(m=2\) happens to give the scalar \(H=(2,0)\bmod9\), used as a genuine scalar positive control below).

For \(m=1\), the simpler \(N=2,K=1\) fixture \(\widehat H(t)=3+3t\) at nodes \(1,2\) gives low \((3,3)\), divided mod 3 to \((1,1)\), final \(y=2\in\mathbb F_3\); scalar reconstruction comparison uses \(Z=5\), degree \(D_Z=(m-1)W=0\).

### 3.3 Genuine Zhang pipeline checks (\(m=2,3,4\))

- Ring interpolation over \(R\) from the 3 node values recovers \(\widehat H(t)\) exactly; low coefficients are coordinatewise divisible by 3; after division and postprocessing \(y=h_0+h_1\in k\) equals \((0,1)\), \((0,1,0)\), \((0,1,0,0)\) in the power basis for \(m=2,3,4\).
- Transposed weights \(\omega_j=[t^0]\ell_j+[t^1]\ell_j\) (where \(\ell_j\) are Lagrange basis polynomials over \(R\)) give \(S=\sum_j\omega_j\widehat H(\lambda_j)\in3R\) and \(\delta_3(S)=y\). **All 3/3 individual terms \(\omega_j\widehat H(\lambda_j)\) fail divisibility by 3** for each \(m\), confirming that the scalar/divisible object only appears after combining independently reconstructed terms.
- Dual trace identity on the global sum verified for all \(c\): \(\operatorname{Tr}_{R/R_0}(\gamma_cS)\equiv3y_c\pmod9\), and all \(m\) trace coordinates recover \(y\).

---

## 4. Hexagon-style reconstruction tests: positive, negative, generalized

For the primary node \(\lambda=X\) (non-scalar for all \(m=2,3,4\)), the script computes \(z_\lambda=Z_\lambda\bmod\widetilde f\) over \(\mathbb Z\), height \(H=\operatorname{bit\,length}(\|z_\lambda\|_1)\), chooses shift \(\nu=0\) (\(F_\nu=\widetilde f_m\); shift candidates \(\nu=0,1,2\) are also tabulated), builds blocks of usable root primes, exact LLL multipliers, \(A\), \(L=Az\bmod F_\nu\), and compares one-coordinate, all-coordinate, full-polynomial, and negative controls.

### 4.1 Exact measured table (primary node \(\lambda=X\))

| \(m\) | \(H(\lambda)\) | \(D=\deg Z_\lambda\) | \(\|Z\|_1\) | \(H\) | Full Zhang: threshold/primes/P bits/points | Hex: blocks/primes-in-pool/credit/P bits | \(\|L\|_1\) | metadata bits \(A+U+T_W\) |
|---:|---|---:|---:|---:|---|---|---:|---:|
| 2 | \((0,4)\) | 2 | 6 | 3 | \(\ell>6\): \([7,11]\), 7 bits, 3 pts/prime \(\to\) **6 evals** | 2 blocks; 7 primes (pool 200 to 2797); credit 28; P 32 bits | 277,308 | 31+30+32 = 93 |
| 3 | \((3,5,4)\) | 4 | 16 | 4 | \(\ell>9\): \([11,13]\), 8 bits, 5 pts/prime \(\to\) **10 evals** | 1 block; 16 primes (pool to 1999); credit 79; P 87 bits | 2,814,462,261,998,512,086 | 170+170+87 = 427 |
| 4 | \((2,6,3,1)\) | 4 | 16 | 4 | \(\ell>9\): \([11,13]\), 8 bits, 5 pts/prime \(\to\) **10 evals** | 1 block; 27 primes (pool to 2203); credit 150; P 164 bits | 118,272,246,298,550,679,781,526,440,634,202,888,582 | 481+481+164 = 1126 |

- **Hexagon bounds verified exact:** for every block, every chosen root satisfies \(F_\nu(T_W)\equiv0\bmod W\), the quotient \(C_W\) identity holds mod \(W\), \((Y-t_r)U_W\equiv0\bmod(F_\nu,r)\) for all \(r\mid W\), the first LLL vector is nonzero mod 3, and the exact integer inequality \(A_\nu^{2m-2}\|U_W\|_1\le W^{1-1/(2m)}\) holds.
- **Lattice quality (log2 ratio against bound, Hermite log2 factor):** \(m=2\) two blocks: \(\|U_W\|_1=219,401\), ratios \(-3.451,-3.574\), Hermite factors \(0,0\); \(m=3\): \(\|U_W\|_1=288{,}753{,}366{,}616{,}255{,}071\), ratio \(-7.812\), Hermite factor \(-0.459\); \(m=4\): \(\|U_W\|_1\approx1.815\times10^{37}\), ratio \(-9.950\), Hermite factor \(0.218\).
- **Coefficient growth:** certified bound \(2^H P^{1-1/(2m)}\log_2\) = 26.447, 76.154, 147.231 vs \(P/8\) log2 = 28.263, 83.585, 160.692; actual \(\|L\|_1\) bits = 19, 62, 127, always \(<P/8\). \(A\) coefficient max bits = 16, 57, 123.
- **One scalar evaluation per prime verified:** for every retained prime \(r\) and every coordinate \(i\), \([X^i]L\equiv A_i Z_\lambda(t_r)\pmod r\) holds (2, 3, 4 coordinates respectively), using exactly one evaluation \(Z_\lambda(t_r)\bmod r\) per prime.

### 4.2 Scalar positive controls (exact recovery)

1. **Synthetic scalar remainder:** \(Z_{\mathrm{scalar}}=2+9Z_\lambda\), so \(z_{\mathrm{scalar}}=2+9z_\lambda\) and \(z_{\mathrm{scalar}}\bmod9=2\) scalar (i.e. \(Z_{\mathrm{scalar}}\) reduces to scalar \(2\) modulo \((9,\widetilde f_m)\)).
2. **Genuine scalar node:** at \(m=2\), node \(\lambda=1+X\) has \(H=(2,0)\bmod9\) scalar \(s=2\), so its own \(Z_\lambda\) satisfies the Hexagon hypothesis; one-coordinate reconstruction recovers \(s=2\) with 2 blocks, 7 primes, 7 scalar evals.

| \(m\) | scalar control \(Z_{\mathrm{scalar}}\): \(H_s\), blocks, primes, P bits, evals | one-coord output | full baseline on \(Z_{\mathrm{scalar}}\): primes, pts/prime, total evals |
|---:|---|---|---|
| 2 | \(H_s=6\), \(\|z_s\|_1=38\), 3 blocks, 10 primes, P 50 bits, **10** evals | \(s=2\) exact | \([7,11,13]\), 3 pts/prime, **9** evals |
| 3 | \(H_s=7\), \(\|z_s\|_1=110\), 1 block, 16 primes, P 87 bits, **16** evals | \(s=2\) exact | \([11,13,17]\), 5 pts/prime, **15** evals |
| 4 | \(H_s=7\), \(\|z_s\|_1=110\), 1 block, 27 primes, P 164 bits, **27** evals | \(s=2\) exact | \([11,13,17]\), 5 pts/prime, **15** evals |

Thus Hexagon's theorem is confirmed as exact algebra in the toy when (H-scalar) holds. Even in these scalar cases, however, the toy's one-coordinate method uses **more** scalar evaluations than Zhang's full interpolation (10 vs 9, 16 vs 15, 27 vs 15) because \(D_Z\) is tiny and the prime-product requirement is inflated to \(2m(H+3)\) bits.

### 4.3 Non-scalar negative controls and generalized all-coordinate recovery

- **Genuine primary node** (non-scalar): the one-coordinate Hexagon attempt chooses \(j\) with \(A_j\) unit mod 3 and outputs scalar \(s_{\rm hat}=c_j(a'_j)^{-1}\bmod9\):
  - \(m=2\): \(j=0,a'_j=1,c_j=101416,s_{\rm hat}=4\), output \((4,0)\ne H=(0,4)\), nonconstant difference 1;
  - \(m=3\): \(j=0,a'_j=2,c_j=-632056139566162402,s_{\rm hat}=7\), output \((7,0,0)\ne H=(3,5,4)\), nonconstant difference 2;
  - \(m=4\): \(j=2,a'_j=7,c_j=45339475804406846315509180118517816901,s_{\rm hat}=1\), output \((1,0,0,0)\ne H=(2,6,3,1)\), nonconstant difference 1.
  In each case the exact identity \(c_j\bmod9\equiv\operatorname{Tr}_{R/R_0}(\gamma_jA\widehat H)\bmod9\) holds (values 4, 5, 7), confirming that one coordinate yields only one trace scalar, not \(\widehat H\).
- **Explicit arbitrary non-scalar targets** \(H_{\rm arb}=(1,2),(1,2,1),(1,2,1,2)\) with \(Z_{\rm arb}=H_{\rm arb}+9Z_\lambda\) also fail one-coordinate recovery:
  - \(m=2\): 3 blocks, 10 primes, 10 evals, \(s_{\rm hat}=4\ne H_{\rm arb}\);
  - \(m=3\): 1 block, 16 primes, 16 evals, \(s_{\rm hat}=2\ne H_{\rm arb}\);
  - \(m=4\): 1 block, 27 primes, 27 evals, \(s_{\rm hat}=5\ne H_{\rm arb}\).
- **All-\(m\)-coordinate generalized recovery works** for every primary node and arbitrary target: reconstruct \(c_i=[X^i]L\) for all \(i=0,\ldots,m-1\) from the **same** single set of scalar values \(Z_\lambda(t_r)\bmod r\), then reduce \(L\) modulo \((9,\widetilde f_m)\), invert the unit \(A\bmod(9,\widetilde f_m)\), and multiply:
  \[
  \widehat H(\lambda)=A^{-1}L\bmod(9,\widetilde f_m).
  \]
  Verified exact for \(m=2\) (7 evals, 2 CRT coords), \(m=3\) (16 evals, 3 CRT coords), \(m=4\) (27 evals, 4 CRT coords). No scalar hypothesis is needed for this vector version, but it reconstructs the full \(R\)-element and requires \(m\) CRT coordinates plus inversion of \(A\).

### 4.4 \(N=3\) pipeline totals (all separated node values)

| \(m\) | Zhang full interpolation total scalar evals (total primes) | Generalized Hex one-eval/prime total scalar evals (total blocks) |
|---:|---:|---:|
| 2 | 18 (6) | 21 (6) |
| 3 | 26 (6) | 48 (3) |
| 4 | 26 (6) | 81 (3) |

At toy scale the generalized one-eval-per-prime method is strictly worse in scalar-call count; the exact counts are reported rather than an asymptotic claim.

### 4.5 \(m=1\): absence of extension-coordinate saving

\(R=R_0=\mathbb Z/9\mathbb Z\), \(\widetilde f\) has degree 1 / no extension generator, trace is the identity, dual \(\gamma_0=(1)\), \(D_Z=(m-1)W=0\), \(Z\) is a scalar integer. For \(Z=5\):
- Zhang full: threshold \(D+\sum\deg V+2=2\), primes \(5,7\), product 35 \(>2\cdot5\), **1 point/prime, 2 evals**, recovers 5.
- Hexagon `rem:prime`: \(A=1,c=Z\), no shift/lattice; \(H=3\), required credit \(H+3=6\) bits; primes \(5,7,11\) credit \(2+2+3=7\), **1 point/prime, 3 evals**, recovers 5.
Both sides use one coordinate per prime; no extension-coordinate saving exists.

---

## 5. Cost accounting

### 5.1 Multiplier construction and lattice reduction

- **Hexagon local construction (per block; reusable across nodes sharing shift/block sizes):** scan shifts \(\nu\) (real algorithm scans up to \(R_0\) with trial divisions/root scans; supply lemma proves a shift with enough usable primes); for each shift, scan candidate primes \(r\le R_0\), find a root \(t_r\) (cost \(\le r\) polynomial evaluations or root-finding), credit \(\lfloor\log_2 r\rfloor\) bits, close blocks at credit \(h_0=2mD_0\) until cumulative credit reaches \(G_0=2m(H+3)\); CRT roots to \(T_W\) and form \(C_W\); exact LLL on an \(m\)-dimensional lattice of bit size \(O(\log W)\). Prop. `prop:blocks` charges \(R_0^3\mathrm{poly}(n)\) bit time and \(\mathrm{poly}(n)\) working bits apart from scalar calls, and each scalar call is made once. Toy: \(m=2\): 2 blocks (4 and 3 primes, \(W\) 15 and 17 bits, credits 13 and 15); \(m=3\): 1 block (16 primes, \(W\) 87 bits, credit 79); \(m=4\): 1 block (27 primes, \(W\) 164 bits, credit 150).
- **Lattice quality:** in every toy block, \(A_\nu^{2m-2}\|U_W\|_1\le W^{1-1/(2m)}\) with log2 slack \(-3.45\) to \(-9.95\); Hermite factors \(\log_2(\|U_W\|_2/\det^{1/m})\) between \(-0.459\) and \(+0.218\) (dimension 2 exact ties 0). These are genuine LLL outputs, not hand-chosen vectors.
- **Shift dependence (toy, primary node):** \(A_\nu=|\nu\cdot9|+\sum_{i\ge1}|c_i|\) grows with \(\nu\), increasing \(D_0,h_0\) and usually \(H\). Measured \((\nu=0,1,2)\):
  - \(m=2\): \((A_\nu,h_0,H,G_0)=(1,12,3,24),(8,36,4,28),(17,52,5,32)\);
  - \(m=3\): \((3,78,4,42),(10,126,5,48),(19,150,5,48)\);
  - \(m=4\): \((3,144,4,56),(10,240,5,64),(19,288,5,64)\).
  Toy uses \(\nu=0\), which also has ample usable root primes (51-69 primes \(\le600\), 200 collected for the pool). In Zhang, \(M_0=p^{e+1}\) can be much larger, so the height \(H\) of the reduced remainder and the block thresholds depend on \(M_0\) and on the shift/root prime range.

### 5.2 Coefficient growth and altered prime requirements

- **Zhang full interpolation:** primes must satisfy \(\ell>D_Z+\sum_j\deg V_j+2\) and product \(>2U_Z\); each prime needs \(D_Z+1\) points avoiding base roots. Toy primary node: thresholds 6, 9, 9; primes \([7,11]\), \([11,13]\), \([11,13]\); \(D+1=3,5,5\) points per prime; 6, 10, 10 total evals; skipped root points 2, 3, 3. \(U_Z=\|Z\|_1=6,16,16\) (max coeff 4, 6, 6).
- **Hexagon-style:** primes must avoid \(p=3\) and divide none of \(M_0\) (automatic for odd \(r\ne3\) here), and must have a root of \(F_\nu\bmod r\); credit product must reach \(G_0=2m(H+3)\) bits, i.e. \(P\ge2^{2m(H+3)}\). For the primary node \(G_0=24,42,56\) bits, requiring 7, 16, 27 primes despite one point each (prime ranges up to 53, 97, 211 in the chosen smallest-usable-prime blocks). The certified output restores the factor \(2m\) in bit requirements via \(\|L\|_1<2^HP^{1-1/(2m)}\); measured certified bounds fit below \(P/8\) with slack about 1.8, 7.4, 13.5 bits.
- **Coefficient growth of \(L\):** actual \(\|L\|_1\) bits 19, 62, 127 vs input remainder \(\|z\|_1\) bits 3, 4, 4 (norms 4, 12, 12). This growth is the dominant reason \(G_0\) exceeds the naive bit length of \(z\); storing exact integers requires up to 60, 60, 126 bits per coordinate respectively.

### 5.3 Metadata, caching, and repeated scalar calls

- **Projection/multiplier metadata:** per node or shared block set one must retain the block prime lists/roots (bits \(\sum\log_2W\)), the local vectors \(U_W\) (coefficient bits sum), the product \(A\bmod F_\nu\) (coefficient bits), the selected index \(j\), \(a'_j\), and CRT accumulators/outputs. Toy metadata bit counts \(A+U_W+T_W\): 93, 427, 1126 bits for \(m=2,3,4\) primary nodes. \(A\), \(U_W\), roots, and prime lists depend only on \(F_\nu\) and block sizes, so they can be cached across nodes with the same shift and \(G_0\)-truncated blocks; if nodes require different \(H\)/G0 or different shifts, blocks must be rebuilt or extended, and metadata is per node or per shared prefix. We charge full construction per node in the conservative pipeline totals.
- **CRT and inversion:** one-coordinate scalar output needs 1 signed CRT accumulator and 1 modular inverse of \(a'_j\bmod M_0\); generalized full recovery needs \(m\) signed CRT accumulators, reduction of \(L\) mod \((M_0,\widetilde f)\), one unit inversion of \(A\) in \(R\), and one ring multiplication \(A^{-1}L\) per node. In toy the single scalar evaluations are reused across all \(m\) coordinates (no repeated scalar calls if the values \(Z(t_r)\bmod r\) are stored); if one insists on \(m\) independent separate multiplier constructions with fresh scalar evaluations, scalar calls multiply by \(m\) and metadata/blocks are duplicated. Either way, the final scalar \(y\in k\) needs all \(m\) dual trace coordinates (and all \(N\) nodes).
- **Repeated node calls:** Zhang's node count \(N\) and local work per node are unchanged: each of the \(N\) node values still requires its own separated sum evaluator; transposition/Hex do not reduce \(N\). In toy \(N=3\) totals are 18 vs 21, 26 vs 48, 26 vs 81 scalar evals (full vs generalized Hex).

### 5.4 Stopping-rule check

To extract the desired final scalar \(Y\in k\) for \(m>1\), one needs \(m\) independent \(\mathbb F_p\)-trace coordinates \(Y_c\), and each \(Y_c\) requires the global sum over all \(N\ge K+1\) node values. A single Hexagon scalar coordinate \(c_j\) of a non-scalar node is insufficient (negative controls fail in every non-scalar case); it equals only one trace scalar \(\operatorname{Tr}(\gamma_jA\widehat H)\bmod M_0\). For \(m=1\), one coordinate is already the entire scalar and \(D_Z=0\); both methods use one point per prime, so the stopping rule "as many independent coordinates as original interpolation" is met immediately and we stop without any saving claim. For \(m>1\), the single-coordinate scalar route fails its hypothesis, while the generalized vector route requires all \(m\) coordinates of \(L\) (less than \(D_Z+1\) only when \(D_Z+1>m\); equal at \(m=1\), or \(D_Z+1=m\) when \(W=1\)); we stop the scalar-saving line and retain the vector observation only as an exact conditional alternative, not a demonstrated speedup.

---

## 6. Exact algebra/toy vs asymptotic accounting (clearly separated)

**Exact algebra (PROOF/toy):** the identities \(c\equiv a'_j s\pmod q\) and \(c\equiv a'_j Z(t_r)\pmod r\) require (H-scalar) for the first; the second holds for arbitrary remainders. Dual trace basis gives \(c_i\equiv\operatorname{Tr}_{R/R_0}(\gamma_iAz)\pmod{M_0}\), so \(m\) coordinates recover an arbitrary remainder after inverting \(A\). Zhang's final \(Y\in k\) has the exact transposed trace formula over all \(N\) nodes. These statements are unconditional local algebra and are verified exactly in the toy.

**Toy-scale cost:** exact counts above show **no scalar-call saving** in the tested \(m=2,3,4\) fixtures: one-eval-per-prime Hex requires more scalar evaluations than Zhang full polynomial interpolation both for scalar positive controls (10 vs 9, 16 vs 15, 27 vs 15), for the non-scalar full-element generalization at \(N=3\) (21 vs 18, 48 vs 26, 81 vs 26), and the \(m=2\) genuine scalar node uses 7 evals. This is because \(D_Z=2,4\) is tiny and \(G_0=2m(H+3)\) inflates the prime product relative to \(2U_Z\).

**Asymptotic comparison (conditional model, not a proven saving):** for one node in Zhang's paper parameters,
\[
\text{Zhang full: }\#\text{evals}\approx (D_Z+1)\frac{\log_2(2U_Z)}{\log_2\ell},\qquad
\text{generalized Hex: }\#\text{evals}\approx\frac{2m(H+3)}{\log_2 r}.
\]
Here \(D_Z=(m-1)W\) with \(W\) the positive-exponent budget, \(U_Z=(2C+1)^sM_0^h(mM_0)^W\), and \(H\approx\log_2\|Z\bmod F_\nu\|_1\lesssim\log_2U_Z+D_Z\log_2A_\nu\) can be larger than \(\log_2U_Z\) by roughly \(O(m)\) because of reduction modulo \(F_\nu\) and the shift term. If \(D_Z\) is large compared with \(m^2\) and \(H/\log_2U_Z\) stays bounded, the formal ratio \(2m(H+3)/[(D_Z+1)\log_2(2U_Z)]\) can be less than 1, suggesting a conditional reduction in auxiliary interpolation **points per prime** (from \(D_Z+1\) to 1) at the cost of a larger prime product (roughly factor \(2m\) in bits), \(m\) CRT coordinates, LLL/root/shift/metadata overhead, and inversion of \(A\). This is only a heuristic ratio: no bound on \(H\) or comparison of prime sizes is proved here, the LLL/root-search overhead \(R_0^3\mathrm{poly}(n)\) and repeated blocks are charged, and in the actual tiny toy the ratio is \(>1\). Crucially:
- it would not reduce the number \(N\) of node calls, the local separated-sum work, or the need to reconstruct all \(N\) nodes and postprocess to obtain \(Y\in k\);
- it is not a single-coordinate scalar reconstruction and does not use the final scalar's trace structure;
- it makes **no change** to the leading clock \(\mathrm{SM}(Y^{10}+Y^6n^{d/2})\) or the leading constant \(\sqrt{12}\);
- **no \(O(n^{1/3})\), polynomial-time, or practical-ECDLP speedup is claimed.**

---

## 7. Reproduction and limits

From `workspace`:

```powershell
python -X utf8 c11_trace_reconstruction_toy.py > c11_trace_reconstruction_output.txt
```

Saved run: **236/236 assertions passed, 0 failed**, runtime **0.814 s**, standard library only, deterministic (fixed primes, roots, nodes, polynomials, LLL tie rules; no randomness). The toy uses \(\mathrm{GR}(9,m)\) for \(m=1,2,3,4\), exact integer polynomials, exact Fractions LLL, and explicit separated node sums; it does **not** implement Zhang's full Tate series, elliptic nets, Gaussian-sum interval evaluator, or paper-scale parameters. All general asymptotic statements beyond the exact local algebra are explicitly separated and conditional; the main verdict is the failure of Hexagon's scalar hypothesis for Zhang's extension-ring final functional and the absence of any demonstrated scalar-call saving.
