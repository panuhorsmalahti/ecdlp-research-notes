# C11-12 — Radial shell cutoffs: exact minimal dual certificates, closure theorems, and stopping verdict

**Date:** 16 Dec 2026  
**Track:** Ordinary prime-field ECDLP / obstruction (Zhang `ec-dlog-sqrt12`, official TeX `shells.tex`, `lifting.tex`, `tate.tex`, `arithmetic.tex`).  
**Deliverables (only these three files were created; no existing file was modified):**
- `C11_RADIAL_LOWERBOUND_OPTION.md` (this note)
- `c11_radial_lowerbound_toy.py` (deterministic, standard-library only)
- `c11_radial_lowerbound_output.txt` (saved run: **1168/1168 assertions passed, 0 failed; 20.58 s**, well under 2 min)

**Scope.** Exact finite rational/integer algebra and conditional structural theorems only. No `O(n^(1/3))`, practical-ECDLP, or leading-constant claim is made.

---

## 0. Bottom line

1. **Exact minimal cutoffs are certified in 19 grid cells**, each by both an exact dual vector at \(H_{\min}-1\) (normalized \(\sum\lambda=1\)) and an exact weight vector at \(H_{\min}\), verified over \(\mathbb Z\). Reused external rows (not recomputed here): \(B=65,h=3,H_{\min}=477\) (C9-3/C11-02 augmented minor mod \(p\)) and \(B=257,h=2,H_{\min}=1472\) (C9-3 modular probe).
2. **Two exact symbolic closure theorems hold and are checked on every grid point.**
   - **(T1) Coverage/row-zero family:** \(H_{\min}(h)\ge h\rho(A)\), where \(\rho(A)=\max_{r\bmod B}\min\{v^2+w^2:v+Aw\equiv r\bmod B\}\), with a support-1 zero-row dual at \(H=h\rho(A)-1\). Elementary packing gives \(\rho(A)\ge(\sqrt B-1)^2/4\) for every even \(A\ge2\). Hence for \(h(B)\ge B^{1-o(1)}\) (e.g. \(h=B\)) one obtains \(H_{\min}\ge h\rho\ge(\tfrac14-o(1))B^2=\Omega(B^2)\). This literally proves \(H_{\min}\ge B^{2-o(1)}\) for a growing \(h(B)\), **but it is the trivial coverage obstruction**, not a short-shell structural theorem.
   - **(T2) Product lifting/superadditivity:** viewing a dual as a homogeneous degree-\(h\) polynomial \(\Phi\) in the one-coordinate theta series with \(\operatorname{ord}_X\Phi(\Theta)=L(h)=H_{\min}(h)\) and \(\Phi(\mathbf1)\ne0\), one has \(L(h_1+h_2)\ge L(h_1)+L(h_2)\) and \(L(h)\ge L(k)\) for all \(h\ge k\). In particular \(L(h)\ge hL(1)\ge h\rho(A)\), and any degree-2 certificate would immediately lift to every \(h\ge2\) at the same order.
3. **No symbolic family gives \(\Omega(B^2)\) at fixed or \(o(B^{1-o(1)})\) \(h\).** The finite data for \(h=2,3\) are strikingly stable: \(H_{\min}/B^2\approx0.0223\)–\(0.0346\) for \(h=2\) across \(A=4,6,8,10,16\), and \(0.1073,0.1191,0.1129\) for \(h=3\) across \(A=4,6,8\). But exact duals for \(h\ge2\) are dense (e.g. support \(162/220\), \(242/351\)), have growing denominators (up to 94 bits here), and strictly exceed the product family \(F_1^h\) by large margins (e.g. \(A=8,B=65,h=2\): \(2L(1)=58<H_{\min}=98\); \(A=10,h=2\): \(82<248\)). **Stopping rule triggered for a fixed/sublinear-\(h\) lower-bound claim:** stop unless a genuinely \(h\)-variate symbolic family or a rank/vanishing-order proof is found; retain the exact finite data and the trivial growing-\(h\) coverage theorem only.
4. **First-nonzero-coefficient identity (exact):** for any normalized dual \(\lambda\) at \(H_{\min}-1\) and any weight solution \(c\) at \(H_{\min}\), the first nonzero coefficient of \(F_\lambda(X)=\sum_M\lambda_M\prod_{t\in M}P_t(X)\) is exactly at \(j=H_{\min}\), equals \(1/c_{H_{\min}}\), and is therefore nonzero and independent of the chosen dual/weight. Computed values range from \(1\) (zero-row and sparse \(h=1\) cases) to \(48,682,4,3{,}099{,}225,89\), and the rational \(-10{,}227{,}883/25{,}467\) at \(B=101,h=2\).

---

## 1. Exact definitions extracted from the TeX and existing code

From `shells.tex` Lemma 6.1 / eq. (16) (lines 7–20, 22–66):

- \(A\ge2\) even, \(B=A^2+1\) odd, \(N_0=4B\), \(H_h=\lfloor hN_0^2/12\rfloor=\lfloor4hB^2/3\rfloor\).
- For \(z\in(\mathbb Z/B)^h\),
  \[
    a_j(z)=\#\{(v,w)\in\mathbb Z^{2h}:v+Aw\equiv z\pmod B,\ \|v\|^2+\|w\|^2=j\},
    \qquad M_{z,j}=a_j(z).
  \]
- The paper's rational functional solves \(M c=\mathbf1\), i.e. \(\sum_{j=0}^{H}c_j a_j(z)=1\) for every label \(z\). In `lifting.tex` lines 3–13 the common denominator \(D_{\rm w}=p^eD'\) controls the ring modulus \(M_0=p^{e+1}\); in `arithmetic.tex` eq. (56)–(58) the table degree \(m_i\le H_{h_i}\) sets the Fourier periods \(L_i'=8h(m_i+1)\). Replacing \(H_h\) by \(B^{\gamma+o(1)}\) is what would change \(v=2+2\gamma\) in C9-3.
- One-coordinate polynomials: \(P_r(X)=\sum_{j\ge0}a_j^{(1)}(r)X^j\), with \(a_j^{(1)}(r)=\#\{(v,w)\in\mathbb Z^2:v+Aw\equiv r\bmod B,\ v^2+w^2=j\}\). Then \(P_z(X)=\prod_{i=1}^h P_{z_i}(X)\bmod X^{H+1}\) gives \(a_j(z)\).

### 1.1 Orbit reduction and why it is exact

The ideal \(L_B=\{v+Aw\equiv0\bmod B\}=(A-i)\mathbb Z[i]\) has orthogonal basis \((A,-1),(1,A)\) of squared norm \(B\); its norm-preserving integral automorphism group is the rotation group
\[
  \langle A\rangle=\{\pm1,\pm A\}\cong C_4\subset(\mathbb Z/B)^\times,
\]
acting on residues by \(z\mapsto Az\bmod B\). Every nonzero orbit has size 4 and \(\{0\}\) has size 1, so there are \(m=(B+3)/4\) one-coordinate types. Multiplication by other units modulo \(B\) does **not** preserve shells: the script verifies \(P_1\ne P_2\) for \(B=65\) and unit \(u=2\).

Rows and products are invariant under \(C_4^h\rtimes S_h\); distinct rows are indexed by multisets \(M=(t_1\le\cdots\le t_h)\) of the \(m\) type indices, with orbit size
\[
  |\mathcal O_M|=\frac{h!}{\prod_t m_t!}\prod_t |\mathcal O_t|^{m_t}.
\]
This reproduces \(R=2,3,4\) (\(B=5\)), \(5,15,35,70\) (\(B=17\), adding \(h=4\)), \(10,55,220\) (\(B=37\)), \(17,153,969\) (\(B=65\)), etc. Replacing the full \(B^h\)-label matrix by distinct orbit-multiset rows is exact over every ring.

For a dual vector \(\lambda\) on reduced rows, the lifted symmetric vector \(\lambda_z=\lambda_M/|\mathcal O_M|\) on full labels has the same relation and the same total coefficient sum \(\sum_M\lambda_M\), because \(|\mathcal O_M|\) labels share one equation with RHS 1. The script reports both reduced support and symmetric full-label support (e.g. \(B=65,h=2\): reduced \(91/153\), full-label support \(2504\) of \(4225\)).

### 1.2 Dual criterion, theta polynomial formulation, and rank warning

At cutoff \(H\), let \(M_H\) have columns \(0,\ldots,H\). By finite-dimensional duality over \(\mathbb Q\):
\[
  \exists c\in\mathbb Q^{H+1}:M_Hc=\mathbf1
  \iff
  \operatorname{rank}_{\mathbb Q}M_H=\operatorname{rank}_{\mathbb Q}[M_H\mid\mathbf1]
  \iff
  \bigl(\lambda^TM_H=0\Rightarrow \sum\nolimits_M\lambda_M=0\bigr).
\tag{1.1}
\]
A **dual certificate at \(H\)** is \(\lambda\) with \(\lambda^TM_H=0\) and \(\sum\lambda_M\ne0\); at the minimal cutoff \(H_{\min}\), a dual exists at \(H_{\min}-1\) and none exists at \(H_{\min}\).

Let \(\Theta_t(X)=P_{r_t}(X)\) be the \(m\) one-coordinate theta series and for a homogeneous polynomial \(\Phi=\sum_M\lambda_Mx^M\) of degree \(h\) put \(\Phi(\Theta)=\sum_M\lambda_M\prod_t\Theta_t^{m_t}\). Define
\[
  L(h)=\max\{\operatorname{ord}_X\Phi(\Theta):\deg\Phi=h,\ \Phi(1,\ldots,1)\ne0\}.
\tag{1.2}
\]
Zhang's rational identity ensures \(L(h)<\infty\). Then
\[
  H_{\min}(h)=L(h).
\tag{1.3}
\]
Indeed, a degree-\(h\) polynomial with \(\operatorname{ord}_X\Phi(\Theta)\ge H+1\) and nonzero coefficient sum is exactly a dual at cutoff \(H\); at \(H=L(h)\) no such polynomial exists, so (1.1) gives consistency.

**Rank warning.** Large ambient row count \(R\) or large \(\operatorname{rank}M_H\) is irrelevant by itself. One must compare \(\operatorname{rank}M_H\) with the augmented rank \(\operatorname{rank}[M_H\mid\mathbf1]\). Example: at \(B=101,h=2,H=247\), \(R=351\), \(\operatorname{rank}M=248\), \(\operatorname{rank}[M\mid\mathbf1]=249\), left-null dimension \(103\); at \(H_{\min}=248\), \(\operatorname{rank}M=\operatorname{rank}[M\mid\mathbf1]=249<R=351\) and the system is consistent. The artificial controls in §4 make this explicit.

### 1.3 Exact first-nonzero-coefficient identity

Let \(\lambda\) be dual at \(H_{\min}-1\), normalized \(\sum_M\lambda_M=1\), and let \(c\) solve \(M_{H_{\min}}c=\mathbf1\). Dotting with \(\lambda\) kills columns \(<H_{\min}\):
\[
  1=\lambda^T\mathbf1=\sum_{j<H_{\min}}c_j(\lambda^T\mathrm{col}_j)+c_{H_{\min}}(\lambda^T\mathrm{col}_{H_{\min}})
   =c_{H_{\min}}\sum_{j\le H_{\min}}\lambda^TM_{:,j}\,X^j\big|_{j=H_{\min}}.
\tag{1.4}
\]
Thus the first nonzero coefficient of \(F_\lambda\) is at \(j=H_{\min}\), equals \(1/c_{H_{\min}}\ne0\), and is invariant across all normalized duals and all weight solutions. This is verified in every grid cell (`first_coeff * c_last == 1`).

---

## 2. Exact finite data: minimal cutoffs, ranks, duals, weights

All rows below are **exact over \(\mathbb Z/\mathbb Q\)**; ranks displayed are modulo \(p=10^9+7\) alongside exact certificates. "Dual supp" is on reduced orbit-multiset rows. \(D\) is the common denominator of the normalized dual vector; "max num" is its largest numerator in bits. `zero-row` means support-1 \(e_{z^*}\) at a zero row of \(M_{H_{\min}-1}\).

| \(A\) | \(B\) | \(h\) | \(R\) | \(H_{\min}\) | cover \(h\rho\) | rank \(M\)/aug at \(H_{\min}-1\) | left-null dim | dual supp/\(R\) | \(D\) bits / max num bits | first coeff at \(H_{\min}\) | source |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 5 | 1 | 2 | 1 | 1 | 1 / 2 | 1 | 1/2 zero-row | 1 / 1 | 1 | exact |
| 2 | 5 | 2 | 3 | 2 | 2 | 2 / 3 | 1 | 1/3 zero-row | 1 / 1 | 1 | exact |
| 2 | 5 | 3 | 4 | 3 | 3 | 3 / 4 | 1 | 1/4 zero-row | 1 / 1 | 1 | exact |
| 2 | 5 | 4 | 5 | 4 | 4 | 4 / 5 | 1 | 1/5 zero-row | 1 / 1 | 1 | exact |
| 2 | 5 | 5 | 6 | 5 | 5 | 5 / 6 | 1 | 1/6 zero-row | 1 / 1 | 1 | exact |
| 2 | 5 | 6 | 7 | 6 | 6 | 6 / 7 | 1 | 1/7 zero-row | 1 / 1 | 1 | exact |
| 4 | 17 | 1 | 5 | 5 | 5 | 4 / 5 | 1 | 1/5 zero-row | 1 / 1 | 1 | exact |
| 4 | 17 | 2 | 15 | 10 | 10 | 10 / 11 | 5 | 1/15 zero-row | 1 / 1 | 1 | exact |
| 4 | 17 | 3 | 35 | 31 | 15 | 31 / 32 | 4 | 30/35 | 2 / 13 | 48 | exact |
| 4 | 17 | 4 | 70 | 47 | 20 | 47 / 48 | 23 | 46/70 | 5 / 22 | 682 | exact |
| 6 | 37 | 1 | 10 | 13 | 13 | 8 / 9 | 2 | 1/10 zero-row | 1 / 1 | 1 | exact |
| 6 | 37 | 2 | 55 | 40 | 26 | 40 / 41 | 15 | 34/55 | 2 / 7 | 4 | exact |
| 6 | 37 | 3 | 220 | 163 | 39 | 163 / 164 | 57 | 162/220 | 3 / 36 | 3,099,225 | exact |
| 8 | 65 | 1 | 17 | 29 | 25 | 15 / 16 | 2 | 3/17 | 1 / 1 | 1 | exact |
| 8 | 65 | 2 | 153 | 98 | 50 | 98 / 99 | 55 | 91/153 | 18 / 27 | 89 | exact |
| 8 | 65 | 3 | 969 | 477 | 75 | — | — | mod-\(p\) minor only | — | — | C9-3/C11-02 |
| 10 | 101 | 1 | 26 | 41 | 41 | 21 / 22 | 5 | 1/26 zero-row | 1 / 1 | 1 | exact |
| 10 | 101 | 2 | 351 | 248 | 82 | 248 / 249 | 103 | 242/351 | 94 / 111 | \(-10227883/25467\) | exact |
| 12 | 145 | 1 | 37 | 73 | 61 | 32 / 33 | 5 | 5/37 | 1 / 1 | 1 | exact |
| 16 | 257 | 1 | 65 | 136 | 113 | 56 / 57 | 9 | 15/65 | 1 / 1 | 1 | exact |
| 16 | 257 | 2 | 2145 | 1472 | 226 | — | — | modular probe only | — | — | C9-3 |

**Consistency ranks at \(H_{\min}\).** The exact weight vector at \(H_{\min}\) certifies \(\operatorname{rank}M=\operatorname{rank}[M\mid\mathbf1]\); for all \(h\ge2\) non-cover rows, columns \(0,\ldots,H_{\min}\) have full column rank \(H_{\min}+1\) (e.g. \(B=65,h=2\): rank 99 with \(R=153\); \(B=101,h=2\): rank 249 with \(R=351\)), and \(\operatorname{rank}[M_{H_{\min}-1}]\) increases by one at the final column while the left-null space drops one dimension, removing the unique sum-nonzero direction. For \(h=1\), rank can stay below both \(R\) and column count (e.g. \(B=65\): rank \(15\to16\) at \(H=28\to29\), \(R=17\); \(B=101\): rank \(21\to22\) at \(H=40\to41\), \(R=26\)), yet the same augmented-rank transition holds.

**Weight vectors / last weights.** Exact weight denominators \(D_{\rm w}\) and supports at \(H_{\min}\):

| \(A,B,h\) | \(H_{\min}\) | weight support/(\(H_{\min}+1\)) | \(D_{\rm w}\) (bits) | max numerator bits | \(c_{H_{\min}}\) |
|---|---:|---:|---:|---:|---:|
| 4,17,3 | 31 | 31/32 | 48 (6) | 11 | \(1/48\) |
| 4,17,4 | 47 | 48/48 | 682 (10) | 24 | \(1/682\) |
| 6,37,2 | 40 | 19/41 | 4 (3) | 3 | \(1/4\) |
| 6,37,3 | 163 | 163/164 | 3,099,225 (22) | 46 | \(1/3099225\) |
| 8,65,2 | 98 | 49/99 | 89 (7) | 7 | \(1/89\) |
| 10,101,2 | 248 | 125/249 | 10,227,883 (24) | 25 | \(-25467/10227883\) |

All zero-row cases and all \(h=1\) cases have \(D_{\rm w}=1\) and \(c_{H_{\min}}=1\); their weight vectors are \(0/1\) shell selectors (e.g. \(B=65,h=1\) support \(\{0,1,2,4,5,8,9,13,17,25,29\}\), total multiplicity \(65=B\)). Notice \(c_{H_{\min}}=1/89\), \(1/48\), etc. matches the reciprocal of the normalized dual's first coefficient, as forced by (1.4).

**Discrepancy with arbitrary C9-3 nullspace vectors.** For cover-boundary cases \(B=17,h=2\) and \(B=101,h=1\), C9-3's first nullspace basis vector had support 3 and 5; the zero-row support-1 certificate \(e_{z^*}\) is also in the dual space and is sparser. We report the support-1 zero-row canonical certificate there. For \(B=65,h=1\) and \(B=145,h=1\), exhaustive subset search verifies no dual of support \(\le2\) and \(\le4\), respectively; their supports 3 and 5 are minimal. \(B=65,h=2\)'s 18-bit denominator and 91/153 support exactly reproduce C9-3's exact-rational nullspace metric; \(B=17,h=3\) reproduces support 30 with denominator 2 (max numerator 7889 after LLL-free RREF normalization).

---

## 3. Orbit/theta structure, sparse chains, and why duals live/vanish

### 3.1 Sparse \(h=1\) telescoping chains

For \(B=65,h=1,H_{\min}=29\), the canonical dual is
\[
  F(X)=-P_5(X)+P_{11}(X)+P_{28}(X),
\]
with truncated shell supports
\[
  P_5:\{10,25\},\qquad P_{11}:\{10,29\},\qquad P_{28}:\{25\}
\]
(up to cutoff 29). Up to \(X^{28}\), \(P_{11}\equiv X^{10}\), \(P_{28}\equiv X^{25}\), and \(P_5\equiv X^{10}+X^{25}\); at shell 29 the new term in \(P_{11}\) breaks the relation, giving first coefficient \(+1\). The dual is a telescoping sum along the bipartite incidence graph between orbit types and shells.

For \(B=145,h=1,H_{\min}=73\), the five-term relation is
\[
  -P_5-P_{20}+P_{28}+P_{40}+P_{55},\qquad
  \begin{array}{c|c}
  t & \text{shells}\le73\\\hline
  5 & \{25,50\}\\
  20 & \{20,65\}\\
  28 & \{20,73\}\\
  40 & \{25\}\\
  55 & \{50,65\}
  \end{array}
\]
which cancels shells \(20,25,50,65\) pairwise and leaves \(+X^{73}\). Its support 5 is exhaustively minimal. For \(B=257,h=1,H_{\min}=136\), the canonical dual has support 15 with coefficients \(\pm1\): a single chain of two-shell orbit rows from singleton shell 50 to the boundary shell 136, again leaving \(+X^{136}\); its symmetric full-label support is 60.

In all three nontrivial \(h=1\) cases the first nonzero coefficient is 1 and the order is linear-looking on the tested grid: \(H_{\min}(1)/B=0.446,0.503,0.529\) at \(B=65,145,257\), while \(H_{\min}(1)/B^2\) decreases \(0.00686,0.00347,0.00206\). For \(B=17,37,101\), \(H_{\min}(1)=\rho(A)\) equals the cover bound and the dual is a zero-row singleton \(e_{z^*}\), whose row is a single monomial \(X^{\rho}\) in the max-norm orbit type.

### 3.2 Dense \(h\ge2\) duals and non-factorization

For \(h\ge2\), exact duals at non-cover cutoffs are dense and have growing heights:

- \(B=17,h=3\): support 30/35, \(D=2\), max numerator 7889, first coeff 48;
- \(B=17,h=4\): support 46/70, \(D=16\), max numerator 2,901,920, first coeff 682;
- \(B=37,h=2\): support 34/55, \(D=2\), max numerator 105, first coeff 4;
- \(B=37,h=3\): support 162/220, \(D=4\), max numerator \(3.84\times10^{10}\), first coeff 3,099,225;
- \(B=65,h=2\): support 91/153, \(D=176{,}604\) (18 bits), max numerator \(1.06\times10^8\) (27 bits), first coeff 89;
- \(B=101,h=2\): support 242/351, \(D\approx1.563\times10^{28}\) (94 bits), max numerator \(1.84\times10^{33}\) (111 bits), first coeff \(-10{,}227{,}883/25{,}467\).

No sparse telescoping chain or product factorization of the dual theta combination survives for \(h\ge2\). Exact comparison with the \(h=1\) product family \(F_1^h\) (verified in PART 3 of the output):

| \(A,B\) | \(h\) | \(L(1)\) | order \(hL(1)\) of \(F_1^h\) | actual \(H_{\min}(h)\) | excess |
|---|---:|---:|---:|---:|---:|
| 4,17 | 2 | 5 | 10 | 10 | 0 |
| 4,17 | 3 | 5 | 15 | 31 | 16 |
| 4,17 | 4 | 5 | 20 | 47 | 27 |
| 6,37 | 2 | 13 | 26 | 40 | 14 |
| 6,37 | 3 | 13 | 39 | 163 | 124 |
| 8,65 | 2 | 29 | 58 | 98 | 40 |
| 10,101 | 2 | 41 | 82 | 248 | 166 |

Thus \(L(h)\) is strictly superadditive in practice; the exact polynomial product family is far from tight once \(B\) grows. Although \(\Theta_t\) has the lattice representation \(L_B=(A-i)\mathbb Z[i]\) (equivalently shifted square-lattice theta series), and character decomposition under the rotation group gives the exact orbit reduction, no larger multiplicative unit group preserves the shells, and we found no theta identity producing a fixed-degree \(\Omega(B^2)\)-order combination.

### 3.3 Why duals vanish exactly at \(H_{\min}\)

At \(H_{\min}-1\), \(\operatorname{rank}[M\mid\mathbf1]=\operatorname{rank}M+1\); the left-null space contains a sum-nonzero vector \(\lambda\). Its theta combination \(F_\lambda\) vanishes through shell \(H_{\min}-1\) and has nonzero coefficient \(\lambda^T\mathrm{col}_{H_{\min}}=1/c_{H_{\min}}\) at shell \(H_{\min}\). Adding column \(H_{\min}\) therefore increases \(\operatorname{rank}M\) by one (or, when the column count exceeds row rank, still kills the sum-nonzero left-null direction) and forces every remaining relation at cutoff \(H_{\min}\) to have coefficient sum 0. For \(h=1\) this can happen while both \(M\) and \([M\mid\mathbf1]\) have deficient rank relative to \(R\) or column count; for \(h\ge2\) non-cover rows the columns \(0,\ldots,H_{\min}\) are actually independent with rank \(H_{\min}+1\) and the augmented space has the same rank, so the all-ones functional enters the short-column span at exactly that index.

---

## 4. Symbolic certificate family and what it does/does not prove

### 4.1 Theorem T1: coverage / row-zero certificate family

**Theorem 1 (exact, characteristic-free zero-row part).** Let \(A\ge2\) be even, \(B=A^2+1\), \(h\ge1\), and define
\[
  \rho(A)=\max_{r\in\mathbb Z/B\mathbb Z}\ \min\{v^2+w^2:v,w\in\mathbb Z,\ v+Aw\equiv r\bmod B\}.
\]
For every cutoff \(H\le h\rho(A)-1\), the row indexed by the multiset \(M^*=(t^*)^h\), where \(t^*\) is a one-coordinate orbit type attaining \(\rho(A)\), is identically zero on columns \(0,\ldots,H\). Hence \(e_{M^*}\) is a support-1 dual certificate with coefficient sum 1, and
\[
  H_{\min}(h)\ge h\rho(A).
\tag{4.1}
\]
This obstruction holds over every field (and every ring with \(0\ne1\)); it is independent of characteristic. Moreover, using only the \(B\) residue classes and lattice-point counting,
\[
  \rho(A)\ge \frac{(\sqrt B-1)^2}{4}
  =\frac B4-\frac{\sqrt B}{2}+\frac14.
\tag{4.2}
\]
*Proof of (4.2).* If \(H<(\sqrt B-1)^2/4\), then all integer pairs with \(v^2+w^2\le H\) have \(|v|,|w|\le\sqrt H\), so there are at most \((2\sqrt H+1)^2<B\) such pairs; their residues \(v+Aw\) cannot cover all \(B\) classes, so some class has minimum norm \(>H\). Taking \(H=\rho(A)\) if \(\rho(A)<(\sqrt B-1)^2/4\) gives a contradiction. ∎

**Consequence for the literal C11-12 hypothesis.** Choose \(h(B)=B\) (or any \(h(B)\ge B^{1-o(1)}\), e.g. \(B/\log B\)). Then
\[
  H_{\min}(h(B))\ge h(B)\rho(A)
  \ge \frac{B(\sqrt B-1)^2}{4}
  =\frac{B^2-2B^{3/2}+B}{4}
  =\left(\frac14-o(1)\right)B^2
  =\Omega(B^2).
\tag{4.3}
\]
So the answer to “does there exist a growing \(h(B)\) forcing \(H\ge B^{2-o(1)}\)?” is **yes, but trivially via coverage**. The certificate is the single monomial row \((t^*)^h\), of \(O(1)\) storage; verification reduces to checking \(h\rho(A)-1<\operatorname{ord}_X\Theta_{t^*}^h\). Script checks on the grid: \(\rho\in\{1,5,13,25,41,61,113\}\) at \(A=2,4,6,8,10,12,16\), all satisfy (4.2), and \(h\rho(A)\le H_{\min}(h)\) everywhere.

**Critical limitation.** At \(h=1,2\) on the tested grid, \(H_{\min}=h\rho(A)\) only for \(B=5\) all \(h\), \(B=17\) \(h=1,2\), and \(B=37,101\) \(h=1\); for larger \(h/B\) the actual \(H_{\min}\) exceeds the cover bound by large gaps (e.g. \(B=65,h=2\): cover 50, actual 98; \(B=101,h=2\): cover 82, actual 248; \(B=37,h=3\): cover 39, actual 163). For fixed or sublinear \(h(B)\), T1 gives only \(\Omega(hB)\), not \(\Omega(B^2)\). For `poly(h)` short-shell targets, a linear-in-\(h\) cover bound does not rule out \(B^{1.5}\operatorname{poly}(h)\) when the allowed \(h\)-factor can itself supply a power of \(B\).

### 4.2 Theorem T2: product lifting and superadditivity

**Theorem 2 (exact over \(\mathbb Q\), and any field for the zero-free formal-series argument).** With \(\Theta_t\) and \(L(h)\) as in (1.2):
1. If \(\Phi\) is homogeneous of degree \(k\), \(\operatorname{ord}_X\Phi(\Theta)=L\), and \(\Phi(\mathbf1)\ne0\), then \(\Phi\cdot x_0^{h-k}\) is homogeneous of degree \(h\) with the same order \(L\) and coefficient sum \(\Phi(\mathbf1)\cdot1^{h-k}\ne0\). Hence \(L(h)\ge L(k)\) for all \(h\ge k\), and taking \(\Phi=e_M\) for any multiset \(M\) gives a degree-\(h\) certificate at the same order.
2. If \(\Phi_1,\Phi_2\) are homogeneous with nonzero evaluations at \(\mathbf1\), then in the integral domain \(\mathbb Q[[X]]\),
   \[
     \operatorname{ord}_X\bigl((\Phi_1\Phi_2)(\Theta)\bigr)
     =\operatorname{ord}_X\Phi_1(\Theta)+\operatorname{ord}_X\Phi_2(\Theta),
     \qquad
     (\Phi_1\Phi_2)(\mathbf1)=\Phi_1(\mathbf1)\Phi_2(\mathbf1)\ne0.
   \]
   Therefore \(L(h_1+h_2)\ge L(h_1)+L(h_2)\) and \(L(h)\ge hL(1)\ge h\rho(A)\).
3. The actual \(L(h)\) is strictly larger than the bounds from (1) and (2) at all computed \(h\ge3\) (excess table in §3.2); no degree-\(k\ge2\) sharp family is known.

The script explicitly constructs \(F_1\cdot P_0^{h-1}\) and the polynomial power \(F_1^h\) on each grid point and verifies their coefficient sums and exact order (first nonzero coefficient at \(hL(1)\)).

### 4.3 What was searched and rejected

- **Character decomposition:** the only norm-preserving lattice symmetry is \(C_4=\langle A\rangle\); all row reduction comes from \(C_4^h\rtimes S_h\). Other units modulo \(B\) do not act on shells (verified \(P_1\ne P_2\) for \(B=65\)). No larger character decomposition yields dual families.
- **Products of one-coordinate forms:** \(F_1^h\) and \(F_1P_0^{h-1}\) are exact but leave a large gap to \(H_{\min}(h)\) for every \(B\ge37\); they cannot prove \(B^2\) scaling at fixed \(h\).
- **Vanishing orders / theta identities:** sparse \(h=1\) duals are telescoping incidence chains of orbit rows; for \(h\ge2\) exact duals are dense and no product/telescoping factorization or stable low-support pattern was found. Denominators and first coefficients grow irregularly (e.g. 89 at \(B=65,h=2\) vs rational \(-10227883/25467\) at \(B=101,h=2\)).
- **Rank-only route:** ambient rank \(R\) stays large and rank \(M\) can be far below \(R\) even at consistency; without controlling the augmented rank or an exact dual, large rank proves nothing.

### 4.4 Finite scaling and stopping rule

Finite \(H_{\min}/B^2\) grid (exact plus marked external):

| \(h\) | \(A=2,B=5\) | \(A=4,B=17\) | \(A=6,B=37\) | \(A=8,B=65\) | \(A=10,B=101\) | \(A=12,B=145\) | \(A=16,B=257\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.04000 | 0.01730 | 0.00950 | 0.00686 | 0.00402 | 0.00347 | 0.00206 |
| 2 | 0.08000 | 0.03460 | 0.02922 | 0.02320 | 0.02431 | — | 0.02229* |
| 3 | 0.12000 | 0.10727 | 0.11907* (exact 163) | 0.11290* (477, external) | — | — | — |
| 4 | 0.16000 | 0.16263 | — | — | — | — | — |

`*` For \(A=6,h=3\) and \(A=16,h=2\) the *denominator* \(B^2\) is exact; \(A=6,h=3\) is exact in this run (\(H_{\min}=163\)), \(A=16,h=2\) is external C9-3. \(A=8,h=3\) external C9-3/C11-02.

For \(h=2\), \(H_{\min}/R\) is \(0.667,0.727,0.641,0.707\) at \(A=4,6,8,10\) (and \(0.686\) at \(A=16\) external), so the column count where the all-ones functional enters is roughly \(0.68R\sim0.021B^2\), not full row rank. For \(h=3\), \(R\sim B^3/384\) grows cubically while \(H_{\min}\sim0.11B^2\), so \(H_{\min}/R\) decreases with \(B\).

**Stopping-rule verdict.**
- **Proved exact theorem:** T1 (coverage/row-zero) gives \(H_{\min}(h)\ge h\rho(A)\ge h(\sqrt B-1)^2/4\) for all even \(A\ge2,h\ge1\), over any field; for \(h(B)\ge B^{1-o(1)}\), \(H_{\min}\ge B^{2-o(1)}\) (indeed \(\Omega(B^2)\) for \(h=B\)). T2 gives monotonicity \(L(h)\ge L(k)\) for \(h\ge k\) and superadditivity \(L(h_1+h_2)\ge L(h_1)+L(h_2)\).
- **Not proved / stop:** No nontrivial fixed-degree or sublinear-\(h\) \(\Omega(B^2)\) lower bound, no symbolic family extending the finite \(h=2,3\) ratios, and no \(h\)-variate theta product that beats coverage. Stop any general lower-bound claim for fixed \(h\) here; treat \(L(h)\approx c_hB^2\) for fixed \(h\ge2\) as a finite-data conjecture requiring new structural input (e.g. modular-form dimension/vanishing lower bounds or an explicit augmented-rank/minor construction). The literal growing-\(h\) answer is T1's trivial coverage theorem and should not be advertised as a short-shell obstruction beyond its exact scope.

---

## 5. Controls and artificial matrices

- **Trivial \(B=5\) (\(A=2\)), \(h=1,\dots,6\):** \(\rho=1\), \(\operatorname{rank}M=h\) at cutoff \(h-1\), zero-row dual support 1 at every \(h\), \(H_{\min}=h\), \(H_{\min}/B^2=h/25\to\infty\) as \(h\to\infty\) with \(B\) fixed. This shows why \(B\) must grow in the hypothesis: for fixed B, \(h\rho(A)\) eventually exceeds \(B^2\) purely because \(h\) grows, with zero structural content.
- **\(h=1\) controls:** \(B=17,37,101\) have \(H_{\min}=\rho(A)\) and support-1 zero-row duals; \(B=65,145,257\) exceed cover with telescoping chains of support \(3,5,15\). \(H_{\min}(1)/B^2\) decreases from \(0.04\) (\(B=5\)) to \(0.00206\) (\(B=257\)), so \(h=1\) alone is not quadratic.
- **Artificial C1 (tall full-rank target in span):** \(R=12,C=4\), \(M_1\) rows \((1,i,i^2,i^3)\), \(i=1,\dots,12\). \(\operatorname{rank}M=4=\operatorname{rank}[M\mid\mathbf1]\); all-ones is column 0, consistent with \(c=(1,0,0,0)\) at \(H=0\) despite \(R=12\gg C\). Ambient rank deficiency does not imply a dual.
- **Artificial C2 (tall, no zero row, easy dual):** \(R=12,C=4\), rows \((i,i^2,i^3,i^4)\), target ones. \(\operatorname{rank}M=4\), \(\operatorname{rank}[M\mid\mathbf1]=5\); exact dual at \(H=3\) has support 5, coefficients \((5,-10,10,-5,1)\), sum 1. A dual exists at small cutoff purely because \(1\notin\operatorname{col}(M)\), not because of row count.
- **Artificial C3 (zero-row singleton):** \(3\times2\) rows \((1,0),(0,0),(0,1)\); zero-row dual \(e_1\), sum 1.
- **Real truncated C4:** \(B=5,h=2,H=1\): zero-row dual support 1, ranks \(2/3\) at \(H=1\); \(B=17,h=2,H=9\): zero-row dual support 1, ranks \(10/11\), though a generic nullspace vector has support 3. These confirm easy duals at small \(H\) are coverage artifacts.

---

## 6. Cost accounting

Measured on the saved run (`c11_radial_lowerbound_output.txt`):

- **Total runtime:** 20.58 s, standard-library Python only, deterministic. Build \(0.021\) s; dual discovery + verification \(12.31\) s; weights discovery + verification \(3.71\) s; support-minimality exhaustive subset check for \(B=145,h=1\) \(3.57\) s; rest output/checks.
- **Modular discovery:** RREF of the augmented dual system over \(\mathbb F_p\) at \(p_1=1{,}000{,}000{,}007\) and successive 30-bit primes; cost \(O((H_{\min}+1)^2R)\) field operations per prime. Cases needed 2 primes except \(B=37,h=3\) (3 primes, 1.21 s) and \(B=101,h=2\) (8 primes, 10.94 s; 94-bit rational denominator, 111-bit max numerator). Weight solves used 2 primes except \(B=37,h=3\) (4 primes, 1.37 s).
- **Rational reconstruction:** continued fractions on CRT residues modulo \(\prod p_i\), bound \(\sqrt{m/2}\); exact verification of \(\lambda^TM=0\), \(\sum\lambda=1\), and \(Mc=1\) over \(\mathbb Z\) catches any failed reconstruction. Verification costs \(O(RH_{\min})\) integer multiplications with bit lengths shown in §2.
- **Storage:** all canonical dual vectors together require about \(62{,}725\) bits \(=7.66\) KiB at the chosen common-denominator integer representation. Separate storage: 18-bit denominator/91-support for \(B=65,h=2\), 94-bit/242-support for \(B=101,h=2\); full-label symmetric lifts would have supports up to \(36{,}400\) (\(B=17,h=4\)) but reduced orbit rows cut dimensions from \(B^h\) to \(R\) (e.g. \(101^2\mapsto351\), \(65^3\mapsto969\)).
- **Symbolic construction cost:** T1's coverage certificate \((t^*)^h\) has \(O(1)\) storage and costs \(O(h\rho)\) sparse shell checks; \(F_1^h\) has combinatorial support \(\binom{s+h-1}{h}\) for \(h=1\) dual support \(s\) (e.g. \(s=3,h=2\Rightarrow6\) terms; \(s=15\) grows quickly), and it is far from attaining \(H_{\min}\) for \(h\ge2\). No cheap symbolic formula for the dense exact \(h\ge2\) duals was found; direct dense rational elimination is unnecessary thanks to modular CRT. At larger \(B,h\) (e.g. \(B=65,h=3\) with \(R=969,H=477\) exact rational dual reconstruction in pure stdlib would be \(\sim\)10–20 s per prime and was deliberately not run; we rely on C9-3/C11-02's augmented \(478\times478\) minor mod \(p\) rank proof there and C9-3's \(B=257,h=2\) modular probe).

---

## 7. Reproducibility and file check

```text
python c11_radial_lowerbound_toy.py > c11_radial_lowerbound_output.txt
```

The script prints all 19 exact grid cells (ranks, dual support/denominator/numerators, first coefficient, weights, c_last identity), the sparse \(h=1\) orbit chains, all exact closure/product/coverage checks, artificial controls, scaling tables, cost table, assertion tally, and runtime. Saved run: **1168 PASS, 0 FAIL, 20.58 s**. Only the three named deliverables were created in `workspace`; no existing file was modified.

**Final scope statement.** The only proved asymptotic statement is the elementary coverage bound \(H_{\min}(h)\ge h(\sqrt B-1)^2/4\), which implies \(H\ge B^{2-o(1)}\) when \(h(B)\ge B^{1-o(1)}\) but is trivial row coverage. The non-trivial finite facts are the exact dual/weight certificates on the grid, the exact first-coefficient identity (1.4), and the closure/superadditivity laws (T2). Whether fixed \(h=2,3\) force \(\Omega(B^2)\) remains an open finite-data-supported conjecture, not a theorem.
