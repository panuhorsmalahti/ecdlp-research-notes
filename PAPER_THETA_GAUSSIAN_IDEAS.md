# Zhang \(L[1/2]\) preprint: theta / rational-weight / Gaussian-sum pipeline as tools for practical prime-field \(n^{1/3}\) ECDLP

**Date:** 16 December 2026  
**Paper:** Kaiyi Zhang, *Elliptic Curve Discrete Logarithms in \(L[1/2]\) Time*, preprint of 16 December 2026, extracted text `ec_dlog_sqrt12_full.txt`.  
**Project context:** `RESEARCH_LOG.md` Sec. 281; ordinary prime-field objective in `PRACTICAL_ALGORITHM_STATUS.md`, `CURRENT_BLOCKER_AND_REQUEST.md`, `SPLIT_ALGEBRA_NORM_M6_TOY.md`, `FOURIER_SPARSE_KSUM_AUDIT.md`, and the exhaustion summaries.

**Verdict in one paragraph.** Sections 5-9 contain several exact, reusable algebraic identities, but the complete evaluator is genuinely \(L[1/2]\): in the paper's bit-length parameter \(b=\log_2 q\) it has parameters \(a\sim\sqrt b\), \(d\sim\sqrt{b/\log b}\), base \(Y\asymp 2^{\sqrt{b\log b/12}}\), dense series degree \(K\gtrsim Y^2\), interpolation size \(N\lesssim D^*Y^2\), about \(D^*Y^4\) frequency tuples per node, and a lattice Gaussian dimension \(O(\sqrt b)\). For a 256-bit field this is an explicit upper-bound scale around \(2^{160}\)--\(2^{176}\) bit steps (before the unspecified \(D^*=2^{O(\sqrt b)}\) constants), versus \(2^{85.3}\) for \(n^{1/3}\) and \(2^{128}\) for rho. The reusable pieces are exact constraint/interpolation/finite-Fourier/lattice-Gaussian gadgets; none gives a polynomial or quasilinear evaluator for the split pair-sum zero-divisor test, arbitrary 6SUM, arbitrary factor-base relation generation, or coordinate-to-scalar extraction at cube-root scale. In particular, arbitrary factor-base membership tables retain full Fourier support (rank \(n\) in the worst case), so inserting them into Section 8-9 leaves at least full-FFT frequency work rather than \(B^2/B^3\) work. The best independent new probe is a small exact test of the **norm-shell rational weight compiler + damped Fourier table transform** described in Sec. 6 below; it is falsifiable on \(A=2,B=5,h=2,3\) and has a clear stopping rule.

No \(O(n^{1/3})\) or ECDLP algorithm is claimed here. The assessment is negative for the practical cube-root goal.

---

## 1. Notation and paper parameters

To avoid a symbol collision that matters:

* Our field size / group order is \(n\) (for a 256-bit curve, \(\log_2 n\approx256\)).
* Put \(b=\lceil\log_2 n\rceil\). The paper uses \(n_{\mathrm p}=3+\lceil\log_2 q\rceil=b+O(1)\) for the **bit length** of the field input. Its final bound is
  \[
  \log_2 T\le (\sqrt{12}+o(1))\sqrt{b\log_2 b},
  \qquad\text{i.e.}\qquad
  T\le L_q\!\left[\tfrac12,\sqrt{12}\right].
  \]
* The paper's net rank / number of columns is \(s\), its sphere digit count is \(a\), and its number of quotient factors is \(d\). Its global redundant **digit base** is \(B_\ast=A_{\mathrm{rad}}^2+1\), not a factor-base size. With \(\log_2 B_\ast\asymp\sqrt b\), \(B_\ast\) is already about \(2^{16}\) at 256 bits.
* For the cube-root comparison I write \(F=n^\beta\) for the factor-base size, \(N=F^2\) for the pair-sum list size, and keep \(B_\ast\) only for the paper's digit base.

The exact paper parameters (4.1), with \(n_{\mathrm p}=3+\lceil\log_2 q\rceil\), are
\[
a=\left\lceil\sqrt{n_{\mathrm p}}\right\rceil,\qquad
d=\left\lceil\sqrt{\frac{12n_{\mathrm p}}{\lceil\log_2 n_{\mathrm p}\rceil}}\right\rceil,\qquad
g=\left\lceil\frac ad\right\rceil,
\]
\[
A_{\mathrm{rad}}=2^{\lceil n_{\mathrm p}/(2a)\rceil},\qquad
B_\ast=A_{\mathrm{rad}}^2+1\ \text{(odd)},\qquad
Y=B_\ast^{\,g}.
\]
Thus \(\log_2 B_\ast=n_{\mathrm p}/a+O(1)=\sqrt{n_{\mathrm p}}+O(1)\), \(gd\le a+d\), \(Y^d\ge B_\ast^a>2n_{\mathrm p}\), and \(\log_2 Y\asymp\sqrt{n_{\mathrm p}\log_2 n_{\mathrm p}/12}\). At \(b=256\) (using \(n_{\mathrm p}=256\) in the rule; \(n_{\mathrm p}=259\) only changes \(a\) from 16 to 17):

| quantity | value / scale at 256-bit field |
|---|---:|
| \(a\) | \(16\) |
| \(d\) | \(20\) |
| \(g\) | \(1\) |
| \(A_{\mathrm{rad}}\) | \(256\) |
| \(B_\ast=A_{\mathrm{rad}}^2+1\) | \(65537=2^{16}+1\) |
| \(Y=B_\ast^g\) | \(65537\), \(\log_2Y=16.00002\) |
| \(s=\text{net rank}\) | \(O(a+gd)=O(36)\); all bounds use \(D^*=2^{O(\sqrt b)}\) |
| sphere digit variables | \(k_0\le a=16\), total expansion variables \(O(a+gd)=O(36)\) |
| dense series degree \(K\), node count \(N\) | \(K,N\le D^*Y^2\sim D^*2^{32}\) |
| branch count | \(\le2^s=2^{O(\sqrt b)}=D^*\) |
| slope/sign choices | \(\le(2g+4)^d=6^{20}\approx2^{51.7}\), absorbed in \(D^*\) |
| low-level weight tables | \(H_h=\lfloor h(4B_\ast)^2/12\rfloor=5\,726\,797\,825\,h\) entries |
| frequency tuples per node | \(\le D^*Y^4\sim D^*2^{64}\) |
| unrestricted Gaussian dimension | \(r=O(s+d\log\log(n_{\mathrm p}+4))=O(\sqrt b)\) |
| exact bound terms | \(D^*(Y^{10}+Y^6n_{\mathrm p}^{d/2})\): \(\log_2(Y^{10})=160.0\), \(\log_2(Y^6n_{\mathrm p}^{d/2})=176.0\) before \(\log_2D^*\) |

The continuous asymptotic cost is cleaner. If \(d\sim\alpha\sqrt{b/\log_2 b}\), then \(\log_2Y\asymp b/d=\sqrt{b\log_2 b}/\alpha=X_b/\alpha\), and (10.5) gives
\[
\limsup\frac{\log_2T}{X_b}
\le
\max\left\{\frac{10}{\alpha},\ \frac{6}{\alpha}+\frac{\alpha}{2}\right\},
\qquad
\alpha=\sqrt{12}\ \Longrightarrow\ \sqrt{12}.
\]
The paper explicitly states that the bound does not predict a practical crossover and that its explicit constant has no end-to-end formal verification (the separate Lean theorem is for a different algorithm with an unspecified constant). The numbers above are upper-bound scales, not a claim about a tuned implementation.

---

## 2. Mathematical outline of the pipeline

### 2.1 Elliptic-net supported weight and the sphere query (Sections 3-4)

For affine points \(R_1,\dots,R_s\) and \(R_v=\sum_j[v_j]R_j\), the rank-\(s\) elliptic net \(W_v\) satisfies \(W_v=0\iff R_v=O\) on the smooth open set (Lemma 3.1). Fixing a column \(e=e_1\), write \(X_v=x_1W_{2v}-W_{v+e}W_{v-e}\). The regularized multiplication quotient
\[
C_{b,v}=\sum_{j=0}^{(b^2-1)/2}c_jX_v^j(W_{2v})^{(b^2-1)/2-j}
\]
satisfies \(W_{bv}=W_vC_{b,v}\) and, at a zero of \(W_v\), \(C_{b,v}=bX_v^{(b^2-1)/2}\ne0\) (3.6)-(3.7). Hence no division by a vanishing net is needed.

For an odd annihilator \(M\) of the points and a chain \(0=A_0<\cdots<A_t=M\) with odd differences \(b_j\),
\[
\Omega(v)=\sum_{j<t}C_{b_j,v}W_{(A_{j+1}+A_j)v+2e}
 \prod_{\substack{0\le h\le t\\ h\ne j,j+1}}W_{2A_hv+e}
\]
equals \(C_{M,v}W_{Mv+2e}\prod_{h=1}^{t-1}W_{2A_hv+e}\) (Proposition 3.2), which is nonzero exactly when \(R_v=O\).

The search is then over balanced base-\(B_\ast\) digit vectors
\[
i=C+\operatorname{val}(x),\qquad
\operatorname{val}(x)=\sum_{j=0}^{k_0-1}B_\ast^jx_j,\qquad
x\in\mathbb Z^{k_0},\quad \|x\|^2=J\le J_*=\frac{a(B_\ast-1)^2}{4},
\]
with \(k_0\le a\). Lemma 4.1 proves that the balanced expansion is the unique shortest representation on its sphere up to norm gap at least 2; varying the center \(C\) and radius \(J\) isolates one solution at a time. Each query expands to a sum (4.6) of \(D^*\) terms of the form
\[
\sum_{\|x\|^2=J}\;
 \prod_{\mu=1}^{h_0}W_{v_\mu(x)}
 \prod_{\nu=1}^{h_1}C_{b_\nu,w_\nu(x)}
 \prod_{\rho}c_\rho^{Q_\rho(x)},
\tag{2.1}
\]
where \(h_0\le4d-1\), \(h_1\le d\), \(b_\nu\le Y\) are positive odd, the \(Q_\rho\in\mathbb Z[x]\) have degree at most two, and the index norms satisfy \(H_W\lesssim YD^*\), \(H_C\lesssim D^*\). The rest of the paper evaluates (2.1).

### 2.2 Common degeneration to a nodal cubic and Tate/theta expansion (Section 5)

All points and curve coefficients move in one parameter \(S\). Choose \(u_j\in k^\times\), avoiding \(\pm1\) and pairwise inverse coincidences, and put
\[
\xi_j=\frac{u_j}{(1-u_j)^2},\qquad
\eta_j=\frac{u_j^2}{(1-u_j)^3},
\]
\[
a_1(S)=1+(a_1-1)S,\quad a_i(S)=a_iS\ (i=2,3,4),\quad
a_6(S)=S+(a_6-1)S^2,\quad x_j(S)=\xi_j+(x_j-\xi_j)S.
\tag{2.2}
\]
At \(S=0\) the curve is the nodal cubic \(y^2+xy=x^3\), with two ordinates \(\eta_j,-\xi_j-\eta_j\) over \(\xi_j\). The discriminant is \(-S+O(S^2)\), and \(D(0)D(1)\ne0\).

Clear all net denominators in (2.1) by multiplying by \(D(S)^{e_0}\), where
\[
e_0=h_0H_W^2+(H_C+2)^2\sum_{\nu=1}^{h_1}b_\nu^2.
\tag{2.3}
\]
In the free module over the squarefree monomials in the ordinates \(Y_i\), the cleared sum is \(G(S)=\sum_I F_I(S)\prod_{i\in I}y_i\), with desired value \(G(1)/D(1)^{e_0}\). One may choose \(K\) with
\[
K\ge\max\{4Y^2,\;128s^2(e_0+1)\},\qquad K\le Y^2D^*,\qquad \deg G\le K.
\tag{2.4}
\]
On each formal branch \(\epsilon\in\{\pm1\}^s\) at the node, \(Y_i^{\epsilon_i}(S)\), define
\[
\mathcal W_\epsilon(S)=D(S)^{e_0}
 \prod_{i=1}^s\frac{y_i-Y_i^{-\epsilon_i}(S)}{Y_i^{\epsilon_i}(S)-Y_i^{-\epsilon_i}(S)}.
\]
Two-point interpolation in every ordinate gives \(G=\sum_{\epsilon\in\{\pm1\}^s}\mathcal W_\epsilon H_\epsilon\), where \(H_\epsilon\) is the uncleared branch sum. Thus it suffices to compute \(2^s\) branch sums modulo \(S^{K+1}\).

On the Tate curve \(Y^2+XY=X^3+A_4(t)X+A_6(t)\) with
\[
A_4=-5S^3,\qquad A_6=-\frac{5S^3+7S^5}{12},
\]
the change of variables \(x=\gamma^2X+r,\ y=\gamma^3Y+w\gamma^2X+z\) has a unique formal solution in \(k[[S]]\), with \(t(S)=-S+O(S^2)\). The standard Tate coordinates are
\[
X(U,t)=\frac{U}{(1-U)^2}+\sum_{a,k\ge1}kt^{ak}(U^k+U^{-k}-2),
\]
\[
Y(U,t)=\frac{U^2}{(1-U)^3}+\sum_{a,k\ge1}t^{ak}
 \left(\binom{k}{2}U^k-\binom{k+1}{2}U^{-k}+k\right).
\]
Set \(T_l=l(l-1)/2\) for all \(l\in\mathbb Z\),
\[
\Theta(Z,t)=\sum_{l\in\mathbb Z}(-1)^lt^{T_l}Z^l,
\qquad
\Lambda(t)=\prod_{a\ge1}(1-t^a)^3,
\qquad
H_b(Z,t)=\frac{\Theta(Z^b,t)}{\Theta(Z,t)}.
\tag{2.5}
\]
Jacobi's triple product gives
\[
\Theta(Z,t)=(1-Z)\prod_{a\ge1}(1-t^a)(1-t^aZ)(1-t^a/Z),
\]
so \(\Theta\) is the sigma function up to a quadratic exponential, and the quadratic exponential cancels in the net normalization. The exact identities (5.6)-(5.7) are
\[
W_v=(\gamma\Lambda)^{D_v-1}\prod_j U_j^{T_{v_j}}(G_v^*)^{-1}\Theta(Z_v^*,t),
\tag{2.6}
\]
\[
C_{b,v}=(\gamma\Lambda)^{(b^2-1)D_v}
 \prod_j U_j^{T_{bv_j}-T_{v_j}}(G_v^*)^{1-b^2}H_b(Z_v^*,t),
\tag{2.7}
\]
with
\[
Z_v^*=\prod_j U_j^{v_j},\qquad
G_v^*=\prod_j\Theta(U_j,t)^{A_j(v)}\prod_{i<j}\Theta(U_iU_j,t)^{v_iv_j},
\qquad
A_j(v)=2v_j^2-v_j\sum_i v_i.
\]
**Why quadratic exponents appear:** each theta factor \(\Theta(\prod U_j^{c_j},t)\) is a sum over one integer \(l\) of \((-1)^lt^{T_l}\) times a Laurent monomial in the units \(U_j\) with exponent linear in \(l\) and in the column index vector \(v\). Products of these factors sum over integer indices; the total \(t\)-exponent is a sum of triangular numbers of linear forms plus a linear form, hence an integer-valued quadratic polynomial plus a linear term. The unit powers have exponents linear or quadratic in the summation variables. Every base is a unit along the branch.

For a quotient, analytic continuation gives the regular signed-difference expansion (5.8)-(5.9):
\[
\Lambda(t)H_b(Z,t)
=
\sum_{l,\nu,k\in\mathbb Z}(-1)^{l+\nu}\chi(\nu,k)\,
t^{\,T_l+T_{\nu+1}+\nu k}Z^{bl+k},
\qquad
\chi(\nu,k)=\mathbf 1_{\nu\ge0}-\mathbf 1_{k<0}.
\tag{2.8}
\]
For \(\nu=0\), pair \((l,k)\leftrightarrow(1-l,k+b(2l-1))\) whenever both geometric indices are nonnegative; the exponents and Laurent index are unchanged and the signs opposite. The remaining paired \(\nu=0\) part has \(l=-j,\ j\ge0,\ 0\le k<b(2j+1)\), so every coefficient is finite. Thus each quotient costs one bilinear quadratic term \(\nu k\) and one signed half-line difference.

### 2.3 Rational identity, slope/cone split, and one quadratic test per level (Section 6)

A geometric exponent \(k\) in (2.8) can be of size \(Y^2D^*\). Expanding ordinary base-\(B_\ast\) digits would impose one constraint per coordinate per place. The paper replaces all coordinate-wise residue constraints at a level by one norm test using a universal rational weight identity.

**Lemma 6.1 (common weights).** Let \(A\ge2\) be even, \(B_\star=A^2+1\), \(N_0=4B_\star\), \(h\ge1\), and for \(z\in(\mathbb Z/B_\star\mathbb Z)^h\) define
\[
R(v,w)=\|v\|^2+\|w\|^2,\qquad
a_j(z)=\#\{(v,w)\in\mathbb Z^{2h}:v+Aw\equiv z\pmod {B_\star},\ R(v,w)=j\}.
\]
Put \(H_h=\lfloor hN_0^2/12\rfloor\). There exist rational numbers \(c_0,\dots,c_{H_h}\), independent of \(z\), such that
\[
\sum_{j=0}^{H_h}c_j\,a_j(z)=1\qquad\text{for every }z\in(\mathbb Z/B_\star\mathbb Z)^h.
\tag{2.9}
\]
They can be found in \((B_\star+h)^{O(1)}\) bit operations, with a common denominator of polynomial bit length.

The proof is a theta/modular-form argument: the lattice \(L_B\) with basis \((B_\star,0),(-A,1)\) has Gram matrix \(2B_\star\begin{pmatrix}B_\star&-A\\-A&1\end{pmatrix}\) and discriminant \(4B_\star^2\); the theta series \(\theta_\delta(\tau)=\sum_{x\in L+\delta}e(\tau Q_L(x))\) have coefficients \(a_j(z)\), and their Weil representation under \(T,S_0\in\mathrm{SL}_2(\mathbb Z)\) shows that vanishing of a linear combination through order \(H_h\) forces the whole nonzero theta series to vanish. A functional sending every truncated vector to 1 is therefore well defined; extending it to all vectors gives (2.9). The construction uses multiplication in \(\mathbb Q[X]/(X^{H_h+1})\), \(B_\star\) maps per level, and exact rational elimination.

Example 6.2 of the paper is \(A=2,B_\star=5,h=2,H_2=66\):
\[
c_0=1,\qquad c_2=-15,\qquad c_{66}=\frac13,
\]
with \((a_0,a_2,a_{66})=(1,0,0)\) on the zero label and \((0,1,48)\) on every other label. This example already works modulo 3 after clearing denominators, which motivates Section 7.

An immediate consequence of (2.9), useful as a standalone gadget, is the following **norm-shell transform**: for every function \(F:(\mathbb Z/B_\star\mathbb Z)^h\to\mathbb C\),
\[
\sum_{z\in(\mathbb Z/B_\star\mathbb Z)^h}F(z)
=
\sum_{\substack{v,w\in\mathbb Z^h\\ \|v\|^2+\|w\|^2\le H_h}}
c_{\|v\|^2+\|w\|^2}\,
F(v+Aw\bmod B_\star).
\tag{2.10}
\]
That is, a sum over all residues is replaced by a weighted sum over \(2h\) redundant integer digits with a **single quadratic norm bound** \(R(v,w)\le H_h\). The weights depend only on \(R\). This is a compression of a residue constraint into a quadratic test, but it does not by itself reduce the number of terms; its use in the paper is to make the resulting sum amenable to Gaussian damping and lattice summation.

**Slope/cone split.** In (2.8) put \(E_l=T_l+T_{\nu+1}+\nu k\) and \(w=bl+k\). With
\[
H_0=\mathbf 1_{\nu\ge0},\qquad
H_\lambda=\mathbf 1_{\,2\nu\ge\lambda(2k+1)}\ (0<\lambda<\infty),\qquad
H_\infty=\mathbf 1_{k<0},
\]
and \(\lambda_j=B_\ast^{2j}/(4K)\),
\[
\chi=(H_0-H_{\lambda_0})
 +\sum_{j=0}^{g-1}(H_{\lambda_j}-H_{\lambda_{j+1}})
 +(H_{\lambda_g}-H_\infty).
\tag{2.11}
\]
Each difference is nonzero only where its sign agrees with \(\chi\); on its support the exponent is nonnegative and the coordinates have mixed-radix bounds. For terms of order at most \(K\):

| piece | coordinates | numbers of levels |
|---|---|---|
| ordinary theta | \(l\) | \(g\) |
| first difference, \(\nu=0\) | \(L=2l-1,\ w\) | \(g,\,2g\) |
| middle difference \(j\) | \(l,\nu,k\) | \(g,\,j,\,2g-j\) |
| last difference | \(l,\nu,k\) | \(g,\,g,\,g\) |

In particular \(|\nu|\lesssim B_\ast^{j+1/2}\), \(|k|\lesssim1+2K/B_\ast^j\), \(|l|\lesssim1+\sqrt{2K}\); a finite slope inequality has a polynomial-bit-length affine left side. There are at most \((2g+4)^d\) slope/sign choices, absorbed in \(D^*\).

**One ball at the top.** Every coordinate \(y\) with \(m_y\) levels is written
\[
y=\sum_{j<m_y}B_\ast^j(v_{yj}+A_{\mathrm{rad}}w_{yj})+B_\ast^{m_y}z_y.
\tag{2.12}
\]
At each level \(j\), collect all active coordinates into one group of size \(h_j\), impose the single quadratic bound \(R_j\le H_{h_j}\), and multiply by the weight \(c_{R_j}\) of (2.9). The digit induction shows that for every required output the total representation weight is exactly 1. The top integer variables \(z_y\) are removed from the box by one quadratic constraint \(\sum_y z_y^2\le V_*\). Oddness of \(L\) in the first difference is handled by a bijective parity substitution. The resulting number of integer variables is \(O(a+gd)=O(\sqrt b)\); each completely separated term carries at most \(d\) affine intervals, with largest interval length \(\log_2(2L)=O(X_b)\). Lemma 6.3 proves exact agreement modulo \(t^{K+1}\) after clearing denominators by a positive integer \(D_w\).

### 2.4 Interpolation before division by a common denominator (Section 7)

The weights \(c_j\) are rational and their denominator may be divisible by \(p\). The paper separates the weights into \(D_w=p^eD'\), \(p\nmid D'\), and sets
\[
M_0=p^{e+1},\qquad R=(\mathbb Z/M_0\mathbb Z)[t_0]/(\widetilde f),
\tag{2.13}
\]
where \(\widetilde f\) is the monic lift of the input polynomial \(f\). Every element of \(R\) whose residue is nonzero is a unit; if \(ab\equiv1\pmod p\), its inverse modulo \(p^{e+1}\) is \(b\sum_{j=0}^{e}(1-ab)^j\). All unit bases in (2.6)-(2.8) are lifted **once and shared** across all redundant representations and both sides of every signed difference. Let \(H_{\mathrm{can}}\) be the truncated sum formed with common lifts. Then over \(R\),
\[
D_w H_{\mathrm{can}}\equiv
 \text{(sum with cleared weights and redundant digits)}
 \pmod{t^{K+1}}.
\tag{2.14}
\]

To evaluate the separated sums without negative powers of the formal variable, collect all integer variables into \(z\). Each variable can be bounded by \(C\le D^*\) using only the quadratic constraints. Powers of unit bases are integer-valued polynomials of total degree at most two in \(z\), so they are expanded in the integral basis
\[
1,\quad z_i,\quad \binom{z_i}{2},\quad z_i z_j\ \ (i<j).
\tag{2.15}
\]
For a factor \(V^{aP(z)}\), let \(U=[V^a]_K\) and \(U'=[V^{-a}]_K\) be the degree-\(\le K\) representatives in \(R[t]/(t^{K+1})\), and put \(J_0=C^2+1\). As ordinary polynomials over \(R\),
\[
U(t)^{P(z)+J_0}\,U'(t)^{J_0}
\tag{2.16}
\]
agrees with \(V^{aP(z)}\) through degree \(K\), because \(UU'\equiv1\pmod{t^{K+1}}\). Both exponents are strictly positive, their sum is at most \(3J_0\), and no inverse of a potentially nonunit node value is used. If \(r_0\) is the number of shifted pairs and \(E_*\) bounds the monomial exponents, the resulting polynomial in \(t\) has degree less than
\[
N=1+E_*+3Kr_0J_0\le Y^2D^*.
\tag{2.17}
\]

Choose \(N\) distinct nonzero nodes \(\lambda\in k^\times\) and lift them to \(R\). Expand the signed differences at each node; a point off the intended support cancels between the two sides **at the node**, before any negative monomial exponent is interpreted. Section 8 computes each separated node value exactly in \(R\). Lagrange interpolation in \(R[t]\) then recovers the degree-\(<N\) polynomial, hence its coefficients of degrees \(0,\dots,K\). For each coordinate choose its representative in \([0,M_0)\), divide the integer by \(p^e\), reduce modulo \(p\), and multiply by \((D'\!\!\mod p)^{-1}\). This is well defined because changing the representative by \(p^{e+1}\) changes the quotient by \(p\). It recovers \(H_{\mathrm{can}}\bmod p\) without ever inverting \(p\). Finally substitute \(t(S)\), sum over branches and groups, multiply by the branch factors \(\mathcal W_\epsilon\), evaluate at \(S=1\), and divide by \(D(1)^{e_0}\).

### 2.5 From a scalar node value to integer sums and damped Gaussian sums (Section 8)

At one node, after expanding signs, every summand has the form (10.1), schematically
\[
\sum_{z\in\mathbb Z^s}(-1)^{\sigma(z)}
 \prod_i a_{i,J_i(z)}
 \prod_\nu\mathbf 1_{I_\nu}(p_\nu(z))
 \prod_j b_j^{\,P_j(z)+J_0}(b_j')^{J_0},
\tag{2.18}
\]
where \(J_i\) are nonnegative integer-valued quadratic (or lower-degree) functions, \(J_i(z)\le m_i\), \(p_\nu\) are integral affine, the \(I_\nu\) are finite integer intervals, and the total positive exponent is bounded by \(W\le3J_0r\le D^*\).

**Exact integer reconstruction.** Represent each nonzero base as an ordinary polynomial over \(\mathbb Z\) of degree \(<m_{\mathrm{ext}}\) (the extension degree; \(m_{\mathrm{ext}}=1\) over a prime field) using coordinates in \([0,M_0)\). The sum of products is an integer polynomial \(\mathcal Z\) satisfying
\[
\deg\mathcal Z\le D_Z=(m_{\mathrm{ext}}-1)W,\qquad
\|\mathcal Z\|_1\le U_Z=(2C+1)^s M_0^h\,(m_{\mathrm{ext}}M_0)^W.
\tag{2.19}
\]
Choose odd auxiliary primes \(\ell>D_Z+\max_j\deg V_j+2\) that do not kill a representative base, with product exceeding \(2U_Z\). At each prime choose a primitive root \(\rho\) and a power table; each base value is \(\rho^{e}\), and all exponents, including the sign contribution \((\ell-1)\sigma(z)/2\), combine into a single integer-valued quadratic \(P(z)\bmod(\ell-1)\). The exact answer modulo \(\ell\) is then the integer
\[
\sum_{z\in\mathbb Z^s}
 f^{P(z)\bmod(\ell-1)}
 \prod_{\nu}\mathbf 1_{I_\nu}(p_\nu(z))
 \prod_{i=1}^h a_{i,J_i(z)}\,\mathbf 1_{J_i(z)\le m_i},
\qquad f:=\rho\ \text{(least nonnegative representative)},
\tag{2.20}
\]
of bit length \(O(s\log\ell+h\log\ell)\) and at most \(\log_2((2C+1)^s\ell^{h+1})+1\) bits. Approximating each prime residue to absolute error \(<1/4\) and rounding recovers exact integers modulo \(\ell\); signed CRT recovers every coefficient of \(\mathcal Z\), then reduction modulo \(M_0\) and \(\widetilde f\) recovers the node value in \(R\). No large lifted modulus is ever used as an analytic precision request.

**Damped congruences.** To evaluate (2.20) without enumerating the finite support, take a general sum with nonnegative quadratic \(J_i\) and tables \(a_{i,j}\),
\[
V(z)=\sum_{i=1}^h\frac{J_i(z)}{m_i+1},\qquad
\sum_{z\in\mathbb Z^s}e^{-\pi(G_0(z)+V(z)/2)}\le B_*.
\tag{2.21}
\]
Assume the quadratic part of \(G_0+V/2\) is positive definite. Choose precision \(P_f=P_0+\lceil\log_2B_*\rceil+h\lceil\log_2A_*\rceil+12\) and
\[
L_i'=8h(m_i+1).
\]
Replace the truncated table by the **exact damped congruence identity**
\[
a_{i,J_i}\mathbf 1_{J_i\le m_i}
=
e^{-\pi P_fJ_i/(m_i+1)}
\sum_{j=0}^{m_i}a_{i,j}e^{\pi P_fj/(m_i+1)}
 \mathbf 1_{J_i\equiv j\pmod{L_i'}}.
\tag{2.22}
\]
Inside \(J_i\le m_i\) this is exact. Outside the constraint, a nonzero product of congruences forces \(J_i\ge m_i+1+L_i'\), hence \(V\ge8h\); the added tail has absolute mass at most
\[
B_*A_*^h\exp(\pi P_fh-4\pi P_fh)<2^{-P_0-5}.
\tag{2.23}
\]
Now expand each congruence modulo \(L_i'\) and the periodic function \(f^{P(z)}\) modulo \(\ell-1\) by finite Fourier inversion. The congruence indicator becomes a finite frequency sum with quadratic phase \(b_iJ_i/L_i'\); the frequency-dependent table weights live outside the sum. For each frequency tuple the remaining sum is
\[
\sum_{z\in\mathbb Z^s}
 e^{-\pi G(z)}e(Q(z))
 \prod_{i=1}^{d'}\mathbf 1_{[a_i,a_i+L_i)}(p_i(z)),
\tag{2.24}
\]
where \(G=G_0+P_fV\) has positive-definite quadratic part, \(Q\) is rational quadratic, \(d'\le d\), and \(\log_2(2\max_iL_i)=O(X_b)\). There are
\[
N_f=\prod_i L_i'\le D^*Y^4
\tag{2.25}
\]
frequency tuples per node (including the \(\ell-1\) frequencies and the low-level table periods; scalar/top tables are absorbed in \(D^*\)). All frequency data, radii and precision requests have bit length polynomial in \(n_{\mathrm p}\); the large lifted modulus is gone. Important structural point: the precision sits in the Gaussian damping \(P_f\), while the congruence periods \(L_i'\) are fixed independently of \(P_f\), so increasing precision does not increase the number of frequencies.

### 2.6 Joint interval evaluation and the lattice Gaussian routine (Section 9 and Appendix A)

**Theorem 9.1 (interval sum).** For integer half-open intervals in (2.24), with positive-definite quadratic part of \(G\), \(Q\) rational quadratic, \(p_i\) integral affine, \(\min_{\mathbb R^s}G\ge -b\), and \(\sum_z e^{-\pi G(z)}\le2^b\), if the input length and \(M,b\) are polynomial in the paper's bit length \(n_{\mathrm p}\), the sum can be evaluated to absolute error \(2^{-M}\) in bit time
\[
2^{O(s+d\log\log(n_{\mathrm p}+4))}
 \bigl(1+\log_2(2L)+\log_2(n_{\mathrm p}+2)\bigr)^d
 n_{\mathrm p}^{O(1)}
\tag{2.26}
\]
and working bits
\[
2^{O(s+d\log\log(n_{\mathrm p}+4))}\,n_{\mathrm p}^{O(1)}.
\tag{2.27}
\]
The only unrestricted lattice routine is Theorem A.1 below.

The proof has four exact mechanisms.

1. **Smoothed intervals at dyadic scales.** Let \(\Phi(x)=\int_{-\infty}^x e^{-\pi v^2}dv\), \(F(x)=\Phi(x)-1/2\). For interval \([a,a+L)\), set \(\sigma_j=L/2^j\), \(\beta=a-1/2\),
   \[
   E_\sigma(u)=\Phi\!\left(\frac{u-\beta}{\sigma}\right)
            -\Phi\!\left(\frac{u-\beta-L}{\sigma}\right).
   \]
   With \(J_i=\lceil\log_2(2A_0L_i)\rceil\) one has the telescoping sum
   \[
   E_{\sigma_0}+\sum_{j=1}^{J_i}(E_{\sigma_j}-E_{2\sigma_j}),
   \]
   whose last-scale error at any integer is at most \(e^{-\pi A_0^2}\). Expanding the product yields at most
   \[
   N_G=\prod_{i=1}^d(1+2J_i)
   \le[O(1+\log_2(2L)+\log_2(n_{\mathrm p}+2))]^d
   \tag{2.28}
   \]
   groups. Each endpoint difference is \(f_i(x_i)=F(x_i)-F(y_i)\), with \(x_i=(p_i(z)-e_i)/\sigma_j\) and \(y_i=x_i-1\) or \(x_i/2\), and satisfies
   \[
   |f_i(x)|\le2^5e^{-\pi x^2/4}.
   \tag{2.29}
   \]
2. **Shared damping extrapolation.** For one group introduce one complex parameter
   \[
   H(\varepsilon)=\sum_z e^{-\pi G(z)}e(Q(z))
     \prod_i e^{-\pi\varepsilon x_i^2}f_i(x_i).
   \]
   It is analytic for \(\operatorname{Re}\varepsilon>-1/8\) and bounded there by \(2^{b+5d}\). \(H(0)\) is recovered by Lagrange interpolation from \(\varepsilon_j=2+j/(64l_0)\), \(0\le j\le l_0\), where \(l_0=1024\Lambda_0\) and \(\Lambda_0=M+b+5d+\log_2N_G+32\). On the Cauchy circle centered at 2 of radius \(2+1/16\), the ratio of distances is at most \(129/131\), giving error
   \[
   33\cdot 2^{b+5d}(129/131)^{l_0+1}<2^{-10\Lambda_0}.
   \tag{2.30}
   \]
3. **Half-integer Fourier representation of endpoint differences.** For \(2\le\epsilon\le2+1/64\), \(R=P+b+20d+32\), \(D=8R\), \(J=DR\), \(r_j=2j+1\),
   \[
   F(x,y)=\sum_{j=-J}^{J-1}
     e^{-\pi r_j^2/(4D^2)}
     \frac{e(r_jx/(2D))-e(r_jy/(2D))}{\pi i r_j}
   \tag{2.31}
   \]
   approximates \(F(x)-F(y)\) uniformly after multiplication by \(e^{-\pi\epsilon x^2}\):
   \[
   \left|e^{-\pi\epsilon x^2}\bigl(F(x,y)-F(x)+F(y)\bigr)\right|<2^{-2R}.
   \tag{2.32}
   \]
   This is Poisson summation for half-integer frequencies. The damped approximant has modulus at most 2, so replacing all \(d\) factors costs less than \(2^{-P-6}\).
4. **Removing every reciprocal by one interpolation in \(t\).** Enumerating \((2J)^d\) frequency vectors would be too expensive. Replace each \(1/(\pi ir)\) by the analytic function
   \[
   A(t,r)=\frac{t}{e(rt/2)-1},\qquad A(0,r)=\frac{1}{\pi ir}
   \]
   (the value at \(t=0\) is the removable limit). Interpolate in \(t\) at \(l_1=8(P+\lceil\log_2B_2\rceil+32)\) nodes \(t_j=1/P_j\) with \(P_j=A_1+j\), \(A_1=64J+4l_1\), and Cauchy error \(2B_2(5/9)^{l_1+1}<2^{-P-6}\). For odd \(r\) and \(P'\) a node denominator,
   \[
   A(1/P',r)=-\frac{1}{2P'}\sum_{k=0}^{P'-1}e\!\left(\frac{rk}{2P'}\right)
   \tag{2.33}
   \]
   because the geometric ratio has \(P'\)-th power \(-1\). Expanding each endpoint difference into its half-integer Fourier sum and replacing every reciprocal by (2.33) leaves, for each choice \(X_i=x_i\) or \(y_i\), up to sign and \((2P')^{-d}\),
   \[
   \sum_{\substack{z\in\mathbb Z^s\\ -J\le j_i<J\\0\le k_i<P'}}
   \exp\!\left(-\pi\left[
     G(z)+\epsilon\sum_i x_i(z)^2+
     \sum_i\frac{(2j_i+1)^2}{4D^2}\right]\right)
   \cdot e\!\left(Q(z)+\sum_i\frac{(2j_i+1)X_i(z)}{2D}
     +\sum_i\frac{(2j_i+1)k_i}{2P'}\right),
   \tag{2.34}
   \]
   where \(X_i=x_i\) or \(y_i\). The phase is quadratic. This is an unrestricted Gaussian quadratic-phase sum in \(s\) variables plus \(d\) bounded frequency variables \(j_i\) and \(d\) periodic variables \(k_i\) (with polynomial-size ranges). Lemma 9.2 below folds the boxes into unrestricted lattice variables.

**Lemma 9.2 (short boxes).** For a box \(x\in\mathbb Z^m\) with endpoints of absolute value at most \(B_0=n_{\mathrm p}^{O(1)}\), the sum
\[
\sum_{x\in\text{box}}\sum_{z\in\mathbb Z^s}
 e^{-\pi(G_0(z)+G_1(x))}e(Q_0(z,x))
\]
with \(G_0\) positive definite, \(G_1\) a nonnegative sum of affine squares, and \(Q_0\) rational quadratic, can be evaluated to the same precision in time and space
\[
2^{O(s+m\log\log(n_{\mathrm p}+4))}n_{\mathrm p}^{O(1)}.
\tag{2.35}
\]
Its proof writes box indicators as differences of translated half-lines and inserts the common-weight identity (2.9) recursively at scales \(T=A^2+1\), \(A\ge W^{1/5}\), reducing the half-line bound \(W\) to \(W'\le41W^{3/5}\) per step. After \(\ell=O(\log\log B_0)\) steps \(W_\ell=O(1)\), and one enumerates the final \(u\in\mathbb Z_{\ge0}^m\) with \(\|u\|\le\sqrt mW_\ell\); there are at most \(e^{\pi m}\sum_u e^{-\pi\|u\|^2/W_\ell^2}\le[e^\pi(1+W_\ell)]^m\) choices, i.e. \(2^{O(m\log\log B_0)}\), each producing an unrestricted Gaussian call. Thus the extra variables \(j_i,k_i\) cost only the factor \(2^{O(d\log\log(n_{\mathrm p}+4))}\) in the dimension \(r=O(s+d\log\log(n_{\mathrm p}+4))\).

**Theorem A.1 (unrestricted lattice Gaussian).** Let \(A\) be rational symmetric positive definite of size \(r\), \(a\in\mathbb Q^r\), \(Q\) rational of degree at most two, and let the input have total bit length \(\mathcal N\). Then
\[
\sum_{z\in\mathbb Z^r}e^{-\pi\|z-a\|_A^2}e(Q(z))
\tag{2.36}
\]
can be approximated to complex absolute error \(2^{-P}\) deterministically in bit time and space
\[
2^{O(r)}(\mathcal N+P)^{O(1)}.
\tag{2.37}
\]
Completing the square handles any positive-definite rational Gaussian with real minimum at least \(-b\) by adding \(b\) to \(\mathcal N+P\).

The routine has three exact ingredients.

* **Doubling for linear phases.** For \(x\in F\mathbb Z^r+c\) and \(\Lambda=F\mathbb Z^r\), with \(h\in\{0,c\}\), \(a\in\{0,1\}^r\), translates \(S_{h,a}=\Lambda+h+Fa/2\), and closest-point distances \(d_{h,a}=\min_{x\in S_{h,a}}\|x\|_G^2\), define \(M_\tau(h,a)\) and \(Z_\tau(h,a)\) by summing \(e^{-\pi\tau(\|x\|_G^2-d_{h,a})}\) (and its phase-free/ phased version). Splitting pairs \((x,y)\) by \(u=(x+y)/2\), \(v=(x-y)/2\), so bitwise parities \(b\) combine, gives
  \[
  M_\tau(h,a)^2=\sum_{b\in\{0,1\}^r}w_b\,M_{2\tau}(h,a\oplus b)M_{2\tau}(0,b),
  \tag{2.38}
  \]
  \[
  M_\tau(h,a)Z_\tau(h,a)=\sum_{b\in\{0,1\}^r}w_b\,
   Z_{2\tau}(h,a\oplus b)Z_{2\tau}(0,b),
  \tag{2.39}
  \]
  where \(w_b=\exp(-2\pi\tau(d_{h,a\oplus b}+d_{0,b}-d_{h,a}))\le1\) by the parallelogram identity. The real square root denominator \(M_\tau\ge1\) prevents division by near-zero complex cancellations. Starting at \(\tau=2^J\) large enough that only minimal shells survive, (2.38)-(2.39) compute the table at \(\tau=1\).
* **Closest vectors and Voronoi preprocessing in \(2^{O(r)}\) queries.** Keep one shortest vector in each nonzero class of \(L_0/2L_0\) modulo sign. Those inequalities test membership in the Voronoi cell of \(0\) for any lattice length; a closest-vector descent subtracts a violated vector, decreases the squared norm, and stays in twice the Voronoi cell. One LLL pass precomputes prefix lists \(L_i\) and parity-specific nearest points by enumerating \(|k|\le\sqrt{2i-1}\) at each prefix; the total number of closest-vector queries is \(2^{O(r)}\). A shell-count argument bounds the number of lattice points near a minimum by \([2(k+1)]^r\), so \(M_\tau<U\) with \(U=2^u\), \(u=O(r+\log(1+R))\) where \(R\) is the denominator bound of the metric; choosing \(J=O(\log(P+u))\) makes the omitted tail negligible.
* **Arbitrary quadratic phases by one recursive child per level.** At precision \(2^{-m}\), split \(z=2x+\epsilon\), \(\epsilon\in\{0,1\}^r\). Child sums have center \(a_\epsilon=(a-\epsilon)/2\), matrix \(4A\), and phase \(Q(2x+\epsilon)=4x^tCx+b_\epsilon^tx+c_\epsilon\), where \(C\) is the quadratic matrix of \(Q\). Computing all \(2^r\) children recursively would be impossible at scale. Instead compute only the Gram matrix entries \(G_{\epsilon\eta}=A_\epsilon\overline{A_\eta}\) without recursion. Using parity averaging over \(\rho\in\{0,1\}^r\) and Poisson summation in \(v\) reduces each \(G_{\epsilon\eta}\) to the linear-phase routine in rank \(2r\):
  \[
  \sum_{u,v\in\mathbb Z^r}e^{-\pi(\|u-a'\|_B^2+\|v-b'\|_B^2)}
   e(u^tDv+f^tu+g^tv+c')
  \]
  transforms in \(v\) to frequencies \(\nu=k-D^tu-g\), a translated Gaussian factor \((\det B)^{-1/2}e^{-\pi\|\nu\|_{B^{-1}}^2}e(-b'^t\nu)\), and hence to \(T(G,F,c,\xi)\) of (A.1) in rank \(2r\). Choose the child \(\epsilon_*\) with largest approximate diagonal entry, recurse **only** on it at error \(\tau/4\), then recover the whole Gram column from \(\widehat G_{\epsilon,*}/\widehat A_*\); accumulated error is less than the target. The real matrix along the recursion grows by \(4\) per level, so after polynomially many levels the stopping rule \(\mu_k\ge64(s+m+1)^2\) holds and every non-nearest integer vector contributes negligible mass; the nearest vector is then evaluated directly. Depth is polynomial, per level work is \(2^{O(r)}\) calls to the linear-phase routine, and total time and space are \(2^{O(r)}(\mathcal N+P)^{O(1)}\).

### 2.7 Where the leading constant comes from (Section 10)

On one tape, dense arrays have degree \(K\lesssim Y^2\) and interpolation uses \(N\lesssim Y^2\) nodes. The node schedule separates:

| stage | count | cost per item | total (suppressing \(D^*\)) |
|---|---:|---:|---:|
| array operations and access | — | — | \(Y^{10}\) |
| local node evaluations | \(N\le D^*Y^2\) | frequency tuples \(D^*Y^4\) times interval work \(\le n_{\mathrm p}^{d/2}\) | \(D^*Y^6n_{\mathrm p}^{d/2}\) |

Explicitly, truncated power series arithmetic costs \(O(K^2)\) per multiplication, \(O(K^3)\) for Horner composition, \(O(K\log K)\) for the Tate sums, and residual recomputation \(D^*K^4\); Horner evaluation at all nodes \(D^*NK\); Lagrange interpolation \(O(N^3)\) ring operations. The local calculation per node uses at most \(D^*Y^4\) frequency tuples, each evaluated by Theorem 9.1 in \(2^{O(\sqrt n+d\log\log(n+4))}(1+X_b)^dn^{O(1)}\le D^*n_{\mathrm p}^{d/2}\) bit operations. Hence (10.5):
\[
T\le D^*\bigl(Y^{10}+Y^6n_{\mathrm p}^{d/2}\bigr).
\tag{2.40}
\]

---

## 3. Reusable exact identities: what can live outside \(L[1/2]\)

| tool | exact identity / statement | prerequisites | cost/fit outside paper |
|---|---|---|---|
| **T1. Theta product and quadratic phase** (2.5)-(2.8) | \(\Theta(Z,t)=\sum_l(-1)^lt^{l(l-1)/2}Z^l=(1-Z)\prod_{a\ge1}(1-t^a)(1-t^aZ)(1-t^a/Z)\); net/quotient products become Laurent monomials times products of \(\Theta(\prod U_j^{c_j},t)\); quotient difference (2.8) is three-index quadratic exponent \(T_l+T_{\nu+1}+\nu k\) with \(\chi(\nu,k)\) | a one-parameter degeneration of the actual elliptic curve and products of elliptic-net/division functions; common branch \(t(S)\); all bases units on the branch | polynomial/quasilinear in truncation degree \(K\) for a fixed number of factors (series multiplication/convolution); but exact arcs require \(K\gtrsim s^2e_0\), and \(2^s\) branches. Not a black-box sum over an arbitrary factor base |
| **T2. Regular quotient signed difference** (2.8)-(2.9) | finite pairing at \(\nu=0\) removes the apparent half-lines; remaining support \(l=-j,0\le k<b(2j+1)\) | characteristic-zero identity reduced integrally; pairing at first eligible quotient in products | useful as a symbolic finite expansion of a division quotient; no standalone ECDLP speedup |
| **T3. Common-weight norm identity** (2.9) and transform (2.10) | rational \(c_j\), \(H_h=\lfloor h(4B_\star)^2/12\rfloor\), \(\sum_jc_ja_j(z)=1\) for all \(z\bmod B_\star=A^2+1\); equivalently \(\sum_zF(z)=\sum_{\|v\|^2+\|w\|^2\le H_h}c_{\|v\|^2+\|w\|^2}F(v+Aw)\) | modulus exactly \(A^2+1\), even \(A\), \(h\) coordinates; precompute \(c_j\) once by rational linear algebra | polynomial in \(B_\star+h\); table length \(\Theta(hB_\star^2)\). Fixed small \(A,h\) gives an \(O(1)\) precomputed modular-constraint gadget; large \(h\) or large modulus is expensive, and prime group moduli are generally unrelated to \(A^2+1\) |
| **T4. Slope/cone partition** (2.11) | \(\chi=\mathbf1_{\nu\ge0}-\mathbf1_{k<0}\) split into \(g+2\) sectors by \(2\nu\ge\lambda_j(2k+1)\); each sector has nonnegative exponent and bounded mixed-radix coordinates | bilinear exponent \(\nu k\) with an order bound \(K\); choose \(\lambda_j=B_\star^{2j}/(4K)\) | \(O(g)\) pieces per quotient, \((2g+4)^d\) globally; useful to truncate a bilinear exponent/sign domain without enumerating a 2D cone |
| **T5. Late p-adic division / node interpolation** (2.13)-(2.17) | rational weights \(D_w=p^eD'\); work mod \(p^{e+1}\), share unit lifts, write powers as \(U^{P+J_0}U'^{J_0}\), interpolate at \(N\) nodes, then divide low coefficients by \(p^e\) | denominators may contain \(p\); degree bound \(K\) and node count \(N\); distinct nonzero field nodes \(>N\) | \(O(K^4+NK+N^3)\) polynomial in degree/node counts; exact generic technique if a rational formula has bad-prime denominators; not quasilinear at \(K\sim Y^2\) |
| **T6. Damped congruence + finite Fourier table transform** (2.21)-(2.25) | exact inside constraint: \(a_{i,J}\mathbf1_{J\le m}=e^{-\pi P_fJ/(m+1)}\sum_{j\le m}a_{ij}e^{\pi P_fj/(m+1)}\mathbf1_{J\equiv j\bmod L'}\), \(L'=8h(m+1)\); outside leakage \(<2^{-P_0-5}\); Fourier expansion gives quadratic phase and positive-definite Gaussian | \(J_i\) nonnegative integer-valued quadratic/lower-degree; positive definiteness of \(G_0+V/2\); table periods independent of precision; \(m_i\) finite | exact table-to-Gaussian compiler; number frequencies \(N_f=\prod L_i'\). Great when \(m_i\) and \(\prod L_i'\) are small; fatal when a table represents an arbitrary set of size \(\Theta(n)\) |
| **T7. Dyadic interval smoothing + shared-\(\epsilon\) extrapolation + half-integer Fourier + \(t\)-reciprocal interpolation** (2.28)-(2.34) | interval indicators become sums of endpoint differences with Gaussian tails; one analytic parameter \(\epsilon\) is extrapolated by Lagrange; \(F(x,y)\) uses half-integer frequencies; reciprocals \(1/(\pi ir)\) are removed by interpolation in \(t\) and geometric sums (2.33), yielding the unrestricted quadratic-phase sum (2.34) | intervals finite; phase and metric rational; precision polynomial | per interval there are \(O(\log L)\) scales and \(2\) endpoints; global factor \(N_G\sim(\log L)^d\) and frequency variables. Core engine behind Theorem 9.1 |
| **T8. Short-box fold** (2.35) | boxes \(x\in\mathbb Z^m\) of radius \(B_0\) are converted into \(2^{O(m\log\log B_0)}\) unrestricted Gaussian calls by recursively applying T3 and reducing radius \(W\mapsto W^{3/5}\) in \(O(\log\log B_0)\) levels | quadratic Gaussian phase \(G_0\) positive definite on the unbounded variables (or \(s=0\)); no arbitrary non-quadratic box weights | \(2^{O(m\log\log B_0)}\) extra factor, independent of box length except polylog; useful for small \(m\) |
| **T9. Unrestricted lattice Gaussian evaluator** Theorem A.1 | linear-phase doubling (2.38)-(2.39) with square-root normalization; Voronoi list of \(L_0/2L_0\) and LLL prefix closest-vector preprocessing; quadratic phase by splitting mod 2, computing one Gram column via Poisson/linear-phase calls, recursing on one child only | rational positive-definite metric; quadratic phase; real minimum not too negative; input/precision given in binary | \(2^{O(r)}(\mathcal N+P)^{O(1)}\) time and space; independent of precision exponent. For constant/small \(r\) polynomial in precision; for \(r=O(\log M)\) polynomial in \(M\) with constant depending on the \(O(\cdot)\); not usable if \(r\) is a large explicit dimension (e.g. hundreds) |

**What is genuinely new relative to the project:** T3/T6/T7/T8 are exact symbolic/numerical constraint compilers, not character-coherence heuristics. They turn **finite congruences/tables and quadratic weights** into positive-definite lattice Gaussian sums. They do not assume a random factor base is smooth in a new coordinate; they operate on an already given quadratic-phase representation.

---

## 4. Applicability to the practical prime-field cube-root bottlenecks

### 4.1 The two cube-root scales and their budgets

Let \(F=n^\beta\) be the number of signed factor-base \(x\)-orbits (or scalar points in a prime-order group; small constants 2 for signs are omitted), and \(N=F^2\) the pair-sum list size. At \(b=256\):

| \(\beta\) | \(F=n^\beta\) | \(N=F^2\) | \(F^3=n^{1/2}\) | \(F^4=N^2=n^{2/3}\) | fit to \(n^{1/3}\)? |
|---:|---:|---:|---:|---:|---|
| \(1/6\) | \(2^{42.67}\) | \(2^{85.33}\) | \(2^{128}\) | \(2^{170.67}\) | **budget-compatible only at \(N=F^2=n^{1/3}\)** |
| \(1/3\) | \(2^{85.33}\) | \(2^{170.67}\) | \(2^{256}\) | \(2^{341.33}\) | **already fails:** \(F\) alone spends the whole \(n^{1/3}\) budget, \(N=F^2>n^{1/2}\) |

For \(F=n^{1/6}\), \(N=n^{1/3}\) is the natural pair-sum/hash-table budget. The standard sparse \(m=6\) and zero-divisor accounting is:

* \(N=F^2=n^{1/3}\) pair-sum entries: target preprocessing/memory.
* \(A=\Theta(F)\) relation targets in the sparse regime (more generally \(A=\max(F,n/F^5)\)): target query cost \(Q=O(F)\), giving \(A Q=O(F^2)=n^{1/3}\). Linear algebra on \(F\) unknowns is \(F^2=n^{1/3}\).
* The naive pair-sum algebra norm test has object/evaluation count \(N^2=F^4=n^{2/3}\) (`SPLIT_ALGEBRA_NORM_M6_TOY.md`: \(H_T\) has \((4N+1)^2=\Theta(B^4)\) coefficients, slope \(3.876\to4\)). Pair-table construction \(N^2=F^4=n^{2/3}\) is equally too large.
* \(F^3=n^{1/2}\) is the rho boundary; if a query costs \(N=F^2\) for \(F\) targets, total is \(F^3=n^{1/2}\), not \(n^{1/3}\). So a cube-root total needs per-target work \(O(F)\), not \(O(N)\), and must avoid \(F^4=N^2\).

For \(F=n^{1/3}\), \(N=n^{2/3}\) already exceeds rho; any method that materializes all pair sums, performs \(F\) relations, or does \(F^2\) linear algebra is dead before considering query speed. Passing to \(F=n^{1/3}\) cannot repair a method that already pays \(F^2\).

### 4.2 Direct transplant of the paper's parameters

The paper's parameters depend on the **bit length** \(b=\log_2 n\), not on a factor-base size \(F\). At a 256-bit field, its direct-log algorithm uses:

* \(a=16\) (sphere dimension), \(d=20\) (quotient/interval count), \(g=1\), digit base \(B_\star=65537\);
* \(s=O(a+gd)=O(36)\) net columns before constants; the slope expansion uses \(O(a+gd)=O(36)\) integer variables, at most \(d=20\) affine intervals per separated term, and \(2^s\) formal branches;
* dense theta/interpolant degree \(K\le D^*Y^2\sim D^*2^{32}\) and interpolation size \(N\le D^*Y^2\sim D^*2^{32}\);
* weight tables of length \(H_h=\lfloor h(4B_\star)^2/12\rfloor=5.73\times10^9 h\) each; there are at most \(2g=2\) low-level tables plus scalar/top tables;
* at most \(D^*Y^4\sim D^*2^{64}\) frequency tuples per node, each an interval sum with \(d'\le20\) affine intervals, rational quadratic data of polynomial bit length, and an unrestricted lattice Gaussian of dimension \(r=O(s+d\log\log b)=O(\sqrt b)\) (formally around the tens-to-hundreds scale at 256 bits, depending on constants);
* preprocessing: Schoof point counting and fixed net columns polynomial in \(b\); table construction polynomial in \(B_\star+h\) but with degree \(H_h\sim2^{32}\) objects; series powers/truncations of size \(K\); Horner evaluation \(D^*NK\); Lagrange interpolation \(O(N^3)\).

The structural factors alone (ignoring the unspecified \(D^*=2^{O(\sqrt b)}\) constant) give the exact-rule upper-bound terms
\[
\log_2(Y^{10})\approx160.0,\qquad
\log_2(Y^6n_{\mathrm p}^{d/2})\approx176.0,
\]
whereas the leading asymptotic formula gives \(156.8\). Compare rho \(b/2=128\) and cube-root \(b/3=85.3\). Even if the single-tape polynomial scan overhead \(Y^{10}\) were removed, the node/frequency/interval product \(Y^6n_{\mathrm p}^{d/2}\) is above rho and far above cube-root at 256 bits. The paper's own Theorem 1.2 is an asymptotic upper bound with no claimed crossover; the explicit \(D^*\) constant is not evaluated.

### 4.3 Bottleneck-by-bottleneck assessment

#### (a) Point decomposition / zero-divisor test in the split pair-sum algebra

The exact object from `SPLIT_ALGEBRA_NORM_M6_TOY.md` is \(A=\mathbb F_p[Y]/(R_2(Y))\), \(\dim A=N=F^2\), with \(R_2\) split over \(\mathbb F_p\). The target \(T\) succeeds iff \(H_T(Y_1,Y_2)=\prod_{\alpha:R_2(\alpha)=0}S_4(Y_1,Y_2,\alpha,T)\) has a zero coordinate in \(A\otimes A\), i.e.
\[
\exists\alpha,\beta,\gamma\in\operatorname{Roots}(R_2):\quad S_4(\alpha,\beta,\gamma,T)=0.
\]
This is equivalent to \(T\in C+C+C\) with \(C=\operatorname{Roots}(R_2)\), a 3SUM on an arbitrary-looking list of size \(N\).

What Zhang's tools require and what fails here:

1. **T1 theta quadratic phase** needs the summand to be a product of elliptic-net/division factors evaluated along a common one-parameter nodal degeneration, with the summation variables entering as *integer lattice* linear forms. Here the hard summation variables are elements of the arbitrary root set of \(R_2\), not bounded integer digit vectors of a net. There is no reason \(R_2\)'s roots admit a low-degree theta parametrization; the root set is pseudorandom-like in the group (the pair-sum structure gives only constant-factor 4-multiset collisions already accounted for in `SUM_INDEXING_TRADEOFFS_TOY.md`).
2. **T3/T6 rational-weight/table compiler** can enforce congruences modulo \(B_\star=A_{\mathrm{rad}}^2+1\). The problem modulus is a prime \(n\approx p\) or the zero locus of \(S_4\) in \(\mathbb F_p\); neither is of the special form \(A^2+1\) with small \(A\). To encode the condition \(S_4(\alpha,\beta,\gamma,T)=0\), one can use the additive-character identity
   \[
   \mathbf 1_{S_4=0}=\frac1p\sum_{t\in\mathbb F_p}e_p(tS_4),
   \]
   which costs \(p\sim n\) frequencies, and \(S_4\) is degree 4—not a quadratic phase. The alternative \(\mathbf 1_{z=0}=1-z^{p-1}\) has degree \(p-1\). Neither is a low-degree integer quadratic table with small period.
3. **T9 Gaussian evaluator** would be cheap in fixed lattice dimension, but it needs a positive-definite rational Gaussian metric and quadratic phase. The zero-divisor sum has no such metric: one would have to synthesize one by damping/interval machinery, and the arbitrary support/indicator frequencies remain. The number of terms in the norm is \(N^2=F^4=n^{2/3}\); the polynomial \(H_T\) itself has \(\Theta(N^2)\) coefficients. Nothing in Sec. 5-9 computes or tests existence of a zero of a general high-degree bivariate polynomial without expanding/character-averaging.
4. **Resultant/subresultant shortcut check.** One might hope to compute \(\prod_{\alpha,\beta,\gamma}S_4(\alpha,\beta,\gamma,T)\) by nested resultants in quasi-linear time in \(N\). This does not survive coefficient growth: the first resultant \(\operatorname{Res}_Z(R_2(Z),S_4(\alpha,\beta,Z,T))\) has degree \(O(N)\) in \(\alpha,\beta\); the next resultant with \(R_2(\beta)\) already needs handling a degree-\(O(N)\) polynomial whose coefficients are polynomials in \(\alpha\); the third grows again. This is exactly the \(\Theta(N^2)\) structured-norm storage already recorded in `SPLIT_ALGEBRA_NORM_M6_TOY.md` and Sec. 30 of `RESEARCH_LOG.md`; no sub-\(N^2\) batching was found in `STRUCTURED_NORM_QUERY_TOY.md`.

**Conclusion (a):** No component of Sec. 5-9 gives the needed \(O(N^{1/2+o(1)})=O(F^{1+o(1)})\) zero-divisor/3SUM query or a \(O(N^{1+o(1)})\) target eliminant. The only piece that might live at cube-root size, T3's small fixed-modulus weight table, does not touch the zero locus of \(S_4\).

#### (b) kSUM / 6SUM

The direct link is tempting: with \(F=|\mathcal A|=n^{1/6}\), a single-target 6SUM query asks whether \(a_1+\cdots+a_6=T\) with \(a_i\in\mathcal A\subset\mathbb Z/n\); relation collection needs \(\Theta(F)\) targets. Fourier/kSUM was already exhausted (`FOURIER_SPARSE_KSUM_OPTION.md`, `FOURIER_SPARSE_KSUM_AUDIT.md`, `SUM_INDEXING_TRADEOFFS_TOY.md`): prime \(n\) gives full Fourier support, exact convolution costs \(\Theta(n)\), sparse Fourier sampling costs \(\Theta(n)\) samples under random-phase estimates, pair-sum structure gives only constant factors, and known 3SUM-Indexing tradeoffs do not reach \(P+BQ=O(F^3)\).

Zhang's sphere method is **not** an arbitrary-subset kSUM algorithm. It sums a net-supported weight (nonzero exactly when one scalar point equals the target) over a balanced digit sphere in \(\mathbb Z^{k_0}\). The summation region is a quadratic sphere, and the summand is a structured product of Tate theta factors, which is why quadratic phases arise. To turn a six-factor sum over an arbitrary subset \(\mathcal A\) into such a sphere sum, one must insert six membership indicators \(\mathbf 1_{\mathcal A}\). In the Sec. 8 table language:

* If the scalar is represented linearly, the membership table has support over all \(x\in\mathbb Z/n\), so \(m_i\ge n\) and period \(L_i'=8h(m_i+1)\ge8hn\). Even one such table contributes \(\Omega(n)\) frequencies; independent tables multiply periods.
* If one eliminates the last linear relation and uses the Fourier expansion of the resulting arbitrary function of \(\sum_{i=1}^5x_i\), the period is \(n\). For prime \(n\), the proof recorded in `FOURIER_SPARSE_KSUM_AUDIT.md` shows every nontrivial Fourier coefficient of \(\mathbf 1_{\mathcal A}\) and of \(f^{*6}\) is nonzero (the minimal polynomial of a nontrivial \(n\)-th root is \(\Phi_n=1+\cdots+X^{n-1}\)), so no coefficient can be dropped: \(N_f=\Omega(n)\).
* If one uses quadratic table \(J(x)=x^2\), collisions force either a larger period/table to distinguish \(x\) and \(-x\), or a table that is constant on collisions and therefore cannot represent an arbitrary indicator. The hypothesis that \(J_i\) is integer-valued quadratic with small \(m_i\) is exactly what an arbitrary subset fails.

**Conclusion (b):** At \(\beta=1/6\), 6SUM on an arbitrary factor-base image needs \(\Omega(n)\) frequency work in the Sec. 8 transform (full Fourier support), not \(O(F^3)\) or \(O(F^2)\). At \(\beta=1/3\) the pair list is already \(F^2=n^{2/3}>\) rho. No kSUM improvement.

#### (c) Discrete Gauss sums

There is a terminology overlap but not a mathematical one:

* A complete quadratic Gauss sum over \(\mathbb F_p^s\),
  \[
  \sum_{x\in\mathbb F_p^s}e_p(x^TAx+b^Tx),
  \]
  is already evaluated algebraically in polynomial time via rank, image conditions, and the standard square-root/determinant phase; summing \(p^s\) terms is unnecessary. Zhang's Gaussian sums are unrestricted **integer-lattice** sums with rational Gaussian damping and rational quadratic phase, evaluated by doubling and Gram/Poisson recursion in \(2^{O(r)}\) time.
* For incomplete/truncated finite-field sums, the absence of a positive-definite real damping metric is fatal to direct use of Theorem A.1. One can artificially add a positive-definite quadratic term, but then the exponential \(e^{-\pi\epsilon\|x\|^2}\) changes the finite-field character sum unless one can extrapolate back to \(\epsilon=0\); the paper's extrapolation works because the interval factors already give Gaussian decay in the real variables, not for an oscillatory sum of length \(p\) whose mass is only \(O(\sqrt p)\).
* Even if a table transform were applied, exact extraction of a 0/1 decomposition count from an oscillatory sum needs absolute accuracy \(<1/4\), and an arbitrary subset indicator again forces \(\Omega(n)\) frequencies.

**Conclusion (c):** Complete discrete Gauss sums need no help from this paper; incomplete sums and arbitrary table sums are not covered by the positive-definite lattice theorem, and the frequency expansion brings back \(n\)-scale cost.

#### (d) Subset-sum with interval constraints

This is the one area where a genuine restricted positive statement exists.

* The paper itself sums over integer vectors \(x\in\mathbb Z^s\) with at most \(d\) affine interval constraints, a positive-definite Gaussian weight and a quadratic phase, in time \(2^{O(s+d\log\log n_{\mathrm p})}(1+\log L)^d n_{\mathrm p}^{O(1)}\). For **fixed \(s\) and fixed \(d\)**, this is polynomial/quasilinear in the input bit length and precision, and polylog in the interval length \(L\), with no enumeration of the box. The lattice evaluator Theorem A.1 is \(2^{O(r)}(\mathcal N+P)^{O(1)}\), polynomial in precision for fixed lattice rank \(r\).
* The short-box lemma converts boxes of radius \(B_0\) with quadratic phases into \(2^{O(m\log\log B_0)}\) unrestricted calls, independent of \(B_0\) except polylog arithmetic. Thus “count/sum over a fixed-dimensional box with quadratic-phase weights” is theoretically cheap even for huge box length.
* However, our 6SUM variables are scalar logs in \(\mathbb Z/n\) constituting an arbitrary subset \(\mathcal A\), not an interval. If the factor-base points themselves were chosen as \([i]G\) for \(i=0,\dots,F-1\), then \(P_{i_1}+\cdots+P_{i_6}=[i_1+\cdots+i_6]G\); the achievable targets would lie in the tiny scalar interval \([-6F,6F]\), covering only \(O(F/n)=n^{-5/6}\) of the group, so this factor base cannot generate relations for arbitrary targets. The previously tested small-\(x\)/shifted interval factor bases (`INTERVAL_FACTOR_BASE_TOY.md`, `COSET_INTERVAL_FACTOR_BASE_TOY.md`) have scalar-log sets that behave like arbitrary subsets, and coverage/linear algebra did not improve; theorem 9.1's polylog interval counting does not apply to their arbitrary scalar-log membership.
* If one inserts an interval indicator into a **weighted** subset-sum and then uses finite Fourier to enforce congruence modulo \(n\), the Fourier frequency sum has length \(\Omega(n)\) (the transform of any interval modulo prime \(n\) has full support); so the polylog-in-\(L\) benefit is lost once the result is wrapped modulo the prime group order, unless the target relation is an ordinary integer equality with no wrap (the trivial composition-count case). Equivalently, the fast theorem applies to exact integer interval sums, while our arbitrary-target group sum is a dense cyclic convolution of size \(n\).

**Conclusion (d):** T7/T8/T9 are real polynomial/quasilinear tools for **fixed-dimension, interval/box, quadratic-phase** sums, not for sparse arbitrary subset-sum modulo prime \(n\). They are worth cataloguing as exact gadgets for any future structured problem that genuinely reduces to such a sum, but not for the current factor-base bottlenecks.

#### (e) Factor-base relation generation

Zhang's query has no factor-base list. Its weight is supported on the single scalar log whose candidate vector lies on the isolated shortest sphere; fixing one digit at a time recovers that log. There is no batch relation generation or sharing across arbitrary targets beyond the outer query loop. Attempting to use it as a decomposition oracle for \(m=6\) requires fixing factor-base membership for each summand, reverting to arbitrary table indicators with full Fourier support as in (b). The paper's outer branch/frequency counts are also not amortized across targets: each query chooses its own centers/radii and sphere variable, and the preprocessing is fixed column nets, not a factor-base sumset structure.

**Conclusion (e):** No relation-generation speedup; direct use is an \(L[1/2]\) single-log solver, not an index-calculus oracle.

#### (f) Extracting k from coordinate values

This is exactly what the paper does: given \(P,Q\) on the curve (coordinates, not just an abstract group oracle), elliptic nets build a weight supported on \([i]P=Q\); spheres isolate \(i=k\); Sections 5-9 evaluate the sphere sums without enumerating \(i\). It is therefore a coordinate-aware direct-log algorithm. At 256 bits its explicit structural upper-bound clock is \(D^*(Y^{10}+Y^6n_{\mathrm p}^{d/2})\), i.e. log\(_2\) scale \(\sim160--176\) before the unspecified \(D^*=2^{O(\sqrt b)}\) factor, larger than rho \(2^{128}\) and far larger than the cube-root \(2^{85.3}\) target. The paper states no practical crossover, and the single-tape worst-case schedule is deliberately conservative. It does not provide an auxiliary secret input, a factor base, or an endomorphism shortcut, so there is no obvious way to specialize it to ordinary P-256/secp256k1/Curve25519 parameters.

**Conclusion (f):** A valid asymptotic direct-log route, not a practical cube-root coordinate-to-scalar extractor. Any attempt to replace the digit sphere by a factor-base cube-root list loses the theta compactness and returns to full Fourier rank.

### 4.4 Componentwise polynomial/quasilinear windows (summary)

| component | when cost is polynomial/quasilinear in list size \(M\) | can it match our cube-root budgets? |
|---|---|---|
| T1 theta expansion, fixed #factors/degree | truncation degree \(K=\mathrm{poly}(M)\) can be multiplied/quasilinearly in \(K\); if actual \(K=O(\log M)\) or \(O(1)\) very cheap | formal degree for exact net product at practical indices is \(K\gtrsim s^2e_0\sim Y^2\) up to \(D^*\); at 256 bits structural \(Y^2\approx2^{32}\), not the dominant cost alone, but does not compress arbitrary factor-base roots |
| T2 signed quotient expansion | finite support size \(O(K\log K)\) for bounded indices | no independent list-size compression |
| T3 normal weight tables | construction polynomial in \(B_\star+h\); fixed \(A,h\) gives an \(O(1)\) precomputed gadget; transform is exact for any \(F\) on residues mod \(A^2+1\) | only if the native modulus is \(B_\star=A^2+1\); our prime group/field modulus is not; weighted shell support is larger than direct residue enumeration unless a quadratic evaluator consumes it |
| T4 slope split | \((2g+4)^d\); polynomial for fixed \(d\) and \(g\sim\log K/\log B_\star\) | constant-factor/symbolic; does not touch arbitrary support |
| T5 late division/interpolation | \(O(K^4+NK+N^3)\) for fixed degree/node counts; cheap if \(K,N=O(\log M)\) | at paper scale \(K,N\sim Y^2\approx2^{32}\) are huge; no cube-root direct-log gain |
| T6 damped Fourier table transform | \(N_f=\prod L_i'\); cheap iff tables have small \(m_i\) and periods | arbitrary factor-base indicator forces a period \(\Omega(n)\); \(N_f=\Omega(n)\), kills cube-root |
| T7/T8/T9 interval/Gaussian engine | \(2^{O(r)}\) poly(data,precision) for \(r=O(1)\); polynomial in \(M\) if \(r=O(\log M)\); fixed \(s,d\) makes interval lengths polylog | positive for fixed-dimension interval/box quadratic-phase sums; wrap mod prime \(n\) or arbitrary subset membership reintroduces \(\Omega(n)\) frequencies; paper dimension \(r=O(\sqrt b)\) only stays inside \(D^*\) because \(\log D^*=O(\sqrt b)\) |

### 4.5 Overlap with prior exhausted routes

* **Fourier/kSUM** (`FOURIER_SPARSE_KSUM_OPTION.md`, `FOURIER_SPARSE_KSUM_AUDIT.md`, `SUM_INDEXING_TRADEOFFS_TOY.md`): The final interval sum is a finite Fourier/table transform. It cannot escape the prime-\(n\) full-support obstruction for arbitrary factor-base indicators; exact convolution still costs \(\Theta(n)\), sparse Fourier sampling still needs \(\Theta(n)\) samples, and the pair-sum tradeoffs remain unchanged. T9's \(2^{O(r)}\) evaluator does not change the number \(N_f\) of Fourier modes. **Overlap: high at the outer Fourier layer; no new escape.**
* **Theta incidence** (`THETA_INCIDENCE_TOY.md`, Sec. 43): The earlier theta test used the level-4 projective theta-model embedding and coplanarity plus F4 elimination (m=3 system 12 variables/13 equations exceeded 180 s; m=2 slower than Weierstrass). Zhang's theta is the Jacobi/Tate formal theta on a degenerating nodal curve, used to linearize elliptic-net factors into quadratic exponents, not to encode incidence equations. The mathematical object is different, but the applicability verdict agrees: no bounded prime-field decomposition shortcut. **Overlap: terminology only.**
* **Tropical/Semaev** (`TROPICAL_SEMAEV_OPTION.md`, `TROPICAL_SEMAEV_AUDIT.md`, Sec. 83): The slope partition (2.11) is a piecewise-linear sector decomposition of a bilinear exponent \(\nu k\), unrelated to Newton polytopes/mixed volumes of Semaev \(S_{m+1}\). It does not shrink the \(m=6\) Semaev box or its \(16B^4\) mixed-volume scale. Tropical analysis gave only constant factor support savings; this gives none for the zero-divisor coefficient count. **Overlap: both use piecewise-linear structure; conclusions independent.**
* **Saddle-point counting / analytic coefficient extraction**: The Gaussian integrals in Sec. 9 are not saddle-point asymptotics. The Gaussian weights are deliberately injected with positive-definite quadratic part so that the sum is absolutely convergent and exactly computable to \(2^{-P}\); precision is polynomial because the algorithm recovers exact integers after rounding/CRT. There is no Laplace-method asymptotic simplification of the zero-divisor count or subset-sum frequency integral, and degenerate quadratic phase (as in an exact discrete Gauss sum) breaks Theorem A.1's hypotheses. **Overlap: none that supplies an oracle.**
* **Complex phase recovery** (`COMPLEX_FREQUENCY_PHASE_OPTION.md`, Sec. 116): Prior probes measured orbit-character coherence and found none at \(D\sim n^{1/3}\); complex phases could only estimate phases from samples with huge budgets. Zhang's phases \(e(Q(z))\) and \(e(r_jx/(2D))\) are internal Fourier variables of an exact deterministic sum, not coordinate-derived character measurements. No statistical coherence assumption is made, and no phase is recovered from public coordinate samples. **Overlap: complex exponentials only; no sample-complexity loophole.**
* **Counting engine** (`COUNTING_ENGINE_RESTRICTED_OPTION.md`, `COUNTING_ENGINE_RESTRICTED_AUDIT.md`, Sec. 71): The restricted NTT count was exact dense convolution (\(B=96,n=8192\), ratio \(9.4\times\) vs MITM) but only in the dense small-\(x\) regime where \(B^6\sim n\) and the support is a whole interval; it gave no bounded Semaev oracle and no sparse arbitrary factor-base gain. Zhang's path is a different analytic/theta evaluator and still needs \(L[1/2]\)-scale degree/frequency work; it does not supply the missing polynomial bounded-decomposition oracle. **Overlap: both are exact structured counting engines; no cube-root bridge.**
* **Quadratic-phase elimination** (`QUADRATIC_PHASE_AUDIT.md`, Sec. 142/153): The prior negative result eliminated inverse witnesses in GF(2) Boolean multiplier circuits; cubic hypergraph cover forced \(r\ge w\), and exact GF(2) quadratic Gauss sums were already polynomial-time. T3/T6 here are over integers/moduli \(A^2+1\) with rational weights and positive-definite lattice damping, not ANF cubic elimination. If T3 is proposed as a carry gadget, it must be checked against the same stopping rule (dimension/cover or frequency count); this is a distinct mechanism, not a rerun of the GF(2) toy.

---

## 5. Concrete new tool / sub-idea to test independently

### 5.1 Name and exact statement

**Damped norm-shell Fourier compiler (DNSFC).** Combine T3 (common-weight norm identity), T6 (damped congruence/Fourier table transform), and T7/T9 (interval/lattice Gaussian evaluator) into a candidate precomputed compiler for bounded integer congruence/table sums:

> Given \(A\ge2\) even, \(B_\star=A^2+1\), \(h\ge1\), and rational weights \(c_0,\dots,c_{H_h}\) satisfying (2.9), every residue-class sum transforms by (2.10). If its summand depends on integer-valued quadratic/lower-degree \(J_i\) with truncated tables \(a_{i,J_i}\mathbf1_{J_i\le m_i}\), then (2.22)-(2.24) replace the truncated tables and congruences by \(\prod_iL_i'\) positive-definite quadratic-phase lattice sums, each evaluable to absolute error \(2^{-P}\) by Theorem A.1 in \(2^{O(r)}(\mathcal N+P)^{O(1)}\) time and space, with \(r=O(s+d\log\log(n_{\mathrm p}+4))\).

The **new testable part for our project** is not re-proving Lemma 6.1; it is whether this compiler can serve as a *lossless modular-constraint gadget* in our coordinate/point-decomposition/carry circuits at small fixed \(A,h\), and whether its frequency/dimension growth can avoid the \(B^4=N^2\) and full-\(n\) Fourier barriers.

**Smallest falsifiable algebra theorem/toy.**

1. **Exact norm-shell check.** For \(A=2,B_\star=5,h=2,H_2=66\), compute \(c_0,\dots,c_{66}\) by the polynomial/linear-algebra construction or use the known \((c_0,c_2,c_{66})=(1,-15,1/3)\), and verify (2.9) on all \(5^2=25\) residue labels \(z\) and all \(a_j(z)\). Then verify the transform (2.10) exactly with rational arithmetic on:
   * all point-mass test functions \(F=\delta_z\), \(z\in(\mathbb Z/5)^2\);
   * random rational test functions \(F\) with denominator bounded by, say, 100;
   * a non-factorized carry function \(F(z)=\mathbf1_{z_1+2z_2\equiv0\bmod5}\).
   Repeat for \(h=3,B_\star=5\) (new weight table, \(H_3=197\)) and for the next modulus \(A=4,B_\star=17,h=2\) if runtime allows. Record table sizes, bit lengths of numerators/denominators, construction time, and the support count \(\#\{(v,w):R(v,w)\le H_h\}\).
2. **End-to-end damped table check.** Take the smallest genuinely truncated table sum: \(h=1\), \(A=2,B_\star=5\), a table \(a_j\) supported on \(0\le J(z)\le m\), and one or two integer variables \(z\) with a quadratic/affine \(J(z)\) (e.g. \(J(z)=z^2\) or \(z^2+1\) on a box). Evaluate (2.20) directly by exhaustive enumeration; then evaluate it via (2.22)-(2.24) with finite Fourier frequencies and the \(r\)-dimensional Gaussian evaluator at modest precision \(P\) (or exact rational exponential verification at low precision to error \(<1/4\)); round and compare exactly. This checks the leakage bound (2.23), the frequency weights, and the claim that no inverse of the lifted modulus is needed.
3. **Application falsification toy (6SUM / split-pair-sum indicator).** On a small prime-order fixture such as T101 (\(p=101,n=107\), or a toy composite modulus of the form \(A^2+1\) as a positive control), take a factor base \(\mathcal A\) of size \(M\) and test whether encoding membership \(\mathbf 1_{\mathcal A}\) through (2.10)/(2.22)-(2.24) yields fewer independent frequency tuples or lower total work than direct table enumeration/convolution. Use:
   * a positive control where the ambient modulus *is* \(B_\star=A^2+1\) and \(\mathcal A\) is a union of norm shells/table fibers so the gadget can plausibly compress;
   * a negative/random control over prime \(n\) with a random subset \(\mathcal A\);
   * an interval-scalar factor base \(\mathcal A=\{0,\dots,M-1\}\subset\mathbb Z/n\) to demonstrate the trivial interval/box positive case and confirm it does not represent the random log image.

**Expected result and falsification/stopping rule.** The algebra checks (1)-(2) are expected to pass and would establish a clean reusable implementation of T3+T6 for small moduli. The application check (3) is expected to fail to beat direct frequency work: for prime \(n\), arbitrary \(\mathcal A\) has all \(n\) nonzero Fourier coefficients, so any Fourier/table realization needs \(\Omega(n)\) frequencies, and the number of weighted-shell terms \(\#\{(v,w):R\le H_h\}\) exceeds \(B_\star^h\) by a large factor unless the Gaussian evaluator's dimension reduction is actually used and the target function factors through \(B_\star\)-residues.

**Stopping criteria (predeclared):**

* Stop the algebra phase immediately if exact arithmetic contradicts (2.9) or (2.10) for the known \(A=2,h=2\) weights after fixing any transcription error; or if the rational construction for \(h=3\) produces bit lengths beyond the toy budget (report as implementation limitation, not a counterexample).
* Stop the end-to-end phase if the damped frequency count \(N_f\) exceeds direct enumeration for the chosen toy, if the rounded result differs from exhaustive truth, or if the Gaussian evaluator cannot be instantiated without a dimension/precision that exceeds the direct count. If it passes, only report the exact small-modulus identity; do not extrapolate a crypto speedup.
* Stop the application phase as soon as the frequency count satisfies \(N_f\ge\min(n,\text{direct convolution modes})\) for the prime-\(n\) random control, or if even at \(M=2,3,4\) the projected work in pair-list size \(N=M^2\) is \(\ge N^2\) (i.e. no improvement over the already measured \(B^4\) wall). A positive signal would require showing a family where \(N_f=\mathrm{poly}(M)\) and the resulting Gaussian dimension \(r=O(\log M)\), with exactness verified vs exhaustive reachability; absent that, close the route as another \(L[1/2]\)/full-Fourier negative.

**Why this is a real independent test:** it uses the paper's strongest non-theta algebraic identity (the rational common-weight table, not the formal elliptic-net machinery), checks it on new small moduli, and directly probes whether the compiler can represent the arbitrary factor-base membership that all our cube-root bottlenecks need. It does not merely rerun the paper's example or a prior GF(2) phase toy.

---

## 6. Bottom line

1. The paper's pipeline is internally coherent: one common nodal degeneration turns every net/quotient factor into theta series with triangular-number exponents (2.5)-(2.7), yielding integer-valued quadratic exponents and signed half-line differences (2.8); the rational common-weight identity (2.9) collapses many digit/residue constraints at a level to one quadratic norm test; late denominator interpolation (2.13)-(2.17) handles rational weights in characteristic \(p\); damped congruences (2.22)-(2.25) convert truncated integer tables into positive-definite quadratic-phase sums; Theorem 9.1 and Appendix A evaluate affine-interval Gaussian sums and unrestricted lattice Gaussians in \(2^{O(s+d\log\log(n_{\mathrm p}+4))}\) and \(2^{O(r)}\), respectively. The \(\sqrt{12}\) in the final exponent comes from balancing dense-array cost \(Y^{10}\) against node/frequency cost \(Y^6n_{\mathrm p}^{d/2}\) at \(d\sim\sqrt{12n_{\mathrm p}/\log_2n_{\mathrm p}}\).
2. At 256 bits the paper's concrete parameter rule gives \(a=16,d=20,g=1,B_\star=65537,Y=65537\), degree/node scales \(Y^2\approx2^{32}D^*\), weight tables \(\sim5.73\times10^9h\) entries, frequency tuples up to \(D^*Y^4\approx D^*2^{64}\), interval count \(d=20\), and exact-rule upper-bound terms \(2^{160}D^*\) and \(2^{176}D^*\). This is far above \(n^{1/3}=2^{85.3}\) and even above rho \(2^{128}\); no practical crossover is claimed by the paper.
3. For our bottlenecks, the split pair-sum zero-divisor test needs a sub-\(N^2\) (ideally \(O(N)\)/\(O(\sqrt N)\)-ish) method on an arbitrary root set; Zhang's theta identity does not address arbitrary root sets or zero loci of high-degree polynomials. Arbitrary 6SUM/factor-base relation generation requires arbitrary membership indicators, whose exact Fourier/table transform has full support \(\Omega(n)\) even for prime \(n\); pair-list size \(N=F^2\) already equals the cube-root budget only at \(F=n^{1/6}\), while \(F=n^{1/3}\) gives \(N=n^{2/3}>\text{rho}\). Discrete complete Gauss sums are already poly-time and incomplete ones lack the required positive-definite real damping. Coordinate-to-\(k\) extraction is the paper's own \(L[1/2]\) solver, not a cube-root algorithm.
4. The genuine positive restricted tool is the exact finite-Fourier/lattice-Gaussian compiler for **fixed-dimension, interval/box, quadratic-phase** sums (T6-T9), plus the precomputed norm-shell weight table for the special modulus \(A^2+1\) (T3). These are polynomial/quasilinear only when dimension and table frequencies stay small (constant or \(O(\log M)\)), and their assumptions fail for arbitrary prime-group sparse relations.
5. Recommended independent probe: the DNSFC toy/theorem in Sec. 5, starting with \(A=2,B_\star=5,h=2,3\), exact rational checks of (2.9)-(2.10), the small truncated-table damping check, and prime-\(n\) random-control frequency count, with the stopping rules stated above. It is expected to verify the algebra in small cases and to fail to compress arbitrary factor-base 6SUM; either outcome is useful and no \(O(n^{1/3})\) claim is made.

---

### Files and sources

* **Created (only deliverable):** `PAPER_THETA_GAUSSIAN_IDEAS.md`
* **Primary source read:** `temp/opencode/ec_dlog_sqrt12_full.txt` (Sections 5-10, Appendix A, references) and `RESEARCH_LOG.md` Sec. 281.
* **Project context consulted (read-only):** `PRACTICAL_ALGORITHM_STATUS.md`, `CURRENT_BLOCKER_AND_REQUEST.md`, `SPLIT_ALGEBRA_NORM_M6_TOY.md`, `SUM_INDEXING_TRADEOFFS_TOY.md`, `FOURIER_SPARSE_KSUM_AUDIT.md`, `THETA_INCIDENCE_TOY.md`, `QUADRATIC_PHASE_AUDIT.md`, `TROPICAL_SEMAEV_AUDIT.md`, `COMPLEX_FREQUENCY_PHASE_AUDIT.md`, `COUNTING_ENGINE_RESTRICTED_AUDIT.md`, `INTERVAL_FACTOR_BASE_TOY.md`, `FRESH_20_RESEARCH_IDEAS_20261216.md`, `FRESH_20_RESULTS_SUMMARY.md`.
* **No existing file was modified.**
