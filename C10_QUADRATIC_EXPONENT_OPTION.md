# C10_QUADRATIC_EXPONENT_OPTION.md

**Idea 15 (CODEX_NEXT_IDEAS_10.md, lines ~1309–1376): reducing quadratic exponents modulo exact summation constraints before Zhang §7 interpolation.**

Date: 16 December 2026. Scope: exact local algebra, breakpoint optimization on actual exponent families, exact finite interpolation tests, and cost accounting. No existing project file was modified.

Deliverables:
- `C10_QUADRATIC_EXPONENT_OPTION.md` (this note)
- `c10_quadratic_exponent_toy.py` (deterministic checker/optimizer, standard library only, reuses `codex9_interpolation_check.py` helpers)
- `c10_quadratic_exponent_output.txt` (saved run: **1933 assertions passed, 0 failed, 0.355 s** total; optimization 0.144 s, interpolation 0.157 s)

**Evidence labels.** **PROOF** = algebraic derivation under the paper's stated §7 setup. **TOY** = exact finite computation in this workspace (small domains, Z/289 and GR(27,5) rings); falsification/confirmation only, not a proof of Zhang's full pipeline.

---

## 0. Bottom line

1. **Algebra is sound but narrow (PROOF).** On an exact sphere \( \sum_{i=1}^k x_i^2=J \), replacing an integer-valued quadratic exponent polynomial by
   \[
   P'(z)=P(z)-\lambda\Big(\sum_{i=1}^k (z_i-a_i)^2-J\Big),\qquad \lambda\in\mathbb Z,
   \]
   preserves its value on every point of the shifted sphere \(z_i=x_i+a_i\), and translates into explicit integer coefficient changes in the integral basis \(1,z_i,\binom{z_i}{2},z_iz_j\). It is valid only when the quadratic equality holds on the **entire** domain where the compact exponent polynomial is used (both sides of signed differences, discarded high-order terms, parity variables). It cannot be based on support-only equalities, side-specific choices after expanding a signed difference, or the ball inequality \(\|x\|^2\le J\).

2. **One-identity integer optimization is trivial; general lattice optimization is not.** The basis-split degree/cost objective is piecewise constant in integer \(\lambda\); all breakpoints are the integer ratios \(c_j/q_j\), so the optimum is at one of \(\le \dim+1\) candidates. A coefficient-weighted \(L^1\) proxy is convex piecewise linear and has its integer minimum near the same ratios. In the checker, 45 actual base-exponent family rows + a 9,375-polynomial grid + interpolation families required 27,372 candidate evaluations in 0.14 s.

3. **Reduction sometimes wins on the canonical basis-split accounting, but often loses to the optimized C9-1 whole-pair bound (TOY/PROOF accounting).** On the 9,375-polynomial sphere grid (`k=2,J=5`): reduction strictly beats the \(\lambda=0\) basis split in **6,204/9,374** nonzero cases, but beats the stronger C9-1 baseline \(B_{\rm C9}=\min(\text{split}_0,\text{whole signed-shift})\) in only **2,210**, ties in **1,224**, and loses in **5,940**. Coefficient bit length grows in **5,460** cases. Actual net/quotient families show the same split: strong wins for \(C_{b,v}\) gamma-exponents (rank 2/3: \(W:23\to6\), \(42\to16\)), losses for pure \(W_v\) rank-3 gamma (\(W=16\) vs \(B_{\rm C9}=9\)) and two-base signed-difference cases (\(W=21\) vs \(B_{\rm C9}=19\)).

4. **Exact coefficient reconstruction works (TOY).** Reduced basis-split interpolation reproduces all low coefficients after common-shift undo and late \(p^e D'\) division over Z/289 and GR(27,5), including Example 6.2 cleared weights \(D_{\rm w}=9,18\) (\(D'=1,2\)). Negative controls fail as required: off-sphere points differ, asymmetric support-only substitutions break off-support cancellation, and ball sums change on interior points.

5. **No ball-aggregation compatibility in general (PROOF + TOY).** A ball query uses \(\|x\|^2\le J\); \(Q_J=\sum x_i^2-J\) is nonzero on the interior, and even contributing solution representations can have different norms \(<J\). For \(J\ge2\) no nonzero quadratic polynomial vanishes on the whole integer ball (full basis rank), so only shell-by-shell reduction survives, which forfeits the ball query saving.

6. **No leading-constant change.** All savings/penalties are in hidden \(D_*=2^{O(\sqrt n)}\) factors (\(N,W\), pair counts, bit growth, common-factor work). The leading \(L\)-constant \(\sqrt{12}\) is unchanged; no \(O(n^{1/3})\) or ECDLP claim is made.

---

## 1. Section 7 conversion, coordinate shift, exact constraints, \(D_v\) (PROOF)

### 1.1 Unit powers to the integral quadratic basis

Zhang's §7 variables \(z\) collect scalar digits, redundant low-level digits, parity-substitution variables, top variables, and theta/frequency summation variables. Every unit-base exponent is an integer-valued polynomial in \(z\) of total degree \(\le2\). Such polynomials have the unique integral basis (lifting.tex (7.2))
\[
1,\qquad z_i,\qquad \binom{z_i}{2},\qquad z_i z_j\ (i<j),
\tag{1.1}
\]
of dimension \(1+2s+\binom{s}{2}\). For any integer-valued quadratic \(P\),
\[
c_0=P(0),\quad c_i=P(e_i)-P(0),\quad
d_i=P(2e_i)-2P(e_i)+P(0),\quad
e_{ij}=P(e_i+e_j)-P(e_i)-P(e_j)+P(0).
\tag{1.2}
\]
This extraction was verified exactly for \(s=1,2,3\) in the checker.

For a factor \(V^{aP(z)}\), write \(P(z)=\sum_j c_j B_j(z)\) with \(B_j\in\{1,z_i,\binom{z_i}{2},z_iz_j\}\). Then
\[
V^{aP(z)}=\prod_j (V^{a c_j})^{B_j(z)}.
\tag{1.3}
\]
The **coefficient \(a c_j\) is absorbed into the base** \((V^{a c_j})\); the exponent polynomial of the shifted pair is just the basis function \(B_j(z)\). This is the paper's canonical basis-split conversion: on \(|z_i|\le C\) every basis function satisfies \(|B_j(z)|\le C^2\), hence the original \(J_0=C^2+1\), strictly positive exponents \(B_j(z)+J_0\in[1,2J_0-1]\), and original degree addend \(3KJ_0\) per shifted pair. C9-1 replaces the uniform shift by per-pair bounds:
\[
l_j\le B_j(z)\le u_j,\qquad s_j=\max(0,1-l_j),\qquad
B_j(z)+s_j\in[1,u_j+s_j],
\tag{1.4}
\]
giving \(N'=1+E_*+\sum_j \deg_t(U_j)(u_j+s_j)\) and \(W=\sum_j(u_j+s_j)\). Here \(E_*\) is the max degree of the explicit monomial \(t^{E(z)}\) on support; it is separate from unit exponents.

**Important nuance about the C9-1 shift.** Because \(U_j^{B_j+s_j}\) is only evaluated at nodes with positive exponent, the shift may be **any** integer \(s\) with \(B_j+s\ge1\) on the full domain; \(s=1-l_j\) (possibly negative if \(l_j\ge2\)) gives the smaller bound \(u_j-l_j+1\) while the common unit factor \(U_j^s\) is undone after interpolation by a series unit power (no node inverse). For basis functions over symmetric/centered domains usually \(l_j\le1\), so published \(s_j=\max(0,1-l_j)\) and \(s=1-l_j\) coincide; for shifted positive domains the signed variant is stronger. Both are tracked in the checker. Similarly, a whole-pair representation of a polynomial \(P\) has:
- published whole bound \(W_{\rm pub}=u+\max(0,1-l)\);
- signed-shift whole bound \(W_{\rm shift}=u-l+1\), with exponent \(P+s\in[1,u-l+1]\), \(s=1-l\).

We define the strong baseline \(B_{\rm C9}=\min(W_{\rm split,\lambda=0}, W_{\rm shift})\). Pulling a constant/fixed factor completely out of the interpoland can save at most one constant pair/unit factor per base and does not change any qualitative conclusion.

### 1.2 Coordinate shift \(z_i=x_i+a_i\) and domain bounds

Suppose the exact sphere is imposed on variables \(x_1,\dots,x_k\), while the §7 working variables are translated by integers \(a_i\):
\[
z_i=x_i+a_i\quad (1\le i\le k),\qquad x_i\in\mathbb Z,\quad \sum_{i=1}^k x_i^2=J.
\tag{1.5}
\]
The remaining \(s-k\) variables are unconstrained by the sphere equality (they have their own inequality/table domains). In the integral basis on \(z\),
\[
Q_{a,J}(z):=\sum_{i=1}^k (z_i-a_i)^2-J
= \left(\sum_{i=1}^k a_i^2-J\right)
+\sum_{i=1}^k (1-2a_i)z_i
+2\sum_{i=1}^k\binom{z_i}{2}.
\tag{1.6}
\]
There are no cross terms. Thus in coefficient-vector form, with coordinates ordered \((1;\,z_i;\,\binom{z_i}{2};\,z_iz_j)\),
\[
q(a,J)=\Big(\sum a_i^2-J;\ \ 1-2a_1,\dots,1-2a_k,\ 0,\dots;\ \
\underbrace{2,\dots,2}_{k},0,\dots;\ \ 0,\dots\Big).
\tag{1.7}
\]
For unshifted \(z=x\) (\(a=0\)):
\[
q(0,J)=(-J;\ \underbrace{1,\dots,1}_{k};\ \underbrace{2,\dots,2}_{k};\ 0).
\tag{1.8}
\]
The coordinate bounds and basis ranges change with \(a\): on the exact sphere \(|x_i|\le\sqrt J\), so \(z_i\in[a_i-\sqrt J,a_i+\sqrt J]\), and the bounds on \(z_i\), \(\binom{z_i}{2}\), \(z_iz_j\) are computed on the **shifted** domain. The checker verifies (1.6) pointwise on all enumerated shifted spheres, including negative \(a_i\).

**Coefficient update.** Replacing \(P\) by \(P'=P-\lambda Q_{a,J}\), \(\lambda\in\mathbb Z\), changes integral-basis coefficients as follows:
\[
\begin{aligned}
c_0'&=c_0-\lambda\Big(\sum_{i=1}^k a_i^2-J\Big)
      =c_0+\lambda\Big(J-\sum a_i^2\Big),\\
c_i'&=c_i-\lambda(1-2a_i)\quad (i\le k),\\
d_i'&=d_i-2\lambda\quad (i\le k),\\
e_{ij}'&=e_{ij}\quad\text{(cross coefficients unchanged)},\\
c_i'&=c_i,\ d_i'=d_i\quad (i>k).
\end{aligned}
\tag{1.9}
\]
On the exact sphere \(P'(z)=P(z)\) pointwise for every integer \(\lambda\). Off the sphere \(P'\ne P\) in general; the checker found changed off-sphere box points for every sampled family. Note (1.9) shows why a translated coordinate \(a\ne0\) can leave nonzero linear coefficients \(2a_i\) after the binomial terms are eliminated (example in §2.3 below).

**Integrality.** We restrict to \(\lambda\in\mathbb Z\). Half-integral shifts such as \(\lambda=1/2\) can kill an odd \(\binom{z_i}{2}\) coefficient (e.g. \(\binom{x}{2}\) on \(x=\pm2\): \(\binom{x}{2}=(J-x)/2\) on the sphere), but produce half-integer basis coefficients: the polynomial is integer-valued on the sphere only, not on all of \(\mathbb Z^s\). That breaks the global integer-valued/exponential-sum representation used in §8 (arithmetic.tex forms integer-valued quadratics and reduces modulo \(\ell-1\)). Such rational variants would need a separate domain-restricted evaluator and are not claimed here.

### 1.3 Which exact constraints hold on the summation support?

From Zhang's §4 and §6:

- **Outer scalar sphere:** \(x\in\mathbb Z^{k_0}\), \(\sum_{j=0}^{k_0-1}x_j^2=J\) (search.tex (4.2)) is an **exact equality** on the whole query.
- **Low-level shell tables:** after redundant-digit substitution \(y=\sum_{j<m_y}B^j(v_{yj}+u w_{yj})+B^{m_y}z_y\), each active group imposes the **inequality** \(R_j\le H_{h_j}\) with rational weights cleared by \(D_{\rm w}\), not a fixed norm equality (shells.tex Lemma 6.1/§6.4). Different tuples in the table have different \(R_j\).
- **Top constraint:** one **inequality ball** \(\sum_y z_y^2\le V_*\), not an equality (shells.tex §6.4).
- **Parity substitution:** a bijection \(z'\leftrightarrow L\); it introduces no new algebraic equality beyond the linear definition already substituted out.
- **Signed-difference supports:** the two sides of a difference of indicators \(H_{\lambda_j}-H_{\lambda_{j+1}}\) are regions cut by linear inequalities (shells.tex (6.2)). On support points both sides share the same exponent polynomials and unit bases; off support the two sides cancel at the node only because all other data are identical.

Therefore the **only** automatic exact quadratic identity available for the scalar sphere is \(Q_J=\sum_{j<k_0}x_j^2-J=0\) (plus translated form (1.6) if §7 variables are shifted). Low-level/top variables contribute no quadratic identity unless an extra exact-level constraint is explicitly imposed by a separate evaluator variant. Any additional exact constraint \(Q_\ell(z)=0\) valid on the whole domain enlarges the identity lattice to \(\mathbb ZQ_J\oplus\bigoplus_\ell\mathbb ZQ_\ell\); reducing a coefficient vector \(c\) modulo that lattice means \(c\mapsto c-\sum_\ell\lambda_\ell q_\ell\), \(\lambda_\ell\in\mathbb Z\).

**When the identity may be applied (and when it may not):**

1. It must hold **pointwise on the entire domain used to bound the exponent and evaluate nodes**, including discarded high-order terms, both sides of every unsigned difference before expansion, and parity-substituted variables. A safe order is: form one compact integer-valued exponent polynomial per base and group; reduce it globally; then expand signed differences and cancel off-support at nodes.
2. The **same global transformation** must be used on both sides of a signed difference. If one side uses a support-only or side-specific simplification \(P\to P_s\) (e.g. using \(\nu^2=1\) on support \(\nu=\pm1\)), off-support points with \(\nu=0\) no longer cancel; the checker demonstrates 2/3 wrong low coefficients in such a case.
3. It is safe to use different \(\lambda\)'s for the two sides only if \(Q=0\) on the whole domain—then values on every domain point (including off-support) are unchanged—but there is no benefit and it obscures the shared-positivity check; C9-1's shared shifts/common lift require one global exponent per group.
4. A pointwise identity valid only on the support cannot be used to save pairs/bounds before off-support cancellation or to choose shifts, because strict positivity \(B_j+s_j\ge1\) and degree bounds must hold off-support too. The checker exhibits a support-only shift giving exponent \(0\le0\) off-support.
5. It cannot be applied to an **expanded** signed expression after off-support terms have been symbolically dropped/optimized separately: the cancellation is exact only while both sides retain the same exponent polynomial and same base lifts.

### 1.4 \(D_v\) dependence and \(D_v=1\) support

The elliptic-net Tate prefactors (tate.tex (5.6)–(5.7), nets.tex (3.1)) are
\[
A_j(v)=2v_j^2-v_j\sum_i v_i,\qquad B_{ij}(v)=v_iv_j,\qquad
D_v=\sum_j A_j(v)+\sum_{i<j}B_{ij}(v)
=\frac{3\sum_j v_j^2-\big(\sum_j v_j\big)^2}{2},
\tag{1.10}
\]
with unit-base exponents
\[
\begin{aligned}
W_v&:\quad \gamma\Lambda^{D_v-1}\prod_j U_j^{T_{v_j}},\qquad T_n=\binom n2,\\
C_{b,v}&:\quad \gamma\Lambda^{(b^2-1)D_v}\prod_j U_j^{T_{b v_j}-T_{v_j}}.
\end{aligned}
\tag{1.11}
\]
For affine index maps \(v(x)=v_0+\sum c_jx_j\), \(D_v\) and every \(T\) are quadratic in the sphere digits, hence produce the diagonal/cross/linear coefficients entering (1.9). Verified identities in the checker:

- \(D_v=\frac12 v^{\mathsf T}(3I-J_s)v\). It is positive definite for ranks \(s=1,2\); for \(s=3\) it is degenerate along \((1,1,1)\) with \(D_{(1,1,1)}=0\), and for \(s=4\) indefinite (\(D_{(1,1,1,1)}=-2\)). The paper's search nets have rank \(\le2\); rank 3 is included as a stress test (and illustrates a pitfall).
- \(D_v=1\): rank 1 gives \(v=\pm e_1\); rank 2 gives exactly the six vectors \(\pm e_1,\pm e_2,\pm(e_1+e_2)\). For these, \(W_v\)'s \(\gamma\Lambda\) exponent \(D_v-1\) vanishes and \(W_{e_i}=W_{e_i+e_j}=1\) (all prefactor exponents zero). In rank 3, because \(D_v\) depends only on differences, \(D_v=1\) is an infinite diagonal-translate family (24 vectors in \([-2,2]^3\)); only the basis vectors have \(W_v=1\), the translated prefactors are not trivial. Thus one cannot infer "drop the factor whenever \(D_v=1\)" from support values alone.
- Quotient exponents \(T_{bv_j}-T_{v_j}\) expand integrally as
  \[
  T_{bv}-T_v=(b^2-1)\binom v2+\frac{b(b-1)}2\,v\qquad (b\ \text{odd}),
  \tag{1.12}
  \]
  and the \(\gamma\Lambda\) exponent carries the large factor \(b^2-1\) multiplying \(D_v\) — the main source of common diagonal coefficients that the sphere identity can remove.

The checker verifies (1.10)–(1.12) for ranks 1–4 and builds concrete exponent matrices from (1.11), including \(W_v\), \(C_{3,v}\), \(C_{5,v}\), Example 3.3's chain, and rank 1/2 log-search chains.

---

## 2. Actual exponent matrices, breakpoint optimization, C9-1 comparison (TOY)

### 2.1 Objective and breakpoint search

For a base with collected exponent polynomial \(P(z)\), canonical basis-split representation uses coefficients \(c_j\) and costs (with \(K_i\le K\), uniformly \(K\) in toys; \(E_*=0\) in displayed tables)
\[
W_{\rm split}(c)=\sum_{j:\,c_j\ne0}(u_j+s_j),\qquad
N'=1+E_*+K\,W_{\rm split}.
\tag{2.1}
\]
Coefficients are absorbed into base series \([V^{c_j}]_K\), so pair bounds depend on the basis function \(B_j\) only, not on \(|c_j|\). Reducing by \(P'=P-\lambda Q\) replaces \(c_j\to c_j-\lambda q_j\). Since each term is absent only at the integer ratio \(\lambda=c_j/q_j\), the minimum of \(W_{\rm split}(\lambda)\) over \(\lambda\in\mathbb Z\) is attained at
\[
\lambda\in\{0\}\cup\Big\{\frac{c_j}{q_j}\in\mathbb Z:\ q_j\ne0,\ q_j\mid c_j\Big\}.
\tag{2.2}
\]
There are at most \(\dim+1\) candidates. The checker enumerates them and also computes the minimum of the convex piecewise-linear coefficient proxy \(\sum_j w_j|c_j-\lambda q_j|\) at integers adjacent to the breakpoints \(c_j/q_j\).

Two auxiliary metrics accompany every family:
- **bit metrics** of the coefficient vector: `max_abs`, `max_bits`, `sum_bits`, and `pow_cost` \(=\sum_{c_j\ne0}\big(\lfloor\log_2|c_j|\rfloor+\mathrm{popcount}(|c_j|)-1\big)\) (binary exponentiation cost in truncated multiplications to form \([V^{c_j}]_K\), ignoring the one-time inverse per negative sign);
- **positivity**: \(\min_z(B_j(z)+s_j)\ge1\) for every active pair on the full domain (checked explicitly at each domain point in interpolation tests), plus reduced exponent equality \(P'(z)=P(z)\) at every domain point.

The strong C9-1 baseline per base is
\[
B_{\rm C9}=\min\Big\{\underbrace{\sum_{j:c_j\ne0}(u_j+s_j)}_{\lambda=0\text{ split}},\ 
\underbrace{u-l+1}_{\text{whole signed-shift}}\Big\},
\tag{2.3}
\]
with \(l=\min_D P,\ u=\max_D P\). Because \(P'=P\) on the exact sphere domain, \(l,u\) and the whole-pair bound are unchanged by reduction; only the split representation can improve. Conversely, whole-pair range bounds are not always available cheaply in high dimension; in the small enumerated toys both are computed exactly, giving a deliberately strong baseline.

### 2.2 Rank-1 Example 3.3 chain

Chain from Example 3.3 (\(E:y^2=x^3+x+1/\mathbb F_{13}\), \(P=(4,2)\) order 9; endpoints \(A=(0,1,4,9)\), differences \(b=(1,3,5)\)). For the order-net chain terms \(\Omega(v)\) with \(v=i e_1\), \(i=10+x\), \(k=1,J=4\) (\(x=\pm2\)), the three gamma-exponent polynomials are actually identical:
\[
P_\gamma^{(j)}(x)=20063+4151x+390\binom x2,\quad j=0,1,2,
\]
while the \(U_1\) exponents differ slightly:
\[
P_{U_1}^{(0)}=9896+2062x+195\binom x2,\quad
P_{U_1}^{(1)}=9906+2063x+195\binom x2,\quad
P_{U_1}^{(2)}=9936+2066x+195\binom x2.
\]
Identity: \(q=-4+x+2\binom x2\). For the gamma row, integer breakpoints are \(\{0,195,4151\}\) (plus non-integral breakpoint \(-20063/4\)):
- \(\lambda=0:\ W=9,\ N=19,\ \max|c|=20063,\ \sum\text{bits}=37,\ \text{pow}=51\);
- \(\lambda=195:\ W=6,\ N=13,\ \max|c|=20843,\ \sum\text{bits}=27,\ \text{pow}=39\);
- \(\lambda=4151:\ W=4,\ N=9,\ \max|c|=36667,\ \sum\text{bits}=29,\ \text{pow}=43\).

The degree optimum is \(\lambda=4151\), reducing the polynomial to \(36667-7912\binom x2\) (linear coefficient killed, binomial reduced but nonzero, coefficient bits grow by 1). It beats both the \(\lambda=0\) split and the whole-shift bound (whole range \(12931\le P\le28755\) gives \(W_{\rm shift}=15825\)); \(W_{\rm split}=9\) was already far smaller than whole-pair, and reduction cuts it to 4. The \(L^1\)-coefficient proxy chooses \(\lambda=195\) (pow cost 39 < 43) — an explicit degree-vs-bit-growth tradeoff. The same pattern holds in the 2-digit version \(i=10+x_1+5x_2\) with \(k=2,J=5\): gamma/U1 rows \(W:24\to19\), \(N:49\to39\), beating \(B_{\rm C9}=24\) (whole range is huge). Rank-2 log-search \(v=(i,-1)\), \(i=10+x_1+5x_2\), gives the same \(W:24\to19\), \(N:49\to39\) for its gamma/U1 rows; the \(U_2\) exponent is constant \(T_{-1}=1\) (one constant pair, \(W=1,N=3\), unchanged).

### 2.3 Pure small nets, rank 2/3, and coordinate shift

Exponent matrices printed in the output:
- Rank 2, \(v=(z_1,z_2)\), sphere \(k=2,J=5\):
  \(D_v-1=-1+z_1+z_2+2\binom{z_1}{2}+2\binom{z_2}{2}-z_1z_2\);
  \(8D_v=8z_1+8z_2+16\binom{z_1}{2}+16\binom{z_2}{2}-8z_1z_2\).
- Rank 3, \(v=(z_1,z_2,z_3)\), sphere \(k=3,J=6\):
  \(D_v-1=-1+\sum z_i+2\sum\binom{z_i}{2}-\sum_{i<j}z_iz_j\).

Results (K=2, E*=0):

| family | \(\lambda^*\) | \(W_{\rm split,0}\) | \(W_{\rm red}\) | \(B_{\rm C9}\) | \(N_{\rm split,0}\to N_{\rm red}\) | \(N_{B_{\rm C9}}\) | max bits / pow cost (orig→red) |
|---|---:|---:|---:|---:|---:|---:|---|
| R2 pure \(W_v\) gamma | 1 | 24 | 6 | 5 | 49→13 | 11 | 2→3 / 2→2 |
| R2 pure \(C_{3,v}\) gamma | 8 | 23 | 6 | 23 | 47→13 | 47 | 5→6 / 17→9 |
| R2 pure \(C_{5,v}\) gamma | 24 | 23 | 6 | 23 | 47→13 | 47 | 6→7 / 27→14 |
| R3 pure \(W_v\) gamma | 1 | 43 | 16 | 9 | 87→33 | 19 | 2→3 / 3→3 |
| R3 pure \(C_{3,v}\) gamma | 8 | 42 | 16 | 42 | 85→33 | 85 | 5→6 / 30→15 |
| R3 pure \(W_v\) \(U_1\) | 0 | 4 | 4 | 4 | 9→9 | 9 | 1→1 / 0→0 |
| R3 pure \(C_{3,v}\) \(U_1\) | 0 | 9 | 9 | 9 | 19→19 | 19 | 4→4 / 5→5 |

Mechanisms:
- For \(C_{3,v}\), \(\lambda=8\) kills all three binomial and all three linear sphere coefficients simultaneously (they are equal across coordinates, matching \(q\)'s 2 and 1), leaving only three cross pairs and one constant pair: \(W=15+1=16\), vs split 42 and huge whole-pair range 65. Strong genuine win.
- For pure \(W_v\) rank 3, the same \(\lambda=1\) gives \(W=16\) vs split 43, but whole-pair signed-shift bound is \(W_{\rm shift}=8+1=9\) (\(P'=5-\sum_{i<j}z_iz_j\) values lie in an interval of width 8), beating reduced 16. Loss vs optimized baseline.
- \(U_1\) exponents like \(\binom{z_1}{2}\) have odd binomial coefficient (q's binomial coefficient is 2), and any nonzero \(\lambda\) affects **all** sphere coordinates, creating binomial/linear pairs on \(z_2,z_3\); thus \(\lambda^*=0\).

**Coordinate-shift test:** take \(P_\gamma=D_z(z)-1\) with \(z=x+a\), sphere \(k=3,J=6\) (so the polynomial in \(z\) is fixed, the identity changes as (1.6)):
- \(a=(0,0,0)\): \(q=(-6;1,1,1;2,2,2)\). \(\lambda=1\): coeffs become \(+5-\sum_{i<j}z_iz_j\), \(W:43\to16\), \(N:87\to33\), \(B_{\rm C9}=9\).
- \(a=(1,0,0)\): \(q=(-5;-1,1,1;2,2,2)\). \(\lambda=1\) leaves linear coefficient \(+2z_1\), so \(W:51\to29\), \(N:103\to59\), \(B_{\rm C9}=17\). Shifted basis bounds also change.
- \(a=(1,-1,0)\): \(q=(-4;-1,3,1;2,2,2)\). \(\lambda=1\) leaves linear coefficients \(2z_1-2z_2\), \(W:58\to38\), \(N:117\to77\), \(B_{\rm C9}=21\).

Thus translating the coordinates away from the sphere center leaves residual linear pairs \(+2a_i z_i\) after binomial elimination: shift worsens both baseline and reduced costs. To get the clean elimination one must use sphere-centered coordinates (or account for the translated identity (1.6)).

### 2.4 Sphere-embedded C9-1 pair family and controls

**Embedded C9-1 pair** \(P=d_1d_2+2x\), \(d_1,d_2\in\{0,\dots,4\}\), exact \(x^2=J\) (so \(x=\pm m\), \(J=m^2\)), full domain \(25\times2\) points plus \(x\) is variable 0:
\[
P=2x+d_1d_2,\qquad q=-J+x+2\binom x2.
\]
Integer breakpoint from \(2x\) vs \(q_x\) is \(\lambda=2\), giving \(P'=2J-4\binom x2+d_1d_2\).

| \(J\) | \(\lambda^*\) | \(W_{\rm split,0}\) | \(W_{\rm red}\) | \(B_{\rm C9}\) | max bits (orig→red) | sum bits | pow cost |
|---:|---:|---:|---:|---:|---|---:|---|
| 1 (\(m=1\)) | 0 | 20 | 20 | 20 | 2→2 | 3→3 | 1→1 |
| 4 (\(m=2\)) | 2 | 22 | 21 | 22 | 2→4 | 3→8 | 1→5 |
| 9 (\(m=3\)) | 0 | 24 | 24 | 24 | 2→2 | 3→3 | 1→1 |
| 16 (\(m=4\)) | 0 | 26 | 26 | 26 | 2→2 | 3→3 | 1→1 |

At \(J=4\), \(\lambda=2\) gains one degree unit (\(N:45\to43\), \(W:22\to21\)) but grows coefficients to \(8-4\binom x2+d_1d_2\) (max bits 2→4, pow cost 1→5); the \(L^1\) proxy prefers \(\lambda=0\). For \(m\ge3\) the new \(\binom x2\) pair is as expensive/more expensive than the killed linear pair, so best integral \(\lambda=0\) (for exactly rational \(m=1,3\) ties; at \(m=4\) nonzero \(\lambda\) worsens). This is a clean breakpoint/threshold control.

**Original C9-1 families have no exact sphere identity.** B3-1 \(P=d_{10}d_{11}+z\) (\(d_{10},d_{11}\in0..4,z\in-1..1\)) and B3-2 \(P_1=\nu k+l,\ P_2=k^2-l\) impose no exact quadratic equality on their digits. The identity lattice is \(\{0\}\), so \(\lambda=0\) only; costs are unchanged: B3-1 split \(W=20,N=41\), whole-shift \(B_{\rm C9}=19,N=39\); B3-2 \(P_1\) split \(W=12,N=25,B_{\rm C9}=11,N=23\); \(P_2\) split \(W=11,N=23,B_{\rm C9}=7,N=15\). These are the "no reduction possible" controls.

**Other controls (all \(\lambda^*=0\)):**
- odd binomial \(P=\binom x2\), \(k=1,J=4\): coefficients \(+1\cdot\binom x2\); breakpoints only \(\{0\}\) and non-integral \(1/2\); reducing with \(\lambda=\pm1\) creates linear/constant pairs and/or changes binomial sign; \(W=3\) unchanged.
- cross only \(P=x_1x_2\), \(k=2,J=5\): \(q\) has zero cross coefficient, so any \(\lambda\ne0\) only adds \(\binom{x_1}{2},\binom{x_2}{2},x_1,x_2\) and constant pairs; \(W=5\) at \(\lambda=0\) worsens for all \(\lambda\ne0\).
- linear only \(P=x_1\), \(k=2,J=5\): \(\lambda=1\) kills \(x_1\) but creates \(x_2\), both binomials and a constant: \(W:5\to14\) (\(N:11\to29\)); \(\lambda=0\) optimal.

**Family summary:** 45 optimized base-exponent rows; 29 strictly beat \(\lambda=0\) basis-split; 24 strictly beat \(B_{\rm C9}\); 13 tie; 8 lose; 28 have max coefficient bit growth; 162 candidates evaluated in ~0.003 s. The 24 wins are concentrated in families where (i) equal diagonal coefficients across all sphere coordinates allow simultaneous binomial+linear elimination and (ii) coefficients are large enough that the split baseline beats whole-pair (e.g. \(C_{b,v}\) gamma rows, Example 3.3 chain rows, 2-digit log-search rows); losses occur for rank-3 pure \(W_v\) and two-base signed-difference families where a whole-pair signed-shift bound is already tighter.

### 2.5 Exhaustive small-coefficient grid on exact sphere \(k=2,J=5\)

All polynomials \(P=c_0+a_1x_1+a_2x_2+b_1\binom{x_1}{2}+b_2\binom{x_2}{2}+e\,x_1x_2\) with \(c_0\in[-2,2]\), \(a_i,b_i\in[-2,2]\), \(e\in\{-1,0,1\}\): **9,375** polynomials (1 zero). Basis weights on the 8 integer points of \(x_1^2+x_2^2=5\): \(w(1)=1,\ w(x_i)=5,\ w(\binom{x_i}{2})=4,\ w(x_1x_2)=5\). Identity \(q=-5+x_1+x_2+2\binom{x_1}{2}+2\binom{x_2}{2}\).

Exact counts:
- strict improvement over \(\lambda=0\) basis-split: **6,204 / 9,374** nonzero polynomials (66.2%);
- strictly beats \(B_{\rm C9}\): **2,210** (23.6%);
- ties \(B_{\rm C9}\): **1,224** (13.1%);
- loses to \(B_{\rm C9}\): **5,940** (63.4%);
- nonzero optimal \(\lambda\): 6,204; unique best \(\lambda=0\): 1,802; ties between integer \(\lambda\)'s: 3,792 (many because q coefficients all share divisors and killing one term may trade equal weights);
- no integer breakpoint other than 0: 134;
- max coefficient bit length grows under the chosen optimum: **5,460**.

Thus sphere reduction is frequently better than optimizing the coefficients only in the canonical split, but the stronger whole-pair signed-shift bound dominates most random polynomials. The grid optimization took 0.14 s for 27,194 candidate evaluations.

---

## 3. Exact coefficient tests and negative controls (TOY)

All tests use the exact ring/series/interpolation routines of `codex9_interpolation_check.py` (Newton interpolation over \(R\), unit node differences, truncated series inversion, late division). For a model, direct reference \(S_{\rm ref}=\sum_z w(z)\prod_b V_b(t)^{P_b(z)}\bmod t^{K+1}\) uses signed series powers (unit bases); the reduced construction uses basis-split pairs with coefficient-absorbed bases, C9-1 shifts \(s_j=\max(0,1-l_j)\), node evaluation with positive powers \(B_j(z)+s_j\ge1\), interpolation on \(N'=1+\sum K(u_j+s_j)\) nodes, then one common-series undo \(U_{\rm sh}^{-1}\).

### 3.1 List of exact interpolation cases

| case | ring, K | domain / exponent / reduction | reduced \(N'\) | baseline \(N\) | result |
|---|---|---|---|---|---|
| **IZ1** | \(\mathbb Z/289\), \(K=2\) (16 nonzero nodes) | \(k=1,J=4\), \(x=\pm2\), weights \(x+3\); \(P=x^2-1\), \(q=-4+x+2\binom x2\), \(\lambda=1\to P'=3\) (single constant pair, base \(U^3\), shift 0) | **3** | split \(\lambda=0:\ 19>16\) infeasible; whole signed-shift: 3 (\(s=-2\)) | Low coefficients \(=D_{\rm w}S_{\rm ref}\) for \(D_{\rm w}=34=17\cdot2\) (\(D'=2\)); divisible by 17; multiply by \(2^{-1}=9\bmod17\) recovers \(S_{\rm ref}\bmod17\). Whole baseline also verified. |
| **IZ2** | \(\mathbb Z/289\), \(K=2\) | \(k=2,J=5\) (8 pts); \(P=x_1^2+x_2^2+2x_1=x_1\cdot3+x_2+2\binom{x_1}{2}+2\binom{x_2}{2}\), \(\lambda=1\to P'=2x_1+5\); pairs \(x_1\) coeff 2 (shift 3), constant coeff 5 (shift 0), \(U_{\rm sh}=U^6\) | **13** | split \(\lambda=0:\ 37>16\); whole signed-shift (\(l=1,u=9\)): 19>16 | **Reduced fits the 16 residues of Z/289 while both C9-1 baselines exceed capacity.** Low \(=34\,S_{\rm ref}\), divisible 17, recovered mod 17 with \(D'=2\). |
| **IZ3** | \(\mathrm{GR}(27,5)\), \(K=2\) (242 nonzero nodes) | Example 6.2 two-level cleared weights \(D_{\rm w}=9\) and \(18\); 625 label pairs \((d_{10},d_{20},d_{11},d_{21})\in\{0..4\}^4\) × sphere \(x=\pm2\) (1250 pts); \(P=d_{10}d_{11}+x^2-1\), \(\lambda=1\to d_{10}d_{11}+3\) | **37** | split \(\lambda=0:\ 53\); whole signed-shift (\(s=-2\)): **35** | Low \(=D_{\rm w}S_{\rm ref}\bmod27\), divisible by 9, recovered mod 3 for both \(D'=1\) and \(D'=2\) (\(D_{\rm w}=18=9\cdot2\)); whole-pair baseline (35) also verified; reduced is 2 nodes worse than whole baseline. |
| **IZ4** | \(\mathrm{GR}(27,5)\), \(K=2\) | signed difference \(H_A-H_B\) on \(\nu\in\{-1,0,1\}\), sphere \(x_1^2+x_2^2=5\) (24 pts); bases \(V=1+t, W=1-t+t^2\); \(P_V=x_1^2+x_2^2+2x_1+\nu x_1\) (\(\lambda=1\to5+2x_1+x_1\nu\)), \(P_W=x_1x_2+\nu^2\) (\(\lambda^*=0\)) | **43** | split \(\lambda=0:\ 67\); \(B_{\rm C9}=39\) (whole shifts) | Low \(=9\,S_{\rm ref}\bmod27\), divisible by 9, recovered mod 3. Off-support (\(\nu=0\)) reduced values equal original at all 8 points and side A/B cancel. Reduced beats split but loses to \(B_{\rm C9}\). |

Summary counts printed by the checker: **5** reduced interpolation constructions, **2** whole-pair baseline constructions, **5** late-division recoveries mod \(p\), **3** tests with \(D'\ne1\) (\(D_w=34=17\cdot2\) in Z/289 twice, \(D_w=18=9\cdot2\) in GR(27,5)), **36** low-coefficient equality checks counted, 0 failures. Nonunit/zero node values arise in the GR(27,5) series (e.g. \(U_0=1+t+3Xt^2\), and \(V=1+t\) has \(V(2)=0\) in characteristic 3); only strictly positive exponents are evaluated at nodes, so they cause no problem. The common shift undo is a unit series over \(R[t]/(t^{K+1})\) (constant term unit), not a node inverse.

### 3.2 Negative controls

- **Off-sphere (IZ1, IZ2):** applying the reduced exponent on another sphere changes values. IZ1: reduced constant 3 vs true \(P=x^2-1=8\) at \(x=\pm3\) (\(J'=9\)): 2/3 low coefficients differ. IZ2: at \(J'=10\) both 2/3 low coefficients and 8/8 pointwise node values at \(\lambda=2\) differ.
- **Premature support-only substitution after expansion (IZ4):** on IZ4, \(Q_s=\nu^2-1\) vanishes on support \(\nu=\pm1\) but not at off-support \(\nu=0\). Replacing \(P_W\) by \(P_W-Q_s=x_1x_2+1\) on **side A only** (where it equals \(P_W\) on support) changes off-support \(\nu=0\) exponents (example \(P_W=2\) vs \(P_{Ws}=3\) at \((-2,-1,0)\)), breaks cancellation with side B, and gives **2/3 wrong low coefficients**. Applying the same support-only substitution to both sides would still cancel off-support algebraically, but risks positivity/degree bounds: for \(P=\nu\), the support-only equivalent \(P_s=\nu+2(\nu^2-1)\) equals \(P\) on \(\nu=\pm1\) yet has value \(-2\) at \(\nu=0\); with the support shift \(s=2\) the off-support shifted exponent is \(0\le0\), violating strict positivity.
- **Global exact-sphere reduction preserves off-support cancellation:** because \(Q_{0,5}=0\) on all 24 IZ4 domain points (including \(\nu=0\)), the reduced polynomials have identical values on both sides at off-support; side A and side B node sums on \(\nu=0\) are equal (checked), and the combined interpolated low coefficients match the direct reference exactly.

---

## 4. Ball aggregation interaction (PROOF + TOY)

Ball aggregation replaces the exact sphere point mass \(\mathbf 1_{\|x\|^2=J}\) by the inequality \(\|x\|^2\le J\) (C10_BALL_AGGREGATION_OPTION.md). For a base exponent \(P\) and \(P'=P-\lambda Q_J\) with \(Q_J=\sum x_i^2-J\):

- On the boundary shell \(\|x\|^2=J\), \(P'=P\). On every interior point \(\|x\|^2<J\), \(Q_J<0\), so \(P'\ne P\) whenever \(\lambda\ne0\) and \(Q_J\) has nonzero coefficient. The ball summand changes. Checker (k=1,J=4): exact sphere points \(x=\pm2\) unchanged; all 3 interior points \(-1,0,1\) changed (\(P=0,-1,0\) vs \(P'=3\)); the truncated ball sum differs in 2/3 low coefficients over Z/289.
- Even solution representations contributing to the ball multiplicity need not lie on the boundary: for \(B=5,k=3,J=12\), the two representations \((2,-2,1)\) and \((-3,-1,1)\) of scalar 17 have norms 9 and 11, both \(<12\). So the fixed-\(J\) identity fails even on contributing representations.
- **No inequality-compatible quadratic reduction survives for general balls.** A quadratic \(R\) usable as an identity on the whole ball must vanish on all integer points of the ball. For \(J\ge2\), the ball contains \(0,\pm e_i,\pm e_i\pm e_j\), which determine constant, linear, diagonal and cross coefficients of a quadratic uniquely: evaluation rank equals full basis dimension (checker: k=2,J=2 rank 6/6; k=3,J=2 rank 10/10), so only \(R=0\). Exception: the tiny ball k=2,J=1 has 5 points, rank 5/6, with one-dimensional kernel spanned by \(x_1x_2\) (it also vanishes on the exact sphere \(J=1\)); this is an accidental small-J cross identity, not a sphere-radius identity, and gives no general reduction of the quadratic form \(Q_J\).
- **Separate variants:** one may decompose a ball query shell-by-shell \(J'=0,\dots,J\) and apply the exact-sphere identity with \(Q_{J'}\) separately on each shell (checker: k=1,J=4 shells give constants \(-1,0,3\), requiring three different reduced polynomials). That loses the single-query ball-aggregation saving/multiplicity theorem and reintroduces radius scans. Alternatively keep exact-sphere queries for groups where reduction is useful, and use ball aggregation only with unreduced exponents or in separate evaluator variants. No uniform ball-compatible reduction is available.

---

## 5. Full cost accounting and stopping rules

### 5.1 Optimization time and lattice complexity

- One identity, one base polynomial: breakpoints \(\le\dim+1=O(s^2)\); each candidate evaluation scans \(\dim\) coefficients. With \(s=O(\sqrt n)\), naive cost is polynomial in \(n\) and negligible relative to \(D_*=2^{O(\sqrt n)}\); measured 0.144 s for all 27,372 candidates including the 9,375-polynomial grid and interpolation optimizations.
- If \(h>1\) independent exact constraints exist, minimizing the basis-split cost over \(\lambda\in\mathbb Z^h\) is an integer lattice/CVP-type optimization whose candidate set is no longer one-dimensional; the number of cells/breakpoints can grow much faster, and cost evaluation needs coefficient bit lengths. We make no claim that general lattice optimization is cheap; for h=1 the breakpoint method is exact and simple.
- The coefficient-weighted \(L^1\) proxy is convex in 1D and also solved at breakpoints; in higher dimension it is an integer linear program.

### 5.2 Bit growth, base powers, denominators, common factor

- **Coefficient growth:** \(c_j'=c_j-\lambda q_j\) with \(\lambda=c_i/q_i\) at an integer breakpoint. Since nonzero \(q_j\in\{\pm1,2\}\) or \(\sum a_i^2-J\) on the constant coordinate, \(|\lambda|\le\max_i|c_i|\) for unit/2 coordinates, and the constant coefficient can grow to \(|c_0|+|\lambda|\,|J-\sum a_i^2|=O(|c_0|+J\max|c_i|)\). Bit length grows by \(O(\log J+\log\max|c|)\), at most a few bits in the small toys (observed +1/+2 bits in 28/45 family rows; max bits grew in 5,460/9,374 grid polynomials). In the worst case coefficient bit lengths remain polynomial in \(n\) (the original coefficients already have polynomial bit length).
- **Effect on \(W,N'\):** in the canonical basis-split construction the coefficients \(c_j'\) are absorbed into base series \([V^{a c_j'}]_K\); the exponent polynomials are just \(B_j(z)\) with bounds \(u_j+s_j\). Hence coefficient bit growth increases the one-time cost of forming the base series and node base values by \(O(\log|c_j'|)\) truncated/ring multiplications, but **does not directly increase \(W\)** or the interpoland degree. If one kept a whole exponent polynomial with coefficients in the exponent instead, large coefficients would multiply \(u\), which is why the split + coefficient absorption representation is essential.
- **Denominators:** rational shell weights are cleared before §7 into \(D_{\rm w}=p^eD'\), \(p\nmid D'\), with modulus \(M_0=p^{e+1}\). Exponent reduction operates on integer unit exponents, not scalar weights: \(D_{\rm w}\) and the scalar weight tables are unchanged. The late-division pipeline remains: interpolate, undo common factor, take representatives mod \(M_0\), check divisibility by \(p^e\), divide, reduce mod \(p\), multiply by \((D'\bmod p)^{-1}\). Both \(D'=1\) and \(D'\ne1\) cases passed (Z/289 \(D_{\rm w}=34=17\cdot2\); GR(27,5) \(D_{\rm w}=18=9\cdot2\)).
- **Common-factor formation/undo:** each active basis pair \(j\) has shift \(s_j=\max(0,1-l_j)\); the common factor is \(U_{\rm sh}=\prod_j W_j^{s_j}\bmod t^{K+1}\). Forming it costs \(\sum_j O(\log(2+s_j))\) truncated multiplications for the powers plus \(O(r_0)\) products; undoing needs one series inversion of a unit series plus one truncated multiplication of the \(K+1\) low coefficients. Reduction changes which pairs exist and their shifts: eliminating a binomial pair removes its shift; adding a linear constant-coefficient pair changes \(U_{\rm sh}\). Example IZ2 reduced pairs \((x_1: \text{coeff }2,\text{ shift }3)\), \((1:\text{ coeff }5,\text{ shift }0)\) give \(U_{\rm sh}=([U^2])^3=U^6\); the \(\lambda=0\) split has more pairs and shifts. This work is \(O(r_0+\sum\log s_j)\) truncated multiplications \(=D_*\)-hidden and per group.
- **Explicit \(N\) and \(W\):** tables above give exact \(W\) and \(N'\) for all families; reducing often cuts \(W,N\) substantially on wins (e.g. \(W:23\to6\) and \(N:47\to13\) for rank-2 \(C_{3,v}\); \(W:42\to16\), \(N:85\to33\) for rank-3 \(C_{3,v}\)), but sometimes loses to \(B_{\rm C9}\) (rank-3 \(W_v\): 16 vs 9; IZ3: 37 vs 35; IZ4: 43 vs 39). The explicit monomial \(t^{E}\) degree \(E_*\) is unaffected by unit-exponent reduction; if \(E(z)\) is constant on the sphere (e.g. \(z^2=J\)), \(t^{E}=t^J\) still has degree \(J\), though its \(\lambda^{e_j}\)-basis pairs can be reduced separately.
- **Leading constant / hidden factors:** the paper's leading complexity comes from the \(Y\)-exponents in the two displayed cost rows; \(N,W,r_0\), bit lengths, optimization and common-factor work enter through \(D_*=2^{O(\sqrt n)}\) factors or suppressed polynomial factors \(D_*(K^4+NK+N^3+K+N)\). Therefore all observed savings/losses change constant factors or hidden subdominant terms only. The leading \(L\)-constant \(\sqrt{12}\) is unchanged and no practical 256-bit/ECDLP or \(O(n^{1/3})\) claim follows. Fixed-schedule numerical floors from the C9-1 review would need recomputation if the exact constants change, but remain conditional toy arithmetic.

### 5.3 Stopping rules

Stop or set \(\lambda=0\) when any of the following holds:

1. **No exact quadratic identity valid on the entire domain** (no sphere equality, support-only identity, expanded sign sides, or ball inequality with interior points). In particular ball aggregation must not use \(Q_J\); only shell-by-shell separate variants work.
2. **The required multiplier is non-integral** (e.g. odd \(\binom{z_i}{2}\) coefficient vs \(q\)-coefficient 2, or unequal diagonal coefficients across sphere coordinates), because rational exponents break the global integer-valued quadratic form and may produce zero/negative/undefined powers at nonunit nodes.
3. **Reduced basis-split cost does not beat the C9-1 optimized baseline** \(B_{\rm C9}=\min(\text{split}_0,\text{whole signed-shift})\). If the strongest reduction only moves weight into other basis functions (new constant/linear/cross pairs) or loses to a whole-pair range bound, stop. In the grid this happens in 5,940/9,374 cases; on actual families in 8/45 rows (including rank-3 pure \(W_v\), coordinate-shifted cases, embedded C9-1 \(J\ge9\), IZ3/IZ4 vs whole-pair).
4. **Coefficient bit growth and base-powering/common-factor overhead outweigh the degree savings** (e.g. embedded C9-1 \(J=4\): W 22→21 but pow cost 1→5 and max bits 2→4; \(L^1\) proxy selects \(\lambda=0\)). Because base exponentiation is repeated per node/precomputation, an objective should price bit growth as well as \(W\).
5. **Full-domain positivity/bounds or off-support cancellation fails** (support-only shortcut after expansion, side-specific reductions, or bounds computed only on support). The global identity with shared lift and same shift on both sides is required.
6. **Multiple exact constraints make lattice optimization/bit growth expensive** relative to the hidden \(D_*\)-level saving; in that case fall back to the trivial \(\lambda=0\) or a single constraint with small breakpoint set.
7. If a ball query is being used for its multiplicity/query-saving identity, do not apply sphere reduction; use exact-sphere queries or accept shell-by-shell reversion.

---

## 6. Caveats

- **Toy evidence only:** rings Z/289, GR(27,5), small integer domains (8–1250 points), synthetic small nets; not Zhang's full theta/Gaussian evaluator. The checker does not implement elliptic curve nets as actual point/division-polynomial arithmetic from a curve (it implements the exact Tate prefactor exponent formulas (1.11)), nor §8 CRT/interval sums.
- **Enumerated exact bounds:** toys compute basis ranges by enumerating the full domain; in the real algorithm bounds \(l_j,u_j\) for basis elements and whole pair ranges must be derived rigorously. Whole-pair bounds \(B_{\rm C9}\) are deliberately strengthened with signed shifts \(s=1-l\) and constant absorption; if the intended comparison is only C9-1's published \(s_i=\max(0,1-l_i)\), reductions look better in some rows (e.g. rank-3 pure \(W_v\): reduced 16 vs published split 43 but still loses to signed whole 9). Both values are printed.
- **Bit metrics are proxies:** binary exponentiation count of base powers and max coefficient bits are not a full bit-operation model of the whole ring/series arithmetic; coefficient growth could interact with auxiliary-primality/CRT costs if implemented differently. In the canonical coefficient-absorbed split, \(W\) itself stays coefficient-independent, which bounds the direct §8 integer-reconstruction regrowth.
- **Rank-3 \(D_v\) degeneracy:** rank 3 is not used in the paper's main rank-\(\le2\) search; its \(D_v\) has a radical line \((1,1,1)\) and indefinite rank \(\ge4\) extension, included only as stress/control. \(D_v=1\) in rank 3 contains infinite diagonal translates, so "\(D_v=1\) support" must not be read as "prefactor is trivial" outside the normalized \(e_i,e_i+e_j\) vectors.
- **Explicit \(t^E\)** is kept degree \(E_*\); its \(\lambda^E\) basis pairs and any sign exponents \((-1)^{\sigma(z)}\) (arithmetic.tex line 26) were not jointly optimized here; applicable only if their quadratic exponent forms are included as separate unit bases and their shifts/bounds handled.
- **No formal verification**; local algebra derivation plus exact toy checks. No claim about the rest of Zhang's proof, no ECDLP or \(O(n^{1/3})\) claim.

---

### File list
- `C10_QUADRATIC_EXPONENT_OPTION.md`
- `c10_quadratic_exponent_toy.py`
- `c10_quadratic_exponent_output.txt`
