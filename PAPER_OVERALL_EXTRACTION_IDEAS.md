# Overall extraction from Zhang's \(L[1/2]\) preprint, and adaptation leads for the practical prime-field cube-root goal

Date: 16 December 2026. Scope: synthesis only; no new algorithm or ECDLP claim.
Sources read: `RESEARCH_LOG.md` Sec.281; `ec_dlog_sqrt12_full.txt` (full extracted text); `ec_dlog_sqrt12_first8.txt`; `OPEN_PROBLEM_AND_PAUSE.md`; tail of `RESEARCH_FRONTIER_STATUS_20261215.md`; `FRESH_20_RESULTS_SUMMARY.md`; `EXHAUSTION_STATUS_AND_REOPENING_CRITERIA.md`; and the prior route notes cited below.

**Notation warning.** Zhang writes \(n=3+\lceil\log_2 q\rceil\) for the **bit length** of the field size, whereas our workspace writes \(n\) for the **group order / field size**. This note writes \(b\) for Zhang's \(n\) (so \(q\le 2^{b-3}\) up to rounding, \(b=\Theta(\log q)\)), and writes \(n_{\rm grp}\) for our cube-root parameter. Thus \(B=n_{\rm grp}^{1/6}\), \(N=B^2=n_{\rm grp}^{1/3}\), while Zhang's \(Y\) is \(2^{\Theta(\sqrt{b\log b})}\). All exponents below are base 2 unless stated.

---

## 0. Bottom line

1. **The paper is a complete-looking direct scalar-search algorithm, not index calculus.** It avoids factor bases and Semaev decomposition entirely: it builds a rank-\(s\) elliptic-net weight that is nonzero exactly when \([i]P=Q\), represents \(i\) by a short vector of base-\(B\) digits, and uses theta/Gaussian lattice sums to aggregate the weight over digit spheres without enumerating them. Section 4 gives digit isolation and successive digit recovery; Sections 5–9 evaluate the aggregate; Section 10 proves a single-tape bit bound.

2. **Its asymptotic time is \(L_q[1/2,\sqrt{12}]\), with space \(D^*Y^2\) bits.** Here
   \[
   \log_2 T\le (\sqrt{12}+o(1))\sqrt{b\log_2 b},\qquad
   \log_2 Y\sim \frac{b}{d},\qquad
   d=\left\lceil\sqrt{\frac{12b}{\lceil\log_2 b\rceil}}\right\rceil ,
   \]
   and \(D^*\) denotes any fixed product/power of factors \(2^{O(\sqrt b)}\). Formally \(L_q[1/2]\) is \(q^{o(1)}\) and hence eventually \(o(q^{1/3})\), but it is **not** a practical cube-root algorithm: the \(o(1)\) and the \(D^*\) factors hide \(\Theta(\sqrt b)\)-bit additive terms and enormous table/array constants. At \(b=256\), using the paper's exact integer parameters, the dominant local-node term alone already has exponent about \(176\) bits, versus \(b/3=85.3\) for \(q^{1/3}\) and \(128\) for rho; \(Y\approx 65537\), \(Y^2\approx 2^{32}\), and Lemma 6.1 tables have \(\Theta(hB^2)\) entries (billions to \(>10^{11}\) entries at this size). The leading terms cross below \(b/3\) only around \(10^3\) bits even after dropping \(D^*\); \(D^*\) and constants push this further.

3. **Leading constant provenance is precise.** With \(d\sim \alpha\sqrt{b/\log_2 b}\):
   \[
   \frac{\log_2 Y}{\sqrt{b\log_2 b}}\to\frac{1}{\alpha},\qquad
   \frac{d\log_2 b}{2\sqrt{b\log_2 b}}\to\frac{\alpha}{2},
   \]
   and the total exponent is
   \[
   \max\left\{\frac{10}{\alpha},\ \frac{6}{\alpha}+\frac{\alpha}{2}\right\}.
   \]
   The second term dominates at \(\alpha=\sqrt{12}\) and has value \(\sqrt{12}\); the single-tape array term gives \(10/\sqrt{12}=2.887<\sqrt{12}\). At the optimum the local term is split equally: \(6/\sqrt{12}=\sqrt3\) from \(Y^6\) and \(\sqrt{12}/2=\sqrt3\) from \(b^{d/2}\). Eliminating the single-tape overhead alone does **not** change the leading constant. The bottleneck is the local node/interval/Gaussian evaluation (and the hidden \(D^*\) constants), not tape simulation.

4. **What is genuinely new relative to our exhausted routes.** The regularized multiplication quotient \(C_{b,v}\) and telescoping \(\Omega(v)\) (Prop. 3.2), the simultaneous-residue rational shell weights with late division modulo \(p^{e+1}\) (Lemma 6.1 and Sec. 7), the joint \(d\)-interval Gaussian evaluation (Theorem 9.1 and Appendix A), and the separation of long coefficient arrays from short local node data (Sec. 10) were not previously tested as such in this workspace. By contrast, the net zero law \(W_v=0\Leftrightarrow R_v=O\) is Stange's classical net property and was already encountered through the Idea 3 elliptic-net/Semaev reduction; theta-model incidence, polynomial multipoint/resultant/product-tree costs \(\Theta(N^2)\), critical \(6\)SUM/Wagner barriers, the sparse counting-engine regime, Semaev factor-base bottlenecks, and low-degree rational agreement are already covered negatively.

5. **No component plausibly decouples into our fixed-arity cube-root bottleneck.** For \(m=6,\beta=1/6\), cube-root total time requires \(Q=O(B)=n_{\rm grp}^{1/6}\) per target after \(O(N)=O(B^2)=n_{\rm grp}^{1/3}\) preprocessing (including attempts/relations), beating generic \(3+3\) MITM \(Q=B^3\), the \(6\)SUM/\(3\)SUM-indexing barriers, and all exact grid/resultant routes. Zhang's sphere sums aggregate over the digit expansion of **one** scalar \(i\) using products of nets at fixed points and quadratic theta phases. They supply no compact weight for arbitrary factor-base membership. Transplanting Zhang's construction with \(B\) factor-base points as net columns would require rank \(s\ge B\), giving \(D^*\ge 2^{\Omega(B)}\), already astronomically larger than \(n_{\rm grp}^{1/3}\). The only plausible positive path is to improve the paper's **own** practical local evaluator enough to beat \(q^{1/3}\) at finite key sizes; that is a high-risk paper-improvement programme, not a rescue of our exhausted index-calculus toolkit.

6. **Verification caveats are material.** Theorem 1.1 is a Lean-checked existential statement for a *different* algorithm with unspecified constant \(c\). The explicit \(\sqrt{12}\) argument (Theorem 1.2) is primarily AI-generated, has no end-to-end formal verification, and the paper states that no part has been both checked and understood by a human. Supplementary Lean checks only tape confinement and the clock calculation under hypotheses. The claims should be treated as a detailed research programme awaiting independent mathematical audit, not as an established practical attack.

Ranked leads (details in Sec. 3): **L1** compress/audit the local interval–Gaussian evaluator and extract explicit \(D^*\) constants (only direct route to a practical \(q^{1/3}\)-beating bound, high risk); **L2** decouple the regularized quotient/telescoping \(\Omega\) relation into a rank-\(m\) decomposition zero-test (directly tests the new net primitive; expected negative); **L3** test Lemma 6.1 shell weights as a compact \(6\)SUM/\(3\)SUM-indexing primitive for arbitrary/log factor bases (expected negative, sharp falsification).

---

## 1. The paper's exact pipeline, assumptions, parameters, and costs

### 1.1 Input/output conventions and preprocessing

- Input: prime \(p\), monic irreducible \(f\) of degree \(m\), power-basis field \(k=\mathbf F_q\), \(q=p^m\); a nonsingular long Weierstrass curve \(y^2+a_1xy+a_3y=x^3+a_2x^2+a_4x+a_6\); points \(P,Q\in E(k)\). Primality, irreducibility, nonsingularity and incidence are promises; malformed inputs are unspecified.
- Output: least \(i\ge0\) with \([i]P=Q\), or absence; optional second format returns \(\operatorname{ord}(P)\) even on failure. The algorithm is deterministic worst-case, uniform over all explicitly presented finite fields, including characteristic \(2,3\).
- Polynomial-time preprocessing: Schoof point counting gives \(N_E=\#E(k)\le(\sqrt q+1)^2\le4q<2^b\). Remove the exact powers of \(2\) and \(p\) from \(N_E\), leaving an odd divisor \(M\) prime to \(p\). Solve the \(2\)-primary and \(p\)-primary blocks by Pohlig–Hellman digit recovery (for \(p>3\), using Semaev's additive logarithmic differential \(c(R)\) for p-torsion); solve the residual odd block by the sphere search. CRT combines block logs, and products of actual block base orders give \(\operatorname{ord}(P)\).
  - **Audit clarification:** the text says “for each nontrivial block \(N_j\)” and “these multipliers have gcd one.” It must mean the blocks \(2^a,p^b,M\) (or idempotent projections), because no factoring of the full integer \(N_E\) is provided. Factoring arbitrary \(N_E\) is not known polynomial-time classical. Taking one residual block \(M\) avoids that issue and is consistent with the rest of Sec. 4.
- No order/factorization/membership promise is needed. Bounded small inputs use direct repeated addition.

### 1.2 The exact-support elliptic-net weight

- For \(s\) affine points \(R_j=(x_j,y_j)\) on distinct \(x\)'s with \(Z_j=2y_j+L(x_j)\ne0\), Stange's normalized rank-\(s\) net \(W_v\) satisfies
  \[
  W_v=0\iff R_v:=\sum_j[v_j]R_j=O
  \]
  on the admissible open set (Lemma 3.1 proves a regular model over \(\mathbf Z[a_i,x_j,y_j]/(y_j^2+L(x_j)y_j-N(x_j))\) and weighted degree bounds after clearing denominators).
- To avoid dividing by a net value at a zero, for odd \(b>0\) the paper defines, with \(\psi_b(x)=\sum_{j=0}^{l_b}c_jx^j\),
  \[
  X_v=x_1W_v^2-W_{v+e}W_{v-e},\qquad
  C_{b,v}=\sum_{j=0}^{l_b}c_j X_v^j (W_v^2)^{l_b-j}.
  \]
  Then \(W_{bv}=W_vC_{b,v}\), \(C_{bc,v}=C_{b,cv}C_{c,v}\), and at \(W_v=0\), \(C_{b,v}=bX_v^{l_b}\ne0\). Thus \(C_{b,v}\) is a regularized multiplication quotient, avoiding \(0/0\).
- Choose an odd annihilator \(M\) of the relevant points and a chain \(0=A_0<A_1<\cdots<A_t=M\) with odd differences \(b_j\). Define
  \[
  \Omega(v)=\sum_{j<t}C_{b_j,v}\,W_{(A_{j+1}+A_j)v+2e}
  \prod_{\substack{0\le h\le t\\ h\ne j,j+1}}W_{2A_hv+e}.
  \]
  Proposition 3.2 is the regular identity
  \[
  \Omega(v)=C_{M,v}\,W_{Mv+2e}\prod_{h=1}^{t-1}W_{2A_hv+e}
  \]
  even when partial products vanish. Under \(M R_v=O\), \(\Omega(v)\ne0\iff R_v=O\): if \(R_v\ne O\), \(C_{M,v}=0\); if \(R_v=O\), \(C_{M,v}\) is a unit and the other factors evaluate at \(P\) and \(2P\) (nonzero by admissibility).
- Search uses \(v=i\) on \(P\) for the order, or \(v=(i,-1)\) on \(P,Q\) for the discrete log. In the latter case \(Q=O,\pm P\) are tested first. Example 3.3 illustrates a zero partial product on \(y^2=x^3+x+1/\mathbf F_{13}\) where the full \(\Omega\) still works.

### 1.3 Scalar digit spheres, isolation, and witness extraction

Parameters from (4.1), with \(b=3+\lceil\log_2q\rceil\):
\[
a=\lceil\sqrt b\rceil,\quad
d=\left\lceil\sqrt{\frac{12b}{\lceil\log_2 b\rceil}}\right\rceil,\quad
g=\left\lceil\frac ad\right\rceil,\quad
A_{\rm rad}=2^{\lceil b/(2a)\rceil},\quad
B=A_{\rm rad}^2+1,\quad
Y=B^g .
\]
Consequences: \(B\) odd, \(B^a>2^n\sim q\), \(Y^d\ge B^a\), \(\log_2 B=b/a+O(1)\), \(\log_2Y=b/d+O(\sqrt b)\), and \(gd\le a+d\). The choice is characteristic-independent.

- **Candidates:** For \(0\le k_0\le a\), \(x\in\mathbf Z^{k_0}\), \(x\ne0\),
  \[
  i=C+\operatorname{val}(x),\qquad \operatorname{val}(x)=\sum_{j=0}^{k_0-1}B^jx_j,\qquad
  \|x\|_2^2=J\le J^*=\frac{a(B-1)^2}{4}.
  \]
  The number of potential digit vectors spans the scalar range of size \(\Theta(q)\).
- **Isolation (Lemma 4.1):** If \(|i-C|\le(B^{k_0}-1)/2\), then among all unrestricted representations \(i=C+\operatorname{val}(x)\), the balanced expansion \(|x_j|\le(B-1)/2\) is the unique shortest vector, and any other representation has squared norm larger by at least \(2\). The proof uses carries \(u_j=Bt_{j+1}-t_j\) and an exact sum-of-squares identity.
- **Order search:** Test positive multiples up to \(8aB\) directly. Otherwise try \(1\le k_0<a\), centers \(C=AB^{k_0}\) with \(4a\le A\le8aB+1\), and all \(J\le J^*\). For the largest \(k_0\) with \(8aB^{k_0}\le r\), rounding \(r/B^{k_0}\) to nearest \(A\) puts the unique shortest representation of \(r\) on a sphere; every represented integer in the family lies in \((0,2r)\), so only \(r\) contributes. All nonzero sums are collected and the least witness is \(r\).
- **Logarithm search:** Keep the recovered \(k_0\); try centers \(C=AB^{k_0}\) for \(0\le A\le\lceil r/B^{k_0}\rceil\) and all \(J\le J^*\). Every solution in \([0,r)\) has a nearby center with a balanced expansion; its shortest sphere has exactly one nonzero term (the cancellation-free isolation is what makes vanishing sums conclusive). Once a nonzero sphere is found, fix the top digit \(x_{k_0-1}\), update \((J,C,k_0)\), and recurse to dimension zero to recover a witness. Work modulo \(r\) and verify.
- The total number of spheres/queries over all centers, radii, digit recovery, chain terms, branches and slope choices is absorbed into \(D^*\); the paper summarizes this as at most \(D^*\) queries including recovery.

### 1.4 Large multiples with short coefficients and the sum to evaluate

- Expand the annihilator \(M\) in base \(Y\): \(M=\sum_{h=0}^{d-1}c_hY^h\), with \(d\sim\sqrt{b/\log_2b}\) digits because \(\log_2Y\sim b/d\). Split each nonzero even digit as \((c-1)+1\), giving a chain of at most \(2d\) odd steps. Each \(\Omega\) summand involves at most \(4d-1\) ordinary nets and at most \(d\) small quotients, using
  \[
  C_{cY^h,v}=C_{c,Y^hv}\prod_{j<h}C_{Y,Y^jv}
  \]
  and \(C_{1,v}=1\).
- Use integer columns \(B^je_1\) and, where needed, \(Y^je_2\). To keep the first column \(e_1\), shift each new column by a small multiple of \(e_1\) to avoid \(O\), earlier points and their negatives, and compensate in the coefficient of the first column; there are \(O(a+gd)=O(\sqrt b)\) columns. A change of net basis (Stange Prop. 4.3) multiplies the net/quotient by explicit unit factors \(J(v)\), whose exponents are quadratic forms in the digit variables. These unit factors become external characters \(\prod_\rho c_\rho^{Q_\rho(x)}\) with \(c_\rho\in k^\times\) and integer-valued degree-\(\le2\) polynomials \(Q_\rho\).
- Thus each sphere query is a sum of \(D^*\) expressions of the shape
  \[
  \sum_{\|x\|_2^2=J}\left(\prod_{\mu=1}^{h_0}W_{v_\mu(x)}\right)
  \left(\prod_{\nu=1}^{h_1}C_{b_\nu,w_\nu(x)}\right)
  \prod_\rho c_\rho^{Q_\rho(x)},
  \qquad h_0\le4d-1,\quad h_1\le d,\quad b_\nu\le Y,
  \]
  with indices integral affine functions of \(x\). On the sphere the bounds are \(H_W\le YD^*\), \(H_C\le D^*\) (large digit size is charged to \(C_{b,v}\) only once through \(b_\nu\le Y\)). Direct evaluation of an individual candidate is polynomial in index bit length via net recurrences/doubling, but the number of candidates is \(\Theta(q)\); the whole problem is to aggregate these weights without enumerating them.

### 1.5 The evaluator: degeneration, theta, rational weights, interpolation, Gaussian sums

This is the technical core (Secs. 5–9, Appendix A).

1. **Common nodal degeneration (Sec. 5).** Move all points simultaneously with a parameter \(S\) to the nodal curve \(y^2+xy=x^3\): \(a_1(S)=1+(a_1-1)S\), \(a_i(S)=a_iS\) (\(i=2,3,4\)), \(a_6(S)=S+(a_6-1)S^2\), \(x_j(S)=\xi_j+(x_j-\xi_j)S\), with nodal parameters \(\xi_j=u_j/(1-u_j)^2\). Choose \(u_j\in k^\times\) distinct up to inverse and \(\pm1\), using \(O(s)\) exclusions. The nonvanishing \(D(0)D(1)\) and admissible branches allow a regular mode. Clearing net denominators yields a polynomial expression in the ordinates \(Y_i\) at \(x_i(S)\); split into \(2^s\) branch choices \(Y_i=Y_i^{\pm}(S)\). It suffices to compute its truncated series modulo \(S^{K+1}\), where
   \[
   e_0=h_0H_W^2+(H_C+2)^2\sum_{\nu=1}^{h_1}b_\nu^2=O(Y^2D^*),\qquad
   K=\Theta(Y^2D^*)
   \]
   (precisely \(K\ge\max(4Y^2,128s^2(e_0+1))\), \(K\le Y^2D^*\), \(\deg G\le K\)). At \(S=1\) the desired sum is \(G(1)/D(1)^{e_0}\).
2. **Integral Tate formulas (Sec. 5.2–5.4).** Uniformize by the Tate curve \(Y^2+XY=X^3+A_4(t)X+A_6(t)\), with \(A_4=-5S^3\), \(A_6=-(5S^3+7S^5)/12\) (division by 12 done over \(\mathbf Z\) first). The coordinate change \((x,y)=(\gamma^2X+r,\gamma^3Y+w\gamma^2X+z)\) is uniquely solvable as power series over \(k[[S]]\) because the Jacobian at the node is unimodular; \(t(S)=-S+O(S^2)\). Standard Tate coordinate series \(X(U,t),Y(U,t)\) are integral, including characteristic \(2\). With
   \[
   \Theta(Z,t)=\sum_{\ell\in\mathbf Z}(-1)^\ell t^{\ell(\ell-1)/2}Z^\ell,\qquad
   \Lambda(t)=\prod_{a\ge1}(1-t^a)^3,\qquad H_b(Z,t)=\frac{\Theta(Z^b,t)}{\Theta(Z,t)},
   \]
   \[
   W_v=(\gamma\Lambda)^{D_v-1}\prod_jU_j^{T_{v_j}}(G_v^*)^{-1}\Theta(Z_v^*,t),\qquad
   C_{b,v}=(\gamma\Lambda)^{(b^2-1)D_v}\prod_jU_j^{T_{bv_j}-T_{v_j}}(G_v^*)^{1-b^2}H_b(Z_v^*,t),
   \]
   where \(Z_v^*=\prod_jU_j^{v_j}\) and \(G_v^*\) is an explicit product of \(\Theta\) factors, a unit. Jacobi triple product gives \(H_b(Z,t)=(1+Z+\cdots+Z^{b-1})J(Z^b,t)/J(Z,t)\), \(J\in1+t\mathbf Z[Z,Z^{-1}][[t]]\); hence \(H_b(1,t)=b\) even when \(p\mid b\). The quotient contributes one signed difference \(\chi(\nu,k)=\mathbf1_{\nu\ge0}-\mathbf1_{k<0}\):
   \[
   \Lambda(t)H_b(Z,t)=\sum_{\ell,\nu,k\in\mathbf Z}(-1)^{\ell+\nu}\chi(\nu,k)\,t^{T_\ell+T_\nu+1+\nu k}Z^{b\ell+k},
   \]
   with the \(\nu=0\) pairing \((l,k)\leftrightarrow(1-l,k+b(2l-1))\). After pairing, finite support has \(\ell=-j\) (\(j\ge0\)), \(0\le k<b(2j+1)\).
3. **Rational identity for many digits at once (Sec. 6, Lemma 6.1).** Let \(A\ge2\) be even (this is \(A_{\rm rad}\)), \(B=A^2+1\), \(N_0=4B\). For \(h\ge1\) and residues \(z\in(\mathbf Z/B)^h\), define
   \[
   a_j(z)=\#\{(v,w)\in\mathbf Z^{2h}:v+Aw\equiv z\pmod B,\ \|v\|^2+\|w\|^2=j\}.
   \]
   With \(H_h=\lfloor hN_0^2/12\rfloor=\Theta(hB^2)\), there exist rational \(c_0,\dots,c_{H_h}\), with positive common denominator of polynomial bit length, computable in \((B+h)^{O(1)}\) bit operations, such that \(\sum_{j=0}^{H_h}c_ja_j(z)=1\) for every \(z\). The proof interprets the \(a_j(z)\) as theta series on a finite quadratic module of size \(N_0\), uses the Weil representation of \(\mathrm{SL}_2(\mathbf Z)\) and the valence formula: vanishing through \(H_h\) forces zero; the constructed weights use finite linear algebra over \(\mathbf Q[X]/(X^{H_h+1})\). Example 6.2 gives \(A=2,h=2,B=5,H_h=66\), \(c_0=1,c_2=-15,c_{66}=1/3\). Denominators may be divisible by the input characteristic \(p\).
   - This identity is applied level-by-level to a redundant base-\(B\) digit expansion \(y=\sum_{j<m_y}B^j(v_{yj}+Aw_{yj})+B^{m_y}z_y\): each level collects all active coordinates into one group and imposes only a squared-norm bound \(R_j\le H_{h_j}\). The residue constraints are enforced by the weights; induction over levels gives total weight one for each represented tuple.
   - A signed cone from each quotient is split by slopes \(\lambda_j=B^{2j}/(4K)\) into at most \(g\) telescoping indicator differences \(H_0-H_{\lambda_0}\), \(H_{\lambda_j}-H_{\lambda_{j+1}}\), \(H_{\lambda_g}-H_\infty\). Together with the outer choices this gives at most \((2g+4)^d\) cases. The level counts and coordinate bounds in Sec. 6.2–6.3 leave, per case, \(O(\sqrt b)\) integer variables and at most \(d\) remaining affine half-line/interval restrictions. Lemma 6.3 proves exact weighted equality modulo \(t^{K+1}\) after clearing denominators, with the \(\nu=0\) involution cancellation preserved.
4. **Interpolation before division (Sec. 7).** Fix a sum, branch and slope choice (“group”). After clearing the level denominators write \(D_w=p^eD'\), \(p\nmid D'\), \(M_0=p^{e+1}\), and
   \[
   R=(\mathbf Z/M_0\mathbf Z)[t_0]/(\tilde f),
   \]
   where \(\tilde f\) is a monic lift of \(f\). Lift all units to \(R[t]/(t^{K+1})\) once, and use the same lift for every redundant representation and both sides of each signed difference. This is essential: Example 7.1 shows independent lifts differ even when each is congruent modulo \(p\), and \((3+t^{K+1})|_{t=1}=4\not\equiv3\pmod3\). After clearing denominators the integer-weighted identity is \(D_wH_{\rm can}\pmod{t^{K+1}}\) over \(R\); individual node values need not be divisible by \(p^e\).
   - On the finite quadratic support, powers of the unit bases are integer-valued polynomials of total degree at most \(2\) in the digit variables. Use the integral basis \(1,z_i,\binom{z_i}{2},z_iz_j\) and finite differences at \(0,e_i,2e_i,e_i+e_j\). To avoid negative powers of formal \(t\), replace \(V^P(z)\) by \(U(t)^{P(z)+J_0}U'(t)^{J_0}\) with \(U=[V]_{K},U'=[V^{-1}]_{K}\), \(J_0=C^2+1\), \(C\ge1\) (both exponents positive, sum \(\le3J_0\)). On the support, the ordinary polynomial \(\hat H(t)\) has degree
     \[
     N=1+E^*+3Kr_0J_0\le Y^2D^*.
     \]
   - Evaluate at \(N\) distinct nonzero field elements \(\lambda\), lift to \(R\); at a node the separated signed differences cancel pointwise off their support, and only positive powers are used (negative \(t\)-exponents enter only through monomials \(\lambda^E\) absorbed in the unit powers). Interpolate in \(R[t]\) at cost \(O(N^3)\) ring operations, retain degrees \(0,\dots,K\), take representatives in \([0,M_0)\), divide each coordinate by \(p^e\) (well defined modulo \(p\)), reduce mod \(p\), multiply by \((D'\bmod p)^{-1}\). No inverse of \(p\) in \(R\) is needed. Reassemble branches, substitute \(t(S)\), and evaluate at \(S=1\).
5. **Exact scalar node evaluation to Gaussian sums (Sec. 8).** At one separated sum/node, all powers are nonnegative with total exponent \(\le W\le D^*\). Lift nonzero bases to polynomials over \(\mathbf Z\) degree \(<m\) using representatives mod \(M_0\), and form the ordinary polynomial product \(Z(X)\) with \(\deg Z\le D_Z=(m-1)W\le D^*\) and \(\ell_1\)-norm bounded by \(U_Z\le D^*\) in bit length. Choose odd auxiliary primes \(\ell>D_Z+\sum\deg V_j+2\) and interpolate/CRT until their product exceeds \(2U_Z\); at each prime, use a primitive root table and combine all base exponents into one integer-valued quadratic \(P(z)\) plus the sign exponent \((\ell-1)\sigma(z)/2\). The desired integer is
   \[
   \sum_{z\in\mathbf Z^s} f^{P(z)}\!\!\pmod{\ell-1}\;
   \prod_\nu\mathbf1_{I_\nu(p_\nu(z))}\prod_{i=1}^h a_{i,J_i(z)}^{\mathbf1_{J_i(z)\le m_i}},
   \]
   with \(s=O(\sqrt b)\), \(d'\le d\) affine intervals of length \(\le L\), \(h\) quadratic restrictions and rational weights. Here the scalar sphere, low-level norm bounds and top ball provide the quadratic constraints \(J_i\); the low tables have lengths at most \(B^2b^{O(1)}\), others at most \(D^*\).
   - To evaluate this exactly to absolute error \(2^{-P_0}\), replace each table factor by a damped Gaussian congruence (8.3) with precision \(P_f\), using the positive-definite quadratic \(G_0+P_fV\); outside the constraints the spurious mass is \(<2^{-P_0-5}\). Finite Fourier inversion of the periods turns the congruences into quadratic phases \(b_ij/L_i'\), yielding a sum of the form
     \[
     \sum_{z\in\mathbf Z^s}e^{-\pi G(z)}e(Q(z))
     \prod_{i=1}^{d'}\mathbf1_{[a_i,a_i+L_i)}(p_i(z)),
     \]
     with rational quadratic \(G,Q\) of polynomial bit length, \(G\) positive definite, and requested precision, mass bound and negative-minimum bit lengths polynomial in \(b\). Proposition 8.1 bounds the number of such frequency calls per scalar node, including auxiliary primes and interpolation, by \(D^*Y^4\): the product of table periods is at most \(Y^4D^*\) because the \(2g\) low tables have periods \(\le B^2b^{O(1)}\) and \(\prod B^2= B^{4g}=Y^4\).
6. **Joint evaluation of the affine intervals (Sec. 9, Theorem 9.1).** For a sum (8.4) with \(d\) intervals, integer half-open endpoints, lengths \(\le L\), dimension \(s\), rational quadratic \(G,Q\), \(G\) positive definite, \(p_i\) integral affine and \(\min G\ge-b\), \(\sum e^{-\pi G}\le2^b\), Theorem 9.1 gives deterministic bit time
   \[
   2^{O(s+d\log\log(b+4))}\bigl(1+\log_2(2L)+\log_2(b+2)\bigr)^d b^{O(1)}
   \]
   and working bits \(2^{O(s+d\log\log(b+4))}b^{O(1)}\). The proof:
   - Lemma 9.2 handles short integer boxes in extra variables by repeatedly splitting half-lines with the Lemma 6.1 identity, taking \(\ell=O(\log\log(b+4))\) rounds, shrinking the exponent \(3/5\) each round and enumerating \(2^{O(m(\ell+1))}\) residual shells; cost \(2^{O(s+m\log\log(b+4))}b^{O(1)}\).
   - For interval lengths up to \(L\), smooth each indicator at dyadic scales \(\sigma_j=L_i/2^j\), \(J_i=\lceil\log_2(2A_0L_i)\rceil\), then extrapolate in a shared complex damping parameter \(\epsilon\) at \(O(1)\) Cauchy nodes; factor the resulting endpoint differences over \(\prod_i(1+2J_i)=L^{O(d)}\) scale groups. Each group's half-integer Fourier frequencies are converted to extra lattice variables (Poisson summation), removing the explicit \((2J)^d\) frequency enumeration, and Lemma 9.2 applies to the enlarged quadratic phase. Finally remove the reciprocals \(1/(\pi ir)\) by Cauchy interpolation in a parameter \(t\), again replacing frequency products by lattice sums. Overall error is tracked to \(<2^{-M}\).
7. **Lattice Gaussian routine (Appendix A, Theorem A.1).** For rational positive-definite \(A\), center \(a\in\mathbf Q^s\), rational quadratic \(Q\) and total input/precision bit length \(N+P\), the unrestricted sum \(\sum_{z\in\mathbf Z^s}e^{-\pi\|z-a\|_A^2}e(Q(z))\) is approximated to absolute error \(2^{-P}\) deterministically in time and space \(2^{O(s)}(N+P)^{O(1)}\), with polynomial exponent independent of \(s\). The proof first treats linear phases on half-translates using closest-vector/Voronoi preprocessing, shell counts and a squaring/doubling recurrence with \(2^{O(s)}\) work; quadratic phases use a parity split \(z=2x+\epsilon\), compute Gram entries via Poisson summation and linear-phase calls at rank \(2s\), and recurse on only one child per level using a stopping rule when the quadratic matrix is large enough that a single nearest-integer term dominates to \(2^{-M}\).

### 1.6 Where every exponential cost comes from, and the exact cost table

Let \(D^*\) denote any fixed product/power of factors \(2^{O(\sqrt b)}\); its logarithm is \(o(X_b)\) where \(X_b=\sqrt{b\log_2 b}\). It is a bookkeeping class, **not** a specified small constant.

| Resource | Count | Cost per item | Total | Comment |
|---|---:|---|---:|---|
| Long-array work with single-tape access | \(Y^8\) record operations | \(Y^2\) tape-scan factor | \(Y^{10}\) | All entries suppress factors \(D^*\). Dominated by truncated series arrays of length \(K=O(Y^2D^*)\): coefficient series \(\Theta(K^4)\), node polynomial buildup/evaluation \(\Theta(NK)\), Lagrange interpolation \(\Theta(N^3)\); live arrays \(D^*Y^2\) bits. Single-tape scans of these arrays during outer record operations give the extra \(Y^2\) factor. |
| Local node evaluations | \(Y^2\) total node calls | \(Y^4 b^{d/2}\) per node | \(Y^6 b^{d/2}\) | All entries suppress factors \(D^*\). Nodes: \(N\le D^*Y^2\) nodes per group, groups/branches/slopes/centers absorbed in \(D^*\). Per node: \(\le D^*Y^4\) frequency calls from periods \(\prod B^2=Y^4\); each call costs \(\le D^*b^{d/2}\) by Theorem 9.1: \(2^{O(s+d\log\log b)}\le D^*\), and \((\log L)^d\le b^{d/2}D^*\) since \(\log_2\log_2 L=O(\log b)\). |
| Space | — | — | \(D^*Y^2\) bits | Dense coefficient arrays, tables, one node's local workspace, suspended loops; each record short \(\le D^*\) bits. |

More explicitly:

- **\(Y^2\) factor (number of nodes / space):** the paper's own note says nodes count as \(D^*Y^2\) because the interpoland degree \(N\le D^*Y^2\) and \(K\le D^*Y^2\), and each record has \(\le D^*\) bits. The same \(Y^2\) appears in space.
- **\(Y^4\) factor per node:** the finite-Fourier period product over the \(2g\) low tables, each of length \(\le B^2b^{O(1)}\), gives \(\prod_i L_i'\le D^*Y^4\), so the number of Gaussian frequency calls per scalar node is \(D^*Y^4\).
- **\(b^{d/2}\) factor per frequency call:** Theorem 9.1 has the factor \((1+\log_2(2L)+\log_2(b+2))^d\), with \(\log_2L=O(X_b)\). Its \(d\)-fold product is
  \[
  (X_b)^d=(b\log_2b)^{d/2}=b^{d/2}(\log_2b)^{d/2},
  \]
  and the last factor is \(2^{O(d\log\log b)}\) with \(d\log\log b=o(\sqrt b)\), hence inside \(D^*\). The \(2^{O(s)}\) lattice-Gaussian dimension and \(2^{O(d\log\log b)}\) short-box recursion are also in \(D^*\), because \(s=O(a+gd)=O(\sqrt b)\).
- **\(Y^6=Y^2\cdot Y^4\)** in the local term; **\(Y^{10}=Y^2\cdot Y^8\)** in the array term. \(Y^8\) is the dominant long-array record operation count: \(K^4,NK,N^3\) with \(K,N=O(D^*Y^2)\); multiplying by the \(Y^2\)-sized live tape region gives \(Y^{10}\).
- **Sources of \(D^*\) (all \(2^{O(\sqrt b)}=2^{o(X_b)}\):**
  1. \(2^s\) branch choices in the common degeneration, \(s=O(a+gd)=O(\sqrt b)\).
  2. \((2g+4)^d\) slope/sign partitions: \(\log_2\) is \(d\log_2g=O(\sqrt b)\) because \(g=O(\sqrt{\log b})\) and \(d=O(\sqrt{b/\log b})\).
  3. Numbers of cages: small-order scan, centers \(A\sim B\), radii \(J^*\sim aB^2\), digit-recovery paths, chain summands \(O(d)\), branch choices, shift choices \(O(a)\); polynomial factors in \(B,a,d\) have log \(O(\sqrt b)\) since \(\log B=b/a=O(\sqrt b)\).
  4. \(D^*\)-bit denominators/weights, table length bounds \(B^2b^{O(1)}\), frequency period polylogs, \(d\log\log b\), and values of rational weights in Lemma 6.1 (polynomial bit length by minor bounds).
  5. The lattice Gaussian/doubling routine's \(2^{O(s)}\) factor, \(2^{O(s+d\log\log b)}\) short-box path count, and polynomial factors in precision/bit length.
  6. Any fixed product/power of these (e.g., \(D^{*2}\), \(D^{*k}\) from summing errors over tables/branches).
- **What is *not* in \(D^*\):** powers of \(Y\) and the interval-scale factor \(b^{d/2}\). The leading constant optimization trades them: \(Y^6 b^{d/2}\) has logarithmic exponent \(6b/d+(d/2)\log_2b\); minimizing over \(d\) gives \(d\sim\sqrt{12b/\log_2b}\) and value \(2\sqrt3\sqrt{b\log_2b}=\sqrt{12}\sqrt{b\log_2b}\). The \(Y^{10}\) term is \(10b/d\), which at this \(d\) is \(10/\sqrt{12}=2.887<\sqrt{12}\) times \(X_b\), so it is asymptotically inactive. If one instead tried to minimize \(Y^{10}\), one would move \(d\) upward, but the \(b^{d/2}\) term would grow faster.
- **Why single-tape simulation is not the main barrier:** Lemma 10.4 charges outer record operations by the live interval length (first term \(G(1+S)\), giving \(Y^{10}\)) and local calls by their local length (second term \(N_0L_0(1+S_0)\), giving \(Y^6b^{d/2}\)). Even on a multi-tape/RAM model removing the \(Y^{10}\) scan, the local term remains \(\sqrt{12}\). The single-tape model mainly inflates the already-subdominant array term and determines the stated bit complexity/space.

### 1.7 \(L[1/2]\) asymptotic versus practical crossover, and verification caveats

- **Asymptotic statement:** \(T\le\exp((\sqrt{12}+o(1))\sqrt{\ln q\ln\ln q})=2^{(\sqrt{12}+o(1))\sqrt{b\log_2b}}\). Since \(\sqrt{b\log_2b}=o(b^\varepsilon)\) for every fixed \(\varepsilon>0\), this is eventually \(o(q^{1/3})\), but the crossover is governed by finite constants, integer ceilings, \(D^*\), and the \(Y\)-powers.
- **Finite-size check using the exact rule (4.1), dropping only the positive \(\log_2D^*\) term.** For \(b\le4096\) one has \(\log_2b\le12\), so \(a/d\le1\) and \(g=1\); then \(Y=B\) and \(\log_2Y\approx2\lceil b/(2a)\rceil\) (the ceiling to an even integer is itself an \(O(\sqrt b)\) loss relative to the continuous optimum). The two leading terms are \(E_{\rm arr}=10\log_2Y\) and \(E_{\rm loc}=6\log_2Y+(d/2)\log_2b\):

  | \(b\) | \(a\) | \(d\) | \(g\) | \(\log_2B\approx\log_2Y\) | \(E_{\rm arr}\) | \(E_{\rm loc}\) | \(b/3\) (cube root) | \(b/2\) (rho) |
  |---:|---:|---:|---:|---:|---:|---:|---:|---:|
  | 256 | 16 | 20 | 1 | 16 | 160 | 176 | 85.3 | 128 |
  | 512 | 23 | 27 | 1 | 24 | 240 | 265.5 | 170.7 | 256 |
  | 1024 | 32 | 36 | 1 | 32 | 320 | 372 | 341.3 | 512 |
  | 2048 | 46 | 48 | 1 | 46 | 460 | 540 | 682.7 | 1024 |
  | 4096 | 64 | 64 | 1 | 64 | 640 | 768 | 1365.3 | 2048 |

  The table entries exclude the positive \(\log_2D^*\) contribution and polynomial prefactors. At \(b=256\) the bound is already above rho and far above cube root; leading terms alone first pass \(b/3\) between \(1024\) and \(2048\) bits (the continuous approximation \(b\approx108\log_2b\) gives \(\approx1090\) bits, but integer rounding and \(g=1\) delay it). Adding \(\log_2D^*\), whose constant is unspecified and whose table factors include \(B^2\) entries, can only delay matters. Moreover the paper explicitly says neither bound predicts a practical crossover.
- **Space at cryptographic sizes:** \(D^*Y^2\) bits. At \(b=256\), \(Y^2\approx2^{32}\) and a single Lemma 6.1 low table has \(H_h=\Theta(hB^2)\) entries with \(h\) up to \(O(\sqrt b)\) (billions to \(>10^{11}\) entries), each of polynomial bit length; storing even one such table is vastly beyond practical memory. The formal \(D^*\) notation hides these factors.
- **Theorem 1.1 Lean scope:** the archived Lean development proves two declarations \(\exists c>0,\ \mathrm{SearchAt}(c)\) and \(\exists c>0,\ \mathrm{OrderAndSearchAt}(c)\) for a **different** deterministic algorithm, using a separate prefix/sphere procedure and a compiled single-tape machine; the paper claims 508 modules (522 with optional results) and axioms only propositional extensionality, classical choice and quotient, with external checks by Nanoda/leche. It explicitly assigns no numerical value to the compiled exponent \(c\). Our synthesis has not inspected the `ec-dlog-lean-v1` archive; those archive/axiom/module claims are unverified here.
- **Theorem 1.2 scope and provenance:** the explicit \(\sqrt{12}\) proof (Secs. 3–10 plus Appendix A) has **no end-to-end formal verification**. Supplementary Lean calculations only verify the tape-confinement invariance and clock calculation assuming stated cost/confinement hypotheses. The manuscript is primarily AI-generated; the paper states that as of this version no part has been both checked and understood by a human, and it awaits human review. No independent implementation or crypto-scale resource estimate exists.

---

## 2. Comparison with the exhausted workspace routes

### 2.1 Primitive-by-primitive comparison

| Zhang primitive | Prior workspace result | Genuinely new/not previously tested here? | Can it decouple from the \(L[1/2]\) sphere sums and be evaluated in \(n_{\rm grp}^{1/3}\)? |
|---|---|---|---|
| Rank-\(s\) elliptic net zero law \(W_v=0\Leftrightarrow R_v=O\) | Idea 3 (`ELLIPTIC_NETS_DECOMPOSITION_OPTION.md`, audit): rank-\(r\) net numerators are sign-cover factors; target-fixed norms recover Semaev, \(\mathrm{Norm}(N_3)=V_3^2S_3\), \(\mathrm{Norm}(N_4)=V_4^4S_4\) (full cover norm has squares); cleared numerator has spurious diagonal/pole roots; saturated/unsaturated net systems are equal or worse than Semaev in sparse F4 (e.g. \(k=3,B=3\): 60 basis/722 max cols/5.9 s vs Semaev 25/125/0.06 s; \(B=4\) net timeout vs Semaev 0.6 s). | The zero law is classical Stange and already underlying Idea 3. Not new as a decomposition relation. | No direct decoupling: as an algebraic relation its zero set is still \(\sum [v_i]P_i=O\); its numerator lives on a sign cover and its norm restores Semaev. It does not give a lower-degree x-only relation. |
| Regularized quotient \(C_{b,v}\), telescoping \(\Omega(v)\) and base-\(Y\) chain (Prop. 3.2, (4.3), (4.9)) | Not tested in Idea 3, which used all-ones net numerators/\(\Psi_{(1^r)}\), not large-index multiplication quotients or telescoping chains. | **Yes, as a construction.** It gives a division-free rational expression nonzero exactly on the relation, with polynomial-size arithmetic circuit in index/columns (via Stange doubling/memoization). | Pointwise evaluation is polynomial in index bit length but useless for search over \(\Theta(n_{\rm grp})\) candidates. As a decomposition polynomial, \(\Omega\) for \(v=(1,\dots,1)\) still represents the same point-sum relation and is more complex (many nets + quotients + chain). Whether its factorization/circuit can beat Semaev is an untested but narrow algebraic question (Lead L2). No obvious cube-root mechanism. |
| Stange/Tate theta formulas for individual nets, Jacobi triple product, \(W_v,C_{b,v}\) via \(\Theta\) (Sec. 5) | Theta-model projective-incidence encoding was tested (`THETA_INCIDENCE_TOY.md`): exact at m=2 but 0.6–1.0 s vs 0.013 s Weierstrass; m=3 system 12 vars/13 eqs timed out >180 s in F4. Divisor/correspondence and torsion-divisor probes gave \(\Theta(m^2)\) classes/random-scale factors; formal jets fail finite evaluation. Tate theta formulas for nets themselves were not explicitly implemented here. | The specific integral Tate uniformization and \(\Theta\)-product formulas (5.6)–(5.7) are classical Tate/Jacobi material adapted to all characteristics; not new algorithmically, but not previously tested as an evaluator. | Not by itself: they evaluate a single net/quotient at a point, equivalent to net recurrences/doubling up to polynomial factors. Their role is to turn a sum over digit indices into a theta series with quadratic exponents. They do not provide a compact theta representation of arbitrary factor-base membership or of the 6-variable Semaev/resultant test. |
| Common rational shell weights for simultaneous residues mod \(B\) (Lemma 6.1), redundant digit expansion, and late division mod \(p^{e+1}\) (Sec. 6–7) | No prior probe in this workspace constructed these modular-form/finite-quadratic-module weights or interpolated with a shared lift before dividing by denominators divisible by \(p\). Related polynomial identity/rational generating function, but not this identity. | **Yes, genuinely new mathematical gadget** (subject to verification of the modular-form proof/constructive weight bounds). | Decouplable as a general congruence-to-quadratic-norm gadget, but only for congruences in a known modulus \(B\) and variables entering the residue classes. Our fixed-\(m\) bottleneck has arbitrary unknown factor-base logs in the prime cyclic group \(\mathbf Z/n_{\rm grp}\); there is no homomorphism to \((\mathbf Z/B)^h\). Applying it to 6SUM would require carry/lift handling and, crucially, a compact representation of arbitrary factor-base membership (Lead L3). |
| Joint affine-interval Gaussian evaluator (Theorem 9.1, Lemma 9.2, dyadic scales, half-integer frequencies, Appendix A lattice Gaussian) | Workspace did not have this evaluator. It did test fast multipoint/resultant/root-GCD for decomposition (`WEDGE_MULTIPOINT_ALGORITHMS.md`: all exact routes \(\tilde\Theta(N^2)\), memory \(O(N)\) possible) and sparse-F4; those are algebraic exact tests, not probabilistic/deterministic Gaussian summations. | **Yes, genuinely new evaluator machinery** (again proof/constant audit pending). | It evaluates sums with positive-definite rational quadratic damping and \(\le d\) affine interval tests over \(\mathbf Z^s\) in time \(2^{O(s+d\log\log b)}(\log L)^d b^{O(1)}\). It is not a generic 6SUM oracle: its efficiency depends on having a quadratic-phase weight already encoding all summands, and its dimension \(s=O(\sqrt b)\) is the source of \(D^*\). In 6SUM no such weight representation of factor-base membership is known; using one net column per factor-base element would set \(s\sim B\). |
| Unit interpolation in \(R[t]/(t^{K+1})\) and long-array/short-node schedule (Sec. 7, 10) | Polynomial evaluation/interpolation/multipoint was tested for decomposition and yielded \(\Theta(N^2)\) reads/evaluations; root-intersection GCD \(\tilde\Theta(N^2)\) memory \(O(N)\); no sub-\(N^2\) route. Fast multipoint only removed logs. | The specific lifting-before-division trick (computing with \(U,U'\) separately, interpolating modulo \(p^{e+1}\), then dividing low coefficients) and the two-work-region tape accounting are new. | No cube-root transfer: it is a way to compute a degree-\(K\) polynomial in the deformation parameter at \(K=O(Y^2D^*)\) nodes, not a way to avoid the \(N^2\) grid/norm size in Semaev decomposition. Its \(N^3,K^4\) costs contribute only the already-subdominant \(Y^{10}\) term and huge space. |
| Scalar digit sphere + balanced isolation + prefix/digit extraction (Sec. 4) | No prior route used balanced base-\(B\) digit spheres for ECDLP. Workspace did use digit/interval ideas in restricted algebraic models and noted prime cyclic group has no subgroup prefix homomorphism (Wagner audit); balanced isolation is elementary integer coding. | The combinatorial isolation/digit-recovery wrapper is new here but elementary once the sphere-sum oracle exists. | Could be decoupled as a cheap witness extractor if some other oracle returned a nonzero aggregate over digit spheres, but it does not create such an oracle. It aggregates **one** scalar \(i\), not six factor-base selection variables; it does not lower the \(B^3\) 6SUM query or \(N^2\) decomposition cost. |
| No factor base, no Semaev relation collection; direct scalar search using full point coordinates and point counting/Schoof/Pohlig–Hellman preprocessing | Workspace factor-base/Semaev routes (`OPEN_PROBLEM_AND_PAUSE.md`, structured factor base scan, dynamic factor bases, Semaev/tropical/symmetrized probes) all hit exponential growth in \(B/m\), \(Q\ge B^3\) generic, exact \(Q\sim N^2\), no structured small-\(x\) factor base. Counting-engine route only wins for dense x-intervals \(\beta>1/3\); sparse \(m=6\) remains MITM. | The overall architecture is new relative to the workspace (it is not an index-calculus/factor-base method), though it is a direct descendant of Zhang's finite-field lattice-Gaussian-sum approach and Lauter–Stange net ideas. | It demonstrates a different way to use elliptic nets and theta functions, but its cost is \(L[1/2]\) in the bit length because it sums over \(\Theta(q)\) scalar candidates via \(\sqrt b\)-dimensional digit/interval machinery. It does not supply a sub-\(B^3\) decomposition oracle for the fixed-arity goal. |

### 2.2 What is genuinely new versus already exhausted

**New in Zhang relative to our workspace (not previously tested):**

1. The regularized multiplication quotient \(C_{b,v}\) and telescoping chain \(\Omega(v)\) giving a division-free exact support indicator for large odd annihilators.
2. The modular-form/theta construction of rational weights \(c_j\) for simultaneous residues modulo \(B\), with weight/denominator bit-length and constructive elimination bounds, and its redundant base-\(B\) level-by-level use to turn many digit congruences into squared-norm constraints.
3. The interpolation-before-division protocol modulo \(p^{e+1}\) with shared lifts of units and recovery of coefficients divisible by \(p^e\) at the end (Sections 7 and the examples).
4. The exact joint interval/Gaussian evaluator of Theorem 9.1 and the \(2^{O(s)}\) lattice Gaussian routine of Appendix A, including the short-box recursion, dyadic-scale extrapolation, half-integer frequency lattice embedding, and reciprocal-removal interpolation.
5. The single-tape long-array/short-node separation and its exact record-scan charging (Section 10), though asymptotically subdominant.

**Not new or already exhausted in essence:**

- Elliptic-net zero relations and their equivalence to Semaev relations on a sign cover (Idea 3), including the norm/Vandermonde saturation issue.
- Theta-model/projective incidence encoded as an algebraic decomposition system (worse in F4; m=3 timeout).
- Polynomial resultant/product-tree/multipoint/root-GCD evaluation of 6SUM: all exact routes reached \(\tilde\Theta(N^2)\) per target with \(N=B^2\), memory down to \(O(N)\) at best; wedge compression only an \(8\times\) constant.
- Critical-density Wagner \(k\)-tree/dissection/full-table tradeoffs: \(m=6\) needs \(B^3\) query for critical decomposition, best full-table exponent \(6/11\), memory tricks do not change \(B^3\) time, saturated \(k>m\) trees solve a different overdetermined problem, and prime-order prefix matching requires integer lifts.
- Counting engine: only dense x-interval factor bases \(\beta>1/3\) win by NTT convolution; sparse \(m=6\) is still MITM; no practical \(p^{o(1)}\) engine; public Lean counting oracle is non-executable/galactic.
- Structured factor bases/Semaev: no non-generic sparsity except CM/GLV constant factors; field coordinate logs behave pseudorandomly (full-rank tests); factor-base decomposition solver remains exponential in \(B/m\) or generic \(B^3\) MITM.
- Low-degree rational agreement: proved bound \(K(K-1)\le4D(n-1)\) gives \(K\le2\sqrt{Dn}+O(1)\), so \(D=n^{1/3}\) gives at most \(K=O(n^{2/3})\); exact searches over all low-degree rational functions matched random labels, no constructive near-extremal family. Zhang's \(\Omega\) has pole degree growing like the square of the scalar index (\(\sim n^2\)), so it does not violate this bound and gives no low-degree rational scalar approximant.

### 2.3 Why no Zhang component plausibly drops to our fixed-\(m=6\) cube-root scale

At \(m=6,\beta=1/6\), the workspace baseline is:

- Factor base size \(B=n_{\rm grp}^{1/6}\) (x-orbits; constants ignored), pair sumset size \(N=B^2=n_{\rm grp}^{1/3}\).
- Need about \(B\) relations/targets (so the \(B\)-target total includes \(BQ\) query work; the \(A=n_{\rm grp}^{1/6}\) attempts/relation-count factor is already part of total accounting).
- Preprocessing/table \(P=O(N)=B^2\) is compatible with cube root; memory \(O(N)\) field elements is the natural target.
- Then total \(P+BQ=O(B^2)\) requires **\(Q=O(B)=n_{\rm grp}^{1/6}\) per target**, after attempts and success probability are charged. Generic \(3+3\) MITM has query/table \(B^3\); full-table tradeoffs optimize to \(n^{6/11}>n^{1/2}\); \(6\)SUM is conjectured \(\Omega(B^{3-o(1)})\) with \(O(B^2)\) preprocessing; \(3\)SUM-indexing on the pair table has \(S\cdot T=\Omega(N^2)\). Any proposal that only reaches \(Q=B^3\) gives total \(B^4=n^{2/3}\), and exact grid routes \(Q=B^4\) are worse.

Zhang's algorithm does not touch this problem:

- Its sphere sum has one scalar unknown \(i\), represented by \(k_0\le a=\Theta(\sqrt b)\) digits. The solution weight is a product of rank-\(s\) nets at fixed points \(P,Q\) and linear combinations of their columns. The theta degeneration turns the digit sum into a quadratic Gaussian sum in \(s=O(\sqrt b)\) variables; the \(D^*=2^{O(\sqrt b)}\) factor and the \(b^{d/2}\) interval factor are intrinsic to that summation.
- In a 6-term decomposition one needs six *independent selection variables over a factor base* (or equivalently membership in an arbitrary x-coordinate subset). There is no arithmetic weight of the Zhang form whose support on digit vectors is “all six selected logs correspond to points with x in \(F\)” without giving one net column per factor-base point. Such a transfer would set \(s=\Theta(B)\), so even the branch count alone is \(2^{\Theta(B)}\), and the lattice Gaussian cost \(2^{O(s)}\) is \(\exp(\Theta(B))\), grossly worse than \(B^2=n_{\rm grp}^{1/3}\) and even worse than generic \(B^3\).
- The rational shell identity of Lemma 6.1 helps only when the restriction is a congruence \(v+Aw\equiv z\pmod B\) in the digits. The prime-order group \(\mathbf Z/n_{\rm grp}\) has no proper subgroup/quotient matching these residues; as already recorded in the Wagner audit, an exact reduction from \(\mathbf Z/n\) to low-bit congruences needs integer lifts/carries (costing at least fixed-arity constants and not simplifying unknown logs). For an arbitrary factor base, the distribution of logs of points with small \(x\) is pseudorandom/full rank in all tests performed here; there is no quadratic-phase description to feed the evaluator.

Therefore the honest conclusion is: **Zhang supplies novel algebraic/evaluator gadgets but no component that plausibly decouples into a practical \(n_{\rm grp}^{1/3}\) prime-field fixed-arity decomposition algorithm.** The only avenue with a mathematical chance of practical cube-root scale is to improve the paper's own \(L[1/2]\) bound/constants dramatically, and even that is high risk.

---

## 3. Ranked concrete research leads

Baseline accounting used for all leads (ordinary prime field, known/charged point counting, non-Bernstein, no concealed preprocessing): for \(m=6\) and factor base of \(B=n_{\rm grp}^{1/6}\) x-orbits, table/setup \(P=O(N)=O(B^2)=n_{\rm grp}^{1/3}\) field ops and \(O(N)\) field elements/bits memory (log factors allowed); target relations needed \(B\); per-target query \(Q\) must satisfy \(Q=O(B\,n_{\rm grp}^{o(1)})\). Total expected time \(T_{\rm tot}=P+B Q+{\rm LA}(n_{\rm grp}^{1/3})+\text{attempts/verification}\), so \(Q=O(B)\) gives \(B^2=n_{\rm grp}^{1/3}\). If a method's success probability per random target is \(p\), charge \(B Q/p\) and verification; if the solver uses exponential-time Gröbner/F4 or an oracle call costing \(2^{O(s)}\), that full cost counts in \(P,Q\). Conditional barriers: \(6\)SUM \(\Omega(B^{3-o(1)})\) for general algorithms and \(3\)SUM-indexing \(S T=\Omega(N^2)\) constrain generic routes; structured algorithms must exhibit the specific missing structure.

### Lead L1 (rank 1): Compress/audit the local interval–Gaussian evaluator and extract explicit \(D^*\) constants

**Mathematical hypothesis.** The dominant finite-size exponent of Zhang's algorithm comes from the joint evaluation of \(d\) affine interval restrictions and the \(2^{O(s+d\log\log b)}\) short-box/dyadic-scale machinery (Theorem 9.1), which currently supplies the factor \(b^{d/2}\) and part of \(D^*\). There may exist a sharper joint evaluator for sums
\[
\sum_{z\in\mathbf Z^s}e^{-\pi G(z)}e(Q(z))\prod_{i=1}^d\mathbf1_{[a_i,a_i+L_i)}(p_i(z))
\]
with cost \(2^{c(s+d)}\,\operatorname{poly}(b,M,\log L)\) for an explicit absolute \(c\) (or, more modestly, with \(d\mapsto o(d)\) in the exponential and a much smaller \(\log L\) exponent), obtained by merging the \(d\) interval half-line tests into coupled quadratic/norm constraints using the Lemma 6.1 redundant-digit identity or a sharper continuous-discrete Gaussian conversion. Even if no asymptotic improvement is found, an explicit constant audit of \(D^*,s,d\), rounding precision and table storage may show whether any finite key size (256/384/521 bits) could ever benefit.

**Why cube-root possible (and the quantitative hurdle).** Current local-node log cost is approximately
\[
6\frac{b}{d}+\frac d2\log_2 b+O(\sqrt b),
\]
whose balance at \(d\sim\sqrt{12b/\log_2b}\) gives precisely \(\sqrt{12}\sqrt{b\log_2b}\). If the \(d\)-interval factor were replaced by \(2^{c d}\) with no \(\log_2 b\) multiplier, the balance \(6b/d+c d\) would be \(2\sqrt{6c\,b}\), removing the \(\sqrt{\log b}\) factor. At \(b=256\), to beat \(b/3=85.3\) bits one needs \(2\sqrt{6c\cdot256}+\)(explicit \(D^*\) log plus arithmetic constants) \(<85.3\). For \(c=1\) the first term is \(78.4\) bits, leaving almost no room; \(c\lesssim0.5\) leaves room for a modest \(D^*\). Thus any positive result requires both removing the \(\sqrt{\log b}\) factor and keeping explicit constants small, not merely an asymptotic exponent improvement. If \(c\) is even modestly larger, the approach fails practical cube-root scale despite formal \(L[1/2]\) superiority.

**Smallest falsifiable theorem/experiment.**
1. **Constant/precision audit of Theorem 9.1 and Appendix A:** implement a standalone exact/arbitrary-precision version for \(s=1,2\), \(d=2,3\), \(L=2^{10},2^{20},2^{40}\), several precisions \(M=20,40,80\). Test worst-case half-integer endpoints, nearly dependent affine functions \(p_i(z)\), and inputs saturating \(\min G\ge-b\). Check the claimed error \(<2^{-M}\), the exact dyadic-scale group count \(\prod(1+2J_i)\), and the reciprocal-removal interpolation error. Extract actual operation counts and compare with the theorem's \(2^{O(s+d\log\log b)}(\log L)^d\) dependence. This is a direct falsification test of the load-bearing analytic claims.
2. **Compression theorem/counterexample:** formulate the sharpened statement for the product of \(d\) interval indicators. Prove either (a) an approximation to \(2^{-M}\) by \(2^{c d}\operatorname{poly}(b,M,\log L)\) Gaussian/lattice calls, or (b) a lower bound showing that any shared-scale/diagonalized Gaussian scheme for \(d\) independent half-lines at worst-case offsets needs \(\Omega((\log L)^d)\) frequencies/calls to reach absolute error below the corner mass. A concrete small-\(d\) numerical counterexample to a proposed merged-scale scheme (error \(>2^{-M}\) or operations still \(\prod J_i\)) falsifies that scheme immediately. Then derive the explicit \(b\)-dependent total exponent using the exact integer parameter rule, including all constants in \(D^*\); test whether \(T\le q^{1/3}\) at \(b=256\) and \(b=521\) under the most optimistic proved constants.

**Full cost accounting (current vs target).** Current deterministic algorithm has no external oracle (all subroutines, including Theorem A.1, are deterministic arithmetic), preprocessing polynomial in \(b\) plus table construction/series arrays of total space \(D^*Y^2\) bits, time
\[
T\le D^*\bigl(Y^{10}+Y^6 b^{d/2}\bigr)
\]
and no relation-collection attempts or heuristic success probability. Its “oracle” costs are explicit: each node uses \(\le D^*Y^4\) Gaussian calls, each \(\le D^*b^{d/2}\); lattice Gaussian itself uses \(2^{O(s)}\) time/space and polynomial dependence on precision/input bit length. A successful compression with explicit constants must report: (i) \(C_D\) with \(\log_2D^*\le C_D\sqrt b\); (ii) preprocessing time/memory including all Lemma 6.1 tables of length \(\Theta(hB^2)\) and all series arrays; (iii) per-query/local-node call counts and precision; (iv) total at \(b=256,384,521\) vs \(b/3\) and vs \(2^{b/2}\) rho. Memory target must be charged, not hidden in \(D^*\).

**Stopping rule.** Stop (negative for practical cube-root) if: (i) the standalone audit finds any incorrect error/precision/cost bound in Theorem 9.1 or Appendix A that invalidates the stated \(\sqrt{12}\) bound (report as paper defect); or (ii) an explicit constant audit proves that even the optimistic \(2^{O(\sqrt b)}\) bound (including \(\log_2D^*\), table building, and precision) exceeds \(b/3\) for all \(b\le2048\) by a large factor, while the compression theorem cannot reduce \(c\) below the required threshold; or (iii) the sharpened interval-evaluation scheme fails the worst-case small-\(d\) error/operation test. Do not spin up large heuristic parameter searches without a proved evaluator improvement.

### Lead L2 (rank 2): Test whether regularized quotient/telescoping \(\Omega\) yields a cheaper exact rank-\(m\) decomposition relation than Semaev/net numerators

**Mathematical hypothesis.** Although the net zero law is equivalent to the Semaev point-sum relation on a sign cover, the regularized \(\Omega(v)\) of Prop. 3.2 may provide, for \(v\) encoding a multi-point relation (e.g. all-ones vector or a short coefficient vector), a rational exact zero-test whose numerator factors more favorably or has lower circuit/degree after specializing one point to target and the others to factor-base roots. In particular, perhaps the quotient factors \(C_{b,v}\) cancel the Vandermonde/sign-cover denominators that forced Idea 3's net numerator to norm back to Semaev, exposing a factorized pair-sum expression that can be evaluated on the \(N\)-element pair table in \(\tilde O(N)\) or queried in \(O(B)\) per target.

**Why cube-root possible.** If the zero-test for \(T\in 6F\) (or a lower-arity relation in a recursive/chain decomposition) can be expressed as a univariate polynomial of degree \(O(N)=O(B^2)\) in a pair-table parameter, with factorization into degree-\(O(1)\) pieces, then evaluating/testing it on all \(N\) pair points costs \(\tilde O(N)\) preprocessing/query rather than \(\tilde O(N^2)\). Combined with \(B\) targets, \(B\cdot \tilde O(N)=B^3\) is not enough; one needs query \(O(B)\) after \(O(N)\) setup, i.e. either a root-intersection/norm test computable in \(\tilde O(N)\) total per target and a way to amortize across \(B\) targets, or a genuine batch/witness structure. The hypothesis is therefore stronger: \(\Omega\)'s factorized structure must reduce the *per-target* 3SUM-indexing query from \(N\) (or \(N^2\) polynomial grid) to \(O(B)\) or allow batching \(B\) targets below \(B N\). Ideal outcome: a factorization yielding a data structure of size \(O(N)\) supporting membership \(Q=O(B)\).

**Smallest falsifiable theorem/experiment.**
1. **Symbolic rank-3/rank-4 check:** use generic points \(P_1,\dots,P_r\) and small admissible odd annihilators/chains (e.g. \(M=5\) with chain \(0<1<2<5\), and \(M=7\)). Compute \(\Omega(v)\) numerator/denominator for all-ones \(v=(1,\dots,1)\) (and relevant signed vectors) symbolically over \(\mathbf Q(a_i,x_i,y_i)\). Verify Prop. 3.2, compare to the determinant net \(N_r\), check whether \(\Omega\) introduces factors that cancel on \(\sum [v_i]P_i=O\) beyond the net numerator, and compare term/gate counts and degrees after clearing denominators with \(N_r\) and Semaev \(S_r\). Any claimed simplification must survive substituting \(y_i^2=x_i^3+a x_i+b\) and target-fixing one coordinate.
2. **Finite-field decomposition scaling:** on T101/T211 (and possibly T1009 for small \(B\)), for \(B=2,3,4,5\) compute the exact numerator/ideal for 3- and 4-term decompositions using \(\Omega\), saturating appropriately, and compare F4/qdim/time and factor degrees against direct Semaev and Idea 3 net systems. Specifically test for factor(s) linear in the target \(T\) in the resultant/norm over the factor base and measure their degree at roots of \(L_S(x)\); measure whether the specialized test can be evaluated on the pair table \(C\) with exponent \(<2\) in \(N\) (grid \(N^2\) baseline) or beats \(B^3\) MITM.
3. **Quantitative barrier check:** if after target/factor-base specialization the resultant/norm contains the Semaev polynomial or a univariate polynomial of degree \(\Theta(N)\) with dense coefficients, then exact root testing on \(N\) points still incurs \(\Theta(N)\) reads/tests per target unless target-independent preprocessing factorizes it; show the factorization cannot be reused across random targets.

**Full cost accounting.** Baseline setup \(P=O(N)\) for pair table \(R_2,C\); memory \(O(N)\). Candidate query must be costed as field operations plus F4/linear algebra if used: a direct sparse-F4 solve with exponential qdim is charged its actual time/space and cannot be treated as polynomial for asymptotic claims. If the method only gives \(Q=\Theta(N)=\Theta(B^2)\), then \(B Q=B^3=n_{\rm grp}^{1/2}\) (rho parity) — not cube root; if only generic MITM \(Q=B^3\), total \(B^4=n_{\rm grp}^{2/3}\); exact grid \(Q=N^2=B^4\), total \(n_{\rm grp}^{5/6}\) at fixed \(\beta=1/6\). If a factorization yields \(Q=O(B)\) after \(O(N)\) setup, then total \(N+BQ=O(B^2)=n_{\rm grp}^{1/3}\), memory \(O(N)\), plus LA on genus-6?/genus-? curve with \(n^{1/3}\) size (charged; standard index-calculus LA cost \(\tilde O(N^2)\) would actually exceed cube root unless avoided/sparse structure helps, so include LA explicitly in total!). This last point is important: our OPEN_PROBLEM formula includes \({\rm LA}(n^{2\beta})=\mathrm{LA}(n^{1/3})\); if linear algebra is dense \(\tilde O(N^2)\), it can destroy total \(n^{1/3}\). Any successful lead must also exhibit a relation system solvable in total \(\le n^{1/3+o(1)}\) or avoid LA via direct point decomposition. State whether decomposition is used only as an oracle for index calculus (then LA counted) or as direct ECDLP step (e.g. retry shifts).

**Stopping rule.** Stop if: Prop. 3.2/computation shows \(\Omega\)'s numerator ideal is equivalent to the net relation with no new target-linear factor or sparse circuit gain; or specialized zero-test degree/term count is at least a net/Semaev factor of comparable density and exact experiments show F4/time no better (or worse) than direct Semaev; or any resulting query is \(\ge c B^3\) or requires grid \(\Theta(N^2)\); or a candidate factorization only yields total \(B N=\Theta(n^{1/2})\). Do not proceed to rank-5/6 formulations unless a new algebraic factorization theorem appears at rank 3/4.

### Lead L3 (rank 3): Test Lemma 6.1 shell weights as a compact 6SUM/3SUM-indexing primitive for arbitrary/log factor bases

**Mathematical hypothesis (to be falsified).** Lemma 6.1 turns \(h\) simultaneous base-\(B\) residue constraints into rational weights on a single squared-norm shell \(j\le H_h=\Theta(hB^2)\), with weights computable in \((B+h)^{O(1)}\) bit operations. Since \(B=n_{\rm grp}^{1/6}\), six unknown factor-base logs modulo \(n_{\rm grp}\sim B^6\) can be expanded in base \(B\) with only \(36\) digits. Perhaps the condition \(x_1+\cdots+x_6=T\pmod{n_{\rm grp}}\), together with membership of each \(x_i\) in the log-set \(S_F\subset\mathbf Z/n_{\rm grp}\) of the factor base, can be encoded using a constant number of such shell constraints and evaluated by lattice/Gaussian methods in \(\operatorname{poly}(B)=n_{\rm grp}^{1/3}\) time after \(O(B^2)\) preprocessing, yielding a 3SUM-indexing data structure of size \(O(N)\) and query \(O(B)\). A weaker explicit hypothesis: for every \(B\)-subset of \(\mathbf Z/n\), the 6-fold sum convolution (or its zero/nonzero pattern) lies in the span of \(O(B^2)\) shell/quadratic-phase functions modulo suitable auxiliary moduli, with sparse coefficients evaluable in \(O(B)\) per query.

**Why cube-root possible.** The identity is a way to replace many hard local constraints by one global quadratic norm, exactly the kind of compression that could beat \(B^3\) MITM if the factor-base membership condition also had low-complexity quadratic-phase structure. At \(B=n_{\rm grp}^{1/6}\), the shell count \(H_h\sim B^2\) is only \(n_{\rm grp}^{1/3}\), matching the preprocessing budget \(N\); a data structure indexed by shells could in principle have size \(N\) and answer a target query in \(O(B)\). This is the natural “decoupling” test of the paper's rational identity from its \(\sqrt b\)-dimensional scalar digit sphere.

**Expected obstacles (why likely negative).** The identity handles congruences of the form \(v+Aw\equiv z\pmod B\) in integer variables that are already digits of a known number. Our factor-base log-set \(S_F\) is an arbitrary subset of \(\mathbf Z/n\) (pseudorandom-scale in all coordinate tests); there is no known low-degree/quadratic-phase representation of its indicator. The group \(\mathbf Z/n_{\rm grp}\) has no quotient mod \(B\); encoding \(x_1+\cdots+x_6\equiv T\pmod{n_{\rm grp}}\) via integer sums requires carry/lift enumeration and the unknown \(x_i\) are not known digits for factor-base points. Also large Gaussian sums typically cost exponential in dimension, so even if a formal representation existed, query evaluation must avoid \(2^{O(h)}\) or \(\Omega(B^3)\) period enumeration.

**Smallest falsifiable theorem/experiment.**
1. **Rank/dictionary test on small curves with known labels:** use T101, T211, T1009 (or random prime-order toy curves) with exact log tables. For random subsets \(S\subset\mathbf Z/n\) of size \(B\) and for the actual small-\(x\) factor-base log sets, form the target vector \(v_T(z)=\#\{(x_1,\dots,x_6)\in S^6:\sum x_i=T\}\) over all \(z\in\mathbf Z/n\). Build the shell/quadratic-phase dictionary explicitly for small moduli \(B\) and small \(h\) (Lemma 6.1 weights \(c_j\), plus Fourier phases for auxiliary primes) and compute the dimension of its span / minimal residual when fitting \(v_T\) or its indicator. Compare with planted structured controls (interval log sets, subgroup-coset logs where the answer is analytically known). If the random/actual factor-base vectors have full residual and lie outside the span with probability overwhelmingly close to 1 while controls fit, the compact-representation hypothesis is falsified.
2. **Counting/rank theorem:** prove a lower bound on representing arbitrary subset indicators or arbitrary 6-fold sum vectors by \(M=O(B^2)\) quadratic-phase/shell functions—e.g. random subset counting: for fixed \(M\) basis functions, a uniformly random vector in \(\mathbf F_p^n\) lies in their span with probability at most \(p^{M-n}\), while random subset convolution vectors are close to uniform; or exhibit two subsets with identical shell data at all \(j\le H_h\) but different 6SUM answers. Such a collision is an explicit falsifying certificate. Also test the congruence-to-group mismatch: show that the residue-class data modulo any small \(B\) is consistent with many different lifted log sets \(S\) giving different 6SUM answers, so shell information modulo \(B\) alone cannot determine membership in \(S^6\).
3. **If attempting a positive construction:** specify the exact encoding of \(S_F\) into variables \(v,w\) and the evaluation algorithm for the resulting shell count; implement for \(B=2,3,4,5\) and measure operation growth; any \(2^{O(h)}\) frequency sum or \(\Theta(B^3)\) precomputation kills the cube-root claim.

**Full cost accounting.** Proposed target: preprocessing \(O(B^2)=\tilde O(N)\) field/modular ops and \(O(N)\) field elements; per target query \(Q=O(B\operatorname{poly}\log n)\); attempts/relations \(B\) targets -> total \(O(B^2)=n_{\rm grp}^{1/3}\) (plus verification/polynomial LA if applicable). If lemma weight construction costs \((B+h)^{O(1)}\) per level with \(h=O(1)\), this fits; if \(h\) must grow with six base-\(B\) digits or if the shell count requires summing over periods/frequency tuples, charge the product of periods, auxiliary primes, CRT bit lengths, and memory for tables. Any shell evaluation by lattice Gaussian of dimension \(s\) costs \(2^{O(s)}\); even \(s=36\) has \(2^{36}\) constant, and if \(s\) grows like \(\sqrt b\) or \(B\) it is hopeless. Generic baselines to compare: MITM table/query \(B^3=n_{\rm grp}^{1/2}\) and total with \(B\) targets \(B^4=n_{\rm grp}^{2/3}\) (or table reused \(B^3+B\cdot B^3\)); full-table optimum \(n_{\rm grp}^{6/11}\); exact grid \(N^2=B^4\) per target; conditional 6SUM/3SUM-indexing barriers.

**Stopping rule.** Stop once a random-subset/actual-factor-base dictionary fit leaves nonzero residual and a rank/collision argument proves that arbitrary log sets require \(\Omega(B^3)\) data or preprocessing for exact shell/quadratic-phase representation; or once the only proposed encoding requires \(h\) or lattice dimension growing with \(B\)/\(\sqrt n\) or enumerating \(B^3\) carries/triples; or if small-\(B\) implementation already exceeds \(cB^3\) operations/preprocessing. Record negative result; do not search larger curves without a new representation theorem for arbitrary subset indicators.

---

## 4. Candidate audit questions and suspected gaps/errors from reading

These are **questions from a first read**, not confirmed defects. They are ordered roughly by impact on the paper's claims and on any attempt to extract practical consequences.

1. **Block decomposition without factoring \(\#E(k)\).** Sec. 4.1 says “for each nontrivial block \(N_j\) multiply by \(N_E/N_j\)” and then discusses \(\ell^a\) blocks for \(\ell=2,p\). Does the algorithm explicitly use only the three blocks \(2^a,p^b,M\) (where \(M=N_E/(2^ap^b)\) is not factored), so preprocessing remains polynomial-time? If it instead requires prime-power blocks for all primes dividing \(M\), factoring \(N_E\) is not known polynomial-time classical and the claimed preprocessing/bit bound would be false. The surrounding text suggests three blocks, but this should be stated explicitly.

2. **Hidden constant in \(D^*=2^{O(\sqrt b)}\) and practical meaning of space \(D^*Y^2\) bits.** Lemma 6.1’s construction stores/enumerates weights up to \(H_h=\Theta(hB^2)\) with \(B\approx2^{b/a}\); at \(b=256\) this is already \(B^2\approx2^{32}\) per table times \(h\sim O(\sqrt b)\). Regardless of asymptotic \(o(X_b)\), an explicit constant bound for \(\log_2D^*\), number/size of tables, denominator bit lengths and CRT precision is needed. Is the paper’s statement “space \(D^*Y^2\) bits” meant to absorb factors like \(B^2\) with exponent constant at least 2, making practical storage exabytes even at 256 bits? The asymptotic statement is not a resource estimate.

3. **Theorems 9.1 and Appendix A are load-bearing and long.** Check in detail: (a) the claimed \(2^{O(s)}\) time/space of the lattice Gaussian routine, especially the rank-\(2s\) Gram computation, averaging over \(2^s\) characters, precision growth along the single recursive child, and exact tie/Voronoi preprocessing; (b) whether the factor \((\log L)^d\) and \(2^{O(d\log\log b)}\) are correctly bounded against \(D^*b^{d/2}\) with explicit constants; (c) positivity of the completed form and lower bound on the real minimum in every call, including near-dependent affine functions; (d) total rounding/error budgets in Sec. 8–9 add to \(<2^{-M}\). A small-parameter exact/numerical implementation of the interval evaluator and lattice Gaussian summation is the most direct independent check.

4. **Lemma 6.1 modular-form/constructive weights.** Verify: the theta modular transformation and the scalar action on the column of theta functions for \(\Gamma_1(N_0)\); the valence-form argument that vanishing through \(H_h=\lfloor hN_0^2/12\rfloor\) forces \(F=0\); the common multiplier/trivial twelfth power claim; the constructive elimination over \(\mathbf Q[X]/(X^{H_h+1})\) and the claimed polynomial bit bound for common denominators/pivot minors; and Example 6.2/7.1 at \(p=3\). In particular, the proof uses \(H_h+2\) retained vectors and pivot minors; confirm the minor bit lengths are truly polynomial in \(b\) (not exponential in \(h\) or \(B^2\)).

5. **Lemma 4.1 isolation proof and all equality cases.** In the carry identity, check the claimed lower bound \(\sum_j(u_j^2-(B-1)|u_j|)\ge\sum_j|\Delta_j|\) and the uniqueness up to norm gap \(2\) for all \(k_0\le a\), odd \(B\), and arbitrary carry sequences with \(t_0=t_{k_0}=0\). Confirm that centers/radii used for order and log search contain no second represented integer of order multiple \(r\) (or a solution and an out-of-range lift) that could cancel the decisive weight. The proof sketch is plausible but deserves an exhaustive small-\(B\), small-\(k_0\) check plus symbolic verification of the inequality.

6. **Cancellation-free sphere logic.** Proposition 3.2 proves \(\Omega(v)\ne0\) iff \(R_v=O\) under the annihilation hypothesis, but the query sums are over all \(x\) on a sphere; the paper needs that on the decisive sphere only one *integer* contributes and no other represented integer contributes nonzero weight. Check the center/range inequalities for both order and log phases, including wrap-around modulo \(r\), negative centered values, direct-scan boundary \(r=8aB\), and \(k_0=0\)/dimension-zero updates. Does \(W_{2A_hv+e}\) ever vanish at a legitimate solution because \(P\) or \(2P\) fails admissibility (e.g. small order, \(Z_i=0\), repeated columns), and are the shift/exclusion fallbacks sufficient for all small curves?

7. **Sec. 4.3 column construction and index/degree bounds.** Verify there are at most \(O(a+gd)\) columns, that the base-\(B\)/base-\(Y\) convolution without carries represents the required endpoint/index operations, that the shift to avoid \(O\) and previous points/negatives succeeds with at most \(2j-1\) exclusions under \(r>8aB\), and that the change-of-basis formula (Stange Prop. 4.3) applies to the regularized \(C_{b,v}\) in all characteristics. Check whether \(b_\nu\le Y\) and the \(H_C\le D^*\) bound are correctly accounted when several quotients are multiplied and paired.

8. **Late division and shared lifts (Sec. 7, Examples 6.2/7.1).** The examples show why independent lifts or early division fail. Check the general proof: the denominator \(D_w\) may have \(p\)-adic valuation \(e\) growing; \(M_0=p^{e+1}\); all units are lifted once and shared; interpolation in \(R[t]\) has node differences units; taking power-basis representatives mod \(M_0\), dividing each coordinate by \(p^e\), and reducing mod \(p\) is well-defined. Verify there is no issue with \(K\ge N\) truncation, degree of \(\hat H\), nodes colliding in small fields (fallback condition \(2^{o(b)}<q-1\)), or nonunit/evaluated-zero bases at nodes (handled by positive shifted exponents).

9. **Slope partition and interval bounds (Sec. 6.2–6.3).** Verify the choice of \(\lambda_j=B^{2j}/(4K)\), the counts of levels for the first/middle/last differences, the assertion \(|l|\le1+\sqrt{2K}\), the bound \(|\nu k|\le Y^2D^*\), and that the finite support/truncation modulo \(t^{K+1}\) drops only noncontributing terms. Check the parity substitution for odd \(L\) is bijective and the reflection involution preserves all quadratic constraints when multiple factors are present.

10. **Integer reconstruction/auxiliary primes (Sec. 8).** Check the norm/size bounds \(D_Z,U_Z\), the deterministic prime bound via trial division to \(J=16T^2\), the claim that at each auxiliary prime at least \(D_Z+1\) field elements avoid all roots of the relevant polynomials, the signed CRT reconstruction, and the precision \(\eta\) calculation including transforms of \(f\) and accumulated rounding. The constants in the error bound and the number of auxiliary primes should be independently verified.

11. **Finite-size parameter rule and crossover.** The text derives \(\sqrt{12}\) using \(d\sim\alpha\sqrt{b/\log_2 b}\) and \(\log_2Y=b/d+o(\sqrt b)\). At cryptographic bit lengths \(b\le4096\), \(a/d<1\) so \(g=1\), and the exact rule (4.1) has \(Y=B=2^{2\lceil b/(2a)\rceil}+1\), making \(\log_2Y\) differ from \(b/d\) by \(O(\sqrt b)\) bits; e.g. our table gives leading local exponent \(176\) bits at \(b=256\) versus the smooth asymptotic estimate \(\approx3.46\sqrt{256\cdot8}=156.8\) bits, before adding \(\log_2D^*\). Confirm the paper’s statement “neither bound predicts a practical crossover” and avoid quoting \(\sqrt{12}\) as a finite-size resource estimate.

12. **Lean scope and formalization dependencies.** Verify from the actual `ec-dlog-lean-v1` archive (not available in this workspace): the exact declarations `SearchAt(c)` / `OrderAndSearchAt(c)`, module count and axiom audit, and that the Lean algorithm differs from the explicit \(\sqrt{12}\) sphere/branch/lattice-sum algorithm. Confirm that the supplementary Lean files only check tape confinement and clock calculation under hypotheses, and that no theorem end-to-end formalizes the explicit \(O(\cdot)\) constants or the \(\sqrt{12}\) argument. The paper itself states Theorem 1.2 is awaiting human review and is primarily AI-generated; until independent review, all \(\sqrt{12}\), \(D^*\), and cost claims are provisional.

---

## 5. Deliverable status

- Only this file, `PAPER_OVERALL_EXTRACTION_IDEAS.md`, was created; no existing workspace file was modified.
- No practical algorithm, no practical crossover, and no \(O(n^{1/3})\)/ECDLP claim is made. The ordinary prime-field practical non-Bernstein cube-root objective remains open and unachieved.
