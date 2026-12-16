# CODEX9_INTERPOLATION_OPTION.md

**Assignment A.1 (CODEX_NEXT_IDEAS_9.md): common-inverse-removal interpolation in Zhang's EC paper, §7.**
Date: 16 December 2026. Scope: local algebraic improvement plus independent exact checks. No existing project files were modified.

Deliverables:
- `CODEX9_INTERPOLATION_OPTION.md` (this note)
- `codex9_interpolation_check.py` (deterministic exact checker, no external libraries)
- `codex9_interpolation_output.txt` (saved run: 472/472 assertions passed, 0 failed, ~2.14 s on the author's shell)

**Evidence labels used below**
- **PROOF**: algebraic derivation over commutative rings / the paper's stated setup. This is a local derivation, not a certification of the whole paper.
- **TOY**: exact finite computation in this workspace, over small rings. Useful falsification/confirmation only; not a proof of Zhang's full Sections 7–10 pipeline.

---

## 1. Re-derivation of the algebra (PROOF)

### 1.1 Setup and the original shifted pair

Fix one group (one sum of the form (4.6), one branch, one choice of differences in §6.3), including its shared lifts and signed terms. Let

\[
R=(\mathbb Z/M_0\mathbb Z)[t_0]/(\widetilde f),\qquad M_0=p^{e+1},\qquad D_{\rm w}=p^eD',\quad p\nmid D',
\]

with \(\widetilde f\) a monic lift of the irreducible \(f\), so \(R\) is a local ring with maximal ideal \(pR\), residue field \(k\simeq\mathbb F_{p^m}\), and every element with nonzero residue is a unit. For each shifted pair index \(i\), the shared lift of the original unit base is \(V_i\), and the paper sets

\[
U_i=[V_i^{a_i}]_K,\qquad U_i'=[V_i^{-a_i}]_K\in R[t],
\]

both of degree at most \(K\). Because \(V_i^{a_i}V_i^{-a_i}=1\) in the full series ring,

\[
U_iU_i'\equiv1\pmod{t^{K+1}},
\tag{1.1}
\]

and \(U_i(0)\in R^\times\), so \(U_i\) is a unit in \(R[t]/(t^{K+1})\). In particular, negative powers \(U_i^{P_i}\) with \(P_i\in\mathbb Z\) are well defined in \(R[t]/(t^{K+1})\) (exponents add for units).

In §7.2, the exponent polynomial \(P_i(z)\in\mathbb Z\) is an integer-valued quadratic in the variables \(z\), expressed in the basis \(1,z_j,\binom{z_j}{2},z_jz_k\). Under the global bound \(|z_j|\le C\), \(C\ge1\), every basis element has absolute value at most \(C^2\), so

\[
|P_i(z)|\le C^2=J_0-1,\qquad J_0=C^2+1.
\]

The paper replaces the original truncated power \(U_i^{P_i(z)}\) by the ordinary polynomial

\[
U_i(t)^{P_i(z)+J_0}\,U_i'(t)^{J_0}.
\tag{1.2}
\]

Both exponents are \(\ge1\), and their sum is \(P_i+2J_0\le 3J_0-1<3J_0\). In \(R[t]/(t^{K+1})\), by (1.1),

\[
U_i^{P_i+J_0}(U_i')^{J_0}=U_i^{P_i}(U_iU_i')^{J_0}\equiv U_i^{P_i}\pmod{t^{K+1}}.
\tag{1.3}
\]

For a group with \(r_0\) shifted pairs and support exponent bound \(0\le E(z)\le E_*\), summing (1.2) over the support gives the ordinary interpolating polynomial \(\widehat H(t)\) of degree less than

\[
N=1+E_*+3Kr_0J_0
\tag{1.4}
\]

after bounding each pair's degree by \(K(3J_0-1)\) and rounding to \(3KJ_0\) (paper (7.4)). Terms with negative \(E\) occur only off the support and are handled only at nodes, where they cancel between the two sides of a signed difference (see §1.4).

### 1.2 Coordinate bounds and the strict-positivity shift

On the **whole quadratic domain of the fixed group**—including terms whose exponents exceed \(K\) and are later discarded, both separated indicators of every signed difference, and the substituted parity variables—bound each exponent \(P_i\) by

\[
l_i\le P_i(z)\le u_i,\qquad l_i,u_i\in\mathbb Z.
\tag{1.5}
\]

How to obtain safe bounds in the paper's setup (all from the full domain, not support only):

- individual coordinate bounds from the scalar sphere, each level ball \(R_j\le H_{h_j}\), and the top ball \(\sum_y z_y^2\le V_*\);
- for a cross term \(z_a z_b\), the product of the two individual bounds; for two distinct coordinates of the same Euclidean ball \(\sum_{y\in G} z_y^2\le R\), the bound \(|z_a z_b|\le R/2\) (or \(\lfloor R/2\rfloor\)), since \(2|z_a z_b|\le z_a^2+z_b^2\le R\);
- the parity replacement separately: \(L=v+\sum c_jz_j'\), \(v=1+2z'-\sum(c_j\bmod2)z_j'\), using the bounds on \(z'\) and the \(z_j'\);
- for integer binomials \(\binom{m}{2}\), use the endpoints and \(0\) as safe bounds (equivalently \(|z(z-1)/2|\le(\max|z|^2+\max|z|)/2\));
- any linear combination of basis terms uses the triangle inequality with these bounds.

Define

\[
s_i=\max(0,\,1-l_i)\in\mathbb Z_{\ge0}.
\tag{1.6}
\]

**Strict positivity.** For every point of the domain:

- If \(l_i\le0\), then \(s_i=1-l_i\), so \(P_i+s_i\ge l_i+1-l_i=1\) and \(P_i+s_i\le u_i+s_i\).
- If \(l_i\ge1\), then \(s_i=0\), so \(P_i+s_i=P_i\ge l_i\ge1\) and \(P_i+s_i\le u_i\).

Thus

\[
1\le P_i(z)+s_i(z)=P_i(z)+s_i\le u_i+s_i
\tag{1.7}
\]

on the whole domain, with a **single fixed nonnegative integer** \(s_i\) per pair and group. The “\(1-\)” in (1.6) is exactly what enforces the paper's strict positivity \(P_i+s_i\ge1\): if \(l_i=0\), then \(s_i=1\), not \(0\); if \(l_i=-r\), then \(s_i=r+1\). The minimal shift for nonnegativity would be \(\max(0,-l_i)\); strict positivity costs at most one extra factor of \(U_i\).

The new summand is the ordinary polynomial

\[
\prod_i U_i(t)^{P_i(z)+s_i}\cdot t^{E(z)}\quad\text{(on support)},\qquad P_i(z)+s_i\ge1.
\tag{1.8}
\]

No inverse factor \(U_i'\) and no inverse at any node appears.

### 1.3 Node count for the new interpoland

Let \(K_i=\deg_t U_i\le K\). On the support \(E(z)\ge0\), each term of (1.8) has \(t\)-degree at most

\[
E(z)+\sum_i K_i(P_i(z)+s_i)
 \le E_*+\sum_i K_i(u_i+s_i).
\]

Hence the ordinary interpolating polynomial \(\widehat H_{\rm new}(t)\) has degree strictly less than

\[
\boxed{N'=1+E_*+\sum_i K_i(u_i+s_i)\le 1+E_*+K\sum_i(u_i+s_i).}
\tag{1.9}
\]

The sum runs over all shifted pairs of the group (including pairs introduced when \(t^E\) is expanded in the basis (7.2), if that is done at the interpolation stage). The same safe count works if some leading coefficients are zero divisors or vanish: it is an upper bound on formal \(t\)-degree. A safe number of interpolation nodes is \(N'\), provided \(k\) has at least \(N'\) distinct nonzero elements to lift (the paper's \(\log_2 N=o(n)\) condition).

**Comparison with the original bound.** Using the same coordinate bounds and a global \(J_0\) valid on the domain (so \(s_i\le J_0\) and \(P_i+J_0\ge1\)):

- Original per-pair max exponent sum: \(u_i+2J_0\), hence tight old degree addend \(\sum_i K_i(u_i+2J_0)\).
- New per-pair max exponent: \(u_i+s_i\), hence new degree addend \(\sum_i K_i(u_i+s_i)\).
- Saving per pair in the degree addend: \(K_i(2J_0-s_i)\ge K_iJ_0\).

Under the paper's uniform bound \(|P_i|\le C^2=J_0-1\) (so \(l_i=-C^2,\ u_i=C^2,\ s_i=C^2+1=J_0\)):

\[
u_i+s_i=2C^2+1=2J_0-1,\qquad
N'\le 1+E_*+(2J_0-1)K r_0,
\tag{1.10}
\]

versus \(N\le 1+E_*+3KJ_0r_0\). The pair addend shrinks by a factor \(\approx2/3\) (exactly \((2J_0-1)/(3J_0)\)).

**Small correction to the advisory wording.** CODEX_NEXT_IDEAS_9.md §A.1 says “Even keeping the old shift and \(|P_i|\le J_0\) replaces \(3Kr_0J_0\) by at most \(2Kr_0J_0\).” Under the actual paper bound \(|P_i|\le C^2=J_0-1\), the exact new constant is \(2J_0-1<2J_0\) per pair, so the statement is true as written for that bound. If one only assumes the looser \(|P_i|\le J_0\), then \(l=-J_0\), \(s=J_0+1\), \(u+s=2J_0+1\), i.e. \(2Kr_0J_0+Kr_0\), not literally \(2Kr_0J_0\). This bookkeeping difference is irrelevant asymptotically but is stated here for exactness. Also, keeping the **old** representation (1.2) cannot give \(2J_0\): its per-pair exponent sum is \(P+2J_0\le3J_0-1\).

### 1.4 Signed \(t^E\), off-support cancellation, and node evaluation

- **Signed \(t^E\).** Keep \(t^E\) separate exactly as in §7.3. On the support, \(E\ge0\) and \(E\le E_*\), contributing the \(E_*\) term in (1.9) and nonnegative formal \(t\)-powers to \(\widehat H_{\rm new}\). Off the support, \(E\) may be negative; it is never used as a formal power of \(t\). At a node \(\lambda\), \(\lambda\) is a lift of a nonzero residue of \(k\), hence \(\lambda\in R^\times\), so \(\lambda^E\) is defined for either sign of \(E\).
- **Off-support cancellation.** Expand each signed difference into its two sides with their indicators. For a fixed domain point \(z\) with \(E(z)<0\) (or any off-support point), both sides use the **same** \(P_i(z)\), the **same** \(s_i\), the **same** lifted unit values \(U_i(\cdot)\) (or their evaluations at the same node \(\lambda\)), the same \(\lambda^E\), and the same weight tables/sign factors. Hence the two sides are identical up to opposite sign, and cancel at the node before any interpolation or truncation. Using one common \(s_i\) for both sides is essential; a side-dependent shift breaks cancellation (negative control in §2.3). The only place a negative \(E\) is used is this node-level cancellation.
- **Unit series vs scalar node values.** \(U_i(t)\) is a unit in \(R[t]/(t^{K+1})\), but evaluating at a scalar \(\lambda\in R\) does not preserve invertibility. \(U_i(\lambda)\) can be \(0\) or a nonzero zero divisor in \(pR\) (the paper explicitly allows nonzero nonunits and zero; Example 7.1 and §10.2 give \(3\in\mathbb Z/9\mathbb Z\)). In (1.8) at a node we only compute \(U_i(\lambda)^{P_i+s_i}\) with exponent \(\ge1\):
  - if \(U_i(\lambda)\) is a zero divisor, positive powers are still defined by repeated multiplication;
  - if \(U_i(\lambda)=0\), the positive power is \(0\);
  - no inverse of \(U_i(\lambda)\) is ever required.
  The original representation (1.2) also uses only positive exponents at nodes. Neither method relies on \(U_i(\lambda)U_i'(\lambda)=1\): (1.3) is an identity in the truncated polynomial ring \(R[t]/(t^{K+1})\), before evaluation; at scalar \(\lambda\), \(U_i(\lambda)U_i'(\lambda)\) typically differs from \(1\) (indeed the tests find this at 100% of nodes in the toy suites). Strict positivity (1.7) is what makes the new node evaluation valid even at zero bases and removes any \(0^0\) ambiguity.

### 1.5 Truncation relation, one series inversion, and late division

Let \(S_{\rm old}=D_{\rm w}H_{\rm can}\in R[t]/(t^{K+1})\) be the cleared-sum truncation of §7.1, equation (7.1), after expanding signed differences and cancelling off-support points. Define the group-level unit

\[
U_{\rm sh}(t)=\prod_i U_i(t)^{s_i}\in R[t]/(t^{K+1}),
\tag{1.11}
\]

which is a unit because each \(U_i(0)\in R^\times\). For every support point, using (1.7) and exponent additivity for units in \(R[t]/(t^{K+1})\),

\[
\prod_i U_i^{P_i+s_i}\cdot t^E
 =U_{\rm sh}\cdot\left(\prod_i U_i^{P_i}\cdot t^E\right)
 \pmod{t^{K+1}}.
\tag{1.12}
\]

After summing over the support with integer weights/signs and using linearity, the new truncated sum is

\[
S_{\rm new}\equiv U_{\rm sh}\,S_{\rm old}\pmod{t^{K+1}}.
\tag{1.13}
\]

The polynomial \(\widehat H_{\rm new}\) interpolated at \(N'\) nodes (node differences are units because nodes lift distinct residues mod \(p\)) satisfies \(\widehat H_{\rm new}\equiv S_{\rm new}\pmod{t^{K+1}}\): on support it is the ordinary polynomial (1.8), off support the node values cancel pairwise and contribute nothing to the polynomial recovered from support terms. Let \(c=(c_0,\dots,c_K)\) be its low coefficients. Then

\[
c\equiv U_{\rm sh}\,D_{\rm w}H_{\rm can}\pmod{t^{K+1}}.
\]

Because \(U_{\rm sh}(0)\in R^\times\), one series inversion per group gives

\[
U_{\rm sh}^{-1}\equiv \prod_i (U_i')^{s_i}\pmod{t^{K+1}},
\qquad
c':=U_{\rm sh}^{-1}c\equiv D_{\rm w}H_{\rm can}=p^eD'H_{\rm can}\pmod{t^{K+1}}.
\tag{1.14}
\]

Now perform §7.3's exact coefficient division: in the power basis of \(R\) over \(\mathbb Z/M_0\mathbb Z\), choose representatives in \([0,M_0)\) for each coordinate of \(c'_0,\dots,c'_K\). By (1.14) each is divisible by \(p^e\) (multiplication by \(D'\) is by an integer prime to \(p\)). Divide each coordinate integer by \(p^e\), reduce mod \(p\), and multiply by \((D'\bmod p)^{-1}\). Changing a representative by \(M_0=p^{e+1}\) changes the quotient by \(p\), so the result is well-defined and equals \(H_{\rm can}\bmod p\) in \(k[t]/(t^{K+1})\), without inverting \(p\) in any ring.

Useful equivalent forms, all verified in the tests:

1. **Inverse modulo \(p\) suffices.** If \(V\equiv U_{\rm sh}^{-1}\pmod p\) in \(R[t]/(t^{K+1})\), then \(U_{\rm sh}V=1+pW\), so
   \[
   Vc=U_{\rm sh}V\,D_{\rm w}H_{\rm can}=D_{\rm w}H_{\rm can}+p\,D_{\rm w}H_{\rm can}W
   \equiv D_{\rm w}H_{\rm can}\pmod{p^{e+1}}
   \]
   because \(pD_{\rm w}=p^{e+1}D'\equiv0\pmod{M_0}\). Thus one may invert \(U_{\rm sh}\) over \(k=F_p\) and lift the inverse, avoiding work over \(R\).
2. **Divide-then-undo is equivalent.** Because multiplication by \(U_{\rm sh}\) preserves the ideal \(p^eR[t]/(t^{K+1})\) and reduction mod \(p\) is a ring homomorphism, dividing \(c\) by \(p^e\) mod \(p\) first and then multiplying by \(U_{\rm sh}^{-1}\bmod p\) gives the same \(H_{\rm can}\bmod p\). The paper's stated order (invert once, then divide) is retained in the main formula.
3. **Constant factors.** Constant terms \(U_i(0)^{s_i}\) and the scalar \((D'\bmod p)^{-1}\) can be folded into the final scalar multiplication after the one series inversion; no separate per-factor inversions are needed.
4. **Late division remains essential.** Individual node values of \(\widehat H_{\rm new}\) need not be divisible by \(p^e\) (even if the low coefficients are): Example 7.1's \(3+t^{K+1}\in(\mathbb Z/9\mathbb Z)[t]\) has low coefficients \((3,0,\dots,0)\) but node value \(4\) at \(t=1\). The new method still interpolates first, retains degrees \(0,\dots,K\), and only then undoes the unit and divides.

### 1.6 Recomputing the §8 exponent budget \(W\)

In §8.1/§10.2, each local term (10.1) is a product of bases raised to nonnegative exponents, and the explicit \(\lambda^E\) is also expanded in the basis (7.2), \(E(z)=\sum_j e_jP_j(z)\), forming shifted pairs for \(\lambda^{e_j}\) and applying the same representation. Hence the total exponent bound \(W\) used for

\[
\deg Z\le D_Z=(m-1)W,\qquad
\|Z\|_1\le U_Z=(2C+1)^sM_0^h(mM_0)^W
\]

must count all pairs, including the \(\lambda^E\) pairs.

- **Old budget:** \(W_{\rm old}\le 3J_0r\), where \(r\) is the total number of shifted pairs including those from \(\lambda^E\) (paper: “For instance use \(3J_0\) times the total number of pairs in (7.3), including those from \(\lambda^E\).”).
- **New budget:** every factor uses a strictly positive exponent \(P_i+s_i\in[1,u_i+s_i]\). Therefore a valid new positive-maxima budget is
  \[
  W_{\rm new}=\sum_{\text{all pairs incl. }E}(u_i+s_i),
  \qquad
  W_{\rm new}\le (2J_0-1)r\le \frac{2J_0-1}{3J_0}W_{\rm old}\le \frac23 W_{\rm old}.
  \tag{1.15}
  \]
  One may use tighter maxima or term-wise actual bounds, but must use positive maxima and include the E-pairs. Strict positivity is retained everywhere the local evaluator assumes it (all shifted exponents strictly positive at zero/nonunit bases).
- **Consequences:** \(D_Z\), \(\log_2 U_Z\), the number/size of auxiliary primes and the CRT register bit length scale linearly in \(W\) (at fixed \(m,M_0,C,s\)). Thus \(W_{\rm new}\) reduces these hidden \(D_*\)-scale costs by a constant factor (up to \(\approx2/3\) uniformly, and much more when coordinate bounds are small; in toy B3-1 the old bound was \(234\) versus \(24\) because the \(E=z^2\) basis pairs have tiny bounds). Since \(W\le D_*\) and \(\log_2 D_*=o(X_n)\), this does not change the leading \(L\)-constant.

**Remaining algebra caveats.** The derivation assumes: one shared lift per group for all redundant representations and both sides of differences; fixed signs/differences; bounds \(l_i,u_i\) valid on the **entire** domain used at node level (including discarded high-order terms, off-support terms with negative \(E\), both indicator sides, and parity-substituted variables); \(U_i(0)\in R^\times\); distinct nonzero node lifts (unit differences); \(N'\) no larger than the number of nonzero residues minus one; \(E\ge0\) on support with a correct \(E_*\); \(D_{\rm w}=p^eD'\) with \(p\nmid D'\); and \(p\) prime. If a bound is computed only on support, an off-support point can have \(P_i+s_i\le0\) and break node evaluation; if different shifts are used on the two sides, off-support cancellation breaks (verified below).

---

## 2. Exact toy verification (`codex9_interpolation_check.py`, TOY)

All rings, series inversions, interpolation, and node evaluations are exact integer/polynomial arithmetic. Node interpolation uses Newton divided differences over \(R\), requiring unit node differences. Unless stated, every test compares all low coefficients \(0,\dots,K\) and also checks full interpolated polynomials in the edge suite.

### 2.1 Test (a): all 289 pairs over \(\mathbb Z/289\mathbb Z\)

Setup: \(R=\mathbb Z/289\mathbb Z\), \(K=2\), \(U(t)=1+ct+dt^2\) with \(c,d\in\{0,\dots,16\}\). For each pair:

- desired sum \(S(t)=\sum_{x=-3}^{3}(x+4)U(t)^x\bmod t^3\), computed with signed series powers (inverse series for \(x<0\));
- new interpoland \(F(t)=\sum_{x=-3}^{3}(x+4)U(t)^{x+4}\) (shift \(s=4=\max(0,1-(-3))\)), evaluated at nodes \(\lambda=1,\dots,16\);
- interpolate at 16 nodes, truncate to degrees \(0,1,2\), multiply by \(U^{-4}\) via series inversion, compare with \(S(t)\).

Results (saved output):

- 289/289 pairs passed; 867/867 coefficient equalities; failures 0.
- 152 pairs had at least one nonunit \(U(\lambda)\); 17 pairs had a zero \(U(\lambda)\); total over all pair/node evaluations: 272 nonunit and 17 zero evaluations. All passed without inverting any node value.
- Node-count comparison for this baseline: old representation with \(C=3,J_0=10\) gives \(N=1+2(3+2\cdot10)=47>16\) (cannot even be instantiated with distinct nonzero residues mod 17), while new gives \(N'=1+2(3+4)=15\) (16 nodes used, as in the advisory).
- Malformed control: multiplying node values by \(U'(\lambda)^4\) before interpolation instead of doing series inversion after interpolation fails on 272/289 pairs.

### 2.2 Test (b): two-level characteristic-three example, modulus 27

Ring: \(R=(\mathbb Z/27\mathbb Z)[X]/(\widetilde f)\) with \(m=5\), \(\widetilde f\) the monic lift of an irreducible degree-5 polynomial mod 3 (script finds \(f\bmod3=X^5+2X+1\)); residue field \(k=\mathbb F_{3^5}\) has 242 nonzero nodes. \(p=3,e=2,M_0=27\).

**Example 6.2 enumeration.** With \(A=2,h=2,B=5,H_2=\lfloor2(4B)^2/12\rfloor=66\), enumerate \((v,w)\in[-8,8]^4\) with \(R(v,w)=\|v\|^2+\|w\|^2\in\{0,2,66\}\), residue label \(z=(v+2w\bmod5)\in(\mathbb Z/5)^2\):

- Tuple counts: \(R=0:1\), \(R=2:24\), \(R=66:1152\).
- Zero label: \((a_0,a_2,a_{66})=(1,0,0)\); all 24 nonzero labels: \((0,1,48)\).
- Cleared weights \(3c_0,3c_2,3c_{66}=3,-45,1\): cleared sum \(3a_0-45a_2+a_{66}=3\) for all 25 labels. One level has denominator \(3\), two levels have \(D_{\rm w}=3\cdot3=9=3^2\), so \(p^e=9\) and \(M_0=3^{e+1}=27\).

**B3-1 — two-level labels, label-dependent quadratic exponent, late division.**

- Domain: all ordered two-level label pairs \(d_{10},d_{20},d_{11},d_{21}\in\{0,\dots,4\}\) (each level contributes cleared weight 3 after inner representation sum, product 9) and top variable \(z\in\{-1,0,1\}\): 1875 terms. Exponent \(P=d_{10}d_{11}+z\in[-1,17]\), explicit \(E=z^2\in\{0,1\}\).
- \(s=\max(0,1-(-1))=2\), \(C=5,J_0=26,E_*=1\). Node counts: old \(N=140\), new \(N'=40\) (ratio 0.2857).
- Old and new (after series-inverse undo) low coefficients exactly equal \(9S_{\rm dir}\bmod27\); each coordinate divisible by 9; division by 9 and reduction mod 3 matches direct sum in \(\mathbb F_3[t]/t^3\). Old low coefficients divided directly also match. Undo-then-divide and divide-then-undo-mod-3 agree.
- \(W\) budget including E-pairs: old \(3J_0\cdot3=234\), new positive-max sum \(19+3+2=24\) (from \(E=z^2=z+2\binom z2\), bounds \(z\in[-1,1]\Rightarrow s=2,\max=3\), \(\binom z2\in[0,1]\Rightarrow s=1,\max=2\)).
- Node statistics: nonunit node values old 1/140, new 1/40; \(U(\lambda)U'(\lambda)\ne1\) at 140/140 old nodes; min new exponent 1.
- Malformed controls: dividing new low coefficients by 9 before undoing \(U_{\rm sh}\) gives 2/3 wrong low coefficients; undoing at nodes using \(U'(\lambda)^s\) instead of post-interpolation series inversion gives 1/3 wrong.

**B3-2 — middle-slope signed difference, both slope signs, off-support negative \(E\).**

- \(g=1,K=2,B=5,\lambda_j=B^{2j}/(4K)\). Middle difference \(j=0\): \(H_{\lambda_0}-H_{\lambda_1}\), with \(2\nu\ge\lambda_j(2k+1)\iff 8K\nu\ge B^{2j}(2k+1)\). Domain \(l\in[-1,1],\nu\in[-2,2],k\in[-2,1]\): 60 points, 18 support points; coefficients \(+1\) on \(k\ge0\) support and \(-1\) on \(k<0\) support. Both signs occur (e.g. support includes \(k=-2,-1\) and \(k=0,1\)).
- Two shifted pairs: \(P_1=\nu k+l\in[-5,5]\), \(s_1=6\); \(P_2=k^2-l\in[-1,5]\), \(s_2=2\); \(C=3,J_0=10\). \(E=T_l+T_{\nu+1}+\nu k\), \(E_*=6\) on support.
- Node counts: old tight \(N=107\) (paper-uniform \(3KJ_0r_0\) bound \(127\)), new \(N'=43\) (ratio 0.4019).
- 8 off-support domain points per node have \(E<0\) (both indicators equal; examples \((l,\nu,k,E)=(0,-2,1,-1)\) and \((0,-1,1,-1)\)); they cancel pairwise at nodes. Side-A minus side-B residual over the support vanished exactly over 5 checked nodes (40 negative-\(E\) point checks).
- Old low and new-undone low coefficients equal \(9S_{\rm dir}\bmod27\); recovered mod 3 matches direct; \(W\) budget old 60, new 18.
- Negative control: using a different shift on one side (\(s_1+1\) instead of \(s_1\)) changes the node value (off-support cancellation fails).

**B3-3 — parity substitution and reflection in the first difference (\(\nu=0\)).**

- \(L=2l-1=v+5z_1\), \(v=1+2z_0-(5\bmod2)z_1=1+2z_0-z_1\), so \(L=1+2z_0+4z_1\) is always odd. Domain \(z_0\in\{-1,0\},z_1\in\{-1,0,1\}\), Laurent index \(w\in\{-1,0,1\}\), \(l=(L+1)/2\), \(k=w-5l\), \(E=T_l\), sign \((-1)^l\), exponent \(P=w+L^2\in[0,26]\) (so \(l_{\rm bound}=0\), \(s=1\) is a zero-lower-bound edge case), \(C=6,J_0=37,E_*=3\). 18 domain points.
- Reflection \((z_0,z_1)\mapsto(-1-z_0,-z_1)\) sends \(L\mapsto-L\), \(l\mapsto1-l\), preserves \(E=T_l\), \(P=w+L^2\) and \(w\), and flips \((-1)^l\).
- Full symmetric sum vanishes identically at all nodes and as a polynomial for both old and new representations.
- Unpaired remainder per §6/§7: \(l=-j\le0\), \(0\le k<5(2j+1)\); 8 of 18 points remain. Node counts old \(N=204\), new \(N'=58\) (ratio 0.2843); old/new undone low coefficients equal \(9S_{\rm dir}\), divisible by 9, and recovered mod 3 matches direct. \(W\) budget old 111, new 27.

**Malformed early-division negative control (Example 7.1).** In \(R=\mathbb Z/9\mathbb Z\), \(K=2\), \(P(t)=3+t^3\) has low coefficients \((3,0,0)\) divisible by 3, but node value at \(t=1\) is \(4\not\equiv0\pmod3\). Trying to divide the node value by 3 is nonintegral/undefinable; correct recovery uses the low coefficients. This confirms why the division must stay after interpolation/truncation (and after the unit undo in the improved method).

### 2.3 Test (c): coordinate-bound edge cases over \((\mathbb Z/289\mathbb Z)[X]/(\widetilde f)\), \(m=2\)

Ring \(R=(\mathbb Z/289\mathbb Z)[X]/(X^2+X+1\bmod17\text{ lifted})\) (script finds an irreducible quadratic mod 17; 288 nonzero nodes), \(p=17,e=1,K=2\). In all cases exact full interpolated polynomials equal the explicitly constructed \(H_{\rm old}(t)\) and \(H_{\rm new}(t)\) (not just low coefficients), the degree bounds \(d_{\rm old}<N,d_{\rm new}<N'\) hold, \(\min(P_i+s_i)\ge1\), and low coefficients after undo/division match direct sums.

| Case | bounds \(P_i\) | \(s_i\) | \(C,J_0\) | \(E_*\) | old tight \(N\) (paper \(3KJ_0r_0\)) | new \(N'\) | actual degrees old/new | nonunit nodes old/new | nodes \(UU'\ne1\) | result |
|---|---|---|---:|---:|---:|---:|---|---:|---:|---|
| 1: \(l=-2,u=3\), \(P=z\), \(E=z^2\) | \([-2,3]\) | \([3]\) | \(2,5\) | 9 | 36 (40) | 22 | 30/21 | 2/1 | 36/36 | low direct old=new, rec mod17 ✓ |
| 2: \(l=0,u=4\), \(P=z\), \(P=0\) occurs | \([0,4]\) | \([1]\) | \(2,5\) | 0 | 29 (31) | 11 | 28/10 | 0/0 | 29/29 | ✓ |
| 3: \(l=1,u=4\), \(P=z+1\) | \([1,4]\) | \([0]\) | \(2,5\) | 0 | 29 (31) | 9 | 20/5 | 2/0 | 29/29 | ✓ |
| 4: \(l=-5,u=-1\), all negative powers | \([-5,-1]\) | \([6]\) | \(3,10\) | 0 | 39 (61) | 11 | 28/10 | 2/0 | 39/39 | ✓ |
| 5: two factors \(P_1=z_1,P_2=z_2^2\), cross bounds | \([-1,1],[0,1]\) | \([2,1]\) | \(1,2\) | 1 | 22 (26) | 12 | 19/9 | 2/0 | 22/22 | ✓ |
| 6: weights \(17=D_{\rm w}=p^e\), divide by 17 | \([-1,2]\) | \([2]\) | \(2,5\) | 0 | 25 (31) | 9 | 24/8 | 0/0 | 25/25 | undo, divide by 17, rec mod17 ✓ |

Total edge-suite coefficient equality checks (old low, new undone low, recovered mod \(p\)): 54, all pass. Extra malformed controls:

- Case 6 style: dividing new low coefficients by 17 before undoing \(U_{\rm sh}\) gives 2/3 wrong coefficients (constant term agrees because \(U(0)=1\)).
- Edge case 1: multiplying node values by \(U'(\lambda)^{s}\) before interpolation instead of series inversion after interpolation gives 3/3 wrong low coefficients.

### 2.4 E_* dominance and node-count arithmetic on the secp256k1 floor (TOY arithmetic from paper bounds)

Using the conditional secp256k1-floor parameters of `REVIEW_SECP256K1_COST_AUDIT.md`: \(n=259,a=17,d=19,g=1,A_{\rm rad}=256,B=65537,Y=65537\),

\[
K_0=33\,188\,941\,423\,396\,572\,393\,600\approx2^{74.813121},
\]
\[
C_0=\left\lfloor\frac{K_0}{2B^2}\right\rfloor=3\,863\,583\,388\,792\approx2^{41.813077},\qquad
J_0=C_0^2+1\approx2^{83.626153}.
\]

- Old pair addend \(3K_0r_0J_0\approx2^{160.024237}\) (exact integer printed in output; equals \(N_{\min}-1\) from the review).
- New uniform pair addend \((2J_0-1)K_0r_0\approx2^{159.439274}\) (ratio exactly \(0.666667\) to old to six digits; bits saved \(0.584963\)).
- Conservative \(E_*\) upper bound from the §6.2 level counts (\(|l|\le1+\sqrt{2K}\), middle \(j=0\): \(|\nu|\le B/2\), \(|k|\le1+2K\); last: \(|\nu|\le\sqrt{2K}\), \(|k|\le1+2K/Y\)): \(E_*\lesssim2.61\times10^{29}\approx2^{97.719659}\). This is far **below** the pair addend: \(E_*/\text{old pair}=1.76\times10^{-19}\approx2^{-62.30}\); \(E_*/\text{new pair}=2.63\times10^{-19}\approx2^{-61.72}\). Hence on this real group \(E_*\) does **not** dominate; the shifted-pair addend still dominates by ~62 bits even with the loose bound. Scaling: pair \(\sim K^3/B^4\), \(E_*\sim BK\), so \(E_*/\text{pair}\sim B^5/K^2\); pair dominates once \(K\gg B^{2.5}\). (In the small char-3 toys \(E_*\) is a non-negligible fraction, 6/43 in B3-2 and 3/58 in B3-3, illustrating why both terms are retained.)
- Consequence for the review's numeric floor: old \(N_{\min}>2^{160}\) and \(D_N=N_{\min}/Y^2\) has \(\log_2=128.024193>128\) (by 0.024 bits). Under the improved uniform node bound, \(\log_2(N'_{\min})=159.439274\) and \(\log_2(N'_{\min}/Y^2)=127.439230<128\). Thus those particular old-schedule thresholds are **not preserved** by this improvement; the asymptotic \(L\)-constant is unchanged, but any fixed-schedule floor must be recomputed.
- \(W\) budget for \(r=1\): old \(3J_0\approx2^{85.211116}\), new \(2J_0-1\approx2^{84.626153}\) (ratio \(2/3\)).
- **Five-digit node-count sanity check:** \(K=1,U=1+t,l=-8,u=9990,s=9,E_*=0\) gives \(N'=1+1\cdot(9990+9)=10000\) (five digits), actual degree \(9999<N'\); old \(C=100,J_0=10001\) gives \(N=1+(9990+2\cdot10001)=29993\) (five digits), ratio \(0.3334\). This checks the formula/tight degree bound only, not a 10,000-node interpolation.

---

## 3. Full accounting

### 3.1 Node count and polynomial operations

- Safe node count improves from \(N=1+E_*+3Kr_0J_0\) to \(N'=1+E_*+\sum_i K_i(u_i+s_i)\); uniform \(|P_i|\le C^2=J_0-1\) gives pair addend at most \((2J_0-1)Kr_0\), a \(\approx2/3\) factor. With real per-coordinate bounds the reduction can be much larger (toy ratios 0.28–0.40; edge cases 0.22–0.42). Toy B3-1 including E-pairs: \(N=140\to40\).
- Lagrange interpolation naive \(O(N^3)\) ring operations: constant-factor reduction (in toy B3-1 \((40/140)^3\approx0.023\)); node evaluation by Horner \(O(NK)\) drops by similar node-count factor; node calls \(N\) drop, hence the local node-evaluation row \(Y^2\cdot Y^4n^{d/2}\) is multiplied by \(N'/N\) if the maximum group is affected. The long-array bound \(D_*(K^4+NK+N^3+K+N)\le D_*Y^8\) is unchanged in form.
- Per-node base data: original §10.2 supplies \(U_i(\lambda),U_i'(\lambda)\) for every shifted pair; new supplies only \(U_i(\lambda)\) per pair (one fewer series evaluation/power per pair at every node). Positive powers at nodes are unchanged in kind; no node inverse is added.

### 3.2 Ring work for the once-per-group unit undo

Let \(M_R(K)\) denote the cost of multiplying two truncated length-\(K\) series over \(R\) (fast polynomial multiplication; naive over \(R\) gives \(O(K^2)\) coefficient operations as in the current paper). To form \(U_{\rm sh}=\prod_iU_i^{s_i}\bmod t^{K+1}\):

- \(U_i^{s_i}\) by repeated squaring costs at most \(O(\log(2+s_i))\) truncated multiplications per pair (skip pairs with \(s_i=0\));
- multiplying the pair powers together costs at most \(r_0-1\) truncated multiplications;
- one series inverse of \(U_{\rm sh}\) (Newton iteration) costs \(O(M_R(K))\) ring work with fast series arithmetic (or \(O(K^2)\) coefficient ops naively);
- one truncated multiplication of the \(K+1\) low coefficients by the inverse costs \(O(M_R(K))\).

Thus the extra work is at most

\[
O\!\left(\Big(r_0+\sum_i\log(2+s_i)\Big)M_R(K)\right)
\quad\text{(or, suppressing the polynomial/dependent factor }r_0\le D_*,\ 
O\!\left((1+\sum_i\log(2+s_i))M_R(K)\right)\text{)},
\tag{3.1}
\]

plus one unit inversion and one coefficient-array pass. If only an inverse mod \(p\) is needed (justified in §1.5), the inversion can be done over \(k\) and lifted. This is **at most** the cost of the eliminated original inverse construction in the same regime: the original forms \(U_i'=[V_i^{-a_i}]_K\) for every shifted pair (negative power/series inversion per pair) and retains/evaluates both \(U_i,U_i'\) arrays; the new method forms only one group-level unit \(U_{\rm sh}\) and inverts it once. When all \(s_i=0\), \(U_{\rm sh}=1\) and no inversion or undo multiplication is needed at all.

### 3.3 Storage and tape movement

- Original retained arrays: two degree-\(K\) series per pair (\(U_i,U_i'\)), and per-node short data includes both values for every pair (§10.2). New retained arrays: \(U_i\) only, plus one group-level series \(U_{\rm sh}\) and its inverse (two series total, often reusable/transient), and per-node short data has one value per pair. Net long storage changes from \(2r_0\) series to \(r_0+O(1)\) series (saves \(r_0-2\) series); short data per node drops \(r_0\) ring elements.
- Tape movement: no extra long-array pass during node calls—\(U_{\rm sh}\) and its inverse are group-level and are only used once after interpolation on the \(K+1\) low coefficients (one pass over \(K+1\) coefficient records and a small buffer). The final undo adds \(O(K)\) coefficient accesses/multiplications per group; node calls avoid evaluating \(U_i'\) arrays at \(N'\) nodes (saves \(O(N'K)\) evaluations) and require fewer node calls altogether. All these are absorbed in the paper's \(D_*Y^2\)/\(D_*Y^8\) bounds; for the single-head schedule, step (iii) of §10.1 is the natural place for the one undo before the division.

### 3.4 §8 budget and hidden factors

Recomputing \(W\) as in §1.6 reduces \(W\) from at most \(3J_0r\) to \(\sum(u_i+s_i)\le(2J_0-1)r\le\frac23(3J_0r)\) uniformly (and much further with coordinate bounds; toy B3-1 \(234\to24\)). This reduces \(D_Z=(m-1)W\), \(\log_2U_Z=\log_2(1+\cdots)+W\log_2(mM_0)\), auxiliary-prime threshold, number/size of primes, and CRT register length by a constant factor, plus local base exponents (halved per pair under uniform bounds, and strict positivity retained). All remain bounded by fixed powers of \(D_*=2^{O(\sqrt n)}\); their logs are \(o(X_n)\).

### 3.5 Leading \(L\)-constant: no improvement

The paper's leading constant comes from the \(Y\)-powers in the two displayed rows of the introduction:

\[
\max\left\{\frac{10}{\sqrt{12}},\ \frac6{\sqrt{12}}+\frac{\sqrt{12}}2\right\}=\sqrt{12}.
\tag{3.2}
\]

The node count \(N\), series degree \(K\), budget \(W\), ring work, storage and tape movement enter only through \(D_*\) factors and inside the suppressed `D_*(K^4+NK+N^3+K+N)` bound, not through the \(Y^{10}\) or \(Y^6n^{d/2}\) exponents. Bounding \(N'\le N\) changes \(\log_2 N\) by \(O(1)\) bits (0.585 bits on the secp256k1-floor dominant addend) and changes \(W\)/ring-work/storage by constant factors, hence is absorbed by \(D_*\). Therefore:

- **No leading \(L\)-constant improvement follows**; \(\sqrt{12}\) is unchanged.
- No asymptotic crossover or practical 256-bit improvement follows (the review's conditional \(2^{160}\)/\(2^{128}\) floor was already far from a practical algorithm; the improved node bound even moves the old floor below \(2^{160}\) and below \(2^{128}Y^2\), as noted in §2.4, so old fixed-schedule numerics must be recomputed).
- Compared with eliminated inverse construction, node scans, CRT and interpolation, the improvement is a constant-factor savings in several hidden \(D_*\)-level quantities; the additive \(E_*\) term is unchanged and is not dominant on the real secp256k1-floor group (but can be non-negligible in small toys, so it should still be retained in the node formula and budget).

---

## 4. What is proof, what is only toy, and remaining gaps

**PROOF (local algebra, conditional on the paper's setup):**
- Shift identity \(U_i^{P_i+s_i}\equiv U_i^{P_i}U_i^{s_i}\pmod{t^{K+1}}\) for \(U_i(0)\in R^\times\), \(s_i=\max(0,1-l_i)\), positivity \(P_i+s_i\ge1\) on the full domain.
- Node count \(N'=1+E_*+\sum_i\deg_t(U_i)(u_i+s_i)\) and comparison with the original \(3J_0\) bound.
- Group truncation identity \(S_{\rm new}\equiv U_{\rm sh}D_{\rm w}H_{\rm can}\pmod{t^{K+1}}\); once-per-group series inversion; exact late division by \(p^e\) and reduction mod \(p\); equivalence of inverse-mod-\(p\) and divide-then-undo variants.
- Preservation of off-support cancellation under the common shift, and validity of node evaluation with zero/zero-divisor \(U_i(\lambda)\) because only positive powers are used.
- §8 budget recomputation \(W_{\rm new}=\sum_{\rm pairs\ incl.\ E}(u_i+s_i)\le(2J_0-1)r\le\frac23W_{\rm old}\) (for the uniform paper bound), strict positivity retained.
- No leading \(L\)-constant improvement (accounting of \(Y\)-exponents and \(D_*\)).

**TOY (executed, exact):**
- 289/289 pairs over \(\mathbb Z/289\mathbb Z\) (867 coefficient equalities) with 152 nonunit-node pairs / 17 zero-node pairs.
- Two-level characteristic-three example over the unramified extension \(\mathrm{GR}(27,5)\): Example 6.2 counts and weights verified; B3-1 late division and old/new node counts \(140\to40\); B3-2 both slope signs, 8 negative-\(E\) off-support points per node cancelling, old/new \(107/127\to43\); B3-3 parity substitution/reflection full cancellation and unpaired remainder, \(204\to58\); all low coefficients exact, divisible, and recovered mod 3.
- Six coordinate-bound edge cases over \((\mathbb Z/289\mathbb Z)[X]/(\widetilde f)\) including \(l<0,l=0,l>0,s=0,s>0,multi\)-factor, weights \(17\), exact full polynomial interpolation, old/new node counts and all 54 coefficient checks.
- Negative controls all fail as expected: Example 7.1 node-value early division invalid; divide-before-undo wrong (2/3 in char-3 B3-1 and case-6 style, 2/3 in edge case); undo-at-node using \(U'(\lambda)^s\) wrong (1/3 in B3-1, 3/3 in edge case 1, 272/289 baseline pairs); asymmetric shifts break off-support cancellation.
- Accounting arithmetic for the secp256k1 floor, \(E_*\) dominance, \(W\), and five-digit node-count \(10000\) vs \(29993\).

**Gaps / caveats:**
- The checker does not implement the full paper: no elliptic nets, no theta-series construction from a curve, no §8 integer CRT/Gaussian evaluation, no §9 interval sums. The characteristic-3 toy uses the actual Example 6.2 cleared weights and digit-residue labels, with inner shell representations collapsed exactly to their per-label sums (verified by enumeration); its unit exponents are synthetic quadratic functions of angles/digits, not the paper's full angle functions. In B3-2/B3-3 the two-level label sum contributes a constant factor 9 mod 27 (625 label pairs \(\equiv1\bmod3\)); B3-1 uses the full label-dependent distribution. Explicit \(t^E\) is evaluated directly at unit nodes rather than expanded into basis shifted pairs; the §8 \(W\) accounting for E-pairs is checked separately in B3-1 and algebraically in (1.15).
- The real-group \(E_*\) number is a conservative upper bound derived from the paper's §6.2 level bounds, not a computation for a specific unpublished group/slope choice. Coordinate bounds \((l_i,u_i)\) must be rigorously derived group-by-group in the actual proof; if a bound is wrong or omitted for discarded/off-support/parity terms, the proof fails (toy tests would not catch such an input error).
- The comparison for sparse/nonuniform bounds can be much better than \(2/3\), but obtaining these bounds adds bookkeeping and must account for cross terms, shared balls, integer binomial endpoints, and the parity variable; no claim is made that the bound computation itself is cheap beyond polynomial time.
- No Lean/formal verification was performed; this is a local algebraic proof sketch plus exact toy checker. The rest of Zhang's Theorem 1.2 proof remains unverified here.
- The “five-digit node count” check only verifies the formula/degree bound at \(N'=10000\), not a 10,000-node interpolation run.
