# C11_NONUNIT_PARTIAL_OPTION.md

**Assignment:** C11-17 (CODEX_NEXT_IDEAS_11.md, lines ~1270–1324) — evaluate shifted powers using nonunit-safe partial interpolation; test whether \(p\)-adic valuations of shifted bases at interpolation nodes prove nodes or structured subsets vanish/nilpotent before expensive evaluation, and quantify saved node evaluations.

**Date:** 16 December 2026. **Deliverables (only these three files created; no existing file modified):**
- `C11_NONUNIT_PARTIAL_OPTION.md` (this note)
- `c11_nonunit_partial_toy.py` (deterministic exact Python-standard-library script)
- `c11_nonunit_partial_output.txt` (saved run: **156,000 assertions passed, 0 failed, 0.810 s**, Python 3.x)

**Evidence labels:** **PROOF** = local algebra over the paper's lifted ring. **TOY** = exact finite enumeration in this workspace (small rings, small domains); useful confirmation/falsification only, not a proof of the whole paper's Sections 7–10 pipeline. **No \(O(n^{1/3})\), practical-ECDLP, or leading-\(L\)-constant claim is made.**

**Bottom line.** The criterion is exact and sound: in \(R=(\mathbb Z/p^{e+1}\mathbb Z)[X]/(\widetilde f)\), a nonzero nonunit value \(U(\lambda)\) with \(v_p(U(\lambda))=v\ge1\) satisfies \(U(\lambda)^k=0\) iff \(kv\ge e+1\) (non-strict, boundary included), and products of several such bases add valuations, so entire nodes or structured subsets can be proven zero before the expensive Section-8 local evaluation. However, **base-induced whole-node zero proofs can certify at most \(\sum_i\deg_t U_i\le rK\) residue classes (hence node slots) per group**, because \(U_i(t)\bmod p\), evaluated at \(\lambda\), is a nonzero polynomial of degree \(\le K_i\) (its constant term is a unit). Across the requested fixtures this saves exactly **1/18** nodes for C11-04 on GR(27,3) (also **1/26** over all nonzero residues), **1/40** for C9-1 B3-1 on GR(27,5) using full-term (weight-inclusive) valuation (**0/40** base-only), and **1/43** for C9-1 B3-2 on GR(27,5). Over a large prime field with \(e=0\), all nonzero elements are units, no nonzero nonunit exists, and if all node bases are units the stopping rule gives **0 saved nodes**. The practical gain is a tiny hidden constant-factor/finite-size saving in lifted small-characteristic or exceptional-denominator instances only.

---

## 1. Formal derivation (PROOF)

### 1.1 Lifted ring, \(p\)-adic valuation and exact nilpotence threshold

Zhang's setup (`lifting.tex` §7.1): let
\[
R=(\mathbb Z/M_0\mathbb Z)[t_0]/(\widetilde f),\qquad
M_0=p^{e+1},\qquad D_{\rm w}=p^eD',\quad p\nmid D',
\]
where \(f\) is irreducible mod \(p\) and \(\widetilde f\) is its monic lift with lower coefficients in \([0,p)\). Write \(a:=e+1\) for the modulus exponent, so \(M_0=p^a\). Then \(R\simeq\mathrm{GR}(p^a,m)\) is a finite local principal ideal ring with maximal ideal \(pR\), residue field \(k=\mathbb F_{p^m}\), and filtration
\[
R\supsetneq pR\supsetneq p^2R\supsetneq\cdots\supsetneq p^eR\supsetneq p^{e+1}R=\{0\}.
\]
For \(x\in R\) define
\[
v_p(x)=\begin{cases}
\max\{v\in\{0,\ldots,e\}:x\in p^vR\},&x\ne0,\\[2mm]
a=e+1,&x=0.
\end{cases}
\]
Every nonzero \(x\in R\) has \(x=p^v u\) with \(u\in R^\times\) and \(v\in\{0,\ldots,e\}\) (GR property: \(x\notin pR\) is a unit; if \(x\in p^vR\setminus p^{v+1}R\), write \(x=p^vu\) with \(u\notin pR\), hence \(u\) is a unit). Thus \(x\) is a unit iff \(v_p(x)=0\), and a nonzero nonunit iff \(1\le v_p(x)\le e\).

**Exact nilpotence criterion.** For \(x\in R\) and integer \(k\ge1\),
\[
\boxed{\ x^k=0\ \Longleftrightarrow\ k\,v_p(x)\ge e+1\ } \tag{1.1}
\]
(with \(v_p(0)=e+1\), so \(0^k=0\) for all \(k\ge1\); for \(v_p(x)=0\) no positive power vanishes). Indeed, if \(x\ne0\) and \(x=p^vu\) (\(u\) unit), then \(x^k=p^{kv}u^k\), which is zero in \(R\) iff \(kv\ge e+1\), and is nonzero with valuation \(kv\) iff \(kv\le e\). For \(v\ge1\), the nilpotence index is
\[
\nu(x)=\left\lceil\frac{e+1}{v}\right\rceil .
\]

**Strict vs non-strict; off-by-one controls.**
- The threshold is **non-strict**: \(kv=e+1\) already gives \(x^k=0\); it is not necessary to require \(kv>e+1\). A strict test \(kv>e+1\) is sufficient but misses boundary falsifiable zeros (12 boundary samples missed in the toy sweep; e.g. \(Z/9\), \(3^2=0\) with \(kv=2\)).
- Using the modulus \(p^e\) threshold \(kv\ge e\) is **wrong**: at \(kv=e\) one gets \(x^k=p^e u\ne0\) in \(R\bmod p^{e+1}\). This produced 15 false-positive node predictions on boundary samples (e.g. \(Z/9\), \(x=3\), \(v=1\), \(k=1\): \(kv=1=e\), \(3\ne0\), whereas wrong threshold predicts zero; correct \(k=2\) gives \(0\)).
- Equality \(kv=e\) gives a nonzero element of valuation exactly \(e\) (in \(Z/9\): \(3\); in \(Z/27\): \(9\); in \(Z/16\): \(8\)).
- If an exponent can be \(0\), \(x^0=1\ne0\) even when \(x\) is a nonunit/zero divisor. Strict positivity \(k\ge1\) is therefore essential; this is exactly what C9-1's \(s_i=\max(0,1-l_i)\) enforces (Section 1.4).

### 1.2 Lifting, denominator clearing, and what “node vanishes” means

The cleared local interpoland is evaluated over \(R\bmod p^{e+1}\), not mod \(p^e\): in `lifting.tex` §7.1–7.3 the node values of
\[
S_{\rm new}\equiv U_{\rm sh}\,D_{\rm w}H_{\rm can}\pmod{t^{K+1}}
\]
are computed in \(R\), interpolated at \(N'\) nodes over \(R\) (node differences are units), and only afterwards are the low coefficients divided coordinatewise by \(p^e\) and reduced mod \(p\). Therefore:
1. The nilpotence modulus is \(p^{e+1}\) (threshold \(e+1\)), not \(p^e\). One extra base-\(p\) digit is precisely what makes the boundary \(kv=e+1\) vanish before late division.
2. All node arithmetic uses positive powers of the supplied shared lifts of bases; no division by \(p\) or by nonunit node values occurs. If a predicted-zero node value is set to \(0\in R\), that is an **exact** value of the lifted interpoland at that node. Lagrange/Newton interpolation over \(R\) is unchanged and exact, and the later coefficient division by \(p^e\) remains well-defined (the low coefficients are still divisible by \(p^e\) by the paper's identity).
3. **A zero node value of the lifted interpoland is not the same as \(H_{\rm can}(\lambda)\equiv0\bmod p\).** The factor \(D_{\rm w}=p^eD'\) (and cleared table weights with extra \(p\)-factors) can make \(D_{\rm w}H_{\rm can}\) vanish at a node while \(H_{\rm can}\bmod p\) does not; conversely Example 7.1 shows low coefficients divisible by \(p\) can have a nonzero node value. We only claim the node value of the lifted interpoland \(S_{\rm new}\) is zero and can be inserted as \(0\); we never divide at the node.
4. Because cleared weights are multiplied by \(D_{\rm w}\), individual cleared table weights may carry extra \(p\)-powers (e.g. weight \(9\) in B3-1/B3-2 and weight \(225=9\cdot25\) in C11-04, both \(v_p=2\)). Their valuations are part of the term valuation in (1.2) below. Ignoring them gives a sound but strictly weaker **base-only** test; including exact weight valuations gives the **full-term** test.

### 1.3 Term, subset, and whole-node vanishing

Fix a group, a node \(\lambda\) (a lift of a distinct nonzero residue of \(k\), so \(\lambda\in R^\times\) and all powers \(\lambda^E\), including negative \(E\) at nodes, are units), and \(r\) shifted unit bases \(U_i(t)=[V_i^{a_i}]_K\), evaluated at \(\lambda\). Let \(v_i:=v_p(U_i(\lambda))\in\{0,\ldots,e+1\}\) (the value \(e+1\) means \(U_i(\lambda)=0\)). For a domain point \(z\), let \(k_i(z)\ge1\) be the shifted exponent (C9-1: \(k_i=P_i+s_i\); basis-split: exponents \(B_j+s_j\) on the corresponding absorbed bases), \(E(z)\) the explicit monomial exponent, and \(a(z)\in\mathbb Z/p^{e+1}\mathbb Z\) the cleared scalar weight (including signs; signs are units). The explicit base \(\lambda\) and its inverse are units, so they contribute valuation \(0\). Then
\[
v_p(\text{term}(z,\lambda))
 =\min\!\left(e+1,\ v_p(a(z))+\sum_{i=1}^{r} v_i\,k_i(z)\right), \tag{1.2}
\]
and, because the ring is GR and valuations of nonzero products add,
\[
\text{term}(z,\lambda)=0\ \Longleftrightarrow\
v_p(a(z))+\sum_{i=1}^{r} v_i\,k_i(z)\ge e+1, \tag{1.3}
\]
with the convention that \(U_i(\lambda)=0\) and \(k_i(z)\ge1\) (or \(a(z)=0\)) immediately make the term zero.

Consequences:
- **Combining bases/factors.** Individual factor \(i\) kills a term iff \(v_i\,k_i(z)\ge e+1\), but the term may vanish even if every individual product is nonzero: e.g. \(e=1\), \(v_1=v_2=1\), \(k_1=k_2=1\): each \(v_i k_i=1<2\) is nonzero, while the product has valuation \(2\ge2\) and is zero (T4a over \(R=\mathrm{GR}(9,2)\)); similarly three factors in \(\mathrm{GR}(8,2)\) (T4b). Scalar weights combine the same way (B3-1/C11-04 full-term tests). If there are basis-split pairs, sum over all pairs; \(\lambda\)-pairs never help (their values are units).
- **Structured subset vanishing.** For any subset \(T\) of the domain/support,
  \[
  L_T(\lambda):=\min_{z\in T}\left(v_p(a(z))+\sum_i v_i k_i(z)\right)\ge e+1
  \quad\Longrightarrow\quad
  \sum_{z\in T}\text{term}(z,\lambda)=0 \ \text{in } R. \tag{1.4}
  \]
  This can drop support terms even when the whole node is nonzero (T2: at \(z=2\), \(k=3\), \(v=1\), threshold \(a=3\), one of three terms vanishes while the node value is \(12\ne0\)). Note, however, that dropping a subset from the Section-8 sum may require extra indicator/partition constraints (Section 4).
- **Whole node.** If \(L_S(\lambda)\ge e+1\) for the support \(S\), then the support contribution is zero. Off-support terms cancel in pairs at the node provided both sides use the same shared lifts, same bases, same exponent polynomials, and the **same C9-1 shift**; then the entire node value is zero. One may equivalently prove every expanded term zero. Conversely a node can be zero by cancellation even when no term vanishes (unit-node cancellation T6b; the second zero node of B3-1; C11-04 has no such extra zero among its 18 nodes). Valuation tests are sufficient, not necessary.
- **Off-support caution.** Using support-only bounds to choose a different shift on one side, or dropping a term on one side only, breaks pairwise cancellation and changes the node value (negative control N3; see Section 1.5 and Section 3).
- **Nonunit inversion forbidden.** The criterion uses only positive powers \(k_i(z)\ge1\). At a nonunit node \(U_i(\lambda)\) has no inverse; \(U_i(\lambda)U_i'(\lambda)\ne1\) in general (paper §7.3 and `lifting.tex`; verified in Z/27 and in the C11-04 GR(27,3) fixture). Series inversion of \(U_{\rm sh}\) is valid only at the series level because \(U_{\rm sh}(0)\) is a unit, and is done after interpolation, not at node values.

### 1.4 Comparison with C9-1 individual lower bounds and exact domain extrema

C9-1 writes bounds valid on the **full evaluated domain** \(D\):
\[
l_i\le P_i(z)\le u_i,\qquad
s_i=\max(0,1-l_i),\qquad
k_i(z)=P_i(z)+s_i\in[m_i,\,u_i+s_i],\quad
m_i:=l_i+s_i=\max(l_i,1)\ge1. \tag{1.5}
\]
(Basis-split pairs use the same formula with \(B_j(z)\) in place of \(P_i(z)\).) There are two levels of base-only lower bounds on the valuation exponent of a term at node \(\lambda\):
\[
\boxed{\mathrm{LB}_{\rm ind}(\lambda)=\sum_{i=1}^r v_i\,m_i}
\qquad\text{(C9-1 individual lower exponent bounds)}, \tag{1.6}
\]
\[
\boxed{\mathrm{LB}_{\rm exact}^{D}(\lambda)=\min_{z\in D}\sum_{i=1}^r v_i\,k_i(z)},
\qquad
\mathrm{LB}_{\rm exact}^{S}(\lambda)=\min_{z\in S}\sum_{i=1}^r v_i\,k_i(z) \tag{1.7}
\]
(full domain and support respectively). With scalar weights included, let \(w_{\min}=\min_{z\in D}v_p(a(z))\) and replace
\[
\mathrm{LB}_{\rm ind}^{w}=w_{\min}+\sum_i v_i m_i,\qquad
\mathrm{LB}_{\rm exact}^{w,T}=\min_{z\in T}\Big(v_p(a(z))+\sum_i v_i k_i(z)\Big). \tag{1.8}
\]
The ordering is always
\[
\mathrm{LB}_{\rm ind}\le \mathrm{LB}_{\rm exact}^{D}\le \mathrm{LB}_{\rm exact}^{S},\qquad
\mathrm{LB}_{\rm ind}^{w}\le \mathrm{LB}_{\rm exact}^{w,D}\le \mathrm{LB}_{\rm exact}^{w,S}. \tag{1.9}
\]
A lower bound \(\ge e+1\) proves vanishing (non-strict). A lower bound equal to \(e\) proves nothing: the actual node/term may be nonzero \(p^e u\) or may still vanish by cancellation/actual higher valuation. Key comparisons:
- **When \(\mathrm{LB}_{\rm ind}\) is tight:** one base, or all exponents achieve their minima at the same point, or \(m_i=u_i+s_i\) constant. T3 (\(v=1\), \(k\in\{4,5\}\), \(m=4\), \(\mathrm{LB}_{\rm ind}=4\ge a=4\)) and T4a/T4b (constant exponents, bound equals sum \(v_i m_i\)) are of this type.
- **Correlated minima (exact extrema strictly stronger):** T5 has two bases, valuations \(v_1=v_2=1\), domain points with \((k_1,k_2)=(1,3)\) and \((3,1)\), so \(m_1=m_2=1\), \(\mathrm{LB}_{\rm ind}=2<4\) misses, while at every point \(v_1k_1+v_2k_2=4\ge a=4\), so \(\mathrm{LB}_{\rm exact}=4\) proves the node zero.
- **Support vs full domain (off-support points lower the bound):** In C11-04 the full-domain C9-1 bound is \(m=P_{\min}+s_P=-6+7=1\); base-only full-domain \(\mathrm{LB}_{\rm ind}=1<3\) misses at \(\lambda=-1\), whereas the exact support minimum is \(k_{\min}=5\), giving \(v_1k_{\min}=5\ge3\). The full-domain exact base minimum is \(1\) (attained at off-support points with \(P=-6\), which cancel between sides), so one must either use the support-restricted exact min while retaining shared-shift off-support cancellation, or include the weights. In B3-2 the full-domain C9-1 shifts are \(s_1=6,s_2=2\) (\(m_1=m_2=1\)), while the support minima are \(k_1=5\) (base 1) and \(k_2=1\); base-only full-domain misses at \(\lambda=(2,0,0,0,0)\), base-only exact support succeeds (\(5\ge3\)), and weight-inclusive C9-1 full-domain succeeds (\(2+1=3\)).
- **C9-1 shifts must be computed on the full domain.** For B3-2 the support-only raw \(P_1\) lower bound is \(-1\), which would give \(s_1=2\), not the C9-1 full-domain \(s_1=6\). Using support-only shifts leaves off-support terms with negative exponents (or breaks positivity/inversion safety); the fixture evaluation correctly uses full-domain shifts \(s_1=6,s_2=2\) and support-only extrema only as a proof over the support after off-support cancellation. C9-1's individual bound \(m_i=\max(l_i,1)\) is often much weaker than the support extremum when off-support points attain \(l_i\).
- **Weights matter.** In B3-1 weights are \(9\) (\(v_3=2\)) and the single base at the nonunit node has \(v=1\), \(m=1\); base-only lower bounds are \(1<3\) and miss, while weight-inclusive bounds are \(2+1=3\ge3\) and prove the node zero. In C11-04 weight \(225=9\cdot25\) gives \(v_3=2\), so even the full-domain C9-1 bound \(2+1=3\) proves the node zero; base-only needs the exact support min \(5\).
- **Exact extrema cost.** In high dimension \(D\) is exponentially large; exact \(\mathrm{LB}_{\rm exact}\) cannot be obtained by enumeration. C9-1 bounds (1.6) are computable once per group from the quadratic/coordinate bounds already used for \(N'\). Tighter minima require certified relaxations (interval/quadratic-programming bounds, exploiting the support inequalities/tables) and must be charged; in the toys exact extrema were obtained by enumerating the small supplied domain (charged once per case, not per node). Support-restricted minima require knowing/reproducing the support partition and preserving shared shifts/lifts.

### 1.5 Node-skipping correctness and interpolation

The interpolation node set consists of \(N'\) distinct nonzero lifts of distinct nonzero residues of \(k\) (so all pairwise node differences are units). If valuation tests prove \(S_{\rm new}(\lambda_j)=0\in R\) at some nodes \(\lambda_j\), we may replace their expensive Section-8 local evaluation by the known value \(0\) and still interpolate uniquely over \(R\) from all \(N'\) node slots. This avoids **local node evaluations**, not interpolation slots:
- \(N'\) is unchanged (a polynomial of degree \(<N'\) still needs \(N'\) distinct node constraints; zero node values alone do not lower the degree bound unless a separate degree reduction is proven).
- The interpolation itself (naive \(O(N'^3)\) ring operations in `cost.tex`) is essentially unchanged; only the per-node local calculation (Lemma `lem:nodework`: at most \(\SM Y^4 n^{d/2}\) short-record operations, or at most \(\SM Y^4\) interval sums) is skipped for those nodes.
- No inverse of \(U_i(\lambda)\) or \(U_{\rm sh}(\lambda)\) is needed; zero bases/nonunits at the skipped nodes are harmless because only positive powers and the exact value \(0\) are used.
- Because each \(U_i(t)\) is a unit series with \(U_i(0)\in R^\times\), \(U_i(\lambda)\bmod p\) is a nonzero polynomial in \(\lambda\in k\) of degree \(\le\deg_t U_i\le K_i\). Hence at most \(\sum_i K_i\le rK\) residue classes can give a nonunit \(U_i(\lambda)\), and each residue class has at most one node in the node set (distinct residues). Thus **base-induced whole-node zero proofs can skip at most \(\sum_i\deg_t U_i\le rK\) node slots per group**. Scalar weight valuations alone (independent of \(\lambda\)) either do nothing or kill the same all-term condition uniformly; node-dependent vanishing requires a nonunit base. Deliberately including root residues in the \(N'\) node set can realize up to this \(\le rK\) bound (finding roots/lifts is extra preprocessing); adjusting a lift within a residue class can also raise \(v_p(U_i(\lambda))\) (Hensel/unit-derivative digit choice), but the number of certifiable node slots remains bounded by the number of root residue classes. In B3-2 the second base has a root residue in \(k\) at canonical-node index 233, outside the first \(N'=43\) nodes, so only 1 node is certifiable there.
- Off-support cancellation requires a single shared lift per group and the **same** shift/exponents on both sides. The positive exponent shift \(s_i\) must make all exponents \(\ge1\) on the full expanded domain (or at least every node-evaluated term valid without inversion). Negative \(E\) is allowed only for the unit monomial \(\lambda^E\) at nodes (it contributes no valuation).

---

## 2. Scope: lifted small-characteristic / exceptional-denominator instances and \(e=0\) stopping rule

The valuation obstruction can exist only when \(R\) is not a field, i.e. \(e\ge1\) and \(M_0=p^{e+1}\ge p^2\). This happens in the paper for small/exceptional characteristic denominators \(D_{\rm w}=p^eD'\) (e.g. shell weights in characteristic \(p\) with \(p\mid D_{\rm w}\): C11-04/B3 fixtures over GR(27,3), GR(27,5) with \(p=3,e=2\)), or in small-characteristic lifted rings; it is not a generic large-prime phenomenon.

**\(e=0\) over a large prime field.** If \(e=0\), then \(M_0=p^1=p\), \(R=(\mathbb Z/p\mathbb Z)[X]/(\widetilde f)\simeq\mathbb F_{p^m}\) is a field. Every nonzero element is a unit; the only nonunit is \(0\), whose convention is \(v_p(0)=e+1=1\). There is **no** \(x\ne0\) with \(1\le v_p(x)\le e\) (the interval is empty). So:
- For any nonzero base value, \(v_p(U_i(\lambda))=0\) and \(U_i(\lambda)^k\ne0\) for every \(k\ge1\); valuation contributes \(0\) to (1.2).
- A term can only die from an exact zero base value \(U_i(\lambda)=0\), an exact zero scalar weight, or cancellation; all are exact value events, not positive-valuation nonzero nonunit obstructions. Exact zero bases lie in the at most \(\sum_i\deg U_i\) root classes but are just polynomial roots (and can be checked as zero residues).
- **Stopping rule:** if all relevant node bases are units (in a field, automatically for all nonzero base values), stop the ordinary large-prime valuation optimization: predicted zero nodes = 0, saved = 0.

The script tests \(\mathbb F_{65537}\) (\(p=65537,e=0,m=1\)) with 18 nodes, verifying all 65,536 nonzero elements are units, all 18 base values are units, 0 predicted/0 actual zero nodes, and `stop=True`; it also exhibits an exact zero base at one node with \(v_p(0)=1=a\), confirming there is no nonzero nonunit valuation case.

---

## 3. Exact toy and fixture verification (TOY)

Script `c11_nonunit_partial_toy.py` uses exact integer/ring arithmetic, deterministic stdlib only, and checks every term-level prediction against direct ring evaluation (`term zero criterion exact`, nonzero term valuation additive, every whole-node prediction sound, no false positives for any valid predictor).

### 3.1 Algebra sweep and controlled valuations

For all \(p\in\{2,3,5\}\), \(a\in\{2,3,4\}\) (\(e=a-1\)), rings \(R=\mathrm{GR}(p^a,2)\) with explicit irreducible quadratics (\(X^2+X+1\) mod 2, \(X^2+1\) mod 3, \(X^2+2\bmod5\)) verify irreducible, all \(p^2-1\) nonzero lifted nodes (3, 8, 24). Controlled linear unit series \(U(t)=1+ct\) are constructed to have \(U(\lambda_0)=p^v\) (and examples with \(p^v(1+p)\)) at a chosen node \(\lambda_0\) for every \(v=0,\dots,a-1\), with all other nodes units. Total 27 controlled \((p,a,v)\) families; the nilpotence criterion (1.1) is checked for \(k=1,\dots,a+2\), including boundary \(kv=a\) (zero), previous power nonzero, and \(kv=a-1\) nonzero of valuation \(a-1\). Zero target gives \(v_p(0)=a\) and \(0^k=0\) for \(k\ge1\). All pass.

### 3.2 Toy shifted-base node cases

Task-required case table (nodes are all nonzero residues of the ring; `saved` is the sound whole-node predictor count, always equal to actual zero count for predicted nodes; 0 false positives):

| Case | Ring | Domain / bounds | Valuation facts | Predicted/actual zero nodes | Saved; partial subsets |
|---|---|---|---|---|---|
| **T1** positive valuation but exponent too small; lower exponent 0 | GR(27,2), \(a=3\) | 2 points \(P\in\{0,1\}\), \(l=0,s=1,k\in\{1,2\}\), 8 nodes | \(U(\lambda_0)=3,v=1\); \(P=0\) gives unshifted \(U^0=1\ne0\); \(kv=1,2<3\); unit nodes \(v=0\) | 0/0 (no zero nodes; node value \(12\ne0\) at nonunit node) | saved 0/8; 0 zero term slots /16; 7 unit nodes |
| **T2** lower exponent 0 + partial subset vanish | GR(27,2), \(a=3\) | 3 points \(P=z\in\{0,1,2\}\), \(l=0,s=1,k\in\{1,2,3\}\) | at \(\lambda_0\): \(k=1\) val1 nonzero, \(k=2\) val2 nonzero, \(k=3\) val3=\(a\) zero; node value \(12\ne0\) | 0/0; 1/3 terms vanish at \(\lambda_0\) | saved 0/8; 1 zero term slot /24; 1/8 nodes partial vanish |
| **T3** whole node zero at boundary \(kv=a\) | GR(16,2), \(a=4\) | 2 points \(P\in\{4,5\}\), \(l=4\ge1\Rightarrow s=0,k\in\{4,5\}\) | \(U(\lambda_0)=2,v=1\); \(kv=4=a\) zero for both; \(k=3\) would be \(8\ne0\) | 1/1 (\(\lambda_0\)) | saved 1/3; 2 zero term slots /6; \(k=3\) boundary-below nonzero |
| **T4a** two nonunit bases combined | GR(9,2), \(a=2\) | 1 point \(P=(0,0)\), \(s=(1,1),k=(1,1)\) | \(v_1=v_2=1\); each \(v_ik_i=1<2\) nonzero; sum \(2\ge2\) zero | 1/1 | saved 1/8; 1 term slot /8 |
| **T4b** three nonunit bases combined | GR(8,2), \(a=3\) | 1 point \(P=(0,0,0)\), \(s=(1,1,1),k=(1,1,1)\) | \(v_i=1\); individual and pair products valuations 1,2 \(<3\) nonzero; triple sum 3 zero | 1/1 | saved 1/3; 1 term slot /3 |
| **T5** exact domain extrema beat individual bounds | GR(16,2), \(a=4\) | 2 points \(P=(0,2),(2,0)\); \(l=(0,0),u=(2,2),s=(1,1)\), \(k\in\{(1,3),(3,1)\}\) | \(v_1=v_2=1\) at \(\lambda_0\); individual \(m_1=m_2=1\Rightarrow\mathrm{LB}_{\rm ind}=2<4\) misses; exact min \(v_1k_1+v_2k_2=4\ge4\) at both points proves zero; unit nodes \(v=0\) | 1/1 (exact bound; individual bound 0/1, misses 1) | saved 1/3; 2 zero term slots /6 |
| **T6** unit base nodes with large exponents | GR(125,2), \(a=3\) | 3 points \(P\in\{0,1,2\}, s=1,k\in\{1,2,3\}\), 24 nodes | \(U(t)=1+5t\), \(U(\lambda)\equiv1\bmod5\) unit at all 24 nodes, \(v=0\); \(v k=0\) | 0/0 (all values nonzero) | saved 0/24; 0/72 zero slots; 24 unit nodes |
| **T6b** unit base + exact cancellation | GR(25,2), \(a=2\) | 2 points weights \(+1,-1\), same \(P=0,E=0\) | terms \(+U\) and \(-U\) cancel; all terms nonzero, valuation bound 0 | 0/24 (24 actual zero nodes missed by valuation) | saved 0/24; no term vanishes; demonstrates sufficiency only |

Additional explicit checks: T1/T2 verify unshifted \(P_{\min}=0\) and \(U(\lambda_0)^0=1\); C9-1 shifted lower bound is 1 in both. All valid predictors have 0 false positives; exact extrema sometimes strictly improve individual bounds (T5). Unit nodes cannot be certified by p-adic valuation even for large exponents; actual zero nodes can still occur by cancellation and are missed (T6b), not falsely predicted.

### 3.3 Negative controls

1. **Wrong threshold (N1).** Across p=2,3,5 and a=2,3,4: wrong lower threshold \(kv\ge a-1=e\) (mod \(p^{a-1}\) semantics instead of \(p^a\)) produced **15 false-positive** whole-node predictions on boundary samples (\(kv=a-1\)); wrong strict threshold \(kv>a\) produced **12 missed true-zero** boundary predictions (\(kv=a\)). Concrete \(Z/9\): \(U(1)=3,v=1,a=2\); \(k=1\) gives \(3\ne0\) but wrong \(kv\ge1\) predicts zero; correct \(k=2\) gives \(0\). Concrete boundary \(kv=a\): \(Z/9\) \(3^2=0\), GR(16) \(2^4=0\), etc.
2. **Nonunit inversion (N2).** In \(Z/27\), \(\lambda=2\), \(U(\lambda)=3\) is nonzero nonunit; `Ring.inv` raises `ZeroDivisionError`, negative exponent raises, and \(U(\lambda)U'(\lambda)=24\ne1\). In C11-04 GR(27,3) at \(\lambda=-1\): \(U(-1)=(3,6,0)=3+6X\) nonunit, no ring inverse, \(U'(-1)=(26,21,0)\), product \((24,3,18)\ne1\). Thus node values cannot be inverted or undone by \(U'(\lambda)^s\); valuation uses only positive powers, and the paper's series inversion of \(U_{\rm sh}\) happens after interpolation at the series level.
3. **Off-support cancellation (N3).** In \(Z/27\), \(\lambda=2\), \(U(\lambda)=3\) (\(v=1\), \(U^2=9\ne0\), \(U^3=0\)). Domain \(P\in\{2,3\}\) (full-domain lower bound 2, so both shifts \(s=0\) and malformed \(s'=-1\) keep \(P+s\ge1\)); support point \((P=2,\mathrm{ind}_A=1,\mathrm{ind}_B=0,E=0)\), off-support pair \((P=3,\mathrm{ind}_A=\mathrm{ind}_B=1,E=-1)\).
   - Common shift \(s=0\): both sides at the off-support point use \(k=3\), \(U^3=0\); residual 0; full two-side value \(=9=\) support-only value.
   - Malformed side-B shift \(s'=-1\): side A at off-support has \(k=3\) zero, side B has \(k=2\) nonzero \(9\cdot\lambda^{-1}\); residual \(=18\ne0\); full value \(=18\ne9=\) support-only. This confirms support-restricted valuation proofs/evaluations are valid only with shared shifts, shared lifts and intact off-support cancellation.

### 3.4 C9-1 GR(27,5) fixtures (B3-1, B3-2)

Ring \(R=\mathrm{GR}(27,5)=(\mathbb Z/27\mathbb Z)[X]/(X^5+2X^4+1)\) (p=3, a=3; irreducible verified), node set = first \(N'\) canonical lifts of distinct nonzero residues, \(U_0(t)=1+t+3X t^2\).
- **B3-1:** 1875 domain terms (all 25 label pairs × \(z\in\{-1,0,1\}\)), \(P=d_{10}d_{11}+z\in[-1,17]\), \(s=2\), \(k=P+s\in[1,19]\), weight \(9\) (\(v_3=2\)), \(N'=40\) (242 nonzero residues available). Canonical lift \((2,0,0,0,0)\) of residue \(-1\bmod3\) has \(U_0=3+12X\) (\(v=1\)); all other 39 node bases are units. **Predicted zero nodes:** full-term (weight-inclusive) C9-1 bound predicts **1/40**; base-only C9-1/exact bound predicts **0/40** (because \(m=1\), \(v m=1<3\), though weight \(9\) supplies \(v=2\) so every term has \(2+1=3\ge3\) and is zero). **Actual zero nodes: 2/40** — the nonunit-base node \((2,0,0,0,0)\) plus one unit-base cancellation node \((0,1,2,0,0)\) whose terms are all nonzero (\(v=0\) base, weight \(v=2\), LB 2) but cancel. Thus saved \(=1/40\) full-term; 1 cancellation zero missed; 1875/75000 term-node slots vanish (all terms at the one node); 0 partial-vanish nodes; 39/40 unit-base nodes.
- **B3-2:** 60 outer points, 18 cone-support points × weights \(9\cdot\mathrm{diff}\) (\(v_3=2\)), two bases \(U_1=1+t+3Xt^2\), \(U_2=1+(1+X)t+3t^2\), full-domain \(P_1\in[-5,5],s_1=6\), \(P_2\in[-1,5],s_2=2\), support \(k_1\in[5,11],k_2\in[1,7]\), \(N'=43\). \(U_1\) has root residue \(-1\bmod3\) at canonical node \((2,0,0,0,0)\) (\(v=1\), included); \(U_2\bmod3=1+(1+X)t\) has root residue \((1,2,1,2,2)\), canonical index 233, **not** in the first 43 nodes. So only 1 nonunit-base node in the chosen node set. **Predicted zero nodes:** base-only exact support min predicts **1/43** (\(v_1 k_1=5\ge3\)); base-only C9-1 full-domain bound \(v_1m_1=1<3\) misses; weight-inclusive C9-1 full bound \(2+1=3\ge3\) and exact support min \(2+5=7\) also predict **1/43**. **Actual zero nodes: 1/43**; saved \(=1/43\); 18/774 zero term slots (all support terms at that node); 0 partial-vanish nodes; 42/43 unit-base nodes.

### 3.5 C11-04 exact GR(27,3) fixture

\(R=(\mathbb Z/27\mathbb Z)[X]/(X^3+2X^2+1)\simeq\mathrm{GR}(27,3)\), \(p=3,a=3\), \(m=3\), 26 nonzero residues; \(U(t)=1+(1+3X)t\pmod{t^2}\) (K=1); support 30 of 60 outer points, weight \(225\chi\) (\(v_3=2\)), full-domain \(P=\nu k+l-1\in[-6,4]\), \(s_P=7\), support \(k=P+7\in[5,11]\), \(E_*=6\), \(N'=18\), interpolation node set = first 18 canonical lifts. Replicated \(\lambda^*=X\) node value is \((0,9,0)=9X\), matching C11-04. At \(\lambda=-1\) (canonical lift \((2,0,0)\), node residue \(-1\bmod3\)): \(U(-1)=(3,6,0)=3+6X\), \(v_3=1\), \(U(-1)^3=0\). **Predicted zero nodes:** weight-inclusive C9-1 full-domain bound \(2+1\cdot1=3\ge3\) predicts **1/18**; base-only C9-1 full-domain bound \(1\cdot1=1<3\) misses (full-domain off-support point with \(P=-6,k=1\)); base-only exact support min \(1\cdot5=5\ge3\) predicts **1/18**; exact weight support min \(2+5=7\ge3\). **Actual zero nodes: 1/18** (the nonunit-base node); saved \(=1/18\); 30/540 zero term slots; 0 partial-vanish nodes; 17/18 unit-base nodes. Over all 26 nonzero residues: nonunit-base nodes =1/26, predicted zero=1/26, actual zero=1/26, saved \(=1/26\). This fixture also confirms the base-only full-domain C9-1 bound can be **too weak** because the minimum exponent occurs at off-support points, while either the weight-inclusive bound or the exact support minimum succeeds.

### 3.6 Large-prime \(e=0\) field test

\(R=\mathbb F_{65537}\) (\(p=65537,a=1,e=0,m=1\)), 18 canonical nodes; verified all 65,536 nonzero elements are units; linear base \(U(t)=1+12345t\) is a unit at all 18 nodes (\(v=0\)); domain 2 points; predicted zero nodes for all four predictors = 0, actual zero = 0; stopping rule triggers. An exact zero base at one node gives \(v_p(0)=a=1\) and term zero, but this is an exact root event; there is no \(1\le v\le e\) nonunit range. Nonzero residues in a field can never be nonzero nonunits.

---

## 4. Material cost accounting

### 4.1 Charged items

- **Constructing bases:** C9-1's shifted unit series \(U_i=[V_i^{a_i}]_K\) are already constructed for the interpolation; no second basis \(U_i'\) or per-node inverse is needed. Valuation testing reuses these same series and the same shared lifts (as required for off-support cancellation). No extra base construction cost beyond C9-1.
- **Evaluating bases at nodes:** by Horner, \(O(K_i)\) ring operations per base-node; `cost.tex` Lemma `lem:arrays` already charges \(\SM NK\) to evaluate all fixed representative polynomials at all nodes by Horner, and Lemma `lem:nodeinput` already supplies the values \(U_i(\lambda),U_i'(\lambda)\) for every node. The valuation test can be performed on those values before launching the local node calculation; no extra long-array pass or series work is needed. (If a node is proven zero, its Section-8 local call is skipped, but its node-input base values are already in the cheap all-node Horner sweep.)
- **Valuation tests:** for each base-node, inspect the \(m\) power-basis coordinates modulo \(p,p^2,\ldots,p^{\min(v+1,a)}\); at most \(m a\) coordinate divisibility checks per base-node; sum the \(r\) weighted lower bounds per node in \(O(r)\). In toy accounting we report \(N'r\) base-node valuations and an upper count of coordinate checks (sum of \(m(v+1)\) or \(m a\) for zero): e.g. B3-1 40 tests/205 checks; B3-2 86 tests/435 checks; C11-04 first 18: 18 tests/57 checks; F\(_{65537}\): 18 tests/18 checks. These are scalar integer operations on \(O(\SM)\)-bit ring elements; bounded by polynomial work hidden in the paper's \(\SM\) factors, tiny compared with one Section-8 local node calculation (\(\le\SM Y^4 n^{d/2}\) short-record ops / \(\SM Y^4\) interval sums in Lemmas `lem:nodework`/`prop:frequencies`).
- **Exponent-bound computation:** \(l_i,u_i,s_i,m_i\) are already computed once per group for C9-1's node-count bound \(N'\) from the quadratic/coordinate bounds (`shells.tex` §6.4); no extra per-node enumeration. Weight minima / exact support minima need extra certified computation if not already available: in the toys we enumerated the supplied finite domain once per case (B3-1 1875 points, B3-2 60 full/18 support, C11 60 full/30 support; trivial here); in high dimension enumeration is impossible and exact extrema would need charged relaxation/optimization or extra table reductions. The script counts domain/support sizes and exact bound computations separately from node tests.
- **Extra partitions:** whole-node zero prediction needs **zero** extra partitions: mark the node value zero, skip its local evaluation, and keep the same \(N'\) interpolation slots. Partial term-subset vanishing \(T\subset S\) with \(L_T\ge e+1\) requires describing \(T\) inside the Section-8 evaluator; if the condition \(v_p(a(z))+\sum_i v_i k_i(z)\ge e+1\) is not already implied by an existing indicator/table branch, it adds a quadratic/linear inequality threshold/partition and potentially table/interval structure (and can break the tensor-frequency factorization). This is not free; we do **not** count partial-subset filtering as saved node evaluations. In the toys partial subsets are counted only as exact algebra (T2: 1/3 terms at 1 node; no node call saved). In B3-1/B3-2/C11-04, when all support terms vanish, no partial partition is needed.
- **Node selection:** choosing \(N'\) distinct nonzero lifts of distinct residues is unchanged. Zero nodes must still occupy their node slot with value 0; \(N'\) and Lagrange/Newton interpolation cost are unchanged. If one deliberately selects root residues/lifts as nodes, root-finding/lift-choice computation must be charged; at most \(rK\) root classes can ever be certified, so the maximum possible saved node calls is \(rK\). In B3-2 the root of \(U_2\) is at canonical index 233 and was not among the first 43 nodes; choosing nodes differently could include it but still saves at most 2 nodes there.
- **Saved expensive node evaluations:** one per distinct node where a sound valuation predictor proves the interpoland node value zero in \(R\). Each avoided node eliminates one local Section-8 node call (Lemma `lem:nodework`: at most \(\SM Y^4 n^{d/2}\) short-record ops / \(\SM Y^4\) interval sums; not the interpolation itself). In our fixtures every predicted zero was confirmed zero by direct enumeration; no false positives, so saved counts are exact.

### 4.2 Measured toy overhead and saved counts

From `c11_nonunit_partial_output.txt` (valid predictors, 0 false positives; predictors used in table are sound ones):

| Case | Nodes \(N\) | Bases \(r\) | Domain/support \(D\) | Predicted=saved zero nodes | Actual zero nodes | Missed actual (selected predictor) | Zero term slots / total | Partial-vanish nodes | Base-node valuations | Coord checks (upper) | Naive term slots \(N\cdot D\) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T1 positive val/exponent too small | 8 | 1 | 2 | 0 | 0 | 0 | 0/16 | 0 | 8 | 18 | 16 |
| T2 lower exponent 0 partial subset | 8 | 1 | 3 | 0 | 0 | 0 | 1/24 | 1 | 8 | 18 | 24 |
| T3 boundary \(kv=a\) | 3 | 1 | 2 | 1 | 1 | 0 | 2/6 | 0 | 3 | 8 | 6 |
| T4a multi-base combined a=2 | 8 | 2 | 1 | 1 | 1 | 0 | 1/8 | 0 | 16 | 36 | 8 |
| T4b multi-base combined a=3 | 3 | 3 | 1 | 1 | 1 | 0 | 1/3 | 0 | 9 | 24 | 3 |
| T5 exact extrema vs individual | 3 | 2 | 2 | 1 | 1 | 0 | 2/6 | 0 | 6 | 16 | 6 |
| T6 unit nodes | 24 | 1 | 3 | 0 | 0 | 0 | 0/72 | 0 | 24 | 48 | 72 |
| T6b unit + cancellation | 24 | 1 | 2 | 0 | 24 | 24 | 0/48 | 0 | 24 | 48 | 48 |
| **B3-1 GR(27,5)** | 40 | 1 | 1875 | **1** | 2 | 1 | 1875/75000 | 0 | 40 | 205 | 75000 |
| **B3-2 GR(27,5)** | 43 | 2 | 18 | **1** | 1 | 0 | 18/774 | 0 | 86 | 435 | 774 |
| **C11-04 GR(27,3), first 18** | 18 | 1 | 30 | **1** | 1 | 0 | 30/540 | 0 | 18 | 57 | 540 |
| **C11-04 GR(27,3), all 26** | 26 | 1 | 30 | **1** | 1 | 0 | 30/780 | 0 | 26 | 81 | 780 |
| **F\(_{65537}\), e=0** | 18 | 1 | 2 | **0** | 0 | 0 | 0/36 | 0 | 18 | 18 | 36 |

Fixture base-only vs full-term (weight-inclusive) breakdown:

| Fixture | C9-ind base | C9-ind + weight | Exact-domain base | Exact-domain + weight | Actual zero nodes |
|---|---:|---:|---:|---:|---:|
| B3-1 GR(27,5) \(N'=40\) | 0 | **1** | 0 | **1** | 2 |
| B3-2 GR(27,5) \(N'=43\) | 0 | **1** | **1** | **1** | 1 |
| C11-04 GR(27,3) \(N'=18\) | 0 | **1** | **1** | **1** | 1 |
| C11-04 GR(27,3) all 26 | 0 | **1** | **1** | **1** | 1 |

Interpretation:
- **Exact algebra vs practical cost, separated.** The criterion and subset formulas are exact algebra over GR rings; the toy counts are finite exact enumerations on small fixtures. The expensive paper evaluator is not implemented; the toy `naive term slots` column is only a small explicit measure of direct node-evaluation work for the toy sum, not a measurement of Section 8. In the paper each local node evaluation costs at most \(\SM Y^4 n^{d/2}\) short-record operations (or \(\SM Y^4\) interval sums) in Lemma `lem:nodework`/Proposition `frequencies`, while the entire valuation pre-scan over \(N'\) nodes and \(r\) bases is \(O(N'r\cdot\text{poly}(m,\log M_0))\) scalar coordinate work plus one-time bounds. On the fixtures the overhead is tiny relative to per-node work (e.g. C11: 18 base tests/57 coordinate checks vs 30 support terms per node and one skipped local node call; B3-1: 40/205 vs 75,000 naive term slots/40 nodes and one skipped local call). In the paper, skipping one expensive local node call saves far more than the polynomial valuation overhead; the catch is that at most \(rK\) node slots can ever be skipped and usually only 1 in these fixtures, so this is at most a small constant-factor/finite-size saving in a hidden \(D_*\) factor.
- **No leading improvement.** \(N'\), \(K\), \(W\), interpolation degree/count and the \(Y\)-exponents are unchanged. The saving affects only the number of Section-8 local evaluations by at most \(\min(N',rK)\) per group, absorbed into \(D_*\) factors (`cost.tex` \(\SM Y^8\), \(\SM Y^2\) node calls); the leading \(L\)-constant (paper \(\sqrt{12}\)) is unchanged. Partial-subset dropping could save a fraction of one node's terms only at the at most \(rK\) nonunit-base nodes (all other nodes have all bases units, so no per-term base vanishing), and its extra partition/table overhead was not shown to be favorable; we stop there.
- **Ordinary large-prime stop.** With \(e=0\), no nonzero nonunit exists; if all node bases are units, predicted/saved = 0 as verified on F\(_{65537}\), so stop the ordinary large-prime optimization. Only lifted small-characteristic or exceptional-denominator instances (\(e\ge1\), \(p\mid D_{\rm w}\)) are relevant. Even there, gain is limited to at most \(\sum_i\deg_t U_i\le rK\) node slots per group (roots of \(U_i(\lambda)\bmod p\)), of which some may not be in the chosen node set or may have valuation/exponent too small to reach \(e+1\); base-only tests can also miss when cleared scalar weights supply \(p\)-powers.

**Final verdict.** C11-17 is a valid, exact, nonunit-safe partial-interpolation micro-optimization: it can certify whole nodes or structured term subsets zero before Section-8 evaluation, with no inversions and no extra partitions for whole nodes, and it is sound in all 156,000 toy assertions. On the requested genuine fixtures it avoids exactly **1/40** node evaluations for B3-1 (weight-inclusive; 0 base-only; 1 additional actual zero by cancellation missed), **1/43** for B3-2, and **1/18** for C11-04 (also 1/26 over all residues); it avoids 0 on large-prime \(e=0\) fields. The overhead is polynomial/small relative to one local node evaluation, but the saving is at most \(rK\) node slots per group, does not reduce the interpolation node count or leading complexity, and is relevant only to lifted small-characteristic/exceptional-denominator instances. No \(O(n^{1/3})\)/ECDLP/practical-256-bit claim is made.

---

## 5. Reproducibility and files

Run from `workspace`:
```text
python -u c11_nonunit_partial_toy.py > c11_nonunit_partial_output.txt
```
Deterministic, Python standard library only. Saved run: **156,000 assertions passed, 0 failed; elapsed 0.810 s**. Files created:
- `C11_NONUNIT_PARTIAL_OPTION.md`
- `c11_nonunit_partial_toy.py`
- `c11_nonunit_partial_output.txt`

No existing project file was modified. Toy-only check; no formal Lean proof; no full Zhang pipeline; no \(O(n^{1/3})\) or ECDLP break claim.
