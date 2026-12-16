# C11_FINAL_FUNCTIONAL_OPTION.md

**Assignment:** C11-08 (CODEX_NEXT_IDEAS_11.md) — recover only the final specialization functional.  
**Date:** 16 December 2026.  
**Deliverables (only these three files were created):**

- `C11_FINAL_FUNCTIONAL_OPTION.md` (this note)
- `c11_final_functional_toy.py` (deterministic exact checker, no external libraries)
- `c11_final_functional_output.txt` (saved run: **391/391 assertions passed, 0 failed**, **0.842 s**; seed 20261216)

**Evidence labels.** **PROOF**: local algebra over the paper's stated rings / toy finite fields. **TOY**: exact finite computation in this workspace; useful for falsification/confirmation only, not verification of Zhang's full Sections 7–10.

---

## 0. Verdict summary

1. **Exact pipeline extracted (PROOF).** For one group and branch, Zhang's §7/§8/§10 order is
   \[
   \text{input-series }U,U' \;\to\; N\text{ node evaluations }H_j=\widehat H(\lambda_j)\in R
   \;\to\; \text{interpolate in }R[t]\text{ and keep coeffs }0..K
   \;\to\; p^e\text{-division/reduction}
   \;\to\; \text{sum groups}
   \]
   \[
   \text{}\;\to\; t\mapsto t(S)\text{ substitution}\;\to\; \times W_\epsilon(S)\text{ mod }S^{K+1}
   \;\to\; \text{sum branches}\;\to\; \text{evaluate at }S=1,\ \div D(1)^{e_0}.
   \]
2. **Transposed functional (PROOF).** The composite is a lifted numerator functional
   \[
   \mathcal L(H)=\operatorname{div}_{p^e}\!\left(\sum_{j=0}^{N-1}\omega_j H(\lambda_j)\right)\in k,
   \qquad \omega=A^{\mathsf T}\widetilde\gamma\in R^N,
   \]
   where \(\operatorname{div}_{p^e}\) is exact coordinatewise division by \(p^e\) using representatives in \([0,M_0)\), then mod \(p\). It is **not** a \(k\)-valued linear functional obtained by reducing weights/node values mod \(p\) first: full lifted precision mod \(M_0=p^{e+1}\) is required, and only the final accumulated numerator is guaranteed to lie in \(p^eR\). High-degree coefficients of \(\widehat H\) (degrees \(K+1,\dots,N-1\)) need not be divisible by \(p^e\); they cancel in \(\omega^{\mathsf T}H=\widetilde\gamma^{\mathsf T}(AH)\).
3. **Toy verification (TOY).** Over \(R=(\mathbb Z/27\mathbb Z)[X]/(X^5+2X^4+1)\cong \mathrm{GR}(27,5)\) (coefficients in \(\mathbb Z/27\); residue field \(\mathbb F_{3^5}\), 242 nonzero residues), for \(K=4,8,16\) and feasible \(N=K+4=8,12,20\):
   - explicit matrices \(A\) of sizes \(5\times8,9\times12,17\times20\) over \(R\), flattened over \(\mathbb Z/27\) to \(25\times40,45\times60,85\times100\); ranks \(K+1=5,9,17\) over \(k\) and \(5(K+1)=25,45,85\) over \(\mathbb F_3\);
   - actual lifted weights \(\omega\) have full support \(N=8,12,20\) mod \(27\) (mod \(3\): \(8,11,20\) — one weight at \(K=8\) is divisible by \(p\) but still essential);
   - **36** random valid polynomials (12 per \(K\), 6 with \(D'=1\), 6 with \(D'=2\)), **36/36** scalar agreements ordinary = transposed, **372** low-coefficient matrix/extraction checks, all 36 have a high-degree coefficient not divisible by \(9\);
   - **actual cleared-sum fixture** from C9-1 Example 6.2 / B3-1 distribution (1875 label-pair\(\times z\) terms, 25 distinct \((P,E)\), \(D_{\rm w}=9\)): for \(K=4,8,16\) low coefficients \(9S_{\rm dir}\) divisible by \(9\), recovered mod \(3\) matches direct \(H_{\rm can}\), and ordinary = transposed = direct postprocessing scalar; **all** nodes and **all** individual terms fail early division by \(9\) (\(8/8,12/12,20/20\));
   - high-degree-not-divisible cases \(9+t^{K+1}\) over \(\mathrm{GR}(27,5)\) for \(K=4,8,16\): ordinary = transposed, node values fail early division on all \(N\) nodes; scalar \(\mathbb Z/27\)/\(\mathbb Z/9\) Example 7.1 analogs checked;
   - negative controls: inconsistent duplicate lift changes quotient \(1\to2\bmod3\) while consistent lift is harmless; inconsistent node lift mismatches 4/4; mod-\(p\)-truncated weights or node values mismatch 9/9 each; omitted \((D'\bmod3)^{-1}\) mismatches 12/12; an invalid polynomial can pass the single scalar numerator divisibility test while ordinary per-coefficient division fails (3/3 \(K\)'s).
4. **Density/support (PROOF + TOY).** For fixed distinct unit-difference nodes, \(A\) has rank \(K+1\); the map \(\gamma\mapsto A^{\mathsf T}\gamma\) has rank \(K+1\) (not 1). Any nonzero functional in this \((K+1)\)-dimensional family has Hamming support at least \(N-K\), and support \(N-K\) is attained (constructed: \(4/8,4/12,4/20\)); random covectors gave minimum support \(7,11,19\ge N-K\); the actual pipeline \(\omega\) is full-support \(N\). **No node-count reduction is proved or claimed.** Fewer node evaluations are impossible for arbitrary degree-\(<N\) polynomials from this functional family below \(N-K\) nodes, and the fixed paper functional is dense.
5. **Cost verdict (PROOF/model).** Transposition **does not reduce** the \(N\) node evaluations, per-node work, input-series construction, or lifted precision. It **does** avoid materializing the full degree-\(N\) interpolant/coefficient array and replaces post-node interpolation by a single \(R\)-accumulator plus \(N\) ring multiply-adds, **provided** the weights \(\omega_j\) are available. Weight generation costs the same order as barycentric/product-tree setup: naive \(O(N^2+NK+K^2)\) ring operations, or \(O(M(N)\log N+K^2)\) with product tree/multipoint evaluation, plus \(O(N)\) inversions/divisions in \(R\) (batchable). Thus:
   - relative to the paper's explicit Lagrange interpolation \(O(N^3)\), transposition reduces post-node work substantially and saves about \(N+K\) live records;
   - against direct low-only barycentric recovery (no full interpolant either), it only reduces the accumulator from \(K+1\) coefficients to one and per-node work from \(O(K)\) to \(O(1)\) — a constant-factor rearrangement;
   - against efficient product-tree interpolation, both are \(O(M(N)\log N)\)-dominated: constant-factor/rearrangement only;
   - unless \(\omega\) or the node-dependent barycentric pieces are cached/reused, **weight generation/storage offsets the \(O(N)\) accumulation saving**. Every weight and accumulator is a full lifted \(R\)-record (mod \(p^{e+1}\)).
6. **Global limits.** No change to the leading clock \(D_*(Y^{10}+Y^6 n^{d/2})\), no change to the leading \(L\)-constant \(\sqrt{12}\), no practical 256-bit gain, **no \(O(n^{1/3})\) or ECDLP speedup claim**.

---

## 1. Exact pipeline from Zhang §7/§8/§10 (PROOF)

Notation from the paper: \(p\) prime, \(D_{\rm w}=p^eD'\) with \(p\nmid D'\), \(M_0=p^{e+1}\), \(R=(\mathbb Z/M_0\mathbb Z)[t_0]/(\widetilde f)\), \(k=R/pR\simeq\mathbb F_{p^m}\); \(K\) truncation degree, \(N\) interpolation node count. Relevant TeX sources: `lifting.tex` (§7, labels `eq:cleared`, `eq:positives`, `eq:nodes`, `example:lift`), `tate.tex` (§5.2, `eq:K`, `eq:branch`), `arithmetic.tex` (§8), `cost.tex` (§10, `lem:arrays`, `lem:nodeinput`, `lem:nodework`).

### 1.1 Sequence

1. **Input-series construction (per group).** For every shifted pair choose one common lift \(V\in R[t]/(t^{K+1})\) of the unit base and form
   \[
   U=[V^a]_K,\qquad U'=[V^{-a}]_K,\quad \deg_t U,\deg_t U'\le K,\quad UU'\equiv1\pmod{t^{K+1}},
   \]
   and the strictly-positive representatives \(U(t)^{P(z)+J_0}U'(t)^{J_0}\) (or the C9-1 positive-shift form \(U(t)^{P(z)+s_i}\) with one group unit and one series inversion). In `cost.tex` Lem. `lem:arrays`, these coefficient arrays are the retained long series; series arithmetic costs polynomial \(D_*\)-level work (\(K^4\) bound for Tate-series/coeff generation, \(O(K^2)\) per multiply, \(O(K)\) records per series). The degree bound is `eq:nodes`:
   \[
   N=1+E_*+3Kr_0J_0\le D_*Y^2
   \qquad(\text{or the smaller C9-1 }N'=1+E_*+\sum_i K_i(u_i+s_i)).
   \]
2. **Node evaluations (§7.3, §8, §10.2–10.3).** Choose \(N\) lifts \(\lambda_0,\dots,\lambda_{N-1}\in R\) of distinct nonzero residues in \(k\) (possible since \(\log_2 N=o(n)\); node differences are units). For each \(\lambda_j\), supply the short data of `lem:nodeinput` (ring parameters, \(\lambda_j\), \(U(\lambda_j),U'(\lambda_j)\) for each pair — or only \(U(\lambda_j)\) in the C9-1 form —, exponent data, cleared weight tables), and run the local evaluator of `lem:nodework`/§8. It returns exactly
   \[
   H_j:=\widehat H(\lambda_j)\in R
   \]
   **before** the \(p^e\)-division. Important: the §8 integer reconstruction (auxiliary primes, CRT) recovers the full element of \(R\), i.e. all \(e+1\) base-\(p\) digits mod \(M_0\); it is not a mod-\(p\) value. Each call is allowed \(D_*Y^4 n^{d/2}\) short-record operations and returns one \(R\)-record; \(N\) calls total.
3. **Interpolation and low-coefficient extraction (§7.3).** Interpolate the unique \(\widehat H(t)\in R[t]\) of degree \(<N\) with \(\widehat H(\lambda_j)=H_j\). Keep only
   \[
   c_r=[t^r]\widehat H(t)\in R,\qquad r=0,\dots,K.
   \]
   Over \(R\), this composite map \(H\mapsto c\) is linear. Let \(\ell_j(t)=\prod_{m\ne j}(t-\lambda_m)/(\lambda_j-\lambda_m)\) be the Lagrange basis polynomials and define the explicit matrix
   \[
   A\in R^{(K+1)\times N},\qquad A_{rj}=[t^r]\ell_j(t),
   \qquad c=A H.
   \tag{1.1}
   \]
   The paper's ordinary Lagrange interpolation costs \(O(N^3)\) ring operations and \(O(N)\) records (`lem:arrays`); efficient product-tree interpolation costs \(O(M(N)\log N)\) ring operations (not implemented in the paper's proof, used as comparison baseline here).
4. **Exact \(p^e\)-division and reduction (§7.3).** By `eq:cleared`, the low coefficients satisfy \(c\equiv D_{\rm w}H_{\rm can}=p^eD'H_{\rm can}\pmod{t^{K+1}}\). For each coordinate of \(c_r\) in the power basis over \(\mathbb Z/M_0\mathbb Z\), choose the representative in \([0,M_0)\). It is divisible by \(p^e\). Define the additive map
   \[
   \delta_{p^e}:p^eR\longrightarrow k,\qquad
   \delta_{p^e}(a)=\bigl((\text{coord representative})/p^e \bmod p\bigr).
   \]
   This is well defined because changing a representative by \(M_0=p^{e+1}\) changes the quotient by \(p\), which vanishes mod \(p\). The recovered low vector of \(H_{\rm can}\bmod p\) is
   \[
   h=\delta_{p^e}(c)\cdot(D'\bmod p)^{-1}\in k^{K+1}.
   \tag{1.2}
   \]
5. **Sum over groups and substitution \(t(S)\) (§7.3, §5.2).** Groups of the same branch are summed in \(k[t]/(t^{K+1})\); write \(h(t)=\sum_{r=0}^K h_rt^r\). Substitute \(t=t(S)\), where the Tate series has
   \[
   t(S)=-S+O(S^2)\in k[[S]],\qquad t(0)=0,\quad t'(0)=-1\in k^\times,
   \]
   and truncate mod \(S^{K+1}\). This is \(k\)-linear:
   \[
   (Th)_m=\sum_{r=0}^K T_{m,r}h_r,\qquad T_{m,r}=[S^m]\,t(S)^r\pmod{S^{K+1}},\quad 0\le m,r\le K.
   \tag{1.3}
   \]
6. **Fixed branch factor (§5.2, `eq:branch`).** Multiplication by
   \[
   W_\epsilon(S)=D(S)^{e_0}\prod_{i=1}^s
   \frac{y_i-Y_i^{-\epsilon_i}(S)}{Y_i^{\epsilon_i}(S)-Y_i^{-\epsilon_i}(S)}
   \pmod{S^{K+1}}
   \]
   is \(k\)-linear and independent of the recovered sum \(h\); let \(M_W\) be its lower-triangular Toeplitz multiplication matrix on \(k^{K+1}\).
7. **Final scalar evaluation.** Summing over branches gives \(G(S)\bmod S^{K+1}\). By `eq:K`, \(\deg G\le K\), so the truncated series is the full polynomial and evaluation at \(S=1\) is the row vector \(e_1^{\mathsf T}=(1,\dots,1)\) acting on the \(K+1\) coefficients. Divide by \(\mu:=D(1)^{-e_0}\in k^\times\) and add over queries. (If a group contributes to several branches, steps 5–7 are repeated per branch with its own \(W_\epsilon\); summing over groups before step 5 means \(h=\sum_g h^{(g)}\) with branch-specific \(W_\epsilon\), still \(k\)-linear.)

### 1.2 Composite formula

For one group and one branch,
\[
Y=\mu\,e_1^{\mathsf T}M_WT\;\operatorname{diag}((D'\bmod p)^{-1})\;\delta_{p^e}(A H).
\tag{1.4}
\]
With multiple groups in a branch, (1.4) is applied per group with its own \(D'_g\), and \(A_gH^{(g)}\); the post-map \(e_1^{\mathsf T}M_WT\) and \(\mu\) are shared by the branch. With multiple branches, sum the corresponding scalars.

---

## 2. Transposed weights and the lifted numerator functional (PROOF)

### 2.1 Transposing the linear maps

Define the row covector in \(k^{K+1}\)
\[
\gamma^{\mathsf T}:=\mu\,e_1^{\mathsf T}M_WT\;\operatorname{diag}((D'\bmod p)^{-1}),
\qquad
\gamma_r\in k,\quad r=0,\dots,K.
\tag{2.1}
\]
Choose any coordinatewise lift \(\widetilde\gamma\in R^{K+1}\) of \(\gamma\) (e.g. power-basis coordinates in \(\{0,\dots,p-1\}\)). Define the **lifted node weights**
\[
\boxed{\;\omega_j:=\sum_{r=0}^K\widetilde\gamma_r\,A_{rj}
=\sum_{r=0}^K\widetilde\gamma_r\,[t^r]\ell_j(t)\in R,\qquad j=0,\dots,N-1.\;}
\tag{2.2}
\]
Then for every \(H\in R^N\),
\[
\sum_j\omega_jH_j=\widetilde\gamma^{\mathsf T}AH\pmod{M_0}.
\tag{2.3}
\]
Because \(c=AH\in(p^eR)^{K+1}\) for valid pipeline inputs, \(\omega^{\mathsf T}H\in p^eR\). The map \(\delta_{p^e}\) is \(R\)-semilinear in the sense
\[
\delta_{p^e}(r\,x)=(r\bmod p)\,\delta_{p^e}(x)
\qquad(r\in R,\ x\in p^eR),
\tag{2.4}
\]
since multiplying a coordinate representative by \(r\) and dividing by \(p^e\) commutes with reduction mod \(p\). Therefore
\[
Y=\sum_{r=0}^K\gamma_r\,\delta_{p^e}(c_r)
=\delta_{p^e}\!\left(\sum_{r=0}^K\widetilde\gamma_r c_r\right)
=\delta_{p^e}\!\left(\sum_{j=0}^{N-1}\omega_j H_j\right).
\tag{2.5}
\]
The lift \(\widetilde\gamma\) is immaterial: changing \(\widetilde\gamma\to\widetilde\gamma+p\eta\) changes the numerator by \(p\eta^{\mathsf T}c\in p\cdot p^eR=p^{e+1}R=0\pmod{M_0}\). The lifted precision of \(\omega\) and \(H\) is **not** immaterial: they must be known mod \(p^{e+1}\) to determine the quotient mod \(p\).

**Correct statement.** \(L(H)=\delta_{p^e}(\sum_j\omega_jH_j)\) is a lifted numerator functional \(R^N\to p^eR\to k\), not a \(k\)-linear functional \(\sum_j(\omega_j\bmod p)(H_j\bmod p)\).

### 2.2 Explicit weight formula (useful for generation cost)

Let \(P(t)=\prod_{m=0}^{N-1}(t-\lambda_m)\), \(w_j=1/P'(\lambda_j)\) the barycentric denominator inverse in \(R\) (unit), and \(Q_j(t)=P(t)/(t-\lambda_j)\). Since \(\lambda_j\in R^\times\), \((t-\lambda_j)\) is invertible in \(R[t]/(t^{K+1})\), and
\[
Q_j(t)\equiv P_{\rm low}(t)\,(t-\lambda_j)^{-1}\pmod{t^{K+1}},
\qquad P_{\rm low}(t)=P(t)\bmod t^{K+1}=\sum_{i=0}^K p_it^i.
\]
Expanding \((t-\lambda_j)^{-1}=-\sum_{m\ge0}\lambda_j^{-m-1}t^m\) and writing \(u_j=\lambda_j^{-1}\) gives
\[
\omega_j
=w_j\sum_{r=0}^K\widetilde\gamma_r[t^r]Q_j(t)
=-\,w_j\,u_j\sum_{m=0}^K c_m\,u_j^m,
\qquad
c_m:=\sum_{i=0}^{K-m}p_i\,\widetilde\gamma_{i+m}.
\tag{2.6}
\]
Thus all weights are obtained from the barycentric denominators \(w_j\) and evaluation of one degree-\(K\) polynomial \(g(u)=-\sum_{m=0}^K c_mu^{m+1}\) at the \(N\) inverse nodes \(u_j=\lambda_j^{-1}\). Both \(P_{\rm low}\) and the \(w_j\) are independent of the branch covector \(\gamma\); only \(g\) changes with \(\gamma\).

### 2.3 High-degree coefficients, late division, and representative choices

* **High-degree coefficients.** For a valid cleared sum, only the congruence \(\widehat H\equiv D_{\rm w}H_{\rm can}\pmod{t^{K+1}}\) holds. Writing
  \[
  \widehat H(t)=\sum_{r=0}^K c_rt^r+t^{K+1}Q(t),\qquad \deg Q<N-K-1,
  \]
  the coefficients of \(Q\) and the node values \(H_j=\widehat H(\lambda_j)\) need not be divisible by \(p^e\) (or even by \(p\)). Example 7.1's \(3+t^{K+1}\) over \(\mathbb Z/9\mathbb Z\) (and \(9+t^{K+1}\) over \(\mathbb Z/27\mathbb Z\)) shows this. In the transposed formula (2.3), the high part cancels identically: \(AH\) uses only low coefficients of the Lagrange basis, and \(\omega^{\mathsf T}H=\widetilde\gamma^{\mathsf T}c\bmod M_0\). **However**, only the total sum \(\sum_j\omega_jH_j\) is guaranteed divisible by \(p^e\); individual terms \(\omega_jH_j\) and partial sums generally are not (toy: all \(N\) individual terms fail divisibility by \(9\)).
* **Late division.** Dividing \(H_j\) by \(p^e\) before accumulation is undefined whenever \(H_j\notin p^eR\), and forcing representative division or using mod-\(p\) residues corrupts the result. Dividing each \(c_r\) (ordinary recovery) is safe because each \(c_r\in p^eR\); in the transposed route the only exact division is on the final scalar numerator.
* **Shared lifts.** All redundant representations and both sides of signed differences must use the same unit lift. Changing one redundant copy by \(p^e\) changes the numerator by a nonzero multiple of \(p^e\) and hence changes the quotient mod \(p\); changing *all* lifts consistently changes the numerator by \(p^e\cdot p^e=p^{e+1}\equiv0\pmod{M_0}\) and is harmless. The same applies to node lifts: they must match between node evaluation and weight construction.

---

## 3. Exact toy verification (TOY)

### 3.1 Rings, feasibility, and matrices

Pure \(\mathbb Z/27\mathbb Z\) has residue field \(\mathbb F_3\) with only two nonzero elements, so distinct-residue nodes (unit differences required for Lagrange interpolation) allow at most \(N=2\). Hence:

- **Pure \(\mathbb Z/27\mathbb Z\):** \(K=1,N=2\) pipeline matrix \(2\times2\), flattened rank 2 mod 3, \(\omega\) support \(2/2\), 3/3 random polynomials ordinary = transposed; node value of \(9+t^2\) at \(t=1\) is \(10\not\equiv0\pmod3\). A degree-\((K+1)\) term needs \(N\ge K+2=3\), impossible over \(F_3\); hence \(K=4,8,16\) matrices use the unramified extension.
- **\(K=4,8,16\):** \(R=(\mathbb Z/27\mathbb Z)[X]/(X^5+2X^4+1)\), whose reduction mod \(3\) is irreducible (note: C9-1's prose typo said \(X^5+2X+1\); the actual polynomial found/used there and verified here is \(X^5+2X^4+1\)). Residue field \(k=\mathbb F_{3^5}\) has 242 nonzero residues. \(p=3,e=2,p^e=9,M_0=27,m=5\). Nodes \(N=K+4=8,12,20\) are distinct nonzero residue lifts (base-3 digit tuples).

For each \(K\), explicit matrix \(A\) of (1.1) is built over \(R\) (\(\ell_j\) polynomials formed and normalized by unit denominators). Its flattening over \(\mathbb Z/27\mathbb Z\) uses the \(5\times5\) multiplication matrices of each \(R\)-entry and is verified against \(AH\) on random \(H\).

| \(K\) | \(N\) | \(A\) over \(R\) | flat \(A\) over \(\mathbb Z/27\) | rank\(_k(A)\) | rank\(_k(A^{\mathsf T})\) | rank\(_{\mathbb F_3}\)(flat \(A\)) | \(\omega\) support mod 3 | \(\omega\) support mod 27 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 8 | \(5\times8\) | \(25\times40\) | 5 | 5 | 25 | 8/8 | 8/8 |
| 8 | 12 | \(9\times12\) | \(45\times60\) | 9 | 9 | 45 | 11/12 | 12/12 |
| 16 | 20 | \(17\times20\) | \(85\times100\) | 17 | 17 | 85 | 20/20 | 20/20 |

At \(K=8\), one lifted weight is zero mod \(3\) but nonzero mod \(27\): truncating weights mod \(p\) would drop an essential \(p\)-adic component (confirmed by the negative control below).

### 3.2 Toy postprocessing (substitution, branch factor, evaluation)

The toy postprocessing uses exact \(k\)-series: \(t(S)=-S+O(S^2)\) with deterministic higher coefficients in \(k\); branch factor from `eq:branch` with one column, \(D(S)=1+S\), \(e_0=1\), \(y=0\), \(Y^+(S)=1+S\), \(Y^-(S)=2+S^2\), so \(W(S)=D(S)(y-Y^-)/(Y^+-Y^-)\bmod S^{K+1}\) and \(\mu=D(1)^{-1}=2\) in \(\mathbb F_3\). Both \(D'=1\) and \(D'=2\) are tested. Direct series application \(h\mapsto \mu\,[S^0..S^K]\bigl(W(S)\,h(t(S))\bigr)\big|_{S=1}\) is verified equal to \(\gamma_{\rm base}\cdot h\); transpose identity \(\widetilde\gamma^{\mathsf T}AH=\omega^{\mathsf T}H\) is verified mod \(27\).

### 3.3 Random polynomials and actual cleared sums

* **Random valid polynomials.** For each \(K\), 12 polynomials (6 per \(D'\)): low coefficients \(c_r=9\cdot(\text{random }R)\) for \(r\le K\), higher coefficients random in \(R\) with \(c_{K+1}\) a unit (not divisible by \(3\) or \(9\)). Full Newton interpolation recovers the polynomial exactly; \(AH\) equals its low coefficients; ordinary division + postprocessing equals the transposed numerator division on **36/36** polynomials; **372** low coefficient equalities checked; high-degree coefficient not divisible by \(9\) in **36/36**.
* **Actual cleared-sum fixture (Example 6.2 / B3-1 style).** Enumerated \((v,w)\in[-8,8]^4\): tuple totals \(R=0:1\), \(R=2:24\), \(R=66:1152\); 25 residue labels; cleared weights \((3,-45,1)\); zero label counts \((a_0,a_2,a_{66})=(1,0,0)\), all 24 nonzero labels \((0,1,48)\); cleared sum \(3\) for every label; two levels \(D_{\rm w}=3\cdot3=9=3^2\), \(D'=1\). The B3-1 label-pair distribution \(P=d_{10}d_{11}+z\), \(E=z^2\) over 625 label pairs \(\times z\in\{-1,0,1\}\) gives 1875 terms / 25 distinct \((P,E)\), and direct series \(S_{\rm dir}=\sum \mathrm{count}\cdot U_0(t)^P t^E\bmod t^{K+1}\) with \(U_0=1+t+3Xt^2\) over \(\mathrm{GR}(27,5)\) is computed for \(K=4,8,16\). Low cleared coefficients \(9S_{\rm dir}\) are divisible by \(9\); their division and reduction mod \(3\) matches \(S_{\rm dir}\bmod3\). Because `eq:cleared` constrains only degrees \(\le K\), high coefficients in degrees \(K+1,\ldots,N-1\) are set with a unit at \(t^{K+1}\) (not divisible by \(9\)); this is a valid pipeline instance and stress-tests late division. (In the fully collapsed B3-1 positive-power polynomial every term carries a factor \(9\), so all coefficients there happen to be divisible by \(9\); the high-degree perturbation is what realizes the paper's Example 7.1 phenomenon.) Results for all \(K=4,8,16\): node values not divisible by \(9\): \(8/8,12/12,20/20\); not divisible by \(3\): \(8/8,12/12,20/20\); early node division by \(9\) fails \(8/8,12/12,20/20\); individual \(\omega_jH_j\) terms fail division by \(9\): \(8/8,12/12,20/20\); ordinary = transposed = direct post scalar.
* **High-degree non-divisible monomials.** \(P(t)=9+t^{K+1}\) over \(\mathrm{GR}(27,5)\), \(K=4,8,16\), \(N=K+4\): low coefficients \((9,0,\dots,0)\) divisible by \(9\), node values fail division by \(9\) at all \(N\) nodes, ordinary = transposed scalar. Over \(\mathbb Z/27\mathbb Z\), \(9+t^2\) at \(t=1\) gives \(10\); over \(\mathbb Z/9\mathbb Z\), Example 7.1's \(3+t^{K+1}\) at \(t=1\) gives \(4\).

### 3.4 Negative controls (all fail as expected)

| Control | Result |
|---|---|
| Early division at nodes / per-term division by \(9\) (actual fixture, all \(K\)) | nodes fail \(8/8,12/12,20/20\); terms fail \(8/8,12/12,20/20\) |
| Duplicate unit lifts inconsistent: \(5\cdot1+4\cdot1=9\) vs \(5\cdot1+4\cdot10=18\bmod27\) | quotients \(1\) vs \(2\bmod3\); both divisible by \(9\); consistent wrong lifts \(9\cdot10=9\bmod27\) give same quotient \(1\) |
| Inconsistent node lift \(+9\) at one node (\(K=4\), 4 polynomials) | fails/mismatches 4/4; consistent use of shifted node in both evaluation and weights agrees 4/4 |
| Weights reduced mod \(p\) before accumulation (3 valid polys per \(K\), \(K=4,8,16\)) | 9/9 mismatch/fail |
| Node values reduced mod \(p\) before accumulation | 9/9 mismatch/fail |
| Wrong \(D'\): omit \((D'\bmod3)^{-1}\) for \(D'=2\), 12 polys | mismatch 12/12 |
| Invalid low coeffs: \(c_0=3\) (not div 9), \(c_1\) chosen so \(\gamma^{\mathsf T}c\equiv0\pmod9\) | ordinary per-coefficient division fails while transposed scalar numerator divisibility passes in 3/3 \(K\)'s |
| Arbitrary random polynomials (12, low not forced div 9) | ordinary division undefined 12/12; transposed defined while ordinary undefined 0/12; when both defined outputs agree |

---

## 4. Density, rank, and support on a fixed node set (PROOF + TOY)

### 4.1 Rank

Over \(k\) (or \(R\)), \(A\) maps \(R^N\to R^{K+1}\); for distinct node residues it is surjective, so \(\operatorname{rank}A=K+1\) for \(N\ge K+1\) (and \(\operatorname{rank}A^{\mathsf T}=K+1\)). The flattened \(\mathbb Z/M_0\)-linear map has mod-\(p\) rank \(m(K+1)=5(K+1)\). The family of node-weight vectors obtained by varying the post-division covector \(\gamma\in k^{K+1}\) is \(\{\omega=A_k^{\mathsf T}\gamma\}\), an image of dimension \(K+1\) in \(k^N\). It is **not** a one-dimensional family: different branch factors, \(D'\), \(t(S)\), or low-coefficient tests give different node weight vectors.

### 4.2 Minimum support theorem

**Claim.** Let \(\lambda_0,\dots,\lambda_{N-1}\in R^\times\) have unit pairwise differences, \(N\ge K+1\). Any nonzero functional in the row space \(\{\gamma^{\mathsf T}A_k\}\) has support at least \(N-K\); this bound is attained.

**Proof.** Suppose \(\omega=A_k^{\mathsf T}\gamma\) is supported on \(S\subseteq\{0,\dots,N-1\}\), \(|S|=s\), with \(\gamma\ne0\). For any polynomial \(H\in R[t]\) of degree \(<N\) vanishing at all nodes in \(S\), write \(H=P_SQ\) with \(P_S(t)=\prod_{j\in S}(t-\lambda_j)\), \(\deg Q<N-s\). Then
\[
0=\sum_{j\notin S}\omega_jH(\lambda_j)=\sum_j\omega_jH(\lambda_j)=\gamma^{\mathsf T}\operatorname{low}(\widehat H)=\gamma^{\mathsf T}\operatorname{low}(H).
\]
Modulo \(t^{K+1}\), \(\operatorname{low}(H)\equiv (P_S\bmod t^{K+1})(Q\bmod t^{K+1})\). Since \(P_S(0)=(-1)^s\prod_{j\in S}\lambda_j\) is a unit, multiplication by \(P_S\) is an automorphism of \(R[t]/(t^{K+1})\), so as \(Q\) ranges over polynomials of degree \(<N-s\), the low parts \(\operatorname{low}(H)\) span a subspace of dimension \(\min(N-s,K+1)\). A nonzero \(\gamma\) can be orthogonal to it only if \(\min(N-s,K+1)<K+1\), i.e. \(N-s<K+1\), hence \(s\ge N-K\). Tightness: for any \(S\) of size \(N-K\), the complement \(T=S^c\) has size \(K\); the \(K\) linear conditions \(\gamma^{\mathsf T}\operatorname{low}(\ell_j)=0\) for \(j\in T\) on \(\gamma\in k^{K+1}\) have a nonzero solution, whose \(\omega=A_k^{\mathsf T}\gamma\) is supported in \(S\) and thus, by the lower bound, exactly on \(S\) (size \(N-K\)). \(\square\)

### 4.3 Toy observations and stopping rule

- Actual lifted \(\omega\) support mod \(27\): \(N=8,12,20\) (all entries nonzero); mod \(3\): \(8,11,20\).
- Random 100 covectors min support: \(7,11,19\ge N-K=4\); constructed tight support \(4/8,4/12,4/20=N-K\); \(\mathbb F_3\)-rational covectors for \(K=4\) (242 vectors) had min support \(6\ge4\).
- **Stopping rule:** no node-count claim is made. For arbitrary degree-\(<N\) polynomials, recovering the specified low-coefficient functional from fixed nodes requires at least \(N-K\) node values (and the actual \(\gamma\) gives dense support \(N\)). Only a specially constructed postprocessing functional achieves \(N-K\), not the paper's fixed branch functional, and even then savings are \(K\) nodes out of \(N\). C9-1's reduction of \(N\) (via positive shifts) is a separate, genuine interpoland-degree reduction.

---

## 5. Cost accounting

### 5.1 What stays unchanged

| Stage | Ordinary pipeline | Transposed functional | Change |
|---|---|---|---|
| Input-series construction \(U,U'\) / \(U^{P+s}\), series inversions | \(O(K)\) records per series; \(D_*\)-level series work (`lem:arrays`) | identical | **none** |
| Node evaluations \(H_j=\widehat H(\lambda_j)\) | \(N\) calls, each \(\le D_*Y^4 n^{d/2}\) short-record ops, one \(R\)-record returned | identical \(N\) calls and local work | **none** (node count \(N\) unchanged) |
| Lifted precision | \(M_0=p^{e+1}\), \(H_j\in R\) | identical for \(H_j,\omega_j\), accumulator; \(p^e\)-division late | **none** (full \(R\)-record per weight) |
| Post-map \(t(S),W_\epsilon(S),\mu\) | \(T,M_W\) \(k\)-linear; \(O(K^2)\) apply after precomputing \(T\); \(O(K^3)\) naive to build \(T\) (amortized over groups/branches) | identical; folded into \(\gamma\) once per branch/group | **none** (both fold into \(\gamma\)) |

### 5.2 Weight generation vs post-node work

From (2.6), generating \(\omega\) requires:
1. \(P_{\rm low}(t)=\prod(t-\lambda_j)\bmod t^{K+1}\): \(O(NK)\) ring multiplications (incremental linear factors) or truncated product tree;
2. barycentric denominators \(w_j=1/P'(\lambda_j)\): build \(P(t)\) by product tree and multipoint-evaluate \(P'\), \(O(M(N)\log N)\) ring operations, or naive \(O(N^2)\) for \(P\) plus \(O(N^2)\) Horner evaluations; batch inversion of \(N\) units costs \(O(N)\) ring multiplications plus one inversion (or \(N\) inversions in \(R\));
3. correlation \(c_m=\sum_{i=0}^{K-m}p_i\widetilde\gamma_{i+m}\): \(O(K^2)\) ring multiplications;
4. evaluate \(g(u_j)\) (degree \(K+1\)) at \(N\) points: naive \(O(NK)\) ring operations, or multipoint evaluation \(O(M(N)\log N)\);
5. multiply by \(w_j\) and (optionally streamed) by \(H_j\): \(O(N)\) ring multiplications.

So naive generation is about \(N(N+1)/2+N^2+3N+K(K+1)/2+N(K+1)+N\) ring multiplications plus \(O(N)\) additions; fast generation is \(O(M(N)\log N+K^2)\) ring operations. Post-node accumulation is only \(N\) ring multiplications + \(N\) additions into **one** \(R\)-element.

Toy model counts (ring multiplications, same nodes \(N=K+4\)):

| \(K\) | \(N\) | paper Lagrange \(\sim N^2(N-1)/2\) | direct low-only \(\sim(3K+2)N+K^2\) | transposed gen \(\sim N^2+NK+K^2/2\) | transposed accumulation \(N\) |
|---:|---:|---:|---:|---:|---:|
| 4 | 8 | 224 | 128 | 182 | 8 |
| 8 | 12 | 792 | 376 | 414 | 12 |
| 16 | 20 | 3800 | 1256 | 1166 | 20 |

(For these tiny \(N\), naive transposed generation exceeds direct low-only accumulation; in the paper's regime \(N\gg K\), the \(N^2\) barycentric terms dominate both naive and direct methods, and fast product-tree generation is needed to avoid \(O(N^2)\).)

### 5.3 Comparison with the two baselines

1. **Paper's ordinary Lagrange interpolation \(O(N^3)\) ring ops, \(O(N)\) records.** Transposition replaces the interpolation stage by \(O(N)\) accumulation after weight generation (\(O(N^2+NK+K^2)\) naive or \(O(M(N)\log N+K^2)\) fast), strictly below \(O(N^3)\) for large \(N\). It eliminates materializing \(\widehat H\) and its \(N\) coefficient records. This is the real saving highlighted by C11-08.
2. **Direct low-only barycentric recovery (no full interpolant, no transposition).** Compute \(P_{\rm low}\) once (\(O(NK)\)), barycentric \(w_j\) once, then for each node use the recurrence for \(Q_j\bmod t^{K+1}\) (cost \(O(K)\) per node) and accumulate the \(K+1\) coefficients \(c_r=\sum_j H_jw_j[t^r]Q_j\) (cost \(O(K)\) per node), total \(\sim(3K+2)N+K^2\) ring multiplications, accumulator \(K+1\), zero \(N\)-coefficient interpolant. This already captures most of the "no materialization" benefit **without** transposition. Transposition's marginal gain over it: accumulator shrinks \(K+1\to1\), and per-node work drops from \(\sim 2K\) to \(O(1)\) ring multiplications plus the weight evaluation (which itself is \(O(K)\) per node unless multipoint-evaluated) — a constant-factor rearrangement, not an asymptotic reduction in \(N\).
3. **Efficient product-tree interpolation \(O(M(N)\log N)\).** Fast weight generation already pays the same product-tree/multipoint-evaluation cost; after that, interpolation and transposed dot product both cost \(O(M(N)\log N)\) vs \(O(N)\) after the tree. The dominant \(O(M(N)\log N)\) remains, so only a constant-factor/rearrangement improvement (no \(N\)-exponent improvement beyond replacing \(O(N^3)\) naive Lagrange, which product trees also replace).

### 5.4 Storage, streaming, and reuse

- **Ordinary paper pipeline:** stores \(N\) node values, \(N\) interpolant coefficients, and \(K+1\) low/accumulator records \(\approx 2N+K+1\) \(R\)-records (plus input series).
- **Direct low-only:** stores barycentric weights/denominators \(N\) + accumulator \(K+1\) \(\approx N+K+1\) records.
- **Transposed:** if weights are stored, \(N\) weights (or denominators) + \(1\) accumulator \(\approx N+1\) records; node values need not be stored at all (each \(H_j\) is multiplied into the accumulator immediately). If weights are instead recomputed/streamed on the fly from stored \(P\)/denominators, the denominator source still occupies \(O(N)\) records and on-the-fly Horner evaluation adds \(O(NK)\) per group; recomputing denominators per node from scratch costs \(O(N^2)\) extra ring ops to keep \(O(K)\) working memory. Either way peak storage remains \(O(N+K)\) records, so the paper's \(D_*(K+N)\)-bit bound is unchanged in order; the constant factor improves (~\(2N\to N\), and accumulator \(K\to1\)).
- **Reuse caveat.** Node-dependent pieces (\(P_{\rm low}\), \(P'(\lambda_j)\), \(w_j\), nodes) depend only on the node set and can be cached across groups/branches with the same \(N\)/nodes. But \(\omega_j=w_jg_\gamma(u_j)\) depends on \(\gamma\), i.e. on the branch factor \(W_\epsilon\), \(D'\), and \(\mu\), which vary by branch/group. Thus per-group generation of \(g\) (naive \(O(NK)\) or fast multipoint \(O(M(N)\log N)\)) is unavoidable unless many groups share the exact same branch data; this generation cost is comparable to or larger than the \(O(N)\) accumulation it saves, so **generation/storage can offset the saving**. The toy table shows e.g. \(K=16,N=20\): direct-low \(1256\) vs transposed generation \(1166+20\) — essentially a wash; savings appear relative to the paper's \(3800\) Lagrange count, or via accumulator/memory reduction, not as a new asymptotic order.

### 5.5 Lifted precision and final verification

- Weights, denominators, \(P\), and the accumulator must be computed in \(R\bmod p^{e+1}\). Each \(R\)-operation costs \(O(m\log(2M_0))\le D_*\) bit operations; inversions in \(R\) use the Hensel/geometric lift \(b\sum_{j=0}^e(1-ab)^j\) (cost \(O(e)\) ring multiplications, or batch inversion across nodes), still absorbed in \(D_*\). Reducing weights or node values mod \(p\) loses the quotient digit and fails (9/9 negative controls each).
- **Verification cost.** Ordinary recovery checks that each of the \(K+1\) low coefficients is divisible by \(p^e\) (and can retain the full coefficient vector for debugging). The transposed scalar checks divisibility of only one \(R\)-element (its \(m\) coordinates). For valid pipeline inputs both are exact by the theorem. But on malformed inputs the single scalar test is weaker: our constructed invalid polynomials pass transposed numerator divisibility in 3/3 \(K\)'s while individual low coefficients are not divisible by \(p^e\). Thus if one needs to certify implementation/lift correctness rather than trust the pipeline identity, a scalar divisibility check is insufficient; one should either verify the local sums or run the ordinary per-coefficient check on a spot-check group (cost of one additional interpolation). For a proof-level algorithm the identity suffices and this verification cost is \(O(m)\) bit operations.

### 5.6 Global clock and leading constant

The paper's long-array bound is \(D_*(K^4+NK+N^3+K+N)\le D_*Y^8\); transposed weight generation replaces \(N^3\) by \(N^2+NK+K^2\) (naive) or \(O(M(N)\log N+K^2)\) (fast), still at most \(D_*Y^8\), and the leading clock terms come from the \(N\le D_*Y^2\) node calls \(D_*Y^6n^{d/2}\) and outer scans \(D_*Y^{10}\), both unchanged. Therefore:
- no change to \(\max\{10/\alpha,6/\alpha+\alpha/2\}\) or \(\alpha=\sqrt{12}\);
- no change to \(N\), \(W\), auxiliary-prime/CRT bounds, or node-call count;
- **no \(O(n^{1/3})\), polynomial-time, or practical ECDLP improvement is claimed**; any gain is a hidden \(D_*\)-level constant-factor/rearrangement for the post-node interpolation stage, conditional on caching/streaming analysis.

---

## 6. Gaps and limits of this toy

- The toy implements the exact linear algebra and exact division of the §7/§8/§10 pipeline, but not the full Tate series \(t(S)\), full branch-factor construction from an elliptic curve, elliptic nets, §8 Gaussian-sum evaluation, or paper-scale groups. \(t(S)\) and \(W_\epsilon(S)\) are explicit \(k\)-series satisfying the paper's structural properties (\(t(0)=0,t'(0)\ne0\), fixed branch factor from `eq:branch`); the cleared-sum fixture uses the actual C9-1 Example 6.2 weights and B3-1 \((P,E)\) distribution over \(\mathrm{GR}(27,5)\).
- The high-degree coefficients in the fixture are chosen nondivisible by \(9\) in degrees \(>K\) because `eq:cleared` constrains only low degrees; the collapsed B3-1 positive-power polynomial itself has all coefficients carrying a factor \(9\). Thus the fixture tests the general valid pipeline situation, not a literal full paper group with non-collapsed redundant-digit exponents.
- Product-tree interpolation is only cost-modelled, not benchmarked at paper scale; the toy sizes \(N=8,12,20\) are too small for asymptotic timing. The support theorem is proved for any \(N\ge K+1\) with unit node differences; toy support checks are small instances.
- No Lean/formal verification was performed. This note verifies local algebra and provides exact toy checks; it does not certify Zhang's Theorem 1.2 or any full implementation.

---

## 7. Reproduction

```powershell
python c11_final_functional_toy.py > c11_final_functional_output.txt 2>&1
```

Saved run: **391 passed, 0 failed**, runtime **0.842 s** (deterministic seed 20261216; no external libraries). All three deliverables are in ``; no existing project files were modified.
