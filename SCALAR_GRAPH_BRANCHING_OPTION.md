# Weighted read-once branching representations of the scalar graph: exact cut-rank toys

**Task:** fifth advisory (`CODEX_NEXT_IDEAS_5.md`) Priority 1, Sec.3 and Sec.8, and the frontier status through `RESEARCH_LOG.md` Sec.165.
**Deliverables (new files only):**
- `SCALAR_GRAPH_BRANCHING_OPTION.md` (this report)
- `scalar_graph_branching_toy.py`
- `scalar_graph_branching_output.txt`

**Scope / non-claim:** all matrices below are exact finite-field diagnostics built from the fully enumerated toy orbit. They are **not** an ECDLP algorithm and establish **no** \(O(n^{1/3})\), sublinear, subpower, or cryptographic-scale claim. Construction from the full graph costs \(\Omega(n)\), which already disqualifies the diagnostic matrices from the cube-root budget.

**Bottom line:** on T101 and T211, exhaustive balanced-cut scans over \(\mathbb F_2,\mathbb F_3,\mathbb F_{101}\) give minimum balanced-cut ranks **46** and **92** respectively, matching the Codex preliminary deterministic distinct-nonempty-row minima 46/92. The exact complete-ordering subset-DP optima are **54** (T101) and **113** (T211), versus deterministic row-support DP optima 54 and 114. Random-permutation optimum for seed 163 is **54** (T101) and **114** (T211), so the elliptic toys have **no disadvantage** relative to the random control. Alternative elementary public encodings and two generator changes do not lower the minimum below **45** (T101, generator \(3G\)) or **92** (T211), far above \(n^{1/6}=2.18/2.47\) and \(n^{1/3}=4.75/6.10\). Tested positive controls are detected by the same diagnostics. The pre-registered stopping conditions are met for the tested model; close it for these fixtures/fields/encodings. No \(O(n^{1/3})\) claim.

---

## 1. Formal model

### 1.1 Fixtures and public encoding

Primary prime-order fixtures (from `CODEX_NEXT_IDEAS_5.md` and the workspace):

| Fixture | \(p\) | \(a\) | \(b_{\rm curve}\) | \(n\) | \(G\) | \(b=\lceil\log_2 n\rceil\) | \(m\) bits |
|---|---:|---:|---:|---:|---|---:|---:|
| T101 | 101 | 59 | 6 | 107 | \((78,4)\) | 7 | 15 |
| T211 | 211 | 166 | 158 | 227 | \((155,121)\) | 8 | 17 |
| E11_13 | 11 | 1 | 6 | 13 | \((2,4)\) | 4 | 9 |
| E17_11 | 17 | 2 | 6 | 11 | \((1,3)\) | 4 (\(x\)-bits 5) | 10 |
| E23_31 | 23 | 19 | 9 | 31 | \((0,20)\) | 5 | 11 |

For each fixture \(E/\mathbb F_p: y^2=x^3+ax+b\), \(\langle G\rangle= \mathbb Z/n\mathbb Z\) (prime \(n\)), the script verifies \(nG=O\), all points are distinct and on \(E\), and counts all affine points to check \(\#E(\mathbb F_p)=n\).

**Primary compressed encoding \(e\).** Write scalar \(s\in\{0,\dots,n-1\}\) in \(b\) LSB-first bits \(s_0,\dots,s_{b-1}\). For a finite point \(P=(x,y)\):
\[
e(P) = \bigl(s_0,\dots,s_{b-1};\ x_0,\dots,x_{b-1};\ \sigma\bigr),
\qquad
\sigma = y \bmod 2 \in \{0,1\},
\]
where \(x=\sum_i x_i2^i\). For \(P=O\) (which is \([0]G\)), use the reserved sentinel \(x=p\) (which fits in \(b\) bits for T101/T211 because \(p<n<2^b\)) and \(\sigma=0\). Since \(p\) is odd, \(y\) and \(-y=p-y\) have opposite parity; hence \(x,\sigma\) uniquely recover \(y\), and the scalar bits uniquely identify \(s\in[0,n-1]\). Thus \(e\) is an injective public map on the \(n\) orbit points. For T101/T211, \(m=2b+1\) variable bits: scalar block, \(x\)-block, one sign/parity bit. (For E17_11, \(x\)-bits are 5 since \(p=17\) does not fit in 4 bits.)

**Joint graph function.**
\[
F_G(s,z) = \begin{cases}
1, & 0\le s<n,\ z=e([s]G),\\
0, & \text{otherwise}.
\end{cases}
\]
Equivalently on \(m=2b+1\) bits, \(F_G(u_1,\dots,u_m)=1\) on exactly \(n\) of the \(2^m\) inputs (one per scalar). The script builds `codes` \(=\{\,e([s]G):0\le s<n\,\}\subset\{0,1\}^m\), verifies `len(set(codes))==n`, and all cut matrices are built from these codes.

Alternative elementary public point encodings tested in Sec.5:
- `lesser`: same \(m=2b+1\), sign \(\sigma=1\) iff \(y>p/2\) (canonical smaller root convention instead of parity);
- `flag`: same coordinate but an extra explicit infinity flag bit, \(m=2b+2\);
- `sentinel_p1`: primary layout but infinity sentinel \(x=p+1\), \(m=2b+1\);
- `uncompressed`: \((s,x,y)\) with \(x=y=p\) sentinel for infinity, \(m=3b\).

### 1.2 Communication matrix and cut rank

For a variable partition \(A\sqcup A^c=[m]\), let \(u\in\{0,1\}^{|A|}\), \(v\in\{0,1\}^{|A^c|}\). The communication matrix is
\[
H_A(u,v)=F_G(u\Vert v)\in\{0,1\}.
\]
It has exactly \(n\) ones, at most one in each full cell. Over a finite field \(\mathbb F_\ell\) (\(\ell\in\{2,3,101\}\) here), define
\[
r_\ell(A)=\operatorname{rank}_{\mathbb F_\ell}H_A,
\qquad
R_t^{(\ell)}=\min_{|A|=t}r_\ell(A).
\]
Also define the deterministic residual-support count \(d(A)\): the number of **distinct nonzero row vectors** of \(H_A\) (residual functions on \(A^c\) that are not identically zero). The number of nonzero row indices is also recorded; \(d(A)\le\#\text{nonzero rows}\). At a balanced cut of the primary toys there is at least one all-zero row, so full deterministic width including the zero sink is \(d(A)+1\); following Codex we report nonempty supports \(d(A)\) (46/92 regression convention).

### 1.3 Weighted read-once branching programs and the cut-rank lower bound

A width-\(W\) weighted read-once branching program over \(\mathbb F_\ell\), for a variable ordering \(u_1,\dots,u_m\), represents
\[
F_G(u_1,\dots,u_m)=a^\top M_1(u_1)M_2(u_2)\cdots M_m(u_m)c,
\qquad M_i(0),M_i(1)\in\mathbb F_\ell^{W\times W},
\]
with \(a,c\in\mathbb F_\ell^W\). At any prefix cut \(A=\{u_1,\dots,u_t\}\), let \(A^c=\{u_{t+1},\dots,u_m\}\). Define row vectors \(U(u)=a^\top\prod_{i=1}^tM_i(u_i)\in\mathbb F_\ell^{1\times W}\) and column vectors \(V(v)=\prod_{i=t+1}^mM_i(v_i)c\in\mathbb F_\ell^{W\times1}\). Then
\[
H_A(u,v)=U(u)\,V(v),
\]
so \(H_A=UV^\top\) has rank at most \(W\) over \(\mathbb F_\ell\). Therefore every ordering satisfies
\[
W \ge \max_{t=0,\dots,m}\operatorname{rank}_{\mathbb F_\ell}H_{A_t}
   \ge \max_{t=0,\dots,m}R_t^{(\ell)}.
\]
Choosing specifically the balanced size \(t=\lfloor m/2\rfloor\) gives the ordering-independent bound
\[
W\ge R_{\lfloor m/2\rfloor}^{(\ell)}
   =\min_{|A|=\lfloor m/2\rfloor}\operatorname{rank}_{\mathbb F_\ell}H_A.
\]
For \(\ell=2\) this lower-bounds any representation over \(\mathbb F_2\); for \(\ell=3,101\) similarly. The three fields can differ on individual cuts (observed: 7 T211 primary cuts and 70 low-rank-control cuts), so the script reports exact per-field ranks and minima.

### 1.4 Exact complete-ordering optimization (subset DP)

For any scalar cut functional \(r(A)\) (either \(r_\ell(A)\) or \(d(A)\)), the exact minimum over all \(m!\) complete variable orderings of the maximum cut value is computed by subset DP:
\[
D(\varnothing)=r(\varnothing)=1,\qquad
D(S)=\max\!\Bigl(r(S),\ \min_{i\in S}D(S\setminus\{i\})\Bigr).
\]
Proof: the last variable of an ordering of \(S\) is some \(i\in S\); preceding cuts form an ordering of \(S\setminus\{i\}\), and the final cut is \(S\). The script reconstructs an optimal ordering, verifies its actual maximum along prefixes equals \(D([m])\), and checks the recurrence against brute-force enumeration of all \(5!=120\) orderings for a random synthetic \(m=5\) functional. For primary odd \(m=2b+1\), computing all \(2^{m-1}\) canonical complementary cut pairs is sufficient because \(H_{A^c}=H_A^\top\), and distinct row supports of \(H_A^c\) equal distinct column supports of \(H_A\). T101 has \(2^{15}=32768\) subsets; T211 has \(2^{17}=131072\) subsets; both were run **exactly**, not partially.

### 1.5 Inversion mechanism: prefix counts and \(b\) adaptive queries

The ideal use of a weighted read-once representation (what the cut-rank lower bound is testing) is:

1. Given public target \(Q=[k]G\), fix every coordinate variable to the bits of \(q=e(Q)\). A coordinate factor at variable \(i\) becomes \(M_i(q_i)\).
2. For a scalar prefix \(P=(\text{first }t\text{ scalar bits pinned to }b_1,\dots,b_t)\), pin those scalar factors to \(M_i(b_i)\).
3. For every remaining unpinned scalar variable \(i\), sum over its two values:
   \[
   M_i(0)+M_i(1)
   \]
   over \(\mathbb F_\ell\). (Coordinate bits are all pinned to \(q\); no other variables remain.)
4. Contract
   \[
   c(P)=a^\top\Bigl(\prod \text{pinned/unpinned modified factors}\Bigr)c
   \in\mathbb F_\ell.
   \]
   By multilinearity this equals
   \[
   c(P)=\sum_{\substack{s\in\{0,1\}^b\\ s\text{ consistent with }P}}
        F_G(s,e(Q)) \pmod{\ell}.
   \]
5. Since \(F_G(s,e(Q))=1\) iff \(0\le s<n\) and \([s]G=Q\), there is exactly one solution \(s=k\) in \([0,n-1]\), so the summed count is either \(0\) or \(1\) (as an integer and in \(\mathbb F_\ell\), including \(\ell=2\)). Thus \(c(P)=1\) iff \(P\) is a prefix of the binary expansion of \(k\).
6. Recover \(k\) with at most \(b\) adaptive prefix queries: at each next scalar bit, query the prefix extended by \(0\); if \(c(P0)=1\) take bit \(0\), else take bit \(1\) (uniqueness ensures \(c(P1)=1\)).

This explains why an algebraically weight-\(W\) representation would compress an extremely dense inverse relation into \(b\) contraction queries. It also shows the required model is genuinely weighted: coefficients can cancel linearly, unlike deterministic residual functions. It does **not** provide a public construction; in this toy study every \(H_A\) was built from the enumerated orbit.

### 1.6 Cost accounting, target scales, pre-registered stopping conditions

From Codex Priority 1 / Sec.3:
\[
T_{\rm total}=C_{\rm discover}+C_{\rm construct}+O(b^2 W^2),\qquad
M=O(bW^2)
\]
for dense width-\(W\) matrices, hence the dense target is
\[
W\le n^{1/6+o(1)}.
\]
With total \(L\) nonzero matrix entries, sparse evaluation costs \(O(bL)\), requiring
\[
L\le B^{1+o(1)},\qquad B=n^{1/3}.
\]
Construction from an enumerated orbit costs \(\Omega(n)\gg B\) and is explicitly disqualified; successful matrices would need a direct public derivation from elliptic arithmetic.

**Pre-registered stopping conditions (Sec.8 / Priority 1).** Close the tested model if:
1. Every balanced cut has rank above the affordable width with consistent scaling.
2. There is no material advantage over random-permutation/permutation controls (including no advantage over generator changes / alternative encodings).
3. No viable sparse realization exists (and construction from the full graph costs \(\Omega(n)\)).
4. Only full-graph factorization produces the candidate matrices / any apparent benefit depends on knowing \(k\).

All four are triggered by the exact results below for the tested fields/fixtures/encodings. No \(O(n^{1/3})\) or sublinear claim is made.

---

## 2. Exact computation method and checks

For each cut \(A\), the script builds the sparse bipartite graph of nonzero entries of \(H_A\) (rows \(=\) observed \(A\)-projections, columns \(=\) observed \(A^c\)-projections; \(n\) edges, no duplicate cell). It computes:

- `rows_sup`: number of distinct nonzero row support vectors (deterministic nonempty residual count \(d(A)\));
- `rows_nz` and `cols_sup`: number of nonzero rows and distinct nonzero column supports;
- exact ranks over \(\mathbb F_2,\mathbb F_3,\mathbb F_{101}\);
- **exact** maximum triangular-minor size (equivalently maximum uniquely restricted matching size): leaf degree-0/1 stripping gives pivots valid over every field and triangular minors; the residual core (tiny on primary fixtures: max 8 edges for T101, 16 for T211) is solved by exact DP/DFS;
- a **certified greedy induced-matching lower bound** (three deterministic edge orders; labelled `greedy LB`; maximum induced matching exact is not computed for every cut). Leaf edges of the rank-elimination process are not automatically an induced matching; the code does not use that invalid shortcut.

**Self-checks in the script/output:**
- leaf-stripping/core ranks match direct dense Gaussian over \(\mathbb F_2,\mathbb F_3,\mathbb F_{101}\) on 80/80 random sparse bipartite matrices;
- subset-DP recurrence matches all \(5!=120\) orderings on a synthetic \(m=5\) functional;
- regression: primary balanced `rows_sup` minima are 46/92 and random seed-163 `rows_sup` minima are 54/114, exactly matching the preliminary Codex values;
- runtime: `python scalar_graph_branching_toy.py`, internal runtime **93.37 s** (8 worker processes; deterministic seeds; output saved in `scalar_graph_branching_output.txt`).

---

## 3. Exact results on T101 and T211

### 3.1 Primary encoding, exhaustive balanced cuts

| Fixture | balanced cuts | min rank (F2/F3/F101) | min rows_sup | minimizing \(A\) composition | max rank | avg rank |
|---|---:|---:|---:|---|---:|---:|
| T101 | 6,435 | **46 / 46 / 46** | **46** | (s=1,x=6,sign=0), bits (2,7,8,10,11,12,13) | 107 | 68.486 |
| T211 | 24,310 | **92 / 92 / 92** | **92** | (s=2,x=6,sign=0), bits (2,5,8,10,12,13,14,15) | 227 | 140.450 |

Additional primary-scan numbers:
- T101: rows_sup max 107, avg 69.120, p10/p50/p90 = 64/69/74; nonzero rows avg 73.095; exact triangular-minor min **46** (avg 68.486); greedy induced-matching LB min **42** (avg 60.922); nonempty cores 46 cuts, max core 8 edges; field-dependent rank cuts 0.
- T211: rows_sup max 227, avg 141.961, p10/p50/p90 = 134/142/150; nonzero rows avg 150.000; exact triangular-minor min **92** (avg 140.450); greedy induced-matching LB min **80** (avg 122.742); nonempty cores 424 cuts, max core 16 edges; field-dependent rank cuts **7** (F2 one less than F3=F101; examples (s=4,x=3,sign=1):144/145/145, (s=4,x=3,sign=1):148/149/149, etc.).

**Deterministic versus algebraic rank distinction is real on individual cuts, but not at the minimum:**
- T101: rank \(< d(A)\) on **2,730 / 6,435** balanced cuts (same count for F2/F3/F101); e.g. the weighted rank can be much below distinct nonempty row supports on interior cuts.
- T211: rank \(< d(A)\) on **17,390 / 24,310** (F2) and **17,389 / 24,310** (F3/F101); interior cuts also have field-dependent rank drops on 7 cuts.
- Nevertheless, the minimum over balanced cuts is attained at a cut where all fields give rank = rows_sup = 46 (T101) or 92 (T211); the global balanced minima do not improve over the preliminary deterministic minima. (At both minimizers the core is empty: leaf count = rank = tri = 46/92; the greedy induced-matching value is 43 at the T101 minimizer and 80 at the T211 minimizer, while the global greedy minima over all balanced cuts are 42/80 at other cuts.)

**Scaling versus targets:**
- T101: \(W_{\min}=46=n^{0.819}\), \(21.11\times n^{1/6}\) (2.179), \(9.69\times n^{1/3}\) (4.747).
- T211: \(W_{\min}=92=n^{0.834}\), \(37.25\times n^{1/6}\) (2.470), \(15.08\times n^{1/3}\) (6.100).

### 3.2 Complete-ordering subset DP (exact, all subsets)

| Fixture | \(m\) | subsets | DP max rows_sup | DP max rank F2/F3/F101 | balanced min rank | optimal rank order (one) |
|---|---:|---:|---:|---:|---:|---|
| E11_13 | 9 | 512 | 7 | 7/7/7 | — | [7,6,4,3,2,8,5,1,0] |
| E17_11 | 10 | 1,024 | 6 | 6/6/6 | — | [5,4,2,6,3,9,8,7,1,0] |
| E23_31 | 11 | 2,048 | 14 | 13/13/13 | — | [10,9,6,2,7,8,1,5,4,3,0] |
| T101 | 15 | 32,768 | **54** | **54/54/54** | 46 | [13,12,10,7,2,8,11,9,6,14,5,4,3,1,0] |
| T211 | 17 | 131,072 | **114** | **113/113/113** | 92 | [15,14,13,12,2,9,11,8,5,10,16,7,6,4,3,1,0] |

Observations:
- The ordering-independent balanced-cut bound (46/92) is weaker than the exact complete-ordering optimum (54/113): a favourable balanced cut cannot necessarily sit inside a favourable complete ordering. The gap is 8 for T101 and 21 for T211 (weighted).
- On T211 the optimal weighted ordering gains exactly 1 over the deterministic nonempty-row-support optimum (113 vs 114); on T101 both are 54. So even exact ordering optimization shows no substantial weighted advantage.
- For the fixed public orderings (profiles over all \(t\), all field ranks equal to row counts on primary): T101 `block_LSB`/`block_MSB` max rank 107, `interleave_LSB` 76, `interleave_MSB` 66 (balanced cut 64), `bit_reversal_interleave` 70 (balanced 68), `reverse_all` 107; T211 block orderings 227, `interleave_LSB` 146 (balanced prefix rows150/rank146), `interleave_MSB` 155 (balanced 132), `bit_reversal_interleave` 134 (balanced 133), `reverse_all` 227. Block orderings put all scalar bits in the balanced prefix, where every scalar row is forced and rank = \(n\); interleavings reduce width but still remain far above \(n^{1/6}\).

---

## 4. Controls

### 4.1 Random point-label permutations (exhaustive balanced scans)

| Fixture/seed | min rank (F2/F3/F101) | min rows_sup | max/avg rank | fielddiff cuts |
|---|---:|---:|---:|---:|
| T101 seed163 | **54 / 54 / 54** | **54** | 107 / 68.827 | 2 |
| T101 seed164 | 54 / 54 / 54 | 54 | 107 / 69.035 | 1 |
| T101 seed165 | 54 / 54 / 54 | 54 | 107 / 68.315 | 2 |
| T211 seed163 | **114 / 114 / 114** | **114** | 227 / 141.405 | 14 |
| T211 seed164 | 114 / 114 / 114 | 114 | 227 / 141.181 | 15 |

Seed 163 reproduces the Codex preliminary random-control minima 54/114 exactly. The elliptic T101/T211 minima (46/92) are **smaller** than the random labels (54/114), i.e. the toys have no width advantage over the random permutation control by this measure. The random permutation permutes the \(n\) valid coordinate codewords among scalar values (including infinity), preserving the valid codeword set.

### 4.2 Generator replacement \(G'=[c]G\) (exhaustive balanced scans)

| Fixture/generator | min rank all fields | min rows_sup | max/avg rank | fielddiff |
|---|---:|---:|---:|---:|
| T101, \(2G\) | 46 | 46 | 107 / 68.046 | 2 |
| T101, \(3G\) | **45** | **45** | 107 / 69.992 | 2 |
| T211, \(2G\) | 94 | 94 | 227 / 140.971 | 13 |
| T211, \(3G\) | 96 | 96 | 227 / 142.405 | 8 |

Generator replacement changes the point assignment by \(s\mapsto cs\bmod n\) (not a variable permutation) and shifts the minimum slightly (T101 drops 1 to 45; T211 rises to 94/96), still nowhere near affordable width. Global tested minimum across primary/alternatives/generators is **45** (T101 \(3G\)), \(=n^{0.815}\), \(20.65\times n^{1/6}\).

### 4.3 Planted positive controls

1. **Bounded-state arithmetic transducer:** synthetic 15-bit relation \(z=(s+1)\bmod 256\) for \(s=0,\dots,127\) (128 ones; scalar 7 bits, coordinate 8 bits = \(x\)-bits 7 + sign bit 1). Exhaustive balanced scan (6,435 cuts): min rank over F2/F3/F101 = **2**, min rows_sup = **2**, average rank 26.258. Under the matching LSB interleaved ordering the width profile is `rows_sup=[1,2,2,3,2,3,2,3,2,3,2,3,2,3,2,1]`, max rows_sup **3**, max rank F2/F3/F101 **3**. The diagnostic detects the compact carry transducer.

2. **Weighted dependent-row control:** synthetic 15-bit relation (n=107 ones, **not elliptic and not a functional graph**) whose rows at the planted cut \(A=\{0,\dots,6\}\) are unions of 8 unit basis columns: 8 singletons + 28 pairs + 14 triples (106 ones) + one duplicate singleton (1) = 107 ones. At the planted cut: 51 nonzero rows, **50 distinct nonempty row supports**, exact ranks **F2/F3/F101 = 8/8/8**, greedy induced matching LB 8. Exhaustive balanced scan (6,435 cuts) has min rank **2** (at a different cut), max rank 16, rank \(< d(A)\) on **2,490** cuts (F2; 2,450 for F3/F101), 70 field-dependent cuts, max rows_sup 50. This confirms the rank diagnostic detects linear dependence of many distinct residual rows; the planted cut has weighted rank 8 while deterministic row support width is 50.

3. **Random width-8 F2 read-once ABP:** synthetic 15-bit function \(F(u)=a^\top M_0(u_0)\cdots M_{14}(u_{14})c\) with random F2 matrices (seed 2026), evaluated at the planted split after 7 variables: H weight 15,463 ones, **77 distinct nonempty rows** (> W), exact F2 rank **8** (\(\le W=8\)), distinct prefix states \(L(u)\): 77 nonzero / 78 total. This also demonstrates many distinct dependent rows under a genuine compact weighted representation.

---

## 5. Alternative elementary public point encodings

All compressed alternatives with \(m=2b+1\) or \(2b+2\) were exhaustively scanned over all balanced partitions (canonical subsets for even \(m\)); uncompressed small controls were exhaustive; uncompressed T101/T211 are explicitly **partial/sampled** (2,000 deterministic random balanced cuts each, since full counts would be \(C(21,10)=352,716\) and \(C(23,11)=1,352,078\)). Output labels those two rows `SAMPLE ONLY/PARTIAL`; sampled minima are upper bounds on the exact minimum.

| Fixture / encoding | \(m\) | cuts | min rank F2/F3/F101 | min rows_sup | min tri exact | min ind greedy LB | fielddiff |
|---|---:|---:|---:|---:|---:|---:|---:|
| T101 primary | 15 | 6,435 | 46 / 46 / 46 | 46 | 46 | 42 | 0 |
| T101 lesser-root sign | 15 | 6,435 | 46 / 46 / 46 | 46 | 46 | 39 | 0 |
| T101 explicit inf flag | 16 | 6,435 | 47 / 47 / 47 | 54 | 47 | 42 | 0 |
| T101 sentinel \(p+1\) | 15 | 6,435 | 47 / 47 / 47 | 47 | 47 | 42 | 0 |
| T101 uncompressed \((s,x,y)\) | 21 | 2,000 sample | 87 / 87 / 87 | 87 | 87 | 86 | 0 |
| T211 primary | 17 | 24,310 | 92 / 92 / 92 | 92 | 92 | 80 | 7 |
| T211 lesser-root sign | 17 | 24,310 | 92 / 92 / 92 | 92 | 92 | 83 | 15 |
| T211 explicit inf flag | 18 | 24,310 | 92 / 92 / 92 | 112 | 92 | 80 | 6 |
| T211 sentinel \(p+1\) | 17 | 24,310 | 92 / 92 / 92 | 92 | 92 | 80 | 6 |
| T211 uncompressed \((s,x,y)\) | 24 | 2,000 sample | 198 / 198 / 198 | 198 | 198 | 198 | 0 |
| E11_13 primary / uncompressed | 9 / 12 | all | 7/7/7 / 7/7/7 | 7 / 8 | 7 / 7 | — | 0 / 0 |
| E17_11 primary / uncompressed | 10 / 14 | all | 6/6/6 / 6/6/6 | 6 / 6 | 6 / 6 | — | 0 / 0 |
| E23_31 primary / uncompressed | 11 / 15 | all | 13/13/13 / 19/19/19 | 14 / 19 | 13 / 19 | — | 0 / 0 |

(For E11/E17/E23 primary DP values in Sec.3.2; their balanced minima are in `scalar_graph_branching_output.txt`.) Observations:
- No alternative elementary encoding lowers the balanced minimum near \(n^{1/6}\) or sublinear. The best values remain 45/46 for T101 and 92 for T211 (except the sampled uncompressed encodings which are much larger, 87/198).
- The explicit infinity flag on T211 raises the deterministic rows_sup minimum from 92 to 112 while the algebraic rank minimum stays 92 at another cut, illustrating again that algebraic rank can beat row-support width on individual cuts but not at the global affordable scale.
- Bit-permutation/XOR relabelings of the same coordinate bits do not change unordered balanced-cut minima (they merely relabel rows/columns for each cut); the tested alternatives change the actual coordinate bit functions (parity vs lesser-root sign), add an infinity bit, or change the coordinate field (uncompressed \(x,y\)).
- For the sampled uncompressed rows, the exact minimum is not known; even the sampled minimum is far above thresholds. This is marked partial.

---

## 6. Cost accounting and stopping decision

For the primary toys:

| Fixture | \(n\) | \(b\) | \(W_{\min}=\min\) balanced rank | \(n^{1/6}\) | \(n^{1/3}\) | dense \(b^2W^2\) | memory \(bW^2\) |
|---|---:|---:|---:|---:|---:|---:|---:|
| T101 | 107 | 7 | 46 | 2.179 | 4.747 | 103,684 (\(\approx969n\)) | 14,812 (\(\approx138n\)) |
| T211 | 227 | 8 | 92 | 2.470 | 6.100 | 541,696 (\(\approx2386n\)) | 67,712 (\(\approx298n\)) |

- **Width trigger:** \(W_{\min}=46/92\) is far above both \(n^{1/6}\) (by \(21.1\times/37.3\times\)) and even \(n^{1/3}\) (by \(9.7\times/15.1\times\)). Scaling exponents 0.819/0.834 are near linear, not 1/6.
- **Control trigger:** no advantage over random-permutation controls (elliptic minima are smaller than random 54/114, actually opposite direction of an obstruction advantage); generator changes only move between 45 and 96; alternative encodings only 45–198; planted compact controls are correctly detected at width 2–3 / rank 8 while elliptic toys are 46/92.
- **Sparse / construction trigger:** every balanced cut matrix has \(n=107/227\) ones; full-graph construction costs \(\Omega(n)=107/227>B=n^{1/3}=4.75/6.10\). All matrices in this study are diagnostic from the fully enumerated orbit; no public arithmetic construction is attempted or found. The sparse target \(L\le B^{1+o(1)}\) is not met by any full-graph diagnostic; \(L\) of dense width-\(W\) matrices already exceeds \(bW^2\) as above.
- **\(k\)-dependence:** no benefit depends on knowing \(k\) in the cut-rank lower bound; it is a representation-independent lower bound for any public weighted read-once program over the tested fields. The only \(k\)-dependent object would be a trivial diagonal representation tailored to the target (as noted in Codex Priority 6), which is not used here.

**Decision:** the pre-registered stopping conditions are satisfied for the tested cut-rank model on T101/T211 over \(\mathbb F_2,\mathbb F_3,\mathbb F_{101}\), the tested elementary public encodings, generator changes, and complete-ordering optimization. Close this model for these fixtures and move on (e.g. Priority 2 or 3 per Codex Sec.8). Do not spend another cycle on arbitrary point encodings without a new mathematical construction mechanism. **No \(O(n^{1/3+o(1)})\) ECDLP algorithm, subpower algorithm, or cryptographic-scale estimate is claimed.**

---

## 7. Reproduction and file list

Exact command (from `workspace`):
```text
python scalar_graph_branching_toy.py
```
Output saved in `scalar_graph_branching_output.txt`; internal total runtime **93.37 s** (wall-clock similar; uses 8 worker processes but deterministic seeds/tie-breaks and deterministic output). Fixtures: T101, T211, E11_13, E17_11, E23_31; balanced partition counts 6,435 (T101, m=15), 24,310 (T211, m=17), plus small-control and alternative-encoding counts recorded in the output. All ranks and support counts are exact; uncompressed T101/T211 rows are marked sampled/partial. The only files created by this study are:
- `SCALAR_GRAPH_BRANCHING_OPTION.md`
- `scalar_graph_branching_toy.py`
- `scalar_graph_branching_output.txt`

No existing workspace file was modified.

## Audit note (`SCALAR_GRAPH_BRANCHING_AUDIT.md`, negative/stopped stands for tested cut-rank model)

Rerun319/322 lines identical, only DP/runtime timing differ(90.92s,86.09s vs93.37s);
primary exhaustive results/DP/controls/costs reproduced, no hidden construction.
Corrections:
1. Formal arity/encoding ambiguity: e(P) includes scalar bits while F_G(s,z) on
   2b+1 bits, fixing e(Q) would expose k; use point encoding z_pt=(x,sigma)
   separately from scalar bits.
2. Option Sec5 small-control table conflates DP maxima with balanced minima:
   actual primary balanced minima E11 5/5/5,E17 5/6/5,E23 12/12/12
   (rank/rows_sup/tri), not7/7/7,6/6/6,13/14/13; balanced minima not printed in
   output despite claim.
3. Sparse argument Sec6 conflates cut-matrix weight with representation nonzeros;
   valid bound L>=rank H_A>=46/92>B preserves/strengthens stop.
4. Uncompressed87/198 are sample upper bounds cannot certify exact minima.
5. Random-control wording reversed: elliptic46/92 smaller than random54/114,
   modestly favorable for compactness not "no advantage"; output boolean mislabeled.
6. T211 greedy min80 same minimizer cut not another; minor fixed-order/small-n/
   log Sec179 wording. No O(n^(1/3))/sublinear/ECDLP claim.
