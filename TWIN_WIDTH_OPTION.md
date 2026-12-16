# First-order inversion on structures of bounded twin-width: smallest exact/obstruction study

**Task:** sixth advisory (`CODEX_NEXT_IDEAS_6.md`) Priority 8, Sec.3, with context from `RESEARCH_LOG.md` through Sec.195 and the preceding cut-rank (§179) and grammar (§184) studies.
**Deliverables (new files only):**
- `TWIN_WIDTH_OPTION.md` (this report)
- `twin_width_toy.py`
- `twin_width_output.txt`

**Scope / non-claim:** exact finite diagnostics on tiny prime-order elliptic-curve fixtures plus explicitly marked heuristic contraction upper bounds and a rigorous LB0 lower bound. This is **not** an ECDLP algorithm and makes **no** \(O(n^{1/3})\), subpower, or cryptographic-scale claim.

**Bottom line.** Explicit fixed first-order sentences \(\varphi_{\rm full},\varphi_T(M),\varphi_{\rm pair}\) were constructed and evaluated exactly on six tiny curves (\(n=7,11,13,31,107,227\)); all return the correct scalar witness (or the two representatives \(K=k,k+n\) when no prefix is imposed). However:

1. **No fixed FO sentence was constructed on an affordable, publicly constructible structure.** The tiny formulas \(\varphi_T(M)\) and \(\varphi_{\rm pair}\) require an answer-bearing relation \(T_M\) or \(T_Q\) of only 1–2 tuples. That relation is exactly the set of solutions; constructing it from \((E,G,Q)\) solves ECDLP. Exhaustive scan costs \(2^b\in[n,2n)\) group additions, BSGS costs \(2\lceil\sqrt n\rceil\) group operations, and even a direct 3SUM search over three pair-sum tables costs \(n^{2/3}\) (equal chunks) asymptotically; all exceed \(n^{1/3}\).
2. **Replacing the answer-bearing relation by complete arithmetic tables is already unaffordable.** The root complete chunk table has \(2^b\in[n,2n)\) tuples; for M=6 the first-level pair tables have \(3\cdot 2^{b/3}\approx 3n^{1/3}\) tuples (which fits the budget asymptotically), but the next level has \(2^{2b/3}\approx n^{2/3}\) and the top has \(\Theta(n)\). For any binary grouping at the top, the largest child table is at least \(\sqrt n\) tuples. The full scalar–point graph needs \(N_{\rm rep}\approx 5n\) (exact toy values below).
3. **Conditional width diagnostics are negative but not the primary obstruction.** Direct answer-augmented chunk structures have very small heuristic widths (greedy width 1–5; exact twin-width 0 for the small \(T_M\)-only cores). Pair-table incidence cores have exact twin-width 2 at \(s=2\) (\(N=12\)) and greedy upper bounds 3,5,5 for \(s=3,4,5\); the full T101/T211 pair structures have greedy widths 4 and 5, in the same small band as same-density random-incidence controls (3–4 and 4–5), above planted low-width controls (1–2), and far below dense random \(G(N,1/2)\) controls (greedy 25 and 35). No unusually large twin-width was detected relative to random incidence controls, but this does not rescue either the missing fixed formula or \(C_{\rm structure}\).
4. **Stopping rule met.** Per Priority 8, stop immediately because a fixed formula could not be supplied on an affordable structure; conditional width/cost tests also fail. No \(O(n^{1/3})\)/ECDLP claim.

---

## 1. Formal model

### 1.1 Public arithmetic instance and accounting

Public input: \(E/\mathbb F_p\), \(G\in E(\mathbb F_p)\) of prime order \(n\asymp p\), \(Q=[k]G\), scalar prefix (if any) and
\[
b=\lceil\log_2 n\rceil,\qquad B=n^{1/3}.
\]
The Sec.3 accounting standard is \(T_{\rm total}=C_{\rm setup}+(C_{\rm instance}+C_{\rm solve}+C_{\rm decode}+C_{\rm verify})/s\), with linear processing affordable only for \(D\le n^{1/3+o(1)}\). For twin-width the relevant cost is
\[
T=C_{\rm structure}+C_{\rm sequence}+N f(d,|\varphi|)+C_{\rm reconstruction},
\]
where \(N\) is the **actual representation size**, \(d\) the contraction width, \(\varphi\) the query, and every explicitly generated relation tuple counts toward \(N\), including unary sort predicates and prefix predicates.

Fixtures (all verified by the script: #\(E(\mathbb F_p)=n\) prime, \(nG=O\), all orbit points distinct and on \(E\)):

| Fixture | \(p\) | \(a\) | \(b_{\rm curve}\) | \(n\) | \(G\) | secret \(k\) | \(Q\) | \(b\) | \(n^{1/3}\) |
|---|---:|---:|---:|---:|---|---:|---|---:|---:|
| E3_7 | 3 | 2 | 1 | 7 | (0,1) | 3 | (2,2) | 3 | 1.913 |
| E17_11 | 17 | 2 | 6 | 11 | (1,3) | 7 | (11,4) | 4 | 2.224 |
| E11_13 | 11 | 1 | 6 | 13 | (2,4) | 7 | (7,9) | 4 | 2.351 |
| E23_31 | 23 | 19 | 9 | 31 | (0,20) | 17 | (16,19) | 5 | 3.141 |
| T101 | 101 | 59 | 6 | 107 | (78,4) | 42 | (47,42) | 7 | 4.747 |
| T211 | 211 | 166 | 158 | 227 | (155,121) | 100 | (159,99) | 8 | 6.100 |

Secrets are chosen so \(k+n\ge 2^b\), giving \(|T_M|=1\) in the main tables; the E3_7 secret-0 check below illustrates the \(|T_M|=2\) case.

### 1.2 Finite relational structures

All structures are finite many-sorted relational structures; if unary sort predicates are made explicit, their tuples are counted in \(N_{\rm rep}\).

**(a) Full scalar–point graph (F1, baseline).** Domain \(S\sqcup P\) with \(S=\{s:0\le s<n\}\), \(P=\{[s]G:0\le s<n\}\), plus explicit sort predicates. Relations: `Graph(s,p)` iff \(p=[s]G\) (\(n\) tuples), singleton `Q(p)` (1 tuple), prefix predicate `Prefix(s)` on the scalars matching the public top-\(t\) prefix (exact count in output). No bit positions are needed for this formula; adding scalar bit incidence would only increase \(N\).

**(b) Direct M-chunk structure (F2).** Split \(b=\sum_{j=0}^{M-1}w_j\) into \(M\) positive chunk widths (balanced: \(w_j\in\{\lfloor b/M\rfloor,\lceil b/M\rceil\}\)), offsets \(\mathrm{off}_j=\sum_{i<j}w_i\), and chunk values \(x_j\in[0,2^{w_j})\). Domain elements:
- chunk-value elements \(c_j(x_j)\) for each \(j,x_j\), total \(S=\sum_j2^{w_j}\);
- coordinate-bit positions \(B=\{0,\dots,b-1\}\) (\(b\) elements).

Relations:
- unary sort predicates `Chunk_j` and `BitPos` (counted if explicit);
- **bit incidence** `Inc_j(c_j(x), pos)` iff bit \(l\) of \(x\) is 1 and \(\mathrm{pos}=\mathrm{off}_j+l\); number of tuples \(\sum_j w_j2^{w_j-1}\);
- **answer-bearing relation** \(T_M\subseteq C_0\times\cdots\times C_{M-1}\):
  \[
  T_M(x_0,\dots,x_{M-1})\iff \sum_j x_j2^{\mathrm{off}_j}\equiv k\pmod n .
  \]
  Since the digit map is a bijection \([0,2^b)\to\prod_j[0,2^{w_j})\), \(|T_M|=\#\{K\in[0,2^b):K\equiv k\pmod n\}\in\{1,2\}\);
- unary prefix predicates `Prefix_j(x_j)` fixing the top \(t=\lfloor b/2\rfloor\) bits of the b-bit expansion of the public scalar. Count: chunk \(j\) covering \(r_j\) prefix bits contributes \(2^{w_j-r_j}\) tuples, total \(\sum_j2^{w_j-r_j}\) (smaller than \(S\); for \(t=0\) the predicates are omitted).

For a scalar \(K\in[0,2^b)\) the b-bit prefix of length \(t\ge1\) uniquely selects \(K=k\) among \(K=k,k+n\): because \(2^{b-1}<n<2^b\), if \(k+n<2^b\) then \(k<2^b-n<2^{b-1}\), so \(k\) has top bit 0 and \(k+n\) top bit 1.

**(c) Pairwise M=6 structure (F3).** Take \(M=6\), chunks paired as \((0,1),(2,3),(4,5)\). Add three pair-sum sorts \(U_{01},U_{23},U_{45}\), with \(|U_{ab}|=2^{w_a+w_b}\) elements \(u_{ab}(x_a,x_b)\), and ternary relations
\[
R_{ab}(c_a(x_a),c_b(x_b),u_{ab}(x_a,x_b))
\]
(so \(|R_{ab}|=|U_{ab}|=2^{w_a+w_b}\), a bijection), plus bit incidence and prefix predicates as above, and the sparse **top relation**
\[
T_Q(u_{01}(x_0,x_1),u_{23}(x_2,x_3),u_{45}(x_4,x_5))
\iff \sum_j x_j2^{\mathrm{off}_j}\equiv k\pmod n .
\]
Again \(|T_Q|\in\{1,2\}\). Domain \(=S+b+|U_{01}|+|U_{23}|+|U_{45}|\).

**Size accounting.**
\[
N_{\rm rep}=|\text{domain}|+\sum_{\text{all relations (incl. unary sorts, prefix)}}|R|,
\qquad
N_{\rm min}=|\text{domain}|+\sum_{\text{non-sort, incl. prefix}}|R|.
\]
The script prints both; \(N_{\rm rep}\) is the conservative headline number. For twin-width measurements the **incidence graph** has one vertex per domain element and one vertex per non-unary relation tuple, connected to its coordinates; hence \(N_{\rm inc}=|\text{domain}|+\#\text{non-unary tuples}\). Unary predicates are treated as vertex labels for the width computation (they do not affect adjacency/twin-width) but remain counted in \(N_{\rm rep}\). This incidence-graph twin-width is a standard binary encoding proxy, not necessarily identical to every convention for hypergraph twin-width.

### 1.3 Fixed FO formulas, quantifiers, and exact tuple counts

The three candidate fixed formulas are:

- **(F1)**
  \[
  \varphi_{\rm full}=\exists s\,\exists p\,\bigl[\mathrm{Graph}(s,p)\land Q(p)\land \mathrm{Prefix}(s)\bigr].
  \]
  2 existential quantifiers, 2 variables, quantifier rank 2; atoms: binary `Graph`, unary `Q`, unary `Prefix`.

- **(F2)**
  \[
  \varphi_T(M)=\exists x_0\cdots\exists x_{M-1}\Bigl[T_M(x_0,\dots,x_{M-1})\land\bigwedge_{j=0}^{M-1}\mathrm{Prefix}_j(x_j)\Bigr].
  \]
  \(M\) existential quantifiers, \(M\) variables, quantifier rank \(M\); atoms: one \(M\)-ary \(T_M\) plus \(M\) unary prefix predicates. Note \(T_M\) is answer-bearing.

- **(F3)**
  \[
  \varphi_{\rm pair}=\exists x_0\dots x_5\,\exists u\,\exists v\,\exists w\,
  \Bigl[R_{01}(x_0,x_1,u)\land R_{23}(x_2,x_3,v)\land R_{45}(x_4,x_5,w)
  \land T_Q(u,v,w)\land\bigwedge_{j=0}^5\mathrm{Prefix}_j(x_j)\Bigr].
  \]
  9 existential quantifiers, 9 variables, quantifier rank 9; atoms: three ternary pair relations, one ternary top relation, six unary prefix predicates.

All three formulas were evaluated on the constructed toy structures and returned exactly the true witness set.

**Exact counts: full scalar–point graph (F1), \(t=\lfloor b/2\rfloor\).**

| Fixture | \(n\) | \(b\) | domain | unary sorts | Graph | Q | Prefix | \(N_{\rm rep}\) | \(N_{\rm min}\) | witnesses |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| E3_7 | 7 | 3 | 14 | 14 | 7 | 1 | 4 | 40 | 26 | [3] |
| E17_11 | 11 | 4 | 22 | 22 | 11 | 1 | 4 | 60 | 38 | [7] |
| E11_13 | 13 | 4 | 26 | 26 | 13 | 1 | 4 | 70 | 44 | [7] |
| E23_31 | 31 | 5 | 62 | 62 | 31 | 1 | 8 | 164 | 102 | [17] |
| T101 | 107 | 7 | 214 | 214 | 107 | 1 | 16 | 552 | 338 | [42] |
| T211 | 227 | 8 | 454 | 454 | 227 | 1 | 16 | 1152 | 698 | [100] |

Even dropping all unary sort tuples, \(N_{\rm min}\ge 3n\), already \(\gg n^{1/3}\).

**Exact counts: direct M-chunk structures (F2), \(t=\lfloor b/2\rfloor\), \(|T_M|=1\) for every row.**

| Fixture | M | widths | S | bitinc | prefix | domain | unary | \(N_{\rm rep}\) | \(N_{\rm min}\) | \(N_{\rm inc}\) |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| E3_7 | 2 | [2,1] | 6 | 5 | 5 | 9 | 9 | 29 | 20 | 15 |
| E3_7 | 3 | [1,1,1] | 6 | 3 | 5 | 9 | 9 | 27 | 18 | 13 |
| E17_11 | 2 | [2,2] | 8 | 8 | 5 | 12 | 12 | 38 | 26 | 21 |
| E17_11 | 3 | [2,1,1] | 8 | 6 | 6 | 12 | 12 | 37 | 25 | 19 |
| E17_11 | 4 | [1,1,1,1] | 8 | 4 | 6 | 12 | 12 | 35 | 23 | 17 |
| E11_13 | 2 | [2,2] | 8 | 8 | 5 | 12 | 12 | 38 | 26 | 21 |
| E11_13 | 3 | [2,1,1] | 8 | 6 | 6 | 12 | 12 | 37 | 25 | 19 |
| E11_13 | 4 | [1,1,1,1] | 8 | 4 | 6 | 12 | 12 | 35 | 23 | 17 |
| E23_31 | 2 | [3,2] | 12 | 16 | 9 | 17 | 17 | 60 | 43 | 34 |
| E23_31 | 3 | [2,2,1] | 10 | 9 | 7 | 15 | 15 | 47 | 32 | 25 |
| E23_31 | 4 | [2,1,1,1] | 10 | 7 | 8 | 15 | 15 | 46 | 31 | 23 |
| T101 | 2 | [4,3] | 24 | 44 | 17 | 31 | 31 | 124 | 93 | 76 |
| T101 | 3 | [3,2,2] | 16 | 20 | 11 | 23 | 23 | 78 | 55 | 44 |
| T101 | 4 | [2,2,2,1] | 14 | 13 | 10 | 21 | 21 | 66 | 45 | 35 |
| T101 | 6 | [2,1,1,1,1,1] | 14 | 9 | 11 | 21 | 21 | 63 | 42 | 31 |
| T211 | 2 | [4,4] | 32 | 64 | 17 | 40 | 40 | 162 | 122 | 105 |
| T211 | 3 | [3,3,2] | 20 | 28 | 11 | 28 | 28 | 96 | 68 | 57 |
| T211 | 4 | [2,2,2,2] | 16 | 16 | 10 | 24 | 24 | 75 | 51 | 41 |
| T211 | 6 | [2,2,1,1,1,1] | 16 | 12 | 12 | 24 | 24 | 73 | 49 | 37 |

**Exact counts: pairwise M=6 structure (F3), \(t=\lfloor b/2\rfloor\).**

| Fixture | b | widths | s | S | Usum | bitinc | pair tuples | TQ | prefix | domain | unary | \(N_{\rm rep}\) | \(N_{\rm min}\) | \(N_{\rm inc}\) |
|---|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 | 7 | [2,1,1,1,1,1] | [4,2,2,2,2,2] | 14 | 16 | 9 | 16 | 1 | 11 | 37 | 37 | 111 | 74 | 63 |
| T211 | 8 | [2,2,1,1,1,1] | [4,4,2,2,2,2] | 16 | 24 | 12 | 24 | 1 | 12 | 48 | 48 | 145 | 97 | 85 |

Both F3 evaluations returned exactly one witness \(K=\) secret with no spurious witness. Existence vs prefix check: on E3_7 with secret 0, M=2, b=3, \(T_2=\{K=0,K=7\}\) (2 tuples since both \(\equiv0\bmod7\)); the \(t=0\) formula returns \([0,7]\) (both reconstruct scalar 0), while the \(t=1\) top-bit prefix returns only \([0]\), with 5 prefix unary tuples.

**Complete-table alternatives (exact toy counts).** `full_top` \(=2^b\) is the complete chunk-tuple/root table size; `first_pair_tables` sums first-level pair tables; `BSGS_ops` \(=2\lceil\sqrt n\rceil\); `scan_ops` \(=2^b\) sequential additions.

| Fixture | \(n\) | b | M | widths | \(|T_M|\) | full_top | first_pair | BSGS_ops | scan_ops | \(n^{1/3}\) |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| E3_7 | 7 | 3 | 2 | [2,1] | 1 | 8 | 8 | 6 | 8 | 1.913 |
| E3_7 | 7 | 3 | 3 | [1,1,1] | 1 | 8 | 4 | 6 | 8 | 1.913 |
| E17_11 | 11 | 4 | 2 | [2,2] | 1 | 16 | 16 | 8 | 16 | 2.224 |
| E11_13 | 13 | 4 | 3 | [2,1,1] | 1 | 16 | 8 | 8 | 16 | 2.351 |
| E23_31 | 31 | 5 | 2 | [3,2] | 1 | 32 | 32 | 12 | 32 | 3.141 |
| T101 | 107 | 7 | 2 | [4,3] | 1 | 128 | 128 | 22 | 128 | 4.747 |
| T101 | 107 | 7 | 3 | [3,2,2] | 1 | 128 | 32 | 22 | 128 | 4.747 |
| T101 | 107 | 7 | 4 | [2,2,2,1] | 1 | 128 | 24 | 22 | 128 | 4.747 |
| T101 | 107 | 7 | 6 | [2,1,1,1,1,1] | 1 | 128 | 16 | 22 | 128 | 4.747 |
| T211 | 227 | 8 | 2 | [4,4] | 1 | 256 | 256 | 32 | 256 | 6.100 |
| T211 | 227 | 8 | 3 | [3,3,2] | 1 | 256 | 64 | 32 | 256 | 6.100 |
| T211 | 227 | 8 | 4 | [2,2,2,2] | 1 | 256 | 32 | 32 | 256 | 6.100 |
| T211 | 227 | 8 | 6 | [2,2,1,1,1,1] | 1 | 256 | 24 | 32 | 256 | 6.100 |

(Full 20-row direct table and all fixture rows are in `twin_width_output.txt`.)

### 1.4 Expressibility requirement and circuit satisfiability

Ordinary circuit satisfiability is **not** automatically expressible by a fixed FO sentence over the circuit graph. FO quantifies over **elements** of the domain, not subsets of input gates. A fixed formula with \(q\) variables can inspect only \(q\) gates/inputs; "there exists an assignment" is second-order over the input-bit set unless one adds one domain element per assignment (2\(^r\) elements) or a relation `Eval(assign,gate,value)` with \(2^r\cdot\#\text{gates}\) tuples. For \(r=\Theta(b)=\Theta(\log n)\) input bits, either choice already gives domain/relation size \(\Theta(n)\), far beyond \(n^{1/3}\). With \(r=4,8,16\) the assignment sort has 16, 256, 65536 elements respectively; no fixed circuit-graph formula avoids this. Likewise, one cannot assume a free FO model-checking oracle: the twin-width FPT theorem needs a supplied contraction sequence and has a tower-type parameter dependence \(f(d,|\varphi|)\), and building the structure is charged separately.

**Result of the explicit-formula attempt.**
- On the **augmented** structures containing the answer-bearing relation \(T_M\) or \(T_Q\), the fixed formulas (F1)–(F3) exist and were verified exactly; quantifier counts are 2, \(M\) (2/3/4/6), and 9 respectively.
- On any **publicly constructible affordable** structure, **no fixed FO sentence was constructed**. The exact reason: without \(T_M\)/\(T_Q\), the listed relations (chunk values, bit incidence, pair tables) contain no predicate tying a chosen chunk tuple to \(Q\). By isomorphism invariance, a fixed FO sentence over that signature cannot distinguish whether a chunk combination equals the discrete logarithm of \(Q\) unless the answer relation or enough arithmetic tabulation to compute it is present. 
- The natural completions require either:
  - the answer-bearing relation \(T_M\)/\(T_Q\) with only 1–2 tuples, whose construction solves ECDLP (cost below), or
  - complete addition tables. For any binary split of the \(M\) chunks into two groups whose partial-multiple sets have sizes \(A,B\) with \(A B=2^b\in[n,2n)\), the root full-addition table has \(2^b\approx n\) tuples and the larger child table has at least \(\sqrt n\) tuples. For M=6 equal chunks the first-level pair tables alone are \(3\cdot2^{b/3}\approx3n^{1/3}\), the second level is \(2^{2b/3}\approx n^{2/3}\), and the root is \(\Theta(n)\); M=2 needs \(\Theta(n)\) at once; M=3 needs \(n^{2/3}\) pair tables; M=4 needs \(\sqrt n\) first-level and \(n\) root. The toy `first_pair_tables` column realizes the small-\(b\) values (e.g., 24 for T211 equal-ish M=6 vs full_top 256).
- Thus the expressibility condition fails on affordable structures. The required database/FO tuple counts for the smallest completed signatures are exactly the tables above; quantifier counts are explicit.

---

## 2. Difference from cut-rank (§179) and grammar (§184)

- **Cut-rank (§179, `SCALAR_GRAPH_BRANCHING_OPTION.md`).** That study fixes the Boolean function \(F_G(s,z)\) on \(m\approx2b+1\) scalar/coordinate bits and measures ranks of communication matrices \(H_A\) across variable cuts (balanced-cut minima 46 on T101 and 92 on T211 over \(\mathbb F_2,\mathbb F_3,\mathbb F_{101}\); exact ordering optima 54/113). It yields lower bounds for read-once weighted branching programs and communication protocols. There is no explicit relational structure, no contraction of auxiliary elements, no tuple-counted database representation, and no FO model-checking problem; the domain of \(F_G\) is the implicit \(2^m\)-point Boolean cube.
- **Grammars (§184, `HIERARCHICAL_GRAMMAR_OPTION.md`).** That study decomposes the accepted scalar/coordinate language by context-free/CNF grammars and measures canonical DFA grammar size (linear in \(n\): F11 86, F17 160, F31 252, T101 1116 productions in the canonical grammar) and tree/balanced-cut ranks. It is a word/string decomposition with parsing cost; variables range over positions/strings, not over sorted relational elements such as chunk values and pair sums.
- **Bounded twin-width.** Here one contracts arbitrary relational elements (across chunk, bit-position, pair-sum and tuple sorts) while tracking red/mixed adjacencies; width \(d\) is the maximum red degree of a contraction sequence. Bounded twin-width yields FPT FO model checking **given a contraction sequence**, at cost \(f(d,|\varphi|)N\) with tower-type \(f\), but says nothing about expressibility and does not make \(N\) small. Cut-rank/grammar lower bounds for their models do not imply twin-width lower bounds, and a small twin-width upper bound would not supply the missing fixed FO formula or affordable \(C_{\rm structure}\). The three models therefore have genuinely different objects, representations, and cost accounting; none is a substitute oracle for another.

---

## 3. Twin-width methodology

Let \(G\) be the simple graph incidence encoding above. A contraction sequence merges blocks of vertices; for a block \(C\) and another block \(Z\), \(Z\) is red against \(C\) iff the bipartite adjacency between \(C\) and \(Z\) is neither complete nor empty. The width of a merge \(A,B\to C\) is the number of blocks red against \(C\); the width of a sequence is the maximum over merges (the standard red-degree contraction definition). `exact_twin_width` computes the exact optimum by memoised partition DP:
\[
F(P)=\min_{\{A,B\}\subseteq P}\max\bigl(\mathrm{red}(A\cup B,P\setminus\{A,B\}),F(P\setminus\{A,B\}\cup\{A\cup B\})\bigr),\quad F(\{V\})=0.
\]
It is used only for \(N_{\rm inc}\le12\). For larger graphs the script reports:
- **LB0** (rigorous lower bound): minimum over vertex pairs \(u\ne v\) of \(|(N(u)\triangle N(v))\setminus\{u,v\}|\). The first merge must be some pair, so twin-width \(\ge\) LB0.
- **greedy** (explicit contraction sequence; rigorous **upper** bound, marked heuristic): repeatedly merge the pair minimising resulting red degree; all pairs for \(k\le25\), otherwise a fixed-seed sample of 150 pairs per step, one trial for large structures (two trials for small controls). Because any produced sequence is a valid witness, the reported width is a valid upper bound, but not necessarily optimal.

**Limitations.** Exactness is limited to \(N_{\rm inc}\le12\); all larger entries are heuristic upper bounds (or LB0 lower bounds), explicitly marked in the output. The width measured is that of the binary incidence graph, a standard proxy for relational-structure twin-width; unary predicates are carried as labels and counted in \(N_{\rm rep}\), not as graph vertices. Tiny curves have \(b\le8\), so chunk widths are unequal and constants are visible; no asymptotic lower bound is claimed from finitely many fixtures.

---

## 4. Results

### 4.1 Exact tiny structures

| Structure | \(N_{\rm inc}\) | mode | twin-width / result | states |
|---|---:|---|---:|---:|
| E3_7 direct M=2 T-only core | 7 | exact | 0 | 6 |
| E17_11 direct M=2 T-only core | 9 | exact | 0 | 8 |
| E11_13 direct M=2 T-only core | 9 | exact | 0 | 8 |
| P9 path (planted positive) | 9 | exact | 1 | 8 |
| C9 cycle (positive) | 9 | exact | 2 | 8 |
| K1,8 star (positive cograph) | 9 | exact | 0 | 8 |
| K4,4 complete bipartite (positive cograph) | 8 | exact | 0 | 7 |
| Pair-relation incidence core \(s=2\), X,Y=2, U=4, tuples=4 | 12 | exact | 2 | 84 |

For the full tiny direct structures (including bit incidence) E3_7/E17_11/E11_13 M=2 give \(N_{\rm inc}=15,21,21\); these exceed the exact cutoff and have LB0 0 and greedy width 1 (heuristic). All direct structures across all fixtures/M have LB0 0 and greedy width 1–5 (table in output), and their same-size random-incidence controls have LB0 0–1 and greedy width 1–5. Thus the answer-augmented direct structures are genuinely low-width on the toys; the obstruction there is \(C_{\rm structure}\) (answer-bearing \(T_M\)), not width.

**Pair-relation incidence core** \(X,Y\) of size \(s\), \(U\) and tuple nodes of size \(s^2\) (\(N=2s+2s^2\)):

| s | N | edges | arithmetic core | random 3-partite incidence |
|---:|---:|---:|---|---|
| 2 | 12 | 12 | exact tw=2 (84 states) | exact tw=2 |
| 3 | 24 | 27 | LB0=2, greedy=3 | LB0=0, greedy=3 |
| 4 | 40 | 48 | LB0=2, greedy=5 | LB0=0, greedy=4 |
| 5 | 60 | 75 | LB0=2, greedy=5 | LB0=0, greedy=5 |

The arithmetic core does not have higher heuristic width than same-density random 3-partite incidence controls; its width grows modestly with \(s\) (exact 2 at \(s=2\); greedy 3→5). This is marked heuristic for \(s\ge3\), so no linear-in-\(s\) lower bound is claimed.

### 4.2 Full pairwise M=6 structures and controls

| Item | \(N_{\rm inc}\) | edges | LB0 | greedy (heuristic) |
|---|---:|---:|---:|---:|
| T101 pair structure | 63 | 69 | 1 | 4 |
| T101 random incidence rep1 / rep2 | 63 | 69 | 0 / 0 | 3 / 4 |
| T101 random \(G(N,p)\) same E | 63 | 69 | 0 | 5 |
| T101 planted C5 blowup (class 12) | 60 | 576 | 0 | 1 |
| T101 planted path \(P_{63}\) | 63 | 62 | 1 | 2 |
| T101 dense random \(G(63,1/2)\) | 63 | 966 | 17 | 25 |
| T211 pair structure | 85 | 99 | 1 | 5 |
| T211 random incidence rep1 / rep2 | 85 | 99 | 0 / 0 | 4 / 5 |
| T211 random \(G(N,p)\) same E | 85 | 99 | 0 | 6 |
| T211 planted C5 blowup (class 17) | 85 | 1156 | 0 | 1 |
| T211 planted path \(P_{85}\) | 85 | 84 | 1 | 2 |
| T211 dense random \(G(85,1/2)\) | 85 | 1771 | 26 | 35 |

Additional controls: C5 blowup class 3 (\(N=15\)) and class 7 (\(N=35\)) both greedy width 1; random \(G(15,.5)\) seed 7 has LB0 3/greedy 5; random \(G(40,.5)\) seed 9 has LB0 9/greedy 14. The planted bounded-width positives are detected (width 1–2), sparse same-edge random controls match the pair structures (3–6), and dense random \(G(N,1/2)\) is far larger (25/35). The pair structures therefore look ordinary, not adversarial: width alone does not rule them out or in; the decisive obstruction is expressibility/construction cost.

---

## 5. Full cost accounting

\[
T=C_{\rm structure}+C_{\rm sequence}+N f(d,|\varphi|)+C_{\rm reconstruction}.
\]

### 5.1 \(C_{\rm structure}\) and preprocessing/memory

- **F1 full scalar–point graph:** constructing the orbit and `Graph` needs \(\Omega(n)\) group operations and \(n\) tuples; \(N_{\rm rep}=5n+O(1)\) in the minimal signature (toy 40…1152; \(N_{\rm min}=3n+O(1)\): 26…698). Domain and table memory \(\Theta(n)\). Since \(n\gg n^{1/3}\), F1 is unaffordable independent of width (its graph is a matching plus labels, width very small).
- **F2 with answer-bearing \(T_M\):** bit incidence, chunk elements and prefix tuples cost \(O(S+b+\text{prefix})=O(n^{1/6}\log n)\) asymptotically and are cheap; but building \(T_M\) from public input requires finding all \(K\in[0,2^b)\) with \([K]G=Q\). Exhaustive sequential scan: \(2^b\in[n,2n)\) group additions (toy `scan_ops`: 8, 16, 16, 32, 128, 256). BSGS/meet-in-the-middle: \(2\lceil\sqrt n\rceil\) group operations and \(\Theta(\sqrt n)\) memory (toy `BSGS_ops`: 6, 8, 8, 12, 22, 32); Pollard rho gives \(\Theta(\sqrt n)\) time, low memory. In the generic-group model Shoup's bound gives \(\Omega(\sqrt n)\) for discrete logarithm, so any public construction of \(T_M\) within \(n^{1/3+o(1)}\) would be a major breakthrough and is not claimed. Even on the toys, scan/BSGS exceed \(n^{1/3}\) (e.g., T211 256/32 vs 6.10; T101 128/22 vs 4.75).
- **F3 pair tables with \(T_Q\):** building the three pair relations costs \(|U_{01}|+|U_{23}|+|U_{45}|\) group additions (toy 16/T101 and 24/T211; asymptotically \(3\cdot 2^{b/3}\approx3n^{1/3}\) for equal chunks — formally affordable only with constant 3). The top relation \(T_Q\) is answer-bearing; constructing it requires finding triples in \(U_{01}\times U_{23}\times U_{45}\) summing to \(Q\). Equal chunks of size \(s\approx2^{b/6}\) give pair-sum sets of size \(s^2\), and iterating two pair sets costs \(s^4=2^{2b/3}\approx n^{2/3}\) lookups (memory \(\Theta(n^{1/3})\)); the toy uneven widths make the two smallest pair sets unusually small, giving `best_pair3sum_search` 16 for both T101 and T211 (still \(>n^{1/3}=4.75,6.10\); this toy value is only a lower proxy for the equal-chunk \(n^{2/3}\)). BSGS is 22/32 and scan 128/256. A public construction of \(T_Q\) yields \(k\) and hence solves ECDLP; the same \(\Omega(\sqrt n)\) generic lower bound applies.
- **Complete-table alternative:** materialising the root chunk/additions table costs \(2^b\in[n,2n)\) tuples; in any binary top split the largest child table has \(\ge\sqrt n\) tuples. For M=6 the first-level pairs fit only up to constant 3 but the next level is \(n^{2/3}\) and root \(\Theta(n)\). Toy `full_top`: 8…256; `first_pair_tables` 16/24 for T101/T211 M=6 vs \(n^{1/3}=4.75/6.10\). These are representation tuples and count toward \(N\).
- **Circuit-SAT encoding:** if one tried assignment-elements instead of \(T_M\), \(2^r\) assignments with \(r\approx b\approx\log n\) gives \(\Theta(n)\) domain elements and at least as many evaluation tuples; not affordable.
- **No hidden oracle:** the script never assumes a supplied contraction sequence or \(T_M\) for free; counts and construction costs are stated explicitly. Verification of a witness is cheap (section 5.4), but building the relation that makes the fixed formula meaningful is not.

### 5.2 \(C_{\rm sequence}\), memory and verification of the sequence

The twin-width FPT theorem requires an explicit contraction sequence; it is not free. On the toys the exact partition DP runs in tiny state counts (e.g., 84 states for \(N=12\)); the greedy heuristic constructs a valid sequence for every structure, total script time about 12–16 s including all controls and random structures. A generic explicit sequence over \(N\) vertices can be stored in \(O(N^2)\) bits (red/block status) and checked in \(O(N)\) steps with \(O(N^2)\)-bit work per step (naive \(O(N^3)\) total); exact minimisation is generally NP-hard. The measured toy runtimes do not extrapolate to a sublinear or practical sequence constructor. Our sequences are heuristic, not guaranteed to achieve constant width for the pair structures; the LB0 lower bounds are 0–2, far from certifying any particular asymptotic width.

### 5.3 \(N f(d,|\varphi|)\)

FO model checking on bounded-twin-width structures with a contraction sequence given is FPT in \((d,|\varphi|)\) with cost \(O(f(d,|\varphi|)N)\). Known proofs give \(f\) as a tower of exponentials in \(d\) (depending on formula quantifier rank), with enormous constants; even for \(d=1\) or \(2\) this is not a practical evaluator, and one must not silently replace it by an oracle or by \(N\cdot\mathrm{poly}(d)\). The toys only show small heuristic \(d\): direct answer-augmented structures have greedy \(d=1\)–5 (exact core \(d=0\)); pair structures have greedy \(d=4\)–5 on T101/T211, and the pair-core heuristic grows from exact \(d=2\) at \(s=2\) to 3,5,5 at \(s=3,4,5\). If pair-table size grew as \(s=n^{1/6}\) asymptotically, a tower in \(d\) would be astronomically impractical even before \(C_{\rm structure}\); if \(d\) stayed constant, the tower constant is still large and \(C_{\rm structure}\) already exceeds \(n^{1/3}\). Thus no affordable regime is established.

### 5.4 \(N\), reconstruction, and memory summary

- **\(N\):** conservative \(N_{\rm rep}\) values: F1 40, 60, 70, 164, 552, 1152; F2 smallest at T101 M=6 \(N_{\rm rep}=63\), T211 M=6 \(N_{\rm rep}=73\) (T101/T211 M=2: 124, 162); F3 T101 \(N_{\rm rep}=111\) (\(N_{\rm min}=74\), \(N_{\rm inc}=63\)), T211 \(N_{\rm rep}=145\) (\(N_{\rm min}=97\), \(N_{\rm inc}=85\)). All explicitly generated relation tuples (including unary sorts and prefix predicates) are included; incidence graph vertices equal \(N_{\rm inc}\).
- **\(C_{\rm reconstruction}\):** given a witness chunk tuple, assemble \(K=\sum_jx_j2^{\mathrm{off}_j}\bmod n\) in \(O(b)\) bit/word operations and verify \([K]G=Q\) by double-and-add in \(O(\log n)\) group operations (toy accounting `C_reconstruct_adds` \(=b+2\lceil\log_2 n\rceil\): 9, 12, 12, 15, 21, 24). For \(t=0\) there may be two representatives \(k,k+n\), both reducing to \(k\bmod n\); for \(t\ge1\) the prefix selects \(k\) uniquely.
- **Memory / verification:** structure memory \(O(N)\) tuples/edges (e.g., T211 F3 has \(N_{\rm inc}=85\) vertices and 99 incidence edges); sequence memory \(O(N^2)\) bits; witness verification \(O(\log n)\) group operations and \(O(b)\) memory; no additional verification of the public curve group is needed beyond standard checks counted in \(C_{\rm setup}\).

---

## 6. Verdict, caveats, reproduction

**Verdict.** The Priority 8 stopping condition is met: an explicit fixed FO sentence exists only on structures augmented by the answer-bearing relation \(T_M\)/\(T_Q\) (or on \(\Theta(n)\)-size scalar/full tables). No fixed FO sentence was constructed on an affordable, publicly constructible structure, and the cost of constructing the answer-bearing relation (exhaustive \(\Theta(n)\), BSGS/generic \(\Omega(\sqrt n)\), M=6 3SUM \(n^{2/3}\)) or complete tables (\(\ge n\) tuples, or \(\ge\sqrt n\) child table) exceeds \(n^{1/3}\). Conditional width tests are controls-clean but do not rescue the construction; direct structures are low-width and pair structures are comparable to random incidence controls. Stop immediately per the stopping rule; make no \(O(n^{1/3})\) or ECDLP claim.

**Caveats.**
- Non-existence of a fixed FO sentence is established here only for the explicit relational signatures/encodings studied, not as a universal theorem over every conceivable fixed FO signature with auxiliary elements/relations. Novel relations that make the formula fixed could exist; they would still be subject to the tuple-count/N and \(C_{\rm structure}\) accounting.
- The \(\Omega(\sqrt n)\) construction lower bound uses the generic-group model (Shoup); it is not a proof against non-generic finite-field speedups. No such speedup is assumed or claimed.
- Exact twin-width is computed only for \(N_{\rm inc}\le12\); all larger widths are heuristic upper bounds (valid contraction sequences) or LB0 lower bounds, clearly marked. Heuristic widths are not optimality certificates.
- Twin-width is measured on the binary incidence graph encoding; this is a standard proxy, not necessarily identical to every hypergraph twin-width convention. Unary predicates are ignored for width but counted in \(N_{\rm rep}\).
- Tiny fixtures have \(b\le8\), so asymptotic constants (e.g., \(3n^{1/3}\) pair tables, \(n^{2/3}\) 3SUM) appear with small-number distortions (uneven widths, M=6 direct \(N_{\rm rep}=63\)/73). No asymptotic extrapolation from these finite toys is asserted.

**Reproduction (deterministic, under 2 min).**
```
python twin_width_toy.py            # from workspace
```
Saved output `twin_width_output.txt` (218 lines, 16,511 bytes) was produced with `python twin_width_toy.py > twin_width_output.txt`; script-reported `RUNTIME_SECONDS=12.305`, wall 12.6 s. Repeat runs (about 11.7–15.8 s) produced identical non-timing output (217 non-RUNTIME lines). All randomness is fixed-seed (`SEED=20261216`); the only differing line is the runtime line.

## Audit note (`TWIN_WIDTH_AUDIT.md`, negative/stopped stands; corrections)

Rerun~13.96s; saved218 lines/16511 bytes,217 non-runtime lines identical.
Verified six fixtures, all F1/F2/F3 N_rep/N_min/N_inc/table rows, FO evals/
witnesses,E3_7 prefix[0,7] vs[0]/5 prefix tuples, tiny T-only cores tw0,P9=1,
C9=2,star0,K4,4=0,pair core s2 tw2; LB0; construction costs/generic caveats.
Corrections:
1. blowup_cycle omits closing edge -> tests P5 blowups not C5 (edges576/1156 vs
   true720/1445).
2. random G(N,p) same-E rows print target69/99, actual graphs85/111 edges.
3. Sec3 greedy description(k<=25,sample150,trials) mismatches code(sample caps
   120/400/150,trials2/1 vary); random s2 column labeled greedy is exact.
4. Pair core s4 arithmetic greedy5 vs random4, so "does not have higher width"
   false; say comparable.
5. F1 prefix is Theta(sqrt n) not O(1)(N_rep=5n+Theta(sqrt n)).
6. F3 evaluated only T101/T211 not all six.
7. M6 next-level n^(2/3) is F3 4+2 pairing; balanced3+3 gives n^(1/2), still
   >budget.
8. Toy first_pair_tables uses one fixed pairing not minimal over pairings.
9. Minor: "20-row" direct table is19 data rows; C_reconstruction units; generic
   >=sqrt n wording explicitly generic; output218 total/217 non-RUNTIME vs log217.
No O(n^(1/3))/ECDLP claim.
