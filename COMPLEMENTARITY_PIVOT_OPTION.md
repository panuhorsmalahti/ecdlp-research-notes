# Complementarity pivot option: exact finite study (Priority 9)

**Date:** 16 Dec 2026
**Scope:** Priority 9 ("Complementarity formulations with certified pivot
behaviour") of `CODEX_NEXT_IDEAS_5.md`, plus the accounting standard in its
Sec. 3 and the frontier context recorded through `RESEARCH_LOG.md` Sec. 166.
**Files:** `COMPLEMENTARITY_PIVOT_OPTION.md`,
`complementarity_pivot_toy.py`, `complementarity_pivot_output.txt`.
**Exact command:** `python complementarity_pivot_toy.py` (Python 3.13.14,
deterministic, no randomness outside fixed seeds).
**Measured runtime:** final run 4.6 s internal / 5.5 s wall on this machine
(across repeats about 4.6-5.9 s internal / 5.5-5.9 s wall; output records
`runtime_internal_sec`; well under 2 min).

**Verdict: negative / stopped within the stated finite scope.** Faithful
exact complementarity encodings of the tested Boolean/arithmetic/elliptic
gadgets exist and, with orthogonal per-bit exclusivity, have no spurious
solutions. But every unpinned or target-pinned instance leaves the
P-matrix / positive-definite / monotone / positive-triangular classes; a
sound output equality pin necessarily needs a negative-diagonal helper or
fixes an explicit variable; fixed exact Lemke on the gadget set either stops
at the trivial `q>=0` solution or ray-terminates; and the only exact
complete solver for the triangular sign-mixed matrices is exponential
branching in the unfixed bit rows. No certified compact pivot solver and no
`O(n^(1/3))` or ECDLP claim results. Finite tiny gadgets only; no universal
impossibility theorem for all possible LCP formulations is claimed.

---

## 1. Formalization

### 1.1 Linear complementarity problem and solution sets

For \(M\in\mathbb Z^{D\times D}\) (or \(\mathbb Q^{D\times D}\)) and
\(q\in\mathbb Z^D\),

\[
\mathrm{LCP}(M,q):\qquad w=Mz+q,\qquad z\ge 0,\quad w\ge 0,\quad z_iw_i=0
\quad (i=1,\dots,D).
\]

For an **active set** \(S\subseteq\{1,\dots,D\}\), set \(w_S=0\) and
\(z_{\bar S}=0\). Then

\[
M_{SS}z_S=-q_S,\qquad z_S\ge0,\qquad
w_{\bar S}=M_{\bar S,S}z_S+q_{\bar S}\ge0.
\]

Every solution lies in at least one active set. If every principal
submatrix \(M_{SS}\) is nonsingular (in particular if \(M\) is lower
triangular with diagonal \(\pm1\)), each active set gives at most one
solution, and enumerating all \(2^D\) masks is an exact complete oracle.
If \(M_{SS}\) is singular a mask can describe no solution, an affine
family, or an unbounded ray; then isolated-solution enumeration is
incomplete and the output must say so.

A Boolean gadget has relation \(R\subseteq\{0,1\}^{m+n}\) (inputs, outputs).
A complementarity compilation produces \((M,q_0,\{q_j\})\) with
\(q(Q)=q_0+\sum_j Q_jq_j\) affine in the pinned target bits \(Q\), and a
decoding map on \(z\). We want the projection of \(\mathrm{SOL}(M,q(Q))\)
onto the designated bit/readout variables to equal exactly the valid
witnesses for \(Q\), preferably one-to-one in the full solution vector.

### 1.2 Two orthogonal encodings used here

All matrices are stored as Python integers; all solves and pivot ratios are
exact `int`/`fractions.Fraction`. Both encodings are lower triangular with
diagonal entries in \(\{+1,-1\}\) in the natural variable order (inputs,
gates/helper pairs), so every principal submatrix is nonsingular and every
solution is an integer vector (proved by forward substitution with
diagonal \(\pm1\)).

**(TR) Orthogonal ReLU/complementarity rows.**

* free input bit \(x_i\): \(w_i=1-z_i\), so \(z_i\in[0,1]\) and
  \(z_i(1-z_i)=0\) force \(z_i\in\{0,1\}\);
* pinned input bit \(b\): \(w_i=z_i-b\), forcing \(z_i=b\) uniquely
  (\(b=0\): \(z_i^2=0\); \(b=1\): \(z_i\ge1,\ z_i(z_i-1)=0\));
* ReLU gate \(g=\max(0,c+\sum_j a_jz_j)\):
  \[
  w_g=z_g-\Big(c+\sum_j a_jz_j\Big).
  \]
  Thus \(z_g\ge0,\ w_g\ge0,\ z_gw_g=0\) give uniquely
  \(z_g=\max(0,c+\sum a_jz_j)\);
* output equality \(y(z)=t\) for an affine readout \(y\): two helper indices
  \(l,u\) with
  \[
  w_l=(y-t)-l,\qquad w_u=(t-y)-u,\qquad \text{diag}=-1.
  \]
  Feasibility gives \(y-t\ge l\ge0\) and \(t-y\ge u\ge0\), hence \(y=t\)
  and \(l=u=0\) uniquely. This works for any integer target \(t\), including
  modular residues, and avoids zero-column dummy rows.

On free bits, induction over the acyclic gate list shows every gate and
readout is exactly the intended Boolean function of the input bits (for
all gadgets where each gate is an exact Boolean formula on bits). Hence
every LCP solution decodes to a Boolean witness and, conversely, every
valid witness extends uniquely to a solution. This is why the TR gadgets
show no spurious fractional/non-Boolean solutions.

If all inputs are pinned as constants (forward evaluation), every diagonal
entry is \(+1\), the matrix is lower-triangular positive-diagonal, and the
LCP is a P-matrix with unique direct forward solution. An inverse problem
(free input bits) or an output pin (helper rows with diagonal \(-1\))
leaves that class.

**(BI) Binary-indicator plus linear equality rows.**

* each unpinned bit \(x_i\): \(w_i=1-z_i\) (diagonal \(-1\));
* an explicitly pinned output bit: replace its row by \(w_i=z_i-b\)
  (diagonal \(+1\)); for \(b=0\) the solution has \(z_i=w_i=0\)
  (degenerate), for \(b=1\) it has \(z_i=1,w_i=0\);
* a linear equality \(h(x)=c_0+\sum_jc_jx_j=0\) over bit variables: add two
  helper indices \(l,u\) with
  \[
  w_l=h-l,\qquad w_u=-h-u,\qquad \text{diag}=-1.
  \]
  Feasibility forces \(h\ge l\ge0\) and \(-h\ge u\ge0\), hence \(h=0\) and
  \(l=u=0\) uniquely. This replaces zero-column big-M dummies (which would
  create free rays) by an isolated equality gadget.

Examples used: full adder \(x+y+c=s+2\,\mathrm{carry}\) over 5 bits (one
equality, \(D=7\)); 2-bit adder
\(a_0+2a_1+b_0+2b_1=s_0+2s_1+4s_2\) over 7 bits (\(D=9\)); mod-5 correction
\(t=r+5c\) together with \(r+s=4\) over 10 bits with slack bits for
\(r\le4\) (\(D=14\), coefficient max 5); elliptic AND
\(p=k_0k_1\) linearised by \(p+s_0=k_0,\ p+s_1=k_1,\ s_0+s_1+s_2=1\)
(6 bits, \(D=12\); note \(s_2=\mathrm{XNOR}(k_0,k_1)\)).

**Big-M / disjunctive formulations.** A standard big-M disjunctive LCP
introduces a selector \(\lambda_j\ge0\) and slack row
\(w_j=M_j(1-\lambda_j)+b_j-A_jx\) for each branch. On Boolean domains the
one-bit complementarity row \(w_i=1-z_i\) already forces \(z_i\in\{0,1\}\)
without a large coefficient, and the equality helpers above need no
big-M. Big-M becomes necessary only when a continuous slack of range
\(O(2^b)\) is gated; then \(M=O(2^b)\) and must be charged in compilation,
coefficient bit-length, and exact arithmetic. In these toys the largest
coefficients come from binary weights/modulus: max \(|M|=5\), max
\(|q|=6\), bit-length \(h\le3\), all charged in the tables. Crucially, a
convex LP/big-M relaxation without per-bit exclusivity still admits
fractional mixtures (Sec. 3 negative control), so big-M alone is not a
substitute for complementarity/integrality.

### 1.3 Relationship to integral extended formulations and tractable classes

**Integral extended formulations / LP-QP KKT.** If an integral polytope
\(P_R\) (vertices exactly the valid witnesses) has a compact linear
extended formulation \(P_R=\{x\ge0:Ax\ge b\}\), then for a generic linear
objective with unique integral optimum, an LP (or convex QP) solver can
recover a witness in polynomial time. Its KKT conditions are an LCP with

\[
M=\begin{pmatrix}Q&-A^\top\\ A&0\end{pmatrix},\qquad
q=\begin{pmatrix}c\\-b\end{pmatrix},
\]

which is skew-symmetric for \(Q=0\) (LP) and positive semidefinite when
\(Q\succeq0\). This class is monotone and LP/QP-solvable, but it is not a
P-matrix class (diagonal blocks are zero) and its LCP solution set
contains *all* optimal primal-dual points, including fractional convex
combinations of witnesses on a non-singleton optimal face. Our explicit
XOR control below verifies that the convex-hull relaxation plus pin
\(z=1\) admits the fractional point \((x,y,z)=(1/2,1/2,1)\). Thus
existence of an integral EF is not by itself a formulation whose every
complementarity solution is a witness; one needs unique integral optimum
or explicit bit exclusivity. Moreover no compact EF is known for the
global inverse scalar-multiplication graph; the tiny BI equalities are
local gadget formulations only, and local integrality does not survive
composition automatically.

**P-matrix.** \(M\) is a P-matrix iff all principal minors are positive
iff \(\mathrm{LCP}(M,q)\) has a unique solution for every \(q\)
(Samelson-Thrall-Wesler). Unique solvability is a theorem about the
solution map, not a polynomial algorithm: P-matrix LCP is a unique-sink
combinatorial problem with no known polynomial-time solver, and natural
principal-pivot/Lemke rules have exponential worst-case examples (Murty's
least-index principal pivoting is finite but not polynomial). The
"oriented cube" view records an active set as a vertex of
\(\{0,1\}^D\); a principal pivot flips one coordinate. For a P-matrix
every principal pivot transform is defined and the orientation has a
unique sink, but finding that sink in an oriented cube/USO has no known
polynomial algorithm and exponential worst-case behaviour is known for
many pivot rules. **Warning:** unique solution or P-matrix alone is not a
polynomial solver when the class lacks an executable certified algorithm.

**Symmetric positive definite.** \(M=M^\top\succ0\) implies P-matrix and
the LCP is the optimality condition of the strictly convex QP
\(\min_{z\ge0}\frac12z^\top Mz+q^\top z\). It has a unique solution and is
polynomial-time solvable in the bit model by convex QP
(ellipsoid/interior-point with exact rational recovery); this is an
external oracle, not a small pivot count. In our SPD controls the solution
is unique with P/PD/monotone all certified.

**Triangular positive diagonal.** Lower (or upper) triangular \(M\) with
\(M_{ii}>0\) is a P-matrix whose principal minors are products of positive
diagonal entries; the LCP solves sequentially in \(O(D^2)\) exact
arithmetic operations (each scalar row has \(z_i=\max(0,-b_i/M_{ii})\)) and
is unique for every \(q\). This is the cleanest certified class in this
study: our forward-evaluation TR controls are exactly of this form.

**Sign-mixed triangular / oriented cube with negative rows.** Our
inverse/pinned encodings are still lower triangular, but with diagonal
\(-1\) on free bit rows and pin/equality helper rows. A \(-1\) row
\(w_i=-z_i+b_i\) has branches \(z_i=0\) (if \(b_i\ge0\)) or \(z_i=b_i\)
(if \(b_i>0\)), and is infeasible if \(b_i<0\). This yields a deterministic
exact branch-forward solver, but its worst-case cost is \(2^{r}\) in the
number \(r\) of negative-diagonal rows (equivalently free bits plus helper
pairs). The cube orientation is no longer a P-matrix unique-sink
orientation; it is a branch tree.

### 1.4 Exact solution-method assumptions

1. **Active-set enumeration (reference oracle, exponential).** Enumerates
   all \(2^D\) masks; exact integer forward substitution when \(M\) is
   lower triangular with diagonal \(\pm1\), exact Fraction Gaussian
   elimination otherwise. For TR/BI instances every mask was nonsingular
   (`singular_masks=0`), so the enumeration is a complete proof of the
   solution set; for random/general controls singular masks are counted
   and only isolated nonsingular-mask solutions are reported.
2. **Triangular branch-forward solver.** Assumes lower triangular with
   diagonal \(\pm1\); scans indices in natural order, unique take-it for
   \(+1\) rows, fixed branch order \(z_i=0\) then \(z_i=b_i\) for \(-1\)
   rows with \(b_i>0\). Complete exact for this class; DFS nodes and
   branch events are counted.
3. **Exact Lemke.** Covering vector \(d=(1,\dots,1)\), artificial \(z_0\),
   initial pivot at the lexicographically minimal perturbed
   \(q_i+\epsilon^{i+1}\), forced complementary entering variable and full
   lexicographic ratio test. Cap 2000 pivots. Statuses: `SOLUTION`, `RAY`,
   `CYCLE`, `LIMIT`. Pivots include the initial \(z_0\) pivot and final
   pivot when \(z_0\) leaves. Lemke is not guaranteed polynomial and not
   guaranteed to terminate at a solution on non-monotone LCPs; the observed
   `RAY` outcomes are genuine failures of this fixed public rule.
4. **Murty least-index principal pivoting.** Used only on P-matrix/SPD
   controls; finite for P-matrices by Murty's theorem, no polynomial bound
   claimed. Toggling the least-index violating variable.
5. **No guaranteed solver is claimed for the inverse LCPs.** Exact
   exhaustive enumeration is a proof oracle for tiny \(D\), not an
   algorithm for large \(D\). The branch-forward solver is exact but
   exponential; Lemke ray-terminates on most pinned instances.

---

## 2. Implemented exact toys and results

All 68 gadget instances (35 TR, 33 BI) are reproduced row-by-row in
`complementarity_pivot_output.txt` (Tables A-C and pin-comparison lines).
Sizes: \(2\le D\le15\), max one-call enumeration \(2^{15}=32768\) masks;
coefficient max \(|M|=5\), \(|q|=6\), bit-length \(h\le3\).

### 2.1 Gadget coverage and exactness

* TR: `max(0,x)`, `min(x,y)`, `XOR(x,y)`, `mux(s,a,b)`, full adder (6 ReLU
  gates), 2-bit ripple-carry adder chain (4 inputs + 9 gates), mod-5
  correction on a 3-bit integer \(t\in\{0,\dots,7\}\), and the tiny
  elliptic scalar multiplication below; unpinned plus target pins.
* BI: half-adder/XOR, full adder, 2-bit adder chain, mod-5 correction
  (3-bit input, 3-bit output + carry/slack bits), elliptic AND core;
  unpinned plus output pins.
* Elliptic toy verified independently by affine group law over
  \(\mathbb F_3\):
  \(E:y^2=x^3+x+1\), \(\#E(\mathbb F_3)=4\),
  \(G=(0,1)\), orbit \(k\mapsto[k]G\):
  \(0\mapsto O,\ 1\mapsto(0,1),\ 2\mapsto(1,0),\ 3\mapsto(0,2)\), with
  \(O\) encoded as sentinel \((3,3)\) and coordinates as two bits.
  Truncated curve membership is not used: the code computes the group law
  with modular inverses. Relation size: 2 scalar bits \(\to\) 4 output
  bits; TR unpinned \(D=3\) (input bits + AND gate \(p=k_0k_1\)); full
  4-bit target pin adds 4 equality gadgets (\(\times2\) helpers) \(=8\)
  variables, \(D=11\).

**Result:** across all 68 gadget variants, exact active-set enumeration
gives **68/68 exact one-to-one matches** with the expected Boolean/integer
witness relation, **0 spurious**, **0 fractional**, **0 non-Boolean**,
**0 bad LCP residuals**. Examples (expected witnesses vs exact solutions):

| gadget variant | D | solutions = expected | spurious | deg pairs | active-set mult max |
|---|---:|---:|---:|---:|---:|
| `tr_max0_unpinned` | 2 | 2 | 0 | 0-1 | 2 |
| `tr_max0_pinY1` | 4 | 1 | 0 | 2-2 | 4 |
| `tr_min_unpinned` / `pinZ0` / `pinZ1` | 3/5/5 | 4 / 3 / 1 | 0 | 0-1 / 2-3 / 3 | 2 / 8 / 8 |
| `tr_xor_unpinned` / `pinZ0` / `pinZ1` | 4/6/6 | 4 / 2 / 2 | 0 | 0-2 / 4 / 2 | 4 / 16 / 4 |
| `tr_full_adder_unpinned` | 9 | 8 | 0 | 2-4 | 16 |
| `tr_full_adder_pinS0C1` | 13 | 3 | 0 | 7-8 | 256 |
| `tr_mux_unpinned` / `pinY0` / `pinY1` | 7/9/9 | 8 / 4 / 4 | 0 | 1-4 / 3-6 / 3-6 | 16 / 64 / 64 |
| `tr_adder2_chain_unpinned` | 13 | 16 | 0 | 3-6 | 64 |
| `tr_adder2_pinS2_0` / `_1` | 15/15 | 10 / 6 | 0 | 5-8 / 7-8 | 256 / 256 |
| `tr_mod5corr_unpinned` | 5 | 8 | 0 | 0-1 | 2 |
| `tr_mod5corr_pinR0..6` | 7 | 2,2,2,1,1,0,0 | 0 | 2-3 .. None | 4..8 |
| `tr_elliptic_unpinned` | 3 | 4 | 0 | 0-1 | 2 |
| `tr_elliptic_pinQ_k0..k3` | 11 | 1,1,1,1 | 0 | 8-9 | 256-512 |
| `tr_elliptic_pinQ_offcurve` (2 cases) | 11 | 0,0 | 0 | None | 0 |
| `bi_halfadder_xor_unpinned` | 6 | 4 | 0 | 2-2 | 4 |
| `bi_halfadder_pinS1T1` (infeasible) | 6 | 0 | 0 | None | 0 |
| `bi_full_adder_unpinned` | 7 | 8 | 0 | 2-2 | 4 |
| `bi_full_adder_pinS0C1` | 7 | 3 | 0 | 3-3 | 8 |
| `bi_adder2_chain_unpinned` | 9 | 16 | 0 | 2-2 | 4 |
| `bi_adder2_pinS0..7` | 9 | 1,2,3,4,3,2,1,0 | 0 | 3-5 | 8-32 |
| `bi_mod5corr_unpinned` | 14 | 8 | 0 | 4-4 | 16 |
| `bi_mod5corr_pinR0..7` | 14 | 2,2,2,1,1,0,0,0 | 0 | 5-7 .. None | 32-128 |
| `bi_elliptic_unpinned` | 12 | 4 | 0 | 6-6 | 64 |
| `bi_elliptic_pinX0_0` / `_1` | 14/14 | 2 / 2 | 0 | 8-8 | 256 / 256 |

Notes: `tr_full_adder_pin` covers all four `(sum,carry)` pairs with solution
counts `1,3,3,1` (exact preimages); `tr_adder2` unpinned has all 16 input
pairs; pinning high carry gives 10/6 valid inputs; BI 2-bit adder full
target pin gives counts `1,2,3,4,3,2,1,0` (target 7 impossible) and stays
\(D=9\) because output bit rows are replaced by diagonal \(+1\) pin rows;
BI mod-5 correction target counts `2,2,2,1,1,0,0,0`; TR mod-5 integer pin
\(r=0,\dots,6\) gives `2,2,2,1,1,0,0`; elliptic valid targets give one
scalar each and off-curve targets zero.

### 2.2 Coefficient sizes and matrix properties

* All 68 gadget matrices are **lower triangular**, **non-symmetric**,
  with sign-mixed diagonal; `P=false` (0/68), `PD=false` (0/68),
  `monotone (M+M^T PSD)=false` (0/68), `triangular positive diagonal=false`
  (0/68). For each, the exact 1x1 principal minor \(M_{ii}=-1\) at a free
  bit or helper row is already a certificate of non-P, and
  \((M+M^T)_{ii}=-2<0\) certifies non-PD and non-monotonicity. Pinning a
  BI output bit flips its diagonal \(-1\to+1\) and can remove a
  branch row; TR output pins add two diagonal \(-1\) helper rows per bit.
* Exact P-matrix checks by *all* principal minors (Bareiss determinants)
  were run on the small dims where a negative-diagonal certificate was not
  immediate: forward TR full adder \(D=9\) evaluates all 511 nonempty
  principal minors, all \(=1\) (`min_minor=1, checked=511`); SPD 2x2
  checks 3 minors (min 2), SPD 3x3 checks 7 minors (min 2). For SPD
  controls `PD=true`, `symmetric=true`, `PSD=true`.
* Forward TR full adder (all inputs pinned; three triples `000,101,111`
  tested): \(D=9\), unique solution each, P=true, lower-triangular
  positive-diagonal=true, but **PD=false** (witness: leading 5x5 minor of
  \(M+M^T\) is 0) and **PSD=false** (principal submatrix
  `[0,2,3,7,8]` of \(M+M^T\) has det \(-4\)). So even the planted
  P-matrix is not positive definite or monotone; its tractability comes
  from triangularity, not from PD.
* Coefficient growth: max \(|M|=5\), max \(|q|=6\) (TR mod-5 pin,
  \(h=3\) bits); max nnz 40 at \(D=15\). BI 2-bit adder has max
  coefficient 4 at \(D=9\); TR mod-5 unpinned has \(D=5\), max
  coefficient 4, max \(q=5\). All values are charged; a bit-width-\(b\)
  weighted equality has entries like \(2^{b-1}\), so value grows as
  \(O(2^b)\) while bit-length \(h=O(b)\).
* Degeneracy: \(\#\{i:z_i=w_i=0\}\) per solution ranges from 0 to 9
  (max 9 at \(D=11\), `tr_elliptic_pinQ_k1/k2`); active-set multiplicity
  reaches 512 (\(2^9\)) there. Pins add degeneracy: TR output pin adds two
  zero pairs \(l=u=0,\ w_l=w_u=0\) per bit; BI pin of bit to 0 adds
  \(z=w=0\), pin to 1 gives a nondegenerate pair. All 68 gadget solutions
  and all positive-control solutions are integral (minimum positive
  coordinate 1). Among isolated controls, the only fractional solution is
  random seed 0 with denominator 71; the relaxed XOR LP control also has
  the fractional candidate with denominator 2. Exact rational max
  denominator among gadget solutions is 1; Lemke rational bit-length max
  is 4 on gadgets and 8 on random controls.

### 2.3 Fixed-rule pivot measurements

**Exact Lemke (all-ones covering vector, lexicographic ratio).** On the 68
gadget instances: `SOLUTION` 23/68 (all with 0 pivots, exactly the
instances with \(q\ge0\) where \(z=0,w=q\) is already feasible), `RAY`
45/68, `CYCLE` 0, `LIMIT` 0. Ray pivot counts are 1 (31 cases), 3 (8), 5
(5), 7 (1); max pivots 7. Every Lemke `SOLUTION` vector was in the
enumerated solution set (0 mismatches). Importantly, every gadget
instance requiring a nonzero pivot ray-terminated; e.g.
`tr_max0_pinY1` `RAY@1`, `bi_full_adder_pinS0C1` `RAY@3`,
`bi_adder2_pinS7` `RAY@7`, `tr_elliptic_pinQ_k1` `RAY@1`. This is a
failure of the fixed Lemke rule, not a proof of infeasibility (the same
instances have exact solutions by Table B). It is caused by helper rows
with negative diagonal and the all-ones covering vector: in the first
pivot row the entering helper variable has nonnegative coefficients in
all rows, so no blocking row exists. Other covering vectors/initial rows
were not exhaustively searched; the claim is only about this public rule.

**Positive controls.** Forward TR full adder: Lemke `SOLUTION` at 0, 6, 8
pivots for triples `000,101,111`, max rational bits 3; Murty least-index
on `101` gives `SOLUTION` in 4 iterations. SPD2: unique \(z=(1,0)\),
Lemke 2 pivots, Murty 1 iteration. SPD3: unique \(z=(1,0,0)\), Lemke 2
pivots, Murty 1 iteration. No exponential pivot claim is drawn from these
tiny counts.

**Triangular branch-forward (exact).** Matched active-set enumeration on
**68/68** triangular gadget matrices (same solution sets). Max DFS nodes
2857 (`bi_mod5corr_unpinned`, \(D=14\), \(r_{\rm neg}=14\),
\(2^{14}=16384\)); max \(2^{r_{\rm neg}}=16384\); e.g. TR elliptic pin
\(D=11,r_{\rm neg}=10\) needs only 27 nodes because helper pairs prune,
BI mod-5 unpinned needs 2857. \(r_{\rm neg}\) equals unpinned bit rows
plus two per equality/pin gadget pair. Nodes are pruned below \(2^{r_{\rm neg}}\)
in these tiny cases, but the structural worst case is exponential in the
number of unfixed bit rows; the small dimensions here are not a scaling
experiment.

### 2.4 Positive and negative controls

* **Planted positive gadget control:** forward TR full adder with all
  input bits pinned (`000,101,111`): \(D=9\), unique exact solution each,
  P-matrix certified by 511 positive principal minors, triangular
  positive-diagonal, direct forward solve; `000` gives Lemke 0 pivots,
  `101` 6, `111` 8; Murty 4 iterations on `101`.
* **Planted SPD controls:** `spd2` \(M=[[2,1],[1,2]],q=(-2,1)\), unique
  \(z=(1,0),w=(0,2)\); `spd3`
  \(M=[[2,1,0],[1,3,1],[0,1,2]],q=(-2,0,0)\), unique \(z=(1,0,0)\);
  both P/PD/symmetric/PSD true, exact enumeration 1 solution, singular
  masks 0.
* **Signed real `max(0,x)` negative control:** without Boolean pinning,
  using \(x=u-v,\ u,v\ge0,\ uv=0\) gives
  \(M=[[0,1],[1,0]],q=0\): non-P (min minor 0), non-PD/non-monotone;
  active-set enumeration finds only the isolated origin plus two singular
  masks; verified rays \((t,0)\) and \((0,t)\) for \(t\ge0\) give a
  continuum of solutions (two rays). So general-domain max is not a
  unique-solution gadget.
* **Infeasible pin negative control:** BI half-adder pinned `S1T1`
  (requiring \(x+y=3\) with two bits) has expected 0 and exact 0
  solutions; it is not mistaken for a feasible witness.
* **Fractional LP/convex-hull control:** D=12 relaxed complementarity
  encoding of XOR with pin \(z=1\) (free nonnegative \(x,y,z\) with zero
  rows, one dummy row per hull inequality, no per-bit exclusivity).
  Candidate fractional \((x,y,z)=(1/2,1/2,1)\) is an exact LCP solution:
  all inequalities are nonnegative and complementarity holds; it equals
  \(\frac12(0,1,1)+\frac12(1,0,1)\), so it survives any convex
  LP/extended/big-M relaxation of the XOR hull. Integral solutions
  \((0,1,1),(1,0,1)\) also verify. Zero rows/columns make active systems
  singular; this is a continuum, not an isolated enumeration. This is the
  concrete spurious-fractional warning at the target pin.
* **Random LCP controls** (D=6, fixed seeds 20261216..+5, entries iid
  uniform in \(\{-2,-1,0,1,2\}\)): 6 instances; P/PD/triangular-positive
  all false; singular masks 2,5,8,15,6,1 of 64; isolated solutions
  1,0,0,1,0,0; fractional isolated solutions 1 (seed 0,
  denominators 71); Lemke all `RAY` with pivots 1,11,4,1,3,1 and max
  rational bits 3,8,6,3,4,3; deg pairs 0-2. So random/non-structured LCPs
  generically fail tractability and often have singular active sets; the
  exact enumeration here only reports isolated nonsingular-mask solutions.

---

## 3. Compact gadget / target-pin obstruction (verified, with scope)

### 3.1 Local single-helper pin lemma (proved algebraically)

Consider a base LCP in variables \(z\), plus one auxiliary index \(p\)
whose column does not appear in the base rows and whose row is
\[
w_p=a\,(y(z)-t)+\beta z_p,\qquad a\ne0,
\]
where \(y\) is the affine readout and \(t\) the target value. This is the
most general scalar one-index equality helper.

* If \(\beta>0\) (required diagonal sign for a P-matrix/PD helper), then
  for every base-feasible \(z\) with \(y(z)\ne t\), setting
  \(z_p=-a(y-t)/\beta>0\) gives \(w_p=0\), \(z_pw_p=0\), and leaves all
  base rows unchanged (column \(p\) zero). Thus the pin excludes *nothing*:
  it cannot enforce a two-sided equality.
* If \(\beta=0\), feasibility requires \(a(y-t)\ge0\): only a one-sided
  inequality, not equality.
* If \(\beta<0\), feasibility requires \(a(y-t)\ge0\) for some
  \(z_p\ge0\); on the strict side \(z_p=0\) and
  \(z_p=a(y-t)/(-\beta)\) both solve complementarity, so one negative
  helper enforces one side but is non-unique unless paired with the
  opposite helper. Our TR/BI pin gadget uses two indices with
  \(\beta=-1\) and opposite \(a\), which forces \(y=t\) and \(l=u=0\)
  uniquely, at the cost of two negative diagonal entries and two
  degenerate zero pairs.

**Conclusion (general for single-index equality helpers):** a sound
two-sided output equality pin cannot be implemented by a single
positive-diagonal auxiliary index; at least one nonpositive-diagonal row
is necessary. Therefore adding an output pin by an auxiliary equality
gadget necessarily destroys the P-matrix/PD property of the extended
matrix. (If target bits are explicit variables, pinning them by replacing
their own row with \(w_i=z_i-b\) avoids helpers and can keep diagonal
\(+1\); our BI output-bit pins do this.)

### 3.2 Free-bit rows force the sign-mixed class (verified for TR/BI)

In both encodings every free bit has row \(w_i=1-z_i\), i.e. diagonal
\(-1\). Therefore a faithful inverse gadget with at least one free input
can *never* be a P-matrix, PD, monotone, or positive-triangular matrix in
these encodings: the exact 1x1 principal minor \(-1\) refutes P and the
diagonal of \(M+M^T\) is negative. TR output pin helpers add further
\(-1\) diagonals; BI equality helpers also have \(-1\) diagonals.
Empirically across all 68 gadget variants: P/PD/PSD/positive-triangular
are 0/68 (Table A of the output), while the same gadgets are exact with
zero spurious solutions. The only instances in the positive-triangular
P-class are forward-evaluation controls where *all* inputs are pinned to
constants—which removes the inverse search problem.

Thus unpinned vs pinned comparison is:

* **unpinned inverse:** exact, no spurious solutions; lower triangular with
  negative rows for free bits; not P/PD/monotone/triangular-positive; exact
  branch-forward cost exponential in free bits; Lemke with ones returns the
  trivial zero solution when \(q\ge0\) (e.g. all-zero input) but that is
  not a solver for a nontrivial target.
* **input-pinned forward:** P-matrix, triangular positive diagonal,
  unique solution, linear-time forward solve; but inputs (the scalar/witness)
  are given, so this is not the inverse problem.
* **output-pinned inverse:** target pin either adds \(+1\) explicit-bit
  rows (BI; free inputs and equality helper rows remain \(-1\)) or
  two \(-1\) helpers per bit (TR); exact relation with no spurious
  solutions in both encodings; degeneracy increases (up to 9 zero pairs
  and 512 active-set multiplicity at \(D=11\)); Lemke rays on nontrivial
  pins; no P/PD solver.

**Scope caveat.** The lemma is about single-index equality helpers and the
sign-mixed claim is about the TR/BI orthogonal encodings. It is not a
theorem that no clever different LCP formulation of Boolean arithmetic
could be P-matrix or have polynomial pivots. In particular one could try
to hide bit exclusivity in a different variable ordering or use an
unbounded-variable reformulation; this study did not classify all possible
LCP formulations. It does establish that in the natural exact
orthogonal/equality formulations, faithfulness and the standard tractable
matrix classes are mutually exclusive once inputs are free or target pins
are added, and that the fixed Lemke rule fails by ray termination on the
pinned instances.

---

## 4. Cost accounting and stopping rule

Let \(D\) be LCP dimension, \(h\) the coefficient bit-length, \(J\) the
pivot count of a dense dictionary/pivot method, and \(r\) the number of
exceptional/branch rows (here negative-diagonal rows; worst case
free/unpinned bits plus helper pairs).

**Compilation / preprocessing.** Building TR/BI rows is \(O(D+\text{nnz})\)
integer operations and \(O(D^2h)\) bits of dense storage (or \(O(\text{nnz}\,h)\)
sparse). It must be charged as \(C_{\rm compile}\):
\(C_{\rm compile}\) includes constructing gates/equalities, selecting
ordering, allocating the matrix, and forming
\(q(Q)=q_0+\sum_jQ_jq_j\) (same \(M\); only \(q\) changes per target).
Coefficient magnitudes are not hidden: binary-weight equalities and
big-M conditional rows have entries up to \(O(2^b)=O(n)\) for a \(b\)-bit
compiled arithmetic block, while \(h=O(b)=O(\log n)\). In our toys
\(|M|\le5,|q|\le6,h\le3\); for \(b\)-bit weights values grow like
\(2^{b-1}\), so both value growth and the \(h\)-bit arithmetic cost are
charged. No uncharged preprocessing table is used.

**Dense pivot / Lemke accounting.** With \(J\) pivots and \(O(D^2)\)
dictionary updates per pivot on exact rationals with bit-length
\(\operatorname{poly}(D,h)\),

\[
T_{\rm pivot}=C_{\rm compile}+O\!\big(J\,D^2\,\operatorname{poly}(h)\big)
\quad\text{(bit operations; plus initial factorization/certification)}.
\]

Memory is \(O(D^2\operatorname{poly}(h))\) bits for the dictionary plus
\(O(D^2h)\) for \(M\). In the toys `max_bits` in Lemke is at most 4 on
gadgets (8 on random controls); exact arithmetic avoided all numerical
precision error. However \(J\) is not bounded by any polynomial here:
the fixed Lemke rule returned `RAY` on 45/68 gadget instances (pivots
1-7) and succeeded only trivially (0 pivots), so the \(O(JD^2)\) route
has no certified terminating \(J\) and cannot be counted as a solver.

**Exception / branch accounting.** If the solver enumerates \(r\)
exceptional complementarity choices (here branch on \(r_{\rm neg}\)
negative-diagonal rows),

\[
T_{\rm branch}=C_{\rm compile}+O\!\big(2^r\,P(D,h)\big),
\]

where \(P(D,h)\) is the exact cost of forward substitution and residual
verification (with dense exact arithmetic \(P=O(D^2\operatorname{poly}(h))\)
or sparse \(O(\text{nnz}\operatorname{poly}(h))\)). The exact
active-set oracle is the special case \(O(2^D P(D,h))\). `r_neg` equals
the number of unpinned bit rows (TR: free input bits; BI: all unpinned
bits) plus \(2\) per pin/equality helper pair. Measured branch nodes
(matched enumeration 68/68): max 2857 for \(D=14, r_{\rm neg}=14\), far
below \(2^{14}\) because helper pairs prune, but the structural worst
case remains \(2^{r_{\rm neg}}\); for an inverse scalar-multiplication
circuit with \(b\approx\log_2 n\) free scalar bits, even the free-bit
factor is \(2^b\approx n\), far above the Sec. 3 threshold
\(2^{b/3+o(b)}\). Tiny \(D\le15\) measurements do not establish any
scaling advantage; they do establish the exponential shape of the only
exact structural solver.

**Verification.** Given candidate \((z,w)\), exact verification is
\(O(\text{nnz}+D)\) rational operations to check \(w=Mz+q\), nonnegativity,
\(z_iw_i=0\), then decode bits/readouts and check the Boolean/arithmetic
relation (plus the usual elliptic/semantic check if composed). This is
cheap relative to solving and was performed for every enumerated
solution (`bad_lcp=0`, 68/68 relation matches). Exact rationals remove
precision risk at toy scale, but bit-length growth in dense elimination is
charged by \(\operatorname{poly}(h)\); if precision/size exceeded a budget
one must stop, and no precision failure occurred only because all toys are
tiny.

**Stopping-rule tally (Priority 9).**

1. *Spurious solutions:* absent in exact TR/BI gadgets (0/68 spurious,
   0 fractional, 0 non-Boolean); **present** in the relaxed convex-hull/LP
   control at the target pin, \((1/2,1/2,1)\). Stopping rule triggers for
   any formulation that relies on convex/LP/big-M relaxation without
   per-bit exclusivity or a unique integral optimum.
2. *Endpoint constraint destroys tractability:* verified all 68 gadget
   matrices P/PD/monotone/positive-triangular false; forward input-pinned
   controls are P/positive-triangular true, but output pin helpers have
   negative diagonal; single-helper lemma proves a two-sided pin cannot
   stay P/PD via an auxiliary index. Stopping rule triggers for claiming a
   certified P/PD/triangular solver for the pinned inverse.
3. *Pivot trajectories:* fixed exact Lemke rays on 45/68 gadget instances
   (including every nonzero-pivot gadget), no successful nonzero-pivot
   trajectory; branch-forward exact but exponential in \(r_{\rm neg}\).
   Stopping rule triggers for bounded/exponential pivots or no guaranteed
   solver. No claim of exponential pivot growth at cryptographic scale is
   made from tiny instances; the exponential branch count is structural.
4. *Precision:* exact arithmetic toys show no precision failure (max 4
   rational bits on gadget Lemke), but coefficient magnitude grows
   \(O(2^b)\) and dense exact rationals grow with \(D,h\); charged, not
   tested beyond toys.
5. *Executable tractability:* forward input-pinned TR is an executable
   linear-time forward solver, but it is not the inverse problem. The
   inverse/pinned LCPs have no executable tractable solver in the tested
   classes; P-matrix/PD are false for all gadget matrices. Stopping rule
   triggers for lack of an executable certified tractability route.

**Final assessment.** Within the finite scope, Priority 9 is
**negative/stopped**: the complementarity exclusivity does eliminate
fractional mixtures when each bit gets its own \(w_i=1-z_i\) row, and the
TR/BI gadgets are exact one-to-one (68/68), but the resulting matrices are
sign-mixed triangular outside P/PD/monotone classes; sound target pins
introduce negative-diagonal helper rows; fixed Lemke with ones
ray-terminates on all nontrivial pinned gadgets in this sample; and the
only exact structural solver is exponential branching in the unfixed bit
rows. No compact certified pivot algorithm, no polynomial pivot bound, and
no \(O(n^{1/3})\) or ECDLP claim follows.

---

## 5. Reproduction and file list

```
python complementarity_pivot_toy.py > complementarity_pivot_output.txt
```

The output is deterministic except for the `runtime_internal_sec=` line
(two runs matched line-for-line otherwise). The final run took 4.6 s
internal / 5.5 s wall (repeats about 4.6-5.9 s internal). The script
prints:

* elliptic curve group-law sanity check;
* 68-row Tables A (coefficients/matrix properties), B (exact active-set
  enumeration, Boolean/spurious checks, Lemke), C (exact triangular
  branch-forward counts) with all target-pin variants;
* positive controls (forward TR P-matrix, SPD2/SPD3 with Murty/Lemke);
* negative controls (signed max rays, fractional LP XOR at pin, infeasible
  pin, six fixed-seed random LCPs);
* summary tally and stopping-rule notes.

**Caveats.** All gadgets are tiny (\(D\le15\), 2-4 input bits); results
are finite verified facts, not an impossibility theorem for all
complementarity encodings. The random controls are \(D=6\), six fixed
seeds. The elliptic gadget is \(E/\mathbb F_3\) of order 4 with sentinel
encoding for \(O\), used only as a tiny arithmetic relation; no
cryptographic elliptic instance or scalar-bit scaling was attempted. The
Lemke negative result is specific to the documented fixed rule
(all-ones covering vector, lexicographic perturbation, initial
lexicographic minimum); no exhaustive search over pivot rules or covering
vectors was performed. No O(n^(1/3)) algorithm, subexponential ECDLP
claim, or cryptographic-scale resource estimate is made.

## Audit note (`COMPLEMENTARITY_PIVOT_AUDIT.md`, negative/stopped verdict stands)

All reproduces except runtime:68 gadgets35TR+33BI,D2-15,max32768 masks,max|M|5,
max|q|6,h<=3;68/68 witness one-to-one,0 spurious/fractional/non-Boolean/bad
residual,target pins match; all matrices lower-triangular non-symmetric sign-mixed
diagonal/P/PD/monotone/positive-triangular false with exact negative-diagonal1x1
certs. Forward-TR control all511 principal minors=1; M+M^T leading5x5 minor0;
submatrix[0,2,3,7,8] det-4 (PD/PSD false); SPD controls verified. Exact Lemke
23/68 solution all trivial0-pivot q>=0;45/68 RAY pivots1:31,3:8,5:5,7:1, no
cycles;36 rays feasible,9 infeasible pins. Branch-forward68/68,max2857 nodes vs
max2^r_neg=16384. Fractional LP XOR-pin(1/2,1/2,1) exact LCP solution zero
slacks; signed-max rays/six random controls reproduce. Runtime6.936s loaded/
1.951s warm vs4.602 recorded. Corrections:
1. Single-helper lemma proof sign gap: beta>0,a(y-t)>0 gives z_p=-a(y-t)/beta
   negative not>0. Correct: z_p=0 if s=a(y-t)>=0 (w_p=s>=0), z_p=-s/beta>0 if
   s<0 (w_p=0). Conclusion true.
2. False pointwise 2^r_neg pruning claim:36/68 TB_nodes>2^r_neg since internal
   nodes included (63 vs8,11 vs4); leaves<=2^r_neg,total nodes<=2^(r_neg+1)-1;
   log max2^14 masks mislabels branch bound; max active masks2^15=32768.
3. RAY wording: bi_adder2_pinS7 cited "same instances exact solutions" is
   infeasible(0 solutions);9/45 RAY instances infeasible. First-pivot helper
   explains31 one-pivot rays not14 multi-pivot.
4. Formalization scope: fixed(M,q0,{q_j})/same M only q changes holds per fixed
   pin pattern; BI explicit-bit pins flip M_ii -1->+1 vs unpinned, TR pins add
   helpers.
5. Scope/cost: 1-4 input bits not2-4(tr_max0 1bit); "isolated origin" on both
   rays; sparse bit-complexity/memory poly(D,h), basis det bit-length
   O(D(h+log D)); "J not bounded by any polynomial" -> no polynomial bound
   certified; "0 non-Boolean" covers designated bit/readout vars not TR mod-5
   gates; positive-triangular false by negative diagonal not principal-minor cert;
   exact gadgets pass spurious test, global stop rests on class loss/Lemke rays/
   no executable tractable inverse solver. No O(n^(1/3))/ECDLP claim.
