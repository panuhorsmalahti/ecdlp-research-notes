# PSD rigidity option: exact finite Gram-completion study (Priority 5)

**Date:** 16 Dec 2026
**Scope:** Priority 5 ("Unique completion through positive-semidefinite
rigidity") of `CODEX_NEXT_IDEAS_6.md`, the accounting standard in its Sec. 3,
and frontier context in `RESEARCH_LOG.md` through Sec. 195, including the
relaxation context of Sec. 157 (integral extended formulations), Sec. 177
(complementarity pivot toy), and the earlier SOS rejection study (Sec. 74).
**Files:** `PSD_RIGIDITY_OPTION.md`, `psd_rigidity_toy.py`,
`psd_rigidity_output.txt` (593 lines).
**Exact command:** `python psd_rigidity_toy.py > psd_rigidity_output.txt`
(Python 3.13.14, deterministic; no randomness outside fixed seeds; no
third-party packages; all arithmetic is `fractions.Fraction`).
**Measured runtime:** 4.07 s internal / about 4.2 s wall on this machine
(repeats 3.3-4.1 s internal; output records `runtime_internal_sec`; well under
2 min). Two reruns have identical non-timing output (only the two timing
lines differ).
**Independent audit:** pending.

**Verdict: negative for the tested direct Gram-slice formulation; persistent
flexible PSD completions appear already in tiny pinned circuits, triggering
the priority's own stopping rule.** Exact rational alternatives show that a
unique Boolean witness does not imply a unique PSD completion. For example,
the complete pinned circuit `CIRC_sel_unique_bool_flex` has one Boolean
witness but an explicit rank-2 rational PSD completion, and its admissible
PSD face has positive dimension (`dim K = 3`, reduced affine dim 1). Positive
controls (including `AND_pin_z1`, `HA_pin_c1`, `CIRC_add1_2bit`, planted
rank-2 Gram controls and several fixed-seed random pin controls) do admit
exact kernel-1 or reduced-face uniqueness certificates, so the negative
finding is not an artifact of the certificate search. No `O(n^(1/3))`
algorithm or ECDLP claim results; this is a finite toy study at `D <= 9`
(main gadget table `D <= 5`).

---

## 1. Formalization

### 1.1 Gram representation via a reference vector

Let there be one reference vector `v_0` and `n` Boolean wire vectors
`v_1,...,v_n` in some real inner-product space. Their Gram matrix `G` has
dimension `D = n+1` and satisfies `G >= 0` (PSD). For a Boolean assignment
`x in {0,1}^n`, the **rank-one target** is

\[
G(x) = \begin{pmatrix}1\\ x\end{pmatrix}\begin{pmatrix}1& x^T\end{pmatrix},
\qquad G_{00}=1,\quad G_{0i}=G_{ii}=x_i,\quad G_{ij}=x_ix_j.
\]

The affine constraints `A(G)=a` imposed in this study are:

* reference normalization `G_00 = 1`;
* Boolean idempotence for every wire `i`: `G_ii = G_0i`;
* exact quadratic gate identities linearized on the Gram matrix:

\[
\begin{array}{c|c}
\text{gate}&\text{affine constraint on }G\\ \hline
z=x\land y & G_{0z}=G_{xy}\\
z=x\oplus y & G_{0z}=G_{0x}+G_{0y}-2G_{xy}\\
z=x\lor y & G_{0z}=G_{0x}+G_{0y}-G_{xy}\\
z=\neg x & G_{0z}=G_{00}-G_{0x}\\
z=a+s(b-a) & G_{0z}=G_{0a}+G_{sb}-G_{sa}
\end{array}
\]

* pins `G_0i = b` for `b in {0,1}` (and linear integer relations, e.g. the
  ripple-carry value equation if used).

The PSD feasible set is the affine slice

\[
\mathcal P=\{G\in\mathbb S^D: G\succeq 0,\ A(G)=a\}.
\]

**Rank-one completeness.** On a rank-one target, `G_00=1` gives
`G = vv^T` with `v_0=1` (up to sign), and `G_ii=G_0i` gives
`v_i^2=v_i`, so every `v_i` is in `{0,1}`. Conversely every Boolean witness
gives a rank-one feasible `G`. Thus **exhaustive enumeration of all `2^n`
wire assignments tests every rank-one PSD completion**; there are no other
rank-one completions.

### 1.2 Exact slack decomposition and non-uniqueness criterion

For any feasible PSD `G`, set `x_i := G_0i`. Then `x_i in [0,1]` by Cauchy-
Schwarz (`G_00=1`, `G_ii=G_0i`). Writing

\[
G=\begin{pmatrix}1&x^T\\ x&X\end{pmatrix},\qquad
S:=X-xx^T,
\]

Schur complement gives the exact bijection

\[
\boxed{\ G\succeq0,\ A(G)=a
\quad\Longleftrightarrow\quad
x\in[0,1]^n,\ S\succeq0,\ S_{ii}=x_i(1-x_i),\
G_{ij}=x_ix_j+S_{ij}\ (i,j\ge1),\ A(G)=a.\ }
\]

Here `S` is an orthogonal-component covariance matrix; `S_ij` absorbs the
difference between the nonlinear Boolean product and the Gram entry. In
particular:

* if all `x_i in {0,1}`, then `S_ii=0` and PSD forces `S=0`; the completion is
  the unique rank-one `G(x)`;
* a **fractional PSD completion** is exactly a feasible pair `(x,S)` with some
  `x_i not in {0,1}` (equivalently `S != 0`);
* the linearized gate equations are satisfied by fractional `x` precisely
  because `S` can supply the non-multiplicative slack (e.g. `S_xy` in the AND
  constraint). This is the mechanism behind every flexible instance below.

### 1.3 Dual stress certificates and rational certification

A **dual stress** is a matrix in the span of the affine constraints,

\[
\Omega = \mathcal A^*(y)=\sum_k y_k\,C_k,\qquad
\langle C_k,G\rangle_F = c_k\!\cdot\! G,
\]

where `(C_k,b_k)` are the constraint functionals and `b=A(G)`. If

\[
\Omega\succeq0,\qquad \langle\Omega,G^*\rangle=0
\quad(\text{equivalently }\Omega G^*=0),
\]

then for every feasible `G`,

\[
\langle\Omega,G\rangle=\sum_k y_k b_k=\langle\Omega,G^*\rangle=0.
\]

Both `Omega` and `G` are PSD, so `Omega G = 0`; hence
`range(G) subset ker(Omega)`. Consequences used here:

* if `dim ker(Omega)=1`, every feasible completion has range inside the line
  `span(v*)`; normalization `G_00=1` forces `G=G*`. This is an exact
  **kernel-1 uniqueness certificate**;
* if `dim ker(Omega)=k>1`, every feasible `G` is of the form `G=U H U^T` with
  `H` symmetric `k x k` and `U` a basis of `K=ker(Omega)`. We then compute the
  exact affine dimension of the constraints restricted to `Sym(K)`; dimension
  0 proves uniqueness within that face (used for planted rank-2 controls);
* a non-zero feasible `G_alt != G*` (exact rational) disproves uniqueness
  regardless of stress.

The code verifies certificates exactly: `Omega` is symmetric, PSD by rational
LDL (no float), annihilates every target/alternative (`Omega G=0`), and the
computed rational multipliers `y` reconstruct `Omega = sum_k y_k C_k`.
Rational bit lengths are reported for constraints, alternatives, `Omega`, and
`y`.

**Minimum kernel dimension.** Let `K_span` be the span of ranges of all
exhibited feasible completions (targets plus alternatives). Every stress
annihilating the slice must contain `K_span` in its kernel, so
`dim ker(Omega) >= dim K_span`. Also, if the residual dual matrix space has
maximum possible rank `r_ub`, then any PSD stress in it has rank at most
`r_ub`, so `dim ker(Omega) >= D - r_ub`. We compute `r_ub` exactly for dual
dimension `<=3` by evaluating all minors on the grid `{0,...,D}^p` (any
nonzero minor of degree `<=D` cannot vanish on a `(D+1)^p` grid, so the
observed maximum rank is the exact maximum rank over the whole linear span).
Matching lower bound and an exhibited stress gives the exact minimum kernel
dimension stated in the output. One subtlety is worth recording: the minimum
stress kernel dimension from `A*` can **exceed** `dim K_span`, because the
constraint span may not contain a stress of rank `D - dim K_span`
(`MUX_pin_s0_z1`: `dim K_span=2`, exact minimum stress kernel dimension 3).

### 1.4 Recovery and Boolean enumeration

If the completion is unique, `G*` determines the Boolean wire vector
`x=(G_{01},...,G_{0n})` directly (row 0), so recovery is immediate. If the
slice leaves `r` independent Boolean parameters, add a `2^r` enumeration when
that is sufficient; the output reports `r_bool = ceil(log2(#rank-one
completions))` and the per-instance `2^r` value. When a continuous fractional
face is present, Boolean enumeration alone does not remove it: `CIRC_sel` has
`r_bool=0` yet a concrete rank-2 completion and a positive-dimensional PSD
face.

### 1.5 Distinction from earlier SOS rejection, integral formulations, and complementarity

* **SOS / polynomial-calculus rejection (Sec. 74).** That study considered
  finite-field and modular congruence semantics, degree-bounded
  Positivstellensatz/Lasserre refutations, and found finite-field SOS vacuous
  and real grid SOS requiring degree `Theta(B)`. The present study is not a
  degree-bounded SOS proof of a modular equation. It is a single Gram lift of
  exact Boolean quadratic gate identities on tiny complete circuits, with an
  explicit semidefinite dual stress and an exact rank/face classification.
  No claim about untested higher Lasserre levels is made.
* **Integral extended formulations (Sec. 157, audit Sec. 160).** That work
  studied LP/convex-hull formulations of scalar arithmetic, local hull
  intersection, facet counts, and LP integrality gaps/fractional vertices.
  Here the object is an affine slice of the **PSD cone**: feasible points are
  higher-rank Gram matrices, not fractional vertices of a polytope; the
  uniqueness mechanism is a PSD dual stress collapsing the range to a small
  kernel, not a facet-defining inequality. The failure mode is analogous
  (local quadratic identities admit fractional/high-rank completions), but the
  object and certificate are different.
* **Complementarity pivots (Sec. 177, audit pending).** That study found
  spurious fractional LCP points such as `(1/2,1/2,1)` at an XOR pin and
  classified pivot/principal-minor failure. The present XOR PSD example has
  fractional `x=1/2` as well, but the certificate question is completely
  different: a semidefinite dual stress `Omega=A*(y)` and kernel dimension,
  not P-matrix/Lemke pivoting. The shared lesson is that local gate encodings
  alone do not give global integrality/rigidity.

---

## 2. Exact method and implementation checks

`psd_rigidity_toy.py` contains only exact rational arithmetic
(`fractions.Fraction`) and deterministic logic:

* `psd_rank_exact`: rational LDL without pivoting; PSD iff all diagonal
  pivots are nonnegative and zero pivots have zero residual row/column; rank
  equals the number of positive pivots. Self-test: 11/11 matrices passed.
* Exact RREF/nullspace/row-space tests: 2/2 passed; rank-one Boolean
  truth-table checks for AND/XOR/HA/MUX passed.
* All rank-one completions: brute force over all `2^n` wire assignments
  (`n<=8`, so at most 256 checks per instance), each checked against every
  affine constraint exactly.
* Alternatives: supplied as exact `(x,S)` rational lifts or direct rational
  matrices; code asserts exact constraint satisfaction, exact PSD, and
  inequality from every target. Every flexible instance has an exact
  alternative matrix printed in output Section 2.
* Dual stress: exact nullspace in multipliers `y` of the equations
  `(sum y_k C_k) w = 0` for a basis of the span of known feasible ranges;
  residual `Omega` matrices are reduced to an exact basis; a deterministic
  search over integer coefficient vectors (sign preserved) plus fixed-seed
  random coefficients checks exact PSD; exact rank upper bound on the dual
  span gives a lower bound on stress kernel dimension.
* Hints: three precomputed exact stress matrices are embedded as hints:
  `XOR_pin_x1_y0` and `CIRC_add1_2bit` (found by deterministic rational
  coefficient search, then exact verified), and `FA_pin_s1_cout1` (found by
  approximate eigensolver exploration in an earlier scratch run, rounded and
  scaled to an exact integer matrix, then exact verified here). The
  `FA_pin_s1_cout1` hint is the only use of numerical discovery; it is
  explicitly labeled as "hint" in the output and is independently checked
  exactly (PSD rank, `Omega G=0`, `Omega=sum y C`). No floating-point PSD
  verdict is used anywhere.

Output Sections: 0 self-tests; 1 per-instance exact results; 2 exact
alternative matrices; 3 exact dual stress matrices and `y` multipliers; 4
size/precision/cost table; 5 accounting mapping and runtime.

---

## 3. Results

There are **24 instances** (17 gadget/circuit instances, 4 fixed-seed random
pin controls, 3 non-Boolean Gram controls). **12 have a unique PSD completion
and 12 are non-unique** under the exact criteria above.

### 3.1 Exact summary table (from output Section 4)

Columns: `D=n_wires+1`; `n` Boolean wires; `m` constraints; `rankA` affine
constraint rank; `affdim = D(D+1)/2 - rankA`; `#bool` rank-one completions;
`r_bool=ceil(log2(#bool))`; `k_span` span dimension of exhibited feasible
ranges; `min_kdim` exact minimum stress kernel dimension; `stress_rank`;
`alt_rank`; `bits(c/a/s/y)` maximum numerator/denominator bit lengths of
constraint data / alternative / stress / multiplier `y`.

```text
name                        D  n   m rankA affdim #bool r_bool k_span min_kdim stress_rank alt_rank  bits(c/a/s/y)
AND_free                    4  3   5     5      5     4      2      4        4     0(triv)        2  1/2/0/0
AND_pin_z1                  4  3   6     6      4     1      0      1        1           3        -  1/0/3/3
AND_pin_z0                  4  3   6     6      4     3      2      3        3           1        2  1/2/1/1
XOR_free                    4  3   5     5      5     4      2      4        4     0(triv)        4  2/3/0/0
XOR_pin_z1                  4  3   6     6      4     2      1      2        2           2        2  2/2/3/3
XOR_pin_z0                  4  3   6     6      4     2      1      2        2           2        2  2/2/2/3
XOR_pin_x1_y0               4  3   7     7      3     1      0      1        1           3        -  2/0/4/4
MUX_free                    5  4   6     6      9     8      3      5        5     0(triv)        5  1/3/0/0
MUX_pin_s0_z1               5  4   8     8      7     2      1      2        3           2        2  1/2/3/3
MUX_forward_a1b0s1          5  4   9     9      6     1      0      1        1           4        -  1/0/3/3
HA_free                     5  4   7     7      8     4      2      5        5     0(triv)        5  2/4/0/0
HA_pin_c1                   5  4   8     8      7     1      0      1        1           4        -  2/0/3/3
HA_pin_s1_c0                5  4   9     9      6     2      1      2        2           3        2  2/2/3/3
HA_forward_a1b1             5  4   9     9      6     1      0      1        1           4        -  2/0/4/4
RAND_HA_pin_a1s0            5  4   9     9      6     1      0      1        1           4        -  2/0/4/3
RAND_HA_pin_b1c0            5  4   9     9      6     1      0      1        1           4        -  2/0/3/3
RAND_HA_pin_a1s1            5  4   9     9      6     1      0      1        1           4        -  2/0/4/4
RAND_HA_pin_s1              5  4   8     8      7     2      1      2        3           2        -  2/0/3/3
FA_pin_s1_cout1             9  8  16    16     29     1      0      1        1           8        -  2/0/8/8
CIRC_add1_2bit              6  5  11    11     10     1      0      1        1           5        -  2/0/4/3
CIRC_sel_unique_bool_flex   6  5  11    11     10     1      0      3        3           3        2  2/2/3/3
CTRL_simplex3               3  0   6     6      0     1      0      2        2           1        -  2/0/2/2
CTRL_boundary_unique3       3  0   4     4      2     1      0      2        2           1        -  1/0/1/1
CTRL_flexible2              2  0   2     2      1     1      0      2        2     0(triv)        2  1/1/0/0
```

All 24 entries have `exact_kd = true`: the minimum stress kernel dimension is
matched by an exact lower bound and an exact rational PSD stress (or by
`Omega=0` when the primal span is already full `D`). The table's
`min_kdim` is exact in every row.

### 3.2 Positive rigid controls and unique completions

* **Boolean inverse uniqueness with exact kernel-1 stress:**
  `AND_pin_z1` (`z=1` forces `x=y=1`; kernel dim 1; stress rank 3 in `D=4`),
  `XOR_pin_x1_y0` (two pinned inputs determine `z`; kernel dim 1),
  `MUX_forward_a1b0s1` (forward control), `HA_pin_c1` (carry `c=1` alone
  recovers `a=b=1, s=0`; kernel dim 1), `HA_forward_a1b1`, random pin controls
  `RAND_HA_pin_a1s0`, `RAND_HA_pin_b1c0`, `RAND_HA_pin_a1s1` (all kernel dim 1).
  `FA_pin_s1_cout1` (`D=9`) has one Boolean witness and a kernel-1 integer
  stress with rank 8 (hint verified exactly); `CIRC_add1_2bit` (`D=6`) has
  one Boolean witness and a kernel-1 stress of rank 5.
* **Planted non-Boolean rigid controls:** `CTRL_simplex3` pins all entries of
  the equilateral rank-2 Gram (`D=3`, affine dim 0); its dual stress is the
  rank-1 projector onto the kernel line, kernel dimension 2 = rank `G*`, and
  the constraints on `Sym(K)` have reduced affine dimension 0. The same holds
  for `CTRL_boundary_unique3`: only diagonal entries and `G_01=0` are pinned,
  while `G_02,G_12` are free; `G_22=0` plus PSD forces row/column 2 to be zero,
  so the known rank-2 Gram is the unique PSD completion. Both show the
  kernel-`k` face-reduction branch of the certificate test.

### 3.3 Deliberately flexible instances and explicit alternatives

* **Unconstrained gadgets** `AND_free`, `XOR_free`, `MUX_free`, `HA_free`:
  all have multiple rank-one completions (4, 4, 8, 4 respectively), a
  full-rank rational alternative (ranks 2, 4, 5, 5), `K_span = D`, and **no
  nonzero PSD stress** (`Omega=0` only). Thus their exact minimum stress
  kernel dimension is `D` (4, 4, 5, 5). For example `AND_free` has the rank-2
  alternative
  `G=[[1,1/2,1/2,1/2],[1/2,1/2,1/2,1/2],[1/2,1/2,1/2,1/2],[1/2,1/2,1/2,1/2]]`
  (`x=y=z=1/2`, all `S_ij=1/4`).
* **Pinned gadgets with spurious fractional completions:**
  `AND_pin_z0`, `XOR_pin_z1`, `XOR_pin_z0`, `MUX_pin_s0_z1`,
  `HA_pin_s1_c0`, `RAND_HA_pin_s1` are non-unique both because of multiple
  rank-one witnesses and because of explicit fractional alternatives. Their
  exact minimum stress kernel dimensions are 3, 2, 2, 3, 2, 3 respectively.
  For `XOR_pin_z1` with pins `z=1`, the alternative has `x=y=1/2` (`S_xy=-1/4`)
  and rank 2, despite both Boolean witnesses having `x,y in {0,1}`:
  `G=[[1,1,1/2,1/2],[1,1,1/2,1/2],[1/2,1/2,1/2,0],[1/2,1/2,0,1/2]]`.
  This is the direct PSD analogue of the XOR fractional relaxation seen in
  Sec. 177/§157, now with an exact PSD matrix and exact dual stress.
* **`MUX_pin_s0_z1` face subtlety:** feasible ranges span only a 2-dimensional
  subspace (`x_a=1` and `x_s=0` are forced by the pins/gate, leaving only
  `b`), but the residual dual space consists of matrices that are block
  `1 x 1` plus `1 x 1`, so its maximum possible rank is 2 in `D=5`; every
  stress has kernel dimension at least 3 (exhibited stress rank 2, kernel 3).
  Thus `min_kdim=3 > K_span=2` is exact, not a search failure.
* **Random pin control `RAND_HA_pin_s1`:** two Boolean witnesses; residual
  stress rank 2, kernel dimension 3; `exact_kd` true via the dual-span rank
  bound.

### 3.4 Key stopping-rule instance: complete pinned circuit with unique Boolean witness but flexible PSD completion

`CIRC_sel_unique_bool_flex` (`D=6`, wires `[z,x,y,n,w]`) is the complete
pinned circuit

\[
z=x\oplus y,\qquad n=\neg y,\qquad w=x\land n,\qquad z=1,\quad w=0.
\]

It has **exactly one rank-one/Boolean witness**
`(z,x,y,n,w)=(1,0,1,0,0)`, so `r_bool=0` and exact Boolean recovery gives the
unique inputs `(x,y)=(0,1)`. Nevertheless the rank-2 rational PSD completion
with `z=1, w=0, x=y=n=1/2` and slack
`S_xy=-1/4, S_xn=-1/4, S_yn=+1/4` satisfies all constraints and is PSD:

```text
[1,   1,   1/2, 1/2, 1/2, 0]
[1,   1,   1/2, 1/2, 1/2, 0]
[1/2, 1/2, 1/2, 0,   0,   0]
[1/2, 1/2, 0,   1/2, 1/2, 0]
[1/2, 1/2, 0,   1/2, 1/2, 0]
[0,   0,   0,   0,   0,   0]
```

The exact residual dual stress has rank 3, kernel dimension 3, and the
affine constraints restricted to `Sym(K)` have reduced affine dimension **1**
(`dim K=3`, rank 5 on `Sym(K)`), i.e. a positive-dimensional segment of PSD
completions. This is the precise separation demanded by the task:
**unique Boolean witness does not imply unique PSD completion**. The circuit
is complete (all gates and output pins specified), tiny (`D=6`), and triggers
the Priority-5 stopping rule ("persistent flexible completions in complete
pinned circuits"). The contrast with `CIRC_add1_2bit` (same size `D=6`, unique
Boolean and unique PSD) shows that rigidity is problem-specific and not simply
a size effect.

---

## 4. Cost accounting

For the matrix dimension `D`, Boolean wire count `n=D-1`, affine constraints
`m`, symmetric variable count `N=D(D+1)/2`, and exact bit length `L`:

\[
T_{\text{formulation}}+T_{\text{dual discovery}}+T_{\text{PSD solve}}
+T_{\text{cert}}+T_{\text{recovery}}
\quad(+\ 2^{r_{\text{bool}}}\text{ if finite Boolean parameters remain}).
\]

Toy measurements (per-instance exact results and sizes are in output Sections
1 and 4):

* **Formulation:** `D=2..9`; `m=2..16`; `N=3..45`; `rankA` and `affdim` in
  the table. Building constraints is linear in the number of gates/pins; all
  coefficients have numerator/denominator bit length at most 2.
* **Dual discovery:** exact nullspace in `m` unknowns of `Omega w=0` on a
  basis of known feasible ranges; residual dual matrix dimension `dim_Omega`
  ranges from 0 to 7 on these toys. Deterministic coefficient search plus
  exact rank test; two instances used small explicit exact stress hints
  (`XOR_pin_x1_y0`, `CIRC_add1_2bit`), and one (`FA_pin_s1_cout1`) used a
  numerically discovered hint converted to an exact integer matrix and
  verified exactly.
* **PSD solve:** exact rational LDL on `D x D` matrices; no floating solver,
  no precision threshold. Toy total exact analysis time 3.97 s (full script
  4.07 s internal).
* **Certificate bit lengths:** in this toy all maximum numerator/denominator
  bit lengths are at most 8 (`FA_pin_s1_cout1`: constraints 2, stress 8,
  `y` 8); alternatives at most 4; most gadget stresses 1-4 bits. All exact
  rational certificates are printed in output Section 3.
* **Recovery and Boolean enumeration:** `r_bool` in the table is in
  `{0,1,2,3}`; `2^r_bool` ranges up to 8 for `MUX_free`. For instances with
  fractional alternatives, `r_bool` does not capture the continuous PSD face
  (e.g. `CIRC_sel` has `r_bool=0` but reduced face dimension 1), so enumerating
  `2^r_bool` Boolean assignments cannot restore uniqueness.

**Production scaling interpretation (no asymptotic claim).** A direct Gram
lift of a `b`-bit scalar circuit has `D = n_wires+1` (wires for all gate
outputs) and `m = O(#gates+#pins)` affine constraints; `N=Theta(D^2)`.
Formulation is polynomial in circuit size, and dense PSD solving is polynomial
in `D,m` in exact arithmetic, but the relevant budget thresholds in Sec. 3
still must be charged: dense linear algebra on `D` objects is subject to
`D \lesssim n^{1/(3\omega)+o(1)}` under the `D^\omega` threshold, and exact
certificate bit lengths `L` and possible `2^{r_{\text{bool}}}` enumeration
must be included. More importantly, polynomial-size PSD solving does **not**
imply unique recovery: as soon as the face has positive reduced affine
dimension (or fractional `x`), one needs additional valid inequalities or a
higher-order moment/SOS lift to force integrality/rigidity. Moment matrices of
order `t` have size `\binom{D+t}{t}` (or grow rapidly in the number of
monomials), and rational certificates then carry large bit lengths; repeated
gadgets can persistently retain fractional completions. Under the Priority-5
stopping rule, `CIRC_sel` already exhibits persistent flexible completions in
a complete pinned circuit, so this formulation stops in the toy scope rather
than claiming a scalable unique-completion theorem. No `O(n^{1/3})`
algorithm and no ECDLP consequence is asserted.

---

## 5. Controls, caveats, and stopping decision

**Controls included:**

1. **Planted positive Gram controls:** `CTRL_simplex3` (all entries of rank-2
   equilateral simplex fixed; kernel dimension 2, stress rank 1, reduced face
   dim 0) and `CTRL_boundary_unique3` (free entries forced by PSD zero row;
   kernel dimension 2, reduced face dim 0).
2. **Deliberately flexible control:** `CTRL_flexible2` (`2 x 2`, diagonal
   fixed to 1, off-diagonal free; explicit rank-2 identity alternative;
   `K_span=2`, only zero stress).
3. **Pinned gadget and circuit controls:** `AND_pin_z1`, `HA_pin_c1`,
   `MUX_forward_a1b0s1`, `HA_forward_a1b1`, `XOR_pin_x1_y0`,
   `FA_pin_s1_cout1`, `CIRC_add1_2bit` (positive/uniquely rigid) versus
   `AND_pin_z0`, `XOR_pin_z1`, `XOR_pin_z0`, `MUX_pin_s0_z1`,
   `HA_pin_s1_c0`, `CIRC_sel_unique_bool_flex` (spurious fractional
   completions).
4. **Fixed-seed random pin controls:** four half-adder pin samples
   `RAND_HA_pin_a1s0`, `RAND_HA_pin_b1c0`, `RAND_HA_pin_a1s1` (all uniquely
   rigid with kernel-1 stresses) and `RAND_HA_pin_s1` (two Boolean witnesses,
   exact minimum stress kernel 3). This is a small deterministic sample, not
   a statistical study.

**Caveats / unverified scope:**

* Finite tiny instances only (`D<=9`; main gadgets `D<=5`), no elliptic or
  cryptographic circuits; no universal impossibility theorem for all possible
  PSD/SOS formulations.
* `FA_pin_s1_cout1` stress was initially found with a numerical eigensolver
  exploration, then rounded to an exact integer matrix and verified by exact
  rational LDL, constraint-span reconstruction and `Omega G=0`; it is labeled
  "hint" in the output. `XOR_pin_x1_y0` and `CIRC_add1_2bit` hints came from
  deterministic rational coefficient search and are also exact-verified.
* Exact maximum rank over the residual dual span on the `{0,...,D}^p` grid is
  computed only when `p<=3`; for larger `p` the lower bound uses the primal
  `K_span` (and for all such rows a matching stress was found, so listed
  `min_kdim` is exact by that matching). No row remains with only a strict
  bound.
* `min_kdim` is the minimum kernel dimension of a PSD stress in the original
  constraint span `A*`; it can exceed the dimension of the span of feasible
  ranges (`MUX_pin_s0_z1`), because the original constraint span may not
  contain a stress of rank `D - dim K_span`. The output reports both
  `k_span` and the dual-span rank upper bound.
* No higher-order Lasserre/SOS hierarchy, no enumeration of all rank-`>=2`
  matrices beyond explicit rational witnesses and exact face/reduced affine
  dimension, and no empirical cryptographic scaling were tested.
* Independent audit pending.

**Stopping decision within toy scope:** stop this direct Gram-slice
formulation as a route to unique recovery. It succeeds on some tiny gadgets
and `CIRC_add1_2bit`, but fails on `CIRC_sel` at `D=6` with a unique Boolean
witness and a positive-dimensional PSD completion segment; eliminating that
would require extra moments/constraints whose size and certificate precision
are outside this experiment. No `O(n^(1/3))` or ECDLP claim is made.

## Audit Note (`PSD_RIGIDITY_AUDIT.md`, negative/stopped stands)

Rerun652 non-timing lines match; independent exact checker rebuilt all systems,
verified every printed matrix/11 alternatives/19 nonzero stresses/constraints/
stress-span y/annihilation/dual objective0; all24 min_kdim exact; free gadgets
min_kdim=D; MUX_pin_s0_z1 exact3>K_span2; CIRC_sel_unique_bool_flex unique
Boolean/rank-2 fractional alternative/dim K3/rank5 Sym(K)/reduced affine dim1;
FA/XOR/CIRC hints exact-verified no floating PSD verdicts. Corrections:
1. Only11 nonunique instances have printed alternatives not12; RAND_HA_pin_s1 has
   no printed alternative(nonuniqueness via two Boolean witnesses). Only7
   nonunique have nonzero stresses in Sec3. Fix OPTION lines225-226,328-331 and
   Log old lines.
2. Output652 lines not593.
3. r_bool=ceil(log2(#rank-one completions)) misdescribed as number independent
   Boolean parameters (AND_pin_z0:3 completions,r_bool2).
4. Zero-stress assertion script line1023 vacuous; current zero-stress rows all
   independently have k_span=D so results sound, fix guard.
5. Stale audit pending Sec177; Sec185 audit exists.
6. Minor: script docstring omits one of three hints; "all arithmetic Fraction"
   ignores timing floats; "main table D<=5" ambiguous; non-Boolean controls
   mislabeled as Boolean completions. No O(n^(1/3))/ECDLP claim.
