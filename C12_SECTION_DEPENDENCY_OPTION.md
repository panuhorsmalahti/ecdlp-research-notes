# C12_SECTION_DEPENDENCY_OPTION.md

**Assignment:** C12-07 (CODEX_NEXT_IDEAS_12.md lines 87-96; rules lines 1-20) — test low-height multiplicative dependencies among translated sections on an elliptic curve.
**Date:** 16 December 2026.
**Deliverables (only these three files created; no existing file modified):**
- `C12_SECTION_DEPENDENCY_OPTION.md` (this note)
- `c12_section_dependency_toy.py` (deterministic seeded standard-library Python script)
- `c12_section_dependency_output.txt` (saved run; script runtime **45.904 s**, seed `20261216`, all assertions passed)

**Scope and non-claims.** This is an exact small-field diagnostic/falsification toy and cost audit. **No `O(n^(1/3))`, sub-rho, practical-ECDLP, or generic leading-constant improvement is claimed.** Exact toy statements are separated from general scaling. The ceiling reached is a **relation generator on structured inputs only**; the generic ordinary prime-field one-target problem is stopped.

**Evidence labels used below and in the script output:**
`[PROVED]` analytic argument; `[EXACT]` exact finite-field/integer/enumeration algebra; `[TOY]` small-curve measurement (not a proof at scale); `[STOPPED]` excluded claim.

---

## 0. Verdict in brief

1. **Formal model works and target tracking is exact.** For functions \(f_j\in\mathbb F_p(E)^*\) with explicitly factored closed-point divisors, an integer vector \(c\in\mathbb Z^m\) with \(\sum c_j\operatorname{div}(f_j)\) supported only on labeled points \(L\), target \(Q\), and \(O\) is automatically a principal divisor of degree 0, hence gives an exact point-sum relation \(\sum n_P P=O\). It is informative iff the target-log coefficient satisfies \(n_Q\not\equiv0\pmod r\); then \(x_Q=-n_Q^{-1}\sum n_R x_R\pmod r\). Every kernel vector in the toy was checked by the exact group law and every recovered \(x_Q\) matched ground truth (`[EXACT]`).
2. **Shared ramification causes huge symbolic-gcd sharing but no rank drop.** For all 35 distinct CM endomorphism \(x\)-maps composed to depth 4 on \(E/\mathbb F_{67}\) (\(j=8000\), \(\mathbb Z[\sqrt{-2}]\)), the shared 2-torsion/branch fiber value \(t=4\) gives **168/595** pairs with nontrivial symbolic gcd, total gcd degree **1143**, and only **77** distinct closed rows (vs 281 shared-generic, 249 disjoint-branch, 292 disjoint-generic). Yet full column rank **35/35** is retained and auxiliary kernel dimension is **0** in all four pools (`[EXACT/TOY]`). Sharing reduces the number of auxiliary rows, not the column rank.
3. **Every short integer dependency found is formal or trivial.** Exact composition identities \(X_{b^k}=X_b\circ\cdots\circ X_b\) give formal kernels up to depth 4 with zero residual: shared branch \(t=4\) coefficients \((-1,-1,-2)\) (height 2, SNF diag `[1,2]`); generic \(t=7,9,11\) coefficients \((-1,-1)\) or \((-1,+1)\) (height 1, diag `[1,1]` or `[1]`). Scalar-duplicate/same-\(y\) sections give zero divisors. On T101, shared power sections \(x^d\) give a 14-dimensional formal kernel (e.g. \(x^1+x^2-x^3\); pairwise \(x^d-dx\) has height up to 81, 7 bits) while disjoint critical translates \((x-a_d)^d\) give rank 15 and kernel 0 (`[EXACT]`).
4. **Generic labeled-point/target pools have no dependency.** Translated sections through generic \(L\cup\{Q\}\) (10 even \(X_\alpha\) maps of depths 0-4, degrees up to 81, plus 5 non-even \(Y_\beta=y\circ\beta\) maps of degrees 2-6) give **formal_dim = kdim = informative = 0** on C67 (B=2,4,6), C211 (B=3,6), and T101 power/horizontal pools (B=3,6). Degenerate repetitions yield only zero-residual duplicates or the trivial sign pair \(R+(-R)-2O\) with `coeffQ=0` (`[EXACT/TOY]`).
5. **Informative rows exist only in structured/planted cases and reduce to additive/pair-sum incidences.** Across C67, C211, T101, 17 informative basis rows were found in planted tests (3-term/4-term chords, mixed \(x-x_Q\) minus a line, and a degree-2 \(X_2\)-fiber eliminated with a chord plus vertical fiber-mate line). Residual supports are 3-4 (minimum 3), all recover \(x_Q\) exactly, and every one is a direct pair-sum relation; the depth-1 \(X_2\) case additionally requires factoring the degree-2 fiber and adding a vertical section. Direct pair-sum enumeration finds the same relations with \(O(B^2)\) work and no SNF; at budget \(B=b=r^{1/6}\) generic success is absent (expected work \(\ge r^{5/6}\) or \(r\), far above \(N=b^2=r^{1/3}\)) (`[EXACT/TOY]`).
6. **Stopping rule triggered.** All generic short dependencies are formal/trivial (zero residual, zero target coefficient); every informative residual needs structured/planted label coverage; fixed-depth relation generation on structured inputs is constant-size per pool but gives zero generic target search. **STOP for generic ordinary prime-field ECDLP.** Ceiling: relation generator on structured inputs only.

---

## 1. Formal divisor-based relation construction on \(E/\mathbb F_p\)

Let \(E/\mathbb F_p: y^2=f(x)=x^3+Ax+B\) (\(p>3\)), \(\langle P\rangle\le E(\mathbb F_p)\) prime order \(r\asymp p\), target \(Q=x_QP\), \(b=\lceil r^{1/6}\rceil\), \(N=b^2\). Rational functions are represented as
\[
f=\frac{A(x)+yB(x)}{D(x)}\in \mathbb F_p(E),\qquad \deg B=0\text{ for lines},\quad D=1\text{ for polynomial sections}.
\]

### 1.1 Explicit divisors, principal criterion, and integer kernel

An explicit divisor is a finite formal sum \(\operatorname{div}(f)=\sum_Z n_Z[Z]\) over closed points \(Z\) of \(E/\mathbb F_p\), with \(n_Z\) the multiplicity at each geometric point of the closed orbit \(Z\) (for an orbit of degree \(d\), total geometric degree contributes \(d\,n_Z\)). We use row keys:
`('P',x,y)` linear \(\mathbb F_p\)-point; `('Q',a)` degree-2 non-split x-fiber; `('T2',h)` 2-torsion orbit \(h\mid f(x)\); `('C',h,r)` degree-\(\deg h\) sign-split closed point \(y\equiv r(x)\pmod h\); `('EH',h)` even-only x-orbit whose per-point multiplicity applies to both signs; `('O',)` the origin. Every recorded divisor has degree zero (asserted).

For genus one, a degree-zero divisor supported on \(\mathbb F_p\)-points is principal iff its point sum is \(O\); an explicit rational function certifies principality by construction. Let \(M\) be the integer incidence matrix (rows closed points, columns \(f_j\)) and split rows into auxiliary \(\mathcal A\) (all closed points except labeled points \(L\), target \(Q\), and \(O\)) and residual \(\mathcal R=L\cup\{Q\}\cup\{O\}\). Then
\[
K_{\mathcal A}=\{c\in\mathbb Z^m: M_{\mathcal A}c=0\}\supseteq K_0=\{c\in\mathbb Z^m: Mc=0\}.
\]
\(K_0\) is the **formal kernel** (\(\prod f_j^{c_j}\) is constant, residual identically zero). Any \(c\in K_{\mathcal A}\) gives a principal divisor
\[
D(c)=\sum_j c_j\operatorname{div}(f_j)=\sum_{P\in L\cup\{Q\}\cup\{O\}} n_P(P),
\qquad \sum n_P P=O.
\]
**Target tracking.** Let \(n_Q\) be the residual coefficient at \(Q\) (if \(-Q\in L\), the net scalar coefficient is \(n_Q-n_{-Q}\)). The row is **informative** iff \(n_Q\not\equiv0\pmod r\); then \(x_Q=-n_Q^{-1}\sum_{R\in L}n_R x_R\pmod r\). Note that torsion/Miller identities \(r(P)-r(O)\) are formal in this sense (coefficient \(r\equiv0\bmod r\)) and have coefficient bit length \(\log_2 r\). We report kernel height \(\max|c_j|\), L1 norm, residual support (#nonzero residual points excluding \(O\)), and coefficient bits.

### 1.2 Translated sections and composition identities

For a rational map \(h=N/D:\mathbb P^1\to\mathbb P^1\) (or endomorphism \(x\)-map), the **translated section** over \(t\in\mathbb F_p\) is the polynomial function
\[
s_{h,t}(x)=N(x)-tD(x)\quad(B=0,\ D=1),
\]
whose zeros are the fiber \(h^{-1}(t)\) (with multiplicities) and whose only pole is at \(O\) (order \(2\deg h\) on \(E\) since even). Using section polynomials instead of \(h-t\) removes denominator gauge. For non-even \(Y_\beta(P)=y\,R_\beta(x)=yN_R(x)/D_R(x)\), the section is
\[
s_{Y_\beta,t}=yN_R(x)-tD_R(x)\quad(A=-tD_R,\ B=N_R,\ D=1),
\]
with pole only at \(O\) of order \(3\deg\beta\).

**Exact composition identity.** If \(h_2=h_1\circ g\) and \(N_{h_1}(z)-tD_{h_1}(z)=\prod_i H_i(z,w)\) is the homogeneous factorization over \(\mathbb F_p\), then
\[
N_{h_2}(x)-tD_{h_2}(x)=\prod_i H_i\!\left(N_g(x),D_g(x)\right),
\]
where \(H_i(N_g,D_g)\) are polynomial section functions over the closed target points of \(H_i\). The coefficient vector \((-m_i,\ldots,+1)\) lies in \(K_0\) (formal, zero residual). Branch/ramification multiplicities \(m_i>1\) increase these coefficients (height 2 at shared branch), but still give zero target coefficient. Pulling back all factors is an exact polynomial identity (checked by cross-multiplication in the script for all 12 depth-2..4 cases).

### 1.3 Shared vs disjoint branch values; exceptional fibers

For the CM curve \(j=8000\) with endomorphism ring \(\mathbb Z[\sqrt{-2}]\), the degree-2 generator \(a=\sqrt{-2}\) and degree-3 generators \(b=1+\sqrt{-2}\), \(c=1-\sqrt{-2}\) are explicit Vélu isogenies composed with isomorphisms back to \(E\). All \(x\)-maps \(X_\alpha\) (degree \(\deg\alpha=\mathrm{Norm}(\alpha)\)) are Lattès maps; odd-degree isogenies share finite branch values \(e_1,e_2,e_3\) (roots of the cubic, one rational \(e_1=4\) and an irreducible quadratic pair), plus \(\infty\). We compare:
- **shared branch**: all sections at \(t=4\) (repeated 2-torsion fibers);
- **shared generic**: all sections at \(t=7\) (not a branch value; derivative gcd 1 for every map);
- **disjoint branch**: each map at its own shifted branch value \(t_\alpha=4+s_\alpha\) with distinct \(s_\alpha\pmod p\); branch value sets are pairwise disjoint (rational values differ; quadratic values differ by an irrational \(e_2-e_3\notin\mathbb F_p\));
- **disjoint generic**: \(t_\alpha=7+s_\alpha\).

Symbolic gcds of section numerators detect shared closed points/ramification without enumerating fibers; exceptional fibers are handled with exact repeated-factor multiplicities and 2-torsion orbit rows.

---

## 2. Exact small-field fixtures and maps

| fixture | \(p\) | curve \(y^2=x^3+Ax+B\) | \(\#E(\mathbb F_p)\) | \(r\) | \(b=\lceil r^{1/6}\rceil\) | \(N=b^2\) | \(j\) | trace | generator \(P\) |
|---|---|---|---|---|---|---|---|---|---|
| C67 | 67 | \(x^3+37x+56\) | \(82=2\cdot41\) | 41 | 2 | 4 | 27 (=8000) | \(-14\) | \((10,35)\) |
| C211 | 211 | \(x^3+181x+56\) | \(226=2\cdot113\) | 113 | 3 | 9 | 193 (=8000) | \(-14\) | \((53,102)\) |
| T101 | 101 | \(x^3+59x+6\) | \(107\) (prime) | 107 | 3 | 9 | 36 (non-CM) | \(-5\) | \((0,39)\) |

All curves are ordinary (trace nonzero mod \(p\)). T101 has prime group order \(107>3\), hence no rational 2- or 3-torsion and no \(\mathbb F_p\)-rational degree-2/3 isogeny/endomorphism kernel; it serves as the non-CM generic control.

### 2.1 Degree-2/3 endomorphisms to depth 4 (C67, C211)

Vélu formulas (short Weierstrass, kernel points explicit):
- degree 2, kernel \(T=(4,0)\), \(t=3\cdot4^2+A=18\), \(A'=A-5t\), \(B'=B-7\cdot4t\), \(s=A'B/(AB')\), \(X_2(x)=s(x(x-4)+t)/(x-4)\): C67 \(A'=14,B'=21,s=33\), \(X_2=[58,2,33]/[63,1]\); C211 \(A'=91,B'=185,s=105\), \(X_2=[202,2,105]/[207,1]\).
- degree 3 from roots \(r_0\) of \(\psi_3\): C67 roots \(22,49\), \(s_3=49,55\), \(X_3\) degrees 3; C211 roots \(95,120\), \(s_3=44,73\), degrees 3.
- The second coordinate \(y(\alpha P)=yR_\alpha(x)\) is recovered by exact rational square root of \(f(X_\alpha)/f\) and sign-fixed on points; pairs \((X_\alpha,R_\alpha)\) compose as endomorphisms.

Words over \(\{a,b,c\}\) to depth 4 total **121** words and **35 distinct \(x\)-maps up to sign** (C67 and C211 both). Depth counts `{0:1, 1:3, 2:6, 3:10, 4:15}`; degrees are `[1,2,3,3,4,6,6,8,9,9,9,12,12,16,18,18,18,24,24,27,27,27,27,36,36,36,54,54,54,54,81,81,81,81,81]`. Map-pair construction times **1.135 s (C67), 1.158 s (C211)**. Endomorphism action \((u,v):P\mapsto uP+v\alpha_2(P)\) verified on **all 40/112 nonzero subgroup points for all 35 maps** (0 mismatches). Subgroup eigenvalues: C67 \(\sqrt{-2}\mapsto11\) (\(11^2\equiv-2\bmod41\)), \(\beta\mapsto12,\bar\beta\mapsto31\) (\(12\cdot31\equiv3\)); C211 \(\sqrt{-2}\mapsto87\), \(\beta\mapsto88,\bar\beta\mapsto27\) (\(88\cdot27\equiv3\bmod113\)). Identity \(X_a\circ X_a=x(2P)\) verified on all 81/225 affine \(\mathbb F_p\)-points.

**Branch/ramification checks.** Cubic roots: C67 \(4\) plus irreducible \(z^2+4z+53\) (disc 5 nonsquare); C211 \(4\) plus irreducible \(z^2+4z+197\) (disc 72 nonsquare). Repeated roots in \(X_\alpha(z)-4D_\alpha(z)\) occur for **33/35** maps on both fixtures (only identity and the degree-2 \(X_2\) have squarefree section polynomial at 4; the \(X_2\) \(E\)-fiber is nevertheless the 2-torsion orbit with multiplicity 2); at generic \(t=7\), **0** maps have repeated roots. Max repeated gcd degree at 4: 40.

### 2.2 Explicit divisor examples (C67, exact `[EXACT]`)

- \(x-4 = 2(4,0)-2(O)\).
- \(X_2\)-section at \(t=4\): \(N_2-4D_2=33(x^2+4x+53)\), divisor \(-4(O)+2\,\text{T2\_orbit}[53,4,1]\), i.e. zeros at the two conjugate 2-torsion points each order 2 (exceptional branch/2-torsion fiber collapse).
- \(X_b\)-section at \(t=4\): factors deg/mult `[(1,1),(1,2)]` (deg 3); divisor \(-6(O)+2(4,0)+2\,Q[58]\) (one rational 2-torsion point and one nonsplit quadratic 2-torsion x-fiber, each order 2).
- Line \(y-1\): norm degrees/mult `[(1,1),(2,1)]`; divisor `-3(O)+(46,1)+C(h=[9,46,1],r=[1,0])` (one linear point plus a quadratic closed point).
- Non-even \(Y_a\)-section at \(t=1\): norm \(|A^2-fB^2|\) deg 7 factors `[(1,1),(2,1),(4,1)]`; divisor \(-7(O)+(4,0)+C(\deg2,h=[52,21,1])+C(\deg4,h=[20,58,20,34,1])\).
- T101 power sections \(x^d-t\): e.g. \(d=81,t=0\): \((x)^{81}\) gives 3 rows (2-torsion/zeros at \(x=0\) fiber with multiplicity 81, pole \(-162(O)\)); \(t=5\): factors deg/mult `[(1,1),(2,1),(6,1),(18,1),(54,1)]`, 7 rows. T101 generic degree-2/3 rational maps composed to depth 4 (`2222` deg16, `3333` deg81, `2323`/`3232` deg36) at \(t=7\) factor explicitly into 8-15 closed factors; aggregate pool rank 4, formal 0, kdim 0.

**Verification.** 992 unique function triples checked against their complete \(\mathbb F_p\)-zero sets and factor-product identities (0 mismatches); all divisor degree sums zero; every kernel basis vector checked by exact group law on residual \(\mathbb F_p\)-points; all informative recoveries matched \(x_Q\).

---

## 3. Shared vs disjoint branch and composition experiments

### 3.1 All-35 branch pools (C67; C211 selected)

`shared_gcd` counts pairs with nonconstant symbolic gcd of section numerators; `rows` counts distinct closed-point rows; `rank_full` is rank of the full closed-point incidence matrix; `kdim` is auxiliary kernel dimension with no labels (only \(O\) allowed).

| fixture | pool | funcs | gcd pairs | sum gcd deg | max gcd | repeated terms | rows | aux | rank_full | formal | kdim | div s | gcd s | snf s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| C67 | shared_branch_4 | 35 | **168** | **1143** | 27 | 179 | **77** | 76 | 35 | 0 | **0** | 0.72 | 0.21 | 0.04 |
| C67 | shared_generic_7 | 35 | 1 | 1 | 1 | 0 | 281 | 280 | 35 | 0 | 0 | 4.14 | 0.22 | 0.09 |
| C67 | disjoint_branch | 35 | 7 | 48 | 27 | 0 | 249 | 248 | 35 | 0 | 0 | 7.37 | 0.21 | 0.08 |
| C67 | disjoint_generic | 35 | 5 | 15 | 9 | 0 | 292 | 291 | 35 | 0 | 0 | 4.37 | 0.21 | 0.10 |
| C211 | shared_branch_4 | 35 | 168 | 1143 | 27 | 129 | 53 | 52 | 35 | 0 | 0 | 1.06 | 0.21 | 0.03 |
| C211 | shared_branch_4 | 10 M10 | 18 | 41 | 9 | 16 | 14 | 13 | 10 | 0 | 0 | 0.00* | 0.00 | 0.00 |
| C211 | shared_generic_7 | 10 M10 | 0 | 0 | 0 | 0 | 35 | 34 | 10 | 0 | 0 | 0.87 | 0.01 | 0.00 |
| C211 | disjoint_branch | 10 M10 | 0 | 0 | 0 | 0 | 32 | 31 | 10 | 0 | 0 | 0.85 | 0.00 | 0.00 |
| C211 | disjoint_generic | 10 M10 | 0 | 0 | 0 | 0 | 38 | 37 | 10 | 0 | 0 | 0.88 | 0.00 | 0.00 |

`*` cache hit from the immediately preceding ALL35 shared_branch pool on C211; M10 subset shared_branch factors are identical.

**Findings.** Shared branch value 4 collapses many rows (77 vs 281-292 on C67) and creates maximal gcd sharing, but **rank stays full** and no kernel appears. Disjoint shifted branch values still show a few large gcds from *composition/preimage* relations (e.g. \(X_{bccc}\) vs \(X_{bbcc}\), or \(X_{ccc}\) vs \(X_{cccc}\) deg 27 on C67/C211), not from shared branch values; they likewise give no kernel. Shared generic \(t=7\) has essentially no gcd sharing (1 pair C67, 0 pairs C211 M10).

### 3.2 Composition identities up to depth 4 (C211, exact polynomial identity checked)

For \(s_{b,t_0}(z)=N_b(z)-t_0D_b(z)\) factored over \(\mathbb F_p\), the pool consists of pullback section functions \(H_i(N_{b^{k-1}},D_{b^{k-1}})\) plus target section \(s_{b^k,t_0}\); every row reports formal kernel dimension 1 (zero residual):

| \(t_0\) | \(k=2,3,4\) target deg | factor (deg,mult) of \(s_{b,t_0}\) | formal vector (height) | SNF diag | polynomial identity |
|---|---|---|---|---|---|
| 4 (shared branch) | 9, 27, 81 | `[(1,1),(1,2)]` | `(-1,-2,+1)` height **2** (2 bits) | `[1,2]` | True for all k |
| 7 (generic) | 9, 27, 81 | `[(1,1),(2,1)]` | `(-1,-1,+1)` height **1** | `[1,1]` | True for all k |
| 11 (generic) | 9, 27, 81 | `[(3,1)]` | `(-1,+1)` height 1 | `[1]` | True for all k |
| 9 (generic) | 9, 27, 81 | `[(1,1),(2,1)]` | `(-1,-1,+1)` height 1 | `[1,1]` | True for all k |

Thus shared ramification doubles a formal coefficient (height 2) and an SNF invariant factor (2), but produces **no target residual**; generic values give height 1. Composition identities exist for every target value and are formal gauge.

### 3.3 Repeated/translated controls and T101 branch control

- **Scalar-duplicate pool** on C67 (`x-x(2P)`, `3(x-x(2P))`, vertical duplicate, `x-x(3P)`): 4 funcs, 5 rows, rank 2, formal dim 2 = kdim; vectors `(1,-1)` scalar identities, zero residual, no target.
- **Sign-pair vertical line** with labels \(R,-R\): 1 func, 0 aux rows, kdim 1; residual \(R+(-R)-2O\), `coeffQ=0`, `nQmod=0`, support 2, L1 4: trivial sign gauge, uninformative.
- **Same-\(y\) horizontal sections** on C67 (points \((40,12),(41,12)\), \(y=12\)): two identical functions \(y-12\), formal dim 1, vector `(-1,+1)`, zero residual.
- **T101 shared power branch** \(x^d\), \(d\in\{1,2,3,4,6,8,9,12,16,18,24,27,36,54,81\}\): 15 funcs, **3 rows**, rank 1, **formal dim 14**, kdim 14, gcd pairs 105 sumdeg 897. Reduced kernel basis height 1 (e.g. \(x^1+x^2-x^3\), since divisor columns are multiples of \(\operatorname{div}(x)\)); pairwise proportionalities \(x^d-dx\) have height \(d\) up to **81 (7 bits)**. All zero residual.
- **T101 disjoint critical translates** \((x-a_d)^d\) at distinct critical points \(a_d\) and shifted branch values \(b_d\): 15 funcs, 24 rows, rank 15, formal 0, kdim 0, gcd pairs 0 sumdeg 0; SNF diag tail `[36,36,36,216,216,1296]` illustrates coefficient bits in exact integer reduction.

---

## 4. Generic labeled-point / target searches (negative)

Labels were chosen in strict generic position (distinct \(x\), distinct \(y\), no \(\pm\) pair, no two of \(L\cup\{Q\}\) in the same fiber of any selected \(X_\alpha\) or \(Y_\beta\), no target collision). Selected maps: 10 even \(X_\alpha\): elements `(1,0),(0,1),(1,1),(1,-1),(2,0),(2,1),(1,-2),(3,0),(4,1),(7,4)` (depths 0..4, deg up to 81); 5 non-even \(Y_\beta\): `(0,1),(1,1),(1,-1),(2,0),(2,1)` (deg 2..6). Functions are sections through each labeled point and through \(Q\).

| fixture | B | pool | funcs | rows | aux | formal | kdim | informative | pair-sum collisions in \(L\cup\{Q\}\) | time s |
|---|---|---|---|---|---|---|---|---|---|---|
| C67 | 2 | evenM10 | 30 | 46 | 42 | 0 | **0** | 0 | 0 | 1.84 |
| C67 | 2 | even+Y | 45 | 112 | 108 | 0 | **0** | 0 | 0 | 0.30 |
| C67 | 4 | evenM10 | 50 | 76 | 70 | 0 | **0** | 0 | 0 | 3.16 |
| C67 | 4 | even+Y | 75 | 179 | 173 | 0 | **0** | 0 | 0 | 0.95 |
| C67 | 6 | evenM10 | 70 | 106 | 98 | 0 | **0** | 0 | 2 | 2.56 |
| C67 | 6 | even+Y | 105 | 242 | 234 | 0 | **0** | 0 | 2 | 3.02 |
| C211 | 3 | evenM10 | 40 | 61 | 56 | 0 | **0** | 0 | 0 | 3.51 |
| C211 | 3 | even+Y | 60 | 147 | 142 | 0 | **0** | 0 | 0 | 0.56 |
| C211 | 6 | evenM10 | 70 | 106 | 98 | 0 | **0** | 0 | 1 | 6.31 |
| C211 | 6 | even+Y | 105 | 243 | 235 | 0 | **0** | 0 | 1 | 2.57 |
| T101 | 3 | powEven (8 power maps + Q) | 32 | 66 | 61 | 0 | **0** | 0 | 0 | 0.19 |
| T101 | 3 | pow+Y | 36 | 72 | 67 | 0 | **0** | 0 | 0 | 0.03 |
| T101 | 6 | powEven | 56 | 105 | 97 | 0 | **0** | 0 | 1 | 0.34 |
| T101 | 6 | pow+Y | 63 | 114 | 106 | 0 | **0** | 0 | 1 | 0.14 |

In every generic pool `formal = kdim = informative = 0`: no auxiliary-cancellable dependency and no residual point at all. Deliberate degeneracies (same-fiber/repeated sections) only create formal duplicate columns, classified separately. Stopping rule condition 1 (every short dependency is formal/trivial) is met.

---

## 5. Lines, direct pair sums, and planted informative positives

### 5.1 Line pools vs direct pair sums

All \(\binom{B+1}{2}\) lines through pairs of \(L\cup\{Q\}\) were converted to exact section divisors and integer kernels; direct pair sums enumerate the same \(M=\binom{B+1}{2}\) sums in a hash table. `pair_coll` counts colliding pair-sum groups, `triple` counts third-point hits among \(L\cup\{Q\}\), `target_third` counts label-pair chords whose third point is \(Q\), `inf_basis` counts auxiliary-kernel basis vectors with nonzero \(Q\) coefficient, all verified recovering \(x_Q\).

| fixture | B | lines | rows | aux | kdim | pair_coll | triple | target_third | inf_basis | min_supp | xrec_ok | div+snf s | pair s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| C67 | 2 (=b) | 3 | 7 | 3 | 0 | 0 | 0 | 0 | 0 | - | 0/0 | 0.005 | 0.00001 |
| C67 | 4 | 10 | 12 | 6 | 4 | 1 | 3 | 0 | 1 | 4 | 1/1 | 0.011 | 0.0000 |
| C67 | 6 | 21 | 24 | 16 | 5 | 3 | 0 | 0 | 3 | 2 | 3/3 | 0.031 | 0.0000 |
| C67 | 8 | 36 | 31 | 21 | 15 | 6 | 6 | 1 | 8 | 3 | 8/8 | 0.067 | 0.0001 |
| C211 | 3 (=b) | 6 | 11 | 6 | 0 | 0 | 0 | 0 | 0 | - | 0/0 | 0.014 | 0.00001 |
| C211 | 6 | 21 | 24 | 16 | 5 | 2 | 3 | 0 | 0 | - | 0/0 | 0.057 | 0.0000 |
| C211 | 8 | 36 | 41 | 31 | 5 | 5 | 0 | 0 | 2 | 4 | 2/2 | 0.116 | 0.0001 |
| C211 | 10 | 55 | 57 | 45 | 10 | 8 | 0 | 0 | 5 | 2 | 5/5 | 0.240 | 0.0001 |
| T101 | 3 (=b) | 6 | 8 | 3 | 3 | 0 | 3 | 1 | 3 | 3 | 3/3 | 0.006 | 0.00002 |
| T101 | 6 | 21 | 27 | 19 | 2 | 1 | 0 | 0 | 1 | 4 | 1/1 | 0.038 | 0.0000 |
| T101 | 8 | 36 | 40 | 30 | 6 | 2 | 3 | 1 | 4 | 3 | 4/4 | 0.079 | 0.0001 |

At budget \(B=b\), C67 and C211 have **0 collisions, 0 informative rows**; T101 B=3 has an accidental tiny-field target chord (expected \(\binom32/107\approx2.8\%\)), still found faster by direct pair sums. Stress \(B\gg b\) produces birthday collisions and informative rows, all verified but finite-size (at \(B=r^{1/6}\), expected collisions \(O(M^2/r)\to0\)). Note some stress basis vectors have support 2 (multiples relating \(Q\) and one label) or 3; these are finite-group additive relations generated by the pooled chords, not high-degree section effects.

### 5.2 Planted/structured positive controls (all group-law and target verified)

| fixture | planted case | funcs | rows | aux | formal | kdim | inf verified | residual support | exact example |
|---|---|---|---|---|---|---|---|---|---|
| C67 | 3-term chord \(Q=-(R_1+R_2)\) | 10 | 12 | 6 | 2 | 4 | 3/3 | 3 | `[L_R0_R1:+1]`, residual \(R_0+R_1+Q-3O\) |
| C67 | 4-term chord \(R_1+Q=R_2+R_3\) | 10 | 15 | 9 | 0 | 1 | 1/1 | 4 | `[L_R0_Q:-1, L_R1_R2:+1]` (shared auxiliary third point) |
| C67 | mixed \(x-x_Q\) minus line \(R_1R_2\), \(Q=R_1+R_2\) | 2 | 5 | 1 | 0 | 1 | 1/1 | 3 | `[x-xQ:+1, line_R1_R2:-1]`, residual \(Q-R_1-R_2+O\) (cancels shared aux \(-Q\)) |
| C67 | degree-2 \(X_2\) fiber + chord + vertical mate | 3 | 7 | 3 | 0 | 1 | 1/1 | 3 | `[X2_section_Q:+1, line_R1_R2:-1, vert_x_mate:-1]`, residual \(Q-R_1-R_2+O\); mate \(x=38\) |
| C211 | 3-term chord | 10 | 12 | 6 | 2 | 4 | 3/3 | 3 | single line, residual \(R_0+R_1+Q-3O\) |
| C211 | 4-term chord | 10 | 15 | 9 | 0 | 1 | 1/1 | 4 | two lines, shared auxiliary third point |
| C211 | mixed \(x-x_Q\) minus line | 2 | 5 | 1 | 0 | 1 | 1/1 | 3 | cancels shared aux \(-Q\) |
| C211 | degree-2 \(X_2\) fiber + chord + vertical mate | 3 | 7 | 3 | 0 | 1 | 1/1 | 3 | mate \(x=14\); same pair-sum relation |
| T101 | 3-term chord / 4-term chord / mixed | 10/10/2 | 13/15/5 | 7/9/1 | 2/0/0 | 3/1/1 | 3/1/1 | 3/4/3 | same chord/mixed patterns |

- **3-term chord**: three pair-lines through \(R_1,R_2,Q\) are identical geometric lines up to scalar, giving formal dim 2; the non-formal kernel contains the chord row with residual support 3.
- **4-term chord**: clean sampled configurations have formal 0, kdim 1, vector of two lines, residual support 4 (e.g. C211 `L_R0_Q:-1, L_R1_R2:+1`, residual `(-1,-1,+1,+1)` on four distinct F_p points, O coeff 0), direct pair-sum target collision count 1.
- **Mixed even+line**: the even vertical section \(x-x_Q\) and chord through \(R_1,R_2\) share the auxiliary point \(-Q\); difference cancels \(-Q\) and leaves \(Q-R_1-R_2+O\) (support 3, O=+1).
- **Degree-2 \(X_2\) fiber**: \(X_2(x_Q)=t\) has quadratic fiber \(q,S\) (both rational); \(\operatorname{div}(X_2\text{-section})=Q+(-Q)+S+(-S)-4O\). Chord \(R_1R_2\) has third point \(-Q\) (\(Q=R_1+R_2\)); vertical line \(x-x(S)\) cancels \(S,-S\) (which lie outside the prime subgroup, in the other coset). Vector `(+1,-1,-1)` leaves \(Q-R_1-R_2+O\). This is a genuine elimination of a depth-1 degree-2 fiber, but requires factoring/splitting the fiber and adding an extra vertical section, and the resulting relation is exactly the direct pair-sum relation \(Q=R_1+R_2\).
- Planted informative basis rows total **17/17 verified**, failures 0; no false positives in generic pools.

---

## 6. Cost accounting and stopping rule

### 6.1 Measured exact toy cost (whole script **45.904 s**, pure stdlib, deterministic logic)

All operation counts, divisors, ranks, kernels, supports, and recoveries below are deterministic; wall-clock timings vary with machine load, so per-pool timing columns in this note are representative and the exact saved run is `c12_section_dependency_output.txt`.

| phase | seconds |
|---|---|
| map construction (CM pairs depth 4, both fixtures) | 2.573 |
| section 2 fixtures/eigenvalue/branch/identity checks | 0.551 |
| section 3 divisor examples + T101 depth-4 generic maps | 0.607 |
| section 4 branch pools + symbolic gcd scans + composition chains + controls | 28.070 |
| section 5 generic through-label pools (C67,C211,T101) | 13.814 |
| section 6 line pools + direct pair sums + planted positives | 0.289 |
| **sum measured phases / total runtime** | **45.904 / 45.904** |

Counters: polynomial multiplications **157,989**; raw term multiplications **88,235,267**; gcd calls **20,048**; powmod calls **6,790**; factorization cache misses **958** (hits 754), total input degree factored **13,480**, max input degree **81**; unique function triples verified on all \(\mathbb F_p\) zeros **992**; SNF calls **125**; max reduced kernel basis height **2** (2 bits; pairwise T101 power relation up to 81, 7 bits before degree-combination reduction); max dense matrix sizes over pools: max rows **292** (C67 disjoint_generic, 35 cols), max cols **105** (C211 B=6 even+Y), max entries **25,515 = 243×105** (C211 B=6 even+Y); line matrices max 57 rows × 55 cols.

**Coefficient/intermediate bit cost.** Exact SNF intermediate entries reached **532 bits** in \(A\) and **527 bits** in \(V\) (~160 decimal digits) on tiny line-pool matrices with many columns; final reduced kernel vectors are small (height ≤2 in all generic/formal/planted pools except intentional stress), but **intermediate SNF coefficient growth must be charged**. Factorization/cache entries (375 on C67), closed-point divisor dictionaries, and polynomial lists dominate live memory; memory reported combinatorially because `tracemalloc` distorted runtime by >10x and was disabled.

### 6.2 Scaling vs one-target budget \(N=b^2=r^{1/3+o(1)}\), \(b=r^{1/6+o(1)}\)

| \(r\) | \(\log_2 r\) | \(b=\lceil r^{1/6}\rceil\) | \(\log_2 N\) | expected pair-sum total work 3-term \(\sim r\) | 4-term \(\sim r^{5/6}\) | structured fiber coverage \(\ge r\) |
|---|---|---|---|---|---|---|
| C67 41 | 5.36 | 2 | 2.00 | \(\log_2 5.36\) | 4.36 | 5.36 |
| C211 113 | 6.82 | 3 | 3.17 | 6.82 | 5.24 | 6.82 |
| \(2^{61}-1\) | 61.00 | 1150 | 20.33 | 61.00 | 50.83 | 61.00 |
| \(2^{127}-1\) | 127.00 | 2,353,974 | 42.33 | 127.00 | 105.83 | 127.00 |
| \(2^{255}-19\) | 255.00 | 6,219,777,023,951 | 85.00 | 255.00 | 212.50 | 255.00 |

- **Line/pair-sum pools:** per trial \(M=\binom{B+1}{2}\), hit probability for \(Q=\pm(R_i+R_j)\) is \(\sim b^2/(2r)=N/(2r)\); expected trials \(\sim 2r/N\), work per trial \(\sim N/2\), total \(\sim r\). For 4-term \(R_i+Q=R_j+R_k\), probability \(\sim b^3/(2r)\), trials \(\sim 2r/b^3=2r^{1/2}\), work per trial \(\sim b^2/2=r^{1/3}/2\), total \(\sim r^{5/6}\). Both exceed \(N=r^{1/3}\). Line divisor/SNF processing is always slower than direct pair sums in the toy (e.g. C211 B=10: 0.240 s vs 0.0001 s; same 55 lines).
- **High-degree fibers:** fixed depth 4 yields degree ≤81 on the \(x\)-line and ≤162/243 as a function on \(E\); pool size is constant in \(r\) (35 maps, or 10 selected maps), so constructing all sections/divisors/SNF on structured inputs is \(\operatorname{poly}(\log p)\) per pool. But informative elimination requires a complete fiber (or fiber-mate cancellation via labels/chords): for an even fiber of size \(2d\), random labels cover it with probability \(\sim (b/r)^{2d}\); a structured union of full fibers covering \(b\) labels catches \(Q\) with probability \(\sim b/r=r^{-5/6}\), needing \(\sim r^{5/6}\) trials with \(\ge b\) setup each → expected work \(\ge r\). Structured positive rows found in the toy are pair-sum relations already obtainable from direct pair sums.
- **Formal composition/ramification rows:** always available at height ≤2 (branch) or 1 (generic), depth 4, \(\operatorname{poly}(\log p)\) cost, but residual is identically zero and target coefficient is 0; zero search saving.
- **Generic non-CM curves:** T101 has no rational 2/3-torsion/kernel; degree-2/3 rational maps on \(\mathbb P^1\) and their depth-4 compositions behave analogously: shared power branch produces only formal proportionalities; disjoint critical translates give full rank and kdim 0.

### 6.3 Stopping verdict

**Stop the direction for generic ordinary prime-field ECDLP.** The tested hypothesis — high-degree maps sharing ramification allow cancellation of auxiliary divisors without enumerating full fibers, leaving a short informative relation on labeled points/target — is **falsified in the exact toy**: shared ramification creates substantial symbolic-gcd and row collapse (168/595 pairs, 77 vs ~281 rows) and formal coefficient-height effects, but never drops column rank on generic labels and never produces a nontrivial target coefficient. All short integer dependencies are formal composition/ramification identities or trivial duplicates/sign pairs; informative rows appear only with planted additive chords or full-fiber structured labels, have residual support 3-4, and coincide with direct pair sums. **Ceiling: relation generator on structured inputs only.** No \(O(n^{1/3})\), sub-rho, or practical ECDLP claim.

---

## 7. File list

- `C12_SECTION_DEPENDENCY_OPTION.md` — this note.
- `c12_section_dependency_toy.py` — deterministic stdlib toy (seed `20261216`; 45.904 s in this run; all assertions pass).
- `c12_section_dependency_output.txt` — captured exact run log (complete sections 1-7, saved runtime 45.904 s).
