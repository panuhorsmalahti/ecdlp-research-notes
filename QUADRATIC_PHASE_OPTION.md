# Priority 9 — Quadratic-phase elimination of inverse witnesses: exact tiny study

**Files:** `QUADRATIC_PHASE_OPTION.md`, `quadratic_phase_toy.py`,
`quadratic_phase_output.txt`
**Command:** `python quadratic_phase_toy.py` (Python 3.13.14, standard library
only, deterministic)
**Observed runtime:** 2.499 s (whole script, including exhaustive verification)
**Verdict:** **negative for the tested standard arithmetic multiplier encodings**
and **stopping rule triggered**. The exact indicator/Gauss-summation
machinery is correct (every evaluated count matches exhaustive witness
counts), but the minimum cubic-eliminating variable set for standard
truncated multipliers already obeys an explicit vertex-disjoint AND-term
packing lower bound of size equal to the operand width \(w\). That lower bound
is \(\ge b\) in the field/group-width application, not \(\le b/3+o(b)\).
The affine positive control has \(r=0\). No \(O(n^{1/3})\) claim is made.

---

## 1. Exact formalization

### 1.1 Constraints, unique witnesses, and the indicator identity

Let \(x=(s,z)\in\mathbb F_2^N\) consist of input/scalar bits \(s\) and
auxiliary wire bits \(z\). A deterministic Boolean circuit is represented by
\(m\) Boolean constraints
\[
C_i(s,z)=0,\qquad i=1,\dots,m,
\]
where every gate relation is quadratic (degree \(\le 2\)):
- XOR/NOT gates: linear constraints \(w+u+v=0\), \(w+u+1=0\);
- AND gate \(z=xy\): quadratic constraint \(w+xy=0\);
- full-adder carry \(c=\operatorname{maj}(a,b,c_{\rm in})\): quadratic
  constraint \(c+ab+ac_{\rm in}+bc_{\rm in}=0\);
- output-equality/target restriction and scalar-prefix restriction: additional
  linear constraints.

For fixed input \(s\), the gate constraints are triangular in the wire
variables (each gate output is a function of earlier wires/inputs), so there
is a **unique witness** \(z=z(s)\) satisfying all gate constraints. Thus the
number of satisfying \((s,z)\) equals the number of valid inputs.

For \(C=(C_1,\dots,C_m)\), over \(\mathbb F_2\),
\[
\mathbf 1_{\{C=0\}}
 =2^{-m}\sum_{\lambda\in\mathbb F_2^m}(-1)^{\lambda\cdot C(s,z)}.
\tag{1}
\]
If \(C=0\), the inner sum is \(2^m\); if some \(C_j=1\), summing over
\(\lambda_j\in\{0,1\}\) cancels. Therefore
\[
\sum_{s,z}\mathbf 1_{\{C(s,z)=0\}}
 =2^{-m}\sum_{\lambda\in\mathbb F_2^m}\sum_{s,z}(-1)^{\lambda\cdot C(s,z)}
 =\#\{(s,z):C(s,z)=0\}.
\tag{2}
\]
Because the witness is unique for every input, this is a witness/input count:
- gate constraints only: \(2^{b}\) (all inputs);
- gate constraints + full output equality \(f(s)=y^*\):
  \(\#\{s:f(s)=y^*\}\);
- plus a scalar-bit prefix \(s_I=p\):
  \(\#\{s:f(s)=y^*,\ s_I=p\}\);
- fixing only one output/target bit \(f(s)_j=\beta\):
  \(\#\{s:f(s)_j=\beta\}\) (an aggregate count over inputs).

### 1.2 What counting does and does not compute

For an injective forward map \(f\) on the scalar domain (as in a prime-order
elliptic group, \(f(k)=[k]G\)), the fixed-full-output count
\(\#\{s:f(s)=y^*\}\) is \(1\) for **every** reachable target \(y^*\). It
certifies existence, not the value of \(k\). Likewise, one output-bit
restriction counts approximately half the domain and does not identify the
unique inverse.

What *would* yield inversion is a **prefix-count oracle** for the scalar:
given \(y^*\) and a prefix \(s_I=p\),
\[
N(y^*,p)=\#\{s:f(s)=y^*,\ s_I=p\}
\]
is \(0\) or \(1\) for an injective \(f\), and it is \(1\) exactly when the
unique preimage \(k\) has prefix \(p\). Querying all bits (or doubling the
prefix length) recovers \(k\) in \(b\) (or \(\log b\)) exact nonadaptive/adaptive
queries. The toy explicitly computes and verifies these counts for tiny
elliptic forward maps; it does **not** assume that counting for a fixed
output alone gives DLP and does **not** solve any cryptographic instance.
The elliptic and multiplier truth tables are exhaustively enumerated only
for independent verification of the toy counts, not as part of a claimed
algorithm.

---

## 2. Quadratic-phase evaluation and exact cubic elimination

Introduce \(m\) Boolean multipliers \(\lambda_i\) and form the phase
\[
P(x,\lambda)=\sum_{i=1}^m \lambda_i C_i(x)\pmod 2.
\]
Each \(C_i\) has degree \(\le 2\), so \(P\) has degree \(\le 3\). Cubic
monomials are exactly the terms
\[
\lambda_i x_j x_k
\]
coming from quadratic monomials \(x_jx_k\) in \(C_i\). (For a majority
carry constraint, one multiplier \(\lambda_i\) is shared by three cubic
monomials.)

### 2.1 Hypergraph and minimum assignment set

Let \(H\) have one hyperedge
\[
e=\{\lambda_i,x_j,x_k\}
\]
for each cubic monomial \(x_jx_k\) in constraint \(C_i\). For a set \(S\) of
phase variables, restricting/assigning \(S\) (to any values \(a\in\{0,1\}^S\))
eliminates every cubic monomial iff \(S\) meets every hyperedge \(e\):
- if a variable in a cubic monomial is assigned \(0\), the monomial vanishes;
- if assigned \(1\), it reduces to a quadratic monomial;
- an unhit cubic monomial remains a distinct cubic monomial, and distinct
  cubic monomials cannot cancel each other or lower-degree terms.

Thus the minimum variable assignment set eliminating all cubic terms in the
given coordinate basis is exactly the minimum vertex cover (minimum hitting
set) of \(H\):
\[
r=\tau(H)=\min\{|S|:\ S\cap e\ne\emptyset\ \forall e\in H\}.
\tag{3}
\]
The implementation computes \(\tau(H)\) exactly by deterministic
branch-and-bound with greedy disjoint-edge packing lower bounds and
connected-component splitting, and is checked against brute force on 80
random 3-uniform hypergraphs (80/80 exact).

### 2.2 Exact Gauss sum via GF(2) linear algebra

For any assignment \(a\) to \(S\), the remaining phase is
\[
Q(u)=\sum_{i<j}a_{ij}u_iu_j\oplus\sum_i b_iu_i\oplus c
\]
of degree \(\le 2\) in the remaining \(N-|S|\) variables. Let \(A=(a_{ij})\)
be the symmetric zero-diagonal alternating polar matrix, \(K=\ker A\),
\(k=\dim K\), and \(\rho=\operatorname{rank}A\) (even). Then
\[
\sum_{u\in\mathbb F_2^{N-|S|}}(-1)^{Q(u)}=
\begin{cases}
0, & \exists v\in K:\ q(v)\oplus b\cdot v=1,\\
(-1)^{c+\sum_\ell Q(e_\ell)Q(f_\ell)}\,
 2^{\,k+\rho/2}, & \text{otherwise},
\end{cases}
\tag{4}
\]
where \(q\) is the homogeneous quadratic part of \(Q\), \((e_\ell,f_\ell)\)
is a symplectic basis of a complement of \(K\) for the polar form, and
\(Q\) on the right includes its linear part. The implementation computes a
kernel basis by GF(2) elimination, checks the vanishing condition, builds a
symplectic basis by Gram–Schmidt, and returns an exact integer
\(0\) or \(\pm 2^t\). Every branch contribution is accumulated as an exact
`Fraction`; the final result is an exact rational with denominator \(2^m\):
\[
2^{-m}\sum_{a\in\{0,1\}^r} G(Q|_S=a).
\tag{5}
\]
The Gauss-sum engine was checked against brute force on 210 random
quadratic polynomials (\(n=1,\dots,7\), 210/210 exact).

---

## 3. Implemented circuits and results

### 3.1 Positive control: affine circuit (\(r=0\))

A 4-bit invertible affine map built from 4 XOR/NOT constraints (8 circuit
variables, 4 constraints, phase \(N=12\)) has 0 cubic terms, so \(r=0\).
The unspecialised signed sum is exactly \(16=2^4\); fixing a full 4-bit
output target gives Gauss count \(1\), matching the exhaustive count \(1\).
This confirms the positive endpoint of the method.

### 3.2 Tiny truncated modular multipliers (\(\bmod\,2^w\), \(w=2,3,4\))

Circuits compute the low \(w\) bits of \(a\cdot b\) for \(w\)-bit operands
using \(w\times w\) partial products \(p_{ij}=a_i\wedge b_j\) with
\(i+j<w\), ripple-carry row addition, and quadratic gate constraints.
Four encodings are compared:
- `std_majority`: direct quadratic majority carry constraint per full adder;
- `andgate_carry`: full-adder carry decomposed into three AND gates and XORs;
- `redundant3`: each AND \(z=xy\) is encoded by the equivalent three
  quadratic constraints \(z=xy,\ z=zx,\ z=zy\);
- `duplicate`: each AND constraint is duplicated.

Measured sizes and minimum cubic cover \(r\), with greedy disjoint packing
sizes (`pack`):

| \(w\) | encoding | circuit vars | constraints | phase \(N\) | cubic terms | \(r\) | greedy pack | branches \(2^r\) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 2 | std_majority | 9 | 5 | 14 | 4 | 3 | 2 | 8 |
| 2 | andgate_carry | 9 | 5 | 14 | 4 | 3 | 2 | 8 |
| 2 | redundant3 | 9 | 13 | 22 | 12 | 4 | 3 | 16 |
| 2 | duplicate | 9 | 9 | 18 | 8 | 3 | 2 | 8 |
| 3 | std_majority | 19 | 13 | 32 | 11 | 6 | 5 | 64 |
| 3 | andgate_carry | 23 | 17 | 40 | 11 | 7 | 5 | 128 |
| 3 | redundant3 | 19 | 29 | 48 | 27 | 9 | 7 | 512 |
| 3 | duplicate | 19 | 21 | 40 | 19 | 6 | 5 | 64 |
| 4 | std_majority | 33 | 25 | 58 | 22 | 10 | 8 | 1024 |
| 4 | andgate_carry | 45 | 37 | 82 | 22 | 13 | 8 | 8192 |
| 4 | redundant3 | 33 | 51 | 84 | 48 | 14 | 12 | 16384 |
| 4 | duplicate | 33 | 38 | 71 | 35 | 10 | 8 | 1024 |

For the standard encoding, \(r/w=1.5,2.0,2.5\) for \(w=2,3,4\) (growing,
not shrinking toward \(b/3\)). Alternative encodings, wire elimination, and
redundant constraints never lower \(r\).

### 3.3 Verified signed sums against exhaustive truth tables

Every row below is an exact `Fraction` count from (5) equal to the
independent exhaustive witness count. `out_bit0=1` is a single output-bit
restriction (aggregate count); `full_output=0/1` fixes all \(w\) output bits
(preimage count); \(N\) includes target constraints.

| \(w\) | encoding | restriction | exhaustive | Gauss count | \(N\) | cubic | \(r\) | branches | nonzero branches |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
| 2 | std_majority | out_bit0=1 | 4 | 4 | 15 | 4 | 3 | 8 | 4 |
| 2 | std_majority | full_output=0 | 8 | 8 | 16 | 4 | 3 | 8 | 4 |
| 2 | std_majority | full_output=1 | 2 | 2 | 16 | 4 | 3 | 8 | 2 |
| 2 | andgate_carry | out_bit0=1 | 4 | 4 | 15 | 4 | 3 | 8 | 4 |
| 2 | andgate_carry | full_output=0 | 8 | 8 | 16 | 4 | 3 | 8 | 4 |
| 2 | andgate_carry | full_output=1 | 2 | 2 | 16 | 4 | 3 | 8 | 2 |
| 2 | redundant3 | out_bit0=1 | 4 | 4 | 23 | 12 | 4 | 16 | 4 |
| 2 | redundant3 | full_output=0 | 8 | 8 | 24 | 12 | 4 | 16 | 3 |
| 2 | redundant3 | full_output=1 | 2 | 2 | 24 | 12 | 4 | 16 | 2 |
| 2 | duplicate | out_bit0=1 | 4 | 4 | 19 | 8 | 3 | 8 | 4 |
| 2 | duplicate | full_output=0 | 8 | 8 | 20 | 8 | 3 | 8 | 4 |
| 2 | duplicate | full_output=1 | 2 | 2 | 20 | 8 | 3 | 8 | 2 |
| 3 | std_majority | out_bit0=1 | 16 | 16 | 33 | 11 | 6 | 64 | 8 |
| 3 | std_majority | full_output=0 | 20 | 20 | 35 | 11 | 6 | 64 | 8 |
| 3 | std_majority | full_output=1 | 4 | 4 | 35 | 11 | 6 | 64 | 4 |
| 3 | andgate_carry | out_bit0=1 | 16 | 16 | 41 | 11 | 7 | 128 | 16 |
| 3 | andgate_carry | full_output=0 | 20 | 20 | 43 | 11 | 7 | 128 | 8 |
| 3 | andgate_carry | full_output=1 | 4 | 4 | 43 | 11 | 7 | 128 | 4 |
| 3 | redundant3 | out_bit0=1 | 16 | 16 | 49 | 27 | 9 | 512 | 16 |
| 3 | redundant3 | full_output=0 | 20 | 20 | 51 | 27 | 9 | 512 | 5 |
| 3 | redundant3 | full_output=1 | 4 | 4 | 51 | 27 | 9 | 512 | 4 |
| 3 | duplicate | out_bit0=1 | 16 | 16 | 41 | 19 | 6 | 64 | 8 |
| 3 | duplicate | full_output=0 | 20 | 20 | 43 | 19 | 6 | 64 | 8 |
| 3 | duplicate | full_output=1 | 4 | 4 | 43 | 19 | 6 | 64 | 4 |
| 4 | std_majority | out_bit0=1 | 64 | 64 | 59 | 22 | 10 | 1024 | 16 |
| 4 | std_majority | full_output=0 | 48 | 48 | 62 | 22 | 10 | 1024 | 20 |
| 4 | std_majority | full_output=1 | 8 | 8 | 62 | 22 | 10 | 1024 | 8 |

### 3.4 Explicit disjoint AND-term lower bound (negative packing)

In the standard truncated multiplier, for each \(i=0,\dots,w-1\), the
anti-diagonal partial product
\[
p_{i,w-1-i}=a_i\wedge b_{w-1-i}
\]
is present because \(i+(w-1-i)=w-1<w\), and its AND constraint contributes
the cubic monomial and hyperedge
\[
\lambda_{p_{i,w-1-i}}\,a_i\,b_{w-1-i}.
\]
The multipliers \(\lambda_p\) are independent (one fresh multiplier per
constraint), and the \(w\) pairs of input variables are pairwise disjoint.
Therefore these \(w\) hyperedges are pairwise vertex-disjoint, so **for every
operand width \(w\)**
\[
r=\tau(H)\ \ge\ w
\tag{6}
\]
in the unmodified standard coordinate representation. The script explicitly
constructs and verifies these edges in the phase hypergraph:
\(w=2\Rightarrow r\ge2\) (certified \(2\), measured \(r=3\)),
\(w=3\Rightarrow r\ge3\) (certified \(3\), measured \(r=6\)),
\(w=4\Rightarrow r\ge4\) (certified \(4\), measured \(r=10\)).

**Exact class of the lower bound:** (6) is proved for the phase polynomial in
the given coordinate basis without linear variable substitutions or wire
elimination, with all constraint multipliers independent. It does not by
itself lower-bound \(r\) after arbitrary invertible linear changes of phase
variables (a single new variable can mix several old coordinates) or after
nonlinear substitutions that move the cubic defect elsewhere. Any lower bound
for a transformed representation must be re-derived in the new coordinates.

### 3.5 Wire elimination and linear substitutions

- **Wire elimination of non-output linear XOR wires** (substituting affine
  definitions while preserving constraint degree \(\le2\); target-0 signed
  sums verified against exhaustive counts):
  - \(w=2\): vars \(9\to8\), constraints \(5\to4\), \(N=12\), cubic \(4\),
    \(r=3\); target count 8 = exhaustive 8.
  - \(w=3\): vars \(19\to15\), constraints \(13\to9\), \(N=24\), cubic \(13\),
    \(r=6\); target count 20 = exhaustive 20.
  - \(w=4\): vars \(33\to24\), constraints \(25\to16\), \(N=40\), cubic \(32\),
    \(r=10\); target count 48 = exhaustive 48.
  Wire elimination reduces circuit/phase size but not \(r\).

- **Invertible affine linear substitutions on the phase**
  (triangular input-bit mixes \(a_i\mapsto a_i\oplus a_{i-1}\),
  \(b_i\mapsto b_i\oplus b_{i-1}\); and a disjoint-pair multiplier shear
  \(\lambda_i\mapsto\lambda_i\oplus\lambda_{i+1}\)):
  - \(w=2\): cubic \(4\to5,5,6,6\), \(r=3\to3,3,3,3\), pack \(2\to2,2,2,2\);
    exact substituted signed sums all equal \(16=2^{2w}\), matching the
    unsubstituted sum.
  - \(w=3\): cubic \(11\to14,14,18,17\); \(r=6\to6,6,6,7\); pack
    \(5\to5,5,5,5\).
  - \(w=4\): cubic \(22\to28,28,37,33\); \(r=10\to10,10,10,12\); pack
    \(8\to8,8,8,8\).
  The tested substitutions did not decrease \(r\); the multiplier shear
  increased it at \(w=3,4\). This is a finite test, not a theorem about all
  invertible affine substitutions.

### 3.6 Tiny elliptic toys

Two actual prime-order elliptic groups over tiny fields were enumerated,
with exact group law in the script, and the forward scalar map
\(k\mapsto[k\bmod n]G\) was synthesized as a deterministic AND/XOR Boolean
circuit from its exact ANF truth table (point indices encoded in binary;
this is an exact tiny elliptic forward circuit, not a field-arithmetic
Montgomery ladder).

- **E/F\(_3\): \(y^2=x^3+2x+1\), \(\#E=7\), \(G=(0,1)\)**.
  Scalar bits \(n_{\rm in}=3\), output index bits 3. Circuit: 8 vars,
  5 constraints, 2 AND gates; phase \(N=13\), 2 cubic terms, \(r=2\),
  greedy packing 2, 4 branches. Exhaustive output counts: index 0 has 2
  preimages (\(k=0,7\)); indices \(1,\dots,6\) have 1 each. Unique-preimage
  targets \(k=1,\dots,6\): full-target signed count \(=1\) (matches
  exhaustive); verified 2-bit scalar-prefix counts for all six. All 8 full
  scalar prefixes for \(k=4\): exact count \(1\) only at prefix `100`,
  \(0\) elsewhere.
- **E/F\(_7\): \(y^2=x^3+x+6\), \(\#E=11\), \(G=(1,1)\)**.
  Scalar bits 4, output index bits 4. Circuit: 23 vars, 19 constraints,
  8 AND gates; phase \(N=42\), 8 cubic terms, \(r=3\), greedy packing 2,
  8 branches. Exhaustive output-index counts show five indices with 2
  preimages (from \(k\ge 11\)) and unique targets \(k=5,\dots,10\): verified
  full-target signed count \(1\) and 2-bit prefix counts for each. All 16
  full scalar prefixes for \(k=8\): exact count \(1\) only at `1000`, \(0\)
  elsewhere.

These toys verify the exact count semantics (full target count, output-bit
aggregate, and prefix-restricted 0/1 inverse-predicate count) on genuine
tiny elliptic maps. Their low \(r\) (2 and 3) reflects the very small
ANF-synthesized forward circuits; it is not evidence for or against the
cubic defect of field-arithmetic elliptic circuits. Notice even here
\(r=2>b/3=1\) and \(r=3>b/3\approx1.33\) for scalar bit lengths 3 and 4.

---

## 4. Full cost accounting, target, and stopping rule

Let \(S\) be circuit encoding size, \(m\) constraints, \(N=N_c+m\) phase
variables, and \(r\) the cubic-eliminating assignment-set size. The
implementation has:

\[
T_{\rm total}=C_{\rm construction}+C_{\rm reduction}
 +b\,2^r\operatorname{poly}(N).
\tag{7}
\]

- **Construction/preprocessing:** build quadratic constraints, phase ANF
  (at most \(O(N^2)\) terms here; general degree-3 phase from quadratic
  constraints has \(O(N^3)\) monomials worst-case), and hypergraph in
  polynomial time \(\operatorname{poly}(S)\).
- **Reduction \(C_{\rm reduction}\):** in this toy, exact minimum vertex
  cover is computed by branch-and-bound/iterative deepening. Worst-case this
  is exponential (about \(O(3^r\operatorname{poly}(N))\) nodes); the toy
  certifies exactness only on tiny hypergraphs (80/80 brute-force checks).
  A deployable version with \(r\le b/3\) would additionally need polynomial
  cover construction/certification; our diagnostic does not supply one. For
  the negative standard multiplier bound \(r\ge w\), no cover search is
  needed: the explicit disjoint-edge certificate proves the lower bound
  directly.
- **Evaluation:** each of the \(2^r\) branches performs one GF(2) elimination
  costing \(O(N^3)\) bit operations (bitmask rows; arithmetic exact with
  integers/Fractions of \(O(N)\) bits). Thus evaluation is
  \(O(2^r N^3)\) bit operations per count, and \(b\,2^r O(N^3)\) for \(b\)
  scalar-prefix queries to recover a \(b\)-bit scalar bit-by-bit (adaptive or
  nonadaptive prefix queries).
- **Memory:** \(O(N^2)\) bits for the elimination matrix plus
  \(O(N^2)\)--\(O(N^3)\) for phase/hypergraph; polynomial per branch.
- **Verification:** checking a returned prefix count and a candidate scalar
  by forward circuit evaluation is polynomial \(O(\operatorname{poly}(S))\);
  the exhaustive truth-table checks in the toy are diagnostic only and are
  not part of the algorithm cost.

With \(N=\operatorname{poly}(b)\), the target
\[
T_{\rm total}\le n^{1/3+o(1)}=2^{b/3+o(b)}
\]
requires
\[
r\le b/3+o(b)
\tag{8}
\]
together with polynomial \(C_{\rm construction},C_{\rm reduction}\) and
small polynomial \(N\). If \(r\ge b\), then \(2^r\ge2^b\asymp n\), already
worse than the \(n^{1/3}\) target and worse than generic square-root search.

**Stopping rule applied.** For the standard arithmetic multiplier, the
explicit disjoint AND-term packing gives \(r\ge w\). In the elliptic
application, field operands have width \(w\asymp b=\lceil\log_2 n\rceil\);
hence \(r\ge b>b/3\), so the disjoint-term obstruction already exceeds the
target in the standard encoding. Alternative encodings, redundant
constraints, affine wire elimination, and tested linear substitutions did
not defeat this obstruction at \(w\le4\) (and redundant/andgate encodings made
\(r\) larger). In accordance with the Priority 9 stopping rule, no expansion
into a general counting-engine programme was attempted.

---

## 5. Caveats and conclusion

1. **Not a universal lower bound:** (6) is proved for the fixed-coordinate
   standard encoding with independent constraint multipliers. Arbitrary
   nonlinear encodings, non-affine substitutions, or new arithmetic
   representations are not ruled out; the toy tests only the listed
   alternatives at \(w\le4\).
2. **Toy scale:** multiplier widths are 2--4 bits; elliptic toys are order
   7 and 11 with ANF-synthesized forward maps (not field-arithmetic scalar
   multiplication circuits). No asymptotic exponent is inferred from these
   finite sizes; only the explicit family lower bound (6) and exact failures
   of the tested alternatives are claimed.
3. **DLP semantics:** fixed-target counting alone gives 1 for every reachable
   target in an injective group, not \(k\). Only scalar-prefix-restricted
   counts give a genuine inverse predicate; the toy verifies these semantics
   exactly. No DLP algorithm or O(n^{1/3}) claim is made.
4. **Negative outcome is informative:** the exact quadratic-phase elimination
   mechanism itself works perfectly on tiny deterministic circuits
   (all 27 verified multiplier restriction instances plus affine and both
   elliptic toys match exhaustive counts exactly; Gauss engine 210/210;
   vertex cover 80/80), but the cubic defect of standard multiplication is
   already too large: a single width-\(w\) multiplier has \(r\ge w\), and the
   measured min cover grows superlinearly (\(3,6,10\) for \(w=2,3,4\)), with
   no tested encoding/substitution reducing it below the target.

## Audit note (`QUADRATIC_PHASE_AUDIT.md`, negative/stopped stands for tested encodings)

Temp rerun exit0,2.881s internal/3.102s wall, normalized output matches.
Verified210/210 Gauss sums,80/80 covers,+independent probes (all quadratic
forms n<=4,200/200 random covers,multiplier w2 unique witnesses); affine r0/N12,
standard r=3,6,10, cubics4,11,22,N14/32/58; wire-elimination8/20/48,
substitutions,27/27 restriction checks, elliptic E/F3 r2,E/F7 r3/prefix checks;
identity/GF2 formula/hitting-set reduction; no fixed-target->k assumption.
Anti-diagonal r>=w valid in stated scope (fixed basis,independent multipliers,
retained AND constraints,no coordinate mixing). Corrections:
1. "Full-target count=1 every reachable target" only for injective canonical
   scalars; toy b-bit map has wrap collisions (E/F3 index0 count2,E/F7 five
   indices count2).
2. "b or log b queries" wrong for exact prefix oracle: log b prefix doubling
   fails (2^L candidates); b adaptive queries correct and matches cost formula.
3. Stopping wording: r>=w applies standard truncated multiplier encoding not
   arbitrary field/elliptic arithmetic; finite w<=4 trends not asymptotic proof.
4. Cost caveats: current branch-and-bound reduction exponential O(3^r),
   subsetted sums checked only w2, worst-case phase memory O(N^4) bits with
   N-bit masks, forward evaluation certifies 1-count witnesses not 0-counts/
   exactness. No O(n^(1/3))/DLP claim.
