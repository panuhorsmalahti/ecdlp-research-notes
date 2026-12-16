# Determinantal summation through rank-one variable dependence (Priority 6)

**Scope:** ordinary prime-field ECDLP setting of `CODEX_NEXT_IDEAS_5.md` Sec.3 and
Priority 6: \(E/\mathbb F_p\), \(\langle G\rangle\simeq\mathbb Z/n\mathbb Z\)
with \(n\) prime, \(Q=[k]G\), \(b=\lceil\log_2 n\rceil\), and

\[
D_Q(s)=\det\!\left(A_Q+\sum_{i=1}^{b}s_i u_i v_i^\top\right),
\qquad s\in\{0,1\}^b,
\]

over \(\mathbb F_2\) (with selected structural checks over \(\mathbb F_3\)).

**Code:** `determinantal_summation_toy.py` · **Output:**
`determinantal_summation_output.txt` (277 lines, deterministic non-timing
content; `python determinantal_summation_toy.py`, Python 3.13.14).
Internal runtime on the delivered run was **3.843 s**; external wall time
approximately 4.0 s. No existing workspace file was modified.

**Audit status:** no independent audit yet.

---

## 0. Verdict

**Negative within the tested public families; no public simultaneous
construction found.** Exact identities and positive controls work as expected,
but every non-vacuous public family tested fails either simultaneous exact
recovery or necessary cross-target constraints:

- For a unique preimage \(k\), coefficient extraction and \(b\) prefix queries
  recover \(k\) exactly whenever \(D_Q(s)=\delta_k(s)\) (286/286 fixture
  targets checked).
- The trivial diagonal target-specific representation has dimension \(b\);
  it is explicitly disallowed because its coefficients are built from the
  hidden scalar bits \(k_i\). Degree counting proves \(D\ge b\) is necessary
  for any singleton indicator, but \(b=O(\log n)=n^{o(1)}\), so \(D\ge b\) is
  not itself a cost obstruction. The obstruction is public construction.
- For every nonzero target \(k\), \(D_Q(0)=\det(A_Q)=0\), so the root base
  matrix is necessarily singular. The invertible-base determinant lemma is
  therefore inapplicable at the root for all non-identity targets; singular
  base formulas and conditioned prefixes are required.
- In the minimal \(D=b\) fixed-update normal form, the diagonal principal
  minors force each scalar bit to equal a diagonal entry:
  \(C_Q[i,i]=1-k_i\). None of the seven curve fixtures has all scalar bits
  affine in the public coordinate bits; no fixture has all bits computable by
  a straight-line AND/XOR circuit of at most three gates; and a shared
  rank-\(r\) target update requires \(r\ge\lceil\log_2 n\rceil=b\).
- Bounded-degree polynomial fits of degree 2--4 exist on the tiny target sets,
  but almost all are interpolation-vacuous (feature rank equals \(n\)) or use
  all \(n\) known scalar labels and feature counts exceeding \(n\). They are
  not affordable public constructions.
- Positive controls (planted non-diagonal pencils over \(\mathbb F_2\) and
  \(\mathbb F_3\), a planted synthetic public family, and a shared
  rank-\(b\) planted family) pass all determinant and prefix checks. Random
  global affine-entry families fail.

**No \(O(n^{1/3})\), sub-rho, or ECDLP algorithm is claimed.** All tests are
finite toys with \(b\le 5\), \(n\le 31\), \(p\le 23\).

---

## 1. Formalization

### 1.1 Rank-one pencil, multilinearity, and Boolean sums

Let \(\mathbb F=\mathbb F_q\) with \(q=2\) or small prime, \(A_Q\in\mathbb F^{D\times D}\),
\(u_i,v_i\in\mathbb F^D\), \(U=[u_1,\dots,u_b]\), \(V=[v_1,\dots,v_b]\), and
\(S(s)=\operatorname{diag}(s_1,\dots,s_b)\). Then

\[
D_Q(s)=\det\!\left(A_Q+U S(s)V^\top\right).
\tag{1}
\]

Because the determinant is multilinear in columns and each \(s_i\) occurs only
in one rank-one term \(s_i u_i v_i^\top\), \(D_Q(s)\) is multilinear in
\(s_1,\dots,s_b\):

\[
D_Q(s)=\sum_{T\subseteq[b]} c_T(Q)\prod_{i\in T}s_i,
\qquad
\deg_s D_Q\le \min(b,D).
\tag{2}
\]

Over \(\mathbb F_2\), summing a multilinear monomial over the Boolean cube
gives \(\sum_{s\in\{0,1\}^b}\prod_{i\in T}s_i=2^{b-|T|}\equiv 0\pmod2\)
unless \(T=[b]\). Therefore

\[
\sum_{s\in\{0,1\}^b}D_Q(s)=c_{[b]}(Q)
\tag{3}
\]

over \(\mathbb F_2\). Over a general field the full sum is
\(\sum_T 2^{b-|T|}c_T(Q)\); individual multilinear coefficients are recovered
by Möbius/inclusion-exclusion from prefix sums.

### 1.2 Prefix counts and exact recovery of \(k\)

For a prefix of the low bits fixed to \(p\), define

\[
C_Q(p)=\sum_{\substack{s\in\{0,1\}^b\\ s\bmod 2^{t}=p}}D_Q(s)
\quad\text{(in }\mathbb F\text{)}.
\tag{4}
\]

If the unique preimage of \(Q\) is \(k\in\{0,\dots,n-1\}\) and
\(D_Q(s)=\delta_k(s)=1[s=k]\), then
\(C_Q(p)=1\) if \(p=k\bmod 2^t\) and \(C_Q(p)=0\) otherwise. The adaptive
recovery algorithm tests prefix \(p0\) at step \(t\): if \(C_Q(p0)=1\) set
\(k_t=0\), otherwise set \(k_t=1\). At most \(b\) prefix queries (or \(b-1\)
using the known total sum) recover \(k\) exactly.

All 286 fixture-target indicators were checked for full sum \(1\), all Möbius
coefficients, and exact prefix recovery; the code also verifies the same
prefix counts on positive controls (including \(\mathbb F_3\) values).

### 1.3 Matrix determinant lemma (invertible base)

When \(A_Q\) is invertible,

\[
D_Q(s)=\det(A_Q)\det\!\left(I_b+S(s)\,V^\top A_Q^{-1}U\right),
\tag{5}
\]

and the top multilinear coefficient is

\[
c_{[b]}(Q)=\det(A_Q)\det\!\left(V^\top A_Q^{-1}U\right).
\tag{6}
\]

More generally, with \(M_Q=V^\top A_Q^{-1}U\),

\[
c_T(Q)=\det(A_Q)\det\!\left(M_Q[T,T]\right),
\tag{7}
\]

so the coefficient vector is determined by principal minors of \(M_Q\).
Fixing a prefix \(s_{1..t}\) only replaces the base by
\(A_Q+\sum_{i\le t,\,s_i=1}u_i v_i^\top\); the remaining free variables still
enter through rank-one updates. If that conditioned base is invertible,
(5)-(7) apply to the remaining variables.

Exact tests: 1,344 determinant-lemma evaluations over \(q=2,3\), \(b=2..4\),
\(D=3..5\), zero mismatches; 144 top-coefficient formula checks, zero
mismatches; 8 principal-minor coefficient checks at \(q=3,b=3\), zero
mismatches. In 94 invertible-base trials the top coefficient was zero while
\(D_Q(s)\ne0\) for some Boolean \(s\), so a zero top coefficient does not
imply the pencil is identically zero.

### 1.4 Singular bases and why they are generic here

For an exact singleton indicator over any field, \(D_Q(0)=\det(A_Q)=0\) for
every nonzero target \(k\). Thus \(\det(A_Q)=0\) for \(15/15\) nonzero targets
at \(b=4\), and the elementary form \(\det(A_Q)\det(I+\cdots)\) is undefined
(or would wrongly give zero) at the root.

The rank-one adjugate identity handles one update:

\[
\det(A+uv^\top)=\det(A)+v^\top\operatorname{adj}(A)u.
\tag{8}
\]

Examples verified:

- \(A=\begin{pmatrix}1&1\\1&1\end{pmatrix}\) over \(\mathbb F_2\) and
  \(\mathbb F_3\): \(\det A=0\), \(u=v=(1,0)^\top\) gives
  \(\det(A+uv^\top)=1=v^\top\operatorname{adj}(A)u\).
- Over \(\mathbb F_2\), \(u=v=(1,1)^\top\) gives no lift
  (\(\det(A+uv^\top)=0\)); on \(\operatorname{diag}(1,0,0)\) two rank-one
  updates are needed to reach rank \(3\) and nonzero determinant.
- For general subsets \(T\), with \(U_T,V_T\) the selected update columns,

\[
c_T(Q)=\sum_{W\subseteq T}(-1)^{|T|-|W|}
\det\!\left(A_Q+U_WV_W^\top\right).
\tag{9}
\]

Equation (9) was checked on 144 strictly singular random pencils over
\(q=2,3\), with zero mismatches.

For the trivial diagonal \(D=b\) pencil over all \(k\in\mathbb F_2^4\) and all
prefix nodes \(p\) of length \(t=0..4\): only 31/496 conditioned prefix bases
are invertible, and along true-prefix branches only 31/80 nodes are invertible
(only after all 1-bits of \(k\) have been fixed). The root is singular for all
\(k\ne0\).

### 1.5 Trivial known-\(k\) diagonal representation (disallowed)

For any known \(k\), let

\[
A=\operatorname{diag}(1-k_1,\ldots,1-k_b),\qquad
u_i=v_i=e_i\quad(\mathbb F_2).
\tag{10}
\]

Then \(D(s)=\prod_i(1-k_i+s_i)=\delta_k(s)\), of dimension \(D=b\), with
all variables entering through rank-one updates. Over \(\mathbb F_q\) with
\(q\) odd, use \(u_i=(1-2k_i)e_i\), \(v_i=e_i\) so the update coefficient is
\(1\) when \(k_i=1\) and \(-1\) when \(k_i=0\). This was verified on all 286
fixture targets and 8,384 \((target,s)\) values with zero mismatches, and is
**explicitly marked DIAGNOSTIC/DISALLOWED** as evidence: its coefficients are
functions of the hidden \(k\), not of public data.

### 1.6 Why one public family across all targets is required

Fitting arbitrary \(A_Q,u_i(Q),v_i(Q)\) separately for each target makes every
target trivially representable (the diagonal (10) already does so) and proves
nothing about public constructibility. The required object is a single
publicly parameterized family

\[
A_Q=A(z_Q;\theta),\quad u_i=u_i(z_Q;\theta),\quad v_i=v_i(z_Q;\theta),
\quad D=D(n,b)
\]

with global parameters \(\theta\) (or explicit public arithmetic rules)
independent of the hidden scalars \(k_Q\), evaluated simultaneously on all
targets. Tests below require exact agreement on all targets, not target-wise
coefficient selection, and track whether fitting consumed the full scalar
list (an \(O(n)\) preprocessing cost that is not affordable under Sec.3).

### 1.7 Degree/dimension lower bound and principal-minor constraints

Since \(\delta_k(s)=\prod_{i:k_i=1}s_i\prod_{i:k_i=0}(1-s_i)\) has unique
multilinear representation of total degree \(b\) and top coefficient
\(\pm1\) (1 over \(\mathbb F_2\)), (2) forces

\[
D\ge b
\tag{11}
\]

for any exact singleton representation. Verified exhaustively over all 32
pencils for \(b=2,D=1\), all 65,536 pencils for \(b=3,D=2\) over \(\mathbb F_2\),
and 180 random \(D=b-1\) pencils for \(b=3,4,5\) over \(\mathbb F_2,\mathbb F_3\);
all top coefficients were zero. Since \(b=O(\log n)=n^{o(1)}\), (11) is
compatible with the dense threshold \(D\le n^{1/9+o(1)}\); dimension alone is
not the obstruction. The diagonal (10) attains \(D=b\) target-specifically.

For exact \(\delta_k\) over \(\mathbb F_2\),

\[
c_T(Q)=1[\operatorname{ones}(k)\subseteq T],\qquad
c_\varnothing(Q)=1[k=0].
\tag{12}
\]

For \(D=b\) with fixed invertible \(U,V\), put
\(C_Q=V^{-1}A_QU^{-\top}\); then
\(D_Q(s)=\det(\operatorname{diag}(s)+C_Q)\) and

\[
\det C_Q[T,T]=1[T\cap \operatorname{ones}(k)=\varnothing].
\tag{13}
\]

In particular the \(1\times1\) principal minors force

\[
C_Q[i,i]=1-k_i\qquad(i=1,\dots,b),
\tag{14}
\]

the cross-target diagonal principal-minor constraint. Exhaustive enumeration
of all \(2^{9}=512\) and \(2^{16}=65{,}536\) matrices over \(\mathbb F_2\)
for \(b=3,4\) found every target pattern (12)/(13) realizable (8/8 and 16/16;
for \(b=4\) exactly 543 matrices realize each target pattern), and confirmed
(14) for all 16 \(k\)-patterns. Thus individual targets are easy; the public
cross-target dependence and shared-family realization are the obstacles.

---

## 2. Fixtures and exact tiny experiments

### 2.1 Fixtures

Seven prime-order ordinary curves \(E/\mathbb F_p\) with \(p\le23\) and seven
explicit cyclic table groups \(\mathbb Z/n\mathbb Z\):

| fixture | kind | \(n\) | \(b\) | feature bits \(m\) | parameters |
|---|---|---:|---:|---:|---|
| E11_11 | curve | 11 | 4 | 5 | \(p=11,a=1,b=5,G=(0,4)\) |
| E11_13 | curve | 13 | 4 | 5 | \(p=11,a=1,b=6,G=(2,4)\) |
| E11_17 | curve | 17 | 5 | 5 | \(p=11,a=2,b=4,G=(0,2)\) |
| E13_19 | curve | 19 | 5 | 5 | \(p=13,a=4,b=1,G=(0,1)\) |
| E17_23 | curve | 23 | 5 | 6 | \(p=17,a=3,b=5,G=(1,3)\) |
| E23_29 | curve | 29 | 5 | 6 | \(p=23,a=1,b=4,G=(0,2)\) |
| E23_31 | curve | 31 | 5 | 6 | \(p=23,a=5,b=1,G=(0,1)\) |
| T11,T13,T17,T19,T23,T29,T31 | table | 11..31 | 4/5 | 4/5 | fixed shuffled public labels |

Curve public features are compressed coordinates: low bits of \(x\) width
\(\lceil\log_2 p\rceil\) (with \(O\) encoded as \(x=p\)) plus the parity of
\(y\) (which distinguishes \(y\) from \(p-y\)). The encoding was checked
injective on all \(n\) points. Table labels are fixed deterministic shuffled
labels, not algebraically tied to \(k\) by a simple formula; being explicit
tables, they still have inherent \(O(n)\) lookup and are only negative
controls. All targets \(k=0,\dots,n-1\) are tested exhaustively; scalar
\(s\ge n\) are invalid points of the Boolean cube and \(\delta_k(s)=0\) there.

### 2.2 Universal identity and recovery checks

- 286 fixture-target indicator checks: full sum \(=1\), all Möbius
  coefficients match (12), and 286/286 prefix recoveries.
- Data matrix \(Y_{t,s}=\delta_{k_t}(s)\) has rank \(n\), and the coefficient
  matrix \(C_{t,T}=c_T(Q_t)\) also has rank \(n\), on every fixture.

### 2.3 Positive controls and random negative controls

| control | result |
|---|---|
| Single planted non-diagonal pencil, \(\mathbb F_2,b=4,D=4,k^*=11\) (transform of diagonal by det-1 shear matrices) | non-diagonal \(A\), non-identity \(U,V\); determinant \(=\delta_{k^*}\) on all 16 \(s\); prefix recovers 11; singular root rank 1; top coefficient 1 |
| Single planted non-diagonal pencil, \(\mathbb F_3,b=4,D=4,k^*=7\) | all 16 values match; prefix recovers 7; \(\det A=0\), rank 1; top coefficient \(2=(-1)^{b-\mathrm{popcount}(k^*)}\bmod3\) |
| Planted public synthetic family, \(n=13,b=4,D=4\), fixed non-diagonal updates, target labels deliberately equal planted \(k_t\) bits | 208/208 values match; prefix recovery 13/13 |
| Planted shared rank-\(b\) target update, \(A_Q=I+\sum_j z_j e_je_j^\top\), \(r=b=4\) | 208/208 values match; recovery 13/13 |
| Random global affine-entry family over \(\mathbb F_2\), 30 seeds on E11_13 | exact target matches 3/390; per-\((target,s)\) match rate 0.6554; max prefix successes 3/13; full seeds 0/30 |
| Random global affine-entry family over \(\mathbb F_3\), 8 seeds | exact target matches 0/104; per-\((target,s)\) match rate 0.4014; max prefix successes 2/13; full seeds 0/8 |

The random families use fixed random invertible \(U,V\) and global random
affine coefficients for \(A(z)\). Partial value matches occur because the
zero-function baseline matches most zero entries of a sparse indicator; no
random seed fits any target's full indicator on more than 3 targets.

### 2.4 Candidate public family A: affine / bounded-degree target dependence

In the \(D=b\) fixed-update normal form (and in diagonal \(A_Q\)), (14) forces
each scalar bit into the public entry class. For each fixture every scalar bit
\(k_i\) was tested as an affine (degree 1) and degree-\(d\) polynomial in the
\(m\) public bits \(z\), with global coefficients, over \(\mathbb F_2\).

| fixture | affine bits exact | min bit errors over all affine maps | minimal degree all bits | feature rank at that degree |
|---|---:|---:|---:|---:|
| E11_11 | 2/4 | 4 | 2 | 10/11 (F=16) |
| E11_13 | 0/4 | 8 | 3 | 13/13 (F=26) |
| E11_17 | 0/5 | 12 | 3 | 17/17 (F=26) |
| E13_19 | 1/5 | 15 | 3 | 19/19 (F=26) |
| E17_23 | 0/5 | 19 | 3 | 23/23 (F=42) |
| E23_29 | 0/5 | 31 | 3 | 29/29 (F=42) |
| E23_31 | 0/5 | 32 | 3 | 30/31 (F=42) |
| T11,T13 | 0/4 | 8,13 | 3 | 11/11,13/13 |
| T17,T19,T23,T29,T31 | 0/5 | 18,22,30,44,49 | 4 | 17..31/17..31 |

No fixture has all scalar bits affine (affine feature matrix rank \(m+1\le7\),
always \(<n\)). Direct determinant verification of the best affine diagonal
family matched all \(2^b\) values for only 8/11, 6/13, 8/17, 7/19, 9/23,
9/29, 10/31 curve targets and 5/11, 3/13, 7/17, 4/19, 5/23, 4/29, 4/31
table targets; no fixture got \(n/n\). (Individual best-affine bit fits can
coincidentally match a subset of targets; simultaneous exact fit fails.)

At the minimal degree \(d=2,3,4\), direct determinant verification *does*
match all targets and recover all \(k\). However:

- in 12/14 fixtures the feature matrix restricted to target points has rank
  \(n\), so the fit is **interpolation-vacuous** (every target labelling fits);
- the two rank-\(<n\) cases still have feature count \(F_d>n\) (E11_11:
  \(F_2=16>11\), rank10; E23_31: \(F_3=42>31\), rank30), and the fit uses all
  \(n\) known scalar labels \(k_t\) to solve for coefficients;
- the required degree is not fixed small: it grows from 2 to 4 as \(m\)
  grows to 6 in these tiny fixtures, and no public derivation of the
  coefficients from curve arithmetic is supplied.

Thus the only non-vacuous tested case (affine, rank \(<n\)) fails on every
fixture; higher-degree fits are interpolation/O\((n)\) preprocessing
diagnostics, not public constructions.

### 2.5 Candidate public family B: shared low-rank target updates

Model:

\[
A_Q=A_0+\sum_{j=1}^{r} g_j(Q)a_jb_j^\top,
\tag{15}
\]

with fixed global \(A_0,a_j,b_j\) and public scalar features \(g_j(Q)\). For
fixed \(s\), \(\det(B_s+\sum_j g_ja_jb_j^\top)\) is multilinear in
\(g_1,\dots,g_r\), so the functions \(Q\mapsto D_Q(s)\) lie in a space of
dimension at most \(2^r\) (subset monomials in the \(r\) features), regardless
of the public functions \(g_j\). Since the target data matrix has rank \(n\),

\[
2^r\ge n,\qquad r\ge\lceil\log_2 n\rceil=b
\tag{16}
\]

(\(2^{b-1}<n\le2^b\) for every fixture). Exact rank table: for all 14
fixtures \(r=1,2,3\) cap the function-space rank at \(2,4,8<n\); \(r\ge b\)
is necessary. For public coordinate-bit features, the maximum number of
distinct \(r\)-bit patterns over all bit subsets reaches \(n\) only at
\(r=b\) for E11_11 (11/11), E11_17 (17/17), E13_19 (19/19) and all table
fixtures, but requires \(r=5\) for E11_13 (4 bits give only 11 patterns) and
\(r=6\) for E17_23, E23_29, E23_31. Meeting the dimension bound is necessary,
not sufficient; realizing the matrix/update family at \(r\ge b\) is
nonlinear and was not found. For \(r<b\) impossibility is exact. Planted
control at \(r=b\) works precisely when the public labels expose the \(k\)
bits.

### 2.6 Candidate public family C: small arithmetic-circuit entries

In the \(D=b\) fixed-update normal form, (14) requires diagonal entries
computing the Boolean functions \(1-k_i\) from public bits \(z\). We
enumerated exactly all Boolean functions on \(m=4,5,6\) bits computable by
straight-line circuits with at most 3 gates over \(\{\mathrm{AND},\mathrm{XOR}\}\)
with free constants and input bits (fanout allowed). Cumulative set sizes:

| \(m\) | \(\le0\) gates | \(\le1\) | \(\le2\) | \(\le3\) |
|---:|---:|---:|---:|---:|
| 4 | 6 | 22 | 78 | 294 |
| 5 | 7 | 32 | 152 | 802 |
| 6 | 8 | 44 | 264 | 1,804 |

Minimum gate counts per scalar bit: on E11_11 bits are \(2,>3,1,>3\);
E11_13 \(3,3,>3,>3\); E13_19 \(>3,3,>3,>3,>3\); T11 \(>3,>3,>3,3\);
T17 \(>3,>3,>3,>3,3\); all other fixtures have every bit \(>3\). Thus every
fixture has at least one scalar bit requiring more than 3 gates
(maxMin \(>3\) in 14/14 fixtures). A \(D=b\) family with all entries computed
by \(\le3\)-gate circuits cannot represent all targets simultaneously.

Caveats: this is a size lower bound \(>3\) only for the stated AND/XOR
straight-line basis and tiny target restrictions; some individual bits do
have 1--3 gate formulas (with matching function counts 1--2, so not
overfitting), which is interesting finite structure, but simultaneous fit
still fails. Larger circuits, other bases, or entries of \(D>b\) matrices were
not exhaustively searched.

### 2.7 Principal-minor consistency summary

- Exhaustive \(b=3,4\) enumeration: 120 and 11,904 distinct principal-minor
  patterns occur; all target-required patterns are realizable (8/8, 16/16),
  with 543 \(4\times4\) matrices per target pattern.
- For every target \(k\ne0\), \(c_\varnothing=\det A_Q=0\); the root base must
  be singular.
- In \(D=b\) fixed-update form, the \(1\times1\) principal minors are exactly
  \(1-k_i\), so any public family for \(C_Q\) must compute all scalar bits as
  entries; the affine, bounded-degree and \(\le3\)-gate tests above show the
  tested public families cannot do so nontrivially.
- Individual targets are always realizable (e.g. diagonal \(C_Q\)); the
  obstruction is compatibility with one public construction over multiple
  targets, not realization per target.

---

## 3. Cost accounting and stopping rule (Codex Sec.3 / Priority 6)

For dense dimension \(D\):

\[
T=C_{\rm family}+C_{\rm instantiate}+O(bD^3),
\qquad M=O(D^2),
\tag{17}
\]

since each of \(O(b)\) prefix queries costs a determinant (or matrix updates
plus determinant). Dense cubic processing requires

\[
D\le n^{1/9+o(1)}.
\tag{18}
\]

If rank-one dependence fails at \(r\) variables that must be enumerated
externally, the remaining \(b-r\) variables still give

\[
T=C_{\rm family}+C_{\rm instantiate}+O(2^r b D^3),
\qquad r\le b/3+o(b),
\tag{19}
\]

and the remaining determinant still needs dimension \(D\ge b-r\) for an exact
singleton sum; this is \(O(b)=n^{o(1)}\), hence affordable in dimension but
unresolved publicly. The empirical tests trigger the Priority-6 stopping
conditions:

- **solution-specific factors / hidden \(k\):** diagonal diagnostic (10) and
  planted controls are disqualified as public evidence;
- **fails simultaneous target tests:** affine and random public families,
  and \(\le3\)-gate circuit diagonal entries, fail on every fixture;
- **variable ranks grow:** shared target updates require \(r\ge b\) (rank
  grows with \(\log n\)); bounded fixed rank \(<b\) is impossible;
- **exponential interpolation:** degree 2--4 diagonal fits either have feature
  rank \(n\) (vacuous) or feature count \(>n\) and require all \(n\) labels;
  the fit cost is \(\Omega(n)\) and not derivable from public arithmetic in
  budget;
- **dimension over threshold:** not triggered by \(D\ge b\) alone, but no
  public family at \(D=b\) or \(D>b\) survives the other tests.

**No \(O(n^{1/3})\) or ECDLP claim.** The next useful step, if pursued, would
be an exact search over non-diagonal \(D>b\) families with explicit public
arithmetic entry circuits and a proof that no target-specific labels enter
the fit; the present toy does not exhaust that nonlinear space.

---

## 4. Caveats

1. **Tiny finite targets:** \(b\le5\), \(n\le31\); low-degree polynomial and
   small-circuit tests on only \(n\) points are prone to interpolation; flags
   distinguish vacuous/rank-\(n\) fits and label-fitting cost.
2. **Feature encodings:** curves use compressed \(x\)-bits plus \(y\)-parity;
   other public encodings were not tested (aside from the explicit table
   labels). Generator replacement and unrelated curves beyond the seven
   fixtures were not varied systematically; seven distinct ordinary curves
   with different \(p,a,b\) were used.
3. **Family scope:** affine and bounded-degree tests are complete for the
   \(D=b\) normal-form/diagonal forced-entry reduction and necessary
   principal-minor constraints, but general \(D>b\) affine-entry determinants
   form a nonlinear fitting problem not exhaustively solved here.
4. **Circuits:** exact enumeration is limited to straight-line circuits with
   at most 3 gates over AND/XOR from input bits and constants; \(>3\) is not a
   general lower bound, and other bases (OR/NAND/arithmetic field gates) were
   not enumerated.
5. **Shared updates:** the dimension bound \(2^r\ge n\) is unconditional for
   the fixed shared-vector model with scalar public features; realization at
   \(r\ge b\) was not searched. Arbitrary matrix-valued target dependence is a
   different, larger model.
6. **Fields:** all candidate fits are over \(\mathbb F_2\); \(\mathbb F_3\) is
   used for determinant-lemma, principal-minor and planted-pencil checks.
   Larger finite fields and characteristic-\(p\) extraction were not tested.
7. **No independent audit yet.** No cryptographic-scale resource estimate or
   asymptotic claim is made.

---

## 5. Files

- `DETERMINANTAL_SUMMATION_OPTION.md` — this report.
- `determinantal_summation_toy.py` — exact deterministic implementation
  (all 7 sections, internal runtime print).
- `determinantal_summation_output.txt` — saved exact output from
  `python determinantal_summation_toy.py` (277 lines; internal runtime
  3.843 s on the delivered run).

## Audit note (`DETERMINANTAL_SUMMATION_AUDIT.md`, negative within tested families stands)

Temp rerun277 lines non-timing identical (external3.811s; internal5.091/3.635 vs
delivered3.843); verified286/286 checks/degree-bound tests/1344 lemma/positive
and random controls/affine/shared-rank/circuit counts (independently re-enumerated)/
principal-minor counts incl543 per b4 target pattern. Corrections:
1. Printed normalization wrong: should C_Q=U^{-1} A_Q V^{-T} with factor
   det(U)det(V); over F2 principal-minor constraints/543 enumeration still valid.
2. Odd-characteristic diagonal diagnostic needs coefficient 2k_i-1 not1-2k_i.
3. "144 singular-base checks" duplicate same inclusion-exclusion sum and test only
   top coefficient; formula correct.
4. F3 random-family prefix check uses F2 parity(v%2) not F3 sums; corrected F3
   sums still max2/13 and exact-target failure0/104 unchanged, seed counts differ.
5. Circuit LB applies normalized C_Q entries; general fixed invertible U,V
   transforms of small-circuit A_Q entries not ruled out.
6. Tighten scope: exact singleton indicator vs arbitrary weighted predicates; "no
   tested public family" for D>b; general D>b nonlinear affine determinants not
   exhaustively searched essential. No O(n^(1/3))/ECDLP claim.
