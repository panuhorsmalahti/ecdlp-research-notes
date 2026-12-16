# Displacement rank of translated elliptic interval-product matrices (Direction 5)

**Scope:** ordinary prime-field ECDLP setting of `CODEX_NEXT_IDEAS.md` Direction 5:
`E/F_p : y^2 = x^3 + a x + b`, `p > 3`, `#E(F_p)=n` prime, `G` of order `n`,
`n != p`, `H=[M]G`, `J=[M^2]G`, and

\[
A_{ij}(Q)=\prod_{a=1}^{M}\bigl(x(Q-[i]H-[j]J)-x([a]G)\bigr),
\qquad i,j\in\{1,\dots,M\}.
\tag{1}
\]

The 0-based formula in Direction 5 contains \(x([0]G)=x(O)=\infty\); we use the
equivalent 1-based indexing \(i,j,a=1,\dots,M\) to stay in the finite chart.
Reindexing only shifts the grid/root interval and does not change generic
displacement ranks.

**Code:** `displacement_rank_toy.py` · **Output:** `displacement_rank_output.txt`
(deterministic substantive output, ~11.4 s, exact mod-`p` arithmetic).
No existing workspace file was modified.

---

## 0. Verdict

**Negative.** For every natural elliptic-translation operator family tested
(ordinary index shifts; diagonal and shifted-diagonal scalings by
\(x([i]H),y([i]H),x([j]J),y([j]J)\) and rational combinations; rationally
weighted adjacent-translation templates; target-anchored weights; related
exact consecutive-interval quotient matrices; two-component \(x/y\) and block
matrices), the Sylvester displacement rank is **full**:

\[
\operatorname{rank}(L A-A R)=M \quad\text{(or }2M\text{ for }2M\times2M
\text{ blocks)}
\]

generically on the tested ordinary curves and targets. On the larger generated
curve `GEN7` (`p=80021, n=80231`), for **every** \(M=4,\dots,32\), all seven
representative operators have displacement rank exactly \(M\), so the measured
minimum grows linearly with slope \(1.0\). A full 938-operator two-term/
rational-weight scan also has minimum rank \(M\) at `GEN77` \(M=8,12\) and
`GEN7` \(M=16,24\), for both index-anchored and target-anchored weights.
A core suite of 3740 operator evaluations across 22 curve/\(M\) cases gave rank
\(M\) in 3736 and only four isolated rank-\((M-1)\) boundary/accidental drops
(all at \(M=4,5\); explained in §2.3).

Consequently:

- no bounded or subpolynomial displacement rank with \(M^{o(1)}\) generators
  was found;
- no fast matrix-vector, determinant, resultant or **entrywise zero-detection**
  operation in \(\widetilde O(M)\) is available;
- the tested families pass the Direction 5 stopping rule (linear-in-\(M\)
  displacement rank, supported by generic symbolic minors and \(M=4,\dots,32\)
  measurements, though not an unconditional theorem for every structured
  \(A(Q)\)).

**No \(O(n^{1/3})\) or sub-rho ECDLP algorithm is claimed.** All tests are
finite toys (\(p\le 80021,\ M\le32\)).

---

## 1. Exact structure and identities

Let \(I=\{1,\dots,M\}\), \(F_I(X)=\prod_{a=1}^M(X-x([a]G))\), and
\(u(P)=F_I(x(P))\). Then

\[
A_{ij}(Q)=u(Q-T_{ij}),\qquad T_{ij}=[i]H+[j]J.
\tag{2}
\]

As a rational function on \(E\), \(u\) has pole divisor \(2M[O]\) and zeros at
\([a]G,-[a]G\) (\(a=1,\dots,M\)).

### 1.1 Grid-flattening lemma (proved)

Because \(J=[M]H=[M^2]G\),

\[
T_{ij}=[i]H+[j]J=[i+Mj]H=[M(i+Mj)]G,
\]

and for \(i,j=1,\dots,M\), the integers \(i+Mj\) run consecutively over
\([M+1,M^2+M]\). Hence with \(T_k=u(Q-[k]H)\),

\[
A_{ij}=T_{i+Mj}.
\tag{3}
\]

Thus the row-major flattening of \(A\) is a **single consecutive block of
\(M^2\) values of a one-dimensional orbit sequence**. Row shift changes the
orbit offset by \(1\), column shift changes it by \(M\). The two matrix
directions are different strides of the same flattened sequence, so there is
no overlapping Toeplitz/Hankel symmetry inside the \(M\times M\) array. By
contrast, if one took \(J=H\) (not Direction 5), \(A_{ij}=u(Q-[i+j]H)\) would be
a Hankel matrix with rank-\(\le1\) classical displacement.

This stride mismatch is the basic obstruction to any ordinary
shift/Sylvester compression. It also explains why row/column weights related
to \([i]H\) and \([j]J\) do not create a recurrence: shifting \(i\to i+1\)
translates the evaluation point \(P=Q-[i]H-[j]J\) by the **fixed** \(-H\),
independent of \(i\), while \(j\to j+1\) translates it by \(-J=-[M]H\).

### 1.2 Rank of \(A\) and pole-obstruction facts (proved)

For fixed \(j\), the \(M\) functions \(Q\mapsto u(Q-T_{ij})\), \(i=1,\dots,M\),
have poles at the distinct points \(T_{ij}\) (since \(n>M^3\) in the tested
generic cases, all \(T_{ij}\) are distinct mod \(n\); more generally away from
collisions). If \(\sum_i c_i u(Q-T_{ij})=0\) as a rational function of \(Q\),
then near each pole \(T_{i_0j}\) only the term \(i=i_0\) has a pole, so
\(c_{i_0}=0\). Thus rows are linearly independent as functions, and
\(\det A(Q)\not\equiv0\): \(\operatorname{rank}A(Q)=M\) away from a finite
exceptional target set. The same pole argument on all \(M^2\) translates gives:

- **Lemma (linear independence of translates).** The \(M^2\) functions
  \(u(Q-T_{ij})\) are linearly independent over \(\mathbb F_p\).
- **Lemma (rank-0 displacement classification).** For constant matrices
  \(L,R\in\mathbb F_p^{M\times M}\), if \(L A(Q)=A(Q)R\) identically in \(Q\),
  then \(L=R=cI\) for one scalar \(c\) (and the displacement is identically
  zero). *Proof:* expand \((LA)_{ij}=\sum_p L_{ip}u(Q-T_{pj})\) and
  \((AR)_{ij}=\sum_q R_{qj}u(Q-T_{iq})\) in the basis of independent translates
  \(u(Q-T_{ab})\). Comparing the coefficient of \(u(Q-T_{ab})\) gives
  \(L_{ia}\delta_{jb}=R_{bj}\delta_{ia}\). Taking \(a=i,b=j\) gives
  \(L_{ii}=R_{jj}=c\) for all \(i,j\); \(a=i,b\ne j\) gives \(R_{bj}=0\);
  \(a\ne i,b=j\) gives \(L_{ia}=0\). ∎

So a nontrivial constant-coefficient displacement cannot vanish identically;
it can only be nonzero/full rank. Low positive rank \(<M\) is constrained by
higher minors but we did not prove an unconditional lower bound for all
structured \(A(Q)\); see §4.

### 1.3 Zero entries and interval membership (proved)

\(A_{ij}(Q)=0\) iff \(x(Q-[i]H-[j]J)=x([a]G)\) for some \(a\in\{1,\dots,M\}\),
i.e. \(Q-T_{ij}=\pm[a]G\) on the prime-order group. Writing \(Q=[q_0]G\) and
\(T_{ij}=[M(i+Mj)]G\), this is

\[
q_0\equiv M(i+Mj)\pm a \pmod n,\quad 1\le i,j,a\le M.
\tag{4}
\]

As \(k=i+Mj\) runs over consecutive integers, the multiples \(Mk\) are spaced
by \(M\) and the \(\pm a\), \(1\le a\le M\), fill the gaps; (4) is a
**consecutive interval of \(\approx M^3\) scalar logs**. Thus an entrywise
zero test for \(A\) is exactly the original interval-membership problem of
length \(M^3\) (the Direction 1 problem), not something made easier by
displacement structure alone.

### 1.4 Diagonal displacement and exact interval quotients

For diagonal \(L=\operatorname{diag}(\alpha_i)\),
\(R=\operatorname{diag}(\beta_j)\),

\[
(LA-AR)_{ij}=(\alpha_i-\beta_j)\,A_{ij},
\tag{5}
\]

a Hadamard (entrywise) product of \(A\) with the rank-\(\le2\) Cauchy-type
matrix \((\alpha_i-\beta_j)\). Generically this has full rank \(M\) even if
some weight differences vanish (zero entries do not force low rank; e.g.
\(x([M]H)=x([1]J)\) creates one zero entry while rank stays \(M\) on our
cases).

For the related **shifted-interval** matrix
\(H_{ij}=\prod_{a=s+j}^{s+j+M-1}(x(P_i)-x([a]G))\) (\(j=0,\dots,M-1\)), the
exact consecutive-interval quotient gives the two-sided identity

\[
H_{i,j+1}\,\bigl(x(P_i)-x([s+j]G)\bigr)
=
H_{i,j}\,\bigl(x(P_i)-x([s+j+M]G)\bigr),
\tag{6}
\]

verified exactly (`quotient_ok=True`) for \(M=8,12,16\). This is a diagonal
row/column **two-sided** recurrence between shifted root intervals, not a
Sylvester \(LA-AR\) with index-only generators for the fixed-interval
translated product \(A\) of (1). Even for \(H\), all tested displacement ranks
are full \(M\) (§2), and materializing \(H\) still costs \(\Theta(M^2)\)
entries.

---

## 2. Measurements (`displacement_rank_toy.py`)

Fixtures: workspace `T101` (\(p=101,n=107\)), `T211` (\(211,227\)),
`T1009` (\(1009,1013\)), `T4001` (\(4001,3917\)), plus two generated
prime-order curves `GEN77` (\(p=11003,n=10957,G=(0,3973)\)) and `GEN7`
(\(p=80021,n=80231,G=(0,12459)\)). All primality/curve/\(nG=O\) checks pass.
Targets \(Q=[q_0]G\) are selected deterministically to avoid zero entries,
duplicate grid \(x\)-coordinates, and zero weight denominators.

### 2.1 Core operator families

Tested on 22 curve/\(M\) cases:

| Family | Operators / definition |
|---|---|
| ordinary shifts | truncated and cyclic row/column shifts \(S_+,S_-,S_c,S_c^{-1}\), all sign combinations |
| diagonal scalings | \(D(a)A-A D(b)\) with \(a,b\in\{1,x,y,x^2,y^2,xy,x^{-1},y^{-1},x/y,y/x,(x-y)^{-1},(x+y)^{-1}\}\) evaluated on \([i]H\) (rows) and \([j]J\) (columns) |
| shifted diagonal | \(D(a)S A-A D(b)S\) for \(S=S_+,S_-,S_c\) |
| rationally weighted adjacent translation | \(L=D(a)S+D(c)I,\ R=D(b)S+D(d)I\), including all \(5^4=625\) templates on \(\{1,x,y,x^{-1},y^{-1}\}\), all \(12\times12\) single-term shifted pairs, and mixed truncated shifts = **938 operators**; full rational weights \(\{x/y,1/(x\pm y),\dots\}\) in representative templates |
| target-anchored weights | same diagonal/shifted templates with weights from \(x(Q-[i]H),y(Q-[i]H)\) and \(x(Q-[j]J),y(Q-[j]J)\) |
| two-component \(x/y\) | matrices \(X_{ij}=x(P_{ij})\), \(Y_{ij}=y(P_{ij})\), reciprocal kernel \(K_{ij}=1/(x(P_{ij})-x(G))\), and \(2M\times2M\) blocks \([[A,X],[Y,A]]\), \([[X,Y],[Y,X]]\) |

Representative summary (full row data in output):

| curve | \(M\) | rank \(A\) | shifts / diag / rwt / target minima | total operators \(<M\) |
|---|---:|---:|---|---:|
| T101 | 4 | 4 | 4 / 4 / 4 / 3 | 1 |
| T211 | 5 | 5 | 5 / 5 / 5 / 4 | 2 |
| T1009 | 4,7,10 | \(M\) | \(M,M,M,M\) each | 0 |
| T4001 | 4,8,12 | \(M\) | \(M,M,M,M\) (except one rwt drop at \(M=4\)) | 1 |
| GEN77 | 4,8,12,16,20,22 | \(M\) | \(M,M,M,M\) each | 0 |
| GEN7 | 4,8,12,16,20,24,28,32 | \(M\) | \(M,M,M,M\) each | 0 |

Core total: **3740 operator evaluations; 3736 have rank \(M\), 4 have rank
\(M-1\)**.

### 2.2 Full 938-operator scans

| curve / \(M\) | index-anchored weights min (#\(<M\)) | target-anchored weights min (#\(<M\)) |
|---|---|---|
| GEN77 / 8 | 8 (0) | 8 (0) |
| GEN77 / 12 | 12 (0) | 12 (0) |
| GEN7 / 16 | 16 (0) | 16 (0) |
| GEN7 / 24 | 24 (0) | 24 (0) |

All \(938\times8=7504\) operator evaluations have displacement rank exactly
\(M\).

### 2.3 The four isolated rank-\((M-1)\) core drops

All have defect \(1\), occur only at \(M=4,5\), and are **not** low-rank
compression:

- `T101 M=4`: `target:tsdiag 1-ix` — truncated shift operator has
  \(\operatorname{rank}L=\operatorname{rank}R=3=M-1\) (singular boundary
  truncation).
- `T211 M=5`: `target:tdiag 1-x` and `tdiag 1-ix` — here \(L=I\), \(R\) is
  diagonal with one column weight equal to \(1\), so \(LA-AR=A(I-R)\) has a
  zero column by construction; a trivial singular factor, not an elliptic
  relation.
- `T4001 M=4`: one rational-weight truncated template
  `rwt xy,ix|xy,iy t+`, rank \(3\); repeat on 30 other valid targets on the
  same curve/\(M\) gave 0/30 drops, while all larger \(M\) and other curves
  give full rank. This is an isolated finite-field/target coincidence.

No family showed rank \(M-1,M-2,\dots\) across \(M\) or curves.

### 2.4 Linear growth, \(M=4,\dots,32\) (`GEN7`)

For all 29 values \(M=4,\dots,32\), each of 7 representative operators
(truncated shift, two cyclic shifts, diagonal \(x\) and \(y\), cyclic
shifted-diagonal \(x\), rational weighted truncated) gave rank \(M\):

| \(M\) | rank \(A\) | shift trunc | shift cyc++ | shift cyc+- | diag \(x\) | diag \(y\) | sdiag-c \(x\) | rwt | min |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 4 | 4 | 4 | 4 | 4 | 4 | 4 | 4 | 4 |
| 8 | 8 | 8 | 8 | 8 | 8 | 8 | 8 | 8 | 8 |
| 12 | 12 | 12 | 12 | 12 | 12 | 12 | 12 | 12 | 12 |
| 16 | 16 | 16 | 16 | 16 | 16 | 16 | 16 | 16 | 16 |
| 20 | 20 | 20 | 20 | 20 | 20 | 20 | 20 | 20 | 20 |
| 24 | 24 | 24 | 24 | 24 | 24 | 24 | 24 | 24 | 24 |
| 28 | 28 | 28 | 28 | 28 | 28 | 28 | 28 | 28 | 28 |
| 32 | 32 | 32 | 32 | 32 | 32 | 32 | 32 | 32 | 32 |

`max |min_rank-M| = 0`; measured slope of min-rank vs \(M\) is \(1.0\).

### 2.5 Related quotient matrix and two-component blocks

- Exact consecutive-interval matrix \(H\) (\(M=8,12\) on `GEN77`, \(M=16\) on
  `GEN7`): quotient identity (6) `True`; rank \(H=M\); shift, cyclic-shift,
  diagonal, and cyclic shifted-diagonal displacement ranks all equal \(M\).
- Two-component matrices \(X,Y,K\) (\(M=8,12,16\)): rank and minimum
  displacement over the core suite both equal \(M\).
- Blocks \(B_1=[[A,X],[Y,A]]\), \(B_2=[[X,Y],[Y,X]]\): rank and minimum
  block-cyclic/component-shift displacement both equal \(2M\) (\(16,24,32\)).

### 2.6 Controls and symbolic generic check

- Uniform random \(M\times M\) matrices with the same core operator suite:
  rank and minimum displacement rank equal \(M\) for `GEN77` \(M=8,16\) and
  `GEN7` \(M=24,32\).
- Symbolic generic determinants over \(\mathbb Q\) (SymPy, independent matrix
  entries \(A_{ij}\)):
  \(\det(SA-AS)\ne0\), \(\det(((\alpha_i-\beta_j)A_{ij}))\ne0\), and a weighted
  two-term determinant nonzero for \(M=2,3\). Thus for each fixed operator the
  determinant is a nonzero polynomial in the entries of \(A\); full
  displacement rank is the generic case.

---

## 3. Critical assessment: displacement rank vs. zero search

### 3.1 Linear structure does not locate isolated zeros

Displacement rank controls **linear** operations on \(A\): fast
matrix-vector multiplication, Sylvester solves and some determinant
routines if \(L,R\) are shift-like and generators are known. The target
operation here is **entrywise zero detection**: \(A_{ij}(Q)=0\) is a Hadamard
(nonlinear) property of the entries. Even a bounded-rank Toeplitz-like or
Cauchy-like representation does not imply an \(O(M^{o(1)})\)-row time test
for an isolated zero entry; by (4), finding the zero of \(A\) is precisely
locating \(q_0\) in a consecutive interval of \(\approx M^3\) logs. The
product of all entries \(\prod_{i,j}A_{ij}\) is itself an interval product of
length \(\Theta(M^3)\); the known generic evaluator is the BDFLS two-level
\(\widetilde O(\sqrt{M^3})=\widetilde O(M^{3/2})\) method, not
\(\widetilde O(M)\). Matrix determinant/resultant nonzero tests do not detect
zero entries (our displacement matrices frequently have isolated zero entries
and full rank).

### 3.2 Cost accounting and hidden-preprocessing flags

| Object / operation | Cost in \(M\) | Status |
|---|---:|---|
| Weights \(x([i]H),y([i]H),x([j]J),y([j]J)\), target row/col weights | \(O(M)\) EC adds | legitimate, tested |
| Grid points \(P_{ij}=Q-[i]H-[j]J\), \(M^2\) of them | \(\Theta(M^2)\) EC adds/field elements | **required before A**, already exceeds \(\widetilde O(M)\) |
| Form all entries \(A_{ij}\): naive product of \(M\) factors at \(M^2\) points | \(\Theta(M^3)\) naive; \(\widetilde O(M^2)\) with fast multipoint evaluation of \(F_I\) | \(\Omega(M^2)\) output/live storage |
| Displacement generators \(G=\Delta(A)=U V^T\) with \(r=\operatorname{rank}\Delta\) | \(|U|+|V|=\Theta(rM)=\Theta(M^2)\) if \(r=M\) | formed from \(A\) = hidden \(\Theta(M^2)\) |
| Fitting/factorizing \(\Delta(A)\) after forming \(A\) | \(\ge\Theta(M^2)+M^\omega\) | disallowed hidden preproc |
| Any generator needing \(x(P_{ij}),y(P_{ij})\) for all \(i,j\), or pair table | \(\Theta(M^2)=\Theta(n^{2/3})\) at \(L=M^3=n\) | **excluded Bernstein-type scale** |
| Target zero/interval query | target \(\widetilde O(M)\) not achieved | no displacement mechanism |

Any displacement identity claiming \(\widetilde O(M)\) must supply \(O(M)\)
generators **without first forming \(A\)** and must support the actual
entrywise zero/resultant query. The tested operators have \(O(M)\) generators
but full rank \(M\), so \(A\) would require \(\ge\Theta(M^2)\) entry/generator
work. Conversely, an operator built from \(A\)'s entries or the \(M^2\) grid
would be circular/hidden preprocessing.

At cryptographic scale \(L=n,\ M=n^{1/3}\), even a hypothetical \(r=M^{o(1)}\)
displacement representation would face the zero-search issue of §3.1; the
observed \(r=\Theta(M)\) gives no compression at all.

---

## 4. Proved vs. empirical vs. open

**Proved (exact here):**

- Grid-flattening identity (3), stride mismatch \(1\) vs \(M\).
- Pole-degree \(2M\), linear independence of the \(M^2\) distinct translates
  \(u(Q-T_{ij})\); generic \(\operatorname{rank}A=M\).
- Rank-zero classification: \(LA=AR\) identically iff \(L=R=cI\).
- Zero-entry equivalence (4) to membership in a length-\(\Theta(M^3)\)
  scalar interval.
- Diagonal displacement formula (5); exact consecutive-interval quotient
  identity (6), verified exactly.
- Lower-bound accounting: any explicit/generator route through \(A\) or the
  \(M^2\) grid costs \(\Omega(M^2)\) time/space; displacement generators at
  observed full rank cost \(\Theta(M^2)\).

**Empirical / finite-toy:**

- Displacement rank exactly \(M\) (or \(2M\)) for all tested operator families,
  curves, targets and \(M=4,\dots,32\); 3736/3740 core evaluations full rank,
  the four rank-\((M-1)\) drops isolated to small-\(M\) boundary/accidental
  cases; all 7504 scans of the 938-operator family full rank; quotient and
  two-component matrices full rank.
- Generic symbolic determinant nonzero over \(\mathbb Q\) for \(M=2,3\);
  random-matrix controls full rank.

**Open / not proved:**

- An unconditional lower bound \(\operatorname{rank}(LA-AR)=M\) for all
  structured \(A(Q)\), all curves and all \(Q\), and for arbitrary constant or
  rational index weights \(L,R\). We verified it by finite arithmetic over
  many curves/targets and by nonvanishing generic determinants in independent
  entries; we did **not** produce a symbolic minor of the actual elliptic
  matrix \(A(Q)\) over \(\mathbb F_p(E)\) for general \(M\).
- Whether some non-Sylvester, two-sided, nonlinear, or special-curve
  representation could compress \(A\) differently.
- Unconditional impossibility for any nongeneric algebraic route. The
  stopping rule is triggered empirically and by explicit linear growth /
  generic minor nonvanishing for the listed operator families, not by a
  universal theorem.

**Files:** `DISPLACEMENT_RANK_OPTION.md`, `displacement_rank_toy.py`,
`displacement_rank_output.txt`.

## Audit note (`DISPLACEMENT_RANK_AUDIT.md`)

Negative verdict for tested operator families stands; rerun9.96s identical.
Verified flattening/stride, pole2M, translate independence, zero-entry interval,
diagonal Hadamard, quotient identity, fixtures,3740 core(3736+4),938-op/7504 scan,
GEN7 M4..32 linear, quotient/block/control/symbolic outputs. Corrections:
1. §1.2 det A(Q)!=0 fixed-j pole argument only constant-coeff row independence,
   not nonvanishing determinant over Fp(E) (counterexample); conclusion empirical
   at tested targets.
2. core_ops weight bug: "1/x" not wdict key ("ix" is), 2/3740 ops duplicate
   diag y-y; intended rational template untested in core.
3. §2.1 coverage overstated: pure diag/sdiag only5 weights not12; ordinary shifts
   5 pairs not all sign combos; target suite reduced; blocks5 shift ops.
4. Drops target-specific: T101 1/35 valid, T211 6/70 both tdiag, T4001 0/30
   claim reproduced, exhaustive2/3836; T101 boundary truncation not structural.
5. Hankel displacement rank generically2 not<=1; exact zero interval length
   M^3+M+1 not exactlyM^3 (cyclic mod n).
6. Symbolic minors independent-entry generic only not actual elliptic A(Q);
   Direction5 symbolic-minor stopping condition strictly not met. §0 no fast
   op scoped to tested families; no universal LB. Cost caveats correct.
