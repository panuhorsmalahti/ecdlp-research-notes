# Independent verification: every nonsplit normalized additive 2-cocycle has point-pair rank \(n-1\)

**Verdict.** The proposition in `CODEX_NEXT_IDEAS_7.md` Sec. 3.1 is **true as stated** for prime \(n\), over \(\mathbb F_n\). The proof strategy is correct. Two points need clarification, but neither overturns the result:

1. **Symmetry is neither assumed nor needed.** It is in fact automatic for prime \(n\) and trivial coefficients, but the rank proof does not use it.
2. **The "consecutive column differences" step needs the cyclic wrap difference** (or a short extra independence argument for the ordinary \(n-1\) differences). Taking \(C_{\bullet,0}-C_{\bullet,n-1}=\pi(v_{n-1})\) makes the proof immediate. The ordinary \(n-1\) differences are also independent; this was checked exhaustively below.

No other missing hypothesis, boundary case, sign, or index error was found. Exhaustive computation for \(n=2,3,5,7\) confirms the theorem.

---

## 1. Definitions and the symmetry question

Let \(n\) be prime, \(G=\mathbb Z/n\mathbb Z\), and \(c:G\times G\to\mathbb F_n\) satisfy:

- normalization: \(c(0,j)=c(i,0)=0\);
- additive 2-cocycle identity:
  \[
  c(i,j)+c(i+j,k)=c(j,k)+c(i,j+k)
  \]
  for all \(i,j,k\in G\) (indices mod \(n\)).

Symmetry \(c(i,j)=c(j,i)\) is **not** part of the stated hypothesis and is **not used** in the proof below.

In fact symmetry is forced here. Set \(g(i)=c(i,1)\), \(\lambda=\sum_i g(i)\), and let
\[
\kappa(i,j)=\left\lfloor\frac{i+j}{n}\right\rfloor\in\{0,1\}
\quad (0\le i,j\le n-1)
\]
be the integer carry cocycle. Then \(c-\lambda\kappa\) has \(\lambda\)-value \(0\), hence is a coboundary by the argument in Sec. 2, and both \(\kappa\) and coboundaries are symmetric. Thus every normalized cocycle is symmetric for prime \(n\). The exhaustive checks found zero symmetry violations. (For composite \(m\) in a different characteristic, \(\lambda\)-normalization and symmetry need not behave as here; see Sec. 5.)

## 2. Nonsplit \(\Longleftrightarrow \lambda\ne 0\)

Form the extension \(A_c=G\times\mathbb F_n\) with
\[
(i,u)*(j,v)=(i+j,\;u+v+c(i,j)).
\]
The cocycle identity is exactly associativity. A normalized section \(s(i)=(i,f(i))\) with \(f(0)=0\) is a homomorphism iff
\[
c(i,j)=f(i+j)-f(i)-f(j)\qquad\text{for all }i,j,
\]
i.e. iff \(c\) is a splitting coboundary (note the sign convention: this is the negative of the audit's \(c_f\)).

For such a coboundary,
\[
\sum_{i=0}^{n-1} c(i,1)
=\sum_i\bigl(f(i+1)-f(i)-f(1)\bigr)
= -n f(1)=0\quad\text{in }\mathbb F_n,
\]
where \(n=0\) in characteristic \(n\) and the \(f(i+1)-f(i)\) terms telescope cyclically.

Conversely, suppose \(\lambda=\sum_i c(i,1)=0\). Put \(g(i)=c(i,1)\) and define
\[
F(k)=\sum_{t=0}^{k-1} g(t)\quad(0\le k\le n-1),\qquad F(0)=0.
\]
Because \(F(n)=\sum_{t=0}^{n-1}g(t)=\lambda=0\), \(F\) is well-defined and periodic on \(G\). The \(k=1\) cocycle identity gives
\[
c(i,j+1)-c(i,j)=g(i+j)-g(j),\qquad c(i,0)=0,
\]
and induction on \(j\) gives
\[
c(i,j)=\sum_{t=0}^{j-1}\bigl(g(i+t)-g(t)\bigr)
=F(i+j)-F(i)-F(j).
\]
Thus \(c\) is a coboundary and the extension splits. Therefore
\[
\boxed{\text{extension split}\iff c\text{ is a coboundary}\iff \lambda=0}
\]
and nonsplit \(\iff\lambda\ne0\). For \(\lambda\ne0\), the extension is in fact cyclic of order \(n^2\): \([n]_\star(1,0)=(0,\lambda)\ne(0,0)\), so \((1,0)\) has order \(n^2\). All steps use \(n\) prime (so \(\mathbb F_n\) is a field and \(n=0\) in \(\mathbb F_n\)).

## 3. Step-by-step proof audit

### 3.1 Recurrence and row/column orientation

Put \(g(i)=c(i,1)\). Setting \(k=1\) in the cocycle identity gives
\[
c(i,j+1)-c(i,j)=g(i+j)-g(j), \tag{1}
\]
with all indices modulo \(n\). This is correct, including \(j=n-1\) where \(j+1=0\) and \(c(i,0)=0\). Normalization gives \(g(0)=c(0,1)=0\). Induction yields
\[
c(i,j)=\sum_{t=0}^{j-1}\bigl(g(i+t)-g(t)\bigr). \tag{2}
\]

The matrix is \(C=(C_{ij})_{0\le i,j<n}\), \(C_{ij}=c(i,j)\): row index \(i\) is the first point/input, column index \(j\) the second. Transposing would not change rank; the displayed orientation is consistent with the proof.

Let \(v_j\in\mathbb F_n^n\) be the column vector
\[
(v_j)_i=g(i+j),\qquad i\in G,
\]
and let \(\mathbf 1=(1,\dots,1)^T\). Then (1) reads, for every \(j\in G\),
\[
C_{\bullet,j+1}-C_{\bullet,j}
=\bigl(g(i+j)-g(j)\bigr)_i
=v_j-g(j)\mathbf 1
=\pi(v_j), \tag{3}
\]
where \(\pi(v)=v-v_0\mathbf 1\). Here \(C_{\bullet,n}:=C_{\bullet,0}=0\). For \(j=n-1\), (3) is the cyclic wrap-around difference \(C_{\bullet,0}-C_{\bullet,n-1}\); it follows from (1) at \(j=n-1\) and is consistent with (2) since \(c(i,n-1)=g(n-1)-g(i+n-1)\). Thus (3) is correct for all \(j\), with no sign or index error.

### 3.2 The cyclic translates form a basis

Identify a vector \(a=(a_0,\dots,a_{n-1})\) with its polynomial \(A(X)=\sum_i a_iX^i\) in
\[
R=\mathbb F_n[X]/(X^n-1).
\]
Since \(n\) is prime, \((X-1)^n=X^n-1\) in \(\mathbb F_n[X]\): all intermediate binomial coefficients vanish mod \(n\), and \((-1)^n=-1\) (also in \(\mathbb F_2\), where \(-1=1\)). Hence
\[
R=\mathbb F_n[X]/((X-1)^n)
\]
is a local ring with maximal ideal \((X-1)\) and residue field \(\mathbb F_n\). An element \(A\in R\) is a unit iff \(A(1)\ne0\). Indeed, write \(n\) prime and \(A(X)=A(1)+(X-1)Q(X)\); if \(A(1)\ne0\), this is a unit modulo \((X-1)^n\) by the finite geometric series.

Cyclic translation of vectors corresponds to multiplication by a power of \(X\) in \(R\) (depending on orientation, \(X^j\) or \(X^{-j}\); \(X\) is a unit). The translates \(v_j\), \(j\in G\), span \(\mathbb F_n^n\) iff the polynomial \(G(X)=\sum_i g(i)X^i\) is a unit in \(R\), i.e. iff
\[
G(1)=\sum_{i=0}^{n-1}g(i)=\lambda\ne0.
\]
This step is correct. It holds for \(n=2\) as well.

### 3.3 Rank of \(\pi\)

The map \(\pi:\mathbb F_n^n\to\mathbb F_n^n\), \(\pi(v)=v-v_0\mathbf 1\), is linear. Its kernel is
\[
\ker\pi=\{c\mathbf 1:c\in\mathbb F_n\},
\]
of dimension \(1\), and its image is the coordinate hyperplane
\[
\operatorname{im}\pi=\{w:w_0=0\},
\]
of dimension \(n-1\). Hence \(\operatorname{rank}\pi=n-1\).

### 3.4 Lower bound \(\operatorname{rank}C\ge n-1\)

Every column difference \(C_{\bullet,j+1}-C_{\bullet,j}=\pi(v_j)\) lies in the column space of \(C\). Since \(\{v_j\}_{j\in G}\) is a basis, the vectors \(\pi(v_j)\) span \(\pi(\mathbb F_n^n)=\operatorname{im}\pi\), of dimension \(n-1\). Therefore
\[
\operatorname{rank}C\ge n-1. \tag{4}
\]

**Minor proof gap and repair.** If "consecutive column differences" is read as only the \(n-1\) ordinary differences \(C_{\bullet,j+1}-C_{\bullet,j}\) for \(j=0,\dots,n-2\), one still needs to know those \(n-1\) vectors are linearly independent; spanning the full \(\pi(\mathbb F_n^n)\) used the missing vector \(C_{\bullet,0}-C_{\bullet,n-1}=\pi(v_{n-1})\). There are two immediate repairs:

- **Include the cyclic wrap difference.** Then all \(n\) vectors \(\pi(v_j)\), \(j\in G\), are in \(\operatorname{col}(C)\), and they span \(\operatorname{im}\pi\). This gives (4) directly.
- **Or keep only the ordinary \(n-1\) differences.** They are independent: if \(\sum_{j=0}^{n-2}a_j\pi(v_j)=0\), then \(\sum_{j=0}^{n-2}a_jv_j=c\mathbf 1\). In \(R\), this says \(A(X)G(X)\equiv cH(X)\pmod{(X-1)^n}\), where \(\deg A\le n-2\) and \(H(X)=1+X+\cdots+X^{n-1}=(X-1)^{n-1}\). Since \(G\) is a unit, \(A\equiv cHG^{-1}\pmod{(X-1)^n}\). As \(H=(X-1)^{n-1}\), the right side is \(c\lambda^{-1}(X-1)^{n-1}\) modulo \((X-1)^n\), whose unique representative of degree \(<n\) is \(c\lambda^{-1}(X-1)^{n-1}\). That polynomial has all \(n\) coefficients nonzero (binomial coefficients \(\binom{n-1}{k}\equiv(-1)^k\pmod n\)), so it cannot equal a polynomial of degree \(\le n-2\) unless \(c=0\), and then \(A=0\). Hence the ordinary \(n-1\) differences are independent.

The script directly checks that the ordinary \(n\times(n-1)\) difference matrix has rank \(n-1\) for every nonsplit cocycle at \(n=2,3,5,7\). So the gap is real in the written sentence but harmless once the cyclic difference is included or the independence argument is supplied.

### 3.5 Upper bound \(\operatorname{rank}C\le n-1\)

Normalization gives \(c(0,j)=0\) for all \(j\), so row \(0\) of \(C\) is zero; also \(c(i,0)=0\) gives a zero column \(0\). Hence \(\operatorname{rank}C\le n-1\). Combining with (4),
\[
\boxed{\operatorname{rank}_{\mathbb F_n}C=n-1.}
\]

No symmetry, boundary exception, or characteristic-\(2\) exception appears; \(n=2\) is valid.

## 4. Point-separable consequence

Let \(P_i=iG\) (or simply index the group by scalars \(i\in\mathbb Z/n\)) and suppose an exact point-pair separable representation exists over \(\mathbb F_n\):
\[
c(P_i,P_j)=\sum_{\ell=1}^r a_\ell(P_i)b_\ell(P_j)
\qquad\text{for all }i,j.
\]
Define \(A\in\mathbb F_n^{n\times r}\) by \(A_{i\ell}=a_\ell(P_i)\) and \(B\in\mathbb F_n^{r\times n}\) by \(B_{\ell j}=b_\ell(P_j)\). Then
\[
C=AB,\qquad \operatorname{rank}C\le r.
\]
For a nonsplit cocycle, \(\operatorname{rank}C=n-1\), so \(r\ge n-1\). This is valid regardless of symmetry issues (symmetry of \(C\) only adds \(AB=(AB)^T\), it does not weaken the rank bound), and regardless of whether \(r\) is larger than the actual matrix rank. The bound is tight for point-pair separable rank: every rank-\((n-1)\) matrix has a rank factorization with \(r=n-1\). It says nothing about whether the factors are publicly computable or cheaply discoverable.

For split cocycles (\(\lambda=0\)), the bound does **not** apply: \(C\) can have rank \(0\) and, for nonzero coboundaries, ranks up to \(n-2\) (observed distributions below). In the prime case no split cocycle has rank \(n-1\).

## 5. Computational verification

Script `verify_cocycle_rank.py`; full output `verify_cocycle_rank_output.txt`. All arithmetic is exact over \(\mathbb F_p\). For prime \(n\), all normalized cocycles are parameterized by \(g(0)=0\) via (2), and the script independently checks the full cocycle identity on all \(n^3\) triples (vectorized NumPy), normalization, symmetry, split status, rank, and the ordinary-difference rank. For \(n=2,3\) it also brute-forces **all** normalized \(n\times n\) tables (not assuming the \(g\)-parameterization) and confirms exactly \(n^{n-1}\) cocycles coincide with the parameterization.

### 5.1 Prime-order exhaustive results

| \(n\) | normalized cocycles | split (\(\lambda=0\)) | nonsplit (\(\lambda\ne0\)) | split rank distribution | nonsplit rank distribution | rank \(\ne n-1\) exceptions | full \(n^3\)-triple violations |
|---:|---:|---:|---:|---|---|---:|---:|
| 2 | 2 | 1 | 1 | \(\{0:1\}\) | \(\{1:1\}\) | 0 | 0 / 16 |
| 3 | 9 | 3 | 6 | \(\{0:1,\ 1:2\}\) | \(\{2:6\}\) | 0 | 0 / 243 |
| 5 | 625 | 125 | 500 | \(\{0:1,\ 1:4,\ 2:20,\ 3:100\}\) | \(\{4:500\}\) | 0 | 0 / 78,125 |
| 7 | 117,649 | 16,807 | 100,842 | \(\{0:1,\ 1:6,\ 2:42,\ 3:294,\ 4:2058,\ 5:14406\}\) | \(\{6:100842\}\) | 0 | 0 / 40,353,607 |

Additional exact checks (all zero exceptions at all four primes):

- normalization violations: 0; symmetry violations: 0;
- split \(\iff\lambda=0\) exceptions: 0;
- split rank \(>n-2\): 0 (only the zero cocycle has rank 0; all other split cocycles have ranks in \(1,\dots,n-2\));
- ordinary \(n\times(n-1)\) column-difference matrix has rank \(n-1\) for every nonsplit cocycle: 0 exceptions.

The observed split rank counts for nonzero split cocycles are \((n-1)n^{k-1}\) at rank \(k=1,\dots,n-2\), consistent with the group-algebra root-multiplicity picture; the script only verifies these small cases.

### 5.2 Codex "scaled carry + normalized coboundaries" counts

Reproducing \(c=\lambda\kappa+c_f\), \(\lambda\in\mathbb F_n^*\), \(f(0)=0\) (all \(n^{n-1}\) normalized \(f\)):

| \(n\) | parameter pairs | expected \((n-1)n^{n-1}\) | distinct cocycles | multiplicity | rank \(\ne n-1\) exceptions |
|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 2 | 1 | 2 | 0 |
| 3 | 18 | 18 | 6 | 3 | 0 |
| 5 | 2,500 | 2,500 | 500 | 5 | 0 |

These match the Codex table exactly (2, 18 2,500). The reason the table counts are \((n-1)n^{n-1}\) while there are only \((n-1)n^{n-2}\) distinct nonsplit cocycles is that \(f\mapsto c_f\) has an \(n\)-element kernel (the linear functions \(f(i)=ki\)), so each nonsplit cocycle occurs \(n\) times. Thus the Codex count is not a count of distinct cocycles: it checks \(n^{n-1}\) parameter pairs per nonzero \(\lambda\), with \(n\)-fold duplicates. For \(n=7\), the corresponding parameter-pair count would be \(6\cdot7^6=705,894=7\cdot100,842\), all covered by the exhaustive unique-cocycle check above.

### 5.3 Scope outside prime \(n\): composite \(m\), field \(\mathbb F_p\)

"\(\mathbb F_m\)" is not a field for composite \(m\), so the natural test is the cyclic group \(\mathbb Z/m\) with coefficients in \(\mathbb F_p\) (prime \(p\)). All normalized cocycles are parameterized by \(g:\mathbb Z/m\to\mathbb F_p\), \(g(0)=0\), via the same recurrence; split was tested exactly by membership in the exhaustively generated set of all \(p^{m-1}\) normalized coboundaries, with direct full \((m^3)\) cocycle-identity checks.

| group \(\mathbb Z/m\), field | total cocycles | split | nonsplit | split\(\iff\lambda=0\) exceptions | nonsplit rank \(\ne m-1\) exceptions | comment |
|---|---:|---:|---:|---:|---:|---|
| \(m=4,p=2\) | 8 | 4 | 4 | 0 | 0 | prime power, same char: theorem holds in check |
| \(m=8,p=2\) | 128 | 64 | 64 | 0 | 0 | prime power, same char: holds in check |
| \(m=9,p=3\) | 6,561 | 2,187 | 4,374 | 0 | 0 | prime power, same char: holds in check |
| \(m=4,p=3\) | 27 | 27 | 0 | 18 | 0/0 | all split; \(\lambda\) criterion fails; explicit rank loss below |
| \(m=6,p=2\) | 32 | 16 | 16 | 0 | **4/16** | **nonsplit counterexample to rank bound below** |
| \(m=6,p=3\) | 243 | 81 | 162 | 0 | **54/162** | nonsplit counterexample to rank bound |
| \(m=6,p=5\) | 3,125 | 3,125 | 0 | 2,500 | 0/0 | all split; \(\lambda\) criterion fails |

Explicit failure examples (all cocycle identities verified with 0 violations):

- **Composite group, nonsplit, \(\lambda\ne0\), rank below \(m-1\):** \(m=6,p=2\), \(g=(0,0,0,1,1,1)\), \(\lambda=1\), extension nonsplit, but
  \[
  C=\begin{pmatrix}
  0&0&0&0&0&0\\
  0&0&0&1&1&1\\
  0&0&1&0&0&1\\
  0&1&0&1&0&1\\
  0&1&0&0&1&0\\
  0&1&1&1&0&0
  \end{pmatrix},
  \qquad \operatorname{rank}_{\mathbb F_2}C=3<5=m-1.
  \]
  This is a genuine counterexample to extending the rank theorem to arbitrary composite group order, even with the same "nonsplit \(\iff\lambda\ne0\)" criterion. (Here \(2\mid6\) but \(6\) is not a power of \(2\); the group algebra \(\mathbb F_2[X]/(X^6-1)\) has other roots/factors besides \(X-1\).)
- **Different characteristic, \(p\nmid m\):** \(m=4,p=3\), \(g=(0,0,1,1)\), \(\lambda=2\ne0\), yet the extension is split and
  \[
  C=\begin{pmatrix}
  0&0&0&0\\
  0&0&1&1\\
  0&1&2&1\\
  0&1&1&0
  \end{pmatrix},
  \qquad \operatorname{rank}_{\mathbb F_3}C=2<3=m-1.
  \]
  Thus both the \(\lambda\)-splitting criterion and the rank bound fail outside prime order/characteristic. For \(m=4,p=2\), \(m=8,p=2\), \(m=9,p=3\), where \(m\) is a prime power equal to the characteristic's power, the proof's group-algebra argument still applies (\(X^m-1=(X-1)^m\) with \(m=0\) in \(\mathbb F_p\)); these checks support that, though the proposition only claims prime \(n\).

## 6. Scope limitations and non-claims

- **Point-pair coordinates only.** The matrix is indexed by scalar/point pairs \((P_i,P_j)\), i.e. \(C_{ij}=c(iG,jG)\). The theorem does **not** bound chord-coordinate representations
  \[
  L(m,h)=\sum_{\ell=1}^r A_\ell(m)B_\ell(h).
  \]
  Passing from \((P,R)\) to chord coordinates mixes the two inputs and can change rank dramatically. In particular it does not contradict the E11/E17 rank-1 chord-coordinate survivors: their reconstructed cocycle is \(c_{\mathrm{carry}}\), whose point-pair matrix has rank \(n-1\), while its chord-coordinate matrix has rank 1 because many point pairs share a chord line coordinate \((m,h)\).
- **Does not settle E23 rank 2 or 3.** Those are different (chord-coordinate/constrained) rank questions.
- **Does not lower-bound general arithmetic-circuit complexity.** High point-pair matrix rank rules out only small-\(r\) exact separable sums in point-pair coordinates. It does not imply that entries of high-rank matrices are expensive to evaluate, publicly constructible, or discoverable; a rank-\((n-1)\) matrix can be described by a short arithmetic formula (e.g. the carry cocycle is explicitly computable pointwise). No claim is made about \(T_{\mathrm{total}}\) or ECDLP algorithms.
- **Not a novelty or publication claim.** This is an independent verification of a mathematical observation; no literature/novelty assertion is made. It is a standard-looking cyclic-cocycle/group-algebra fact.
- **Finite computation is only corroboration.** Exhaustive checks cover \(n\le7\) (and small composite \(m\le9\)); the proof in Sec. 3 supplies the general prime-\(n\) result.
- `CODEX_NEXT_IDEAS_7.md` Sec. 3.1's statement and conclusions are otherwise accurately represented; its proof's only written gap is the ordinary-vs-cyclic difference point in Sec. 3.4, and its computational count is a parameter-pair count with \(n\)-fold duplication rather than a distinct-cocycle count (still zero exceptions).

## 7. Reproduction and files

Exact command (from `workspace`; plain ASCII stdout):

```text
cmd /c "python verify_cocycle_rank.py > verify_cocycle_rank_output.txt"
```

- Script runtime (inside process, latest run): **13.936 s**; wall time including process start: **14.489 s**, well under 2 minutes.
- Deterministic: no `random` module; fixed LCG only in the consequence sanity check; Python 3.13.14, NumPy 2.5.5, Windows 11 (see output header).
- `verify_cocycle_rank_output.txt` ends with `OVERALL: PASS`.
- Files created (no existing files modified):
  - `COCYCLE_RANK_VERIFY.md` (this report)
  - `verify_cocycle_rank.py`
  - `verify_cocycle_rank_output.txt`
