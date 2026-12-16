# Verification of the sample-complexity lemma (CODEX_NEXT_IDEAS_7.md Sec. 3.2)

## Verdict

**The lemma is correct as stated**, once the sampling is read as uniform
without-replacement sampling from a fixed finite matrix with `0 <= s <= N-1`.
It is an elementary standard rank/matroid averaging fact, not a novel
proposition. The proof is valid over every field, allows zero and repeated
rows, and is a statement about a deterministic dataset averaged over `S` and
`i`; it does not require iid rows.

The implication about `O(D^3)` dense kernel computation and
`D = n^(1/9+o(1)) => D^3 = n^(1/3+o(1))` is arithmetically and
algorithmically correct **under the stated conditional budgets**. The
random-kernel evaluation statement is correct for a nonzero evaluation
functional on the training kernel. However, the phrase "full-orbit relation
that remains nondegenerate on a constant fraction of points" needs a precise
definition: a vector in the kernel of all orbit rows evaluates to zero on
those rows, so "nondegenerate" cannot refer to nonzero evaluation on the same
orbit rows. Also, any dictionary/feature selection that depends on the
training sample invalidates the naive probability bound (explicit
counterexample below and in the script).

Computational verification found **0 violations** in
521,792 exact `(matrix,s)` inequality comparisons and 5,647,087 exact
`(S,i)` membership tests, including exhaustive all-matrix enumeration over
`F_2` and `F_3`.

---

## 1. Proof audit

Let `a_1,...,a_N in F^D` be fixed rows, `S` uniform among `s`-subsets of
`[N]`, and `i` uniform in `[N] \ S` (so `s <= N-1` is required).

### Distribution equivalence

Choosing an unordered `(s+1)`-subset `U` uniformly and then designating one
of its rows uniformly is the same distribution on `(S,i)` as choosing `S`
and then `i` outside `S`. Indeed

\[
\binom{N}{s+1}(s+1)=\binom{N}{s}(N-s),
\]

and the bijection is `(U,i) <-> (S=U\{i}, i)` with all pairs equally likely.
This uses sampling **without replacement**. The lemma is not a statement
about sampling rows with replacement.

### Rank-decreasing deletions

For a fixed `U`, write

\[
c(U)=\#\{u\in U:\operatorname{rank}(U\setminus\{u\})<\operatorname{rank}(U)\}.
\]

A row has `rank(U\{u}) < rank(U)` exactly when `a_u` is not in the span of
the other rows of `U` (a coloop of the linear matroid). Every such row belongs
to every basis of `span(U)`: if some basis omitted it, the remaining rows
would still span it. Since all such rows lie in any fixed basis of size
`rank(U)`,

\[
c(U)\le \operatorname{rank}(U)\le D.
\]

Conditioned on `U`, the designated row is uniform in `U`, so

\[
\Pr[a_i\notin\operatorname{span}\{a_j:j\in S\}\mid U]
=\frac{c(U)}{s+1}\le \frac{D}{s+1}.
\]

Averaging over `U` proves the proposition. Equivalently, in the
`(S,i)` enumeration, the exact probability is
`(sum_U c(U)) / (C(N,s+1)(s+1))`.

### Edge cases and assumptions checked

- **Zero rows.** A zero row is a loop: deleting it never decreases rank, so
  it never contributes to `c(U)`. All-zero matrices give exact probability
  `0`, strictly below the bound whenever `s+1 > 0`.
- **Repeated/tied rows.** Parallel nonzero rows are not coloops as long as
  another parallel copy remains in `U`; duplicates cause no failure of the
  argument. Repeated zero rows are loops.
- **Field size.** The proof uses only the matroid rank/coloop properties of
  vector spaces, valid over any field (finite or infinite), not the size of
  the field. `F_n` requires `n` to be a prime (or prime-power field); the
  statement is not asserted for a composite integer ring `Z/nZ`.
- **Deterministic versus iid.** Rows are arbitrary deterministic vectors.
  The probability is solely over uniform `S` and `i`. If rows were iid, the
  same bound would hold conditionally on every realization, hence also
  unconditionally; deterministic validity is stronger.
- **Fixed dataset averaged over `S`.** Valid for every fixed matrix. It is
  **not** valid for every fixed training set `S`: one can choose `S` whose
  span misses many remaining rows. Nor is the bound generally true
  separately for a fixed index `i` without averaging `i`; it is an average
  over `i` (for example, one nonzero row among zeros has failure probability
  `1` for that row, but the overall average is `1/N <= D/(s+1)` when
  `N >= s+1` and `D=1`).
- **Trivial/boundary regimes.** If `s+1 <= D`, the bound `D/(s+1) >= 1` is
  trivially true (probability is at most 1); the useful regime is
  `s+1 > D`. `s=0` is fine (empty span is `{0}`). `D=0` is trivial
  (`F^0={0}`, probability `0`). If `s >= N`, no remaining index exists.
- **No adaptivity of rows.** The matrix must be fixed independently of the
  sampled `S,i`; see the adaptive-dictionary counterexample below.

### Exact probability and equality cases

The inequality can be strict, and often is very loose (all-zero matrix:
exact probability `0`; `D=1, s>=1`, all rows nonzero: exact probability `0`
versus `1/(s+1)`). In the notation above,

\[
\Pr[\text{failure}]=\frac{1}{\binom{N}{s+1}(s+1)}\sum_{|U|=s+1} c(U),
\qquad c(U)\le \operatorname{rank}(U)\le D.
\]

Equality holds iff `c(U)=D` for **every** `(s+1)`-subset `U`. This forces
`rank(U)=D` and `c(U)=rank(U)`, meaning every element of `U` is either a
coloop or a loop (zero row). Hence `U` must contain exactly `D` nonzero rows,
forming a basis, plus `s+1-D` zero rows. This yields the complete
classification (for `D>=1`):

1. **`k=s+1=D <= N`:** every row is nonzero and every `D`-subset of rows is
   linearly independent. For `k=D=N` this is simply an invertible square
   matrix. For `k=D<N` this is a full-spark / MDS-type condition (for
   `D=1` it just means all rows are nonzero). It is impossible when `D` is
   too large for the field (e.g. `D=2, N=4` over `F_2`).
2. **`s=N-1` and `k=N>D`:** the whole matrix has exactly `D` nonzero rows,
   linearly independent, and `N-D` zero rows. (If `N=D` this overlaps case
   1 and is an invertible square matrix.)
3. `s+1 < D` (bound `>1`) or `D < s+1 < N`: equality is impossible.
   (`D=0` is trivially equality `0=0`.)

The exhaustive enumeration confirms this classification exactly: every one
of the 33,616 equality `(matrix,s)` checks in the exhaustive sweep falls in
one of the cases above:

- `k=D<N`: 814 checks (e.g. `F_2, N=4, D=3, s=2`: 168 matrices,
  the 4-cap/full-spark matrices; `F_3, N=4, D=2, s=1`: 384 matrices).
- `k=D=N`: 31,617 checks (e.g. `F_2, N=D=4, s=3`: 20,160 matrices, the
  `|GL(4,2)|` invertible square matrices; `F_3, N=D=3, s=2`: 11,232
  matrices, `|GL(3,3)|`).
- `s=N-1, k=N>D`: 1,185 checks (e.g. `F_2, N=4, D=1, s=3`: 4 matrices with
  one nonzero row and three zero rows; `F_2, N=4, D=2, s=3`: 36 matrices
  with two independent nonzero rows and two zero rows).

A common tempting simplification "equality only when `s+1=D`" is **false**:
the `s=N-1`, `k=N>D` equality family above is a counterexample. For
instance, in `F_2, D=1, N=4, s=3`, a matrix with one `1` row and three zero
rows has exact failure probability `1/4=D/(s+1)`. This was caught by the
exhaustive check.

---

## 2. Adaptive dictionary / feature selection

The lemma's averaging is over `S,i` for a **fixed** row matrix. If the
dictionary or feature map is selected using the same training sample `S`,
then `S` is no longer uniform conditional on the selected dictionary, and
the bound can fail badly.

Explicit counterexample (also checked in the script): `N=4, s=1, D=1` over
`F_2`. For each singleton `S`, choose the one-dimensional feature dictionary

\[
a_j=0\quad(j\in S),\qquad a_j=1\quad(j\notin S).
\]

Then for every one of the `4*3=12` pairs `(S,i)`, `a_i=1` is not in
`span{a_j:j in S}={0}`. The exact failure probability is `1`, whereas the
non-adaptive bound is `D/(s+1)=1/2`. Each dictionary separately satisfies
the lemma if `S` is redrawn independently, but choosing the dictionary from
the observed `S` invalidates the averaging.

Consequences:

- A finite public family of `M` fixed dictionaries can be handled by a union
  bound `M*D/(s+1)` (extra `log M` factor), or by sample splitting/fresh
  validation; an unrestricted data-dependent adaptive search has no such
  guarantee.
- Choosing a **coefficient vector** after seeing `S` from the fixed
  dictionary's training kernel is different: the event
  `a_i in span(S)` implies **all** `c in K_S` satisfy `c . a_i = 0`
  simultaneously, so the universal kernel statement remains valid without
  extra assumptions. The failure is specifically adaptation of the rows /
  feature space.

---

## 3. Implication wording audit (P2 implicit list recovery)

The Sec. 3.2 "What this adds to P2" paragraph contains four distinct claims.

### 3.1 Dense kernel complexity and exponents

If `s = O(D)` (constant-factor oversampling), forming/evaluating a dense
`s x D` matrix and computing its kernel by Gaussian elimination costs
`O(s D^2) = O(D^3)` field operations (memory `O(sD)=O(D^2)`). If
`D = n^(1/9+o(1))`, then

\[
D^3 = n^{3(1/9+o(1))}=n^{1/3+o(1)}.
\]

This is correct as a field-operation count. Bit complexity of `F_n`
arithmetic contributes at most an `n^{o(1)}` factor (polylog `n` operations per
field operation) and is covered by the stated proviso that coefficient
arithmetic, feature generation, and extraction meet their budgets. The text
must be read as conditional on that proviso: the lemma alone supplies
neither the `n^(1/9+o(1))`-dimensional public feature space nor affordable
feature generation/extraction.

### 3.2 Training-kernel constraint

For `K_S = {c in F_n^D : c . a_j = 0 for all j in S}`, if
`a_i in span{a_j:j in S}`, then `c . a_i=0` for every `c in K_S`.
Therefore

\[
\Pr[\forall c\in K_S,\ c\cdot a_i=0]\ \ge\
\Pr[a_i\in\operatorname{span}(S)]\ \ge\ 1-\frac{D}{s+1}.
\]

This establishes simultaneously for all vectors in the training kernel the
extra homogeneous labelled constraint; it is not merely an average over
coefficient vectors. The derivation assumes the constraint is homogeneous
`c . a_i = 0`. If the fitting equation is affine/inhomogeneous, one must
augment rows with the label/constant coordinate, which changes the bound to
`(D+1)/(s+1)` unless the augmented space is accounted for separately.

For the guarantee to be nontrivial one needs `s = C D` with a constant
`C > 1`, so `D/(s+1) <= 1/C < 1`. With `C < 1` or `C=1` the bound is `>=1`
or about `1`, hence vacuous. Constant-factor oversampling by itself does not
create a nonzero kernel: for generic full-row-rank rows with `s >= D`,
`K_S={0}`. If a nonzero full-orbit kernel relation exists, then it lies in
`K_S` for every `S`, so a nonzero training kernel is then automatic from
that existence hypothesis, not from the lemma; the Limitations list is
still right that the lemma alone does not guarantee it.

### 3.3 Random kernel vector at an evaluation point

Let `K` be the training kernel over `F_q` (`q=n` prime here), and let
`ev_x(c)=c . a(x)` be evaluation at a point/feature vector `x`. If `ev_x` is
**not identically zero on `K`**, then `K -> F_q`, `c |-> ev_x(c)` is a
surjective linear map, its kernel has index `q`, and for uniform `c in K`

\[
\Pr[ev_x(c)=0]=\frac{|\ker(ev_x)|}{|K|}=\frac{1}{q}
\quad\text{(for }q=n\text{, }1/n\text{).}
\]

Equivalently, probability of a nonzero evaluation is at least `1-1/n`. This
matches the text's statement **provided** "some vector in the training
kernel gives a nonzero polynomial at a point" means `ev_x` is not the zero
functional on `K`. If `ev_x` is identically zero (including when `K={0}`),
a uniform kernel vector is zero there with probability `1`, not `<=1/n`.
Also the claim is for the value/evaluation at that point, not for the
coefficient vector being nonzero or the polynomial being globally nonzero;
uniform sampling includes the zero vector (sampling uniformly from nonzero
vectors would give a different probability), and `F_n` must be a field. The
script checks the exact `1/q` fraction for `q=2,3,5`, `k=1,2,3`.

If a fixed full-orbit relation `c*` is in every `K_S` and is nonzero on a
fraction `delta` of evaluation points, then at each such point `ev_x` is
nonzero on `K_S` (witnessed by `c*`), so a random kernel vector gives a
nonzero value there with probability at least `1-1/n`; averaged over a
uniform point in that fraction the success probability is at least
`delta(1-1/n)`. Union bounding over `L` evaluation points costs `L/n`.

### 3.4 Ambiguity of "nondegenerate on a constant fraction of points"

There is an important wording issue. A "full-orbit relation" vector `c*`
that annihilates every orbit row has `c* . a_i = 0` on every orbit point;
it cannot be nondegenerate on the same rows in the sense of nonzero
evaluation. Moreover, if `c* . a_i != 0` for some index `i`, then
necessarily `a_i notin span{a_j:j in S}` for every `S` (any span vector
would be annihilated by `c*`). Thus interpreting "nondegenerate on a
constant fraction `delta` of the sampled orbit points" as nonzero evaluation
on a `delta` fraction of the same rows is incompatible with a full-orbit
kernel relation, and would also contradict the lemma whenever
`delta > D/(s+1)`.

For the implication to be formally sound, "nondegenerate on a constant
fraction of points" must instead mean nonzero evaluation of the relation on
a separate family of test/extraction points (or an inhomogeneous residual /
target), not on the sampled rows used to define the training kernel. Once
stated over such evaluation points, the random-kernel calculation in 3.3 is
correct. This is a definitional gap to fix, not a counterexample to the
lemma itself.

### 3.5 What is and is not guaranteed

The lemma, and the conditional implication built on the full-orbit relation
hypothesis, still do **not** establish:

- existence of a small public feature space or a relation within it in the
  first place (this is the hypothesis, and the central missing mathematical
  input);
- that a uniformly random kernel vector is the specific useful relation
  `c*` (if `dim K_S = k`, a uniform vector in `K_S` hits a particular
  nonzero vector with probability `n^{-k}`, or `1/(n^k-1)` if conditioned
  on being nonzero), nor that it is sparse/extractable or yields a short
  candidate list;
- nondegeneracy beyond the chosen evaluation functional, affordability of
  the dictionary, feature generation/coefficient arithmetic/extraction;
- generalization after unrestricted adaptive dictionary/feature search, or
  independent predictive evidence from PART C2.

These limitations are already mostly listed in Sec. 3.2; the distinction
between "kernel contains a relation" and "random kernel vector is a useful
relation" is worth keeping explicit.

---

## 4. Standardness / novelty

The proposition is the standard rank/coloop averaging argument: for a fixed
matrix, the expected number of coloops in a random `(s+1)`-subset is at most
`D`, and dividing by `s+1` gives the bound. It is an elementary instance of
matroid rank/coloop facts (and tightness is the standard uniform-matroid /
MDS condition), not a new theorem. `CODEX_NEXT_IDEAS_7.md` Sec. 3.2 makes no
publication-novelty claim for it, and `RESEARCH_LOG.md` Sec. 219 records it as
an additional mathematical observation consequential to existing
formulations rather than a research direction. No unique novelty claim is
needed; recording it as a standard lemma is appropriate. The computational
checks are verification/illustration, not evidence of novelty.

---

## 5. Computational verification

### Command and runtime

- Command: `python verify_sample_complexity.py`
  (run in `workspace`)
- Script: `verify_sample_complexity.py` (fully deterministic; fixed seeds)
- Full output: `verify_sample_complexity_output.txt`
- Environment: Python 3.13.14, Windows-11-10.0.26300-SP0
- Runtime: **8.218 s** (well under 2 minutes)
- Reported **TOTAL VIOLATIONS: 0** (adaptive counterexample section is
  separate and deliberately violates the non-adaptive bound).

### Exact aggregate check counts

| Category | Distinct matrices | `(matrix,s)` inequality comparisons | Exact `(S,i)` membership tests | Violations | Equality checks |
|---|---:|---:|---:|---:|---:|
| Exhaustive all matrices (`F_2`, `F_3`) | 136,960 | 520,196 | 5,310,630 | 0 | 33,616 |
| Seeded random/structured (`F_2`,`F_3`,`F_5`) | 254 | 1,560 | 335,920 | 0 | 0 |
| Explicit edge-case matrices | 9 | 36 | 537 | 0 | 3 |
| **Total non-adaptive** | **137,223** | **521,792** | **5,647,087** | **0** | **33,619** |

Additional exact checks:

- **Coloop/designation identity** (`sum_S bad(S) == sum_U #coloops(U)`,
  over deterministic random matrices including `F_2` and `F_3`):
  142 `(matrix,s)` checks, **0 mismatches**.
- **Kernel evaluation fraction** (`Pr[ev=0] == 1/q` for a nonzero linear
  functional on `F_q^k`): 9 checks for `q in {2,3,5}`, `k in {1,2,3}`,
  **0 mismatches**.

### Exhaustive sweep details

Every matrix over the stated finite field was enumerated, and for every
matrix every training subset `S` (sizes `s <= min(3,N-1)`) and every test
index `i not in S` was checked exactly with integer arithmetic:

- `F_2`: all `N x D` matrices for `N in {1,2,3,4}`, `D in {1,2,3,4}`, plus
  `N=5, D in {1,2,3}`.
- `F_3`: all `N x D` matrices for `N in {1,2,3}`, `D in {1,2,3}`, plus
  `N=4, D in {1,2}`, plus `N=5, D=1`.

This includes `s=0`, `s=N-1` (when `N<=4`), zero rows, duplicate rows,
rank-deficient matrices, and equality cases. The exhaustive equality
breakdown was 814 checks for `k=D<N`, 31,617 for `k=D=N`, and 1,185 for
`s=N-1, k=N>D`, all within the characterization in Sec. 1 (script reports
`All equality rows fall in the characterized cases: True`).

### Seeded random / structured larger tests

Exact enumeration over all `S,i` (not Monte Carlo) was performed on
deterministic seeded matrices:

- `F_2`: `D=5,N=8` all `s=0..7` (40 matrices); `D=6,N=10` all `s=0..9`
  (12); `D=8,N=4` all `s=0..3`, `D>N` (30); structured `D=5,N=10`,
  `s=1..5`, zero/duplicate-heavy (20, seed 1008).
- `F_3`: `D=5,N=8` all `s=0..7` (40); `D=6,N=10`, `s=2..6` (12);
  `D=7,N=5` all `s=0..4`, `D>N` (30); `D=5,N=9`, `s=1..4`, low-rank
  (20, seed 1009); `D=6,N=8`, `s=1..4`, tie-pool (20, seed 1010).
- `F_5`: `D=4,N=7` all `s=0..6` (30, seed 1005).

All 1,560 comparisons and 335,920 `(S,i)` tests passed with zero violations
and no equality cases (random matrices are generically strict).

### Explicit edge-case highlights (from output Sec. 3)

- All-zero `F_3, D=3, N=6`: exact `p=0` for all `s=0..4` vs bounds
  `3, 1.5, 1, 0.75, 0.6` (strict).
- One nonzero plus four zeros (`F_2, D=2, N=5`): exact `p=1/5=0.2` for all
  `s=0..3` vs bounds `2, 1, 0.667, 0.5` (strict).
- Duplicate and zero rows (`F_2, D=2, N=4`): exact probabilities
  `3/4, 7/12, 5/12, 1/4` vs bounds `2, 1, 2/3, 1/2` (strict).
- `D>N` independent rows (`F_2, D=5, N=3`): exact `p=1` for `s=0,1,2`
  vs bounds `5, 2.5, 1.667` (strict; bound is vacuous).
- Square identity `F_3, D=4, N=4`: exact `p=1` for all `s`, equality at
  `s=3` (`bound=1`), strict for `s<3`.
- Full-spark 4-cap `F_2, D=3, N=4`: exact `p=1`, equality at `s=2`
  (`bound=1`), strict for `s<2`.
- `D=1`, all nonzero `F_3, N=5`: equality at `s=0` (`p=1`, bound `1`);
  exact `p=0` vs bounds `1/2, 1/3, 1/4, 1/5` for `s=1..4` (strict).
- `s=N-1` (`F_2, D=4, N=5`, identity first four rows repeated first row):
  exact `p=3/5=0.6` vs `D/N=4/5` (strict).

The adaptive counterexample (Sec. 6 of output) gives `12/12 = 1.0` failure
vs non-adaptive `D/(s+1)=1/2`, confirming that adaptive dictionary selection
invalidates the naive bound.

---

## 6. Bottom line

- **Proof verdict:** valid and standard; no hidden assumption except fixed
  rows/dictionary independent of the sample and `s <= N-1`; works over any
  field, with zero/duplicate rows, for deterministic fixed data averaged
  over uniform `S` and outside `i`. Exact probability can be strictly lower
  and can equal the bound in the classified equality cases (including the
  `s=N-1`, `D` nonzero independent rows plus zeros case).
- **Implication verdict:** `O(D^3)=n^{1/3+o(1)}` scaling and the training
  kernel universal constraint are correct; random-kernel `<=1/n` is correct
  for a nonzero evaluation functional; "nondegenerate on a constant fraction"
  needs a precise definition over evaluation points not shared orbit rows;
  existence/dictionary/extraction/adaptive generalization remain unguaranteed.
- **Novelty:** standard elementary rank/coloop lemma; no unique novelty
  claim needed or claimed.
- **Computation:** exhaustive + exact seeded verification under 9 seconds,
  0 violations; exact counts recorded above and in
  `verify_sample_complexity_output.txt`.
