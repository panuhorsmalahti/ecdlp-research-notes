# Disjointness / exact-cover representations of redundant scalar decompositions

**Status:** exact diagnostic toy study of Priority 3 and Sec. 3 of
`CODEX_NEXT_IDEAS_6.md`. Deliverables are only this option note,
`disjointness_representation_toy.py`, and
`disjointness_representation_output.txt`. No existing file was modified.
**No \(O(n^{1/3})\), ECDLP, or production-algorithm claim is made.**

## 0. Executive result

The study gives a clean exact normal form, reproducible tiny tests, and a
negative/stopping verdict for the public-encoding version of the proposal.

1. **Normal form.** For a Boolean tensor \(R\subseteq[L]^r\), every exact
   disjoint-cover encoding by masks \(S_j(i)\subseteq[d]\) is an intersection
   of \(d\) unary "exactly one of \(r\) predicates" constraints
   \(C(A_{t,1},\ldots,A_{t,r})\). Synthesis reduces exactly to:
   - enumerate the \(2^{rL}\) unary constraints;
   - keep the *safe* constraints \(C\supseteq R\);
   - cover the invalid tuples by their exclusion sets.
   One-sided bounded false positives is the corresponding exact maximum
   coverage problem. Exhaustive all-\(d\) infeasibility is certified when some
   invalid tuple is accepted by every safe constraint.
2. **Pairwise compatibility test.** Relations accepted solely by pairwise
   disjointness are exactly the 2-decomposable relations \(R=J(R)\), where
   \(J(R)\) is the join of all pairwise projections. The toy checks this
   necessary-and-sufficient condition: several curve fixtures fail it with
   explicit extra tuples; one passes it and still requires exact synthesis.
3. **Exact curve toys (ordinary prime-order curves, \(r=4\), \(L=3,4\)).**
   For redundant four-list instances the exact minimum universe is either
   \(d_{\min}=3\), exceeding the toy allowance \(b/3=1.33\)--\(1.67\), or
   **no exact representation exists for any \(d\)**:
   - \(M_1\) (\(n=19,L=3,k=1\)): \(R=4\), \(d_{\min}=3\), join fails (3 extras);
   - \(M_2\) (\(n=19,L=3,k=5\)): \(R=3\), \(d_{\min}=3\), join passes;
   - \(M_3\) (\(n=13,L=3,k=5\)): \(R=5\), \(d_{\min}=\text{NONE}\),
     unavoidable \(F_\infty=10\) false positives;
   - \(M_4\) (\(n=19,L=4,k=5\)): \(R=15\), \(d_{\min}=\text{NONE}\), only the
     four universal safe constraints exist, \(F_\infty=241\).
4. **Controls.** Planted exact-cover instances with the same \(L\) and witness
   counts (\(|R|=3,4,5,15\)) all have \(d_{\min}=2\); the exact solver recovers
   masks with no false witnesses and the fast subset-convolution count matches
   the recovered witnesses. Random relation controls of the same sizes behave
   similarly to the curve relations (sparse ones sometimes feasible at \(d=2,3\);
   dense ones infeasible). Z3 SAT and exhaustive ordered mask search on tiny
   \((L,d)\) agree with the exact synthesis.
5. **One-sided and union trade-offs.** Allowing false positives lowers \(d\)
   in the feasible sparse fixtures (e.g. \(M_1\): \(d=0,1,2,3\) gives minimum
   false positives \(77,16,3,0\)); for \(M_3,M_4\) exactness is impossible for
   every \(d\), with unavoidable false-positive floors 10 and 241. Bounded
   unions reduce the universe to \(d=2\) at cost \(a=2,2,3,1\) for
   \(M_1,M_2,M_3,M_5\), while \(d=1\) is infeasible for all tested fixtures.
6. **Discovery/encoding obstruction (decisive).** Existence synthesis here
   uses the full truth tensor \(L^r\) and all \(2^{rL}\) unary constraints.
   The masks also implicitly encode the witness set. This is diagnostic
   existence, not a public affordable encoding: at \(L\asymp n^{1/3}\),
   \(L^r\) and \(2^{rL}\) are far beyond \(B=n^{1/3+o(1)}\). When masks are
   given as public data (planted controls), witness recovery and subset
   convolution are cheap; no public construction of such masks for a curve
   target is supplied. The stopping rule is triggered on encoding/discovery
   cost and on exact infeasibility at the redundant witness count.

The reproducible output (`disjointness_representation_output.txt`) ran in
`12.509s` (rerun `12.278s`; all non-timing output lines identical). Runtime
is under the 2-minute cap.

---

## 1. Formal model

Let \(E/\mathbb F_p\) be an ordinary prime-order curve with
\(\#E(\mathbb F_p)=n\) prime, public generator \(G\) of order \(n\), and
target \(Q=[k]G\). Put
\[
b=\lceil \log_2 n\rceil,\qquad B=n^{1/3}.
\]
For \(r\) public lists of size \(L\), with public scalar coefficients
\(a_j(i)\in\mathbb Z_n\) and points
\[
P_j(i)=[a_j(i)]G\qquad (1\le j\le r,\ 1\le i\le L),
\]
the validity tensor is the subset \(R\subseteq[L]^r\),
\[
\mathbf i=(i_1,\ldots,i_r)\in R
\iff Q=\sum_{j=1}^r P_j(i_j)
\iff \sum_{j=1}^r a_j(i_j)\equiv k\pmod n.
\]
The lists are public when the coefficients \(a_j(i)\) are explicit public
data and generating \(P_j(i)\) fits \(C_{\mathrm{list}}\). The toy writes
every list coefficient explicitly and verifies the scalar-sum tensor against
direct elliptic-curve addition on every tuple.

### 1.1 Set encodings and exact cover

Fix a universe \([d]=\{1,\ldots,d\}\). An encoding assigns to every list
element a set
\[
S_j(i)\subseteq[d]\qquad(j\in[r],\ i\in[L]).
\]
For a tuple \(\mathbf i=(i_1,\ldots,i_r)\), let \(S_j(i_j)\) be abbreviated
\(S_j\). Define the following acceptance modes.

1. **Exact disjoint cover.** Accept \(\mathbf i\) iff
   \[
   S_1(i_1)\sqcup\cdots\sqcup S_r(i_r)=[d],
   \]
   i.e. the sets are pairwise disjoint and their union is all of \([d]\).
2. **Prescribed union.** Fix \(U\subseteq[d]\). Require
   \(S_j(i)\subseteq U\) for all \(j,i\) and accept iff
   \(\bigsqcup_j S_j(i_j)=U\). Coordinates outside \(U\) are forced absent,
   so a solution with active universe \(U\) is exactly an exact-cover
   solution on a universe of size \(|U|\). Hence the minimum prescribed-union
   size equals the minimum exact-cover \(d\); we report exact cover and note
   this equivalence rather than treat it as a separate degree of freedom.
3. **Bounded union of \(a\) representations.** Choose \(a\) encodings
   \(S^{(\ell)}\) (each over \([d]\), possibly padded by universal
   coordinates) with accepted sets \(R^{(\ell)}\), and set
   \[
   R=\bigcup_{\ell=1}^{a}R^{(\ell)}.
   \]
   For exact union one requires \(R^{(\ell)}\subseteq R\) for every \(\ell\).
4. **One-sided false positives.** Accept set
   \(R^{+}=\{\mathbf i:\bigsqcup_j S_j(i_j)=[d]\}\) with
   \[
   R\subseteq R^{+},\qquad F:=|R^{+}\setminus R|.
   \]
   Only \(F\) false witnesses can be returned, and each can be rejected by
   the actual group equation \(Q=\sum_j P_j(i_j)\).

### 1.2 Normal form: intersection of unary "exact-one" constraints

For \(t\in[d]\) and \(j\in[r]\), put
\[
A_{t,j}:=\{i\in[L]:t\in S_j(i)\}.
\]
Then a tuple \(\mathbf i\) is accepted by exact disjoint cover of \([d]\)
iff for every \(t\in[d]\),
\[
\sum_{j=1}^r \mathbf 1[i_j\in A_{t,j}]=1.
\]
Thus a representation of universe size \(d\) is precisely a list of \(d\)
constraints of the form
\[
C(A_1,\ldots,A_r)
:=\Bigl\{\mathbf i\in[L]^r:
\sum_{j=1}^r \mathbf 1[i_j\in A_j]=1\Bigr\},
\]
with \(A_j\subseteq[L]\), and
\[
R=\bigcap_{t=1}^d C(A_{t,1},\ldots,A_{t,r}).
\]
Conversely, any such family of constraints \(t=1,\ldots,d\) produces masks
\(S_j(i)=\{t:i\in A_{t,j}\}\). There are exactly
\[
(2^L)^r=2^{rL}
\]
possible unary constraints.

Call a constraint \(C\) **safe** for \(R\) if \(R\subseteq C\), and define its
exclusion set
\[
E(C):=([L]^r\setminus R)\setminus C.
\]
Two elementary facts completely characterize exact synthesis:

* **All-\(d\) representability.** \(R\) has an exact disjoint-cover
  representation for some \(d\) iff every invalid tuple is excluded by at
  least one safe constraint, i.e.
  \[
  \bigcup_{C\supseteq R} E(C)=[L]^r\setminus R.
  \]
  Indeed, if \(R=\bigcap_t C_t\), every \(C_t\) contains \(R\), and every
  excluded tuple fails some \(C_t\); conversely take one safe constraint per
  excluded invalid tuple.
* **Minimum universe.** If the condition holds, then \(d_{\min}\) is the
  minimum set-cover number of \([L]^r\setminus R\) by the exclusion sets
  \(E(C)\) of safe constraints. Duplicate constraints and strict subsets of
  another exclusion set are dominated. Each valid tuple is accepted by every
  chosen safe constraint, and every invalid tuple is excluded by at least one.
* **One-sided false positives.** For a one-sided representation
  \(R^{+}\supseteq R\), every chosen constraint must still contain all of
  \(R\) (otherwise some valid tuple fails at that coordinate). Hence every
  coordinate is a safe constraint, and
  \[
  R^{+}\setminus R
  =([L]^r\setminus R)\setminus\bigcup_{t=1}^d E(C_t).
  \]
  For a given \(d\), minimizing \(F\) is exact maximum coverage of invalid
  tuples by \(d\) exclusion sets. If
  \(F_\infty:=|([L]^r\setminus R)\setminus\bigcup_{C\supseteq R}E(C)|\),
  then \(F\ge F_\infty\) for every \(d\), and \(F_\infty>0\) certifies
  exact infeasibility for all \(d\). Conversely, with all safe constraints
  included, one-sided error \(F_\infty\) is attainable using at most
  \(2^{rL}\) coordinates.
* **Bounded union.** For exact \(R=\bigcup_{\ell\le a}R^{(\ell)}\) each
  \(R^{(\ell)}\) is an intersection of at most \(d\) unary constraints and
  must satisfy \(R^{(\ell)}\subseteq R\); the minimum \(a\) for fixed \(d\)
  is again a set-cover problem over nonempty subsets of \(R\) representable
  by at most \(d\) constraints. It adds a factor \(a\) to downstream cost
  when each representation is processed separately.

### 1.3 Pairwise disjointness and the projection-join test

If tuples are accepted solely by pairwise disjointness, there are binary
relations \(C_{jk}\subseteq[L]^2\) (with \(C_{jk}(i,i')\) iff
\(S_j(i)\cap S_k(i')=\varnothing\)) such that
\[
R=\bigcap_{j<k}\pi_{jk}^{-1}(C_{jk}),
\]
where \(\pi_{jk}\) is the \((j,k)\)-coordinate projection. Let
\[
J(R):=\bigcap_{j<k}\pi_{jk}^{-1}\bigl(\pi_{jk}(R)\bigr)
=\{\mathbf i: (i_j,i_k)\in\pi_{jk}(R)\ \forall j<k\}
\]
be the join of all pairwise projections. Since
\(\pi_{jk}(R)\subseteq C_{jk}\),
\[
R\subseteq J(R)\subseteq\bigcap_{j<k}\pi_{jk}^{-1}(C_{jk})=R,
\]
so necessarily \(R=J(R)\). Conversely, if \(R=J(R)\), introduce one universe
element \(e_{jk,i,i'}\) for each forbidden pair
\((i,i')\notin\pi_{jk}(R)\), and put it in \(S_j(i)\cap S_k(i')\). Then
pairwise disjointness accepts exactly tuples whose every pair lies in
\(\pi_{jk}(R)\), namely \(J(R)=R\). Thus:

> **Proposition (pairwise test).** Some purely pairwise-disjointness encoding
> (with arbitrary universe) accepts exactly \(R\) iff \(R=J(R)\).

This is only a necessary test for exact-cover solvability with small \(d\):
exact cover imposes the stronger coordinatewise exact-one constraints of
Sec. 1.2. In the toy we compute \(|J(R)|\) and \(|J(R)\setminus R|\); the join
test is cheap (\(O(r^2L^2+rL^2)\) metadata plus checking tuples) and rules out
pairwise-only encodings immediately when nonzero.

### 1.4 Subset-convolution downstream cost and accounting

Suppose masks \(S_j(i)\in\{0,1\}^d\) are given. Define
\[
f_j(m):=\#\{i\in[L]:S_j(i)=m\},\qquad m\subseteq[d].
\]
Then the number of accepted tuples for exact cover of \([d]\) is the \(r\)-fold
disjoint subset convolution
\[
(f_1*\cdots*f_r)([d])
=\sum_{[d]=U_1\sqcup\cdots\sqcup U_r}
\prod_{j=1}^r f_j(U_j).
\]
It is computed by ranked zeta transforms: form
\(\widehat f_j(k,T)=\sum_{U\subseteq T,\,|U|=k}f_j(U)\), multiply the \(r\)
polynomials in the rank variable pointwise at every \(T\), and Möbius-invert.
After the \(O(rL+r2^d)\) mask-histogram construction, the transform/product
work is \(O(r\,d\,2^d+r\,d^2\,2^d+d^2\,2^d)\) naive (or
\(\widetilde O(r\,d\,2^d)\) with fast polynomial multiplication), and memory
is \(O(r\,d\,2^d)\). With \(r\) fixed (here \(r=4\)) this is the advertised
\[
\widetilde O(rL+2^d)=\widetilde O(L+2^d),
\]
where the tilde suppresses \(\operatorname{poly}(d)\) (and, for variable
\(r\), an explicit factor \(r\) remains; we keep that factor in the
implementation). The toy implements this exact ranked-zeta convolution and
checks its count against direct accepted-tuple enumeration for every recovered
mask solution.

The complete proposed cost accounting is
\[
T=C_{\mathrm{list}}+C_{\mathrm{encoding}}
 +\widetilde O(rL+2^d)+C_{\mathrm{recon}}+F\,C_{\mathrm{verify}},
\]
with the necessary thresholds
\[
L\le B^{1+o(1)},\qquad d\le b/3+o(b),\qquad
2^d\le n^{1/3+o(1)}.
\]
A union of \(a\) representations multiplies the convolution term by at most
\(a\) (and may require \(a\) reconstructions). \(C_{\mathrm{list}}\) for
\(P_j(i)=[a_j(i)]G\) is \(O(rL\log n)\) point operations, affordable when
\(L\le B\). \(C_{\mathrm{encoding}}\) is the cost of constructing public masks
from the public input. \(C_{\mathrm{recon}}\) is traceback/enumeration of
accepted mask partitions and list multiplicities; the toy uses brute
\(L^r\) enumeration for independent verification and also records the
convolution count. \(F\) counts accepted false witnesses actually inspected;
each costs one curve verification \(C_{\mathrm{verify}}=O(r)\) point
operations. Auditing these terms gives the required separation:

* **Existence:** masks exist for \(R\).
* **Discovery:** masks can be built from public data in
  \(C_{\mathrm{encoding}}\) without enumerating valid witnesses or list pairs.
* **Exploitation:** masks + subset convolution + reconstruction + verification
  recover scalar candidates within the remaining budget.

Stopping conditions (from the advisory, made operational): stop if
\(d_{\min}>b/3+o(b)\); if the number of bounded-union representations is
exponential/large; if finding masks requires enumerating the \(L^r\) truth
tensor, list pairs, or valid witnesses (here \(2^{rL}\) constraint search and
full tensor evaluation), or if no public formula produces the masks. The toy
explicitly marks its mask synthesis as diagnostic for this reason.

---

## 2. Exact toy experiments

### 2.1 Curves, lists and fixtures

All curves are short Weierstrass over prime \(\mathbb F_p\) with prime group
order \(n\) and a public affine generator \(G\) (smallest sorted point). Lists
are deterministic public scalars \(a_j(i)\in\mathbb Z_n\setminus\{0\}\) drawn
without replacement per list by `random.Random(seed).sample`, and
\(P_j(i)=[a_j(i)]G\), \(Q=[k]G\). For every tuple the toy asserts
\[
\Bigl(\sum_j a_j(i_j)\equiv k\pmod n\Bigr)
\iff \Bigl(\sum_j P_j(i_j)=Q\Bigr)
\]
using actual affine point addition; all fixture tensors pass this check on all
\(L^r\) tuples. Main fixtures use four lists (\(r=4\)) of size \(L=3\) or
\(L=4\). Output line citations below refer to
`disjointness_representation_output.txt`.

Main exact curve fixtures (Section 1 of output):

| Fixture | curve | \(n\) | \(r,L\) | \(k\) | \(b\) | \(b/3\) | \(L^r\) | \(|R|\) | \(|J(R)\setminus R|\) | safe constraints | nonzero exclusions / maximal | \(d_{\min}\) | \(F_\infty\) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(M_1\) | \(y^2=x^3+2\) over \(\mathbb F_{13}\) | 19 | 4,3 | 1 | 5 | 1.667 | 81 | 4 | 3 (fail; ex. \((1,1,2,2)\)) | 48 | 29 / 17 | 3 | 0 |
| \(M_2\) | same curve/lists | 19 | 4,3 | 5 | 5 | 1.667 | 81 | 3 | 0 (pass) | 96 | 69 / 66 | 3 | 0 |
| \(M_3\) | \(y^2=x^3+x+6\) over \(\mathbb F_{11}\) | 13 | 4,3 | 5 | 4 | 1.333 | 81 | 5 | 2 (fail; ex. \((0,1,2,0)\)) | 20 | 8 / 8 | NONE | 10 |
| \(M_4\) | \(\mathbb F_{13}\) curve, \(L=4\) | 19 | 4,4 | 5 | 5 | 1.667 | 256 | 15 | 43 (fail; ex. \((0,1,0,0)\)) | 4 (universal only) | 0 / 0 | NONE | 241 |

\(M_1\) and \(M_2\) share the same public scalar lists
\([[5,3,9],[2,8,13],[14,12,7],[4,15,16]]\) and differ only in target \(k\);
this is the first target-change check. \(M_3\) has 5 valid tuples and exact
synthesis fails because every safe constraint leaves at least 10 invalid
tuples accepted. \(M_4\) is the redundant four-list regime with 15 witnesses
and only the four universal safe constraints, so every exact-cover constraint
accepts all 256 tuples: exact representation is impossible for every \(d\),
and the best one-sided floor is 241 false positives.

### 2.2 Exact synthesis, reconstruction and SAT cross-check

Methods, all exact on these sizes:

* Enumerate all \(2^{rL}\) unary constraints \(C(A_1,\ldots,A_r)\) as bitsets
  over \([L]^r\) (for \(L=4,r=4\): 65,536 constraints, 0.45s).
* Keep safe constraints and compute exclusion sets; simplify to
  inclusion-maximal masks.
* Solve minimum set cover exactly by branch-and-bound with greedy upper bound
  and an admissible lower bound. If the union of all exclusions does not
  cover the invalid set, report `NONE` (infeasible for every \(d\)).
* Reconstruct masks from the chosen constraints, enumerate all accepted
  tuples, verify every accepted tuple directly by EC addition, and compare
  the ranked-zeta subset-convolution count.
* Independently cross-check fixed \(d\) by Z3 SAT:
  \(x_{j,i,t}\in\{0,1\}\), for each valid tuple and every \(t\) impose
  \(\sum_j x_{j,i_j,t}=1\); for each invalid tuple impose that some \(t\)
  fails equality. UNSAT/SAT results are exact (timeout 15s; none timed out).
* For tiny instances, exhaustively enumerate all ordered \(d\)-tuples of
  unary constraints, i.e. all \(2^{rLd}\) mask assignments, and count exact
  hits.

Output Section 2 results:

| Fixture | \(d_{\min}\) | recovered masks \(S\) (bitmasks over \(d\) bits) | accepted/true/false | FSC count | brute checks | EC verify adds | Z3 status |
|---|---:|---|---:|---:|---:|---:|---|
| \(M_1\) | 3 | `[[7,2,0],[6,4,5],[7,1,0],[7,3,0]]` | 4/4/0 | 4 | 81 | 16 | \(d=1,2\) UNSAT, \(d=3\) SAT |
| \(M_2\) | 3 | `[[0,1,7],[7,0,2],[5,0,6],[1,4,2]]` | 3/3/0 | 3 | 81 | 12 | \(d=1,2\) UNSAT, \(d=3\) SAT |
| \(M_3\) | NONE | — | — | — | — | — | \(d=1,2,3\) UNSAT; safe-constraint certificate gives all-\(d\) infeasibility |
| \(M_4\) | NONE | — | — | — | — | — | \(d=1,2\) UNSAT; all-\(d\) infeasibility from 4 universal safe constraints |

Every SAT model's masks were additionally checked to accept exactly \(R\), and
its subset-convolution count was checked equal to \(|R|\). Thus existence,
reconstruction, direct EC verification and SAT agree on all four fixtures.

### 2.3 One-sided bounded false positives

For each \(d=0,1,\ldots,d_{\min}\) (or \(d=0,1,2\) when exact infeasible) the
toy maximizes the excluded invalid bitset over combinations of maximal
exclusion masks (exact exhaustive combinations) and reconstructs masks from
the best combination. For each row it verifies the accepted tensor, asserts
all valid tuples are accepted, and directly verifies every accepted tuple on
the curve; every false witness fails the group equation.

Search cost and false-positive trade-off (Output Section 3):

| Fixture | \(d\) | max invalid excluded | min false \(F\) | accepted / true / false | EC verify adds | example false tuple |
|---|---:|---:|---:|---:|---:|---|
| \(M_1\), invalid 77 | 0 | 0 | 77 | 81/4/77 | 324 | \((0,0,0,0)\) |
| | 1 | 61 | 16 | 20/4/16 | 80 | \((1,0,2,0)\) |
| | 2 | 74 | 3 | 7/4/3 | 28 | \((2,1,2,0)\) |
| | 3 | 77 | 0 | 4/4/0 | 16 | — |
| \(M_2\), invalid 78 | 0 | 0 | 78 | 81/3/78 | 324 | \((0,0,0,0)\) |
| | 1 | 54 | 24 | 27/3/24 | 108 | \((0,1,0,0)\) |
| | 2 | 72 | 6 | 9/3/6 | 36 | \((0,1,0,0)\) |
| | 3 | 78 | 0 | 3/3/0 | 12 | — |
| \(M_3\), invalid 76 | 0 | 0 | 76 | 81/5/76 | 324 | \((0,0,0,0)\) |
| | 1 | 45 | 31 | 36/5/31 | 144 | \((1,0,2,0)\) |
| | 2 | 66 | 10 | 15/5/10 | 60 | \((1,0,2,0)\) |
| \(M_4\), invalid 241 | 0 | 0 | 241 | 256/15/241 | 1024 | \((0,0,0,0)\) |

For \(M_3\), \(F_\infty=10\) and \(d=2\) attains it; no \(d\) reaches \(F=0\).
For \(M_4\), \(F_\infty=241\) and all \(d\) accept all 256 tuples; one-sided
encoding is completely uninformative. Every false witness listed was checked
to fail both the scalar-sum and EC equations; the count \(F\) directly
multiplies \(C_{\mathrm{verify}}\).

### 2.4 Planted exact-cover controls

Planted masks \(S_j(i)\subseteq[2]\) are specified publicly and define the
relation \(R_{\mathrm{planted}}\) by exact disjoint cover of \([2]\). The four
controls have the same \(r,L\) and same witness count as the four main curve
fixtures (Output Section 4):

| Control | \((r,L)\), planted \(d\) | \(|R|\) | planted masks | join extra | synthesis \(d_{\min}\) | recovered acceptance \(=R\) | witnesses / FSC / false | Z3 |
|---|---:|---:|---|---:|---:|---|---:|---|
| \(P_1\) | 4,3; \(d=2\) | 3 | `[[3,0,2],[2,1,2],[3,1,2],[0,3,2]]` | 0 | 2 | True | 3 / 3 / 0 | \(d=1\) UNSAT, \(d=2\) SAT |
| \(P_2\) | 4,3; \(d=2\) | 4 | `[[2,3,3],[3,0,3],[0,3,1],[0,3,1]]` | 1 | 2 | True | 4 / 4 / 0 | \(d=1\) UNSAT, \(d=2\) SAT |
| \(P_3\) | 4,3; \(d=2\) | 5 | `[[2,2,3],[3,0,2],[3,0,1],[2,1,0]]` | 2 | 2 | True | 5 / 5 / 0 | \(d=1\) UNSAT, \(d=2\) SAT |
| \(P_4\) | 4,4; \(d=2\) | 15 | `[[2,2,0,1],[0,3,2,0],[3,1,2,3],[1,3,0,1]]` | 4 | 2 | True | 15 / 15 / 0 | \(d=1\) UNSAT, \(d=2\) SAT |

For \(P_2\) and \(P_4\) the recovered masks happen to equal the planted masks;
for \(P_1,P_3\) an alternative \(d=2\) mask system with the same exact
relation is found. In all cases the recovered masks accept exactly the
planted relation, recover every witness, have zero false witnesses, match the
ranked-zeta convolution count and are independently SAT-verified at
\(d=1\) (UNSAT) and \(d=2\) (SAT). This proves the synthesis/verification
machinery is not producing false negatives; the curve failure at \(|R|=15\)
(\(M_4\), \(d_{\min}=\text{NONE}\)) is therefore a property of that relation,
not a solver artifact. It also shows the crucial distinction: when masks are
given publicly, reconstruction is trivial/cheap, but finding the same size
masks for a curve relation from public parameters is the difficulty.

### 2.5 Random relation controls

Uniform random relations with matching \((L,|R|)\) and fixed seeds (Output
Section 5):

| Control | \((L,|R|)\), seed | join extra | safe / exclusions / maximal | \(d_{\min}\) | \(F_\infty\) |
|---|---:|---:|---:|---:|---:|
| RND1 | 3, 3; seed 11 | 0 | 192 / 142 / 76 | NONE | 1 |
| RND2 | 3, 4; seed 12 | 3 | 48 / 29 / 17 | 3 | 0 |
| RND3 | 3, 5; seed 13 | 2 | 18 / 8 / 8 | NONE | 10 |
| RND4 | 4, 15; seed 14 | 15 | 4 / 0 / 0 | NONE | 241 |

The sparse random controls reproduce the same pattern as curve controls:
\(|R|=4\) has \(d_{\min}=3\) with join failure; \(|R|=5\) is all-\(d\)
infeasible with \(F_\infty=10\); dense \(|R|=15\) has only universal safe
constraints and \(F_\infty=241\). RND1 is harder than \(M_2\) despite the same
witness count (infeasible, \(F_\infty=1\)). There is no evidence that elliptic
relations are easier than random controls; if anything the random size-5
control exactly matches \(M_3\)'s obstruction counts.

### 2.6 Bounded unions

Output Section 6 computes, for fixed \(d=1,2\), the exact minimum number \(a\)
of exact-cover representations over \([d]\) whose union is exactly \(R\), with
each accepted set \(R^{(\ell)}\subseteq R\). For \(d=1\), accepted sets are
single unary constraints; for \(d=2\), all nonempty intersections of two
constraints contained in \(R\) are enumerated as candidates, then set cover
on \(R\). Each recovered union is verified: every representation's accepted
set is a subset of \(R\), the union of accepted bitsets equals \(R\), and
each ranked-zeta count matches its accepted-set size.

| Fixture | \(|R|\) | \(d=1\) min \(a\) | \(d=2\) min \(a\) | \(a2^d\) at \(d=2\) | comment |
|---|---:|---:|---:|---:|---|
| \(M_1\) | 4 | INFEASIBLE | 2 | 8 | exact single rep needs \(d=3\) |
| \(M_2\) | 3 | INFEASIBLE | 2 | 8 | exact single rep needs \(d=3\) |
| \(M_3\) | 5 | INFEASIBLE | 3 | 12 | exact single rep impossible for all \(d\) |
| \(M_5\) singleton (\(E_{23}: n=29,k=3\), seed 1, \(R=\{(1,0,0,1)\}\)) | 1 | INFEASIBLE | 1 | 4 | \(d_{\min}=2\) |

Bounded unions therefore do reduce the universe from \(d=3\) to \(d=2\)
for \(M_1,M_2\) at small factor \(a=2\), and make \(M_3\) representable at
all at cost \(a=3,d=2\). But they do not remove the encoding-discovery
problem: each representation's constraints/masks must still be found from
\(R\), and the search/encoding cost is multiplied by \(a\). No \(d=1\)
representation exists for these nonempty targets because no single unary
constraint contained in \(R\) covers any valid tuple in these fixtures.

### 2.7 Exhaustive tiny mask synthesis

Output Section 7 independently enumerates all ordered \(d\)-tuples of unary
constraints (all \(2^{rLd}\) mask assignments) for tiny curve instances:

| Tiny fixture | curve/params | \(R\) | safe synthesis \(d_{\min}\) | exhaustive hits \(d=1\) | hits \(d=2\) | hits \(d=3\) | Z3 agreement |
|---|---|---|---:|---:|---:|---:|---|
| T1 | \(r=3,L=2\), \(E_{13}:n=19,k=3,s=1\) | \(\{(0,0,0)\}\) | 2 | 0 / 64 assignments | 96 / 4096 | 6906 / 262144 | UNSAT, SAT, SAT |
| T2 | \(r=4,L=2\), \(E_{11}:n=13,k=2,s=1\) | \(\{(0,0,1,1)\}\) | 2 | 0 / 256 assignments | 420 / 65536 | — | UNSAT, SAT |

First hit masks and counts were re-verified by direct acceptance, ranked-zeta
convolution and Z3; all agree. Note that singleton curves already require
\(d=2\), not \(d=1\), on these \(L\ge 2\) instances.

### 2.8 Target and generator/list changes

Output Section 8:

1. **Same generator \(G\), same public scalar lists (seed 1), varying target
   \(k\)** on \(E_{13}, r=4,L=3\):

   | \(k\) | \(|R|\) | \(d_{\min}\) | \(F_\infty\) | join extra |
   |---:|---:|---:|---:|---:|
   | 1 | 4 | 3 | 0 | 3 |
   | 2 | 7 | NONE | 74 | 10 |
   | 5 | 3 | 3 | 0 | 0 |
   | 8 | 7 | NONE | 74 | 6 |
   | 11 | 2 | 3 | 0 | 0 |
   | 18 | 2 | 2 | 0 | 0 |

   Minimum \(d\) is non-monotone in witness count and jumps to all-\(d\)
   infeasible at 7 witnesses; it never drops below 2.
2. **Replacement generator \(G_2=[2]G\) with the same list points and target
   point re-expressed in the \(G_2\) basis:** scalar labels are multiplied
   by \(2^{-1}\bmod 19\), target label becomes \(k'=10\), and the validity
   tensor is identical to \(M_1\) (`True`). This is the expected relabeling
   invariance: changing the generator while keeping the actual points and
   target does not change which tuples sum to \(Q\).
3. **Fresh public scalar lists (new seeds) on the same curve** genuinely
   change the relation and its minimum universe:

   | seed | \(k\) | \(|R|\) | \(d_{\min}\) | \(F_\infty\) | join extra |
   |---:|---:|---:|---:|---:|---:|
   | 4 | 1 | 4 | NONE | 8 | 2 |
   | 4 | 5 | 4 | 3 | 0 | 0 |
   | 5 | 1 | 5 | 4 | 0 | 1 |
   | 5 | 5 | 4 | 4 | 0 | 1 |

   Thus targets and list samplings change the answer (including a \(d_{\min}=4\)
   instance), whereas pure generator relabeling is invariant.

### 2.9 Cost numbers and measured diagnostic work

Output Section 9 and main fixture lines record:

| Fixture | \(n\) | \(b\) | \(b/3\) | \(rL\) | \(L^r\) | \(2^{rL}\) | \(d_{\min}\) | list EC adds | target Q EC adds | tensor EC adds |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(M_1\) | 19 | 5 | 1.667 | 12 | 81 | 4096 | 3 | 67 | 2 | 324 |
| \(M_2\) | 19 | 5 | 1.667 | 12 | 81 | 4096 | 3 | 67 | 5 | 324 |
| \(M_3\) | 13 | 4 | 1.333 | 12 | 81 | 4096 | NONE | 59 | 5 | 324 |
| \(M_4\) | 19 | 5 | 1.667 | 16 | 256 | 65536 | NONE | 89 | 5 | 1024 |

The self-check cost is tiny here, but already exposes the scaling problem:
building the full tensor costs \(L^r(r-1)\) EC additions and synthesizing
masks enumerates \(2^{rL}\) unary constraints. When masks are known, subset
convolution uses \(2^d\) masks (here 4 or 8 cells) and is cheap; when masks
are not known, discovery via this exact route costs
\[
C_{\mathrm{encoding}}^{\mathrm{diagnostic}}
\supseteq \Theta(L^r + 2^{rL}) \quad\text{(plus set-cover search)},
\]
which is exponential in \(rL=\Theta(n^{1/3})\) and far above
\(B=n^{1/3+o(1)}\) at any cryptographically relevant \(L\). Tiny exhaustive
mask synthesis costs \(2^{rLd}\) and is only usable for \((r,L,d)\) as small as
T1/T2.

---

## 3. Assessment against the stopping rule

### 3.1 What was verified

* Exact formalization of all four representation modes and the unary
  exact-one normal form, with exact set-cover/max-coverage equivalences.
* Direct EC verification of every truth-tensor entry on all fixtures, so the
  toy's relation is genuinely the scalar decomposition relation on an ordinary
  prime-order curve, not an abstract surrogate.
* Exact minimum \(d\) synthesis by exhaustive constraint enumeration and
  exact set cover, cross-checked by Z3 SAT on fixed \(d\), and by exhaustive
  ordered mask enumeration on T1/T2.
* Pairwise projection-join condition computed for every fixture/control;
  failures have explicit extra-tuple certificates; passes (e.g. \(M_2\)) are
  still resolved by exact synthesis.
* Reconstruction, ranked-zeta subset convolution, direct EC verification of
  every accepted tuple, and false-witness rejection; planted controls with
  comparable \((L,|R|)\) confirm the solver and recovery path work when a
  small-\(d\) relation exists and masks are public.
* One-sided false-positive trade-off curves and all-\(d\) infeasibility floors
  \(F_\infty\), bounded-union trade-offs, target changes, generator
  relabeling invariance and fresh-list controls.
* Deterministic rerun: all 255 non-timing output lines identical; runtime
  below two minutes.

### 3.2 Negative structural findings

1. **No small-universe existence at redundant witness counts in these toys.**
   At \(L=4,r=4\) with 15 witnesses (\(M_4\)), exact cover is impossible for
   **every** \(d\), and one-sided encoding is vacuous (\(F_\infty=241\) of 241
   invalid tuples). At \(L=3\), \(|R|=3,4\) instances need \(d=3>b/3\) in the
   toy; \(|R|=5\) can already be infeasible for all \(d\) (\(M_3\), RND3).
   Feasible sparse cases expose \(d_{\min}=2\) only for small witness sets
   (e.g. singleton \(M_5\)/T1/T2 and target \(k=18\)); this is not monotone,
   and minimum \(d\) does not stay small as redundancy grows. Planted
   \(d=2\) instances with the same witness counts \(3,4,5,15\) exist, so the
   failure is specific to the curve/random tensors, not a counting barrier.
2. **Pairwise compatibility is only a cheap necessary test.** In the four
   main curve fixtures, three fail the join test with explicit extra tuples
   (\(M_1:3\), \(M_3:2\), \(M_4:43\)); \(M_2\) passes. Passing does not imply
   small-\(d\) exact cover, and failing immediately rules out pairwise-only
   disjointness regardless of universe size.
3. **Bounded unions and one-sided errors buy sparsity at a cost.** Bounded
   unions can lower \(d\) from 3 to 2 (\(a=2\) for \(M_1,M_2\)) or make \(M_3\)
   representable (\(a=3,d=2\)), and one-sided representation lowers \(d\)
   (\(M_1\): \(F=3\) at \(d=2\), \(F=16\) at \(d=1\)). But exactness still
   fails at higher witness counts, and every representation's masks still
   need an affordable public construction.
4. **The decisive obstruction is discovery/encoding, not just existence.**
   Even where \(d_{\min}\) is small, the exact-cover masks are a compressed
   description of the valid tuples: the diagnostic synth algorithm evaluates
   the full \(L^r\) truth tensor and searches \(2^{rL}\) unary predicates (and
   exhaustive mask synthesis would search \(2^{rLd}\)). This violates the
   requirement that encoding construction be public/affordable without
   valid-witness enumeration or list-pair enumeration. Planted controls show
   the downstream convolution/reconstruction works once masks are handed over;
   they do not supply a construction for curve masks.

### 3.3 Caveats and scope

* These are tiny toys: \(p\le 13\), \(n\in\{13,19,23,29\}\), \(r\le 4\),
  \(L\le 4\), \(d\le 3\). They establish exact facts only for the enumerated
  instances and the stated exhaustive/SAT scopes; they do not prove an
  asymptotic lower bound for larger curves, \(L\), or \(d\).
* The exact search is exhaustive over \(2^{rL}\) constraints and full tensors,
  feasible only for these tiny sizes; larger instances would require a
  different proof or solver. The all-\(d\) infeasibility certificates are
  exact because the safe-constraint universe is finite and completely
  enumerated; Z3 checks finite \(d\) individually with a 15s timeout (none
  timed out here).
* \(d=0\) is used only as the empty-universe/all-accepting baseline in the
  one-sided table; a nonempty exact cover requires \(d\ge1\), and all stated
  exact minima are positive.
* The toy's reconstruction uses brute \(L^r\) enumeration as an independent
  check; the ranked-zeta convolution count is the downstream algorithmic
  core. Production reconstruction/traceback costs are charged symbolically as
  \(C_{\mathrm{recon}}\).
* Replacing \(G\) while keeping points/target fixed is a relabeling, not a new
  relation; fresh list samples are required to change the tensor, which the
  output separates explicitly.
* No best-case claim, no scalar-recovery algorithm, no \(O(n^{1/3})\) or
  ECDLP claim.

**Verdict:** for this formulation, the smallest exact falsifiable toys give a
negative stopping result: small-\(d\) exact-cover representations mostly fail
to exist or exceed the allowance at redundant witness counts, and the only
verified way to construct masks is diagnostic full-tensor/exponential-search
synthesis, which is not public-affordable at \(L\asymp B\). The option should
be stopped under the advisory's stopping rule (minimum universe/representation
obstruction plus synthesis requiring truth-tensor/valid-witness enumeration),
unless a new public construction of masks is found that avoids enumerating
\(R\).

---

## 4. Files and reproduction

Deliverables only:

* `DISJOINTNESS_REPRESENTATION_OPTION.md` — this note.
* `disjointness_representation_toy.py` — deterministic exact toy script.
* `disjointness_representation_output.txt` — saved exact output.

Reproduction from `workspace`:

```text
cmd /c "python disjointness_representation_toy.py > disjointness_representation_output.txt"
```

Equivalently under a raw-output shell:

```text
python disjointness_representation_toy.py > disjointness_representation_output.txt
```

The script uses only Python standard library plus `z3` for the SAT cross-check.
Recorded output: `RUNTIME_SECONDS: 12.509` first save, `12.278` on rerun; all
255 non-timing output lines identical between runs.

## Audit note (`DISJOINTNESS_REPRESENTATION_AUDIT.md`, negative/stopped stands)

Rerun255 non-timing lines identical~11.8s; independent reimplementation reproduces
M1-M4 d_min3,3,NONE,NONE/F_inf0,0,10,241; planted all2; RND; one-sided M1
77,16,3,0/M2 78,24,6,0/M3 floor10/M4 241; bounded unions d2 a2,2,3,1,d1
infeasible; T1/T2 exhaustive96/6906 and420; target/fresh-list/generator relabel.
Formal normal form/safe-exclusion set cover/max coverage/bounded union/pairwise
join sound (pairwise only disjointness without union; exact cover can R!=J(R)).
Full L^r tensor/all2^{rL} enum correctly diagnostic; cost/stopping accurate.
Corrections:
1. 2^{rL} counts parameter tuples not distinct constraints (distinct counts3374
   r4L3,62190 r4L4 etc). Safe counts parameterizations; distinct M1 48->30,M2
   96->70,M3 20->9,M4 4->1 universal. Script deduplicates so results unaffected.
2. Asymptotic typo2^(rL) is n^(Theta(n^(1/3))) should be2^{Theta(n^(1/3))}=
   n^{Theta(n^(1/3)/log n)}; option note correct.
3. Tensor EC-add text r-1 additions/tuple vs saved counters count dummy add(None,
   P1) r per tuple cosmetic.
4. Bounded-union factor a also multiplies O(rL) histogram/encoding work; fast-
   poly-mult parenthetical misleading final tilde valid; random summary RND2
   feasible only d3 no random d2; make_scalars global without replacement. No
   O(n^(1/3))/ECDLP claim.
