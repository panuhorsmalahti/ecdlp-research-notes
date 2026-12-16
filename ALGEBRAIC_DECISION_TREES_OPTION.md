# Adaptive decomposition queries: decision-tree lower bounds, preprocessing, and what survives adaptivity

**Status:** research note / negative option analysis (15 Dec 2026). No existing
workspace files modified. Tiny exact companion check:
`ALGEBRAIC_DECISION_TREES_check.py` · output `ALGEBRAIC_DECISION_TREES_output.txt`
(stdlib only, ~1 s). No ECDLP algorithm is proposed or implied.

**Verdict in one paragraph.** Adaptivity does not escape the dense `B^m`
information bound in any query model that exposes only bounded information per
query. Point queries on the `B^m` grid need `Theta(B^m)` queries
(unconditionally, even randomized). If each query is a zero test of a univariate
target polynomial of degree `D` (or a rational test with numerator degree `D`),
deterministic worst-case depth is `Theta(K_eff/D)` and total query degree along a
worst-case path is `>= K_eff`, where `K_eff = min(|R_S|, |D|-|R_S|) = Theta(B^m)`
at the cube-root parameters; adaptivity trades query count for degree, not for
total algebraic size, and a degree-`K` interpolating query makes the tradeoff
tight. A free box/subset decomposition oracle does trivialize the decision
(1 query) and recovers a witness in `Theta(m log B)` queries, but that oracle is
exactly the missing fast bounded-decomposition oracle; implementing it with
bounded space/preprocessing faces the same barriers. In the pair-sum /
3SUM-indexing oracle model, adaptivity does not reduce the worst-case query count
(`M = Theta(B^2)` pair membership queries for `m=6`, `B` for `m=5`), and at
linear space the 3SUM-indexing / 6SUM conditional barriers still apply
(`Omega(B^{4-o})` per target for `m=6` in the linear-space membership-query
model, `Omega(B^{3-o})` for `m=5`). Full-table MITM accounting is unchanged by
adaptivity except for the already-known expected early-stop improvement. Every
`Omega(B^m)`/adversary statement here is a query-model or space-model theorem,
not an unconditional arithmetic-time lower bound; conditional statements are
labelled explicitly.

---

## 1. Setup and notation

Let `E/F_p` have prime order `n` (`p asymp n`, cofactor `1`), and let
`S = {s_1,...,s_B}` be `B` distinct x-coordinates of actual points of `E(F_p)`
(each representing a `±` x-orbit). Fix arity `m` (the decomposition uses `m`
factor-base summands; `S_{m+1}(x_1,...,x_m,T)=0`). Put

```
F_T(x_1,...,x_m) := S_{m+1}(x_1,...,x_m,T) mod p,
X_grid := S^m,                 G := |X_grid| = B^m,
X_T := { x in X_grid : F_T(x) = 0 },     z_T := |X_T|,
D := {valid x-coordinates in F_p},       |D| = (n-1)/2 = Theta(p),
R_S := { T in D : z_T > 0 },             K := |R_S|,
K_eff := min(K, |D| - K).
```

`T in R_S` is the decomposition predicate `DEC_S(T)`. Note `K <= 2^{m-1} B^m`
(each ordered tuple of `m` x-orbits yields at most `2^{m-1}` target x-values),
so `K_eff = O_m(B^m)`. Under the standard occupancy heuristic, with
`lambda = 2^{m-1} B^m/(m! n)` (unordered subsets, `m!` divided out),

* `m=5, B=n^{1/6}`: `lambda = Theta(B^{-1})`, `K = Theta(B^5)`, `K_eff = Theta(B^5)`;
* `m=6, B=n^{1/6}`: `lambda = 2^5/720 = 0.0444...`, `K/D = 1-e^{-lambda} = 0.0434...`,
  so `K = Theta(p) = Theta(B^6)` and `K_eff = Theta(p) = Theta(B^6)`.

All theorems below are stated for the actual `K_eff`; the occupancy values are
used only to instantiate exponents. Factor-base preprocessing is data computed
from `(E,S)` independently of the target `T` unless stated otherwise.

---

## 2. Query models

| Model | Query allowed at a node | Cost counted |
|---|---|---|
| **M1 point/grid evaluation** | choose `x in X_grid`; receive `1[F_T(x)=0]` (or full `F_T(x)`) | #queries (preproc. separate) |
| **M2 target polynomial test** | choose nonzero `Q in F_p[T]`, `deg Q <= D` (or rational `A/B`); receive `1[Q(T)=0]` | #queries and degree `D` |
| **M3 box/subset decomposition oracle** | choose `A_1,...,A_m subseteq S`; receive `1[exists x in A_1 x ... x A_m: F_T(x)=0]` | #queries (free oracle) |
| **M4 pair-sum membership oracle** | choose `y`; receive `1[y in C+C]`, where `C=A+A`, `|A|=B`, `M=|C|=Theta(B^2)` | #queries and per-query DS time/space |

Subsets in M3 may also be arbitrary `A subseteq X_grid`; results are the same.
M4 uses the additive group law / x-orbit sumset of the factor base:
`m=5`: `T` reachable iff `exists a in A: T-a in C+C`; `m=6`: iff
`exists c in C: T-c in C+C`, i.e. `T in C+C+C`.

We separate **M3 free-oracle complexity** from **implementation cost** of the
oracle; conflating them is the main source of false “adaptivity beats dense
bounds” claims.

---

## 3. Unconditional lower bounds

### 3.1 M1: point queries on the grid cost exactly the grid size

**Theorem 1 (point-evaluation decision tree).** Consider decision of
`z_T > 0` when the only access to the grid predicate is point queries
`x -> 1[F_T(x)=0]` (returning the full value `F_T(x)` does not help). On the
promise class “either no zero or exactly one zero”:

1. every deterministic decision tree has worst-case depth `>= G = B^m`;
2. every randomized bounded-error tree (error `delta < 1/2`) has worst-case
   depth `>= (1-delta) G`, hence `Theta(G)` deterministic and randomized;
3. with at most `s` zeros, the randomized lower bound becomes
   `Omega((1-delta)G/s)`; for `s = O_m(1)` (e.g. one `S_m`-orbit) this is still
   `Theta(G)`.

*Proof.* (1) Run the tree on the all-nonzero input. If it halts after `q < G`
queries, some `x*` was not queried; changing only coordinate `x*` to `1` leaves
the transcript unchanged but changes the output. (2) On the all-nonzero input
the deterministic all-zero path queries a set `Q` of at most `q` coordinates.
For a uniformly random single-zero coordinate, the probability the transcript
ever differs from the all-zero transcript is `<= q/G`; bounded error requires
accepting with probability `>= 1-delta`, so `q >= (1-delta)G`. The `s`-zero
version uses the union bound `<= q s/G`. QED.

The bound is tight by scanning all `G` grid points. Adaptive choice of the next
grid point gives no improvement. **Preprocessing caveat:** target-independent
preprocessing of `S` alone cannot tabulate `F_T`; a preprocessing table storing
`s` grid values for the current `T` reduces worst-case queries to `G-s` but
costs at least `s` evaluations/storage. Model M1 is an oracle model: it does not
bound an algorithm that evaluates a compact algebraic representation of `F_T`
in bulk (the standard audit caveat for black-box/query bounds).

### 3.2 M2: adaptive polynomial/rational target tests

**Model.** `T in D subseteq F_p`, tree fixed for `(E,S)`; each internal node
queries whether `Q_i(T)=0` for a chosen nonzero polynomial `Q_i in F_p[T]` of
degree `D_i` (rational test `A_i(T)/B_i(T)=0` has the same zero set as
`A_i(T)=0`, so it is covered with `D_i = deg A_i`). A zero test of the zero
polynomial is constant and is discarded.

**Theorem 2 (degree-`D` target-test lower bound).** Let the deterministic tree
have depth `h`. Along the path that answers “nonzero” at every query, let
`Q_1,...,Q_h` be the queries (if the zero sets already cover `D`, then
`sum D_i >= |D| >= K_eff` and the bound is immediate).

1. **Deterministic:** if the tree decides `DEC_S` on all `T in D`, then
   ```
   sum_{i=1}^h D_i >= K_eff.
   ```
   In particular, for uniform degree `<= D`, `h >= K_eff / D`.
2. **Randomized bounded error `delta < 1/2`:** if the worst-case depth is `h`,
   then with uniform degree `<= D`,
   ```
   h >= (1 - 2 delta) K_eff / D.
   ```
   (Constant `1-2delta` only; randomization does not change the exponent.)
3. **Tightness:** block testing achieves depth `ceil(K_eff/D)` deterministically:
   order the smaller of `R_S` and `D \ R_S` and query, for each block `B_j` of
   `D` points, the polynomial `prod_{r in B_j} (T-r)`. If the smaller side is
   `R_S`, a zero answer accepts; after all blocks are nonzero reject. If the
   smaller side is the complement, a zero answer rejects; after all blocks are
   nonzero accept. Each query has degree `<= D`, so the depth is exactly
   `Theta(ceil(K_eff/D))`.
4. **Total degree work:** if query construction/evaluation of a degree-`D_i`
   polynomial costs `Omega(D_i)` field operations/coefficients, then any exact
   path pays `Omega(K_eff)` total field work (and randomized error `delta` pays
   `Omega((1-2delta)K_eff)`). Adaptivity can only move work between “number of
   queries” and “degree per query”; the product/path sum is invariant.

*Proof.* (1) Let `b in {0,1}` be the output at the end of the all-nonzero path,
and `U = union_i {T in D : Q_i(T)=0}`, so `|U| <= sum_i D_i`. Every
`T in D \ U` follows the same all-nonzero transcript and receives output `b`.
If `b=0` (reject), correctness forces `R_S subseteq U`, so `|U| >= K`. If
`b=1` (accept), correctness forces `D \ R_S subseteq U`, so
`|U| >= |D|-K`. In both cases
`sum_i D_i >= |U| >= min(K, |D|-K) = K_eff`.

(2) Apply Yao's principle to the mixture `mu = (mu_R + mu_U)/2` of the uniform
distributions on `R_S` and `D \ R_S`. If a randomized depth-`h` tree has error
`<= delta` on every input, some deterministic depth-`h` tree has error `<= delta`
under `mu`, hence error `<= 2delta` under each of `mu_R` and `mu_U`. (If
`K_eff = 0` the statement is vacuous; assume both sides nonempty.) For this tree,
error under `mu_R` is at least `(K-|U|)/K` if `b=0` and error under `mu_U` is at
least `((|D|-K)-|U|)/(|D|-K)` if `b=1`. In either case
`|U| >= (1-2delta) K_eff`, giving the claim. (3) is immediate from the block
construction. (4) follows from (1)–(2) and the stated cost hypothesis. QED.

**Instantiation at `B=n^{1/6}`.** For `m=5`, `K_eff = Theta(B^5)`; for `m=6`,
`K_eff = Theta(B^6) = Theta(n)`. Thus degree-`D` target tests need
`Theta(B^m/D)` queries and `Omega(B^m)` total query degree. Degree `D >= K`
allows a single interpolating query `V_{R_S}(T) = prod_{r in R_S}(T-r)` of degree
`K` (or the complement polynomial of degree `|D|-K`), which costs `Omega(K)`
coefficients to describe/evaluate; it is not a saving in algebraic size. The
tree's query coefficients are themselves an `Omega(K_eff)`-degree description
along a worst-case path, so if they are supplied by preprocessing the worst-case
path consumes `Omega(K_eff)` preprocessed field elements; compact generation of
those coefficients is not ruled out by this query bound.

**Ordered-coordinate comparison variant.** If the target field were ordered
(e.g. `R`) and queries were comparisons `T < a` (degree-1 sign tests rather than
equality tests), binary search on a sorted list of the smaller side decides with
`Theta(log K_eff)` queries, and `Omega(log K_eff)` holds by cell/leaf counting.
That improvement requires an ordered domain *and* a preprocessed sorted list of
`K_eff` points; over `F_p` there is no order and the degree-1 zero test is
equality to a single field value, which recovers `K_eff` in Theorem 2. No
ordered-comparison model is available for prime-field x-coordinates.

**Rank/full-dimension proposition (dense algebraic basis).** Let `E_{S,m}` be
the `G x G` evaluation matrix with rows indexed by monomials
`x_1^{e_1}...x_m^{e_m}`, `0 <= e_i < B`, and columns by `x in S^m`, entries
`prod_i x_i^{e_i}`. Then `E_{S,m} = V_S^{tensor m}`, where `V_S` is the `B x B`
Vandermonde matrix of the distinct elements of `S`; `det V_S != 0` mod `p`
(assuming `B < p` and `S` distinct), so `rank E_{S,m} = B^m` over `F_p`.
Consequently every function on the grid has a unique reduced polynomial of
individual degrees `< B`, and a generic grid function (such as the pointwise
reciprocal `1/F_T` for an unreachable target) has no reduction in the standard
monomial basis. This is a rank lower bound only for dense standard-basis
representations; it is *not* a circuit-complexity bound (there are `O(N)`-size
circuits for the split pair-sum objects, see `FORMAL_RELATION_INDEPENDENCE.md`).
A one-way communication/counting bound is also weak here: a message from the
`S`-holder to a target-query algorithm must distinguish the sets `R_S` among
`S`, requiring at least `log_2 #(distinct R_S)` bits; for random `B`-subsets this
is `Omega(B log(p/B))` bits (by counting `binom(Theta(p),B)` sets, under
distinctness of their sumsets), far below `B^m`. Thus the `B^m` lower bounds
come from adversary/degree arguments, not from counting messages or ranks.

### 3.3 M3: box/subset decomposition oracle—decision trivial, search logarithmic

**Model.** A query chooses `A_1,...,A_m subseteq S` and returns whether
`A_1 x ... x A_m` contains a grid zero (witness) for the target `T`. The oracle
is assumed free; implementation cost is not counted in this subsection.

**Theorem 3 (box oracle).**

1. **Decision:** `DEC_S(T)` is answered by **one** query
   (`A_1=...=A_m=S`). No lower bound on decision queries is possible in this
   model.
2. **Witness search:** under the promise that a witness exists and is a single
   marked element of `X_grid` (or a single unordered orbit), deterministic
   worst-case depth is `ceil(log_2 G) = Theta(m log B)` (up to `log_2(m!) =
   O_m(1)`); randomized bounded-error depth is `>= log_2((1-delta)G)` and the
   same coordinate binary search achieves `O(m log B)`.
3. **Self-reduction:** given a decision oracle for arbitrary boxes, a witness is
   found using `1 + m ceil(log_2 B)` queries: query the full box once, then
   binary-search each coordinate `A_i` by halving.

*Proof.* (2) A deterministic depth-`h` binary decision tree has at most `2^h`
leaves and each leaf outputs one witness index; distinct marked positions must
reach distinct leaves (else one of them gets the wrong output), so `2^h >= G`.
For randomized error `delta`, apply Yao to the uniform distribution on the `G`
marked positions: a deterministic depth-`h` tree is correct on at most `2^h`
positions, so average success `<= 2^h/G <= delta` unless `2^h >= (1-delta)G`.
(3) Coordinate binary search: for each `i`, query the box with the current
candidate set split into two halves (the full box is known nonempty); keep a
nonempty half. Each coordinate needs `ceil(log_2 B)` queries and the final box
is a singleton witness. QED.

**Interpretation.** Free arbitrary-box queries collapse the entire adaptivity
question: the decision is 1 query and recovery is `O(m log B)`. That does not
contradict Theorems 1–2 because those count a much weaker query primitive.
The box oracle is *defined* as the ability to decide arbitrary-subset
decompositions, i.e. exactly the missing fast bounded-decomposition mechanism.
A fixed-`S` unit/Nullstellensatz certificate does not implement this oracle:
changing `A_i` changes `g_{A_i}` and the quotient algebra
(`INCONSISTENCY_CERTIFICATES_OPTION.md` §1, audit §4). If box queries are
restricted to small boxes or charged by their description/size, the free
one-query decision disappears and one must specify the cost model; then the
problem reduces to the number of primitive evaluations inside the oracle, where
Theorem 1/4 bounds apply. In particular, if a box query is implemented by
enumerating its grid points, the total number of point checks to answer a
worst-case decision plus witness search is again `Omega(G)` in the worst case.

### 3.4 M4: pair-sum membership oracle—adaptive query count is not reduced

Let `A` be the factor-base list (`|A|=B`), `C=A+A` with `M=|C| <= B^2` distinct
elements (generically `M=Theta(B^2)`), and let `P = C+C` be the pair-sum set of
`C`. Let `O_P(y)=1[y in P]` be a membership oracle. From §2:

* `m=5`: `DEC_S(T) = [exists a in A : T-a in P]`;
* `m=6`: `DEC_S(T) = [exists c in C : T-c in P]`.

**Theorem 4 (oracle query count).** In the abstract membership-oracle model
(`P` is an unknown set accessed only through `O_P`, other computation free):

1. Every deterministic adaptive algorithm deciding `DEC_S(T)` for all `T` has
   worst-case query complexity at least `M` for `m=6`, and at least `B` for
   `m=5` (replace `M`/`B` by the number of distinct values `T-c`/`T-a` when
   collisions occur).
2. Every randomized bounded-error (`delta<1/2`) adaptive algorithm has
   worst-case query complexity at least `(1-delta)M` for `m=6` and
   `(1-delta)B` for `m=5` (on the promise of zero or one witness).
3. Adaptivity does not reduce either bound; this is the exact generalization of
   the OR-function adversary in Theorem 1 to membership queries on a structured
   sum-membership predicate.

*Proof.* (1, `m=6`.) Fix a target `T` with `T not in C+C+C` for the given `P`
(i.e. all `M` points `T-c` (`c in C`) lie outside `P`). Run the deterministic
algorithm; let `Y` be the set of points it queries before halting. If `|Y|<M`,
then some `c* in C` has `T-c* not in Y`. Define `P' = P union {T-c*}`. Every
query in `Y` receives the same answer under `P` and `P'` (the only changed point
was not queried), so the algorithm follows the same transcript and outputs
`reject`; but under `P'`, `T in C+C+C` because `T = c* + (T-c*)` with
`T-c* in P'`. Contradiction. The `m=5` argument repeats with the `B` values
`T-a` (`a in A`).

(2) For the randomized bound, use the promise family with no witness or exactly
one witness chosen uniformly among the `M` points `T-c`. On the no-witness
instance the algorithm must output no; for a deterministic depth-`q` tree, at
most `q` of the `M` possible single-witness choices can be hit/queries
distinguished from the no-witness path, so uniform-witness success probability
is `<= q/M`. Bounded error `<= delta` requires success `>= 1-delta`, giving
`q >= (1-delta)M`; Yao's principle transfers this to randomized trees. The
`m=5` case is identical with `B` points. QED.

**Model qualification.** Theorem 4 is a lower bound for algorithms whose only
access to `P=C+C` is membership queries to an abstract oracle. It does not
assert that an arbitrary flip of one oracle point `P' = P union {T-c*}` is
realizable as `C'+C'` for another list `C'`; structured-realizability and
bounded-space data structures are handled by the conditional statements in §4.
What Theorem 4 does establish unconditionally is that *any* algorithm in the
membership-query model must make `Omega(M)` (or `Omega(B)`) adaptive queries in
the worst case—the query loop cannot be shortened by adaptivity or by choosing
non-obvious query points. If an algorithm can compute pair sums internally or
store a full table, that computation/memory is preprocessing and must be
charged (see §4).

---

## 4. Conditional bounds, space/preprocessing tradeoffs, and 3SUM-indexing

### 4.1 Linear-space pair-sum indexing

Let a 2SUM-indexing data structure on a list `C` of size `M` preprocess `C` into
space `S_idx` and answer membership queries `y in C+C` in time `t`, with
preprocessing time `P_b`. The standard linear-space **3SUM-indexing
conjecture** (in the terminology of Dinur–Golovnev, where 3SUM-indexing
preprocesses a list and queries a pair sum) says

```
S_idx = M^{1+o(1)}  ==>  t = Omega(M^{1-o(1)})   (conditional).
```

Combining this with the `q`-query lower bound of Theorem 4 gives:

| arity | query loop | oracle query count | conditional per-target time at `S_idx=O(M)` space | at `B=n^{1/6}` |
|---|---|---:|---:|---:|
| `m=5` | `exists a in A: T-a in C+C` | `q >= B` | `q * t >= B * M^{1-o} = B^{3-o}` | `n^{1/2-o}` |
| `m=6` | `exists c in C: T-c in C+C` | `q >= M` | `q * t >= M * M^{1-o} = M^{2-o} = B^{4-o}` | `n^{2/3-o}` |

Here `C` has `M = Theta(B^2)` and `S_idx = O(M) = O(B^2)` fits the cube-root
preprocessing budget `O(B^2)` at `B=n^{1/6}`. For `m=5` this conditional lower
bound matches the generic `2+3` MITM baseline `B^3 = n^{1/2}` per target. For
`m=6` it is stronger than the standard 6SUM lower bound in this restricted
`O(B^2)`-space membership-query model, because the usual `3+3` MITM algorithm
uses a `B^3 = M^{3/2}` triple-sum table, outside `O(M)` space. The standard
6SUM barrier `Omega(B^{3-o})` (with `o(B^3)` preprocessing) still applies
independently and gives `Omega(n^{1/2-o})` per target; neither barrier is close
to the cube-root recovery budget `B^{1+o}=n^{1/6+o}`.

**Important distinction (special-list vs arbitrary-list 3SUM).** For `m=6`,
`T in C+C+C` with `C=A+A` is a 3SUM instance on the *special* list `C=A+A`
(equivalently 6SUM on `A`); the standard 6SUM conjecture for this special list
is `Omega(B^{3-o}) = Omega(M^{1.5-o})`, not the arbitrary-list 3SUM bound
`Omega(M^{2-o})`. The `B^{4-o}` row above is conditional on the stronger
**membership-query / 3SUM-indexing** model at linear space in `C`, where each
of the `M` membership queries costs `M^{1-o}`. An arbitrary algorithm with
`O(B^2)` space that is not decomposed into `M` indexing queries is constrained
only by the 6SUM barrier `B^{3-o}` (or by a separate special-list 3SUM
conjecture). Both are far above the required `O(B^{1+o})`; we do not claim
`B^{4-o}` without the membership-query model.

### 4.2 Space/preprocessing regimes at `B=n^{1/6}`

Let `A_att` be the number of candidate targets (attempts) needed for `B`
relations. From `INCONSISTENCY_CERTIFICATES_OPTION.md` §1:

```
m=5: p_succ = Theta(B^{-1}), A_att = Theta(B^2),
     T_total = B^{2+o} + B^2 C_rej + B C_rec,
     cube-root T <= B^{2+o} requires C_rej <= B^{o}, C_rec <= B^{1+o};
m=6: p_succ = Theta(1), A_att = Theta(B),
     T_total = B^{2+o} + O(B)(C_rej + C_rec),
     cube-root requires C_rej, C_rec <= B^{1+o}.
```

Any algorithm within total `B^{2+o}` at `B=n^{1/6}` has preprocessing time and
space `P_b <= B^{2+o}` (since build time is charged), so admissible preprocessing
is `O(B^2)=O(M)`. Within that budget:

* **Dense/certificate/point-query methods:** `C ~ B^5` (`m=5`, `B^2`
  attempts) or `C ~ B^6 = n` (`m=6`, `B` attempts) per target; total `B^7` in
  both cases (`n^{7/6}` at `B=n^{1/6}`); fails by `~B^3`.
* **Target polynomial tests degree `D`:** `C_q ~ K_eff/D` queries and `Total
  degree ~ K_eff`; at `m=5`, `K_eff ~ B^5`; at `m=6`, `K_eff ~ B^6`; fails by
  `~B^3` in degree work (unless one counts a degree-`K_eff` interpolating query
  as one operation, which is not a field-op model).
* **Membership-query / pair-sum indexing at `O(B^2)` space:** conditional
  `C >= B^{3-o}` (`m=5`) or `B^{4-o}` (`m=6`, membership-query model); 6SUM
  conditional `C >= B^{3-o}` (`m=6`). Fails by at least `~B^{2-o}`.
* **Full pair-sum table of `C` (`C+C`):** space/preprocessing `Omega(M^2)=
  Omega(B^4)`, already `n^{2/3}` at `B=n^{1/6}`, above the total `n^{1/3}`
  budget; even with `O(1)` membership lookup, `m=6` still needs `M=B^2` queries
  per target (`Omega(B^2)`), total `B * B^2 = B^3 = n^{1/2}` excluding the
  `B^4` preproc. Storing all triple sums of `C` (the whole reachable set)
  requires `min(p, M^3) ~ n = B^6` space.
* **Full `j`-sum tables of `A` with MITM / early-stop:** for fixed `m=6`,
  storing a `j`-sum table (`j=3..6`, size `B^j`) and scanning complementary
  `(6-j)`-sums with random-order early stop costs `B^j + n/B^{j-1}`; optimized
  at `B=n^{1/(2j-1)}` the total exponents are `3/5, 4/7, 5/9, 6/11` for
  `j=3,4,5,6` (best `6/11 > 1/2`); at fixed `B=n^{1/6}`, 3+3 full-scan
  `n^{2/3}`, early-stop `n^{3/5}`. None is `< rho = n^{1/2}`, let alone
  `n^{1/3}`. See `SUM_INDEXING_TRADEOFFS_TOY.md` and
  `SATURATED_MITM36_CORRECTION.md`.
* **Space larger than `B^2` but below total budget?** None exists within
  `T_total <= B^{2+o}`: preprocessing/space itself is bounded by `B^{2+o}`.
  If one abandons the cube-root total, the known `j`-sum tradeoffs above are
  the full-cost frontier and still do not reach rho for fixed `m=6`.

### 4.3 What adaptivity changes in table scanning (distributional only)

For a fixed stored table of `j`-sums `T_j` (say `3`-sums for `3+3` MITM),
an adaptive query scans entries `t in T_j` and tests membership of `T-t` in the
complement table. On a reachable target the first hit arrives after roughly
`|T_j|/(expected witnesses)`; on an unreachable target and for worst-case
targets every entry is scanned. Under the random-target/random-order model the
expected scan count is `~n/B^j` including failed targets, giving the
`B^j + n/B^{j-1}` accounting in §4.2. This is an expected-time improvement for
saturating `m=6` instances, already accounted for in the workspace; it does not
change worst-case query complexity, does not shorten the `M`/`B` membership
loop in Theorem 4, and does not change the best fixed-`m=6` exponent `6/11`
when `B` is re-optimized. Adaptive choice of table entries or early stopping
cannot beat the conditional lower bounds because those apply to every
algorithm, adaptive or not.

### 4.4 Other conditional bounds and relation-respecting caveats

* **6SUM barrier:** a single target 6-decomposition over `A` is a 6SUM
  instance. The standard conjecture gives `Omega(B^{3-o})` time with
  `o(B^3)` preprocessing (including table time), hence per-target
  `C >= B^{3-o}` whenever `P_b = o(B^3)`. At the cube-root budget
  `P_b <= B^{2+o}=o(B^3)`, so `C >= B^{3-o} = n^{1/2-o}` for `m=6`; this is
  weaker than the linear-space membership-query `B^{4-o}` but independent of
  the indexing conjecture.
* **5SUM/3SUM-indexing:** `m=5` with `P_b=O(B^2)=o(B^3)` has the 5SUM generic
  barrier `Omega(B^{3-o})`, matching the linear-space indexing bound in the
  table above.
* **kSUM-indexing tradeoffs (Dinur–Golovnev / Fiat–Naor):** for general list
  size `M`, space `S` and query time `T` tradeoffs are upper bounds (e.g.
  `S=M^{k-0.5-delta}, T=M^delta` for `k`-sum indexing on lists, preprocessing
  time `~M^{k-1}`). They do not give lower bounds; the workspace full-cost
  accounting (`SUM_INDEXING_TRADEOFFS_TOY.md`) plugs them in at our `M=B^2`,
  counts preprocessing time, and finds best total exponents `0.5455..0.75`,
  all `>rho=1/2`; none gives `n^{1/3}`. Adaptivity in the query does not
  improve these because the bounds are full-cost and the membership loop count
  is unchanged.
* **Average-case multi-target:** the `m=6` total `B^4` lower bound from
  `B * B^{3-o}` requires per-target queries on `B` independent targets (or an
  average-case direct sum); the deterministic single-instance 6SUM conjecture
  alone gives `Omega(B^{3-o})` for one target. Early-stop reduces expected
  total to `n^{3/5}` at optimized `b`; the average-case multi-target lower bound
  is not proved (`FORMAL_RELATION_INDEPENDENCE.md` §4). This is a conditional
  caveat, not an opening to `n^{1/3}`.
* **Adaptive recycling / factor-base growth:** already tested and negative in
  `RECYCLING_HYPERGRAPH_TOY.md`; adaptive promotion costs more than non-adaptive
  recycling at fixed `F0`. Those are algorithmic experiments, not lower bounds;
  they give no mechanism to bypass the query-model bounds here.

---

## 5. Comparison with fixed certificates and answer to the adaptivity question

### 5.1 Summary table

Status codes: **U** = unconditional theorem in the stated query/space model;
**C** = conditional on 6SUM/3SUM-indexing (or stated special-list assumption);
**R** = rank/representation statement in the stated dense basis.

| Method / model | Object counted | Lower bound | At `B=n^{1/6}` (`m=5` / `m=6`) | Status |
|---|---|---|---|---|
| Fixed unit/Nullstellensatz certificate (`INCONSISTENCY_CERTIFICATES_OPTION.md`) | dense coefficients of `U_T`/Macaulay columns | `Theta(B^m)` typical support; degree `O_m(B)` | `B^5=n^{5/6}` / `B^6=n` | U for degree/dimension; R for dense support |
| M1 point queries on grid | # grid evaluations | `Theta(B^m)` deterministic & randomized | `B^5` / `B^6` | U in oracle model |
| M2 degree-`D` target polynomial zero tests | #queries × degree | depth `>= K_eff/D`; path degree `>= K_eff`; randomized `Omega(K_eff/D)` | `K_eff~B^5` / `B^6` | U in query model |
| M3 free box/subset oracle | #box queries | decision 1; witness search `Theta(m log B)` | `O(1)` decision; `Theta(log B)` search | U in free-oracle model; implementation not free |
| M4 pair-sum membership queries | #membership queries | `M=Theta(B^2)` (`m=6`); `B` (`m=5`) worst-case, randomized `1-delta` factor | `B` / `B^2` queries before per-query cost | U in abstract oracle model |
| M4 + linear-space 2SUM-indexing DS | query time × queries | per-target `B*M^{1-o}=B^{3-o}` (`m=5`); `M*M^{1-o}=M^{2-o}=B^{4-o}` (`m=6` membership-query model) | `n^{1/2-o}` / `n^{2/3-o}` | C (3SUM-indexing at linear space) |
| Standard 6SUM barrier | one instance/target | `Omega(B^{3-o})` with `o(B^3)` preproc | `m=6: n^{1/2-o}` | C |
| 3+3 MITM / `j`-sum tables | time+space full-cost | best fixed-`m=6` `6/11`; at fixed `B=n^{1/6}` `n^{3/5}` early-stop, `n^{2/3}` full scan | `>rho=n^{1/2}` | U accounting + C barriers |
| Full table `C+C` | space/time | `Omega(B^4)` preproc; still `B^2` lookups per target | `n^{2/3}+` | U accounting |
| kSUM-indexing tradeoffs on `C` | full-cost `P+BQ` | best parsed exponent `0.5455..0.75` | `>rho` | C/accounting, no `n^{1/3}` |

### 5.2 Direct answers

1. **Can adaptivity beat the fixed-set dense `B^m` lower bound?**
   No in the query models that expose at most bounded information per query:
   M1 is exactly `Theta(B^m)`; M2 satisfies `(number of queries) x (degree) >=
   K_eff = Theta(B^m)` unconditionally (deterministic; randomized loses only a
   constant factor), and the block strategy attaining `ceil(K_eff/D)` queries
   necessarily evaluates polynomials of total degree `K_eff`. The dense
   standard-basis rank is `B^m`, and the target polynomial interpolant has
   degree `K_eff`. Adaptivity can choose *which* blocks/roots to test, but
   cannot reduce the total degree/information below `K_eff` unless queries have
   degree comparable to `K_eff`, in which case the query description/evaluation
   itself carries the `K_eff` cost. In M3 a free arbitrary-box oracle *does*
   trivialize the decision and reduces witness search to `m log B` queries, but
   this is a change of query model, not an algorithm: the oracle's answers are
   precisely the bounded-decomposition decisions we lack. Implementing that
   oracle for arbitrary subsets with bounded space/preprocessing would require
   solving the underlying decomposition problem; fixed-`S` unit certificates do
   not provide it.

2. **Do 3SUM-indexing / KSUM conditional barriers still apply?**
   Yes. In the pair-sum membership-query model M4, adaptivity cannot reduce
   the worst-case query count below `Omega(M)` (`m=6`) or `Omega(B)` (`m=5`)
   (Theorem 4); at linear space in `C` the 3SUM-indexing conjecture gives
   per-query `Omega(M^{1-o})`, yielding conditional per-target
   `Omega(B^{3-o})` (`m=5`) and `Omega(B^{4-o})` (`m=6`, membership-query
   model). Independently, the standard 6SUM conjecture gives `Omega(B^{3-o})`
   per target whenever preprocessing is `o(B^3)`, and the full-table accounting
   gives best fixed-`m=6` exponent `6/11 > rho`. Adaptive early-stopping only
   improves expected scans on reachable/saturating instances, not worst-case
   query complexity or the conditional lower bounds. No combination reaches the
   cube-root recovery budget `C_rec <= B^{1+o}` (`m=5/6`) or the `m=5` rejection
   budget `C_rej <= B^{o}`.

3. **Precise degrees of freedom.**
   The lower-bound statements depend on four independent parameters:
   * **Factor base/arity:** `B=n^beta`, arity `m`, split `j` (e.g. `3+3` vs
     `2+3`), and whether preprocessing is restricted to `O(B^2)` space or may
     build a `B^j` table. At cube-root `beta=1/6`, `m=6`; admissible total
     preprocessing is `B^{2+o}`, ruling out `B^3` MITM tables within total
     `n^{1/3}`.
   * **Query primitive:** point evaluation (M1: `Theta(B^m)`), degree-`D` target
     polynomial/rational zero test (M2: `K_eff/D` queries, `K_eff` path degree),
     free box query (M3: 1 decision query, `m log B` search), pair-sum
     membership (M4: `M` queries at query cost `t`).
   * **Space/preprocessing:** linear-space indexing (`S_idx=M^{1+o}`,
     conditional `t=M^{1-o}`); superlinear `S_idx` allows precomputed tables
     (`C+C` at `S=M^2`, still `M` queries, preproc `B^4`); `j`-sum tables at
     `S=B^j` with early-stop are governed by full-cost accounting and 6SUM.
   * **Expected vs worst-case adaptation:** random-order early stopping changes
     expected scans (`n/B^j`) but not worst-case depth or oracle query count;
     adaptivity cannot change the `K_eff/D` product in M2 or the `Omega(M)`
     membership-loop bound in M4.

4. **What would refute these negative conclusions (and would be a genuine
   breakthrough).** (i) A structured decision-tree query model in which a
   degree-`o(K_eff)` query can decide `DEC_S` using compactly generated,
   `B^{o}`-cost coefficients (which would circumvent the degree-`K_eff` lower
   bound by changing the cost model, e.g. fast multipoint evaluation of a
   succinct interpolant—no such succinct interpolant for generic `R_S` is
   known; a compact circuit for `H_T` already exists but does not decide the
   grid zero predicate). (ii) An implementation of the arbitrary-box decision
   oracle M3 with preprocessing `O(B^{2+o})` and per-query cost
   `B^{o}`/`B^{1+o}`, which would self-reduce to a sub-`B^3` recovery and
   sub-`B^4` total for `B` relations (contradicting 6SUM/3SUM-indexing
   conditions and the frontier accounting). (iii) A linear-space 2SUM-indexing
   data structure for list `C` with query `o(M)` and preprocessing `o(B^3)`
   (refuting the 3SUM-indexing conjecture), or a sub-`B^3` single-target 6SUM
   algorithm with `o(B^3)` preprocessing (refuting 6SUM). Any such object must
   be exhibited explicitly; adaptivity alone, extra random bits, or changing
   between polynomial/rational/box formulations does not supply it.

---

## 6. Tiny exact check

`ALGEBRAIC_DECISION_TREES_check.py` (stdlib only, exact arithmetic mod `p`,
runtime ~1 s) verifies the finite-scale statements and the `D=K_eff` tradeoff
table on the T101 toy (`p=101, a=59, b=6, n=107`), `m=2, B=4`:

* Enumerates the 53 valid x-targets, evaluates `S_3(x_1,x_2,T)` on the `16`-point
  grid, and agrees with signed group-sum reachability: `K=13`, `K_eff=13`
  (all 13 reachable targets have 1–4 grid zeros; the `m!=2` permutation orbit
  is visible).
* Builds the block-cover polynomials for degrees `D=1,2,3,4,8,16` and confirms
  the lower bound `ceil(K_eff/D)` equals the constructed depth
  (`13,7,5,4,2,1`) and that each block polynomial's root set inside `D` is
  exactly its block.
* Verifies the tensor Vandermonde evaluation matrix for `B=3, m=3` (`27x27`)
  has full rank `27` over `F_101` (dense-basis full dimension).
* Confirms the box-search information bound `2^h >= G` and coordinate binary
  search depths for `(B,m)=(4,2),(3,3),(5,2)`.
* Confirms on a small pair-sum membership toy (`|A|=4`, `M=|C|=10`,
  `|C+C|=35` over `Z_1000003`) that an unreachable target has all `10/10`
  pair-generation memberships absent, and flipping one unqueried membership
  answer makes a target reachable—the single-coordinate adversary of Theorem 4.

The toy is illustrative only (tiny `m`, dense finite regime, not `m=5/6`, not a
DLP/ECDLP pipeline, no asymptotic constant claim).

---

## 7. Assumptions, scope, and status table

**Assumptions.** Prime field `F_p`, prime-order `E(F_p)` of order `n` with
`p asymp n`, cofactor `1`, generic ordinary curve; factor base `S` of `B`
distinct x-coordinates of actual `F_p` points; target `T` a valid x-coordinate
in `D`; `F_T=S_{m+1}(...,T)` evaluated mod `p`; occupancy constants as in
`INCONSISTENCY_CERTIFICATES_OPTION.md` §1 (heuristic for `K=Theta(min(n,c_m
B^m))`; the decision-tree theorems are in terms of actual `K_eff`). M2 queries
are nonzero univariate polynomials/rationals of bounded numerator degree over
`F_p`; M3 is a free oracle; M4 is an abstract membership oracle or a
`2SUM`-indexing data structure with stated space. Conditional results invoke
the standard 6SUM and linear-space 3SUM-indexing conjectures as recorded in
`SUM_INDEXING_TRADEOFFS_TOY.md` and `FORMAL_RELATION_INDEPENDENCE.md`; they are
not proved unconditionally and do not claim to settle those conjectures.

**Exact obstacles (recap).**

1. **Oracle/query models are not arithmetic-circuit lower bounds.** M1/M2
   bounds hold for query access; compact algebraic representations (`O(N)`
   circuits for `H_T`, product trees, etc.) are not excluded by them. The
   relevant open problem remains a structured sub-`N^2`/sub-`B^3` zero-on-grid
   decision algorithm, exactly as in `FORMAL_RELATION_INDEPENDENCE.md` §3–5.
2. **M3 free-box oracle trivializes decision.** Its `O(m log B)` witness search
   is not an algorithm; it assumes the oracle. Charging for the oracle returns
   to M1/M2/M4 or to the open decomposition problem.
3. **M4 structured realizability.** The abstract `P union {point}` adversary
   proves query-count lower bounds; obtaining `B^{4-o}` (`m=6`) at linear space
   uses the stronger membership-query/3SUM-indexing model. Special-list 6SUM
   gives only `B^{3-o}` without that model; both remain above the cube-root
   budget by powers of `B`.
4. **Adaptive early-stop is distributional.** It reduces expected table scans
   for reachable/saturating targets (`n/B^j`) but not worst-case depth; fixed
   `m=6` best remains `6/11 > rho`.
5. **No ECDLP algorithm claim.** Nothing here constructs a sub-`B^3` oracle,
   a compact target interpolant, or a fast unit/zero test; the frontier verdict
   of `RESEARCH_FRONTIER_STATUS_20261215.md` is unchanged. The required budgets
   `C_rec <= B^{1+o}` (`m=5/6`) and `C_rej <= B^{o}` (`m=5`) remain unmet.

**Bottom line.** Adaptivity is not a free resource: it trades query count for
query degree (M2), requires specifying an oracle's implementation cost (M3), or
leaves the worst-case membership-query count unchanged (M4). In bounded-space
regimes the 3SUM-indexing/6SUM conditional barriers and the fixed-certificate
`Theta(B^m)` dense-dimension obstruction both survive; no adaptive decomposition
query model yields a sub-`B^3`/sub-`B^m` mechanism, and no `O(n^{1/3})` ECDLP
algorithm is claimed or implied.

## Audit note (`ALGEBRAIC_DECISION_TREES_AUDIT.md`)

Qualitative no-go and M2 core sound; check reruns ~0.34s matching output; no
ECDLP algorithm claim. Corrections:
- Randomized error constants: M1/M4 (1-delta)G/(1-delta)M valid only for
  one-sided error; two-sided bounded error gives (1-2delta) (M2 already correct).
- M1 realizability gap: coordinate-flip adversary not realizable by actual
  target F_T; realizable targets valid bound K_{<=s}/2^{m-1} (or M2 at
  D=2^{m-1}); Theta(B^m) survives only with occupancy heuristic, not exact G
  unconditionally.
- K_eff=Theta(B^m) heuristic; only O_m(B^m) unconditional. Occupancy parameter
  off by factor2 (bins |D|~n/2; m6 K/D~0.0850 not 0.0434).
- Fixed B=n^{1/6} early-stop 3+3 costs n^{2/3}, not n^{3/5}; n^{3/5} requires
  re-optimizing B=n^{1/5}.
- M3 exact ceil(log2 G) for arbitrary-subset queries; product-box coordinate
  search gives m ceil(log2 B) (6 vs5 for (3,3),(5,2), as check shows).
- M4 needs unreachable target (heuristic m6); "free computation" must exclude
  computing C+C; additive sign/x-orbit formulation implicit.
- Conditional scope: 6SUM/5SUM/indexing bounds applied to special structured
  lists (A,C=A+A) need special-list/random-instance conjecture forms.
- Minor: rational poles, D symbol clash, "any exact path" wording, ordered-
  comparison Omega(log K_eff) overclaim, ~B^3 failure-factor slips, §6 pair-sum
  toy text overstates what check verifies (never constructs flipped P').
