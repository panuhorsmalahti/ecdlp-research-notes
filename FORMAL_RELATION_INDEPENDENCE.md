# Formal relation independence and split pair-sum norm obstructions

**Companion check:** `FORMAL_RELATION_INDEPENDENCE_check.py` · output
`FORMAL_RELATION_INDEPENDENCE_output.txt` (stdlib only, <1 s, exact arithmetic;
no existing files modified).

**Scope.** This note formalizes (i) when additive-closure, permutation,
translation, symmetry and Frobenius/norm constructions can produce only formal
identities or gauge rows, and (ii) model-specific representation-size
obstructions for the `m=6` split pair-sum norm objects. It is a negative/method
note, not an ECDLP algorithm claim. Evidence is drawn from the repository log
(`RESEARCH_LOG.md` §15, §25, §30, §32–36, §38, §50),
`APS_ADDITIVE_CLOSURE_L3_TOY.md`, `RECYCLING_HYPERGRAPH_TOY.md`,
`INCIDENCE_GEOMETRY_TOY.md`, `SPLIT_ALGEBRA_NORM_M6_TOY.md`,
`STRUCTURED_NORM_ALGORITHMS.md`, `STRUCTURED_NORM_QUERY_TOY.md`,
`WEDGE_MULTIPOINT_ALGORITHMS.md`, `SUM_INDEXING_TRADEOFFS_TOY.md`,
`BATCHED_RELATION_DISCOVERY_TOY.md`, `SYMMETRIZED_SEMAEV_AUDIT.md`, and
`RESEARCH_FRONTIER_STATUS_20261215.md`.

## 0. Verdict and status labels

- **Proved (unconditional linear algebra).** For a labeled additive closure of
  `a` seeds in a prime-order group there is a filtration
  `W ⊆ K ⊆ R` of coefficient spaces with `dim W = s-a`, `dim K = s-2`,
  `dim R = s-1` (generic label rank 2), where `W` is the universal
  construction-alias space and `K` the label-gauge space. The **informative
  quotient** `R/K` has dimension **1**; every row outside `K` recovers `α`
  directly, and every linear combination of rows in `W` or `K` carries zero
  information about `α`. Permutations, translations, symmetric-Semaev
  coordinates, Frobenius and norm/resultant rearrangements preserve this
  quotient and cannot create an informative direction.
- **Proved (representation size, dense model).** For the split pair-sum norm,
  exact `H_T` in reduced `A⊗A` has `N^2` coordinates (`N=B^2`); for a
  non-reachable target every coordinate is nonzero. Its dense bivariate
  polynomial box has `(4N+1)^2 = Θ(N^2)` entries; the scalar univariate norm
  has degree `≤4N^2`; the wedge-compressed ternary form `P_T` has ambient
  monomial dimension `C(2N+2,2)=2N^2+3N+1=Θ(N^2)`. Any dense-materialization
  model therefore pays `Ω(N^2)=Ω(B^4)` storage/output.
- **Important model exception.** `H_T` and `P_T` have **O(N)-size arithmetic
  circuits** (product of `N` constant-size factors / rank-2 quadratics), and a
  scalar zero certificate has `O(1)` size. The `Ω(N^2)` bound is **only** for
  dense coefficient/CRT representation, not for circuits or arbitrary
  algorithms. The real unproved bottleneck is the `N^2`-point grid zero test,
  not the existence of a compact representation of `H_T`.
- **Conditional (standard conjectures).** At `O(N)=O(B^2)` space, per-target
  query `o(B^3)` would refute 6SUM (`Ω(B^{3-o(1)})`); the factorized
  `~2N` 2SUM-membership-query route is blocked by the linear-space
  3SUM-Indexing conjecture (`Ω(N^{1-o(1)})` per query, hence `Ω(N^{2-o(1)})`
  per target). No tested route beats rho or reaches the cube-root budget.
- **Heuristic / observed.** Random-set witness sparsity (`O(1)` witness pairs
  among `N^2` grid pairs) yields `Ω(N^2)` random-sampling queries for constant
  confidence; additive structure of `C=V+V` saves only a constant factor `~3`
  in distinct pair sums. Repository toys match these models; they are not
  proofs about all algorithms.

---

## 1. Definitions: relations, formal identities, quotient rank

Let `E(F_p)` be cyclic of prime order `n`, `G` a generator, `Q=[α]G`, and let
`X` be a finite set of point symbols with actual points `P_x∈E(F_p)`.
All linear algebra is over `F_n=Z/nZ` (a field since `n` is prime). Write
`e_x` for the standard basis of `F_n^X`.

### 1.1 Actual relation module

The point-evaluation map is
```
φ_X : F_n^X → E(F_p),        φ_X(e_x) = P_x.
```
The **relation module** is `R_X = ker φ_X`. If `X` contains a generator (e.g.
`G`, or any nonzero point since `n` is prime), `φ_X` is surjective and
```
dim R_X = s - 1,   s = |X|.
```
If `X = F ∪ {G,Q}` and `λ_x = log_G P_x ∈ F_n` (so `λ_G=1`, `λ_Q=α`), then
`R_X = {c ∈ F_n^X : c·λ = 0}`. Any `c ∈ R_X` with `c_Q ≠ 0` recovers `α`
once the other coordinates of `λ` (or enough linear equations among them) are
known.

### 1.2 Labeled construction presentation: `W ⊆ K ⊆ R`

Consider a construction from `a` seed points `R_1,...,R_a` (seeds may be in
`X`, or are adjoined). Each point `x∈X` has a **construction vector**
`t_x ∈ F_n^a` such that
```
P_x = Σ_{i=1}^a t_{x,i} R_i  in E(F_p).
```
Define
```
T : F_n^X → F_n^a,    T(e_x) = t_x.
```
Assume the seeds are among `X` or otherwise `T` is surjective (`rank T = a`).
Define the **universal construction-alias space**
```
W = ker T,   dim W = s - a.
```
Every `c ∈ W` satisfies `Σ_x c_x t_x = 0`, so `Σ_x c_x P_x = O` for **every**
specialization of the seed points: it is a formal identity in the free abelian
group/presentation, not a fact about the particular curve.

Give each seed a label `ℓ(R_i) = (u_i,v_i)∈F_n^2` representing the formal
statement `R_i = [u_i]G + [v_i]Q`, with seed-label matrix
`M : F_n^a → F_n^2`, `M e_i = (u_i,v_i)`. The induced label of `x` is
```
L(e_x) = (a_x,b_x) = M t_x = Σ_i t_{x,i}(u_i,v_i),
```
so `P_x = [a_x + b_x α]G` and `L = M T`. Define the label-gauge space
```
K = ker L = {c : c·a = 0 and c·b = 0}.
```
If `rank M = r` (generically `r=2` when labels span both `G` and `Q`
directions) and `T` is surjective, then
```
W ⊆ K,     K/W ≅ ker M,     dim K = s - r.
```
The true log vector is `λ = a + α b`. For every `c∈K`, `c·a=c·b=0`, hence
`c·λ=0`, so `K ⊆ R_X`. Therefore:
```
W ⊆ K ⊆ R_X,     dim W = s-a,  dim K = s-r,  dim R_X = s-1.
```
For `r=2`, `dim K = s-2`, `dim W = s-a`, and `dim K/W = a-2`.

### 1.3 Formal identity, gauge, new/informative relation

- **Formal construction identity:** a row in `W=ker T`. It is a universal
  identity of the seed-addition presentation; it has `L(c)=(0,0)`.
- **Gauge identity:** a row in `K=ker L`. It is a pure linear dependence among
  the chosen labels (`B=0`), hence cannot contain `α`. `W` consists of those
  gauge identities inherited from construction; `K/W` are additional linear
  dependences among the seed labels themselves.
- **Informative (α-revealing) relation:** any `c∈R_X\K`. Its label is
  `L(c)=(A,B)` with `B≠0` (because `A+αB=0`; if `B=0` then `A=0`, so
  `c∈K`), and
  ```
  α = -A/B mod n.
  ```
- **Quotient rank / formal independence.** For any row set `S⊆R_X`, define
  ```
  ν_W(S) = dim((span S + W)/W) = rank(S+W) - rank(W)
         = rank(S) - rank(S∩W),              [construction-new rank]
  ν_K(S) = dim((span S + K)/K) = rank(S+K) - rank(K) ≤ 1.
                                                  [α-informative rank]
  ```
  Rows differing by an element of `W` (or of `K` for α-information) are
  **formally dependent**; adding rows in `span S + W` (resp. `span S + K`)
  cannot increase the corresponding quotient rank. A construction produces
  **only formal identities** iff every output row lies in `W` (or, for
  α-purposes, in `K`), equivalently `ν_K(S)=0`.

**Theorem 1 (labeled filtration; proved above).** Under `rank T=a`,
`rank M=r`, and `T` surjective:
1. `W⊆K⊆R_X` with the dimensions above; `R_X/K` is 1-dimensional when
   `r=2` and `α` is defined (`L(R_X)` is the line `A+αB=0`, nonzero because
   `dim R_X = dim K+1`).
2. Every `c∈R_X\K` yields `L(c)=(A,B)` with `B≠0` and `α=-A/B`; every
   `c∈K` has `L(c)=0` and yields no `α` information.
3. Consequently, although the full relation space has dimension `s-1`,
   the number of **independent informative directions** after quotienting
   gauge is at most 1; `s-a` dimensions are construction aliases and `a-2`
   further dimensions are pure label dependences.

**Toy verification** (`FORMAL_RELATION_INDEPENDENCE_output.txt`, check [1]:
`n=101, α=37, a=3`, depth-2 closure, `s=9`):
```
dim(W)=6, dim(K)=7, dim(R)=8; 6 construction rows have rank 6 = dim W;
W⊆K⊆R verified; 18 signed triples: 6 alias, 0 gauge-only, 12 informative;
all 12 recover α=37 from -A/B.
```
This is a tiny exact instance of the theorem, not evidence about large
prime-field curves. In `aps_additive_closure_l3_toy.py` the analogous `|F|=s`
has `alias_dim = s-6` on all five fixtures (`a=6` seeds), matching
`dim W=s-a`; at T20 (`s=83`, `n=550657`) 147/147 signed triples are in the
alias/gauge side and 0 are informative.

**Limitation (label-consistency vs `ker T`).** The absence toy decides alias
membership by label equality `(u_x+u_y,v_x+v_y)≡(u_z,v_z) mod n`, not by
`t_z=t_x+t_y` in `F_n^a`. A label-consistent addition row satisfies `L(c)=0`
and, because the point sum is verified, lies in `K`; it need not lie in `W`
if `M` has kernel. Such a row is still non-informative (`B=0`). A
label-**in**consistent addition has `L(c)≠0` and therefore `B≠0` and recovers
`α`. Thus filtering by labels can only put extra pure-label rows into the
"alias" side; it cannot manufacture false `α` recovery.

---

## 2. Catalogue: which closures produce only formal/gauge rows

### 2.1 Linear combinations and additive closure

**Corollary 1a (linear closure).** `W` and `K` are vector subspaces of
`F_n^X`. Any linear combination of rows in `W` lies in `W`; any linear
combination of rows in `K` lies in `K`. If a construction outputs only
`F_n`-linear combinations, differences, or integer multiples of existing
rows, its row span is unchanged and `ν_W=ν_K=0`.

**Corollary 1b (seed additive closure).** Let `F` be the closure of `a` seeds
under addition of depth `≤d` (the toy uses `F=A∪(A+A)∪(A+A+A)`), with every
point carrying its sum-of-seeds vector `t_x∈F_n^a`. If the local
pair-addition rows `e_z-e_x-e_y` for `z=x+y` with `t_z=t_x+t_y` are included,
then for tree-generated closure they span exactly `W=ker T` (induction on the
construction tree). Hence all construction-alias relations lie in `W` and
reveal nothing about `α`. This is exactly what check [1] verifies at depth 2
(6 pair rows span 6-dimensional `W`).

For depth `d` the number of nonidentity points is at most
`Σ_{j=1}^d C(a+j-1,j)` (positive sums with repetitions, excluding O).
A signed-triple collision outside `W` must satisfy an actual group equation
not implied by the formal seed sums. In a random cyclic-group heuristic where
the closure is a pseudorandom `s`-subset aside from its `O(a^{O(1)})` formal
triples, the expected number of non-formal triple collisions is
`≈ s^3/n`, while formal alias triples number `O(a^{O(1)})`; hence one needs
`s^3/n ≳ 1`, i.e. `s≈n^{1/3}`, seeds `a=s^{1/3}≈n^{1/9}`, and a pair table
of size `s^2≈n^{2/3}`. **This threshold is a random-group heuristic**, not a
theorem for arbitrary structured closures; it matches T20's 0 non-alias
triples at `s=83, n=5.5·10^5` and small-fixture non-alias appearance, and the
documented `n^{2/3}` cost in `APS_ADDITIVE_CLOSURE_L3_TOY.md` §Interpretation.

### 2.2 Permutations, ordered Semaev tuples, and symmetrization

**Theorem 2 (permutation quotient; proved).** Let `H ≤ S_m` act on ordered
`m`-tuples of factor-base indices, and let `Y` be a set of squarefree
solutions invariant under `H` (e.g., distinct-x `m`-subsets with ordered
coordinates). Define the additive row map
```
π : Y → F_n^B,    π(i_1,...,i_m) = e_{i_1}+...+e_{i_m}.
```
Then:
1. `π` is constant on every `H`-orbit. Therefore
   `rank{π(y):y∈Y} = rank{π(orbit representatives)} ≤ #(Y/H)`.
   The `|Y|-#(Y/H)` within-orbit directions lie in the kernel of the
   permutation quotient and contribute zero extra row rank.
2. For `H=S_m` and squarefree tuples, every orbit has size `m!`; the rows of
   all ordered solutions are repetitions of the `C(B,m)` unordered-subset
   rows. Symmetrizing to elementary symmetric variables `e_1,...,e_m`
   replaces `F_n[x_1,...,x_m]` by its invariant ring
   `F_n[x]^{S_m}=F_n[e_1,...,e_m]` (for `p∤m!`, the Reynolds decomposition is
   exact). The map is a bijective change of coordinates on invariant
   functions (Newton identities); it removes exactly permutation multiplicity
   `≤m!` on distinct-x solutions and loses the non-invariant differences. It
   cannot create or destroy an `α`-informative relation direction.
3. If repeated-x tuples are excluded (as in the prime-field elementary-
   symmetric remainder encoding of `SYMMETRIZED_SEMAEV_AUDIT.md`), the
   symmetrized system is exact on **distinct-x** subsets only; it is not a
   complete multiset solver (the audit's repeated-x-only witness gives
   `sym unit=True`, direct `qdim=1`). Remainder degrees `B-m+1` are additive
   and dense terms grow roughly cubically in `B`; the toy `m=3,B≤5` F4 win is
   a representation/ordering/repeat effect, not an exponent gain.

**Toy check [2]:** `B=5, m=3, p=101`: `60=3!·10` ordered tuples give a matrix
of rank `5`, identical to the rank `5` of the `10` unordered subset rows; the
invariant/orbit dimension is `10`. The extra `50` ordered rows add zero rank.

**Corollary 2a (symmetric Semaev polynomial identities).** Swapping variables
in `S3`/`S4`/`S_{m+1}` is an algebraic symmetry of the defining ideal;
permuting the `x_i` leaves the factor-base coefficient vector `π` unchanged.
Symmetrization therefore cannot turn a formal/gauge row into an informative
one; it only quotient-coordinates by `S_m` and changes solver degree/size by
at most the constant `m!` factor on distinct-x solutions.

### 2.3 Translations and known-point operations

Consider a presentation augmented by translating points by known group
elements `H=[h]G` (with known label `(h,0)`), or shifting the target
`Q↦Q+[h]G` (which is `α↦α+h`).

**Translation lemma (proved for the stated operations).**
1. If `H` is adjoined with label `(h,0)`, every translation edge
   `P+H` produces the identity `e_{P+H}-e_P-e_H`, whose `T`-image is
   `t_{P+H}-t_P-t_H=0` when `t_{P+H}=t_P+t_H`; it lies in `W`. Adjoining
   translated copies of a closure therefore adds only formal translation
   rows for those edges (`P+H` is a new closure point with its own `t`).
2. **Homogeneous** coefficient vectors (`Σ_x c_x=0`) are invariant under
   translating all point columns by the same `H`: `Σ c_x(P_x+H)=Σ c_xP_x`.
   Translation of the entire factor base/target does not change relation
   coefficients or `B`.
3. Replacing `Q` by `Q'=Q+[h]G` relabels `(u,v)↦(u-vh,v)` keeping the
   `Q`-coefficient `B` (and hence informative vs gauge status) unchanged;
   it is an affine relabeling, not a new relation source.
4. A known scalar endomorphism `[k]` (CM/GLV) maps relation modules by a
   linear isomorphism when applied uniformly; it can fold unknowns by a
   constant factor (orbit count `r`, e.g. `3` for `j=0` GLV) but does not
   change the quotient dimension or exponents (repository §37, §57).

Caveat: translating only a subset of points or adding arbitrary structured
target sequences `Q+jG` is not by itself a formal-identity theorem; it just
changes columns/targets. The batching experiments found no amortization
empirically (§25.1); formal translation invariance only says the homogeneous
relation rows and label `B`-status are preserved under a uniform shift.

### 2.4 Semaev polynomial identities and resultant/wedge/root reformulations

Write
```
v(X,Y) = (A,B,C),
A=(X-Y)^2,  B=-2[(X+Y)(XY+a)+2b],  C=(XY-a)^2-4b(X+Y),
S3(X,Y,U) = A U^2 + B U + C.
```
`S3` is symmetric in `X,Y,Z` and quadratic in each variable; `v(X,Y)=v(Y,X)`.

**Theorem 3 (exact Semaev identities; polynomial identities over the curve
ring).**
1. `S4(a,b,c,T) = Res_U(S3(a,b,U), S3(c,T,U)) = Q(v(a,b)∧v(c,T))`, where
   `Q(W20,W21,W10)=W20^2-W21 W10`, and the wedge coordinates are the
   `2×2` minors
   `W20=AC'-CA'`, `W21=AB'-BA'`, `W10=BC'-CB'`. Check [3] verifies equality
   of the `4×4` Sylvester determinant and `Q` at 8 deterministic points of
   T101.
2. Consequently `S4(a,b,c,T)=0` iff the two quadratics share a root `U` over
   `\bar F_p`, which (on valid curve x-coordinates) is exactly the signed
   four-point relation among the x-orbits `a,b,c,T` in the group (signs are
   absorbed in the `±` x-orbit convention). All three descriptions
   (`S4` resultant, wedge quadratic, root-sharing) have the same zero set on
   the factor-base grid `C×C×C`.
3. Define
   ```
   H_T(Y1,Y2) = ∏_{α:R2(α)=0} S4(Y1,Y2,α,T)
              = P_T(v(Y1,Y2)),
   P_T(W)     = ∏_{c∈C} Q(W∧v(c,T)).
   ```
   Then `P_T` is a homogeneous ternary form of degree `2N` in `W=(W20,W21,W10)`
   (with `N=B^2`), and `H_T=P_T∘v` is a bivariate polynomial of bidegree
   `≤(4N,4N)`. Check [5] gives the dense ambient dimensions
   `(4N+1)^2` vs `C(2N+2,2)` overall ratios `6.42..7.69` (asymptotically
   `~8`, i.e. only a constant compression).
4. Root-intersection reformulation: with
   `R_T(U)=∏_{c∈C}S3(c,T,U)` and `R_C(U)=∏_{a,b∈C}S3(a,b,U)`,
   `T` is 6-decomposable iff `gcd(R_T,R_C mod R_T)≠1`. This is an equivalent
   factorization of the same zero predicate, not a new relation.

**Consequence (formal-algebraic closure).** Changing between `S4`,
`Q(v∧v)`, `P_T`, the factored product, and the GCD/root-intersection test is
an equality/equivalence in the same coordinate ring. It preserves the set of
reachable targets and the relation rows extracted; it can change dense
representation constants (wedge `~8×`, symmetry `2×`) but cannot create a
relation outside `R_X` or `K`. In the repository, every exact reformulation
was calibrated against brute signed-sum reachability; the only negative
findings are representation/cost growth, not missing relations.

**Batched eliminant remark (representation obstruction, dense model).**
For `m` summands the symbolic target eliminant `g(T)` has degree at most
`min(n, 2^{m-1}B^m)` (ordered tuples and signs). At `B=n^{1/6}, m=6` the
generic degree is `Θ(n)` (upper bound `32n`); dense storage/evaluation
therefore costs `Ω(n)` coefficients, versus the `B^{2+o(1)}=n^{1/3}` total
budget. The degree `Θ(n)` statement is a generic/random-family heuristic
(non-degenerate factorization), while the upper bound is unconditional; toy
GB/blow-up evidence is in `BATCHED_RELATION_DISCOVERY_TOY.md`. Note this is
*not* an argument that no small circuit for `H_T` exists: `H_T` already has
an `O(N)` circuit, and the eliminant `g(T)` is a different object.

### 2.5 Frobenius, norms, and quotient-algebra rearrangements

Assume first that `R2` is squarefree and splits over `F_p` (the generic case;
repeated pair-sum x-coordinates are addressed below). Set
```
A = F_p[Y]/(R2) ≅ ∏_{c∈C} F_p,     dim A = N,
A⊗A ≅ ∏_{(a,b)∈C×C} F_p,           dim A⊗A = N^2.
```
**Theorem 4 (split Frobenius/norm identities).**
1. On `A` and `A⊗A`, Frobenius `u↦u^p` is the identity: every coordinate is
   in `F_p`. Hence `u^p-u=0` and `u^{p-1}` is the nonzero-coordinate
   indicator (0 on zero coordinates, 1 on all others). It reveals no new
   roots or relations; `x^p-x` is identically zero. Check [4] verifies on
   T101 `B=2, N=4` that `R2` has 4 distinct `F_p` roots and `(Y^j)^p=Y^j`
   mod `R2` for `j=0..3`.
2. The `A⊗A` element `H_T` is the coordinate tuple
   `(H_T(a,b))_{(a,b)∈C×C}`. Its norm is
   `Norm_{A⊗A/F_p}(H_T)=∏_{a,b∈C}H_T(a,b)`, which is zero iff some
   coordinate is zero; norm multiplicativity
   `Norm(uv)=Norm(u)Norm(v)` encodes the same coordinatewise product.
3. Any algebra automorphism from permuting tensor factors, changing the
   monic generator of `A`/`A⊗A`, or moving to the CRT basis merely permutes
   or linearly changes the `N^2` coordinates; it preserves the zero-coordinate
   predicate and the relation set. Iterated norms/resultants are recursive
   products of the same factors; they are not independent relation
   generators.
4. **Repeated roots / non-squarefree `R2`.** If pair-sum x-coordinates
   collide, `R2` has repeated roots and `A` is not reduced; Frobenius is not
   the identity modulo `(Y-c)^e`. Pass to `A_red=F_p[Y]/rad(R2)` with
   `M≤N` distinct roots: the zero predicate depends only on the support, the
   coordinate count is `M^2≤N^2` (smaller, not larger), and the same
   norm/zero-coordinate statements hold on `A_red`. Collisions from a
   collision-rich factor base therefore do not create a new mechanism and do
   not worsen the representation bound; generically `M=N`.

**Limitations.** The norm scalar `∏_{a,b}H_T(a,b)` is `O(1)` in size, so
`Frobenius/norm` gives no dense-output lower bound for the scalar itself; its
obstruction is the cost of computing the product/touching all coordinates in
the dense/resultant models below. Also, `u^{p-1}` on `A⊗A` outputs an `N^2`
coordinate 0/1 vector in the dense model; it is not a compression.

---

## 3. Representation-size lower bounds for split pair-sum norms

Notation: factor-base x-orbit set `S` has `B` elements; `N=B^2` (counting
multiplicity); `C` is the root multiset of `R2`; `M` is the number of distinct
roots (`M≤N`, `M≈N` generically); target x-coordinate is `T`.

### 3.1 Exact degree and dense-dimension theorem

**Theorem 5 (dense representation sizes; proved under generic squarefree
`R2`, with distinct roots replacing `N` by `M`).**
1. `R2(Y)=∏_{i≤j}S3(s_i,s_j,Y)` has degree exactly
   `B·1 + C(B,2)·2 = B^2=N`: diagonal factors `S3(s,s,Y)` are linear in `Y`
   (leading coefficient `(s-s)^2=0`), off-diagonal factors are quadratic with
   nonzero leading coefficient `(s_i-s_j)^2` for distinct x-coordinates.
2. Each `S4(Y1,Y2,c,T)` has bidegree `≤(4,4)` in `(Y1,Y2)`. Therefore
   `H_T(Y1,Y2)=∏_{c∈C}S4(Y1,Y2,c,T)` has bidegree `≤(4N,4N)`. In the dense
   monomial coefficient model its coefficient box has
   `(4N+1)^2 = 16N^2+8N+1 = Θ(N^2)` entries.
3. As an element of `A⊗A` (or the reduced `A_red⊗A_red`), `H_T` has `N^2`
   (resp. `M^2`) CRT coordinates `H_T(a,b)`. For a **non-reachable** target
   `T`, no `(a,b)∈C^2` is a zero, so every one of these `M^2` coordinates is
   nonzero. Thus any algorithm in a dense-coordinate/IO model that reads or
   outputs the exact element uses `Ω(M^2)=Ω(N^2)` field elements on that
   input. For a reachable target there is at least one zero coordinate;
   generically the rest are nonzero, so the dense vector still has `M^2-Θ(1)`
   nonzero entries.
4. The scalar univariate norm
   `F_T(Y1)=Res_{Y2}(R2(Y2), H_T(Y1,Y2,T))` has degree
   `≤ deg_{Y2}(R2)·deg_{Y1}(H_T)=N·4N=4N^2=Θ(N^2)`. Its exact dense
   univariate output has up to `4N^2+1` coefficients; for generic data the
   degree is `Θ(N^2)` and coefficients are dense (repo toy slopes `3.876≈4`
   for `H_terms`; `H_T` coefficient box `(4N+1)^2`). Symbolic iterated
   resultants/norms have bidegrees `(4N,4N)` or degree `4N^2` at the first
   dense elimination stage.
5. The wedge-compressed ternary form `P_T(W)` is homogeneous of degree `2N`
   in 3 variables; the ambient monomial space has dimension
   `C(2N+2,2)=2N^2+3N+1=Θ(N^2)`, only a constant ~8× smaller than `H_T`.
   Symmetry `Y1↔Y2` halves grid points; known zeros on `C×{T}` lie off the
   query grid `C×C`; neither changes the exponent.

**Related middle-level obstruction.** For the iterated forward-sum/resultant
route, the middle level `R_3` product has degree `Θ(B^3)=Θ(N^{3/2})`
(repo `SPLIT_ALGEBRA_NORM_M6_TOY.md`, `FORWARD_SUM_POLYNOMIAL_GROWTH_TOY.md`);
at the cube-root parametrization `B=n^{1/6}`, `B^3=n^{1/2}`, already above
the `B^2=n^{1/3}` linear-algebra/total budget in the dense/table model.

### 3.2 Model D: dense polynomial/algebra materialization

**Definition (Model D).** Algorithms store exact polynomials/algebra elements
as dense coefficient vectors in the monomial, reduced-basis, or CRT basis,
and every intermediate/output coefficient vector read or written is charged.

**Corollary 5a (Model D lower bound).** Any exact algorithm in Model D that
outputs `H_T` in `A⊗A`, the bivariate norm `H_T(Y1,Y2)`, the dense univariate
norm `F_T(Y1)`, or the triangle table of `H_T`/`P_T` pays
`Ω(N^2)=Ω(B^4)` field operations/words for the output or for the largest
dense intermediate, on generic/non-reachable inputs. For the `B=n^{1/6}`
parametrization this is `Ω(n^{2/3})` per target; with `B` targets and `O(N)`
preprocessing the dense algebraic route costs `Ω(B·B^4)=Ω(B^5)=Ω(n^{5/6})`
(and with `O(N^2)` memory; the scalar-nested/GCD routes reduce memory to
`O(N)` but retain `Θ-tilde(N^2)` work, repository `WEDGE_MULTIPOINT_ALGORITHMS.md`
§1–2).

**Important limitation (Model C/circuits).** Model D is a real restriction:
`H_T` and `P_T` have `O(N)`-size arithmetic circuits (product of `N`
constant-size degree-≤4 factors, or `N` rank-2 quadratics / `2N` linear
factors over `F_{p^2}`), and evaluate at one point in `O(N)` field ops.
Therefore:
- There is **no** `Ω(N^2)` lower bound on arithmetic-circuit representation
  size; the dense `Θ(N^2)` coefficient count is a property of the expanded
  basis, not of the object's minimal description.
- The dense-size lower bound does **not** imply an operation lower bound for
  algorithms that keep the factored/circuit representation and never expand
  it. Such an algorithm only faces the **zero-on-grid decision problem**
  `∃(a,b)∈C^2 : H_T(a,b)=0`.
- Conversely, any algorithm that evaluates all grid points via the circuit
  and multipoint evaluation still takes `Θ-tilde(N^2)` field ops (the
  exact tested routes); random sampling is covered next.
- The listed `H_T` circuit does not give a compact circuit for the symbolic
  target eliminant `g(T)` (different object; degree `Θ(n)` dense), so the
  batched-eliminant obstruction is not removed by this caveat.

### 3.3 Model S: sampling / distributional lower bound

**Definition (Model S).** For a reachable target, let
```
Z_T = #{(a,b)∈C_dist^2 : H_T(a,b)=0}
```
be the number of witness pairs in the `M×M` grid (`M≈N`). Suppose an
algorithm only samples `q` independently uniform grid pairs and observes
whether each is zero (with replacement; without replacement changes only
constants).

**Lemma 6 (sampling lower bound; elementary).** The probability all `q`
samples miss the `Z_T` witnesses is `(1-Z_T/M^2)^q ≥ 1 - qZ_T/M^2`. Thus for
constant success probability `δ>0` one needs
`q = Ω(M^2/Z_T) = Ω(N^2/Z_T)` samples. If `Z_T=O(1)`, this is `Ω(N^2)`.

**Random-group / witness-sparsity heuristic (not a theorem for arbitrary
`S`).** If `C` behaves like a pseudorandom `M`-subset of the cyclic group of
order `n` and `n≈M^3` at the cube-root further `B=n^{1/6}` (`M≈B^2=n^{1/3}`),
the expected number of zero signed triples `(a,b,c)∈C^3` is
`M^3/n=Θ(1)`; hence typically `Z_T=Θ(1)` (Poisson-like) for reachable targets
and `0` for non-reachable ones. Then random sampling needs `Ω(N^2)` grid
queries per reachable target for constant confidence, and sampling cannot
certify non-reachability at all. This matches the `Theta(1/N^2)` zero-pair
density recorded in `STRUCTURED_NORM_ALGORITHMS.md` and the measured
`1..67` toy zero pairs at saturated small sizes (finite-size dense regime).
It does not rule out deterministic/structured zero-finding algorithms.

### 3.4 Model X: conditional 6SUM / 3SUM-Indexing obstructions

**6SUM barrier (conditional).** A single target decomposition over a factor
base of `B` x-orbits is the 6SUM problem: find six elements of the factor-base
list (with signs) summing to a given group element. Under the standard 6SUM
conjecture (`Ω(B^{3-o(1)})` operations for one 6SUM instance), any algorithm
with preprocessing `P=O(N)=O(B^2)` (enough to store `R2,C`) and per-target
query `Q=o(B^3)` would solve a single 6SUM instance in `P+Q=o(B^3)`, a
contradiction. Hence conditionally
```
P=O(B^2) ⇒ Q = Ω(B^{3-o(1)}) per target,
             total for B targets = Ω(B^{4-o(1)}) = n^{2/3-o(1)}.
```
The desired cube-root total `n^{1/3}=B^2` requires per-target `O(B)=O(N^{1/2})`
at linear space, far beyond the 6SUM barrier. This is conditional only for
*time*; the dense Model D bound `Ω(N^2)=Ω(B^4)` is unconditional but stronger
only within its model. With larger space/table (`B^3` 3+3 MITM table or full
`j`-sum tables), the conditional per-target bound changes; repository
accounting (`SATURATED_MITM36_CORRECTION.md`, `SUM_INDEXING_TRADEOFFS_TOY.md`)
gives fixed-`m=6` full-table exponents `3/5,4/7,5/9,6/11` (best `6/11>rho`),
still not sub-rho; the early-stop optimum at `b=1/5` is `n^{3/5}`. No such
route reaches `n^{1/3}`.

**3SUM-Indexing barrier (conditional).** Factorizing
`R2=∏_{blocks}S3(s_i,s_j,·)` and using
`S4(a,b,c,T)=0 ⇔ ∃U: S3(U,a,b)=0, S3(c,T,U)=0` reduces the per-target test
to at most `2M≈2N` membership queries `U∈C+C` (2SUM-Indexing on the list `C`
of size `M`). Under the standard linear-space 3SUM-Indexing conjecture, each
2SUM membership query costs `Ω(M^{1-o(1)})` time with `O(M^{1+o(1)})` space;
hence the per-target query costs
```
Ω(M·M^{1-o(1)}) = Ω(N^{2-o(1)}) = Ω(B^{4-o(1)}).
```
The known Fiat–Naor/Dinur–Golovnev space-time tradeoffs for kSUM-Indexing do
not beat `P+BQ=o(B^4)` in full-cost accounting for our parameters
(`SUM_INDEXING_TRADEOFFS_TOY.md` Part B: best exponents `0.5455`–`0.75`,
all `>rho=1/2`). Any `o(B^4)` total with `P≥B^2` would need `P=o(B^4)` and
`Q=o(B^3)=o(N^{3/2})`; the conditional barriers above rule out the natural
regimes.

**Combinatorial `C=V+V` constant-factor lemma (proved).** If `C=V+V` with
`|V|=B` (unordered pair sums, `|C|≈B^2/2=N`), then `C+C ⊆ 4V`, so the number
of distinct pair sums of `C` is at most the number of 4-multisets
`C(B+3,4)=Θ(B^4)`, versus `≈N^2/2=Θ(B^4)` unordered pairs of `C`. The
asymptotic ratio of this upper bound to the pair count is `1/3`; observed toy
ratios approach `0.443→1/3` (`SUM_INDEXING_TRADEOFFS_TOY.md` Part A). This is
a constant factor only (4-multiset regrouping), not a sub-`N^2` table or
query mechanism; any claim of exponent gain from `C=V+V` must overcome this
support bound and the conditional barriers above.

---

## 4. What is theorem, heuristic, conditional, or implementation failure

| Claim | Status | Evidence / caveat |
|---|---|---|
| `W⊆K⊆R_X`, `dim W=s-a`, `dim K=s-2`, `dim R=s-1`, informative quotient dim `1` | Theorem (F_n linear algebra, rank assumptions) | Proof §1.2–1.3; check [1]; generic seed labels. Degenerate `rank M<2` or `α` excluded. |
| Additive closure pair rows span `W=ker T` | Theorem for tree closure | Induction; check [1]; label-consistency filter may add `K\\W` rows but never informative (§1.3). |
| Non-alias closure needs `s≈n^{1/3}`, cost `n^{2/3}` | Random-group heuristic | `s^3/n` vs `O(a^{O(1)})` formal triples; T20 147/147 alias; not proved for arbitrary structured closure. |
| Ordered permutation rows add zero rank; sym quotient reduction `≤m!` | Theorem (`p∤m!`; S_m invariants) | Check [2]; distinct-x only; repeated-x excluded in sym system; dense remainders in `B` (roughly cubic observed). |
| Linear combinations, known-point translations, uniform target shift | Theorem / formal lemma | §2.1, §2.3; arbitrary target sequences not covered by translation lemma (only empirical negative in §25.1). |
| Semaev `S4`/wedge/GCD/root reformulations preserve relations | Polynomial identity / same zero set | §2.4; check [3]; `S4` bidegree/ternary sizes; only constant compression. |
| Frobenius/norm rearrangements preserve zero predicate; Frobenius=id on split étale algebra | Theorem (squarefree split); radical version for repeated roots | §2.5; check [4]; non-squarefree Frobenius not id—use `A_red`; scalar norm size `O(1)` so no output-size claim. |
| Dense `H_T`/`P_T`/norm has `Θ(N^2)` coefficients/coordinates; non-reachable all `N^2` nonzero | Theorem in dense Model D | §3.1–3.2; `(4N+1)^2`, `C(2N+2,2)`, degree `4N^2`; generic dense support heuristic for "most coefficients nonzero". |
| `O(N)` circuit represents `H_T`/`P_T`; no representation lower bound in circuit model | Theorem / implementation distinction | §3.2; rank-2 factor product; **this corrects the loose statement that `H_T` "has size `N^2`" without a model.** |
| Random sampling needs `Ω(N^2)` queries when `Z_T=O(1)` | Lemma in Model S + random-group heuristic for `Z_T=O(1)` | §3.3; not deterministic; toy dense regime deviates (`Z_T` large). |
| Linear-space `6SUM`/`3SUM-Indexing` lower bounds (`Ω(B^3)`, `Ω(N^2)`) | Conditional on standard conjectures | §3.4; 6SUM total at `O(N)` space `Ω(B^4)`; with bigger tables early-stop changes exponent but still `>rho`. |
| Fixed-`m=6` full-table best `n^{6/11}`, rho `n^{1/2}`, cube-root `n^{1/3}` | Accounting + generic lower bounds, not new algorithm | Repository `SUM_INDEXING_TRADEOFFS_TOY.md`, `SATURATED_MITM36_CORRECTION.md`, `ORACLE_FRONTIER_ARITY.md`; no algorithm claim here. |
| T101 `B=2..5` slopes ~4, T20 0 non-alias, GB blow-up, toy F4 `m=3` speedup | Empirical/implementation observations | Repo toys; finite-size, not asymptotic theorems (some are dense/saturated). |

---

## 5. What remains open, and evidence that would overturn the obstructions

1. **Sub-`N^2` grid zero test / structured zero-divisor decision.** Model D
   lower bounds are output-size bounds; Model C circuits are `O(N)`. The open
   problem is an algorithm that decides
   `∃(a,b)∈C_dist^2: H_T(a,b)=0` (or equivalently the `m=6` bounded
   decomposition predicate) in `o(N^2)` time (with `O(N)` preprocessing), or
   in `O(B)=O(N^{1/2})` per target for the `n^{1/3}` total. Any such algorithm
   would refute the linear-space 3SUM-Indexing/6SUM consequences above. A
   compact `o(N^2)` evaluation certificate or a new deterministic subquadratic
   grid-zero algorithm would overturn the practical obstruction; a *mere*
   `O(N)` circuit for `H_T` does **not** (it already exists).
2. **Sub-`B^3` single-target 6SUM or a `P+BQ=o(B^4)` tradeoff.** Need an
   explicit mechanism, not only generic tables; best fixed-`m=6` full-table
   accounting remains `n^{6/11}`, and `n^{1/3}` requires per-target
   `O(B)=O(N^{1/2})` at linear space. A refutation of 6SUM/3SUM-Indexing, or
   an average-case multi-target lower-bound break (e.g. exploiting many random
   targets) would change the obstruction status. The average-case multi-target
   bound is currently not proved; early-stop gives expected `n^{3/5}`.
3. **Non-generic concentration mechanism.** The recycling criteria
   (`RECYCLING_HYPERGRAPH_TOY.md` §6) remain the target: an efficiently
   constructible factor base or relation rule on actual prime-field curves
   with large-prime multiplicity/informative rank above the random-model
   prediction across seeds, after quotienting aliases/gauge, with end-to-end
   `[α_rec]G=Q`. AP/hidden-AP concentration is alias-driven (`alrank≤B-2`,
   T20 k=3 AP: 0 cross-target recycled rows), so it does not count. A
   genuine witness would overturn the "only formal/random" verdict.
4. **Non-formal row from symmetric/additive/norm/translation constructions.**
   To overturn §1–2 one must exhibit one of these constructions producing a
   verified relation row `c∈R_X\K` (or quotient rank `>1` after a changed
   presentation) on a prime-order curve, with cost not dominated by
   preprocessing; on the toy checks all such rows are in `W`/`K` or are
   independent collisions outside the closure/formal span. A counterexample
   to the rank assumptions (e.g., non-prime `n`, rank-`M<2` degenerate labels,
   or non-squarefree `R2` without passing to `A_red`) would invalidate a
   specific theorem statement, not the generic negative conclusion.
5. **Symmetrized Semaev large-`B` matched comparison.** The `m=3,B≤5` F4
   speedup is positive but the comparison is not solution-set matched
   (distinct-x unordered vs ordered-with-repeats), and remainder constraints
   grow roughly cubically in `B` (`SYMMETRIZED_SEMAEV_AUDIT.md`); a matched
   large-`B` analysis or sparse-remainder representation could refine the
   constant/representation question, but the `≤m!` solution-orbit factor and
   dense remainder degree are proved limitations on any exponent gain from
   symmetrization alone.
6. **Exact hardness vs heuristic for `Z_T`.** Proving (not assuming) that
   typical `C` from a prime-field factor base has `O(1)` witness pairs, or
   finding structured factor bases with provably many witness pairs without
   introducing alias-only relations, remains open; conversely, a curve/factor
   base with unusually large witness density beyond random occupancy would
   weaken the Model S sampling obstruction and would be genuine new evidence.

**Bottom line.** Additive closure, linear combinations, permutations,
translation edges, symmetric-Semaev coordinate changes, and Frobenius/norm/
resultant/wedge rearrangements are formal or gauge operations: they stay
inside `W⊆K` (or preserve the same zero predicate) and cannot supply
independent `α` information. For split pair-sum norms, dense expansion
necessarily reaches `Θ(N^2)=Θ(B^4)` coordinates (and `Θ(N^2)` per-target
operations in every tested dense/resultant/GCD/multipoint model), but `H_T`
itself has an `O(N)` circuit; the remaining genuine bottleneck is a
sub-`N^2` structured zero-on-grid decision algorithm, conditional on
6SUM/3SUM-Indexing barriers at linear space. No ECDLP algorithm is claimed.

## Audit corrections (`FORMAL_RELATION_INDEPENDENCE_AUDIT.md`)

The audit verified the core filtration theorem, identities, dense bounds and
all toy checks under intended hypotheses, but records these corrections:

- State `a>=2`, `r=2`, and surjectivity of `phi_X` explicitly; for general
  `r` the formulas are `dim(K/W)=a-r`, `dim(R_X/K)=r-1`. Cases `a=0,1` and
  `r=1` degenerate or violate the `s-2`/`a-2` expressions.
- The `S4` finite-root-sharing wording is false for `a=b, c=T` (root at
  infinity; T101 counterexample exists), though the signed-relation zero
  predicate remains true.
- Batched-eliminant degree bound `min(n,2^{m-1}B^m)` is incorrect; correct
  unconditional bound is `2^{m-1}B^m` (`32n` at `m=6`).
- Model X overstatement: conditional barriers do not rule out *every*
  `o(B^4)` total with `P>=B^2`; the `j=3,b=1/5` full-table scheme gives
  `n^{3/5}=o(n^{2/3})` (still worse than rho). The §5 “any such algorithm”
  per-target `o(N^2)` claim is likewise too broad.
- Model S/D `Omega(M^2)=Omega(N^2)` requires `M=Theta(N)`; separate the
  theorem-level all-nonzero CRT coordinates from generic monomial-support
  heuristics. Structured reachable `T in C_dist` has `Z_T>=2M-1`.
- Symmetrization bounds only reduce solution-orbit multiplicity by `m!`, not
  solver degree/size; cubic dense-remainder growth is m=3 empirical, not a
  proved exponent obstruction.
- Minor notation/wording issues (`N` collision, depth-3 seed count, `nu_W`
  vs `nu_K`, translation homogeneity) are cosmetic.
- Toy rerun matched all five checks (`18/6/0/12`, `60 vs 10 rank5`, `8/8`,
  `N=4` Frobenius, ratios `6.422..7.693`); runtime ~0.21s.

No fatal error; no ECDLP algorithm is claimed.
