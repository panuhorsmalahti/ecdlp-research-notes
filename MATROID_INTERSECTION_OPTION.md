# Priority 2 — scalar recovery by matroid intersection: smallest exact falsifiable study

**Status:** negative / stopped in the tested public models. No ordinary prime-field
`O(n^{1/3+o(1)})` algorithm, subpower solver, or ECDLP claim is made. All toy
computations below use full orbit enumeration as a diagnostic instrument only.

**Deliverables (only these files were created):**

- `MATROID_INTERSECTION_OPTION.md`
- `matroid_intersection_toy.py`
- `matroid_intersection_output.txt`

Existing workspace files were not modified.

---

## 1. Formalization

Let `E/F_p` be a short Weierstrass prime-order curve with `#E(F_p)=n` prime,
generator `G`, target `Q=[k]G`, `b=ceil(log_2 n)`, `B=n^{1/3}`, and
`U={e_{i,0},e_{i,1}:0<=i<b}`.

### 1.1 The partition matroid `M_bit`

`M_bit` is the rank-`b` partition matroid with blocks `{e_{i,0},e_{i,1}}`:
a set is independent iff it contains at most one element from each pair.
Its bases select one bit choice per pair and encode the scalar

```
s(B) = sum_{i=0}^{b-1} eps_i 2^i,   B = {e_{i,eps_i}}.
```

For a target `Q=[k]G`, exact recovery means the common bases of `M_bit` and a
public matroid `M_Q` are nonempty and every common base encodes `k`; in the
no-auxiliary, unique-basis model, the unique common base is
`B_k={e_{i,k_i}}`.

**Auxiliary elements.** One may replace `M_bit` by the direct sum of the bit
partition matroid with a free matroid on `a` auxiliary elements `z_1,...,z_a`.
The rank becomes `rho=b+a`, and a common basis must contain all `a` auxiliaries
plus one element from each bit pair (with only `a` auxiliaries available).
Thus auxiliary elements do not change the scalar map `s(B)`; they increase the
common-base cardinality and determinant size to `rho=b+a`. The code tests
`a=1` (`lin_p_aux1`) on the small fixtures.

### 1.2 The public linear matroid `M_Q`

`M_Q` is represented over a prime field `F_l` by an `r x N` matrix `A(Q)` whose
columns correspond to ground elements. Independence is ordinary linear
independence of the selected columns. By truncating `M_Q` to rank `rho` if
necessary (truncation preserves independence of sets of size `<=rho`), we may
assume rank `rho` and `r>=rho`. A common basis `B` of size `rho` is independent
in `M_Q` iff some `rho x rho` minor of the columns `B` is nonzero.

- **No-aux model:** `N=2b`, `rho=b`, and the tested matrices use `r=b`, so each
  bit transversal `B_s` has a single determinant `D_s(Q)`.
- **Aux model:** `N=2b+a`, `rho=b+a`, `r=rho`; the determinant uses the `b`
  selected bit columns plus all `a` auxiliary columns.
- **Trivial positive control:** given `k`, set each chosen column to a standard
  basis vector `e_i` and the unchosen column to `0` (a loop). Then `B_k` is the
  unique common basis. This explicitly uses `k`; it is a correctness/diagnostic
  control for matroid intersection, not a public construction.

### 1.3 What is a public construction?

A single coefficient family `A(Q)` depending only on public data
`(E,a,b,G,l,model)` and not on the target scalar `k` is tested simultaneously
for **all** targets `Q=[k]G`. The public data used to seed coefficients includes
the curve and generator, never `k`. Coefficients in the main table are
generated deterministically by SHA-256 of that public tuple; a non-random
generator-coordinate construction (`nat_lin_p`) uses only small public
multiples of `G` (`O(b^2 log n)` group operations, no full-orbit table).

---

## 2. Low-degree determinant / divisor barrier

### 2.1 Theorem (exact assumptions)

Let `E/F_p` be an elliptic curve, let `T` be a set of `M` rational target points
on `E(F_p)` at which the entries of `A(Q)` are regular (no poles), and let
`A(Q)` be an `r x N` matrix with `r>=rho` whose entries are rational functions
on `E` defined over `F_p`. Suppose:

1. **Single public rational family.** `A(Q)` is one fixed matrix of rational
   functions on `E/F_p` (its coefficients do not depend on the target discrete
   log or on a target-specific branch).
2. **Pole bound.** Every entry has a pole divisor of degree at most `d` on `E`
   (equivalently, entries lie in spaces `L(D_e)` with `deg D_e<=d`; a uniform
   divisor `D` of degree `d` is the typical case).
3. **Exact singletonness on targets.** For each target `Q_j in T`, some common
   base `C_j` of `M_bit` and `M_Q` encodes the correct scalar and no common
   base encodes a wrong scalar. Then for every fixed candidate common base `C`
   and every `rho x rho` row minor selecting columns `C`, the determinant
   function `Delta_C(Q)` is nonzero at at most one point of `T` (the one target
   whose scalar equals `s(C)`), and is zero at all other `M-1` points of `T`.

Then if some `Delta_C` is nonzero at a point of `T` (so it is not identically
zero as a rational function), `Delta_C` has at least `M-1` distinct zeros on
`E`, while its pole divisor has degree at most `rho d`. Since a nonzero
rational function on an elliptic curve has `deg(zeros)=deg(poles)`,

```
    rho d >= M - 1.
```

**Proof.** Each `Delta_C` is a sum of products of `rho` matrix entries. Each
product has pole divisor of degree at most `rho d`; cancellation cannot increase
the pole order, so `Delta_C` is a nonzero rational function with pole degree
`<=rho d`. At each wrong target `Q_j in T`, `C` cannot be independent in
`M_{Q_j}` (otherwise it would be a wrong common base), so every `rho x rho`
minor vanishes at `Q_j`. For the row subset achieving nonzero determinant at
its own target `Q*`, `Delta_C` has `M-1` distinct zeros in `T`. Degree of the
zero divisor equals degree of the pole divisor, giving `M-1<=rho d`. QED.

### 2.2 Exact assumptions and pitfalls checked

- **Which `r` appears?** The bound uses the determinant size `rho` (common-base
  cardinality / rank), not the number of rows `r` of a redundant representation.
  Adding zero or dependent rows increases `r` but cannot beat `rho d` because
  independence of `rho` columns is witnessed by a `rho x rho` minor. Auxiliary
  elements change `rho` to `b+a` and therefore the threshold to
  `(b+a)d>=M-1`.
- **Does the matrix depend on `Q`?** Yes, the theorem concerns a fixed rational
  family `A(Q)` evaluated at different targets `Q`. A matrix independent of `Q`
  has each determinant function constant, so it cannot vanish at some targets
  and not others (`n>1`). A matrix that changes with `k` (or with a target
  disambiguated by a table/branch of degree `>=M-1`) is not covered; that is the
  trivial `Q`-dependent / `k`-encoding case.
- **All `n` orbit targets versus nonzero targets only.** The affine coordinate
  functions `x(Q),y(Q)` have poles at `O`. If the target set includes `O`, the
  entries must be regular at `O` (e.g. projective homogeneous forms) before
  evaluating at `O`. For a target set `T` of size `M` in the regular domain,
  the theorem gives `rho d>=M-1`.
  - Affine `A(D)` with targets `k=1,...,n-1`: `M=n-1`, so the necessity is
    `rho d>=n-2` (not `n-1`).
  - Projective `P(D)` including `O` at `k=0`: `M=n`, so the necessity is
    `rho d>=n-1`.
  - If one demands all `n` targets and defines `A(O)` finitely/regularly outside
    this affine family, `M=n` and `rho d>=n-1` holds. Thus Codex's `rd>=n-1`
    is exact for the full projective orbit with a single regular rational
    family; for the affine nonzero orbit it is slightly weakened to `n-2`.
- **Fields `F_l` with `l != p`.** Reducing coordinates `(x(Q) mod l, y(Q) mod l)`
  does **not** define a rational function on `E/F_p`; the divisor theorem does
  not apply. The code records collisions of evaluation vectors: if two targets
  have identical `(1,x mod l,y mod l)`, every matrix in the family is identical
  at both, so exact singleton recovery on both is impossible. `l=p` is covered
  by the theorem.
- **Degree-D polynomial and projective models.** If entries are affine
  polynomials in `x,y` of total degree `<=D`, they lie in `L(3D O)` (pole degree
  `d=3D`). If entries are homogeneous degree-`D` forms in `X,Y,Z` on the
  projective closure, they are sections of `O_E(D)` of degree `3D`; a nonzero
  `rho x rho` determinant is a section of degree `3 rho D`, with no poles and at
  most `3 rho D` zeros. The code separately verifies that the span of all total
  degree-`<=D` monomials on `E` has dimension `3D` (`D>=1`) for every fixture.
- **High-degree / small-circuit caveat.** The theorem is a pole/degree
  obstruction, not a circuit-size lower bound. A very high degree function such
  as `x^m` can be evaluated by a small arithmetic circuit. If `d` must reach
  `(M-1)/rho ~ n/log n`, a dense Riemann-Roch coordinate representation costs
  `Omega(n log n)`, but a succinct high-degree arithmetic-circuit family is not
  ruled out by the divisor bound and was not exhaustively searched here. This
  is the precise remaining opening Codex flags as the Boolean-coordinate /
  finite-state direction.

### 2.3 Sharpness diagnostics

The script verifies:

- For each fixture and `D=1..6`, the number of total-degree-`<=D` monomials is
  `3,6,10,15,21,28`, while their function-space dimension on `E` is exactly
  `3D` (`3,6,9,12,15,18`), confirming the `d=3D` pole degree.
- At function level on `T11,T17,T23`, searching `L(mO)` for a nonzero function
  vanishing at `M-1` of the `M=n-1` nonzero orbit targets and nonzero at the
  remaining one finds minimal `m=11,17,23` (nullspace dimension 2), i.e. `m=n`.
  This is consistent with `m>=M-1=n-2` and reflects the special orbit identity:
  for odd prime `n`, the sum of all nonzero orbit points is `O`, so `L((n-1)O)`
  already contains a function vanishing at all `M` nonzero targets; one more
  degree is needed to vanish on exactly `M-1`.
- Small-target-set witness: on `T11` (`subset={1,2}`), the affine linear
  function `f(Q)=x(Q)-x(Q2)` has values `[6,0]`, demonstrating that low-degree
  functions can be singleton on a small target subset; the barrier is inherently
  about the full target set size `M`.

---

## 3. Fixtures, models, and exact algorithm

### 3.1 Validated prime-order fixtures

| fixture | p | a | b_curve | n=#E | G | b=ceil(log2 n) | B=n^(1/3) |
|---|---:|---:|---:|---:|---|---:|---:|
| T11 | 11 | 1 | 5 | 11 | (0,4) | 4 | 2.2240 |
| T17 | 17 | 1 | 3 | 17 | (2,8) | 5 | 2.5713 |
| T23 | 23 | 5 | 3 | 23 | (0,7) | 5 | 2.8439 |
| T101 | 101 | 59 | 6 | 107 | (78,4) | 7 | 4.7475 |

All satisfy `p,n` prime, `#E(F_p)=n`, `nG=O`, nonsingular discriminant, and
Hasse bound. `T11/T17/T23` are the requested tiny curves; `T101` is included as
a still-small feasibility check.

### 3.2 Public matrix families tested (all targets simultaneously)

For each fixture, a single fixed coefficient tensor per family is generated
from public data only (curve, generator, field, model, degree, trial tag):

- `lin_p`: affine linear `a_{i,eps}(Q)=u+x(Q)v+y(Q)w` over `F_p`, no aux.
- `nat_lin_p`: non-random generator-coordinate `u,v,w` computed from small
  public multiples of `G`.
- `lin_p_aux1`: same affine linear family with one free auxiliary element
  (`rho=b+1`).
- `proj1_p`: homogeneous projective degree-1 forms, evaluating all `n` targets
  including `O`.
- `poly2_p`, `poly3_p`: affine total-degree `D=2,3` polynomial entries over
  `F_p` (`#monomials=6,10`).
- `poly2_p_proj`: projective homogeneous degree-2 forms incl `O`.
- `rank1_poly2`, `rank2_poly2`, `rank1_proj2`, `rank2_proj2`: degree-2
  polynomial/projective models with each monomial coefficient matrix bounded to
  rank `<=1` or `<=2`.
- `poly5_p_Amin` (`T101`): affine degree-5 family at the exact barrier-allowed
  threshold `rho*d=7*15=105=M-1`.
- `proj6_p_Pmin` (`T101`): projective degree-6 family at the barrier-allowed
  threshold `7*18=126>=106`.
- `lin_F2`, `lin_F3`, `lin_F5`, `lin_F7`: affine linear over small `F_l`,
  coordinates reduced mod `l`, with explicit collision counting.

### 3.3 Exact matroid-intersection / common-base computation

- A standard unweighted augmenting-path matroid intersection algorithm is
  implemented with independent oracles for `M_bit` (partition) and `M_Q`
  (linear rank). It was cross-checked against exhaustive search on 40 random
  partition x linear instances (0 mismatches), on all 158 planted control
  targets, and on 48 fixed random matrices.
- For each public family and every target, all `2^b` bit transversals are
  evaluated exactly by determinant over `F_l` (for aux, selected bit columns +
  all auxiliary columns). This is exhaustive at toy `b<=7`, exact, and avoids
  any probabilistic rank test. Reports include common-base counts, unique
  common-base counts, exact singleton-correct counts, singleton selection
  functions (a mask nonzero at exactly one target), and zero counts for barrier
  verification.

---

## 4. Results (verified from `matroid_intersection_output.txt`)

### 4.1 Barrier table and verification

Status is `RULES OUT` iff `rho*d < M-1`. The code asserts that no singleton
selection occurs in any `F_p` run when the barrier rules it out, and that every
nonzero determinant has at most `rho*d` zeros on the evaluated target set.

| fixture | rho   | model/target set | best D tested / threshold | status |
|---|---:|---|---|---|
| T11 | 4 | A (M=10): `d=3` | `rho*d=12 >= 9` | allowed (not sufficient) |
| T11 | 4 | P incl O (M=11): `d=3` | `12 >= 10` | allowed |
| T11 | 5 (aux) | A (M=10): `d=3` | `15 >= 9` | allowed |
| T17 | 5 | A (M=16): `d=3` | `15 >= 15` | allowed (equality) |
| T17 | 5 | P incl O (M=17): `d=3` | `15 < 16` | **RULES OUT** |
| T17 | 5 | P incl O, `D=2`: `d=6` | `30 >= 16` | allowed |
| T17 | 6 (aux) | A (M=16): `d=3` | `18 >= 15` | allowed |
| T23 | 5 | A (M=22): `d=3` | `15 < 21` | **RULES OUT** |
| T23 | 5 | P incl O (M=23): `d=3` | `15 < 22` | **RULES OUT** |
| T23 | 6 (aux) | A (M=22): `d=3` | `18 < 21` | **RULES OUT** |
| T23 | 5 | A/P, `D=2`: `d=6` | `30 >= 21,22` | allowed |
| T101 | 7 | A (M=106): `D=1,2,3` | `21,42,63 < 105` | **RULES OUT** |
| T101 | 7 | A, `D=5`: `d=15` | `105 >= 105` | allowed (equality) |
| T101 | 7 | P incl O (M=107): `D=1,2,3,5` | `21,42,63,105 < 106` | **RULES OUT** |
| T101 | 7 | P, `D=6`: `d=18` | `126 >= 106` | allowed |

Observed zero-count maxima for random `F_p` families were far below the bounds
in every run (e.g. `T101` `lin_p` max zeros `5/21`, `poly2_p` `4/42`,
`poly5_p_Amin` `3/105`, `proj6_p_Pmin` `3/126`), confirming the divisor bound
and verifier assertions.

### 4.2 Public family tests over `F_p`

- **40 main `F_p`/projective/polynomial/auxiliary/rank/natural runs:** all have
  `exact_correct=0` and `unique_targets=0`; every evaluated target had at least
  one common base (`nonempty=M`), except `rank1_poly2` on `T11` (8/10) and
  `T23` (20/22), still with no singleton/unique recovery.
- **Barrier-allowed minimum-degree `T101` runs:** `poly5_p_Amin` and
  `proj6_p_Pmin` each have exact `0`, unique `0`, singleton selections `0`.
- **Auxiliary-element model:** `T11`/`T17` allow `rho=5/6`; random `lin_p_aux1`
  still exact `0`; `T23` is already ruled out by `rho*d=18<21`.
- **Bounded-rank polynomial/projective extension:** `rank1/rank2` models over
  `D=2` all exact `0`; rank-1 coefficients occasionally make some target
  matrices rank-deficient (`nonempty<M`), never creating a unique correct basis.

### 4.3 Small fields `F_l`, `l!=p`

The divisor theorem does not apply, and evaluation-vector collisions are severe:

| fixture | field l | distinct eval vectors / M | colliding pairs | max class | exact | unique |
|---|---:|---:|---:|---:|---:|---:|
| T11 | 2 | 4/10 | 8 | 3 | 1 | 3 |
| T11 | 3 | 5/10 | 5 | 2 | 0 | 0 |
| T11 | 5 | 8/10 | 2 | 2 | 0 | 0 |
| T11 | 7 | 9/10 | 1 | 2 | 0 | 0 |
| T17 | 2 | 4/16 | 26 | 5 | 0 | 0 |
| T17 | 3 | 8/16 | 10 | 3 | 0 | 0 |
| T17 | 5 | 7/16 | 14 | 4 | 0 | 0 |
| T17 | 7 | 14/16 | 2 | 2 | 0 | 0 |
| T23 | 2 | 4/22 | 50 | 6 | 0 | 0 |
| T23 | 3 | 9/22 | 29 | 6 | 0 | 0 |
| T23 | 5 | 13/22 | 11 | 3 | 0 | 0 |
| T23 | 7 | 15/22 | 7 | 2 | 0 | 0 |
| T101 | 2 | 4/106 | 1364 | 29 | 0 | 0 |
| T101 | 3 | 9/106 | 603 | 16 | 0 | 0 |
| T101 | 5 | 25/106 | 210 | 7 | 0 | 0 |
| T101 | 7 | 41/106 | 112 | 5 | 0 | 0 |

`T11 lin_F2` has 3 targets with a unique common base but only 1 matches its
correct scalar; this is a collision artifact (`10` targets share only `4`
evaluation vectors), not recovery. Exact correct targets never exceed the
number of distinct evaluation vectors, as expected.

### 4.4 Multi-trial public coefficient sweep

Independent deterministic public draws were run for the key `F_p` models:
`T11/T17/T23`: 6 specifications x 8 trials = 48 each; `T101`: 6 specifications
x 5 trials = 30. **Total 174 runs, 0 runs with any exact singleton-correct
target, 0 with any unique target, max singleton-selection count 0, and all
`nonempty=M`.** No `F_p` family in the main table or sweep produced even one
exact singleton target.

### 4.5 Controls

- **Positive planted control (`k` known/cheating):** all `11+17+23+107=158`
  targets on `T11/T17/T23/T101` have exactly one common base equal to the bits
  of `k`; matroid intersection returns size `b` and the correct set for all.
  Sample query counts: `T11 160`, `T17 280`, `T23 280`, `T101 672`
  independence queries, max exchange arcs `14,21,21,40` respectively.
- **Fixed `Q`-independent random matrices:** 12 per fixture (48 total). Common
  base counts: `T11 12-16` (avg 14.33), `T17 27-32` (avg 29.83),
  `T23 29-32` (avg 30.33), `T101 125-128` (avg 126.92). No matrix had a unique
  common base; max exact-correct targets `0`; matroid intersection full rank in
  all trials. Since the same common bases appear for every target, a fixed
  matrix can be correct for at most one scalar, and random full-rank matrices
  have many bases.
- **Random target subsets (linear `F_p` family):** across 10 trials per size,
  target-level `unique_hits=0` and `exact_hits=0` for all fixtures and
  `m=2,3,5`. Restricted selection-level "singleton on subset" counts at `m=2`
  were `29,37,31,25` (with correct `3,4,1,0`), at `m=3` `4,3,3,0`, at `m=5`
  all `0`. Thus small target subsets can make a low-degree function accidentally
  vanish on one sampled target, but never produce a unique common base; the
  full target set is essential.
- **Random scalar-label permutations (20 trials):** `lin_p` all fixtures have
  average/max exact matches `0` (original exact also `0`). On the only run with
  any exact/unique target, `T11 lin_F2`, random label permutations give average
  exact matches `0.45`, max `1`, original `1`; the unique-base count is a
  collision artifact, not label-invariant recovery.
- **Generator changes:** for each fixture, three tested multipliers
  `g in {1,2,3}` (including `g=1` original and two replacements `g=2,3`)
  rebuild `G'=[g]G`; `lin_p_gen` and `poly2_p_gen` coefficients are re-seeded
  from public `G'` and tested on all targets `Q=[k]G'` with expected bits `k`.
  All 24 rebuilt runs have exact `0`, unique `0`, nonempty `M`, and zero counts
  within bound. Reusing original-`G` `lin_p` coefficients ("transplant
  control") on the new generator also gives exact `0` in all 12 cases.
- **Algorithm self-test:** 40 random partition-linear instances checked by
  exhaustive maximum common independent set search, 0 mismatches.

---

## 5. Full cost accounting

For ground-set size `N`, rank `rho` (common-base cardinality; `rho=b` without
aux, `rho=b+a` with aux), and independence-query cost `I`, the conservative
augmenting-path implementation of Codex has

```
    T = C_representation + O(rho N^2 I)        [per target]
```

where `I=O(rho^3)` for dense rank recomputation of at most `rho` columns in
`F_p^rho`, giving `O(N^2 rho^4)` field operations. Memory holds the represented
matrix (`rho N` field elements), the exchange graph (`O(N^2)` arcs in the
dense basic implementation; `O(N^2)` worst-case) and queue/adjacency storage,
plus coefficient storage `C_representation`:

```
    M_memory = O(C_representation + rho N + N^2).
```

The requirement is `C_representation + O(N^2 rho^4) <= B^{1+o(1)}`.

### 5.1 Solve term

`N=2b`, `rho=b(+a)`, so `O(N^2 rho^4)=O(b^6)=n^{o(1)}` field operations
(eventually below `B^{1+o(1)}` asymptotically; at toy sizes `B` is `<5` and the
raw operation counts below are larger than `B`, which is a small-size constant
effect, not the asymptotic obstruction). Dense `I=O(rho^3)` is conservative;
bit complexity adds a `polylog(n)` factor for field arithmetic.

| fixture | n | b | rho | N | B | `N^2 rho^4` | `C_rep(lin_p min)` |
|---|---:|---:|---:|---:|---:|---:|---:|
| T11 | 11 | 4 | 4 | 8 | 2.224 | 16,384 | 96 |
| T17 | 17 | 5 | 5 | 10 | 2.571 | 62,500 | 150 |
| T23 | 23 | 5 | 5 | 10 | 2.844 | 62,500 | 150 |
| T101 | 107 | 7 | 7 | 14 | 4.747 | 470,596 | 294 |

For a fixed-degree family (`d=O(1)`), `C_rep=O(rho N)=O(b^2)` and solve is
`O(b^6)`, both `n^{o(1)} <= B^{1+o}`. Therefore **if** any low-degree public
family achieved exact singleton recovery, it would already give an asymptotic
`n^{o(1)}` total-time ECDLP solver; the divisor barrier is what rules this out
for large `n` (`rho d < n-1`). This is why the negative result is significant.

### 5.2 Barrier-required dense representation cost

If entries lie in the full Riemann-Roch space `L(d O)` (`dim L(dO)=d` for
`d>=1` in genus 1), the barrier requires `d_min=ceil((M-1)/rho) ~ n/b`. Minimal
dense coordinate representation has `C_rep_min = rho*N*d_min = Theta(N n) =
Theta(n log n)` field coefficients (monomial total-degree parameterization is
`rho*N*#monomials`, with `#monomials=(D+1)(D+2)/2`), which exceeds
`B=n^{1/3+o(1)}` by a factor `n^{2/3+o(1)}`.

| fixture | model | M | M-1 | D_min | rho*d_min | C_rep_monomial | C_rep_minimal | B |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| T11 | A | 10 | 9 | 1 | 12 | 96 | 96 | 2.224 |
| T11 | P | 11 | 10 | 1 | 12 | 96 | 96 | 2.224 |
| T17 | A | 16 | 15 | 1 | 15 | 150 | 150 | 2.571 |
| T17 | P | 17 | 16 | 2 | 30 | 300 | 300 | 2.571 |
| T23 | A | 22 | 21 | 2 | 30 | 300 | 300 | 2.844 |
| T23 | P | 23 | 22 | 2 | 30 | 300 | 300 | 2.844 |
| T101 | A | 106 | 105 | 5 | 105 | 2,058 | 1,470 | 4.747 |
| T101 | P | 107 | 106 | 6 | 126 | 2,744 | 1,764 | 4.747 |

The `T101` barrier-allowed families (`poly5_p_Amin`, `proj6_p_Pmin`) already
have `C_rep` of order `10^3` at `n=107` (vs `B=4.75`) and were tested exactly:
zero exact/unique targets over 5+5 random draws plus the main draw. They also
illustrate that dense high-degree parameterization scales as `Omega(n log n)`,
far above `B`, before even counting the matroid-intersection solve.

---

## 6. Interpretation, distinctions, and stopping rules

### 6.1 Trivial constructions versus public elliptic mechanism

- **Known-`k` planted matrix (positive control):** trivial; uses `k` directly
  to put standard basis vectors in chosen columns and zero (loop) columns in
  unchosen columns. It proves the matroid intersection oracle/algorithm and
  encoding work, but supplies no public rule from `(E,G,Q)` to `A(Q)`.
- **Target-table / `Q`-dependent column construction:** any scheme that stores
  one matrix per target or computes entries by enumerating the orbit / solving
  the DLP has construction cost `Theta(n)` (or worse) and is excluded by
  `C_rep <= B^{1+o}`. Directly encoding `Q` coordinates via a table of size `n`
  is the same trivial construction.
- **Public low-degree elliptic family:** entries public formulas of `x(Q),y(Q)`
  with bounded pole degree `d << (M-1)/rho`; the divisor theorem rules out exact
  singleton recovery on the full target set. This includes the restricted
  affine linear `u+xv+yw`, degree-2/3 polynomial, projective homogeneous, and
  bounded-rank polynomial/projective models tested here.
- **Small fields `l!=p`:** coordinate reduction mod `l` destroys the algebraic
  function structure and creates many target collisions; no exact recovery was
  observed and collision count upper-bounds exact targets. These models are not
  a public elliptic mechanism over `F_p`.
- **High-degree succinct circuits:** not covered by the divisor bound; an
  arithmetic circuit computing high-degree functions could in principle have
  small description size. This remains open and was not found/tested beyond
  dense bounded-degree families.

### 6.2 Codex stopping rules triggered

- **A singleton solution must be encoded directly in column choices:** only the
  planted control does this; every public family had zero exact singleton
  targets on `F_p` (and only a small-field collision artifact achieved one).
- **The low-degree determinant obstruction applies:** proven and verified for
  linear/projective/polynomial families whenever `rho d < M-1`; observed exact
  zero in all such runs and assertions pass.
- **The representation requires a third unrestricted matroid intersection:** not
  used; all tests are exact two-matroid intersection / common-base enumeration.
- **The independence oracle performs an implicit scalar search:** no; the linear
  independence oracle is explicit rank/determinant; the exhaustive enumeration
  is diagnostic only and charged as such outside any claimed algorithm.
- **The construction scales with the full graph / orbit:** the only working
  plant uses `k` or would need a target table; public families use fixed
  coefficients computable from public `(E,G)` and coordinates `(x(Q),y(Q))`,
  no orbit table. However barrier-allowed dense high-degree representations
  scale as `Omega(n log n)` and are unaffordable.

**Stopping decision:** stop the public restricted-family / low-degree matroid
intersection route as negative. The divisor barrier closes fixed low-degree
rational families; the only surviving theoretical niche is succinct
high-degree / Boolean-coordinate / finite-state column constructions that avoid
the divisor bound without a full orbit table, and no such construction was found
here. This is a negative diagnostic study; it is **not** an `O(n^(1/3))` or
ECDLP claim.

---

## 7. Exact run record and determinism

- **Exact command:** `python matroid_intersection_toy.py`
- **Output file:** `matroid_intersection_output.txt`
- **External wall runtime (captured run):** `23.342 s` (internal
  `elapsed_seconds=23.181`; well under 2 minutes); deterministic across reruns
  except runtime lines.
- **Fixture set:** `T11 (p=11,a=1,b=5,n=11,G=(0,4))`, `T17
  (p=17,a=1,b=3,n=17,G=(2,8))`, `T23 (p=23,a=5,b=3,n=23,G=(0,7))`, `T101
  (p=101,a=59,b=6,n=107,G=(78,4))`.
- **Seed:** deterministic SHA-256 seed tag
  `MATROID_INTERSECTION_TOY_V1_20261216`; all coefficient draws public and
  reproducible.
- **Verified totals:** 56 main public family runs (40 `F_p` + 16 small-field),
  174 multi-trial sweep runs, 24 generator-rebuilt runs + 12 transplant
  controls, 158 planted positive targets, 48 fixed random matrices, 120 random
  target-subset trials, 100 label-permutation trials (4 `lin_p` + `T11 lin_F2`,
  20 permutations each), 40 matroid-intersection
  self-tests; all assertions/barrier verifications pass.

## Audit note (`MATROID_INTERSECTION_AUDIT.md`, negative/stopped stands; augmenting-path bug flagged)

Formalization/divisor barrier sound: M_bit,aux rank rho=b+a,det/divisor proof,
exact rho*d>=n-2 affine M=n-1 vs n-1 projective M=n, function-space dim3D,
L(mO) diagnostic m=n/null dim2 verified. Rerun all348 lines match except elapsed;
runtime50.9s wall/50.161s internal vs documented23.3s (host variation, still<2min).
Counts verified56 main/174 sweeps/24 gen+12 transplant/158 planted/48 random/
120 subsets/100 labels/T101 allowed-degree failures/T11 lin_F2 artifact.
Substantive bug: matroid_intersection exchange-graph arc orientation swapped
relative to source/sink; F5 b3 counterexample returns M_Q-dependent set(1,2,4);
40/40 self-test passes by luck on seed; independent stress finds failures. Main
family/barrier results use exhaustive determinant enumeration and are unaffected.
Fix by swapping oracle conditions or source/sink roles, add regression tests, rerun.
Minor: Sec4.2 nonempty exceptions eight rows not two; C_rep_minimal degree-model-
specific (asymptotics unchanged); Sec170 auxiliary wording overbroad; clarify
scalar matching mod n/projective section. Negative/stopped stands; succinct high-
degree arithmetic-circuit families untested/open. No O(n^(1/3))/ECDLP claim.
