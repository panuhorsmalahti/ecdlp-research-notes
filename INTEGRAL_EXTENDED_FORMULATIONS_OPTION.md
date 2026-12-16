# Integral extended formulations of small arithmetic / elliptic gadgets (Priority 5)

**Date:** 15-16 December 2026  
**Scope:** ordinary prime-field ECDLP `Q = [k]G`, prime order `n` with `n ≈ p ≈ 2^b`,
total expected time target `O(n^(1/3+o(1)))` excluding Bernstein-Lange-type
super-cube-root preprocessing.  
**Artifacts:** `integral_extended_formulations_toy.py`,
`integral_extended_formulations_output.txt` (exact run command:
`cmd /c "python integral_extended_formulations_toy.py > integral_extended_formulations_output.txt"`;
measured wall time **80.69 s**, under 120 s), this file. No existing file was modified.  
**Verdict: negative / stopping rule triggered.** Exact local graph hulls are
integral, but gluing them produces fractional vertices and fractional
pseudosolutions until either branching, adjacent-joint hulls, or full global
hull constraints are added. Exact local facets already grow quickly
(74 facets for one 7-dimensional, 14-point conditional-translation gadget).
At this toy size branching depth is only 1, but that is a finite-toy artifact,
not evidence of a scalable `r ≤ b/3 + o(b)` formulation. No `O(n^(1/3))` or
ECDLP claim is made.

---

## 1. Formalization: graph polytopes, extended formulations, gaps, branching

### 1.1 Boolean gadget graph polytopes

A Boolean gadget with `k` input bits and `m` output bits is a deterministic
function `g : {0,1}^k -> {0,1}^m`. Its **graph** is

```
G_g = { (u, g(u)) : u ∈ {0,1}^k } ⊂ {0,1}^{k+m}.
```

Its **exact graph polytope** is

```
P_g = conv(G_g) = { (u, y) : ... } .
```

The graph is finite, so `P_g` always exists and has a finite facet description.
For `k ≤ 4` input bits (and the 3-bit-state conditional translation tested
here) the vertices are exactly the enumerated Boolean graph points; an exact
H-representation is obtained by enumerating supporting hyperplanes through
`dim(P_g)` affinely independent vertices (Section 2).

### 1.2 Circuits, local hulls, joint hulls, exact global hull

A Boolean circuit on binary wires `x ∈ {0,1}^N` is partitioned into gates
`g_1, ..., g_L`; gate `g_i` has scope `S_i ⊆ [N]` (the wires it reads and
writes). Let `G_i` be the set of locally feasible `0/1` patterns on `S_i`.

* **Independent local-hull relaxation** (disaggregated in the implementation):

  ```
  P_loc = { x : x|_{S_i} ∈ P_{g_i} = conv(G_i) for every gate i }.
  ```

  With `x|_{S_i} ∈ P_{g_i}` represented by convex weights
  `λ_i ≥ 0, Σ_k λ_{ik} = 1, x_w = Σ_k λ_{ik} v_{ik,w}` for `w ∈ S_i`,
  the projection onto `x` is exactly `P_loc`.

* **Joint hull of a subset `A` of gates:**

  ```
  P_A = conv( projection on ∪_{i∈A} S_i of the joint Boolean patterns
              satisfying all gates in A ).
  ```

* **Exact global hull** for a target slice `Q` (and any fixed prefix):

  ```
  X_Q = { x ∈ {0,1}^N : x satisfies every gate relation and the target/prefix
                         slice constraints } ,
  P*_Q = conv(X_Q) .
  ```

Always `P*_Q ⊆ P_A ⊆ P_loc` (with `P_A` re-lifted to all wires as unconstrained
outside its scope). The inclusions can be strict: the whole study below is an
exact witness that `P* ⊊ P_loc` and `P* ⊊ P_A` for some adjacent `A`.

An **extended formulation** is a polyhedron

```
Q = { (x, λ) : A x + B λ ≤ d },     proj_x(Q) = R,
```

where `λ` are auxiliary variables. `R` is compactly formulated if the encoding
length `S = |A| + |B| + |d|` is polynomial in the original input size.

### 1.3 Why exact convex hulls exist but compact facets are the issue

`P*_Q = conv(X_Q)` exists for every finite `X_Q`: take all valid inequalities,
or all hyperplanes through affinely independent subsets of `X_Q`. Its
V-representation is the list of all integer points of `X_Q`, which generally
has size `|X_Q| = 2^{Θ(b)}` for a `b`-bit circuit (and enumerating `X_Q` for a
target can itself be the inverse problem). Its H-representation may have
exponentially many facets. The **extension complexity** question is whether
there exists a polynomial-size `Q` (with extra variables) whose projection is
exactly `P*_Q`; the naive exact global hull (`LJ` below) is a valid extended
formulation whose size is the number of feasible integer points, not a compact
one. Local exact hulls are small individually, but their intersection `P_loc`
can be strictly larger than `P*_Q` and can have fractional vertices, so local
compactness does not imply global compactness or integrality.

### 1.4 Integrality gap, fractional vertex / pseudosolution, branching variable

For a target slice `Q` and a linear objective `c` on the circuit wires:

```
IP(Q,c) = max { c·x : x ∈ X_Q }        (or -∞ if X_Q = ∅)
LP(Q,c) = max { c·x : x ∈ R_Q }        (R_Q = relaxation with slice Q)
gap(Q,c) = LP(Q,c) - IP(Q,c) ≥ 0.
```

An exact rational point `x ∈ R_Q` with some non-integer wire coordinate is a
**fractional point**; a vertex of `R_Q` with a fractional coordinate is a
**fractional vertex**. A **fractional pseudosolution** here means a feasible
fractional point of `R_Q` when `X_Q = ∅` (e.g., an infeasible target prefix), or
a fractional optimal point for an objective whose integer optimum differs. In
Section 3 a target slice with a unique integer preimage `x*` is certified
**integral** exactly when every free wire has min = max = `x*_w` in the rational
LP.

A **branching variable** is a designated binary wire `x_w` that is fixed to
`x_w = 0` or `x_w = 1` in the two children of a branch-and-bound node. A path
fixing `r` wires has branch depth `r`; leaves are infeasible rational LPs or
integral LP points. In our implementation every integral `x` satisfying all
block hulls is automatically a valid global Boolean solution, because a `0/1`
point in the convex hull of `0/1` patterns must be one of those patterns. The
exact branch-and-bound uses rational LP at every node and minimizes worst-case
depth over fractional-wire branching choices by memoized recursion.

### 1.5 Full cost accounting

For a formulation of encoding length `S` and `r` binary branching variables:

```
T = C_formulation + 2^r · poly(S)          (per target)
```

plus memory polynomial in `S` (per sequentially processed branch), exact
rational preprocessing, and exact certificate verification. If a deployable
`b`-bit formulation needs `2^r poly(S) ≤ n^{1/3+o(1)}`, one needs
`r ≤ b/3 + o(b)` together with polynomial `S` and polynomial-cost LP/verification;
this toy has `r = 1` only at `b = 3` and cannot establish any asymptotic bound.

A **redundant constraint** is any valid inequality/identity `R ⊇ P*_Q` added to a
relaxation. Exact hull constraints on a single gate scope are already implied by
the local hull; nontrivial redundant identities must involve several
intermediates (as the full-adder sum identity and the global affine identities
below do). Adding only some redundant identities can cut some pseudosolutions
without restoring integrality.

---

## 2. Exact computational method and size limits

Implementation (`integral_extended_formulations_toy.py`, pure Python 3,
`fractions.Fraction` and integers only):

1. **Exact rational simplex** (two-phase tableau, Bland-style tie-breaking,
   all arithmetic `Fraction`). Self-test against exact 3D vertex enumeration on
   24 random bounded 3D integer LPs: **48 objective solves, 0 mismatches**.
2. **Exact V→H facet enumeration**: enumerate all `dim(P)` subsets of graph
   points, compute rational supporting hyperplanes, primitive integer
   `n·x ≤ rhs`; optionally reconstruct vertices from the H-rep and check they
   equal the graph points (`verified=True`).
3. **Exact local-hull intersections** via disaggregated `λ` variables and exact
   LP (a V-representation extended formulation for each block; joint blocks use
   their enumerated joint patterns as exact V-representations).
4. **Exact target-slice integrality**: for the tiny elliptic chain each valid
   target has a unique integer preimage `x*`; we compute exact `min`/`max` of
   each free wire and stop at the first non-singleton (witness reported).
5. **Exact integrality gaps** on deterministic random integer objectives;
   **exact branch-and-bound** on infeasible prefixes and fractional slices.

**Size limits / proxies (explicit):**

* Local gadgets have at most 4 input bits (typically 2-3) or the 3-bit-state
  conditional translation (`7` variables, `14` points, `dim=7`, `74` facets for
  translation by `G`; `63` facets for translation by `2G`).
* The 2x2-bit multiplier (16 graph points, `dim=8`, 20 facets) was facet-enumerated
  in a separate diagnostic but takes about 81 s with the naive subset enumerator;
  it is **not rerun** in the final script and is excluded from the verified table.
* Joint adjacent hulls (4, 28 patterns) and the global hull (7 patterns) are
  represented by exact V-representations, **not** by enumerating all pair facets;
  facet enumeration for 28 points in 11 variables is too large for the time
  budget. This is an exact extended formulation (V-rep), not a floating proxy.
* The elliptic chain is a **point-index-encoded** 7-point toy: point codes
  0..6 are mapped to actual points of `E/F_5: y^2 = x^3 + 2x + 1` (verified
  `#E=7`), and conditional translations are exact lookup/permutation gadgets
  on 3-bit codes. It is not a bit-level field-arithmetic circuit for elliptic
  coordinates; the elliptic group law is exact in the table, and the tested
  redundant identities come from the exact 7-point graph.

---

## 3. Instances and verified results

### 3.1 Local gadget catalog (Section [1] of output)

All facet-enumerated gadgets reconstruct exactly their graph vertices
(`verified=True`, no fractional vertices); `CT_E5_T` is an exact V-rep hull.

| gadget | graph points | dim | facets | eq | verified |
|---|---:|---:|---:|---:|---|
| AND (bit multiplication) | 4 | 3 | 4 | 0 | True |
| XOR | 4 | 3 | 4 | 0 | True |
| MUX1 (1-bit selector) | 8 | 4 | 12 | 0 | True |
| HA (half adder) | 4 | 3 | 4 | 1 | True |
| FA (full adder) | 8 | 4 | 16 | 1 | True |
| mult2x1 (2-bit × 1-bit product) | 8 | 5 | 8 | 1 | True |
| mod_corr5 (3-bit s -> s mod 5) | 8 | 5 | 7 | 1 | True |
| mod_corr7 (3-bit s -> s mod 7) | 8 | 4 | 8 | 2 | True |
| valid_scalar7 (codes 0..6 in 3 bits) | 7 | 3 | 7 | 0 | True |
| CT_E5_T (conditional translation by G) | 14 | 7 | 74 | 0 | vertices known; reconstruction skipped (`C(74,7)` large) |

The conditional-translation facet count (74 for `T`, 63 for `T^2`) is already
much larger than the 2-3 input-bit arithmetic gadgets; the exact hull of one
small state-transition gadget is not tiny.

### 3.2 Arithmetic gluing: full adder (Section [2])

Full adder from exact local hulls of two XOR gates, two AND gates and one OR
gate (`FA_local`), versus the exact joint full-adder hull (`FA_joint_hull`),
versus `FA_local +` the valid redundant integer identity
`a + b + cin = z + 2·cout` (`FA_local+sum_identity`).

* **`FA_local` is not integral.** At output target `z=1, cout=1` the exact
  rational point `(a,b,cin,t,c1,c2,z,cout) =
  (1/2,1/2,1/2,1/2,1/2,1/2,1,1)` is feasible in every local hull (exact LP
  status `optimal`), while the unique integral preimage is
  `a=b=cin=1, t=0, c1=1, c2=1, z=1, cout=1`.
* Deterministic target-slice random objectives (32 tests):
  `FA_local` has **11/32 gap objectives**, 12/32 fractional optima, max gap
  **14/3**; `FA_local+sum_identity` has **2/32 gap objectives**, 2/32
  fractional optima, max gap **1**; `FA_joint_hull` has **0/32**.
* **Redundant sum identity still leaves fractional vertices.** At target
  `z=0, cout=1`, exact LP gives
  `a=b=cin=t=c1=2/3, c2=1/3, z=0, cout=1` (sum identity holds exactly:
  `a+b+cin-z-2cout = 0`), with objective value `8/3` versus integer optimum `2`
  (gap `2/3`).
* Tested integer-infeasible FA input/output prefixes (e.g. `a=b=1, z=1, cout=0`)
  were LP-infeasible at root in all three levels; the full-adder gluing issue is
  a target-slice/gap phenomenon, not every infeasible slice has a pseudosolution.

### 3.3 Tiny elliptic scalar-multiplication chain (Section [3])

Curve `E/F_5: y^2 = x^3 + 2x + 1`, `#E = 7` (prime), generator `G=(0,1)`.
Point codes (code 0 = `O`):
`[O, (0,1), (0,4), (1,2), (1,3), (3,2), (3,3)]`.
Scalar-to-code table `k -> [k]G`: `k=0..6 -> [0,1,4,6,5,3,2]`.
Conditional translations on codes:

```
T  (add G)   = [1, 4, 0, 2, 6, 3, 5]
T2 (add 2G)  = [4, 6, 1, 0, 5, 2, 3]
T4 (add 4G)  = [5, 3, 6, 4, 2, 1, 0]
```

Circuit: 3 scalar bits `s0,s1,s2` (LSB first), scalar validity hull
`s0+s1+s2 ≤ 2` (exact hull of codes 0..6), start code `c0=0`, states
`c1,c2,c3` each 3 bits, gates `CT0(s0,c0->c1)` (2 patterns with `c0=0`),
`CT1(s1,c1->c2)` (14 patterns), `CT2(s2,c2->c3)` (14 patterns). For each valid
target code `t=0..6` the integer preimage is unique; target code 7 is invalid
(infeasible). Global exact graph: 7 points, affine dim 6, **6 affine
identities**, **7 facets**.

Levels:

* `L0_local`: `CT0 + CT1 + CT2` independent exact local hulls.
* `L1a_J01+CT2`: joint hull of `CT0+CT1` (4 patterns) + `CT2`.
* `L1b_CT0+J12`: `CT0` + joint hull of `CT1+CT2` (28 patterns).
* `L2_affine_ids`: `L0` + 6 affine identities of the exact 7-point graph
  (valid redundant linear identities from the elliptic group-action graph).
* `L2f_full_facets`: `L0` + 6 affine identities + all 7 exact global facets.
* `LJ_global_hull`: single exact global hull block (7 patterns).

Formulation sizes (12 wire variables, `λ` variables, LP variables, LP rows):

| level | blocks | λ vars | LP vars | LP rows |
|---|---:|---:|---:|---:|
| L0_local | 3 | 30 | 42 | 43 |
| L1a_J01+CT2 | 2 | 18 | 30 | 35 |
| L1b_CT0+J12 | 2 | 30 | 42 | 35 |
| L2_affine_ids | 3 + 6 eq | 30 | 42 | 55 |
| L2f_full_facets | 3 + 6 eq + 7 facets | 30 | 42 | 62 |
| LJ_global_hull | 1 | 7 | 19 | 26 |

#### (a) Exact target-slice integrality (Section [3.1])

| level | integral targets | infeasible | fractional targets | first fractional witness (t, wire: lo..hi vs x*) |
|---|---|---|---:|---|
| L0_local | 1,3,6 | 7 | 4 | t=0 s0: 0..2/3 vs 0; t=2: 0..1/2; t=4: 0..1; t=5: 0..1/2 |
| L1a_J01+CT2 | 1,3,6 | 7 | 4 | same four targets and widths as L0 |
| L1b_CT0+J12 | 1,2,3,4,5,6 | 7 | 1 | t=0 s0: 0..2/3 vs 0 |
| L2_affine_ids | 0,1,3,4,6 | 7 | 2 | t=2 s0: 0..1/2; t=5 s0: 0..1/2 |
| L2f_full_facets | 0,1,2,3,4,5,6 | 7 | 0 | — |
| LJ_global_hull | 0,1,2,3,4,5,6 | 7 | 0 | — |

So independent local hulls, one adjacent-pair fusion (`L1a`), and the other
adjacent-pair fusion (`L1b`, one target left), and 6 redundant global affine
identities (`L2`, two targets left) all retain fractional target slices. Only
the full global hull constraints (`L2f`/`LJ`) restore integrality at this size.

#### (b) Exact integrality gaps on target slices (Section [3.2])

21 deterministic random-objective tests per level (3 objectives × 7 targets):

| level | gap objectives | fractional optima | max gap | example (t, LP, IP, #frac wires) |
|---|---:|---:|---:|---|
| L0_local | 2/21 | 3/21 | 14/3 | (0, 14/3, 0, 6) |
| L1a_J01+CT2 | 4/21 | 6/21 | 3 | (4, -2, -5, 5) |
| L1b_CT0+J12 | 1/21 | 1/21 | 2/3 | (0, 2/3, 0, 6) |
| L2_affine_ids | 2/21 | 3/21 | 11/2 | (5, 3/2, -4, 6) |
| L2f_full_facets | 0/21 | 0/21 | 0 | — |
| LJ_global_hull | 0/21 | 0/21 | 0 | — |

#### (c) Infeasible target prefixes and exact B&B refutation (Section [3.3])

For every valid target `t`, all wrong length-1 and length-2 scalar-bit prefixes
(28 per level) and all wrong intermediate state guesses `c1` or `c2` (84 per
level) were tested; every such prefix is integer-infeasible.

| level | wrong scalar prefixes LP-feasible | wrong state guesses LP-feasible |
|---|---:|---:|
| L0_local | 1 / 28 | 1 / 84 |
| L1a_J01+CT2 | 1 / 28 | 1 / 84 |
| L1b_CT0+J12 | 0 / 28 | 0 / 84 |
| L2_affine_ids | 0 / 28 | 0 / 84 |
| L2f_full_facets | 0 / 28 | 0 / 84 |
| LJ_global_hull | 0 / 28 | 0 / 84 |

Surviving fractional pseudosolutions in `L0` and `L1a`:

* target `t=4` (true scalar `k*=2`, bits `[0,1,0]`), wrong scalar prefix
  `s0=1`: exact LP feasible with fractional root `s1,s2,c2_0,...`;
  exact B&B refutation depth **1**, leaves 2, nodes 11.
* true `k*=2`, target `t=4`, wrong state guess `c1=1` (true `c1=0`): exact LP
  feasible with the same fractional pattern; B&B depth **1**, leaves 2, nodes 11.

`L1b`, `L2`, `L2f`, `LJ` refute all 112 infeasible prefix instances at the root
(no branching). Note `L2` eliminated prefix pseudosolutions while still leaving
fractional feasible target slices `t=2,5`.

#### (d) B&B on feasible fractional target slices (Section [3.4])

For `L0`, `L1a`, and `L2`, the root LP feasibility solution for targets `t=2`
and `t=5` is fractional; exact B&B (branching on fractional wire coordinates)
reaches an integral certified solution with maximum depth **1**, 2 leaves, 13
nodes explored per target. `L2f` and `LJ` have no fractional target slices
(depth 0). `L1b` has a fractional non-singleton slice at `t=0` (proved in
[3.1]) but its particular root feasibility B&B returned an integral point, so
[3.4] lists no branching; finding an integer point is not the same as proving
the slice integral, and [3.1] remains the integrality certificate.

### 3.4 Controls (Section [4])

* **Planted integral circuit positive control:** a single exact `CT1` step with
  scalar `s=1`, start code 0, target code `T2[0]=4`: exact singleton test
  `True`, B&B depth 0, leaves 1; unreachable target code 6 is LP-infeasible at
  root. Arithmetic positive control: `FA_joint_hull` has 0 gaps and 0 fractional
  optima (exact hull block).
* **Random code relabelings of the same `Z_7` group action** (random 3-bit
  labelings of the 7 points; exact target-slice singleton tests at `L0`):

  | encoding | fractional targets | integral targets | infeasible |
  |---|---:|---:|---:|
  | actual E(F5) labeling | 4 | 3 | 1 (code 7) |
  | relabel 0 (`labels=[1,0,3,5,6,2,4]`, start 1) | 3 | 4 | 1 |
  | relabel 1 (`labels=[0,2,3,6,1,4,5]`, start 0) | 2 | 5 | 1 |
  | relabel 2 (`labels=[2,4,6,0,5,3,1]`, start 2) | 5 | 2 | 1 |

  Fractionality is not specific to the displayed coordinate-order labeling;
  it varies with bit labeling at the same tiny size.
* **Non-group random permutation triples** (arbitrary bijections on codes
  0..6, proxy: feasible target slices, 2 random objectives each; tuple is
  `(target slices, feasible, gap objectives, fractional optima, objective tests)`):

  actual `(T,T2,T4)`: `(7,7,4,4,14)`; random triple 0 `(5,5,1,1,10)`;
  random triple 1 `(5,5,0,0,10)`; random triple 2 `(3,3,0,0,6)`.
  Random permutation gadgets also show fractional/gap behaviour; this control
  is a small proxy, not an exhaustive classification.

---

## 4. Full cost accounting, stopping rule, and interpretation

### 4.1 What the exact toy shows

1. **Local hulls are integral by construction** (enumerated Boolean graph
   vertices; exact vertex reconstruction confirms all vertices integral for all
   facet-enumerated tiny gadgets).
2. **Gluing exact local hulls is not integral.** The full adder gives an exact
   rational fractional feasible point and LP/integer gap at a target slice;
   adding the redundant arithmetic sum identity reduces gaps but leaves an
   explicit fractional vertex (`2/3` values, gap `2/3`); the joint FA hull is
   integral.
3. **The elliptic permutation chain reproduces the same hierarchy.** Local
   exact hulls (`L0`) and either adjacent-pair joint hull (`L1a`; `L1b` less so)
   leave fractional target slices and fractional pseudosolutions for infeasible
   scalar/state prefixes. Six redundant global affine identities (`L2`) remove
   all tested prefix pseudosolutions but still leave fractional target slices
   `t=2,5`. Adding all 7 exact global facets (`L2f`) or using the whole global
   hull block (`LJ`) gives integral slices at `b=3`.
4. **Fractional pseudosolutions survive until branching or global hull
   generation.** At this size exact B&B resolves surviving prefix infeasibility
   and fractional target slices at depth 1 (2 leaves, 11-13 nodes); this is a
   finite-toy fact, not a scalable bound. The relevant stopping condition is
   the formulation/facet cost, not the toy branching depth.

### 4.2 Cost ledger

* **Formulation cost:** script total wall time **80.69 s** on the test machine
  for all self-tests, local facet enumeration, 6 elliptic levels, 112 infeasible
  prefix checks per level, random-objective gaps, B&B, and controls. Measured
  per-solve rational LP cost is roughly `0.04-0.07 s` at these sizes. LP sizes
  are 19-42 variables and 26-62 rows (table in Section 3.3); memory per LP is
  the small exact tableau `O(rows × vars)` Fractions (well under a few MB;
  no large table is stored). Preprocessing enumerates Boolean graph patterns
  (7-28 patterns per block here; in a `b`-bit target slice it would scale with
  the target-consistent integer set and must be charged), and exact verification
  reconstructs vertices where feasible (`C(facets, dim)`) or uses exact V-rep.
* **Branching cost:** `r = 1` in the surviving toy instances; `2^1 × poly(S)`
  is tiny here. There is no evidence that `r` stays `≤ b/3 + o(b)` for any
  larger arithmetic/elliptic circuit; the local hull facet counts already grow
  from 4-16 facets (2-4 input-bit gadgets) to 74 facets for one 7-dimensional
  3-bit-state conditional translation, and the separate 2x2 multiplier diagnostic
  took ~81 s for 20 facets (16 points, dim 8) with naive pure-Fraction subset
  enumeration.
* **Verification cost:** the output certificates are exact rational witnesses
  (fractional points, ranges, LP values, B&B leaf statuses) and exact
  vertex-reconstruction checks; no floating-point claim is used.

### 4.3 Stopping rule reading / caveats

The Priority-5 stopping rule says: stop a specific hierarchy if fractional
pseudosolutions survive until approximately exhaustive branching, or if the
formulation requires super-budget facet generation. Within this smallest exact
toy:

* fractional pseudosolutions **do** survive independent and adjacent local
  hulls and survive partial redundant identities until global hull facets or
  branching are supplied;
* exact local facet generation grows quickly and the joint-pair facet
  enumeration was already too large for the time budget (V-rep proxy used);
* a single exact global hull block is compact only because the toy has 7
  feasible scalars (`b=3`); it is not a compact family for general `b`.

Therefore this hierarchy does **not** yield evidence for a compact integral
extended formulation of inverse scalar multiplication; the negative/stopped
outcome is recorded. **Caveats:** the elliptic toy is index-encoded (actual
`E(F_5)` group table and curve equation verified, but not bit-level field
arithmetic); joint pair/global facets are exact V-representation blocks, not
enumerated H-descriptions; only tiny 2-4 input-bit gadgets and `b=3` are tested;
the 2x2 multiplier facet count is from a separate diagnostic not rerun in the
final script; `L1b`'s `t=0` fractional slice is certified by range tests while
its plain feasibility B&B can return an integral point; and B&B minimum depth
is defined over fractional coordinates of the returned exact LP point
(standard fractional branching). No general lower bound, no extension-complexity
theorem, and no `O(n^(1/3))` claim is made.

---

## 5. File list and reproduction

* `INTEGRAL_EXTENDED_FORMULATIONS_OPTION.md` — this report.
* `integral_extended_formulations_toy.py` — deterministic pure-Python exact study.
* `integral_extended_formulations_output.txt` — captured output of the command
  `cmd /c "python integral_extended_formulations_toy.py > integral_extended_formulations_output.txt"`
  (ASCII, seed `20261215`, measured 80.69 s; deterministic results).

## Audit note (`INTEGRAL_EXTENDED_FORMULATIONS_AUDIT.md`, negative toy/stopping stands)

Pure Fraction/integer; rerun84.59s wall(script84.40 vs stored80.69),149 lines
substantive identical; exact LP self-test24/48/0 plus audit200/400/0; tables/
counts/witnesses/chain/B&B/controls match; 63-facet T² count recomputed and all
14 CT points vertices (T and T²); global hull7pts/dim6/6 identities/7 facets
verified, L2f x-projection=global hull; V-rep blocks exact;2x2 multiplier facet
count unverified/not rerun. Corrections:
1. FA OR block is3-pattern not full4-pattern OR hull; FA_local is strengthened
   reachable-state projection not literal XOR/AND/OR hull intersection; reported
   numbers reproduce, both1/2 and2/3 witnesses satisfy full OR, same32-objective
   counts, but global relaxations differ; conclusion unaffected.
2. Sec1.2 P_A subset P_loc false literally for proper gate subsets; define P_A
   as replacing A individual hulls by joint hull while retaining other local hulls.
3. Sec1.3 |X_Q|=2^{Theta(b)} overbroad for fixed target slices (toy size1);
   exponential applies full graph/partial slices/V-rep blocks.
4. Gap formula at X_Q empty undefined (-inf-(-inf)); restrict to nonempty or convention.
5. B&B nodes11/13 are distinct memoized subproblems solved in min-depth search,
   not final tree nodes; actual depth1 optimal tree3 nodes(root+2 leaves); B&B
   finds certified integral point; slice integrality certified Sec3.1 range tests.
6. Sec3.1 wording wrongly implies CT_E5_T not facet-enumerated/V-rep; it is
   facet-enumerated with reconstruction skipped(skiplarge C(74,7)); all points
   vertices by audit rank check.
7. Reporting fixes: only one integer-infeasible FA prefix tested;112 per level
   (448 across4); c1_1=c1_2=0 labeling-specific (WCHECK sound via affine c1 in
   checked s0);0.04-0.07s/solve and few-MB unmeasured estimates; S should specify
   coefficient/bit-length encoding; stopping clause is facet/preprocessing cost
   not exhaustive branching(depth1 shallow), pair-hull facet enumeration not
   attempted(C(28,11)=21,474,180 candidates). RESEARCH_LOG Sec.157 same wording.
