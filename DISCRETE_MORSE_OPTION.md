# Cancellation of CNF clause-violation intersections by IE-compatible discrete Morse matching — exact tiny study

**Status: negative/limited finite result for Priority 7 of `CODEX_NEXT_IDEAS_6.md`; no `O(n^(1/3))` / ECDLP claim. No existing workspace file was modified; only the three named deliverables were created.**

This is the smallest exact falsifiable study requested by Priority 7 ("Cancellation of partial assignments by discrete Morse theory") and the accounting standard of Sec. 3. Everything reported below is computed exactly by `discrete_morse_toy.py`; the saved run is `discrete_morse_output.txt` (command `python discrete_morse_toy.py`, runtime **4.369 s**, Python 3.13.14/win32, standard library only, fixed seeds, deterministic search). Exact inclusion-exclusion is restricted to formulas with `m <= 12` clauses (`2^m <= 4096` subsets); exact acyclic-matching search is restricted to fibers of size `<= 12` (deterministic node cap `300000`; never reached in the saved run).

**Verdict in one paragraph.** The exact inclusion-exclusion sum can indeed be compacted by an acyclic, intersection-preserving matching: matched pairs of consistent clause-violation subsets with the *same* restricted pinned assignment have equal magnitude and opposite sign, and the remaining critical cells sum exactly to `N_valid` on all 15 base instances and all 105 base-plus-pin runs (every one checked against brute force). Redundant affine controls do collapse to a small polynomial-size family: with `m=12`, `2^12=4096` raw subsets, distinct intersections `D=2,3,13` and exact critical counts `K=2,3,2`, while `N_valid` is the known `32,8,2048`. But discovering that cancellation in the exact implementation still visits all `2^m` subsets (cost ratio up to `2^m/D = 2048`); the small critical set exists only because the redundancy is structurally transparent, not because a public matching rule generated it cheaply. On tiny arithmetic gadgets and complete inverse circuits (`m=6..9`), there is essentially no cancellation: `D=11..21`, `K=11..16`, even when the inverse has a unique witness `N_valid=1`. On random/negative controls, `D` and `K` are large (`D=27..50`, `K=24..43` at `m=10..12`, tiny `b`), and the planted-unique formula with `N_valid=1` still has `24` critical cells. Deterministic pivot rules are always acyclic but are not optimal in general (`pivot_first` misses the exact minimum in `44/105` runs; `pivot_best` in `14/105`, where exhaustive tiny search improves it, e.g. `18 -> 16`). The lexicographic greedy rule often matches the exact count but is cyclic in `29/105` runs and is therefore not a valid discrete Morse matching. Scalar-prefix pins reduce the counts but do not improve the asymptotic picture: the cost condition `C_matching + C_enumeration <= B^{1+o(1)}` is not met by naive full-subset discovery, and the stopping rule is triggered for general formulas.**

---

## 1. Formalization

### 1.1 CNF, violation events, and fixed partial assignments

Let variables be `x_0,...,x_{b-1} in {0,1}` and let a CNF have clauses `C_1,...,C_m`. Define the violation events

```
A_i = { x in {0,1}^b : C_i(x) = false }.
```

To falsify `C_i`, every variable in `C_i` is forced: a positive literal `x_v` forces `x_v=0`, and a negative literal `not x_v` forces `x_v=1`. Write `pins(C_i)` (or `pins(i)`) for this partial assignment. If `C_i` is tautological then `A_i` is empty (`pins(i)` is inconsistent); no such clause is used below.

For `S subseteq [m]`, write `pins(S) = union_{i in S} pins(i)`. Then

```
intersection_{i in S} A_i = {x : x extends pins(S)}  if pins(S) is consistent,
                          = empty                    otherwise,
|intersection_{i in S} A_i| = 2^{b - |pins(S)|}      (consistent case).
```

Inclusion-exclusion gives

```
N_valid = sum_{S subseteq [m]} (-1)^{|S|} |intersection_{i in S} A_i|
        = sum_{S consistent} (-1)^{|S|} 2^{b - |pins(S)|}.
```

For a partial-assignment pin `Q` (conditioning on a scalar prefix or on output bits), replace `A_i` by `A_i cap [Q]`, drop subsets inconsistent with `Q`, and replace `pins(S)` by `pins(S) union Q` when compatible:

```
N_valid(Q) = sum_{S: pins(S) compatible Q} (-1)^{|S|} 2^{b - |pins(S) union Q|}.
```

Grouping subsets with the same restricted pinned assignment `p = pins(S) union Q` gives

```
w_Q(p) = sum_{S: pins(S) union Q = p} (-1)^{|S|},
N_valid(Q) = sum_p w_Q(p) 2^{b - |p|}.
```

The `w_Q(p)` are the contribution multiplicities / weights of distinct intersections.

### 1.2 Partially ordered intersection complex

Let

```
K_Q = { S subseteq [m] : pins(S) is consistent and compatible with Q }.
```

Because any subset of a consistent set of clause pins is consistent, `K_Q` is a simplicial complex on the `m` clause vertices; its face poset is ordered by inclusion. For each face `S`, its pinned intersection is `p_Q(S) = pins(S) union Q`, its sign is `(-1)^|S|`, and its inclusion-exclusion weight is

```
c_Q(S) = (-1)^|S| 2^{b - |p_Q(S)|}.
```

A Hasse edge connects `S` to `S union {i}` (`i not in S`). The **fiber** of a distinct intersection `p` is

```
F_p = { S in K_Q : p_Q(S) = p }.
```

### 1.3 IE-compatible acyclic matching and critical cells

An **IE-compatible matching** is a set of disjoint Hasse edges `(S, S union {i})` such that

```
p_Q(S) = p_Q(S union {i}).
```

The two cells then have opposite signs and equal intersection size, so their contributions cancel exactly:

```
c_Q(S) + c_Q(S union {i}) = 0.
```

Each matched edge therefore lies inside one fiber `F_p`. The matching is **acyclic** if, after orienting unmatched Hasse edges upward and matched edges downward, the resulting directed graph has no directed cycle. Unmatched faces are the **critical cells**. Because matched pairs cancel,

```
N_valid(Q) = sum_{S critical} (-1)^{|S|} 2^{b - |p_Q(S)|}.
```

This is a weighted discrete Morse cancellation: the discrete Morse matching removes pairs with opposite contributions; its critical cells are the surviving inclusion-exclusion terms. Any matching (even cyclic) that pairs equal-intersection cells still cancels pairwise in the alternating sum; acyclicity is what makes it a valid discrete Morse matching and gives the usual critical-cell interpretation.

**Fiber decomposition.** Because matched edges preserve `p`, while unmatched Hasse edges only increase pins (`p_Q(S) subseteq p_Q(S union {i})`), every directed cycle stays inside one fiber. Hence a matching is acyclic iff its restriction to every fiber `F_p` is acyclic, and exact minima sum over fibers.

**Lower bound.** Every matched pair contains one even and one odd cell, so the signed sum of the critical cells in `F_p` equals `w_Q(p)`. Therefore every fiber must leave at least

```
|w_Q(p)|
```

critical cells, and every matching leaves at least `sum_p |w_Q(p)|` critical cells in total. If a deterministic matching attains this bound, it is exactly optimal.

### 1.4 Why weight-preserving matching matters

The full simplex on all clause subsets has matchings pairing `S` with `S union {i}` even when adding `i` adds new pins, but such a pair has unequal contributions `2^{b-|p_S|}` and `2^{b-|p_{S union i}|}` and does not cancel. Restricting matched edges to equal restricted intersections is necessary for pairwise cancellation of the inclusion-exclusion contributions. It also means the matching cannot cancel the empty face with a single clause face merely because a simplex has a perfect matching: when adding the clause changes the pinned assignment, that edge is forbidden. In the positive controls the empty cell remains isolated as a critical cell.

---

## 2. Exact algorithm and deterministic public rules

For each formula, `discrete_morse_toy.py` enumerates all `2^m` clause subsets, computes `pins(S)` by DP over subsets, records `None` for inconsistent subsets, groups consistent subsets by `p_Q(S)`, and computes every `w_Q(p)` and contribution `w_Q(p) 2^{b-|p|}`. It compares that exact IE sum against brute-force enumeration of all `2^b` assignments in the pinned cube.

For each fiber `F_p`, it builds the Hasse edges and compares four deterministic public rules that use only the clause list and the pinned assignment `p`:

1. **`pivot_first`**: choose the smallest clause `c` whose violation pins are contained in `p`; match every `S in F_p` lacking `c` with `S union {c}`. This is always an acyclic matching (toggling one fixed redundant clause cannot participate in a directed cycle), but may leave more critical cells than necessary.
2. **`pivot_best`**: among all clauses redundant at `p`, choose `c` maximizing the number of matched pairs (minimizing unmatched cells; ties by index); same acyclic toggle construction.
3. **`greedy_asc`**: greedily match Hasse edges in lexicographic order of the smaller face and clause; acyclicity is checked afterwards. In some instances this matching is cyclic and therefore is reported as **not** a valid discrete Morse matching even though its pairwise cancellation still gives the correct numerical IE sum.
4. **`greedy_desc`**: greedy matching with edges ordered by decreasing size of the smaller face, then lexicographically; acyclicity is checked afterwards.

**Exact minimum critical count.** Per fiber, the lower bound is `|w_Q(p)|`. If `pivot_best` attains the bound, optimality is immediate (`0` DFS nodes). Otherwise, if the fiber has at most 12 cells, an exhaustive branch-and-bound DFS enumerates matchings, checks acyclicity at leaves, and returns the exact minimum. If a fiber had exceeded the size or node limits it would be marked non-exact; in the saved run every base and pin fiber is exact (`any exact flag false = False`; the DFS ran in `14/105` base-plus-pin runs, using `88` nodes total; maximum unsolved fiber size `0`).

For every critical-cell list, the script independently checks that the signed critical contributions sum to `N_valid` and that `N_valid` equals the brute-force witness count.

---

## 3. Results

All numbers below are from `discrete_morse_output.txt`, Part A (no pin `Q`). "Cells" = consistent subsets; `D` = distinct intersections; `K` = exact minimum number of critical cells.

### 3.1 Positive controls: redundant easy affine constraints

| scenario | b | m | raw `2^m` | consistent cells | D | `sum|w|` | exact K | pivot_first | pivot_best | greedy_asc (acyclic?) | greedy_desc | `N_valid` IE = brute force |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| `P1_unit_dup12` (`x0=1` repeated 12x) | 6 | 12 | 4096 | 4096 | 2 | 2 | 2 | 2 | 2 | 2 (False) | 2 | 32 |
| `P2_xor_dup6x2` (`x0=x1`, two clauses each 6x) | 4 | 12 | 4096 | 127 | 3 | 3 | 3 | 3 | 3 | 3 (False) | 3 | 8 |
| `P3_unit_subsumed_chain12` (`x0=1` plus chain `x0∨...∨xj`) | 12 | 12 | 4096 | 4096 | 13 | 2 | 2 | 2 | 2 | 2 (True) | 2 | 2048 |

Details:

* **P1**: fibers `[1,4095]`; critical cells exactly `[empty, {first clause}]`; `sum|w|*2^(b-|p|)=96` before cancellation; `N_valid=32=2^5`.
* **P2**: fibers `[1,63,63]`; critical cells e.g. `[empty, one type-1 clause, one type-2 clause]`; `sum|w|*2^(b-|p|)=24`; `N_valid=8=2^3`.
* **P3**: fibers `[1,1,2,4,8,16,32,64,128,256,512,1024,2048]`; two nonzero-weight fibers (`w=1` at empty, `w=-1` at the `x0=0` fiber); exact critical cells `[empty, {unit clause}]`; `sum|w|*2^(b-|p|)=6144`; `N_valid=2048=2^11`.

These controls show the intended positive phenomenon: a redundant formula with `m=12` and thousands of consistent subsets has a **polynomial distinct-intersection complex** (`D=2,3,13`) and exact critical count `K=2,3,2`. The lower bound `sum|w|` is attained by the simple pivot rule, and the remaining critical contributions reproduce the known affine count.

### 3.2 Arithmetic gadgets and tiny complete inverse circuits

`G1` is a half adder `s=a XOR b`, `c=a AND b` (`a=0,b=1,s=2,c=3`). `G2` is a 2-bit incrementer `y=x+1 mod 4` (`y0=NOT x0`, `y1=x1 XOR x0`). `G3` is the toy scalar map `y=-x mod 4` on `Z/4` (`y0=x0`, `y1=x1 XOR x0`). Pinned inverse circuits append output unit clauses to the CNF (`m` includes them).

| scenario | b | m | raw `2^m` | consistent cells | D | `sum|w|` | exact K | pivot_first | pivot_best | greedy_asc (acyclic?) | greedy_desc | `N_valid` IE = BF |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| `G1_half_adder` (unpinned) | 4 | 7 | 128 | 15 | 13 | 13 | 13 | 15 | 13 | 13 (True) | 13 | 4 |
| `G1_ha_inv_c1_s0` (`s=0,c=1`) | 4 | 9 | 512 | 38 | 21 | 16 | 16 | 32 | 18 | 16 (True) | 16 | 1 |
| `G1_ha_inv_c0_s1` (`s=1,c=0`) | 4 | 9 | 512 | 45 | 21 | 11 | 11 | 45 | 11 | 11 (False) | 11 | 2 |
| `G2_incrementer_unpinned` | 4 | 6 | 64 | 11 | 11 | 11 | 11 | 11 | 11 | 11 (True) | 11 | 4 |
| `G2_incrementer_inv_y00` (`y=00`) | 4 | 8 | 256 | 31 | 18 | 11 | 11 | 25 | 11 | 11 (True) | 11 | 1 |
| `G3_Z4_scalar_neg_inv_Q1` (`y=1`) | 4 | 8 | 256 | 31 | 18 | 11 | 11 | 25 | 11 | 11 (True) | 11 | 1 |

Observations:

* There is essentially **no cancellation beyond the lower bound** on these tiny circuits: `K = sum|w| = 11..16`, close to `D = 11..21`. The half-adder inverse has `D=21`, `K=16` for a unique input witness `N_valid=1`; `G2`/`G3` inverse circuits have `D=18`, `K=11`, `N_valid=1`.
* `G1_ha_inv_c1_s0` is the one base instance where `pivot_best` is not optimal (`18` critical cells versus exact `16 = |w|` lower bound); exhaustive DFS over the small fibers (5 nodes) finds `16`. Thus small critical sets/optimal matchings can require search beyond the simplest deterministic pivot rule.
* The circuit clause counts are `6..9` even for 1-bit arithmetic and 2-bit toy scalar maps; a 2-bit ripple adder or a larger scalar multiplication circuit would already exceed the `m <= 12` exact-IE limit. This is a hard size restriction, not an extrapolation.

### 3.3 Negative / random controls

| scenario | b | m | raw `2^m` | consistent cells | D | nonzero `w` | exact K | pivot_first | pivot_best | greedy_asc (acyclic?) | greedy_desc | `N_valid` IE = BF |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| `N_random_3sat_b6_m10_s101` | 6 | 10 | 1024 | 63 | 29 | 29 | 31 | 43 | 31 | 31 (False) | 31 | 22 |
| `N_random_3sat_b6_m12_s202` | 6 | 12 | 4096 | 59 | 29 | 27 | 29 | 37 | 29 | 29 (False) | 29 | 10 |
| `N_random_3sat_b7_m12_s303` | 7 | 12 | 4096 | 67 | 50 | 43 | 43 | 57 | 43 | 43 (True) | 43 | 25 |
| `N_planted_unique_3sat_b5_m12` (unique `10110`, seed 504) | 5 | 12 | 4096 | 32 | 27 | 24 | 24 | 28 | 24 | 24 (True) | 24 | 1 |
| `N_parity_flat_odd_forbid_b4_m8` | 4 | 8 | 256 | 9 | 9 | 9 | 9 | 9 | 9 | 9 (True) | 9 | 8 |
| `N_unsat_all8_b3_m8` | 3 | 8 | 256 | 9 | 9 | 9 | 9 | 9 | 9 | 9 (True) | 9 | 0 |

The random formulas have many consistent intersections relative to their tiny sizes (`D=27..50`), and critical counts are large (`24..43`). The planted-unique formula has a single valid witness yet `D=27` and `K=24`, confirming the Priority 7 warning that a small final count does not imply a small residual critical set. The parity-flat and unsat controls consist of disjoint full-assignment violation singletons; every nonempty subset with two clauses is inconsistent, so there is nothing to pair and `K=D=9`. In the unsat control `N_valid=0`, yet nine critical cells remain.

### 3.4 Deterministic rule comparison and exact search

Across all base plus pin runs (`15 * 7 = 105` runs):

* `pivot_first` is acyclic in every run but differs from the exact minimum in **44/105** runs (always leaving more critical cells on the circuits and some random pins).
* `pivot_best` is acyclic in every run and differs from exact in **14/105** runs, where exhaustive tiny search improves it (e.g. `G1_ha_inv_c1_s0` base `18 -> 16`; pinned variants `11 -> 9`, `8 -> 6`, etc.).
* `greedy_asc` equals the exact `K` in these runs but is **cyclic in 29/105** runs (e.g. P1, P2, `G1_ha_inv_c0_s1`, random base cases), so it is not a valid discrete Morse matching as written; its numerical sum still matches because every matched pair cancels.
* `greedy_desc` is acyclic and attains the exact `K` in all 105 runs for these tiny instances; this is a finite observation, not a general theorem.

Exact minimum counts are certified on all 105 runs: `base+pin runs=105; runs where exact DFS search ran=14; total exact DFS nodes=88; max unsolved fiber size=0; any exact flag false=False`. The DFS limit was fiber size `<= 12`, node cap `300000`; larger fibers were solved only when `pivot_best` met the lower bound `|w|` (e.g. P1's 4095-cell fiber and P3's 2048-cell fiber), which is an optimality certificate.

### 3.5 Scalar-prefix / pin stability

Every scenario has 7 pin variants: no pin, one-bit prefix pins, and two-bit prefix pins (for circuits, output or input scalar bits; for positive controls, high/free scalar bits; for random CNFs, high bits). Full per-run lines are in `discrete_morse_output.txt`, Part B. Ranges:

| scenario | D range | exact K range | `N_valid` range | all witness checks pass |
|---|---:|---:|---:|---|
| `P1_unit_dup12` | 2..2 | 2..2 | 8..32 | True |
| `P2_xor_dup6x2` | 3..3 | 3..3 | 2..8 | True |
| `P3_unit_subsumed_chain12` | 11..13 | 2..2 | 512..2048 | True |
| `G1_half_adder` | 3..13 | 3..13 | 0..4 | True |
| `G1_ha_inv_c1_s0` | 4..21 | 4..16 | 0..1 | True |
| `G1_ha_inv_c0_s1` | 4..21 | 4..11 | 0..2 | True |
| `G2_incrementer_unpinned` | 4..11 | 3..11 | 1..4 | True |
| `G2_incrementer_inv_y00` | 4..18 | 4..11 | 0..1 | True |
| `G3_Z4_scalar_neg_inv_Q1` | 4..18 | 4..11 | 0..1 | True |
| `N_random_3sat_b6_m10_s101` | 4..29 | 4..31 | 1..22 | True |
| `N_random_3sat_b6_m12_s202` | 8..29 | 8..29 | 1..10 | True |
| `N_random_3sat_b7_m12_s303` | 12..50 | 9..43 | 6..25 | True |
| `N_planted_unique_3sat_b5_m12` | 8..27 | 6..24 | 0..1 | True |
| `N_parity_flat_odd_forbid_b4_m8` | 3..9 | 3..9 | 2..8 | True |
| `N_unsat_all8_b3_m8` | 3..9 | 3..9 | 0..0 | True |

Pinning can collapse fibers (`P3` `D=13 -> 11`, `G1` `D=13 -> 3`), make compatible subsets fewer, or produce inconsistent/empty pinned instances (`N_valid=0` with remaining critical cells; e.g. half-adder pin `(s,c)=(1,1)` is impossible yet has `D=5`, `K=5`). The positive controls' `D` and `K` are stable across these pins; the inverse circuits remain at `K=4..16` on tiny `b=4`; random controls fluctuate with the pin pattern but stay large. Stability of a small `K` is therefore tied to the redundant/affine structure, not to pinning alone.

---

## 4. Cost accounting and stopping rule

For the full problem, Sec. 3 of `CODEX_NEXT_IDEAS_6.md` requires

```
T_total = C_setup + (C_instance + C_solve + C_decode + C_verify)/s
        <= 2^{b/3 + o(b)} = n^{1/3 + o(1)} = B^{1+o(1)}.
```

For the Morse/inclusion-exclusion component, let `K` be the number of surviving critical contributions and `C_matching, C_enumeration` the actual costs of discovering the matching and enumerating the critical set (including representation/setup inside `C_setup` or `C_instance`):

```
T_M = C_matching + C_enumeration + K * poly(b).
```

If recovery uses one conditional count per scalar bit, the last term must be charged `b` times (or the whole per-count work multiplied by `b`):

```
T_M^{(b)} = C_matching + C_enumeration + b * K * poly(b).
```

The requirement is stronger than a small `K`:

```
C_matching + C_enumeration <= B^{1+o(1)}   and   b * K * poly(b) <= B^{1+o(1)}.
```

**What the tiny study shows about this cost.**

* In the exact implementation, discovery of the complex costs `2^m` subset evaluations for every scenario, regardless of how small `K` is. For the positive controls, `2^m=4096` while `D=2,3,13` and `K=2,3,2` (ratios `2^m/D = 2048, 1365, 315`). The critical set is small **after** exhaustive subset enumeration; there is no public rule in the experiment that reaches the small critical set without traversing the matched region. For `P1` and `P2` the `m` clauses are duplicates; for `P3` they follow an obvious chain. Those are special compressed descriptions supplied by the experimenter, not a general public algorithm for enumerating distinct intersections. If `m` scales with circuit size, `2^m` fails the budget even when `K` is a constant.
* On the tiny arithmetic gadgets and inverse circuits, `D` and `K` are already `11..21` with only `m=6..9` and `b=4`; naively extending the CNF to a larger arithmetic width increases both `m` and the number of distinct intersections, with no observed cancellation toward a small residual. Even the unique-witness inverse circuits leave `K=11..16` critical cells, so `K` is not tracking the number of witnesses.
* Random/negative controls show `D=27..50` and `K=24..43` for `m=10..12`, `b=5..7`; the planted-unique instance has `N_valid=1` and `K=24`. Thus both the matching/enumeration side and the surviving-region side grow with formula width in the negative controls, and there is no evidence that a surviving region can be generated output-sensitively without traversing a matched region of comparable or larger size.
* The exact minimum `K` sometimes requires search beyond the cheapest public pivot rule (`pivot_best` misses the optimum in 14/105 runs; exhaustive DFS finds it using 5 nodes on the base `G1_ha_inv_c1_s0`). A small critical set discovered only by exhaustive matching over exponential subsets or matchings has no algorithmic advantage: the search itself is part of `C_matching + C_enumeration` and was only affordable here because `2^m <= 4096` and fibers were tiny.
* Scalar-prefix pins (`105` runs) do not alter the conclusion: the complex can shrink under pins, but there is no rule that uses prefix pins to make both matching discovery and the surviving region subexponential while preserving the exact count. Some pinned instances are inconsistent (`N_valid=0`) while still carrying critical cells (`K>0`), so zero witnesses do not mean zero cancellation work.

**Stopping rule.** Priority 7 says: stop if matching discovery visits essentially the entire contribution space, or if the surviving region grows exponentially with arithmetic width. Both conditions are met by the exact study on general formulas: the implemented matching discovery visits every consistent subset (`2^m` raw subsets; up to `4096` here) and on random/negative instances the surviving critical region `K` is comparable to `D` and grows with the tiny width. The positive affine controls survive only because their redundancy is explicitly duplicate/subsumed and their distinct-intersection complex is supplied in compressed form; no public construction was found that discovers and certifies that compression within budget in general. **Stop this direction as an `O(n^{1/3})` mechanism unless a genuinely public, non-exhaustive enumeration of distinct intersections and of critical cells achievable within `B^{1+o(1)}` is supplied.**

---

## 5. Caveats and scope

* **Finite toy scope.** All formulas have `m <= 12` clauses and `b <= 12` variables (`b=4` for all circuits); brute force over `2^b` assignments is affordable. Larger circuits (e.g. 2-bit ripple carry adders with Tseitin clauses, multi-bit multipliers, actual elliptic scalar multiplication circuits) exceed the exact inclusion-exclusion limit here and are **not** tested; extrapolation from `b=4` is not justified.
* **No elliptic-curve or complexity claim.** The arithmetic gadgets and inverse circuits are tiny Boolean/CNF toys; the "toy scalar" `G3` is negation on `Z/4`, not scalar multiplication on an elliptic curve. There is no `O(n^{1/3})` algorithm and no ECDLP claim in this study.
* **IE-compatible vs general discrete Morse.** The matching is deliberately restricted to equal restricted intersections so that paired contributions cancel pairwise. General discrete Morse matchings can pair faces with unequal weights, but then the difference must be carried as a residue and no longer gives exact cancellation of IE terms. The exact minima reported are for the IE-compatible class on the fibers; the lower bound `sum|w|` and exhaustive DFS certify them for the tested tiny fibers only.
* **Positive controls are structured.** `P1`, `P2`, `P3` have duplicate/subsumed clauses with a small number of distinct intersections. Their polynomial `D` and constant `K` are real exact facts, but they do not imply that an arbitrary redundant arithmetic CNF has a polynomially enumerable distinct-intersection complex. In those controls the raw subset count is still exponential (`4096`) and the study's implementation still paid it.
* **Deterministic observations are empirical.** The facts "`greedy_desc` was optimal on all 105 runs" and "`pivot_best` missed exact in 14/105" are finite observations on these formulas, not general matching theorems. The exact DFS cap (`fiber<=12`, `300000` nodes) could in other examples mark fibers non-exact; here no fiber was left unsolved.
* **Brute-force witness verification.** Every IE value and every critical-cell sum was checked against brute-force enumeration of all assignments in the relevant pinned cube; all `15` base and `105` pinned runs matched. This validates the implementation and the cancellation identity on the tiny instances, not any asymptotic claim.

---

## 6. Deliverables and reproducibility

* `DISCRETE_MORSE_OPTION.md` — this report.
* `discrete_morse_toy.py` — deterministic standard-library implementation (fixed seeds; exact IE; fiber matching; exact DFS; pin suite; brute-force witness check).
* `discrete_morse_output.txt` — saved output of `python discrete_morse_toy.py` (run from `workspace`, runtime **4.369 s**, 391 lines).

No existing workspace file was modified.

## Audit note (`DISCRETE_MORSE_AUDIT.md`, negative/stopped stands, no math/implementation error)

All422 deterministic output lines reproduced except runtime4.87-7.02s vs4.369s;
independent recomputation all105 total runs(15 base+90 pinned) matched0 mismatches:
IE=brute,exact critical sums,rule sums,matching validity/acyclicity,K exact; K=sum|w|
all105;DFS14/88 nodes/no unsolved; pivot_first gaps44/105,pivot_best14/105,
greedy_asc=K but cyclic29/105,greedy_desc exact acyclic105/105. Accounting/caveats/
positive-control structure/no O(n^(1/3)) sound. Corrections wording/traceability:
1. Run count105 total=15 base+90 pinned not "15 base and105 pinned"(report/Sec196).
2. Aggregates14,29,105 not printed in saved output; Part C44 combined gap excluding
   pivot_best; Part B ok omits rule_sums_match.
3. Saved output423 total lines(391 nonblank) not391.
4. Sec3.5 P3 D not stable pins(13->11); pinned random K4..9 so "stay large"
   overstated.
5. Stopping second disjunct ("surviving region grows exponentially with width")
   not established m<=12/b4..7; stop justified by exhaustive2^m discovery/no cheap
   enumeration.
6. Sec196 clarify positive-control rules attain K per fiber; gap is discovering
   fibers/critical cells without exhaustive subset enum; D27-50/K24-43 excludes
   parity/unsat D=K9. No O(n^(1/3))/ECDLP claim.
