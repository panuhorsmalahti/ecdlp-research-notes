# Restricted reversible synthesis / pebbling for fixed arithmetic architectures — exact tiny study

**Status: negative finite result for schedule-only optimization; no general reversible-circuit lower bound and no `O(n^(1/3))` / ECDLP claim.**

This is the smallest exact study requested by Sec. 5C of `CODEX_NEXT_IDEAS_5.md` (Priority 2 reopening), using the audit findings of `REVERSIBLE_GARBAGE_OPTION.md` / `REVERSIBLE_GARBAGE_AUDIT.md` and the research log through Sec. 174. Everything below is computed exactly by `reversible_pebbling_toy.py`; the saved run is `reversible_pebbling_output.txt` (command `python reversible_pebbling_toy.py`, runtime **12.504 s**, Python 3.13.14/win32, standard library only, fixed seeds). No existing workspace file was modified; only the three named deliverables were created.

**Verdict in one paragraph.** For a fixed reversible arithmetic DAG with *no* input-clearing gates, every legal pebble/uncomputation schedule leaves all input bits live, so the number of reachable terminal garbage states is exactly `|G| = n` for every reachable terminal configuration, at every workspace budget; optimizing schedules changes only workspace, reverse/recomputation cost, and live garbage wire count `a` (by adding/removing redundant workspace pebbles), never `|G|`. Exact BFS/Dijkstra/ minimax searches over 4,096–131,072 configurations for 3- and 4-bit adders, a 2-bit multiplier, and toy scalar chains confirm this. A verifiable `|G| < n` becomes possible only when the architecture contains an explicit **clearing gate** (an inverse/cleanup operation with charged synthesis): with supplied clearing controls, 3-bit addition reaches `|G|=8` (the exact info-theoretic fiber lower bound) and 2-bit multiplication reaches `|G|=7`; planted affine word controls reach `|G|=2^{floor(b/3)}` (`2,2,4,4,8` for `b=4,5,6,8,10`) with compact formula `C_synth` because the planted map is affine; toy scalar chains reach `|G|=1` only by a `dlog` lookup table (`C_synth` includes `2 n b` table bits). Such compact-garbage schedules require keeping the clearing controls live (a small workspace increase in the budget sweep: e.g. ADD3 compact jumps from `|G|=64` at peak 12 to `|G|=8` at peak 13). Random-permutation controls with random clearing tables never become compact: minimum `|G|` is `9/16, 20/32, 42/64, 163/256` (still `Theta(n)`), and the cost objective favours the no-clear schedules anyway. Exact chain pebbling for `L=1..12` shows the expected workspace-vs-recomputation tradeoff (minimum peak pebbles `1,2,2,3,3,3,3,4,4,4,4,4`; recomputation appears at `L=7,10,11,12`). Full search for the 30-node 3-bit multiplier DAG is marked partial: its configuration universe is `2^30 = 1,073,741,824`. The stopping rule is triggered for schedule-only optimization: it reduces workspace/recomputation, while `|G|` remains `n` unless a clearing/inverse map is supplied and paid for.

---

## 1. Formal model

### 1.1 Fixed reversible Boolean/word architecture

Fix a finite valid input domain `K ⊆ {0,1}^b` with `n = |K|` (full cube for Boolean arithmetic; `K={0,…,n-1}` for the order-`n` toy scalar chains). An architecture `A` consists of:

* `b` input bit wires `x_0,…,x_{b-1}`;
* `m` compute registers `v = 0,…,m-1` with bit widths `w_v`, each with dedicated target wires initialized to `0`;
* `q` clearing gates `c = 0,…,q-1` targeting subsets `T(c)` of the input bits;
* a designated output set `O ⊆ {0,…,m-1}` of compute registers.

Each compute register is a node of a **dependency DAG**: it has parents `P(v)` drawn from input bits and earlier compute nodes, and an explicit Boolean/word function

```
f_v : product of parent register values -> {0,1}^{w_v}.
```

Its reversible gate is the XOR-into-clean-target involution on the physical wires

```
G_v : wire_v <- wire_v XOR f_v(control wires),        cost w_v bit-gates.
```

Each clearing gate has compute-node controls `ctrl(c) ⊆ compute nodes` (nodes, not input bits, for clean involution semantics) and an explicit function

```
h_c : product of ctrl(c) values -> {0,1}^{|T(c)|},
G_c : x_i <- x_i XOR bit_j(h_c(controls)) for i = T(c)_j,   cost |T(c)| bit-gates.
```

A gate is **elementary** if it is a fixed small Boolean gate (AND/OR/XOR/NOT; `table_bits=0`) or a compact arithmetic word formula (cost `w` bit-gates). A **table-defined** gate is charged explicit table storage `table_bits` as well; this is the declared cost convention, not a hardware lower bound. Thus

```
C_synth = sum_v w_v + sum_c |T(c)| + sum_gate table_bits
        = gate_bit_cost + table_bits_total.
```

The architecture is fixed before any target-dependent computation; its synthesis cost is always included in `T`.

### 1.2 Legal schedules = reversible pebble/uncomputation game

A schedule state is `(L,C)` where `L ⊆ compute nodes` is the set of currently **live/computed** compute registers and `C ⊆ clearing gates` is the set of currently applied clear gates. Start at `(∅,∅)`. For an input `x ∈ K`, let `h_{c,i}(x)` be bit `i` of `h_c` evaluated on the nominal control values at `x`; define the residual toggle of input bit `i` under `C` as

```
R_i(C,x) = XOR_{c in C, i in T(c)} h_{c,i}(x).
```

Input bit `i` is **available as its original value** iff `R_i(C,·) ≡ 0` on `K`; its current physical value is `x_i XOR R_i(C,x)`.

The four legal reversible moves and their bit costs are:

1. **compute/place node `v`** when `v∉L`, every node parent of `v` is in `L`, and every input parent of `v` is available (`R_i(C)≡0`). Toggle `wire_v` by `f_v`; state `L ← L ∪ {v}`; cost `w_v`.
2. **uncompute/remove node `v`** when `v∈L` and the same parent-availability condition holds. The same involution toggles `wire_v` back to zero; state `L ← L \ {v}`; cost `w_v`. (Children may remain live; reverse order will restore parents before uncomputing children.)
3. **apply clear gate `c`** when `c∉C` and all control nodes `ctrl(c) ⊆ L`. Toggle the target input bits by `h_c`; state `C ← C ∪ {c}`; cost `|T(c)|`.
4. **reverse clear gate `c`** when `c∈C` and `ctrl(c) ⊆ L`; toggle the same `h_c` back; state `C ← C \ {c}`; cost `|T(c)|`.

Because clearing controls are compute-node registers whose nominal functions `f_v` are unaffected by input-bit toggles, every move is an involution on the full physical bit state. The finite **configuration graph** has at most `2^{m+q}` states and is searched completely from `(∅,∅)`; a finite legal schedule is exactly a walk in this graph. Edges have positive bit cost and unit move cost, so shortest-path Dijkstra (bit cost, then moves), minimax Dijkstra (peak live bits, then cost/moves), and budget-restricted Dijkstra (`live_bits ≤ B`) cover all schedules for reachability and optimal cost even though raw sequences can contain arbitrary loops.

**Pebbling constraints made explicit.** A node may be toggled only when all its DAG parents are live/available (Bennett reversible-pebbling rule); no gate may use a cleared input bit whose residual is not zero as an original input; a clear gate may toggle only when its controls are live; input bits with `R_i(C)≡0` are available again. `recompute_steps` for a schedule = `(# node placements) − (# distinct nodes ever placed)`; `moves` = number of graph edges in the path.

### 1.3 Physical semantics, terminal garbage, injectivity

By induction on moves, at state `(L,C)` the physical wires hold

```
input bit i :  x_i XOR R_i(C,x)
compute v   :  f_v(x) if v∈L, else 0.
```

A terminal configuration is any reachable state with `O ⊆ L`. Its terminal physical state consists of:

* output registers `v∈O` holding `y(x)` (the output vector);
* every bit of every live non-output compute node `v∈L\O` (width `w_v`), **and**
* every input bit `i` whose current function `x_i XOR R_i(C,x)` is not identically zero on `K`.

Cleared-to-zero input bits (`current function ≡ 0`) are not garbage. Hence the **number of live garbage wires** is

```
a(L,C) = #{i : x_i XOR R_i(C,x) not ≡ 0 on K} + sum_{v in L\O} w_v,
```

and the **reachable terminal garbage state set** is

```
G_T = { g_T(x) : x ∈ K } ⊆ {0,1}^a,     |G| := |G_T|,
```

where `g_T(x)` is the tuple of those garbage bits. Ambiguous cases are kept separate: `a` is physical garbage width, `|G| ≤ min(n,2^a)` is the number of distinct reachable garbage states, and `2^a` is the ambient garbage space.

**Injectivity/correctness.** Every legal schedule is a product of involutions, hence a permutation of the full `b + Σw_v` wire state space. Since all non-live compute wires are zero at a terminal state, `(y(x), g_T(x))` is injective on `K` for every reachable terminal configuration. This was **checked exhaustively for all reachable terminal configurations** in every fully searched instance: the output prints `all_terminal_configs_checked_injective = #terminals of #terminals` (e.g. 256/256 for ADD3, 4096/4096 for ADD4, 768/768 for ADD3 compact). In addition, representative optimal/minimum-peak compact schedules were replayed at explicit gate level for every `x∈K`, and the recovery reverse test below was run exhaustively over all targets and exact garbage candidates when the pair count was within the stated cap. A `reverse_runs = 0` line in the output means that particular selected terminal exceeded the pair cap (20,000; 50,000 for random controls) and was skipped, not that zero checks were done elsewhere.

### 1.4 Enumeration, reversal, and the cost objective

Recovery for a target output `y` enumerates candidate garbage strings `g` from a `k`-independent list `L_list` covering `G_T`. For each candidate it constructs the terminal state with output wires `= y`, garbage wires `= g`, cleared input bits `= 0`, non-live compute wires `= 0`, applies the schedule's moves in reverse order, and accepts if the resulting state has all compute registers zero and input encoding in `K`. By bijectivity, the accepted candidates are exactly the valid preimages with that output and garbage (one if `F` is injective on `K`; all preimages in the output fiber for non-injective arithmetic). The reverse gate count equals the forward schedule's bit-gate cost because each gate is an involution.

Let:

* `S_g = |G|` (distinct reachable garbage states);
* `a` = live garbage bits; ambient candidates `= 2^a`;
* `C_synth` = architecture synthesis cost above (gate bit cost + table bits);
* `C_reverse = path_bitgates + c_test`, where `c_test = Σ_v w_v + b` is the input-slice test cost (all compute wires zero plus input-encoding check);
* `C_enum` = cost to generate/stream the candidate list and emit its values.

Two exact honest enumeration modes are reported:

```
T_amb  = C_synth + 2^a + 2^a * C_reverse
         (ambient list L_list={0,1}^a, C_enum=2^a; 2^a reverse runs)
T_scan = C_synth + (n*path_bitgates + |G|) + |G| * C_reverse
         (exact reachable image generated by scanning the n valid inputs with
          the forward schedule; C_enum=n*path_bitgates+|G|; |G| reverse runs)
T_best = min(T_amb, T_scan).
```

When `|G| = 2^a` (full-range garbage: ADD3 compact `8`, planted affine `2^r`, pure full-cube adders `2^b`), `T_amb = C_synth + |G| + |G| C_reverse` has exactly the requested form `C_synth + C_enum + |G| C_reverse`. For non-full-range garbage (e.g. MUL2 compact `|G|=7`, ambient `8`; pure scalar `|G|=n<2^b`), the exact-image form uses `|G|` reverse calls but its list generation is charged separately; the ambient form uses `2^a` candidates because wrong candidates still need reverse calls. This explicitly separates `C_enum`, list length, and `|G|`. Final verification `[k]G=Q` or output equality is absorbed in `c_test`/reported verification; memory is discussed in Section 5.

**Information-theoretic lower bound on `|G|`.** For any terminal garbage map `g` with `(F(x),g(x))` injective on `K`, every pair of inputs with the same output must receive distinct garbage values. The conflict graph is a disjoint union of cliques (the output fibers), so

```
|G| >= max_y |F^{-1}(y) ∩ K| =: M_F.
```

For injective `F` (scalar multiplication on `K`, planted affine permutations), `M_F=1`; for 3-bit addition (`a,b∈[0,7]`, sum `s`), `M_F=8` at `s=7`; for 2-bit multiplication, product `0` has 7 pairs, so `M_F=7`. This lower bound says nothing about `C_synth`, `C_enum`, or whether a given architecture can realize a minimizing `g`; those are the decisive costs in this study.

### 1.5 Relation to the P2 audit open question and why workspace reduction alone is insufficient

`REVERSIBLE_GARBAGE_AUDIT.md` left open whether a **non-generic coordinate-based** reversible Boolean circuit can realize scalar multiplication with terminal garbage `r ≤ b/3 + o(b)` and polynomial synthesis; it explicitly refused a general coordinate-circuit lower bound. Sec. 5C of `CODEX_NEXT_IDEAS_5.md` asks the narrower, precise question: for a **fixed reversible arithmetic architecture with a specified dependency DAG and permitted uncomputation operations**, what is the minimum reachable terminal garbage support under legal schedules? Our model answers that question exactly for the stated DAG/pebble class.

**Theorem (pure-pebbling invariant).** If `q=0` (no input-clearing gates), then for every legal schedule and every reachable terminal configuration `G_T` contains the projected input bits (all `b` input bits are untouched and live), so the `n` valid inputs give `n` distinct garbage tuples; hence `|G| = n` for every terminal schedule. Schedule optimization can only choose which non-output workspace nodes remain live and how much recomputation is used; it cannot reduce `|G|` below `n`.

This is why workspace reduction is insufficient: fewer live workspace wires (or lower peak pebbles) still leaves all `b` scalar/input bits in the terminal garbage, and the reverse algorithm must still scan `n` states. Reducing `|G|` requires changing the **architecture** by adding a valid clearing/inverse map (or exploiting a non-injective output with a synthesized cleanup map), whose `C_synth`, `C_enum`, and validity are separate costs. The planted controls show schedule search *detects* compact garbage when such a map is supplied; they do not provide a generic scalar-multiplication inverse. No lower bound for arbitrary coordinate circuits is claimed.

---

## 2. Implemented architectures and exact verification

All instances are compiled explicitly as DAG nodes with the gate constructors in `reversible_pebbling_toy.py`; arithmetic outputs are verified against the intended function on the whole valid domain before search. `m` = compute nodes, `q` = clearing gates, `C_synth = gate_bit_cost + table_bits`.

| family | instance | `b` | `n` | `m` | `q` | `C_synth` (gate+table bits) | configuration universe `2^{m+q}` | reachable | terminals |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| pure DAG | ADD3 (3-bit ripple-carry adder) | 6 | 64 | 12 | 0 | 12 (12+0) | 4,096 | 4,096 | 256 |
| pure DAG | MUL2 (2×2 schoolbook multiplier) | 4 | 16 | 8 | 0 | 8 (8+0) | 256 | 256 | 16 |
| pure DAG | ADD4 (4-bit ripple-carry adder) | 8 | 256 | 17 | 0 | 17 (17+0) | 131,072 | 131,072 | 4,096 |
| partial | MUL3 (3×3 expanded DAG) | 6 | 64 | 30 | 0 | 30 (30+0) | 2^30 = 1,073,741,824 | not searched | — |
| clearing control | ADD3 + G=a + clear H(s,G) | 6 | 64 | 13 | 1 | 411 (21+390) | 16,384 | 8,781 | 768 |
| clearing control | MUL2 + fiber-code G + clear H(p,G) | 4 | 16 | 9 | 1 | 239 (15+224) | 1,024 | 553 | 48 |
| scalar chain | SCALAR_n13 / 17 / 31 (encoded output E) | 4/5/5 | 13/17/31 | 5/6/6 | 0 | 72 / 115 / 185 | 32 / 64 / 64 | 32 / 64 / 64 | 16 / 32 / 32 |
| scalar + table | SCALAR_n13/17/31_DLOG | 4/5/5 | 13/17/31 | 5/6/6 | 1 | 128 / 205 / 345 | 64 / 128 / 128 | 56 / 112 / 112 | 32 / 64 / 64 |
| scalar + planted | SCALAR_n13/17/31_G1 | 4/5/5 | 13/17/31 | 6/7/7 | 1 | 129 / 206 / 346 | 128 / 256 / 256 | 88 / 176 / 176 | 48 / 96 / 96 |
| planted affine | PLANT_AFF_b4/5/6/8/10 | 4/5/6/8/10 | 16/32/64/256/1024 | 2 | 1 | 9 / 11 / 14 / 18 / 23 (table=0 formula gates) | 8 each | 5 each | 3 each |
| random negative | RAND_PERM_b4/5/6/8 no clear | 4/5/6/8 | 16/32/64/256 | 1 | 0 | 68 / 165 / 390 / 2056 (`n*b` table) | 2 | 2 | 1 |
| random negative | RAND_PERM same + random clear table | 4/5/6/8 | 16/32/64/256 | 1 | 1 | 136 / 330 / 780 / 4112 | 4 | 3 | 2 |

Details:

* **ADD3/ADD4** are expanded 2-input AND/OR/XOR ripple-carry DAGs (`s0 = a0⊕b0`, `c1=a0∧b0`, `t_i=a_i⊕b_i`, `s_i=t_i⊕c_i`, `g_i=a_i∧b_i`, `u_i=t_i∧c_i`, `c_{i+1}=g_i∨u_i`; `3` and `4` bits respectively, 12/17 nodes); outputs are sum bits and final carry.
* **MUL2** has 8 explicit nodes (`p0=a0∧b0`, `t01=a0∧b1`, `t10=a1∧b0`, `p1=t01⊕t10`, `c1=t01∧t10`, `t11=a1∧b1`, `p2=t11⊕c1`, `p3=t11∧c1`), outputs `p0..p3`.
* **MUL3** expands to 30 explicit nodes; its arithmetic output was verified on all 64 input pairs; only the full schedule search is marked partial (Section 3.6).
* **Compact ADD3**: add a 3-bit node `G=a` (copy of input bits `a0,a1,a2`, no table) and one 6-bit clearing gate `H(s,G)=(a, s−a)` toggling all six input bits. Controls are the four sum-bit nodes plus `G`; the truth table has 64 reachable entries of 6 bits plus a 6-bit header, charged 390 table bits. This realizes the exact fiber minimum `|G|=8`.
* **Compact MUL2**: add a 3-bit node `G` assigning a deterministic code 0..fiber-size−1 within each product fiber (so column value separates pairs with equal product; node table charged 16×3 = 48 bits), and a 4-bit clear gate `H(product,G)=(a,b)` (table charged 112 bits + header; total table 224). The code range is `{0..6}` of 8 ambient patterns, so `|G|=7` with one unreachable ambient code — an explicit `|G| < 2^a` example.
* **Scalar chains** use the additive prime-order toy group `Z_n` (`n=13,17,31` prime) with a fixed random point-label encoding permutation `E` (table cost `n b` bits) to avoid conflating the group index with the encoded point output. Each step is a compact word gate `P_i = (2 P_{i−1}+s_i) mod n` on `w=b` bits (MSB-first scalar bits); output is the encoded label `E(P_b)`. Pure pebbling retains the scalar bits; `_DLOG` adds a table clearing gate `H(E)=dlog(E)` on the scalar input bits (`n b` table bits); `_G1` adds a 1-bit planted garbage node `G` copying a scalar bit and a dlog table keyed by `(E,G)` (`n b` table bits).
* **PLANT_AFF** (`b=4,5,6,8,10`) computes `Y = 5X+7 mod 2^b` via one compact word formula gate (width `b`), `G =` low `r=floor(b/3)` bits of `X` via input-bit copies (width `r`), and clearing gate `X ← X ⊕ (5^{-1}(Y−7) mod 2^b)` guarded by `G` via a compact formula gate (`table_bits=0`). If that clearing formula were supplied only as a table it would cost `2^{b+r} b` bits; the formula version is a deliberately strong positive control because the planted map is affine and openly invertible. It is not a scalar-multiplication instance.
* **RAND_PERM** uses a fixed-seed random permutation table `Y=E(X)` (`n b` table bits), with optional random table clear gate `H(Y)` (`n b` more table bits). No compact inverse is planted.

Verification performed in every full run: (i) arithmetic outputs checked on all `n` inputs; (ii) all reachable terminal configurations checked for output validity, `(y,g)` injectivity, and garbage counting; (iii) selected optimal/min-peak paths simulated at explicit bit-gate level on every `x∈K`; (iv) reverse recovery tested exhaustively over all targets and exact garbage candidates when within the pair cap. Examples of exhaustive reverse runs: ADD3 pure 960, ADD4 pure 7,936, ADD3 compact 120, MUL2 compact 49, SCALAR_n31_DLOG 31, SCALAR_n31_G1 62, PLANT_AFF_b10 min-`|G|` 8,192, RAND_PERM_b8 with random clear min-`|G|` 41,728. Every reverse run recovered exactly the valid preimage(s) and rejected every wrong candidate; no assertion failed.

---

## 3. Exact results

### 3.1 Part A — pure reversible pebbling (no clearing gates)

| instance | min `|G|` | min garbage bits `a` | min peak live bits | min-peak path (bits, moves, recompute) | min `T_best` | terminal band at every budget |
|---|---:|---:|---:|---|---:|---|
| ADD3 | **64** | 6 | 11 | (25, 25, **3**) | 2,508 | `|G|=64` for all B=11..18 |
| MUL2 | **16** | 4 | 9 | (11, 11, 0) | 408 | `|G|=16` for all B=9..12 |
| ADD4 | **256** | 8 | 14 | (38, 38, **5**) | 14,097 | `|G|=256` for all B=14..25 |
| SCALAR_n13 | **13** | 4 | 16 | (28, 7, 0) | 917 | `|G|=13` at all B=16..24 |
| SCALAR_n17 | **17** | 5 | 20 | (45, 9, 0) | 1,747 | `|G|=17` at all B=20..35 |
| SCALAR_n31 | **31** | 5 | 20 | (45, 9, 0) | 3,097 | `|G|=31` at all B=20..35 |

For all six pure instances `min |G| = n` and `min_garbage_bits = b` (no extra garbage node needed at the optimal terminal: intermediate nodes are uncomputed). The exact state searches cover the entire `2^m` configuration graph (ADD4: 131,072 reachable states, 4,096 terminal states). Minimum-peak schedules contain genuine recomputation: ADD3 needs 3 extra node placements, ADD4 needs 5, while unconstrained minimum-bit-cost schedules need 0. The Pareto budget sweep shows the objective tradeoff purely through reverse/recomputation cost, not `|G|`: e.g. ADD4 at B=14 gives `min_T_best=18,193` with `|G|=256`, decreasing to `14,097` at B≥21 with the same `|G|=256`; ADD3 at B=11 gives 3,020, decreasing to 2,508 at B≥15, always `|G|=64`. At the min `T_scan` terminals (e.g. ADD3 sid 4095) more workspace garbage bits are left live (`a=14`, `S_g=64`), making reverse paths shorter (`path_bitgates=12` vs 20); this is a workspace/scan tradeoff, not a reduction in `|G|`.

**Tiny compact arithmetic controls (Part B).**

| instance | `|G|` | `a` / ambient | fiber min `M_F` | schedule (bits, moves) | `C_synth` | `T_best` (mode) | `T_scan` | min-peak terminal |
|---|---:|---|---:|---|---:|---:|---:|---|
| ADD3 + clear | **8** | 3 / 8 | 8 | 29, 22 | 411 | 819 (ambient) | 2,675 | at B=11: `|G|=64`, a=6, T=3,611 |
| MUL2 + clear | **7** | 3 / 8 | 7 | 19, 14 | 239 | 519 (ambient) | 788 | at B=9: `|G|=16`, a=4, T=719 |

Both compact controls reach exactly the information-theoretic lower bound `M_F` (`8` and `7`), verified with inverse runs (ADD3: 15 distinct sum targets × 8 candidates = 120; MUL2: 7 distinct product targets × 7 reachable candidates = 49 runs; all preimages in non-injective fibers accepted, wrong candidates rejected). The budget frontiers show the workspace threshold for using the clearing gate: ADD3 compact has `|G|=64` at B=11–12, then `|G|=8` from B=13 onward with `T_best` dropping 3,611→851→819; `recompute_at_minT` is 4,3,2,1,0 as B grows 11..15. MUL2 compact has `|G|=16` at B=9–10, `|G|=7` at B≥11; `T_best` 719→687→519; recomputation 1→0. Thus compact `|G|` needs a slightly larger peak than the minimum-workspace solution, and it is the architecture's clearing gate (with table synthesis cost 390/224 bits) that changes `|G|`, not schedule optimization alone.

### 3.2 Part C — toy prime-order scalar chains and table controls

| instance | `|G|` | `a` | `C_synth` (gate+table) | `T_best` | `T_scan` | note |
|---|---:|---:|---:|---:|---:|---|
| SCALAR_n13 | 13 | 4 | 72 (20+52) | 917 | 1,333 | pure pebbling, `|G|=n` |
| SCALAR_n13_DLOG | **1** | 0 | 128 (24+104) | 193 | 713 | dlog table clears scalar |
| SCALAR_n13_G1 | **2** | 1 | 129 (25+104) | 263 | 796 | planted 1-bit garbage G |
| SCALAR_n17 | 17 | 5 | 115 (30+85) | 1,747 | 2,597 | pure pebbling |
| SCALAR_n17_DLOG | **1** | 0 | 205 (35+170) | 301 | 1,321 | table cost `2 n b` bits |
| SCALAR_n17_G1 | **2** | 1 | 206 (36+170) | 402 | 1,439 | planted G |
| SCALAR_n31 | 31 | 5 | 185 (30+155) | 3,097 | 4,711 | pure pebbling |
| SCALAR_n31_DLOG | **1** | 0 | 345 (35+310) | 441 | 2,301 | table cost `2 n b` bits |
| SCALAR_n31_G1 | **2** | 1 | 346 (36+310) | 542 | 2,433 | planted G |

The pure chains again satisfy `|G|=n` at every budget. The `_DLOG` architectures achieve zero garbage (`a=0`, `|G|=1`) with one reverse run per target (13/17/31 reverse runs verified) because the architecture explicitly supplies the inverse lookup table; `C_synth` contains `n b` bits for the forward encoding table plus `n b` bits for the dlog clear table, so in general it is `Θ(n b)`, not sublinear. The `_G1` architectures leave one planted bit `G` live (`|G|=2`), and the budget sweep shows the workspace gate: at B below ~20 the reachable terminals still have `|G|=n`; only when B=20 (n13_G1) or comparable levels for n17/n31 does `|G|` drop to 2, with `T_best` dropping 1,195→279→263 (n13_G1). Table costs are charged in every `T`.

### 3.3 Part D — planted affine compact-garbage word controls

| `b` | `n` | `r=floor(b/3)` | `|G|` achieved | garbage bits `a` | `C_synth` | `T_best` compact | `T_scan` compact | min-peak terminal (no clear) | compact peak needed |
|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 4 | 16 | 1 | **2** | 1 | 9 | 47 | 191 | `|G|=16`, T=233, peak 8 | 9 |
| 5 | 32 | 1 | **2** | 1 | 11 | 57 | 409 | `|G|=32`, T=555, peak 10 | 11 |
| 6 | 64 | 2 | **4** | 2 | 14 | 130 | 1,026 | `|G|=64`, T=1,358, peak 12 | 14 |
| 8 | 256 | 2 | **4** | 2 | 18 | 166 | 4,774 | `|G|=256`, T=6,930, peak 16 | 18 |
| 10 | 1024 | 3 | **8** | 3 | 23 | 399 | 23,951 | `|G|=1024`, T=34,839, peak 20 | 23 |

Here the planted clearing formula is a compact gate (`C_synth` only 9..23 bit-gates, table_bits=0) because the forward map is affine with known inverse; if stored as a naive truth table the clearing gate alone would cost `2^{b+r}b` bits. This is a positive control for the schedule search: it finds schedules with `|G|=2^r` and exact reverse uniqueness for all `targets × candidates` (32, 64, 256, 1,024, 8,192 reverse runs respectively), and shows that compact garbage requires keeping `Y` and `G` live during clearing (`peak = b + b + r` or similar) and leaves `G` as garbage; at one less workspace bit the only schedules bypass the clear gate and retain all inputs (`|G|=n`). `recompute_at_minT=0` in these planted pairs because the compact path uses three forward moves with no recomputation; the workspace tradeoff is at the architecture/threshold level rather than via recomputation.

### 3.4 Part E — negative random permutation controls

| `b` | no clear `|G|` | with random clear min `|G|` | ratio | `T_best` no clear | `T_best` with clear | `C_synth` no/with clear |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 16 | 9 | 0.5625 | 276 | 344 | 68 / 136 |
| 5 | 32 | 20 | 0.625 | 677 | 842 | 165 / 330 |
| 6 | 64 | 42 | 0.656 | 1,606 | 1,996 | 390 / 780 |
| 8 | 256 | 163 | 0.637 | 8,456 | 10,512 | 2,056 / 4,112 |

The no-clear random architectures have exactly one terminal configuration (`|G|=n`). Adding a random table clear gate produces a wrong residual `r(x)=x⊕H(E(x))` on the input bits; in these fixed seeds its range is `9,20,42,163` (`a=b` still, because every residual bit is nonzero on `K`), so `|G|` drops only to ~0.56–0.66 `n`, nowhere near `b/3` or a cube-root budget; ambient `2^a` remains `2^b`. Moreover, the objective `T_best` is lower for the **no-clear** terminal in every case (`276<344`, `677<842`, `1606<1996`, `8456<10512`): the random clear gate shortens nothing usefully and adds synthesis table bits (`C_synth` doubles). Exact-image enumeration of the residual subset would itself require scanning `K` or ambient enumeration because no compact description of the residual image is supplied. For `b=8` with clear, 41,728 reverse runs verified that only reachable `(E,r)` pairs pass and all other candidates fail. This is the expected negative control: a random architecture with no planted inverse does not achieve compact reachable garbage enumeration.

### 3.5 Part F — exact chain pebbling scaling (workspace vs recomputation)

Pure chain DAG of `L` unit nodes, one input bit retained, no clear gates; state space `2^L`; `live_bits = 1 + number of live node pebbles` (output included). `min_peak_pebbles` is the minimum over all terminal schedules; `moves/recompute` are on the lexicographically minimizing `(peak, moves, bits)` minimax path; `one_pass_no_recompute_peak = L` is exact for schedules placing every node at most once (if any non-output `P_i` were removed before `P_L` is placed, uncomputing it later would require re-placing an ancestor).

| `L` | states | min peak pebbles | moves at min peak | recompute at min peak | one-pass no-recompute peak | min moves unconstrained |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 1 | 1 | 0 | 1 | 1 |
| 2 | 4 | 2 | 2 | 0 | 2 | 2 |
| 3 | 8 | 2 | 4 | 0 | 3 | 3 |
| 4 | 16 | 3 | 5 | 0 | 4 | 4 |
| 5 | 32 | 3 | 7 | 0 | 5 | 5 |
| 6 | 64 | 3 | 9 | 0 | 6 | 6 |
| 7 | 128 | 3 | 13 | 1 | 7 | 7 |
| 8 | 256 | 4 | 12 | 0 | 8 | 8 |
| 9 | 512 | 4 | 14 | 0 | 9 | 9 |
| 10 | 1024 | 4 | 18 | 1 | 10 | 10 |
| 11 | 2048 | 4 | 20 | 1 | 11 | 11 |
| 12 | 4096 | 4 | 24 | 2 | 12 | 12 |

This is a finite exact table only (`L≤12`), not an asymptotic lower bound; it confirms the standard qualitative tradeoff: reducing peak live pebbles below `L` requires extra gate moves and, from `L=7` onward in this table, genuine recomputation. In every row `|G|=2` (the retained input bit) since there are no clearing gates; the output function for this toy chain is injective on the 1-bit domain, and pebble optimization only changes workspace/recompute.

### 3.6 Partial result / obstruction: MUL3

The fully expanded 3×3 array multiplier DAG has `m=30` explicit 2-input AND/OR/XOR nodes (`C_synth=30`, verified on all 64 input pairs). Its configuration universe is `2^{30}=1,073,741,824` states; building the full `(L,C)` graph or even the full node-width table is outside the exact BFS budget (<2 min) and is therefore **not** claimed. This is a genuine obstruction of naive full schedule enumeration on small arithmetic DAGs: the `2^{m}` pebble-subset state space grows rapidly with gate count even at 3-bit multiplication, while the tiny 2-bit multiplier (`2^8` states) and 3/4-bit adders (`2^{12}`, `2^{17}`) are fully exact. Restricted/structured pebbling DP or SAT/ILP scheduling for larger DAGs is untested here and would be a separate restricted heuristic, not an exact all-schedule result.

---

## 4. Tradeoff assessment and stopping decision

1. **Schedule-only optimization does not reduce `|G|`.** In every pure-pebbling instance (`q=0`), `min |G| = n` for all reachable terminal configurations and all budget rows; `a` can vary with leftover workspace pebbles, and `T_scan`/`T_amb` and recomputation vary, but the effective garbage state count is fixed at `n`. This is theorem-backed (input bits retained) and exhaustively confirmed (`ADD3` 256 terminals, `MUL2` 16, `ADD4` 4,096, scalar chains 16/32/32). If the question is "does optimizing schedules reduce `|G|` while retaining `n` distinct terminal states or only workspace?", the answer in this class is: **only workspace/recomputation**.

2. **Reducing `|G|` requires architecture-level clearing and is paid for separately.** With clearing gates, schedule search can realize `|G|` at the fiber lower bound (`ADD3` 8 = `M_F`, `MUL2` 7 = `M_F`) or planted `2^r` (`PLANT_AFF`), but the clearing gate is an explicit inverse map whose `C_synth` is charged (table bits 390/224 for arithmetic controls; `2nb` table bits for scalar dlog; compact affine formula for the planted control because that permutation is not an ECDLP instance). The budget sweeps show the workspace cost of enabling clearing: `|G|` stays `n` below a threshold peak and drops only once the controls fit. For random clearing tables no such drop to compact `|G|` occurs (`9/16..163/256`) and the objective prefers the no-clear schedule.

3. **Lower-bound status.** The only general lower bounds here are (i) the pure-pebbling invariant `|G|=n` for input-retaining fixed DAGs with no clearing gates, (ii) the information-theoretic fiber bound `|G| >= M_F` for any terminal map, and (iii) reversibility/erasure-inverse equivalence inherited from Priority 2 (a zero-garbage schedule with a fixed architecture supplies a reversible inverse; conversely an inverse circuit yields a clearing schedule). There is **no** general lower bound on workspace vs `|G|` tradeoff across arbitrary architectures, and **no** lower bound for arbitrary coordinate-based reversible Boolean circuits. The finite budget sweeps show an empirical/threshold relationship (more workspace needed to hold clearing controls; recomputation traded for peak pebbles in pure DAGs), not a universal law.

4. **Stopping rule triggered.** For schedule optimization in fixed pure arithmetic DAGs: stop, because only workspace/recomputation changes while `|G|=n` remains. For architectures with planted/supplied clearing maps: compact `|G|` is obtained only by supplying the inverse/cleanup map, with `C_synth` and `C_enum` explicitly charged; for toy scalar chains the dlog table makes `C_synth=Theta(nb)`, and for affine planted controls the map itself is trivially invertible. Random controls remain linear `n`. Nothing here yields an `O(n^{1/3})` or `ECDLP` algorithm, and none is claimed. Full schedule search for MUL3 is marked partial with the `2^30` state-space obstruction.

---

## 5. Cost accounting, memory, preprocessing, verification

All reported numbers use the explicit formulas

```
T = C_synth + C_enum + |L_list| * C_reverse,     T_best = min(T_scan, T_amb)
C_reverse = path_bitgates + c_test,               c_test = sum_v w_v + b
C_synth   = gate_bit_cost + table_bits
```

where `C_enum` is `2^a` for the ambient list and `n*path_bitgates+|G|` for the exact reachable-image scan list; `|L_list|` is `2^a` or `|G|` respectively. Representative values: pure ADD3 `T_best=2,508`, ADD4 `14,097`; compact ADD3 `T_best=819` with `C_synth=411`, ambient list 8, reverse cost 50; compact MUL2 `T_best=519` with `C_synth=239`, ambient 8, reverse 34; scalar DLOG `T_best=193/301/441` with `C_synth=128/205/345` (table `2nb` bits); planted affine `T_best=47/57/130/166/399` with `C_synth=9/11/14/18/23` (compact formula, table alternative larger); random b4–b8 `T_best=276/344`, `677/842`, `1606/1996`, `8456/10512`. Every table entry includes gate and table synthesis, enumeration generation, reverse gate cost, and slice tests; the final equality verification `[k]G=Q` (or output equality) is a cheap add-on checked in the physical simulations.

**Memory/preprocessing.** Architecture storage is `O(m + table_bits)` bits (plus the candidate stream). Both enumeration modes can stream candidates: ambient in `O(1)` counter memory and the exact scan by iterating `k∈K` and retaining a seen-set of at most `|G|` garbage tuples (or sorting/streaming if equality only); the toy materializes small sets for verification only. `C_synth` includes preprocessing tables and all gate widths; no hidden table is free. The solver/analysis searches themselves (state graph, Dijkstra, minimax, budget sweeps) are diagnostic exact computations, reported in `reversible_pebbling_output.txt` with per-architecture graph/analysis times; they are not claimed as an algorithm for large `n`. Verification is reported separately in the output (`forward_checked`, `reverse_runs`); worst verified selected-terminal counts are 41,728 reverse runs (RAND_PERM_b8 with clear), 8,192 (planted b10), 7,936 (ADD4), all passing.

---

## 6. What is proved, what is finite/extrapolated, what remains open

**Proved / exact mathematics.**
- Fixed architecture/schedule formalization: finite `(L,C)` state graph, involutive reversible moves, parent/control availability constraints, exact symbolic terminal semantics.
- Every legal schedule preserves global injectivity; terminal `(output,garbage)` map is injective on `K`; exact garbage/reverse enumeration lemma (valid candidates correspond to valid preimages).
- Pure-pebbling invariant: with no clearing gates, every terminal schedule has `|G|=n`; schedules can only trade workspace/recomputation/which non-output nodes remain live.
- Information-theoretic fiber bound `|G| >= M_F`; exact attainment in compact ADD3 (`8`) and MUL2 (`7`) controls with charged tables; planted `2^r` controls and scalar dlog zero-garbage controls achieve their claimed `|G|` with charged `C_synth`.
- Exact finite enumeration/optimization results listed in Section 3 for all fully searched instances, and finite chain pebbling table to `L=12`.

**Finite / empirical / proxy caveats.**
- The instances are tiny (`b≤10`, `n≤1024`); the fitted thresholds and budget jumps are finite observations, not asymptotic lower bounds. Table/gate cost conventions are explicit but not a universal hardware model; leaf-level Toffoli synthesis of word/table gates is not counted beyond the charged target widths/table bits.
- Full schedule search is exact only where the full `2^{m+q}` configuration graph was searched; MUL3 (`m=30`) is partial/obstruction only. Larger arithmetic DAGs or structured restricted schedule classes were not exhaustively searched.
- Selected-terminal reverse verification was skipped when `#targets × |G|` exceeded the pair cap (shown as `reverse_runs=0` for those selected entries, e.g. no-clear `b≥8` planted/min-peak terminals); all-terminal symbolic injectivity was checked for every fully searched instance and every legal move is an involution.
- Planted affine controls have compact synthesis because the planted map is affine; they validate the schedule search/accounting, not ECDLP. Scalar dlog table controls have `Theta(nb)` synthesis, already linear, and random controls are negative.

**Open / not ruled out.**
- Whether some non-generic coordinate-based reversible Boolean circuit can compute scalar multiplication with terminal garbage `r≤b/3+o(b)` and polynomial-size synthesis remains open (as in the Priority 2 audit); this study does not prove a general reversible-circuit lower bound.
- Whether a larger fixed arithmetic DAG (e.g. 3-bit multiplier) has a compact-garbage schedule if given a compact clearing map, and what the exact workspace-vs-`|G|` Pareto frontier is beyond the tiny instances, is finite-search limited; the `2^30` state-space obstruction for MUL3 is explicit.
- No `O(n^(1/3))` or ECDLP claim is made.

---

## 7. Files and reproducibility

* `REVERSIBLE_PEBBLING_OPTION.md` — this report.
* `reversible_pebbling_toy.py` — self-contained deterministic Python 3.13 script, standard library only; all architecture DAGs/gates built explicitly, exhaustive state-graph search and physical verification assertions included; fixed seeds (`20261216`, `20261217`, `20261218`, `7001..7004`).
* `reversible_pebbling_output.txt` — exact saved output of `python reversible_pebbling_toy.py` (run in `workspace`; Python 3.13.14/win32; elapsed runtime `12.504` s on the saved run; exit 0; all assertions passed). Output is deterministic except the timing line.

No existing workspace files were modified.

## Audit note (`REVERSIBLE_PEBBLING_AUDIT.md`, negative/limited verdict stands)

Rerun12.394s vs12.504 saved,738 non-timing lines identical; headline numbers/
injectivity/reverse counts/chain table/reverse_runs0 caveats verified. Corrections:
1. Table-cost convention inconsistent: ADD3 compact390 table bits(64*6+6) omits
   7-bit control key; MUL2 compact clear table charges112 key bits+64 value bits
   =176 plus G-node48=224; MD "112 bits+header" wrong. Harmonizing ADD3 raises
   C_synth411 -> >=853 and T_amb819 ->>=1261; |G|8/conclusion unchanged.
2. Chain claim "one_pass_no_recompute_peak=L for schedules placing every node at
   most once" false as worded: leftover workspace garbage allowed terminal(e.g.
   L3 achieves peak2,recompute0); valid only if all non-output pebbles cleared.
3. PartC T_scan column is T_scan at min-|G| representative terminal not minimum
   T_scan(1333/2597/4711 vs minima917/1747/3161).
4. PartB "min-peak terminal" values are frontier rows at min feasible B not
   output min_peak_terminal record.
5. Wording: timing fields plural; random Theta(n) four-seed observation; b8
   random-clear "all other candidates" means only163 reachable garbage values not
   ambient256; qualify "only by dlog table"; include skipped random b8 reverse
   records; minor config-range/c_test/verification wording. No general LB/
   O(n^(1/3))/ECDLP claim.
