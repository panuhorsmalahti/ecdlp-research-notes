# Erasure recovery through redundant elliptic computation networks (Priority 3)

**Date:** 16 December 2026  
**Scope:** ordinary prime-order groups/curves; exact finite toys only; total-time target `O(n^(1/3+o(1)))` from `CODEX_NEXT_IDEAS_5.md` Sec. 3.  
**Artifacts:** `erasure_recovery_toy.py`, `erasure_recovery_output.txt` (run command `python erasure_recovery_toy.py`; last recorded runtime **9.026 s**, well under 2 min).  
**Verdict:** **negative; stopping rule triggered.** In every exact toy network, `r_peel` is `b-1` or `b-2` (and also exceeds `b/3` in uncharged variable count), far above `b/3`. Redundant reverse/equality and block-sum constraints save zero bits; the base-4 shared window chain saves exactly one bit (`b-1 -> b-2`) while genuinely recovering unseeded bits locally, but still remains linear. No `O(n^(1/3))` or ECDLP claim is made.

---

## 1. Formal model

### 1.1 Deterministic inference hypergraph

Let `V` be a finite set of network variables with finite domains `D_v`:

- scalar bits `B = {s_0,...,s_{b-1}}`, `D_{s_i}={0,1}`, encoding `k = sum_i s_i 2^{b-1-i}`;
- intermediate word variables (group elements or intermediate block values) and any bit/word/carry variables, each with domain `D_v` (for a prime-order group word, `|D_v|=n`).

Let `K ⊂ V` be the public variables (generator `G`, target `Q=[k]G`, group identity `O`, public constants, fixed anchors such as `R_0`), and `U = V \ K` the unknowns. A deterministic inference rule is a directed hyperedge

```
T -> h,     T = {u_1,...,u_t} ⊂ V \ {h},     h in V,
```

equipped with a partial deterministic function `f : prod_{u in T} D_u -> D_h ∪ {⊥}`. On all valid witnesses (here all `k in [0,n)`), every rule in this study is **total**: `f` returns the true witness value of `h`. Rules are public and fixed before the target is chosen.

A **seed set** is a pair `(S, α)` with `S ⊆ U` and an assignment `α` of one value in `D_v` to each `v in S`. Write `r_peel^var` for the minimum number of seeded **variables**, and `r_peel^bits` for the minimum total seed **entropy** `sum_{v in S} ceil(log2 |D_v|)` (Boolean bit costs 1; a group word costs `b = ceil(log2 n)` here; using exact `log2 n` instead gives the same optima because `log2 n > b-1` for every fixture). Every guessed intermediate coordinate/bit/word, including group-element words and carries, must be in `S` and is charged at its full domain cost; it cannot be filled "for free" from the witness.

### 1.2 Closure / peeling

Given `(S,α)`, initialize `A = K ∪ S` with the public values and seed values. Repeatedly scan the rules; if `T ⊆ A` and `f(α|_T)` is defined, set `A := A ∪ {h}` with value `f(α|_T)`. This monotone least fixed point is `Cl(K ∪ S)`. Peeling succeeds iff

```
B ⊆ Cl(K ∪ S)       (all scalar bits recovered).
```

If all rules are total on valid witnesses, `Cl` depends only on the hypergraph, not on the witness values; the result is then value-independent and applies to every target `k`. All rules here are total on valid witnesses, verified exhaustively over all `k` for every fixture/network; value-based and structural closure agree (1396/1396 target checks, 0 failures).

### 1.3 Stopping sets and duality

For a total-rule hypergraph, a nonempty `T ⊆ U` is a **stopping set** iff

```
for every rule (T_r -> h) with h in T:   T_r ∩ T != ∅.
```

Then no rule can derive any member of `T` from outside `T`. Consequently:

- if peeling from `(S,α)` fails, its residual `U \ Cl(K ∪ S)` is a nonempty stopping set;
- `S` recovers all scalar bits iff `S` intersects every stopping set (in particular every inclusion-minimal / **irreducible** stopping set);
- `r_peel^var` is the minimum hitting-set size of the family of minimal stopping sets; `r_peel^bits` is the minimum-weight hitting set;
- a packing of `p` pairwise disjoint stopping sets forces `r_peel^var >= p` (each seed hits at most one set of the packing).

The toy computes exact `r_peel^bits` and `r_peel^var` by exhaustive closure search and independently enumerates all inclusion-minimal stopping sets for `b=5,7` (`u <= 19`), checking that every minimum bit seed set hits every minimal stopping set.

### 1.4 Relation to inverse scalar multiplication

Inverting `Q=[k]G` is recovering `B` from public `K={G,Q,O,...}`. If a publicly discoverable seed set satisfies `r_peel <= b/3 + o(b)`, enumerating the seed assignments and peeling gives `O(2^{r_peel} A)` work plus public construction, where `A` is the total rule incidences; verification of a candidate `k` is one scalar multiplication `[k]G=Q`. Crucially:

- **seed-set discovery must be public**, depending only on `G,Q,n` and the network, not on the unknown witness;
- **every guessed unknown intermediate coordinate/bit counts** in `S` and in the entropy `r_peel^bits`;
- if the seed set is only found by consulting the witness, or if intermediate values are silently read from the witness, the resulting "small seed set" is a witness-dependent fake.

### 1.5 Distinction from §136 carry separators and §147 Horn/affine backdoors

| Aspect | §136 carry separators | §147 Horn/affine backdoors | This study (Priority 3) |
|---|---|---|---|
| Object | fixed forward x-only Montgomery ladder arithmetic circuit | CNF/Boolean arithmetic encodings; strong backdoor sets | redundant computation network with deterministic functional hyperedges |
| Question | width of chronological boundary states / local interval & arc-consistency boxes | smallest variable conditioning making residual formula Horn / 2-CNF / affine | smallest seed set whose deterministic closure recovers all scalar bits |
| Conditioning | cuts of a fixed forward computation; no inverse inference network | syntactic tractability class of the residual formula | no residual syntactic class; peeling through local deterministic rules (including inverse/halving and redundant identities) |
| Cost/measure | boundary state count / propagation boxes vs `b/3` | strong-backdoor size `r` and `3^r` discovery | hitting set of stopping sets, `r_peel`, and `2^{r_peel} A`; rule tables `2^w` charged |
| Cross-relations | none between separate chains | recoding-dependent backdoors | explicitly tests shared intermediates and redundant chain/block identities |

A small `r_peel` does **not** require the residual relation to be Horn, affine, or syntactically tractable; it only requires progressive determination by deterministic inference. Conversely, a strong Horn/affine backdoor need not yield small `r_peel`, and a carry-separator width bound says nothing directly about seed entropy.

---

## 2. Fixtures, networks, and exact functionality

### 2.1 Fixtures

Five prime-order elliptic curves over prime fields (small curves found deterministically; T101 is the workspace fixture), plus five non-elliptic modular-multiplication subgroup controls:

| name | p | curve a | curve B | n | b | b/3 | G |
|---|---:|---:|---:|---:|---:|---:|---|
| E17 | 11 | 2 | 4 | 17 | 5 | 1.6667 | (0,2) |
| E31 | 23 | 5 | 1 | 31 | 5 | 1.6667 | (0,1) |
| E67 | 53 | 2 | 22 | 67 | 7 | 2.3333 | (1,5) |
| E127 | 107 | 1 | 25 | 127 | 7 | 2.3333 | (0,5) |
| T101 | 101 | 59 | 6 | 107 | 7 | 2.3333 | (78,4) |
| M17 | 103 | — | — | 17 | 5 | 1.6667 | g=64 in F_103* |
| M31 | 311 | — | — | 31 | 5 | 1.6667 | g=91 in F_311* |
| M67 | 269 | — | — | 67 | 7 | 2.3333 | g=16 in F_269* |
| M127 | 509 | — | — | 127 | 7 | 2.3333 | g=16 in F_509* |
| M107 | 643 | — | — | 107 | 7 | 2.3333 | g=64 in F_643* |

All elliptic fixtures verified: nonzero discriminant, `#E(F_p)=n`, `G` on curve, `G != O`, `[n]G=O`. All multiplicative controls verified `ord(g)=n`. Scalar convention: `s_0` is MSB.

### 2.2 Four networks (and one diagnostic)

1. **net1 — ordinary binary multiplication (MSB double-and-add).**  
   `R_0=O`, `R_b=Q`, `R_{i+1}=2R_i+s_i G` for `i=0..b-1`. Per step three deterministic rules:
   `F_i: {R_i,s_i}->R_{i+1}`, `B_i: {R_{i+1},s_i}->R_i` (halving/doubling inverse since `n` odd: `R_i=[2^{-1}](R_{i+1}-s_iG)`), and `D_i: {R_i,R_{i+1}}->s_i` (difference is `O` or `G`).

2. **net2 — forward chain plus reverse chain anchored at Q.**  
   Forward `R` chain as net1; reverse chain `T_b=Q`, `T_0=O`, `T_{i+1}=2T_i+s_iG`, with `TF/TB/TD` rules (including halving `TB_i: {T_{i+1},s_i}->T_i`) and explicit equality rules `R_i=T_i` (`EQ` rules). `net2nc` is the diagnostic variant with the same separate chains but no equality rules.

3. **net3 — two different addition chains joined at shared intermediates.**  
   MSB binary chain `R` plus a base-4 window chain on shared points `W_j=R_{t_j}` at block starts `t=(0,2,4,...,b)` (2-bit blocks; a final 1-bit block when `b` is odd). For a 2-bit block with bits `s_a,s_b`, `W_{j+1}=4W_j+(2s_a+s_b)G`, with rules `WF: {W_j,s_a,s_b}->W_{j+1}`, `WB: {W_{j+1},s_a,s_b}->W_j`, and endpoint extraction `WEa/W Eb: {W_j,W_{j+1}}->s_a/s_b` by testing the 4 possible digits `{O,G,2G,3G}`.

4. **net4 — redundant network with doubling, addition, subtraction and block-sum identities.**  
   MSB chain `R` as above; LSB accumulation chain `P_0=O`, `P_b=Q`, `P_{j+1}=P_j+s_{b-1-j}2^jG` with `LF/LB/LD` rules using public multiples `[2^j]G`; and all block-sum identities `Q = P_h + [2^h]R_{b-h}` for `h=1..b-1`, with `BSP_h: {R_{b-h},Q}->P_h` (subtraction) and `BSR_h: {P_h,Q}->R_{b-h}` (division by `2^h`).

**Exact functionality verification.** Every rule was evaluated on the true witness for every `k in [0,n)` for all five elliptic and five multiplicative fixtures and all five network variants: **136,632 rule evaluations, 0 mismatches, 0 undefined outputs**; all `Q` equality checks and bit reconstructions pass. Opaque relabelings add 162,702 rule evaluations, alternate generators add 108,468, all with 0 mismatches.

Network sizes (total variables / unknown variables / active rules with unknown head):

| b | net1 | net2 | net2nc | net3 | net4 |
|---:|---|---|---|---|---|
| 5 | 11 / 9 / 13 | 17 / 13 / 34 | 17 / 13 / 26 | 11 / 9 / 20 | 17 / 13 / 34 |
| 7 | 15 / 13 / 19 | 23 / 19 / 50 | 23 / 19 / 38 | 15 / 13 / 30 | 23 / 19 / 50 |

Rule tables in these toys are algebraic and tiny: max local candidate table is 4 (net3 digit extraction), 2 for binary/difference tests, and `O(b)` group operations for halving/block division; no `2^w` table is hidden.

---

## 3. Exact r_peel results

Because all rules are total on valid witnesses, closure topology depends only on `(network,b)`; all fixtures with the same `b` (orders 17/31 or 67/127/107, elliptic or multiplicative) have identical exact values. `r_bits = r_peel^bits`; `r_var = r_peel^var`. A bit-only seed set of size `b-1` always exists, so no group word (cost `b > b-1`) can be in a minimum-bit-cost seed set; exhaustive enumeration of scalar-bit subsets is therefore exact for `r_bits`.

| b | network | U | active rules | incidences | **r_bits** | b/3 | ratio | **r_var** | # min bit seed sets | example min bit seed | closure(K) bits | verdict |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---|
| 5 | net1 | 9 | 13 | 26 | **4** | 1.6667 | 2.40 | 4 | 5 | `s0,s1,s2,s3` | 0 | FAIL |
| 5 | net2 | 13 | 34 | 60 | **4** | 1.6667 | 2.40 | 4 | 5 | `s0,s1,s2,s3` | 0 | FAIL |
| 5 | net2nc | 13 | 26 | 52 | **4** | 1.6667 | 2.40 | 4 | 5 | `s0,s1,s2,s3` | 0 | FAIL |
| 5 | net3 | 9 | 20 | 43 | **3** | 1.6667 | 1.80 | 2 | 2 | `s0,s1,s4` | 0 | FAIL |
| 5 | net4 | 13 | 34 | 68 | **4** | 1.6667 | 2.40 | 4 | 5 | `s0,s1,s2,s3` | 0 | FAIL |
| 7 | net1 | 13 | 19 | 38 | **6** | 2.3333 | 2.57 | 6 | 7 | `s0..s5` | 0 | FAIL |
| 7 | net2 | 19 | 50 | 88 | **6** | 2.3333 | 2.57 | 6 | 7 | `s0..s5` | 0 | FAIL |
| 7 | net2nc | 19 | 38 | 76 | **6** | 2.3333 | 2.57 | 6 | 7 | `s0..s5` | 0 | FAIL |
| 7 | net3 | 13 | 30 | 65 | **5** | 2.3333 | 2.14 | 3 | 3 | `s0,s1,s2,s3,s6` | 0 | FAIL |
| 7 | net4 | 19 | 50 | 100 | **6** | 2.3333 | 2.57 | 6 | 7 | `s0..s5` | 0 | FAIL |

Key observations:

- **net1 (ordinary binary multiplication):** `r_bits = b-1`; closure from public variables alone recovers 0 bits.
- **net2 (forward + reverse chain anchored at Q):** exactly the same `r_bits` and `r_var` as net1; equality/equality-free `net2nc` identical. The reverse chain is informationally dependent and saves nothing.
- **net3 (shared base-4 window chain):** genuine local cross-chain inference saves one bit: `r_bits = b-2` (3 at b=5, 5 at b=7), `r_var` = 2 at b=5 and 3 at b=7 using uncharged group-word seeds (e.g. `s4,R2`; `s6,R2,R4`), each costing `b` bits as a seed (so `r_bits` stays 5 at b=7). Even the ratio `r_bits/(b/3)` is at least 1.80, far above 1.
- **net4 (redundant doubling/addition/subtraction/block-sum identities):** `r_bits = b-1`, identical to net1; all minimal bit seed sets already succeed using the MSB chain alone. Block-sum redundancy saves zero bits.

### 3.1 Irreducible stopping sets

Exact inclusion-minimal nonempty stopping sets (exhaustive subsets, `u <= 19`):

| b | network | # minimal | size histogram | max disjoint packing | example minimal stopping set |
|---:|---|---:|---|---:|---|
| 5 | net1 | 10 | {3:4, 4:3, 5:2, 6:1} | 2 | `s0,s1,R1` |
| 5 | net2 | 10 | {4:4, 6:3, 8:2, 10:1} | 2 | `s0,s1,R1,T1` |
| 5 | net3 | 8 | {3:2, 4:3, 5:2, 6:1} | 2 | `s1,s2,R2` |
| 5 | net4 | 10 | {4:4, 6:3, 8:2, 10:1} | 2 | `s3,s4,R4,P1` |
| 7 | net1 | 21 | {3:6, 4:5, 5:4, 6:3, 7:2, 8:1} | 3 | `s0,s1,R1` |
| 7 | net2 | 21 | {4:6, 6:5, 8:4, 10:3, 12:2, 14:1} | 3 | `s0,s1,R1,T1` |
| 7 | net3 | 18 | {3:3, 4:5, 5:4, 6:3, 7:2, 8:1} | 3 | `s1,s2,R2` |
| 7 | net4 | 21 | {4:6, 6:5, 8:4, 10:3, 12:2, 14:1} | 3 | `s5,s6,R6,P1` |

The exact maximum disjoint packing is 2 (b=5) and 3 (b=7), giving the instance-level theorem lower bound `r_var >= floor(b/2)`; exact enumeration gives the stronger `r_var = b-1` (except net3 `b/2` via uncharged group words). Every minimum bit seed set was verified to hit every minimal stopping set.

---

## 4. Cross-chain inference, witness dependence, and controls

### 4.1 Cross-chain constraints can recover bits locally, but not enough

- For **net3**, full-network closure recovers unseeded bits that MSB-only closure cannot:
  - b=5: 2/2 minimum bit seed sets are synergy sets; e.g. seeds `s0,s1,s4`: MSB-only closure recovers 3/5 bits, full network recovers 5/5 via window endpoints `R2,R4` giving `s2,s3`.
  - b=7: 3/3 minimum bit seed sets are synergy sets; e.g. seeds `s0,s1,s2,s3,s6`: MSB-only recovers 5/7 bits, full network recovers 7/7 because window endpoints `R4,R6` determine both `s4,s5` at once.
  - Nevertheless total `r_bits = b-2`, still `> b/3`; the saving is one bit, not a sublinear seed set.
- **net2** (reverse chain/equality) and **net4** (block-sum identities): 0/5 (b=5) and 0/7 (b=7) minimum bit seed sets rely on cross-chain rules; full and MSB-only minimum counts and values coincide. Cross-chain constraints here are informationally dependent for peeling.

### 4.2 Witness-dependent fake tests

- **Zero-seed closure:** `Cl(K)` recovers **0** scalar bits in every network, b, fixture, and every target `k in [0,n)` (1396 value-closure target checks, min=max=0).
- **Fake A — free intermediate oracle:** if a witness oracle reveals all unknown group-word variables for free and only scalar bit seeds are counted, all `b` scalar bits are recovered with **0 bit seeds** in all 20 elliptic fixture/network cases (e.g. E17/net1: 4 free words -> 5 bits; E17/net4: 8 free words -> 5 bits). This is rejected: each free word is an unknown intermediate coordinate that must be guessed/derived; charging it at `b` bits makes the cost `>= |group words| * b >> r_peel`.
- **Fake B — one injected intermediate:** net1, b=7, public seeds `{s0,s1,s2,s3,s4}` honestly recover only 5/7 bits. Injecting the witness value of `R6` for free recovers 7/7 bits (fake `r=5`). Charging `R6` at `log2 n` (or `b=7`) bits gives total cost `5 + 7 = 12` (or `5 + log2 n > 11.7`) `> r_bits = 6`. Every guessed intermediate coordinate/bit must count.
- **Witness independence / seed discovery:** all rules are total on valid witnesses, so structural closure equals value closure for every target. Exact minimum bit-seed families and `r_peel` are identical for every `k in [0,n)` and every fixture sharing `b`; all 1396 checks with the exact minimum seed example recover all bits and all unknown variables (0 failures). Seed discovery by exhaustive subset search is public/topological, not witness-conditioned.

### 4.3 Controls

| Control | Setup | Result |
|---|---|---|
| **Planted positive controls** | all-Boolean XOR/copy hypergraphs with planted hidden seeds: `planted_7` (b=7, 2 hidden XOR seeds, 19 rules) and `planted_5` (b=5, 1 hidden copy seed, 10 rules) | exact solver finds `r=2` (11 min sets, e.g. `s0,s1`, ratio 0.857 of b/3) and `r=1` (6 min sets, e.g. `s0`, ratio 0.600): both **PASS**; solver detects genuine sub-b/3 seeds |
| **Ordinary modular multiplication** | `<g> <= F_p^*` order `n`, `R_{i+1}=R_i^2 g^{s_i}`; all 5 fixtures M17..M107, all 4 networks, all `k` | functionality mismatches 0 (included in 136,632); exact `r_bits` = `[4,4,3,4]` (b=5) and `[6,6,5,6]` (b=7), identical to elliptic; `r_var` identical |
| **Generic opaque cyclic group** | random hidden label permutation `pi` on `Z_n`; 3 relabeling seeds per order; all 4 networks, all `k` | 162,702 rule evaluations, 0 mismatches, 0 undefined; `r_peel` identical to elliptic for all orders |
| **Random reversible permutation chains** | per step/bit random bijection `P_{i,s}` on `{0..n-1}` with `P_{i,0}(x)!=P_{i,1}(x)` for all `x` (rejection-sampled independent pairs); 15 chains (5 orders x 3 seeds) | all bijections valid; 7,041 pointwise distinct checks, 0 violations; triangle-chain topology gives `r_bits=r_var=4` (b=5) and 6 (b=7), identical to net1 |
| **Generator changes** | replace `G` by `2G` and `5G` on every elliptic fixture; full functionality check all `k`, all 4 networks | 108,468 rule evaluations, 0 mismatches; `r_peel` unchanged (topology invariant) |
| **Target changes** | all `k in [0,n)` for every fixture/network in functionality and value-closure checks | zero-seed bits always 0; minimum seed family and `r_peel` independent of `k`; 1396/1396 value-closure checks pass |

The controls show no elliptic-specific advantage: in this deterministic-inference model, `r_peel` is a function of the dependency hypergraph, and generic/opaque/random/modular/multiplicative controls produce the same values. A real speed-up would have required elliptic networks to have materially smaller `r_peel` than these controls; none is present.

---

## 5. Cost accounting and stopping rule

Using the Priority 3 formula (Sec. 3/4 of `CODEX_NEXT_IDEAS_5.md`):

```
T = C_net + C_rule + C_seed + O(2^{r_peel} * A),
```

with memory `O(S_net + A)` sequential, `S_net` = explicit network variables (including public), `A` = total hyperedge incidences, rule-table size `2^w` charged when a word-level table is used, preprocessing = public constants only (`O(b)` group operations), and verification = one scalar multiplication `O(b)` group operations per candidate. Toy exact counts from the output:

| b | network | S_net | active rules | A | max local table | r_bits | 2^r | 2^r * A | C_seed (bit-discovery closure evals) | memory proxy S_net+A | C_seed / 2^(b/3) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | net1 | 11 | 13 | 26 | 2 | 4 | 16 | 416 | 31 | 37 | 9.76 |
| 5 | net2 | 17 | 34 | 60 | 2 | 4 | 16 | 960 | 31 | 77 | 9.76 |
| 5 | net3 | 11 | 20 | 43 | 4 | 3 | 8 | 344 | 26 | 54 | 8.19 |
| 5 | net4 | 17 | 34 | 68 | 2 | 4 | 16 | 1088 | 31 | 85 | 9.76 |
| 7 | net1 | 15 | 19 | 38 | 2 | 6 | 64 | 2432 | 127 | 53 | 25.20 |
| 7 | net2 | 23 | 50 | 88 | 2 | 6 | 64 | 5632 | 127 | 111 | 25.20 |
| 7 | net3 | 15 | 30 | 65 | 4 | 5 | 32 | 2080 | 120 | 80 | 23.81 |
| 7 | net4 | 23 | 50 | 100 | 2 | 6 | 64 | 6400 | 127 | 123 | 25.20 |

**Rule-table charge.** All tested rules are local algebraic rules with `max_table <= 4` candidates (or `O(b)` group operations); no exponential table is hidden. For a generalized base-`2^w` window chain, seeding all but the last digit costs about `b-w` bits while extracting that digit from endpoints needs a `2^w`-entry table (or `2^w` tests), so total exponent is at least `max(b-w,w) >= b/2` (at `w=b/2`); reaching `r <= b/3` would need `w >= 2b/3` and a `2^{2b/3}` table, which is itself unaffordable. This is a family-specific tradeoff, not a universal theorem.

**Discovery cost.** Even the number of closure evaluations in exhaustive public bit-seed discovery is 127 for net1 b=7 vs `2^{b/3}=5.04` (25.2x), before per-closure rule work; variable-count discovery is larger still (and net3 bit discovery 120, net4 127). Asymptotically `r_bits = b-O(1)` makes `2^{r_peel} = Omega(n)`, exponentially above `n^{1/3}`; seed-set discovery by brute force is worse.

**Stopping rule triggered (all applicable):**

1. **Seed-set lower bounds exceed b/3:** exact `r_bits ∈ {b-2,b-1}` and `r_bits > b/3` for every tested network at b=5,7; minimum ratio is 1.80 (net3, b=5).
2. **Exponential rule tables:** none used here (max 4); generalized window table tradeoff still forces exponent `>= b/2`, so it fails the stopping condition too.
3. **Generic control:** `r_peel` is identical on generic opaque groups, random reversible chains, and ordinary modular multiplication; no elliptic advantage exists or survives.
4. **Discovery exceeds budget:** exhaustive bit discovery closure evaluations (e.g. 127 at b=7) already exceed `2^{b/3}=5.04` in the toy; scaling makes `2^{r_peel}=Omega(n)`.
5. **Witness-dependent fake rejected:** free intermediate coordinates would report `0` bit seeds, and one injected word reports `r-1`; charging every guessed intermediate coordinate/bit eliminates both fakes.

**Conclusion:** Priority 3 is negative in every tested exact toy. Even the one genuine local cross-chain effect (net3 window endpoints recovering two unseeded bits at once) yields only `r_bits=b-2`; reverse/equality and block-sum redundancy yield no reduction. The stopping rule is triggered; there is **no** `O(n^(1/3))` algorithm or ECDLP claim.

---

## 6. Caveats and scope

- **Finite toy scope:** exact results are for b=5,7 (orders 17,31,67,107,127) and the specified networks/rules. They are not a universal theorem for arbitrary redundant elliptic networks, addition chains, or encodings.
- **Group words are atomic:** scalar bits and word-level group/block values are exact, but intermediate elliptic coordinates are not split into bit-level x/y arithmetic; partial coordinate-bit guesses are not modeled. Every word seed is charged `b` bits (and exact `log2 n` charging gives the same optima because `log2 n > b-1`). Bit-level coordinate splitting is a possible extension, not tested here.
- **Totality / valid witnesses:** all rules are total on valid witnesses, so closure is value-independent and no witness-dependent pruning occurs. Partial-domain rules or inconsistent seeds are outside this model.
- **Controls share topology:** opaque, modular-multiplication, and random reversible controls use the same dependency hypergraphs as the elliptic networks, so equal `r_peel` is structural by construction; this establishes absence of an elliptic advantage in this model, not equivalence of all possible encodings.
- **Stopping-set enumeration:** exhaustive subsets for `u <= 19` at b=5,7; packing is exact maximum disjoint packing; hitting-set dual checked against exact minimum bit seed sets. `r_var` counts group words as one variable deliberately to show why uncharged word guesses are misleading; `r_bits` is the meaningful seed entropy for the `2^{r_peel}` cost.
- **No cryptographic-scale claim:** toy discovery counts are diagnostic; no practical large-b implementation, preprocessing table, or independent audit is claimed here.

---

## 7. Files and reproduction

- `ERASURE_RECOVERY_OPTION.md` — this report.
- `erasure_recovery_toy.py` — deterministic exact toy (fixtures, four networks + diagnostic, exact closure, exhaustive minimum seed search, minimal stopping sets, controls, cost accounting).
- `erasure_recovery_output.txt` — exact run output: command, fixture checks, functionality table, exact `r_peel` and stopping-set tables, controls, cost accounting, counts, runtime.

Reproduce with:

```text
python erasure_recovery_toy.py
```

Last recorded output: runtime `9.026 s`; functionality rule evaluations `136,632` (0 mismatches); opaque-group `162,702` (0 mismatches); alternate-generator `108,468` (0 mismatches); random-chain pointwise checks `7,041` (0 violations); value-closure target checks `1,396` (0 failures). Deterministic: fixed fixtures, fixed integer seeds, no timing-dependent branches.

## Audit note (`ERASURE_RECOVERY_AUDIT.md`, negative/stopped stands for finite b5/7 toys)

Rerun256 non-runtime lines match, warm7.90s vs recorded9.026s; verified formal
model/r_bits-r_var/network counts/totality; exact r_bits net1/net2/net2nc/net4
4|6 net3 3|5, r_var net3 2|3; functionality136632/opaque162702/generators
108468/random7041/value1396 all0; stopping sets/packing2/3/hitting; witness
fakes rejected; atomic/topology caveats/cost/stopping supported. Corrections:
1. Sec1.3 "seed hits every stopping set iff recovers all scalar bits" needs
   qualification every stopping set contains a target scalar (true all tested).
2. Stopping item2 inverted: tested networks no exponential table(max4);
   generalized window tradeoff hypothetical/family-specific not triggered. Stop
   stands on items1,4,5/no generic advantage.
3. Asymptotic r_bits=b-O(1) label heuristic extrapolation beyond b5,7.
4. Minor: net2nc excluded from1396 value-closure loop/stopping table (independent
   check matches net2); output log2(n)=7 where b=7/ceil meant; clarify r_peel in
   2^r A means r_bits; net3 final1-bit block no window rules.
