# Horn / renamable-Horn / 2-SAT / affine strong backdoors under arithmetic recoding (Priority 7)

**Date:** 15 December 2026  
**Scope:** ordinary prime-field ECDLP, prime-order subgroup of order `n ~ p`; Priority 7 of `CODEX_NEXT_IDEAS_4.md`, status context through `RESEARCH_LOG.md` §139.  
**Artifacts (only new files):** `horn_affine_backdoors_toy.py`, `horn_affine_backdoors_output.txt` (deterministic run, command `python horn_affine_backdoors_toy.py`, **22.98 s**, output 396 lines, 38,344 bytes).  
**Verdict:** **negative / stopped for all structured mixed arithmetic encodings tested.** No exact encoding of 2-bit multiplication, serial/ripple addition, shared-input AND+XOR, or mux/Fredkin/Toffoli gates with positive backdoor demand has minimum strong-backdoor slope `r/b < 1/3` under disjoint block-copy packing; multiplication and serial addition are at `r/b >= 1/2`, and the few gates at exactly `1/3` fail once discovery cost is charged. Degenerate `r=0` cases are gates already in Horn/renamable-Horn/affine. Tiny random-circuit controls can show smaller ratios (`1/4` for RH/B/A at four nominal inputs) and a random relation seed has `r=0`; these are finite-size control phenomena, not structured arithmetic encodings. No `O(n^(1/3))` or ECDLP algorithm is claimed.

---

## 1. Definitions and exact detection criteria

A constraint system `F` is a conjunction of exact relations over variables `V`; `Sol(F) ⊆ {0,1}^V` is its model set. For `B ⊆ V` and an assignment `α ∈ {0,1}^B`, the residual `F|α` has

```
Sol(F|α) = { x ∈ {0,1}^{V\B} : (α, x) ∈ Sol(F) }.
```

`B` is a **strong L-backdoor** iff `F|α ∈ L` for **every** assignment `α` to `B`. Inconsistent residuals have empty model sets and are in all four languages; in the implementation only assignments in the projection of `Sol(F)` onto `B` need explicit testing.

All language membership is **semantic**, i.e. a property of the residual model set, so it is independent of whether a relation is written as a truth table, a CNF, or a set of gate constraints. For a residual relation `R` over its remaining variables:

| Language | Closure / detection criterion used (exact tuple enumeration) |
|---|---|
| **Horn** (`H`) | `R` closed under coordinatewise `AND`: `x ∧ y ∈ R` for all `x,y ∈ R`. Checked over all unordered pairs. |
| **Renamable Horn** (`RH`) | Exists flip vector `s` with `R ⊕ s = {x⊕s : x∈R}` closed under `AND`. Tested by exact search over all `2^m` flips (after exact reduction `m ≤ 12`), accelerated by filtering pairs `(x,y)` via `(x∧y) | (s & (x⊕y)) ∈ R`; a surviving flip is checked explicitly. |
| **2-SAT / bijunctive** (`B`) | `R` closed under coordinatewise ternary majority `maj(x,y,z) = (x∧y)|(x∧z)|(y∧z)`. Checked over distinct triples (repeated arguments are idempotent). |
| **Affine / XOR** (`A`) | `R` closed under coordinatewise ternary XOR `x⊕y⊕z ∈ R`. Equivalently, for nonempty `R` and `b∈R`, `{x⊕b : x∈R}` is an `F_2`-linear subspace; checked by pair-XOR closure of this translated set. Self-tests also check the literal ternary definition. |

**Exact preprocessing (used only after proof and self-test):** constant columns and *free product-factor* columns (columns `i` for which `|proj_{-i}(R)|·2 = |R|`) are removed. Removing a constant coordinate does not change membership in any of the four languages or minimum strong-backdoor size. If `R = R' × {0,1}`, then `R ∈ L` iff `R' ∈ L` for all four `L` (for RH, flipping the free coordinate is irrelevant and the product stays a product), and a strong backdoor never needs the free coordinate: `B` is strong iff `B \ {free variable}` is strong. This reduction is used for the reversible 18-raw-variable encoding (→ 12 effective variables) and for controls; it is verified against literal definitions in §5.

For a circuit graph encoding, `|Sol(F)| = 2^k` for `k` primary inputs; all residuals have at most `2^k` tuples. Every toy block has `k ≤ 5`, so exact residual tests are finite and small (`≤ 32` rows per block; `≤ 256` for the two-copy multiplier verification).

---

## 2. Why discovery cost matters

For circuit size `S` and strong-backdoor size `r`,

```
T = C_pre + C_find + 2^r · poly(S) + C_verify ,   success probability = 1 (deterministic exact).
```

Even if enumeration of the `2^r` backdoor assignments and solving each residual cost was free of discovery, the target `2^{b/3+o(b)}` already requires

```
r ≤ b/3 + o(b).
```

If **discovery** costs `3^r`, it alone must satisfy

```
3^r ≤ 2^{b/3}  ⇔  r log_2 3 ≤ b/3  ⇔  r ≤ b / (3 log_2 3) ≈ 0.210310 b.
```

A backdoor of size `b/3` is therefore useless when finding it costs `3^{b/3} = 2^{0.5283 b}`. More generally, for `k` disjoint copies of a block with input width `w`, effective variable count `m_eff`, and minimum backdoor `ρ`, `b = k w`, `r = k ρ`, `α = r/b = ρ/w`; exhaustive subset discovery `C_find ~ Σ_{i≤r} C(k m_eff, i)` has asymptotic exponent

```
log_2 C_find / b  →  (m_eff / w) · H_2(ρ / m_eff)      (H_2 = binary entropy, bits).
```

The table below compares the three relevant exponents with the target `1/3`:

| Cost model | Exponent per `b` | Requirement |
|---|---:|---|
| Enumeration only, `2^r · poly(S)` | `α = ρ/w` | `α ≤ 1/3 = 0.333333` |
| Discovery `3^r` plus enumeration | `α · log_2 3 = 1.584963 α` | `α ≤ 0.210310` |
| Exhaustive subset discovery `Σ_{i≤r} C(k m_eff,i)` | `(m_eff/w) H_2(ρ/m_eff)` | exponent `≤ 1/3` |

**Result from the toy (Section 3 table):** every block with `ρ>0` has `α·log_2 3 ≥ 0.528 > 1/3`, and every exhaustive subset-discovery exponent is `> 1/3` (minimum `1.0817` for mux, `1.4495` for FA-Tseitin RH/B/A, `1.9501` for Tseitin multiplier H/RH). Thus even where enumeration is at the boundary, both plausible generic discovery models exceed the target.

---

## 3. Exact encodings, membership, and minimum strong backdoors

All gadgets have ≤ 5 primary inputs and exact truth-table semantics. Encodings tested: direct truth tables; Tseitin gate constraints with auxiliary variables; signed/negated/redundant encodings; reversible gate formulations (Toffoli, Fredkin, CNOT, and a reversible 6-Toffoli + 2-CNOT 2-bit multiplier with 6 zero-initialised ancillas). Table gives `n_raw`, `n_eff` after exact constant/free reduction, number of solutions, base membership (`1` = whole relation already in `L`), and exact minimum strong backdoor `r`; `α = r/w` with `w` primary input bits.

| Encoding | Gadget | Family | w | n_raw | n_eff | sol | base H/RH/B/A | r H | r RH | r B | r A |
|---|---|---|---:|---:|---:|---:|---|---:|---:|---:|---:|
| xor_direct | XOR | direct | 2 | 3 | 3 | 4 | 0/0/0/1 | 2 | 1 | 1 | 0 |
| xnor_negated | XOR | negated | 2 | 3 | 3 | 4 | 0/0/0/1 | 2 | 1 | 1 | 0 |
| and_direct | AND | direct | 2 | 3 | 3 | 4 | 1/1/0/0 | 0 | 0 | 1 | 1 |
| nand_direct | AND | negated | 2 | 3 | 3 | 4 | 0/1/0/0 | 1 | 0 | 1 | 1 |
| fanout_direct | equality/fanout | direct | 1 | 3 | 3 | 2 | 1/1/1/1 | 0 | 0 | 0 | 0 |
| full_adder_direct | full adder | direct | 3 | 5 | 5 | 8 | 0/0/0/0 | 3 | 2 | 2 | 2 |
| full_adder_tseitin | full adder | Tseitin (3 aux) | 3 | 8 | 8 | 8 | 0/0/0/0 | 3 | 1 | 1 | 1 |
| mux_direct | MUX | direct | 3 | 4 | 4 | 8 | 0/0/0/0 | 1 | 1 | 1 | 1 |
| half_adder_direct | shared-input AND+XOR | direct | 2 | 4 | 4 | 4 | 0/0/0/0 | 2 | 1 | 1 | 1 |
| half_adder_dualrail_neg | shared-input AND+XOR | redundant/signed | 2 | 6 | 6 | 4 | 0/0/0/0 | 2 | 1 | 1 | 1 |
| mul2_direct | 2-bit multiplier | direct | 4 | 8 | 8 | 16 | 0/0/0/0 | 3 | 3 | 3 | 3 |
| mul2_negated_outputs | 2-bit multiplier | negated outputs | 4 | 8 | 8 | 16 | 0/0/0/0 | 4 | 3 | 3 | 3 |
| mul2_tseitin | 2-bit multiplier | Tseitin (4 aux) | 4 | 12 | 12 | 16 | 0/0/0/0 | 2 | 2 | 3 | 3 |
| mul2_redundant_copies | 2-bit multiplier | redundant copies | 4 | 12 | 12 | 16 | 0/0/0/0 | 3 | 3 | 3 | 3 |
| mul2_parity_aux | 2-bit multiplier | redundant parity aux | 4 | 9 | 9 | 16 | 0/0/0/0 | 4 | 3 | 3 | 3 |
| mul2_reversible_gates | 2-bit multiplier | reversible gates | 4 | 18 | 12 | 16 | 0/0/0/0 | 2 | 2 | 3 | 3 |
| ripple2_direct | 2-bit serial/ripple adder | direct | 5 | 8 | 8 | 32 | 0/0/0/0 | 5 | 4 | 4 | 4 |
| ripple2_aux_carry | 2-bit serial/ripple adder | Tseitin/aux carry | 5 | 9 | 9 | 32 | 0/0/0/0 | 5 | 4 | 4 | 4 |
| toffoli_direct | Toffoli | direct/reversible | 3 | 4 | 4 | 8 | 0/0/0/0 | 2 | 1 | 2 | 1 |
| toffoli_tseitin | Toffoli | Tseitin (1 aux) | 3 | 5 | 5 | 8 | 0/0/0/0 | 2 | 1 | 1 | 1 |
| fredkin_direct | Fredkin | direct/reversible | 3 | 5 | 5 | 8 | 0/0/0/0 | 1 | 1 | 1 | 1 |
| cnot_reversible | CNOT | reversible | 2 | 4 | 4 | 4 | 0/0/0/1 | 2 | 1 | 1 | 0 |

**Observed structure (exact for these encodings):**

- **Tseitin auxiliaries help some languages, but not enough for multiplication.** Full-adder Tseitin lowers RH/B/A from `2` to `1` (witness `t = a⊕b`); multiplier Tseitin lowers H/RH from `3` to `2` (H witness `{c1, t1=a1b0}`, RH witness `{a0, t1=a1b0}`), but B/A stay at `3` and the slope `ρ/w` remains `≥ 1/2`. Direct multiplier has slope `3/4` for all four languages.
- **Signed/negated encodings change Horn only where they should.** Output-negating XOR leaves all four `r` unchanged. NAND changes Horn from `0` (AND) to `1` while RH stays `0` (renamable Horn is invariant under flipping); negating all multiplier outputs raises Horn from `3` to `4` while RH/B/A remain `3`. Renamable Horn, 2-SAT and affine are invariant under variable negation, as they must be.
- **Redundant encodings did not reduce any minimum.** Duplicate output copies, a redundant affine parity bit `q = c0⊕c1⊕c2⊕c3`, and dual-rail input negation copies leave the minima unchanged (or worsen Horn for the parity bit: `4` vs `3`); e.g. multiplier redundant copies remain `3` for all four languages.
- **Reversible formulation is semantically equivalent to Tseitin after exact constant elimination.** The 6-Toffoli + 2-CNOT multiplier has 18 raw variables; its 6 zero-initialised ancillas are constant columns, leaving 12 effective variables. Its reduced solution set equals the Tseitin-multiplier relation under the wire mapping (`g1=c0, g2=t1, g3=t2, g4=t3, g5=c1, g6=t4, g7=c3, g8=c2`), and all four minimum backdoor sizes match exactly (`2,2,3,3`). Toffoli/Fredkin/CNOT direct relations give the expected reversible-gate minima (`Fredkin` fix `a` → `1`; `CNOT` affine base membership `1` with `r_A=0`).
- **Fanout alone is harmless; shared fanout into nonlinear gates is not.** Equality/fanout `x=y=z` is in all four languages (`r=0`). Half-adder with shared inputs `a,b` feeding both `a&b` and `a⊕b` has `H=2`, `RH=B=A=1` (fix `a` or `b`), slope `1/2` or `1`; dual-rail negation copies do not change this.
- **Discovery counts (exact, from output Section 2).** Examples: `mul2_tseitin` H: `r=2`, `cand=61`, `full_le=79`, `slices=150`; RH: `r=2`, `cand=21`, `full_le=79`, `slices=46`; B/A: `r=3`, `cand=80`, `full_le=299`, `slices=93`. `full_adder_tseitin` RH/B/A: `r=1`, `cand=7`, `full_le=9`, `slices=8`. `mux_direct` all: `r=1`, `cand=2`, `full_le=5`, `slices=3`. Complete per-encoding/per-language counts and witnesses are in `horn_affine_backdoors_output.txt` Sections 1–3.

**Slope summary.** For structured encodings with `r>0`: 2-bit multiplier slopes are `3/4` (direct, negated, redundant, parity, B/A of Tseitin) or `1/2` (H/RH of Tseitin/reversible). Ripple adder slopes are `4/5` (RH/B/A) and `1` (H), direct or aux-carry. Full adder direct is `2/3` (RH/B/A) or `1` (H); Tseitin FA is `1/3` (RH/B/A) or `1` (H). Mux, Fredkin, Toffoli (RH and A), and Tseitin Toffoli (RH/B/A) sit **exactly at `1/3`**. No structured arithmetic encoding tested has `r>0` with `α<1/3`. Cases with `α=0` are gates already in the language (XOR/CNOT for `A`, AND for `H/RH`, equality/fanout for all four).

---

## 4. Controls

### 4.1 Positive planted backdoor controls (all PASS)

Parity relations of arity 3,4,5 test H/RH/B (planted `n-1` variables for H, `n-2` for RH/B; all smaller subsets fail exactly). Disjoint products of `AND` gates test A and B (plant one input per AND gate for B/A; all smaller subsets fail). The planted set is explicitly verified strong and has size equal to the exact found minimum.

| Control | n | sol | planted / expected / found H | RH | B | A | Status |
|---|---:|---:|---|---|---|---|---|
| parity3 | 3 | 4 | 2/2/2 | 1/1/1 | 1/1/1 | 0/0/0 | PASS |
| parity4 | 4 | 8 | 3/3/3 | 2/2/2 | 2/2/2 | 0/0/0 | PASS |
| parity5 | 5 | 16 | 4/4/4 | 3/3/3 | 3/3/3 | 0/0/0 | PASS |
| AND^1 | 3 | 4 | 0/0/0 | 0/0/0 | 1/1/1 | 1/1/1 | PASS |
| AND^2 | 6 | 16 | 0/0/0 | 0/0/0 | 2/2/2 | 2/2/2 | PASS |
| AND^3 | 9 | 64 | 0/0/0 | 0/0/0 | 3/3/3 | 3/3/3 | PASS |

### 4.2 Random relation / permutation / circuit controls

Seeded deterministic controls, exact minima `r` (nominal slope in parentheses; `randrel` nominal `w` is only the matching structured width, not a circuit input width).

| Control | n_raw | n_eff | sol | w_nom | H | RH | B | A |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| randrel_n5t8 s1 | 5 | 5 | 8 | 3 | 2(.67) | 1(.33) | 1(.33) | 2(.67) |
| randrel_n5t8 s2 | 5 | 5 | 8 | 3 | 3(1.00) | 1(.33) | 1(.33) | 2(.67) |
| randrel_n5t8 s3 | 5 | 5 | 8 | 3 | 2(.67) | 0(.00) | 0(.00) | 3(1.00) |
| randrel_n8t16 s1 | 8 | 8 | 16 | 4 | 4(1.00) | 3(.75) | 3(.75) | 3(.75) |
| randrel_n8t16 s2 | 8 | 8 | 16 | 4 | 5(1.25) | 3(.75) | 3(.75) | 4(1.00) |
| randrel_n8t16 s3 | 8 | 8 | 16 | 4 | 4(1.00) | 3(.75) | 3(.75) | 4(1.00) |
| randperm k4 s1–s3 | 8 | 8 | 16 | 4 | 4(1.00) | 3(.75) | 3(.75) | 3(.75) |
| randperm k5 s1–s2 | 10 | 10 | 32 | 5 | 5(1.00) | 4(.80) | 4(.80) | 4(.80) |
| randcirc s2 | 12 | 11 | 16 | 4 | 4(1.00) | 1(.25) | 2(.50) | 1(.25) |
| randcirc s5 | 12 | 11 | 16 | 4 | 3(.75) | 1(.25) | 1(.25) | 1(.25) |
| randcirc s6 | 12 | 12 | 16 | 4 | 4(1.00) | 2(.50) | 2(.50) | 3(.75) |
| randcirc s10 | 12 | 12 | 16 | 4 | 3(.75) | 1(.25) | 2(.50) | 2(.50) |

**Interpretation.**

- At 4 input bits, the direct multiplier minima (`3,3,3,3`; H slope `0.75`) are essentially the **same as random permutations/relations** (`3,3,3` for RH/B/A; H `4–5`). Only Tseitin/reversible multiplier auxiliaries improve H/RH to `2` (`0.5`); B/A stay at random-baseline `3` (`0.75`). Small direct truth-table backdoors therefore give **no evidence of exploitable arithmetic structure**; they are at the generic finite-size baseline.
- Tiny **random circuits** can have even smaller ratios (`RH/B/A=1`, nominal slope `0.25` at `w=4`), and `randrel_n5t8_s3` happens to lie in RH and B (`r=0`). This is a finite-size saturation/control effect: fixing one binary gate output leaves a small/binary residual relation, and small random relations can accidentally be tractable. It is **not** a structured arithmetic encoding and does not scale into an inverse-computation mechanism; it is the clearest warning against overgeneralizing from tiny truth tables.
- Positive planted controls confirm that the search detects genuine backdoors of sizes `1,2,3,4` in all four languages when they exist.

---

## 5. Disjoint packing lower bounds, additivity, and stopping rule

### 5.1 Valid packing bound (component/product form)

For a disjoint product `F = F_1 × ... × F_k` on pairwise disjoint variable sets `V_i`, let `ρ_i` be the minimum strong `L`-backdoor size of `F_i`. Then

```
any strong L-backdoor B of F satisfies |B ∩ V_i| ≥ ρ_i for every i,
so |B| ≥ ρ_1 + ... + ρ_k,
and conversely a union of per-copy minimum backdoors is strong, hence
minBD_L(F) = Σ_i ρ_i.
```

**Proof.** Suppose `|B ∩ V_i| < ρ_i`. By definition of `ρ_i` there is an assignment `α_i` to `B ∩ V_i` such that the slice `F_i|α_i` is not in `L`. That slice is nonempty (empty is in every `L`). Extend `α_i` to a global solution of `F` (possible because each copy is satisfiable and variables are disjoint), giving a satisfying assignment `α` to `B`; the residual `F|α` is `F_i|α_i` times a nonempty residual on the other copies. Projection onto `V_i` of a relation in `H`, `RH`, `B` or `A` is again in that language (all four are closed under projection), so if the product were in `L`, then `F_i|α_i` would be in `L`, contradiction. Hence `|B ∩ V_i| ≥ ρ_i` for every copy. The converse union is immediate. ∎

For identical copies of a block with input width `w`, `k` copies have `b=kw` primary input bits and minimum `r(k)=kρ`, so the packing lower bound is **exact** and grows linearly with `b` by construction.

**Exact additivity verification (direct exhaustive solver on unions, output Section 5):**

| Block | k | n_union | sol | block r (H,RH,B,A) | union r (H,RH,B,A) | Additive |
|---|---:|---:|---:|---|---|---|
| XOR direct | 2 | 6 | 16 | (2,1,1,0) | (4,2,2,0) | True |
| XOR direct | 3 | 9 | 64 | (2,1,1,0) | (6,3,3,0) | True |
| AND direct | 2 | 6 | 16 | (0,0,1,1) | (0,0,2,2) | True |
| half-adder direct | 2 | 8 | 16 | (2,1,1,1) | (4,2,2,2) | True |
| MUX direct | 2 | 8 | 64 | (1,1,1,1) | (2,2,2,2) | True |
| full-adder direct | 2 | 10 | 64 | (3,2,2,2) | (6,4,4,4) | True |
| full-adder Tseitin | 2 | 16 | 64 | (3,1,1,1) | (6,2,2,2) | True |
| Toffoli direct | 2 | 8 | 64 | (2,1,2,1) | (4,2,4,2) | True |
| mul2 direct | 2 | 16 | 256 | (3,3,3,3) | (6,6,6,6) | True |

**Why not naive partial-assignment patterns?** A non-`L` slice of a partial assignment is *not* a valid hitting-set obstruction: the XOR3 relation with `a=1` fixed gives a non-Horn slice, yet `B={b,s}` is a strong Horn backdoor disjoint from `{a}` (verified in self-tests). Further fixing can repair a non-`L` partial residual, so only product-disjoint component obstructions (or full per-copy minima combined with the additivity theorem) give valid packing bounds.

### 5.2 Packing bounds for multiplication, fan-out, serial addition

| Family / encoding | w | ρ H | ρ RH | ρ B | ρ A | slopes α=ρ/w | Packing / stopping |
|---|---:|---:|---:|---:|---:|---|---|
| 2-bit multiplier direct / negated / redundant / parity | 4 | 3–4 | 3 | 3 | 3 | H 0.75–1.0; RH/B/A 0.75 | `kρ` > target at `k=1`; STOP |
| 2-bit multiplier Tseitin / reversible | 4 | 2 | 2 | 3 | 3 | H/RH 0.50; B/A 0.75 | `kρ` > target at `k=1`; STOP |
| ripple/serial 2-bit adder direct / aux | 5 | 5 | 4 | 4 | 4 | H 1.00; RH/B/A 0.80 | `kρ` > target at `k=1`; STOP |
| shared-input AND+XOR half-adder | 2 | 2 | 1 | 1 | 1 | H 1.00; RH/B/A 0.50 | `kρ` > target at `k=1`; STOP |
| full-adder direct | 3 | 3 | 2 | 2 | 2 | H 1.00; RH/B/A 0.667 | `kρ` > target at `k=1`; STOP |
| full-adder Tseitin | 3 | 3 | 1 | 1 | 1 | H 1.00; RH/B/A 0.333 | H STOP(enum); RH/B/A `=1/3` zero slack, discovery fails; STOP |
| mux / Fredkin | 3 | 1 | 1 | 1 | 1 | 0.333 all | `=1/3` zero slack; `3^1=3>2^{3/3}=2`, subset discovery `C_find+2^r >2`; STOP |
| Toffoli direct / Tseitin | 3 | 2 | 1 | 2 or 1 | 1 | H 0.667; RH 0.333; A 0.333 | H STOP(enum); RH/B/A zero-slack/discovery STOP |
| fanout equality only | 1 | 0 | 0 | 0 | 0 | 0.000 all | in all four L; no obstruction from fanout alone |

**Stopping rule applied:** stop an encoding once its packing lower bound gives `r/b > 1/3` (even ideal enumeration exceeds the target), or `r/b = 1/3` with `3^r` or exhaustive subset discovery exceeding `2^{b/3}` (zero slack). Every mixed arithmetic encoding is stopped: multiplication/serial addition already at `k=1` by enumeration exponent (`≥ 1/2 > 1/3`); mux/Fredkin/FA-Tseitin (RH/B/A)/Toffoli (RH/B/A) at `k=1` by zero slack (`2^{1}=2` meets `2^{3/3}=2` exactly, but `3^1=3>2` and the exact exhaustive `C_find+2^r` is `5+2=7` for mux, `9+2=11` for FA-Tseitin RH/B/A, etc., exceeding `2`). As `k` grows the gaps `2^{kρ}` and discovery counts are exponential.

---

## 6. Full cost accounting, memory, preprocessing, verification, success

For a real inverse scalar-multiplication circuit with `b=⌈log_2 n⌉` and circuit size `S` (polynomial in `b`), using a strong `L`-backdoor `B` of size `r`:

```
T_total = C_pre + C_find + 2^r · ( T_solve(L, residual) + T_verify_scalar ) / s ,
```

with `s` the success probability per attempt. In this exact deterministic study `s=1` for finding/verifying a satisfying assignment when one exists; final scalar verification in a real ECDLP application costs `O(log n)` group operations (negligible compared with `2^r poly(S)`), and false candidates would be rejected by checking `[k]G=Q`.

- **Preprocessing (`C_pre`):** exact local truth-table construction for gates of bounded arity (`O(2^arity)` per constraint), constant/free-factor reduction (`O(n |Sol|)` in the toy), and residual-membership caching. In the toy, blocks have `k≤5` primary inputs; building block solutions enumerates `2^k ≤ 32` rows per block (≤256 for the two-copy multiplier check), and the measured run did 112,244 membership calls with 102,344 cache hits and 9,900 distinct relation checks (19.55 s first run; final output run 22.98 s including all controls/self-tests). Preprocessing is charged in the run time; it is not free.
- **Discovery (`C_find`):** exhaustive subset search over `m_eff` variables in increasing size; worst-case `Σ_{i≤r} C(m_eff,i)` candidates, each with ≤ `2^k` slice tests. Exact toy values are listed per encoding/language in output Section 2 (e.g., mul2_tseitin H `79` subset candidates, `150` slices; direct multiplier B/A `93` candidates, `51` slices). Asymptotically, for disjoint copies this is `Σ_{i≤r} C(k m_eff,i)` with exponent `(m_eff/w) H_2(ρ/m_eff)` (>1/3 for every positive-slope block here), and `3^r` discovery is even stricter (`α ≤ 0.2103`).
- **Enumeration / solving (`2^r poly(S)`):** for each backdoor assignment, test/solve the residual in the tractable class: Horn closure/solving, renamable Horn (2-SAT on flip variables plus Horn solve), 2-SAT/bijunctive (implication graph), affine (Gaussian elimination over `F_2`). All are polynomial in the residual representation size `S`; `2^r` assignments are processed sequentially. Enumeration exponent alone requires `α ≤ 1/3`; here multiplication/serial-addition blocks violate this at `k=1` (`α≥0.5`), while mux/FA-Tseitin/Toffoli hit `α=1/3` with no slack and fail discovery.
- **Memory:** toy blocks store at most `18` raw variables (`12` effective) and `≤256` tuples for the largest two-copy exact verification; global cache `9,900` entries. For the target method, sequential branching stores `O(S + r)` working memory plus the residual solver's polynomial memory; backdoor assignments need not all be stored simultaneously. Materialising the full `2^b`-row global relation of a real inverse circuit is **not** part of the toy method and would be exponential; the toy's exact relation enumeration is only a small-block diagnostic.
- **Verification:** every claimed minimum is verified two ways: (i) exact exhaustive check that all subsets of size `< r` fail and the reported `B` is strong across all satisfying `α`; (ii) independent literal closure brute force on representative small gadgets (44 comparisons PASS; 68 literal-vs-engine membership comparisons PASS) plus explicit witness-flip assertion inside the renamable-Horn test. Reversible-multiplier equivalence to Tseitin is checked by an explicit wire-mapping equality of solution sets.
- **Success probability:** deterministic exact membership/closure tests and exhaustive subset search; `s=1` in the toy. No heuristic SAT/oracle assumptions, and no unverified sparse-sample claims are used. Performance is not claimed beyond the measured 22.98 s; all sizes and count tables are in `horn_affine_backdoors_output.txt`.

---

## 7. What was falsified, stopping outcome, and caveats

1. **Small backdoors exist for individual arithmetic blocks; the obstruction is quantitative.** Exact minima for 2-bit multiplication are `3` (4 inputs, slope `0.75`) direct and `2` for H/RH Tseitin/reversible (slope `0.50`); ripple addition is `4/5` (`0.80`) or `5/5` (`1.0`). Disjoint-copy packing makes these linear in `b`: `minBD(k copies)=kρ` (proved and verified on nine product families). Thus the minimum backdoor grows linearly with block-copy input width, and all multiplication/serial-addition encodings already exceed `b/3` at `k=1`.
2. **No tested structured encoding beats `b/3` with positive backdoor demand.** Mux, Fredkin, Toffoli (RH/A), Tseitin Toffoli (RH/B/A), and FA-Tseitin (RH/B/A) attain exactly `b/3`; their enumeration is at best on the target boundary, while `3^r` discovery (`0.528 b`) and exhaustive subset discovery (`≥1.08 b`) both exceed `b/3`. Only degenerate gates already in the language (`r=0`: XOR/CNOT for affine, AND for Horn/RH, equality/fanout for all four) are below `1/3`.
3. **Auxiliary/encoding recoding is not a free win.** Tseitin auxiliaries reduce FA RH/B/A `2→1` and multiplier H/RH `3→2`, but leave multiplication B/A at `3` and never lower positive slope below `1/3`. Negation changes Horn (NAND `1` vs AND `0`; negated multiplier outputs `4` vs `3`) but not RH/B/A. Redundant copies/parity do not help. Reversible gate formulation is isomorphic to Tseitin after removing initialised ancillas.
4. **Controls and caveats.** Positive planted controls PASS for all four languages. Random controls show that at 4 inputs direct multiplier minima are indistinguishable from random permutations/relations for RH/B/A, and random circuits can even have RH/B/A `1` (nominal `0.25` at `w=4`); one small random relation seed is accidentally in RH/B (`r=0`). These underscore that finite truth-table results must not be overgeneralized: the negative verdict is for the **specific structured arithmetic encodings and disjoint-copy packing model**, not a theorem about all possible recodings, all gate libraries, or real inverse scalar-multiplication circuits. Shared variables across blocks, non-disjoint composition, or a fresh encoding family could change per-block minima and additivity; any such candidate would have to pass the same exact tests and discovery accounting.
5. **No `O(n^(1/3))` claim.** This is a finite structural negative result. It rules out the tested direct/Tseitin/signed/redundant/reversible gadget encodings as sources of a budget-feasible strong-backdoor reduction under the standard `3^r` or subset discovery accounting, and supplies an exact falsifiable template (packing + discovery + positive/random controls) for any future encoding claim.

---

## 8. Reproduction

```
cd workspace
python horn_affine_backdoors_toy.py > horn_affine_backdoors_output.txt
```

Deterministic seeds throughout; final recorded run: Python 3.13.14, 22.98 s, 396 lines, 38,344 bytes. The script runs all 22 encodings × 4 languages, positive/random controls, nine exact additivity checks, and literal self-tests; all assertions pass.

## Audit note (`HORN_AFFINE_BACKDOORS_AUDIT.md`, negative stands with tightened wording)

Independent brute-force rebuild of22 encodings reproduced all88 min strong-
backdoor values;78 positive cells none r/w<1/3,16 exactly1/3;68 membership/44
literal-min/9 product/exponents/slopes/thresholds check; rerun20.14s vs22.98s,
396 lines identical except time; packing/additivity proof valid; multiplication/
ripple slopes>=1/2 fail enumeration k1. Corrections:
1. Discovery-based rejection of 1/3-slope gates (mux,Fredkin,some Toffoli,
   FA-Tseitin RH/B/A) is model-dependent: global3^r/subset discovery ignores
   cheap per-copy local discovery, bringing total to2^{b/3+o(b)} (boundary, not
   above).
2. "m<=12" false globally; RH checks reach reduced m16 and256 tuples in two-copy
   product checks.
3. Reduction invariance correct but not exercised by script literal self-tests;
   cited cross-reference wrong.
4. "Every minimum verified two ways" overstated; literal brute force only11
   small gadgets.
5. Random-baseline text contradicts table (randrel_n8t16 has A3,4,4 not all3);
   only randcirc_s5 has RH=B=A=1 simultaneously.
6. Product-enumeration scope wording (<=5-input blocks vs256-tuple two-copy).
7. Semantic residual membership vs syntactic residual solver caveat explicit.
   No O(n^(1/3))/ECDLP claim.
