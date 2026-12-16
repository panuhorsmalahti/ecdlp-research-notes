# Even delta-matroid constraint realization of tiny reversible/arithmetic gadgets (Priority 6)

**Date:** 15 December 2026  
**Scope:** ordinary prime-field ECDLP `Q = [k]G`, prime subgroup order `n ≈ p ≈ 2^b`, total expected time `O(n^(1/3+o(1)))`, excluding Bernstein–Lange preprocessing.  
**Artifacts:** `even_delta_matroid_toy.py`, `even_delta_matroid_output.txt`  
**Exact run:** `python even_delta_matroid_toy.py` (Python 3.13.14, deterministic RNG seed `20261215`; final output-file wall time 60.09 s, under the 2-minute limit; output file 16.1 kB).  
**Verdict:** **negative / stopped for this route.** No `O(n^(1/3))` claim is made. The study isolates a sharp distinction:

1. As a **single constraint relation with any number of existentially quantified auxiliaries**, every non-parity-homogeneous gadget tested (AND, OR, NAND, majority, half/full adder, mux, copied-control CNOT, controlled swap, 2-bit multiplier) and high-arity equality `EQ_d (d>=3)` is **not realizable** as an even delta-matroid relation. A short projection obstruction (Theorem 1) proves this for **all** auxiliary counts, not just the bounded search domains.
2. In a **weaker "at most two occurrences" CSP**, some of these gadgets are expressible as conjunctions of 2–3 small ternary eligible constraints with small auxiliary counts (AND/OR/NAND with 3 aux, half-adder with 2 aux, EQ3 and CNOT with 0 aux). These decompositions are **standalone only**: their external ports occur twice inside, or they use degree-1 internal auxiliaries, so they are not composable exact-two gadgets.
3. Under **CODEX's exact-two edge-CSP convention** (every variable occurs in exactly two local constraints), a boundary-parity theorem (Theorem 2) **unconditionally** rules out every composable gadget whose input/output relation has mixed Hamming-weight parity (AND, OR/NAND, majority, either adder with carry output exposed, mux, controlled swap, copied-control CNOT, 2-bit multiplier) and rules out 3-port fan-out (2-way copy, `EQ3`), regardless of auxiliary count, arity, or decomposition. At least one ineligible constraint (an "exception") is therefore unavoidable inside each such gate sub-circuit.
4. For a complete arithmetic round the gate-level exception count is `Theta(b^2)` (`b^2` for one `b`-bit schoolbook multiplication; `10b^2+14b` for one x-only Montgomery ladder scalar-bit round), far above `b/3`. Even under an optimistic bundled-exception model with relation table size charged, the exponent is at least `2b` (single multiplication) or `2*sqrt(10)*b ≈ 6.32b` (ladder round), both greater than `b/3`. **Stopping rule triggered.**

---

## 1. Definitions

### 1.1 Even delta-matroid

Let `V` be a finite ground set (here the wires of a gadget or CSP). A family `F ⊆ 2^V` is an **even delta-matroid** (CODEX's terminology: same-parity delta-matroid) iff:

1. **Same parity / nonemptiness:** `F != ∅` and there exists `p ∈ {0,1}` such that `|S| ≡ p (mod 2)` for every `S ∈ F`.
2. **Symmetric exchange axiom:** for all `X, Y ∈ F` and every `u ∈ X Δ Y`, there exists `v ∈ (X Δ Y) \ {u}` such that `X Δ {u,v} ∈ F`.

(Some texts say "all feasible sets even"; allowing both parities is equivalent up to twisting by a fixed element and is the convention stated in `CODEX_NEXT_IDEAS_4.md` Priority 6. The check used here accepts either uniform parity.)

### 1.2 Constraint realization on variable subsets

A Boolean relation `R ⊆ {0,1}^V` has support family
`F(R) = { S ⊆ V : 1_S ∈ R }`.
The relation `R` is **eligible** iff `F(R)` is an even delta-matroid. A local constraint `R` on scope `V` is realized in a CSP by listing its feasible tuples; on `w = |V|` variables this table has at most `2^w` tuples (size `Theta(2^w)` if dense, explicitly charged below).

### 1.3 Variable fan-out and equality copies

If a signal `x` is consumed by `d` local constraints, one may replace it by copies `x_1,...,x_d` with equality constraints. The direct `d`-ary equality relation is
`EQ_d = { (b,...,b) : b ∈ {0,1} }`, support family `{∅, {x_1,...,x_d}}`.
`EQ_2` is eligible (two sets of even size, exchange holds), and a binary equality constraint can be used as a wire. For `d >= 3`, `EQ_d` is not eligible: `d` odd fails same-parity (`0` vs `d`); `d` even (`d >= 4`) satisfies parity but fails symmetric exchange (`X=∅`, `Y={x_1,...,x_d}`, `u=x_1`: no `v` gives `{x_1,v} ∈ F`). The "at-most-two" decomposition `EQ_{x,y} ∧ EQ_{x,z}` realizes `EQ_3` as two separate `EQ_2` constraints, but the conjoined derived relation is ineligible.

### 1.4 Edge-CSP conventions and what an eligible realization would enable

- **At most two occurrences:** each variable appears in at most two constraints; degree-1 variables are allowed. This is the convention used in the bounded multi-constraint decomposition search (Section 4), because it is more permissive.
- **Exactly two occurrences (CODEX):** every variable appears in exactly two local constraints. Equivalently, variables are edges of the constraint–variable incidence structure. The parity obstruction Theorem 2 is stated for this convention.

**Context (not an assumed solver):** Kazda, Kolmogorov and Rolínek, *Even Delta-Matroids and the Complexity of Planar Boolean CSPs* (arXiv:1602.03124), show that Boolean **planar** CSPs whose local relations are even delta-matroids are solvable in polynomial time. This is the tractability mechanism cited by CODEX; it is not implemented or invoked as an oracle here.

If inverse scalar multiplication (scalar bits, intermediate field coordinates, carry bits, projective words) had an explicit compilation into a **planar** edge-CSP of size `S` with every local relation an even delta-matroid and at most `r` exceptional (ineligible) constraints handled by branching, then:

- one could decide existence of a scalar/point preimage by `2^r` calls to the polynomial-time planar edge-CSP algorithm, i.e. time `C_realization + 2^r poly(S)` (with `C_realization` charged separately when reusable);
- for `r <= b/3 + o(b)` and `S = 2^{o(b)}` (equivalently max relation arity `w_max <= b/3+o(b)` once explicit `Theta(2^w)` tables are charged), this would meet the `2^{b/3+o(b)}` total-time target;
- the planarity of the global incidence graph is a separate requirement not verified in this toy study. The obstructions below are local algebraic facts about individual gadgets and their interfaces, so they apply whether or not the global graph is planar.

---

## 2. Two exact obstruction lemmas

These are the conceptual core of the study and are verified computationally on all tiny instances in the output.

### Theorem 1 (projection / WSE obstruction; single even delta-matroid relation with arbitrary auxiliaries)

Let `R ⊆ {0,1}^V` be nonempty and suppose there exists an even delta-matroid family `F' ⊆ 2^{V ∪ A}` on any finite auxiliary set `A` whose projection onto `V` is `R`, i.e. `R = { S ⊆ V : ∃T ⊆ A, S ∪ T ∈ F' }`. Then `R` satisfies the **weak symmetric exchange (WSE)** condition:

> For all `X, Y ∈ R` and every `u ∈ X Δ Y`, either
> (i) there exists `v ∈ (X Δ Y) \ {u}` with `X Δ {u,v} ∈ R`, or
> (ii) `X Δ {u} ∈ R`.

**Proof.** Choose arbitrary lifts `X̃ = X ∪ T_X` and `Ỹ = Y ∪ T_Y` in `F'` (nonempty fibers exist by projection `R`). Since `u ∈ X Δ Y ⊆ X̃ Δ Ỹ`, the symmetric exchange axiom in `F'` supplies `ṽ ∈ (X̃ Δ Ỹ)\{u}` with `Z̃ = X̃ Δ {u,ṽ} ∈ F'`. If `ṽ ∈ V`, then `v = ṽ ∈ (X Δ Y)\{u}` and the projection of `Z̃` is `X Δ {u,v} ∈ R`, giving (i). If `ṽ ∈ A`, then the `V`-part of `Z̃` is `X Δ {u}`, giving (ii). ∎

Consequences used in this study:

- If `R` fails same-parity, it is not an even delta-matroid itself, but Theorem 1 may still be checked: for AND2, OR2, NAND2, majority, half/full adder, mux, `CNOT_COPY`, `CSWAP`, `EQ3`, `EQ4`, and the 2-bit multiplier, WSE fails with an explicit witness. Hence **no auxiliary extension of any size exists** as a single relation.
- WSE is necessary but not sufficient: 2 of 32 random relations in the negative control pass WSE but fail the full delta-matroid exchange check.

### Theorem 2 (boundary parity law; exact-two same-parity CSP sub-circuits)

Let `C` be a collection of constraints `C_1,...,C_m` on variables `V`, where each constraint relation `R_j` is same-parity with constant parity `p_j ∈ {0,1}` (in particular every even delta-matroid relation). Let `B ⊆ V` be the **interface**: variables occurring in exactly **one** constraint of `C`; let every variable in `V \ B` occur in exactly **two** constraints of `C`. Then every satisfying assignment `a` of `C` satisfies

```
Σ_{b ∈ B} a_b  ≡  Σ_{j=1}^m p_j  (mod 2).
```

In particular, the projection relation of `C` onto its interface `B` is same-parity.

**Proof.** For each constraint `j`, `Σ_{v ∈ scope(C_j)} a_v ≡ p_j (mod 2)`. Summing over all `j` gives `Σ_{v∈V} deg_C(v) a_v ≡ Σ_j p_j (mod 2)`. Variables in `V\B` have degree `2`, contributing `0` mod 2; variables in `B` have degree `1`, leaving `Σ_{b∈B} a_b`. ∎

Consequences in the exact-two edge-CSP convention: in a global CSP where every variable occurs in exactly two constraints, every sub-CSP has interface variables of internal degree 1 and internal variables of internal degree 2. Therefore:

- **Every gate with mixed-parity input/output relation is impossible as a composable exact-two sub-CSP** of same-parity (hence even delta-matroid) constraints, regardless of auxiliaries, arity, or internal decomposition. This applies to AND2 (weights `{0,1,3}`), OR2, NAND2, majority, half adder with carry port exposed, full adder, mux, `CNOT_COPY`, `CSWAP`, and the 2-bit multiplier. An ineligible ("exception") constraint is unavoidable inside each such gate sub-circuit.
- **3-port fan-out (2-way copy) is impossible:** one producer plus two consumers gives 3 interface ports with relation `EQ_3`, whose tuples `000` (weight 0, even) and `111` (weight 3, odd) violate the fixed boundary parity. This holds for any internal realization. (`EQ_4`, 4 interface ports, has uniform even parity and is not ruled out by Theorem 2; it does fail single-relation WSE, and bounded search finds no at-most-two realization at k<=2.)
- **If "at most two" occurrences are allowed**, degree-1 internal auxiliaries appear in `B` and their free values can absorb parity; the obstruction then only constrains the parity of `B = interface ∪ degree-1 internal variables`, not the external ports alone. This is exactly how the standalone AND/OR/NAND decompositions in Section 4 evade Theorem 2; they are not exact-two composable gadgets.

---

## 3. Gadget checks and bounded existential auxiliary search

All gadgets are enumerated exactly on their full support family; widths `w`, feasible tuple counts `|R|`, and relation table sizes `2^w` are reported in `even_delta_matroid_output.txt` Section [2].

| gadget | wires `w` | table `2^w` | `|R|` | weight parities | DM on scope | WSE (Theorem 1) |
|---|---:|---:|---:|---|---|---|
| `XOR2` (`z=x xor y`) | 3 | 8 | 4 | `{0}` | PASS | PASS |
| `XOR3` (4-bit even parity) | 4 | 16 | 8 | `{0}` | PASS | PASS |
| `EQ2` | 2 | 4 | 2 | `{0}` | PASS | PASS |
| `EQ3` | 3 | 8 | 2 | `{0,1}` | FAIL (parity) | FAIL |
| `EQ4` | 4 | 16 | 2 | `{0}` | FAIL (exchange) | FAIL |
| `AND2` | 3 | 8 | 4 | `{0,1}` | FAIL (parity) | FAIL |
| `OR2` | 3 | 8 | 4 | `{0,1}` | FAIL (parity) | FAIL |
| `NAND2` | 3 | 8 | 4 | `{0,1}` | FAIL (parity) | FAIL |
| `MAJ3` | 4 | 16 | 8 | `{0,1}` | FAIL (parity) | FAIL |
| `HALF_ADD` (`a,b,s,c`) | 4 | 16 | 4 | `{0,1}` | FAIL (parity) | FAIL |
| `FULL_ADD` (`a,b,cin,s,cout`) | 5 | 32 | 8 | `{0,1}` | FAIL (parity) | FAIL |
| `MUX` (`s,a,b,o`) | 4 | 16 | 8 | `{0,1}` | FAIL (parity) | FAIL |
| `CNOT_COPY` (`c,x,c2,y`) | 4 | 16 | 4 | `{0,1}` | FAIL (parity) | FAIL |
| `CSWAP` (`c,a,b,a2,b2`) | 5 | 32 | 8 | `{0,1}` | FAIL (parity) | FAIL |
| `MUL2` (2-bit multiplication) | 8 | 256 | 16 | `{0,1}` | FAIL (parity) | FAIL |

Representative WSE witnesses from the output (no `v` works and `X Δ {u}` is not feasible):

- `AND2`: `X=∅`, `Y={x,y,z}`, `u=z`.
- `MAJ3`: `X=∅`, `Y={x,y,m}`, `u=m`.
- `HALF_ADD`: `X=∅`, `Y={a,b,c}`, `u=a`.
- `FULL_ADD`: `X=∅`, `Y={a,b,cout}`, `u=a`.
- `MUX`: `X=∅`, `Y={s,b,o}`, `u=o`.
- `CNOT_COPY`: `X=∅`, `Y={c,x,c2}`, `u=c`.
- `CSWAP`: `X=∅`, `Y={c,b,a2}`, `u=b`.
- `MUL2`: `X=∅`, `Y={a1,b1,p2}`, `u=p2`.
- `EQ3`: `X=∅`, `Y={x,y,z}`, `u=x`.
- `EQ4`: `X=∅`, `Y={x,y,z,t}`, `u=x`.

### 3.1 Positive and negative controls

- **Known even delta-matroid positive controls:** (i) the all-even-subsets family on 4 wires (`|F|=8`); (ii) the matching delta-matroid of the path `P_4` on covered vertex sets, `F = {∅,{v1,v2},{v2,v3},{v3,v4},{v1,v2,v3,v4}}` (`|F|=5`). Both pass the exact same-parity and symmetric-exchange checks. `XOR2`, `XOR3`, `EQ2` are gadget positives.
- **Search positive control:** the unary non-parity relation `{0,1}` on `w=1` is realizable at `k=1` with `F' = {∅,{x,aux}}`, found by the exhaustive extension search (`checked=1` at global parity 0).
- **Random-relation negative control:** 32 relations on `w=4`, each tuple included i.i.d. Bernoulli(1/2) with seed `20261215`: same-parity pass 0/32, WSE pass 2/32, full DM pass 0/32. The 2 WSE passes illustrate that WSE is necessary but not sufficient.

### 3.2 Bounded exhaustive existential auxiliary search

For a relation failing `k=0`, the search is exhaustive over a specified finite domain: both global parities `p ∈ {0,1}`, and for every tuple `u ∈ R` every nonempty subset of auxiliary patterns `T ⊆ {0,1}^k` with `parity(T) = p xor parity(u)`. This guarantees exact projection onto `R` and uniform parity `p`; every such extension is tested by the exact DM check. Candidate families per `k`: `2 * (2^(2^(k-1)) - 1)^|R|`:

- `k=1`: `2` candidate families for every gadget;
- `k=2` for `|R|<=8`: `2*3^|R|` (18 for `|R|=2`, 162 for `|R|=4`, 13,122 for `|R|=8`);
- `k=3` for `|R|<=4`: `2*15^|R|` (450 for `|R|=2`, 101,250 for `|R|=4`);
- `k=4` for `|R|=2`: `2*255^2 = 130,050`;
- `k=2` for `MUL2` (`|R|=16`) would be `2*3^16 = 86,093,442` and was **not run**.

Results (all exhaustive over the stated domains):

| gadget(s) | search domain | candidates checked | result |
|---|---|---:|---|
| `XOR2`, `XOR3`, `EQ2` | `k=0` | — | realizable with 0 auxiliaries (hence all `k`) |
| `EQ3`, `EQ4` | `k=1,2,3,4` | 2 + 18 + 450 + 130,050 = 130,520 each | infeasible on tested domain; Theorem 1 gives infeasible for all `k` |
| `AND2`, `OR2`, `NAND2`, `HALF_ADD`, `CNOT_COPY` | `k=1,2,3` | 2 + 162 + 101,250 = 101,414 each | infeasible on tested domain; Theorem 1 gives infeasible for all `k` |
| `MAJ3`, `FULL_ADD`, `MUX`, `CSWAP` | `k=1,2` | 2 + 13,122 = 13,124 each | infeasible on tested domain; Theorem 1 gives infeasible for all `k` |
| `MUL2` | `k=1` only | 2 | infeasible; Theorem 1 gives infeasible for all `k`; `k=2` not run |

The bounded search is a computational confirmation; Theorem 1 is the unbounded proof for every gadget listed as WSE-FAIL. Note carefully what is and is not proven: Theorem 1 rules out enlarging the **single relation** `R` to an even delta-matroid `R'` on `V ∪ A` with projection `R`. It does **not** rule out realizing `R` as a conjunction of several eligible constraints (Section 4).

---

## 4. Composition, gluing, fan-out, and bounded multi-constraint decompositions

### 4.1 Natural join (gluing) of eligible relations

Gluing two eligible constraints along a shared variable (without projection) can produce a derived relation that is not eligible, even though keeping the two constraints separate is a valid edge-CSP with eligible local relations:

| glued pair (shared variable) | derived `w` | `|tuples|` | weight parities | derived DM |
|---|---:|---:|---|---|
| `EQ2(x,y) JOIN EQ2(y,z)` (share `y`) | 3 | 2 | `{0,3}` | FAIL (parity) |
| `XOR2(x,y,z) JOIN XOR2(z,u,v)` (share `z`) | 5 | 8 | `{0,2,3,4}` | FAIL (parity) |
| `XOR2(x,y,z) JOIN EQ2(z,u)` (share `z`) | 4 | 4 | `{0,2,3}` | FAIL (parity) |

Thus "composition of small eligible gadgets" is not closed at the level of derived relations; eligibility is a property of the **kept local constraints**, not of their conjunctions. In the `EQ2 JOIN EQ2` case the middle variable `y` occurs twice internally and the conjoined relation is `EQ3`, failing same-parity. The natural join of two XOR2 gadgets fails even same-parity because the retained shared wire `z` breaks the even-weight symmetry.

### 4.2 Bounded decomposition search (at-most-two occurrences)

To test whether a single-relation obstruction survives multi-constraint compilation, the script performs an exhaustive search over this explicitly bounded domain:

- auxiliary count `k <= 3`;
- at most 3 constraints;
- each constraint scope has size 1, 2, or 3 over the `w+k` wires;
- every nonempty even delta-matroid relation on that scope (2 unary, 6 binary, 30 ternary relations);
- each variable occurs in at most 2 constraints (at-most-two convention);
- the conjunction's projection onto the `w` gadget wires must equal the gadget relation exactly.

This is a finite exhaustive search over the stated domain, not a general completeness claim. Results:

| gadget | minimal `k` found | found constraints `(scope: F)` | occurrences / parity-law check |
|---|---:|---|---|
| `XOR2` | 0 | `(x,y,z): {∅,{x,y},{x,z},{y,z}}` | `x,y,z` each 1; boundary parity `P=0` OK |
| `EQ3` | 0 | `(x,y): {∅,{x,y}}`; `(x,z): {∅,{x,z}}` | `x:2, y:1, z:1`; odd boundary `{y,z}`, `P=0` OK |
| `AND2` | 3 | `(x,z,aux0): {∅,{x,z},{x,aux0}}`; `(x,aux1,aux2): {∅,{x,aux1},{aux1,aux2}}`; `(y,z,aux1): {{y},{aux1},{y,z,aux1}}` | `x:2, y:1, z:2, aux0:1, aux1:2, aux2:1`; odd boundary `{y,aux0,aux2}`, `P=1` OK |
| `OR2` | 3 | `(x,z,aux0): {∅,{x,z},{z,aux0}}`; `(x,aux1,aux2): {∅,{x,aux1},{x,aux2}}`; `(y,z,aux1): {∅,{y,z},{z,aux1}}` | same occurrence pattern; odd boundary `{y,aux0,aux2}`, `P=0` OK |
| `NAND2` | 3 | `(x,z,aux0): {{x,z},{x,aux0},{z,aux0}}`; `(x,aux1,aux2): {∅,{x,aux1},{aux1,aux2}}`; `(y,z,aux1): {{y,z},{y,aux1},{z,aux1}}` | same occurrence pattern; odd boundary `{y,aux0,aux2}`, `P=0` OK |
| `HALF_ADD` | 2 | `(a,c,aux0): {∅,{a,c},{a,aux0}}`; `(b,c,aux1): {∅,{b,c},{b,aux1}}`; `(s,aux0,aux1): {∅,{s,aux0},{s,aux1}}` | `a:1,b:1,s:1,c:2,aux0:2,aux1:2`; odd boundary `{a,b,s}`, `P=0` OK |
| `CNOT_COPY` | 0 | `(c,c2): {∅,{c,c2}}`; `(c,x,y): {∅,{c,x},{c,y},{x,y}}` | `c:2,x:1,c2:1,y:1`; odd boundary `{x,c2,y}`, `P=0` OK |
| `MAJ3` | none | none for `k<=3` (121,374 search nodes) | at-most-two, scopes 1–3 |
| `MUX` | none | none for `k<=3` (123,310 search nodes) | at-most-two, scopes 1–3 |
| `FULL_ADD` | none | none for `k<=3` (248,662 search nodes) | at-most-two, scopes 1–3 |
| `CSWAP` | none | none for `k<=3` (253,686 search nodes) | at-most-two, scopes 1–3 |
| `MUL2` | not run | candidate set too large for the scripted domain | — |

Every listed positive was independently verified by intersecting the lifted solution sets: exact projection equality holds, each constraint is an EDM relation, occurrence counts are <=2, and the parity-law identity on odd-internal-degree variables holds.

**Interpretation and caveats.**

- The `HALF_ADD` decomposition `T(a,c,u) ∧ T(b,c,v) ∧ T(s,u,v)` with `T(x,y,z) = {∅,{x,y},{x,z}}` is a particularly clean positive under at-most-two occurrences: all internal variables `c,u,v` have degree 2 and the interface `{a,b,s}` has degree 1, with boundary relation XOR parity `s=a xor b`; the carry `c` is internal and cannot be exposed as a fourth interface port without a third occurrence, which Theorem 2 forbids for the mixed-parity 4-port half-adder relation.
- The `AND2`, `OR2`, `NAND2` decompositions at `k=3` have external ports `x,z` occurring twice inside and degree-1 auxiliaries; they are valid as standalone at-most-two CSPs but are not exact-two composable gadgets. In a larger exact-two CSP, an external port shared with the outside must occur once inside, and an internal aux must occur twice; under that convention Theorem 2 unconditionally rules out mixed-parity gate relations.
- The none results for `MAJ3`, `MUX`, `FULL_ADD`, `CSWAP` are bounded negatives only (`k<=3`, `<=3` constraints, arity `<=3`, at-most-two); they are not claims of impossibility for larger decompositions. (Standalone `FULL_ADD`/`CSWAP` are nonetheless blocked as exact-two composable gadgets by Theorem 2.)
- **Fan-out:** `EQ3` (3-port equality, two-way copy of a produced bit) fails same-parity and WSE, is impossible by Theorem 2 in exact-two CSPs, and has the 2-constraint binary decomposition `EQ2(x,y) ∧ EQ2(x,z)` only in the at-most-two sense (middle variable `x` occurs twice, leaving no port to the producer). `EQ4` (4-port, parity-allowed) fails single-relation WSE; bounded composable search (terminals <=1 occurrence inside, aux <=2, `k<=2`, <=3 constraints, scopes 1–3) finds none (`k=1`: 373 nodes; `k=2`: 12,709 nodes).

---

## 5. Full arithmetic round: exception count, cost accounting, stopping rule

### 5.1 Cost model

Let `S` be the total explicit size of all local relation descriptions (number of listed tuples, up to `Σ_j 2^{w_j}`), and `r` the number of independent exceptional constraints (or branching bits used to eliminate them). Then

```
T_total = C_realization + 2^r * poly(S).
```

- **Relation table size:** a `w`-bit local relation listed explicitly costs `Theta(2^w)` tuples/bits, charged in `S` (not hidden). A single high-arity exception with scope `w` therefore contributes `2^{Omega(w)}` to `S` and `2^{Omega(w)}` to `poly(S)`.
- **Preprocessing:** `C_realization` includes enumerating/writing the gadget tables (`O(S)`), compiling the circuit into constraints, and any one-time planar embedding/solver preprocessing. It is charged once only if genuinely reusable, per the common accounting standard.
- **Per-branch solver:** `poly(S)` for an eligible planar edge-CSP via the KKR theorem (not assumed here to be small; only its polynomial dependence on `S` is used). `2^r` branches are processed sequentially.
- **Memory:** `O(S)` for tables plus `poly(b)` for the current branch and polynomial solver workspace; storing all branches would add `2^r`, avoidable by sequential enumeration.
- **Verification:** a candidate scalar or preimage witness is checked in `O(S)` time (or direct `O(b)` field operations for a scalar candidate) once decoded.
- **Exponent budget:** since `S >= 2^{w_max}` for the largest scope `w_max`, `log2(poly(S)) = Omega(w_max)`; hence a necessary condition for `T_total <= 2^{b/3+o(b)}` is `max(r, w_max) <= b/3 + o(b)` (ignoring log term for number of constraints). In particular one cannot bundle an entire `b`-bit multiplication (scope `Theta(b)`) into one exception and hope the table is free: `2^{Theta(b)}` already exceeds the budget.

### 5.2 Primitive-gate exception counts

Using the standard x-only Montgomery ladder scalar-bit round from §136 (`carry_separator_toy.py`): per scalar bit there are 10 field multiplications (5 xDBL + 5 xADD), 10 field add/subtracts, and 4 field-word conditional-swap muxes. Expanding into bit gates on `b`-bit words:

- one `b × b` schoolbook field multiplication has `b^2` AND gates (each with a distinct partial-product output bit) and carry-propagate additions; counting only AND gates gives `r >= b^2` exceptions for one multiplication;
- one ladder bit round has `10 b^2` AND gates, `10 b` full-adder cells (one `b`-bit ripple/adder per word add/sub, conservatively `b` cells each), and `4 b` bit-mux cells (4 word muxes × `b` bits), so `r >= 10b^2 + 14b` exceptions if each mixed-parity gate is a separate exception (Theorem 2 / primitive-gate assumption).

| `b` | `b/3` | `b^2` (1 mult) | ratio | `10b^2+14b` (ladder round) | ratio |
|---:|---:|---:|---:|---:|---:|
| 6 | 2.00 | 36 | 18.00 | 444 | 222.00 |
| 7 | 2.33 | 49 | 21.00 | 588 | 252.00 |
| 8 | 2.67 | 64 | 24.00 | 752 | 282.00 |
| 9 | 3.00 | 81 | 27.00 | 936 | 312.00 |
| 10 | 3.33 | 100 | 30.00 | 1140 | 342.00 |
| 11 | 3.67 | 121 | 33.00 | 1364 | 372.00 |
| 256 | 85.33 | 65,536 | 768.00 | 658,944 | 7,722.00 |

### 5.3 Bundled-exception trade-off (table size charged)

If instead one bundles several AND gates into fewer higher-arity exceptions: suppose exceptions have maximum arity `W`, count `r`, and **gate-cover accounting** holds: an exception of arity `W` can cover at most `W` independent AND gates whose distinct output bits lie in its scope (so `r >= G/W`). Since `poly(S) >= 2^W`, the exponent cost is at least

```
r + W >= min_W (G/W + W) = 2*sqrt(G).
```

- Single `b`-bit multiplication (`G = b^2`): minimum exponent `2b`, ratio `2b / (b/3) = 6`, already above `b/3` for every `b>=1`.
- Full ladder round (`G = 10 b^2`): minimum exponent `2*sqrt(10)*b ≈ 6.32b`, ratio `≈ 18.97`, well above `b/3`.

For `b=256`: single multiplication minimum exponent `512` vs threshold `85.33`; ladder round minimum `1619.09` vs `85.33`. Unbundled primitive-gate counts are even worse (`b^2` or `10b^2+14b`).

**Caveats on this count.** (a) `r >= G/W` is a gate-cover accounting model, not a fully general lower bound for arbitrary circuits with cross-gate exceptions; it is exact for the natural local compilation where an exception's scope must contain the affected gate variables/output bits. (b) Theorem 2 gives an unconditional local obstruction for exact-two same-parity CSPs, but a global compiler might share an exception constraint across multiple gates at the cost of larger scope `W`, which is exactly what the `G/W + W` trade-off charges. (c) Standalone at-most-two decompositions of AND/OR/NAND/HALF_ADD exist (Section 4.2) but do not produce exact-two composable gadgets as shown by occurrence degrees and Theorem 2. (d) Global planarity of the scalar-multiplication constraint graph was not tested; it is an additional requirement for the KKR planar solver and cannot improve the local gate exception count.

### 5.4 Stopping rule

CODEX stopping rule: terminate if the unavoidable number of independent exceptions in a round exceeds `b/3`.

- `b^2 > b/3` for all `b >= 1` (ratio `3b`), and `10b^2 + 14b > b/3` (ratio `30b + 42`).
- Even under the optimistic bundled-exception trade-off, minimum exponent is `2b` (single mult) or `6.32b` (ladder round), both `> b/3`.
- Therefore the stopping rule is **triggered** at the primitive/composable-gate accounting level. No `O(n^(1/3))` claim is made; the proposed compilation is terminated.

---

## 6. Verdict and limitations

1. **Single-relation realization is blocked with unbounded auxiliary count.** `XOR2`, `XOR3` (any even-parity relation), and `EQ2` are eligible. `AND2`, `OR2`, `NAND2`, `MAJ3`, `HALF_ADD`, `FULL_ADD`, `MUX`, `CNOT_COPY`, `CSWAP`, `MUL2`, `EQ3`, and `EQ4` all fail same-parity or symmetric exchange on their scope, and fail the WSE necessary condition, so Theorem 1 proves no even delta-matroid extension on `V ∪ A` exists for **any** `|A|`. The bounded exhaustive search over `k <= 1..4` (as permitted by |R|; `MUL2` only `k=1`) confirms this in every tested fiber-lift candidate.
2. **Multi-constraint decomposition is a genuine loophole for standalone gadgets under at-most-two occurrences.** Small EDM decompositions exist: `AND2/OR2/NAND2` (3 ternary constraints, 3 aux), `HALF_ADD` (3 ternary constraints, 2 aux), `CNOT_COPY` and `EQ3` (0 aux). They fail exact-two composability: ports have internal degree 2 and/or degree-1 auxiliaries appear. `MAJ3`, `MUX`, `FULL_ADD`, `CSWAP` have no decomposition found in the bounded domain (`k<=3`, `<=3` constraints, arity `<=3`, at-most-two); this is a bounded negative, not a general impossibility for those relations at larger decomposition sizes (though Theorem 2 blocks them as composable exact-two gadgets).
3. **Exact-two composability is unconditionally obstructed at the boundary by parity.** Theorem 2 shows every exact-two same-parity edge-CSP sub-circuit has a same-parity interface relation. Hence mixed-parity arithmetic gadgets and 3-port fan-out cannot be composable eligible gadgets regardless of auxiliary count or arity; they require genuine ineligible constraints ("exceptions"). Non-composable at-most-two decompositions do not remove this: when embedded in an exact-two circuit, the port degree and boundary parity argument reapplies.
4. **Full round cost/stopping rule.** The exception count per complete arithmetic round is `Theta(b^2)` (`b^2` per field multiplication, `10b^2+14b` per ladder bit with adders/muxes), exceeding `b/3` by factors growing with `b`; even bundled exceptions with table size charged have exponent at least `2b` or `6.32b` vs `b/3`. The stopping rule triggers; this route is stopped.

**What could overturn the negative verdict (open items):** (i) a multi-constraint decomposition of `MAJ3`/`MUX`/`FULL_ADD`/`CSWAP` or a 2-way fan-out gadget that beats the exact-two parity obstruction by using a non-standard CSP simulation that does not cut a mixed-parity interface (e.g., a global formulation where carry/multiplication bits are never separated as a sub-CSP interface); (ii) a different tractable class or planar solver not requiring local same-parity relations; (iii) a direct argument that the scalar-multiplication inverse itself can be expressed with only `O(b/3)` exceptional constraints without factoring through bit-level AND/adder/mux gates. None is demonstrated here, and the present toy evidence plus Theorems 1–2 is negative.

## Audit note (`EVEN_DELTA_MATROID_AUDIT.md`, negative/obstruction verdict stands)

Rerun wall63.98s (script63.64s vs recorded60.09s), all substantive lines identical;
definitions/checkers/WSE theorem/boundary parity theorem/degree1 loophole/
standalone positives/controls/candidate counts/decompositions/cost arithmetic
verified; independent EDM counts {1:2,2:6,3:30} and printed decompositions
checked. Corrections (wording/scope only):
1. Sec6.1 "any even-parity relation" false: EQ4 is all-even and fails exchange;
   replace with XOR/all-even-weight relations on their scope.
2. Random2/32 WSE passers are mixed-parity (all32 fail same-parity), so fail at
   parity not exchange; for same-parity w4 WSE exactly symmetric exchange
   (0/255 same-parity families pass WSE but fail DM).
3. S=sum|R_j| conflicts with Theta(2^w) charging for sparse relations; define S
   as full truth-table size or assume full-table encoding; state w_max+
   O(log m) when suppressing log constraint-count term.
4. Qualify r>=b^2/Theta(b^2) unavoidable as primitive-gate/separate-gate
   accounting; G/W+W bundle bound is gate-cover model not general circuit LB.
5. Sec2 EQ4 "no at-most-two at k<=2" -> "no composable (terminal<=1) at k<=2".
6. Theorem2 precision: composable gadget sub-CSPs have no degree-1 boundary
   wires beyond declared ports (extra wires are additional ports/open item i).
7. Runtime60.09s is script internal timer not wall (minor). No O(n^(1/3))/ECDLP.
