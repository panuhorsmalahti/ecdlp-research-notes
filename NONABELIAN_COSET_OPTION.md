# Nonabelian coset / Maltsev constraint representations (Priority 5)

**Date:** 16 December 2026  
**Scope:** ordinary prime-field ECDLP, prime-order subgroup of order `n ~ p`; Priority 5 of `CODEX_NEXT_IDEAS_5.md`, context through `RESEARCH_LOG.md` §165.  
**Artifacts (only new files):** `nonabelian_coset_toy.py`, `nonabelian_coset_output.txt` (deterministic run, 437 lines, internal runtime **15.75 s**, external wall 16.2 s, command `python nonabelian_coset_toy.py`, Python 3.13.14, numpy 2.5.5), this note. No existing file was modified.  
**Verdict:** **negative / stopped for the tested nonabelian coset and Maltsev constraint class.** No single common nontrivial Maltsev operation preserves addition together with multiplication (multiplication already fails alone on every tested arithmetic monoid), copy/fanout/pins do not rescue it, and nonabelian coset couplings over `S_3`, `A_4`, `S_3 x Z_2` factor only through abelian quotients or automorphism-twisted equality. A faithful representation of the order-`p` cyclic subgroup inside a permutation group needs degree `Theta(p)`, so domain `D = Theta(p)` materialisation and standard permutation-group solver costs exceed the `2^(b/3+o(b))` budget. No `O(n^(1/3))` or ECDLP algorithm is claimed.

---

## 1. Formalization

### 1.1 Multi-sorted domains, relations, preservation

A finite multi-sorted domain is a tuple `A = (A_1,...,A_r)` of finite nonempty sets (sorts). A relation of arity `t` on sorts `(i_1,...,i_t)` is a subset `R ⊆ A_{i_1} × ... × A_{i_t}`. A multi-sorted ternary operation is a family `m = (m_1,...,m_r)` with `m_s : A_s^3 -> A_s`. It **preserves** `R` iff for all `(x_1,...,x_t), (y_1,...,y_t), (z_1,...,z_t) ∈ R`,

```
( m_{i_1}(x_1,y_1,z_1), ..., m_{i_t}(x_t,y_t,z_t) ) ∈ R.
```

A **Maltsev operation** on a sort `A_s` satisfies the two identities

```
m_s(x, x, y) = y,        m_s(x, y, y) = x        for all x,y ∈ A_s.
```

Taking `y = x` gives idempotence `m_s(x,x,x) = x`. A constraint system is a conjunction of relations (a constraint language `Γ`); a **common polymorphism** of `Γ` is an operation preserving every relation in `Γ`. Shared variables between gadgets force the same sort operation on all occurrences; separate sorts (multi-sorted CSP) allow one operation per sort, which must still preserve every relation attached to that sort, and any cross-sort encoding relation must be preserved by the tuple of sort operations.

Immediate consequences used throughout the toy:

- **Constants / pins.** Every Maltsev operation preserves every singleton `{c}`, since `m(c,c,c) = c`. Hence pinning a coordinate to a constant `c` does not by itself eliminate any candidate operation; after pinning, preservation of the pinned relation is equivalent to preservation of its projection onto the free coordinates (the bit valve example `AND` with one input pinned to `1` becomes a copy). Pinning can nevertheless **change** the polymorphism set because the pinned relation is a different, smaller relation (e.g. `AND` with output pinned to `0` is the three-tuple zero-divisor relation, which has different preservers than the full `AND` graph).
- **Copy and fanout.** `Δ = {(x,x)}` and `diag = {(x,x,x)}` are preserved by every idempotent operation, in particular by every Maltsev operation: coordinatewise `m` of diagonal triples is diagonal. Copy/fanout constraints therefore never restrict the polymorphism set on a single sort.
- **Target pins.** A constant unary relation `{(q)}` is preserved by every Maltsev operation; pins act by slicing relations, not by reducing the operation set directly.

### 1.2 Coset constraints and the Maltsev operation `x y^{-1} z`

Let `(H, ·, ^{-1}, e)` be a finite group (possibly nonabelian), and for `t ≥ 1` let `H^t` be the direct product. A **coset constraint** is a relation

```
R = a K = { (a_1 k_1, ..., a_t k_t) : (k_1,...,k_t) ∈ K },     K ≤ H^t a subgroup.
```

**Theorem 1 (coset characterisation).** For a nonempty `R ⊆ H^t`, `R` is preserved by coordinatewise `m(x,y,z) = x y^{-1} z` if and only if `R = aK` is a left coset of a subgroup `K ≤ H^t`.

*Proof.* If `R = aK`, then for `x = a k_1, y = a k_2, z = a k_3` we have `x y^{-1} z = a k_1 k_2^{-1} k_3 ∈ aK`, also in the nonabelian case, because `a k_2^{-1} a^{-1}` cancels between `y^{-1}` and `z` only after the group law is applied inside `K`; explicitly `(a k_1)(a k_2)^{-1}(a k_3) = a k_1 k_2^{-1} a^{-1} a k_3 = a(k_1 k_2^{-1} k_3)`. Conversely let `b ∈ R` and set `K = {(b_1^{-1} x_1, ..., b_t^{-1} x_t) : x ∈ R}`. Then `e^t ∈ K` because `b ∈ R`, and `K` is preserved by `xy^{-1}z`. For `x ∈ K`, `x^{-1} = e x^{-1} e ∈ K`; for `x,y ∈ K`, `x y = x (y^{-1})^{-1} e ∈ K`. Thus `K ≤ H^t` and `R = bK`. ∎

The same proof applies coordinatewise to a multi-sorted relation `R ⊆ H_1 × ... × H_t` with separate groups `H_i` on each coordinate and the multi-sorted operation `m_i(x,y,z) = x y_i^{-1} z`. Thus coset constraints are exactly the relations preserved by a tuple of group Maltsev operations. (For explicit finite groups, systems of coset constraints are solvable by group-theoretic elimination / stabilizer-chain methods; more generally, CSPs with a Maltsev polymorphism are in P, e.g. by the congruence-permutable/few-subpowers machinery or generalized Gaussian elimination over nonabelian groups. No such solver is implemented here for large domains; the toy checks preservation and closure exactly.)

### 1.3 Encoding changes and multi-sorted compatibility

Let `φ : A -> B` be a bijection between two sorts, and let `D_φ = {(a, φ(a)) : a ∈ A}` be the decoding/encoding graph. A pair of ternary operations `(m_A, m_B)` preserves `D_φ` iff

```
m_B(φ(x), φ(y), φ(z)) = φ(m_A(x,y,z))      for all x,y,z ∈ A,
```

i.e. iff `φ` is an isomorphism of the two ternary algebras. Relabeling a single sort by `φ` transports the operation to `φ ∘ m ∘ (φ^{-1})^3` and preserves preservation counts (polymorphisms of the relabelled relation are exactly the conjugates). It does **not** identify two non-isomorphic operations: a 2-bit word sort carrying a coordinatewise Boolean Maltsev operation (`V_4`-type) cannot be made compatible with the cyclic `Z_4` heap operation by any of the 24 bijections. In a multi-sorted setting each sort carries its own Maltsev operation, so a sort that hosts multiplication must itself admit a Maltsev polymorphism of the multiplication graph; giving addition and multiplication separate sorts does not change that.

### 1.4 Why this class differs from Horn / affine / EDM, and where it is limited

- **Horn / dual-Horn / 2-SAT (bijunctive).** Boolean tractability is witnessed by `∧`, `∨`, or ternary majority. Majority is not a Maltsev operation (`maj(x,x,y) = x`, not `y`), and no Boolean Maltsev operation preserves `AND` (checked exhaustively over all 4 Boolean Maltsev operations and all 256 ternary Boolean operations). Horn and 2-SAT constraints are not coset constraints.
- **Affine Boolean (XOR).** This is a special case: `A = Z_2`, `m(x,y,z) = x ⊕ y ⊕ z`, and every affine relation is a coset of an `F_2`-linear subspace. Conversely every nonempty relation preserved by ternary XOR is an affine subspace coset (translation argument). Positive affine controls confirm this exactly (51 nonempty affine relations in `F_2^3`, 307 in `F_2^4`). Thus affine Boolean CSP is contained in the abelian coset class; it is strictly weaker than nonabelian cosets.
- **Even delta-matroids / matchgates (EDM).** EDM is a support-level symmetric-exchange property arising from weighted matchgate/Pfaffian contractions, not a fixed-arity polymorphism class and not a coset-group normal form. The present class is finer in algebra (relations preserved by a Maltsev term, hence closed under coordinatewise `xy^{-1}z`) but its tractability comes from group/subgroup elimination rather than Pfaffian summation.
- **What nonabelian cosets add.** Relations `aK` with `K` a genuinely coupled subgroup of `H^t` (e.g. a twisted diagonal `{(g, φ(g))}` or the pullback of a quotient homomorphism) are not expressible by XOR constraints on the same coordinates. However, a **single common Maltsev operation** is still a very strong restriction: addition graphs force the unique group operation, while multiplication graphs admit no Maltsev polymorphism on any commutative monoid with a non-invertible element (Theorem 3), and nonabelian group multiplication graphs admit none at all. For `S_3`, `A_4`, `S_3 x Z_2`, exhaustive Goursat classification (Section 4) shows every coupled subgroup factors through an abelian quotient (`Z_2`, `Z_3`, `V_4`) or is an automorphism-twisted copy.
- **Domain-size limit.** Over the prime field, intermediate values range over `D = Theta(p)` elements. Materialising the domain, its tables, or even an explicit permutation representation of a group containing an element of order `p` costs `Theta(p)` (Section 5). If one keeps the group abstract/compact of small degree, it cannot contain an element of order `p` (a faithful permutation group containing a `p`-cycle must have degree at least `p`; small-degree groups have exponent `p^(o(1))`), so it cannot host the order-`p` cyclic arithmetic sort. If one uses a cyclic group of order `p`, the surviving constraint language is ordinary abelian/cyclic addition in disguise.

---

## 2. Exact enumeration on tiny domains

All counts below are exact and deterministic; no sampling is used in any "all operations" count. The script self-tests every reported assertion.

### 2.1 Domain `{0,1}`: all 256 ternary operations (complete)

There are `2^8 = 256` ternary Boolean operations; exactly **4** satisfy both Maltsev axioms: `m(0,1,0)=a`, `m(1,0,1)=b` with `(a,b) ∈ {0,1}^2`. Only `op2` (`a=1, b=0`) is `XOR(x,y,z) = x ⊕ y ⊕ z`, the group/heap operation of `Z_2`; `op0,op1,op3` are non-heap Maltsev operations (only `op0` even makes `x*y := m(x,0,y)` a group law isomorphic to `Z_2`, but `m` itself is not the associated `x y^{-1} z`).

| Relation | arity, `|R|` | preserving among all 256 | preserving among 4 Maltsev | of which twisted/trivial |
|---|---:|---:|---:|---|
| `XOR(x,y,x⊕y)` | 3, 4 | 8 | **1** (op2 = XOR) | 1 |
| `AND(x,y,x&y)` | 3, 4 | 9 | **0** | 0 |
| `COPY(x,x)` | 2, 2 | 256 | **4** | all |
| `FANOUT(x,x,x)` | 3, 2 | 256 | **4** | all |
| `PIN0`, `PIN1` | 1, 1 | 128 each | **4** | all |

**Minimal combination XOR + AND.** Among all 256 ternary Boolean operations, only 4 preserve both relations: the three projections `x,y,z` and the constant-0 operation. All four are trivial/projection operations (excluded by the nontriviality requirement); **0 nontrivial operations** and **0 Maltsev operations** preserve both. Thus the obstruction does not even depend on the Maltsev identities on `{0,1}`.

**Pins.** All 27 pin patterns (free / 0 / 1 per coordinate) were enumerated for XOR and AND (output Section 1). Summary:

- *XOR:* unpinned pattern has 1 preserver (op2). Pinning any single coordinate to `0` gives a copy relation (all 4 ops); pinning any single coordinate to `1` gives the anti-copy relation `{(0,1),(1,0)}`, preserved only by ops `[1,2]` (`XOR` and one non-heap op). Any two pinned coordinates give a singleton (all 4). Four patterns are empty (vacuous).
- *AND:* unpinned (`4` tuples) and output pinned to `0` (the `3`-tuple zero-divisor relation) have **0** preservers. Every other nonempty pin pattern (one input pinned, output pinned to `1`, or two coordinates pinned) has 1 or 2 tuples and is preserved by all 4. Six patterns are empty.
- Hence pins can trivialise a gate (e.g. `AND` with one input pinned to `1` is a copy) but never create a common nontrivial preserver of the unpinned arithmetic gates. Raw-pinned versus projected counts were checked equal on example patterns.

### 2.2 Domain `Z_3`: all 531,441 Maltsev operations (complete)

A ternary operation on 3 elements is determined by the 12 free entries with `x ≠ y`, `y ≠ z`; the two Maltsev axioms force the other 15 entries. Hence there are exactly `3^12 = 531,441` Maltsev operations on `Z_3`, and **all** of them were enumerated and tested (numpy table of 531,441 rows × 27 entries; exact axiom check on every row).

| Relation | arity, `|R|` | preserving Maltsev ops (of 531,441) |
|---|---:|---:|
| `R_add3 = {(x,y,x+y mod 3)}` | 3, 9 | **1**: the standard `x-y+z mod 3` (verified table equality; heap identity true) |
| `R_mul3 = {(x,y,x*y mod 3)}` | 3, 9 | **0** |
| `R_mul3` pinned output `z=0` (zero divisors) | 2, 5 | **0** |
| `R_mul3` pinned `x=0, y=0, x=1, y=1` | 2, 3 | 531,441 (all; copy/singleton with constant) |
| `R_mul3` pinned `x=2`, `y=2` (graph of `y ↦ 2y`) | 2, 3 | 729 |
| `R_mul3` pinned `z=1` / `z=2` | 2, 2 | 236,196 / 118,098 |
| `R_add3` pinned `x=0` / `y=0` | 2, 3 | 531,441 |
| `R_add3` pinned `x=1,2` / `y=1,2` | 2, 3 | 81 each |
| `R_add3` pinned output `z=0,1,2` | 2, 3 | 729 each |
| `copy`, `fanout`, constant pins | 2/3/1 | 531,441 (all) |

The unique `R_add3` survivor is invariant under all 6 relabelings of `Z_3` (`S_3 = AGL(1,3)`), so there is only one cyclic `Z_3`-heap operation. `R_add3` and `R_mul3` have **no common** Maltsev operation (intersection 0; `R_mul3` already has none alone). The raw-pinned count for `add3 pin x=1` equals the projected count (81).

### 2.3 Domain size 4: structured families and complete additive classes

A ternary operation on a 4-element set has `4^3 = 64` table entries, so exhaustive search is `4^64 = 2^128 ≈ 3.4 × 10^38` operations: **not feasible and not enumerated**. The script instead tests:

1. the 4 coordinatewise lifts of the Boolean Maltsev operations to 2-bit words;
2. all 24 relabelings (conjugates) of these lifts: **16 distinct** operations;
3. all group-heap operations on 4 points: **3 cyclic-`Z_4` heaps** and **1 `V_4`/XOR heap** (the XOR heap is invariant under all 24 permutations because `S_4 = AGL(2,2)`);
4. the union **BIG = 19** operations (16 relabelled lifts + 3 cyclic `Z_4` heaps);
5. **complete** additive-homomorphism classes: all 64 additive maps `Z_4^3 -> Z_4` and all 4096 `F_2`-linear maps `V_4^3 -> V_4` (see below).

| Relation (labels `{0,1,2,3}`) | arity, `|R|` | lifts (4) | relLifts (16) | group heaps (4) | BIG (19) |
|---|---:|---:|---:|---:|---:|
| `R_add4` (`x+y mod 4`) | 3, 16 | 0 | 0 | 1 | **1** (standard `x-y+z mod 4`) |
| `R_mul4` (`x*y mod 4`) | 3, 16 | 0 | 0 | 0 | **0** |
| `R_addV4` (`x XOR y`) | 3, 16 | 1 | 1 | 1 | **1** (`x⊕y⊕z`) |
| `R_mulF4` (`F_4` multiplication, `α^2=α+1`) | 3, 16 | 0 | 0 | 0 | **0** |
| `R_bitand` (2-bit bitwise AND) | 3, 16 | 0 | 0 | 0 | **0** |
| `R_zero4` (`xy ≡ 0 mod 4`) | 2, 8 | 0 | 0 | 0 | **0** |
| `R_zeroF4` (`xy = 0` in `F_4`) | 2, 7 | 0 | 0 | 0 | **0** |
| `copy`, `fanout`, singleton pin | 2/3/1 | 4 | 16 | 4 | **19** (all) |

**Complete additive classes.** By Theorem 2 below, every operation preserving `R_add4` is an additive map `Z_4^3 -> Z_4`, hence `m(x,y,z) = a x + b y + c z mod 4`; all 64 were enumerated (additivity verified on all `16 × 16` input pairs each). Exactly **1** is Maltsev: `(a,b,c) = (1,3,1)`, i.e. `x-y+z mod 4`, equal to `R_add4`'s BIG survivor. Likewise every operation preserving `R_addV4` is an `F_2`-linear map `V_4^3 = F_2^6 -> V_4 = F_2^2`; all 4096 were enumerated (linearity verified exactly on all 64 inputs of each map) and exactly **1** is Maltsev: `x⊕y⊕z`, equal to `R_addV4`'s survivor. So for the addition relations on 4 elements, the unique Maltsev preserver is established among **all** `4^64` operations, not merely inside BIG.

For `R_mul4`, `R_mulF4` and `R_bitand`, the BIG count is 0 and Theorem 3 (commutative-monoid homomorphism) gives 0 among **all** `4^64` operations: each multiplication table is a graph of a commutative monoid operation with identity and non-invertible elements (`Z_4` and `F_4` have zero; bitwise AND on 2-bit words has identity `3 = 11_2` and non-invertible elements). `R_zero4`/`R_zeroF4` are relation tests only (not operation graphs); their 0 counts are inside BIG, not claimed for all `4^64` operations.

### 2.4 Multi-sorted, bit-level and dimension-2 encodings

- **Bit-level single-sort relations** (one of the 4 Boolean Maltsev ops on every wire): half-adder `(a,b,s,c)` (arity 4, 4 tuples), 2-bit modular adder `(a0,a1,b0,b1,s0,s1)` (arity 6, 16 tuples), and 2-bit multiplier `(a0,a1,b0,b1,p0..p3)` (arity 8, 16 tuples) each have **0** Boolean Maltsev preservers.
- **Independent per-wire Boolean sorts** (each wire gets its own choice among the 4 Boolean Maltsev ops; exact enumeration over `4^wires`): XOR has exactly **1** assignment `(op2,op2,op2)`; AND (64), half-adder (256), 2-bit modular adder (4096), 2-bit multiplier (65,536) each have **0** preserving assignments. Thus arbitrary per-wire multi-sorted Boolean recoding does not rescue any of these gadgets.
- **Dimension-2 word encoding compatibility** (`2`-bit sort with op `m_bit` in the 16 relabelled lifts vs 4-label sort with op `m_other` in BIG, all 24 bijections `φ`; `16·19·24 = 7296` triples): **384** compatible triples, all of the form `m_other = φ m_bit φ^{-1}` with both operations in the relabelled-Boolean family. Compatible with the unique `R_add4` survivor (cyclic `Z_4` heap): **0**. Compatible with the unique `R_addV4` survivor (`V_4`/XOR heap): **24** (XOR-lift on pairs, every bijection). Hence a binary encoding of `Z_4` addition with compatible Maltsev operations is impossible, while `V_4`/XOR addition is encodable.
- **Multi-sorted quotient graphs:** graph of `sign : S_3 -> Z_2` is compatible with exactly 1 of the 4 Boolean Maltsev ops (XOR); graph of parity `Z_4 -> Z_2` with exactly 1 (XOR); graph of the quotient `A_4 -> A_4/V_4 ≅ Z_3` is compatible with exactly 1 of all 531,441 `Z_3` Maltsev ops (the standard `Z_3` op). Quotient couplings transport abelian quotient addition, never multiplication.
- **Separate sorts for `Z_4` addition and multiplication:** the multiplication sort alone has 0 Maltsev ops among all `4^64` operations (Theorem 3), so splitting sorts cannot help.

---

## 3. Two structural theorems explaining the obstruction

Write `R_f = {(a, b, f(a,b)) : a,b ∈ A} ⊆ A^3` for the graph of a binary operation `f : A^2 -> A`. A ternary operation `m : A^3 -> A` preserves `R_f` iff for all `a_i, b_i ∈ A`,

```
m( f(a1,b1), f(a2,b2), f(a3,b3) ) = f( m(a1,a2,a3), m(b1,b2,b3) ),
```

i.e. iff `m` is a homomorphism from the algebra `(A, f)^3` (coordinatewise `f`) to `(A, f)`.

**Theorem 2 (addition graph on a finite abelian group).** Let `A` be a finite abelian group, `f = +`. If `m : A^3 -> A` preserves `R_add = {(x,y,x+y)}`, then `m` is a group homomorphism `(A^3,+) -> (A,+)`; if `m` is also Maltsev, then `m(x,y,z) = x - y + z` is the **unique** Maltsev preserver. Consequently every nonempty relation on `A^t` preserved by it is a coset of a subgroup of `A^t` (an affine relation over `A`), and no non-group Maltsev operation on the same domain can preserve `R_add`.

*Proof.* Preservation of `R_add` is exactly `m(u+v) = m(u) + m(v)` for all `u,v ∈ A^3` (where `u = (a1,a2,a3)`, `v = (b1,b2,b3)`). Let `f_i(x) = m(0,...,x,...,0)` with `x` in coordinate `i`; additivity gives `m(u1,u2,u3) = f_1(u1)+f_2(u2)+f_3(u3)`. The Maltsev axiom `m(x,x,y)=y` gives `f_1(x)+f_2(x)+f_3(y)=y` for all `x,y`. Setting `x=0` (and using `f_i(0)=m(0,0,0)=0`) yields `f_3(y)=y`; then `f_1(x)+f_2(x)=0`. The second axiom `m(x,y,y)=x` gives `f_1(x)+f_2(y)+y = x`; setting `y=0` gives `f_1(x)=x`, hence `f_2(x) = -x`. Thus `m(x,y,z) = x - y + z`. The coset conclusion is Theorem 1. ∎

*Applied to the toy:* for `A=Z_2` the unique preserver is XOR; for `Z_3` the unique `Z_3` op; for `Z_4` `x-y+z mod 4`; for `V_4` `x⊕y⊕z`. The exhaustive counts (1 survivor in each case) match.

**Theorem 3 (multiplication graph on a finite monoid / group).** Let `M` be a finite monoid with identity `1` and multiplication `·`, and let `R_mul = {(a,b,ab)}`.

1. If `M` has any non-invertible element (e.g. `(Z_m,·)` for `m ≥ 2`, `(F_q,·)`, Boolean `AND`, bitwise 2-bit `AND`), then `R_mul` has **no** Maltsev polymorphism.
2. If `M = G` is a finite group, `R_mul` has a Maltsev polymorphism iff `G` is abelian; in that case the unique polymorphism is `x y^{-1} z`.
3. In particular, the nonabelian group multiplication graphs `{(x,y,xy)}` over `S_3`, `A_4`, `S_3 x Z_2` (and the nonabelian `R_prod` relations in the toy) have **no** Maltsev polymorphism; they are not cosets of subgroups for any `t`-coordinate relation.

*Proof.* Preservation of `R_mul` is exactly multiplicativity `m(uv) = m(u)m(v)` for `u,v ∈ M^3` (coordinatewise product), so `m` is a monoid homomorphism; `m(1,1,1)=1` by idempotence. Setting `f_1(x)=m(x,1,1)`, `f_2(y)=m(1,y,1)`, `f_3(z)=m(1,1,z)` and using `(x,y,z)=(x,1,1)(1,y,1)(1,1,z)` gives `m(x,y,z)=f_1(x)f_2(y)f_3(z)`. The Maltsev axioms give `f_1(x)f_2(x)f_3(y)=y` and `f_1(x)f_2(y)f_3(y)=x`; setting `x=1` in the first gives `f_3(y)=y` (since `f_i(1)=1`), then `f_1(x)f_2(x)=1`; setting `y=1` in the second gives `f_1(x)=x`; then `f_2(y)y=1` for every `y`, so every element of `M` is invertible. This contradicts (1), and for a group it forces `f_2(y)=y^{-1}` with `f_3=id`, `f_1=id`. If `M=G` is nonabelian, the images of `f_1,f_2,f_3` must commute pairwise because the factors `(x,1,1)`, `(1,y,1)`, `(1,1,z)` commute in `G^3`; but `f_1(G)=f_3(G)=G`, so `G` would be abelian. In the abelian case `x y^{-1} z` is a homomorphism and works. ∎

**Corollary (minimal addition + multiplication).** The unique Maltsev preserver of an addition graph on an abelian group is the group operation `x-y+z`. On a ring `Z_m` or field `F_q`, the multiplication graph has no Maltsev preserver at all (`0` is non-invertible). Hence there is no common nontrivial Maltsev operation for `add + mul` on `{0,1}`, `Z_3`, `Z_4`, `F_4`, `V_4`-with-multiplication, or any Boolean multiplication fragment containing `AND`; fanout/copy/pins are preserved by all Maltsev operations and do not alter this, while pinning a multiplication gate either trivialises it (to a copy/singleton, no longer computing multiplication) or leaves a non-coset relation with 0 preservers (e.g. `mul3` output pinned to 0, or unpinned `AND` output pinned to 0 in the Boolean case). For a nonabelian group, even the graph of the group operation itself is not a coset and has no Maltsev polymorphism.

---

## 4. Controls: cosets, nonabelian groups, random relations, affine Boolean, relabeling

### 4.1 Group / coset model

Groups tested: `Z_2, Z_3, Z_4, V_4, Z_6, S_3, A_4, S_3 x Z_2`.

- **Known coset positive controls.** For each group, 10 random subgroups of `G^2` and random left cosets (80 total) were generated with deterministic seeds; all **80/80** passed the exact coset test (translate by first element, verify subgroup of `G^2`), and every coset of size ≤ 24 also passed brute triple-closure under `x y^{-1} z` (69/80 brute-checked; remaining sizes rely on Theorem 1 and the exact subgroup test).
- **Relation suite.** Nine graph/auxiliary relations per group were tested: `prod (x,y,xy)`, `inv (x,x^{-1})`, `square (x,x^2)`, `conj (yxy^{-1}=z)`, `comm (x,y,[x,y])`, `aut (x,gxg^{-1})`, `copy`, `fanout`, `pin(e)`. In every abelian group all **9/9** are cosets; in every nonabelian group only **4/9** are cosets (`aut`, `copy`, `fanout`, `pin`), while `prod`, `inv`, `square`, `conj`, `comm` are not. Exact coset test and brute `m`-closure agreed on all 72 tested relations.
- **Random relation negative controls.** 96 random subsets of `G^2` (12 per group, deterministic seeds; size 3 for `Z_2^2`, where sizes 2 and 4 are respectively automatic order-2 cosets and the whole group; sizes 3–6 for `Z_3^2`; sizes 4–10 otherwise) gave **0/96** cosets and **0/96** preserved relations; the coset test and brute preservation agreed on all 96. (Tiny finite-size coincidences can occur for very small groups: e.g. every 2-element subset of `Z_2^2` is a coset of an order-2 subgroup; this is a size artefact, not arithmetic structure.)
- **Affine Boolean positive control.** In `F_2^3`, all 256 subsets were tested: exactly 52 are closed under ternary XOR (the empty relation plus 51 nonempty affine cosets); the count matches the direct enumeration of affine cosets. In `F_2^4`, all 307 affine cosets were generated and all 307 verified preserved by XOR.

### 4.2 Nonabelian groups `S_3`, `A_4`: exhaustive `G x G` subgroups via Goursat

Every subgroup `K ≤ G x G` is determined by its projections `H_1,H_2 ≤ G`, normal subgroups `N_1 ◁ H_1`, `N_2 ◁ H_2`, and an isomorphism `φ : H_1/N_1 -> H_2/N_2` (Goursat's lemma). The script enumerates all `(H_i, N_i, φ)` exactly and builds `K`; raw constructions equal distinct subgroups (no duplicates), and every `K` is verified to be a subgroup.

| Group | subgroups of `G` | `(H,N)` pairs | subgroups of `G^2` | product `H_1 x H_2` | coupled (non-product) | left cosets in `G^2` |
|---|---:|---:|---:|---:|---:|---:|
| `S_3` | 6 | 12 | **60** | 36 | 24 | **584** (324 product + 260 coupled) |
| `A_4` | 10 | 23 | **216** | 100 | 116 | **6196** (2500 product + 3696 coupled) |

For `S_3^2`, the Goursat count 60 matches independent brute-force BFS subgroup enumeration (60), and **all 584** cosets were brute-verified closed under `x y^{-1} z`. For `A_4^2`, all 216 subgroups were verified as subgroups; a deterministic sample of 60 of the 6196 cosets was brute-verified closed (Theorem 1 covers the rest). All inner automorphisms of `S_3` (6) and `A_4` (12) permute the subgroup sets of `G^2` bijectively, leaving subgroup and coset counts invariant.

**Coupled subgroup types (quotient `Q = H_1/N_1 ≅ H_2/N_2`):**

| Group | abelian quotient `order 2` | abelian `order 3` | abelian `order 4` (`V_4`) | nonabelian quotient = `G` (automorphism graphs) | product |
|---|---:|---:|---:|---:|---:|
| `S_3^2` | 16 (`1` with proj `18`, `6` with proj `6x2/2x6`, `9` with proj `2x2`) | 2 (`proj 3x3`) | 0 | 6 (order 6, `Inn(S_3)`) | 36 |
| `A_4^2` | 36 (`9` each of proj types `2x2`, `2x4`, `4x2`, `4x4`; orders `2,4,4,8`) | 50 (`32` order 3, `8+8` order 12, `2` order 48) | 6 (`V_4`, order 4) | 24 (order 12, `Aut(A_4) = S_4`-graphs; inner included) | 100 |

Thus **all 92** abelian-quotient couplings of `A_4^2` and **all 18** of `S_3^2` factor through `Z_2`, `Z_3` or `V_4`; the only nonabelian couplings are graphs of automorphisms of the whole group (twisted diagonals `{(h, g h g^{-1})}` or outer automorphism graphs for `A_4`). None of these can express a nonlinear arithmetic multiplication graph: the multiplication graph is not a coset (Section 5 relation suite), and the nonabelian content is only conjugation-twisted equality. This is the precise sense in which the nonabelian coset class over `S_3`/`A_4` reduces to "ordinary cyclic/abelian addition in disguise plus twisted copies".

### 4.3 Generator / encoding changes

- All 2 label permutations on `{0,1}` preserve the counts `1/0` for XOR/AND among the 4 Boolean Maltsev ops.
- All 6 label permutations of `Z_3` give survivor count `1` for `R_add3` and `0` for `R_mul3`; the unique `R_add3` survivor is invariant under all 6 permutations. Generator replacement `x -> 2x` fixes `R_add3` as a set but scales `R_mul3` to `{(u,v,2uv)}` (still 0 survivors).
- All 24 permutations of `Z_4` give survivor count `1` for `R_add4` inside BIG (the transported `Z_4` op `φ(z4)φ^{-1}`) and `0` for `R_mul4`. Generator replacement `x -> 3x` fixes `R_add4` but sends `R_mul4` to `{(u,v,3uv)}` (still 0 survivors). Relabeling transports the unique addition survivor; it never creates a second survivor or makes multiplication survive.
- Multi-sorted quotient/encoding checks (Section 2.4) show that changing the encoding sort cannot align `Z_4` addition with a 2-bit Boolean Maltsev sort, while `V_4`/XOR addition is encodable (XOR-lift) but carries no nonlinear multiplication.

---

## 5. Cost accounting, permutation-group costs, and domain-size obstruction

The required accounting is

```
T_total = C_encode + C_discover + P(N, D, L),
```

with `N` variables, domain/alphabet size `D`, and total explicit relation length `L` (tuples times arity); memory must include the domain representation, relation tables, subgroup/coset data and any stabilizer chains. For a target solution of `n ~ p = 2^b`, the budget is `2^{b/3+o(b)}` (Codex Sec. 3).

**What this toy actually costs (measured, exact):**

| Section | Domain / group | Exhaustive work | Measured role |
|---|---|---|---|
| 1 | `D=2` | all 256 ternary ops; 27 pin patterns × {XOR,AND}; all 4 Boolean Maltsev ops | `C_discover = 256`, `P(N,D,L)` table lookups |
| 2 | `D=3` | all 531,441 Maltsev ops; 23 relation/pin tests | `C_discover = 531,441` table row tests |
| 3 | `D=4` | 19 BIG ops + 64 `Z_4`-linear + 4096 `V_4`-linear maps; 24 relabelings | structured + complete linear subclasses |
| 4 | multi-sorted | bit-level arities up to 8; per-wire `4^3..4^8 = 64..65,536` assignments; `7296` dimension-2 compatibility tests | exact assignment enumeration |
| 5-6 | `D=6,12` | `S_3^2`: 60 subgroups/584 cosets (all brute-verified); `A_4^2`: 216 subgroups/6196 cosets (60 sampled); 72 relation rows; 80 coset positives; 96 random negatives; 51+307 affine relations | exact subgroup/Goursat/solver checks |

All counting loops are charged in the measured runtime; no oracle or sampling is used in the reported "all operations" counts. The exact solver implemented here is table enumeration / subgroup membership, with cost polynomial in `D` (and exponential in the number of candidate operations for discovery). It is not a compact solver for target size.

**Why `D = Theta(p)` is fatal.** For prime order `p = 2^b`, the arithmetic domain has `D = Theta(p)` elements. Even listing the domain elements, a group table, or `D`-element subgroup cosets costs at least `Omega(p) = Omega(2^b)` storage/time, which exceeds `2^{b/3+o(b)}`. Materialising `D = Theta(p)` is disallowed. The toy deliberately uses only `D ≤ 12`; any extrapolation that requires `D = Theta(p)` fails the budget before the solver starts.

**Permutation-group costs.** A permutation group is given by generators of degree `d` (permutations of `d` points) and generator count `s`. Standard algorithms (Schreier–Sims stabilizer chains, sifting) perform membership and subgroup operations in time polynomial in `d` (and `s`); generator construction/sifting costs must be charged explicitly, and the permutation degree `d` is part of the input size. Two exhaustive structural facts:

1. Any faithful permutation representation of a group containing an element of prime order `p` (in particular the elliptic subgroup `Z_p`, or a group having `Z_p` as a quotient) needs degree `d ≥ p`: all orbits of an element of order `p` have size `1` or `p`, so at least one orbit has size `p`. Thus the degree is `Theta(p)`, the same unaffordable scale as `D`.
2. If one tries to avoid degree `Theta(p)` by using an abstract group of small permutation degree `d = O(polylog p)` with `|G| ≥ p`, its exponent is at most `exp(O(sqrt(d log d))) = p^{o(1)}` (Landau's bound for the maximal element order in `S_d`), so it has no element of order `p` and no quotient `Z_p`. It cannot faithfully host the order-`p` arithmetic subgroup or a cyclic quotient of order `p`.

If instead one represents arithmetic by a cyclic group of order `p` directly, then the only surviving structure is ordinary abelian/cyclic group addition: "ordinary cyclic addition in disguise" (coset constraints over cyclic groups are affine equations solvable by Gaussian elimination, and multiplication is not a coset constraint and has no Maltsev polymorphism).

**Discovery cost.** For general `D`, the toy's discovery of a common operation is exhaustive (`D^(D^3)` in general; `256`, `531,441` for `D=2,3`; structured families for `D=4`), so `C_discover` alone is astronomical at `D=Theta(p)`. No polynomial-time method is proposed to discover a compact common Maltsev operation from a public arithmetic encoding; absent such a method, `C_discover` violates the budget in addition to `P(N,D,L)`. For `S_3`/`A_4`, Goursat enumeration is fast precisely because the groups are tiny; at prime order it would require subgroup/quotient structure of `Z_p` (cyclic, hence abelian addition only).

---

## 6. Stopping decision

| Stopping criterion (Codex Priority 5) | Result in this study |
|---|---|
| Every candidate operation becomes trivial or fails preservation | **Triggered.** `AND` has 0 of 4 Boolean Maltsev preservers; of all 256 Boolean ops only projections/constant-0 preserve XOR+AND. `add3` unique survivor, `mul3` 0; `add4`/`addV4` unique survivors, `mul4`/`mulF4`/`bitAND` 0 (and 0 among all `4^64` ops by Theorem 3). Half-adder, 2-bit adder, 2-bit multiplier: 0 Boolean Maltsev preservers and 0 per-wire sort assignments. |
| Extension domains require full field-size tables | **Triggered.** Multiplication graphs have no Maltsev polymorphism on any commutative monoid with non-invertible elements (`Z_m`, `F_q`, Boolean AND); representing arithmetic faithfully needs `D = Theta(p)` which is disallowed, and no compact field-size-free representation is exhibited. |
| A compact group representation lacks an executable constraint solver | **Triggered.** The only executable solver here is exact tiny-domain enumeration / subgroup tests (cost polynomial in `D`); no compact solver avoiding `D = Theta(p)` materialisation exists in this study. Faithful permutation representation of `Z_p` needs degree `≥ p`; small-degree groups lack elements/quotients of order `p`. |
| The resulting relation is ordinary cyclic-group addition in disguise | **Triggered for all positive survivors.** `Z_2, Z_3, Z_4, V_4` addition survivors are abelian group operations; `S_3`/`A_4` nonabelian coset couplings are exactly abelian quotient pullbacks (`Z_2, Z_3, V_4`) plus automorphism-twisted equality, with no nonlinear arithmetic content. |

**Falsified statement (tested scope):** no single common nontrivial Maltsev operation (single-sorted or multi-sorted) preserves the minimal addition + multiplication/fanout/pin constraint system for Boolean bits, `Z_3`, `Z_4`, `F_4`, 2-bit words, or the tested `S_3`/`A_4`/`S_3 x Z_2` group-relation and coset encodings; multiplication fails preservation already on its own in every tested arithmetic monoid.

---

## 7. Caveats and non-claims

1. **Finite scope.** Exhaustive enumeration is complete for `D=2` (all 256 ternary ops) and `D=3` (all 531,441 Maltsev ops). For `D=4`, the full `4^64` space is not enumerated; the structured family BIG has 19 ops, and the exhaustive linear classes are complete only for the addition graphs (Theorem 2), while `R_mul4`, `R_mulF4`, `R_bitand` are covered for all operations by Theorem 3. `R_zero4`, `R_zeroF4` are checked only in BIG. The group coset classification is exhaustive for subgroups of `G x G` for `G ∈ {S_3, A_4}`, and for the listed relations on `Z_2...Z_6, S_3, A_4, S_3 x Z_2`; higher-arity subgroup lattices (`A_4^3`, etc.) were not enumerated.
2. **No overgeneralisation from tiny positives/negatives.** Random relations are nearly always non-cosets (96/96 here, 0 accidental), but tiny groups have size artefacts (e.g. all 2-element subsets of `Z_2^2` are cosets of order-2 subgroups and the whole group is a trivial coset). Positive controls (80/80 random cosets, 51+307 affine relations) confirm the tests detect genuine structure. Per-wire Boolean sorts were tested exhaustively for the listed gadgets, not for all possible encodings of arbitrary arithmetic circuits.
3. **Pins can trivialise gates.** Pinning an input of `AND` to `1` gives a copy relation preserved by all 4 Boolean Maltsev ops; pinning an input/output can remove an obstruction. This is not a representation of multiplication: the pinned relation no longer computes the original gate, and any pinned pattern retaining non-copy content (unpinned `AND`, `AND` output pinned to `0`, `add3`/`mul3` full graphs) fails or retains the same obstruction.
4. **No compact solver implemented.** The study establishes non-preservation / non-existence of common polymorphisms and structural reductions; it does not implement a general finite-group CSP solver, because even a polynomial-time group solver would operate on input size `Theta(p)` which is outside budget. No claim is made about arbitrary non-graph relations, different group families, or weighted/algebraic extensions; any future candidate would have to pass the same exact preservation, control, discovery and cost tests.
5. **No `O(n^(1/3))` or ECDLP claim.** This is a finite algebraic falsification/stopping study for the tested constraint class.

---

## 8. Reproduction

```
cd workspace
python nonabelian_coset_toy.py > nonabelian_coset_output.txt
```

In this environment the recorded run used `cmd /c "python nonabelian_coset_toy.py > nonabelian_coset_output.txt"` to avoid PowerShell UTF-16 redirection. Deterministic seeds throughout; all enumeration counts, tables, controls and verdict lines are deterministic, and only the final `Runtime` line varies between runs. New files only: `NONABELIAN_COSET_OPTION.md`, `nonabelian_coset_toy.py`, `nonabelian_coset_output.txt`. Recorded run details (Python 3.13.14, numpy 2.5.5, 437 lines) are repeated at the end of the output file.

## Audit note (`NONABELIAN_COSET_AUDIT.md`, negative verdict stands with corrections)

Rerun437 lines match byte-for-byte except Runtime14.17s vs15.75; verified coset
characterization incl nonabelian/empty exclusion,multi-sorted preservation/
isomorphism,pin/copy/fanout,Theorem2 addition uniqueness,Theorem3 multiplication
nonexistence,exhaustive D2/D3,complete linear D4 classes,D4 partial caveats,big
multi-sorted counts,controls,S3/A4 Goursat counts,relabeling; independent full-
BIG384/0/24. Corrections:
1. Landau/exponent error Sec5 confuses max element order with group exponent;
   exp(O(sqrt(d log d)))=p^{o(1)} fails for general d=O(polylog p); drop Landau
   step or sharply restrict degree; scope permutation degree/explicit domains,
   compact matrix groups can contain order-p elements.
2. S3xZ2/arity2 overclaim: only S3 and A4 Goursat-classified, only arity2 GxG;
   remove S3xZ2 from exhaustive claims and qualify "every coupled subgroup".
3. Sec4C loop tests17 BIG ops(6528 triples) not19(7296); independent full19
   confirms384/0/24, results stand but script/claim fix.
4. Quotient compatibility counts fix source operation to standard group heap.
5. "0 preservers" pins summary only4 Boolean Maltsev ops; among all256 e.g.
   AND pinned z0 has40 preservers; output checklist "zero relations0" BIG-only.
6. Cost wording: D3 exhaustive 3^12 Maltsev ops not all3^27 ops; qualify "no
   compact solver" to study and scope explicit-domain costs; minor proj18->|K|18,
   projection6x6,binary-encoding vacuities. No O(n^(1/3))/ECDLP claim.
