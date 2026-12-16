# Holographic transformations / weighted matchgate realizations of inverse arithmetic constraints (Priority 4; Sec. 5A)

**Date:** 16 December 2026  
**Scope:** ordinary prime-field ECDLP `Q = [k]G`, prime subgroup order `n ≈ p ≈ 2^b`, target `O(n^(1/3+o(1)))` time; no Bernstein–Lange preprocessing.  
**Artifacts:** `holographic_transform_toy.py`, `holographic_transform_output.txt`  
**Exact run:** `python holographic_transform_toy.py` (Python 3.13.14, deterministic seed `20261216`; internal script runtime **12.06 s**, external wall time **12.43 s**; output 29,887 bytes; standard library only; no floating point in any algebraic test).  
**Verdict:** **negative / stopped for this route.** The weighted holographic escape changes local supports and can turn some non-matchgate tensors into matchgate signatures, but it does **not** remove two exact obstructions on the smallest unavoidable fragments:

1. **Local basis-compatibility obstructions (exact, independent of field in the fanout case).** A `COPY3` fanout tensor with at least one untransformed (boundary/pinned) leg is never same-parity under any invertible change of its other legs (closed-form proof for all fields; exhaustive `F_3,F_5,F_7,F_11` confirmation). `AND3`, `OR3`, `NAND3` admit no matchgate transform when at most two legs are transformed (exhaustive `F_3`). `HA4` and `MUX4` admit no matchgate transform for any subset of at most three legs (exhaustive `F_3`), and with **all four** legs transformed they are not even parity-pure over `F_2` (1,296 assignments) or `F_3` (331,776 assignments). Hence faithful half-adder, full-adder, MUX, and 2-bit-multiplier networks have **zero** compatible simultaneous edge-basis assignments over every searched field. The 2-tensor `EQ4` network made from two `COPY3` gates has even-parity boundary support `{0000,1111}` yet zero solutions, showing that the obstruction is genuinely local, not only global boundary parity.
2. **Global boundary-parity invariance (exact for every field).** If every transformed tensor is same-parity with parity `p_i`, then the boundary tensor (with untransformed boundary bases and pins) is supported only on boundary strings of parity `Σ_i p_i (mod 2)`. Thus target conditioning does not remove the parity law; fixing output pins `c` forces every surviving free-input string `u` to satisfy `|u| ≡ Σ_i p_i − |c| (mod 2)`. For `T101` (`E/F_101`, `n=107`), `T211` (`E/F_211`, `n=227`), and the complete tiny elliptic circuit on `E/F_3` (`n=7`), the natural scalar/coordinate boundary relations have both parities (e.g. `T101` with `x` bits: 56 even, 51 odd; with `x`+sign bit: 53 even, 54 odd). Therefore **no all-matchgate tensor network with fixed boundary basis computes those inverse graphs**, regardless of internal edge-basis changes.
3. **Positive control passes.** `XOR2 + COPY2` has exactly `2(q−1)` normalized / `2(q−1)^2` full monomial edge-basis solutions for `q=3,5,7,11`, with all pinned restrictions preserving a single parity class. Even-parity signatures, skew-Pfaffian signatures, and a planar 2×3-grid dimer/Kasteleyn Pfaffian control all pass.
4. **Cost/stopping rule.** The pre-registered stopping rule (a small unavoidable fragment admits no compatible basis) is triggered. No `O(n^(1/3))`, subexponential, or ECDLP algorithmic claim is made.

---

## 1. Formalization

### 1.1 Tensors, relations and contraction

A tensor `T` of **arity** `k` on Boolean legs `1,...,k` is an array `T(x_1,...,x_k) ∈ F` over a field `F` (here `F = F_q` for a prime `q`, or `F = Q` for exact Fraction controls). A Boolean relation `R ⊆ {0,1}^k` has **relation tensor** `T_R(x)=[x∈R] ∈ {0,1}`.

A tensor network is a finite set of tensors `T_1,...,T_m` whose legs are labelled by wires. A wire occurring in two tensor legs is an **internal edge**; a wire occurring in one leg is a **boundary leg** `B`. (Fan-out is represented explicitly: a signal used twice is split by a `COPY3(z,z_1,z_2)` gate; signals used by a gate and also exposed as a port require an explicit copy gate whose input leg is the boundary port.) The **partition function**

```
Z(x_B) = Σ_{x_int} ∏_{t=1}^m T_t(x_{legs(t)})
```

is a tensor on the boundary legs. Pinning boundary bits to `c` means evaluating `Z` at `x_B=c`; the notation includes input/output pins alike. In circuit gadgets the natural boundary is the set of declared input/output ports (all other wires summed), and pins select fixed inputs/targets.

**Original even-delta-matroid (EDM) support model.** For a local relation tensor `T`, the support family is `F_T = {x : T(x) ≠ 0}`. The earlier Priority-6 study asked whether every `F_T` is an even delta-matroid and proved support-level projection and boundary-parity obstructions (Theorems 1–2 of `EVEN_DELTA_MATROID_OPTION.md`). Holographic transformations act on the tensor entries, not only on the support, so that model must be re-examined here.

### 1.2 Holographic basis change `(A, A^{-T})`

Orient an internal edge and let `T` be its tail tensor, `U` its head tensor. For `A ∈ GL(2,F)`, apply `A = (A_{y,x})` to the leg of `T` and `A^{-T} = (A^{-1})^T` to the leg of `U`:

```
T'(...,y,...) = Σ_x A_{y,x} T(...,x,...)          (A: rows = new index y, cols = old index x)
U'(...,y,...) = Σ_{x'} (A^{-T})_{y,x'} U(...,x',...)
```

Then

```
Σ_y T'(...,y,...) U'(...,y,...)
 = Σ_{x,x'} (Σ_y A_{y,x} (A^{-T})_{y,x'}) T(...,x,...) U(...,x',...)
 = Σ_{x,x'} (A^T A^{-T})_{x,x'} T_x U_{x'}
 = Σ_x T(...,x,...) U(...,x,...),
```

because `A^T A^{-T} = A^T (A^{-1})^T = (A^{-1} A)^T = I`. So the contraction—and indeed the **entire boundary tensor** `Z(x_B)`, not just its total sum—is preserved for every assignment of the untransformed boundary legs. Scaling `A → λA` multiplies `T'` by `λ` and `U'` by `λ^{-1}`; it is a gauge factor that does not affect parity or homogeneous matchgate identities. This motivates counting normalized `GL(2,q)` matrices modulo `F_q^×` and multiplying by `(q−1)^{|E|}` for full counts.

Boundary legs are not transformed in this model (they are not edges between two tensors). If pins are themselves modelled as unary tensors connected by an internal edge, the unary pin signature `δ_c` must remain a matchgate signature; a unary matchgate is supported on a single parity, which forces the edge matrix adjacent to a pin to be monomial (up to scaling). Our model fixes the boundary basis and treats pins as boundary conditions—the standard convention for the predicate `Z(s,z(Q))`. Section 2.4 shows what goes wrong if one illegally transforms boundary legs.

### 1.3 Matchgate signatures and identities

A signature `f : {0,1}^k → F` is **parity-homogeneous** (same-parity) if there is `p ∈ {0,1}` such that `f(x) ≠ 0 ⇒ |x| ≡ p (mod 2)` for every `x`.

For `k ≥ 4`, the **matchgate identities** (Valiant; Pfaffian Plücker relations) are, for every four distinct legs `i<j<k<l` and every `x ∈ {0,1}^k` (toggles are XOR on the bit mask):

```
f(x) f(x^{ijkl}) − f(x^{ij}) f(x^{kl}) + f(x^{ik}) f(x^{jl}) − f(x^{il}) f(x^{jk}) = 0.
```

A signature is used as a **matchgate signature** iff it is same-parity and satisfies all these identities. Notes:

- For `k ≤ 3` there are no 4-subsets, so same-parity is the complete signature condition; every same-parity ternary signature is realizable by a 3-leg matchgate over algebraically closed/fields of good characteristic. For `k=4` all identities collapse to one quadratic Plücker relation among the weight-0,2,4 entries (or the odd analogue).
- A Pfaffian family `f(S)=Pf(A_S)` (`|S|` even, `A` skew-symmetric) satisfies the identities exactly; even-parity signatures `f(x)=[|x| even]` satisfy them for every arity (verified arity 2..6).
- In positive controls we additionally verify explicit Pfaffian signatures, a planar 2×3-grid dimer/Kasteleyn Pfaffian, and a Fraction invariance check. In impossibility tests we only need the necessary conditions (parity and identities), so closure/degeneracy questions about whether every finite-field point satisfying the identities is realized by a planar graph do not affect any negative conclusion. Over `F_2` the signs collapse (`+ = −`), and our `F_2` check for `HA4`/`MUX4` only uses parity-purity (which fails for all assignments), not the identity check.
- Over a field of characteristic `≠2` all arithmetic signs in the identity are the displayed alternating signs; our searches use odd prime fields (plus the parity-only `F_2` check).

**Weighted support versus original EDM support.** Under internal holographic transforms the local transformed support

```
F'_T = { y : T'(y) ≠ 0 }
```

can differ from the Boolean support `F_T = {x: T(x)=1}`: bases can mix entries, create cancellations, and change Hamming-weight parity. For example, `AND3(x,y,z)` has mixed-parity support `{000,100,010,111}` (weights 0,1,1,3) and is not a matchgate in the original basis, but invertible changes on its legs can turn it into an odd-parity matchgate over `F_5` (witness below). Likewise `COPY3` can become parity-pure if **all three** legs are transformed (64 normalized triples over `F_3`, 512 full `GL(2,F_3)` triples). Thus the earlier support-level EDM exchange obstruction alone does not settle the transformed local tensors. However, the **boundary tensor is invariant** (not merely its total contraction), and the parity theorem below is also invariant; what changes is only which local factor bases are needed to satisfy matchgate identities.

### 1.4 Endpoint pins and target conditioning

Let `B = U ⊔ P` split boundary legs into free input bits `u` and pinned bits `c` (e.g. output coordinates fixed to target `z(Q)`). If every transformed gate tensor is same-parity with parity `p_t`, then the full boundary tensor is supported only on strings of parity `P = Σ_t p_t (mod 2)`. Pinning `c` yields

```
Z(u, c) ≠ 0  ⇒  |u| + |c| ≡ P (mod 2).
```

For the inverse graph `Z(s,z) = [z = z([s]G)]` with unique preimage `k` after pinning `z=c`:

```
|k| + |c| ≡ P (mod 2)     (necessary for every target c with a preimage).
```

This is the **target-conditioned parity law**. It is not enough to check an unpinned sum `Σ_{s,z} Z(s,z)`, because the sum over boundary bits can be nonzero even when the pinned predicate is not represented; conversely, boundary basis changes can preserve an unpinned sum while destroying pinned amplitudes (Section 2.4). A pin tensor fixed to a value is itself a parity-pure unary tensor of parity equal to that bit; if it is inserted as an internal unary gate, its adjacent edge transformations are forced to be monomial if the pin signature is to remain a matchgate.

**Extra boundary wires caveat.** If one appends additional free boundary wires (extra outputs) whose values are summed over, the global parity condition can be absorbed in those extra bits (the analogue of degree-1 auxiliaries in the EDM study). Our boundary-parity obstructions apply to the natural boundary relation `(scalar bits, output coordinate bits)` and its illegally transformed variants; a compiler that adds extra free boundary outputs must still encode the same unique-preimage predicate on them, and no construction doing so is supplied here.

---

## 2. Exact theorems and obstructions

### Theorem 1 (boundary parity invariance under internal holographic transformations)

Let `N` be a tensor network with internal edges `E` and untransformed boundary legs `B`. Suppose each tensor `T_t` is transformed on its internal legs by some `A_e` or `A_e^{-T}` (`A_e ∈ GL(2,F)`) to `T'_t`, and each `T'_t` is parity-homogeneous with parity `p_t ∈ {0,1}`. Then the boundary tensor `Z_B` satisfies

```
Z_B(y) ≠ 0  ⇒  Σ_{b∈B} y_b ≡ Σ_t p_t (mod 2).
```

**Proof.** For each nonzero product term `∏_t T'_t(x_{legs(t)})` contributing to `Z_B(y)`, every factor is nonzero and hence `Σ_{l∈legs(t)} x_l ≡ p_t (mod 2)`. Summing over `t`, each internal-edge bit appears in exactly two factors (one tail, one head) and cancels modulo 2; only the boundary legs remain, giving `Σ_{b∈B} y_b ≡ Σ_t p_t`. Every product term is supported on that parity class, so no cancellation (over any field, weighted or not) can produce a nonzero entry of the other parity. ∎

**Corollary 1.1 (target pins).** If boundary bits `c` are pinned, the free surviving entries `u` satisfy `|u| ≡ Σ_t p_t − |c| (mod 2)`. For a function graph with unique preimage, all valid preimages for all targets must satisfy the same affine parity relation `|k| + |c(Q)| ≡ P (mod 2)`. In particular, if the graph has both parities on the natural encoding, no all-matchgate network with that boundary represents the inverse graph.

**Corollary 1.2 (defect of the previous support-level argument).** The theorem is phrased on the untransformed boundary. A closed *subnetwork* whose cut legs are internal edges can be parity-pure in the transformed cut basis even if its port relation in original Boolean variables is mixed-parity, because the cut basis matrices `A_e` on its ports are not fixed. Thus local support transformations can move parity defects across edges; the global boundary cannot be changed by internal transformations. This is exactly the distinction between the support-level EDM theorem and the weighted holographic model.

### 2.1 Exact local obstructions (one and two tensors)

These are the smallest exact obstructions; they hold for arbitrary weights/basis changes in the indicated model and are verified exhaustively over small finite fields.

**(L1) COPY3 fan-out with an untransformed leg.** Let `C(z,z_1,z_2) = [z=z_1=z_2]` (support `{000,111}`). If at least one of the three legs is kept untransformed and fixed boundary, then for every invertible change of any subset of the other legs over any field, the transformed tensor is **not** parity-homogeneous.

*Direct proof for one transformed leg.* Applying `A=[[a,b],[c,d]]` to the `z` leg (bit 0) gives nonzero entries

```
C'(y,0,0) = A_{y,0},   C'(y,1,1) = A_{y,1}      (y ∈ {0,1}).
```

For `y=0` these have masks `000` and `011` (both even weight); for `y=1` masks `100` and `111` (both odd weight). Invertibility requires row 0 `(a,b)` and row 1 `(c,d)` both nonzero, so both parities occur. The tensor is symmetric in its three legs, so the same holds if any one leg is fixed boundary. For two transformed legs, write the two columns of the invertible `2×2` matrices; the same parity-row argument (or direct check) gives both parities unless the columns are monomial, in which case `z` is copied with a permutation and the two remaining output slices again have opposite parities. Exhaustive normalized `GL(2,F_3)` counts: 0/24 for each single leg, 0/576 for each pair; 64/13,824 (full `GL2`: 512) when all three legs are transformed. Exhaustive one-leg checks over `F_5,F_7,F_11` also give 0.

Consequences:
- Any fanout gate with a boundary input/output leg (or a pin leg) is an unavoidable exception; it cannot be made a matchgate by transforming its other legs.
- In a `COPY3` all three legs must be internal edges to be locally transformable (GHZ ↔ even-parity local equivalence exists in that case, 64 normalized triples over `F_3`).
- `EQ4` built from two `COPY3` gates sharing an edge `z` (`COPY3(x,y,z); COPY3(z,u,v)`) has even-parity boundary support `{0000,1111}` and unpinned sum 2, so Theorem 1 does **not** forbid it—yet each copy gate has one transformed and two fixed boundary legs and is individually impossible. Exhaustive search gives 0 normalized/0 full solutions over `F_3,F_5,F_7,F_11`. This is the clean two-tensor obstruction showing that global parity alone is not the only obstruction.

**(L2) AND3 / OR3 / NAND3.** Original support is mixed-parity. Over `F_3`, exhaustive leg-subset counts (normalized `GL2` size 24) are 0/1 with no transformed leg, 0/24 for every single leg, 0/576 for every pair, and 64/13,824 for all three legs. In particular transforming only the output leg or only one input leg never yields a matchgate. (Over arbitrary `q` the all-three-leg count may depend on field, but the zero counts for proper subsets are consistent across `F_3,F_5,F_7` in our network searches; the `F_3` table is exhaustive.)

**(L3) HA4 and MUX4 signatures.** For both `HA4(a,b,s,c)` (half-adder signature, 4 tuples) and `MUX4(sel,a,b,o)` (8 tuples), over `F_3` exhaustive counts are 0 for every subset of `0,1,2,3` transformed legs (normalized assignment space), and an exhaustive cached search over all four legs gives **0/331,776** parity-pure (hence 0 matchgate) assignments over `F_3`, and **0/1,296** over `F_2`. So over `F_2` and `F_3` these 4-leg tensors are not locally equivalent to any parity-pure signature even when all four leg bases are free. (`F_5+` exhaustive search is not run—marked partial/open; the field-independent invariant classification is not proved here.)

**(L4) Full-adder network.** `HA1(a,b,u,c1)`, `HA2(u,cin,s,c2)`, `XOR2(c1,c2,cout)` with internal edges `u,c1,c2` (3 edges), boundary `a,b,cin,s,cout`. Each `HA4` gate has two internal legs transformed and two boundary input legs fixed; its individual valid count is **0** over `F_3,F_5,F_7`, so the joint normalized/full solution count is **0** in all three fields. The original boundary support has masks `[0,9,10,12,19,21,22,31]` (weights parities `{0,1}`), unpinned sum 8. Thus both the local gate obstruction and global parity hold.

**(L5) Half-adder, MUX, 2-bit multiplier fragments.**
- Faithful half adder `COPY3(a→a1,a2); COPY3(b→b1,b2); AND3(a1,b1,c); XOR2(a2,b2,s)` (4 internal edges, boundary `a,b,c,s`, support masks `[0,7,9,10]`, parities `{0,1}`, unpinned sum 4): the two `COPY3` gates have boundary input legs and valid counts 0; `AND3` has valid count 0; joint 0 over `F_3,F_5`.
- Faithful MUX `COPY3(s→s1,s2); NOT2(s1,ns); AND3(ns,a,t1); AND3(s2,b,t2); XOR2(t1,t2,o)` (5 internal edges, boundary `s,a,b,o`, support masks `[0,1,3,4,10,13,14,15]`, parities `{0,1}`, unpinned sum 8): `COPY3` valid count 0 and both `AND3` gates valid count 0; joint 0 over `F_3,F_5`.
- Faithful lower 2-bit multiplier fragment `p0=a0b0, u=a0b1, v=a1b0, p1=u⊕v` with explicit copy fanout of `a0,b0` (6 internal edges, boundary `a0,b0,p0,b1,a1,p1`, support masks `[0,1,2,7,8,10,16,17,24,31,41,47,50,55,57,58]`, parities `{0,1}`, unpinned sum 16): both `COPY3` gates and all three `AND3` gates have valid count 0; joint 0 over `F_3,F_5`.
- Full faithful 2-bit multiplier network (4 input `COPY3` fanout gates, 4 partial-product `AND3`, 4 internal `COPY3`, 2 `XOR2`, 2 carry `AND3`): 16 gates, 20 internal edges, 8 boundary bits, 4 boundary-leg `COPY3` gates individually impossible. Simultaneous normalized search space `24^20` over `F_3` (`120^20` over `F_5`) is **not run / exploded**; exact obstruction is the local fanout gate plus the mixed-parity direct boundary tensor `MUL2_8` (16 tuples, parities `{0,1}`), so no simultaneous search is needed for impossibility.
- 2-bit bitwise AND (`AND3(a0,b0,c0); AND3(a1,b1,c1)`, no internal edges, 6 boundary bits, support masks `[0,1,2,7,8,9,10,15,16,17,18,23,56,57,58,63]`, parities `{0,1}`): 0 solutions over `F_3,F_5`.

**(L6) Positive control network.** `XOR2(x,y,z); COPY2(z,z1)` (1 internal edge `z`, boundary `x,y,z1`, support `{000,011,101,110}`, even parity, unpinned sum 4). Both gates are matchgates in the original basis. Exact normalized/full solution counts:
`F_3: 4/8`, `F_5: 8/32`, `F_7: 12/72`, `F_11: 20/200`, i.e. normalized `2(q−1)`, full `2(q−1)^2`: exactly all monomial matrices on the edge (diagonal gives even parity for both gates, anti-diagonal gives odd parity for both; contraction still yields the even XOR/COPY predicate). All pinned tests below retain one parity class.

### 2.2 Exact search method and counts

For a network with internal edges `E`, each edge gets an unknown `A_e ∈ GL(2,F_q)`. The transformed tensor entries are not independent unknowns: once `A_e` is chosen, each transformed tensor is the exact multilinear expression above. We search over scaling-normalized `GL(2,F_q)` representatives per edge (`|GL(2,q)| = q(q−1)^2(q+1)`, normalized count `q(q−1)(q+1)`) and check parity and all 4-toggle identities exactly modulo `q`. Scaling normalization is exact because `A_e → λ A_e` multiplies the two endpoint tensors by nonzero `λ` and `λ^{-1}`, preserving parity and homogeneous identities; full count is normalized count times `(q−1)^{|E|}`. A gate whose individual validity table is identically zero makes the joint count exactly zero; this is used only after exhaustively computing that gate's table. All searches are deterministic and exact; no floating point or probabilistic claims are used. Field sizes: `F_3, F_5, F_7, F_11` for searches (plus `F_2` for the all-4-leg parity check); `F_101, F_1009` for identity/control checks; exact `Fraction` for one contraction control.

| Network | gates | internal edges | fields searched | normalized solutions | full GL solutions | key local fact |
|---|---:|---:|---|---:|---:|---|
| `N1 XOR2+COPY2` | 2 | 1 | `F_3,F_5,F_7,F_11` | `2(q−1)=4,8,12,20` | `8,32,72,200` | positive; all monomial bases |
| `N2 AND+COPY3 fanout` | 2 | 1 | `F_3,F_5,F_7,F_11` | 0,0,0,0 | 0 | `COPY3` and `AND3` individually 0; boundary `{0,1,2,15}` mixed |
| `N2b EQ4 (two COPY3)` | 2 | 1 | `F_3,F_5,F_7,F_11` | 0,0,0,0 | 0 | boundary even `{0,15}`; local obstruction only |
| `N3 faithful half adder` | 4 | 4 | `F_3,F_5` | 0,0 | 0 | both `COPY3` 0, `AND3` 0, `XOR2` 16/128 |
| `N4 full adder` | 3 | 3 | `F_3,F_5,F_7` | 0,0,0 | 0 | each `HA4` individually 0; `XOR2` 16/128/432 |
| `N5 faithful MUX` | 5 | 5 | `F_3,F_5` | 0,0 | 0 | `COPY3` 0, both `AND3` 0, `NOT2` 96/960, `XOR2` 16/128 |
| `N6 faithful MUL2 lower` | 6 | 6 | `F_3,F_5` | 0,0 | 0 | both `COPY3` 0, all `AND3` 0, `XOR2` 16/128 |
| `N7 faithful MUL2 full` | 16 | 20 | not run | — | — | 4 boundary `COPY3` 0; global parity mixed |
| `N8 2-bit AND` | 2 | 0 | `F_3,F_5` | 0,0 | 0 | both `AND3` raw invalid |

For `N4` the `EXHAUSTIVE` joint search over `F_7` checks `336^2` pair tables (valid counts 0 for each `HA4`); the exact local zero precedes any larger join. For `N2b`, both copy gates have 0 valid edge matrices even though the boundary relation is even-parity. Random negative controls: 400 random 4-bit tensors over `F_5` (seed `20261217`) give 0/400 same-parity and 0/400 full matchgates; random even-parity 4-bit tensors satisfy the Plücker identity 68/400 ≈ 1/5, as expected for one quadratic equation.

### 2.3 Leg-transformability summary (exact `F_3` table; normalized `GL2` size 24)

| gate (arity) | `|S|=0` | `|S|=1` per leg | `|S|=2` per pair | `|S|=3` per triple | all legs |
|---|---:|---:|---:|---:|---:|
| `AND3/OR3/NAND3` (3) | 0/1 | 0/24 | 0/576 | 64/13824 | same as `|S|=3` |
| `COPY3` (3) | 0/1 | 0/24 | 0/576 | 64/13824 | same |
| `XOR2` (3) | 1/1 | 4/24 | 16/576 | 64/13824 | same |
| `COPY2`/`NOT2` (2) | 1/1 | 4/24 | 96/576 | — | same as `|S|=2` |
| `HA4` (4) | 0/1 | 0/24 | 0/576 | 0/13824 | 0/331776 `F_3`; 0/1296 `F_2` |
| `MUX4` (4) | 0/1 | 0/24 | 0/576 | 0/13824 | 0/331776 `F_3`; 0/1296 `F_2` |
| `FA5` (5) | 0/1 | 0/24 | 0/576 | not enumerated (size 5) | not enumerated |

The `F_3` counts are exact exhaustive; `FA5` full-subset search is deliberately omitted (unsolved/partial), and `F_5+` all-4-leg searches for `HA4`/`MUX4` are not exhaustively run.

### 2.4 Unpinned vs pinned endpoint control (boundary basis change)

To show why pins and fixed boundary bases are essential, apply **illegal** arbitrary invertible changes to all three legs of `AND3` over `F_5`:

```
B1 = B2 = [[0,4],[1,2]],     B3 = [[3,0],[3,1]]     (each column sum = 1 mod 5)
original AND3 tensor  : [1, 1, 1, 0, 0, 0, 0, 1]    (masks 000,100,010,111)
transformed tensor T' : [0, 2, 2, 0, 1, 0, 0, 4]    (nonzero masks 001,010,100,111)
```

`T'` is supported only on odd-weight masks, so it is an odd-parity (arity-3) matchgate signature over `F_5`. Because each `B_i` has column sums 1, the unpinned sum is preserved: `Σ T = 4 ≡ 4 = Σ T' (mod 5)`. But the pinned amplitudes at the original Boolean boundary assignments are changed: `T'(000)=0` vs `1`, `T'(100)=2` vs `1`, `T'(010)=2` vs `1`, `T'(111)=4` vs `1`. So an unpinned parity/sum test accepts a transform that loses the pinned AND predicate. This is exactly why boundary matrices were fixed in our model; pins are not optional.

Pinned conditioning on the valid networks (exact integer contraction over the untransformed boundary):
- `XOR2+COPY2`: pin `z1=0` leaves inputs `00,11` (both free-weight parity 0); pin `z1=1` leaves `10,01` (both parity 1); pinning `x=y=0` or `x=y=1` leaves a single parity. Every pin leaves one parity class, consistent with `P=0`.
- `AND+fanout`: boundary support `[0,1,2,15]`, unpinned sum 4. Pin `(z1,z2)=(0,0)` leaves inputs `(0,0),(1,0),(0,1)` with free-weight parities `{0,1}` (not one class); pin `(1,1)` leaves `(1,1)` parity 0; pin `(x,y)=(1,0)` leaves outputs `(0,0)` only. Target conditioning therefore makes the contradiction explicit: an all-matchgate network would force one free-input parity for fixed outputs.

The exact Fraction control on `XOR2+COPY2` with `A=[[1,1],[2,3]] ∈ GL(2,Q)`, `det A=1`, gives transformed boundary tensor `[1,0,0,1,0,1,1,0]` equal to the original, confirming `(A, A^{-T})` contraction invariance over `Q` without any modular reduction.

### 2.5 Exceptions expand to `2^r` Pfaffians; cost accounting

Suppose `r` tensors are designated **exceptions** because no compatible basis makes them matchgate signatures. If each exception tensor `E_j` is decomposed as a sum of `m_j` matchgate signatures `E_j = Σ_{σ_j=1}^{m_j} E_j^{(σ_j)}`, multilinearity of the network contraction gives

```
Z = Σ_{σ_1=1}^{m_1} ⋯ Σ_{σ_r=1}^{m_r} Z_{σ_1,...,σ_r},
```

where each `Z_σ` is a tensor network all of whose local tensors are matchgate signatures. For a planar embedding of each `Z_σ`, its partition function (for fixed boundary pins / prefix queries) is computable as a Pfaffian of an `D×D` matrix in `O(b D^3 poly(h))` exact bit operations, where `D` is the Pfaffian matrix dimension and `h` the coefficient bit length. If each exception has a two-term decomposition (`m_j = 2`), then

```
L = ∏_{j=1}^r m_j = 2^r
```

Pfaffian terms. Under the common accounting standard the cost is

```
T = C_basis + C_embedding + C_expansion + O(b · L · D^3 · poly(h)),      L = 2^r.
```

- **Basis cost `C_basis`:** solving the simultaneous equations / enumerating compatible `A_e`. Our tests show how fast the search space grows: `N7` has 20 internal edges, normalized `GL(2,F_3)` space `24^20`; a search is not run. Any public construction must beat enumeration; `C_basis` is charged once if reusable.
- **Embedding cost `C_embedding`:** planar embedding and Kasteleyn orientation, or higher-genus embedding cost if the incidence graph is nonplanar. Though the tiny arithmetic gate graphs tested here are all planar (`N1`–`N8`, rotation-system certificates; `N7` 256/256 rotation systems checked), larger compiled circuits may be nonplanar; a crossing or higher-genus handling would add exceptional tensors/cost and must be charged explicitly. This study does not prove a linear-crossing lower bound (open/partial).
- **Expansion cost `C_expansion`:** enumerating/summing all `L=2^r` terms and handling cancellations exactly. Over `F_q` entries remain in `F_q` with `h=O(log q)`; over `Q`, denominators are products of `det(A_e)` and numerators grow under `+` and `*`; exact arithmetic tracks both, and cancellation may reduce support but is accounted for exactly (no floating precision or modulus shortcut). We used exact modular integers and exact `Fraction`, never floating point.
- **Budget:** `T_total = 2^{b/3+o(b)}` requires `r ≤ b/3 + o(b)` (since `L=2^r`), and polynomial factors in `D,h` and linear construction objects must stay within `n^{1/3+o(1)}`. For reference, integer thresholds `floor(b/3)` and `2^{floor(b/3)}`: `b=6→2,4`; `b=9→3,8`; `b=12→4,16`; `b=18→6,64`; `b=30→10,1024`; `b=60→20,1,048,576`; `b=256→85,2^85≈3.87×10^25`.
- **Stopping rule triggered:** the pre-registered stopping criterion is “a small unavoidable arithmetic fragment admits no compatible basis (or planarization needs linearly many expensive exceptional crossings).” The fanout/AND/HA4/MUX4 obstructions and the T101/T211/elliptic boundary-parity obstructions satisfy the first clause on tiny fragments. We emphasize this is a **stopping decision for this programme**, not a general asymptotic lower bound for arbitrary global compilations or exception/bundling strategies; no `O(n^(1/3))`, `2^{b/3}`, or ECDLP claim is made.

---

## 3. Complete tiny arithmetic / elliptic fragment

The study includes exact tiny circuits compiled to the gate primitives (`AND3`, `XOR2`, `NOT2`, `MUX4`) and verified on all inputs.

1. **Field `F_3` modular arithmetic circuits** (2-bit words `{00=0, 10=1 (bit0), 01=2 (bit1)}`):
   - `ADD_MOD_3`: 16 logical gates (`NOT2:4, AND3:8, XOR2:4`); after expanding every multi-use wire into binary `COPY3` fanout trees: 26 gates, 34 internal edges, 6 boundary legs. Truth table on valid inputs `{0,1,2}`: PASS. Boundary relation parities `{0,1}`: globally obstructed.
   - `MUL_MOD_3`: 6 logical gates (`AND3:4, XOR2:2`); expanded 10 gates, 12 internal edges, 6 boundary legs; truth table PASS; boundary parities `{0,1}`: globally obstructed.
2. **Complete scalar-multiplication circuit on `E/F_3: y^2=x^3+2x+1`** (prime order `n=7`, `G=(0,1)`, `b=3`, all `s∈{0..7}` with `s=7` giving infinity encoded `(0,0)` plus an explicit infinity output flag):
   - All 6 affine points + infinity; standalone point-add circuit verified on all `7×7=49` pairs (including infinity/doubling/vertical cases): PASS, 225 gates.
   - Scalar-multiplication circuit: 688 logical gates (`XOR2:163, MUX4:78, NOT2:138, AND3:309`); truth table on all 8 scalars: PASS. After explicit `COPY3` fanout expansion: 629 copy gates added, 1,317 total gates, 1,941 internal edges, 9 boundary legs (`s0,s1,s2`, constant `one`, `x0,x1,y0,y1,inf`). Boundary relation over free bits `(s,x,y)` has 4 even and 4 odd weight tuples; including the constant boundary pin `one=1` still 4/4 mixed. The circuit's full simultaneous `GL(2,F_q)` search is **not attempted** (thousands of edges; marked unsolved/exploded); the global boundary parity obstruction is exact and already decisive for the natural boundary. The expanded network also contains many boundary-leg `COPY3` fanout gates, each an exact local obstruction by (L1).
3. **Elliptic graph parity on established fixtures** (exact point arithmetic; generators verified to have prime order `n`):
   - `T101`: `E/F_101: y^2=x^3+59x+6`, `n=107`, `G=(78,4)`, scalar bits `b=7`. Encoding `x` bits (with `x=p=101` sentinel for infinity): even 56 / odd 51, witnesses `k=0` (even), `k=1` (odd). Encoding `x` bits + low bit of `y`: even 53 / odd 54, witnesses `k=0` (even), `k=1` (odd).
   - `T211`: `E/F_211: y^2=x^3+166x+158`, `n=227`, `G=(155,121)`, scalar bits `b=8`. `x` bits: even 119 / odd 108, witnesses `k=1` (even), `k=0` (odd). `x`+`y` low bit: even 102 / odd 125, witnesses `k=2` (even), `k=0` (odd).
   - Hence for every tested encoding the inverse graph has mixed Hamming-weight parity; by Theorem 1 no fixed `P` and no all-matchgate fixed-boundary network can represent it, even before any basis-compatibility search.

---

## 4. Planarity / crossing check

Exact planarity was tested by exhaustive rotation-system enumeration (Euler `V−E+F=2` per connected component) on the tiny arithmetic gate-incidence graphs (gate vertices, internal-edge wires; boundary legs do not affect graph planarity):

| graph | V | internal E | planar? | rotation systems checked |
|---|---:|---:|---|---:|
| `N1 XOR2+COPY2` | 2 | 1 | yes | 1/1 |
| `N2 AND+fanout` | 2 | 1 | yes | 1/1 |
| `N2b EQ4` | 2 | 1 | yes | 1/1 |
| `N3 faithful HA` | 4 | 4 | yes | 1/1 |
| `N4 full adder` | 3 | 3 | yes | 1/1 |
| `N5 faithful MUX` | 5 | 5 | yes | 1/1 |
| `N6 MUL2 lower` | 6 | 6 | yes | 1/1 |
| `N7 faithful MUL2 full` | 16 | 20 | yes | 256/256 |
| `K3,3` nonplanar control | 6 | 9 | no | 64/64 |

All tiny arithmetic networks we searched or constructed are planar, so planarization crossings are **not** the binding obstruction at these sizes; the local no-compatible-basis and global boundary-parity obstructions already trigger the stopping rule. `K3,3` (nonplanar control) exposes the crossing mechanism (needs at least one crossing/exceptional handling), but no linear-crossing lower bound for larger compiled circuits is proved here (open/partial). The compiled `E/F_3` scalar circuit's planarity was not tested.

---

## 5. What this settles and what remains open

**Settled exactly for the tested scopes.**
- Holographic `(A, A^{-T})` changes preserve the full boundary tensor; weighted local supports can change parity/support, but global boundary parity cannot.
- `COPY3` fanout with any boundary/pinned leg is impossible over every field; `EQ4` via two `COPY3` gates has zero compatible bases despite even boundary parity.
- `AND3/OR3/NAND3` require all three legs transformed over `F_3`; `HA4/MUX4` fail for all ≤3-leg subsets over `F_3` and all 4-leg assignments over `F_2,F_3`; faithful half-adder, full-adder, MUX, 2-bit multiplier lower/full fragments have no all-matchgate basis assignment over searched fields.
- `XOR2+COPY2` positive control works with all monomial edge bases and with pins.
- Unpinned tests are unsound under arbitrary boundary transforms (explicit `F_5` witness); target pins must be kept in the original basis and included in the parity test.
- `T101`, `T211`, and the complete tiny `E/F_3` scalar circuit have mixed boundary parity in all tested natural encodings.

**Open / partial / caveats.**
- Finite-field searches cover `q ≤ 11` for tiny networks; `N7` full simultaneous search (`20` internal edges) is not run; exact obstruction is used instead.
- `HA4`/`MUX4` all-4-leg non-parity-equivalence is exhaustive over `F_2` and `F_3` only; `F_5+` and a general field-independent theorem are open.
- `FA5` full 5-leg subset search is not enumerated; only `|S| ≤ 2` `F_3` counts and network-embedded searches are reported.
- Planarity of the compiled elliptic circuit and asymptotic crossing/exceptional-tensor lower bounds are not established.
- The boundary-parity theorem is for a fixed boundary and untransformed boundary basis; extra free boundary outputs can absorb parity (the boundary-port analogue of degree-1 auxiliaries), and no claim is made that every possible compiled architecture with arbitrary extra outputs is impossible.
- Exception expansion `L=2^r` is a conditional accounting identity (`m_j=2`); no counting of unavoidable exceptions for a full scalar multiplication circuit is proved asymptotically here.
- No floating-point arithmetic is used in any algebraic test; exact modular integer and `fractions.Fraction` arithmetic only; no `O(n^(1/3))`/ECDLP claim is made.

**Final decision:** negative / stopped for the holographic-transform Priority-4 route under the pre-registered stopping rule. The strongest concrete reopenings would require a different encoding whose boundary parity is structured and an arithmetic architecture with no boundary-leg fanout and locally matchgate-transformable nonlinear gates—none is demonstrated, and the tiny obstructions already block the natural constructions.

## Audit note (`HOLOGRAPHIC_TRANSFORM_AUDIT.md`, negative/stopped local+parity verdict stands)

Rerun459 lines match except runtime15.16s internal/16.25 wall vs12.06/12.43.
Verified (A,A^-T) contraction/Fraction/parity-Plucker/weighted vs EDM/F5 pin
corruption/boundary parity invariance. Independent re-enumeration COPY3 one/two
leg zero F3/5/7/11; all3 64/13824 F3; AND/OR/NAND/XOR2/COPY2/NOT2 tables;
HA4/MUX4 <=3 zero/all4 0/331776 F3,0/1296 F2; all network zeros/boundary supports
N1-N8 incl EQ4 even yet zero,N7 structure/20-edge exact obstruction, positive
XOR2+COPY2 counts; T101/T211 curve/order/parity; E/F3 add49 pairs/scalar circuit
688->1317 gates1941 edges mixed parity incl inf; ADD_MOD_3/MUL_MOD_3 truth/
expansion/mixed valid-only; planarity certs N1-N7/K3,3; cost/conditional L=2^r.
Corrections:
1. Unary-pin remark false: adjacent matrix need not be monomial; only selected
   column must have single nonzero entry.
2. N4 HA2 fixed legs are cin(input) and s(output), not two input legs.
3. Standardize sign bit vs y low bit; qualify unique preimage for x-only T101/T211.
4. Planarity wording: N8 not in loop; expanded ADD/MUL untested; N7 256/256
   means one of256 rotation systems certificate not all inspected.
5. Script Sec5a prints F5/F7/F11 two-leg COPY3 not computed there (true
   independently); report L1 precise.
6. Scalar-circuit parity omits inf flag (including still4/4); script truth check
   doesn't assert inf flag (independently correct).
7. ADD/MUL_MOD_3 printed parities use all16 inputs incl invalid11; valid9 also mixed.
8. Verdict distinguish full multiplier N7 not searched(exact obstruction) and
   local no-basis clause vs global parity obstruction.
9. Clarify exception decomposition in transformed basis; ternary matchgate
   sufficiency precision. No O(n^(1/3))/ECDLP claim.
