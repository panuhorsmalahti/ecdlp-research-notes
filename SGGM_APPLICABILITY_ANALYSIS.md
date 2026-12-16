# Formal applicability analysis of the 2026 Structured Generic-Group Model (SGGM) to ordinary prime-field ECDLP

**Date:** 16 December 2026  
**Primary source:** C. Corrigan-Gibbs, A. Henzinger, D. J. Wu, "The Structured Generic-Group Model," IACR ePrint 2026/384 (EUROCRYPT 2026), extracted text at `temp/opencode/SGGM.txt` (36-page extraction supplied for this task).  
**Related local context:** `RESEARCH_LOG.md` Sec.219-222 and `EXHAUSTION_STATUS_AND_REOPENING_CRITERIA.md`.

**Scope and caveat.** This document is a formal model-applicability and theorem-algebra analysis, with a small deterministic diagnostic script. It does **not** prove any ECDLP lower bound, does **not** give or claim an `O(n^(1/3))` ECDLP algorithm, and does **not** claim a break of any curve. Toy computations are diagnostics/controls only, never proofs.

---

## 1. Exact SGGM definitions and statements

### 1.1 Model objects (Sections 2.1-2.3, Definitions 2.1-2.4)

Let `L` be a finite label space and `⋆ : L^2 ⇀ L` a partial binary function. Labels are arbitrary bitstrings representing group elements.

- **Group-operation oracle (Definition 2.1).** For an injective labeling function `σ : Z_n → L`, `O_σ : L^2 → L` computes
  `i ← σ^{-1}(ℓ_i)`, `j ← σ^{-1}(ℓ_j)`, and returns `ℓ_{i+j mod n} = σ(i+j mod n)`; if either argument is outside `range(σ)`, it returns `⊥`.
- **Structured label space (Definition 2.2).** `(L, ⋆)` is a structured label space of order `n` if `|L| = n` and `(L, ⋆)` is a commutative monoid with unique factorization:
  - associativity where `(ℓ_1 ⋆ ℓ_2)` and `(ℓ_1 ⋆ ℓ_2) ⋆ ℓ_3` are defined (`= ℓ_1 ⋆ (ℓ_2 ⋆ ℓ_3)`),
  - commutativity (`ℓ_1 ⋆ ℓ_2 = ℓ_2 ⋆ ℓ_1`, defined iff the reverse is defined),
  - global identity: there exists `e ∈ L` with `e ⋆ ℓ = ℓ ⋆ e = ℓ` for all `ℓ ∈ L`,
  - unique factorization: a label `ℓ ≠ e` is "prime" if there are no `ℓ_1, ℓ_2 ∈ L \ {ℓ}` with `ℓ_1 ⋆ ℓ_2 = ℓ`; every label is either the identity, prime, or a unique product of primes.
  The paper remarks that more permissive variants of the label-space definition are possible.
- **Structured labeling function (Definition 2.3).** Fix a structured label space `(L, ⋆)`. A structured labeling function of order `n` is an injective `σ : Z_n → L` whose oracle agrees with `⋆` wherever `⋆` is defined on image labels: for all `ℓ_i, ℓ_j ∈ L` in `range(σ)` with `ℓ_i ⋆ ℓ_j` defined, `ℓ_i ⋆ ℓ_j = O_σ(ℓ_i, ℓ_j)`.
  (An algorithmic `(L, ⋆)`-algorithm has free access to `⋆`; evaluation of `⋆` and all computation other than group-oracle queries are free in the query-counting lower bound. Only evaluations of `O_σ` are charged as `T`.)
- **Discrete-log advantage (Definition 2.4).** For a distribution `D` over structured labeling functions over `(L, ⋆)`,
  `DLAdv_{(L,⋆)}[A, D] := Pr[ A^{O_σ}(σ(1), σ(x)) = x : σ ← D, x ←_R Z_n ]`.

### 1.2 Constrained labels and `δ` (Definition 3.1)

For a structured label space `(L, ⋆)` and `ℓ ∈ L`, label `ℓ` is **constrained by star** if either:

- **(a)** there exists a **non-identity** element `ℓ'` (i.e., `ℓ' ≠ e`) such that `ℓ ⋆ ℓ'` is defined; **or**
- **(b)** there exist labels `ℓ_1, ℓ_2 ≠ ℓ` such that `ℓ_1 ⋆ ℓ_2 = ℓ` (with `ℓ_1 ⋆ ℓ_2` defined).

Let `C = C_a ∪ C_b` be the set of constrained labels and define the fraction
`δ := |C| / |L|` (for Theorem 3.2, `|L| = n`; see size caveat in Sec. 1.6).

**Exact Definition-3.1 consequences (verified in the toy script):**

1. An operand `ℓ` of an identity pair `e ⋆ ℓ = ℓ` is **not** constrained by (a) via that pair, because the partner `e` is the identity, and is **not** constrained by (b), because one factor equals the product `ℓ`. Only the identity label `e` itself is constrained by an identity row `e ⋆ ℓ = ℓ` (take `ℓ' = ℓ` non-identity in (a)).
2. A product `ℓ_1 ⋆ ℓ_2 = ℓ` with `ℓ_1 = ℓ` or `ℓ_2 = ℓ` does **not** trigger (b) for `ℓ`; a factor equal to the product is excluded by `ℓ_1, ℓ_2 ≠ ℓ`. (It may still trigger (a) for an operand if the other operand is non-identity.)
3. For a commutative star, every non-identity label that is an operand of any defined non-identity pair is in (a), and every product of two labels distinct from the product is in (b). In non-commutative synthetic tests the ordered-pair orientation matters for (a); the exact decomposition in the script follows Definition 3.1 literally.

### 1.3 Theorem 3.2 (no preprocessing), exact statement

> **Theorem 3.2.** Let `(L, ⋆)` be a structured label space such that there exists at least one structured labeling function of order `n` over `(L, ⋆)`. Let `δ` denote the fraction of elements in `L` constrained by `⋆` in the sense of Definition 3.1, and let `q` be the largest prime divisor of `n`. Then there exists a distribution `D` over structured labeling functions such that for all `T`-query discrete-log algorithms `A` in the `(L, ⋆)`-structured generic-group model,
>
> `DLAdv_{(L,⋆)}[A, D] ≤ δ n (3T + 2) / q + (3T + 1)^2 / q + 1 / n.`

Notes on the exact statement:

- The theorem's order parameter is `n` (the group order), with `q` the largest prime divisor of `n`; it is **not** restricted to prime `n`. The abstract/summary uses prime order `q`; the stated theorem has both `n` and `q`. For **prime order** `n = q = N` (the ECDLP case here), `δ n / q = δ`, and the bound simplifies exactly to
  `DLAdv ≤ δ(3T + 2) + (3T + 1)^2 / N + 1 / N = δ(3T + 2) + ((3T + 1)^2 + 1) / N`.
- Hypothesis **"there exists at least one structured labeling function of order `n`"** is substantive: a partial binary function `⋆` that cannot agree with cyclic group addition for any labeling is outside the theorem (positive/negative brute-force controls in Section 4 of the script).
- The proof's hard distribution `D` fixes `σ^{-1}(ℓ) := σ_0^{-1}(ℓ)` on all constrained labels and assigns random unused `Z_n` values to unconstrained labels (Hybrid 1/2); the proof uses the existence of `σ_0`, agreement, and the constrained set. The bound is information-theoretic and does not assume the algorithm is computationally bounded beyond the `T` group-oracle-query count.

### 1.4 Preprocessing Theorem B.1, exact statement

Definitions B.1-B.2: a preprocessing algorithm `(A_0, A_1)` has offline `A_0(σ)` outputting an `S`-bit advice string (with arbitrary offline oracle access), and online `A_1(st, σ(x))` making at most `T` group-operation-oracle queries; it `p`-solves DL with respect to `D` if
`Pr[ A_1^{O_σ}(st, σ(x)) = x : σ ←_R D, st ← A_0(σ), x ←_R Z_n ] ≥ p`.

> **Theorem B.1.** Let `(L, ⋆)` be a structured label space of size at least `q` such that there exists at least one structured labeling function of prime order `q` over `(L, ⋆)`. Let `δ` denote the fraction of elements in `L` constrained by `⋆` (Definition 3.1). Then there exists a distribution `D` over structured labeling functions such that all algorithms `A` in the `(L, ⋆)`-structured generic-group model of order `q`, using space `S` and time `T`, have discrete-log advantage at most
>
> `DLAdv_{(L,⋆)}[A, D] ≤ Õ( S T^2 / q + δ T ).`
>
> Here `Õ(·)` hides logarithmic factors in `q`; the theorem is stated for prime order `q` (composite extension called standard).

Proof-side conditions/caveats from Appendix B.3:

- Lemma B.4 assumes `k T = o(ε q / log q)` where `k` is the number of constrained labels; the proof of Theorem B.1 notes this is `δ T = o(1 / log q)` (since `k = δ q`), and says if `δ T = ω(1 / log q)` the theorem holds trivially. The compression bound is `log((q-k)!) + S - ε q / (Õ(T^2)) + k/(16T) + O(1)` (in the displayed final form `log(q-k)! + S - εq/Õ(T^2) + δq/T + O(1)`), leading to `ε ≤ Õ(S T^2/q + δ T)`.
- Setting `S = O(1)` "recovers the plain structured generic-group model" per the text, but `Õ` hides logs and no explicit constants are given in B.1, unlike Theorem 3.2.
- Theorems B.5/B.4 show the `ST^2/q + δT` tradeoff is tight up to logs for a synthetic star.

### 1.5 Formal edge cases/caveats in the definitions (relevant to applications)

These do not change the ECDLP conclusion, but matter for exact restatement and tools:

1. **Identity row vs. "⋆ defined nowhere."** Definition 2.2's global identity requires `e ⋆ ℓ = ℓ ⋆ e = ℓ` for all `ℓ ∈ L`, so `⋆` cannot literally be empty on a structured label space. With only `e ⋆ ℓ` and `ℓ ⋆ e` defined, Definition 3.1 constrains exactly `e`, giving `δ = 1/n`, not `0`. For prime `n = q`, this yields `δ(3T+2) + ((3T+1)^2+1)/q = (3T+2)/q + ... = O(T^2/q)`; the extra `O(T/q)` term is harmless for `T = o(q)` and still gives the `Ω(√q)` generic bound. The paper's Fig. 1(a)/text "⋆ defined nowhere" is informal; if one uses an empty star, `δ=0` and the standard `(3T+1)^2/q+1/n` bound is recovered, but the empty star is not a Definition-2.2 monoid.
2. **Unique factorization vs. full finite group.** A total group operation on a cyclic group of prime order `N ≥ 3` has no primes in the sense of Definition 2.2 (every non-identity element is a product of two labels distinct from it), so the "concrete group" extreme is not literally a unique-factorization monoid under Definition 2.2. The proof of Theorem 3.2 does not use unique factorization or associativity of `⋆`; it uses only agreement plus the constrained-label count and the identity-row behavior under permutations. The paper explicitly permits permissive variants of the label-space definition.
3. **Label-space size in Theorem B.1.** Theorem B.1 says `|L| ≥ q`, while the proof replaces `k` by `δ q`. If `|L| > q`, then `k = δ |L|`, so the parameter entering the bound should be `k/q` (or `δ` should be normalized to `q`); with `|L| = q` these coincide. Theorem 3.2's proof pre-populates at most `δ n` constrained values, consistent with `|L| = n`. For prime-order ECDLP we take `|L| = N = q`, where the point is moot.
4. **`δ` counts labels touched by `⋆`, not "fraction of group elements whose coordinates are easy."** This distinction is central in Section 3.

---

## 2. Theorem algebra checked

### 2.1 Prime-order simplification and exact advantage threshold

For prime-order `n = q = N` (ECDLP group order prime):

`Adv ≤ f_{δ,N}(T) := δ(3T + 2) + ((3T + 1)^2 + 1) / N`.

`f_{δ,N}(T)` is strictly increasing in `T ≥ 0` and in `δ ≥ 0`. For target constant advantage `ε ∈ (0,1]` (e.g., `ε = 1/3` or `1/2`), `Adv ≥ ε` implies `f_{δ,N}(T) ≥ ε`, i.e. `T ≥ T_crit(δ,N,ε)`, the smallest nonnegative integer with `f ≥ ε`; equivalently the exact root of the quadratic `(9/N)T^2 + (3δ + 6/N)T + (2δ + 2/N - ε) = 0`.

**Explicit constant lower bound (valid for `T ≥ 1`).** Using `3T + 2 ≤ 5T` and `(3T + 1)^2 + 1 = 9T^2 + 6T + 2 ≤ 17T^2` for `T ≥ 1`, if `T < min{ ε/(10δ), sqrt(ε N / 34) }` then

`f_{δ,N}(T) ≤ 5δT + 17T^2/N < ε/2 + ε/2 = ε`,

a contradiction to `Adv ≥ ε`. Hence

> **`Adv ≥ ε` (constant `ε>0`, prime `N`, `T≥1`) implies `T ≥ min{ ε/(10δ), sqrt(ε N / 34) } = Ω(min{1/δ, sqrt(N)})`.**

A tighter split bound using the two nonnegative terms: at least one of `δ(3T+2) ≥ ε/2` or `((3T+1)^2+1)/N ≥ ε/2` holds, so

`T ≥ min{ ε/(6δ) - 2/3, ( sqrt(ε N / 2 - 1) - 1 ) / 3 }`.

The script checks both against exact `T_crit` for `N ∈ {101, 1009, 1000003, 1000000007, 2^61 - 1}` and `δ` values; all pass. Example: `N=101, δ=1/101, ε=1/2` gives `f(1)=22/101 < 1/2`, `f(2)=58/101 > 1/2`, so `T_crit=2` and the explicit bound is `1.2187`, consistent with `T_crit ≥ 1.2187`.

**General composite `n`, largest prime divisor `q`.** The exact theorem has the linear coefficient `δ n (3T+2)/q`, not `δ(3T+2)`. For constant advantage it gives `T = Ω(min{ sqrt(q), q/(nδ) })` (with the exact quadratic/caveat that `q` may be much smaller than `n`). The paper's `Ω(min{√q,1/δ})` statement is for prime order (where `n=q`); for composite `n`, `n/q` weakens the `1/δ` side unless `q = Θ(n)`. The script includes the `n=46, q=23` check showing the `n/q=2` factor.

### 2.2 What `δ` threshold means at `T ≈ N^(1/3)`

Solving `f_{δ,N}(T) = ε` for `δ`:

`δ_max(T; ε, N) = [ ε - ((3T + 1)^2 + 1)/N ] / (3T + 2)`.

For `δ > δ_max(T)`, `f_{δ,N}(T) > ε`: the theorem gives **no** constant-advantage lower bound at that `T` (the bound exceeds the target advantage and is vacuous at `ε`). For `T = Θ(N^(1/3))`, `(3T+1)^2/N = O(N^(-1/3))`, so

`δ_max(T) = (ε + O(N^(-1/3))) / (3T) ~ ε/(3T) = (ε/3) N^(-1/3)`,

and the corresponding constrained-label count is

`m_max = δ_max N ~ (ε/3) N^(2/3)`.

Thus at `T ~ N^(1/3)`, a star must constrain only `O(N^(2/3))` labels to be within reach of a constant-advantage contradiction; any star constraining `ω(N^(2/3))` labels has `δ T → ∞` and the theorem's linear term alone exceeds `ε` (no contradiction). Numerical values from the script (`ε=1/2`, `T=ceil(N^(1/3))`):

| `N` | `T` | `δ_max` | `δ_max·T` | `m_max = δ_max N` |
|---|---:|---:|---:|---:|
| `1000003` | 101 | `1.3363e-3` | 0.1350 | `1.336e3` |
| `1000000007` | 1001 | `1.6339e-4` | 0.1636 | `1.634e5` |
| `2^61 - 1` | 1321123 | `1.2615e-7` | 0.1667 | `2.909e11` (≈ `N^(2/3)/6`) |

The script verifies `f(delta_thresh*0.99) < 1/2 < f(delta_thresh*1.01)` at these points.

### 2.3 Preprocessing Theorem B.1 algebra

With `DLAdv ≤ Õ(S T^2/q + δT)`, for constant `ε` and ignoring the hidden polylogarithms, if `T < min{ ε/(2δ), sqrt(ε q / (2S)) }` then the proxy `S T^2/q + δT < ε`. Hence, up to `polylog(q)` factors,

`T = Ω( min{ 1/δ, sqrt(q/S) } )` (more precisely `sqrt(q/(S·polylog(q)))` on the square-root branch; `S` is the advice bit length, not a space bound in words).

The script verifies the proxy split on a grid. Important caveats: `Õ` hides `log q` factors, so B.1 alone does not give the sharp explicit constants of Theorem 3.2; the proof's compression regime requires `kT = o(εq/log q)` and `δT = o(1/log q)` (otherwise the theorem is trivial); and the proof targets prime order `q`. If `S` can be large (e.g., subexponential advice), the `sqrt(q/S)` term shrinks, which is why preprocessing tradeoffs must be stated with `S`.

---

## 3. Applicability to ordinary prime-field ECDLP

### 3.1 Setting

Let `E/F_p` be an elliptic curve over a prime field `F_p`, with `#E(F_p) = N` prime and `N ~ p` (Hasse: `|N - (p+1)| ≤ 2√p`; `N` can be slightly below or above `p`, e.g., the toy curve `p=41, N=53`). Let `P` generate `E(F_p)` and `Q = xP` be the ECDLP challenge. An affine non-identity point is represented by coordinates `(x_P, y_P) ∈ F_p^2` (or compressed `x` plus sign, projective coordinates, etc.); `O` is the point at infinity. The SGGM group order is `n = q = N` (prime), so the simplified Theorem 3.2 applies if a structured label space `(L, ⋆)` of order `N` and an admissible `σ_0 : Z_N → L` exist.

The natural label space has one opaque label `ℓ_P` per point `P ∈ E(F_p)` (`|L| = N`). An admissible `⋆` must satisfy `ℓ_P ⋆ ℓ_Q = ℓ_{P+Q}` whenever `⋆` is defined on two image labels, and `(L, ⋆)` must be a monoid (in the strict Definition 2.2 sense; or a permissive variant justified separately).

### 3.2 (a) Generic group star

Take arbitrary distinct labels `{ℓ_P}` and define only the identity row/column: `ℓ_O ⋆ ℓ_P = ℓ_P ⋆ ℓ_O = ℓ_P` for all `P`, and define no non-identity pairs. This is the generic-group extreme (up to the formal identity-row point above).

- Exact constrained set per Definition 3.1: `C = {ℓ_O}`; every non-identity `ℓ_P` is unconstrained: (a) fails because the only defined partner is the identity `ℓ_O`; (b) fails because every defined product has one factor equal to the product. Hence `δ = 1/N`.
- Prime-order Theorem 3.2 bound becomes `Adv ≤ (3T+2)/N + ((3T+1)^2+1)/N = O(T^2/N)` for `T≥1`; constant advantage gives `T = Ω(√N)` (with the explicit `sqrt(εN/34)` bound above). The extra `(3T+2)/N` term is negligible for `T = o(N)`.
- If one instead uses an empty star (outside strict Def. 2.2), `δ = 0` and the standard Shoup/Nechaev-type `T^2/N + 1/N` bound is recovered. Either way: generic algorithms need `Ω(√N)` group operations; an `O(N^(1/3))` generic algorithm is excluded. This is the known GGM constraint, not new.

The script verifies the exact Definition-3.1 decomposition (`C_a={0}, C_b=∅`) for the identity-only star on a 5-label space.

### 3.3 (b) Candidate stars for point lifts, small integers, small x-coordinates, and elliptic-curve points

#### 3.3.1 No natural "integer multiplication/small integers" star on E(F_p)

In `Z_p^*` (SGGM Section 5.1), group elements are integers in `1..p-1`, the group law is integer multiplication mod `p`, and `⋆_small B` is defined when the **integer** product `i·j ≤ B`; the output label `ℓ_{ij}` agrees with group multiplication because `ij` as an integer equals `ij mod p` when `ij ≤ B < p`. This works only because the group operation is multiplication of residues.

For `E(F_p)`, the group operation is elliptic addition, not coordinatewise integer multiplication or addition:

`x(P+Q) = ((y_Q - y_P)/(x_Q - x_P))^2 - x_P - x_Q` (for `P ≠ ±Q`), with `y`-coordinate rational too, and `P + (-P) = O`.

Trying to define, for example, a star on labels by `ℓ_P ⋆ ℓ_Q = ℓ_R` where `x_R = x_P x_Q` (or `x_P + x_Q` as integers) **fails the agreement condition** for generic `E`: `x(P+Q)` depends on both `x` and `y` through a rational map and is not a function of `x_P x_Q`. There is no ring homomorphism from `F_p` (or integer coordinate multiplication) to the elliptic curve group law. The hypothesis "there exists at least one structured labeling function `σ_0`" fails (unless one manufactures `⋆` directly from the group law on pairs, which is the box/dense stars below). The brute-force `Z_5` negative control (`1⋆1=1`) illustrates that an arbitrary plausible-looking star may admit **zero** compatible labelings.

#### 3.3.2 Small-x-coordinate box stars (candidate coordinate stars)

Because `x(P)` lies in `F_p`, identify its canonical integer representative in `{0,...,p-1}` and let `S_B := {P ∈ E(F_p)\{O} : x(P) < B}` for an integer threshold `B ∈ [1,p]`. Two concrete diagnostic candidate stars on `L = E(F_p)` (identity `ℓ_O`):

1. **Closed-box star `⋆^cl_B`:** for non-identity `P,Q`, define `P ⋆^cl_B Q := P+Q` when `x(P), x(Q), x(P+Q) < B` (and `P+Q ≠ O`), plus the identity row/column. Pairs with `P + Q = O` are left undefined in the toy implementation (one could alternatively define them to `O`; see monoid caveat).
2. **Input-box star `⋆^in_B`:** for non-identity `P,Q`, define `P ⋆^in_B Q := P+Q` whenever `x(P), x(Q) < B` and `P+Q ≠ O`, regardless of whether `x(P+Q) < B`, plus identity row/column.

Both stars agree with elliptic addition by construction, so every labeling `σ` is an admissible agreement labeling at the defined pairs. Their constrained-label fractions per Definition 3.1 are:

- For `⋆^cl_B`: every constrained non-identity label is an operand or product of a non-identity defined pair, hence has `x < B`; thus
  `C ⊆ {O} ∪ S_B`, and `δ_cl(B) ≤ (1 + |S_B|)/N ≤ (1 + 2B)/N` because for each of the `B` possible x-values there are at most two y-values in `F_p` (and `|S_B| ≤ p` as well; for `B = p`, `|S_B| = N-1` and the bound is `1`). More precisely `|S_B|` is at most `min(2B, N-1)`, and in the toy curve `|S_B| ≤ 2B` holds for every tested `B`. (For a random curve the average number of `y` per `x` is `1`, so typically `|S_B| ≈ B`, but the rigorous deterministic bound is `2B`.)
- For `⋆^in_B`: outputs outside `S_B` can be constrained by case (b) if both factors differ from the output. Thus
  `C ⊆ {O} ∪ S_B ∪ (S_B + S_B)` (restricted to non-identity outputs; `P + Q = O` may be undefined/identity), giving `δ_in(B) ≤ (1 + min(N-1,2B) + min(N, |S_B|^2))/N ≤ (1 + 2B + min(N,4B^2))/N`. In the toy curve, `δ_in` already reaches `1` at `B=14` (`N=53`) because sums of box points cover all labels.

The deterministic bound for `⋆^cl_B` gives, for prime `N` and constant `ε`, Theorem 3.2 implies (if `δ = (1+2B)/N` is used as an upper bound; the exact δ may be smaller, which only strengthens the lower bound):

`T = Ω( min{ √N, N/(1+2B) } )`.

Comparison with the `N^(1/3)` target (take `B = N^α`, ignoring `+1` and constants):

| Threshold `B` | Constrained labels bound | `1/δ ≥ N/(1+2B)` | SGGM conclusion for `T ~ N^(1/3)` |
|---|---|---|---|
| `B = N^α`, `0 < α < 2/3` | `≲ 2N^α = o(N^(2/3))` | `≳ N^(1-α) >> N^(1/3)` | Bound `>> N^(1/3)`; rules out a `T = N^(1/3)` algorithm whose only non-generic structure is this star. (E.g., `B=N^(1/3)` gives `Ω(N^(2/3))`.) |
| `B = c N^(2/3)` | `≲ 2c N^(2/3)` | `≈ N^(1/3)/(2c)` | Boundary `1/δ = Θ(N^(1/3))`; constant factors determine whether bound is `> ε` or `< ε`. At `T=ceil(N^(1/3))`, `δ T ≈ 2c`; the linear term exceeds `ε` as soon as `2c ≳ ε/3` (exact `δ_max` formula above). |
| `B ≫ N^(2/3)` (e.g. `B=Θ(N)`) | `ω(N^(2/3))`, up to `N` | `o(N^(1/3))`, down to `O(1)` | Bound below `N^(1/3)` or vacuous; **no contradiction** to an `N^(1/3)` algorithm using this star. |
| `B = p` (`⋆^cl` with inverse pairs ignored) | toy `δ=1` at `B=p`; dense | `1` (`1/δ=1`) | No nonconstant lower bound; if full addition table, `δ=1`, bound `≥ 1` for `T≥1` (vacuous). |

**Formal monoid caveat (verified in toy).** `⋆^cl_B` satisfies identity and commutativity, but **associativity fails** once the box contains a point `P`, its inverse `-P` (same `x`), and a cancellation chain: on the toy curve `E/F_41` (`N=53`), `(7,1) ⋆ (7,1)` is defined and then its product `⋆ (7,40)` is defined, while `(7,1) ⋆ (7,40)` is undefined (inverse pair `P + (-P)=O`), violating the left-chain associativity condition. This starts at `B=10` (5 of 11 tested `B` values). Including inverse pairs produces `O` and then creates further associativity failures along the global identity row for labels outside the box; in a finite group, cancellation/torsion makes sparse coordinate boxes hard to make into literal Definition-2.2 monoids. Thus `⋆^cl_B` is a **diagnostic constrained-set construction**, not literally a strict structured label space at those `B`; a formal SGGM application would need a permissive variant (the paper permits variants) or a modified domain avoiding cancellation. Importantly, the proof of Theorem 3.2 does not use associativity/UF—it only uses agreement and the constrained count—so the `δ` calculation identifies the real bottleneck, but strict applicability as stated is not automatic. At `B=p`, the full addition star has no prime labels for `N=53` (`UF` fails under strict Def. 2.2), another manifestation of the unique-factorization vs finite-group issue. The additive small-sum toy stars (`Z_N` with integer index labels, no wrap) *do* satisfy all monoid and UF checks, showing the axioms are satisfiable for sparse stars that avoid cancellation.

**Important non-monotonicity/diagnostic from the toy.** For tiny `B` on the toy curve (`B ≤ 8`), almost no nonidentity pair closes inside the box, so the exact constrained set is just `{O}` (`δ=1/53`) even though `|S_B| = 2,4,8`; at `B=10`, `δ=5/53`; at `B=14`, `δ=15/53`; at `B=41`, `δ=1`. Thus the deterministic count bound `(1+2B)/N` is an upper bound, often far from exact at tiny sizes; for cryptographic curves the number of points in the x-box is the relevant count, and the worst-case bound gives the rigorous conditional statement. The toy also shows that finite-size constants make the theorem vacuous at very small `N` (`N=53`: even `δ=1/N` has RHS `>1` at `T=2`), so the toy is diagnostic only.

#### 3.3.3 What the paper actually proves for lifts / "elliptic-curve points"

In the supplied extracted text (36 pages):

- **Section 5.1, Model 1** proves Corollary 5.1 for `Z_p^*` with `⋆^{small B}` (integers multiply freely if integer product `≤ B`): `DLAdv ≤ O(BT/q + T^2/q)` for `n=p-1`, `q` largest prime divisor of `p-1`, hence `T = Ω(min{q/B, √q})`. The proof states `⋆^{small B}` is defined on at most a `δ = B/p` fraction of labels; the toy script verifies the exact constrained count is `|C| = 1 + max(0,⌊B/2⌋-1) + #{composite k ∈ (B/2, B]}` (for labels `1..p-1`, identity row added, `B ≤ p-1`), which is `≤ B`; `B/(p-1)` is a valid upper bound, not exact. (E.g., `p=47, B=10`: exact `|C|=9`, `δ=9/46`; `B=46`: `|C|=41`, `δ=41/46`.)
- **Section 5.1, Model 2 / Corollary 5.3** proves a smooth-integer star bound for `Z_p^*`; **Section 5.2 / Corollaries 5.5-5.6** prove smooth-polynomial stars over `F_{2^n}^*` with matching index-calculus upper bounds.
- **Section 5.3 "Other applications"** explicitly lists algorithms "that we have not yet attempted to model," including "special-case algorithms for elliptic-curve discrete log [69]" (Smart's anomalous-curve attack), and says "We expect that extensions to the structured generic-group model will be able to capture many of these." The abstract mentions similar bounds against algorithms exploiting "elliptic-curve points," but the supplied body does **not** state or prove an explicit ordinary prime-field ECDLP coordinate-star theorem. Therefore one cannot cite SGGM 2026/384 as already giving a lower bound against prime-field coordinate ECDLP algorithms; our analysis of candidate stars is an applicability assessment of the definitions, not a result from the paper.
- Even for `Z_p^*`, the lift is via the ring/group representation (`g^i mod p` as an integer in `Z_p^*`) and integer factorization, not via elliptic curve coefficients or rational maps. For ordinary `E(F_p)` no analogous factorable lift of generic points into small integers/smooth objects is known; that absence is exactly the index-calculus barrier for generic elliptic curves.

#### 3.3.4 Dense/full coordinate star

If one lets `⋆` be elliptic addition on all pairs of image labels (or all non-inverse pairs plus identity), then every label is constrained (`δ = 1` for prime `N`): for any `P`, choosing `Q ≠ O,-P` gives a defined non-identity pair (`P` in (a)); every nonidentity `P` is a sum of two labels not equal to `P` for `N ≥ 5`, so in (b) as well. Theorem 3.2's linear term is `δ(3T+2) = 3T+2`, so for any `T ≥ 0` the RHS is `> 1` (for `T=0`, `2δ+2/N > 1` if `δ=1`), hence the advantage bound is vacuous: `1/δ = 1`, no asymptotic lower bound. The full star also fails strict unique factorization for prime `N ≥ 3` (no primes), and is a total group monoid rather than a unique-factorization monoid; this is consistent with the paper's "concrete group is easy information-theoretically" remark but is not a literal Def.-2.2 instance. In any case, allowing `δ = Θ(1)` leaves SGGM with no nontrivial lower bound.

### 3.4 (c) Actual field-coordinate arithmetic in `F_p`

A coordinate-aware ECDLP algorithm (e.g., Semaev summation-polynomial/Gröbner methods, coordinate index calculus, rational-map algorithms, algebraic decision trees over `F_p`) takes affine coordinates `(x_P, y_P) ∈ F_p^2` and performs field operations:

- extraction of `x_P` and `y_P` from a point label,
- field addition/subtraction, multiplication, division/inversion, multiplication by curve constants `A,B`,
- equality/zero tests, comparisons/branching (algebraic decision trees), and evaluation of rational maps (point addition/doubling formulas, Semaev polynomials, etc.),
- possibly solving polynomial systems over `F_p`.

SGGM's `⋆` is only a single free partial binary function `L × L ⇀ L` on the same label set `L` of group elements. It is **not** arbitrary field operations:

1. **Type/sorting mismatch.** `+_{F_p}, ×_{F_p} : F_p × F_p → F_p` act on field elements; `⋆` acts on group-element labels `L × L → L`. In Theorem 3.2 with `|L|=N`, the labels are in bijection with `E(F_p)` via `σ`; `⋆` outputs a group-element label and must agree with group addition on image operands. It cannot output an intermediate field element like `x_P + x_Q` or `λ = (y_Q-y_P)/(x_Q-x_P)` (not a group point) as a separate sort, nor can it extract `x` and `y` as two independent field labels.
2. **One operation, not a ring/circuit.** Even a single field operation cannot be represented by `⋆` on the `N` point labels; two operations `+` and `×` are different binary functions, and the algorithm needs constants, inversions, equality/zero tests, and branching. A commutative monoid with unique factorization cannot encode the ring structure of `F_p` on `N` point labels. Allowing `⋆` to be a full addition table on points gives only group addition, which is already available via `O_σ`—`⋆` is then just free group operations, `δ=1`, and no field arithmetic.
3. **Auxiliary labels do not fix the gap.** One might try `|L| > N` with auxiliary labels representing all `p` field elements and define `⋆` on them to compute `+` and `×`. But (i) `⋆` is only one binary operation, so one cannot have both field addition and multiplication (unless one encodes a ring term algebra with tags, which still constrains essentially all field labels); (ii) all `p` field labels participating in dense field operations are constrained by Definition 3.1 (field addition `a ⋆ b = a+b` with nonidentity partner constrains every `a`), so with the `N` group labels plus `Θ(p)` field labels in `L`, `δ = |C|/|L|` is `Θ(p/(N+Θ(p))) = Θ(1)` for `N~p`, giving `1/δ = O(1)` and a vacuous SGGM bound. Padding `L` with unused labels to dilute `δ` is artificial and would still leave the algorithm's actual coordinate operations outside a single local binary star's constraints; the theorem's hard distribution randomizes unconstrained group labels, not the field-coordinate relations.
4. **Rational maps and branching.** Point addition/doubling formulas are rational maps of degree `Θ(1)` in `x,y` with exceptional branches (`x_P = x_Q`, `P = -Q`, denominator zero); evaluating them uses several field multiplications/inversions and equality tests. The SGGM lower bound only charges oracle calls and treats all other computation on labels as free; the formal model's lower-bound argument relies on labels revealing information only via `O_σ` and `⋆`. A coordinate algorithm obtains information through the bit representation/field arithmetic of coordinates, which is not a partial binary group-agreement function `⋆` on the point-label set. In particular, a rational map `R(x_P,y_P)` or solving a Semaev system is not a star-constrained group-operation shortcut; it is an arithmetic circuit/algebraic computation over `F_p`.
5. **Could one encode the rational map as `⋆` on a tiny subset?** Defining `P ⋆ Q = P+Q` on selected pairs is just a sparse group-addition star (the small-x box stars above); it does not give the algorithm free field arithmetic—it only gives free group additions on those pairs. Conversely, field arithmetic on coordinates of *all* points is dense (`δ=Θ(1)` / not expressible as a point-label star). Thus SGGM does not cover algorithms using `x,y` additions/multiplications or rational maps: either the model omits those operations entirely (the star only captures group-addition shortcuts on a small fraction of labels), or one attempts to add them as structure, at which point `δ` is not small and the theorem is vacuous.

### 3.5 Exactly what a coordinate algorithm exploiting more than `δ` fraction evades

Let `T` be the group-oracle query budget and `ε` the target advantage. For prime order `N`, Theorem 3.2 can rule out constant-advantage algorithms only within the regime

`δ(3T + 2) + ((3T + 1)^2 + 1)/N < ε` (indeed to contradict `Adv ≥ ε` one needs `f_{δ,N}(T) < ε`; the sharp threshold is `δ < δ_max(T;ε,N)` above).

- At `T = Θ(N^(1/3))`, the theorem is non-vacuous only for `δ ≲ (ε/3) N^(-1/3)`, i.e. at most `m ≲ (ε/3) N^(2/3)` constrained labels.
- A coordinate algorithm whose non-generic structure requires free `⋆` relations on any `ω(N^(2/3))` labels (in particular `Θ(N)` labels, `δ=Θ(1)`, or full coordinate access) has `δT = ω(1)`; its linear term alone makes the RHS `> ε` (for large enough `N`, `>1` at `δ=1`), so the theorem yields no contradiction. This is the precise sense in which it "evades" the SGGM bound: not that SGGM proves it works, but that SGGM's hypothesis/bound is vacuous for it.
- An algorithm that uses actual field `+, ×`, inversion, comparisons, and rational maps on coordinates is not a `(L, ⋆)`-algorithm of the modeled form at all (unless the auxiliary-label construction above is used, which gives `δ=Θ(1)` or `δ=1` and no bound). It therefore lies outside SGGM's lower-bound theorem; the theorem says nothing about it.
- For small-x box stars specifically: if `B = c N^(2/3)` with `c` below the exact `δ_max` threshold, the star has `δ ≈ 2c N^(-1/3)` and yields `T = Ω(N^(1/3))` (a constant-factor statement); if `B` is larger than `~ (ε/6) N^(2/3)` in the deterministic bound `δ ≤ (1+2B)/N`, then `δ > δ_max` at `T=N^(1/3)` and the bound is vacuous. To get a *super*-`N^(1/3)` lower bound from a small-x box, one needs `B = o(N^(2/3))`, i.e. the algorithm restricted to a strictly sub-`N^(2/3)` coordinate box. A coordinate algorithm using a constant fraction of x-coordinates or all coordinates is completely outside the useful range.

---

## 4. Toy/diagnostic verification summary

**Command (run from `workspace`, exit code 0):**

```powershell
cmd /c "python sggm_applicability_toy.py > sggm_applicability_output.txt 2>&1"
```

- Script prints elapsed `0.081 s` (internal `time.perf_counter`); wall-clock measured `0.204 s` in the delivered run. Deterministic: no randomness, no external dependencies (Python 3.13.14, standard library only). Far below 2 minutes.
- Output saved verbatim in `sggm_applicability_output.txt`.
- All checks are finite diagnostics/controls, **not** a proof of any asymptotic lower bound or ECDLP claim.

What the script verifies:

1. **Theorem algebra (Sec. 1 of script).** Exact prime-order RHS `δ(3T+2)+((3T+1)^2+1)/N`; strict monotonicity in `T` and `δ`; `T_crit` by exact binary search for `N ∈ {101,1009,1000003,1000000007,2^61-1}`; explicit constant lower bounds `min{ε/(10δ),√(εN/34)}` and tighter split bound verified against `T_crit` for `ε=1/2`; exact `δ_max(T)` at `T=ceil(N^(1/3))` verified with direct RHS evaluation (table in Sec. 2.2); composite `n=46,q=23` factor check; Theorem B.1 proxy split check (`S T^2/q + δT < ε` below both thresholds).
2. **Definition 3.1 exact tests (Sec. 2 of script).** Optimized `C_a,C_b` decomposition equals naive definition on synthetic stars and edge cases:
   - empty star: `C=∅`, `δ=0`;
   - identity-only star on 5 labels: `C_a={0}`, `C_b=∅`, `δ=1/5`; nonidentity label `1` has no nonidentity partner and is not produced by a pair with both factors ≠1;
   - one nonidentity pair `1⋆2=3` (both orientations) + identity: `C={0,1,2,3}`, `|C_a|=3`, `|C_b|=1`, `δ=4/5`;
   - product-equals-operand `1⋆2=1,2⋆1=1`: `C={0,1,2}`, `|C_a|=3`, `|C_b|=0` (case (b) excludes factor equal to product);
   - asymmetric one-sided `1⋆2=1`: `C={0,1}` (`|C_a|=2`, `|C_b|=0`), checking ordered-pair orientation and nonidentity requirement.
3. **Tiny additive small-sum stars on `Z_N` (Sec. 3 of script).** Labels `0..N-1`, identity `0`, `0⋆j=j`, and `i⋆j=i+j` if `i,j≥1` and integer sum `i+j < B`. Exhaustive for prime `N ∈ {5,7,11,13,17,19,23,29,31}` and every `B=1..N`: agreement `output=(i+j) mod N`; exact constrained count `|C|=1` for `B≤2` and `|C|=B` for `3≤B≤N`, so `δ=B/N` (`δ=1/N` for `B≤2`). For `N=31`, selected `B`: monoid identity/commutativity/associativity all true; unique factorization exact check all true (primes are `1` and labels `≥B`; composites factor uniquely into copies of prime `1`). Threshold illustration at `N=1000003, T=101`: `δ_thresh≈1.336e-3` (`B≈1336`); `B=10,100,1000` give RHS `<0.5`; `B=3300,10000,100000` give RHS `>0.5` (vacuous at `ε=1/2`). Tiny cases show finite-size vacuity: for `N=53`, `δ=1/53` gives RHS `T=0..3 = [0.0755,0.4151,1.0943,2.1132]`; `N=5` even `δ=1/5` gives `0.8` at `T=0` and `>1` by `T=1`.
4. **Paper Model 1 multiplicative small-integer star on `F_47^*` (Sec. 4 of script).** `p=47`, order `n=46`, largest prime divisor `q=23`; identity row added (paper's definition omits identity row for products `>B`, a formal minor gap). Exact constrained counts for selected `B`: e.g., `B=10 → |C|=9, δ=9/46` vs paper's upper bound `B/46=10/46`; `B=23 → 19/46` vs `1/2`; `B=46 → 41/46` vs `1`. Exact formula verified: `|C|=1+max(0,⌊B/2⌋-1)+#{composite k ∈ (B/2,B]}≤B`; monoid axioms and UF pass (selected `B`). This is a positive control matching the paper's application.
5. **Tiny prime-order elliptic curve `E/F_41` (Sec. 5 of script).** Curve `y^2=x^3+x+20`, `#E(F_41)=53` prime, `N=53>p=41`; closure of affine addition verified for all `53^2` pairs; basepoint `(0,15)` has order `53`. Closed-box `⋆^cl_B`: exact `|C|,δ` table for `B=1,...,41`: e.g., `B=1..8`: `δ=1/53`; `B=10: δ=5/53`; `B=14: δ=15/53`; `B=20: δ=23/53`; `B=30: δ=39/53`; `B=41: δ=1`. Identity and commutativity hold for all tested `B`; **associativity fails for 5/11 tested `B`**, first at `B=10` with witness `((7,1),(7,1),(7,40))` (inverse pair cancellation; see Sec. 3.3.2). Input-box `⋆^in_B`: `B=4 → 13/53`, `B=8 → 37/53`, `B=10 → 39/53`, `B=14,20,30 → 1`. `#points with x<B ≤ 2B` verified for all tested `B`. Tiny-size RHS at `T=4` exceeds 1 (`3.47` even at `δ=1/53`), confirming the toy is not a practical lower bound.
6. **Brute-force structured-labeling existence control on `Z_5` (Sec. 6 of script).** Enumerating all `5!=120` bijections:
   - compatible star (identity row + `1⋆1=2`): `8 > 0` valid labelings (positive control);
   - incompatible star (identity row + `1⋆1=1`): `0 == 0` valid labelings (negative control; no `σ_0`, so Theorem 3.2's existence hypothesis fails);
   - identity row + `1⋆1=2, 1⋆2=3`: `4` valid labelings (shows existence is a concrete constraint, not automatic).
   This confirms the theorem is conditional on an actual structured labeling and that plausible-looking stars can be outside its scope.

---

## 5. Concrete model gap and theorem needed

### 5.1 The gap

1. **SGGM star is one local binary partial operation on group-element labels.** It can capture free group-operation shortcuts on a subset of labels, with a commutative monoid/unique-factorization structure and an agreement/existence hypothesis. Its lower bound is quantitative in the fraction `δ` of labels touched by the star, not in the internal structure of the labels' coordinates.
2. **Ordinary prime-field ECDLP coordinate algorithms are not of this form.** Field operations `+_{F_p}, ×_{F_p}`, division/inversion, coordinate extraction `(x_P,y_P)`, constants, comparisons/branching, and rational maps act on field registers/intermediate values, not on a single set of point labels via one partial binary function agreeing with group addition. Encoding them as star operations on `N` point labels is impossible; adding auxiliary field labels forces dense constraints (`δ=Θ(1)` when `N~p`), making the SGGM bound vacuous. Conversely, sparse coordinate stars (small-x boxes) are either only group-addition shortcuts on `o(N^{2/3})` labels (where SGGM gives at best an `Ω(N^{1/3})`/`Ω(N^{1-α})` statement, not a rule-out of coordinate arithmetic) or have `δ` above the threshold at `T=N^(1/3)` and give no bound; and strict monoid associativity/unique-factorization can itself fail for natural inverse-closed coordinate boxes.
3. **No explicit ordinary prime-field ECDLP coordinate application is proved in the supplied SGGM text.** Section 5 proves integer-lift/smooth-integer and smooth-polynomial bounds for `Z_p^*`/`F_{2^n}^*`; Section 5.3 lists elliptic-curve special-case algorithms as not yet modeled. The abstract's mention of "elliptic-curve points" is not backed by a theorem for generic prime-field coordinate ECDLP in the supplied extraction. Therefore SGGM 2026/384 cannot be invoked as an already-established lower bound against coordinate-aware ECDLP algorithms for P-256/secp256k1/Curve25519-type curves.
4. **Even a sparse coordinate-box star only yields a very restricted statement.** To rule out `T=O(N^(1/3))` algorithms via Theorem 3.2 at `T=N^(1/3)`, one needs the star to constrain only `O(N^(2/3))` labels. A genuine coordinate algorithm may use coordinate arithmetic on all `N` points (dense access, `δ=Θ(1)`) or intermediate field elements (outside star language), so it is not covered. This is the concrete gap between "semi-generic sparse-star lower bounds" and "coordinate-aware ECDLP lower bounds."

### 5.2 What additional operations/model must be added

A model capable of capturing coordinate-aware ECDLP algorithms must at least combine:

1. **Group side:** the usual Shoup/SGGM labels and group-operation oracle (elliptic addition/doubling), with explicit query cost `T_group` and possibly preprocessing advice `S`.
2. **Field-coordinate side (multi-sorted):** for each group label representing `P ∈ E(F_p)`, access to its coordinates `x(P), y(P) ∈ F_p` as field elements (and constants `A,B` and point at infinity handling); separate registers/values for intermediate field elements.
3. **Field operations:** addition, subtraction, multiplication, division/inversion (or multiplication plus zero-test/equality), and equality/zero tests on `F_p`, plus comparison/branching if modeling algebraic decision trees. At minimum both `+` and `×` are needed; one binary operation cannot capture rational maps or polynomial systems. Operations should be either explicitly charged (`T_field` / circuit size/depth / decision-tree depth) or constrained in a way that does not simply make all field labels "constrained" (`δ=1`) and trivialize the bound.
4. **Composition/coupling:** the algorithm may interleave group-oracle additions with coordinate field computations, evaluate rational maps (point addition/doubling formulas) and polynomial systems (Semaev/summation polynomials, Gröbner/index-calculus operations), and test equalities/branches; the model must state oracle access to `F_p` arithmetic and how field values relate to group labels/coordinates (e.g., a coordinate map, not a partial monoid star).
5. **Cost and preprocessing accounting:** total group ops, field ops / circuit size / decision-tree depth, advice bits `S`, memory, and success probability; SGGM's "all computation other than group oracle queries is free" is too coarse for coordinate algorithms (it hides the field arithmetic that is the non-generic resource) while its star language is too narrow (it cannot express that field arithmetic).
6. **Alternative/extended structured models:** e.g., a multi-sorted structured generic-group model with auxiliary coordinate labels and field-operation oracles, an arithmetic-circuit / algebraic-computation-tree-with-group-oracle model, or a hybrid of SGGM with algebraic complexity (degree/decision-tree/multiplicative-complexity bounds); the star would become only the special case of local sparse group-addition shortcuts on labels, and the lower bound would have to handle dense coordinate access.

### 5.3 What lower-bound target would be meaningful

A meaningful target is **not** another sparse-star theorem whose bound vanishes for `δ=Θ(1)`. It would be a theorem for ordinary prime-field `E/F_p` with `#E(F_p)=N` prime, `N~p`, of the form:

- For every constant-advantage (`≥ ε > 0`) algorithm in the augmented model with total group queries `T_group`, field operations/circuit size (or decision-tree depth) `A`, advice `S`, memory, and success probability `≥ ε`, a **nontrivial lower bound valid when coordinates are fully accessible (no `δ`-small-support restriction)**, e.g., `T_group + A = Ω(N^(1/3))` (or stronger, ideally matching near `√N` in the relevant resource), with explicit dependence on `S` and preprocessing; or
- A quantitative tradeoff showing constant advantage requires `T_group + A + ... ≥ ...` even when all `N` points' coordinates can be used and field operations `+, ×, inversion, comparisons` are allowed on all coordinates—not merely a bound that treats coordinate arithmetic as a dense star and becomes vacuous at `δ=1`.

Establishing such a theorem requires new algebraic-geometric/algebraic-complexity input about how rational maps, field operations, and coordinate predicates over `F_p` interact with scalar information in `E(F_p)` (e.g., degree/decision-tree lower bounds, circuit lower bounds, or fine-grained algebraic incidence bounds). This is exactly the "coordinate-aware lower-bound framework" reopening input E in `EXHAUSTION_STATUS_AND_REOPENING_CRITERIA.md`; it is not supplied by SGGM 2026/384. No claim is made here that such a bound is currently known, nor any `O(N^(1/3))` ECDLP algorithm or improvement over known attacks.

---

## 6. Deliverables and verification record

Deliverables (only these three files were created by this task; existing repository files were not modified):

1. `SGGM_APPLICABILITY_ANALYSIS.md` — this analysis.
2. `sggm_applicability_toy.py` — deterministic diagnostic/verification script (standard library only, no randomness).
3. `sggm_applicability_output.txt` — exact captured stdout/stderr of the script.

Run record:

- Working directory: `workspace`
- Exact command: `cmd /c "python sggm_applicability_toy.py > sggm_applicability_output.txt 2>&1"`
- Exit code: `0`
- Runtime: script-internal `0.081 s`; wall-clock `0.204 s` (well under 2 minutes)
- Python: `3.13.14`
- Output encoding: ASCII/UTF-8 text; full log in `sggm_applicability_output.txt`.

## Audit note (`NONMECH_2026_AUDIT_1.md`)

Corrections: nonidentity point-addition star admissibility holds only for group
isomorphisms sigma(i)=[i]G (existence suffices), not every labeling; Model1 paper
proof uses B/p, normalized valid upper bound B/(p-1); minor cross-refs. Main
conclusion stands: sparse x-box stars can yield restricted SGGM bounds, but no
nontrivial SGGM bound covers genuine Fp coordinate arithmetic/dense access.
