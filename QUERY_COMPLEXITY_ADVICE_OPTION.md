# Algebraic query complexity with advice/preprocessing for coordinate-aware ECDLP (Idea 18)

**Date:** 16 December 2026  
**Scope:** Formal analysis of advice/query models for ordinary prime-field ECDLP, extending Shoup/SGGM/preprocessing and sample-complexity bounds to `S` advice bits and `T` queries/operations, with a small deterministic diagnostic script.  
**Status:** Model/theorem-algebra analysis and finite diagnostics only. **No `O(n^(1/3))` ECDLP algorithm, no ECDLP break, and no general coordinate-aware lower bound is claimed.** Existing workspace files were not modified.

**Companion diagnostics:** `query_complexity_advice_toy.py`, `query_complexity_advice_output.txt` (`TOTAL VIOLATIONS: 0`, script-internal `3.124 s`, wall `3.305 s`).  
**Primary inputs read:** `FRESH_20_RESEARCH_IDEAS_20261216.md` Idea 18; `SGGM_APPLICABILITY_ANALYSIS.md`; `COORDINATE_AWARE_LOWER_BOUNDS_SURVEY.md`; `RESEARCH_LOG.md` Sec. 221, 224–225, 234; SGGM extraction `temp/opencode/SGGM.txt` (Appendix B); `SAMPLE_COMPLEXITY_VERIFY.md`; `ALGEBRAIC_DECISION_TREES_OPTION.md`.

---

## 0. Question and concise verdict

**Question.** With `S` bits of preprocessed advice and `T` coordinate queries/operations, can a non-uniform algorithm for ordinary prime-field ECDLP beat `sqrt(n)` / `n^(1/3)`? Specifically, does `S = O(n^(1/3))` advice plus `T = O(n^(1/3))` coordinate queries change the generic or structured-generic bounds?

**Verdict by model.**

1. **Generic / SGGM with advice (Model G).** Theorem B.1 gives `DLAdv ≤ Õ(S T^2/q + δ T)` (prime order `q = n`). For sparse star structure `δ = O(1/q)` (e.g., identity-only generic star) the bound is `Õ(S T^2/n)`. Constant advantage requires `S T^2 = Ω̃(n)`.
   - At `S = O(n^(1/3))` bits, `T` must be `Ω̃(n^(1/3))`: `T = O(n^(1/3-α))` for any fixed `α > 0` is ruled out (advantage `→ 0`), and at `T = n^(1/3)/g(n)` the advantage is `Õ(1/g^2)`, which vanishes once `g(n)^2` dominates the hidden polylogarithm factor.
   - The exact boundary `S = T = ceil(n^(1/3))` has `S T^2/n = Θ(1)`; because Theorem B.1 hides polylog factors and constants, the theorem alone is **inconclusive at the exact boundary** (not a contradiction; also not an algorithm).
   - To get online exponent `T = n^α` with `α < 1/3` at constant advantage requires `S = Ω̃(n^(1-2α))` bits: `T = n^(1/4)` needs `~n^(1/2)` bits; `T = n^(1/6)` needs `~n^(2/3)` bits.
   - **Bits vs. table entries:** `S` in B.1 is *bits*. A table entry (label/log or point/log pair) costs `Θ(log n)` bits. `n^(1/3)` entries ≈ `n^(1/3) log n` bits. Distinguishing-point (Bernstein–Lange-style) scaling `M` entries, online `T ≈ sqrt(n/M)`, precomputation `P ≈ sqrt(n M)` gives `S_bits T^2 ≈ n log n`: `M = n^(1/3)` entries gives `T ≈ n^(1/3)` and `P ≈ n^(2/3)`; `S = n^(1/3)` *bits* gives `M ≈ n^(1/3)/log n` and `T ≈ n^(1/3) sqrt(log n)`. This is a `sqrt(log n)` factor in `T`—**no exponent change**.
   - **Full solution table:** encoding all `n` discrete logs costs `Θ(n log n)` bits, larger than `n^(1/3)` bits by `Θ(n^(2/3) log n)`. A single answer `x` costs only `log n` bits, but advice in B.1 is produced before the challenge `x ←_R Z_n` and depends only on the labeling `σ`; if advice could depend on the challenge, `S = O(log n)` bits would trivially contain the answer.

2. **Coordinate-aware field/rational-function query models (Model F and generalizations).**
   - SGGM does not apply to `F_p` coordinate arithmetic on `x(P), y(P)`: its star is one partial binary operation on group-element labels, not field `+, ×`, coordinate extraction, or rational-map evaluation (see `SGGM_APPLICABILITY_ANALYSIS.md`). Encoding full field arithmetic as star constraints gives `δ = Θ(1)`, hence a vacuous bound.
   - In a **restricted bounded-degree coordinate zero-test decision-tree model** (Model F below: queries are zero tests of degree-`≤ D` polynomials/rational functions on the coordinates of the challenge point), an unconditional bound holds: any depth-`T` tree succeeds on at most `1 + Σ_{j=0}^{T-1} min(K, 2^j) ≤ K T + 1` inputs, where `K ≤ 3D` (bivariate total degree) or `K ≤ 2D` (x-only), out of the `N - 1` affine non-identity inputs. Hence constant success requires `D T = Ω(N)`; `T = O(N^(1/3))` needs `D = Ω(N^(2/3))`. Advice `S` independent of `x` choosing the tree does **not** improve this per-tree bound. If the model is augmented with a free lookup table of `L` hardcoded `(point, log)` pairs encoded in advice, the bound becomes `L + 3DT + 1` and `L ≤ S/log2 N`, so `3DT + S/log2 N = Ω(ε N)`: `S = O(N^(1/3))` bits can hardcode only `O(N^(1/3)/log N)` points (`o(N)`), nowhere near constant success; reaching success `1/2` by table alone requires `S = Ω(N log N)` bits.
   - **Absence:** in a general coordinate model with free field arithmetic and arbitrary rational-function evaluation (on input coordinates, or on scalar multiples / intermediate field values), no nontrivial query lower bound is available: single-point rational evaluation is already computable from the input coordinates for free, and unrestricted arithmetic computes the group law. Whether `S = O(n^(1/3))` advice bits together with `T = O(n^(1/3))` *coordinate arithmetic operations/queries* beats `n^(1/3)` is **open**—indeed whether `poly(log n)` field operations compute ECDLP is open.

3. **Sample-complexity/training advice (Model S).** The verified lemma says: for fixed rows `a_1,...,a_N ∈ F^D`, a uniform `s`-subset `S` and uniform `i ∉ S`, `Pr[a_i ∉ span{a_j : j ∈ S}] ≤ D/(s+1)`. At `D = n^(1/9)`, `s = 2D` gives failure `≤ D/(2D+1) < 1/2`. Training-row advice costs `2D^2 log2 n = O(n^(2/9) log n)` bits (kernel vector alone `D log2 n` bits), asymptotically below `n^(1/3)` bits; at `log2 n = 256` these are `~2^65.9` and `~2^36.4` bits vs. `n^(1/3) ~ 2^85.3` bits. Yet the lemma supplies **no** feature space, **no** nonzero kernel relation, **no** extraction of `x`, and fails under adaptive feature selection (explicit `12/12` counterexample). It is neither a coordinate algorithm nor a lower bound against one.

**Bottom line.** In generic/SGGM-type models, `S = O(n^(1/3))` advice bits cannot lower the online exponent below `1/3`; `S T^2 = Ω̃(n)` (or `Ω̃(ε n)`) is the tradeoff, and `S = n^(1/3)` *entries* vs. *bits* changes only a `sqrt(log n)` factor in `T`. In coordinate-aware models, no published or derived theorem covers genuine `F_p` rational-function/arithmetic coordinate computation; only restricted query-tree tradeoffs are available. The model gap remains exactly: arbitrary preprocessing/advice computation vs. nonuniform table, and coordinate/rational-function queries vs. SGGM star queries.

---

## 1. Formal models

### 1.1 Model G: SGGM / generic group with `S` advice bits

**Objects (SGGM Definitions 2.1–2.4, 3.1; as recorded in `SGGM_APPLICABILITY_ANALYSIS.md`).** Let `L` be a finite label set, `|L| = n` (Theorem B.1 allows `|L| ≥ q`; for prime-order ECDLP take `|L| = q = N`), and `⋆ : L² ⇀ L` a partial binary operation. A structured labeling function is an injection `σ : Z_n → L` whose group-operation oracle `O_σ` agrees with `⋆` wherever `⋆` is defined on labels in `range(σ)`. The constrained-label set `C = C_a ∪ C_b` (Definition 3.1) is:
- `C_a`: labels `ℓ` for which there exists non-identity `ℓ'` with `ℓ ⋆ ℓ'` defined;
- `C_b`: labels `ℓ` that are the output of a defined product `ℓ_1 ⋆ ℓ_2 = ℓ` with `ℓ_1 ≠ ℓ` and `ℓ_2 ≠ ℓ`.

`δ := |C|/|L|`. For the identity-only star on `L` of size `N`, `C = {identity}`, `δ = 1/N` (the identity row is a defined pair `e ⋆ e = e`, so `δ` is not literally zero; this is negligible for `T = o(N)`).

**No-preprocessing Theorem 3.2 (prime order `n = q = N`).** For every `T`-query algorithm there exists a distribution `D` over structured labelings with
```
DLAdv[A, D] ≤ δ(3T + 2) + ((3T + 1)² + 1)/N .
```
Constant advantage `ε` requires `T ≥ min{ε/(10δ), sqrt(ε N/34)}` (for `T ≥ 1`), i.e. `T = Ω(min{1/δ, sqrt N})`.

**Preprocessing model (Definitions B.1–B.2).** An algorithm is a pair `(A_0, A_1)`:
- offline `A_0(σ)` has arbitrary oracle access to `O_σ` and outputs an `S`-bit advice string `st`;
- online `A_1(st, σ(x))` makes at most `T` calls to `O_σ` and outputs a candidate discrete log; the challenge `x ←_R Z_n` is chosen **after** `st` (so `st` is independent of `x`).

**Theorem B.1 (SGGM preprocessing lower bound, prime `q`, `|L| ≥ q`).** There exists a distribution `D` over structured labeling functions such that all `(A_0, A_1)` using `S` advice bits and `T` online group-operation-oracle queries satisfy
```
DLAdv_{(L,⋆)}[(A_0,A_1), D] ≤ Õ(S T²/q + δ T),
```
where `Õ` hides polylogarithms in `q`.

**Proof-side conditions/constants (from Appendix B.3, lines 1453–1575 of the extraction).**
- Lemma B.4 assumes `k T = o(ε q / log q)` where `k` is the number of constrained labels; with `k = δ q` this is `δ T = o(1/log q)` (if `δ T = ω(1/log q)` the theorem holds trivially).
- The explicit compression inequality (dropping `O(1)` rounding) is
  `log((q−k)!) + S − ε q/(32 T² log q) + k/(16T) + O(1) ≥ log((ε/2)(q−k)!) − 1`,
  equivalently (with `k = δq`)
  ```
  ε ≤ 32 log q · (S T²/q + δ T/16) + (32 T² log q / q)·(2 + log₂(2/ε)).
  ```
  This yields `ε ≤ Õ(S T²/q + δ T)`. Theorem B.1 has no explicit leading constant; the `32 log q` form above is the proof's displayed inequality, useful for diagnostic algebra only.
- Tightness (Theorem B.5): for every prime `q` and `δ ∈ [0,1]`, there is a synthetic partial `⋆_δ` with at most `δq` constrained labels and a preprocessing algorithm with `DLAdv ≥ Ω̃(S T²/q + δ T)`. Thus the tradeoff is tight up to polylogarithms within the SGGM class (no better universal bound over all `(L,⋆)`).
- `S = O(1)` recovers the plain model. `S` measures the **bit length** of the advice string, not the number of table entries.
- Hard distribution: `D` is uniform over the family `Σ` of labelings obtained from one valid `σ_0` by permuting discrete logs among the `(1−δ)q` unconstrained labels; constrained labels are fixed. The theorem's hard distribution **randomizes labels**; it does not model a fixed coordinate labeling `σ(i) = (x([i]G), y([i]G))`.

**What Model G does and does not allow.** All computation and all `⋆` evaluations are free; only `T` calls to `O_σ` are charged. The algorithm has no access to field coordinates of labels, no `F_p` arithmetic, and no rational maps. Advice `st` can be an arbitrary `S`-bit function of the labeling `σ` (in particular, it can depend on the whole labeling, unlike a local star constraint). Preprocessing runtime of `A_0` is **not charged** in Model G beyond the `S` advice bits.

### 1.2 Model F: black-box field/rational-function query model on `E(F_p)` coordinates

**Setting.** `E/F_p : y² = x³ + A x + B`, `E(F_p)` cyclic of prime order `N ~ p`, `G ∈ E(F_p)` generator. Challenge `x ←_R Z_N^*` (non-identity; `x = 0` gives `Q = O` and is trivial), `Q = [x]G` given by affine coordinates `(x_Q, y_Q) ∈ F_p²`. Let `U = E(F_p) \ {O}`, `|U| = N − 1`.

**General coordinate-query model (informal, no lower bound claimed).** An online algorithm receives advice `st ∈ {0,1}^S` independent of `x` and `Q`'s coordinates, and makes up to `T` adaptive queries of rational functions `R_i(X,Y)` (or straight-line programs of bounded degree/size) evaluated on coordinates of points derived from `Q`, `G` by group operations and field arithmetic (e.g., `(x([m]Q + [n]G), y(...))`), with some cost model for field operations. No nontrivial lower bound is known for this general model: with free field arithmetic and unrestricted `R_i`, the algorithm can evaluate any public rational function of the input coordinates, including the group law itself; scalar multiplication `[m]Q` is computable from the input coordinates via chord–tangent formulas; and arbitrary `F_p`-valued queries are not restricted to a family from which the discrete log cannot be read. Any provable query bound must restrict the query family and/or charge field arithmetic.

**Tractable restricted model F (bounded-degree coordinate zero-test decision tree).**
- The online algorithm is a deterministic binary decision tree of depth `≤ T`. Each internal node is labeled by a nonzero polynomial `P(X,Y) ∈ F_p[X,Y]` of total degree `≤ D` (equivalently a rational test `A(X,Y)/B(X,Y) = 0` with numerator degree `≤ D`), which is not identically zero as a function on `E`. The branch condition is `P(x_Q, y_Q) = 0` (zero) vs. `≠ 0` (nonzero).
- Each leaf outputs an element of `Z_N`. The tree may depend arbitrarily on the `S`-bit advice string `st` (which is independent of `x`); randomized algorithms are distributions over such trees.
- A **table-augmented** variant additionally allows `st` to list `L` explicit pairs of answers `x_j ∈ Z_N` (points `Q_j = [x_j]G` are publicly computable from `x_j`); matching the input `Q` against the list is free. Storing `L` distinct `L log2 N` bits, so `L ≤ S/log₂ N` (up to lower-order indexing; combinatorially `S ≥ log₂ binom(N,L) ~ L log₂(N/L)` for `L = o(N)`).

**Lemma F0 (zero-set bound).** Let `P ∈ F_p[X,Y]` have total degree `D ≥ 1` and not vanish identically on `E` (i.e., `P` not in the ideal `(Y² − X³ − A X − B)`).
- If `P` is a nonzero bivariate polynomial with total degree `≤ D` and `E` is smooth irreducible, then `|{Q ∈ U : P(x_Q, y_Q) = 0}| ≤ 3D` (Bézout: intersection of the degree-`D` plane curve with the cubic `E` has at most `3D` points, counting multiplicity).
- If `P(X)` depends on `X` only (univariate), `deg P ≤ D`, then `|{Q ∈ U : P(x_Q) = 0}| ≤ 2D` because a nonzero univariate polynomial has at most `D` roots in `F_p` and each `x`-fibre on `E` has at most two affine points.

If `P` vanishes identically on `E` (e.g., a multiple of the curve equation), the test is constant ("zero" for all `Q ∈ U`) and carries no information.

**Theorem F1 (query-degree–advice tradeoff for Model F).**
1. (Pure decision tree, no table.) Fix any advice string `st` and its depth-`T` tree with degree-`≤D` queries. The number of inputs `Q ∈ U` on which the tree outputs the correct discrete log is at most
   ```
   1 + Σ_{j=0}^{T-1} min(K, 2^j) ≤ K T + 1,
   ```
   where `K = 3D` for bivariate total-degree tests and `K = 2D` for x-only tests. Consequently, for every deterministic or randomized algorithm, uniformly random `x ∈ Z_N^*`, and any `S` (advice independent of `x`),
   ```
   Pr[success] ≤ min(1, (K T + 1)/(N − 1)) .
   ```
   Advice `S` choosing the tree gives **no improvement** in this bound.
2. (Table-augmented.) If the advice provides free lookup of `L ≤ S/log₂ N` hardcoded answers, then the number of correct inputs is at most `L + K T + 1` (or `min(N−1, ...)` if the bound exceeds the input space), so
   ```
   Pr[success] ≤ min(1, (L + K T + 1)/(N − 1)),   L ≤ S/log₂ N .
   ```
3. (Corollaries.) Constant success `ε > 0` in the pure model implies `K T ≥ ε(N−1) − 1`, i.e. `D T = Ω(ε N)`. In particular:
   - `T = O(N^(1/3))` requires `D = Ω(N^(2/3))`;
   - `D = O(1)` (constant-degree tests) requires `T = Ω(N)`;
   - in the table-augmented model, `S = O(N^(1/3))` bits yields `L = O(N^(1/3)/log N)` and cannot by itself produce any constant success fraction from the table (fraction `O(N^(-2/3)/log N)`); success `1/2` with `T = 0` requires `L = Ω(N)`, hence `S = Ω(N log N)` bits.

**Proof of Theorem F1.**
(1) Remove constant queries (they do not split inputs; replacing a node by its nonconstant child reduces depth). Follow the all-"nonzero" path in the tree: let `P_1,...,P_t` (`t ≤ T`) be the queries on this path and `Z_i = {Q ∈ U : P_i(Q) = 0}`. By Lemma F0, `|Z_i| ≤ K`, so `|∪_{i=1}^t Z_i| ≤ K t ≤ K T`. Every input `Q ∈ U \ ∪ Z_i` receives answer "nonzero" at every query on the all-nonzero path, follows that path, and reaches the same leaf `λ` whose output is a single scalar `x_λ`; at most one such input can be answered correctly. Every other correctly answered input must answer "zero" at some query on the all-nonzero path and therefore lies in `∪ Z_i`, which has size at most `K T`. Hence at most `K T + 1` inputs are correct.

The refined bound: an input that diverges at depth `d` (0-indexed, `0 ≤ d ≤ T−1`) enters a subtree of remaining depth `T−d−1`, which has at most `2^{T-d-1}` leaves and hence can output correctly for at most `2^{T-d-1}` of the (at most `K`) inputs in `Z_{d+1}`. Summing over `d` and adding the all-nonzero leaf gives `1 + Σ_{d=0}^{T-1} min(K, 2^{T-1-d}) = 1 + Σ_{j=0}^{T-1} min(K, 2^j) ≤ K T + 1`. (The bound is tight for small parameters: the script constructs a depth-4, `K=3` tree with 10 correct inputs out of 20, matching `1 + 1 + 2 + 3 + 3 = 10`.)
For randomized algorithms, average over random coins: at least one fixed coin string attains success at least the average; the deterministic bound applies to every fixed tree, so it bounds the average.
(2) The table list covers at most `L` inputs directly (free lookup outputs the stored `x_j`). Among non-table inputs, the all-nonzero path argument gives at most `K T + 1` further correct inputs (table inputs are among the `N−1` inputs; those outside `∪Z_i` and not in the table share leaf `λ`, at most one correct). The bit bound `L ≤ S/log₂ N` follows because each distinct answer `x_j ∈ Z_N` requires `log₂ N` bits in any explicit list; exact combinatorial encoding gives `S ≥ log₂ binom(N,L) ~ L log₂(N/L)`, asymptotically at least `(1−o(1)) L log₂ N` for `L = o(N)`.
(3) Immediate from (1)–(2).

**Remarks/limits of Model F.**
- The restriction to low-degree zero tests on the challenge point's coordinates is substantive. It is an algebraic decision-tree/query model in the spirit of `ALGEBRAIC_DECISION_TREES_OPTION.md` M1–M2 (peeling sets on `U` instead of a `B^m` grid), and gives a rigorous `T·D = Ω(N)` statement, but it does **not** model arbitrary coordinate arithmetic, circuits, or rational-function evaluation on other points.
- Querying a rational function of the coordinates of `[m]Q` or `[m]Q + [n]G` has effective degree `D·m²` (or `D·m²` via the degree-`m²` Lattès map for x-coordinates / degree `m²` multiplication map on `x`), so the same proof gives `T·D·max m_i² = Ω(ε N)` if scalar multipliers are bounded by `M = max |m_i|`. Unbounded multipliers or arbitrary straight-line programs are outside this bound.
- A query that **returns** `R(x_Q,y_Q) ∈ F_p` (not just its zero test) reveals at most `log₂ p ≈ log₂ N` bits; information-theoretically `T ≥ 1 − S/log₂ N` is trivial, and with free field arithmetic such single-point evaluations are computable from the input coordinates anyway. Field-value queries to other points/coordinates require charged field arithmetic and a consistency model, for which no lower bound is currently known.
- The `3D` zero-set bound is tight up to constants: polynomials of total degree `≤ D` restricted to `E` span the `(3D)`-dimensional Riemann–Roch space `L(3D·O)` (x-only degree `D` spans the `(D+1)`-dimensional `L(2D·O)`), so a degree-`D` polynomial can be chosen to vanish on any prescribed subset of fewer than `3D` affine points (x-only: fewer than `D` x-values, up to `2D` points). A single query of degree `Θ(εN)` can therefore test membership in an arbitrary subset of size `Θ(εN)`. Thus the `D·T = Ω(εN)` tradeoff is the natural price of bounded query degree, not a barrier to unbounded-degree coordinate predicates.

### 1.3 Model S: sample-complexity lemma as training/advice

**Lemma S (sample-complexity lemma; verified in `SAMPLE_COMPLEXITY_VERIFY.md`).** Let `a_1,...,a_N ∈ F^D` be fixed rows over a field `F`, `S ⊆ [N]` a uniform `s`-subset (`0 ≤ s ≤ N−1`), and `i` uniform in `[N] \ S`. Then
```
Pr[a_i ∉ span{a_j : j ∈ S}] ≤ D/(s+1).
```
Equivalently `Pr[a_i ∈ span(S)] ≥ 1 − D/(s+1)`, and if `c ∈ K_S := {c ∈ F^D : c·a_j = 0 ∀j∈S}` then on the event `a_i ∈ span(S)`, `c·a_i = 0` for **all** `c ∈ K_S` simultaneously.

**Training/advice interpretation.**
- Think of the `N` orbit points as rows `a_i = a(Q_i) ∈ F^D` of a fixed public feature matrix (if such a feature map exists). A training sample of `s` rows plays the role of "training advice": from `s` rows one can compute a kernel `K_S` (learning a relation valid on the training rows). The lemma quantifies generalization: with `s+1 > D/δ`, a uniform held-out row lies in the span of the training rows with probability `≥ 1−δ`, so every homogeneous relation in `K_S` holds on at least a `1−δ` fraction (in expectation over `S,i`).
- **Advice-bit cost.** Storing the `s` training rows `a_j ∈ F_n^D` costs `s·D·log₂ n` bits; at `s = 2D` this is `2D² log₂ n` bits. Storing just a kernel vector `c ∈ F_n^D` costs `D log₂ n` bits. For `D = n^(1/9)` (the dimension at which `D³ = n^(1/3)`): `2D² log₂ n = O(n^(2/9) log n) = o(n^(1/3))` bits asymptotically, and a kernel vector costs `O(n^(1/9) log n)` bits. At `log₂ n = 256`: training-row advice `≈2^65.9` bits and kernel vector `≈2^36.4` bits, both below `n^(1/3) ≈ 2^85.3` bits (table in script Sec. 4).
- **What the lemma does not provide.** It is a statement about a fixed row matrix averaged over uniform `(S,i)`. It does **not** (i) construct a public feature space of dimension `D = n^(1/9)` or any informative full-orbit relation; (ii) guarantee that a nonzero kernel relation exists or is extractable/sparse if `s ≥ D`; (iii) guarantee that a random kernel vector equals a useful relation or yields a short candidate list; (iv) specify extraction of the discrete log; (v) survive adaptive selection of the dictionary/feature map from the same training sample—the script confirms the explicit counterexample over `F_2` (`N=4, s=1, D=1`: choose `a_j=0` for `j∈S`, `a_j=1` otherwise; exact failure `12/12=1` vs. non-adaptive bound `1/2`); and (vi) say anything about whether `x_i` can be recovered from the pair `(Q_i, a_i)` even if a relation holds.
- **Advice-vs-table distinction in Model S.** Training advice of `O(n^(2/9) log n)` bits is much smaller than an `n`-entry lookup table (`Θ(n log n)` bits), but it is not a solution table: it only certifies (conditionally on the feature-space hypothesis) that a relation fitted on `s` rows vanishes on a constant fraction of further rows. It does not encode answers `x` for any points, and it presupposes the very feature-space/relation structure whose existence is the open mathematical input (Input B).

### 1.4 Hybrid SGGM + coordinate queries: why no theorem follows by combining models

A hybrid model would give the adversary both the SGGM oracle/star and `F_p` coordinate arithmetic on all points. Two obstructions prevent transferring Theorem B.1:
1. **Hard distributions conflict.** B.1's distribution permutes discrete logs of unconstrained labels while keeping constrained labels fixed; this destroys any algebraic relation between a label's coordinates and its position in the group. In concrete ECDLP the labeling `σ(i) = (x([i]G), y([i]G))` is fixed and algebraically tied to `i` for **all** labels; there is no random permutation of unconstrained labels compatible with the curve equation.
2. **Dense structure is vacuous.** Trying to encode coordinate arithmetic as star constraints on auxiliary field labels constrains `Θ(p)` labels, giving `δ = Θ(1)` and a vacuous bound `δT`; encoding only sparse group-addition boxes on `o(N^(2/3))` labels yields at best restricted `Ω(N^(1/3))`/`Ω(N^(1-α))` statements (see `SGGM_APPLICABILITY_ANALYSIS.md` Sec. 3) and still gives no free field arithmetic on coordinates.

Thus the hybrid lies outside both Model G and Model F; no tradeoff theorem in `S, T` currently covers it.

---

## 2. Tradeoff analysis: `S` bits vs. table entries vs. preprocessing time

### 2.1 Generic/SGGM tradeoff algebra (prime order `q = N`, `δ = 1/q` negligible)

From Theorem B.1, `Adv ≤ Õ(S T²/q + T/q)`. For constant advantage `ε` and `δT ≤ ε/2` (true here for `T = O(q^(1/2))`), the binding condition is
```
S T² / q · polylog(q) ≳ ε   ⇔   T ≳ sqrt( ε q / (S · polylog(q)) )   (S ≥ 1).
```
More precisely, ignoring the hidden polylog:

| Target online `T` | Required advice `S` (bits, `~ε q/T²`) | At `q = 2^61−1` (`ε=1/2`): `S_req` |
|---|---|---|
| `q^(1/2)` | `Θ(1)` bits | `1` bit |
| `q^(1/3)` | `Θ(q^(1/3))` bits | `660,562` bits (`log₂ ≈ 19.33`) |
| `q^(1/4)` | `Θ(q^(1/2))` bits | `759,247,738` bits (`log₂ ≈ 29.50`) |
| `q^(1/6)` | `Θ(q^(2/3))` bits | `871,774,294,599` bits (`log₂ ≈ 39.67`) |

- Conversely with `S = O(q^(1/3))` bits:
  - `T = q^(1/3−α)` (`α > 0` fixed): `S T²/q = O(q^(−2α))`; with `Õ(polylog)` still `o(1)`, so B.1 gives advantage `o(1)` (no constant-advantage algorithm).
  - `T = q^(1/3)/g(q)`: `S T²/q = O(1/g²)`, so the bound is `Õ(1/g²)`, which tends to `0` whenever `g(q)` grows faster than the square root of the hidden polylog factor. This rules out any unbounded factor improvement in `T` at `S = O(q^(1/3))` bits once `g` dominates the polylog; a polylog-only improvement is not decidable from the `Õ` statement alone.
  - Exact boundary `S = T = ceil(q^(1/3))`: `S T²/q = 1` (e.g., `q=2^61−1`, `S=1,321,123`, `T=1,321,123` gives proxy `=1.000000`), while `ε=1/2`; the theorem's `Õ(1)` RHS is not `< 1/2`. **The theorem is inconclusive at this exact boundary.** Theorem B.5's tightness (up to polylogs) and generic table algorithms live precisely around this boundary.
- The script's proxy threshold `T_crit` (smallest `T` with `S T²/q + T/q ≥ 1/2`) at `q = 2^61−1`:
  - `S = ceil(q^(1/3)) = 1,321,123` bits: `T_crit = 934,176 ≈ q^(1/3)/√2` (ratio `0.7071`; `S T²/q = 0.5`).
  - `S = 1,321,123 × 61 = 80,588,503` bits (i.e., `q^(1/3)` table entries at 61 bits each): `T_crit = 119,609` (ratio `0.0905 ≈ 1/√(2·61)`; `S T²/q = 0.5`).
  These are proxy algebra values; actual B.1 has hidden `polylog` factors and proof conditions (`kT = o(εq/log q)`, `q` large enough, `O(1)` rounding), so they are diagnostics, not explicit theorem constants. The proof-line compression algebra was checked separately (160 exact equivalences, max deviation `4.6e-13`): `ε q/(32 T² log₂ q) ≤ S + δ q/(16T) + 2 + log₂(2/ε)` is algebraically equivalent to `ε ≤ explicit_rhs`.

### 2.2 Bits vs. table entries; full-table and single-answer sizes

- **Unit mismatch.** Theorem B.1's `S` is bits. A table entry in generic DL preprocessing stores at least a point label and its log: `Θ(log₂ N)` bits (in concrete EC coordinates, `(x,y)` is `2 log₂ p` bits; for generic labels the bit length depends on the encoding, at least `log₂ N` bits for the log). Let `M` be the number of entries and `S_bits = M·ceil(log₂ N)`.
- **Distinguished-point / Hellman/Bernstein–Lange scaling (heuristic/tight generic tradeoff).** With `M` stored distinguished points:
  - precomputation `P ≈ sqrt(N M)` group steps,
  - online walk `T ≈ sqrt(N/M)` group steps,
  - coverage `P·T ≈ N`,
  - bit advice `S_bits ≈ M log₂ N`,
  - hence `S_bits T² ≈ N log₂ N` (saturating `S T² = Ω̃(N)` up to the `log₂ N` per-entry bit cost).
  - `M = N^(1/3)` entries ⇔ `S_bits = N^(1/3) log₂ N` bits ⇒ `T ≈ N^(1/3)`, `P ≈ N^(2/3)`. (Bernstein–Lange at `q = 2^61−1`: `M = 1,321,123`, `S_bits = 80,588,503`, `T = 1,321,123`, `P ≈ 1.745×10^12 ≈ q^(2/3)`; `S_bits T²/q = 61 = log₂ q`.)
  - `S_bits = N^(1/3)` bits ⇒ `M = N^(1/3)/log₂ N` entries ⇒ `T ≈ N^(1/3) sqrt(log₂ N)`, `P ≈ N^(2/3)/sqrt(log₂ N)`. (At `q = 2^61−1`: `M = 21,657`, `T = 10,318,480 ≈ 7.81 q^(1/3)`, `P = 2.234×10^11 ≈ 0.128 q^(2/3)`.)
  - So the distinction `S = n^(1/3)` **bits** vs. `S = n^(1/3)` **table entries** changes `T` only by `sqrt(log n)` and `P` by the same factor; exponent-wise both are `n^(1/3+o(1))` online and `n^(2/3+o(1))` precomputation. No `n^(1/3−α)` online result follows from `n^(1/3)` entries. (A plain BSGS table of `M` baby steps uses `M` entries and online `T ≈ N/M`; minimizing `M + N/M` gives `sqrt N` total, so BSGS is not the optimal preprocessing tradeoff.)
- **Full solution table.** Storing discrete logs of all `N` points costs `N·ceil(log₂ N)` bits. At `q = 2^61−1`: `140,656,423,562,035,331,011` bits (`log₂ ≈ 66.93`), which is `1.065×10^14` times the `q^(1/3)` bit budget. In general `N log₂ N / N^(1/3) = N^(2/3) log₂ N`: `S = O(n^(1/3))` bits cannot encode an `n`-entry solution table.
- **One answer vs. advice independence.** A single scalar `x` takes only `⌈log₂ N⌉` bits (61 bits at `q = 2^61−1`), vastly less than `N^(1/3)` bits. But B.1's offline `A_0(σ)` runs before `x ←_R Z_n`; `st` depends on the labeling `σ`, not on the challenge `x`. If advice were allowed to depend on `Q` or `x`, `S = O(log n)` bits would trivially encode the answer and every lower bound would fail. In the concrete fixed-curve setting, `σ` is public/fixed, so this "advice about `σ`" is either a fixed public constant or, for a uniform algorithm, the output of charged preprocessing.
- **List-hit algorithm (Theorem B.5, second case), and `δT` vs. `ST²`.** A synthetic star giving discrete logs of `L = δq` labels yields another preprocessing tradeoff: to hit the known-log list, the online phase re-randomizes `h·g^r` (cost `Θ(log₂ q)` group-oracle queries per attempt) and checks membership; with query budget `T` there are `Θ(T/log₂ q)` attempts and success probability `≈ 1 − (1−L/q)^{Θ(T/log₂ q)}`. This is the source of the `δT` term in Theorem B.1 (up to logarithmic factors hidden by `Õ`). A list of `L` known logs encoded as explicit advice costs `L log₂ q` bits, but the bound's `δT` term is *not* `S T²/q`: a local star constraint touches only `O(1)` discrete-log values, whereas one arbitrary advice bit can depend on the entire labeling. At `T = q^(1/3)`, achieving `δT = Θ(1)` requires `L = δq = Θ(q^(2/3))` entries (or `Θ(q^(2/3) log₂ q)` with the per-attempt `log₂ q` query cost), i.e. a table far larger than `q^(1/3)` entries. Conversely, the distinguished-point scaling above is the generic construction matching the *arbitrary-advice* `ST²/q` term with `S_bits T² ≈ q log₂ q` at `M = q^(1/3)` entries. Thus `S` bits of arbitrary advice and a table/list of `S/log n` known logs are distinct resources; both are accounted for separately in `Õ(ST²/q + δT)`.

### 2.3 Preprocessing time must be charged: nonuniform vs. uniform advice

- **Nonuniform (Model G).** `A_0(σ)` has unbounded time and oracle access; only the output length `S` is counted. B.1 is a nonuniform/advice lower bound: `st` may be any `S`-bit function of the whole labeling (even noncomputable in any bounded time). Consequently, the `T ≈ sqrt(N/S)` tradeoff is a statement about an uncharged resource. It does not by itself give any bound on the time needed to *produce* `st`.
- **Uniform preprocessing with time `P`.** Suppose `A_0` is a concrete algorithm making at most `P` operations/oracle queries and outputting an `S`-bit string `st`. Then writing `st` requires `S ≤ O(P)` (unit-cost bit output; if the advice is derived from a transcript of `P` oracle queries whose answers have bit length `O(log N)`, then `S ≤ O(P log N)`). Combining `S ≤ O(P)` with B.1's `S T² = Ω̃(ε N)` gives
  ```
  P T² ≥ Ω(ε N / polylog N)   ⇒   P + T ≥ Ω((ε N / polylog N)^(1/3)) = N^(1/3+o(1)) .
  ```
  (Minimizing `P + T` subject to `P T² = N` gives `T = (2N)^(1/3)`, `P = N^(1/3)/2^(2/3)`.) With `S ≤ O(P log N)`, the total lower bound is `(N/(log N · polylog N))^(1/3) = N^(1/3+o(1))`.
  - This rules out generic-model algorithms with **charged total time** `P + T = o(N^(1/3)/polylog)` (for sparse `δ`), but the bound is only `N^(1/3+o(1))` total, far weaker than `sqrt N` or the `N^(2/3)` used by BL. It is not a proof that total time `N^(1/3+o(1))` is achievable either: the only known generic upper bounds with `T = N^(1/3)` online use `P = N^(2/3)` (BL-type distinguished points) or `P = M = N^(2/3)` (BSGS table), both total `N^(2/3)`.
  - **Producing useful advice costs far more than writing it.** To get `T = N^(1/3)` online from the distinguished-point tradeoff one needs `M = N^(1/3)` useful entries covering `P = N^(2/3)` points, i.e. `P = N^(2/3)` preprocessing oracle queries; these entries are not arbitrary functions of the labeling but a table synthesized from `P` group operations. B.1 does not lower-bound such preprocessing work beyond `P ≥ S`, and no generic lower bound at the `N^(2/3)` level is proved here. Thus:
    - nonuniform `S = N^(1/3)` entries + `T = N^(1/3)` is an **online** cube-root generic algorithm only with massive uncharged precomputation;
    - charged total cost of the known generic construction is `N^(2/3)`, i.e., no total-time improvement over generic `N^(1/3)` total is delivered;
    - a hypothetical uniform preprocessing algorithm producing cube-root-useful advice in `P = N^(1/3+o(1))` time is not ruled out by B.1 (and is not known).
- **Coordinate algorithms.** None of this charges field operations or coordinate preprocessing. In a coordinate-aware model, preprocessing could compute tables of coordinate values, factor bases, or precomputed relations; no analog of `S T² = Ω̃(N)` is known for `S` bits of coordinate advice + `T` coordinate operations/queries. In the restricted Model F table-augmented bound we only get the combinatorial limit `L ≤ S/log N` and `3DT + L = Ω(ε N)`, because low-degree zero tests can peel at most `O(D)` inputs per query, **not** because of any group-theoretic argument. That bound does not include arbitrary arithmetic preprocessing or rational-function evaluation.

### 2.4 Can `S = O(n^(1/3))` advice bits plus `T = O(n^(1/3))` coordinate queries/operations beat `sqrt n` / `n^(1/3)`?

- **In Model G (generic/SGGM):** It beats `sqrt n` **online** only because preprocessing is uncharged; `S = n^(1/3)` bits + `T = n^(1/3)` queries sits at the exact `S T²/n = 1` boundary (B.1 inconclusive due to polylogs), and `n^(1/3)` **entries** (`n^(1/3) log n` bits) + `T ≈ n^(1/3)` is achieved by BL-style distinguished points with `P ≈ n^(2/3)` preprocessing, total `n^(2/3)`. It cannot beat the `n^(1/3)` **exponent** online: `T = n^(1/3−α)` requires `S = Ω̃(n^(1−2α))` bits, i.e. `ω(n^(1/3))` bits. The exact-boundary and polylog behavior is not settled by B.1's `Õ`.
- **In coordinate-aware models:** **No theorem either way.** The restricted Model F says: if the only online access to `Q` is `T` low-degree rational zero tests of degree `≤D`, then `D T = Ω(N)`; `T = N^(1/3)` requires `D = Ω(N^(2/3))`; `S = O(N^(1/3))` bits of challenge-independent advice do not help in the pure tree, and as a free lookup table cover only `O(N^(1/3)/log N) = o(N)` inputs. But Model F does not allow arbitrary rational-function evaluation/coordinate arithmetic, and for full coordinate arithmetic no `S, T` lower bound or algorithm is known.
- **"Beat `sqrt n`":** Even in the generic model, `S = T = n^(1/3)` (or `S = n^(1/3)` entries) beats `sqrt n` online only via the preprocessing tradeoff; the charged total time of known algorithms is `n^(2/3)` and the nonuniform advice model does not charge advice production. No claim is made that any `n^(1/3)`-resource coordinate algorithm exists or is impossible.

---

## 3. What is proved, what is absent, and the precise model gap

| Model | Allowed computation | Advice | Proved statement | Covers `F_p` coordinate arithmetic? |
|---|---|---|---|---|
| **G: SGGM with advice** (Thm B.1) | free `⋆` on labels, `T` group-oracle queries, all other computation free | `S` bits arbitrary function of labeling `σ`, offline time uncharged | `DLAdv ≤ Õ(S T²/q + δ T)`; for `δ=1/q`, constant advantage ⇒ `S T² = Ω̃(q)`; `S=O(q^(1/3))` bits ⇒ no `T = q^(1/3−α)` | **No**: labels opaque, star is a partial group-addition monoid, hard distribution randomizes labels; coordinate arithmetic not expressible without dense `δ=Θ(1)` |
| **G, charged preprocessing `P`** | `A_0` makes `≤ P` oracle queries/ops and outputs `S ≤ O(P)` bits | uniform | `P + T = Ω((q/polylog q)^(1/3)) = q^(1/3+o(1))` (weak; from `P ≥ S` and Thm B.1) | **No** (same as G; does not charge field arithmetic) |
| **G, tightness** (Thm B.5) | synthetic star | arbitrary | `Ω̃(S T²/q + δT)` achievable by some `(L,⋆_δ)` | **No** |
| **F: bounded-degree coordinate zero tests** (Thm F1) | depth-`T` decision tree, degree-`≤D` zero tests on `(x_Q,y_Q)` | `S` bits choosing tree; optional `L≤S/log N` table entries | pure: success `≤ (KT+1)/(N−1)`, `K≤3D` (or `2D` x-only); table: `≤ (L+KT+1)/(N−1)`; constant success ⇒ `D T + S/(3 log N) = Ω(ε N)` | **Restricted**: only low-degree zero tests on the input point's coordinates; not field arithmetic, not rational maps on other points, not circuits |
| **S: sample complexity / training** | fixed feature matrix; training rows `s` | `s·D` field elements (or one kernel vector) | `Pr[a_i ∉ span(S)] ≤ D/(s+1)`; at `D=n^(1/9)`, `s=2D` gives `<1/2` failure; test-kernel universal constraint | **No**: no feature space/relation/extraction/adaptive guarantee; not a query lower bound |

**Precise model gaps that remain.**

1. **Arbitrary preprocessing/advice computation vs. nonuniform table.**
   - B.1 treats `st = A_0(σ)` as an arbitrary `S`-bit function of the entire labeling, with offline runtime and query count completely uncharged. This is strictly stronger than a table of `M` precomputed entries in some respects (1 bit can depend on the whole `σ`) and different in others (a star constraint is local, giving the smaller `δT` vs. `δT²` term).
   - It does not model uniform preprocessing cost `P`. Charging only `P ≥ S` gives a weak generic total-time lower bound `P + T ≥ q^(1/3+o(1))`, while known generic constructions with online `q^(1/3)` use `P ≈ q^(2/3)`. A uniform preprocessing lower bound at the `q^(2/3)` level (or an algorithm with `P = q^(1/3+o(1))`, `T = q^(1/3+o(1))`) is not available.
   - In the concrete fixed-curve ECDLP, the hard distribution over permuted labelings does not apply to the fixed coordinate labeling `σ(i)=(x([i]G), y([i]G))`; "advice about `σ`" is not the same as "advice about the curve coordinates". No nonuniform coordinate-advice lower bound is proved.
   - `S` bits cannot encode an `n`-entry solution table (`Θ(n log n)` bits); `S = O(n^(1/3))` bits corresponds to at most `O(n^(1/3)/log n)` explicit answers (or `n^(1/3)` entries only if one spends `n^(1/3) log n` bits). A single answer is `log n` bits, which is why challenge-independent preprocessing (offline before `x` is sampled) is essential.

2. **Coordinate queries with rational functions are not covered by SGGM, and only a narrow subclass is covered by Model F.**
   - SGGM's `⋆` is a single partial binary operation on group-element labels agreeing with the group law; it cannot express field `+`, `×`, inversion, coordinate extraction, comparisons, or rational maps on `(x,y)`. Auxiliary field labels would give `δ=Θ(1)` (vacuous), and sparse x-box coordinate stars only constrain `o(N^(2/3))` labels at the `T≈N^(1/3)` boundary (`SGGM_APPLICABILITY_ANALYSIS.md` Sec. 3.5, 5).
   - Model F proves a genuine tradeoff only for **bounded-degree zero-test decision trees on the challenge point's coordinates**. It does not cover: queries returning `R(x_Q,y_Q)` used in arbitrary subsequent arithmetic; queries on coordinates of `[m]Q`, `[m]G+[n]Q`, or intermediate points (beyond the effective-degree rescaling `D·M²` when multipliers are bounded); adaptive arithmetic circuits/straight-line programs; polynomial-system solving (Semaev/Gröbner); or free field arithmetic on input coordinates. With free field arithmetic and unrestricted rational evaluation, no nontrivial query lower bound is possible in the sense that the algorithm can already compute the group law; the open question is whether coordinate arithmetic itself can extract `x` in `o(n^(1/3))` operations (the workspace circuit/decision-tree analysis records no circuit lower bound for the explicit map).
   - At the cube-root boundary, Model F requires `D = Ω(N^(2/3))` and `T = O(N^(1/3))`, or `D = O(1)` and `T = Ω(N)`, so a hypothetical cube-root coordinate algorithm would need high-degree (or non-zero-test/arithmetic) access outside the restricted model. This is a statement about Model F only, not about coordinate-aware ECDLP generally.

3. **No coordinate-aware `S, T` theorem.** The target theorem (from `COORDINATE_AWARE_LOWER_BOUNDS_SURVEY.md` §5.4/§7) would need: consistent coordinate-labeled group elements, charged `F_p` arithmetic, a quantitative accessibility parameter meaningful at full coordinate access, preprocessing time/memory and advice accounting, special-curve sanity checks, and a lower-bound technique for arithmetic over `F_p`. None of these is supplied by SGGM B.1, Model F, or the sample-complexity lemma. The hybrid (SGGM + coordinate arithmetic + advice) has no lower bound and no claimed algorithm.

**Stopping/overclaim statement.** The analysis stops at:
- exact restatement and algebra/diagnostics for SGGM Theorem B.1 / Theorem 3.2 and its `S`-bit tradeoffs (`S T² = Ω̃(q)` up to proof conditions; boundary `S=T=q^(1/3)` inconclusive from `Õ`; bit-vs-entry `sqrt(log n)` distinction; table cost `Θ(n log n)` bits; charged-preprocessing `P+T` lower bound only `q^(1/3+o(1))`);
- an unconditional but narrow query-degree lower bound `D T + S/(3 log N) = Ω(ε N)` for bounded-degree coordinate zero-test decision trees (Model F); and
- verification/correction of the sample-complexity training/advice accounting (Model S), including its limitations.

No `O(n^(1/3))` ECDLP algorithm, no coordinate-aware ECDLP lower bound, and no break of any curve is claimed or implied.

---

## 4. Diagnostic script and verification record

**Files created (only these three; existing repository files untouched):**
1. `QUERY_COMPLEXITY_ADVICE_OPTION.md` — this document.
2. `query_complexity_advice_toy.py` — deterministic diagnostic script, standard library only.
3. `query_complexity_advice_output.txt` — verbatim captured output.

**Run record.**
- Working directory: `workspace`
- Command: `cmd /c "python query_complexity_advice_toy.py > query_complexity_advice_output.txt 2>&1"`
- Exit code: `0`; `TOTAL VIOLATIONS: 0`.
- Runtime: script-internal `3.124 s`; measured wall-clock `3.305 s` (well under 2 min; deterministic, seeded `Random` only for polynomial/tree sampling).
- Python 3.13.14 standard library only.

**What the script checks (all diagnostics, not proofs):**

| Section | Checks | Key results |
|---|---|---|
| 1. SGGM Theorem 3.2 exact bound | 75 exact checks: monotonicity in `T` and `δ`, exact `T_crit` via binary search, explicit lower bound `T ≥ min{ε/(10δ), sqrt(ε q/34)}` for `T≥1` | `q ∈ {5,…,1009}`, `δ=1/q`, `ε=1/2`: `T_crit = 0` (vacuous) for `q=5,7`; `1` at `q=11,23`; `2` at `q=53,101`; `7` at `q=1009`. `δ` scan at `q=101`: `T_crit=0` for `δ≥1/2` (vacuous RHS(0)>1/2), `1` for `δ=1/10,1/5`, `2` for smaller `δ`. 0 violations |
| 2.1–2.3 Theorem B.1 proxy | `T_crit` for `S T²/q + T/q ≥ 1/2`, exact monotonicity, boundary `S=T=ceil(q^(1/3))`, `δT` negligible | `q=2^61−1`: `bits=cbrt` (`S=1,321,123`, `T_crit=934,176`, `0.7071 q^(1/3)`, `S T²/q=0.5`); `bits=cbrt·log q` (`S=80,588,503`, `T_crit=119,609`, `0.0905 q^(1/3)`, `ST²/q=0.5`); boundary proxy `1.000000` at `S=T=1,321,123` |
| 2.4 Split bound | 315 grid points `(q,S,δ,T)`: sufficient condition `Tδ<ε/2` and `S T²/q<ε/2` ⇒ proxy `<ε`; proxy `<ε` ⇒ each term `<ε` | 0 violations |
| 2.5 Proof-line algebra | 160 checks of equivalence between `ε q/(32 T² log₂ q) ≤ S + δq/(16T) + 2 + log₂(2/ε)` and `ε ≤ explicit_rhs` | max abs diff `4.55e-13`, 0 violations; notes proof conditions not checked |
| 2.6–2.8 Required `S`, distinguished-point scaling, bit sizes | `T=q^α ⇒ S_req=Θ(q^(1−2α))`; `M`-entry scaling `P=sqrt(qM)`, `T=sqrt(q/M)`, `S_bits=M ceil(log₂ q)`; bit comparisons | `q=2^61−1`: `T=q^(1/4) ⇒ S_req≈7.59e8` bits (`q^(1/2)/2`), `T=q^(1/6) ⇒ 8.72e11` bits; `S_bits=q^(1/3) ⇒ M=21,657`, `T=10,318,480`, `P=2.23e11`; `M=q^(1/3) ⇒ T=1,321,123`, `P=1.745e12≈q^(2/3)`; full table `q log₂ q` bits `log₂≈66.93` vs `q^(1/3)` bits `log₂≈20.33`, ratio `1.07e14` |
| 3.1–3.2 Zero-set bounds on `E/F_41` (`E: y²=x³+x+20`, `#E=53` prime, 52 affine points, 26 x-values all fibre 2) | x-only exhaustive `D=1` (1,680 polys) and `D=2` (68,920 polys); bivariate exhaustive projective linear forms `D=1` (1,723 directions), seeded random `D=2` (2,000), `D=3` (600), explicit `F` and `2F` | x-only max zeros `2, 4` = bounds `2D`; bivariate `D=1` max `3`; `D=2` max `6`; `D=3` random non-multiples max `6 ≤ 9`; explicit `F`, `2F` vanish on all 52 affine points (constant test); 0 violations |
| 3.3–3.5 Peeling / tradeoff / table | random depth-`T` trees with yes-sets `≤K`; explicit optimal tree; exact minimal `T` for `N_aff=52`, `ε=1/2`; table-augmented numerics | random trees ≤ `1+Σ min(K,2^j)`; explicit `N=20,K=3,T=4` tree achieves `10 = 1+1+2+3+3` (`≤ KT+1=13`); `N_aff=52`: `D=1→T_min=10`, `D=2→6`, `D=3→6`, `D=9→5`; table examples `(T=4,D=1,L=0): 13/52`, `L=10: 23/52`; `q^(1/3)` bits ⇒ `L≤21,657` (`L/q≈9.4e-15`); table-alone `1/2` needs `≈(q/2)log₂ q` bits (`log₂≈65.93`) |
| 4. Sample-complexity lemma | exhaustive all matrices over `F_2` (`N≤4,D≤3` and `N≤3,D=4`) and `F_3` (`N≤3,D≤3`); adaptive counterexample; advice-bit table | 30,699 matrices, 95,200 `(matrix,s)` comparisons, 445,893 exact `(S,i)` tests, 0 violations; adaptive failure `12/12` vs bound `1/2`; at `log₂ n=256`: kernel advice `log₂≈36.44`, training rows `log₂≈65.89`, `n^(1/3)` bits `log₂≈85.33`, full table `log₂=264` |
| 5. Labeling families `q=5` (Lemma B.3) | all `5!=120` bijections; 4 consistent stars + 1 inconsistent star; constrained counts `|C_a|,|C_b|,|C|`; family construction by permuting unconstrained logs | identity-only: `|C|=1`, 24 valid, family `(5−1)!=24`; `id+1·1=2`: `|C|=3`, 8 valid, family `2!=2`; `id+1·2=3`: `|C|=4`, 8 valid, family `1`; full star `1·1=2,1·2=3,1·3=4`: `|C|=5`, 4 valid, family `1`; inconsistent `1·1=1`: 0 valid; all families valid and constrained logs fixed |

---

## 5. References (local and primary)

- `FRESH_20_RESEARCH_IDEAS_20261216.md` — Idea 18, “Algebraic query complexity with advice/preprocessing”.
- `SGGM_APPLICABILITY_ANALYSIS.md` — formal SGGM applicability analysis, Theorem 3.2/B.1 algebra, coordinate-star caveats.
- `COORDINATE_AWARE_LOWER_BOUNDS_SURVEY.md` — source-verified survey of generic, SGGM, EC-GGM, preprocessing, algebraic-tree, and Semaev-Gröbner bounds; model-gap checklist.
- `RESEARCH_LOG.md` Sec. 221 (sample-complexity verification), 224–225 (SGGM applicability/survey), 234 (Idea 18 launch).
- `SGGM.txt` (`temp/opencode/SGGM.txt`) — extraction of C. Corrigan-Gibbs, A. Henzinger, D. J. Wu, “The Structured Generic-Group Model,” IACR ePrint 2026/384 / EUROCRYPT 2026, Appendix B (Definitions B.1–B.2, Lemmas B.3–B.4, Theorems B.1/B.5, proof lines 1350–1622).
- `SAMPLE_COMPLEXITY_VERIFY.md` and `verify_sample_complexity.py` (Sec. 1–2) — sample-complexity lemma proof audit, adaptive counterexample, exact checks.
- `ALGEBRAIC_DECISION_TREES_OPTION.md` — query-model decision-tree lower bounds (M1–M4), preprocessing caveats.
- `EXHAUSTION_STATUS_AND_REOPENING_CRITERIA.md` — reopening Inputs B and E (compact implicit relations; coordinate-aware lower bounds).
- V. Shoup, “Lower Bounds for Discrete Logarithms and Related Problems,” EUROCRYPT 1997; H. Corrigan-Gibbs, D. Kogan, “The Discrete-Logarithm Problem with Preprocessing,” EUROCRYPT 2018; D. J. Bernstein, T. Lange, “Non-uniform Cracks in the Concrete: The Power of Free Precomputation,” ASIACRYPT 2013 (as cited in the survey).

## Audit note (`QUERY_COMPLEXITY_ADVICE_AUDIT.md`, central verdict stands)

Rerun193 lines match mod elapsed,TOTAL VIOLATIONS0, diagnostic counts confirmed.
Correction: ModelF table bit accounting encoding-dependent. L<=S/log2N holds for
explicit fixed-width list, but arbitrary advice encoding with computable Q_j=[x_j]G
gives ceil(log2 binom(N-1,L))~L log2((N-1)/L). Thus S>=(1-o(1))L log2 N false for
general L=o(N); table-alone success1/2 needs Omega(N logN) bits only under explicit
list storage; information-theoretically only Omega(N) bits while still L=Omega(N)
answers. Qualitative S=O(N^(1/3)) conclusions survive. Minor: x-only RR
parenthetical; Thm3.2 quantifier order; proof-line +2 proxy; delta T condition eps
factor; wording (no total-time improvement over generic N^(1/3), rational-test
domain, extra zeros). No O(n^(1/3))/ECDLP claim.
