# Coordinate-Aware Lower Bounds for Discrete Logarithms: A Source-Verified Literature Survey

**Date:** 16 December 2026  
**Scope:** ordinary prime-field ECDLP; coordinate-aware lower bounds and generic-group-style models; delivered for the post-exhaustion coordinate-aware track (RESEARCH_LOG Sec.219–222; EXHAUSTION_STATUS_AND_REOPENING_CRITERIA.md Input E).  
**Status:** literature survey / model-gap analysis only. No algorithm, no attack, and no `O(n^(1/3))` or ECDLP claim is made or implied.  
**Deliverable:** this file only; no existing workspace files modified.

---

## 0. Source-verification note

Sources read directly for this survey:

- Workspace context: `RESEARCH_LOG.md` Sec.219–222; `EXHAUSTION_STATUS_AND_REOPENING_CRITERIA.md`; `ALGEBRAIC_DECISION_TREES_OPTION.md`; `CIRCUIT_ALGEBRAIC_OPTION.md`; `COORDINATE_RECURRENCE_LOWER_BOUND.md`.
- SGGM: supplied extraction `temp/opencode/SGGM.txt`; author PDF `https://www.cs.utexas.edu/~dwu4/papers/SGGM.pdf` (36 pp., downloaded and text-extracted; SHA-256 identical to the OpenCryptology capture `2026-05-12` of ePrint 2026/384). The ePrint PDF endpoint returned HTTP 403 from this environment; I could not inspect a separately hosted ePrint PDF. Statements below about "the available SGGM version" refer to the author PDF / supplied extraction.
- External PDFs downloaded and text-extracted where quoted: Maurer 2005 (`Maurer05.pdf`), Groth–Shoup (`2021/1330` author-hosted PDF), Wang et al. 2025/1930 (NSF PAR mirror), Shoup 1997 revised PDF (prose checked against the published abstract/snippets; the downloaded PDF has broken text encoding).
- Publisher pages / Crossref metadata / ePrint HTML pages checked for titles, authors, venues, DOIs, and abstracts.
- **Important source discrepancy:** the SGGM abstract claims lower bounds for "small integers, smooth polynomials, and elliptic-curve points", but the body of the available 36-page author PDF treats integers and F₂-polynomials explicitly and does **not** contain a formal elliptic-curve-points construction or theorem. Section 5.3 instead lists "special-case algorithms for elliptic-curve discrete log [69]" among algorithms "we have not yet attempted to model." See §5 below. This is a source-verified finding, not an inference that no later version contains such a section.

---

## 1. Executive summary

1. **Classic generic-group models (Shoup 1997; Maurer 2005; and their descendants) exclude coordinate arithmetic by definition.** They charge only group-oracle queries (and sometimes tests of equality/relations on opaque handles). They prove unconditional information-theoretic lower bounds such as `Ω(√q)` group operations for discrete log in prime-order groups. They say nothing against an algorithm that computes the group law itself from explicit `x,y ∈ F_p` coordinates.
2. **EC-GGM (Groth–Shoup, EUROCRYPT 2022) is still a random-encoding generic model.** It gives labels the *format* of curve points `(x,y)` and preserves identity, negation, and the `x`-coordinate conversion-function interface, but the encoding `π: Z_q → E` is random and the paper explicitly says it does not use the usual group law of `E`. It models ECDSA-specific interface/malleability issues, not algorithms that exploit the curve equation and consistent coordinate arithmetic.
3. **SGGM (Corrigan-Gibbs–Henzinger–Wu, 2026) is the closest formal framework for restricted non-generic structure.** An `(L, ⋆)`-structured generic-group algorithm gets **free** access to a partial commutative, uniquely-factorable binary function `⋆` on labels, subject to `ℓ_i ⋆ ℓ_j = O_σ(ℓ_i,ℓ_j)` wherever defined. If a `δ` fraction of `|L|` labels are **constrained by star** (Def. 3.1), any `T`-query algorithm has advantage at most `δn(3T+2)/q + (3T+1)^2/q + 1/n` (Theorem 3.2), giving `T = Ω(min{√q, 1/δ})`; with `S` bits of preprocessing advice, advantage is `\tilde O(ST^2/q + δT)` (Theorem B.1). The model has matching index-calculus upper bounds (Theorem 4.2) and is tight (Theorem B.5).
4. **SGGM does not cover full coordinate arithmetic in `x,y` for elliptic-curve points.** Its free object is a *partial label operation agreeing with the group operation* on at most a `δ` fraction of labels, not field arithmetic on coordinate representations. The paper's concrete instantiations are integer smoothness/small-integer multiplication and `F_2`-polynomial smoothness; the elliptic-curve-points mention appears only in the abstract, with no formal `(L, ⋆)`, `δ`, or theorem in the available body. An EC instantiation consistent with SGGM would at most expose structured label relations on `δ|L|` point labels; `δ` is the fraction of labels appearing in a defined `⋆` product, and for `δ = Ω(1)` the SGGM lower bound is trivial (`1/δ = O(1)`). To rule out a `T = n^(1/3)`-query algorithm, the theorem requires `δ = O(n^(-1/3))` (for constant advantage).
5. **Why this does not rule out a hypothetical `O(n^(1/3))` coordinate algorithm:** every model above either excludes coordinate arithmetic (Shoup, Maurer, preprocessing variants, SGGM's star unless `δ=1`), randomizes away its algebraic consistency (EC-GGM), or applies only to restricted decision/algebraic problems over the reals (algebraic computation trees) or to a specific solver (Yokoyama et al.'s naive Semaev Gröbner analysis). None proves a lower bound for algorithms that compute with true `F_p` coordinates of `P, Q` and rational chord–tangent formulas on all point labels.
6. **Workspace-local coordinate-aware results are narrow:** algebraic decision-tree/query lower bounds (unconditional in query models; conditional on 6SUM/3SUM-indexing), Boolean/arithmetic circuit observations (no unconditional circuit lower bound; maximal degree in toys), and the divisor bound for exact consecutive linear recurrences of `x(P+iG)`/`y(P+iG)` (`d ≥ ceil((L−2)/3)` / `ceil((L−3)/4)` in the basic form). These do not constitute a general coordinate-arithmetic lower bound either.
7. **Open model-design target (Input E):** a formal model with (i) true coordinate labels tied to scalar multiples, (ii) charged field/bit operations on all coordinates, (iii) a parameter measuring accessible non-generic coordinate structure that is not just a small-`δ` local star, (iv) consistency across the point at infinity, negation/x-orbits, and anomalous/special curves, (v) preprocessing and memory accounting, and (vi) a non-vacuous lower bound or tradeoff theorem. No such published model was located.

---

## 2. Core models and results

### 2.1 Shoup 1997: generic-group lower bound

**Reference:** V. Shoup, "Lower Bounds for Discrete Logarithms and Related Problems", EUROCRYPT '97, LNCS 1233, pp. 256–266, DOI `10.1007/3-540-69053-0_18`; revised PDF `https://www.shoup.net/papers/dlbounds1.pdf`.

**Model (as restated in SGGM §2.1).** For group order `n` and label space `L ⊆ {0,1}^*` of size `n`, a labeling function `σ: Z_n → L` is injective. An algorithm in Shoup's GGM may not access `σ` directly; it interacts with labels via the group-operation oracle `O_σ`: on labels `ℓ_i, ℓ_j`, compute `i = σ^{-1}(ℓ_i)`, `j = σ^{-1}(ℓ_j)`, return `σ(i+j mod n)`; return `⊥` if an argument is not in the range of `σ`.

**Result.** Shoup proves that any generic algorithm must perform `Ω(p^(1/2))` group operations, where `p` is the largest prime dividing the group order, for constant success probability. In the standard prime-order statement: a generic algorithm making `m` group operations solves DL with probability at most `O(m^2/p)`. (Shoup's paper also treats related problems such as Diffie–Hellman.)

**Coordinate arithmetic allowed:** none. Labels are opaque random bitstrings; the only useful access to group structure is `O_σ` and label equality. The proof tracks each label by a linear polynomial in the secret `x`; a collision between distinct polynomials occurs with probability at most degree/`p`.

---

### 2.2 Maurer 2005: abstract models of computation

**Reference:** U. Maurer, "Abstract Models of Computation in Cryptography", Cryptography and Coding 2005, LNCS 3796, pp. 1–12, DOI `10.1007/11586821_1`; PDF `https://crypto.ethz.ch/publications/files/Maurer05.pdf`.

**Model.** An algorithm interacts with a black box with hidden internal state variables; the box permits a specified set of operations `Π` on internal state variables and reports output only by allowing tests of relations `Σ` among state variables. Generic algorithms correspond to the case where only equality (and possibly an abstract total order `≼`) can be tested. In the DL extraction formulation, the algorithm inputs constants, applies operations, and learns when a collision/relation occurs; the order relation allows ordered tables (BSGS). This framework also covers adding extra relation oracles (e.g., DDH or low-degree product relations).

**Representative results.**
- Theorem 1: for group operation `⋆` on set `S`, `Π = C ∪ {x ↦ x⋆a}`, `Σ = {=}`, the success probability of every `k`-step extraction algorithm is at most `4k^2/|S|` (and `km/|S|` with memory bound `m`).
- Theorem 2: for `S = Z_n`, `Π = C ∪ {+}`, `Σ = {=}`, success probability is at most `(1/2)k^2/q` and `km/q` with memory bound `m`.
- Theorem 3: adding the product relation `prod_n` (`Σ = {=, prod_n}`) yields the stated bound (up to lower-order `k`-terms) and concludes that every algorithm with constant success probability has complexity at least `Ω(q^(1/3))` — a restricted model with an algebraic relation oracle, not coordinate access.
- The abstract explicitly notes generic lower bounds even with DDH and/or low-degree relation oracles.

**Coordinate arithmetic allowed:** none; handles are abstract black-box state variables. The model can add relation tests, but not a representation of group elements as `F_p` coordinates.

---

### 2.3 Unifying generic group models (2020) and Shoup-vs-Maurer labeling

**Reference:** U. Maurer, C. Portmann, J. Zhu, "Unifying Generic Group Models", IACR ePrint 2020/996, `https://eprint.iacr.org/2020/996`.

**Contribution.** Views a model as a set of games with the same interaction type and uses reductions between games to establish a hierarchy of generic-group models. Proposes extensions with different queries capturing different information an algorithm may use. Uses the hierarchy to (i) strengthen the model in which BSGS is proven and weaken the model in which the matching lower bound is proven, and (ii) align mismatching models for DL with preprocessing (weaken the lower-bound model, strengthen the upper-bound model). Preprint; no coordinate-aware structure is introduced.

**Related labeling clarification (not in the required list but directly relevant):** M. Zhandry, "To Label, or Not to Label (in Generic Groups)", CRYPTO 2022, LNCS 13509, pp. 66–96, DOI `10.1007/978-3-031-15982-4_3`, ePrint 2022/226. Shows Shoup's (labeled) and Maurer's (handle-based) GGMs are not equivalent: Maurer does not capture many textbook constructions that Shoup does; any construction captured by Maurer is captured by Shoup; single-stage security is equivalent, but Shoup security is strictly stronger for some multi-stage games. Relevant to any argument that casually equates "generic" models.

---

### 2.4 Generic-group reductions, preprocessing, and the 2023 geometric-search framework

**Key references.**
- H. Corrigan-Gibbs, D. Kogan, "The Discrete-Logarithm Problem with Preprocessing", EUROCRYPT 2018, LNCS 10821, pp. 415–447, DOI `10.1007/978-3-319-78375-8_14`, ePrint 2017/1113. Any generic DL algorithm with preprocessing using an `S`-bit advice string, online time `T`, and success probability `ε` in prime order `N` must satisfy `S T^2 = \tilde Ω(ε N)`. Tight up to log factors; also CDH/DDH/multiple-DL.
- S. Coretti, Y. Dodis, S. Guo, "Non-Uniform Bounds in the Random-Permutation, Ideal-Cipher, and Generic-Group Models", CRYPTO 2018, LNCS 10991, pp. 693–721, DOI `10.1007/978-3-319-96884-1_23`. Defines auxiliary-input (`AI-GGM`) and bit-fixing (`BF-GGM`) generic-group models; shows BF-GGM bounds can carry to AI-GGM (preprocessing); bit-fixing bound of the form `(T^2 + PT)/q`.
- D. J. Bernstein, T. Lange, "Non-uniform Cracks in the Concrete: The Power of Free Precomputation", ASIACRYPT 2013, LNCS 8270, pp. 321–340, DOI `10.1007/978-3-642-42045-0_17`, ePrint 2012/318. Free-precomputation/non-uniform attack context showing why preprocessing time must be charged in concrete security; SGGM and CK18 discuss the resulting preprocessing tradeoffs.
- **2023 paper:** B. Auerbach, C. Hoffmann, G. Pascual-Perez, "Generic-Group Lower Bounds via Reductions Between Geometric-Search Problems: With and Without Preprocessing", TCC 2023, LNCS 14371, pp. 301–330, DOI `10.1007/978-3-031-48621-0_11`, ePrint 2023/808.

**What AHPP 2023 does.** Following Yun (EUROCRYPT 2015), reduces the security of a large class of generic-group problems (`MI-Uber`, covering `d`-strong DL/DH inversion, multi-instance CDH, Uber assumptions, decisional oracles) to corresponding **geometric search problems**, and reduces those to variants of the search-by-hypersurface problem. In the geometric problem, a secret vector `x` is uniform in `Z_p^t` and an `Eval` oracle answers whether `F(x)=0` for a queried polynomial; the adversary must output an admissible affine combination agreeing at `x`. Works for Shoup's GGM in full generality and extends to the bit-fixing GGM (hence preprocessing); yields new preprocessing bounds. This is a proof-technique/transfer framework for generic-group bounds, not a model of coordinate arithmetic.

**Coordinate arithmetic allowed:** none; all lower bounds concern query access to a generic group oracle, possibly with arbitrary advice about the labeling function (global leakage) or presampled labels.

---

### 2.5 Groth–Shoup EC-GGM (EUROCRYPT 2022)

**Reference:** J. Groth, V. Shoup, "On the Security of ECDSA with Additive Key Derivation and Presignatures", EUROCRYPT 2022, LNCS 13275, pp. 365–396, DOI `10.1007/978-3-031-06944-4_13`, ePrint 2021/1330.

**Definition (quoted/paraphrased from §2 of the paper).** `E` is defined by `y^2 = F(x)` over `Z_p` and has `q` points including the point at infinity `O`, with `p,q` odd primes; `E^*` is the set of non-zero points `(x,y) ∈ Z_p × Z_p` satisfying `y^2 = F(x)`. For `P=(x,y) ∈ E^*`, `−P = (x,−y)`. An **encoding function** is an injective `π: Z_q → E` that is identity preserving (`π(0)=O`) and inverse preserving (`π(−i) = −π(i)`). The group oracle `O_grp` chooses `π` at random from all such encoding functions and answers:
- `(map, i)` for `i ∈ Z_q`: return `π(i)`;
- `(add, P_1, P_2)` for `P_1,P_2 ∈ E`: return `π(π^{-1}(P_1) + π^{-1}(P_2))`.

**What it models (and what it does not).** Notes in the paper state: the random choice of `π` hides relations between group elements; "to make things more realistic in terms of the ECDSA conversion function, the encodings themselves have the same format as in a concrete elliptic curve, **even though we do not at all use the group law of an elliptic curve**"; the relation between a point and its inverse (same `x`-coordinate) is preserved; the model covers prime-order cofactor-1 curves over `Z_p` (all "secp" curves). The paper also says: "From now on, we shall not be making any use of the usual group law for `E`, but simply treat `E` as a set."

- **Allowed non-generic behavior:** algorithm can inspect the point encoding format `(x,y)` and read the `x`-coordinate (for the ECDSA conversion function), test equality/negation, and use `map`/`add` oracles. Because `π` is a random encoding, the coordinates of `π(i)` are not the true coordinates of `[i]G` under the Weierstrass group law and carry no algebraic relation to `i` beyond the format and `x(−P)=x(P)` symmetry.
- **Not modeled:** computing the group law or scalar multiples from `x,y` coordinates using field arithmetic; bounded coordinate queries; any use of the curve's rational addition formulas. The model deliberately randomizes these away.

---

### 2.6 Structured Generic-Group Model (SGGM), 2026

**Reference:** H. Corrigan-Gibbs, A. Henzinger, D. J. Wu, "The Structured Generic-Group Model", EUROCRYPT 2026, LNCS pp. 95–124, DOI `10.1007/978-3-032-25330-9_4`; IACR ePrint 2026/384, `https://eprint.iacr.org/2026/384`; author PDF `https://www.cs.utexas.edu/~dwu4/papers/SGGM.pdf`. Source basis: author PDF (36 pp.) / supplied extraction; exact wording below follows that text.

#### 2.6.1 Definitions and exact conditions

**Definition 2.2 (Structured label space).** For a finite set `L` and partial binary function `⋆: L^2 → L`, `(L,⋆)` is a structured label space of order `n` if `|L| = n` and `(L,⋆)` is a commutative monoid with unique factorization. Concretely:
- *Associativity*: for all `ℓ_1,ℓ_2,ℓ_3 ∈ L` where `(ℓ_1⋆ℓ_2)` and `(ℓ_1⋆ℓ_2)⋆ℓ_3` are defined, `(ℓ_1⋆ℓ_2)⋆ℓ_3 = ℓ_1⋆(ℓ_2⋆ℓ_3)`.
- *Commutativity*: `ℓ_1⋆ℓ_2 = ℓ_2⋆ℓ_1`; if one is defined so is the other.
- *Identity*: there is `ℓ ∈ L` with `ℓ⋆ℓ' = ℓ'⋆ℓ = ℓ'` for all `ℓ'`.
- *Unique factorization*: `ℓ` is "prime" if it is not an identity element and there are no `ℓ_1,ℓ_2 ∈ L \ {ℓ}` with `ℓ_1⋆ℓ_2 = ℓ`. Every label is either an identity, prime, or satisfies `ℓ_1⋆⋯⋆ℓ_t = ℓ` for a unique set of primes. (Labels not expressible by any defined product are vacuously "prime" under this definition.)

**Definition 2.3 (Structured labeling function).** For structured label space `(L,⋆)` of order at least `n`, a structured labeling function of order `n` is an injective `σ: Z_n → L` whose group-operation oracle `O_σ` "agrees with" `⋆` wherever `⋆` is defined: for all `ℓ_i, ℓ_j ∈ L` such that `ℓ_i, ℓ_j` are in the image of `σ` and `ℓ_i ⋆ ℓ_j` is defined,
`ℓ_i ⋆ ℓ_j = O_σ(ℓ_i, ℓ_j)`.

**Definition 2.4 (DL in SGGM).** `DLAdv_{(L,⋆)}[A,D] := Pr[ A^{O_σ}(σ(1), σ(x)) = x : σ ← D, x ←_R Z_n ]`. The distribution `D` over structured labeling functions is explicitly part of the definition (unlike Shoup's uniform random labeling); lower bounds exhibit a hard `D`.

**Free star, charged oracle.** An algorithm has free access to `⋆`; the only charged resource for the lower bound is the number of group-operation oracle queries `T`. Quote: *"we measure the running time of an algorithm in the structured generic-group model only by the number of group-operation oracle queries it makes. All other computation—including evaluation of the ⋆ function—is for free. Not charging the algorithm for computation yields stronger lower bounds."*

**Definition 3.1 (Constrained by star).** For `ℓ ∈ L`, `ℓ` is constrained by star if either (a) there exists a non-identity `ℓ'` where `ℓ ⋆ ℓ'` is defined; or (b) there exist labels `ℓ_1, ℓ_2 ≠ ℓ` such that `ℓ_1 ⋆ ℓ_2 = ℓ`. Let `δ` be the fraction of elements in `L` constrained by `⋆` (so at most `δn` labels for `|L|=n`). In the proof of Theorem 3.2, the hard distribution fixes `σ^{-1}(ℓ) := σ_0^{-1}(ℓ)` on all constrained labels `ℓ` (for an arbitrary valid `σ_0`) and assigns random distinct discrete logs to all other labels.

#### 2.6.2 Main lower bound

**Theorem 3.2 (Hardness of DL in SGGM).** *Let `(L,⋆)` be a structured label space such that there exists at least one structured labeling function of order `n` over `(L,⋆)`. Let `δ` denote the fraction of elements in `L` constrained by `⋆`, in the sense of Definition 3.1, and let `q` be the largest prime divisor of `n`. Then there exists a distribution `D` over structured labeling functions such that for all `T`-query DL algorithms `A` in the `(L,⋆)`-structured generic-group model,*
`DLAdv_{(L,⋆)}[A,D] ≤ δ n (3T+2)/q + (3T+1)^2/q + 1/n.`

Consequently (abstract/introduction) any DL algorithm in a prime-order `q` group exploiting the structure of at most a `δ` fraction of group elements must run in time `Ω(min{√q, 1/δ})`. The proof uses a lazy-sampling hybrid with pre-populated table entries for the constrained labels (at most `δn`), a formal-polynomial hybrid as in Shoup, and a union bound: probability the challenge label is already in the constrained table is `δ`; at most `3T+1` polynomials are evaluated, each colliding with `δn` constants or `3T` other polynomials with probability at most `1/q`; in the final hybrid the adversary's view is independent of `x`, giving `1/n`.

**Theorem B.1 (Preprocessing lower bound).** *Let `(L,⋆)` be a structured label space of size at least `q` such that there exists at least one structured labeling function of prime order `q` over `(L,⋆)`. Let `δ` be the fraction of elements in `L` constrained by `⋆`. Then there exists a distribution `D` over structured labeling functions such that all algorithms `A` in the `(L,⋆)`-structured generic-group model of order `q`, using `S` bits of preprocessed advice and `T` online group-operation oracle queries, have*
`DLAdv_{(L,⋆)}[A,D] ≤ \tilde O(S T^2/q + δ T).`

(Preprocessing model: offline `A_0` makes any number of group-oracle queries and outputs an `S`-bit advice string; online `A_1` gets the advice and `σ(x)`, makes at most `T` group-oracle queries, and outputs `x`. `S = O(1)` recovers the plain SGGM.) The proof is a compression/incompressibility argument with the table prepopulated by the `k = δq` star-constrained discrete logs; the resulting compressed length is `log((q−k)!) + S − εq/\tilde O(T^2) + δq/T + O(1)`, giving the bound. Note `δT` (not `δT^2`) appears because a star constraint is local (touches at most three values of `σ`) whereas one bit of arbitrary advice can depend on the whole labeling function.

**Theorem B.5 (Tightness).** For every prime `q` and `δ ∈ [0,1]`, there exists a partial function `⋆_δ: L^2 → L` with at most `δq` constrained elements and a (preprocessing) algorithm in the `(L,⋆_δ)`-SGGM with `DLAdv ≥ \tilde Ω(S T^2/q + δT)`. Thus no better bound is possible for the model without restricting the allowed label spaces. (When `ST^2 > δT`, generic preprocessing algorithms achieve `\tilde Ω(ST^2/q)`; when `ST^2 ≤ δT`, `⋆_δ(ℓ_1,ℓ_i) = ℓ_{i+1}` for `i ∈ [δn]` gives a list of `δq` known discrete logs and a re-randomization trial succeeds with probability `≈ δT`.)

#### 2.6.3 Matching index-calculus upper bound in SGGM

**Definition 4.1 (Factoring over a set).** For a set `S ⊆ L` of primes, `ℓ` factors over `S` if there exist `ℓ_1,...,ℓ_t ∈ S` with `ℓ = ℓ_1 ⋆ ⋯ ⋆ ℓ_t`.

**Theorem 4.2 (Index calculus in SGGM, based on Pomerance).** *Let `(L,⋆)` be a structured label space of order `n`, and let `S ⊆ L` be a size-`k` set such that a `γ`-fraction of labels in `L` factor over `S`. Then there is an algorithm in the `(L,⋆)`-structured generic-group model of order `n` that makes `T = O((1/γ) k log^2 k log n)` group-operation oracle queries and, for all distributions `D`, satisfies `DLAdv[A,D] ≥ 1 − (log n)/k`. In the RAM model it runs in time `poly(k, 1/γ, log n) + T·F`, where `F` is the time needed to factor a label over `S`.*

- **Corollary 4.5 (Z_q^*):** for prime `q`, DL in `Z_q^*` runs in expected time `exp(O(√(log q log log q)))` (with `k = L(q) = exp(√(log q log log q))` and inverse-smoothness `γ`; uses trial division as the factoring procedure). This is the rigorous Pomerance-type index calculus, not the number-field sieve.
- **Interpretation:** the model is expressive enough to capture subexponential index calculus with a suitable `⋆` (e.g., integer/polynomial multiplication on smooth labels); where a small factor base with smoothness density `γ ≈ 1/k` exists, Theorem 4.2 matches Theorem 3.2's oracle-query lower bound up to logs, so index calculus is optimal among algorithms using only that `⋆`. When such a small factor base does not exist, or when `γ` is large (so `δ = 1/k` is not small), the lower bound gives no subexponential hardness.

#### 2.6.4 Concrete applications in §5 (source-verified)

- **Model 1: multiplying small integers for free.** `L_{Z_p^*} = {ℓ_1,...,ℓ_{p−1}}` (labels for `Z_p^*`); `⋆^{small B}` defined for `i,j ∈ Z_p^* ⊆ Z` if `i·j ≤ B` over `Z`, with `ℓ_i ⋆^{small B} ℓ_j = ℓ_{ij}`. `δ = B/p`. **Corollary 5.1:** `q` largest prime divisor of `p−1`; `∃ D` such that every `A` in the `(L_{Z_p^*}, ⋆^{small B})`-SGGM of order `p−1` has `DLAdv ≤ O(BT/q + T^2/q)`; constant advantage needs `T = Ω(min{q/B, √q})`. Tightness via **Corollary 5.2:** algorithm in `(L_{Z_p^*}, ⋆^B)` makes `T = \tilde O(p/B)·exp(O(√(log B log log B)))` group-oracle queries with advantage `≥ 1/2`; for `B = p^ε` the time is `p^{1−ε+o(1)} = q^{1+o(1)}/B`, matching Corollary 5.1 up to `o(1)`.
- **Model 1 (second part): factoring smooth integers for free.** `⋆^{smooth B}` defined for `i,j ∈ Z_p^*` if both `i` and `j` factor into primes `≤ B`; labels `ℓ_i` for integers. **Corollary 5.3:** for `B = exp(O(√(log p log log p)))` and `q` the largest prime factor of `p−1` (with `q = Ω(p)` for the consequence), `∃ D` with `DLAdv ≤ (Tp/q)·exp(−Ω(√(log p log log p))) + O(T^2/q)`. Corollary says constant advantage requires `T ≥ exp(Ω(√(log p log log p)))`; matching upper bound from Theorem 4.2.
- **§5.2: polynomial smoothness.** `L_{F^*} = {ℓ_f : f ∈ F_2[X], deg(f) < n}` for `F^* = F_{2^n}^*`; `S_B = {ℓ_f : f factors into irreducibles of degree < B}`; `⋆_B` defined when both `ℓ_f,ℓ_g` are `B`-smooth and `deg(f)+deg(g) < n`. Lemma 5.4 (Odlyzko): `|S_B|/|L_{F^*}| = (B/n)^{(1+o(1)) n/B}` for `n^{1/100} < B < n^{99/100}`. **Corollary 5.5:** for `q` the largest prime divisor of `2^n − 1`, `∃ D` with `DLAdv ≤ (2^n−1)·(T/q)·(B/n)^{(1+o(1)) n/B} + O(T^2/q)`; with `B=√n` and `q=Θ(2^n)`, constant advantage requires subexponential time (the paper's displayed text writes `T ≥ exp(\tilde Ω(√log n))`; the explicit density/δ expression gives the meaningful subexponential-in-`n` scaling, matching **Corollary 5.6**: an algorithm with `T = 2^{\tilde O(√n)}` group-oracle queries and advantage `≥ 1/2`).
- **§5.3 "Other applications."** Explicitly says many non-generic algorithms are *not yet modeled*, including Gaussian integers, function-field sieve, hyperelliptic-curve DL, and "special-case algorithms for elliptic-curve discrete log [69]". It sketches a possible NFS extension with two factorizations per label (rational primes and prime ideals in a number field `K`). No elliptic-curve-points model, `⋆`, `δ`, corollary, or theorem appears in the body of the available version. **The only mentions of "elliptic-curve points" are the abstract sentence and the "special-case algorithms for elliptic-curve discrete log [69]" sentence in §5.3.**
- **§7 Conclusion open question:** for free integer factoring of labels (star `⋆_m` defined by `ℓ_a⋆ℓ_b=ℓ_c` when `a·b=c`), "an overwhelming fraction of labels in `L_m` are involved in `⋆_m` constraints, so the lower bounds of Section 3 are useless here." This is the model's own explicit acknowledgment that the framework is weak when most labels carry structure (i.e., large `δ`).

#### 2.6.5 Worked-intuition note: why SGGM is not a coordinate-arithmetic model

SGGM's free `⋆` must (i) be a partial commutative uniquely-factorable monoid on labels, and (ii) agree with the group operation `O_σ` wherever defined. This is naturally suited to *multiplicative factorization* structures (integers, polynomials) where `⋆` is multiplication and the group is the multiplicative group. For elliptic-curve points, the group law is not a factorization monoid on coordinates, and field operations `+,·` on `x,y` do not agree with point addition. One could define `⋆` as a partial point-addition relation on a restricted set of labels, but then it only gives free additions among constrained labels; it still grants no free field arithmetic on coordinates. See §5.

---

### 2.7 Limitations of Shoup's GGM (2025/1930)

**Reference:** T. Wang, C. Zhang, H.-S. Zhou, X. Wang, P. Chen, W. Wang, K. Ren, C. Chen, "Attention is still what you need: Another Round of Exploring Shoup's GGM", ASIACRYPT 2025, LNCS 16248, pp. 239–271, DOI `10.1007/978-981-95-5113-2_8`, ePrint 2025/1930 (PDF also at `https://par.nsf.gov/servlets/purl/10655064`).

**Main findings (from the paper's abstract/introduction).** Shoup's GGM typically uses sufficiently long encodings so generic algorithms cannot guess valid labels, yielding **sparse** labels (sparse GGM). The paper proves:
- **Groups with admissible encodings (AE) and black-box separation:** Shoup's GGM is typically instantiated with elliptic-curve groups, which admit admissible encodings (functions mapping `Z_N` to elliptic-curve points). The paper establishes a black-box separation showing sparse GGM fails to capture cryptographic groups that are both CDH-secure and compatible with admissible encodings.
- **Comparison with EC-GGM:** EC-GGM "inherently yields CDH-secure groups with admissible encodings"; within indifferentiability, **EC-GGM is strictly stronger than sparse GGM**.
- **Dense groups:** revisits dense encodings (`m−λ ≤ Θ(log λ)`) and gives a black-box separation between CDH-secure dense groups and sparse GGM.
- **Bilinear extension:** extends to sparse generic bilinear group model (GBM).
- **Conclusion:** sparse GGM feasibility/impossibility results should be interpreted in a fine-grained way; standard Shoup GGM with sparse labels does not simply capture all concrete EC groups; motivates EC-GGM/dense GGM for proofs.

**Relevance:** these are limitations on the *encoding/instantiation* side of Shoup GGM, not a coordinate-arithmetic lower-bound model. They strengthen the caution that a GGM lower bound is a statement about the idealized label/oracle model, not a proof that concrete EC algorithms are limited to generic query complexity. They do not supply any coordinate-aware lower bound on ECDLP.

---

### 2.8 Projective coordinate leakage (Naccache–Smart–Stern 2004)

**Reference:** D. Naccache, N. P. Smart, J. Stern, "Projective Coordinates Leak", EUROCRYPT 2004, LNCS 3027, pp. 257–267, DOI `10.1007/978-3-540-24676-3_16`, ePrint 2003/191.

**Result.** Denoting `P = [k]G` the elliptic-curve double-and-add multiplication of public base `G` by secret `k`, allowing an adversary access to the *projective representation* of `P` obtained using a particular double-and-add method may reveal information about `k`. Access could arise from poor software that does not erase the `Z` coordinate after affine conversion, or from a constrained token subcontracting affine conversion to the outside world. The authors' wider conclusion: "the choice of representation of elliptic curve points can reveal information about their underlying discrete logarithms, hence casting potential doubt on the appropriateness of blindly modelling elliptic-curves as generic groups." Remedy: sanitize `Z` after conversion or randomize `P` before release.

**Status/relevance:** a concrete side-channel/representation-leak result, not a general lower bound and not a sub-`√n` ECDLP attack. It is the classic counterexample to treating representation as irrelevant; it supports the motivation for coordinate-aware models, while also illustrating that leakage is implementation-specific.

---

### 2.9 Algebraic computation tree lower bounds

**References.**
- M. Ben-Or, "Lower Bounds for Algebraic Computation Trees", STOC 1983, pp. 80–86, DOI `10.1145/800061.808735`.
- A. C. Yao, "Lower Bounds by Probabilistic Arguments", FOCS 1983, pp. 420–428, DOI `10.1109/SFCS.1983.30`.
- J. M. Steele, A. C. Yao, "Lower Bounds to Algebraic Decision Trees", J. Algorithms 3(1):1–8, 1982, DOI `10.1016/0196-6774(82)90002-5`.

**Model and representative theorem.** Algebraic computation trees over `R^n` allow operations `+,−,×,÷` (with bounded degrees along root-to-leaf paths) and branching on sign/equality of polynomials. Ben-Or's theorem: for a decision problem `W ⊆ R^n`, the minimum depth `C(W)` of an algebraic computation tree deciding `W` is `Ω(log(max{#(W), #(R^n \ W)}) − n)`, where `#(·)` denotes the number of connected components; fixed-degree algebraic trees also satisfy component-count lower bounds. Classically this yields `Ω(n log n)`-type bounds for problems like element uniqueness/sorting in such models. Yao's probabilistic-argument paper proves related lower bounds for algebraic computation/decision trees; Steele–Yao treat algebraic decision trees.

**Why not directly applicable to prime-field ECDLP.** These models use real numbers and sign tests (or equality in ordered domains). Over `F_p` there is no order and sign branching; the field has finite characteristic and modular reduction; inputs are bit-encoded field elements and the problem is a specific finite-field rational map (`k ↦ x([k]G)`), not a real membership problem. The lower-bound techniques (connected components of real semialgebraic sets, degree) do not transfer to `F_p` decision problems or to arithmetic circuits with modular reduction. They are background for "algebraic lower bounds" but do not give coordinate-aware lower bounds for ordinary prime-field ECDLP.

---

### 2.10 Naive Semaev Gröbner lower bound

**References.**
- I. Semaev, "Summation Polynomials and the Discrete Logarithm Problem on Elliptic Curves", IACR ePrint 2004/031, `https://eprint.iacr.org/2004/031` (introduces summation polynomials `f_n` and the bounded-decomposition index-calculus framework).
- K. Yokoyama, M. Yasuda, Y. Takahashi, J. Kogure, "Complexity Bounds on Semaev's Naive Index Calculus Method for ECDLP", Journal of Mathematical Cryptology 14(1):460–485, 2020, DOI `10.1515/jmc-2019-0029`.

**What is proved (Crossref/abstract verified).** The authors give a "deep analysis of Gröbner basis computation for solving polynomial systems appearing in the point decomposition problem (PDP) in Semaev's *naive* index calculus method." The analysis "relies on linear algebra under simple statistical assumptions on summation polynomials." They show the ideal derived from PDP has a special structure and that its Gröbner basis computation is regarded as an extension of the extended Euclidean algorithm; this yields "a lower bound on the cost of Gröbner basis computation." With that lower bound, "we prove that the naive index calculus method cannot be more efficient than generic methods" (Pollard rho/BSGS) over arbitrary finite fields.

**Status/limits.** This is a solver-specific lower bound for the *naive* Semaev/Gröbner route under statistical assumptions on summation polynomials, not an unconditional lower bound on all coordinate algorithms or all bounded-decomposition algorithms. It does not rule out faster algebraic algorithms for structured factor bases, different decomposition solvers, or other coordinate-aware approaches. It is, however, the main published theorem-level negative result about the direct prime-field summation-polynomial index-calculus route and is consistent with the workspace's negative Semaev/Gröbner toy results.

---

## 3. What non-generic coordinate arithmetic does each model allow?

| Model / result | Labels and oracle access | Arithmetic on `x,y` coordinates allowed? | What it actually captures / bound |
|---|---|---|---|
| **Shoup 1997 GGM** | Random injective labels `σ: Z_n → L ⊆ {0,1}^*`; group-op oracle; label equality | **No** | Generic algorithms only; `Ω(√p)` group ops (probability `O(m^2/p)` for `m` ops) |
| **Maurer 2005 abstract model** | Opaque black-box state variables; allowed operation set `Π`; relation tests `Σ` (e.g., equality, order, product/DDH oracles) | **No** | Generic/abstract-algebraic models; e.g., `Ω(√q)`, `Ω(q^(1/3))` with product-relation oracle |
| **Maurer–Portmann–Zhu 2020** | Games/reductions between generic models; variants with different query types | **No** | Hierarchy/transfer of generic models; aligns BSGS/lower-bound and preprocessing models |
| **Generic-group preprocessing and reductions (CK18, CDG18, AHPP 2023)** | GGM with advice/bit-fixing or reductions via geometric search problems (`Eval` oracle on polynomials in hidden vector) | **No** | Generic preprocessing: `ST^2 = \tilde Ω(εN)`, bit-fixing `(T^2+PT)/q`; transfers bounds across problems |
| **Groth–Shoup EC-GGM (2022)** | `π: Z_q → E` random encoding with identity/inverse preservation; labels are points `(x,y)` in curve format; oracle queries `(map,i)`, `(add,P1,P2)` | **Format/read only; no consistent curve-coordinate arithmetic** | Random `π` hides relations; used for ECDSA conversion function/malleability; explicitly does not use curve group law |
| **SGGM (2026)** | Labels `L`, free partial `⋆` agreeing with group op `O_σ` where defined; charged group-op queries | **No** (unless one instantiates `⋆` as coordinate relation; see §5) | Free structure on `δ`-fraction labels; `T`-query advantage `≤ δn(3T+2)/q + (3T+1)^2/q + 1/n`; preprocessing `\tilde O(ST^2/q+δT)`; index calculus upper bound; tight |
| **Sparse GGM limitations (2025/1930)** | Shoup GGM with sparse/dense encodings; admissible encodings; EC-GGM comparison | **No** | Shows sparse Shoup GGM fails to capture CDH-secure AE-compatible groups; EC-GGM strictly stronger than sparse GGM |
| **Projective coordinate leakage (NSS 2004)** | Concrete implementation: adversary may see projective representation `(X:Y:Z)` of `[k]G` | **Not a lower-bound model** | Particular implementations leak `k`; representation choice matters; warns against blind generic modeling |
| **Algebraic computation trees (Ben-Or/Yao)** | Real inputs; `+,−,×,÷`; sign/equality branching on polynomials | **Not finite-field coordinates** | Depth lower bounds via connected components/degree over `R^n`; no order/modular reduction in `F_p` |
| **Naive Semaev Gröbner bound (Yokoyama et al. 2020)** | Algebraic system from Semaev summation polynomials / point decomposition problem | **Yes, but only analyzes this specific Gröbner solver** | Under statistical assumptions on summation polynomials, naive ICM/Gröbner cannot beat generic methods |

---

## 4. Why generic-like bounds do not rule out an `O(n^(1/3))` coordinate algorithm

1. **Model exclusion is by definition.** Shoup, Maurer, MPZ, CK18/CDG18, and AHPP 2023 all restrict the algorithm to black-box/opaque access plus possibly global advice or extra abstract queries. An algorithm that reads `(x_P, y_P) ∈ F_p^2`, performs field operations modulo `p`, and evaluates the chord–tangent addition/doubling formulas computes the group law without calling any generic oracle. Such an algorithm is not in the class these lower bounds quantify over. The lower bounds are best read as "any fast algorithm must be non-generic", not "no fast algorithm exists" (SGGM introduction makes the analogous point about random-oracle/GGM models).
2. **EC-GGM randomizes away coordinate arithmetic.** Although EC-GGM labels look like points `(x,y) ∈ E^*`, the encoding `π` is a uniformly random injection preserving identity, negation, and x-coordinate format. The true coordinates of `[i]G` are not represented; `π(i)`'s `x,y` have no algebraic chord–tangent relation to `π(i+j)`. An algorithm that exploits the actual curve equation and true coordinates is outside the EC-GGM distribution. EC-GGM was designed to analyze ECDSA's conversion function and avoids the usual group law, so it cannot rule out coordinate attacks either.
3. **SGGM's `δ` is a density of local star-constrained labels, not a measure of coordinate-arithmetic power.**
   - Theorem 3.2 gives a meaningful bound only when `δ` is small: for `n = q` prime, advantage is `≤ ~δT + T^2/n`; to rule out a `T = n^(1/3)`-query algorithm with constant advantage, one needs `δ T = O(1)`, i.e., `δ = O(n^(−1/3))`. If an algorithm exploits structure on a constant fraction of labels (`δ = Ω(1)`), the theorem gives only `Ω(1)` queries (vacuous). SGGM itself states in §7 that when an overwhelming fraction of labels is constrained, the lower bounds are "useless".
   - The star function is evaluated for free, but it is a partial binary operation on labels that must agree with the group operation wherever defined. It is not a free oracle for `F_p` addition/multiplication on `(x,y)` coordinates; a coordinate algorithm's field operations are neither charged nor represented. Conversely, if one tried to put all coordinate arithmetic into `⋆` for all points, the model would have `δ = Ω(1)` and the lower bound would vanish (and arbitrary field ops do not in general satisfy the required unique-factorization monoid plus agreement with group addition).
   - The lower bound's hard distribution fixes only the `δn` constrained labels and randomizes all other labels' discrete logs. This is precisely incompatible with a concrete curve labeling where every `σ(i) = (x(iG), y(iG))` is tied to the group law: a coordinate algorithm can compute relations among unconstrained labels using its own field arithmetic, which the SGGM algorithm is not allowed to do.
4. **The 2023 preprocessing/reduction bounds are generic-group bounds.** AHPP's reductions start from generic-group adversaries and geometric search problems; they do not model coordinate-labeled group elements or charge field arithmetic. They transfer lower bounds between generic problems (e.g., multi-instance CDH, strong DL) and give preprocessing bounds; they do not address a coordinate algorithm at all.
5. **Sparse-GGM limitations cut against over-interpreting GGM, not against coordinate attacks.** 2025/1930 shows sparse Shoup GGM fails to capture CDH-secure groups compatible with admissible encodings, and EC-GGM is strictly stronger than sparse GGM. This says the standard generic model is not a faithful universal model of concrete EC groups; it still provides no positive model or lower bound for full coordinate arithmetic.
6. **Projective leakage shows representation can help in specific implementations.** It is a concrete warning that coordinates/projective `Z` can leak scalar information, not a generic lower bound and not a general sub-`√n` attack.
7. **Algebraic computation tree bounds are over a different domain/model.** Real sign tests, connected components, and degree bounds do not transfer to `F_p` modular arithmetic with no order; they do not address the specific rational map `k ↦ x([k]G)` over a finite field.
8. **Naive Semaev/Gröbner lower bound is algorithm-specific.** Yokoyama et al. prove, under statistical assumptions on summation polynomials, that naive Gröbner-basis index calculus cannot beat generic methods; this is not a lower bound against all coordinate algorithms, improved bounded-decomposition algorithms, or alternative algebraic solvers.

**Consequence for the workspace objective.** An `O(n^(1/3))` ordinary prime-field coordinate algorithm would be non-generic in every model above: it would exploit true coordinate arithmetic on all (or a constant fraction of) point labels, so it lies outside Shoup/Maurer/AHPP/EC-GGM/SGGM's small-`δ` lower-bound regimes. The generic-like bounds do not rule it out; they only show it must use non-generic structure. Conversely, no existing coordinate-aware lower bound rules it out either (see §6–§7).

---

## 5. SGGM and elliptic-curve points: precise scope, role of `δ`, and missing model input

### 5.1 What the available SGGM text actually establishes

- **Abstract:** *"We prove similar lower bounds against algorithms that exploit the structure of small integers, smooth polynomials, and elliptic-curve points."*
- **Body:** §5.1 explicitly constructs `⋆^{small B}` and `⋆^{smooth B}` on `L_{Z_p^*}` and proves Corollaries 5.1–5.3; §5.2 constructs `⋆_B` on `L_{F_{2^n}^*}` and proves Corollaries 5.5–5.6. §5.3 says *"There are many other non-generic discrete-log algorithms that we have not yet attempted to model. These include, for example, the Gaussian integers method [20], the function-field sieve [3,4], algorithms for hyperelliptic-curve discrete log [70], and special-case algorithms for elliptic-curve discrete log [69]. We expect that extensions to the structured generic-group model will be able to capture many of these non-generic algorithms."*
- **No formal EC-points `(L,⋆)`, no `δ` calculation, no EC corollary/theorem** appears in the 36-page author PDF / supplied extraction. The paper's own list of future/other applications includes special-case ECDLP as *not yet modeled*. I therefore treat the abstract's "elliptic-curve points" as an announced scope claim whose formal instantiation is not present in the source I could verify.

### 5.2 If one instantiates SGGM for elliptic-curve points, what is `δ`?

By Definitions 2.2–2.4 and 3.1:

- `L` is a label space of size `≥ n` (typically `|L| = n`) whose labels represent the `n` group elements (if point-coordinate labels are used, each label encodes a point or coordinate pair).
- `σ: Z_n → L` is an injective structured labeling; `O_σ` is the usual group oracle. `⋆` must be a partial commutative uniquely-factorable monoid operation on `L`, and for all labels `ℓ_i,ℓ_j` in the image of `σ` with `ℓ_i ⋆ ℓ_j` defined, `ℓ_i ⋆ ℓ_j = O_σ(ℓ_i,ℓ_j) = σ(i+j mod n)`.
- `δ` = fraction of labels `ℓ ∈ L` **constrained by star** in the formal sense of Definition 3.1: `ℓ` appears as an argument (with a non-identity partner) of a defined `⋆` product, or as the output of a defined `⋆` product whose inputs are both different from `ℓ`.
- Thus `δ` quantifies **how many labels have their group-operation relation partly exposed for free**. The hard distribution in Theorem 3.2 fixes `σ^{-1}` on those `δn` labels to a reference `σ_0` and randomizes the remaining labels' discrete logs. It does **not** quantify the algebraic complexity or degree of coordinate operations, the density of low-degree relations among `x,y`, or the number of field multiplications available.

**What `δ` would have to be for an EC-style SGGM lower bound to say anything against a cube-root-query algorithm:** for prime order `n = q`, Theorem 3.2's advantage is `≈ 3δT + 9T^2/n + o(1)`. To force non-constant failure probability at `T = n^(1/3)`, one needs `δ = O(n^(−1/3))`. For any constant `δ > 0` (e.g., if every point label participates in some free coordinate relation), the theorem gives only `T = Ω(1)` and is vacuous; this is exactly the §7 caveat about `⋆_m` where most labels are constrained.

### 5.3 Is the elliptic-curve-points application only a structured label function over field labels (not full coordinate arithmetic)?

**Yes, necessarily, in the SGGM architecture — and in the source-verified body it is not even formalized.** There are three layers to keep distinct:

1. **Structured labeling over labels:** SGGM is a model of a labeling `σ: Z_n → L` plus a partial operation `⋆` on `L` that agrees with the group law on its domain. Even if `L` consists of encodings of field elements or point-coordinate pairs, the model's only free power is evaluating `⋆` on labels where it is defined. It gives no general field-addition/multiplication oracle on the coordinates, no rational-function evaluation, and no ability to use the curve equation on unconstrained labels.
2. **No coordinate-arithmetic theorem in SGGM:** The paper's theorems are generic statements about `(L,⋆)` plus the concrete integer/polynomial instantiations. No `(L,⋆)` for elliptic-curve points, with a proof that `δ` is small or a lower bound for coordinate arithmetic, appears in the available text. In fact, because `⋆` must agree with point addition and be a uniquely-factorable commutative monoid, one cannot simply set `⋆` to field multiplication/addition on `(x,y)` coordinates: field ops do not equal point addition on labels. One could define `⋆` as a partial point-addition relation on a structured subset of point labels (e.g., a factor-base-like subset where sums stay in the subset and factorization is unique), but that is a model of free group operations on selected labels, **not** of coordinate arithmetic.
3. **Model behavior at δ=1 (full coordinate structure):** If one tried to make `⋆` rich enough to expose structure on all point labels (`δ = 1`), Theorem 3.2 gives `T = Ω(min{√q, 1}) = Ω(1)` — no lower bound. SGGM explicitly notes its bounds are useless when most labels are constrained. So SGGM cannot be used to rule out algorithms using full coordinate arithmetic; it can only give nontrivial lower bounds against algorithms that exploit structure on a small (`δ ≤ ~n^(−1/3)`) fraction of labels.

### 5.4 What extra input would be required to cover arithmetic operations in `x,y` coordinates

To turn an SGGM-style or generic-group-style framework into a **coordinate-aware model** for ordinary prime-field ECDLP, the following additional definitions/theorems are missing (this is the research gap, not a proposed algorithm):

1. **Consistent coordinate-labeled group elements.** Replace arbitrary labels by actual affine/projective coordinate pairs over `F_p`, with a public nonsingular curve `E/F_p` and prime-order `n | #E(F_p)` (cofactor 1 for main deployed curves). Require the labeling to be `σ(i) = (x(iG), y(iG))` (or the corresponding x-only/projective encoding) for all `i ∈ Z_n`, including the point at infinity and the identity `O`; preserve negation `x(−P) = x(P)`, `y(−P) = −y(P)`. This is incompatible with SGGM's hard distribution that randomizes `σ` on unconstrained labels; the lower bound must be proved for a distribution over concrete curves/labelings, or a proof technique that keeps coordinate consistency everywhere.
2. **Charged arithmetic access on all coordinates.** Either allow `F_p` operations `+,−,×,÷` (and modular reduction / bit operations) on every coordinate label with explicit cost, or define a coordinate-relation oracle (e.g., zero tests or interpolation of bounded-degree polynomials in `x(P), y(P)`, with description-degree/query costs). Without a charge model, full coordinate access makes brute-force/index-calculus trivial and no lower bound can hold; with it, the model must prove a tradeoff involving arithmetic operations, queries, preprocessing, memory, and success probability.
3. **A non-density parameter for "accessible coordinate structure."** SGGM's `δ` counts labels touched by a local `⋆` and is useful only when `δ` is small. A coordinate model needs a quantitative parameter capturing how much coordinate arithmetic/algebraic structure the algorithm exploits (degree, number of coordinate queries, size of algebraic circuits or relation descriptions, fraction of coordinates on which special smoothness/boundedness conditions hold, etc.), together with theorems relating that parameter to achievable advantage. Ordinary ECDLP algorithms on all labels correspond to the maximal/`δ=1` case where SGGM gives nothing; the new model must handle that regime or prove explicit impossibility/tradeoffs there.
4. **A two-sorted or linked model for field coordinates vs. group labels.** Since `F_p` addition/multiplication is not the group operation on `E`, a model likely needs linked `F_p`-coordinate registers and group-element labels, with consistency axioms stating that the coordinates in the registers equal `(x(iG), y(iG))` for the group label `σ(i)`. The model must specify how an adversary obtains/updates coordinates of a group element (e.g., via the rational addition law or an oracle) and how correctness/consistency of the simulation is maintained.
5. **A lower-bound technique for arithmetic/algebraic computation over `F_p`.** Existing tools are model-specific: generic collision arguments (Shoup/SGGM), compression/incompressibility (CK18/SGGM B.1), geometric reductions (AHPP), real algebraic tree component bounds (Ben-Or), and solver-specific Gröbner analyses (Yokoyama et al.). None currently gives depth/size lower bounds for general arithmetic circuits with modular reduction or coordinate-valued oracle queries over `F_p`. A new lower-bound argument (or a clearly delimited restricted model in which one can prove one) is required; the workspace's `CIRCUIT_ALGEBRAIC_OPTION.md` notes that circuit-SAT/solver bounds do not supply such a lower bound and that the specific map has no known circuit lower bound.
6. **Preprocessing, memory, and non-uniformity.** SGGM B.1 handles `S` bits of advice with `\tilde O(ST^2/q + δT)`; a coordinate model must specify whether the adversary has preprocessing about the curve/coordinates, whether table memory is charged (Bernstein–Lange/CK18 tradeoffs), and how preprocessing interacts with coordinate arithmetic (the original EXHAUSTION_STATUS criteria require total expected complexity, setup, attempts, extraction, memory, precision).
7. **Sanity checks and falsifiability.** The model should (i) contain ordinary Pollard rho/BSGS and be consistent with the `n^(1/2)` generic lower bound when only the group oracle is used; (ii) explain/capture why the Semaev index-calculus route is conjecturally hard but not known to be sub-rho (and permit Yokoyama et al.'s naive-Gröbner analysis as a special case); (iii) not prove false bounds for curves with anomalous/smart-attack polynomial-time DL or small embedding degree/pairing attacks; (iv) handle x-orbit symmetry, point at infinity, projective-coordinate leakage models, and bit-level modular arithmetic; (v) distinguish proved theorems from heuristic/statistical assumptions explicitly.

---

## 6. Relationship to the workspace programme and local sources

- **Workspace objective and status (Sec.219–222; EXHAUSTION_STATUS):** the practical non-Bernstein `O(n^(1/3+o(1)))` ordinary prime-field ECDLP objective remains open/unachieved; the seventh Codex advisory reports effective exhaustion of the current research toolkit (not a general impossibility theorem) and prioritizes coordinate-aware lower bounds/external expert review. `EXHAUSTION_STATUS` reopening Input E explicitly asks for "quantitative tradeoffs between accessible coordinate arithmetic, representation complexity, and scalar information in models including genuine non-generic elliptic operations," pointing to algebraic decision trees, arithmetic circuit complexity, algebraic query/proof complexity, and extensions of the generic-group model. This survey maps the existing generic/structured-generic/EC-GGM/algebraic-decision-tree literature onto that input and identifies the gap: no published model delivers such tradeoffs for ordinary prime-field `x,y`-coordinate arithmetic.
- **`ALGEBRAIC_DECISION_TREES_OPTION.md`:** proves query-model lower bounds for adaptive decomposition queries: M1 point queries on the `B^m` grid need `Θ(B^m)` evaluations (deterministic and randomized, under the stated promise/occupancy conditions); M2 degree-`D` polynomial/rational target tests have depth `≥ K_eff/D` and path total degree `≥ K_eff` (adaptivity trades query count for degree); M3 a free arbitrary-box/subset oracle decides in 1 query and finds a witness in `Θ(m log B)` queries (the oracle is exactly the missing decomposition mechanism and is not free to implement); M4 pair-sum membership queries require `Ω(M)` (`m=6`) or `Ω(B)` (`m=5`) queries, with conditional linear-space 3SUM-indexing / 6SUM barriers (`Ω(B^{3−o})`, `Ω(B^{4−o})` in the membership-query model) far above the cube-root budget. These are oracle/query-model theorems, **not** arithmetic-circuit lower bounds; compact representations/circuits are not excluded. Relevant to this survey as examples of careful model-specific lower bounds and their stated realization gaps (e.g., coordinate-flip adversary not realizable by actual target `F_T`; occupancy heuristics; conditional barriers).
- **`CIRCUIT_ALGEBRAIC_OPTION.md`:** encodes scalar multiplication as Boolean/arithmetic circuits in bits of the scalar; proved circuit sizes `O(b^3)` gates (schoolbook) or `O(b^2 log b)` (fast multiplication), depth `O(b log b)`; toy exact tests show maximal `F_p`-multilinear degree `b` and no low-degree collapse (with caveats on algebraic immunity tables). Generic SAT/2026 subexponential-SAT/tensor/local-search bounds are far worse than Pollard rho at cryptographic `b`; no unconditional circuit lower bound is known for the explicit map, and the note flags the 2026ETH refutation caveat. This is the workspace's direct encounter with the arithmetic-circuit complexity gap; it reinforces the need for model definitions before any lower-bound claim.
- **`COORDINATE_RECURRENCE_LOWER_BOUND.md`:** proves, via pole divisors, that in the exact consecutive linear recurrence model for translates `X_i(P)=x(P+iG)` and `Y_i(P)=y(P+iG)`, any nonzero combination `Σ_{i=0}^d c_i x(P+iG)` (`d<n`) has pole divisor `Σ_{c_i≠0} 2[−iG]` and at most `2(d+1)` zeros, giving the recurrence lower bound `L−d ≤ 2(d+1) ⇒ d ≥ ceil((L−2)/3)` for `x` (and `L−d ≤ 3(d+1) ⇒ d ≥ ceil((L−3)/4)` for `y`; Abel-sum sharpening gives `ceil((L−1)/3)` and `ceil((L−2)/4)` for prime `n>L`). For general bounded-pole rational observables of total pole degree `R` with non-cancelling translates, `d ≥ ceil((L−R)/(R+1))`. This is a rigorous coordinate-aware **lower bound for a very restricted recurrence class** (exact consecutive linear recurrences in translates of bounded-pole rational functions), not for general DLP algorithms; it does not prove the observed `d ≈ L/2` rank statement and leaves nonlinear EDS/Somos, variable-coefficient, sparse/non-consecutive, and algorithm-level models open.
- **Local-vs-external distinction:** the three workspace notes above are internal negative/structural results; the external literature surveyed in §2 is the relevant published model/theorem landscape. No overlap or contradiction between them was found; the local notes consistently avoid claiming algorithm impossibility outside their stated models.

---

## 7. Open questions and model-design requirements for a coordinate-aware model

No broad mechanism proposals are made; these are literature/model-design questions only.

### 7.1 Concrete open questions

1. **Exact EC-points instantiation of SGGM:** Does a formal `(L,⋆)` for elliptic-curve points exist in any version/companion of SGGM (or elsewhere) with an explicit `δ` and a proved theorem? In the source-verified available version it does not. If one is constructed, which partial label operation `⋆` (consistent with `O_σ` and unique factorization) models a meaningful non-generic EC structure (e.g., small-multiple/smooth-label subsets), what is `δ`, and does Theorem 3.2 or 4.2 give a non-vacuous statement for ordinary prime fields?
2. **Coordinate parameter beyond `δ`:** Can one define a quantitative measure of "accessible coordinate arithmetic" that is meaningful when structure is present on all labels (the `δ=1` regime), and prove a theorem relating it to DL advantage? What should the parameter count — coordinate query degree/description size, fraction of points satisfying algebraic/smoothness conditions, number of field operations, or leakage bits? (This is the direct formal version of Input E.)
3. **Consistency vs. random-label distributions:** Is there a lower-bound technique that can handle a labeling where every label's coordinates are algebraically tied to its discrete log (`σ(i)=(x(iG),y(iG))`), in contrast to SGGM's hard distribution that randomizes all unconstrained labels? Alternatively, can one prove a hardness result for a restricted class of coordinate algorithms (e.g., bounded-degree coordinate queries, bounded number of coordinate queries, algebraic computation trees with equality tests over `F_p`)?
4. **Arithmetic/algebraic lower bounds over `F_p`:** What unconditional or assumption-based lower bounds exist for the specific coordinate map `k ↦ (x([k]G), y([k]G))` in arithmetic circuits with modular reduction or in algebraic query models over `F_p`? Current real algebraic tree/component bounds and solver-specific Gröbner bounds do not apply. The workspace circuit note records no known lower bound for the explicit map; is there a clean restricted algebraization that yields nontrivial bounds?
5. **Relation to semaev/coordinate-query models:** Can the workspace's query-model results (M1–M4 decision trees, union/degree bounds, conditional 6SUM/3SUM-indexing) be combined with coordinate-arithmetic access in a single model, and what lower bound survives? How do they relate to the factor-base/decomposition Pareto frontier in the workspace (e.g., `m=5/6`, total cost `n^(1/3)` requires `C_rej, C_rec ≤ B^{1+o}`)?
6. **Preprocessing with coordinate access:** What is the right analog of SGGM's `S T^2/q + δT` (and CK18's `ST^2 = \tilde Ω(εN)`) when the adversary can preprocess curve coordinates / coordinate tables/advice and perform online coordinate arithmetic? Can preprocessing enable or defeat coordinate-aware lower bounds in a model without arbitrary table storage?
7. **Special curves and consistency:** How should a coordinate-aware model handle curves where coordinate arithmetic makes DL easy (anomalous/Smart, small embedding degree/pairing, extension-field Weil descent, special endomorphisms)? A model over arbitrary `E/F_p` must not imply false lower bounds there; the right formulation may need to parameterize curve invariants or restrict to ordinary prime-field generic curves and prove why special families are excluded.
8. **Projective/bit-level representation:** How can models account for coordinate-representation leakage (NSS 2004) and bit-level modular arithmetic (workspace circuit note) without collapsing to the concrete algorithm? Is there a clean notion of "coordinate format leakage" (e.g., reading `x`-coordinate / `Z` residue) separate from full coordinate arithmetic?

### 7.2 Model-design requirements checklist (for a coordinate-aware lower-bound model)

- [ ] **Concrete label semantics:** labels are true `F_p` coordinates (affine `(x,y)` or x-only/projective), tied for all `n` group elements to scalar multiples of a public base point; identity/point-at-infinity and negation/x-orbit symmetry specified; no random relabeling of unconstrained labels that breaks coordinate consistency.
- [ ] **Access primitives and charge model:** explicit allowed coordinate operations (field `+,−,×,÷`, modular reduction, bit ops; coordinate polynomial zero-test/evaluation queries; equality tests) with costs; explicit preprocessing/advice, memory, and success-probability accounting; the model must not make full coordinate arithmetic free while claiming a nontrivial lower bound.
- [ ] **Non-vacuity parameter:** a measure of accessible non-generic coordinate structure that remains meaningful at `δ=1`/full-label regimes (e.g., query degree/complexity, number of coordinate operations, smoothness/algebraic density, representation bits), with theorems covering ordinary prime-field curves, not only tiny-`δ` regimes.
- [ ] **Consistency/simulation technology:** a hard distribution or reduction that maintains `O_σ` consistency with true coordinate arithmetic for every queried label, including labels the adversary computes itself (not just oracle queries); handling of adversarial coordinate computations/circuits.
- [ ] **Known-algorithm sanity checks:** model must admit and correctly account for Pollard rho, BSGS, generic preprocessing tradeoffs, Semaev summation-polynomial/index-calculus solvers (including Yokoyama et al.-style Gröbner cost), and known coordinate-recurrence/decision-tree results as special cases or comparisons; no contradiction with proved lower bounds (e.g., Shoup/CK18/SGGM in the oracle-only/submodel regime).
- [ ] **Special-case correctness:** no false lower bound for anomalous/Smart curves, small embedding degree/pairing curves, or extension-field/GHS families where coordinate/pairing/Weil-descent algorithms break the prime-field generic bound; ordinary prime-field Weierstrass curves with cofactor 1 as the main target instance.
- [ ] **Proved vs heuristic boundaries:** state assumptions explicitly (e.g., summation-polynomial statistical assumptions, occupancy heuristics, 6SUM/3SUM-indexing, ETH-related caveats in workspace notes); distinguish unconditional theorems from conditional/empirical statements.
- [ ] **Openness / falsifiability:** expose the model's limitations (as SGGM does with Theorem B.5 tightness and the §7 factoring-oracle `δ≈1` caveat); identify which natural non-generic algorithms the model currently cannot capture (number-field sieve, hyperelliptic/EC-special algorithms, full coordinate arithmetic) and what new mathematical input would extend it.

---

## 8. Structured bibliography

### 8.1 Core generic, abstract, preprocessing, and EC-GGM models

1. **V. Shoup**, "Lower Bounds for Discrete Logarithms and Related Problems." *EUROCRYPT 1997*, LNCS 1233, pp. 256–266. DOI: `10.1007/3-540-69053-0_18`. URL: `https://doi.org/10.1007/3-540-69053-0_18`; revised PDF: `https://www.shoup.net/papers/dlbounds1.pdf`.
2. **U. Maurer**, "Abstract Models of Computation in Cryptography." *Cryptography and Coding 2005*, LNCS 3796, pp. 1–12. DOI: `10.1007/11586821_1`. PDF: `https://crypto.ethz.ch/publications/files/Maurer05.pdf`.
3. **U. Maurer, C. Portmann, J. Zhu**, "Unifying Generic Group Models." IACR Cryptology ePrint Archive, Report 2020/996, 2020. URL: `https://eprint.iacr.org/2020/996`.
4. **M. Zhandry**, "To Label, or Not to Label (in Generic Groups)." *CRYPTO 2022*, LNCS 13509, pp. 66–96. DOI: `10.1007/978-3-031-15982-4_3`. ePrint 2022/226: `https://eprint.iacr.org/2022/226`.
5. **H. Corrigan-Gibbs, D. Kogan**, "The Discrete-Logarithm Problem with Preprocessing." *EUROCRYPT 2018*, LNCS 10821, pp. 415–447. DOI: `10.1007/978-3-319-78375-8_14`. ePrint 2017/1113: `https://eprint.iacr.org/2017/1113`.
6. **S. Coretti, Y. Dodis, S. Guo**, "Non-Uniform Bounds in the Random-Permutation, Ideal-Cipher, and Generic-Group Models." *CRYPTO 2018*, LNCS 10991, pp. 693–721. DOI: `10.1007/978-3-319-96884-1_23`.
7. **D. J. Bernstein, T. Lange**, "Non-uniform Cracks in the Concrete: The Power of Free Precomputation." *ASIACRYPT 2013*, LNCS 8270, pp. 321–340. DOI: `10.1007/978-3-642-42045-0_17`. ePrint 2012/318: `https://eprint.iacr.org/2012/318`.
8. **B. Auerbach, C. Hoffmann, G. Pascual-Perez**, "Generic-Group Lower Bounds via Reductions Between Geometric-Search Problems: With and Without Preprocessing." *TCC 2023*, LNCS 14371, pp. 301–330. DOI: `10.1007/978-3-031-48621-0_11`. ePrint 2023/808: `https://eprint.iacr.org/2023/808`.
9. **J. Groth, V. Shoup**, "On the Security of ECDSA with Additive Key Derivation and Presignatures." *EUROCRYPT 2022*, LNCS 13275, pp. 365–396. DOI: `10.1007/978-3-031-06944-4_13`. ePrint 2021/1330: `https://eprint.iacr.org/2021/1330` (author-hosted PDF: `https://internetcomputer.org/whitepapers/On%20the%20security%20of%20ECDSA%20with%20additive%20key%20derivation%20and%20%20presignatures.pdf`).
10. **T. Wang, C. Zhang, H.-S. Zhou, X. Wang, P. Chen, W. Wang, K. Ren, C. Chen**, "Attention is still what you need: Another Round of Exploring Shoup's GGM." *ASIACRYPT 2025*, LNCS 16248, pp. 239–271. DOI: `10.1007/978-981-95-5113-2_8`. ePrint 2025/1930: `https://eprint.iacr.org/2025/1930`; PDF mirror: `https://par.nsf.gov/servlets/purl/10655064`.

### 8.2 SGGM (2026)

11. **H. Corrigan-Gibbs, A. Henzinger, D. J. Wu**, "The Structured Generic-Group Model." *EUROCRYPT 2026*, LNCS, pp. 95–124. DOI: `10.1007/978-3-032-25330-9_4`. IACR ePrint 2026/384: `https://eprint.iacr.org/2026/384`. Author PDF (source-verified for this survey): `https://www.cs.utexas.edu/~dwu4/papers/SGGM.pdf`. Slides (not containing EC-points content): `https://www.cs.utexas.edu/~dwu4/talks/StructuredGGM0526.pdf`.

### 8.3 Representation leakage, algebraic trees, and Semaev/Gröbner

12. **D. Naccache, N. P. Smart, J. Stern**, "Projective Coordinates Leak." *EUROCRYPT 2004*, LNCS 3027, pp. 257–267. DOI: `10.1007/978-3-540-24676-3_16`. ePrint 2003/191: `https://eprint.iacr.org/2003/191`.
13. **M. Ben-Or**, "Lower Bounds for Algebraic Computation Trees." *STOC 1983*, pp. 80–86. DOI: `10.1145/800061.808735`.
14. **A. C. Yao**, "Lower Bounds by Probabilistic Arguments." *FOCS 1983*, pp. 420–428. DOI: `10.1109/SFCS.1983.30`.
15. **J. M. Steele, A. C. Yao**, "Lower Bounds to Algebraic Decision Trees." *Journal of Algorithms* 3(1):1–8, 1982. DOI: `10.1016/0196-6774(82)90002-5`.
16. **I. Semaev**, "Summation Polynomials and the Discrete Logarithm Problem on Elliptic Curves." IACR ePrint 2004/031, 2004. URL: `https://eprint.iacr.org/2004/031`.
17. **K. Yokoyama, M. Yasuda, Y. Takahashi, J. Kogure**, "Complexity Bounds on Semaev's Naive Index Calculus Method for ECDLP." *Journal of Mathematical Cryptology* 14(1):460–485, 2020. DOI: `10.1515/jmc-2019-0029`.

### 8.4 Local workspace sources (not external literature; paths under `workspace`)

- `RESEARCH_LOG.md` Sec.219–222 (16 Dec 2026): exhaustion status, verified propositions, SGGM source located, coordinate-aware lower-bound work.
- `EXHAUSTION_STATUS_AND_REOPENING_CRITERIA.md`: status, observations 1–2, five reopening inputs A–E, gates, disposition.
- `ALGEBRAIC_DECISION_TREES_OPTION.md`: M1–M4 adaptive decomposition query models, unconditional conditional results, scope/audit notes.
- `CIRCUIT_ALGEBRAIC_OPTION.md`: Boolean/arithmetic circuit encoding of scalar multiplication, solver bounds, degree/algebraic-immunity toy table, no-claim caveats.
- `COORDINATE_RECURRENCE_LOWER_BOUND.md`: divisor/pole lower bound for exact consecutive linear recurrences of translated `x`/`y` observables; total-pole-degree generalization; limits (linear exact recurrences only; no `d≈L/2` theorem).

---

## 9. One-paragraph bottom line

Existing generic-group theory (Shoup 1997; Maurer 2005; MPZ 2020; CK18/CDG18/AHPP 2023), EC-GGM (Groth–Shoup 2022), and the 2026 SGGM all provide information-theoretic lower bounds only for algorithms whose access to group elements is through idealized labels/oracles (or, for SGGM, free partial label structure on a small `δ` fraction of labels). They deliberately exclude or randomize away full, consistent `F_p`-coordinate arithmetic; SGGM is the closest framework to non-generic structure but its formal body treats integer/polynomial smoothness models, with only an abstract mention of elliptic-curve points and no EC coordinate-arithmetic theorem. Therefore none of these results rules out a hypothetical `O(n^(1/3))` ordinary prime-field coordinate algorithm, and none provides a proved lower bound against coordinate arithmetic on all point labels. The concrete open research task (Input E) is a new coordinate-aware model with consistent coordinate-labeled group elements, charged field/bit arithmetic, meaningful parameters beyond small-`δ` local star density, preprocessing/memory accounting, special-curve consistency, and a non-vacuous theorem; this is a model/lower-bound problem, not an algorithm claim.

## Audit note (`NONMECH_2026_AUDIT_1.md`, main conclusions stand)

Rerun SGGM toy deterministic exit0/timing0.081->0.082, tables/counts verify;
main conclusions stand (no formal EC-coordinate theorem in SGGM body; no coverage
of genuine Fp coordinate arithmetic). Corrections:
- Survey line55 Maurer Theorem1 misquoted4k^2/|S|; source k^2/(4|S|).
- Analysis line184 wrongly says every labeling admissible for point-addition
  stars; only group isomorphisms sigma(i)=[i]G are (existence suffices).
- B/(p-1) called paper's Model1 bound; paper proof states B/p; B/(p-1) is
  normalized valid upper bound.
- Minor Sec1.6->1.5/TheoremB.5/B.4 wording.
- RESEARCH_LOG "no nontrivial lower bound" needs qualification: sparse x-box
  stars do yield restricted nontrivial SGGM bounds, but no nontrivial bound
  covering genuine coordinate arithmetic or dense/Fp-coordinate access.
References checked live/primary except SGGM hash/LNCS metadata unverifiable.
