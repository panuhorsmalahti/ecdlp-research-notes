# Targeted non-engine prime-field ECDLP literature scan (2024–2026)

**Scope:** classical, generic ordinary prime-field ECDLP mechanisms published/released 2024–2026, excluding the already-reviewed Boolean-tensor/counting-engine galactic papers and the Mahalanobis zero-minor / guess-and-determine papers. No existing files modified. This file only.

## Verdict

**No genuinely new concrete classical prime-field ECDLP mechanism found outside the excluded categories.** The 2024–2026 literature contains (i) the October–December 2026 subexponential cluster, all of which is Boolean-tensor/counting-engine (or explicitly conditional on it) and therefore excluded and galactic; (ii) generic collision/multi-user walk analyses; (iii) quantum/Shor resource estimates; (iv) special-curve, side-channel, implementation, or finite-field-DLP results; and (v) survey/toy/pseudo-index-calculus papers with no concrete sub-rho mechanism. No paper supplies an actionable rational-map/collapse, high-genus, interpolation, pairing/p-adic, or algebraic coordinate mechanism for ordinary prime-field ECDLP that is not already covered or obstructed in the workspace. No breakthrough or `O(n^(1/3))` claim.

## Excluded on sight (already-reviewed category)

- **Akshima et al., ePrint 2026/3187**, “A Subexponential Time Algorithm for Elliptic Curve Discrete Logarithm” — Boolean tensor network encoding of index calculus with randomly hashed factor bases; expected `2^{O(b/(log b)^{1/4})}` using OpenAI contraction algorithm; crossover far beyond deployed curves. Boolean-tensor/counting-engine category.
- **Kaarel Kaarelson, “A Fast Algorithm for Elliptic-Curve Discrete Logarithms” (v1 31 Oct 2026; v2 1 Nov 2026)** — Semaev index calculus with a `p^{o(1)}` decomposition oracle built from the Anthropic `2^{o(n)}` 3-SAT counting engine; expected `p^{2/m+o(1)}`, beats rho asymptotically for `m >= 5`, crossover `log2 log2 p >~ 5e11` (v2 later reduces to `~6.3e7`). Counting-engine galactic category.
- **Liu–Zhang–Ren, ePrint 2026/3020**, “A Deterministic Subexponential-time Algorithm for the Discrete Logarithm Problem” — deterministic `2^{O(b/sqrt(log log b))}` time, `2^{O(b/(log b)^{1/4})}` space, assuming the October 2026 Cauchy–Hermite Boolean tensor contraction construction of OpenAI; uses deterministic conditional-expectation small interval factor bases with `2m`-fold sumsets covering the group plus terminal-preserving partial contraction. Still Boolean-tensor/counting-engine category, not a new non-engine mechanism. **Saroha, ePrint 2026/3145** shows the written algorithm is slower than exhaustive below `2^{2^{2^{524279}}}` and gives a parameter fix and extension to every elliptic curve; does not change the category.
- **Mahalanobis zero-minor/guess-and-determine cluster** (arXiv:2607.09814v2 and earlier zero-minor papers) — excluded by task and already reviewed in `ZERO_MINOR_ATTACK_REVIEW.md` / `ZERO_MINOR_ATTACK_OPTION.md`.

## Screened non-excluded items (2024–2026)

- **Boscardin–Cottaar–Trimoska, ePrint 2026/2560**, “Graphs and cycles in curve-based collision walks.” Multi-user collision-walk analysis for ECDLP and supersingular isogeny pathfinding. Mathematical core: van Oorschot–Wiener style pseudorandom walks and cycle graphs with `L` public keys; reports extracting all `L` ECDLP keys with `L` useful collisions and no infiltrator. Claimed complexity is generic multi-target collision search, not single-target sub-rho and not a new algebraic mechanism. Feasibility/cost: standard parallel collision search; no prime-field `O(n^(1/3))` or single-instance gain; workspace §87 already covers multi-target sharing.
- **Panny–Rueger–Sferlazza–Udovenko, ePrint 2026/1823**, “HyperSolver: Asymptotically and Concretely Accelerating the Delfs–Galbraith Attack using Isogeny Ladders.” Target is the supersingular endomorphism-ring / isogeny-path problem, not prime-field ECDLP; memoryless Delfs–Galbraith variant with isogeny ladders, improved concrete estimates, 100-bit characteristic in ~100 GPU hours. No transfer to ordinary prime-field ECDLP; only a generic square-root isogeny-graph improvement.
- **Di Muzio–Semaev, ePrint 2026/3007**, “On the solving degree and complexity of Gröbner Basis computation over finite fields.” Proves bounds on solving degree and number of pairs processed using Buchberger criteria / leading-form degree of regularity, sharpening general Gröbner complexity estimates. No ECDLP-specific polynomial system, no new prime-field attack, no claimed exponent for ECDLP. Feasibility: theoretical complexity framework only; hidden assumptions remain degree-of-regularity upper bounds for specific Semaev systems.
- **Hu, ePrint 2024/1923** (also EasyChair 15613), “Implementation analysis of index calculus method on elliptic curves over prime finite fields.” Reviews Petit–Kosters–Messeng and Momonari–Kudo prime-field index calculus, criticizes Semaev sum-polynomial formulas, and proposes a “pseudo-index calculus” algorithm with tiny examples (`F_1019`, small basis). It explicitly concludes no subexponential method is known; no concrete new mechanism or cryptographic-scale cost/feasibility. Toy-only.
- **Hu, ePrint 2025/015**, “A New Method for Solving Discrete Logarithm Based on Index Calculus.” Concerns the classical DLP in `F_p^*`, not ECDLP; claims a factor-~2 improvement in index-calculus success probability by optimizing integer up/down directions and modular multiplication. Not a prime-field ECDLP mechanism.
- **Double Index Calculus Algorithm (arXiv:2409.08784v3, 2026)** — faster index calculus for `F_p^*` DLP using fewer linear relations; finite-field DLP, not ECDLP, asymptotic/claimed `~30x` at ~70-bit `F_p`; not applicable to the additive elliptic group.
- **Suchánek–Sedláček–Sýs, ePrint 2025/076**, “Decompose and conquer: ZVP attacks on GLV curves.” Zero-value-point side-channel attack on GLV curves including secp256k1; solves dependent-coordinates problem for multiscalar multiplication, recovers prefixes of static ECDH keys (63% for interleaving). Requires side-channel/fault-style access and private-key-dependent computations; not a pure ECDLP algorithm under zero leakage.
- **Bárbulescu et al., ePrint 2024/1758 and 2024/2004** — Regev-style quantum algorithms for ECDLP / hyperelliptic Jacobians; quantum only (and 2024/2004 genus-two quantum speedup up to ~8x). **ePrint 2026/280, 2026/106, 2026/1916, 2026/2014, 2026/1128, arXiv:2607.13816, arXiv:2508.14011, 2026/625, etc.** — Shor's algorithm quantum circuit/qubit resource estimates, benchmarks, or blockchain quantum exposure. No classical mechanism.
- **Galbraith, ePrint 2024/924**, “Climbing and descending tall isogeny volcanos.” Relates ECDLP between ordinary curves over the same finite field with the same number of points; improves worst-case isogeny-walk bound to heuristic `O~(q^{0.5})`? (improves 1999 `q^{1.5}` bound). Same-order/isogeny-class transfer, no break for good prime-field curves; special/structural.
- **Weak-key/implementation/survey papers** — e.g., 2024/1321 (weak keys/small subgroups in auxiliary groups), 2024/1265 (safe curves survey), 2025/663 (DLOG on public parameters / Intermundium), 2026/3230 (blockchain security under weakened ECDLP assumptions; uses generic recovery bounds, Cheon setup-scalar recovery in pairing target group), 2026/3258 (ECDSA signature coincidence classes), 2026/3287/2026/1459 etc. Not new generic prime-field ECDLP algorithms; application/implementation/survey scope.
- **RIST technical report RIST-CS-CR-2026-04 (Rev. 7, 8 Dec 2026)**, “Prime-Field ECDLP: Word-RAM Completeness Partition, Proof Boundaries & Surviving Attack Surfaces.” Institutional technical report, not a peer-reviewed venue paper; proposes an event-partition taxonomy and audits several mechanisms (pairings/Witt lifts, isogeny walks, ambient relations, symbolic/tensor compression, coordinate prediction), flags open windows such as sparse-rho 4-point index calculus and nonlinear low-sample coordinate recovery. It supplies no new concrete algorithm, no lower bound closing the problem, and no sub-rho construction; treat as survey/diagnostic, not a mechanism. Several positive-control/obstruction claims would need independent checking.
- **Surveys/secondary notes** (isogeny-labs crypto “ECDLP state of the art 2025–2026”; postquantum.com summary; ellipticalnews blog; Johari 2025 IITK report): confirm best general classical attack remains Pollard rho / BSGS `O(sqrt n)`; no new prime-field mechanism.

## Mechanisms specifically checked and not found

Targeted terms combined with ECDLP/prime field/2024–2026 found no concrete non-excluded construction for:

- rational maps / collapses of `E(F_p)` to lower-complexity algebraic sets;
- algebraic/coordinate or low-degree rational-function factor bases with new coverage beyond workspace split-fiber/orbit-pole/residual scans;
- high-genus/Jacobian covers over prime fields (existing covers are extension-field/special-curve; prime-field covers still pay `n^{4/3}`–`n^2` or require small-characteristic/Weil descent);
- new interpolation / collision / pairing / `p`-adic mechanisms beyond anomalous/Smart/SSSA, MOV/small embedding degree, or generic multi-user collision walks;
- new index-calculus/decomposition oracles not based on the Boolean-tensor/counting-engine cluster.

## Venues and queries checked

- **IACR ePrint search** (`https://eprint.iacr.org/search`):
  - `"discrete logarithm elliptic curve"` (226 results sorted by ID; reviewed titles/abstracts 2024–2026 including all ID-sorted recent hits);
  - category `Attacks and cryptanalysis` query `"elliptic curve discrete logarithm attack"` (8 results; reviewed all);
  - query `"elliptic curve discrete logarithm problem"` (179 results, reviewed 2024–2026 relevant entries);
  - query `"prime-field ECDLP summation polynomials OR Semaev OR Groebner attack"` (found ePrint 2026/3007, 2026/3187, 2026/3020, 2024/1923, 2025/076, etc.);
  - direct fetch/abstract checks for ePrint 2026/3020, 2026/3145, 2026/2560, 2026/1823, 2026/3007, 2026/3187, 2025/076, 2024/1923, 2024/924, 2025/015, 2026/3230, 2024/1758.
- **Web search** queries:
  - `2024 2025 2026 elliptic curve discrete logarithm prime field attack eprint`;
  - `site:eprint.iacr.org elliptic curve discrete logarithm 2025 attack`;
  - `2025 ECDLP algorithm prime field rational maps algebraic attack arXiv`;
  - `"elliptic curve discrete logarithm" 2024 2025 index calculus high genus p-adic interpolation collision eprint`;
  - `2025 2026 ECDLP "prime field" new attack rational map collapse interpolation collision pairing arXiv`;
  - `"elliptic curve" "discrete logarithm" 2025 2026 "summation polynomial" OR "index calculus" OR "p-adic" OR "high genus" preprint`;
  - `site:arxiv.org 2025 2026 elliptic curve discrete logarithm prime field new algorithm`;
  - `"ECDLP" 2025 2026 "rational map" OR "isogeny" OR "interpolation" OR "collision" OR "pairing" attack paper`;
  - `eprint.iacr.org 2025 2026 "prime-field" ECDLP "summation polynomials" OR "Semaev" OR "Groebner" attack`;
  - `Kaarelson 2026 elliptic curve discrete logarithm subexponential paper eprint`;
  - `2024 2025 ECDLP prime field "xedni" OR "lifting" OR "p-adic" OR "coordinate" attack paper new`.
- **Other sources checked**: arXiv listings/pages surfaced via search (2607.13816, 2508.14011, 2503.02984, 2409.08784, 2410.08725, 2607.09814), IACR News item 30872 (09 Dec 2026), postquantum.com 26 Nov 2026 summary, isogeny-labs crypto ECDLP state-of-the-art note (June 2026), Johari 2025 IITK report, RIST report page. No non-excluded 2024–2026 concrete prime-field classical mechanism found.

**Limits of scan:** targeted metadata/abstract/HTML/PDF checks, not exhaustive full-text review of every 2026 preprint; search-engine and ePrint index coverage caveats apply. The excluded Boolean-tensor/counting-engine papers are not re-analyzed here.

## Falsifiable test if a real lead appears

No real lead was found, so **no toy/theorem test is proposed**. If one insists on the only non-excluded concrete-ish claim, the minimal falsifier would be Hu's ePrint 2024/1923 “pseudo-index calculus”: reproduce its `F_1019` examples and run Algorithm 2 on independent prime-field toys `p ~ 10^3–10^4`, checking (a) every returned relation is a genuine sum of points in the claimed factor base and (b) relation-search work scales better than generic BSGS/rho. Expected result: only small-prime/trivial relations, no cryptographic-scale mechanism. This is not recommended as a research direction.

## Sources

- https://eprint.iacr.org/2026/3187 (Akshima et al., excluded Boolean-tensor/counting-engine)
- https://eprint.iacr.org/2026/3020 (Liu–Zhang–Ren, excluded Boolean-tensor conditional)
- https://eprint.iacr.org/2026/3145 (Saroha critique/parameter fix)
- Kaarelson, https://github.com/kaarelkaarelson/fast-ecdlp (v2 paper.pdf; excluded counting-engine)
- https://eprint.iacr.org/2026/2560 (Boscardin–Cottaar–Trimoska, collision walks)
- https://eprint.iacr.org/2026/1823 (Panny et al., HyperSolver)
- https://eprint.iacr.org/2026/3007 (Di Muzio–Semaev, Gröbner solving degree)
- https://eprint.iacr.org/2024/1923 and https://eprint.iacr.org/2025/015 (Hu; prime-field index calculus analysis / F_p* DLP)
- https://arxiv.org/abs/2409.08784 (Double index calculus, F_p* DLP)
- https://eprint.iacr.org/2025/076 (ZVP attacks on GLV curves, side-channel)
- https://eprint.iacr.org/2024/1758 and 2024/2004 (Regev quantum ECDLP / hyperelliptic)
- https://eprint.iacr.org/2024/924 (Galbraith, isogeny volcanos)
- https://eprint.iacr.org/2026/3230, 2026/3258, 2024/1321, 2024/1265, 2025/663 (applications/implementation/surveys)
- https://rist.edu.rs/papers/ecdlp (institutional audit report; no concrete mechanism)
- https://iacr.org/news/item/30872 and https://postquantum.com/security-pqc/subexponential-ecdlp-attacks (secondary coverage)
- https://github.com/isogeny-labs/crypto/blob/main/research/notes/ecdlp-general/RESEARCH_ECDLP_STATE_OF_THE_ART.md (secondary state-of-art survey)

## Files

- `NONENGINE_PRIMEFIELD_SURVEY.md` (this file; no other files changed).
