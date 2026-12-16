# Independent adversarial audit — Discrete Morse / IE cancellation toy (Codex6 Priority 7)

**Audited:** `DISCRETE_MORSE_OPTION.md`, `discrete_morse_toy.py`, `discrete_morse_output.txt`, `RESEARCH_LOG.md` Sec. 196.
**Audit file:** `DISCRETE_MORSE_AUDIT.md`. No existing workspace file was modified.

## Verdict

**The negative/stopped verdict stands.** No mathematical or implementation error was found in the finite experiment. All reported numerical results, exact minima, public-rule counts, and brute-force checks reproduce under independent recomputation (105 total runs = 15 unpinned base + 90 non-empty prefix-pin variants). Several wording/traceability corrections are needed; none changes a number or the conclusion.

## Verified items

### 1. Formalization (correct)

- Violation-event pins, consistent intersections `|∩_{i∈S} A_i| = 2^{b-|pins(S)|}`, and conditioned pins `pins(S)∪Q` are correct.
- Inclusion–exclusion, grouping by `p = pins(S)∪Q`, weights `w_Q(p)=Σ(-1)^|S|`, and contribution decomposition `N_valid(Q)=Σ_p w_Q(p) 2^{b-|p|}` are correct.
- `K_Q = {S : pins(S) consistent and compatible with Q}` is downward closed, hence a simplicial complex; `p_Q(S)` and `c_Q(S)` are correctly defined.
- IE-compatible edges require equal `p_Q`, giving opposite signs and equal magnitudes, so matched pairs cancel exactly; the standard directed-orientation acyclicity definition is implemented correctly.
- Fiber decomposition is correct: matched edges preserve `p`, unmatched Hasse edges only increase pins, so every directed cycle is confined to one fiber; global acyclicity = fiberwise acyclicity and exact minima add over fibers.
- Lower bound `Σ_p |w_Q(p)|` is valid (matched pairs remove one even and one odd cell; critical sign sum in each fiber equals `w_Q(p)`); reaching it certifies exact optimality.
- Exact minimum via per-fiber branch-and-bound DFS (small fibers, acyclicity checked at leaves, deterministic cap) is sound. Independently enumerating matchings and checking acyclicity confirmed the reported `K` for every non-bound fiber; all bound-attaining fibers are certified by the lower bound. In fact **`K_exact = Σ|w|` on all 105 runs** (the lower bound is always attained in this toy suite).
- Critical-cell contribution sums equal `N_IE`, and `N_IE = N_brute` on all 105 runs; per-fiber exact critical sets have the correct cardinality and signed sum.

### 2. Reproduction and independent numerical verification

- Direct/temp rerun succeeds; saved output has **423 lines**, of which **422 deterministic lines are reproduced exactly**; only the `runtime_seconds` line differs (saved `4.369 s`; observed reruns `4.87–7.02 s` under load). Saved file has 423 total lines, 391 non-blank lines.
- Independent checker (separate pin/merge, brute-force clause evaluation, IE summation, fiber matching, pair validation, topological acyclicity, and exhaustive matching DFS) matched the script with **0 mismatches** across all 105 runs.
- All 15 base tables in the report match the saved output: P1 `D=2,K=2,N=32`; P2 `D=3,K=3,N=8`; P3 `D=13,K=2,N=2048`; circuits `D=11..21,K=11..16` (unique-witness inverse circuits `N=1,K=11..16`); random/planted `D=27..50,K=24..43`; planted-unique seed `504` has `N=1,D=27,K=24`; parity/unsat controls `D=K=9`, unsat `N=0`; all auxiliary values (`sum|w|`, `sum|w|*2^(b-|p|)`, fibers, critical masks) match.
- Pin suite (7 variants × 15 scenarios = **105 runs**): every IE count matches brute force and every exact critical sum matches IE; range table in §3.5 matches Part B.
- **Exact minima:** DFS ran in `14/105` runs using `88` nodes total, `max unsolved fiber size 0`, `any exact flag false = False`; all 14 pivot_best gaps are exactly the 14 DFS runs and improve to the lower bound (e.g. `18→16`, `11→9`, `8→6`, `28→26`, `24→22`).
- **Rule comparison (independently confirmed):**
  - `pivot_first`: acyclic all 105; differs from exact in **44/105** (all 42 circuit runs + 2 random pin runs).
  - `pivot_best`: acyclic all 105; differs in **14/105**; DFS improves each.
  - `greedy_asc`: equals exact `K` in **105/105** numerically, but is **cyclic in 29/105** (5 base runs: P1, P2, `G1_ha_inv_c0_s1`, random s101, random s202; total 29 including pins), so invalid as a discrete Morse matching; pairwise cancellation still gives the correct sum.
  - `greedy_desc`: acyclic and attains exact `K` in **105/105**.
- Matching validity was checked independently: all matched pairs are disjoint Hasse edges inside a single fiber with opposite parity, and critical lists complete the vertex set.
- Positive controls are correctly identified as duplicate/subsumed structured formulas (P1/P2 duplicates; P3 unit + subsumed chain); the report does **not** extrapolate their small `D,K` to general redundant arithmetic CNFs and does not claim `O(n^(1/3))` or ECDLP.
- Discovery-vs-exploitation accounting is essentially correct: the exact implementation enumerates all `2^m` subsets per run regardless of `K`; ratios `2^m/D = 2048, 1365.3, 315.1`; the `b`-factor for per-bit conditional counts is correctly included; no public non-exhaustive discovery construction is supplied.

## Corrections needed (wording / traceability; no numerical change)

1. **Run-count conflation.** The report says “all 15 base and 105 pinned runs” (§5) / “all 15 base instances and all 105 base-plus-pin runs” (verdict), and Sec. 196 says “All15 base +105 base-plus-prefix-pin runs”. The actual total is **105 runs = 15 unpinned base + 90 non-empty prefix-pin variants** (Part C: `base+pin runs=105`). Correct to “all 105 runs (15 base + 90 pinned)”.
2. **§3.4 aggregate provenance.** §3.4 says all numbers are from `discrete_morse_output.txt`, but the saved output does not print the per-rule aggregates `pivot_best 14/105`, `greedy_asc cyclic 29/105`, or `greedy_desc acyclic/optimal 105/105`; these are true (independently verified; the first two can be counted from Part B rows). Part C’s `44` is a **combined** gap count over `pivot_first`, `greedy_asc`, `greedy_desc` (excluding `pivot_best`); it equals the `pivot_first` count only because the two greedy rules happen to match exact `K` everywhere. Also Part B’s `ok` flag checks `match_count and exact_contrib_match`, not `rule_sums_match` (independent checking confirms all rule sums match anyway). Recommend printing per-rule aggregates and including `rule_sums_match` in the per-run/pinned `ok`, or stating that §3.4 aggregates were derived by post-processing/independent audit.
3. **Line count.** §6 says the saved output has `391` lines; it has **423 total lines (391 non-blank)**. Correct the count or say “391 non-blank lines”.
4. **§3.5 stability wording.** “The positive controls’ `D` and `K` are stable across these pins” contradicts the table and §3.5 itself: P1/P2 have stable `D` (`2`, `3`), but P3’s `D` drops from `13` to `11` under high-bit pins (only `K=2` is stable). Likewise “random controls … stay large” is overstated for pins: pinned random runs reach `K=4` (s101 `x5=1,x4=1`, `D=4`), `K=6`, `K=8`, `K=9`; better: “fluctuate widely with pin pattern, but remain comparable to `D` and attain the `Σ|w|` lower bound.”
5. **Stopping-rule wording.** The first disjunct (“matching discovery visits essentially the entire contribution space”) is established for the implemented exact method: it visits all `2^m` subsets on every formula/run. The second disjunct (“surviving region grows exponentially with arithmetic width”) is **not established** by this finite suite (`m≤12`, `b≤7`; all circuits `b=4`); §5 itself says extrapolation from `b=4` is not justified. The negative/stopped verdict still stands via the first disjunct and the absence of a public non-exhaustive discovery construction; qualify the second condition as an empirical tiny-instance observation (large `K` comparable to `D`, no cancellation below `Σ|w|`), not a proven width-scaling theorem.
6. **RESEARCH_LOG Sec. 196 nuances.** (a) Same 105-run conflation. (b) “positive controls … small D/K not discovered by efficient public rule”: the per-fiber pivot/greedy rules do attain `K=2,3,2` on the positive-control fibers; what is missing is an efficient **non-exhaustive** way to discover the fibers/critical set without enumerating all `2^m` subsets. (c) The `D=27..50, K=24..43` range applies to the `m=10..12` random/planted 3-CNFs; the parity and unsat controls are also negative controls with `D=K=9`.
7. **Minor semantics wording.** “Redundant affine controls” is loose for P3, whose redundancy is clause subsumption by a unit clause rather than an affine constraint (elsewhere correctly called duplicate/subsumed). “Distinct-intersection complex supplied in compressed form” means the experimenter chose a transparently structured CNF; it is not separately supplied to the algorithm (the exact implementation still enumerates all subsets). Also `G1/G2/G3` are tiny Boolean toys (half adder, 2-bit incrementer, negation on `Z/4`), not EC scalar multiplication — the report already states this caveat correctly.

## Residual risks / scope check

- Fiber-size cap `12` and node cap `300000`: no fiber was left non-exact in the saved run; the exact-K certification is complete for these tiny formulas, but the DFS method would not certify larger fibers.
- `greedy_desc` optimal on all 105 runs is explicitly a finite observation, not a theorem; the report states this.
- Arithmetic circuits have `b=4` only; no conclusion about actual arithmetic-width scaling or ECDLP follows, and the report disclaims both. The negative/stopped decision is justified by the exhaustive `2^m` discovery cost plus retained large critical sets (and failure to supply cheap discovery), even after correcting the wording above.

**Audit result: PASS with wording/traceability corrections; negative/stopped verdict confirmed.**
