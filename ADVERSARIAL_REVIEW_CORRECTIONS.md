# Adversarial review corrections and updated evidence (15 Dec 2026)

An independent adversarial review of the workspace notes found the core practical
verdict sound but several literal claims inaccurate or overstated. This file
records the corrections, the new experiments run in response, and what remains
genuinely open.

## Corrections to previous wording

1. **Kaarelson v2 Lean vs Bochum Lean.**
   - `bochum-crypto/subexponential-ecdl` Lean explicitly uses `.choose` /
     noncomputable objects; its README says "Nothing to run".
   - Kaarelson v2 Lean (`L132_Final.lean`, `L132_Cc.lean`) proves a concrete
     `Cmd` program (`ccCmd`) with a proved `p^(o(1))` step bound. It is not a
     `.choose` noncomputable definition; the constants are existential and
     galactic and no shipped script runs it.
   - `counting_engine_execution_audit.py` is a **formula/arithmetic audit** of
     the chosen recursion parameters, not an independent lower-bound
     measurement. Its `2^1056` figure is the base-case cost of Kaarelson v2's
     chosen base case at `lambda=1`.

2. **Executable tensor/network implementations exist publicly, but are not
   fast oracles.**
   - `isogeny-labs/crypto` `crates/hashed-ecdl-tensor` and
     `isogeny-labs/cryptanalysis` `hashed-ecdl-tensor-reference` implement the
     Bochum v0.2 tensor pipeline with exact contraction/certificate replay.
   - Their own boundary: at all practical network sizes the recursion
     admission parameter is `u=0`, so the implementation falls back to exact
     enumeration; no relation or scalar was recovered by that pipeline.
   - Our claims should say "no executable **fast** oracle known", not "no
     executable implementation".

3. **Generic full-table index calculus baseline corrected.**
   - Previous notes repeatedly said generic MITM/table methods are `n^(2/3)`
     or worse. That is true only for split-MITM/2+2 tables, not for a full
     `j`-sum table.
   - Full `j`-sum table with `B=n^(1/(2j-1))`: build `B^j`, then target
     lookups `n/B^(j-1)`; total `n^(j/(2j-1))` (and memory same):
     `j=3: n^3/5`, `j=4: n^4/7`, `j=5: n^5/9`, tending to `n^(1/2+o(1))`.
   - Implemented and verified in `full_jsum_index_calculus_toy.py`:
     15/15 `(fixture,j)` cases solved for `j=3,4,5` on T101..T20; output
     `full_jsum_index_calculus_output.txt`. Finite-size table-size slopes
     `0.542/0.387/0.356` are affected by small-coordinate collisions and
     rounding; the analytic exponents are `0.600/0.571/0.556`.
   - This strengthens the baseline but remains above `sqrt(n)` and far from
     `n^(1/3)`.

4. **Oracle-cost thresholds corrected (`oracle_cost_frontier.py`).**
   With `m` summands, `B=n^beta`, oracle per-target cost `D=n^delta`, and
   unlabelled factor base:
   - success probability is `min(1, n^(m*beta-1))`; need `~B` relations.
   - optimized exponent is `2(1+delta)/(m+1)` for `delta <= 1/m`, and
     `1/m + delta` for `delta >= 1/m`.
   - **m=4:** never reaches `n^(1/3)`; floor is `n^(2/5)`. Beats rho only if
     `delta<1/4` (`D<2^64` at 256 bits) optimized; fixed `beta=1/5` threshold
     `delta<0.1` (`D<2^25.6`).
   - **m=5:** reaches `n^(1/3)` only at `delta=0`; `n^(1/3+o(1))` requires
     `delta=o(1)`. Optimized rho threshold is `delta<0.3` (`D<2^76.8`);
     fixed `beta=1/6` threshold `delta<1/6` (`D<2^42.7`); fixed `beta=1/5`
     threshold `delta<0.1`.
   - **Kaarelson convention:** `m=6` with `B=p^(1/6)` is fixed `beta=1/m`,
     exponent `2/m=1/3`; `m=7` gives `2/7`, etc. The optimized-rare
     convention labels `m=5, beta=1/6` as the `n^(1/3)` case. These are
     different `m` conventions and should not be mixed.
   - Output: `oracle_cost_frontier_output.txt`.

5. **Galactic wrapper scope.**
   - `galactic_m6_index_calculus.py` is a Semaev relation-collection skeleton
     using a pluggable oracle, not a full implementation of Kaarelson
     Theorem 1 (which includes isomorphic-model averaging, coverage analysis,
     relation lattice/recovery, and sparse-LA cost hypotheses).
   - Kaarelson's public theorem is `p^(2/m+o(1))` for every fixed `m`;
     `m=6` (constant-yield convention) gives `n^(1/3)`, `m=7` gives `n^(2/7)`,
     etc. Growing `m` (Theorem 7, claimed `p^(o(1))`) is paper-only and has a
     uniformity gap (Lean only proves each fixed `m`, `countingRate_all`).
   - `m=6` is not "the" optimal galactic choice.

6. **Lattice/Coppersmith and composed-map warnings.**
   - Standard Coppersmith/Howgrave-Graham box bounds are heuristic proxies and
     specific solver experiments, not a theorem ruling out all lattice or
     algebraic solvers.
   - The Petit smooth-subgroup toy tested only `x^4=1` vs `x^8=1` with SymPy,
     not the full degree-`p^(1/m)` smooth composition regime; call it a toy
     interface test. Also note P-256/secp256k1 `p-1` lack a smooth divisor of
     size `≈p^(1/m)` for small `m`.
   - S₃-chain m=4/m=5 and Riemann–Roch timings are single/few-point SymPy
     timeout observations, not measured asymptotic scaling exponents.

7. **Newer public leads (Dec 13-15 2026).**
   - `isogeny-labs/crypto` `problems/decomposition-engine-3sum-indexing-window.md`
     maps the labelled-factor-base m=4 2/5-balance oracle to a 3SUM-Indexing
     instance; it is open unconditionally (only conditional closure in the
     table class via GKLP Conj. 1.2). This is untested, not disproved.
   - Other open public notes: `problems/prime-divisor-uniform-solver.md`,
     `problems/correlated-packet-common-kernel.md`,
     `problems/prime-scalar-exact-splitting.md`; these are galactic/open
     directions with no construction yet.
   - S₃-in-Y discriminant for pairs of actual curve points is a square
     (`x(P1±P2)∈F_p`), closing the character-sum branch; easy to reproduce.
   - ECDLP security-class screening of P-256 isogeny class exists (isogeny
     walks/grids), but no weak class found and no cost detector for exotic
     classes; standard P-256/secp256k1/Curve25519 remain outside known weak
     classes (MOV/pairing, anomalous, Weil descent, small GLV-only).

## What is genuinely not ruled out

- **Practical frontier:** a bounded decomposition oracle at the δ thresholds
  above (e.g. m=5 re-optimized δ<0.3, fixed β=1/6 δ<1/6, δ=o(1) for cube
  root); modern F4/F5/msolve/SAT/lattice solvers on m=4/5 systems; composed-map
  PKM at full degree; 3SUM-Indexing m=4/m=5/m=6 variants; norm-function /
  divisor-system routes; scalar-predicate splitting. None has a public
  construction or measured scaling below sqrt(n).
- **Galactic:** Kaarelson/Anthropic/OpenAI counting-engine family
  p^(2/m+o(1)) fixed-m (explicit Lean Cmd, galactic constants); growing-m
  p^(o(1)) paper-level with uniformity gap; correlated-packet common-kernel
  and compact scalar-predicate splitting research directions.

## Current honest status

The practical non-Bernstein `O(n^(1/3+o(1)))` ECDLP algorithm is still not
found. The workspace has now corrected its baseline claims, added the full
j-sum table measurements, and pinned the oracle-cost thresholds that any
future candidate must beat.
