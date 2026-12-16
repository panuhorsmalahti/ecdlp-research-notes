# Candidate rejection checklist and random-encoding controls (direction 7)

This is the standing pre-screening framework for every new ECDLP candidate in
this workspace. Each item names a concrete test and where it is implemented.

## Checklist

1. **Generic-group survival (random encoding).**
   Replace the curve/coordinate structure with a randomly encoded cyclic group
   of the same prime order (random labels, addition table). If the algorithm
   still succeeds with the same cost, it is a generic-group algorithm and is
   subject to Shoup/Nechaev `Omega(sqrt(n))` (and `P*T >= n` for generic
   preprocessing). If it uses x-coordinates, replace the x-coordinate map by
   a random 2-to-1 encoding of `Z/n`: any collisions or relations found via
   that encoding are spurious and must be filtered by actual group addition
   (`rndValidP` in `recycling_hypergraph_toy.py` was 0 for all controls).
   Implemented: `recycling_hypergraph_toy.py` (exact-key `Z/n` and negation-key
   controls reproduce curve counts/ranks/alphas exactly; random 2-to-1
   controls produce spurious collisions), `incidence_geometry_toy.py` (random
   cyclic matching reproduces conic-pencil incidence rank/nullity/imgF
   exactly).
2. **No hidden DLP oracle / unavailable auxiliary input.**
   Check whether the algorithm uses `alpha` or an auxiliary point such as
   `H = [alpha^d] P` (Cheon) that is not derivable from `(G, Q)`.
   `cheon_ecdlp_toy.py` solves the DLP once `H` is supplied; `H` is
   unavailable from public data.
3. **Formal identities vs informative relations.**
   Build the relation matrix over `Z/n`; quotient the *gauge/alias* space
   (e.g., the sum of factor-base coefficients is zero for homogeneous
   relations, and `alpha` is absent from identities). Count only rows after
   gauge fixing and verify recovered `alpha` by `[alpha] G == Q`.
   `aps_additive_closure_l3_toy.py` (zero non-alias rows at T20),
   `recycling_hypergraph_toy.py` (AP/hidden-AP collisions are alias packets;
   exact collision rank `B-2`), `split_algebra_norm_m6_toy.py` (exact
   signed-sum reachability, no sign/alias inflation), `batched_relation_
   discovery_toy.py` (eliminant roots matched reachability).
4. **All preprocessing counted.**
   Factor-base construction, table building, elimination/parametric
   preprocessing, sieve/storage, and linear algebra are part of total work.
   If preprocessing exceeds the claimed total, reject.
   `oracle_cost_frontier.py`, `oracle_cost_frontier_arity.py`,
   `full_jsum_index_calculus_toy.py`, `BATCHED_RELATION_DISCOVERY_TOY.md`.
5. **Auxiliary information.**
   Any choice of factor base, target distribution, or structured sequence must
   be constructible from `G, Q, E` in the counted preprocessing. Choices that
   encode the unknown log (e.g., AP factor base with known exponent steps)
   are checked explicitly; `recycling_hypergraph_toy.py` shows AP gives an
   alias-only collapse and no gain.
6. **Representation size vs operation count.**
   Count coefficients/terms/dimensions of every intermediate object:
   eliminant degree `Theta(n)` at `B=n^{1/6}, m=6`; split norm `Theta(B^4)`;
   forward sum polynomial `Theta(B^3)` at the 3+3 split; dense tables
   `B^k`. An object bigger than the claimed total work is a rejection.
   `BATCHED_RELATION_DISCOVERY_TOY.md`, `SPLIT_ALGEBRA_NORM_M6_TOY.md`,
   `FORWARD_SUM_POLYNOMIAL_GROWTH_TOY.md`.
7. **Failed attempts and saturation.**
   Include `p_dec = min(1, B^m/n)`, attempts for `B` uncorrelated relations,
   linear-algebra cost `B^2`, and per-target oracle cost `D=n^delta`.
   `T = n^{beta+delta+max(0,1-m*beta)} + n^{2*beta}`.
   `oracle_cost_frontier.py`, `oracle_cost_frontier_arity.py`.
8. **Generic lower bound and trade-off.**
   For prime-order groups, a generic algorithm cannot beat `sqrt(n)`; generic
   preprocessing has `P*T >= n` (so online `n^{1/3}` with table `n^{1/3}` is
   excluded: Bernstein-Lange needs `n^{2/3}` preprocessing/table). An
   improvement must identify a non-generic prime-field/curve property, ideally
   testable symbolically on a family.

## Outcome labels

* **Generic survival -> reject** immediately (accounting error or formal
  identity).
* **Only toy scaling -> partial/negative evidence**, not success.
* **Plausible non-generic mechanism -> implement smallest falsifiable
  experiment**, count all items above, compare with rho and full j-sum
  baseline `n^{j/(2j-1)} -> n^{1/2+o(1)}`.

## Status on the 15 Dec 2026 cycle

All new experiments in this cycle pass the checks above as negative results:
batched Groebner (no amortization; representation blow-up), split norm
zero-divisor (Theta(B^4) test), forward resultants (Theta(B^3) middle),
conic/cubic incidence (tautological O(n) matching; random cyclic control
identical), recycling/adaptive factor bases (generic occupancy; no exponent
gain), and structured factor-base scans (see `STRUCTURED_FACTOR_BASE_SCAN_TOY.md`
when completed). Extension-field index calculus is family-specific
(`EXT6_INDEX_CALCULUS_TOY.md`) and does not transfer to prime fields.
