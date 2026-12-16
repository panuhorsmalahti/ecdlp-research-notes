# Practical fragments of the counting engine for elliptic-curve addition networks (toy study)

**Code:** `network_counting_fragments_toy.py`
**Captured stdout:** `network_counting_fragments_output.txt`

**Scope (secondary GALACTIC track only).** This is an exact-evaluator study of
the toy bounded-sum counting problem
`#{(P1,...,P6) in F^6 : P1+...+P6 = R}` on `E(F_p)`, where `F` is the small
`x < ceil(p^(1/6))` factor base. These evaluators are **not** the galactic
Anthropic/Kaarelson counting engine and do **not** give a practical ECDLP
attack. The question is narrow: which pieces of the asymptotic counting
construction can be replaced by practical algorithms when restricted to
elliptic-curve addition networks, and what exact cost reduction is measurable?

## Correctness

Compared against the existing exact DP baseline
`SumsetNetworkOracle` in `network_counting_m6_dlp.py` on public fixtures
`T101, T211, T1009, T16, T20` and the larger public `T24a`:

- For `B <= 8` (`T101, T211, T1009, T16, T20`), the Sigma3 and negation-symmetric
  Sigma3 distributions were compared **exhaustively** on all sums with the DP
  layer-6 distribution: exact equality.
- For `T24a` (`B = 10`), all DP layer-6 support targets plus random targets were
  compared: exact equality.
- Lexicographic witnesses matched DP on every layer-6 target for `B <= 6` and
  on a 25-target sample for `B > 6`.
- Prefix counts for all prefix lengths `0..6`, sorted-merge counts, 2+4 split
  counts, NegSym counts and modular-CRT reconstruction all matched DP exactly.

## Measured fixture results (K = B queries, representation sizes measured)

`adds` = actual group additions counted by the implementation; `bytes` are
Python heap bytes measured with identity-deduplicated `sys.getsizeof`
recursion.

| fixture | p | B | DP entries | DP adds | DP build ms | S3 entries | S3 build adds | S3 query adds | S3 total(K=B) ms | S3 adds(K=B) | wall speedup | adds ratio | DP bytes | S3 bytes | Sym entries | Sym bytes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 | 101 | 2 | 28 | 42 | 0.040 | 4 | 7 | 4 | 0.017 | 15 | 2.3x | 2.8x | 3,864 | 1,612 | 2 | 1,276 |
| T211 | 211 | 4 | 140 | 364 | 0.268 | 16 | 30 | 16 | 0.076 | 94 | 3.5x | 3.9x | 16,696 | 4,080 | 8 | 2,524 |
| T1009 | 1009 | 4 | 140 | 364 | 0.404 | 16 | 30 | 16 | 0.099 | 94 | 4.1x | 3.9x | 20,224 | 4,304 | 8 | 2,524 |
| T16 | 65353 | 6 | 532 | 1,806 | 6.385 | 44 | 77 | 44 | 0.488 | 341 | 13.1x | 5.3x | 79,840 | 10,880 | 22 | 5,736 |
| T20 | 550813 | 4 | 140 | 364 | 0.479 | 16 | 30 | 16 | 0.127 | 94 | 3.8x | 3.9x | 21,260 | 4,444 | 8 | 2,580 |
| T24a | 16777199 | 10 | 4,396 | 19,250 | 73.861 | 180 | 275 | 180 | 3.316 | 2,075 | 22.3x | 9.3x | 652,524 | 38,676 | 90 | 19,676 |

Per-table entries for Sigma3 were `S1/S2/S3 = 6/19/44` (`T16`) and
`10/51/180` (`T24a`); max S3 count was 15 and 27 respectively. So even at toy
sizes the Sigma3 table is dramatically smaller than the DP layer stack, and
`T16`/`T24a` show 13.1x/22.3x wall-time and 5.3x/9.3x group-addition reductions
for `K = B` relation queries (wall timings vary by a few tens of percent between
runs on this Windows host; operation counts are deterministic).

## Fragment results

1. **Sigma3 meet-in-the-middle exact counter/witness/prefix (`Sigma3Counter`).**
   Builds `S3[S] = # ordered triples summing to S` by unordered multiset
   enumeration with multinomial multiplicities; `S2` is reused for pair sums.
   `count(R) = sum_S S3[S] S3[R-S]`; prefix counts for `k = 4,5,6` use
   `S2*S2`, `S2*S3`, `S3*S3`; lex witness is the minimum of
   `lex3[S]+lex3[R-S]` over pairs. Analytic build/query cost is `~B^3/6`
   additions, i.e. `p^(1/2)` for `B~p^(1/6)`, versus DP's `~B^6/120 ~ p`.
   This is the main measured reduction: one-query build `p -> p^(1/2)` and
   `K=B`-query total `p -> p^(2/3)`, with `5.3x-9.3x` fewer group additions on
   fixtures.

2. **Sorted-merge / convolution-free query (`SortedSigma3Counter`).**
   Stores a sorted `(key, point, count)` list and per query sorts the
   complement list then merges two pointers. Counts are exact, but on fixtures
   it was **1.04x-1.65x slower than hash lookup** in wall time because of the
   `O(|S3| log |S3|)` per-query sort. Sorted-list representation bytes were
   only modestly smaller (`33,252` vs `38,676` S3 dict bytes for `T24a`).
   No algorithmic exponent change; hash lookup is preferable.

3. **Exact modular counting + CRT reconstruction (`ModularSigma3Counter`).**
   Counts are rebuilt modulo small primes until the CRT product exceeds the
   exact bound `B^6`. Verified on `T16` (`B^6=46656`, 3 primes, product
   `1.113e6`, 231 additions vs 77 plain = 3x) and `T24a` (`B^6=1e6`, 3 primes,
   825 additions vs 275 plain). Table entries and group additions are unchanged
   per modulus; rebuilding multiplies work by the number of primes. This
   compresses only the count payload width, not the EC point keys (which are
   `~2 log2 p` bits) and not the sparse table support. No asymptotic gain;
   max S3 counts are only 15-27 on these toys, so there is nothing to compress
   in the stored table counts.

4. **Recursive 2+4 split (`Split24Counter`).**
   Builds `S2` and `S4 = S2*S2` (ordered quadruples), answers via
   `sum_S S2[S] S4[R-S]`. For `T16`: `S2/S4` entries 19/85, build 382 adds,
   query 19 adds, bytes 15,544, vs Sigma3 build 77, query 44, bytes 10,880.
   For `T24a`: 51/501 entries, build 2,656 adds, query 51 adds, bytes 84,048,
   vs Sigma3 build 275, query 180, bytes 38,676. Build is `~B^4/4 ~ p^(2/3)`
   and query is `~B^2/2 ~ p^(1/3)`. For `K=B`, 3+3 is cheaper here
   (`T24a`: 2,075 vs 3,166 total adds); 2+4 becomes favorable for much larger
   query counts (crossover `K > ~19` on `T24a`). Both have the same `p^(2/3)`
   total exponent for `K=B`; no sub-`p^(2/3)` exponent.

5. **EC-structure specialisation: negation-symmetric table and x-orbit probe.**
   Because `F = -F`, `S3[S] = S3[-S]`. `NegSymSigma3Counter` stores one
   canonical representative per `{S,-S}` orbit and enumerates only canonical
   multiset triple orbits. On `T16` it cuts entries `69 -> 35`, bytes
   `10,880 -> 5,736`, build adds `77 -> 49`; on `T24a` entries `241 -> 121`,
   bytes `38,676 -> 19,676`, build adds `275 -> 165`. Query additions/lookups
   stay essentially the same (two orientations per orbit, e.g. 180 for both on
   `T24a`), so this is a `~2x` **memory/build constant factor**, not a query
   or exponent reduction. The `xorbit_pair_probe` confirms the Semaev-S3
   quadratic x-coordinate structure only replaces point-pair enumeration by
   x-orbit pairs with the same number of sum states and about `1.8x` fewer
   pair additions (`T16`: 21 vs 12; `T24a`: 55 vs 30). Neither low-degree
   constraint nor EC symmetry reduced the exponent below `p^(1/2)` on toys.

6. **Low-rank / spectral compression probe.**
   For `T101/T211/T1009`, mapped `E(F_p) = <G>` to `Z/n`, built the factor-base
   indicator and its exact DFT over a prime field `q = k n + 1`. The Fourier
   spectrum was **dense**: support `107/107`, `227/227`, `1009/1009`
   (rank `= 1.000 n`), while Sigma3 had only 4/16/16 entries. The inverse-DFT
   count matched exact counts (`20/400/400`). Diagonalizing convolution costs
   `O(n log n)` storage/time `~p^(1+o(1))` and is full rank, so no low-rank
   compression; sparse Sigma3 support is already minimal.

7. **Sharing across queries / batching.**
   One Sigma3 build is shared by all targets; on `T16` build `0.089ms` +
   `B=6` queries (`6*0.0456ms`) = `0.362ms` total vs DP build+queries
   `6.386ms`; on `T24a` `0.439 + 10*0.5186 = 5.625ms` vs DP `73.862ms`. DP
   query is `O(1)` (`~0.0001-0.001ms`), but its build dominates; the crossover
   where DP's cheap queries would beat Sigma3 on `T24a` is `K ~ 142 >> B=10`,
   so sharing the Sigma3 table always wins for relation collection `K~B`.
   Batching per-target loops does not reduce the `K*|S3|` operation count
   (only Python loop order).

## Scaling fits vs p and vs Pollard rho

Synthetic family `S_B`: prime `p ~ B^6`, curve `y^2 = x^3 + x + b`, actual
`B` matched target for `B = 6,8,...,42`; DP measured through `B=18`
(`p=3.4e7`), Sigma3 through `B=42` (`p=5.49e9`), `K=B` queries each.

| quantity | fitted exponent vs p | R^2 | analytic exponent |
|---|---:|---:|---:|
| DP build adds (B=6..18) | 0.861 | 0.9997 | 1.0 (`B^6/120 ~ p`) |
| DP build time (B=6..18) | 1.056 | 0.9935 | 1.0 |
| Sigma3 build adds (all) | 0.449 | 0.9993 | 0.5 (`B^3/6`) |
| Sigma3 build adds (B>=22) | 0.471 | 1.0000 | 0.5 |
| Sigma3 query adds (all / B>=22) | 0.492 / 0.500 | 0.9999 / 1.0000 | 0.5 |
| Sigma3 total adds K=B (all / B>=22) | 0.639 / 0.659 | 0.9998 / 1.0000 | 0.667 (`B^4/6`) |
| Sigma3 build time (all) | 0.572 | 0.9542 | 0.5 |
| Sigma3 query time (all) | 0.538 | 0.9675 | 0.5 |
| Sigma3 total time K=B (all) | 0.694 | 0.9877 | 0.667 |
| NegSym build adds (all / B>=22) | 0.433 / 0.460 | 0.9991 / 1.0000 | 0.5 (constant ~2x smaller) |
| NegSym build time / total time (all) | 0.468 / 0.686 | 0.954 / 0.983 | 0.5 / 0.667 |
| Split24 build time (B=6..18) | 0.787 | 0.9852 | 0.667 (build `B^4`) |
| Split24 query time (B=6..18) | 0.447 | 0.9466 | 0.333 (`B^2`) |

Finite-size note: the exact operation formulas include `B^2` lower-order
terms, so fitted toy slopes sit slightly **below** 0.5/0.667; restricted to
`B >= 22` the query slope is exactly 0.500 and total 0.659, approaching the
analytic 0.5/0.667 from below. No real sub-`p^(1/2)` exponent is observed.

**Comparison to Pollard rho (`p^(1/2)` baseline):**
- DP build `~p^1 = rho^2`; Sigma3 build and one-query cost `~p^(1/2) = rho`:
  the MITM fragment removes a whole `p^(1/2)` factor relative to DP, but only
  reaches rho-level per query, not below it.
- Sigma3 total for `K=B` relation queries is `~B^4/6 ~ p^(2/3) = rho^(4/3)`,
  still **worse** than rho. 2+4 split has the same `p^(2/3)` total exponent
  (build `p^(2/3)`, query `p^(1/3)`), and NegSym/sorted/modular/low-rank only
  change constants or are worse.

## Honest limit and what would be needed for the galactic engine

- What is exact: all counts, prefix counts, and lex witnesses match the DP
  baseline; the modular CRT and Fourier probes also match exact counts.
- What does not scale: DP `p^1`, Sigma3 per-query build `p^(1/2)` (memory
  `p^(1/2)`), and total `K=B` relation work `p^(2/3)` (memory `p^(1/2)`).
  Low-rank/Fourier is dense (`n ~ p`), modular reconstruction adds rebuild
  factors, negation symmetry/x-orbit structure gives only `~2x` constants.
- To matter for the galactic counting engine one needs **sub-`p^(1/2)`**
  intermediate representation and contraction cost, i.e. `p^(o(1))` per
  query, not merely replacing the `m=6` chain DP (`p`) by a `p^(1/2)` MITM
  table. That requires a genuinely non-enumerative contraction (recursive
  cluster/treewidth decomposition, low-rank/exact tensor compression of
  intermediate factors, or algebraic low-degree counting exploiting repeated
  network topology) whose intermediate state space is strictly sub-`B^3`.
  None of the practical fragments tested here achieved that on toy sizes; they
  quantify the concrete finite-toy gain (Sigma3, ~2.3x-22.3x wall time and
  ~2.8x-9.3x fewer additions on fixtures) while confirming the exponent floor
  remains `p^(1/2)` per query / `p^(2/3)` total for the addition-chain counting
  problem.
