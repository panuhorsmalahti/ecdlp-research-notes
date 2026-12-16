# Recycling hypergraph toy, adaptive factor bases, and random-encoding controls

**Files:** `recycling_hypergraph_toy.py` (executable, self-contained),
`recycling_hypergraph_output.txt` (captured stdout, total runtime ~29 s).
**Scope:** Research directions 3 + 7 (hypotheses, not established algorithms):
adaptive factor bases / partial-relation recycling, plus a negative-results and
random-encoding control framework. No existing workspace files were modified.

## 1. Exact mechanism being tested

A relation with `k` factor-base points and `L` large primes outside `F` is

```
u*G + v*Q = P_1 + ... + P_k + L_1 + ... + L_L,   P_i in F (|F|=B), L_j not in F.
```

Collect `N` such relations. Let `A` be the `N x M` incidence matrix whose rows
are relations and whose columns are the `M` distinct large primes (entry 1 if
the prime occurs in that relation). Any combination of rows that cancels every
large prime is a pure-`F` relation on `F U {G,Q}`; the space of such
combinations is `ker(A)` and its dimension is

```
d = N - rank(A)
```

(the number of **recycled independent relations**).

- **L=1:** each row of `A` is a unit vector at its large prime, so
  `rank(A) = #distinct large primes = M_obs` and `d = N - M_obs`. This is
  exactly the occupancy excess (number of "extra" balls beyond the first in
  each bin), with bins = `M = n - 1 - B` nonidentity large-prime points outside
  `F`. Two relations sharing one large prime subtract to give one pure-`F`
  relation; no cycle is needed.
- **L>=2:** two rows sharing only one large prime are **not** dependent
  (subtracting leaves `L-1` other large primes). Dependencies require balanced
  sub-hypergraphs: duplicate `L`-sets, even cycles / bipartite components
  (over odd characteristic `F_n` the unoriented 0/1 cycle matrix is singular
  only for even cycles), larger trades, or a dense 2-core. In the sparse regime
  `N << M` the nullity comes from duplicate `L`-sets (~`N^2 L!/(2M^L)`) and
  small balanced configurations; it stays `o(1)`/tiny until total entries
  `N*L = Theta(M) = Theta(n)`, where a 2-core appears and nullity jumps to
  `Theta(M)`. For `L=2`, random-graph cycle rank is linear only above the giant
  threshold `N/M ~ 1/2`; `L=3` needs `N/M` of order 1 (MC: jump between 0.8 and
  1.2, see output 1b).

Thus a non-generic concentration mechanism would have to make large primes
repeat (or balance into dependencies) far more often than random occupancy /
random hypergraph, *and* turn those repeats into informative rank involving
`alpha = log_G Q` at lower total cost.

## 2. Symbolic cost model (random model, `B = n^beta`)

| Mode | Cost expression (leading terms) | Optimum | Exponent |
|---|---|---|---|
| (i) random target sampling, `L=1` always-rational leftover, no table | `sqrt(2Bn) + B^2` (`N ~ sqrt(2Bn)` relations, `N^2/(2n) ~ B` recycled rows) | `beta=1/3` | `2/3` (independent of `k`) |
| (i') random target sampling with FREE `k`-sum membership oracle, `L=0` | `n/B^(k-1) + B^2` | `beta=1/(k+1)` | `2/(k+1)` (needs missing oracle) |
| (ii) full `k`-sum table + direct hits, `L=0` | `B^k/k! + k!*n/B^(k-1) + B^2` | `beta=1/(2k-1)` | `k/(2k-1)` |
| (ii') full `k`-sum table + `L=1` recycling | `B^k/k! + sqrt(2Bn) + B^2` | `beta=1/(2k-1)` | `k/(2k-1)` (same; constant `sqrt(2)` vs `k!`) |
| any `L>=2` | table + `Theta(n)` large-prime entries before nullity ~`B` | - | `>= n^(1+o(1))` entries |

Key checks (output 1c):

- `k=2: 2/3`, `k=3: 3/5=0.6`, `k=4: 4/7=0.5714`, `k=5: 5/9=0.5556`,
  `k=6: 6/11=0.5455`, `k=8: 8/15=0.5333`, and `k/(2k-1) -> 1/2` from above.
  At 256 bits: `2^170.7, 2^153.6, 2^142.2, ..., 2^128`.
- The full-table optimum reproduces `n^{k/(2k-1)}`; `L=1` recycling is
  exponent-neutral (same balance `B^{2k-1}=n`), and `L>=2` is never
  competitive. No-table recycling stalls at `n^{2/3}` (ties only `k=2`).
- **Positive but non-asymptotic:** recycling avoids the rare-hit waiting factor
  `k!` of direct table lookup (a generic relation `R = S_k + L` always exists
  for any target and any table entry), so at equal exponent it gives a
  constant-factor speedup (measured `Dir0/Rec0` from 1.05 to 2.80 across toys).
  This is not an exponent gain.

Occupancy formulas used (verified by MC in output 1a, 1b):
`E[#distinct] = M(1-(1-1/M)^N)`, `E[excess] = N - E[#distinct] ~ N^2/(2M)`,
`E[dup pairs] = C(N,2)/M`,
`E[bins with mult>=2] = M(1-(1-1/M)^N-(N/M)(1-1/M)^(N-1))`.

## 3. Falsifiable predictions

1. **Random `F`, random targets:** large-prime multiplicity histogram matches
   uniform occupancy up to generic target-pair clustering (a target pair whose
   exponent difference lies in `F-F` gives `B` simultaneous `(k-1)`-sum
   collisions; this is a finite-size additive-energy effect, not curve
   structure). Recycled cross-target rows, after fixing the one-dimensional
   additive gauge (`sum of x-coefficients = 0`), have full informative rank `B`
   and recover `alpha`, with `y_i = log P_i - log P_0` verified.
2. **Generic controls:** exact-key algorithm on `Z/n` with the same scalars and
   targets gives identical counts, ranks, and recovered `alpha` to the curve
   (the curve group is cyclic of order `n`). Curve x-coordinate key (`P ~ -P`)
   gives the same partition as generic negation key (`s ~ -s`). A generic
   random 2-to-1 encoding has similar cross-fiber pair counts but its pairs are
   spurious (no group relation; valid pairs ~0).
3. **Structured AP / hidden-AP factor bases:** massive collision excess and few
   distinct `k`-sum points (`k(B-1)+1`), but exact collision rank is `B-2`
   (one less than generic `B-1`), within-target repeats are alias rows, and
   cross-target collisions are bursty packets on few target pairs; no cost or
   exponent gain. `k`-sum tables shrink from `~B^k/k!` to `~kB`, hurting target
   hit rate.
4. **L=1 vs L>=2:** `L=1` nullity follows occupancy and reaches `B` rows at
   `N ~ sqrt(2Bn) = o(n)` entries; `L=2,3` nullity is 0/near 0 for `N/M < ~0.5`
   and jumps only at `N = Theta(M)`, i.e. `N*L = Theta(n)` entries.
5. **Adaptive growth:** promoting the most frequent repeated large primes into
   `F` adds one unknown and at most one net independent row per promotion (the
   same information subtraction already extracts), plus a table rebuild;
   adding neighbor points `L + F0[j]` adds unknowns that no old relation
   references. Both should cost more than non-adaptive recycling at `F0`.

## 4. Measured results (all in `recycling_hypergraph_output.txt`)

**Full-table DLP recovery (2a):** 10/10 `(fixture, k=2,3)` cases solved,
`[alpha_rec]G == Q` and all factor-base logs verified (`solved=True`,
`x_ok=True`). Examples: T20 k=2 `B=82`, 3403 multisets, 10 collisions
(homogeneous rank 10), 26145 attempts, 143 target rows, rank 83/83; T20 k=3
`B=15`, 680 multisets, 0 collisions, 12295 attempts, rank 16/16. T16 k=2
`B=41`, 861 multisets, 6 collisions, rank 42/42; T16 k=3 `B=10`, 220
multisets, rank 11/11.

**Collision anatomy at collision-rich `B_coll=ceil(n^{3/(4k)})` (2b):**

- T20 k=2, `B=143`: 10296 multisets, 10215 distinct, excess/pairs 81, max mult
  2, exact collision rank 81; x-coordinate cross-pairs 93, all valid sign pairs,
  combined homogeneous rank 112. Generic random-2-to-1 control: 110 cross
  pairs, 0 valid (all spurious). Exact-key and negation-key controls identical.
- T16 k=2, `B=64`: 2080 multisets, 2047 distinct, excess 33/pairs 34, exact
  rank 32; x-sign pairs 51, combined rank 47; random-encoding 34 cross pairs,
  0 valid.
- T20 k=3, `B=28`: 4060 multisets, 4050 distinct, excess 10, exact rank 10;
  x-sign pairs 17, combined rank 12; random-encoding 11 cross pairs, 0 valid.
- T101 k=2, `B=6`: 21 multisets, 21 distinct (0 exact collision), x-sign pair
  1, combined rank 1; generic random-encoding 0 cross pairs.

**Structured factor bases (2c, `B=12`):** AP and hidden-AP both give k=2:
78 multisets -> 23 distinct, excess 55, pairs 125, max mult 6, exact rank
10 = `B-2` (vs generic `B-1=11`); k=3: 364 multisets -> 34 distinct, excess
330, pairs 2650, max mult 21, exact rank 10 = `B-2`. Fixed AP has 0 x-sign
pairs; hidden AP on tiny `n` (T101/T211) has accidental wrap-around x-sign
pairs raising combined rank to at most `B-1=11` (finite-`n` artifact).

**Large-prime histogram from `(k-1)`-sums (3, 3b):** 30/30 curve rows
(5 fixtures x k=2,3 x random/AP/hidden-AP) matched the generic `Z/n` exact-key
control on every metric. All 10 random-`F` rows recovered `alpha` with
gauge-fixed rank `B/B` and `y_ok=True`:

- T20 k=2 (T=344): draws 28208, distinct 27570 vs uniform 27497.6, excess 638
  vs 710.4, cross 638, rank 82/82, solved. T20 k=3 (T=80): draws 9600, distinct
  9466 vs 9516.8, excess 134 vs 83.2 (target-pair clustering: 4 target pairs
  with difference in `F-F` contribute 15 collisions each; 74 single pairs),
  cross 134, rank 15/15, solved.
- T16 k=2 (T=180): draws 7374, distinct 6972 vs 6970.9, excess 402 vs 403.1,
  rank 41/41, solved. T16 k=3: draws 4400, distinct 4250 vs 4254.4, excess 150
  vs 145.6, rank 10/10, solved. T1009 k=3: excess 247 vs 245.4, rank 4/4.
- AP T20 k=3: draws 9600, distinct 2320 (excess 7280 vs 83.2 expected), max
  multiplicity 8, within-target 7280, cross-target 0, alias rank 13/14,
  recycled rank 0/15, not solved. Hidden AP T20 k=3: within 7189, cross 118,
  alias 13/14, recycled rank 14/15, not solved.
- AP T16 k=3: within 2796, cross 127, alias 8/9, recycled rank 10/10, solved
  (bursty packets still cover enough target pairs at this size). AP T20 k=2
  (T=344): excess 669 vs 710.4, cross 669, rank 82/82, solved at same cost as
  random `F` (no gain).
- Deduped distinct-`S` mode (3b): T20 k=3 random `D=120`, excess 96 vs 83.2,
  rank 15/15, solved; AP `D=29`, draws 2320, excess 0 vs 4.9, cross 0, rank
  0/15. T16 k=3 AP `D=19`, excess 24 vs 17.6, cross 24, rank 10/10.

**L=1 vs L=2,3 incidence nullity (4):** matches random hypergraph MC closely.
T101 (`n=107, B=5, M=101`): L=1 N=81 -> nullity 31.0 (MC 25.1); L=2 N=81
(entries 162) -> 5.0 (MC 5.72); N=162 (324 entries) -> 64.0 (MC 65.84); L=3
N=81 (243 entries) -> 0.0 (MC 0.0); N=162 (486 entries) -> 62.0 (MC 62.04).
T211 (`n=227, B=7, M=219`): L=2 N=175 (350 entries) -> 11.0 (MC 12.20);
N=350 (700 entries) -> 136.0 (MC 141.00); L=3 N=350 (1050 entries) -> 134.0
(MC 132.44); L=1 N=175 and N=350 -> 51.0 (MC 54.84) and 179.0 (MC 174.44).

**Adaptive growth (5):** promoting `r` repeated primes or adding `r` neighbors
never beat non-adaptive recycling at `F0`. `W_P/Rec0` = 1.362..1.686;
`W_N/Rec0` = 1.660..1.988 across all 10 `(fixture,k)` cases. E.g. T20 k=2:
`B0=82`, N0=9503, 80 repeated primes, r=27; stage-1 rank 80/83, promote rank
107/110 (deficit 3), neighbor rank 80/110 (deficit 30); `W_P/Rec0=1.479`,
`W_N/Rec0=1.671`. T20 k=3: `B0=15`, N0=4064, r=5; stage-1 rank 15/16, promote
20/21 (deficit 1), neighbor 15/21 (deficit 6); `W_P/Rec0=1.362`,
`W_N/Rec0=1.728`. Meanwhile `Dir0/Rec0` = 1.05..2.80 confirms recycling itself
gives only a constant-factor speedup over direct rare-hit tables.

## 5. Positive vs negative outcomes

**Positive / verified:**
- End-to-end DLP recovery via collision + linear algebra on all fixtures and
  `k=2,3`; recycled large-prime collisions alone recover `alpha` on all
  random-`F` histogram rows (gauge fixed) and verify all log differences.
- Analytical occupancy / hypergraph model quantitatively matches MC and curve
  incidence toys.
- Full-table exponent `k/(2k-1) -> 1/2` reproduced; recycling gives a real
  constant-factor improvement (avoids `k!` rare-hit waiting), but no exponent
  improvement.
- Curve x-coordinate collisions are exactly negation/quotient collisions;
  generic negation-key control is identical, confirming generic behavior.
- Clear positive control for what structure would buy: AP/hidden-AP concentrates
  collisions enormously (and hidden AP with known construction would cap
  informative rank at 3 target rows), but this requires exponent-linear
  structure not constructible from curve coordinates generically.

**Negative:**
- No non-generic concentration on random curve factor bases / random targets
  beyond uniform occupancy and generic additive-energy clustering.
- `L>=2` recycling is much worse (`Theta(n)` entries); `L=1` is exponent-neutral.
- AP/hidden-AP raw concentration is alias/packet-driven (`alrank <= B-2`,
  cross-target bursts on few target pairs, tiny `k`-sum table); no cost or
  exponent gain, and at T20 k=3 AP gives zero cross-target recycled rows at
  T=80.
- Generic random 2-to-1 coordinate collisions are spurious; they must not be
  treated as relations.
- Adaptive promotion and neighbor growth around repeated large primes increase
  work relative to non-adaptive recycling at `F0`; promotion adds one unknown
  per net direct row plus a table rebuild, neighbor growth adds unknowns with
  no relation referencing them.

## 6. Evidence needed to establish a non-generic concentration mechanism

A credible claim would need, on actual prime-field curves without an exponent
oracle:

1. An explicit, efficiently constructible factor base `F` (or algebraic
   relation-generation rule using curve coordinates / endomorphism / isogeny
   structure) that produces large-prime multiplicity excess beyond uniform
   occupancy on uniformly random targets `R=uG+vQ`, stable across seeds and
   fixtures (not just tiny-`n` wrap-around or shared-summand clusters).
2. A demonstration that the repeated large primes yield **informative** recycled
   rank (rows with nonzero `alpha` component, after quotienting construction
   aliases / gauge) above the random-hypergraph prediction at the same number of
   draws, with end-to-end recovery `[alpha_rec]G == Q` and verified factor-base
   logs.
3. Cost accounting that includes building the structure and the table, beating
   the full-table exponent `n^{k/(2k-1)}` (and asymptotically `sqrt(n)`, aiming
   at `n^{1/3}`) at 256-bit scale, not only a constant-factor win.
4. A generic cyclic-group control with random 2-to-1 encoding that fails to
   reproduce the effect (proving it is curve/coordinate-specific rather than
   generic collision statistics); an x-coordinate/negation map alone is generic
   and behaves like a random quotient.
