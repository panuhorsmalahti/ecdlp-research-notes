# Toy Hellman/Fiat–Naor 2SUM-indexing tradeoff on `C=V+V` vs random control

Code: `fiat_naor_toy.py` · output: `fiat_naor_toy_output.txt`

## Setup

Lists of size `N` in a large additive cyclic group `Z/M` (`M` prime ~`B^6`):
`C=V+V` from `B=5` random elements (`N=15`, `D=N^2=225`) versus a random
control list of the same size.  Query asks whether a pair sums to `y`.
Hellman/Fiat–Naor-style chains on the pair-sum function `g(i,j)=A_i+A_j`
(domain `D=N^2`) with reduction functions `R_r`, chained as
`F_r(x)=R_r(g(x))`: `c` chains per table, chain length `L`, `Tn` tables;
stored endpoints `S ~ c·Tn`, preprocessing `~ c·Tn·L` evaluations, online
query `~ Tn·L` evaluations.  Queries tested over **all** reachable pair-sum
values; every found witness verified by `g(x)==y`.  Random control uses the
same procedure on a random list of the same size.

## Measured results (`N=15, D=225`)

| list | c,Tn,L | stored endpoints | preproc evals | avg query evals | success over reachable | no-table success |
|---|---|--:|--:|--:|--:|--:|
| C=V+V (70 distinct sums) | 2,2,8 | 3 | 32 | 18.7 | 17/70 = 0.243 | 70/70 |
| C=V+V | 3,3,8 | 9 | 72 | 25.8 | 35/70 = 0.500 | 70/70 |
| C=V+V | 4,4,8 | 14 | 128 | 30.2 | 44/70 = 0.629 | 70/70 |
| C=V+V | 4,6,10 | 21 | 240 | 44.9 | 52/70 = 0.743 | 70/70 |
| C=V+V | 8,8,6 | 52 | 384 | 25.9 | 62/70 = 0.886 | 70/70 |
| random (120 distinct sums) | 2,2,8 | 3 | 32 | 16.6 | 17/120 = 0.142 | 120/120 |
| random | 3,3,8 | 9 | 72 | 25.1 | 51/120 = 0.425 | 120/120 |
| random | 4,4,8 | 16 | 128 | 30.6 | 63/120 = 0.525 | 120/120 |
| random | 4,6,10 | 22 | 240 | 45.8 | 86/120 = 0.717 | 120/120 |
| random | 8,8,6 | 54 | 384 | 28.3 | 108/120 = 0.900 | 120/120 |

- Hellman/Fiat–Naor tradeoff behaves as expected on both lists: success rises
  with `c,Tn,L` (roughly `~c·Tn·L/D` coverage with collisions); stored
  endpoints are much smaller than full pair table `N^2`, at the cost of
  query time growing like `Tn·L` and incomplete success (small toy needs
  success amplification/multiple passes as in Fiat–Naor/GGH+20).
- `C=V+V` has fewer distinct pair sums (70 vs 120) due to 4-multiset
  regrouping, giving only a mild constant-factor higher coverage per chain;
  it does **not** change the generic tradeoff exponent.  At this tiny `N`,
  both schemes are dominated by the direct no-table `O(N)` hash-query
  baseline (`S=N`, always succeeds) and the full pair table (`S=N^2`, `Q=O(1)`).
- Full accounting: preprocessing evaluations (`c·Tn·L`), stored endpoints,
  query evaluations counted; all found pairs verified.  The generic
  Fiat–Naor/GGH tradeoff `S^3 T = Õ(N^6)` applies equally to any list; no
  sumset-specific improvement or sub-`B^3` single-target 6SUM/space-time
  tradeoff is obtained.  This agrees with `SUM_INDEXING_TRADEOFFS_TOY.md`.

**Verdict:** negative for exploiting `C=V+V` structure; only generic
tradeoff behavior and a constant distinct-sum reduction.
