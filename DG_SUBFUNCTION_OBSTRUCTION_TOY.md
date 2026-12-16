# Dinur–Golovnev modular sub-function decomposition: EC-group transfer test

Code: `dg_modular_subfunction_toy.py` · output: `dg_modular_subfunction_output.txt`

## Hypothesis tested

Dinur–Golovnev (ICALP 2026 / arXiv:2512.04258v2) improve kSUM-Indexing by
splitting an integer query modulo two primes `p,q ~ n`:

```
d = y mod q,   y' = y mod p,
f_d(i) = (value mod p) of the first j with a_i + a_j == d (mod q).
```

Inverting the single sub-function `f_d` at `y'` recovers a pair summing to
`y`.  The construction fundamentally uses the ring homomorphism / modular
reduction of the input **integers**: addition is preserved mod `p` and mod
`q`.

Question: can this decomposition be specialized to the EC group `E(F_p)` /
its x-coordinate sumset `C=V+V` (or an offline multi-target version) to get
a cheaper structured 2SUM/3SUM data structure for `C`?

## Part A — positive control on integers (`Z`)

`V=[12,4,16,9]`; `C=V+V={8,13,16,18,20,21,24,25,28,32}` (`N=10`); choose
`q=101 > max pair sum` (no mod-q sum collisions), `p=17`.  Build the raw
sub-function table `f_d(i)` for all `d∈Z/q`, `i∈C` (`q*N=1010` entries,
inverse keys 30).

Queries `y=c_a+c_b` reduced to `(y mod q, y mod p)`: **50/50 recovered pairs**
with exact verification.  This confirms the decomposition mechanism: one
sub-function `f_d` per query suffices; the raw table has `O(N²)` advice, and
Dinur–Golovnev compress that advice via Fiat–Naor function inversion (the
full-cost exponents of that compression are in
`SUM_INDEXING_TRADEOFFS_TOY.md`).

## Part B — EC group test: coordinate reduction mod q is not additive

For `E: y²=x³+59x+6` over `F_101` (`n=107` prime), sample 2000 random valid
signed 6-sum decompositions `R = Σ ε_i P_i` and compare candidate maps
`φ_x(P)=x(P) mod q` and `φ_y(P)=y(P) mod q`:

| q | match rate `x mod q` | random `1/q` | match rate `y mod q` |
|--:|--:|--:|--:|
| 5 | 0.1870 | 0.2000 | 0.2095 |
| 7 | 0.1390 | 0.1429 | 0.1405 |
| 11 | 0.0880 | 0.0909 | 0.0915 |
| 13 | 0.0725 | 0.0769 | 0.0760 |

Match rates are at the random `1/q` level, not 1: coordinate reduction is
**not** an approximate homomorphism.  Using it as a necessary-condition
filter for valid decompositions would reject about `1−1/q` of true
decompositions.  Group-theoretically, `E(F_p)` is cyclic of prime order
`n=107`, and for any `q<n` the only homomorphism `Z/n → Z/q` is trivial.
The same holds for any generic cyclic group of prime order.

## Full-cost accounting and verdict

- The Dinur–Golovnev speedup depends on an integer modular homomorphism; no
  analogous nontrivial homomorphism exists on `E(F_p)` or on its x-coordinate
  sumset `C=V+V`.  A random-encoding generic-group control has the same
  trivial-homomorphism obstruction.
- Even if the DG `kSUM-Indexing` tradeoff were granted on the list `C` of
  size `N=B²`, `SUM_INDEXING_TRADEOFFS_TOY.md` shows the best full-cost
  total exponents are `4/7` (`k=3` via `≤2N` pair queries, `δ=0`, equal to
  the trivial pair table) or `6/11` (`k=4`, `δ=0`, equal to the full 6-sum
  table); the improved `TS=N^{2.5}` / kSUM tradeoffs have preprocessing time
  `O~(N^{k-1})` and do not beat these at cube-root parameters.
- The offline multi-target streaming wedge query
  (`BATCHED_WEDGE_QUERY_TOY.md`) remains the best exact batching formulation
  (`N²+TN` time, `TN` memory) and has the same generic `N²` exponent; no
  modular sub-function decomposition can be instantiated to improve it.

**Verdict:** negative transfer result with a positive integer control;
no structured 2SUM/3SUM-Indexing data structure for `C=V+V` via
Dinur–Golovnev modular decomposition is available.  This closes that
literature-based avenue; the practical `O(n^{1/3})` objective remains unmet.
