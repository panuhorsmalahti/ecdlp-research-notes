# Oracle-cost frontier with variable arity and saturated probabilities (direction 6)

Code: `oracle_cost_frontier_arity.py` · output: `oracle_cost_frontier_arity_output.txt`

## Model

Factor base size `B = n^beta`, decomposition arity `m` (number of summands),
per-attempt bounded-decomposition oracle cost `D = n^delta`, unlabelled
factor base (unknown logs):

```
success prob per target       = min(1, n^(m*beta - 1))
attempts for B relations      = n^(beta + max(0, 1 - m*beta))
relation collection exponent  = beta + delta + max(0, 1 - m*beta)
linear algebra exponent       = 2*beta   (sparse LA assumed ~B^2)
total exponent                = max(beta + delta + max(0,1-m*beta), 2*beta)
```

Re-optimised `beta` for fixed `m, delta`:

```
E_opt(m,delta) = 2(1+delta)/(m+1)   if delta <= 1/m
               = 1/m + delta        if delta >= 1/m
```

## Fixed beta = 1/6 (the direction-6 table)

Total exponent `= max(1/6 + delta + max(0, 1 - m/6), 1/3)`.

| m | sparse term `max(0,1-m/6)` | max delta for total <= 1/3 | D < 2^ at 256 bits |
|--:|--:|--:|--:|
| 4 | 1/3 | impossible | - |
| 5 | 1/6 | 0 | 1 |
| 6 | 0 | 1/6 = 0.1667 | 2^42.7 |
| 7 | 0 | 1/6 | 2^42.7 |
| 8 | 0 | 1/6 | 2^42.7 |
| 12 | 0 | 1/6 | 2^42.7 |

This reproduces the user's table: `m=4` impossible, `m=5` needs `delta<=0`,
`m>=6` all allow `delta<=1/6` (the sparse term is already zero for `m>=6`).
For `m>=7` the total `1/3` comes purely from `2*beta` (linear algebra);
the relation collection term is `1/6+delta <= 1/3`.

## Fixed beta = 1/m (higher arity permits smaller factor bases)

Saturated regime (`m*beta=1`): total `= max(1/m + delta, 2/m)`.

| m | E(delta=0) | max delta for total <= 1/3 | max delta for total < 1/2 |
|--:|--:|--:|--:|
| 4 | 0.500 | impossible | impossible (equals 1/2 at best) |
| 5 | 0.400 | impossible | 0.300 (D<2^76.8) |
| 6 | 0.333 | 1/6 = 0.1667 | 1/3 |
| 7 | 0.286 | 4/21 = 0.1905 | 5/14 = 0.357 |
| 8 | 0.250 | 5/24 = 0.2083 | 3/8 = 0.375 |
| 9 | 0.222 | 2/9 = 0.2222 | 7/18 = 0.389 |
| 10 | 0.200 | 7/30 = 0.2333 | 0.400 |
| 12 | 0.167 | 1/4 = 0.2500 | 5/12 = 0.417 |
| 16 | 0.125 | 13/48 = 0.2708 | 7/16 = 0.4375 |

Formula for `m>=6`: `delta <= 1/3 - 1/m` (user's `1/3 - 1/m`). Higher
arity therefore relaxes the oracle budget linearly toward `1/3` as `m`
grows, at the cost of solving a much higher-degree decomposition problem.

## Witness-only relaxed oracle ("any one witness among many")

If `m*beta > 1`, each target has `n^(m*beta-1)` expected witnesses. If the
oracle returns ONE witness in cost `n^delta` without enumerating the
variety, the total is `max(beta + delta, 2*beta)`.

To stay within total `n^(1/3)`, one needs `2*beta <= 1/3` (so `beta<=1/6`)
and `beta+delta <= 1/3`. The best oracle budget is `delta <= 1/6`
achieved at `beta = 1/6`; no choice of `m > 6` relaxes this within the
`n^(1/3)` total budget. For example, at `beta=1/6, m=12`, each target has
about `n` 12-term representations, yet the oracle may spend only
`n^(1/6+o(1))` to return one of them (`D < 2^42.7` at 256 bits). That is
an extremely strong "witness-only" assumption: the witness count is
exponentially larger than the allowed search time, and the algebraic
system is also much harder than `m=6`.

At `beta=1/m`, `delta<=min(1/6, 1/3-1/m)`: m=6 1/6, m=7 4/21, m=8 5/24,
m=12 1/4.

## Labelled factor base (known logs; one decomposition solves the DLP)

If factor base points have known logs, decomposing a single
`R = Q + uG` (trying random `u`) gives `alpha` directly.

```
preprocessing = n^beta
attempts      = n^max(0, 1 - m*beta)
total         = max(beta, delta + max(0, 1 - m*beta))
```

* Free oracle, re-optimised `beta=1/(m+1)`: total exponent `1/(m+1)`
  (`m=3: 1/4`, `m=4: 1/5`, `m=5: 1/6`, `m=6: 1/7`).
* Fixed `beta=1/6`, `delta=0`: total `m=3: 1/2`, `m=4: 1/3`,
  `m=5: 1/6`, `m>=6: 1/6`; to beat rho (`<1/2`), delta must be `<1/6`
  for `m=4`, `<1/3` for `m=5`, arbitrary for `m>=6`.
* Without an oracle, balanced generic MITM for one target stays at
  `n^{1/2}`; a "fast labelled oracle" is exactly the 3SUM-Indexing target.

## Takeaway

1. `m=4` can never reach `n^(1/3)` even with a free oracle (best `n^(2/5)`
   unlabelled, `n^(1/4)` labelled).
2. At `beta=1/6`, all arities `m>=6` share the same relaxed oracle budget
   `delta <= 1/6`; raising arity does not relax the budget at fixed `beta`
   because the decomposition probability is already saturated.
3. Allowing smaller `beta=1/m` with higher `m` relaxes `delta` to
   `1/3 - 1/m`, but the decomposition problem grows rapidly in complexity
   with `m`; no algorithm attains even `delta=1/6` for `m=6`.
