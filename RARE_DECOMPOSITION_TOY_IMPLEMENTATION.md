# Rare-decomposition index-calculus wrapper on standard-curve toy instances

**Code:** `rare_decomposition_standard_toy.py`
**Output:** `rare_decomposition_standard_output.txt`

## What is implemented

A concrete end-to-end rare-decomposition index-calculus solver on prime-order
curves in the **secp256k1 family** `E: y^2 = x^3 + 7 (mod p)`, with `p` and
`n = #E(F_p)` odd prime. This is the toy realization of the independent-factor-
base wrapper discussed in `rare_decomposition_analysis.py`:

- `m = 4` independent factor bases `F_0,...,F_3`, each of size
  `B ≈ n^(1/5)`, using distinct random curve points;
- relation attempts `R = uG + vQ`; a relation is accepted when the decomposition
  oracle finds `P_0+...+P_3 = R` with `P_i ∈ F_i`;
- equations `e_{0,j0}+...+e_{3,j3} - v·alpha = u (mod n)`;
- sparse/dense Gaussian elimination over `F_n`.

The decomposition oracle here is **generic meet-in-the-middle** (pair tables
`F_0+F_1` and `F_2+F_3`), not the missing fast bounded Semaev oracle. It is
therefore a correctness/reference implementation and a cost measurement, not a
sub-square-root algorithm.

## Important algebraic detail found: block gauge symmetry

The relation matrix has `Ncols = 4B` factor-base log columns plus one `alpha`
column (`nvars = Ncols + 1`). It is **never full rank**. Adding constants `c_i`
to every log in block `F_i` with `c_0+c_1+c_2+c_3 = 0` leaves every relation
row unchanged. Hence the maximum rank is `Ncols + 1 - (m - 1) = Ncols - 2` for
`m = 4`.

The solver therefore must not require `rank = nvars`. It checks consistency and
requires the **alpha column to be a pivot**; then `alpha` is uniquely determined
even though individual factor-base logs are only determined up to this gauge.
This is implemented and all runs recover the secret correctly.

## Verified output (5 sizes, all solved)

```
bits=10 p=547 n=547 B=4 Ncols=16 attempts=79 successes=30 rows=30 rank=14/17 table+query adds=1076 time=0.004s solved=True
bits=12 p=2089 n=2143 B=5 Ncols=20 attempts=120 successes=30 rows=30 rank=18/21 table+query adds=2679 time=0.004s solved=True
bits=14 p=8209 n=8293 B=6 Ncols=24 attempts=247 successes=40 rows=40 rank=22/25 table+query adds=8368 time=0.011s solved=True
bits=16 p=32803 n=32497 B=8 Ncols=32 attempts=373 successes=50 rows=50 rank=30/33 table+query adds=22476 time=0.029s solved=True
bits=18 p=131251 n=130579 B=11 Ncols=44 attempts=681 successes=60 rows=60 rank=42/45 table+query adds=79251 time=0.096s solved=True

Measured log-log slope, oracle point additions vs n: 0.785
Measured log-log slope, wall time vs n:               0.599
```

Every reported `solved=True` means the recovered scalar was checked against the
secret and the linear system was consistent with `alpha` a pivot. The rank in
each row equals `Ncols - 2`, exactly the gauge-predicted maximum.

## Why this is still not the objective

The generic MITM oracle costs `B^2` per query. For `m=4`:

- ideal O(1)-oracle wrapper: relation queries `4 n^(2/5)`, LA `16 n^(2/5)`,
  total `O(n^(2/5))`;
- implemented MITM oracle: relation-work exponent is much larger (measured
  oracle-addition slope `0.785` over these tiny ranges; wall-time slope `0.599`).

For `m=5` the same wrapper reaches `n^(1/3)` **only** with an O(1)-ish bounded
decomposition oracle. At `n ≈ 2^256`:

| m | beta | log2 B | log2 columns mB | ideal relation log2 | ideal LA log2 | exponent budget vs 2^128 |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.200 | 51.20 | 53.20 | 104.40 | 106.40 | 23.60 |
| 5 | 0.167 | 42.67 | 44.99 | 87.66 | 89.98 | 40.34 |

Even the *ideal* `m=5` wrapper is `~2^90` work units at 256-bit parameters
(factor `m^2 = 25` over `n^(1/3) = 2^85.3`), and the missing oracle still has
to run in polynomial/polylog time. The implemented MITM oracle is far worse.

**Status:** wrapper verified end-to-end on standard-curve toy instances; the
missing practical `m=5` bounded decomposition oracle remains unfound.
