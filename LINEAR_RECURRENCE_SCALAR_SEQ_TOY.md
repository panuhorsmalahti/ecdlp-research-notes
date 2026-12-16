# Scalar-indexed coordinate sequences and Berlekamp–Massey linear-complexity toy

Code: `linear_recurrence_scalar_seq_toy.py` · output: `linear_recurrence_scalar_seq_output.txt`

## Hypothesis tested

For prime-order `E/F_p` with generator `G`, consider the scalar-indexed
coordinate sequences

```
s_m = x([m]G),   t_m = y([m]G),    m = 1,2,...,L.
```

A possible non-generic shortcut would be a short linear recurrence over
`F_p` (small minimal linear complexity `d << L`): then all scalar multiples
would admit a compact rational generating function / small companion-matrix
state, potentially enabling a sub-rho index lookup for a target coordinate.

We compute sequences directly by repeated elliptic addition and measure
their Berlekamp–Massey minimal linear complexity `d`, comparing against:

- positive BM controls: a geometric sequence (order 1) and an explicit
  order-3 recurrence;
- five uniform random sequences of the same length over `F_p`.

For random length-`L` sequences over a large field the expected minimal
linear complexity is `L/2 + O(1)` (with high probability at the typical
value), so `d ≈ L/2` on coordinate sequences falsifies the low-order
linear-recurrence hypothesis at the tested sizes.

## Fixtures and measured results

All fixtures are prime-field curves with prime order `n`; `#E(F_p)`,
`G` on curve, and `[n]G=O` are checked. `L = min((n-1)//2, 1000)`.

| fixture | p | a | b | n | G | L | `d(x-seq)` | `d(y-seq)` | random controls | mean random |
|---|---:|---:|---:|---:|---|---:|---:|---:|---|---:|
| T101 | 101 | 59 | 6 | 107 | (78,4) | 53 | 27 | 27 | `[27,27,27,27,27]` | 27.0 |
| T211 | 211 | 166 | 158 | 227 | (155,121) | 113 | 57 | 57 | `[57,57,57,57,57]` | 57.0 |
| T1009 | 1009 | 1 | 14 | 1013 | (0,425) | 506 | 253 | 253 | `[253,253,253,253,253]` | 253.0 |
| T2003 | 2003 | 896 | 1219 | 2039 | (1,46) | 1000 | 500 | 500 | `[500,500,500,500,500]` | 500.0 |
| T3001 | 3001 | 1159 | 1467 | 3019 | (1,714) | 1000 | 500 | 500 | `[500,500,500,500,500]` | 500.0 |
| T4001 | 4001 | 2763 | 1486 | 3917 | (3,1329) | 1000 | 500 | 500 | `[500,500,500,500,500]` | 500.0 |

- At every tested size, both finite coordinate prefixes have `d = ceil(L/2)`
  (or `L/2` for even `L`), the typical random-sequence value (not the
  maximum, which is `L`).  No low-order recurrence appears in these prefixes,
  including at `L=1000` over `p=2003,3001,4001`.
- Positive BM controls at `p=101`: geometric order-1 -> `d=1`; explicit
  order-3 recurrence -> `d=3`.  Thus BM is distinguishing genuine low
  complexity; the coordinate sequences are not low complexity.
- Seeded random controls use `random.Random(20261215+p)` and 5 independent
  uniform length-`L` sequences per fixture.  (For large `p`, random
  sequences take the typical value `ceil(L/2)` with probability `1-O(1/p)`;
  the audit notes all 30 controls hitting the typical value is statistically
  expected, probability ~0.92.)
- Timings (generation plus point count plus 7 BM runs per fixture):
  `0.002s, 0.005s, 0.107s, 0.443s, 0.433s, 0.404s` in Python.

## Accounting / scope

- **What is accounted for:** sequence generation by `L` elliptic additions
  (`O(L)` group ops, i.e. `O(L log p)` field ops with affine inversions),
  Berlekamp–Massey `O(L²)` field operations, memory `O(L)` for the sequence
  and BM connection polynomial; fixture verification point count `O(p log p)`
  is toy-only.  No preprocessing reuse, multi-target or special-curve
  assumption is used; the test applies to all six ordinary prime-field
  prime-order curves.
- **No DLP algorithm is claimed:** this is a structural falsification of a
  low-rank linear-recurrence shortcut for scalar-indexed coordinate
  sequences, not an end-to-end ECDLP solver.  No relation collection,
  linear algebra, or per-target search follows from the negative result.
- **Limitations:** nonlinear recurrences (e.g. elliptic divisibility
  sequence Somos-4 relations) and non-coordinate functions are not ruled
  out by BM over `F_p`; the test only rules out a low-order linear recurrence
  in the coordinate sequences themselves.  A positive algorithm would still
  need executable preprocessing, relation/target search, and full cost
  accounting, none of which exists here.

**Verdict:** negative structural test for these finite prefixes on the six
tested prime-order curves: the scalar-indexed x- and y-coordinate sequences
have typical linear complexity `≈L/2` rather than a short recurrence.  No
sub-rho or `n^{1/3}` algorithm follows; the practical non-Bernstein
prime-field ECDLP objective remains open.
