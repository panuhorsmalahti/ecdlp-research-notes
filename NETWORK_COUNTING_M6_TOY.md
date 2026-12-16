# Executable exact network-evaluation oracle for m=6, integrated full DLP recovery

**Code:** `network_counting_m6_dlp.py`
**Output:** `network_counting_m6_dlp_output.txt`

## What is implemented

An executable **exact network-value / prefix-count oracle** for the m=6
addition-chain decomposition network

```text
S_0 = O,  S_i = S_{i-1} + P_i  (i=1..6),  S_6 = R,  P_i in F,
```

where `F` is the factor base of points with `x < ceil(p^(1/6))`.
The network is contracted by dynamic programming over intermediate sums:

```text
layers[k][S] = exact number of ordered k-tuples from F summing to S.
```

`count(R)` returns `layers[6][R]`; `prefix_count(R, prefix)` returns the exact
number of completions of a prescribed prefix; lexicographic backtracking over
the suffix layers returns a witness.  The counter is integrated into the full
m=6 index-calculus wrapper (relation rows, modular linear solve, DLP check).

This is a real executable network evaluator, not a hash/MITM pair table.
However, its contraction cost is `|F|^6 ≈ p` (the layer-6 state space can be
size `≈ p`), so it is **not** the `p^(o(1))` Anthropic/Kaarelson counting
engine and does **not** yield a sub-square-root algorithm.

## Verified output

```text
T101  p=  101 n=  107 X=3 |F|= 2 layer_entries=    28 contraction_ops=     42 build=0.000s attempts=  31 verified=3 rank=3/3 total=0.000s solved=True
T211  p=  211 n=  227 X=3 |F|= 4 layer_entries=   140 contraction_ops=    364 build=0.004s attempts=  32 verified=5 rank=5/5 total=0.004s solved=True
T1009 p= 1009 n= 1013 X=4 |F|= 4 layer_entries=   140 contraction_ops=    364 build=0.000s attempts=  98 verified=5 rank=5/5 total=0.002s solved=True
T16   p=65353 n=65003 X=7 |F|= 6 layer_entries=   532 contraction_ops=   1806 build=0.001s attempts=1800 verified=7 rank=7/7 total=0.059s solved=True

Solved 4/4 fixtures end-to-end.
```

All four full discrete logarithms up to `T16` (`n=65003`) were recovered using
the exact network oracle, verified by `[α]G = Q`, with exact prefix-count
checks on every accepted witness.

## 256-bit accounting and honest limit

- `|F| ≈ p^(1/6) ≈ 2^42.7`; the layer-6 network state space has up to
  `≈ p ≈ 2^256` entries, and contraction uses `|F|^6 ≈ p ≈ 2^256` point
  additions.
- Relation collection after precomputation needs `≈|F|` queries, but the
  `O(p)` contraction dominates: total `≈p`, far worse than Pollard rho and
  **not** `O(n^(1/3))`.
- The actual galactic `p^(o(1))` counting-engine oracle remains
  non-executable (audited in `counting_engine_execution_audit_output.txt`);
  this exact network evaluator is an executable stand-in/benchmark, explicitly
  not the fast oracle.
- Therefore the practical non-Bernstein `O(n^(1/3))` target remains unmet.
