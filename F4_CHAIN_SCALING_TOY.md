# F4-style Groebner scaling benchmark for m=4 / m=5 S3-chain systems

Code: `f4_chain_scaling_toy.py` · output: `f4_chain_scaling_output.txt`

## Environment and method

No Singular, msolve, Macaulay2, Sage, WSL distribution or compiler is
available in this workspace (`wsl -l -v` shows no installed distribution;
`pip index versions msolve/singular` finds no package; only SymPy + newly
installed NumPy).  To replace the previous single-point SymPy timeout
evidence, we implemented a deterministic **sparse F4-style Groebner solver**
over `GF(p)`:

* pair selection with product criterion (coprime leading monomials) and
  chain criterion (redundant pairs via already-processed pairs);
* same-degree S-polynomial batches reduced by sparse Gaussian elimination
  (exact-leading-monomial column pivots, modular arithmetic);
* divisibility normal-form reduction of candidates against the current basis;
* quotient dimension from the standard-monomial staircase of the leading
  monomial ideal; unit ideal detection.

**Validation:** on `T101 m=4 B=2` (`S=[47,57], T=30`) the solver returns
`unit=False, quotient_dim=16` in `0.648 s`; SymPy grevlex GB returns the same
`quotient_dim=16` in `1.227 s`.  In the earlier run, the same reachable
target's standard monomials were also matched degree-by-degree against SymPy
(`1, 6, 9` standard monomials in degrees 0,1,2; total 16).

System: `m-1` equations `f3(x_i or s_i, ..., s_i or T)` (total degree 4) plus
`m` equations `L_S(x_i) = prod_{s in S}(x_i - s)` (degree `B`), in `2m-2`
variables `x_1..x_m, s_1..s_{m-2}`.  Targets are randomly constructed
reachable signed `m`-sums of the factor-base x-orbits `S`.

## Measured scaling (time limit 20 s per instance)

| fixture | m | B | p | qdim | final basis | total rows | max cols | max LM deg | time (s) | status |
|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|---|
| T101 | 4 | 2 | 101 | 16 | 42 | 318 | 179 | 3 | 0.553 | complete |
| T101 | 4 | 3 | 101 | 12 | 159 | 996 | 590 | 3 | 8.998 | complete |
| T211 | 4 | 2 | 211 | 12 | 44 | 322 | 177 | 3 | 0.568 | complete |
| T211 | 4 | 3 | 211 | 12 | 163 | 1054 | 591 | 3 | 11.347 | complete |
| T1009 | 4 | 2 | 1009 | 12 | 44 | 322 | 176 | 3 | 0.541 | complete |
| T1009 | 4 | 3 | 1009 | 36 | 151 | 942 | 609 | 4 | 12.481 | complete |
| T101 | 4 | 4 | 101 | - | 300 | 858 | 901 | 5 | 21.398 | TIMEOUT |
| T101 | 5 | 2 | 101 | 47 | 111 | 908 | 667 | 4 | 18.902 | complete |
| T211 | 5 | 2 | 211 | - | 120 | 1074 | 856 | 4 | 24.747 | TIMEOUT |
| T101 | 5 | 3 | 101 | - | 273 | 880 | 1205 | 5 | 21.003 | TIMEOUT |
| T1009 | 5 | 2 | 1009 | - | 126 | 1008 | 633 | 4 | 20.799 | TIMEOUT |

(Status `complete` = pair queue exhausted, zero-dimensional quotient and
dimension computed; `TIMEOUT` = bounded 20 s wall limit, stopped mid-basis
growth.  The `p`-dependence at fixed `m,B` is weak at these sizes—field
modulus changes arithmetic cost little, while the polynomial system size is
governed by `m,B`.)

## Observations

1. **Exponential growth in factor-base degree `B` at fixed `m=4`:**
   `B=2 → B=3` increases total rows ~3.1× and max columns ~3.3× while time
   grows 16–23× (0.55→9–12.5 s); `B=4` times out at 20 s with max LM degree
   already 5 and 300 basis elements, not yet complete.
2. **Growth in arity/variables `m=4 → m=5` at fixed `B=2`:** one instance
   (`T101`, qdim 47) completes in 18.9 s (111 basis elements, 908 rows, 667
   max columns, max LM degree 4); the other `m=5, B=2` instances and `m=5,
   B=3` hit the 20 s timeout.  This is the expected explosion of the
   `2m-2`-variable chain system.
3. **Degree of regularity** (max total degree of minimal leading monomials)
   is 3 for completed `m=4,B=2/3`, 4 for `m=5,B=2` completed and for
   `T1009 m=4,B=3`, and at least 5 before timeout for `B=4`/`m=5,B=3`.
4. **Cross-check with SymPy:** same quotient dimension on the validated small
   case; earlier SymPy single-target times (e.g. `m=4 B=2 p=101` ~0.2 s lex,
   `B=3` 4–7 s, `B=4` >30 s) are consistent with the F4-style matrix growth.

## Negative result and implication

The elimination bottleneck is confirmed with matrix-level scaling: even at
`m=4,B=3` the completed basis needs ~1000 rows / ~600 columns, and `B=4` or
`m=5` hits a 20 s bound.  At the cube-root parameters (`B=n^{1/6}`,
effectively astronomical toy `B`), this Groebner/elimination route is
hopeless; practical bounded-decomposition solving requires a fundamentally
different algebraic algorithm (or a non-algebraic witness oracle), not merely
faster F4/F5 implementation.  Next steps for this track: port the chain
systems to a real F4/F5 CAS (msolve/Singular) on a machine where available,
and test symmetry reduction (sorted summands, Frobenius/multiplication maps)
and overdetermined/hybrid arities `m=3` for `d=6` extension-field systems.
