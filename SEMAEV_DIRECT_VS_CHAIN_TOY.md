# Representation test: expanded Semaev summation polynomial vs auxiliary S3-chain

Code: `semaev_direct_vs_chain_toy.py` · output: `semaev_direct_vs_chain_output.txt`;
`semaev_direct_m4_probe.py` · output: `semaev_direct_m4_probe_output.txt`.

## Hypothesis

Bounded-decomposition systems can be written in two algebraic representations:

1. **Auxiliary S3-chain:** `f3(x1,x2,s1), f3(s1,x3,s2), ..., f3(s_{m-2},x_m,T)`
   plus `L_S(x_i)=0`; `2m-2` variables, degrees ≤4 and `B`.
2. **Expanded Semaev polynomial:** `f_{m+1}(x1,...,xm,T)=0` plus `L_S(x_i)=0`;
   only `m` variables, but `f_{m+1}` has degree `2^{m-1}` per variable and
   dense support.

Question: can the direct expanded polynomial (fewer variables, no
intermediates) make modern sparse F4 elimination practical for m=4/m=5/m=6?
This is a fresh algebraic-representation test using the sparse F4-style solver
`f4_chain_scaling_toy.py`, with T101 (`p=101,a=59,b=6,n=107`) and a
reachable target computed as an exact signed m-sum.

## Results: m=3 (direct `f4`, 125 terms, degree ≤4/var, total degree 12)

T101, m=3 (`f4(x1,x2,x3,T)` resultant), F4 solver 15 s limit:

| B | S | direct vars | direct F4 result | direct time | chain F4 result | chain time |
|--:|:--|--:|:--|--:|:--|--:|
| 2 | [85,73] | 3 | qdim 4, basis 8, rows 30, cols 125 | 0.018 s | qdim 5, basis 16, rows 64, cols 40 | 0.013 s |
| 3 | [72,51,8] | 3 | qdim 7, basis 24, rows 126, cols 125 | 0.097 s | qdim 9, basis 40, rows 220, cols 101 | 0.276 s |
| 4 | [65,31,20,0] | 3 | qdim 16, basis 52, rows 294, cols 177 | 0.738 s | qdim 19, basis 74, rows 492, cols 225 | 2.804 s |

Non-reachable control B=2 (`S=[76,35], T=0`): direct `unit=True` 0.022 s;
chain `unit=True` 0.033 s.  Both representations agree on reachability/unit
ideal.  (`qdim` differs because the chain includes intermediate `s_i`
variables and sign/multiplicity branches; direct counts x-tuples.)

For m=3 at these toy sizes the direct expanded `f4` representation is
actually faster (`B=3`: 0.097 vs 0.276 s; `B=4`: 0.738 vs 2.804 s), despite
denser coefficients, because it eliminates the auxiliary variables.

## Results: m=4 (direct `f5`, 5193 symbolic terms, degree ≤8/var, total degree 24)

`f5 = Res_U(f4(x1,x2,x3,U), f3(x4,T,U))`: symbolic construction took ~16.5 s
and yields 5193 terms; after substituting T=55 and reducing mod 101, 5157
terms.  B=2 (`S=[85,73]`), F4 limit 20 s:

| representation | vars | F4 result | rows | max cols | basis | time |
|---|--:|:--|--:|--:|--:|--:|
| direct expanded `f5` | 4 | qdim 8, unit False | 70 | 5163 | 13 | 13.85 s |
| auxiliary S3-chain | 6 | qdim 16, unit False | 318 | 179 | 42 | 0.609 s |

The direct representation's single polynomial has **5157 terms**; the
Macaulay matrix needs `max_cols=5163` (vs 179 for the chain), and even though
the linear algebra rank/basis is smaller, construction/dense-column overhead
makes direct elimination **~23× slower** at m=4 B=2.  For m=5/m=6 the direct
Semaev polynomial has degree `16/32` per variable (`9^5=59049` /
`17^6≈2.4e7` dense support upper bounds) and resultant construction itself
becomes infeasible; the chain stays sparse but times out at `m=5` already.

## Accounting and verdict

- Both representations are exact and zero-dimensional for fixed factor base
  and target; random-encoding controls are not literally applicable to the
  x-coordinate algebraic systems (no x-map in a random group), but the
  generic-group baselines `n^{1/2}` (rho) and `n^{2/3}` (MITM) bound any
  generic search.
- **m=3 toy:** direct expanded representation has a genuine constant-factor
  elimination advantage at small B (up to ~3.8× at B=4).
- **m=4+:** representation reverses: dense high-degree `f_{m+1}` explodes
  support columns (`5163` at m=4 B=2 vs `179` chain), and F4 time is ~23×
  worse; m=5/m=6 are worse still.  No representation yields a sub-`B³`
  single-target decomposition algorithm or changes the exponent; the
  elimination bottleneck remains fundamental.


## Superseding S5 correction

The m=4 "S5" numbers above (5193 symbolic / 5157 mod101, total degree24, width8, missing (8,8,8,8)) came from the old tropical resultant-variable bug computing S4(x1..x4)^2, not true S5. Correct fixed-T S5 is the full 9^4=6561 box over Z (T=0:5961), degree0..32, width8, includes all corners; mod101 T55 6488 etc. See TROPICAL_S5_CORRECTION.md and s5_symmetrized output. The m=2/m=3 chain conclusions are unaffected.
