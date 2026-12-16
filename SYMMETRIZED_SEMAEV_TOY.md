# Symmetrized Semaev toy for bounded decomposition (prime-field, distinct-x only)

Code: `symmetrized_semaev_toy.py` · output: `symmetrized_semaev_output.txt`

## Idea

The Semaev polynomial `S_{m+1}(x1,...,xm,T)` is symmetric in the `m` summand
x-coordinates.  Following the symmetrized summation polynomial literature
(Joux–Vitse, *Symmetrized summation polynomials*, 2014), write it in elementary
symmetric variables `e1..em` where

```
g(Z) = Z^m - e1 Z^{m-1} + e2 Z^{m-2} - ... + (-1)^m e_m = prod_i (Z - x_i).
```

For a **distinct** x-subset of factor base `S` (`|S|=B`), all its roots lie in
`S` iff `g(Z) | L_S(Z)` where `L_S(Z)=prod_{s in S}(Z-s)`.  Encode this by the
`m` coefficients of `L_S(Z) mod g(Z)` (a degree-`<m` remainder).  The
symmetrized system in `e1..em` is

```
S~_{m+1}(e1,...,em,T) = 0,
[Z^j] (L_S(Z) mod g(Z)) = 0,   j = 0,...,m-1,
```

i.e. `m+1` equations in `m` variables.  The direct baseline is

```
S_{m+1}(x1,...,xm,T) = 0,  L_S(x_i) = 0 (i=1..m)
```

in `x1..xm` (also `m+1` equations in `m` variables).  Both are solved with the
same sparse F4 solver (`f4_chain_scaling_toy.f4_solve`).

**Scope warning:** `g|L_S` requires distinct x-values.  Repeated x-value
summands (e.g. `2P` for one x-orbit) need multiplicity partitions; the
symmetrized system deliberately excludes them (a control below shows this).
For random factor bases the repeated-x fraction is `O(m^2/B)` and vanishes at
the asymptotic index-calculus parameters, but it is not negligible in toys.

## Exactness checks

T101 (`p=101,a=59,b=6,n=107`), random `B`-orbit factor bases, reachable target
`T` from a random distinct `m`-subset/witness.  For every row:
the witness elementary-symmetric tuple satisfies both the symmetrized Semaev
equation and all remainder equations; symmetrized F4 `qdim` equals the brute
count of distinct `m`-subsets of `S` satisfying `S_{m+1}=0`:

| m | B | sym F4 qdim | brute distinct subsets |
|---:|---:|---:|---:|
| 2 | 2,3,4 | 1,1,2 | 1,1,2 |
| 3 | 3,4,5 | 1,2,2 | 1,2,2 |

The direct system's `qdim` counts ordered x-tuples (and repetitions):
e.g. `m=3,B=5`: direct `qdim=12 = 6*2` ordered permutations of the two
unordered distinct solutions; `m=3,B=4`: direct `qdim=13 = 6*2 + 1` (one
repeated-x solution); sym `qdim=2`.

Controls (`m=3,B=3`, S=`[82,30,71]`):

- `T=5` reachable only by a repeated-x signed sum: sym `unit=True, qdim=None`
  (correctly excludes it); direct `unit=False, qdim=1` (finds it).
- `T=0` unreachable even allowing repetitions: both sym and direct
  `unit=True, qdim=None`.

So the symmetrized system is exact for distinct-x relations and not a complete
multiset solver.

## F4 size/time comparison (T101, SymPy/sparse F4, time_limit 15 s)

| m | B | sym basis / rows / maxcols / time | direct basis / rows / maxcols / time | qdim sym / dir |
|---:|---:|---|---|---:|
| 2 | 2 | 3 / 2 / 6 / 0.001 s | 5 / 12 / 9 / 0.002 s | 1 / 2 |
| 2 | 3 | 5 / 12 / 8 / 0.001 s | 9 / 28 / 14 / 0.002 s | 1 / 2 |
| 2 | 4 | 6 / 16 / 12 / 0.001 s | 11 / 36 / 19 / 0.004 s | 2 / 4 |
| 3 | 3 | 4 / 2 / 35 / 0.001 s | 25 / 132 / 119 / 0.113 s | 1 / 6 |
| 3 | 4 | 9 / 30 / 34 / 0.003 s | 54 / 286 / 171 / 0.622 s | 2 / 13 |
| 3 | 5 | 20 / 82 / 35 / 0.011 s | 116 / 666 / 290 / ~4.1 s | 2 / 12 |

(Timings drift between runs with machine load; discrete fields/sizes are stable.)
At `m=3,B=5` symmetrization cuts `max_cols` `290 -> 35` (~8.3x), rows
`666 -> 82` (~8.1x), and solve time `~4.1 s -> 0.011 s` (~370x) on this toy.
The symmetrized Semaev polynomial itself is much smaller: `S4` has 125 terms
in `x1,x2,x3`, 35 terms in `e1,e2,e3` (34 for some T); `S3` 9 -> 6.

## Why this is not an n^(1/3) route

- For fixed `m`, on the **distinct-x solution set** symmetrization reduces the
  ordered-tuple count to unordered-subsets by at most `m!` (`m=3`: factor 6;
  constant for fixed `m`, 720 at `m=6`).  Against the direct baseline, which
  also includes repeated-x tuples, the total `qdim` ratio can exceed `m!`:
  at `m=3,B=4`, direct/sym `qdim = 13/2 = 6.5` (extra reduction from excluding
  repeated-x solutions).  Either way this is not an exponent change in `B`/`p`.
- The remainder equations have degree `B-m+1` (not `B/m`): measured max total
  degrees for `m=3`: `B=3 -> 1`, `B=4 -> 2`, `B=5 -> 3`, `B=8 -> 6`,
  `B=12 -> 10`, `B=16 -> 14`, `B=20 -> 18`.  Thus the degree reduction is
  additive (`-m+1`), negligible at large `B`.
- Worse, the remainder equations become **dense in the `e` variables**.  For
  `m=3`, observed sample/upper term counts per remainder equation (these are
  sample-dependent, not universal bounds) are `2` at `B=3`, `5–7` at `B=5`,
  `14–24` at `B=8`, `47–72` at `B=12`, with max terms `159` at `B=16` and
  `295` at `B=20`.  These grow roughly **cubically** in `B` for `m=3`
  (`(20/12)^3≈4.6`, observed `295/72≈4.1`), consistent with worst-case dense
  support `O(B^m)` in the `m` `e`-variables for general `m`.  The original
  constraints `L_S(x_i)=0` have only `B+1` terms each in one variable.
  Symmetrization trades sparse univariate factor-base constraints for dense
  mixed-degree remainder constraints; large-`B` scaling is untested and the
  dense remainder growth may favor the direct sparse system.
- The F4 comparison is **not solution-set matched**: sym F4 solves unordered
  distinct subsets while direct F4 solves ordered tuples including repeats.
  The quoted `8x`/`380x` gains combine representation/degree effects with
  ordering removal (`≤m!`) and repeated-x exclusion; no matched distinct-only
  direct baseline was run.  The toy win is a finite-size effect, not evidence
  for an asymptotic speedup.
- `m=4` (`S5`, direct polynomial ~5,193 terms) was not assembled/symmetrized
  in this toy (`semaev_expr` raises for `m=4`; the former unused branch was
  removed); `symmetrize` remainder is asserted zero for every m=2,3 row.  The
  literature reports symmetrized classical summation polynomial term counts
  `5, 36, 940, ...` for increasing order, but the factor-base divisibility
  constraints remain dense remainders; the `m=4` S5 claim was not independently
  built/verified here.
- No relation collection / linear algebra / full DLP pipeline is run here; this
  is a local bounded-decomposition solver toy.  Full index-calculus accounting
  still requires `B` relations and `B^2` LA at `B=n^{1/6}`, far above the
  `n^{1/3}` target unless a genuinely new sub-`B^3` single-target solver
  exists.

## Accounting / limitations

- Costs counted: SymPy symmetrization build (0.05–0.25 s first call due to
  caching/import; <0.03 s after), remainder construction `O(B^2)` toy schoolbook,
  sparse F4 basis/rows/columns and solve time; all F4 runs completed within
  limit (no timeouts).  Linear algebra inside F4 is field arithmetic over
  `F_101`; memory is F4 matrix/basis sizes shown.
- Factor base random x-orbits (no special curve), target reachable from a
  random distinct subset for timing rows; controls use the same `S`.
- No preprocessing reuse, no multiple-target batching, no large-prime
  variation.  Symmetrization is a known technique (Joux–Vitse), here tested
  with a prime-field distinct-x `g|L_S` encoding; it is a **positive toy
  algebraic representation refinement** (constant-factor: solution count,
  term count, F4 size/time at small `B`), not a practical sub-rho or
  `O(n^{1/3})` algorithm.

**Verdict:** symmetrized Semaev + remainder constraints is exact for distinct-x
decomposition and substantially reduces F4 size/time at `m=3, B<=5`, but the
asymptotic degree/solution reduction is constant/additive and dense remainder
constraints may worsen large-`B` scaling.  No `n^{1/3}` or sub-rho result;
practical non-Bernstein prime-field ECDLP remains open.
