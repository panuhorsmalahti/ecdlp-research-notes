# Interval-pairing option for elliptic translations: toy study (Priority 3)

**Verdict:** **negative for all tested natural public orderings.** On
`T101`, `T211`, `T1009`, the translation permutation `T_G(P)=P+G` has
monotone-run count `r/n` in `[0.9813, 1.0000]` (mean `0.9941`) for seven
natural/public coordinate, bit-interleaved, slope, and recursive affine-line
orderings. This matches uniform random `n`-cycle controls within
`|z| < 1.8`, is nowhere near a succinct representation, and is in sharp
contrast to the scalar-orbit ordering (`r=2`, inadmissible because it enumerates
the orbit/interpolates the DLP). The scalar-orbit and planted interval-exchange
positive controls verify the run/pairing measurement and the edge-deletion
component-size reduction. No `O(n^(1/3))` claim is made; the stopping rule is
triggered.

Artifacts:

- `interval_pairing_toy.py` — deterministic executable script.
- `interval_pairing_output.txt` — captured output (including exact command,
  fixtures, counts, timings, controls).
- `INTERVAL_PAIRING_OPTION.md` — this analysis.

---

## 1. Formalization

### 1.1 Ordering, induced permutation, and monotone runs

Let `E/F_p` be an ordinary elliptic curve with prime order
`n = #E(F_p) = ord(G)`, and let `O` be the identity. A public ordering of
`E(F_p)` is a bijection

```text
rank : E(F_p) -> {0, ..., n-1},      select = rank^{-1}.
```

Write `P_i = select(i)` for `i = 0, ..., n-1`. The translation
`T_G(P) = P + G` induces the permutation

```text
pi(i) = rank(T_G(select(i))) = rank(P_i + G).
```

Since `G != O` and `n` is prime, `pi` is a single `n`-cycle with no fixed
points.

Define the difference sequence

```text
d_i = pi(i+1) - pi(i),    i = 0, ..., n-2,
A   = #{ i : |d_i| = 1 },
r   = n - A.
```

**Maximum monotone runs.** A *monotone run* is a maximal contiguous index
interval `[a,b]` on which `pi` is affine with slope `+1` or `-1`:
`pi(x+1) - pi(x) = sigma` for all `x in [a,b-1]`, where `sigma in {+1,-1}`.
A run of length one is a singleton and may be assigned either orientation by
convention.

**Lemma 1 (run count = `n - A`).** Because `pi` is injective, two consecutive
adjacencies cannot change sign: if `d_i = +1` and `d_{i+1} = -1`, then
`pi(i+2) = pi(i)`, contradicting injectivity (and symmetrically for `-1,+1`).
Thus the graph on positions `{0,...,n-1}` with edges `{i,i+1}` for `i in Adj`
is a disjoint union of paths whose connected components are exactly the
maximal monotone runs. A forest of paths has
`#components = #vertices - #edges = n - A`. Hence `r = n - A` (equivalently,
`r = 1 + #breakpoints`, where a breakpoint is an index where the adjacent
difference is not the current run orientation; consecutive `+1`/`-1` sign
changes cannot occur). For `T_G` and odd prime `n > 2`, `r >= 2` because the
only permutations with `A = n-1` are the identity and reversal, neither of
which is an `n`-cycle.

### 1.2 Arbitrary interval pairings and counting

An **interval pairing description** of `pi` with `s` pairs is a list

```text
(I_j, J_j, f_j),   j = 1, ..., s,
```

where the `I_j` are pairwise disjoint integer intervals partitioning
`[0,n-1]`, the `J_j` likewise partition `[0,n-1]`, `|I_j| = |J_j|`, and
`f_j : I_j -> J_j` is affine with slope `sigma_j in {+1,-1}`:

```text
f_j(x) = c_j + sigma_j (x - a_j)     if I_j = [a_j, b_j].
```

Orientation `+1` preserves order within the pair; orientation `-1` reverses
order within the pair. The union of the `f_j` must equal `pi`. The
representation uses `O(s log n)` bits (four endpoints/orientation per pair).

*Clarification on counting.* Pairings are required to be affine
(order-preserving or order-reversing) partial bijections, as in interval-pairing
/ interval-exchange representations used by Agol–Hass–Thurston. If a "pair"
were allowed to be an arbitrary non-monotone bijection between two intervals,
one pair could encode an arbitrary permutation and the pair count would be
meaningless without an additional description of the internal map.

**Lemma 2 (minimal number of pairs = `r`).** Every affine pair of length `L`
contributes `L-1` consecutive adjacencies `|pi(i+1)-pi(i)| = 1`, all with the
same orientation, inside that pair's domain interval. Therefore a pair cannot
cross a breakpoint and is contained in one maximal monotone run. Conversely,
each maximal run `[a,b]` gives one pair
`(a, b, pi(a), sigma)` (with `sigma = +1` by convention for a singleton).
Hence the minimum possible pair count is exactly `r = n - A`, attained by the
maximal-run decomposition. In this paper `r` always denotes this minimal
maximal-run count; splitting a run into more pairs gives `s > r`.

### 1.3 Deleting two edges: DLP as a component-size problem

Let `Q = [k]G` with `0 < k < n`. The translation `T_G` generates the directed
cycle

```text
O = [0]G -> [1]G -> [2]G -> ... -> [n-1]G -> O.
```

Delete the two directed edges leaving `O` and `Q`:

```text
O -> G,        Q -> Q + G = [k+1]G.
```

**Lemma 3 (two paths; component of `Q` has size `k`).** After deleting those
two edges, the underlying undirected graph has exactly two connected
components, each a path:

```text
P_Q : G -> 2G -> ... -> Q = kG,          |V(P_Q)| = k,
P_O : (k+1)G -> ... -> (n-1)G -> O,      |V(P_O)| = n - k.
```

Indeed the edge entering `Q` from `(k-1)G` remains (it leaves `(k-1)G`, not
`O` or `Q`), and the edge entering `O` from `(n-1)G` remains. The deleted edge
`Q -> (k+1)G` separates the two paths, and `O -> G` separates the other ends.
Thus the connected component containing the marked vertex `Q` has exactly `k`
vertices. Recovering `k` is exactly recovering the DLP.

Given a pairing description of `pi` in `rank` coordinates, deleting these two
edges is a compact operation. Let `o = rank(O)`, `q = rank(Q)`,
`g = rank(G) = pi(o)`, and `q' = rank(Q+G) = pi(q)`. To delete the edge
leaving a domain point `z` (i.e. `z -> pi(z)`), locate the pair containing `z`
and split it at `z`: for `(a,b,c,sigma)`, replace it by the nonempty pieces

```text
(a, z-1, c, sigma)          and          (z+1, b, pi(z)+sigma, sigma)
```

and discard the edge at `z` itself. Each deletion increases the pair count by
at most `1` (by `0` or `-1` at an endpoint/singleton), so the two deletions
produce `s' <= r + 2` pairs and leave the two paths as the undirected pairing
graph. Only four special ranks (`rank(O)`, `rank(Q)`, `rank(G)`,
`rank(Q+G)`) and two interval splits are needed beyond the pairing
description. In particular, a full sorted point table is not part of the
reduction itself; it is used only as an inadmissible diagnostic in the toys.

### 1.4 Downstream AHT/interval-exchange orbit algorithm: executable vs oracle

Agol, Hass and Thurston (arXiv:math/0205057) give polynomial-time orbit /
component-size counting for finite collections of interval pairings with
integer endpoints and orientations `+/-1`, without iterating over the lengths
of the intervals. Their algorithm (the "flip"/interval-refinement method,
with weighted extensions) takes as input `r` interval pairings whose endpoints
are integers `< n` (so `O(b)` bits each, `b = ceil(log2 n)`), and computes
orbit sizes / connected component sizes in time polynomial in `r` and `b`
(denoted here `P(r,b)`), independent of `n`; memory is polynomial in `r,b`.
Requirements on our side are:

1. a genuinely succinct pairing list of size `r` with endpoint values
   bounded by `n` (encoded in `O(r b)` bits), not an expanded edge list;
2. the four special ranks above (or an equivalent way to locate `O, Q, G,
   Q+G` in the ordering) to perform the two edge splits;
3. a component/orbit query at `Q` returning the vertex count/weight of its
   component (unit vertex weights here). A weighted/component-labelled variant
   is what returns the weight of the marked component; if only global orbit
   counts are available, one needs the marked component label/weight extension.

**Executable in this study vs cited oracle.** The script executes exact
arithmetic on the toys: orbit construction, all orderings, induced
permutations, initial `r` measurement, pairing construction, pair splitting,
and explicit BFS component sizes (for `n <= 1013`). It does **not** implement
or execute the AHT algorithm; AHT is treated as a cited downstream oracle with
cost `P(r,b)`. The small-`n` BFS is only a validation of the pairing/deletion
logic, not an efficient orbit algorithm. Likewise, non-tabulated rank/select
is not implemented because the natural orderings do not supply it.

---

## 2. Toy experiment

### 2.1 Fixtures and orderings

Public fixtures (same curves as the workspace toy suite), with orbit lengths
and targets independently checked by the script:

| fixture | `p` | `a` | `b` | `n` | `G` | fixture `Q` | `k` with `Q=[k]G` |
|---|---:|---:|---:|---:|---|---|---:|
| T101 | 101 | 59 | 6 | 107 | (78, 4) | (28, 28) | 37 |
| T211 | 211 | 166 | 158 | 227 | (155, 121) | (79, 79) | 73 |
| T1009 | 1009 | 1 | 14 | 1013 | (0, 425) | (779, 357) | 701 |

Checked in script: all points on curve, `[j]G` distinct for `j<n`, `[n]G=O`,
and fixture `Q=[k]G`. The curve discriminant is nonzero in all three cases.

Tested orderings (all use the complete sorted point set **only as a
diagnostic**, explicitly not an admissible algorithm):

1. `scalar_orbit_control`: order by scalar exponent `j` in `[j]G` (requires
   orbit enumeration / secret scalar order; positive control).
2. `lex_affine_xy`: `(x,y)` lexicographic, `O` last.
3. `lex_affine_yx`: `(y,x)` lexicographic, `O` last.
4. `lex_projective_xyz`: lexicographic on homogeneous representatives
   `(x,y,1)` for finite points and `(0,1,0)` for `O`.
5. `lex_projective_zyx`: lexicographic on `(Z,Y,X)`.
6. `morton_xy`: interleave the binary digits of `x` and `y` (`MSB`-first
   Morton/Z-order), `O` last.
7. `slope_external_offcurve`: order finite affine points by
   `(y-v)/(x-u) mod p` from the public off-curve point `(u,v)` found
   deterministically as the first off-curve point (here `(0,0)` for all three
   fixtures); vertical points (`x=u`) tie-broken after finite slopes by
   `y,x`; `O` last.
8. `recursive_affine_lines`: depth `ceil(log2 n)` (`7, 8, 10` for the three
   fixtures) of public deterministic affine lines
   `y - m_j x - c_j = 0 mod p`; each point gets the sign-side bits of all
   lines (residue vs. `(p-1)/2`), ordered lexicographically by the bit
   signature (recursive line-cell partition), then by `(x,y)` within a cell.
   Nonempty cells/max leaf size: T101 `71/4`, T211 `153/4`, T1009 `638/5`.

Generator changes were tested with `G' = 2G` and `G' = 5G` (shifts `2, 5` in
the group orbit) for every ordering and fixture. Target variations were tested
explicitly through the deletion/component check; note that `pi` itself depends
only on `G` and the ordering, not on `Q`, so target variations do not change
`r` and only affect the marked vertex/edge and component size.

### 2.2 Measured run counts

Shift `G` (`d=1`), one run count `r` per fixture/ordering (the output also
lists `r` for `2G` and `5G`):

| ordering | T101 `r` (`n=107`) | T211 `r` (`n=227`) | T1009 `r` (`n=1013`) |
|---|---:|---:|---:|
| `scalar_orbit_control` | 2 | 2 | 2 |
| `lex_affine_xy` | 107 | 226 | 1011 |
| `lex_affine_yx` | 107 | 224 | 1010 |
| `lex_projective_xyz` | 107 | 226 | 1011 |
| `lex_projective_zyx` | 107 | 224 | 1010 |
| `morton_xy` | 105 | 227 | 1010 |
| `slope_external_offcurve` | 106 | 223 | 1011 |
| `recursive_affine_lines` | 105 | 225 | 1013 |

Across all `3 x 7 = 21` natural/public fixture-ordering pairs (shift `G`):

- `r/n` range `[0.9813, 1.0000]`, mean `0.9941`;
- `n/r` range `[1.000, 1.019]`;
- all `r` values are very close to `n`, with `A = n-r` only `0..4`;
- for generator shifts `2G`, `5G`, every natural ordering remains in the same
  near-`n` regime (e.g. T211 `morton_xy`: `r(2G)=220`, `r(5G)=223`, vs
  random-cycle mean `225.1`; T101 `lex_affine_yx`: `102..107`; all other rows
  in output). Generator changes do not create low-run structure.

### 2.3 Random controls and comparison

For each fixture, 40 seeded uniform random permutations and 40 seeded uniform
random `n`-cycles were generated (`SEED=20261215`). The run count was measured
identically:

| fixture | uniform random perm `r` mean `+/-` sd | random `n`-cycle `r` mean `+/-` sd | theory random-perm `E[r]` |
|---|---:|---:|---:|
| T101 | `105.275 +/- 1.245` | `105.125 +/- 1.418` | `105.019` |
| T211 | `225.275 +/- 1.162` | `225.100 +/- 1.319` | `225.009` |
| T1009 | `1011.275 +/- 1.658` | `1010.825 +/- 1.222` | `1011.002` |

The natural orderings do **not** beat the random-`n`-cycle baseline: their
`z`-scores relative to the random-cycle mean/sd are all within
`[-1.59, 1.78]` (output lists `z_cyc` for every row). This is the expected
random-like behavior: a random permutation has `E[r] = n - 2 + 2/n` (because
`E[A] = 2(n-1)/n`), and a uniform random `n`-cycle has the same scale. The
scalar-orbit control is far separated (`r=2`), showing the measurement is
sensitive to a genuinely compressible ordering.

### 2.4 Positive controls and deletion/component validation

**(a) Scalar ordering (inadmissible positive control).** For all fixtures,
the scalar ordering gives `r=2` with pairs

```text
[0, n-2] -> [1, n-1] orientation +1,     [n-1, n-1] -> [0, 0] orientation +1.
```

Deleting edges at `O` and `Q` and running exact BFS gave component sizes
`size(Q)=k`, `size(O)=n-k` for fixture `k` and target variations `1, n-1,
floor(0.381 n), floor(0.271 n)` on all three fixtures (all PASS).

**(b) Planted arbitrary interval exchanges.** For `n=107`, random
`r_target`-block affine interval pairings (random block lengths, random
codomain block order, random `+/-` orientation per block) were retried
deterministically until a single `n`-cycle with measured run count equal to
`r_target` was obtained:

| planted `r_target` | measured `r` | attempts | single cycle | pairs | `+` runs | `-` runs |
|---:|---:|---:|---|---:|---:|---:|
| 2 | 2 | 5 | True | 2 | 2 | 0 |
| 3 | 3 | 49 | True | 3 | 3 | 0 |
| 4 | 4 | 15 | True | 4 | 3 | 0 |
| 5 | 5 | 131 | True | 5 | 3 | 2 |
| 6 | 6 | 198 | True | 6 | 4 | 0 |
| 8 | 8 | 378 | True | 8 | 5 | 3 |
| 12 | 12 | 17 | True | 12 | 6 | 5 |
| 16 | 16 | 179 | True | 16 | 9 | 7 |

Detailed `r=5` mixed-orientation control (pairing description):

```text
[  0, 10] -> [ 96,106] orientation -1 (length 11)
[ 11, 21] -> [ 16, 26] orientation +1 (length 11)
[ 22, 37] -> [  0, 15] orientation +1 (length 16)
[ 38, 95] -> [ 27, 84] orientation +1 (length 58)
[ 96,106] -> [ 85, 95] orientation -1 (length 11)
```

Here `O` is vertex `0` and `Q` is chosen as `pi^k(O)`. Deleting edges leaving
`O` and `Q` and expanding the modified pairings for exact BFS gave:

| `k` | `Q` | pairs before | pairs after | `size(Q)` | `size(O)` | pass |
|---:|---:|---:|---:|---:|---:|---|
| 1 | 106 | 5 | 5 | 1 | 106 | PASS |
| 17 | 5 | 5 | 6 | 17 | 90 | PASS |
| 28 | 1 | 5 | 5 | 28 | 79 | PASS |
| 40 | 72 | 5 | 6 | 40 | 67 | PASS |
| 106 | 22 | 5 | 5 | 106 | 1 | PASS |

This validates both the orientation `-1` handling and the claim
`r' <= r+2` after deleting the two marked edges, and that the marked
component size equals `k` for small `r`.

**(c) Natural-order pairing description validation.** For the natural
`lex_affine_xy` ordering on each fixture, the script builds the maximal-run
pairing description (e.g. T101 `r=107`), deletes the two marked edges, and
checks component sizes for `k in {1, 2, floor(0.381n), floor(0.271n), fixture
k, n-1}`. Every check passes (`size(Q)=k`, `size(O)=n-k`) and the post-deletion
pair count is at most `r+2` (e.g. T101 `107 -> 105` because the two deleted
points happen to be singleton pairs; T211 `226 -> 224`; T1009 `1011 -> 1009`).
This confirms the algorithmic logic is correct even for a natural ordering;
the failure there is purely that `r` is linear in `n` (and the ordering/rank
data are not admissibly succinct), not that the reduction is wrong.

---

## 3. Rank/select cost accounting

The diagnostic script materializes one sorted/indexed point table per fixture
and ordering (a dict `point -> index`). That is **not admissible**: it costs
`Theta(n)` memory and at least `Omega(n log n)` key/group work to build. The
following table records the actual key/rank-select situation for the tested
families:

| ordering family | key evaluation / `C_order` description | rank/select without materialized table | admissible? |
|---|---|---|---|
| `scalar_orbit_control` | orbit enumeration `Theta(n)` group ops; uses secret scalar/interpolation | table `O(1)`; without table = DLP | no (enumerates orbit) |
| affine/projective lex | key `O(1)` comparisons; full diagnostic sort `O(n log n)`, `O(n)` memory | counting curve points in coordinate prefix/box; naive `O(p)` sweep, no `O(polylog)` exact method supplied | no |
| Morton bit-interleaved | `O(log p)` bit ops per key; full sort `O(n log n)`, `O(n)` memory | counting curve points in Morton prefix rectangles; no simple formula | no |
| slope from external off-curve point | `O(log p)` field ops incl. one inversion per point; full sort `O(n log n)`, `O(n)` memory | counting curve points in a slope wedge/lines through `R0`; hard line/character point-count | no |
| recursive affine lines | `O(log n)` field ops per key (`ceil(log2 n)` lines); full sort `O(n log n)`, `O(n)` memory | counting curve points in line-arrangement cells; no simple formula | no |

Measured diagnostic sort/index times on the toys are in
`interval_pairing_output.txt` (roughly `0.09–1.8 ms` per fixture/ordering at
`n<=1013`; wall-clock only, not an asymptotic claim). Even ignoring those
costs, none of the natural orderings supplies a sublinear `rank`/`select`
algorithm for arbitrary `P`; the diagnostic dict is a full sorted table. Four
special ranks (`O, Q, G, Q+G`) would still be needed for the two edge splits.
This is an additional independent failure beyond `r = Theta(n)`.

---

## 4. Full cost accounting and stopping rule

For an ordering and generator, let:

- `C_order` = cost to specify the ordering plus build its rank/select
  structure (once per curve/ordering if reusable);
- `C_runs` = cost to construct the `r`-pair interval description (finding all
  maximal runs/adjacencies);
- `P(r,b)` = downstream interval-pairing orbit/component algorithm cost on the
  modified pairing list (`b = ceil(log2 n)`), with `r` pairs before the two
  splits and `s' <= r+2` after;
- `b` = `ceil(log2 n)` bits per endpoint; memory in bits/words includes the
  complete pairing representation and all orbit data.

Then for one target `Q` (construction reusable across targets on the same
curve/`G`):

```text
T_total = C_order + C_runs + P(r,b) + O~(1)
        + O(log n) verification of k,
M       = M_order + O(r b) + M_AHT(r,b).
```

Here `O~(1)` includes the four special ranks, two pair splits, and reading
off the component containing `Q`; the final `kG=Q` check costs `O(log n)`
group operations. If `P(r,b) = O~(r^c)`, the target `n^{1/3+o(1)}` requires

```text
r <= n^{1/(3c) + o(1)},
```

and also `C_order + C_runs <= n^{1/3+o(1)}`. If an AHT-style implementation
has `c >= 1` (it must at least read `r` pair endpoints, so `P` is at least
linear in `r` to receive/process the description), then even `c=1` requires
`r <= n^{1/3+o(1)}`; for `c=2` one needs `r <= n^{1/6+o(1)}`.

**Application to the toys.**

- `scalar_orbit_control`: `r=2` and downstream works, but `C_order` and
  `C_runs` require enumerating the orbit/interpolating the unknown scalar; this
  is the circular obstruction, not a solution.
- Natural/public orderings: `r/n in [0.9813,1.0000]` across T101/T211/T1009
  and generator shifts `1,2,5`; `r = Theta(n)`. Then even the unavoidable
  `Omega(r)` part of `P(r,b)` is `Omega(n)`, which is vastly above
  `n^{1/3+o(1)}` (for T1009, `n=1013`, `n^(1/3) ~= 10.04`, while `r >= 1010`).
  In addition, `C_order` would need an inadmissible `Theta(n)` sorted table or
  an unavailable exact point-counting rank/select, and `C_runs` needs
  `Theta(n)` adjacency/rank queries to discover the linear number of runs.
- Random controls match the natural orderings within `|z|<1.8`; planted
  interval exchanges confirm that small `r` is measurable and that the
  downstream reduction works when `r` is actually small.

**Stopping rule (from Priority 3) triggered:**

1. `r = Theta(n)` and random-control scaling (no natural ordering compression);
2. no admissible sublinear/polylog rank/select construction supplied; full
   sorted point tables are diagnostic only;
3. constructing a pairing description from the natural ordering would require
   the full sorted point table / `O(n)` orbit data (and the only low-`r`
   ordering tested, scalar order, requires orbit enumeration);
4. although the deletion/component-weight reduction is valid and validated on
   planted controls, with `r=Theta(n)` it cannot meet the target budget.

**No `O(n^(1/3))` claim.** This is a negative finite-toy diagnostic plus
controls and a formalization of the reduction. It does not prove that no
unknown ordering or symbolic pairing representation exists; it does show that
all tested natural coordinate/bit/slope/recursive-line orderings on these
ordinary prime-order toys behave like random permutations (`r ~ n`) and fail
all four stopping criteria.

---

## 5. Reproducibility

From `workspace`, run:

```text
python interval_pairing_toy.py > interval_pairing_output.txt
```

The script is seeded with `SEED=20261215`, uses fixtures `T101`, `T211`,
`T1009` as listed in Section 2.1, tests generator shifts `(1, 2, 5)`,
`40` random-permutation and `40` random-`n`-cycle controls per fixture, and
planted interval exchanges at `r_target = 2,3,4,5,6,8,12,16`. Measured
wall-clock runtime inside the script was about `0.12 s` (well under 2 min);
the captured output file includes the exact command line, Python/platform
line, counts, controls, and the runtime footer. All counts are deterministic
(seeded RNG); only the reported wall-clock timing column varies with the
machine.

## Audit note (`INTERVAL_PAIRING_AUDIT.md`, negative/stopped stands for tested orderings)

Numeric results reproduce exactly and all fixtures/8x3x3 ordering-shift values,
random controls, planted attempts, detailed r5 pairs, BFS checks independently
verified. Corrections needed:
1. Lemma3 boundary proof slip: "edge entering Q/edge entering O remains" false
   at k=1/k=n-1; paths need endpoint qualifications; component-size result true.
2. Missing Priority3 requested control: simultaneous orderings of P->-P and
   P->G-P absent from ORDER_NAMES/option/output; verdict scope narrower. A
   follow-up tests this family.
3. Stopping-rule overclaim: fourth criterion "no method for recovering marked
   component weight" is satisfied by weighted AHT and not triggered; wording
   "fail all four stopping criteria"/item4 must be reworded.
4. Mislabeled sort_ms: script times build_order then discards; printed sort_ms
   times permutation/run measurement over three shifts, contrary to option.
5. Slope ordering under-specified: finite equal-slope ties exist (20/40/162
   classes); tie-break (x,y) matters (alternate (y,x) changes r T211/T1009);
   recursive-line O placement/line formulas not stated.
6. Minor: scalar "secret scalar/interpolation" wording inaccurate (public
   Theta(n) orbit enumeration already yields DLP lookup); planted +/-runs omit
   singleton runs; r=Theta(n) extrapolated from3 sizes; shifted r not
   "unchanged" (T211 Morton 2G=220 ~-3.9 sd); no test reaches r+2 split bound
   (max r+1); UTF-16LE BOM. No O(n^(1/3)) claim.
