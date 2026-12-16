# C11-26: Sparse-query crossover for binary circle/norm-fiber transforms

**Date:** 16 Dec 2026
**Task:** `CODEX_NEXT_IDEAS_11.md` C11-26 (lines ~1756-1808); follow-up to C10-E11 (`C10_BINARY_SOLVE_VERIFY_OPTION.md`, `c10_binary_solve_verify_toy.py`, `c10_binary_solve_verify_output.txt`).

**Deliverables (new only; no existing file modified):**

- `C11_SPARSE_CIRCLE_OPTION.md` (this report)
- `c11_sparse_circle_toy.py`
- `c11_sparse_circle_output.txt`

**Reproduction (from `workspace`):**

```text
python c11_sparse_circle_toy.py > c11_sparse_circle_output.txt
```

Recorded run: **internal runtime 0.177 s** in saved `c11_sparse_circle_output.txt` (the final runtime line varies), exit code 0, Python 3 stdlib only, deterministic seed `20261216`, both script and output ASCII. Script is entirely self-contained: measured reference counters are embedded as data; no temporary/reference package is needed at runtime.

**Claim discipline:** exact finite-field checks use toy fields `q = 4, 8, 16` and odd composite `D = 45`; measured schedules use the official reference implementation's tiny geometric regression instances (`q = 16`, six curves/moduli, batch widths 1, 2, 4). Synthetic cost tables at `q = 32..256` are parameter arithmetic, not timing or cryptographic-scale experiments. Mathematical validity of the transform is already in the paper (`fast.tex` `sec:walsh`); this report tests **access/cost practicality**. No `O(n^(1/3))`, ECDLP, or practical-runtime claim is made.

---

## 0. Verdict

| Question | Result |
|---|---|
| Is the additive/WHT norm-fiber identity valid? | **Yes, already in the paper** (`fast.tex` lines 218-254, `eq:action`: additive convolution on `k2`, binary WHT tensor power, `rho p_b(y)` for zero radius, trace lines separate). Re-verified exactly on 4,336 norm entries and 1,274 pruned-WHT outputs at `q=4,8,16` mod 45, plus tangent/trace/boundary checks; all PASS. |
| Is there a runnable reference adaptive solver to instrument? | **Yes.** `kzoacn-binary-v1.3/experiments/binary-dlog/reference/adaptive.py`, `circles.py`, `action.py`, exercised by `tests/check_adaptive.py`. It was instrumented externally; results are embedded as **MEASURED** data in `c11_sparse_circle_toy.py`. |
| Does the adaptive solver request dense/all-row batches? | **No in the measured runs.** Per fixed input-vector content state, max request is **877 rows / 817 descriptors / 721 norm circles / max `K_r = 63`** (`q=16`), at most **2.82 full grid equivalents**. Witness scans use at most 3 grids and request rows sequentially until the first nonzero residual; 38,807 of 39,167 row evaluations return zero. |
| Break-even at `q=16`? | Per radius: `K_r* = 128` (adds only), `160` (adds+mult), `227` (fully charged, marginal shared forward). Full all-radii: `Q* = 2048` (adds only), `2560` (adds+mult), `3572` (fully charged steady kernels), `5801` fresh setup; all-norm total is 3840 rows. Measured `K_r <= 63` and `Q_norm <= 721`; **0 measured states reach either threshold under any metric.** |
| Which hybrid wins on measured schedules? | Direct descriptor-cached row accumulation (`1.000`); grouped centers saves only `0.5%` (duplicate-circle cache 0.7% extra); partial transforms choose **0 transforms** in all 254 nonzero states; full cached WHT is **18.19x** and full fresh-kernel WHT **28.13x** more expensive in fully charged units. |
| Where could full WHT still help? | Only dense/nonadaptive/precomputable phases: all-row action at `q>=32` (fresh weighted `0.94x` at `q=32`, `0.60x` at `q=64`, steady all-row `0.96x` at `q=16` amortized over columns), batched columns (`C* = 7.38` at `q=16`, `0.70` at `q=32`, `0.28` at `q=64` for all-norm rows), and the paper's `fast.tex` two-stage nonadaptive elimination. A final dense small-projection scan could cross over only if it accumulates roughly **>=14-23 grids per fixed vector at `q=16`** (`>=17-28` at `q=32`, `>=20-33` at `q=64`); measured reference states have `<=2.82` grids/vector. |
| Stopping rule | **Triggered for the adaptive branch.** Stop implementing a full-transform circle engine in the adaptive witness/per-query solver; retain direct sparse row accumulation, optional duplicate-descriptor/center grouping, and reserve WHT for dense nonadaptive/batched phases. |

---

## 1. Access schedule: paper vs official reference implementation

### 1.1 What the paper specifies

- **`fast.tex` `sec:walsh` lines 218-254 (`eq:action`)**: for the original homogeneous system `H` with scalar symmetries identified, apply `H` to one vector in `\tilde O(q^3 lambda_D)`. Every nonzero radius `h` uses the additive convolution `y |-> sum_x [N(x-y)=h] p_b(x)`; binary character matrix is a tensor power of `[[1,1],[1,-1]]`; square is `q^2 I`, invertible for odd `D`; per radius `O(q^2 log q)` ops; zero radius is `rho p_b(y)`; trace lines `q(q+1)` tabulated by `O(q^3)` incidences; sort answers by center/radius or line and join to plane descriptions; scalar/fiber/tangent terms are lookups. Used explicitly in the nonadaptive second stage of the deterministic elimination (`fast.tex` lines 286-334: `H_{J_i} Y` column-by-column for a selected row submatrix `J_i`).
- **`adaptive.tex` `sec:witness`/`sec:batches` lines 43-146**: fix `D|L`, form `V_z = G_z^{M/D}`; test `V_w^{beta_z} = V_z^{beta_w}` for all `z`; on failure at `z`, the three grids `z,w,z_0` contain a violated row. Select batches of `p <= q` columns via rank tests on `pi Z`; each leaf column is tested in the multiplicative group, and a failure gives at most three witness grids. Only selected grids/rows are applied; one grid costs `\tilde O(c log D)` by `mixed.tex` `lem:mixed` (selected-row products, not WHT). Final small-projection phase imposes grids of `s'<p` pivot indices plus anchor `z_0` and applies them via ordinary column elimination.
- **`dual.tex` `lem:dual`/`D_1`**: common matrix `D_1 = rho^4(D_0 P + I - P)` for all grids, so residual belongs to one small integer kernel; it does not turn the adaptive access into an all-row scan.
- **`protocol` details in reference**: `action.py` implements the paper's WHT batch operator for the explicit single-grid plane/fiber system (`_Observations` groups forms by radius, builds indicator WHT kernels, computes `spectrum * kernel`, inverse WHT, reads requested rows; tangent closed form `(q+1)p(x)`, trace lines direct tabulation). `adaptive.py` is the runnable reference for adaptive selection; it uses `SecantData` grid rows, **not** `action.py`'s full plane list.

### 1.2 Measured reference schedule (`reference/adaptive.py` + `circles.py`, `q=16`)

Source instrumentation (external; no reference file edited) wrapped `SecantData.matrix`, `SecantData.equations`, `Grid.circle`, `adaptive.evaluate`, `adaptive.clear`, and the `Counter` passed to `adaptive_tables`, logging every tagged row evaluation, column content hash, column update and grid materialization. Runs: all six `tests/check_adaptive.py::geometric()` cases `(d,m) = (8,257), (10,41), (12,241), (16,257*65537), (20,41*61681), (24,4043309297)` at batch widths `p=1,2,4`, fresh `SecantData` per run = **18 runs**.

Exact schedule rules (confirmed by source and logs):

1. **Grid materialization:** `SecantData.matrix(label)` (`adaptive.py` lines 44-66) takes a grid label `label` (index into `indices = sorted(r in twice, r!=0, sign-fixed)`, an actual grid parameter `r`). On first request it computes `h^2 = (q+1)^2` rows:
   - `minus[i] = pair_i - r`, `plus[j] = pair_j + r` for `pairs = system.div2[z]` of size `h=q+1` (`z` is the single grid's shift `b`), then rows `i*h+j` for `u in minus`, `v in plus` call `grid.circle(u+v)`; each circle gives a plane form `(e,t,f)` and roots.
   - Boundary corrections subtract `h-1` at columns `labels[t]` for `t in T1` on rows with fixed `i=pos[t+r]` or `j=pos[t-r]` (`2h-1` row corrections per `t`).
   - The row is stored as a sparse integer dict `{point_index: coeff}` plus a scalar coordinate `-psi[row]` added in `equations`; **all rows of the grid are materialized and cached in `SecantData._grid[label]` forever** (never invalidated by modulus changes/splits).
2. **Descriptor structure (measured):** for the `q=16`, four-grid family: `4 * 289 = 1156` materialized row occurrences, `1048` unique descriptors; occurrences `N=1024, L=68, T=64`; unique `N=920, L=64, T=64`; descriptor multiplicity histogram `{1: 940, 2: 108}` (108 duplicate circle descriptors); `15` nonzero norm radii, `246` distinct norm centers. Per grid: **256 norm circles + 16 tangent rows + 17 trace lines = 289 = (q+1)^2** (measured split).
3. **Adaptive batch flow (`_select`, lines 137-200):**
   - `choose` picks up to `p` columns using scalar projection rows only (no circle rows).
   - For each selected column `j`: clear `x=cols[j]` against previous pivot rows (`clear` evaluates each pivot row on `x`); compute `beta=projected(x)` (scalar projection, no circle rows); run multiplicative test `check(beta)` (`counts["group_tests"] += 1`). On failure `(w,z)`, scan grids in order `dict.fromkeys([w,z,0])`; for each `label`, `data.equations(keys[label])` materializes grid if needed, then `next(r for r in grids(label) if evaluate(r,x,m))` evaluates rows **sequentially in row order until the first nonzero residual**. A candidate can satisfy a whole grid, so entire grids are scanned with zero result before moving to the next label.
   - After each found row, normalize and clear existing pairs; after all `p` pivots in a batch, assert `evaluate(row,z,m)==0` for every pair row on every column, then apply `cols = [clear(x,row,y,m) for x in cols]` for each pair and `counts["batches"] += 1`.
   - **Small projection (lines 161-169):** when rank `<p`, impose grids of `[0]+kept` pivot labels; for each row of each selected grid, `_restrict(cols,row,m)` evaluates the row on columns until the first nonzero column, normalizes it, and clears all other columns. Zero rows leave `cols` unchanged (no update); nonzero rows remove/replace one column and update all others.
4. **Input vector updates / cache invalidation:**
   - Every nonzero `clear(x,row,y,m)` replaces a column list by a new vector `x - d*y mod m` (`d != 0`). Any transform of the point vector for that column is invalidated. Content-keyed caching remains valid only if the exact vector content recurs; slot caching loses it on every update.
   - `V_z = G_z^{M/D}` cache (`adaptive.py` lines 241-249) is keyed by current modulus `m`; changed modulus recomputes `V_z`.
   - Integer grid rows in `_grid` are **independent of the column and modulus** and are never invalidated; only the point-vector transform depends on updates.

### 1.3 Measured schedule table (all 18 runs)

Columns: `d,b,mod | grids | materialized rows, unique descs | row-eval calls, distinct (grid,row), distinct descs | duplicate eval requests beyond first | nonzero vector-content states | updates, updates-from-evaluated | max contiguous distinct rows before count/update/materialize | max distinct rows in one content state `Q` | max `K_r` in state | batches, group_tests, witness_grids, final_grids`.

```text
 d  b  mod        grids mats  uniq  calls distRows distDesc dupReq nzStates upd updE maxRun maxQ maxKr bat grp wit fin
 8  1  257          4   1156  1048   1244      598      572     27      13    8    8    289  588    44   4   5   8   0
 8  2  257          4   1156  1048   3564      877      817   1768      13    8    8    289  589    44   2   5   6   2
 8  4  257          4   1156  1048   2936     1156     1048      6       9    4    4    279  877    58   0   1   0   4
10  1  41           3    867   825    921      586      568     16      10    6    6    289  586    46   3   4   6   0
10  2  41           3    867   825    628      586      568     13       8    5    5    289  586    46   1   4   5   0
10  4  41           3    867   825   1762      867      825      4       7    3    3    281  586    43   0   1   0   3
12  1  241          0      0     0      0        0        0      0       0    0    0      0    0     0   0   1   0   0
12  2  241          2    578   568    892      578      568      5       8    4    4    283  295    23   0   1   0   2
12  4  241          2    578   568    892      578      568      5       8    4    4    283  295    23   0   1   0   2
16  1  16843009     4   1156  1048   2511      598      572     66      31   20   20    289  588    44   9  11  17   0
16  2  16843009     4   1156  1048   4249      877      817   1798      31   21   21    289  588    44   4  11  13   2
16  4  16843009     4   1156  1048   5878     1156     1048     17      20    9    9    279  877    63   0   2   0   8
20  1  2528921      3    867   825   1842      586      568     32      20   12   12    289  586    46   6   8  12   0
20  2  2528921      3    867   825   1256      586      568     26      16   10   10    289  586    46   2   8  10   0
20  4  2528921      3    867   825   3524      867      825      8      14    6    6    281  586    42   0   2   0   6
24  1  4043309297   0      0     0      0        0        0      0       0    0    0      0    0     0   0   4   0   0
24  2  4043309297   2    578   568   3534      578      568     10      23   10   10    283  295    24   0   4   0   8
24  4  4043309297   2    578   568   3534      578      568     10      23   10   10    283  295    24   0   4   0   8
```

Aggregate over measured runs:

- 16 of 18 runs request at least one circle row; 2 runs (`d=12,b=1`, `d=24,b=1`) make **zero** circle-row requests (early multiplicative test pass; no grid materialized). Eight runs have `batches=0` and go straight to `final_grids` (`small>0`: rank is already `<p`; some have multiple initial branches).
- Materialized grid rows = **14,450**; unique descriptors = **13,510**. Tagged row-eval calls = **39,167**; distinct `(grid,row)` = **11,652**; distinct requested descriptors = **11,068**; duplicate requests beyond first with same `(modulus, vector content, grid, row)` = **3,811**.
- **38,807 of 39,167** row evaluations return residual zero (nonzero only **360**). Rows are requested not where residuals are dense but sequentially until a rare nonzero.
- Evaluated nonzero vector-content states = **254** (total including zero-vector states = 266); nonzero column updates `clear` with `d!=0` = **140**; updates from previously evaluated content = **140**, updates to later-evaluated content = **136**.
- Counter totals over all 18 runs: `batches=31`, `group_tests=77`, `witness_grids=77`, `final_grids=45`, `pivots=44`, `early=15`, `small=18`, `pruned=12`, `initial_branches=33` (counters are summed across runs and branches; `early` includes early successful leaves).
- Worst single fixed-vector content state (`d=8,b=4`): calls=878, distinct rows=**877**, distinct descriptors=**817**, norm circles=**721**, tangents=48, trace lines=48, norm radii=15, state max `K_r=58`, distinct norm centers=236, centers with `>=2` norm circles=222 (485 repeated-center extra circles), duplicate-descriptor extra rows=60. `K_r` vector: `[58,56,56,55,55,54,54,52,48,48,46,44,38,30,27]`. Global max `K_r` over all measured states = **63** (`3.94 q`, run `d=16,b=4`).
- **Collectible batches before next adaptive query/update (measured):**
  - Configured batch widths `p=1,2,4`; completed batches **31**, group tests **77**, witness-grid scans **77**, pivots **44**, final grids **45**. Each pivot inside a batch is preceded by its own multiplicative test and adaptive witness scan; a failure names at most 3 grids `(w,z,anchor 0)`. Batch selection (`choose`) produces up to `p` columns without circle-row queries; circle-row requests begin only inside witness scans or the final phase.
  - Max distinct row evaluations in one contiguous run on one vector content (interrupted by any count/adaptive-test/update/materialize event) = **289** (= one full grid); interrupted only by update/materialize = **300**.
  - Max distinct rows on one fixed vector-content state = **877** rows / 817 descriptors / 721 norm circles (final small-projection phase where many rows vanish on the current column space, so the vector content stays unchanged).
  - Witness-scan fixed-vector maximum = **588** rows / 566 descriptors (3 grids; two grids exhausted with all-zero residuals before the nonzero row). Typical pivot/witness states request 1-14 rows; most states are tiny.
  - Updates invalidating a point-vector transform = **140** column clears; distinct evaluated nonzero content states = **254** (a content-keyed transform would be computed once per state; a slot-keyed cache would lose it on each update). Integer grid-row cache in `_grid`: **0 invalidations**.

---

## 2. Cost model (all terms charged)

Weights (declared, explicit; results also reported for restricted weights):

```text
full_charged:  adds=1, mults=2, reads=0.5, writes=0.5, index_maps=0.5,
               batch_collect=0.5, small_ops=0.5, desc_norms=2, sort_ops=0.25
arith:         adds=1, mults=2
adds_only:     adds=1
```

Charged components:

1. **Direct raw circle/line sum:** `q` modular adds; `q+1` point-vector reads; `q+1` fiber-index/root-index reads or on-the-fly small-field fiber generation (charged at the same `0.5` per index; no `O(q^4)` root-list setup forced on direct). Trace line: `q` adds over `q` finite + infinity terms, `q+1` reads + index maps. Tangent `r=0`: closed form `(q+1) p(a)` (`1` read + `1` mult; no WHT); infinity tangent: `(q+1)p(infty)` (`1` read + `1` mult).
2. **Row post-processing (both direct and transform outputs):** grid row `h * raw` (`h=q+1`; `1` mult), boundary corrections at up to 4 entries (`b` mults/adds/reads/index maps; measured average non-`h` entries per N/L row = **2.18** for `d=8`, **1.72** for `d=10`, max 4; tangent rows have 0), scalar `-psi*x[label]` (`1` mult/add/read/index map), write result. Measured dict support sizes: `1` for tangent, `17=q+1` for norm/trace (boundary modifications do not add keys).
3. **Descriptor normalization:** plane form `(e,t,f)` to `(center,radius)` or trace line `(slope,shift)`: charged once per distinct requested descriptor (`desc_norms=2` proxy; one field division/norm/square-root class of small-field work). Trace-line direction lists/tables charged via index maps; tangent center lookup O(1).
4. **Basis conversion / index maps:** reference integer encoding of `k2` makes field addition **XOR**, so the natural power-basis ordering is already the WHT XOR ordering: basis conversion **0**; if one instead orders characters by the absolute trace pairing, an `N`-element permutation is charged (optional, would only worsen WHT). Grid plane descriptions to normalized center/radius require the descriptor step above; boundary/scalar indices charged per access; output center indices charged 1 map each.
5. **WHT transform setup (kernel side):** per radius, build indicator vector (`N` norm-table scans/small ops + `N` writes) and forward WHT (`N log2 N` adds + `2N log2 N` reads/writes; `kernel_setup_cost`). Cached once per radius per run if reused over vectors (memory `N` ring elements/radius = `(q-1)N = O(q^3)` words for all radii, or streamed one radius at a time at the cost of redoing setup); fresh variants charge setup per radius per vector or per state.
6. **Per input vector, forward WHT of `p`:** load `N` values, `N log2 N` adds, `2N log2 N` memory transfers, multiply by `N^{-1}` (`N` mults, `N` reads/writes).
7. **Per transformed radius:** pointwise product `N` mults + `2N` reads + `N` writes; inverse WHT (full: `N log2 N` adds + `2N log2 N` reads/writes; pruned: exact dependency-cone additions/reads/writes, verified equal to full on all tested targets); output extraction `K_r` reads; target collection `2K_r` reads/writes (batch collection charged); index maps `K_r`.
8. **Exceptional rows:** singular `r=0` tangent rows use closed form `(q+1)p(a)` (never WHT; in the reference grid rows they are scaled to `h*p(a)` with the same cost); infinity tangent `(q+1)p(infty)`; trace affine lines `Tr(t x)=f` (`q(q+1)` lines, `q` finite + infinity) are **not** norm fibers and stay direct/tabulated `O(q)` per queried line; row RHS/fiber/theta terms are separate lookups in the paper, charged for the full-action comparison (`4` reads/adds per row + small `q^2` theta prep).
9. **Invalidation/recomputation:** measured cost computed per distinct vector-content state; 254 nonzero states across 18 runs; each state pays fresh forward transform even under content-addressable caching. Slot caching would additionally lose transforms on 140 updates. Kernel setup is independent of the vector and reusable until radius/run ends.
10. **Full action join/sort:** for the paper-style all-row operator, `R = q^3 + q^2 + q + 1` outputs are sorted/joined to plane descriptions: charged `R*ceil(log2 R)` comparison ops (`sort_ops` weight 0.25) + `2R` reads + `R` writes. Sparse requested-row transformations skip the global sort but pay target collection per radius.

---

## 3. Fully charged costs on measured schedules (`q=16`)

Aggregate over the 16 runs with at least one circle-row request (ratios to `direct_desc`):

| Hybrid | Weighted cost | Ratio | adds | mults | reads | writes |
|---|---:|---:|---:|---:|---:|---:|
| direct literal (each call) | 1,581,293 | 1.007 | 612,715 | 133,038 | 1,229,952 | 34,390 |
| direct descriptor-cached | 1,570,644 | 1.000 | 598,484 | 134,444 | 1,197,828 | 34,164 |
| grouped repeated centers | 1,563,500 | 0.995 | 598,484 | 134,444 | 1,169,250 | 34,164 |
| partial transforms (choose per radius) | 1,570,644 | 1.000 | 598,484 | 134,444 | 1,197,828 | 34,164 |
| full all-radii WHT, kernels cached | 28,564,024 | **18.186** | 8,551,844 | 1,125,676 | 18,132,065 | 16,942,452 |
| full all-radii WHT, fresh kernels | 44,185,144 | **28.132** | 15,494,564 | 1,125,676 | 25,942,625 | 24,753,012 |

- Per-run `full_cached/direct_desc` ratios range **8.32x-37.07x**; fresh-kernel **12.42x-58.64x**. Worst sparse states (586-588 rows) still have ratios 23x-37x cached because full WHT runs all 15 radii on every vector content.
- **Partial transforms chose 0 radii in 0 states** (all 254 nonzero content states): for every state and every radius, direct raw sum (`K_r` rows) beats both full and pruned inverse WHT. Consequently partial cost equals direct descriptor cost.
- Grouped centers saves only **0.5%** weighted (2 reads saved per extra circle sharing a center; additions unchanged because fibers for different radii at the same center are disjoint). Duplicate-circle caching (descriptor cache vs literal) saves **0.7%** weighted (22 duplicate rows etc. in large states; literal direct is almost identical).
- Zero-vector states contribute 0 if recognized; they are excluded (one zero state per run in several runs; their row queries are trivial).

**Usable-batch / break-even audit at `q=16`** (measured max `Q_norm=721`, max `K_r=63`):

| Metric | `K_r*` marginal / standalone / fresh | `Q*` steady (fraction of all norm rows) | `Q*` fresh | States meeting `Q*` or `K_r*` | Fraction of measured direct work |
|---|---:|---:|---:|---:|---:|
| adds_only | 128 / 256 / 384 | 2048 (53.3%) | 3968 (103.3%) | **0** | 0.000000 |
| arith (`adds+2*mult`) | 160 / 320 / 448 | 2560 (66.7%) | 4480 (116.7%) | **0** | 0.000000 |
| full_charged | 227.1 / 392.3 / 540.9 | 3572 (93.0%) | 5801 (151.1%) | **0** | 0.000000 |

Even under **adds only**, the worst measured radius count `K_r=63` is half the marginal per-radius threshold `128`, and `Q_norm=721` is ~35% of `Q*=2048`. Under fully charged weights, `Q*_steady=3572` is 93% of all norm circles; fresh setup `Q*_fresh=5801` exceeds the entire 3840-row norm universe at `q=16`.

---

## 4. Break-even formulas and tables

Let `N=q^2`, `m=log2 q`, `log2 N = 2m`. Direct raw norm row: `q` adds + `2(q+1)` reads (per-row post-processing is identical on both sides and cancels). One full inverse radius: pointwise `N` mults, `N log2 N` adds, `2N log2 N` read/write transfers, output `K_r` reads + `K_r` index maps + `2K_r` batch collection. Forward `p` WHT: `N log2 N` adds + `N` mults + memory. Kernel setup per radius: `N` small ops + `N log2 N` adds + memory. Pruned inverse adds (exact, `K` a power of two `<=N/2`): `N(1+log2 K)-K` additions, plus the `N` pointwise mults; it reduces only the constant, not the `K << q log q` verdict.

- **Per-radius threshold `K_r*`**: solve `direct(K) = fixed_radius + slope*K`, where slope is output read/index/batch cost (`2` weight units); variants: **marginal** (shared forward + kernel already paid), **standalone** (+ one forward WHT per vector), **fresh** (+ kernel setup per radius per vector).
- **Full all-radii threshold `Q*`**: `direct(Q) = forward + (q-1)*fixed_radius + slope*Q`; `steady` = kernels cached, `fresh` adds `(q-1)*kernel_setup`. `Q* / [q^2(q-1)]` is fraction of all norm rows; `grids = Q*/q^2` full grid equivalents.

### 4.1 Fully charged thresholds (`full_charged` weights)

| `q` | `N` | direct/row | `K_r*` marg | `K_r*` stand | `K_r*` fresh | `Q*` steady | % norm | `Q*` fresh | % norm | grids steady | grids fresh |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 16 | 9.0 | 35.4 | 62.9 | 85.7 | 134 | 278.6% | 202 | 421.4% | 8.36 | 12.64 |
| 8 | 64 | 17.0 | 91.7 | 160.0 | 219.7 | 710 | 158.6% | 1129 | 251.9% | 11.10 | 17.63 |
| 16 | 256 | 33.0 | 227.1 | 392.3 | 540.9 | 3572 | 93.0% | 5801 | 151.1% | 13.95 | 22.66 |
| 32 | 1024 | 65.0 | 544.5 | 934.6 | 1292.2 | 17270 | 54.4% | 28355 | 89.3% | 16.87 | 27.69 |
| 64 | 4096 | 129.0 | 1274.0 | 2177.0 | 3015.6 | 81162 | 31.5% | 133991 | 51.9% | 19.81 | 32.71 |
| 128 | 16384 | 257.0 | 2923.4 | 4979.5 | 6907.0 | 373330 | 17.9% | 618127 | 29.7% | 22.79 | 37.73 |
| 256 | 65536 | 513.0 | 6604.9 | 11221.9 | 15582.4 | 1688867 | 10.1% | 2800798 | 16.8% | 25.77 | 42.74 |

### 4.2 Restricted metrics (arithmetic only; exact numbers in output)

| `q` | `K_r*` adds_only (marg/stand/fresh) | `Q*` adds_only steady / fresh (% norm) | `K_r*` arith (marg/stand/fresh) | `Q*` arith steady / fresh (% norm) |
|---:|---:|---:|---:|---:|
| 4 | 16 / 32 / 48 | 64 (133%) / 112 (233%) | 24 / 48 / 64 | 96 (200%) / 144 (300%) |
| 8 | 48 / 96 / 144 | 384 (86%) / 720 (161%) | 64 / 128 / 176 | 512 (114%) / 848 (189%) |
| 16 | **128** / 256 / 384 | **2048 (53%)** / 3968 (103%) | **160** / 320 / 448 | **2560 (67%)** / 4480 (117%) |
| 32 | 320 / 640 / 960 | 10240 (32%) / 20160 (63%) | 384 / 768 / 1088 | 12288 (39%) / 22208 (70%) |
| 64 | 768 / 1536 / 2304 | 49152 (19%) / 97536 (38%) | 896 / 1792 / 2560 | 57344 (22%) / 105728 (41%) |
| 128 | 1792 / 3584 / 5376 | 229376 (11%) / 456960 (22%) | 2048 / 4096 / 5888 | 262144 (13%) / 489728 (23%) |
| 256 | 4096 / 8192 / 12288 | 1048576 (6.3%) / 2093056 (12.5%) | 4608 / 9216 / 13312 | 1179648 (7.1%) / 2224128 (13.3%) |

With cached kernels, the asymptotic fraction of all norm rows needed for full all-radii WHT is `Theta((log q)/q)` (steady; `Q* ~ q^2 log q` rows), i.e. `Theta(log q)` grids (`~2 log2 q + const`). Even so, the adaptive witness branch touches at most 3 grids per failure and measured states at most 2.82 grids on one vector: below the threshold for all `q >= 16`.

Pruned inverse WHT exact additions (`q=16, N=256`): `K=1: 255, K=4: 764, K=16: 1264, K=32: 1504, K=64: 1728, K=128: 1920, K=256: 2048`; `q=32, N=1024`: `K=1: 1023, K=4: 3068, K=16: 5104, K=32: 6112, K=64: 7104, K=128: 8064, K=256: 8960` (full `10240`). Even `K=1` costs `N-1` adds + `N` pointwise mults, versus `q` adds direct.

---

## 5. Synthetic natural/adversarial schedules (reconstructed/analytic; fully charged)

All numbers below are from `c11_sparse_circle_toy.py` Part 5; they are **analytic cost-model evaluations**, not new reference runs.

### 5.1 One-row-at-a-time adaptive (Q=1 norm row, fresh input vector per query)

| `q` | direct/query | hybrid partial (chooses direct) | forced radius pruned, C=1 / C=100 | forced full all `q-1` radii, C=1 / C=100 |
|---:|---:|---:|---:|---:|
| 16 | 50 | 50 | 11,266 / 6,702 | 179,859 / 111,413 |
| 32 | 82 | 82 | 53,250 / 30,945 | 1,786,387 / 1,094,986 |
| 64 | 146 | 146 | 382,980 / 277,547 | 17,016,851 / 10,374,678 |

A full/partial transform on a fresh vector queried for one row is **100x-1,200x** more expensive than direct even after amortizing cached kernels. This is the adversarial schedule for transforms.

### 5.2 Witness/dense scan on one FIXED vector: `g` full grids (`g*q^2` norm, `g*q` tangent, `g*(q+1)` trace lines)

| `q` | `Q*_steady` / `K_r*` marginal | `g=1` direct vs full ratio | `g=2` | `g=3` | `g=4` | partial chosen |
|---:|---|---:|---:|---:|---:|---:|
| 16 | 3572 rows (13.95 grids) / 227 | 13.30x | 6.87x | 4.72x | 3.65x | 0 in all |
| 32 | 17270 rows (16.87 grids) / 545 | 20.66x | 10.46x | 7.06x | 5.36x | 0 in all |
| 64 | 81162 rows (19.81 grids) / 1274 | 28.03x | 14.09x | 9.44x | 7.12x | 0 in all |

Measured reference worst fixed-vector state is 877 rows = 2.82 norm-grid equivalents at `q=16`; synthetic `g=3` (867 rows, 768 norm, max `K_r=52`) is directly comparable and still **4.7x** worse with full WHT, partial always direct. To make full WHT beat direct on one fixed vector requires roughly **14-23 grids** at `q=16` (`17-28` at `q=32`, `20-33` at `q=64`) depending on kernel caching. Grouped centers reduces cost by `<0.5%` in all these states.

### 5.3 All norm circles requested per vector; batched columns

| `q` | total norm rows | direct C=1 | full C=1 (fresh) | ratio | direct C=10 | full C=10 | ratio | direct C=100 | full C=100 | ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 3840 | 192,000 | 260,480 | **1.36x** | 1,850,880 | 1,844,480 | 1.00x | 18,439,680 | 17,684,480 | **0.96x** |
| 32 | 31744 | 2,603,008 | 2,452,992 | **0.94x** | 25,458,688 | 17,101,824 | 0.67x | 254,015,488 | 163,590,144 | 0.64x |
| 64 | 258048 | 37,675,008 | 22,435,840 | **0.60x** | 372,105,216 | 154,685,440 | 0.42x | 3,716,407,296 | 1,477,181,440 | 0.40x |

- Fresh single-vector full WHT does **not** win at `q=16` even when requesting every norm circle (`1.36x` worse); it wins all-norm at `q=32` (`0.94x`) and strongly by `q=64` (`0.60x`), matching `Q*_fresh` crossing total norm rows between `q=16` and `q=32` in the adds/arith tables (fully charged fresh fraction is 89% at `q=32`).
- With cached kernels over `C` columns, all-norm full WHT wins at `q=16` only after `C* = 7.38` columns (per-column save 1.05x); `C*=0.70` at `q=32`, `C*=0.28` at `q=64`. These columns are **nonadaptive batches** (same row set applied to many columns), not the adaptive witness path which changes the vector on updates.

### 5.4 Paper-style full all-row action (norm + tangents + all trace lines + RHS + sort/join)

| `q` | rows `R=q^3+q^2+q+1` | direct all-row C=1 | full action C=1 | ratio | full per column C=10 | ratio | sort_ops charged |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 4369 | 173,856 | 252,833 | 1.45x | 182,761 | 1.10x | 56,797 |
| 32 | 33825 | 2,423,608 | 2,377,678 | 0.98x | 1,688,261 | 0.71x | 541,200 |
| 64 | 266305 | 36,104,808 | 21,874,622 | 0.61x | 15,356,950 | 0.43x | 5,059,795 |

This is the nonadaptive all-row regime where the paper's WHT operator applies; it is asymptotically and (at `q>=32` fresh / `q=16` with enough cached-kernel columns) practically favorable, but it is **not** the adaptive witness branch. Trace lines alone have no WHT: one line costs 42/82/162 weighted at `q=16/32/64`; tabulating all `q(q+1)` lines costs 8,840/68,112/534,560, so the per-line-to-all-lines crossover is exactly all lines (no asymptotic saving). Tangent `r=0` and infinity tangents are O(1) closed forms in both models.

---

## 6. Validity vs practicality; stopping judgment

- **Mathematical validity (already in the paper, re-verified):** `C_r(a) = sum_z g_r(z) p(a+z)` on `(k2,+)`; zero radius `g_0(0)=q+1`; trace lines and infinity handled separately. `c11_sparse_circle_toy.py` checks direct vs full WHT on all `q^2(q-1)` norm entries for `q=4,8,16` (4,336 entries, diff 0), pruned inverse WHT (1,274 entries), 336 tangent weighted controls, 364 trace lines (5,008 incidences), 336 point-on-line checks, 60 boundary/scalar post checks, and a 721-norm/106-hybrid check with the measured `K_r` shape. No new transform theorem is claimed.
- **Access practicality (measured):** the official adaptive reference requests sparse rows of up to 3 witness grids and selected final grids, evaluates them sequentially on a single column content, frequently receives zero residuals, and updates column vectors 140 times across 18 runs. Per-state `Q_norm <= 721` and `K_r <= 63` at `q=16`; worst state has 877 rows (2.82 full grid equivalents). All states are far below break-even (`0` qualifying states under adds-only, arithmetic and fully charged metrics).
- **Where the transform belongs:** only where many rows of the same radius share a vector (dense all-row action, `fast.tex` second stage, nonadaptive batched columns, or a final dense small-projection phase with roughly `>= 14-23` grids per fixed vector at `q=16`; thresholds grow slowly with `q` as `~2 log2 q + const` grids). If final small-projection batch width `p` is chosen near `q`, its nonadaptive dense grid scan could cross this threshold; the reference's measured `p<=4` runs did not, and witness scans never do because a failure names at most 3 grids and at most one residue row is needed per pivot.
- **Stopping rule:** **stop full-transform implementation for the adaptive circle-row branch.** Keep direct sparse row accumulation with descriptor-level duplicate caching (small 0.7% win) and optional center grouping (0.5% win); reuse the existing WHT only in dense/precomputable/batched phases already covered by `fast.tex`/`action.py`. Do not add a full-transform engine to the adaptive solver.

**Caveats:** toy exact checks `q<=16`, `D=45`; reference measured schedules `q=16` tiny regression curves (not sufficient parameters for the uniform interpolation bound); cost weights are declared proxies, though the verdict holds already under adds-only; no `O(n^(1/3))`, ECDLP, cryptographic runtime, or practicality claim.
