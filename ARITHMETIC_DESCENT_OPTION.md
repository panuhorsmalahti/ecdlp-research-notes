# Arithmetic descent with bounded branching: toy diagnostic, cost model, and stopping verdict

**Verdict: negative; stopped by the Priority-3 stopping rule.** On eight public ordinary prime-order toy curves (`T101,T211,T1009,T2003,T3001,T4001,T8009,T16001`, `n=107..16193`), I built the full directed move graph for four public moves with exactly tracked affine scalar effects (`+G,-G,2P,-P`), and evaluated 13 publicly computable integer-arithmetic heights from the requested families (Euclidean length, continued-fraction quotients and proper-convergent size, gcd statistics, distances to simple integer sets, binary run structure). No height produced a useful directed descent to the designated known-scalar terminal set `T={[t]G:0<=t<8}`. The strongest mild candidate anomaly (`euc_len_xy`, a small constant-factor excess of reachable starts) still has success probability `s=O(1/n)` and expected work `E/s ~ 0.23 n`, which is **worse than `sqrt(n)`** and far from `n^(1/3)`. The planted positive control `h(v)=dist(v,T)` is detected cleanly and recovers and verifies every scalar on every curve. **No ECDLP speedup and no `O(n^(1/3))` claim are made; the full graph is a diagnostic device only.**

**Files:** `arithmetic_descent_toy.py`, `arithmetic_descent_output.txt` (rerun exit `0` in ~28-32 s, all assertions pass), `ARITHMETIC_DESCENT_OPTION.md` (this file). No existing files were modified.

## 1. Graph, scalar effects, heights, terminals, search

- **Vertices:** all `n` points `P=[k]G`, `k in Z_n`, including `O`.
- **Directed local moves (out-degree `r=4`):** `P -> P+G`, `P-G`, `[2]P`, `-P`, i.e. scalar maps `k -> k+1`, `k-1`, `2k`, `-k (mod n)`. Each is public and bijective. Scalar effects are tracked as an affine map `k_cur = a*k_start + b (mod n)`; along a move `(m,c)` it updates to `(m*a, m*b+c)`. Point-level move identities were checked against the index maps on all vertices for `n<=4001` and a deterministic sample for larger curves (42,816 checks, all pass).
- **Terminal set:** `T={[t]G:0<=t<8}` (`L=8`), known discrete logs; membership is `O(1)` with an `L`-entry public table.
- **Heights:** 13 public integer functions of the canonical representatives `x,y in [0,p-1]` (and `h(O)=0`): `euc_len` (Euclidean divisions for `(p,x)`), `euc_len_xy` (`(max(x,y),min(x,y))`), `cf_max_quot` (max partial quotient of `p/x`), `conv_bits` (bit length of largest proper convergent denominator of `p/x`), `gcd_xy`, `gcd_x_pm1`, `gcd_xpy_pm1`, `dist_sq` (`x` to nearest square), `dist_pow2` (`x` to `{0,1,2,4,8,...}`), `sdist_mod16` (signed residue distance to a multiple of 16), `bit_runs`, `max_one_run`, `popcount`. Ties are not descent edges; all values are public integer arithmetic, no scalar involved.
- **Search attempt:** depth-first search following only strict height decreases, neighbours expanded in fixed public move order, stopping at `T`, with affine scalar tracking. Reaching `[t]G` gives `k_start = a^{-1}(t-b) mod n`; for target `Q=[k]G` and public retry offset `rho` (start `Q+[rho]G`), recover `k+rho` and subtract `rho`; verify `[k]G=Q`. Search choices use only height comparisons and `T` membership; the scalar effect is used only for final reconstruction/verification. Work cap `DFS_CAP=512`; it was never reached (`0/104` height-curve tests and `0` planted runs).
- **Diagnostic metrics:** strict-descending edge fraction `descE`; local-minimum count/fraction `lm`; steepest-descent greedy basins with `T` absorbing (`n_trapped_basins`, `maxTrapBasin%`, greedy trapped fraction `grTrap`); random-descending-walk trap probability `rwTrap`; fraction of vertices with a strictly descending path to `T` and their descending distance; descending-reachable set size `Rmean`; capped descending-path counts `logP`/`TpathLog`; and all-start DFS verified success fraction `s`, mean examined nonterminal vertices per attempt `E`, and `E/s`.
- **Controls:** for each height/curve, 80/80/60/50/40/36/24/14 random reassignments of the **same height multiset** across vertices (80 for T101,T211; 60 T1009; 50 T2003; 40 T3001; 36 T4001; 24 T8009; 14 T16001), preserving ties and graph (`4,992` reassignments total); positive planted height `h_planted(v)=dist(v,T)` = directed graph distance to `T`. Every DFS-successful candidate was checked by independent `ec_mul(k,G)==Q` and (in the all-start simulation) equals the true start scalar.

## 2. Measurements

### 2.1 Graph expansion / distance to terminal set

The move graph alone is strongly connected and expanding; directed distance to `T` grows roughly like `log2 n + O(1)` (BFS from `T` over incoming edges; independent of height, and same for every control):

| curve | n | ceil(log2 n) | mean dist to T | median | max |
|---|---:|---:|---:|---:|---:|
| T101 | 107 | 7 | 3.64 | 4 | 7 |
| T211 | 227 | 8 | 5.24 | 6 | 8 |
| T1009 | 1013 | 10 | 8.31 | 9 | 11 |
| T2003 | 2039 | 11 | 9.71 | 10 | 13 |
| T3001 | 3019 | 12 | 10.44 | 11 | 14 |
| T4001 | 3917 | 12 | 10.93 | 11 | 14 |
| T8009 | 7963 | 13 | 12.31 | 13 | 16 |
| T16001 | 16193 | 14 | 13.69 | 14 | 17 |

This is the central obstruction anticipated in Priority 3: blind/non-descent reachability to `T` is `O(log n)` moves, but a descending walk must hit a prescribed small set in an expanding graph; under random reassignment, the number of starts with a descending path to `T` is only about `(1.5..2.2)L ≈ 12..20`, essentially constant in `n`.

### 2.2 Landscape and basins: arithmetic heights are not random, but differ in the anti-descent direction

Across all `13 heights x 8 curves = 104` tests vs same-multiset permutation nulls:

| metric | median z | range z | #z>+2 | #z<-2 |
|---|---:|---:|---:|---:|
| `desc_edge_frac` | -31.0 | -242.7 .. +32.4 | 14 | 81 |
| `lm_frac` (local minima) | +6.41 | -22.0 .. +40.5 | 75 | 8 |
| `reach_T_frac` | -0.72 | -2.63 .. +3.46 | 4 | 2 |
| `greedy_trapped_frac` | -0.08 | -4.31 .. +1.24 | 0 | 11 |
| `randwalk_trap_frac` | +0.22 | -4.72 .. +2.10 | 1 | 8 |
| `r_size_mean` | -12.54 | -67.2 .. +7.6 | 7 | 80 |
| `log2_cntT_mean_all` | -0.77 | -2.61 .. +3.59 | 6 | 2 |
| `max_trapped_basin_frac` | -1.66 | -3.95 .. +2.43 | 1 | 36 |

(Many large `|z|` values at large `n` reflect tiny null standard deviations, not large effect sizes; interpret with the raw values below.)

- **Strict descent is rarer than random:** e.g. at `n=16193`, `euc_len` has `descE=0.3257` vs null `0.4347`; `dist_pow2` `0.3747` vs `0.5000`; `cf_max_quot` `0.3650` vs `0.4878`. Only `gcd_xy`/`gcd_xpy_pm1` are near or slightly above null. Arithmetic coordinate neighbours have correlated heights/plateaus, so ~81/104 tests have fewer strict descending edges; the directed landscape is tilted **against** descent, not toward a goal.
- **Local minima and basins:** `lm_frac` is typically larger than null (75/104 z>+2), e.g. at `n=16193`: `euc_len` 31.38% vs 26.02%, `cf_max_quot` 27.05% vs 21.86%, `dist_pow2` 25.17% vs 19.99%; `gcd_xy` is plateau-dominated (~60.8% vs 61.0%, tied). Observed steepest-descent largest basin share ranges `0.03%..8.41%` (mean 1.46%) vs null mean 1.97%; largest trapped basin is the same (no terminal-dominated basin). Planted control instead has exactly `L=8` local minima and no trapped basins (`greedyTrap=rwTrap=0`).
- **Trapped fractions:** observed greedy trapped fraction ranges `0.8598` (T101 `euc_len_xy`) to `0.9994`; random-walk trap `0.8277..0.9995`; at `n>=1013` both are `>=0.987` for every height/curve, matching random-null levels (median z `-0.08` / `+0.22`). Reaching `T` by greedy descent is essentially just starting in `T`; nonterminal starts are trapped in unrelated local minima at rate `~1 - O(L/n)`.
- **Surviving paths are not exponential:** descending-reachable sets are **smaller** than random on 80/104 tests (`Rmean` observed 2.39..5.15 vs null 2.46..7.28; e.g. at `n=16193`, `euc_len` 3.36 vs 4.66, `dist_pow2` 4.68 vs 7.28; `gcd_xy` 2.93 vs 2.87 neutral). Median `log2(#descending paths)` is `0..1` (`logP`, path count capped at `1e18`); `TpathLog` (mean `log2(cntT+1)` over starts) ranges `0.00..0.32` vs null `0.00..0.21`, averaging 0.029 vs 0.036. There is no exponential surviving-path growth; every DFS run finished far below the 512-vertex cap (`0` cap hits).

### 2.3 Terminal reach and the only mild anomaly (`euc_len_xy`)

Observed `reach_T_count` (number of starts with a strictly descending path to `T`) over all 104 tests ranges `9..34` for `L=8`; null mean range is `12.1..21.8`, also roughly constant `~2L`. Only `4/104` tests had `z>+2`, and `2/104` had `z<-2`.

The strongest single family is `euc_len_xy` (all 8 curves shown; null = same-multiset permutation mean; `E/s` from all-start DFS):

| curve | n | reach count obs | null count | ratio | z | DFS s% | E (vertices) | E/s | null E/s (one-draw / proxy) | sqrt(n) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 | 107 | 28 | 14.7 | 1.91 | +3.46 | 26.17 | 3.13 | 12.0 | 32.9 / 26.8 | 10.34 |
| T211 | 227 | 13 | 15.7 | 0.83 | -0.85 | 5.73 | 4.18 | 72.9 | 61.9 / 57.9 | 15.07 |
| T1009 | 1013 | 19 | 15.8 | 1.20 | +0.84 | 1.88 | 4.39 | 234.1 | 316.6 / 281.6 | 31.83 |
| T2003 | 2039 | 21 | 15.8 | 1.33 | +1.46 | 1.03 | 4.58 | 445.1 | 569.9 / 583.5 | 45.16 |
| T3001 | 3019 | 19 | 17.3 | 1.10 | +0.40 | 0.63 | 4.54 | 721.6 | 819.1 / 796.7 | 54.95 |
| T4001 | 3917 | 25 | 16.4 | 1.52 | +2.95 | 0.64 | 4.61 | 721.7 | 1140.8 / 1088.3 | 62.59 |
| T8009 | 7963 | 18 | 15.9 | 1.13 | +0.52 | 0.23 | 4.69 | 2073.1 | 3293.3 / 2315.8 | 89.24 |
| T16001 | 16193 | 21 | 14.9 | 1.41 | +2.45 | 0.13 | 4.67 | 3604.8 | 5831.1 / 5123.0 | 127.25 |

`euc_len_xy` has a mild, non-uniform constant-factor reach excess (median `z=+1.15`, 3/8 curves `z>+2`), but its reach count stays `13..28 = O(L)` rather than growing with `n`; `s = count/n` decays like `1/n` (`0.13%` at `n=16193`), and `E/s ≈ 0.23 n` (12, 73, 234, 445, 722, 722, 2073, 3605). The largest observed reach count among **all** 104 tests is `34` (`cf_max_quot`, `T16001`, `4.25L`, `z=+1.65`), with `s=0.21%`, `E=4.33`, `E/s=2061.8`; at `n=16193` the full height range of `E/s` is `2061.8..6495.2` vs `sqrt(n)=127.25` (16-51x worse). Even the most favorable height at the largest toys is therefore linear-work, and the anomaly does not survive as a power of `n`.

Examples at `n=16193` (observed / null mean / z):
`euc_len`: reach count 13 vs 16.2, `s=0.08%`, `E/s=4187`; `cf_max_quot`: 31 vs 19.9, `s=0.21%`, `E/s=2062`; `dist_sq`: 14 vs 19.6, `s=0.09%`, `E/s=5222`; `bit_runs`: 16 vs 16.3, `s=0.10%`, `E/s=3258`; `popcount`: 10 vs 17.4, `s=0.06%`, `E/s=5265`. At `n=16193`, greedy trapped fraction is `0.9988..0.9995` for every arithmetic height.

### 2.4 Search work and planted positive control

- **Arithmetic heights:** `E` (mean examined nonterminal vertices per attempt) is `2.3..4.9`; success fraction `s` is just `reach_T_count/n`, so `E/s` grows from `12..34` at `n=107` to `2062..6495` at `n=16193` (all `0` cap hits; all DFS successes verified). Number of attempts needed is `1/s ≈ 480..1600` at `n=16193`, each examining `~3-5` vertices (`~4` height evaluations per expanded vertex plus scalar tracking). This is worse than BSGS/rho `sqrt(n)` and has the wrong `n`-scaling.
- **Positive planted control `h(v)=dist(v,T)`** (run on every curve, all starts): `lm_count=L` exactly, descending edge fraction follows shortest-path gradient, `reachT=100%`, `greedyTrap=rwTrap=0`, `DFS s=100%`, and **every scalar recovered and verified** (`107/107, 227/227, 1013/1013, 2039/2039, 3019/3019, 3917/3917, 7963/7963, 16193/16193`; `34,478/34,478` total). `E=E/s=3.64, 5.24, 8.31, 9.71, 10.44, 10.93, 12.31, 13.69` (matching the `O(log n)` directed distance to `T`), far below `sqrt(n)`. This confirms the diagnostic would have detected a genuine reproducible descent; the arithmetic negative is not detector failure or an empty terminal set.

## 3. Cost model, memory, stopping rule

Let `b=ceil(log2 n)`, `r=4` local moves, `D` = cost of evaluating one height (integer arithmetic on `O(b)`-bit canonical coordinates; `D=polylog(n)` word/bit operations; e.g. Euclidean/gcd `O(b)` divisions). Let one attempt start from `Q+[rho]G` with public random `rho`, expand strictly descending moves, and let `V` be the expected number of examined vertices per attempt, `s` the success probability per attempt. Each examined vertex costs at most `r` neighbour height evaluations `rD` (plus `O(1)` modular scalar-effect updates); a successful path ends with one `O(b)` scalar multiplication to verify. Repeating independent offsets until success gives

```
T = T_construction + O~( V * r * D / s )
```

with `V <= n` worst-case; measured arithmetic `V=E≈3-5`, `s≈(1.5..4)L/n`, so `V/s ≈ 0.23 n..0.4 n` (e.g. `euc_len_xy` `E/s≈0.23n`), i.e. `O~(n)` vertex expansions, **not** sub-`sqrt(n)` and not `n^(1/3)`. In the deployment cost, `T_construction` is only public setup: terminal table `{[t]G:t<L}` (`O(L)` additions), move constants, and height evaluator setup (`O~(L+b+D)`); no `n`-size table is used by the search. For this diagnostic script only, offline construction of the full orbit/graph and exact reachability bitsets costs `O(n r D)` time / `O(n r)` memory plus `O(n^2/word)` bits transiently for reach sets; these are diagnostic devices and are disallowed in a sublinear algorithm.

**Memory:** a search attempt uses `O(V)` memory for the visited set/stack (worst-case `O(n)` vertices, `O(n)` height/point storage if cached; no full graph needed, heights can be evaluated on demand). A depth-first implementation without a visited set uses only `O(r*depth)` stack (`depth<=n` worst-case) but repeats work on convergent descending paths; here path counts are tiny (`logP` median `0..1`) so repeated work is not the obstruction, but worst-case path multiplicity can grow exponentially in general. The diagnostic full-graph arrays/bitsets are not part of the claimed search memory.

**Stopping-rule application (all items met):**
1. *Graph expansion*: blind directed distance to `T` is `O(log n)` (mean 3.64→13.69, max 7→17); descending paths to `T` occur only for `O(L)` starts, consistent with expansion/random terminal statistics, not hierarchical localization.
2. *Random-height stats*: no height yields terminal reach growing with `n`; median reach `z=-0.72`, only 4/104 tests `z>+2`, max count `34=4.25L`. The lone mild constant-factor signal (`euc_len_xy`) has `s~1/n`, `E/s≈0.23n`, so it cannot support an exponent gain. (Landscape statistics do differ from random — fewer strict descents, more local minima, smaller descending sets — but in the direction that **hinders** descent, due to local height correlations/ties, not because of useful gradient structure.)
3. *Exponential surviving paths*: descending-reachable sizes are smaller than null (`Rmean` 2.39..5.15 vs 2.46..7.28), median path count is `log2` 0..1 (`TpathLog` ≈0.03 mean), DFS never hits cap 512; no explosion.
4. *Progress requires scalar/graph*: search uses only public heights and `T` membership; scalar affine effect is tracked solely for final reconstruction; successes equal `reach_T_count` exactly and all recovered scalars verify by independent `[k]G=Q`. No step uses the unknown scalar or a precomputed full graph.
5. *Positive control*: planted distance height is detected with `s=1`, `0` traps, `L` local minima, and all `34,478` scalars verified; the diagnostic has power to detect real descent.

**Proved vs empirical vs open:** exact for the stated finite graphs/heights are the move-identity checks (`42,816`), reachability/path-count consistency assertions, DFS-success/reach-count equality (all 104 tests, `0` cap hits), planted-control invariants, and all verified recoveries; the cost identity `T=T_construction+O~(V r D/s)` is elementary. The comparisons to random same-multiset reassignments are empirical on these eight prime-order toys and this pre-registered 13-height family (`104` tests, `4,992` null reassignments); a mild constant-factor `euc_len_xy` reach excess is observed but does not scale. Not claimed: lower bounds against arbitrary adaptive/scalar-dependent or other coordinate encodings, other move sets/terminal sizes, or larger curves; only the tested public integer-height descent family. Reopen only if a height yields `reach_T` fraction growing as a genuine power of `n` (or `E/s` below `sqrt(n)` with verified recovery), not a constant-factor count excess or a full-graph/scalar-assisted path.
