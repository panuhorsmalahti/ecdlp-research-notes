# C12_POOL_SPARSIFICATION_OPTION.md

**Assignment:** C12-06 (CODEX_NEXT_IDEAS_12.md lines 77-85) — measure whether an overcomplete fixed-color relation pool can be sparsified before solving.
**Date:** 16 December 2026.
**Deliverables (only these three files created; no existing file modified):**
- `C12_POOL_SPARSIFICATION_OPTION.md` (this note)
- `c12_pool_sparsification_toy.py` (deterministic seeded standard-library Python script)
- `c12_pool_sparsification_output.txt` (saved run; script elapsed **21.15 s**, exit 0)

**Scope and non-claims.** No `O(n^(1/3))`, practical-ECDLP, or generic leading-constant improvement is claimed. The direction is a dependency-law / relation-quota study for complete fixed-color zero-sum pools. All unconditional discovery and target-descent scans considered here exceed the one-target budget `N^(1+o(1))` with `N=b^2`; the positive ceiling is strictly **conditional on a fast collector** costing `N^{1+o(1)}` total.

**Evidence labels:** `[PROVED]` analytic proof; `[EXACT]` exact finite-field enumeration/rank/DP; `[TOY]` finite-size exact toy measurement used as evidence, not an asymptotic proof; `[HEURISTIC]` model/estimate; `[UNRESOLVED]` open dependency; `[STOPPED]` excluded claim.

---

## 1. Verdict in brief

1. **Formal model.** Let `G=<G>` have prime order `r`, identified with additive `F_r` for the relation algebra. There are `c=7` independent colors (disjoint lists) of `b` points each; `V=cb` columns; a **zero-sum row** is a `c`-tuple `e=(i_1,...,i_c)` with `sum_j z_{j,i_j}=0 mod r`, where `z` is the true log vector (point `j,i` is `z_{j,i}G`). Its incidence vector `chi_e` has `c` ones (one per color). The pool is **complete**: all `b^c` tuples are tested, so `N=#rows` has mean `b^c/r`; at `c=7`, `b~r^(1/6)` this is `~b`. The incidence matrix `M` is `N x V` over `F_r`. Every row has one 1 per color, so:

   - **color gauges:** `G_c={g: g constant on each color, sum_j g_j=0}` has dimension `c-1` and lies in `ker M`;
   - `rowspace(M)` lies in `H={w: all c color sums equal}`, `dim H=V-c+1`;
   - every actual row also satisfies `chi_e . z=0`, so `rowspace(M) subset H cap z^perp` and `rank(M) <= V-c`; generically `ker M = G_c + span(z)` of dimension `c`.

2. **Target coefficient and span criterion.** Place one public known-log anchor entry per color, `a in H` (0/1 indicator of the anchor entries) with `a.z=1`; this is the public normalization. A target descent tuple `t` has one entry per color summing to `Q`, with `t.z=x=log_G Q`. Then `[PROVED]`
   \[
   t\text{ is supported} \iff t\in W:=\operatorname{rowspace}(M)+\operatorname{span}(a).
   \]
   If `t = y^T M + beta a`, then `beta = t.z = x`; `beta` is the **target coefficient** and is nonzero for `Q!=O`. At `rank(M)=V-c`, `a` is independent of `rowspace(M)` (since `a.z=1` while rows are `z`-orthogonal) and `H=rowspace(M) (+) span(a)`, so **every** c-tuple target is supported (`fraction target in span = 1`). With `d=(V-c)-rank(M)`, `dim W=(V-c+1)-d`; generic nonzero target tuples lie outside `W` with probability `1-r^{-d}` (`[PROVED]`; exact toys `[EXACT]`).

3. **Peeling/core/fill.** Standard 2-core peeling removes columns of degree `<=1` and their incident rows until every remaining column has degree `>=2`. At each degree-1 pivot `(v,e)`, `rank M = 1 + rank(M without row e, col v)`; inductively `rank(M)=#peeled rows + rank(M_core)`, and all row dependencies (left-null vectors) live entirely in the 2-core (`[PROVED]`). Peeling also updates target/anchor vectors by subtracting `w_v * chi_e` (and back-substitution lifts logs in reverse pivot order); fill-in is the number of zero coordinates made nonzero during these updates or dense elimination. Exact toy rank identities and lift checks pass in every selected pool.

4. **Transfer verdict — independent hypergraph prediction transfers asymptotically only after one rank correction and with an anchor; finite toys expose additive trades.**
   - **Gauge-only iid random c-partite rows** have `rowspace subset H`, generic `rank=min(N,V-c+1)`.
   - **Actual complete zero-sum pools** satisfy the additional planted dependency `z in ker M`; generic `rank=min(N,V-c)` (at most one less than the gauge-only prediction at saturation). With the anchor, the target-span threshold is `N>=V-c` for **both** models (`[PROVED]` via peeling/trades below).
   - **Intersecting rows / trades:** a left-null dependency cannot touch a peeled row; inside the 2-core a minimal dependency needs every used column degree `>=2`. Two rows produce only duplicate-row dependence (`prob ~N^2/b^c ~ b/r ->0`). The smallest mixed trade is 4 rows with weights `(1,-1,-1,1)`; its expected count in a complete pool is `O(1)*b^{2c}/r^3`; at `c=7`, `r~b^6/lam` this is `O(b^{-4}) ->0` (`[PROVED]` scaling). **Finite toys `b=3,4,5` have `O(0.1-10)` such trades**, reducing exact rank below `min(N,V-c)` even when `N>=V-c` and forcing target-span fraction to `~0` (`[EXACT]`; e.g. b=4 r=587 pool `N=24, rank=20/21, frac=0.001161`). Matched gauge-only hypergraphs miss these trades and overestimate rank/target support; matched planted-`z*` samples from another zero-sum pool can inherit them at `b=4` (pool 32, sampled 24: rank 18, frac 0.001468), while `b=6` exact rank checks are full in 10/10 seeds. Asymptotically the trade deficit vanishes (`b^{-4}`), while row-count fluctuations are `O(sqrt(b))`, so a constant margin (`lam=8`) handles both.
   - **Consequence:** the independent-hypergraph target-span prediction **does transfer** in the prime-field asymptotic regime with the anchor (threshold `N>=V-c=7b-7`, fraction `->1`), and its rank prediction transfers only after subtracting the one `z`-dimension; it **does not transfer literally at tiny `b`** because of balanced additive trades. Smaller `c` makes this worse: at matched thresholds trades scale as `b^{3-c}`, constant for `c=3` (never vanishing) and `b^{-4}` for `c=7`.

5. **No useful sparsification; constant oversampling is ~7 (or 8 with margin), not "1.2".** The 2-core threshold for random `c`-uniform rows of mean degree `lam=N/b` is `lam_c(c)=min_{x>0} x/(1-e^{-x})^{c-1}` (at `e^x-1=(c-1)x`). For `c=7`, `lam_c=4.0724` and the transition is first-order to a macroscopic core (~68% of rows at threshold; cavity edge/vertex fractions): at `lam=5` `0.941/0.950`, `lam=6` `0.981/0.981`, **`lam=7` `0.9934/0.9924`**, `lam=8` `0.9976/0.9969`. Full rank needs `N>=V-c=cb-c`, i.e. `lam>=7-7/b`. Thus:
   - `lam < ~7`: rank is short by about `(7-lam)b` (plus finite trades); nonzero targets are outside `W` with probability `1-r^{-d} ~ 1`; **STOP (target usually outside span)**. At the nominal baseline `b~r^(1/6)` one has `lam~1`, expected rows only `~b`, deficit `~6b`, target span fraction `~r^{-6b}`.
   - `lam >= ~7`: at threshold the 2-core already retains ~99% of rows and columns (`[PROVED]` cavity + `[EXACT]` toys: b=4 lam7.86 coreRows 1.000, b=5 lam7.92 coreRows 1.000); peeling removes less than 1% asymptotically. **There is no regime with a small core that supports the target**: below `lam_c` the core is small/empty but rank is far short; above `lam_c` the core jumps macroscopic; at full rank it is essentially the whole pool. The hypothesis "small constant oversampling yields a small core supporting the target after peeling" is **refuted**; the weaker statement "constant oversampling ~7-8 yields full rank and target support with the whole system" is **confirmed conditionally** on a fast collector.
   - `c=7` is the smallest feasible color count at `b~r^(1/6)`: expected rows `b^c/r=b^{c-6}/lam`; reaching `V-c~cb` requires `b^{7-c}~c` (for `c<7` impossible for growing `b` at `r=b^6`). Rescaling `r~b^{c-1}` to make `N~cb` gives `N=b^2~r^{2/(c-1)}`: c=3 `r^1`, c=4 `r^{2/3}`, c=5 `r^{1/2}`, c=6 `r^{2/5}`, c=7 `r^{1/3}`.

6. **Cost/stopping (`[PROVED]`/`[HEURISTIC]`, conditional).** Unconditional complete enumeration tests `b^7` tuples; MITM 3+4 costs `~b^4` time, `~b^3` memory; both exceed the one-target budget `N=b^2` (by `b^5` and `b^2`). Target descent by the same complete scan/MITM also exceeds `N` and is charged separately. **STOP unconditionally.** Conditional on a fast collector delivering rows/descent in `N^{1+o(1)}=b^{2+o(1)}` total:
   - justified quota `N_rows >= V-c = 7b-7` (`lam~7`), with `lam=8` safe margin -> `b=lam^{1/6}r^{1/6}`, `N=b^2=lam^{1/3}r^{1/3}`, `N_rows~8b`, still `N^{1+o(1)}~r^(1/3+o(1))`;
   - peeling `O(c N_rows)=O(b)` field ops, negligible memory; core ~whole system; dense fill `Theta(V^2)` entries and dense RREF `Theta(V^3)=Theta(b^3)=O(N^{3/2})` field ops **over budget**;
   - sparse/black-box Wiedemann on the `c`-sparse matrix: `O(V*nnz)=O(b * c*N_rows)=O(b^2)=O(N)` field ops, `O(V+N_rows)=O(b)` words memory; target membership/descent needs one such solve. **Solving meets `N^{1+o(1)}` without sparsification; peeling is not needed for the exponent and does not rescue dense Gaussian fill.**
   - **Ceiling:** a justified constant relation quota (`~7b-8b` rows, `lam~7-8`), conditional on a fast 7-sum collector and fast target descent. No practical or sub-rho `O(n^(1/3))` algorithm is supplied.

---

## 2. Formal model, rank gauge lemma, and target support

### 2.1 Colors, rows, gauges, ranks

Let `z in F_r^V` hold the discrete logs of the `V=cb` pool points (`z_{j,i}=log_G P_{j,i}`), with each color list having distinct generic values. Complete pool:
\[
E=\{e=(i_1,\dots,i_c): \sum_{j=1}^c z_{j,i_j}\equiv0\pmod r\},\qquad N=|E|,\qquad
M_{e,(j,i)}=\mathbf 1[i=i_j].
\]
Thus rows are 0/1 incidence vectors with exactly one 1 per color and coefficients `+1`; a row is a homogeneous zero-sum relation on logs.

**Lemma 1 `[PROVED]`.** Let `1_j in F_r^V` be the indicator of color `j`, and `G_c=span{1_j-1_1: 2<=j<=c}` (dimension `c-1`). Then:
1. `G_c subset ker M`; every vector in `rowspace(M)` has equal color sums `sum_{i in color j} w_{j,i}`, so `rowspace(M) subset H=G_c^perp`, `dim H=V-c+1`.
2. Every actual row satisfies `chi_e . z=0`; if `z notin G_c` (generic distinct points), then `rowspace(M) subset H cap z^perp` and `rank(M)<=V-c`; hence `ker M` has dimension `>=c` and contains `G_c + span(z)`.
3. Conversely, if the rows contain no duplicate and no nonzero balanced trade `sum_e y_e chi_e=0` with `y!=0` (equivalently, if peeling leaves a core of rank `#core rows`), then for `N<=V-c` `rank(M)=N`, and for `N>=V-c` genericity gives `rank(M)=V-c`. The independent gauge-only hypergraph bound is `min(N,V-c+1)`; the actual bound is `min(N,V-c)`, a **one-dimension rank correction** from the planted log dependency `z`.

*Note on color gauges:* adding `g_j` to every log in color `j` with `sum_j g_j=0` leaves every zero-sum row invariant. An anchor vector must have equal color sums to enlarge the span inside `H`; taking one known-log entry per color with logs `k_j` summing to `1 mod r` gives such an `a in H` with `a.z=1`.

### 2.2 Target descent, nonzero target coefficient, span criterion

The public DLP target `Q=xG` has a **target descent tuple** `t` (one point per color) if `sum_j P_{j,i_j}=Q`; its incidence vector `t` also lies in `H` and `t.z=x`. For `Q!=O`, `x!=0`.

**Lemma 2 `[PROVED]`.** With `W=rowspace(M)+span(a)`:
- `t in W` iff there exist `y in F_r^N` and `beta in F_r` with `t=y^T M+beta a`.
- For any such representation, `beta=t.z=y^T(Mz)+beta(a.z)=0+beta`, so `beta=x` (target coefficient). If `x!=0`, every valid representation has `beta!=0`.
- If `t notin W`, the relation pool plus anchor cannot distinguish `t.z`; the target is **outside the span / failed**.
- Let `d=(V-c)-rank(M)`. Since `a` is independent of `rowspace(M)` for actual pools (`a.z=1`), `dim W = V-c+1-d`. A uniformly generic c-tuple target in `H` lies in `W` with probability `r^{-d}`; exact fraction among all `b^c` target tuples is measured in the toys (zero-sum tuples have `x=0`, hence are in `rowspace(M)` with `beta=0` and are excluded from nonzero-target fractions).

The script's tagged RREF solves `t=y^T M+beta a`, returns `beta`, and checks `beta=x` on exact pools (`120/120` nonzero target tuples on the full-margin pool; `20/20` planted synthetic targets; zero-sum rows return `beta=0`; coordinate-perturbed targets are rejected `20/20`). Without the anchor, an exact full-rank pool spans `rowspace(M)=H cap z^perp` (`dim 21/22`), so the only target tuples in span are the `N=28` zero-sum rows (`28/16384=0.001709`), and **0 nonzero targets** are supported: the anchor is essential.

### 2.3 Peeling, 2-core, fill-in, and back-substitution

For a hypergraph with rows `chi_e` and columns vertices, the **2-core** is obtained by repeatedly removing every column of degree `<=1` and its incident row(s). Pivot on a degree-1 column `v` in unique row `e`:

- Every other row has 0 in column `v`; deleting row `e` and column `v` removes exactly one independent row. Hence `rank(M)=#peeled rows + rank(M_core)` and all left-null dependencies `y^T M=0` live in the core (`[PROVED]`; exact rank identity asserted for all detailed toys).
- For any tracked vector `w` (anchor `a`, target `t`, or a probe sparse vector), eliminating column `v` by the row gives `w <- w - w_v chi_e` restricted to remaining columns. If `w_v!=0`, entries at the other `c-1` columns of `e` change; zero entries becoming nonzero are **peeling fill-in**. For logs, reverse pivot order recovers peeled columns by `z_v = -sum_{u in e, u!=v} z_u` (`c-1` additions per peeled row; exact lift mismatch `0` in every detailed pool, lift ops `12,6,0`).
- **Dense RREF fill:** exact toy counts (Section 4.1) show full/core `Theta(V^2)` fill and field ops (`mul+add+inv`, inversions counted once): e.g. full-margin `N=28` pool dense full `879` field ops and `719` fill events (`core` identical because nothing peels); deficient `N=19` pool `422`/`443` full vs core `366`/`372`. These are small-`V` exact counts, not asymptotic costs; asymptotically dense elimination is `Theta(V^3)` field ops (`V=7b`), over the `N=b^2` budget.

---

## 3. Random-hypergraph prediction, intersecting rows, and transfer proof

1. **Gauge-only random hypergraph.** Rowspace lies in `H` (`dim V-c+1`). With `N` iid uniform c-tuples, for `N<=V-c+1` rows are generically independent; for `N>=V-c+1` they span `H`. No log functional `z` constraint exists.
2. **Planted-`z*` random hypergraph.** To match actual zero-sum pools, sample rows from the complete zero-sum pool of an independent random distinct log vector `z*` with anchor entries fixed to known logs `k_j` (`a.z*=1`). Then `rowspace subset H cap z*^perp` (`dim V-c`); for `N<=V-c` generic rank `N`; for `N>=V-c` generic rank `V-c`. This is the correct matched null model; gauge-only rows overestimate rank by 1 at saturation.
3. **Why intersecting rows rarely create dependencies.** A left-null vector `y` on a row subset `S` has `sum_{e in S: v in e} y_e=0` for every column `v`. If `v` has degree 1 in `S`, its row coefficient is 0; iterative degree-1 elimination shows every nonzero dependency is supported wholly in the 2-core, where each used column has degree `>=2`.
   - Two distinct c-tuples cannot depend (`y_1 chi_1+y_2 chi_2=0` forces equal supports); duplicate-row pairs have expected count `C(N,2)/b^c ~ N^2/(r b) ~ b/r ->0` at `c=7`, `N~lam b`, `r~b^6/lam`.
   - For 3 rows no non-duplicate balanced dependency exists (per color, three incidences cannot pair into zero-sum columns without a private column unless columns repeat; generic points avoid).
   - For 4 rows, a balanced trade with `y=(1,-1,-1,1)` has mixed pairings across colors and **3 independent linear zero-sum constraints** on `2c` point values, giving probability `~r^{-3}` per pattern. Number of patterns `~b^{2c}` times constant, so expected 4-row trades `~C*b^{2c}/r^3`. With `c=7`, `r~b^6/lam`: `~C*lam^3*b^{14-18}=O(b^{-4})->0`. Pair intersections are dominated by one shared color (`E[shared colors]=c/b ->0`); `>=2` shared colors have probability `O(b^{-2})`, and even a pair with two intersections is independent unless all columns match.
   - Larger `k`-row trades require more incidence pairings and have still smaller scaling (`r^{-(k-1)}` constraints; suppressed in `b`); we do not enumerate them at cryptographic scale, but the exact toys show the low-order ones that matter at `b<=5`.
4. **Finite-field exact exceptions (toys).** At `b=3,4,5` and `r~b^6/lam`, `b^{14}/r^3` is not negligible: exact pools show `trade_def>0` even when `N>=V-c` (e.g. b=4 r=587 requested pool `N=24`, rank 20 vs max 21; b=5 r=2609 seeds with `N=29` rank 23 and four 4-row trades visible in left-null vectors). Larger `b` decays: b=6 r=6673 (`lam=6.99`) and r=5839 (`lam=7.99`) give rank full 35/35 in 5/5 seeds each (10/10), while b=5 r=1973 still has 4/5 full with mean trade deficit 0.20. At matched `c<7` thresholds, trades scale as `lam^3 b^{3-c}`: constant for `c=3` (exact high-margin c=3 b=12 r=37 still has meanFrac 0.9716, rank 32.67/33), `b^{-1}` c=4, `b^{-2}` c=5; only c=7 gives `b^{-4}`.
5. **Row-count fluctuations and finite-field counts.** `N=#zero-sum tuples` is random around `b^c/r`. Exact sweep shows wide ranges at tiny `b` (e.g. b=4 r=521 `N=25..41`, mean 31.62 vs 31.45; b=5 r=2237 `N=26..36`, mean 31.8 vs 34.9 for 5 seeds). Since the full-rank threshold is `N>=V-c=7b-7`, a shortfall of one row already makes `d=1` and nonzero target fraction `~r^{-1}` (plus `r^{-d}`); near `lam=7` target support succeeds only when N clears threshold and trades do not cancel the excess. `lam=8` (mean rows `~8b`, margin `~b`) gives full support in all toy seeds (`b=4`: 8/8; b=5/6: 5/5 each; general small-c table high side approaches 1 with c=7 1.0000).

**Transfer conclusion `[PROVED]` + `[EXACT]` toy caveat:** transport the gauge-only independent hypergraph by intersecting the row space with `z^perp`; add the color-balanced anchor `a` to recover the missing target direction. Then actual target-span threshold matches the matched planted-`z*`/gauge-only-with-anchor prediction `N>=V-c`, and fraction target in span jumps from `~0` to `1`. Literal transfer at tiny `b` is **refuted by finite-field balanced trades**; asymptotic transfer holds with margin since trades vanish as `O(b^{-4})` while margin grows as `Omega(b)`.

---

## 4. Analytic 2-core thresholds and asymptotic table

Cavity equation for random `c`-uniform rows, mean degree `lam=N/b`: let `m` be the probability a vertex reached via an edge has another surviving edge; then
\[
m=1-e^{-\lambda m^{c-1}},\qquad
\text{edge-in-core fraction}=m^c,\qquad
\text{vertex-in-core fraction}=1-e^{-\mu}(1+\mu),\ \mu=\lambda m^{c-1}.
\]
Nonzero solution exists iff `lam>lam_c(c)=x*/(1-e^{-x*})^{c-1}`, where `e^{x*}-1=(c-1)x*`. Exact script values:

| c | lam_core | edge frac lam=7 | vert frac lam=7 | edge frac lam=8 | vert frac lam=8 |
|---:|---:|---:|---:|---:|---:|
| 3 | 2.4554 | 0.9972 | 0.9926 | 0.9990 | 0.9970 |
| 4 | 3.0891 | 0.9963 | 0.9926 | 0.9986 | 0.9970 |
| 5 | 3.5089 | 0.9953 | 0.9925 | 0.9983 | 0.9970 |
| 6 | 3.8225 | 0.9944 | 0.9925 | 0.9980 | 0.9969 |
| 7 | 4.0724 | 0.9934 | 0.9924 | 0.9976 | 0.9969 |
| 8 | 4.2800 | 0.9924 | 0.9924 | 0.9973 | 0.9969 |

For `c=7`: `lam=5` edge/vert `0.941/0.950`, `lam=6` `0.981/0.981`, `lam=7` `0.993/0.992`. At the threshold the jump is first-order to ~68% edges (`m^c` at the tangent point), not a continuous small core. **No `lam` gives a small core and full rank simultaneously.**

**Numeric projections** (exact `b=ceil((lam r)^(1/6))`; floating `log2` estimates only, not an algorithm):

| r | lam | log2 b | log2 N=b² | log2 rows ~b⁷/r | log2 b⁴ | log2 b⁷ | log2 V³ | log2 V·nnz |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2⁶¹−1 | 7 | 10.63 | 21.27 | 13.44 | 42.54 | 74.44 | 40.33 | 29.69 |
| 2⁶¹−1 | 8 | 10.67 | 21.33 | 13.67 | 42.67 | 74.67 | 40.42 | 29.95 |
| 2¹²⁷−1 | 7 | 21.63 | 43.27 | 24.44 | 86.54 | 151.44 | 73.33 | 51.69 |
| 2¹²⁷−1 | 8 | 21.67 | 43.33 | 24.67 | 86.67 | 151.67 | 73.42 | 51.95 |
| 2²⁵⁵−19 | 7 | 42.97 | 85.94 | 45.78 | 171.87 | 300.78 | 137.33 | 94.36 |
| 2²⁵⁵−19 | 8 | 43.00 | 86.00 | 46.00 | 172.00 | 301.00 | 137.42 | 94.61 |

At 255 bits: budget `N^{1+o(1)} ~ 2^85.94`, stored rows `~2^45.8` (tiny relative to budget), naive `b^4` discovery `~2^171.9`, naive `b^7` `~2^300.8`, dense `V^3` fill `~2^137.3` (over budget), sparse Wiedemann `V*nnz ~2^94.4` (constant `~2^8.4` over `N`, still `N^{1+o(1)}`). These are research-scale sizes, not practical hardware.

---

## 5. Exact small toys (`c12_pool_sparsification_toy.py`, 21.15 s)

All toys are exact over `F_r`: complete pools enumerate all `b^c` tuples; ranks via exact Gauss-Jordan; target fractions enumerate/DP all `b^c` target c-tuples; `c=7,b=4` has `b^7=16384`, `c=7,b=5` has `78125`. Anchors: entry 0 of color `j` has known log `k_j` (`k_j=j` for `j<c`, `k_c=1-c(c-1)/2 mod r`), all other entries distinct random logs. `frac` always excludes zero-sum target tuples (`x=0`, `beta=0`) unless labeled `frac_all`.

### 5.1 Oversampling sweep (`c=7`, exact)

| b | lam_exp range | Nrange (per config) | mean rank full? | meanFrac at low->high lam | coreRowsFrac at low->high |
|---:|---|---|---|---|---|
| 3 (12 seeds) | 0.99..9.99, r=733..73 | e.g. lam0.99 N 1..8; lam6.81 N 13..29; lam9.99 N 25..42 | full 0/12,0/12,2/12,4/12,6/12,7/12,**12/12** at lam 0.99,2.90,4.89,5.74,6.81,7.52,9.99 | .0007,.0028,.1693,.3472,.5109,.5912,**1.0000** | .062,.395,.723,.905,.996,1.000,1.000 |
| 4 (8 seeds) | 1.00..10.01, r=4099..409 | lam1.00 N0..7; lam4.99 N14..28; lam6.98 N17..38; lam7.86 N25..41 | full 0/8,0/8,1/8,3/8,6/8,**8/8**,**8/8** at lam 1,3,4.99,6,6.98,7.86,10.01 | .0001,.0001,.1255,.3755,.7504,**1.0**,**1.0** | 0,.155,.892,.844,.993,1.000,1.000 |
| 5 (5 seeds) | 4.98..7.92, r=3137..1973 | lam4.98 N19..33; lam5.99 N22..30; lam6.98 N26..36; lam7.92 N34..49 | full 1/5,0/5,2/5,**5/5** | .2011,.0000,.4002,**1.0** | .794,.944,.988,1.000 |

Trade-decay rank check: b=5 r=1973 lam7.92 4/5 full (meanTradeDef .20); b=6 r=6673 lam6.99 5/5 full; b=6 r=5839 lam7.99 5/5 full (ranks 35/35 all pools). Full pool sizes/ranks at threshold: b=4 lam7.86 mean N=31.62, rank=21/21 8/8, target fraction 1; b=5 lam7.92 mean N=42.2, rank=28/28 5/5, target fraction 1; below threshold e.g. b=4 lam4.99 mean N=20.12, rank=17.38/21, target fraction 0.1255 (mostly zero-sum rows only and rare accidental supported nonzero tuples; q_total=23 vs q_supported=3 in detailed deficient pool).

### 5.2 Smaller color counts and finite-field row counts

Same scaling `r=587,b=4, c=3..7` (`10 seeds`): expected N `0.109,0.436,1.744,6.978,27.911`; actual mean N `0.00,0.30,2.00,6.60,29.20`; mean rank `0,.30,2.00,6.50,20.30`; full-rank pools `0,0,0,0,6/10`; meanFrac `0.0156,0.0039,0.0011,0.0004,0.6020`. Only `c=7` approaches `N~b` at `r~b^6`; `c<=6` has negligible rows and no full-rank pools (its tiny nonzero-target fractions are accidental tuples involving the anchor/combinations, not systematic target support).

Matched-threshold tests `r~b^{c-1}/c` (`6 seeds` each; low/high r):

| c,b | low r: N, rank/(V-c), frac | high r: N, rank/(V-c), frac |
|---|---|---|
| 3,12 | r=59: N28.5, rank27.3/33, frac .0154 | r=37: N47.0, rank32.7/33, frac .9716 (trades persist) |
| 4,6 | r=73: N17.8, rank15.8/20, frac .1731 | r=43: N30.0, rank19.7/20, frac .8061 |
| 5,5 | r=157: N18.0, rank16.0/20, frac .1674 | r=79: N36.3, rank20.0/20, frac 1.0000 |
| 6,4 | r=251: N16.2, rank13.7/18, frac .0026 | r=149: N30.8, rank17.7/18, frac .8346 |
| 7,4 | r=821: N19.3, rank18.0/21, frac .0110 | r=521: N31.5, rank21.0/21, frac 1.0000 |

High-side `c<7` finite toys are still occasionally short by trades (`tradeDef` .33-1.67), reinforcing the low-`c` trade scaling; `c=7` high side is clean 6/6. Exponent/budget penalty for smaller `c` is the decisive obstruction.

### 5.3 Detailed exact pools, fill, ops, descent (`c=7,b=4,V=28,V-c=21,Hdim=22`)

| pool | N | rank/max | deps | def (rowShort,trade) | dimW/Hdim | frac nonzero | zero_total | q_total/q_supp | core rows/cols | core rank | probe peel fill/upd/vops | dense full ops/fill | core ops/fill | tagged ops/fill | lift mismatch/ops |
|---|---:|---:|---:|---|---:|---:|---:|---:|---|---:|---|---|---|---|---|
| full r=521 | 28 | 21/21 | 7 | 0 (0,0) | 22/22 | 1.000000 | 28 | 34/34 | 28/28,28/28 | 21 | 0/0/0 | 879/719 | 879/719 | 943/750 | 0/0 |
| deficient r=821 | 19 | 18/21 | 1 | 3 (2,1) | 19/22 | 0.000183 | 19 | 23/3 | 17/19,26/28 | 16 | 8/2/12 | 422/443 | 366/372 | 478/472 | 0/12 |
| trade r=587 | 24 | 20/21 | 4 | 1 (0,1) | 21/22 | 0.001161 | 24 | 29/7 | 23/24,27/28 | 19 | 6/1/6 | 675/663 | 543/513 | 731/695 | 0/6 |

Readings: full-margin pool has exact `rank=21=V-c`, `W=H`, `beta=x` on 120/120 sampled nonzero target tuples, 34/34 target c-tuples summing to prescribed `x=1` supported; no row peels (`peel_fill=0`) because the 2-core contains everything. Deficient pool has `rowShort=2` plus one balanced trade; only 3/23 target tuples with `x=1` supported, `frac=0.000183` (3/16365 nonzero tuples). Peeling removes 2 rows and exposes probe fill `8` field ops `12`; lift back-substitution `12` ops, zero mismatch. Trade pool has `rowShort=0` but one 4-row trade deficit; peeling removes one row, probe fill `6`; only 7/29 target tuples with `x=1` supported. Exact field-op counts include every pivot normalization/inversion and update; dense full vs core show fill-in reduction only when peeling actually removes rows (small here because core is macroscopic).

### 5.4 Matched random hypergraphs and controls

Matched at same `c=7,b=4,V=28,c,anchor,N`:

| actual case | model | rank | dimW/Hdim | frac/target support | core rows,cols | notes |
|---|---|---:|---:|---|---|---|
| full N=28 r=521 | gauge-only iid | 22 | 22/22 | frac_all=1.0 | 27/28,27/28 | rank one above actual 21 (missing `z` hyperplane) |
| | planted-`z*` sample | 21 | 22/22 | frac_nonzero=1.0 | 28/28,28/28 | pool=38 sampled N=28, `a.z=1` |
| | iid resample actual | 17 | 18/22 | frac=.000183 | 28/28,28/28 | 11 duplicate rows; target collapses |
| deficient N=19 r=821 | gauge-only iid | 19 | 20/22 | frac_all=.004517 | 15/19,24/28 | threshold deficiency from N<V-c |
| | planted-`z*` sample | 19 | 20/22 | frac=.000183 | 19/19,28/28 | pool=21 sampled19; matches actual target fraction |
| | iid resample actual | 14 | 15/22 | frac=.000122 | 10/19,18/28 | 10 duplicates; worse |
| trade N=24 r=587 | gauge-only iid | 22 | 22/22 | frac_all=1.0 | 24/24,28/28 | random model misses additive trades |
| | planted-`z*` sample | 18 | 19/22 | frac=.001468 | 24/24,27/28 | finite zero-sum pool sample also inherits trades at b=4 |
| | iid resample actual | 14 | 15/22 | frac=.000061 | 24/24,27/28 | 10 duplicates |

- **Reused labels (`r=587`, 12 seeds):** fresh mean N=25.3, rank=19.17, full 5/12, meanFrac=.4222, deps=6.17, distinct values 28/28; `dup_in_color` (one duplicate value in color 0 creates paired twin rows) mean N=26.3, rank=17.42, full **0/12**, meanFrac=.0028, deps=8.92, distinct 27/28; `dup_across_color` mean N=28.0, rank=19.75, full 6/12, meanFrac=.5006, deps=8.25, distinct25/28. Duplicating inside a color adds many twin rows whose differences lie in one direction, increasing dependencies and collapsing target support; cross-color reuse inflates row count/aliases without repairing targets.
- **Target/anchor controls:** no anchor: `dimW=21/22`, target tuples in span `28/16384=.001709` (all zero-sum rows), **0 nonzero targets**; random vectors outside `H`: in span `0/200`; planted target `t=y^T M+beta a` on deficient pool recovers `beta=x` `20/20`; coordinate perturb rejected `20/20`; appending duplicate row to full pool `N 28->29`, rank `21->21`, deps `7->8`, dimW `22->22`, frac `1->1`; target coefficient beta check `120/120`; zero-sum rows beta=0 `20/20`; prescribed target descent full `34/34` supported vs deficient `3/23`.
- **Finite-field row counts:** evident in sweep `Nrange` columns (e.g. b=3 lam0.99 N=1..8 around mean2.98; b=4 r587 N=17..38 around 27.9; b=5 r2237 N=26..36 vs expected34.9). Near threshold these fluctuations decide rank/target support; a constant margin (`lam=8`) removes them. Exact tiny `r`-field additive trades additionally reduce rank at `b<=5`; `b=6` rank checks clean.

---

## 6. Cost accounting, stopping rule, and justified ceiling

### 6.1 Relation discovery, target descent, quota

- **Unconditional discovery:** enumerate all `b^7` c-tuples, compute c-term sums (`c-1` additions each): `Theta(b^7)` tuple checks, `Theta(c b^7)` group/field ops, `O(b^7)` time. MITM split `3+4` builds `b^3` and `b^4` sums and matches: `Theta(b^4)` time/point adds and `Theta(b^3)` memory (sorting/hash). Both exceed one-target budget `N=b^2` (by `b^5` and `b^2` at fixed lam). Target descent via complete target tuple scan has the same `b^7`/MITM `b^4` cost and must be charged **separately**. Therefore **STOP unconditionally if no fast 7-sum/target collector is supplied**.
- **Conditional fast-collector quota:** for `c=7`, target span with anchor needs `N_rows>=V-c=7b-7` (`rank M=V-c`; rows beyond that are redundant: `N-(V-c)` dependencies). Since expected rows `=b^7/r=lam b` with `lam=b^6/r`, quota in terms of `lam`:
  \[
  N_{\rm rows}\ge 7b-7\quad(\lambda\ge 7-7/b),\qquad
  \lambda=8\ \text{for }O(\sqrt b)\text{ row margin and }O(b^{-4})\text{ trade margin}.
  \]
  Hence `b=ceil((lam r)^(1/6))=lam^{1/6}r^{1/6}`, `N=b^2=lam^{1/3}r^{1/3}`, stored rows `~lam b~r^{1/6}`, all `N^{1+o(1)}=r^{1/3+o(1)}` with constants `lam^{1/3}` (`7^{1/3}=1.913`, `8^{1/3}=2` on budget). This is the **justified relation quota conditional on a fast collector**: `~7b-7` rows minimum, `~8b` with margin.
- **Stopping rules:** (i) if rank/target criterion gives `d>0` with `r^{-d}` target fraction (or exact toy frac `≈0` at deficient rank), stop: target usually outside span; (ii) if discovery/descent work exceeds `N=b^2` budget (naive/MITM does), stop; (iii) if a collector's accepted subset density vanishes (`rho->0`), effective row quota/quota reliability fails; stop (not present for complete pool with generic points, but finite trades/reuse lower effective density).

### 6.2 Peeling, fill, field operations, memory

- **Peeling:** one pass over incidence lists: `O(c N_rows + V)` work, `O(c N_rows+V)` words memory; exact toys confirm `peel_fill`/probe fill O(c) field ops per peeled row. At `lam>=7` peeled fraction `<1%`; core essentially whole pool. Thus peeling is cheap but **does not sparsify** the full-rank system and cannot lower the exponent; it only removes rows/vertices that are irrelevant to dependencies (and would be useful only at sub-threshold `lam<lam_core`, where rank/target fail anyway).
- **Dense fill vs sparse black-box solve:** core/RREF fill creates `Theta(V^2)=O(b^2)` entries and `Theta(V^3)=O(b^3)=O(N^{3/2})` field ops (exact toy counts in Section 5.3; asymptotic projection `log2 V^3~137.3` at 255 bits vs `log2 N~85.9`), over budget. Sparse relation matrix has `nnz<=c N_rows=O(b)` nonzeros; black-box Wiedemann / sparse solve for `ker` or tagged membership costs `O(V*nnz)=O(c b * N_rows)=O(b^2)=O(N)` field ops (constant `~c*lam*7`, `log2 V*nnz~94.4` at 255 bits) and `O(V+N_rows)=O(b)` words memory; target span membership/tagged coefficient extraction is one solve of same order. No sparsification needed for the budget, and peeling does not improve this exponent. Dense memory if materialized is `O(V^2 log r)=O(b^2 log r)=O(N log r)` bits; sparse memory `O(b log r)` bits.
- **Field arithmetic and public construction:** all ranks/linear algebra over `F_r`, each mul/add at `log2 r` bits (inversion `O(log r)` mults via extended Euclid or Fermat); `N^{1+o(1)}` absorbs `log r` factors. Charge on top: parameter selection/input validation and primality/order checks (public setup, charged once), public anchor construction `k_j G` (`c` scalar mults, `O(c log r)` group ops), reading/generating/validating the `cb` pool points (`O(cb log r)` bits/group ops if not already given), rejected samples in any collector, actual bit-length arithmetic, witness extraction/lift back-substitution (`O(c N_rows)` field ops), target coefficient extraction, final group verification `xG=Q` (`O(log r)` group ops), and peak live bits. No free preprocessing, logarithm labels, auxiliary power tables, or distinguished-point tables are assumed. Exact toy op counts are over small `r`; asymptotic projections charge only leading field ops and state where bit-length factors are absorbed into `o(1)`.
- **Target descent:** after finding a target tuple `t` summing `Q`, one tagged/sparse solve returns `beta=x`; verification `beta G=Q` (`O(log r)` group ops) plus `O(b^2)` solve field ops. Brute-force descent cost is `b^7`/MITM `b^4` group adds, over budget; only a fast collector meets the ceiling.

### 6.3 Ceiling and exact-vs-asymptotic distinction

- **Exact toy results** (`[EXACT]`, `b<=5, r<=~4000`) include finite-field row-count fluctuations and additive trades; they establish correctness of rank/gauge/span/peeling identities, demonstrate the sharp `N>=V-c` transition, show finite trades/reuse collapse target support, and validate all controls. They are not proofs at cryptographic scale.
- **Asymptotic results** (`[PROVED]` rank/gauge/span/peeling and trade scaling; `[HEURISTIC]` random-hypergraph row-count/core law) show: trade deficit `O(b^{-4})->0`, duplicate-row dependence `O(b/r)->0`, full-rank threshold `N>=7b-7`, target span fraction `1` at rank `V-c` with anchor, peeling core fraction `~99%` at `lam=7`, no small-core regime, dense cost over budget, sparse solve `O(N)`.
- **Ceiling:** a **justified relation quota `~7b-8b` rows (`lam~7-8`), conditional on a fast 7-sum collector and fast target descent**, giving `O(N^{1+o(1)})=O(r^{1/3+o(1)})` total only if such a collector exists and achieves `b^{2+o(1)}` work. Without it, discovery/descent exceed `b^2` and the direction **stops**; without full rank, targets fall outside span and the direction **stops**. No `O(n^(1/3))` algorithm, practical ECDLP claim, or generic speedup is made.

---

## 7. Proof vs toy vs open

| Item | Status |
|---|---|
| Color gauges `G_c`, `rowspace subset H`, `dim H=V-c+1`, `rank M<=V-c`, `ker M superset G_c+span(z)` | `[PROVED]` Lemma 1; exact ranks in toys |
| Span criterion `t supported iff t in rowspace(M)+span(a)`, `beta=x`, anchor necessity, `r^{-d}` generic failure | `[PROVED]` Lemma 2; `120/120`, planted `20/20`, no-anchor control `0` nonzero targets `[EXACT]` |
| Peeling rank identity `rank M=#peeled+rank core`, dependencies in 2-core, fill/lift/back-substitution | `[PROVED]`; exact identities/lift checks all pass |
| Independent hypergraph rank (gauge-only `V-c+1`, planted-`z*` `V-c`) and target-span transfer (with anchor) | `[PROVED]` conditionally on trade-free/row count; `[EXACT]` finite toys agree asymptotically, differ at b=3-5 via trades |
| 4-row trade scaling `O(b^{2c}/r^3)=O(b^{-4})` at c=7; duplicate rows `O(b/r)` | `[PROVED]` scaling; exact toy trades observed b=4,5; b=6 rank checks clean; c=3 matched-threshold trades nonvanishing |
| 2-core threshold `lam_c`, first-order jump, ~99% core at lam=7; no small-core full-rank regime | `[PROVED]` cavity equation; `[HEURISTIC]` random-hypergraph model; exact toy core fractions consistent |
| Oversampling threshold `N>=V-c=7b-7`, `lam~7`, margin `lam=8`; finite-field row fluctuations | `[PROVED]` conditional on trade-free full rank; `[EXACT]` sweep sharp transition |
| Controls: matched gauge-only / planted-`z*` / resampled, reuse labels, smaller c, finite-field counts, outside-H, planted target, duplicate row | `[EXACT]` all measured in script output |
| Fast near-linear 7-sum collector and target descent reaching `N^{1+o(1)}` | `[UNRESOLVED]`; naive/MITM exceed budget (`STOP` unconditionally); conditional ceiling only |
| `O(n^(1/3))`, practical ECDLP, generic speedup, small core supporting target | **Not claimed / refuted for sparsification** (`STOP`) |
