# Certified scalar-space local search: exact toy falsification, memorization audit, cost, and stopping verdict

**Verdict: negative/stopped; Priority 9's cross-target stopping rule is triggered.** On the two full ordinary prime-order toy fixtures **T101** (`n=107, b=7`) and **T211** (`n=227, b=8`) I built the complete scalar-space neighborhood graph, an exact target-independent public feature dictionary with all five requested families (`M=54/60`), and exact integer/rational certificates. The decisive finding is **not** that no small dictionary can eliminate local minima: with the scalar-bit features, every target `k` has the explicit exact certificate `W_i = 1 - 2 k_i` (scalar-bit pattern), with potential `V(z)=Hamming(z,k)-popcount(k)`, `H=6..8`, 1-bit coefficients, and zero incorrect local minima on **all** `107/107` and `227/227` targets. But this certificate is **pure label memorization**: its weights are the hidden scalar bits of `k`. The training/construction cost is not free, and it is not a public discovery procedure from `Q`. Removing the hidden-label channel does not repair this: a point-only dictionary can still be overfitted to a single training target (`T101`, `k=53`: exact `H=708`, local minima 0) but certifies only `1/106` targets (its training target) and fails even a random forward permutation. One shared full-dictionary weight vector can be overfitted to two targets (`T211` tiny: `2/226` held-out targets, exactly the training pair; `T101` full: `14/106` held-out, `16/106` under `G'=2G`) and even jointly to two targets × two generators (`T101` full: `4/4` training instances, but only `8/106` targets under `G` and `11/106` under `G'=2G`), with huge potential ranges `H=207..9509` and coefficients 5–10 bits. Thus cross-target certification of arbitrary targets requires per-target/exhaustive labeled training, not a public certified potential. **No ECDLP speedup and no `O(n^(1/3))`/sublinear claim are made; full orbit/graph construction is diagnostic only.**

**Files:** `scalar_space_descent_toy.py`, `scalar_space_descent_output.txt` (deterministic rerun command `python scalar_space_descent_toy.py`, runtime `~4.3 s`, well below 2 min), `SCALAR_SPACE_DESCENT_OPTION.md` (this file). No existing files were modified.

---

## 1. Formalization

Let `n` be prime, `b=ceil(log2 n)`, `G` a generator of the prime-order subgroup, `Q=[k]G` the public target, and `k in {0,...,n-1}` the hidden target scalar.

### 1.1 Candidate scalar graph
- **Vertices:** `V = {0,...,n-1}`, identified with `b`-bit little-endian strings `(z_0,...,z_{b-1})`.
- **Neighborhood:** `N(z)` is the set of valid `z' != z`, `z'<n`, whose bit-difference support `{i : z_i != z'_i}` is contained in a contiguous bit interval of length `1`, `2`, or `3`. Equivalently:
  - all single-bit flips (`length=1`); and
  - all replacements of any contiguous 2-bit or 3-bit block by any other bit pattern, keeping the remaining bits.
  All `z'<n` are retained, so boundary truncation at `n` is exact. The graph is symmetric (`z' in N(z) <=> z in N(z')`). In the toys `|N(z)|` has min/mean/max `14/20.69/22` (`T101`, `Delta=22`) and `14/25.30/27` (`T211`, `Delta=27`). The graph distance eccentricity is `3` for every target in both toys.
- **No sampling:** the full `n`-vertex graph is built and certified exhaustively; this is a diagnosis, not a production search algorithm.

### 1.2 Public target-independent feature map `Phi(z,Q)`
For fixed public `G` and public scalar `z`, let `P_z=[z]G`, `R_z=P_z-Q`, and write `x(R), y(R)` for canonical affine coordinates in `[0,p-1]`, with `x=y=0` at `O`; let `x_Q=x(Q), y_Q=y(Q)`. Every feature below is a public function of `z,Q,G,p,a` only, with the **same formula for every target `Q`** (it never references `k`). Let `b=ceil(log2 n)` and `L=ceil(log2 p)`.

1. **Scalar bits and adjacent-bit interactions:** `z_i` for `i=0..b-1`; and `z_i z_{i+1}` for `i=0..b-2` (the four adjacent-pair indicators span `{1,z_i,z_{i+1},z_i z_{i+1}}`, so the nonredundant interaction is the AND).
2. **Residual-coordinate features:** `1[R_z=O]`, `x(R_z)`, `y(R_z)`.
3. **Coordinate comparisons:** indicators
   `1[x(R_z)<x_Q]`, `1[y(R_z)<y_Q]`, `1[x(R_z)=x_Q]`, `1[y(R_z)=y_Q]`, `1[x(P_z)<x_Q]`, `1[y(P_z)<y_Q]`.
4. **Forward scalar-arithmetic traces:** fixed left-to-right binary double-and-add on the `b`-bit scalar `z`: `A_0=O`, and for bits `beta_j` from MSB to LSB, `A_j = 2 A_{j-1} + beta_j G` (so `A_j=[prefix_j(z)]G`, `A_b=P_z`). For each `j=1..b`, include `1[A_j=Q]`, `1[x(A_j)<x_Q]`, `1[y(A_j)<y_Q]`.
5. **Carry/limb disagreements:** binary carry bits `c_1,...,c_L` from ordinary integer addition `x_Q+x(R_z)` (`c_0=0`, `c_{i+1}=floor((x_Q[i]+x_R[i]+c_i)/2)`); and two-limb disagreement indicators splitting coordinates at `h=floor(L/2)` into low `h` bits and high `L-h` bits: `1[(x_R mod 2^h)!=(x_Q mod 2^h)]`, `1[(x_R>>h)!=(x_Q>>h)]`, and the same two for `y`.

The **full** dictionary has `M = b + (b-1) + 3 + 6 + 3b + L + 4 = 5b + L + 12`: `54` features on T101 and `60` on T211. Two aggregated ablations are also implemented: **compact** (`M=b+18`: bits, sum of adjacent ANDs, 3 residual, 6 comparisons, 3 trace aggregates (sum of equalities, sum of x-less, sum of y-less), 1 carry sum, 4 limb disagreements) and **tiny** (`M=b+13`: bits, sum of adjacent ANDs, 3 residual, 4 comparisons (drop equality), 3 trace aggregates, 1 carry sum, 1 limb-disagreement sum). **Point-only** removes the `2b-1` scalar-bit/interaction features from the full dictionary (`M=41` on T101, `45` on T211), retaining all target-dependent point/trace/carry features.

### 1.3 Potential, certificate, range
For weights `W in Z^M` (or rationals, scaled to integers), define
`V_Q(z) = W · Phi(z,Q)`.
A **global certificate** is a weight vector `W` such that
```
for every z != k there exists z' in N(z) with V_Q(z') <= V_Q(z) - 1.
```
Because the graph is finite and the potential strictly decreases integer-wise along every chosen edge, any such path terminates; the only vertex exempt from an outgoing condition is `k`, and a certificate forces `k` to be the unique strict global minimum (if `k` had a descending neighbor, that neighbor has a strictly descending path back to `k`, a contradiction). The potential range is
`H = max_z V_Q(z) - min_z V_Q(z) = max_z V_Q(z) - V_Q(k)`,
and every certificate satisfies the necessary lower bound `H >= dist_G(z,k)` for all `z`, hence `H >= ecc(k) = 3` in these toys. Strictly decreasing paths have length at most `H`; large `H` permits long descent paths even though each step decreases.

For **shared weights** across target/generator instances `(Q_t, G_t, k_t)`, the same `W` must satisfy a separate certificate disjunction for every `t` and every `z != k_t` (the feature rows `Phi_t(z)` are computed with that instance's `Q_t,G_t`).

Equivalently, with `d_{z,z'} = Phi(z,Q) - Phi(z',Q)`, the **disjunctive linear system** is
```
forall z != k:   OR_{z' in N(z)}  W · d_{z,z'} >= 1.
```
Each disjunction is solved by explicitly exhibiting one improving neighbor per `z` (a SAT certificate), and SAT is verified exhaustively with exact integer arithmetic over every `z` and every `z' in N(z)`. For shared weights the same `W` is used in every `OR` for every instance.

### 1.4 Distinction from §133 point-level arithmetic descent
RESEARCH_LOG §133 (and `ARITHMETIC_DESCENT_OPTION.md`) used **vertices = group points** `P=[z]G`, **moves** `+G,-G,2P,-P` (out-degree 4, affine scalar effects), **fixed public integer heights** of point coordinates independent of target `Q`, and a **terminal set** `T={[t]G:0<=t<8}`; it measured random-start success `s~1/n`, `E/s~0.23n`, and planted `h(v)=dist(v,T)` positive control. The present object changes all four components: vertices are scalar words, moves are bit flips/block replacements (`Delta=22/27`), features are target-dependent (residual, forward traces, comparisons, carries/limbs) and **learned** weights `W`, and the certificate is global over all `z != k` with target `k` as unique global minimum. §133's public heights cannot memorize `k`; here scalar-bit weights can, which is exactly why unrestricted per-target feasibility must be separated from public discovery and cross-target generalization.

---

## 2. Exact results

All statements below are exact integer certificates verified exhaustively by `scalar_space_descent_toy.py`; `SAT` means an explicit `W` with `mindrop >= 1` for every non-target vertex was checked on every `z` and every neighbor, `UNSAT` means a proof, and `HARD/UNKNOWN` means no exact decision was obtained. Output also records `H`, coefficient bit lengths, support and held-out certification counts.

### 2.1 Per-target unrestricted fitting / memorization

| Fixture | Dictionary | Targets | Exact status | `H` range | coeff bits / support | Note |
|---|---|---|---:|---:|---:|---|
| T101 | scalar-bit witness `W_i=1-2k_i` in full `M=54` | all `k=0..106` | **SAT 107/107** | `6..7` (`<=b=7`) | `1 / 7` | `V(z)=Hamming(z,k)-popcount(k)`; flips mismatched bits decrease by 1 |
| T211 | scalar-bit witness in full `M=60` | all `k=0..226` | **SAT 227/227** | `7..8` (`<=b=8`) | `1 / 8` | same |
| T101 | point-only `M=41` (no scalar bits), trained using `k=53` witness (`H=708`, bits `7`, nnz `33`, mindrop `17`) | trained `k=53` and held-out `1..106` | **SAT on 53; 1/106 held-out** | `708` | `7 / 33` | held-out `105/106` fail, mean local minima `3.08`; fails random forward permutation with `2` local minima (`[35,82]`, mindrop `-34`, `H=645`) |
| T101 | unrestricted one-hot/free-vertex potential `n=107` weights, knowing `k=53` | one target | **SAT** | `3 = ecc` | free `n` weights | `V(z)=dist(z,k)`; pure memorization with `107` free parameters and full graph/label training |

The scalar-bit construction is a proof for every target and even every generator (it ignores all point features): it is **always feasible**, which makes single-target feasibility vacuous as an algorithmic test. The point-only witness shows that even removing scalar bits does not yield a public potential: training on `k=53` fits that target but fails essentially all other targets.

### 2.2 Shared weight vectors across targets and generators

| Fixture / dictionary | Training instances | Exact status | `H` per instance | coeff bits / support | Held-out / generator behavior |
|---|---|---:|---:|---:|---|
| Scalar-only target-independent (`bits+adjAND`) | any two distinct `k1,k2` | **UNSAT (proof)** | — | — | If `W` certifies both, `V(k2)>=V(k1)+1` and `V(k1)>=V(k2)+1`; sum gives `0>=2`. |
| T211 tiny `M=21` | `k in {137,73}`, generator `G` | **SAT 2/2** | `207, 221` | `5 / 19` | same `G`: certified `2/226`, failures `224`, good exactly `[73,137]` (training set only); `G'=2G`: `3/226`, good `[65,72,73]` (training `137` fails, `73` works) |
| T101 full `M=54` | `k in {53,89}`, generator `G` | **SAT 2/2** | `9188, 9509` | `10 / 50` | same `G`: `14/106`, failures `92`; `G'=2G`: `16/106`, failures `90`, and both training targets fail under `G'=2G` |
| T101 full `M=54` | `k in {53,89}` × generators `{G, G'=2G}` | **SAT 4/4** | `6801, 7949, 7928, 7642` | `10 / 53` | held-out same `G`: `8/106`, failures `98`; held-out `G'=2G`: `11/106`, failures `95`; still only small target subsets |
| T101 full `M=54` | fixed `k=53`, generators `{G,2G,3G}`, scalar-bit witness | **SAT 3/3** | `7,7,7` | `1 / 7` | works for every generator because scalar features are point-independent |
| T101/T211 | any target, planted feature `dist_G(z,k)` (`W=[1]`) | **SAT** | `3 = ecc` | `1 / 1` | positive control only; distance uses known `k` |

Key readings:
- A single shared full-dictionary `W` **can** be fitted to a small prescribed set of targets, even across two generators, but this is still overfitting to labeled targets: `T101` joint 2×2 certifies only `8/106` targets under `G` and `11/106` under `2G`; `T211` tiny pair certifies only the two training targets `2/226` and with `2G` loses training target `137`.
- `H` for these learned shared witnesses is `207..9509`, versus graph eccentricity `3`; strict descent with `H=9509` allows paths up to thousands of steps and is not a bounded logarithmic-range certificate. Coeff bit lengths `5..10` are small only after training on the hidden labels.
- **Hard cases:** joint 2-target × 2-generator shared fitting for T211 (full/tiny) and T101 tiny had no exact certificate found; exploratory `z3` `QF_LRA` and scipy/HiGHS big-M MILP timed out/returned `unknown` (seconds to tens of seconds), and deterministic hill-climb left 1–4 local minima. Marked **HARD/UNKNOWN**, not UNSAT; no negative claim depends on these cases. General single-target real disjunctive solving also timed out in `z3`/HiGHS, but single-target SAT is settled exactly by the explicit scalar-bit certificate.

### 2.3 Controls: random forward permutations and planted descending potentials

- **Random forward permutation:** replace the forward point map by a seeded random permutation `pi` of the orbit points fixing the target point (`P_z=orbit[pi(z)]`, trace accumulators similarly mapped by `pi`, `pi(k)=k`), while keeping the scalar graph and scalar-bit features. On both T101 (`k=53`) and T211 (`k=137`), the scalar-bit witness remains **exact SAT** with the same `H=7/8`, `mindrop=1` on both the true map and the permuted map—unsurprising because it ignores forwarded point data. Thus per-target scalar-bit feasibility cannot distinguish real scalar multiplication from a random forward permutation. In contrast, the point-only `T101 k=53` witness trained on the true map **fails** on the random permutation (`2` local minima at `[35,82]`, `mindrop=-34`, `H=645`).
- **Planted descending potential (positive control):** adding the single planted feature `Phi_plant(z)=dist_G(z,k)` and `W=[1]` gives exact SAT on both T101 (`k=53`) and T211 (`k=137`): local minima `0`, `mindrop=1`, `H=3=eccentricity`, coeff bits `1`. The checker therefore detects genuine descending potentials; the negative findings are not checker failure.

---

## 3. Cost accounting and hidden training cost

For potential range `H`, maximum neighborhood size `Delta` (`22` on T101, `27` on T211), and cost `C_V` of evaluating `Phi(z,Q)` (including `[z]G`, its forward trace, coordinate operations and all feature entries), a full certificate evaluation/search accounting is
```
T = C_training + C_construction + O(H * Delta * C_V).
```
Here:
- **Scalar-bit memorized certificate:** `H=6..8`, `Delta=22/27`, coeff bits `1`, support `b=7/8`; if `W` were publicly known, descent work would be polynomial-looking. But **`C_training` is not free**: setting `W_i=1-2k_i` requires the full hidden scalar `k` (equivalently `Omega(n)` labeled orbit queries / solving the discrete log). With only public `Q`, learning those weights is the original problem. One weight vector does not work for multiple distinct targets without target-dependent overfitting.
- **Learned point-only/shared witnesses:** `H=207..9509`, coeff bits `5..10`, support `19..53`; training used the known true `k` labels and deterministic L-BFGS random restarts (each failed restart and every full-graph constraint evaluation is part of `C_training`). To cover all `n` targets with per-target weights would need `n` separate labeled fits / an `n`-row weight table; a shared fit overfits the training set and fails most held-out targets. `C_construction` includes building the feature dictionary/weights; `C_V` on-the-fly includes scalar multiplication/trace work, not free arithmetic.
- **Strict decrease is not enough:** even an exact certificate only gives a descending path; with integer potential range `H` the path can take up to `H` steps (here `H` up to `9509` for learned shared witnesses), and each step costs up to `Delta C_V`. `H=O(b)` occurs only for the memorized bit potential whose training is circular.
- **Diagnostic overhead excluded from any algorithmic claim:** building the full orbit, full neighborhood graph, all-target sweeps and exhaustive checks costs `O(n Delta M)` feature checks / `O(n)` orbit storage; these are diagnostic devices only. No `O(n^(1/3))`, sublinear, or ECDLP speedup is claimed.

### Stopping rule
The test settles the Priority 9 rejection criteria:
1. **Unrestricted per-target fitting is trivial but vacuous:** scalar-bit features give an exact certificate for all `n` targets via weights encoding the hidden target bits (`H<=b`, 1-bit coefficients); this is memorization, not public discovery. Point-only features can also overfit one training target but do not generalize (`1/106` targets, random-permutation failure).
2. **Cross-target shared weights require overfitting/exhaustive training:** shared fits exist only for the prescribed training targets/generators and fail almost all held-out targets (`T211` tiny pair: `2/226`; `T101` full 2-target: `14/106`, `16/106` under `2G`; `T101` full joint 2×2: `8/106` under `G`, `11/106` under `2G`), while full-target training would need labels for essentially every target (no public weight-discovery rule). Scalar-only shared weights for distinct targets are exactly impossible.
3. **No hidden full-label cost:** every learned witness's held-out evaluation was counted; no claim treats training on `k` as free, and no `O(log n)`-path public potential was found.

**Stop Priority 9** on the cross-target/memorization stopping condition ("cross-target fitting requires essentially exhaustive training" and unrestricted fitting is memorization). No further generic optimization search is warranted.

### Proved vs empirical vs open/hard
- **Proved exactly:** scalar-bit witness satisfies the global certificate for every target `k` and every generator, with `H=6..8`, 1-bit coefficients (direct exhaustive check on all `z` and neighbors); target-independent scalar-only shared weights for two distinct targets are infeasible by the strict-minimum ordering contradiction; all listed SAT witnesses (`T101` point-only, `T211` tiny shared pair, `T101` full 2-target/2×2 shared, generator-shared scalar-bit, planted distance control) satisfy every tabulated disjunction with `mindrop>=1` under exact integer arithmetic.
- **Exact finite measurements:** neighbor distributions, eccentricities, held-out certification counts, potential ranges, coefficient bits, support counts, random-permutation failures, and runtime (~4.3 s deterministic).
- **Empirical / hard / not claimed:** failure of learned shared weights on held-out targets is exact for those weight vectors, not a proof that no universal weight vector exists for the full dictionary; joint T211 2×2 and T101 tiny 2×2 exact feasibility is `HARD/UNKNOWN`; no lower bound against arbitrary larger/adaptive/other dictionaries, other neighborhoods, or non-linear potentials; no general ECDLP speedup or `O(n^(1/3))` claim.

## Audit note (`SCALAR_SPACE_DESCENT_AUDIT.md`, negative/stopped stands; corrections)

Rerun output substantive byte-identical,3.51s wall/3.28 printed vs4.29; graph
symmetry/degrees/ecc Delta22/27 ecc3; feature dims M54/60,compact25/26,tiny20/21,
point-only41/45; scalar-bit SAT107/107,227/227,H6-8; point-only k53 SAT H708;
planted controls/scalar-only UNSAT proof verified. Corrections:
1. "Held-out" counts include training targets. True non-training: point-only
   0/105; T211 tiny under G 0/224 (2/226 includes training pair); T101 2-target
   12/104; T101 2x2 6/104(G),9/104(2G). (Original summary 1/106,2/226,8/106,
   11/106 were inclusive.)
2. Bold summary calls T211 tiny(M21) "full-dictionary" weight; fix.
3. "Cross-target fitting requires essentially exhaustive training" not proved
   for full dictionary; only scalar-only UNSAT analytic. Stop rests memorization/
   vacuity + empirical non-generalization.
4. Point-only still uses hidden k53 for training; "removing hidden-label channel"
   wording wrong.
5. "Target-independent" should be "target-uniform" for Phi(z,Q) (values depend
   on public Q).
6. Generator sweeps use Q_t=[k]G_t so changing G changes Q; clarify.
7. feature_rows crashes at k=0(Q=O); sweeps use1..n-1, scalar-bit formula covers0.
8. C_training/restart failures/L-BFGS/z3/HiGHS/hill-climb not quantified or
   reproducible from delivered files; Sec205 "No hidden training omitted"
   overstated. No O(n^(1/3))/ECDLP claim.
