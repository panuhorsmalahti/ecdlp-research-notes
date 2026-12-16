# Dynamic / target-dependent factor bases: linear-algebra accounting and obstructions

**Status:** research note / negative option analysis (15 Dec 2026). No existing
workspace files modified. Companion exact toy: `dynamic_factor_bases_toy.py`,
output `dynamic_factor_bases_output.txt` (runtime ~1.4 s). No `O(n^(1/3))`
algorithm is claimed or obtained.

**Scope / curve family.** Prime field `F_p`, generic elliptic curve `E/F_p` of
prime order `n` (`p asymp n`, cofactor 1), `G` generator, `Q=[alpha]G`, fixed
arity `m`, signed `m`-sum `x`-coordinate factor base of size `B` (repetition
allowed in the toy; distinct-`x` Semaev is a special case). The objective is
practical non-Bernstein total `O(n^(1/3+o(1)))`. Conclusions below are
explicit-model linear-algebra / occupancy statements plus standard
random-support heuristics, not unconditional impossibility theorems about all
non-generic algebraic attacks.

**Verdict.** Letting the factor base `S_R` (or `F_R`) depend on the target `R`
can improve a *single-target* decomposition probability — trivially to 1 if the
rule is allowed to choose a subset containing a decomposition tuple, or via a
target-multiple set where `R=[3]R-[2]R`. It does **not** give a cheap common
log/linear-algebra system:

1. **Consistency is not the problem; unknown count is.** Rows from exact
   decompositions are always consistent with the true log vector. If `S_R`
   changes, every new point `P in S_R` that appears in a row introduces a new
   independent unknown log `lambda_P` unless its log is a known linear function
   of existing unknowns. Relations from different fresh bases are sparse rows
   on mostly disjoint columns.
2. **Rank condition.** For rows `a_r + b_r alpha = sum_i c_{ri} lambda_{P_i}`,
   `alpha` is determined iff `b` is not in the column space of the point-log
   coefficient matrix `A` (`rank([A|b]) > rank(A)`). If `A` has full row rank
   (fresh disjoint supports), `b in col(A)` always: no amount of fresh-base
   relation collection determines `alpha`.
3. **Reliable dependence needs rows comparable to the effective unknown set.**
   A left-null combination `y^T A=0` with `y^T b != 0` directly gives
   `alpha = -y^T a / y^T b`; its support uses `s` rows with every used point
   appearing at least twice, so `M_y <= m s/2`. For random `m`-uniform supports
   on an effective universe of size `K`, rank stays full until `S=Theta(K)`
   rows; then `M=Theta(K)` distinct unknowns are charged. A dynamic rule that
   reliably creates such cycles either saturates a small fixed universe (which
   is just a fixed factor base of size `K`) or manufactures a group relation
   among targets (equivalent to finding the DLP relation).
4. **Formal-identity / hiding traps.** Target-multiple bases have coverage 1
   but only tautological identities with zero `alpha` coefficient (toy).
   Scalar-dilated fixed bases `[c_R]F_0` keep `B` unknowns but merely transform
   the target to `[c_R^{-1}]R`; no coverage gain follows without a
   BSGS/target-multiple search. Fixed-universe dynamic selection just hides the
   full table/log cost of a fixed factor base of size `K`; best MITM totals at
   effective size `K` are `n^{4/5}` (`m=5`) and `n^{2/3}` (`m=6`), both worse
   than rho `n^{1/2}`. Fresh-per-attempt selection pays both unknown explosion
   and per-attempt table/search cost.
5. **Certificates do not amortize.** For each target-specific `S_R` the
   fixed-set certificate algebra `A_{S_R}` has dimension `B^m` and a different
   vanishing polynomial `g_{S_R}`; dense `Theta(B^m)` cost and MITM `B^3`
   baselines apply per attempt, with no common batch/CRT reuse across different
   `g_{S_R}`.

---

## 1. Fixed-base baseline and relation-row form

Let `F = {P_1,...,P_B}` be a fixed factor base (we may identify it with its
`B` x-orbits `S`; reps of `+-P_i` absorb signs). A relation attempt where
`R = [a]G + [b]Q = [a + b alpha]G` decomposes as

```
R = sum_{t=1}^m eps_t P_{i_t},      eps_t in {+1,-1}
```

gives the linear row over `F_n` (`n` prime):

```
a + b alpha = sum_i c_i lambda_i,    lambda_i = log_G P_i,
```

equivalently `sum_i c_i lambda_i - b alpha = a`. Row support on the point-log
columns is at most `m` (repeat terms combine). With `A` the row matrix on the
unknown point logs, `b` the column of `alpha` coefficients, and `a` the
constant vector:

**Lemma 1 (alpha determination; proved linear algebra).** The system is always
consistent with the true logs `(lambda, alpha)`. `alpha` is uniquely determined
by the rows iff `b notin col(A)`, i.e. `rank([A|b]) = rank(A)+1`. In that case
some `y` with `y^T A=0, y^T b != 0` satisfies `alpha = -y^T a / (y^T b)`.
If the rows of `A` are linearly independent (`rank(A)=S`), then
`col(A)=F_n^S` and `alpha` is never determined.

Fixed-base costs (`B=n^(1/6)`, `n=B^6`; `c_m` a constant):
`p_succ=min(1, c_m B^m/n)`. Need `B+1` generic independent rows:
`m=5: p=Theta(B^{-1})`, attempts `A_5=Theta(B^2)=n^{1/3}`;
`m=6: p=Theta(1)`, attempts `A_6=Theta(B)=n^{1/6}`. With generic MITM
(`m=5` 2+3: table `B^2`, per-target `B^3`; `m=6` 3+3: table `B^3`, per-target
`B^3`), total relation work is `B^2 * B^3 = B^5 = n^{5/6}` (`m=5`) and
`B * B^3 = B^4 = n^{2/3}` (`m=6`), memory `B^2`/`B^3`, sparse LA `O(B^2)`,
preprocessing pair/triple table `B^2`/`B^3`. Dense fixed-`S` unit certificates
cost `Theta(B^m)` per target (`B^5=n^{5/6}`, `B^6=n`), and recovery by MITM is
`B^3=n^{1/2}` per successful target. This reproduces the frontier record.

For an *effective fixed universe* of size `K` (same formulas with `B -> K`),
`p_K=min(1,c_m K^m/n)` and generic rows needed `Theta(K)`:
`T(K)=max(K, n/K^{m-1})`. With MITM per-target cost `K^3` (`m=5,6`):
`m=5` total `max(K^4, n/K)` minimized at `K=n^{1/5}` giving `n^{4/5}`;
`m=6` total `max(K^4, n/K^2)` minimized at `K=n^{1/6}` giving `n^{2/3}`.
Both exceed `rho=n^{1/2}`.

---

## 2. Models of target-dependent factor bases

Let `X = {x-orbits of E(F_p)}` (`|X|=(n-1)/2`). `S_R` is chosen after seeing
`R` by a public deterministic rule (or random rule re-sampled per attempt).

| Model | Definition | Log status of used points |
|---|---|---|
| M0 fixed | `S_R=S_0`, `|S_0|=B` | `B` shared unknowns; rows accumulate |
| M1 interval near `x_R` | `B` x-orbits nearest (integer or cyclic) to `x_R`, excluding `x_R` | generally fresh unknowns; local overlap only if targets close |
| M2 translated / dilated interval | shifted window `x_R+1,...`; affine `x -> c x_R + d` then interval; group dilation `[c_R]F_0` with known `c_R` | x-affine: fresh; group dilation: `c_R lambda_i`, same `B` unknowns |
| M3 rational-function-dependent | `{P : phi(x(P), x_R) in I}` or fibre of rational `phi_R` | fresh unless `phi` is induced by scalar multiplication/isogeny |
| M4 target-specific curve | `C_R` with map `pi_R: C_R -> E`, divisor decomposition pulling to `R` | fresh pullback points unless homomorphic/target-derived; fixed cover family already tested negative |
| M5 random subset per attempt | `S_j` uniform random `B`-subset, independent each attempt | fresh unknowns almost surely |
| M6 target-multiple | `{[k]R : k=2,...,B+1}` or rational target-derived multiples | logs are known multiples of `log R=a+b alpha`; formal identities |
| M7 oracle/dynamic tuple | choose `S_R` containing an arbitrary `m`-tuple summing to `R` (pick `m-1` points, set last `=R-sum`) | success probability 1, `m` fresh unknowns per row; zero accumulation |

M7 shows why "decomposition probability" alone is meaningless: arbitrary
target-dependent choice makes it 1 at `O(m)` group-operation cost. M6 shows why
"coverage 1" alone is meaningless: every relation is a formal identity in
`log R`. The only models that preserve a common accumulating system are M0 and
the group-dilation subcase of M2 (plus homomorphic subcases of M3/M4, which
reduce to fixed-base/formal transformations).

---

## 3. Unknown-count and rank obstructions

### 3.1 Sparse-support facts (proved)

Let `S` rows use a set `U` of `M` distinct point-log unknowns; each row has at
most `m` nonzero point coefficients after combining repeated points.

* **(F1)** If `y^T A=0` with `y^T b != 0`, let `s` be the number of rows in the
  support of `y` and `U_y` the points appearing in those rows. Every point in
  `U_y` must receive at least two nonzero contributions from the `s` rows
  (otherwise its column cannot cancel), hence `M_y = |U_y| <= m s / 2`.
  Trivially `s >= 2`; for `m=2` a non-formal cycle needs at least 3 rows/points
  in the usual triangle pattern (and any such exact cycle with `y^T b != 0`
  immediately yields `alpha`).
* **(F2)** Disjoint fresh supports: if the `S` rows have pairwise disjoint
  point supports, `rank(A)=S`, so `b in col(A)` and `alpha` is undetermined for
  every `S`. This is exactly M5 random resampling / M7 arbitrary tuples when
  points are not reused.
* **(F3)** Rank deficit is required: `rank(A) < S`. Any full-row-rank set of
  rows is useless no matter how many successes it has.

### 3.2 Unknown growth and cycles (heuristic but standard)

For random `m`-subsets of an effective universe of size `K`, the coefficient
matrix `A` has full row rank until a cycle/2-core appears; reliably (constant
probability, let alone `1-o(1)`) this needs `S=Theta(K)` rows and touches
`M=Theta(K)` distinct points. If each successful row introduces points not
previously used and the universe is the whole curve/`X`, then `M=Omega(min(mS,
X))`, so `S << M` for all relevant `S`; a lucky short cycle has probability
`~S^l/K^l` (finite-small-`K` artifact only). If a rule tries to force overlaps,
it must reuse a small point set — i.e. an effective fixed factor base — and
the rows are just fixed-base relation rows for that set.

**Cost template.** For a dynamic rule, let `T` be attempts, `S` successes,
`p_dyn` the per-attempt success probability, `C_atk` decomposition/recovery
cost per attempt, `M` distinct point-log unknowns appearing, and `K_eff` the
total effective universe used (including search structures). Work is

```
W = preprocess(rule, K_eff) + T * C_atk + LA(M) + per_target_target_work
    + verification/table cost,
T = S / p_dyn,    S >= rho_rank(M)  (S=Theta(M) generic; rho_rank=rank(A)+1).
```

Without overlap `M=Theta(mS)` so no `S` satisfies `S>=rho_rank(M)`; with
effective universe `K_eff=Theta(B)` fixed, `M<=K_eff` and the best case is M0
at size `K_eff`, whose MITM totals are `>rho` above. If `K_eff` grows as
`Theta(B*S)` (random fresh bases), one needs `S=Theta(K_eff)`, impossible
unless `S` saturates the whole curve (`S~n/2`).

### 3.3 Consequence for dynamic choice

Target-dependent selection cannot simultaneously have:

* high success probability per attempt (requires selecting points tailored to
  `R`, hence fresh points/unknowns or all of `X`),
* a common set of `M` unknown logs small enough that `Theta(M)` rows and
  `M`-sized LA/table work fit the `n^{1/3}` total budget, and
* per-attempt search/certificate cost inside budget.

If it picks fresh points, unknown count grows faster than rows (F1–F3). If it
picks from a small shared set, it is a fixed factor base and returns to §1. If
it picks points whose logs are functions of `R`'s log, it is formal/target
transform (M6/M2 dilation). If it is an arbitrary tuple generator (M7),
coverage 1 is achieved by paying `m` fresh unknowns per row and never
accumulating. Thus dynamic choice does not escape the fixed-set bounds; it
either hides a full-table/full-log cost at effective size `K` or violates the
common-system requirement.

---

## 4. Per-model costs and obstructions

### 4.1 M1 interval near `x_R`
*Relative cost at `B=n^{1/6}` (if a decomposition oracle/certificate existed):*
rule construction per attempt `O(B log p)` (scan/sort nearby x-values; can be
maintained by sorted list/bucket); pair/triple table cannot be reused because
`S_R` changes, so naive MITM recomputes `O(B^2)` table (`m=5`) or `O(B^3)`
(`m=6`) per attempt, multiplying attempts `B^2` (`m=5`) or `B` (`m=6`) by an
extra `B^2`/`B^3` factor; even reusing one table per target only helps that
target's own row, not other rows.
*Unknowns:* each successful row uses `m` points drawn from `S_R`; for large
`B` and targets spread over `X`, supports are disjoint from previous targets
until neighborhoods overlap; `M` grows `~mS` (or saturates at `|X|`), so
`rank(A)=S` full row rank until `S=Theta(|X|)`. To force overlap one must
choose all relation targets in a small `x`-interval of width `O(B)`, which
costs `n/B` factor in target sampling probability: if targets are restricted
to an interval of width `L=O(B)`, only `O(L/p)=O(B/p)` of `R=aG+bQ` fall
there; `p_succ` relative to all attempts drops by that factor, cancelling any
local coverage gain.
*Certificate cost:* for each attempted target `R`, the unit/reachability
certificate is in `A_{S_R}` of dimension `B^m` with a new `g_{S_R}`; no batch
CRT across `R` (different moduli); per-attempt dense cost `Theta(B^m)`, MITM
`B^3`. No amortization.
*Toy (A):* exact coverage on T101/T211/T1009 (`B=2..5`, `m=2,3`) shows only
small constant/fluctuation differences: `near_excl` exceeds the fixed-random
control maximum in 8/18 rows, mostly `m=2` (e.g. T101 `B=5,m=2`: 0.491 vs
random mean 0.401, max 0.472; T211 `B=4,m=2`: 0.177 vs mean 0.136, max 0.142),
while `m=3` is generally below controls and T1009 `B=2,3` matches controls.
No scaling advantage; even a constant coverage boost leaves the unknown-count
obstruction above.

### 4.2 M2 translated / dilated intervals and group dilations
*Affine-`x` window (field translation/dilation of `I`):* fresh points exactly
as M1; rules like shifted window after `x_R` can have worse coverage (toy),
and rule construction is cheap but tables/certificates are per-target. No
common log algebra.
*Group dilation `[c_R]F_0` with known scalar `c_R`:* logs are `c_R lambda_i`,
so the `B` unknowns are shared and rows accumulate. But decomposition of `R`
in `[c_R]F_0` is equivalent to decomposition of `[c_R^{-1}]R` in the fixed base
`F_0`. A deterministic rule `c_R=f(x_R)` maps uniform `R` through
`R -> [f(x_R)^{-1}]R`; without a special algebraic bias this is a scrambled
target, not a coverage gain; if `c_R` is chosen to move `R` into the
decomposable set `D=mF_0`, that is exactly searching scalar multiples `kR in D`
(BSGS/Kangaroo/target-multiple problem), costing `~1/p_D` scalar-multiple
checks or a `D`-size table (`|D|=O(B^m)` capped `n`), i.e. the same occupancy
`p_D=O(B^m/n)` and no exponent gain. If `c_R` depends on target coordinates
through a low-degree rational map, proving an average coverage gain would
require showing a nonuniform image distribution for `R->[1/f(x_R)]R`; no such
mechanism is known, and the target-multiple subcase below is purely formal.

### 4.3 M3 rational-function-dependent sets
If `S_R={P: phi(x(P),x_R) in I}` for a rational `phi_R` not induced by an
endomorphism/isogeny/scalar map, points in `S_R` are generic curve points whose
logs are fresh unknowns; the accounting of §3 applies. Solving for the
on-curve roots of `phi` per target may cost `O(B)` field ops per target (fine)
but does not produce decomposition rows; any exact relation is a genuine group
relation among fresh point logs. If `phi` is target-derived via scalar
multiplication (`x([k]R)`), see M6 (formal identity). If `phi` is a fixed
low-degree map independent of `R` (or depends on `R` only by scalar dilation),
we are in fixed structured factor-base / interval families already scanned in
the workspace with no coverage advantage over random controls
(`INTERVAL_FACTOR_BASE_AUDIT.md`, `COSET_INTERVAL_FACTOR_BASE_AUDIT.md`).

### 4.4 M4 target-specific algebraic curve
Let `C_R` (genus `g`, map `pi_R:C_R -> E`) be chosen after `R`, with a divisor
decomposition on `C_R` whose pushforward is `R = sum eps_t P_t`, `P_t in E`.
Three cases:
1. `C_R` is a translate/isomorphic copy of a fixed cover family (`C_0` with
   fixed map): equivalent to fixed cover factor base; the workspace genus-2
   and genus-4 cover toys already give negative cost models `n^{4/3}-n^{3/2}`
   and `n^{8/5}-n^2` (sparse/dense), worse than rho; target translation just
   shifts the divisor, no new generic coverage.
2. `C_R` varies non-homomorphically with `R`: points `P_t=pi_R(Q_t)` are
   generic points of `E`; unless their logs are known functions of `R` and
   fixed unknowns, each is a fresh unknown log. Per-attempt construction of
   `C_R`, divisor arithmetic, Cantor/Jacobian arithmetic and decomposition
   search add cost per target; the relation row is still an `m`-point relation
   on fresh unknowns (F1–F3). If a rule can directly choose `Q_t` to hit `R`,
   it is M7 (fresh unknowns, no accumulation).
3. Homomorphic/target-derived case: `C_R` is an isogeny/endomorphism/twist
   image of `E` or a fixed cover; pullback logs are linear combinations of
   fixed logs or of `log R=a+b alpha`. Any relation using only `R`-derived
   points is a formal identity (see M6); relations using fixed-base logs reduce
   to fixed-base/coset methods already bounded at `>=rho`.
No concrete construction of a target-specific curve with cheap generic
decomposition and a shared small log system is supplied; any such claim must
exhibit the curve family, the pullback point logs in terms of `O(B^{1+o(1)})`
shared unknowns, and per-attempt cost inside the cube-root budget.

### 4.5 M5 random subset re-sampled per attempt
At `B=n^{1/6}`, per-attempt success probability is `p~c_m B^m/n` (fixed-size
random subset, independent of target); attempts per success `~1/p`
(`B` for `m=5`, `~1` for `m=6`). But supports are fresh almost surely: after
`S` successes, `M_used ~ min(|X|, mS)` distinct logs and `rank(A)=S` (full row
rank), so `b in col(A)` always; by F2 no `S<|X|/m` set of fresh rows determines
`alpha`. To have a reliable cycle one needs `S=Theta(|X|)=Theta(n)` rows
(even ignoring decomposition cost), giving `T~S/p`: for `m=5` `n * B = n^{7/6}`;
`m=6` `n`; far worse than rho. If one instead logs all points in every
`S_R`, unknown count `~SB` grows faster than rows, even worse. Tables are
rebuilt per attempt (`B^2`/`B^3`), adding another factor. Toy C (T101, `B=3`,
`m=2`, 20 successes, 8 seeds) shows `M_used` mean 24.5 (range 20-29), `rank(A)`
full in most runs; 4/8 had a lucky finite-universe cycle and recovered `alpha`
(verified), the other 4 did not—confirming finite-small-`K` luck, not a
scalable mechanism; all 160 rows verified.

### 4.6 M6 target-multiple base `S_R={x([k]R): k=2..B+1}`
For any `R != O`, `R=[3]R-[2]R` is a signed 2-sum using two members of `S_R`
(`B>=2`), so x-coverage is 1 (toy B: 53/53 x-orbits, both `B=2,3`, all 106
decompositions checked). Every relation using only points `[c_i]R` has
`lambda_{[c_i]R}=c_i log R` (up to canonical y sign `delta_i=+-1`), and the
decomposition equality enforces `sum eps_i delta_i c_i == s (mod n)` for
`sum eps_i P_i = sR`; substituting into
`sum eps_i lambda_i = s(a+b alpha)` gives an identity with residual coefficient
`(sum eps_i delta_i c_i - s)=0` on `log R` and hence zero on `alpha`
(toy B: max residual 0). If one instead treats each `[c_i]R` as a new unknown
log in a flat system, the point logs are linearly tied to `alpha`; eliminating
them collapses every decomposition to `0=0`. Target-specific multiples thus
illustrate the exact sense in which dynamic coverage can be high while
information is zero.

### 4.7 M7 arbitrary target-dependent tuple / "decomposition oracle"
If `S_R` may contain any `m` points summing to `R`, choose `P_1,...,P_{m-1}`
fresh and set `P_m=R-sum P_i`: decomposition cost `O(m)` group ops, success
probability 1. Every row then has `m` fresh unknowns (or `m` points whose logs
are fresh); supports are disjoint unless deliberately reused. If reused across
rows, the shared points form an effective fixed factor base `U`; the row set is
linear algebra on `U`, and a left-null `y` with `y^T b != 0` yields `alpha`
directly—constructing one is exactly solving the DLP relation. There is no
middle ground in the accounting: the rule either pays fresh unknowns or
secretly maintains a fixed universe of size `K` with fixed-base costs.

---

## 5. Certificates / rejection under dynamic bases

For a fixed set `S`, `INCONSISTENCY_CERTIFICATES_OPTION.md` proves the exact
unit/Nullstellensatz formulation in `A_S=F_p[x_1,...,x_m]/(g_S(x_1),...,g_S(x_m))`,
`dim A_S=B^m`, minimal certificate degree `Delta_T+deg U_T`, and dense
`Theta(B^m)` Macaulay/quotient cost (with audit qualifications: no universal
`Omega(B^m)` decision lower bound, sparse/batch statements heuristic). With a
target-dependent `S_R`, the same theorem applies to the *chosen* `S_R` for that
target: the algebra is `A_{S_R}`, dimension `B^m`, with a fresh
`g_{S_R}(X)=prod_{s in S_R}(X-s)`. Therefore:

* each attempted target pays its own `Theta(B^m)` dense certificate or MITM
  `B^3` search; no single `g_S` is shared, so Macaulay/batch CRT compression
  across attempts does not apply;
* choosing `S_R` after `R` to make `F_T` vanish at a known grid point is
  precisely finding a decomposition tuple (M7), not a rejection certificate;
  choosing `S_R` to contain `x_R` creates trivial self/cancellation patterns
  (e.g. `R+(-R)`/repetition) and tautological rows, not a bounded decomposition
  of `R` by distinct non-target factor-base points;
* rejection budget at `m=5` is `C_rej<=B^{o(1)}`, and recovery budget
  `C_rec<=B^{1+o(1)}`; dynamic labels do not change the search problem sizes
  (`B^m` dense / `B^3` MITM) per attempt.

---

## 6. Toy checks (exact, reproducible)

Files: `dynamic_factor_bases_toy.py`, `dynamic_factor_bases_output.txt`
(`~1.4 s`, pure stdlib; fixtures T101 `p=101,n=107`, T211 `p=211,n=227`,
T1009 `p=1009,n=1013`; prime order verified; all outputs exact).

1. **Coverage (Experiment A, 18 rows).** Exact signed `m`-sum coverage
   fraction over all x-orbits for fixed random B-subset controls (80/50/20
   controls for T101/T211/T1009), fixed first-B subset, target-near interval
   `near_excl`, and shifted window `window_after`. `near_excl` beats the
   fixed-random max in 8/18 rows, mostly `m=2`, with small gaps; `m=3` is
   generally below controls; T1009 `B=2,3` matches controls. Example
   T101 `B=5,m=2`: fixed random mean 0.401 [0.302,0.472], `near_excl=0.491`,
   `window_after=0.415`; T101 `B=4,m=3`: mean 0.648 [0.415,0.792],
   `near_excl=0.623`, `window_after=0.604`; T211 `B=2,m=3`: mean 0.069
   [0.044,0.071], `near_excl=0.018`. Conclusion: no systematic/scaling
   coverage escape on these fixtures; even a constant gain cannot fix the
   unknown-count obstruction.
2. **Target-multiple formal identities (Experiment B).** T101, `B=2,3`, `m=2`:
   coverage 53/53 both; all 106 found decompositions verified as exact signed
   point sums; `scalar_sum - s mod n = 0` in every case, i.e. residual
   coefficient on `log R` (and `alpha`) is 0. High coverage, zero information.
3. **Exact row/unknown accounting (Experiment C).** T101, `B=3`, `m=2`,
   dyn primes `n=107`: fixed base `S_0=xs[:3]` reaches 4 successes in 56
   attempts with `M_used=3`, `rank(A)=3`, `rank([A|b])=4`, `alpha` determined
   and recovered as 37 (matches true `alpha=37`, verified point equations).
   With 20 successes per run over 8 seeds:
   * `near`: attempts mean 97.4 [64,118]; `M_used` mean 11.6 [9,13];
     `rank(A)` mean 8.6; `rank([A|b])` mean 9.6; determined 8/8, recovered
     `alpha=37` 8/8; 160/160 rows verified. Here the small 53-orbit toy lets
     local windows reuse points/cycles after ~20 rows; it uses 20 rows and
     ~12 unknowns to recover what a fixed 3-point base recovers with 4 rows
     and 3 unknowns, and still costs ~97 attempts vs 56 (on this seed).
   * `randtarget`: attempts mean 106.0 [85,141]; `M_used` mean 24.5 [20,29];
     `rank(A)` mean 19.1; `rank([A|b])` mean 19.6; determined 4/8 (lucky
     finite-universe cycles), and `alpha=37` recovered/verified in those 4/8
     determined runs; 160/160 rows verified. Unknowns grow nearly two per
     success; no reliable rule-accumulation.

The toy is exact for these tiny fixtures and does not test `m=5/6` or
cryptographic `B`; its role is falsifiable check of (i) coverage non-advantage,
(ii) formal-identity residual zero, and (iii) the unknown/rank accounting
(`rank([A|b])>rank(A)` iff determined; recovery verified).

---

## 7. Proved vs heuristic/empirical, and falsifiable requirements

**Proved / exact.**
- Relation-row form, consistency with true logs, and Lemma 1
  (`alpha` determined iff `b notin col(A)`; left-null recovery formula).
- F1 support/incidence bound (`M_y <= m s/2` for a non-formal left-null
  combination), F2 disjoint-support full-row-rank obstruction, F3 necessity of
  `rank(A)<S`.
- Fixed-base and effective-universe occupancy/MITM cost formulas (given
  `p=min(1,c_m B^m/n)` occupancy and generic rank assumptions for the baseline).
- Per-target certificate dimension `B^m` and non-amortization across changing
  `g_{S_R}`; formal identity residual zero for target-multiple bases.
- Toy exact coverage, decomposition verification, row rank/alpha recovery
  checks on T101/T211/T1009.

**Heuristic / model-qualified / not proved.**
- Random-support cycle threshold `S=Theta(M)` and rank=min(S,M) for random
  sparse matrices over large prime fields: standard random-matrix/hypergraph
  heuristic; exact constants depend on `m`, field size, and rule geometry.
- Claim that target-near intervals have no asymptotic coverage advantage:
  supported by tiny exact checks and lack of algebraic mechanism, not a theorem
  for all curves/rules. A structured rule with a constant-factor coverage gain
  does not affect the exponent obstruction in §3.
- No unconditional lower bound against all target-specific algebraic curves /
  non-generic mechanisms; M4 lists the required shared-log structure for a
  counterexample and no such construction is known.
- `O(n^(1/3))` remains open/unobtained; no claim is made.

**Falsifiable requirements for any claimed dynamic-FB improvement.**
A candidate must specify: (a) curve family/assumption (prime-order generic or
special), (b) rule `S_R` and its per-attempt construction cost, (c) a
decomposition/recovery/rejection algorithm with exact cost per attempt,
(d) the common unknown set `U` (distinct point logs) and row count `S` showing
`rank([A|b])>rank(A)` with `S=|Theta(M)|` or explicit cycle, and (e) totals
`preprocess + attempts*C_atk + LA(M)` versus `n^{1/3}`/rho. A rule that merely
raises coverage with fresh points, or uses target-multiple/formal or
scalar-dilated fixed bases, fails (d)/(e). No such candidate is supplied here.

## Audit note (`DYNAMIC_FACTOR_BASES_AUDIT.md`)

Audit: PASS with minor corrections; rank criterion, sparse-support bounds,
effective-universe costs n^{4/5} (m=5), n^{2/3} (m=6), formal-identity check,
and toy results verified (toy rerun matches output ~1.18s internal/3.81s wall).
Corrections: randtarget rank(A) full in exactly 4/8 runs (not "most"), unknowns
grow ~1.23/success (not "nearly two"); the 8th near-above-control row is T1009
B=2,m=3 (9/506 vs 8/506 max), so T1009 does not fully match controls (7/8 are
m=2); F1/F2 need nonzero-support/non-collision qualifiers; group target-
translates/affine bases omitted shared-log model reduces to fixed-base/
target-multiple search no exponent gain; dense Theta(B^m) certificate cost is
representation dimension/dense-model cost not universal lower bound; latent
toy fixture T211/T1009 Q=None due alpha=None unused in A/B/C no output effect.
Scope appropriate: non-generic target-specific curves not ruled out; no ECDLP
or O(n^(1/3)) claim.
