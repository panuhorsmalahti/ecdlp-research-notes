# Multi-target bounded decomposition: shared preprocessing, relations, and honest all-target accounting

**Scope and status (15 Dec 2026).** Research note; no existing files modified.
Companion exact accounting/rank toy: `multi_target_decomposition_toy.py`,
output `multi_target_decomposition_output.txt` (stdlib only, <1 s; **not** an
ECDLP solver and not a curve simulation).

**Curve/parameter family.** Prime field `F_p`, generic elliptic curve `E/F_p`
of prime order `n` (`p asymp n`, cofactor 1), fixed generator `G`, and `K`
independent targets `Q_j=[alpha_j]G`, `1<=j<=K`, with `K=n^kappa`,
`0<=kappa<=1` (duplicate targets can be deduplicated). Fixed random-like
factor base of `B=n^beta` signed `x`-orbits (or points; constants only),
fixed arity `m in {5,6}`, signed `m`-sum bounded decomposition, `tilde-Theta`
suppresses constants and `n^{o(1)}` factors. `P` denotes preprocessing work,
`Q` per-target online query work, and table/advice memory is charged as work.
Bernstein-Lange-style distinguished-point precomputation is **excluded**; any
alternative concealing super-cube-root setup/table is likewise excluded from
the total-time objective.

**Verdict.** Multi-target sharing is real for *per-target average* and
*online* cost, but it does **not** reduce total expected work below the
single-target table optimum or the generic multi-target floor. In the shared
generic `j`-sum table model:

```
single target (worst-case standalone):  E_1 = min_{j<=m} j/(2j-1)
                                               = 5/9 (m=5), 6/11 (m=6)
all K targets:                          E_all(kappa) = max(E_j, (1+kappa)/2)
per-target average:                     E_avg = E_all - kappa
online query per target (at E_all):     q_on  = min((j-1)/(2j-1), (1-kappa)/2)
```

For `m=6` (`j=6`): `E_all=6/11` for `kappa<=1/11`, then `(1+kappa)/2`.
For `m=5` (`j=5`): `E_all=5/9` for `kappa<=1/9`, then `(1+kappa)/2`.
Thus all-target total is never below `rho=n^{1/2}` (indeed never below
`n^{(1+kappa)/2}`) and is `n^{2/3}` at `K=n^{1/3}`. At `K=n^{1/3}` the
per-target average and online query can both be `n^{1/3}`, but only because
`K*n^{1/3}=n^{2/3}` total work is paid. A single target with online `n^{1/3}`
requires setup/table at least `n^{2/3}` (generic tradeoff), hence total at
least `n^{2/3}`, not `n^{1/3}`. No practical non-Bernstein total
`O(n^{1/3+o(1)})` algorithm is obtained or claimed.

Status labels below: **proved in model** (linear algebra or generic/table
accounting), **conditional** (generic-group/6SUM/3SUM-indexing conjectures),
**heuristic** (random-support occupancy), not unconditional impossibility for
arbitrary non-generic algorithms.

---

## 1. Relation accounting: pooling saves log-building rows, not total work

A successful decomposition attempt for `R=Q_j+[u]G` (`u` known) is a row

```
sum_{i=1}^B c_i lambda_i - alpha_j = u   (mod n),     lambda_i=log_G(P_i),
```

with at most `m` nonzero point coefficients `c_i`; an ordinary relation from
`R=[u]G` has no `alpha_j` coefficient. There are `B+K` unknown logs
`lambda_i,alpha_j`.

**Lemma 1 (rank/success count; linear algebra, generic supports).**
Pooled target-derived rows determine all `lambda` and `alpha` only when the
row matrix has rank `B+K`; for random sparse supports this needs at least
`B+K` successful relations (and `B+K+o(1)` suffice). After eliminating each
`alpha_j` by subtracting two rows of the same target (or keeping one anchor
row per target), the remaining system is `B` equations in the `B` point logs;
sparse linear algebra costs `tilde-O(B^2)` independently of `K`, followed by
`O(mK)` anchor back-substitutions. Solving each target independently without
sharing would require `K(B+1)` successful relations.

Hence sharing saves

```
B+K   versus   K(B+1)   successes,     saving factor ~ B for K >> B,
```

and shares one `B x B` linear-algebra solve. This is a genuine amortization of
the `B` log-building relations, but the pooled count still contains `B` (so
`B+K>=B` for every `K>=1`) and grows with `K`. With per-attempt success
probability

```
p_m(B) = min(1, c_m B^m/n) = n^{-a_m(beta)},  a_m(beta)=max(0,1-m beta),
```

expected attempts for all targets are

```
A_all = (B+K)/p_m(B) = n^{max(beta,kappa)+a_m(beta)}.
```

At fixed `beta=1/6`: `m=5` is sparse (`a=1/6`), `A_all=(B+K)n^{1/6}`; `m=6`
is saturated (`a=0`), `A_all=B+K`. Sharing never decreases `A_all` for a
given `B`, `K` below the single-target `B+1` count.

**Target-target collision reuse.** An alternative replaces `K-1` of the
target-specific decompositions by generic relations among targets: run random
walks from the `K` targets and detect cross-target collisions
`Q_i+[u]G=Q_j+[v]G`, giving `alpha_i-alpha_j=v-u`. A connected collision
graph (spanning tree of `K-1` edges) plus one decomposed anchor target
determines all targets. Birthday occupancy gives `tilde-Theta(sqrt(K n))`
group steps for `K` targets (`K<=n`), including polylog connectivity overhead.
The resulting protocol costs one single-target log system (`B+1` successful
decompositions) plus `tilde-O(sqrt(K n))`; this is the "multi-target rho
premerge" alternative analyzed in §4.

**Toy control.** Over `F_1000003`, `B=8`, `K=4`, `m=6`, 40 deterministic seeds:
pooled `B+K=12` sparse rows have full rank 40/40 and recover all logs/alphas;
`B+K-1` rows are deficient 40/40; ordinary-only rows cannot determine `alpha`
40/40; omitting one target anchor is deficient 40/40. Exact counts show the
pooled-vs-naive savings (`B=8,K=4`: 12 vs 36; `B=16,K=256`: 272 vs 4352).

---

## 2. Generic shared `j`-sum table: single-target baseline

Build one target-independent table of signed `j`-sums of the factor base,
`1<=j<=m` (in optimal ranges `j>=2`, `j beta<=1`), at time/memory `B^j`.
For a query target, scan complementary `(m-j)`-sums in random order and test
membership in the table.

* Sparse regime (`m beta<=1`): success probability per attempt `p=B^m/n`;
  a failed attempt scans `B^{m-j}` candidates; work per successful relation
  `B^{m-j}/p = n/B^j`.
* Saturated regime (`m beta>=1`): a random target has many representations;
  expected scanned candidates until the first hit is `n/B^j` (cap at 1 when
  `j=m` and `B^m>=n`).

Thus per successful relation the scan work is `W_j = n^{1-j beta}` in the
optimal/sub-`n` range (and `O(1)` at saturation for `j=m`). For single target
`K=1` (`B+1` successes):

```
T_1(B) = tilde-Theta( B^j + B*n/B^j + B^2 )
       = tilde-Theta( B^j + n/B^{j-1} + B^2 ).
```

Balancing `B^j` with `n/B^{j-1}` gives `beta=1/(2j-1)` and exponent
`E_j=j/(2j-1)` (`B^2` is dominated for `j>=2`). Full-table values:

| `m` | `j=2` | `j=3` | `j=4` | `j=5` | `j=6` | best |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 2/3 | 3/5 | 4/7 | **5/9** | - | **5/9 ≈ 0.5556** |
| 6 | 2/3 | 3/5 | 4/7 | 5/9 | **6/11** | **6/11 ≈ 0.5455** |

For `m=6` this reproduces the known fixed-`m=6` table exponents
`3/5,4/7,5/9,6/11`; `6/11>rho=1/2`, so Pollard rho still wins single-target.
Fixed `beta=1/6` is not optimized: `m=6` 3+3 MITM (`j=3`) has table `B^3`,
`W=n/B^3`, attempts `B+K` (saturated), total
`max(2/3, kappa+1/2)`; `m=5` full 5-sum table (`j=5`) is sparse, total
`max(5/6, kappa+1/6)`, online `n^{1/6}` per target, but table `n^{5/6}`.

---

## 3. All-target cost with shared table and relations

With `B+K` pooled successes, total scan work is `(B+K)*n/B^j`. Including the
shared table and shared sparse LA:

```
T_all(B,K) = tilde-Theta( B^j + (B+K)*n/B^j + B^2 + K ).
```

In exponent form (`j>=2`):

```
f_j(beta,kappa) = max( j beta,  1 + max(beta,kappa) - j beta,  2 beta )
                = max( j beta,  1 + max(beta,kappa) - j beta ).
```

Its exact minimum over `beta` is:

```
beta* = 1/(2j-1),             E_all=j/(2j-1),    if kappa <= 1/(2j-1)  (K<=B),
beta* = (1+kappa)/(2j),       E_all=(1+kappa)/2,  if kappa >= 1/(2j-1)  (K>=B),
E_all^{(j)}(kappa) = max( j/(2j-1), (1+kappa)/2 ).
```

Derivation: if `K<=B`, `max(beta,kappa)=beta`, balance `j beta = 1-(j-1)beta`;
if `K>=B`, `max=kappa`, balance `j beta = 1+kappa-j beta`. Since
`(1+kappa)/2 >= j/(2j-1)` iff `kappa>=1/(2j-1)`, the two branches join at
`K=B` (in exponent). At the optimum the table exponent is `j beta* = E_all`;
the per-target average exponent is

```
E_avg(kappa) = E_all - kappa = max( j/(2j-1) - kappa, (1-kappa)/2 ).
```

The online one-success query cost after shared logs are available, using the
total-optimal table, is

```
q_on(kappa) = min( (j-1)/(2j-1), (1-kappa)/2 ).
```

For `K<=n^{1/(2j-1)}` the optimal table is the single-target table (`B` fixed)
and online is `W_j=n^{(j-1)/(2j-1)}`; for larger `K` the table grows as
`B^j=n^{(1+kappa)/2}` so each target's expected scan/attempt cost falls to
`n^{(1-kappa)/2}`, while table+scan total grows as `n^{(1+kappa)/2}`.

**Same envelope via target-target rho premerge.** Take the single-target
optimal table (`P=B^j+B n/B^j`, exponent `E_j`) and obtain the other `K-1`
target relations by `tilde-O(sqrt(K n))` target-target collisions plus one
anchor decomposition. Total exponent is `max(E_j,(1+kappa)/2)`, identical to
`E_all`. The difference is advice/table size: the table can stay at
`n^{E_j}` (e.g. `n^{6/11}` for `m=6`) instead of growing to
`n^{(1+kappa)/2}` (e.g. `n^{2/3}` at `kappa=1/3`). The tradeoff is intrinsic:
at fixed `B`, dedicated `K`-fold decomposition work has exponent
`kappa+1-j beta`; rho premerge has exponent `(1+kappa)/2`; rho wins exactly
when `j beta < (1+kappa)/2`, i.e. when the table is smaller than
`sqrt(K n)`.

**Table of the envelope (best full table).**

| `kappa` | `K` | `m=5` (`j=5`) `E_all` / `E_avg` / `q_on` | `m=6` (`j=6`) `E_all` / `E_avg` / `q_on` | generic floor `(1+kappa)/2` |
|---:|---:|---:|---:|---:|
| 0 | 1 | 5/9 / 5/9 / 4/9 | 6/11 / 6/11 / 5/11 | 1/2 |
| 1/9 | `n^{1/9}` | 5/9 / 4/9 / 4/9 | 5/9 / 4/9 / 4/9 | 5/9 |
| 1/6 | `n^{1/6}` | 7/12 / 5/12 / 5/12 | 7/12 / 5/12 / 5/12 | 7/12 |
| 1/5 | `n^{1/5}` | 3/5 / 2/5 / 2/5 | 3/5 / 2/5 / 2/5 | 3/5 |
| **1/3** | **`n^{1/3}`** | **2/3 / 1/3 / 1/3** | **2/3 / 1/3 / 1/3** | **2/3** |
| 1/2 | `n^{1/2}` | 3/4 / 1/4 / 1/4 | 3/4 / 1/4 / 1/4 | 3/4 |
| 1 | `n` | 1 / 0 / O(1) | 1 / 0 / O(1) | 1 |

The `m=5` threshold is `kappa=1/9`; the `m=6` threshold is `kappa=1/11`
(rows in between are shown at 1/9, where both already use the generic branch).
Other `j` values give larger `E_j` and never improve `E_all` when optimized
(they can only change constants or suboptimal fixed-`beta` online/table
tradeoffs).

---

## 4. Which bottlenecks sharing changes (and which it does not)

1. **Preprocessing/table.** Built once; average share falls as `P/K`, total
   does not. Small `K`: total stays at single-target `E_j`. Large `K`:
   balancing table with `K` scans costs `sqrt(K n)` total, not less. Keeping
   the single-target table plus rho premerge avoids growing advice but leaves
   the same total exponent.
2. **Attempts/relations.** Pooling drops `K(B+1)` to `B+K` successes and
   shares log-building; rho premerge drops target-specific decompositions from
   `K` to `1` at cost `tilde-O(sqrt(K n))`. Total successes/work never fall
   below `B` enough to reduce the total exponent below `E_j`; for `K>>B` the
   `K` target term or generic rho floor dominates.
3. **Linear algebra.** One `tilde-O(B^2)` solve instead of `K`; average
   `B^2/K`, total unchanged and dominated by `B^j`/scan at the optimum.
4. **Per-target queries.** After shared logs/table, one successful
   decomposition solves a target. At `kappa=1/3` online can be `n^{1/3}`,
   but the table/scan total is `n^{2/3}`. For small `K`, optimal total-table
   online is still `W_j=n^{(j-1)/(2j-1)}` (`m=6,j=6`: `n^{5/11}`;
   `m=5,j=5`: `n^{4/9}`), and the target's share of setup is additional.
5. **Worst-case single-target total vs all-target average.** A specified
   single target must pay the setup itself unless a free reusable table is
   assumed. Its standalone total exponent is `E_j` in this model
   (`6/11` for `m=6`, `5/9` for `m=5`), `>rho`. The fact that
   `E_avg=E_all-kappa` can equal `1/3` at `kappa=1/3` is an average over
   `K=n^{1/3}` targets (`K*n^{1/3}=n^{2/3}` total), not a single-target
   total. For `K<n^{1/3}`, even the generic average floor
   `(1-kappa)/2` is `>1/3`; for `K>n^{1/3}`, average can be `<1/3` but total
   is `>n^{2/3}`.
6. **"Any one of K" vs "all K" targets.** Stopping at the first solved target
   among `K` does not multiply work by `K`: in the generic table model each
   step has hit probability `S/n` regardless of which target walk is advanced,
   so total `S+n/S` is `2 sqrt(n)` (exponent `1/2`, independent of `K`).
   All-`K` output requires one success per target and costs `sqrt(K n)`; a
   single specified target also costs `sqrt(n)` generic. Multi-target
   "any-one" speedups are not single-target/all-target cube-root speedups.

**Fixed `beta=1/6` examples (for comparison, not optimized):**

* `m=6, j=3` (3+3 MITM, saturated): total exponent `max(2/3, kappa+1/2)`,
  per-target average `max(2/3-kappa,1/2)`, online `1/2`; at `kappa=1/3`
  total `5/6`, average `1/2`, worse than optimized `2/3`, `1/3`.
* `m=5, j=5` (full 5-sum table): total exponent `max(5/6, kappa+1/6)`,
  average `max(5/6-kappa,1/6)`, online `1/6`; at `kappa=1/3` total `5/6`,
  average `1/2` despite tiny online, because the table/setup is `n^{5/6}`.

---

## 5. Generic multi-target lower bounds / `S*T` tradeoffs

**All-`K` generic floor.** In the generic-group/random-encoding model (or a
random-function oracle), `q` group operations/computations involve at most
`tilde-O(q^2)` pairs of formal linear combinations in `Z_n^{K+1}`; each pair
of distinct combinations collides in the random encoding with probability
`~1/n`, yielding `tilde-Theta(q^2/n)` collision relations. To determine all
`K` logs one needs `K` independent informative relations, so
`q^2/n tilde-> K`, i.e.

```
total generic all-K work = tilde-Omega(sqrt(K n)) = n^{(1+kappa)/2 + o(1)}.
```

Equivalently, shared table `S` plus per-target search `n/S` gives total
`S+K n/S`, minimized at `S=sqrt(K n)` with value `2 sqrt(K n)`. At
`K=n^{1/3}` this is `n^{2/3}` and per-target average/online
`n^{(1-kappa)/2}=n^{1/3}`. It is **never below `n^{1/2}`** for `K>=1` and is
`>=n^{2/3}` when `K>=n^{1/3}`. The `n^{1/3}` attained at `kappa=1/3` is only
per-target average, accompanied by `n^{2/3}` total. Single specified target
and any-one-of-`K` floors are `tilde-Omega(sqrt n)`.

**Preprocessing/advice tradeoff.** With preprocessing work/table `P=n^pi`
and online query `T=n^tau`, the generic tradeoff is `P*T>=n` (`pi+tau>=1`).
For `K` all-target queries, total `P+K T = n^pi + n^{kappa+tau}` is
minimized under `pi+tau>=1` at `pi=(1+kappa)/2, tau=(1-kappa)/2`, giving
the same `2 sqrt(K n)` floor. For a fixed online query exactly `T=n^{1/3}`
(`tau=1/3`), `pi>=2/3`; therefore total exponent is
`max(2/3, kappa+1/3)`, which is `2/3` for `K<=n^{1/3}` and `>=2/3` for all
`K`. If online is only required to be at most `n^{1/3}` (`tau<=1/3`), the
minimum is `max(2/3,(1+kappa)/2)`: `2/3` for `kappa<=1/3` (table `P>=n^{2/3}`)
and `(1+kappa)/2` for `kappa>=1/3` (generic `sqrt(K n)` floor); it is still
`>=2/3` for every `K`. In particular no `K` makes an `n^{1/3}` online query
compatible with `n^{1/3}` total. These statements are generic/random-oracle
model bounds; they are not unconditional for the algebraic EC group law.

**Conditional decomposition barriers and caveats.**

* At linear space `O(N)=O(B^2)` and `B=n^{1/6}`, standard 6SUM
  (`tilde-Omega(B^{3-o(1)})` per target) makes per-target `o(B^3)` single-
  target queries imply a 6SUM breakthrough; the 3SUM-Indexing pair-query
  barrier similarly obstructs the `<=2N` membership-query reduction. Both are
  conditional, worst-case/single-target statements.
* Shared preprocessing across `K` targets gives total contribution `K Q`;
  if `P+K Q=o(B^3)` at `B=n^{1/6}` then `P+Q=o(B^3)` for one target and one
  refutes 6SUM. But a matching `tilde-Omega(B^4)=Omega(n^{2/3})` total lower
  bound for `B` targets needs an **average-case multi-target** hardness
  assumption, which is not proved. The early-stop table optimum `n^{6/11}`
  is an upper bound, not a theorem that no average-case multi-target method
  beats it.
* The repository's full-cost `kSUM`-Indexing tradeoffs on the pair-sum list
  `C=V+V` (Fiat-Naor, Dinur-Golovnev, etc.) all have total exponents above
  `rho`; adding target sharing to those tables only balances `S` against
  `K n/S`, at best reaching the generic `sqrt(K n)` floor, not sub-rho total.
* **Batched symbolic elimination is not a multi-target loophole.** The shared
  target eliminant `g(T)` has unconditional degree at most `2^{m-1} B^m`
  (`32 n` at `m=6,beta=1/6`) and generically dense degree `Theta(n)`; writing
  or multipoint-evaluating it for `K` targets costs `Omega(n)` dense
  coefficients, not `B^{2+o(1)}`. Formal relation independence / split
  pair-sum norm results likewise show dense representation `Theta(B^4)` per
  target unless a genuinely new compact zero-on-grid test exists.

---

## 6. Repeated-target preprocessing, advice, and Bernstein-like exclusion

* **Group-specific reusable advice.** A reusable table/preprocessing of work
  `P` (Bernstein-Lange distinguished points, baby-step table, or factor-base
  log table) amortizes over `K` targets as `P+K T`. Counting `P` is
  mandatory; `P>=n^{2/3}` if `T=n^{1/3}`. For one target the total is at
  least `n^{2/3}` (BL setup `n^{2/3}`, table `n^{1/3}`, online `n^{1/3}`),
  and for `K=n^{1/3}` it is `P+K T ~ n^{2/3}`. This is excluded by the
  total-time objective and practical-cost requirement, and it does not give
  total `n^{1/3}` for any `K`.
* **Hypothetical repeated-target reuse for one target.** Dividing setup by
  future/repeated targets not actually being solved is just hiding `P`.
  Solving the same target `K` times has total `P+K T`; the first solve
  already costs `P+T`. If the target set satisfies known relations
  `Q_j=[a_j]Q_1+[b_j]G`, only one independent log `alpha_1` exists (`K`
  labels collapse to rank increment 1); extra targets are `O(1)` relabels,
  not independent amortization. Target-multiple/translation tables are formal
  identities unless they contain genuine decomposition work, which must be
  counted.
* **Free target-specific advice.** A table containing a witness decomposition
  for `Q+[u]G` or factor-base logs supplied for free is non-uniform advice;
  generating it requires the corresponding successful relation attempts
  (and rank/log work), so it falls back into `P` above. In the toy, rows with
  no `alpha` column cannot determine `alpha`; one anchor per target plus `B`
  log equations is necessary.
* **Concealed BL variant.** Any proposal claiming single-target total
  `n^{1/3}` by reusing target preprocessing across many hypothetical targets
  is excluded if the preprocessing/table is not charged; if charged, generic
  `P*T>=n`/multi-target floor puts total at `>=tilde-Omega(sqrt n)`
  generically and at `>=n^{2/3}` for `T=n^{1/3}`.

---

## 7. Toy verification summary

`multi_target_decomposition_toy.py` (output
`multi_target_decomposition_output.txt`) checks, with exact modular arithmetic
and `Fraction` exponent algebra:

1. **Rank controls** (`F_1000003`, `B=8,K=4,m=6`, 40 seeds): pooled `B+K`
   rows full-rank 40/40, `B+K-1` deficient 40/40, unique recovery of all
   logs/alphas 40/40, missing anchor 40/40 deficient, ordinary-only 40/40
   deficient, `B` ordinary rows + `K` anchors full-rank 40/40; exact savings
   table `B+K` vs `K(B+1)`.
2. **Exponent identities** for `m=5,6`, `j=2..6`: exact candidate/minimizer
   checks pass; pointwise `T_all(K,B)>=T_single(B)` and
   `min_B T_all>=E_j` pass on rational grids; tables reproduce the fractions
   above, including `K=n^{1/3}` (`E_all=2/3`, `E_avg=q_on=1/3`).
3. **Tradeoff controls**: fixed `beta=1/6` rows; minimum total with online
   `q<=1/3` equal to `max(2/3,(1+kappa)/2)` for
   `kappa=0,1/6,1/3,1/2,2/3,1`; generic all-K, any-one, and single-target
   floors.

These are exact accounting/linear-algebra controls for the stated model, not
evidence about prime-field curve algebra or a solver implementation.

---

## 8. Bottom line and what would change it

Within the stated shared/precomputed generic bounded-decomposition models and
the generic multi-target lower bounds:

1. **No all-target total `n^{1/3}`** is possible: total floor is
   `n^{(1+kappa)/2}` (generic) and fixed-`m` table total floor is
   `max(E_j,(1+kappa)/2)`. Single-target best fixed-`m` table totals are
   `5/9` (`m=5`) and `6/11` (`m=6`), both `>rho`; generic rho is `1/2`.
2. **Per-target average/online can reach `n^{1/3}`** only via `K>=n^{1/3}`
   shared work, with total at least `n^{2/3}`; at `K=n^{1/3}`, total is
   `n^{2/3}`. Online `n^{1/3}` for one target forces setup/table `>=n^{2/3}`
   and total `>=n^{2/3}` (generic preprocessing tradeoff; Bernstein-Lange-like
   excluded).
3. **Relation/LA/table sharing is an amortization, not an exponent
   breakthrough.** It cuts pooled relation successes from `K(B+1)` to `B+K`,
   shares one `B^2` solve, and can keep the single-target table if target-
   target rho premerge is used, but the all-target envelope and total lower
   bounds are unchanged.
4. **Open/overturning evidence.** A mechanism beating these totals must give
   a single-target bounded decomposition with total `o(n^{6/11})` (or `m=5`
   `o(n^{5/9})`) under full preprocessing/table/attempt/LA accounting, or an
   average-case multi-target method that beats `max(E_j,(1+kappa)/2)` while
   respecting the generic `sqrt(K n)` floor; an unconditional average-case
   multi-target lower bound is not proved. Any such claim must state
   `K=n^kappa`, count table/advice construction time and memory, attempts,
   relations/LA, and distinguish all-target total, per-target average, and
   worst-case single-target total.

## Audit note (`MULTI_TARGET_DECOMPOSITION_AUDIT.md`)

Main formulas/conclusions correct within generic shared-table/generic-group
model: E_j, E_all=max(E_j,(1+kappa)/2), E_avg, q_on, best tables 5/9,6/11,
sqrt(Kn) premerge, P*T>=n, single/all-target distinctions; no single-target
total O(n^{1/3}) claim. Toy rerun <2s matches output, 40/40 lines reproduce.
Corrections:
- Three toy rank 40/40 "controls" vacuous: B+K-1 rows deficient by dimension
  count; ordinary-only rows zero alpha columns; missing-anchor test removes
  entire target.
- §7 overstates toy verification: P*T tradeoff/generic floor are printed
  formulas not code-checked; candidate/grid checks spot checks (analytic
  formulas independently correct).
- "Rho wins exactly when j beta < (1+kappa)/2" imprecise: strict win also
  requires K>B; otherwise premerge ties dedicated work at fixed B.
- Keeping advice/table at n^{E_j} applies to decomposition table only;
  collision walk still costs/stores tilde-Theta(sqrt(Kn)).
- §5 B^4=n^{2/3} needs fixed-B=n^{1/6} qualifier; optimizing B gives n^{7/12}
  at K=n^{1/6}; lower bound unproved.
- Minor: E_1 notation overload, garbled A_all sentence, K=1 edge case,
  <1s runtime not robust, output UTF-16LE.
Proved model rank/LA/table/envelope/fixed-beta arithmetic; generic sqrt(Kn)/
P*T/6SUM/3SUM conditional; eliminant density/average multi-target B^4 LB/
random occupancy heuristic.
