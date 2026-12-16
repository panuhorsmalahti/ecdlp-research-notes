# Large-prime hypergraphs: elimination thresholds and prime-field cost at `beta = 1/6`

**Files:** `large_prime_hypergraphs_option_toy.py` (stdlib-only, exact modular rank),
`large_prime_hypergraphs_option_output.txt` (captured run, 4.8 s).
**Status:** negative/conditional structural result, not an ECDLP algorithm.
No existing files were modified. This note extends the recycling incidence model of
`RECYCLING_HYPERGRAPH_TOY.md` / `RESEARCH_LOG.md` section 25.4 to multiple auxiliary
summands per relation and connects it to the single/double large-prime exponents of
Thériault, Gaudry–Diem, Gaudry–Thomé–Thériault–Diem, and Joux–Vitse.

## 1. Exact model and the counting identity

Let `G = <P>` have prime order `n`, let `F` be a smooth factor base of size
`B = n^beta`, and let `L` be a disjoint pool of auxiliary ("large-prime") points of
size `P = n^lambda`, `0 <= lambda <= 1`. A relation with `k` smooth terms and
`ell` auxiliary terms is

```
u*G + v*Q = P_1 + ... + P_k + L_1 + ... + L_ell,
P_i in F, L_j in L.
```

Signs and repeated summands are absorbed into `F_n` coefficients. Store the `N`
relations as

- `A`: `N x P` incidence matrix over `F_n` (`A[e,j] = 1` if `L_j in e`, up to sign),
- `C`: `N x (B+1)` smooth coefficient matrix (columns for `P_1..P_B` and `Q`; `G`
  is the homogeneous coordinate; rows may have `k` smooth entries plus `u,v`).

A linear combination `y` of rows cancels all auxiliary variables iff `y^T A = 0`.
The space of pure smooth equations is therefore controlled by

```
d := N - rank(A)                 (hypergraph nullity),
w := rank([A | C]) - rank(A)     (informative smooth equations),   w <= d.
```

For generic smooth rows `w = min(d, B+1)`; with `N0` direct smooth relations
(`ell=0`), the rank condition is `N0 + w >= B+1` (logs of `B` factor-base points
plus `alpha = log_P Q`). For the main case `N0=0`, **elimination succeeds iff
`d >= B+1`** (with `B` instead of `B+1` only if one equation fixes a gauge or a log
is known).

Two exact consequences are used throughout:

1. **Auxiliary-cost identity:** `N = d + rank(A)`, so every independent auxiliary
   variable must be paid for by an extra relation. If the relation subgraph uses `V`
   LP vertices, `rank(A) <= V` and hence `N >= B+1+rank(A)`; in a random connected
   `ell=2` graph `rank(A) = V - components`, so a cycle costs one relation beyond
   its vertices.
2. **Peeling / balanced-support obstruction:** for any `y` in the left nullspace of
   `A`, a vertex `L_j` occurring in exactly one relation of `supp(y)` forces the
   coefficient of that relation to be zero (`sum_{e containing L_j} y_e = 0`). Thus a
   minimal dependency has no degree-1 vertex inside its support: it is a balanced
   cycle/trade/core, not a tree. Peeling degree-1 vertices removes only independent
   rows; it does not create smooth equations. A non-empty 2-core alone is not
   sufficient either (e.g. loose hypergraph cycles with private vertices peel away).

The toy checks the informative-rank claim exactly over `F_1000003` (`P=60,B=10`,
`k=1,2,3`, `ell=1,2,3`, 6 trials each): `rank([A|C])-rank(A)=min(d,B+1)` in
**54/54** cases, including `k=1` sparse smooth rows (`output` section [3]). Hypergraph
nullity is therefore genuinely informative generically, not an alias artifact.

## 2. Random hypergraph thresholds (size of pool vs edge density)

Take `N` random `ell`-uniform hyperedges on `P` active LP vertices, with
`c = N/P` held fixed as `P -> infinity`; `B << P` first, then the finite-`B/P` case.
The thresholds below are for `d >= B` (up to `+1`), i.e. pure relations, not merely
`d >= 1`.

| `ell` | incidence structure | nullity `d` in the sparse/moderate regime | minimum rows `N` for `d >= B` |
|---:|---|---|---|
| 1 | occupancy of `N` balls in `P` bins | `N - P(1-e^{-N/P})`; for `N << P`, `N^2/(2P)` | solves `c-1+e^{-c}=B/P`; if `P >> B`, `N ~ sqrt(2BP)`; if `P <= O(B)`, `N = Theta(B+P)` |
| 2 | random graph, cycle rank `N - V + kappa` | cycles are `O(1)` for fixed `c<1`; giant cycle surplus is linear only once `c=2N/P>1` | if `P >> B`: `N ~ P/2 + O(P^{2/3}B^{1/3})`; if `P=O(B)`: `N = Theta(B+P)`; always `N = Theta(P+B)` |
| `ell >= 3` | random `ell`-uniform hypergraph | `d = 0` (only `o(P)` small trades) until edge density near 1; beyond transition `d ~ N - P(1-e^{-ell N/P})` | transition at `c_ell` solving `c = 1 - e^{-ell c}`: `c_3=0.9405`, `c_4=0.9802`, `c_5=0.993...`; `N ~ c_ell P + O(B)` for `P >> B`; `Theta(P+B)` generally |

Important clarifications:

- For `ell=2`, the Erdos–Renyi giant/2-core appears at average degree `2N/P > 1`
  (`N/P > 1/2`), but the *linear cycle surplus* near threshold is
  `d = P*phi(2N/P)` with `phi(1+eps)=Theta(eps^3)` for `0<eps<<1`; for `P >> B` the leading term of
  `N_min` is still `P/2`, and the correction is `O(P^{2/3}B^{1/3})`. At finite
  `B/P` it crosses over to `N = B+P`.
- For `ell >= 3`, the standard branching-process 2-core threshold is
  `(ell-1)*c = 1`, i.e. `c = 1/[ell(ell-1)]`, much smaller than 1. A 2-core can
  exist there but carries no macroscopic left nullity: its incidence matrix
  typically has full column rank on used vertices. Linear nullity (hence `B`
  pure relations with `B` growing) requires `N = Theta(P)` near `c_ell ~ 1`.
  **Do not use the 2-core threshold as the elimination threshold.**
- **Duplicates/concentration:** choosing only `Q` prescribed auxiliary tuples
  (distinct group-sum values, `Q <= n`) and accepting a relation whenever the
  residual is one of those `Q` tuples gives occupancy excess `d ~ N^2/(2Q)`:
  `N ~ sqrt(2BQ)` hits, with acceptance `Q/n` per random-sum trial. Total trials
  `n sqrt(B/Q)` are minimized at `Q=n`, giving `sqrt(Bn)=n^{(1+beta)/2}`. This is
  exactly the `ell=1` occupancy/random-sum cost, not a cycle shortcut. Structured
  pair pools cannot beat `n^{(1+beta)/2}` without an external decomposition oracle.

Toy measurements (`P=160, B=8`, exact modular rank, 10 trials per bisection point;
`output` section [2]):

| `ell` | analytic leading scale | empirical median `N*` (`d>=8`) | `N*/P` |
|---:|---:|---:|---:|
| 1 | `sqrt(2BP)=50.6`; exact occupancy `53.4` | 52 | 0.325 |
| 2 | `P/2=80` (critical correction positive) | 124 | 0.775 |
| 3 | `c_3 P=150.5` | 158 | 0.988 |
| 4 | `c_4 P=156.8` | 165 | 1.031 |

The sweep (`output` section [1], `P=80,120`, `c=0.25..2`) shows the same picture:
`ell=1` nullity is already linear in `N^2/P` at small `c`; `ell=2` is near zero at
`c=0.25..0.5` and grows linearly after `c~1`; `ell=3,4,5` stay at zero until
`c~0.94,0.98,0.99`, then `d ~ N-P` (`N-P=20,40,80` at `c=1.25,1.5,2` for `P=80`).
Implication: with a full pool `P=Theta(n)`, any `ell>=2` requires `Theta(n)` rows;
restricting the pool to `P=O(B)` reduces `N` only to `Theta(B)` but makes each
relation's auxiliary tuple much rarer (Section 3).

## 3. Relation-generation and sieving cost

### 3.1 Random-sum partial relations (no decomposition oracle)

This is the model of `RECYCLING_HYPERGRAPH_TOY.md`: pick a random target
`R=uG+vQ`, choose `k` factor-base summands `S` (or sample a precomputed `k`-sum),
choose `ell-1` random `L_j in L`, and define the last `L_ell=R-S-sum L_j`. Every
sampled tuple is a valid relation if `L_ell in L`; otherwise it is discarded.
Acceptance per candidate is `P/n` (if `L` is restricted; if `L=G\hat F` and
`P~n`, acceptance is constant). Hence collecting `N` rows costs

```
Theta( N * n/P )  group operations/checks   (times small constants in k, ell).
```

- `ell=1`, full pool `P~n`: `N ~ sqrt(2Bn)`, cost `Theta(N)=Theta(sqrt(Bn)) =
  n^{(1+beta)/2}`. At `beta=1/6` this is `n^{7/12}=n^{0.5833}`, memory `n^{7/12}`,
  final LA `n^{2beta}=n^{1/3}`; total `n^{7/12}`. Restricting `P` worsens it:
  `N*n/P ~ n^{1+beta/2}/P^{1/2}`, minimized at `P=n`.
- `ell=2`: `N=Theta(P+B)`. Cost `N*n/P`:
  if `P >> B`, `N~P/2` so cost `Theta(n)`; if `P=O(B)`, `N~B+P` and cost
  `(B+P)n/P >= n` (minimized at `P` large), so **always `Theta(n)` or worse**,
  independent of the pool restriction. Graph cycle basis can be extracted in
  `O(N)`-ish time, but collection alone is `n`, far above `n^{1/3}`.
- `ell>=3`: `N=Theta(P+B)` with leading `c_ell P` or `B+P`, so the same argument gives
  `Theta(n)` or worse collection cost.

Thus without a fast target-decomposition oracle, multi-LP random-sum recycling at
`beta=1/6` gives `n^{7/12}` (`ell=1`) or `Theta(n)` (`ell>=2`); it never approaches
`n^{1/3}`. The `ell=1` figure still beats the fixed-`beta` generic MITM baseline
`n^{5/6}` but is worse than Pollard rho `n^{1/2}`.

### 3.2 Bounded-decomposition oracle model (conditional exponent analysis)

Suppose an oracle (cost `D=n^delta` per target) returns a witness
`R = sum_{i=1}^k P_i + sum_{j=1}^ell L_j` with `P_i in F`, `L_j in L`, if one
exists. The expected number of witnesses for a random target is

```
mu = B^k P^ell / n = n^{k*beta + ell*lambda - 1}.
```

To collect `N` relations, the number of target trials is

```
T = N / max(1, mu)       (up to constants; failures/rejections included),
relation time = T * D.
```

This formula explicitly counts failed attempts: when `mu<1`, `1/mu` targets are
needed per relation; when `mu>=1`, targets are saturated at one returned witness
each (the "witness-only" oracle model of `ORACLE_FRONTIER_ARITY.md`).

**Optimization at `beta=1/6`.** For `ell=1` or `ell=2`, auxiliary elimination is
near-linear (hash/occupancy for `ell=1`; spanning forest/cycle basis for `ell=2`),
so the dominant stages are relation trials and final `B x B` LA. Let
`r=k+ell` be total summands (smooth + auxiliary), `r>=2`. Optimizing the pool size
`P=n^lambda` and using the thresholds above gives the same relation-trial exponent
for `ell=1` and `ell=2`:

```
tau_free(r) = max( beta, (1 - (r-2)*beta)/2 )     (oracle cost D=1)
            = max( 1/6, (8-r)/12 )  at beta=1/6.
```

The optimal pool when `r<=6` is chosen so that `mu=1`, i.e.
`P^ell = n^{1-k*beta}` (`lambda=(1-k*beta)/ell`):
for example at `beta=1/6`, `r=4` uses `(k,ell)=(3,1), P=n^{1/2}` or
`(2,2), P=n^{1/3}`; `r=5` uses `(4,1), P=n^{1/3}` or `(3,2), P=n^{1/4}`;
`r=6` uses `P=n^{1/6}=B`. For `r>=6`, `tau_free=beta=1/6` because `N>=B` rows are
needed and one can choose `P<=B` with `mu>=1`.

The final smooth LA costs `B^2=n^{2beta}=n^{1/3}` in the standard sparse/dense
Wiedemann/Gaussian accounting. Therefore at `beta=1/6`

```
total exponent = max(1/3, tau_free(r) + delta).
```

Comparison with pure smooth decomposition (`ell=0`; `N=B`, no auxiliary identity):

```
tau_pure(r) = max(beta, 1 + beta - r*beta) = max(1/6, (7-r)/6).
```

| `r` total summands | `tau_pure` | max `delta` pure | `tau_free` multi-LP (`ell=1,2`) | max `delta` multi-LP |
|---:|---:|---:|---:|---:|
| 2 | 0.8333 (`5/6`) | impossible | 0.5000 (`1/2`) | impossible |
| 3 | 0.6667 (`2/3`) | impossible | 0.4167 (`5/12`) | impossible |
| 4 | 0.5000 (`1/2`) | impossible | 0.3333 (`1/3`) | **0** (free oracle) |
| 5 | 0.3333 (`1/3`) | 0 | 0.2500 (`1/4`) | **1/12** |
| 6 | 0.1667 (`1/6`) | 1/6 | 0.1667 (`1/6`) | **1/6** |
| `>=7` | 0.1667 (`1/6`) | 1/6 | 0.1667 (`1/6`) | 1/6 |

(`delta_max = 1/3 - tau`; negative means `n^{1/3}` is unreachable even with a free
oracle. Equivalently, for `0 <= delta <= 1/6`, multi-LP needs
`r >= 4+12*delta`; pure needs `r >= 5+6*delta`.)

This is the precise conditional gain: **multi-LP recycling can tie the cube-root LA
floor with smaller total decomposition arity and a larger oracle budget** (e.g.
`r=4` with `delta=0`, or `r=5` with `delta<=1/12`), while pure decomposition needs
`r=5` with `delta=0` or `r=6` for `delta<=1/6`. It never produces exponent below
`1/3` in this accounting, and `r>=6` still requires the same `delta<=1/6` witness
oracle as pure arity 6.

### 3.3 Auxiliary linear-algebra cost and why `ell=2` is special

The table above assumes the LP incidence matrix can be eliminated at near-linear
cost. That is true for `ell=1,2` and false in general:

- `ell=1`: nullity is occupancy; hash buckets give all duplicate relations in
  `O(N)` time, `O(N+P)` memory.
- `ell=2`: the graph cycle space has a spanning-forest basis computable in
  `O(N log P + output support)` time. Each non-tree edge gives one fundamental cycle;
  combining relations along tree paths yields sparse smooth rows (cycle length
  `O(log P)` typically, or use tree contraction), then final LA is on `B` smooth
  unknowns: `O(B^2)` time, `O(B)` Wiedemann vectors / `O(B^2)` if dense.
- `ell>=3`: after peeling, finding a basis of the left nullspace of an
  `N x P` incidence matrix with `N=Theta(P)` is a generic sparse linear-algebra
  problem. Standard black-box Wiedemann costs `O(E*P)=O(N*P*ell)=n^{2lambda}` time
  (dense `P^omega`), memory `O(E+P)` (or `P^2` dense). There is no near-linear
  hypergraph analogue of a spanning forest for arbitrary balanced trades.

This is fatal for the optimistic high-`ell` choices. For example, `k=1, ell=3`,
`r=4` would need `lambda=5/18` to saturate `mu=1`, and its elimination cost alone is
`n^{2lambda}=n^{5/9}`, far above `n^{1/3}`; `k=1, ell=4`, `r=5` (`lambda=5/24`)
gives `n^{5/12}` elimination. To keep `n^{2lambda} <= n^{1/3}` one must take
`P <= B=n^{1/6}`; then `N=Theta(B)` and, since `N>=B`, relation trials are at least
`n^{1/6}` even with a free oracle, so the best is `delta<=1/6` with `r>=6` (choose
`k=1, ell=r-1`, `P=B^{5/(r-1)} <= B` so `mu>=1`). That is no better than the
`ell=1/2` table for `r>=6`. **Only `ell=2` (double large prime graph) combines the
cheapest non-trivial cycle structure with near-linear auxiliary elimination; `ell>=3`
gains in relation rarity are eaten by `P^2`-scale auxiliary elimination.**

## 4. Comparison with known large-prime variants

### 4.1 Extension-field single and double large primes

Consider `E(F_{q^d})`, `n ~ q^d`, full factor base `F` of size `~q`, and a small
smooth factor base of size `B=q^alpha = n^{alpha/d}`; the large-prime pool is
`F \ B` of size `P ~ q = n^{1/d}` (so in our notation `beta=alpha/d`, `lambda=1/d`,
with `B << P << n`). Relations have `d` summands in `F`; a relation with exactly
`ell` large primes has probability `~ (B/q)^{d-ell} = q^{-(d-ell)(1-alpha)}`.
Bounding large-prime terms by `ell_max` gives the hypergraph sizes above.

- **Single large prime (`ell=1`, Thériault):** occupancy on `P~q` vertices needs
  `N ~ sqrt(BP) = q^{(alpha+1)/2}` edges. Relation collection attempts are
  `q^{(alpha+1)/2 + (d-1)(1-alpha)}`. Balancing with LA `B^2=q^{2alpha}` gives

  ```
  alpha = (2d-1)/(2d+1),    exponent 2*alpha = 2 - 2/(d+1/2) = (4d-2)/(2d+1).
  ```

  For `d=3,4,5,6` this is `q^{10/7}, q^{14/9}, q^{18/11}, q^{22/13}`, matching the
  single-LP hyperelliptic exponents `q^{2-2/(g+1/2)}` with `g=d` (Thériault;
  see also the small-genus table in the double-LP paper). For `d=6`:
  `q^{22/13}`, `alpha=11/13`, `beta=11/78`.

- **Double large prime (`ell=2`, Gaudry–Thomé–Thériault–Diem / Joux–Vitse):** the
  graph on `P~q` vertices needs `N~q/2=Theta(q)` edges for linear cycle surplus
  (`B << P`). Relation attempts `q^{1+(d-2)(1-alpha)}` balanced with `q^{2alpha}`
  give

  ```
  alpha = (d-1)/d = 1 - 1/d,    exponent 2 - 2/d.
  ```

  For `d=3,4,6`: `q^{4/3}, q^{3/2}, q^{5/3}=n^{5/18}`. For `d=6`, the optimal
  smooth base is `B=q^{5/6}=n^{5/36}` (note `beta=5/36 < 1/6`), and the LP pool is
  `P=q=n^{1/6}`. This exactly matches the Gaudry–Diem/Joux–Vitse
  `q^{2-2/d}=n^{(2-2/d)/d}` heuristic and is why the literature stops at double
  large primes: graph elimination is near-linear, final LA is `B^2=q^{2-2/d}`, and
  collection is balanced at the same exponent.

- **Triple/higher large primes in the extension-field model:** ignoring LP
  elimination, `ell>=3` with `N=Theta(P)=Theta(q)` edges would balance at
  `alpha=(d-ell+1)/(d-ell+2)` and small-LA/relation exponent
  `2-2/(d-ell+2)`; for `d=6,ell=3` that is `q^{8/5}<q^{5/3}`. But eliminating the
  `P=q` auxiliary vertices by generic sparse LA costs `q^2` (Wiedemann
  `O(E*P)`), which dominates and gives only the plain `q^2` exponent. Thus the
  higher-`ell` relation-rarity gain is not realizable with known elimination; double
  LP is the optimal `ell` under this accounting.

Summary table of exponent in `q` (plain = `q^2`):

| `d` | single LP `2-2/(d+1/2)` | double LP `2-2/d` | triple relation + small LA only (ignoring `q^2` LP elimination) |
|---:|---:|---:|---:|
| 3 | 1.4286 (`10/7`) | 1.3333 (`4/3`) | degenerate (`k=0`) / `q^2` LP LA |
| 4 | 1.5556 (`14/9`) | 1.5000 (`3/2`) | 1.3333 (`4/3`) -> `q^2` total |
| 5 | 1.6364 (`18/11`) | 1.6000 (`8/5`) | 1.5000 (`3/2`) -> `q^2` total |
| 6 | 1.6923 (`22/13`) | 1.6667 (`5/3`) | 1.6000 (`8/5`) -> `q^2` total |
| 7 | 1.7333 (`26/15`) | 1.7143 (`12/7`) | 1.6667 (`5/3`) -> `q^2` total |
| 8 | 1.7647 (`30/17`) | 1.7500 (`7/4`) | 1.7143 (`12/7`) -> `q^2` total |

(The triple column is an optimistic upper bound on relation + small-base LA, shown
only to expose the auxiliary-LA obstruction; with standard `P=q` sparse elimination
the total is `q^2`, worse than double LP.)

### 4.2 Why this does not transfer to the prime field at `beta=1/6`

Two features of the extension-field double-LP exponent are absent over `F_p`:

1. **No algebraic pool of size `n^{1/d}` preserved by decomposition.** Over
   `F_{q^d}` the large primes are the `~q=n^{1/d}` points of `F` outside the small
   base, and the Semaev/Weil-restriction solver automatically produces relations
   with `d` summands from `F` at constant probability `1/d!`. In the prime field,
   a pool `L` of size `P=n^{1/6}` is an artificial subset; generating a relation
   with `k` smooth points and `ell` pool points requires solving a bounded
   decomposition whose witness density is `mu=B^k P^ell/n`. If `P=B=n^{1/6}`,
   saturation `mu>=1` requires `k+ell>=6` total summands — exactly the `m=6`
   oracle regime of `ORACLE_FRONTIER_ARITY.md`, with allowed `delta<=1/6` and total
   `n^{1/3}` only from the `B^2` LA floor.
2. **The pool cannot be both large and cheap for `ell>=2`.** If the prime-field
   pool is `P=Theta(n)` (full group, as in random-sum recycling), `ell>=2` random
   hypergraphs require `N=Theta(n)` rows and cost `n` to collect. If the pool is
   restricted to `P=n^lambda` with `lambda>1/6` to increase collisions, each row pays
   a `P/n` acceptance probability (random-sum model), costing `Theta(n)` for
   `ell>=2`; in the oracle model, optimizing `lambda` only reaches the
   `tau_free(r)` table, and `ell>=3` then pays `P^2` auxiliary LA. At
   `beta=1/6`, the best possible total is the `n^{1/3}` LA floor; no choice of
   `ell` gives a sub-`n^{1/3}` exponent.

**Quantitative verdict at `beta=1/6`:**

- Multi-LP hypergraphs **cannot change the prime-field exponent below `n^{1/3}`**
  under the standard index-calculus accounting (final LA on `B=n^{1/6}` unknowns is
  already `B^2=n^{1/3}`).
- They can **tie `n^{1/3}` only conditionally** using an oracle for bounded
  decompositions of total product `n`: with a free oracle (`delta=0`) total arity
  `r=k+ell>=4` suffices (`ell=1` needs `k=3,P=n^{1/2}`; `ell=2` needs `k=2,P=n^{1/3}`);
  with oracle cost `D=n^delta`, `delta=1/6` forces `r>=6` and optimal `P<=B`
  (`ell=1,2` optimal), identical to the pure `m=6` witness-oracle requirement.
  For `delta in (0,1/6)`, multi-LP lowers the required total arity by one compared
  to pure decomposition (`r>=4+12delta` vs `r>=5+6delta`), but does not relax the
  `delta<=1/6` ceiling or beat `n^{1/3}`.
- **Unconditional random-sum recycling** (no decomposition oracle) at `beta=1/6`
  gives `n^{7/12}` for `ell=1` (memory `n^{7/12}`, LA `n^{1/3}`) and `Theta(n)`
  collection for `ell>=2`; neither reaches `n^{1/3}`.
- Generic MITM (no oracle, no prohibited tables) remains `n^{2/3}` at optimized
  `beta` (and `n^{5/6}` for fixed `beta=1/6, m=3`); the standard `m=5` MITM table
  at `beta=1/6` costs `n^{2/3}` time and `n^{1/2}` memory. Multi-LP tables do not
  improve these exponents.

### 4.3 Cost accounting summary at `beta=1/6`

All exponents are in `n`; `B=n^{1/6}`, `LA_smooth=n^{2beta}=n^{1/3}`.
"memory" excludes oracle workspace unless stated.

Here "one-target total" is the work for a single DLP challenge `Q` (with `G` fixed);
these are single-instance index-calculus runs, not offline multi-target tables.
"Rows" means stored relations/vertices; field-element memory for final dense vs
sparse LA is noted separately.

| scheme | preprocessing | relation collection (one target) | auxiliary LA | smooth LA | memory | one-target total |
|---|---|---|---:|---:|---|---|
| random-sum `ell=1` recycling, full pool | `O(B)` FB | `n^{7/12}` | `O(N)` hash | `n^{1/3}` | `n^{7/12}` rows | `n^{7/12}` |
| random-sum `ell>=2`, any pool | `O(B+P)` | `Theta(n)` or worse | `O(N)` (`ell=2`) / `n^{2lambda}` (`ell>=3`) | `n^{1/3}` | `n` rows (or `P`) | `n` |
| free-oracle multi-LP, `ell=1,2`, `r=4` | `O(B+P)`, `P=n^{1/2}` or `n^{1/3}` | `n^{1/3}` | `n^{1/3}` (near-linear) | `n^{1/3}` | `n^{1/3}` rows; `n^{1/3}` dense LA | `n^{1/3}` |
| free-oracle multi-LP, `ell=1,2`, `r=5` | `P=n^{1/3}` or `n^{1/4}` | `n^{1/4}` | `n^{1/4}` | `n^{1/3}` | `n^{1/4}` rows; `n^{1/3}` dense LA | `n^{1/3}` |
| free-oracle multi-LP, `ell=1,2`, `r=6` (`P<=B`) | `O(B)` | `n^{1/6}` | `O(B)` | `n^{1/3}` | `n^{1/6}` rows; `n^{1/3}` dense LA | `n^{1/3}` |
| free-oracle `ell>=3` with `P=n^lambda>B` | `O(B+P)` | optimistic `n^{tau}` | `n^{2lambda}` (Wiedemann) | `n^{1/3}` | `O(E+P)` field words | dominated by elimination |
| pure smooth free-oracle `r=5` / `r=6` | `O(B)` | `n^{1/3}` / `n^{1/6}` | - | `n^{1/3}` | `n^{1/6}` rows/vectors; `n^{1/3}` dense LA | `n^{1/3}` |
| generic MITM baseline (beta optimized) | pair/triple tables | included in total | - | included | `n^{2/3}` table (`m=3,4`) or `n^{1/2}` (`m=5, beta=1/6`) | `n^{2/3}` |
| extension `E(F_{q^6})` double LP | `O(q)` small base `B=q^{5/6}` | `q^{5/3}` incl. graph cycles | near-linear graph | `q^{5/3}` | `~q` rows/vertices | `q^{5/3}=n^{5/18}` (heuristic) |

Clarifications:

- The free-oracle `r=4,5,6` rows use `D=1` (or small `D=n^delta`); relation
  collection listed is `N` or `N/mu` target trials at `mu=1`. With `D=n^delta`,
  add `delta` to the relation/total exponent up to the budget in the table of
  Section 3.2.
- Generic MITM at optimized `beta=1/3` has total `n^{2/3}` (m=3/4 pair-table
  methods, memory `n^{2/3}`); at fixed `beta=1/6`, the `m=5` 3-sum-table MITM has
  per-target query `n^{1/3}` and needs `n^{1/3}` target trials (`n^{2/3}` total)
  with memory `n^{1/2}`. These tables are explicitly forbidden in the free-oracle
  rows and must be charged if used to implement the oracle.
- The extension-field double-LP exponent is the known heuristic
  `q^{2-2/d}=q^{5/3}` for `d=6`, with small smooth base `q^{5/6}=n^{5/36}` and
  natural LP pool `q=n^{1/6}`; it is quoted only as a comparison and is not a
  prime-field algorithm.

## 5. Toy evidence and controls

`large_prime_hypergraphs_option_toy.py` (runs in ~4.8 s) performs four exact checks:

1. **Density sweep (`L=1..5`, `P=80,120`, `c=N/P`):** confirms `ell=1` occupancy
   scaling, `ell=2` Erdos–Renyi onset near `c~1/2`, and `ell>=3` nullity only near
   `c~1` (not at the 2-core threshold `1/[ell(ell-1)]`).
2. **Threshold search (`P=160,B=8`, 10 rank trials/point):** `N* = 52 (ell=1),
   124 (ell=2), 158 (ell=3), 165 (ell=4)`, versus analytic scales `53.4`,
   `P/2=80` plus critical correction, `150.5`, `156.8`. This confirms the
   `Theta(P+B)` vs `sqrt(2BP)` separation directly.
3. **Informative-rank control:** random `ell`-uniform `A` and `k`-sparse random
   smooth rows `C` (`k=1,2,3`), exact rank difference `rank([A|C])-rank(A)` equals
   `min(d,B+1)` in **54/54** trials. This rules out a "nullity only cancels
   auxiliaries but yields no smooth equations" artifact, including for the extreme
   `k=1` sparse smooth channel.
4. **Cost table at `beta=1/6`:** reproduces the `r=4..8` table above, the
   random-sum `n^{7/12}` / `n` split, the `n^{1/3}` LA floor, and the
   extension-field single/double/triple exponent comparison.

No toy asserts an actual ECDLP recovery from multi-LP hypergraphs; the finite-field
rank tests are structural, not an end-to-end curve attack. This is deliberate: the
actual relation-generation step (bounded decomposition) is the missing ingredient.

## 6. Degenerate `k=0` caveat

If relations are allowed to contain **no smooth factor-base point** (`k=0`, only
auxiliary LP points plus `uG+vQ`), then a single left-null vector `y` of `A` gives
`(y^T u)G + (y^T v)Q = 0`, so one dependency with `y^T v != 0` solves `alpha`
directly, with no `B` smooth equations and no `B^2` smooth LA. This is outside
smooth index calculus, and must be priced as a generic `ell`-sum oracle:

- With a **free `ell`-sum oracle**, choose `P=n^{1/ell}` (`mu=1`), collect
  `N=Theta(P)` rows; for `ell=2` this is Pollard-rho-like `n^{1/2}`, for `ell=3`
  `n^{1/3}`, for `ell=4` `n^{1/4}`, etc. This is not an index-calculus gain: the
  oracle is doing the hard `ell`-sum work, and `ell` is fixed.
- With **generic MITM**, `ell=3` needs a pair table `P^2=n^{2/3}` and per-target
  query `P=n^{1/3}`; collecting `Theta(P)` relations costs `n^{2/3}` total and
  `n^{2/3}` memory (`ell=4`: table `n^{1/2}`, per-target `n^{1/2}`, `n^{1/4}`
  targets -> `n^{3/4}`). Thus no sub-`n^{2/3}` cube-root route appears without
  an oracle.

For `k>=1` (the index-calculus setting of the task), `d>=B+1` is necessary, and the
negative conclusion of Sections 3–4 stands.

## 7. Verdict

- **Threshold:** multi-LP elimination requires `d=N-rank(A) >= B+1` (or
  `B+1-N0` with direct smooth rows), equivalently `N >= B+1+rank(A)`. Random
  `ell=1` needs `N~sqrt(2BP)` (if `P>>B`); random `ell>=2` needs `N=Theta(P+B)`
  edges, with `ell>=3` linear nullity only at edge density `c_ell~1`, not at the
  peeling/core threshold `1/[ell(ell-1)]`. Full LP pool `P=Theta(n)` therefore forces
  `Theta(n)` rows for any `ell>=2`; restricted pools trade rows for a `P/n`-type
  acceptance probability.
- **Prime field at `beta=1/6`:** multi-LP hypergraphs do **not** change the exponent
  below `n^{1/3}`. With no oracle they give `n^{7/12}` (`ell=1`) or `Theta(n)`
  (`ell>=2`). With an optimistic free decomposition oracle, `ell=1,2` can tie the
  `n^{1/3}` LA floor at total arity `r=4,5,6` with oracle budgets
  `delta=0, 1/12, 1/6` respectively (versus pure decomposition needing `r=5,6,6`
  for those budgets), and `ell>=3` is blocked by `n^{2lambda}` auxiliary
  linear algebra unless `P<=B`, which returns to the `r>=6, delta<=1/6` regime.
  No `O(n^{1/3})` algorithm is obtained; the missing bounded-decomposition oracle
  (Semaev bounded-root solver) remains the bottleneck.
- **Known comparison:** extension-field single LP has exponent
  `q^{2-2/(d+1/2)}`, double LP `q^{2-2/d}` (with small base `q^{1-1/d}` and
  natural pool `q`), and `ell>=3` would be dominated by `q^2` auxiliary LA. The
  prime field has no natural algebraic pool of size `n^{1/d}`; at `beta=1/6` the
  closest analogue would still require the missing oracle and only ties `n^{1/3}`.
- **Need to beat this:** either (i) a fast bounded-root/sieving algorithm over
  prime fields achieving the oracle budgets above (`r=4, delta=0`; `r=5,
  delta<=1/12`; or `r=6, delta<=1/6`), which would only tie `n^{1/3}` with the
  current LA floor, or (ii) a
  non-random/algebraically concentrated LP pool whose hypergraph dependencies
  emerge below the random occupancy/Erdős–Rényi/hypergraph thresholds — equivalently,
  large-prime multiplicity excess beyond uniform occupancy, as required in
  `RECYCLING_HYPERGRAPH_TOY.md` Section 6. No such mechanism is known.

## Audit note (`LARGE_PRIME_HYPERGRAPHS_AUDIT.md`)

Conditional pass with required corrections; main exponents and k>=1 negative
conclusion survive under stated models.
1. Informative-rank off-by-one: for actual all-positive model fixed k,ell,
   row-sum identities A 1_P=ell 1_N, C_s 1_B=k 1_N force pure smooth
   coefficients sum zero; w=rank([A|C])-rank(A)<=min(d,B), generically
   min(d,B), and d>=B already determines alpha (gauge-fixed B/B). d>=B+1 is
   sufficient not iff. Toy 54/54 used B+2 columns (smooth+u+v) compared to
   B+1; actual B+1-column smooth+Q matrix gives w=10 not11 on fixture.
   Asymptotic thresholds unchanged.
2. Wrong ell>=3 2-core threshold: claimed (ell-1)c=1/c=1/[ell(ell-1)] false.
   Correct c_core(ell)=min_{x>0} x/[ell(1-e^{-x})^{ell-1}] with
   e^x-1=(ell-1)x -> 0.8185,0.7723,0.7018,0.6371 for ell=3..6 (not
   1/6,1/12,1/20,1/30). Qualitative warning not to use 2-core threshold stays.
Also: ell=2 table c<1 should be c<1/2; signed vs unsigned incidence rank caveat
(V-components for signed, toy unsigned); output header 12 trials vs code/note
10; N0 ambiguity; no-sub-n^(1/3) scope k>=1 (k=0 free oracle gives n^{1/ell},
e.g. n^{1/4} ell4). Verified toy rerun N*=52,124,158,165, 54/54 arithmetic
interpretation corrected, occupancy/c_ell roots/ell2 critical exponent/
recycling n^{7/12}/Theta(n)/oracle tau/ell>=3 n^{2lambda}/extension LP
formulas/k=0 caveat.
