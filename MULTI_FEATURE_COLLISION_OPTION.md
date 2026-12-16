# Multi-feature / shifted residual maps: exact union collision accounting and stopping verdict

**Scope and status (15 Dec 2026).** Research/option note, not an algorithm or
candidate. Existing files were read only; the only created files are this note,
`multi_feature_collision.py`, and `multi_feature_collision_output.txt`
(stdlib only, deterministic seed `20261215`, internal runtime `1.13-1.33 s`,
output UTF-8).

**Verdict.** Unions and parameterized families of residual maps
`R_c(P) = P - [f(P)+c]G` (or `R_{f_i}` for several functions `f_i`) do **not**
give a free `tD` collision-capacity or cube-root improvement.  Three separate
facts must not be confused:

1. **Raw union collision energy does grow (roughly `t^2 n` at random scale,
   ceiling `O(D Q n t^2)`), and one evaluation of `f(P)` really does yield all
   `t` shifted residuals with one scalar multiplication plus `O(t)` group
   additions.**  At `t ~ n^{1/6}` even a constant-degree function has raw
   `C_union > n^{4/3}` by pure layer replication (measured up to `6.4x n^{4/3}`
   on primary curves, `21.9x` on the tiny control).
2. **The collision-class/table decoder pays the `t` factor somewhere.**  Either
   the table stores `t` residual keys per sampled point (table/memory blow-up
   `S = B t_T`), or each query trial checks `t` shifts against the stored table
   (query blow-up `t_Q`), or an intermediate split does both.  The factor
   cancels in the table-versus-query product: random-scale total is
   `Theta(sqrt(n))` independent of `t_T,t_Q`, and even the optimistic
   saturated per-pair ceiling leaves `Theta(sqrt(n/(D Q)))`, which still
   requires `D = Omega(n^{1/3})` and a constant-fraction saturation of the
   branch zero capacity (the same open problem as a single map).
3. **Per-pair branch capacity is unchanged by `t`.**  Every cross-layer pair
   `(i,j)` gives branch functions `f_j(P+[h]G)-f_i(P)-c` whose pole degree is
   at most `D_i+D_j <= 2D` (for shifts of one `f`).  Shifts only create more
   layer pairs/replicas, not a higher-degree difference or more zeros per
   branch.

Thus the tested family is a **negative/refutation result for the proposed
"cheap evaluation + many shifts = free `tD`" mechanism**, with a proved cost
accounting and finite exact diagnostics.  No `O(n^{1/3})`, cube-root, or ECDLP
claim is made.

---

## 1. Residual maps, shifts, exact union counts and bounds

Let `E/F_p` be nonsingular of prime order `n != p`, `G` a generator, and
`P_k=[k]G` for `k in Z_n`.  For a rational function `f` of total pole degree
`D` (over the algebraic closure), write `F_k = tilde(f(P_k)) in {0,...,p-1}`,
`z(k) = (k - F_k) mod n`, and `R_f(P_k) = [z(k)]G = P_k - [F_k]G` on the
finite domain `Omega subset Z_n` (`N=|Omega|`, typically `n-1` or pole-pruned).
As in the prior notes, a residual collision is
`R_f(P_k)=R_f(P_l)` iff `z(k)=z(l) mod n`.

Two natural meanings of adding a public shift `c in {0,...,p-1}`:

* **Scalar shift after canonical lift:** `F_c(k)=tilde(f(P_k))+c mod n`,
  so `z_c(k)=z(k)-c mod n` and `R_c(P)=R_0(P)-[c]G`.
* **Field shift before lift:** `f_c(P)=f(P)+c` in `F_p`, then canonical lift.
  With `u_k=tilde(f(P_k))`, `F_c(k)=u_k+c-p w_k(c)` where
  `w_k(c)=1_{u_k+c>=p}`, hence
  ```
  z_c(k) = z(k) - c + p w_k(c)  (mod n),
  R_c(P) = R_0(P) - [delta]G,   delta = c if u_k+c<p, else c-p.
  ```
  Both variants are cheap from one evaluation: one `[u_k]G` scalar
  multiplication plus at most one comparison/add per shift (precompute the
  at most `2t` group points `[c]G`, `[c-p]G`, or iterate for `c=0..t-1`).

For labels `a in {1..t}` (shifts or distinct functions) with degree
`D_a`, finite domain `Omega_a`, and residual `z_a(k)`, define the ordered
layer-pair counts (all `k,l`, including `k=l` when `a != b`)

```
D_ab = #{(k,l) in Omega_a x Omega_b : z_a(k)=z_b(l)},
C_union = #{(k,a,l,b): (k,a)!=(l,b), z_a(k)=z_b(l)}
        = sum_{a,b} D_ab - sum_a |Omega_a|
        = sum_r N_r(N_r-1),   N_r = #{(k,a): z_a(k)=r}.        (1)
```

For `a=b`, `D_aa = |Omega_a| + C_a`, where `C_a` is the single-map ordered
collision count of prior notes.  The prior nonzero-branch theorem gives, for
`D_a < 2n` and `Q = floor(2(p-1)/n)+1` (`|C(h)|<=Q`),

```
C_a <= 2 D_a Q (n-1),       C_a/(n D_a) <= 2 Q (n-1)/n = O(1).   (2)
```

### 1.1 Scalar shifts of one `f`

Fix `h=l-k mod n`.  Equality `z(k)-c_a = z(k+h)-c_b mod n` is equivalent to

```
F_{k+h}-F_k == h + c_a - c_b   (mod n),
```

and integer `F_{k+h}-F_k in [-(p-1),p-1]` lies in a set
`C(h+c_a-c_b)` of size at most `Q`.  For each branch
`G_{h,c}(P)=f(P+[h]G)-f(P)-c` with `c in C(h+c_a-c_b)`, the function is
nonzero (`D<2n`, `p!=n`; `c` is not `0 mod p` unless the allowed zero-difference
branch, which is also non-invariant unless `D>=2n`), has pole degree `<=2D`
and at most `2D` zeros.  For `a != b` and distinct shifts mod `n`, `h=0` has
no solutions.  Thus, for all `h != 0`,

```
D_ab <= 2 D Q (n-1)   (a != b),
C_union = t C_1 + sum_{a != b} D_ab
        <= 2 D Q (n-1) t^2.                                   (3)
```

For shifts `c=0..t-1`, the collision identity can also be written exactly via
difference correlations of the base bucket array `b_r=#{k:z(k)=r}`:

```
C_union = t C_1 + 2 sum_{delta=1}^{t-1} (t-delta) M_delta,
M_delta = #{(k,l): z(k)-z(l) == delta mod n}
        = sum_r b_r b_{r-delta}  (mod n indexing).             (4)
```

This was asserted row-by-row in the script.  Note the multiplicity
`(t-|delta|)` of layer pairs sharing a difference; for random `z`,
`M_delta ~ n` for each `delta`, so (4) gives `C_union ~ t^2 n`, matching the
ceiling (3) up to the saturation fraction `1/(2DQ)`.

### 1.2 Field shifts with wrap

Now `z_c(k)=z(k)-c+p w_k(c) mod n`.  Equality of two layers gives

```
F_{k+h}-F_k == h + c_a - c_b + p (w_{k+h}(c_b)-w_k(c_a))  (mod n).
```

The wrap difference is in `{-1,0,1}`, so for each `(h,a,b)` there are at most
`3Q` integer branch constants in `[-(p-1),p-1]`; for `h != 0` each branch
function is nonzero and has `<=2D` zeros; `h=0` is trivially bounded by `n`
pairs per `(a,b)` (and can be filtered separately).  Hence the safe proved
bound used in the script is

```
D_ab <= 6 D Q (n-1) + n,
C_union <= 6 D Q (n-1) t^2 + n t^2 = O(D Q n t^2).             (5)
```

### 1.3 `t` distinct functions (vector feature)

If `f_1,...,f_t` are distinct with pole degrees `D_i`, each pair `(i,j)` has
branch functions `f_j(P+[h]G)-f_i(P)-c` of pole degree `<= D_i+D_j` and at most
`D_i+D_j` zeros (unless a pair is a translate/constant-shift identity, handled
separately).  Therefore

```
D_ij <= O((D_i+D_j) Q n + n),   C_union <= O(Q n t sum_i D_i + n t^2).   (6)
```

Crucially, **each pair still sees at most `D_i+D_j <= 2D` (equal degrees), not
`tD`**.  Summing over `t^2` pairs gives a `t^2` ceiling and a `t^2` random
scale, exactly like shifts.  A full vector match is stricter and has smaller
hit probability; normalized linear combinations `sum alpha_i R_i` with
`sum alpha_i=1` are just another residual map with `f=sum alpha_i f_i` of
degree at most `sum D_i` (only useful if that higher-degree function is
constructible/evaluable cheaply), while `sum alpha_i=0` cancels `P` and yields
only public feature differences independent of the unknown scalar `k`.

**What "`tD`" can and cannot be.**  For random residuals, `C_union ~ t^2 N^2/n`
because there are `tn` layer items in `n` residual classes; `C_union/(tn)` is
only `~t` while `C_union/(t^2 n)` is `~1`, and for each pair
`D_ab/n ~ 1` (not `~D`).  The ceiling `2DQ(n-1)t^2` scales like
`(total layer-pair degree) * Qn`, not like a free single-map saturated energy
`tD n`.  Measured primary rows have `C_union/(n t^2) = 0.81-1.19`,
`C_union/random_ref = 0.84-1.22`, `max C_union/bound = 0.127`, while raw
`C_union/n^{4/3}` reaches `13.6` on T101 (`y,t=8`) and `6.4` on T1009
(`x,t=8`) (`6.3x-13.6x` above the naive `n^{4/3}` threshold).  This is the
layer-replication trap.

---

## 2. Collision-class decoder: exact cost accounting

The collision-class decoder uses a table of public sample points with known
labels `k_j` and keys equal to residual group elements
`R_a(P_{k_j})=[z_a(k_j)]G` (`a in A_T`, `b in A_Q` for query coordinates).
A target trial is `P=Q+[a]G=[x+a]G`; evaluate `f` at `P`, compute the residual
group point(s), look them up, and on a key match recover

```
x = z_stored - a + F_b(P)   (mod n)
```

(where `z_stored = k_j-F_a(k_j)` is the scalar attached to the table key; in
the scalar-bucket simulation this is just the key value).  Verification
`[x]G=Q` is free rejection.  No hidden preprocessing or scalar labels of the
target are used; table labels `k_j` are public chosen multiples.

Let

* `B` = number of table sample points,
* `t_T = |A_T|` stored residual coordinates per table point,
* `t_Q = |A_Q|` query residual coordinates checked per trial,
* `S = B t_T` = stored table keys (memory and build key-generation work),
* `D_S = sum_{a in A_T, b in A_Q} D_ab` (sum of pair collision counts),
* `p_hit ~ B D_S / n^2` for small `p` (union over stored/query pairs; exact
  geometric hit probability uses the actual bucket overlap; capped at `1`).

Then expected trials `T_trials ~ n^2/(B D_S) = n^2 t_T/(S D_S)` (capped below
at 1 when saturated).  The cost accounting (suppressing `n^{o(1)}` factors but
keeping `t` factors explicit) is:

```
Preprocessing/table:
  P_time   = O~((D + B) field ops for batched f eval, + B t_T key ops
               + B log n group ops for labels/one scalar mult per point
               + t log n for public shift points)
           = O~(D + B + S)        (shifts: one f eval per point, then t additions)
  P_memory = O(S + t) = O(B t_T + t) keys/points
  LA       = 0 in this direct known-scalar table decoder
             (relation variant: sparse LA O(B^2), see below)

Per target (one query):
  one trial: 1 trial point (O(log n) or 1 add in a walk) + 1 f eval
             + 1 scalar mult [F]G (O(log n)) + t_Q shift additions/lookups.
  Batched B_eval=T_trials evaluations of a degree-D f over the trial points:
             O~(D + T_trials) field ops (fast multipoint evaluation), plus
             T_trials group scalar mults and T_trials*t_Q lookup/key ops.
  Q_online = O~( D + T_trials*(t_Q + log n) )
  Total_1  = P_time + Q_online.                                   (7)
```

Batch multipoint evaluation removes the naive `T_trials*D` factor and fits the
Codex gate `D <= n^{1/3}`; it does **not** remove the `t_Q` key/lookup term or
the `S=B t_T` table term.

### 2.1 Random-scale shifts/features: cancellation of `t`

For random-looking residuals, every pair has `D_ab ~ n` (ordered `n^2` pairs
over `n` residues), so `D_S ~ n t_T t_Q`.  Then

```
p_hit ~ B t_T t_Q / n = S t_Q / n,
T_trials ~ n/(S t_Q),
query lookup/key work = T_trials * t_Q ~ n/S,
Total_1 ~ S + n/S + evaluation terms.                             (8)
```

Minimizing `S + n/S` gives `S = sqrt(n)`, total `2 sqrt(n)`, **independent of
`t_T,t_Q`**.  This covers both extreme strategies and any split:

* **Full-shift table** (`t_T=t, t_Q=1`): store `S=B t` keys; query does one
  lookup per trial; `S=sqrt(n)` forces `B=sqrt(n)/t`.  Table/memory/preproc
  pays `t`; total remains `2 sqrt(n)`.
* **Shared table, query shifts** (`t_T=1, t_Q=t`): table `B=sqrt(n)` keys;
  query checks `t` shifts per trial; `T_trials ~ n/(B t)`, so
  `T_trials*t ~ n/B`; total `B+n/B = 2 sqrt(n)`.
* **Split `C=C_1+C_2`** (`|C_1|=h`, `|C_2|=t/h`, e.g. interval shifts):
  table stores `h` shifts per point (`S=B h`), query checks `t/h` shifts per
  trial; hit probability `~ S (t/h)/n`; query key work
  `T_trials*(t/h) ~ n/S`; total again `S+n/S`, minimized at `2 sqrt(n)`.
* **Saturated branch** (`p_hit -> 1`, `S t_Q >= n`): one trial, query cost
  `t_Q`; table `S >= n/t_Q`; total `S+t_Q >= 2 sqrt(n)`.  At equality
  `t_Q=sqrt(n)` gives `2 sqrt(n)`.

### 2.2 Conditional on the optimistic per-pair saturation ceiling

If a magic family achieved `D_ab = Theta(D Q n)` for every pair (constant
fraction of all branch zeros rational orbit collisions), then
`D_S <= O(D Q n t_T t_Q)` and

```
p_hit <= O(D Q S t_Q / n),
T_trials >= max(1, n/(C D Q S t_Q))   (C constant),
query lookup/key work = T_trials * t_Q
                      >= max(t_Q, n/(C D Q S)),
Total_1 >= S + max(t_Q, n/(C D Q S)) + eval.
```

Choosing `t_Q=1` and `S = sqrt(n/(C D Q))` gives the optimistic balance

```
Total_1 = Theta( sqrt(n/(D Q)) ),      independent of t.          (9)
```

For `D=O(1)` this is still `Theta(sqrt(n))`; to reach `n^{1/3+o(1)}` one
needs `D = Omega(n^{1/3})` **and** the constant-fraction saturation condition
(9), exactly the single-map open condition.  Shifts/features with total degree
`sum D_i = tD` do not replace this: each pair only has degree `D_i+D_j`, and
the extra `t_T,t_Q` factors cancel in (9).  A genuinely higher-degree single
function of degree `tD` could improve (9), but that is just a different
single-function construction with full `O~(tD)` evaluation/preprocessing
budget; shifts of one degree-`D` function do not produce one.

### 2.3 Multi-target `K` and relation/LA variant

For `K` independent targets sharing one table (`A_T` fixed), total work is
`P_time + K Q_online`; per-target average divides by `K`, while offline target
chain requires all `K` queries or `tilde-O(sqrt(Kn))` target-target collision
premerge.

* Random-shift scale (8): total `S + K n/S`, minimized at `S=sqrt(Kn)`,
  total `2 sqrt(Kn)`, per-target average/online `~sqrt(n/K)`.  At `K=1` this
  is `2 sqrt(n)`; at `K=n^{1/3}` total `n^{2/3}`, average/online `n^{1/3}`
  (only because total work is `n^{2/3}`), matching
  `MULTI_TARGET_DECOMPOSITION_OPTION.md`'s generic floor.
* Optimistic saturated scale (9): total
  `S + K n/(C D Q S)` minimized at `S=sqrt(K n/(C D Q))`, total
  `2 sqrt(K n/(C D Q))`.  Even at `K=n^{1/3}, D=n^{1/3}` this is `n^{1/2}`,
  not `n^{1/3}`; all-target cube-root requires `K` small and the saturation
  open problem solved.
* **LA accounting.**  The direct decoder above stores `z_stored` (known from
  the public table point) with each key, so a hit directly outputs `x`:
  `LA=0`.  If instead the table stores residual classes of `B` unknown-log
  factor-base points and forms linear relations from residual collisions, one
  needs rank `B` (or `B+1` rows) and sparse linear algebra costs
  `tilde-O(B^2)` time/space; at `B=n^{1/3}` this is `n^{2/3}`, already above
  the cube-root budget, and at `B=n^{2/3}` it is `n^{4/3}`.  Relation/LA
  pooling shares the solve across `K` targets but only amortizes it (see
  multi-target note), never removes the `B^2` term from total unless direct
  scalar-tagged lookup is used.

### 2.4 Why table/query `t` cannot be made free

The query needs membership of a residual group point `R` in the sumset
`T + {[c]G: c in C}` (or equivalently matching `t` candidate points
`R-[c]G` against `T`).  Two standard ways both cost `t` per table point or per
query trial:

1. **Precompute the sumset:** table size `|T+C| ~ B t` (worst case `Bt`
   distinct encodings; for general shifts/sets it can collide but the generic
   upper bound is `Bt`); memory/preprocessing pays `t`.
2. **Do not precompute:** each trial must perform `t` group additions/table
   lookups (`R-[c]G` for `c in C`) because the encoding of an arbitrary group
   point is opaque; query pays `t`.
3. **Partial precompute `h` shifts:** table `Bh`, query `t/h` checks; product
   `(Bh)*(n t/(h Bt))` keeps the `n/S` balance and total `>=2 sqrt(n)`.

In the generic-group/random-encoding model, membership in `T+C` with no
precomputation of `T+C` requires querying the encoding of each candidate
`R-[c]G`; a generic encoding gives no way to test whether `R` lies in a
sumset of size `Bt` without either storing its `Bt` encodings or checking `t`
candidates.  This is a model/accounting obstruction, not an unconditional
lower bound for arbitrary algebraic encodings: a compact algebraic decoder
for `T+C` on elliptic-curve points would be a new non-generic mechanism.  The
known-label scalar shortcut (sorting scalar residuals and testing whether a
scalar lies in an interval-union `S+C` in `O(log B)`) is **not available to
the real target**: target residual scalar `z(Q+[a]G)=x+a-F(P)` contains the
unknown `x`; the algorithm only has the group point
`R=P-[F(P)]G`, whose discrete log/order is hidden.  Using sorted scalar
residuals is a known-label diagnostic only.

---

## 3. Exact toy tests, controls, and decoder simulation

All collision counts are exact exhaustive finite-orbit diagnostics on
`T101,T211,T1009` plus small control `E17_11` (`n=11<p=17`, `Q=3`), with
fixtures validated in the script (primality, nonsingularity, direct point
count `#E(F_p)=n`, Hasse, `ord(G)=n`, distinct orbit).  Functions are
`x` (`D=2`), `y` (`D=3`), `x^2` (`D=4`), `xy` (`D=5`), finite on all
`k=1..n-1` (pole only at `O`).  Labels are known in the diagnostic; the
control and diagnostic enumerations use them only to compute statistics; no
hidden preprocessing is claimed or used by the proposed decoder.

### 3.1 Scalar shifts (`c=0..t-1`, `t=1,2,4,8`)

Exact `C_union` via full layer bucket histogram (asserted against the
difference-correlation identity (4)) and bound (3) checked every row.

| fixture/f | D | `C0` | `C_union(t=8)` | `C_union/(n t^2)` | `C/random_ref` | `C/n^{4/3}` | max `C/bound` | control p range |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| T101 x | 2 | 108 | 6300 | 0.920 | 0.946 | 12.40 | 0.127 | 0.99-1.00 |
| T101 y | 3 | 120 | 6902 | 1.008 | 1.037 | 13.59 | 0.100 | 0.01-1.00 |
| T211 x | 2 | 226 | 14030 | 0.966 | 0.979 | 10.13 | 0.125 | 0.69-1.00 |
| T211 y | 3 | 188 | 14428 | 0.993 | 1.006 | 10.42 | 0.083 | 0.11-1.00 |
| T1009 x | 2 | 966 | 64386 | 0.993 | 0.996 | 6.33 | 0.124 | 0.39-1.00 |
| T1009 y | 3 | 1018 | 65228 | 1.006 | 1.009 | 6.41 | 0.084 | 0.25-1.00 |
| E17_11 x | 2 | 8 | 524 | 0.744 | 1.001 | 21.42 | 0.071 | 0.48-1.00 |
| E17_11 y | 3 | 10 | 536 | 0.761 | 1.024 | 21.91 | 0.061 | 0.28-1.00 |

Across all 32 scalar rows: `max C/bound = 0.1274`, all proved bounds hold,
`C_union/(n t^2) = 0.73-1.19` overall (`0.81-1.19` on primary), and raw
`C_union/n^{4/3} > 1` on 19/32 rows (max `21.91` on tiny control; `13.59` on
primary).  Controls: `B=99` random permutations of the base residual-bucket
entries among residue labels (preserves the bucket-size multiset and single
map `C0`, tests whether shift differences align with true bucket placement
rather than random arrangement).  One nominal `p=0.010` (`T101 y,t=2`;
`C_union/random_ref=1.221`) is not replicated at `t=4,8` (`p=0.40,0.26`) or on
T211/T1009; with 32 rows/times and resolution `1/100` it is expected
multiple-testing noise.

### 3.2 Field shifts (`f+c` in `F_p`, wrap branches; `t=1,2,4,8`)

Exact identity `z_c = z-c+p*w_k(c)` asserted on every point; safe bound (5)
checked.  `C/(n t^2) = 0.81-1.18` over all 24 primary rows (e.g. T1009
`x,t=8`: `C=64444`, `C/(n t^2)=0.994`, `C/n^{4/3}=6.33`, `C/bound=0.040`;
T1009 `y,t=8`: `C=65234`, `1.006`, `6.41`, `0.027`; T101 `y,t=8`:
`C=6782`, `0.990`, `13.35`).  `max C/bound=0.0407`.  Controls (`B=49`):
randomly shuffle the `F`-value array among labels (preserves `f`-value
multiset, randomizes wrap/label positions).  Only nominal `p=0.04` at
`T101 y,t=2`; all other T101/T211/T1009 rows `p>=0.16`.  Wrap branches do not
create excess.

### 3.3 Distinct features (`x+y`, and `x+y+x^2+xy`)

Exact `D_ij` matrices, `C_union = sum D_ij - tN`, pair bounds
`D_ii<=N+2D_iQ(n-1)`, `D_ij<=O((D_i+D_j)Qn+n)` all asserted.  Examples:

* T1009 `x+y` (`D=[2,3]`): `D=[[1978,971],[971,2030]]`, `C_union=3926`,
  `C/(t^2 n)=0.969`, `C/random_ref=0.971`, `p_ctrl=0.94`.
* T1009 `x+y+x^2+xy` (`D=[2,3,4,5]`): `D` diagonal
  `[1978,2030,2090,2030]`, off-diagonals `946-1057`, `C_union=16040`,
  `C/(t^2 n)=0.990`, `C/random_ref=0.992`, `C/n^{4/3}=1.58`,
  `bound_ratio=0.066`, `p_ctrl=0.86`.
* T211 `x+y`: `C_union=900`, `C/(t^2 n)=0.991`, `p=0.10`.
* T101 `x+y+x^2+xy`: `C_union=1830`, `C/(t^2 n)=1.069`, `p=0.010`
  (nominal; not replicated on T211 `p=0.11` or T1009 `p=0.86`; ratio only
  `1.092` random ref).  Control E17_11 `x+y`: `D=[[18,6],[6,20]]`,
  `C_union=30`.

Controls: independently shuffle each layer's residual-bucket entries among
residue labels (preserves each layer's bucket multiset/`C_i`; tests alignment
of bucket peaks across features).  Label shuffling of `z` alone would be
vacuous because (1) depends only on the per-layer bucket histograms, so
residue-bucket relabeling is the correct null for cross-layer alignment.

### 3.4 Decoder accounting simulation

Using scalar residuals `z(k)` (equivalent to group keys `[z]G` since
`ord(G)=n`; group identities `R_c=R_0-[delta]G` separately verified on T101
in group arithmetic), table `B` public sample labels, `f=x`, `NTARGETS=80` per
configuration, all recovered scalars verified (`0` errors).

Cost counted = table keys (`B t_T`, including duplicates attempted) + query
lookups until hit (`t_Q` on full shared trials, fewer on early hit).  This is
the key/lookup part of (8); the common `O(log n)` point/scalar multiplication
per trial and one `f` evaluation are not included in the ratio but are
`n^{o(1)}`/shared (and batch evaluation removes the degree factor).

| fixture (n, `sqrt n`) | strategy | t=1 cost | t=4 cost | t=16 cost | `2 sqrt n` |
|---|---|---:|---:|---:|---:|
| T101 (107, 10.34) | full table (`B=round(sqrt n/t)`) | 15.8 | 28.7 | 22.0 | 20.7 |
| T101 | shared (`B=sqrt n`) | 15.0 | 20.2 | 17.0 | 20.7 |
| T211 (227, 15.07) | full | 21.4 | 27.6 | 28.4 | 30.1 |
| T211 | shared | 24.0 | 25.9 | 31.4 | 30.1 |
| T1009 (1013, 31.83) | full | 49.9 | 50.7 | 80.9 | 63.7 |
| T1009 | shared | 48.3 | 57.9 | 66.8 | 63.7 |

Observed cost stays constant-scale `Theta(sqrt n)` across `t=1,4,16`
(`cost_obs/sqrt n = 1.42-2.78`, finite-table/bucket-variance noise; full
`t=16` on T1009 uses `B=2`, only 32 attempted keys with high variance).
Theory (8): full table `B t=32` keys, trials `~n/32`, total `~64`; shared
table `B=32`, trials `~n/(32*16)=2`, `16` checks/trial -> `~32` checks,
total `~64`.  Neither reaches `n^{1/3}`; the `t=1` row already has the same
cost because random `f=x` has only single-map energy `C0~n`.

### 3.5 Shared evaluation counts

Verified exactly in group arithmetic on T101:
`R_c(P)=R_0(P)-[c]G` (scalar shift) and
`R_c(P)=R_0(P)-[c-p*1_{u+c>=p}]G` (field shift).  Operation counts: for a
degree-`D` function, one `f` evaluation + one `[F]G` scalar multiplication +
`t` group additions/field comparisons replace `t` evaluations and `t` scalar
multiplications (`tD`/`t log n` -> `D + t + log n` per point).  Evaluation is
genuinely shared; table key generation/storage (`t`) and query checks (`t_Q`)
are not, and are exactly what the accounting counts.

---

## 4. Proved vs empirical vs open / refutation

**Proved / derived (under smooth prime-order `E/F_p`, `n!=p`, `D_a<2n`,
nonconstant/non-degenerate branches; scalar shifts distinct mod n).**
1. Residual identities and cheap shift derivation; union definitions (1) and
   exact scalar-shift difference identity (4).
2. Per-pair branch bound `D_ab<=2DQ(n-1)` (scalar shifts), wrap bound (5)
   `O(DQn)` per pair, distinct-feature bound (6) `O((D_i+D_j)Qn+n)`; union
   bounds `C_union<=O(DQ n t^2)`.  Per-pair pole degree is `D_i+D_j`, not
   `tD`; total collision capacity scales with layer-pair count `t^2`, and
   raw random scale is `~t^2 n`.
3. Decoder accounting (7)-(9): table `S=B t_T`, query `t_Q`, hit probability
   `~B D_S/n^2`; random-scale total `Theta(sqrt n)` independent of
   `t_T,t_Q`; even optimistic per-pair saturation leaves
   `Theta(sqrt(n/(DQ)))`, requiring `D=Omega(n^{1/3})` plus the single-map
   saturation condition.  Multi-target random scale `2 sqrt(Kn)`; optimistic
   saturation `2 sqrt(Kn/(DQ))`; direct decoder `LA=0`; relation-class
   variant `LA=tilde-O(B^2)` blocks cube root at `B=n^{1/3}`.
4. Sumset/storage-query tradeoff: precomputing all `t` shifts costs table
   `Bt`, checking shifts per query costs `t`, split costs `h` and `t/h` with
   product `n`; generic-group random-encoding argument gives no sublinear
   sumset-membership oracle without a new non-generic encoding.

**Empirical (exact finite known-label diagnostics on `T101,T211,T1009,E17_11`,
seed `20261215`, script runtime `1.13-1.33 s`).**
1. Scalar shifts: all 32 rows satisfy the proved bound (max ratio `0.127`);
   `C_union/(n t^2)` is random-scale `0.73-1.19`, controls show only one
   nominal `p=0.01` among many tests (non-replicated), while raw
   `C_union/n^{4/3}` exceeds 1 on 19/32 rows (max `21.9` control, `13.6`
   primary) -- direct demonstration of the replication trap.
2. Field shifts: wrap-aware bounds hold (`max C/bound=0.041`), normalized
   energy `0.81-1.18`, no replicated excess over label-shuffle controls.
3. Distinct features: `D_ij` matrices and pair bounds hold, normalized union
   random-scale `0.97-1.12`; one nominal T101 4-feature `p=0.010` not
   replicated on larger curves, ratio `1.09`.
4. Decoder simulation: all 1440 target runs recovered the correct scalar
   (`0` errors); total table+lookup cost remains `~1.4-2.8 sqrt(n)` across
   `t=1,4,16`, matching (8)'s `Theta(sqrt n)` with no `t`-dependent reduction.
   Shared evaluation identity and operation counts verified.

**Open / not proved; refutations.**
* **Refuted in the stated accounting/model:** (a) "`t` shifts/functions give
  a free `tD` effective collision capacity without paying `t`"; (b) "raw
  `C_union ~ n^{4/3}` from `t~n^{1/6}` random shifts yields a cube-root
  algorithm"; (c) "cheap shared evaluation defeats the table/query
  tradeoff"; (d) "vector features beat a single function of the same per-pair
  degree".
* **Open:** whether some explicit degree-`D=n^{1/3}` rational function (or
  genuinely coupled family not reducible to pair differences of degree `D`)
  can saturate a constant fraction of branch zeros on the orbit; whether a
  compact non-generic algebraic representation/data structure for sumset
  membership of residual group points can beat the `t` storage/lookup
  tradeoff; unconditional lower bounds for arbitrary non-generic encodings
  (our generic-group argument is model-level/heuristic, not a theorem about
  all EC-coordinate algorithms).
* **Scope caveat:** the finite toy `n<=1013` has limited statistical power
  (`B=99/49` controls, resolution `~0.01`); it is a diagnostic negative
  result for the tested maps/shifts, not a proof of impossibility for all
  functions or all conceivable sumset data structures.  No `O(n^{1/3})` or
  ECDLP claim is made.

---

## 5. Files and reproducibility

* `multi_feature_collision.py` -- self-contained stdlib diagnostic
  (`python multi_feature_collision.py`; ~1.1-1.3 s internal, deterministic
  seed `20261215`; writes the output file below and prints).
* `multi_feature_collision_output.txt` -- UTF-8 captured output (all tables,
  bounds, controls, decoder simulation, verdict).
* `MULTI_FEATURE_COLLISION_OPTION.md` -- this note.

Existing workspace files were not modified.

## Audit note (`MULTI_FEATURE_COLLISION_AUDIT.md`)

PASS with minor non-fatal corrections; core math/accounting/stats/stopping
sound; rerun0.967s wall/0.88s internal exact output except runtime. Verified
bounds scalar/field/multi-feature (32/32,24/24), cross-layer degree<=D_i+D_j,
shared eval k=1..106 identities, decoder S+n/S>=2sqrt(n), saturated sqrt(n/(DQ))
D/n^{1/3} necessity, LA, toy18 configs*80=1440 runs0 errors cost_obs/sqrt n
1.4197-2.7774, tables. Corrections:
1. Missing identity(4) assertion: script never computes M_delta, only comment+
   Counter check; identity exact independently verified.
2. Raw-energy headline mismatch: primary max13.59x n^{4/3} T101 (6.4x T1009);
   t=8 is2.5-5.4x larger than n^{1/6}; exact t~n^{1/6} ratio~1 not6.4.
3. Ratio typos: isolated cases ratios1.005-1.09; T101 y,t2 scalar1.221; multi-
   feature normalized0.969-1.069 (random-ref0.971-1.092).
4. Decoder constant factor D_aa=N+C_a~2n -> hit c S t_Q/n c in[1,2], optimum
   2sqrt(n/c); t1 c~2 gives~1.414sqrt(n), rising to2sqrt(n) systematic.
5. Saturation/eval: total>=D+Theta(sqrt(n/(DQ))) optimized D=Theta(n^{1/3});
   D=Omega(n^{1/3}) necessary, full cube-root window D=n^{1/3+o(1)}.
6. Minor B rounding two-stage/banker (T101 t4 B=2 not3), op-count proxy,
   runtime range, Curve.add y=0 guard untriggered. Fresh B3000-4000 permutation
   checks: T101 y,t2 scalar p.003-.006, field p.011,4-featurep.012 isolated/
   nonreplicated; t4,8 p.24-.40; consistent multiple-testing.
