# Tensor slice / partition / analytic rank for elliptic addition and kSUM tensors

**Date:** 15 Dec 2026
**Status:** negative / obstruction report. Tensor-rank compression does **not**
give a sub-`B^3` single-target 6SUM query, does not give a sub-`B^4` relation
pipeline, and does not yield an `O(n^(1/3+o(1)))` algorithm. No such claim is
made; any cube-root claim would require independent review and a concrete
algorithm, which is absent here.
**Code:** `TENSOR_SLICE_RANK_OPTION_toy.py` · **Output:**
`TENSOR_SLICE_RANK_OPTION_output.txt` (deterministic, ~2.4 s).
**Scope:** prime-field prime-order curves `E/F_p`, `#E(F_p)≈p` (usually prime
order `n` so `E(F_p)≅Z/n`), unlabelled factor base of size `B`, coefficient
field primarily `K=F_p` (toy exact ranks over `GF(2)`/`GF(3)`). Bernstein–Lange
preprocessing is excluded. No existing file was modified.

---

## 1. Tensors and rank notions

Let `G=E(F_p)` (finite abelian, `|G|=n≈p`), `S⊂G`, `|S|=B`, target `R∈G`,
and `m∈{3,6}`. Work in coordinates indexed by `S`, over a field `K`.

1. **Fixed-target solution tensor**
   ```
   T_{m,R,S} : S^m -> K,    T(x_1,...,x_m) = 1[ x_1+...+x_m = R ].
   ```
   This is the 0/1 witness tensor for one bounded-decomposition query.
2. **Full-target / addition tensor**
   ```
   A_{m,S} : S^{m+1} -> K,  A(x_1,...,x_m,y) = 1[ x_1+...+x_m = y ].
   ```
   For `m=2` (or after merging a coordinate with `-` sign) the `m=3`,
   `R=0` tensor is the multiplication tensor of the group algebra `K[G]` on
   the full group when `S=G`.
3. **Elliptic `x`-coordinate kernel tensor** on `X⊂F_p` (a set of
   `x`-coordinates of factor-base points):
   ```
   T^E_X(x_1,x_2,x_3) = 1[ S_3(x_1,x_2,x_3)=0 ],
   ```
   where the degree-(2,2,2) Semaev polynomial `S_3` vanishes iff there are
   signs `ε_i∈{±1}` and `y_i` with `(x_i,y_i)∈E` and
   `ε_1P_1+ε_2P_2+ε_3P_3=O`. The sign/`x`-orbit factor only doubles `B`
   (constant factor) and does not change any exponent below.

**Ranks.** For a tensor `T` on product sets `S_1×...×S_d`:

- **slice rank** `sr(T)`: minimum `r` such that `T` is a sum of `r` terms
  `f(x_i)·g(other coordinates)` for some coordinate `i`.
- **partition rank** `pr(T)`: minimum `r` such that `T` is a sum of `r` terms
  `f(x_A)·g(x_{A^c})` for a nonempty proper partition `A ⊔ A^c=[d]`.
  Always `pr(T)≤sr(T)`. For `d=3` every bipartition has a singleton side, so
  `pr(T)=sr(T)`. For `d=2` both equal matrix rank.
- **analytic rank** (for `T` viewed as a `d`-linear form over `F_q`, here
  `q=p`): `ar(T)=−log_q bias(T)`, where
  `bias(T)=Pr_{X_2,...,X_d}[T(·,X_2,...,X_d)≡0]`.
  Standard facts: `ar` is subadditive (Lovett 2019), `ar(T)` is at most a
  constant multiple of `sr(T)`/`pr(T)`, and for fixed order `d` over a finite
  field, `pr(T)` is at most quasilinear in `ar(T)` (Moshkovitz–Zhu 2022/24).
  Thus analytic rank and partition rank have the same qualitative
  lower-bound power, up to constants/logs depending on `d,q`.

**Two elementary rank facts used repeatedly.**

- **Diagonal tensor:** if `T` is supported only on `(a,a,...,a)` for
  `a∈A` with nonzero diagonal entries, then
  `sr(T)=pr(T)=|A|` (Tao; partition-rank version Naslund). More generally,
  if a restriction `T|_{A_1×...×A_d}` is diagonal of size `t` (nonzero only
  for matched `t` tuples, nonzero there), then `pr(T)≥t` and `sr(T)≥t`.
- **Group-algebra rank in the semisimple case:** for a finite group `H`
  with `char K∤|H|`, the slice rank of the multiplication tensor of `K[H]`
  equals `|H|` over any field of that characteristic; this follows by scalar
  extension to the algebraic closure and semisimplicity (recorded in Pratt
  2022, proof of Thm. 1.4/Lemma 2.5). This applies to `G=E(F_p)` itself
  whenever `n≠p` (then `p∤n`), and to any subgroup/coset `H` of order `B`
  with `p∤B`.

---

## 2. General compression bounds for `T_{m,R,S}`

Fix `S⊂G`, `|S|=B`, `R∈G`. Let
```
M_R = # { (x_1,...,x_m)∈S^m : x_1+...+x_m=R }
```
be the number of **ordered** witnesses.

### Proposition 1 (universal upper and diagonal lower bounds)

For every `m≥2`:
```
pr(T_{m,R,S}) ≤ sr(T_{m,R,S}) ≤ min( B, M_R ).
```
- `sr≤B`: slice on the first coordinate,
  `T = sum_{a∈S} 1[x_1=a] · T(a,x_2,...,x_m)`.
- `≤M_R`: write `T` as the sum of at most `M_R` single-edge tensors
  `1[x_1=a_1]···1[x_m=a_m]`, each of slice/partition rank 1.
- Consequently `pr=0` iff `T=0` iff `M_R=0`; and if `M_R=O_m(1)` then both
  ranks are `O_m(1)`.

If `t_R` is the largest size of a diagonal restriction (matched `t_R`
solutions with no other solution among the chosen coordinate sets), then
```
t_R ≤ pr(T_{m,R,S}) ≤ sr(T_{m,R,S}) ≤ min(B, M_R).
```
For `m=3`, `pr=sr`; for `m=6`, `pr≤sr` and both are at most `B`
(and at most `M_R`).

**Flattening ranks are not partition-rank lower bounds.** The `3|3`
flattening of `T_{6,R,S}` has rank at most `B^3` (for a random Sidon-like `S`
at critical density, its rank is the number of paired triple sums, of order
`B^3` when `n≲B^3`). That is the MITM table rank for the *one* bipartition
`{1,2,3}|{4,5,6}`; partition rank allows singleton partitions too, so the
true bounds are `pr≤sr≤B`, not `B^3`. Thus the `B^3` MITM barrier is a
matrix-flattening/table barrier, **not** a partition-rank barrier.

### Analytic-rank bounds

View `T=T_{m,R,S}` as a `d=m`-linear form on vector spaces of dimension `B`
over `F_p`. If `M_R` witness edges, subadditivity (Lovett 2019) and the
rank-one edge computation give
```
ar(T) ≤ c_{m,p} · M_R,       c_{m,p} = −log_p( 1 − (1−1/p)^{m−1} ) ∈ (0,1],
```
so `ar(T)` is also small in the sparse regime (`c_{m,p}→1` as `p→∞`).
Qualitative equivalence with partition rank (up to `O_m(1)` and
`log_p(ar+1)` factors) also gives `ar(T) ≤ O_{m,p}(min(B,M_R))`.
Conversely, proving a large analytic-rank lower bound would imply lower
bounds on `pr,sr`; but no such lower bound is known for the critical
equation tensors, and the subadditivity bound shows it is **false** when
`M_R=O(1)`. Analytic rank therefore adds no leverage in the hard sparse
regime.

### What rank bounds do and do not imply for algorithms

A partition-rank decomposition
`T_{m,R,S}=Σ_{i=1}^r U_i(x_{I_i}) V_i(x_{J_i})` is a linear/algebraic
compression. It is **not** a search algorithm for a nonzero entry:

- Cancellations between summands can make the support of `T` arbitrary
  inside unions of product supports; nonemptiness of support is not a linear
  functional of the decomposition.
- A decomposition into witness edges explicitly lists witnesses (finding it
  is at least as hard as exhibiting a solution); the tautological rank bound
  `≤M_R` is only useful once `M_R` is small, which is exactly when there are
  almost no/no solutions to find.
- The trivial decomposition `sr≤B` just says "iterate over one coordinate";
  recursively this gives brute force, and a `3|3` matrix decomposition gives
  MITM `B^3`. It does not give a sub-`B^3` search of the remaining product
  unless the factors have an efficiently searchable support/intersection
  structure — none is known.
- Any rank lower bound for `T_{m,R,S}` or `A_{m,S}` is at most `B` because
  `pr≤sr≤B` (when `S` is the first coordinate). So tensor ranks of these
  tensors *cannot even express* an `Ω(B^3)` or `Ω(B^4)` algorithmic barrier.
  Flattening ranks can be `B^3`, but they are only matrix ranks for a fixed
  split, not partition/slice ranks.

**Concrete contradiction to "low rank ⇒ fast query".** At the 3SUM
critical density `n≈B^3`, a uniformly random target has `O(1)` unordered
representations and, if reachable, at most `3!=6` ordered witnesses (plus
tiny repeated-element cases): `pr=sr=O(1)`. Yet 3SUM is conjectured to
require `B^{2−o(1)}` time for a single target. Likewise for 6SUM at
`n≈B^6`, a reachable target has at most `6!=720=O_6(1)` ordered witnesses,
so `pr,sr=O_6(1)`, while any single-target `O(B^{3−ε})` algorithm would
refute the 6SUM conjecture. Thus a low slice/partition rank of the
fixed-target tensor cannot imply a fast query; the hard critical tensors are
precisely the low-rank ones.

---

## 3. Random-like factor bases (standard ECDLP heuristic)

Take `S⊂G=Z/n` a random `B`-subset, equivalently random-like dlog images of
a generic factor base. The expected number of **ordered** `m`-tuples summing
to a fixed uniform target is `B^m/n`. Because `m!` permutations of a tuple
collide to the same sum, it is clearer to count unordered multisets:
expected number of unordered representations is `B^m/(m! n)`.

### `m=3` at `n≈B^3`
```
E[#unordered reps] = B^3/(6n) = Θ(1).
```
- Unreachable target (`prob ≈ e^{−Θ(1)}` bounded away from 0): `T=0`,
  `pr=sr=ar=0`.
- Reachable target in the generic distinct-element case: the support is one
  permutation orbit of size `6` on six distinct coordinate values; the
  tensor is a `6`-edge permutation tensor, so `pr=sr≤6` (and `ar≤6c_{3,p}`),
  an absolute `O(1)` rank. Repeated-element cases have even fewer ordered
  witnesses. In all cases `pr=sr≤min(3,M_R)≤6`.

If `n≫B^3`, the hit probability is `≈B^3/(6n)`, and conditional rank is
still `≤6` (or `0`). If `n=B^c` with `c<3` (dense regime), `M_R≈B^{3−c}`;
the upper bound is `min(B,M_R)` (so `B` once `M_R≥B`, i.e. `c≤2`), with a
diagonal-subtensor lower bound depending on `M_R`; toy exact values for
dense controls are `3–4` at `B=4,N=13`, matching near-full rank.

### `m=6` at `n≈B^6`
```
E[#unordered reps] = B^6/(6! n) = Θ(1).
```
- Uniform target is reachable with constant probability `Θ(1)` (for large
  `B`; tended to `1/720` in the all-distinct regime, up to constants from
  repeated elements). If reachable via one unordered 6-multiset, the support
  is the permutation orbit, at most `6!=720=O_6(1)` edges, hence
  `pr,sr≤720=O_6(1)` (and in all cases `≤min(B,M_R)`). If unreachable, rank
  is `0`.
- If `n≫B^6`, tensor is zero with probability `1−O(B^6/n)` and otherwise
  `O_6(1)` rank.
- If `n=B^γ` with `γ<6`, then `M_R≈B^{6−γ}` and the universal upper bound is
  `min(B,M_R)`; at `γ=5`, both are `Θ(B)`. The exact partition rank in this
  intermediate regime is not determined here; only the general bounds and
  toy values are asserted. At the cryptographic critical point `γ=6`, the
  rank collapses to `O_6(1)`.

**Key observation:** rank compression is strongest (`O(1)`) exactly at the
critical density `n≈B^m` where the kSUM/index-calculus query is
algorithmically hard (`B^2` for 3SUM, `B^3` for 6SUM). It gives no search
mechanism.

---

## 4. Structured coordinate subsets

The table summarizes the bounds; details follow. `M_R` is the ordered
witness count; ranks are over the prime field `F_p` unless noted.

| subset `S` (size `B`) | `m` | witness count `M_R` | `pr,sr` bounds | coverage / algorithmic verdict |
|---|---:|---|---|---|
| random, `n≈B^m` critical | 3 | `O(1)` (typically 0 or 6) | `≤M_R=O(1)` | target hit probability `Θ(1)`; no witness shortcut |
| random, `n≈B^m` critical | 6 | `O(1)` (0 or `≤720`) | `≤M_R=O(1)` | target hit probability `Θ(1)`; no witness shortcut |
| random, `n≫B^m` sparse | 3,6 | hit prob `≈B^m/(m! n)` | `0` w.h.p.; if hit `O_m(1)` | relation rate collapses |
| random, `n=B^c`, `c<m` dense | 3,6 | `≈B^{m−c}` | `≤min(B,M_R)`; diag. lower only | upper saturates at `B` for `c≤m−1` |
| log-coordinate AP / interval | 3 | `Θ(B^2)` central | `≤B`; diag. lower `O(√B)`; toy exact `=B` central | `mS` has `O(mB)` targets: coverage `O(B/n)` |
| log-coordinate AP / interval | 6 | `Θ(B^5)` central | `≤B`; diag. lower `O(B^{1/5})` | coverage `O(B/n)`, negligible at `n≈B^6` |
| small-`x` `X⊂F_p` (`S_3` kernel) | 3 | dense when `R` in range | `≤B`; polynomial method gives no `<B` gain | `x`-kernel; logs random-like; prior query methods `B^4` |
| subgroup/coset `H` or `g+H`, `m=3` | 3 | `B^2` if `R∈3g+H`, else 0 | `pr=sr=B` exactly (`p∤B`) | only `B` of `n` targets per coset; need `n/B` cosets |
| subgroup/coset, `m=6` | 6 | `B^5` if `R∈6g+H`, else 0 | `B` upper; exact lower not claimed | coverage `B/n`; no index-calculus gain |
| full group `G=E(F_p)`, `m=3` | 3 | `n^2` | `pr=sr=n` (`p∤n`, i.e. non-anomalous) | no compression; full table is the group algebra |
| product group `K=F_q^d`, defining char | 3 | dense | cap-set polynomial bound `q^{o(d)}` / `θ_q^d<q^d` | product structure absent in cyclic `E(F_p)` |

### 4.1 Log-coordinate AP / interval

If dlogs of `S` form an arithmetic progression of length `B` (or a subgroup
coset in `Z/n` of step `n/B`, which is an AP), and `n` is large enough to
ignore wrap (`n>mB` for an ordinary interval), then for central target `R`
the number of ordered witnesses is
`M_R=Θ_m(B^{m−1})` (coefficient of `(1+...+t^{B−1})^m`). The sumset has
size `O_m(B)`, so a single target query is trivial (`O(1)` membership in an
interval) but coverage of `Z/n` is only `O_m(B/n)=O_m(B^{1−m})` at critical
`n≈B^m`. To cover a constant fraction of targets one needs `B=Ω(n)`,
useless for index calculus. This is the same additive-structure trap recorded
in `FOURIER_SPARSE_KSUM_OPTION.md`.

For the lower-bound side, a diagonal restriction of size `t` in an interval
requires the `t^{m−1}` sums `x_1+...+x_{m−1}` of the chosen sets to be all
distinct (otherwise a cross solution appears with the same last coordinate)
and to lie in an interval of length `O(B)`. Hence
`t^{m−1}≤O_m(B)`, i.e. `t_R≤O_m(B^{1/(m−1)})` (`O(√B)` for `m=3`,
`O(B^{1/5})` for `m=6`). The exact slice/partition rank can be larger than
this diagonal lower bound; toy exact computation gives `sr=B` for central
targets at `B=3,4`, `m=3` (while trivial lower only gives `≤2`). This does
not help queries: the set is dense/structured, not a sparse critical
factor base.

### 4.2 Small-`x` subsets of `E(F_p)` and Semaev kernels

Take `X={x(P): P∈E(F_p), x(P)≤B}` (or an interval of integer
`x`-coordinates), `|X|=B`. In the group-log coordinate, the dlogs of these
points are modeled as random-like (prior experiments in
`COSET_INTERVAL_FACTOR_BASE_TOY.md`, `INTERVAL_FACTOR_BASE_TOY.md`,
`FOURIER_SPARSE_KSUM_OPTION.md` find no exploitable additive structure), so
the random tensor bounds of §3 apply to `T_{m,R,S}` after mapping points to
`Z/n`.

For the `x`-coordinate kernel tensor `T^E_X`, `S_3` has degree 2 in each
variable and total degree 4. Over `F_p`,
```
1[S_3=0] = 1 − S_3^{p−1}
```
as a function on `F_p^3`. Reducing exponents modulo `p−1`, every monomial
has total degree `≤4(p−1)`, so some variable has degree `≤4(p−1)/3`; grouping
by the exponent of one variable yields at most `p` slice terms per variable
and therefore `sr(T^E_X)≤3p=O(p)` (or simply `sr≤B` by slicing). For the
`m`-point Semaev equation, `S_{m+1}` has total degree `2^{m−1}`, and the same
degree expansion gives at most `O_m(p)` terms — **worse** than the trivial
`B` bound whenever `B≤p^{1−ε}`. In the high-dimensional product case
`X⊂F_q^d` with `d` growing, the polynomial method gives exponentially
smaller rank (`q^{o(d)}` / cap-set base `<q`), but here the coordinate field
is one-dimensional (`d=1` per variable, fixed `m`), so no sublinear-in-`B`
compression results.

This matches the prior structured-norm/wedge/Semaev route: the algebraic
kernel `S_3` or `S_4` is low-degree, but evaluating/root-finding/resultant
queries still cost `tilde Θ(B^4)` per target (or `B^3` MITM), and tensor
slice rank of the 0/1 solution tensor only returns `≤B` (or `≤M_R` sparse).

### 4.3 Subgroup cosets

For prime-order `E(F_p)` (`n` prime), there are no nontrivial subgroups or
cosets: the only subgroup is `{O}` and the full group. If `n` is composite
(e.g. small-factor or non-prime-order curve), let `H≤G` have order `B` and
consider a coset `C=g+H`.

- For `m=3`: `x_1+x_2+x_3∈3g+H`. If `R∉3g+H`, `T=0` and rank `0`. If
  `R∈3g+H`, translation by `g` identifies `T_{3,R,C}` with the full
  group-algebra multiplication tensor of `H`; since `B|n≈p` and `B<n` for a
  proper subgroup, `p∤B`, so semisimplicity gives
  ```
  pr(T)=sr(T)=B
  ```
  exactly (toy: `Z/9`, `H={0,3,6}` gives `sr=3`; coset `{1,4,7}`, `R=3`
  gives `sr=3`; unreachable `R=1` gives `sr=0`).
- For `m=6`: if `R∈6g+H`, `M_R=B^5`; otherwise `0`. The universal upper
  bound is `sr≤B` (and `≤B^5`), and no exact lower bound beyond §2 is
  claimed here.
- **Coverage:** one coset only hits `B` of the `n` targets for its `m`-fold
  sum. Covering a constant fraction requires `n/B` cosets, i.e. total factor
  base size `≈n`. So cosets combine high rank with negligible coverage when
  `B≪n`; they do not improve relation collection.

### 4.4 Full group and product-group comparison

For `S=G` (size `n`) and `m=3`, `T_{3,R,G}` is, up to relabeling, the
multiplication tensor of `F_p[G]`. For a non-anomalous prime-order curve
`n≠p`, `p∤n`, so `pr=sr=n`: no compression (toy `Z/2,Z/3` over `GF(2),GF(3)`
exact `sr=2,3`; also `sr=4` for `Z/4` over `GF(2)`, checked as a
control). For product groups in defining characteristic the semisimplicity
fails: toy `Z/2×Z/2` over `GF(2)` has exact `sr=3<4=n`; this is the finite
shadow of the cap-set/Croot–Lev–Pach/Sawin phenomenon. A cyclic prime-order
group behaves like the semisimple (`sr=n`) side, not the product-group
(`sr< n`) side.

---

## 5. Applicability of the known rank methods

### 5.1 Tao slice rank, Croot–Lev–Pach, Ellenberg–Gijswijt

The cap-set method uses:
1. a **lower bound** `sr(T)≥|A|` for a diagonal tensor / a tensor nonzero on
   constant progressions (Tao's diagonal lemma, Tao–Sawin duality/entropy),
2. an **upper bound** on `sr(T)` for the equation tensor obtained from the
   polynomial `1−(x_1+...+x_m)^{p−1}` on `F_p^d` (Croot–Lev–Pach,
   Ellenberg–Gijswijt, Tao's symmetric formulation).

For subsets of `F_p^d` with `d→∞`, the upper bound is
`O(p^{o(d)})` / `θ_p^d` with `θ_p<p`, yielding exponential cap-set and
tri-colored sum-free bounds. **Applicability to `E(F_p)`:** the additive
group of `E(F_p)` is cyclic of prime order `n≈p` (dimension `d=1`, not
`F_p^d` with growing `d`); the `x`-coordinate equation kernel is a function
of 3 one-dimensional variables over `F_p` (fixed `m=3` or `6`). The same
polynomial expansion gives only `O_m(p)` slice terms, no `q^{o(d)}` gain,
and is never sublinear in `B` when `B≤p^{1−ε}`. The polynomial method is a
product-space/high-dimensional phenomenon; it does not compress the cyclic
prime-order addition tensor or its coordinate subsets.

Tao–Sawin sharpness results show the standard cap-set slice-rank upper
bound is asymptotically tight for the standard equation tensor on `F_p^d`
(and for tri-colored sum-free sets via Kleinberg–Sawin–Speyer). Thus one
cannot expect a better slice-rank estimate of the product-group tensor to
improve cap-set bounds, let alone transfer an exponential compression to the
cyclic case.

### 5.2 Sawin: tri-colored sum-free / product groups

The Blasiak–Church–Cohn–Grochow–Naslund–Sawin–Umans bound and
Kleinberg–Sawin–Speyer sharpness concern `C_q^d`-type groups with `d`
growing, again using the defining-characteristic polynomial method. They
yield `3θ_q^d`-type bounds in product groups; they do not apply to a single
cyclic group of prime order `≈p` where no low-codimension zero-divisor
subspace exists (Petrov). The toy `Z/2×Z/2` over `GF(2)` (`sr=3<4`) versus
`Z/4` over `GF(2)` (`sr=4`) illustrates the product/semisimple contrast at
the smallest scale.

### 5.3 Petrov: group-ring zero divisors and limitations

Petrov (2016, v4 2020) shows that product-group progression-free bounds are
equivalent to the existence of a subspace `X` of the group algebra of
codimension at most `|X|^{1−c}` with `X^3=0`; this fails for large cyclic
groups. It explains why the cap-set polynomial compression is tied to
product/bounded-exponent structure, not present in `E(F_p)` of prime order.

Pratt (2022) proves a lower bound on the slice rank of a group's
multiplication tensor in terms of its largest multiplicative 3-matching and
disproves a converse conjecture of Petrov with `PSL(2,p)`: the tensor can
have slice rank `Ω(|G|)` while having no matching larger than
`O(|G|^{8/9})` (`p^{8/3}` vs `p^3`). Two consequences for us:
- In the semisimple case the full-group multiplication tensor really has
  slice rank `|G|` (no hidden compression), consistent with the cyclic
  prime-order case.
- High tensor rank does not translate into a combinatorial hardness
  statement about solution sets, and low rank (when it occurs, e.g. sparse
  targets) does not give a combinatorial search procedure. Rank and
  witness structure are different invariants.

### 5.4 Analytic rank

Lovett's subadditivity and the equivalence of analytic and partition rank
do not change the picture. They give another lower-bound language: if one
could prove `bias(T)` is tiny (large `ar(T)`), then `pr(T)` would be large.
But for the critical fixed-target equation tensors we have the opposite
bound `ar(T)≤c_{m,p}M_R=O(1)` from subadditivity, and the full-group dense
tensor has `pr=sr=n` while no algorithmic hardness follows from that rank
alone. No bias/Gowers lower bound is known for the critical kSUM tensors;
the analytic-rank route is therefore at least as hard as proving rank lower
bounds directly, and gives no algorithmic construction.

---

## 6. Relation to `B^3`/`B^4` barriers and 3SUM-indexing

Let `m=6`, factor base `B`, critical `n≈B^6`, target attempts for `B`
relations `A=Θ(B)` (constant hit probability and constant `O(1)` multiplicity;
equivalently `A=n^{max(β,1−5β)}` at `β=1/6`). The prior accounting
(`FOURIER_SPARSE_KSUM_OPTION.md`, `SUM_INDEXING_TRADEOFFS_TOY.md`,
`RESEARCH_FRONTIER_STATUS_20261215.md`):
```
total = max( P, A·Q, B^2 LA ),   need P=O(B^2), Q=O(B) for total n^{1/3}.
```
At `β=1/6`:
- generic 3+3 MITM `P=B^3`, `Q=B^3`: total `n^{2/3}` at fixed `β=1/6`;
  with early stopping optimized at `β=1/5` gives `n^{3/5}`;
- `4S` table `P=B^4`, `Q=B^2`: optimized `n^{4/7}` at `β=1/7`; at `β=1/6`
  `n^{2/3}`;
- best full `j`-sum table `j=6`: `n^{6/11}` at `β=1/11`; best fixed-`m=6`
  full-table exponent `6/11>1/2`, none sub-rho.

The tensor rank facts above do **not** change any of these exponents:
- `pr,sr(T_{6,R,S})≤B` (and `≤M_R`; at critical `O_6(1)`), which is far
  below `B^3` and `B^4`. They are statements about a linear decomposition of
  the solution indicator, not about the time/space to find a nonzero
  coordinate or to build a table.
- The `B^3` MITM barrier is the rank of a particular `3|3` flattening /
  triple table. Partition rank can bypass all bipartitions simultaneously
  via singleton slices, hence is `≤B`; flattening rank is not a lower bound
  on partition rank and does not certify query hardness.
- `C=S+S` has size `N≈B^2`; `T∈C+C+C` is 3SUM on `N` elements in a universe
  `n≈B^6≈N^3`. The fixed-target 3-tensor on `C` has `O(1)` slice/partition
  rank, while 3SUM-indexing tradeoffs (Fiat–Naor, Dinur–Golovnev) give no
  data structure with `P+BQ=o(B^4)` for `C=V+V`; target-specific low rank
  does not bypass those space/query barriers. To store a separate explicit
  decomposition for every target would cost `n·O(1)=B^6`, worse than the
  `B^4` pair table.
- A low rank upper bound would help only if it came with an **explicit,
  efficiently evaluable, succinct decomposition** plus an algorithm that
  finds a supported tuple/intersection of its factor supports in sub-`B^3`
  time. No such construction is known; the trivial `B`-slice decomposition
  gives no improvement, and the edge decomposition at critical density
  already encodes the answer.

**Conditional statements.** At the critical point, a per-target
`B^{3−ε}` algorithm for 6SUM would refute the 6SUM conjecture; a
`B^{2−ε}` single-target 3SUM algorithm would refute 3SUM. The tensor rank
of the corresponding fixed-target tensors is `O(1)` in both cases, so tensor
rank cannot be the source of these conditional lower bounds. No
unconditional average-case lower bound for multi-target EC relation
collection is claimed here (same caveat as prior log).

---

## 7. Tiny exact computations (`TENSOR_SLICE_RANK_OPTION_toy.py`)

Exact slice rank of a 3-tensor `T` over `GF(q)` is computed by Tao–Sawin
duality: enumerate subspaces `U_i` of the dual coordinate spaces and use
```
sr(T) = n_1+n_2+n_3 − max{ dim U_1+dim U_2+dim U_3 : T|_{U_1×U_2×U_3}=0 }.
```
This enumerates all subspaces of `GF(q)^n` via RREF bases and is feasible
only for tiny `q,n` (`q=2,n≤4` and `q=3,n≤3` here); total runtime ~2.4 s.
Selected exact results (full output in `TENSOR_SLICE_RANK_OPTION_output.txt`):

| tensor | field | #solutions `M` | exact `sr` |
|---|---|---:|---:|
| cyclic `Z/2` full addition | `GF(2)`, `GF(3)` | 4 | 2, 2 |
| cyclic `Z/3` full addition | `GF(2)`, `GF(3)` | 9 | 3, 3 |
| cyclic `Z/4` full addition | `GF(2)` (char divides) | 16 | 4 |
| `Z/2×Z/2` full addition | `GF(2)` (defining char) | 16 | **3** |
| diagonal `diag(1,1,1)` | `GF(2)`, `GF(3)` | 3 | 3, 3 |
| single edge / zero tensor | any | 1 / 0 | 1 / 0 |
| interval `B=3`, `N=101`, `R=2,3,4` | `GF(2)` | 6,7,6 | 3,3,3 |
| interval `B=3`, `N=101`, `R=0,6` | `GF(2)` | 1,1 | 1,1 |
| interval `B=4`, `N=101`, `R=3..6` | `GF(2)` | 10–12 | 4 |
| interval `B=4`, `N=101`, `R=7` / `9` / `12` | `GF(2)` | 6 / 1 / 0 | 3 / 1 / 0 |
| random `B=3`, `N=29` (~critical) 4 trials | `GF(3)` | all 0 in these trials | all 0 |
| random `B=3`, `N=17` (~critical) | `GF(3)` | `(3,1,6,0)` | `(2,1,3,0)` |
| random `B=4`, `N=13` dense 3 trials | `GF(2)` | `(1,6,1)` | `(1,3,1)` |
| random `B=4`, `N=67` critical 5 trials | `GF(2)` | `(0,0,0,0,1)` | `(0,0,0,0,1)` |
| `Z/9`, `H={0,3,6}`, `R=0` | `GF(2)`, `GF(3)` | 9 | 3, 3 |
| `Z/9`, `H={0,3,6}`, `R=1` unreachable | `GF(2)`, `GF(3)` | 0 | 0, 0 |
| `Z/9`, coset `{1,4,7}`, `R=3` | `GF(2)`, `GF(3)` | 9 | 3, 3 |

The tiny interval values equal `B` at central targets, while random sparse
controls are `0` or `≤3` for `B=3,4`; subgroup/coset controls equal `B` or
`0`. For 6SUM (`B=4`, `N=4099≈B^6`, `GF(2)`), no exact 6-tensor rank was
computed; only support counts and the trivial upper bounds:
- `|6S|=84` of `4099` targets (coverage `0.0205`; at tiny `B=4` the
  `C(9,6)=84` multisets dominate, approaching coverage `≈1/720` for large
  `B` at `N=B^6` when distinct sums dominate);
- constructed reachable targets had `M=120` ordered witnesses and `3|3`
  flattening rank `34`, with trivial bound `pr,sr≤min(B,M)=4`;
- 8 uniform random targets all had `M=0` in this tiny sample (expected hit
  probability `84/4099≈0.02` per target, so `8·0.02≈0.16` expected nonzero;
  the sample is consistent). This finite-`B` support is a sanity check, not
  an asymptotic simulation.

**Toy limits.** Exact values are over `GF(2)`/`GF(3)` and may differ from
rank over `F_p` for large `p`; field dependence is why the report states the
semisimple theorem over general coefficient fields and otherwise labels toy
values explicitly. Exact partition rank for 6-tensors and all cryptographic/
asymptotic computations are not performed. No end-to-end ECDLP relation
collection or linear-algebra run is claimed.

---

## 8. Verdict

- **Negative.** Slice rank, partition rank, and analytic rank do not compress
  the elliptic critical kSUM tensors in a way that yields a sub-`B^3`
  single-target query, a sub-`B^4` 3SUM-indexing tradeoff, or `O(n^(1/3))`
  total time. No `O(n^(1/3))` claim is made.
- The universal bounds are `pr≤sr≤min(B,M_R)` for `T_{m,R,S}` (with
  `pr=sr` for `m=3`), and `pr,sr≤B` for the full-target tensor. At the 3SUM
  critical density (`n≈B^3`) and 6SUM critical density (`n≈B^6`), a random
  target has `pr=sr=O_m(1)` (zero if unreachable; a constant permutation
  orbit if reachable). This is the opposite of a lower-bound route: the
  rank is smallest exactly where the algorithmic problem is hardest.
- Structured dense sets (log-coordinate intervals/APs, subgroup cosets) give
  high rank near the trivial upper bound `B` (exact `B` for full subgroup
  `m=3` and central intervals in the tiny toy; lower bounds via diagonal
  restrictions are much weaker asymptotically), but they have poor coverage
  (`O(B/n)` for one coset/interval; `n/B` cosets needed). Small-`x`
  `x`-coordinate subsets have random-like dlogs; the Semaev kernel polynomial
  method gives no sublinear-in-`B` slice bound in one-dimensional `x` space,
  and prior structured-norm/wedge methods still cost `B^4` per target.
- Cap-set results (Tao, Croot–Lev–Pach, Ellenberg–Gijswijt, Sawin/BCCGNSU,
  Petrov) apply to high-dimensional product groups in defining
  characteristic, not to cyclic prime-order `E(F_p)`; the tiny `Z/2×Z/2` vs
  `Z/4` contrast illustrates this. Tao–Sawin sharpness and Pratt show that
  rank lower bounds/upper bounds are subtle and that high group-algebra rank
  does not imply combinatorial hardness of sparse target queries.
- What would change the verdict: a concrete, explicit low-rank (or otherwise
  succinct) representation of the critical query object together with a
  sub-`B^3` supported-entry/intersection search algorithm, or a genuinely new
  non-rank mechanism for single-target 6SUM/3SUM-indexing. No such
  construction is present here, and any would require independent review.

---

## References checked (15 Dec 2026)

- T. Tao, W. Sawin, *Notes on the "slice rank" of tensors* (2016),
  https://terrytao.wordpress.com/2016/08/24/notes-on-the-slice-rank-of-tensors
  (definition, dual subspace characterization, diagonal lower bound,
  sharpness for cap-set/tri-colored tensors).
- E. Croot, V. Lev, P. Pach, *Progression-free sets in `Z_4^n` are
  exponentially small*, Ann. of Math. 185 (2017), 331–337.
- J. Ellenberg, D. Gijswijt, *On large subsets of `F_q^n` with no
  three-term arithmetic progression*, Ann. of Math. 185 (2017), 339–343.
- J. Blasiak, T. Church, H. Cohn, J. Grochow, E. Naslund, W. Sawin,
  C. Umans, *On cap sets and the group-theoretic approach to matrix
  multiplication*, Discrete Analysis 2017:3 (tri-colored sum-free sets;
  slice rank and instability).
- R. Kleinberg, W. Sawin, D. Speyer, *The growth rate of tri-colored
  sum-free sets*, arXiv:1607.00047 (sharpness).
- E. Naslund, *The partition rank of a tensor and k-right corners in
  `F_q^n`* (partition-rank diagonal lemma and applications).
- S. Lovett, *The analytic rank of tensors and its applications*, Discrete
  Analysis 2019:7, arXiv:1806.09179 (subadditivity, analytic rank vs
  slice/partition rank).
- G. Moshkovitz, D. G. Zhu, *Quasi-linear relation between partition and
  analytic rank*, arXiv:2211.05780v2 (2024).
- F. Petrov, *Combinatorial results implied by many zero divisors in a group
  ring*, arXiv:1606.03256 (v4 2020; Funct. Anal. Appl. 58, 2024).
- K. Pratt, *A Note on Slice Rank and Matchings in Groups*, arXiv:2210.05488
  (2022) (group-algebra multiplication tensor, semisimple rank `=|G|`,
  multiplicative 3-matchings, counterexample to Petrov's converse).
- Prior repository audits used for cost accounting and context:
  `FOURIER_SPARSE_KSUM_OPTION.md` / `FOURIER_SPARSE_KSUM_AUDIT.md`,
  `SUM_INDEXING_TRADEOFFS_TOY.md`, `RESEARCH_FRONTIER_STATUS_20261215.md`,
  `ORACLE_FRONTIER_ARITY.md`, `COSET_INTERVAL_FACTOR_BASE_TOY.md`,
  `INTERVAL_FACTOR_BASE_TOY.md` (and `RESEARCH_LOG.md` §29–36, §65).

## Audit note (`TENSOR_SLICE_RANK_AUDIT.md`)

Negative verdict sound (no sub-B^3 query/sub-B^4 pipeline/O(n^(1/3)) claim);
core bounds, analytic-rank subadditivity, semisimple theorem application, toy
exact ranks check out; toy rerun 2.98s matches output except runtime. Fixes:
- Toy flattening rank34 wrong: actual 3|3 flattening rank 8 (code summed
  multiplicities, not paired sums/rank).
- Critical-density flattening rank typically O(1), not B^3; B^3 is MITM table
  size.
- Interval diagonal-restriction bound O(B^{1/(m-1)}) proof invalid and false;
  random constructions give super-sqrt(B) for m=3 (e.g. t=49 at B=1600).
- GF(3) order-3 subgroup/coset toy rows non-semisimple, do not confirm
  semisimple theorem.
- Semaev degree/index and <=3p polynomial-slice constant incorrect
  (qualitative conclusion unchanged).
- "At most 6/720 witnesses if reachable" needs typical/single-orbit
  qualification; toy m3 orbit exact sr=3 not6; dense B4,N13 toy values
  (1,3,1) not3-4.
- Random-like/small-x assumptions/structured-subset scope heuristic;
  Chebotarev mention missing; 3SUM-indexing wording explicitly conditional.
