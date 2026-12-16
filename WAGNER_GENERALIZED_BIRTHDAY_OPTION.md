# Generalized birthday / Wagner k-tree / Schroeppel-Shamir / dissection for bounded decomposition

**Date:** 15 Dec 2026
**Files created:** `WAGNER_GENERALIZED_BIRTHDAY_OPTION.md`, `wagner_ksum_toy.py`,
`wagner_ksum_toy_output.txt` (run ~0.4 s). No existing file modified.
**Status:** negative for the `O(n^(1/3))` objective; conditional barriers unchanged.

**Verdict in one paragraph.** For critical density, i.e. arity `k=m`, factor base
`B=n^(1/m)` (`m=5,6`), and group order `n=B^m`, Wagner's k-tree/dense generalized
birthday algorithms do **not** apply at list size `B`: their leaf lists must be
about `n^(1/3)` (k=4,5,6,7) or `n^(1/4)` (k=8), which is `B^2` or `B^(3/2)` times
larger than the available factor base. The extended/dissection versions still
bottom out at `tilde-Theta(B^3)` per target for `m=6` and `m=5`; Schroeppel-Shamir
and dissection reduce **memory**, not the `B^3` time (e.g. m=6: time `B^3` with
memory `B^2` instead of `B^3`). For saturated arities `k>m` the generalized tree
does give genuine speedups (e.g. k=6 in group `B^5`: query `B^2`; k=8 in group
`B^6`: query `B^2`), but those solve a different, overdetermined k-sum problem,
not the bounded m-decomposition. At fixed `m=6`, the best full-table exponent
remains `6/11` (at `beta=1/11`); the generalized k=6 tree at its optimum
`beta=1/5` only reproduces the `3/5` early-stop 3+3 tradeoff. No method gives
`P=O(B^2)`, `Q=O(B)` for the m=6 decomposition, and no method beats `B^3` at the
critical `O(B^2)`-preprocessing budget. The conditional 5SUM/6SUM (and
3SUM-on-`C=F+F`/indexing) barriers are unchanged.

---

## 1. Model and conventions

- `G = Z/nZ`, `n` prime, generator `G_0` (written additively); `F` is a factor
  base of size `B = n^beta`, with random-like distinct discrete-log images
  `S subset Z_n` (standard index-calculus heuristic; x-orbits/signs change only
  constants).
- At **critical density** `n = B^m`, `m in {5,6}`, `beta=1/m`; a bounded
  `m`-decomposition of target `T` is
  `x_1+...+x_m = T (mod n)`, `x_i in F`.
- A generic **k-list** instance has k lists `L_i` of size B (copies of F with
  repetitions allowed, or distinct generic random lists). Expected number of
  ordered solutions for a random target is
  `rho = B^k/n = B^(k-m)`.
  Repeated-index tuples are a `O(1/B)` fraction at critical density and generic
  additive collisions are negligible (`O(B^2/n)`), so same-F vs distinct random
  lists differ only in constants. A target shift `L_k := T-L_k` is free.
- `tilde-Theta` suppresses `log n` and fixed-arity factors. Python toy counts are
  loop/heap operations, not wall-clock microseconds.

### 1.1 Prime cyclic group vs 2-group: exact lifting

Wagner's prefix matching is homomorphic only in a 2-group `(Z/2)^N` or
`Z/2^L`: for `a=b mod 2^t`, adding `c mod 2^L` preserves `(mod 2^t)`. Prime
cyclic `Z/n` has no proper subgroup/quotient, so low bits of residues mod n are
*not* a homomorphism (matches the folding obstruction in
`FOURIER_SPARSE_KSUM_OPTION.md`).

Exact constant-factor port used here and in the toy:

1. View every `x in S` and target `T` as integers in `[0,n)`.
2. Any k-tuple integer sum lies in `[0, k(n-1)]`; congruence mod n is equivalent
   to exact equality `sum x_i = T + ell*n` for one `ell in {0,...,k-1}`.
3. Choose `M=2^L > k(n-1)` and run the 2-group/prefix algorithm in `Z/MZ` on the
   same leaf integers, testing the at most k lifted targets `T+ell*n` (or shifting
   one leaf list per lift). Since all partial sums are `<M` if handled as
   integers, low-bit prefix constraints in `Z/MZ` are ordinary integer low-bit
   congruences, and final equality mod M is exact.
4. Overhead: at most k lifts and `M < 2k n`, i.e. `O(k)` constants and `O(log n)`
   bits. Wagner's alternative interval matching `[-n/2^(t)+1, n/2^(t)+1-1]`
   over `Z/n` has the same constant-factor cost.

Thus all `tilde-Theta` exponents below are valid for prime-order cyclic groups;
only constants/log factors change. Low bits of `Z/p` residues themselves must
never be used as a quotient.

---

## 2. Algorithm costs

### 2.1 Meet-in-the-middle (MITM) baseline

Split k lists into a and b=k-a. Build the a-sum table (`B^a` entries), enumerate
b-sums and hash-lookup complements.

- Time per target: `tilde-Theta(B^a + B^b)`; memory `tilde-Theta(B^min(a,b))`
  (table; enumeration can stream). Balanced `a=floor(k/2)`, `b=ceil(k/2)`:
  `T_MITM = tilde-Theta(B^ceil(k/2))`, `M_MITM = tilde-Theta(B^floor(k/2))`.
- At k=m critical:
  - m=4/k=4, m=6/k=6: `T=tilde-Theta(B^2)`, `T=tilde-Theta(B^3)`; memory same
    as time when balanced.
  - m=5/k=5: split 2+3: build pair table `B^2`, scan triples `B^3`; time `B^3`,
    memory `B^2`. (`B^3` is the kSUM `B^ceil(5/2)` bound, not `B^(5/2)`.)
- Operations per target in the sparse regime (`k<m`) include failed targets:
  success probability `p=rho` per random target, so expected work per successful
  decomposition is `Q/p` (see Section 3).

### 2.2 Wagner k-tree / generalized birthday (power-of-two k)

For `k=2^a` equal lists of size L in a 2-group of order N (`n=log_2 N`,
`x=log_2 L`), a complete zero-prefix merging tree eliminates `l_j` bits at level
j, keeps lists of size `2^{b_j}`, `b_0=x`, `b_j=2b_{j-1}-l_j`; the root needs
`sum l_j = n` and output `b_a>=0`. Cost is `tilde-O(max_j 2^{b_j})` (times k).

- **Wagner threshold:** all lists `L=N^{1/(a+1)}`, equivalently
  `l_j = x = n/(a+1)` until the final round; `T = tilde-Theta(k L)`,
  `M = tilde-Theta(L)` up to k (postorder/depth-first keeps O(aL)).
  - k=4: `L=N^{1/3}`, `T=M=tilde-Theta(N^{1/3})`.
  - k=8: `L=N^{1/4}`, `T=M=tilde-Theta(N^{1/4})`.
  - Dense density at threshold: `L^k/N = N^{k/(a+1)-1}` = `N^{1/3}` for k=4,
    `N` for k=8; enormously overdetermined. This is where Wagner beats MITM.
- **At density 1** `L=N^{1/k}` is *below* threshold for every `k>=4`
  (`1/k < 1/(a+1)`). The LP optimum then sets no filtering before the root:
  `l_1=...=l_{a-1}=0`, lists grow to `L^{2^{a-1}}=N^{1/2}`, and
  `T=M=tilde-Theta(N^{1/2})`, i.e. exactly balanced MITM. No speedup.
- **Minder-Sinclair extended k-tree** interpolates for
  `N^{1/k} <= L <= N^{1/(a+1)}`. For k=4 it gives
  `T=tilde-Theta(N/L^2)` (memory `tilde-Theta(N/L^2)` naively) for
  `N^{1/4}<=L<=N^{1/3}`; at `L=N^{1/4}` this is `N^{1/2}=L^2`, i.e. MITM.
  In general at `L=N^{1/k}` it degenerates to MITM; for k=8 and higher it gives
  the same `N^{1/2}` at density 1.
- **Non-power-of-two k:** Wagner's list-elimination trick fixes arbitrary
  elements in the extra `k-k'` lists (`k'=2^{floor log2 k}`), reducing to a
  `k'`-sum with shifted target. Threshold is still `L ~ N^{1/3}` for k=5,6,7,
  with `T=M=tilde-Theta(N^{1/3})` ("essentially no faster" than k'=4).
  Dinur (2019) improves the memory of dense K=6,7,14,15 algorithms: e.g. for
  K=6, `T=N^{1/3}` with `M=N^{1/6}` instead of `N^{1/3}`; K=14/15: `T=N^{1/4}`,
  `M=N^{1/8}`. **Important:** these are dense-regime results with leaf
  lists/functions of size about `N^{1/3}` (total tuples `~N^2` for K=6); the
  memory `N^{1/6}` is not the leaf-size threshold. A factor base of size
  `B=N^{1/6}` cannot supply `N^{1/3}` distinct leaf elements, so Dinur's K=6
  memory bound does not produce a density-1 solver.

### 2.3 Schroeppel-Shamir and dissection

- **4-list SS** (`k=4`, L per list): sort input lists; generate pair-sum stream
  `L1+L2` and `L3+L4` lazily with priority queues (memory O(L)); two-pointer
  against integer lifts of the target. `T=tilde-Theta(L^2)`,
  `M=tilde-Theta(L)`, versus MITM `T=M=L^2`. Exact for prime `Z/n` via lifting.
- **General dissection / prefix guessing:** repeat a merging tree for every
  prefix `s` of some chosen bits, or equivalently store buckets by a prefix and
  match buckets. It reduces memory by paying repetitions; in the single-solution
  / critical regime it does **not** reduce the MITM time exponent (see
  Naya-Plasencia-Schrottenloher 2020: classical merging trees keep the
  `N^{1/2}` birthday time while reducing memory; Dinur et al. 2012 magic
  numbers k=4,7,11,16,...).
- Exact points used below for equal lists of size L at critical density
  `N=L^k` (flexible grouping; group is a 2-group or lifted prime group):
  - k=4: `(T,M)=(L^2,L)` [SS].
  - k=5: `(L^3,L)` [loop one element of L5; run SS on remaining 4 lists:
    `L * L^2 = L^3`, memory L].
  - k=6: `(L^3,L^2)` [3+3 prefix buckets / sorted triple streams] and
    `(L^4,L)` [loop one element + k=5 dissection]. Also `(L^3,L^3)` MITM.
  - k=8: `(L^4,L^2)` [4+4 prefix-pair buckets: split into two groups of 4;
    precompute pair-prefix buckets for each group, total `L^2` pair entries per
    group; for each of `L^2` prefixes s enumerate the 4-sum bucket of size `L^2`
    on each side and cross-match] and `(L^5,L)` [loop one element + 7-list
    magic dissection `(L^4,L)` of Dinur et al.]. Also `(L^4,L^4)` MITM.

  Details for the k=6 `(L^3,L^2)` point: split 3+3; choose Q=L prefix buckets.
  A 3-sum bucket is generated on the fly by looping over ordered pairs from two
  lists (`L^2` pair steps) and looking up the required low-bit prefix bucket of
  the third list (`L^3/Q=L^2` triples). Both sides and cross-matching cost
  `tilde-O(L^2)` per head; over Q=L heads `L^3` time and `L^2` peak storage.
  The k=8 point is analogous with a 4+4 split and pair-prefix tables.

- **Saturated-regime zero-target tree (new use of the same merging LP).**
  For `k=2^a` lists of size `B=n^beta`, let `P_j` be the cumulative low-bit
  prefix (in units of `log n`) forced to zero after level j, `P_a=1`. List
  exponents:
  `b_1=2beta-P_1`, `b_j=2b_{j-1}-(P_j-P_{j-1})`. For k=8:
  `b_1=2beta-P_1`, `b_2=4beta-P_1-P_2`,
  `b_3=8beta-2P_1-P_2-1`, with `b_3>=0` and `0<=P_1<=P_2<=1`.
  Minimizing `u=max(beta,b_1,b_2)` gives the per-target query exponent. This is
  just constrained Wagner filtering; it only becomes useful when `8beta>1`
  (saturated, many solutions), not at bounded critical density.

### 2.4 k=4,5,6,8 general list-size frontier (equal lists, group order N)

Let L be the size of each list and `N` the group order; `tilde-Theta` omitted.

| k | Wagner / dense threshold | T,M at threshold | Density-1 L=N^(1/k): best time | Memory at density 1 | Notes |
|---:|---|---|---|---|---|
| 4 | L=N^(1/3) | T=M=N^(1/3) | N^(1/2)=L^2 | MITM L^2; SS L | extended k-tree T=N/L^2 for L∈[N^(1/4),N^(1/3)]; no time gain at density 1 |
| 5 | L=N^(1/3) (k'=4 elimination) | T=M=N^(1/3) | L^3=N^(3/5) | MITM L^2; dissection L | non-power; no density-1 speedup known; 5SUM barrier |
| 6 | L=N^(1/3) (k'=4 elimination) | T=N^(1/3), M=N^(1/3) (dense Dinur: M=N^(1/6)) | L^3=N^(1/2) | MITM L^3; prefix dissection L^2; low-memory L^4,L | non-power; Dinur memory improvement is dense-regime only |
| 8 | L=N^(1/4) | T=M=N^(1/4) | L^4=N^(1/2) | MITM L^4; prefix dissection L^2; low-memory L^5,L | extended k-tree at density 1 gives MITM; W=no gain |

"Distinct lists" at generic random elements have the same table; "same F" changes
only O(1) multiplicities. Fixed target vs multiple targets: all threshold costs
are per target; shared target-independent tables (j-sum tables, pair-prefix
buckets) can be reused, and multi-target accounting is `P+KQ` (Section 4).

---

## 3. Specializing to `n=B^m`, m=5,6

Here each of k lists is a copy of F (size B), group `n=B^m`; `rho=B^(k-m)` is
the expected number of ordered solutions per target.

### 3.1 Per-target query frontier

`Q` is the work to find a witness when one exists (or to exhaust when none).
Let `W = tilde-Theta(Q)` if `rho>=1` (saturated: one target yields a witness and
Q is the work per found decomposition), and `W = tilde-Theta(Q/rho)` if `rho<1`
(sparse: failed targets are paid for). All entries have tildes; lifting/lift
constants omitted.

| m | k | rho | Best query Q | Memory M | Work per found decomp. W | Method / note |
|---:|---:|---:|---:|---:|---:|---|
| 5 | 4 | B^-1 | B^2 | B^2 (SS: B) | B^3 | MITM/SS; Wagner unavailable (L=B<N^(1/3)=B^(5/3)); filtering only lowers success in step |
| 5 | 5 | 1 | B^3 | B^2 (SS: B) | B^3 | critical 5SUM; MITM 2+3; shared 3-sum table can make online Q=B^2 with P=B^3 |
| 5 | 6 | B | B^2 | B^2 | B^2 | saturated zero-prefix 6-tree: two 3-leaf subtrees, prefix 1/5 of bits each, root remaining 4/5; different problem from 5-decomposition |
| 5 | 8 | B^3 | B^(3/2) | B^(3/2) | B^(3/2) | balanced 8-tree LP: P1=1/10, P2=2/5; per-target query n^(3/10)=B^(3/2) |
| 6 | 4 | B^-2 | B^2 | B^2 (SS: B) | B^4 | MITM/SS; L=B<N^(1/3)=B^2; no gain |
| 6 | 5 | B^-1 | B^3 | B^2 (SS: B) | B^4 | MITM 2+3; 5SUM barrier; loop+SS4 memory B |
| 6 | 6 | 1 | B^3 | B^3; dissection B^2; low-memory B^4/B | B^3 | critical 6SUM; MITM 3+3; shared 3-sum table online Q=B^3; no sub-B^3 |
| 6 | 8 | B^2 | B^2 | B^2 | B^2 | saturated 8-tree: level1 pair sums B^2 unfiltered; level2 filters 1/3 bits -> four-sum lists B^2; root filters rest; different problem from 6-decomposition |

Checks on the saturated rows:

- `m=5,k=6`: split 6 copies of F into two triples. In each triple build all
  ordered pair sums (`B^2`, unfiltered), then merge with the third list forcing
  `beta log n = log B` low bits of the 3-sum to zero: output `B^3/B=B^2`. Both
  3-subtree lists have size `B^2` and a zero low prefix of `log B` bits. Merge
  the two lists requiring the remaining `4 log B` bits to hit the target:
  `B^4` pairs / `B^4` = 1 expected solution, cost `B^2`. Total time and memory
  `B^2`. Counts: tuple entropy `B^6`; constraints two subtree prefixes `B^2`
  times root `B^4` = `B^6`. Density `rho=B`; success constant.
- `m=6,k=8`: complete tree LP with `beta=1/6`: `P1=0,P2=1/3`,
  `b1=1/3,b2=1/3,u=1/3` in n-units -> `n^(1/3)=B^2`.
- `m=5,k=8`: `beta=1/5`: `P1=1/10,P2=2/5`,
  `b1=3/10,b2=3/10` -> `B^(3/2)`.
- `m=6,k=6` at critical `beta=1/6`: the 3+3 tree can only take `P=0`, giving
  pair lists `B^2` and 3-subtree lists `B^3`; root matches two `B^3` lists ->
  `B^3` time, `B^3` memory. This is exactly MITM.

**Why k>m rows are not bounded m-decomposition.** A k-sum over k copies of F
has k summands. It does not produce an m-sum when k>m; setting extra list
elements arbitrarily (Wagner list-elimination) only reduces the problem back to
the smaller arity, not to m. The factor base still has only B elements, so the
large lists needed by dense Wagner (`B^2` for m=5,k=6; etc.) cannot be replaced
by fresh independent elements.

### 3.2 Fixed critical beta (`beta=1/m`) relation collection with shared tables

Here `k=m`, `B=n^(1/m)`, targets need `B` relations (ignoring constants from
Poisson failures); LA is `tilde-O(B^2)`.

| arity / method | P (build, target-independent) | M | online / expected scan Q_eff per relation | relation total for B relations | fixed-beta total |
|---|---:|---:|---:|---:|---:|
| m=5, streaming 2+3 MITM (pair table) | B^2 | B^2 | B^3 (scan triples until complement in B^2 table) | B^4 | n^(4/5) |
| m=5, full 3-sum table | B^3 | B^3 | B^2 (scan pairs until complement in B^3 table) | B^3 | n^(3/5) |
| m=5, SS 4/5 dissection | 0 (or B^2) | B (or B^2) | B^3 per target | B^4 | n^(4/5) |
| m=5, full 5-sum table | B^5=n | n | 1 | B^5 | n |
| m=6, streaming 3+3 MITM / full 3-sum table | B^3 | B^3 | B^3 | B^4 | n^(2/3) |
| m=6, dissection 3+3 prefix buckets | 0 (or B^2) | B^2 | B^3 per target | B^4 | n^(2/3) |
| m=6, full 4-sum table | B^4 | B^4 | B^2 | B^4 | n^(2/3) |
| m=6, full 5-sum table | B^5 | B^5 | B | B^5 | n^(5/6) |
| m=6, full 6-sum table | B^6=n | n | 1 | B^6 | n |
| cube-root target at beta=1/6 | O(B^2) | O(B^2) | O(B) | O(B^2) | required, not attained |

Notes:

- Full j-sum table cost is `P=B^j`, expected scanned complement per relation
  `min(B^{m-j}, n/B^j)`; at critical `n=B^m`, `n/B^j=B^{m-j}`. So 3+3 at
  fixed beta=1/6 is `P=B^3`, `Q_eff=B^3`, total `B^4`; full 4-sum is
  `P=B^4`, `Q_eff=B^2`; both total `B^4`. This is the source of the fixed
  beta=1/6 `n^(2/3)` figure; optimizing beta gives the table in Section 3.3.
- Full 3-sum table at m=5 critical is a real B-factor win over streaming 2+3
  (`B^3` vs `B^4` total), but it is a standard kSUM-indexing table with `P=B^3`,
  not `O(B^2)` preprocessing; per-decomposition time is still `Theta(B^3)`.
- Schroeppel-Shamir/dissection reduces the **memory** of the B^4-total rows
  (m=6: B^3 -> B^2; m=5 streaming: B^2 -> B), but not their `B^4` total.
- The generalized k=6 tree at `beta=1/5` (so the factor base there is
  `B=n^(1/5)`, not the critical `n^(1/6)`) has per-target `B^2=n^(2/5)`, memory
  `n^(2/5)`, and B relations total `n^(3/5)`; it reproduces the standard 3+3
  early-stop optimum `3/5` with less memory than the `B^3=n^(3/5)` full
  3-sum table, but does not reach `6/11`.

### 3.3 Optimized beta: summary comparison

Standard full j-sum table for arity m (target-independent table, early-stop
scan): `T_j(B)=tilde-Theta(B^j + n/B^(j-1) + B^2)`; balancing gives
`beta=1/(2j-1)`, exponent `j/(2j-1)` for `j<=m`.

| m | best full table | exponent | beta | memory exponent | generalized birthday / dissection effect |
|---:|---|---:|---:|---:|---|
| 5 | full 5-sum table (j=5) | 5/9 ≈ 0.5556 | 1/9 | 5/9 | no improvement; k=5 critical remains B^3 per decomposition; SS reduces memory only |
| 6 | full 6-sum table (j=6) | 6/11 ≈ 0.5455 | 1/11 | 6/11 | k=6 zero-prefix tree at beta=1/5 gives 3/5, tying 3+3 early-stop, worse than 6/11; no improvement |

Other relevant numbers at fixed `m=6`: optimized full table exponents for
`j=3,4,5,6` are `3/5, 4/7, 5/9, 6/11` at `beta=1/5,1/7,1/9,1/11`; at fixed
`beta=1/6` they are all `n^(2/3)` up to the full tables that get worse. For
m=5 full-table `j=2..5` give `2/3,3/5,4/7,5/9` at `beta=1/3,1/5,1/7,1/9`.
No row reaches Pollard rho `n^(1/2)`, let alone the cube-root budget.

### 3.4 Cube-root budget

For fixed arity `m=6` at `beta=1/6` (`n=B^6`), total `O(n^(1/3)) = O(B^2)`
would require simultaneously:

```
P = O(B^2) preprocessing/table,   Q = O(B) per target,
B relations => relation work O(B^2),   LA O(B^2).
```

Generalized birthday/dissection does not provide this. It gives either
`P=O(B^2)` memory with `Q=B^3` per target (total `B^4`), or a shared full
j-sum table: the j-sum rows have `P>=B^3` and online `Q>=B^2`, and
`P + B*Q_eff >= B^4` for every j at `beta=1/6`. For m=5, the LA floor
`2 beta=2/5=n^0.4` already exceeds `1/3` at the critical factor base, and the
best optimized full-table total is `n^(5/9)`. No unproven `O(n^(1/3))` claim is
made.

---

## 4. Fixed target vs multiple targets, and preprocessing reuse

Let `K_t` be the number of target queries (for relation collection
`K_t ~ B`, with Poisson failure and saturation constants). All algorithms above
receive a fixed target; target-independent pieces can be built once:

- **MITM / j-sum tables:** `P=B^j`, per-target `Q_eff=min(B^{m-j}, n/B^j)`
  expected scan (for a full table; if none, all candidates are scanned).
  Total `P + K_t Q_eff + B^2`. At `K_t=B` this reproduces Section 3.2/3.3.
- **Schroeppel-Shamir / prefix dissection:** input list buckets and
  target-independent partial buckets can be reused, but each target still needs
  its own shifted bucket/matching scan. For the m=6 3+3 dissection, per target
  `Q=B^3` and memory `B^2`; sharing input prefix buckets saves only
  preprocessing constants. Total for `B` relations remains `B^4` at fixed beta.
- **Saturated k>m tree (e.g. k=6 in group B^5):** the first 3-subtree list
  (from target-independent lists) can be precomputed once (`P=B^2`, memory
  `B^2`); each target builds the shifted 3-subtree (`B^2`) and matches (`B^2`).
  For `B` relations total remains `B^3=n^(3/5)` at beta=1/5; sharing does not
  change the exponent. Multiple-target sharing and the all-target floor
  `sqrt(K n)` are already treated in `MULTI_TARGET_DECOMPOSITION_OPTION.md`.
- **Multiple targets do not evade the per-target K-tree threshold:** having
  many targets lets one amortize tables and scan work (and at `K=n^(1/3)` makes
  per-target average/online `n^(1/3)` possible only with `n^(2/3)` total), but
  each target still needs a representation and the total remains bounded below
  by the generic `sqrt(K n)` floor in the generic model.

---

## 5. Lower bounds and conditional status

1. **Conditional 6SUM barrier (m=6, critical).** For random `B`-subsets S of
   `Z_n` with `n=Theta(B^6)`, the standard 6SUM/kSUM conjecture asserts that
   finding/deciding a 6-tuple summing to a target requires `B^(3-o(1))` time.
   Any single-target algorithm with total `o(B^3)`—in particular `P=O(B^2)` and
   `Q=O(B)`, or even `P=O(B^2)` and `Q=B^(3-eps)`—would refute it. The
   merging-tree/dissection algorithms here always pay `tilde-Theta(B^3)` at
   critical density, so they are consistent with this barrier. Conversely, no
   unconditional lower bound against arbitrary non-merging algorithms is claimed;
   an average-case multi-target lower bound `Omega(B^4)` is not proved.
2. **Conditional 5SUM barrier (m=5, critical).** Similarly, random 5SUM on
   `Z_n`, `n=Theta(B^5)`, is conjectured to require `B^(3-o(1))`; our critical
   query/relation time is `B^3`. The improved `6/11` and `5/9` exponents are
   upper bounds from full tables, not lower bounds; conventional belief is that
   rho `n^(1/2)` is the true generic barrier, far below these tables.
3. **Dense-regime optimality of Wagner/Dinur K-tree.** Dinur-Keller-Klein
   (FOCS 2021 / JACM 2024) prove, assuming average-case kSUM at density 1, that
   known dense kSUM/kXOR algorithms (Wagner k-tree and Dinur's improvements)
   are essentially optimal for k=3,4,5 and in ranges for k>5. These theorems
   apply in the dense regime `L >> N^(1/k)`, not at density 1 with lists of size
   `B=N^(1/m)`; they do not give a new density-1 lower bound beyond the kSUM
   conjecture. Our negative conclusion at critical density is therefore
   conditional.
4. **3SUM / 3SUM-Indexing on C=F+F.** With `C=F+F` (`N=B^2`), 6SUM is
   `T in C+C+C`; a hypothetical `P=O(B^2)`, `Q=O(B)` solver would be a
   single-target 3SUM-style breakthrough on the structured list C (and a
   `o(B^3)` 6SUM refutation). Full-cost 3SUM/3SUM-Indexing tradeoffs from
   `SUM_INDEXING_TRADEOFFS_TOY.md` (Fiat-Naor, Dinur-Golovnev, trivial tables)
   already bottom at `6/11` or worse in total cost; generalized birthday does
   not supply a better data structure or change those conditional barriers.
   Any such `P+Q=o(B^3)` method would also be a new 6SUM algorithm.
5. **Unconditional facts used.** Prime `Z_n` has no nontrivial small quotient
   (so naive low-bit Wagner over `Z_n` is invalid, requiring the exact lifting
   of Section 1.1); full Fourier support and folding failure from
   `FOURIER_SPARSE_KSUM_OPTION.md` are unconditional; all lower bounds on time
   beyond these are conditional/generic-model statements.

---

## 6. Tiny exact toy (`wagner_ksum_toy.py`)

Run: `python wagner_ksum_toy.py` → `wagner_ksum_toy_output.txt` (seed
20261215, ~0.4 s; exact Python arithmetic; ordered tuples). The toy verifies
witnesses and compares against brute-force reachability; unreachable controls
must be returned as `None`.

### Part A: m=4, prime `p >= B^4`, random F (6 seeds, 10 reachable + 10 unreachable targets each)

| B | p | queries | MITM build ops | MITM avg query ops | MITM total ops | MITM mem | SS4 avg pair ops | SS4 total ops | SS4 max heap | verified |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 4 | 257 | 120 | 96 | 10.5 | 1356 | 10 | 140.6 | 16870 | 4 | 120/120 |
| 6 | 1297 | 120 | 216 | 21.7 | 2822 | 21 | 307.2 | 36869 | 6 | 120/120 |
| 8 | 4099 | 120 | 384 | 39.5 | 5128 | 36 | 619.1 | 74298 | 8 | 120/120 |
| 10 | 10007 | 120 | 600 | 63.7 | 8249 | 55 | 975.0 | 117000 | 10 | 120/120 |

All 480 targets correct (reachable counts 60/60 per B across seeds; unreachable
controls likewise). MITM total ops = build once per F + queries; SS4 has no
table, uses O(B) heap memory, and its larger operation count is due to up to 4
target lifts and two priority queues per target. Memory reduction `B^2 -> B`
is visible; time does not improve.

### Part B: m=6, prime `p >= B^6`, random F (4 seeds for B>=6, 6 for B<=5; 6 reachable + 6 unreachable targets each)

| B | p | Q | queries | MITM build | MITM avg Q | MITM total | MITM mem | Dissection avg pair ops | avg triple ops | avg lookups | avg lifts | Dissection total | peak stored | verified |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 4 | 4099 | 4 | 72 | 384 | 40.6 | 3308 | 20 | 396.5 | 397.5 | 195.3 | 3.4 | 71229 | 10 | 72/72 |
| 5 | 15629 | 8 | 72 | 750 | 74.2 | 6090 | 35 | 1194.5 | 745.4 | 370.2 | 3.4 | 166329 | 8 | 72/72 |
| 6 | 46663 | 8 | 48 | 864 | 127.2 | 6971 | 56 | 2001.6 | 1500.5 | 743.8 | 3.8 | 203803 | 21 | 48/48 |
| 8 | 262147 | 8 | 48 | 2048 | 294.3 | 16173 | 120 | 3480.5 | 3481.1 | 1729.6 | 3.8 | 417179 | 21 | 48/48 |

All 240 targets correct (reachable 36/36,36/36,24/24,24/24 plus corresponding
unreachable controls). MITM6 builds all ordered triples (`B^3` table); the
3+3 prefix-bucket dissection generates triples with a fixed low-`t`-bit prefix
on the fly using Q=2^t buckets (`Q=4,8,8,8`) and integer target lifts. Its peak
stored bucket is `O(B^2)` (measured 10,8,21,21 vs MITM 20,35,56,120), at the
cost of larger constants (multiple lifts, pair scans, and up to Q bucket
repetitions). This is finite-B confirmation of the `(B^3,B^2)` vs `(B^3,B^3)`
dissection point, not a cryptographic-size timing claim.

### Part C: Wagner 4-tree in a 2-group (XOR) vs MITM, L=2^t=8, 200 random instances

For `n=9=3t`, lists of size L=8 are exactly at Wagner's dense threshold
`L=N^(1/3)`; for `n=12=4t`, they are at critical density `L=N^(1/4)`.

| nbits | instances with a 0-sum | MITM success | MITM avg ops | MITM mem | Wagner single-run success | Wagner avg ops | Wagner max pair list | Wagner up to L random-offset repeats success | repeat avg ops |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 9 | 200/200 | 200 | 72.4 | 64 | 123 | 20.0 | 16 | 198 | 40.0 |
| 12 | 136 | 136 | 102.2 | 64 | 24 | 22.0 | 16 | 111 | 121.2 |

At dense threshold, one Wagner run costs far less than MITM and repeated runs
recover almost all instances. At critical density, MITM still succeeds whenever
a solution exists, while a single Wagner run finds only ~1/L of them; repeating
with fresh random low-bit offsets still has false negatives unless boosted far
beyond L runs, and even a successful repeat costs more operations than MITM.
This is the concrete finite-B demonstration that Wagner's advantage requires
overdetermined/dense lists, which the critical factor base does not provide.

---

## 7. Curve families, assumptions, and what would change the verdict

**Family/assumptions used.** Prime-field prime-order cyclic groups `E(F_p)=<G>`
with `n` prime, random-like dlog images of a size-`B=n^beta` signed-x or point
factor base, generic-group/random-support heuristics for counting, exact witness
verification, total-time accounting including preprocessing and table memory.
The lifting port applies to all prime-order cyclic groups; the dense-regime
K-tree claims and memory improvements are for 2-group / lifted prefix matching.
No statement is made for structured dlogs (AP/GAP, cosets, small-x), higher-genus
or extension-field factor bases, or special curves; those were treated in prior
notes (`STRUCTURED_FACTOR_BASE_SCAN_TOY.md`, `COSET_INTERVAL_FACTOR_BASE_TOY.md`,
etc.) and remain negative.

**What would overturn this negative result.**

1. A single-target exact 6SUM method on random `B`-subsets of `Z_(Theta(B^6))`
   with total `o(B^3)` time (in particular `P=O(B^2)`, `Q=O(B)`), or an exact
   single-target 5SUM method with `o(B^3)` time at `n=Theta(B^5)`—either would
   refute the corresponding kSUM conjecture and change the barrier.
2. A generalized birthday/melding-tree structure that beats the MITM time at
   density 1 with the *given* small lists, e.g. exploiting the fact that all k
   lists are the same F (not independent) to create useful collisions below the
   dense threshold. No such structure is known; repeated elements/additive
   energy among random F are negligible.
3. A non-generic algebraic/geometric decomposition oracle over prime fields
   (Semaev bounded-root solver or equivalent) that avoids the combinatorial
   kSUM barrier; that is the missing object in `RESEARCH_FRONTIER_STATUS_20261215.md`,
   not supplied by Wagner/dissection.

**Bottom line.** Wagner k-tree, extended/dissection k-tree, Schroeppel-Shamir,
and the general k-list merging framework are valuable for **memory reduction**
in critical-density bounded decomposition and for **dense/overdetermined
k-sum** problems, but they do not beat `B^3` for m=5 or m=6 critical bounded
decomposition, do not provide `O(B^2)` preprocessing with `O(B)` query, and do
not alter the conditional 3SUM/5SUM/6SUM barriers. The practical non-Bernstein
`O(n^(1/3+o(1)))` objective remains unmet.

## Audit note (`WAGNER_GENERALIZED_BIRTHDAY_AUDIT.md`)

Theory core and negative conclusion verified; toy rerun 0.45s exact (480/480 m4,
240/240 m6, storage10,8,21,21 vs20,35,56,120, PartC counts). Reporting defects:
- PartC overclaim: "even successful repeat costs more ops than MITM" false on
  reported run: successful repeats average77.6 ops vs MITM90.0 on solvable n12
  (only all-trial avg121.2>102.2); Wagner op count omits bucket loops counted
  by MITM.
- Saturated 6-tree wording: both subtrees zero-prefix only handles T=0 mod B;
  use complementary prefixes s_A+s_B=T mod B (cost/exponents unchanged).
- m5 full 3-sum sentence: online Q_eff=B^2 not B^3; total B relations
  Theta(B^3)=n^{3/5} incl P=B^3.
- Sec3.4 P>=B^3,Q>=B^2 fails j=2,5,6; inequality P+B Q_eff>=B^4 still holds.
- Minor: PartC MITM mem64 hardcoded L^2 not measured occupancy; "no method"
  claims scoped/conditional per Section5.
