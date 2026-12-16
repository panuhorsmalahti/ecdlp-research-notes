# Restricted elliptic addition circuits: low-rank gates, sharing, and treewidth

**Code:** `galactic_restricted_circuits_toy.py`
**Captured output:** `galactic_restricted_circuits_output.txt` (~17 s runtime)

**Scope warning.** Secondary GALACTIC / restricted-toy track only. This is
**not** a practical prime-field ECDLP algorithm, **not** an `O(n^(1/3))`
claim, and **not** the Kaarelson/Anthropic `p^{o(1)}` counting engine. It
builds on `COUNTING_ENGINE_RESTRICTED_OPTION.md` (dense x-interval chain NTT
win) and adds one further restricted family with a measured total-work win,
plus negative sharing/treewidth barriers. No existing file was modified.

## Question and verdict

Do other restricted elliptic addition circuit families admit an exact
counting contraction that beats both **exhaustive contraction** (sparse DP)
and **coefficient-aware 3+3 MITM** in measured total work (preprocessing +
queries + memory)?

**Verdict.**

* **YES — low-rank addition/scalar gates on composite/smooth-order toy
  groups.** For the balanced two-branch DAG
  `S_L=P1+P2+P3`, `T_L=[d]S_L`, `S_R=P4+P5+P6`, `T_R=[d]S_R`,
  `R=T_L+T_R`, with `d=2^j` on cyclic `n=2^k`, the output lies in the image
  subgroup `<[d]G>` of size `n' = n/2^j`. Exact counting descends to the
  quotient `Z/n'`: one needs only an `n'`-entry subgroup log table,
  `O(B log d)` leaf projections, and a 6-fold cyclic convolution of length
  `n'` via two NTT primes + CRT. On the main x-interval fixture
  (`n=8192, B=96, d=64, n'=128, K=B=96`): **NTT 1.63 ms vs MITM 208.4 ms
  (127.8x) vs projected sparse DP 49.9 ms (30.6x) vs full-group exhaustive
  DP 4,219.3 ms (2,588x)**, exact on all 128 quotient points and all 96
  targets. The win is a **state-space/quotient collapse** from a low-rank
  gate, not a treewidth win in the generic group.
* **Mixed low-rank gates** `[128]` on one branch and `[64]` on the other
  collapse to the common image subgroup of size `n/gcd(128,64)=128`; the
  quotient carries weights `(e1,e2)=(2,1)` and still needs only an
  `n'=128` log table. At `B=32, K=32`: NTT **1.79 ms** vs MITM **19.7 ms**
  (11.0x) vs projected DP **17.0 ms** (9.5x), exact.
* **Sparse crossover flips by low-rank quotient collapse.** At `B=16`
  (`beta=0.308`, sparse in `G`), no gate (`d=1`): MITM 10.07 ms beats NTT
  113.05 ms. With `[64]` (`n'=128`, effective `beta'=log16/log128=0.571`):
  NTT **1.04 ms** beats MITM **3.48 ms** and projected DP **4.86 ms**.
* **NO — repeated/shared sub-addition DAGs alone, bounded treewidth/pathwidth
  alone, or generic sparse circuits.** Sharing only edits linear
  coefficients on the distinct leaves; a naive independent-copy leaf
  expansion is not merely slower, it computes a *different count* (verified
  on a tiny doubling DAG). DAG memoization avoids recomputation but cannot
  beat the optimal distinct-leaf MITM/Fourier support bound. Treewidth of
  the addition graph (1 for a chain, 2 for a binary-tree factor graph) is
  not the right parameter when internal sums range over `G`: separator
  support `min(B^k, n)` / dense state `n` governs the exponent.

## Structural view and lower bounds

All gates are additions or linear scalar maps, so an output is
`L(P)=sum_i c_i P_i=R` over distinct leaves `P_i in F_i`. Exact counting is
coefficient extraction in the group algebra

`count(R) = ( *_i (c_i)_* mu_{F_i} )[R]`.

1. **Support lower bound.** For generic `F` (no structured additive
   relations), the partial-sum distribution of `k` independent leaves has
   support `s(k) = min(C(B+k-1,k), |H_S|)` (ordered tuples multiply
   multiplicities; distinct support is the multiset count capped by the
   state group `H_S`). Any sparse contraction crossing a cut separating `S`
   from the other leaves must carry at least `s(|S|)` states, and combining
   with the next leaf costs at least that many lookups/additions. For `t=6`,
   the balanced cut `k=3` gives the MITM floor `min(B^3/6, |H_S|)` build
   (one shared table when the two halves are identical) plus
   `K*min(B^3/6, |H_S|)` query work for `K` targets. Dense Fourier avoids
   enumerating the support but needs `Omega(|H_S| log |H_S|)` modular
   operations for a transform over the state subgroup and `Omega(|H_S|)`
   storage.
2. **Treewidth/pathwidth is not enough.** A chain has treewidth 1 and a
   balanced addition tree has factor-graph treewidth 2, but intermediate
   sum variables range over `|G|` or the image subgroup; dense contraction
   along a bag of `w` concurrent group variables costs `Omega(n^w)` (or
   `n'^w` after quotient collapse). At `n >> B`, this is worse than sparse
   MITM. Bounded pathwidth `w` only replaces the single cut variable by `w`
   concurrent partial sums; the half-input support floor remains. Treewidth
   wins only if a factor/gate *shrinks the domain* (low-rank image) or the
   dense transform is globally cheaper than the sparse support.
3. **Low-rank gate collapse.** A homomorphism `phi` with image subgroup
   `H = im(phi)` of size `r < n` makes every register downstream of the gate
   live in `H`; if every leaf-to-output path crosses such a gate, every path
   coefficient `c_i` is divisible by `g = gcd(c_1,...,c_t,n)` (in cyclic
   notation) and the output lies in the subgroup `gZ/n` of size `n' = n/g`.
   Counting then depends only on leaf logs modulo `n'` (equivalently on the
   quotient `G/ker` of size `n'`), with coefficients `c_i/g mod n'`.
   Preprocessing is only `O(n' + B log g)` group additions (subgroup log
   table + leaf projections), not `O(n)`. The dense NTT engine runs at
   length `n'`, so the dense-regime condition becomes

   `n' log n' < B^3/6 + K*min(B^3/6, n')` (MITM build + queries),

   or roughly effective quotient density `beta' = log B / log n' > 1/3`
   for few queries and approaching `>1/2` for `K=B` in the large-support
   regime. A one-sided low-rank gate (some leaves bypass the gate) does not
   confine the output; the unconstrained side still forces a full-`n`
   transform, so only partial savings result and MITM can remain cheaper.
   On a **prime-order** group, every nonzero scalar is invertible (full
   rank); no nontrivial low-rank scalar gate exists. This family is
   therefore intrinsically tied to composite/smooth toy orders.

## Explored families and status

| restricted circuit / graph family | exhaustive contraction | MITM | recursive / quotient contraction | status |
|---|---:|---:|---|---|
| Balanced two-branch low-rank gate `[d]`, `d=2^j` | projected DP `O(t n' B)` (full DP `O(t n B)` + gate pushforward `j n`) | projected 3+3 build `C(B+2,3)` + `K*min(support,n')` queries | quotient NTT length `n'`, subtree log table `n'`, query `O(1)` | **measured win** when `n' log n'` beats MITM; `x<85,B=96,j=6`: 127.8x MITM / 30.6x DPproj / 2588x DPfull |
| Mixed low-rank gates `[d1],[d2]` on branches | weighted projected DP | two weighted triple tables + smaller-support query | common image quotient `n/gcd(d1,d2,n)`, weighted indicators `(d1/g,d2/g)` | **measured win** (`[128],[64],B=32`: 11.0x MITM, 9.5x DPproj) |
| Repeated / shared sub-addition DAG (same wire reused) | tree contraction recomputes shared subtrees; coefficient-aware DAG memoization computes once | optimal MITM on **distinct** leaves with coefficients `c_i` (not unfolded copies) | share only edits `c_i`; naive independent copies count wrong object | **no exponent win over optimal MITM/Fourier**; sharing beats naive recomputation by reuse factor / exponential in doubling-tree depth, and naive copy expansion is *incorrect* (tiny brute false) |
| Multiple targets sharing prefixes (`K` output gates on a shared prefix sub-DAG) | per-target DP recomputes prefix `K` times; memoized prefix DP once, then `O(B)` tail lookup | shared-prefix triple table built once, per-target tail/query `O(B)`-`O(B^3)` | prefix distribution/spectrum computed once and reused across outputs; per-output suffix/query remains | prefix sharing amortizes work by up to `K` vs naive per-target build, but no new exponent; same dense-NTT vs MITM threshold as prior chain |
| Bounded treewidth/pathwidth network (`w` concurrent sums) | sparse `O(.)` support `min(B^k,n)` | half-input cut support `min(B^3,n)` | dense tensor bag `n'^w` or chain convolution `n' log n'` | **no sparse win**; treewidth alone cannot beat support cut unless low-rank gates shrink domain |
| One-sided low-rank gate (`[d]` on one branch only) | full-group DP on unconstrained side + folded branch | one folded triple table + one full triple table; smaller table query | quotient `n'` on constrained side but full-`n` transform on other side | partial state reduction only; no universal win (`B=32` one-sided full-`n` NTT remains more expensive than MITM; needs larger `B`) |
| Subgroup/coset-union factor base `F = union of r cosets of H` | `B^6` tuples | generic MITM misses algebraic factorization | count = (# quotient coset-label solutions in `G/H`)*`|H|^5`; NTT on quotient size `r*...` | real algebraic win but **degenerate/circular**: structured subgroup FB; `r=1` is trivial `B^5 1[R in H]`; no x-interval/prime-order analogue |
| Negation/automorphism-symmetric FB (`F=-F`) | full DP | prior NegSym Sigma3 ~2x build/memory | orbit-folded tables | constant factor only (prior fragments); no quotient collapse |
| Generic sparse `m=6` chain (`B~n^{1/6}`, no low-rank gate) | `~n=B^6` | `B^3` build + `K B^3` queries = `B^4` for `K=B` | full NTT `n log n` worse than `B^3` | **MITM wins** (prior result; regression row `B=16,j=0` re-confirmed) |

## Exact benchmark and accounting

Curve family: `E: y^2=x^3+x` over `F_p`, `p=8191=2^13-1`, `n=p+1=8192`
cyclic 2-group, `G=(6,4555)`. Tiny curve `p=31, n=32, G=(6,25)`.

**Charged work.** Every method row builds its own necessary preprocessing
inside its timed region: leaf projections `[d]P_i` (`B*j` additions; shared
projection for mixed MITM), subgroup log table enumeration (`n'` additions)
for NTT, all NTT butterflies/modmuls/CRT and all group operations for DP/MITM.
`deep_size` identity-deduplicated Python heap bytes include persistent tables
plus NTT working residues/arrays. Query targets are `K=B` random sums of six
circuit leaves (generation not charged to any method). A fixture-generation
full curve table (`8,192` adds, ~10 ms) is used only to sample random factor
bases and is explicitly not charged to method rows.

**Exactness.**

* Tiny brute force (`p=31`, actual curve additions over all `46,656` ordered
  `F^6` tuples for x-interval `X=7, B=6`): quotient NTT, projected DP and
  MITM all match brute force on **all 32** group elements for `[d=1]` and
  `[d=4]`; sums equal `B^6`.
* Tiny random `|F|=4`, mixed gates `[4]` on left and `[2]` on right
  (`4,096` tuples, brute over curve additions): NTT, weighted DP and mixed
  MITM all match brute force on all 32 points; sum `= B^6`.
* Tiny shared doubling DAG `S=P1+P2`, `R=[2]S`: coefficient-aware
  pushforward matches brute force; naive independent 4-leaf convolution does
  **not** match (`naive==brute=False`).
* Every large row checks NTT distribution == projected sparse DP on **all
  `n'`** quotient subgroup points, total sum `== B^6`, and MITM == DP == NTT
  on all `K` targets (`exact=True`). Main x-interval row also checks
  full-group exhaustive DP after pushforward gate on all 128 quotient points
  and all targets.

**Sweep A: low-rank gate strength, random `F`, `B=32`, `K=32`, `n=8192`**
(`j` means gate `[2^j]`, quotient `n'=n/2^j`):

| row | `j` | `n'` | `beta'` | DPproj ms / adds / KB | MITM ms / adds / KB | NTT ms / gadd+modmuls / KB | speedup NTT vs DP / MITM |
|---|---:|---:|---:|---:|---:|---:|---:|
| B32_j0 | 0 | 8192 | 0.385 | 946.3 / 676,320 / 4,643 | 185.7 / 141,584 / 1,400 | 94.8 / 8,192 + 507,904 / 2,393 | 10.0x / 2.0x |
| B32_j2 | 2 | 2048 | 0.455 | 240.9 / 208,768 / 1,399 | 79.3 / 68,208 / 712 | 16.1 / 2,114 + 110,592 / 604 | 14.9x / 4.9x |
| B32_j4 | 4 | 512 | 0.556 | 69.7 / 61,024 / 385 | 32.1 / 23,024 / 235 | 5.45 / 644 + 23,552 / 153 | 12.8x / 5.9x |
| B32_j6 | 6 | 128 | 0.714 | 24.8 / 17,600 / 108 | 17.6 / 10,800 / 76 | 1.45 / 326 + 4,864 / 41 | 17.0x / 12.1x |
| B32_j8 | 8 | 32 | 1.000 | 6.83 / 5,120 / 31 | 12.4 / 7,792 / 24 | 0.68 / 296 + 960 / 14 | 10.0x / 18.1x |

`gadd` includes leaf projection `B*j`, generator `j` and subgroup table `n'`
enumeration; e.g. `B32_j6`: `192+6+128=326` group adds plus `4,864`
modmuls/CRT, vs MITM `192` projection + `6,512` triple-table build +
`32*128` query subtractions. Memory measured for NTT excludes full-`n` log
table (only quotient table is built/charged), so it shrinks with `n'`.

**Sweep B: sparse `B=16`, no gate vs `[64]` gate (density flip).**

| row | `j` | `n'` | `beta'` | DPproj ms / adds | MITM ms / adds | NTT ms / gadd+modmuls | winner |
|---|---:|---:|---:|---:|---:|---:|---|
| B16_j0 | 0 | 8192 | 0.308 | 232.8 / 165,664 | **10.07** / 12,968 | 113.05 / 8,192 + 507,904 | **MITM** |
| B16_j6 | 6 | 128 | 0.571 | 4.86 / 7,424 | 3.48 / 3,048 | **1.04** / 230 + 4,864 | **NTT** |

**Main fixtures, `j=6` (`d=64`, `n'=128`), `K=B`:**

| fixture | `B` | DPproj ms / adds | MITM ms / adds | NTT ms / adds+modmuls | bytes NTT / MITM / DPproj | NTT speedup vs DPproj / MITM |
|---|---:|---:|---:|---:|---:|---:|
| `x<85` x-interval | 96 | 49.9 / 56,928 | 208.4 / 169,616 | **1.63** / 710 + 4,864 | 49 / 72 / 80 KB | 30.6x / 127.8x |
| random dense control | 96 | 74.2 / 56,160 | 358.0 / 169,616 | **1.56** / 710 + 4,864 | 49 / 87 / 118 KB | 47.7x / 230.1x |

Full-group exhaustive `DPfull` (no quotient simplification, `SumsetNetworkOracle`
on original `F` + explicit `[d]` pushforward of final layer) on `x<85`:
**4,219.3 ms / 2,754,528 adds / 5,902 KB** (build 4,147 ms, pushforward
49,152 adds 72 ms), exact; NTT speedup **2,588x**. On random `B=32,j=6` full
DP: 1,236.3 ms / 725,472 adds / 4,664 KB vs NTT 1.20 ms (**1,027x**).
Mixed gates `[128],[64]`, `B=32`, `K=32`, `n'=128`: NTT **1.79 ms** (326
gadd + 6,656 modmuls, 44 KB) vs MITM 19.68 ms (15,296 adds, 43 KB) vs DPproj
16.98 ms (13,408 adds, 93 KB); exact on all 128 quotient points/targets.

## When sharing beats naive, and when it does not

Let a DAG have `s` distinct leaf variables but unfold (if one naively copies
each reused subtree) into `t_u > s` independent leaf occurrences. Sharing a
sub-addition wire means that the repeated occurrences are **equal
variables**, not independent draws: the linear form has coefficients `c_i`
on the `s` distinct leaves (e.g. `S=P1+P2; R=2S` has coefficients `(2,2)` on
two leaves, not four independent leaves). Consequently:

* **Naive independent-leaf expansion is wrong**, not just slower. On the
  tiny cyclic curve, replacing `R=[2](P1+P2)` by an independent 4-leaf sum
  mismatches brute force (`False` in output), while coefficient-aware
  pushforward/NTT matches.
* **Memoized recursive contraction vs naive tree recomputation** avoids an
  exponential number of repeated subtree evaluations: for a chain of `L`
  doublings of a shared `a`-leaf sub-sum, naive tree recomputation touches
  `2^L` copies of the subtree while memoized coefficient-vector/Fourier
  contraction touches each distinct leaf/gate once (in Fourier the scalar
  gate `[c]` is just index permutation/selection, `O(n')`). This is a real
  factor/exponential saving over recomputation, but **not** a win over
  optimal distinct-leaf MITM or dense Fourier: optimal MITM already works
  with `s` distinct leaves and coefficients `c_i` (scaled factor bases
  `c_i F`), giving support bound `B^{ceil(s/2)}` (capped by state group).
* **Multiple targets sharing prefixes.** If `K` output gates share a prefix
  sub-DAG of `a` leaves and differ only in suffix leaves, memoizing the
  prefix distribution/spectrum once amortizes prefix work by up to `K`;
  optimal shared-prefix MITM also builds the prefix half-table once. This is
  a query-batching win over per-target naive recomputation, not an exponent
  gain over the shared-prefix MITM/Fourier threshold; if all outputs share
  the same linear form it is exactly the prior multi-query setting
  (`O(1)` NTT queries vs `K*|S3|` MITM queries).

## Honest limits

* **Composite/smooth toy group only.** `n=8192=2^13` is cyclic and smooth;
  low-rank scalar gates `[2^j]` exist because `gcd(2^j,n)=2^j>1`. On a
  prime-order curve every nonzero `[d]` is an automorphism (full rank), so
  this state-collapse mechanism has no analogue there. The explicit
  subgroup log table is `O(n')` on this toy family and infeasible on 256-bit
  curves; smooth order is already weak for DLP by Pohlig-Hellman.
* **Information loss / restricted circuits.** Output-confined low-rank
  circuits produce relations only modulo `n/g` (inside a proper image
  subgroup), less informative than full-group relations. This is a
  restricted-circuit counting benchmark, not an ECDLP attack; no
  relation-collection or linear-algebra claim is made.
* **Cost model.** NTT counts modular multiplications/butterflies while
  DP/MITM count EC group additions; on this host a Python modular multiply
  is much cheaper than a Python EC addition (which includes a modular
  inverse). Both measured wall time and deterministic lower-level counts
  are reported; the NTT win holds in both on every winning row, with the
  `B^6` exactness bound (`q1*q2 ≈ 1e18 > B^6`; no floating point).
* **No `O(n^(1/3))` / practical ECDLP claim.** This note records one
  additional restricted-family state-space collapse, the sharing/treewidth
  barrier, and exact toy measurements. The standard sparse `B~n^{1/6}`
  regime still has the MITM `B^3` build / `B^4` total floor; nothing here
  changes practical prime-field ECDLP.

## Audit note (`GALACTIC_RESTRICTED_CIRCUITS_AUDIT.md`)

Core low-rank/quotient collapse and main fixture numbers exact; rerun 13.0s
all exact=True deterministic op/memory counts matched (timings vary);
independent naive convolutions confirm main128/96 exactness sum=96^6, mixed
[128]/[64] exact, actual-curve tiny brute agrees. Corrections:
- Tiny mixed test prints n'=8; actual quotient n'=16 (jg=1,n=32), counts
  correct.
- Doc claims tiny brute actual-curve additions; script uses log arithmetic
  (`brute_actual_points` unused), independent actual-curve run agrees.
- 2588x compares unprojected DPfull; fair exhaustive baseline projected DP
  (30.6x).
- 30.6x/127.8x inflated by EC-add-vs-modmul asymmetry; log-coordinate sparse
  DP same preprocessing ~6.7ms vs NTT1.63ms (~4x).
- "Win holds in both wall time and deterministic counts on every winning row"
  fails raw unweighted counts at B16_j6: NTT 230 gadd+4864 modmuls=5094 vs
  MITM 3048 gadd.
- MITM min(B^3/6,|H_S|) build floor inconsistent with implementation (always
  pays 156,752 enumeration adds B96); support/treewidth/memoization/prefix/
  one-sided rows analytic not benchmarked.
- Memory accounting omits transient NTT temporaries; mixed NTT 43.6KB vs MITM
  42.7KB; main memory win unaffected.
Prime-order no-low-rank/scope disclaimers correct.
