# Restricted counting-engine option: dense x-interval factor base (galactic/toy track only)

**Code:** `counting_engine_restricted_toy.py`
**Captured output:** `counting_engine_restricted_output.txt` (16.8 s runtime)

**Scope warning.** This is a secondary, galactic/restricted-toy study. It is
**not** the Kaarelson/Anthropic `p^{o(1)}` counting engine, **not** a practical
prime-field ECDLP algorithm, and **not** an `O(n^{1/3})` claim. The practical
goal is untouched; the earlier sparse `m=6` counting results
(`NETWORK_COUNTING_FRAGMENTS_TOY.md`) remain unchanged.

## Question and verdict

Can one nontrivial restricted family of elliptic addition networks have an
exact counting engine that beats both **exhaustive contraction** (the existing
`SumsetNetworkOracle` chain DP) and **3+3 meet-in-the-middle**
(`Sigma3Counter`) in measured *total* work (preprocessing + queries + memory)?

**Verdict: YES in one restricted dense regime, NO for the standard sparse
`m=6` regime or from network topology alone.**

* The winning restricted family is the standard `m=6` chain
  `S_i=S_{i-1}+P_i`, `P_i in F`, on an elliptic-curve group
  `G = E(F_p) ~= Z/n` with a **dense x-interval factor base**
  `F = {P : 1 <= x(P) < X}`, `B=|F|=Theta(n^beta)` with `beta > 1/3`
  (concretely `beta ~ 1/2`): exact counting by a **multi-prime NTT cyclic
  convolution** in `O(n log n)` modular operations for fixed modulus count + an `O(n)` group table (for growing `B=n^beta`, two primes only cover `B^6<1e18`; general `B` needs `Theta(log n)` primes, i.e. `O(n log^2 n)` word operations),
  with `O(1)` queries.
* Main measured fixture (`E: y^2=x^3+x` over `F_8191`, `n=8192`, `X=85`,
  `B=96`, `beta=0.50654 -> 0.507`, `K=B=96` calls over 95 distinct targets, one duplicate `(2710,6938)`):
  - Captured run: NTT total **145.8 ms** vs MITM **1,369.7 ms** (**9.4x**) vs DP
    **3,458.5 ms** (**23.7x**). Timing is single-run and varies: audit rerun
    gave **13.0x** vs MITM and **19.8x** vs DP; exactness/op counts unchanged.
  - Raw deterministic lower-level ops: NTT `8,192` group adds (log table) +
    `507,904` modular multiplications (CRT included) vs MITM `943,184` group
    adds vs DP `2,705,376` group adds. Even raw counted ops favour NTT
    (`~516k < 943k < 2.71M`), and a modular multiplication is far cheaper than
    an EC group addition on this host.
  - Measured Python heap: NTT **2,326 KB** vs MITM **3,353 KB** vs DP
    **5,880 KB** (full log table charged to every NTT row).
* This is a **density/group-algebra** win, not a topology/treewidth win, and it
  requires an explicit cyclic labeling of `E(F_p)` (the `O(n)` log table is
  built and counted). At the standard factor-base size `B ~ n^{1/6}`, MITM
  remains vastly cheaper; the new family is a different corner of parameter
  space (dense factor base, small/smooth toy group), not progress toward
  practical ECDLP.

## Cost analysis across restricted families

Let `G` be finite abelian of order `n`, `F subset G`, `B=|F|`. An addition
network with `t` free leaves `P_i in F_i` (max size `B`) and binary addition
gates computes a linear form `L(P) = sum_i c_i P_i = R`; sharing/repeated
sub-sums only change the integer coefficients `c_i` (scaled factor bases
`c_i F` modulo `n`). For one target, global MITM costs
`O(B^{ceil(t/2)})`; for `K` targets a build-once 3+3 MITM for `t=6` costs
`O(B^3 + K·min(n, B^3))` group additions (table support capped at `n`).

| restricted family | exhaustive contraction | MITM | counting engine / variable elimination | winner / status |
|---|---:|---:|---|---|
| **Standard sparse m=6 chain**, `B ~ n^{1/6}` | DP layers `~B^6 = n` (`O(n)`), support grows `B, B^2, ..., n` | build `B^3=n^{1/2}` + `K=B` queries `B·B^3=B^4=n^{2/3}` (fits fragments note) | FFT `n log n` is worse than `B^3`; sparse DP equals exhaustive; treewidth/separator cut with `k` inputs has state support `min(C(B+k-1,k), n)`, minimized at `k=3` giving `B^{t/2}` | **MITM**; no topological win |
| **Dense x-interval chain**, `B = n^beta`, here `beta~1/2` | DP saturates support at `n`; `~t·n·B = n^{1+beta}` group adds | build `B^3/6` (+ pairs) and `|S3|~n`; `K=B` query total `~B^4` for `beta<=1/3`, `~B^3+Bn` for `beta>=1/3` | **NTT cyclic convolution** `O(c_CRT·n log n)` mod ops + `O(n)` log-table group adds, `O(1)` queries | **NTT wins** for `K=B` once `beta>1/4` asymptotically (and `beta>1/3` for one query); measured crossover `B=16 -> 32` on `n=8192` |
| **Layered / bounded-width chain** (width `w`, depth `d`) | `B^t` | `B^{ceil(t/2)}` | cut state is `w` concurrent group sums; sparse support up to `min(B^{k_i}, n)^{...}`, dense table `n^w`; for generic `F` the half-input cut still has support `B^{t/2}` | no exponent gain over global MITM for generic `F`; graph treewidth of a chain is 1 but internal sum domain is `n` |
| **Balanced addition tree / small-depth** | `B^t` | `B^{t/2}` | ternary factor graph treewidth 2, but internal sum variables have domain `n`: dense contraction `n^2` is worse; sparse convolution reproduces DP/MITM | no win; 3SUM-indexing-like half-size barrier |
| **Repeated / shared sub-sums** | `B^t` | `B^{t/2}` on distinct input count | `t` independent leaves still have linear form with coefficients `c_i`; sharing merely edits `c_i` (or reduces `t` only if the *same* input variable is reused) | no generic exponent gain; coefficients can be absorbed into scaled factor bases |
| **Pinned-potential graph networks** (edges in `F`, every vertex sum fixed) | `B^{|E|}` | split-dependent | spanning-tree elimination costs `O(|E| B^beta)` with cycle rank `beta=|E|-|V|+1`: tree `beta=0` unique/trivial `O(|E|)`; cycle `beta=1` `O(B)` | degenerate/trivial tree; on a cycle optimal path MITM is also `O(B)`, so no win over optimal MITM; not the free-intermediate-sum relation chain |
| **Coset-union factor base** `F = union of r cosets of H<=G` | `B^t` | generic MITM misses factorization | count = (# quotient-coset label solutions) `· |H|^{t-1}`; `O(r^t)` for fixed `t=6` | real algebraic win but **degenerate / circular** (structured subgroup factor base; no analogue for x-interval prime-order FB); not main benchmark |
| **Log-arithmetic-progression / interval in `Z/n`** (known logs) | `B^t` | `B^{t/2}` | bounded-composition closed form via inclusion-exclusion `O(2^t)` arithmetic when no wrap | real win but **circular/degenerate**: hands over consecutive known multiples of `G`, not an x-interval on `E(F_p)` |
| **Small-x factor base** `X~p^{1/6}` vs **dense x-interval** `X~p^{1/2}` | standard sparse DP `~n` | sparse MITM wins; dense MITM loses to NTT | x-values produce pseudorandom logs (prior Fourier probe: full rank `n/n`), so no low-rank/interval structure; only **density** flips the regime | dense family only; standard small-x has no win |

**Separator heuristic (negative for sparse topology; not a universal lower
bound).** For a pure summation DAG with generic `F` and `n >= B^t`, the small
graph treewidth of the chain/tree is not the relevant cost; the heuristic
separator accounting uses the support `min(C(B+k-1,k), n)` (generically
`min(B^k,n)`) on a cut separating `k` inputs from `t-k` inputs. A naive
meet-in-the-middle/convolution cost is minimized around a balanced split and
gives the `B^{t/2}` MITM exponent; dense tensor contraction along separator
size `w` would cost `n^w` (internal sum variables range over `G`), worse at
`n >> B`. This is a heuristic accounting argument, not a proved lower bound
against arbitrary contraction orders; the audit notes the support formula is
monotone in `k`, so ?support minimized at `k=3`? is not the right statement.
Repeated sub-sums only change linear coefficients in the tested families.
The prior fragments found full rank `n/n` at sparse parameters; Fourier only
wins here because `B` is dense enough that the length-`n` representation
becomes cheaper than enumerating `B^3` sums and `B^4` query work.

## Exact benchmark and controls (all counts verified)

Curve family: `E: y^2 = x^3 + x` over `F_p`, `p = 2^k - 1`, so
`#E(F_p) = p+1 = 2^k` is cyclic (`E[2]` has only one rational 2-torsion
point). Main instance `p=8191, n=8192, G=(6,4555)`.

1. **Tiny brute force** (`p=31, n=32, X=7, B=6`, `46,656` tuples enumerated):
   DP, MITM and NTT all equal brute-force counts on **all 32** group elements;
   both x-interval `F` and a random `|F|=5` factor base match brute force on
   all 32 targets; total count equals `B^6`.
2. **Shared cyclic log table** for `n=8192`: `8,192` group additions,
   `1,458 KB`, ~`12 ms`; charged in full to every NTT row.
3. **Main dense x-interval `x<85`, `B=96`, `K=96` targets**:
   NTT `145.8 ms` vs MITM `1,369.7 ms` vs DP `3,458.5 ms`; NTT matches DP on
   **all 8,192** group elements, `sum(dist) == 96^6 == 782,757,789,696`, and
   MITM matches DP/NTT on all 96 targets.
   NTT memory `2,326 KB` (persistent `1,746 KB` incl. log table + working NTT
   residues `579 KB`), MITM `3,353 KB`, DP `5,880 KB`.
4. **Random dense control** (uniform random `|F|=96` subset of non-identity
   points, same curve/n/K): NTT `132.2 ms` vs MITM `1,453.5 ms` (`11.0x`) vs
   DP `3,241.2 ms` (`24.5x`); NTT == DP on all 8,192 points, MITM exact on
   all targets. The win is density, not a special x-interval artifact.
5. **Sparse/density sweep** (random `F`, `n=8192`, `K=B`, each exact:

   | `B` | `beta` | DP total | MITM total | NTT total | NTT speedup vs DP / MITM |
   |---:|---:|---:|---:|---:|---|
   | 8 | 0.231 | 29.9 ms | **1.73 ms** | 140.7 ms | 0.2x / 0.0x (MITM wins) |
   | 16 | 0.308 | 250.3 ms | **14.7 ms** | 113.5 ms | 2.2x / 0.1x (MITM wins) |
   | 32 | 0.385 | 778.6 ms | 163.5 ms | **127.8 ms** | 6.1x / 1.3x |
   | 64 | 0.462 | 2,031.4 ms | 772.9 ms | **137.5 ms** | 14.8x / 5.6x |
   | 96 | 0.507 | 3,241.2 ms | 1,453.5 ms | **132.2 ms** | 24.5x / 11.0x |
   | 96 (`x<85`) | 0.507 | 3,458.5 ms | 1,369.7 ms | **145.8 ms** | 23.7x / 9.4x |

   Wall times are single-host Python measurements and vary by tens of percent;
   operation counts and exactness checks are deterministic. NTT cost is
   essentially independent of `B` once `n` is fixed (dense arrays), while
   MITM enumerates `C(B+2,3)` triples and pays `K·|S3|` query subtractions.

## Honest limits and what this is not

* **Restricted family, degenerate EC regime.** The NTT engine needs an explicit
  cyclic coordinate (point -> `Z/n`). On the toy family this is an `O(n)` log
  table built by group additions and charged in full; `n` is only `2^13` and
  `E(F_p)` is a smooth cyclic 2-group (`p=8191`). On a 256-bit prime-order
  curve, building this labeling costs `O(p)` and is infeasible; smooth-order
  toy curves are already easy for DLP by Pohlig-Hellman. Also `F` here has
  density `beta ~ 0.5` (`X~sqrt(p)`), not the standard `X~p^{1/6}` factor
  base; relation collection/linear algebra with `B~sqrt(n)` gives no sub-rho
  ECDLP route (`B^2 ~ n`).
* **Exactness / representation accounting.** All NTT counts are exact integers
  via two 30-bit NTT primes (`q1*q2 ~ 1e18 > B^6`), CRT reconstruction, and
  identity-deduplicated Python heap measurement; no floating point. The win is
  reported both in wall time and in deterministic lower-level op counts
  (group additions vs modular multiplications/butterflies), with
  preprocessing/representation sizes included.
* **What would be needed for the actual objective.** Not this: the sparse
  `m=6` regime `B=n^{1/6}` still has the MITM `B^3=n^{1/2}` per-query /
  `B^4=n^{2/3}` total floor observed in `NETWORK_COUNTING_FRAGMENTS_TOY.md`,
  and dense Fourier does not change the galactic counting-engine constants or
  practical ECDLP. This note records the one measured restricted-family win
  and the treewidth/support barrier for the sparse topology families; it makes
  no claim beyond that.

## Audit note (`COUNTING_ENGINE_RESTRICTED_AUDIT.md`)

Audit verified exactness on all 8,192 group elements, tiny p31 brute force,
MITM agreement, deterministic op/memory counts, and the dense-regime win, with
no ECDLP overclaim. Corrections applied: beta printed 0.507 (0.50654); 96 calls
are over 95 distinct targets (one duplicate); timing variability (rerun 13.0x
vs MITM, 19.8x vs DP vs captured 9.4x/23.7x); raw NTT modular ops vs EC adds
are unlike operations (raw-op crossover near B~59; main B=96 verdict holds on
both); fixed-modulus O(n log n) becomes O(n log^2 n) word ops for growing B;
separator/treewidth argument qualified as heuristic (support monotone in k,
not minimized at k=3); minor peak-memory omissions ~64KB NTT and ~197KB MITM
do not change ordering.
