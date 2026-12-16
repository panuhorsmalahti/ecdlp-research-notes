# Adversarial audit: `COUNTING_ENGINE_RESTRICTED_OPTION.md`

**Audited files:** `COUNTING_ENGINE_RESTRICTED_OPTION.md`, `counting_engine_restricted_toy.py`,
`counting_engine_restricted_output.txt` (reported 16.8 s).
**Audit artifacts:** rerun of the toy script (`python -B`, 20.95 s wall) plus independent
checks of the NTT, curve/group fixtures, tiny brute force, main DP/MITM/NTT row, target
set, and accounting formulas. No existing files were modified; this is the only new repo file.

## Bottom line

**The core claim is verified and the scope language is honest.** For the restricted dense
x-interval fixture (`E: y^2=x^3+x` over `F_8191`, `n=8192`, `X=85`, `B=96`, `K=96`
target *calls*), the multi-prime NTT gives the exact 6-fold cyclic convolution: it matches
the DP on **all 8,192** group elements, sums to `96^6 = 782,757,789,696`, matches the p31
brute force, and the MITM matches DP/NTT on every target. Operation counts and `deep_size`
memory numbers are deterministic and reproduce exactly. The documented ratios
(`9.4x` MITM, `23.7x` DP) are arithmetically correct from the captured numbers, but wall
times are noisy single-run snapshots (rerun gave `13.0x` / `19.8x`, and the script took
20.95 s, not 16.8 s). The win is real for this dense toy regime, with several **minor
accounting corrections / caveats** below; none overturn the main fixture verdict. There is
no false practical-ECDLP or `p^{o(1)}` / `O(n^{1/3})` claim.

## Verified

### NTT implementation / exactness
- Both moduli are prime: `998244353 = 2^23*7*17+1`, `1004535809 = 2^21*479+1`; `3` has full
  order `q-1` for both, and `8192 | q-1` for both. Product
  `q1*q2 = 1,002,772,198,720,536,577 ~ 1.0028e18`; worst-case bound
  `B^6 = 96^6 = 782,757,789,696`, margin `~1.28e6x`. CRT reconstruction
  `r1 + q1*((r2-r1)*q1^{-1} mod q2)` is therefore exact.
- `ntt` round-trips and matches naive cyclic convolution for lengths 2..32; the
  `cyclic_power6_ntt` result matches naive integer 6-fold cyclic convolution on small
  vectors, and an independent sparse-dict 6-fold convolution on `n=8192, |F|=5`
  (`15,625` tuples) matches the NTT on all 8,192 coefficients. The pointwise
  `pow(arr[i], 6, q)` is the correct 6-fold convolution and costs 3 modmuls/element.
- For the main fixture the CRT residues equal `dist mod q1` and `dist mod q2` at all 8,192
  indices, `dist` lies in `[0, q1*q2)`, and `max(dist) = 108,566,982 <= 96^6`.
  (Incidentally the actual max is below `q1`, so the second prime is not needed for this
  instance; using the a-priori `B^6` bound is the right rigorous choice.)
- **Log-table cost is charged in full** to every NTT row: `8,192` counted group adds
  (8,191 real EC additions + the trivial `O+G` step; conservative), `1,493,172 B = 1,458.2 KB`,
  `12.41 ms` captured (`10.36 ms` rerun). Each row's NTT total is
  `logtable + ntt_build + ntt_query`; charging the shared table every time is conservative.
  Excluding the log table entirely, captured main NTT is `133.4 ms`, still `~10.3x` faster
  than MITM and `~25.9x` than DP.
- **K-target / preprocessing accounting:** NTT build `133.12 ms + 0.25 ms` for 96 lookups
  plus `12.41 ms` shared log table; MITM total `build + 96 * query`; DP total `build + 96` lookups.
  Target generation is outside all three timers (fair). NTT query is a single `logs[R]` +
  list lookup; MITM pays `|S3|=8192` EC subtractions per query; DP pays a dict lookup.

### Fixtures / curves / brute force
- `E(F_8191)` has order 8,192 (Legendre-sum count), and only one rational 2-torsion point
  (`x=0`; `x^2+1` irreducible since `8191 = 3 mod 4`), so the group is cyclic
  `Z/8192`. `G=(6,4555)` is on the curve and `build_group_table` enumerates all 8,192
  points and returns `O` after 8,192 steps.
- `x_interval_factor_base(8191, 1, 85)` has **96 distinct points** over 48 x-values
  (`x=1..84`, all `y != 0`); `|F(84)|=94`, `|F(85)|=96`, `|F(86)|=98`. 96 distinct logs.
- Tiny `p=31` fixture: `X=7`, `B=6`, brute force over `6^6 = 46,656` ordered tuples over
  all 32 points; DP, MITM, NTT all equal brute force and sum to 46,656 (max bin 2,112).
  Random `|F|=5` control (`5^6 = 15,625` tuples): all three equal brute force on all 32 points.
- Main `x<85, B=96` row: DP layers `[1, 96, 3508, 8192, 8192, 8192, 8192]`, 36,373 entries,
  `ops = 2,705,376 = 96*(1+96+3508+3*8192)`. NTT == DP on all 8,192 elements;
  `sum(dist) == sum(DP layer 6) == 96^6`; MITM == DP == NTT on all 96 target calls.
  Because `|S3|=8192=n`, the target support is the whole group for this fixture.
- MITM counts: `build_adds = 156,752 = C(98,3)+96*97/2 = 152,096+4,656`; query
  `8192` adds/target (`len(s3)`), `786,432` for 96 calls; total `943,184`. NTT counted
  ops: `8,192` group adds + `507,904` modmuls; formula
  `2*(2*8192*13 + 4*8192) + 2*8192 = 507,904` (two moduli, forward+inverse, inverse
  scaling, 3n pow6, 2n CRT) checks out; butterflies `4*(8192/2*13)=212,992`.
- Rerun: all 7 rows had `exact=True` (NTT == DP all `n`, sum == `B^6`, MITM targets exact);
  all deterministic op counts and memory bytes were identical to the captured output.
  Random dense B=96 and sparse B=8 controls therefore reproduce as claimed, as do all
  sweep rows B=8, 16, 32, 64, 96.

### Memory / timings
- `deep_size` numbers reproduce exactly: log table `1,458.2 KB`; NTT persistent
  `1,788,148 B = 1,746.2 KB` + working residues `593,288 B = 579.4 KB` =
  `2,381,436 B = 2,325.6 KB -> 2,326 KB`; MITM `3,433,892 B = 3,353.4 KB`; DP `5,880 KB`.
- Captured ratios recompute correctly: main `1369.71/145.78 = 9.40x`,
  `3458.52/145.78 = 23.72x`; random B=96 `1453.46/132.22 = 10.99x`,
  `3241.16/132.22 = 24.51x`. Sweep wall-time crossover between B=16 (MITM wins) and
  B=32 (NTT wins) reproduced on rerun (B=16: MITM 14.97 ms < NTT 127.21 ms; B=32:
  MITM 163.30 ms > NTT 118.43 ms).
- **Variability flag (already noted in the doc, line 118):** rerun wall times were noisy:
  main x<85 NTT 149.66 ms (vs 145.78), MITM 1,951.27 ms (vs 1,369.71, +42%), DP
  2,967.95 ms (vs 3,458.52, -14%), giving 13.0x / 19.8x instead of 9.4x / 23.7x;
  randB8 DP 12.58 ms vs 29.87 ms (-58%); total script wall 20.95 s vs 16.8 s. Treat the
  ratios as single-run snapshots, not stable benchmarks; ordering and exact counts are stable.

### Math / asymptotic thresholds
Let `B = n^beta`, MITM build `Theta(B^3)`, query `Theta(min(n, B^3))` per
target, NTT total `Theta(n log n)` (plus `O(n)` group adds for the table, subsumed).
For `K = n^kappa` targets MITM is `Theta(n^{3beta} + n^{kappa+min(3beta,1)})`.
- One query (`kappa=0`): MITM `Theta(B^3)` for `3beta<1`, so NTT wins iff `3beta>1`,
  i.e. **`beta > 1/3`** (matches doc).
- `K=B` (`kappa=beta`): for `3beta<=1`, MITM `Theta(B^4)=Theta(n^{4beta})`; NTT wins iff
  `4beta>1`, i.e. **`beta > 1/4`**. For `3beta>1`, MITM total `~B^3 + Bn = n^{3beta}+n^{1+beta}`,
  whose exponent is `>1` for all `beta>1/3`, so NTT wins there too. The binding threshold
  is therefore `beta > 1/4`. At `beta=1/4` the extra `log n` makes NTT lose. (There is a
  polylog caveat on the NTT side; see corrections.) Measured `B=96, n=8192` has
  `beta = ln(96)/ln(8192) = 0.50654 > 1/4`, consistent.
- Sparse `m=6`: cut support is at most `min(C(B+k-1,k), n) <= min(B^k, n)`; at
  `B=n^{1/6}` layers are `B, B^2, B^3=n^{1/2}, B^4=n^{2/3}, B^5=n^{5/6}, n`, DP is
  `Theta(B^6)=n`, MITM build `Theta(B^3)=n^{1/2}`, `K=B` queries `Theta(B^4)=n^{2/3}`,
  so MITM wins; dense NTT `n log n` would lose. This matches the fragments note.
- **Sharing:** any addition-only DAG with independent free leaves computes
  `sum_i c_i P_i`; repeated sub-sums only change integer coefficients `c_i` (which can be
  folded into scaled factor bases `c_i F`), reducing the variable count only when the
  literal same input is reused. MITM over the remaining distinct variables keeps the
  `B^{t/2}` split. Correct.
- **Scope:** the doc is explicit that this is a restricted dense/galactic toy, requires an
  explicit cyclic labeling (`O(n)` table; infeasible on 256-bit prime-order curves),
  `E(F_p)` here is a smooth 2-group already trivial for Pohlig-Hellman, and the dense
  factor base `X ~ sqrt(p)` gives no sub-rho ECDLP route (`B^2 ~ n`). The NTT engine is
  `O(n log n)` (not `n^{1/3}`), and no practical-ECDLP or `p^{o(1)}` claim is made.

## Errors / corrections (none fatal to the main fixture)

1. **`beta` printed as `0.509` is wrong.** Actual `ln(96)/ln(8192) = 0.50654`, which
   rounds to **`0.507`**. The hardcoded string `beta=0.509` in
   `counting_engine_restricted_toy.py` line 463 (and docstring line 19) appears in output
   line 45; the table correctly prints `0.507`. Replace with the computed value / `0.507`.
2. **Main fixture has 96 target calls but only 95 distinct targets.** `make_targets(...,
   seed=2026)` produced one duplicate (`(2710, 6938)` twice); all other rows had K distinct
   targets. The benchmark still executes 96 queries, so MITM's query count is overhead by
   `1/96 ~ 1%` (conservative against NTT); wording "96 targets" should be "96 target calls
   (95 distinct)" or regenerate the targets. No exactness issue.
3. **"Raw op count" mixes unlike operations; the B=16->32 crossover is wall-time/
   implementation-constant driven, not a raw-op crossover.** `507,904` NTT modmuls are an
   analytic formula (not instrumented), omit butterfly modular adds/subtractions,
   bit-reversal, loop overhead, and the `pow` wlen calls; the CRT term `2n` slightly
   overcounts (one multiply is really a mul-add). Conversely every EC "add" in the
   baselines is affine with a `pow(..., -1, p)` modular inverse. At **B=32**, NTT is
   1.28x faster in wall time despite having **516,096 counted ops vs MITM's 143,056 adds**
   (raw counts favour MITM by 3.6x); the wall win comes from each NTT modmul/butterfly
   being ~5-7x cheaper than each affine EC add. In raw counted ops the crossover occurs
   near **B=59** (`521,088` MITM adds vs `516,096` NTT ops). At B=96 the main fixture has
   both raw counts (516k < 943k < 2.71M) and wall time favouring NTT, so the headline is
   robust, but the doc should not present "crossover B=16->32" as if the raw-op counts
   cross there. A Jacobian/batch-inverted MITM would narrow wall-time gaps (though NTT's
   ~1.8x raw counted-op lead on the main fixture remains a real advantage).
4. **`O(n log n)` modular ops is exact only for fixed number of NTT primes / bounded B.**
   The two primes cover `B^6 < q1*q2 ~ 1.0e18` (`B <= 999`); for asymptotic `B=n^beta`
   growing with `n`, exact CRT needs `Theta(log n)` word-size primes (or growing-precision
   arithmetic), giving `O(n log^2 n)` word-level modmuls (or `O(n log n)` big-int ring
   ops on `O(log n)`-bit numbers). This is absorbed by the polylog in the exponent
   thresholds, which are unchanged. Also the transform needs `n | q_i-1` (true for both
   primes and `n=8192=2^13`); general group orders need suitable primes / padding /
   Bluestein, which the toy does not implement.
5. **Cut/barrier wording is literally wrong and should be labelled heuristic.** Table line
   59 says support `min(C(B+k-1,k),n)` is "minimized at k=3": support grows with `k`;
   what is balanced is `max(k,t-k)` at `k=t/2`, and the MITM cost is the half-support
   `~B^{t/2}`. The paragraph at lines 74-75, "work to cross the cut is at least that
   support times the next factor-base size", as written gives `B^{k+1}` (minimized at
   `k=1`), not `B^{t/2}`; it needs the support of `k-1` sums before the next factor-base
   step. More importantly this is **not a proved lower bound against all algorithms**:
   in the dense regime NTT crosses the same cut in `n log n`, whereas the claimed
   enumeration bound at `B=96, n=8192` would be `nB = 786,432` (NTT's `~n log n` is
   cheaper). The doc acknowledges Fourier's dense win, so the barrier should be described
   as an enumeration-model/sparse-regime heuristic, not a theorem. Likewise "generic F",
   "no exponent gain" for layered/balanced families, and 3SUM-indexing-style remarks are
   heuristic, not proved.
6. **Small memory/time omissions in accounting (ranking unchanged).**
   - `Sigma3Counter`'s build-time pair table is freed before `deep_size` in
     `measure_instance`; for `B=96` the pair table is `577.6 KB` alone but shares most
     point tuples with `s2` keys, adding about **197 KB** at peak (MITM peak ~3,550 KB
     rather than 3,353 KB). NTT `f` indicator assembly happens before `t0` in
     `DenseFourierCounter.__init__` and is not timed or counted in bytes (~64 KB,
     ~0.1 ms); adding it gives NTT ~2,390 KB. DP reported size is post-build and misses
     only transient construction overhead. Corrected ordering: NTT ~2.39 MB < MITM
     ~3.55 MB < DP 5.88 MB. These are `sys.getsizeof` recursive estimates, not RSS, as
     the doc says.
7. **Minor precision:** "NTT memory persistent 1,746 KB + working 579 KB" is fine;
   "`NTT cost independent of B once n is fixed`" holds for the counted work/arrays
   (modmuls/butterflies exactly constant), and wall times vary only by host noise
   (113-150 ms across rows); at small B the `dist` heap bytes are slightly smaller due to
   cached small ints (B=8: 1,682 KB vs 2,326 KB), which is an artifact of `deep_size`.

## Proved vs heuristic

**Proved / mechanically verified here**
- Moduli prime/primitive roots; `n | q_i-1`; `q1*q2 > B^6`; CRT exactness; NTT equals
  exact cyclic 6-fold convolution (unit tests, n=8192 sparse check, DP equality all n).
- Curve orders/group cyclicity and generator for p=8191 and p=31; `B=96` for `X=85`.
- p31 brute force equality for DP/MITM/NTT (both factor bases); main NTT == DP all 8,192
  elements; `sum = B^6`; MITM == DP/NTT on all target calls.
- Operation-count identities for DP (`2,705,376`), MITM (`156,752 + 96*8,192 = 943,184`),
  NTT formula (`8,192` adds + `507,904` modmuls, `212,992` butterflies).
- Support bound `min(C(B+k-1,k), n)` (upper bound) and saturation; `t=6` balanced split
  gives `B^3` MITM; linear-form/coefficient claim for addition DAGs; exponent thresholds
  `beta>1/3` (one query) and `beta>1/4` (`K=B`) under the model
  `T_MITM = Theta(B^3 + K min(n,B^3))`, `T_NTT = Theta(n log n)`.
- Dense DP `Theta(nB)=n^{1+beta}`; sparse m=6 DP `Theta(n)`, MITM `Theta(n^{2/3})`.

**Heuristic / empirical / conditional (not proved)**
- The separator/pathwidth "barrier": support lower bounds for generic `F`, "work >=
  support × next factor-base size", and absence of faster algorithms for generic `F` are
  enumeration/collision heuristics. Dense Fourier itself is a counterexample to any
  universal version. 3SUM-indexing-style hardness is not proved.
- "Generic support ~ min(B^k,n)" is an upper bound; typical size is a random-occupancy
  heuristic.
- "No low-rank/interval structure" for small-x logs rests on a prior toy Fourier probe
  (full rank `n/n`), not a theorem.
- Cost-table claims for layered/bounded-width, balanced trees, pinned-potential graphs,
  coset-union and log-interval factor bases are informal cost accounting (the coset/log
  ones are explicitly degenerate/circular).
- All measured wall-time speedups (9.4x/23.7x, 11.0x/24.5x, crossover bracket, etc.) are
  single-host, single-run Python measurements; rerun variability is large (tens of
  percent), and constants reflect affine per-add inversion in the baselines.

## Summary

The restricted dense fixture, exact NTT/CRT arithmetic, all three baselines, the p31 brute
force, both controls, the density sweep, deterministic op counts, memory accounting, and
the `beta > 1/4` (`K=B`) / `beta > 1/3` (one query) exponent derivation all check out.
The main fixture's NTT win is genuine under both wall time and raw counted ops, and the
note correctly confines itself to a dense toy/galactic regime with no practical ECDLP or
`n^{1/3}` claim. Required corrections are editorial/accounting-level: fix `0.509 -> 0.507`;
note 95 distinct targets among 96 calls; stop treating the counted modmuls and affine EC
adds as directly commensurate and note that the B=16->32 wall crossover is
constant-factor-driven (raw-op crossover ~B=59); qualify `O(n log n)` for growing B;
rewrite/label the cut-barrier paragraph as heuristic; and note the ~0.06 MB NTT / ~0.20 MB
MITM peak-memory omissions. None changes the qualitative verdict.
