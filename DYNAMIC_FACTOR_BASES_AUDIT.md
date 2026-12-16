# Audit of `DYNAMIC_FACTOR_BASES_OPTION.md` / toy / output

**Audit date:** 15 Dec 2026. **Mode:** independent, read-only on existing files;
one new file (this audit). **Toy re-run:** deterministic output identical to
`dynamic_factor_bases_output.txt` except the runtime line (internal `1.18 s`
now vs recorded `1.36 s`; doc's `~1.4 s` is fair).

## Bottom line

The central negative accounting result is sound **under its stated generic /
random-support model**: dynamic target-dependent factor bases do not yield a
cheap common log system or a sub-rho (`n^{1/3}`) path. The main linear-algebra
lemma, sparse-support obstructions, occupancy/MITM exponents, and every cited
toy number check out (with the precise exceptions below). There is **no fatal
error and no counterexample** to the generic-model conclusion. There are,
however, several **reporting/qualification errors** and two **scope/taxonomy
gaps** that should be corrected:

1. Toy C `randtarget`: "rank(A) full in most runs" is wrong: it is full
   **4/8**, not a majority (those are exactly the 4 undetermined runs).
   "Unknowns grow nearly two per success" overstates: observed `24.5/20 =
   1.225` new unknowns per success (at most 2, finite-universe collisions).
2. Experiment A: "T1009 B=2,3 matches controls" is not exact. The 8th
   near-above-max row is `T1009 B=2,m=3` (`9/506 = 0.0178` vs control max
   `8/506 = 0.0158`); 7 of the 8 above-max rows are `m=2`, not all.
3. F1's "trivially `s >= 2`" and F2's "disjoint supports => `rank(A)=S`" need
   standard nonzero-support / non-collision qualifications (see below).
4. "Only M0 and group-dilation M2 preserve a common accumulating system" is
   too broad: **group target-translates** (`R + F_0`) and affine target
   transforms (`[k_R]R + [c_R]F_0`) also preserve shared logs; they reduce to
   fixed-base rows/target-multiple search and give no exponent gain, but the
   "only" taxonomy is incomplete. Hybrid `fixed + fresh` bases are likewise
   only covered implicitly by `M_used` / effective-universe accounting.
5. "Dense `Theta(B^m)` certificate cost" should remain dimension/algorithm
   language, not an unconditional lower bound: the own doc notes there is no
   universal `Omega(B^m)` decision lower bound.

## 1. Verified: rank and sparse-support facts

- **Lemma 1 (correct).** Rows are `A lambda - b alpha = a` and are consistent
  with true `(lambda, alpha)`. If `b in col(A)`, any `alpha` is achievable by
  shifting `lambda` (so `alpha` is not determined). If `b notin col(A)`, a
  left-null `y` with `y^T A = 0`, `y^T b != 0` gives
  `alpha = -y^T a / y^T b`. Exactly
  `alpha determined <=> rank([A|b]) = rank(A)+1`.
- **Fresh target points add unknowns.** True generically: a new point `P` adds
  an independent log column unless its log is already a known linear function
  of existing unknowns (fixed base, scalar dilation, homomorphic/target-derived
  cases). Disjoint supports with nonempty nonzero rows imply `rank(A)=S`, so
  `b in col(A)` and `alpha` is undetermined. This is correctly used for M5/M7.
- **F1 cycle count (correct with caveats).** For `y^T A=0`, every point column
  used in the support `s` rows has at least two nonzero contributions, so
  `M_y <= m s/2`. Caveats: `s=1` can occur only for a zero-point-support row
  with `b != 0` (an equation `[a]G+[b]Q=O`, i.e. already a DLP solution); for
  `s=2`, `m=2` non-formal dependence requires proportional rows, e.g. two
  target values colliding (again a direct `a+b alpha=0` relation, probability
  `~S^2/n` for random targets). These are negligible/self-defeating events,
  not a loophole, but "trivially `s>=2`" and "needs at least 3 rows" should be
  qualified as "for nonzero distinct generic targets, outside direct
  collisions".
- **F2/F3 (correct with nonempty-support caveat).** Pairwise disjoint
  **nonempty** point supports give full row rank `rank(A)=S`; a zero-support
  row (e.g. formal target-derived cancellation) has zero `A` row and is not
  independent. Rank deficit `rank(A)<S` is necessary for usefulness, and full
  row rank is useless regardless of the number of successes.
- **F1/F2/F3 vs. toy.** Toy C confirms the criterion operationally:
  `determined == (rankAb > rankA)` on every run; alpha recovery via left-null
  gives `37` exactly; fixed run has `rankA=3`, `rankAb=4`, `determined=True`.

## 2. Verified: cost claims

- **Fixed base `B=n^{1/6}`, `m=5/6`.** With
  `p_succ = min(1, c_m B^m/n)` and `B+1` generic rows:
  `m=5: p=Theta(B^{-1})`, attempts `Theta(B^2)=n^{1/3}`, per-target MITM
  `B^3`; total relation work `B^2 * B^3 = B^5 = n^{5/6}`.
  `m=6: p=Theta(1)`, attempts `Theta(B)=n^{1/6}`, total `B*B^3 = B^4 =
  n^{2/3}`. Tables `B^2`/`B^3`, sparse LA `O(B^2)`, dense grid `B^m` all
  match the workspace baseline (`INCONSISTENCY_CERTIFICATES_OPTION.md`).
- **Effective universe `K`.** `T(K) = max(K, n/K^{m-1})`, MITM/attempt `K^3`:
  - `m=5`: `max(K^4, n/K)`, minimized at `K=n^{1/5}` -> `n^{4/5}`;
  - `m=6`: `max(K^4, n/K^2)`, minimized at `K=n^{1/6}` -> `n^{2/3}`;
  both exceed `rho=n^{1/2}`. Arithmetic verified.
- **Dynamic hides table or adds unknowns faster than rows.** Verified
  conceptually: fixed-universe selection pays effective-universe fixed-base
  cost `>= n^{4/5}` (m=5) / `n^{2/3}` (m=6); fresh per-attempt bases give
  `M ~ mS` (or at least fresh columns enough for `rank(A)=S`) until a
  `Theta(K)` cycle/core, so `S << M` and no alpha. The random-cycle threshold
  is heuristic (as labeled), not proved.
- **Certificates.** `A_{S_R}` has exact dimension `B^m`, degree bounds and
  fresh `g_{S_R}` per target; non-amortization across changing `S_R` follows
  from the fixed-set formulation in `INCONSISTENCY_CERTIFICATES_OPTION.md`
  (and even same-`S` batched certificates have no CRT compression). **But**
  "each attempted target pays its own dense `Theta(B^m)` certificate" is an
  algorithm/representation statement, not a proved universal cost: exact
  dimension `B^m`; dense Macaulay/quotient linear algebra is at least
  `Omega(B^m)` representation/work, typically `(B^m)^omega` Gaussian
  elimination or `O~(B^{m-1})` elimination per target; sparse/random/batch
  shortcuts are only heuristic exclusions. The note's own §5 parenthetical
  and §7 list acknowledge this; wording should say "Theta(B^m)-dimensional
  dense representation / dense-method cost, no universal lower bound".
- **No exponent arithmetic errors found.** `m=5` `n^{4/5}` vs rho, `m=6`
  `n^{2/3}` vs rho, MITM `B^3=n^{1/2}`, certificate `B^5=n^{5/6}`/`B^6=n`
  all consistent.

## 3. Model coverage / possible unfair dismissal

- **M0–M7:** the listed models and conclusions are reasonable. M6 target
  multiples genuinely have coverage 1 with zero information; M7 arbitrary
  tuples genuinely make coverage 1 at `O(m)` group ops and add fresh
  unknowns/tautologies. M4 explicitly does not unconditionally rule out
  target-specific algebraic curves; it lists the missing construction
  requirements. This is appropriately scoped.
- **Missing/under-described dynamic models:**
  - **Group target-translate / affine bases:** e.g.
    `S_R = {R + P_i}` (or `[k_R]R + [c_R]F_0`). Logs are
    `log R + lambda_i` (`k_R log R + c_R lambda_i`), so the `B` fixed
    unknowns are shared and rows accumulate. A decomposition
    `R = sum eps_t(k_R R + P_{i_t})` becomes
    `(1-k_R s) log R = sum eps_t lambda_{i_t}` with `s=sum eps_t`. If
    `1-k_R s != 0` this is a fixed-base decomposition of a known scalar
    multiple of `R` (target-multiple search); if zero it is formal. Thus it
    reduces to fixed-base occupancy/MITM and gives no exponent gain, but it
    is another common-accumulating model omitted from the sentence "only
    M0 and group-dilation M2 ...". It should be added to M2/M6-type
    taxonomy.
  - **Partial-overlap/hybrid bases** (`F_0` plus a small fresh target-near
    set): not separately analyzed in §2/§4, though F1 and the `M_used` /
    effective-universe template cover it abstractly. Adding fresh columns
    kept unique per row forces full row rank; reused fresh points become an
    effective fixed universe. Worth stating explicitly, since "only M0 and
    M2" is otherwise easily read as excluding hybrids.
  - **Wording on group dilation:** "costing `~1/p_D` scalar-multiple checks"
    should note each check needs a membership/decomposition test (MITM
    `B^3`) unless a `D`-size table (`|D| <= B^m`) has already been paid;
    the final "same occupancy / no exponent gain" conclusion is still
    correct.
  - **M7 wording:** choosing `P_1,...,P_{m-1}` fresh and
    `P_m=R-sum P_i` gives `m-1` independent fresh logs plus `log R`, not
    `m` independent unknowns; in the flat row matrix there are `m` columns
    (including the derived point), and rows are still tautological/full-rank
    with no accumulation. Conclusion unchanged.
- **Toy M1 caveat:** near windows in the 53-orbit toy reuse points heavily
  after ~20 rows (`M_used` 9–13, `rankA` 7–10, determined 8/8); this is a
  finite-universe effect and the doc says so. The "restrict targets to a
  small interval costs n/B sampling factor" argument is sound in scaling.
- **No unfair dismissal found for the claimed generic-model exponents.**

## 4. Toy re-run and output verification

Re-ran `python dynamic_factor_bases_toy.py` with fixed seeds. Output is
byte-identical to `dynamic_factor_bases_output.txt` excluding the last
runtime line (`1.18 s` internal now; recorded `1.36 s`; wall including shell
startup `3.81 s`, below 45 s). Verified:

- **Coverage (Exp. A, 18 rows):** `near_excl > fixed-random max` in exactly
  **8/18** rows: `T101` B=2,3,4,5 m=2 (4); `T211` B=2,3,4 m=2 (3); plus
  `T1009 B=2,m=3` (1). Thus **7/8 are m=2**, **1/8 is m=3** (the tiny
  `9/506` vs `8/506` deviation). The doc's "mostly m=2" is true; the
  additional "T1009 B=2,3 matches controls" is slightly inaccurate. Cited
  examples match output: T101 B5,m2 mean `.401 [.302,.472]`, near `.491`,
  window `.415`; T211 B4,m2 `.136 [.106,.142]`, near `.177`; T101 B4,m3
  `.648 [.415,.792]`, near `.623`; T211 B2,m3 `.069 [.044,.071]`, near
  `.018`. All `m=3` rows are below control max except the one-orbit T1009
  B=2,m=3 exceedance.
- **Target-multiple (Exp. B):** `53/53` x-orbits reachable for both B=2 and
  B=3 (`106` decompositions checked); every actual point sum verified;
  `max |(scalar_sum - s) mod n| = 0` and all residuals 0. Matches doc.
- **Row simulation (Exp. C):**
  - fixed seed 999: attempts `56`, successes `4`, `M_used=3`, `rankA=3`,
    `rankAb=4`, determined, `alpha_rec=37`, verified 4/4.
  - near: attempts mean `97.4` [64,118]; `M_used` mean `11.6` [9,13];
    `rankA` mean `8.6`; `rankAb` mean `9.6`; determined `8/8`; alpha
    verified `8/8`; rows `160/160`.
  - randtarget: attempts mean `106.0` [85,141]; `M_used` mean `24.5`
    [20,29]; `rankA` mean `19.1`; `rankAb` mean `19.6`; determined `4/8`;
    alpha verified `4/8`; rows `160/160`. Per-seed exact check: rank(A) is
    full (20) in exactly seeds 1,5,7,8 (all undetermined), and rank-deficient
    in seeds 2,3,4,6 (all determined).
  - Corrections as above: doc line 304 "rank(A) full in most runs" -> 4/8;
    doc lines 398–399 "unknowns grow nearly two per success" -> `24.5/20 ~
    1.23` new unknowns per success (short of 2 because of finite-universe
    reuse/cancellations).
- **Latent fixture bug (non-impacting):** `make_fixture(..., alpha=None)`
  leaves `Q=None`; T211 and T1009 therefore have `alpha=None, Q=None` rather
  than an assertion/error (`ec_mul(None, ...)` silently returns `None`).
  Neither fixture uses `Q` in A/B/C, so all reported numbers are unaffected,
  but the fixture should assert `alpha is not None` or require explicit `Q`.

## 5. Scope and proved-vs-heuristic

- **Scope verified.** The note explicitly restricts itself to generic
  prime-order curves/models, acknowledges in §Scope, M4, and §7 that
  non-generic target-specific algebraic curves/rules are **not**
  unconditionally ruled out, and repeatedly states no `O(n^{1/3})`/ECDLP
  algorithm is claimed or obtained (status, toy docstring, closing §7).
  It does not present `n^{4/5}`/`n^{2/3}` as an algorithm claimed by the
  paper; they are lower-cost comparisons, both above rho.
- **Proved/exact:** relation-row consistency, Lemma 1 rank criterion,
  left-null recovery formula, F1 support bound (with generic nonzero-target
  qualification), F2/F3 (with nonempty-support qualification), exact algebra
  dimension `B^m`, formal-identity residual zero for M6, toy exact coverage /
  decomposition / rank / recovery checks.
- **Heuristic/model-qualified:** random-support cycle threshold
  `S=Theta(K)`, `rank=min(S,M)`, occupancy `p_succ=min(1,c_m B^m/n)`,
  non-amortization of dense/sparse certificates, no asymptotic coverage
  advantage of intervals/rational rules, and the non-exclusion of all
  target-specific algebraic curves. The document labels these appropriately
  in §7, except the local wording issues noted above.

## Summary

| Area | Verdict |
|---|---|
| Rank criterion / left-null / F1–F3 | Core correct; add nonzero-support, `s>=2`, collision qualifications |
| Fixed & effective-universe cost exponents | Verified (`n^{4/5}` m5, `n^{2/3}` m6, both `>rho`) |
| Certificate `Theta(B^m)` | Dimension exact; cost is dense-model/representation not universal lower bound |
| Dynamic model taxonomy | M0–M7 sound, but "only M0/M2" misses group target-translates/affine bases and needs explicit hybrid note |
| Toy coverage/target-multiple/rows | Reproducible and numerically matched; fix 3 minor misstatements (`rank full 4/8`, `~1.23` new unknowns/success, T1009 one-orbit exceedance) |
| Scope / no ECDLP claim | Correctly acknowledged and bounded |

**Audit conclusion:** PASS with minor corrections. No mathematical or
computational counterexample to the note's generic-model conclusion; the
changes above improve precision and prevent overclaiming.
