# Independent adversarial audit: `coset_interval_factor_base_toy`

Files audited: `coset_interval_factor_base_toy.py`, `coset_interval_factor_base_output.txt` (UTF-16LE with BOM), `COSET_INTERVAL_FACTOR_BASE_TOY.md`.

## Bottom line

- **Mechanism, implementation, and measured toy results check out.** All three fixtures reproduce exactly: 3/3 solved end-to-end, full rank `k+1`, `alpha_rec = 17 = alpha_true`, every accepted decomposition verified by actual point summation.
- **One substantive cost-model algebra error:** the stated LP minimum `m/(2m-1)` at `a=1/(2m-1), c=m/(2m-1)` is **not** the minimum. The true minimum of
  `max(c, m a, a+1-c, 1-c-(m-1)a, a)` over `a,c >= 0` is **`1/2` at `a=0, c=1/2`**, for every `m >= 1`. Even for `m=3..6`, the values `3/5, 4/7, 5/9, 6/11` are values at one feasible interior point, not the LP minimum.
- **The negative conclusion survives, and is slightly stronger:** the model's own floor is `rho = n^{1/2}` (attained by `k=1`, BSGS-like), not merely `> n^{1/2}` in an "implicit" regime. There is still no `n^{1/3}` or sub-rho result for this construction, and no non-generic EC claim.

## Verified items

1. **Algebra/mechanism.**
   - `F = {P_j + rG : j<k, r<M}` has implicit size `B=kM` and logs `beta_j + r`; only `k` base logs (plus `alpha`) are unknown.
   - For `R = uG + vQ = (u + v*alpha)G` and composition `c` with `sum c_j = m`:
     `R - sum c_j P_j = K G` for `K in [0, m(M-1)]` iff `R` decomposes with counts `c` and offsets `r_t in [0,M-1]` summing to `K`.
   - Greedy `take = min(M-1, rem)` for `m` slots produces a valid offset list for every `K in [0, m(M-1)]` (checked exhaustively for `m=3..6, M=10`).
   - Hit relation signs are correct: `sum c_j beta_j - v*alpha = u - K (mod n)`; code uses `coeffs[j]=c_j`, `coeffs[k]=-v`, `rhs=u-K`.
   - `H = {K G : 0 <= K <= m(M-1)}` has `L = m(M-1)+1` distinct keys because `L <= n-1 < n` and `G` has prime order `n`.
2. **Code paths.**
   - Table/offset construction: `cur` steps by `G` for `K=0..L-1`; `mults[r] = rG` for `r=0..M-1` (`K=0` stores `None`, i.e. the identity). `K=0`/`None` hits are handled consistently by `neg` and `ec_add`.
   - `rec(idx, remaining, counts, S)` enumerates all `C(k+m-1,m)` compositions exactly once and accumulates `sum c_j P_j` with counts matching the reported `comp_adds`.
   - Scan starts at a random composition index and wraps through all `T` compositions, so every composition is checked at most once per target; `start + off (mod T)` cannot skip.
   - Slots list length is `sum c_j = m`; offsets length is `m`; `Psum` sums actual points `P_{slot} + r_t G` and compares to `R`.
   - `reduce_row` is valid incremental row-echelon reduction over prime `n`; dependent rows are dropped; `solve_basis` back-substitutes correctly; `alpha_rec` is checked both against `alpha_true` and by `[alpha_rec]G == Q`.
   - Fixture parameters satisfy `B <= n/2` and `L < n`; center selection checks all `B` factor-base points distinct.
   - Small robustness notes (non-triggering here): a contradictory zero-coefficient row would be silently dropped; rows are used even if `Psum != R` (all verified here); recovered `beta_j` are not independently checked by `[beta_j]G == P_j` (only `alpha` is checked, though a full-rank consistent system determines all).
3. **Fixtures and outputs.**
   - Inline enumeration confirms `#E(F_p) = n` is prime and `G` is on-curve, non-identity, of order `n`: T101 `p=101, n=107`; T211 `p=211, n=227`; T1009 `p=1009, n=1013` (`a,b` as in `FIXTURES`).
   - `k=round(n^(1/3))` gives `k=5,6,10`; `M=5,6,10`; `B=25,36,100`; `L=13,16,28`; `T=35,56,220`.
   - Independent replay matches the stored output exactly:

     | fixture | attempts | successes | checks | rank | solved | alpha_rec | verify |
     |---|---:|---:|---:|---:|:--:|---:|---:|
     | T101 | 6 | 6 | 22 | 6/6 | True | 17 | 6/6 |
     | T211 | 7 | 7 | 32 | 7/7 | True | 17 | 7/7 |
     | T1009 | 11 | 11 | 303 | 11/11 | True | 17 | 11/11 |

   - Op sums are internally consistent: `table_adds=L-1` (12, 15, 27), `comp_adds` (55, 83, 285), `verify_adds=2m * verifications` (36, 42, 66), `target_mul_est=attempts*(4*bitlen+4)` (192, 252, 484), and `total_ops_est` equals the sum of the six reported components (342, 460, 1265). Ratios to `sqrt(n)` (33.06, 30.53, 39.75) match the markdown table's rounded values.

## Errors and corrections

1. **LP minimum is wrong (substantive).**
   - Proof of true minimum: for all `a,c >= 0`,
     `max(c, m a, a+1-c, 1-c-(m-1)a, a) >= max(c, a+1-c) >= (a+1)/2 >= 1/2`.
     At `(a,c) = (0, 1/2)` the terms are `(1/2, 0, 1/2, 1/2, 0)`, so the value is exactly `1/2`. Equality forces `a=0, c=1/2`.
   - The claimed point `a=1/(2m-1), c=m/(2m-1)` gives `m/(2m-1) > 1/2` for `m >= 2` (`3/5, 4/7, 5/9, 6/11`), so it cannot be the minimum; the fourth term `1-c-(m-1)a` is `0` there. A numerical grid over `m=2..8` confirms optimum `0.5` at `a=0, c=0.5`.
   - The extra target term `a` does not change this: it is `0` at the true optimum and `1/(2m-1) < m/(2m-1)` at the claimed point. The bug is the omitted boundary `a=0`, not the `a` term.
   - Affected claims: `.py` docstring lines 29-31; printed cost model lines 294-300; markdown lines 80-95 and 109-112 ("implicit ... `m/(2m-1)` ... all `>rho`"). Correct statement: the LP optimum is `n^{1/2}` already at `k=1`; the `m/(2m-1)` expressions are only the value at the interior balance point `c=ma=a+1-c`.
2. **"Explicit B adds `a+c`, then the optimum is `k=1`" is misleading.**
   - Adding `a+c` to the max leaves the minimum at `1/2` (`a+c=1/2` at `(0,1/2)`) and the lower bound `1/2` unchanged. `k=1` is already optimal without the explicit-construction term; for any `a>0`, `max(c,a+1-c) >= (a+1)/2 > 1/2`, so `k>1` is strictly worse regardless of `B`. The stated explicit-case optimum and "every `k>1` worse" are correct, but not caused by adding `a+c`.
   - Consequently "in the implicit-count regime it at best matches full `m`-sum table exponents, all `>rho`" is false: the implicit proxy itself attains `rho = n^{1/2}` (BSGS-like `k=1`), not a strictly worse exponent.
3. **Dense/sparse LA terms.**
   - Dense LA `3a` is dominated by composition `m a` for `m >= 3` (`m=3` tie, `m>=4` strict), so omitting it from the max is harmless. Sparse `2a` is dominated by `3a` and `m a`; "if exploitable" is unproved and not implemented (the toy uses dense list-based incremental reduction, `O(k^3)` field ops; the `.py` docstring line 29 says "LA k^2", inconsistent with the markdown's dense `O(k^3)`).
4. **Minor wording/accounting issues.**
   - Code comment line 115 says "`M ~ n^(2/3)`", but the formula is `M ~ n^(2/3)/k ~ n^(1/3)` (`M=5,6,10`, not `22,37,101`), so the toy sits at `(a,c) ~ (1/3, 1/3)` with `B=kM ~ n^(2/3)` and `T ~ n`. Markdown line 48 gives the correct formula.
   - `.py` docstring line 30 ("Determinant/matching optimization gives total exponent 2/3") is unsupported in these files and inconsistent with the `3/5` narrative; not verified.
   - `total_ops_est` is a **proxy**, not strict full cost. It omits `Q=[17]G` generation, LA field operations, and center-selection cost; the flat `B` term undercounts the code's actual `O(B log M)` center construction (it recomputes `ec_mul(r,G)` inside the `j,r` loop). Instrumented replay counting executed non-identity `ec_add` calls gives `281, 460, 1345` versus `total_ops_est` `342, 460, 1265`; at T1009 the estimate is ~6% below actual executed adds, so "conservative"/"full-cost" is too strong. Scalar-mult estimate `4*bitlen+4` per attempt is otherwise a slight overestimate for the executed additions.
   - "No preprocessing reuse beyond table H" should also mention the precomputed composition list of `T` points, which is reused across targets (and is listed under memory). In the model, scan cost `k*n/L` assumes the high-hit regime `T*L >> n`; at the corrected optimum `k=1`, `T=1` and the scan is capped at `T`, so that term overestimates there (target-attempt term `1/2` still sets the cost; LP minimum is unchanged). Hash-map lookup is O(1) expected, optimistic versus a pure equality-only generic-group model.
   - Output file encoding is UTF-16LE with BOM (readable after decoding); harmless.

## Proved vs heuristic

**Proved / directly verified**
- Decomposition equivalence, greedy offset coverage, table distinctness under `L<n`, linear relation signs, composition enumeration, row-reduction/solve correctness over prime `n`, actual decomposition reconstruction, `alpha=17` recovery.
- Fixture group orders are prime `n` and `G` has order `n`; fixture parameters and all reported counts reproduce exactly.
- LP algebra: exact model optimum is `1/2` at `(a,c)=(0,1/2)`; interior point value `m/(2m-1)`; dense LA `<= m a` for `m>=3`; adding `a` or `a+c` does not change the `1/2` optimum.

**Heuristic / unproved / out of scope**
- The cost-model terms as asymptotic predictions of the toy algorithm (uniform/random hits, independence of relations, negligible overlap of composition cosets, expected checks `~min(T, n/L)`, suppressed log factors and scalar-mult cost).
- "Sparse `2a` if exploitable" and the "determinant/matching `2/3`" remark; neither is demonstrated here.
- Full rank for arbitrary random targets is empirical in the toy, not proved for all seeds/params.
- The LP floor `n^{1/2}` is a lower bound on this proxy objective, not a proof against every generic-group or non-generic EC algorithm; non-generic `O(n^{1/3})` ECDLP remains open as the document states.

## Scope / verdict

Scope is a generic-group structural mechanism using known offset intervals; no EC x-coordinate/Semaev algebra, no reusable cross-instance preprocessing, no multi-target amortization, no cryptographic-scale claim. Memory accounting (`L` table points, `T` compositions, `O(k^2)` basis field elements) is consistent with the code. The toy is a valid negative test of this structured factor-base construction, and the objective (`n^{1/3}`/sub-rho) is unmet; however, the cost-model LP must be corrected from "implicit floor `m/(2m-1) > 1/2`, only explicit `k=1` reaches `1/2`" to "both regimes floor at `n^{1/2}` at `k=1` (BSGS-like), with `m/(2m-1)` only an interior feasible-point value."
