# Known-difference / interval-coset structured factor-base DLP toy (generic group)

Code: `coset_interval_factor_base_toy.py` · output: `coset_interval_factor_base_output.txt`

## Mechanism

Factor base (implicit, size `B = k*M`):

```
F = { P_j + r*G : j = 0..k-1, r = 0..M-1 },
```

where the centers `P_j` are arbitrary curve points with unknown logs `beta_j`,
and the offsets `r*G` are known points.  Thus all factor-base logs are
`beta_j + r`; only `k` base logs `beta_j` (plus `alpha`) are unknown, instead
of `B = kM` unknowns.

For a target `R = u*G + v*Q` and `m` summands, choose a composition
`c=(c_0,...,c_{k-1})`, `sum c_j = m`.  Then

```
R - sum_j c_j P_j = K*G
```

for some `K in [0, m*(M-1)]` iff `R` can be decomposed using `c` and offsets
`r_t in [0,M-1]` summing to `K`.  Since every integer in `[0,m(M-1)]` is a sum
of `m` such offsets (greedy), membership is an O(1) lookup in the precomputed
table `H = { K*G : 0 <= K <= m(M-1) }` of size `L = m(M-1)+1`.

Compositions are precomputed (`T = C(k+m-1,m)` choices) with points
`sum c_j P_j`; each target scan checks `S = R - sum c_j P_j` in `H`.  A hit
gives the linear relation

```
sum_j c_j beta_j + K = u + v*alpha (mod n)
=> sum_j c_j beta_j - v*alpha = u - K (mod n).
```

Collect `k+1` independent rows from random `(u,v)` targets, solve for
`beta_j, alpha`, verify actual `m`-point decomposition and `[alpha]G = Q`.

This is a **generic-group structural factor-base construction** (known
differences/offset intervals; no EC x-coordinate or Semaev algebra).  It is a
new structured-factor-base test, not a non-generic EC curve attack.

## Measured end-to-end DLP results (prime-order toy curves, `m=3`, `alpha=17`)

Parameters chosen as `k=round(n^(1/3))`, `M=round(n^(2/3)/k)` with `B=kM<=n/2`
and `L<n`; centers `P_j` sampled as arbitrary curve points via random x-values
(no logs used by the algorithm; distinctness of all `B` points checked).

| fixture | n | k | M | B=kM | L | T comps | attempts | checks | rank | solved | alpha_rec | verify | ops est | actual ec_adds | est ratio to `sqrt(n)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:--:|---:|---:|---:|---:|---:|
| T101 | 107 | 5 | 5 | 25 | 13 | 35 | 6 | 22 | 6/6 | yes | 17 | 6/6 | 342 | 336 | 33.1x |
| T211 | 227 | 6 | 6 | 36 | 16 | 56 | 7 | 32 | 7/7 | yes | 17 | 7/7 | 460 | 548 | 30.5x |
| T1009 | 1013 | 10 | 10 | 100 | 28 | 220 | 11 | 303 | 11/11 | yes | 17 | 11/11 | 1265 | 1503 | 39.8x |

All 3/3 runs solve the full DLP end-to-end, recover `alpha=17`, and verify
100% of accepted decompositions by summing the actual `m` factor-base points.

Accounting in `total_est` (a **proxy**, not a strict total): table-build
additions (`L-1`), composition precompute additions (`comp_adds`), flat
explicit factor-base size `B`, estimated target scalar-multiplications
(`attempts * (4*bitlen+4)`), scan additions (`checks`), decomposition
verification additions.  It omits center-selection cost, `Q=alpha G`
generation, linear-algebra field operations, and uses a flat `B` instead of
the actual `O(B log M)` center-cost code; instrumented executed non-identity
`ec_add` calls are `336, 548, 1503` versus proxy `342, 460, 1265` (so the
proxy over/under-counts across fixtures and is not strict).  Memory/table is
`L` points, composition list `T` points (reused across targets; streamable in
principle), and `O(k^2)` basis field elements.  Linear algebra over `F_n` is
dense incremental elimination on `k+1` rows (`O(k^3)` field ops).

## Cost model (full accounting; corrected LP optimum)

Let `k = n^a`, table/offset length `L ~ m*M = n^c`, summands `m`:

- table build: exponent `c`;
- composition precompute `T ~ k^m/m!`: exponent `m*a`;
- scan checks `~k * n/L` (high-hit regime; at `k=1,T=1` scan is capped at 1
  per attempt and the target-attempt term dominates): exponent `a + 1 - c`;
- target attempts `~n/(k^(m-1) M)`, capped by at least one target per
  relation: exponent `1 - c - (m-1)a` and `a` for at least `k` targets;
- linear algebra: dense elimination `O(k^3)` exponent `3a` (dominated by
  `m a` for `m>=3`; no sparse-`2a` claim).

The proxy objective is
`max(c, m a, a+1-c, 1-c-(m-1)a, a)`.  For all `a,c >= 0`,

```
max(c, a+1-c) >= (a+1)/2 >= 1/2,
```

so its true minimum is **`1/2` at `a=0, c=1/2` (`k=1`), i.e. BSGS-like
`n^{1/2}`**, for every `m`.  The previously quoted values
`a=1/(2m-1), c=m/(2m-1)`, exponent `m/(2m-1)` (`3/5,4/7,5/9,6/11`) are only
an **interior feasible point** where `c=m a=a+1-c`, not the minimum.  Adding
the explicit factor-base term `a+c` or the target term `a` leaves the `1/2`
optimum unchanged (at `a=0,c=1/2`).  Thus known-difference structure gives no
sub-rho gain; even the implicit proxy floor is already `n^{1/2}` and no
`n^{1/3}` route.

## Accounting / limitations

- Generic group operations only; no EC structure beyond curve point arithmetic;
  no preprocessing reuse beyond per-curve table H, no multiple-target
  amortization, no special curves, no cryptographic-scale claim.
- Factor-base centers sampled as random curve points via random x (logs not
  used in algorithm; alpha=17 known only to simulator for verification).
- `k,M` toy choice is not optimized; measured ops ratios to rho are 30–40×
  worse at these sizes, consistent with the exponent model.
- No unproved algebraic complexity assumptions; table lookup/random u,v are
  explicit; no fast oracle.  Memory includes table H (`L` points), composition
  list `T` points (could be streamed), and LA basis `k+1` rows.
- This is a **negative structural factor-base result**: reducing unknowns from
  `B=kM` to `k` via known offset intervals does not reach `O(n^{1/3})`; the
  proxy cost floor is already `n^{1/2}` at `k=1` (BSGS-like), whether or not
  explicit factor-base construction is counted; `m/(2m-1)` is only an
  interior feasible-point value.  Practical non-Bernstein prime-field
  `O(n^{1/3})` ECDLP remains open.

**Verdict:** negative for structured known-difference/interval coset factor
bases; complete toy DLP recovery 3/3, full cost accounting, no `n^{1/3}` or
sub-rho algorithm.
