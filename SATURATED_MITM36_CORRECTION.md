# Correction: early-stop saturated 3+3 MITM for `m=6` index calculus is `n^{3/5}`, not `n^{2/3}`

Code: `saturated_mitm36_toy.py` · output: `saturated_mitm36_output.txt`

## What was wrong before

`SUM_INDEXING_TRADEOFFS_TOY.md` (lines 68–74), `BATCHED_WEDGE_QUERY_TOY.md`
(lines 55–66), `EXT3_AND_REPRESENTATION_AUDIT.md` (lines ~314–316) and
`RESEARCH_LOG.md` §36 stated that for fixed `m=6`, the generic 3+3 MITM
scheme optimizes to `n^{2/3}` because the formal balance `3b = 1-2b`
(`b=1/5`) lies in the "saturated regime", and that `n^{3/5}` belongs only to
3-summand relations. That accounting used

```
A = n^{max(b, 1-5b)}  random targets
Q = B^3              full triple-sum table scan per target
total = max(B^3, A * B^3)
```

which forces a full `B^3` scan for every one of `A` targets. For a full
unordered triple-sum table `T_3` (size `|T_3| ~ B^3/6`), scanning entries of
`T_3` and looking up `R-a in T_3` finds a match with probability
`~|T_3|/n` per scanned entry. The expected number of scanned entries per
relation, **including failed targets that exhaust the table**, is

```
n / |T_3| ~ 6 n / B^3.
```

Thus the total expected work for `B` relations is

```
build |T_3| ~ B^3/6  +  B * (n / |T_3|) ~ B^3 + n/B^2,
```

which balances at `B^5 = Theta(n)` (`b=1/5`) and gives

```
total = Theta-tilde(n^{3/5}).
```

This is the same exponent as the full 3-sum table for 3-summand relations,
but here it is valid for fixed `m=6` 3+3 MITM. The `n^{2/3}` value is the
cost of the **non-early-stopping** protocol that scans the full table for
each target even after a witness is found (or the fixed `b=1/6` value).
At `b=1/5` a random target has `~B` triple-sum pairs on average (many more
than one), so early stopping succeeds after `~B^2` table-entry checks rather
than after the full `~B^3` scan.

## Toy implementation and measured results

`saturated_mitm36_toy.py` implements a generic prime-order-group index
calculus with an unlabelled factor base of `B` actual points (random nonzero
multiples of `G`), relation

```
R = uG + vQ = P_{i1} + ... + P_{i6},
```

a full table of unordered triple sums (one witness per distinct triple sum),
and early-stop cyclic scanning of a once-shuffled key list. Each accepted
row is `sum_i c_i e_i - v*alpha = u (mod n)`; rows with distinct random `v`
fix the all-ones/alpha gauge, and Gaussian elimination recovers all
`e_i` and `alpha`. Every witness is re-verified by an actual six-point EC
sum; the recovered `alpha` is verified by `[alpha]G = Q` and equality to
the true scalar.

Choice of `B`: balancing the constants `|T_3| ~ B^3/6` and
`B * 6n/B^3` gives `B = ceil((36 n)^{1/5})` for the toy comparison; the
exponent is the same as `B ~ n^{1/5}`. `B6 = ceil(n^{1/6})` is the fixed
`b=1/6` comparison.

### `B_mode=opt` (`B = ceil((36n)^(1/5))`)

| fixture | n | B | \|T3\| | build adds | attempts | succ/fail | total scans | scan/succ target | scans/row incl fail | mean matches M²/n | rank | solved | logs ok | verify | total s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:--:|:--:|---:|---:|
| T101 | 107 | 6 | 51 | 77 | 7 | 7/0 | 12 | 1.7 | 1.7 | 24.31 | 7/7 | yes | yes | 7/7 | 0.000 |
| T211 | 227 | 7 | 73 | 112 | 8 | 8/0 | 25 | 3.1 | 3.1 | 23.48 | 8/8 | yes | yes | 8/8 | 0.000 |
| T1009 | 1,013 | 9 | 159 | 210 | 10 | 10/0 | 96 | 9.6 | 9.6 | 24.96 | 10/10 | yes | yes | 10/10 | 0.001 |
| T16 | 65,003 | 19 | 1,320 | 1,520 | 25 | 23/2 | 4,023 | 60.1 | 174.9 | 26.80 | 20/20 | yes | yes | 23/23 | 0.011 |
| T20 | 550,657 | 29 | 4,479 | 4,930 | 34 | 30/4 | 23,854 | 197.9 | 795.1 | 36.43 | 30/30 | yes | yes | 30/30 | 0.051 |
| T24a | 16,782,299 | 58 | 34,186 | 35,931 | 62 | 59/3 | 132,434 | 506.4 | 2,244.6 | 69.64 | 59/59 | yes | yes | 59/59 | 0.441 |

All 6/6 `opt` runs solved end-to-end, recovered all `B` factor-base logs
and `alpha`, and verified 100% of witnesses. The measured scan/success-target
values match `|T3|/(M²/n) ~ n/M` (e.g. T24a: 506 vs `n/M=491`); the larger
`scans/row incl fail` at toy sizes comes from finite-size failed targets
that exhaust the table. The failure probability is
`~exp(-C(B+5,6)/n) = exp(-Theta(B^6/(720n)))` in the random-sumset model,
which is `~e^{-B/20}` asymptotically at `B=(36n)^{1/5}`; observed failure
fractions (2/25, 4/34, 3/62) are consistent with this finite-size coverage.
At T24a the 3 failed targets cost `3*34186=102,558` of the 132,434 total
scans, so total scans are failure-dominated there; `scan/succ_tgt` isolates
the asymptotic `n/|T3|` rate, and failures vanish exponentially at larger
`B` because unique decompositions per target grow like `B/20`. Log-log slope of estimated total
additions vs `n` is `0.548` over all six fixtures (`0.574` for `n >= 1013`,
`0.569` for `n >= 65003`; asymptotic `0.600`); finite-size constants and the
shrinking failure term keep the toy slope slightly below `3/5`.

### `B_mode=sixth` (`B = ceil(n^{1/6})`, fixed `b=1/6`)

All 6/6 runs also solved end-to-end (T24a: B=17, |T3|=969, attempts 3,211,
succ/fail=18/3,193, total scans 3,095,750, rank 18/18, solved, logs_ok,
verify 18/18). Here the target match mean `|T3|²/n` is `<< 1`, so most
attempts fail and pay a full `|T3|` scan; measured total additions scale
with slope `0.707` over all fixtures (asymptotic fixed-`b=1/6` exponent is
`2/3`; `ceil` rounding/finite-size constants inflate the measured slope). The optimized `opt`
mode is clearly cheaper at the larger toys (T24a: 132k scans vs 3.10M,
0.44 s vs 4.58 s), and the gap grows with `n`.

## Corrected generic-`m=6` table

For fixed arity `m=6`, unlabelled factor base `B`, a full table of `j`-sums
(`j=3..6`) and early-stop scanning of the complementary `(6-j)`-sums has
work

```
build B^j  +  B * (n / B^j) = B^j + n / B^{j-1},
```

balanced at `B^{2j-1}=n`, giving total `Theta-tilde(n^{j/(2j-1)})`:

| j | B exponent | total exponent |
|---:|---:|---:|
| 3 | 1/5 | **3/5 = 0.6000** (was incorrectly 2/3) |
| 4 | 1/7 | 4/7 = 0.5714 |
| 5 | 1/9 | 5/9 = 0.5556 |
| 6 | 1/11 | 6/11 = 0.5455 |

The best fixed-`m=6` generic full-table exponent remains `6/11`, which is
still worse than Pollard rho `n^{1/2}` and far from `n^{1/3}`. The
"no sub-rho generic route" and overall objective verdict are unchanged.
The 3+3 early-stop result matches the full 3-sum-table cost for 3-summand
relations; the earlier warning should be read as "3/5 is not obtained from
the naive `A*Q` formula with full scans per target", not as "3/5 is invalid
for m=6 3+3".

## Scope and limitations

- This is a **generic group 6SUM table baseline**; it uses no Semaev
  polynomial, no algebraic decomposition oracle, and no curve-specific
  structure. It is not a prime-field `O(n^{1/3})` algorithm.
- Costs counted: triple-table build additions—one add per pair `(i,j)`
  (`C(B+1,2)`) plus one add per unordered triple `i<=j<=k` (`C(B+2,3)`),
  total `~B^3/6`, including duplicate sums skipped by the table—scanning
  additions (one group subtraction/lookup per scanned entry), target
  generation estimate (`2 * O(log n)` adds per target), all failed attempts,
  and linear algebra (dense basis `O(B^2)` field elements, Gaussian time
  `O(B^3)`; omitted from the group-add proxy, same `n^{3/5}` exponent at
  `j=3` and negligible for `j=4..6`). Memory is `|T_3|` group
  elements/table entries plus `O(B^2)` field elements for the basis.
- Random factor base, random targets `R=uG+vQ`, no preprocessing reuse beyond
  the shared table, no special curve, no unproved algebraic assumptions.
- Toy sizes are all far from cryptographic scale; extrapolating the `3/5`
  generic baseline to 256 bits gives `2^{153.6}` group operations, worse than
  Pollard rho `2^{128}` and nowhere near `n^{1/3}`.

**Verdict:** verified correction of the generic m=6 3+3 MITM accounting
`n^{2/3} -> n^{3/5}` at `B ~ n^{1/5}`; best fixed-m=6 generic table remains
`n^{6/11}`; practical non-Bernstein `O(n^{1/3})` prime-field ECDLP remains
open.
