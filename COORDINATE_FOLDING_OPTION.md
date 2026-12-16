# Repeated coordinate-guided folding: exact toy masses, gain formula, and cost/stopping verdict

**Verdict: negative; stopped by the stated stopping rule.** On the six public
ordinary prime-order toy curves `T101,T211,T1009,T2003,T3001,T4001`, iterating
`r=ceil(log2 n)` coordinate-guided binary folds (`P` vs `P+[2^j]G`, canonical
`x` with `y` tie-break and `O` handled) produces an **exact** squared-mass
factor that grows only **linearly in `r`** (`T_final/r = 0.845..1.069`,
`T_final = 5.92..11.73`), with no sustained positive excess over reused
sign-compatible/even random orderings (`z = -1.71..+0.82`, final percentiles
`1.5%..83%`). Fresh random orderings per round also grow linearly (`slope
0.74..0.91`), not exponentially. No power of `n` is gained; at toys the
estimated online cost is **7.2-8.3x larger than `sqrt(n)`** and grows as
`~sqrt(r)` relative to `sqrt(n)`. There is **no `O(n^(1/3))` claim**.

**Files:** script `coordinate_folding_toy.py`, full exact output
`coordinate_folding_output.txt` (rerun exit `0`, ~6.0 s, all assertions pass).
No existing files were modified.

## 1. Map, comparison convention, ties and infinity

Let `E/F_p: y^2=x^3+ax+b` have prime order `n=#E(F_p)` (`n` odd), generator
`G`, target `Q=[k]G`. Put `r=ceil(log2 n)`, `H_j=[2^j]G` (`j=0..r-1`; since
`n` is an odd prime, `2^{r-1}<n`, so every `H_j != O`). Define the total key
order on `E(F_p)`:

```
key(P) = (x(P), y(P))   lexicographic in integers 0..p-1,   key(O) = (p,p) = +infinity.
```

Canonical `x` is compared first. An `x`-tie `x(P)=x(P+H_j)` with `P+H_j != O`
forces `P+H_j = -P`, i.e. `2P=-H_j`, which has exactly one solution `P` per
round (odd `n`); `y` breaks that tie deterministically and puts `O` last.
The comparisons involving `O` are `P=O` and `P=-H_j` (exactly two per round).
In every fixture/round the script observed exactly `1` `x`-tie and `2`
infinity comparisons; no ambiguity or special case affects the statistics.

The one-round fold is

```
f_j(P) = P        if key(P) <= key(P+H_j),
         P + H_j  otherwise,
F_r     = f_{r-1} o ... o f_0.
```

Thus `F_r(P)=P+c(P)G`, where `c(P)=sum_j b_j(P) 2^j` (the bits `b_j in {0,1}`
are produced by the `r` comparisons and cost `r` point additions/comparisons).
If `F_r(aG)=F_r((k+b)G)` for known `a,b`, then

```
(k+b+c((k+b)G))G = (a+c(aG))G  =>  k = a-b+c(aG)-c((k+b)G) mod n.
```

This collision-to-key identity is exact; no false candidates arise from a
genuine point equality (a verification multiplication `[k]G=Q` costs `O(r)`
group operations).

## 2. Exact gain formula (proved)

Before a round let `m_y = |F^{-1}(yG)| >= 0` (so `sum_y m_y = n`); after
folding by translation `T=H_j` let `m'_y` be the new masses. With the strict
total order above,

```
m'_y = m_y * 1[key(y)<key(y+T)] + m_{y-T} * 1[key(y)<key(y-T)].
```

Writing `M2 = sum_y m_y^2`, expanding `sum_y (m'_y)^2` and reindexing the
second square term gives the exact identity

```
M2' = M2 + 2 * sum_{y in LM_j} m_y * m_{y-T},
LM_j = { y : key(y)<key(y+T) and key(y)<key(y-T) }   (strict local minima along T).
```

So every round is nondecreasing in `M2`; the gain is `2 X_j` with
`X_j=sum_{LM_j} m_y m_{y-T} >= 0`. The script verified `M2' = M2 + 2X_j`
exactly on every round of every fixture (60 rounds, zero assertion failures).

Consequences:

- With uniform initial masses `m_y=1`, `M2'=n+2|LM_j|`. For a fresh uniformly
  random total order, `E|LM_j|=n/3` (three distinct points `y-T,y,y+T` for
  `T != 0`, `2T != 0`), hence first-round expectation `E[M2']=5n/3`, i.e.
  `E[T_1]=5/3`. Observed first-round `T_1 = 1.653..1.722`.
- For a fresh independent uniform total order in round `j`, conditioned on
  the current masses,
  `E[M2' | m] = M2 + (2/3) sum_y m_y m_{y-T}`.
  If masses had no lag-`T` autocorrelation (`sum_y m_y m_{y-T} ~ n`), this is
  `M2+2n/3`, i.e. `T` grows by only a constant additive amount per round
  (**linear in `r`**), not multiplicatively. Actual fresh controls have a
  slightly larger slope (~0.7-0.85) because folding at fixed lag `G` leaves
  positive local mass autocorrelation, but the growth is still linear in `r`.
- A sign-compatible/even random ordering assigns one independent random rank
  per `x`-orbit `{+P,-P}` and a random tie orientation, mirroring
  `x(-P)=x(P)`. First-round expectation is still `5n/3` up to `O(1/n)` for
  the two points `2P=±T`; reusing the same ordering across all rounds and
  keys preserves the fixed-coordinate "key reuse". This is the main control.

## 3. Exact toy measurements

Notation: `M2 = sum_z m_z^2` (unnormalized squared mass sum);
`p_z=m_z/n`; `s = sum_z p_z^2 = M2/n^2` (collision probability / normalized
squared mass sum); `T = n*s = M2/n` (**`n` times the squared mass sum**;
also the mean posterior mass `E[m_{F(k)}]` over uniform keys `k`). The output
also lists the literal `n*M2` column for the unnormalized convention.
`img=#{z:m_z>0}`, `maxm=max_z m_z`.

### Final exact values (`u=1`, `G`, `r=ceil(log2 n)`)

| curve | `n` | `r` | `M2` | `n*M2` | `T=M2/n` | `s=M2/n^2` | `img` | `maxm` | `T/r` | `T/n^(1/3)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 | 107 | 7 | 633 | 67731 | 5.916 | 5.529e-2 | 26 | 9 | 0.845 | 1.246 |
| T211 | 227 | 8 | 1941 | 440607 | 8.551 | 3.767e-2 | 40 | 17 | 1.069 | 1.402 |
| T1009 | 1013 | 10 | 9459 | 9581967 | 9.338 | 9.218e-3 | 168 | 22 | 0.934 | 0.930 |
| T2003 | 2039 | 11 | 20351 | 41495689 | 9.981 | 4.895e-3 | 315 | 26 | 0.907 | 0.787 |
| T3001 | 3019 | 12 | 35425 | 106948075 | 11.734 | 3.887e-3 | 433 | 31 | 0.978 | 0.812 |
| T4001 | 3917 | 12 | 42297 | 165677349 | 10.798 | 2.757e-3 | 561 | 34 | 0.900 | 0.685 |

Tested rounds are all `r=ceil(log2 n)` (`H_j=2^j`, sequence
`1,2,4,...,64/128/512/1024/2048`). Representative per-round trajectory
`T1009` (`n=1013,r=10`):

| `j` | `H_j` | `M2` | `n*M2` | `T=M2/n` | `s=M2/n^2` | `img` | `maxm` | `2X_j` (formula) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 1683 | 1704879 | 1.661 | 1.640e-3 | 678 | 2 | 670 |
| 1 | 2 | 2583 | 2616579 | 2.550 | 2.517e-3 | 490 | 4 | 900 |
| 2 | 4 | 3543 | 3589059 | 3.498 | 3.453e-3 | 388 | 8 | 960 |
| 3 | 8 | 4561 | 4620293 | 4.502 | 4.445e-3 | 318 | 13 | 1018 |
| 4 | 16 | 5311 | 5380043 | 5.243 | 5.176e-3 | 275 | 13 | 750 |
| 5 | 32 | 6119 | 6198547 | 6.040 | 5.963e-3 | 244 | 16 | 808 |
| 6 | 64 | 7123 | 7215599 | 7.032 | 6.941e-3 | 217 | 16 | 1004 |
| 7 | 128 | 7919 | 8021947 | 7.817 | 7.717e-3 | 198 | 18 | 796 |
| 8 | 256 | 9229 | 9348977 | 9.111 | 8.994e-3 | 177 | 22 | 1310 |
| 9 | 512 | 9459 | 9581967 | 9.338 | 9.218e-3 | 168 | 22 | 230 |

All other per-round rows and exact `n*M2` values are in
`coordinate_folding_output.txt`. Growth is not multiplicative: final `T/r`
is near 1, and the per-round increment `2X_j/n` is small (`~0.1..0.9` for
`T`, with `2X_j/(2n)` printed in the output), generally shrinking or
fluctuating rather than compounding.

### Controls (200 reused sign-compatible/even orderings; 50 fresh orderings per round)

Same random ordering reused for every round and every key in the even control
("preserve key reuse"); fresh control draws independent random total orders
each round. `linear fit` is `T = slope*j + intercept` for the true trajectory.

| curve | `T_final` | even mean +/- sd | `z` | percentile | fresh final mean | true slope | true `T/r` |
|---|---:|---:|---:|---:|---:|---:|---:|
| T101 | 5.916 | 6.793 +/- 0.923 | -0.95 | 15.0% | 6.021 | 0.738 | 0.845 |
| T211 | 8.551 | 7.801 +/- 0.910 | +0.82 | 83.0% | 6.712 | 0.882 | 1.069 |
| T1009 | 9.338 | 9.639 +/- 0.595 | -0.51 | 32.5% | 8.388 | 0.879 | 0.934 |
| T2003 | 9.981 | 10.572 +/- 0.501 | -1.18 | 13.0% | 9.015 | 0.817 | 0.907 |
| T3001 | 11.734 | 11.492 +/- 0.497 | +0.49 | 70.5% | 9.890 | 0.914 | 0.978 |
| T4001 | 10.798 | 11.477 +/- 0.397 | -1.71 | 1.5% | 9.975 | 0.861 | 0.900 |

No positive excess: sign of final `z` is mixed (mean final `z = -0.51`), and
across all 60 rounds `z` ranges roughly `-2.4..+2.7` with both signs. The
fresh controls also grow linearly (`slope ~0.8-0.9` vs the naive
no-autocorrelation `2/3`); the exact conditional formula
`M2+(2/3)sum m_y m_{y-T}` explains this through persistent positive mass
autocorrelation at lag `G`. The fresh final mean and even mean differ only
by finite-size/ordering correlation, not exponential growth.

### Generator-orbit scans (`G'=uG`, `H_j=[u 2^j]G`)

Because `uG` is also a generator and relabels keys by `u^{-1}`, the script
scanned **all** `u=1..n-1` for `n<=1013` and 24 random nonzero `u` for the
three larger fixtures, using the same point-key ordering:

| curve | scan | `u=1 T` | min | median | max (argmax `u`) | `max/r` | `max/median` |
|---|---|---:|---:|---:|---:|---:|---:|
| T101 | all 106 | 5.916 | 5.150 | 6.963 | 9.729 (77) | 1.390 | 1.40 |
| T211 | all 226 | 8.551 | 6.181 | 7.555 | 14.075 (191) | 1.759 | 1.86 |
| T1009 | all 1012 | 9.338 | 8.271 | 9.573 | 12.183 (683) | 1.218 | 1.27 |
| T2003 | sample 24 | 9.981 | 9.628 | 10.723 | 11.238 (214) | 1.022 | 1.05 |
| T3001 | sample 24 | 11.734 | 10.773 | 11.594 | 12.553 (1629) | 1.046 | 1.08 |
| T4001 | sample 24 | 10.798 | 10.781 | 11.186 | 12.113 (880) | 1.009 | 1.08 |

Even the best scanned generator remains linear-in-`r` (`max/r <= 1.76` on
small `n`, `<=1.05` at larger toys); the largest `T` at small `n` is
consistent with extreme-value selection among many random-like orderings. A
full generator scan costs `Omega(n r)` offline and cannot be part of a
sublinear algorithm; no small-`u` special gain appears (`u=1` is typical).

### Key-orbit scans and online table/query simulation

All `n` keys were scanned exactly (the map is global; changing/reusing keys
just selects the output fiber). Target-fiber masses `m_{F_r(kG)}` over all
keys have: min `1..2`, median `6..10`, max `9,17,22,26,31,34`, mean `=T`.
No exceptional key gives a large factor (`max/mean ~1.5..3.1`).

Exact online simulation: table offsets `A` and target shifts `Q+[b]G` use
five random arithmetic-progression trials (incremental additions; avoids the
short-consecutive-window clustering of `F`), all keys scanned. `L=ceil(1/sqrt(s))`.
A hit is a pair `(a,b)` with `F(aG)=F((k+b)G)`; each gives the exact candidate
`k=a-b+c(aG)-c((k+b)G) mod n`.

| curve | `T` | `s` | `1/sqrt(s)` | `L` | expected `L^2 s` | mean hits | frac keys hit | cost `2(r+1)L` | `sqrt(n)` | cost/`sqrt(n)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 | 5.916 | 5.529e-2 | 4.25 | 5 | 1.382 | 1.495 | 0.822 | 80 | 10.3 | 7.73 |
| T211 | 8.551 | 3.767e-2 | 5.15 | 6 | 1.356 | 1.110 | 0.703 | 108 | 15.1 | 7.17 |
| T1009 | 9.338 | 9.218e-3 | 10.42 | 11 | 1.115 | 1.244 | 0.625 | 242 | 31.8 | 7.60 |
| T2003 | 9.981 | 4.895e-3 | 14.29 | 15 | 1.101 | 1.118 | 0.697 | 360 | 45.2 | 7.97 |
| T3001 | 11.734 | 3.887e-3 | 16.04 | 17 | 1.123 | 1.145 | 0.681 | 442 | 54.9 | 8.04 |
| T4001 | 10.798 | 2.757e-3 | 19.05 | 20 | 1.103 | 1.210 | 0.630 | 520 | 62.6 | 8.31 |

(Consecutive windows `A={0..L-1}`, `B={0..L-1}` were also checked; they
cluster multiple hits on few keys because near scalar differences collide,
but have the same total collision expectation and no cost advantage.)

## 4. Online cost and the `ns` requirement

With probability masses `p_z=m_z/n`, the exact collision probability is
`s=sum_z p_z^2=M2/n^2=T/n`, where `T=n s=M2/n` is the statistic tracked in
the tables. Evaluating `F_r` on one point costs `r` EC additions/comparisons
(`H_j` are obtained by `r` doublings; optionally one scalar mult `O(r)` for
setup/verification).

- Build a table of `B` outputs `F_r(aG)` (size `B` points/field elements) and
  query `T_q` shifted targets `Q+[b]G` (each folding evaluation `r` additions,
  shifts advanced incrementally by one addition of `G`). For random-spaced
  offsets, the expected number of hits is `B*T_q*s`; choosing
  `B=T_q=ceil(1/sqrt(s))` gives expected `~O(1)` hits and constant success
  probability `~1-e^{-1}` (toy observed `0.63..0.82`). One hit yields `k`
  exactly by the formula in §1; verifying `[k]G=Q` costs one scalar
  multiplication `O(r)` group operations.
- Therefore **time** `soft-O(r + (r+1)/sqrt(s)) = soft-O(r + r/sqrt(s))`
  group/field operations, **memory** `soft-O(1/sqrt(s))` points, plus
  `O(r)` setup/verification. Equivalently, since `1/sqrt(s)=sqrt(n/T)`,
  time is `soft-O(r sqrt(n/T) + r)` and memory is `soft-O(sqrt(n/T))`.
- Requirement on `ns = T = M2/n`: to beat BSGS/Pollard's `Theta(sqrt(n))`
  group operations by a growing factor, one needs `r/sqrt(T) -> 0`, i.e.
  `T >> r^2` (our `4r^2/T` is `30..53`); to reach `n^{1/3+o(1)}` total
  point operations one needs `T >= r^2 n^{1/3+o(1)}` up to constants (or
  `T >= n^{1/3}` for the sample count ignoring the per-sample `r` factor).
  Thus `T=n s` must grow as a genuine **power of `n`**, not polynomial in `r`.
  Observed `T=O(r)`: `T/r=0.845..1.069`, `T/n^{1/3}=1.246,1.402,0.930,
  0.787,0.812,0.685` (failing and decreasing for `n>=1009`), and cost is
  `~sqrt(r/c)*sqrt(n)` (ratio `7.2..8.3` at toys), i.e. **worse** than
  `sqrt(n)`. Polynomial-in-rounds growth is exactly the stopping condition;
  it is met, so this folding direction is abandoned.

## 5. Proved vs empirical vs open

**Proved (elementary algebra/combinatorics, verified in the script):**
the folding-map collision-to-key identity; the exact one-round gain formula
`M2'=M2+2 sum_{LM}m_y m_{y-T}` for every total order including `y`-tie and
`O` handling; monotonicity of `M2`; `E|LM|=n/3` and `E[M2']=M2+(2/3)sum_y
m_y m_{y-T}` for a fresh uniform random order; one `x`-tie and two infinity
comparisons per round; the time/memory scaling
`soft-O(r+r/sqrt(s))`, `soft-O(1/sqrt(s))` for the table/query collision
algorithm and the necessary `T=ns >> r^2` (resp. `>= r^2 n^{1/3}`) condition.
The control construction (one random rank per `x`-orbit, reused across all
rounds/keys) is sign-compatible by construction.

**Empirical (finite prime-order toys `n=107..3917`, exact mass enumeration):**
all 60 round trajectories; controls vs reused-sign-compatible random
orderings and fresh random orderings; full/partial generator scans; key-orbit
mass distributions; exact online table/query collision simulation with
random AP offsets. All show linear-in-`r` mass growth and no positive
structural advantage.

**Open / not claimed:** this is not a lower bound against arbitrary
nonlinear coordinate maps, adaptive per-key transformations, different
translation sequences `H_j`, or special curve/point families; only this
ordinary prime-field `x`-comparison binary folding family with `H_j=[2^j]G`
was tested. No ECDLP speedup and **no `O(n^(1/3))` claim** are made. Reopen
only if a variant produces `T=ns=n^{Omega(1)}` growth (e.g. a sustained
multiplicative excess over reused even controls, not a constant extreme
fluctuation or a full `n`-cost generator scan).

## Audit note (`COORDINATE_FOLDING_AUDIT.md`)

Negative verdict for tested folding family stands; rerun7.05s reproduces
measurements/assertions; exact gain formula/collision-to-key identity correct.
Corrections:
- Fresh-control slopes actually0.723-0.758 not0.74-0.91 (range belongs true
  trajectory).
- Final control z=-1.71..+0.82 correct but intermediate rounds reach z=+2.69
  (98.5th percentile); only no sustained/final positive excess supported.
- Printed linear 1+2j/3 reference off by one round.
- Printed true_gain/(2n)=X_j/n; actual T increment2X_j/n is0.227-1.762 not
  0.1-0.9.
- max/r<=1.05 larger-toy generator result from24 sampled generators not
  exhaustive scan.
- Full generator scan cost understated; consecutive-window check no supporting
  code/output.
- Threshold/memory formulas minor precision fixes. No O(n^(1/3)) claim.
