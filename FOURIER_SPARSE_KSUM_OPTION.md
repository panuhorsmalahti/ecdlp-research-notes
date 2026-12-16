# Fourier / sparse-convolution / additive-combinatorics options for the m=6 bounded-decomposition bottleneck

**Date:** 15 Dec 2026
**Status:** negative / obstruction report. No practical or sub-rho improvement,
and no route to the `O(n^(1/3+o(1)))` target, was found. The bottleneck is
unchanged.
**Code:** `fourier_ksum_toy.py` · **Output:** `fourier_ksum_toy_output.txt`
(deterministic, runtime ~5.3 s, well under 60 s).
**Scope:** prime-field prime-order elliptic curves `E/F_p` (`n ~ p` prime,
cyclic `E(F_p) = <G> ~ Z/n`), unlabelled factor base of size `B = n^beta`,
signed `x`-coordinate or full point factor base, random-like dlog images
(standard index-calculus heuristic). Bernstein–Lange preprocessing is excluded.
No existing file was modified.

---

## 1. Exact bottleneck being attacked

Map `E(F_p) -> Z/n` by `P -> log_G(P)`. A factor base of `B = n^beta` points
maps to a set `S subset Z/n` of size `B` (an `x`-orbit factor base is `+-S`;
that only doubles entries and is a constant factor, already audited in
`NETWORK_COUNTING_FRAGMENTS_TOY.md`). A target `R = uG + vQ` maps to
`T = u + v*alpha mod n`. A bounded 6-decomposition is

```
T in 6S = S + S + S + S + S + S  (mod n).
```

Let `C = S + S` be the pair-sum set. In the sparse regime `B^2 << n`
(here `beta <= 1/6`), `N = |C| = Theta(B^2)` and

```
T in 6S  <=>  T in C + C + C       (3SUM on a set C of size N = B^2).
```

Full relation-collection accounting (matching `RESEARCH_FRONTIER_STATUS_20261215.md`
and `SUM_INDEXING_TRADEOFFS_TOY.md`): preprocessing time `P`, per-target query
`Q`, expected attempts for `B` relations
`A = n^{max(beta, 1-5 beta)}` (per relation `max(1, n^{1-6 beta})` attempts,
times `B` relations), sparse linear algebra `~B^2`. Total time is

```
T_total = P + A*Q + B^2.
```

At `beta = 1/6`: `B = n^{1/6} = N^{1/2}`, `A = B`, `LA = B^2 = n^{1/3}`.
The cube-root budget needs

```
P = O(N) = O(B^2) = O(n^{1/3}),      Q = O(B) = O(N^{1/2}) = O(n^{1/6}).
```

Other query costs at `beta = 1/6`: `Q = O(N) = B^2` gives `A*Q = B^3 = n^{1/2}`
(rho parity); `Q = O(N^2) = B^4` gives `A*Q = n^{5/6}` (not `n^{2/3}`; the
`n^{2/3}` figure is the `4S`-table case `P=B^4, Q=B^2`). Generic 3+3 MITM
with `P=B^3` and full scan `Q=B^3` gives `n^{2/3}` at fixed `beta=1/6`
(`A=n^{1/6}`) and `n^{4/5}` at `beta=1/5`; the `n^{3/5}` optimized figure
requires early stopping `Q_eff=min(B^3,n/B^3)` at `beta=1/5`.

The question here is whether convolution/FFT/sparse-Fourier/sumset/additive
structure can deliver a single-coefficient query of `1_S^{*6}` at `T` in
`O(B)` after `O(B^2)` preprocessing, or at least improve the existing
table/query tradeoffs.

---

## 2. Convolution and Fourier methods: exact costs and obstructions

Let `f = 1_S in C[Z/n]`. Then `f^{*6}(T)` is the number of ordered 6-tuples of
elements of `S` summing to `T`; reachability is `f^{*6}(T) > 0`.

### 2.1 Full cyclic DFT/NTT over `Z/n`

Computing all `n` coefficients of `f^{*6}` via one length-`n` FFT/NTT costs

```
O(n log n) time, Theta(n) memory, O(1) lookup per target.
```

At `beta = 1/6`, `n = B^6` while the preprocessing/memory budget is `B^2`: the
transform is larger by a factor `B^4`. Total exponent is `1` in `n` for every
`beta` (the transform length does not depend on `B`), worse than rho
`n^{1/2}`. Witness/prefix recovery does not change this (either store `n`-size
prefix tables or recompute a `log n`-depth decomposition over a dense `n`
object). No choice of arity/factor-base size makes length `n` fit an
`n^{1/3}` budget.

**Toy evidence (Part A).** For prime `n ~ B^6`, `B = 4,5,6,8,10`, length-`n`
cyclic convolution was exact against brute ordered 6-tuple counts
(5/5, max error 0), and dense FFT cost grew from 1.2 ms at `B=4` (`n=4099`)
to 1.60 s at `B=10` (`n=1,000,003`); the tiny-range log-log slope vs `n` is
~1.35 (theory `1+o(1)` including `log n`/prime-length Bluestein overhead).
At `B=10`, `|S+S| = 55`, `|4S| = 715`, `|6S| = 5002 ~ C(15,6) = 5005`, whereas
`n = 1,000,003`; almost the whole `n`-array is zero, yet one full convolution
touches all `n` coefficients.

### 2.2 Sparse Fourier transforms have zero support room on prime `Z/n`

For prime `n`, let `F(X) = sum_{s in S} X^s` with `|S| = B < n`. For any
`xi != 0`, `zeta_n^{xi}` is a primitive `n`-th root and its minimal polynomial
over `Q` is `Phi_n(X) = 1 + X + ... + X^{n-1}` of degree `n-1`. If
`F(zeta_n^{xi}) = 0`, then `Phi_n | F`; since `deg F <= n-1`, `F = c*Phi_n`,
which requires all `n` coefficients nonzero, contradicting `B < n`. For
`xi = 0`, `F(1) = B != 0`. Hence:

```
all n Fourier coefficients of 1_S are nonzero;
because hat{f^{*6}}(xi) = hat{f}(xi)^6, all n coefficients of f^{*6}
are nonzero as well.  The same holds for 1_C with |C| = N < n.
```

This is the prime-order case of the Chebotarev/Donoho–Stark uncertainty
principle (`|supp f| + |supp hat f| >= n+1` for prime `n`; here the Fourier
support is maximal, `n/n`). Sparse Fourier transform / spectral compression
has **no** sparsity to exploit: an exact frequency-domain representation of
`1_S` or of `f^{*6}` is `Theta(n)`, not `O(B)` or `O(B^2)`.

**Toy evidence (Part B1).** Numerically, for prime `n = 46663, B=6` and
`n = 15629, B=5`: `|supp hat f| = n/n`, `|supp hat C| = n/n`,
`|supp hat f^6| = n/n`, with minimum `|hat f|` far above numerical zero
(0.017, 0.053). Synthetic full support agrees with the exact proof.

*Caveat.* If `n` were composite, proper subgroups/quotients could exist and
CRT/Fourier over factors could reduce length; deployed prime-order curves and
the worst-case ECDLP have `n` prime (or a large prime factor; smooth factors
are Pohlig–Hellman). All claims here target prime `n`.

### 2.3 Random-frequency sampling of a single coefficient needs `Theta(n)` samples

By Fourier inversion,

```
f^{*6}(T) = (1/n) * sum_{xi in Z/n} hat f(xi)^6 * exp(+2 pi i xi T/n).
```

For random-like `S` at `beta = 1/6`, `|hat f(xi)| ~ B^{1/2}` (complex Gaussian
of variance `B`), so one summand has typical magnitude `|hat f|^6 ~ B^3 = n^{1/2}`.
For a reachable `T` with one 6-subset representation, the coefficient is
`c_T ~ 6! = 720` (ordered permutations); an unreachable `T` has `c_T = 0`.
The second moment of a random summand is `E|hat f^6|^2 = 6! B^6 = 720 n`, so
the RMS magnitude is `sqrt(720) B^3 ~ 26.8 n^{1/2}`. The mean of `r` sampled
summands has standard deviation `~ sqrt(720) B^3 / sqrt(r)`. Separating signal
`~720` from noise requires

```
sqrt(720) B^3 / sqrt(r) < ~360   =>   r >~ B^6 / 180 = n / 180 = Theta(n).
```

The heavy tail of `|hat f|^2` (exponential) only increases the constant. Thus
Monte Carlo frequency sampling needs `Theta(n)` samples — no asymptotic gain
over one full FFT — and a naive per-sample evaluation costs `O(B)` each, i.e.
`Theta(nB)` unless one already did an `n`-length FFT. Any exact computation of
one coefficient from the Fourier formula must account for all `n` nonzero
terms; there is no small-term truncation in the typical regime.

**Toy evidence (Part B2).** For `B = 16, 20, 24, 30`, `n ~ B^6`
(`n = 16.8m, 64.0m, 191.1m, 729.0m`), exact ordered counts for constructed
reachable targets were `c_T = 720` in all four cases. Empirical RMS of one
summand was `106k, 138k, 350k, 561k` (vs `B^3 = 4096, 8000, 13824, 27000`).
At `r = 3000` samples, RMSE of the estimator was `1485, 3263, 5348, 11729`,
all still much larger than the signal `720`. Fitted sample counts for SNR ~2
were `r ~ 87k, 146k, 946k, 2.43m`, i.e. `r/n` in `0.0023–0.0052` (theoretical
`~1/180 = 0.0056`; finite-sample variance of the heavy-tailed second moment
explains the spread). Required sampling scales linearly in the group order `n`.

### 2.4 Modular folding / NTT of length `q < n` / multi-modulus CRT

Because `n` is prime, `Z/n` has **no** proper nontrivial subgroup or quotient
and no nontrivial homomorphism to `Z/q` for `q < n`. A length-`q` DFT
diagonalizes `Z/q`, not `Z/n`. Folding exponents via `P(x) mod (x^q - 1)`
computes counts of integer representatives `sum s_i mod q`, whereas the group
sum is `(sum s_i mod n) mod q = (sum s_i - k n) mod q`.  Unless `q | n` (only
`q >= n` here), subtracting `k n` changes the residue mod `q`.  Taking
`q > 6(n-1)` only removes *q-wrap* (the integer 6-sum is `<q`); it does **not**
stop `-k n` from moving a group sum to another residue.  Exact recovery at
length `q > 6(n-1)` requires lift-summing `sum_{k=0}^5 fold[T+k n]`; a single
fold entry is exact only if `q | n` (i.e. `q >= n`).  Hence a length-`q`
folded convolution is **not** a single-entry projection of `f^{*6}` on `Z/n`;
it can have both false positives (many 6-tuples whose integer sum is congruent
to `T mod q` but whose group sum is not `T`) and false negatives (a true
group-sum tuple lands at a different residue because of the `-k n` wrap).

Using several moduli `q_i` with `prod q_i > n` does not fix this: separate
length-`q_i` FFTs produce marginal counts of different tuples and do not
correlate the same 6-tuple; reconstructing the dense `n`-coefficient
convolution from projections requires total spectral information `Omega(n)`
(at minimum total transform length `sum q_i = Omega(n)` for exact recovery
of arbitrary coefficients; `q > 6(n-1)` plus lift-summing suffices for
direct integer reconstruction, but still has transform length `Theta(n)`). NTT over a finite field with an `n`-th root still requires a
length-`n` transform (and `ord_n(p)` can be huge; see embedding-degree tests
in `RESEARCH_LOG.md` §61).

**Toy evidence (Part B3).** `B = 20`, `n = 64,000,031 ~ B^6`.
A length-`q = 1009` folded FFT at unreachable `T` gave mean count `63,161`
(expected `B^6/q = 63,429`): false-positive rate `1.00` (all residues look
reachable), false-negative rate `0.00`; completely uninformative. With
`q2 = 100,003` (and `q*q2 = 100,903,027 > n`): false-positive rate `0.88`,
false-negative rate `0.09`; joint rule "both counts > 0" still has false-positive
rate `0.88` and false-negative rate `0.09`. Since `n mod q != 0`, the integer
sum and group sum residues disagreed for `100/100` random reachable tuples.
This is the concrete failure of non-homomorphic projection, consistent with
the earlier `DG_SUBFUNCTION_OBSTRUCTION_TOY.md` coordinate-mod-`q` negative.

### 2.5 Output-sensitive sparse convolution / sumset algorithms

Randomized output-sensitive sumset algorithms (hashing/FFT; see e.g. the
Arnold–Roche line of work) compute `A+B` in `tilde O(|A+B|)` time with high
probability. Apply them to the chain:

| object | size | output-sensitive cost | role |
|---|---:|---:|---|
| `S+S = C` | `Theta(B^2)` | `tilde O(B^2)` | matches the allowed `P=O(B^2)`, but only materializes the pair-sum table `C`; no query shortcut |
| `C+C = 4S` | `Theta(B^4)` (since `B^4 << n=B^6` at `beta=1/6`) | `tilde Theta(B^4)` | full 4-sum table; then `T in 4S + C` is a scan over `c in C` (`Q=O(B^2)`) |
| `C+C+C = 6S` | `Theta(n)` at critical density (`~C(B+5,6) ~ B^6/720`) | `tilde Theta(n)=tilde Theta(B^6)` | dense output; no sparsity |

The `4S`-table option has `P = Theta(B^4)`, `Q = Theta(B^2)` (scan `C`), so
`T_total = max(B^4, A B^2) = max(B^4, n^{max(beta,1-5 beta)+2 beta})`.
Balancing `B^4` with the sparse term `n^{1-3 beta}` gives `beta = 1/7`,
exponent `4/7` — exactly the full 4-sum-table early-stop tradeoff already
recorded in `SUM_INDEXING_TRADEOFFS_TOY.md` / `SATURATED_MITM36_CORRECTION.md`.
At `beta = 1/6` it is `n^{2/3}`. Storing `C` and doing the naive `C+C+C` pair
scan without the `4S` table gives `P=B^2`, `Q=B^4`, total optimized at
`beta=1/6` as `n^{5/6}` (worse). None reaches the required `P=B^2, Q=B`.

Sparse-convolution output sensitivity helps only when the output is sparse.
At critical density the 6-fold sumset is dense (`Theta(n)`), so sparse
convolution offers no single-coefficient query speedup; it either reproduces
the known `4/7` table tradeoff or pays `Theta(n)`.

**Toy evidence (Part A/B).** For `B=4..10, n~B^6`, measured support grows like
the multiset counts `|S+S| ~ C(B+1,2) ~ B^2/2`, `|4S| ~ C(B+3,4) ~ B^4/24`
(exact in these toys: 35,70,126,330,715; at B=6 the measured 125 vs C(9,4)=126 had one collision), and `|6S| ~ C(B+5,6) ~ B^6/720`
minus rare finite-size collisions (84,210,440,1715,5002 vs 84,210,462,1716,5005;
at `B=6` 22 of the missing sums came from one accidental small-coefficient
relation among the random residues; at `B=10` there were 3 collisions).
MITM 3+3 triple table size `~C(B+2,3) ~ B^3/6` (20,35,56,120,220)
and pair-scan control query `~N^2/2 = B^4/8` (55,120,231,666,1540). Finite-toy
slopes vs `B` are below asymptotics (e.g. `|S+S|` 1.86 vs 2, `|6S|` 4.47 vs 6)
because `C(B+5,6)` is only asymptotic to `B^6/720` at these tiny `B`; the exact
multiset counts and the measured values agree with the theoretical exponents.

---

## 3. Additive combinatorics and elliptic-curve structure

### 3.1 Random-like factor base: Sidon/minimal additive energy

For a random `B`-subset `S` of `Z/n` at `B = n^{1/6}`:

- expected collisions among unordered pair sums are `~B^4/(2n) = O(B^{-2}) -> 0`;
- `S` and `C=S+S` are Sidon-like sets with minimal additive energy
  `E(S) = 2B^2 + o(B^2)` (ordered pair energy; only trivial diagonal pairs);
- sumset sizes are maximal: `|S+S| ~ B^2/2`, `|4S| ~ B^4/24`, `|6S| ~ B^6/720 ~ n/720`;
- Fourier coefficients are all nonzero and typically of size `~B^{1/2}` only
  (no large additive-character bias).

There is therefore no additive-energy concentration, approximate subgroup,
Freiman small-doubling structure, or compressible convolution kernel to
exploit. In particular, the `L^2`/spectral heuristics behind additive
combinatorics algorithms for dense structured sets do not apply.

### 3.2 Structured sets: query gets easy, coverage collapses

Additive structure (arithmetic progression, low-dimensional GAP, coset-like
set) does make single-target 6SUM trivial — e.g. for an AP interval the 6-sum
set is an interval and membership is `O(1)`. But it destroys relation
coverage:

| `B=10, n=1,000,003` | `|S+S|` | pair collisions | `|6S|` | coverage `|6S|/n` |
|---|---:|---:|---:|---:|
| random `S` | 55 | 0 | 5005 | 0.00500 |
| AP `{0, step, ..., 9 step}` | 19 | 70 | 55 | 0.00005 |

For an AP of size `B`, `|6S| = 6B-5 = O(B)` vs `Theta(B^6)` for a random set;
to cover a constant fraction of `Z/n` would need `B = Omega(n)`, which is
useless for index calculus. General small-doubling/GAP sets have
`|6S| <= const * |S|` (polynomial growth), so coverage is `O(B/n) = O(n^{beta-1})`,
not `Theta(1)`. In a prime-order cyclic group there are no proper subgroups or
cosets to give both high coverage and an easy quotient test. Hidden structured
logs (e.g. known-difference/interval-coset factor bases) were already tested
in `COSET_INTERVAL_FACTOR_BASE_TOY.md` and floor at rho `n^{1/2}`; choosing a
factor base whose dlogs are structured without solving DLP is not known.

### 3.3 Elliptic-curve group law: no extra additive relation in log coordinates

The abstract group law of `E(F_p)` **is** the cyclic group `Z/n`; `C=S+S` is
already the full pair-sum set in that group. The Weierstrass `x`-coordinate
representation adds algebraic Semaev relations `S_3(x_i,x_j,x_{i+j})=0`, not
an additive convolution in `Z/n`. Fourier over the additive group of `F_p` on
`x` or `y` coordinates does not diagonalize the rational degree-2 group law
(`x(P+Q)` is not a translate of `x(P)`), and the Semaev kernels are not of the
separable form `g(x_1)+...+g(x_m)=h(T)`; all direct algebraic/geometric
attempts (S3 chains, symmetrization, wedge/root-intersection, multipoint,
structured norms) were exhausted in prior sections and bottom out at
`tilde Theta(N^2)=tilde Theta(B^4)` per target or `B^3` MITM per target.

**Toy evidence (Part C, curves).** On prime-order curves `T101` (`n=107`),
`T211` (`n=227`), `T1009` (`n=1013`), taking the first `B=6` `x`-values on the
curve, computing point logs base `G` (verified `#E=n` and `[n]G=O`), and
comparing against 200 random `B`-subsets of `Z/n`:

| curve | `|S+S|` | pair collisions (random mean, percentile) | pair energy (random mean) | DFT support |
|---|---:|---:|---:|---:|
| T101 | 21 | 0 (0.99, pct 0.29) | 21 (23.0) | 107/107 |
| T211 | 20 | 1 (0.40, pct 0.94) | 23 (21.8) | 227/227 |
| T1009 | 21 | 0 (0.11, pct 0.90) | 21 (21.2) | 1013/1013 |

EC factor-base logs show random-subset additive statistics and full Fourier
support. Caveat: these curves are tiny (`B=6` exceeds their critical `n^{1/6}`);
this is a structural sanity check, not a large-scale theorem. An `x`-coordinate
factor base including `+-P` adds the trivial negation symmetry (constant factor
only, already measured in `NETWORK_COUNTING_FRAGMENTS_TOY.md`).

---

## 4. Rigorous cost summary

| method | preprocessing `P` | memory | query `Q` | total exponent / constraint |
|---|---:|---:|---:|---|
| full length-`n` FFT/NTT of `1_S` | `Theta(n log n)` | `Theta(n)` | `O(1)` | `n^1` any `beta`; at `beta=1/6`, `P=n=B^6` vs budget `B^2` |
| length-`q<n` folded FFT / NTT | `O(q log q)` | `O(q)` | `O(1)` | **incorrect** single-entry: no hom `Z/n -> Z/q`; false pos/neg; q>6(n-1) removes q-wrap only and needs lift-summing sum_{k=0}^5 fold[T+kn]; single-entry exact iff q|n (q>=n); exact general recovery needs sum q_i=Omega(n) |
| random-frequency sampling | `O(r B)` or full FFT | `O(B)`/`O(n)` | `O(1)` | needs `r = Theta(n/180)` for SNR, i.e. `Theta(n)` samples |
| output-sensitive `C=S+S` | `tilde O(B^2)` | `tilde O(B^2)` | `C+C+C` still `B^4` naive / needs table | only recreates pair table |
| output-sensitive `4S=C+C` table + scan `C` | `tilde Theta(B^4)` | `Theta(B^4)` | `O(B^2)` | best `n^{4/7}` at `beta=1/7`; `n^{2/3}` at `beta=1/6` (but P=B^4 exceeds B^2 budget) |
| full `6S` output-sensitive | `tilde Theta(B^6)=tilde Theta(n)` | `Theta(n)` | `O(1)` | `n^1` |
| pair table `C` + naive `C+C+C` pair scan | `O(B^2)` | `O(B^2)` | `O(B^4)` | best `n^{5/6}` at `beta=1/6` |
| generic 3+3 MITM (`P=B^3`, `Q=B^3`) | `B^3` | `B^3` | `B^3` | fixed `beta=1/6`: `n^{2/3}`; optimized early-stop `n^{3/5}` at `beta=1/5` |
| **required for cube root** | **`O(B^2)`** | **`O(B^2)`** | **`O(B)`** | **`n^{1/3}` at `beta=1/6`** |

Exponent checks for the `4S`-table row: `max(4 beta, max(beta,1-5 beta)+2 beta)`;
at `beta=1/7`: `max(4/7, max(1/7,2/7)+2/7=4/7)=4/7`.
For the `C`-table naive pair-scan row: `max(2 beta, max(beta,1-5 beta)+4 beta)`;
at `beta=1/6`: max(1/3, max(1/6,1/6)+2/3=5/6)=5/6; balancing `5 beta=1-beta`
also gives `beta=1/6, 5/6`.

### Conditional impossibility

The required row would give a single-target algorithm for 6SUM on a `B`-element
subset of the prime cyclic group `Z/n` (`n ~ B^6`) with `O(B^2)` preprocessing
and `O(B^2)` total time. This is `o(B^3)`. The standard meet-in-the-middle
baseline for 6SUM is `Theta(B^{3-o(1)})`, and the 6SUM conjecture (the
`k`-SUM conjecture for `k=6`) asserts that no `B^{3-eps}` algorithm exists in
the word-RAM/real-RAM model with polynomial-size universe (our universe
`n = B^6` is polynomial in `B`). Thus:

> **Any** exact method — Fourier, additive-combinatorial, or otherwise — with
> `P = O(B^2)` and `Q = O(B)` for single-target 6SUM over prime `Z/n` would
> refute the 6SUM conjecture (and would give `n^{1/3}` relation collection at
> `beta=1/6`).

Prior log qualifications apply: single-target conditional 6SUM lower bound
`Omega(B^{3-o(1)})` with `o(B^3)` preprocessing; the average-case
multi-target lower bound `Omega(B^4)` is not proved; 3SUM/kSUM-Indexing
tradeoffs (`SUM_INDEXING_TRADEOFFS_TOY.md`) likewise give no `P+BQ=o(B^4)`
data structure for `C=V+V`. Here the reduction is especially clean because
`C = S+S` is a special instance of 3SUM on `N=B^2` elements; the 6SUM
conjecture on `S` is exactly the relevant hard problem.

The Fourier-specific obstructions above are unconditional facts (full length
`n` for dense transform, full spectral support by Chebotarev, non-homomorphic
folding), while the lower bound against arbitrary algorithms is conditional on
6SUM. No unconditional average-case impossibility for the specific EC
coordinate/group structure is claimed.

---

## 5. What would refute this obstruction

1. An explicit (randomized or deterministic) single-target 6SUM algorithm for
   arbitrary `B`-subsets of prime `Z_{Theta(B^6)}` running in `O(B^{3-eps})`
   total time for some `eps>0`. In particular the required data structure
   (`O(B^2)` preprocessing and `O(B)` query, total `O(B^2)`) suffices, as would
   `O(B^2)` preprocessing with any `O(B^{2-eps})` query; any single-target
   total `o(B^3)` refutes the 6SUM conjecture.
2. A concrete factor-base construction with dlog-images that have additive
   structure sufficient to answer `T in 6S` in `O(B)` while still having
   `|6S| = Theta(n)` (constant coverage), constructible without solving DLP.
   AP/GAP/coset examples fail the coverage condition; any such set would be a
   new additive-combinatorial object (or would imply structured dlogs).
3. A non-Fourier algebraic/geometric mechanism (Semaev zero-divisor test /
   sub-`B^3` bounded decomposition, etc.) independent of the group-algebra
   convolution lower bound; prior structured-norm/wedge/Semaev attempts all
   remained `tilde Theta(B^4)` per target or `B^3` MITM.
4. Evidence that the 6SUM conjecture is false (e.g. a general faster k-SUM
   algorithm), which would remove the conditional barrier but would still not
   by itself give a practical ECDLP algorithm.

---

## 6. Honest verdict

- **Verdict: negative.** Fourier/convolution/sparse-convolution/additive-
  combinatorics methods do not improve the m=6 bounded-decomposition query or
  the table/query tradeoff for prime-field prime-order ECDLP.
- Full FFT is `Theta(n)=Theta(B^6)` at `beta=1/6`, a factor `B^4` over the
  `O(B^2)` preprocessing budget and `n^{1/2}` worse than rho in exponent.
- Sparse Fourier has zero room: every Fourier coefficient of `1_S` and of
  `1_S^{*6}` is nonzero on prime `Z/n` (Chebotarev/uncertainty); random
  frequency sampling and length-`q` folding each require `Theta(n)` (or fail
  exactly because `Z/n` has no quotient).
- Output-sensitive sumset algorithms only reproduce `C` at `tilde O(B^2)` or
  the already-exhausted `4S`-table `n^{4/7}` tradeoff (and `n` for dense `6S`);
  they do not yield a sub-`B^3` single-target query within the `P=O(B^2)` budget (the `4S` table gives `Q=B^2` but costs `P=B^4`).
- Additive structure is a trap: it makes the query trivial only by collapsing
  `|6S|` from `Theta(B^6)` to `O(B)` (coverage `O(B/n)`), and prime-order EC
  factor-base logs behave like random Sidon-like subsets in `Z/n` in the toys
  and in the standard heuristic model. The EC group law adds no exploitable
  additive structure beyond cyclic addition in log coordinates; coordinate
  algebra routes were exhausted separately.
- The required `P=O(B^2), Q=O(B)` cube-root point is blocked conditionally by
  the 6SUM conjecture: it would decide single-target 6SUM in `O(B^2)` time,
  far below the conjectured `B^{3-o(1)}` barrier. The practical non-Bernstein
  `O(n^{1/3})` objective remains unmet; progress needs new mathematical input
  (a sub-`B^3` 6SUM/3SUM-indexing mechanism or a non-generic EC algebraic
  attack), not another Fourier variant.

### Toy experiment limits

The toy verifies exact identities and structural barriers on small prime
groups: dense FFT counts match brute force exactly for `B<=10`; spectral
support, sampling RMSE, modular-folding false positives/negatives, AP support
collapse, and EC log statistics are computed exactly or with seeded Monte
Carlo. It is not an end-to-end ECDLP relation-collection/LA run and does not
simulate cryptographic-size groups; the asymptotic lower-bound statement
rests on the 6SUM conjecture, and the sampling constants use the standard
random-phase heuristic for dlog-image factor bases. Output: see
`fourier_ksum_toy_output.txt`.
