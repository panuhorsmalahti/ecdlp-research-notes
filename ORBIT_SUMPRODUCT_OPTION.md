# Additive energy / sum-product structure of the x-coordinate orbit: exact toys, random baseline and stopping verdict

Diagnostic code: `orbit_sumproduct_toy.py` · deterministic output:
`orbit_sumproduct_output.txt` (seed `20261216`, runtime `18.469 s`, 13 fixtures
`p=67..32803`, `n=79..32533`). Existing workspace files were read only; this note
and the two `orbit_sumproduct_*` artifacts are the only created files.

**Status / verdict.** This is an Idea-11 diagnostic (additive energy / sum-product
of `X={x([k]G)}` in `F_p`), not an algorithm or candidate. On all 13 prime-order
prime-field fixtures — including workspace `J0_67, T101, T211, T1009, T2003,
T3001, T4001` and the `a=1` / `j=0` pairs `p=2089, 8209, 32803` — the finite
x-coordinate set `X` has:

* `|X+X|=|X-X|=p` on **13/13** fixtures, hence doubling `K_+=|X+X|/|X|` in
  `1.7179..2.0434` (`p/m ~ 2`, saturated);
* exact additive energy `E_+(X)` within `0.995071..1.000565` of the exact
  uniform-random-subset baseline `E_rand(m,p)` (mean ratio `0.999534`), with
  `z` in `[-2.497,+0.561]` against `B=64` same-size random subsets and
  `[-2.811,+0.747]` against `B=16` random permutation images; no upper-tail
  excess exists;
* `max_s r_+(s)` near the random scale `~m/2 + O(sqrt(m log m))` (e.g. `8240`
  vs `m=16266` on `F3_a1_32803`), whereas a same-size planted arithmetic
  progression has `max r = m`, `E_AP/E_rand=1.1409..1.3615`, and `z_AP=52.8..795888`.

The only detected structure is **multiplicative** and confined to the `j=0` CM
curves (`zeta*X=X` under a cube root of unity): multiplicative energy excess
`z=9.6..181.1` vs random nonzero same-size subsets, while additive energy stays
random. This is a different operation and does not contradict the additive
verdict. **The stopping rule is triggered:** random-scale additive
energy/doubling, saturated sumsets, no sublinear additive representation; the
additive-energy/sum-product direction is abandoned as a solver lead. No
`O(n^(1/3))` or ECDLP claim is made.

---

## 1. Formalization

### 1.1 The orbit x-set is the public finite x-coordinate set of `E(F_p)`

Let `E/F_p: y^2=x^3+ax+b` be nonsingular over a prime field `p>3`, with prime
group order `n=#E(F_p)` and `n != p`, and let `G in E(F_p)` be nonzero. Since
`n` is prime, `E(F_p)=<G>` and `k -> [k]G` is an isomorphism `Z/n -> E(F_p)`.
For `k=1,...,n-1`, put `P_k=[k]G=(x_k,y_k)` and define

```
X = { x([k]G) : k = 1,...,n-1 }  subset  F_p,
m = |X| = (n-1)/2.
```

**Proof of the count.** `x(-P)=x(P)`, so `x_k=x_{n-k}`. If `x_j=x_k` then
`[j]G = +-[k]G`, hence `j==k` or `j==-k (mod n)` because `G` has prime order
and `n` is odd. Thus every `x`-value is attained at exactly the pair
`{k,n-k}`, no affine point has `y=0` (that would give a `2`-torsion point in an
odd-order group), and `|X|=(n-1)/2`. Since every point of `E(F_p)` is some
`[k]G` or `O`, `X` is exactly the set of all finite x-coordinates of `E(F_p)`.
In particular, on a prime-order curve `X` is determined by the curve `(p,a,b)`
alone and is independent of the choice of `G` and of any target scalar `k`.
Equivalently, for nonzero values, `x in X` iff `x^3+ax+b` is a nonzero square
in `F_p` (and `0 in X` iff `b` is a nonzero square).

### 1.2 Additive statistics and elementary bounds

For `s in F_p`, define the ordered sum and difference representations

```
r_{X+X}(s) = #{(a,b) in X^2 : a + b = s},
r_{X-X}(d) = #{(a,b) in X^2 : a - b = d}.
```

The additive energy, sumset, difference set, doubling constants and maximum
representation are

```
E_+(X) = sum_{s in F_p} r_{X+X}(s)^2
       = #{(a,b,c,d) in X^4 : a + b = c + d},
|X+X|  = #{s : r_{X+X}(s) > 0},      K_+ = |X+X| / |X|,
E_-(X) = sum_{d in F_p} r_{X-X}(d)^2 = E_+(X),
|X-X|  = #{d : r_{X-X}(d) > 0},      K_- = |X-X| / |X|,
maxr_+ = max_s r_{X+X}(s),           maxr_- = max_d r_{X-X}(d).
```

The identity `E_-=E_+` is exact via `(a,b,c,d) -> (a,d,c,b)`. Elementary
bounds for `m=|X|` (any subset of `F_p`) are:

```
2m^2 - m  <=  E_+(X) <= m^3,                    (trivial/diagonal bound; r(s)<=m)
E_+(X)    >= m^4 / |X+X| >= m^4 / p,            (Cauchy-Schwarz on r_{X+X})
maxr_+    >= m^2 / |X+X| >= m^2 / p,            (average representation)
|X+X|     >= min(p, 2m - 1),                    (Cauchy-Davenport)
|X-X|     >= min(p, 2m - 1).
```

The trivial solutions `(a,b)=(c,d)` and `(a,b)=(d,c)` contribute
`2m^2-m` quadruples, giving the diagonal lower bound. Since
`p+1-n = t` is odd (p+1 even, n odd prime) and nonzero (`n=p+1` is even
composite), `n >= p+2` implies `m >= (p+1)/2`, so `2m-1 >= p` and
Cauchy-Davenport forces `|X+X|=|X-X|=p`. This holds on **9/13** fixtures
(`J0_67, T101, T211, T1009, T2003, T3001, F1_a1_2089, F4_j0_2089,
F5_j0_8209`); on the remaining 4 the full sumset was observed empirically.
Important: at density `m/p ~ 1/2`, `K_+~2` is forced by saturation and is
not by itself evidence for or against additive structure.

### 1.3 Convolution, Fourier/Parseval and indexing

Let `f=1_X:F_p->{0,1}`. Then `r_{X+X}` is the cyclic convolution
`f*f` on the additive group `F_p`:

```
r_{X+X}(s) = sum_{a+b=s} f(a) f(b).
```

With the additive DFT `S_X(t) = sum_{x in X} exp(-2*pi*i*t*x/p)`
(`S_X(0)=m`), Fourier inversion gives `hat r(t) = S_X(t)^2`, hence Parseval

```
E_+(X) = (1/p) sum_{t in F_p} |S_X(t)|^4
       = (1/p) ( m^4 + sum_{t != 0} |S_X(t)|^4 )
       = m^4/p + (1/p) sum_{t != 0} |S_X(t)|^4.
```

Equivalently `sum_s (r(s)-m^2/p)^2 = E_+(X)-m^4/p`. Thus:
large additive energy / a heavy Fourier coefficient of `1_X` (over `F_p`)
means additive structure; `|X+X|` is the support of `r`; and
`E_+(X)-(2m^2-m)` counts nontrivial ordered additive quadruples (collisions
between pair sums). Two standard ways to compute all `r(s)` are:

* sparse pair-sum hashing/sorting: `O(m^2)` time and `O(m^2)` memory;
* FFT/NTT convolution over `F_p`: `O(p log p)` time and `O(p)` memory.

In indexing / 3SUM-indexing language, the pair-sum multiset
`{a+b: a,b in X}` has `m^2` entries in `p` bins, and its collision multiplicity
is governed by `E_+`: small energy makes pairwise sums nearly collision-free
(unambiguous 2-sum lookup), while large energy gives many representations per
sum (list decoding / compressed sumset). Each item leads only to an
`O(p log p)` or `O(m^2)` diagnostic here (cost accounting in Sec. 5).

### 1.4 Correct generic random baseline

Let `X` be a uniform random `m`-subset of `F_p` (`p` odd prime). Classify
ordered additive quadruples `(a,b,c,d) in F_p^4` with `a+b=c+d` by the number
`r` of distinct entries. The counts are:

| distinct entries `r` | ordered quadruples | probability all in `X` |
|---:|---:|---:|
| 1 | `p` | `(m)_1/(p)_1` |
| 2 | `2p(p-1)` (`a=c,b=d` or `a=d,b=c`, `a!=b`) | `(m)_2/(p)_2` |
| 3 | `2p(p-1)` (repeat `a=b` or `c=d`; other pairings force `r<=2`) | `(m)_3/(p)_3` |
| 4 | `p(p-1)(p-3)` (remainder from `p^3` total solutions) | `(m)_4/(p)_4` |

Therefore the exact random baseline is

```
E_rand(m,p) := E[E_+(X)]
  = m + 2m(m-1) + 2m(m-1)(m-2)/(p-2) + m(m-1)(m-2)(m-3)/(p-2)
  = 2m^2 - m + m(m-1)^2(m-2)/(p-2).
```

For fixed density `rho=m/p`, expanding in `p` gives

```
E_rand(m,p) = p^3 rho^4 + 2 p^2 rho^2 (1-rho)^2 + O(p).
```

At exact half density `rho=1/2` (i.e. `p=2m`), this is
`E_rand = m^3/2 + m^2/2`; for our prime-order curves `m=(n-1)/2` and
`|n-p| <= 2 sqrt(p)`, so `rho=1/2+O(p^{-1/2})` and the leading term is
`m^4/p = rho^4 p^3 ~ m^3/2` (not `m^2`). The quadratic term `2m^2-m` is the
trivial diagonal lower bound only; it is lower order for dense sets, exactly
as the expansion shows. In the sparse regime `p >> m` the same formula becomes
`m^4/p + 2m^2 + ...`.

**Correcting the `n^4/p` bookkeeping.** If `m` denotes the set size and the
ambient group has size `p`, the random leading term is `m^4/p`, not `m^2`.
With `p ~ n` and set size `m ~ p/2 ~ n/2`, `m^4/p ~ n^3/16` (in terms of `m`,
`m^4/(2m)=m^3/2`), a **cubic**; `n^2` is only the diagonal `2m^2-m` part.
For comparison, a same-size arithmetic progression `AP={0,...,m-1}` with no
cyclic wrap (`2m-2<p`) has exact energy

```
E_AP = (2m^3+m)/3,    maxr_AP = m,    |AP+AP| = 2m-1,
```

so `E_AP/m^3 -> 2/3`, about `4/3` of the random leading term `m^3/2`, and
`maxr_AP` is about twice the random average `m^2/p ~ m/2`. When `2m-2 >= p`
(as on some `p<n` fixtures), cyclic wrap adds representations; the script
computes the exact cyclic value by convolution.

### 1.5 What small additive energy / doubling would enable (and why it is not an ECDLP route)

* **Small doubling `|X+X| << 2m` or large energy** (many additive relations):
  in torsion-free/F_p rectified regimes, small doubling yields Freiman/GAP
  structure — `X` is contained in a low-dimensional generalized arithmetic
  progression — enabling compact storage, fast additive convolution, sumset
  indexing, or many 2-sum representations (AP positive control). At density
  `~1/2`, Cauchy-Davenport and coverage make `|X+X|~p~2m` unavoidable, so
  doubling cannot be small; additive energy is the only sensitive additive
  scalar here.
* **Small additive energy** (near-minimal pair-sum collisions): pair sums are
  almost all distinct, so a 2-sum hash/index is nearly collision-free and
  list sizes are small. But the pair-sum table still has `m^2 ~ n^2/4 >> p`
  entries, while FFT convolution costs `O(p log p)=O(n log n)`; neither is
  sublinear in `n`.
* **What an exploit would need:** a way to discover/use additive structure of
  `X` without traversing the full orbit or doing an `O(p log p)` transform
  (a subcube-root route), and a way to turn additive relations among
  `x`-values into scalar/group-law relations. Neither exists. Field addition
  `x_i+x_j=x_l+x_r` is not the elliptic-curve group law (chord-tangent is a
  degree-2 rational map), and for prime-order `E(F_p)`, `X` is public
  curve data: even a perfect GAP model of `X` could only compress the public
  x-coordinate set, not reveal the target scalar `k` in `Q=[k]G`. Recovering
  scalars from x-coordinates is itself the ECDLP.

---

## 2. Distinctness from complex-frequency/ratio energy/residual collisions and from multiplicative energy

These diagnostics all involve elliptic-curve coordinates, but live in different
groups/operations; no inequality between them is asserted or observed.

| statistic | ambient object | operation | what it measures |
|---|---|---|---|
| additive energy `E_+(X)` (this note) | set `X` of x-values in additive group `F_p` | field addition `x+x'` | additive quadruples / additive Fourier `1_X` on `F_p` |
| complex frequency `mu_xi` (`complex_frequency_phase_toy.py`) | scalar labels `Z/n`, feature `F([a]G)` | additive character `exp(-2*pi*i*xi*a/n)` on scalar index | phase coherence under translation by `Q=[k]G`; lives on dual of `Z/n`, not on `F_p` |
| ratio energy `H=sum_s b_s^2` (`ratio_energy_toy.py`) | pairs `(k, tilde{x}_k mod n)` over mixed modulus `n` | multiplicative ratio `k == s tilde{x}_k (mod n)` (lines through origin in `F_n^2`) | scalar-coordinate collinearity mod `n`; not field addition of x-values |
| residual collisions `C` (`orbit_pole_collision_toy.py`) | residual map `R(P_k)=[k-tilde{f}(P_k)]G` on `Z/n` | additive lift difference `tilde{f}(P_{k+h})-tilde{f}(P_k)==h (mod n)` | parallel-slope collision roots of rational functions; bounded by pole degree `O(Dn)` |
| multiplicative energy `E_x(X*)` (secondary companion here) | nonzero x-values `X* subset F_p^*` | field multiplication `x*x'` | multiplicative quadruples/product set; detects the `j=0` CM symmetry |

* **Complex frequency:** `mu_xi` is a Fourier coefficient in the scalar domain
  `k in Z/n`, not in the value domain `F_p`. Even a large additive Fourier
  coefficient `S_X(t)` of `1_X` gives no phase `exp(2*pi*i*xi*k/n)` relation:
  translating `P -> P+[t]G` acts on `x` through a degree-4 Lattès rational map,
  not by additive translation in `F_p`. Thus `E_+(X)` neither implies nor is
  implied by a coherent single-frequency feature.
* **Ratio energy:** the previous ratio-energy study counts `k X_l == l X_k
  (mod n)` with `X_k = tilde{x}_k mod n`; it is a mixed-modulus determinant
  congruence (multiplicative ratio in `F_n`), whereas `E_+(X)` counts
  `x_i+x_j=x_l+x_r` in `F_p`. The canonical lift mod `n` is not a ring
  homomorphism from `F_p`, so there is no transfer of bounds or structure.
* **Residual collisions:** `C` counts solutions of
  `f(P_{k+h})-f(P_k)==h (mod n)`; these are additive congruences in scalar
  labels/canonical lifts with rational-function root bounds, while `E_+(X)`
  counts additive relations among field x-values. They are unrelated
  statistics, not two faces of one additive object.
* **Multiplicative companion / sum-product:** `E_x(X*)` counts
  `x_1 x_2 = x_3 x_4` in `F_p^*`, a distinct operation. For `j=0` curves
  (`y^2=x^3+b` with `p=1 mod 3`), the automorphism `(x,y)->(zeta x,y)` gives
  `zeta*X=X` and produces measurable multiplicative-energy excess (Sec. 4.3),
  while additive energy remains random. The sum-product sets `|X+X|` and
  `|X.X|` are both saturated (`p` or `p-1`), so sum-product at density `1/2`
  supplies no compression either.

---

## 3. Exact toy design, fixtures and verification

**Fixtures.** All 13 are prime-order short Weierstrass curves over prime fields
(`a=0` means `j=0`; `a=1` is the workspace special case), spanning
`p=67..32803`, `n=79..32533`, both `p<n` and `p>n`:

| name | p | a | b | n | G | tag |
|---|---:|---:|---:|---:|---|---|
| `J0_67` | 67 | 0 | 7 | 79 | (2,22) | j=0 small |
| `T101` | 101 | 59 | 6 | 107 | (78,4) | workspace |
| `T211` | 211 | 166 | 158 | 227 | (155,121) | workspace |
| `T1009` | 1009 | 1 | 14 | 1013 | (0,425) | a=1 workspace |
| `T2003` | 2003 | 896 | 1219 | 2039 | (1,46) | workspace |
| `T3001` | 3001 | 1159 | 1467 | 3019 | (1,714) | workspace |
| `T4001` | 4001 | 2763 | 1486 | 3917 | (3,1329) | workspace p>n |
| `F1_a1_2089` | 2089 | 1 | 6 | 2153 | (2088,2087) | a=1 p<n |
| `F4_j0_2089` | 2089 | 0 | 7 | 2143 | (2088,1779) | j=0 p<n |
| `F2_a1_8209` | 8209 | 1 | 38 | 8111 | (8208,8203) | a=1 p>n |
| `F5_j0_8209` | 8209 | 0 | 7 | 8293 | (8208,5341) | j=0 p<n |
| `F3_a1_32803` | 32803 | 1 | 1 | 32533 | (32799,26739) | a=1 p>n |
| `F6_j0_32803` | 32803 | 0 | 7 | 32497 | (32802,22454) | j=0 p>n |

All checks pass inside the script: `p,n` prime, nonsingular, `G` on curve,
exact `#E(F_p)=n` by quadratic-character count, `[n]G=O`, full orbit
`k=1..n-1` traversed with every point on curve, x-pairing
`x([n-k]G)=x([k]G)`, and `|X|=(n-1)/2`. The `0 in X` flags are True for
`T101, T1009, F1_a1_2089, F2_a1_8209, F3_a1_32803`; `zeta*X=X` verified for
the four `j=0` rows (`p=1 mod 3`: `zeta=37,1262,3265,5022`).

**Exact convolution path.** Fixture representations are computed by an exact
NTT convolution (`998244353`, length up to `2^17`, coefficients exact since
`r(s)<=m<mod`); the rounded numpy-FFT path used for random controls agrees
array-for-array with NTT on every fixture (maximum rounding deviation
`5.457e-12` including sparse controls), and direct `O(m^2)` pair-sum counting
agrees with NTT/FFT on small fixtures `J0_67, T101, T211, T1009` (matching
full `r` arrays; e.g. `T1009` `E=65,095,322`, `|X+X|=1009`, `maxr=283`).
Additional checks: `E_-=E_+` on all fixtures; random reordering of `X` leaves
energy invariant; AP no-wrap formula `(2m^3+m)/3` matches computed values
where `2m-2<p` (`T4001, F2, F3, F6`); random-subset control means match the
exact `E_rand` formula (mean ratios `RS=1.00002499`, `RP=1.00007950`).
Controls: `B_sub=64` uniform random same-size subsets, `B_perm=16` random
permutation images `pi(X)` under a uniform permutation of `F_p`, `B_mult=32`
random same-size nonzero subsets for the multiplicative companion, plus
`B_sparse=24` controls for the supplementary sparse-density check.

---

## 4. Results

### 4.1 Exact additive structure

`E_rand` is the exact formula of Sec. 1.4; all `|X+X|=|X-X|=p` (13/13), so
only `K_+` is shown. `E_+/m^3` ranges `0.4896..0.5881` (small-p `J0_67`
highest at `0.5881`, large-p rows `~0.495..0.505`, approaching the random
leading constant `1/2`).

| fixture | p | n | m | \|X+X\|=p | K_+ | maxr | E_+ | E_rand | E_+/E_rand |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| J0_67 | 67 | 79 | 39 | 67 | 1.7179 | 27 | 34,887 | 35,059.8 | 0.995071 |
| T101 | 101 | 107 | 53 | 101 | 1.9057 | 35 | 79,261 | 79,392.4 | 0.998345 |
| T211 | 211 | 227 | 113 | 211 | 1.8673 | 72 | 778,685 | 778,245.1 | 1.000565 |
| T1009 | 1009 | 1013 | 506 | 1009 | 1.9941 | 283 | 65,095,322 | 65,096,963.8 | 0.999975 |
| T2003 | 2003 | 2039 | 1019 | 2003 | 1.9657 | 561 | 538,798,899 | 538,790,543.9 | 1.000016 |
| T3001 | 3001 | 3019 | 1509 | 3001 | 1.9887 | 810 | 1,728,925,129 | 1,728,915,708.0 | 1.000005 |
| T4001 | 4001 | 3917 | 1958 | 4001 | 2.0434 | 1018 | 3,675,452,782 | 3,675,517,416.2 | 0.999982 |
| F1_a1_2089 | 2089 | 2153 | 1076 | 2089 | 1.9414 | 596 | 642,210,904 | 642,212,887.6 | 0.999997 |
| F4_j0_2089 | 2089 | 2143 | 1071 | 2089 | 1.9505 | 589 | 630,362,271 | 630,369,132.3 | 0.999989 |
| F2_a1_8209 | 8209 | 8111 | 4055 | 8209 | 2.0244 | 2090 | 32,944,571,895 | 32,944,597,298.1 | 0.999999 |
| F5_j0_8209 | 8209 | 8293 | 4146 | 8209 | 1.9800 | 2181 | 36,002,208,918 | 36,002,158,435.0 | 1.000001 |
| F3_a1_32803 | 32803 | 32533 | 16266 | 32803 | 2.0167 | 8240 | 2,134,208,099,706 | 2,134,208,649,352.7 | 1.000000 |
| F6_j0_32803 | 32803 | 32497 | 16248 | 32803 | 2.0189 | 8211 | 2,124,775,639,272 | 2,124,778,023,344.2 | 0.999999 |

**Scaling.** Log-log slope of `E_+` vs `p` is `2.921261` (vs `m`: `2.978544`);
`log(E_+/E_rand)` vs `log p` slope is `+0.000445` with ratio range
`0.995071..1.000565`, mean `0.999534`. There is no systematic excess or
deficit beyond sampling noise; even the largest `|z|` (`F6_j0_32803`,
`z=-2.497`) is a `-1.1e-6` relative deficit (below random mean, upper-tail
`1.000`) among 13 multiple tests. `maxr` stays at the random scale (e.g.
`8240` vs `m=16266` on F3; random control max buckets on the order of
`~m/2+O(sqrt(m log m))`), while AP same-size `maxr=m`.

### 4.2 Random controls and same-size planted AP positive controls

`RS`: uniform random same-size subset (`B=64`, mean/sd and `z=(E_X-RS_mean)/RS_sd`);
`tail>=`: fraction of RS controls with energy `>= E_X`; `RP`: random
permutation image (`B=16`, z shown); AP is `{0,...,m-1}` with the same `m`;
`AP z` is relative to the RS control distribution.

| fixture | RS mean | RS sd | z(RS) | tail>= | z(RP) | AP maxr | AP E/E_rand | AP E/E_X | z(AP) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| J0_67 | 35,066.5 | 93.3 | -1.923 | 1.000 | -1.845 | 39 | 1.1409 | 1.1465 | 52.8 |
| T101 | 79,398.9 | 162.5 | -0.849 | 0.797 | -0.885 | 53 | 1.2509 | 1.2529 | 122.6 |
| T211 | 778,279.6 | 722.5 | 0.561 | 0.188 | 0.492 | 113 | 1.2375 | 1.2368 | 255.8 |
| T1009 | 65,097,344.8 | 5,995.8 | -0.337 | 0.594 | 0.275 | 506 | 1.3268 | 1.3268 | 3,547.9 |
| T2003 | 538,791,262.9 | 17,270.8 | 0.442 | 0.312 | 0.259 | 1019 | 1.3092 | 1.3092 | 9,647.3 |
| T3001 | 1,728,914,557.6 | 30,027.4 | 0.352 | 0.266 | 0.747 | 1509 | 1.3250 | 1.3250 | 18,710.6 |
| T4001 | 3,675,518,054.8 | 52,658.7 | -1.240 | 0.891 | -1.427 | 1958 | 1.3615 | 1.3616 | 25,234.6 |
| F1_a1_2089 | 642,213,971.2 | 15,773.6 | -0.194 | 0.578 | -0.173 | 1076 | 1.2933 | 1.2933 | 11,942.8 |
| F4_j0_2089 | 630,368,826.9 | 15,841.8 | -0.414 | 0.625 | -0.506 | 1071 | 1.2993 | 1.2993 | 11,909.5 |
| F2_a1_8209 | 32,944,590,020.6 | 133,152.1 | -0.136 | 0.484 | -0.101 | 4055 | 1.3493 | 1.3493 | 86,415.4 |
| F5_j0_8209 | 36,002,161,915.6 | 152,591.0 | 0.308 | 0.391 | 0.354 | 4146 | 1.3197 | 1.3197 | 75,425.8 |
| F3_a1_32803 | 2,134,208,640,878.1 | 1,073,939.6 | -0.504 | 0.672 | -0.472 | 16266 | 1.3444 | 1.3444 | 684,327.8 |
| F6_j0_32803 | 2,124,777,944,497.8 | 923,299.3 | -2.497 | 1.000 | -2.811 | 16248 | 1.3458 | 1.3458 | 795,888.2 |

**AP sumset saturation.** Same-size AP `|AP+AP|` equals `p` on the wrapped
cases and `2m-1` on `T4001` (`3915`), `F2` (`8109`), `F3` (`32531`), `F6`
(`32495`), i.e. `K_AP=1.7179..1.9999`, visually indistinguishable from the
orbit's saturated `K_+~2` — doubling is not the discriminator at density 1/2.
The AP positive control is detected decisively by additive energy
(`E_AP/E_rand=1.1409..1.3615`, `z_AP>=52.8`) and `maxr=m`; no orbit fixture
shows either signature.

**Sparse-density sensitivity (supplementary, NOT same-size).** To confirm
the harness detects additive structure when density is below saturation, the
script plants APs of size `m0=floor(sqrt(p))+1` at `p=1009, 8209, 32803`:

| p | m0 | AP \|A+A\| | K_AP | AP maxr | AP E | random mean E | random maxr | AP z | random \|A+A\| ~ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1009 | 32 | 63 | 1.969 | 32 | 21,856 | 2,918.7 | 9 | 237.1 | 423 |
| 8209 | 91 | 181 | 1.989 | 91 | 502,411 | 24,474.3 | 12 | 2,362.0 | 3,304 |
| 32803 | 182 | 363 | 1.995 | 182 | 4,019,106 | 98,727.7 | 14 | 11,238.6 | 13,123 |

At density 1/2 this gap disappears because both sumsets cover all of `F_p`;
only the energy/max-rep signal remains, and it agrees with the random baseline.

### 4.3 Multiplicative / sum-product companion (distinct multiplicative statistic)

`X*=X\{0} subset F_p^*`, `m*=|X*|`, `E_x=sum_g r_x(g)^2` for
`r_x(g)=#{(a,b) in (X*)^2: ab=g}`, product set `|X.X|` counted in `F_p`
(includes `0` iff `0 in X`); controls are `B_mult=32` uniform random
same-size subsets of `F_p^*`.

| fixture | m* | \|X.X\| | K_x | E_x | ctrl mean | ctrl sd | z_x | E_x/ctrl | zeta*X=X |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| J0_67 | 39 | 66 | 1.6923 | 36,207 | 35,546.3 | 68.7 | 9.622 | 1.018587 | True |
| T101 | 52 | 101 | 1.9423 | 74,464 | 74,396.2 | 213.3 | 0.318 | 1.000911 | - |
| T211 | 113 | 210 | 1.8584 | 782,425 | 781,898.8 | 694.4 | 0.758 | 1.000673 | - |
| T1009 | 505 | 1009 | 1.9980 | 64,656,445 | 64,648,756.2 | 7,080.9 | 1.086 | 1.000119 | - |
| T2003 | 1019 | 2002 | 1.9647 | 539,077,945 | 539,058,855.9 | 14,486.1 | 1.318 | 1.000035 | - |
| T3001 | 1509 | 3000 | 1.9881 | 1,729,483,471 | 1,729,484,962.0 | 17,751.6 | -0.084 | 0.999999 | - |
| T4001 | 1958 | 4000 | 2.0429 | 3,676,417,034 | 3,676,422,962.6 | 40,728.7 | -0.146 | 0.999998 | - |
| F1_a1_2089 | 1075 | 2089 | 1.9433 | 640,127,701 | 640,138,625.2 | 23,172.5 | -0.471 | 0.999983 | - |
| F4_j0_2089 | 1071 | 2088 | 1.9496 | 631,529,649 | 630,668,586.3 | 14,982.5 | 57.471 | 1.001365 | True |
| F2_a1_8209 | 4054 | 8209 | 2.0249 | 32,916,135,182 | 32,916,133,371.9 | 145,155.3 | 0.012 | 1.000000 | - |
| F5_j0_8209 | 4146 | 8208 | 1.9797 | 36,019,049,220 | 36,006,544,146.9 | 129,085.7 | 96.874 | 1.000347 | True |
| F3_a1_32803 | 16265 | 32803 | 2.0168 | 2,133,748,649,437 | 2,133,748,644,561.4 | 894,422.0 | 0.005 | 1.000000 | - |
| F6_j0_32803 | 16248 | 32802 | 2.0188 | 2,125,044,800,622 | 2,124,842,701,882.6 | 1,116,111.3 | 181.074 | 1.000095 | True |

All product sets are saturated (`|X.X|=p` if `0 in X`, otherwise `p-1=F_p^*`;
`K_x~2`), so sum-product supplies no compressed representation. The `j=0` CM
rows are the only ones with multiplicative excess (`z=9.6, 57.5, 96.9, 181.1`;
ratios up to `1.0186`), exactly matching the verified symmetry `zeta*X=X`; all
non-CM rows have `z` in `[-0.471,1.318]` and ratios `0.999983..1.000911`.
This structure is multiplicative only and leaves additive energy in Sec. 4.1 at
the random baseline.

---

## 5. Cost accounting, proved vs empirical, and stopping verdict

### 5.1 Cost accounting (diagnostic, excluded as preprocessing)

* Full orbit enumeration `X`: `n-1` sequential group additions; `O(n)` group
  operations (`O(n log p)` field ops with naive inversions), `O(n)` memory.
* Direct additive energy via pair sums: `O(m^2)=O(n^2)` time and memory
  (`m~n/2`); rejected for large p.
* NTT/FFT convolution: `O(p log p)` time and `O(p)` memory, with
  `p=Theta(n)` by Hasse for prime-order `E/F_p`; measured exact NTT times
  `1.648 s` (additive) and `1.640 s` (multiplicative) across all fixtures;
  total runtime `18.469 s` including `B=64/16/32/24` controls.
* Any algorithmic use of convolution/indexing would need to discover and
  exploit additive structure **without** full-orbit enumeration or an
  `O(p log p)` transform, i.e. a subcube-root additive-structure route; none
  is exhibited. The `O(p log p)` diagnostic is explicitly excluded from any
  solver/preprocessing budget, and no `O(n^(1/3))` or ECDLP claim is made.

### 5.2 Proved, empirical and open

**Proved (general prime-order setup).**
1. `X` is the set of all finite x-coordinates of `E(F_p)`, `|X|=(n-1)/2`,
   independent of `G`/target; no duplicate x-values; `x in X\{0}` iff
   `x^3+ax+b` is a nonzero square.
2. `2m^2-m <= E_+(X) <= m^3`, `E_+ >= m^4/|X+X| >= m^4/p`,
   `maxr >= m^2/|X+X| >= m^2/p`, `E_-=E_+`, and
   `|X+X|,|X-X| >= min(p,2m-1)`; if `n>=p+2` then `|X+X|=|X-X|=p`.
3. Fourier/Parseval identity `E_+=(1/p)(m^4+sum_{t!=0}|S_X(t)|^4)`.
4. Exact random baseline `E_rand(m,p)` formula and asymptotic
   `p^3 rho^4 + 2p^2 rho^2(1-rho)^2+O(p)`; AP no-wrap
   `E_AP=(2m^3+m)/3`, `maxr_AP=m`.
5. `j=0`, `p=1 mod 3`: `zeta*X=X` for a primitive cube root of unity.

**Empirical (finite 13-fixture set, exact integer arithmetic).**
6. `|X+X|=|X-X|=p` on all 13; `E_+/E_rand in [0.995071,1.000565]`, mean
   `0.999534`, no positive-tail excess vs 80 random controls per fixture;
   AP positive controls at `E_AP/E_rand=1.1409..1.3615`, `z_AP>=52.8`,
   `maxr=m`; sparse-density controls confirm sensitivity.
7. The isolated negative `z=-2.497` (`F6_j0_32803`) is a `-1.1e-6` relative
   deviation with upper-tail `1.000` and is consistent with multiple testing;
   no additive upper-tail anomaly exists.
8. `j=0` multiplicative CM excess `z=9.6..181.1` appears only in the
   multiplicative statistic, while additive energy remains random.

**Open / not claimed.**
9. A proof that `E_+(X)/E_rand -> 1` for every prime-order family (or a
   classification of exceptional curves/families) is not proved here; finite
   evidence cannot rule out rare structured families. The character-defined
   x-set `{x: chi(x^3+ax+b)=1}` would need uniform additive-quadruple
   estimates beyond this toy.
10. No algorithmic consequence is claimed: the diagnostic uses the full orbit
    and an `O(p log p)` convolution; `X` is public curve data and field addition
    is not the EC group law. No `O(n^(1/3))` / ECDLP breakthrough is claimed.

### 5.3 Stopping verdict

The pre-stated stopping rule — stop if additive energy/doubling is
random-scale (`~2m` doubling, no sublinear additive representation) — is
**triggered**: sumsets/difference sets are saturated at `p`, additive energy
tracks the random-subset baseline within `~0.5%` (and within `~2.5 sigma` of
matched random controls), max representation is random-scale, and no
compressed sumset or exploit exists. The additive-energy/sum-product direction
is abandoned as a solver lead. The `j=0` multiplicative CM symmetry is a
separate, already-understood automorphism effect, not an additive or scalar
attack surface.

## Audit note (`ORBIT_SUMPRODUCT_AUDIT.md`, negative/stop verdict stands finite scope)

Rerun183 non-timing lines identical (runtime38.7s vs stored18.5s); fixtures/orders/
Legendre sum/orbits/zero flags/zeta symmetries independently rechecked; bitsets
confirm |X+X|=|X-X|=p all13 and product saturation. Corrections:
1. Dense-regime "near-minimal energy/almost distinct pair sums/collision-free
   hash" impossible at density1/2; observed energy is random-baseline not near-
   minimal.
2. Sparse random sumset "almost all Fp" false: actual ~40% (423/1009,3304/8209,
   13123/32803), still far above AP sumsets.
3. Tail check uses64 RS controls not80; RP distributionally identical to RS valid
   invariance not distinct null; largest overall |z| is RP -2.811 not RS -2.497.
4. NTT times1.648/1.640 mismatch stored1.579/1.568; fixture rounding max4.093e-12
   while5.457e-12 includes later controls; xs.count O(n^2) not O(p); state n odd
   (n=2 breaks x-pair count). No O(n^(1/3))/ECDLP claim.
