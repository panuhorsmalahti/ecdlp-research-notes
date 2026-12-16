# Coordinate-orbit multiplicative energy in `F_p^*`: formalization, exact toys, controls and stopping verdict

Diagnostic code: `coord_mult_energy_toy.py`. Deterministic output:
`coord_mult_energy_output.txt` (base seed `20261216`, `B=99` random controls
per row, saved run internal runtime `91.076 s`, wall `91.17 s`). Existing
workspace files were read only; this note and the two `coord_mult_energy_*`
artifacts are the only created files. No `O(n^(1/3))` or ECDLP claim is made.

**Verdict.** On 8 prime-order curves with `p=379..32803` (2 deterministic small
curves and the 6 ratio-energy fixtures), for all 24 full-orbit set rows
`X,Y,U=X∪Y` in `F_p^*`:

- `E_*(A) * q / m^4` is between `1.000003` and `1.028419` (mean `1.002645`);
  the log-log fit of `E_*` vs `m^4/q` has slope `0.999304` (`R^2=0.999999`).
- Product support is **all of `F_p^*`** (`|A·A|=q`) on **24/24** rows, as is
  quotient support `|A/A|=q`; multiplicative doubling equals the full-support
  random baseline `q/m` exactly (observed minus control mean `0.00000` on every
  row). No low doubling appears.
- Unrestricted same-size random controls give huge `z(E_*)` (up to `+193.70`)
  only because dense-set energy variance is tiny. The actual relative effects
  are tiny (`-2.4e-4` to `+1.14e-2`, the latter at `p=379`). Exact structural
  symmetries explain this: `Y` is always invariant under `-1` (`μ_2`), and `X`
  on the `j=0` curves (`a=0`) is invariant under the cube roots of unity
  (`μ_3`). Symmetry-preserving controls reduce `X,Y` `z(E_*)` to
  `[-11.42,+5.59]` with relative deviations `[-5.45e-3,+6.91e-5]`.
  Component-matched union controls give `z(ratio)` in `[-3.69,+1.98]`.
- One genuine but modest diagnostic residue: on the generic `a!=0` curves the
  `Y`-set maximum product representation `maxrep/meanrep` is `1.24..1.35`,
  versus `1.02..1.17` for symmetry-preserving random controls. On the `a=0`
  (`j=0`) curves `Y` is not elevated relative to its controls. This tail does
  not produce low doubling, support loss, or material energy excess; `maxrep`
  stays `O(m)` (`0.67..0.84 m` for the generic `Y` rows, versus `m` for planted
  subgroups/intervals). No usable multiplicative subgroup/convolution/FFT
  structure was detected; the stopping rule triggers.

## 1. Formalization

Let `E/F_p: y^2=x^3+a x+b` be a nonsingular short Weierstrass curve over a prime
field with prime order `n=#E(F_p)`, `n!=p`, odd `n>3`, and generator `G`. Since
`n` is prime, `E(F_p)={<G>}`, `[k]G` runs over all points for `k in F_n`, and
`k -> [k]G` is an isomorphism. Put `q=p-1=|F_p^*|`. Define the coordinate-orbit
sets in the multiplicative group `F_p^*`:

```
X = { x([k]G) : 1 <= k <= n-1 } \ {0},
Y = { y([k]G) : 1 <= k <= n-1 },          U = X union Y.
```

Here `x,y` are the canonical residues in `{0,...,p-1}`, but all arithmetic on
`X,Y,U` below is **field multiplication in `F_p`**, not reduction modulo `n`.
Facts used in the script:

- `x(-P)=x(P)`, so the `n-1` points give `(n-1)/2` distinct x-values counting
  `x=0` once; `x=0` occurs iff `(0,y)` lies on `E` (two points, removed from
  `X`), giving `|X|=(n-1)/2 - 1_{x=0 on E}`. Every nonzero x-value occurs twice
  in the `k`-orbit (`k` and `n-k`).
- `y(-P)=-y(P)`, and `y=0` would be rational 2-torsion (absent since `n` is odd
  prime). Hence `0 notin Y` and `Y=-Y`. Distinct y-values can repeat across
  different points on a horizontal line, so `|Y| <= n-1` and `|Y| <= q`; the
  script reports exact sizes. On our `j=0` curves (`p=1 mod 3`, and `b` is a
  non-square so no point has `x=0`), `x^3=y^2-b` has either 0 or 3 rational
  roots for `y in Y`; every occurring y-value has multiplicity 3 and
  `|Y|=(n-1)/3` on `S1,F4,F5,F6`.
- `U=X union Y` is the combined coordinate set (not a multiset).

### Multiplicative energy, quotient energy, cross energy

For finite nonempty `A subset F_p^*`, define product and quotient representation
functions and energies:

```
r_A(t)   = #{(a,b) in A^2 : a*b = t},          t in F_p^*,
r_A^/(t) = #{(a,b) in A^2 : a/b = t},
E_*(A)   = #{(a,b,c,d) in A^4 : a*b = c*d}
         = sum_{t in F_p^*} r_A(t)^2
         = sum_{t in F_p^*} r_A^/(t)^2 = #{(a,b,c,d): a/b = c/d}.
```

The product/quotient equality is the coordinate permutation
`(a,b,c,d) -> (a,c,d,b)` (`ab=cd <=> a/c=d/b`). The script computes both
convolutions and asserts equality. Define also the cross energy for two sets
("combined pairs" `(x,y) in X×Y`):

```
r_{XY}(t)   = #{(x,y) in X×Y : x*y = t},
E_*(X,Y)    = #{(x1,y1,x2,y2) in X×Y×X×Y : x1*y1 = x2*y2}
            = sum_t r_{XY}(t)^2,
```

with the analogous quotient representation and equal energy. Product support is
`|A·A|=|{ab}|`, quotient support is `|A/A|`, `multiplicative doubling` is
`K(A)=|A·A|/|A|`, and `maxrep=max_t r_A(t)`. The script also records
`E_*^/(A)` and quotient support/max.

Basic exact inequalities and reference scales (`m=|A|`):

```
E_*(A) >= 2 m^2 - m                   (trivial diagonal families a=c,b=d and a=d,b=c)
E_*(A) >= m^4 / |A·A| >= m^4 / q      (Cauchy-Schwarz on sum_t r_A(t)=m^2)
E_*(A) >= m^4 / (m K(A)) = m^3 / K(A).
```

- Multiplicative subgroup `H <= F_p^*` of order `m | q`:
  `r_H(t)=m` on `H`, `0` outside, so `|H·H|=m`, `K=1`, `maxrep=m`,
  `E_*=m^3`, and `E_* q/m^4 = q/m` (the index).
- Geometric progression `A={g^0,...,g^{m-1}}` with `2m-1 <= q`:
  `|A·A|=2m-1`, `K=(2m-1)/m -> 2`, `maxrep=m`, and exact
  `E_*=(2m^3+m)/3`; `E_* q/m^4 -> 4/3` for `m=q/2`.
  In log coordinates this is an additive interval in `Z_q`.
- Uniform random `A` of size `m` in `F_p^*`: mean representation is `m^2/q`;
  when `m^2 >> q` (dense), `E_* = m^4/q +` lower-order fluctuations, so
  `E_* q/m^4 ~ 1`; when `m^2 << q` (sparse), collisions are rare and
  `E_* ~ 2m^2-m`. In terms of density `rho=m/q`, random dense
  `E_*/m^3 ~ rho`, while a subgroup has `E_*/m^3=1` and an interval has
  `E_*/m^3 ~ 2/3`.
- Character-sum identity: with `chi` running over multiplicative characters of
  `F_p^*` (including the trivial character),
  `E_*(A) = (1/q) sum_chi |sum_{a in A} chi(a)|^4`. Large energy is a large
  fourth moment / multiplicative-character bias (e.g. membership in a subgroup
  or coset produces huge Fourier mass); random-scale energy means the fourth
  moment is at its generic baseline.

### What small multiplicative energy or low doubling would allow

- **Low doubling `|A·A|` small.** Products of coordinate values would lie in a
  small explicit table. Multiplication/subset-product computations could be
  indexed by `A·A`; if `A` lay in or near a small multiplicative subgroup/coset
  of `F_p^*`, field discrete logs of coordinates would be cheap by
  Pohlig-Hellman/table lookup and cyclic convolution over the subgroup would be
  small. Cauchy-Schwarz forces `E_* >= m^3/K`, so low doubling also means strong
  product concentration and many multiplicative 4-cycles `a b = c d`.
- **Small energy (few multiplicative collisions).** The convolution
  `1_A * 1_A` in log coordinates would be flat/sparse in collision structure;
  conversely large energy gives many quadruples `a b = c d`, i.e. multiplicative
  relations among coordinates, concentrated `r_A(t)`, or big character sums.
  For dense sets, however, the Cauchy-Schwarz minimum at full support is
  `m^4/q`, and a random dense set already achieves `E_* q/m^4 ~ 1`. Thus
  "`E_*` is only as small as random" is generic and is *not* a vulnerability:
  useful structure would instead show up as a **support/doubling deficit**
  (`|A·A|` materially below `q`) or **energy excess/concentration** relative to
  same-size (and same-symmetry) random sets.
- In our orbit setting `|X|~q/2`, `|Y|~(1/3..2/3)q`, `|U|~(2/3..5/6)q`, so all
  sets are dense. The only way multiplicative structure could help a solver
  would be a systematic deviation from the generic full-support random scale
  (or a subgroup/interval-like concentration). The toys test this.

### Relation to multiplicative subgroup / DLP / FFT over `F_p^*`

Choose a primitive root `g` of `F_p^*` (`q=p-1`) and let
`log_g: F_p^* -> Z_q` be the full discrete-log table. Under this bijection an
exponent set `L=log_g(A) subset Z_q` replaces field multiplication by addition
modulo `q`:

```
r_A(g^e)   = (1_L * 1_L)(e)         (cyclic convolution in Z_q),
r_A^/(g^e) = (1_L * 1_{-L})(e)      (cyclic correlation).
```

Thus `E_*` is an additive energy in `Z_q` and can be computed by an FFT/NTT or
exact integer cyclic convolution of length `q`. The script builds the full log
table in `O(p)` time/space and computes the convolution **exactly** by
Kronecker substitution (integer big-integer squaring/multiplication with base
`2^(8*sb)`, `sb=ceil(bit_length(q)/8)`; every linear-convolution coefficient is
`< q <` base so no carries occur). This is an `O(p)` + `O(q log q)`-type
diagnostic over the whole field, not a solver primitive: finding `log_g` of an
arbitrary coordinate is the field DLP (separate from the curve ECDLP), and here
the full orbit and full-table indexing are exhaustive. If the coordinate sets
had small multiplicative energy/doubling or lived in a small subgroup, this
same log/FFT view would expose a compressed representation; empirically it does
not.

### Distinction from ratio energy `H` (`RATIO_ENERGY_OPTION.md`, Log Sec. 233)

These are different objects with different moduli and labels:

| object | ratio energy `H` | coordinate multiplicative energy `E_*` |
|---|---|---|
| domain | labelled scalars `k in F_n^*` | unlabelled sets `X,Y,U subset F_p^*` |
| arithmetic | canonical integer lift `tilde x_k in [0,p-1]` reduced mod `n` (`X_k=tilde x_k mod n` in `F_n`) | field residues `x,y in F_p^*`, multiplication mod `p` |
| relation | `b_s=#{k in D: k == s X_k (mod n)}`, `H=sum_s b_s^2`; counts `k X_l == l X_k (mod n)` | `r_A(t)=#{(a,b):ab=t}`, `E_* =sum_t r_A(t)^2`; counts `ab=cd` in `F_p` |
| geometry | scalar-coordinate points `(k,X_k)` collinear with origin in mixed modulus `Z_n` | product-table collisions in cyclic group `F_p^*` |
| generator change | `G'=[u]G` permutes slope buckets `b'_s=b_{us}`; sorted buckets, `H`, max, top-`M` invariant | `G'=[u]G` literally permutes the same full orbit points, so sets `X,Y,U` and all `E_*` statistics are identical |
| empirical scale | `H/n` near `2` across 28 curves (`1.8768..2.0254`) | `E_* q/m^4` near `1` (`1.000003..1.028419`), support full |

`H` depends on the scalar labelling `k` and the non-homomorphic reduction
`F_p -> F_n`; `E_*` has no scalar labels, no `mod n`, and cannot by itself
relate coordinates to scalars. Small `H` does not imply small or large `E_*`,
and vice versa. In particular `E_*` being random-scale is not evidence about
the ratio-energy conjecture, and `E_*` being small/large would not directly give
a slope-coverage bound for `H`.

## 2. Exact toys, curves, controls and cost accounting

Curves (all verified at runtime: `p,n` prime, `n!=p`, nonsingular, `G` on curve,
exact `#E(F_p)=n` via quadratic-character sum, `[n]G=O`, per-point curve
membership, orbit closure). `b` for `F1..F6` is uniquely inferred as
`b=y_G^2-x_G^3-a x_G mod p` and matches the ratio-energy fixtures
`[6,38,1,7,7,7]`.

| lbl | p | n | rel | a | b | G | q | m_X | m_Y | m_U | X∩Y |
|---|---:|---:|---|---:|---:|---|---:|---:|---:|---:|---:|
| S1 | 379 | 409 | p<n | 0 | 2 | (5,49) | 378 | 204 | 136 | 256 | 84 |
| S2 | 433 | 401 | p>n | 1 | 25 | (0,428) | 432 | 199 | 268 | 341 | 126 |
| F1 | 2089 | 2153 | p<n | 1 | 6 | (2088,2087) | 2088 | 1075 | 1416 | 1756 | 735 |
| F2 | 8209 | 8111 | p>n | 1 | 38 | (8208,8203) | 8208 | 4054 | 5494 | 6842 | 2706 |
| F3 | 32803 | 32533 | p>n | 1 | 1 | (32799,26739) | 32802 | 16265 | 21860 | 27312 | 10813 |
| F4 | 2089 | 2143 | p<n | 0 | 7 | (2088,1779) | 2088 | 1071 | 714 | 1433 | 352 |
| F5 | 8209 | 8293 | p<n | 0 | 7 | (8208,5341) | 8208 | 4146 | 2764 | 5504 | 1406 |
| F6 | 32803 | 32497 | p>n | 0 | 7 | (32802,22454) | 32802 | 16248 | 10832 | 21669 | 5411 |

`x=0` points occur (2 points -> one removed x-value) on `S2,F1,F2,F3`; hence
`m_X=(n-1)/2-1` there, and `(n-1)/2` on `S1,F4,F5,F6`. `S1,F4,F5,F6` are the
`j=0` curves (`a=0`, `p≡1 mod 3`, `n≡1 mod 3`), with `m_Y=(n-1)/3`.

Methods/controls:

1. **Exact orbit/log/convolution.** Orbit `O(n)` point additions; exact order
   count `O(p)`; primitive-root search and full log table `O(p)`; exact cyclic
   convolution via Kronecker substitution for product and quotient reps
   (`r_A(t)` and `r_A^/(t)`); assertions `sum r = m^2`, `E_prod=E_quot`,
   `E >= 2m^2-m`, `E q >= m^4`. Direct `O(m^2)` pair-product/quotient counting
   cross-checks full representation-count distributions for every set with
   `m<=1200`: all `S1,S2` sets, `F1 X`, `F4 X,Y` pass exactly. (Larger sets use
   the exact convolution path, not a floating FFT; no approximation.)
2. **Unrestricted random same-size controls** in `F_p^*`: `B=99` uniform
   `m`-subsets (drawn as uniform exponent subsets of `Z_q`), independent per row
   with deterministic seeds `20261216 + 1000*ci + 137*si + 17`.
3. **Exact stabilizer and symmetry-preserving controls.** For each set the
   script finds the exact multiplicative stabilizer order
   `d_A=max{d|q : mu_d A=A}` by testing all divisor shifts. It finds `d_Y=2`
   on every curve (`Y=-Y`), `d_X=3` on the `j=0` curves (`S1,F4,F5,F6`, from
   the automorphism `(x,y)->(ζx,y)` with `ζ^3=1` when `p≡1 mod 3`), and
   `d_X=1` on the generic `a!=0` curves; `d_U=1` on every curve. When `d>1`,
   `B=99` uniform same-size `mu_d`-invariant random controls are generated.
4. **Component-matched union controls for `U`**: `B=99` pairs of independent
   random `X'` (`mu_{d_X}`-invariant size `m_X`) and `Y'`
   (`mu_{d_Y}`-invariant size `m_Y`), `U'=X'∪Y'`; because `|U'|` fluctuates the
   control compares the normalized ratio `E_*(U') q/|U'|^4` and
   `maxrep(U') q/|U'|^2`.
5. **Cross-energy controls** for `(X,Y)`: `B=99` independent uniform random sets
   of sizes `m_X,m_Y`.
6. **Planted positive controls** in `F_2089^*` and `F_8209^*`: multiplicative
   subgroups of sizes `1044,522,261` (indices `2,4,8`) and
   `4104,1026` (indices `2,8`), plus geometric progressions
   `{g^0,...,g^{m-1}}` for `m in {100,1044}` and `{100,4104}`.
7. **Generator changes** `G'=[u]G`, `u=2,3,5`: direct orbit recomputation on
   all curves plus half-orbit prefix checks.

**Cost (diagnostic only, excluded as solver preprocessing).** Per curve: orbit
`O(n)` group additions + exact order `O(p)` + log table `O(p)` + exact
convolution `O(q log q)`-type integer work (CPython big-int multiply) per
metric/control trial. With `B=99` controls the saved script runs in
`91.076 s` internal (`91.17 s` wall), deterministic except the timing line,
using `O(p+q)` memory. This traverses the entire orbit and full `F_p^*` log
table; it is explicitly **not** solver preprocessing and gives no advantage
over generic search.

## 3. Results

### 3.1 Exact full-orbit metrics

All energies are exact integers. `E_* q/m^4` is normalized by the random dense
scale; `rel_adj` is the relative energy difference from the appropriate
symmetry/component control; `z_unres` is versus the unrestricted same-size
control; `z_adj` is the stabilizer-preserving control for `X,Y` and the
component-matched normalized-ratio control for `U`. Quotient supports equal
`q=p-1` and quotient `maxrep` equals `m` (at `t=1`, the `m` diagonal pairs
`a/a`) on every row; quotient energies equal product energies exactly.

| lbl | set | stab | m | E_* | E_* q/m^4 | E_*/m^3 | dbl | maxrep | max/mean | z_unres | z_adj | rel_adj |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| S1 | X | 3 | 204 | 4,624,506 | 1.009338 | 0.54472 | 1.8529 | 132 | 1.199 | +19.49 | -1.72 | -2.30e-03 |
| S1 | Y | 2 | 136 | 930,752 | 1.028419 | 0.37001 | 2.7794 | 72 | 1.471 | +10.26 | -1.47 | -5.45e-03 |
| S1 | U | 1 | 256 | 11,386,346 | 1.002112 | 0.67868 | 1.4766 | 196 | 1.130 | +11.67 | +1.98 | +6.55e-04 |
| S2 | X | 1 | 199 | 3,652,515 | 1.006152 | 0.46348 | 2.1709 | 110 | 1.200 | -0.44 | -0.44 | -2.40e-04 |
| S2 | Y | 2 | 268 | 11,983,744 | 1.003546 | 0.62257 | 1.6119 | 224 | 1.347 | +17.55 | +0.21 | +6.91e-05 |
| S2 | U | 1 | 341 | 31,310,427 | 1.000357 | 0.78963 | 1.2669 | 288 | 1.070 | +1.21 | -0.11 | -7.41e-06 |
| F1 | X | 1 | 1075 | 640,127,701 | 1.000837 | 0.51528 | 1.9423 | 597 | 1.079 | -0.62 | -0.62 | -1.65e-05 |
| F1 | Y | 2 | 1416 | 1,926,299,008 | 1.000463 | 0.67848 | 1.4746 | 1192 | 1.241 | +37.09 | +1.47 | +2.84e-05 |
| F1 | U | 1 | 1756 | 4,553,930,192 | 1.000043 | 0.84103 | 1.1891 | 1546 | 1.047 | +9.22 | +1.29 | +5.05e-06 |
| F2 | X | 1 | 4054 | 32,916,135,182 | 1.000256 | 0.49403 | 2.0247 | 2108 | 1.053 | -0.03 | -0.03 | -9.67e-08 |
| F2 | Y | 2 | 5494 | 111,012,585,000 | 1.000127 | 0.66943 | 1.4940 | 4624 | 1.257 | +76.19 | +2.68 | +7.40e-06 |
| F2 | U | 1 | 6842 | 266,993,068,620 | 1.000012 | 0.83359 | 1.1996 | 5970 | 1.047 | +10.43 | +0.23 | +1.32e-07 |
| F3 | X | 1 | 16265 | 2,133,748,649,437 | 1.000063 | 0.49589 | 2.0167 | 8269 | 1.025 | -0.36 | -0.36 | -1.94e-07 |
| F3 | Y | 2 | 21860 | 6,961,686,028,912 | 1.000033 | 0.66644 | 1.5005 | 18262 | 1.254 | +139.94 | +5.59 | +1.94e-06 |
| F3 | U | 1 | 27312 | 16,963,480,976,212 | 1.000003 | 0.83263 | 1.2010 | 23730 | 1.043 | +28.13 | +0.91 | +6.69e-08 |
| F4 | X | 3 | 1071 | 631,529,649 | 1.002228 | 0.51407 | 1.9496 | 612 | 1.114 | +50.33 | -2.43 | -3.53e-04 |
| F4 | Y | 2 | 714 | 125,252,712 | 1.006294 | 0.34411 | 2.9244 | 296 | 1.212 | +29.16 | -2.55 | -8.26e-04 |
| F4 | U | 1 | 1433 | 2,020,086,121 | 1.000266 | 0.68649 | 1.4571 | 1034 | 1.051 | +10.49 | -2.08 | -6.37e-05 |
| F5 | X | 3 | 4146 | 36,019,049,220 | 1.000581 | 0.50541 | 1.9797 | 2223 | 1.061 | +103.75 | -6.15 | -1.23e-04 |
| F5 | Y | 2 | 2764 | 7,122,425,712 | 1.001643 | 0.33730 | 2.9696 | 1048 | 1.126 | +51.09 | -6.02 | -2.42e-04 |
| F5 | U | 1 | 5504 | 111,818,213,646 | 1.000083 | 0.67062 | 1.4913 | 3817 | 1.034 | +27.49 | -1.94 | -6.94e-06 |
| F6 | X | 3 | 16248 | 2,125,044,800,622 | 1.000158 | 0.49541 | 2.0188 | 8313 | 1.033 | +193.70 | -11.42 | -3.13e-05 |
| F6 | Y | 2 | 10832 | 419,879,709,536 | 1.000439 | 0.33037 | 3.0282 | 3838 | 1.073 | +104.70 | -9.72 | -6.21e-05 |
| F6 | U | 1 | 21669 | 6,721,484,891,615 | 1.000023 | 0.66062 | 1.5138 | 14594 | 1.020 | +53.95 | -3.69 | -1.67e-06 |

All `|A·A|=|A/A|=q`; `dbl=|A·A|/m=q/m` exactly, matching the control support
mean on every row (control support also always `q`). `E_*/m^3` tracks the
density `m/q` as expected for random dense sets (roughly `0.5` for `X`,
`0.33` or `0.67` for `Y`, `0.66..0.84` for `U`; small-`q` values have finite-size
drift). Scaling fits over all 24 rows:

```
log E_* vs log(m^4/q) : slope = 0.999304, intercept = 0.018265, R^2 = 0.99999914
X-only log E_* vs log m: slope = 2.995618, R^2 = 0.99992362   (dense m~q/2 expects ~3)
E_* q/m^4: min=1.000003, mean=1.002645, max=1.028419, max|ratio-1|=0.028419 (at S1)
```

### 3.2 Symmetries, unrestricted vs symmetry-matched controls, and `U`

Unrestricted same-size controls are a poor null for `Y` (`-1`-symmetric) and for
`X` on `j=0` curves (`mu_3`-symmetric): their `z(E_*)` ranges `[-0.621,+193.702]`
with only `5/24` rows having `|z|<=3`. Yet the effect sizes are tiny for large
`q`: `E_*/ctrl_mean - 1` ranges `[-2.404e-4,+1.141e-2]`, with the largest
`+1.14%` at `S1` (`p=379`) and `~1e-5..1e-4` at `p=32803`. The reason is
structural: exactly `12/24` rows have nontrivial stabilizer (`Y` always `mu_2`;
`X` on `S1,F4,F5,F6` has `mu_3`; `U` always trivial). The `mu_2`/`mu_3`
constraints change lower-order `O(m^2)`/`O(1/m)` terms; for dense random sets the
energy standard deviation is so small (`~1e-7` relative at `q~32802`) that these
small shifts look like hundreds of sigmas.

Symmetry-preserving controls (same size, invariant under the exact stabilizer
`mu_d`; `d=1` rows reuse the unrestricted control) give for the 16 `X,Y` rows:

```
z(E_*) range [-11.416, +5.594], |z|<=3 on 11/16
rel(E/ctrl-1) range [-5.453e-03, +6.907e-05]
```

The remaining high-`z` cases all have tiny relative size (`<=1.2e-4`): e.g.
`F6 X` `-3.13e-5` (`z=-11.4`), `F6 Y` `-6.21e-5` (`z=-9.7`), `F5 X` `-1.23e-4`
(`z=-6.1`), while `F3 Y` is `+1.94e-6` (`z=+5.6`). No energy excess of practical
size remains; observed energies are as often below as above symmetric controls.

For `U` (`d_U=1`), the unrestricted control still gives all positive `z`
(`+1.21` to `+54`), with relative shifts `+4.96e-7` to `+9.14e-4`. The
component-matched union control (random `mu_{d_X}`-invariant `X'` of size `m_X`
and independent `mu_2`-invariant `Y'` of size `m_Y`, `U'=X'∪Y'`) compared on the
size-normalized ratio `E_* q/m^4` gives:

```
z(ratio) in [-3.694, +1.976]; rel(obs/ctrl-1) in [-6.365e-5, +6.548e-4]
control union size mean within ~1-5 of actual m_U on every curve
```

Thus the tiny `U` excess over unrestricted random sets is consistent with `U`
being a union of a `mu_2`-structured `Y` and (on `j=0` curves) a `mu_3`-structured
`X`.

### 3.3 Max product representation: a modest `Y` tail on generic curves

`Y` on the four generic `a!=0` curves has an elevated max product
representation relative to symmetry-preserving random controls:

| curve | a | Y maxrep/mean | sym-control maxrep/mean | sym-control z(maxrep) |
|---|---:|---:|---:|---:|
| S2 | 1 | 1.347 | 1.167 | +7.03 |
| F1 | 1 | 1.241 | 1.068 | +25.25 |
| F2 | 1 | 1.257 | 1.040 | +62.88 |
| F3 | 1 | 1.254 | 1.022 | +156.35 |
| S1 | 0 | 1.471 | 1.501 | -0.38 |
| F4 | 0 | 1.212 | 1.274 | -1.86 |
| F5 | 0 | 1.126 | 1.157 | -2.27 |
| F6 | 0 | 1.073 | 1.089 | -2.04 |

For example `F3 Y` (`m=21860`, mean rep `14568`) attains `r_Y(t)=18262` at
`t=±870` (and `t=±1,±b` are near mean `14502`); `F2 Y` attains `4624` vs mean
`3677`; `F1 Y` attains `1192` vs mean `960`. The top values come in `±t` pairs
as forced by `Y=-Y`. `X` shows no positive maxrep anomaly under symmetry
controls (`z` from `-4.88` to `-1.25`), and `U` inherits the generic-`Y` tail
through its component (`U` component-control `maxrep*q/m_U^2` `z` up to `+73.99`
on `F1,F2,F3`, but observed `max/mean` only `1.043..1.047`). Still, this is not
subgroup/interval concentration: `maxrep` remains below `m` (`~0.67..0.84 m` for
generic `Y`), `|A·A|=q`, `E_* q/m^4` is within `~1e-5` of the control on large
curves, and the planted controls (`maxrep=m`, support `m` or `2m-1`, energy up
to `m^3`) are far more extreme. This tail is a real diagnostic residual worth a
separate note, not usable structure.

### 3.4 Cross energy `E_*(X,Y)`

Cross-energy results (all support `|XY|=|X/Y|=q`; ratio
`E_*(X,Y) q/(m_X m_Y)^2` expected `~1` for independent random sets):

| lbl | m_X | m_Y | E_*(X,Y) | ratio | maxrep | ctrl mean | z(E) | ctrl max | z(max) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| S1 | 204 | 136 | 2,046,780 | 1.005136 | 87 | 2,044,551.6 | +3.63 | 86.88 | +0.08 |
| S2 | 199 | 268 | 6,594,612 | 1.001607 | 135 | 6,594,957.2 | -0.45 | 138.48 | -1.97 |
| F1 | 1075 | 1416 | 1,109,995,312 | 1.000249 | 766 | 1,109,956,801.8 | +5.48 | 765.98 | +0.01 |
| F2 | 4054 | 5494 | 60,441,270,928 | 1.000060 | 2788 | 60,441,357,451.3 | -1.31 | 2794.32 | -1.00 |
| F3 | 16265 | 21860 | 3,854,028,754,248 | 1.000016 | 11013 | 3,854,027,947,327.8 | +1.62 | 11015.71 | -0.23 |
| F4 | 1071 | 714 | 280,306,458 | 1.000894 | 394 | 280,301,463.1 | +0.62 | 404.17 | -2.74 |
| F5 | 4146 | 2764 | 16,002,892,776 | 1.000233 | 1468 | 16,002,935,944.8 | -0.72 | 1477.94 | -1.43 |
| F6 | 16248 | 10832 | 944,375,089,440 | 1.000064 | 5527 | 944,374,290,058.0 | +1.60 | 5540.51 | -1.18 |

Cross energy is random-scale on all curves (largest ratio deviation `0.51%` at
`S1`, `|z|<=5.5`; exact direct cross-count check passes on `S1,S2`).

### 3.5 Planted positive controls (detection works)

All exact identities were asserted by the script:

| planted set | q | m | E_* exact | support | doubling | maxrep | E_* q/m^4 | random control mean E (sd) | z(E) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| subgroup F_2089, index 2 | 2088 | 1044 | 1,137,893,184 = m^3 | 1044 | 1.000 | 1044 | 2.000 | 569,490,938 (17,715) | +32,087 |
| subgroup F_2089, index 4 | 2088 | 522 | 142,236,648 = m^3 | 522 | 1.000 | 522 | 4.000 | 35,866,538 (8,855) | +12,012 |
| subgroup F_2089, index 8 | 2088 | 261 | 17,779,581 = m^3 | 261 | 1.000 | 261 | 8.000 | 2,326,156 (3,280) | +4,711 |
| subgroup F_8209, index 2 | 8208 | 4104 | 69,122,916,864 = m^3 | 4104 | 1.000 | 4104 | 2.000 | 34,569,878,234 (125,277) | +275,814 |
| subgroup F_8209, index 8 | 8208 | 1026 | 1,080,045,576 = m^3 | 1026 | 1.000 | 1026 | 8.000 | 136,621,491 (24,820) | +38,011 |
| geom. prog. F_2089 m=100 | 2088 | 100 | 666,700 = (2m^3+m)/3 | 199 | 1.990 | 100 | 13.921 | 65,984 (551) | +1,091 |
| geom. prog. F_2089 m=1044 | 2088 | 1044 | 758,595,804 = (2m^3+m)/3 | 2087 | 1.999 | 1044 | 1.333 | 569,494,039 (16,023) | +11,802 |
| geom. prog. F_8209 m=100 | 8208 | 100 | 666,700 | 199 | 1.990 | 100 | 54.723 | 31,604 (288) | +2,208 |
| geom. prog. F_8209 m=4104 | 8208 | 4104 | 46,081,945,944 | 8207 | 2.000 | 4104 | 1.333 | 34,569,897,076 (119,262) | +96,528 |

The sparse geometric progressions (`m=100`) have doubling `1.99` versus control
support `~1922` (`q=2088`) / `~3804` (`q=8208`), i.e. control doubling `~19`/`~38`;
the dense controls have support `q` and doubling `~2` but their energy is
`~m^4/q` (ratio `~1.000`) and maxrep `~mean`, far from `m^3` and `m`. Thus the
diagnostic clearly separates low doubling/subgroup/interval structure from the
observed orbit rows.

### 3.6 Generator changes `G'=[u]G` and half-orbit nonlinearity

Direct recomputation for `u=2,3,5` on all 8 curves verifies that the full-orbit
sets `X,Y,U` are **literally identical** (not merely permuted in statistics) and
all energies/support/maxrep are identical:

```
x(G), x(2G), x(3G), x(5G):
S1 [5,157,144,312]; S2 [0,13,403,125]; F1 [2088,3,2,95]; F2 [8208,7299,3032,4442];
F3 [32799,6731,3450,24548]; F4 [2088,1308,1791,962]; F5 [8208,5133,2773,1290];
F6 [32802,28705,30916,28361]
```

Changing `G` permutes nonzero orbit points via `k -> uk mod n`, but `x(G)` and
`y(G')` vary nonlinearly and full-orbit coordinate sets do not depend on `u`.
This is stronger than ratio energy `H`, where generator change linearly permutes
slope buckets `b'_s=b_{us}` (still leaving `H` invariant).

A half-orbit x-prefix `{x([k][u]G):1<=k<=(n-1)/2}` minus `{0}` also equals `X`
for every `u`: `uk != -ul (mod n)` for `1<=k,l<=(n-1)/2` since `u` is invertible
and `k+l<n`, so it picks one point from every `+/-` pair. The **y-prefix**
(one sign from each `+/-` pair) is truly generator-dependent and can vary:

```
lbl   u=1 (size/E/dbl/max)            u=2                           u=3                           u=5
S2    162 / 1,613,742 / 2.667 / 83    159 / 1,497,821 / 2.717 / 84 158 / 1,462,978 / 2.734 / 80 159 / 1,497,369 / 2.717 / 76
F1    847 / 247,021,761 / 2.465 /396  846 / 245,820,230 / 2.468/396 844 / 243,551,968 / 2.474/399 845 / 244,675,947 / 2.471/394
F3    12934 / 853,287,101,358 / 2.536 / 5489
      12958 / 859,637,063,102 / 2.531 / 5645
      12923 / 850,388,995,413 / 2.538 / 5504
      12908 / 846,447,970,544 / 2.541 / 5527
```

(On the `j=0` curves the y-prefix size is constant and energy changes only at
`~1e-6` relative; full table in the output.) These are suborbit/truncation
effects, not effects on the full-orbit `X,Y,U` statistics.

## 4. Stopping rule, scope and limitations

Per the task's stopping rule: **stop if the orbit rows are random-scale / show no
usable structure**. The measured facts triggering the stop are:

1. **No low multiplicative doubling / no support deficit:** `|A·A|=|A/A|=q` and
   doubling `=q/m` on all 24 full-orbit rows, identical to full-support random
   controls; planted subgroups (`K=1`) and intervals (`K~2` with support `2m-1`
   and elevated `maxrep=m`) are sharply detected by contrast.
2. **No material multiplicative energy excess:** `E_* q/m^4` is `1.000003..1.028419`
   (only `+2.8%` at the smallest curve `p=379`; `1.000..1.0016` on the largest
   curves), log-log slope `0.9993` vs `m^4/q`. Exact stabilizers `mu_2` on `Y`
   and `mu_3` on `j=0` `X` explain the large unrestricted-control `z` values;
   symmetry- and component-matched controls leave tiny relative deviations
   (`<=1.2e-4` on large curves, `<=0.55%` on the smallest). The `Y` maxrep tail
   on generic `a!=0` curves is recorded, but remains `O(m)` with full support and
   random-scale energy, far from a subgroup/interval collapse.
3. **No usable convolution/FFT or character-sum structure** was found at the
   coordinate-set level. The exhaustive orbit + full `F_p^*` log table + cyclic
   convolution is diagnostic preprocessing only and excluded as a solver step.

Limitations: finite empirical test over 8 small prime-order curves
(`p<=32803`), set (not multiset, not sparse/partial suborbit) energies, and
coordinate fields `F_p` only. No asymptotic theorem about random behaviour is
proved here, and the generic-`Y` maxrep tail is a finite diagnostic observation
that may merit separate theoretical study. No `O(n^(1/3))` algorithm or ECDLP
improvement is claimed.

## Audit note (`COORD_MULT_ENERGY_AUDIT.md`, negative/stop stands)

Rerun371 lines identical mod runtime70.1s vs91.1; formalization/quotient/product
identities/subgroup/geometric/character/log indexing/Kronecker exactness verified;
Y=-Y μ2 all, X μ3 invariant S1/F4/F5/F6; 24 rows supportq/doubling q/m/E_*q/m^4
range1.000003..1.028419 mean1.002645 slope.999304 R2.9999991; controls/planted/
generator match. Corrections:
- High-z <=1.2e-4 false: omitted F5 Y z-6.021 rel-2.415e-4; all |z|>3 rows
  |rel|<=2.5e-4.
- Generic-Y maxrep~0.835-0.842m not0.67-0.84m.
- Union-control mean sizes differ actual m_U up to46.1(S1 266.16 vs256) not1-5;
  normalized comparison still mitigates.
- j0 y-prefix energy spread5e-6..4.5e-3 relative not~1e-6.
- Cross controls unrestricted not symmetry-preserving; matched checks reduce S1/F1
  cross z+3.63/+5.48 to+1.17/+2.72.
- Minor F3 b1 ±1=±b; CPython bigint Kronecker not formally O(qlogq); seed
  si=100ci+{0,1,2}; dense rel sd2e-8..6.4e-6; summary zE_sym U reuses unrestricted
  z. Negative stands. No O(n^(1/3))/ECDLP claim.
