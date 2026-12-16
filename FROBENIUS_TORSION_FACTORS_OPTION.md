# Individual Frobenius-orbit factors of division polynomials as rational maps: toy diagnostic, controls and stopping verdict

Diagnostic code: `frobenius_torsion_factors.py` · deterministic output:
`frobenius_torsion_factors_output.txt` (seed `20261216`, internal runtime
`82.533 s`, wall `82.734 s`, both `< 2 min`). This note, the script and the
output file are the only created workspace files; existing files were read only
and not modified.

**Status / verdict.** This is the narrow untested variant of Sec.234 /
`FRESH_20_RESEARCH_IDEAS_20261216.md` Idea 2, following the whole-`psi_m`
study and audit in `TORSION_DIVISOR_MAPS_OPTION.md` /
`TORSION_DIVISOR_MAPS_AUDIT.md`. On `T101,T211,T1009`
(`p=101,211,1009`, `n=107,227,1013`) and small controls
`E11_13,E17_11,E23_31`, all irreducible factors `h(x)` of `f_3,...,f_7`
over `F_p` (83 factors in total, 166 individual factor maps `h(x)` and
`y h'(x)/h(x)`, plus all 128 pair products and 256 oriented pair quotients;
598 actual map rows in total) were evaluated on the full known-label orbit
`Omega={1,...,n-1}`. Every row is random-scale: primary `C/n` lies in
`[0.617,1.346]`, `C/(nD)` in `[0.0179,0.3364]` (decaying like `~1/D`),
residual-image fraction `H/N` in `[0.547,0.726]` (near `1-e^{-1}=0.632`),
max bucket `3..8`, `avgR` in `[0.79,1.41]` on primary curves (random
expectation `(n-2)/p ~ 1.00-1.07`), and saturation fraction
`sat_frac=avgR/(2D)` in `[0.0103,0.1778]` primary (`O(1/D)`, largest at the
smallest degrees, never approaching the saturation regime `Theta(1)`).
No small factor (including the `E17_11` linear twist factors `x-14,x-16`,
`D=2`) gives structure: the worst nominal factor rows are non-replicated
small-degree fluctuations and none survives same-degree controls,
permutation/random-residual checks, or per-fixture Bonferroni. All exact
branch identities pass on all 598 actual rows and 296 control identity rows
(148 control specs), including 17 actual rows with `D>2n` on the small
controls. **The stopping rule is triggered: abandon the individual
Frobenius-orbit/irreducible-factor variant as a residual collision-energy
candidate.** No `O(n^{1/3})`, subpower, or ordinary prime-field ECDLP claim is
made.

## 1. Formalization: irreducible factors, Galois-orbit divisors and maps

### 1.1 Factorization of `f_m(x)` over `F_p`

Let `E/F_p: y^2=E(x)=x^3+ax+b`, `p>3`, let `G in E(F_p)` have prime order
`n != p` with `E(F_p)=<G>` (all six fixtures have prime `n`, odd, smooth good
reduction), and write `P_k=[k]G`, `k in Z/n`, `O=P_0`. For `m<=7<n` and
`p>m`, `psi_m=f_m(x)` for odd `m` and `psi_m=y f_m(x)` for even `m`, with
`f_m in F_p[x]` of degree

```
deg f_m = (m^2-1)/2   (m odd),      deg f_m = (m^2-4)/2   (m even),
f_2 = 2.
```

`f_m` is squarefree; its roots are the x-coordinates of the nonzero
`m`-torsion points, excluding the three 2-torsion points when `m` is even
(those are supplied by the separate factor `y` of `psi_m`, not by `f_m`; the
2-torsion divisor is therefore already represented by the whole baseline
`psi_2=y`). Factor

```
f_m(x) = lc_m * prod_{i=1}^{r_m} h_i(x),    h_i in F_p[x] monic irreducible,
d_i = deg h_i,    sum_i d_i = deg f_m.
```

Each `h_i` is one Frobenius orbit of x-roots: for a root `alpha` in
`K=F_{p^{d_i}}`, the orbit `{alpha,alpha^p,...,alpha^{p^{d_i-1}}}` has size
`d_i`, and the two geometric points `T=(alpha,±y)` lie in `E[m]` (nonzero
for odd `m`, non-2-torsion for even `m`). Since `E(F_p)` is cyclic of prime
order `n` and `m<n`, `E(F_p)∩E[m]={O}`: there is no nonzero rational
`m`-torsion, so no root of any `h_i` is an x-coordinate of a point of
`Omega={P_1,...,P_{n-1}}`. Also `gcd(h_i,E)=1` (2-torsion x-roots are not
roots of `f_m`), and `h_i(x(P_k)) != 0` for every `k in Omega`.

The script computes the orbit type using the quadratic character of `E(alpha)`
in `K=F_p[x]/(h_i)`, namely `E(x)^{(p^{d_i}-1)/2} mod h_i`:

* **split type (`S`):** the result is `1` (`E(alpha)` is a square in `K`);
  both `(alpha,+y)` and `(alpha,-y)` are `K`-rational, giving two point
  orbits of size `d_i` each (orbit pattern `d_i+d_i`).
* **twist type (`T`):** the result is `-1` (`E(alpha)` is a nonsquare in
  `K`); `y` lies in `F_{p^{2d_i}}`, Frobenius^{d_i} swaps the signs, and the
  two points form one point orbit of size `2d_i` (orbit pattern `2d_i`).

In both cases the divisor cut out by `h_i(x)` on `E` consists of the same
`2d_i` geometric points (counted with multiplicity 1), all outside
`E(F_p)`. Note that the x-degree `d_i` and the pole degree `D_i` below differ
by a factor 2; the earlier shorthand "pole degree `deg h`" means `d_i` in
x-degree/field-degree units, while all rational-map and residual diagnostics
use the exact pole degree on `E`, `D_i=2d_i`.

### 1.2 Rational maps constructed

In the exact function field `F_p(E)` represented as
`(A(x)+yB(x))/C(x)` modulo `y^2=E(x)`:

| map | definition | exact pole degree `D` | zeros/poles on `Omega` |
|---|---|---:|---|
| `h_i(x(P))` | `(h_i(x), 0, 1)` | `2d_i` | no zeros, no finite poles; only pole at `O`, order `2d_i` |
| `L_i(P)=y h_i'(x)/h_i(x)` | `(0, h_i'(x), h_i(x))` | `2d_i+1` | denominator nonzero on `Omega`; finite poles at `2d_i` torsion points over roots of `h_i` plus simple pole at `O`; finite zeros allowed where `h_i'(x(P_k))=0` |
| `h_i h_j` | `(h_i h_j, 0, 1)` | `2(d_i+d_j)` | only pole at `O`, order `2(d_i+d_j)`; no zeros on `Omega` |
| `h_i/h_j` | `(h_i, 0, h_j)` reduced | `2 max(d_i,d_j)` | zeros at `h_i`-roots, poles at `h_j`-roots (`2d_j` points) and at `O` of order `2(d_i-d_j)` if `d_i>d_j`; denominator nonzero on `Omega`; no zeros on `Omega` |

The `L_i` function is the x-polynomial logarithmic derivative
`y d/dx log h_i(x)` (not `y d/dx log psi_m` when `m` is even, since `psi_m`
then carries the extra factor `y`; the even-`m` convention matches the audited
`logder_m` in the prior study). Under `P -> -P`, `h_i(x(P))` is even and
`L_i(P)` is odd. For `m` even, `h_i` divides `f_m`, so the omitted 2-torsion
factor `y` is not part of any `h_i`; `psi_2` is kept as a whole baseline row.

**Divisor and pole degree.** For `h_i(x(P))` the zeros are the `2d_i` points
`T` with `x(T)` a root of `h_i`, all simple, and algebraic degree `2d_i`
over `F_p` counted on `E`; the only pole is at `O` of order `2d_i`, matching
`rational_degree((h_i,0,1))=2d_i`. For `L_i`, the `2d_i` finite poles are
simple at the points over roots of `h_i` (since `gcd(h_i,E)=1` and
`gcd(h_i,h_i')=1`), plus one simple pole at `O`: `D=2d_i+1`. All these
degrees were asserted for every constructed map on every fixture. Whole
references are `psi_m` (`D=m^2-1`) and, for even `m=4,6`, `xpart_m=f_m(x)`
(`D=m^2-4`); for odd `m`, `psi_m=f_m` is the product of all monic factors
times `lc_m`. Scaling by `lc_m` matters for finite-toy canonical-lift
residual values, so factor maps use monic `h_i` and whole reference rows use
the same raw `f_m` normalization as the prior study (they reproduce all prior
whole-`psi`/`xpart` counts exactly, e.g. `T1009 psi_6: D=35,C=1088`).

**Products/quotients tested.** For every fixture and every `m=3..7`, all
unordered pairs `i<j` of distinct irreducible factors of `f_m` give one
product `h_i h_j` and both oriented quotients `h_i/h_j` and `h_j/h_i`. The
full product of factors is compared through whole `psi_m`/`xpart_m` rows.
Log derivatives are tested for every individual factor (not for products,
since `y(P'/P)` is additive in the logarithmic derivatives and the whole
`logder_m` was already covered by the prior whole-map study).

### 1.3 Residual collision map, exact identities and saturation condition

On `Omega={1,...,n-1}` (`N=n-1`), let `tilde(c) in {0,...,p-1}` be the
canonical lift of `c in F_p`, and define

```
F_k = tilde(f(P_k)),     R(P_k) = [k - F_k] G  (scalar mod n).
```

With residual bucket sizes `b` over `Z/n`:

```
C = #{(k,l) in Omega^2 : k != l, R(P_k)=R(P_l)}
  = sum_b b(b-1) = sum_{h=1}^{n-1} z_h = sum_{h=1}^{n-1} sum_{c in C(h)} Z_{h,c},
C(h) = {c in [-(p-1), p-1] : c == h (mod n)},
z_h  = #{k in Omega : k+h in Omega, F_{k+h}-F_k in C(h)},
Z_{h,c} = #{k in Omega : k+h in Omega, F_{k+h}-F_k = c},
R_{h,c} = #{k in Omega : k+h in Omega, f(P_{k+h})-f(P_k) == c (mod p)}.
```

Thus `0 <= Z_{h,c} <= R_{h,c}`; the difference `R-Z` counts mod-`p` roots
that are lift-spurious mod `n`. The exact branch identity
`C=sum_b b(b-1)=sum_h z_h=sum_(h,c) Z_(h,c)` holds for every map. The
branch-root capacity bound is `R_{h,c} <= 2D`: the branch function
`G_{h,c}(P)=f(P+[h]G)-f(P)-c` is a rational function on `E` whose poles are
contained in the union of the pole divisor of `f(P+[h]G)` (degree `D`) and of
`f(P)` (degree `D`), hence has pole degree at most `2D`. For all `c in C(h)`,
`c != 0 (mod p)` because `0` is the only multiple of `p` in
`[-(p-1),p-1]` and `0 != h (mod n)`. If `G_{h,c}` were identically zero,
iterating the order-`n` translation by `[h]G` would give `n c=0` in `F_p`,
impossible since `p` is prime, `p ∤ n`, and `c != 0`. Therefore `G_{h,c}` is
not identically zero and its zeros on `E` (hence its rational zeros in
`Omega`) number at most its pole degree `2D`: `0 <= Z_{h,c} <= R_{h,c} <= 2D`.
Summing over `N_branch = 2(p-1)-2 floor((p-1)/n) = sum_h |C(h)|` branches
gives `C <= 2D N_branch`, and `C/(nD) <= 2Q(n-1)/n` with
`Q=floor(2(p-1)/n)+1`, an algebraic ceiling only.

**No `D<2n` caveat is needed.** The branch nonvanishing proof uses only
`c != 0 mod p`; no step assumes `D<2n`. The script confirms this directly:
17 actual rows on the small controls have `D>2n` (5 on `E11_13` with
`2n=26`, e.g. `P:m7f0*m7f1 D=48`; 12 on `E17_11` with `2n=22`, e.g.
`psi_7 D=48`, `P:m6f0*m6f1 D=32`) and all pass `0<=Z<=R<=2D` and
`sumZ=C`. On primary curves `D<=49<2n` in this toy range
(`2n=214,454,2026`).

**Saturation proxies.** `avgR = sumR/N_branch` and
`sat_frac = sumR/(N_branch*2D) = avgR/(2D)`. Saturation `C/(nD)=Theta(1)`
would require `avgR=Theta(D)` and `sat_frac=Theta(1)`, i.e. a positive
fraction of all `2D` possible branch roots populated. For a random-like map,
each of the `N(N-1)` ordered pairs satisfies `vals_{k+h}-vals_k == c mod p`
(one of `|C(h)|` target residues) with probability `~1/p`, so

```
E[avgR] = (n-2)/p ~ 1,        E[sat_frac] = (n-2)/(2pD) ~ 1/(2D):
```

random-scale `O(1)` rational roots per branch, not `Theta(D)`.

## 2. Factorization results over `F_p`

The script implements deterministic (seeded) distinct-degree + equal-degree
factorization (`x^{p^k} mod h` and Cantor-Zassenhaus splits), then verifies
every output independently: each factor is monic, passes the exact Rabin
irreducibility test, `gcd(h,E)=1`, `h(x_k)!=0` on all of `Omega`, the product
of factors equals `monic(f_m)`, and `lc_m*product` equals the raw `f_m`.
All checks pass (`30/30` fixture-`m` cells, `83` factors). Factor degrees and
orbit types (`S` split, `T` twist) are:

| fixture | `m=3` | `m=4` | `m=5` | `m=6` | `m=7` | #factors |
|---|---|---|---|---|---|---:|
| `T101` | `4T` | `3S,3S` | `2T x6` | `4T,12T` | `24T` | 12 |
| `T211` | `2T,2T` | `6S` | `2T x6` | `2T,2T,6T,6T` | `3S x8` | 21 |
| `T1009` | `2T,2T` | `3T,3T` | `6T,6T` | `2T,2T,6T,6T` | `4T x6` | 16 |
| `E11_13` | `4T` | `6S` | `3S x4` | `4T,12T` | `12T,12T` | 10 |
| `E17_11` | `4T` | `3S,3S` | `1T,1T,2T,4S,4S` | `4T,12T` | `3T,3S,6S x3` | 15 |
| `E23_31` | `4T` | `6S` | `12T` | `4T,12T` | `6T x4` | 9 |

Total `83` factors (`166` individual `h`/`logder` maps; `128` pair products;
`256` oriented quotients; `36` whole `psi_m`; `12` whole `xpart_m` = `598`
actual rows). Observations:

* Primary curves have no linear factors (`d=1`) for `m=3..7`; smallest
  primary factor degree is `d=2` (`D=4` for `h`, `D=5` for `logder`).
  `T101,m=5` and `T211,m=5` split into six twist quadratics; `T211,m=7`
  splits into eight split cubics; `T1009,m=7` splits into six twist quartics;
  `T1009,m=5` has two twist sextics; `T101,m=7` is one twist factor of degree
  24 (`D=48`).
* `E17_11,m=5` is the only cell with linear factors: roots
  `x=14,16` (`h=x-16` and `h=x-14` as monic factors) with `E(14)=7`,
  `E(16)=3` both nonsquares mod 17, i.e. twist-type orbits of size 2. They
  give the smallest maps tested: `h:x-r` with `D=2` and `y/(x-r)` with
  `D=3`.
* Repeated factors across `m` are detected as expected when `d | m` (the
  x-roots of `f_d` are non-2-torsion roots of `f_m`): e.g. `m6f0=m3f0` on
  `T101`, and the two `m=3` quadratic factors reappear as `m6f0,m6f1` on
  `T211,T1009`; the `m=3` factor reappears as `m6f0` on
  `E11_13,E17_11,E23_31` as well); duplicated map rows are retained rather
  than hidden.
* Orbit type (`S` vs `T`) changes only the Frobenius orbit decomposition of
  the `2d` geometric zeros, not the rational function `h(x(P))` or its pole
  degree on `E`.

## 3. Map diagnostics, controls and exact results

For each actual map the script evaluates `vals_k=f(P_k)` on all of `Omega`,
computes `C,C/n,C/(nD),H=#residual classes,H/N,maxb,zeros`, runs the full
branch identity check, and compares to three controls:

* **matched random same-degree controls**, cached per structural spec:
  `('poly',d,scale)` samples `scale*G(x)` with `G` a random monic
  degree-`d` polynomial whose roots are drawn from `F_p` outside the x-orbit
  `X_Omega` (no zeros on `Omega`, exact `D=2d`; repeated roots allowed since
  only pole degree matters); `('logder',d)` samples `yG'/G` with `G` random
  monic squarefree degree-`d`, no roots on `Omega`, `gcd(G,E)=1` (split
  distinct off-orbit roots when `d<=allowed`, otherwise a random monic
  irreducible of degree `d`; exact `D=2d+1`); `('quot',d1,d2)` samples
  coprime `G1/G2` of those degrees with no `Omega`/2-torsion roots (disjoint
  off-orbit split roots when `d1+d2<=allowed`, otherwise random distinct
  irreducibles; exact `D=2max(d1,d2)`); `('ypoly',d,scale)` samples
  `y*scale*G(x)` (whole even `psi_m` control, exact `D=2d+3`). Budgets:
  `B=39` primary / `29` small; `B_id=2` controls per spec also get exact
  branch identity checks (`296` control identity rows over `148` specs, all
  pass).
* **random residual-map null:** `B=1999` primary / `399` small exact null
  distributions of `C` from uniform residuals on `Omega`.
* **permutation control:** `B=99` primary / `49` small shuffles of the map's
  actual value multiset on `Omega`, preserving its histogram.
* **whole `psi_m`/`xpart_m` reference rows:** same exact metrics on all `m`
  (`psi_2..psi_7`, `xpart_4,xpart_6`). Whole rows reproduce the prior
  study's counts exactly and serve as the whole-map comparison baseline.

Upper-tail fractions `p_ctrl,p_rand,p_perm` include `(+1)/(B+1)`; minimum
resolutions are `1/40,1/2000,1/100` primary (`1/30,1/400,1/50` small).

### 3.1 Primary summary by map class

| fixture | class | rows | `C/n` | `C/(nD)` | `maxb` | `H/N` | `avgR` | `sat_frac` |
|---|---|---:|---|---|---|---|---|---|
| `T101` | fac-h | 12 | 0.729-1.346 | 0.0179-0.3364 | 3-5 | 0.557-0.689 | 0.89-1.28 | 0.0115-0.1600 |
| `T101` | fac-ld | 12 | 0.785-1.215 | 0.0229-0.2430 | 3-6 | 0.557-0.670 | 0.82-1.28 | 0.0114-0.1280 |
| `T101` | prod | 17 | 0.729-1.121 | 0.0228-0.1402 | 3-6 | 0.604-0.689 | 0.86-1.22 | 0.0147-0.0762 |
| `T101` | quot | 34 | 0.692-1.234 | 0.0382-0.3084 | 3-6 | 0.547-0.708 | 0.87-1.23 | 0.0225-0.1537 |
| `T101` | psi | 6 | 0.617-1.103 | 0.0226-0.2056 | 3-5 | 0.594-0.726 | 0.79-1.20 | 0.0104-0.1317 |
| `T101` | xpart | 2 | 0.785-0.841 | 0.0263-0.0654 | 4-4 | 0.670-0.698 | 0.95-1.11 | 0.0173-0.0396 |
| `T211` | fac-h | 21 | 0.846-1.137 | 0.0756-0.2577 | 3-5 | 0.597-0.668 | 0.93-1.14 | 0.0387-0.1387 |
| `T211` | fac-ld | 21 | 0.652-1.251 | 0.0718-0.2502 | 3-6 | 0.593-0.708 | 0.89-1.41 | 0.0381-0.1410 |
| `T211` | prod | 50 | 0.828-1.189 | 0.0382-0.1487 | 4-7 | 0.593-0.677 | 0.91-1.23 | 0.0207-0.0729 |
| `T211` | quot | 100 | 0.749-1.339 | 0.0734-0.3062 | 4-8 | 0.593-0.695 | 0.91-1.24 | 0.0397-0.1464 |
| `T211` | psi | 6 | 0.855-1.145 | 0.0217-0.3172 | 4-7 | 0.611-0.659 | 0.92-1.23 | 0.0112-0.1778 |
| `T211` | xpart | 2 | 1.075-1.154 | 0.0361-0.0896 | 5-7 | 0.611-0.611 | 1.18-1.20 | 0.0184-0.0498 |
| `T1009` | fac-h | 16 | 0.910-1.094 | 0.0758-0.2404 | 5-7 | 0.607-0.651 | 0.95-1.04 | 0.0396-0.1221 |
| `T1009` | fac-ld | 16 | 0.898-1.035 | 0.0691-0.1880 | 4-6 | 0.619-0.655 | 0.89-1.05 | 0.0343-0.1012 |
| `T1009` | prod | 24 | 0.916-1.088 | 0.0406-0.1153 | 5-7 | 0.613-0.661 | 0.92-1.07 | 0.0200-0.0603 |
| `T1009` | quot | 48 | 0.896-1.076 | 0.0772-0.2651 | 4-7 | 0.616-0.656 | 0.94-1.07 | 0.0393-0.1301 |
| `T1009` | psi | 6 | 0.916-1.074 | 0.0197-0.3291 | 4-7 | 0.619-0.650 | 0.96-1.06 | 0.0103-0.1680 |
| `T1009` | xpart | 2 | 0.987-0.991 | 0.0310-0.0823 | 6-7 | 0.638-0.639 | 0.97-1.01 | 0.0157-0.0402 |

Primary-only over all 395 rows: `C/n in [0.617,1.346]`,
`C/(nD) in [0.0179,0.3364]`, `H/N in [0.547,0.726]`,
`sat_frac in [0.0103,0.1778]`. Primary individual factor maps (98 rows):
`C/n in [0.652,1.346]`, `C/(nD) in [0.0179,0.3364]`,
`sat_frac in [0.0114,0.1600]`. Whole primary `psi_m` rows (`m=2..7`) have
`C/n in [0.617,1.145]` and `C/(nD)` decaying as `1/D` exactly as in the
prior study (e.g. `T1009 psi_3..psi_7`: `C/n=0.916,1.042,1.023,1.074,0.948`
at `D=8,15,24,35,48`;
`C/(nD)=0.1145,0.0695,0.0426,0.0307,0.0197`). No factor or partial product
exceeds the random-scale range of the whole maps; factors have smaller `D`
and therefore larger `C/(nD)~1/D` at small degree, as expected for any
random map of small degree.

### 3.2 Smallest factors vs whole `psi_m` and controls

Primary smallest factors are all `d=2` (`h` with `D=4`, `logder` with `D=5`).
Selected/representative rows (full lists for all minimal-degree factors are
in output `[4]`):

| fixture/map | type | m | d | D | C | C/n | C/(nD) | H/N | maxb | avgR | sat_frac | p_ctrl | p_rand | p_perm | whole `psi_m` C/n (same m) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `T101 h:m5f4` | fac-h | 5 | 2 | 4 | 144 | 1.346 | 0.3364 | 0.557 | 4 | 1.28 | 0.1600 | 0.050 | 0.009 | 0.020 | 0.953 |
| `T101 ld:m5f0` | fac-ld | 5 | 2 | 5 | 130 | 1.215 | 0.2430 | 0.557 | 4 | 1.28 | 0.1280 | 0.075 | 0.051 | 0.060 | 0.953 |
| `T211 ld:m3f0` | fac-ld | 3 | 2 | 5 | 284 | 1.251 | 0.2502 | 0.593 | 5 | 1.41 | 0.1410 | 0.025 | 0.005 | 0.010 | 0.987 |
| `T211 h:m3f0` | fac-h | 3 | 2 | 4 | 214 | 0.943 | 0.2357 | 0.637 | 4 | 0.99 | 0.1238 | 0.650 | 0.688 | 0.700 | 0.987 |
| `T1009 h:m7f3` | fac-h | 7 | 4 | 8 | 1108 | 1.094 | 0.1367 | 0.607 | 5 | 1.04 | 0.0649 | 0.025 | 0.025 | 0.010 | 0.948 |

All primary `d=2` rows (40 rows: 12 `T101`, 20 `T211`, 8 `T1009`) have
`C/n in [0.722,1.346]`, `C/(nD) in [0.1445,0.3364]`,
`avgR in [0.82,1.41]`, `sat_frac in [0.0820,0.1600]`; their `p_ctrl` minima
are `0.050 (T101 h:m5f4)`, `0.025 (T211 ld:m3f0)`, and `0.775 (T1009 d=2
rows)`; none survives Bonferroni across rows and none replicates as a family
across `T101,T211,T1009`. The `T1009 h:m7f3` row is a `d=4` (`D=8`) example
of the overall `T1009` nominal tail, not a `d=2` row.

On `E17_11`, the only linear factors (`d=1`, `D=2/3`) are:

| map | m | d | D | C | C/n | C/(nD) | H/N | maxb | avgR | sat_frac | p_ctrl | p_rand | p_perm | whole `psi_5` C/n |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `h:m5f0` (`x-16`) | 5 | 1 | 2 | 8 | 0.727 | 0.3636 | 0.700 | 3 | 0.47 | 0.1167 | 0.800 | 0.545 | 0.520 | 0.545 |
| `ld:m5f0` | 5 | 1 | 3 | 8 | 0.727 | 0.2424 | 0.600 | 2 | 0.33 | 0.0556 | 0.433 | 0.545 | 0.440 | 0.545 |
| `h:m5f1` (`x-14`) | 5 | 1 | 2 | 8 | 0.727 | 0.3636 | 0.700 | 3 | 0.47 | 0.1167 | 0.800 | 0.545 | 0.520 | 0.545 |
| `ld:m5f1` | 5 | 1 | 3 | 12 | 1.091 | 0.3636 | 0.700 | 4 | 0.67 | 0.1111 | 0.067 | 0.195 | 0.240 | 0.545 |

The tiny-control `C/n=0.182-0.727` rows (e.g. on `E17_11` `n=11,N=10`)
reflect the small domains and discrete fluctuations, not saturation; `avgR`
and `sat_frac` stay at or below the small-degree random expectation. On
small controls all 203 rows
(`52+104+47`) have `sat_frac<=0.1894` (max at `psi_2`/`D=3`, random-scale
`~1/(2D)`), and the `avgR` ranges match their control identity ranges
(`E11_13` actual `[0.60,1.70]` vs control `[0.60,1.70]`; `E17_11` actual
`[0.20,1.13]` vs control `[0.13,1.20]`; `E23_31` actual `[0.82,1.64]` vs
control `[0.77,1.82]`).

### 3.3 Worst nominal rows, multiplicity and replication

| fixture | rows | max `C/n` row | max `C/(nD)` row | min `p_ctrl` (Bonf x rows) | min `p_rand` (Bonf x rows) | min `p_perm` (Bonf x rows) |
|---|---:|---|---|---|---|---|
| `T101` | 83 | 1.346 `h:m5f4` (fac-h,D=4) | 0.3364 `h:m5f4` | 0.050 (1.000) | 0.009 (0.788) | 0.020 (1.000) |
| `T211` | 200 | 1.339 `Q:m6f3/m6f0` (quot,D=12) | 0.3172 `psi_2` | 0.025 (1.000) | 0.001 `Q:m6f3/m6f0` (0.200) | 0.010 (1.000) |
| `T1009` | 112 | 1.094 `h:m7f3` (fac-h,D=8) | 0.3291 `psi_2` | 0.025 (1.000) | 0.025 (1.000) | 0.010 (1.000) |

Bonferroni is per fixture across all rows (`x83`, `x200`, `x112`), not global
across all 598 rows; the control budgets give coarse MC resolution
(`1/40,1/2000,1/100` primary). The worst nominal small-factor `C/n` rows do
not replicate: `T101 h:m5f4` (`d=2,m=5`) has `C/n=1.346` while the other
`T101,m=5` twist quadratics span `0.729-1.178`; on `T211,m=5` six `d=2`
factor `h` rows span `0.846-1.031`; on `T1009,m=3/m=6` the `d=2` rows are
`0.922/0.962`. The `T211 ld:m3f0` tail (`C/n=1.251`, `p_ctrl=0.025`,
`p_rand=0.005`, `p_perm=0.010`) is not seen at the same `m=3,d=2` factor on
`T101` (`ld:m3f0 C/n=0.935`) or `T1009` (`ld:m3f0 C/n=0.940`,
`ld:m3f1=0.920`). Similarly the `p_rand=0.001` nominal quotient tail
`Q:m6f3/m6f0` on `T211` has Bonferroni `0.200` and no factor-map
counterpart; `T1009 h:m7f3` (`m=7,d=4`) has all three raw `p` values
`0.010-0.025` but Bonferroni `1.000` and no matching `d=4` factor at `m=7`
on `T101` (one `d=24` factor) or `T211` (eight `d=3` cubics, `C/n` span
`0.846-0.987`, the `d=3` rotation `h:m7f3` there gives `C/n=0.872`). No row
or family shows a structural excess.

### 3.4 Saturation and branch-identity summary

| fixture | rows | all identities | max `D` | rows `D>2n` | `E[avgR]=(n-2)/p` | actual `avgR` | max `maxR` | actual `sat_frac` | controls ID rows (all ok) |
|---|---:|---|---:|---:|---:|---|---:|---|---|
| `T101` | 83 | yes | 49 | 0 | 1.040 | 0.79-1.28 | 10 | 0.0104-0.1600 | 48 |
| `T211` | 200 | yes | 48 | 0 | 1.066 | 0.89-1.41 | 10 | 0.0112-0.1778 | 44 |
| `T1009` | 112 | yes | 48 | 0 | 1.002 | 0.89-1.07 | 10 | 0.0103-0.1680 | 48 |
| `E11_13` | 52 | yes | 48 | 5 | 1.000 | 0.60-1.70 | 6 | 0.0083-0.1333 | 44 |
| `E17_11` | 104 | yes | 48 | 12 | 0.529 | 0.20-1.13 | 4 | 0.0052-0.1500 | 76 |
| `E23_31` | 47 | yes | 48 | 0 | 1.261 | 0.82-1.64 | 6 | 0.0137-0.1894 | 36 |

Every actual row (`598/598`) and every control identity row (`296/296`)
passes `C=sum_b b(b-1)=sum_h z_h=sum_(h,c) Z_(h,c)` and
`0<=Z<=R<=2D`; maximum `maxR` is `10` (the bound `2D` is at least `4` and
usually much larger), and `avgR` stays `O(1)` near `(n-2)/p`, while
`sat_frac` decays like `1/(2D)` (its maximum occurs at `D=3/4/5`; at
`D>=12` primary `sat_frac<=0.07`, at `D>=24` `<=0.04`). The branch-root
capacity `Theta(D)` per branch / `Theta(1)` saturation fraction is never
approached. Explicit `D>2n` examples on small controls:
`E11_13 P:m7f0*m7f1 (D=48,C=10,avgR=0.90,sat=0.0094,ok)` and
`E17_11 psi_7 (D=48,C=12,avgR=0.60,sat=0.0063,ok)`; all 17 `D>2n` rows
pass, confirming the proof needs no `D<2n` assumption.

## 4. Cost accounting

Let `D` be the pole degree of a whole polynomial map (`D=2 deg f_m`, so for
odd `m`, `D=m^2-1`; for even `m`, `D_x=m^2-4` for `xpart_m` and
`D=m^2-1` for `psi_m` with the extra `y`), and `N=deg f_m≈D/2`.

* **Division-polynomial construction (public curve data).** Using the
  doubling recurrences with fast polynomial multiplication `M(N)`, building
  `f_1..f_m` costs `O(M(N) log m)=O~(D)` field operations and `O(D)` memory
  (`O(D^2)` with schoolbook multiplication). Measured `build f_1..f_7`:
  `0.185-0.303 ms` on the six toys.
* **Factorization over `F_p`.** Distinct-degree factorization computes
  `x^{p^k} mod rem` for `k<=N/2`; each `p`-th powering costs
  `O(M(N) log p)` field operations, so DDF costs
  `O(N M(N) log p)=O~(N^2 log p)=O~(D^2 log p)` field operations, and
  Cantor-Zassenhaus equal-degree splitting costs the same order (randomized
  polynomial time, fixed seed here). With schoolbook `M(N)=N^2` this is
  `O(N^3 log p)` field ops; with fast multiplication `O~(N^2 log p)`.
  Measured factorization `f_3..f_7`: `T101 286.8 ms`, `T211 87.5 ms`,
  `T1009 196.9 ms`, `E11_13 75.2 ms`, `E17_11 60.3 ms`, `E23_31 84.7 ms`
  (e.g. `T101 m=7` one degree-24 factor `101.8 ms`; `T1009 m=7` `70.3 ms`);
  all 30 cells / 83 factors verified. A factor `h` is not free: obtaining
  its coefficients requires factoring `f_m` (or an unsupplied direct
  construction). At target `D≈n^{1/3}` (`N≈n^{1/3}/2`), the factorization
  step alone is `O~(D^2 log p)=O~(n^{2/3})` field ops (or `O~(N^2)`),
  already super-`sqrt(n)` before any group work; moreover the degree pattern
  is constrained by Frobenius on `E[m]` (characteristic polynomial
  `X^2-tX+p mod m`), so there is no hidden free factor supply. This is
  public `(E,p)`-only preprocessing with no `G/Q`/orbit data, but it is
  per-curve and charged.
* **Evaluation after factors are known.** For one factor `h_i` of degree
  `d_i`: `h_i(x(P))` by Horner is `O(d_i)` field multiplications/additions
  per target; batch evaluation at `T` targets via multipoint evaluation is
  `O~(d_i+T)` field ops. `L_i=y h_i'/h_i` costs `O(d_i)` field ops plus one
  inversion per target (`O(log p)` field mults; batched inversion across `T`
  points is one inversion plus `O(T)` mults), with denominator guaranteed
  nonzero on `Omega`; pair product/quotient evaluation costs
  `O(d_i+d_j)` field ops (quotient needs batched inversion). Storage is
  `O(d_i)` for one selected factor (`O(N)` for all factors); no orbit table,
  no `G/Q`-dependent preprocessing. Measured full-orbit diagnostic
  evaluation of all 16 `fac-h` maps on `T1009` (`n=1012`) is `11.3 ms`
  (`12` on `T101` `0.93 ms`, `21` on `T211` `2.74 ms`), comparable to the
  eight whole `psi/xpart` rows (`10.0 ms` T1009).
* **Residual map work.** Computing `R(P_k)=[k-F_k]G` per target still costs
  one scalar multiplication `O(log n)` group operations (each group op
  `O(log p)` field mults or `O(1)` projective), plus canonical lift; for `T`
  targets this is `O~(d_i+T)` field ops + `O(T log n)` group ops. The toy
  evaluates all `n-1` known-label orbit points for every map; that exhaustive
  evaluation is `O(n d_i)` field ops per map and is diagnostic-only, not a
  proposed algorithm cost. Exact branch identity diagnostics loop over all
  `h` and `k` and cost `O(n^2)` per map (dominant in this run: `T1009`
  actual identity checks `37.68 s`; full script `82.533 s`), plus `O(B n)`
  permutation controls and `O(n^2)` for the `B_id` controls per spec.
* **Verification cost.** Rabin irreducibility test `x^{p^d} mod h` costs
  `O(M(d) log p * d)` per factor and `gcd(h,E)`/product checks are cheap;
  factor/product/irreducibility/`gcd`/orbit-nonzero checks all pass and are
  included in the `286.8 ms` etc. factorization timings.
* **Failure/zeros.** On `Omega`, `h_i(x_k)!=0` and `C(x_k)!=0` are
  guaranteed by `E(F_p)∩E[m]={O}` and `m<n`; the measured denominator
  assertions pass for all actual and control maps. `L_i` may have finite
  zeros on `Omega` where `h_i'(x_k)=0` (e.g. several `T101` quadratic
  factors give `2` zeros); these are ordinary finite values, not excluded,
  and no denominator vanishes. `h_i(x)` has no zeros on `Omega`.

## 5. Proved vs empirical vs open; stopping rule

**Proved (for the stated fixtures/maps; general prime-order prime-field
curves with `p>3`, odd prime `n`, `m<=7<n`, `p∤m`).**
1. Factorization and factor-divisor facts in §1: `f_m` squarefree, each monic
   irreducible factor `h_i` has `2d_i` geometric m-torsion points, orbit type
   `S`/`T` from `E^{(p^d-1)/2} mod h_i`, exact pole degree `D=2d_i` for
   `h_i(x(P))`, `D=2d_i+1` for `L_i=y h_i'/h_i`, `D=2(d_i+d_j)` for
   products, `D=2max(d_i,d_j)` for quotients; denominator nonvanishing and
   no zeros on `Omega` as stated.
2. Branch identities `C=sum_b b(b-1)=sum_h z_h=sum_(h,c) Z_(h,c)` and
   `0<=Z<=R<=2D` for every rational map regular on `Omega` with pole degree
   `D`, using only `c!=0 mod p` and no `D<2n` condition; saturation criterion
   `avgR=Theta(D)`, `sat_frac=Theta(1)`; random-map expectations
   `(n-2)/p` and `(n-2)/(2pD)`.
3. Cost orders in §4 for construction, factorization (`O~(D^2 log p)`),
   evaluation and residual computation; no free factor construction or
   hidden orbit/target preprocessing.

**Empirical (exact known-label finite diagnostics, deterministic seed
`20261216`; all non-timing output lines reproducible).**
1. On `T101,T211,T1009`, all factor maps `h_i`, `L_i`, all pair products and
   quotients, and whole `psi_m`/`xpart_m` references show random-scale
   `C/n` (`0.617-1.346` across all 395 primary rows), `C/(nD)` decaying as
   `~1/D` (`0.0179-0.3364`, largest at smallest `D=3-5`), `H/N` near
   `1-e^{-1}` (`0.547-0.726`), small `maxb` (`3-8`), `avgR` `0.79-1.41`
   consistent with `(n-2)/p≈1`, and `sat_frac` `0.0103-0.1778=O(1/D)`.
2. No small factor gives structure: primary `d=2` rows (`D=4/5`) and
   `E17_11` linear twist factors (`d=1,D=2/3`) are random-scale, with
   `p_ctrl` as low as `0.025-0.050` only as nominal search fluctuations;
   after per-fixture Bonferroni none is significant, the worst rows do not
   replicate across fixtures/degrees, and matched controls match both `C`
   and branch saturation (`avgR`/`sat_frac`).
3. All 598 actual rows and 296 control identity rows pass exact branch
   identities and `0<=Z<=R<=2D`; 17 small-control rows with `D>2n` pass as
   well. Controls' `avgR`/`sat_frac` ranges track actual ranges.
4. Whole `psi_m`/`xpart_m` rows reproduce the prior study's counts (e.g.
   `T101 psi_3 C=90`, `T1009 psi_3 C=928`, `T1009 psi_6 C=1088`), and
   division-polynomial/factor product/irreducibility checks pass on all six
   fixtures.

**Open / not proved.** Whether some other explicit function outside
division-polynomial factors/products/quotients can saturate branch roots;
whether a global obstruction limits all such rational maps; and whether any
residual-collision gain could be converted to a label-free ordinary
prime-field ECDLP algorithm. Finite toys (`n<=1013` primary, `n<=31` small),
control budgets (`B=39/29`, `B_perm=99/49`), the fixed normalization of
monic factors, and the deterministic seed are limitations; finite control
p-values are not proofs of impossibility.

**Stopping rule / verdict.** The stopping condition is met: `C/n` stays
random-scale, `C/(nD)` decays as `~1/D`, `H/N` and `maxb` are random-scale,
`avgR=O(1)` and `sat_frac=O(1/D)`, controls show no excess, no small factor
shows structure, and all branch identities pass. **Abandon the individual
Frobenius-orbit/irreducible-factor variant as a residual collision-energy
candidate.** Factoring `f_m` exposes smaller-degree torsion-orbit maps than
whole `psi_m`, but they inherit the same random-scale branch-root scarcity
and add a quadratic-order factorization cost; they do not create saturation
or a target-scale energy gain. No `O(n^{1/3})`, subpower, or ordinary
prime-field ECDLP claim is made.

## 6. Files and reproducibility

* `frobenius_torsion_factors.py` — self-contained deterministic diagnostic
  script (`python frobenius_torsion_factors.py`; seed `20261216`; internal
  runtime `82.533 s`, wall `82.734 s`; under 2 min; no existing files
  modified).
* `frobenius_torsion_factors_output.txt` — captured output (fixture table,
  all factor degrees/coeffs/orbit types, map inventory/representations, all
  598 row diagnostics with controls, summaries/small-factor/worst-row/
  saturation tables, cost timings, runtime).
* `FROBENIUS_TORSION_FACTORS_OPTION.md` — this note.

## Audit note (`FROBENIUS_TORSION_FACTORS_AUDIT.md`, negative/stopped stands)

Rerun976/1025 lines byte-identical (49 timing),52.4s vs82.5; 83 factors SymPy
verified monic/irreducible/product/30 cells/orbit types; E17 twist x-16,x-14
E=3,7 nonsquares; all598+296 rows identities pass incl17 D>2n; ranges/controls/
Bonferroni/nonreplication/reference counts match. Corrections:
1. Status mixes primary ranges with "Every row"; global/small ranges wider C/n
   [0,1.455],H/N[.400,1],maxb[1,8] incl E17 ld:m5f2 C0.
2. Tiny-control C/n .182-.727 omits E17 C0/wider; avgR/sat at/below expectation
   false pointwise (examples exceed) -- fluctuate around expectation non-saturating.
3. sat_frac max not at D3/4/5: global max E23_31 psi2 D3; per-fixture D2(E17)/
   D3/D4(T101).
4. "No factor/product exceeds whole-map random-scale range" literally false at
   extrema (h:m5f4 C/n1.346 vs primary whole max1.154; C/(nD).3364 vs.3291);
   reword no systematic/family excess.
5. T211 ld:m3f0 vs T101 ld:m3f0 not same m3,d2 (T101 factor quartic d4,D9); add
   duplicate ld:m6f0 same map caveat; T1009 m7 quartics nonreplicate.
6. Raw p-values as low.001/.005 exist; "none survives" means after per-fixture
   Bonferroni min.200.
7. Cost wording: O~(D)/O(D) memory for fast f_m computation not sequentially
   storing f1..fm (O(D^{3/2})); script output k<=D/2 should N/2~D/4; psi_m
   D=2N+3; minor paren. No O(n^(1/3))/ECDLP claim.
