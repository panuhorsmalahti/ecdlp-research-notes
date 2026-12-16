# Structured high-degree orbit-pole collision-energy variants: identities, exact diagnostics and stopping verdict

Diagnostic code: `orbit_pole_variants.py` · deterministic output:
`orbit_pole_variants_output.txt` (seed `20261215`, internal runtime `19.91 s`,
wall `~20.0 s`, well under 60 s).  Existing workspace files were read only;
this note and the two `orbit_pole_variants*` artifacts are the only created
files.

**Status / verdict.** This is a Direction-1 diagnostic extension of
`ORBIT_POLE_COLLISION_ENERGY_OPTION.md` and
`RESIDUAL_COLLISION_SEARCH_OPTION.md`, not an algorithm or candidate.  Across
24 structured variants on `T101,T211,T1009` and three small control curves
`E11_13,E17_11,E23_31`, the exact residual collision statistic remains
random-scale: primary `C/n` ranges `0.486–1.271`, max primary `C/(nD)` is
`0.2991` (at `D=4` on `T101`) and decays like `~1/D` on the `T1009` sweep,
image fractions stay near the random-map value `1-e^{-1}≈0.632`, max buckets
are `3–7`, and all values are far below the proved ceiling `C/(nD)<4`.
Every candidate lies inside the random-pole control distribution or has only
a nominal, non-replicating raw tail (`min p_C=0.020`, `min p_perm=0.007` over
`72=24×3` tests; Bonferroni-adjusted `1.000` for `p_C` and `0.504` for
`p_perm`), with no excess approaching saturation.  All exact root-count identities and `R<=2D` checks
pass on `T101,T211`, selected variants on `T1009`, and all small controls;
observed branch roots average `avgR=sumR/N_branch≈0.76–1.26` independently of
`D`, and the saturation fraction `sumR/(N_branch·2D)` is `0.024–0.134` and
decays like `~1/(2D)`.  **The structured variants trigger the same stopping
rule: abandon this family; no `O(n^{1/3})`, subpower, or ECDLP claim is
made.**

## 1. Variants, pole degrees and algebraic identities

Let `E/F_p` be nonsingular short Weierstrass, `G` prime order `n≠p`,
`P_k=[k]G`, and `U⊂{1,...,(n-1)/2}` with `m=|U|<n/2` distinct orbit pairs
(`x_u=x([u]G)`, `y_u≠0`, simple roots).  Put
`H(X)=∏_{u∈U}(X-x_u)`.  At `±[u]G`, `s=x-x_u` is a uniformizer; at `O`,
`t=-x/y`, `x~t^{-2}`, `y~-t^{-3}`.

### 1.1 Weighted residues and the general rational form

Public weights `w_u∈F_p` define

```
f_w(P) = y(P) Σ_{u∈U} w_u/(x(P)-x_u) = y(P) W(x(P))/H(x(P)),
W(X) = Σ_{u∈U} w_u H(X)/(X-x_u),   deg W <= m-1,   W(x_u)=w_u H'(x_u).
```

Poles are simple at `±[u]G` iff `w_u≠0` (residue `±w_u` in `s`), and at `O`
there is a simple pole iff `S=Σw_u≠0` (`f_w ~ -S/t`); if `S=0`, `deg W<=m-2`,
`f_w(O)=0`, and the pole at `O` cancels.  Hence, with `r=#(w_u≠0)`,

```
D = 2r + 1_{S≠0};     generic nonzero weights: D=2m (S=0) or 2m+1 (S≠0).
```

Thus zero-sum weights save exactly one degree and move `O` into the finite
domain — a free constant-factor `D/(D-1)` bump in `C/(nD)`, not an energy
mechanism.

### 1.2 Rational-function identities for the other variants

All variants are implemented as a reduced rational function
`f=y^e N(x)/D_0(x)` (`N,D_0` coprime; `e∈{0,1}`), evaluated at `O` using
`x~t^{-2}, y~-t^{-3}`.  The exact finite pole degree is `2·deg(D_0)` when
all denominator roots lie among `±[u]G`; the pole order at `O` is
`max(0, 3e+2(deg N−deg D_0))`.

| variant | exact identity / pole degree |
|---|---|
| `yH'/H` | `D=2m+1`, paired simple poles, odd; original baseline |
| `H'/H`, `H''/H` | even in `x`; at `O` values `0`; `H'/H`: `D=2m` |
| `xH'/H` | residue at `±u` is `x_u`; pole cancels if `x_u=0`; `D=2·#{u:x_u≠0}`, `O` value `m` |
| `yH''/H` | **simple** poles only: `H''(x_u)/H'(x_u)=2Σ_{v≠u}1/(x_u−x_v)`; `D=2·#{u:residue≠0}`, not `4m`; `O` value `0` |
| `y(H'/H)^2` | double poles at every `±u`; `D=4m`; `O` value `0` |
| `yx^dH'/H` (`d=1,2`) | `D=2·#{u:x_u≠0}+2d+1` (here `2m+3`, `2m+5` generic); pole order `2d+1` at `O` |
| `yH'/H+Q(x)` | mixed parity; `Q` degree `q`: `D=2m+2q` (`q≥1`), `D=2m+1` (`q=0`); `O` pole order `max(1,2q)` |
| `seg shift`, `coset` | same as `yH'/H` with shifted/scaled public `U`; `D=2m+1` generic |
| `2seg diff/sum/product` | disjoint `U1,U2` of size `m`: `diff` cancels `m/x` at `O` (`D=4m`); `sum` is union (`D=4m+1`); `product` has simple finite poles at union when the other logarithmic derivative is nonzero (`D≤4m` exact after gcd cancellation); `O` regular/zero |

Two concrete cancellation checks: on `T1009` (`G=(0,425)`) and `E23_31`
(`G=(0,20)`) the pole at `±G` in `xH'/H` cancels (`D=8` vs `10`, `D=2` vs
`4`), and the domain gains `±G`; collision energy remains random-scale
(`C/n=0.993` on `T1009`, `1.290` on tiny `E23_31`).  Likewise `yH''/H` has
degree `2m` (or less) rather than `4m`, so it is not a higher-degree energy
source.

### 1.3 Public variants tested (24)

`yH'/H`, `H'/H`, `xH'/H`, `yH''/H`, `H''/H`, `y(H'/H)^2`, `yxH'/H`,
`yx^2H'/H`, `yH'/H+1`, `yH'/H+x`, `yH'/H+x^2`, weighted residues with
`w_u=1` (same as `yH'/H`), `j`, `1/j`, `j^2`, `(-1)^j`, Legendre `χ(j)`,
`ζ^j` (nontrivial root of unity in `F_p`: smallest odd prime divisor of
`p−1`, else order `4`/`2`; `T101:q=5`, `T211:q=3`, `T1009:q=3`),
`ζ^j` adjusted to zero sum, `j` adjusted to zero sum, shifted segment
`U={⌊n/4⌋+1,...,⌊n/4⌋+m}`, scaled coset
`U={c·1,...,c·m}` with `c=⌊(n−1)/2⌋//m`, and two-segment
`diff/sum/product` on `U1={1,...,m}`, `U2={m+1,...,2m}`.  Controls:
99 random distinct pole sets of same `m` (same positional weight pattern;
two disjoint sets of size `m` for `2seg`) and 999 value-shuffles/permutations
per primary variant; 29/99 on the three small control curves.

## 2. Root-count identity and the saturation obstruction

For any nonconstant rational `f` of degree `D<2n`, the branch functions
`G_{h,c}(P)=f(P+[h]G)−f(P)−c` (`c∈C(h)={c∈[−(p−1),p−1]:c≡h mod n}`)
are nonzero (for `c≠0 mod p`, iterating the order-`n` translation gives
`nc=0` in `F_p`; here `c≠0` in range), so `R_{h,c}≤2D`.  With
`C=Σ_b b(b−1)=Σ_h z_h=Σ_{h,c} Z_{h,c}` and `0≤Z_{h,c}≤R_{h,c}≤2D`:

```
N_branch = 2(p−1) − 2⌊(p−1)/n⌋ = O(n),   Q=⌊2(p−1)/n⌋+1,
C <= 2D·N_branch,   C/(nD) <= 2Q(n−1)/n = O(1)  (≈4 on primary curves).
```

Saturation `C/(nD)=Θ(1)` at `D=Θ(n^{1/3})` requires a constant fraction of
the `2D·N_branch` branch-root capacity to be occupied, i.e. average
`R_{h,c}` (and `Z_{h,c}`) of order `Θ(D)` per branch.  All tested variants
instead have `sumR/N_branch` near `1` (independent of `D`) and
`sumR/(N_branch·2D)` decaying like `1/(2D)`: the shifted-difference equations
do not factor into many rational orbit roots.  This is the same global
obstruction as before; no variant changes the degree exponent (`D` is
`2m+1`, `2m`, `4m` or `4m+1`, all constant multiples of `n^{1/3}`), and a
weighted vector `w∈F_p^m` is only an `m`-dimensional family inside the same
degree-`O(m)` rational-function space.  The exact root-count assertions also
record lift-spurious roots `R−Z` (present because `n≠p`) and, on `T101`
`seg shift`, an isolated branch with `R=2D=10`, which does not produce global
saturation (`C=86`, `C/n=0.804`).

## 3. Construction and evaluation cost; no hidden preprocessing

The proposed construction for any variant uses only public data and `O(m)=O(M)`
stored coefficients, with `M=O(n^{1/3})`:

* Orbit poles `x_u,y_u` for `U`: consecutive `U` need `O(m)` group additions;
  shifted segment / scaled coset need one scalar multiplication `[s]G` or
  `[c]G` then `O(m)` additions; two-segment needs `O(2m)` additions.  Thus
  `O(M log n)` group ops worst case, no enumeration of the `n`-point orbit.
* `H` via product tree `O(Mul(m) log m)=O~(m)` field ops; `H',H''` by
  synthetic differentiation `O(m)`; weighted numerator `W` by Lagrange
  interpolation from the `m` residues `w_u=W(x_u)/H'(x_u)` (or product-tree
  sum) in `O~(m)` field ops; mixed `Q` and two-segment products `O(m)` or
  `O~(m)`.  Memory `O(m)` coefficients.  The toy script's sequential
  polynomial build is `O(m^2)` at `m≤14`; the stated bound is the product-tree
  bound.  No `M^2` table and no label-orbit preprocessing is used.
* Per-target evaluation via Horner is `O(m)` field ops plus one inversion;
  batch `T` targets by multipoint/remainder trees costs `O~(m+T)` field ops
  plus `T` inversions (batched) and `T` scalar multiplications `O(log n)`
  group ops.  Construction + batch evaluation therefore stay
  `O~(M+T)` field / `O(M log n + T log n)` group operations for every variant.
* The script evaluates all `n` known-label orbit points and tries all 24
  variants to measure exact collision statistics and choose reported rows:
  this diagnostic is `O(nm)` per variant and uses known labels, **not** part
  of the proposed budget and not an algorithm.  No hidden preprocessing is
  claimed or needed for construction; no public selection rule beyond the
  fixed formulas is used.

## 4. Measurements (exact known-label diagnostics)

### 4.1 Primary curves at target `m=⌊n^{1/3}⌋/2`

`T101: p=101,n=107,m=2,half=53`; `T211: p=211,n=227,m=3`;
`T1009: p=1009,n=1013,m=5`.  `N` is the finite domain (poles excluded;
includes `O` when `O` is not a pole); `img/N` is image size over `N`.
Primary ranges over all 24 variants:

| fixture | `C/n` range | max `C/(nD)` (variant, D) | `maxb` range | `img/N` range | min raw `p_C`, `p_perm` |
|---|---:|---|---:|---:|---:|
| T101 | `0.486–1.271` | `0.2991` (`w=(-1)^j`, D=4) | 3–5 | `0.559–0.758` | `0.020`, `0.007` (coset) |
| T211 | `0.617–1.154` | `0.1615` (`H'/H`, D=6) | 3–6 | `0.609–0.720` | `0.050`, `0.021` (`y(H'/H)^2`) |
| T1009 | `0.916–1.080` | `0.1241` (`xH'/H`, D=8) | 4–7 | `0.608–0.659` | `0.030`, `0.016` (`w=j zerosum`) |

Selected exact rows (`p_C` = random-pole control tail; `p_perm` =
value-shuffle permutation tail, 999 draws):

| fixture / variant | D | N | C | `C/n` | `C/(nD)` | maxb | img/N | `p_C` | `p_perm` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 `yH'/H` | 5 | 102 | 106 | 0.991 | 0.1981 | 4 | 0.637 | 0.260 | 0.233 |
| T101 `H'/H` | 4 | 103 | 90 | 0.841 | 0.2103 | 4 | 0.650 | 0.750 | 0.728 |
| T101 `y(H'/H)^2` | 8 | 103 | 110 | 1.028 | 0.1285 | 4 | 0.621 | 0.240 | 0.214 |
| T101 `w=j zerosum` | 4 | 103 | 74 | 0.692 | 0.1729 | 3 | 0.680 | 0.950 | 0.979 |
| T101 `w=zeta^j` | 5 | 102 | 76 | 0.710 | 0.1421 | 3 | 0.686 | 0.900 | 0.941 |
| T101 `coset c*[1..m]` | 5 | 102 | 136 | 1.271 | 0.2542 | 4 | 0.559 | 0.020 | 0.007 |
| T101 `2seg diff` | 8 | 99 | 84 | 0.785 | 0.0981 | 4 | 0.667 | 0.700 | 0.704 |
| T101 `2seg product` | 8 | 99 | 52 | 0.486 | 0.0607 | 3 | 0.758 | 1.000 | 1.000 |
| T211 `yH'/H` | 7 | 220 | 208 | 0.916 | 0.1309 | 4 | 0.645 | 0.600 | 0.579 |
| T211 `H'/H` | 6 | 221 | 220 | 0.969 | 0.1615 | 4 | 0.638 | 0.430 | 0.366 |
| T211 `y(H'/H)^2` | 12 | 221 | 262 | 1.154 | 0.0962 | 6 | 0.624 | 0.050 | 0.021 |
| T211 `w=j zerosum` | 6 | 221 | 192 | 0.846 | 0.1410 | 4 | 0.647 | 0.810 | 0.859 |
| T211 `w=zeta^j` | 6 | 221 | 206 | 0.907 | 0.1512 | 4 | 0.638 | 0.760 | 0.624 |
| T211 `coset c*[1..m]` | 7 | 220 | 224 | 0.987 | 0.1410 | 4 | 0.609 | 0.300 | 0.270 |
| T211 `2seg diff` | 12 | 215 | 216 | 0.952 | 0.0793 | 4 | 0.628 | 0.250 | 0.269 |
| T211 `2seg product` | 12 | 215 | 140 | 0.617 | 0.0514 | 4 | 0.712 | 1.000 | 0.999 |
| T1009 `yH'/H` | 11 | 1002 | 932 | 0.920 | 0.0836 | 5 | 0.659 | 0.780 | 0.909 |
| T1009 `H'/H` | 10 | 1003 | 1018 | 1.005 | 0.1005 | 7 | 0.631 | 0.300 | 0.259 |
| T1009 `y(H'/H)^2` | 20 | 1003 | 928 | 0.916 | 0.0458 | 4 | 0.641 | 0.840 | 0.934 |
| T1009 `w=j zerosum` | 10 | 1003 | 1094 | 1.080 | 0.1080 | 5 | 0.608 | 0.030 | 0.016 |
| T1009 `w=zeta^j` | 11 | 1002 | 954 | 0.942 | 0.0856 | 5 | 0.636 | 0.740 | 0.807 |
| T1009 `coset c*[1..m]` | 11 | 1002 | 960 | 0.948 | 0.0862 | 5 | 0.641 | 0.750 | 0.767 |
| T1009 `2seg diff` | 20 | 993 | 944 | 0.932 | 0.0466 | 5 | 0.646 | 0.760 | 0.724 |
| T1009 `2seg product` | 20 | 993 | 1020 | 1.007 | 0.0503 | 5 | 0.628 | 0.220 | 0.149 |

Other rows in the output confirm the same: `yH''/H` on `T101/T211/T1009`
has `D=4/6/10`, `C/n=0.991/0.793/0.936`, `C/(nD)=0.2477/0.1322/0.0936`;
`xH'/H` has `D=4/6/8` (the `T1009` drop from pole cancellation at `x=0`),
`C/n=0.953/0.819/0.993`; weighted `w=j,1/j,j^2,χ(j)` lie in
`C/n=0.696–1.050` and `C/(nD)` decays with their `D`.  The single nominal
raw `T101 coset` tail (`p_C=0.020`, `p_perm=0.007`, `C/n=1.271`) does not
replicate on `T211` (`p_perm=0.270`) or `T1009` (`0.767`), and across all
`72=24×3` primary tests Bonferroni gives `min p_perm×72=0.504` and
`min p_C×72=1.000`.  No variant shows a statistically significant excess.

### 4.2 Small control curves

`E11_13` (`p=11,n=13,m=2`), `E17_11` (`p=17,n=11,m=2`, `n>p`, `Q=3`), and
`E23_31` (`p=23,n=31,m=2`) were run for all 24 variants with 29 random-pole
and 99 permutation controls; all root-count identities and `R≤2D` pass.  Max
`C/n` / `C/(nD)` are `0.923/0.2308`, `1.091/0.2727`, and `1.290/0.6452`
(the last is tiny-curve `xH'/H` with pole cancellation at `x=0`, `D=2`,
`C=40`, random-pole `p_C=0.067`, permutation `p=0.070`); no consistent
family excess appears.  Full rows are in the output.

### 4.3 `D`-sweep on `T1009`

Selected variants at `m∈{2,3,5,7,10,14}` (`11` random-pole controls/cell)
give `C/n` flat near `1` (`0.86–1.14`) and `C/(nD)` decaying `~1/D`,
tracking the controls:

| variant | `C/(nD)` at small `D` | at large `D` | control mean at large `D` |
|---|---:|---:|---:|
| `yH'/H` | `0.2002` (D=5) | `0.0315` (D=29) | `0.0326` |
| `H'/H` | `0.2478` (D=4) | `0.0326` (D=28) | `0.0329` |
| `y(H'/H)^2` | `0.1293` (D=8) | `0.0157` (D=56) | `0.0166` |
| `w=j zerosum` | `0.2507` (D=4) | `0.0341` (D=28) | `0.0335` |
| `w=zeta^j` | `0.1880` (D=5) | `0.0349` (D=29) | `0.0316` |
| `yH'/H+x` | `0.1553` (D=6) | `0.0304` (D=30) | `0.0311` |
| `2seg diff` | `0.1249` (D=8) | `0.0158` (D=56) | `0.0160` |
| `2seg product` | `0.1145` (D=8) | `0.0165` (D=56) | `0.0158` |

### 4.4 Root-count identities

Exact checks ran for all 24 variants on `T101,T211`, all 24 on each control
curve, and 8 representative variants on `T1009`.  Every assertion
`C_bucket=Σ_h z_h=Σ_{h,c}Z_{h,c}=Σ_b b(b−1)` and `Z≤R≤2D` passed, with
`N_branch=200,420,2016` on `T101,T211,T1009`.  Summary ranges:

| fixture | `avgR=sumR/N_branch` range | `maxR` vs `2D` | `sumR/(N_branch·2D)` range |
|---|---:|---:|---:|
| T101 | `0.76–1.26` | `3–10` (D=4–9; one branch `R=2D=10` at seg shift) | `0.0456–0.1338` |
| T211 | `0.80–1.14` | `4–8` vs `2D=12–26` | `0.0311–0.0925` |
| T1009 (selected) | `0.93–1.00` | `8` vs `2D=20–40` | `0.0235–0.0483` |

For example `T1009 yH'/H` (`D=11`): `C=932`, `N_branch=2016`,
`maxZ=6`, `maxR=8`, `sumR=2012`, `avgR=1.00`, `sat_frac=0.0454`,
`spurious=1080`; `2seg diff` (`D=20`): `avgR=0.94`, `sat_frac=0.0235`.
Saturation would require `avgR~Θ(D)` and `sat_frac=Θ(1)`, not `O(1)` per
branch.

## 5. Proved vs empirical; stopping verdict

**Proved (algebraic, for the stated variants on smooth prime-order curves,
`D<2n`).**
1. Weighted-residue identity, simple-pole formulas, `H''/H` simple-pole
   identity `H''(x_u)/H'(x_u)=2Σ_{v≠u}1/(x_u−x_v)`, pole-degree formulas and
   gcd cancellation cases (`x_u=0`, zero-sum weights, two-segment
   cancellation) in §1; every variant has rational degree `D=O(n^{1/3})` at
   target `m=⌊n^{1/3}⌋/2` (constant factor at most `~4`).
2. Branch nonvanishing, exact root-count identity, `Z≤R≤2D`,
   `C≤2D·N_branch=O(Dn)`, `C/(nD)≤2Q(n−1)/n=O(1)` (`≈4` primary), and the
   saturation condition.
3. Construction with only public orbit poles/weights in `O~(M)` field ops and
   `O(M log n)` group ops, `O(M)` memory; batch evaluation `O~(M+T)` field
   ops plus `T` scalar multiplications; no hidden preprocessing/table.

**Empirical (exact known-label finite diagnostics; deterministic seed).**
1. On `T101,T211,T1009`, all 24 variants have random-scale `C/n`, decaying
   `C/(nD)` tracking random-pole controls, image fractions near `1-e^{-1}`,
   max buckets `3–7`; no significant excess over 99 random-pole and 999
   permutation controls (Bonferroni over all 72 tests gives `0.504`/`1.000`
   for the smallest raw tails).
2. All exact root identities and `R≤2D` checks pass; `avgR≈1`,
   `sat_frac≈1/(2D)`, far below capacity, on `T101/T211/T1009`; the same
   qualitative behavior holds on all three small control curves (including
   `E17_11` with `n>p` and `Q=3`).
3. The `T1009` sweep confirms `C/(nD)~1/D` tracking controls through
   `D=56`; zero-sum weights only remove the `O` pole and save one degree,
   `yH''/H` does not increase average degree, and products/combinations raise
   `D` by constant factors without raising `C/n`.

**Open / not proved.**  Whether some different explicit rational function
of degree `D=Θ(n^{1/3})` (outside these orbit-pole/weighted/two-segment
families) can factor the translated branch equations and saturate a positive
fraction of their rational-root capacity; finite diagnostics are not a proof
of impossibility for all rational functions or all constructions.  The
present structured family does not do so.

**Stopping rule / verdict.**  Normalized collision energy continues to decay
at the random-control rate `~1/D`, raw `C/n` stays random-scale, and exact
branch-root counts stay `O(1)` per branch.  **Abandon the structured
orbit-pole variants as collision-energy candidates.**  No `O(n^{1/3})`,
cube-root, subpower, or ordinary prime-field ECDLP claim is made.

## 6. Files and reproducibility

* `orbit_pole_variants.py` — self-contained diagnostic script
  (`python orbit_pole_variants.py`; deterministic seed `20261215`;
  runtime `19.91 s` internal / `~20.0 s` wall, under 60 s).
* `orbit_pole_variants_output.txt` — UTF-8 captured output with fixture
  validation, all primary/control tables, exact identity tables, sweep and
  summary.
* `ORBIT_POLE_VARIANTS_OPTION.md` — this note.

Existing workspace files were not modified.

## Audit note (`ORBIT_POLE_VARIANTS_AUDIT.md`)

Math core/deterministic diagnostics/statistics/stopping sound; rerun14.74s
internal/14.87s wall vs19.91s exact; no O(n^(1/3))/ECDLP claim. Corrections:
1. Weighted residue ±y_u w_u not ±w_u.
2. T1009 selected summary: avgR0.93-1.01; maxR5-10 vs2D20-40; sat_frac
   0.0235-0.0504.
3. Weighted C/n range0.692-1.050 (T101 chi(j)=0.692).
4. Ceiling<4 not universal: E17_11 Q=3 bound~5.455.
5. Abstract avgR0.76-1.26/sat0.024-0.134 primary-only; controls avgR0-1.318,
   sat0-0.3295.
6. zeta_for_p rule description inaccurate for safe-prime p-1=2q (p23);
   primary unaffected.
7. zeta^j weight construction needs primitive root/factoring p-1, not O~(M)
   unless public constant; batched inversion wording loose.
8. Control-curve detailed identity rows asserted not printed.
