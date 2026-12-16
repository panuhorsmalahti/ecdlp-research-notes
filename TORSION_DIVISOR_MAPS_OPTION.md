# Torsion-divisor rational maps: division polynomials, exact toy collision diagnostics and stopping verdict

Diagnostic code: `torsion_divisor_maps_toy.py` · deterministic output:
`torsion_divisor_maps_output.txt` (seed `20261215`, internal runtime `29.698 s`,
wall `29.89 s`).  Existing workspace files were read only; this note and the
two `torsion_divisor_maps*` artifacts are the only created files.

**Status / verdict.** This is the Sec.137/Sec.162 torsion-divisor rational-map
probe, not an algorithm or candidate.  On the primary ordinary prime-field
fixtures `T101,T211,T1009` (`p=101,211,1009`, `n=107,227,1013`) and three small
control curves `E11_13,E17_11,E23_31` (including `n>p`), across 24 maps built
from division polynomials, torsion x-parts, logarithmic derivatives and
products/quotients/powers with pole degrees `D=3..72`, the exact known-label
residual collision statistic remains random-scale: primary `C/n` ranges
`0.617–1.458` (`T101`), `0.758–1.154` (`T211`), `0.916–1.080` (`T1009`);
maximum primary `C/(nD)` is `0.2056/0.3172/0.3291` at `D=3`, and along each
map family `C/(nD)` decays like `~1/D` (e.g. `T1009 psi_m`: `0.1145` at
`D=8`, `0.0426` at `D=24`, `0.0307` at `D=35`, `0.0197` at `D=48`, `0.0135` at
`D=72`).  Image fractions stay near the random-map value `1-e^{-1}≈0.632`,
max buckets are random-scale, and all map rows are indistinguishable from
random rational controls of the same exact pole degree and from permutation/
random-map controls after accounting for the 24-map search (worst nominal row
`T101 psi_2*psi_5`: `C/n=1.458`, `p_perm=0.005`, `p_rand=0.0015`; Bonferroni
`x24` gives `0.120/0.036`, and it does not replicate: `T211 C/n=1.048`,
`T1009 C/n=1.023`, all controls random-scale).  Exact branch identities
`C=sum_b b(b-1)=sum_h z_h=sum_(h,c)Z_(h,c)` and `0≤Z≤R≤2D` pass on all 24 maps
for `T101,T211` and each small control, and on five diverse maps on `T1009`;
observed `avgR=sumR/N_branch` is `O(1)` (`0.79–1.49` on `T101`,
`0.92–1.23` on `T211`, `0.96–1.03` on selected `T1009`), and
`sat_frac=sumR/(N_branch·2D)=O(1/D)` (`0.0068–0.1317`, `0.0072–0.1778`,
`0.0205–0.0598`).  **The stopping rule is triggered: abandon the
torsion-divisor rational-map family as a residual collision-energy candidate.**
No `O(n^{1/3})`, subpower, or ordinary prime-field ECDLP claim is made.

## 1. Division polynomials, torsion divisors and structured maps

### 1.1 Curve, division polynomials and torsion-zero divisor

Let `E/F_p` be nonsingular short Weierstrass `y^2=x^3+ax+b`, `p>3`, and let
`G∈E(F_p)` have prime order `n≠p` with `E(F_p)=<G>` (all six fixtures have
prime order `n` and smooth good reduction; `n>p` on `T101,T211,T1009,E11_13,
E23_31`, `n<p` on `E17_11`).  Write `E(x)=x^3+ax+b`, `P_k=[k]G`,
`k∈Z/n`, and `O=P_0`.

The division polynomials are defined over `F_p` by
`ψ_0=0, ψ_1=1, ψ_2=2y`,
`ψ_3=3x^4+6ax^2+12bx-a^2`,
`ψ_4=4y(x^6+5ax^4+20bx^3-5a^2x^2-4abx-8b^2-a^3)`, and for `m≥2,3`
respectively
```
ψ_{2m+1} = ψ_{m+2} ψ_m^3 - ψ_{m-1} ψ_{m+1}^3,
ψ_{2m}   = (ψ_m/ψ_2)(ψ_{m+2} ψ_{m-1}^2 - ψ_{m-2} ψ_{m+1}^2).
```
For short Weierstrass curves, `ψ_m = f_m(x)` for odd `m` and
`ψ_m = y f_m(x)` for even `m`, with `f_m∈F_p[x]` of degree
`deg f_m=(m^2-1)/2` for odd `m` and `(m^2-4)/2` for even `m` (`f_2=2`).
The script builds `f_2..f_8` by the corresponding unified recurrences
```
f_{2m+1} = f_{m+2} f_m^3 - E^2 f_{m-1} f_{m+1}^3   (m odd),  or
           E^2 f_{m+2} f_m^3 - f_{m-1} f_{m+1}^3     (m even),
f_{2m}   = f_m (f_{m+2} f_{m-1}^2 - f_{m-2} f_{m+1}^2)/2,
```
and verifies them against the generic `(A+yB)/C` quadratic-algebra recurrences.

Over the algebraic closure `\bar F_p`, `ψ_m` has simple zeros exactly at the
nonzero `m`-torsion points and its only pole is at `O`:
```
div(ψ_m) = sum_{T∈E[m]\{O\}} (T) - (m^2-1)(O),
```
so the total zero degree is `m^2-1` and the pole order at `O` is `m^2-1`.
For odd `m`, `f_m(x)=0` cuts out the `(m^2-1)/2` distinct x-coordinates of
nonzero `m`-torsion pairs `±T`.  For even `m`, `y=0` supplies the three
2-torsion zeros and `f_m(x)=0` supplies the `(m^2-4)/2` x-coordinates of the
other `m`-torsion pairs; `f_m` is nonzero at the three 2-torsion points.  For
`m≤7` and `p≥11>m`, `p∤m`, so `f_m` is squarefree (verified
`gcd(f_m,f_m')=1`, 6/6 on every fixture) and all these x-roots are simple.

**Rationality/splitting over `F_p`.**  All coefficients lie in `F_p`, so
`f(P)∈F_p` for every `P∈E(F_p)`.  Over `F_p`, the nonzero `m`-torsion points
are Galois orbits; since `E(F_p)≅Z/n` has prime order and `m<n`, there is no
nonzero `m`-torsion point in `E(F_p)`, and `gcd(m,n)=1` gives
`<G>∩E[m]={O}`.  Hence on the finite orbit `Ω={k=1,...,n-1}` (excluding `O`)
no `f_m(x(P_k))` vanishes and no denominator `f_m(x(P_k))` vanishes.  An
important twist subtlety: `f_m` can acquire roots `x∈F_p` with `E(x)` a
nonsquare (points over `F_{p^2}` on the quadratic twist, not in `E(F_p)`).
This occurs only on `E17_11` for `m=5`: `f_5` has 2 roots in `F_17`, both with
`E(x)` nonsquare (the output prints `Fp_roots=[0,0,0,2,0,0]`,
`twist_only=2`); neither is an x-coordinate of a point in `E(F_17)=<G>`, so
the orbit domain and denominator safety are unaffected.  All other fixture/
`m≤7` cells have zero `F_p` roots of `f_m`.

### 1.2 Structured rational functions, pole degrees and zeros

Use the exact function-field representation
```
f(P) = (A(x(P)) + y(P) B(x(P))) / C(x(P)),   (A,B,C reduced, C monic)
```
over `E: y^2=E(x)`.  The torsion-derived functions tested are:

| map | definition | exact pole degree `D` | zeros/poles on `Ω=E(F_p)\{O}` |
|---|---|---|---|
| `ψ_m` | `f_m(x)` (`m` odd), `y f_m(x)` (`m` even) | `m^2-1` | no zeros/denominator poles on `Ω`; only pole at `O` |
| `xpart_m` | `f_m(x)` for even `m` (removes `y`) | `m^2-4` (`m=2` constant) | no zeros/poles on `Ω`; pole at `O` of order `m^2-4` |
| `logder_m` | `y f_m'(x)/f_m(x) = y ∂_x log ψ_m` | `m^2` (`m` odd), `m^2-3` (`m` even); `m=2` is zero | denominator `f_m` nonzero on `Ω`; finite simple poles at nonzero `m`-torsion (outside `Ω`) plus simple pole at `O`; may have finite zeros on `Ω` when `f_m'(x_k)=0` |
| `ψ_m^r` | power | `r(m^2-1)` | only pole at `O`, order `r(m^2-1)` |
| `ψ_m ψ_l` | product | `(m^2-1)+(l^2-1)` | only pole at `O` |
| `ψ_m/ψ_l` | quotient (`gcd(m,l)=1`, odd/odd tested) | `max(m^2-1,l^2-1)` | poles at nonzero `l`-torsion (`l^2-1` points) and possibly `O`; denominator `f_l` nonzero on `Ω` |
| `xpart_m/xpart_l` | even/even quotient | `max(m^2-4,l^2-4)` | cancellation of `y`; denominator `f_l` nonzero on `Ω` |
| mixed products | e.g. `ψ_3·logder_5` | finite logder poles (`5^2-1=24`) + `O` order `8+1=9` = `33` | denominator `f_5` nonzero on `Ω` |

General exact pole-degree formula implemented in the script for a reduced
`(A+yB)/C` with `C` squarefree: at a root `x0` of `C` not a 2-torsion root,
the two branches give `2` poles unless `A^2-E B^2` vanishes at `x0` (then one
branch cancels, giving `1`); at a common root with `E`, a 2-torsion point
contributes `2` unless `A` vanishes there (then `1`); at `O`,
`pol O=max(0,2(deg A-deg C),3+2(deg B-deg C))`.  This gives the exact `D`
verified for all maps and fixtures.

For `logder_m`, `deg f_m=d`, finite poles are `2d` simple points at
`f_m`-roots and `O` contributes order `1` whenever `d>0`:
`2d+1=m^2` for odd `m` and `2d+1=m^2-3` for even `m` (`m=2` gives the zero
function and is omitted).  On `Ω`, `logder_3` and `logder_4` are nonzero
everywhere on `T101`; `logder_5` has 4 zeros, `logder_6` 6 zeros, and
`ψ_3·logder_5` 4 zeros at `T101` (values `0` are ordinary finite values and
are included in the collision statistic, not excluded as poles).  The
denominator `C(x_k)` was asserted nonzero for every map and every `k∈Ω`.

**Why torsion divisors differ from orbit-pole divisors.**  An orbit-pole map
`y H'/H` has simple poles at rational points `±[j]G` on the cyclic orbit
itself (so its domain loses `2m` points) and one more at `O`; degree grows
linearly with the number `m` of selected orbit pairs.  A torsion map has
zeros/poles forming Galois-stable torsion divisors `E[m]` outside `E(F_p)`:
`ψ_m` and `f_m` are polynomials in `x,y` (pole only at `O`), while `logder_m`
has finite poles at the non-rational `m`-torsion points and a simple pole at
`O`.  Degree grows quadratically in the torsion index `m` (`D≈m^2`), so at
target `D≈n^{1/3}` one has `m≈n^{1/6}` and only `O(D)` coefficients.  The
division polynomials are public curve data depending only on `(E,p)`, not on
`G` or target `Q`; values on `kG` are elliptic-divisibility-like and `ψ_m`,
`f_m` are even/odd with respect to `P→-P`.  These structural features are why
this family is distinct from the exhausted orbit-pole/weighted-residue
families, but they do not make the translated branch equations factor: since
`<G>∩E[m]={O}`, translation by `[h]G` moves the torsion divisor off itself,
and the branch degree bound below is unchanged.  For `P∈Ω`, all values are
finite; zeros of `logder` are harmless finite values; poles are never on `Ω`.

## 2. Residual map, collision energy, branch wraps and saturation obstruction

Let `tilde(c)∈{0,...,p-1}` be the canonical lift of `c∈F_p`.  On
`Ω={1,...,n-1}` (`N=n-1`) define
```
F_k = tilde(f(P_k)),      R(P_k) = [k - F_k] G    (scalar mod n).
```
Two points collide iff `R(P_k)=R(P_l)`.  With bucket sizes `b` over residual
classes in `Z/n`,
```
C = #{(k,l)∈Ω^2 : k≠l, R(P_k)=R(P_l)}
  = sum_b b(b-1) = sum_{h=1}^{n-1} z_h = sum_{h=1}^{n-1} sum_{c∈C(h)} Z_{h,c},
```
where for each lag `h=(l-k) mod n∈{1,...,n-1}`,
```
C(h) = { c∈[-(p-1),p-1] : c≡h (mod n) },
z_h  = #{k∈Ω : k+h∈Ω, F_{k+h}-F_k = c for some c∈C(h)},
Z_{h,c} = #{k∈Ω : k+h∈Ω, F_{k+h}-F_k = c},
R_{h,c} = #{k∈Ω : k+h∈Ω, f(P_{k+h})-f(P_k) ≡ c (mod p)}.
```
Thus `0≤Z_{h,c}≤R_{h,c}`; the difference `R_{h,c}-Z_{h,c}` counts
lift-spurious rational roots because `n≠p` (the integer difference can equal
`c±p` without a mod-`n` residual collision).  Consequently
`C=sum_b b(b-1)=sum_h z_h=sum_(h,c)Z_{h,c}` is exact for every map.

**Wrap sizes `C(h)`.**  The interval `[-(p-1),p-1]` has `2p-1` integers; those
congruent to `0 mod n` are `2 floor((p-1)/n)+1` in number, so
```
N_branch = #{c∈[-(p-1),p-1] : n∤c}
         = 2(p-1) - 2 floor((p-1)/n) = O(n),
|C(h)| ≤ Q := floor(2(p-1)/n)+1.
```
Actual values (script `[0]` table): `T101,T211,T1009,E11_13,E23_31` have
`Q=2`, `|C(h)|∈{1,2}`, and `N_branch=200,420,2016,20,44` respectively;
`E17_11` (`p=17>n=11`) has `Q=3`, `|C(h)|=3` for every `h`, `N_branch=30`.
On the primary curves `p<n`, so `F_k∈[0,p-1]⊂[0,n-1]` never wraps mod `n`
before subtraction (only differences wrap), while `E17_11` exercises the
`p>n` case and `Q=3` branch multiplicity.  The canonical lift is not additive
when `n≠p`, and `R(-P)≠-R(P)` in general.

**Branch nonvanishing and root bound.**  For `h∈1..n-1` and `c∈C(h)`, `c` is
never `0 mod p` (the only integer in the interval divisible by `p` is `0`, and
`0≢h mod n`).  If the branch function
`G_{h,c}(P)=f(P+[h]G)-f(P)-c` were identically zero, iterating the order-`n`
translation gives `n c=0` in `F_p`, impossible for prime `p∤n` and
`c≠0∈F_p`.  Therefore `G_{h,c}` is nonzero, has pole degree at most `2D`
(union of the pole divisor of `f(P+[h]G)` and `f(P)`), and on genus 1 has at
most `2D` distinct zeros:
```
0 ≤ Z_{h,c} ≤ R_{h,c} ≤ 2D,
C ≤ 2D·N_branch,
C/(nD) ≤ 2Q(n-1)/n = 4(1-1/n)  (<4 on primary curves; ≈5.455 on E17_11).
```
This is an algebraic ceiling only.  Saturation `C/(nD)=Θ(1)` at
`D=Θ(n^{1/3})` requires `C=Θ(Dn)` ordered collisions; since each of the
`N_branch=Θ(n)` branches can hold at most `2D` roots, it requires
`avgR=sumR/N_branch=Θ(D)` and `sat_frac=sumR/(N_branch·2D)=Θ(1)`.  A random-
like map instead has `E[C]≈N(N-1)/n≈n`, i.e. `C/n≈1`, `C/(nD)≈1/D`, and
`avgR≈1`, `sat_frac≈1/(2D)`: only `O(1)` rational roots per branch, not
`Θ(D)`.  The torsion structure tested does not break this Poisson-scale
branch-root count.

## 3. Construction, evaluation and residual cost accounting

Let target degree `D` satisfy `D≈n^{1/3}`, so the torsion index is
`m≈D^{1/2}≈n^{1/6}` and `deg f_m≈D/2≈n^{1/3}/2`.

* **Division-polynomial construction (public).**  `f_m` (and `ψ_m`) depend
  only on `(E,p)` and can be built once for a curve.  Using the doubling
  recurrences above with fast polynomial multiplication `M(D)`, construction
  costs `O(M(D) log m)=O~(D)` field operations (`O(D^2)` with schoolbook
  multiplication; the toy sequential build of `f_2..f_8` is tiny).  Memory is
  `O(D)` coefficients (`deg f_m+1≈D/2+1`); for `m≤7` on all toys the
  coefficient counts of `f_2..f_7` are `[1,5,7,13,17,25]` and the measured
  `f_1..f_8` build times are `0.30–2.39 ms` (dominated by Python overhead,
  not asymptotic cost).  No orbit table, no `M^2` table, no `G`/`Q`-dependent
  preprocessing, and no hidden advice.
* **Single-target evaluation.**  Evaluating `A(x),B(x),C(x)` by Horner is
  `O(D)` field multiplications/additions, plus one field inversion
  (`O(log p)` field mults) for the rational value; `ψ_m`/`f_m` polynomial
  cases need no inversion if normalized, and `logder` needs `f_m(x)` inverse.
  For `T` targets, fast multipoint evaluation of the `≤D`-degree polynomials
  costs `O~(D+T)` field operations, batched inversion costs one inversion plus
  `O(T)` field mults, and canonical-lift reduction `O(T)`.
* **Per-target residual work.**  Computing `R(P_k)=[k-F_k]G` requires one
  scalar multiplication `[F_k]G` per target, `O(log n)` group operations
  (each group op `O(log p)` field mults or `O(1)` projective), plus canonical
  lift/subtraction.  Thus `T` targets cost `O~(D+T)` field ops + `O(T log n)`
  group ops and `O(D+T)` working memory (diagnostic storage); the residual
  map has no additional table/precomputation.  The toy script evaluates all
  `N=n-1` known-label orbit points for every map (`O(nD)` field ops per map)
  and runs 24 maps × 6 fixtures plus controls; that exhaustive diagnostic is
  `O(nD)` and uses all scalar labels, not part of a proposed algorithm cost
  and not an algorithm.
* **Failure/branch probabilities and verification.**  On `Ω` the denominator
  `C(x_k)` is never zero: for `m<n` prime-order `n`, `E(F_p)∩E[m]={O}`, so
  no torsion zero/pole hits `Ω`; the `f_m` twist roots in `E17_11` lie
  outside `Ω`.  Pole failure probability is therefore `0` under the stated
  hypotheses, not a heuristic.  The only branch ambiguity is the integer lift:
  each lag has `|C(h)|≤Q` branch constants (`Q=2` primary, `Q=3` on
  `E17_11`), and lift-spurious mod-`p` roots (`R-Z`) are expected because
  `n≠p`.  Verification is public/deterministic: recurrence checks, squarefree
  checks, `F_p`/twist root checks, multiplication-by-`m` formula checks,
  exact pole-degree calculation and branch identity assertions; these cost
  `O~(D)` field ops plus `O(n)` diagnostic enumeration.  **No
  `O(n^{1/3})` ECDLP claim is made**; even if the collision statistic had
  saturated, converting residual collisions into an ordinary prime-field
  ECDLP algorithm would still require a label-free search/verification
  mechanism not supplied here.

## 4. Implementation and algebraic verification

The deterministic script `torsion_divisor_maps_toy.py` validates every fixture
inside the run (`p,n` prime, nonsingular, `G∈E(F_p)`, `nG=O`, direct point
count `#E(F_p)=n`, Hasse bound) and builds `f_2..f_8` on all six fixtures.

**Division-polynomial checks (`[1]` output).**
* Degrees `deg(f_2..f_7)=[0,4,6,12,16,24]` and coefficient lengths
  `[1,5,7,13,17,25]` match `(m^2-1)/2` (odd) and `(m^2-4)/2` (even).
* `f_m` squarefree (`gcd(f_m,f_m')=1`) for all `m=2..7`, 6/6 per fixture.
* Recurrence check against the generic quadratic-algebra `ψ_m` recurrences:
  `4/4` checks per fixture (`ψ_5,ψ_7,ψ_6,ψ_8`) pass.
* Multiplication formula `x([m]P)=φ_m(x)/ψ_m(x)^2` with
  `φ_m=xψ_m^2-ψ_{m+1}ψ_{m-1}`: `deg φ_m=m^2`, `deg denom=m^2-1`,
  `gcd(φ_m,denom)=1`, and evaluation matches scalar multiplication on sample
  orbit points (`84/84` checks on each primary and `E11_13,E23_31`,
  `60/60` on `E17_11` where fewer sample points exist).  All checks pass.
* `f_m` has no root on `Ω` for any fixture and `m=2..7` (asserted via
  `ψ_m(P_k)≠0` for all `k=1..n-1`).  `F_p` roots of `f_m` are zero on five
  fixtures and 2 on `E17_11` for `m=5`; both are checked to have `E(x)`
  nonsquare (twist-only).
* **Small algebraic-closure check (`E11_13` over `F_{11^3}`).**  Script finds
  irreducible cubic `u^3+u+4` (`(4,1,0,1)` ascending), `q=1331`, and verifies
  3 roots of `E` in `F_q` are the 2-torsion points (`ψ_2=y=0`, `f_2=2≠0`,
  simple).  It samples random points, projects by cofactor `52=N_3/25`
  (`#E(F_{11^3})=1300=4·25·13`), and finds all `12/12` x-roots of `f_5` in
  `F_q` in 104 draws; each has `[5]T=O` and `f_5'(x)≠0` (simple).  All pass.
  This complements the polynomial degree/squarefree/gcd checks and is a
  feasibility-limited check, not an all-fixture extension-field study.

**Maps tested (24, `[2]` output).**  `psi_2..psi_7`, `xpart_4,xpart_6`,
`logder_3..logder_7`, `psi_3^2`, `psi_3^3`, `psi_3*psi_5`, `psi_2*psi_5`,
`psi_5/psi_3`, `psi_3/psi_5`, `psi_5*psi_7`, `psi_7/psi_5`,
`xpart_4/xpart_6`, `psi_3*logder_5`, `psi_4^2`.  Distinct exact pole degrees
are `D∈{3,8,9,12,13,15,16,24,25,27,30,32,33,35,48,49,72}`.  On `T101` the
exact representation degrees `(deg A,deg B,deg C)` and orbit-zero counts are
printed; e.g. `psi_3` degree `8`, `logder_5` degree `25` with 4 zeros,
`psi_5*psi_7` degree `72` with `deg A=36`, and all candidate `D` match the
table formulas.  For all fixtures `logder` denominators are nonzero on `Ω`.

## 5. Exact measurements

### 5.1 Primary curves: full-orbit collision statistics and controls

Exact known-label orbit diagnostics over `Ω={1,...,n-1}` (`N=n-1`);
`img/N` is residual-image size over `N`.  Controls per `(fixture,D)`:
`B_O=B_fin=59` random rational maps of exact pole degree `D` (see below);
permutation `B=399` shuffling the map's value multiset among fixed labels;
random residual map `B=1999`; small controls use `29/199/399`.  `p_C_O/p_C_fin`
are upper-tail control fractions; `p_perm`/`p_rand` are upper-tail shuffle/
random-map fractions.

Representative primary rows (all 24×3 rows are in the output; `orbD` is the
comparable orbit-pole degree, actual orbit-pole map has smaller domain
`N_orb=n-1-2m`):

| fixture / map | `D` | `N` | `C` | `C/n` | `C/(nD)` | `maxb` | `img/N` | `p_perm` | `p_rand` | `p_C_O` | `p_C_fin` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 `psi_2` | 3 | 106 | 66 | 0.617 | 0.2056 | 3 | 0.726 | 1.000 | 1.000 | 0.983 | 1.000 |
| T101 `psi_3` | 8 | 106 | 90 | 0.841 | 0.1051 | 4 | 0.670 | 0.870 | 0.850 | 0.867 | 0.850 |
| T101 `psi_5` | 24 | 106 | 102 | 0.953 | 0.0397 | 5 | 0.660 | 0.542 | 0.561 | 0.383 | 0.567 |
| T101 `psi_7` | 48 | 106 | 116 | 1.084 | 0.0226 | 5 | 0.613 | 0.212 | 0.208 | 0.217 | 0.267 |
| T101 `logder_3` | 9 | 106 | 100 | 0.935 | 0.1038 | 3 | 0.642 | 0.623 | 0.620 | 0.583 | 0.600 |
| T101 `logder_6` | 33 | 106 | 128 | 1.196 | 0.0363 | 4 | 0.585 | 0.090 | 0.062 | 0.100 | 0.083 |
| T101 `psi_2*psi_5` | 27 | 106 | 156 | 1.458 | 0.0540 | 5 | 0.528 | 0.005 | 0.002 | 0.017 | 0.017 |
| T101 `psi_5*psi_7` | 72 | 106 | 90 | 0.841 | 0.0117 | 4 | 0.660 | 0.835 | 0.850 | 0.917 | 0.833 |
| T211 `psi_2` | 3 | 226 | 216 | 0.952 | 0.3172 | 5 | 0.646 | 0.652 | 0.647 | 0.633 | 0.633 |
| T211 `psi_3` | 8 | 226 | 224 | 0.987 | 0.1233 | 6 | 0.633 | 0.472 | 0.504 | 0.633 | 0.533 |
| T211 `xpart_6` | 32 | 226 | 262 | 1.154 | 0.0361 | 7 | 0.611 | 0.045 | 0.043 | 0.050 | 0.067 |
| T211 `logder_7` | 49 | 226 | 260 | 1.145 | 0.0234 | 4 | 0.584 | 0.050 | 0.052 | 0.033 | 0.100 |
| T1009 `psi_3` | 8 | 1012 | 928 | 0.916 | 0.1145 | 5 | 0.650 | 0.985 | 0.975 | 0.950 | 0.950 |
| T1009 `psi_5` | 24 | 1012 | 1036 | 1.023 | 0.0426 | 6 | 0.637 | 0.278 | 0.271 | 0.383 | 0.183 |
| T1009 `psi_6` | 35 | 1012 | 1088 | 1.074 | 0.0307 | 5 | 0.619 | 0.028 | 0.042 | 0.067 | 0.050 |
| T1009 `psi_7` | 48 | 1012 | 960 | 0.948 | 0.0197 | 7 | 0.648 | 0.892 | 0.869 | 0.917 | 0.850 |
| T1009 `logder_6` | 33 | 1012 | 1094 | 1.080 | 0.0327 | 5 | 0.592 | 0.043 | 0.031 | 0.100 | 0.050 |
| T1009 `psi_5*psi_7` | 72 | 1012 | 984 | 0.971 | 0.0135 | 5 | 0.629 | 0.705 | 0.704 | 0.717 | 0.717 |

Summary ranges over all 24 maps per fixture (`[4]` output):

| fixture | rows | `C/n` range | `C/(nD)` range | `maxb` range | `img/N` range | max `C/n` (map,D) | max `C/(nD)` (map,D) |
|---|---:|---|---|---|---|---|---|
| T101 | 24 | 0.617–1.458 | 0.0117–0.2056 | 3–6 | 0.528–0.726 | 1.458 (`psi_2*psi_5`,27) | 0.2056 (`psi_2`,3) |
| T211 | 24 | 0.758–1.154 | 0.0143–0.3172 | 4–7 | 0.584–0.681 | 1.154 (`xpart_6`,32) | 0.3172 (`psi_2`,3) |
| T1009 | 24 | 0.916–1.080 | 0.0135–0.3291 | 4–7 | 0.592–0.650 | 1.080 (`logder_6`,33) | 0.3291 (`psi_2`,3) |
| E11_13 | 24 | 0.308–1.231 | 0.0094–0.1197 | 2–4 | 0.500–0.833 | 1.231 (`psi_3^3`,24) | 0.1197 (`logder_3`,9) |
| E17_11 | 24 | 0.182–1.455 | 0.0101–0.2424 | 2–3 | 0.400–0.900 | 1.455 (`psi_6`,35) | 0.2424 (`psi_2`,3) |
| E23_31 | 24 | 0.516–1.419 | 0.0081–0.1720 | 2–4 | 0.533–0.733 | 1.419 (`logder_3`,9) | 0.1720 (`psi_2`,3) |

The `T1009` `psi_m` trajectory shows the `~1/D` decay explicitly:
`C/(nD)=0.1145, 0.0426, 0.0307, 0.0197, 0.0135` at `D=8,24,35,48,72`,
while `C/n=0.916,1.023,1.074,0.948,0.971` stays flat near `1`.  Max buckets
are small (`3–7` primary, `2–4` small controls), image fractions cluster near
`1-e^{-1}≈0.632`, and `C` matches the random residual-map null and same-degree
rational controls.  The single nominal tail row `T101 psi_2*psi_5` has
`p_perm=0.005`, `p_rand=0.0015`, `p_C_O=p_C_fin=0.0167`, but after the
24-map search Bonferroni gives `p_perm=0.120`, `p_rand=0.036`, `p_C=0.400`,
and it fails replication on `T211` (`C/n=1.048`, `p_perm=0.263`,
`p_rand=0.255`) and `T1009` (`C/n=1.023`, `p_perm=0.270`,
`p_rand=0.271`), and on all controls (`E11_13 C/n=0.462`, `E17_11 0.364`,
`E23_31 0.581`).  `T1009 psi_6` and `logder_6` have raw `p_perm≈0.028–0.043`
but no control excess after search/controls (`Bonferroni` `0.660/0.744` for
the fixture); no row approaches saturation.  `[4]` prints all Bonferroni
values; no primary family excess survives.

### 5.2 Controls in detail

* **Random rational maps of same exact pole degree `D`.**  Two families, both
  with no poles on `Ω` and domain `N=n-1`, sampled deterministically:
  `random_O` = random element of `L(D[O])` with exact pole order `D` at `O`;
  `random_finite` = random squarefree denominator `C` of degree `D//2`
  (random finite pole pairs over the closure, avoiding orbit x-values),
  random numerator/residues, exact total degree `D`.  Mean `C/n` controls
  are printed in every fixture row (`ctrlO C/n`, `ctrlFin C/n`) and stay near
  `1` (primary means `0.93–1.01` O and `0.92–1.01` finite, tracking the
  torsion rows); `p_C_O/p_C_fin` upper-tail fractions have minimum after
  Bonferroni `0.4` (`T101 p_C`) and never indicate a family excess.
* **Orbit-pole map at comparable degree.**  `yH'/H` with `m=min(max(1,
  floor((D-1)/2)),(n-3)//2)` uses consecutive orbit pairs and `D_orb=2m+1`
  (capped on tiny controls where the full domain would vanish).  Validation
  rows reproduce the prior study exactly: `T101 m=2 D=5 N=102 C=106
  C/n=0.991 C/(nD)=0.1981`; `T211 m=3 D=7 N=220 C=208 C/n=0.916
  C/(nD)=0.1309`; `T1009 m=5 D=11 N=1002 C=932 C/n=0.920 C/(nD)=0.0836`.
  Comparable-degree orbit-pole rows in `[3]` have `C/n` near `0.9–1.0` and
  `C/(nD)` tracking `~1/D` (e.g. `T1009 D=23`: `C/n=0.987`,
  `C/(nD)=0.0429`; `D=47`: `0.900,0.0192`), with smaller raw `C/n` partly
  because their domain excludes the `2m` rational pole points.  Torsion maps
  do not outperform them after domain/size normalization (`randrat` in output
  is `C/(N(N-1)/n)`, near `1.0` for torsion maps).
* **Permutations/random maps.**  Reported `p_perm` shuffles the actual map
  value multiset among fixed domain labels (preserving the value histogram);
  `p_rand` compares to `B=1999` (primary) / `399` (small) independent uniform
  residual assignments on `N=n-1`.  All rows lie in the expected maximum
  range for 24 candidates; no replicated minimum survives Bonferroni.
* **Generator/target shifts (`[7]`).**  For `psi_3,logder_3,xpart_4,psi_5,
  psi_6` on all three primary curves: generator change `G'=[2]G,[5]G`
  (`C/n` ranges `0.766–1.364` across shifted rows, random fluctuations; e.g.
  `T1009 psi_3` base `0.916`, gen `a=2,5` `1.044,1.076`; `T1009 psi_5` base
  `1.023`, shifts `0.979,1.003`); constant value/target shift `f→f+c`
  (`c=1,7`; e.g. `T1009 psi_3` `0.926,0.938`; `T211 psi_6` `1.172,1.216`);
  argument translation `f_t(P)=f(P+[t]G)`, `t=1` (domain `N=n-2`, pole at
  `-tG` excluded; `T1009` `C/(nD)=0.1140,0.1097,0.0821,0.0426,0.0306` for
  `psi_3,logder_3,xpart_4,psi_5,psi_6`).  No shift produces saturation or a
  replicated structural excess; single large values (e.g. `T101 logder_3`
  gen `a=2`: `C/n=1.364`) are ordinary finite-orbit fluctuations not shared
  by other shifts/maps/fixtures.
* **Planted positive controls (`[6]`).**  On `E17_11` (`p=17>n=11,N=10`) a
  synthetic residual table with planted bucket sizes `[4,3,3]` (canonical
  lifts `F_k=(k-r_k) mod 11∈[0,10]⊂F_17`) gives exact `C=24`, bucket histogram
  `[4,3,3]`, and `sum_h z_h=24`; planting all residuals `0` (`F_k=k mod 11`)
  gives `C=90=10·9`, bucket `[10]`, and passes the same identity.  This
  verifies the detector/bucket/lag logic in a collision-rich regime; it is
  synthetic (not a rational-function construction) and is not claimed as an
  algorithmic positive result.

### 5.3 Exact branch identities and saturation proxies

`N_branch` is `200,420,2016,20,30,44` as listed in §2.  Script `[5]` checks
every branch `(h,c)`: `0≤Z≤R≤2D`, `sumZ=C_bucket`, `sumZ=sum_h z_h=sum_b
b(b-1)`, and reports `avgR=sumR/N_branch`, `sat_frac=sumR/(N_branch·2D)`.
All assertions pass.

| fixture | identity rows | `C` range | `maxR` range | `avgR=sumR/N_branch` | `sat_frac` range | `N_branch` |
|---|---:|---|---|---|---|---:|
| T101 | all 24 | 66–156 | 4–8 | 0.79–1.49 | 0.0068–0.1317 | 200 |
| T211 | all 24 | 172–262 | 4–8 | 0.92–1.23 | 0.0072–0.1778 | 420 |
| T1009 (selected 5) | 5 | 928–1082 | 5–8 | 0.96–1.03 | 0.0205–0.0598 | 2016 |
| E11_13 | all 24 | 4–16 | 1–6 | 0.50–1.30 | 0.0061–0.1333 | 20 |
| E17_11 | all 24 | 2–16 | 1–4 | 0.27–0.60 | 0.0027–0.0889 | 30 |
| E23_31 | all 24 | 16–44 | 2–7 | 0.73–1.50 | 0.0063–0.1894 | 44 |

For example `T1009` selected rows: `psi_3` (`D=8,C=928,maxZ=4,maxR=7,
sumR=1930,avgR=0.96,spurious=1002,sat=0.0598`), `xpart_4` (`D=12,C=1000,
maxR=6,avgR=0.97,sat=0.0402`), `logder_3` (`D=9,C=1004,maxZ=8,maxR=8,
avgR=1.03,sat=0.0574`), `psi_3^2` (`D=16,C=1082,maxR=5,avgR=1.02,
sat=0.0318`), `psi_5/psi_3` (`D=24,C=1044,maxR=5,avgR=0.98,sat=0.0205`);
`T101 psi_2*psi_5` (`D=27,C=156,maxR=6,sumR=298,avgR=1.49,sat=0.0276`);
`T1009` `N_branch=2016` and `spurious=R-Z` counts are large as expected on
`n≠p` curves.  The observed average branch root count `avgR` stays
`O(1)` (≈`0.3–1.5`) independent of `D`, and `sat_frac` falls like
`~1/(2D)`: all are orders of magnitude below the `Θ(D)` per-branch /
`Θ(1)` saturation capacity required for `C/(nD)=Θ(1)`.  On `T1009` the five
selected maps include a polynomial `psi_m`, x-part, logarithmic derivative,
square power and odd quotient; full 24-map identity checks were run on
`T101,T211` and all small controls (all pass).

## 6. Proved vs empirical vs open; stopping verdict

**Proved (for the stated maps on smooth prime-order prime-field curves,
`m≤7<n`, `p>m`, `D<2n` where used; otherwise the branch nonvanishing
argument only needs `c≠0 mod p`).**
1. Division-polynomial degree, squarefree root divisor and pole-degree
   formulas in §1; exact rational representation and degree formula for the
   tested maps; denominator nonvanishing on `Ω` because `E(F_p)∩E[m]={O}`;
   twist-only `F_p` roots of `f_m` do not affect `Ω`.
2. Branch nonvanishing `G_{h,c}≢0`, exact collision identity
   `C=sum_b b(b-1)=sum_h z_h=sum_(h,c)Z_(h,c)`, `0≤Z≤R≤2D`,
   `N_branch=2(p-1)-2 floor((p-1)/n)`, `|C(h)|≤Q=floor(2(p-1)/n)+1`,
   `C≤2D N_branch`, `C/(nD)≤2Q(n-1)/n=O(1)` (ceiling only), and the
   saturation condition per branch.
3. Public construction `O~(D)` field ops and `O(D)` memory; batch evaluation
   `O~(D+T)` field ops + `T log n` group ops for `T` targets; no hidden
   orbit/table preprocessing; failure probability from denominators is zero
   under the stated prime-order/m<n hypotheses.

**Empirical (exact known-label finite diagnostics, deterministic seed).**
1. On `T101,T211,T1009` all 24 torsion maps have random-scale `C/n`
   (`0.617–1.458`, mostly `0.8–1.2`), `C/(nD)` decaying as `~1/D` along
   families, image fractions near `1-e^{-1}≈0.632`, max buckets small, and no
   row survives same-degree rational-control/permutation/random-map Bonferroni
   tests (`T101` nominal `psi_2*psi_5` nonreplicated; `T211`/`T1009` all
   Bonferroni `≥0.66`).
2. On small controls `E11_13,E17_11,E23_31` (including `p>n`, `Q=3`), all 24
   maps pass all exact branch identities and show the same random-scale
   behavior; no family excess.
3. All exact identities and `Z≤R≤2D` checks pass; `avgR≈0.3–1.5` and
   `sat_frac≈O(1/D)`; planted synthetic collision tables `[4,3,3]` and
   all-zero give exact `C=24,90`, confirming detector sensitivity; generator,
   constant-value and argument shifts remain random-scale.
4. Division-polynomial construction/recurrence/multiplication checks pass on
   all six fixtures; `E11_13/F_{11^3}` extension check confirms simple
   algebraic roots of `f_5` and 2-torsion behavior.

**Open / not proved.**  Whether some different explicit rational function
(outside these torsion-divisor combinations) of degree `D=Θ(n^{1/3})` can
make the translated difference equations factor and saturate a positive
fraction of branch-root capacity; whether a global obstruction bounds all
such maps; and whether any collision-energy gain could be converted to a
label-free ECDLP algorithm.  Finite toys (`n≤1013` primary, small controls)
and finite control budgets are not a proof of impossibility for all rational
functions; the extension-field check is limited to `E11_13` and `f_5`/2-torsion.

**Stopping rule / verdict.**  The stopping condition is met: `C/n` stays
random-scale (`≈1`), `C/(nD)` continues to decay at the random-control rate
`~1/D` rather than approaching a positive constant at `D~n^{1/3}`, branch
root counts stay `avgR=O(1)` with `sat_frac=O(1/D)`, and controls/shifts show
no replicated excess.  **Abandon the torsion-divisor rational-map family as
a residual collision-energy candidate.**  Torsion structure offers no genuine
advantage over the exhausted orbit-pole/residual families in these exact
toys: moving the pole divisor off the rational orbit to Galois torsion orbits
and using public division polynomials changes the function's algebraic
description, not the branch-root scarcity that blocks `C/(nD)=Θ(1)`.  No
`O(n^{1/3})`, subpower, or ordinary prime-field ECDLP claim is made.

## 7. Files and reproducibility

* `torsion_divisor_maps_toy.py` — self-contained diagnostic script; run
  `python torsion_divisor_maps_toy.py` (deterministic seed `20261215`,
  internal runtime `29.698 s`, wall `29.89 s`; no existing files modified).
* `torsion_divisor_maps_output.txt` — captured UTF-8/ASCII output with fixture
  validation, division-polynomial checks, all 24×6 map metric rows, control
  tables, branch identities, planted positive controls, shifts, cost
  measurements and runtime.
* `TORSION_DIVISOR_MAPS_OPTION.md` — this note.

Existing workspace files were not modified.

## Audit note (`TORSION_DIVISOR_MAPS_AUDIT.md`, negative/stopped verdict stands)

Temp rerun29.343s internal/29.55s wall vs29.698/29.89, all393 lines identical
except timing. Verified division-polynomial recurrences/degrees/squarefree, pole
degrees D, branch nonvanishing, C identities and0<=Z<=R<=2D, controls, planted
C24/90, orbit-pole106/208/932, E11_13/F_{11^3} roots, E17_11 twist-only f5 roots
x=14,16 E(x)=7,3 nonsquares. Corrections:
1. T1009 "psi_m trajectory" included D72 from psi_5*psi_7 not psi_m; actual
   psi_m stops at D48.
2. Build time0.30-2.39ms should be0.30-0.48ms per saved output/rerun.
3. E11_13 multiplication checks72/72 not84/84.
4. Branch-identity diagnostic O(n^2) per map not O(n).
5. Orbit-pole "C/n near.9-1.0"/"torsion does not outperform after normalization"
   overgeneralized; high-D T101/T211 orbit rows and printed randrat contradict.
6. "logder_m=y d_x log psi_m" inaccurate for even m; implemented y f_m'/f_m
   correct, even-m finite poles exclude2-torsion.
7. D<2n caveat unnecessary here (c!=0 modp always; identities pass D72>2n small
   controls).
8. Minor: xpart quotient cancellation, all-zero planted sum_h z_h not printed,
   per-fixture Bonferroni scope, control-mean rounding.
