# C10 — Anisotropic top-digit isolation to eliminate the center scan

**Date:** 16 December 2026
**Task:** C10-3, Idea 3 of `CODEX_NEXT_IDEAS_10.md` (lines 435–500)
**Sources:** Zhang EC preprint §4.2, §6.3, §9, Lemma 4.1, Lemma 6.1/6.3, Prop. 8.1, §10; `RESEARCH_LOG.md` §301.
**Deliverables:** this file, `c10_anisotropic_topdigit_toy.py`, `c10_anisotropic_topdigit_output.txt` (runtime 1.728 s, deterministic).

**Verdict in one paragraph.** Center-only elimination is mathematically feasible: with one weighted top digit `x_p` of weight `alpha = w^2 > 1`, one can cover `[0,r)` with `L=O(poly(a))` and even `L=2` regions of width `< r`, with `J/J_*` as small as `~1.18` at 256-bit parameters. Coverage, injectivity modulo `r`, ball/sphere witness support, prefix extraction and nonmembership all hold in exact toy tests (111/111 scheme instances pass). But this is not a free win. Aggressive center elimination costs `J/J_* > 1`, propagates into the scalar/top table period, interpolation degree `K` and sum dimension, and loses on total query count to a properly tuned unweighted/range-tiled baseline. In ball mode the lower-digit prefix extraction (`O(a sqrt(J))` calls) already dominates the center scan (`<= B` centers), so eliminating centers saves at most `~B/(a sqrt(J_*)) ~ a^{-3/2}` of the queries (<1.7% at 256-bit parameters), while the best weighted center reduction either matches or slightly beats the *published conservative* baseline only by retuning `J` and digit dimension, and is worse than the like-for-like range-tiled baseline. In sphere-scan mode weighted centers cut sphere calls by `~B` (`~2.7e4x` at 256-bit), but Idea 1 (ball aggregation) already removes the much larger radius scan `J_* ~ 2^{34.09}` and subsumes that gain. All changes are hidden factors `D_* = 2^{O(sqrt n)}`; the leading constant `sqrt(12)` is unchanged. No `O(n^{1/3})` or ECDLP claim is made.

---

## 1. Baseline: center scan, sphere/ball calls, widths

Paper notation: `n = 3 + ceil(log2 q)` is the bit parameter, `a = ceil(sqrt n)`, `d = ceil(sqrt(12n)/ceil(log2 n))`, `g = ceil(a/d)`, `A_rad = 2^{ceil(n/(2a))}` (even), `B = A_rad^2 + 1` (odd), `Y = B^g`, `H = (B-1)/2`, and

\[
J_* = \frac{a(B-1)^2}{4} = aH^2.
\]

In (4.2), for `k0` coordinates `x in Z^{k0}`, `val(x) = sum_{j<k0} B^j x_j`, `||x||_2^2 = J <= J_*`, center `C`, scalar `i = C + val(x)`. The balanced box `|x_j| <= H` represents every integer with `|i-C| <= (B^{k0}-1)/2`, and Lemma 4.1 says that inside this interval this balanced expansion is the unique shortest representation, with squared-norm gap at least two to any other one.

From §4.2 and Lemma 10.1's proof:

* **Order phase:** `1 <= k0 < a`, `4a <= A <= 8aB+1`, `C = A B^{k0}`, `0 <= J <= J_*`: at most `O(aB)` centers times `J_*+1` radii.
* **Logarithm recovery:** keep `k0` selected by the paper rule (largest `k0 < a` with `8aB^{k0} <= r`). Then `r/B^{k0} in [8a, 8aB)`, so centers `C = A B^{k0}`, `0 <= A <= ceil(r/B^{k0})`, number at most `8aB+1 = O(aB)`. A sphere at one center spans scalar width at most `sqrt(a)(B^{k0}-1) < r`, so at most one solution integer `i ≡ x0 mod r` lies in the region. There are at most `J_*+1` spheres per center (`L(J_*+1)` sphere calls), or `L` ball calls under Idea 1.
* **Digit recovery:** try `a` levels of at most `2 floor(sqrt(J_*))+1` candidates each: at most `a(2 sqrt(J_*)+1) = O(a^{3/2} B)` extra queries (dimension-tight bound for a known `k0` is `k0(2 sqrt(J_*)+1)`; we report both in the code).
* **Concrete 256-bit scales** (`n=259`, `a=17`, `B=65537`, `H=32768`, `J_*=18,253,611,008`, `sqrt(J_*)=135,105`): `k0=15` for `r ~ 2^{256}`; `L` ranges from `~8a=136` near a radix lower edge to `~B=65,523` near the upper edge (the radix rounding cliff). `J_*+1` is `~2^{34.09}` radii, while `8aB ~ 2^{23.5}` is the conservative center bound. Both are inside `D_*`; `J_*` dominates center count by ~10 bits at 256 bits.

So the center scan is `O(aB)` worst case and `O(a)` at a lower radix edge. The radii dominate sphere-scan mode, while digit recovery dominates ball mode once centers are not larger than `a(2 sqrt J_*+1)`.

---

## 2. Anisotropic digit family and covering theorem

### 2.1 Definition

Fix base `B` odd, `H=(B-1)/2`. Let `p >= 1` lower coordinates `x_0,...,x_{p-1}` and, optionally, one top coordinate `y` at place `B^p`. For a rational `alpha = U/V > 0` (`U,V` positive integers, `gcd=1`), define the integer-valued quadratic form and threshold

\[
Q_{\rm int}(x,y)= V\sum_{j=0}^{p-1} x_j^2 + U y^2,\qquad
J_{\rm int}= VpH^2 + U Y^2,\qquad Y\in\mathbb Z_{\ge 1},
\]

for an integer top half-range `Y`. Equivalently `sum_{j<p} x_j^2 + alpha y^2 <= J := pH^2+alpha Y^2` with `J_int=VJ`. Set

\[
\mathrm{val}(x,y)=\sum_{j<p} B^j x_j + B^p y.
\]

For `V=1` this is the weighted ball `Q_w(x)=sum_{j<k}x_j^2+w^2 x_k^2 <= J` of Idea 3 with `alpha=w^2` integer (total coordinates `p+1`; `p` is the top-place index). For `alpha=1` it is range/tiling anisotropy only. When the top coordinate is absent (`Y=0`, effectively `p` digits), drop the `y` term; this recovers the unweighted scheme with `J=pH^2 <= J_*`.

Define the **digit ellipsoid** `E(p,Y,alpha,J_int)`, its **ball image** `V_ball = val(E)`, and the region image `R(C)=C+val(E)`. The sphere image at integer norm `q` is `{x: Q_int(x)=q}`.

### 2.2 Box lemma and projection radius

**Lemma A (box tiling).** For `|x_j| <= H` and `|y| <= Y`, the scalar values `val(x,y)` are exactly the integers in `[-S,S]`, where

\[
S=\frac{B^p-1}{2}+YB^p=\frac{P-1}{2},\qquad P=B^p(2Y+1).
\]

Every such vector satisfies `Q_int <= VpH^2+UY^2=J_int`. Conversely, for every integer `t` with `|t|<=S`, writing `t=qB^p+r` with balanced `|r|<=(B^p-1)/2` gives `|q|<=Y` and balanced lower base-`B` digits in `[-H,H]`.

*Proof.* The balanced base-`B` expansion of any integer in `[-(B^p-1)/2,(B^p-1)/2]` uses digits in `[-H,H]`. For `|t|<=S`, `|q| <= (S+(B^p-1)/2)/B^p = Y+(B^p-1)/B^p < Y+1`, hence integer `|q|<=Y`. The value set is an integer interval of length `2S+1=P`. ∎

**Lemma B (projection radius).** Over real `x,y` with `Q_int<=J_int` (equivalently `sum x_j^2+alpha y^2<=J`), Cauchy–Schwarz with weights `q_j=V` (lower) and `q_p=U` gives

\[
M^2 := \max |\mathrm{val}(x,y)|^2
= J_{\rm int}\left(\frac{S_p}{V}+\frac{B^{2p}}{U}\right),
\qquad S_p=\sum_{j=0}^{p-1}B^{2j}=\frac{B^{2p}-1}{B^2-1}.
\]

For `V=1`, `J_int=J` and `U=alpha`, so this is `M^2=(pH^2+\alpha Y^2)(S_p+B^{2p}/\alpha)`. Hence the integer ball image `R(C)` is contained in `[C-M, C+M]` and has scalar diameter `<= 2M` (exact integer width is checked in the toy).

**Center tiling.** Take `L=ceil(r/P)` and centers `C_\ell=\ell P+S` for `\ell=0,\ldots,L-1`. Their integer blocks `[\ell P,(\ell+1)P-1]` tile `[0,LP-1]` and cover `[0,r-1]`. The paper's multiples `C=A B^{k0}` are the same blocks with centers unshifted (blocks `[C-S,C+S]`); arbitrary integer centers are evaluator-compatible because the center enters only as an additive index.

### 2.3 Coverage, injectivity, witness and nonmembership theorem

**Theorem 1 (anisotropic isolation).** Assume

\[
2M<r. \tag{W}
\]

Let `L=ceil(r/P)` and centers `C_\ell` as above. Let `Omega(i)` be the two-point elliptic-net weight of §3.2, with support `Omega(i) != 0 iff [i]P=Q` (under the annihilation/open-set hypotheses; `Omega(i)=0` for all `i` when `Q notin <P>`). Let `F_\ell=sum_{x in E} Omega(C_\ell+val(x))` be the ball sum, and `F_{\ell,q}=sum_{Q_int(x)=q} Omega(C_\ell+val(x))` the sphere sum.

1. **Coverage.** Every integer `i in [0,r-1]` lies in the block of some `\ell`, and `t=i-C_\ell in [-S,S]` has a box representation `(x,y)` with `Q_int<=J_int`. Hence `[0,r-1] subseteq bigcup_\ell R(C_\ell)`. In particular the integer image covers a full contiguous block of length `P` around every center.
2. **Injectivity modulo `r`.** Every region image `R(C_\ell)` lies in an interval of length `<r`. Therefore no two distinct integers in the same region are congruent modulo `r`, and no region can contain both `x0` and `x0 ± r`.
3. **Ball witness and nonmembership.** For a target `x0 in [0,r)`, each region contains at most one solution integer `i_\ell^* ≡ x0 (mod r)`. If present, `F_\ell = m_\ell(i_\ell^*) Omega(i_\ell^*)` with `Omega != 0` and multiplicity `m_\ell>=1`; if absent, `F_\ell=0`. At least one region contains `x0` itself, so `Q in <P>` implies some `F_\ell` is nonzero provided the characteristic does not divide the representation multiplicity. If `Q notin <P>`, `Omega(i)=0` for every integer `i`, so `F_\ell=0` for all centers and all radii; every prefix query also vanishes, certifying nonmembership (no false witness).
4. **Sphere witness without a radius scan (conceptually).** For each region with `i_\ell^*` present, let `q_{\min}(i_\ell^*)` be the minimum integer `Q_int` among its representations. Since the box representation has `Q_int<=J_int`, `q_min<=J_int`. At `q=q_min` the sphere sum is `m_{\min} Omega(i_\ell^*) != 0` whenever the characteristic does not divide `m_min`. Thus a single ball query or a scan of integer radii `0..J_int` suffices; the paper's radius scan over `J_*` is not intrinsic to coverage.

*Proof.* (1) Lemma A plus box⊆ellipsoid. (2) Lemma B and (W): diameter `<=2M<r`. (3) Width `<r` leaves at most one representative of any residue class; support of `Omega` is the solution congruence class; multiplicities simply add the same nonzero weight. (4) Minimal representation exists because the box representation lies in the finite set `Q_int<=J_int`. ∎

**Nonmembership and negative targets:** The two-point net identity Proposition 3.2 gives `Omega(v)!=0 iff R_v=O`; for `v=(i,-1)` this is `iP-Q=O`. If `Q` is outside the cyclic subgroup generated by `P` (or is malformed), no `i` satisfies it, `Omega≡0`, and every ball, sphere and prefix sum is zero. In the toy this is tested with an impossible residue sentinel; in the characterized field model the same conclusion is structural, not a numerical coincidence.

**Control (width failure).** If `2M>=r`, injectivity can fail: two distinct integers in the same region may be congruent mod `r`, yielding two solution terms with possibly different net weights. The toy's width checks use exact integer image diameter `< r`; the shrink-to-half-budget control loses coverage (`missing>0`) in every tested instance, and wrong-digit extraction controls are detected.

### 2.4 Unique shortest representation vs multiplicity

When `alpha=1` and `Y<=H`, all `p+1` coordinates are bounded in magnitude by `H`, so the original Lemma 4.1 proof (carry identity `sum u_j^2 -(B-1)sum|u_j| >= sum |Delta_j| >= 2`) applies verbatim: for every scalar in the box interval `[-S,S]`, the balanced expansion is the unique shortest representative with squared-norm gap at least two. This is the only subcase retaining the paper's exact shortest-witness gap.

For `alpha != 1` (or `Y>H`) the weighted norm destroys that proof. Explicit counterexample (also seen in the toy): `B=5, p=1, H=2, Y=1, alpha=13`, scalar `t=3`. The balanced box vector `(x_0,y)=(-2,1)` has `val=3` and `Q=4+13=17`, while the unbalanced vector `(3,0)` has `val=3` and `Q=9<17`; the balanced representation is not shortest. Toy `WEIGHT_MINL` instances show `max_min_mult=3`, and `324/114298` scalar values have nonunique minimal representations (pooled over 30 instances), versus `0/11346` for range-`alpha=1` schemes where `Y<=H`.

This does **not** break Theorem 1. For fixed top `y` (`<=2Y+1` choices), representations of a lower scalar satisfy the base-`B` carry recursion: `x_0 ≡ t' (mod B)` with `|x_0|<=sqrt(J_int/V)` leaves at most `L_0=floor(2 sqrt(J_int/V)/B)+1` choices, then divide and repeat; the last digit is determined. Hence

\[
m(t)\le (2Y+1)L_0^{p-1}\quad(\text{top present}),\qquad
m(t)\le L_0^{p-1}\quad(\text{no top}),
\]

which is `2^{O(sqrt n log n)} << q` for a large characteristic; in the toy `max_ball_mult=8`, `max_min_mult=3`, all far below `PCHAR=1,000,000,007`. Thus ball sums and minimal-sphere sums are nonzero even when shortest representations are nonunique; what is lost is the clean “unique shortest witness” lemma, not support or isolation. If one insists on the paper's unique-shortest statement, one must restrict to `alpha=1, Y<=H` (which is ordinary unweighted range tuning).

---

## 3. Effect on parameters, periods, frequencies, intervals and weights

### 3.1 Minimal weight and J inflation

For fixed `p,Y`, the width constraint (W) for `V=1` is

\[
4(pH^2+\alpha Y^2)\left(S_p+\frac{B^{2p}}{\alpha}\right)<r^2.
\]

Multiplying by `\alpha` gives a quadratic in `\alpha`:

\[
4Y^2S_p\,\alpha^2+\bigl[4(Y^2B^{2p}+pH^2S_p)-r^2\bigr]\alpha+4pH^2B^{2p}<0. \tag{Q}
\]

The code finds the least positive integer `\alpha` in this interval exactly (`alpha_min_int`). Rational `\alpha=U/V` would scale the integer form threshold to `J_int=VJ`, adding a factor `V` to the scalar table period/frequency product; integer `\alpha` avoids that denominator at the cost of rounding `\alpha` up (the ledger uses integer `\alpha`).

Let `R=r/B^p`, `L=ceil(R/(2Y+1))`, so `Y≈R/(2L)`. For `R^2 >> p` (the width-feasible regime; at 256-bit `R>=136`, `p=15`, `R^2=1.8e4 >>15`), dividing (W) by `B^{2p}` and using `S_p/B^{2p}≈1/B^2`:

\[
4\left(\frac{pH^2}{B^2}+\frac{\alpha Y^2}{B^2}+Y^2+\frac{pH^2}{\alpha}\right)<R^2.
\]

The `pH^2/B^2≈p/4` and `\alpha Y^2/B^2` terms are lower order for `Y<=B/4`; with `4Y^2≈R^2/L^2`, the binding balance is

\[
\alpha_{\min}\approx \frac{4pH^2}{R^2(1-L^{-2})}=\frac{pB^2}{R^2(1-L^{-2})},\qquad
\alpha_{\min}Y^2\approx\frac{pH^2}{L^2-1},
\]

so

\[
J \approx pH^2\left(1+\frac{1}{L^2-1}\right),\qquad
\frac{J}{J_*}\approx \frac{p}{a}\left(1+\frac{1}{L^2-1}\right). \tag{J-ratio}
\]

Checks: for `L=2`, factor `4/3`; for `L=3`, `9/8`; for `L=4`, `16/15`. With `p=15,a=17`, `(15/17)(4/3)=1.176` versus exact `1.191` at 256-bit (discrete rounding/cross terms); `(15/17)(9/8)=0.993` versus exact `0.993`; `L=16` gives `~0.886`. Key observations:

* Aggressive `L=2` elimination does **not** blow up `J` by `B`: only to `~1.18 J_*`, because the lower-digit leakage into the top coordinate is suppressed by a modest integer `\alpha=Theta(p)` (large `\alpha` such as `8.2e4` appears at low `R` only to compensate `R^2` in the denominator, while `\alpha Y^2` stays `~pH^2/(L^2-1)`).
* `J<J_*` is possible for `L>=3` with `p=15,a=17`, because the `p/a=15/17` saving from using only 15 lower/effective digit slots exceeds the `1/(L^2-1)` weight penalty. So the weighted scheme can even reduce the scalar threshold slightly while reducing centers.
* When `L=O(poly(a))`, `p` can be `p≈a-1`, `Y≈R/(2L)`, and `J/J_*=O(1)`; in the worst radix position `R≈B`, `Y≈B/(2L)`. To keep `Y` small enough that top-digit prefix extraction is cheap requires `L` large; the product `L*(2Y+1)≈R` makes center+top-extraction tradeoff `L + Y ≈ L + R/(2L)`, minimized at `L≈sqrt(R/2)=O(sqrt B)`, not `poly(a)`. Equivalently: **center queries alone reduce to `O(poly(a))`/`O(1)`, but the top-digit prefix search reintroduces `2Y+1≈R/L`, so the combined center+top-digit recovery is at best `O(sqrt B)` in the worst radix position unless a better extraction than candidate-by-candidate prefix querying is found.** Lower-digit prefix recovery still costs `p(2 sqrt(J_int/V)+1)`.

### 3.2 Interpolation degree `K`, sum dimension `s`, periods, frequencies, intervals, precision

The analytic evaluator (§5–§10) does not require the unweighted coordinate norm; it accepts any positive-definite integer-valued quadratic constraint `J_i(z)<=m_i` with rational weights (Lemma 6.1, Prop. 8.1, Lemma 9.2, Theorem 9.1). A weighted scalar ball enters as one additional/renamed quadratic constraint:

1. **Scalar dimension / sum dimension.** The scalar digit vector has `D=p+1` coordinates (top present) or `p` (no top), versus `k0` in the paper query. In §8.1 the sum dimension is `s = D + s_theta` if scalar coordinates are direct variables; if the low-level residue expansion (6.4) is also applied to scalar coordinates, each added digit adds up to 3 variables (`v,w,z_y`), so structurally `Delta s in [Delta D, 3 Delta D]` plus the fixed theta part `s_theta`. No new level count `m_y` or slope partition is introduced; `2g` low-level tables remain `2g+2` tables total. Toy prints `D`; the ledger brackets `K` using `s` fixed (`K` ratio ~`rho`) and `s` proportional to `D` (`K` ratio ~`rho (D'/D)^2`).
2. **Scalar sphere/ball period.** For a ball constraint `Q_int(x)<=J_int` (or sphere equality `Q_int(x)=q`), the table length is `O(m_i+1)` with `m_i=J_int` (point mass / inequality table), vs `J_*+1` originally. Period/frequency ratio `~rho=J_int/J_*` (plus `V` if a rational weight is cleared). For `V=1`, large integer `alpha` affects only coefficient bit length `O(log alpha)=O(log B)=O(sqrt n)` asymptotically, not the period length, as long as `J_int<=D_*`; if `alpha=U/V` is rational, clearing `V` multiplies `m_i` by `V`, which is the precise sense in which “a new period proportional to `w^2`” can hurt.
3. **Top-ball constraint.** The top variables `z_y` are still bounded by `V_*=sum (rounded bounds)^2` and the ball weight is constant one; its table period is `V_*+1`. In the worst proxy, bounds that depend on `sqrt(J)` (through `K`/index bounds) can make `V_*` grow at most proportionally to `J`, adding another factor `<=rho` to the frequency product; even if `V_*` stays fixed, the scalar period alone gives factor `rho`. Prop. 8.1's `N_f` multiplier is therefore bracketed by `[rho, rho^2]` in the structural ledger (exact `V_*` requires instrumenting the real evaluator; no numerical `V_*` is claimed here).
4. **Degree `K`, nodes and outer work.** By (5.2) `K >= max(4Y_{grp}^2,128 s^2(e0+1))` and `e0=h0 H_W^2+(H_C+2)^2 sum b_nu^2`. In §4.6 `H_W` is bounded using `sqrt(J)` (the index affine in scalar digits has `l1` norm `O(sqrt(J))` times fixed column norms), while `H_C` is fixed by quotient convolution; hence `e0` and `K` grow at most linearly in `J` (up to `(s'/s)^2`); `K` ratio proxy lies in `[rho, rho(D'/D)^2]`. Node count `N` in (7.4) grows with `K`; outer array work `K^4+NK+N^3` (Lemma 10.1) grows as `K_ratio^4` in the worst term. At 256-bit `L=2`, `rho=1.191`, `D'=16` vs `D=15` gives `K` ratio `1.19–1.36` and `K^4` factor `2.0–3.4` (ledger).
5. **Intervals and lattice Gaussian calls.** The number of quotient intervals `d` and expansion structure are unchanged; interval lengths enter only logarithmically (`log2(2L_int)=O(X_n)`), and Theorem 9.1 / Lemma 9.2 apply with the same dimension bound `s=O(sqrt n)` plus `Delta s` and polynomial bit-length data. Positive definiteness holds (`alpha>0` and lower weights positive); damping mass/determinant bounds gain only polynomial-bit factors; the `2^{O(s)}` and `n^{d/2}` exponents are unchanged asymptotically.
6. **Net weight support.** The elliptic-net weight `Omega(i)` is unchanged and evaluated at the scalar integer `i=C+val(x)`. Support/nonmembership is exact by Proposition 3.2; only the multiplicity of representations of the same scalar changes. Since all representations of the same scalar carry the same `Omega(i)`, sums give `m*Omega(i)` and cancellations between different solution scalars are excluded by width `<r` and the multiplicity bound above.
7. **Asymptotic factors.** Every new quantity for `L=O(poly(a))`, `p<=a`: `alpha=O(B^2/R^2 * poly(a))` with `log2 alpha=O(log B)=O(sqrt n)`, `J_int=C J_*` with `C=O(1)` (if `R^2>>p`), `D<=a`, scalar/top periods `B^{O(1)}`, extra `K`/nodes `B^{O(1)}`, center+prefix queries `<=O(B)+O(a sqrt J_int)=B^{O(1)}`. All are inside `D_*=2^{O(sqrt n)}` and do not alter the leading optimization `max(10/alpha_const, 6/alpha_const+alpha_const/2)=sqrt(12)` from §10.5. The practical cost ledger below tracks the hidden factors that asymptotics suppresses.

---

## 4. Exact toy enumeration

`c10_anisotropic_topdigit_toy.py` enumerates complete digit ellipsoids exactly (no analytic evaluator) for `B in {5,9,17}`, coordinate cap `a=k0_label in {2,3,4}` (`D<=a`), and orders `r in {B^{a-1}-1, B^{a-1}+1, B^a-1, B^a+1}` around radix powers. It compares four schemes:

* `PUBLISHED`: paper conservative rule (largest `k0<a` with `8aB^{k0}<=r`, `J=J_*`, `L_paper=ceil(r/B^{k0})+1`, centers `AB^{k0}`; direct small-order fallback if `k0=0`).
* `UNWEIGHTED_TUNED`: `p<=a` unweighted digits, `J=pH^2`, `P=B^p`, width-feasible, min total query upper bound.
* `RANGE_ALPHA1`: top coordinate with weight `alpha=1`, arbitrary block tiling `P=B^p(2Y+1)`, `p+1<=a`, width-feasible, min total query upper bound.
* `WEIGHT_MINL`: integer `alpha>=1` chosen minimal for width at each `(p,Y)`, then globally minimum center count `L` (tie-break minimal `J`, then queries): the aggressive center-elimination candidate.

For each scheme instance it checks exact coverage of all `r` integers, exact image width `<r`, congruence/injectivity, all-residue ball and minimal-sphere witness coverage, shortest-representation uniqueness/multiplicity stats, sampled or exhaustive greedy prefix extraction, malformed-digit control, nonmembership zero sums, and a half-budget shrink control.

### 4.1 Exact pass summary (from output)

```
TOY TEST SUMMARY: 111/111 scheme-instance exact PASS

POOLED TOY MULTIPLICITY / UNIQUENESS SUMMARY
UNWEIGHTED_TUNED: instances=33 pass=33 max_ball_mult=4 max_min_mult=2 nonunique_min=72/17917  max_width/r=0.8889
RANGE_ALPHA1:    instances=30 pass=30 max_ball_mult=4 max_min_mult=1 nonunique_min=0/11346   max_width/r=0.5833
WEIGHT_MINL:     instances=30 pass=30 max_ball_mult=8 max_min_mult=3 nonunique_min=324/114298 max_width/r=0.6603
PUBLISHED:       instances=18 pass=18 max_ball_mult=2 max_min_mult=2 nonunique_min=8/1558    max_width/r=0.0764
```

All schemes: `all_ball_wit=True`, `all_sphere_wit=True`, sampled/exhaustive prefix samples all `correct=samples`, `fail=0`, all malformed flips detected, all shrink controls `missing>0`, nonmembership sums zero and prefix search fails after exhausting candidates. A few tiny instances (`r=4` for `B=5,a=2`, etc.) had no width-feasible scheme under the box family and are reported `NONE`; no failures occurred among feasible instances.

### 4.2 Representative query/parameter tradeoff (`r = B^a + 1`)

Selected rows from the output (full table in `c10_anisotropic_topdigit_output.txt`):

| B | a | scheme | D | p | Y | alpha | J | J/J* | L | qext | qball | qsphere | uniq shortest | max mult |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 3 | PUBLISHED | 1 | 1 | 0 | 1 | 12 | 1.000 | 26 | 7 | 34 | 358 | 1.000 | 1 |
| 5 | 3 | WEIGHT_MINL | 3 | 2 | 1 | 2 | 10 | 0.833 | 2 | 17 | 19 | 39 | 1.000 | 1 |
| 9 | 4 | PUBLISHED | 2 | 2 | 0 | 1 | 64 | 1.000 | 82 | 34 | 117 | 5429 | 0.985 | 2 |
| 9 | 4 | UNWEIGHTED_TUNED | 3 | 3 | 0 | 1 | 48 | 0.750 | 10 | 39 | 49 | 529 | 0.989 | 2 |
| 9 | 4 | RANGE_ALPHA1 | 3 | 2 | 4 | 1 | 48 | 0.750 | 10 | 35 | 45 | 525 | 1.000 | 1 |
| 9 | 4 | WEIGHT_MINL | 4 | 3 | 2 | 4 | 64 | 1.000 | 2 | 56 | 58 | 186 | 0.993 | 3 |
| 17 | 3 | PUBLISHED | 1 | 1 | 0 | 1 | 192 | 1.000 | 290 | 27 | 318 | 56190 | 1.000 | 1 |
| 17 | 3 | RANGE_ALPHA1 | 2 | 1 | 7 | 1 | 113 | 0.589 | 20 | 36 | 56 | 2316 | 1.000 | 1 |
| 17 | 3 | WEIGHT_MINL | 3 | 2 | 4 | 3 | 176 | 0.917 | 2 | 63 | 65 | 417 | 0.999 | 2 |
| 17 | 4 | PUBLISHED | 2 | 2 | 0 | 1 | 256 | 1.000 | 290 | 66 | 357 | 74853 | 0.996 | 2 |
| 17 | 4 | UNWEIGHTED_TUNED | 3 | 3 | 0 | 1 | 192 | 0.750 | 18 | 81 | 99 | 3555 | 0.996 | 2 |
| 17 | 4 | RANGE_ALPHA1 | 3 | 2 | 6 | 1 | 164 | 0.641 | 23 | 63 | 86 | 3858 | 1.000 | 1 |
| 17 | 4 | WEIGHT_MINL | 4 | 3 | 4 | 4 | 256 | 1.000 | 2 | 108 | 110 | 622 | 0.998 | 3 |

What the toy shows:

* Coverage/injectivity/witness never fails for width-feasible parameters; weighted schemes with `alpha>1` pass all ball and sphere witness checks despite losing unique-shortest representation.
* At `B=17,a=4,r=83522`, `WEIGHT_MINL` reduces centers `290 -> 2` (145x) and sphere calls `74853 -> 622` (120x), but its `qball=110` is worse than `UNWEIGHTED_TUNED=99` and `RANGE_ALPHA1=86`, while its dimension rises `D=2->4` and ball multiplicity reaches `8`. The weighted center reduction is offset by larger `qext` and dimension. Similar ordering appears at `B=9,a=4`: weighted `qball=58` vs tuned `49` and range `45`.
* `RANGE_ALPHA1` (weight 1, restricted top range + non-power-of-two tiling) is the best ball-query scheme in every representative row; it does not eliminate centers (often increases `L` relative to `PUBLISHED`), but lowers `J/J*` and one dimension of lower-prefix extraction by trading `J` against `L` and top range `Y`.
* Exact prefix extraction max queries match the upper bound `2Y+1+p(2 sqrt(J)+1)` closely; malformed digit flips are always detected.

---

## 5. 256-bit structural ledger and cost accounting

Parameters: `n=259`, `a=17`, `B=65537`, `H=32768`, `J_*=18,253,611,008` (`sqrt J_*=135,105`). The script prints three radix positions; key rows (tight `qext=p(2 sqrt(J)+1)+(2Y+1)` for anisotropic, `k0(2 sqrt(J_*)+1)` for published; `qball=L+qext`; `qsphere=L(J+1)+qext`):

### 5.1 `r ~ 2^256` (upper radix, `R=r/B^15 ~ B=65521`)

| scheme | p | Y | alpha | J | J/J* | D | L | qext | qball | qsphere |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PUBLISHED | k0=15 | - | 1 | 18,253,611,008 | 1.000 | 15 | 65,523 | 4,053,165 | 4,118,688 | 1.196e15 |
| UNWEIGHTED_TUNED | 15 | 0 | - | 16,106,127,360 | 0.8824 | 15 | 65,522 | 3,807,285 | 3,872,807 | 1.055e15 |
| RANGE_ALPHA1 | 14 | 18,147 | 1 | 15,361,699,145 | 0.8416 | 15 | 118,310 | 3,506,685 | 3,624,995 | 1.817e15 |
| L<=2 WEIGHT | 15 | 16,380 | 21 | 21,740,519,760 | 1.1910 | 16 | 2 | 4,456,156 | 4,456,158 | 4.349e10 |
| L<=3 WEIGHT | 15 | 10,920 | 17 | 18,133,316,160 | 0.9934 | 16 | 3 | 4,061,656 | 4,061,659 | 5.440e10 |
| L<=4 WEIGHT | 15 | 8,190 | 17 | 17,246,421,060 | 0.9448 | 16 | 4 | 3,956,146 | 3,956,150 | 6.899e10 |
| L<=8 WEIGHT | 15 | 4,095 | 16 | 16,374,431,760 | 0.8971 | 16 | 8 | 3,847,066 | 3,847,074 | 1.310e11 |
| L<=16 WEIGHT | 15 | 2,048 | 16 | 16,173,236,224 | 0.8860 | 16 | 16 | 3,819,332 | 3,819,348 | 2.588e11 |
| L<=32 WEIGHT | 15 | 1,024 | 16 | 16,122,904,576 | 0.8833 | 16 | 32 | 3,811,344 | 3,811,376 | 5.159e11 |
| L<=64 WEIGHT | 15 | 512 | 16 | 16,110,321,664 | 0.8826 | 16 | 64 | 3,808,820 | 3,808,884 | 1.031e12 |
| L<=256 WEIGHT | 15 | 128 | 16 | 16,106,389,504 | 0.8824 | 16 | 255 | 3,807,572 | 3,807,827 | 4.107e12 |
| L<=1024 WEIGHT | 15 | 32 | 16 | 16,106,143,744 | 0.8824 | 16 | 1,009 | 3,807,350 | 3,808,359 | 1.625e13 |

Structure ledger (proxy factors): for `L<=2`, `rho=1.191`, `D=16` vs published `D=15`:
`scalar period ratio ~rho=1.191`; `K` proxy ratio `[rho, rho*(16/15)^2]=[1.191,1.355]`; `K^4` proxy `[2.01,3.37]`; `N_f` proxy `[rho,rho^2]=[1.19,1.42]` (scalar table only to scalar+top upper). For `L<=16..256`, `rho<=0.886`, so period/K proxies are slightly *below* published (because `J<J_*`), and `K^4~[0.61,1.03]`; only `D` increases from 15 to 16. For `RANGE_ALPHA1`, `rho=0.8416`, `D=15` (same as published), `K` proxy `<=0.842`, `K^4~0.50`, but `L` increases to 118,310 (still far below `qext` scale) and total `qball=3.625M`.

### 5.2 Other radix positions

At `r=2^250` (`R=r/B^15 ~1024`): published `L=1,025`, tight `qball=4,054,190`, paper-ext `qball=4,594,612`; range-tuned `L=9,681`, `qball=3,450,966`, `rho=0.8242`; `L<=2` weighted has `Y=256`, `alpha=81,973`, `rho=1.1767`, `qball=4,397,150`, `qsphere=4.296e10`; `L<=3` `qball=4,039,711`, `rho=0.9932`; `L<=16` `qball=3,814,836`, `rho=0.8858`.

At `r=8aB^15+12345` (`R~136`, radix lower edge): published `L=138`, `qball=4,053,303`; range-tuned `L=2,945`, `qball=3,439,206`, `rho=0.8237`; `L<=2` weighted `Y=34`, `alpha=4,650,920`, `rho=1.1769`, `qball=4,397,156`, `qsphere=4.297e10`; `L<=3` `qball=4,046,045`; `L<=16` `qball=3,813,940`.

Keys:

* **Queries.** Eliminating centers to `L=2` removes at most `~65k` center queries at the upper radix and only `~136` near the lower edge. It raises lower-prefix extraction by `~0.4–0.5M` through `J/J*=1.18` and adds top candidates `2Y+1≈32,761`. Thus `L=2` ball total (`4.456M`) is **worse** than published tight (`4.119M`) by 8%, and worse than range-tuned (`3.625M`) by 23%. `L=3..4` is about tied with published tight and worse than range-tuned. `L~16..256` slightly beats published tight (`3.81M` vs `4.12M`) mainly because `J` was retuned from `J_*=17H^2` to `~15H^2`, not because of center elimination; it is still worse than range-tuned `3.625M`. Only in **sphere-scan mode** does `L=2` look dramatically better (`4.35e10` vs `1.20e15` sphere calls, ~2.75e4x), but that is precisely the `J_*` radius multiplicity that Idea 1 ball aggregation already removes; combining with Idea 1 leaves only the small center-count difference.
* **Evaluator hidden factors.** `L=2` has scalar period `+19%`, `K`/node proxy `+19–36%`, `K^4` outer array proxy `2.0–3.4x`, and frequency proxy at least `+19%` (up to `~1.42x` if top table scales with `J`), plus one extra scalar coordinate (`D=16` vs 15). Against the range-tuned baseline (`rho=0.842`, `D=15`), those are factors `~1.42` (period), `~[1.7,2.3]` (`K`), `~[4,7.7]` (`K^4`), and `>=1.42` frequencies; this more than offsets the `~3%` raw query difference at `L=2` and even the `~7%` difference at `L~64`. The structural factors are polynomial bits in precision/determinants/interval lengths, valid in Theorem 9.1, but they are real hidden constants.
* **Toy vs 256-bit scaling.** Toy `B=17,a=4` already shows the same ordering at `r=83522`: `WEIGHT_MINL` `L=2`, `J/J*=1.0`, `qball=110` vs `RANGE_ALPHA1=86`/`UNWEIGHTED_TUNED=99`, `D=4 vs 2/3`, with `qsphere` huge reduction `622 vs 74853`, and nonunique minimal representations `0.2%`. The 256-bit ledger confirms this is not a small-toy artifact.

---

## 6. Stopping rule, verdict, caveats

**What works.**
1. Every scalar in `[0,r)` is covered by the anisotropic box/ellipsoid family whenever (W) holds; the proof is exact (Lemma A + Theorem 1) and toy-verified without a single missing integer (`111/111`).
2. Width `<r` guarantees injectivity modulo `r`; nonmembership gives identically zero ball/sphere/prefix sums; ball sums and minimal-sphere sums are nonzero in large characteristic even when `alpha>1` destroys unique-shortest representations, as long as `char ∤ m`.
3. Center queries alone can be reduced from `O(aB)` to `O(poly(a))` or `L=2` with modest `J/J_* ~ 1.18` (`p=15,a=17`) and no `B`-scale blowup in `J` or period; `alpha=Theta(p)` for upper radix and `alpha=Theta(pB^2/R^2)` near lower radix, with `log alpha=O(log B)=O(sqrt n)` asymptotically.
4. In sphere-scan mode the weighted centers reduce `L*(J+1)` calls by a large `~B` factor at 256-bit (`~2.75e4x` at `r~2^256`).

**What fails / stopping conditions.**
1. **Coverage:** never lost in the width-feasible family; no stopping event there.
2. **Total work / queries:** once the digit-recovery cost is included, eliminating centers to `L=2` *increases* total ball queries relative to the published tight baseline (by ~8% at 256-bit) and relative to the like-for-like range-tiled baseline (by ~23%), because top-digit prefix candidate count `2Y+1` and lower-prefix `p sqrt(J)` grow while saved centers `<=65k` are small. `L=3..4` tied with published tight, still lose to range-tuned. `L<=256` recovers only a ~1.5% query saving over the unweighted tuned baseline by spending centers for `J`, not by weight anisotropy; `RANGE_ALPHA1` dominates it in total queries while keeping `J<J_*`, `D` smaller, and no weight-induced multiplicity/uniqueness loss. **Stop the weighted-ball center-elimination route as a total-work improvement.**
3. **Evaluator growth:** for `L=2`, `J/J*=1.19` gives scalar period `~1.19x`, `K` proxy `~1.2–1.36x`, `K^4` outer work `~2.0–3.4x`, and frequency `N_f` proxy `>=1.19x` (up to `~1.42x` if top-ball `V_*` scales with `J`). These more than offset the small query changes relative to range-tuned; asymptotically all remain `D_*` and do not change `sqrt(12)`.
4. **Hidden factors vs leading constant:** `O(aB)` center scan, `J_*~2^{34.09}`, `B~2^{16}`, and `a sqrt(J_*)/B ~ a^{3/2}` are all subleading to the `sqrt(12)` leading constant. The useful practical observation is not weighted center elimination but that the paper's conservative choices `J_*=aH^2` and power-of-`B` centers can be retuned: unweighted `J=pH^2` with `p=a-2` (`15` at 256-bit) and range-restricted top digit/arbitrary tiling (`alpha=1`, `RANGE_ALPHA1`) yields `~12%` fewer ball queries than published tight (`3.625M` vs `4.119M`) and lower `J` (`0.842 J_*`), at the cost of more centers (`118k` vs `65k`, still negligible vs `qext`) and at most one extra coordinate in some variants. This is a hidden-factor tuning observation, not a leading-constant or asymptotic ECDLP improvement, and it is not elimination of the center scan.
5. **Caveats:** toy checks digit-region combinatorics and a support/weight model (`Omega` nonzero on the solution congruence class, `PCHAR=1e9+7`, max multiplicity 8), not the analytic theta-Gaussian evaluator or actual elliptic-net values; `K`, `s`, `V_*`, `N_f` in the 256-bit table are structural proxies from (5.2), (8.3), Prop. 8.1 and Lemma 10.1 (we bracket `K` and frequency growth; exact `V_*` needs instrumentation). The toy's `NONE` cases for tiny `r` are outside the box family (no width-feasible scheme with `D<=a`), not theorem counterexamples. All conclusions are for the center-scan mechanism only; Idea 1 (deterministic ball aggregation) is a separate, larger radius-scan improvement and should be evaluated independently; the two should not be double-counted. No `O(n^{1/3})`, practical ECDLP, or cryptanalytic claim is made.

---

## 7. Files

* `C10_ANISOTROPIC_TOPDIGIT_OPTION.md` — this study.
* `c10_anisotropic_topdigit_toy.py` — deterministic exact toy + 256-bit structural ledger (standard library only; ~1.7 s).
* `c10_anisotropic_topdigit_output.txt` — full output including every instance, controls and ledger.
* `RESEARCH_LOG.md` §301 and `CODEX_NEXT_IDEAS_10.md` Idea 3 were read but not modified.
