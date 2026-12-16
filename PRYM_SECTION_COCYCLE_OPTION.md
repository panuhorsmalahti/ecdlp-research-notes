# Prym rational-section / lift cocycle option (non-homomorphic transfer)

**Files:** `prym_section_cocycle_toy.py`, `prym_section_cocycle_output.txt`
(runtime **~1.4 s** total on T101/T211, exact mod `p`, deterministic), this note.
No existing file was modified. No `O(n^(1/3))`, sub-rho, preprocessing-table,
or cryptographic-scale claim is made.

## 0. Verdict

1. **The rational-section lift is not a homomorphism or a small cocycle.**
   For the genus-2 bielliptic cover `C -> E` with Prym quotient `E'`, lifting a
   split-fiber point `P` to `P_C in C(F_p)` and projecting
   `D_P=[P_C]-[infty_+]` to `g(P)=psi_*(D_P) in E'(F_p)` gives:
   - **zero** additive triples among all generic liftable `P,Q,P+Q`
     (`0/1578` on T101, `0/5712` on T211); the only additive triples are the
     trivial `P=O` or `Q=O` ones;
   - discrepancies `Delta(P,Q)=g(P+Q)-g(P)-g(Q)` that generate the **entire**
     smooth `E'(F_p)` (`111/111`, `209/209`) and hit `102/111` and `205/209`
     distinct values on the tested generic triples;
   - a single constant discrepancy on the inverse slice `Q=-P`,
     `Delta(P,-P)=C_inv`, but `C_inv` has **full order** `n'` (`111`, `209`),
     so it is a known constant of full size, not a small subgroup;
   - no affine/log-linear signal of `dlog(g(kG))` modulo the smooth prime
     factors `3,37` or `11,19`: best affine fits match shuffled random
     baselines (and the naive ratio `log g(Q)/log g(G)` gives `37 != 17` on
     T101).
2. **For the genus-4 cyclic Kummer cover**, when `p=2 mod 3` every rational
   point lifts uniquely and the lift is a total set-theoretic section
   `s:E(F_p)->C(F_p)`. In the odd-degree model `-D_P=D_{-P}`, so
   `Delta(P,Q)=D_{P+Q}+D_{-P}+D_{-Q}=D_a+D_b+D_c` for the unordered triple
   `{a,b,c}={P+Q,-P,-Q}` summing to `O` on `E`. This class is symmetric in the
   triple, giving an exact 6-fold multiplicity; on T101 all `1802` observed
   non-collision discrepancy classes are distinct reduced degree-3 divisor
   classes (each appearing exactly `6` times = the `S_3` relabeling of the
   triple), not a small/polylog subset. T211 (`p=1 mod 3`, partial lift domain)
   gives `360` distinct classes, again each exactly `6` times. No non-collision
   finite triple has `Delta=0`.
3. **Smooth order of `E'` does not help a non-homomorphic lift.** A DLP oracle
   in `E'` gives `dlog g(P)` for individual points, not `k`; without a
   homomorphism (or a small discrepancy subgroup) `log g(Q) - k log g(G)` is a
   random-looking accumulated discrepancy. Similarly, explicit divisor classes
   only realize the tautological identity `g(kG)-k g(G)=sum Delta(iG,G)`.
4. **Stopping rule triggered.** All positive signatures (many additive triples,
   discrepancies in a fixed small subgroup, affine-in-`k` smooth log, collapse
   of discrepancy classes to `O(polylog)`/a linear subspace) are absent in the
   tested exact examples. No new algorithm or complexity improvement follows;
   the practical prime-field `O(n^(1/3))` objective remains open.

---

## 1. Genus-2 section lift: construction and identities

Let `E: y^2=x^3+ax+b` over `F_p`, `n=#E(F_p)` prime, `G` of order `n`,
`x1=x(G)`, `y1=y(G)`, `c=y1^2`. Define

```
C : Y^2 = g(x1+W^2) = f(W)          (monic sextic, genus 2)
phi: C -> E,   phi(W,Y) = (x1+W^2, Y)
E': v^2 = u g(x1+u),  psi: C -> E',  psi(W,Y)=(W^2, W Y).
```

`C` has two rational points at infinity `infty_+, infty_-`; `sigma:(W,Y)->(-W,Y)`
has quotient `E`, and `tau=sigma o iota:(W,Y)->(-W,-Y)` has quotient `E'`
(`psi` is branched at `infty_+,infty_-`).

**Rational section on split fibers.** For `P=(x,y) in E(F_p)` with
`u=x-x1` a nonzero square, choose `W in F_p` with `W^2=u` and put
`P_C=(W,y) in C(F_p)`. Define

```
D_P = [P_C] - [infty_+]  in Jac(C),        g(P) = psi_*(D_P) in E'(F_p).
```

For `P=O`, `g(O)=O`. For `P=+-G` (`u=0`), the unique lift is the ramification
point `(0,+-y1)`; `psi(0,+-y1)=(0,0)` on the quartic, so both map to the same
point `g(G)=g(-G)`; the quartic maps birationally to the cubic

```
E'_c : Yc^2 = Xc^3 + A Xc^2 + 3 x1 c Xc + c^2,   A=3x1^2+a,
   Xc = c/u,  Yc = c v / u^2,     c=y1^2,
```

with quartic infinities mapping to `(0,c)` and `(0,-c)`. In these coordinates

```
g(P) = rho(P_C) - (0,c),   rho(P_C)=(c/u, c*(W*y)/u^2),
```

and the cubic identity is `O` (point at infinity). For `P=+-G`,
`rho=(infinity)=O_c`, so `g(G)=g(-G)=-(0,c)=(0,-c)`.

**No algebraic section.** On `E` the function `x-x1` has divisor
`(G)+(-G)-2O`, with odd valuations `1` at `G,-G`; it is not a square in
`F_p(E)`. Hence no rational map `s:E->C` with `phi o s = id` exists; the lift
is only a set-theoretic choice on the split locus. (This also matches the
coprime-order obstruction: `Hom(E(F_p),E'(F_p))=0` when `gcd(n,n')=1`.)

**Why the lift is not additive.** Write `R=P+Q`. As divisor classes

```
D_R - D_P - D_Q = [R_C] - [P_C] - [Q_C] + [infty_+],
Delta(P,Q) := g(R)-g(P)-g(Q) = psi_*(D_R-D_P-D_Q) in E'(F_p).
```

Because `psi_*` is a homomorphism, `Delta(P,Q)` is the `E'` image of a genuine
nonzero divisor class on `C`; its projection to `E` is
`phi_*(D_R-D_P-D_Q)=R-P-Q=O`, so it lies in the Prym/kernel of `phi_*` (up to
the `(2,2)`-isogeny factor, invertible on these odd-order groups).

**Exact symmetries and inverse constant.**

- `Delta(Q,P)=Delta(P,Q)`.
- From `div(W-W_P)=P_C+iota(P_C)-infty_+-infty_-` on the even-degree curve,
  `D_{-P} = [iota(P_C)]-[infty_+] = -D_P + T0`, where
  `T0=[infty_-]-[infty_+] in Jac(C)`.
- Hence `g(P)+g(-P)=psi_*(T0)` is a constant `-C_inv`, with
  `C_inv=2(0,c)` in the cubic model. Therefore
  `Delta(P,-P)=g(O)-g(P)-g(-P)=C_inv` for every finite liftable `P`, and
  `g(-P)=-g(P)-C_inv`.
- Consequently `Delta(-P,-Q)=C_inv-Delta(P,Q)`. If `C_inv` had small order this
  would constrain `Delta`; here `C_inv` has order `n'` in both fixtures.
- Changing the sign of the lift `W -> -W` sends `P_C` to `sigma(P_C)`; its
  `psi`-image equals `psi(iota(P_C))`, so the other lift value is `g(-P)`.
  Thus each `P` has an intrinsic two-value ambiguity `{g(P), g(-P)}` with sum
  fixed `-C_inv`; choosing signs only permutes `P` and `-P`.

**Cocycle check.** For any function `g:domain -> E'`, defining
`Delta(P,Q)=g(P+Q)-g(P)-g(Q)` makes `Delta` a coboundary, so the cocycle
identity `Delta(P,Q)+Delta(P+Q,S)=Delta(Q,S)+Delta(P,Q+S)` is automatic; it
carries no extra information. The informative question is whether `Delta` is
`0`, or lands in a small/known subgroup/set. It does not.

---

## 2. Genus-4 cyclic Kummer cover: section lift and degree-3 discrepancy divisors

```
C : Y^2 = g(x1+W^3) = f(W) (degree 9, genus 4, one rational infinity)
phi: C -> E,  phi(W,Y)=(x1+W^3, Y),  degree 3.
```

Over `F_p`:
- If `p=2 mod 3`, `W -> W^3` is bijective on `F_p`; every `P=(x,y) in E(F_p)`
  has unique rational lift `s(P)=(W_P,y)` with
  `W_P=(x-x1)^((2p-1)/3) mod p`, and `W_P^3=x_P-x1`. This is pointwise only:
  as a rational function `(x-x1)^((2p-1)/3)` does **not** satisfy
  `W^3=x-x1` on `E` over `F_pbar` (its cube is `(x-x1)^(2p-1)`, equal to
  `x-x1` only at `F_p`-points because `a^(2p-1)=a` on `F_p^*`); no algebraic
  section exists (the divisor of `x-x1` has valuations not divisible by 3).
- If `p=1 mod 3`, only points with `x-x1` a rational cube lift, each with up to
  3 rational cube roots; we choose the smallest root as a deterministic function
  of `x-x1`, so `s(-P)=iota(s(P))` still holds.

Put `D_P=[s(P)]-[infty] in Jac(C)` for liftable `P`, `D_O=0`. Since `f` has
odd degree `9`, `iota(s(P))=s(-P)` gives `-D_P=[iota(s(P))]-[infty]=D_{-P}`.
For `R=P+Q` and `a=R, b=-P, c=-Q` (`a+b+c=O` in `E`):

```
Delta(P,Q) := D_R - D_P - D_Q = D_R + D_{-P} + D_{-Q}
            = D_a + D_b + D_c.
```

Because `s(a),s(b),s(c)` are finite rational points of `C` and `g(C)=4`, if they
are distinct the divisor `s(a)+s(b)+s(c)-3 infty` is already reduced (degree
`3 <= g`), with Mumford representation

```
u(W)=(W-W_a)(W-W_b)(W-W_c),   v(W_i)=y_i for i=a,b,c
  with y_a=y_R, y_b=-y_P, y_c=-y_Q,   u | f-v^2.
```

Its `E`-pushforward is `phi_*(Delta)=a+b+c-3O=0`, so it lies in `ker phi_*`
(the 3-dimensional Prym direction in `Jac(C)`, up to 3-torsion). The two
differences from genus 2 are important:

1. **Exact S3 symmetry.** The class `D_a+D_b+D_c` is symmetric in the
   unordered triple `{a,b,c}` with `a+b+c=O`. Mapping ordered pairs `(P,Q)` to
   ordered triples `(a,b,c)=(P+Q,-P,-Q)` is a bijection; all `3!=6` permutations
   of a triple with distinct points give the same discrepancy, so every
   non-collision value has multiplicity at least `6`. Observed histograms show
   multiplicity **exactly 6**, i.e. no further collisions beyond this `S_3`
   relabeling on the tested range.
2. **Not a small subset.** The image is parametrized by unordered triples
   in a 2-parameter family (`~n^2/6` values), which is a surface inside the
   3-dimensional Prym, not a polylog/finite list or a linear subspace. In the
   tests it gives `1802 = 10812/6` distinct classes on T101 (`n=107`) and
   `360 = 2160/6` on the partial T211 domain.

**Non-vanishing on distinct triples (exact).** If `D_a+D_b+D_c=0`, then the
degree-3 divisor `s(a)+s(b)+s(c)` is linearly equivalent to `3 infty`. On the
odd-degree genus-4 hyperelliptic curve with `ord_infinity(W)=-2` and
`ord_infinity(Y)=-9`, the only functions with poles only at `infinity` of order
`<=3` are `L(3 infty)=span{1,W}`; a nonzero `alpha+beta W` has at most `2`
zeros on `C` (the map `W:C->P^1` has degree 2), so it cannot vanish at three
distinct finite points. Hence `Delta(P,Q) != 0` whenever `P,Q,P+Q` are finite
distinct lift points (and `P+Q != O`). Consistent with the exact count `0`
identity discrepancies among non-collision finite triples.

---

## 3. Executed tests (exact mod `p`, T101/T211)

Fixtures: T101 `p=101,a=59,b=6,n=107,G=(78,4)`; T211
`p=211,a=166,b=158,n=227,G=(155,121)`; `alpha=17`, `Q=17G`.

### 3.1 Genus-2 bielliptic cover

`E'` is enumerated in the cubic model (all rational points incl. identity):
T101 `#E'=111=3*37`, T211 `#E'=209=11*19`; both cyclic and `gcd(n,n')=1`.
"Section domain" = `P in E(F_p)` with a rational lift, including `O`; "generic"
excludes `O` and `+-G`.

| fixture | p | n | n' | section domain | all triples / additive | generic triples / additive | unique generic Δ | subgroup `<Δ>` | inverse pairs | C_inv | order(C_inv) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| T101 | 101 | 107 | 111=3·37 | 59 (58 finite, 56 generic) | 1939 / 117 (all trivial `O`) | 1578 / **0** | 102/111 | 111/111 | 58/58 same Δ | (24,4) | 111 |
| T211 | 211 | 227 | 209=11·19 | 113 (112 finite, 110 generic) | 6367 / 225 (all trivial `O`) | 5712 / **0** | 205/209 | 209/209 | 112/112 same Δ | (14,39) | 209 |

- Additive triples over the full domain are exactly those with `P=O` or
  `Q=O` (counts `59+58=117`, `113+112=225`); the inverse pairs `P+Q=O` are
  **not** additive because `Delta(P,-P)=C_inv != 0`. Checked
  `g(P)+g(-P)=-C_inv` on `58/58` and `112/112` inverse pairs.
- `g(+-G)=(0,-c)` in both cases: T101 `(0,85)`, T211 `(0,129)`. Distinct
  `g(P)` values on the finite split domain: `57` (of 58 finite points, because
  `g(G)=g(-G)`) and `111` (of 112 finite points).
- Generic Δ multiplicity histograms:
  - T101: `{3:2, 6:14, 9:6, 12:30, 15:6, 18:18, 21:6, 24:10, 27:2, 30:8}`
    (sum `1578`, `102` distinct values); multiplicities pair under
    `Delta(Q,P)=Delta(P,Q)` and `Delta(-P,-Q)=C_inv-Delta(P,Q)`, not under a
    subgroup.
  - T211: `{6:6, 9:6, 12:12, 15:10, 18:20, 21:6, 24:43, 27:4, 30:30,
    33:6, 36:20, 39:10, 42:12, 45:4, 48:8, 51:2, 54:6}` (sum `5712`,
    `205` distinct values).
- **Smooth-log affine test.** Since `E'(F_p)` is cyclic and smooth, compute
  `dlog` (full table) and fit `dlog(g(kG)) ≡ A k + B mod r` on all liftable
  `k` (least squares over all `A,B`, count hits); compare to `120` random
  shuffles of the `dlog` values (same point set and `r`):

| fixture | r | liftable points | best observed hits | shuffled mean | shuffled p95 | shuffled max |
|---|---:|---:|---:|---:|---:|---:|
| T101 | 3 | 58 | 26 | 26.2 | 27 | 31 |
| T101 | 37 | 58 | 7 | 7.0 | 8 | 10 |
| T211 | 11 | 112 | 16 | 18.5 | 21 | 23 |
| T211 | 19 | 112 | 14 | 13.7 | 16 | 18 |

  No factor beats the random-shuffle baseline. (Even a perfect affine relation
  mod `r` would only give `k mod r`; here none exists.)
- **Target check.** T101 `Q=(35,100)` is liftable: `dlog(g(Q))=74`,
  `alpha*dlog(g(G))=94 mod 111`, difference `91`; naive ratio
  `74/(110) = 37 mod 111 != 17`. T211 `Q=(170,32)` is **not** liftable
  (`x_Q-x1` nonsquare), while `Q-2G,Q-G` are; the target itself can lie outside
  the section domain. Shifting by `tG` does not give `g(Q)` and changes the
  unknown scalar to `k+t`, with no linear relation to `g(Q+tG)`.

### 3.2 Genus-4 cyclic Kummer cover

Exact degree-3 Mumford classes of `Delta` in `Jac(C)(F_p)`; no genus-4 Cantor
group law or Prym order is needed (reduced degree `< g=4` is unique).

| fixture | p mod 3 | domain incl O | finite ordered triples `P,Q,R` all in domain | trivial `O` triples | W-collisions | noncollision classes | multiplicity histogram | negation `(u,v)->(u,-v)` observed | fixed `R=G` distinct Δ | identity noncollision |
|---|---:|---:|---:|---:|---:|---:|---|---|---:|---:|
| T101 | 2 | 107/107 | 11130 | 319 | 318 | **1802** (sum 10812) | `{6:1802}` | 1802/1802 | 51 | 0 |
| T211 | 1 | 79/227 | 2256 | 235 | 96 | **360** (sum 2160) | `{6:360}` | 360/360 | 12 | 0 |

- T101 `p=2 mod 3`: unique lift fiber size `1` for every finite point. T211
  `p=1 mod 3`: liftable domain `79` points incl `O`; fiber size histogram
  `{1:2, 3:76}` (2 points above `+-P1` with `x=x1`, 76 generic liftable points
  with 3 cube roots).
- Every observed noncollision discrepancy class is a distinct reduced degree-3
  divisor class with multiplicity exactly `6` = `S_3` on the triple
  `{P+Q,-P,-Q}`; `Delta` is nonzero for all noncollision finite triples.
  Negation of the class corresponds to `(P,Q)->(-P,-Q)` and is always observed.
- Fixed `R=G`, varying `P` (with `Q=R-P` in the domain): `51` distinct
  discrepancies for T101 (`12` for the smaller T211 domain), so `Delta` is not
  a function of `R` alone either; it genuinely depends on the second point.
- T211 target flags `Q+tG, t=-2..2`: `(False, True, False, False, False)`;
  `Q` itself is not liftable.

---

## 4. Why smooth order / divisor classes do not recover `k`

Let `g(P)` be the projected lift (in `E'(F_p)` for genus 2, or in the Prym
direction of `Jac(C)(F_p)` for genus 4). For `Q=kG`:

```
g(Q) = k g(G) + g(Q) - k g(G) = k g(G) + sum_{i=1}^{k-1} Delta(iG, G)
```

(tautological telescoping over any addition chain). The possible attacks and
their obstructions:

1. **Homomorphism / zero discrepancy.** Would give `g(Q)=k g(G)` and, since
   `E'` (or a smooth Prym quotient) has smooth order with DLP easy, recover
   `k mod ord(g(G))` (with `ord` comparable to `n` here, enough to finish).
   But generic additive triples are `0/1578` and `0/5712`; only trivial
   `P=O`/`Q=O` triples are additive.
2. **Discrepancy in a fixed small subgroup `B`.** Then `g mod B` would be a
   homomorphism to `A/B`; if `|A/B|` has a large smooth factor, `k` follows.
   In genus 2 the subgroup generated by all observed `Delta` is **all** of
   `E'(F_p)` (`111/111`, `209/209`), so no such `B`. The only constant slice
   `Q=-P` has `Delta=C_inv` of full order `n'`, not small. In genus 4 the
   noncollision classes are `1802`/`360` distinct reduced degree-3 classes
   with only the `S_3` relabeling symmetry, so they are not contained in a
   small known set; the class negation symmetry corresponds to
   `(P,Q)->(-P,-Q)`, not to a subgroup collapse.
3. **Affine/log-linear or hidden scalar from smooth `E'`.** An oracle for
   `dlog` in `E'` gives values of `dlog(g(kG))`; the affine fit tests show
   these are indistinguishable from random permutations of the same value set
   mod every prime factor (`3,37,11,19`). There is no factor `r` for which
   `dlog(g(kG)) = A k + B mod r` holds on more points than chance. The naive
   ratio on T101 gives `37`, not `17`. For a non-liftable target, one cannot
   even evaluate `g(Q)` without changing the unknown by a shift.
4. **Divisor-class / theta trick.** `D_P=[s(P)]-[infty]` is an explicit divisor
   class; its Prym projection is `g(P)`. Knowing `D_Q` and `D_G` and forming
   `D_Q-kD_G` always lands in the Prym direction because
   `phi_*(D_Q-kD_G)=Q-kG=0` for every `k`; there is no membership test that
   distinguishes the true `k`, since the accumulated discrepancy is exactly
   this unknown Prym element. In genus 4 each `Delta` is a sum of three
   effective lift points on a 2-parameter correspondence surface inside the
   3-dimensional Prym; sums of `Theta(k)` such surface points leave the surface
   and are not a known small family. No pairing shortcut exists: in genus 2
   `gcd(n,n')=1` (so rational pairings between `E` and `E'` are absent), and
   `E'` smoothness only makes its own DLP easy, not the transfer; in genus 4 no
   Prym order/coprimality or pairing claim is made.
5. **Precomputation / table.** Precomputing `g(P)` for all `P` costs `Theta(n)`
   point lifts/stores `Theta(n)` group elements and still yields no
   homomorphism or linear relation; it is already `n^{1+o(1)}`, worse than
   rho `n^{1/2}` and cube-root `n^{1/3}`. No multi-target amortization or
   target-independent table of discrepancies is known; the discrepancy depends
   on the pair/triple `(P,Q)`, not on one scalar.

---

## 5. Cost accounting, hidden preprocessing, stopping rule

**Per-point costs (suppressed `polylog` in `p`).**
- Genus-2 lift: Legendre test + Tonelli-Shanks (or `pow` if `p=3 mod 4`), one
  cubic `E'` addition (field inversion/`pow`), `O(log p)` field ops (more
  precisely `O(log^2 p)` bit ops for modular exponentiation); no table,
  memory `O(1)` per point. Computing a discrepancy uses 3 lifts + 3 `E'` ops.
- Genus-4 lift (`p=2 mod 3`): `W=(x-x1)^((2p-1)/3)`, one exponentiation
  `O(log p)` field multiplications; `D_P` is degree-1 Mumford `(W-W_P, y_P)`;
  discrepancy is degree-3 interpolation + one `u | f-v^2` remainder check,
  `O(g^2 log p)` polynomial operations (`g=4`), memory `O(g)`. For `p=1 mod 3`
  a precomputed cube map `O(p)` memory/time is toy-only; finding a cube root
  per point can be done in `O(log p)` with generic root extraction if needed.
- No `Cantor` reduction is needed for the exact degree-3 discrepancy classes
  in genus 4; no Prym projection arithmetic is needed since `phi_*(Delta)=0`
  identifies the class as sitting in the kernel direction.
- Full discrepancy enumeration in the toy is `O(n^2)` pair lifts/checks
  (T101 genus4: `106^2` ordered finite pairs, `~0.27 s`; T211: `~0.05 s`).
  This is a verification cost only, not an algorithm.

**Hidden preprocessing.** None is used. A hidden table of `g(P)` for all
`P in E(F_p)` has size/time `Theta~(n)` and does not create a homomorphism;
precomputing discrepancies is a table indexed by `(P,Q)` of size `Theta(n^2)`
and target-dependent, so it cannot beat rho without a new index/query
mechanism. Any proposal counting only per-target `O(log p)` work must include
the `Theta(n)` lift/table cost; none gives `O(n^(1/3))` total.

**Stopping rule (falsifiable positive signatures sought, none observed).**
Stop this route as negative if all of the following exact/finite checks hold
(as they do here):
- **Additivity:** no nontrivial additive triples; generic `Delta=0` count `0`.
- **No small subgroup:** subgroup generated by observed `Delta` equals full
  smooth `E'` (genus 2), or discrepancy classes (genus 4) have only the exact
  symmetry-mandated multiplicity `6` and `Theta(n^2)` distinct values, not
  `O(polylog)` and not a coset of a small/proper known subgroup.
- **No linear smooth-log signal:** best affine fit of `dlog(g(kG)) mod r` for
  every prime factor `r | n'` is within shuffled-random baseline; naive ratio
  `log g(Q)/log g(G)` is not `alpha`.
- **No target-evaluation shortcut:** liftability can fail for the target;
  shifting the target gives a different scalar and a different unrelated
  `g`-value.
A positive mechanism would require, e.g., a nontrivial subgroup `B` with
`Delta(P,Q) in B` and `|E'/B|` smooth/large (then `g mod B` transfers `k`), or
an exact affine formula for `dlog(g(kG)) mod r` with hit rate far above
random. Neither is present.

---

## 6. Proved vs empirical vs open

**Proved / exact (given standard elliptic/hyperelliptic curve theory).**
- Genus-2 cover equations, quotient `E'` quartic and birational cubic model,
  `psi_*(D_P)=g(P)`, and the ramified values `g(+-G)=(0,-c)`.
- No algebraic section `E->C` (`x-x1` not a square/cube in `F_p(E)`); the lift
  is only set-theoretic on the split locus.
- `D_{-P}=-D_P+T0`, `g(-P)=-g(P)-C_inv`, `Delta(P,-P)=C_inv` (constant),
  `Delta(-P,-Q)=C_inv-Delta(P,Q)`, `Delta(Q,P)=Delta(P,Q)`, and the cocycle
  coboundary identity.
- Genus-4 odd-degree identities `-D_P=D_{-P}`, `Delta(P,Q)=D_{P+Q}+D_{-P}+D_{-Q}`
  symmetric in `{P+Q,-P,-Q}`, `phi_*(Delta)=0`, exact `S_3` multiplicity `6` for
  distinct triples, and nonvanishing `Delta != 0` via `L(3 infty)=span{1,W}`
  (for distinct finite points with `P+Q != O`).
- Exact mod-`p` counts in the tables (point counts `#E,#E'`, domain sizes,
  additive/nonadditive triple counts, subgroup sizes, distinct class counts,
  multiplicities, negations, fixed-`R` counts).

**Empirical / finite-toy.**
- Specific multiplicity histograms, affine-fit hit counts and shuffled
  baselines, the absence of further collisions in genus-4 beyond the `S_3`
  symmetry on T101/T211, and the full subgroup generation by the sampled
  discrepancies in genus 2.
- The claim that discrepancy classes look random/full-size is finite evidence,
  not a lower bound; the `E'` DLP tables and cube-root precomputation for
  `p=1 mod 3` are toy-only.

**Open / not claimed.**
- No impossibility theorem for all non-homomorphic maps `E(F_p)->Prym`: only
  the natural rational-section/AJ lift is tested. Special curves (non-generic
  `E'` order not coprime to `n`, extra endomorphisms, CM/supersingular, or
  covers with a different branch locus) could have special section behavior
  and are outside this toy.
- For genus 4, `#Prym_3(F_p)`, its group structure/order, possible elliptic
  factors, and genus-4 Cantor/Prym DLP arithmetic are not computed; the
  non-homomorphism conclusion there is exact for the tested discrepancy
  divisor classes and the `S_3` identity, not an order-coprimality obstruction.
- No cryptographic-scale implementation, constants, or `O(n^(1/3))` ECDLP
  claim; practical non-Bernstein prime-field `O(n^(1/3))` remains open.
