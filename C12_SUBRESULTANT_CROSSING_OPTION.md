# C12-02 — Persistent crossings by low-order subresultants: option test

**Deliverables.**
- `C12_SUBRESULTANT_CROSSING_OPTION.md`
- `c12_subresultant_crossing_toy.py`
- `c12_subresultant_crossing_output.txt`

**Environment.** Deterministic Python 3.13 stdlib only (exact `F_1009` arithmetic, exact `Fraction` over `Q`, fixed seeds). Saved runtime **7.15 s** (also saved in the output file); well under 2 minutes. No existing workspace file was modified.

**Bottom line.** The shear-persistence idea works exactly on the intended toy fixtures, but **the requested low-order subresultant does not give a near-linear decision primitive and the stopping rule triggers.** The first subresultant `Sres_1(P, P_y) = a1(x) y + a0(x)` isolates projected multiplicity excess `>= 2` via `gcd(a1, a0)`, and three shears remove the disjoint-crossing-equal-projection false positive. However, `a1` and `a0` have degrees `(N-1)(N-2)` and `(N-1)(N-2)+1`, so the canonical subresultant has `2(N-1)(N-2)+3 = Theta(N^2)` coefficients (115 coefficients for `N=9`, 1015 for `N=24`, measured exact). Direct pair enumeration has `C(N,2) = Theta(N^2)` differences and `D = sqrt(Disc_y P)` has `C(N,2)+1` coefficients. The subresultant route avoids literally materializing the pair-difference list, but it still needs quadratic coefficient access/intermediate degree in `N`; at the direction's scale `N ~ b^2 ~ r^{1/3}`, that is `Theta(N^2) = Theta(r^{2/3})`, not the budget `N^{1+o(1)}`. There is **no** `O(n^{1/3})`, practical ECDLP, or leading-exponent claim.

---

## 1. Algebra of the primitive

Dual lines `L_i(x) = m_i x + c_i` in the chart `y = m_i x + c_i` (no vertical lines; no two parallel in a good chart):

```
P(x,y)    = prod_i (y - m_i x - c_i)
Disc_y P  = (-1)^{N(N-1)/2} Res_y(P, P_y) = D_pair(x)^2
D_pair(x) = prod_{i<j} (L_i(x) - L_j(x)) = prod_{i<j} ((m_i-m_j)x + (c_i-c_j))
```

`Disc_y P` has x-degree `N(N-1)`; `D_pair` has degree `C(N,2)`. At a projection `x0`:

- an ordinary double crossing gives `D_pair(x0)=0` (multiplicity 1) and `deg gcd(P(x0,.), P_y(x0,.))=1`;
- a triple concurrence gives multiplicity 3 in `D_pair` (multiplicity 6 in `Disc_y P`) and specialized `gcd = (y-y0)^2` (degree 2, one repeated root);
- **two disjoint double crossings with the same projected `x0`** give multiplicity 2 in `D_pair` from two separate linear factors and specialized `gcd = (y-y1)(y-y2)` (still degree 2, two distinct roots).

Thus repeated roots of `D_pair` (i.e. roots of `gcd(D_pair, D_pair')`) do **not** distinguish a triple from disjoint crossings sharing a projection; persistence under shear is needed for either route.

For the canonical first subresultant `Sres_1(P, P_y) = a1(x) y + a0(x)` (Sylvester-minor determinant normalization; verified in-script against the Euclidean linear remainder at generic `x` via the root ratio check):

```
Sres_1(x0, .) == 0  <=>  deg gcd(P(x0,.), P_y(x0,.)) >= 2
```

Hence the roots of the content `g(x) = gcd(a1, a0)` are precisely the projected coordinates where multiplicity excess is `>= 2`: triple points, coincident-projection disjoint crossings, and worse degeneracies. In the toy, a triple root has `g` multiplicity 2 and `gcd(D_pair,D_pair')` multiplicity 2; an equal-projection pair of double crossings has `g` multiplicity 2 but `gcd(D_pair,D_pair')` multiplicity 1 (root sets agree; multiplicities differ).

**Coefficient degrees (exact, measured `N=4..24`, generic lines).**

```
deg_x a1 = (N-1)(N-2)
deg_x a0 = (N-1)(N-2)+1
# coefficients of Sres_1 = 2(N-1)(N-2)+3 = Theta(N^2)
Sres_1 evaluation samples = (N-1)(N-2)+2 = Theta(N^2)
Sylvester-minor determinant size = 2N-3 = Theta(N)
```

The script computes `Sres_1` exactly from its two Sylvester minors `A1 = det(columns 0..r-1)` and `A0 = det(columns 0..r-2 plus column r)`, `r = 2N-3`, sampled at consecutive `x` and interpolated; it does not enumerate pair differences in that construction. `D_pair` and pair enumeration are used only as ground truth/baseline and for incidence verification.

---

## 2. Exact toy fixtures, shears and checks

Field `F_1009`; elliptic curve `E: y^2 = x^3 + x + 14`, `#E = 1013` (prime), generator `G=(1,4)`, toy secret `w=731`. Factor points carry labels `(a,c)` and curve point `(a + c w)G`; a pair sum `R=(u,v)` dualizes to the line `y = u x - v`. Three shears `T=(0,1,2)`, `(x,y) -> (x' = x + t y, y' = y)`: line `(m,c) -> (m/(1+tm), c/(1+tm))`, valid iff `1+tm != 0`; a crossing `(x0,y0)` has trajectory `x(t)=x0+t y0`, `y(t)=y0`. Persistence fits an affine `x(t)=alpha+beta t` through candidates at the three shears and validates incidence.

All main fixtures have `N=9` lines (three colors, three pair sums each, `b=3`), good chart, no parallel/duplicate lines, and `T` safe; all tracked trajectories match exactly.

| Fixture | N | Single-shear Sres candidates `t=0,1,2` | Persisted `(alpha,beta)` | Incidence / classification |
| --- | ---: | --- | --- | --- |
| `planted_triple` (elliptic, six-term relation) | 9 | `[1,1,1]`: `x=507,162,826` | `(507,664)` | lines `[0,3,6]`, colors `A,B,C`; valid cross-color relation |
| `generic_arrangement` (elliptic, no triple) | 9 | `[0,0,0]` | none | none |
| `equal_projection_disjoint` (abstract `F_p`) | 9 | `[1,0,0]`: `t=0` `x=0` only | none | `t=0` content root `x=0` mult 2, lifted `gcd_y=(y-1)(y-2)` degree 2, incidence `{1:[0,1], 2:[2,3]}`; false positive removed by shears |
| `monochrome_triple` (elliptic, color A) | 9 | `[1,1,1]`: `x=572,712,852` | `(572,140)` | lines `[0,1,2]`, colors `A,A,A`; rejected as monochrome |
| `zero_target_cross` (elliptic) | 9 | `[1,1,1]`: `x=595,442,289` | `(595,856)` | lines `[0,3,6]`; relation holds but `C_total=0 mod r`; discarded as zero-target |
| rational fixture `Q`, `N=5` | 5 | `[1,1,1]`: `x=1,2,3` | `(1,1)` | triple at `(1,1)->(2,1)->(3,1)`, line indices `[0,1,2]` |

**Planted relation recovery.** Detected triple at `(507,664)` gives six factor labels
`[(571,392),(271,525),(141,307),(526,919),(883,899),(481,370)]`, totals `A_total=847 mod 1013`, `C_total=373 mod 1013`. Checks: `A+Cw = 0 mod r`, point sum is `O`, primal collinearity of the three dual points holds, and `w = -A/C = 731 mod 1013` matches the planted secret.

**Equal-projection trajectories (tracked exactly).** Crossings `(0,1)` and `(0,2)` move to `(1,1),(2,2)` at `t=1` and `(2,1),(4,2)` at `t=2`; they share projected coordinate only at `t=0`. At `t=0` both the Sres content and `gcd(D,D')` flag `x=0`; at `t=1,2` neither flags anything.

**Exact invariants verified on every good fixture and shear.** `Disc_y P == D_pair^2` exactly; polynomial square root `D` matches `D_pair` up to the chosen sign; Sres content root set equals `gcd(D,D')` root set; generic `x` ratio check matches the Euclidean linear remainder; specialized gcd lift has degree `>=2` at each candidate; direct incidence and direct pair enumeration agree with the lifted triples.

**Rational fixture (`Q`, `N=5`).** `Sres_1` degrees `a1=12, a0=13` (27 coefficients, 14 samples, 7×7 minors); content `deg=2`, root `x=1+t` with multiplicity 2; `Disc` degree 20 = `D_pair` degree 10 squared; `gcd(D,D')` same root/multiplicity; rational trajectories and persistence pass.

**Degenerate / chart controls.**
- **Duplicate line** (`N=4`, line 3 = line 0): pre-flight flags duplicate pair `(0,3)`. Dense `Disc_y P` is the **zero polynomial**, so `poly_sqrt` fails. Direct enumeration sees 4 lines at `(1,1)` (including duplicate). `Sres_1` has degrees `6,7`, content `deg=6` with root `x=1` mult 6, lifted specialized gcd degree 3 root `(1,3)` and incidence group `{1:[0,1,2,3]}`. Input validation must reject duplicates; the discriminant-square-root route breaks completely.
- **Parallel lines** (`N=4`, pair `(0,1)` parallel): pre-flight flags `(0,1)`. `Disc` degree drops from bound 12 to 10, `D_pair` degree from bound 6 to 5; `Disc==D_pair^2` still holds; direct enumeration skips the pair (crossing at infinity). Good chart requires no parallel pairs.
- **Vertical input line**: pre-flight flags `vertical=[1]`; dense product builder raises `ValueError`.
- **Shear-induced vertical line**: planted fixture has 9 distinct forbidden shear values `t=-1/m_i`; example `t=73` makes line 4 vertical (`1+tm=0`, `apply_shear ok=False bad=[4]`); `T=(0,1,2)` pre-flight safe. Each good shear costs 9 inversions + 27 mul + 9 add = 45 field ops at `N=9`.
- **Rational near-chart**: line `y=10000x+1`, shear `t=-9999/100000000` gives denominator `1/10000`, transformed slope `10^8` (bit length `14 -> 27`) and intercept `10000` (bit length `1 -> 14`): exact finite but coefficient-height blow-up; exact vertical `x=3` is flagged by pre-flight.

---

## 3. Degrees, coefficient access, operation counts

Counts are exact field-operation counts (`mul`, `add`, `sub`, `inv`; inversion charged as one field op, not bit cost) in the implemented algorithms; `D_pair` product + enumeration are included in the direct baseline, and dense-product build is counted separately/inside the routes as stated.

**`N=9`, one shear, representative/measured ranges over the five fixtures (all shears):**

| Quantity / route | Measured at `N=9` |
| --- | --- |
| Dense `P` | 55 monomials; build ops 784–816 |
| Direct baseline | 36 pair checks; total ops 2,728–2,952 (includes `D_pair` product + enumeration) |
| `Sres_1` object | `deg a1=56`, `deg a0=57`, 115 coefficients, 58 samples, 15×15 minors |
| `Sres_1` minors + interpolation | 138,944–139,374 ops per shear |
| Content `gcd(a1,a0)` + root scan | 6,706–10,198 ops per shear (content `deg=2` when one candidate; root scan over `F_1009` included) |
| Root lift (specialized `gcd_y`, root scan, incidence) | 0–3,755 ops per shear |
| Shear itself | 45 ops per shear (`9 inv, 27 mul, 9 add`) |
| Total `Sres_1` route per shear (P build + minors/interp + content/roots + lift + shear) | ~146,900–153,200 ops |
| Dense `Disc_y P` route | `deg Disc=72`, 73 coefficients, 73 samples, 17×17 resultants; total P + resultants/interp + sqrt + `gcd(D,D')` = 132,837–136,737 ops per shear |
| `D = sqrt(Disc)` | degree 36, 37 coefficients, matches `D_pair` |

At `N=9` the low-order subresultant has **more** coefficients (115) than `Disc` (73), `D_pair` (37), or dense `P` monomials (55); its total measured cost is comparable to (slightly above) the full dense discriminant route, and roughly 50× the direct pair baseline per shear. The tiny content (`deg=2` here) does not make the computation near-linear because the ambient canonical `Sres_1` polynomials have quadratic degree and must be formed/interpolated before the gcd.

**Scaling table (exact generic lines over `F_1009`, `t=0`; `time_s` in output):**

| N | P_mon | pairs | Disc_c | D_c | a1_deg | a0_deg | Sres_c | samples | det | ops_P | ops_Disc | ops_Sres |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 15 | 6 | 13 | 7 | 6 | 7 | 15 | 8 | 5 | 96 | 2,360 | 1,358 |
| 5 | 21 | 10 | 21 | 11 | 12 | 13 | 27 | 14 | 7 | 170 | 6,979 | 4,984 |
| 6 | 28 | 15 | 31 | 16 | 20 | 21 | 43 | 22 | 9 | 274 | 17,026 | 14,270 |
| 7 | 36 | 21 | 43 | 22 | 30 | 31 | 63 | 32 | 11 | 413 | 36,281 | 34,236 |
| 8 | 45 | 28 | 57 | 29 | 42 | 43 | 87 | 44 | 13 | 592 | 70,041 | 72,526 |
| 9 | 55 | 36 | 73 | 37 | 56 | 57 | 115 | 58 | 15 | 816 | 125,020 | 139,072 |
| 10 | 66 | 45 | 91 | 46 | 72 | 73 | 147 | 74 | 17 | 1,090 | 210,299 | 247,972 |
| 12 | 91 | 66 | 133 | 67 | 110 | 111 | 223 | 112 | 21 | 1,808 | 518,844 | 667,814 |
| 16 | 153 | 120 | 241 | 121 | 210 | 211 | 423 | 212 | 29 | 4,060 | 2,163,257 | 3,109,066 |
| 20 | 231 | 190 | 381 | 191 | 342 | 343 | 687 | 344 | 37 | 7,668 | 6,557,675 | 10,071,166 |
| 24 | 325 | 276 | 553 | 277 | 506 | 507 | 1,015 | 508 | 45 | 12,960 | 16,256,451 | 26,094,742 |

Here `ops_Disc` is the `disc_interp` evaluation/interpolation count and `ops_Sres` is the `Sres_1` minors+interpolation count (`ops_P` is dense product build, separate from both columns). All degree/coefficient identities checked true for every row:
`P_mon=(N+1)(N+2)/2`, `pairs=C(N,2)`, `Disc_c=N(N-1)+1`, `D_c=C(N,2)+1`, `a1_deg=(N-1)(N-2)`, `a0_deg=(N-1)(N-2)+1`, `Sres_c=2(N-1)(N-2)+3`.

The implemented `Sres_1` evaluation/interpolation cost grows like `samples*det_size^3 ~ N^2*N^3 = N^5` (measured `N=12 -> 24`: ops ratio ~39 for `N` doubling), and `Disc` similarly as `N^2` resultants of size `N` (~N^5 here). Even replacing evaluation/interpolation by fast subresultant PRS/polynomial arithmetic leaves the unavoidable canonical output/intermediate coefficient count `Theta(N^2)`:

- dense `P`: `(N+1)(N+2)/2 = Theta(N^2)` field elements;
- `D_pair` / direct pairs: `C(N,2) = Theta(N^2)`;
- `Disc_y P`: `N(N-1)+1 = Theta(N^2)`;
- `Sres_1`: `2(N-1)(N-2)+3 = Theta(N^2)` coefficients, `Theta(N^2)` samples, `Theta(N)` determinant size; peak live storage at least `Theta(N^2)` field elements.

**Does even the requested subresultant require the quadratic list of differences?** Not literally the list of `C(N,2)` linear factors: the Sylvester-minor/interpolation computation never enumerates the pairs. But it does require `Theta(N^2)` canonical coefficients/intermediate degree and at least `Theta(N^2)` field-element storage/work to form the two coefficient polynomials, extract their gcd, and lift roots; this is the same quadratic order as the pair-difference list and the square-root polynomial `D_pair`. The stopping rule "computing even the requested subresultant needs the quadratic list of differences" is therefore met in the operational sense: quadratic-in-`N` coefficient complexity, no near-linear decision primitive.

---

## 4. Full cost accounting and stopping / ceiling verdict

**Exact toy cost (all steps charged).** Per good fixture and shear, the `Sres_1` path pays: chart/pre-flight `O(N)` checks and forbidden-shear inverses; shear transform `45` field ops at `N=9`; dense `P` build `~800` ops and 55 stored coefficients; `Sres_1` Sylvester minors at 58 sampled `x` plus two interpolations (`~139k` ops); content gcd + root scan (`6.7k–10.2k`); root lift + specialized gcd + incidence (`0–3.8k`); persistence fit over 3 shears; final incidence/color check and six-term validation. Total per shear `~1.47e5–1.53e5` ops; across 3 shears for the planted fixture `~4.56e5` ops. The dense discriminant route costs `~1.33e5–1.37e5` ops per shear (`~4.05e5` for 3 shears of planted); direct pair baseline `~2.7e3–3.0e3` ops per shear. Rational `N=5`: `Sres_1` build+minors+interp `~5.16e3` ops, dense discriminant route `~7.34e3`, direct pair route `276` ops.

**Asymptotic separation (not a measured large-scale run).**
Let `N` be the number of dual lines; from three colors of `b` points, `N = 3*C(b,2) ~ 1.5 b^2 = Theta(b^2)` in the direction's notation (`N = b^2 = r^{1/3}` up to the constant 1.5). Then:
- direct pairs: `C(N,2) = Theta(N^2)` field ops;
- dense product: `Theta(N^2)` monomials/storage, at least `Theta(N^2)` output work;
- `Disc_y P`: `Theta(N^2)` coefficients, `D_pair`: `Theta(N^2)` coefficients;
- `Sres_1`: `Theta(N^2)` coefficients (exact formula above), `Theta(N^2)` samples, `Theta(N^2)` field-element storage; evaluation/interpolation implementation `O(N^5)` field ops; any representation carrying canonical `a1,a0`/content needs `Omega(N^2)` output-scale work.

At `N ~ r^{1/3}`, `Theta(N^2) = Theta(r^{2/3})`, whereas the one-target budget is `N^{1+o(1)} = r^{1/3+o(1)}`. Thus the subresultant route is **not** in the budget; it is quadratic in `N` like direct enumeration and the full discriminant. The shear-persistence filter itself is cheap and exact (`3` shears track `x(t)=x0+t y0`; single-shear equal-projection false positives are eliminated), and incidence plus color/zero-target checks recover/classify relations exactly on the toy, but persistence does not remove the quadratic algebra cost. No memory/bit-cost advantage exists: canonical `Sres_1` stores `Theta(N^2)` field elements (each `O(log p)` bits), at least matching dense `P`/`Disc`.

**Stopping rule.** Triggered: the requested first subresultant needs quadratic-in-`N` coefficient access/intermediate degree (`Theta(N^2)` coefficients; `N=9`: 115 coefficients, 58 samples, ~1.4e5 field ops; `N=24`: 1015 coefficients, 508 samples, ~2.6e7 ops). We stop here. No `O(n^{1/3})`, practical ECDLP, or leading-exponent improvement is claimed; the ceiling "alternative near-linear decision primitive" is **not** reached. Extraction beyond the toy and large-instance rank/descent are not attempted because the decision primitive itself fails the cost test. `C12-01`'s local-length route is independent of this projection-persistence test.
