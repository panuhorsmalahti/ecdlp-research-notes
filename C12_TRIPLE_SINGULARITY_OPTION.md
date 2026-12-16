# C12 direction 01 — Detect a triple point by excess length of a singular scheme

**Scope.** Exact toy and cost audit of the direction-01 proposal: three
disjoint lists of `b` public labeled points, unordered distinct pair sums
within each colour, dual lines in the projective plane, and the excess
saturated Jacobian length of the line product at a cross-colour triple point.

**Deliverables (only files written).**
- `C12_TRIPLE_SINGULARITY_OPTION.md` — this report.
- `c12_triple_singularity_toy.py` — deterministic stdlib-only exact toy.
- `c12_triple_singularity_output.txt` — saved output (runtime ~6.4 s, well
  below the 2 min cap; timings vary slightly between runs).

**No claim here changes any complexity exponent. There is no
`O(n^{1/3})`, index-calculus, or practical ECDLP claim.** The exact toy is
small-field verification of the geometry, control behaviour and cost
scaling; the only large-parameter statements are the formal cost formulas
in §5.

---

## Verdict at a glance

| Item | Result |
| --- | --- |
| Local singularity type | Ordinary `m`-fold point of a squarefree line product has saturated local Jacobian length `(m-1)^2`: node `1`, triple `4`, fourfold `9`. Exact Hilbert functions over `Q` and `F_p`: node `[1]`, triple `[1,2,1]`, fourfold `[1,2,3,2,1]`. Three general lines not concurrent have three nodes, total `3`; triple excess `1`. |
| Colour inclusion-exclusion | `E = L_012 - L_01 - L_02 - L_12 + L_0 + L_1 + L_2`. On smooth-cubic arrangements `max incidence <= 3`, so `E` is exactly the number of cross-colour `(1,1,1)` triple points. On the toy: `E=1` for planted cross and zero-coefficient cross; `E=0` for monochrome triple, generic, and duplicate controls. |
| Does full union length suffice? | **No.** Planted cross and monochrome controls have the *same* full union length `L_012 = C(D,2)+1` at every `b=4,6,8` (`154, 991, 3487`). Only the seven colour-subset lengths separate them: monochrome gives `L_0=C(M,2)+1` and pair lengths containing colour 0 plus 1, which cancels to `E=0`. |
| Incidence / recovery | All planted cross triples recovered and verified (`xG=Q`, relation sum `O`). Zero-target-coefficient planted triple detected geometrically but **discarded** (`C=0`, `A=0`). Monochrome and generic give no cross-colour hit. Duplicate listed points/pair sums rejected and resampled; off-cubic fourfold control rejected. |
| Construction cost | Pair formation `3M=D=1.5N-O(sqrt N)=Theta(N)` group additions; line dualization `Theta(N)`. But exact detection via incidence/localization costs `C(D,2)~1.125N^2=Theta(N^2)` pair intersections and localizations; direct cubic meet-in-the-middle baseline costs `M^2~N^2/4=Theta(N^2)` with `O(N)` memory. |
| Dense Jacobian route | Product degree `D=3*C(b,2)~1.5N` (where `N=b^2`). Dense degree-`D` bivariate/homogeneous expansion already has `C(D+2,2)~ (9/8)N^2 = Theta(N^2)` coefficients. Graded saturation matrix at degree `2D-2` has `Theta(N^4)` entries. **Stop rule triggered at dense expansion; dense saturation not implemented.** |
| Near-linear presentation? | A syntactic product-tree/AD circuit for `F,F_U,F_V,F_W` has `O(D log D)=O(N log N)` gates, and the local quotient at a *supplied* point is `O(1)` (at most 3 incident lines). No near-linear way to extract the global excess/saturated length from it was found: candidate location or summation still costs `Theta(N^2)` (or `Theta(N^2)` coefficients / `Theta(N^4)` graded matrix). |
| Ceiling | One-shot witness would require near-linear construction+localization and constant hit probability. `mu=C(b,2)^3(1-1/r)/r -> 1/8`, so one-shot hit probability is constant (~`0.1175` Poisson, lower bound `1/9=0.1111`). Construction is `Theta(N^2)`, so expected cost per witness stays `Theta(N^2)`. Ceiling **not reached**. |

---

## 1. Geometry and local algebra

### 1.1 Six-term relation from a cross-colour concurrence

Let `E` be a smooth plane cubic over `F_p` (`p>3`) with origin `O` and prime
subgroup order `r`, and let `Q = xG` be the target (`x` hidden). Three
disjoint lists of `b` public labeled points are `P_{c,i} = a_{c,i}G +
c_{c,i}Q`, `c in {0,1,2}`, `i=1..b`, with public labels `(a,c) mod r`.
Within colour `c` form the `M=C(b,2)` pair sums

```
S_{c,ij} = P_{c,i} + P_{c,j} = (a_i+a_j)G + (c_i+c_j)Q.
```

Dualize each affine plane point `S=(x_S,y_S)` on the Weierstrass cubic to the
line `x_S U + y_S V + W = 0` in the dual plane. Three dual lines from three
colours are concurrent at a point `q` iff the three primal pair sums are
collinear on `E`, iff, by the cubic group law,

```
S_{0,i1j1} + S_{1,i2j2} + S_{2,i3j3} = O,
```

i.e. the six listed points sum to `O` (two per colour). If the summed public
labels satisfy `A + x C = 0 (mod r)` with `A = sum a_i`, `C = sum c_i`, then
`C != 0` recovers `x = -A/C mod r`; `C = 0` is discarded as uninformative
(and then also `A=0`). Verification checks the group sum is `O` and
`x_cand G = Q`.

A line meets a smooth cubic in at most three distinct points. With distinct
pair sums, four distinct dual lines cannot be concurrent (*fourfold
concurrence excluded*). A duplicate pair sum makes two dual lines coincide:
the line product has a repeated factor, its singular locus is not isolated
and the local length is infinite. Duplicates are therefore rejected and
resampled before any Jacobian computation.

### 1.2 Local and saturated lengths

For a nonempty colour subset `S <= {0,1,2}`, let `F_S = product` of the dual
lines of colours in `S` (degree `D_S = |S| M`). The singular scheme is defined
by the saturated Jacobian ideal `(F_S, F_{S,U}, F_{S,V}, F_{S,W})` in the
projective plane (equivalently, affine `(F_S, F_{S,u}, F_{S,v})` on charts).
At a singular point `q` where exactly `m` lines of `F_S` meet and the other
factors are units, local coordinates give

```
F_loc(u,v) = product_{i=1}^m (alpha_i u + beta_i v)
```

with `m` distinct linear factors. For `char k ∤ m` (our `p=300007`),
Euler's identity puts `F_loc` in `(F_u,F_v)`, and `F_u,F_v` are coprime
homogeneous forms of degree `m-1`; the local quotient is a complete
intersection of length `(m-1)^2` with Hilbert series
`(1+t+...+t^{m-2})^2`.

| Ordinary point | Local Jacobian length | Hilbert function (exact) |
| --- | ---: | --- |
| smooth point (`m=1`) | 0 | — |
| node (`m=2`) | 1 | `[1]` |
| triple (`m=3`) | 4 | `[1,2,1]` |
| fourfold (`m=4`, excluded on cubic) | 9 | `[1,2,3,2,1]` |
| 3 general lines, 3 separate nodes | `1+1+1=3` | three copies `[1]` |

The script verifies these exact dimensions over `Q` and over `F_p` by
degree-graded Gaussian elimination on the local ideal `(F,F_u,F_v)`, and
also verifies the dense product has `F=F_U=F_V=F_W=0` at the planted triple
point. (Including `F` matters: the gradient ideal `(F_U,F_V)` alone can have
off-curve critical points; the singular scheme of the curve includes `F`.)

Summing over all projective singular points gives the saturated global
length, which for a squarefree arrangement of `D_S` lines is

```
L_S = sum_q local_length(q) = C(D_S,2) + sum_{q: m_S(q)>=3} C(m_S(q)-1, 2).
```

The script checks this identity against the exact local-quotient sum for
every colour subset in every valid scenario (`formula_check=True` everywhere).
For a point `q` with colour incidence counts `(n_0,n_1,n_2)` and
`f(m)=max(m-1,0)^2` the inclusion-exclusion weight is

```
E(q) = f(n0+n1+n2) - f(n0+n1) - f(n0+n2) - f(n1+n2) + f(n0) + f(n1) + f(n2).
```

When `n0+n1+n2 <= 3`, `E(q)=1` iff `(n0,n1,n2)=(1,1,1)`, and `E(q)=0` for
every monochrome, mixed, double or generic pattern. Summing over `q` gives
`E = # cross-colour (1,1,1) triple points`. For an excluded off-cubic
fourfold point with counts `(2,1,1)` the local length is 9 and `E=1` while
there are two cross-colour triple choices; the validator rejects
`max_incidence > 3`.

---

## 2. Exact small-field toy results

**Curve and parameter selection (charged).** Deterministic search over
`F_p` finds the ordinary prime-order curve

```
p = 300007 (19 bits, p == 3 mod 4),  E: y^2 = x^3 + 70809 x + 176798
r = #E(F_p) = 299891 (19 bits, prime), trace p+1-r = 117 != 0 (ordinary).
```

Search cost in the saved run: 8 naive point-count trials, 4.874 s (one-time
in the toy; the actual target curve parameters are public in ECDLP, but the
rule charges selection). Each scenario uses a fresh independent generator
`G = random_point()` (the group has prime order `r`), fresh hidden target
`w`, fresh `Q=wG`, and fresh random labels; public points are computed as
`aG + cQ` (two scalar multiplications per listed point).

**Scenarios per `b in {4,6,8}`.**
- `planted_cross`: one forced six-term relation across three colours, with
  random pairs and random labels; accepted only when exactly one triple
  exists and its colour counts are `(1,1,1)`.
- `planted_monochrome`: one forced triple using three pairs in colour 0
  sharing one random point, accepted only when the unique triple has counts
  `(3,0,0)` (a `K6` discussion: three *disjoint* monochrome pairs summing to
  `O` force the total of the six points to be `O`, making all 15
  perfect-matching triples concurrent; overlapping pairs avoid this forced
  multi-triple degeneracy).
- `generic`: valid arrangement with zero triple points.
- `zero_coeff`: planted cross triple with public labels satisfying
  `sum a = sum c = 0 mod r`; geometry detects the relation but recovery must
  discard `C=0`.
- Duplicate controls (`dup_within`, `dup_cross`, `dup_listed`): deliberately
  repeated pair sum within a colour, repeated pair sum across colours, or a
  repeated listed point; each is rejected and resampled to a clean generic
  arrangement.
- Off-cubic fourfold control: four explicit local lines with counts
  `(2,1,1)`, giving local length `9` and `E=1` vs two cross-colour choices;
  shows why `max_incidence > 3` must be rejected.

### 2.1 Exact saturated lengths for all colour subsets

`S=0,1,2` are single-colour products; `01,02,12` are two-colour products;
`012` is all three colours. `D_S` is the number of lines in `F_S`.

| `b` | `M` | `D` | scenario | `L_0` | `L_1` | `L_2` | `L_01` | `L_02` | `L_12` | `L_012` | `E` | triples | union excess |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| 4 | 6 | 18 | `planted_cross` | 15 | 15 | 15 | 66 | 66 | 66 | 154 | **1** | 1 `(1,1,1)` | 1 |
| 4 | 6 | 18 | `planted_monochrome` | 16 | 15 | 15 | 67 | 67 | 66 | 154 | **0** | 1 `(3,0,0)` | 1 |
| 4 | 6 | 18 | `generic` | 15 | 15 | 15 | 66 | 66 | 66 | 153 | **0** | 0 | 0 |
| 4 | 6 | 18 | `zero_coeff` | 15 | 15 | 15 | 66 | 66 | 66 | 154 | **1** | 1 `(1,1,1)` | 1 |
| 6 | 15 | 45 | `planted_cross` | 105 | 105 | 105 | 435 | 435 | 435 | 991 | **1** | 1 `(1,1,1)` | 1 |
| 6 | 15 | 45 | `planted_monochrome` | 106 | 105 | 105 | 436 | 436 | 435 | 991 | **0** | 1 `(3,0,0)` | 1 |
| 6 | 15 | 45 | `generic` | 105 | 105 | 105 | 435 | 435 | 435 | 990 | **0** | 0 | 0 |
| 6 | 15 | 45 | `zero_coeff` | 105 | 105 | 105 | 435 | 435 | 435 | 991 | **1** | 1 `(1,1,1)` | 1 |
| 8 | 28 | 84 | `planted_cross` | 378 | 378 | 378 | 1540 | 1540 | 1540 | 3487 | **1** | 1 `(1,1,1)` | 1 |
| 8 | 28 | 84 | `planted_monochrome` | 379 | 378 | 378 | 1541 | 1541 | 1540 | 3487 | **0** | 1 `(3,0,0)` | 1 |
| 8 | 28 | 84 | `generic` | 378 | 378 | 378 | 1540 | 1540 | 1540 | 3486 | **0** | 0 | 0 |
| 8 | 28 | 84 | `zero_coeff` | 378 | 378 | 378 | 1540 | 1540 | 1540 | 3487 | **1** | 1 `(1,1,1)` | 1 |

Key observations from the exact table:

1. **Excess distinguishes cross triples under inclusion-exclusion**:
   `E=1` exactly when a cross-colour triple exists; all ordinary double
   nodes and generic configurations give `E=0`.
2. **Full union length alone does not distinguish**: at every `b`, the
   monochrome control and the planted cross control have the same
   `L_012 = C(D,2)+1` and the same union excess `1`. Only the colour-subset
   values differ (`L_0`, `L_01`, `L_02` are +1 for monochrome colour 0), and
   inclusion-exclusion cancels it exactly.
3. `formula_check=True` for every entry: exact local-quotient sums agree with
   `C(D_S,2) + sum C(m_S-1,2)`.
4. On every valid cubic arrangement `max_conc <= 3`; no fourfold
   concurrence occurs, as forced by the cubic geometry.

### 2.2 Incidence, recovery and controls

- **Planted cross recovery** (all verified with `xG=Q` and pair-sum sum `O`):
  - `b=4`: `A=114214`, `C=48001` (16 bits), `x_cand=288493`, verified.
  - `b=6`: `A=95684`, `C=213677` (18 bits), `x_cand=268113`, verified.
  - `b=8`: `A=273940`, `C=12397` (14 bits), `x_cand=120302`, verified.
- **Zero target coefficient** (`b=4,6,8`): `E=1`, triple found, recovery
  returns `status=discarded_zero_target_coefficient`, `A=0`, `C=0`,
  `relation_sum_O=True`. No witness returned.
- **Monochrome** (`b=4,6,8`): unique triple `(3,0,0)`, `union_excess=1` but
  `E=0`, no cross-colour hit and no recovery. Good rejection control.
- **Generic** (`b=4,6,8`): zero triples, `E=0`, no hit.
- **Duplicates / resampling**: deliberate invalid first samples always
  rejected for the intended reason (`duplicate_pair_sum` or
  `duplicate_listed_point`) and resampled; accepted clean arrangements have
  zero triple points. At `b=6 dup_within` took 3 attempts (2 rejected); at
  `b=8 dup_cross` took 3 attempts (2 rejected); all others 2 attempts (1
  rejected). Random planted runs rejected accidental extra triple patterns:
  `b=8 planted_cross` needed 3 attempts (2 rejected `accidental_triple_pattern`),
  `b=8 planted_monochrome` needed 4 attempts (3 rejected); all smaller `b`
  and other scenarios accepted on attempt 1. Duplicate lines mean a repeated
  factor and non-isolated singular locus, so rejection precedes localization.
- **Fourfold exclusion**: `max_conc <= 3` in every valid run. Synthetic
  off-cubic lines `u, v | u+v | u+2v` with counts `(2,1,1)` give
  `L_0=1,L_1=0,L_2=0,L_01=4,L_02=4,L_12=1,L_012=9`, `E=1`, local length `9`
  vs two cross-colour triples; validator rejects `max_conc > 3`.

### 2.3 Generic hit/miss Monte Carlo (no planting)

20 fresh generic trials per `b` (fresh generator, target, labels; baseline
`M^2` lookup detector; `r=299891`):

| `b` | trials | hits | recovered/verified | discarded `C=0` | theoretical `mu` | Poisson `1-e^{-mu}` | observed rate |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 20 | 0 | 0 | 0 | 0.0007203 | 0.00072 | 0.000 |
| 6 | 20 | 0 | 0 | 0 | 0.0112541 | 0.01119 | 0.000 |
| 8 | 20 | 4 | 4 | 0 | 0.0731997 | 0.07058 | 0.200 |

The four `b=8` hits occurred at baseline lookups `688, 334, 17, 39` and all
recovered a verified `x` (`C = 263643, 9117, 247119, 123614`). This is a
high-side small-sample fluctuation for 20 trials (expected 1.46 hits,
`P(X>=4) ~ 5.6%`); it is not exponent evidence. The theoretical mean
`mu=C(b,2)^3(1-1/r)/r` and the planted controls are the meaningful checks.

---

## 3. Measured construction cost and the stop rule

### 3.1 Stage counts and timings in the toy

Exact counts are deterministic; timings below are from the saved output run
(noisy at millisecond scale, indicative only).

| Stage | `b=4` (`M=6,D=18`) | `b=6` (`M=15,D=45`) | `b=8` (`M=28,D=84`) |
| --- | ---: | ---: | ---: |
| listed points / labels | 12 / 12 (label bits 456) | 18 / 18 (684 bits) | 24 / 24 (912 bits) |
| pair sums `3M=D` | 18 | 45 | 84 |
| line coords raw `D*3n` bits | 1,026 | 2,565 | 4,788 |
| distinct singular points (planted cross) | 151 | 988 | 3,484 |
| incidence pair intersections `C(D,2)` | 153 | 990 | 3,486 |
| local quotient calls (planted cross) | 154 | 991 | 3,487 |
| baseline lookups `M^2` | 36 | 225 | 784 |
| `F_all` dense coefficients `C(D+2,2)` | 190 | 1,081 | 3,655 |
| all 7 subsets dense coefficients | 547 | 2,977 | 9,919 |
| `F_all` raw bits / Python bytes | 3,610 / 8,152 | 20,539 / 41,964 | 69,445 / 137,132 |
| incidence dict Python bytes | 55,928 | 370,180 | 1,320,464 |
| partial coeffs each (3 partials) | 171 (513) | 1,035 (3,105) | 3,570 (10,710) |
| graded matrix entries at `d=2D-2` (not formed) | 323,190 | 12,435,525 | 150,239,880 |

Saved-run timings for `b=8 planted_cross` (3 attempts): list+attempts+quick
validation ~0.08 s; pair formation ~0.0002 s; dualization ~0.00002 s;
incidence 3,486 pairs ~0.01 s; local quotient sums 3,487 calls ~0.12 s;
baseline 784 lookups ~0.002 s; recovery+verification ~0.0001 s; dense
all-subsets expansion ~0.13 s; total scenario ~0.4 s. Parameter selection
alone was ~4.9 s (8 point-count trials) in the saved run; total script
runtime was 6.420 s (saved output). Tiny timings are
dominated by Python overhead and run-to-run noise, so use the
operation/bit counts for scaling, not raw microseconds.

**Exact locate-witness cost (planted_cross; deterministic scan order):**

| `b` | baseline hit lookup / `M^2` | incidence first-cross pair step / `C(D,2)` | dense route |
| ---: | ---: | ---: | --- |
| 4 | 33 / 36 | 85 / 153 | not located (would need saturation) |
| 6 | 168 / 225 | 449 / 990 | not located |
| 8 | 455 / 784 | 1267 / 3486 | not located |

For `zero_coeff` the corresponding positions were baseline `35/36, 160/225,
31/784` and incidence `86/153, 417/990, 155/3486`; all still require
`Theta(N^2)` worst-case / expected scanning. Baseline density is `M^2`
group additions (`O(N)` hash memory); incidence grouping is `C(D,2)`
intersections and local quotient calls (`Theta(N^2)` points/sets memory);
dense expansion forms `Theta(N^2)` coefficients and cannot identify the
point without a full saturation/localization pass.

### 3.2 Dense expansion and saturation sizes

With `N=b^2`:

```
M = C(b,2) = (N-b)/2 ~ N/2
D = 3M = 3b(b-1)/2 = (3/2)N - (3/2)sqrt(N) = Theta(N)   (D/N -> 1.5, toy 1.125,1.25,1.3125)
```

A dense degree-`D` bivariate (or homogeneous `P^2`) product has

```
C(D+2,2) = (D+1)(D+2)/2 ~ D^2/2 ~ (9/8)N^2 = Theta(N^2) coefficients.
```

- `F_all` at `b=8`: 3,655 coefficients (`D=84`), max coefficient bit length
  19 (`p` is 19 bits), raw 69,445 bits, Python object 137,132 bytes. All
  seven colour subsets sum to 9,919 coefficients. Each of the three
  homogeneous partials has 3,570 coefficients (10,710 total), or with `F`
  about `4.5N^2` coefficients asymptotically.
- Sequential multiplication by linear factors costs
  `sum_{d=0}^{D-1} C(d+3,2) = C(D+3,3) ~ D^3/6 = (9/16)N^3` field ops (lower
  order corrections), already cubic in field ops; output-size-optimal fast
  product tree/FFT still needs `Theta(N^2 polylog N)` field ops and
  `Theta(N^2 n)` peak bits for coefficients.
- Graded saturation matrices for `J=(F_U,F_V,F_W)`, generators degree
  `D-1`: in degree `d`, rows `C(d+2,2)`, columns `3 C(d-D+3,2)`. At
  `d=2D-2`: rows `~2D^2 ~ 4.5N^2`, columns `~1.5D^2 ~ 3.375N^2`, entries
  `~3D^4 = 15.1875 N^4 = Theta(N^4)` field entries. At `b=8` (`d=166`):
  14,028 rows, 10,710 columns, **150,239,880 entries** for one degree matrix
  (not formed). Raw payload would be `Theta(nN^4)` bits; elimination cost
  much larger.
- **Largest dense polynomial formed in toy**: `F_all` at `b=8` with 3,655
  coefficients / 69,445 raw bits / 137,132 Python bytes. **Largest single
  object overall in toy**: incidence dictionary at `b=8` generic,
  1,321,164 Python bytes (3,486 distinct singular points; raw coordinate
  bits 198,702, plus sets/tuples). Both are `Theta(N^2)`-type objects; the
  dense route additionally faces `Theta(N^4)` graded matrices.

### 3.3 Is there a near-linear presentation or localization?

- **Syntactic presentation yes, extraction no.** Because `F` is given as a
  product of `D` linear forms, a product tree with automatic differentiation
  gives arithmetic circuits for `F,F_U,F_V,F_W` with `O(D log D)=O(N log N)`
  gates; no dense expansion is needed to *write down* the generators. Local
  quotient computation at a *supplied* point `q` is `O(1)` field operations
  (only the `<=3` lines through `q` matter; at most tiny `4x4` graded
  matrices). This is not the bottleneck.
- **The bottleneck is global localization.** Finding a triple point among
  `D=Theta(N)` lines requires testing/aggregating `C(D,2)=Theta(N^2)` line
  pairs, or in cubic group terms testing `M^2=Theta(N^2)` pair-sum
  combinations. The exact saturated length is a sum over `Omega(N^2)`
  singular points (`C(D,2)` nodes plus excess). Dense expansion replaces
  candidate search by `Theta(N^2)` coefficients and then needs
  `Theta(N^4)`-entry graded saturation matrices. No small presentation or
  localization was found that avoids both quadratic candidate enumeration
  and dense degree-`D` expansion; detecting a triple concurrence among
  these structured lines is the same six-term relation search problem.

### 3.4 Stop rule verdict

**Stopped** at the dense degree-`N_degree` expansion stage: with `N=b^2`,
the product degree is `D=3*C(b,2)~1.5N`, and its dense bivariate expansion
has `C(D+2,2)~ (9/8)N^2 = Theta(N^2)` entries. This already violates the
one-target `N^{1+o(1)}` budget by a factor `N^{1-o(1)}` in entries and
`N` in bits (`n` bits per coefficient). The full graded saturation path
would require `Theta(N^4)` matrix entries at degree `2D-2`. The dense
saturation implementation was therefore **not implemented**; the exact toy
lengths were computed by `O(D^2)` incidence+localization instead, and the
direct cubic baseline was measured for comparison. Both are `Theta(N^2)`
in the exponent (`M^2~N^2/4` vs `C(D,2)~1.125N^2`), with the baseline
strictly cheaper in operations and memory.

---

## 4. Full material cost accounting (asymptotic, one target)

Let `n=log_2 r` bits, `b=ceil(r^{1/6}) ~ 2^{n/6}`, `N=b^2 ~ 2^{n/3}`,
`M~N/2`, `D~1.5N`. No preprocessing, logarithm labels, auxiliary powers or
distinguished-point tables are assumed free.

| Stage | Field/group operations | Bit/memory accounting |
| --- | --- | --- |
| Parameter selection / validation | Toy: 8 point counts, 4.874 s saved; target curve given in ECDLP, public validation only | `O(n)` bits for `p,a,b,r,G,Q`; curve order check not free if computed |
| Public labels + 3 lists of `b` points | `3b` points, `6b` scalar mults `~O(b log r)` group ops (`b log r = N^{1/2+o(1)}`, sublinear in `N`) | `3b` labels = `6bn` bits; point coordinates `3b*2n` bits |
| Pair formation + dualization | `3*C(b,2)=D=1.5N-O(sqrt N)` group additions; `D` line duals `O(D)` field ops | labels `6bn` bits; `D` lines `3nD~4.5nN` bits = `N^{1+o(1)}` |
| Direct baseline (cubic meet-in-the-middle) | Build `M` map + `M^2 ~ N^2/4 = 2^{2n/3-2}` group add/lookups; finds all cross triples using cubic third-intersection hash | hash `O(M)` points = `O(Nn)` bits = `2^{n/3+o(1)}` bits; time `Theta(N^2)` |
| Incidence + local quotient saturation | `C(D,2) ~ 1.125N^2` pair intersections and `Theta(N^2)` localizations; each local quotient `O(1)` (<=3 lines) | Grouping all points `Theta(N^2 n)` raw bits (~`2^{2n/3+o(1)}` bits); streaming baseline avoids this memory |
| Dense `F_S` expansion | `F_all`: `C(D+2,2)~ (9/8)N^2` coefficients; sequential `C(D+3,3) ~(9/16)N^3` field ops; fast product `Theta(N^2 polylog N)` | `F_all` raw `~ (9/8)nN^2` bits = `2^{2n/3+o(1)}` bits; with 3 partials ~`4.5nN^2` bits |
| Graded saturation matrices | Degree `2D-2` matrix `~2D^2` rows x `~1.5D^2` cols, `~15.19 N^4` entries; elimination far larger | Raw `Theta(nN^4)` bits = `2^{4n/3+o(1)}` bits |
| Witness extraction / verification | Sum 6 labels mod `r` (`O(1)` n-bit ops); if `C!=0`, `x=-A/C mod r` (`O(log r)` field ops); verify `xG=Q` and sum `O` (`O(log r)` group ops) | `C` bits `<= n`; `O(n)` temporary bits; measured toy 0.00008 s at `b=8` |

Leading log2 values printed by the script for `n=64,128,256`:

| `n` bits | `log2 N` | `log2(M^2)` baseline | `log2(dense coeffs)` | `log2(Macaulay entries)` |
| ---: | ---: | ---: | ---: | ---: |
| 64 | 21.33 | 40.67 | 42.84 | 89.26 |
| 128 | 42.67 | 83.33 | 85.50 | 174.59 |
| 256 | 85.33 | 168.67 | 170.84 | 345.26 |

For a 256-bit `r`, the dense coefficient list alone has `~2^{170.84}`
field elements (`~2^{426.8}` raw bits), or `~2^{374}` bytes; the graded
matrix has `~2^{345.26}` field entries (`~2^{601.3}` raw bits). The
one-target budget is `N^{1+o(1)} = 2^{85.33+o(1)}` field ops. Both the
baseline and every Jacobian-scheme route here are `Theta(N^2)` or worse.

### 4.1 Hit probability, retries and ceiling

From direction 03, before deletions

```
mu(b) = C(b,2)^3 (1 - 1/r) / r.
```

At `b=ceil(r^{1/6})`, `b^6/r in [1,1+o(1)]` and
`C(b,2)^3 = b^3(b-1)^3/8 ~ b^6/8 ~ r/8`, so `mu -> 1/8`. One-shot success
is at least `mu/(1+mu) -> 1/9 = 0.1111` (pairwise-independence bound) and
heuristically `1-exp(-1/8) = 0.1175` (Poisson). Charge setup + construction
per trial; on a miss restart with fresh labels/target (no free tables). A
constant-probability one-shot witness is therefore plausible *if* the
detector were near-linear. Here, even with `p_hit ~ 1/9`, expected cost per
witness is `~9 * Theta(N^2) = Theta(N^2)` (with fresh setup each trial),
still `N^{1-o(1)}` times over budget. Duplicate/identity/zero-target-coefficient
deletions reduce accepted density only by `O(1/r)`-type factors in the toy
and `o(1)` asymptotically (charged to direction 03); zero-target-coefficient
hits are explicitly discarded after detection.

**Ceiling: not reached.** The direction's ceiling ("a one-shot witness if
construction and localization are near-linear and useful hits have constant
probability") fails the near-linear construction/localization requirement:
`Theta(N^2)` pair intersections or `Theta(N^2)` dense coefficients, plus
`Theta(N^4)` graded saturation matrices if done densely. There is no
practical ECDLP speedup, no `O(n^{1/3})` algorithm, and no exponent claim.

---

## 5. Exact toy vs asymptotic claim — separation

- **Exact toy (verified):** finite-field curve `p=300007`, `r=299891`,
  `b=4,6,8`; exact local quotient dimensions over `Q` and `F_p`; exact
  saturated lengths for all 7 colour subsets; exact relation recovery and
  discards; duplicate/fourfold/zero-coefficient controls; toy timing,
  coefficient counts and bit sizes.
- **Asymptotic (formal cost accounting only):** parameter dictionary
  `b=r^{1/6}`, `N=b^2`, `M=C(b,2)`, `D=3M`; dense degree-`D` expansion has
  `C(D+2,2)~ (9/8)N^2=Theta(N^2)` coefficients; sequential product
  `Theta(N^3)` field ops (or `Theta(N^2 polylog N)` fast product); graded
  matrix `Theta(N^4)` entries; baseline `M^2~N^2/4`; hit probability
  `mu->1/8`. No empirical large-`b` scaling or practical ECDLP run was
  performed or claimed.

## 6. File list

Created (no existing files modified):
- `C12_TRIPLE_SINGULARITY_OPTION.md` (this report)
- `c12_triple_singularity_toy.py` (deterministic stdlib-only toy)
- `c12_triple_singularity_output.txt` (saved output; runtime 6.420 s)
