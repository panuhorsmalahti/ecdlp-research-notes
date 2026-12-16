# Oriented half-orbit divisors and rational difference equations (Direction 3)

**Code:** `oriented_half_orbit_toy.py` · **output:** `oriented_half_orbit_output.txt`
(stdlib + sympy; deterministic; **0.48 s**; no existing files modified)

**Scope:** ordinary prime-field ECDLP, `E/F_p`, `#E(F_p)=n` odd prime, `G` a
generator, `p>3`, `n≠p`. Everything below is for this scope; no general
impossibility claim is made.

## Verdict

**Close this formulation.** The oriented divisor does produce an exact
bounded-degree translation quotient, but that quotient is only a local
first-order difference equation. It does **not** give an efficient
half-orbit predicate or scalar-bit recovery. Concretely:

- Proved: the minimal correction point is `R=[4^{-1}]G`, and the quotient is a
  degree-3 rational function supported at four known orbit indices. The
  actual quotient is an explicit formula times a nonzero constant `κ∈F_p^*`.
- Proved: translation equations have rank `n-1`; all prefix-product
  identities and all doubling-prefix identities lie in the same span (rank
  increment **0**). Inversion adds exactly **one** scalar-normalization
  constraint; Frobenius adds **0** (it fixes `E(F_p)` pointwise and the
  divisor is already `F_p`-rational).
- Proved: doubling gives no bounded quotient; `F(2P)/F(P)` has degree
  `Θ(n)`. Measured support of `[2]^*div(F)-div(F)` is `≈n/2`.
- Proved: evaluating zero/pole of `F` at `Q=kG` is equivalent to deciding
  `k∈{1,…,h}` (half-orbit membership), with one known cancellation point
  `r0=4^{-1} mod n`. `F` has degree `h≈n/2`; the difference equation on
  rational points only has jumps at the four **known scalar indices**
  `{0,r0-1,r0,h}` and collapses to `0=0` / `∞=∞` elsewhere. It does not
  reconnect local data to an unknown scalar index without walking/inverting
  the orbit.
- Cost: `R` itself costs `O(log n)` group ops and `O(1)` field ops to
  evaluate, but `R` alone carries no half-bit signal (character correlations
  `O(1/√n)` in the fixtures). Solving the difference equation is an orbit
  prefix product: `O(n)` naive, at best the known structured interval-product
  baseline `n^{1/2+o(1)}` (equal to rho), not the required `n^{1/3}`.
  Reaching `n^{1/3}` would require a separate fast interval-product/evaluation
  breakthrough (Direction 1), not supplied by orientation geometry.

Empirical exact checks pass on T101, T211, T1009 and additional ordinary
small curves T137, T109. Empirical parts are labelled below.

---

## 1. Proved: divisor class, correction, and `F`

Let `h=(n-1)/2` and

```
D = sum_{i=1}^h [iG] - sum_{i=1}^h [-iG].
```

Identifying `Pic^0(E)` with `E` by `[P]-[O] ↔ P`,

```
[D] = 2 (sum_{i=1}^h i) G = ((n^2-1)/4) G ≡ -4^{-1} G (mod n).
```

Let `r0=4^{-1} mod n`, `R=[r0]G`, and `C=[R]-[O]`. Then `[C]=R`,
`[D+C]=0`, so

```
div(F) = D + [R] - [O]
```

is principal. Since the divisor is `F_p`-rational, `F` may be taken over
`F_p` and is unique up to `F_p^*` (same divisor). Its zero and pole divisors
are

```
(F)_0 = sum_{i=1}^h [iG] + [R],      (F)_∞ = sum_{i=1}^h [-iG] + [O],
```

with multiplicity `2` at `R` if `r0≤h` (zero overlaps `+half`), or cancellation
of the pole at `R` if `r0>h`. Thus `deg F = h+1` if `r0≤h`, `h` if `r0>h`;
always `Θ(n)`. Any other bounded-support correction differs by a bounded
rational function `h0`, changing `F` to `F·h0` and `R` to
`R·h0(P+G)/h0(P)`; this does not change the degree/support conclusions or
the zero-pole classification difficulty.

## 2. Proved: exact translation quotient `R`

Let `H=[h]G=-G/2` and `A=R-G=[r0-1]G`. Direct comparison of translated
divisors gives

```
T_{-G*}D - D = [O] + [-G] - 2[H],
T_{-G*}C - C = [R-G] - [-G] - [R] + [O],
```

hence

```
div(F(P+G)/F(P)) = [A] + 2[O] - [R] - 2[H].        (1)
```

For a line `L_{P,Q}(X)=y_X-y_P-λ_{P,Q}(x_X-x_P)` (tangent if `P=Q`) and
`l_H=L_{H,H}`, an explicit representative with divisor (1) is

```
R0(P) = (x(P)-x_A)(x(P)-x_G) / ( L_{R,-G}(P) · l_H(P) ).      (2)
```

Indeed `div((x-x_A)/L_{R,-G})=[A]+[O]-[-G]-[R]` and
`div((x-x_G)/l_H)=[O]+[-G]-2[H]`; their sum is (1). Consequently:

- `R0` is a **degree-3** map `E→P^1`: zeros `[A]+2[O]`, poles `[R]+2[H]`;
  **support is four distinct points** `{O,A,R,H}` (four orbit indices
  `{0, r0-1, r0, h}` with coefficients `+2,+1,-1,-2`).
- The actual quotient is `F(P+G)/F(P)=κ·R0(P)` for a nonzero constant
  `κ∈F_p^*` (line-normalization/divisor constant). Scaling `F` cancels in
  the quotient, so `κ` is fixed by the divisor and convention (2); the
  normalized `R0` is unique up to constant, as expected. In the fixtures
  `κ = 17, 68, 25, 11, 81` for T101, T211, T1009, T137, T109.
- `D - T_{-G*}D = 2[H]-[O]-[-G]` has support **3**; adding the correction
  adds one point, giving support **4** for `R`.

So `R` is indeed explicitly constructible in constant field work from
`E,G,n`, without enumerating the orbit. The catch is Section 4.

## 3. Proved: what the difference equation determines, and what it does not

Let `τ(P)=P+G`. The equation `F(P+G)=R(P)F(P)` (as rational functions)
determines `F` up to multiplication by a rational function invariant under
`τ`. Nonconstant `τ`-invariant functions on `E` factor through the degree-`n`
isogeny `E→E/<G>`, hence have degree at least `n`; they cannot have the
prescribed half-orbit divisor (bounded degree `<n`). Thus with the
prescribed divisor `div(F)=D+C`, or any degree-`<n` ansatz, `F` is unique
up to a scalar, and the scalar does not affect zero/pole classification.

Along a generic orbit `X+kG` avoiding the divisor supports,

```
F(X+mG) = F(X) ∏_{j=0}^{m-1} R(X+jG).                          (3)
```

Equation (3) is exactly a prefix product (length-`m` translation quotient);
computing one value requires either `m` factors or a fast structured
prefix-product algorithm. Equivalently, on the rational orbit `kG`, let
`x_k=ord_{kG}(F)`. Then (1) is the valuation recurrence

```
x_{k+1} - x_k = r_k,   r_k=+2 at 0, +1 at r0-1, -1 at r0, -2 at h, else 0.
```

Its solution is piecewise constant with jumps at those four **known scalar
indices**; `x_k=+1` on the positive half (with `+2` at `R` if `r0≤h`),
`-1` on the negative half, `-1` at `O`; if `r0>h` the point `R` has
`x_R=0` (finite nonzero `F(R)`). For rational `P` away from those four
indices, `F(P)` and `F(P+G)` are both `0` (positive half) or both `∞`
(negative half), so (1) is literally `0=0` or `∞=∞`; `R(P)` is finite
nonzero. **No pointwise finite value is transported across the orbit**, and
the equation reveals no sign/orientation at an arbitrary unknown point.

**Half-predicate equivalence (proved).** For `Q∈E(F_p)\{O,R}`,
`F(Q)=0` iff `Q=[k]G` with `1≤k≤h`; `F(Q)=∞` iff `k∈{h+1,…,n-1}`.
Equivalently, with `x_i=x(iG)` and `Y_half` the degree-`≤h-1` interpolation
polynomial through `(x_i,y_i)`, `1≤i≤h`, one has for every nonzero rational
point `Q=(x_Q,y_Q)`: `Q` is in the positive half iff `y_Q=Y_half(x_Q)`
(and in the negative half iff `y_Q=-Y_half(x_Q)`). Evaluation of the
half-predicate is therefore evaluation of a degree-`h≈n/2` orbit-structured
polynomial/rational function at `x_Q`, not an `O(1)` local function.

## 4. Proved: symmetries supply only translation identities + one scalar

Work with divisor coefficients `x∈F_ℓ^n` on the rational orbit, `ℓ∤2n`
(rank is characteristic-independent for `ℓ∤2n`; tested with
`ℓ=1,000,003`). Let `T_k` denote row `e_{k-1}-e_k` of the translation
equation `x_k-x_{k-1}` (with RHS `r_k`).

**Translation.** The `n` rows `T_k` form the cyclic difference matrix on
`F_ℓ^n`; its rank is `n-1` (kernel constants). Equivalently, after fixing
the scalar/degree normalization the divisor is uniquely determined.

**Prefix products.** For every length `L`, `F(P+LG)/F(P)=∏_{j=0}^{L-1}R(P+jG)`
has divisor `sum_{j=0}^{L-1} div(R)(P+jG)`; the homogeneous row is a sum of
consecutive `T_k`, hence lies in the translation row span. Adding all prefix
rows gives rank still `n-1` (zero increment). Double-step prefix
`F(P+2G)/F(P)=R(P)R(P+G)` is `T_k+T_{k+1}`, also zero increment.

**Inversion.** Let `ι(P)=-P`. Since `ι_*D=-D` and `ι_*C=[-R]-[O]`,

```
div(F(P)F(-P)) = [R]+[-R]-2[O] = div(x(P)-x_R),
so  F(P)F(-P)=c·(x(P)-x_R),   c∈F_p^*.                     (4)
```

Scaling `F` by `λ` scales `c` by `λ²`; `c` is a free normalization scalar
(our Miller normalization gave `c=-1` on all five fixtures). In coefficient
space inversion adds rows `e_k+e_{-k}` (with symmetric RHS from
`div(x-x_R)`); their row span has dimension `(n+1)/2`, and its image modulo
the translation span (the sum hyperplane) is 1-dimensional, so full
translation+inversion rank is `n` with increment exactly **+1**. This is the
normalization constant, not orientation/sign information about an unknown
scalar. Compatibility of (4) with translation reduces to the identity
`R(-P)(x(P)-x_R)=R(P-G)(x(P-G)-x_R)`, automatic from (1).

**Frobenius.** Let `π` be `p`-power Frobenius. Since `E(F_p)` and the
divisor `D+C` are `π`-invariant, `π^*div(F)=div(F)`, hence `F^π=λF`;
rescaling removes `λ` (Hilbert 90), and our Miller `F` has coefficients in
`F_p`, so `F^π=F`. On rational points `π(P)=P`, hence `F(P)^p=F(P)` is a
tautology; on extension points `F(P^p)=F(P)^p` is coefficient rationality.
Frobenius contributes **0** constraints (confirmed on generic `F_{p^2}`
points where `P^p=-P`).

**Doubling.** `deg(F∘[2])=4 deg(F)=Θ(n)`, so `F(2P)/F(P)` is a rational
function of degree `Θ(n)`; no bounded-degree doubling quotient exists. On
the rational orbit the coefficient vector of `[2]^*div(F)` is `x_{2k}`;
`x_{2k}-x_k` is nonzero at `≈n/2` indices (proved degree growth; exact
support measured empirically). The composed translation equation
`F(2P+2G)/F(2P)=R(2P)R(2P+G)` is only a length-2 prefix identity. So
doubling supplies no additional bounded constraint and no independent rank;
it is useful only as a permutation of the input orbit if a predicate were
already available.

## 5. Experiments (exact toy constructions)

Fixtures: T101, T211, T1009 from the workspace plus T137
(`p=137,a=4,b=1,n=157,G=(0,1)`) and T109 (`p=109,a=2,b=4,n=127,G=(0,107)`);
both `r0≤h` and `r0>h` cases occur. For each: `p,n` primality, nonsingularity,
`#E=n` by direct point count, `[n]G=O`, orbit generation and distinctness
asserted. `F` is evaluated independently as a Miller product over the
explicit divisor list; `R0` is evaluated by (2) at 5 generic points in
`E(F_{p^2})\E(F_p)` per curve.

| fixture | n | h | r0 | F zero/pole deg | κ | c_inv | dbl support/n | random ctrl T-diff/n | `|corr_R|√n` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T101 | 107 | 53 | 27 | 54 | 17 | 100=-1 | 54/107=.505 | .520 | 2.69 |
| T211 | 227 | 113 | 57 | 114 | 68 | 210=-1 | 114/227=.502 | .529 | 1.23 |
| T1009 | 1013 | 506 | 760 | 506 | 25 | 1008=-1 | 507/1013=.500 | .510 | 2.72 |
| T137 | 157 | 78 | 118 | 78 | 11 | 136=-1 | 79/157=.503 | .524 | 1.34 |
| T109 | 127 | 63 | 32 | 64 | 81 | 108=-1 | 65/127=.512 | .509 | .75 |

Checks/output (`oriented_half_orbit_output.txt`):

- **Divisor identities:** `D` class `=-R`, translation divisor vector
  exactly `[2 at 0, +1 at r0-1, -1 at r0, -2 at h]`, support 4 (`R`);
  `D-T_{-G*}D` support 3.
- **Quotient identity:** `F(X+G)/F(X)=κ R0(X)` at all 5 generic `F_{p^2}`
  points per fixture, 0 mismatches; `κ∈F_p^*` constant across points
  (values above). `F(X)F(-X)=c(x-x_R)` with constant `c=-1` in this
  normalization; `F(X^p)=F(X)^p` verified.
- **Ranks** (`ℓ=1,000,003`): for every fixture, local prefix ranks for
  `L=8,16,32,64,128`: `rank(T_prefix)=L`, `rank(+prefix rows)=L`; full
  translation rows `rank=n-1`; adding all inversion rows `rank=n`
  (increment exactly 1); adding all prefix rows `rank=n-1`; adding all
  doubling-prefix rows `rank=n-1`; Frobenius rows are zero (increment 0).
- **Random balanced controls:** a uniformly random balanced oriented
  divisor on the same orbit has translation-difference support
  `0.51–0.53 n` (vs special support 3 for `D`, 4 including correction).
  Thus the bounded quotient is special to the known interval half-orbit;
  generic orientation data has no bounded quotient.
- **Half-bit correlation probe:** with `k∈1..n-1` excluding special
  points and bit `+1` on `1..h`, `-1` on `h+1..n-1`, quadratic-character
  correlations of `R(kG)` satisfy `|corr|√n = 0.75..2.72` (Weil-scale
  `O(1/√n)`), and `x,y` character correlations are `≤0.064`
  (`O(1/√n)` or exact cancellation). No constant-bias orientation signal
  from `R` values (at 256 bits this scale is `~2^{-128}`).

## 6. Cost accounting and stopping rule

| Component | Actual for oriented formulation | Required for `n^{1/3}` objective |
|---|---|---|
| Construct `R`/correction | `O(log n)` group ops + `O(1)` field ops/eval | `Õ(M)`, `M=n^{1/3}` |
| Dense `F` / interpolation `Y_half` | degree `Θ(n)`; `Ω(n)` coefficients; orbit enumeration `Θ(n)`; Miller eval `Θ(n)` per point | `Õ(M)` setup+eval |
| Solve `F(P+G)=R(P)F(P)` | generic-orbit prefix product `O(n)` naive; best structured interval-product baseline `n^{1/2+o(1)}` (rho), not implemented here | `̃O(M)` with new structured sum/product compression |
| Query predicate at `Q+tG` | needs `F(Q)` zero/pole classification, i.e. half-orbit membership / degree-`h` evaluation; `R(Q+tG)` alone gives no signal | polylog calls after `̃O(M)` setup |
| Inversion/Frobenius/doubling | 1 scalar normalization; 0; `Θ(n)`-degree quotient / prefix identity | no independent rank increase |

**Scalar-bit reduction (proved).** If a half-predicate `b(P)=1` iff
`log_G(P)∈[1,h]` were evaluable in `o(n^{1/2})` (in particular `n^{1/3}`)
field/group work, querying `P_j=[2^j]Q` for `j=0..log n` gives
`floor(2·{2^j k/n}) = 1 iff (2^j k mod n)>h`, i.e. the binary digits of
`k/n`; verify and recover `k`. This is why an efficient predicate would be
a breakthrough, but the oriented divisor provides no efficient predicate:
`R` is cheap yet does not encode the jump orientation pointwise, and the
difference equation is only a prefix product / known-jump valuation
recurrence.

**What is proved vs empirical vs open.**

- **Proved:** divisor classes and correction; exact quotient `R0` formula,
  degree 3, 4-point support, constant `κ`; uniqueness up to scalar and
  nonconstant periodic solutions degree `≥n`; inversion identity and only
  one normalization row; Frobenius triviality on rational points; doubling
  degree `Θ(n)` and prefix-identity status; rank of translation `n-1`,
  prefix/doubling increment 0, inversion increment 1; half-predicate
  equivalence and binary-bit reduction.
- **Empirical (five small ordinary curves):** all exact constructions and
  generic-point quotient/inversion/Frobenius checks; rank computations;
  doubling support `≈n/2`; random-control support `≈n/2`; Weil-scale
  correlation magnitudes. Finite toys are not proofs about cryptographic
  curves, though the divisor/rank arguments are symbolic.
- **Open / not ruled out:** whether some genuinely new `n^{1/3+o(1)}`
  structured evaluation of interval products (Direction 1) or of the
  degree-`h` interpolation polynomial exists; non-first-order equations or
  functions with unrelated/non-bounded correction divisors; non-generic
  curve families outside scope. Nothing here proves a universal lower
  bound against all nongeneric prime-field ECDLP algorithms.

**Stopping rule triggered:** additional symmetries supply only translation
identities, prefix-product identities, one irrelevant scalar normalization,
and no independent orientation information; solving the difference equation
requires walking the orbit/prefix product or a separate fast interval-product
breakthrough. Close this formulation. No breakthrough or ECDLP algorithm is
claimed.

## Audit note (`ORIENTED_HALF_ORBIT_AUDIT.md`)

Core math correct for n>=5; toy rerun0.518s vs0.476s exact; negative stopping
rule justified scope-limited obstruction not impossibility. Verified class
[D]=-4^{-1}G, R=[4^{-1}]G, degree h/h+1, quotient divisor [A]+2[O]-[R]-2[H],
4-point support n>=5, kappa17,68,25,11,81, half-predicate equivalence with
{O,R} exceptions, rank theorem, doubling quotient Theta(n), table/controls/
correlations/bit reduction. Corrections:
- n=3 scope exception: formula(2) undefined vertical line/A=O, support {O,G}
  with [3,-3]; n=5 works tangent.
- Rank doc overstatement L=128 not run T101/T109 (n=107,127); code caps n-2.
- Rank-section sign/index typo T_k=e_{k-1}-e_k corresponds x_{k-1}-x_k not
  x_k-x_{k-1}; ranks unaffected.
- Doubling-prefix label tests step-2 translation rows (e_{2k+2}-e_{2k}) not
  composed doubling pullback; both add0 rank.
- Weil-scale O(1/sqrt n) not proved for incomplete half-orbit character sum;
  no-half-bit-signal only tested quadratic correlations on5 small curves;
  256-bit extrapolation heuristic.
- Cost claim best structured interval n^{1/2+o} unsupported/unimplemented;
  stopping rule doesn't depend.
- Bit reduction total O(T_pred log n), beat rho needs T_pred=o(n^{1/2}/log n);
  n^{1/3} suffices.
