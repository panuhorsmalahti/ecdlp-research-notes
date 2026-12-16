# Combinatorial Nullstellensatz / orbit-vanishing delta polynomials: exact tiny study, degree and term lower bounds, and stopping verdict

**Idea 6 of `FRESH_20_RESEARCH_IDEAS_20261216.md`.**

**Files (new only; no existing workspace file modified):**
- `NULLSTELLENSATZ_ORBIT_OPTION.md` (this note)
- `nullstellensatz_orbit_toy.py` (exact `F_p` arithmetic, stdlib only, deterministic seed `20261216`)
- `nullstellensatz_orbit_output.txt` (saved output; total runtime `31.29 s`, well under 2 min)

**Status / verdict in one paragraph.** For a smooth short-Weierstrass curve
`E/F_p`, prime order `n = #E(F_p)` (or a prime-order subgroup of order `n`), and
an affine target `Q = [k]G != O`, the exact minimum total degree of a bivariate
polynomial `P(X,Y) in F_p[X,Y]` that vanishes at all non-target affine orbit
points and is nonzero at `Q` is

```
d_min = ceil(n/3),
```

and the exact minimum pole degree of a delta function in the reduced
coordinate-ring space `L(D[O])` is `D_min = n`.  Both are **linear** in `n`;
the bivariate threshold is sharp and proved by a divisor/Abel argument plus
the exact reduction identity `F_p[X,Y]_{<=d} mod (Y^2-X^3-aX-b) = L(3d[O])`.
The explicit dense delta normal form `C(X)(Y+alpha(X))` has degree `(n-1)/2`
in `X` and `~n` terms, and its construction uses `H(X)`, the product of all
`(n-1)/2` orbit x-values (i.e. orbit enumeration or an equivalent).  Exact
tiny linear-algebra and exhaustive sparse-support tests confirm the degree
thresholds, show dense/linear-scale term counts (exact minima 12/7/12 terms on
three tiny curves; no certificate with `<=5` terms on `C13` or `<=3` on `C23`),
and recover a planted 3-term sparse control.  A rational-function alternative
`F_Q` with divisor `n[Q]-n[O]` (Miller function) does have pole degree `n` and
a compact `O(log n)` circuit, but its zero is only at `Q` (order `n`), not the
delta pattern on the other orbit points.  The certificate is a
separator/existence object depending on `Q` and the full orbit: it yields no
extraction of `k` and no sublinear construction/ECDLP mechanism.  **Stopping
rule triggered** (linear minimal degree, no sparse certificate, orbit
enumeration required).  No `O(n^(1/3))` or ECDLP claim is made.  This note is
not independently audited.

---

## 1. Formal setting and candidate objects

Let `p > 3` be prime, `E/F_p: Y^2 = X^3 + aX + b` nonsingular
(`4a^3+27b^2 != 0`), and `G in E(F_p)` have prime order `n` (odd).  Write

```
P_i = [i]G,   i in Z/n,   P_0 = O,   A = {P_1,...,P_{n-1}}  (affine orbit),
Q = [k]G,     1 <= k <= n-1  (affine target).
```

For the prime-order fixtures `#E(F_p)=n`, so `A = E(F_p)\{O}`.  For the cofactor
control `E19_26` (`#E=26=2*13`), the orbit `H=<G>` is a proper subgroup and
`A = H\{O}` has 12 points, while `E(F_p)\{O}` has 25 points; the distinction is
tested explicitly in Sec. 5.  Because an affine polynomial `P(X,Y)` is not
evaluated at `O`, the target `Q=O` is not part of the affine problem (see
Sec. 2.4).

We distinguish four candidate objects.

1. **Bivariate total-degree polynomial.** `P(X,Y) in F_p[X,Y]`, total degree
   `deg P <= d`, with the delta conditions on `A`:
   ```
   P(R) = 0 for all R in A\{Q},     P(Q) != 0  (can normalize P(Q)=1).
   ```
   This is the direct polynomial-method / Combinatorial Nullstellensatz
   object.  `P` is only constrained on the finite point set `A`, so multiples
   of the curve equation `Q_0(X,Y)=Y^2-X^3-aX-b` may be added freely.

2. **Reduced coordinate-ring function.**  Reducing `P` modulo `Q_0` gives a
   unique normal form
   ```
   f(x,y) = A_0(x) + y B_0(x) in F_p[E],
   ```
   an element of the Riemann-Roch space `L(D[O])` (functions with a pole only
   at `O`, of pole order `<= D`) for a suitable `D`.  Its pole degree is
   `D_f = deg(f)_infty = sum_T ord_T^-(f)`.  This is the natural
   "coordinate-function" model.  A function `f in L(D[O])` is a delta on `A`
   at `Q` if `f(R)=0` on `A\{Q}` and `f(Q) != 0`.

3. **Explicit dense delta normal form.**  There is a canonical closed-form
   representative
   ```
   f_delta(P) = C(x(P)) * (y(P) + alpha(x(P))) = C(X) * l_R(X,Y),
   C(X) = H(X)/(X-x_Q),   H(X) = prod_{x-values of A} (X-x),
   R = [(n+1)/2]Q  (so 2R=Q),   l_R = tangent line to E at R,
   alpha(X) = -m_R X + (m_R x_R - y_R),   m_R=(3x_R^2+a)/(2y_R).
   ```
   It is a polynomial in `X,Y` (not merely a rational function), has divisor
   ```
   (f_delta) = (A\{Q}) + 2[R] - n[O],
   ```
   hence pole degree exactly `n`, is zero at every non-target affine point and
   nonzero at `Q`.  It has degree `(n-1)/2` in `X` and about `n` nonzero terms.
   This is the "divisor-bound" / Riemann-Roch alternative to the raw polynomial
   model.

4. **Rational-function alternative with divisor `n[Q]-n[O]`.**  Since
   `nQ=O`, the degree-zero divisor `n[Q]-n[O]` is principal on genus 1; the
   Miller function `F_Q` (computable by Miller's algorithm in `O(log n)`
   group operations) satisfies
   ```
   (F_Q) = n[Q] - n[O],     pole degree n,     zero of order n only at Q,
   ```
   and is finite and nonzero at all other affine points.  It is *not* a delta
   function (it is nonzero almost everywhere, zero only at `Q`).  Trying to
   turn it into a delta by a field-value factor such as `1 - c F_Q^{p-1}`
   gives pole degree `n(p-1)` (because `F_Q(P) in F_p^*` for all affine
   `P != Q`, and `X^{p-1}-1` vanishes on all of `F_p^*`).  This contrast between
   "same pole degree `n`, tiny circuit" and "delta zero pattern, dense orbit
   product" is central.

## 2. Exact degree theorem and reduction identity

### 2.1 Reduction of bivariate polynomials to `L(3d[O])`

Let `Q_0=Y^2-X^3-aX-b`.  On `E`, `x` has pole order `2` at `O` and `y` has
pole order `3`.

**Lemma 1 (reduction).**  For every integer `d >= 1`, the restriction map

```
rho_d : F_p[X,Y]_{<=d}  ->  L(3d[O])
```

has image all of `L(3d[O])` (dimension `3d`) and kernel
`Q_0 * F_p[X,Y]_{<=d-3}` (dimension `binom(d-1,2)` for `d>=3`, zero for
`d=1,2`).  In particular a monomial `X^iY^j` with `i+j<=d` reduces modulo `Q_0`
to `A_0(x)+yB_0(x)` with

```
2 deg A_0 <= 3d,        2 deg B_0 + 3 <= 3d,
```

and every pair satisfying these inequalities is in the image.  Note the
surprising `X`-degree bound `floor(3d/2) > d`: high powers of `Y` reduce to
higher powers of `X` via `Y^2=X^3+aX+b`, which is why a degree-`d` raw
polynomial can represent a normal form of `X`-degree up to `3d/2`.

*Proof.*  A monomial `X^iY^j` with `j=2m` reduces to
`X^i(X^3+aX+b)^m`, degree `<= i+3m <= d+m <= floor(3d/2)`; with `j=2m+1` it
reduces to `Y X^i(X^3+aX+b)^m` with `X`-degree `<= d+m-1 <= floor((3d-3)/2)`.
So the image lies in `L(3d[O])`.  Conversely, for `2i<=3d` choose
`m >= max(0,i-d)` with `3m<=i`; the degree-`<=d` monomial `X^{i-3m}Y^{2m}`
reduces with leading term `X^i` plus lower `X` powers, giving all `x^i` by
induction; similarly for `x^iy` using `X^{i-3m}Y^{2m+1}` when `2i+3<=3d`.
Thus the image is all of `L(3d[O])`; its dimension is `3d`, and the kernel
consists of degree-`<=d` polynomials vanishing identically on the irreducible
curve, i.e. `Q_0 * F_p[X,Y]_{<=d-3}` of dimension `binom(d-1,2)`.  `square`

This identity is the exact "Nullstellensatz" degree dictionary:
`P` of total degree `d` is equivalent, on all of `E(F_p)`, to a function
`f in L(3d[O])` of pole degree at most `3d`, and the only ambiguity is the
ideal `(Q_0)` of curve multiples.  It is verified numerically in
`nullstellensatz_orbit_output.txt` Sec. [3a] on `C7` (for `d=0..5`, the raw
kernel dimension equals `binom(d-1,2)` whenever `3d <= n-2`, and at `d=4`,
`3d=12=n-1`, the kernel is curve multiples plus the full-orbit-vanishing
`H(X)`).

### 2.2 Divisor/Abel lower bound and exact `D_min=n`

**Proposition 1 (delta on a full affine orbit).**  Let `n` be odd prime,
`A` the affine points of an order-`n` orbit (`|A|=n-1`), `Q in A`.  A nonzero
function `f in L(D[O])` with `f(R)=0` for all `R in A\{Q}` and `f(Q) != 0`
exists if and only if `D >= n`.  Moreover the minimum is attained in
`L(n[O])`; hence `D_min = n`.

*Proof.*  Let `D_f <= D` be the actual pole degree.  The zero divisor of `f`
has degree `D_f` and contains the `n-2` distinct points `A\{Q}`.

- `D_f < n-2`: impossible (too many distinct zeros).
- `D_f = n-2`: the zero divisor must be exactly `A\{Q}` (simple).  Since
  `n` is odd, the sum of all elements of the order-`n` group generated by
  `G` is `O` (pairs `P,-P` cancel, `O` contributes `0`), so
  `sum_{R in A\{Q}} R = O - Q = -Q != O`.  A principal divisor on a genus-1
  curve must have zero sum equal to pole sum (`n-2` times `O` gives `O`),
  a contradiction.  (Abel's theorem.)
- `D_f = n-1`: the residual zero divisor after removing `A\{Q}` is effective
  of degree `1` and Frobenius-invariant (since `f` and `A\{Q}` are defined
  over `F_p`), hence a single rational point `R0 in E(F_p)`.  Abel forces
  `-Q + R0 = O`, so `R0=Q`; then `f(Q)=0`, contradiction.
- `D_f >= n`: necessity follows.

For sufficiency, let `R=[(n+1)/2]Q in A` (so `2R=Q`; `R != Q` since `Q != O`).
The effective divisor `Z = (A\{Q}) + 2[R]` has degree `n` and group sum
`-Q + 2R = O`, so `Z - n[O]` is principal by Abel/Riemann-Roch; let `f_delta`
be a function with that divisor.  It lies in `L(n[O])`, vanishes on
`A\{Q}`, has `f_delta(Q) != 0`, and has pole degree `n`.  `square`

For a **general subset** `S subset A` of size `m` with target `Q in S`, put
`T=sum_{R in S\{Q}} R`.  The same effective-divisor argument gives:

```
D_min = m-1   if T = O,
D_min = m     if T not in {O, -Q},
D_min = m+1   if T = -Q.
```

Indeed the zero divisor is `(S\{Q}) + E` with `E` effective, disjoint from
`Q`, of degree `e = D_f-(m-1)` and sum `-T`.  `e=0` iff `T=O`; `e=1` needs
the rational point `-T`, available and different from `Q` iff `T != -Q`
(and `T != O`); if `T=-Q`, one extra zero is forced to be `Q`, so two extra
zeros (e.g. `2[R]` with `2R=Q`) are needed.  For the full affine orbit
`S=A`, `|S|=m=n-1` and `sum_{R in S\{Q}}R = -Q`, which is exactly the
exceptional case `D_min=m+1=n`.  For an **external** target `Q_ext not in S`
(require zeros on all of `S`, nonzero at `Q_ext`), the analogous classification
is `D_min=m` if `sum S=O` (the explicit `H_S(X)` works and has no other
zeros), `D_min=m+1` generically, and `D_min=m+2` if `sum S=-Q_ext`.

### 2.3 Exact total-degree threshold

**Theorem 1 (bivariate degree).**  Under the hypotheses of Proposition 1, a
polynomial `P in F_p[X,Y]` of total degree `<= d` that vanishes on `A\{Q}` and
is nonzero at `Q` exists if and only if

```
3d >= n,      i.e.      d >= ceil(n/3).
```

*Proof.*  By Lemma 1, `P` restricts to `f in L(3d[O])` with the same affine
values, and `deg(f)_infty <= 3d`.  By Proposition 1 such a delta function
requires `3d >= D_min = n`, so `d >= ceil(n/3)`.  Conversely if `3d >= n`, the
explicit `f_delta in L(n[O]) subset L(3d[O])` lies in the image of
`rho_d` by Lemma 1, so a degree-`<=d` bivariate lift exists.  `square`

Equality `d_min=ceil(n/3)` is confirmed exactly on `C7` (`n=13,d=5`), `C11`
(`11,4`), `C13` (`19,7`), `C19` (`13,5`), `C23` (`29,10`), and at the rank-jump
threshold for `T101` (`n=107,d=36`) and `T211` (`227,76`), and for every
nonzero target `k=1..n-1` on `C7,C11,C13,C19`.  `T1009` (`n=1013`) has
`d_min=ceil(1013/3)=338`; its explicit normal form was verified at all 1012
affine orbit points (and its degree threshold follows from the same theorem).

### 2.4 Explicit normal form and the `Q=O` caveat

Writing `H(X)=prod_{x in x(A)}(X-x)` (degree `(n-1)/2`; distinct because no
2-torsion when `n` is odd), `C(X)=H(X)/(X-x_Q)`, and tangent line
`l_R(X,Y)=Y+alpha(X)` at `R=[(n+1)/2]Q`, the function
`f_delta=C(X)l_R(X,Y)` has:

- divisor `(A\{Q}) + 2[R] - n[O]` and pole degree `n`;
- normal form `A_0(X)+Y B_0(X)` with `deg A_0=(n-1)/2`, `deg B_0=(n-3)/2`,
  and generically `n` nonzero terms (observed `12,10,19,13,29,104,222,1013`
  on `C7,C11,C13,C19,C23,T101,T211,T1009`);
- total plane degree `(n-1)/2`, which is larger than the sharp `ceil(n/3)` by a
  factor `~3/2`; obtaining a degree-`ceil(n/3)` certificate means choosing the
  curve-multiple part `Q_0 R(X,Y)` so that the high-degree normal-form terms
  cancel (equivalently lifting `f_delta in L(n[O]) subset L(3d[O])` through the
  surjective reduction `rho_d`).

**Target `Q=O`.**  An affine polynomial has no value at `O`.  If one only asks
for vanishing on all affine orbit points `A`, the function `H(X)` (pole degree
`n-1`, zero divisor `A`, nonzero away from the roots) does the job; a
projective/homogeneous delta at `O` is a different problem and is not tested
here.  All claims and experiments below concern affine `Q != O`.

### 2.5 What the explicit formula shows about construction

`f_delta` is explicit once `H(X)` and `Q` are known.  For a prime-order curve
`#E(F_p)=n`, the roots of `H` are exactly the x-coordinates of affine points,
i.e. the `x in F_p` for which `x^3+ax+b` is a nonzero square; `H` is a
squarefree divisor of `X^p-X` of degree `(n-1)/2`.  Obtaining `H` in the
straightforward way requires enumerating the orbit x-values (or `p`
quadratic-character evaluations plus product/root work); this is `O(n)` group
ops / `O(p)` field work, not sublinear.  The raw certification linear system
also uses all `n-1` orbit points.  No proof is given that a sublinear
description of `H` is impossible, but no construction is available here; this
is one leg of the stopping rule.

## 3. Comparison of lower bounds: CN/grid, Reed-Solomon, generic points, curve, coordinate ring

The same delta question has very different answers depending on the algebraic
structure of the point set:

| Model / point set | Exact or bound for minimum degree | Reason |
|---|---|---|
| Univariate `F_p[u]`, `N` distinct labels in `F_p` (Reed-Solomon) | `N-1` | nonzero polynomial has at most `deg` roots; product over `N-1` non-target labels attains it |
| Univariate scalar label `u=k mod p` when `n>p` (e.g. `T101`) | impossible for some targets | labels collide (`k=1` and `k=102` both `1` in `F_101`), polynomial cannot separate |
| Univariate in `x` only, target point `Q` | impossible | `Q` and `-Q` have the same `x` |
| Univariate in `x` only, target x-orbit `{+Q,-Q}` | `(n-3)/2` | `(n-1)/2` distinct x-values, vanish at all other x-roots |
| Generic `N` affine points in `F_p^2` | `min{d : (d+1)(d+2)/2 >= N} ~ sqrt(2N)` | dimension count of `F_p[X,Y]_{<=d}`; verified `d=5` for `N=18`, `d=6` for `N=28` |
| Cartesian grid `r x s` | `(r-1)+(s-1)` | Alon-Furedi / Combinatorial Nullstellensatz; verified `3x4` grid `d=5` |
| Full affine orbit on `E` (`N=n-1`) | `ceil(n/3)` | divisor bound + Abel + `rho_d` image `L(3d[O])`; linear, much larger than `sqrt(2n)` |
| Reduced coordinate ring `L(D[O])` | pole degree `D_min=n` | divisor/Abel; `~n` coefficients |
| Miller function `F_Q`, divisor `n[Q]-n[O]` | pole degree `n` | compact `O(log n)` circuit, but zeros only at `Q`, not delta |

Key points:

1. **Curve points are harder than generic points.**  A naive dimension count
   for `N=n-1` arbitrary points in the plane suggests degree
   `~sqrt(2n)` would suffice (and it does for random off-curve points:
   `d=5` for 18 points on `F_13^2`, `d=6` for 28 points on `F_23^2`).  On the
   curve, all low-degree polynomials restrict to the tiny space `L(3d[O])`
   of dimension `3d`, so the evaluation rank collapses and the true threshold
   is `n/3`, **linear**.  The curve equation `Q_0` is simultaneously the
   source of the large kernel `Q_0 * F_p[X,Y]_{<=d-3}` and the reason the
   quotient function space is only `3d`-dimensional.
2. **Combinatorial Nullstellensatz / Alon-Furedi grid comparison.**  For a
   `3x4` grid the CN bound `(3-1)+(4-1)=5` is verified exactly, while a naive
   dimension count `M_4=15>=12` would wrongly allow `d=4`.  Grid and curve
   are two structured extremal cases; generic points sit at `~sqrt(2N)`,
   curve orbit points at `N/3+O(1)`.
3. **Extended-field/Frobenius note.**  The divisor/Abel proof uses only
   `F_p`-rational zero sets and the `F_p`-rationality of the residual degree-1
   point in the `D=n-1` exclusion; no extension-field coefficient gain is
   considered (over `\bar F_p`, a function with delta values on rational points
   can be Galois-averaged without increasing pole degree, and the same zero
   count/Abel obstruction applies to the required zeros).
4. **Rational-function pole degree vs polynomial degree.**  In `L(D[O])` the
   minimal pole degree is `n`; a raw bivariate polynomial needs total degree
   `ceil(n/3)` because `x` has pole order `2` and `y` has pole order `3`, and
   degree-`d` monomials reach pole order `3d`.  The normal form of `f_delta`
   in the basis `{x^i, x^i y}` has degree `(n-1)/2` in `X` (not `ceil(n/3)`);
   it is the raw total degree that benefits by a factor `~3/2` from the
   curve-multiple kernel.
5. **Term count / sparse interpolation.**  No general closed-form lower bound
   on the number of monomial terms is proved here, and term count depends on
   the basis (C11 has a 7-term raw certificate but a 10-term normal form).  The
   exact tiny tests below show no sparse certificate: exact minima 12, 7, 12
   terms on `C7,C11,C19`; exhaustive no-`<=5` on `C13` (`M=36`) and no-`<=3`
   on `C23` (`M=66`); RREF and normal-form solutions are dense (`~n` terms).
   A planted 3-term polynomial on `C13` is recovered immediately by the same
   exact sparse-support DFS, showing the search would find sparse structure if
   it existed at those sizes.

## 4. Does a certificate yield extraction or only existence?

**Only separation/existence, not extraction.**  Several distinct observations:

- `P` (or `f_delta`) is **target-dependent**: its construction uses the target
  coordinates `(x_Q,y_Q)` (via `x_Q` in `C(X)=H/(X-x_Q)` and via
  `R=[(n+1)/2]Q` in the tangent line), and uses the whole orbit through
  `H(X)`.  It is not a public, target-independent low-degree feature map of
  `Q`.
- Once `P_Q` is given, it is a perfect **equality test** for `Q` among affine
  points: `P_Q(R) != 0` iff `R=Q` (on the orbit).  But this is already
  available by comparing coordinates of `R` and `Q`; it does not reveal the
  discrete-log index `k` of `Q` in `<G>`.  The zero set of `P_Q` is all other
  orbit points, independent of their scalar labels; the coefficient vector
  encodes the orbit's x-coordinate set and `Q`, not `k` separately.
- If one had a hypothetical efficient construction of `P_Q` from
  `(E,G,Q)` in sublinear time, one could evaluate it at chosen orbit points
  to test equality with `Q`, but locating `Q`'s index would still require a
  search over the orbit (or an additional extraction mechanism not supplied
  by the certificate).  More decisively, the present exact bounds show there
  is no low-degree/sublinear-size polynomial to construct: degree is
  `Theta(n)` and the explicit construction needs the orbit product `H`.
- A **rational function certificate** `F_Q` with divisor `n[Q]-n[O]` is
  compact (`O(log n)` Miller circuit) but is an "indicator up to nonzero
  values" (zero only at `Q`), not the delta zero pattern; converting it via
  field powers costs pole degree `n(p-1)`.  So compactness of `F_Q` does not
  give a compact delta polynomial or a scalar extractor.
- A useful extraction attack would need polynomials **independent of `Q`**
  whose values at `Q` encode `k` (or a small candidate set)—a different
  object from the target-dependent delta studied here.  No claim is made that
  all conceivable polynomial-method extraction schemes are impossible; only
  that the orbit-vanishing delta certificate is an existence/separator
  statement and has no extraction content.

## 5. Exact toy experiments and controls

Script `nullstellensatz_orbit_toy.py` uses exact modular arithmetic,
stdlib-only Gaussian elimination over `F_p`, exact orbit generation, and an
exact DFS over monomial column subsets for sparse support.  Fixtures are
verified by direct point counts; orbit points are all distinct and `[n]G=O`.
Saved output: `nullstellensatz_orbit_output.txt` (runtime `31.29 s`).

### 5.1 Fixtures

| name | `p` | `a` | `b` | `#E(F_p)` | `n=ord(G)` | `G` | role |
|---|---:|---:|---:|---:|---:|---|---|
| `C7` | 7 | 0 | 3 | 13 | 13 | (1,2) | tiny, `p<n`, `n=1 mod 3` |
| `C11` | 11 | 1 | 5 | 11 | 11 | (0,4) | tiny, anomalous `p=n`, `n=2 mod 3` |
| `C13` | 13 | 0 | 2 | 19 | 19 | (1,4) | small, `p<n`, `n=1 mod 3` |
| `C19` | 19 | 0 | 2 | 13 | 13 | (4,3) | small, `p>n`, `n=1 mod 3` |
| `C23` | 23 | 1 | 4 | 29 | 29 | (0,2) | small, `p<n`, `n=2 mod 3` |
| `T101` | 101 | 59 | 6 | 107 | 107 | (78,4) | workspace fixture, `n>p` |
| `T211` | 211 | 166 | 158 | 227 | 227 | (155,121) | workspace fixture, `n>p` |
| `T1009` | 1009 | 1 | 14 | 1013 | 1013 | (0,425) | workspace fixture, `n>p` |
| `E19_26` | 19 | 1 | 9 | 26 | 13 | (0,3) | cofactor `2` subgroup control |

### 5.2 Explicit delta formula verification

For `Q=G` on every fixture, `H,C,A_0,R` were constructed and checked:
`f_delta` vanishes at all non-target affine orbit points, `f_delta(Q)!=0`,
`2R=Q`, and `deg H=(n-1)/2`.  Term counts:

| curve | `n` | `deg H` | `deg A_0` | `deg B_0` | `nz A_0` | `nz B_0` | total terms | `f_delta(Q)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| C7 | 13 | 6 | 6 | 5 | 6 | 6 | 12 | 3 |
| C11 | 11 | 5 | 5 | 4 | 6 | 4 | 10 | 1 |
| C13 | 19 | 9 | 9 | 8 | 10 | 9 | 19 | 2 |
| C19 | 13 | 6 | 6 | 5 | 7 | 6 | 13 | 5 |
| C23 | 29 | 14 | 14 | 13 | 15 | 14 | 29 | 3 |
| T101 | 107 | 53 | 53 | 52 | 53 | 51 | 104 | 94 |
| T211 | 227 | 113 | 113 | 112 | 110 | 112 | 222 | 173 |
| T1009 | 1013 | 506 | 506 | 505 | 507 | 506 | 1013 | 951 |

All normal forms are dense (`~n` terms).  `T1009` was checked at all 1012
affine orbit points (`0.12 s` construction/evaluation).

### 5.3 Exact degree/rank tables

**Raw bivariate sweep on `C7`** (`Q=G`; `M_d=(d+1)(d+2)/2`;
`ker_all=M_d-rank_all`):

| `d` | `M_d` | `rank_non` | `rank_all` | `ker_non` | `ker_all` | curve multiples `binom(d-1,2)` | delta? |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0 | 1 | 1 | 1 | 0 | 0 | 0 | no |
| 1 | 3 | 3 | 3 | 0 | 0 | 0 | no |
| 2 | 6 | 6 | 6 | 0 | 0 | 0 | no |
| 3 | 10 | 9 | 9 | 1 | 1 | 1 | no |
| 4 | 15 | 11 | 11 | 4 | 4 | 3 | no |
| 5 | 21 | 11 | 12 | 10 | 9 | 6 | **yes** |

At `d=4`, `3d=12=n-1=n_affine`: `ker_all=4` consists of 3 curve multiples
plus the full-orbit-vanishing `H(X)` (`15-11=4`); the rank does not jump.
At `d=5`, `3d=15>=n=13`, `rank_all=12>rank_non=11`, and the affine solution
space in the reduced `L(15[O])` model has dimension `3d-(n-1)=3`.

**Reduced `L(D[O])` sweeps on tiny curves** (`Q=G`); the script asserts
for every `D=0..n+2` that `rank_non=min(D,n-2)` and
`rank_all=min(D,n-1)` except `rank_all=n-2` at `D=n-1`:

| curve | `n` | first `D` jump = `D_min` | `3 d_min` | `d_min` | `ceil(n/3)` | `rank_non@d_min` | `rank_all@d_min` | `L(3d_min)` affine solution dim |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| C7 | 13 | 13 | 15 | 5 | 5 | 11 | 12 | 3 |
| C11 | 11 | 11 | 12 | 4 | 4 | 9 | 10 | 2 |
| C13 | 19 | 19 | 21 | 7 | 7 | 17 | 18 | 3 |
| C19 | 13 | 13 | 15 | 5 | 5 | 11 | 12 | 3 |
| C23 | 29 | 29 | 30 | 10 | 10 | 27 | 28 | 2 |

**Larger fixtures** (`T101,T211`): exact rank jump only at `d_min`:

| curve | `n` | `d_min-1` | `3(d_min-1)` | ranks `non/all` | `d_min` | `3d_min` | ranks `non/all` | raw `M_d` |
|---|---:|---:|---:|---|---:|---:|---|---:|
| T101 | 107 | 35 | 105 | 105/105 | 36 | 108 | 105/106 | 703 |
| T211 | 227 | 75 | 225 | 225/225 | 76 | 228 | 225/226 | 3003 |

**All targets:** on `C7,C11,C13,C19`, every nonzero target `k=1..n-1`
(12, 10, 18, 12 targets respectively) satisfies: no delta in `L((n-1)[O])`,
delta exists in `L(n[O])`.  This confirms `D_min=n` is target-independent.

### 5.4 Term counts and exact sparse-support search

At `d_min=ceil(n/3)`, the raw monomial columns were searched by exact DFS
(independent column bases; skipping dependent columns is valid for minimum
support).  `RREF_wt` is the weight of the particular solution with free
variables set to 0; `normal_terms` is the dense `f_delta` normal-form term
count; `exact_min` is exhaustive, with runtime in the search note.

| curve | `n` | `d_min` | `M_d` | `RREF_wt` | `normal_terms` | exact minimum support | search |
|---|---:|---:|---:|---:|---:|---:|---|
| C7 | 13 | 5 | 21 | 12 | 12 | **12** | found t=12, 12.04 s |
| C11 | 11 | 4 | 15 | 8 | 10 | **7** | found t=7, 0.16 s |
| C13 | 19 | 7 | 36 | 18 | 19 | `>5` | exhaustive none `<=5`, 4.83 s |
| C19 | 13 | 5 | 21 | 12 | 13 | **12** | found t=12, 13.01 s |
| C23 | 29 | 10 | 66 | 27 | 29 | `>3` | exhaustive none `<=3`, 0.45 s |

The C11 7-term certificate found and verified at all 10 affine points is
```
3 + 7Y + 6XY + 9X^3Y + Y^2 + XY^3 + 3Y^4   (mod 11),
```
with `P(Q)!=0` and `P=0` on all non-target points.  C7 and C19 12-term
certificates were likewise reconstructed and verified on all points.  The
raw certificate can be sparser than the normal form (`7` vs `10` terms on
C11; `12` vs `13` on C19) because adding `Q_0 R` changes sparsity, but all
exact/dense measures remain linear-scale and no small sparse certificate was
found at the larger tested degrees.

**Sparse-interpolation positive control.**  On `C13` at degree `d=7`, the
3-term polynomial `9X^4 + 9X^2Y^4 + 11XY^5` (total degree 7 over `F_13`) was
evaluated on all 18 affine points; the same exact DFS recovered a 3-term
support `[(4,0),(5,1),(2,4)]` in `0.020 s` with residual OK.  Thus the sparse
search would have detected a sparse delta if one existed at these degrees; the
orbit delta does not have one.

### 5.5 Random, planted, grid, Reed-Solomon, x-only, and cofactor controls

**(a) Random subset controls on `C23` (`p=23,n=29`, affine orbit 28), `m=12`.**
Here `S` is a random 12-subset of the orbit, `Q in S`, `T=sum(S\{Q})` in the
group law.  `D_min` measured by exact `L(D[O])` sweeps:

| configuration | predicted `D_min` | measured `D_min` |
|---|---:|---:|
| generic internal, `T != O,-Q` | `m=12` | 12 |
| `sum(S)=O` internal (`T=-Q`) | `m+1=13` | 13 |
| `T=O` internal (`sum(S)=Q`) | `m-1=11` | 11 |
| `sum(S)=O`, external target `Q_ext not in S` | `m=12` | 12 |
| generic external target | `m+1=13` | 13 |

This verifies all branches of the general-subset lemma, not only the full
orbit.

**(b) Cofactor control `E19_26`** (`#E=26=2*13`, `H=<G>` order 13,
`|H_aff|=12`, `|E_aff|=25`):

| question | `D_min` | `d_min=ceil(D_min/3)` |
|---|---:|---:|
| internal `Q in H`, vanish on `H\{O,Q}` | 13 | 5 |
| external `R in E\H`, vanish on `H\{O}` | 12 | 4 |
| internal `Q in H`, vanish on **all** `E(F_19)\{Q}` | 25 | 9 |

The external-target case is a positive planted control: the explicit
`H_H(X)=prod_{x of H_aff}(X-x)` (degree 6 in `X`, pole degree 12) vanishes on
all 12 affine `H`-points and has `H_H(x_R)=14 != 0`.  This shows the answer
depends on whether "orbit points" means the prime-order subgroup or all of
`E(F_p)` when the curve has cofactor `>1`: vanishing on all of `E(F_p)\{Q}`
costs `D=25`, not `13`.

**(c) Generic points and grid (CN / Alon-Furedi):**

- 18 random points of `F_13^2` off `E`: raw `d_min=5` (matching the first
  `d` with `M_d>=18`, since `M_4=15<18<=M_5=21`); the curve `C13` needs `7`.
- 28 random points of `F_23^2` off `E`: raw `d_min=6` (`M_5=21<28<=M_6=28`);
  the curve `C23` needs `10`.
- `3x4` Cartesian grid in `F_23^2`: raw `d_min=5=(3-1)+(4-1)`, exactly the
  Alon-Furedi / Combinatorial Nullstellensatz bound; `M_4=15>=12` alone would
  not exclude `d=4`.

**(d) Univariate Reed-Solomon and x-only controls:**

- `C19` (`p=19>n=13`): affine scalar labels `k=1..12` are distinct in
  `F_19`; the univariate label delta needs degree `11=N_affine-1`, versus
  bivariate curve degree `5`.
- `T101` (`p=101<n=107`): the scalar labels of `k=1` and `k=102` collide
  (`102 mod 101 = 1`), while the points `P_1` and `P_102` are distinct; any
  univariate polynomial in the label `k mod p` gives equal values at them, so
  a point delta in `F_p[label]` is impossible for any degree.
- `C13` (`p=13,n=19`): there are 9 distinct x-values; an x-only polynomial
  cannot separate `Q` from `-Q` (point delta impossible in `F_p[x]`), while
  the x-orbit pair delta `{+Q,-Q}` needs degree `8=9-1`, larger than the
  bivariate point delta degree `7` (which uses `y` to separate signs).

## 6. Cost accounting, stopping rule, and caveats

**Solving/interpolation cost.**  At `d_min=ceil(n/3)`:

- Reduced `L(3d[O])` model: unknowns `3d_min ~ n`, equations `n-1` (the
  non-target zeros) plus one target normalization.  Exact Gaussian elimination
  costs `O(n^3)` field operations and `O(n^2)` field-element memory; the
  script's rank sweeps do exactly this on toy sizes (`T211` `225x228` in
  `~0.3 s` in Python).
- Raw total-degree model: `M_d=(d+1)(d+2)/2 ~ n^2/18` unknowns, of which only
  `3d` are independent modulo `Q_0` (kernel dimension `~n^2/18`).  Naive dense
  elimination on `(n-1) x M_d` costs `O(n^4)` field ops and `O(n^3)` memory if
  materialised; reducing first modulo `Q_0` avoids that and gives `O(n^3)`
  time, `O(n^2)` memory, and an `O(n)`-coefficient normal form (`f_delta`).
- Explicit normal form construction: `H(X)` via sequential multiplication is
  `O(n^2)` in the toy code (product tree `O~(n)` field ops), but its inputs
  are the `(n-1)/2` orbit x-values; obtaining them is `O(n)` group operations
  / enumeration.  `C(X)` synthetic division is `O(n)`, evaluation at one
  point by Horner is `O(n)` field ops.  `F_Q` via Miller is `O(log n)` group
  ops per evaluation but is not the delta function.
- Sparse interpolation: exact support DFS is exponential in the support size
  `t` (`C(M_d, t)` worst case); planted 3-term control recovers in `0.02 s`,
  but the orbit delta requires linear-scale support in every exact/dense test
  above, so no sparse-interpolation shortcut appears.
- Memory: orbit `O(n)`, `H_normal` `O(n)`, reduced solve matrix `O(n^2)`,
  dense raw coefficient vector `O(n^2)` (though only `3d~n` independent
  coefficients after mod `Q_0`).

**Stopping rule (triggered).**  The study stops for this idea because:

1. The minimal polynomial degree is proved linear: `d_min=ceil(n/3)` and
   `D_min=n`; there is no sublinear-degree bivariate certificate on a
   prime-order orbit (and no sublinear pole-degree `L(D[O])` delta).
2. Minimal term counts are sparse-unhelpful: exact minima `12` (`C7`),
   `7` (`C11`), `12` (`C19`); exhaustive no-`<=5` (`C13`, `M=36`) and
   no-`<=3` (`C23`, `M=66`); dense normal forms/RREF have `~n` terms.  No
   sparsity scaling gain is observed; the planted 3-term control confirms the
   search is sensitive to genuine sparsity.
3. Explicit certificate construction uses `H(X)` (all orbit x-values) and
   dense solving uses `n-1` orbit evaluations; this requires orbit enumeration
   or `O(n^3)` field operations (not sublinear), and no public sublinear
   construction of `H` is supplied.
4. The certificate is a target-dependent separator/existence object; it gives
   no extraction of `k`, and evaluating it only reproduces a point-equality
   test already available from coordinates.  The compact Miller `F_Q` has the
   wrong zero pattern and does not rescue the delta problem.

**Caveats / open items.**  The lower bound assumes `p>3`, smooth
short-Weierstrass, odd prime orbit order `n`, affine target `Q != O`, and
`F_p`-rational data; the `Q=O` projective variant, higher-genus curves,
composite-order/cofactor full-`E(F_p)` delta thresholds, and a general
asymptotic lower bound on *term count* in raw total-degree coordinates are
not proved here (in the cofactor full-`E` control with `#E=26` even, the
measured threshold was `D_min=25=#E-1`, matching the sum-of-all-elements
calculation).  The toy
calculations are exact finite-field computations on small fixtures, not a
cryptographic-scale experiment, and no claim of novelty, ECDLP speedup, or
`O(n^(1/3))` algorithm is made.

## Audit note (`NULLSTELLENSATZ_ORBIT_AUDIT.md`, negative/stopping verdict stands)

Rerun162 lines identical mod timing30.44s vs31.29; lemmas/propositions/theorems
verified, f_delta divisor/tangent R=[(n+1)/2]Q/pole n/Miller remarks, all9 fixtures
(8 prime-order + E19_26), rank sweeps/all-target/cofactor/C11 cert; sparse DFS
matches brute200 random matrices,minima12/7/12/exclusions>5/>3 sound; no label/
rank bug. Corrections:
- C7 d4 extra raw kernel vector not literal H(X)(deg6>4) but degree4 lift
  P_H=Y^4+X^3-3 reducing X^6-1; dims correct.
- Planted C13 control script plants 9X^4+9X^2Y^4+11X^5Y total degree6; note
  miswrites 11XY^5/degree7; solver check valid, fix wording.
- Log Sec250 "all9 fixtures" f_delta checked 8 prime-order not E19_26.
- General-subset parenthetical: H_S(X) pole degree m no extra zeros if S negation-
  closed; generic sum S=O from Abel/principal divisor.
- Equation count typo n-2 non-target +1 norm = n-1 total not n-1 +1.
- Missing D=0/d=0 exceptions; "all branches" overstates external m+2 untested;
  minor rationality/Galois/T101 colliding-target wording.
- "No sparse certificate/no sublinear-size polynomial" empirical tested tiny
  degrees/fixtures not asymptotic term/circuit LB; O(n^3) dense solver not intrinsic.
No O(n^(1/3))/ECDLP claim.
