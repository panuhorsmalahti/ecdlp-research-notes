# Polynomial-in-index and variable-coefficient recurrence bounds

Sanity check: `poly_recurrence_bound_check.py` · output:
`poly_recurrence_bound_output.txt` (exact toy run ~0.16 s).

Prime-field toy scope.  This note refines §4 of
`SPARSE_RECURRENCE_BOUND_OPTION.md` (and its audit) and RESEARCH_LOG §62/§73.
**No ECDLP algorithm or sublinear-DLP claim is made.**  Statements marked
*proved* are unconditional under the stated finite/non-pole hypotheses;
finite rank computations are marked *empirical*.

## 1. Setting and the two coefficient models

Let `E/F_p` be nonsingular short Weierstrass (`p>3`), and let
`G∈E(F_p)` have prime order `n`.  For `m∈Z/n`, put

```
s_m = x(mG)   (or y(mG)),     X_j(P) = x(P + jG).
```

`X_j` has double poles at `-jG` (`(X_j)_∞ = 2[-jG]`); for `y`, triple
poles (`3[-jG]`).  Write `ρ=2` for `x`, `ρ=3` for `y`.

Let `I⊂{0,...,d}` be the allowed offsets, `s=|I|` (full window:
`I={0,...,d}`, `s=d+1`).  On a finite set `S⊂Z/n`, `|S|=M`, with all
`m+j (mod n) ≠ 0` for `m∈S`, `j∈I`, consider

```
Σ_{j∈I} c_j(m) s_{m+j} = 0        for all m∈S.                 (R)
```

Two coefficient models are compared:

- **(A) Rational functions of P.**  `c_j(m)=h_j(mG)` for fixed
  `h_j∈F_p(E)`, with `h_j(mG)` and `s_{m+j}` finite on `S`.  Let
  `B_j=deg(h_j)_∞` (so `B_j=0` for constants).
- **(B) Polynomials in the scalar index m.**  `c_j(m)=p_j(m)`,
  `p_j∈F_p[m]`, `deg p_j≤r`, not all zero (a nonzero coefficient vector).
  Clean parameter range: `r<p`, `M<p`, and the selected `m∈S` are distinct
  modulo `p` (e.g. a prefix of length `<p`).  Outside that range reduce
  `p_j` modulo `m^p-m`; then the space of polynomial functions has dimension
  `min(r+1,p)` and repeated `m mod p` rows are not independent in the
  polynomial basis.

In model (B), `m` is the **discrete-log coordinate** on `<G>`, defined only
modulo `n`; `p_j(m)` is a function of the chosen integer representative mod
`p`.  It is not an algebraic function of `P=mG`.

## 2. Model (A): what the divisor argument does and does not prove

Form the fixed rational function on `E`

```
f(P) = Σ_{j∈I} h_j(P) X_j(P).
```

For nonzero terms, the pole divisor of `h_j X_j` has degree `B_j+ρ`, so as
divisors `(f)_∞ ≤ Σ_{j:h_j≠0} (B_j+ρ)·` unless cancellation occurs; thus
`deg(f)_∞ ≤ Σ_{j:h_j≠0}(B_j+ρ)`.

**Theorem 1 (conditional nonzero-function divisor bound, proved).**  If
`f` is **not identically zero** and the points `mG` (`m∈S`) avoid the poles
of `f` (and all evaluations in (R) are finite), then

```
M ≤ deg(f)_0 = deg(f)_∞ ≤ Σ_{j∈I, h_j≠0} (B_j + ρ).             (2.1)
```

Proof: `f(mG)=0` for all `m∈S`; the points `mG` are distinct because
`G` has order `n`; a nonzero function on genus-1 `E` has zero degree equal
to pole degree. ∎

If the pole supports of the terms `h_j X_j` are pairwise disjoint (or a
monic/non-cancellation hypothesis verifies `f≠0`), then `f≠0` is automatic
and the bound is valid.  For constants `h_j∈F_p` (`B_j=0`), distinct
residues `j` force `f≠0` by the uncancelled pole at each `-jG`, recovering
`M≤ρ s` (`2s` for `x`, `3s` for `y`).

### 2a. The missing `f≡0` caveat: bounded pole degree alone gives no bound

The bound (2.1) is **only conditional on `f≠0`**, and `f≡0` occurs with
small, fixed pole degree for every `s≥2`, because all `X_j` lie in the
one-dimensional function field `F_p(E)`.  The simplest exact identity is

```
h_0(P) = -X_1(P) = -x(P+G),    h_1(P) = X_0(P) = x(P),
f(P) = h_0 X_0 + h_1 X_1 = -X_1 X_0 + X_0 X_1 ≡ 0.
```

Here `B_0=B_1=2` for `x` (`3` for `y`), so the right side of (2.1) would be
`8` (or `12`), yet the scalar recurrence is

```
(-s_{m+1}) s_m + s_m s_{m+1} = 0,
```

which holds on **every** valid finite row (`m=1,...,n-2` for `x`/`y` in the
usual range), i.e. on arbitrarily long prefixes, with order 1 and support
size `2`.  It is unnormalized; its coefficient functions are genuinely
rational functions of `P` of pole degree `B=2`, not arbitrary row-dependent
functions.

If one insists on a monic constant coefficient, use

```
h_0 = 1,   h_1(P) = -X_0(P)/X_1(P) = -x(P)/x(P+G),
```

which has pole degree `B_1=4` for `x` (pole of order 2 at `O` plus the two
simple poles above the zeros of `X_1`).  It gives the exact identity
`X_0 + h_1 X_1 ≡ 0` on all rows where `X_1(mG)≠0`; it fails only at the at
most two indices where `x((m+1)G)=0`.  On T101 `x`, prefix `m=1..50`, the
monic ratio is finite and satisfies the relation on 49/50 rows (the single
failure is `m=2`, where `s_3=0`); on T211 it is 50/50.  Shifting the
denominator/using another offset moves, but does not eliminate, the at most
two zero rows; the unnormalized identity has no failures at all.

More generally, for any `s≥2` one may set `h_0=1` and
`h_j = -X_0/((s-1)X_j)` (`j=1,...,s-1`), so each `h_j X_j=-X_0/(s-1)` and
`f≡0`; pole degrees are bounded independently of prefix length.  Relatedly,
even restricting `h_j` to rational functions of `x(P)` does not save
`s≥3`: `F_p(E)/F_p(x)` has degree `2`, so any three translates are linearly
dependent over `F_p(x)` (with pole degrees depending on the fixed offsets,
not on the prefix length).  For `s=2`, a relation with `h_j∈F_p(x)` would
force `X_1/X_0∈F_p(x)`, which fails for `x(P+G)/x(P)` (not invariant under
`P→-P`); so that restricted `s=2` case does have `f≠0`, while unrestricted
`h_j∈F_p(E)` does not.

**Conclusion for model (A).**  *If `f≠0`* (verified or assumed), (2.1)
holds; with uniformly bounded `B_j≤B` this is `M≤s(B+ρ)`, and if the
`B_j` grow with `M` the bound is not useful (on genus 1, `l(D)=deg D` for
an effective divisor `D`, so a fixed `B`-dimensional space `L(D)` cannot
generically match `M` arbitrary prescribed values once `B<M`).  But
**without an explicit nonidentity hypothesis, low-pole-degree rational
coefficients do not give a lower bound on support/order**: explicit
`B=2` (unnormalized) and `B=4` (monic, except `≤2` zero rows) identities
fit arbitrarily long prefixes.  The statement in
`SPARSE_RECURRENCE_BOUND_OPTION.md` §4b that bounded-pole rational
coefficients "restore" a degree bound must be read with this `f≠0`
qualifier; it is not a lower bound against identities.

## 3. Model (B): polynomial coefficients in the scalar index `m`

### 3a. Exact linear algebra formulation

For `I`, `S`, `r`, form the `M × N` evaluation matrix over `F_p`

```
B_{I,S,r}(m, (j,k)) = s_{m+j} · m^k,
          m∈S,  j∈I,  0≤k≤r,        N = |I|(r+1).
```

The recurrence (R) with `p_j(m)=Σ_{k=0}^r c_{j,k} m^k` is equivalent to

```
B_{I,S,r} c = 0,      c∈F_p^N nonzero.
```

Thus (R) has a nonzero solution iff `rank B_{I,S,r} < N`.  The entries are
exact `F_p` values; no elliptic-curve structure of the matrix is used in
the rank criterion itself.

**Why the divisor proof stops.**  For fixed `m`, the vector
`(p_0(m),...,p_d(m))` is constant in `P`, but it changes with `m`; there is
no single rational function `f(P)` whose values at `mG` are the rows of (R).
A polynomial `m↦p_j(m)` cannot in general be represented by a rational
function `h_j(P)` of pole degree bounded in terms of `r`: on the subgroup,
interpolating arbitrary values at `M` points by an element of a fixed
`L(D)` requires `deg D≥M` (dimension count `l(D)=deg D` on genus 1), and
`m` is defined mod `n`, not algebraically from `P`; in the toy range `p`
and `n` differ (`T101`: `p=101<n=107`).  Hence no divisor zero bound on
`M` in terms of `s,r` is available.

### 3b. Dimension threshold and exact trichotomy

**Theorem 2 (linear-algebraic trade-off, proved).**  In the clean range
(`M<p`, `r<p`, `S` distinct mod `p`, finite rows):

1. **If `M<N=|I|(r+1)`**, then `rank B≤M<N`, so a nonzero polynomial
   recurrence exists for **every** sequence values/curve.
2. **If `M≥N`**, a nonzero recurrence exists iff `rank B<N`; if
   `rank B=N` (full column rank), no nonzero coefficient vector of support
   in `I` and degree `≤r` fits on `S`.

For a full consecutive window `I={0,...,d}`, `N=(d+1)(r+1)`; the minimal
degree forced by dimension at fixed `d` is

```
r_dim = floor(M/(d+1))       (since (d+1)(r+1)>M ⇔ r≥floor(M/(d+1))),
```

and at fixed `r` the minimal order forced by dimension is

```
d_dim = floor(M/(r+1))       (since (d+1)(r+1)>M).
```

Examples: order 1 (`s=2`) needs only `r_dim=floor(M/2)`;
`M=52` gives `r_dim=26`, and `M=5` gives `r_dim=2` (any five rows are fit
by an order-1 quadratic-coefficient recurrence).  For `r=0` this is the
constant-coefficient dimension threshold `d≥M` (`M<d+1`).

**Common factors / vacuous rows.**  If all `p_j` share a factor `g(m)` of
degree `t`, then at the `t` roots of `g` one has `p_j(m)=0` for every `j`,
so those rows impose no condition (`0=0`).  Dividing out
`gcd(p_0,...,p_d)` removes this trivial factor at degree cost `t`; a
primitive kernel vector satisfies at least one `p_j(m)≠0` at each row.
The rank criterion automatically allows zero rows (a row where all
`s_{m+j}=0` also contributes no constraint).  For clean statements one
should count only rows where not all `p_j(m)` vanish, or normalize
monically so no common factor exists.

**Monic normalization.**  Fixing one nonzero coefficient to `1` gives an
inhomogeneous system with `N-1` free unknowns if one leading coefficient of
a degree-`r` polynomial is fixed (`p_{j0}` monic of degree `r`), or fewer
if a whole coefficient polynomial is fixed (e.g. `p_{j0}=1` constant leaves
`(s-1)(r+1)` unknowns).  With `U` free unknowns, a full-row-rank system of
`M` equations is solvable for **every** right side when `M≤U` (square
`M=U` nonsingular); overdetermined systems `M>U` and singular square
systems can be inconsistent.  Thus:

- homogeneous kernel: guaranteed for `M<N`;
- monic leading coefficient (`U=N-1`): generically solvable for `M≤N-1`,
  same `M<N` threshold, but dimension alone does not ensure the designated
  leading coordinate of a homogeneous kernel vector is nonzero;
- constant monic coefficient `p_{j0}=1` (`U=(s-1)(r+1)`): generic threshold
  `M≤(s-1)(r+1)`; for order 1 (`s=2`, `p_0=1` or `p_1=1`) this is
  `r≥M-1`, much more expensive than the homogeneous `r≈M/2`.

### 3c. Trivial fitting of long prefixes / small-M constructions (proved)

1. **Order-1 interpolation.**  For any sequence values on `M` rows with
   distinct `m mod p`, both `p_0(m)=` interpolation of `-s_{m+1}` and
   `p_1(m)=` interpolation of `s_m` (each degree `≤M-1`) fit (R) on all
   `M` rows; this uses `2M` coefficients.  With a constant monic coefficient
   `p_1=1`, if `s_m≠0` on `S` one interpolates `p_0(m)=-s_{m+1}/s_m`,
   degree `≤M-1`; for `y` with odd prime `n`, `y(mG)≠0` for all nonzero
   indices (no nontrivial 2-torsion in an odd-order subgroup), so this works
   on every finite prefix.  For `x`, zeros of `x` occur at at most two
   indices in `<G>` (T101: indices 3 and 104), so at most two rows can
   obstruct a fixed monic `p_1=1`; unnormalized interpolation still works
   everywhere.
2. **Homogeneous dimension fit.**  For any `M` and full support `s`, degree
   `r=floor(M/s)` satisfies `N=s(r+1)>M`, hence a nonzero recurrence fits
   **every** `M` rows with no assumption on `s_m`.  In particular order 1
   degree `floor(M/2)` fits any `M` rows.  This is a genuine escape from the
   constant-coefficient divisor bound: at `M=5,s=2`, `r=2` has `N=6>5`, so
   an order-1 degree-2 polynomial recurrence fits any five rows, although
   nonzero constant-coefficient order-1 `x`-recurrences are impossible for
   `M>4` by §2.  More generally `M≤s(r+1)-1` always fits at cost parameter
   count `N>M`.
3. **Single-term (`d=0`) exact unconditional bound.**  For
   `p_0(m)s_m=0` on `M` distinct `m mod p` (`M<p`, `r<p`), let
   `Z=#{m∈S: s_m=0}`.  At the other `M-Z` rows one needs `p_0(m)=0`.
   Hence a nonzero `p_0` of degree `≤r` exists **iff `M-Z≤r`**.

   ```
   d=0 exact:  M ≤ r + Z.                                     (3.1)
   ```

   This is attained by `p_0(m)=∏_{m∈S, s_m≠0}(m-m)` (degree `M-Z`).
   For `x`, `Z≤2` (degree-2 zero divisor of `x`), so no nonzero single-term
   polynomial recurrence fits `M>r+2` rows.  For `y`, `Z≤3` on `E`, and for
   odd prime `n` actually `Z=0` on nonzero indices, giving `M≤r` (for
   `n=2`, `Z=1`).  Example: on T101 `x`, prefix `M=8` contains `Z=1`
   (`m=3`), so `r=7` is the exact first degree (`r<7` impossible); on
   T101/T211 `y` and T211 `x`, `Z=0` and `r=8` is the first degree.
4. **Constant coefficients `r=0`.**  The §2 divisor theorem remains
   unconditional: for `x`, no nonzero constant-coefficient recurrence fits
   `M>2s` distinct non-pole residues; for `y`, `M>3s`.  For `r≥1,s≥2`
   there is no proved analogous limit.

## 4. Empirical rank checks on T101/T211 (finite, not proof)

Fixtures: T101 `(p,a,b,n,G)=(101,59,6,107,(78,4))`,
T211 `(211,166,158,227,(155,121))`.  Exact `F_p` Gaussian elimination on
prefix rows `m=1..M` for full consecutive offsets and sparse supports:

- **Full-window scan:** `x` with `0≤d≤4`, `0≤r≤5`; `y` with `0≤d≤2`,
  `0≤r≤3`; `M` from 1 up to `N+4` (`N=(d+1)(r+1)`), total 1086 prefix-rank
  cases.  After accounting for trivial zero rows (all `s_{m+j}=0`; these
  occur only for `d=0` on T101 `x` at `m=3`), `rank=min(M-Z_rows,N)` held
  in **every** case (0 deviations).  In particular, at the square boundary
  `M=N` with no zero row, rank was full `N` in every case (0 accidental
  kernels).
- **Sparse supports:** `I∈{[0,2],[0,1,3],[0,3,5]}`, `r≤3`, `M≤N+3`, 232
  cases on T101/T211 `x`: `rank=min(M,N)` in all cases (0 deviations).
- **Order-1, `M=52`:** for both T101 and T211 and both `x` and `y`,
  `r=25` (`N=52`) has rank 52 (no kernel); `r=26` (`N=54`) has rank 52
  (kernel dimension 2).  This reproduces the earlier T101 observation and
  extends it to T211 and `y`.
- **Order-1, `M=10`:** both coordinates/fixtures have `r=4` (`N=10`)
  rank 10 (full square, no kernel) and `r=5` (`N=12`) rank 10 (kernel).
- **Model (A) identity check:** the unnormalized `B=2` identity holds
  50/50 rows on both fixtures/coordinates; the monic `B=4` ratio holds
  49/50 rows on T101 `x` (failure at `m=2`, `s_3=0`) and 50/50 on T211
  `x`; all `y` checks are 50/50.
- **Interpolation check:** on T101/T211 `y`, `M=10`, explicit degree-9
  `p_0` with `p_1=1` satisfies `p_0(m)s_m+s_{m+1}=0` on all 10 rows.

These finite results match the prediction `rank=min(M,N)` (generic full
column rank once `M≥N`), but they are **empirical**, not a proof for
structured matrices, other curves, or other index sets.

## 5. What is proved, what is open, and what would refute it

**Proved (unconditional under stated hypotheses).**

- Model (A): if `f=Σ h_j X_j` is nonzero, `M≤deg(f)_∞≤Σ(B_j+ρ)`;
  constants recover `M≤ρs`.  Exact low-pole-degree identities `f≡0`
  (explicit `B=2` unnormalized and `B=4` monic-except-zero-rows order-1
  recurrences) show that bounded rational-in-`P` coefficients alone do not
  yield a lower bound; a nonidentity/disjoint-pole/monic-check hypothesis
  is essential.
- Model (B): recurrence iff `rank B_{I,S,r}<|I|(r+1)`; `M<N` forces a
  nonzero kernel for every data (`r_dim=floor(M/s)`, `d_dim=floor(M/(r+1))`
  for a full window); `M≥N` admits a nonzero recurrence iff rank drops.
  Monic systems have the stated `N-1` / `U` parameter thresholds.  Order-1
  degree `≤M-1` interpolation fits any `M` rows; order-1 homogeneous
  degree `floor(M/2)` fits any `M` rows, giving explicit small-`M`
  counterexamples to extending the constant-coefficient divisor bound
  (`M=5,r=2,s=2`).  Single-term exact bound `M≤r+Z` (3.1) is proved, as
  is the `r=0` divisor bound.

**Open / not proved.**

- For model (B) with `r≥1` and `s≥2`, no divisor-style lower bound on `d`
  or `r` in terms of `M` is known; polynomial-in-`m` values are not values
  of a fixed bounded-pole rational function of `P`.
- For `M≥s(r+1)`, uniform nonexistence of a primitive nonzero polynomial
  recurrence of fixed support/degree is **open**.  The generic prediction
  `rank=min(M,s(r+1))` (full column rank for `M≥N`) is a heuristic; the
  rank scans above are finite evidence only.  Each fixed finite instance is
  exactly decidable by linear algebra.
- For model (A), no lower bound survives without ruling out `f≡0`; even
  with `f≠0`, high pole degree makes (2.1) vacuous, and the right
  bounded-degree non-cancellation classes are not classified.
- The threshold constants for monic/singular square cases (`M=N`), common
  factors, and rank behavior on arbitrary non-prefix sets `S` are not
  settled uniformly.

**What would refute / change the picture.**

- Any explicit nonzero **primitive** polynomial recurrence on T101/T211
  (or another curve) with `M≥s(r+1)` and no zero/trivial rows would refute
  the empirical full-rank pattern (not a theorem); a proof of
  `rank=min(M,s(r+1))` for all valid distinct rows would establish the
  parameter-count threshold as a theorem.
- Any claimed universal lower bound for model (B) with `r≥1` would be
  refuted if it forbids the dimension-forced fits `N>M` or the exact
  single-term bound `M≤r+Z`.
- Any claimed lower bound for model (A) based only on `B_j≤B` is refuted
  by `h_0=-X_1,h_1=X_0` (`f≡0`, `B=2`) and the `B=4` monic ratio; only a
  theorem conditional on `f≠0` (or disjoint pole supports) survives.

**Verdict.**  The divisor method is a valid conditional theorem for
rational functions of `P` with `f≠0`, not a general lower bound for
variable rational coefficients.  For polynomial-in-index coefficients the
only general bounds are the exact linear-algebra facts above (`M<N`
dimension existence; `d=0` exact `M≤r+Z`; constant `r=0` divisor bound)
and the trivial order-1 interpolation.  Beyond the parameter count, the
structured rank/nonexistence question is open; no ECDLP algorithm or
sublinear-complexity claim follows.

## Audit note (`POLY_RECURRENCE_BOUND_AUDIT.md`)

Accept with qualifications; no fatal algebra/metric error; all empirical numbers
reproduce exactly (49/49 lines ignoring elapsed; 0.14s internal/0.4s wall).
Conditional divisor bound, f=0 identities, model-B rank criterion, dimension
thresholds, interpolation fits, single-term bound correct in clean range.
Corrections:
- Monic normalization does not eliminate common factors; use primitive
  normalization or fix constant coefficient p_{j0}=1.
- Shifted-offset claim too strong: T101 x support{2,3} avoids zero rows and fits
  50/50 on prefix50.
- Monic y ratio has pole degree6 not4, script did not check; independent
  50/50 verified.
- r=0 divisor bound needs distinct offsets mod n (d<n).
- Clean-range caveat: T101 valid prefixes reach105>p=101; monic y interpolation
  fails at M=102 (m=1 and102 ratios conflict 84 vs65).
- §5 monic-system thresholds generic/full-row-rank not unconditional; open
  uniform-nonexistence excludes vacuous/zero rows and arbitrary sequences such
  as constant data.
- Verified 1086 full-window cases,33 zero-row,84 square with4 zero-row
  deficiencies/0 accidental kernels; 232 sparse 0 deviations; M52/M10 ranks.
