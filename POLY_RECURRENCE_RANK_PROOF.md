# Polynomial-in-index recurrence matrix: rank obstructions and conditional bounds

Sanity check: `POLY_RECURRENCE_RANK_CHECK.py` · output:
`POLY_RECURRENCE_RANK_OUTPUT.txt` (exact, internal runtime ~0.3 s).

Response to the open uniform full-column-rank question for
`POLY_RECURRENCE_BOUND_OPTION.md` / `SPARSE_RECURRENCE_BOUND_OPTION.md` /
`COORDINATE_RECURRENCE_LOWER_BOUND.md`.  **No ECDLP algorithm or sublinear-DLP
claim is made.**  Proved statements are labelled; finite rank searches are
empirical and are not proofs for other curves or ranges.

## 1. Bottom line

For the clean-range matrix

```
B_{I,S,r}(m,(j,k)) = s_{m+j} m^k,     s_m = x(mG) or y(mG),
m in S (|S|=M, distinct mod p), j in I (|I|=s), 0<=k<=r, N=s(r+1),
```

uniform full column rank for `M >= N` is **false**, even after excluding zero
rows, poles, non-primitive coefficient vectors, and common factors.  Explicit
counterexamples exist for small primes (including `n<p`, `n=p`, and `n>p`), for
both `x` and `y`, for `r=0` and `r>=1`, and even for strict `M>N`.  Several are
listed in §2 and verified in the script.  The p=13, n=11, r=1 example is a
square matrix with full primitive kernel; its natural `p_1=1` specialization
means the kernel is a genuine monic-constant order-1 fit.

What remains true is conditional/partial:

- exact linear-algebra trichotomy (`M<N` always kernel; `M>=N` iff rank `<N`);
- constant coefficients `r=0`: divisor bound `M<=rho*s`, `rho=2` for `x`,
  `rho=3` for `y` (already proved, distinct offsets mod `n`);
- single-term `s=1`: `M<=r+Z` (already proved);
- **new proved partial bound** for consecutive rows and order 1 with one
  coefficient normalized to `1`: a finite-difference/divisor argument gives
  `M <= 3r+5` (`x`) or `M <= 4r+7` (`y`) when `n>=5`, `n!=p`, and no zero row;
- conversion of polynomial-in-`m` coefficients to rational functions of `P`
  is possible only through a high-pole-degree lift (generically pole degree
  `>=M`), so the divisor bound becomes vacuous; low-pole lifts are special and
  conditional on `f!=0`.

The general homogeneous problem for `s>=2`, `r>=1` (both coefficients allowed
positive degree) remains open in the useful range near `M=N`; it is not a
uniform theorem.

## 2. Explicit counterexamples (proved by exact arithmetic)

Columns are ordered `(j,k)` with `j` outer and `k=0..r` inner.  `S` is a
consecutive prefix `m=1..M`; every row is finite and nonzero; every listed
kernel vector has polynomial gcd `1` and is nonzero at every row.

| # | curve / `G` / coordinate | `I` | `r` | `S`, `M`, `N` | rank | kernel polynomials `p_j(m)` |
|---|---|---|---|---:|---|
| C1 | `F_7: y^2=x^3+x+4`, `n=5`, `G=(4,3)`, `y` | `{0,1}` | 0 | `{1,2,3}`, `M=3>N=2` | 1 | `p_0=1`, `p_1=1` |
| C2 | `F_13: y^2=x^3+7x+7`, `n=11`, `G=(2,4)`, `y` | `{0,1}` | 1 | `{1,2,3,4}`, `M=N=4` | 3 | `p_0=3+8m`, `p_1=1` |
| C3 | `F_13: y^2=x^3+8x+6`, `n=11`, `G=(2,2)`, `y` | `{0,1}` | 1 | `{1,2,3,4,5}`, `M=5>N=4` | 3 | `p_0=10+5m`, `p_1=4+m` |
| C4 | `F_13: y^2=x^3+2`, `n=19>p`, `G=(1,4)`, `x` | `{0,1,2}` | 1 | `{1..6}`, `M=N=6` | 5 | `p_0=4m`, `p_1=m+9`, `p_2=m+8` |
| C5 | `F_101: y^2=x^3+44x+30`, `n=11`, `G=(23,33)`, `x` | `{0,1}` | 1 | `{1,2,3,4}`, `M=N=4` | 3 | `p_0=3+64m`, `p_1=50+m` |

All coefficients are in the indicated `F_p`.  For C2 the matrix is

```
m=1: [ 4,  4,  8,  8]
m=2: [ 8,  3,  4,  8]
m=3: [ 4, 12,  9,  1]
m=4: [ 9, 10, 10,  1]
```

with kernel `(3,8,1,0)^T`, i.e. `(3+8m)y_m + y_{m+1} = 0` on `m=1..4`.
The ratio sequence `-y_{m+1}/y_m` happens to be the affine polynomial
`8m+3` on these four rows (values `11,6,1,9 mod 13`).

C1 shows `M>N` already for `r=0` (trivial short-subgroup value coincidence:
`y_m` alternates `3,4,3,4` on `n=5`).  C3 and C4 show strict `M>N` and `n>p`
respectively for `r=1`.  C4 has `M=6<p=13`, `m+j<=8<19`, so it is squarely in
the clean range.  C5 shows the phenomenon persists at `p=101`.

**Verdict on uniformity:** a single row of this table refutes any universal
full-column-rank theorem under the stated clean-range/finite/nonzero-row/
primitive hypotheses.

## 3. Exact rank criterion, primitive reduction, and zero rows

These facts remain unchanged and are the right framework.

**Lemma 1 (proved).** In the clean range (`r<p`, `M<p`, `m` distinct mod `p`,
all `s_{m+j}` finite), the recurrence exists with coefficient polynomials
`p_j`, `deg p_j<=r`, not all zero, iff `ker B != {0}`.

- A nonzero kernel vector with common factor `g(m)` of degree `t` and root set
  `R_g⊂S` reduces to a degree `<=r-t` relation on `S\R_g` (rows at roots are
  vacuous).  Dividing by `gcd(p_j)` gives a primitive relation; primitive
  means at least one `p_j(m)!=0` at every `m in S` (otherwise `(m-m0)` divides
  every `p_j`).
- A row where all `s_{m+j}=0` is a zero row of `B` and imposes no condition.
  In every counterexample above neither phenomenon occurs: zero rows = 0 and
  primitive = True.
- `M<N` always gives a kernel (dimension count).  Hence all counterexamples
  with `M=N` are beyond the dimension threshold.

## 4. Conversion to rational-in-`P` coefficients, and why it is vacuous

Let `D=B[O]` and `L(D)={h in F_p(E): div(h)_inf <= B[O]}`.  On genus 1,
`l(D)=B` for `B>=1` (and `1` for `B=0`), with basis monomials in `x,y` of
pole orders `0,2,3,4,...`.

**Lift criterion (proved).** A value vector `(p_j(m))_{m in S}` comes from some
`h_j in L(B_j[O])` iff it lies in the image of evaluation at the `M` points
`mG`.  For `B_j` compared with `M`:

- `B_j > M`: evaluation is surjective (rank `M`), since a nonzero
  `h in L(B_j[O] - sum_{m in S}[mG])` would have positive degree divisor and
  `l = B_j-M`, giving kernel dimension `B_j-M`.
- `B_j < M`: evaluation is injective (rank `B_j`), because nonzero `h` has at
  most `B_j` zeros; image has codimension `M-B_j`.
- `B_j = M`: image has rank `M`, except in the special boundary case
  `sum_{m in S}[mG] ~ M[O]` (i.e. `S` is the zero divisor of a function with
  pole divisor `M[O]`), where rank is `M-1`.

Consequently **every** coefficient vector on `M` points has a rational lift
with `B_j<=M+1` (choose `B_j=M+1`), but that lift is useless in the divisor
bound.  If `p_j` lifts to `h_j` and
`f(P)=sum_j h_j(P) X_j(P)` is not identically zero, then as in model (A)

```
M <= deg(f)_inf <= sum_{j:h_j!=0} (B_j + rho),      rho=2 (x), 3 (y).
```

A nonvacuous bound requires `sum(B_j+rho) < M`, so in particular each small
`B_j<M` imposes `M-B_j` linear constraints on the values `p_j(m)`.  A generic
low-degree polynomial `p_j` does **not** satisfy them.  If all `B_j` are
`Theta(M)`, the right-hand side is `>=M` and the inequality is empty.

The rigorous obstruction is therefore:

> Uniform full column rank would follow from a low-pole-degree conversion
> theorem for polynomial-in-`m` coefficient values on the chosen rows; no such
> conversion exists in general.  Counterexamples C1–C5 are finite-field
> coincidences where a low-degree polynomial agrees with a higher-complexity
> ratio on the selected rows.

For monic order 1 (`p_0 s_m + s_{m+1}=0`), the natural lift is
`h_0(P)=-X_1(P)/X_0(P)`, `h_1=1`, for which `f=-X_1X_0+X_0X_1\equiv 0`
identically.  This is exactly the model-(A) `f=0` loophole; the divisor bound
says nothing, which is why the finite-difference argument of §5 is needed.

**Hasse derivatives.** For a polynomial `p(m)` of degree `<=r`, Hasse
derivatives `D^{(t)}_m p` vanish for `t>r`.  But `m` is only the discrete-log
coordinate on the cyclic subgroup, not an algebraic local parameter on `E`;
there is no rational function `m(P)` on `E` and no Hasse chain rule for
`D^{(t)}_P(p(m(P)))`.  So Hasse derivatives do not produce a fixed
low-pole rational function on `E`.  Finite differences do, because
`m -> m+1` corresponds to translation `P -> P+G` on `E`, which acts on
`F_p(E)`.

## 5. New proved conditional bound: monic order-1 via finite differences

**Theorem 2 (monic-constant order-1 bound; proved).** Let `p>3`, let `G` have
prime order `n>=5`, and assume `p` does not divide `n` (for prime `n` this is
just `n!=p`).  Let `s_m=phi(mG)` with `phi=x` (`rho=2`) or `phi=y` (`rho=3`).
Let `S={m_0,...,m_0+M-1}` be consecutive finite rows (`m+j` indices valid) and
assume no row has `(s_m,s_{m+1})=(0,0)`.  Suppose `r<p` and a polynomial
`p_0` of degree `<=r` satisfies either orientation

```
p_0(m) s_m + s_{m+1} = 0    for all m in S,      or
s_m + p_1(m) s_{m+1} = 0    for all m in S.
```

Then

```
M - r - 1 <= rho (r + 2),
i.e.   M <= 3r + 5  (x),      M <= 4r + 7  (y).
```

**Proof.** Consider the first orientation (the second is identical with
`X_0,X_1` swapped).  The no-zero-row condition forces `s_m!=0` for every row
start `m in S`: if `s_m=0`, the relation gives `s_{m+1}=0`, a zero row.  Put
`P=mG` and

```
R(P) = -X_1(P)/X_0(P) = -x(P+G)/x(P).
```

Then `a_m:=R(mG)=p_0(m)` for `m in S`.  Since `p_0` has degree `<=r`, its
`(r+1)`-st forward difference vanishes identically, so

```
F(P) := sum_{i=0}^{r+1} (-1)^{r+1-i} C(r+1,i) R(P+iG)
```

satisfies `F(mG)=0` for `m=m_0,...,m_0+M-r-2` (`M-r-1` distinct points).
All these evaluations are finite because `m+i` runs over row starts in `S`,
where `s` is nonzero.

`R=-X_1/X_0` has poles only at zeros of `X_0` (and is finite/vanishing at
`O`), hence `deg(R)_inf <= rho` (2 zeros for `x`, 3 for `y`).
Therefore `deg(F)_inf <= rho(r+2)`.

If `F` is not the zero function, its number of zeros is at most its pole
degree, giving `M-r-1 <= rho(r+2)`.  If `F==0`, then with
`(T_G h)(P)=h(P+G)` we have `(T_G-1)^{r+1}R=0`.  Since `T_G^n=1` and `p` does
not divide `n`, `t^n-1` is squarefree in `F_p[t]`; the minimal polynomial of
`T_G` is squarefree, so `(T_G-1)^{r+1}R=0` implies `(T_G-1)R=0`.  Thus `R` is
invariant under the order-`n` subgroup `<G>`.  It therefore factors through the
separable quotient isogeny `E -> E/<G>` of degree `n`: `R=h o phi`, and
`deg(R)_inf = n deg(h)_inf`.  But `R` is nonconstant (its pole divisor would
otherwise have to be both `rho[-G]` and `rho[O]`, impossible for `G!=O`), so
`deg(R)_inf >= n >=5`, contradicting `deg(R)_inf <= rho <= 3`.  Hence `F!=0`
and the bound follows.  ∎

**Scope and limitations.** This rules out the monic-constant order-1
subfamily on long consecutive intervals, an actual unconditional
nonexistence statement beyond parameter count.  It does **not** prove full
column rank of the full homogeneous `2(r+1)`-column order-1 matrix (where both
`p_0,p_1` may have positive degree), and the constants are weaker than the
conjectural `M>=2(r+1)` threshold.  For `n=p`, `T_G` can be unipotent
(`(T_G-1)^p=0` in characteristic `p`), so the invariance step fails; our small
scans indeed found counterexamples with `n=p`, as well as with `n!=p`.  If the
`x` or `y` denominator zeros cause extra cancellation, the pole bound only
improves; no disjoint-pole-support hypothesis is needed.

Sanity checks on T101/T211 (`x`: `r=1,M=9` and `r=2,M=12`; `y`: `r=1,M=12`,
`r=2,M=16`, `r=3,M=20`) confirm the corresponding monic affine systems are
inconsistent.

## 6. Other obstructions and "small `m`" effects

1. **Negation symmetry does not force a drop at `M>=N`.**  For balanced
   no-wrap symmetric `I` (`j -> -j mod n`) and `S` (`m -> -m mod n`), the row
   involution and polynomial substitution `p(m)->p(-m)` split the matrix into
   `+/-` blocks (`x` preserves sign, `y` flips it).  If `|I|` is odd and
   symmetric it contains `0`, so the fixed row `m=0` is the pole row
   `s_0` and is excluded; if `|I|` is even then `N=|I|(r+1)` is even and the
   column parity dimensions balance.  A parity count shows row eigenspace
   dimensions are at least the relevant column eigenspace dimensions whenever
   `M>=N` and no fixed pole row is used; symmetry alone can force deficiency
   only below the dimension threshold.  Thus observed counterexamples are
   value coincidences, not merely reflection-symmetry rank defects.
2. **Small `m mod p` / zero residue.**  `m=0` makes the Vandermonde row
   `(1,0,...,0)`, so only constant terms contribute; this is a genuine
   specialization but not by itself a rank deficiency.  If all `p_j(0)=0`,
   then `m` is a common factor and primitive normalization removes it; if not,
   the row imposes a normal constraint.  In the full window `I` containing
   `0`, `m=0` is already a pole row and excluded.
3. **Outside the clean range.**  If `r>=p`, multiples of `m^p-m` represent
   the zero function on `F_p` (automatically a kernel with common factor /
   vacuous rows; reduce `r` to `<=p-1` before primitive testing).  If rows
   collide modulo `p` (`M>p` or scattered `S` with `n>p`), the polynomial
   factor is identical on colliding rows while the `s_{m+j}` values are not,
   so dimension counts in the `r+1` coefficient space change; all examples
   above stay in `M<p` with distinct residues.
4. **Short subgroup / small-field coincidences.**  For small `n`, sequences
   are short and ratios `-s_{m+1}/s_m` can be low-degree on a prefix by
   chance; C1 is the extreme `n=5` alternation, C2 is an affine ratio on four
   rows.  For random square matrices over `F_p` the determinant vanishes with
   heuristic probability about `1/p`; scanning `Theta(p)` curves/subgroups at
   each small `p` therefore produces accidental kernels regularly.

## 7. Empirical finite searches (not proofs)

Exact `F_p` rank scans beyond the earlier 1086/232 fixture cases:

- Prefix square cases `M=N`, `p in {11,13,17,19,23,29,31}`, `I={0..d}` for
  `d=1..3`, `r=0..3`, finite rows and no zero rows: **910 primitive rank
  drops among 22,714 cases** (194 with `n>p`, 131 with `n=p`, 585 with
  `n<p`).  These include the table examples.
- Strictly overdetermined prefixes `M=N+1` and `M=N+2`, `p=13..31`, `n<p`,
  `r<=2`: **112 primitive rank drops among 22,156 cases** (85 with `r>=1`),
  e.g. C3 (`M=5,N=4,r=1`).
- Deterministic p=101 random-curve sample in the script: 120 curves, 552
  square prefix cases, 4 primitive rank drops (2 with `r>=1`), including C5.
- T101/T211 controls in the script: square rank `N` for both coordinates at
  `I={0,1},r=1` (rows `1..4`) and `r=2` (rows `10..15`); no contradiction:
  those fixed instances remain full rank.

The heuristic for larger random instances is still "full rank unless an
accidental algebraic coincidence occurs"; the finite scans do not prove
uniform nonexistence for any structured infinite family, and the explicit
counterexamples disprove universal full rank.

## 8. Proved / empirical / open summary

**Proved.**

- Uniform full column rank for `M>=N` is false: C1–C5 are exact primitive
  counterexamples with no zero rows, covering `n<p`, `n=p`, `n>p`, `r=0`,
  `r=1`, and strict `M>N`.
- Exact rank/primitive reduction (Lemma 1); zero rows and common factors are
  correctly separated.
- Rational lift criterion (§4): arbitrary coefficient values lift with pole
  degree `~M`; low-pole lifts require linear compatibility; a low-pole lift
  with `f!=0` yields `M<=sum(B_j+rho)`.
- Monic-constant order-1 finite-difference bound (Theorem 2): on consecutive
  rows, `n>=5`, `p` not dividing `n`, no zero row, `M<=3r+5` (`x`) or
  `M<=4r+7` (`y`); this is unconditional and uses `f==0` translation
  invariance to contradict the pole degree of `R`.
- Constant-coefficient `r=0` and single-term `s=1` bounds from the earlier
  notes remain valid under their hypotheses.

**Empirical.**

- The small-prime and p=101 rank-drop counts in §7 and the T101/T211 controls;
  these are finite exact computations only.

**Open.**

- A clean structural classification of all primitive kernels for general
  `s>=2`, `r>=1`, and in particular whether full column rank holds for all
  fixed large-prime curves/subgroups with no accidental coincidence, or what
  Diophantine condition on `(E,G,p,n,S)` rules out the ratio coincidences.
- Generalization of the finite-difference/divisor method beyond monic-constant
  order 1 (e.g. arbitrary homogeneous polynomial coefficient vectors of degree
  `r`, or multiple offsets), and sharp thresholds matching `M>=s(r+1)`.
- Behavior outside the clean range and for `n=p` unipotent translation, and
  the exact role of special CM automorphisms/scaling symmetries.

**Verdict.** The divisor method alone cannot settle polynomial-in-index
coefficients because a `P`-rational lift costs pole degree `~M`; finite-field
value coincidences produce genuine primitive kernels at and above the
parameter threshold, so the generic full-rank prediction is only a heuristic.
For the monic order-1 consecutive subcase, finite differences turn the hidden
identity into a bounded-pole rational function and yield a new proved linear
bound.  General homogeneous full column rank for `M>=N` is false uniformly,
and the sharp structural classification remains open.  No algorithmic/DLP
consequence is claimed.

## Audit note (`POLY_RECURRENCE_RANK_AUDIT.md`)

Accept with corrections; core math/no ECDLP claim; C1-C5 exact, theorem2
x M<=3r+5/y M<=4r+7 valid, rational-lift/reflection parity correct; rerun
47 lines match, 0.28s vs0.29s; independent scans 910/22714,112/22156,p101
4/552 reproduce. Corrections:
- False coverage sentence: C1-C5 do NOT cover n=p (n values5,11,11,19,11);
  independent n=p examples exist (131 primitive drops) not in table.
- "120 curves" miscount: p101 120 draws one singular skipped ->119 curves.
- Missing f!=0 qualifier in §4 low-pole conversion theorem (monic lift f=0).
- Theorem2 not sharp: r=0 bound2rho+1 vs exact constant-coeff2rho; no sharpness
  at r>=1 shown.
- Undocumented scan filters (b!=0,M<p,primitive kernel,n>=5/7); scans not in
  supplied script.
- Small-prime accidents: raw drop rates track ~1/p; p101 hits all small
  subgroup orders n=7,11,17,29 -> not evidence generic large-n rank failure.
- Table lacks strict x example (strict rows C1/C3 y) though independent strict
  x drops exist; script enum_G assertion vacuous.
