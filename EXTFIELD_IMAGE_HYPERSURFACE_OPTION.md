# Geometry of the reduced-arity image hypersurface

**Files:** `EXTFIELD_IMAGE_HYPERSURFACE_OPTION.md` (this note),
`extfield_image_toy.py`, `extfield_image_output.txt` (script wall time ~20.6 s,
<60 s; deterministic counts). **No existing repository files were modified.**
This is a **family-specific extension-field study** for `E/F_{q^d}` with a
proper subfield `F_q`, generic `A,B` outside proper subfields, prime order
`n≈q^d`, and factor base `x(P)∈F_q`. It makes **no generic prime-field ECDLP
claim** and **no practical `O(n^{1/3})` claim**.

---

## 1. Question and verdict

For reduced arity `m=d-1`, consider

```
Phi : Sym^{d-1}(C) -> A = Res_{F_{q^d}/F_q}(E),
```

where `C` is the factor-base curve (`x∈F_q`, `y∈F_{q^d}` with
`y²=x³+Ax+B`) and `Phi` is addition in `A(F_q)=E(F_{q^d})`. The source has
dimension `d-1`, `A` has dimension `d`, and the image closure `D` is a divisor
when `Phi` is generically finite onto its image.

**Verdict.** The geometry is clean and explains the reduced-arity method, but it
does **not** give a cheaper rejection or solving mechanism:

1. `C` is geometrically irreducible of genus
   `g = 1 + 3(d-1) 2^{d-2}` (`13` for d=3, `37` for d=4, `241` for d=6), with
   `x:C→P^1` of degree `2^d` and `3d+1` branch points. Its `F_q` points are the
   expected affine factor-base points plus one rational point at infinity (for
   odd prime d; e.g. 7 points at d=3,q=3 and 11 at d=3,q=5 on the toys).
2. The image closure `D` is the pullback under the `x`-coordinate map
   `A→(P^1)^d` of a hypersurface `H_x` in target `x`-coordinates, independent of
   the target `y`-signs. Generically `H_x` has multidegree
   `δ = (2^{d-2})^d = 2^{d(d-2)}` in each conjugate coordinate (d=3: `8`;
   d=4: `256`; d=6: `16,777,216`), and the divisor class is
   `D = 2δ Θ = 2^{d(d-2)+1} Θ`, where `Θ` is the product principal polarization.
   Thus d=3: `16Θ`; d=4: `512Θ`; d=6: `33,554,432 Θ`.
3. The map `Phi` is birational onto `D` (generic degree **1**) under generic
   irreducibility/unique-common-root assumptions, yet `D` is very non-normal.
   Normalization is `Sym^{d-1}(C)` (smooth), while `D` has arithmetic Euler
   characteristic enormously larger: d=3 `χ(O_D)=4096` vs `χ(O_{Sym²C})=66`
   (difference `4030`); d=4 `χ(O_D)=-512^4` vs `-binom(36,3)=-7140`;
   d=6 `χ(O_D)=-2^{150}` vs `-binom(240,5)`.
4. **Intrinsic vs direct elimination.** For d=3 the intrinsic `H_x` is the
   resultant of three conics in the two elementary-symmetric variables
   `e1,e2`: generic multidegree `(8,8,8)`, total degree `15`, **484 terms** over
   Q. The direct ordered `(x1,x2)` Semaev resultant is `H_x²` (multiplicity
   `|S_2|=2`), degree `16` per target coordinate (exp 30 total degree); for
   d=4 the ordered `S_3` multiplicity is `6`, so direct elimination carries
   degree `~6·256=1536` per coordinate vs `256`. However **symmetrization
   already produces the same `H_x`** in `e`-variables. Intrinsic geometry is not
   an equation smaller than symmetrized elimination; for d=4/d=6, eliminating
   the descended system to the single target resultant `H_x` produces degree
   `256` / `2^24` per coordinate, vastly larger than the degree-4/16
   symmetrized system equations.
5. **Membership ≠ rational split preimage.** Exact toy enumeration gives:
   d=3,q=5: `D(F_q)=59` of `n=127`; rational split affine preimages `37/59`
   (62.7%), allowing `O` `47/59` (79.7%); **12/59 (20.3%)** are geometric image
   points with no rational split preimage even allowing `O`, and `22/59` lack an
   affine split preimage (10 are factor-base boundary points via `O+P`).
   d=4,q=3 partial: `59/73` points have an `F_q`-rational `e`-incidence solution
   (lower bound for full `D(F_q)`), only `44/59` (74.6%) admit a rational split
   affine triple (`45/59` allowing `O`). Asymptotically, a rational point of
   `D(F_q)` has a rational split affine preimage only with heuristic fraction
   `~1/m!` for generic `B_x~q/2` (`1/2, 1/6, 1/120` for m=2,3,5): the geometric
   closure accepts many non-split Galois-stable divisors.
6. **Cost.** No exponent gain. The reduced-arity plain relation budget stays
   `~m! q²` attempts (constants depending on m) and linear algebra `~q²`;
   geometric rejection removes the `1-1/q` failed targets but still requires
   rational-splitting filtering/solving on a `1/m!` surviving fraction, and
   constructing/evaluating `H_x` costs at least its enormous degree/support
   (especially d=6, `δ=2^24` per coordinate, dense support enormous). No cheaper
   rejection, no new solver, and no `q^{o(1)}` per-attempt method was obtained.

---

## 2. Factor-base curve `C`: components, normalization, genus

Let `K=F_{q^d}`, `A_i=A^{q^i}`, `B_i=B^{q^i}`, `f_i(x)=x^3+A_i x+B_i`.
Over `\bar F_q`, with `K⊗\bar F_q ≅ \bar F_q^d`, the Weil-restriction
coordinates split and

```
C_{\bar F_q} : y_i^2 = f_i(x),  i=0,...,d-1.
```

This is the fiber product of the `d` double covers `E_i→P^1_x` over the common
`x`-line. For generic `A,B` outside proper subfields, the `f_i` are pairwise
coprime squarefree cubics and the square classes `f_i` are independent in
`\bar F_q(x)^*/\bar F_q(x)^{*2}` (no product over a proper nonempty subset is a
square). Hence `C_{\bar F_q}` is **geometrically irreducible**, and over `F_q`
`C` is a geometrically irreducible curve (not a union of conjugate components).
The script verifies pairwise coprime `f_i` and squarefreeness of
`Norm_{K/F_q}(f)=∏ f_i` on the q=3,5,d=3 and q=3,d=4 toy curves.

The cover `x:C→P^1` has degree `2^d`, Galois group `(Z/2)^d` over `\bar F_q`.
Branching: the `3d` roots of the `f_i` (simple branch points) and `∞` (each
`f_i` has a pole of order 3, odd; all quadratic subcovers ramify at `∞` with
inertia 2), total `B=3d+1` branch points, each contribution `2^{d-1}` to
Riemann–Hurwitz. Thus

```
2g-2 = -2·2^d + (3d+1) 2^{d-1}
g = 1 + 3(d-1) 2^{d-2}.
```

| d | g | deg x | branch pts | infinity branches `2^{d-1}` |
|---:|---:|---:|---:|---:|
| 3 | 13 | 8 | 10 | 4 |
| 4 | 37 | 16 | 13 | 8 |
| 6 | 241 | 64 | 19 | 32 |

For odd prime `d`, a sign vector at infinity fixed by q-Frobenius up to global
sign must have constant signs (`++...`), so exactly one `F_q`-rational branch at
infinity, namely `O`; the other branches form non-rational Frobenius orbits. For
even `d` extra `lambda=-1` fixed sign patterns can occur; the exact point counts
in §5 are only for d=3 (odd) and the d=4 `F_q` points counted are those of
`E(F_{q^4})`.
The affine `F_q` points of `C` are exactly the signed factor-base points
`(x,±y)` with `x∈F_q`, `y²=f(x)∈K`; projective normalization adds the rational
`O` for odd d.

---

## 3. Image closure `D`: equation, divisor class, degree, singularities

Let `x_R∈K` have conjugate coordinates `X_i=x_R^{q^i}`. On the target
`x`-space `(P^1)^d`, define `H_x(X_0,...,X_{d-1})` as the resultant of the `d`
equations

```
F_i(e; X_i) = 0,  i=0,...,d-1,
```

where `F_i(e;X_i)=S_{m+1}(x_1,...,x_m,X_i)` written in the elementary-symmetric
variables `e=(e_1,...,e_m)` of the `m=d-1` summand x-coordinates, with
coefficients `A_i,B_i`. Here `S_{m+1}` has ordinary total `e`-degree
`≤D=2^{m-1}=2^{d-2}` and degree `D` in `X_i` (symmetrized Semaev support in the
simplex `a_1+...+a_m≤D`). The incidence variety

```
V = { (e,X) ∈ P^{m}_e × (P^1)^d_X : F_i(e;X_i)=0  ∀i }
```

has dimension `m`, and projection `V→H_x` is generically birational (unique
common root of the `d` equations on the resultant hypersurface). The
multivariate resultant of `d` forms of degree `D` in `d` variables has
coefficient degree `D^{d-1}` in each form; substituting coefficients of degree
`≤D` in `X_i` gives multidegree `δ = D^d = (2^{d-2})^d = 2^{d(d-2)}` in each
`X_i` (saturated for generic nondegenerate leading forms; verified explicitly at
d=3, where `term count =484`, `(8,8,8)`, total degree `15`). Then

```
D = π_x^{-1}(H_x) ⊂ A_{\bar F_q} = ∏_{i=0}^{d-1} E_i.
```

Because `x_i:E_i→P^1` has degree 2 and `x_i^*O_{P^1}(1) ≅ O_{E_i}(2O_i)`, the
line bundle class is

```
[D] = δ · Σ_i pr_i^*(2[O_i]) = 2δ · Σ_i pr_i^*[O_i] = 2δ Θ,
```

where `Θ=Σ_i pr_i^*[O_i]` is the product principal polarization. This is a
**pullback from the product of x-lines**, independent of the target `y`-signs;
so `D` is a special (non-generic) member of the linear system `|2δΘ|`, and a
target `R∈A(F_q)` lies on `D` iff the resultant condition on its `x`-coordinates
holds. All `2^d` sign choices of `y_R` over a generic point of `H_x` lie on `D`
(switching the sign on one factor is achieved by flipping all summand signs on
that factor).

**Generic degree.** Under generic independence, `V→H_x` is birational, and
`Sym^{m}(C)→V` has degree `2^d` (choices of factor signs modulo the global sign
flip per factor), while `D→H_x` also has degree `2^d`; the map
`Sym^{m}(C)→D` is therefore generically **degree 1** (birational). For d=3 this
also matches the direct resultant: eliminating ordered `(x1,x2)` gives `H_x²`,
exactly two ordered lifts `(x1,x2)`/`(x2,x1)` of the unique unordered solution.
For d=4 the ordered `S_3` multiplicity is `6` and the direct resultant carries
`H_x^6`.

**Arithmetic invariants and non-normality.** For a divisor `D` of class `cΘ` on
an abelian `d`-fold (ambient dimension `d`), `χ(O_D)=(-1)^{d+1} c^d` (since
`Θ^d=d!`). The normalization is `Sym^{m}(C)`, whose `χ(O)` is the coefficient
of `t^m` in `(1-t)^{g-1}`, i.e. `(-1)^m binom(g-1,m)`. Thus:

| d,m | g | δ | `[D]=cΘ` | `χ(O_D)` | `χ(O_{Sym^m C})` | difference |
|---:|---:|---:|---:|---:|---:|---:|
| 3,2 | 13 | 8 | `16Θ` | `4096` | `66` | `4030` |
| 4,3 | 37 | 256 | `512Θ` | `-512^4=-68,719,476,736` | `-7140` | `-68,719,469,596` |
| 6,5 | 241 | `2^24` | `2^25 Θ` | `-2^150` | `-binom(240,5)` | enormous |

For d=3, the x-space hypersurface `H_x` itself has arithmetic `χ(O_{H_x})=344`
(via `P^1^3` Koszul, class `(8,8,8)`), while its normalization `V` (incidence
complete intersection of divisors `(2,2e_i)` in `P^2×(P^1)^3`) has
`χ(O_V)=20`; difference `324`. This quantifies the conductor/double-locus
non-normality.

**Singular locus (d=3).** `D` is singular/non-normal generically along:
- the origin `O∈A`, fiber of the contracted **anti-diagonal**
  `Δ_-={P+(-P):P∈C}≅C` (so `Sym²C→D` is birational but not finite at `O`;
  `P+(-P)=O` for a 1-parameter family);
- the image of the **diagonal** `Δ_+={P+P=2P:P∈C}`, where the addition map
  `Sym²C→A` has differential rank `<2` (ramification of the symmetric quotient);
  its image is the curve `2C⊂D`;
- the **double curve** where two distinct unordered pairs `{P1,P2}`,
  `{Q1,Q2}` have the same sum (equivalently `V→H_x` has two distinct conic
  roots / `H_x` is a double hypersurface along its resultant discriminant);
- isolated branch/ramification intersections (where some `y_i=0` coincide with
  `H_x` or its gradient vanishes on the ramification divisor of `x:A→(P^1)^3`).

`D` also contains the factor-base curve `C` itself (as `O+P`, `O∈C`). This
explains many "geometric but non-affine-split" rational points.

---

## 4. Intrinsic equation vs direct Semaev elimination

- **d=3,m=2.** Using Dixon's resultant over Q at generic parameters
  `(A_i,B_i)=(1,2),(3,5),(7,11)` (the three conjugates are general for degree/
  support statistics), `H_x` has generic multidegree `(8,8,8)`, total degree
  `15`, and **484 monomials**; the affine Dixon determinant also carries
  extraneous factors `(X0-X1)(X1-X2)(X0-X2)` from the conics' common point at
  infinity when target conjugates coincide. The direct ordered `(x1,x2)` Semaev
  resultant in the same representation is `H_x²` (specializing `X0=2,X1=3` gives
  degree `16` in `X2` and factors as a square of a degree-`8` factor), i.e.
  multidegree `(16,16,16)` and double total degree, because the two ordered
  permutations of `(x1,x2)` give two common points; the symmetric equation
  removes exactly the `|S_2|=2` orbit multiplicity.
- **Symmetrized Semaev comparison.** In `e`-variables the descended system is
  three conics `F_i(e;X_i)=0`; its elimination condition *is* `H_x`. So the
  intrinsic equation is identical to the symmetrized elimination object, not a
  smaller equation. Its `484`-term `(8,8,8)` resultant is the generic dense
  support after factoring; no hidden low-degree factor or theta-function
  simplification appears in d=3.
- **d=4,m=3.** The symmetrized equations are `F_i(e;X_i)` of total `e`-degree
  `D=4` in three variables (support simplex `C(7,3)=35` monomials; our generic
  symbolic `S_4(e;X,A,B)` has 118 `(e,X)` monomials at fixed generic
  coefficients). Eliminating to the target resultant gives multidegree
  `δ=4^4=256` per conjugate, and direct ordered `x`-elimination multiplies by
  `3!=6` → `~1536`. The symmetrized system itself is much smaller than its
  target resultant; the intrinsic target equation is a huge-eliminant object,
  not a cheaper representation.
- **d=6,m=5.** `δ=16^6=2^24=16,777,216` per conjugate coordinate, class
  `2^25 Θ`; dense support is astronomically larger than the symmetrized system
  support (20,349 monomials, generic Froberg max columns 230,300) and its
  target-resultant representation is completely non-constructible. The
  direct unsymmetrized multiplicity adds `5!=120`.

Thus the intrinsic target equation is **same degree as symmetrized elimination**
and **strictly higher degree** than the individual symmetrized system
equations; compared with direct unsymmetrized elimination it only removes the
constant orbit multiplicity `m!` (which symmetrization already does).

---

## 5. Rational image points vs rational split preimages (exact toy measurements)

We enumerated all `n` points of `E(F_{q^d})` (`A(F_q)`) and counted:
- `geom`: `R∈D(F_q)` (geometric image closure; for d=3 tested by the three
  conic resultant/common-root criterion, including boundary `x∈F_q` and `O`);
- `rat_split_aff`: `R=P1+...+Pm` with `P_i` affine factor-base points
  (`x_i∈F_q`, `y_i∈K`);
- `rat_split_allow_O`: additionally allowing `O` (projective `C(F_q)`);
- `rat_e`: `R` admitting `e∈F_q^m` solving the descended `S_{m+1}` equations
  (Galois-stable x-divisor, not necessarily split into linear factors over `F_q`).

The script's `d=3` membership test was cross-checked: all rational split sums
and all `rat_e` points lie in `geom`; no rational split sum is rejected.

| q,d | n | F_aff | geom `D(F_q)` | rat_split_aff | allow O | rat_e | geom\aff | geom\allowO | aff/geom | allowO/geom |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3,3 | 37 | 6 | 23 | 17 | 23 | 19 | 6 | 0 | 0.739 | 1.000 |
| 5,3 | 127 | 10 | 59 | 37 | 47 | 47 | 22 | 12 | 0.627 | 0.797 |

Details:
- q=3,d=3: the 6 `geom\rat_aff` are exactly factor-base boundary points
  reachable only via `P=P+O` (`factor_base_only=6`); all `geom` points have a
  rational split preimage allowing `O`; 4 `geom` points need non-`F_q` `e`.
- q=5,d=3: `geom\rat_aff=22` = 10 factor-base boundary points + 12 non-factor-
  base points without affine split; `geom\rat_split_allow_O=12/59=20.3%` have
  **no rational split preimage at all** even allowing `O`; `geom\rat_e=12`
  points have no `F_q`-rational `e` (boundary or conjugate-root/double locus,
  including 4 non-factor-base geometric points).
- d=4,m=3 partial (q=3, n=73, all x∈F_3 valid): `rat_split_aff=44`,
  `allow_O=45`, `rat_e=59` (`candidate_geom_lower=59`), `rat_e\rat_aff=15`
  (1 boundary/factor-base +14 non-split), `rat_aff\rat_e=0`,
  `rat_proj\rat_e=0`. Fractions among `F_q`-rational `e`-incidence:
  `aff/e=44/59=0.746`, `allowO/e=45/59=0.763`. The full geometric `D(F_q)` was
  not computed for d=4 (target resultant too large); the d=3 q=5 data show
  4 non-`F_q`-`e` geometric points besides boundary, so `59` is a lower bound
  for `D(F_q)` at d=4.

**Interpretation.** Over finite fields, a generic rational point of `D(F_q)`
has a unique preimage in `Sym^m C` over `\bar F_q`, which is Frobenius-stable as
an effective divisor but need not split into `F_q`-rational points: e.g. for
m=2 the x-polynomial `Z²-e1 Z+e2` over `F_q` is a random quadratic (heuristically
splits with probability `~1/2`; non-split conjugate pairs are ~1/2), for m=3
splits completely with probability `~1/6`, for m=5 `~1/120`. With generic factor
base `|F|~q` (`B_x~q/2`), rational split signed m-sums number
`~|F|^m/m! ~ q^m/m!` while `D(F_q)` has `~q^{d-1}=q^m` points; thus a perfect
geometric `D(F_q)` membership test still accepts `~1-1/m!` non-split false
positives for m≥2. Toy q=3,5 are small and use the exceptional full factor base
`B_x=q`; their split fractions 63–80% are not asymptotic estimates, but they
confirm the phenomenon (12/59 non-split at q=5,d=3; 15/59 non-split `e` at
q=3,d=4).

---

## 6. Cost accounting and obstructions

Let `m=d-1`, `B_x≈q/2`, `|F|=2B_x≈q`, `n≈q^d`. Rational split yield per
random target is `p_split≈|F|^m/(m! q^d)≈1/(m! q)`, so for `B_x+1` relations
the relation-attempt count is

```
N_att ≈ (B_x+1)/p_split ≈ (m!/2) q²  (constants: m=2:1·q²; m=3:3 q²; m=5:60 q²)
```

(up to the usual small-factor conventions; d=6 M5-style `B_x=q` gives
`3.75 q²`). The geometric closure condition `H_x=0` holds for `~1/q` of
targets, so a perfect membership test leaves `N_geom≈N_att/q≈(m!/2)q`
accepted targets, of which only `~B_x/m!` are actually split — a constant
`m!`-factor of false positives. To use it, one must still:

1. **Construct `H_x` (preprocessing)** or an evaluation circuit. Explicit dense
   `H_x` has multidegree `δ=2^{d(d-2)}`; even at d=3 it is 484 terms; at d=4
   `δ=256` (support at least hugely larger than the 35-monomial symmetrized
   system); at d=6 `δ=2^24` per coordinate, impossible to materialize or reuse
   within budget. All construction/preprocessing must be charged once to the
   first target (`CANDIDATE_REJECTION_CHECKLIST`).
2. **Evaluate the test** on `N_att` targets at cost `C_test` per target. A
   fixed-degree polynomial has `q`-independent cost in principle, but the
   constant is the resultant/degree-δ blow-up; for d=3 it is hundreds of terms,
   for d=4/d=6 enormous (even sparse resultant circuits do not beat solving
   the original small system unless a very compact arithmetic circuit exists).
3. **Filter rational splitting / solve accepted targets**: `N_geom` targets need
   `e∈F_q^m` and a degree-`m` polynomial splitting test/factorization (cheap
   per accepted target, but `N_geom` is still `~q`, not `q^{o(1)}`; and for the
   `~(1-1/m!)` non-split accepted targets extra work is wasted). If `e` is only
   known over `\bar F_q`, one must recover/solve it; `H_x=0` alone gives no
   `e`-witness. In the partial d=4 toy, `rat_e` needed 27 evaluations per target
   for q=3; generally solving the symmetrized system remains the bottleneck.
4. **Linear algebra / final solve**: relation matrix `B_x≈q`, sparse Wiedemann
   `O(q²)` time and `O(q)` memory; unchanged by geometry. Target column/Q
   solved in same system. Curve search/field representation costs as in prior
   notes (toy log tables `O(q^d)` memory, non-scalable; polynomial basis would
   be needed).

Total budget (per instance, all terms must be included):

```
T_total ≈ T_curve_search + T_field_setup + T_H_construct
        + N_att (C_test + C_eval)
        + N_geom (C_solve + C_split)
        + T_LA + T_verify.
```

With `N_att≈(m!/2)q²` and `N_geom≈(m!/2)q`, even if `C_test=O(1)` the solve
term is `O(q C_solve)`, i.e. a `q` saving over generic per-attempt solving
**only if** `C_solve` is the generic elimination cost and `H_x` is genuinely
cheaper to evaluate than solving and constructible; but the cost `T_H` and
`C_test` grow with degree δ (`2^24` at d=6), and the `m!` false-positive factor
must be paid. For the formal d=6 reduced-arity plain target `q^{2+o(1)}`, the
generic symmetrized system already has a (huge constant) fixed-degree solver;
`H_x` replaces it by a degree-`2^24` equation, which is strictly worse than the
degree-16 system's 230,300-column Macaulay estimate. For d=3 `q²=n^{2/3}` is
worse than BSGS `n^{1/2}`; for d=4 `q²=n^{1/2}` ties BSGS; d=6 `q²=n^{1/3}`
is conditional on an unbuilt `q^{o(1)}` solver and double-LP can do better in
balanced arity. All toy implementations (solver/BSGS) are far from competitive
at q=3,5.

---

## 7. Standard vs original content

**Standard/literature ingredients:** Gaudry–Diem extension-field index calculus
with factor base `x∈F_q`; Weil restriction `Res_{F_{q^d}/F_q}E`; factor-base
curve as fiber product of elliptic double covers; symmetric products and Abel
maps; Semaev summation polynomials and Joux–Vitse symmetrization in elementary
symmetric variables; multivariate resultants/Chow forms; Néron–Severi/Picard
class and product principal polarization; arithmetic genus/conductor and
Weil/Lang–Weil point count intuition; generic F4/resultant/Macaulay size
estimates; BSGS baseline.

**Original to this report/toy only:**
- explicit d=3 intrinsic resultant `H_x` degree/multidegree/support computation
  (`(8,8,8)`, total 15, 484 terms) via Dixon, its normalization incidence
  `V` (`χ=20` vs `χ(H)=344`), and divisor class `16Θ`;
- general class/degree formulas `δ=2^{d(d-2)}`, `[D]=2^{d(d-2)+1}Θ`, χ
  comparison `χ(O_D)` vs `χ(Sym^{d-1}C)`;
- exact enumeration on q=3,5,d=3 of geometric image points vs rational split
  preimages and rational-`e` incidence (including 12/59 non-split at q=5);
- d=4,q=3 partial enumeration of split triples vs `F_q`-rational `e`-incidence
  (59/73 points, 44/59 split) using exact symmetrized `S_4` evaluation;
- cost/false-positive analysis showing geometric membership is not rational
  splitting and `δ=2^24` at d=6.

No new asymptotic algorithm, fast solver, or practical rejection certificate is
claimed. No prime-field transfer is claimed.

---

## 8. What would refute this negative conclusion

Any of the following would change the verdict:

1. A **compact arithmetic circuit** for `H_x` (or a factor of unexpectedly small
   degree) at d=3/4/6 with measurable evaluation cost at most `q^{o(1)}` and
   small constant, constructible in preprocessing `q^a` charged once, and a
   **rational-splitting filter** on accepted targets costing at most `q^{o(1)}`
   (or `q^c` with `c<1` such that total beats BSGS / reaches `q^{2+o(1)}` at
   d=6 without the full `σ`-resultant blow-up).
2. An explicit **factorization or lower-degree component** of `D` for generic
   or special curves contradicting `δ=2^{d(d-2)}` / `[D]=2δΘ`, or showing the
   intrinsic equation is smaller than the symmetrized Semaev system at d=4/6.
3. Measurements at larger `q` (e.g. d=3 q=7,11,17, d=4 q=5,7) showing the
   fraction of rational split preimages among `D(F_q)` tends to `1` rather than
   the heuristic `1/m!`, or a cheap way to test splitting/solve `e` without
   enumeration and without the `m!` false-positive cost.
4. A proof/construction that the high arithmetic-genus/conductor difference
   (4030 at d=3; `-512^4` at d=4) does not cause the expected evaluation cost,
   e.g. a theta-function/divisor formula giving low-degree local equations for
   `D` near rational points.

Conversely, the measured growth of degree/support/χ-difference, the exact
non-split fractions at q=3,5, and the cost accounting above support the
conclusion that the intrinsic image geometry is **same/higher degree** than
symmetrized elimination, not a cheaper rejection or solving mechanism.

---

## 9. Scope boundary

Everything here is **family-specific to `E(F_{q^d})` with a proper subfield
`F_q` and factor base `x∈F_q`**, generic `A,B` outside proper subfields, and
prime order `n≈q^d`. It does **not** apply to a generic prime-field curve
`E(F_p)`, which has no proper subfield and no Frobenius-stable `x∈F_q` factor
base. No practical `O(n^{1/3})` algorithm is claimed: d=3/4 plain exponents are
`n^{2/3}`/`n^{1/2}`, d=6 `q²=n^{1/3}` is only conditional on an unbuilt
`q^{o(1)}` per-attempt solver and is beaten by BSGS at implemented toy sizes.

## Audit note (`EXTFIELD_IMAGE_HYPERSURFACE_AUDIT.md`)

Main quantitative results/negative verdict verify; rerun21.36s deterministic;
genus13/37/241,x-deg2^d,branch3d+1,coprimality; delta=2^{d(d-2)}, class
2^{d(d-2)+1}Theta, birational degree1; chi(O_D)=4096,-512^4,-2^150;
chi(O_Sym^mC)=66,-7140,-binom(240,5); d3 Hx(8,8,8) degree15 484 terms; d4 S4
118 terms validation189/189; counts/frequencies/1/m! heuristic; m!q^2 scaling/
no exponent gain/no q^{o(1)}/no prime-field claim. Corrections:
1. Sym^m(C) not normalization of D: map contracts positive-dimensional curve
   over O and is not finite; 4030/-6.87e10/-2^150 valid chi differences vs
   Sym^m(C) not normalization differences; true normalization differs by
   positive local geometric genus p_g. Delta_- = C/(+-), not C.
2. Diagonal image 2C generically smooth, not singular: rank d(Sym^2C->A)=2 at
   generic diagonal; rank-drop/contracted curve is anti-diagonal {P,-P} over O.
3. §6 typo: accepted geometric targets ~B_x split targets, not ~B_x/m!.
4. H_x dense/support cost not proved LB on arbitrary arithmetic circuits; some
   printed invariants chi(V)=20,chi(H)=344,ordered powers hard-coded/analytic
   not script-verified.
