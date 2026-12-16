# Independent adversarial audit: `CORRESPONDENCE_DIVISORS_OPTION.md` / Idea 9

**Audited files:** `CORRESPONDENCE_DIVISORS_OPTION.md`, `correspondence_divisors_toy.py`,
`correspondence_divisors_output.txt`, `RESEARCH_LOG.md` Sec. 242.
**Reproduction from `workspace`:** `python correspondence_divisors_toy.py`
(Python 3.13.14). Only this audit file was created; no existing file was modified.

## 0. Bottom line

The **negative/stop verdict for Idea 9 stands**: no low-degree divisor/correspondence
data through `(G,Q)` yields a `k`-constraint; the only `k`-bearing objects require
`Theta(m^2)` graph/class data (worst case `Theta(n^2)`) or `Theta(n)` orbit enumeration;
no `O(n^(1/3))`, sub-rho, or ECDLP claim is made anywhere in scope.

However, the note contains **one substantive false theorem**, replicated in the
script output and RESEARCH_LOG Sec. 242, plus several secondary math/wording errors:

1. **False containment bound/theorem** (Sec. 0.6, 2.4, output Sec. 5, log Sec. 242):
   it is **not** true that every effective product-type `D ~ aF1+bF2` containing
   `Gamma_m` has `a >= 2 m^2` and `b >= 2`, nor that `(2m^2,2)` is the unique
   minimum class, nor that containment fails for `m > sqrt(a/2)`. Counterexamples
   are explicit and machine-confirmed below. Only the **minimum-`h^0`** statement
   `h^0 = ab >= 4m^2`, with equality uniquely at `(a,b)=(2m^2,2)` and
   `D=Gamma_m union Gamma_{-m}`, survives.
2. **`NS(E x E)` rank over `Fbar_p` is misstated** (Sec. 1.1): all five fixtures
   are ordinary, hence already CM over `Fbar_p` (`End_{Fbar_p}(E)` rank 2), so
   `NS(E x E)_{Fbar_p}` has rank **4**, not 3. `W` is a rank-3 sublattice; the
   omitted CM/effective classes matter for the containment proof.
3. **`x([m]P)` degree misstated:** as a map `E -> P^1` it has degree `2m^2`
   (the induced Lattes map on the `x`-line `P^1 -> P^1` has degree `m^2`).
   The `Theta(m^2)` data-size conclusion is unaffected.
4. **Hecke aside errors:** the modular-curve Hecke correspondence does not live in
   `E x E` and cannot be assigned class `(l+1)(F1+F2)` in `W` (on a modular curve
   `C x C` of genus `g>1`, `Delta^2 = 2-2g != 0`); `(l+1,l+1)` is the bidegree for
   prime `l`, while `l=1` is the identity (bidegree `(1,1)`) and composite
   `l=10,100` have degree `sigma_1(l)`, not `l+1`. The `k`-blind conclusion is
   unaffected.

## 1. Verified items

### 1.1 Intersection theory and graph class
- Gram matrix on `(F1,F2,Delta)` is `[[0,1,1],[1,0,1],[1,1,0]]`, `det=2`,
  signature `(1,2)`, `K_S=0`; intersection normalization and pairings
  `Gamma_m.F1=1`, `.F2=m^2`, `.Delta=(m-1)^2` are correct.
- Solving `b+c=1, a+c=m^2, a+b=(m-1)^2` gives
  `[Gamma_m]=m(m-1)F1+(1-m)F2+m Delta`, and algebraically
  `Gamma_m.Gamma_l=(m-l)^2`, `Gamma_m^2=0`, `p_a=1`. Independent exact check
  over `m,l in [-12,12]` passes; toy check over `[-8,8]` passes (`PASS=True`).
- Product polarization `L=3F1+3F2` gives `L.Gamma_m=3(1+m^2)`; `psi_m` pole degree
  `m^2-1`; `F1/F2` coefficient degrees: `a=m(m-1)` quadratic, `b=1-m` linear
  (not only `Delta` is linear, minor wording slip).
- Lifts: all `m+tn` share the same `E(F_p)` graph points; classes and geometric
  intersection numbers depend on the lift; balanced lift minimizes `m^2`.
  Balanced table values (`m_bal`, classes, `deg_L`, `max_k deg_L`) verified.
- Frobenius graph W-projection `((2p-t)/2, 1-t/2, t/2)` is correct and half-integral
  for odd `t`; `Gamma_pi` data are k-independent. Correction: this "extra" rank-1
  orthogonal NS direction already exists over `Fbar_p` for ordinary `E`; rank 4 over
  `F_p` is correct, but not a contrast with rank 3 over `Fbar_p`.

### 1.2 Low-degree linear systems, fibers, rational/zeta data
- `h^0(O(aO) x O(bO))=ab` for `a,b>=1`; `C.F1=b`, `C.F2=a`; `(a,b)` labels are
  coefficients of `F1,F2`, projection bidegree `(b,a)`.
- At any `(G,Q_k)` with `G,Q_k != O`, the evaluation tensor row is nonzero with exact
  rank **1** on every fixture for every `k=1..n-1` and every tested
  `(1,1),(1,2),(2,1),(2,2),(2,3),(3,2),(3,3),(4,4)`. This is label-blind
  theoretically: the constant section `1` lies in every `L(aO)` (`a>=1`) and is
  nonzero at any non-origin point, so the row is nonzero regardless of `k`.
  For `ab>=2`, kernel dimension `ab-1`, projective dimension `ab-2`, number of
  curves through the point `(p^{ab-1}-1)/(p-1)`, and all `n` targets fit. `(1,1)`
  has `h^0=1`, unique divisor `F1+F2`, passing through `(G,Q)` iff `Q=O` (`k=0`).
  The `k=0` fit for `ab>=2` is via the product divisor `aF1+bF2` (containing
  `(G,O)`), not by evaluating sections at `O`; wording is consistent if read so.
- All numerical `#curves` table entries (including the 16/29-digit `(4,4)` entries)
  re-derived exactly and match the output.
- Fiber theorem: restricting `|aF1+bF2|` to `{G} x E` gives `|bO|`. For `C` not
  containing `{G} x E`: `b=1` forces `Q=O`; `b=2` forces `Q+(-Q)` and target
  scalars `{k,n-k}`; `b>=3` leaves residual in `|bO-Q|` of projective dimension
  `b-2`, and at most `b` rational fiber points. Toy rows `x2-xQ` (`b=2`, labels
  `{k,n-k}`) and `y2-yQ` (`b=3`, 1/2/3 distinct rational points; E23_31 double
  root with total degree 3) match the table. Label-aware label lists explicitly
  and correctly flagged as circular diagnostics.
- `C={x2=xQ}` class `2F1+2F2`: rational support count `3` for all `k!=0`, `1` for
  `k=0`; geometric `C.Gamma_m=2+2m^2` gives `34,34,34,2740,10660`; verified.
- Rational intersections of distinct graphs over `F_p` are exactly `{(O,O)}`;
  `F2` count `1` (`k!=0`) / `n` (`k=0`); `Delta` count `n` iff `k=1`, else `1`.
  All 78/55/465 tiny pairs and sampled big-fixture checks have 0 violations.
  `Gamma_m ~= E` via `pr1`; zeta formulas and direct `F_{p^2}` counts
  `143,275,527` (p<=23) match; `F_{p^3}` formulas match; `T101/T211` direct `Fp2`
  correctly skipped.
- Hecke/fixed-isogeny `k`-independence: fixed public isogeny/Frobenius/CM graphs
  have classes and rational graphs independent of secret `k` (on `E(F_p)`,
  `pi=id`, so even a CM endomorphism `a+b pi` acts as the known scalar `a+b mod n`);
  no hidden scalar signal. The class `(l+1)(F1+F2)` computation is valid only as a
  product-type `E x E` class, not as modular `T_l` (see errors).

## 2. Main correction: the containment theorem is false as stated

Write `R = D - Gamma_m = (a_R,b_R,c_R)`. Since
`[Gamma_m]=(m(m-1),1-m,m)`, `[D]=(a,b,0)`, we have
`R=(a-m(m-1), b+m-1, -m)`. Set
```
x = a - m^2 = R.F2,    y = b - 1 = R.F1.
```
Then `R = (x+m, y+m, -m)`,
```
R^2 = 2(xy - m^2),      R.Gamma_l = x + y l^2 + 2 m l.
```
The note's proof has three defects: (i) `R.Gamma_l >= 0` for integer `l` does **not**
imply the real discriminant is `<=0`: in the note's form
`d l^2 + 2ml + (a_R-m)`, the integer polynomial `2l^2+2l >= 0` for all `l in Z`
has discriminant `4>0` (the omitted extra condition `R^2>=0` is what rules it
out); (ii) even accepting it, `m+m^2/d >= m+m^2` is backwards for
`d>=2`; (iii) it never uses `R^2>=0`, and testing only `Gamma_l in W` misses
effective CM/extra-NS classes since `NS(E x E)_{Fbar_p}` has rank 4.

**Correct statement.** If effective `D ~ aF1+bF2` contains `Gamma_m` (`m>=1`),
then `R` is effective, hence nef on the abelian surface, so
```
R.F1 = y >= 0,  R.F2 = x >= 0,  R^2 = 2(xy - m^2) >= 0
  => x,y >= 1 and (a - m^2)(b - 1) >= m^2.
```
Thus `a >= m^2+1`, `b >= 2`, and `(a-m^2)(b-1) >= m^2`. Conversely, if
`x,y` are positive integers with `xy > m^2`, then `R^2>0` and `R` lies in the
positive cone (`R.(F1+F2)=x+y>0`), so `R` is ample and
`h^0(R)=R^2/2=xy-m^2>0` (RR/Kodaira vanishing, also over `F_p` by base change);
hence an effective `D=Gamma_m+R` exists. On the boundary `xy=m^2` some classes
are effective (e.g. `(x,y)=(m^2,1)` gives `R=Gamma_{-m}`; `(m,m)` gives
`R=m Gamma_{-1}`; rank tests confirm boundary cases `(5,5),(10,10)` too).

Consequences:
- **`a >= 2m^2` is false for `m>=2`.** Effective families:
  `D = Gamma_m + m Gamma_{-1}` has class `(m^2+m, m+1, 0)` (`a<2m^2`);
  `x=1, y=m^2+1` gives ample residual and class `(m^2+1, m^2+2)` (smallest
  possible `a`, since `x>=1`). For `m=2`: classes `(5,5),(5,6),(6,3),(7,3),(8,2)`
  all contain `Gamma_2`; for `m=3`: `(10,10),(10,11),(12,4),(18,2)` contain
  `Gamma_3`.
- **`m > sqrt(a/2)` threshold is false.** Correct containment threshold is
  `m <= sqrt(a-1)` plus `b >= 1 + m^2/(a-m^2)`. Example: `(a,b)=(5,6), m=2`
  has `a=5 < 8`, and `m=2 > sqrt(2.5)`.
- **"Unique minimum class" is false coordinatewise/degree-wise:** `(m^2+m,m+1)`
  minimizes `a+b` (product-polarization degree `3(m+1)^2`); `(m^2+1,m^2+2)`
  minimizes `a`; `(2m^2,2)` minimizes `b` and `h^0`.
- **Minimum `h^0` survives:** for `x,y>=1, xy>=m^2`,
  `ab=(m^2+x)(y+1) >= 4m^2` by AM-GM, with equality iff `x=m^2, y=1`, i.e.
  uniquely `(a,b)=(2m^2,2)`, `D=Gamma_m union Gamma_{-m}`, `h^0=4m^2`, equation
  `x(Q)=x([m]P)`. So the `Theta(m^2)` lower-bound conclusion (`h^0=ab>=4m^2`,
  coefficients `>=m^2+1`) remains true even though the stated proof/bounds fail.

**Direct exact disproof from rank computations** (using the toy's own exact
evaluation matrices; rows are graph points `P!=O`; rank<h^0 implies a curve
through all rational graph points; when `D.Gamma_m < rows` Bezout forces the
curve to contain the whole curve `Gamma_m`):

| fixture | `k` | class `(a,b)` | `h^0` | rank | drop | `(x,y)` |
|---|---:|---|---:|---:|---:|---|
| E23_31 / T101 / T211 | 2 | `(5,5)` | 25 | 24 | 1 | `(1,4)` |
| T101 / T211 | 2 | `(5,6)` | 30 | 29 | 1 | `(1,5)` |
| E23_31 / T101 / T211 | 2 | `(6,3)` | 18 | 16 | 2 | `(2,2)` |
| T101 / T211 | 2 | `(7,3)` | 21 | 19 | 2 | `(3,2)` |
| E23_31 / T101 / T211 | 2 | `(8,2)` | 16 | 15 | 1 | `(4,1)` |
| T101 / T211 | 2 | `(5,4)` | 20 | 20 | 0 | `(1,3)` (`xy=3<4`) |
| T211 | 3 | `(10,10)` | 100 | 99 | 1 | `(1,9)` |
| T211 | 3 | `(10,9)` | 90 | 90 | 0 | `(1,8)` (`xy=8<9`) |
| T211 | 3 | `(10,11)` | 110 | 109 | 1 | `(1,10)` |
| T211 | 3 | `(12,4)` | 48 | 45 | 3 | `(3,3)` |
| T211 | 3 | `(18,2)` | 36 | 35 | 1 | `(9,1)` |

For `(5,5)` at `k=2`: `D.Gamma_2 = 5*1 + 5*4 = 25`, while there are 30/106/226
rational graph rows on E23_31/T101/T211 respectively, all `>25`; hence any section
vanishing on those rows contains `Gamma_2` as a curve, so `R=D-Gamma_2` is an
effective class `(3,6,-2)` (`R^2=0`), contradicting the claimed `a>=8`.
The zero drops at `(5,4)` and `(10,9)` where `xy<m^2` confirm the corrected
criterion. The drop at `(6,3)` is 2, matching `h^0(O(2Gamma_{-1}))=2`; at
`(12,4)` drop 3, matching `h^0(O(3Gamma_{-1}))=3`.

The toy's "planted Gamma_±1/2/3 rank drops in `(2,2)/(8,2)/(18,2)`" remain valid
diagnostics of containment, but **they do not prove minimality**; `(8,2)` and
`(18,2)` are not minimal classes for `Gamma_2`, `Gamma_3`. The script's printed
"containment theorem" lines (249-257) and note Sec. 2.4 must be corrected. The
qualitative barrier is unchanged: `a >= m^2+1`, `(a-m^2)(b-1)>=m^2`, and
`h^0=ab >= 4m^2 = Theta(m^2)`.

## 3. Re-run / output / implementation audit

- Direct re-run exit code 0, Python 3.13.14; output 369 lines is **byte-identical
  except the runtime line**. Observed internal runtimes `0.577, 0.584, 0.640,
  0.542, 0.815 s` (last under parallel load); wall `0.65-0.74 s` sequential,
  `~1.0 s` under concurrent load. Recorded `0.630 s` internal / `0.782 s` wall is
  reproducible within machine noise.
- Independent checks: all five fixture counts/primality/orders/targets pass; exact
  `n2` formulas and direct `F_{p^2}` counts pass; linear-system ranks all `[1]`;
  `#curves` values match; fiber tables match; fixed-`C` support counts `[3]`/`1`
  and `2+2m^2` values match; planted/random/generic rank controls match the
  output and doc tables exactly (E23_31 all `k=1..30`: drops at `±1` in
  `(2,2)/(2,3)/(3,3)/(2,4)`, and `±1,±2` in `(8,2)`, full 26; T101/T211 selected
  target controls as stated; random permutations full rank `5/5` in every tested
  class on E23_31/T101/T211).
- Implementation is sound for what it computes: exact `F_p` arithmetic/ranking,
  correct `F_{p^2}` nonsquare arithmetic, correct `pole_basis` dimensions,
  deterministic seed. Minor issues:
  - `if n < 31: continue` means rank-control section is **never run** on
    E11_13/E17_11; the note's phrase "5/5 permutations on all fixtures" is wrong
    (only E23_31, T101, T211).
  - The "2000 sampled pairs" loop draws `(k,l)` with replacement and skips
    `k==l`; actual distinct pairs checked are slightly fewer than 2000 (tiny issue,
    formula exact anyway).
  - E23_31 `(18,2)` skip is correctly handled; doc typo "(rank<=rows log)".
  - Script/output repeat the false containment text; `l=1,10,100` in the Hecke
    table are labeled as if prime Hecke degrees with bidegree `(l+1,l+1)`.
  - `nullspace_vector` unused; duplicate `if n==31` branch harmless.

## 4. Hidden label-aware assumptions, non-obvious divisor classes, scope

- **No hidden label-aware assumption in rank claims.** The evaluation rank-1
  claim holds over `F_p` for every `Q_k != O` because `1 in L(aO)` is nonzero at
  any non-origin point; the code enumerates `Q_k` via the exhaustive orbit table
  only as a diagnostic. `k=0` is handled separately by the product divisor
  `aF1+bF2`, not by an undefined evaluation at `O`. Fiber label lists are
  explicitly label-aware/circular; distinct point counts use the explicit sections
  `x=xQ`, `y=yQ` and the given point `Q`. Random-permutation controls are
  label-blind; planted controls knowingly use small `k` labels. The rank tests use
  full graph point sets and are explicitly not a solver.
- **No non-obvious divisor class gives a `k` constraint.** Checked:
  - Rank-4 NS classes: the extra component (CM/Frobenius) is fixed by `E`/`p` and
    orthogonal to `W`; for `Gamma_m in W`, `D.Gamma_m` depends only on the
    W-projection and is quadratic in `m`; coefficients still `Theta(m^2)` to
    depend on indefinite `m`.
  - General linear system `|D|` with class `(a,b,c)` (`c!=0`) or rank-4 class:
    if `h^0>=2`, incidence at a single `(G,Q)` is one generic linear condition;
    if `h^0=1`, the curve is public/fixed and can only meet the fiber
    `{G} x E` in `D.F1=b+c` points. A curve chosen from `(G,Q)` returns at most
    `b+c` target points; scalar conversion is ECDLP. Fixed public curves can only
    be tested at the known `(G,Q)`; covering all targets requires `Theta(n)` curves
    or high degree.
  - Any effective curve `D` containing `Gamma_m` (not just product-type) satisfies
    `L.D = L.Gamma_m + L.R >= 3(1+m^2) = Theta(m^2)` (equality only `D=Gamma_m`);
    for product-type the sharpened criterion `(a-m^2)(b-1)>=m^2` gives `a>=m^2+1`.
  - Low-degree Hodge index: `d1=D.F1`, `d2=D.F2`, `D^2=2(d1 d2-c^2)>=0` bounds
    `|c|<=sqrt(d1 d2)`, so small bidegree cannot hide a large `c`/Delta coefficient;
    intersection with `Gamma_m` is `d1 m^2 - 2cm + d2`.
  - Hecke/CM graphs are public and `k`-independent; CM endomorphism graphs act as
    known scalars `a+b mod n` on `E(F_p)` (since `pi=id` rationally), so testing
    membership of `Q` only tests a known candidate scalar.
- **Scope:** disclaimers against `O(n^(1/3))`, sub-rho, and practical ECDLP appear
  consistently; diagnostics use exhaustive `Theta(n)` orbit/graph tables and say
  so. No overclaim of an attack or speedup. The `Theta(m^2)`/`Theta(n^2)` data
  barrier is intrinsic and survives the correction.

## 5. Verdict

**Stop/negative verdict on Idea 9: STANDS** after correcting the containment
constants/proof, NS rank over `Fbar_p`, `x([m]P)` degree, and Hecke wording. The
existence of effective product-type curves containing `Gamma_m` with `a` as small
as `m^2+1` (rather than `2m^2`) does not change the `Theta(m^2)` barrier or create
a low-degree `k`-extraction; the single-point linear systems, fibers, rational
intersections, zeta counts, and public Hecke/CM graph data remain `k`-blind.
RESEARCH_LOG Sec. 242 should be annotated with the corrected containment bound
and the NS/degree/Hecke corrections.

**Audit file:** `CORRESPONDENCE_DIVISORS_AUDIT.md`
