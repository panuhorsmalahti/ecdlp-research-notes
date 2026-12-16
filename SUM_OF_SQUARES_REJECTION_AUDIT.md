# Adversarial audit: `SUM_OF_SQUARES_REJECTION_OPTION.md`

Audited files: `SUM_OF_SQUARES_REJECTION_OPTION.md`,
`sum_of_squares_rejection_toy.py`, `sum_of_squares_rejection_output.txt`
(output is UTF-8 with BOM; read with `utf-8-sig`). No existing file was modified;
this is the only new file.

Re-ran `python sum_of_squares_rejection_toy.py` three times: exit 0, script
`total_runtime_s = 1.77, 1.68, 1.70` (original output `1.80`); wall time
`4.1-6.5 s` including Python/SymPy startup. After replacing only the timing
fields, all 45 output lines match the original output exactly.

## Bottom line

The negative option verdict is sound at its actual mixed proved/heuristic
level. The central algebra and accounting are correct: the exact minimal
NS/PC degree theorem, PC-degree = NS-degree, the finite-field SOS collapse
for every odd `p` (including `p=3`), the real-semantics mismatch and dense
moment order, the m=5/m=6 budget arithmetic, and the toy results all check out.
No `O(n^{1/3})` algorithm is claimed, and the fixed-`S` prime-field scope is
stated clearly.

There are, however, several **concrete mathematical errors and overclaims**
that should be fixed before the note is cited as written:

1. the character-sum identity for the grid zero count is missing `+B^m` (or a
   minus sign convention over all of `F_p^m`), so the displayed formula is false
   on `S^m`;
2. the low-degree dual/pseudo-functional definition omits the `g_S`-multiple
   constraints once `d >= B`, making the stated `d >= D_min` claim false as
   written;
3. "reduction of `F_T` modulo `I_S` already costs a dense `B^m` normal form" is
   false for the stated `F_T`: `F_T` already has constant per-variable degree
   `2^{m-1}`, so for cryptographic `B` it is already reduced and has
   `O_m(1)` terms; `U_T`, not `F_T`, is the dense normal form;
4. "no known algorithm gives sub-`B^m` unit/refutation computation" contradicts
   the note's own `O~(B^{m-1})` elimination and `B^3` MITM alternatives (both
   are sub-`B^m`, though still far above budget);
5. "the exact [finite-domain] certificate is again the unique reciprocal" is
   true for the pure equality-ideal/NS multiplier, but not for a general
   pointwise SOS/Positivstellensatz certificate;
6. the blanket claim that coordinate truncations are "already `>= B^3`" is
   wrong at `d=1,2`;
7. `C(d+m,m)` is the moment-matrix order/dimension, not its number of entries;
   `I_S` is not in shape position for `m>=2`; and "integrality costs degree
   `~p`" is an unsupported shorthand.

These are repairable precision errors. None supplies a cheap rejection
certificate or reverses the negative conclusion; the proved lower bound is
still only degree `Theta_m(B)`, and the obstruction is dense/standard-basis
size plus missing sparse/succinct constructions.

## Verified correct

1. **Grid algebra, unit equivalence, and minimal degree.** `A_S` has dimension
   `B^m`; `I_S` is radical; `F_T` is a unit iff it has no zero on `S^m`.
   For unreachable targets, `D_min(T)=Delta_T+deg(U_T)` and
   `max(B,Delta_T) <= D_min <= Delta_T+m(B-1)` are proved correctly. The proof
   that `deg U_T <= deg A_T`, the product-degree identity
   `deg(A_T F_T)=deg A_T+Delta_T`, and the converse taking `A_T=U_T` and
   dividing `U_T F_T-1` by the monic `g_S(x_i)` are valid. At `D_min=Theta_m(B)`,
   `C(D_min+m,m)=Theta_m(B^m)`. (The `Theta_m(B)` statement actually holds for
   every unreachable target, not just generic ones, for fixed `m`.)

2. **PC degree equality.** With the stated PC rules
   `(f,g)->f+g`, `f->x_j f`, every degree-`<=D` PC derivation yields an NS
   identity of degree `<=D`, and every NS identity of degree `<=D` yields a
   PC derivation with all lines of degree `<=D` (scalar coefficients only
   change derivation length, not degree). Thus `deg_PC(T)=D_min(T)` for
   unreachable targets and `infty` for reachable targets. The explicit PC
   refutation has degree `<=Delta_T+m(B-1)`; therefore no universal PC degree
   lower bound above that explicit bound can hold for this system, and known
   random-CNF/Boolean/many-variable lower bounds do not transfer. The
   `B^{O(m)}` PC-size upper bound from the explicit dense inverse is also
   correct (even the naive `O_m(B^{m+1})` monomial-occurrence estimate is a
   valid loose bound).

3. **Finite-field SOS identity for all odd `p`.** For every odd prime `p`, the
   sets `{x^2}` and `{-1-y^2}` each have `(p+1)/2` elements, so there exist
   `c,d in F_p` with `c^2+d^2=-1`. With `s=(f+1)/2` and `t=(f-1)/2`,
   `s^2-t^2=f`, hence
   `f = s^2+(c t)^2+(d t)^2` for every polynomial `f in F_p[x_1,...,x_m]`.
   This is a polynomial identity, not merely a scalar check. It holds at
   `p=3` (`c=d=1`, `1^2+1^2=2=-1`); checked computationally for
   `p=3,5,7,11,13,17,19,23,101` on all scalars. Thus `-1` is a degree-0 sum of
   two constant squares, and the standard SOS/Positivstellensatz cone contains
   `-1` for every system, including satisfiable ones. (`p=2` is outside the
   stated "odd p" claim; there `-1=1^2` also collapses the cone trivially.)

4. **CP-rank paragraph is correctly labeled heuristic.** A sparse ambient
   multiplier `A` with `s` monomials gives the stated restricted CP/power
   decomposition of the reciprocal tensor on the grid. The generic-tensor
   dimension count gives `s=Theta(B^{m-1})` at order level (including
   coefficient/scaling parameters gives `s ~ B^m/(m(B-1)+1)`), and the
   overcomplete finite-field power-dictionary count is consistent with
   `s(m+1) >= B^m`, i.e. `~B^m/(m+1)`. Both are heuristic for generic
   functions/states, not proved for the structured Semaev reciprocal family;
   the note says this explicitly.

5. **Real SOS/Lasserre qualitative and moment-order claims.** The reduced-
   coefficient/lift mismatch, the feasibility of omitting integrality of `k`,
   and the fact that a degree-bounded real certificate below degree `B` cannot
   use a `g_S` generator are correct. A real Positivstellensatz certificate
   using `g_S` has some term of degree at least `B` (up to the standard `2d`
   half-degree convention), and at order `d=Theta(B)` the monomial basis has
   size `C(d+m,m)=Theta_m(B^m)`, so dense SDP memory/work is far above the
   budgets. Also the character-sum/CN/Chevalley-Warning comments are
   qualitatively right: degree `Delta_T>m` violates the Chevalley-Warning
   hypothesis, and `F_T` has constant total degree while `U_T` has degree
   `Theta(B)`.

6. **Budgets and scope.** At `B=n^{1/6}` (`n=B^6`), `m=5` gives
   `p_succ=Theta(B^{-1})`, `N_succ=Theta(B)`, `N_unsucc=Theta(B^2)`, so
   `T=B^{2+o(1)}+B^2 C_rej+B C_rec` forces `C_rej<=B^{o(1)}` and
   `C_rec<=B^{1+o(1)}`. For `m=6`, `p_succ=Theta(1)` gives `Theta(B)` successes
   and failures, forcing `C_rej,C_rec<=B^{1+o(1)}`. The dense `B^m` costs do
   not fit either budget; a hypothetical `O(B)`-size certificate fits only
   `m=6` rejection and gives no recovery witness. The fixed-`S`, prime-field,
   prime-order, cofactor-1, fixed-`m`, generic-curve scope is explicit and
   large-prime/partial-relation/special-family exceptions are scoped out.
   Searching the note finds `n^{1/3}` only in the budget calculation and the
   emphatic disclaimer; no `O(n^{1/3})` algorithm is claimed.

7. **Toy result.** Independently rerun; `T101` has `p=101`, `n=107` (point
   count confirmed), and all five `m=2/3`, `B=2..4` cases reproduce all table
   values (reachable/unreachable counts, witness zero counts, `degU`, `D_min`,
   supports, NS totals, assembled terms, Macaulay columns, moment dimensions,
   and direct linear checks). Runtime printed by the script is genuinely about
   `1.7-1.8 s` (wall time is larger only because of interpreter/SymPy import).
   Labels are honest: tiny brute force, no `m=5/6`, no DLP/LA, no SDP run.
   Minor wording: the docstring's "cross-checked against signed sums ... only
   implicitly through the same polynomial fixture" is not an actual signed-sum
   check inside this toy; it simply reuses the fixture/evaluator from
   `inconsistency_certs_toy.py`. Section 5 does not rely on that phrase.

## Errors / corrections / overclaims

### 1. Character-sum formula on `S^m` is wrong (mathematical error)

Section 3 item 3 displays
`N_T = -sum_{s in S^m} F_T(s)^{p-1} mod p`. On the factor-base grid,
`sum_{S^m} F_T(s)^{p-1}` counts *nonzero* grid values modulo `p`, so

```
N_T = #{s in S^m : F_T(s)=0}  ≡  B^m - sum_{s in S^m} F_T(s)^{p-1}  (mod p).
```

The displayed `-sum` formula is true only when summing over all of `F_p^m`,
where `p^m ≡ 0 mod p`. Counterexample: `p=101, B=2, m=2, S={0,1}`,
`F(s)=s_1`: `N_T=2`, `sum F^{p-1}=2`, `-sum=99`, while `B^m-sum=4-2=2`.

Also in the next sentence, "tensor/norm/resultant contraction costs at least
`O~(B^{m-1})`" is malformed: `O~` is an upper bound, and known product-tree/
resultant contraction is an `O~(B^{m-1})` upper bound, not a proved lower
bound (a direct grid power sum is `Theta(B^m)`). Say "known contraction methods
cost `O~(B^{m-1})`; no faster sub-`B^{m-1}` method is known", not "at least
`O~(...)`".

### 2. Pseudo-functional definition omits `g_S`-multiple conditions (mathematical error)

Section 3 item 1 defines `L` only by `L(1)=1` and `L(q F_T)=0` for
`deg(q F_T)<=d`, noting that no `g_S` multiples occur below `B`. For `d>=B`
the dual of the Macaulay/PC space must also impose

```
L(x^alpha F_T)=0    for |alpha| + Delta_T <= d,
L(x^beta g_S(x_i))=0 for |beta| + B <= d,  i=1,...,m.
```

Without the second family, the claim "At `d>=D_min` unreachable targets have
no such functional" is false as literally stated. Concrete check:
`p=5, m=1, S={0,1}, F(x)=x+1`, `D_min=2`. The equations
`L(1)=1, L(F)=0, L(xF)=0` are consistent; adding `L(x^2-x)=0` makes them
inconsistent. With the corrected dual, existence is equivalent to
`1` not lying in the degree-`d` Macaulay row space: it exists for both
reachable and unreachable targets when `d<D_min`; for `d>=D_min` it exists iff
the target is reachable (evaluation at a grid zero), and not for unreachable
targets (apply `L` to the NS identity). The separate no-unit-certificate
statement below `max(B,Delta_T)` remains correct.

### 3. "Reduction of `F_T` modulo `I_S` costs a dense `B^m` normal form" is false (mathematical error)

Section 2.6 says reduction of `F_T` modulo `I_S` already costs a dense
`B^m`-coefficient normal form if materialized. But `F_T` has per-variable
degree `d_m=2^{m-1}`, a constant for fixed `m`; once `B>d_m` (already true for
cryptographic `B` and `m=5/6`), `F_T` is *already reduced* modulo each monic
`g_S(x_i)` and has only `O_m(1)` monomials. Its evaluation table on `S^m` has
`B^m` values, and the inverse `U_T`, dense products `A F_T`, and the
degree-`Theta(B)` Macaulay matrix are the dense objects. Replace this sentence
accordingly. (The toy has small `B<=4`, where `d_3=4` can exceed `B`, so this
does not show up there.)

### 4. "No known sub-`B^m` algorithm" contradicts the note's own baselines (overclaim / internal inconsistency)

The verdict says "no known lower bound or algorithm gives sub-`B^m`
unit/refutation computation" (lines 48-50), and the table says "no sub-`B^m`
known" (line 359). But the note itself records elimination/resultant
`O~(B^{m-1})` and MITM `B^3` in Sections 1 and 2.6 (and line 354). For
`m=5,6`, `B^{m-1}` and `B^3` are both strictly sub-`B^m`; elimination (or
solving for the last variable over `m-1` grid coordinates) decides the unit
test without materializing `U_T`. The correct statement is: dense
Macaulay/F4/Buchberger at degree `Theta(B)` has `Theta(B^m)` columns/space;
known alternative algorithms cost `O~(B^{m-1})` or `B^3`, which are still
far above the `B^{o(1)}`/`B^{1+o(1)}` budgets; no known algorithm reaches the
budget. Likewise keep all `Omega(B^m)`/`Omega(B^{m-1})` language explicitly
conditioned on dense/explicit or black-box models, as the earlier
inconsistency audit also warned.

### 5. Finite-domain SOS "exact certificate = unique reciprocal" overclaim

The verdict and Section 2.4 say the exact finite-domain certificate is "again
the unique reciprocal `1/F_T`" and that exactness happens only at a level
rich enough to represent `1/F_T`. For the **pure equality-ideal/NS multiplier**
`1=A F_T` in the pointwise algebra, this is true: `A` must equal `1/F_T` at
every grid point, and in the standard coefficient/domain subspace that requires
the full dense value vector. It is **not** true for a general pointwise
SOS/Positivstellensatz certificate using nonnegativity. For example, on
`S={0,1,2,3,4}`, `F(x)=(x-2)^2+1` is nowhere zero, so `F=0` is infeasible;
`-1=(x-2)^2-F(x)` is a degree-2 real SOS/equality certificate (square minus
`F`), while the reciprocal function `1/F` has interpolation values
`1/5,1/2,1,1/2,1/5` and degree-4 polynomial interpolant
`1 - (3/5)(x-2)^2 + (1/10)(x-2)^4`. Thus positivity can certify without
representing the reciprocal. In the coordinate basis, `F_T` itself has
coordinate degree `m` (its top all-coordinate component is nonzero), so a
level `d<m` does not even contain the constraint `F_T`; "only at a level that
contains the reciprocal" is not a valid independent lower-bound argument.
The cost verdict survives because a generic full-level moment/function algebra
has dimension `B^m`, lower levels do not supply exact rejection certificates,
and pseudoexpectations are not sound rejection witnesses. State only the
NS-multiplier uniqueness fact, not a universal "unique SOS certificate" claim.

Related correction: coordinate truncations do not all have size `>=B^3`.
For fixed `d<m`, `dim V_d = sum_{k=0}^d C(m,k)(B-1)^k = Theta_m(B^d)`, so:

* `d=1`: `Theta(B)` (`1+m(B-1)`), not `>=B^3`;
* `d=2`: `Theta(B^2)`;
* `d=3`: `Theta(B^3)` (and `d>=3` is `>=Theta(B^3)`).

For `m=5`, `d=1` already exceeds `B^{o(1)}`; for `m=6`, `d=1` is formally
within `B^{1+o(1)}` (so the blanket "already `>=B^3`" is wrong there), while
`d=2` exceeds both budgets. The note's safer statement that no exact
sub-`B^m` level is known still stands.

### 6. Smaller technical / terminology corrections

* **Shape position (terminology error).** `{g_S(x_1),...,g_S(x_m)}` is indeed
  the monic reduced Gröbner basis (for any degree-compatible monomial order),
  with box standard monomials `x_i^{e_i}`, `0<=e_i<B`, dimension `B^m`. It is
  **not** a shape-position ideal for `m>=2`; shape position normally means
  standard monomials `1,x,...,x^{D-1}` / a lex basis
  `{g(x_m), x_i-h_i(x_m)}`. Use "reduced box/grid Gröbner basis".
* **Moment-matrix "entries" (imprecision).** `C(d+m,m)` is the number of
  monomials/basis elements, i.e. the matrix order (rows and columns), not the
  number of entries. A dense moment matrix has `Theta(C(d+m,m)^2)=Theta(B^{2m})`
  entries; dense SDP memory/work is at least that, not merely `Theta(B^m)`.
  The qualitative "far above budget" conclusion is unchanged, but the verdict's
  "has `C(d+m,m)=Theta(B^m)` entries" should say "dimension/order".
* **Real integrality "degree `~p`" (unproved shorthand).** The product over
  all admissible integer values of `k` has degree equal to the number of
  those values. With the raw lift using canonical coefficient representatives,
  the range of `k=F_T(x)/p` can be `p^{Theta(Delta_T)}` (or depend on
  coefficient bounds), not universally `~p`; `sin(pi k)` is not a polynomial
  or SOS constraint. Replace with "degree proportional to the number of
  admissible `k` values (at least `p` in a bounded-`k` model; larger for raw
  lifts), or `O(log p)`-bit arithmetic encodings".
* **Conventions.** "Levels `<B` cannot impose the grid constraint" and
  "`2d>=B`" depend on whether the level parameter is total degree `D` or SOS
  half-degree `d` (the constraint appears at `D>=B`, equivalently `2d>=B` in
  the usual half-degree convention). This is only a constant-factor convention;
  all `Theta(B)` conclusions are unaffected.
* **Unproved clauses to label heuristic.** "Degree-`O(1)` real SOS certificates
  ... do not exist uniformly for arbitrary unreachable Semaev targets"
  (line 226-228) is not proved here; state "no uniform low-degree real
  certificate is known/guaranteed". Likewise the "dense support" assertion for
  `U_T` in the Alon-Füredi paragraph is observed in the toy/standard generic
  heuristic, not a theorem for all targets (total degree `Theta_m(B)` is proved
  from `max(B,Delta_T)<=D_min<=Delta_T+m(B-1)`).
* **Real certificate degree lower bound.** The statement that any real PS
  certificate using `g_S` needs degree at least `B` is correct for term
  degree `D`; for SOS half-degree conventions where multipliers have degree
  `<=2d` and products `sigma_i g_S` have degree up to `2d+B`, phrase it as
  "some certificate term has degree `>=B`", not as a fixed `2d>=B` lower bound
  without stating the convention.

## Proved vs heuristic / empirical

| Item | Status |
|---|---|
| `A_S` structure, unit equivalence, `D_min=Delta_T+deg U_T`, bounds `max(B,Delta)<=D_min<=Delta+m(B-1)` | Proved |
| PC degree = NS degree; PC refutation degree `Theta_m(B)` for unreachable, `infty` for reachable; no unit cert below `max(B,Delta)` | Proved (for the stated PC rules) |
| Finite-field SOS `-1=c^2+d^2` and 3-square identity for all odd `p` (including `p=3`); vacuity of the square cone | Proved |
| Real-lift semantics failure; `g_S` term degree `>=B`; moment order `C(d+m,m)=Theta(B^m)` (matrix entries `Theta(B^{2m})`) | Proved / standard model statement |
| Coordinate truncation dimensions `Theta(B^d)` for fixed `d<m`; full algebra `B^m` | Proved (with the `d=1,2` correction) |
| `{g_S(x_i)}` reduced Gröbner basis, box standard monomials, quotient dimension `B^m` | Proved (not shape position for `m>=2`) |
| Budget implications `m=5: C_rej<=B^{o(1)}, C_rec<=B^{1+o(1)}`; `m=6: both <=B^{1+o(1)}` | Proved algebraically under occupancy accounting |
| Occupancy `p_succ=min(1,c_m B^m/n)`, typical `s_T=O(1)`, generic full support/maximal `deg U_T` at `m=5/6` | Heuristic/standard; full support only tiny-grid empirical |
| Generic CP-rank `Theta(B^{m-1})` and power-dictionary `~B^m/(m+1)` thresholds | Dimension/counting heuristics; not proved for structured Semaev family |
| No low-degree approximate/PSD rejection; no known budget-level sparse/succinct NS/PC certificate; known dense algorithms miss budgets | Known-method / obstruction statement, not universal impossibility |
| Exact finite-domain SOS certificate must be reciprocal `1/F_T` | True only for NS/equality multiplier; false as a general pointwise SOS statement |
| Character-sum formula and low-degree dual as displayed | **False as written; corrections above** |
| "No known sub-`B^m` algorithm" | **False as written; elimination `O~(B^{m-1})` and MITM `B^3` are sub-`B^m`** |
| Toy results (`p=101`, `m=2,3`, `B<=4`, five cases, 505 target checks) | Verified by rerun; output identical apart from timing |

## Summary

The note's central negative conclusion is justified: for fixed-`S` bounded
Semaev decomposition over a prime field, NS/PC degree is only `Theta_m(B)` and
is capped by the explicit `Delta_T+m(B-1)` refutation, while the canonical
inverse and degree-`Theta(B)` Macaulay/moment spaces are dense `Theta(B^m)`
objects; finite-field SOS collapses; real SOS/Lasserre solves the wrong
semantics or pays degree `>=B` and a `Theta(B^m)`-order moment matrix; sparse
ambient certificates and sub-`B^m`/budget-level refinements remain open and
are only heuristic in the generic CP-rank argument. The budget requirements
for `m=5` and `m=6` are correct, the scope is appropriately restricted, and
no `O(n^{1/3})` algorithm is claimed.

Before relying on the note's finer assertions, fix the six substantive items
above (character-sum identity, dual `g_S` conditions, `F_T` reduction,
sub-`B^m` contradiction, finite-domain reciprocal overclaim, coordinate
`d=1,2` sizes) and the terminology/convention corrections. The repaired note
still supports the same negative option verdict, as an obstruction and
known-method statement rather than a universal impossibility theorem.
