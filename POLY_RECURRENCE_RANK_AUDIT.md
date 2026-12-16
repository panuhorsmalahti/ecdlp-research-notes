# Independent adversarial audit: polynomial-in-index recurrence rank

Audited read-only: `POLY_RECURRENCE_RANK_PROOF.md`, `POLY_RECURRENCE_RANK_CHECK.py`,
`POLY_RECURRENCE_RANK_OUTPUT.txt`.  Independent Python 3/sympy checks were used
(fresh EC arithmetic, independent RREF/rank/nullspace, sympy `GF(p)` rank and
polynomial gcd).  No ECDLP or sublinear-DLP claim is made or implied.

## Bottom line

**Accept with corrections.**  The five explicit counterexamples, Theorem 2's
finite-difference bound, the conditional rational-lift criterion, the reflection
parity check, and the reported empirical counts are *mathematically substantiated*.
There is no fatal error in the core mathematics and no algorithmic claim.

Corrections/overstatements that should be fixed:
1. **False coverage sentence:** §8 says C1–C5 cover `n=p`.  They do not; their
   `(p,n)` are `(7,5),(13,11),(13,11),(13,19),(101,11)`.  `n=p` examples do
   exist (verified independently below and in the 131 `n=p` primitive drops),
   but none is C1–C5.
2. **`120 curves` miscount:** the p=101 sample makes 120 random draws, one of
   which is singular and skipped; only **119** nonsingular curves are tested.
3. **Missing `f!=0` qualifier:** §4's claim that full column rank "would follow
   from a low-pole-degree conversion theorem" is not correct without also
   requiring the resulting `f` to be nonzero (the monic lift has `f==0`).
4. **Proof wording nits** in Theorem 2 (R displayed for `x` even when `phi=y`;
   the one-line reason R is nonconstant is misworded; the swapped-orientation
   denominator must be noted).
5. **Bound is not sharp:** at `r=0` Theorem 2 gives `2*rho+1`, while the exact
   constant-coefficient bound is `2*rho`; no sharpness at `r>=1` is proved or
   demonstrated (the sanity tests only check `M=bound+1` on two fixtures).
6. **Undocumented scan conventions:** the 910/22714 and 112/22156 scans are not
   in the supplied script, and their exact reproduction needs unstated filters
   (`b!=0`, `M<p`, primitive-kernel filtering after raw rank drops, and `n>=5`
   vs `n>=7`).  The p=101 sample also silently skips `n<7`.

## 1. Explicit counterexamples (verified exactly)

Independent results (columns ordered `(j,k)`, `j` outer, `k=0..r` inner; `s_m`
is listed for `m=1..n-1`):

| # | curve `a,b` / `p` | `n`, `G` | coord | `I`, `r`, `S` | `M,N,rank,nullity` | `s_m` | kernel polynomials |
|---|---|---|---|---|---|---|---|
| C1 | `y^2=x^3+x+4`, `p=7` | `n=5`, `(4,3)` | `y` | `{0,1}`, `0`, `1..3` | `3,2,1,1` | `3,4,3,4` | `p0=1, p1=1` |
| C2 | `y^2=x^3+7x+7`, `p=13` | `n=11`, `(2,4)` | `y` | `{0,1}`, `1`, `1..4` | `4,4,3,1` | `4,8,4,9,10,3,4,9,5,9` | `p0=3+8m, p1=1` |
| C3 | `y^2=x^3+8x+6`, `p=13` | `n=11`, `(2,2)` | `y` | `{0,1}`, `1`, `1..5` | `5,4,3,1` | `2,7,7,1,6,7,12,6,6,11` | `p0=10+5m, p1=4+m` |
| C4 | `y^2=x^3+2`, `p=13` | `n=19`, `(1,4)` | `x` | `{0,1,2}`, `1`, `1..6` | `6,6,5,1` | `1,2,6,10,5,4,9,3,12,12,3,9,4,5,10,6,2,1` | `p0=4m, p1=m+9, p2=m+8` |
| C5 | `y^2=x^3+44x+30`, `p=101` | `n=11`, `(23,33)` | `x` | `{0,1}`, `1`, `1..4` | `4,4,3,1` | `23,49,30,84,46,46,84,30,49,23` | `p0=3+64m, p1=50+m` |

Verified for every row:
- Curves are nonsingular; `G` lies on the curve; `n` is prime and the computed
  multiple list closes at exactly `n` distinct points (order `n`).
- All rows are finite, `M<p`, `r<p`, and `S` is distinct mod `p`; all five are
  in the stated clean range.  C4 additionally has `m+j<=8<19=n`.
- `zero_rows=0` for every case; in fact all `s_{m+j}` entries used are nonzero.
- Each nullity is 1 and each listed kernel vector satisfies all row equations
  with residual 0; polynomial gcd is 1 and the vector is nonzero at every row
  (in C4, `p1(4)=0` and `p2(5)=0`, but `p0(4),p2(4)` and `p0(5),p1(5)` are
  nonzero, so the vector is primitive at every row).
- C2's displayed matrix
  `[[4,4,8,8],[8,3,4,8],[4,12,9,1],[9,10,10,1]]` is exact and its kernel is
  `(3,8,1,0)^T`; `-y_{m+1}/y_m` is `[11,6,1,9]`, matching `8m+3 (mod 13)`.
- Coverage of the table itself: strict `M>N` is C1 (`M=3>N=2`) and C3
  (`M=5>N=4`), both `y`; square drops are C2, C4, C5; `n>p` is C4.  Thus the
  table proves the stated universal rank claim false, including strict `M>N`.
- **`n=p` is absent from the table.**  The claim is nevertheless true: an
  independent primitive square drop is `p=n=11`, `a=1,b=5`, `G=(0,4)`, `y`,
  `I={0,1,2,3}`, `r=0`, `S=1..4`, `M=N=4`, rank 3, kernel constants
  `(4,9,8,1)`, with `y` values `[4,5,5,9,6,5,2,6,6,7]` (zero rows 0).  This
  lies outside Theorem 2's order-1 scope and also has `p|n`.
- **No strict `x` row is displayed or script-checked**, although the claim is
  substantively true: e.g. `p=23,a=1,b=8,n=7,G=(7,6)`, `x`, `I={0,1}`, `r=1`,
  `S=1..5`, `M=5,N=4`, rank 3, kernel `p0=m+5,p1=m+12`, primitive, `x` values
  `[7,18,14,14,18,7]`.

## 2. Theorem 2: monic-constant order-1 finite-difference bound

**Verified.**  Under `p>3`, prime `n>=5`, `p∤n`, consecutive finite rows,
no zero row, `r<p`, and either orientation, the proof correctly gives
`M-r-1 <= rho(r+2)`, hence `M<=3r+5` (`x`) and `M<=4r+7` (`y`):
- No zero row forces `s_m!=0` for all row starts in the first orientation
  (if `s_m=0`, the relation gives `s_{m+1}=0`); in the second orientation it
  forces `s_{m+1}!=0`.  Thus `R=-X1/X0` (or `-X0/X1`) is finite on the needed
  starts, and the `(r+1)`-st difference vanishes on `M-r-1` distinct points.
- `deg(R)_inf<=rho` (`2` for `x`, `3` for `y`), so `deg(F)_inf<=rho(r+2)`;
  nonzero `F` gives the bound by the zero-divisor degree on genus 1.
- If `F==0`, squarefreeness of `t^n-1` (using `p∤n`) gives `(T_G-1)R=0`;
  invariance factors `R=h o phi` through the separable degree-`n` quotient
  isogeny, so nonconstant `R` has `deg(R)_inf=n deg(h)_inf>=n>=5`, contradicting
  `deg(R)_inf<=rho<=3`.  The quotient is rational over `F_p` since `G` is
  `F_p`-rational.  The argument is sound.

**Wording corrections (non-fatal).**
- The display `R(P)=-x(P+G)/x(P)` should be `-phi(P+G)/phi(P)`; for `y` it is
  `-y(P+G)/y(P)`.
- The parenthetical reason for `R` nonconstant ("pole divisor ... both
  `rho[-G]` and `rho[O]`") is misworded: `R` itself has poles at zeros of `X0`.
  Correct argument: if `R=c`, then `X1=-c X0`; `c=0` is impossible (`X1` is not
  identically zero), while `c!=0` would force `X1` and `X0` to have the same
  pole divisor, contradicting `rho[-G]!=rho[O]` for `G!=O` (equivalently,
  `R(O)=0` and `R` is not identically zero).
- In the second orientation "identical with `X0,X1` swapped" needs the explicit
  observation that no zero row forces `s_{m+1}!=0` for all row starts.

**Sharpness and limits.**
- At `r=0`, Theorem 2 gives `x: M<=5`, `y: M<=7`, whereas the exact constant-
  coefficient divisor bound for offsets `{0,1}` is `M<=2*rho` (`4` or `6`).
  So the theorem is strictly weaker by 1 at `r=0` and is **not sharp** there.
- For `r>=1`, no sharpness is proved or exhibited.  The script only checks
  inconsistency at `M=bound+1` on T101/T211 (verified ranks; both orientations
  also inconsistent); it does not produce a valid example at the bound.  An
  auxiliary exhaustive check of all curves/prime-order subgroups for
  `p<=43` found maximal monic order-1 consecutive-window lengths only
  `x: 2,4,5,7` and `y: 3,4,5,6` for `r=0..3` (finite evidence only), far below
  `3r+5`/`4r+7`.  Do not call the constants sharp.
- Hypotheses are genuinely used: `n>=5` excludes small-order invariant
  rational functions; `p∤n` (for prime `n`, `n!=p`) is needed for squarefree
  `t^n-1` and separability; no zero row is needed for finite denominators;
  consecutive rows and one fixed monic constant coefficient are essential.
  The theorem does not cover the full homogeneous `2(r+1)`-column system where
  both coefficients are positive degree.  Indeed C3 already has both `p0,p1`
  of positive degree, `r=1`, and a primitive kernel at `M=5>N=4`; what remains
  open is classification/thresholds, not whether such drops can exist near
  `M=N`.  The §1 sentence that the general homogeneous problem "remains open
  in the useful range near `M=N`" is therefore misleading as written.
- Every table example that is order-1 and has `p∤n` lies inside the theorem's
  bound (C1 `M=3<=7`, C2 `M=4<=11`, C3 `M=5<=11`, C5 `M=4<=8`), so none
  contradicts Theorem 2.

## 3. Rational lift, Hasse derivatives, reflection symmetry

**Rational-in-`P` conversion: verified with one wording correction.**
- On genus 1, `l(B[O])=B` for `B>=1` and `1` for `B=0`; evaluation at the `M`
  distinct points `mG` has kernel dimension `l(B[O]-sum[mG])`.  The stated
  trichotomy is correct: `B>M` rank `M` (surjective), `B<M` rank `B`
  (injective, image codim `M-B`), and `B=M` rank `M` except
  `sum[mG]~M[O]`, where rank is `M-1`.  (This assumes, as in the finite-row
  setting, `S` avoids `O`; the text leaves that implicit.  The basis wording
  "monomials ... of pole orders `0,2,3,4,...`" means one basis function per
  allowed order, not all monomials: `x^3` and `y^2` both have order 6 and are
  dependent modulo the curve equation.)
- Hence every value vector has a lift with `B<=M+1` (indeed `B=M` suffices
  generically, with `M+1` covering the boundary case), making the divisor
  inequality `M<=sum(B_j+rho)` vacuous for generic values; low-pole lifts
  require compatibility codim `M-B_j`.  The monic lift `h0=-X1/X0,h1=1` has
  `f=-X1X0+X0X1==0`, exactly the `f==0` loophole; the divisor bound alone
  gives nothing.  Hasse-derivative discussion is correct.
- **Error:** the displayed "rigorous obstruction" claim that full column rank
  "would follow from a low-pole-degree conversion theorem" omits the
  indispensable `f!=0`/non-cancellation hypothesis.  The monic lift is a
  concrete low-pole lift with `f==0`; only a low-pole lift with `f!=0` yields
  the contradiction.

**Reflection symmetry: parity claim verified.**
With row involution `m->-m` and column involution
`(Tw)_{j,k}=epsilon*(-1)^k w_{-j,k}` (`epsilon=+1` for `x`, `-1` for `y`),
`B T = P B`, so `B` block-diagonalizes into `+/-` parts.  For symmetric no-wrap
`I,S` with `S` avoiding `0` (the pole row), `M` is even and row eigenspaces
have dimensions `M/2`; if `|I|` is even, column eigenspaces are `N/2` each; if
`|I|` is odd, the fixed `j=0` columns are split by `epsilon*(-1)^k`, and the
larger column eigenspace has dimension `ceil(N/2)`.  Since `M` is even,
`M>=N` implies `M/2>=ceil(N/2)`; therefore parity forces no deficiency at or
above `M=N`.  (It can force deficiency only for `M<N`.)  Scope note: this
applies only to symmetric no-wrap `I,S`; the table's prefix examples are not
negation-symmetric, so "thus observed counterexamples..." is an interpretation
of the general phenomenon, not a consequence of the parity calculation for
those rows.

## 4. Empirical reproduction

Target script rerun: exits 0, **all 47 output lines match** the saved output
after ignoring the saved file's UTF-8 BOM and the elapsed-time suffix; internal
runtime `0.28s` vs saved `0.29s`.  Independent replay results:

| Item | Result | Required/actual convention |
|---|---|---|
| Square small-prime scan | **910 primitive drops / 22,714 cases**; split `194 n>p`, `131 n=p`, `585 n<p` | all nonsingular curves with `a in 0..p-1`, **`b in 1..p-1`**; all distinct prime-order subgroups **`n>=5`**; both coords; `d=1..3`, `r=0..3`; prefix `1..M`, `M=N`; **`M<p`**, `M+d<n`, no all-zero row; rank drop with primitive kernel (gcd 1 and nonzero every row). Raw drops = 979; 69 nonprimitive kernels excluded. |
| Strictly overdetermined scan | **112 primitive drops / 22,156 cases**, 85 with `r>=1` | `p in {13,17,19,23,29,31}`, same `b!=0` curves; all prime-order subgroups **`n>=7`**, `n<p`; `d=1..3`, `r=0..2`; `M=N+1,N+2`; finite, no zero row, primitive. With `n=5` allowed the count is `142/23,434`, so the hidden `n>=7` filter matters. |
| p=101 deterministic sample | **552 cases, 4 primitive drops (2 with `r>=1`)**; hits reproduce exactly | 120 RNG draws; **1 singular draw skipped (`idx=116,a=50,b=19`) -> 119 curves**, 92 distinct prime-order subgroups (`n>=7`); `d,r in {(1,0),(1,1),(2,0)}`; `M=N`, `M<p`, `M+d<o`, no zero row. Hit orders are `n=17,11,29,7`; C5 is hit 2; all four primitive, rank `N-1`, zero rows 0. |
| T101/T211 controls | ranks `4,6` in all eight square controls; affine systems inconsistent at `M=bound+1` | independent checks match the script's printed ranks; both orientations also inconsistent. |

**Small-prime / accident assessment.**  Raw square drop rates track the random
square-matrix heuristic `~1/p`: e.g. `38/380=10.0%` at `p=11` (`1/11=9.1%`),
`279/8640=3.23%` at `p=31` (`1/31=3.23%`); overall primitive drops are
`910/22714=4.01%`, and p=101 gives `4/552=0.72%` (heuristic `1/101=0.99%`).
All four p=101 hits have small subgroup order `n<=29`, and C5 is `p=101` only
with `n=11`.  This supports the document's "accidental/short-subgroup"
interpretation; it is **not** evidence of generic rank failure for large
`n` or large `p` with `n` comparable to `p`.  The note mostly says this, but
"C5 shows the phenomenon persists at p=101" should always be qualified by
`n=11`, and no general large-prime conclusion should be drawn.

## 5. Error / caveat list

1. **False statement (§8):** C1–C5 are said to cover `n=p`; none does.  The
   empirical `n=p` phenomenon is real (131 primitive drops; explicit p=11
   example above), so fix the sentence, not the conclusion.
2. **Coverage wording (§1/§2):** the five-row table has strict `M>N` examples
   only for `y` (C1, C3), square only for `x` (C4, C5), and no `n=p` or strict
   `x` example; independent examples above show the broader claims remain true.
3. **Primitive definition (§3):** "primitive means at least one `p_j(m)!=0` at
   every `m in S`" is not equivalent to `gcd(p_0,...,p_d)=1`; a common
   irreducible factor with no root in `S` (or roots outside `S`) passes the
   row test.  Define primitive by gcd 1 (which implies the row test); the
   script's `primitive()` correctly checks both.
4. **Conversion implication (§4):** add `f!=0` (or non-cancellation) to the
   "low-pole-degree conversion theorem would imply full column rank" sentence.
5. **Theorem 2 text (§5):** coordinate typo in `R` for `y`; misworded
   nonconstancy parenthetical; explicit denominator check in the swapped
   orientation.  None invalidates the proof.
6. **Sharpness/open wording:** Theorem 2 is strictly weaker than the exact
   `r=0` bound by 1 and has no demonstrated sharpness for `r>=1`; the
   "general homogeneous problem remains open near `M=N`" sentence conflicts
   with C3 (`s=2,r=1`, both positive degree, `M=N+1`).  Rephrase as open
   classification/bounds beyond known counterexamples.
7. **Empirical conventions:** the 910/22714 and 112/22156 scans are not run by
   `POLY_RECURRENCE_RANK_CHECK.py`; add the scan code or state the filters in
   §7.  The small-prime scan excludes `b=0` curves, requires `M<p`, and counts
   primitive kernels after excluding 69 raw drops; the strict scan additionally
   restricts `n>=7` (and p=101 skips `n=5` via `o<7`).
8. **Sample size:** "120 curves" is 120 draws; 119 nonsingular curves tested.
9. **Script hygiene:** `enum_G`'s assertion is vacuous (`... or True`) and omits
   `b`; `verify_example` checks the curve separately, and the fixtures are
   independently valid, so outputs are unaffected.  `random_p101_sample`
   hard-codes "120 curves" and does not assert its order loop closed.

## Summary

| Area | Verdict |
|---|---|
| C1–C5 curves/points/rows/ranks/primitive kernels/no zero rows | **Verified exact**; table does not cover `n=p` and has no strict `x` row |
| Universal full-column-rank false claim | **Correct**; one valid row suffices; strict `M>N` confirmed |
| Theorem 2 finite-difference bound | **Proof and constants correct**; not sharp at `r=0`, no sharpness evidence for `r>=1`; minor wording fixes |
| Rational-lift criterion / `f==0` loophole | **Correct as conditional**; add `f!=0` to the "would follow" sentence |
| Reflection-symmetry parity note | **Correct for symmetric no-wrap `I,S`**; scope caveat |
| Empirical 910/22714, 112/22156, p101 4/552 | **All reproduce** with the conventions above; p101 sample tests 119 curves, not 120 |
| ECDLP/DLP claim | **None**; no algorithmic consequence claimed or implied |
