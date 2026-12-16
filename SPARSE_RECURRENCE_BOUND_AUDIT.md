# Adversarial audit: sparse / variable-coefficient recurrence bounds

Audited: `SPARSE_RECURRENCE_BOUND_OPTION.md`,
`sparse_recurrence_bound_check.py`, `sparse_recurrence_bound_output.txt`.

Method: line-by-line proof check; independent fixture checks (curve order,
discriminant, `G` on curve, order of `G`); independent finite-field
rank/zero-count one-offs; full rerun of the sanity script.  Existing audited
files were not modified.

## Bottom line

**Pass on the core theorems and on every reported number; the sanity script
reproduces exactly.  The note needs scope/wording corrections, not a change
to its main bounds.**  In particular:

- The sparse zero bound, the necessary support lower bound
  `M <= 2s` (`d >= ceil(M/2)-1`), the prefix bound `d >= ceil((L-2)/3)`,
  and the general-`f != 0` pole-degree bound `M <= R|J| <= Rs` are correct.
- The first two rank branches (`M<s`, `M>2s`) are proved.  The heading
  "exact trichotomy (proved)" and the phrase "both possible" overstate the
  middle gap; only the tautological rank criterion is proved there.
- The boundary Abel congruence is correctly stated as **necessary only**.
  It is not sufficient for a kernel (counterexample below); no "iff" claim
  appears in the note.
- `f == 0` via translational symmetry is handled correctly; the
  pairwise-disjoint nonvanishing statement needs the harmless edge
  condition `phi` nonconstant (`R>0`).
- Row-dependent and polynomial-in-`m` sections are directionally correct,
  with wording corrections listed below.  No `O(n^(1/3))`, sublinear
  algorithm, or ECDLP algorithm claim occurs anywhere.

All checks finished well under 45 s.

## Verified

1. **Sparse zero bound (Theorem 1).** For distinct residues `i in I`,
   `X_i(P)=x(P+iG)` has exact pole divisor `2[-iG]`.  At `P=-jG` with
   `c_j != 0`, only the `j`-th term has a pole, because
   `(i-j)G != O` for `i != j` modulo `n`.  Hence `f != 0` and
   `(f)_infinity = sum_{i in J} 2[-iG]`, of degree `2|J|`.  On genus 1 the
   zero divisor has the same degree, so total zero multiplicity is `2|J|`
   and distinct zeros number at most `2|J| <= 2s`.  Spacing of `I` is
   irrelevant; only distinct residues modulo `n` matter.  The `y` analogue
   (`3[-iG]`, at most `3s` zeros) and the single-pole order-`r` version
   (`<= rs`) are also correct.
2. **Evaluation consequence.** For `S` avoiding `-I`, the points `mG`
   (`m in S`) are distinct and away from poles, so `f(mG)=0` on `S` gives
   `M <= 2|J| <= 2s`; with `s=d+1`,
   `d >= ceil(M/2)-1`.  Equality forces `J=I`, all zero multiplicities 1,
   no other zeros, and the Abel/Jacobi condition
   `sum_{m in S} m + 2 sum_{i in I} i == 0 (mod n)`.  This congruence is
   necessary only, not sufficient for `ker A != 0` (see below).
3. **Rank trade-off.** `M<s` implies `rank A <= M < s`, hence a nonzero
   kernel for every valid `I`.  `M>2s` implies `ker A=0` and `rank A=s` by
   Theorem 1.  Both arguments are valid for arbitrary valid `I,S`.
4. **Prefix consequences.** For offsets in `{0,...,d}` with `0,d in I` and
   `m=1,...,L-d` (`L<n`), all indices `m+i` lie in `1..L`, so no poles.
   `M=L-d <= 2s <= 2(d+1)` gives `d >= ceil((L-2)/3)`.  For dense support
   `s=d+1`, the dimension guarantee `M<s` is equivalent to
   `L-d<d+1`, i.e. `d >= ceil(L/2)`; `d=ceil(L/2)` is the first
   dimension-guaranteed order, while full column rank for all `d<L/2`
   remains open.  The degenerate `d=L-1`, `M=1` comment is correct.
5. **General rational observables.** With `D=(phi)_infinity`,
   `R=deg D>0`, and `f=sum_{i in J} c_i phi(P+iG)`, the translated pole
   divisor is `D-iG`; pointwise valuation comparison gives
   `(f)_infinity <= sum_{i in J}(D-iG)`, hence for `f != 0`,
   `deg(f)_0=deg(f)_infinity <= R|J| <= Rs`, overlap or not.  Pairwise
   disjoint translated supports are equivalent to
   `P-Q != (i-j)G` for all poles `P,Q in supp(D)` and distinct `i,j in I`;
   for `R>0` this indeed precludes cancellation and `f==0`.  The example
   `phi(P)=x(nP-Q)` has period `G` (`nG=O`), gives `f==0` for `I={0,1}`,
   `c=(1,-1)`, and has finite constant value `x(Q)` at all `mG`.  For
   `p` not dividing `n`, `R=2n^2` with double poles at `[n]^{-1}(Q)`
   (both fixtures satisfy `p` not dividing `n`).
6. **Variable coefficients.** For unrestricted row-dependent `c_i(m)`,
   the displayed constructions are valid on every row where the
   evaluations are finite: unnormalized `{0,1}` for all such rows, monic
   `{0,1}` except when `x((m+1)G)=0` with `x(mG)!=0` (at most two rows
   per period), and monic `{0,1,2,3}` using one nonzero future value
   (at most one pole and at most two `x`-zeros among three future offsets).
   For fixed rational coefficient functions `h_i` with pole degrees `B_i`,
   `deg(h_i X_i)_infinity <= B_i+2`, so for `f != 0` away from its poles
   `M <= sum_{i in J}(B_i+2)`.  The small-degree-`h_i` linear bound and
   the high-degree interpolation degradation (`l(D)=deg D` on genus 1)
   are correct.  Polynomial coefficients in `m` admit the homogeneous
   dimension guarantee `M<s(r+1)` (for valid finite rows, after reduction
   modulo `m^p-m` if needed) and no divisor obstruction; the `s=2`,
   `r~M/2` loophole is a correct dimension-count escape.  No fixed
   low-pole-degree rational function in `P` is available for polynomial
   functions of the discrete-log index `m`, so Theorem 1 does not apply.
7. **Sanity numbers and rerun.** Fixtures independently verified:
   T101 `(p,a,b,n)=(101,59,6,107)`, T211 `(211,166,158,227)`; both
   discriminants nonzero, `G` on curve, `#E(F_p)=n` (prime), `G` has
   order `n`.  Rerun exited 0 with all assertions passing, and stdout is
   textually identical to `sparse_recurrence_bound_output.txt` (after
   newline normalization).  Measured in-process `main()` time was
   about 0.52 s, subprocess wall time about 1.5 s on this host (not
   ~0.1 s; the note's "~1s" is an approximate caption).
   Independently reproduced:
   - Random nonzero-coefficient table: all maxima `<= 2s`; `I=[0,1]`
     attains `4=2s` on both T101 and T211 (on T211, e.g. `c=12` has
     zeros `[19,124,132,177]`).
   - Sharp example on T101: `x(P)+4x(P+G)` has `F_p`-zeros
     `m in [6,9,17,73]`; `6+9+17+73+2*(0+1)=107 == 0 (mod 107)`.
     (The sharp vector is not unique: `c=37,71,76` also give four zeros.)
   - Rank examples: ranks `2` (`M=5,s=2`), `3<4` (`M=3,s=4`),
     `1<2` (`M=4=2s`, kernel `(1,4)`), `2` (`M=4=2s`, no kernel), all
     reproduced.
   - T101, `L=53`: monic `{0,1}` fails only at `m=2` (because
     `x(3G)=0`, `x(2G)=79 != 0`); monic `{0,1,2,3}` row construction
     satisfies 53/53 rows.
   - T101 polynomial check (`m=2..53`, `M=52`): independent rank
     computation gives `rank=min(52,2(r+1))` for all `r=0..30`
     (including every listed row), full rank for `r<=25`, first kernel
     at `r=26` (`54` unknowns, rank `52`).
8. **Complexity claims.** Grep of all three files finds no `O(n^(1/3))`,
   no cube-root/exponent claim, and no DLP algorithm claim; the note
   explicitly disclaims one.

## Errors, overclaims, and corrections

1. **Wrong internal cross-references.**
   `SPARSE_RECURRENCE_BOUND_OPTION.md:87` says the sharp boundary example
   is "in §5 below", and line 164 says low-support kernels are "observed
   (§5)".  Section 5 is the cancellation discussion; the example and
   observations are in **§6**.  Change both `§5` references to `§6`.
2. **"Exact trichotomy (proved)" and "both possible" overstate the gap.**
   Lines 112–133: only the `M<s` and `M>2s` branches are proved.  In
   `ceil(M/2) <= s <= M`, "`ker A != {0}` iff `rank A<s`" is merely the
   definition of rank drop; it is not a classification.  "Both possible"
   is not true for every instance: e.g. `E: y^2=x^3+4x+2` over `F_5`
   has `#E=3` (prime), `b=2` nonsquare, so all affine points have
   `x=3`; with `s=1, M=2`, every valid `I={i}` gives a column
   `[3,3]^T`, rank 1, and no kernel, although `1=ceil(2/2) <= 1 <= 2`.
   (On T101 both outcomes do occur at `M=4,s=2`, as the script shows.)
   Also, "generic evaluation matrices have full column rank `s`" is a
   heuristic about generic matrices, not a proved statement about the
   structured matrices `A(I,S)=x((m+i)G)`.  Rename the heading to a rank
   trade-off, state the middle region as undecided with the rank
   criterion, and qualify "both possible" as "both occur among some
   instances" (not universally) and "generic" as heuristic.
3. **Boundary congruence is necessary, not sufficient.**  The note's
   wording ("necessary for equality") is correct, but to be explicit:
   on T101 take `s=1`, `I={0}`, `S={1,-1}` (`M=2=2s`).  The congruence
   `1+(-1)+0 == 0 (mod 107)` holds, yet `A=[x(G),x(-G)]^T=[x(G),x(G)]^T`
   has rank 1, so no nonzero `c x(P)` vanishes at both `+G` and `-G`.
   (The principal function with that divisor is `x(P)-x(G)`, which is
   not in the translate span.)  Do not upgrade the congruence to "iff"
   for the recurrence kernel.
4. **Pairwise-disjoint nonvanishing misses the constant case.**
   Lines 296–303: if `phi` is a nonzero constant (`D=0`, `R=0`), the
   translated pole supports are all empty and hence "pairwise disjoint",
   but `f=(sum c_i)phi == 0` for nonzero `c` with `sum c_i=0`.  Add
   `R>0` (or `phi` nonconstant), or treat `R=0` separately: then every
   nonzero `f` is constant with no zeros.  For `R>0` the stated
   equivalence and nonvanishing proof are correct.
5. **Double-pole description of `x(nP-Q)` needs `p` not dividing `n`.**
   Line 325–326: `R=2n^2` and invariance under `+G` hold in general, but
   "poles at `[n]^{-1}(Q)`, each double" uses separability of `[n]`,
   i.e. `p` not dividing `n`.  This holds for T101/T211 (`101` does not
   divide `107`; `211` does not divide `227`).  If `p|n`, the fiber
   support/multiplicities differ (though total pole degree stays
   `2n^2` and the `f==0` conclusion is unchanged).  State the
   separability hypothesis or restrict the exemplar to `p` not dividing
   `n`.
6. **Row-dependent "support size 4" is an offset window, not four
   nonzero per-row coefficients.**  In the construction at lines
   187–196, `c_0(m)=1` and exactly one of `c_1,c_2,c_3` is chosen
   nonzero (the other two are set to zero), so each row actually has at
   most two nonzero coefficients among the four allowed offsets (one if
   `x(mG)=0`).  The no-`M<=C s` conclusion is still correct and even
   stronger in terms of per-row nonzero count, but call it an allowed
   offset set `{0,1,2,3}`.  Also "all rows"/"arbitrarily long prefixes"
   must mean finite pole-free valid rows: on a fixed curve the prefix
   must stay below the first pole (`L+3<n` for the literal construction;
   if one is allowed to set the coefficient of a pole offset to zero,
   every valid `m=1..n-1` row can be covered).  The script's `L=53`
   with `n=107` is safely pole-free.
7. **Polynomial section wording.**
   - Lines 242–245: "overdetermined square systems can be inconsistent"
     conflates two cases.  Correct statement: with `U=(s-1)(r+1)`
     unknowns, a full-row-rank system is solvable for every RHS when
     `M<=U` (when `M=U` the square system is invertible); overdetermined
     systems (`M>U`), and square systems that are singular, can be
     inconsistent.  "No divisor obstruction either way" is fine.
   - Line 228–230: `M<p` alone does not make arbitrary indices `m`
     distinct modulo `p` (e.g. `m` and `m+p`).  What is needed for clean
     distinctness is that the selected `m` are distinct mod `p`, e.g.
     an interval prefix of length `<p`; the toy `m=2..53` with `p=101`
     satisfies this.  The homogeneous dimension count itself survives
     repeated `m mod p`; only the generic-rank phrasing needs it.
   - "Fits any `M` terms" (lines 255–258) inherits the section's
     `M<p`, finite-evaluation, valid-row assumptions.
   - "Open" at lines 260–263 should be read as uniform/general
     nonexistence for fixed `s,r` and growing `M`; each fixed finite
     instance is a finite linear-algebra decision, and "generic rank
     predicts none" is heuristic.  The note's own tiny check is
     consistent with this and correctly called finite evidence.
   - At lines 126–129, the homogeneous dimension guarantee at `s=M+1`
     still forces a kernel; what is generic is that a kernel vector has
     nonzero designated leading coordinate (equivalently the monic
     square affine system is nonsingular).  The phrase "pure dimension
     no longer forces a kernel once the designated leading coefficient
     is fixed" is imprecise (it is no longer a homogeneous kernel
     problem), though the conclusion is not used as a proof of
     nonexistence in the gap.

## Proved vs open (after corrections)

**Proved (unconditional under stated finite/non-pole hypotheses).**
Sparse pole divisor and zero count `2|J|` (`3|J|` for `y`, `r|J|` for a
single pole of order `r`); `M<=2|J|<=2s`, `d>=ceil(M/2)-1`; equality
rigidity and the Abel congruence as a necessary condition; rank
`M<s` kernel and `M>2s` full column rank; prefix
`M=L-d<=2s` and `d>=ceil((L-2)/3)`; dense dimension threshold
`d>=ceil(L/2)`; general `f!=0` bound `deg(f)_0<=R|J|<=Rs` with
overlapping poles; disjoint-support nonvanishing for `R>0`; `f==0`
periodic counterexample; tautological unrestricted row-dependent escape;
bounded-pole rational coefficient bound `M<=sum(B_i+2)`; polynomial
homogeneous dimension `M<s(r+1)`; all finite sanity outputs listed above.

**Not proved / open.** The exact rank/kernel question in
`ceil(M/2)<=s<=M` for any specified curve, `I`, `S` (including the sharp
`d~L/2` BM law for dense prefixes); "both possible" as a universal
statement and generic full column rank of the structured evaluation
matrix; sufficiency (or any iff) of the boundary congruence for a
kernel; uniform nonexistence of fixed-`(s,r)` polynomial-in-`m`
recurrences once `M>=s(r+1)`; lower bounds for compact index-dependent
coefficient families not arising from bounded-pole rational functions of
`P`.  None of the audited material claims an ECDLP algorithm or an
`O(n^(1/3))` bound.

## Summary

The divisor proof and the support/order lower bounds are sound, and the
script/output pair is reproducible and numerically correct.  The
deliverable's main defects are presentational/scope: two wrong `§5`
references, an overclaimed "exact trichotomy"/"both possible" in the
rank gap, missing `R>0` and `p∤n` edge qualifications, and imprecise
row-dependent/polynomial wording.  Fix those and the note is a valid
rigorous negative result; the rank gap and polynomial-coefficient
nonexistence remain genuinely open.
