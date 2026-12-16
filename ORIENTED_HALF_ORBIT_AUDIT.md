# Adversarial audit: `ORIENTED_HALF_ORBIT_OPTION.md`

**Audit scope:** `ORIENTED_HALF_ORBIT_OPTION.md`, `oriented_half_orbit_toy.py`,
`oriented_half_orbit_output.txt`. Read-only on existing files; only this file created.

## Bottom line

**Core mathematics is correct for `n >= 5`; the toy is deterministic and reproducible
(~0.5 s), and its reported values match the note. The negative conclusion and stopping
rule are justified as a scope-limited obstruction, not as an impossibility theorem or
an ECDLP result.** No fatal algebraic error found. There are a few exact caveats and
overstatements that should be corrected or reworded (items E1–E9 below). Most important:
the stated scope does not exclude `n=3`, where the claimed four-point support and explicit
formula fail; the `L=128` rank claim is not true for all five fixtures; and the
"Weil-scale O(1/sqrt(n))" wording for half-orbit correlations is empirical/heuristic, not
a consequence of Weil's bound.

## Re-run and output comparison

- Reran `python oriented_half_orbit_toy.py`; deterministic output matches
  `oriented_half_orbit_output.txt` line-for-line (76 lines), except reported runtime:
  `0.476 s` stored vs `0.518 s` rerun (script-internal timing; external process wall time
  ~0.97 s including Python startup). Well under 0.5 s / 45 s budget.
- No assertions failed; all five fixtures produced 5 extension-point samples each.
- Independent checks performed: table values vs output; `ell=1,000,003` is prime;
  rank identities verified independently for `n=11,13,17,19,23,101` including the
  composed-doubling pullback rows; scalar-bit reduction checked numerically for
  `n=107,227,1013`; edge tests for `n=3` and `n=5` curves over `F_7`.

## Verified mathematics / experiments

### 1. Divisor class, correction, and degree of `F` (Sec. 1)

- `D = sum_{i=1}^h [iG] - sum_{i=1}^h [-iG]`, `h=(n-1)/2`. In `Pic^0(E) ~= E`:
  `[D] = 2(sum_{i=1}^h i)G = h(h+1)G = ((n^2-1)/4)G == -4^{-1}G (mod n)`. Correct.
- `r0 = 4^{-1} mod n`, `R=[r0]G`, `C=[R]-[O]`: `[D+C]=0`, so `div(F)=D+C` is
  principal; `F` may be taken over `F_p` and is unique up to `F_p^*`. Correct.
- `deg F = h+1` if `r0 <= h`, else `h`. This is exactly the cancellation of the zero at
  `R` against the pole at `R` when `R` lies in the negative half; for prime odd `n >= 5`,
  `r0 <= h` iff `n == 3 (mod 4)` (T101/T211/T109), `r0 > h` iff `n == 1 (mod 4)`
  (T1009/T137). Both cases occur and outputs match (`54,114,506,78,64`).
- `(F)_0` and `(F)_infty` as displayed need the common point `R` cancelled when
  `r0 > h`; the note states the cancellation verbally, so this is only an exposition
  cleanup.

### 2. Explicit translation quotient (Sec. 2)

- `T_{-G*}D - D = [O]+[-G]-2[H]` with `H=hG=-G/2`; `T_{-G*}C - C = [A]-[-G]-[R]+[O]`
  with `A=R-G=(r0-1)G`; sum is `[A]+2[O]-[R]-2[H]`. Sign and indices verified.
- `div((x-x_A)/L_{R,-G}) = [A]+[O]-[-G]-[R]` and
  `div((x-x_G)/l_H) = [O]+[-G]-2[H]`, so the stated `R0(P)` has divisor
  `[A]+2[O]-[R]-2[H]` (degree 3). `L_{R,-G}` is the line through `R` and `-G`;
  `l_H` tangent at `H`, third intersection `-2H=G`. Correct for `n >= 5`.
- For `n >= 5`, `O,A,R,H` are four distinct points (indices `0,r0-1,r0,h`), with
  coefficients `+2,+1,-1,-2`; `D-T_{-G*}D` has support 3. Outputs match for all five
  fixtures, including the `r0>h` ordering `[0, h, r0-1, r0]` with coefficients
  `[2,-2,+1,-1]` (T1009/T137).
- `F(P+G)/F(P)=kappa*R0(P)` for a single `kappa in F_p^*`: follows because the quotient
  of two rational functions with identical divisor is a nonzero constant, and both are
  defined over `F_p` (for `n >= 5` there are generic rational points). Re-run confirms
  `kappa = 17, 68, 25, 11, 81` and zero mismatches at 5 generic `F_{p^2}` points per
  fixture; `c_inv = p-1 = -1` in every fixture (mod `p`).

### 3. What the difference equation determines (Sec. 3)

- Uniqueness up to scalar for the prescribed `div(F)`, and for any degree-`< n` solution,
  is correct. A nonconstant `tau`-invariant rational function factors through the
  degree-`n` isogeny and has zero/pole degree a multiple of `n` (at least `n`), so
  multiplying `F` (degree `~n/2`) by it cannot cancel a whole orbit to return below
  degree `n`. (The note states the conclusion tersely; the cancellation argument is the
  omitted detail.)
- Valuation recurrence `x_{k+1}-x_k = r_k`, with `r_k = +2` at `0`, `+1` at `r0-1`,
  `-1` at `r0`, `-2` at `h`, is correct; solution values `+1` on `1..h`, `-1` on
  `h+1..n-1` and at `O`, with `+2` at `R` if `r0<=h`, or `0` at `R` if `r0>h`
  (finite nonzero `F(R)`), are correct.
- Half-predicate: for `Q in E(F_p)\{O,R}`, `F(Q)=0` iff `Q=kG, 1<=k<=h`; `F(Q)=infty`
  iff `k in {h+1,...,n-1}`. Exact caveats: `O` is always a pole but is not negative half;
  `R` is an exception precisely when `r0>h` (finite nonzero, not zero/pole). The note
  excludes `{O,R}`, so its stated equivalence is exact.
- Interpolation-polynomial equivalence: `x_i` for `1<=i<=h` are distinct (`iG=+-jG`
  impossible for `1<=i,j<=h`), so `Y_half` of degree `<= h-1` exists; `y_{n-i}=-y_i`
  and `x_{n-i}=x_i` give the claimed positive/negative classification for every nonzero
  rational point, including `R`. Correct.

### 4. Rank theorem and symmetries (Sec. 4)

- Translation rows `T_k=e_{k-1}-e_k` span the sum-zero hyperplane, rank `n-1`; kernel
  constants. Correct over any field (rank statement is characteristic-independent).
- Every prefix row `e_a-e_b` lies in the sum-zero hyperplane, hence adds 0 rank; all
  prefix rows and double-step prefixes add no rank. Inversion rows `e_k+e_{-k}` have
  dimension `(n+1)/2`; modulo the sum hyperplane their image is the scalar sum
  coordinate, nonzero for `ell` odd (`ell ∤ 2n`), so translation+inversion rank is `n`
  with increment **exactly 1** (normalization constant). Correct.
- Frobenius fixes all rational points, so orbit valuation rows are zero and increment
  is 0; extension-point check is coefficient rationality `F(P^p)=F(P)^p`, verified for
  chosen `F_{p^2}` points (`X^p=-X`). Correct. (The rank increment is trivial from
  zero rows; the script does not compute an extension-field rank, and need not.)
- Doubling: `deg(F o [2]) = 4 deg(F)`. For the quotient `F(2P)/F(P)`, cancellation can
  remove at most `2 deg(F)` from the degree-`5 deg(F)` divisor, giving
  `3 deg(F) <= deg(F(2P)/F(P)) <= 5 deg(F) = Theta(n)`. Hence no bounded doubling
  quotient for this `F` (or bounded correction changes); proved. Support size `~n/2`
  is empirical, not implied by degree growth alone (degree bounds multiplicities, not
  support).
- Typo/terminology to fix: `T_k=e_{k-1}-e_k` dotted with `x` is `x_{k-1}-x_k`, the
  negative of the claimed `x_k-x_{k-1}`; with `r_k` as defined in Sec. 3 the RHS should be
  `-r_{k-1}` (or use row `e_k-e_{k-1}` with RHS `r_{k-1}`). Rank/span statements are
  unaffected. Also, the code's `dblpref_rows = e_{k-1}-e_{k+1}` are **double-step
  translation** rows `F(P+2G)/F(P)`, not the composed doubling pullback rows
  `F(2P+2G)/F(2P)` whose coefficient rows are `e_{2k+2}-e_{2k}`. Both sets lie in the
  sum-zero hyperplane and add 0 rank, so the conclusion holds, but the label/experiment
  does not literally test the composed doubling identity.

### 5. Experiments and table (Sec. 5)

- Fixture assertions in code: primality of `p,n`, nonsingularity, direct point count
  `#E=n`, `[n]G=O`, orbit distinctness, `H+H+G=O`, `A+G=R`, class `[D]=-R`, valuation
  recurrence, and `sum(x_true)=0` all present and passed. Note `n != p` and `p>3` are
  scope assumptions but are **not asserted** in code; all fixtures satisfy them.
- Table values match output exactly: `n=107,227,1013,157,127`; `h=53,113,506,78,63`;
  `r0=27,57,760,118,32`; `degF=54,114,506,78,64`; `kappa=17,68,25,11,81`;
  `c_inv=p-1` for all; doubling support/n `.505,.502,.500,.503,.512`;
  control ratios `.520,.529,.510,.524,.509`; `|corr_R|sqrt(n)=2.689,1.233,2.721,1.337,0.751`.
  `x,y` correlations are at most `0.064` as claimed.
- Rank output is correct: local `L=8,16,32,64` for all; `L=128` only for
  `T211,T1009,T137` (see E2); full translation rank `n-1`; `+inversion` rank `n`
  increment `1`; `+prefix` and `+step-2 prefix` rank `n-1`.
- Random controls are random balanced degree-zero **coefficient vectors** (`v_0=0`,
  `h` entries `+1` and `h` entries `-1`), not shown to be principal divisors; their
  T-difference support is empirically `~n/2`, which is the intended contrast with the
  sparse special divisor.
- Correlation probe: `R(kG)` zero/removable cases are skipped; exclusions are
  `{h,r0-1,r0,n-1}`; `cnt` is incremented for every retained `R` value even when
  `x=0`/`y=0` are skipped, a tiny averaging artifact. `x` full-sum correlation cancels
  by `x(-P)=x(P)` in the exact unexcluded sum; `y` cancels exactly only when
  `chi(-1)=1`, otherwise it is non-cancelling (T211 has `p=211 == 3 mod 4`, observed
  `y=-0.0636`). The small `x` residuals in output come from the non-inversion-symmetric
  exclusion/zero-skipping set, not a real bias.

## Errors, corrections, and qualifications

**E1 (exact edge case: `n=3`).** Scope says only `p>3`, `n` odd prime, `n != p`; it does
not exclude `n=3`. For `n=3`, `r0=1`, `h=1`, `A=R-G=O`, `R=H=G`, and the line through
`R` and `-G` is vertical. Formula (2) is undefined (`x-x_A` with `A=O`, no finite slope
for `L_{R,-G}`), the support is `{O,G}` with coefficients `[3,-3]` (divisor
`3[O]-3[G]`), not four distinct points. The actual quotient still has degree 3.
`n=5` works with tangent interpretation (`R=-G`; code's `P==Q` tangent branch), and
`O,A,R,H` are distinct for every `n>=5` (`h=r0` or `r0-1=0` only at `n=3`). **Fix:**
state `n>=5` in the scope/quotient section, or add the `n=3` special case explicitly.

**E2 (doc/experiment mismatch, local ranks).** Sec. 5 says "for every fixture, local
prefix ranks for `L=8,16,32,64,128`". Code uses `maxL=min(128,n-2)`, so `L=128` is
not run for T101 (`n=107`) or T109 (`n=127`); output correctly stops at `L=64` for
those two. Reword to `L <= min(128,n-2)`.

**E3 (sign/index typo in Sec. 4).** As noted above, row `e_{k-1}-e_k` is
`x_{k-1}-x_k`, not `x_k-x_{k-1}`; with `r_k` from Sec. 3 the RHS sign/index should be
`-r_{k-1}` (or flip the row). No rank or theorem impact.

**E4 ("doubling-prefix rows" label).** Code's `dblpref_rows` are step-2 translation
rows, not rows of the composed doubling pullback `F(2P+2G)/F(2P)`. The latter are
`e_{2k+2}-e_{2k}`, also in the translation span, so the `rank=n-1` assertion remains
true; relabel the code/output or actually add the composed-doubling rows (they add 0
rank too).

**E5 (correlation "Weil-scale O(1/sqrt(n))").** This is not a proved bound. Weil's
bound controls the complete character sum over all `P in E(F_p)` (for the nonsquare
rational function `R`), not the **half-orbit incomplete** sum over `k=1..h` in the
cyclic orbit, which is a scalar-interval subset. The five observed values
`0.75..2.72` are consistent with random `O(1/sqrt(n))` scale (standardized by
`sqrt(n)`), but are empirical constants from tiny curves, not an asymptotic theorem.
The extrapolation "at 256 bits this scale is `~2^{-128}`" is heuristic. Also "no
constant-bias orientation signal from `R` values" is supported only for quadratic
character tests of `R,x,y` on these fixtures; it is not a proof that `R(Q)` carries no
statistical/computational information, nor that no other feature of `R` correlates with
the half-bit. Reword as empirical/limited evidence.

**E6 (unsupported "best baseline" cost assertion).** Sec. 6's "best structured
interval-product baseline `n^{1/2+o(1)}` (equal to rho)" is not proved or derived in
this note and is not implemented/tested. It may be a reference to a separate
Direction-1 conjecture/claim, but as written "at best/known baseline" is an unsupported
complexity claim. The stopping conclusion does not need it: no sublinear evaluation
method (let alone `n^{1/3}`) is supplied by orientation geometry. Keep the cost barrier
qualitative or cite/prove the baseline separately.

**E7 (scalar-bit reduction thresholds and details).** The reduction is correct in
substance: `b(P_j)=1` for `r_j=2^j k mod n <= h`, so the binary digit
`floor(2{r_j/n}) = 1-b(P_j)`; querying `j=0..L-1` with `L=ceil(log2 n)` determines
`floor(2^L k/n)`, which is injective on `1<=k<n` since `2^L>n`; recover the unique
`k` and verify `[k]G=Q`. Two corrections: (i) total work is `O(T_pred log n)` group/field
work, so `T_pred=o(n^{1/2})` alone does not beat rho; need `T_pred=o(n^{1/2}/log n)`
(e.g. `n^{1/3}` suffices, and `n^{1/3+o(1)} log n = o(n^{1/2})`); (ii) if the predicate
is implemented via zero/pole of `F`, the known point `R` needs explicit handling when
`r0>h` (use `Y_half`, or special-case `R`). The note's "in particular `n^{1/3}`"
remains a valid conditional breakthrough statement.

**E8 (minor overstatements/labels).**
- Output Summary says "doubling difference support is Theta(n)"; only the quotient
  degree Theta(n) is proved; support `~n/2` is measured empirically. The prose's
  "proved vs empirical" split is correct, but the output summary should not imply a
  proved support lower bound.
- "random balanced oriented divisor" is a random balanced coefficient vector; not
  checked principal. Call it a coefficient/control vector.
- Sec. 1 says any other bounded correction `h0` "does not change degree/support
  conclusions"; bounded corrections can alter support/degree by `O(1)`, which is
  harmless but not literally unchanged. Sec. 1's `(F)_0`/`(F)_infty` display should
  be marked "before cancellation at `R`".
- Frobenius rank increment 0 is trivial from `pi` fixing rational points (zero rows);
  the script verifies coefficient rationality on extension points, not a rank. The
  Hilbert-90 phrasing is unnecessary/loose (the divisor is `F_p`-rational and the
  Miller `F` is directly over `F_p`).
- Sec. 2 overloads `R` (correction point and quotient function, then `R0`); harmless
  but confusing. `c_inv` values `100,210,1008,136,108` are `-1 mod p`, not integers
  `-1` modulo nothing; table notation should say `p-1 (=-1 mod p)`.

## Proved vs empirical vs open (audit assessment)

- **Proved (with `n>=5` caveat):** divisor class/correction/principal divisor; degree
  `h` or `h+1`; explicit quotient formula/divisor/degree 3/four-point support for
  `n>=5`; `kappa in F_p^*`; uniqueness up to scalar (including no degree-`<n` extra
  solution); inversion identity and single scalar/normalization rank increment;
  Frobenius triviality on `F_p`-points; translation rank `n-1`; prefix and
  double-step/composed-doubling-prefix zero rank increment; doubling quotient degree
  `Theta(n)`; half-predicate equivalence; conditional binary-bit reduction (with E7
  log-factor correction).
- **Empirical (five small curves):** actual `kappa` values, `c_inv=-1`, Miller
  quotient/inversion/Frobenius point checks; rank computations; exact doubling support
  counts `~n/2`; random control ratios `.51-.53`; correlation magnitudes `|corr_R|sqrt(n)
  =0.75..2.72` and coordinate correlations `<=0.064`. Finite toys do not prove
  cryptographic-size behavior.
- **Open / not proved:** sub-`n^{1/2}` structured evaluation of the interval products
  or degree-`h` polynomial; the "best known `n^{1/2+o(1)}`" baseline; any universal
  lower bound against all nongeneric/prime-field ECDLP algorithms; non-first-order or
  unbounded-correction alternatives. The note explicitly disclaims universal
  impossibility, and its stopping rule is a reasonable close of this formulation
  within that scope.

## Summary verdict

- **Math core:** pass, with exact `n>=5` caveat for formula/support and the `T_k`
  sign/index typo.
- **Toy/output:** pass; deterministic exact rerun (~0.48–0.52 s), values/table/ranks
  match, with the `L=128` doc bullet and doubling-prefix labeling corrections.
- **Interpretation/claims:** downgrade "Weil-scale O(1/sqrt(n))" and "no half-bit
  signal" to empirical/limited; mark the `n^{1/2+o(1)}` baseline as unsupported; fix
  scalar-bit threshold to include the `log n` factor. No ECDLP algorithm or universal
  impossibility is claimed, and none is established by this note; the stopping rule is
  justified as a scope-limited decision.
