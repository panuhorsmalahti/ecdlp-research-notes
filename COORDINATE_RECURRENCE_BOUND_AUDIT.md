# Adversarial audit: coordinate-recurrence divisor lower bound

Audited files: `COORDINATE_RECURRENCE_LOWER_BOUND.md`,
`coordinate_recurrence_bound_check.py`, `coordinate_recurrence_bound_output.txt`.

Method: line-by-line proof check; independent fixture checks (primality,
discriminant, point count, `G` on curve, `[n]G=O`); exact rerun of the
sanity script; rerun of the BM toy to verify the cited values; cross-check
against `LINEAR_RECURRENCE_SCALAR_SEQ_AUDIT.md` and `RESEARCH_LOG.md` §60/§62.
Existing workspace files were not modified.

## Bottom line

**Pass on the main theorem, with minor wording corrections and one
substantive correction to the general-observable subsection.**

- Lemma 1, the zero bound, Theorem 2, and the `y`-coordinate analogue are
  correct under the stated hypotheses (`d<n`, `L<n`, monic leading
  coefficient, evaluation points away from poles). The bounds
  `d >= ceil((L-2)/3)` for `x` and `d >= ceil((L-3)/4)` for `y` are valid
  necessary conditions.
- They are **not sharp** and do **not** prove the empirical BM law
  `d ≈ L/2`; the sharper values require an additional evaluation-rank
  statement that is neither proved nor assumed by the divisor argument.
- The sanity output reproduces exactly, and the cited BM values
  `27,57,253,500,500,500` are correct (both `x` and `y`) for the six fixtures.
- The general-observable claim using only one pole order `r` is incomplete:
  the bound must use the **total** pole degree `R = deg(phi)_infinity`, and
  nonvanishing of `f` must be handled when pole-support translates overlap.
- Optional sharpening: Abel's theorem at the boundary strictly improves both
  bounds for prime `n > L` (one unit in the numerator): `x` gives
  `L-d <= 2d+1` (`d >= ceil((L-1)/3)`, `n>3`; sole small exception
  `n=3,d=0,L=2`), and `y` gives `L-d <= 3d+2`
  (`d >= ceil((L-2)/4)`).

## Verified proof steps

1. **Poles.** On nonsingular short Weierstrass `E/F_p`, `p>3`,
   `(x)_infinity = 2[O]`, so `X_i(P)=x(P+iG)` has double pole at `-iG`.
   For `0 <= i <= d < n`, `-iG` are distinct because `G` has order `n`.
   Likewise `(y)_infinity = 3[O]` gives triple poles at `-iG`. No pole at
   infinity is omitted: the `i=0` term has its pole at `O = -0G`.

2. **Lemma 1.** If `c_j != 0`, at `P=-jG` the `j`-th term has a double pole
   and every other term is finite because `(i-j)G != O` for
   `0 < |i-j| <= d < n`. Hence the pole cannot cancel, `f != 0`, and the
   pole divisor is exactly `sum_{i:c_i != 0} 2[-iG]`, of degree
   `2 * #supp(c) <= 2(d+1)`. On genus `1`, a nonzero rational function has
   zero divisor of the same degree as its pole divisor (principal divisor
   has degree `0`). Thus total zero multiplicity equals `2 * #supp(c)`;
   in particular there are at most `2(d+1)` distinct zeros as well. Poles
   and zeros are disjoint, so no zero is lost at a pole.

3. **Recurrence and indexing.** For
   `f(P)=x(P)+sum_{i=1}^d c_i x(P-iG)`, replace `G` by `-G` (still order
   `n`): this is Lemma 1 form with coefficients `c'_0=1`, `c'_i=c_i`, and
   poles at `+iG`. It is nonzero because `c'_0=1`. At `P=mG`,
   `d+1 <= m <= L`, `f(mG)` is exactly
   `s_m + c_1 s_{m-1} + ... + c_d s_{m-d}`. For `i <= d` and `m <= L<n`,
   `m-i` lies in `[1,L]`, so no term is at a pole (`mG != O` and
   `mG != iG`). The points `mG` for `m=d+1..L` are distinct: equality
   would give `(m_1-m_2)G=O` with `0 < |m_1-m_2| < L < n`, contradicting
   order `n` (prime is not needed for this distinctness, only order `n`).
   Hence there are `L-d` distinct zeros and `L-d <= 2(d+1)`.
   If `L-d > 2(d+1)`, no such monic recurrence exists. Integer algebra:
   `L-d <= 2d+2 <=> L-2 <= 3d <=> d >= ceil((L-2)/3)`.

4. **Small/edge cases.** `d=0` works: `x(P)` has at most `2` zeros, giving
   `L <= 2` and `d >= ceil((L-2)/3)`. If `d >= L`, the interval
   `m=d+1..L` is empty and the lower bound on `d` is trivially true; the
   proof should say "assume `L>d`, otherwise trivial." A leading coefficient
   `c_0=0` is not a loophole: let `e=max{i:c_i != 0} <= d`; the same
   argument gives `L-e <= 2(e+1)`, hence `L-d <= L-e <= 2(e+1) <= 2(d+1)`.
   For a non-monic recurrence with `c_0 != 0`, scale to `c_0=1`.

5. **`y` analogue.** The same argument with triple poles gives
   `L-d <= 3(d+1) <=> d >= ceil((L-3)/4)`.

6. **Single-pole observable.** If `phi` has a unique pole of order `r` at
   `Q_0` and `d<n`, the poles `Q_0-iG` of `phi(P+iG)` are distinct, so a
   nonzero `sum c_i phi(P+iG)` has pole degree at most `r(d+1)` and at
   most `r(d+1)` zeros. Requiring `phi(kG)` finite for `k=1..L` (in
   particular `L<n` for distinct evaluation points) gives
   `L-d <= r(d+1) <=> d >= ceil((L-r)/(r+1))`. This is correct for
   single-pole `phi` (`x`: `r=2`, `y`: `r=3`).

## Corrections and sharpenings

1. **General-observable subsection: use total pole degree `R`, not a local
   `r`, and handle overlap/nonvanishing.** Let
   `D=(phi)_infinity` have total degree `R`. The pole divisor of
   `phi(P+iG)` is `D-iG`. Then, as divisors,
   `(f)_infinity <= sum_{i:c_i != 0}(D-iG)` pointwise, so
   `deg(f)_infinity <= R * #supp(c) <= R(d+1)` **even if translates
   overlap**. Thus if `f != 0`, zeros `<= R(d+1)` and
   `d >= ceil((L-R)/(R+1))` (assuming `phi(kG)` is finite for `k=1..L`).
   Using one local order `r < R` is not enough: other poles add to the pole
   degree. If the pole-support translates `D-iG` (`0 <= i <= d`) are
   pairwise disjoint — equivalently no difference of two poles lies in
   `{±kG : 1 <= k <= d}` — then no cancellation occurs, `f != 0` for every
   nonzero coefficient vector, and its pole degree is exactly
   `R * #supp(c)`. This is automatic for a single pole with `d<n`; for
   multiple poles use `R`, not `r`. If translates overlap, `f` may vanish
   identically: e.g. `phi(P)=x(nP-Q)` with `Q` outside `O` satisfies
   `phi(P+G)=phi(P)` (exact order-`1` relation, `R=2n^2`), and its values
   at `mG` can be finite. The document's parenthetical "pole support
   translates are disjoint for `d<n`" needs the actual disjointness
   condition, not `d<n` alone. Also add `phi(kG)` finite for `k=1..L`.

2. **Contradiction wording.** Under `c_0=1`, "If `L-d>2(d+1)`, then all
   `c_i=0`" is contradictory as written (`c_0=1` cannot become `0`).
   Correct conclusion: **no coefficient vector `(c_1,...,c_d)` satisfies
   the recurrence**; equivalently a nonzero coefficient vector of length
   `d+1` cannot make `f` vanish at all those points. Even setting only
   `c_1=...=c_d=0` is impossible because `x(mG)=0` at at most two points
   while `L-d>2(d+1)>=2` gives more.

3. **Hypotheses `d<L`, `d<n`, `L<n`.** Add `d<L` for the nonempty interval
   (the bound is trivial for `d>=L`). Keep `d<n` and `L<n`: for `d>=n`
   translates repeat and `x(P+nG)=x(P)` gives a trivial order-`n`
   recurrence; for `L>=n`, points `mG` repeat or hit the pole `O`.

4. **Boundary sharpening via Abel/Jacobi sum (optional but rigorous).**
   Suppose equality `L-d=2(d+1)`, i.e. `L=3d+2`, holds with `L<n`. Then
   every coefficient is nonzero, all `L-d` zeros are simple, and there are
   no residual zeros. Since the divisor is principal,
   `sum zeros = sum poles` in `E`: zeros are `mG` for `m=d+1..3d+2` and
   poles are `iG` (`i=0..d`) with multiplicity `2`. Subtracting gives
   `3(d+1)^2 G = O`, hence `n | 3(d+1)^2`. For prime `n>L=3d+2`, either
   `d>=1` gives `n>d+1` and `n>3`, impossible, or `d=0,L=2` gives only the
   small possibility `n=3`. Thus for prime `n>L`,
   `L-d <= 2d+1`, i.e. **`d >= ceil((L-1)/3)` for `x`** (for `n>3`;
   for `n=3` the single case `d=0,L=2` is allowed by the original bound).
   For `y`, equality `L-d=3(d+1)`, `L=4d+3`, gives
   `6(d+1)^2 G=O`; prime `n>L>=4d+3` cannot divide `6(d+1)^2`, so
   **`L-d <= 3d+2`, i.e. `d >= ceil((L-2)/4)`** for all prime `n>L`.
   These improve the ceilings only when `L ≡ 2 (mod 3)` (for `x`) or
   `L ≡ 3 (mod 4)` (for `y`). Example of non-sharpness at the old boundary:
   `d=1,L=5` would require `n | 12`, impossible for prime `n>5`; the old
   bound allows `d=1`, the sharpened bound correctly requires `d>=2`.
   For the six BM lengths: `L=53,113,506` improve `x` from `17,37,168` to
   `18,38,169`; `L=1000` stays `333`; `y` stays `13,28,126,250` throughout.

5. **Scope wording.** "Replaces the six finite BM observations" is too
   strong: the theorem is complementary and strictly weaker than the
   measured `d=ceil(L/2)`. It proves only `d=Omega(L)` with constant `1/3`
   (`1/4` for `y`), ruling out fixed-order/`O(log L)` normalized
   recurrences on blocks of length `<n`, not the sharp `d≈L/2`.
   "Leaves non-consecutive/sparse recurrence models open" should be
   qualified: fixed-lag linear relations with gaps in the lag set are
   covered by the same proof (take `d=max lag`, apply Lemma 1 to the
   supported coefficients), and relations imposed on a sparse set `S` of
   non-pole positions obey `|S| <= 2(d+1)`. What remains open includes
   index-dependent/variable-coefficient recurrences, nonlinear
   EDS/Somos recurrences, exact linear dependencies among multi-pole
   observables with overlapping translates, and recurrences of order
   `>=n` or crossing poles.

## Numerical check

- `coordinate_recurrence_bound_check.py` reran with exit `0`; its output
  matches `coordinate_recurrence_bound_output.txt` line-for-line (empty
  `Compare-Object`).
- Fixtures verified independently: `p` and `n` prime, discriminants nonzero,
  `G` on curve, `#E(F_p)=n=107,227,1013`. Since `#E=n` and `G` has order
  `n`, `pts[k]=kG` enumerates all `F_p`-points; skipping `(k+i) mod n=0`
  skips exactly the poles. Coefficients are drawn nonzero from
  `1..p-1`, 50 trials per coordinate per `d`; counts are distinct
  `F_p`-rational zeros away from poles, a subset of all algebraic zeros.
- Observed maxima across all curves/sizes: `x <= 6` (attained at `T1009`,
  `d=3`, bound `8`), `y <= 4`, all within `2(d+1)` and `3(d+1)`.
  At `d=1`, `x=4` on all three curves, matching the bound `4`.
  These are sanity checks on rational zeros only; the divisor proof covers
  geometric zeros with multiplicity.
- Minor script robustness nit: the script relies on the fixtures being valid
  but does not itself assert `G` on curve or discriminant nonzero (it does
  assert primality, point count, and `[n]G=O`). Independently confirmed for
  all three fixtures; no output error.
- BM values: rerunning `linear_recurrence_scalar_seq_toy.py` reproduces
  `d_x=d_y=27,57,253,500,500,500` at
  `L=53,113,506,1000,1000,1000` for `T101,T211,T1009,T2003,T3001,T4001`
  (positive controls `1,3` also reproduced). Original / sharpened lower
  bounds versus observed:

  | `L` | x orig | x sharp | y orig | y sharp | observed `d` |
  |---:|---:|---:|---:|---:|---:|
  | 53 | 17 | 18 | 13 | 13 | 27 |
  | 113 | 37 | 38 | 28 | 28 | 57 |
  | 506 | 168 | 169 | 126 | 126 | 253 |
  | 1000 | 333 | 333 | 250 | 250 | 500 |

  The six `L` values are one per fixture (`L=min((n-1)//2,1000)`); both
  coordinates give the same `d`. All bounds hold with substantial room.

## Summary

Core theorem and numerical sanity claims are **verified**. Fix the
general-observable statement to use total pole degree `R = deg(phi)_infinity`
and to address overlapping translates / `f≡0` plus evaluation nonpoles; fix
the "all `c_i=0`" wording, add `d<L`, and tighten the scope language.
Optionally add the boundary Abel-sum sharpening (`ceil((L-1)/3)` for `x`
when `n>3`, `ceil((L-2)/4)` for `y`). The result remains a rigorous coarse
negative lower bound; it does not prove `d≈L/2` and leaves nonlinear and
variable-coefficient recurrence models open.
