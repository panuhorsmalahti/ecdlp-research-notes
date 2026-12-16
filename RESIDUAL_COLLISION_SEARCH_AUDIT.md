# Audit: Residual-Collision Energy Search

Scope: `RESIDUAL_COLLISION_SEARCH_OPTION.md`, `residual_collision_search.py`,
`residual_collision_search_output.txt` (and prior values in
`ORBIT_POLE_COLLISION_ENERGY_OPTION.md`). Existing files read-only; this is
the only created file.

## Bottom line

The diagnostic is **substantially correct and reproducible** on its main
mathematical and numerical claims: the constraint geometry, nonzero-branch
bound, ceilings, exact sweep, primary T101/T211/T1009 measurements, random
`L(D)` decay, orbit-pole values, and absence of an `O(n^(1/3))`/ECDLP claim
all check out. The negative stopping conclusion for the **listed tested
families** is supported as an empirical diagnostic (not a theorem for all
rational functions).

It is **not fully clean statistically**. The `p_bonf=1.000` calibration of
`y([1009]P)` is an artifact of Monte-Carlo resolution (true MC `p` is about
`1e-5`, Bonferroni about `0.02`, not `1.000`). The nonanomaly of
`y([5]P)` nevertheless stands empirically within the all-`k` multiplier
family (rank 15 of 1012). There are also several factual/range misstatements
(max bucket 11, image fractions, control maxima and hidden control
`p_bonf=0.010` rows), a non-random T1009 `L3` "sample", and a cost-count
undercount. Correcting these does not change the negative stopping verdict
for the searched families.

## Verified

1. **Constraint geometry and proof.** For `F_k=tilde(f(P_k))` and
   `h=l-k mod n`, `R(P_k)=R(P_l)` iff `F_l-F_k=c` for an integer
   `c in C(h)={c in [-(p-1),p-1]: c=h mod n}`, with
   `|C(h)| <= Q=floor(2(p-1)/n)+1`. `Q=2` on T101/T211/T1009 and on five
   controls; `Q=3` on `E17_11` (`n<p`). The nonvanishing argument is
   correct: for `c!=0 mod p`, `n`-fold translation forces `nc=0` in `F_p`,
   impossible; for `c=0`, invariance under the free order-`n` translation
   descends through `E -> E/<[h]G>`, forcing
   `D=n*deg(g)>=2n` because a nonconstant map from genus 1 to `P^1` has
   degree at least 2. Thus `G_{h,c}` is nonzero when `D<2n`, has at most
   `2D` zeros, `z_h <= 2DQ`, `C <= 2DQ(n-1)`, and
   `C/(nD) <= 2Q(n-1)/n`; ceilings `3.963/3.982/3.996` are exact.
   All primary finite-family rows satisfy `D<=108<2n` (smallest `2n=214`),
   and the orbit-pole rows have `D=5,7,11<2n`. The all-`k` scan (large `k`)
   has `D>=2n` and is explicitly exempted in the note. From the same bound,
   `maxb <= (1+sqrt(1+8DQ(n-1)))/2 = O(sqrt(Dn))` and
   `M >= N^2/(C+N) = Omega(n/D)` for `N=Theta(n), Q=O(1)`. Hence
   `C=Omega(n^(4/3))` requires `D=Omega(n^(1/3))`; saturation at
   `D=n^(1/3)` requires a constant fraction of the total branch zero
   capacity `2D*sum_h |C(h)|=Theta(nD)` to be rational orbit collisions.
   The "constant fraction of branches times constant fraction of their
   zeros" phrasing is sufficient but narrower than the aggregate condition;
   state it aggregately.

2. **Exact constant sweep.** The binary wrap-state update in `sweep_best`
   (`z_k`, `O/W` counts, offset `p mod n`, loss/gain formulas) is
   algebraically correct and `O(N+p)`. Its 120-case self-test passes and the
   recomputed best counts match brute `Counter` bucketing. Other sweep
   self-consistency assertions hold.

3. **Primary measurements.** All values checked against the output:
   * rows `36/38/42`; `max C/n` `1.944` (T101 L3 D=3), `1.551` (T211 L3
     D=3), `1.268` (T1009 `y x^3+c` D=9);
   * tracked `max C/(nD)` `0.8692`, `0.7533`, `0.6012` (Mobius D=2 on all
     three);
   * all nine selected rows in §3.1 match `C`, `C/(nD)`, `maxb`, and
     `image/N`;
   * `L(D)` trajectories match exactly: T101 `0.3645,0.2953,0.2555,
     0.1963,0.1439`; T211 `0.3811,0.2714,0.2261,0.1674,0.1374`; T1009
     `0.2966,0.2310,0.1882,0.1441,0.1179`, with `D*C/(nD)=C/n` flat near
     `1.13-1.57` and `C/(nD)` decaying approximately as `1/D`;
   * orbit-pole rows reproduce the prior table values exactly:
     `C=106/208/932`, `C/n=0.991/0.916/0.920`, `C/(nD)=0.1981/0.1309/
     0.0836`, with `D=5/7/11`, `N=102/220/1002`, `maxb=4/4/5`.

4. **Reproducibility.** Full rerun took `30.17 s` wall (`29.90 s` internal,
   vs `28.89 s` reported) and differed from the committed output only on
   timing lines; all statistical/table lines are byte-identical in content.
   Determinism (seed `20261215`) is confirmed.

5. **`y([5]P)` nonanomaly and all-`k` scan.** Output values match the note:
   T101 `x` max `1.364` at `k=44`, `y` max `1.570` at `k=45`; T211
   `1.286` at `k=11`, `1.392` at `k=195`; T1009 `1.131` at `k=159`,
   `y` max `1.256` at `k=1009`; `y([5]P)` gives `C=1148`, `C/n=1.133`,
   `C/(nD)=0.0151`, `maxb=5`. Independent all-`k` recomputation: `y` scan
   mean `C=1010.0`, sd `62.7`, `y([5])` is `z=2.20` and has `15/1012` scan
   values `>=1148` (14 other `k` larger); it is ordinary within this
   multiplier family, while `k=1009` (`C=1272`, `z=4.18`) is the scan max.
   T101 `L3` random checks support constant-scale extremes: 20,000 random
   `(a,b,c)` functions had max `C=206` and 20,000 random bases with all `c`
   swept reached `208`, matching the exhaustive `208`.

## Errors / overclaims / corrections

1. **Bonferroni floor saturation and the `y([1009]P)` calibration (main
   statistical error).** `p_bonf=min(1,p_perm*funcs_count)` with
   `p_perm >= 1/(B+1)=0.001` (primary). Whenever `p_perm` hits the floor and
   `funcs_count > B`, `p_bonf` is forced to `1.000` regardless of the true
   tail. Thus `p_bonf=1.000` on `L3`/Mobius/large sweeps is **not** evidence
   of no effect; it means MC resolution cannot resolve the Bonferroni
   adjustment. In particular, the statement that `y([1009]P)` is calibrated
   by `p_bonf over 2(n-1)=1.000` is wrong:
   * rerun with `B=100,000` permutations: `y([1009]P)` (`C=1272`) has
     `0` null exceedances (null max `1238`, null sd about `45`), so
     `p=1/100001 ~= 1.0e-5` (95% MC upper bound about `3e-5`);
     `p_bonf` over `2(n-1)=2024` is **about `0.020`** (upper about `0.061`),
     not `1.000`. It is a genuine permutation-tail outlier for its own value
     multiset. It is still irrelevant as an energy candidate:
     `D=3*1009^2=3,054,243 >> 2n`, so proof (2) is not asserted for it, and
     `C/(nD) ~ 4e-7`.
   * `y([5]P)`: `B=999` gave `p_perm=0.004`; `B=100,000` gives
     `p=0.00203` (null max `1226`). Its nonanomaly should be justified by
     the empirical all-`k` rank (`15/1012`, `z=2.20`), not by the invalid
     "`p_bonf=1.000` calibration" of `k=1009`. Across all primary rows /
     single-function tests, `y([5]P)` also does not survive any broad
     multiplicity correction.
   * Controls use `B=399` (`p_perm` floor `0.0025`), so the same saturation
     applies with a different floor.

2. **Bonferroni scope.** `p_bonf` is only within-row `p_perm * funcs_count`;
   it does not account for selecting the best row across `36/38/42` rows and
   multiple families. For controls, `bestLD` is selected as the max-`C` over
   five `D` grids (`4,5,6,8,10`), but its `funcs_count=60*p` omits the other
   four grids (a factor-5 undercount; numerically `p_bonf` was already
   saturated at `1.000` for those rows). Also, the permutation null preserves
   each function's value multiset, so for structured multiplier families it
   is narrower/different from a random-map null (`y([k])` scan sd `62.7` vs
   perm null sd about `45`); state this distinction.

3. **Max-bucket and image ranges (measurement overstatement).** Primary
   non-pure rows have `maxb` in `5..11`, not `5..10`: T101
   `power lam*y*x^2+c` has `maxb=11` (output line 45); pure small-`k`
   multipliers have `maxb` as low as `3`. All-row primary `maxb` range is
   `3..11` (T101), `3..10` (T211), `5..8` (T1009). Image fractions:
   non-pure rows are `0.4906..0.5943` (T101), `0.5310..0.6062` (T211),
   `0.5840..0.6225` (T1009), so `~0.49-0.61 N` describes non-pure rows only;
   including pure small-`k` multiplier rows reaches `0.6981`, `0.6947`,
   `0.6492` respectively (above the random-map `1-e^{-1}~0.632`).
   "No image compression beyond ordinary collision fluctuation" has no image
   null test reported; image size is tied to `C` via
   `sum b^2=C+N` and `M>=N^2/(C+N)`, and low image fractions on selected
   high-`C` functions are expected selection effects. Keep only the proven
   lower bound and the qualitative observation.

4. **T1009 `L3` "sampled" set is a structured slice, not a random sample.**
   `run_L3(..., exhaustive=False)` builds `(a,b)` with `b in {0,1,2}` for all
   `a`, stops collecting only if `len>4p` (never reached for `p=1009` since
   the set has `3026` entries), then sorts and truncates to 2500. Result:
   `b` counts `{0:833, 1:834, 2:833}`, `a=0` only `(0,1),(0,2)`, `a<=833`;
   no other `b` values are sampled. The row's reported `C=1210`, `D=3`,
   `maxnorm=0.5805` (from the affine `b=0` slice) are correct, but the note
   should call it a deterministic structured subset, not "2,500 sampled
   nonzero `(a,b)` bases". Other exhaustive families still cover T1009
   broadly, so this does not invalidate the overall negative result.

5. **Control-curve claims.**
   * Two control rows have `p_bonf=0.010`: `E11_13 y([4]P) pure`
     (`p_perm=0.010`, `funcs=1`) and `E23_31 y([1]P) pure`
     (`p_perm=0.010`, `funcs=1`). They are individual unadjusted
     single-function rows (Bonferroni over the ~48 pure control multiplier
     tests would be about `0.48`), so "no systematic family excess" is
     defensible, but "p_bonf mostly 1.000" hides these two nominal hits.
   * The stated control range `C/n ~ 1.7-2.7` is contradicted by
     `E17_11 L(6)` (`C=36`, `n=11`, `C/n=3.273`); overall control maxima are
     `2.462, 2.211, 3.273, 2.261, 2.696, 2.194` for the six controls.
     Exhaustive-family maxima top out at `2.545` (`E17_11 power y x^2`).
     `C/(nD)` up to `1.1304` is correct, and all values remain below the
     corresponding ceilings (`5.455` for `E17_11` with `Q=3`).
   * Some control multiplier rows also violate `D<2n`, e.g. `E17_11`
     `y([4]P)` has `D=48>22` and `E11_13 y([4]P)` has `D=48>26` (likewise
     some `D=27` rows). Their finite counts are fine, but the proved ceiling
     is not asserted for them; the note only explicitly exempts the all-`k`
     scan. Mention these control rows or exclude them from ceiling claims.
   * "`y([5]P)` is not replicated on controls" is unsupported: controls only
     test multipliers `k<=4` (`Kmax=min(4,n-1)`), never `k=5` or an all-`k`
     scan.

6. **Unreported auxiliary statistics are not in the deterministic output.**
   The note's `100,000`-permutation claim (`mean=104.0`, `max=194`) and
   `20,000` random `L3` claim (`max=198`) come from outside the script/output.
   Our independent replications gave permutation `mean=103.99`, `max=188`
   (different RNG), and 20,000 random `(a,b,c)` functions `max=206`
   (20,000 random bases with all `c` swept: `max=208`). The qualitative
   conclusion (the exhaustive `208` is a constant-scale random extreme) is
   confirmed, but either put these checks in the script/output or label them
   as ad-hoc and give exact seeds.

7. **Cost accounting undercount (minor).** Summing the logged `funcs` over
   primary rows gives about `2.28M` (T101), `19.60M` (T211), and `24.35M`
   (T1009), about `46.2M` total, rather than "`~1e7` on T211, `~3e7` across
   primary rows". The substantive point—full known-label preprocessing, far
   above `C_build<=n^(1/3+o(1))`, `C_eval=n^{o(1)}`—is correct.

8. **Minor wording / code notes.** "image at least `c n/D`, not a constant
   fraction" is confusing: for fixed `D`, `n/D` is a constant fraction
   `c_D n`; the intended point is no `O(1)`/exponential compression. The
   assertion in `Rec.finalize` (`assert self.pmean <= self.C + 1e-9 or
   self.C >= 0`) is vacuous since `C>=0`; harmless, but not a real check.
   The stopping verdict is qualitative—there is no pre-specified formal
   stopping threshold or test with power at `p_bonf<=0.01`; the note's
   "open/not proved" paragraph correctly limits the claim to tested
   families. No `O(n^(1/3))` or ECDLP claim was found anywhere, consistent
   with the requirement.

## Summary

| Area | Verdict |
|---|---|
| Constraint geometry, branch nonvanishing, zero/ceiling/bucket/image bounds | Correct under stated `D<2n`, `p!=n`, prime-order hypotheses |
| Exact `O(N+p)` sweep | Correct; self-test and recomputation pass |
| Primary measurements, L(D) trajectories, selected table | Match output exactly |
| Orbit-pole values | Match output and prior note |
| Determinism / runtime | Rerun matches all non-timing lines; `~30 s` wall |
| `y([5]P)` nonanomaly | Holds empirically (`15/1012` rank in all-`k` scan); stated `p_bonf` calibration is wrong |
| `y([1009]P)` calibration `p_bonf=1.000` | **Wrong**: MC `p~1e-5`, Bonferroni over 2024 about `0.02`; still `D>>2n`, no energy |
| Bonferroni power / multiple-testing claims | Saturated at floor; conservative but uninformative; scope underadjusted in controls |
| Max bucket / image range claims | Minor overstatements; corrected ranges above |
| T1009 `L3` sampling description | Structured `b in {0,1,2}` slice, not random sample |
| Control claims | Two hidden `p_bonf=0.010` rows; max `C/n=3.273`; some `D>=2n` rows |
| Stopping rule / final scope | Supported as empirical negative stopping for tested families; no theorem for all rational functions; no `O(n^(1/3))` claim |

**Overall disposition:** accept as a valid diagnostic negative result for the
listed families after fixing the `p_bonf`/resolution language, reporting the
`y([1009]P)` tail honestly, correcting the range/control/sample
descriptions, and retaining the explicit open-scope and no-`O(n^(1/3))`
disclaimers.
