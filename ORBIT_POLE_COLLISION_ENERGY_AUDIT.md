# Independent adversarial audit: orbit-pole collision energy

Audited read-only: `ORBIT_POLE_COLLISION_ENERGY_OPTION.md`,
`orbit_pole_collision_toy.py`, `orbit_pole_collision_output.txt` (UTF-16LE).
Audit created only this file; the imported-module `__pycache__` artifact was removed.

## Bottom line

**Pass with minor corrections.** The derivation, exact root-count identity,
pole-degree bound, cost distinction, all reported deterministic numbers,
histograms, planted checks, control comparisons and the stopping verdict are
supported. Rerunning the script reproduced every deterministic line exactly
(only timing columns changed): internal runtime `4.01–4.06 s` versus the saved
`3.44 s`, wall `~4.16 s`, well under 45 s. No mathematical error, fabricated
statistic, circular identity or `O(n^(1/3))`/ECDLP overclaim was found. The
main issues are wording/statistical scope, listed below.

## Verified

- **Poles and degree.** With `m=floor(M/2)<n/2`, `H(X)=prod_{j=1}^m (X-x([j]G))`
  has distinct roots and `y_j != 0` (odd prime order). At `±[j]G`, `H'/H` has
  residue `1` in `x-x_j`, giving simple poles with numerator `±y_j`; at `O`,
  `t=-x/y`, `x~t^-2`, `y~-t^-3`, `H'/H~m t^2`, so `f=y H'/H ~ -m/t` is a
  simple pole. Oddness `f(-P)=-f(P)` is immediate. Hence
  `D=2m+1=2 floor(M/2)+1` (`M` odd, `M+1` even), and
  `|Omega|=N=n-1-2m`. All checks implemented in the script and independently
  spot-checked (T101, E17_11).
- **Exact root-count identity.** Partitioning ordered colliding pairs by
  `h=(l-k) mod n in {1..n-1}` gives
  `C=sum_b b(b-1)=sum_h z_h=sum_{h=1}^{n-1} sum_{c in C(h)} Z_{h,c}` with
  `C(h)={c in [-(p-1),p-1]: c==h (mod n)}`. The integer lift range and
  `c!=0` are correct; the non-identity proof for
  `G_{h,c}(P)=f(P+[h]G)-f(P)-c` via `n c=0` in `F_p` is valid. Pole degree
  is `<=2D`, so `0<=Z_{h,c}<=R_{h,c}<=2D`; summing gives
  `N_branch=2(p-1)-2 floor((p-1)/n)=O(n)` (Hasse) and the proved ceiling
  `C<=2D N_branch=O(Dn)`, i.e. `C/(nD)=O(1)` only. Lift-spurious roots
  (`R-Z`) exist because canonical lifts are not additive; when `p=n` the
  mod-`p` and mod-`n` conditions coincide and the gap vanishes. The note
  correctly states this is a worst-case ceiling, not an achievable lower bound.
- **Cost accounting.** Construction uses `m` group additions and a product
  tree `O(Mul(m) log m)=O~(M)`, memory `O(m)=O(M)` coefficients, no `M^2`
  table. Per-target evaluation is Horner `O(m)` plus inversion plus one
  scalar multiplication `O(log n)` group ops; batch multipoint evaluation is
  `O~(M+T)` field ops plus `T` scalar multiplications. The exhaustive `O(Nm)`
  evaluation and full orbit enumeration are explicitly identified as
  diagnostic only; the note does not present them as the proposed budget.
- **Empirical fixtures and controls.** All six target rows (`C`, `C/n`,
  `C/(nD)`, `C/(N(N-1)/n)`, `maxb`, control means, `p_C`, `p_maxb`) match the
  output exactly. Percentages/ranges in the note match. Controls are 99 i.i.d.
  uniform distinct subsets `U subset {1..(n-1)/2}` of size `m`, same degree,
  same evaluation; p-values use the correct Monte Carlo form
  `(1+#{control >= orbit})/(B+1)` with deterministic RNG. Independent
  recomputation reproduced T101 target `N=102, C=106, maxb=4` and E17_11
  orbit `N=8, C=6, maxb=2`; `floor_cuberoot` values and fixture labels match.
- **Sweeps and planted tests.** Every sweep row matches output; the `C/n` and
  `C/(nD)` trends track the 49 controls. Complete bucket/lag/Z/R histograms
  and bounded-root assertions match the printed output on all five fixtures;
  planted rational poles `U={1,4}`/`U={1,3}` and synthetic planted tables
  (`C=44`, `C=156`) match. The synthetic tests are correctly labelled
  combinatorial positive controls, not rational functions.
- **Stopping rule and claims.** The pre-stated rule in `CODEX_NEXT_IDEAS_2.md`
  was "abandon this family if its normalized collision energy continues to
  decay at the random-control rate"; the observations do exactly that, so the
  verdict is consistent with the rule. The note/code explicitly make no
  `O(n^(1/3))`, cube-root, or ECDLP claim.

## Corrections and flags (non-blocking)

1. **"No cell exceeds the random-pole controls" is inaccurate** as written
   (note line 198). Orbit `C` exceeds control means on T101 (`1.072x`), T3001
   (`1.028x`) and T4001 (`1.006x`), and `maxb` exceeds control means on T101
   (`1.034x`), T1009 (`1.006x`), T2003 (`1.086x`) and T3001 (`1.231x`).
   Replace with "no cell shows a statistically significant excess over the
   control distribution" (all `p_C>=0.22`, all `p_maxb>=0.16`).
2. **Statistical scope / power.** `p_maxb=0.16` on T3001 is the closest case
   (max bucket `7` vs control mean `5.69`; 15/99 controls had `maxb>=7`). With
   99 (or 49) controls, six curves `n<=3917`, and D-sweeps only on two curves
   up to `D=29`, this is a non-detection of excess, not proof that no gain can
   exist asymptotically. The note's "indistinguishable from controls" is fair
   as an empirical diagnostic, but the conclusion should stay "no significant
   excess detected; abandoned per the pre-stated heuristic rule", not a
   theorem ruling out all such families. No confidence intervals or power
   analysis are supplied.
3. **Branch-count notation.** Note line 95 writes
   `|C(h)| = floor(2(p-1)/n)+1 at most`; use `|C(h)| <= floor(2(p-1)/n)+1`
   (equality is not universal; e.g. E11_13 has singleton branches).
4. **Multiples wording.** Line 243–244 says "nonzero multiples of `n` ...
   removed"; all multiples including `0` are removed, and `N_branch` counts
   nonmultiples of `n` in `[-(p-1),p-1]`.
5. **Minor cost/count wording.** Text says "2m modular multiplications" for
   Horner while the implementation/table uses `2m+2` loop multiplications
   before the extra `y*D*inv` products; immaterial. The `O(M)` memory claim
   applies to the proposed generator/evaluation, while the diagnostic toy
   stores `O(n)` orbit/`f` arrays; the note already discloses full-orbit
   diagnostic evaluation, so only the memory wording could be tightened.
6. **Timing reproducibility.** Saved internal runtime `3.44 s` reproduced as
   `4.01–4.06 s` internal (`~4.16 s` wall); per-cell microbench timings
   (`setup_us`, `diag_eval_ms`, `99ctrl_s`) vary with load. All non-timing
   output matched exactly.

## Summary

The note is mathematically sound, numerically faithful to its script and output,
transparent about diagnostic costs, and appropriately conservative in its
stopping verdict. Correct the overbroad "no cell exceeds" sentence and keep
the statistical claim to "no significant excess detected on the tested
fixtures"; the remaining items are notation/wording only.
