# Independent adversarial audit: `ORBIT_POLE_VARIANTS_OPTION.md`

Auditor: adversarial read-only audit of `ORBIT_POLE_VARIANTS_OPTION.md`, `orbit_pole_variants.py`, and `orbit_pole_variants_output.txt`. Existing workspace files were not modified; this is the only created file. Runtime: full script re-run 14.74 s internal / 14.87 s wall, plus ~3 s of independent SymPy/parse/identity checks (well under 60 s).

## Bottom line

**The mathematical core, deterministic diagnostics, and stopping verdict are sound and reproducible.** A fresh full run reproduced `orbit_pole_variants_output.txt` character-for-character except the timing line (`Total runtime: 14.74 s` vs `19.91 s`; load-dependent), and every internal assertion passed. The 24-variant primary/control tables, sweep through `D=56`, control statistics, and Bonferroni-tail summary match the note.

**However, the note has several real falsifiable documentation/numerical errors and two overstatements** (listed below). None changes the null result or the recommendation to abandon this family, but §1.1, §4.1, §4.4, and the ceiling/cost wording need correction before the note is treated as exact.

## Verified

1. **Weighted-residue and rational pole formulas.**
   - `f_w = y W/H` with `W(X)=Σ w_u H(X)/(X−x_u)`, `deg W≤m−1`, and `W(x_u)=w_u H'(x_u)` is verified symbolically.
   - At `±[u]G`, the residue in `s=x−x_u` is `±y_u w_u` (not `±w_u`; see correction 1). Since `y_u≠0`, poles are simple iff `w_u≠0`, so `D=2r+1_{S≠0}` with `r=#{w_u≠0}`, `S=Σw_u`, is correct. At `O`, `f_w ~ −S/t`; when `S=0`, `deg W≤m−2`, `f_w(O)=0`, and the `O` pole cancels. The degree saving is exactly the constant-factor bump claimed, not an energy mechanism.
   - Rational-degree formula `expO=3e+2(degN−degD)`, finite degree `2 deg(D_0)`, and `D=2 deg(D_0)+max(0,expO)` is exact for the reduced coprime forms used here. SymPy checks confirmed `H''(x_u)/H'(x_u)=2Σ_{v≠u}1/(x_u−x_v)`, hence `yH''/H` has only simple finite poles and `D=2·#{u:H''(x_u)≠0}≤2m` (not `4m`); `H''/H` is likewise `≤2m`; `y(H'/H)^2` has `D=4m`; `yx^dH'/H` has `D=2·#{u:x_u≠0}+2d+1` and `O` order `2d+1`; mixed `yH'/H+Q(x)` has `D=2m+2q` (`q≥1`) or `2m+1` (`q=0`) with `O` order `max(1,2q)`; two-segment `diff/sum/product` give `4m`, `4m+1`, and `4m−2g` after gcd cancellation (with `g=0` on all tested fixtures). The `x_u=0` cancellation on `T1009` and `E23_31` (`G` has `x=0`) gives the stated `D=8` vs `10`, `D=2` vs `4`, domain gains `±G`, and matching `C/n=0.993`, `1.290`.

2. **Root-count identities and `R≤2D`.**
   - For `h∈1..n−1`, `C(h)={c∈[−(p−1),p−1]:c≡h mod n}`, the translated branch function is nonzero (telescoping around the order-`n` translation gives `−nc≠0` in `F_p`), so `R_{h,c}≤2D`; `Z_{h,c}≤R_{h,c}` because `Z` counts exact integer-difference collisions while `R` counts mod-`p` roots including lift-spurious roots.
   - `C=Σ_b b(b−1)=Σ_h z_h=Σ_{h,c}Z_{h,c}`, `N_branch=2(p−1)−2⌊(p−1)/n⌋`, `Q=⌊2(p−1)/n⌋+1`, and `C/(nD)≤2Q(n−1)/n` are correct. `N_branch=200,420,2016` on `T101,T211,T1009` verified; all `C`, `maxZ`, `maxR`, `sumR`, `spurious`, and `sat_frac` columns parse/agree with the output and with independent re-checks. Control-curve identity assertions also pass when re-evaluated.

3. **Statistics and tables.**
   - 24 variants confirmed. Primary parsed ranges agree with §4.1 and selected rows: `C/n` `0.486–1.271` overall (`T101`), `0.617–1.154` (`T211`), `0.916–1.080` (`T1009`); max `C/(nD)` is `0.2991` (`T101`, `w=(−1)^j`, `D=4`); `T211` max `0.1615` (`H'/H`, `D=6`), `T1009` max `0.1241` (`xH'/H`, `D=8`); `maxb` ranges `3–5`, `3–6`, `4–7`; image fractions match; all 24 selected-table rows match the output.
   - Raw minimum tails: `T101 coset` `p_C=0.020`, `p_perm=0.007`; `T211 y(H'/H)^2` `0.050,0.021`; `T1009 w=j zerosum` `0.030,0.016`. Over 72 primary variant×curve tests, `min(1,72×0.020)=1.000` (uncapped `1.44`) and `72×0.007=0.504`, as printed. The nominal `T101 coset` tail does not replicate on `T211` (`p_perm=0.270`) or `T1009` (`0.767`).
   - Small controls: maxima `0.923/0.2308`, `1.091/0.2727`, `1.290/0.6452`; `E23_31 xH'/H` has `D=2`, `C=40`, `p_C=0.067`, `p_perm=0.070`; `E17_11` has `n>p` and `Q=3`.
   - `T1009` sweep (`8` variants × `m∈{2,3,5,7,10,14}`, `11` controls/cell): all `C/n` in `0.861–1.139`, max `D=56`, selected `C/(nD)` values and control means in §4.3 all match the output; `C/(nD)` tracks controls at `~1/D`.

4. **Cost, diagnostic honesty, stopping.** Construction uses only public orbit poles/weights and `O(m)` coefficients; no `n`-point label-orbit table or hidden preprocessing is used by the proposed construction. The script's full-orbit (`O(nm)` per variant) evaluation is explicitly labelled diagnostic known-label work, not an algorithm budget. The note and output explicitly disclaim any `O(n^{1/3})`, subpower, or ECDLP claim; the “abandon this family” stopping verdict is consistent with the null data. Statistical caution: 99 random-pole / 999 permutation controls have limited tail resolution, only 11 controls/cell in the sweep, and non-significance is not proof of universal impossibility (which §5 acknowledges).

## Errors / corrections required

1. **Missing `y_u` in weighted residue statement (§1.1, line 46).** `f_w=y W/H` has residue `±y_u w_u` in local parameter `s=x−x_u`, not `±w_u`. Nonzero pole condition and `D` formula are unchanged because `y_u≠0`.
2. **Wrong `T1009 (selected)` summary cells in §4.4 table (line 248).** Actual rows give:
   - `avgR` range `0.93–1.01` (`H'/H` has `1.01`), not `0.93–1.00`;
   - `maxR` range `5–10` vs `2D=20–40` (`H'/H` has `maxR=5`; `y(H'/H)^2` has `maxR=10`), not `8 vs 2D=20–40`;
   - `sat_frac` range `0.0235–0.0504` (`H'/H` has `0.0504`), not `0.0235–0.0483`.
3. **Wrong weighted-variant `C/n` range in §4.1 prose (line 203).** `w=j,1/j,j^2,χ(j)` actually span `0.692–1.050` (`T101 w=χ(j)` has `C/n=0.692`), not `0.696–1.050`.
4. **Ceiling `C/(nD)<4` overgeneralized to small controls (abstract line 17).** The proved bound is `C/(nD)≤2Q(n−1)/n`; `<4` holds when `Q=2` (primary curves and `E11_13`,`E23_31`). `E17_11` has `Q=3`, so its bound is `2·3·10/11≈5.455`, not `<4`. Observed values (max `0.6452`) are still far below both bounds.
5. **Identity ranges in the abstract/§4.4 are primary-only, not control-wide.** Including the three small control curves gives identity `avgR` `0–1.318` (`E17_11` can have zero collisions; `E23_31 xH'/H` has `1.318`), `sat_frac` `0–0.3295` (same `D=2` case), and `maxR` `0–6`. The stated `avgR≈0.76–1.26` and `sat 0.024–0.134` describe the primary target-degree rows only; state that scope explicitly (the tiny `D=2` control is not evidence of scaling saturation).
6. **`zeta_for_p` / root-of-unity rule is misdescribed (§1.3, line 90).** The code loop `d*d<=phi` misses an odd prime divisor `q>sqrt(phi)` when `p−1=2q` (e.g. `p=23`, `p−1=22=2·11`), falling back to order `2` rather than the smallest odd prime divisor. Correct description: smallest odd prime divisor `≤sqrt(p−1)`, else order `4` if `4|(p−1)` else `2`. Primary fixtures are unaffected (`T101:q=5`, `T211:q=3`, `T1009:q=3`); `p=23` uses order `2`.
7. **Cost caveat for `ζ^j` weights (§3).** Computing/selecting `ζ` requires factoring `p−1` and finding a primitive root; the script's trial routines are not `O~(M)` worst-case unless `p−1` factorization and a root of unity are treated as one-time public curve constants. Everything else in the construction/batch-evaluation bound is standard (assuming fast polynomial multiplication/gcd for `O~(m)`; the toy's `O(m^2)` build is correctly disclosed). “`T` inversions (batched)” should read one inversion plus `O(T)` field multiplications.
8. **Minor output-transparency gap.** `orbit_pole_variants_output.txt` prints per-variant identity tables for `T101,T211` and selected `T1009`, but for the small controls prints only the summary line “all identities PASS” (the row-level `identity` data are computed but not formatted). Full control identity rows are not in the output as one might infer from §4.4; the assertions themselves do pass.

## Summary

Verified math, exact assertions, deterministic rerun, tables, tails, sweep, and stopping logic: **credible and reproducible**. Correct the residue formula, the three wrong `T1009` summary cells, the `0.692` lower weighted range, the `<4` ceiling overgeneralization, the control-scope identity ranges, the `ζ` rule description, and the `ζ^j` preprocessing cost caveat. No algorithmic subpower/`O(n^{1/3})` claim is present; the null/stopping conclusion stands on the audited evidence.
