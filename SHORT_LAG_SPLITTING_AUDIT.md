# Independent audit: short-lag splitting option

**Bottom line.** The main theorem is sound: the ordinary-difference argument proves `K <= sqrt(2 D n) + O((D n)^(1/4)+1)` under the stated nonconstant hypotheses, with no probability/monodromy input. The conditional power-saving exponent and the diagonal/monodromy caveats are correctly stated; no `O(n^(1/3))` claim is made. The diagnostics reproduce exactly, apart from timing. The defects are non-fatal exposition/numerical overstatements: `1.143` is only a 36-sample maximum, not a uniform error constant; the "any `H=o(n)`" sentence is too broad; and a few candidate-family prose statistics are misstated.

## Verified

- **Nonvanishing and zero bound.** For `g_h(P)=f(P+[h]G)-f(P)-h`:
  - `p!=n`, `h mod p!=0`: if `g_h=0`, iterating the translation `n` times gives `n h=0` in `F_p`, impossible.
  - `p!=n`, `h mod p=0`: invariance under the nonzero `n`-torsion point `T` descends through the separable degree-`n` isogeny `E -> E/<T>`; nonconstant `g` on the elliptic quotient has degree at least `2`, so `D=n deg(g)>=2n`, contradicting `D<2n`.
  - `n=p`: `1<=h<=p-1`; if `g_h=0`, then `f(P+T)-f(P)=h` has no poles, so `(f)_infty` is translation-invariant under the order-`p` subgroup. Orbits are free of size `p`, hence `p|D`, contradicting `D<n`.
  - `(g_h)_infty <= (f)_infty + (f)_infty` translated, of degree `<=2D`; a nonzero principal divisor on genus 1 has zero degree equal to pole degree, so `r(h)<=2D`. Pole cancellation only strengthens this.
- **Additive inequality.** `sum_s c_s=KH`; splitting coincident pairs by `a=a'` and `|a-a'|=h` gives exactly
  `sum_s c_s^2 = KH + 2 sum_{h=1}^{H-1}(H-h)r(h)`.
  Cauchy-Schwarz over the `N=n+H-1` possible sums gives (2.1), and `2 sum (H-h) r(h) <= 2(2D)H(H-1)/2 = 2DH(H-1)`. Correct.
- **Choice of `H`.** With `L=n^(3/4)D^(-1/4)`, `H=ceil(L)`, `M=(Dn)^(1/4)=n/L`, the proof's `alpha<=M+1`, `beta<=2D(n+L+1)`, quadratic root (2.5), and expansion of `sqrt(2D(n+L+1))` correctly yield (2.2). `2<=H<=n` does hold for `n>=2`, `D>=2`, `D<2n`. At `D=n^(1/3)`: `sqrt(2)n^(2/3)+O(n^(1/3))`, and at `D=n^(1/3)`, `H*=Theta(n^(2/3))`, `H*D=Theta(n)`.
- **Saturation and Abel.** If `r(h)=2D`, the `2D` rational zeros exhaust the zero divisor, all simple, and the pole divisor has full degree `2D` with no cancellation. Its Abel sum is the sum of `D[O]`-type poles and their translates: with `(f)_infty` sum `[s_f]G`, it is `[2s_f-Dh]G`. Hence `sum_{k in B_h} k == 2s_f-Dh (mod n)`; for `f in L(D[O])`, `s_f=0`, giving `sum_{B_h}k == -Dh (mod n)`. Sign and translation direction are correct. The document is honest that the finite search has zero saturated cases, so the congruence is proved but not exercised empirically (`Abel sat checks=0` in the output).
- **Near-extremal and difference-set comments.** For `K=(1-o(1))sqrt(2Dn)` at `H=H*`, the `KH` term is lower order than the main term, forcing `2 sum(H-h)r(h)=(1-o(1))2DH(H-1)`; the degree of near-saturation is correctly described as necessary/rigidity, not an impossibility proof. A cyclic `(n,K,2D)` difference set has `r_ord(h)+r_ord(n-h)=2D`, hence average ordinary count `D`, not `2D`. Correct.
- **Conditional saving.** From `mean z(h)<=C D^(1-delta)` and `r(h)<=z(h)`, inserting into (2.1) correctly gives `K=O(sqrt(nD^(1-delta))+(Dn)^(1/4)+1)`; at `D=n^(1/3)`, `K=O(n^(2/3-delta/6)+n^(1/3))`, tending to `O(n^(1/2))` at `delta=1`, not `O(n^(1/3))`. The exceptional-lag condition `#exceptions=o(H D^(-delta))` is consistent. The independent-`c` average and lack of control over the diagonal `h -> ([h]G,h mod p)` are correctly identified; the caveat is not overclaimed.
- **Diagnostics reproduced.** Re-run took `0.64 s` (stored output `0.81 s`; all substantive lines identical; only timing lines differ).
  - Convolution identity: `8924` checks, `0` mismatches (exhaustive `n=7,11`, `H=2..5`, plus 300 random).
  - Quadratic check: `36` pairs, max normalized excess `1.1427` at `(n,D,H)=(10007,8,595)` (`K_quad=420.503`, `sqrt(2Dn)=400.140`, denominator `17.821`). Matches `<=1.143` for these 36 pairs only (see correction).
  - Exhaustive `L(D[O])`: `16060+2340+5168+12650=36,218` nonconstant coefficient instances; all table values `K` reproduce; `max r_ord` is `4` on E11_13 (attained at `D_actual=4`, so not saturation), `3` on the other three; `0` saturation events, `0` inequality failures; max short-lag weight ratio `0.4500` on E11_13 (`0.3393,0.3095,0.2815` elsewhere); constant maximum `2`.
  - Candidate families: `39/39/22` functions, `2457/2457/1386` function-lags; overall `mean z=1.140/1.115/1.030`, uniform-`c` control `1.030/1.062/1.000`, ratios `1.107/1.050/1.030`, max `z=6/8/8`, max `r=3/2/2`, zero `r=2D` events and zero inequality failures. Dyadic tables and per-`D` numbers match output. Total-zero saturation `z=2D` does occur (`28/17/7` cases), but never `r=2D`; no contradiction. An independent Laurent-series check at simultaneous poles of the orbit-pole candidates found no missed zeros in `z`.
- **Cost/streaming/sample.** `soft-O(D)` per lag, `soft-O(HD)` all lags, `O(D)` workspace for one lag, `soft-O(tD)` for `t` sampled lags, versus `O(n)` per direct lag scan (`O(Hn)` all) are reasonable under fast polynomial arithmetic/randomized root-finding over `F_p`. At `D=n^(1/3)`, `H*D=n`, so exhaustive short-lag algebraic testing is `soft-O(n)`, not `n^(1/3+o(1))`.

## Errors / corrections

1. **`1.143` is not a uniform error constant (main numerical overclaim if read globally).** It is only the maximum over the 36 tested pairs. The normalized quadratic excess tends to `(1+sqrt(2))/2 = 1.2071...` as `M=(Dn)^(1/4)->infinity` for fixed `D`; e.g. it is `1.1856` at `(n,D)=(1,000,003,2)` and `1.2024` at `(10^8,10)`. The proof as displayed yields an explicit crude constant `C=2` (using `K_quad<=alpha+sqrt(beta)`), not `1.143`. Keep `1.143` labelled as an empirical maximum over 36 pairs; do not call it the proof/global constant.
2. **"Leading constant is independent of any `H=o(n)`" is too broad.** One also needs `H->infinity` and `alpha=n/H=o(sqrt(Dn))`, equivalently `H >> sqrt(n/D)` (at `D=n^(1/3)`, `H >> n^(1/3)`). For example `H=n^(0.2)` at `D=n^(1/3)` gives `K_quad~n^0.8`, not `sqrt(2)n^(2/3)+O(n^(1/3))`. The chosen `H=n^(3/4)D^(-1/4)` is the correct balance; only the sentence asserting independence for every `H=o(n)` should be narrowed.
3. **Candidate prose statistics.**
   - "known best / Mobius ... mean `z` `1.29-1.52`": actual four-function range is `1.11-1.52` (`T211` Mobius `1.111`, `T101` known-best `1.294`, `T101` Mobius `1.381`, `T211` known-best `1.524`).
   - "max `r` `2-3`" for those known-best/Mobius functions: actual max is `2`; the overall candidate max `3` comes from `T101` interpolation functions.
   - Ratio `mean_z/control` "1.03-1.24": actual overall fixture ratios are `1.03-1.11` (`1.107, 1.050, 1.030`); per-family ratios are `0.95-1.43` (`T101 0.99-1.30`, `T211 0.98-1.43`, `T1009 0.95-1.15`). `1.03-1.24` matches neither complete range.
4. **Small-case wording around constants.** The statement "`#E(F_p)<2p` for `p>=7`" excludes `p=5` (still `p>3`); the constant bound `K<=2` remains true for `p=5` because `#E(F_5)<=10=2p`. Also, the `h mod p=0` nonvanishing proof does not "cover the zero constant case": for constant `f`, `g_h=0` when `h mod p=0`, and the contradiction `D>=2n` uses nonconstancy. Constants must remain separately excluded as lines 45-48 do; delete/clarify the "zero constant" remark.
5. **Stopping-rule phrasing.** "Error/exceptional-lag contributions below the `H D` scale" is ambiguous: one exceptional lag contributes `O(HD)` to the weighted sum, while the main weighted-sum scale is `H^2 D^(1-delta)` (section 4 correctly states `#exceptions=o(H D^(-delta))`). The stopping rule is conservative advice, not a theorem; state the comparison scale explicitly.
6. **Minor code/definition notes.** `ell(k)=k mod p` on `Z/n` is only well-defined using the canonical representatives `0,...,n-1`, which the proof and code do use; state this explicitly. The assertion `vals[2] <= min(vals)+1e-9 or True` is vacuous (`or True`), so the "local optimization" check is not actually performed or used; no document claim depends on it. `sat_events` is capped at 12 for printing, though `max_sat_per_func=0` confirms none occurred here.

## Summary

| Item | Verdict |
|---|---|
| Theorem `K <= sqrt(2Dn)+O((Dn)^(1/4)+1)` | Proved, hypotheses and small-case range correct |
| Nonvanishing, `r(h)<=2D`, convolution, quadratic, `H` optimization | Correct |
| Simultaneous saturation / Abel congruence | Proof correct; empirically unexercised (0 saturated lags) |
| Conditional exponent `n^(2/3-delta/6)` | Correct; `delta=1` gives `n^(1/2)`, no `n^(1/3)` claim |
| Coupled graph/monodromy caveat | Correctly and repeatedly stated |
| Diagnostics `8924`, `36,218`, candidate tables, ~0.6 s rerun | Reproduced (0.64 s); exact matches |
| `1.143` error constant | Empirical 36-pair max only, **not uniform** (limit `1.2071...`; proof gives `C=2`) |
| Candidate prose ranges, `H=o(n)` sentence, constants/stopping wording | Minor corrections listed above |

No fatal mathematical error or hidden `O(n^(1/3))`/algorithmic claim found; the option is a valid constant-factor theorem and rejection diagnostic, not an exponent improvement.
