# C11_EXTRAPOLATION_AUDIT.md

Independent audit of `C11_EXTRAPOLATION_OPTION.md`, `c11_extrapolation_toy.py`,
`c11_extrapolation_output.txt`, and RESEARCH_LOG Sec. 376 against the Zhang
TeX sources in `temp/opencode/zhang_tex\`
(`windows.tex`, `arithmetic.tex`, `tate.tex`, `shells.tex`, `cost.tex`).

**Overall verdict:** The central claim is sound and materially supported:
the adaptive conformal circle construction gives rigorous node/precision
and inner-table reductions (630-1016x in nodes, 1494-1547x in outer
extrapolation precision, 288-469x / 404-423x against the slack-normalised
baseline) at the three ledger points, with no leading-exponent, ECDLP,
Turing-clock, or `O(n^(1/3))` claim. The main proof (Lemma 1 + Theorem 2 +
rational-node circle bound) is valid after minor constant bookkeeping. The
note has several correctable errors/overstatements, the most substantive
being wrong Chebyshev weight bounds (13)-(14) and underestimated Chebyshev
`P`/`log2W` entries, an incorrect `R0(1/4096)` value, and a false "limited
only by 80-digit working precision" empirical remark. None of these alters
the circle-row reductions or the verdict.

Script rerun: Python 3.13.14 + mpmath 1.3.0, 188 lines identical to the
stored output except runtime (rerun 1.969 s vs stored 1.785 s; expected
~1.8 s). All exact rational checks and tables reproduced.

---

## 1. Source extraction (§9 constants) - PASS

Checked against `windows.tex` lines 76-112, 116, 142-150, 169-171:

- `H(eps)` analytic for `Re eps > -1/8`, `|H(eps)| <= 2^{b+5d}` (line 102).
  Also verified from `|f_i(x)| <= 2^5 e^{-pi x^2/4}` that the displayed bound
  actually gives analyticity on the larger half-plane `Re eps > -1/4` with the
  same bound; `-1/8` is conservative as the note says.
- `Lambda0 = M+b+5d+ceil(log2 N_G)+32`, `l0=1024 Lambda0`,
  `eps_j=2+j/(64 l0)`, `0<=j<=l0`, `N=l0+1` (lines 104-106).
- Cauchy circle centre 2 radius `2+1/16=33/16`; max node `129/64`, min
  contour-node distance `33/16-1/64=131/64`, ratio `129/131`, prefactor
  `(33/16)/(1/16)=33`; error `<=33*2^{b+5d}(129/131)^{l0+1}`. Verified.
- Weight bound: numerator `<= (129/64)^{l0}`, denominator
  `(64 l0)^{-l0} j!(l0-j)!`, sum gives `(258 l0)^{l0}/l0! < (258e)^{l0}
  < 2^{10 l0}` using `log2(258e)=9.4539...`; verified.
- `P=16 l0` gives propagation error `<=2^{10l0}2^{-16l0}=2^{-6l0}`;
  verified. `R=P+b+20d+32`, `D=8R`, `J=8R^2`, `B2=2^b(8J)^d`,
  `l1=8(P+ceil log2 B2+32)`, `A1=64J+4l1`, `P_j=A1+j` match lines 116,
  143-144. Script inner-ledger arithmetic matches these formulas (checked
  all three scenarios).

Minor: the note's line reference "windows.tex line 142" is `B2` (line 143
starts the block); immaterial. Script `[1]` inequality check over
`Lambda0=32..4096` is valid but only tests b+5d=`Lambda0-32`; the analytic
bound `log2 33 + b+5d + N log2(129/131)` is decreasing in b+5d and N, so
the worst case is indeed b+5d maximal (`<=Lambda0-32`).

---

## 2. Safe-region extension (Lemma 1) - VALID, threshold arithmetic needs correction

The complex-node extension is sound:

- On real `x`, `|e^{-pi eps x^2}|=e^{-pi Re(eps) x^2}`. On `|x|<=R` the
  paper's Poisson/truncation error is multiplied by a factor `<=1`; the
  `32R e^{-pi R^2}` bound is independent of `eps` and `<<2^{-2R}` for
  `R>=R0>=8`.
- Outside `|x|>R`, `|F(x)-F(y)|<=1` and `|F(x,y)|<=2` give
  `3 e^{-pi sigma R^2} < 2^{-2R}` precisely when
  `pi sigma R^2/ln 2 > 2R + log2 3 + 2`, i.e. condition (1). Verified.
- Product replacement with the other factors bounded by `2^5` costs
  `<<2^{-P-6}`. The short-box/reciprocity algebra and t-interpolation are
  independent of `eps`. For complex `eps=eps_R+i eps_I`, the real quadratic
  part is `G+eps_R sum x_i^2 >= G` (PSD order), so mass `<=2^b`; the inverse
  spectral bound is no worse (`lambda_min` increases; row-sum wording is
  heuristic but the polynomial inverse bound holds from rational
  determinant/spectral bounds). The imaginary part
  `exp(-pi i eps_I sum x_i^2) = e(Q')` is a rational quadratic phase when
  `eps_I` is rational; data bit lengths grow by `O(log denominator)`.
- Lemma 1 as an existence statement is therefore valid with
  `R=max(P+b+20d+32,R0(sigma))`.

**Numerical threshold errors in the note/script:**

Exact evaluation of (1) gives:
`R0(1/256)=115`, `R0(1/1024)=454`, `R0(1/4096)=1810`,
`R0(1/16384)=7232`.
The note says `R0(1/1024)<=455` (true) but `R0(1/4096)<=1807` (false;
should be 1810). Section 5.4 repeats `R>=1807` (should be 1810; J inflation
`(1810/707)^2=6.55` vs quoted ~6.5, still valid). Script `[3]` and `[4]`
use `0.441/sigma` (`451.6`, `1806.3`, `7225.3`) as the threshold; this is
strictly below the true root because
`R0 = 0.44127.../sigma + ~1.8 + O(sigma)`. The active flag "1807" should be
~1810. However, all actual chosen `R` values are safely above the true
threshold:
`R=769` (Lambda0=64), `2910` (256), `11437` (1024), vs `R0=454,1810,7232`.
Thus no ledger number or conclusion changes. The note's derivation
"`0.441/sigma <=0.882 R_low<R` so (1) is automatic" needs the `+O(1)`
correction; the actual inequality `R0 < 0.89 R_low` holds with wide margin
at all three points. Script print string `[3]` also says `+log2(3)+1`
while the note's (1) says `+log2(3)+2`; cosmetic.

---

## 3. Conformal circle theorem and rational nodes - MAIN PROOF VALID

Map `w=z/(z+2a)`, `a=1/8`, `z=2aw/(1-w)=w/(4(1-w))`:

- Verified `Re z + a = a(1-|w|^2)/|1-w|^2`, so `Re z>-a` maps exactly to
  `|w|<1`; boundary `Re z=-a` maps to `|w|=1`. Target `z=0` maps to
  `w=0` (not infinity). The map's pole `z=-2a=-1/4` (outside the supplied
  half-plane; on the boundary of the larger `Re z>-1/4` domain) maps to
  `w=infinity`; `z=infinity` maps to `w=1` on the unit circle. Hence no
  map poles inside the unit disk; `g(w)=H(z(w))` is analytic on `|w|<1`,
  `|g|<=B=2^{b+5d}`, `g(0)=H(0)`. Verified.
- Safe region `Re z>=sigma` maps to the closed horodisk tangent to `|w|=1`
  at 1 with leftmost point `w1=sigma/(sigma+2a)`. The circle centre
  `d=(1+theta)w1`, radius `rho=theta w1` is internally tangent at `w1`
  and lies in `|w|<1` iff `(1+2theta)w1<1`.
- For ideal N-even roots, `Omega(w)=(w-d)^N-rho^N`; on `|w|=1`,
  `|Omega(w)| >= (1-d-rho)^N`; `|Omega(0)|=d^N-rho^N<=d^N` only uses
  N even. Cauchy remainder formula gives `|g(0)-P(0)|<=B q^N` with
  `q=d/(1-d-rho)` (5). Weight formula
  `L_j(0)=Omega(0)/((-w_j)Omega'(w_j))`, `|Omega'|=N rho^{N-1}`,
  `|w_j|>=d-rho=w1` gives the stated
  `(1+theta)((1+theta)/theta)^{N-1}` (6). No sign/constant error found.

**Small statement gaps to fix:**

1. The theorem should also require `q<1`, i.e. `(2+3theta)w1<1`; the stated
   `(1+2theta)w1<1` only ensures the circle is inside the disk. The chosen
   presets satisfy it strongly (`(2+6)/257=8/257<1`, etc.), so no numerical
   effect.
2. Rational-node certification (8): the proof sketch is defensible but
   constants need tightening. With "within eta in each coordinate",
   Euclidean perturbation is `<=sqrt(2) eta`, so the product relative
   change exponent is `<=sqrt(2) e-3`, not `<=e-3`; the claimed
   `e^{0.001}` intermediate bound is technically false as written. Also
   the derivative perturb factor `e^{0.01}` requires the bound
   `sum_{k!=j} 1/|w_j*-w_k*| = O(N log N/rho)` with an explicit constant;
   checked numerically worst at N=8: perturb exponent ~`3e-5`, so
   `e^{0.01}` is safe for all N>=8. Final `e^{0.02}` error and `e^{0.03}`
   weight factors still hold with slack. More cleanly, define eta as
   Euclidean distance or increase `q_w` by one bit.
3. Formula (10) and N selection ignore the `e^{0.02}` / `e^{0.03}` rational
   factors from (8); correctly `N >= (K+b+5d+0.02/ln2)/kappa` and
   `P=K+ceil((N-1)lambda+log2(1+theta)+0.03/ln2)`. At the three ledger
   points the even-N error slack is 4.8/14.2/6.8 bits and the P ceilings
   are unchanged (`ceil(log2W)` same after +0.043), so the reported
   N/P values are unaffected.
4. Script implementation vs theorem: `make_nodes('circle')` uses radius
   `rho`, not the shrunk `rho_N=rho(1-1/(100N))`, and puts the
   `j=N/2` node exactly at `w1` (tangent boundary), with other nodes
   obtained via `mpmath` floats then rational rounding (not certified
   interval sin/cos). For N=8,12,16 I verified all exact nodes still have
   `|w|<1` and `Re z>=1/1024`; therefore the script's exact rational
   `w_exact_triangle_bound` is genuinely rigorous for those rational
   nodes, and the empirical tests are valid. But the script does not
   literally implement the `rho_N` certified construction of (8), and the
   interval-enclosure generation is asserted, not implemented in code.

Choices `a=1/8`, `theta=2`, `K=10 Lambda0`:

- All valid. `a=1/8` matches the supplied `-1/8` boundary; note that the
  own larger-domain argument (`Re eps>-1/4`) would justify `a=1/4`, giving
  `w1` twice as large and a modest further gain, so `a=1/8` is
  conservative, not optimal.
- `theta=2` is valid (`q=1/84`, `rho/d=2/3`) but not proved optimal: in the
  note's own sweep at fixed sigma, `P` decreases through `theta=3`
  (e.g. Lambda0=64: `P=736,715,702,689` for theta 1,1.5,2,3), and the
  heuristic `N R0^2` is minimal at theta=1.5 in all three scenarios (not
  2 or 3). Wording "optimal relative radius theta=2" is an overclaim;
  "chosen/balanced" is accurate.
- `K=10 Lambda0` is the paper's stated extrapolation error target and is
  conservative relative to the final `2^{-M}` need; valid apples-to-apples
  choice.

---

## 4. Reduction numbers and comparison tables

**Adaptive circle ledger: independently verified.** Exact rational
evaluation gives:
`N=104,P=702,log2W=61.836,err=-644.80` (Lambda0=64);
`N=318,P=2748,log2W=187.018,err=-2574.19` (256);
`N=1032,P=10845,log2W=604.681,err=-10246.86` (1024).
Reduction factors vs paper: nodes `630.2x,824.4x,1016.1x`; precision
`1493.7x,1526.3x,1547.0x`; vs minimal baseline nodes
`288.1x,377.6x,469.1x`, precision `404.4x,414.0x,423.0x`. All match the
note. Including the 0.03-bit rational constant adds 0.029/0.043 bits and
does not change inequalities or ceilings.

**Baseline-minimal error column minor misreport:** script prints
`log2(err_bound) = -K-1` hardcoded for the "Zhang minimal N" rows, whereas
the actual bound is `-640.0067`, `-2560.021`, `-10240.005` (table shows
`-641`, `-2561`, `-10241`, one bit too negative). Also the script's
weight precision uses `N` rather than `l0=N-1` in `(258e)^N` (conservative
by ~9.5 bits). No effect on claims.

**Chebyshev (13)-(14) weight bounds are WRONG.** The derivation
`sum_j |L_j(0)| = |Omega(0)| sum_j 1/(|node_j||Omega'(node_j)|)` omits
`1/|node_j|`. It is not valid to replace the average of `1/|node_j|` by
1: all nodes lie in `[sigma,z_R]` or `[w1,wR]` with `|node_j|` as small
as `sigma=1/1024` or `w1=1/257`. The script's own exact N=8 weights
violate (13)-(14): conformal Cheb l1 `=2^9.16` while RHS of (14) is
`2^3.10`; direct Cheb l1 `=2^9.07` while RHS of (13) is `2^1.04`.
Correct rigorous bounds are
`sum|L_j(0)| <= (h/(2 sigma))(rho_z^N+rho_z^{-N})` (direct z) and
`<= (h_w/(2 w1))(rho_z^N+rho_z^{-N})` (conformal w), or the sharper
`(h/(2N))(rho_z^N+rho_z^{-N}) sum_j 1/|node_j|`.
Consequently script `cheb_metrics` underestimates Chebyshev weights and
`P` (by `log2(1024)=10` bits in z, `log2(257)=8.006` bits in w, due to
fixed `sigma=1/1024`). Corrected table entries (error bounds unchanged):

| Scenario | Method | N | P note | P correct | log2W note | log2W correct |
|---|---:|---:|---:|---:|---:|---:|
| 64 | Cheb real z | 118 | 793 | 803 | 152.4 | 162.4 |
| 64 | Conformal Cheb w | 100 | 771 | 779 | 130.8 | 138.8 |
| 256 | Cheb real z | 473 | 3201 | 3211 | 640.8 | 650.8 |
| 256 | Conformal Cheb w | 404 | 3113 | 3121 | 552.9 | 560.9 |
| 1024 | Cheb real z | 1908 | 12856 | 12866 | 2615.2 | 2625.2 |
| 1024 | Conformal Cheb w | 1628 | 12493 | 12501 | 2252.4 | 2260.5 |

The Cheb error-bound formulas and N values are fine; the P ratios change
negligibly (~0.00068 vs 0.00067), and the circle optimization is
unaffected. But the claim "all numbers below are exact formula evaluations"
and "proved (uniform) ... (13)-(14)" must be corrected (or Cheb rows
labelled non-rigorous/heuristic as written).

Pareto wording: output `[3]` shows P variation at sigma=2^-10 is about
+4.9%/-2.1% (not "at most +-3%"), and N variation is about +-7.7%
(okay as "+-8%"). The proxy `N*R0^2` minimum is at theta=1.5, not "theta=2
or 3 within <3%" (theta=3 is ~3.6% above minimum in the 1024 scenario).
Minor wording correction recommended.

---

## 5. Empirical Gaussian tests and boundary probes - separated, but overclaims

- The four Gaussian sums match the `windows.tex` form with `s=1`:
  `H(eps)=sum_z e^{-pi G(z)}e(Q(z)) prod_i (F(x_i)-F(y_i))e^{-pi eps x_i^2}`
  and `F=erf(sqrt(pi)x)/2`. Node families, exact rational Lagrange weights
  at 0, `w=z/(z+2a)` mapping for w-families, and `mpmath dps=80` are
  implemented consistently. Script rerun reproduces all table entries.
- Empirical tests are explicitly labelled experiment-only in §§2.4, 4 and
  script comments; rigorous small-N columns use exact rational
  `w_exact_triangle_bound` and paper baseline bound, properly separated
  from measured errors. Rational weight sums equal 1 exactly for every
  family/N (exact `Fraction` arithmetic). Near-boundary inner functions
  `g_r`, `B_0.3 g_r` were checked: pole `w=-1/r` maps to
  `z=-2a/(1+r)->-1/8`; `|g_r|=1` on `|w|=1`; printed errors match the note
  (e.g. product N=16 baseline `0.0619,0.0914,0.0947,0.0947`, circle
  `4.16e-33,1.70e-33,1.97e-35,1.99e-37`).
- **False empirical claim:** "the optimized circle achieves
  machine-displayed errors limited only by 80-digit working precision at
  N=16" is wrong. Errors are `1e-34` to `1e-58` at N=16, far above the
  80-digit (~`1e-80`) floor; circle errors are close to the rigorous
  `84^{-16}~2e-31` rate/function smoothness, not precision-limited.
  Correct to "well below the uniform bound; not used as proof".
- "Baseline's weights ... cause of its poor stability": baseline empirical
  errors still decrease with N; the issue is conditioning/cancellation in
  finite precision, not observed instability under exact/80-digit
  arithmetic. Reword.
- "exact truncated sum checked by tail decay": script prints only a mass
  ratio for `d2_sharp_complex`; it does not compute/print a tail bound for
  the other families. Analytic tail estimates make the truncation
  negligible (especially due to the `f_i` Gaussian decay), but the claim
  is not implemented in the output; add a tail check or drop "checked".
- "Boundary probe ... no failure ... occurs": observed in these probes;
  keep experiment language (rigorous theorem separately covers all bounded
  analytic functions).

---

## 6. Cost ledger completeness

- Script `[4]` inner-ledger arithmetic verified (R,J,l1,A1,log2W2 match
  windows lines 116,143-149 for paper and adaptive entries). Ratios:
  J ~`1.9-2.2e6`, A1 ~`1.9-2.2e6`, l1 ~`1.35-1.46e3`, log2W2 ~`2.3e3`.
  The note's "10^3-10^6" ranges are loose but not false; quote the actual
  factors for clarity. `R` uses `P+b+20d+32` at ledger points and exceeds
  true `R0(sigma)` in all cases.
- **P is not the total inner precision.** The short-box sum requests
  accuracy `2^{-P-12-ceil(log2 W2)}` (windows line 167), and
  `log2 W2` (`1.81e5, 7.74e5, 3.40e6` bits adaptive; `4.20e8, 1.81e9,
  7.79e9` paper) dominates `P=702,2748,10845` by 1-3 orders of magnitude.
  Calling extrapolation `P` the "dominant precision parameter" overstates
  its magnitude; it is the driver of `l1` and `W2`. The saving is not
  erased: total short-box precision shrinks ~2.3e3x (similar/larger than
  the quoted P factor), and the note does report `log2W2` separately.
- **Bit-length accounting understated/misleading in §5:** the script `[7]`
  "max node coord bits" counts w-dyadic bits (53-54 at N=8,12,16), not
  exact z-coordinate rational bit lengths, which are ~`2 q_w` (verified
  exact: 105-108 bits at N=8,12,16 for circle; ledger z coordinates
  ~110-126 bits, not the stated 39-63-bit dyadics). Also `q_w` "proof
  criterion 42-58" is higher than the direct `eta` requirement
  (~35-46 bits at ledger N), and script's `+40` margin makes its 55/59/63
  q_w values conservative. Still `O(log Lambda0)` bits, negligible vs
  P and log2W2, so no conclusion changes.
- Exact rational weight construction: per-weight bit lengths are as
  reported for small N/w-coordinates; common-denominator/accumulator and
  weight-times-value arithmetic costs are not quantified, only argued
  polynomial. For ledger N~1e3 adaptive weights (~77k bits max component
  estimate) are still vastly smaller than baseline (~1.5e7-2.8e7 bits per
  weight at N~1e5-1e6); even product/common-denominator bit lengths
  remain polynomially smaller, so this does not erase the saving, but the
  ledger is an estimate rather than a full operation/bit ledger.
- Rational certified node generation via interval sin/cos/pi is asserted
  as `O(N)` high-precision operations; script uses non-certified mpmath
  floats for construction (only the resulting rational nodes' exact
  weights/triangle bound are rigorous). Cost still negligible.
- Outer cost model (`cost.tex`, `arithmetic.tex`, `tate.tex`,
  `shells.tex`): all untouched `SM`, `Y^8/Y^10`, `n^{d/2}`, `N_G`, etc.
  factors and the final leading `2^{O(s+d loglog(n+4))} n^{O(1)}` bound
  remain. The saving is confined to the per-group §9 extrapolation and
  inner Gaussian-sum subcost; it is not a total-runtime/ECDLP factor.
  Note's caveat says this, but the headline "material reduction confirmed"
  should remain explicitly scoped to the extrapolation/inner ledger.

---

## 7. Required corrections / overclaim flags

1. Fix Chebyshev weight bounds (13)-(14) and recompute Chebyshev P/log2W
   rows (add `1/sigma` resp. `1/w1` factor); otherwise label those rows not
   rigorous.
2. Fix `R0(1/4096)=1810` (not `<=1807`), script active threshold values,
   and the `+O(1)` step in the adaptive threshold argument; update §5.4
   accordingly. Ledger R values still satisfy Lemma 1.
3. Add `(2+3theta)w1<1` (q<1), propagate the `e^{0.02}/e^{0.03}` rational
   constants into (10)/N in general, and fix the coordinate-rounding
   `sqrt(2)` / `e^{0.001}` wording.
4. Correct "at most +-3%" P sweep, "optimal theta=2" claim, "limited only
   by 80-digit precision", "tail decay checked", and "poor stability"
   wording; scope "proved" away from the broken (13)-(14) and from
   empirical probes.
5. Cost ledger: acknowledge `P+12+ceil log2W2` total inner precision,
   z-coordinate bit lengths ~`2 q_w`, non-certified script node generation,
   and that outer cost-model factors can dominate total runtime. None of
   these erases the central ~10^3 reduction.

No `O(n^(1/3))`, ECDLP speed-up, or Turing-clock leading-exponent claim is
made in the note or script; RESEARCH_LOG Sec. 376 accurately summarizes the
work subject to the corrections above.
