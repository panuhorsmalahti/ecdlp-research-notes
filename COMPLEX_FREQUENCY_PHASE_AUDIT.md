# Adversarial audit: `COMPLEX_FREQUENCY_PHASE_OPTION.md`

**Scope.** Read-only audit of `COMPLEX_FREQUENCY_PHASE_OPTION.md`,
`complex_frequency_phase_toy.py`, `complex_frequency_phase_output.txt`.
Re-ran the script; independently rebuilt every polynomial/feature and checked
all spectra (including all frequencies of all 160 controls); re-derived the
estimator, character-sum and unwrapping arguments. Only this audit file was
created; no existing source/output was edited.

**Bottom line.** The core mathematics is correct and the negative result for
the tested feature families is solid. The re-run reproduces the recorded
output exactly except the timing line (stored 1.71 s; re-run 1.75 s internal,
2.32 s wall). Fixtures, polynomial construction, tables, medians, slopes,
K-S bound, shift identity, RMSE ratios, and the 12/12, 12/12, 8/8 decoder
counts all verify. The conditional mechanism is sound as a conditional
statement, the tested features have no coherence, and the note correctly
leaves existence of a coherent public feature open with no `O(n^{1/3})` claim.
Four defects should be corrected: an undercount of adaptive samples (one
target mean omitted), an inadmissible "planted feature" that is not bounded
by 1, a reciprocal typo in the sample-budget formula, and a wrong printed
fixed-`D` hypothesis slope (`+0.167` instead of `+1/3`). Two wording points
below should also be tightened. None changes the verdict or tables.

---

## 1. Verified correct

- **Fixtures.** All ten `(p,a,b,n,G)` satisfy primality of `p,n`,
  nonsingularity, the curve equation, `[n]G=O`, and direct point count
  `#E(F_p)=n`; `M=floor(n^{1/3}/2)=2..20`, `D=2M+1=5..41`. All are ordinary
  prime-order prime-field curves.
- **Features and numerator/denominator.** `x` has pole degree 2, `y` has
  pole degree 3. For every fixture and each of `lin, quad, unif, invj`,
  independent polynomial reconstruction reproduces `H` (degree `M`) and `A`
  (degree `M-1`) from `H=prod(X-x_j)` and `A=sum w_j H/(X-x_j)`;
  `H(x_j)=0`, `A(x_j)=w_j H'(x_j)`, all weights and `sum w_j` are nonzero
  mod `p`, the pole divisor is exactly the `2M` points `±[j]G` plus `O`
  (simple pole at `O`), support is exactly `n-D`, and
  `y A(x)/H(x)=y sum_j w_j/(x-x_j)` at **all** nonpole orbit points (the
  script checked sampled points; all pass).
- **Controls.** Eight `RW` (random weights on the same poles) and eight `RP`
  (random half-orbit pole set `J` with weights `j`) per fixture, 160 total;
  all weights sums are nonzero mod `p`. The script computes only `xi=0,1`
  for controls. An independent full FFT of every control confirms the bound
  at every frequency: control `max_freq R/R_KS=0.0620..0.3291`, far below 1.
- **K-S bound and `D` threshold.** Kohel-Shparlinski (ANTS 2000, Thm 1/Cor 1)
  gives `|sum_{f(P) finite} omega(P) e_p(f(P))| <= 2 D sqrt(p)` with
  `D=deg(f)_infty` (total pole degree; for `x,y` the sharper single-pole
  constants `3 sqrt(p)` and `4 sqrt(p)` also hold, so the stated `2D` bound is
  valid, just not sharp). Hence `|mu_xi| <= 2D sqrt(p)/n` for every
  frequency including `xi=0`, and `R<=R_KS=2 sqrt(p/n)=1.928..2.021`.
  Combining with `|mu|>=n^{-1/6-o(1)}` correctly forces
  `D >= (1/2)n^{1/3-o(1)}` for `p~n`. At `D~n^{1/3}`, the hypothesis is
  `R~1`, a constant factor 2 below `R_KS~2`; random phases give
  `|mu|~0.886/sqrt(n)` and `R~0.886/D~n^{-1/3}`.
- **Measured tables.** All selected rows match the output. Independent
  full-precision reconstruction reproduces: 40 preregistered orbit-pole
  `R` values range `0.0001..0.3799`, median `0.0295`; 160 controls range
  `0.0001..0.3535`, median `0.0370`; raw `lin` on T64007 `|mu|=0.0071`,
  `R=0.0439` vs threshold `~0.98` (factor ~22). Slopes are exact:
  `log|mu|` slopes `x -0.4787, y -0.7860, lin -0.5696, quad -0.3741,
  unif -0.7911, invj -0.3274`; `R` slopes `lin -0.3840, quad -0.1885,
  unif -0.6055, invj -0.1418`; control median `|mu|` slopes `RW -0.5223`,
  `RP -0.5080`.
- **All-frequency K-S check.** Features' all-nonzero-frequency maxima plus
  `xi=0` and independent control full spectra give
  `max R/R_KS=0.4922..0.7226`, never above 1. The maximum at every fixture
  is attained by `x` (fixed `D=2`), at frequencies `38, 14, 658, ...,
  27886`; orbit-pole features/controls are much lower. Thus `0.492..0.723`
  is a valid ceiling check but is **not** evidence of orbit-pole coherence.
- **Shift identity and estimator.** The substitution `b=a+k mod n` proves
  `mu_xi(Q)=e^{2pi i xi k/n} mu_xi`. The script's `lin` check on all ten
  fixtures for `k in {1,7,37}` has max error `6.99e-17`. For uniform samples,
  `Var(hat mu)=(s-|mu|^2)/r <= 1/r`, `s=mean_a |F(P_a+Q)|^2 <= 1`; the
  theoretical RMSE `sqrt((s-|mu|^2)/r)` uses the actual support fraction
  `s=(n-D)/n` for `lin` and is exact. Observed RMSE/theory ratios
  `0.969..1.052` over 300 trials at `r=64..4096` confirm it.
- **Sample budget.** `r_req=(1-|mu|^2)/(2 eps^2 |mu|^2)` is a valid
  conservative per-mean target budget (using `s<=1`). Output values check:
  T101 `1432.4` (`13.39 n`, `301.7 n^{1/3}`), T211 `128759` (`567 n`),
  T64007 `988541` (`15.41 n`, `24693 n^{1/3}` vs hypothesis `~48.8`).
  Because the largest tested `|mu_1|` at any fixture is `0.1837`, every
  tested feature/control at `xi=1` needs many times `n` samples per mean.
- **Unwrapping diagnostics.** For the synthetic Gaussian model
  (`r0=ceil(128/|mu|^2)` per mean including the public reference), the
  ratio-phase standard deviation is `1/(2pi sqrt(128))=0.01407` cycles
  (target error and public-reference error each contribute; checking the
  factor of 2 confirms the note/output value), so `tol=0.075` is `5.3 sigma`.
  The adaptive contraction factor is about `3 tol=0.225`; the backward
  doubling-map interval algorithm has `L_obs=ceil(log2 n)+2=9..18`.
  Re-execution reproduces 120/120 adaptive unique recoveries (`12/12` at each
  of 10 sizes), 120/120 nonadaptive unique-`k` recoveries (`12/12` each), and
  24/24 planted successes (`8/8` each on T101/T211/T1009), with the printed
  `avg_rounds` and half-candidate counts.

## 2. Errors and corrections

1. **Adaptive cost undercounts one target measurement (moderate; note §4,
   output `[G]`, script `decode_adaptive_run`/lines 807-816).**
   `decode_adaptive_run` starts with `y0=measure_phase(k_true)` but sets
   `rounds=0` and increments `rounds` only inside the loop. Reported
   `avg_rounds=1.33..5.25` therefore counts **residual loop measurements
   only**, omitting the initial full mean of `Q`. Consequently the reported
   total `(avg_rounds+1) r0/n = 13.259..0.499` includes the public reference
   but not the initial `Q` measurement. Correct values:
   target means `=2.33..6.25`; total samples `=(avg_rounds+2) r0/n =
   18.941` (T101) down to `0.579` (T64007). Full corrected progression:
   `18.941, 11.755, 4.972, 3.916, 3.115, 2.791, 1.873, 1.217, 0.820,
   0.579`. The same one-mean omission applies if `avg_rounds` is read as a
   total target count for the planted test (add 1: `2.25/2.38/3.62`). The
   corrected totals remain monotone decreasing and below `n` at the top
   sizes, so the conditional `soft-O(n^{1/3})` scaling survives, but the
   note's sentence "average target means `1.33..5.25`, total samples/n
   ... `0.499`" and output column label are wrong as stated.
2. **The planted "feature" is not a bounded feature (moderate; note §4
   lines 156-161, output lines 166-172, script lines 862-896).**
   `F_plant[a]=u e^{2pi i a/n}+sqrt(1-u^2)e^{2pi i phi_a}` has
   `E|F_plant|^2~1` but can exceed 1 in modulus: for the actual seeds,
   `max|F_plant|=1.3468/1.3192/1.2645` and the fraction of points with
   `|F_plant|>1` is `52.3%/51.5%/50.0%` on T101/T211/T1009 (theoretical
   maxima `u+sqrt(1-u^2)=1.3474/1.3193/1.2645`; empirical mean-square
   `1.0280/1.0276/1.0008`). The variance bound `Var<=1/r` and the hypothesis
   concern features with `|F|<=1` pointwise; the synthetic Gaussian test is
   conservative for such features, but this planted test is only a unit
   nominal-power synthetic signal, not an admissible bounded feature. It
   still validates the decoder/sampling arithmetic (`8/8` each; the slightly
   larger empirical noise does not invalidate those recoveries), but should be relabelled
   "synthetic unit-power planted signal" or rescaled by
   `1/(u+sqrt(1-u^2))` (which changes `|mu|` and budgets).
3. **Reciprocal typo in the sample-budget formula (minor; note line 37).**
   `r = C/|mu|^{-2}` equals `C|mu|^2`; the intended and used formula is
   `r = C |mu|^{-2} = C/|mu|^2`, as in `r0=ceil(128/|mu|^2)` and
   `O(|mu|^{-2})` elsewhere.
4. **Wrong fixed-`D` hypothesis slope annotation (minor; output lines 97-98,
   script line 698).** For `x,y` with fixed `D`, the random-phase baseline
   `|mu|~n^{-1/2}` gives `R=|mu|sqrt(n)/D~const` (slope `0`), but the
   hypothesis `|mu|~n^{-1/6}` gives `R~n^{1/3}/D`, slope **`+1/3`**, not
   `+0.167`. The note's own threshold values `n^{1/3}/2, n^{1/3}/3` are
   correct. This is a printed annotation only; no table entry is affected.
5. **`D~n^{1/3}` wording in the conditional cost (wording; note §5 lines
   180-183 and verdict lines 11-12).** K-S forces the lower bound
   `D>= (1/2)n^{1/3-o(1)}`, not `D~n^{1/3}`. The conditional
   `soft-O(n^{1/3})` cost holds for the minimal/optimal case
   `D=O~(n^{1/3})`; a feature with `D=n^{0.5}` would cost at least `n^{0.5}`
   in build/evaluation. State the upper choice explicitly ("with
   `D=Theta~(n^{1/3})`").
6. **Minor wording/statistics points.** (a) Note line 66/output line 39 call
   `1/sqrt(n)` the "std" of the random-phase `|mu|`; it is the RMS/scale:
   `E|mu|^2=1/n`, `E|mu|=0.886/sqrt(n)`, while
   `sd(|mu|)=sqrt(1-pi/4)/sqrt(n)=0.463/sqrt(n)`. (b) Note line 194/output
   summary say scaling "follows" random `n^{-1/2}` and `R~n^{-1/3}`; these
   are descriptive fits to 10 points, not precise laws. OLS standard errors
   are `0.07-0.34`; e.g. `quad` and `invj` `R` slopes `-0.189` and `-0.142`
   (not close to `-1/3`, CIs include 0), `y` `log|mu|` slope `-0.786` with
   95% CI `(-1.56,-0.01)`, while `x` gives `-0.479`. "Roughly consistent
   with / not inconsistent with random-phase scaling; no trend toward
   coherence" is defensible; "follows" is too strong. The decisive evidence
   is the small absolute `R` and failure to approach the threshold, not
   slope values. (c) "top `Theta(log(1/delta))` bits" should define `delta`
   as phase tolerance in cycles (with fixed `C=128`, `~3.7` initial bits);
   if `delta` means failure probability, the claim as written is not the
   standard sample-complexity scaling.

## 3. Verdict assessment and stopping

- **Tested-feature verdict: stop.** Within the ten fixtures, all frequencies
  of the preregistered rational-phase features, and both control families,
  no coherence is observed. The preregistered orbit-pole maximum
  `R=0.3799` (T101 `lin`) is a factor `~2.5` below its threshold
  `n^{1/3}/D=0.9494`; at T64007 `lin` is a factor `~22` below. Fixed-degree
  `x,y` are bounded by K-S far below the `n^{1/3}/D` target for large `n`.
  The measured `lin` sample budgets and all measured `|mu|` confirm no
  sampling gain over direct enumeration. Stopping this family/direction is
  justified; the note's explicit "no `O(n^{1/3})` or ECDLP claim" is
  respected.
- **Conditional mechanism: sound but conditional.** The exact shift,
  unbiasedness, variance, adaptive/doubling phase recovery, and
  `soft-O(build+D+|mu|^{-2})` accounting (up to log factors) are correct
  assuming a public, efficiently evaluable, bounded feature with
  `|mu|>=n^{-1/6-o(1)}` and an `O(|mu|^{-2})`-sample reference/mean
  estimator. The unsatisfied premise is the coherent feature itself; the
  existence of any public bounded feature with such coherence is open and
  cannot be inferred from these ten small curves. No unconditional
  `soft-O(n^{1/3})` algorithm is established.
- **Not justified by this audit:** closing the broader coherent-feature
  question, or claiming the synthetic/planted tests constitute a real
  coherent feature. Conversely, the note's open-problem caveat is
  appropriate.

## 4. Summary

| Area | Audit result |
|---|---|
| Fixtures, point counts, prime-order curves | Pass (independent count/re-run) |
| Numerator/denominator, poles, support, residues | Pass (all points, all four features) |
| K-S bound application and `D` threshold | Correct; observed all-frequency max `0.7226` of ceiling, attained by `x` |
| Measured tables, ranges, medians, slopes | Numerically exact (except printed fixed-`D` annotation `+0.167` -> `+1/3`) |
| Shift identity, variance, RMSE | Pass (`6.99e-17`; ratios `0.969..1.052`) |
| Synthetic decoder successes | Pass (`12/12` every size; `8/8` planted each), but planted signal is not `|F|<=1` |
| Adaptive cost accounting | Undercounts initial `Q` mean: corrected totals `18.941..0.579 n` |
| Formula/typography | Fix `r=C/|mu|^{-2}`; clarify conditional `D=Theta~(n^{1/3})`; soften slope/Rayleigh wording |
| Overall | Negative diagnostic for tested families confirmed; conditional mechanism valid; feature existence open; no `O(n^{1/3})` claim |

*Audit compute: re-run 1.75 s internal / 2.32 s wall; independent Python
checks each finished in a few seconds (total well under 45 s). All checks
were read-only with respect to existing workspace files.*
