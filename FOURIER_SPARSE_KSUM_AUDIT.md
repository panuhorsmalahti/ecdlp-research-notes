# Independent adversarial audit — `FOURIER_SPARSE_KSUM_OPTION.md`

**Date:** 15 Dec 2026
**Audited:** `FOURIER_SPARSE_KSUM_OPTION.md`, `fourier_ksum_toy.py`, `fourier_ksum_toy_output.txt`
**Method:** read-only review; independent re-derivation; rerun of `python fourier_ksum_toy.py` with stdout captured outside the workspace. No existing file was modified; this is the only new file.

## Bottom line

**Accept with minor corrections; verdict (negative) stands.** The central mathematical obstructions are correct, the accounting model is consistent with `RESEARCH_FRONTIER_STATUS_20261215.md` / `SUM_INDEXING_TRADEOFFS_TOY.md`, the toy output reproduces, and the document makes no sub-`B^3`/`n^{1/3}` or ECDLP-algorithm claim. There are two localized arithmetic/accounting slips (a wrong `n^{2/3}` on p. 54 and an under-specified 3+3 early-stop query cost), one genuine precision error in the folding discussion (`q > 6(n-1)` does not by itself make single-entry folding exact), one tiny factual error (`|4S|` at `B=6` is 125, not `C(9,4)=126`), and several heuristic/overstatement tightenings. None changes an exponent conclusion.

## Rerun and toy check

- Rerun: exit code 0. Script-reported `Total runtime: 5.88 s`; wall time 9.27 s including interpreter/import startup (recorded output says 5.25 s; doc says ~5.3 s). Still far below the 45/60 s limits.
- After normalizing timing lines (`fft=... ms`, `slope_n~...`, `Total runtime...`), stdout is **identical line-for-line (0 diffs)** to `fourier_ksum_toy_output.txt`. Only timing values differ (e.g. FFT slope 1.353 in file vs 1.429 on rerun). So “deterministic” is true of seeded/structural output, not of timing lines/runtime.
- `fourier_ksum_toy_output.txt` is UTF-16LE with BOM (hence appears binary to text tools); harmless reproducibility nit.

Verified against the recorded output (all match the document):

- **Part A:** `B=4,5,6,8,10`; `n=4099,15629,46663,262147,1000003`; `|S+S|=10,15,21,36,55`; `|4S|=35,70,125,330,715`; `|6S|=84,210,440,1715,5002` vs `C(B+5,6)=84,210,462,1716,5005`; `fft_ok=True`, max error 0 for all 5; FFT 1.2 ms → 1.60 s; slopes `|S+S|` 1.862, `|4S|` 3.297, `|6S|` 4.471, MITM build/ctrl 2.619, pair-scan ctrl 3.641, FFT-time-vs-`n` 1.353. MITM key counts 20,35,56,120,220; pair-scan control 55,120,231,666,1540 (= `N(N+1)/2`, not exactly `N^2/2`; asymptotically the same).
- **B=6 anomaly:** the random set `S=[3072,4638,29270,36764,44426,44674]` (seed 20261221) satisfies the exact integer relation `3072 - 2*4638 + 2*29270 + 36764 - 44426 - 44674 = 0` (the unique relation with coefficients in `[-3,3]` up to sign). It directly gives the 4-sum collision `3072+2*29270+36764 = 2*4638+44426+44674`, explaining `|4S|=125` vs `C(9,4)=126`, and explains the 22 missing 6-sums. The document's “one accidental small-coefficient relation” is verified; the list in the document calls 125 “exact” against `C(B+3,4)`, which is wrong by that one collision.
- **B=10:** missing 6-sums = 3 (5002 vs 5005), matching “3 collisions” (below the birthday mean ~12.5, just sample luck; no `{-1,0,1}` relation).
- **Part B1:** `B=6,n=46663`: full support `46663/46663` for `f`, `C`, `f^6`, `min|F|=0.0170`; `B=5,n=15629`: full support `15629/15629`, `min|F|=0.0526`. Matches.
- **Part B2:** `B=16,20,24,30`; `n=16777259,64000031,191102981,729000007`; exact `c_T=720` in all four; empirical RMS 106067, 137562, 350145, 560797; `r=3000` RMSE 1485, 3263, 5348, 11729; `r_need` 86807, 146012, 945997, 2426646; `r/n` 0.00517, 0.00228, 0.00495, 0.00333. Matches the document. The “r for SNR~2” values are **computed** as `(2*rms_emp/c_T)^2`, not fitted from the RMSE curve; the low empirical RMS for `B=20` (137.6k vs theoretical `sqrt(720)B^3=214.7k`) is why its `r/n` sits far below `1/180`.
- **Part B3:** `B=20,n=64000031`; `q=1009`: mean 63161 (expected 63429), FP 1.00, FN 0.00; `q2=100003`, `q*q2=100903027>n`: FP 0.88, FN 0.09, mean unreachable 691; joint rule FP 0.88, FN 0.09; residue mismatch 100/100. Matches.
- **Part C:** random `|S+S|=55`, coll 0, energy 55, `|6S|=5005`, coverage 0.00500; AP `|S+S|=19`, coll 70, energy 195, `|6S|=55`, coverage 0.00005. EC fixtures: all orders asserted/verified in the rerun; `T101` logs `[3,52,28,5,73,21]` → 21, coll 0 (mean 0.99, pct 0.29), energy 21 (23.0), DFT 107/107; `T211` logs `[118,153,20,217,166,149]` → 20, coll 1 (0.40, pct 0.94), energy 23 (21.8), DFT 227/227; `T1009` logs `[1,868,129,828,470,398]` → 21, coll 0 (0.11, pct 0.90), energy 21 (21.2), DFT 1013/1013. Matches. Note “pct” is the fraction of controls with value `<=` observed, not a p-value.

## Math and accounting verified

- **Reduction/accounting:** `T in 6S <=> T in C+C+C` is exact for any `S` (`C=S+S`). In the random-like sparse regime `N=|C|=Theta(B^2)` (w.h.p.; not for structured `S`, which §3.2 handles). `A = B*max(1, n^{1-6beta}) = n^{max(beta, 1-5beta)}`, and `T_total = P + A*Q + B^2` are correct under the stated model; constants such as 720 are dropped. At `beta=1/6`: `B=n^{1/6}`, `N=B^2=n^{1/3}`, `A=B`, `LA=B^2=n^{1/3}`; the cube-root budget `P=O(B^2)`, `Q=O(B)` is correctly identified. The exponent algebra for the 4S-table row (`max(4beta, n^{1-3beta})`, optimum `beta=1/7`, `n^{4/7}`), the naive C-pair-scan row (`n^{5/6}` at `beta=1/6`), and 3+3 full scan (`n^{2/3}` at `beta=1/6`) checks out; the 3+3 `n^{3/5}` needs the early-stop qualification below.
- **Full FFT:** `O(n log n)` time, `Theta(n)` memory, `O(1)` lookup; at `beta=1/6`, `n=B^6` is `B^4` above the `B^2` budget and exponent 1 in `n` vs rho `n^{1/2}`. Correct.
- **Prime-`n` Fourier support:** the minimal-polynomial proof is valid. For `S⊂Z/n`, `|S|=B<n`, `n` prime, `F(X)=sum_{s∈S}X^s` has degree `<= n-1`; any nontrivial root `zeta_n^xi` is a primitive `n`-th root with minimal polynomial `Phi_n=1+X+...+X^{n-1}` (degree `n-1`). `F(zeta_n^xi)=0 => Phi_n | F => F=c*Phi_n`, forcing all `n` coefficients nonzero, contradicting `B<n`; at `xi=0`, `F(1)=B!=0`. Hence all `n` Fourier coefficients of `1_S` are nonzero, and `hat{f^{*6}}(xi)=hat f(xi)^6 != 0` for all `xi`; same for `1_C` since `N<n`. No gap. (The Chebotarev/DFT-minor uncertainty argument alone gives only `|supp hat f| >= n-B+1` in general; the document's separate divisibility proof is what establishes full support. The parenthetical citation is contextual, not the proof.)
- **Folding/CRT:** prime `n` has no proper nontrivial subgroup/quotient and no nontrivial homomorphism `Z/n -> Z/q` for `q<n`; length-`q` folding computes integer-sum residues mod `q`, so false positives/negatives are real (and the toy demonstrates them); separate moduli give marginals and do not correlate the same 6-tuple. The no-homomorphism and false-positive/negative claims are rigorous; the `sum q_i = Omega(n)` claim is a counting/dimension argument for arbitrary coefficient recovery.
- **Output-sensitive costs:** `C` at `tilde O(B^2)`, `4S=C+C` at `tilde Theta(B^4)`, `6S=C+C+C` at `tilde Theta(n)` (output size `~n/720`); the middle option gives `Q=O(B^2)` and best `n^{4/7}` at `beta=1/7`; naive scan gives `n^{5/6}`. Correct under the cited output-sensitive sumset bound.
- **Additive structure:** non-wrapping AP has `|S+S|=2B-1` and `|6S|=6B-5`; constant coverage requires `B=Omega(n)`. Fixed-rank GAP polynomial growth gives `|6S|<=const*|S|`; prime cyclic groups have no proper subgroups/cosets. AP collapse is rigorous; EC-log “random-like” evidence is small-scale and correctly caveated.
- **Conditional 6SUM:** `P=O(B^2)`, `Q=O(B)` gives total `P+Q=O(B^2)=o(B^3)` for single-target 6SUM on `B` elements of prime `Z/n` with `n=B^6`, refuting the standard 6SUM conjecture (`B^{3-eps}` barrier) conditionally; the document correctly labels this conditional and notes the average-case multi-target `Omega(B^4)` bound is not proved. Standard convention/reduction caveats (prime cyclic universe, repetition-allowed vs distinct-index) are implicit and benign.

## Errors and corrections

1. **[Arithmetic error — line 54]** “`Q = O(N^2) = B^4` gives `n^{2/3}`” is wrong. With `A=B` at `beta=1/6`, `A*Q = B*B^4 = B^5 = n^{5/6}` (and `P=B^2`). `n^{2/3}` comes from the **4S-table** option `P=B^4`, `Q=O(N)=B^2` (`A*Q=B^3`, total `B^4`), as §2.5 and the §4 table itself correctly state. Replace the sentence accordingly.
2. **[Accounting inconsistency — line 55–56 and §4 table row 322]** “`Q ~ B^3` … total `n^{2/3}` at fixed `beta=1/6` and `n^{3/5}` optimized at `beta=1/5`” mixes full-scan and early-stop models. With full-scan `Q=B^3`, at `beta=1/5` one has `A=B`, so total is `P+A*Q = B^3+B^4 = n^{4/5}`, not `n^{3/5}`. The `n^{3/5}` uses expected early-stop scanning `Q_eff=min(B^3, n/B^3)` (at `beta=1/5`, `Q_eff~n/B^3=B^2`), giving `max(B^3, B*n/B^3)=max(n^{3beta}, n^{1-2beta}) -> n^{3/5}` at `beta=1/5`. Prior docs (`SUM_INDEXING_TRADEOFFS_TOY.md`, `SATURATED_MITM36_CORRECTION.md`) state both values; the option document should put `Q_eff=min(B^3,n/B^3)` (worst-case/full-scan `B^3`) in the table/line 55.
3. **[Precision error — lines 170–176, 183–184, 316]** `q > 6(n-1)` does **not** keep `subtracting k n` from changing the residue mod `q`; subtracting `k n` changes the mod-`q` residue unless `q | n`. What `q > 6(n-1)` does is prevent **q-wrapping**, giving the exact integer-sum convolution. The group coefficient is then the sum of up to six lifted entries `sum_{k=0}^{5} fold[T + k n]`, not the single entry `fold[T]`. So: single-entry exactness requires `q | n` (hence `q >= n` for prime `n`); `q > 6(n-1)` gives exactness only with lift-summing, still at `q=Theta(n)` and `Theta(n log n)` time. The asymptotic conclusion (exactness costs `Theta(n)`) is unchanged, and the toy's negative folding demonstration is valid.
4. **[Factual slip — line 226–227]** “(`|4S| ~ C(B+3,4) ~ B^4/24` exact in these toys: 35,70,125,330,715)” — at `B=6`, `C(9,4)=126` but `|4S|=125`; the list is not exact equality with `C(B+3,4)`. Say “except one collision at `B=6` (125 vs 126)”, explained by the same verified relation that explains the 22 missing 6-sums.
5. **[Wording contradiction — line 397–398]** “they do not yield a sub-`B^3` single-target query” is too broad: the 4S table does give `Q=B^2` (sub-`B^3`) at `beta=1/6`, but with `P=B^4`. Change to “do not yield a sub-`B^3` single-target **total** / a `Q=O(B)` query within the `P=O(B^2)` budget”.
6. **[Overstatement/heuristic framing — lines 147–152, 159–162]** “Any exact computation of one coefficient from the Fourier formula must account for all `n` nonzero terms” is valid for direct/truncated Fourier summation and for the random-phase Monte Carlo model, not an unconditional lower bound against every exact algorithm for `f^{*6}(T)`. Likewise `r = Theta(n/180)` is a heuristic constant-factor estimate (random-phase Gaussian, iid sampling, leading-order moments); `r/n` in the toy spans `0.0023–0.0052` vs `1/180=0.0056`, and “fitted sample counts” are computed from empirical RMS, not fitted. The `Theta(n)` scaling is the robust claim.
7. **[Minor precision/wording]**
   - “General small-doubling/GAP sets have `|6S| <= const*|S|`” needs **fixed rank** (`const` depends on rank, e.g. `6^d`).
   - `|6S| ~ B^6/720`: at critical density occupancy collisions give the fixed-factor correction `n(1-e^{-1/720}) ≈ 0.9993 B^6/720`; `Theta(n/720)` is unaffected, and the B=10 value 5002 is consistent.
   - “pair-scan `~N^2/2 = B^4/8` (55,120,231,666,1540)”: the listed numbers are `N(N+1)/2`; only the asymptotic `N^2/2` is quoted.
   - “deterministic, runtime ~5.3 s”: substantive output is deterministic; timing lines/runtime vary by machine/run (rerun 5.88 s script / 9.27 s wall). Output file is UTF-16LE. “Sparse Fourier has no sparsity to exploit” should be read as frequency-domain support of `1_S`/`f^{*6}` (the time-domain sparsity of `1_S` is already known and moot).

## Proved vs heuristic vs conditional

- **Rigorous / unconditional:** `T in 6S <=> T in C+C+C`; prime-`n` full Fourier support of `1_S`, `1_C` (for `|S|,|C|<n`) and `f^{*6}` via cyclotomic divisibility; no nontrivial hom `Z/n -> Z/q` for prime `n`, `q<n`, and the folding FP/FN mechanism; dense FFT `O(n log n)`/`Theta(n)`; non-wrapping AP `|6S|=6B-5` and fixed-rank GAP growth; the conditional reduction `(P=O(B^2), Q=O(B)) => O(B^2)` single-target 6SUM algorithm. The exponent algebra in §§2.5/4 (after corrections above) is exact.
- **Model-dependent / heuristic:** random-like dlog factor base, uniform targets, `A=n^{max(beta,1-5beta)}`, `N=Theta(B^2)`, sumset sizes/energies (`2B^2`, `B^2/2`, `B^4/24`, `B^6/720`), sparse LA `~B^2`, random-phase Gaussian Fourier moments and the `r≈n/180` sampling constant, output-sensitive sumset `tilde O(|A+B|)` (assumed from literature, not reproved), and EC-log randomness (3 tiny curves only, not a theorem).
- **Conditional:** the 6SUM barrier against arbitrary algorithms holds only under the standard 6SUM/k-SUM conjecture; no unconditional lower bound against general algorithms is proved. The toy is not an end-to-end ECDLP run and uses `B=6` on toy curves where `B` exceeds `n^{1/6}`.

## Scope and accounting check

- **Scope:** prime-field prime-order `E/F_p`, `n~p` prime, cyclic `E(F_p)`, factor base `B=n^beta`, signed-`x`/full-point factor base, random-like dlog images, Bernstein–Lange excluded; all stated.
- **Accounting:** preprocessing time `P`, per-target query `Q`, attempts `A`, and sparse LA `B^2` are combined in `T_total`; every method in the §4 table carries memory; the `P=O(B^2)`, `Q=O(B)` cube-root row is required, not achieved. No method is claimed to reach sub-`B^3` total or `n^{1/3}`; the document is explicitly a negative/obstruction report and makes no ECDLP-algorithm claim.
- Cross-references checked: `RESEARCH_FRONTIER_STATUS_20261215.md`, `SUM_INDEXING_TRADEOFFS_TOY.md`, `SATURATED_MITM36_CORRECTION.md`, `COSET_INTERVAL_FACTOR_BASE_TOY.md`, `DG_SUBFUNCTION_OBSTRUCTION_TOY.md` exist and support the cited `n^{5/6}`, `n^{4/7}`, `n^{3/5}`, and `rho` statements; `RESEARCH_LOG.md` §61 exists and supports the embedding-degree/`ord_n(p)` remark.

## Summary

| Aspect | Audit result |
|---|---|
| Central negative conclusion | Sound; no defect found in the main obstructions |
| Prime-`n` full Fourier support proof | Valid (full support for `0/1` indicators, hence `f^{*6}`) |
| Sampling `Theta(n)`, folding failure, FFT cost, AP collapse | Correct in substance; sampling constants heuristic, folding wording needs lift-sum fix |
| Accounting / exponents | Correct except line 54 (`n^{5/6}`, not `n^{2/3}`) and 3+3 early-stop `Q` clarification |
| Toy rerun vs output | Exact substantive match; runtime 5.25 s recorded, 5.88 s script / 9.27 s wall on rerun |
| Documented toy numbers | All verified; only `|4S|` “exact” wording at `B=6` is wrong (125 vs 126) |
| Scope / claims | No sub-`B^3`/`n^{1/3}` or ECDLP claim; tables, preprocessing, memory accounted; conditional 6SUM correctly conditional |

With corrections 1–5 and the heuristic qualifications applied, the report is a reliable negative result as written.
