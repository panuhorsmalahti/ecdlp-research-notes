# Independent audit: C11-18 restricted interval lower bound

**Date:** 16 Dec 2026  
**Audited:** `C11_INTERVAL_LOWERBOUND_OPTION.md`, `c11_interval_lowerbound_toy.py`, `c11_interval_lowerbound_output.txt`, `RESEARCH_LOG.md` Sec.384.  
**Checked against:** Zhang official TeX `zhang_tex/windows.tex` (§9), `arithmetic.tex` (§8), `cost.tex`; `CODEX9_INTERVAL_PRUNING_OPTION.md`.  
**Files created:** only this audit file. No existing file was modified.

---

## 1. Verdict

**Core result: the certified bounded-amplification inequalities and tensor dual bound are correct and independently reproduced.** The dictionary and exact telescoping identity match `windows.tex`; the sample rank/conditioning and all listed controls reproduce; every cited interval-certified dual bound was independently rechecked from its exact rational support and holds with large margin.

**No fatal mathematical error was found in the certified inequalities.** However, the note/log contain several certification-label and wording errors that should be fixed, chiefly:

1. **"Largest \(m\) with positive dual bound = 11,15,19,23" is not what was proved, and "positive" is the wrong label.** The script actually computes the largest integer \(m\) with **float-LP value \(>10^{-4}\)** (it stops at the first value \(\le10^{-4}\)); hence \(m_{\rm crit}=11,15,19,23=2K+3\) is a threshold-dependent float-LP observation, not certified positivity and not an all-\(K\) theorem. Certified examples exist only at \(B=10,14,16,18\) (and \(B=5\) for the tensor source). Float-LP values just beyond \(m_{\rm crit}\) are \(\sim10^{-8}\) solver noise; positivity beyond \(m_{\rm crit}\) is numerically unresolved.
2. **The claimed full-grid float condition numbers \(\sim10^{22}\)–\(10^{23}\) are SVD/float-rounding artifacts.** They reproduce with the script's exact NumPy call, but high-precision analysis gives true smallest singular values \(\approx1.25\times10^{-27}\) and condition \(\sim10^{27}\)–\(10^{28}\). The qualitative warning ("bare doubles inadequate; exact/interval arithmetic essential") is correct and actually stronger, but the stated values are not intrinsic and understate the exact ill-conditioning.
3. **Unrestricted \(\Theta(\log L)\) wording overclaims.** Greedy elimination gives achievable upper bounds on minimal \(m\), not the optimum; there are no \(K=10\) MILP lower bounds. "Thus the unrestricted full-grid optimum still grows linearly ... i.e. \(\Theta(\log L)\)" is empirical evidence only, as the note elsewhere concedes.
4. **The asymptotic "\(\Omega(\log L)\) lower bound" is finite-range only.** It is rigorously certified only for the five listed \((K,B)\) pairs (\(K=4,6,8,10\)); the exact \(2K+3\) linear law is float-LP threshold evidence, not an all-\(K\) proof. Sec.3.4/7.3 admit this, but the bottom-line table and RESEARCH_LOG header should be read/qualified accordingly.

Several smaller numerical/wording errors are listed in §7. None affects the certified bounds, the tensor \(0.034798\) bound, or the explicit disclaimers of unrestricted theorems / \(O(n^{1/3})\) / ECDLP / leading-constant claims.

---

## 2. Rerun and reproducibility

Running `python c11_interval_lowerbound_toy.py` (output redirected to a temp file) exited 0 with **64 passed, 0 failed**, runtime **33.30 s** vs saved **29.51 s** (same machine/Python 3.13.14; acceptable timing variation). The 191-line transcript is **identical to the saved output except the final runtime line**, including every numeric table, support row, assertion and per-stage timing string.

---

## 3. Dictionary, target representation, sampling, conditioning

### 3.1 Source alignment and exact identity

`windows.tex` lines 78–95 define \(F=\Phi-\tfrac12\), \(\beta=a-\tfrac12\),
\(E_\sigma(u)=\Phi((u-\beta)/\sigma)-\Phi((u-\beta-L)/\sigma)\), \(\sigma_j=L/2^j\),
\(T_0=M+b+d+32\), least power-of-two \(A_0\) with \(A_0^2\ge4T_0\),
\(J_i=\lceil\log_2(2A_0L_i)\rceil\), expansion
\(E_{\sigma_0}+\sum_{j=1}^{J_i}(E_{\sigma_j}-E_{2\sigma_j})\), and
\(N_G=\prod_i(1+2J_i)\) groups with factors \(F(x)-F(y)\), \(y=x-1\) or \(x/2\).
The toy's \(D_K=\{E_0\}\cup\{b_j,r_j:1\le j\le J\}\) with \(\beta=-\tfrac12\), \(a=0\),
\(A_0=4\), \(L=2^K\), \(J=K+3\), \(1+2J=2K+7\) is exactly the resulting 1D factor family
(with the paper's right-endpoint sign \(-\), present in \(E_0+\sum(b_j-r_j)\)).
I verified symbolically and at 80-digit precision that
\[
 E_0+\sum_{j=1}^J(b_j-r_j)=E_{\sigma_J}
\]
(to \(<10^{-60}\)), and that the pointwise error of \(E_{\sigma_J}\) at \(u=-1,0,1,L-1,L,L+1\) is
\(5.828019\times10^{-24}=1-\Phi(4)\) (matches the script's interval-certified \(5.828\times10^{-24}\)).
Note: \(e^{-16\pi}=e^{-\pi A_0^2}=1.4790\times10^{-22}\), not \(1.37\times10^{-22}\) as stated in the note.

### 3.2 Sample grid and conditioning

Sample rows are \(\{-1,0\}\cup\{2^m:0\le m\le K-2\}\cup\{L-1,L\}\) (7,9,11,13 rows for K=4,6,8,10), columns \(2K+7=15,19,23,27\). High-precision sample singular values/condition numbers:

| K | sample rows | rank | sample cond (exact) | note value |
|---:|---:|---:|---:|---:|
| 4 | 7 | 7 | 203.044814 | 203 |
| 6 | 9 | 9 | 230.673390 | 231 |
| 8 | 11 | 11 | 252.491610 | 252 |
| 10 | 13 | 13 | 289.371382 | 289 |

So rank and condition numbers **203/231/252/289 are confirmed**. Full integer-grid rows are \([-2,L+1]\) (20,68,260,1028 rows); the exact \(\pm1\) telescoping residual is float machine rounding (\(\sim2.2\times10^{-16}\)), while the true smoothing error is the interval tail \(5.83\times10^{-24}\).

**Full-grid conditioning (correction):** the script's float SVD values (`2.345e22, 1.041e23, 2.008e23, 2.293e23`) reproduce only with its `math.erf`-built matrix and `compute_uv=False` driver. High-precision `A^T A` eigenvalues (mpmath 80–160 dps, stable) give:

| K | exact full-grid \(s_{\min}\) (mp) | exact full-grid cond | script float cond |
|---:|---:|---:|---:|
| 4 | \(8.5167\times10^{-28}\) | \(3.437\times10^{27}\) | \(2.345\times10^{22}\) |
| 6 | \(1.2203\times10^{-27}\) | \(4.661\times10^{27}\) | \(1.041\times10^{23}\) |
| 8 | \(1.2503\times10^{-27}\) | \(9.008\times10^{27}\) | \(2.008\times10^{23}\) |
| 10 | \(1.2532\times10^{-27}\) | \(1.793\times10^{28}\) | \(2.293\times10^{23}\) |

The same K=10 float matrix gives \(s_{\min}=3.74\times10^{-16}\) (`np.linalg.svd(..., full_matrices=False)`) and \(7.21\times10^{-16}\) with `scipy.special.erf` entries: below double-precision backward error the reported values are algorithm/library artifacts. The qualitative conclusion (do not decide grid-wide thresholds in bare double; use exact/interval arithmetic) is **validated and stronger than claimed**.

---

## 4. Bounded-amplification dual certificates

### 4.1 Formula and proof

The dual inequality
\[
 \|Ac-t\|_\infty\ge y^Tt-B\|A^Ty\|_\infty \qquad(\|y\|_1\le1,\ \|c\|_1\le B)
\]
is correct (use \(\|Ac-t\|_\infty\ge|y^T(Ac-t)|\) and triangle inequality), as is the LP
\(\mathrm{bound}(B)=\max_{\|y\|_1\le1}[y^Tt-B\|A^Ty\|_\infty]\). The script's LP (`2r+1` variables, `2c+1` constraints, \(z\ge|y^TA_j|\)) implements this correctly. The bound applies to coefficients on **any subset** of columns with \(\ell^1\le B\), and on the full integer grid because the tested finite row set \(U\subset\mathbb Z\) satisfies \(\sup_{\mathbb Z}\ge\sup_U\).

Minor proof-text errors: "finite integer support of the nonzero columns" is false (Gaussian tails are nonzero everywhere; the finite-row argument still works), and "denominator \(D=\sum|y_i|\le1\)" is wrong—the integer weights have \(D=\sum|y_i|\sim10^7\) (24 bits), and the normalized rationals \(y_i/D\) have \(\ell^1=1\).

### 4.2 Certified rational certificates (independently verified)

From a runpy capture of the script I extracted the exact rational supports, verified \(\sum|y_i/D|=1\) exactly and computed \(\tau_{\rm ex}=y^Tt\) exactly, then independently recomputed \(\delta=\max_j|y^TA_j|\) at 140-digit precision (matching the script's interval \(\delta_{\rm up}\) to all displayed digits). Results:

| K,B | support nz | den bits | \(\tau\) | \(\delta\) | certified lower | option value |
|---|---:|---:|---:|---:|---:|---:|
| 4,10 | 9 | 24 | 0.443046744305 | 0.043178983414 | 0.011256910168 | 0.01125691 |
| 6,14 | 13 | 24 | 0.4058572 | 0.028466858124 | 0.007321186265 | 0.00732119 |
| 8,16 | 17 | 24 | 0.3870222 | 0.021244846602 | 0.047104654366 | 0.04710465 |
| 10,18 | 21 | 24 | 0.352287129543 | 0.015856531069 | 0.066869570299 | 0.06686957 |
| 8,18 | 17 | 24 | 0.355934828813 | 0.019492032618 | 0.005078241691 | 0.00507824 |
| 4,5 (tensor source) | 7 | 24 | 0.4798542 | 0.049429501983 | 0.232706690086 | 0.23270669 |

All are rigorous and far from zero; no certified value relies on floating approximation. Support rows in Sec.3.4/§ output match (K=8,B=16 full support includes rows \(-2,-1,0,3,4,16,17,61,62,193,238,239,251,252,255,256,257\); "symmetric near \(L\)" is only approximate, weights at the two boundaries differ). Denominators: reduced individually/common lcm have 24-bit length (\(D\approx10^7\)), confirming "24 bits" if interpreted as the reduced/common denominator, not "D≤1."

### 4.3 LP tables, \(m_{\rm crit}\), sample grid

Independent HiGHS LPs reproduce the mixed float table values and critical counts:
- full grid C=1 largest \(m\) with LP bound \(>10^{-4}\): **11,15,19,23**; C=2: 5,7,9,11; C=4: 2,3,4,5; C=8: 1,1,2,2; boundary+dyadic sample grid C=1: 9,11,13,15.
- These are **float LP values thresholded at \(>10^{-4}\)**; they are not interval-certified. Actual LP values at \(m=2K+3\) are \(\sim2.7\times10^{-4}\)–\(3.4\times10^{-4}\); at \(m=2K+4\) the float solver returns \(\sim10^{-8}\) (numerical noise). A separate LP computation of the zero-crossing ratio suggests tiny positive dual values may persist past \(2K+3\) (float feasible values \(\sim10^{-9}\)–\(10^{-10}\), unreliable), so "largest \(m\) with **positive** dual bound" is definitely not established; only the \(>10^{-4}\) claim is supported.
- Therefore the certified statement is only: for \(K=4,6,8,10\) at the listed \(B\), any \(c\) with \(\|c\|_1\le B\) has error at least the certified positive bound (hence \(m\le B\) columns with \(|c_j|\le1\) cannot beat it). The exact \(2K+3\) linear scaling and \(\Theta(\log L)\) extrapolation are TOY/STRUCTURAL, not certified all-\(K\) theorems.
- Sample-grid differences from full critical counts are \(2,4,6,8\), not "about 4–8" (K=4 is 2).

---

## 5. Tensor-product checks

The tensor dual algebra is correct: for \(y=y_1\otimes y_2\), \(\|y\|_1=1\), \(y^T T=\tau_1\tau_2\), \(\max_{j,k}|y^T(\phi_j\otimes\psi_k)|=\delta_1\delta_2\). Independent high-precision recomputation from the K=4 B=5 support gives:
\(\tau_1=0.4798542\), \(\delta_1=0.049429501983\), \(\tau_1/\delta_1=9.7078\);
\(\tau_2=0.230260053258\), \(\delta_2=0.002443275666\), ratio \(94.242355\);
certified bounds \(\tau_2-B_2\delta_2\): \(B_2=20:0.18139454\), \(40:0.13252903\), \(60:0.08366351\), **\(80:0.034797999956\)** (\(>0.03\)). All match the option/output (`0.034798` is correct rounding); no 2D interval evaluation is needed because the bound follows algebraically from the certified 1D interval endpoints.

Explicit 2D controls independently reproduced: exact 225-term product coefficient array has full-grid error \(4.44\times10^{-16}\); diagonal 15-term LP error \(0.545912\) (maxcoef \(77.29\)); same-scale-label 29-term LP error \(0.451096\) (maxcoef \(1.025\times10^8\)). Both shared-scale subsets fail as claimed. The dependent-affine-forms caveat matches `windows.tex` Theorem 9.1 ("The affine functions may be dependent") and the product group count \(N_G=\prod_i(1+2J_i)\). Minor wording: the comparison "11²=121 vs tensor ratio 94.2" mixes integer column-count threshold with dual ratio \(\tau/\delta\); conclusion \(\Theta((\log L)^2)\) vs \(15^2\) is unaffected.

---

## 6. Unrestricted, cancellation, truncated, short-interval controls

- **MILP implementation:** formulation (binary support \(z_j\), big-\(M\) 1000, Chebyshev \(\varepsilon\)) is correct; all full-grid MILPs returned status 0 (proven capped optima) with max coefficient \(5.82<1000\) (so cap is inactive at the found optimum; strictly, an uncapped alternative with another support pattern using \(>1000\) is not ruled out by a capped solve, but this is only a wording nuance). Table values and selected columns match output (e.g. K=8,m=5: \(E_0,b_3,b_7,r_3,r_7\)).
- **K=6 minimum \(m\):** the script skips \(m=7\); independently solving K=6,m=7 gives error \(0.077847\) (status 0), so the claimed "<0.05 at m=8" is true (though not evidenced by the transcript alone). For <0.01, m=12 error 0.0207 and m=14 error 0.002066, so "in {13,14}" is accurate.
- **K=8 bound:** actual m≤6 minimum is **0.175255**, which is **less than 0.1753**; the note/log statement "errors \(\ge0.1753\)" is a rounding error (should be \(\ge0.17525\) or \(\approx0.1753\)).
- **3b/3c cancellation and interpolation controls:** all values reproduce and independently match: dyadic-only m=3 sample \(3.92\times10^{-4}\), full-grid \(1.070382\), maxcoef 7.74; m=4 sample \(6.8\times10^{-5}\), full \(1.071622\); boundary+dyadic m=6 sample 0.021259, full 20.224045, maxcoef 128; 9-row interpolation cond 982, maxcoef 14.8, sample \(2.2\times10^{-16}\), full-grid 0.498109; alternate cond \(1.23\times10^4\), maxcoef 240, full 0.498109. Notational error: "rows \(1,2,\dots,64\)" (and §0 "Rows \(1,2,\dots,2^{K-2}\)") must be **dyadic** \(1,2,4,\dots,64\) (only 7 rows for K=8); consecutive integers are not what was tested.
- **Greedy 3d:** histograms verified. K=8: m=10 0.04824, m=16 0.02059, m=17 0.002067, m=18 0.002060, m=20 0.0000. K=10: m=12 0.04828, m=20 0.02057, m=21 0.002060, m=22 0.002059, m=24 0.0000. These are upper bounds on minimal \(m\), not optima; "the unrestricted optimum still grows linearly / \(\Theta(\log L)\)" is an overclaim (no K=10 lower-bound MILP, no proof).
- **Truncated scales/artificial targets:** table verified exactly. At \(J'=6\), "re-tuning coefficients to integer values" is inaccurate: unrestricted coefficients are \(E_0\approx1.0002\), \(b_j\approx0.78\)–\(1.76\), \(r_j\approx-1.76\)–\(-0.78\), not integers (near \(\pm1\)). Single-column targets \(b_4,E_0\) have error 0 at 1 term; short intervals K=0..3 give min m \(3,5,5,7\) with all MILP statuses 0 and errors \(5.23\times10^{-6},0,1.36\times10^{-3},2.23\times10^{-3}\), matching output.
- **Cost table minor:** K=8 m≤6 per-solve times in output sum to \(\sim9.1\) s, not \(\sim12.3\) s; "each certificate support 9–21 rows" excludes the K=4,B=5 tensor-source certificate (7 rows).

---

## 7. Scope, source consistency, required corrections

- **Source consistency:** `windows.tex` matches the group count \(N_G=\prod_i(1+2J_i)\), per-group coefficients \(\pm1\), shared outer interpolation/Fourier weights across groups, and \(J_i=\lceil\log_2(2A_0L_i)\rceil\). `arithmetic.tex` Prop. 8.1 matches \(D^*Y^4\) node calls and \(\log_2(2\max L)=O(X_n)\); `cost.tex` matches \(Y^{10}+Y^6n^{d/2}\), \(Y^2\) node calls, \(Y^4n^{d/2}\) local work. `CODEX9_INTERVAL_PRUNING_OPTION.md` is consistent on the unchanged \(w=1/2\) term.
- **Toy \(A_0=4\):** this cannot satisfy the paper's \(A_0^2\ge4T_0\) with \(T_0=M+b+d+32\ge32\) (least valid power of two would be \(A_0\ge16\)); it is a toy smoothing choice. The pointwise bound \(e^{-\pi A_0^2}\) and telescoping identity still hold for \(A_0=4\), but the paper's \(2^{-4T_0}\) guarantee does not follow from \(A_0=4\).
- **Certified vs empirical labels to fix:**
  1. Sec.0/table and RESEARCH_LOG: change "largest \(m\) with positive dual bound" to "largest \(m\) with float LP bound \(>10^{-4}\)"; move \(m_{\rm crit}=11,15,19,23\) and \(2K+3\) law to TOY/OBSERVED; state certified examples only at \(B=10,14,16,18\) (and \(B=5\)).
  2. Replace "full-grid float condition \(\sim10^{22}\)–\(10^{23}\)" with the exact/high-precision conditioning \(\sim10^{27}\)–\(10^{28}\), or explicitly label the \(10^{22}\)–\(10^{23}\) numbers as SVD/rounding artifacts.
  3. Replace "unrestricted optimum still grows linearly / \(\Theta(\log L)\)" with "greedy upper bounds and finite MILP optima are empirically consistent with \(\Theta(\log L)\); no unrestricted theorem or K=10 lower bound."
  4. Qualify "\(\Omega(\log L)\) lower bound proved/holds" as finite-\(K\) certified bounds plus observed threshold law; no all-\(K\) dual or theorem.
- **Numerical/wording corrections:** \(e^{-16\pi}\approx1.48\times10^{-22}\) (not \(1.37\times10^{-22}\)); error at \(u=0\) is \(1-\Phi(4)\), not \(E_{\sigma_J}(0)=1-\Phi(4)\); use \(1,2,4,\dots\) for dyadic rows; K=8 error \(\ge0.17525\); "integer values" at \(J'=6\) → near-\(\pm1\) values; \(D=\sum|y_i|\sim10^7\) is not \(\le1\); "finite integer support" → finite test row set; fix sample-grid difference range (2–8) and MILP timing sum.
- **No prohibited overclaims:** the note explicitly disclaims unrestricted-coefficient theorems, arbitrary-algorithm/full-evaluator lower bounds, and any \(O(n^{1/3})\), practical-ECDLP, or leading-constant claim; those disclaimers are consistent with the evidence. The match to Zhang's evaluator is structural (per-group \(\pm1\) factors, all \(N_G\) groups summed); the certified lower bound constrains sparse bounded-\(\ell^1\) approximations in \(D_K\), not Zhang's dense full sum or arbitrary recombinations.

**Bottom line:** certified dual/tensor inequalities and controls are sound and independently reproduced; only finite-range/empirical claims and wording need tightening, with no effect on the certified numbers or the stated scope.
