# C11_STAGED_PRECISION_OPTION.md

**Assignment:** C11-20 — evaluate staged certified precision / rejection before full recursive Gaussian sums.  
**Date:** 16 December 2026.  
**Deliverables (only these three files were created; no existing file was modified):**
- `C11_STAGED_PRECISION_OPTION.md` (this note)
- `c11_staged_precision_toy.py` (deterministic script; Python standard library + `mpmath.iv`)
- `c11_staged_precision_output.txt` (saved run: **7050/7050 assertions passed, 0 failed, 78.61 s**, Python 3.13.14, `mpmath 1.3.0`, peak traced Python memory 74.79 MiB)

**Verdict in one paragraph.** The paper's numerical Gaussian/damping pipeline requests a uniform absolute precision per recursion/table/frequency call, with additive global error ledgers and worst-case mass/precision formulas. We formalise a three-stage certified scheme: (1) zero-evaluation rational/geometric rejection under a global budget ledger; (2) coarse interval/ball evaluation; (3) precision-doubling only for terms whose certified radius still does not fit the global ledger, never beyond the uniform baseline's level. On 130 deterministic real Gaussian-sum instances across dimensions 2–8 (two target modes: rounding-scale \(E=1/4\) and \(P=32\) bits), Stage-1 rejection plus global coarse acceptance saves **86–99.6% of child calls on generic/narrow/rounding-mode cases** and **100% at below-threshold controls**, with every final rounding and reference-containment check certified. On the difficult controls the stopping rule fires: wide Gaussians require **+160% (rounding mode) / +394% (P mode) more calls** than uniform precision (2.60× / 4.94× the uniform call count), near-cancelling sums at 32-bit target cost **2× the calls**, and total mode-P work is **34% worse in calls / 37% worse in precision-weighted term work**. Generic P-mode instances nevertheless save **42% of precision-weighted term work** despite doubling calls, because coarse levels are cheaper. **Recommendation: stop staged refinement as a universal replacement; keep certified Stage-1 geometric rejection (zero-work drops) and global-budget coarse acceptance only in rounding-scale / localized regimes where bounds are small.** No \(O(n^{1/3})\), ECDLP, asymptotic or leading-constant claim is made.

---

## 1. Extracted numerical recursion and error allocation from the official TeX and C11-04

### 1.1 `gaussian.tex`: quadratic-phase recursion and linear-phase doubling

From `gaussian.tex` §“Quadratic phases by a single recursive call per level” and §“Absolute precision in doubling”:

- **Target and split.** At precision \(2^{-m}\) (initial \(m=P\)) split \(z=2x+\epsilon\), \(\epsilon\in\{0,1\}^s\), giving \(J_0=2^s\) children \(A_\epsilon\). Their centres are \(a_\epsilon=(a-\epsilon)/2\), matrices \(4A\), and quadratic phases transform exactly as in our toy:
  \[
    Q(2x+\epsilon)=\tfrac12 x^T(4C)x+(2C\epsilon+2b)^Tx+\bigl(\tfrac12\epsilon^TC\epsilon+b^T\epsilon\bigr).
  \]
- **Cost/precision allocation per node.** Define \(\tau=\delta/(16J_0)\) with \(J_0=2^s\), Gram-entry precision \(p_G=2m+2s+10\) (so \(2^{-p_G}=\tau^2/4\)), and recurse on **one** selected child \(\epsilon_*\) requesting absolute error
  \[
    \tau/4=\delta/(64J_0).
  \]
  All other children are reconstructed from the approximate Gram column divided by \(\overline{\widehat A_*}\); the accumulated error is bounded by \(J_0\tau+\delta/4<\delta\) (using \(\tau=\delta/(16J_0)\)). The zero test \(|A_*|\le4\tau^2\) returns zero without recursion. Thus the paper's recursion allocates a **uniform per-child error share** \(O(\delta/J_0)\) to the selected child and reconstructs the rest via non-recursive Gram calls at precision \(p_G\).
- **Phase depth and stopping rule.** At depth \(k\) the matrix is \(4^kA_0\succeq \mu_k I\), \(\mu_k=2^{2k-h}\); the precision request grows linearly with depth, \(m_k=P+(s+6)k\), and \(H_0=N+h+P+s+8\) bounds the depth by \(4H_0\). When \(\mu_k\ge64(s+m+1)^2\), only the nearest integer vector \(z_*\) is kept; the omitted mass is
  \[
    e^{-8\pi(s+m+1)^2}\bigl(1+\sqrt{2/\mu_k}\bigr)^s<2^{-m-6},
  \]
  and the remaining term is evaluated directly to error \(<2^{-m-2}\). Inputs, Gram data, rational arithmetic, and precision requests all have polynomial bit length.
- **Linear-phase doubling (`gaussian.tex` §“Absolute precision in doubling”).** For target \(2^{-t}\), \(v=r+3u+12\), \(B_0=1+R(t+u+5v+16)\), \(J=\max(6,2\lceil\log_2B_0\rceil)\), \(p_0=t+(J+5)v\), \(\eta=2^{-p_0}\). Initial table error is below \(\eta\); each level amplifies child error \(E\in[\eta,1]\) by at most \(10\cdot2^rU^3\le2^v\) (real square-root normalisation \(M_\tau\ge1\) prevents cancellation blow-up); total error after \(J\) levels is \(2^{Jv}\eta=2^{-t-5v}\); restoring \(e^{-\pi d_{c,0}}\) and rounding to \(t+2\) fractional bits stays below \(2^{-t}\). The exponential routine returns zero at precision \(2^{-l}\) if \(z\ge l\), and otherwise uses Machin \(\pi\) plus Taylor/argument reduction with explicitly budgeted extra bits. This is a **multiplicative error amplification per level plus an additive final-rounding allowance**; precision is requested uniformly at every call.

### 1.2 `arithmetic.tex`: damped congruences and per-frequency error sharing

For tables \(J_i\) with weights \(|a_{i,j}|\le A_*\), \(V=\sum_i J_i/(m_i+1)\), initial Gaussian \(G_0\) and mass bound
\[
  \sum_{z\in\mathbb Z^s}e^{-\pi(G_0(z)+V(z)/2)}\le B_*=2^{5\lceil\delta\rceil}\bigl(1+\lceil\sqrt U\rceil\bigr)^s,
\]
the paper sets
\[
  P_f=P_0+\lceil\log_2B_*\rceil+h\lceil\log_2A_*\rceil+12,\qquad L_i'=8h(m_i+1).
\]
The damped table identity is exact inside \(J_i\le m_i\); outside, leakage is at most \(B_*A_*^h\exp(-3\pi P_fh)<2^{-P_0-5}\). Finite Fourier inversion gives \(N_f=\prod_iL_i'\) frequency tuples and absolute weight sum \(W_f=\prod_i[(m_i+1)2^{5P_f}A_*]\). Each frequency/tuple is requested to absolute error
\[
  \eta=\frac{2^{-P_0-8}}{N_f(1+B_*)(1+W_f)},\qquad
  \theta=\frac{\eta}{4hW_f}\ \text{per table factor},
\]
so the summed error is at most \(N_f\eta(B_*+W_f+1)\le2^{-P_0-8}\), plus outside mass \(<2^{-P_0-5}\); final dyadic rounding to \(2^{-P_0-4}\) leaves total propagated error \(<1/4\). The precision for \(\pi\) is \(q_*=\lceil\log_2(1/\theta)\rceil+\lceil\log_2A_*\rceil+5P_f+\lceil\log_2(P_f+2)\rceil+16\), and Taylor degree \(j\ge\max(6|\widehat w|,q_*)\). For the scalar phase transform \(f^{P(z)}\) one takes \(P_0=8+2\lceil\log_2\ell\rceil\). **Key structural point:** \(P_f\), \(P_0\), \(q_*\), \(\eta\), \(\theta\) are fixed globally from worst-case \(B_*,A_*,N_f,W_f\); there is no per-tuple rejection or adaptive precision in the paper.

### 1.3 `windows.tex`: additive error groups

`windows.tex` uses \(T_0=M+b+d+32\), \(A_0^2\ge4T_0\), \(N_G=\prod_i(1+2J_i)\), \(\Lambda_0=M+b+5d+\lceil\log_2N_G\rceil+32\), \(l_0=1024\Lambda_0\), extrapolation error \(N_G2^{-10\Lambda_0}\) at precision \(P=16l_0\), \(\epsilon\)-interpolation error \(N_G2^{-6l_0}\), reciprocal interpolation error \(2B_2(5/9)^{l_1+1}<2^{-P-6}\), damped grid error \(d2^{b+d-2R}\), and final rounding allowance \(2^{-M-2}\), all summed into \(<2^{-M}\). This is the additive-group error model that our global ledger \(A+\sum r_i\le E\) follows.

### 1.4 C11-04 oracle damping (`C11_SECTION8_ORACLE.md`, `c11_section8_oracle.py`)

- Fixture: \(h=2\), \(m=4\), \(L'=80\), \(A_*=\ell\in\{53,\dots,89\}\), \(B_*=60(1+\lceil\sqrt{10}\rceil)^4=37{,}500\) (16 bits), \(P_0=8+2\lceil\log_2\ell\rceil=20/22\), \(P_f=P_0+16+2\lceil\log_2\ell\rceil+12=60/64\).
- One shell table factor \(T=\sum_{b=0}^{79}C_bG_b\) is enclosed at uniform `mp.iv` precision `dps=120`; finite box radius \(R=2\) (25 integer pairs/level); explicit radial tail
  \[
    S_{\rm tail}=\sum_{n\ge R+1}e^{-a n^2}\le\frac{e^{-a(R+1)^2}}{1-e^{-a(2R+3)}},\quad
    \sum_{n\in\mathbb Z}e^{-an^2}\le1+\frac{2e^{-a}}{1-e^{-3a}},\quad a=\frac{\pi P_f}{5},
  \]
  \[
    \Delta_{\rm tail}\le 6e^{4\pi P_f/5}\cdot4S_{\rm tail}\Bigl(1+\frac{2e^{-a}}{1-e^{-3a}}\Bigr)
    =3.29\times10^{-81}\ (P_f=60)\ \text{or}\ 1.15\times10^{-86}\ (P_f=64).
  \]
- Per frequency and \(X\)-point, \(\delta=|T-15|_{\rm upper}+\Delta_{\rm tail}\), and the propagated target error is
  \[
    |H_{\rm int}|\,\delta(30+\delta)\le6.11\times10^{-45}<1/4,
  \]
  because \(T^2-15^2=(T-15)(T+15)\) and \(|T|\le15+\delta\). All 387 values round uniquely. One failed `dps=25` attempt was charged. The decision is a **single global threshold \(<1/4\)** for all points, not a per-call local heuristic; all calls use the same conservative `dps=120`.

---

## 2. Formal staged certified schedule and exact safe rejection criterion

### 2.1 Abstract model and ledger

Let a target sum be
\[
  S=\sum_{i\in I} w_i S_i,\qquad |w_i|\le w_i^{\max},
\]
where each item \(i\) is a recursive child call, a frequency tuple, or a table factor; for our toy \(w_i=1\) and \(I=\{0,1\}^s\), \(J_0=|I|=2^s\). Let \(E\) be the global certified error budget for the numerical sum evaluation (plus an explicit final-rounding allowance handled at the end). Reserve a per-item floor \(\eta_{\rm floor}>0\) that is known to be achievable for every item at the uniform full ladder level; in our implementation \(\eta_{\rm floor}=E/(4J_0)\). Maintain the **global ledger**
\[
  A=\text{sum of certified charges of rejected/accepted items},\qquad
  R_{\rm budget}=E-A,\qquad n_{\rm open}=\text{items not yet rejected}.
\]
The invariant is \(R_{\rm budget}\ge n_{\rm open}\eta_{\rm floor}\).

### 2.2 Stage 1: integer/rational geometric bounds and exact rejection criterion

For a child with metric \(A_c\), centre \(c_c\), and diagonal/separable coordinate pair \((\lambda,s)\) with \(\lambda>0\), \(|s|\le1/2\),
\[
  \sum_{k\in\mathbb Z}e^{-\pi\lambda(k-s)^2}
  \le f(\lambda,s):=e^{-\pi\lambda s^2}
   +\frac{2e^{-\pi\lambda(1-|s|)^2}}{1-e^{-2\pi\lambda}}.
  \tag{2.1}
\]
*Proof.* Term \(k=0\) contributes \(e^{-\pi\lambda s^2}\). For \(k\ne0\), distances on both sides are at least \(1-|s|\) for the nearest term and grow by at least \(2\) in square between successive terms because \((m+1-|s|)^2-(m-|s|)^2=2(m-|s|)+1\ge2\) for \(m\ge1\); hence their sum is at most \(2e^{-\pi\lambda(1-|s|)^2}/(1-e^{-2\pi\lambda})\). \(\square\)

For diagonal \(A\), \(B_c=\prod_{j=1}^s f(\lambda_j,s_j)\) with \(\lambda_j=(A_c)_{jj}\); for correlated \(A_c\), let \(\lambda_{\rm lo}=1/\max_i\sum_j|(A_c^{-1})_{ij}|\), a certified rational lower bound on \(\lambda_{\min}(A_c)\), and use \(B_c=\prod_j f(\lambda_{\rm lo},s_j)\) (because \(\|x\|_{A_c}^2\ge\lambda_{\rm lo}\|x\|_2^2\)). All evaluations use outward interval arithmetic (`mp.iv`, `GEO_DPS=60`) and yield a certified upper endpoint \(B_i^+\ge|S_i|\).

**Exact safe rejection criterion.** With current ledger \(A\), \(n\) open items, and reserved floor \(\eta_{\rm floor}\), rejecting item \(i\) and charging \(B_i^+\) is certified safe iff
\[
  A+B_i^++(n-1)\eta_{\rm floor}\le E.
  \tag{2.2}
\]
The evolving fair-share rule \(B_i^+\le R_{\rm budget}/n_{\rm open}\) used in the script implies (2.2) because then \(R_{\rm budget}'=R_{\rm budget}-B_i^+\ge R_{\rm budget}(n-1)/n\ge(n-1)\eta_{\rm floor}\). Items are processed in ascending certified bound order (ties by mask); rejecting tiny items raises the fair share for larger ones. **Certificate:** item mask, stage=1, \(B^-\le|S_i|\le B^+\), charge \(B_i^+\), decision share \(R/n\), and the verified inequality (2.2) / \(B_i^+\le\) share. Cost: \(O(2^s s)\) interval multiplications plus \(2s\) exponential factor evaluations per case (no lattice sum).

### 2.3 Stage 2/3: coarse certified evaluation, precision doubling, global acceptance

For a ladder \(k=0,\dots,K_{\rm uni}\) of pairs \((\text{dps}_k,R_k)\) increasing in precision and box radius, an evaluated item \(i\) at level \(k\) returns a certified complex rectangle \(I_i^{(k)}\) containing \(w_iS_i\), midpoint \(m_i^{(k)}\), and certified radius
\[
  r_i^{(k)}=\operatorname{rad}(I_i^{(k)})\quad\text{(roundoff + tail included)}.
\]
For a diagonal child we evaluate the 1-D box \(\lfloor c-R\rfloor\dots\lceil c+R\rceil\) and add the explicit tail
\[
  \Delta_{1D}(\lambda,R)=\frac{2e^{-\pi\lambda R^2}}{1-e^{-\pi\lambda(2R+1)}}
  \tag{2.3}
\]
as a symmetric rectangle radius; correlated controls use the full box plus \(\lambda_{\rm lo}\) union tail \(\sum_j\Delta_{1D}(\lambda_{\rm lo},R)S_{1D}(\lambda_{\rm lo})^{s-1}\) with \(S_{1D}\le1+2e^{-\pi\lambda_{\rm lo}/4}/(1-e^{-2\pi\lambda_{\rm lo}})\). Child products/sums use interval multiplication/addition.

**Global acceptance/rejection rule.** After any pass,
\[
  \text{accept current levels iff}\quad
  A_{\rm rej}+\sum_{i\in\text{active}}r_i^{(k_i)}\le E
  \quad\text{and (in rounding mode) the final rounding cell is certified.}
  \tag{2.4}
\]
If (2.4) fails, a **low-precision pass has failed globally**; refine the active child with largest current \(r_i\) to level \(k_i+1\) (deterministic tie by mask), updating the ledger, until (2.4) holds; never exceed \(K_{\rm uni}\).

**Uniform baseline.** \(K_{\rm uni}\) is the smallest ladder level with \(\max_i r_i^{(K_{\rm uni})}\le\eta_{\rm floor}=E/(4J_0)\). The uniform strategy evaluates every one of the \(J_0\) children once at \(K_{\rm uni}\); its total charge is at most \(J_0\eta_{\rm floor}=E/4\) and its certificate contains one record per child. It is the same-library conservative baseline. (For our separable children, charged work counts each child call as if its 1-D factors were computed independently; the script internally shares 1-D factors across children for speed, applied identically to both strategies; correlated controls execute full boxes per child.)

**Exact final certificate.** Final certified ball is
\[
  S\in B\!\left(m_{\rm tot}=\sum_{i\in\text{active}}m_i,\quad
  T=A_{\rm rej}+\sum_{i\in\text{active}}r_i\right)\subset
  \mathbb R^2,\qquad T\le E.
  \tag{2.5}
\]
Mode R: if the real interval \([\operatorname{Re}m_{\rm tot}-T,\operatorname{Re}m_{\rm tot}+T]\) lies strictly in one cell \([k-1/2,k+1/2]\), nearest-integer rounding to \(k\) is certified for every value in the ball (if not, extra rounding-driven refinements are charged in the same way). Mode P (\(P=32\)): \(E=2^{-(P+1)}\); rounding each component to \(P\) fractional bits adds at most \(2^{-(P+1)}\), so the final error bound is \(T+2^{-(P+1)}\le2^{-P}\).

**Dominance note on rejection after evaluation.** Once a coarse enclosure \(I_i\) has been computed, replacing it by zero costs \(U_i=\max_{z\in I_i}|z|\ge r_i\), while accepting its midpoint costs only \(r_i\). Hence rigorous rejection after evaluation is always weakly dominated by coarse acceptance in budget terms; genuine savings from rejection occur **before** evaluation (Stage 1) or when dropping an entire subtree avoids descendant calls. Our Stage 2 therefore refines rather than discards evaluated items.

---

## 3. Toy implementation and test suite

- **Library/precision:** Python 3.13.14, `mpmath 1.3.0` interval arithmetic `mpmath.iv` (outward rounding); scalar accounting `mp.mp.dps=140`; Stage-1 bounds at interval `dps=60`; ladder `(dps,R) = (10,1),(18,2),(32,3),(56,4),(90,5)` corresponding to ≈33/60/106/186/299 bits; auxiliary reference enclosures at `dps=70`, \(R=14\) (diagonal) / \(R=7\) (correlated). No `gmpy2`/`flint` installed.
- **Cases:** 130 instances = modes R/P × dimensions \(s=2,\dots,8\) × families {generic, narrow, cancel_exact, cancel_near, wide, thresh_below, thresh_above, lead_below, lead_above} + correlated \(s=2,3\) controls in both modes.
  - `generic`: varying metrics \(a_j\in\{\tfrac12,1,\tfrac32,2\}\), centres, quadratic/linear phases.
  - `narrow`: \(a_j=8\), integer centre, generic phases (children other than the leading parity class decay strongly).
  - `cancel_exact`: coordinate 0 has \(a_0=2,c_0=\tfrac12,b_0=\tfrac12,q_{2,0}=0\); pairing \(z_0\leftrightarrow1-z_0\) cancels exactly, so true sum is exactly 0. `cancel_near`: \(c_0=501/1000\).
  - `wide`: \(a_j=\tfrac18,c_j=\tfrac12,b_j=\tfrac15\) all \(j\); broad Gaussians, coarse bounds stay large.
  - `thresh_below/above`: symmetric \(c_j=\tfrac12,a_j=a\), all \(2^s\) child bounds equal \(B(a)\); \(a\) tuned on a \(10^{-6}\) rational grid just below/above fair share \(E/2^s\).
  - `lead_below/above`: \(c_j=3/10\), child distances \(3/20\) (leading mask 0) and \(7/20\); unique leading child bound tuned across its evolving fair-share decision threshold.
  - `correlated`: non-diagonal rational \(A,C\) in \(s=2,3\), full Cartesian box enclosures with the \(\lambda_{\rm lo}\) tail.
- **Determinism:** all rational parameters fixed; threshold tuning is deterministic binary search; no randomness.

---

## 4. Results

### 4.1 Aggregate saving by dimension (all families)

| mode | s | cases | U.calls | S.calls | saved calls | saved terms | saved term·dps | Stage-1 rejects | cert final ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| R | 2 | 10 | 40 | 24 | 0.4000 | 0.3462 | 0.3131 | 20 | 1.040 |
| R | 3 | 10 | 80 | 50 | 0.3750 | 0.2733 | 0.3752 | 38 | 1.059 |
| R | 4 | 9 | 144 | 72 | 0.5000 | 0.4953 | 0.5668 | 88 | 1.026 |
| R | 5 | 9 | 288 | 129 | 0.5521 | 0.5419 | 0.5991 | 191 | 1.012 |
| R | 6 | 9 | 576 | 225 | 0.6094 | 0.5890 | 0.6172 | 418 | 0.992 |
| R | 7 | 9 | 1152 | 531 | 0.5391 | 0.4836 | 0.3937 | 840 | 0.997 |
| R | 8 | 9 | 2304 | 1031 | 0.5525 | 0.4843 | 0.3629 | 1740 | 0.999 |
| P | 2 | 10 | 40 | 57 | −0.4250 | −0.3957 | −0.2240 | 14 | 1.072 |
| P | 3 | 10 | 80 | 115 | −0.4375 | −0.3264 | −0.2194 | 27 | 1.095 |
| P | 4 | 9 | 144 | 195 | −0.3542 | −0.3645 | −0.2910 | 58 | 1.090 |
| P | 5 | 9 | 288 | 389 | −0.3507 | −0.3785 | −0.3455 | 121 | 1.094 |
| P | 6 | 9 | 576 | 773 | −0.3420 | −0.3782 | −0.3617 | 248 | 1.094 |
| P | 7 | 9 | 1152 | 1540 | −0.3368 | −0.3776 | −0.3696 | 503 | 1.093 |
| P | 8 | 9 | 2304 | 3074 | −0.3342 | −0.3780 | −0.3758 | 1014 | 1.093 |

(Each dimension set includes threshold/threshold-leading controls that are very favourable to Stage 1; per-family table below separates the regimes.)

### 4.2 Per-family savings and losses

| mode | family | n | U.calls | S.calls | saved calls | saved terms | saved term·dps | U.charge sum | S.charge sum |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| R | generic | 7 | 508 | 71 | **0.8602** | 0.9120 | 0.9482 | 2.18e−2 | 6.44e−1 |
| R | narrow | 7 | 508 | 7 | **0.9862** | 0.9916 | 0.9916 | 9.28e−10 | 2.20e−9 |
| R | cancel_exact | 7 | 508 | 68 | 0.8661 | 0.8878 | 0.8878 | 2.37e−4 | 7.86e−1 |
| R | cancel_near | 7 | 508 | 68 | 0.8661 | 0.8878 | 0.8878 | 2.37e−4 | 7.86e−1 |
| R | wide | 7 | 508 | 1321 | **−1.600** | −0.9048 | **−0.2335** | 3.12e−2 | 8.04e−1 |
| R | correlated | 2 | 12 | 12 | 0 | 0 | 0 | 2.89e−4 | 2.89e−4 |
| R | thresh_below | 7 | 508 | 0 | **1.000** | 1.000 | 1.000 | 2.60e−5 | 1.75 |
| R | thresh_above | 7 | 508 | 508 | 0 | 0 | 0 | 2.60e−5 | 2.60e−5 |
| R | lead_below | 7 | 508 | 0 | **1.000** | 1.000 | 1.000 | 2.58e−6 | 1.75 |
| R | lead_above | 7 | 508 | 7 | 0.9862 | 0.9902 | 0.9902 | 2.58e−6 | 8.24e−1 |
| P | generic | 7 | 508 | 1016 | **−1.000** | −0.2507 | **+0.4211** | 9.60e−19 | 2.40e−10 |
| P | narrow | 7 | 508 | 45 | **0.9114** | 0.9556 | 0.9722 | 1.69e−17 | 2.51e−10 |
| P | cancel_exact | 7 | 508 | 1016 | **−1.000** | −0.6667 | −0.3704 | 9.60e−18 | 9.60e−18 |
| P | cancel_near | 7 | 508 | 1016 | **−1.000** | −0.6667 | −0.3704 | 1.02e−17 | 1.02e−17 |
| P | wide | 7 | 508 | 2511 | **−3.943** | −2.285 | **−0.8438** | 7.63e−15 | 7.06e−10 |
| P | correlated | 2 | 12 | 24 | −1.000 | −0.3077 | −0.1709 | 4.34e−18 | 4.34e−18 |
| P | thresh_below | 7 | 508 | 0 | 1.000 | 1.000 | 1.000 | 4.60e−19 | 8.15e−10 |
| P | thresh_above | 7 | 508 | 508 | 0 | 0 | 0 | 4.67e−19 | 4.67e−19 |
| P | lead_below | 7 | 508 | 0 | 1.000 | 1.000 | 1.000 | 5.86e−19 | 8.15e−10 |
| P | lead_above | 7 | 508 | 7 | 0.9862 | 0.9902 | 0.9902 | 5.72e−19 | 3.25e−15 |

Charges are sums over dimensions; every individual case satisfies \(T\le E\), and every baseline charge satisfies \(T\le E/4\) (max uniform \(T/E=0.1222\); max staged \(T/E=0.9999999242\)).

### 4.3 Threshold controls

- **Symmetric threshold controls (all children tied at \(B(a)\)):** tuned rational grid gaps \(|B(a)-\sigma|/\sigma\) range from \(1.6\times10^{-8}\) to \(5.1\times10^{-6}\) across 14 dim/mode pairs. Below threshold (14 cases): all \(2^s\) children rejected at **0 evaluations**, total charge \(=J_0B<E\) with rounding cell certified (e.g. \(s=8,R\): \(B^+=0.00097655945<\sigma=0.0009765625\), 0 calls vs 256 uniform calls, charge 0.24999922). Above threshold (14 cases): **0 children rejected**, all evaluate as in uniform (0% saving). The cost jumps from zero to full \(J_0\) evaluations at the threshold inequality.
- **Asymmetric leading-contribution controls:** unique leading child mask 0; satellites rejected in both below/above cases. Below threshold (14 cases): leading child rejected too, all children rejected, 0 calls. Above threshold (14 cases): only the leading child remains active (exactly \(J_0-1\) satellites rejected, 1 call vs \(J_0\) uniform calls; e.g. \(s=8,R\): 255 rejected, 1 call, leading bound \(B^+\) exceeds residual budget \(E-\sum_{\rm sat}B^+\); \(s=8,P\): 255 rejected, 1 call). Relative gap between leading bound and its decision share is down to \(1.6\times10^{-8}\) (`TL_above_s2_P`).

### 4.4 Cost accounting totals

| mode | cases | U.calls | S.calls | saved calls | U.terms | S.terms | saved term·dps | Stage-1 rejects | recomputations | failed coarse passes | cert bytes U / S trace / S final |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| R | 65 | 4584 | 2062 | 0.5502 | 148016 | 74737 | 0.4084 | 3335 | 813 | 7 | 315283 / 499587 (1.59×) / 315686 (1.001×) |
| P | 65 | 4584 | 6143 | −0.3401 | 193600 | 266579 | −0.3678 | 1985 | 3544 | 35 | 313307 / 663784 (2.12×) / 342393 (1.093×) |

- **Interpretation of savings:** R-mode dominates because \(E=1/4\) (≈2 bits) is loose relative to children whose geometric bounds or coarse radii are small; Stage 1 rejects 3335/4584 calls. Mode P (32-bit absolute target) has tiny per-child fair share, so fewer terms are geometrically negligible (1985 rejected calls mostly from narrow and threshold families; e.g. `N_s8_P`: 247/256 rejected, 9 active, 10 calls vs 256 uniform, saving 96.1% calls; the 8 single-flip children are retained because their bounds exceed the share—global budget prevents over-rejection). Mode P generic/cancel/wide/correlated lose calls because every child matters, the level-0 coarse pass fails the global budget, and all active terms are recomputed one level higher. Yet `generic P` saves 42% term·dps because the lower levels (dps 10/18/32) are cheaper than the uniform level even when attempted twice; raw calls/terms are worse.
- **Precision saved:** mean interval dps per accepted child drops where coarse levels are accepted (e.g. `W_s8_P` mean 50.69 vs uniform 90; `G_s8_P` 14.8 vs 32); uniform baseline uses one conservative level for all children.
- **Failed lower-precision passes / recomputation:** tracked as `coarse_pass_failed` (7 R, 35 P global coarse failures) and `recomputations` (813 R, 3544 P, including rounding-cell-driven extra refinements in R); each failed pass/recompute is fully charged as additional child calls and term evaluations.
- **Stored certificates:** minimal final-only staged certificates cost 1.001× (R) / 1.093× (P) uniform bytes; retaining the full refinement trace costs 1.59× / 2.12×. Certificate sizes are exact JSON byte counts of records with 24-digit charges, level/dps/R, and rejected/active actions.
- **Final rounding proof:** 130/130 uniform and 130/130 staged final rounding certificates passed. R mode: real interval lies strictly inside a single nearest-integer cell. P mode: \(T+2^{-(P+1)}\le2^{-P}\) in every case. Auxiliary high-precision references (not part of the proof) lie in every certified ball; exact-cancellation reference residual max \(|\operatorname{Re}|+|\operatorname{Im}|=2.73\times10^{-72}\); all reference-containment checks passed.

### 4.5 Certified proof vs empirical checks

- **Certified (proof chain in script):** exact rational parity-split identities over all cases/masks; interval geometric bounds (2.1) at dps=60; outward-rounded box sums + tail bounds (2.3); radius safety margin; Stage-1 rejection share inequalities (2.2) for every rejected mask (3335+1985 assertions); global ledger \(T\le E\) on all 130 staged cases and \(T\le E/4\) on all uniform cases; uniform level cap (staged never exceeds \(K_{\rm uni}\)); 130/130 final rounding certificates; exact cancellation reference only as auxiliary.
- **Empirical/auxiliary (not proof):** high-precision reference enclosures (`dps=70`) used to check containment and exact-cancel residual; timing and memory; the separable factor cache affects measured wall time but charged call/term counts use the unshared per-child model for both strategies. Rigor trusts `mpmath.iv` outward rounding (no formal verification of mpmath; `mpmath` version stated).

---

## 5. Stopping rule assessment and scope

- **Stopping rule triggered on difficult controls.** The designated difficult set (wide + exact/near cancel, both modes) has \(n=42\); staged calls exceed uniform calls on \(28/42\) cases, mean saved calls \(= -0.9583\). Wide cases use 2.60× (R) and 4.94× (P) the uniform call count (+160% / +394%); exact/near-cancel at fixed 32-bit target use 2× calls, 1.67× terms and 1.37× term·dps (+100%, +67%, +37%) relative to uniform (R-mode cancellation still gains because Stage-1 rejects small off-centre children before the cancelling pair is evaluated; this is not a gain of the cancellation itself). Generic P-mode loses 2× calls and 25% terms, though it gains 42% term·dps.
- **Conclusion / stopping rule.** **Stop** staged refinement as a general-purpose optimization: when coarse geometric bounds stay above the global share until nearly full precision (wide, high-precision targets), repeated coarse passes and recomputation exceed the uniform strategy. **Retain** only (i) certified Stage-1 geometric rejection (zero-evaluation drops, especially strong for narrow/localized Gaussians and high-dimensional rounding-scale budgets) and (ii) global-budget coarse acceptance in easy/rejection-heavy regimes, with the explicit ledger and final rounding certificate. The threshold controls show that this boundary is sharp and must be decided by the certified global inequality, not by local magnitude heuristics.
- **Caveats / non-claims.** The toy splits only once into \(2^s\) parity children and evaluates leaves by certified truncation; it is not Zhang's one-child Gram recursion, where savings would behave differently. Separable diagonal instances are a feasible scaled surrogate for dimensions 2–8; only correlated \(s=2,3\) controls test non-diagonal boxes. Charged work uses an unshared per-child cost model (script shares 1-D factors internally for speed). No \(O(n^{1/3})\), practical ECDLP, subexhaustive, asymptotic or leading-constant claim is made; C11-20's own stopping rule is applied and satisfied on the difficult control set.

## 6. Reproducibility

Run from `workspace` in a standard shell with UTF-8 output:

```text
python -u c11_staged_precision_toy.py > c11_staged_precision_output.txt
```

The script is deterministic (fixed rational parameters, deterministic threshold binary search, no randomness), uses only the Python standard library and `mpmath.iv`, and prints the complete transcript saved in `c11_staged_precision_output.txt`. Recorded run: **7050/7050 assertions passed, 0 failed, 78.61 s total**, peak traced Python memory 74.79 MiB; the saved output was normalized to UTF-8 after capture.
