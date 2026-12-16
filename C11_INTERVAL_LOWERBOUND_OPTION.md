# C11-18 — Restricted lower bound for multiscale interval approximation

**Date:** 16 Dec 2026  
**Track:** EC / audit-verification  
**Sources used:** `CODEX_NEXT_IDEAS_11.md` C11-18; Zhang official TeX `windows.tex` (§9), `arithmetic.tex` (§8), `shells.tex` (§6), `tate.tex` (§7), `cost.tex` (§10); `CODEX9_INTERVAL_PRUNING_OPTION.md` and `codex9_interval_pruning.py`/output; `PAPER_THETA_GAUSSIAN_IDEAS.md`; `RESEARCH_LOG.md` Sec.303/316; C11-14 interval-colour extraction (`C11_INTERVAL_SYMMETRY_OPTION.md` §1.2).  
**Deliverables (only these new files were created):**
`C11_INTERVAL_LOWERBOUND_OPTION.md`, `c11_interval_lowerbound_toy.py`,
`c11_interval_lowerbound_output.txt`. No existing file was modified.  
**Evidence labels:** **PROOF** = exact algebra; **TOY/CERT** = finite exact-algebra, interval-certified dual, or MILP/optimization computation on small fixtures; **STRUCTURAL/UNPROVEN** = extrapolation or absence of a general proof.  
**Reproducibility:** `python c11_interval_lowerbound_toy.py > c11_interval_lowerbound_output.txt` (see §8; saved run **29.51 s**, **64/64 assertions passed**, deterministic apart from per-stage timing lines).

**Scope statement.** This is a representation lower bound for a single interval/window in the restricted one-dimensional localized Gaussian-difference dictionary extracted from `windows.tex` §9.2, plus its tensor-product extension on independent coordinate axes. It is not a lower bound for arbitrary algorithms, arbitrary affine interval systems, or Zhang's full evaluator; no \(O(n^{1/3})\), practical-ECDLP, or leading-constant claim is made.

---

## 0. Bottom line

| Question | Result |
|---|---|
| **Admissible class and target (PROOF/definition)** | For \(L=2^K\), interval \(I=[0,L)\), \(\beta=a-\tfrac12=-\tfrac12\), \(A_0=4\), \(J=\lceil\log_2(2A_0L)\rceil=K+3\). Dictionary \(D_K=\{E_0\}\cup\{b_j,r_j:1\le j\le J\}\) with \(1+2J=2K+7\) columns: coarse smoothed window \(E_0=E_{\sigma_0}\), and left/right endpoint differences \(b_j=F(2^jt)-F(2^{j-1}t)\), \(r_j=F(2^j(t-1))-F(2^{j-1}(t-1))\), \(t=(u+\tfrac12)/L\). Exact paper representation \(E_0+\sum_{j=1}^J(b_j-r_j)=E_{\sigma_J}\) uses all \(2K+7\) columns with coefficients \(\pm1\); interval-certified boundary error \(\le5.83\times10^{-24}\) (paper's stated tail bound \(e^{-\pi A_0^2}\)). |
| **Sample matrix \(1,2,4,\dots\)** | Rows \(1,2,\dots,2^{K-2}\) plus boundaries \(-1,0,L-1,L\): sample matrix has full row rank and condition number \(203,231,252,289\) for \(K=4,6,8,10\) (well-conditioned). But the full integer-grid float matrix has numerical condition \(\sim10^{22}\)–\(10^{23}\): finest-scale columns are nearly collinear/negligible on \(\mathbb Z\), so exact/interval arithmetic is essential for grid-wide claims. |
| **Interior dyadic distances alone are a trap (TOY/CERT)** | Sampling only \(1,2,\dots,64\) for \(K=8\) (no boundary/outside rows), unrestricted 3-term combination \(E_0,b_1,r_1\) gets max error \(3.92\times10^{-4}\) (coeffs up to \(7.7\)) but full-grid error \(1.070\). Exact interpolation of 9 sample+boundary rows by 9 columns has condition \(982\), max coefficient \(14.8\), sample error \(2.2\times10^{-16}\), full-grid error \(0.498\). Sample-only locality claims fail under unrestricted cancellation. |
| **Bounded amplification (CERT)** | LP dual \( \mathrm{bound}(B)=\max_{\|y\|_1\le1}[y^Tt-B\|A^Ty\|_\infty]\) gives **certified** lower bounds for every coefficient vector supported on *any* subset with \(\|c\|_1\le B\). For \(|c_j|\le1\) and \(m\) columns (\(B=m\)), interval-certified examples: \(K=8,B=16\Rightarrow\) error \(\ge0.04710\); \(K=8,B=18\Rightarrow\ge0.00508\); \(K=10,B=18\Rightarrow\ge0.06687\). The largest \(m\) with positive dual bound is \(11,15,19,23\) for \(K=4,6,8,10\), i.e. \(m_{\rm crit}=2K+3=\Theta(\log L)\); for fixed \(C\), \(m_{\rm crit}\propto1/C\). |
| **Unrestricted signed coefficients** | Full-grid exact MILP (cap \(1000\), never approached): \(K=6\) errors \(0.1092,0.0417,0.0207,0.00207\) at \(m=6,8,12,14\); \(K=8\) errors \(\ge0.1753\) for \(m\le6\). Greedy upper thresholds: \(K=8,10\) reach error \(\le0.05\) at \(m=10,12\) and \(\le0.01\) at \(m=17,21\). Still linear in \(K=\log_2L\) on the full grid, but **no unrestricted theorem is claimed**: without a coefficient/l1 bound the same certificates vanish, and sample-row cancellation breaks elementary locality. |
| **Controls** | Truncated scales \(J'<J\) at \(K=6\): \(\pm1\) error \(0.105\) at \(J'=6\), \(0.00609\) at \(J'=7\), tiny at \(J'=8,9\); even unrestricted optimization leaves \(0.085\) at \(J'=5\), \(0.0021\) at \(J'=6\). Single-column artificial targets \(b_4\) and \(E_0\) have 0 error with 1 term; short intervals \(L=1,2,4,8\) need only \(3,5,5,7\) terms for error \(<0.01\). No fixed \(L\)-independent lower bound. |
| **Tensor product** | For independent axes and tensor-product dictionary, \(y=y_1\otimes y_2\) gives \(\tau=\tau_1\tau_2\), \(\delta=\delta_1\delta_2\), so bounded-coefficient error \(\ge\tau_1\tau_2-B\delta_1\delta_2\): term threshold is the product of 1D thresholds. \(K=4\) certified: \(\tau_1=0.4798542,\delta_1=0.0494295\), ratio \(9.708\); tensor ratio \(94.24\), certified lower bound \(0.034798\) for \(\|c\|_1\le80\). Exact 2D product uses \(15^2=225\) terms; shared-scale diagonal subsets fail (full-grid errors \(0.546\) for 15 terms, \(0.451\) for 29 terms). Outer parameters are shared, inner group count \(\prod_i(1+2J_i)=15^2\) is a product. |
| **Verdict** | In the stated restricted 1D dictionary class with **bounded amplification** (\(|c_j|\le C\) or \(\|c\|_1=O(\log L)\)), the \(\Omega(\log L)\) scale-location lower bound holds on the tested finite \(K\)s with interval certificates and exact linear scaling \(m_{\rm crit}\approx2K+3\). For **unrestricted signed coefficients**, the full-grid computed optimum still needs \(\Theta(\log L)\) terms in tested cases, but elementary locality is evaded by cancellation/interpolation on sample rows and no proof exists without an amplification assumption. Zhang's actual §9.2 group expansion has per-group coefficients \(\pm1\) and sums **all** \(N_G\) groups; the bounded result matches that decomposition, while it does not rule out a hypothetical unrestricted recombination outside it. |

---

## 1. Admissible representation class and target window

### 1.1 Extraction from `windows.tex` §9.2

Let \(\Phi(x)=\int_{-\infty}^x e^{-\pi v^2}dv\) and \(F(x)=\Phi(x)-\tfrac12=\int_0^x e^{-\pi v^2}dv\) (odd). For the integer interval \([a,a+L)\) put \(\beta=a-\tfrac12\). `windows.tex` defines

\[
E_\sigma(u)=\Phi\!\left(\frac{u-\beta}{\sigma}\right)-\Phi\!\left(\frac{u-\beta-L}{\sigma}\right),
\qquad \sigma_j=\frac{L}{2^j},\quad j=0,\dots,J,
\]

with \(T_0=M+b+d+32\), \(A_0^2\ge4T_0\) a power of two, and
\(J=\lceil\log_2(2A_0L)\rceil\). It uses the identity

\[
E_{\sigma_0}+\sum_{j=1}^{J}\bigl(E_{\sigma_j}-E_{2\sigma_j}\bigr)=E_{\sigma_J},
\tag{1.1}
\]

which telescopes exactly (this is why the last-scale error is the only smoothing error). Separating the two half-integer endpoints at finer scales, and writing \(t=(u-\beta)/L\), gives, up to signs, the factors

\[
f(x)=F(x)-F(y),\qquad y=x-1\ \text{or}\ x/2 .
\]

For the normalized target \(I=[0,L)\), \(L=2^K\), \(a=0\), \(\beta=-\tfrac12\), define the **admitted dictionary** \(D_K\):

\[
\begin{aligned}
E_0(u)&=F\!\left(\frac{u+\frac12}{L}\right)-F\!\left(\frac{u+\frac12-L}{L}\right),\\
b_j(u)&=F\!\left(\frac{2^j(u+\frac12)}{L}\right)-F\!\left(\frac{2^{j-1}(u+\frac12)}{L}\right),\\
r_j(u)&=F\!\left(\frac{2^j(u+\frac12-L)}{L}\right)-F\!\left(\frac{2^{j-1}(u+\frac12-L)}{L}\right),
\qquad 1\le j\le J .
\end{aligned}
\tag{1.2}
\]

Here \(E_0\) is the coarse endpoint-paired group; \(b_j\) is the left-endpoint fine factor, localized near \(u=-\tfrac12\) at scale \(\sigma_j=L/2^j\); \(r_j\) is the right-endpoint fine factor, localized near \(u=L-\tfrac12\) at scale \(\sigma_j\), with paper sign \(-1\). The group count is

\[
|D_K|=1+2J=2K+7,\qquad J=K+3\quad(A_0=4).
\tag{1.3}
\]

The exact paper representation of the smoothed window is

\[
E_{\sigma_J}(u)=E_0(u)+\sum_{j=1}^{J}b_j(u)-\sum_{j=1}^{J}r_j(u),
\tag{1.4}
\]

with every coefficient \(\pm1\). The target is the integer window
\(T_K(u)=\mathbf 1_{[0,L)}(u)\) for \(u\in\mathbb Z\); uniform absolute error means
\(\|g-T_K\|_\infty=\sup_{u\in\mathbb Z}|g(u)-T_K(u)|\).

### 1.2 Coefficient classes compared

1. **Paper per-group coefficients (PROOF):** \(S=D_K\), \(c=(\pm1)\), all \(1+2J\) groups. Error \(\le e^{-\pi A_0^2}\) by `windows.tex` (our interval check gives \(\le5.83\times10^{-24}\) at \(A_0=4\)).
2. **Bounded amplification \(\mathcal B(C,m)\) (CERT):**
   \[
   g(u)=\sum_{\mathrm{col}\in S} c_{\mathrm{col}}\,\phi_{\mathrm{col}}(u),
   \qquad |S|\le m,\quad |c_{\mathrm{col}}|\le C
   \quad\Longrightarrow\quad \|c\|_1\le Cm .
   \tag{1.5}
   \]
   We actually certify the larger \(\ell^1\)-ball \(\|c\|_1\le B\) for every vector supported on **any** subset of \(D_K\). In scale-location terms, a fine scale \(j\) contributes the pair \((b_j,r_j)\), so \(m\) columns correspond to roughly \(m/2\) fine scale locations (plus the coarse \(E_0\)).
3. **Unrestricted signed \(\mathcal U(m)\) (TOY only):** at most \(m\) columns of \(D_K\), arbitrary real coefficients \(c\in\mathbb R^m\) (or with a large numerical cap \(10^3\) in MILP).

The actual `windows.tex` evaluator sums all \(1+2J_i\) groups per interval; it does not sparsify. The lower bound below concerns how many of those groups/scales a uniform approximation can omit or replace inside the restricted dictionary.

---

## 2. Evaluation matrix, exact telescoping, and conditioning

For each \(K=4,6,8,10\), the script builds the full integer grid
\(u\in\mathbb Z\cap[-2,L+1]\) and the **sample grid**

\[
S_K=\{-1,0\}\cup\{2^m:0\le m\le K-2\}\cup\{L-1,L\},
\tag{2.1}
\]

i.e. boundary pairs plus interior dyadic distances \(1,2,\dots,2^{K-2}\), and the interval count \(1..2^{K-2}\) in the output. (The script also separately runs the interior-only sample \(1,2,\dots,2^{K-2}\) to expose the sample-only trap, §4.) Columns are ordered
\(E_0,b_1,\dots,b_J,r_1,\dots,r_J\). The explicit full sample matrix for \(K=4\) is printed in the saved output (Part 1); for example the \(K=4\) row \(u=0\) is
\([0.523633,0.031027,\dots,0.160396,0.098951,0.006094,0,\dots,0,-0.007584,-0.000001,\dots]\), reflecting the coarse window \(E_0\approx0.5\) in the interior and the localized fine factors.

| \(K\) | \(L\) | \(J\) | full rows | sample rows | cols | sample rank | sample cond | full-grid float cond | exact \(\pm1\) max residual (full/sample) | interval tail bound |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 16 | 7 | 20 | 7 | 15 | 7/7 | 203 | \(2.35\times10^{22}\) | \(2.22\times10^{-16}\) / \(2.22\times10^{-16}\) | \(5.83\times10^{-24}\) |
| 6 | 64 | 9 | 68 | 9 | 19 | 9/9 | 231 | \(1.04\times10^{23}\) | \(2.22\times10^{-16}\) / \(2.78\times10^{-17}\) | \(5.83\times10^{-24}\) |
| 8 | 256 | 11 | 260 | 11 | 23 | 11/11 | 252 | \(2.01\times10^{23}\) | \(2.22\times10^{-16}\) / \(5.55\times10^{-17}\) | \(5.83\times10^{-24}\) |
| 10 | 1024 | 13 | 1028 | 13 | 27 | 13/13 | 289 | \(2.29\times10^{23}\) | \(2.22\times10^{-16}\) / \(1.11\times10^{-16}\) | \(5.83\times10^{-24}\) |

Notes (TOY/CERT):

* The sample matrix is full row rank and moderately conditioned (\(\kappa_2\sim200\)–\(300\)).
* The full integer-grid float matrix has singular values down to \(\sim10^{-22}\) because the finest-scale columns are nearly collinear on \(\mathbb Z\): e.g. at \(K=8\), \(b_{10}\) and \(b_{11}\) are supported on \(\{-1,0\}\) to leading order with values \(\propto(-1,+1)\) and become independent only through \(\sim10^{-14}\) Gaussian tails; likewise the finest columns are exponentially negligible in the interior. Bare double precision is therefore not adequate for grid-wide threshold decisions; the certified duals use `mpmath.iv` at `DPS=80`, outward-rounded Taylor series for \(F\) with a geometric tail bound, and exact rational dual weights.
* The exact telescoping residual is machine rounding; the interval boundary check for \(E_{\sigma_J}\) gives \(\le5.828\times10^{-24}\) at \(u=0,1,L-1,L\) (consistent with the paper's conservative \(e^{-\pi A_0^2}\approx1.37\times10^{-22}\), since \(E_{\sigma_J}(0)=1-\Phi(4)\)).

---

## 3. Bounded amplification: interference/response dual certificates

### 3.1 Dual certificate and its scope (PROOF)

Let \(A\in\mathbb R^{r\times n}\) be the evaluation matrix on a row set \(U\) (full grid or sample grid), target vector \(t\in\mathbb R^r\). For any rational \(y\in\mathbb Q^r\) with \(\|y\|_1\le1\) and any \(c\) supported on any column subset with \(\|c\|_1\le B\),

\[
\|Ac-t\|_\infty\;\ge\; y^Tt - B\,\max_{j}|y^TA_{\cdot j}|.
\tag{3.1}
\]

Indeed \(y^T(Ac-t)=\sum_j c_j y^TA_{\cdot j}-y^Tt\), so
\(|y^T(Ac-t)|\le\|Ac-t\|_\infty\|y\|_1\le\|Ac-t\|_\infty\). This is a **universal** certificate against every subset of columns (not just a chosen subset). The best certificate is the LP

\[
\mathrm{bound}(B)=\max_{\|y\|_1\le1}\left(y^Tt-B\max_j|y^TA_{\cdot j}|\right).
\tag{3.2}
\]

For \(m\) columns with \(|c_j|\le C\), \(B=Cm\); for unit paper coefficients \(C=1\). The certificate is valid for the full infinite integer grid if the rows \(U\) include all integers (we use the full finite integer support of the nonzero columns; both endpoints and all interior integers are included, and columns decay outside \([0,L]\) exponentially). Each output certificate is quantized to rational \(y\) (denominator \(D=\sum|y_i|\le1\), 24 bits), then \(\tau_{\rm low}\le y^Tt\) and \(\delta_{\rm up}\ge\max_j|y^TA_j|\) are computed by interval arithmetic; the printed lower bound is \(\tau_{\rm low}-B\delta_{\rm up}>0\).

### 3.2 Numerical LP bounds (TOY; certified examples below)

For \(C=1\), selected \(m\) values on the full integer grid:

| \(K\) | \(L\) | cols | \(\mathrm{bound}(m)\) for \(C=1\) at selected \(m\) | \(m_{\rm crit}\) with bound \(>10^{-4}\) |
|---:|---:|---:|---|---:|
| 4 | 16 | 15 | \(m=1:0.4764,\ 5:0.2327,\ 8:0.0980,\ 10:0.01126\) | \(11\) |
| 6 | 64 | 19 | \(m=1:0.4986,\ 6:0.2735,\ 10:0.1367,\ 12:0.0713,\ 14:0.00732\) | \(15\) |
| 8 | 256 | 23 | \(m=1:0.5042,\ 6:0.3226,\ 12:0.1404,\ 16:0.04711,\ 18:0.00508\) | \(19\) |
| 10 | 1024 | 27 | \(m=1:0.5056,\ 6:0.3462,\ 12:0.1782,\ 16:0.1004,\ 18:0.0669,\ 22:0.00388,\ 23:0.00027\) | \(23\) |

Critical \(m\) (largest \(m\) with LP bound \(>10^{-4}\)) for scaled coefficient caps \(C\), and for comparison the boundary+dyadic sample grid:

| \(K\) | full \(C=1\) | full \(C=2\) | full \(C=4\) | full \(C=8\) | sample grid \(C=1\) (boundary+dyadic+L-1,L) |
|---:|---:|---:|---:|---:|---:|
| 4 | 11 | 5 | 2 | 1 | 9 |
| 6 | 15 | 7 | 3 | 1 | 11 |
| 8 | 19 | 9 | 4 | 2 | 13 |
| 10 | 23 | 11 | 5 | 2 | 15 |

The full-grid \(C=1\) critical counts are \(11,15,19,23=2K+3\) (out of \(2K+7\) columns). Thus for fixed \(C\), any approximation with \(\|c\|_1\le Cm\) that beats the certified positive error bound must use
\(m\gtrsim (2K+3)/C\) columns, i.e. \(\Omega(\log L)\) scale locations. The sample-grid critical count is smaller by about 4–8 columns (it omits interior scale-resolution rows), confirming that the full-grid/dense response rows matter. For \(C=2,4,8\) the linear-in-\(K\) growth persists but becomes visible only at larger \(K\), as expected from \(m_{\rm crit}\approx(2K+3)/C\).

### 3.3 Certified interval examples (CERT)

Quantized rational response vectors, `DPS=80` interval arithmetic, `Q=10^7`:

| \(K\) | \(C,m\) | LP float | support nz | denominator bits | \(\tau_{\rm low}\) | \(\delta_{\rm up}\) | certified lower bound | pass |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 4 | \(1,10\) | \(0.011257\) | 9 | 24 | \(0.44304674\) | \(0.04317898\) | \(0.01125691\) | True |
| 6 | \(1,14\) | \(0.007322\) | 13 | 24 | \(0.4058572\) | \(0.02846686\) | \(0.00732119\) | True |
| 8 | \(1,16\) | \(0.047105\) | 17 | 24 | \(0.3870222\) | \(0.02124485\) | \(0.04710465\) | True |
| 10 | \(1,18\) | \(0.066871\) | 21 | 24 | \(0.35228713\) | \(0.01585653\) | \(0.06686957\) | True |
| 8 | \(1,18\) | \(0.005078\) | 17 | 24 | — | — | \(0.00507824\) | True |

(Support column counts are the exact nonzero rational entries after quantization; e.g. \(K=8,B=16\) has 17 nonzero rows.)

### 3.4 Response function separating scales (TOY/CERT)

The dual vector \(y\) is the separated-scale response function. For \(K=8,B=16\), its nonzero rows (rounded) are concentrated on the boundary pair and geometric interior shells:

\[
(-2,-0.0503),\,(-1,-0.1756),\,(0,-0.0525),\,(3,0.0089),\,(4,0.0697),\,
(16,0.0749),\,(17,0.0077),\,(61,0.0647),\,(62,0.0111),\,
(193,0.0772),\,(238,0.0101),\,(239,0.0728),\,(251,0.0697),\dots
\]

and symmetric near \(L\). The alternating signs across geometrically spaced shells cancel the smooth tails of coarser Gaussian differences; the small value \(\delta_{\rm up}=0.0212\) is the residual response leak of every admitted column to this functional. The residual payoff is \(\tau_{\rm low}=0.3870\). This is the concrete dual "response at geometrically separated distances from the endpoint" sought in C11-18: a bounded-amplification combination of fewer than \(m_{\rm crit}\) scales cannot make its responses vanish at all shells simultaneously.

**What is proven vs open here:** the interval certificates rigorously prove the listed lower bounds for \(K=4,6,8,10\) (and the exact telescoping identity for all \(K\)). The observed exact linear law \(m_{\rm crit}=2K+3\) gives strong STRUCTURAL evidence for all \(K\), but a closed-form all-\(K\) rational dual family is not written out here; we stop at the certified finite range rather than claim an unchecked all-\(K\) theorem.

---

## 4. Unrestricted signed coefficients: cancellation and conditioning

### 4.1 Full-grid sparse MILP (TOY; cap \(|c_j|\le1000\) nonbinding)

Exact \(m\)-sparse Chebyshev optima on the full integer grid (HiGHS status 0 = proven optimum; optimal coefficients stay \(\le5.82\), far below cap; so no high-amplification solution was needed on the full grid at these \(m\)):

| \(K\) | \(m=1\) | \(m=2\) | \(m=3\) | \(m=4\) | \(m=5\) | \(m=6\) | \(m=8\) | \(m=10\) | \(m=12\) | \(m=14\) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 0.4924 | 0.4912 | 0.2360 | 0.2340 | 0.1250 | 0.1092 | 0.04165 | 0.02501 | 0.02071 | 0.002066 |
| 8 | 0.4981 | 0.4981 | 0.2672 | 0.2668 | 0.1753 | 0.1753 | — | — | — | — |

For \(K=6\), min \(m\) for error \(<0.05\) is \(8\), and for \(<0.01\) it lies in \(\{13,14\}\) (error \(0.0207\) at \(m=12\), \(0.00207\) at \(m=14\)). For \(K=8\), \(m\le6\) cannot beat \(0.1753\). Chosen optima naturally pair left/right columns at the same scale (e.g. \(K=8,m=5\): \(E_0,b_3,b_7,r_3,r_7\)), consistent with scale-location counting.

Backward greedy elimination on the full grid (achievable upper bounds on minimal \(m\), unrestricted coefficients; selected thresholds):

| \(K\) | error \(\le0.05\) | error \(\le0.02\) | error \(\le0.01\) | error \(\le0.003\) | examples \((m:\text{error})\) |
|---:|---:|---:|---:|---:|---|
| 8 | \(m=10\) | \(m=17\) | \(m=17\) | \(m=17\) | \(m=10:0.0482,\ 16:0.0206,\ 17:0.00207,\ 18:0.00206,\ 20:0.0000\) |
| 10 | \(m=12\) | \(m=21\) | \(m=21\) | \(m=21\) | \(m=12:0.0483,\ 20:0.0206,\ 21:0.00206,\ 22:0.00206,\ 24:0.0000\) |

Thus the unrestricted full-grid optimum still grows linearly in \(K=\log_2L\) (e.g. \(m\approx K+2\) for \(0.05\), \(m\approx2K+1\) for \(0.01\)), i.e. \(\Theta(\log L)\). The values at \(m=17/21\) are \(\sim0.002\) because the remaining finest scales are below the integer-grid resolution until all \(2K+7\) columns are present.

### 4.2 Why no unrestricted theorem is claimed: cancellation/conditioning traps (TOY)

Unrestricted signed coefficients can exploit smooth-tail cancellation and interpolation on sparse sample sets:

| Experiment (\(K=8\), \(L=256\)) | rows/cols | condition / max coefficient | sample error | full-grid uniform error |
|---|---|---:|---:|---:|
| Interior dyadic rows only \(1,2,\dots,64\) | 7 rows, 3 cols \(E_0,b_1,r_1\) | max\(|c|=7.74\) | \(3.92\times10^{-4}\) | **1.070** |
| Same interior rows, 4 cols adding \(b_4\) | 7 rows, 4 cols | max\(|c|=7.79\) | \(6.8\times10^{-5}\) | **1.072** |
| Boundary+dyadic sample rows (11 rows), 6 cols \(E_0,b_2,b_4,b_6,b_8,r_2\) | 11 rows, 6 cols | max\(|c|=128\) | \(0.0213\) | **20.22** |
| Exact interpolation on 9 rows \(\{-1,0,1,2,4,8,16,32,64\}\), cols \(E_0,b_2,\dots,b_9\) | 9 rows, 9 cols | \(\kappa=982\), max\(|c|=14.8\), alternating signs | \(2.2\times10^{-16}\) | **0.4981** |
| Alternate exact interpolant \(E_0,b_2,\dots,b_8,b_{10}\) | 9 rows, 9 cols | \(\kappa=1.23\times10^4\), max\(|c|=240\) | exact | **0.4981** |

Mechanism: on the interior dyadic distances the target is simply the constant \(1\); the coarse window \(E_0\) is almost flat (\(\approx0.50\)–\(0.71\)) and the coarse bump \(b_1\) rises monotonically, so \(2.1E_0-2.8b_1\) is flat to \(0.033\) (and 3 terms reach \(4\times10^{-4}\)). Adding boundary/outside rows forces the step transition; with sparse rows, ill-conditioned columns allow large alternating coefficients to fit the rows exactly while exploding between them. Therefore:

* An elementary locality proof based only on the interior distances \(1,2,4,\dots\) is **false for unrestricted signed coefficients**.
* Even with boundary rows, unrestricted coefficients exploit near-collinear finest/coarse columns and cancellation; a uniform-grid proof cannot be derived from the sample matrix alone.
* On the full integer grid, MILP/greedy evidence still shows \(\Theta(\log L)\) terms, but **the lower-bound proof requires a coefficient/amplification bound**. That assumption is absent if one allows arbitrary signed linear recombination outside Zhang's actual §9.2 group sum. It is present in Zhang's actual evaluator only in the limited sense that each of the \(N_G\) admitted groups has coefficient \(\pm1\) (the outer interpolation/Fourier weights are shared across groups and rational); the evaluator does not truncate to a small subset—it pays the full \(N_G\). We therefore stop the unrestricted theorem here and do not overclaim beyond the restricted bounded class.

---

## 5. Controls: truncated scales and artificial easy intervals

### 5.1 Truncated scale collections (\(K=6,L=64,J_{\rm full}=9\); full integer grid)

| \(J'\) | cols \(1+2J'\) | paper \(\pm1\) truncation error \(E_{\sigma_{J'}}\) | best unrestricted error (max\(|c|\)) | best \(|c|\le1\) error |
|---:|---:|---:|---:|---:|
| 1 | 3 | 0.484379 | 0.463993 (3.53) | 0.484379 |
| 2 | 5 | 0.468782 | 0.410349 (6.04) | 0.468782 |
| 3 | 7 | 0.437755 | 0.326008 (6.99) | 0.437755 |
| 4 | 9 | 0.377016 | 0.208480 (5.81) | 0.377016 |
| 5 | 11 | 0.265442 | 0.085328 (3.75) | 0.265442 |
| 6 | 13 | 0.105046 | 0.002122 (1.76) | 0.105046 |
| 7 | 15 | 0.006094 | 0.000000 (1.06) | 0.006094 |
| 8 | 17 | 0.000000 | 0.000000 (1.06) | 0.000000 |
| 9 | 19 | 0.000000 | 0.000000 (1.06) | 0.000000 |

Interpretation: truncating at \(J'\le5\) leaves error \(\ge0.085\) even with unrestricted re-optimization; \(J'=6\) reduces unrestricted error to \(0.0021\) by re-tuning coefficients to integer values, while \(\pm1\) truncation still has \(0.105\); \(J'=7\) reaches \(0.0061\), and \(J'=8,9\) are below float resolution (tail at \(A_0=2\) is already \(\sim2.7\times10^{-7}\); \(A_0=4\) is \(\sim5.8\times10^{-24}\)). This matches `windows.tex`: \(J=\lceil\log_2(2A_0L)\rceil\) is the scale budget needed for the chosen smoothing tail; dropping more than about two finest scales is not repaired by coefficient optimization.

### 5.2 Artificial easy intervals/targets

* **Single-column targets:** if the target is one admitted column (e.g. \(b_4\) or \(E_0\)), 1 term gives exact error \(0\) (`0.000e+00`); the dual bound correctly cannot certify a \(\log L\) lower bound there.
* **Short intervals:** \(K=0,1,2,3\) (\(L=1,2,4,8\)), exact MILP min \(m\) for error \(<0.01\) is \(3,5,5,7\) (out of \(7,9,11,13\) columns). These are \(O(1)\) / small, not growing with a long interval; they confirm the lower bound is a long-window phenomenon (\(\Omega(\log L)\), not a universal constant lower bound).
* **Boundary/outside rows:** removing \(-1,0,L-1,L\) from the sample matrix creates the cancellation trap of §4.2; including them is necessary for testing uniform window approximation, and the full integer grid is the actual target of Theorem 9.1.

---

## 6. Tensor-product behavior across coordinates/scales

Consider two independent coordinates with intervals of lengths \(L_1,L_2\) (normalized powers of two), 1D dictionaries \(D_{K_1},D_{K_2}\), and the tensor dictionary
\[
\Phi_{j,k}(u,v)=\phi_j(u)\psi_k(v),\qquad \phi_j\in D_{K_1},\ \psi_k\in D_{K_2}.
\]
The product target is \(T(u,v)=T_{K_1}(u)T_{K_2}(v)\). `windows.tex` expands the product of interval indicators as a Cartesian product of group choices, giving exactly
\[
N_G=\prod_{i=1}^{d}(1+2J_i)=\prod_{i=1}^{d}(2K_i+7)
\tag{6.1}
\]
groups for \(d\) independent intervals (with all coefficients \(\pm1\)).

### 6.1 Tensor dual algebra (PROOF/TOY)

If \(y_1\) certifies 1D parameters \((\tau_1,\delta_1)\) with \(\|y_1\|_1=1\) and \(y_2\) similarly, then \(y=y_1\otimes y_2\) has \(\|y\|_1=1\) and

\[
y^TT=\tau_1\tau_2,\qquad
\max_{j,k}|y^T\Phi_{j,k}|=\delta_1\delta_2 .
\]

Hence for every tensor-product coefficient array supported on any subset with \(\|c\|_1\le B_2\),

\[
\|A_2c-T\|_\infty\;\ge\;\tau_1\tau_2-B_2\,\delta_1\delta_2
= \delta_1\delta_2\left(\frac{\tau_1\tau_2}{\delta_1\delta_2}-B_2\right).
\tag{6.2}
\]

For \(|c_{jk}|\le C\) and \(M\) tensor terms, \(B_2=CM\), so the term threshold is
\[
M\;<\;\frac{1}{C}\frac{\tau_1}{\delta_1}\frac{\tau_2}{\delta_2},
\tag{6.3}
\]
the **product of the two one-dimensional thresholds**, not their sum. Multiplying by the same outer weights/dual certificates does not reduce this count: the outer \(\epsilon\)-interpolation, \(t\)-nodes, half-grid \(R\), Fourier weights and CRT data are shared across groups (they add no multiplicative group count), but each tensor group must still be summed.

### 6.2 Explicit 2D toy (\(K_1=K_2=4\), \(L_1=L_2=16\))

* 1D full grid: 20 rows, 15 columns. At \(B_1=5\), interval-certified dual gives
  \(\tau_{1,\rm low}=0.4798542\), \(\delta_{1,\rm up}=0.0494295\), lower bound \(0.23270669\).
* Tensor dual: \(\tau_{2,\rm low}=0.23026005\), \(\delta_{2,\rm up}=0.00244328\), ratio \(\approx94.242\). Certified tensor bounds \(\tau_2-B_2\delta_2\):
  \(B_2=20:0.18139\), \(40:0.13253\), \(60:0.08366\), \(80:0.03480\) (\(>0.03\), PASS).
  A single tensor term with \(|c|\le1\) has \(B_2=1\); the threshold is \(B_2<94.24\).
* Exact product representation uses \(15^2=225\) terms with coefficients \(\pm1\); full \(20\times20\) grid error \(4.44\times10^{-16}\).
* Shared-scale diagonal subset \(j=k\) (15 terms): best full-grid error \(0.5459\) (max coeff \(77.3\)).
* Same scale-label pairs (29 terms): best full-grid error \(0.4511\) (max coeff \(1.03\times10^8\)). Huge cancellation does not rescue shared-scale sharing.
* Product comparison: 1D critical \(C=1\) column count is \(11\) at \(K=4\); product \(\approx121\), tensor ratio \(94.2\) (slightly lower because the \(B_1=5\) dual is not the optimal \(B_1=10\) ratio; both are \(\Theta((\log L)^2)\) vs \(225=15^2\)). With the 1D critical dual at \(B=10\), the tensor product of thresholds is \(11^2=121\); the exact combinatorics is \(15^2\).

**Caveat:** this tensor argument assumes independent coordinate axes and the pure tensor-product dictionary (the setting where intervals multiply as \(\phi_j(u)\psi_k(v)\)). For dependent affine forms \(p_i(z)\) in `arithmetic.tex`/`windows.tex` (which Theorem 9.1 explicitly allows: “the affine functions may be dependent”), the target product is restricted to a lower-dimensional slice and no tensor-product lower bound is claimed; `windows.tex` still uses the product count \(N_G=\prod_i(1+2J_i)\) over its algebraic expansion regardless of dependence, but a sparse alternative could potentially exploit slice geometry. This is outside the present restricted-class statement.

---

## 7. Cost accounting, precision, and stopping rules

### 7.1 Toy costs and bit lengths (saved run)

| Item | Cost / value |
|---|---|
| Matrix construction | \(O(|U|\cdot(1+2J))\) float evaluations; e.g. \(K=10\): \(1028\times27=27{,}756\) entries, coarse fixed grids; sample grid \(13\times27\). |
| LP duals | HiGHS LPs on \(r\le1028\) rows, \(2r+1\le2057\) variables, \(2c+1\le55\) constraints; all dual-table solves <1 s each; MILP solves dominate script runtime. |
| MILP (unrestricted sparse) | \(K=6\) 10 solves ~2.4 s; \(K=8,m\le6\) ~12.3 s; all status 0, coefficient cap \(1000\) never approached (max observed 5.82); status/time reported per row. |
| Greedy backward elimination | \(K=8,10\) all-subset-removal sweeps ~1.4 s + ~8 s; used only for achievable upper thresholds. |
| Interval certificates | `DPS=80`; Taylor series \(N=400\) with tail ratio \(\le\pi x^2/402\le0.126\) for \(|x|\le4\), odd symmetry, tail bound \(e^{-\pi x^2}/(2\pi x)\) for \(|x|>4\); each certificate has support \(9\)–\(21\) rows, denominator \(24\) bits after quantization \(Q=10^7\); interval widths \(\sim10^{-80}\) in \(F\), certified lower margins \(0.0051\)–\(0.067\). |
| Coeff/bit lengths | Paper exact representation: coefficients \(\pm1\) (1 bit each), \(2K+7\) columns; unrestricted full-grid optima: max coefficient \(1.0\)–\(5.82\) (3–4 bits); sample interpolation coefficients: \(14.8\) (\(\sim4\) bits) at \(\kappa=982\), or \(240\) (\(\sim8\) bits) at \(\kappa=1.23\times10^4\); sample+boundary sparse MILP uses coefficients \(\sim128\) on tiny columns with full-grid amplification error \(20\)–\(41\). |
| Conditioning | Sample matrix \(\kappa_2\approx203\)–\(289\); full integer-grid float matrix \(\kappa_{\rm num}\sim10^{22}\)–\(10^{23}\) due to near-collinear finest-scale columns; exact rational/high-precision or interval arithmetic is required for grid-wide certification. |
| Precision | All dual certificates use outward-rounded interval arithmetic at 80 decimal digits; no pruning/threshold decision uses bare floats. |
| Tensor toy | 1D \(20\times15\), tensor grid \(400\times225\); exact product representation and two LP diagonal controls <0.1 s; interval tensor bound obtained algebraically from certified 1D intervals (no new 2D interval evaluations needed). |
| Total script | **29.51 s** on this machine (Python 3.13.14, `mpmath` 1.3.0, `scipy` 1.18.1, `numpy` 2.5.5), deterministic seedless; **64/64 assertions passed**, saved transcript `c11_interval_lowerbound_output.txt`. |

### 7.2 Cost in the actual evaluator (where this bites)

`arithmetic.tex` §8 defines the window call (8.1) with \(d'\) intervals and `windows.tex` §9.2 gives
\(N_G=\prod_i(1+2J_i)\) groups, each expanded into endpoint-difference factors and then into extrapolation/Fourier/short-box work; `cost.tex` charges \(N_0\le D^*Y^2\) node calls and local node work with the \(D^*Y^4 n^{d/2}\) term. Our lower bound does **not** add a new cost to the paper's algorithm: the paper already sums all groups (it uses the exact telescoping identity (1.4)). It says that any attempt to replace the \(\Theta(\log L)\)-scale group collection by a *sparse bounded-amplification subcollection* in the same localized dictionary fails uniformly at the boundary; reducing the scale count requires leaving this restricted representation class (e.g. different basis/factorization or coefficient-unbounded cancellation). Because \(J_i=\lceil\log_2(2A_0L_i)\rceil\) and \(\log_2(2L_i)=O(X_n)\), the product \(\prod_i(1+2J_i)\) is the same \((O(1+\log L))^d\) scale already charged in `windows.tex` (and the \(w=1/2\) term in C9-3/cost exponent remains unchanged). No improvement in \(\sqrt{12}\), \(w\), \(O(n^{1/3})\), or practical ECDLP follows here.

### 7.3 Stopping rules

1. **Stop the unrestricted signed version** if no coefficient-norm/amplification assumption is allowed: sample-row cancellation/interpolation (§4.2) defeats elementary locality; full-grid evidence is not a proof for arbitrary unbounded coefficients. State explicitly: the certified theorem is only for \(\mathcal B(C,m)\)/\(\|c\|_1\le B\).
2. **Do not use interior sample distances \(1,2,4,\dots\) alone** as a test set: they can be fit by 2–3 coarse-scale terms to \(4\times10^{-4}\) while the full-grid error exceeds \(1\). Use boundary/outside rows plus the full integer grid or an omega/dual certificate that controls all integer points.
3. **Stop before extrapolating the finite certified \(K=4,6,8,10\) threshold to an all-\(K\) theorem** unless a closed-form rational dual \(y_K\) (or exact recurrence) is exhibited. The observed exact law \(m_{\rm crit}=2K+3\) is structural evidence, not an all-\(K\) theorem.
4. **Stop any bare-float pruning/approximation decision on the full integer grid:** the full matrix has numerical condition \(\sim10^{23}\); use exact rational or outward-rounded interval arithmetic at sufficient precision.
5. **Do not apply this tensor-product statement to dependent affine forms** or to arbitrary `arithmetic.tex` window sums without proving the slice/tensor reduction; the theorem's actual §9.1 interval system allows dependent \(p_i(z)\).
6. **If a proof requires the bounded-amplification assumption absent from a proposed evaluator's representation class, stop and report the gap.** Zhang's actual §9.2 evaluator uses \(\pm1\) per-group coefficients and evaluates all \(N_G\) groups, so the bounded variant is faithful to that evaluator; a hypothetical sparse unrestricted recombination is not covered.

---

## 8. Reproducibility and file map

```
python c11_interval_lowerbound_toy.py > c11_interval_lowerbound_output.txt
```

Script sections: Part 0 utilities (`mpmath.iv` 80-digit interval \(F\), float matrices, LP/MILP helpers); Part 1 matrices, exact telescoping, SVD/conditioning, explicit \(K=4\) sample matrix; Part 2 bounded dual LP tables and interval-certified rational duals; Part 3 unrestricted MILP, sample-trap cancellation/interpolation controls, backward greedy; Part 4 truncated scales and artificial easy intervals; Part 5 tensor-product 2D toy and certified product bound. Saved run: **64 assertions passed, 0 failed, 29.51 s** (deterministic apart from printed timings). No existing file was modified.
