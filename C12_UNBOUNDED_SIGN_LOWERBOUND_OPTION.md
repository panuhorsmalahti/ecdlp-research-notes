# C12-20 — Certifying interval complexity for unbounded signs by annihilation

**Date:** 17 Dec 2026  
**Task:** `CODEX_NEXT_IDEAS_12.md` Idea 20 ("Galactic — certify interval complexity for unbounded signs by annihilation").  
**Predecessors consulted:** `C11_INTERVAL_LOWERBOUND_OPTION.md`, `C11_INTERVAL_LOWERBOUND_AUDIT.md`, `C11_FIRST_PREFIX_OPTION.md` (and the C11/C10 interval notes referenced there). The finite bounded-amplification results of C11-18 are not repeated here; this note attacks the **unrestricted signed coefficient** case by exact support-dependent annihilation.  
**Deliverables (only these new files were created):**
- `C12_UNBOUNDED_SIGN_LOWERBOUND_OPTION.md` (this report),
- `c12_unbounded_sign_lowerbound_toy.py` (deterministic standard-library Python, fixed-point rational interval arithmetic at 200 decimal digits),
- `c12_unbounded_sign_lowerbound_output.txt` (saved transcript: **91 assertions passed, 0 failed; 38.54 s**).

No existing file was modified. No subagent or Codex request was launched.

**Evidence labels.** **PROVEN** = exact algebra/linear algebra valid for all real coefficients. **CERT** = rigorous finite computation using rational interval endpoints (`Fraction`/fixed-point integers) on explicit rational dual certificates or explicit rational coefficient vectors. **TOY** = finite empirical/control computation or extrapolation observed only on tested instances. **UNPROVEN** = any all-\(K\), asymptotic, arbitrary-algorithm, or general-curve claim (none is made).

**Scope statement.** This is a restricted finite-\(K\) lower-bound investigation inside the one-dimensional localized Gaussian-difference dictionary \(D_K\) extracted from `windows.tex` §9.2 and used in C11-18, on the boundary+exterior row panel \(U_{\rm be}\) and on the finite integer grid \(U_{\rm full}\). It is not a lower bound for arbitrary algorithms, arbitrary affine interval systems, Zhang's full evaluator, or general curves. **No \(O(n^{1/3})\), practical-ECDLP, generic-curve, all-\(K\), or leading-constant claim is made.** The stopping verdict is **STOP asymptotic claim** (Section 7).

---

## 0. Bottom line

| Question | Result |
|---|---|
| **Unbounded-sign dual lemma (PROVEN)** | For row matrix \(A_S\in\mathbb R^{r\times |S|}\), target \(t\in\mathbb R^r\), and any exact annihilator \(y\in\mathbb R^r\) with \(A_S^Ty=0\), every **arbitrary real** coefficient vector \(c\in\mathbb R^{|S|}\) satisfies \(\|A_Sc-t\|_\infty\ge |y^Tt|/\|y\|_1\). No coefficient-norm bound is needed. Exact orthogonality is essential: an approximate dual \(A_S^Ty\ne0\) gives no bound because \(c_j\) is unbounded. C11-18's bounded-amplification dual does **not** cover this case. |
| **Exact elimination construction (PROVEN)** | Choose \(m=|S|\) pivot rows \(P\) with \(B=A_S[P]\) invertible and one extra row \(q\notin P\); solve \(B^Tz=A_S[q]^T\) exactly; set \(y_q=1,\ y_P=-z,\ y_{\text{other}}=0\). Then \(A_S^Ty=0\) exactly and the bound is \(|t_q-z^Tt_P|/(1+\|z\|_1)\). Interval LU only encloses \(z\); orthogonality is algebraic, not numerical. For missing-block certificates one common \(y_B\) annihilates all columns \(D_K\setminus B\). |
| **Rigorous interval engine (CERT)** | Fixed-point rational intervals at \(P=200\) decimal digits; Machin bracket for \(\pi\) width \(2.22\times10^{-198}\); odd Taylor series + tail bound for \(F(x)=\int_0^x e^{-\pi v^2}dv\). Max dictionary column interval width \(1.037635\times10^{-87}\) (K=4,6,8). Exact telescoping \(E_0+\sum_{j=1}^J(b_j-r_j)=E_{\sigma_J}\) verified with 0 overlap failures on every full-grid row; paper \(\pm1\) full-grid residual \(\le5.828019\times10^{-24}\) (at u=-1); boundary smoothing error same. |
| **Boundary+exterior panel \(U_{\rm be}\)** (K=4 exhaustive m=1..7; K=6 exhaustive m=1..4; CERT/TOY) | K=4 certified/unresolved: m=1 15/0 (min 0.443828), m=2 105/0 (0.242478), m=3 453/2 (0.0779607), m=4 1341/24 (0.0642932), m=5 2871/132 (5.45107e-4), m=6 4566/439 (5.45105e-4), m=7 5186/1249 (9.25013e-85). K=6: m=1 19/0 (0.485132), m=2 171/0 (0.248111), m=3 949/20 (0.0613098), m=4 3586/290 (0.0612817). Unresolved supports are near-singular mixed fine-scale supports whose exact rank relies on opposite-boundary tails below \(10^{-200}\); they are not claimed impossible to certify with a different/stronger precision or symmetry argument. Example exact-symmetry support \(\{b_5,b_6,b_7\}\) at K=4 is annihilated by \(y=1\) at \(u=-1,0\) with exact bound \(1/2\). |
| **Unrestricted interpolation on \(U_{\rm be}\) vs full grid (CERT/TOY)** | The 8-column support \(S_{\rm int}=\{E_0,b_1,b_2,b_3,b_4,r_1,r_2,r_3\}\) fits the 8 boundary+exterior rows with residual intervals containing 0; max coefficient upper 5.895 (K=4) and **477.2** (K=6); yet its full-grid error is certified \(\ge0.495477\) (K=4) and \(\ge61.68898\) (K=6). Boundary+exterior rows alone cannot certify full-rank 8-column supports; unrestricted interpolation is a row-panel trap. |
| **Full dictionary comparison (CERT/TOY, finite grid only)** | Paper \(\pm1\) vector gives finite-grid residual \(\le5.828019\times10^{-24}\). An explicit rational perturbation of the paper vector (max deviation from \(\pm1\): \(2.178028\times10^{-17}\), max coefficient \(1.000000\)) fits the finite full grid to residual **\(\le1.037635\times10^{-87}\)** at K=4,6,8 (residual interval max width \(2.075269\times10^{-87}\), at the interval floor). In contrast, the full-dictionary exact dual positivity was **not certified at \(P=200\)** for K=4,6,8 (all candidate pairings straddled 0). Finite-grid full-dictionary certification is limited by conditioning/precision, not by the paper smoothing tail. |
| **Grouped missing-scale-pair certificates (CERT)** | K=4 (15 cols,J=7): per-\(m\) families \(s=J-m\) all pass, 126 certificates; uniform bounds by \(m=1..6\): \(9.66206\times10^{-2},\,6.69384\times10^{-2},\,1.94912\times10^{-2},\,1.79398\times10^{-3},\,8.97344\times10^{-9},\,6.56190\times10^{-28}\). Single-column family 15 certs: uniform proper-support bound \(2.95260\times10^{-28}\) (missing \(b_7\)). K=6 (19 cols,J=9): 510 certificates all pass; bounds by \(m=1..8\): \(1.61839\times10^{-1},\,1.19320\times10^{-1},\,6.65095\times10^{-2},\,1.71053\times10^{-2},\,1.69239\times10^{-2},\,1.41307\times10^{-3},\,7.79668\times10^{-9},\,8.10139\times10^{-29}\). Single-column family 19 certs: uniform proper-support bound \(9.63468\times10^{-30}\) (missing \(r_9\)). K=8 (23 cols,J=11, **bounded check**): missing-pair family 11 certs uniform \(1.91853\times10^{-28}\) for all supports \(m\le10\); single-column family 23 certs uniform \(2.77390\times10^{-30}\) for all proper supports; the 2046-block full \(s=1..10\) family was not run. |
| **Conditioning / cost / storage (CERT)** | Unique \(F\) arguments evaluated: 288 (K=4), 1320 (K=6), 6192 (K=8 cumulative full-grid control). Max interval width of solved \(z\): \(9.36\times10^{-64}\) (K=4), \(1.07\times10^{-63}\) (K=6), \(9.54\times10^{-64}\) (K=8). Grouped certificates stored: 141 (K=4), 529 (K=6), 34 (K=8 bounded); estimated storage 43.0 KiB, 162.8 KiB, 11.8 KiB. Global interval-operation counters: iadd 674,635; isub 9,099,677; imul 11,178,171; idiv 965,889. Full transcript runtime 38.54 s. |
| **Stopping verdict** | **STOP asymptotic claim; finite CERT bounds only.** Exact annihilators are positive in every tested block, but margins collapse as fine scales are omitted (single-column worst bounds \(2.95\times10^{-28}, 9.63\times10^{-30}, 2.77\times10^{-30}\) for K=4,6,8). Grouping by missing scale pairs needs \(\sum_{s=1}^{J-1}\binom{J}{s}=2^J-2\) certificates: 126, 510, 2046 for K=4,6,8, exponential in \(K=\log_2L\) (polynomial only in \(L=2^K\)). No uniform block lemma with nondegenerate margin was found. C11-18's bounded-amplification dual does not suffice for unbounded signs. |

---

## 1. Dictionary, row panels, target, and exact telescoping

### 1.1 Objects (same restricted dictionary as C11-18)

For \(L=2^K\), \(J=K+3\) (\(A_0=4\)), let \(F(x)=\int_0^x e^{-\pi v^2}dv=\Phi(x)-\tfrac12\), odd. Define
\[
E_0(u)=F\!\Bigl(\frac{u+\tfrac12}{L}\Bigr)-F\!\Bigl(\frac{u+\tfrac12-L}{L}\Bigr),
\]
\[
b_j(u)=F\!\Bigl(\frac{2^j(u+\tfrac12)}{L}\Bigr)-F\!\Bigl(\frac{2^{j-1}(u+\tfrac12)}{L}\Bigr),\qquad
r_j(u)=F\!\Bigl(\frac{2^j(u+\tfrac12-L)}{L}\Bigr)-F\!\Bigl(\frac{2^{j-1}(u+\tfrac12-L)}{L}\Bigr),
\quad 1\le j\le J.
\]
The dictionary is \(D_K=\{E_0\}\cup\{b_j,r_j:1\le j\le J\}\), with \(1+2J=2K+7\) columns. The target is \(T_K(u)=\mathbf 1_{0\le u<L}\). Define the symmetric windows
\[
E_{\sigma_j}(u)=F\!\Bigl(\frac{2^j(u+\tfrac12)}{L}\Bigr)-F\!\Bigl(\frac{2^j(u+\tfrac12-L)}{L}\Bigr),\qquad j=0,\dots,J,
\]
so \(E_{\sigma_0}=E_0\) and \(b_j-r_j=E_{\sigma_j}-E_{\sigma_{j-1}}\). Therefore, exactly as a symbolic identity,
\[
E_0+\sum_{j=1}^J\bigl(b_j(u)-r_j(u)\bigr)=E_{\sigma_J}(u).
\tag{1.1}
\]
At the boundary \(u=0\) (and \(u=L-1\)), \(E_{\sigma_J}(0)=\Phi(4)-\Phi(-124)=1-(1-\Phi(4))\) with \(1-\Phi(4)=5.8280191989\ldots\times10^{-24}\); on all integers the paper \(\pm1\) vector in (1.1) approximates \(T_K\) within that tail.

**Row panels.**
\[
U_{\rm be}(K)=\{-2,-1,0,1,L-2,L-1,L,L+1\}\quad (8\text{ rows}),
\]
\[
U_{\rm full}(K)=\mathbb Z\cap[-2,L+1]\quad (20,68,260\text{ rows for }K=4,6,8).
\]
\(U_{\rm be}\) is the requested boundary+exterior panel (two interior boundary-adjacent rows and two exterior rows at each end). \(U_{\rm full}\) is the same finite integer grid used in C11-18; any dual certificate on \(U_{\rm be}\) or \(U_{\rm full}\) is valid for the uniform norm on all of \(\mathbb Z\) because \(\sup_{\mathbb Z}\ge\sup_U\).

### 1.2 Rigorous rational interval values (CERT)

All \(F\)-evaluations use fixed-point rational intervals with scale \(S=10^{200}\) (200 decimal digits):
- \(\pi\) is bracketed by Machin's formula \(\pi=16\arctan(1/5)-4\arctan(1/239)\) with exact alternating-series fractions; the resulting scaled bracket has width \(222\) units, i.e. \(2.22\times10^{-198}\).
- For \(|x|\le9\), \(F(x)=\sum_{n\ge0}(-\pi)^n x^{2n+1}/(n!(2n+1))\) is summed with interval term enclosures until the term upper bound is below \(10^{-150}\) and the tail ratio is at most \(1/2\); the geometric remainder is added outward. For \(|x|>9\), odd symmetry and the bound \(\int_x^\infty e^{-\pi v^2}dv\le e^{-\pi x^2}/(2\pi x)\) give the interval \([1/2-10^{-110},1/2]\) (true tail at \(x=9\) is below \(10^{-112}\)). All inputs are rationals with power-of-two denominators, exactly representable at scale \(S\).
- The resulting maximum dictionary column interval width is \(1.037635\times10^{-87}\) for K=4,6,8. Unique \(F\)-arguments: 288 (K=4), 1320 (K=6), 6192 (K=8 full-grid cumulative).

**Checks in Part 1 of the transcript (all passed):**
- K=4 and K=6: exact telescoping identity (1.1) evaluated independently on both sides on every \(u\in U_{\rm full}\): **0 overlap failures**; maximum sum interval width \(2.075269\times10^{-87}\).
- Paper \(\pm1\) full-grid residual upper bound \(5.828019\times10^{-24}\) at \(u=-1\); boundary smoothing error \(|1-E_{\sigma_J}(0)|\) upper bound \(5.828019\times10^{-24}\).
- Exact oddness of the interval expression: \(F_{\rm iv}(-x)=-F_{\rm iv}(x)\) as interval identity (used in the symmetry control of Section 3).

---

## 2. Unbounded-sign annihilation: exact dual lemma and elimination

### 2.1 Lemma (PROVEN)

Let \(A_S\in\mathbb R^{r\times m}\) be any row evaluation matrix for support \(S\) of \(m\) dictionary columns, \(t\in\mathbb R^r\) the target values, and \(c\in\mathbb R^m\) **arbitrary** (unbounded, no norm restriction). If \(y\in\mathbb R^r\) satisfies \(A_S^Ty=0\) exactly, then
\[
\|A_Sc-t\|_\infty\;\ge\;\frac{|y^Tt|}{\|y\|_1}.
\tag{2.1}
\]
*Proof.* \(y^T(A_Sc-t)=-y^Tt\), while \(|y^T(A_Sc-t)|\le\|y\|_1\|A_Sc-t\|_\infty\). Divide by \(\|y\|_1\) (nonzero). \(\square\)

**Why C11-18's bounded dual is insufficient.** C11-18 used \(\|A_Sc-t\|_\infty\ge y^Tt-B\max_j|y^TA_j|\) for \(\|c\|_1\le B\). For unbounded \(c\) that inequality is vacuous as soon as any \(y^TA_j\ne0\): taking \(c_j\to\infty\) with the sign of \(y^TA_j\) makes the right-hand side negative. Thus for unbounded signs the annihilator must be **exactly** orthogonal, not approximately orthogonal, and the bound is support-dependent (one \(y\) per support/block).

### 2.2 Exact elimination construction (PROVEN)

Fix support \(S\) with \(m\) columns and row set \(U\) of size \(r>m\). Choose \(m\) pivot rows \(P\subset U\) such that the square matrix \(B=A_S[P]\in\mathbb R^{m\times m}\) is invertible, and one extra row \(q\in U\setminus P\). Solve
\[
B^Tz=A_S[q]^T\qquad (z\in\mathbb R^m)
\tag{2.2}
\]
exactly (e.g. by Cramer's rule / exact elimination). Define
\[
y_q=1,\qquad y_{P_i}=-z_i\quad(1\le i\le m),\qquad y_{\text{other rows}}=0.
\]
Then for every support column \(j\),
\[
(A_S^Ty)_j = A_S[q,j]-\sum_i B_{i,j}z_i = A_S[q,j]-(B^Tz)_j=0
\]
identically as real algebra. The bound (2.1) becomes
\[
\|A_Sc-t\|_\infty\;\ge\;\frac{|t_q-z^Tt_P|}{1+\|z\|_1}.
\tag{2.3}
\]
In the code, interval LU with complete-pivoting row selection certifies that the chosen pivots are nonzero and produces an interval enclosure \(z^{\rm iv}\supseteq z\). The exact annihilator is the real vector defined by (2.2); interval arithmetic is used only to bound the numerator and denominator in (2.3). The output stores `num_low` (lower bound on \(|t_q-z^Tt_P|\)), `den` (upper bound on \(1+\|z\|_1\)), and the resulting exact rational lower bound `Fraction(num_low, den)`. A support is called **unresolved** if no pivot set of size \(m\) with interval-certified nonzero pivots and nonzero numerator enclosure is found on the chosen row panel at \(P=200\).

### 2.3 Grouping by a missing block of scales (PROVEN coverage)

Let \(B_0\subseteq D_K\) be a block of omitted columns (in the main family, \(s\) complete scale pairs \(\{b_j,r_j\}\)). Put \(C=D_K\setminus B_0\). A single exact annihilator \(y_{B_0}\) of **all** columns in \(C\) certifies every support \(S\subseteq C\) (every support avoiding \(B_0\)) by the same bound (2.1); no enumeration inside the group is needed.

**Coverage lemma.** Let \(|S|=m\le J-1\). Since there are \(J\) scale pairs and \(S\) contains at most \(m\) columns from pairs (at most \(m-1\) if \(E_0\in S\)), \(S\) misses at least \(J-m=:s\) complete scale pairs. Choosing any \(s\) missed pairs gives a block \(B_0\) disjoint from \(S\). Hence the family of all \(\binom{J}{s}\) blocks of \(s\) missing pairs covers **all** supports of size \(m\). Consequently:
\[
\#\text{certificates for size-}m\text{ family}=\binom{J}{J-m}=\binom{J}{s}.
\tag{2.4}
\]
For **all proper supports** \(S\subsetneq D_K\) (sizes \(m\le |D_K|-1=2K+6\)), the single-column blocks \(B_0=\{c\}\) (\(c\in D_K\)) cover everything: if \(S\) omits column \(c\), then \(y_{\{c\}}\) annihilates \(D_K\setminus\{c\}\supseteq S\); only \(2K+7\) certificates are needed. This family is cheap but gives the weakest (worst-column) margin.

---

## 3. Boundary+exterior rows: per-support annihilation, unresolved supports, and interpolation

### 3.1 Per-support exhaustive search on \(U_{\rm be}\) (CERT/TOY)

All \(m\)-subsets of \(D_K\) were tested on \(U_{\rm be}\) for K=4, \(m=1..7\), and for K=6, \(m=1..4\). Counts, unresolved supports, and minimum certified bound among resolved supports:

| K | m | supports | certified | unresolved | min certified bound | median certified bound |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 15 | 15 | 0 | 4.438282e-1 | 1.000000e+0 |
| 4 | 2 | 105 | 105 | 0 | 2.424781e-1 | 9.991420e-1 |
| 4 | 3 | 455 | 453 | 2 | 7.796072e-2 | 6.271731e-1 |
| 4 | 4 | 1365 | 1341 | 24 | 6.429321e-2 | 5.000000e-1 |
| 4 | 5 | 3003 | 2871 | 132 | 5.451067e-4 | 4.999977e-1 |
| 4 | 6 | 5005 | 4566 | 439 | 5.451051e-4 | 2.962063e-1 |
| 4 | 7 | 6435 | 5186 | 1249 | 9.250125e-85 | 3.710665e-2 |
| 6 | 1 | 19 | 19 | 0 | 4.851316e-1 | 1.000000e+0 |
| 6 | 2 | 171 | 171 | 0 | 2.481107e-1 | 9.991420e-1 |
| 6 | 3 | 969 | 949 | 20 | 6.130980e-2 | 5.000000e-1 |
| 6 | 4 | 3876 | 3586 | 290 | 6.128166e-2 | 5.000000e-1 |

Observations (TOY):
- For \(m\) small the annihilator method finds strong positive lower bounds, decreasing as expected when finer scales can be mixed.
- **Unresolved supports** appear already at \(m=3\) (2 of 455 at K=4; 20 of 969 at K=6) and grow with \(m\). They are preponderantly supports mixing fine left-scale \(b_j\) and fine right-scale \(r_j\) columns. On \(U_{\rm be}\) such columns are nearly rank-deficient: e.g. at K=4 rows \(-1,0\) satisfy \(b_j(-1)=-b_j(0)\) exactly, so three fine \(b\)-columns on rows \(\{-2,-1,0,1\}\) span at most two dimensions; exact rank is restored only by opposite-boundary Gaussian tails of size \(e^{-\pi x^2}\) far below the \(10^{-200}\) working scale. Interval complete pivoting cannot certify a nonzero pivot, and the support is reported unresolved rather than assigned a false bound. This is a precision/conditioning outcome, not a proof that no dual exists.
- **Exact-symmetry rescue control.** For \(S_b=\{b_{J-2},b_{J-1},b_J\}\) (K=4: \(b_5,b_6,b_7\); K=6: \(b_7,b_8,b_9\)), the exact oddness identity \(b_j(-1)=-b_j(0)\) gives the rational annihilator \(y_{-1}=y_0=1\), all other rows 0: \(y^TA_S=0\) exactly, \(y^Tt=1\), \(\|y\|_1=2\), so the bound is exactly \(1/2\). The script verifies the interval identity \(A_{\rm be}(-1,c)=-A_{\rm be}(0,c)\) and that the interval sum contains 0 (the sum interval is \([-w,w]\), not the singleton 0, because interval addition of a dependent pair does not cancel widths; exact cancellation is algebraic). Thus some unresolved supports can be recovered with structural/argument-level identities; generic mixed supports would need exact dependence oracles or vastly higher precision.

### 3.2 Unrestricted interpolation on \(U_{\rm be}\) versus the full grid (CERT/TOY)

Take the 8-column support
\[
S_{\rm int}=\{E_0,b_1,b_2,b_3,b_4,r_1,r_2,r_3\}.
\]
Its \(8\times8\) evaluation matrix on \(U_{\rm be}\) is invertible; solving \(A_{S_{\rm int}}[U_{\rm be}]\,c=t|_{U_{\rm be}}\) gives:

| K | max \(\lvert c_j\rvert\) upper | \(U_{\rm be}\) residual interval upper | full-grid error certified LB | full-grid interval UB |
|---:|---:|---:|---:|---:|
| 4 | 5.895 | 2.047735e-80 (every row interval contains 0) | 4.954770e-1 | 4.954770e-1 (row arg u=3) |
| 6 | 477.2 | 3.657280e-88 (every row interval contains 0) | 6.168898e+1 | 6.168898e+1 (row arg u=10) |

This is the explicit boundary-panel trap: unrestricted coefficients fit the 8 boundary+exterior rows essentially exactly (the residual interval upper bound is just interval width around 0), yet the same coefficient vector (with max coefficient \(\sim 477\) at K=6) has enormous error on the full grid. For any generic support of size \(m\ge8\) on an 8-row panel, if its \(8\times8\) matrix is invertible, the target lies in its column span and no row-panel dual exists; **boundary+exterior rows alone cannot certify uniform interval complexity beyond \(m\le7\)**. By contrast, adding the interior/full-grid rows gives the grouped certificates of Section 4. For K=6 we only enumerated \(m\le4\) per-support on \(U_{\rm be}\) (counts \(m=5,6,7\) are 11,628 / 27,132 / 50,388 supports; full-grid grouped certificates cover these cases).

---

## 4. Full-dictionary comparison and the perturbed telescoping control

### 4.1 Paper ±1 vector versus full-dictionary unrestricted fit (CERT/TOY, finite grid)

On \(U_{\rm full}\), the paper telescoping vector has all coefficients \(\pm1\) and residual upper bound \(5.828019\times10^{-24}\) at K=4,6 (measured; same smoothing tail for all K since \(\sigma_J=L/2^{K+3}=1/8\) and \((u+\tfrac12)/\sigma_J=4\) at \(u=0\)). However, unrestricted signed coefficients do far better on the **finite** grid:

- Solve the symmetric-basis system \(\sum_{j=0}^J c_j E_{\sigma_j}(u)=1\) on rows \(u=0,\dots,J\) using interval LU (this is an 8,10,12-dimensional symmetric fit for K=4,6,8). Convert \(E_{\sigma_j}\) coefficients to dictionary coordinates using
  \[
  \sum_{j=0}^J c_jE_{\sigma_j}=\Bigl(\sum_{j=0}^J c_j\Bigr)E_0
  +\sum_{l=1}^J\Bigl(\sum_{j=l}^J c_j\Bigr)(b_l-r_l).
  \]
- Take the exact rational midpoint (scaled by \(S=10^{200}\)) of the resulting coefficient intervals as an explicit rational dictionary vector. Its coefficients differ from the paper \(\pm1\) vector by at most \(2.178028\times10^{-17}\) (max coefficient magnitude upper 1.000000); e.g. the leading correction cancels the \(E_{\sigma_J}\) boundary tail \(5.828\times10^{-24}\) against \(E_{\sigma_{J-1}}\)'s boundary tail \(2.676\times10^{-7}\) with coefficient about \(-2.178\times10^{-17}\), and further cascade corrections cancel the remaining boundary errors.
- Evaluating this explicit rational vector on \(U_{\rm full}\) with interval columns gives, for K=4,6,8:
  \[
  \max_{u\in U_{\rm full}}|\text{residual}(u)|\le 1.037635\times10^{-87},
  \qquad \text{residual interval max width}=2.075269\times10^{-87},
  \]
  attained at row \(u=4\) and limited entirely by the F-column interval floor (true residual is smaller than the interval width; the interval contains 0). This is a rigorous finite-grid upper bound, **not** a uniform all-integer bound; outside the tested integer rows the columns decay but exact-all-integer claims are not made.

### 4.2 Full-dictionary annihilator attempt (CERT negative at P=200)

For the full support \(S=D_K\) on \(U_{\rm full}\) (15 columns/20 rows K=4; 19/68 K=6; 23/260 K=8), the exact dual construction was attempted. In all three cases **no positive exact pairing was certified at \(P=200\)**: every candidate extra-row numerator interval contained 0 (output: `exact dual positivity certified: False`). This is consistent with the tiny full-dictionary finite-grid residual above: the distance of \(t\) to the full column span is far below what a 200-digit interval inversion of the near-singular pivot matrices can resolve. Consequently:

- unrestricted finite-grid coefficients are not a route to a useful full-dictionary lower bound;
- even if one raises precision, any lower bound for nearly full supports is expected to be astronomically small on a finite grid (the coefficient perturbation above is \(O(10^{-17})\));
- the C11-18 bounded-amplification bounds do not transfer; the unbounded full dictionary annihilates nearly all finite-row error.

---

## 5. Grouped missing-block exact annihilators on \(U_{\rm full}\)

All certificates use a common exact annihilator for the remaining columns \(D_K\setminus B_0\), constructed by exact elimination (Section 2.2) and certified with interval LU at \(P=200\). `bound` below is the exact rational lower bound on \(\|A_Sc-t\|_{\infty,\mathbb Z}\).

### 5.1 K=4 (15 columns, J=7, 20 full-grid rows)

Missing \(s=J-m\) complete scale pairs (family covers every support of size \(m\), by the coverage lemma):

| m | s | blocks = \(\binom{7}{s}\) | certified | failures | uniform bound | worst missing scale pairs |
|---:|---:|---:|---:|---:|---:|---|
| 1 | 6 | 7 | 7 | 0 | 9.662056e-2 | (1,2,4,5,6,7) |
| 2 | 5 | 21 | 21 | 0 | 6.693838e-2 | (1,3,5,6,7) |
| 3 | 4 | 35 | 35 | 0 | 1.949118e-2 | (3,5,6,7) |
| 4 | 3 | 35 | 35 | 0 | 1.793980e-3 | (5,6,7) |
| 5 | 2 | 21 | 21 | 0 | 8.973444e-9 | (6,7) |
| 6 | 1 | 7 | 7 | 0 | 6.561898e-28 | (7,) |

Total missing-pair certificates 126, all positive. Single-column missing-block family: 15 certificates, all positive; uniform bound for every proper support \(m\le14\) is \(2.952596\times10^{-28}\) (worst missing column \(b_7\)); worst certificate has \(|P|=14\), \(q\)-row \(u=5\), numerator \(1.527595\times10^{-27}\), numerator interval width \(7.698664\times10^{-64}\), \(z\)-width \(3.897054\times10^{-64}\). Total K=4 grouped certs stored 141, estimated storage 43.0 KiB, max solved \(z\)-interval width \(9.359506\times10^{-64}\).

The sharp drop from the \(m=4\) bound \(1.8\times10^{-3}\) to \(m=5\) (\(9\times10^{-9}\)) and \(m=6\) (\(6.6\times10^{-28}\)) is caused by having to omit both finest scale pairs (6,7) or the finest pair (7); the remaining columns can mimic the integer-step target on selected rows using large ill-conditioned combinations, leaving only tiny residual pairing on the extra row. The decreasing bound is a genuine lower bound (so the true full-grid error for these supports is at least this tiny number), not an upper bound; the optimal error may be larger or smaller.

### 5.2 K=6 (19 columns, J=9, 68 full-grid rows)

| m | s | blocks = \(\binom{9}{s}\) | certified | failures | uniform bound | worst missing scale pairs |
|---:|---:|---:|---:|---:|---:|---|
| 1 | 8 | 9 | 9 | 0 | 1.618392e-1 | (1,2,3,4,6,7,8,9) |
| 2 | 7 | 36 | 36 | 0 | 1.193198e-1 | (1,3,4,6,7,8,9) |
| 3 | 6 | 84 | 84 | 0 | 6.650950e-2 | (1,3,6,7,8,9) |
| 4 | 5 | 126 | 126 | 0 | 1.710530e-2 | (3,5,7,8,9) |
| 5 | 4 | 126 | 126 | 0 | 1.692391e-2 | (3,5,6,7) |
| 6 | 3 | 84 | 84 | 0 | 1.413068e-3 | (7,8,9) |
| 7 | 2 | 36 | 36 | 0 | 7.796675e-9 | (8,9) |
| 8 | 1 | 9 | 9 | 0 | 8.101393e-29 | (9,) |

Total missing-pair certificates 510, all positive. Single-column family 19 certificates all positive; uniform bound for all proper supports \(m\le18\): \(9.634680\times10^{-30}\) (worst missing \(r_9\)); worst certificate \(|P|=18\), \(q\)-row \(u=53\), numerator \(2.897845\times10^{-29}\), numerator width \(1.235152\times10^{-63}\), \(z\)-width \(5.708779\times10^{-64}\). Total stored 529, storage 162.8 KiB, max \(z\)-width \(1.067727\times10^{-63}\).

### 5.3 K=8 bounded check (23 columns, J=11, 260 full-grid rows)

Because the full per-\(m\) missing-pair family would require \(\sum_{s=1}^{10}\binom{11}{s}=2046\) certificates (and each certificate involves interval elimination in dimension up to 21 on 260 rows), only the two cheapest complete covering families were run:

- **Missing one scale pair** (\(s=1\), 11 certificates): all certified, uniform bound \(1.918527\times10^{-28}\) (worst missing pair (11,)) valid for every support of size \(m\le10\) (since \(J-1=10\) and any such support misses at least one pair).
- **Single-column** family (23 certificates): all certified, uniform bound \(2.773897\times10^{-30}\) for every proper support \(m\le22\) (worst missing \(r_{11}\); worst cert \(|P|=22\), \(q\)-row \(u=166\), numerator \(1.200921\times10^{-29}\), width \(3.459683\times10^{-64}\), \(z\)-width \(1.429115\times10^{-64}\)).

Total K=8 bounded certs 34, estimated storage 11.8 KiB, max \(z\)-width \(9.537102\times10^{-64}\). The \(s=2..10\) families were **not** run; their omission is explicitly part of the stopping decision (cost grows exponentially in \(K\)).

### 5.4 What the grouped table does and does not prove

- **PROVEN + CERT for K=4:** every support with \(|S|\le6\) has a uniform certified positive lower bound \(\varepsilon_m\) listed above; every proper support \(|S|\le14\) has the single-column bound \(2.95\times10^{-28}\). K=6 analogously gives all \(|S|\le8\) and all proper \(|S|\le18\). K=8 bounded check gives all \(|S|\le10\) (bound \(1.92\times10^{-28}\)) and all proper \(|S|\le22\) (bound \(2.77\times10^{-30}\)).
- **Not proven:** any all-\(K\) bound, or a qualitatively strong constant lower bound as \(K\) grows. The sizes of covering families already show the obstruction: \(\binom{J}{J-m}\) blocks per size and \(2^J-2\) total, where \(J=K+3=\log_2L+3\).

---

## 6. Conditioning, interval precision, certificate storage, and cost ledger

### 6.1 Precision and conditioning (CERT/TOY)

- Working precision \(P=200\) decimal digits was chosen because the Taylor series for \(F(x)\) near \(x=9\) has intermediate terms of size \(e^{\pi x^2}\sim10^{111}\); fixed-point rounding contributes about \(10^{111-P}\) absolute width, matching the observed \(1.04\times10^{-87}\) maximum column width. During development a lower-precision \(P=110\) run widened \(F(8)\) intervals to \(\sim2.6\times10^{-23}\); near-singular pivot matrices then amplified widths to order 1 and invalidated interval solves. This is a concrete precision-charge control (it is also why bare floating-point linear algebra is unsafe; C11-18 audit found true full-grid condition numbers \(\sim10^{27}\)–\(10^{28}\)).
- With \(P=200\), the largest interval width in any solved \(z\) vector is \(1.07\times10^{-63}\) (K=6), i.e. the interval engine loses at most \(\sim10^{24}\) relative to the \(10^{-87}\) column floor on these pivots. Worst numerator widths are \(\sim10^{-63}\) against numerators \(\sim10^{-27}\)–\(10^{-29}\) for the finest-scale single-column certificates, leaving 30+ decimal digits of certified margin for positivity.
- Full-dictionary exact dual positivity is not certified at \(P=200\): all candidate numerator intervals contain 0. The explicit perturbed full-dictionary vector residual is \(\le1.04\times10^{-87}\), so any true full-dictionary lower bound is below the interval width floor; certifying it would need higher precision and/or exact handling of the cascade cancellation.

### 6.2 Enumeration and storage costs (CERT)

| Item | K=4 | K=6 | K=8 (bounded) |
|---|---:|---:|---:|
| columns \(2K+7\) | 15 | 19 | 23 |
| full-grid rows | 20 | 68 | 260 |
| unique \(F\) arguments | 288 | 1320 | 6192 (cumulative full-grid control) |
| max column interval width | 1.037635e-87 | 1.037635e-87 | 1.037635e-87 |
| missing-pair family certs | 126 | 510 | 11 (only s=1; 2046 full) |
| single-column certs | 15 | 19 | 23 |
| total grouped certs stored | 141 | 529 | 34 |
| estimated certificate storage | 43.0 KiB | 162.8 KiB | 11.8 KiB |
| max solved \(z\)-interval width | 9.359506e-64 | 1.067727e-63 | 9.537102e-64 |
| full per-size family size \(2^J-2\) | 126 | 510 | 2046 (not run) |

- Per-support boundary-panel enumeration: K=4 tested all \(\sum_{m=1}^7\binom{15}{m}=16{,}383\) supports (unresolved 1,846 total); K=6 tested \(\sum_{m=1}^4\binom{19}{m}=5{,}035\) supports (unresolved 310 total). Full support enumeration would be \(2^{15}=32{,}768\), \(2^{19}=524{,}288\), \(2^{23}=8{,}388{,}608\) for K=4,6,8 — exponential in the number of columns (hence exponential in \(K\)).
- Certificates are stored as (support/block, pivot rows \(P\), extra row \(q\), numerator lower bound, denominator upper bound, interval width diagnostics), all exact scaled integers/Fractions; estimate per certificate above is \(2(m+1)\) bytes for row indices plus big-int bytes for four 200-digit quantities.
- Global interval-operation counters for the saved run: iadd 674,635; isub 9,099,677; imul 11,178,171; idiv 965,889. Total runtime 38.54 s; assertions 91 passed, 0 failed. Timings per stage are deterministic except machine load (K=4 build 0.19 s; K=6 build 0.50 s; U_be K=4 per-support 0.00/0.02/0.16/0.72/2.19/4.69/7.26 s by m; K=6 per-support 0.00/0.03/0.31/1.88 s; K=4 grouped 0.70 s; K=6 grouped 8.7 s; K=8 bounded 7.3 s).

### 6.3 Why enumeration remains exponential

The number of scale pairs is \(J=K+3=\Theta(\log L)\). The covering family for all supports of size \(m\) has \(\binom{J}{J-m}\) blocks; summed over all \(m\le J-1\) this is \(2^J-2=2^{K+3}-2=8L-2\), exponential in \(K\) and linear only in the interval length \(L=2^K\). The only \(O(J)\)-certificate family (single-column blocks) yields a margin that collapses to \(10^{-28}\)–\(10^{-30}\) in the tested K and is dominated by the finest scale/conditioning. Without a uniform block lemma producing a polynomial-size family with a nondegenerate margin, any asymptotic lower-bound claim would be an unproved extrapolation.

---

## 7. Controls, counterexamples, and stopping verdict

### 7.1 Controls and counterexamples (TOY/CERT)

1. **Boundary+exterior exact interpolation is not global approximation.** \(S_{\rm int}\) fits all 8 boundary+exterior rows (residual intervals contain 0), but full-grid error is \(\ge0.495477\) (K=4) and \(\ge61.68898\) (K=6); K=6 coefficients reach upper magnitude 477.2. Any lower-bound proof using only boundary+exterior rows fails for \(m\ge8\) full-rank supports.
2. **Exact odd symmetry annihilator.** For \(S_b=\{b_5,b_6,b_7\}\) at K=4 (and \(b_7,b_8,b_9\) at K=6), \(y=1\) at \(u=-1,0\) annihilates all columns exactly, giving bound \(1/2\). The interval test verifies exact interval negation \(A_{\rm be}(-1,c)=-A_{\rm be}(0,c)\); the interval sum contains 0 (it is width-wrapped, not algebraically zero), illustrating the difference between exact symbolic annihilation and interval arithmetic.
3. **Unrestricted full-dictionary finite-grid fit.** A rational perturbed telescoping vector (deviation \(\le2.178028\times10^{-17}\) from \(\pm1\)) achieves finite-grid residual \(\le1.04\times10^{-87}\) at K=4,6,8, far below the paper tail \(5.83\times10^{-24}\). This demonstrates why unbounded signs defeat simple tail/constant lower bounds and why full-dictionary dual positivity cannot be resolved at \(P=200\).
4. **Finite precision trap.** The K=4/K=6 full-grid matrices are numerically near-singular; at \(P=110\) Taylor cancellation at \(x=9\) expanded F intervals to \(\sim10^{-23}\), amplified to order 1 in elimination. At \(P=200\), max column width \(1.04\times10^{-87}\) and max solved \(z\)-width \(\sim10^{-63}\), sufficient for the listed margins. No claim uses bare floating point for a threshold decision.
5. **Unresolved supports.** On \(U_{\rm be}\), 2/455 (K=4, m=3), 24/1365 (m=4), 132/3003 (m=5), 439/5005 (m=6), 1249/6435 (m=7) supports are unresolved by interval pivot elimination; K=6 has 20/969 (m=3), 290/3876 (m=4). They are concentrated on fine-scale mixed-boundary supports whose exact rank depends on tails far below \(10^{-200}\); exact symmetry recovers some (control 2), but no generic exact dependence oracle is implemented.
6. **K=8 tractability boundary.** Single-column and one-pair families are tractable (bounded check, 34 certificates, 7.3 s); the full \(2^{11}-2=2046\)-block family is not run. This is the explicit empirical boundary for “add K=8 only if finite checks remain tractable.”
7. **C11-18 bounded-amplification dual not sufficient.** C11-18's results apply to \(\|c\|_1\le B\) and require a positive amplification budget; with unbounded \(c\) the support-dependent exact annihilator is mandatory. The finite certified positive bounds here are much weaker than the C11 bounded-dual margins (e.g. K=6 m=8 bound \(8.1\times10^{-29}\) vs bounded MILP error \(\sim0.04\) at m=8) precisely because unbounded coefficients can nearly interpolate.

### 7.2 Stopping verdict

**STOP the asymptotic claim.** Specifically:

1. Exact support-dependent annihilation and grouping by missing scale blocks are mathematically sound and produce rigorous finite CERT bounds for all tested families (K=4 m≤6 and all proper supports; K=6 m≤8 and all proper supports; K=8 m≤10 and all proper supports in the bounded check).
2. The margins collapse as finest scales are omitted: single-column worst bounds \(2.95\times10^{-28}, 9.63\times10^{-30}, 2.77\times10^{-30}\) for K=4,6,8; missing-pair K=4 m=6 \(6.56\times10^{-28}\), K=6 m=8 \(8.10\times10^{-29}\), K=8 \(1.92\times10^{-28}\). No uniform positive constant or growing lower-bound threshold emerges from these certificates.
3. Certification cost is exponential in \(K=\log_2L\) without a uniform block lemma: \(2^J-2\) missing-pair blocks = 126/510/2046 for K=4/6/8, plus single-column \(2K+7\) only gives the weakest margins. Support enumeration \(2^{2K+7}\) is worse.
4. The full-dictionary finite-grid residual can be made \(\le1.04\times10^{-87}\) by an explicit \(O(1)\)-perturbation of the paper vector, while the full-dictionary exact dual pairing is unresolved at P=200; conditioning/precision is a genuine obstruction, not a cosmetic issue.
5. No all-\(K\) theorem, no uniform block lemma, no \(O(n^{1/3})\), no practical-ECDLP, no generic-curve, and no leading-constant claim follows. A resumption would require a uniform block family with controlled conditioning and a nondegenerate target pairing (or an exact/symbolic dependence mechanism that avoids interval pivot breakdown), neither of which is established here.

---

## 8. Reproducibility and file map

```
python c12_unbounded_sign_lowerbound_toy.py > c12_unbounded_sign_lowerbound_output.txt
```

- `c12_unbounded_sign_lowerbound_toy.py`: deterministic standard-library Python 3 (no numpy/scipy/mpmath), fixed-point rational interval arithmetic at \(P=200\), Machin π bracket, odd Taylor \(F\), exact telescoping checks, boundary+exterior per-support search, unrestricted interpolation control, full-dictionary perturbed telescoping control, grouped missing-block certificates for K=4,6 and bounded K=8, cost/conditioning ledger.
- `c12_unbounded_sign_lowerbound_output.txt`: full transcript; **91 assertions passed, 0 failed; runtime 38.54 s** (Python 3.13.14, this machine; deterministic apart from printed timings).
- No existing file was modified; only these three new files were created.
