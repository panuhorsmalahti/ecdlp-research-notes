# C11_FIRST_PREFIX_OPTION.md

**Assignment C11-03 — Compile half-lines using the first decisive base-\(B\) digit prefix**

**Deliverables.** `C11_FIRST_PREFIX_OPTION.md` (this report),
`c11_first_prefix_toy.py`, `c11_first_prefix_output.txt`. No existing
workspace file was modified. The deterministic exact-integer script runs in
**4.87 s** on this machine; its transcript is `c11_first_prefix_output.txt`.
No \(O(n^{1/3})\), practical-ECDLP, or leading-constant reduction is claimed.

---

## 0. Verdict

| Question | Result |
|---|---|
| **1. Prefix sign-fixation and disjoint decomposition** | **Proven and verified.** For \(P_{j+1}=BP_j+e_j\), \(|e_j|\le E\), \(|P_j|>E/(B-1)\) fixes the sign of every later prefix with invariant margin. The first-decisive index \(j\), terminal bounded boundary set, and exact terminal zero case give a disjoint decomposition of the half-line indicator. Exhaustive tests over **22,811** bounded digit sequences (including negatives, endpoint equality, redundant representations, parity substitutions) give **0** failures. |
| **2. Actual middle-slope form \(8K\nu-B^{2j}(2k+1)\)** | **Exact prefix identity verified for all requested \(B=5,17\), \(g=1,2,3\), every middle \(j\)**. Full shell-bounded boxes at toy truncation \(K_{\rm toy}=B\): **23,476** inputs, 0 failures; paper-scale \(K=4B^{2g}\): **182,244** input checks (4 exhaustive cells + 8 sampled), 0 failures; **800** actual shell-digit controls, 0 failures. The raw expansion is often entirely terminal because its digit bound must retain the \(8K\) factor; canonical balanced digits decide immediately but require an independent carry/digit representation. |
| **3. Simultaneous quadratic encoding using §6 redundant digits** | **Attempted; no cheap encoding found.** A single sum-of-zero-squares table works for canonical all-zero preceding prefixes (one table), but (a) a bounded nonzero prefix box cannot be compressed into one quadratic norm (false rejects 4/9 and 12/25 in small tests), (b) an even quadratic form \(J=e^2\) cannot separate signs at all, (c) base-\(B\) digit ranges \(B=2^{\Theta(\sqrt b)}\) violate the short-box hypothesis \(B_0=n^{O(1)}\), and (d) putting \(d\) separate constraints/tables into §8 grows \(h\) in every period \(L_i'=8h(m_i+1)\), adding \(w=1/2\) by itself. Independent encoding of every undecided prefix needs \(\Omega(d g^2)=\Omega(d\log b)=\Omega(X)\) new variables with cost \(2^{\Omega(X)}\gg D_*\). |
| **4. Residual comparison and interval exponent** | **Residual comparison is not short.** Canonical balanced digits leave only the zero boundary, but the **sign condition on the decisive digit** is still an interval of length \(\Theta(B)\). Shell-scaled existing digits leave \(\Theta(B^{1/2})\) residual values; raw \(F\) digits leave \(B^{\Theta(1)}\) values at toy \(K\) and \(B^{\Theta(g)}\) at paper \(K=Y^2\). Any such interval has \(\log_2(2L)=\Theta(\log_2 B)\) to \(O(g\log_2 B)\); applying the existing long-interval evaluator gives \((\log B)^d=b^{d/2+o(d)}\), retaining **\(w=1/2\)**, not \(1/4\). |
| **5. Stopping rule** | **Triggered.** Stop the leading-constant claim for C11-03. The exact prefix identity is valid; the optimistic encoding does not survive the interval/table/Gaussian ledger. The leading constant remains \(\sqrt{12}\); no \(O(n^{1/3})\)/ECDLP claim. |

---

## 1. Source facts used

From the official Zhang TeX files in
`temp/opencode/zhang_tex\`:

* **`search.tex` §2 (parameters).** Let \(b\) denote bit size (the paper's
  \(n\)). Then \(a=\lceil\sqrt b\rceil\), \(d=\lceil\sqrt{12b/\lceil\log_2 b\rceil}\rceil\),
  \(g=\lceil a/d\rceil\), \(A_{\rm rad}=2^{\lceil b/(2a)\rceil}\),
  \(B=A_{\rm rad}^2+1\), \(Y=B^g\), with \(\log_2B\approx\sqrt b\),
  \(\log_2Y\approx X/\alpha\), \(X=\sqrt{b\log_2 b}\), \(d\sim\alpha\sqrt{b/\log_2 b}\),
  \(g\sim\sqrt{\log_2 b}/\alpha\). Here \(B\) is odd.
* **`shells.tex` §6 (redundant digits and slope split).** With
  \(N_0=4B\), \(h\) active coordinates at a level, and
  \[
    H_h=\Big\lfloor \frac{hN_0^2}{12}\Big\rfloor=\Big\lfloor\frac{4}{3}hB^2\Big\rfloor,
  \]
  Lemma 6.1 gives weights \(c_j\) \((0\le j\le H_h)\) such that
  \(\sum_j c_ja_j(z)=1\) for every residue vector \(z\bmod B\). The digit
  expansion is
  \[
     y=\sum_{a<m_y}B^a(v_{ya}+A_{\rm rad}w_{ya})+B^{m_y}z_y,
     \qquad v_{ya}^2+w_{ya}^2\le H_h .
  \tag{1.1}
  \]
  Thus a redundant digit \(d=v+A_{\rm rad}w\) satisfies
  \[
     |d|\le D_h:=\max_{v^2+w^2\le H_h}|v+A_{\rm rad}w|
       \le \sqrt{(1+A_{\rm rad}^2)H_h}=\sqrt{B H_h}
       =\Theta(\sqrt h\,B^{3/2}).
  \tag{1.2}
  \]
  For one middle difference \(j\) the coordinates are \(l,\nu,k\) with numbers
  of levels \(g,j,2g-j\) (so at most three active coordinates per level,
  \(h\le3\)). With \(\lambda_j=B^{2j}/(4K)\),
  \[
     H_{\lambda_j}=\mathbf 1_{2\nu\ge \lambda_j(2k+1)}
       =\mathbf 1_{\,F_j(\nu,k)\ge0},\qquad
     F_j(\nu,k)=8K\nu-B^{2j}(2k+1),
  \tag{1.3}
  \]
  and the shell bounds are \(|\nu|\le B^{j+1}/2\),
  \(|k|\le1+2K/B^j\), \(|l|\le1+\sqrt{2K}\). Lemma finite of
  `shells.tex` states explicitly that a finite slope gives the integral
  half-line test (1.3) with a computable bound on \(|F_j|\).
* **`windows.tex` Theorem 9.1 and §9.2.** A sum with \(d\) rational affine
  intervals of length \(\le L\) is evaluated to absolute error \(2^{-M}\) in
  time
  \[
    2^{O(s+d\log\log b)}
      \bigl(1+\log_2(2L)+\log_2(b+2)\bigr)^d b^{O(1)} .
  \tag{1.4}
  \]
  The scale-group count is
  \(N_G=\prod_i(1+2J_i)\le[O(1+\log_2(2L)+\log_2(b+2))]^d\). The short-box
  Lemma 9.1 (stated as `lemma:short` in `windows.tex`) requires box endpoints
  \(|x_i|\le B_0=b^{O(1)}\); a box of \(m\) such variables contributes
  \(2^{O(m\log\log(b+4))}\) time and converts to \(s+m+2m\ell\) Gaussian
  variables with \(\ell=O(\log\log(b+4))\).
* **`arithmetic.tex` §8.2.** The damped congruences have periods
  \(L_i'=8h(m_i+1)\) for \(h\) tables; the number of interval sums per node
  is at most \(D_*Y^4\). Here \(h\le2g+2\) in Proposition frequencies, and the
  low shell tables have \(m_i\le H_{h_i}\sim h_iB^2\). A factor
  \(B^{4g}=Y^4\) is the low-table period product; adding tables changes \(h\)
  in **every** \(L_i'\).
* **Baseline ledger.** \(T\le D_*(Y^{10}+Y^6b^{d/2})\) with
  \(D_*=\exp(o(X))\); \(w=1/2\) comes from \( (\log_2 L)^d\) with
  \(\log_2L=O(X)\). The optimum is \(\alpha=\sqrt{12}\), \(c_*=\sqrt{12}\).

---

## 2. Part 1 — Exact prefix recursion, sign fixation and decomposition

### 2.1 Statement and proof

Let \(B\ge2\) be an integer, \(E\ge0\), and let
\(e_0,\ldots,e_{m-1}\in\mathbb Z\) satisfy \(|e_i|\le E\). Define
\[
  P_0=0,\qquad P_{j+1}=B P_j+e_j\quad(0\le j<m),\qquad
  M:=\frac{E}{B-1}.
\tag{2.1}
\]
Then \(P_m=\sum_{i=0}^{m-1}B^{m-1-i}e_i\). Write \(e_0\) for the most
significant digit and \(P_j\) for the prefix of length \(j\).

**Lemma 2.1 (strict sign fixation).** If \(|P_j|>M\), then for every
\(k\in\{j,\ldots,m\}\),
\[
  \operatorname{sgn}(P_k)=\operatorname{sgn}(P_j)
  \quad\text{and}\quad |P_k|>M.
\tag{2.2}
\]

**Proof.** Put \(\delta=|P_j|-M>0\). By induction assume \(P_k\) has the
same sign as \(P_j\) and \(|P_k|=M+B^{k-j}\delta\) (true at \(k=j\)).
Then
\[
  |P_{k+1}|=|B P_k+e_k|\ge B|P_k|-E
   =B M +B^{k-j+1}\delta -E
   =M+B^{k-j+1}\delta>M>0,
\tag{2.3}
\]
using \(BM-E=B(E/(B-1))-E=E/(B-1)=M\). Hence the sign is preserved and
the invariant margin grows by the factor \(B\) at each step. \(\square\)

**Remark 2.2 (equality and the boundary).** At \(|P_j|=M\) (when this is
an integer), (2.3) gives \(|P_{k+1}|\ge M+B\delta=M\), so the sign still
cannot switch under \(|e_i|\le E\), although the margin does not grow.
Thus strict \(>\) is sufficient (and convenient for a disjoint strict
decomposition), but not necessary at an exact equality point. If the
digit bound is violated, the conclusion can fail: with \(B=5,E=4\),
digits \([2,-12]\) have \(P_1=2>M=1\) but \(P_2=-2\), a sign flip.

**Corollary 2.3 (disjoint first-decisive decomposition).** Define
\[
  \tau=\min\{j\in\{1,\ldots,m\}:|P_j|>M\}\in\{1,\ldots,m\}\cup\{\infty\}.
\tag{2.4}
\]
Then every bounded digit string falls in exactly one of the disjoint sets
\[
  \begin{aligned}
    &\text{(a) } \tau=j<\infty,\quad P_j>M &&(1\le j\le m),\\
    &\text{(b) } \tau=j<\infty,\quad P_j<-M &&(1\le j\le m),\\
    &\text{(c) } \tau=\infty,\quad P_m>0,\quad P_m=0,\quad P_m<0
      &&\text{(terminal boundary)}.
  \end{aligned}
\tag{2.5}
\]
For \(\tau=j<\infty\), one has \(|P_i|\le M\) for all \(i<j\),
\(\operatorname{sgn}(P_i)=\operatorname{sgn}(P_j)\) for \(i\ge j\), and
the final half-line indicator equals the indicator of \(P_j>M\). For
\(\tau=\infty\), all prefixes \(P_i\) lie in the bounded integer set
\[
  I_M:=\{z\in\mathbb Z:|z|\le M\},\qquad |I_M|=2\lfloor M\rfloor+1.
\tag{2.6}
\]
In particular the exact terminal zero case is \(P_m=0\), and
\[
  \mathbf 1_{\{P_m\ge0\}}
   =\sum_{j=1}^{m}\mathbf 1_{\{\tau=j,\;P_j>M\}}
     +\mathbf 1_{\{\tau=\infty,\;P_m\ge0\}},
\tag{2.7}
\]
while the full partition identity is
\[
  \sum_{j=1}^{m}\bigl(\mathbf 1_{\{\tau=j,P_j>M\}}+\mathbf 1_{\{\tau=j,P_j<-M\}}\bigr)
  +\mathbf 1_{\{T_+\}}+\mathbf 1_{\{T_-\}}+\mathbf 1_{\{T_0\}}=1
\tag{2.8}
\]
with \(T_0=\{P_m=0\}\), \(T_+=\{0<P_m\le M\}\),
\(T_-=\{-M\le P_m<0\}\). These identities hold per **digit string**.

**Redundant representations.** If two different bounded strings represent
the same integer \(P_m\), their \(\tau\) and boundary classification can
differ, but (2.7) gives the same direct indicator \( \mathbf 1_{P_m\ge0}\)
for each string. The decomposition is over digit strings, not a canonical
representation; this is compatible with §6 summing over redundant digits.

### 2.2 Exhaustive verification and controls (output Part 1)

The script enumerates every digit string in eight grids
\((B,E,m_{\max})=(3,2,5),(5,2,5),(5,4,4),(17,2,3),(17,4,3),(17,8,2),(5,8,3),(17,16,2)\):

| Grid totals | Value |
|---|---:|
| Digit sequences verified | **22,811** |
| First decisive (\(\tau<\infty\)) | **22,656** |
| Terminal (\(\tau=\infty\)) | **155** (\(T_+=59\), \(T_-=59\), \(T_0=37\)) |
| \(\tau\) histogram | \(\{1:15450,\,2:5624,\,3:1310,\,4:234,\,5:38\}\) |
| Prefixes on exact boundary \(\lvert P_j\rvert(B-1)=E\) | **5,358** (in 4,604 sequences) |
| Sign flips from an equality-boundary point | **0** |
| Failures in sign fixation / direct inequality / pre-bound | **0 / 0 / 0** |

Examples printed in the output include the equality-boundary sequence
\(B=5,E=4\), digits \((-1,4,4,4)\), prefixes \([-1,-1,-1,-1]\) (strict
\(>\) leaves it terminal although the sign is already fixed), a terminal
sign change inside the bounded region (\(B=5,E=8\), digits \((-1,6)\),
prefixes \([-1,1]\), final \(1\)), and a decisive \(\tau=2\) example.

**Redundant representations.** For \(B=5,E=4,m=3\), all 729 digit strings
map to 249 distinct integers; 224 integers have more than one
representation (maximum multiplicity 4); 56 integers have representations
with different first-decisive states, but **0** have different direct
indicators. Example: \(X=-49\) has representations \((-2,0,1)\) with
\(\tau=1\) and \((-1,-4,-4)\) with \(\tau=2\), both negative.

**Bound-violation / underestimated-bound controls.** Declaring \(E=4\)
while using digit \(-12\) (sequence \([2,-12]\)) produces the sign flip
above. Over 15,000 sequences with true bound \(E=12\) but using a declared
bound \(E=4\), 142 wrong sign predictions occur, all with a digit outside
the declared bound; **0** failures occur when all digits satisfy the
declared bound. Thus the uniform bound is essential.

**Parity substitution and reflection.** For \(L=v+\sum c_jz'_j\) with
\(v=1+2z'-\sum(c_j\bmod2)z'_j\), the script checks
\(L=1+2(z'+\sum\lfloor c_j/2\rfloor z'_j)\), oddness, bijectivity of
\((z',z'_1,\ldots)\mapsto(v,z'_1,\ldots)\), and the prefix identity on
the substituted odd values: **135** tuples for \(B=5\) and **81** for
\(B=17\), all pass with bijection true. Digit-negation reflection
\(X\mapsto-X\) on 125 balanced strings for \(B=5,m=3\) also passes.

---

## 3. Part 2 — Actual middle-slope form \(8K\nu-B^{2j}(2k+1)\)

### 3.1 Exact raw coefficient expansion from existing digits

For fixed \(B=A_{\rm rad}^2+1\), middle \(j\), let
\(m_\nu=j\), \(m_k=2g-j\), and use the §6 level counts (1.1). Write the
low balanced representatives as \(d_{\nu,a},d_{k,b}\) and top remainders
as \(z_\nu,z_k\); all have magnitude at most \(D_h\) in the tested boxes
(for paper \(K=4B^{2g}\), \(|z_k|\le16\) in the tested cells, below
\(D_3=22\) for \(B=5\) and \(140\) for \(B=17\)). Then
\[
 F_j=8K\nu-B^{2j}(2k+1)=\sum_{a=0}^{N}c_aB^a,
 \qquad N=2g+j,
\tag{3.1}
\]
with raw coefficients
\[
 \begin{aligned}
   c_a &=8K\,d_{\nu,a}\ \ (0\le a<m_\nu),&
   c_{m_\nu}&\mathrel{+}=8K z_\nu,\\
   c_{b+2j}&\mathrel{+}=-2d_{k,b}\ \ (0\le b<m_k),&
   c_{2j+m_k}&\mathrel{+}=-2z_k,\\
   c_{2j}&\mathrel{+}=-1 .
 \end{aligned}
\tag{3.2}
\]
The uniform coefficient bound is
\[
  |c_a|\le E_{\rm raw}=8K D_h+2D_h+1,
  \qquad M_{\rm raw}=\Big\lfloor\frac{E_{\rm raw}}{B-1}\Big\rfloor,
  \qquad |I_{M_{\rm raw}}|=2M_{\rm raw}+1 .
\tag{3.3}
\]
(If the top variable bound exceeds \(D_h\), replace \(D_h\) by
\(\max(D_h,\|z\|_\infty)\); in the paper bound \(\log_2\|z\|_\infty=o(X)\)
only changes \(B^{O(g)}\) into \(B^{O(g)+o(g)}\), not any leading
exponent.)

**Parity observation.** Since \(8K\nu\) is even, \(B\) is odd, and
\(2k+1\) is odd, \(F_j\) is always odd. Hence \(F_j=0\) is impossible:
the exact terminal-zero case \(T_0\) is empty on the actual form (though
nonempty on arbitrary prefix strings in Part 1). The nearest endpoint
values \(F_j=\pm1\) are included in the test sets.

**Shell digit maxima (\(h=3\), active \(l,\nu,k\)).**
\[
  B=5:\ H_3=100,\quad D_3=22\ \text{(attained at }(v,w)=(-6,-8)\text{)};\qquad
  B=17:\ H_3=1156,\quad D_3=140\ \text{(attained at }(-8,-33)\text{)}.
\tag{3.4}
\]

### 3.2 Exact verification counts

**A. Full shell-bounded boxes for \(K_{\rm toy}=B\), all 12 cells**
(\(B=5,17\); \(g=1,2,3\); \(j=0,\ldots,g-1\)):
\[
  |\nu|\le\lfloor B^{j+1}/2\rfloor,\qquad
  |k|\le1+\lfloor2K/B^j\rfloor .
\]
Every \((\nu,k)\) in the box was checked against the direct inequality,
against the raw first-decisive decomposition (3.2)–(3.3), and against
canonical balanced digits of \(F_j\) itself; additionally one carry-shift
redundant representation per input was checked.

| \(B,g,j\) | box inputs | raw decisive | raw terminal | canonical balanced digit check | failures |
|---|---:|---:|---:|---|---:|
| 5,1,0 | 115 | 0 | 115 | all pass (first nonzero digit) | 0 |
| 5,2,0 | 115 | 0 | 115 | all pass | 0 |
| 5,2,1 | 175 | 95 | 80 | all pass | 0 |
| 5,3,0 | 115 | 0 | 115 | all pass | 0 |
| 5,3,1 | 175 | 95 | 80 | all pass | 0 |
| 5,3,2 | 375 | 340 | 35 | all pass | 0 |
| 17,1,0 | 1,207 | 0 | 1,207 | all pass | 0 |
| 17,2,0 | 1,207 | 0 | 1,207 | all pass | 0 |
| 17,2,1 | 2,023 | 1,897 | 126 | all pass | 0 |
| 17,3,0 | 1,207 | 0 | 1,207 | all pass | 0 |
| 17,3,1 | 2,023 | 1,897 | 126 | all pass | 0 |
| 17,3,2 | 14,739 | 14,685 | 54 | all pass | 0 |
| **Total** | **23,476** | **19,009** | **4,467 (19.03%)** | **23,476 pass** | **0** |

The raw decomposition is exact but unhelpful in many cells: for \(j=0\)
all inputs are terminal, because \(M_{\rm raw}\approx K D_3/B\) exceeds
the entire range of \(F_j\). The canonical balanced digits decide at the
first nonzero digit (mostly \(\tau=1\)), but are an independent
representation, see §4.

**B. Paper-scale \(K=4B^{2g}\) diagnostics.** Four small cells were
exhaustive and eight were deterministic samples (160 random + edges +
\(F=\pm1\) targets = 185 each), total **182,244** input checks, all
passing direct/fixation checks:

| \(B,g,j\) | \(K\) | \(E_{\rm raw}\) bits | \(\log_B M_{\rm raw}\) | \(N_{\rm bound}\) bits | mode | raw terminal |
|---|---:|---:|---:|---:|---|---:|
| 5,1,0 | 100 | 15 | 5.214 | 14 | full (2,015) | 100% |
| 5,2,0 | 2,500 | 19 | 7.213 | 18 | full (50,015) | 100% |
| 5,2,1 | 2,500 | 19 | 7.213 | 18 | full (50,075) | 44.0% |
| 5,3,0 | 62,500 | 24 | 9.213 | 23 | sample | 100% |
| 5,3,1 | 62,500 | 24 | 9.213 | 23 | sample | 51.9% |
| 5,3,2 | 62,500 | 24 | 9.213 | 23 | sample | 9.7% |
| 17,1,0 | 1,156 | 21 | 3.989 | 18 | full (78,659) | 100% |
| 17,2,0 | 334,084 | 29 | 5.989 | 26 | sample | 100% |
| 17,2,1 | 334,084 | 29 | 5.989 | 26 | sample | 13.0% |
| 17,3,0 | 96,550,276 | 37 | 7.989 | 34 | sample | 100% |
| 17,3,1 | 96,550,276 | 37 | 7.989 | 34 | sample | 13.0% |
| 17,3,2 | 96,550,276 | 37 | 7.989 | 34 | sample | 5.4% |

Thus at paper \(K\) the residual boundary has \(\log_B M_{\rm raw}
\approx 2g+\text{const}\) (values 3.99–9.21 on \(g\le3\)), i.e.
\(B^{\Theta(g)}\), not a polynomial-in-\(b\) box. At toy \(K=B\),
\(M_{\rm toy}=231\) for \(B=5\) (\(N=463\)) and \(1207\) for \(B=17\)
(\(N=2415\)), i.e. \(B^{\Theta(1)}\). In all cases it is super-polynomial
in \(b\) because \(B=2^{\Theta(\sqrt b)}\).

**C. Actual shell-digit controls.** Using 800 random tuples of genuine
shell variables \((v,w)\) with \(v^2+w^2\le H_3\) as the redundant digits
in (1.1)–(3.2), paper \(K\), \(g=2,3\), \(j=0,1\), top variables zero:
**800 tests, 0 failures**. This verifies the decomposition directly on
actual §6 redundant digits, not only on balanced representatives.

**D. Under-bound control.** Replacing \(E_{\rm raw}\) by the coordinate
digit bound \(D_3\) (dropping the \(8K\) multiplier) in the raw prefix
test over the 23,476 \(K_{\rm toy}\) inputs declares a decisive prefix on
23,434 inputs but predicts the wrong sign on **4,396 (18.76%)**. Hence
the optimistic digit bound \(|e|\sim B^{3/2}\) is invalid for \(F_j\);
the coefficient \(8K\) must be charged. With the true \(E_{\rm raw}\)
there are 0 failures.

**E. Unaligned random affine controls.** Sixteen random forms
\(R=a\nu+bk+c\) (8 per \(B=5,17\)) evaluated on 1,744 bounded inputs:
balanced-digit prefix identity **0 failures** (first-decisive histogram
\(\{1:818,\,2:760,\,3:107,\,4:4\}\)), raw coordinate expansion
\(E_{\rm raw}=(|a|+|b|)D_3+|c|\): **1,658 terminal / 86 decisive, 0
failures**. The control confirms: balanced digits are exact for any
affine form but need an independent representation; a raw expansion
with unaligned coefficients is mostly terminal just like the aligned
middle-slope form.

**F. Endpoint/equality counts.** \(F=+1\): 12 occurrences; \(F=-1\): 12;
\(F=0\): 0 (parity obstruction). For \(K_{\rm toy}\), prefix equality
\(|P_j|(B-1)=E_{\rm raw}\) occurred 0 times because \(E_{\rm raw}\) is
odd and \(B-1\) even; Part 1 covers exact boundary equality on forms
where it can occur.

---

## 4. Part 3 — Simultaneous quadratic encoding attempt and obstruction

### 4.1 What one would like to do with the §6 digit variables

For each quotient half-line \(F_\nu\) (at most \(d'\le d\) intervals), §6
already supplies redundant digits for \(l,\nu,k\) at \(O(g)\) shared
levels. A first-decisive decomposition at position \(j_\nu\in\{1,\ldots,m\}\)
would replace the original long interval by:
1. \(P_0,\ldots,P_{j_\nu-1}\) in the bounded region \(|P_i|\le M\);
2. a sign condition \(P_{j_\nu}>M\) or \(P_{j_\nu}<-M\);
3. or a terminal residual comparison \(P_m\in[-M,M]\) (with exact zero
   separated).

The attractive point is that the number of position tuples is
\((2m+3)^{d'}=(O(g))^{d'}\), whose log is \(O(d\log g)=O(\sqrt{b/\log b}\log\log b)=o(X)=D_*\).
The obstruction is the cost of the boundary/sign conditions, not the
position enumeration.

### 4.2 Three encoding options and exact counts

Let \(m_{\rm pos}=N+1=2g+j+1\le3g+O(1)\) be the number of base-\(B\)
digit positions of \(F_j\). The script tabulates for every toy cell:
\(m_{\rm pos}\in\{3,\ldots,9\}\), \(m_{\rm bal}\in\{3,\ldots,6\}\);
see output Part 3A.

| Encoding option | New variables | Boundary constraints | Quadratic tables | Sign cases / certificate positions | Period product effect | Gaussian dimension / result |
|---|---|---|---|---|---|---|
| **1. Canonical balanced digit sequence per half-line** (independent representation of \(F\)) | \(m_{\rm pos}\) digit vars/half-line; total \(O(gd)=O(a)=O(\sqrt b)\); each range \(\Theta(B)\) | For first decisive at \(j\): one equality \(P_{j-1}=0\) (implies all preceding balanced digits zero) + one sign interval \(e_{j-1}\in[1,(B-1)/2]\); one equality \(F=\sum e_tB^t\). \(\le3d'\) intervals, only \(d'\) of length \(\Theta(B)\) | 0 to \(T=3gd=\Theta(\sqrt b)\) if one range table per digit | contributing positions \((m_{\rm pos}+1)^{d'}\); full states \((2m_{\rm pos}+3)^{d'}\), both \(D_*\) | Equality intervals L=1 cost \((\log b)^{O(d)}=D_*\); sign intervals length \(\ge B\) cost \((\log B)^d=b^{d/2+o(d)}\). Per-digit range tables: \(h\) grows to \(\Theta(\sqrt b)\), period multiplier \(2^{\Theta(\sqrt b\log b)}\gg2^X\) | Range \(B=2^{\Theta(\sqrt b)}\) violates Lemma 9.1 \(B_0=b^{O(1)}\). Binary splitting needs \(\Theta(b)\) bits/half-line (total \(\Theta(b)\)), cost \(2^{\Theta(b)}\). Unrestricted Gaussian dims \(+O(\sqrt b)=D_*\) but sign interval still \(w=1/2\). |
| **2. Independent representation of every undecided prefix** | \(\Omega(d\log b)=\Omega(X)\) base-\(B\) digits (see 4.4) | Separate nonzero-prefix constraints \(j-1\) per half-line; total \(\Theta(gd)\) | Separate tables/ intervals multiply count by \(g\) or \(d\) | Position tuples \(D_*\), but each cell has \(\Theta(gd)\) boundary comparisons | \(T=d\) tables adds \(\approx d\log d\) bits \(\Rightarrow w\) adds \(1/2\); \(T=dg\) tables super-leading | Unrestricted dimension adds \(\Omega(X)\): cost \(2^{\Omega(X)}\); catastrophic, uncontrolled |
| **3. Optimistic shell-coordinate grouping of one digit sequence per half-line at \(O(g)\) levels** | \(2d'\) shell variables per level \(\times3g\) levels \(=6gd=O(\sqrt b)\) | Same as Option 1 but shell digits \(v+Aw\) are not pinned to balanced range | \(O(g)\) shared level groups; \(h_j\) grows by \(d'\); cutoff \(H_{h+d}\sim(h+d)B^2\) | Position tuples \(D_*\) | Cutoff ratio \(\le\mathrm{poly}(d)^{3g}\); log2 \(=O((\log b)^{3/2})=o(X)=D_*\) | Gaussian dims \(s+O(\sqrt b)=O(\sqrt b)\); \(2^{O(\sqrt b)}=D_*\). **But** digits satisfy only \(|v+Aw|\le D_h=\Theta(\sqrt h B^{3/2})\); sign/residual comparison still interval length \(\ge B\Rightarrow w=1/2\) |

**Failed quadratic-encoding certificates (exact counts in output Part 3C).**
1. **Compressing a nonzero bounded box by one sum-of-squares ball fails.**
   For \(M=1\), the box \(\{(P_1,P_2):|P_i|\le1\}\) has 9 points;
   \(P_1^2+P_2^2\le M^2\) accepts only 5 and **falsely rejects 4/9
   (44.4%)**. For \(M=2\): accepts 13/25, **rejects 12/25 (48.0%)**.
   Therefore simultaneous nonzero prefix bounds cannot be replaced by one
   quadratic constraint \(Q\le M^2\) without losing valid tuples.
2. **Even quadratic forms cannot certify the sign.** For \(|e|\le10\)
   (resp. 20), all 10 (resp. 20) positive values collide with their
   negatives under \(J=e^2\); no table weight \(a(J)\) depending only on
   an even quadratic invariant can separate \(e>0\) from \(e<0\)
   (10/10 and 20/20 ambiguous).
3. **Zero-prefix compression is valid but only for F=0.** The identity
   \(\sum_iP_i^2=0\iff\forall i,\ P_i=0\) passed on all 125 triples in
   \([-2,2]^3\). Thus if one uses canonical balanced digits, one sum-of-zero
   square table can replace all preceding-prefix equalities; this is the
   one place where a quadratic table helps (adding one table costs only
   **5.75 bits** for \(h=2\) in the period product). It does not remove
   the decisive-digit sign interval of length \(\Theta(B)\).
4. **Short-box hypothesis failure.** Base-\(B\) digit boxes have
   \(B_0=B=A_{\rm rad}^2+1=2^{\Theta(\sqrt b)}\); Lemma 9.1 requires
   \(B_0=b^{O(1)}\). At \(b=256\), \(B=65537\) and
   \(\log_2B=16=\log_2(b^2)\); at \(b=4096\), \(\log_2B=64>\log_2(b^2)=24\);
   asymptotically \(\log_2B=\Theta(\sqrt b)\) exceeds \(c\log_2b\) for
   every fixed \(c\). One cannot legally apply the short-box bound to
   base-\(B\) digit variables.
5. **Table-count / period blow-up.** With \(L_i'=8h(m_i+1)\), adding
   \(T\) tables multiplies the period product by at least
   \(8^T(h+T)^{h+T}/h^h\). For \(h=2\): \(T=1\) gives **5.75 bits**
   (harmless, \(D_*\)); \(T=20\) (\(d=20\) at \(b=256\)) gives **156.11
   bits**; \(T=36\) gives **305.42 bits**. Since
   \(d\log_2d\sim\frac12\alpha X\) is the same order as the original
   \(w d\log_2b\), using \(d\) separate tables adds another \(w=1/2\)
   effect. Using \(T=gd=\Theta(\sqrt b)\) tables (one per digit) gives
   \(T\log_2T=\Theta(\sqrt b\log b)\gg X\), super-leading.
6. **Binary splitting of base-\(B\) digits.** Each digit needs
   \(r=\log_2B=\Theta(\sqrt b)\) binary short variables. Per half-line
   \(3g r\approx3\sqrt b\cdot\sqrt b=3b\) bits; over \(d'=\Theta(d)\)
   half-lines \(\Theta(g d\sqrt b)=\Theta(b)\) short variables. Even with
   \(\ell=O(1)\) for \(B_0=2\), cost \(2^{\Theta(b)}\gg2^X\).

### 4.3 Residual comparison values and the long-interval exponent

The residual comparison is **not** a short box in any faithful encoding:

* Canonical balanced digits of \(F\): digit bound \(E=(B-1)/2\), threshold
  \(M=1/2\), so the only residual integer value is \(P_m=0\) (1 value).
  However, the first decisive **sign** condition is
  \(e_{j-1}\in[1,(B-1)/2]\), an interval of length \(\Theta(B)\).
* Shell-coordinate digits \(v+Aw\) with \(h\) fixed: \(E=D_h=\Theta(B^{3/2}\sqrt h)\),
  so \(M=\Theta(B^{1/2}\sqrt h)\) and residual comparison has
  \(2\lfloor M\rfloor+1=\Theta(B^{1/2})\) values: **\(B^{\Theta(1)}\)**
  possible values. Toy raw \(F\) at \(K=B\): \(M=231\) (\(B=5\), 463
  values) and \(M=1207\) (\(B=17\), 2415 values), also \(B^{\Theta(1)}\).
* Actual raw \(F\) with paper \(K=4B^{2g}\): \(E_{\rm raw}=8KD_h+O(D_h)\)
  gives \(\log_BM_{\rm raw}=3.99,5.21,5.99,7.21,7.99,9.21\) on our cells,
  consistent with \(2g+\Theta(1)\): **\(B^{\Theta(g)}\)** possible
  values. Including a top-variable bound \(\|z\|_\infty\) with
  \(\log_2\|z\|_\infty=o(X)\) only changes this by \(B^{o(g)}\).

**Lemma 4.1 (interval exponent retained).** Suppose \(d'\) half-lines
are replaced by first-decisive conditions whose sign or residual
comparison intervals have lengths \(L\) satisfying
\[
  c\,\log_2B\le \log_2(2L)\le C\,g\log_2B
\tag{4.1}
\]
for constants \(c,C>0\) (the lower bound holds because base-\(B\) digit
sign intervals have length \(\ge B\); the upper bound holds because
\(\log_2B\approx\sqrt b\), \(g=O(\sqrt{\log b})\) and
\(\log_2F_j=O(g\log_2B)\)). Then for fixed \(\alpha>0\),
\[
  \bigl(1+\log_2(2L)+\log_2(b+2)\bigr)^{d'}
   =b^{(1/2+o(1))d}=b^{d/2+o(d)}.
\tag{4.2}
\]
**Proof.** \(0.5\log_2b+O(1)\le \log_2\log_2(2L)\le
0.5\log_2b+\log_2(Cg)+O(1)\). Since
\(\log_2g=\frac12\log_2\log_2b+O(1)=o(\log_2b)\), uniformly
\(\log_2\log_2(2L)=\frac12\log_2b+o(\log_2b)\). Multiplying by
\(d'=\Theta(d)\) and exponentiating gives
\[
 \log_2(\text{interval factor})
 =d'\Bigl(\frac12\log_2b+o(\log_2b)\Bigr)
 =\Bigl(\frac12+o(1)\Bigr)d\log_2b .
\tag{4.3}
\]
Equivalently the subleading difference is \(O(d\log\log b)=o(X)=D_*\).
In particular \((\log B)^d=b^{d/2+o(d)}\), so the interval exponent
remains \(w=1/2\); halving to \(w=1/4\) would require
\(\log_2L=O(\sqrt{\log_2b})\), i.e. \(L=2^{O(\sqrt{\log b})}\)
subpolynomial in \(b\), whereas base-\(B\) digits have
\(B=2^{\Theta(\sqrt b)}\). \(\square\)

Numerical checks from output Part 3D (using exact paper parameters):

| \(b\) | \(a\) | \(d\) | \(g\) | \(\log_2B\) | \(w_{\rm orig}\) \((L=B^{3g})\) | \(w_{\rm pref}\) \((L=B)\) | \(w_{\rm pref}\) \((L=B^{1/2})\) | \(\frac{\log_2d}{\log_2b}\) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 8 | 12 | 1 | 8.01 | 0.8338 | 0.6674 | 0.5984 | 0.5975 |
| 256 | 16 | 20 | 1 | 16.00 | 0.7323 | 0.5876 | 0.5214 | 0.5402 |
| 1024 | 32 | 36 | 1 | 32.00 | 0.6755 | 0.5460 | 0.4807 | 0.5170 |
| 4096 | 64 | 64 | 1 | 64.00 | 0.6405 | 0.5238 | 0.4603 | 0.5000 |
| 65536 | 256 | 222 | 2 | 256.00 | 0.6626 | 0.5061 | 0.4494 | 0.4872 |
| \(2^{20}\) | 1024 | 794 | 2 | 1024.00 | 0.6295 | 0.5015 | 0.4530 | 0.4816 |

All columns tend to \(1/2\); the differences are \(o(X)=D_*\). The last
column is the contribution of \(T=d\) separate zero tables
(\(d\log_2d/(d\log_2b)\to1/2\)): combined with sign intervals it would
double the \(w\) term to \(1\).

### 4.4 Encoding preceding prefixes requires \(\Omega(d\log b)\) variables independently

In the raw paper-scale expansion, \(E_{\rm raw}\ge 8K B^{3/2} c\) and
\(K=4B^{2g}\), so \(M_{\rm raw}\ge c' B^{2g+1/2}\). Encoding one
undecided prefix value \(P_i\in[-M_{\rm raw},M_{\rm raw}]\) by base-\(B\)
digits requires
\[
  r=\lceil\log_B(2M_{\rm raw}+1)\rceil\ge 2g+1
\tag{4.4}
\]
digit variables. Worst case (first decisive at the last position, or
terminal) there are \(m_{\rm pos}-1\ge3g-2\) undecided prefixes per
half-line, hence
\[
  (m_{\rm pos}-1)r\ge(3g-2)(2g+1)=\Omega(g^2)
\tag{4.5}
\]
variables per half-line, and over \(d'=\Theta(d)\) half-lines
\[
  m_{\rm vars}=\Omega(d g^2)=\Omega(d\log b)=\Omega(X),
\tag{4.6}
\]
since \(g\sim\sqrt{\log_2b}/\alpha\) gives
\(g^2\log_2b\)-ratio \(1/\alpha^2=\Theta(1)\) for fixed \(\alpha\)
(\(1/12\) at the baseline \(\alpha=\sqrt{12}\)). Numeric values for
\(d(3g)(2g)\) at \(b=256,1024,4096,65536,2^{20}\) are
\(120,216,384,5328,19056\), i.e. \(\Theta(X)\) (ratios to
\(d\log_2b\) around \(1/2\)–\(1.5\) due to the \(g\) ceiling; asymptotic
ratio \(1/\alpha^2\)).

These variables have range \(M_{\rm raw}\) or coefficient digits of
range \(B\), neither polynomial in \(b\). Kept as unrestricted Gaussian
variables they add \(\Omega(X)\) dimensions, costing \(2^{\Omega(X)}\)
(leading order, not \(D_*\)); hypothetically applying short-box adds a
\(\log\log b\) factor per variable, \(2^{\Omega(X\log\log b)}\); binary
splitting costs \(\Theta(b)\) or more. Hence the stopping rule
"\(\Omega(d\log b)\) new Gaussian variables with uncontrolled exponential
cost" is realized by independent prefix encoding. The optimistic shared
digit sequence (Option 1) uses only \(O(\sqrt b)=D_*\) variables, and
shell grouping (Option 3) only \(O(\sqrt b)\) variables/table growth, but
both still leave an interval of length \(\ge B\) and hence \(w=1/2\);
the shared zero-prefix compression works only for exact zeros, not for
nonzero bounded prefixes (failed certificate 1 above).

### 4.5 Full material-cost ledger

Define the paper ledger \(T_{\rm total}=T_{\rm setup}+T_{\rm target}
+T_{\rm failed}+T_{\rm verification}\).

| Item | Count / cost |
|---|---|
| **Setup / preprocessing** | Existing shell tables: at most \(2g\) low tables, cutoffs \(H_{h_j}\sim h_jB^2\), period product \(\prod_i(m_i+1)\sim B^{4g}=Y^4\), log2 \(O(X)\). Prefix theorem adds no weights/tables. Option 1 canonical representation adds \(m_{\rm pos}\) digit vars/half-line and equality data, or if range constrained by tables: \(T=3gd=\Theta(\sqrt b)\) tables with cutoffs \(\Theta(gB^2)\), period multiplier \(2^{\Theta(\sqrt b\log b)}\gg2^X\). Option 3 shell grouping adds \(O(d')\) coordinates per level, cutoff ratio \(\mathrm{poly}(d)^{O(g)}\) with log \(O((\log b)^{3/2})=o(X)\), table-length increase \(O(gd'B^2)=B^{O(1)+o(1)}\) bits (\(D_*\)). |
| **Target work: positions** | Contributing position tuples \((m_{\rm pos}+1)^{d'}=(O(g))^{d'}=2^{O(d\log g)}=D_*\), since \(d\log g=O(\sqrt{b/\log b}\log\log b)=o(X)\). Full signed states \((2m_{\rm pos}+3)^{d'}\) also \(D_*\). |
| **Target work: sign / residual intervals** | \(d'\) sign intervals of length \(\Theta(B)\) (unavoidable for a half-line sign of a base-\(B\) digit; even quadratic norms cannot separate signs). Cost \((\log B)^{d'}=b^{d/2+o(d)}\), \(w=1/2\) retained. Shell-scale residual intervals length \(B^{\Theta(1)}\) add at most another factor of the same order: \(b^{d/2+o(d)}\). Raw-\(K\) residual \(B^{\Theta(g)}\) adds only \(D_*\) over \((\log B)^d\). |
| **Target work: equality/zero constraints** | One interval length 1 per half-line for \(F=\sum e_tB^t\) plus one equality \(P_{j-1}=0\): \(O(d)\) intervals of length 1 cost \((\log b)^{O(d)}=2^{O(d\log\log b)}=D_*\). One combined sum-of-zero-squares quadratic table adds 5.75 bits at \(h=2\) (\(D_*\)). Uncompressed per-prefix intervals/tables: \(\Theta(gd)\) constraints; interval version gives \((\log B)^{gd}\): log2 \(\Theta(gd\log_2 b)=\Theta(\sqrt b\log b)\gg X\); table version \(T=\Theta(gd)\) gives \(T\log T=\Theta(\sqrt b\log b)\gg X\). |
| **Target work: separate quadratic tables / periods** | \(T=1\): \(D_*\) (5.75 bits). \(T=d\): log2 multiplier \(\approx3d+d\log_2d\sim\frac12\alpha X\), adds \(w=1/2\) (total with sign intervals \(w=1\)). \(T=gd\): \(2^{\Theta(\sqrt b\log b)}\) super-leading. Polynomial growth of \(h_j\) alone (no extra tables) at fixed \(T=O(1)\) stays \(D_*\). |
| **Target work: new variables / Gaussian dimension** | Option 1: \(O(gd)=O(\sqrt b)\) extra vars; if unrestricted \(+O(\sqrt b)\) dims, \(2^{O(\sqrt b)}=D_*\); range constraint illegal for Lemma 9.1; binary bits \(\Theta(b)\) cost \(2^{\Theta(b)}\). Option 2: \(\Omega(d\log b)=\Omega(X)\) vars, \(2^{\Omega(X)}\), uncontrolled. Option 3: \(6gd=O(\sqrt b)\) extra Gaussian vars, total dim \(s+O(\sqrt b)=O(\sqrt b)\), \(D_*\), but sign/residual remains interval. |
| **Target work: failed certificates** | 4/9 and 12/25 false rejects for sum-of-squares box compression; 10/10 and 20/20 sign ambiguities under even \(e^2\); short-box hypothesis violation \(B_0=2^{\Theta(\sqrt b)}\) not \(b^{O(1)}\); period multiplier 156.11 bits at \(d=20\) or 305.42 bits at \(d=36\); binary split 6.97 bits/half-line at \(B=5,g=1\) and 36.79 at \(B=17,g=3\) (and \(\Theta(b)\) asymptotically). |
| **T_failed (research)** | No new randomized/heuristic search; small exact certificate enumerations above. |
| **T_verification** | Script runtime **4.87 s**; 22,811 Part-1 sequences, 23,476 full-box Part-2 inputs, 182,244 paper-scale input checks, 800 shell-digit controls, 1,744 unaligned control evaluations; all failures 0. |
| **Peak memory** | \(O(gd)=O(\sqrt b)\) holders for prefix positions; exact rational/integer test data polynomial; Option 3 adds \(O(gd)\) variables and table lengths \(B^2\) per existing level (already present); no new \(B^{d}\) arrays. |

### 4.6 Stopping-rule verdict

1. **Exact prefix identity:** valid (Lemma 2.1, Corollary 2.3); verified
   exhaustively in Part 1 and on the actual middle-slope form in Part 2.
2. **Residual comparison:** remains \(B^{\Theta(1)}\) at shell/toy scaling
   and \(B^{\Theta(g)}\) for raw \(F\) at paper \(K\); only canonical
   balanced digits reduce the residual set to \(\{0\}\), and even then the
   decisive-digit sign condition is an interval of length \(\Theta(B)\).
   Applying the existing long-interval evaluator therefore retains
   \((\log B)^d=b^{d/2+o(d)}\), i.e. **\(w=1/2\)**, not \(1/4\).
3. **Quadratic encoding:** failed certificates show no valid one-table
   encoding of nonzero prefix boxes, no even-quadratic sign test, no
   legal short-box treatment of range \(B\), and period/table-count
   blow-up for separate tables/constraints; independent prefix encoding
   needs \(\Omega(d\log b)\) new variables with \(2^{\Omega(X)}\) cost.
4. **Conclusion:** Stop the C11-03 leading-constant claim. The exact
   prefix decomposition is a genuine, verified structural identity, but it
   does not yield a cheaper simultaneous quadratic encoding or reduce the
   interval exponent. Leading constant stays \(\sqrt{12}\); all savings
   would be \(D_*\) subleading at best. No \(O(n^{1/3})\)/ECDLP claim is
   made.

---

## 5. Reproducibility and files

```
python c11_first_prefix_toy.py > c11_first_prefix_output.txt
```

(The delivered output was written as UTF-8; equivalent PowerShell:
`python c11_first_prefix_toy.py | Out-File -Encoding utf8 c11_first_prefix_output.txt`.)

Files produced (no existing file modified):

* `C11_FIRST_PREFIX_OPTION.md` — this report.
* `c11_first_prefix_toy.py` — deterministic exact-integer script
  (Parts 1–3), runtime 4.87 s, well under 2 min.
* `c11_first_prefix_output.txt` — full transcript with all per-cell
  counts, failure counters, failed certificates, and exponent table.
