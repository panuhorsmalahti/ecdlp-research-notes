# C11_HEIGHT_ACCOUNTING_OPTION.md

**Assignment:** C11-19 (CODEX_NEXT_IDEAS_11.md) — separate integer/CRT height accounting according to base complexity.  
**Date:** 16 December 2026.  
**Deliverables (only these three files were created; no existing file was modified):**

- `C11_HEIGHT_ACCOUNTING_OPTION.md` (this note)
- `c11_height_accounting_toy.py` (deterministic exact script, standard library only)
- `c11_height_accounting_output.txt` (saved UTF-8 run: **356/356 assertions passed, 0 failed, 2.1467 s**, peak tracemalloc 147.831 KiB)

**Evidence labels.** **PROOF** = local algebraic inequalities over $\mathbb Z[X]$ and compatibility with Zhang's §7–§8 setup. **TOY** = exact finite computation on the C11-04 fixture $R=(\mathbb Z/27\mathbb Z)[X]/(X^3+2X^2+1)\cong\mathrm{GR}(27,3)$, $\lambda^*=X$. The GR(27,5) checks in C11-08/C9-1 are not needed here; the C11-04 exact oracle is GR(27,3). **No $O(n^{1/3})$, practical-ECDLP, subexhaustive, or leading-constant claim is made.**

---

## 0. Verdict summary

1. **Toy exact reduction is large for cheap representative/degree accounting, but not from joint optimization.** On the exact C11-04 integer polynomial and digit domain:
   - Published uniform bound $U_{\rm pub}=(2C+1)^sM_0^h(mM_0)^W$: $\log_2=158.9001$ (159 bits).
   - C11-04's already-individualised bound (oracle bases): $\log_2=49.6067$ (50 bits); needed **9 primes, 387 X-points, 11,610 outer support-term evaluations**. (The C11-04 line called this "certified $U_Z$"; it is *not* the literal paper uniform bound.)
   - Best support-aware/centred/exact-term-sum accounting: bound $\log_2=33.8574$ (34 bits) with individual degree $D=27$; needs **7 primes, 196 X-points, 5,880 outer terms**.
   - Relative to the published uniform bound (24 primes, 1032 X-points, 30,960 outer terms): **primes $-17$ ($-70.8\%$), X-points $-836$ ($-81.0\%$), outer terms $-25{,}080$ ($-81.0\%$)**. Relative to the already-tighter C11-04 baseline: **primes $9\to7$, X-points $387\to196$ ($-49.4\%$), outer terms $-5{,}730$ ($-49.4\%$)**.
2. **Joint optimization itself adds exactly 0 bits on the actual C11-04 bases.** At $\lambda^*=X$, $\|U\|_1=5$, $\|\lambda^*\|_1=1$ (monomial, log-weight 0), and $\|\lambda^{*-1}\|_1=51$ with *constant* shifted exponent $s_E=2$ (the large-height base is always at its maximum). Thus individual maxima, exact joint maximum and the support-box ellipsoidal relaxation all give the same bound $49.6067$ bits. The realised savings come from (i) local norms vs $(mM_0)^W$, (ii) individual degree $D_{\max}=33$ or $27$ vs $D_Z=42$/$32$, (iii) centred representative $\lambda^{*-1}=[0,-2,-1]$ with norm $3$, (iv) support-only elimination of the $\lambda^{*-1}$ factor because $E\ge0$ on support ($E\in[0,6]$), and (v) exact sum of term norms instead of $N_{\rm tuples}\times$ max term.
3. **Controls show joint optimization can only help when several variable-exponent bases have norm $>1$ and their maxima conflict.** Synthetic two-expensive-base controls save $\log_2 3$ (1.585 bits) and $\log_2 25=2\log_2 5$ (4.644 bits) for exact joint max, while repeated-base splitting overcounts by exactly $2\log_2 5=4.644$ bits and is removed by merging equal lifts. But in both two-expensive controls the Löwner-ellipsoid relaxation is **worse than the individual-maxima bound** ($40.13>38.22>36.64$ bits; $80.47>70.92>66.28$ bits), i.e. dominated. A simultaneous-maxima control saves 0.
4. **Toy overhead can cut both ways.** Folded norm/domain accounting costs about 0.00082 s vs 0.0552 s saved auxiliary runtime in our Python run; but naive enumeration of the 2430 nonzero-weight full tuples to compute the exact term-norm sum costs 0.1742 s, *more* than the saving, and ellipsoid calls cost ~3.2 ms each for zero bit gain. Asymptotically all of this is $D_*$-level hidden work, **not** a leading $Y$-exponent improvement.
5. **Stopping rule.** Stop the expensive joint-optimisation/ellipsoidal branch: its marginal reduction in actual auxiliary evaluations is zero on the actual fixture and is dominated on two-expensive-base controls. Keep only cheap centred-representative/monomial/support/degree/term-sum accounting (with shell folding/DP, not brute tuple enumeration) as a possible hidden-factor optimisation; even that gives no asymptotic-leading or ECDLP claim.

---

## 1. Exact paper extraction and individual inequality (PROOF)

### 1.1 Uniform bound and definitions

From `arithmetic.tex` §8.1 (integer reconstruction):

- One separated sum at a unit node of §7 has all powers nonnegative and total exponent bounded by an explicit $W$; $s$ is the number of integer variables and $h$ the number of quadratic restrictions.
- Each remaining nonzero base is represented as a polynomial of degree $<m$ over $\mathbb Z$ in $X$ using coordinates in $[0,M_0)$. Scalar integer weights are represented modulo $M_0$; signs are kept separate.
- $Z$ is the sum of ordinary polynomial products, so
  \[
  \deg Z\le D_Z=(m-1)W,\qquad
  \|Z\|_1\le U_Z=(2C+1)^s M_0^h (mM_0)^W.
  \tag{1.1}
  \]
  Reason given in the paper: each base coefficient norm is at most $mM_0$, and at most $(2C+1)^s$ tuples contribute. Both $D_Z$ and the bit length of $U_Z$ are $\le D_*$ (in the paper's notation absorbed in the super-polynomial factor).
- Auxiliary prime rules: odd primes $\ell>D_Z+\sum_j\deg V_j+2$, where $V_j$ range over the polynomial representatives of the bases at this node; skip primes killing an entire $V_j$; take primes until their product exceeds $2U_Z$. At each prime at least $D_Z+1$ field elements avoid all roots of these polynomials.

Supporting definitions from `lifting.tex` §7 and `search.tex` §4:

- $D_{\rm w}=p^eD'$ with $p\nmid D'$, $M_0=p^{e+1}$, $R=(\mathbb Z/M_0\mathbb Z)[t_0]/(\widetilde f)$, residue field $k=\mathbb F_{p^m}$.
- Positive-exponent lift of each shifted pair: $U=[V^a]_K$, $U'=[V^{-a}]_K$; ordinary polynomial $U^{P(z)+J_0}U'^{J_0}$, $J_0=C^2+1$, $C\ge1$; exponents positive and sum $\le3J_0$. The total number of interpolation nodes is $N=1+E_*+3Kr_0J_0\le D_*Y^2$.
- At a scalar unit node $\lambda$, the monomial $\lambda^E$ may use negative powers because $\lambda$ is a unit; this is the only place negative $E$ is allowed, and off-support terms cancel between the two sides of a signed difference. No negative power of the formal $t$ occurs in $\widehat H$.
- After interpolation in $R[t]$, keep degrees $0,\dots,K$, choose representatives in $[0,M_0)$ for each coordinate, divide by $p^e$, reduce mod $p$, multiply by $(D'\bmod p)^{-1}$. This is well defined because changing a representative by $M_0$ changes the quotient by $p$.
- `search.tex` eq. (normal): sum over $\|x\|^2=J$ of nets/quotients and scalar bases $c_\rho^{Q_\rho(x)}$, $c_\rho\in k^\times$, $Q_\rho$ integer-valued degree $\le2$; $h_0\le4d-1$, $h_1\le d$, index norm bounds $H_W\le Y D_*$, $H_C\le D_*$.

### 1.2 Individual representative bound (exact derivation)

Let $\mathcal T$ be the contributing tuple set (support and nonzero table weights), $N_{\rm tuples}=|\mathcal T|$. For $z\in\mathcal T$ write the term as
\[
P_z(X)=\operatorname{sgn}(z)\,w(z)\prod_{i=1}^r V_i(X)^{e_i(z)},\qquad
e_i(z)\in\mathbb Z_{\ge0},\quad w(z)>0,\quad \operatorname{sgn}(z)\in\{\pm1\},
\]
where $V_i\in\mathbb Z[X]$ are the chosen base representatives, $e_i(z)$ the positive exponents, and $w(z)$ the product of cleared integer table weights. Then:

1. **Submultiplicativity:** $\|fg\|_1\le\|f\|_1\|g\|_1$ on $\mathbb Z[X]$ (expand coefficients and apply the triangle inequality), hence $\|V_i^{e}\|_1\le\|V_i\|_1^{e}$.
2. **Signs/roots of unity:** $|\operatorname{sgn}(z)|=1$; a factor $\pm1$ contributes norm 1 and can be kept separate. More generally a scalar root of unity represented by $\pm1$ is free if centred; if left as $[0,M_0)$ representative $M_0-1$ it would wrongly cost $\log_2(M_0-1)$.
3. **Triangle inequality:**
\[
\|Z\|_1\le\sum_{z\in\mathcal T}w(z)\prod_{i=1}^r\|V_i\|_1^{e_i(z)}
\;\le\; N_{\rm tuples}\,W_{\rm tables}\prod_{i=1}^r\|V_i\|_1^{\bar e_i},
\tag{1.2}
\]
where $\bar e_i=\max_{z\in\mathcal T}e_i(z)$ and $W_{\rm tables}=\max_z w(z)$ (or one may retain the exact term sum on the left, or the weight sum $\sum_z w(z)$). In logarithmic form:
\[
\log\|Z\|_1\le \log N_{\rm tuples}+\sum_i \bar e_i\log\|V_i\|_1+\log W_{\rm tables}
\quad\text{(individual maxima)}
\tag{1.3}
\]
and the sharper joint form replaces $\sum_i\bar e_i\log\|V_i\|_1$ by
\[
\max_{z\in\mathcal T}\sum_i e_i(z)\log\|V_i\|_1.
\tag{1.4}
\]
Setting every $\log\|V_i\|_1\le\log(mM_0)$ and $\sum_i e_i(z)\le W$, $W_{\rm tables}\le M_0^h$, $N_{\rm tuples}\le(2C+1)^s$ recovers exactly the paper bound (1.1). Thus (1.3)–(1.4) is a refinement of the same inequality chain, not a different heuristic.

### 1.3 Special cases and compatibility checks

- **Monomials:** $V=X$ has $\|V\|_1=1$, so $\log\|V\|_1=0$; its exponent disappears from the height bound but still counts in the degree bound.
- **Scalar bases / roots of unity:** degree-0 representative $c\in[0,M_0)$ has norm $|c|$; centring to $[-\lfloor M_0/2\rfloor,\lfloor M_0/2\rfloor]$ minimizes $|c|$ (e.g. $-1$: norm $26\to1$, saving 4.70 bits per factor). A scalar with small absolute value remains cheap; a generic scalar has norm of order $M_0$.
- **Repeated lifts:** the paper uses one shared lift for every redundant representation and both sides of each signed difference. If the same polynomial occurs several times as $V_i$, combine exponents $\sum e_i(z)$ before taking maxima; treating copies separately can overcount individual maxima by $\sum\max e_i-\max\sum e_i$.
- **Negative exponents:** in the integer polynomial $Z$ all exponents are nonnegative; negative $E$ occurs only off support at scalar unit nodes and cancels between indicator sides. On support of the toy, $E\ge0$; the oracle's global positivity shift $\lambda^{E+s_E}\lambda^{-E}$ uses a norm-51 inverse base, whereas the support-only representation $\lambda^E$ is already nonnegative and needs no inverse base.
- **Cleared denominator normalisation:** $D_{\rm w}=9=3^2$, $e=2$, $D'=1$, $M_0=p^{e+1}=27$. Cleared table entries $a=(3,0,1,0,2)$ are not divisible by $p^e$ individually; their label sums are 3 per level and 225 over two levels ($=D_{\rm w}\cdot25$). One must not divide weights by $p^e$ before reconstruction. The integer sum $Z$ is formed with these cleared weights; its reduction mod $(M_0,\widetilde f)$ equals the pre-division node value $9\cdot X$; low interpolated coefficients are divisible by $9$ and late division recovers $1\in\mathbb F_3$ (verified in the script: $H_{\rm can}(t)=[(19,0,0),(0,12,0)]$, $9H_{\rm can}=[(9,0,0),(0,0,0)]$, quotient mod 3 $=[(1,0,0),(0,0,0)]$).
- **Representative rewriting compatibility:** replacing a representative $V$ by $V+M_0H$ (e.g. centring a coordinate) changes $Z$ by a multiple of $M_0$ in $\mathbb Z[X]$; replacing $\lambda^2\lambda^{-2}$ by $1$ uses $\lambda\lambda^{-1}\equiv1\pmod{(M_0,\widetilde f)}$, changing $Z$ by a multiple of $\widetilde f$ modulo $M_0$. In either case $Z\bmod(M_0,\widetilde f)$ is unchanged, so the component in $R$ before $p^e$-division is unchanged; the division well-definedness argument uses only $M_0=p^{e+1}$. However, the **same** representatives must be used in the auxiliary-prime evaluator (see failed-candidate control §3.3); otherwise one bound does not bound the polynomial actually reconstructed.

### 1.4 Joint optimisation, constrained domain, ellipsoidal relaxation, exact maximum

Let $w_i=\log\|V_i\|_1\ge0$. The exponent functions $e_i(z)$ are integer-valued quadratic polynomials in $z$, so
\[
F(z)=\sum_i w_i e_i(z)
\]
is a quadratic polynomial in $z\in\mathbb Z^s$. The exact joint upper bound is $\max_{z\in\mathcal T}F(z)$. Similarly the individual degree bound is $\max_{z\in\mathcal T}\sum_i e_i(z)\deg V_i$ (a second quadratic objective, linear in the exponents).

- **Intended paper-domain algorithm:** quadratic constraints $z^TQ_iz\le R_i$ and affine intervals. One can optimise $F$ exactly by enumeration only if the domain is small; in general the integer quadratic maximisation is nonconvex/hard, so one relaxes.
- **Ellipsoidal relaxation:** replace each box/constraint by an enclosing ellipsoid (for an axis-aligned box $[c_i-h_i,c_i+h_i]$ in dimension $d$, the Löwner/minimum-volume ellipsoid is $\sum_i(z_i-c_i)^2/h_i^2\le d$; quadratic balls are already ellipsoids). On an ellipsoid, the continuous maximum of an indefinite quadratic $z^TAz+b^Tz+c$ is a trust-region subproblem solved by diagonalising the quadratic form and solving the scalar secular equation (implemented in the script by Jacobi eigen-decomposition + bisection); every stationary maximum lies on the boundary if positive curvature exists, so the result is a certified upper bound for the discrete domain. A cruder ellipsoidal monomial Cauchy–Schwarz bound is also possible but looser.
- **Exact toy maximum:** the 3 outer variables $(l,\nu,k)$ have 60 integer points (30 support); exact maximisation is immediate enumeration. The two shell balls $v_i^2+w_i^2\le4$ do not enter $F$ in this fixture. We check every relaxation upper bound against both the 30-point exact support maximum and the reconstructed $\|Z\|_1$.

---

## 2. Exact toy results (TOY)

### 2.1 Fixture and reconstructed integer polynomials

The script rebuilds the C11-04 fixture: $p=3,e=2,m=3,M_0=27$, $D_{\rm w}=9$, cleared shell table $a=(3,0,1,0,2)$ ($h=2$ levels, shell sum 15 each, total factor 225), cone domain $(l,\nu,k)\in[-1,1]\times[-2,2]\times[-2,1]$ with 60 points and 30 support points ($+18/-12$), $P\in[-6,4]$, $E\in[-1,6]$, $s_P=7$, $s_E=2$, $E^*=6$, $U(\lambda^*)=[1,1,3]$, $\lambda^*=[0,1,0]$, $\lambda^{*-1}=[0,25,26]$. Verified in $R$: full signed sum $=(0,9,0)$; 30/30 off-support cancellations; 8 off-support points with $E=-1$; 10 support points with $P<0$; $H_{\rm can}$ and late $p^e$ division as above.

Three integer polynomials reducing to the same $T^{(1)}=(0,9,0)$ in $R$:

| Polynomial | Definition | deg | max abs coeff (bits) | $\|Z\|_1$ (log2) | reduce $(27,\widetilde f)$ |
|---|---|---:|---|---|---|
| $Z_{\rm oracle}$ | C11-04: $\sum_{\rm supp}225\chi\,U^{P+7}\lambda^{E+2}\lambda_{\rm inv}^{2}$ | 33 | 4,865,525,206,425 (43 b, 42.1457) | 36,646,882,029,900 (45.0588) | $(0,9,0)$ |
| $Z_{\rm centred}$ | same with $\lambda_{\rm inv}=[0,-2,-1]$ | 33 | 17,101,374,075 (34 b, 33.9934) | 126,811,278,900 (36.8839) | $(0,9,0)$ |
| $Z_{\rm supp}$ | support-only: $\sum_{\rm supp}225\chi\,U^{P+7}\lambda^{E}$ | 27 | 1,923,630,525 (31 b, 30.8412) | 14,090,746,500 (33.7140) | $(0,9,0)$ |

$Z_{\rm oracle}-Z_{\rm centred}$ is coefficientwise divisible by $27$; $Z_{\rm oracle}-Z_{\rm supp}$ is not coefficientwise divisible by 27 but is zero modulo $(27,\widetilde f)$ (the $\lambda\lambda^{-1}$ relation modulo $\widetilde f$ and 27). Zero coefficients: $Z_{\rm oracle}$ has four zero low coefficients $X^0,\dots,X^3$ (min $e_U=5$), $Z_{\rm supp}$ none; zero coefficients lower actual height but do not change any a-priori bound.

### 2.2 Norms and bounds at $\lambda^*$

Base norms (degree $<3$ power-basis representatives):
\[
\|U\|_1=5\ (2.3219),\quad \|\lambda^*\|_1=1\ (0),\quad
\|\lambda^{*-1}\|_1=51\ (5.6724),\quad
\|[0,-2,-1]\|_1=3\ (1.5850).
\]
Exponent maxima over the support/full domain: $\max e_U=11$ at $(1,-2,-2)$; $\max(E+2)=8$ at $(-1,-2,-2)$ and $(-1,2,1)$; $e_{\lambda_{\rm inv}}=2$ constant; $W=11+8+2=21$. Note $\max(e_U+E+2+2)=20\le21$ even jointly.

| Accounting scheme (at $\lambda^*$) | Formula / value | $\log_2$ | bits | Valid for |
|---|---|---:|---:|---|
| Published uniform $U_{\rm pub}$ | $5^7\cdot27^2\cdot81^{21}=681{,}872{,}153{,}\dots$ | 158.9001 | 159 | $Z_{\rm oracle}$ (all) |
| Individual maxima, oracle bases $U_{\rm or}$ | $225\cdot30\cdot5^{11}\cdot1^8\cdot51^2=857{,}263{,}183{,}593{,}750$ | 49.6067 | 50 | $Z_{\rm oracle}$ |
| Exact term-norm sum, oracle $U_{\rm or,sum}$ | $225\cdot51^2\sum_{\rm supp}5^{e_U}=40{,}479{,}281{,}718{,}750$ | 45.2022 | 46 | $Z_{\rm oracle}$ |
| Individual maxima, centred inverse $U_{\rm cent}$ | $225\cdot30\cdot5^{11}\cdot3^2=2{,}966{,}308{,}593{,}750$ | 41.4318 | 42 | $Z_{\rm centred}$ |
| Exact term-norm sum, centred $U_{\rm cent,sum}$ | $225\cdot9\sum5^{e_U}=140{,}066{,}718{,}750$ | 37.0273 | 38 | $Z_{\rm centred}$ |
| Individual maxima, support-only $U_{\rm supp}$ | $225\cdot30\cdot5^{11}=329{,}589{,}843{,}750$ | 38.2619 | 39 | $Z_{\rm supp}$ |
| Exact term-norm sum, support-only $U_{\rm supp,sum}$ | $225\sum5^{e_U}=15{,}562{,}968{,}750$ | 33.8574 | 34 | $Z_{\rm supp}$ |

All seven bounds satisfy $U\ge\max|{\rm coeff}|$ and $U\ge\|Z\|_1$ for their associated polynomial (explicitly asserted in the script). The shell scalar is $225=15^2$ (sum of shell table weights); using unfolded nonzero tuples gives max per-tuple table weight $3\cdot3=9<M_0^2=729$, tuple counts 10,140 table-range / 4,860 nonzero / 2,430 support nonzero. The collapsed outer count is 30 support points $\times225$; the exact full-tuple term sum equals the folded value. The published $U_{\rm pub}$ also uses $C=2,s=7,h=2,W=21$ (full 3 outer + 4 shell coordinates); the outer-only 3-variable variant with $M_0^2$ has $\log_2=149.6124$, still far above actual heights. **Control:** $U_{\rm cent,sum}$ ($\log_2=37.0273$) and $U_{\rm cent}$ are *not* valid for $Z_{\rm oracle}$ ($\max$ coeff $\log_2=42.1457$, $\|Z\|_1$ $\log_2=45.0588$); the base rewrite and evaluator must match.

### 2.3 Joint maximum vs individual maxima vs ellipsoidal relaxation

In bits of the objective $F=\sum w_i e_i$; add $\log_2(30\cdot225)=12.7203$ for the total norm bound.

| Control | Individual max | Exact joint max | Saving (ind $-$ joint) | Ellipsoid (support split) | Ellipsoid (full box) | Comment |
|---|---:|---:|---:|---:|---:|---|
| Actual $U,\lambda,\lambda_{\rm inv}$ ($w_\lambda=0$, const $2\log_251$) | 36.8861 | 36.8861 | **0.0000** | 36.8861 | 38.9997 | tie; full-box ellipsoid worse |
| Two expensive variable bases, $w_V=\log_2 3$ on $e_L$ | 38.2209 | 36.6359 | 1.5850 | **40.1333** | 46.5508 | ellipsoid dominated by ind. max |
| Two expensive variable bases, $w_V=\log_2 51$ on $e_L$ | 70.9206 | 66.2768 | 4.6439 | **80.4714** | 96.8510 | ellipsoid dominated by ind. max |
| Simultaneous maxima: both bases on $e_U$ (norms 5, 3) | 42.9758 | 42.9758 | **0.0000** | 42.9758 | 46.5322 | no joint gain |
| Repeated $U$ split: $e_1=\nu k-l+4$, $e_2=2l+2$ (norm 5 each) | 30.1851 | 25.5412 | **4.6439** | 25.5412 | 27.6548 | merging/relaxed sum removes overcount $2\log_2 5$ |

Checks: $e_1,e_2\ge0$ on support and $e_1+e_2=e_U$; $e_U$ max 11 at $(1,-2,-2)$ whereas $e_1$ max 9 at $(-1,-2,-2)$ and $e_2$ max 4 at $l=1$, so separate maxima overcount by 2 exponent units; merged/joint max is 11. For original bases, $\lambda^*$ monomial norm 1 makes $e_L$ irrelevant to height, and $\lambda_{\rm inv}$'s exponent is constant 2, hence the exact tie. Ellipsoidal relaxation is exact only because the support-B box corner $(1,-2,-2)$ maximizes the saddle quadratic; with two expensive bases the continuous ellipsoid maximum lies outside the box at fractional points and exceeds the individual-maxima bound, so as a candidate it is dominated (valid upper bound 40.1333 vs exact 36.6359, but useless once individual bound 38.2209 is available).

Other special controls: sign/root-of-unity $-1$ has `[0,M0)` representative 26 (4.70 bits) vs centred $-1$ (0 bits); scalar $c=2$ has norm 2, $c=\pm1$ centred norm 1; monomial $X$ norm 1; order of $X$ in $R^\times$ is 234, $X^{233}=\lambda^{*-1}$, centred norm 3, while writing it as the literal monomial $X^{233}$ gives norm 1 only at the cost of degree 233 (degree/threshold blowup; unused). Negative exponents/zero coefficients: 8 off-support $E=-1$ points cancel; 10 support negative $P$ shifted by $s_P=7$; $Z_{\rm oracle}$ leading four coefficients are zero.

---

## 3. Auxiliary-prime height, primes, evaluations, CRT validation (TOY)

### 3.1 Revised prime/degree accounting

Degree: oracle/centred $W=21\Rightarrow D_Z=42$ uniformly; individual max $D_{\max}=2e_U+(E+2)+2\cdot2$ has max 33 = actual degree of both $Z_{\rm oracle}$ and $Z_{\rm centred}$. Support-only $W_{\rm supp}=\max(e_U+E)=16\Rightarrow D_Z=32$ uniformly; individual max $D_{\max}=2e_U+E=27$ = actual degree of $Z_{\rm supp}$. Base-degree sums: oracle/centred $2+1+2=5$; support-only $2+1=3$. Prime threshold is $\ell>D+\sum\deg V_j+2$; primes are selected until product $>2U$.

Every admissible scheme below was actually executed end-to-end: for each odd prime $\ell$, primitive root/power/log tables were built, $D+1$ distinct nonroot X-points plus one extra check point were chosen, the discrete-log auxiliary sum (30 outer support terms; shell factor 225) was evaluated, polynomial interpolation in $X$ mod $\ell$ was checked equal to $Z(X)\bmod\ell$ and at the extra point, signed CRT across all primes recovered $Z$ coefficientwise, every coefficient obeyed the bound, and the recovered polynomial reduced mod $(27,\widetilde f)$ to $T^{(1)}=(0,9,0)$.

| Scheme | Bases / bound | $\log_2 U$ | $D$ | Primes (count; last) | Product $\log_2$ | X-pts/prime | Main X-pts | Outer support terms | Primitive table entries | CRT reg bits |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| S0 published uniform $D=42$ | oracle / $U_{\rm pub}$ | 158.9001 | 42 | 24; 167 | 160.0997 | 43 | 1032 | 30,960 | 5,148 | 7,237 |
| S1 oracle individual $D=42$ (reproduces C11-04) | oracle / $U_{\rm or}$ | 49.6067 | 42 | 9; 89 | 55.1015 | 43 | 387 | 11,610 | 1,261 | 2,498 |
| S1D oracle individual + $D_{\max}=33$ | oracle / $U_{\rm or}$ | 49.6067 | 33 | 9; 73 | 52.2854 | 34 | 306 | 9,180 | 1,021 | 1,966 |
| S1e oracle exact term sum $D=33$ | oracle / $U_{\rm or,sum}$ | 45.2022 | 33 | 9; 73 | 52.2854 | 34 | 306 | 9,180 | 1,021 | 1,816 |
| S2 centred inverse $D=42$ | centred / $U_{\rm cent}$ | 41.4318 | 42 | 8; 83 | 48.6258 | 43 | 344 | 10,320 | 1,084 | 2,142 |
| S2D centred + $D_{\max}=33$ | centred / $U_{\rm cent}$ | 41.4318 | 33 | 8; 71 | 46.0955 | 34 | 272 | 8,160 | 876 | 1,686 |
| S2e centred exact term sum + $D=33$ | centred / $U_{\rm cent,sum}$ | 37.0273 | 33 | 7; 67 | 39.9458 | 34 | 238 | 7,140 | 735 | 1,534 |
| S3D support-only individual + $D=27$ | support / $U_{\rm supp}$ | 38.2619 | 27 | 8; 67 | 45.1552 | 28 | 224 | 6,720 | 808 | 1,298 |
| **S3e support-only exact term sum + $D=27$** | support / $U_{\rm supp,sum}$ | 33.8574 | 27 | **7; 61** | 39.0892 | 28 | **196** | **5,880** | **675** | **1,171** |
| S3u count-only: support max bound, uniform $D_Z=32$ | support / $U_{\rm supp}$ | 38.2619 | 32 | 7; 67 | 39.9458 | 33 | 231 | 6,930 | — | — |

Exact prime lists:
- S0: $[53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167]$.
- S1: $[53,59,61,67,71,73,79,83,89]$ (matches C11-04 exactly; product 38,655,288,426,304,091, 56 bits; 1261 table entries; 387 X-points; 11,610 outer terms).
- S1D/S1e: $[41,43,47,53,59,61,67,71,73]$ (product 5,488,629,279,099,587).
- S2: $[53,59,61,67,71,73,79,83]$; S2D: $[41,43,47,53,59,61,67,71]$; S2e: $[41,43,47,53,59,61,67]$ (product 1,058,967,640,189).
- S3D: $[37,41,43,47,53,59,61,67]$; S3e: $[37,41,43,47,53,59,61]$ (product 584,803,025,179). Count-only S3u: $[41,43,47,53,59,61,67]$, 231 X-points.

Skipped roots and primitive roots are recorded per prime in the saved output (e.g. S1 skipped roots $[3,4,1,3,2,1,1,2,3]$, trials 19; S3e skipped roots $[3,1,1,1,2,3,1]$, trials 15); every chosen point avoided all base roots, and the threshold guarantees $\ell-\sum\deg V_j\ge D+1$ nonroots. S1e is instructive: its exact term-sum bound is 4.40 bits below S1, yet it still needs 9 primes because the 8-prime product $[41,\dots,71]$ has $\log_2=46.0955<46.2022=\log_2(2U_{\rm or,sum})$ by 0.107 bits. S3D vs S3e similarly hinge on small margins: 7 primes from 37 product $39.0892<39.2619=\log_2(2U_{\rm supp})$, so S3D needs an 8th prime, whereas S3e's term-sum bound $2U$ needs 34.8574 bits and fits in 7 primes.

### 3.2 Stage-by-stage savings

- Published S0 $\to$ S1 individual maxima (same bases, paper $D_Z=42$): **24→9 primes, 1032→387 X-pts ($-62.5\%$), 30,960→11,610 terms**. This is purely the paper's uniform base/tuple/table bound replaced by actual norms and maxima; note $U_{\rm pub}$ is 109.3 bits above $U_{\rm or}$.
- S1 $\to$ S1D individual degree $33$: **387→306 X-pts ($-20.9\%$)**, primes stay 9 (smaller threshold $\ell>40$ lowers primes from 53…89 to 41…73).
- S1D $\to$ S2D centred $\lambda^{*-1}$ norm 3: **306→272 X-pts ($-11.1\%$), 9→8 primes**.
- S2D $\to$ S3D support-only rewrite (no inverse base) + individual degree 27: **272→224 X-pts ($-17.6\%$)**, primes stay 8.
- S3D $\to$ S3e exact term-norm sum: **224→196 X-pts ($-12.5\%$), 8→7 primes**.
- Joint optimisation/ellipsoid on actual bases: **0 bits, 0 primes, 0 X-pts**.

Overall vs published S0: primes $24\to7$ ($-70.8\%$), X-points $1032\to196$ ($-81.0\%$), outer support terms $30{,}960\to5{,}880$ ($-81.0\%$), primitive table entries $5{,}148\to675$, CRT register bound $7{,}237\to1{,}171$ bits. Vs C11-04 baseline S1: primes $9\to7$ ($-22.2\%$), X-points $387\to196$ ($-49.4\%$), outer terms $11{,}610\to5{,}880$ ($-49.4\%$).

### 3.3 Failed candidate and check controls

- **Bound/evaluator mismatch fails.** Using the centred 7-prime list $[41,43,47,53,59,61,67]$ (product $1{,}058{,}967{,}640{,}189$, half $\log_2=38.9458$) with the *un-rewritten* oracle evaluator and $D=33$: product $<2\cdot\max|{\rm coeff}(Z_{\rm oracle})|$ since $\max=4{,}865{,}525{,}206{,}425$ ($\log_2=42.1457$). Signed CRT mismatches the exact oracle polynomial in **12/34** coefficients; the bound check $U_{\rm cent,sum}\ge\|Z_{\rm oracle}\|_1$ also fails. This confirms representative rewrites must be applied consistently to the auxiliary sum.
- **Post-hoc actual height (not an a-priori algorithm input):** knowing $\max|{\rm coeff}(Z_{\rm supp})|=1{,}923{,}630{,}525$ ($\log_2=30.8412$, orthogonal to the bound) would allow 6 primes $[37,41,43,47,53,59]$, 168 X-points. This is circular/unavailable before CRT and is excluded from scheme comparison.
- **Independent CRT checks:** every scheme S0–S3e verified interpolation residues against exact $Z\bmod\ell$ at all $D+1$ coefficients and the extra check point; signed CRT recovered exact $Z$; reconstructed coefficients stayed within the stated bound; reduction mod $(27,\widetilde f)$ gave $(0,9,0)$.
- **Bounds actual check:** $U_{\rm or,sum}$ ($\log_2=45.2022$), $U_{\rm cent,sum}$ (37.0273), $U_{\rm supp,sum}$ (33.8574) all sit above their polynomial's $\|Z\|_1$ (45.0588, 36.8839, 33.7140) and max coefficient (42.1457, 33.9934, 30.8412); the term-sum bound gap is 0.14 bits, far tighter than $30\times$ max-term (4.91 bits) or the uniform bound (113.84 bits).

---

## 4. Cost accounting and stopping rule

### 4.1 Charged items (TOY timing, exact counts)

- **Norm calculation/all metadata:** $L_1$ norms of 4 base polynomials: 0.000048 ms per group in Python loop; per-base norm/exponent metadata is $O(r m)$ integers per node, plus chosen centred representatives and flags for monomial/constant/unit bases. Tiny in toy; in the paper these are short $D_*$-level records per group/node.
- **Domain/optimisation:** 60-point (30 support) pass for exponent/degree maxima: ~0.00027–0.00036 s per 1000 reps; folded exact term-norm sum over 30 outer terms: ~0.00038–0.00043 s per 1000 reps. Total cheap overhead in our run ≈0.00082 s vs S1→S3e auxiliary run-time saving 0.0552 s ($2.15$ s total script including all validations). **However**, naive unfolded 2430-tuple term-norm enumeration took 0.1742 s in one run, *larger* than the 0.0552 s saved; shell factorisation (or a DP/product-formula for the weight sum) is essential, and in the general paper the shell/table sums may not factorise as they do in this toy.
- **Ellipsoidal relaxation:** ~3.2 ms per call in toy (Jacobi eigendecomposition + bisection for 3 boxes); it adds **zero bit reduction** on the actual bases and is dominated on both two-expensive-base controls. Charging it per group/per node would offset savings.
- **Base rewriting:** centred representative and support-only representation require storing/switching 1–2 extra short polynomials per group and updating the evaluator's base list and exponent vector; no long-series rewriting/extra inversions. Failed candidate checking (mismatch test) costs one extra 7-prime/34-point auxiliary run (~0.04–0.07 s toy) and should not be paid in production if invariants are tracked.
- **Revised prime selection/CRT:** prime generation/threshold/product checks are trivial; prime roots/tables/CRT are included in each S-scheme run time. All 9 scheme runs together took 0.615 s including exact validation; production sizes/CRT register bound shrink (Table §3.1).
- **Independent checks:** each scheme's run includes extra check-point evaluations (1 per prime; e.g. S3e 7 check points ×30 =210 terms vs 5880 main terms) plus exact coefficient comparisons; the paper's algorithm already interpolates/verifies at enough points, so the extra check point is a small optional overhead (~1/(D+1)).

### 4.2 Toy exact vs asymptotic

- **TOY exact:** the finite fixture shows individual norm accounting and rewriting reduce CRT height 159→34–39 bits and actual auxiliary evaluations by ~49% over the already-individualised C11-04 run (~81% over the literal published bound). This is an exact finite observation on one reduced fixture; it relies on a particularly bad `[0,M0)` representative `[0,25,26]` for $\lambda^{*-1}$, a norm-1 monomial $\lambda^*=X$, support positivity $E\ge0$, and a tiny enumerable 30-point support. It is **not** representative of generic $s=O(\sqrt n)$-dimensional groups with large non-monomial bases.
- **Asymptotic:** $D_Z$, $\log U_Z$, prime count, and number of X-points are all at most $D_*=2^{O(\sqrt n)}$ factors in Zhang's accounting. Individual maxima/degree can change these factors by constants or $\log$-factors (e.g. replacing $\log(mM_0)$ by actual norm logs, $W$ by actual exponent sums, $D_Z$ by $D_{\max}$), but they enter only through $D_*$-suppressed terms; the leading clock $D_*(Y^{10}+Y^6 n^{d/2})$ and the leading $L$-constant $\sqrt{12}$ are unchanged. Large-height bases may attain maxima simultaneously (as $\lambda_{\rm inv}$ does here with constant exponent), and joint maximisation over $s$ variables with quadratic constraints is nonconvex; ellipsoidal relaxations can be looser than individual maxima. Norm calculation/optimisation/tuple enumeration is extra $D_*$-level work that may cancel hidden-factor gains; in particular brute tuple enumeration can exceed the auxiliary saving (seen already at 2430 tuples in toy timing).
- **Stopping decision:** the **expensive joint-optimisation/ellipsoidal** part is stopped because its actual auxiliary-evaluation reduction is exactly zero on the fixture and it is dominated in the multi-expensive-base controls. The **cheap individual/representative/degree/support** accounting is retained only as a candidate hidden-factor optimisation; it makes no $O(n^{1/3})$, subexhaustive, practical-ECDLP, or leading-constant claim.

---

## 5. Gaps and limits

- One small fixture only (GR(27,3), $\lambda^*=X$, reduced two-level A=2,B=5,h=1,m=4 shell fixture), with the toy-specific shell-sum factorisation $15^2=225$; no full Tate/elliptic-net/§6 shell system, no GR(27,5) instance, no interval/Gaussian cost recalculated for changed prime sizes.
- The degree bounds and exponent maxima were enumerated on the 60-point toy domain; in the paper, deriving rigorous coordinate/exponent bounds and maximising quadratic objectives over $s=O(\sqrt n)$-dimensional constrained sets (or certifying ellipsoidal relaxations) costs extra polynomial/DP work; exact enumeration of $(2C+1)^s$ tuples is not generally affordable even if bounded by $D_*$.
- The ellipsoidal relaxation implemented is the Löwner ellipsoid of each sign-split box with a trust-region solver; it is valid here (verified $\ge$ exact max) but not claimed tight generally. The shell quadratic balls did not enter the objective in this fixture.
- Centred/support rewrites change the integer polynomial $Z$ by multiples of $M_0$ or $\widetilde f$ modulo $M_0$; they preserve reduction in $R$ and late $p^e$-division, but any implementation must keep evaluator, bound, and interpolation-prime selection synchronised (failed-candidate control).
- No Lean/formal verification; the inequalities and local identities are elementary proofs plus exact toy assertions; the rest of Zhang's Theorems 1.2/§8–10 remains unverified here.

---

## 6. Reproducibility

Run from `workspace` (UTF-8 output; on Windows PowerShell pipe through `Out-File -Encoding utf8` or convert UTF-16 after `>`):

```powershell
python -u c11_height_accounting_toy.py > c11_height_accounting_output.txt
```

Recorded saved run (UTF-8-normalised): **356 passed, 0 failed**, deterministic total runtime **2.1467 s** (well under 2 min), peak tracemalloc Python memory **147.831 KiB**. All outputs, prime lists, skipped-root counts, CRT residues/checks, and timings are in `c11_height_accounting_output.txt`.
