# C11-11 — Bounded multi-atom moment reconstruction in order-search balls

**Date:** 16 December 2026  
**Task:** C11-11 in `CODEX_NEXT_IDEAS_11.md` (lines ~921–986).  
**Sources checked:** `C10_BALL_AGGREGATION_OPTION.md`, `C10_BALL_TOPDIGIT_AUDIT.md`, `C10_WEIGHTED_MOMENT_PROTOTYPE.md`, `C10_WEIGHTED_MOMENT_AUDIT.md`, `C11_AFFINE_RESIDUE_MOMENT_OPTION.md`; Zhang official TeX `search.tex`, `nets.tex`, `arithmetic.tex`, `lifting.tex`, `cost.tex`.  
**Deliverables (only files written):** this note, `c11_multiatom_moment_toy.py`, `c11_multiatom_moment_output.txt`. No existing file was modified.

**Bottom line.** The bounded multi-atom algebra is exact: if a ball's aggregate moment sequence is \(M_j=\sum_{i=1}^{T} b_i \xi_i^j\) over a field with distinct \(\xi_i\) and nonzero \(b_i\), then the \(T\times T\) Hankel matrix is invertible with \(\det H_T=(\prod_i b_i)\prod_{i<l}(\xi_l-\xi_i)^2\), the monic annihilator \(P(X)=\prod(X-\xi_i)\) is the unique solution of an explicit \(T\times T\) linear system, the weights are recovered from a Vandermonde system, and Berlekamp–Massey recovers the minimal recurrence from \(2T\) moments. The formula is independent of \(M_0\): cancelling \(M_0=0\) does **not** break reconstruction, but does break the C10-1 weighted-average ratio \(G/F\). Zero weights, \(p\mid m\) multiplicities, coincident residues modulo \(p\), false support sizes, repeated roots, and \(p\)-th-power inseparable factors all have explicit failure/fallback signatures (and were tested).

The delivered toy passes **243/243 tracked assertions** in **0.402 s** (saved run; deterministic stdlib only). It reconstructs all solution integers from genuine rank-one elliptic-net weights on order-search balls with \(t=2,3,4\) multiples of \(r=21\) (curve over \(\mathbb F_{101}\)), a genuine \(M_0=0\) \(t=3\) ball, the C10-1 \(p=1009,r=517\) two-solution ball with multiplicities \(m=(3,1)\), a genuine coincident-residue ball over \(\mathbb F_{13}\) with 8 integer solutions collapsing to 7 field roots, and the \(\mathbb F_{81}\) ball with \(m=3\equiv0\pmod3\).

**Verdict / stopping rule.** Keep the exact algebra and the tested bounded-support subroutine; **stop any general order-search improvement claim**. In the order phase before \(r\) is known, the only cheap lower bound \(r>8aB\) leaves a crude width-derived \(t\)-bound that is astronomically large at high \(k_0\) (and the true \(k_0^*\) ball is already one-solution), while C10-1 weighted average cannot handle \(t\ge2\). Moment reconstruction needs \(2t-1\) weighted moments plus one unweighted \(M_0\) (conservatively up to \(2t\) weighted evaluations), and higher moments \(j\ge2\) are not covered by the affine-amplitude C10-5F prototype; the C11-05 residue-Fourier route pays an auxiliary-prime factor that already fails the finite-improvement stopping rule under the paper's worst-case CRT height. If \(t\) grows proportionally to centers eliminated, repeated full-dimensional calls lose; if \(t\) cannot be bounded cheaply, discovery and fallback costs are unbounded. **No evaluator integration, \(O(n^{1/3})\), practical-ECDLP, or leading-constant claim is made; \(\sqrt{12}\) is unchanged.**

---

## 1. Formal model: ball moments, Hankel/Prony/BM, and reconstruction algorithm

### 1.1 Represented integers, aggregate weights, and moments

Let \(k=\mathbb F_p\) (prime field; extension-field caveats in §1.5). A ball is
\[
\mathcal B(C,B,k_0,J)=\{x\in\mathbb Z^{k_0}:\|x\|^2\le J\},\qquad
\operatorname{val}(x)=\sum_{j=0}^{k_0-1}B^j x_j,\qquad
u(x)=C+\operatorname{val}(x).
\]
Let \(U=\{u(x):x\in\mathcal B\ \text{and }R_{v(u)}=O\}\) be the distinct **represented solution integers**. In rank-one order search \(v(i)=i e_1\), \(R_{v(i)}=[i]P\), so \(U=\{u\in\mathcal R(C,B,k_0,J):r\mid u\}\); in rank-two log search \(v(i)=i e_1-e_2\) and \(U=\{u:\ [u]P=Q\}\).

By the C10-1 scalar-fiber identity (old weight depends only on the represented integer; the \(J_T\) factors compensate on the new net), every digit vector representing \(u\) contributes the same \(\Omega(v(u))\). Define the digit multiplicity
\[
m(t,J)=\#\{x\in\mathcal B(0,B,k_0,J):\operatorname{val}(x)=t\},
\qquad a(u)=m(u-C,J)\,\Omega(v(u))\in k.
\]
The exact weighted moment sum over the ball is therefore
\[
M_j^{\rm ball}=\sum_{x\in\mathcal B}(C+\operatorname{val}(x))^j\Omega(v(C+\operatorname{val}(x)))
=\sum_{u\in U}a(u)\,u^j,\qquad j\ge0.
\tag{1}
\]
Weights in \(k\) and integers \(u\) are reduced modulo \(p\). By the support criterion for the odd chain, \(\Omega(v(u))\ne0\) for every \(u\in U\); hence in a prime field
\[
a(u)\ne0\iff p\nmid m(u-C,J).
\tag{2}
\]
If \(p\mid m(u-C,J)\), the solution integer exists but its aggregate weight is zero: it is **invisible to all moments**.

Now collapse coincident residues modulo \(p\): for \(\xi\in\mathbb F_p\) set
\[
b_\xi=\sum_{\substack{u\in U\\u\equiv\xi\pmod p}}a(u),\qquad
\mathcal S=\{\xi:b_\xi\ne0\},\qquad T=|\mathcal S|.
\]
Then
\[
M_j=\sum_{i=1}^{T}b_i\,\xi_i^j\qquad(j\ge0),
\tag{3}
\]
where \(\xi_1,\dots,\xi_T\in\mathbb F_p\) are distinct and \(b_i\in k^\times\). Equation (3) is the exact object seen by field reconstruction. Note \(T\le\min(|U|,p)\); in extension fields \(k=\mathbb F_{p^m}\), integer scalars \(u\) embed as elements of the prime subfield \(\mathbb F_p\subset k\) (only \(u\bmod p\)), which is a fundamental lifting limitation.

### 1.2 Hankel/Prony theorem and exact linear system

Let a field \(K\) (here \(K=\mathbb F_p\) or a reconstruction field containing the residue field) and a sequence (3) with distinct \(\xi_i\in K\), nonzero \(b_i\in K\), and \(T\ge1\). Define
\[
P(X)=\prod_{i=1}^T(X-\xi_i)=X^T+\sum_{k=0}^{T-1}c_kX^k,\qquad
H_T=(M_{i+j})_{0\le i,j<T},
\tag{4}
\]
\[
V_T=(\xi_i^j)_{\substack{0\le j<T\\1\le i\le T}},\qquad
v_b=(b_1,\dots,b_T)^{\mathsf T},\qquad
m_{<T}=(M_0,\dots,M_{T-1})^{\mathsf T}.
\]

**Theorem (exact recovery).**
1. \(H_T=V_T\operatorname{diag}(b_1,\dots,b_T)V_T^{\mathsf T}\), and
   \[
   \det H_T=\Bigl(\prod_{i=1}^T b_i\Bigr)\prod_{1\le i<l\le T}(\xi_l-\xi_i)^2\ne0.
   \tag{5}
   \]
   Thus \(H_T\) is invertible regardless of \(M_0=0\) and regardless of whether some \(\xi_i=0\).
2. \(P(\xi_i)=0\) gives, for every \(j\ge0\),
   \[
   M_{j+T}+\sum_{k=0}^{T-1}c_k M_{j+k}=\sum_{i=1}^T b_i\xi_i^j P(\xi_i)=0.
   \tag{6}
   \]
   For \(j=0,\dots,T-1\) this is the square linear system
   \[
   H_T\begin{pmatrix}c_0\\ \vdots\\ c_{T-1}\end{pmatrix}
   =-\begin{pmatrix}M_T\\ \vdots\\ M_{2T-1}\end{pmatrix}.
   \tag{7}
   \]
   Since \(\det H_T\ne0\), (7) has the unique solution \(c\), yielding the monic \(P\).
3. The weights solve the Vandermonde system
   \[
   V_T\,v_b=m_{<T};
   \tag{8}
   \]
   \(V_T\) is invertible by distinctness of the \(\xi_i\), so the weights are unique. Under (3) every \(b_i\ne0\), and the model reproduces all moments (not just the first \(T\)) by (6) and induction.

**Generating-function / Prony form.** With \(F(z)=\sum_{j\ge0}M_jz^j=\sum_i b_i/(1-\xi_i z)=Q(z)/D(z)\),
\[
D(z)=\prod_{i=1}^T(1-\xi_i z)=z^TP(1/z)=1+c_{T-1}z+\cdots+c_0z^T.
\tag{9}
\]
The \([T-1/T]\) Padé system in \(z\) is equivalent to (7) **when all \(\xi_i\ne0\)**. If some \(\xi_i=0\), the factor \((1-0\cdot z)=1\) makes \(\deg D<T\), even though the sequence has an impulse \(b_i\) at \(j=0\) and linear-complexity span \(T\). In that case the \(X\)-form (7) and the Hankel determinant formula (5) are still valid; the \(z\)-Padé route with fixed degree \(T\) is not. This is a concrete "leading/constant coefficient vanishes" case: \(P\) stays monic, but \(c_0=0\).

### 1.3 Berlekamp–Massey (BM) and vanishing coefficients

Run BM on \(M_0,\dots,M_{N-1}\) over \(K\). It returns a span \(L\) and connection polynomial
\[
C(z)=1+C_1z+\cdots+C_Lz^L,\qquad
M_n+\sum_{i=1}^L C_iM_{n-i}=0\quad(L\le n<N).
\tag{10}
\]
For a true sequence (3) with \(N\ge2T\), BM returns \(L=T\) (except \(T=0\); see below) and
\[
P(X)=X^L+C_1X^{L-1}+\cdots+C_L,
\tag{11}
\]
i.e. \(P\) is the coefficient reversal of \(C\). Two implementation points matter:

- **Do not trim a trailing zero \(C_L\).** If a root \(\xi_i=0\), then \(c_0=C_T=0\), but the recurrence span is still \(L=T\). Standard BM implementations that return only the formal degree of \(C(z)\) can lose the zero-root atom. The toy's `berlekamp_massey` stores \(L\) and pads \(C\) to length \(L+1\) (tested on \(P=X(X-2)\): \(L=2,C=[1,-2,0]\)).
- **Do not divide by \(M_0\) or by roots.** Neither (7), (8), nor BM inverts \(M_0\) or any \(\xi_i\); \(0^0=1\) is used in \(V_T\).

BM is the practical minimal-degree fallback when \(t_{\rm guess}\) is larger than the visible support: a singular \(t\times t\) Hankel system is replaced by \(L<t\). With exactly \(2t\) moments, however, BM cannot certify that a prefix does not come from a larger support (see §1.4, false support size).

For a zero sequence \(M_j=0\) all \(j\), BM returns \(L=0,C=[1]\), \(P=1\), no roots, no weights. This is the same signature for:
- a ball with no solution integers; and
- a ball whose solution atoms all have aggregate weight \(0\) (e.g. \(p\mid m_i\)), or merged weights cancelling to zero.
Consequently **all-zero moments cannot certify absence of solutions** unless \(p\nmid m\) for all solutions (large characteristic) or an exact sphere/prefix fallback is used.

### 1.4 Degeneracies: exact handling and algorithms

**(a) Cancelling zeroth moment \(M_0=0\).**  
For \(T\ge2\), \(\sum_i b_i=0\) is compatible with all \(b_i\ne0\) and distinct \(\xi_i\); (5) shows \(H_T\) is still invertible. Example over \(\mathbb F_{101}\): \(\xi=\pm1,b=(1,-1)\) gives \(M=[0,2,0,2]\), \(H_2=[[0,2],[2,0]]\), \(\det H_2=-4\ne0\), \(P=X^2-1\). A genuine ball example is F_M0 below (\(M=[0,43,82,27,9,23]\), \(\det H_3=34\)). Only for \(T=1\) does \(M_0=0\) force \(b_1=0\) (invisible atom). Naive Prony/C10-1 formulas dividing by \(M_0\) fail; Hankel, BM, and Vandermonde do not.

**(b) Coincident residues modulo \(p\).**  
Distinct integers \(u_i\ne u_k\) with \(u_i\equiv u_k\equiv\xi\pmod p\) contribute \(a_i\xi^j+a_k\xi^j=(a_i+a_k)\xi^j\): they merge into **one simple root** with weight \(b_\xi=a_i+a_k\) (or vanish if \(a_i+a_k=0\)). The minimal polynomial over the field has degree \(T_{\rm field}\le |U|\), simple roots, and does **not** contain a repeated root for a coincidence. If the lifting interval \([C-R_J,C+R_J]\) has width \(W<p\), distinct integers cannot share a residue, so lifting is injective. If \(W\ge p\), each root \(\xi\) can lift to up to \(\lceil W/p\rceil\) integers congruent to \(\xi\bmod p\); every candidate must pass ball-membership and point verification. Thus the field reconstruction recovers residue classes, and lifting+verification recovers **more integer solutions than the field degree** (tested: 8 integers from 7 field roots in F13).

**(c) Zero weights and multiplicity divisible by \(p\).**  
\(a(u)=m(u-C,J)\Omega(v(u))\); since \(\Omega(v(u))\ne0\) on every solution integer, \(a(u)=0\iff p\mid m(u-C,J)\) in a prime field. Removing a zero-weight atom leaves a sequence of smaller minimal span \(L<T\); a fixed-\(T\) Hankel matrix has rank at most \(L<T\) (singular), and BM recovers only the visible atoms. A nonminimal annihilator \(P\) containing an extraneous root yields a zero coefficient in the Vandermonde solve (tested: weights \([3,0]\) for \(P=(X-2)(X-5)\) against single atom \((2,3)\); zero coefficient detected and root dropped). If all atoms have zero weight, all moments vanish and the ball is indistinguishable from an empty ball: fallback is mandatory. Tested on the genuine \(\mathbb F_{81}\) ball with \(p=3,m=3,\Omega(91)=46\): \(3\cdot46=0\), sphere sum \(=46\ne0\).

**(d) False assumed support size.**
- *\(t_{\rm guess}<T\):* \(H_{t_{\rm guess}}\) can be singular or invertible. If invertible, (7) yields a unique degree-\(t_{\rm guess}\) recurrence valid for \(j=0,\dots,t_{\rm guess}-1\), and the reconstructed \(t_{\rm guess}\)-atom model automatically matches **all** \(2t_{\rm guess}\) supplied moments by induction (recurrence order \(t_{\rm guess}\) plus \(t_{\rm guess}\) initial moments determine all subsequent terms). Hence no residual test using only \(M_0,\dots,M_{2t_{\rm guess}-1}\) can detect that \(T>t_{\rm guess}\). Roots may be non-split, fail integral lifting, or fail membership/point verification (observed in F2 guess 1, F3 guesses 1–2, F4 guesses 2–3), but logically a spurious model could include some valid solution integers while missing others; point verification alone does not certify completeness. **Guaranteed handling requires either a certified geometric upper bound \(t_{\rm bound}\ge T\) or at least one extra confirmation moment \(M_{2t_{\rm guess}}\)** (and even then only one-step residual; a formal certified bound is safer), plus escalation/fallback.
- *\(t_{\rm guess}>T\):* \(\operatorname{rank}H_{t_{\rm guess}}\le T<t_{\rm guess}\), so \(H_{t_{\rm guess}}\) is singular; BM on \(2t_{\rm guess}\ge2T\) moments returns \(L=T\), the exact \(P\), and all weights nonzero. This is a clean success with \(L<t_{\rm guess}\) (tested for F2/F3/F4/F1009/F13).
- *Corrupt/non-model prefix:* BM span can exceed \(t_{\rm guess}\); e.g. \([0,0,0,1]\) with \(t_{\rm guess}=2\) gives \(L=4>2\), rejected. BM can also return a non-squarefree pseudo-recurrence for such data; all candidate models must pass squarefree and fit checks.

**(e) Repeated roots, confluent weights, and \(p\)-th powers.**  
A sum of distinct exponentials with nonzero weights has a squarefree minimal polynomial. If a candidate \(P\) has \(\gcd(P,P')\ne1\), the data are not of the pure distinct-atom form or the polynomial is nonminimal/overfit; reject or fall back. Tested: confluent sequence \(M_j=(1+2j)3^j\bmod101\) yields BM \(L=2\), \(P=(X-3)^2\), \(\deg\gcd(P,P')=1\). If \(P'=0\), \(P\) is a polynomial in \(X^p\), so every root multiplicity is divisible by \(p\); e.g. over \(\mathbb F_3\), \((X-1)^3=X^3-1\) has derivative 0, \(\gcd=P\), and root multiplicity 3. \(\gcd(P,P')\) detects this (degree \(\ge p\) alone does not: \(X^p-X\) is squarefree). In characteristic \(p\), Newton-identity routes that divide by \(k\) fail at \(k=p\); Hankel/BM avoid any such division.

**(f) Vanishing coefficients, roots at zero, private leading coefficients.**  
\(P\) is monic by construction, so its leading coefficient never vanishes. The constant coefficient \(c_0=\prod(-\xi_i)\) vanishes iff some \(\xi_i=0\); handled by keeping the BM span and \(0^0=1\) (tested \(P=X(X-2)\), \(c_0=0\), \(C_L=0\), \(H_2\) det \(=4\)). The Vandermonde matrix remains invertible for distinct nodes including 0. If the Hankel solve is singular, inspect rank and use BM rather than dividing by zero; if the weight Vandermonde is singular (repeated root), reject/reduce. The generating denominator loses degree when a root is 0; do not force a degree-\(T\) \(z\)-Padé system in that case.

### 1.5 Reconstruction algorithm (exact)

**Input:** ball parameters \((B,k_0,C,J)\), a moment evaluator, a verification oracle (`represented(n)`: \(m(n-C,J)>0\); `point_ok(n)`: \([n]P=O\) or \([n]P=Q\)), and either a certified upper bound \(t_{\rm bound}\ge T\) or a discovery budget.

1. **Moment acquisition.** Obtain \(M_0,\dots,M_{2t-1}\) for the current support guess \(t\) (or \(M_0\) first; see discovery in §3). \(M_0\) is the unweighted ball sum; \(M_j\) for \(j\ge1\) is a weighted moment call.
2. **Hankel solve (fixed-\(t\) fast path).** Form \(H_t\), solve (7) if \(\det H_t\ne0\); else record singular and go to BM.
3. **BM minimal model.** Run BM on the available moments; check recurrence residuals on all supplied terms. If \(L>t\), the guess is too small/corrupt: reject or escalate. If \(L=0\): zero sequence; return "no visible atoms" and invoke fallback if \(p\mid m\) is possible. Otherwise set \(P(X)=X^L+C_1X^{L-1}+\cdots+C_L\), preserving trailing zeros.
4. **Squarefree and root extraction.** Check \(\gcd(P,P')=1\); compute/factor roots of \(P\) in the reconstruction field; require \(L\) distinct roots with no unsplit remainder. For integer lifting over a prime field all roots are in \(\mathbb F_p\); in an extension field \(k=\mathbb F_{p^m}\), keep only roots lying in the prime subfield \(\mathbb F_p\subset k\) (integer scalars embed there); a root outside \(\mathbb F_p\) means the model is not an integer-scalar atom model, so reject/fallback. (Real implementation: factor over \(\mathbb F_p\) with \(\gcd(P,X^p-X)\) and equal-degree/Cantor–Zassenhaus factorization; the toy brute-scans \(0,\dots,p-1\) because \(p\le1009\).)
5. **Weight recovery.** Solve \(V_T b=m_{<T}\); verify all \(b_i\ne0\), drop/reject any zero-weight root, and verify all supplied moments \(M_j=\sum_i b_i\xi_i^j\).
6. **Lifting residues to bounded integers.** Use interval \(I=[C-R_J,C+R_J]\), \(R_J=\lfloor\sqrt{J\sum_{j<k_0}B^{2j}}\rfloor\) (Cauchy–Schwarz; sharper digit bounds are possible). For each root \(\xi\), enumerate \(n\in I\) with \(n\equiv\xi\pmod p\); count is at most \(\lceil |I|/p\rceil\). If \(|I|<p\), each root has at most one candidate.
7. **Final verification.** For every candidate \(n\), require (i) \(m(n-C,J)>0\) (ball membership; the representability gap means nonrepresented integers must be rejected even if they satisfy the point equation) and (ii) the point equation ([n]P=O / [n]P=Q) and \(n>0\) for order witnesses. Return all verified integers (and least positive for order); if none verify, treat the guess as failed.
8. **Completeness/confirmation.** If \(t\) is only a guess, require confirmation: evaluate \(M_{2t}\) (one extra weighted call) and check the model predicts it; mismatch rejects the guess. A certified upper bound \(t_{\rm bound}\ge T\) avoids the confirmation call. If confirmation/verification fails, escalate guess or fallback.
9. **Fallback.** On zero moments with possible \(p\mid m\), repeated/inseparable roots, non-split factors, roots outside \(\mathbb F_p\), unresolvable confirmation, or excessive candidate/lift cost, fall back to exact-sphere scan or C10-1 prefix-ball extraction (valid on isolated balls, and for order search via least-witness path). Do not use \(F=0\) as a nonmembership certificate in small characteristic or high-\(k_0\) order balls.

### 1.6 Exact algebra/toy versus actual evaluator

Everything in §1 is exact finite-field algebra and exact finite-sum verification. The toy script implements actual rank-one elliptic nets \(W_v\) and \(\Omega(v)\) and exact integer/digit sums; it **does not** implement Zhang's Sections 5–8 theta/Gaussian evaluator, Fourier/CRT lifting, or the paper's bit-complexity schedule. Cost statements in §3 that refer to \(T_{\rm ball},T_{\rm mom}\) are conditional/structural, not measured end-to-end evaluator timings.

---

## 2. Finite exact toy diagnostics (`c11_multiatom_moment_toy.py` / `_output.txt`)

All numbers below are reproduced deterministically in `c11_multiatom_moment_output.txt`. Saved runtime **0.402 s** (reruns ~0.40–0.60 s); **243 tracked assertions, 243 run, 243 pass, 0 fail**. The script uses only the Python standard library and no randomness.

### 2.1 Fixtures with genuine \(\Omega\) weights

**Net validation.** Example 3.3 (`E:y²=x³+x+1/F13`, \(P=(4,2)\), \(r=9\), chain \([0,1,4,9]\)) reproduces \(\Omega(0)=10,\Omega(9)=4,\Omega(18)=12\), \(\Omega(1..8)=0\), and term values \((12,9,5)\) at \(i=1\) summing to 0.

**Main curve \(p=101\):** \(E:y^2=x^3+x+1\), \(P=(0,1)\) verified order \(r=21\), chain \([0,1,4,21]\) (odd differences \([1,3,17]\)), \(p\nmid M\). Sampled non-solutions have \(\Omega=0\); sampled multiples have nonzero weights. All moments are computed **directly by enumerating every digit vector in the ball** and summing \((C+\operatorname{val}(x))^j\Omega(v(C+\operatorname{val}(x)))\), then checked equal to the explicit atom sum \(\sum a_i u_i^j\).

| Fixture | curve / net | ball \((B,k,J,C)\) | \|ball\| | distinct solution integers \(u_i\) with \((m_i,\Omega(u_i),a_i)\) | moment vector \(M\) |
|---|---|---|---:|---|---|
| F1 singleton | F101, r=21 | (5,3,1,125) | 7 | \(126:(1,8,8)\) | \([8,99]\) |
| F2 t=2 | F101, r=21 | (5,3,2,125) | 19 | \(105:(1,5,5),\ 126:(1,8,8)\) | \([13,18,30,80]\) |
| F3 t=3 | F101, r=21 | (5,3,6,125) | 81 | \(105:(1,5,5),\ 126:(1,8,8),\ 147:(1,56,56)\) | \([69,69,53,27,13,17]\) |
| F4 t=4 | F101, r=21 | (5,3,6,250) | 81 | \(231:(1,25,25),\ 252:(1,27,27),\ 273:(1,19,19),\ 294:(1,44,44)\) | \([14,99,8,94,13,60,3,10]\) |
| F_M0 t=3 | F101, r=21 | (5,3,5,4250) | 57 | \(4200:(1,42,42),\ 4221:(1,54,54),\ 4305:(1,5,5)\) | \([0,43,82,27,9,23]\) |
| F1009 C10-1 | F1009, r=517 | (5,4,16,625) | 1281 | \(517:(3,396,179),\ 1034:(1,935,935)\) | \([105,892,133,181]\) |
| F13 coincident | Example 3.3 F13, r=9 | (5,4,3,375) | 65 | 8 integers: \(225,270,351,369,396,405,495,504\); \(\Omega=[4,10,10,12,12,10,4,12]\); all \(m=1\) | 16 terms, direct = atom sum |
| F81 p=3 | F81, r=91 | (5,2,29,86) | 97 | single \(u=91\) with \(m=3,\Omega=46,3\cdot46=0\) | all \(M_j=0\) in F81 |

Checks performed on every fixture: exact solution list, nonzero weights, pairwise distinct weights for multi-atom fixtures F2/F3/F4/F_M0/F1009 (F_M0 weights 42,54,5 sum to 0 mod 101; F1009 aggregate weights 179 and 935 distinct; F13 has merged coincident weight \(10+12=22\equiv9\pmod{13}\)); ball vector count equals independent DP count; nonzero-vector count equals sum of multiplicities; direct moments equal atom moments.

### 2.2 Reconstruction results on genuine balls

All balls use the crude Cauchy interval \(I=[C-\lfloor\sqrt{J\sum B^{2j}}\rfloor,C+\lfloor\sqrt{J\sum B^{2j}}\rfloor]\).

| Fixture | \(T_{\rm int}/T_{\rm field}\) | \(\det H_{T_{\rm int}}\) | BM \(L,P\) (ascending) | recovered roots; weights | lift interval, candidates / verified |
|---|---|---|---:|---|---|
| F2 | 2/2 | 66 | L=2, \(P=[100,72,1]\) | roots [4,25]; weights [5,8] | [89,161] width73<p101; 2/2 -> [105,126] |
| F3 | 3/3 | 7 | L=3, \(P=[46,20,26,1]\) | roots [4,25,46]; weights [5,8,56] | [63,187] width125; 3/3 -> [105,126,147] |
| F4 | 4/4 | 71 | L=4, \(P=[24,72,53,61,1]\) | roots [29,50,71,92]; weights [25,27,19,44] | [188,312] width125; 5/4 -> [231,252,273,294] |
| F_M0 | 3/3 | 34 (\(M_0=0\)) | L=3, \(P=[85,44,0,1]\) | roots [59,63,80]; weights [42,5,54] | [4193,4307] width115; 5/3 -> [4200,4221,4305] |
| F1009 | 2/2 | 276 | L=2, \(P=[817,467,1]\) | roots [25,517]; weights [935,179] | [115,1135] width1021; 2/2 -> [517,1034] |
| F13 | 8/7 | 0 (singular); \(H_7\) det 12 | L=7, \(P=[0,8,10,3,4,2,11,1]\) | roots [0,1,2,4,5,6,10]; weights [10,4,10,4,12,12,9] | [155,595] width441>p13; 238/8 -> all 8 integers |

F13 details: integers 270 and 504 are both \(10\bmod13\); the root \(10\) has merged weight \(9\); lifting root 10 produces **34 candidates**, of which exactly two (270 and 504) verify. Across all 7 roots, 238 candidates are tested and 8 integers verify. All lifted candidates are checked for ball membership and point equation \([n]P=O\) (and \(n\bmod r=0\)).

### 2.3 C10-1 weighted average versus multi-atom

\(F=M_0\), \(G=M_1\), ratio \(G/F\) when \(F\ne0\):
- F2: \(G/F=48\notin\{4,25\}\); F3: \(1\notin\{4,25,46\}\); F4: \(72\notin\{29,50,71,92\}\); F1009: \(316\notin\{25,517\}\) (matches C10-1).
- F_M0: \(F=0\), so \(G/F\) is undefined; C10-1 moment extraction fails while Hankel/BM succeeds.
- F13: \(G/F=6\), which **is** the residue of solution integer 396! Even when the weighted average accidentally equals a valid solution residue, C10-1 returns one scalar and says nothing about the other 7 integers/7 roots; lifting residue 6 still needs membership/point checks and cannot recover the full solution set.

### 2.4 False support sizes, discovery, fail/fallback controls

**False \(t\) on genuine fixtures.**
- F2 true t=2: guess 1 has \(\det H_1=13\ne0\), spurious degree-1 root, lifted candidates fail membership/point (`verified=[]`), reject/escalate; guess 3 has \(\det H_3=0\), BM \(L=2\), accepted with verified [105,126].
- F3 true t=3: guess 1 (det 69) and guess 2 (det 7) fail at lifting/verification; guess 4 has det 0, BM \(L=3\), verified [105,126,147].
- F4 true t=4: guess 2 (det 7) and guess 3 (det 26) fail as non-split/wrong root count; guess 5 has det 0, BM \(L=4\), verified all four.
- F13 integer t=8: guess 8 has \(\det H_8=0\), BM \(L=7\), lifting verifies all 8 integers.

**Synthetic algebra controls (over F101 unless stated).**
- Generic t=1..5 distinct nonzero weights: \(\det H_T=(\prod b_i)\prod(\xi_l-\xi_i)^2\), Hankel/BM recover exact \(P\), weights, fit.
- \(M_0=0\): \(\xi=\pm1,b=(1,-1)\), \(M=[0,2,0,2]\), \(\det H_2=-4\), BM recovers \(X^2-1\).
- Root 0: \(\xi=(0,2),b=(1,1)\), \(H_2\) det 4, \(P=[0,-2,1]\), BM \(L=2,C=[1,-2,0]\), weights [1,1] (uses \(0^0=1\)).
- Zero weight/extraneous root: single atom \((2,3)\), guess 2 gives \(H_2\) det 0, BM \(L=1\); artificial \(P=(X-2)(X-5)\) gives Vandermonde weights \([3,0]\).
- Repeated/confluent: \(M_j=(1+2j)3^j\) gives BM \(L=2,P=(X-3)^2\), gcd degree 1 -> reject; over F3, \((X-1)^3=X^3-1\) has derivative 0, gcd degree 3, multiplicity 3 divisible by \(p\) -> reject.
- False/corrupt synthetic: true t=2 guess1 gives spurious root 48 and confirmation \(M_2\) mismatch; guesses 3/4 give det0 and BM L2; \(M_0=0\) t=1 on two moments gives \(H_1=0\), BM \(L=2>1\); moments \([0,0,0,1]\) with t=2 give \(H_2\) singular, BM \(L=4>2\) -> reject/fallback.

**Discovery ledger (toy evaluator-call counts; 1 unweighted M0 + weighted M1...).**

| Fixture (true T) | certified t: calls | linear guesses 1..: attempts, calls | doubling guesses: attempts, calls |
|---|---:|---|---|
| F2 (2) | 4 (1 unw + 3 w) | g1 fail (lift), g2 accept; 5 (1+4) | 1,2: g1 fail, g2 accept; 5 |
| F3 (3) | 6 (1+5) | g1 fail, g2 fail, g3 accept; 7 (1+6) | 1,2,4: g1 fail, g2 fail, g4 accept L3; 9 (1+8) |
| F4 (4) | 8 (1+7) | g1 fail, g2 non-split, g3 non-split, g4 accept; 9 (1+8) | 1,2,4: g1 fail, g2 non-split, g4 accept; 9 |
| F1009 (2) | 4 (1+3) | g1 fail, g2 accept; 5 (1+4) | 1,2: g1 fail, g2 accept; 5 |

Linear discovery adds one confirmation call \(M_{2T}\) over the certified-bound cost; doubling pays up to 4T-scale moments (F3: 9 vs 6, +50%). Unsuccessful attempts also pay reconstruction/lifting/verification; their candidate rejections are recorded.

**Empty/invisible/fallback controls.**
- Empty/no-solution p101 ball \(C=125,k=3,J=0\): \(|{\rm ball}|=1\), all moments 0, BM \(L=0\), no roots.
- Corrupt \([0,0,0,1]\): BM \(L=4>t=2\), reject.
- Representability gap: \(u=105\) is a genuine multiple of 21 (\([105]P=O\)) but for \(C=125,k=3,J=1\) it has no digit representation (`represented=False`), so the membership check rejects it; \(u=126\) is represented and verified. Conversely \(u=125\) is represented but \([125]P\ne O\) and not a multiple of 21, so the point check rejects it.
- F81 \(p\mid m\): ball sum \(=3\Omega(91)=0\), all moments vanish in \(\mathbb F_{81}\), sphere \(J=1\) sum \(=46\ne0\); moments alone cannot distinguish from empty, so fallback to exact sphere/prefix is required (and works).

---

## 3. Cost accounting

### 3.1 Toy comparison: multi-atom vs weighted average vs singleton subdivision

Definitions used in the table: **multi calls** \(=2T_{\rm field}\) total evaluator calls (one unweighted \(M_0\) plus \(2T_{\rm field}-1\) weighted moments; conservatively charge up to \(2t\) weighted calls if the evaluator treats each moment as a weighted call). **prefix bound** \(=k_0(2\lfloor\sqrt J\rfloor+1)\) is the C10-1 per-level candidate upper bound for one prefix-ball extraction path; **\(J+1\) sphere scan** is the worst-case sphere scan for this same ball \(J\) (C10-1 uses \(J_*+1\) at the paper's \(J_*\)); **oracle isolated** \(=2T_{\rm int}\) calls is the lower bound if a free partition into \(T_{\rm int}\) single-solution balls is supplied and each isolated ball needs one unweighted detection plus one scalar-moment call; **avg calls** \(=2\) for \(M_0,M_1\) (valid only for a single atom; for \(t\ge2\) fails or is undefined).

| Fixture | \(T_{\rm int}/T_{\rm field}\) | \(\|\)ball\(\|\) (singleton spheres) | multi calls | prefix bound | \(J+1\) sphere scan | oracle isolated \(2T\) | avg calls |
|---|---:|---:|---:|---:|---:|---:|---:|
| F2 | 2/2 | 19 | 4 | 9 | 3 | 4 | 2 |
| F3 | 3/3 | 81 | 6 | 15 | 7 | 6 | 2 |
| F4 | 4/4 | 81 | 8 | 15 | 7 | 8 | 2 |
| F_M0 | 3/3 | 57 | 6 | 15 | 6 | 6 | 2 |
| F1009 | 2/2 | 1281 | 4 | 36 | 17 | 4 | 2 |
| F13 | 8/7 | 65 | 14 | 12 | 4 | 16 | 2 |

Observations:
- Multi-atom has **no call-count advantage over a free oracle singleton-ball partition** (both \(2T\) total calls; both need weighted scalar extraction or prefix if scalar moment only). Its advantage is that it needs no advance partition and handles coincident residues via lifting (F13: 14 calls recover 8 integers from 7 roots; oracle next to interval width misses multiplicity).
- Against a single prefix path, multi-atom uses fewer calls in these small toys (4–14 vs 9–36), but prefix extraction only needs **one** witness for order search, while multi-atom recovers all atoms; at deployed sizes the prefix budget is \(O(k_0\sqrt{J_*})\), whereas moment cost grows with \(t\) and evaluator-amplitude gap.
- Lifting candidates scale as \(\approx T_{\rm field}\lceil |I|/p\rceil\) before verification: F2 2, F3 3, F4 5, F_M0 5, F1009 2, F13 **238** candidates for 7 roots (only 8 verify). When \(W\gg p\), candidate generation/verification dominates; when \(W<p\), each root has at most one candidate (F2), but the crude Cauchy interval still exceeded \(p\) on F3/F4/F_M0/F1009.

### 3.2 Evaluator assumptions for real moment calls

Let \(T_{\rm ball}\) be one unweighted ball query and \(T_{\rm mom}\) one weighted moment query; \(c_{\rm mom}=T_{\rm mom}/T_{\rm ball}\). The exact toy moments are finite sums, not evaluator timings. Two existing evaluator assumptions matter:

1. **C10-5F continuous augmented recurrence (conditional, affine amplitude only).** `C10_WEIGHTED_MOMENT_PROTOTYPE.md` derives and verifies an augmented scalar row \(J_j(F)=\int r(x)p_F^j/j!\,dx\) for a **linear** weight \(r(x)\), with per-face row count \(2K_l+3\) vs \(K_l+1\), exact ratio \(2+1/(N+1+2s'/3)\), structural cost estimate \(c_A\approx2\)–\(2.5\), no new frequency or lattice, denominator \(U'=\operatorname{lcm}(1,\dots,2N+2)\) (ratio \(\le2\)), \(+n\) bits for affine weight. Its audit says the error bound after Poisson is not fully proved and arithmetic is estimated, not measured. It covers \(M_0\) (unweighted) and \(M_1=(C+\operatorname{val}(x))\) only if the scalar amplitude is affine in the summation variables (C11-05 assumes this representation). For \(j\ge2\), \((C+\operatorname{val}(x))^j\) is a degree-\(j\) polynomial amplitude, **not** handled by the affine prototype; extending C10-5F requires higher-order/generalized rows or derivatives (cost growing with \(j\)), not proved or implemented. Optimistically charging an extended evaluator at \(c_{\rm mom}\approx2\)–\(2.5\) per moment, the ball cost is
   \[
   T_{\rm mom\text{-}ball}\approx T_{\rm ball}\bigl[1+(2t-1)c_{\rm mom}\bigr]
   \quad\text{(up to }2t\,c_{\rm mom}T_{\rm ball}\text{ if all moments are charged weighted),}
   \tag{12}
   \]
   plus reconstruction, root extraction, lifting, and point verification. This is **conditional** and overstates what C10-5F currently supports.
2. **C11-05 affine-residue Fourier tables (exact for general integer amplitude, finite factor problem).** Any integer amplitude \(L(z)^j\) can be expanded modulo an auxiliary prime \(\ell\) into at most \(\ell\) ordinary count sums with an added linear phase, with the same quadratic constraints/periods; coefficients grow with \(|L|^j\le A_L^j\), adding \(\sim j\log A_L\) bits. However each auxiliary prime adds an \(\ell\)-phase factor (or \(\ell-1\) new ordinary calls) and the C11-05 audit found the paper's own worst-case height at 256-bit parameters, \(\log_2(2U_Z)\ge1.396\times10^{13}\) bits, forces an auxiliary prime \(>3.17\times10^{11}\) (and typically \(\sim10^{13}\)), exceeding the prefix budget \(4.323\times10^6\) by \(>7.3\times10^4\) and the full radius scan \(J_*+1\approx1.825\times10^{10}\) by \(>17\times\). Thus C11-05 already triggers the finite-improvement stopping rule for one affine moment; \(2t\) moments only multiply the problem. Asymptotically \(\ell\le O(D_*)\) is absorbed in the paper's \(D_*\) prefactor, but no finite win is claimed.

**Reconstruction/root/lifting/verification cost (non-evaluator).**
- Polynomial linear algebra and reconstruction: \(O(t^3)\) field ops for the Hankel solve / BM \(O(t^2)\); negligible versus full-dimensional calls for small \(t\).
- Root extraction: factor degree-\(L\) polynomial over \(\mathbb F_p\) (or prime subfield of \(k\)) using gcd with \(X^p-X\) and equal-degree factorization; polynomial in \(\log p\) and \(L\) (roughly \(\tilde O(L^2\log p)\) field ops). The toy's \(O(pL)\) scan is only a small-field convenience. Factor over \(\mathbb F_p\) avoids scanning \(p\sim2^{256}\).
- Lifting: at most \(L\lceil W/p\rceil\) candidates for interval width \(W\); if \(W<p\), one per root. Each candidate needs up to \(O(\log n)\) field ops for the point equation plus membership/digit check; \(W\gg p\) causes candidate blow-up (toy F13: 238 candidates vs 8 verified).
- Final verification cannot be skipped even when every root lifts uniquely: it must check ball membership (representability gap) **and** the point equation.

### 3.3 Discovery, unsuccessful systems, and fallback searches

Let \(T_{\rm field}=T\) and assume a certified bound \(t_{\rm bound}\ge T\) is available cheaply. Then the moment cost is \(2T\) evaluator calls total (one unweighted \(M_0\), \(2T-1\) weighted \(M_1,\dots,M_{2T-1}\); conservatively up to \(2T\) weighted evaluations), plus one Hankel/BM reconstruction, root factorization, lifting of \(L\le T\) roots, and candidate verification. No confirmation call is needed beyond the certified bound.

Without a certified bound:
- **Linear guesses \(t=1,2,\dots,T\)** with moment reuse evaluate at most \(M_0,\dots,M_{2T-1}\) (same \(2T\) moments if every guess requested in order) plus one confirmation \(M_{2T}\) at the accepted guess; overhead is unsuccessful reconstructions/liftings and their candidate verification. Toy: certified \(4,6,8,4\) calls vs linear \(5,7,9,5\).
- **Doubling guesses \(1,2,4,\dots\)** request up to \(2\lceil T\rceil_{2}\) moments where \(\lceil T\rceil_2\) is the next power of two, i.e. between \(2T\) and \(<4T\), plus confirmation; toy F3 (\(T=3\)) costs 9 calls vs 6 certified (+50%); failed guesses' systems are charged.
- **Zero/unidentifiable moments** cannot be resolved by more guesses: if weights vanish or \(p\mid m\), every guess may return zero/failed; fallback must be triggered after the cost cap.
- **Fallback searches.** Prefix-ball extraction costs at most \(k_0(2\sqrt{J_*}+1)\) queries per witness path (at 256-bit \(k_0\le16\): \(4\,323\,376\approx2^{22.04}\); \(k_0\le17\): \(4\,593\,587\)); original radius scan costs \(J_*+1=18\,253\,611\,008\approx2^{34.09}\) sphere queries per center; singleton lattice enumeration costs \(|\mathcal B|\) points. Failed guesses, rejected candidates, and fallbacks must all be charged; in the toy, F13 paid 238 candidate checks for 8 witnesses, and F2/F3/F4 paid 1–2 failed guesses before success.

### 3.4 Candidates vs centers eliminated and stopping rule

Suppose a wider ball is used to eliminate \(L\) center detections (saving at most \(L\,T_{\rm ball}\) unweighted calls), and it contains \(t\) solution integers/atoms. Under the optimistic moment model its evaluator cost is about \((2t-1)c_{\rm mom}T_{\rm ball}\) (or \(2t\,c_{\rm mom}T_{\rm ball}\)), plus discovery, root extraction, lifting, and candidate verification. It loses whenever
\[
(2t-1)c_{\rm mom}\gtrsim L
\quad\Longleftrightarrow\quad
t\gtrsim \frac{L}{2c_{\rm mom}}\quad(c_{\rm mom}\approx2\text{--}2.5:\ t\gtrsim0.2\text{--}0.25\,L),
\tag{13}
\]
even before counting lifting/verification. If lift candidates grow with \(W/p\) or discovery guesses are needed, the threshold is worse. Repeated full-dimensional calls scale with the number of medium balls, so a global block of balls with \(t\) proportional to centers eliminated cannot win; only a bounded \(t=O(1)\) small-support subroutine can even be competitive, and then its cost is comparable to isolating \(t\) solutions directly.

**Why general order search stops.** In the order phase before \(r\) is known, after direct testing of positive multiples up to \(8aB\) returns none, we only know \(r>8aB\). A ball at parameter \(k_0\) has linear width at most \(\sqrt a(B^{k_0}-1)\) (or \(2R_J\)), giving the crude bound
\[
t\le 1+\frac{\text{width}}{r_{\min}}\lesssim 1+\frac{\sqrt a\,B^{k_0}}{8aB}
=1+O\!\left(\frac{\sqrt a}{8a}B^{k_0-1}\right),
\]
which is astronomical for \(k_0\) near \(a-1\) (at 256-bit parameters \(a=17,B=65537,k_0=16\)). The true \(k_0^*\) ball has width \(<r\) and contains only \(r\); high-\(k_0\)/large-\(A\) balls can contain many multiples and even cancel to \(F=0\), so moments cannot certify nonmembership there either. In the log phase, fixed \(k_0^*\) gives width \(<r/(8\sqrt a)<r\), so every ball is already one-solution by C10-1 isolation and multi-atom machinery adds nothing.

At 256-bit parameters (\(n_{\rm paper}=259\)): \(a=17,A_{\rm rad}=256,B=65537,J_*=17\cdot2^{30}=18\,253\,611\,008\), \(R=135\,105\), \(L=5\), \(\log_2(J_*+1)=34.087463\); order centers \(N_{\rm ord}\le142\,607\,456\); log centers \(N_C\le8\,913\,034\) worst / \(65\,523\) typical. A single affine C10-5F-type moment costs \(c_A\approx2\)–\(2.5\) times an unweighted count (structural estimate, not full-pipeline proof); \(2t-1\) such calls for even moderate \(t\) quickly exceed the prefix budget \(4.32\times10^6\) queries per witness (e.g. \(t\sim10^6\)) and any center-elimination saving; with C11-05's paper worst-case auxiliary prime already \(>3.17\times10^{11}\), the finite route stops before multi-atom even starts. The leading constant \(\sqrt{12}\) is untouched; any bounded-\(t\) moment use is only a hidden/subdominant subroutine, not a complexity or ECDLP improvement.

**Stopping rule (explicit).**
1. **Stop any general order-search claim** when \(t\) cannot be bounded cheaply/certified before sizing the \(2t\) moments, or when the only available width/\((8aB)\) bound is large; do not run unbounded discovery loops.
2. **Stop** when \(t\) or the number of lift candidates grows proportionally to centers eliminated, so \((2t-1)c_{\rm mom}\) plus reconstruction/lifting/verification is not strictly below the saved unweighted calls (repeated full-dimensional calls lose).
3. **Stop/fallback** if weights can vanish or merge-cancel (\(p\mid m\), small characteristic, zero moments), because moments cannot distinguish invisible solutions from no solution; use sphere/prefix extraction.
4. **Stop/fallback** on repeated/confluent roots, inseparable \(p\)-th-power factors, non-split roots or roots outside the prime subfield, or failed confirmation/verification.
5. **Stop** if evaluating \(M_j\) for \(j\ge2\) requires unproved/unimplemented non-affine evaluator work or a new frequency/table/precision factor comparable to \(J_*\) (C11-05 worst-case \(\ell\) already triggers the finite stopping rule); do not assume affine C10-5F covers higher moments.
6. **Fallback** to C10-1 prefix-ball extraction (cost \(k_0(2\sqrt{J_*}+1)\) per witness, valid for isolated balls and order least-witness via nonzero paths) or exact sphere scan; do not use \(F=0\) on multi-solution/high-\(k_0\)/small-characteristic balls.
7. **Stop** if the target is a leading-constant improvement: none is obtained here.

---

## 4. Verdict table and scope

| Claim | Verdict |
|---|---|
| Hankel system (7), determinant (5), weight Vandermonde (8), BM recovery for distinct field residues and nonzero weights | **Proved exact**; verified on t=1..5 and all genuine fixtures |
| \(M_0=0\) cancellation | **Handled without dividing by \(M_0\)**; H_T invertible for T≥2; genuine F_M0 ball det H3=34; naive G/F undefined |
| Coincident residues mod p | **Merge into one simple root with summed weight**; lifting root yields multiple candidates requiring verification; F13 genuine ball: 8 integers, 7 roots, 238 candidates, 8 verified |
| Zero weights / \(p\mid m\) | **Invisible atom; BM recovers only visible support; all-zero moments indistinguishable from no solution**; F81 p=3,m=3 control ball sum 0, sphere 46 nonzero -> fallback |
| False assumed \(t\) | Too large: singular H_t, BM recovers \(L=T\); too small: can fit \(2t\) moments with spurious roots, needs certified bound or confirmation \(M_{2t}\) plus verification; tested controls/escalation ledgers |
| Repeated roots / \(p\)-th power inseparable | **gcd(P,P') detects and rejects**; confluent (X-3)^2 and F3 (X-1)^3 tested; distinct-root model remains squarefree |
| Zero-root/c0=0/BM trailing zero/leading coeff | **Handled**: monic P, keep span L and trailing zero C_L, 0^0=1, no division by roots/det; tested P=X(X-2) |
| Genuine order-search balls t=2,3,4 with distinct nonzero Ω weights | **PASS** F2,F3,F4 (p=101,r=21) plus C10-1 F1009 t=2 m=(3,1) and F_M0 t=3; direct ball moments = atom moments; exact roots/weights recovered; lifted points verified |
| Weighted-average C10-1 comparison | **Fails for t≥2**: undefined for F_M0, wrong non-solution residue for F2/F3/F4/F1009, and even when F13 ratio accidentally hits solution residue 6 it misses the other 7 integers |
| Singleton subdivision comparison | Free oracle isolation costs 2T calls too; prefix bound k(2√J+1) vs 2T_field in toy; lifting candidate count and evaluator assumptions decide; no general gain |
| Evaluator integration / cost | **Not integrated**; toy is exact finite sums. C10-5F verifies affine weight only (c_A≈2–2.5 estimated; higher moments unproved); C11-05 finite worst-case auxiliary prime stops finite improvement |
| General order-search improvement | **Stopped** by stopping rules: unknown/large t at high k0, candidates proportional to centers eliminated, evaluator cost for \(j\ge2\); no \(O(n^{1/3})\), practical-ECDLP, or leading-constant claim; \(\sqrt{12}\) unchanged |
| Toy totals | **243/243 assertions pass, 0 fail, saved runtime 0.402 s**; deterministic stdlib-only |

**Files delivered:** `C11_MULTIATOM_MOMENT_OPTION.md`, `c11_multiatom_moment_toy.py`, `c11_multiatom_moment_output.txt`. No existing files modified.
