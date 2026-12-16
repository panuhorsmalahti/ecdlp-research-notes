# C10_THETA_DECOMPOSITION_OPTION.md

**Deliverables.** `C10_THETA_DECOMPOSITION_OPTION.md` (this note),
`c10_theta_decomposition_toy.py`, `c10_theta_decomposition_output.txt`.
No existing workspace file was modified. The script uses exact integer
arithmetic only, is deterministic, runs in **0.04 s** on this machine, and the
full transcript is in `c10_theta_decomposition_output.txt`. All asymptotic
complexity statements below are clearly labelled as proven identities,
verified finite-order facts, or conditional/conjectural complexity statements.
No `O(n^(1/3))`, practical ECDLP, or subexponential-algorithm claim is made.

**Source note.** In the official TeX sources the theta definitions, triple
product, quotient and signed-cone expansion are in `tate.tex` (not
`gaussian.tex`; `gaussian.tex` is the Appendix A lattice-Gaussian evaluator).
We use the exact `tate.tex` conventions and refer to `gaussian.tex` for the
Gaussian-sum interface where relevant. `codices`/paper equations cited are
from those files.

---

## 0. Verdict

1. **Proven identities.** The theta quotient has removable singularities and
   is a holomorphic section of degree \(b^2-1\) with the stated monomial
   quasi-periodicity. Its Laurent coefficients satisfy an exact first-order
   recurrence in \(n\) (step \(b^2-1\)) for odd \(b\). A canonical
   **holomorphic theta decomposition** into \(d=b^2-1\) positive-definite
   one-dimensional theta series with a **common quadratic form**
   \((d/2)m^2\) is derived for every odd \(b\). It has no affine cone
   inequalities.
2. **Small-\(b\) exact truncation result.** For \(b=3,5,7\) (through
   \(t^{24}\)):
   \[
   d=b^2-1=8,24,48;
   \qquad \text{nonzero characteristics }N(b)=b(b-1)=6,20,42;
   \]
   \[
   \text{independent coefficient sequences }R(b)=\frac{b^2-b+2}{2}=4,11,22.
   \]
   The \(b-1\) residue classes \(\rho\equiv-1\pmod{b+1}\) have zero
   coefficients through order 24; all others are nonzero with full
   \(t\)-support from their valuation onward. The quoted \(N(b),R(b)\) are
   rigorous **lower bounds** from verified nonzero coefficients; they are
   exact if the observed support gap persists (expected and verified to
   order 24 here, and to order 60 for \(b=2,3\) in an auxiliary check).
   The coefficient vectors of the \(R(b)\) orbit representatives have full
   rank \(R(b)\) over \(\mathbb Q\) (verified via rank \(R(b)\) mod a large
   prime on the truncated integer matrix). The theta kernels share the common
   one-dimensional positive-definite quadratic part \((d/2)m^2\), but the
   coefficient functions \(c_\rho(t)\) remain \(R(b)\) independent full-support
   power series.
3. **Aggregation obstruction (decisive negative).** Every quotient introduces
   \(R(b)\asymp b^2/2\) independent characteristic coefficient functions
   (rigorously at least \(b\) verified support classes; exact
   \(R(b)=4,11,22\) for the small cases). A product of \(d\) quotients has
   \(\prod_\nu R(b_\nu)\) characteristic tuples; for worst-case
   \(b_\nu\asymp Y\) this is \(Y^{2d}/2^d\), far beyond field size
   (\(Y^d\ge 2^{n}\) already at field-size scale). Even the proven linear
   support lower bound \(\prod b_\nu\sim Y^d\) is exponential in the input bit
   length. Keeping characteristics as bounded integer variables reintroduces
   one interval of length \(\asymp Y^2\) per quotient, i.e. a
   \(\log_2 L=O(X_n)\)-scale product per quotient, so \(w=1/2\) is not reduced.
   Fourier-expanding the periodic coefficient tables costs \(\prod d_\nu\sim
   Y^{2d}\) frequencies. No sharing/encoding mechanism exists in the current
   variables.
4. **Conditional path and sensitivity.** A successful route would have to
   avoid the characteristic Cartesian product while preserving the published
   \(Y\)-powers. If a hypothetical replacement removed half the interval
   exponent (\(w:1/2\to1/4\)) with \(u=10,v=6\) unchanged, the previously
   established cost model gives \(c=\sqrt6\approx2.4495\) at
   \(\alpha^*=2\sqrt6\), versus \(\sqrt{12}\approx3.4641\); this is a
   conditional sensitivity result, not a prediction. The theta decomposition
   as derived does **not** provide such a removal.
5. **Ball aggregation interaction.** C10-1 ball aggregation removes the
   fixed-radius sphere/radius-scan constraint and saves hidden/finite bits; it
   does not remove the per-quotient interval/characteristic structure or change
   \(w\). It is compatible with, but does not rescue, the theta decomposition.
6. **Stopping rule triggered.** Stop the theta-decomposition direction as a
   leading-constant lever after the small-\(b\) obstruction: characteristics
   are demonstrably independent for \(b=3,5,7\), and every available product
   construction incurs at least \(Y^{\Omega(d)}\)-scale work.

---

## 1. Exact theta conventions, geometry, transformation law and recurrence

### 1.1 Exact conventions (`tate.tex`, lines 83–88; verified in script)

For all \(l\in\mathbb Z\),
\[
T_l=\frac{l(l-1)}2,\qquad
\Theta(Z,t)=\sum_{l\in\mathbb Z}(-1)^l t^{T_l}Z^l,
\qquad
\Lambda(t)=\prod_{a\ge1}(1-t^a)^3,
\]
\[
H_b(Z,t)=\frac{\Theta(Z^b,t)}{\Theta(Z,t)}.
\]
Jacobi's triple product gives
\[
\Theta(Z,t)=(1-Z)\prod_{a\ge1}(1-t^a)(1-t^aZ)(1-t^a/Z)
          =(1-Z)J(Z,t),
\]
with \(J(Z,t)\in 1+t\mathbb Z[Z,Z^{-1}][[t]]\). The script verifies
\((1-Z)J=\Theta\) and \(J(1,t)=\prod_{a\ge1}(1-t^a)^3=\Lambda\) exactly through
order \(t^{24}\) for each \(b\). Hence
\[
H_b(Z,t)=(1+Z+\cdots+Z^{b-1})\,\frac{J(Z^b,t)}{J(Z,t)}
\in \mathbb Z[Z,Z^{-1}][[t]],
\qquad H_b(1,t)=b.
\tag{1.1}
\]
At each \(t\)-degree, \(H_b\) is a finite Laurent polynomial in \(Z\).

### 1.2 Removable singularities, divisor, geometric meaning and normalization

The zeros of \(\Theta(Z,t)\) are simple and exactly
\[
Z=t^m,\qquad m\in\mathbb Z
\]
(\(Z=1\) from \(1-Z\), and \(Z=t^{\pm a}\) from the product factors). For
\(Z=t^m\), \(Z^b=t^{bm}\) is again a zero of \(\Theta(\cdot,t)\), so denominator
and numerator both have a simple zero and the quotient is regular; (1.1)
exhibits regularity directly because \(J(Z^b,t)/J(Z,t)\) cancels the common
simple zero and has a finite nonzero value. The remaining zeros of
\(\Theta(Z^b,t)\) are the \(b^2-1\) nonidentity points of the \(b\)-torsion
subgroup \(E_t[b]\subset E_t=\mathbb C^*/t^{\mathbb Z}\): they satisfy
\(Z^b=t^m\), \(Z\notin t^{\mathbb Z}\). Thus
\[
\operatorname{div}(H_b)=\sum_{P\in E_t[b]\setminus\{0\}}[P],
\qquad \deg = b^2-1.
\]
Geometrically, multiplication \([b]:E_t\to E_t\), \(Z\mapsto Z^b\), satisfies
\([b]^*\mathcal O([0])=\mathcal O(\sum_{P\in E_t[b]}P)\), and
\[
\mathcal O(\operatorname{div}H_b)
= [b]^*\mathcal O([0])\otimes\mathcal O([0])^{-1}
\cong \mathcal O([0])^{b^2-1},
\]
a holomorphic section of a degree-\(b^2-1\) line bundle. The normalization of
the quotient is fixed by \(H_b(1,t)=b\); in the regularized net quotient
(2.7) the external monomial normalization is exactly
\[
(\gamma\Lambda)^{(b^2-1)D_v}
\prod_j U_j^{T_{bv_j}-T_{v_j}}(G_v^*)^{1-b^2},
\]
so \(H_b\) is used without further scalar ambiguity.

### 1.3 Quasi-periodicity, transformation law and sign/exponent check

From the theta series directly (or triple product),
\[
\Theta(tZ,t)=\sum_l(-1)^l t^{T_l+l}Z^l
=-\sum_m(-1)^m t^{T_m}Z^{m-1}=-Z^{-1}\Theta(Z,t),
\tag{1.2}
\]
because \(T_l+l=T_{l+1}\) and \((-1)^l=-(-1)^{l+1}\). Iterating (1.2)
\(k\) times gives, for every \(k\ge1\),
\[
\Theta(t^kW,t)=(-1)^k t^{-k(k-1)/2}W^{-k}\Theta(W,t).
\]
Putting \(k=b\) and \(W=Z^b\) gives
\[
\Theta(t^bZ^b,t)=(-1)^b t^{-b(b-1)/2}Z^{-b^2}\Theta(Z^b,t).
\]
Therefore, for fixed \(t\),
\[
H_b(tZ,t)
=\frac{\Theta(t^bZ^b,t)}{\Theta(tZ,t)}
=\frac{(-1)^b t^{-b(b-1)/2}Z^{-b^2}\Theta(Z^b,t)}
       {-Z^{-1}\Theta(Z,t)}
=(-1)^{b-1}t^{-b(b-1)/2}Z^{1-b^2}H_b(Z,t).
\tag{1.3}
\]
The signs and exponents are exactly as stated. **The second argument \(t\) is
not scaled:** the law is the multiplicative \(Z\mapsto tZ\) quasi-period of
the Tate theta function for fixed nome \(t\); the numerator argument becomes
\(t^bZ^b\), and the \(b\)-fold iteration produces \(t^{-b(b-1)/2}Z^{-b^2}\).
No modular \(t\)-scaling is involved. For odd \(b\), \((-1)^{b-1}=1\).

The reflection \(Z\mapsto Z^{-1}\) follows from
\(\Theta(W^{-1})=-W^{-1}\Theta(W)\) (substitute \(Z\mapsto Z^{-1}\) in (1.2)):
\[
\Theta(Z^{-b})=-Z^{-b}\Theta(Z^b),\qquad
\Theta(Z^{-1})=-Z^{-1}\Theta(Z),
\]
so
\[
H_b(Z^{-1},t)=Z^{1-b}H_b(Z,t).
\tag{1.4}
\]

### 1.4 Laurent coefficients and the odd-\(b\) recurrence

Write
\[
H_b(Z,t)=\sum_{n\in\mathbb Z}c_n(t)Z^n,\qquad c_n(t)\in\mathbb Z[[t]].
\tag{1.5}
\]
Equating coefficients in (1.3) gives, for all \(n\in\mathbb Z\),
\[
\boxed{\ c_{n+d}(t)=(-1)^{b-1}t^{\,n+c}\,c_n(t),\qquad
d=b^2-1,\quad c=\frac{b(b-1)}2.\ }
\tag{1.6}
\]
For odd \(b\), the sign is \(+1\):
\[
c_{n+b^2-1}(t)=t^{\,n+b(b-1)/2}\,c_n(t).
\tag{1.7}
\]
Equating coefficients in (1.4) gives
\[
\boxed{\ c_n(t)=c_{b-1-n}(t)\quad\text{for all }n\in\mathbb Z.\ }
\tag{1.8}
\]
From (1.1) at \(t=0\), \(H_b(Z,0)=1+Z+\cdots+Z^{b-1}\), hence
\[
c_n(0)=\begin{cases}1,&0\le n\le b-1,\\0,&\text{otherwise.}\end{cases}
\tag{1.9}
\]

### 1.5 Exact relation to the paper's signed-cone expansion

`tate.tex` (5.8)/(2.8) states
\[
\Lambda(t)H_b(Z,t)
=\sum_{l,\nu,k\in\mathbb Z}(-1)^{l+\nu}\chi(\nu,k)\,
 t^{T_l+T_{\nu+1}+\nu k}Z^{bl+k},
\qquad
\chi(\nu,k)=\mathbf 1_{\nu\ge0}-\mathbf 1_{k<0}.
\tag{1.10}
\]
On the support of \(\chi\), either \((\nu\ge0,k\ge0)\) with \(\chi=1\) or
\((\nu<0,k<0)\) with \(\chi=-1\); in both cases \(\nu k\ge0\),
\(T_{\nu+1}\ge0\), so the exponent is nonnegative. For fixed \(n\) and fixed
\(t\)-degree, \(k=n-bl\) and \(T_l\le E\le N\) bound \(l,\nu\) finitely. Therefore
the **exact coefficient relation** is
\[
\Lambda(t)\,c_n(t)
=\sum_{\substack{l,\nu\in\mathbb Z\\ k=n-bl}}
 (-1)^{l+\nu}\chi(\nu,k)\,t^{T_l+T_{\nu+1}+\nu(n-bl)}.
\tag{1.11}
\]
This is the precise dictionary between the paper's cone series and the
Laurent coefficients \(c_n(t)\): the cone is a meromorphic partial-fraction
expansion of \(\Theta(Z^b)/\Theta(Z)\); multiplying by \(\Lambda\) clears its
direct summand and (1.11) recovers the Laurent coefficient.

**Script verification.** For each \(b=3,5,7\) and \(N=24\), the direct
quotient series (from (1.1), itself verified against the theta product) and
the cone formula (1.11) agree exactly for every \(Z\)-coefficient in the
direct support range plus two neighboring zero coefficients:
\(b=3\): 43 coefficients, 0 mismatches; \(b=5\): 69, 0; \(b=7\): 101, 0.
Recurrence (1.7) checked on 25/46/74 indices with \(E=n+c\ge0\), 0 failures;
reflection (1.8) on 43/69/101 indices, 0 failures. These are exact integer
identities, not floating-point checks.

---

## 2. Holomorphic theta decomposition: positive-definite kernels and characteristics

### 2.1 Centered representatives and common quadratic form

Put \(d=b^2-1\), \(c=b(b-1)/2\), and choose the complete residue system
\[
\rho\in[\ell_0,\ell_0+d-1],\qquad \ell_0=-c=-\frac{b(b-1)}2.
\tag{2.1}
\]
Then
\[
\lambda_\rho:=\rho-\frac{b-1}{2}\in\left[-\frac d2,\ \frac d2-1\right].
\]
Define, for \(m\in\mathbb Z\),
\[
Q_\rho(m):=\frac d2m^2+\lambda_\rho m
=\frac{d\,m(m-1)}2+m(\rho+c)\in\mathbb Z_{\ge0}.
\tag{2.2}
\]
Nonnegativity is elementary: for \(m\ge1\),
\(Q_\rho(m)\ge \frac d2m^2-\frac d2m=\frac d2m(m-1)\ge0\); for
\(m=-k\le-1\),
\(Q_\rho(-k)\ge \frac d2k^2-(\frac d2-1)k=\frac d2k(k-1)+k\ge0\).
The quadratic part \(\frac d2m^2\) is positive definite for every \(b>1\).

From (1.7), for every \(n=\rho+md\),
\[
c_{\rho+md}(t)=t^{Q_\rho(m)}c_\rho(t).
\tag{2.3}
\]
(In particular, since \(Q_\rho(m)\ge0\), the right side is a well-defined
element of \(\mathbb Z[[t]]\).) Summing over \(m\) yields the exact
**holomorphic theta decomposition**
\[
\boxed{\ 
H_b(Z,t)=\sum_{\rho=\ell_0}^{\ell_0+d-1}
 c_\rho(t)\,Z^\rho\,
 \vartheta_\rho(Z,t),\qquad
\vartheta_\rho(Z,t)=\sum_{m\in\mathbb Z}t^{Q_\rho(m)}(Z^d)^m .
\ }
\tag{2.4}
\]
Each \(\vartheta_\rho\) is a positive-definite one-dimensional theta series:
quadratic form \(\frac d2m^2\succ0\), all \(t\)-exponents nonnegative, no
affine cone inequality. **All \(d\) characteristics share the same quadratic
form \(\frac d2m^2\)** and differ only in the linear characteristic
\(\lambda_\rho m\); equivalently the completion is
\((Z^d)^m\) with the same metric. Equation (2.4) is proved for every odd
\(b\) and is canonical in the residue classes modulo \(d\): it is just the
regrouping of (1.5) by \(n\bmod d\) using (2.3). The script verifies (2.4)
exactly through \(t^{24}\) for all \(b=3,5,7\), including
\(c_{\rho+md}=t^{Q_\rho(m)}c_\rho\) (104/312/624 checks, 0 failures) and
\(Q_\rho(m)\ge0\).

### 2.2 Observed support gap, valuations and independent sequences (\(b=3,5,7\))

The script reports the centered coefficient valuations
\(v_\rho=\min\{k:c_\rho^{(k)}\ne0\}\) (zero means coefficient vanishes through
\(t^{24}\)):
\[
\begin{array}{c|c|c|c|c}
b & d & \rho\text{ with }c_\rho=0\text{ through }t^{24}
  & N_{\rm nz}=b(b-1) & \text{valuations on nonzero }\rho \\ \hline
3 & 8 & -1,\,3 & 6 & 1,1,0,0,0,1\ \text{(at }\rho=-3,-2,0,1,2,4)\\
5 & 24 & -7,-1,5,11 & 20 &
\begin{array}{l}
-10,-9,-8:3;\ -6:2;\ -5,-4,-3,-2:1;\\
0,1,2,3,4:0;\ 6,7,8,9:1;\ 10:2;\ 12,13:3
\end{array}\\
7 & 48 & -17,-9,-1,7,15,23 & 42 &
\begin{array}{l}
-21,-20,-19,-18:6;\ -16:5;\ -15:4;\ -14..-10:3;\ -8:2;\ -7..-2:1;\\
0..6:0;\ 8..13:1;\ 14:2;\ 16..20:3;\ 21:4;\ 22:5;\ 24..26:6
\end{array}
\end{array}
\]
The zero classes are exactly \(\rho\equiv-1\pmod{b+1}\) (there are \(b-1\) of
them in any complete residue system modulo \(d=(b-1)(b+1)\); equivalently
\(c_n=0\) for \(n\equiv-1\pmod{b+1}\)). For each nonzero \(\rho\),
\(c_\rho(t)\) is nonzero in every \(t\)-degree from \(v_\rho\) through 24
(verified), and its theta kernel \(\vartheta_\rho\) has \(Z\)-support
\(\rho+d\mathbb Z\). Thus \(H_b\)'s \(Z\)-support is the union of
\(N_{\rm nz}=b(b-1)\) arithmetic progressions modulo \(d\), not all \(d\)
classes. **Label:** for \(b=3,5,7\) the nonzero values and valuations are
verified exact coefficients (hence the lower bounds \(N_{\rm nz}\ge b(b-1)\)
and \(R\ge R_{\rm obs}\) are rigorous); the vanishing of the
\(\rho\equiv-1\pmod{b+1}\) classes is verified through \(t^{24}\), and
matches the exact support-gap pattern expected for all odd \(b\). We did not
prove the gap for all \(b\); any late appearance of those classes could only
increase the characteristic count, strengthening the obstruction below.

### 2.3 Reflection symmetry and number \(R(b)\) of independent sequences

With centered representatives, (1.8) becomes exact without \(t\)-shifts:
\[
c_\rho(t)=c_{\bar\rho}(t),\qquad
\bar\rho=(b-1-\rho-\ell_0)\bmod d+\ell_0.
\tag{2.5}
\]
(Verified with 0 failures for all \(\rho\) in the centered interval.) On the
\(d\) residue classes, reflection has exactly two fixed residue classes: the
middle class \(\rho=(b-1)/2\) (with \(\lambda_\rho=0\)) and the boundary class
\(\rho=\ell_0\) (with \(\lambda_\rho=-d/2\), whose partner is
\(\ell_0+d\equiv\ell_0\pmod d\); recurrence (1.7) with \(n=\ell_0\) has
exponent \(n+c=0\), so no \(t\)-shift). The \(b-1\) missing classes form
\((b-1)/2\) reflection pairs. Therefore the number of nonzero characteristics
and the number of independent coefficient sequences (reflection orbits on
nonzero classes) are
\[
N(b)=b(b-1),\qquad
R(b)=N(b)-\#\text{pairs}=\frac{N(b)-2}{2}+2
=\frac{b^2-b+2}{2}
\tag{2.6}
\]
whenever the support gap holds. For \(b=3,5,7\):
\[
\begin{array}{c|ccc}
b & d=b^2-1 & N(b)=b(b-1) & R(b)=(b^2-b+2)/2\\ \hline
3 & 8 & 6 & 4\\
5 & 24 & 20 & 11\\
7 & 48 & 42 & 22
\end{array}
\]
The script verifies: (i) reflection orbits count \(R=4,11,22\) with 2 fixed
orbits and 2/9/20 pairs; (ii) after normalizing by \(t^{v_\rho}\), the \(R\)
representative series are distinct; (iii) the \(R\times 25\) integer
coefficient matrix has rank \(R\) modulo \(p=1{,}000{,}000{,}007\), hence
rank \(R\) over \(\mathbb Q\). Thus the coefficient functions
\(c_\rho(t)\) cannot be collapsed to fewer scalar sequences for \(b=3,5,7\).
The common positive-definite quadratic representation applies to the theta
kernels \(\vartheta_\rho\), not to the coefficient functions; there is no
common low-dimensional positive-definite theta representation of the
\(c_\rho(t)\) themselves (they are full-support, rank \(R\) series).

### 2.4 Can a single quotient avoid enumerating \(b^2-1\) characteristics?

**Yes for evaluating one fixed quotient.** Formula (1.1) computes
\(H_b(Z,t)\bmod t^{N+1}\) by one power-series inversion and sparse Laurent
multiplications; all coefficients \(c_\rho(t)\) (and the whole centered
decomposition) are obtained simultaneously, with no loop over the
\(d=b^2-1\) characteristics. In the script this takes 0.007–0.011 s and
produces 495/943/1385 nonzero \((t,Z)\)-terms for \(b=3/5/7\) at \(N=24\).
One can also evaluate \(H_b(Z,t)\) at a fixed numerical branch \(Z=Z_j(x)\)
by truncated scalar series arithmetic in \(t\).

**No for the aggregated query sum.** The difficulty is not obtaining the
decomposition of one quotient; it is summing the product of \(d\) quotients
over the shared sphere/digit variables \(x\), where each \(Z_j=Z_{w_j(x)}^*\)
varies with \(x\). In (2.4) the characteristic \(\rho_j\) shifts the unit
exponent \(Z_j^{\rho_j}\) and multiplies the coefficient \(c_{\rho_j}(t)\).
The next section shows the resulting characteristic-choice explosion.

---

## 3. Aggregation cost, obstruction, conditional path and ball interaction

### 3.1 Product of \(d\) quotient factors

In the normal-form query (4.6)/(2.1), there are \(h_1\le d\) quotient factors
\(C_{b_\nu,w_\nu(x)}\) with positive odd \(b_\nu\le Y\), where \(d\) is the
paper's number of quotient/base-\(Y\) levels. Using (2.4) for each quotient,
the product expands as
\[
\prod_{\nu=1}^{h_1} H_{b_\nu}(Z_\nu(x),t)
=
\sum_{\rho_\nu\in[\ell_{0,\nu},\ell_{0,\nu}+d_\nu-1]}
\left(\prod_{\nu} c_{\rho_\nu}(t)\right)
\prod_{\nu}\vartheta_{\rho_\nu}(Z_\nu(x),t)\,Z_\nu(x)^{\rho_\nu}.
\tag{3.1}
\]
Here \(d_\nu=b_\nu^2-1\). Each factor \(\vartheta_{\rho_\nu}\) is a
positive-definite theta series in one integer variable \(m_\nu\) with
\(t\)-exponent \(Q_{\rho_\nu}(m_\nu)\ge0\), and unit exponents are linear in
\(m_\nu\) and in the affine forms \(w_\nu(x)\); thus the product is a
positive-definite quadratic theta sum in \((m_1,\dots,m_{h_1})\) with no cone
indicator. However, there are
\[
\prod_{\nu=1}^{h_1} N(b_\nu)
\quad\text{(or at least }\prod_{\nu} R(b_\nu)\text{ if symmetry is used)}
\tag{3.2}
\]
distinct characteristic tuples, each with its own coefficient product
\(\prod_\nu c_{\rho_\nu}(t)\).

**Worst-case and typical scale.** For odd \(b\le Y\),
\[
R(b)=\frac{b^2-b+2}{2}\asymp \frac{b^2}{2},\qquad
N(b)\asymp b^2\quad (b\to\infty).
\]
If a constant fraction of the \(d\) quotient factors has \(b_\nu\asymp Y\)
(the worst case over digit expansions used in the paper's bound), then
\[
\prod_{\nu=1}^d R(b_\nu)\asymp \frac{Y^{2d}}{2^d}.
\tag{3.3}
\]
Since \(Y^d\ge B^a>2^{n_p}\) (with \(n_p=3+\lceil\log_2 q\rceil\) the input
bit length) we have \(Y^{2d}>2^{2n_p}\), i.e. quadratic in field size
\(q\sim2^{n_p}\), exponential in the bit length. Even a hypothetical
\(R(Y)=Y^\varepsilon\) gives \(Y^{\varepsilon d}\ge 2^{\varepsilon n_p}\)
(field-size scale to a positive power). With the explicit 256-bit paper
parameters \(Y\approx2^{16}\), \(d\approx20\): baseline local term
\(\log_2(Y^6n^{d/2})\approx176\) bits before \(D^*\), whereas
\(\log_2(Y^{2d}/2^d)\approx620\) bits; even the proven linear support lower
bound \(\prod b_\nu\sim Y^d\) is \(\approx320\) bits.

**Rigorous lower bound for general odd \(b\).** From (1.9), \(c_\rho(0)=1\)
for \(\rho=0,1,\dots,b-1\), all of which lie in the centered interval
\([\ell_0,\ell_0+d-1]\) (since \(\ell_0\le0\) and
\(\ell_0+d-1=(b^2+b-4)/2\ge b-1\) for \(b\ge3\)). Hence at least \(b\)
canonical components are nonzero for every odd \(b\ge3\). This gives
\(\prod b_\nu\) nonzero characteristic sectors in the product (3.1) for
any representation respecting the canonical mod-\(d_\nu\) decomposition.

### 3.2 Why characteristics cannot be shared or folded cheaply

We checked the three possible aggregations.

1. **Enumerate characteristic tuples.** Cost \(\prod N(b_\nu)\) or
   \(\prod R(b_\nu)\), at least \(Y^{d}\) (proven support) and
   \(\asymp Y^{2d}/2^d\) (observed full support). Disastrous; this alone
   triggers the stopping rule.

2. **Keep each characteristic as a bounded integer variable.** The range of
   \(\rho_\nu\) is \(d_\nu=b_\nu^2-1\le Y^2\), with interval length
   \(L_\nu\asymp b_\nu^2\). Its logarithm is
   \(\log_2 L_\nu\le2\log_2Y=O(X_n)\) (where \(X_n=\sqrt{n\log_2 n}\) is the
   paper's leading scale; here \(n\) is input bit length and field size
   \(q\sim2^n\)). This is the same order as the largest existing interval
   lengths in Lemma 6.3/Theorem 9.1. Treating \([\ell_{0,\nu},\ell_{0,\nu}+d_\nu-1]\)
   as an affine interval constraint therefore reintroduces one
   \(O(X_n)\)-scale interval per quotient; Theorem 9.1 then pays
   \(O(X_n)^{d}\) (i.e. \(n^{d/2}\) up to \(D^*\)), so \(w=1/2\) is **unchanged**.
   Worse, the weight in \(\rho_\nu\) is not a quadratic monomial but the
   arbitrary full-support coefficient \(c_{\rho_\nu}(t)\) (at a node,
   \(c_{\rho_\nu}(\lambda)\)). In the §8 table language this is a general
   periodic table of period \(d_\nu\) (non-quadratic, not of the special
   \(A^2+1\) common-weight form); Fourier expanding it costs \(d_\nu\)
   frequencies per quotient, product \(\prod d_\nu\asymp Y^{2d}\).
   The short-box Lemma 9.2 cannot absorb a range \(d_\nu\asymp Y^2\) because
   its box bounds are polynomial in the input bit length \(n\), whereas
   \(\log_2 d_\nu=\Theta(\log_2Y)=\Theta(X_n)\) is super-polynomial in
   \(\log n\). Encoding \(\rho_\nu\) in base-\(B\) low digits either uses
   existing \(2g\) levels (whose digits already carry the quotient exponent
   \(w_\nu=bl+k\); adding independent characteristic tables would enlarge
   each table/frequency product by \(\sim d_\nu\sim B^{2g}=Y^2\) per factor)
   or introduces new levels/tables, again paying \(Y\)-powers per quotient.

3. **Share characteristics across factors or encode in existing sphere/digit
   variables.** The characteristic enters two independent places per
   quotient: the unit exponent \(Z_\nu(x)^{\rho_\nu}\) (which couples
   \(x\) and \(\rho_\nu\) bilinearly, like the existing \(\nu,k\) variables)
   and the coefficient function \(c_{\rho_\nu}(t)\). For \(b=3,5,7\) the
   \(R(b)\) coefficient functions are linearly independent over \(\mathbb Q\)
   (rank \(R(b)\) verified), so there is no functional identity
   \(c_\rho=\sum_{a< R}g_a(t)h_a(\rho)\) for a single quotient; equivalently
   the coefficient vector has full rank \(R(b)\). In the product, different
   tuples \((\rho_1,\dots,\rho_d)\) supply independent functions
   \(\prod_\nu c_{\rho_\nu}(t)\) and distinct monomials
   \(\prod_\nu Z_\nu(x)^{\rho_\nu}\). Evaluating at generic admissible
   unit assignments \(U_j\) and fixed nonzero \(t\)-order separates these
   tuples; there is no known or evident algebraic relation tying the
   characteristics of different quotients (their \(b_\nu\le Y\) are unrelated
   base-\(Y\) digits; the moduli \(d_\nu=b_\nu^2-1\) are unrelated to the
   shell modulus \(B=A_{\rm rad}^2+1\)). Thus no sharing or folding into
   existing variables is available; the cone expansion's three integer
   indices per quotient with global slope partition and one interval per
   quotient is, among the current constructions, the minimal aggregation.
   **Obstruction verdict:** conditional on the canonical characteristic
   decomposition (proved) and absence of an unproven cross-characteristic
   identity (verified false in coefficient rank for \(b=3,5,7\)), every
   product construction pays either \(\prod R(b_\nu)\) (characteristic
   tuples) or \(O(X_n)^d\) (one interval/residue per quotient) or
   \(\prod d_\nu\) (Fourier periods); none reduces \(w\) or the leading
   constant.

**What success would require.** A genuinely competitive path would need one
of:
* a theorem that the \(R(b)\) coefficient sequences collapse to \(O(1)\)
  (or polylogarithmic) shared sequences with a common positive-definite
  quadratic representation *including the coefficients*, not only the theta
  kernels; or
* a cross-characteristic summation/encoding that evaluates
  \(\sum_{\rho_1,\dots,\rho_d}\prod c_{\rho_\nu}(t)
  \prod Z_\nu(x)^{\rho_\nu}\vartheta_{\rho_\nu}(Z_\nu(x),t)\) inside the
  existing digit variables with at most \(D^*\) overhead and no new interval
  factor; or
* a different holomorphic representation where the finite characteristic set
  has size polynomial in the input bit length and is compatible with the
  \(A^2+1\) common-weight table or the existing low levels (none of the
  \(b_\nu^2-1\) moduli are of that form), while preserving all published
  \(Y\)-powers.

None of these is supplied by the theta quotient's regularity. The
regularity/positive-definite representation is real but sits behind a
\(b^2\)-sized characteristic sum per quotient.

### 3.3 Conditional leading-constant sensitivity and ball aggregation

If a hypothetical representation did remove half the interval exponent,
\(w:1/2\to1/4\), while all other published charges \(u=10\) (outer
\(Y^{10}\)), \(v=6\) (local \(Y^6\)) and dimension/precision/clearing overheads
stayed as in the baseline, then the established model
\[
T\le D^*(Y^{u}+Y^{v}n^{wd}),\qquad
c(\alpha)=\max\{u/\alpha,\ v/\alpha+w\alpha\}
\]
gives \(\alpha^*=\sqrt{(u-v)/w}=\sqrt{24}=2\sqrt6\),
\[
c=\min_\alpha c(\alpha)=\sqrt{6}\approx2.44949
\quad\text{versus}\quad \sqrt{12}\approx3.46410
\]
(a 29.3% leading-constant reduction). This is exactly the conditional
sensitivity recorded in `PAPER_HILLCLIMB_IMPROVEMENTS.md`,
`CODEX9_INTERVAL_PRUNING_OPTION.md` and `RESEARCH_LOG` Sec. 303; it is **not**
a prediction or a consequence of the theta decomposition. The present
analysis shows the theta decomposition does not even reach \(w=1/4\): the
characteristic range itself contributes an \(O(X_n)\)-scale factor per
quotient unless enumerated (worse) or a new sharing theorem is proved.

**Interaction with ball aggregation (C10-1, `RESEARCH_LOG` Sec. 304).**
Ball aggregation replaces the fixed-radius sphere/radius scan by one
quadratic ball \(\|x\|^2\le J_*\) plus a prefix/moment recovery, retaining
the admissible columns and the same \(Y\)-powers; it removes the fixed-radius
exact constraint and saves hidden/finite work (~12–34 bits at 256-bit
parameters), leaving the leading constant \(\sqrt{12}\) and \(w=1/2\)
unchanged. It is orthogonal to the theta decomposition: the ball acts on
the sphere-query variables \(x\), while the theta characteristics act inside
each quotient factor's expansion. Keeping \(\rho_\nu\) as bounded coordinates
would enlarge the ball/dimension or add short-box variables, and would not
remove the per-quotient interval/period cost; enumerating them still costs
\(R(Y)^d\). Ball aggregation therefore neither rescues nor worsens the
characteristic obstruction.

---

## 4. Cost accounting, stopping rules and scope

### 4.1 Exact small-\(b\) computation cost (measured)

The script's exact truncated computations for \(b=3,5,7\) at \(N=24\):
* triple-product, Lambda, cone, recurrence, reflection, centered symmetry,
  \(H_b(1,t)=b\), valuation/support, orbit/rank, and theta-decomposition
  checks all pass;
* nonzero \((t,Z)\)-terms in \(H_b\bmod t^{25}\): 495 (\(b=3\)),
  943 (\(b=5\)), 1385 (\(b=7\)); total runtime **0.04 s**; no randomness;
* per-\(b\) measured time for the direct quotient computation is
  0.007–0.011 s, far below the per-quotient characteristic enumeration cost
  in any aggregated algorithm (which is combinatorial in \(R(b)^d\), not in
  the cost of computing one quotient).

### 4.2 Cost accounting summary

| quantity | proven / verified value | consequence |
|---|---:|---|
| degree \(d=b^2-1\) | \(8,24,48\) for \(b=3,5,7\) | holomorphic section degree |
| common theta quadratic form | \(\frac d2m^2\) (dimension 1) | positive-definite kernels share metric |
| nonzero characteristics \(N(b)\) | \(6,20,42\) (verified; \(\ge b\) proven all odd \(b\)) | at least \(b\) sectors per quotient |
| independent coefficient sequences \(R(b)\) | \(4,11,22\) for \(b=3,5,7\); \(\asymp b^2/2\) pattern | \(R(Y)^d\gtrsim Y^{2d}/2^d\) naive |
| characteristic interval length | \(d_\nu\le Y^2\), \(\log_2 L_\nu=\Theta(X_n)\) | bounded-variable route keeps \(w=1/2\) |
| Fourier period route | \(\prod d_\nu\asymp Y^{2d}\) | worse than baseline |
| coefficient rank (mod \(p\)) | \(R=4,11,22\) | no collapse to fewer sequences at small \(b\) |
| conditional \(w:1/2\to1/4\) | \(c=\sqrt6\approx2.4495\) (not obtained) | sensitivity only, not prediction |

### 4.3 Stopping rules

1. **Stop the leading-constant claim** for the theta decomposition once
   \(R(b)>1\) with independent coefficient sequences is verified and no
   sharing/encoding theorem exists: the product of \(d\) quotients incurs at
   least \(\prod b_\nu\) proven sectors (worst case \(Y^d\), field-size
   scale) and \(\asymp\prod b_\nu^2/2\) observed sectors.
2. **Stop bounded-variable/finite-residue implementations** if they only
   turn each characteristic into an interval of length \(\asymp b_\nu^2\):
   the interval scale \(\log_2 L_\nu=\Theta(X_n)\) restores the same
   \(n^{d/2}\)-type factor, and general periodic coefficient tables require
   \(\Omega(b_\nu^2)\) frequencies per quotient.
3. **Continue only if** one proves an algebraic identity collapsing the
   coefficient functions or a cross-characteristic summation that fits the
   existing digit/shell variables with at most \(D^*\) overhead and preserves
   every published \(Y\)-power; a new representation must improve the full
   §7–§9 ledger, not just remove cone inequalities from one quotient.
4. **Ball aggregation is not a substitute** for quotient-level interval
   removal; it addresses the fixed-radius sphere constraint only.
5. Do not promote any of this to a practical crossing, `O(n^(1/3))`, or
   ECDLP claim.

### 4.4 Proven vs verified vs conditional

* **Proven identities:** (1.1), (1.2), (1.3), (1.4), the divisor/line-bundle
  interpretation, recurrence (1.6)/(1.7), symmetry (1.8), coefficient
  dictionary (1.11), and the theta decomposition (2.2)–(2.4) for every odd
  \(b\); the lower bound \(N(b)\ge b\) for every odd \(b\ge3\).
* **Exact verified to \(t^{24}\) (and the exact pattern expected in general):**
  the support gap \(\rho\equiv-1\pmod{b+1}\), the closed counts
  \(N(b)=b(b-1)\), \(R(b)=(b^2-b+2)/2\) for \(b=3,5,7\), the listed
  valuations, full \(t\)-support, distinctness/full rank of the
  \(R(b)\) coefficient sequences, and the common kernel quadratic form.
* **Conjectural/conditional complexity:** \(R(b)\asymp b^2/2\) for all large
  odd \(b\); impossibility of any future cross-characteristic sharing;
  the \(\sqrt6\) leading-constant sensitivity if some other mechanism
  achieves \(w=1/4\) without adding charges. The obstruction is rigorous
  within the canonical characteristic decomposition and for any product
  construction enumerated/encoded as above.

---

## 5. Reproducibility

```
python c10_theta_decomposition_toy.py > c10_theta_decomposition_output.txt
```

Output includes, for each \(b=3,5,7\): triple-product and Lambda checks;
cone-vs-quotient comparison counts and mismatches; recurrence/reflection
check counts; \(H_b(1,t)\) check; missing/expected residue classes; centered
valuation table; orbit counts, fixed/pair counts, representative list,
distinctness and coefficient-matrix rank; theta-decomposition and
\(Q_\rho(m)\ge0\) checks; direct computation term count/time; and the final
summary table. Total runtime printed in the transcript: 0.04 s.
