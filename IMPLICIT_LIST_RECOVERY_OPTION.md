# Implicit algebraic list recovery in characteristic \(n\): smallest exact falsifiable study

**Verdict:** negative/stopped for `E11_13`, `E17_11`, `E23_31`, `T101`, `T211` under the stated bounded feature dictionaries and dense budget. For legitimate public features, every nondegenerate full-orbit relation first appears only at effective capacity \(D_{\mathrm{eff}}=(d+1)M_{\mathrm{eff}}\gtrsim n-1\); restricted-sample fits either have zero kernel (when overdetermined) or fit the training samples and fail held-out validation at chance rate \(\approx 1/n\), except for one tiny-fixture capacity artifact (`E11_13`, \(D=18>n=13\), still far above \(n^{1/9}\)). Controls reproduce the capacity/chance behavior, while a synthetic planted degree-\(d\) relation is recovered and validates at 100% on held-out targets, confirming the machinery can detect a genuine low-complexity implicit relation.

## 1. Formalisation

Let \(E/\mathbb F_p\) have prime order \(n\ne p\), generator \(G\), and target \(Q=[k]G\). Write \(b=\lceil\log_2 n\rceil\) and \(B=n^{1/3}\).

### 1.1 Canonical integer coordinate lifts and reduction into \(\mathbb F_n\)

For a finite point \(P=(x_P,y_P)\in E(\mathbb F_p)\), choose the canonical integer lifts
\[
\tilde x_P,\tilde y_P\in\{0,1,\dots,p-1\}
\]
of the \(\mathbb F_p\)-coordinates, and reduce them into the scalar field:
\[
\bar x_P=\tilde x_P\bmod n\in\mathbb F_n,\qquad
\bar y_P=\tilde y_P\bmod n\in\mathbb F_n.
\]
This reduction \(\mathbb Z\to\mathbb F_n\) is applied to the *chosen integer lift*; it is **not** a ring homomorphism \(\mathbb F_p\to\mathbb F_n\) (since \(p\ne n\)). Hence relations holding in \(\mathbb F_p\), such as \(y^2=x^3+ax+b\), do not automatically become identities among \(\bar x,\bar y\) in \(\mathbb F_n\), and the feature tests below are genuinely nonlinear mixed-characteristic tests.

For \(P=O\) there are no affine coordinates. We use the convention \(\phi_\ell(O)=0\) for every feature (including the constant feature), so the \(i=0\) row of the evaluation matrix is zero and imposes no condition. Auxiliary points \(2P\) or \(P+G\) equal to \(O\) are assigned reduced coords \((0,0)\) in the auxiliary monomials. These conventions are public and deterministic.

### 1.2 Feature dictionary \(\phi_\ell(P)\) and coefficient kernel

A public feature dictionary is a list of functions \(\phi_1,\dots,\phi_M\) evaluated from the public point \(P\) (and public \(G\)) by group additions and integer lifts, yielding values in \(\mathbb F_n\). For degree \(d\), seek
\[
F(Z,X,Y)=\sum_{j=0}^{d}A_j(X,Y)Z^j,\qquad
A_j(X,Y)=\sum_{\ell=1}^{M}c_{j,\ell}\,\phi_\ell(P),
\]
or directly in evaluation form on the orbit \(P_i=[i]G\):
\[
A_{i,(j,\ell)}=i^j\,\phi_\ell(P_i)\pmod n,\qquad
i\in\mathbb F_n,\ j=0,\dots,d,\ \ell=1,\dots,M.
\]
The coefficient vector \(c=(c_{j,\ell})\) must lie in the exact kernel of this \(n\times D\) matrix over the prime field \(\mathbb F_n\), where
\[
D=(d+1)M.
\]
Every kernel relation satisfies \(F(i,P_i)=0\pmod n\) at the rows used to build the matrix.

### 1.3 Removing relations vanishing identically on the orbit

Let \(\Phi=(\phi_\ell(P_i))_{i,\ell}\) be the \(n\times M\) feature matrix on the orbit and let \(M_{\mathrm{eff}}=\operatorname{rank}_{\mathbb F_n}\Phi\). Choose \(M_{\mathrm{eff}}\) independent columns; the remaining \(M-M_{\mathrm{eff}}\) feature directions are null on the whole orbit and their coefficient rows make \(F\) identically zero as a function on the orbit. Passing to effective columns removes precisely these trivial relations and gives
\[
\dim K_{\mathrm{full}}^{\mathrm{info}}
=(d+1)M_{\mathrm{eff}}-\operatorname{rank} A_{\mathrm{eff}}.
\]
For a restricted training sample of \(S\) points, the same quotient is computed from the training feature matrix only: \(M_{\mathrm{tr}}=\operatorname{rank}\Phi_{\mathrm{train}}\),
\[
\dim K_{\mathrm{rest}}^{\mathrm{info}}
=(d+1)M_{\mathrm{tr}}-\operatorname{rank} A_{\mathrm{train}},
\]
using no full-orbit scan.

### 1.4 Nondegenerate specialization, root list, and contains-\(k\)

At a target point \(Q=[k]G\), evaluate the coefficient functions
\[
A_j(Q)=\sum_\ell c_{j,\ell}\phi_\ell(Q)\in\mathbb F_n
\]
and form \(F_Q(Z)=F(Z,\bar x_Q,\bar y_Q)=\sum_{j=0}^d A_j(Q)Z^j\in\mathbb F_n[Z]\).

- **Nondegenerate:** \((A_0(Q),\dots,A_d(Q))\ne(0,\dots,0)\), i.e. \(F_Q\) is not the zero polynomial.
- **Specialized degree:** \(\max\{j:A_j(Q)\ne0\}\) (under \(d<n\), degree is unambiguous).
- **Root list:** \(\mathcal R(Q)=\{z\in\mathbb F_n:F_Q(z)=0\}\).
- **Contains \(k\):** \(k\in\mathcal R(Q)\), equivalently \(F(k,\bar x_Q,\bar y_Q)=0\).

For a full-orbit kernel relation, \(F(k,\bar x_Q,\bar y_Q)=0\) automatically for every target row \(k\); the diagnostic records whether specialization stays nondegenerate, the degree, the actual root-list size, and whether \(k\) is a root (always 100% among nondegenerate pairs in the output).

### 1.5 Why implicit is a relaxation of direct rational features

A direct rational/affine representation \(k=\sum_\ell c_\ell\phi_\ell(P)\) is the special case \(d=1\) with \(A_1=-1\) and \(A_0\) in the feature span. It requires one coefficient vector and one branch. An implicit correspondence allows \(d+1\) coefficient vectors \(A_0,\dots,A_d\), each in the feature span, and may admit up to \(d\) scalar roots per point without any branch being rational. For example, the synthetic positive control \(F^*(Z,X,Y)=Z^2-\psi(X,Y)\) gives two roots per target while no single feature is the scalar. Thus implicit list recovery tests a strictly larger inverse-representation family than direct rational agreement.

### 1.6 Why characteristic \(n\) avoids characteristic-\(p\) problems

The scalar label \(i\in\{0,\dots,n-1\}\) embeds bijectively into the prime field \(\mathbb F_n\), and all polynomial coefficients, evaluation powers \(i^j\), and roots live in \(\mathbb F_n\). In characteristic \(p\), \(n\ne p\): scalar labels do not naturally embed in \(\mathbb F_p\) when \(n>p\), and Frobenius identities such as \(Z^p-Z=0\) on \(\mathbb F_p\) collapse polynomial functions/root lists for degree \(\ge p\), while derivative/separability and nondegeneracy tests change character. Working in \(\mathbb F_n\) makes \(\mathcal R(Q)\) exact, keeps degree \(d<n\) nondegenerate, and cleanly separates the curve arithmetic \(\mathbb F_p\) from the scalar-label field \(\mathbb F_n\). The mixed-characteristic feature dictionary explicitly probes the non-homomorphic bridge between them.

## 2. Exact toy design

### 2.1 Fixtures

All curves are prime-order; `G` is checked to lie on the curve, \([n]G=O\), and all \(n\) orbit elements are distinct. `n` is prime and \(n\ne p\).

| fixture | \(p\) | \(a\) | \(b\) | \(n\) | \(G\) | \(n^{1/9}\) |
|---|---:|---:|---:|---:|---|---:|
| E11_13 | 11 | 1 | 6 | 13 | (2,4) | 1.3298 |
| E17_11 | 17 | 2 | 6 | 11 | (1,3) | 1.3053 |
| E23_31 | 23 | 5 | 1 | 31 | (0,1) | 1.4646 |
| T101 | 101 | 59 | 6 | 107 | (78,4) | 1.6807 |
| T211 | 211 | 166 | 158 | 227 | (155,121) | 1.8272 |

### 2.2 Feature dictionaries (46 features, nested prefixes \(M=6,14,24,46\))

All values are reduced modulo \(n\). Let \(\tilde x=\tilde x_P\), \(\tilde y=\tilde y_P\), \(\bar x=\tilde x\bmod n\), \(\bar y=\tilde y\bmod n\).

1. **F1, 6 features — low-degree coordinate monomials mod \(n\):**
   \[
   1,\ \bar x,\ \bar y,\ \bar x^2,\ \bar x\bar y,\ \bar y^2 .
   \]
2. **F2, 8 features — mixed \(p\to n\) quotient/remainder:**
   for \(u\in\{x,y\}\),
   \[
   q_u=\lfloor \tilde u/n\rfloor,\quad
   c_u=\lfloor p\tilde u/n\rfloor,\quad
   s_u=(p\tilde u)\bmod n,
   \]
   using \(q_x,q_y,c_x,s_x,c_y,s_y,q_xc_x,q_yc_y\); the remainders \(\tilde u\bmod n\) are \(\bar x,\bar y\) already in F1.
3. **F3, 10 features — coordinate limbs/products:** with base \(B=2^{\lceil \ell/2\rceil}\) where \(\ell=\operatorname{bitlen}(p)\), write \(\tilde x=x_\ell+B x_h\), \(\tilde y=y_\ell+B y_h\); include the four limbs \(x_\ell,x_h,y_\ell,y_h\) and all six pairwise products of limbs, reduced mod \(n\).
4. **F4, 22 features — bounded-degree functions of \(P,2P,P+G\):** take the six reduced coordinates
   \[
   (\bar x_P,\bar y_P,\bar x_{2P},\bar y_{2P},\bar x_{P+G},\bar y_{P+G});
   \]
   include the 4 linear terms in the auxiliary coordinates (\(2P,P+G\)) and all 18 quadratic monomials involving at least one auxiliary coordinate (excluding constant and \(P\)-only monomials already in F1).

Nested cumulative prefixes: F1 (\(M=6\)), F1+F2 (\(14\)), F1+F2+F3 (\(24\)), all (\(46\)).

### 2.3 Full-label diagnostic vs restricted public fit

- **Full-label diagnostic (diagnostic only, not public discovery):** use all \(n\) rows \(i=0,\dots,n-1\). Also sweep every prefix \(M=1,\dots,46\) exactly via one feature-major RREF, recording the first \(M\) with \(K_{\mathrm{full}}^{\mathrm{info}}>0\). For selected prefixes and the first \(M\), compute the kernel basis and specialization statistics on all nonzero targets for \(n\le31\), or the deterministic probe set \(\{1,2,3,5,7,11,17,23,29,37,53,79,n-1\}\) for \(n>31\).
- **Restricted public fit:** for each \((d,M)\), let \(D=(d+1)M\) and
  \[
  S=\min\!\left(\left\lfloor\frac{n-1}{2}\right\rfloor,\ D+4\right).
  \]
  Select \(S\) public sample scalars deterministically from \(\{1,\dots,n-1\}\) (seed from `n,S`), fit the kernel of the \(S\times D\) matrix on these samples only, quotient feature relations null on the training samples, and validate every kernel-basis relation on all remaining held-out nonzero targets \(Q=[k]G\). No full-orbit scan is used to build or choose the restricted relation.
- **Controls at \(M^\star\)** (smallest tested prefix with a nondegenerate full-label relation, else \(M=46\)):
  - P1 label-permuted restricted fit: training labels replaced by a fixed derangement \(\pi\) of \(1,\dots,n-1\); validation still tests true \(k\).
  - P2 altered-RHS restricted fit: training labels replaced by independent random labels in \(1,\dots,n-1\); validation tests true \(k\).
  - P3 random-feature restricted fit: same nominal \(M^\star\), all \(\phi_\ell(P_i)\) iid uniform in \(\mathbb F_n\) (row \(O\) zero).
  - P4 generator change \(G'=[2]G\): fresh feature table and features relative to \(G'\), same sample protocol, fresh restricted fit and held-out validation. For point-only prefixes F1–F3, exact covariance of a full-label relation is checked: \(c'_{j,\ell}=2^j c_{j,\ell}\).
  - P5 label-permuted full diagnostic: all \(n\) permuted-label rows, probed at true \(k\).
- **Planted positive control (synthetic, not a public feature):** on each orbit define
  \[
  \psi_0(P_i)=1\ (i\ne0),\qquad \psi_1(P_i)=i^d\bmod n,\qquad \psi(O)=0,
  \]
  and plant \(F^*(Z,X,Y)=Z^d-\psi_1(P)\) with small coefficients \(1,-1\). This dictionary uses the scalar index to define the planted ground truth, so it is only a machinery/validation control. It is fit with \(M=2\), \(D=2(d+1)\), the same \(S\) rule, and checked for kernel membership and held-out validation (including a fresh \(G'=2G\) planted fit).

### 2.4 Root extraction in the toy

The toy computes the exact root list by evaluating the degree-\(\le d\) polynomial at all \(z\in\mathbb F_n\) (\(O(nd)\) per specialization, tiny \(n\)). This is exact and deterministic for the toy only; production \(C_{\mathrm{root}}(d,b)\) is a polynomial-time finite-field root extraction (gcd with \(Z^n-Z\), equal-degree factorization), not an \(n\)-scan.

## 3. Results (verified in `implicit_list_recovery_output.txt`)

Command used:
```text
python implicit_list_recovery_toy.py > implicit_list_recovery_output.txt
```
Last run runtime: **7.833 s** (<2 min). Output excluding the runtime line is byte-identical across repeated runs (`DETERMINISTIC_MATCH`). The script is pure Python 3.13 + NumPy 2.5.5; curve arithmetic is exact affine over \(\mathbb F_p\); all linear algebra is exact modular RREF over \(\mathbb F_n\) using int64 arithmetic with products/sums below \(2^{31}\) for these tiny moduli.

### 3.1 Full-label diagnostic: first nontrivial relation is at capacity \(D\sim n\)

From PART B of the output. `D_eff=(d+1)M_eff` drops features null on the orbit.

| fixture | \(d\) | \(M_{\mathrm{first}}\) | \(D_{\mathrm{first}}\) | \(D_{\mathrm{eff}}\) | \(M_{\mathrm{eff}}\) | rankA | \(K_{\mathrm{info}}\) | \(D_{\mathrm{first}}/n\) | \(D\le n^{1/9}\)? |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| E11_13 | 2 | 4 | 12 | 12 | 4 | 11 | 1 | 0.923 | NO |
| E11_13 | 3 | 4 | 16 | 16 | 4 | 12 | 4 | 1.231 | NO |
| E11_13 | 4 | 3 | 15 | 15 | 3 | 12 | 3 | 1.154 | NO |
| E11_13 | 8 | 2 | 18 | 18 | 2 | 12 | 6 | 1.385 | NO |
| E17_11 | 2 | 4 | 12 | 12 | 4 | 10 | 2 | 1.091 | NO |
| E17_11 | 3 | 3 | 12 | 12 | 3 | 10 | 2 | 1.091 | NO |
| E17_11 | 4 | 2 | 10 | 10 | 2 | 9 | 1 | 0.909 | NO |
| E17_11 | 8 | 2 | 18 | 18 | 2 | 10 | 8 | 1.636 | NO |
| E23_31 | 2 | 17 | 51 | 30 | 10 | 29 | 1 | 1.645 | NO |
| E23_31 | 3 | 11 | 44 | 32 | 8 | 30 | 2 | 1.419 | NO |
| E23_31 | 4 | 6 | 30 | 30 | 6 | 29 | 1 | 0.968 | NO |
| E23_31 | 8 | 4 | 36 | 36 | 4 | 30 | 6 | 1.161 | NO |
| T101 | 2 | 45 | 135 | 108 | 36 | 106 | 2 | 1.262 | NO |
| T101 | 3 | 36 | 144 | 108 | 27 | 106 | 2 | 1.346 | NO |
| T101 | 4 | 31 | 155 | 110 | 22 | 106 | 4 | 1.449 | NO |
| T101 | 8 | 20 | 180 | 108 | 12 | 106 | 2 | 1.682 | NO |
| T211 | 2 | none \(\le46\) | — | — | — | — | 0 | — | NO |
| T211 | 3 | none \(\le46\) | — | — | — | — | 0 | — | NO |
| T211 | 4 | none \(\le46\) | — | — | — | — | 0 | — | NO |
| T211 | 8 | 35 | 315 | 234 | 26 | 226 | 8 | 1.388 | NO |

Every `K_info=0` for smaller tested \(M\); the first nonzero informative kernel occurs when the independent coefficient count \(D_{\mathrm{eff}}\) reaches/just exceeds the \(n-1\) nonzero orbit rows (`rankA= n-1` in essentially every case; tiny-fixture rank drops give equality \(D_{\mathrm{eff}}=n-1\) in two cases). Nominal \(D_{\mathrm{first}}\) can exceed \(n\) because of orbit-null feature columns (explicitly reported as `feat_null` in the output). `T211` needs \(D_{\mathrm{eff}}=234\) before any relation appears within the 46-feature dictionary; for \(d=2,3,4\) the maximum effective dimensions are \(111,148,175<226\), so no relation exists in this dictionary.

**Specialized polynomial statistics at the first full-label relation** (exact probe-target measurements in PART A):
- `T101 d=2 M=45 D=135`: `rel=2 nondeg=26/26 deg{2:26} roots[min=2 mean=2.000 max=2] hit=26/26 rate=1.0000`.
- `T101 d=8 M=20 D=180`: `rel=2 nondeg=26/26 deg{7:1,8:25} roots[min=1 mean=1.846 max=4] hit=26/26 rate=1.0000`.
- `T211 d=8 M=35 D=315`: `rel=8 nondeg=104/104 deg{7:1,8:103} roots[min=1 mean=1.981 max=5] hit=104/104 rate=1.0000`.
- `E23_31 d=4 M=6 D=30`: `rel=1 nondeg=30/30 deg{4:30} roots[min=2 mean=2.000 max=2] hit=30/30 rate=1.0000`.

Thus when full-orbit relations do appear, they are nondegenerate, have the expected small degree and small root list (mean about 1.5–2 roots), and contain \(k\) by construction; but they require \(D_{\mathrm{eff}}\gtrsim n\), not a small feature budget.

### 3.2 Restricted public fit: nonzero kernels are overfit

Full table in PART C/D of the output. Representative rows at the largest prefix \(M=46\):

| fixture | \(d\) | \(D\) | \(S\) | held | \(K_{\mathrm{rest}}\) | nondeg pairs | root mean | hit/nondeg | validrels |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| E11_13 | 2 | 138 | 6 | 6 | 12 | 72/72 | 1.097 | 15/72 = 0.2083 | 1* |
| E17_11 | 2 | 138 | 5 | 5 | 10 | 48/50 | 0.979 | 9/48 = 0.1875 | 0 |
| E23_31 | 2 | 138 | 15 | 15 | 30 | 446/450 | 0.879 | 10/446 = 0.0224 | 0 |
| E23_31 | 8 | 414 | 15 | 15 | 120 | 1791/1800 | 0.855 | 49/1791 = 0.0274 | 0 |
| T101 | 2 | 138 | 53 | 53 | 58 | 3074/3074 | 0.998 | 37/3074 = 0.0120 | 0 |
| T101 | 8 | 414 | 53 | 53 | 280 | 14840/14840 | 1.003 | 154/14840 = 0.0104 | 0 |
| T211 | 8 | 414 | 113 | 113 | 220 | 24860/24860 | 1.006 | 126/24860 = 0.0051 | 0 |

\(^*\)The single `E11_13` validating direction exists only because even the smallest dictionary has \(D=18>n=13\), already above full-orbit capacity; it is a capacity artifact, not sub-capacity discovery, and still has \(D=18\gg n^{1/9}=1.33\).

Observed held-out contain-\(k\) rates sit near the chance scale \(1/n\): T101 \(0.0104\text{--}0.0120\) (vs \(1/107=0.0093\)), T211 \(0.0051\) (vs \(1/227=0.0044\)), E23_31 \(0.0224\text{--}0.0274\) (vs \(1/31=0.0323\)). Root-list means are \(\approx1.0\), degrees mostly full \(d\) or \(d-1\) on nondegenerate pairs, and no legitimate non-tiny fixture has any basis relation hitting all held-out targets. When the fit is genuinely overdetermined relative to the half-orbit cap (\(S=D+4\le(n-1)/2\)), the restricted kernel is zero on generic rows (e.g. `T101 d=2 M=6 D=18 S=22 held=84 K_rest=0`; `T211 d=2 M=6 D=18 S=22 held=204 K_rest=0`; `T211 d=2 M=46 D=138 S=113 rank=111 K_rest=0`). Nonzero \(K_{\mathrm{rest}}\) occurs only once \(D>S\) (or \(S\) is capped at half orbit), which is exactly the interpolation/overfit regime. For example `T211 d=4 M=46` has `D=230>S=113`, restricted `K_rest=72`, and held-out hit rate `41/8136=0.0050`, while its full-label kernel is zero (`D_eff=175<226`); the restricted relation is pure overfit absent from the full orbit.

### 3.3 Controls

From PART E (all rows printed in the output):

- **Permuted-label full diagnostic P5:** retains capacity-size kernels and small root lists but contain-\(k\) rates fall to chance — e.g. `T101 d=4`: hit `11/1027=0.0107`; `T211 d=8`: hit `2/1391=0.0014`; `E23_31 d=2`: hit `14/450=0.0311`. This verifies that full-orbit containment of true \(k\) is not label-independent.
- **Permuted-label restricted P1 and altered-RHS P2:** same kernel dimensions as original (or within one rank), hit rates at chance ~\(1/n\); no robust valid relations except the same tiny `E11_13` capacity effect.
- **Random feature dictionary P3:** same qualitative capacity/overfit behavior; e.g. `T101 d=4 M*=46`: `K=177`, hit `84/9381=0.0090`; `T211 d=8 M*=46`: `K=301`, hit `151/34013=0.0044`, `validrels=0`. Random features sometimes change `M_eff` and hence kernel dimension (reported), but never produce precision validation.
- **Generator change \(G'=[2]G\) P4:** fresh restricted fits have the same \(K\) and chance-level validation (e.g. `T211 d=8`: `K=220`, hit `113/24860=0.0045`). For point-only prefixes F1–F3 the exact covariance check `c'_{j,l}=2^j c_{j,l}` passes (`OK`) wherever a full-label relation exists (all E11/E17/E23 rows, and T101 d=8 with \(M^\star=24\le\) F3; T101 d=2,3,4 and T211 d=8 use F4 so covariance is `n/a` because \(P+G\) changes with \(G\)). No old-label relation is expected to transfer without the scalar rescaling; fresh fits confirm no hidden low-complexity relation.
- **Planted positive control:** on T101 and T211, for every \(d\in\{2,3,4,8\}\), the synthetic dictionary has `K=1`, `planted_in_kernel=True`, `planted_in_fitspan=True`, and held-out validation `hit=100%`, with root-list sizes exactly \(\gcd(d,n-1)\) (`d=2:2`, `d=3:1`, `d=4:2`, `d=8:2` on both curves) and degree \(d\) on every held-out target. Example T211 \(d=8\): `D=18, S=22, held=204, K=1, hit=204/204, roots[min=2 mean=2 max=2]`. Fresh \(G'=2G\) planted fits also give `K=1` and 100% held-out hits. On the tiny fixtures the synthetic kernel has extra dimension when \(D\) approaches/exceeds \(n\), but the planted relation is always in the kernel/span, always nondegenerate, and itself hits 100% on all held-out targets. The positive control therefore shows the fit → membership → specialization → validation pipeline is sound and can detect a genuine low-complexity implicit relation; the legitimate dictionaries simply do not contain one at affordable size.

## 4. Cost accounting, budget, and no hidden scan/oracle

For a public attempt with feature dimension \(M\), degree \(d\), sample count \(S\), \(D=(d+1)M\):
\[
T=C_{\mathrm{features}}+O(SD)+C_{\mathrm{kernel}}+C_{\mathrm{root}}(d,b)+O(d\,\mathrm{poly}(b)).
\]
- \(C_{\mathrm{features}}\): evaluating \(M\) features at one public point costs \(O(M\log n)\) field/group operations (point additions/doublings for \(2P,P+G\)); over \(S\) samples plus the target/held-out evaluations.
- \(O(SD)\): building the \(S\times D\) evaluation matrix over \(\mathbb F_n\).
- \(C_{\mathrm{kernel}}\): exact dense elimination is \(O(\min(S,D)^2\max(S,D))\le O(D^3)\) for \(S\asymp D\) (worst-case dense \(O(D^3)\)).
- \(C_{\mathrm{root}}(d,b)\): production finite-field root extraction (gcd with \(Z^n-Z\), equal-degree factorization), polynomial in \(d,b\); the toy's \(O(nd)\) evaluation is only an exact small-\(n\) substitute.
- \(O(d\,\mathrm{poly}(b))\): coefficient specialization and root list output.

**Affordable dense region:** \(D\le n^{1/9+o(1)}\), because \(D^3\) elimination must fit in \(n^{1/3+o(1)}\) total work. At the toy sizes \(n\le227\), \(n^{1/9}\le1.827\), so even the smallest tested matrix \(D=3\) (and every dictionary prefix \(D\ge18\)) exceeds the asymptotic dense budget. Every first full-label relation has \(D_{\mathrm{first}}\) at least \(7.66\times\) larger than \(n^{1/9}\) (smallest ratio `E17_11 d=4`: \(10/1.305=7.66\)); all have \(D_{\mathrm{eff}}\sim n\gg n^{1/9}\), with `D_first^9/n` between \(\sim10^{10}\) and \(\sim10^{20}\). Thus the stopping rule triggers immediately: no candidate lies in the affordable region, and the only capacities where informative relations exist require \(D\sim n\) (full-label interpolation).

**Public discovery cost and no hidden scan/oracle:** the restricted fit sees only \(S\) public scalar multiples \((i,[i]G)\) and target points; it does not enumerate the full orbit, does not use the target scalar \(k\) to build or select a relation, and does not use a discrete-log oracle. Full-label rows are computed only in the explicitly labelled PART A/B diagnostic and the labelled P5 control, which are existence/diagnosis measurements, not production discovery. The planted control uses \(i^d\) by construction and is explicitly labelled synthetic, not a public feature. The final root test checks whether true \(k\) is in the computed root list; that check is validation, not used in fitting.

## 5. Caveats and scope

1. **Finite feature family only.** This falsifies the specific 46-feature dictionary (coordinate monomials, mixed \(p\to n\) quotient/remainder, limbs/products, bounded-degree \(P,2P,P+G\) monomials) at \(d=2,3,4,8\) on five prime-order toys. It does not prove that no algebraic correspondence exists in some much larger/unforeseen public feature space.
2. **Toy sizes are tiny and below the asymptotic budget regime.** \(D\sim n\) at \(n\le227\) is far below cryptographic sizes, but the purpose here is exact falsification at small scale and measurement of the capacity threshold; no asymptotic algorithmic claim is made.
3. **Feature nullity is real and reported.** On T101/T211, the 46-feature table has rank 37 on the orbit (9 orbit-null feature directions); on small fixtures rank is capped by \(n-1\). All kernel dimensions are reported both before (`M`, nominal `D`) and after (`M_eff`, `D_eff`, `feat_null`) removing orbit/training-null relations.
4. **Small-fixture saturation.** `E11_13` and `E17_11` already have \(D_{\mathrm{first}}\ge n-1\) at the smallest dictionary/degree combinations; `E11_13` has one capacity-validating restricted basis direction at \(D=18>n=13\). This is not low-\(D\) discovery and not within budget; it is explicitly flagged.
5. **Root extraction in toys is exact brute force over \(\mathbb F_n\), not the production algorithm.** It is used only to obtain exact root lists/contains-\(k\) flags for small \(n\); the production cost assumes standard polynomial-time finite-field root finding.
6. **Positive control is synthetic.** The planted \(\psi(P_i)=i^d\) dictionary uses the hidden scalar index to define its planted feature, so it validates the pipeline (kernel membership, specialization, held-out recovery) but is not a candidate ECDLP feature dictionary.
7. **No ECDLP or \(O(n^{1/3})\) claim.** This is a negative bounded study of implicit algebraic list recovery in characteristic \(n\); it neither solves ECDLP nor claims a sub-cubic-root algorithm. The generator-change covariance check applies only to point-only prefixes F1–F3; F4 depends on \(G\) through \(P+G\) and is tested by fresh fits only.

## 6. Deliverables

- `IMPLICIT_LIST_RECOVERY_OPTION.md` (this file)
- `implicit_list_recovery_toy.py` (exact deterministic toy)
- `implicit_list_recovery_output.txt` (full saved output: command, runtime, fixtures, feature definitions/counts, full-label and restricted kernel dimensions, specialized degree/root-list/contains-\(k\) statistics, controls, planted positive control, budget audit)

## Audit note (`IMPLICIT_LIST_RECOVERY_AUDIT.md`, negative/stopped bounded verdict stands; key analysis correction)

Rerun611 lines identical except runtime~5.5-5.8s; features/counts/matrix/formulas/
full-label thresholds/root stats/controls/planted correct; no leakage in
restricted kernel (no heldout rows/labels/full orbit). Key corrections:
1. Basis-vector failure != no robust relation in restricted kernel. At sample-
   capped large-M fits where D_eff>=n-1, restricted kernel contains full-orbit
   relation subspace as linear combination. Explicit combinations give100%
   heldout hits T101 d2/d4/d8 M46,T101 d8 M24,T211 d8 M35/M46 while validrel=0.
   E11 only case canonical basis vector happens to align. Need follow-up analysis
   of informative subspace/heldout hit combinations.
2. Typo T211 d4 M46 D_eff=185 not175(Markdown/script/Log197).
3. D_eff=n-1 equality occurs four rows(E11 d2,E17 d4,E23 d2,E23 d4) not two.
4. E11 artifact wording: one validating basis direction for all d=2,3,4,8 at
   prefix fits, not just single D18. P1/P2 validrel0; only original/P4 retain.
5. Planted control extra kernel dims caused by D>S(e.g. E23 d8 D18<n31), not D
   approaching n; Psi_alt identical Psi so fresh G'=2G planted not independent.
6. F2 on p<n fixtures q_u=0,q_u c_u=0,s_u F1-linear so F2 adds only c_x,c_y
   (2 effective); M_eff/feat_null correct but prose clarify.
7. Restricted degrees/rates "mostly full d or d-1" fails d8 restricted rows;
   quoted ranges selective/output ranges inaccurate. D>S necessary not sufficient
   for nonzero restricted kernel (six rows D>S,K0); use D_tr>S.
No O(n^(1/3))/ECDLP claim. Follow-up launched to fix restricted-kernel heldout
subspace analysis and regenerate artifacts.

## Restricted-kernel fix note (`IMPLICIT_LIST_RECOVERY_FIX_NOTE.md`; negative stands on discovery cost, not absence of robust relations)

Fixed script/output now solve held-out-hit subspace H alpha=0, hitdim=K_rest-
rank(H), with explicit combinations. All six audit counterexamples reproduce
canonical validrel0 but100% heldout hits: T101 d2 M46 D_tr111 K58 hitdim5
53/53; d4 M46 185/132/79 53/53; d8 M46 333/280/227 53/53; d8 M24 135/82/29
53/53; T211 d8 M35 234/121/8 113/113; d8 M46 333/220/107 113/113. Also five
more rows T101 d2 M45 hitdim2,d3 M36 2,d3 M46 42,d4 M31 4,d8 M20 2 all100%.
Across77 K_rest>0 rows,67 hitdim>0; all positive rows have D_tr>=n-1 (four tiny
equality rows rank-deficient n-2), all10 rows D_tr<n-1 hitdim0. High-hit
combinations only at capacity D_tr~n>>n^(1/9), not affordable discovery.
Other fixes applied: T211 d4 M46 D_eff185 not175; four equality rows; E11 artifact
all prefixes/d; planted extra dims D>S and Psi_alt duplicate; F2 effective2
features(p<n)/4(E17_11)/full rank37; ranges/degrees; restricted kernel condition
D_tr=(d+1)M_tr>S necessary not sufficient; verdict rests D_eff~n vs n^(1/9).
Rerun deterministic, output611->785 lines(+174,217 insert/43 replace excl runtime),
core numeric blocks unchanged, RREF786->864,runtime6.275s; SHA256
0775825707fcf01b8d7fa6851fc8d366c2afcc6edf4ded29200dcf23adfa4c7f. No O(n^(1/3))/
ECDLP claim.

## Fix audit note (`IMPLICIT_LIST_RECOVERY_FIX_AUDIT.md`; fix adequate, negative stands)

Independent pure-Python implementation reproduced PART C2 claims: T101 d2 M46
D_tr111 K58 rankH53 hitdim5 rank_all106 alpha0 hits53/53; d4/d8 M46 hitdim79/
227 hit53/53; T211 d8 M35 234/121/113/8 rank_all226 hits113/113; T101 d8 M24
hitdim29 53/53; D_tr<n-1 rows hitdim0; equality row E23 d4 M6 rank_all29=n-2
hitdim1; counts77/67/4/10; all11 alpha0 match. Other fixes verified D185, four
equality rows,E11 wording,Psi duplicate,F2 ranks2/4/37, ranges; 785 lines/SHA
match,diff217 insert/43 replace,RREF+78,core unchanged,no leakage. Caveat: PART
C2 H built from held targets/labels so 100% hit is algebraic existence on same
targets not independent out-of-sample validation. Remaining corrections:
1. Logic inversion: D_tr=(d+1)M_tr>S stated "necessary, not sufficient" is
   actually sufficient (rank(A_train)<=S implies K_rest>=D_tr-S>0), necessary only
   under full column-rank/generic; synthetic planted E11 d2 D_tr=S=6,K1 is
   counterexample to necessity. Nominal D>S neither.
2. "hitdim>0 requires D_tr>=n-1"/"genuine full-orbit relation requires D_eff~n"
   empirical for 77 tested legitimate fits, not universal (planted D_tr6<n-1).
3. Tiny E17/E11 d8 first-M degree distributions spread, "only first full-label
   relations concentrate near d" overbroad; stale175/two-cases/no-robust prose
   remains in original Option/Log despite appended notes. Negative still rests
   discovery deficit D_eff~n vs D<=n^(1/9). No O(n^(1/3))/ECDLP claim.
