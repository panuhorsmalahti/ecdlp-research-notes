# Independent adversarial audit of `GLV_SQRT6_RECHECK.md`

**Deliverables:** this file, `glv_sqrt6_audit_check.py`, `glv_sqrt6_audit_output.txt`. No existing file was modified.

**Sources checked:** `GLV_SQRT6_RECHECK.md`; `glv_sqrt6_recheck_toy.py` and its output (rerun); Zhang official TeX `nets.tex`, `search.tex`, `tate.tex`, `arithmetic.tex`, `shells.tex`, `windows.tex`, `lifting.tex`, `cost.tex`; `PAPER_HILLCLIMB_IMPROVEMENTS.md`; `MACHINEFI_SQRT6_AUDIT.md`; `RESEARCH_LOG.md` §§296, 304, 323.

---

## 0. Bottom line

| Item | Audit verdict |
|---|---|
| CM algebra for ordinary `j=0`, `p≡1 mod 3`, and `j=1728`, `p≡1 mod 4`, over `F_p` | **Correct**, with one important orientation correction: use the differential condition `A+B beta ≡ 0 mod p` (for `phi^*(omega)=beta omega`), not a single-point annihilation test in general. |
| Rank-2 and dependent rank-4 elliptic-net covariance and generalized Ward gate support | **Correct and verified.** Exhaustive finite checks on 7 rank-2 cases and 7 dependent rank-4 cases (plus reversed chain orders) found zero extra zeros, zero missed solutions, zero intermediate vanishings at solutions, and finite nonzero `v=0` quotient limits. No counterexample found. |
| Ward matrix-chain telescope with pure `I`/`J` increments | **Correct** for arbitrary order, negative odd digits, and even-digit splitting. Signs, `W_{dJv}=M_J(dv)W_{dv}`, and scalar `C` factorizations check out. |
| `h_1 <= d/2+O(1)` with `d=ceil sqrt(24 n / ceil log_2 n)` | **Correct**, via `m <= ceil((n-1)/(2 log_2 Y)) <= ceil(d/2)` and `log_2 Y >= n/d`. |
| All `Y` powers / frequencies / node counts / hidden `D_*` factors / memory unchanged | **Correct.** `h_0=O(d)` is unchanged in leading order; rank 4, `M_J` fixed bases, and extra column families are constant/polynomial factors hidden in `D_*`. |
| `T <= D_*(Y^10 + Y^6 n^{d/4})`, optimum `sqrt(6)` | **Valid for the special `j=0` / `j=1728` family after the corrections below.** Both `j=0` and `j=1728` satisfy the needed conditions; `secp256k1` is in the `j=0` core. |
| Two-coordinate GLV search box `(u,v)` in §4.2 Step 4 of the recheck | **Not proved as written.** Unique isolation of a 2D digit box modulo the GLV kernel lattice is not established and can fail for naive half/half digit splits. This is **unnecessary**: use the ordinary scalar Zhang index `v=(x,0,-1,0)` on rank-4 paired columns. This fixes the gap without changing any cost exponent. |
| Toy script | Reruns with `ALL TOY ASSERTIONS PASSED`; its rank-4 orientation is correct, but its **rank-2 claim `pi=-1+2phi` is the wrong (conjugate/Verschiebung) orientation**. The toy gate still passes because its point has order 6 dividing `p-1` and the chosen annihilator is separable. |
| General fixed-CM `D_0>1` extension | **Conditional / not established here.** The clean verified core is `j=0` and `j=1728` (degree-1 automorphisms). |
| Publication readiness | Core special-family theorem is mathematically sound after the correction to scalar search index and orientation, and after making admissibility/exceptions explicit. Not ready as written because of the rank-2 Frobenius mislabel and the unproved two-coordinate isolation claim. No generic-curve, practical, or `O(n^{1/3})` claim follows. |

---

## 1. Exact CM algebra

### 1.1 `j=0`: `E: y^2=x^3+b`, `b != 0`, `p>3`, `p≡1 mod 3`

Let `beta in F_p` satisfy `beta^2+beta+1=0`, and `phi(x,y)=(beta x,y)`. Then `phi` is an automorphism of order 3 with `phi^2+phi+1=0` in `End(E)` and `phi^*(omega)=beta omega` for `omega=dx/(2y)`.

Because `phi` is defined over `F_p`, the subring `Z[phi] ≅ Z[omega_E]` is the maximal order of `Q(sqrt(-3))`. Every geometric endomorphism of an ordinary elliptic curve lies in an order of `Q(sqrt(-3))`; an order containing the maximal order is the maximal order. Hence
\[
\operatorname{End}_{\overline{\mathbb F}_p}(E)=\operatorname{End}_{\mathbb F_p}(E)=\mathbb Z[\phi].
\]
Since `p≡1 mod 3`, `p` splits, `j=0` is ordinary, and indeed `p != 3` excludes supersingularity.

Write
\[
\pi_p=A+B\phi,\qquad A,B\in\mathbb Z.
\]
Then
\[
N(\pi_p)=A^2-AB+B^2=p,\qquad \operatorname{Tr}(\pi_p)=2A-B=t=p+1-\#E(\mathbb F_p).
\]
Equivalently `3B^2=4p-t^2`, `B=±sqrt((4p-t^2)/3)`, `A=(t+B)/2`. The two signs are the two conjugates.

**Orientation correction.** The conjugate that is the actual `p`-power Frobenius is characterized by
\[
\pi_p^*\omega=0\quad\Longleftrightarrow\quad A+B\beta\equiv 0\pmod p.
\]
This is deterministic polynomial-bit arithmetic and unique: both signs would give `A+B beta ≡ A-B-B beta ≡0`, forcing `B(beta-beta^2)≡0`, impossible because `0<B^2<p`. The point test `[A]P+[B]phi(P)=O` is valid only when the order of `P` does not make both conjugates vanish (for example, when `r` divides `p-1` on a non-prime-order block, both `pi-1` and the conjugate `V-1` can kill `P`). The differential test avoids that ambiguity. In the odd prime-order block with `r≈p`, the point test is normally unique, but the differential test is the clean hypothesis.

For `J` acting on coefficient pairs `(u,v)` representing `u+v phi`,
\[
\phi(u+v\phi)=u\phi+v\phi^2=-v+(u-v)\phi,
\qquad J(u,v)=(-v,u-v),
\]
so `J^2+J+I=0`. With `T=(A-1)I+BJ`, one has
\[
R_{Tv}=(\pi_p-1)(R_v)=O\qquad\text{for every }v\text{ with all }R_j\in E(\mathbb F_p).
\]
The endomorphism `alpha_0=pi_p-1` kills all `F_p`-rational points, `N(alpha_0)=\#E(F_p)`, and
\[
(\pi_p-1)^*\omega=-\omega,
\]
so `alpha_0` is separable. Also
\[
|A|,|B|\le \sqrt{2p}\quad(\text{since }A^2-AB+B^2\ge(A^2+B^2)/2),
\]
hence `max(|A-1|,|B|) < 2^{(n-1)/2}` for `n=3+ceil log_2 p` and `p>=5` (verified numerically on the test curves and `secp256k1`).

### 1.2 `j=1728`: `E: y^2=x^3+a x`, `a != 0`, `p>3`, `p≡1 mod 4`

Let `i in F_p` satisfy `i^2=-1`, and `phi(x,y)=(-x,i y)`. Then `phi^2=-1`, `phi^*(omega)=i omega`, and `End(E)=Z[i]` because `Z[i]` is maximal and `phi` is `F_p`-rational. Write `pi_p=A+B phi`. Then
\[
A^2+B^2=p,\qquad \operatorname{Tr}(\pi_p)=2A=t,
\]
and orientation is again `A+B i ≡0 mod p`. On coefficient pairs `phi(u+v phi)=-v+u phi`, so `J(u,v)=(-v,u)` and `J^2+I=0`. The same proof applies with `T=(A-1)I+BJ`, `(pi_p-1)^*omega=-omega` separable.

### 1.3 Independent exact checks performed

`glv_sqrt6_audit_check.py` verifies on `j=0` curves at `p=7,13,19,31` and `j=1728` curves at `p=5,13,17`:

* `beta^2+beta+1=0` or `i^2=-1`; norm/trace equations; unique differential orientation; conjugate differential nonzero; `J^2+J+I=0` (or `J^2+I=0`); `det(T)=#E(F_p)`; differential `T^*omega=-omega`.
* `T` annihilates **every affine point** of `E(F_p)`, not only the selected columns (orders `10,12,13,19,20,43` in the test set).
* `secp256k1`: with the corrected unit factor `pi_p-1=phi^2(m_0+m_1 phi)`, i.e. `pi=(m_1-m_0+1)+(-m_0)phi`, exact integer norm `p`, trace `t`, and `A+B beta≡0 mod p` hold; coefficients have 129 and 128 bits (`n=259`, `n/2=129.5`).

---

## 2. Generalized elliptic-net gate: support on rank `s>=2`

### 2.1 Identities and signs

Zhang's change-of-variables identity (`search.tex` (4.4)) gives, for a matrix `T` with columns `t_j`,
\[
W_{Tv}(R)=\mathcal J_T(v)\,W_v(R'),\qquad
\mathcal J_T(v)=\prod_j W_{t_j}^{A_j(v)}\prod_{i<j}W_{t_i+t_j}^{v_iv_j},
\]
where `A_j(v)=2v_j^2-v_j sum_i v_i`, and `R'_j=[t_j]\cdot R` is the new column point.

For the degree-1 automorphism `phi` with differential `beta`, the Stange/Zhang sigma identity gives
\[
W_v(\phi(R))=\beta^{1-D_v}W_v(R),\qquad
D_v=\sum_j A_j(v)+\sum_{i<j}v_iv_j.
\]
Taking `T=J` (block diagonal on paired columns `(P,phi(P),Q,phi(Q))`), the new columns are `phi(R_j)`, so
\[
W_{Jv}(R)=M_J(v)W_v(R),\qquad
M_J(v)=\mathcal J_J(v)\,\beta^{1-D_v}.
\]
`M_J(v)` is a product of fixed bases `W_{t_j}`, `W_{t_i+t_j}` to integer quadratic exponents and `beta` to `1-D_v`. For rank 2 there are 3 bases; for rank 4 there are 10 bases. They are nonzero under the small-relation admissibility exclusions (see §4.4).

Ward's identity (`nets.tex` (3.5)) for `p_h=W_{T_hv+e}^2`, `q_h=W_{T_hv+2e}W_{T_hv}`, and `Delta_h=T_{h+1}-T_h` gives, for either sign of any entry in `Delta_h`,
\[
q_{h+1}p_h-q_hp_{h+1}=W_{\Delta_h v}W_{(T_{h+1}+T_h)v+2e}.
\]
Because `W_{-w}=-W_w`, negative increments contribute the matching sign; the telescoping identity is independent of the order of increments. Summation over `h=0,...,t-1` gives
\[
\sum_{h<t}W_{\Delta_h v}W_{(T_{h+1}+T_h)v+2e}
 \prod_{j\ne h,h+1}p_j
 =W_{T_tv+2e}W_{T_tv}\prod_{j=1}^{t-1}p_j.
\]
For `Delta_h=d_h I`: `W_{d_hv}=W_v C_{|d_h|,v}` (sign for negative `d_h`). For `Delta_h=d_h J`:
\[
W_{d_hJv}=M_J(d_hv)W_{d_hv}=M_J(d_hv)W_vC_{|d_h|,v}.
\]
Dividing by `W_v` in the fraction field yields the regular identity
\[
\Omega_{\mathrm{CM}}(v)=
\sum_{h<t}\Gamma_h(v)C_{|d_h|,v}W_{(T_{h+1}+T_h)v+2e}
 \prod_{j\ne h,h+1}p_j
 =\frac{W_{T_tv}}{W_v}W_{T_tv+2e}\prod_{j=1}^{t-1}p_j,
\tag{2.1}
\]
where `Gamma_h=1` or `M_J(d_hv)`. This is exactly the identity implemented in the toy and in the audit script, with signs `sgn(d_h)` included.

### 2.2 Support proof

Let `T_t=T=(A-1)I+BJ` and `alpha_0=pi_p-1`.

* **Non-solution `R_v != O`:** `R_{Tv}=alpha_0(R_v)=O`, so `W_{Tv}=0`; since `W_v != 0`, the right side of (2.1) is zero, hence `Omega_CM(v)=0`. This holds even if some intermediate `p_j` vanishes.
* **Solution `R_v=O`:** `W_v=0` and `W_{Tv}=0`. At a solution, `R_{T_hv}=(a_h+b_h phi)(R_v)=O`, hence `R_{T_hv+e}=P != O` and `p_h != 0` (not necessarily equal to 1: the index has a kernel relation added, so `W_{T_hv+e}` need not equal `W_e=1`, but it is nonzero by the net zero criterion). Also `R_{Tv+2e}=O+2P=2P != O` for `P` not of order 2 (Zhang's odd block), so `W_{Tv+2e} != 0`.
* **Quotient at a solution:** `W_v` and `W_{Tv}` vanish simply along the generic locus `R_v=O` when the vector `v` is not identically zero mod `p`; `alpha_0` is separable with derivative `-1` at `O`, so `R_{Tv}` is a local parameter linearly equivalent to `-R_v`. Thus `W_{Tv}/W_v` has a finite nonzero limit. At `v=0` the identity gives
  \[
  \Omega_{\mathrm{CM}}(0)=Z_1\,((A-1)+B\beta)=-Z_1\ne 0,
  \]
  exactly the differential of `pi_p-1`. (The audit checks this on all test curves: e.g. `j=0 p=13` gives `Omega(0)=5`, `Z_1=8`, `-Z_1=5 mod 13`.)
* In the nontrivial odd block, `p \nmid \#E(F_p)`: if `p|\#E`, Hasse forces `\#E=p` (trace 1), so removing the `p`-primary component leaves the trivial block. Thus `T` is invertible mod `p`, and no relevant `v` or `T v` becomes entirely `0 mod p`.

Therefore
\[
\boxed{\ \Omega_{\mathrm{CM}}(v)\ne 0 \iff R_v=O\ }
\]
on the admissible open set (distinct `x`-coordinates, nonzero ordinates, nonzero fixed `M_J` bases).

### 2.3 Exhaustive independent finite checks (no counterexample found)

The audit script does not rely on the toy's selected 10 vectors. It constructs the net directly from `nets.tex` Lemma 3.1 and checks every vector in grids:

| Test family | Curves | Covariance `W_{Jv}=M_JW_v` | Zero equivalence `W_v=0 iff R_v=O` | Gate support `Omega_CM!=0 iff R_v=O` |
|---|---|---:|---:|---:|
| Rank 2 paired `(P,phi(P))` | `j=0`: `p=7(ord13),13(ord19),19(ord13),31(ord43)`; `j=1728`: `p=5(ord5),13(ord5),17(ord5)` | 7×81 vectors exact | 7×120 nonzero vectors; 8,6,8,0,24,24,24 solutions | 7×81 vectors; 7,3,7,1,17,17,17 solutions |
| Rank 4 paired `(P,phi(P),Q,phi(Q))`, `Q=2P` | `j=0`: `p=7,13,19,31`; `j=1728`: `p=5,13,17` | 7×625 vectors exact | `p!=31`: 6×2400 vectors; `p=31`: 624 vectors; 924 solutions total | 7×625 = 4375 vectors; 297 solutions, 0 failures |
| Reversed/negative chain orders | rank 2 `j=0 p=13`; rank 4 `j=0 p=13` | exact | exact | 0 failures |

Specific adversarial checks:

* **Dependent rank-4 columns:** In every rank-4 test the four columns lie in a cyclic group (orders 5, 10, 13, 19, 43), so the kernel `Z^4 -> E(F_p)` has rank 3 and many nonzero relation vectors. The grids contain thousands of such relations; `W_v=0` still matched `R_v=O` exactly, with no extra net zeros or degeneracies.
* **Intermediate `p_j`:** At every gate solution in all grids, no intermediate `W_{T_hv+e}` vanished. The audit checks this directly.
* **Signs/order/even digits:** The endpoint coefficients include negative values and even digits split into odd summands; reversing the whole step list preserves the support. (Example `T=(-5,-3)` at `Y=3` yields steps `[I:-1@0, I:-1@0, I:-1@1, J:-1@1]`, exercising `C_3`; reversal passed.)
* **Scalar search slice:** Because every test chose `Q=2P`, the vectors `(2,0,-1,0)` are solutions and `(1,0,-1,0)` are non-solutions on one 4-column layout. All were classified correctly; for example `j=0 p=13`: `Omega(2,0,-1,0)=12 !=0`, `Omega(1,0,-1,0)=0`.

**No explicit counterexample to the rank-`s` support statement was found.**

---

## 3. Matrix-chain telescope and cost derivation

### 3.1 Pure `I`/`J` base-`Y` steps and `h_1`

Let `T=(A-1)I+BJ`. Expand `A-1` and `B` in base `Y` (`Y=B_rad^g` is odd):
\[
A-1=\sum_{j<m} a_jY^j,\qquad B=\sum_{j<m} b_jY^j,\qquad 0\le a_j,b_j<Y.
\]
Split each nonzero even digit `c` into `(c-1)+1` (both positive odd), and attach signs for negative coefficients. Every step has increment `d_h I` or `d_h J`, with `d_h=±cY^j`, `c` odd `<Y`. Then:

* Each coefficient has at most `2m` terms after splitting; two coefficients give at most `t<=4m` steps.
* Each chain term has
  \[
  h_0\le 2t-1\le 8m-1\le 4d+O(1)
  \]
  ordinary nets, the same leading `O(d)` bound as Zhang's `h0<=4d-1`.
* Using `C_{cY^j,v}=C_{c,Y^jv}\prod_{\ell<j}C_{Y,Y^\ell v}` (`search.tex` (4.5)), and noting `c=1` costs nothing,
  \[
  C_{|d_h|,v}\ \text{has at most}\ j+1\le m\ \text{small quotient factors } C_{b,w},\ b\le Y.
  \]
* Therefore per expression (chain summand)
  \[
  h_1\le m=\left\lceil\frac{\log_2\max(|A-1|,|B|)}{\log_2Y}\right\rceil.
  \]

Now bound `m`. Since `B_rad^a>2^n` (as `2 ceil(n/(2a)) >= n/a` and `B_rad=2^{ceil(n/(2a))}`),
\[
\log_2Y=g\log_2B_{\rm rad}\ge g\frac{n}{a}=\frac{gd}{d}\frac{n}{a}\ge\frac nd
\]
because `gd>=a` (`g=ceil(a/d)`). Also `max(|A-1|,|B|)<=2√p` for `p>=5`, so with `log_2 p<=n-3`,
\[
\log_2\max(|A-1|,|B|)\le 1+\frac{n-3}{2}=\frac{n-1}{2}.
\]
Hence
\[
m\le \left\lceil\frac{(n-1)/2}{\log_2Y}\right\rceil
 \le \left\lceil\frac{d(n-1)}{2n}\right\rceil
 \le \left\lceil\frac d2\right\rceil.
\]
Thus
\[
\boxed{\ h_1\le \left\lceil d/2\right\rceil\le d/2+\tfrac12\ }.
\]
The exact inequality is stronger than the recheck's `d/2+O(1)` and also holds in the finite-size regime `d>a`, where `g=1` and `log_2Y` is even larger than `n/d`.

### 3.2 `M_J` external factors fit Zhang's normal form

For a `J`-step, `W_{dJv}/W_v=M_J(dv)C_{|d|,v}`. `M_J(dv)` is a product of fixed nonzero field elements `W_{t_j}(R)`, `W_{t_i+t_j}(R)` and `beta`, each raised to an integer-valued polynomial of degree `<=2` in the sphere variables. In Zhang's normal form (`search.tex` (4.6)) external factors are `prod_rho c_rho^{Q_rho(x)}` with `c_rho in F_p^×`, `Q_rho` integer-valued of degree `<=2`. This is exactly the allowed class. Regrouping all `Q_rho` in the integral quadratic basis `{1, x_i, binom(x_i,2), x_i x_j}` collapses the external product to `O(s^2)` fixed bases with bounded linear/quadratic monomial exponents; hence it does not add quotient-interval factors (`h_1` unaffected), and the lifting construction (`J_0=C^2+1`, positive/negative unit powers) applies as in `lifting.tex`. The number of external bases and coefficients is polynomial in `n`, hidden in `D_*`.

For rank 2 there are 3 fixed `M_J` bases; for rank 4 there are 10. After Zhang's column-change step to `O(a+gd)` columns, additional Jacobian bases appear; they are likewise fixed field elements raised to quadratic exponents. Even though the final number of columns is `4` times the scalar/rank-2 count (constant factor), `s=O(a+gd)=O(sqrt n)`, so `O(s^2)` bases remain polynomial in `n` and are hidden in `D_*`. No new `Y` power or leading factor arises.

### 3.3 Column-change, norms, and Zhang parameter bounds

Using Zhang's column-change trick with base-`B_rad` columns `B_rad^p e_k` (for the needed original coordinates; constant 4 instead of 1/2), one represents every affine index in the sphere as a linear convolution of fixed endpoint coefficients and digit variables without carries.

* The fixed endpoints `T_h v_0` and matrix action coefficients have magnitude `O(sqrt p)`, whose base-`B_rad` expansions have `O(a/2)` digits each `<B_rad`; they are **not** expanded as a factor `Y` per place.
* Consequently the new column index norm obeys `H_W <= D_*` (certainly `<=Y D_*`), and quotient indices obey `H_C <= D_*`, matching Zhang's bounds `H_W<=Y D_*`, `H_C<=D_*`. No leading growth in the Gaussian dimension or interval lengths occurs.
* `e_0=h_0H_W^2+(H_C+2)^2 sum_{nu=1}^{h_1}b_nu^2` remains `D_*Y^2`; hence `K<=D_*Y^2`, interpolation nodes `N<=D_*Y^2`, live space `D_*Y^2` bits, frequency tuples `<=D_*Y^4`, and local interval scale product `<= (log L)^{h_1}` with `log_2 L=O(X_n)`.
* `h_1<=d/2+1/2` gives per-tuple cost
  \[
  (C X_n)^{h_1}n^{O(1)}
  = n^{d/4}\cdot(\log_2n)^{d/4}\cdot n^{O(1)}\cdot(C X_n)^{O(1)}
  = n^{d/4}D_*,
  \]
  because `(\log_2 n)^{d/4}=2^{O(d\log\log n)}=2^{o(\sqrt n)}` and `X_n=O(n)`.
* Therefore all stage bounds (`cost.tex` Lemmas 10.1–10.4) keep the same leading `Y` powers:
  \[
  G\le D_*Y^8,\quad S\le D_*Y^2,\quad N_0\le D_*Y^2,\quad
  L_0\le D_*Y^4n^{d/4},\quad S_0\le D_*,
  \]
  and
  \[
  \boxed{\ T\le D_*(Y^{10}+Y^6n^{d/4})\ }.
  \]

### 3.4 Parameters and optimization

Choose
\[
d=\left\lceil\sqrt{\frac{24n}{\lceil\log_2 n\rceil}}\right\rceil,\quad
a=\lceil\sqrt n\rceil,\quad g=\lceil a/d\rceil,\quad
B_{\rm rad}=2^{\lceil n/(2a)\rceil},\quad Y=B_{\rm rad}^g.
\]
Then `gd>=a`, `gd<a+d`, `Y^d>=B_rad^a>2^n`, `B_rad` odd, and
\[
\log_2Y=\frac nd+O(\sqrt n)=X_n\left(\frac1{\sqrt{24}}+o(1)\right),
\qquad X_n=\sqrt{n\log_2n}.
\]
At `\alpha=\sqrt{24}`,
\[
\frac{\log_2T}{X_n}\le
\max\left\{\frac{10}{\sqrt{24}},\frac6{\sqrt{24}}+\frac{\sqrt{24}}4\right\}
=\max\{2.04124\ldots,\ 2.44949\ldots\}=\sqrt6.
\]
The outer `Y^{10}` term is strictly inactive (`10/√24 < √6`, normalized slack `≈0.40825`). For general `d~alpha sqrt(n/log n)`, the objective is `max(10/alpha, 6/alpha+alpha/4)` with unique minimum `sqrt6` at `alpha=sqrt24`. This part of the recheck is arithmetically correct. For finite `n` (including `n=256,4099,16384`), `d>a` can occur, `g=1`, but `gd>=a` and the bound `h_1<=ceil(d/2)` still hold; rounding only changes hidden factors.

---

## 4. Defects and gaps in the recheck, and required corrections

These do not destroy the core theorem, but must be fixed before publication.

### 4.1 Toy rank-2 orientation claim is false

In `glv_sqrt6_recheck_toy.py`, `E:y^2=x^3+1` over `F_7`, `beta=2` (since `2^2+2+1=7≡0`), the script says `pi=-1+2 phi`. But
\[
A+B\beta=-1+2\cdot2=3\not\equiv0\pmod7,
\]
so this is not the `F_7`-Frobenius. The actual Frobenius is `pi=-3-2 phi` (since `-3-2·2=-7≡0`). The toy's `T=-2I+2J` is `(V-1)` where `V=-1+2phi` is the conjugate/Verschiebung; it has differential `2 != 0` (separable) and annihilates the toy points only because `P=(1,3)` has order `6` and `6 | (7-1)`, so `V` acts as `[p]=[7]=[1]` on `<P>`. Its gate checks are therefore algebraically valid for a separable rational annihilator, but they do **not** test Frobenius orientation. The toy rank-4 case `p=13, beta=3, pi=-4-3phi` has `-4-3·3=-13≡0`, so it is correctly oriented.

### 4.2 Orientation by a single point test is not generally valid

The recheck's "choose the conjugate that satisfies `[A]P+B phi(P)=O` on one point" can fail to distinguish the conjugates when `ord(P) | (p-1)` (as in the toy rank-2 example). The differential condition `A+B beta≡0 mod p` is unique and deterministic in all cases. State that as the orientation rule in the theorem, and use the point test only as an optional consistency check under an explicit order hypothesis.

### 4.3 Two-coordinate `(u,v)` search box: unproved unique isolation (easy fix)

The recheck's §4.2 Step 4 says the "two-coordinate search box `(u,v)`" is encoded by total digit dimension `k_0<=a` and claims coverage/unique isolation exactly as in Zhang. This does not follow from Zhang's one-dimensional isolation. The GLV kernel lattice
\[
L_{\rm GLV}=\{(u,v)\in\mathbb Z^2:u+v\lambda\equiv0\pmod r\}
\]
has covolume `r` and shortest vector typically of size `≈sqrt r`. A digit box with `k_u+k_v<=a` and `B^{k_u+k_v}>2^n` has sides whose size can be comparable to or larger than `lambda_1(L_GLV)`. For example, on `secp256k1`, `B^8≈2^128`, while `lambda_1(L_GLV)≈2^127.866`; a `k_u=k_v=8` box has coordinate widths `2^128` and diameter `≈2^128.5 > lambda_1`, so a naive box/sphere need not contain at most one representative of a coset; centers `r/B^{k0}` also require an explicit tile/fundamental-domain construction. The recheck gives none.

**Fix:** Do not use a two-coordinate pair for the search. Keep Zhang's ordinary scalar search parameter `x in [0,r)` with index
\[
v(x)=(x,0,-1,0)
\]
on the four paired columns `(P,phi(P),Q,phi(Q))`. Then `R_{v(x)}=[x]P-Q`, and Zhang's one-dimensional sphere, balanced base-`B_rad` digit expansion, center family, interval width `<r`, and unique-isolation lemma apply verbatim. The matrix `T=(A-1)I+BJ` still kills every rational `R_{v(x)}`, and the pure-`I`/`J` chain and `h_1<=ceil(d/2)` proof are unchanged. The order stage similarly uses rank-2 paired columns `(P,phi(P))` with `v(i)=(i,0)`. The audit script explicitly verifies the scalar slice `v=(2,0,-1,0)` (solution) and `v=(1,0,-1,0)` (non-solution) for `Q=2P` on all seven rank-4 test curves.

If the authors wish to retain the two-coordinate GLV search as a separate optimization, they must prove an explicit injective tiling theorem for `Z^2/L_GLV` with `k_u,k_v` chosen so box diameter `<lambda_1(L_GLV)` and count the resulting centers. It is not needed for the `sqrt6` result.

### 4.4 Admissibility, fixed bases, and exceptions

The covariance/gate proof requires:

* all columns have distinct `x`-coordinates and nonzero ordinates (odd/non-2-torsion block; Zhang's shifts handle final columns);
* the fixed bases `W_{t_j}(R)`, `W_{t_i+t_j}(R)` for `T=J` are nonzero. For rank 2 these are `W_{phi(P)}`, `W_{-P-phi(P)}`, and `W_{-P}`; for rank 4 there are 10 such bases. A vanishing base is a fixed small-coefficient relation `alpha P+beta Q=O` with `alpha,beta in Z[phi]` of bounded coefficients. For prime-order `r` this directly determines the logarithm from the two roots of `x^2+x+1 mod r` (or can be excluded as an admissibility hypothesis); for composite blocks one must state the finite exceptional-relation handling explicitly. The recheck's sentence that these are "handled as in Zhang's shifts/fallback" is not a complete proof; state the hypothesis/finite-exception lemma.
* `p \nmid \#E(F_p)` in the nontrivial odd block (automatic after removing the `p`-primary component; if `p|\#E`, Hasse forces `#E=p` and trivial odd block), so `T` mod `p` is invertible and the simple-zero quotient argument is uniform.

### 4.5 General fixed-CM extension

The `D_0>1` extension in §2.6 and §4.1 is only sketched: one needs `pi_p in Z[phi]` (or a bounded conductor factor), fixed `psi_phi` bases nonzero, and the expansion of `C_{phi,w}` via `X_w=x_1W_w^2-W_{w+e}W_{w-e}`; also the covariance identity for degree `D_0>1` has extra fixed `psi` factors at `R_j` and `R_i+R_j`. It is plausible with constant `D_0=O(1)` but is not independently verified here. The unconditional core is `j=0` and `j=1728` with degree-1 automorphisms, which includes `secp256k1` (as a curve family promise).

---

## 5. What is proved vs what is toy evidence

**Proved (after the corrections above):**

1. For ordinary prime-field `j=0` curves (`p>3`, `p≡1 mod3`, `b!=0`) and `j=1728` curves (`p>3`, `p≡1 mod4`, `a!=0`), `End(E)=Z[phi]`, `pi_p=A+Bphi` with `A,B=O(sqrt p)`, unique orientation `A+B beta≡0 mod p`, `T=pi_p-1=(A-1)I+BJ` annihilates all rational columns, `J` satisfies the CM quadratic.
2. On paired columns of rank 2 and 4, `W_{Jv}=M_J(v)W_v`; the generalized Ward telescope yields a regular `Omega_CM(v)` with `Omega_CM(v)!=0` iff `R_v=O`, under the admissibility/basis hypotheses.
3. Pure `I`/`J` base-`Y` chain with even-digit splitting has `h_0=O(d)` and `h_1<=ceil(d/2)`, so the standard Zhang normal form applies with `h_1<=d/2+1/2`; all `Y` powers (`Y^10`, `Y^6`, `Y^4` table frequencies, `Y^2` space/nodes), `D_*`, and `n^{O(1)}` hidden factors are unchanged.
4. With `d=ceil sqrt(24n/ceil log2 n)`, `T<=D_*(Y^10+Y^6 n^{d/4})`, and the asymptotic upper constant is `sqrt(6)` for this special family, with outer term inactive.

**Toy/empirical only:**

* Finite-field checks on `p<=31` curves, grids `[-5,5]^2` and `[-3,3]^4` / `[-2,2]^4`, including dependent rank-4 columns, verify exact signs, covariance, zero equivalence, intermediate nonvanishing, and gate support; they do not replace the general proof.
* The submitted toy reruns and all its assertions pass; its rank-2 orientation label is incorrect as noted, and its rank-4 gate checks only 10 vectors (our audit exhaustively checks 625 per curve).
* No numerical instantiation of the full Zhang pipeline with the new chain (`K,N,frequencies,Gaussian sums`) was attempted; the cost proof reduces it to the published theorem.

---

## 6. Precise corrected theorem, hypotheses, and publication readiness

**Theorem (corrected special-CM matrix gate).** Let `p>3` be prime and let `E/F_p` be either

* `j=0`: `E:y^2=x^3+b`, `b!=0`, `p≡1 mod3`, with `beta^2+beta+1=0`, `phi(x,y)=(beta x,y)`, `End(E)=Z[phi]`; or
* `j=1728`: `E:y^2=x^3+ax`, `a!=0`, `p≡1 mod4`, with `i^2=-1`, `phi(x,y)=(-x,iy)`, `End(E)=Z[i]`.

Assume Zhang's odd block/order setup (`2,p`-primary components removed; `P,Q` in the odd block, `P` of large order `>8aB` or prime order `r`, `Q` a target in the block; `2P!=O`; admissibility of columns `(P,phi(P),Q,phi(Q))` and the fixed small-index bases as above; small exceptional relations handled separately). Let `pi_p=A+Bphi` be oriented by `pi_p^*omega=0` (`A+B beta≡0 mod p`), `T=(A-1)I+BJ`, and
\[
a=\lceil\sqrt n\rceil,\quad
d=\left\lceil\sqrt{\frac{24n}{\lceil\log_2n\rceil}}\right\rceil,\quad
g=\lceil a/d\rceil,\quad
B_{\rm rad}=2^{\lceil n/(2a)\rceil},\quad Y=B_{\rm rad}^g.
\]
Use rank-4 paired columns for logarithm search with scalar index `v(x)=(x,0,-1,0)` (or, separately, the rank-2 paired columns `(P,phi(P))` with `v(i)=(i,0)` for order search). Then there is a deterministic polynomial-time-in-`n`-up-to-`D_*` construction of a query expression in Zhang's normal form with `h_0=O(d)`, `h_1<=ceil(d/2)<=d/2+1/2`, small odd `b_nu<=Y`, and external quadratic bases, whose sum is nonzero exactly when `R_v=O`. Consequently
\[
T\le D_*(Y^{10}+Y^6n^{d/4}),\qquad S_{\rm live}\le D_*Y^2\ \text{bits},\qquad D_*=2^{O(\sqrt n)},
\]
and
\[
\limsup_{p\to\infty}\frac{\log_2T}{\sqrt{n\log_2n}}\le\sqrt6
\]
for this special family.

**Publication readiness:** The core `j=0`/`j=1728` theorem is ready to publish only after editing the recheck to (i) replace the wrong toy rank-2 Frobenius label, (ii) state differential orientation, (iii) replace the unproved two-coordinate GLV search isolation with the scalar Zhang search index (or prove the 2D tiling separately), and (iv) make the admissibility/nonzero fixed-basis hypotheses explicit and keep the general `D_0>1` CM extension conditional. With those changes, the `sqrt(6)` upper bound for these special curves is a legitimate theorem, not merely a heuristic. It is **not** a generic-curve improvement, gives no practical attack, and no `O(n^{1/3})` or ECDLP break claim is justified.

---

## 7. Files

* `GLV_SQRT6_INDEPENDENT_AUDIT.md` — this audit.
* `glv_sqrt6_audit_check.py` — self-contained standard-library checker (55k+ assertions; exhaustive rank-2/rank-4 grids, exact CM/cost/toy checks).
* `glv_sqrt6_audit_output.txt` — complete audit output (`failed: 0`).
