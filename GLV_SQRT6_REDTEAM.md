# Independent red team: rank>=2 elliptic nets, quotient `W_{Tv}/W_v`, and the CM matrix gate

**Deliverables:** `GLV_SQRT6_REDTEAM.md`, `glv_sqrt6_redteam.py`, `glv_sqrt6_redteam_output.txt`. No existing file was modified.  
**Scope:** adversarial check of the riskiest steps in `GLV_SQRT6_RECHECK.md`: rank-2/4 zero/support behavior of nets on cyclic/dependent/small-order admissible columns, regularity/nonvanishing of `W_{Tv}/W_v` at solution vectors, support of the generalized gate `Omega_CM(v)`, pure `I/J` step factorization, `M_J` external factors, signs, `h1` count, and boundary hypotheses. This is not a re-audit of Zhang's outer/local cost clock or of the `D*` absorption.

---

## 0. Bottom line

| Question | Red-team verdict |
|---|---|
| Rank>=2 net: `W_v=0` iff `R_v=O`? | **Yes on nets.tex's admissible open set** (distinct `x_j`, nonzero `y_j`, so `Z_j!=0`). No extra zeros or missed zeros in **891 rank-2 paired vectors + 5,000 rank-4 paired vectors** plus dependent `Q=mP` tests; also `30,000` rank-4 coordinate-Ward identity checks and `275` rank-2 checks had **0 failures**. Zero sets are relation lattices even when columns are linearly dependent in a cyclic subgroup or rank 4. |
| Does the matrix gate have support iff `R_v=O`? | **Yes in all tested admissible cases**: **12,569 gate evaluations**, **831 solution vectors**, **0 support failures**; plus raw `p`-primary probes (4 contexts, 42 solutions, **0 failures**). At solutions: `p_j` zero count `0`, `W_{Tv+2e}` zero count `0`, `RHS-rest` zero count `0`. |
| Is `W_{Tv}/W_v` finite nonzero at solutions? | **Yes along the paired-column locus**: `49/49` independent dual-number derivative limits equal the quotient inferred from `Omega_CM/rest`, all nonzero. At `v=0` the regularized quotient equals `(A-1)+B*beta = -1 mod p` in `41/41` contexts. **Caveat:** regularity is a paired-locus statement; arbitrary independent deformations of `P,phi(P),Q,phi(Q)` can make the ratio direction-dependent. The recheck proof should state the paired-locus restriction. |
| Does `alpha0=pi_p-1` separable with derivative `-1` guarantee nonzero quotient? | **Under paired columns + admissibility + prime-to-`p` chain digits, yes**, because `alpha0` is étale at `O` (uniformizer maps to a unit times uniformizer). It does **not** imply every `W_v` has a *simple* zero in characteristic `p`; recheck Step 3's phrase “both vanish simply” is false in general (explicit inseparable-index solution `v=(75,1)` at `p=7` still gives nonzero quotient). Also a chain step multiplier divisible by `p` makes its `C` factor vanish at a solution (`C_p=0`); Zhang's actual parameters avoid this (`Y<p`, odd digits `<Y`). |
| Step factorization / signs / `M_J` / `h1`? | **All verified**: `8,587/8,587` factor checks, `72/72` non-annihilating-endpoint telescope checks with negative increments, full `J`-covariance on `12,569` vectors (`11,738` with `W_v!=0`) and all `M_J` bases nonzero. `C_{cY^j,v}=C_{c,Y^j v}\prod_{l<j} C_{Y,Y^l v}` holds; factor count is `j + 1_{c>1}`, hence `<=j+1` (so `<=m` when max place is `m-1`, `<=m+1` if a digit sits at place `m`; matches theorem's `+O(1)`). |
| Any fatal counterexample to the CM route? | **None found within the stated admissible odd-block/prime-to-`p`-digit hypotheses.** Two repairable defects were found in the recheck writeup/toy: (i) the quotient proof needs paired-locus/étale wording rather than “simple zeros”; (ii) the recheck toy's division polynomials `P_4`/`F` are wrong for `b>=5` (`C_5` fails there), but its tested steps only used `C_1,C_3`, so its reported toy pass is unaffected. |
| ECDLP / `O(n^{1/3})` claim | None made or supported here. |

---

## 1. Independent implementation and test methodology

`glv_sqrt6_redteam.py` is deterministic, standard-library only, runtime **~12–13 s** on the run saved in `glv_sqrt6_redteam_output.txt`.

### 1.1 Nets

* `W_det` is an independent implementation of the confluent determinant formula in Zhang `nets.tex` (3.2), used only as the base cube (`max |v_i|<=2`) and as a fallback for a handful of vectors with no strictly decreasing Ward split.
* All other values use a **Ward halving recurrence**
  \[
  W_v W_b=W_{u+e}W_{u-e}W_w^2-W_{w+e}W_{w-e}W_u^2,\qquad
  v=u+w,\quad b=u-w,\quad W_e^2=1,
  \]
  with `b` chosen to match the parity of `v` and `W_b!=0`.
* Independent checks:
  * initial normalization `W_e1=W_e2=W_{e1+e2}=1`, `W_2e1=Z_1`, `W_2e2=Z_2`;
  * coordinate Ward identity
    \[
    W_{v+e_i}W_{v-e_i}-W_{v+e_j}W_{v-e_j}=(x_i-x_j)W_v^2
    \]
    over the whole box (`0` failures in all cases);
  * Ward-evaluated values matched `W_det` on random/all tested vectors (`0` differences);
  * rank-1 values matched `psi_n(P)` and the rank-1 Ward EDS identities.
* Point arithmetic/order/enumeration is independent of the net code.

### 1.2 Curves tested

Ordinary short Weierstrass curves `y^2=x^3+b` (`j=0`, `p=7,13,19,31`) and `y^2=x^3+a x` (`j=1728`, `p=5,13,17`). Frobenius coefficients `pi_p=A+B phi` were solved from `Norm=p`, trace `p+1-#E`, with orientation selected by `A+B*beta=0 mod p` (Frobenius kills the invariant differential), and `pi_p-1` was verified to kill all columns. Both `J^2+J+I=0` (`j=0`, `J(a,b)=(-b,a-b)`) and `J^2+I=0` (`j=1728`, `J(a,b)=(-b,a)`) were implemented.

---

## 2. Task 1: rank-1/2/4 zero sets vs relation sets

### 2.1 Rank 1

`242` tested indices across 10 curves, including odd-order points of orders `3,5,7,13,19` and the `p`-primary curves `p=7,b=5 (#E=7)` and `p=19,b=10 (#E=19)`: **0 mismatches** between `W_{nP}=0` and `[n]P=O`.

### 2.2 Rank 2 paired columns `(P,phi(P))`

Exhaustive box `[-4,4]^2` (`81` vectors per curve), 11 admissible curve/point rows:

* total vectors `891`, relation vectors `W_v=0`: exact equality, **extra zeros `0`, missed zeros `0`**, Ward identity failures `0`;
* includes cyclic dependent columns with `ord(P)=3,5,13,19,21,39,43` and `Q=2P` tests with distinct `x` where applicable (all `0` mismatches);
* rows include `p=7,b=2` (`#E=9`, noncyclic `E[3]` with non-fixed order-3 points), `j=1728 p=13 a=1/a=7`, `j=1728 p=17 a=3/a=6`, and both `j=0 p=31` curves.

Representative output rows:

```
j0 p7 b2     #E=9  ordP=3  sol=9  W0=9  extra=0 miss=0 WardFails=0
j0 p13 b2    #E=19 ordP=19 sol=3  W0=3  extra=0 miss=0 WardFails=0
j0 p31 b3    #E=43 ordP=43 sol=1  W0=1  extra=0 miss=0 WardFails=0
j1728 p13 a1 #E=20 ordP=5  sol=17 W0=17 extra=0 miss=0 WardFails=0
j1728 p17 a3 #E=26 ordP=13 sol=5  W0=5  extra=0 miss=0 WardFails=0
```

### 2.3 Rank 4 paired columns `(P,phi(P),Q,phi(Q))`

Exhaustive box `[-2,2]^4` (`625` vectors per curve), 8 admissible curve/point rows:

* total vectors `5,000`; solution counts `[49,35,29,47,13,17,65,49]` (sum `304`), `W_v=0` counts identical: **extra `0`, missed `0`**;
* `30,000` coordinate-Ward identity checks (3,750 per row), **0 failures**; `0` determinant fallbacks on the entire box/check shell;
* curves include `j=0 p=7 b=3 (N=13)`, `p=13 b=2 (N=19)`, `p=13 b=4 (N=21)`, `p=19 b=2 (N=13)`, `p=31 b=3 (N=43)`, `p=31 b=5 (N=39)`, and `j=1728 p=13 a=7 (N=18, order-3 noncyclic points)`, `j=1728 p=17 a=3 (N=26, order 13)`.
* Exact p13 rank-4 recheck tuple `(P,phi(P),Q,phi(Q))=((1,4),(3,4),(2,6),(6,6))` passed all `625` vectors, not just the 10 selected vectors in the recheck toy.

### 2.4 Small order / collision / exclusion cases

* **`j=0`, order 3 fixed by `phi`:** `p=7,b=1` has odd-block points `(0,±1)` fixed by `phi(x,y)=(2x,y)`, so `P` and `phi(P)` share `x=0`; paired columns are inadmissible. Not a counterexample to the theorem; it is an excluded input (and direct enumeration/small order fallback is needed).
* **`j=0`, order 3 non-fixed:** `p=7,b=2` (`#E=9`) has non-fixed order-3 points `P=(3,1)`, `phi(P)=(6,1)`; rank-2 test passes. Rank-4 four-distinct-`x` admissibility fails structurally: the non-fixed `phi`-orbit uses three of the four finite `x`-values and the fourth is `x=0` fixed by `phi`.
* **Order 5/7/13 etc.:** rank-2 admissible pairs pass. For order-5 cyclic `j=1728` curves (`p=13 a=1`, `p=17 a=6`) there are only two nonzero `x`-values in the odd subgroup, so four paired columns cannot have distinct `x`; rank-4 test is genuinely inadmissible there.
* **`2P=O`:** order-2 points have `y=0`, hence `Z=2y=0`, violating `nets.tex`'s `Z_j!=0` (and `W_{2e}=Z_j=0`). If one forced such a point, `2P=O` would also make `W_{Tv+2e}=0` at solutions and break the gate's nonzero RHS; this is outside the odd block assumption.
* **`j=1728`, `p=5`:** all curves have `#E in {2,4,8,10}`; the only curve with odd component `5` has `#E=10=2p`, and Zhang removes the `p`-primary block, leaving trivial odd block. We still tested the raw order-5 points separately (Section 3.3), and `p=5` rank-2 paired columns `P=(1,2)`, `phi(P)=(4,4)` pass.

---

## 3. Task 2/3: generalized gate `Omega_CM`, quotient, signs, factors

### 3.1 Gate evaluation

For each admissible context we built `T=(A-1)I+B J`, split `A-1` and `B` in odd base `Y` (even digits `c=(c-1)+1`), formed pure `I`/`J` chains, and evaluated
\[
\Omega_{\rm CM}(v)=\sum_{h<t}\Gamma_h(v)C_{|d_h|,v}W_{(T_{h+1}+T_h)v+2e}\prod_{j\ne h,h+1}W_{T_jv+e}^2
\]
using `C_{cY^j,v}=C_{c,Y^jv}\prod_{l<j}C_{Y,Y^lv}` and `Gamma_h=1` for scalar steps, `M_J(d_hv)` for `J` steps (including the sign `sgn(d_h)` for negative digits).

Tested `Y=3,5` (`Y=7` also on `p=7`), canonical `IJ`, reversed, `JI`, and interleaved chains on representatives, rank-2 box `[-4,4]^2`, rank-4 box `[-2,2]^4`. Aggregate over canonical contexts in the saved output:

* **support vectors `12,569`; support failures `0`** (`Omega=0` at every solution `0/831`; `Omega!=0` at every nonsolution `0/11,738`);
* at solution vectors: intermediate `p_j` zeros `0`, endpoint `W_{Tv+2e}` zeros `0`, `RHS-rest` zeros `0`;
* **nonsolution partial-zero cases:** `1,053` vectors had at least one intermediate `p_j=0` (so partial products vanish); all had `Omega=0`, confirming the regular telescoping identity does not require intermediate factors nonzero (division by `p_j` was never used);
* zero-entry/partial-zero solution vectors: `465` solutions with some zero coordinate (`424` with nonzero partial vector); all passed;
* zero vector `v=0`: regularized quotient inferred from `Omega/rest` equals `(A-1)+B*beta=-1 mod p` in all `41/41` contexts;
* **alternative chain orders** (`JI`, reversed `IJ`, interleave) on p7/p13 rank-2/4: `0` support failures;
* **`J`-covariance** `W_{Jv}=M_J(v)W_v` checked on all `12,569` vectors (including `11,738` with `W_v!=0`), **0 failures**; fixed bases `W_{t_i}`, `W_{t_i+t_j}` all nonzero on every selected admissible tuple;
* **universal telescope sign test** with *non-annihilating* endpoints `(-4,2), (-7,-5), (5,-4)` and negative place-1/place-0 digits: `Omega == (W_{Tv}/W_v) W_{Tv+2e}\prod_{h=1}^{t-1}p_h` on `72/72` vectors with `W_v!=0`, **0 failures**. Explicit negative step checks: `W_{-3v}/W_v=-C_3` and `W_{-3Jv}/W_v=-M_J(-3v)C_3` both hold (`M_J` is even).

### 3.2 Quotient `W_{Tv}/W_v` at solution vectors and dual-number limits

At a solution `v` we inferred the regularized quotient from
\[
q_{\rm Omega}(v)=\Omega_{\rm CM}(v)/\bigl(W_{Tv+2e}\prod_{h=1}^{t-1}p_h\bigr)
\]
(the denominator was nonzero in every solution test). Values vary with `v` and base points (e.g. p13 rank-4 solutions give `q=1,3,4,5,...`), so the quotient is not a universal constant for `v!=0`; it is only guaranteed finite nonzero. At `v=0` it is the local differential `-1`.

As an independent check we implemented first-order **dual-number arithmetic** on `F_p[eps]/eps^2` and evaluated `W_v(eps)` and `W_{Tv}(eps)` on a deformation that moves **paired columns consistently** (`P->P(eps)`, `phi(P)->phi(P(eps))`, same for `Q`). The ratio of linear coefficients is the directional limit of `W_{Tv}/W_v` at the simple/degenerate zero:
* **`49/49` dual limit values match `q_Omega` exactly and are nonzero**, across rank-2 and rank-4 curves and multiple solutions;
* choosing independent, non-paired column deformations instead can make the ratio direction-dependent; this is a proof-wording restriction, not a numerical counterexample on the paired family.

### 3.3 Raw `p`-primary / `t=1` probes (outside Zhang's odd block)

On `p=7,b=5 (#E=7)`, `p=19,b=10 (#E=19)` and the order-5 part of `j=1728 p=5,a=3`, `alpha0` has norm divisible by `p` but derivative `(A-1)+B*beta=-1` still a unit. Raw rank-2/rank-4 probes gave `42` solutions and **0 support failures**, nonzero inferred quotients at all solutions, and `C_p(v)=0` at solutions (as expected: a `p`-divisible multiplier is inseparable). Conclusion: separability (unit derivative) is the right condition even when `p | #E=Norm(alpha0)`; however such points are removed as `p`-primary by Zhang and, more importantly, chain step multipliers must stay prime to `p`.

### 3.4 Explicit inseparable-index / multiple-zero solution probe

On `j=0 p=7,b=3`, rank-2 columns `P=(1,2)`, `phi(P)=(2,2)` (order 13, `phi(P)=3P`), the vector
\[
v=(75,1)
\]
satisfies `R_v=75P+phi(P)=78P=O` and has index-map derivative
\[
v_1+v_2 beta=75+2=77\equiv0\pmod7.
\]
Thus `W_v` is **not** a simple zero on the paired locus. Nevertheless:
* rank 2: `Omega=4`, `rest=1`, `inferred_q=4`, no `p_j` zero;
* rank 4, `v=(75,1,0,0)` on the same curve: `Omega=4`, `rest=1`, `inferred_q=4`, no `p_j` zero.
This is the explicit counterexample to the *wording* “both `W_v` and `W_{Tv}` vanish simply”; it is not a counterexample to support. The correct local argument is that `T` acts at `O` by an étale uniformizer map (`t -> c*t+...`, `c=-1` a unit), so it preserves the local multiplicity of the zero divisor.

---

## 4. Algebraic analysis and corrections to the proof sketch

### 4.1 Rank `>=2` zero criterion

Under distinct `x_j` and nonzero `y_j`, Zhang's determinant/sigma representation gives, in rank `s`,
\[
W_u=\frac{\sigma(\sum_j u_j z_j)}
{\prod_j \sigma(z_j)^{A_j(u)}\prod_{i<j}\sigma(z_i+z_j)^{u_i u_j}},
\]
with every denominator factor nonzero (distinct `x` means `z_i±z_j` not in the lattice and `z_i` not in the lattice). Hence
\[
W_u=0\iff \sum_j u_j z_j\in\Lambda \iff \sum_j [u_j]R_j=O .
\]
Linearly dependent columns `(P,phi(P),Q,phi(Q))` in a cyclic subgroup do not create extra zeros: the zero set is the relation lattice `{u: sum u_j m_j ≡0 mod ord(P)}`, of rank `s`. Zero entries simply discard that column; the zero vector is separately `W_0=0`. In characteristic `p`, the zero *multiplicity* can exceed 1 when the index-map differential vanishes (e.g. the `(75,1)` example), but the zero *set* is unchanged because the determinant criterion uses the divisor relation `sum [u_j]R_j=O` and the denominator remains nonzero.

### 4.2 Quotient at solution vectors

On the paired-column locus (`z_2=phi z_1`, `z_4=phi z_3`), write index coefficients as CM elements `alpha_v=(v_1+v_2 phi, v_3+v_4 phi)` and `L_v=\alpha_v\cdot(z_1,z_3)`. Then `L_{Tv}=alpha0 L_v` where `alpha0=A-1+B phi`. At a solution `L_v=\lambda\in\Lambda`, hence `L_{Tv}=alpha0\lambda\in\Lambda` because `alpha0` is an endomorphism of the CM lattice. Locally `s=\lambda+epsilon`:
\[
\frac{W_{Tv}}{W_v}
 =\frac{\sigma(\alpha0 s)}{\sigma(s)}\cdot\frac{D_v(z)}{D_{Tv}(z)},
\]
and as `s->lambda` the first factor has a finite nonzero limit (ratio of nonzero sigma derivatives times `alpha0`), while `D_v/D_{Tv}` is a quotient of nonzero denominator factors under admissibility. In characteristic `p`, `alpha0` has differential `(A-1)+B beta ≡ -1` (since Frobenius differential is `0` and `phi` differential is `beta`), so `alpha0` is separable and étale at `O`; it maps a local uniformizer to a unit times a local uniformizer. Therefore:

* at `R_v=O`, `W_v` and `W_{Tv}` may both have multiplicity `e>=1` (no need for `e=1`), but the quotient extends to a finite nonzero value on the paired locus;
* at a nonsolution rational `R_v!=O`, `W_{Tv}=0` because `alpha0` kills every `F_p`-rational point, while `W_v!=0`, so the quotient is `0`;
* at `v=0`, the regularized value is `(A-1)+B beta=-1`.

Thus `alpha0` separable with derivative `-1` **does** guarantee nonvanishing of the endpoint quotient on the paired locus under admissibility. It does **not** by itself guarantee the individual step multipliers are prime to `p`: for odd `d_h`,
\[
C_{|d_h|,v}\big|_{W_v=0}=|d_h| X_v^{l_{|d_h|}},
\qquad X_v=-W_{v+e}W_{v-e}\ne0,
\]
so `p | d_h` makes a step factor vanish at a solution. Zhang's parameters have `d_h` an odd digit `<Y` times `Y^j` with `Y=B^g` odd and `p` far larger than `Y` (and `p∤B` eventually), so `p∤d_h` holds; our `C_p(v)=0` probe illustrates exactly where this hypothesis enters.

**Important qualification:** regularity is a paired-locus statement. Off the paired locus `T` is not multiplication by `alpha0` on the columns and `W_{Jv}=M_J(v)W_v` fails; arbitrary independent deformations of `(P,phi(P),Q,phi(Q))` can give direction-dependent limits of the naive ratio. The recheck text should explicitly say the cancellation/regularization is performed in the universal identity on the paired-column family (or in the algebraic function field before specialization), not by an unqualified point-deformation argument.

### 4.3 Partial zeros, zero vector, multiple zeros

* **Partial zeros at nonsolutions:** the telescoping identity is polynomial after cancelling `W_v` in every term; no division by intermediate `p_j` is used. Our `1,053` nonsolution cases with some `p_j=0` all give `Omega=0`.
* **At solutions:** `T_j v` represents `O` for every intermediate `T_j` because `R_v=O`, so `T_jv+e` represents `P_1!=O` and `p_j!=0`; `(T_{j+1}+T_j)v+2e` represents `2P_1!=O` in the odd block, so `W_{Tv+2e}!=0`. Verified without exception (`831` solution tests).
* **Zero vector:** separate polynomial extension gives quotient `-1` and `Omega!=0`; verified `41/41`.
* **Zero entries:** indices with zero coordinates reduce to lower active rank; zero set criterion and gate support unchanged (`465` solution tests with zero coordinates, all pass).
* **Multiple zeros:** possible in characteristic `p` for inseparable index maps (explicit `(75,1)` probe); endpoint quotient remains nonzero because `alpha0` is étale, as discussed.

### 4.4 Pure `I/J` factorization, `M_J`, signs, and `h1`

* **Step factorization:** `C_{bc,v}=C_{b,cv}C_{c,v}` gives
  \[
  C_{|d|Y^j,v}=C_{|d|,Y^jv}\prod_{l=0}^{j-1}C_{Y,Y^lv}.
  \]
  Verified on every validator vector and on explicit place-2/place-1 tests:
  `C_9(v)=C_3(3v)C_3(v)` and `C_15(v)=C_3(5v)C_5(v)`; `8,587/8,587` checks, `0` failures. Number of nontrivial quotient factors per step is `j + 1_{|d|>1}`. For `|d|=1` at place `j`, this is `j`; for `|d|>1`, `j+1`. If max nonzero base-`Y` place is `m-1`, then every term has `<=m` factors. If a coefficient has a digit at place `m` (e.g. `|coeff|=Y^m`), bound is `m+1`; this is why the theorem's `+O(1)` in `h1<=d/2+O(1)` is appropriate. Our toy chains only have max place `1`, but explicit place-2 and place-1 tests check the exact factor count.
* **`M_J` external factor:** for paired columns, `T=J` change-of-variables plus covariance gives
  \[
  W_{Jv}=\mathcal J_J(v)\,\beta^{1-D_v}W_v=M_J(v)W_v,
  \qquad
  \mathcal J_J(v)=\prod_j W_{t_j}^{A_j(v)}\prod_{i<j}W_{t_i+t_j}^{v_iv_j},
  \]
  where `t_j` are the integer columns of `J`. `A_j(v)`, `v_iv_j`, `D_v` are quadratic homogeneous in `v`; `M_J(dv)` is even in `d` and is a Laurent monomial in fixed nonzero bases `W_{t_j},W_{t_i+t_j},beta` with integer quadratic exponents. Substituting `w=d v(x)` (affine linear in search variables `x`) yields external factors `c_rho^{Q_rho(x)}` with integer-valued `Q_rho` of degree `<=2`, negative exponents allowed via `c_rho^{-1}`. No new intervals.
* **Signs:** Ward telescope with `A=T_{j+1}v+e`, `B=T_jv+e`, `C=e` yields
  \[
  q_{j+1}p_j-q_jp_{j+1}=W_{\Delta_hv}W_{(T_{h+1}+T_h)v+2e}
  \]
  with exactly the sign convention used in `Omega_CM`; `q_{j+1}p_j` vs `q_jp_{j+1}` orientation cancels on summation (`R_t-R_0`, `R_0=0`) independent of the signs/order of increments. For negative scalar increments `W_{-bv}=-W_{bv}`; for negative `J` increments `W_{-dJv}=-M_J(dv)W_{dv}` (`M_J` even). Both explicit sign checks and `72/72` non-annihilating telescope checks pass. The final sign choice in recheck (4.8)-(4.10) is consistent with this convention.
* **`M_J` external factors in rank 2/4:** tested full box covariance for all gate contexts and all selected admissible pairs; all fixed bases nonzero. Rank-4 `M_J` requires all six pair bases; under four distinct `x` they were nonzero in every selected tuple (and selection filtered any exceptions). For general admissibility the recheck's finite-base test is indeed needed.

### 4.5 Auxiliary bug found in `glv_sqrt6_recheck_toy.py`

The recheck toy's `psi_odd_poly` uses:
* `F=[B,A,0,1]` (i.e. `N(x)=x^3+Ax+B`) instead of Zhang's `F=Z^2=4(x^3+Ax+B)`;
* half-sized `P_4` (`[(-8B^2-A^3),(-4AB),(-5A^2),20B,5A,0,2]`) instead of Zhang `nets.tex`'s `P_4` (`2x^6+10Ax^4+40Bx^3-10A^2x^2-8ABx-2A^3-16B^2`).

Explicit failure on the recheck's own `p=7, E:y^2=x^3+1`, `P=(1,3)`, columns `(P,phi(P))`:
* correct Ward net: `W_{(5,0)}=4`, and `W_{5P}/W_P=4`;
* recheck `C_regular(5,(1,0),...)` returns `6` (and its `psi_5(P)=6 !=4`), violating `W_{bv}=W_v C_{b,v}`. `C_3` is unaffected because `P_3` has no `P_4`/`F` factor.

The recheck toy passes only because its rank-2/rank-4 chains happen to use only `C_1` and `C_3`. This does not invalidate the main theorem, but any extension of that toy to `b=5` or place/digit factors requiring `C_5,C_9,C_15` would produce false failures. Our independent implementation uses corrected `F=4N` and full `P_4` and passes all `C_b` checks.

### 4.6 `p | Y` / `p`-divisible chain boundary

If `p` divides a step multiplier (`Y` or a digit/base with `Y>=p`), then `C_p(v)=0` at every solution `v` (`C_p(v)=pX^{l_p}`), literally zero in `F_p`; a scalar gate with all steps divisible by `p` (or scalar endpoint `M` divisible by `p`) loses its nonzero RHS. This is outside Zhang's actual parameter regime (`Y=B^g` is far below `p` asymptotically, and `B` odd; odd digits `<Y`, `p` prime to `Y` for large inputs). We document it as a hypothesis (`p` prime to all chain multipliers), not as a counterexample to the claimed route.

---

## 5. Scope of verification and residual risks

**Verified robustly by independent finite exhaustive checks (small primes, not proof):**
1. Rank-1/2/4 net zero sets equal relation sets on all admissible tested columns, including dependent cyclic columns, composite odd orders, rank-4 paired columns, and non-fixed order-3 points.
2. Generalized gate support exactly equals `R_v=O` across `12,569` vectors/`831` solutions, all chain orders tested, all `Y=3,5` decompositions (and `Y=7` on p7), including nonzero/negative increments.
3. Quotient `W_{Tv}/W_v` at solutions is finite nonzero (`49/49` independent dual-number derivatives), zero-value quotient at `v=0` is `-1` (`41/41`), and partial-zero/intermediate-zero cases obey the telescoping identity.
4. Step `C` composition, `M_J` covariance, `J^2` relations, and sign cancellations verified numerically with explicit failing hypotheses removed (`p`-divisible step multiplier, order-2 `Z=0`, order-3 fixed `x`-collision, too-few `x`-values for rank-4 on tiny groups).

**Not verified / residual risks:**
* This does not prove the asymptotic `sqrt(6)` theorem or re-audit Zhang's `D*`, normal-form conversion, lifting/Tate/theta arithmetic, or windows bounds; it only audits the CM net/gate/quotient ingredients on toy instances.
* The `j=1728` rank-4 route on curves with small noncyclic odd torsion passed on `p=13,a=7` (order-3 noncyclic, 65 solutions) and `p=17,a=3` (order 13); rank-4 on `p=5` is structurally inadmissible (odd block trivial after `p`-removal; raw order-5 group has only 2 nonzero `x`-values).
* General fixed-CM `D0>1` covariance/kernel-factor expansion was not implemented; the recheck's conditional generalization still needs its own algebraic check.
* Toy curves have max base-`Y` place `1` for actual `T` coefficients (plus explicit place-2 factor tests), so the asymptotic `m~d/2` multi-place regime is tested structurally, not at large `m`.

---

## 6. File list

* `GLV_SQRT6_REDTEAM.md` — this adversarial report.
* `glv_sqrt6_redteam.py` — independent stdlib implementation (Ward nets, confluent base, rank-1/2/4 zero tests, gate/quotient/dual-number checks, factor/sign/boundary tests), deterministic, `~12 s` runtime.
* `glv_sqrt6_redteam_output.txt` — complete saved output (`0` extra/missed net zeros, `0` gate support failures over `12,569` vectors, `49/49` dual quotient-limit matches, `8,587/8,587` factor checks, `0` explicit counterexamples).
