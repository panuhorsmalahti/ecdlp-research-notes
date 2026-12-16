# C12-10: odd-degree (degree-3) covariance by divisors, exact normalization, and ordinary-net expansion

**Task:** `CODEX_NEXT_IDEAS_12.md` direction 10.  
**Published baseline:** `C:\dev\ecdlp-cm-matrix-gate-sqrt6\NOTE.md` (conditional fixed-CM `D_0>1` remark, §5 line 307; `GLV_SQRT6_INDEPENDENT_AUDIT.md` §4.5).  
**Deliverables (only these files were created):** `C12_ODD_DEGREE_COVARIANCE_OPTION.md`, `c12_odd_degree_covariance_toy.py`, `c12_odd_degree_covariance_output.txt`. No existing file was modified.

---

## 0. Bottom line

| Item | Verdict |
|---|---|
| Exact degree-3 elliptic-net covariance for a separable isogeny `phi:E->E'` with kernel `{O,+K,-K}` | **PROVEN** over the net function field; specialized on the admissible locus (fixed bases nonzero). |
| Regular factor and normalization | For monic `psi(x)=x-x(K)` and `phi^*omega'=c omega`, the regular factor is exactly `c^{1-D_v}(X_v-x(K)W_v^2)` times the fixed-base quadratic monomial from `psi(R_j), psi(R_i+R_j)`. There is **no moving denominator** and **no extra normalization constant** beyond `c^{1-D_v}`. If `psi` is scaled by `kappa`, the constant becomes `(c/kappa)^{1-D_v}` with the scaled kernel factor; the total expression is invariant. |
| Paired-locus regular quotient (`D_0=3` endomorphism, `phi^2-t phi+3=0`) | `W_{Jv}(R)=M_J(v)(X_v-x(K)W_v^2)W_v(R)`, `J(u,v)=(-3v,u+tv)`. On the admissible paired locus the polynomial factor is regular; it is nonzero at `R_v=O` and vanishes exactly at `R_v=+/-K`; the v=0 quotient limit is `c`. |
| Ordinary-net expansion / intervals | **Two** ordinary-net monomials per J-step factor: `X_w-x(K)W_w^2=(x_1-x(K))W_w^2-W_{w+e}W_{w-e}`. This adds at most `2` ordinary nets per J-step summand and at most doubles the number of summands, but adds **no** quotient factor `C_{b,w}` and **no interval per J-step/place**. `h_1<=m<=d/2+O(1)` is unchanged. `h_0` stays `O(d)` with the same leading `4d` constant (`<=2t+1` per summand vs `2t-1`). |
| Toy verification | **8,094 assertions, 0 failures**, deterministic stdlib runtime ~1.0 s (`c12_odd_degree_covariance_output.txt`). Includes CM j=0 (`phi=1-zeta` and dual `1-zeta^2`), non-CM Velu isogeny and inverse-direction dual, p-torsion curves `#E=p` at `p=7,19`, small characteristic `p=5`, rank 1/2/4, kernel hits, `v=0`, negative indices, partial zeros, wrong controls, and a degree-3 CM matrix gate `T=pi_13-1=-3I-J`. |
| Scope | Supplies the **degree-3** (`D_0=3`) fixed-CM step under explicit hypotheses (F_p-rational degree-3 endomorphism, nonzero fixed bases, `p` prime to chain digits); does **not** prove all `D_0>1` fixed-CM discriminants, does not give a generic-curve improvement, `O(n^{1/3})`, or practical claim. Full cost theorem remains conditional on Zhang's framework as in NOTE.md. |

---

## 1. Divisor/sigma derivation and exact normalization

Let `E=C/Lambda`, `E'=C/Lambda'` with normalized invariant differentials `omega=dz`, `omega'=dz'` and Weierstrass sigma functions normalized by `sigma(z)=z+O(z^5)`. For a separable isogeny `phi:E->E'` with

\[
\phi^*\omega'=c\,\omega,
\]

the uniformization is linear: `phi(z mod Lambda)=c z mod Lambda'`. Let `D_0=3` and `ker phi={O,K,-K}`. The function `psi(z)=x(z)-x(K)` on `E` has divisor

\[
\operatorname{div}(\psi)=[K]+[-K]-2[O].
\]

Consider

\[
f(z)=\frac{\sigma_{E'}(c z)}{\sigma_E(z)^3\,\psi(z)}.
\]

The zero of `sigma_{E'}(c z)` at the `D_0=3` kernel cosets and the order-3 zero of `sigma_E(z)^3` cancel; the pole of `psi` at `O` cancels the remaining order. Hence `f` has no zeros or poles on `C`. Its quasi-period factor under `z->z+lambda`, `lambda in Lambda`, is `exp(2q lambda z+...)` because the linear-in-`z` coefficient is additive in `lambda`; therefore `f(z)=C exp(q z^2)` for a constant `C`. As `z->0`,

\[
\sigma_{E'}(c z)=c z+O(z^5),\qquad
\sigma_E(z)^3\psi(z)=(z+O(z^5))^3(z^{-2}+O(1))=z+O(z^3),
\]

so `C=c`. Thus, **exactly**,

\[
\boxed{\ \sigma_{E'}(c z)=c\,\exp(q z^2)\,\psi(z)\,\sigma_E(z)^3\ } \tag{1}
\]

with `psi(x)=x-x(K)` monic. If one instead uses a kernel polynomial `psi_kappa(x)=kappa(x-x(K))`, the leading coefficient at `z=0` gives

\[
\sigma_{E'}(c z)=\frac{c}{\kappa}\exp(q z^2)\,\psi_\kappa(z)\,\sigma_E(z)^3. \tag{1'}
\]

This is the exact normalization constant from the differential and net normalization. It is independent of the values of `K` and of the curve model; only the monic kernel polynomial and `c` enter.

---

## 2. Elliptic-net covariance

Let `R=(R_1,...,R_s)` be admissible affine columns on `E` with logs `z_j`, and let `phi(R)=(phi(R_1),...,phi(R_s))` be the image columns on `E'`. Recall

\[
A_j(v)=2v_j^2-v_j\sum_i v_i,\qquad B_{ij}(v)=v_iv_j,\qquad
D_v=\sum_j A_j(v)+\sum_{i<j}B_{ij}(v).
\]

Apply (1) to `c z_j`, `c(z_i+z_j)` and `c\sum_j v_j z_j`. The quadratic identity

\[
\Big(\sum_j v_j z_j\Big)^2
=\sum_j A_j(v)z_j^2+\sum_{i<j}B_{ij}(v)(z_i+z_j)^2
\]

cancels every `exp(qz^2)` factor. Since the denominator product is `sigma_E(z_j)^{3A_j}` and `sigma_E(z_i+z_j)^{3B_{ij}}`, we obtain

\[
W_v^{E'}(\phi(R))
=c^{1-D_v}\,W_v^E(R)^3\,
\frac{\psi(R_v)}
     {\prod_j\psi(R_j)^{A_j(v)}\prod_{i<j}\psi(R_i+R_j)^{B_{ij}(v)}}. \tag{2}
\]

For `W_v^E(R)!=0`, put `x_1=x(R_1)` and

\[
X_v=x_1 W_v^2-W_{v+e}W_{v-e},\qquad e=e_1.
\]

By the polar identity `W_{v+e}W_{v-e}=(x_1-x(R_v))W_v^2`, so `X_v=W_v^2 x(R_v)`. Hence

\[
\psi(R_v)=x(R_v)-x(K)=\frac{X_v-x(K)W_v^2}{W_v^2},
\]

and (2) becomes

\[
\boxed{\ 
W_v^{E'}(\phi(R))
=c^{1-D_v}\,(X_v-x(K)W_v^2)\,W_v^E(R)\,
\prod_j\psi(R_j)^{-A_j(v)}
\prod_{i<j}\psi(R_i+R_j)^{-B_{ij}(v)}
\ } \tag{3}
\]

on the open set where the fixed bases `psi(R_j)` and `psi(R_i+R_j)` are nonzero. Both sides of (3) are polynomial in the net values `W_v,W_{v±e}` (and fixed field bases), so (3) extends regularly through `W_v=0`. Equivalently, when `W_v!=0`,

\[
W_v^{E'}(\phi(R))
=c^{1-D_v}\,(x(R_v)-x(K))\,W_v^E(R)^3\,
\prod_j\psi(R_j)^{-A_j(v)}
\prod_{i<j}\psi(R_i+R_j)^{-B_{ij}(v)}. \tag{3'}
\]

If `psi` is replaced by `psi_kappa=kappa psi`, use `(c/kappa)^{1-D_v}` in (3) with numerator `psi_kappa(R_v)`; the final formula is identical.

### 2.1 Paired columns and `J`-covariance (`D_0=3` endomorphism)

Now let `phi:E->E` be a degree-3 endomorphism with trace `t` (`phi^2-t phi+3=0`, `|t|<2 sqrt 3`, so `t in {-3,-2,-1,0,1,2,3}`). On each pair `(P,phi(P))`, the integer matrix of multiplication by `phi` is

\[
J=\begin{pmatrix}0&-3\\ 1&t\end{pmatrix},\qquad
J(u,v)=(-3v,\;u+tv).
\]

On paired columns `R=(P,phi(P),Q,phi(Q))` one has `R_{Jv}=phi(R_v)`. Zhang's change-of-variables formula (`search.tex` (4.4)) gives

\[
W_{Jv}(R)=\mathcal J_J(v)\,W_v^{E}(\phi(R)),\qquad
\mathcal J_J(v)=\prod_j W_{t_j}^{A_j(v)}\prod_{i<j}W_{t_i+t_j}^{v_iv_j},
\]

where `t_j` are the columns of `J`. Substituting (3) gives

\[
\boxed{\ 
W_{Jv}(R)=M_J(v)\,(X_v-x(K)W_v^2)\,W_v(R)
\ } \tag{4}
\]

with the **fixed-base quadratic monomial**

\[
M_J(v)=\mathcal J_J(v)\,c^{1-D_v}\,
\prod_j\psi(R_j)^{-A_j(v)}
\prod_{i<j}\psi(R_i+R_j)^{-B_{ij}(v)}. \tag{5}
\]

Properties on the admissible paired locus (`psi` bases and `J` bases nonzero, columns distinct `x`, nonzero `Z_j`):

* `M_J(v)` is a product of fixed nonzero field bases raised to integer quadratic exponents in `v` (the `c` base enters via `1-D_v`).
* The factor `X_v-x(K)W_v^2` is **regular** everywhere; at `W_v=0` (i.e. `R_v=O`) it equals `X_v=-W_{v+e}W_{v-e}!=0` (admissible `R_1!=O`); if `W_v!=0`, it vanishes exactly when `x(R_v)=x(K)`, i.e. `R_v=+/-K`.
* Therefore the polynomial quotient `W_{Jv}/W_v=M_J(v)(X_v-x(K)W_v^2)` is regular and nonzero at `R_v=O`, with zero set exactly the nonzero kernel points. Its `v=0` limit is `M_J(0)X_0=c*1=c` (the differential multiplier of `phi`).
* In particular `W_{Jv}(R)=0` iff `R_v in ker phi={O,+/-K}` on the admissible locus, consistent with `R_{Jv}=phi(R_v)` and Zhang's zero criterion.

The proof above is a proof of the covariance identity; the finite-field tests below verify it exactly in many characteristics and in singular/boundary index configurations. The gate support statement for `T=pi_p-1=(A-1)I+BJ` then follows by the same Ward telescope as NOTE.md §3.2, with the extra polynomial factor `(X_v-x(K)W_v^2)`, which is nonzero at every solution endpoint `R_v=O` and at all intermediate endpoints `R_{T_h v}` when `R_v=O` (each `R_{T_h v}=O`).

---

## 3. Two-term ordinary-net expansion and cost accounting

Write a J-step increment as `Delta_h=d_h J` (odd nonzero `d_h`), let `w=d_h v`, and factor `C_{|d_h|,v}` as in Zhang. Using (4),

\[
\frac{W_{d_h Jv}}{W_v}
=\operatorname{sgn}(d_h)\,M_J(w)\,
\big[(x_1-x(K))W_w^2-W_{w+e}W_{w-e}\big]\,
C_{|d_h|,v}. \tag{6}
\]

Thus each J-step contributes **two** ordinary-net summands (coefficient `+(x_1-x(K))` on `W_w^2`, coefficient `-1` on `W_{w+e}W_{w-e}`), both carrying the same scalar quotient product `C_{|d_h|,v}`. There is no new quotient factor and no inversion of `(X_w-x(K)W_w^2)`.

### 3.1 Kernel polynomial and fixed bases

* **Kernel polynomial:** for `D_0=3`, `ker phi={O,+/-K}` gives the degree-1 monic polynomial `psi(x)=x-x(K)`. Since `ker phi` is Frobenius-stable, `x(K) in F_p`; constructing `x(K)` (root of a fixed degree-1 kernel polynomial; for the explicit CM map `phi=1-zeta` on `j=0`, `K=(0,+/-sqrt b)` and `x(K)=0`) costs constant-degree polynomial arithmetic. Coefficient height is `O(n)` bits. No high-degree division polynomial (e.g. full `psi_3` degree 4) is used.
* **Fixed bases, rank `s` (2 or 4):**
  * `mathcal J_J` net bases `W_{t_j}`, `W_{t_i+t_j}`: `s(s+1)/2` values (3 for rank 2, 10 for rank 4), same count as the degree-1 case; entries of `J` are bounded (`|t|<=3`, `D_0=3`), so constant-index net evaluation is polynomial bit time.
  * New kernel bases `psi(R_j)` and `psi(R_i+R_j)`: `s(s+1)/2` values (3 rank 2, 10 rank 4). Must be nonzero (admissibility hypothesis).
  * `c=phi^*omega/omega in F_p^*` (one base with exponent `1-D_v`); the coefficient `x_1-x(K)=psi(R_1)` is already one of the `psi` bases.
  * Total fixed bases: rank 2 grows from `3+beta` (4) to `3 W + 3 psi + c` (7); rank 4 grows from `10+beta` (11) to `10 W + 10 psi + c` (21). All are fixed field elements computed in polynomial time (constant for fixed rank), absorbed in `D_*=2^{O(sqrt n)}`.

### 3.2 `h_0`, `h_1`, terms, lifting, columns, frequencies

Let `T=(A-1)I+BJ` and expand `A-1,B` in odd base `Y` with even digits split; let `t=t_I+t_J<=4m` be the number of pure `I`/`J` steps (`m=ceil(log_Y max(|A-1|,|B|))<=ceil(d/2)` as in the published note). For a gate term from step `h`:

* **Baseline degree 1:** one term per step, per-term ordinary net count `<=2t-1` (`W_{(T_{h+1}+T_h)v+2e}` plus squared `p_j=W_{T_jv+e}^2`, with `p_0=W_e^2=1` dropped).
* **Degree 3:** each scalar step remains one term `<=2t-1`; each J-step splits into `2` terms each adding exactly `2` ordinary nets (`W_w^2` or `W_{w+e}W_{w-e}`), so per-term ordinary net count `<=2t+1`. Total terms `<=t_I+2t_J<=2t` (factor at most 2, hidden in `D_*`). With `t<=4m`, `h_0<=8m+1=4d+O(1)` versus baseline `8m-1=4d-1`: same leading `4d` constant; `+2` nets per J-step summand and at most doubling of summand count. For `D_0=3` the kernel factor has exactly **2** monomials (not `2^{D_0}`).
* **`h_1` (intervals):** `C_{|d_h|,v}` factors as `C_{|a|,Y^j v} prod_{l<j} C_{Y,Y^l v}` with at most `j+1<=m` small quotients. The extra two factors `W_w^2`, `W_{w+e}W_{w-e}` are ordinary nets, not `C` factors. Hence `h_1<=m<=ceil(d/2)<=d/2+1/2` exactly as in the degree-1 CM gate; **no extra interval per J-step or per place**.
* **Lifted degrees:** `W_w`, `W_{w±e}` have indices `w=d_h v`, `w±e`; under the same Zhang column-change encoding their norms stay within `H_W<=Y D_*` (the `±e` shift adds `O(1)` absorbed in `D_*`), while quotient indices keep `H_C<=D_*`. Thus `e_0=h_0H_W^2+(H_C+2)^2 sum b_nu^2` increases by at most a constant factor (<=2 from summand count and `(2t+1)/(2t-1)` per term), and `K<=Y^2 D_*` is unchanged in leading order. No new `Y` power or quotient precision parameter appears.
* **Columns / frequencies / Gaussian dimension:** columns remain the paired rank 4 (or rank 2 for order search); `W_{w±e}` uses existing columns, no new column family. The number of columns `O(a+gd)=O(sqrt n)`, frequency bound `N_f<=D_*Y^4`, node count `D_*Y^2`, outer record `D_*Y^8`, local Gaussian dimension `O(a+gd)`, live memory `D_*Y^2` bits, and all `Y`-powers (`Y^{10}`, `Y^6`, `Y^4`) are unchanged. Therefore the `sqrt(6)` optimization for `h_1<=d/2+O(1)` is unaffected.

### 3.3 Stop conditions / exclusions

* **Uncontrolled kernel / vanishing fixed bases:** if `psi(R_j)=0` or `psi(R_i+R_j)=0` (i.e. a column or pairwise sum is `+/-K` or `O`), (3)-(5) have a zero denominator. This is a fixed finite admissibility exclusion (small CM relation; for prime-order `r` directly gives the logarithm or is excluded, for composite blocks finite exceptional handling). Explicit toy example: on `E:y^2=x^3+4/F_13`, for the dual `phi_hat=1-zeta^2`, every rational paired column `(P,phi_hat(P))` has `P+phi_hat(P)=+/-K` or `O`, so rank-2 paired columns for `phi_hat` are inadmissible at `p=13`; the identity remains valid for admissible non-paired columns, and on `p=31` admissible paired columns pass.
* **Non-monic kernel polynomial:** using `psi_kappa=kappa(x-x(K))` without replacing `c` by `c/kappa` changes the expression by `kappa^{-D_v}` and fails for generic `v` (tested `kappa=2`); the corrected scaling matches 30/30.
* **Wrong differential multiplier/sign:** replacing `c` by `1`, using `c^{D_v-1}`, replacing `X_v-x(K)W_v^2` by `X_v+x(K)W_v^2` or flipping `+W_{v+e}W_{v-e}` all fail on generic vectors (tested, mismatches 13-29/30).
* **No moving denominator / extra interval:** `x(K)` and all fixed bases are independent of the summation variable; the only `v`-dependent factors are ordinary nets and fixed-base quadratic monomials. If one instead introduced a non-scalar quotient `C_{phi,v}`, it would risk extra lifting degree/interval; the two-term expansion avoids it. No stop condition is triggered for `D_0=3` under the stated hypotheses.

---

## 4. Exact finite-field tests performed

`c12_odd_degree_covariance_toy.py` reuses/adapts the confluent-determinant `W_det`, Ward-recurrence `Net`, and `C_regular` code from the published repository scripts. It tests both the polynomial `X_v` form (3) and the divisor-comparison x-form (3') whenever `W_v!=0`, plus direct `W` values computed independently on source/target columns.

| Test family | Curves / maps | Vectors | Failures | Special coverage |
|---|---|---:|---:|---|
| CM `j=0`, rank 2 cov | `E:y^2=x^3+4/F_13`, `beta=3`, `phi=1-zeta`, `c=11`, `K=(0,2)` | 82 | 0 | `R_v=O` 6, kernel hits 6, negatives 56, x-form 76 (6 skipped at `W_v=0`), partial `W_{v±e}=0` 10 |
| CM `j=0`, rank 2 `J` cov | same, paired `(2,5),(8,10)`, `t=3`, `J(u,v)=(-3v,u+3v)` | 81 | 0 | `R_v=O` 3, kernel hits 8, negatives 56, `v=0` limit `c=11` |
| CM `j=0`, rank 4 `J` cov | same, paired `(P,phiP,Q,phiQ)` | 625 | 0 | `R_v=O` 33, kernel hits 56, negatives 544, `v=0` limit `c=11` |
| Dual CM cov | `phi_hat=1-zeta^2`, `c_hat=1-beta^2=5` | 82 | 0 | kernel hits 6, `R_v=O` 6; paired columns at p=13 inadmissible (fixed-base exclusion verified) |
| Dual CM `J` cov | `E:y^2=x^3+5/F_31`, `beta=5`, `phi_hat`, `c=7`, paired rank 2 | 25 | 0 | `R_v=O` 1, kernel hits 2, `v=0` limit `c=7` |
| Non-CM Velu cov | `E:y^2=x^3+x+1 -> E':y^2=x^3+7x/F_13`, kernel `K=(10,6)`, `x(K)=10`, `c=1`, Velu `t=4,u=1,A'=7,B'=0` | 82 | 0 | kernel hits 10, `R_v=O` 6, x-form 76 (6 skipped), partial 8 |
| Inverse-direction Velu cov (dual candidate) | `E':y^2=x^3+7x -> E'':y^2=x^3+3x+12`, kernel `K'=(4,1)`, `c=1`; composes with `phi` to `[-3]` under `E''~E` | 58 | 0 | kernel hits 12, `R_v=O` 4 |
| p-torsion `p=7` | `E:y^2=x^3+5/F_7`, `#E=7=p`, `phi=1-zeta`, `c=6`, `x(K)=0` (K over F_49) | 50 | 0 | `R_v=O` 8, negatives 33, partial 14; no rational K hits as expected |
| p-torsion `p=19` | `E:y^2=x^3+10/F_19`, `#E=19=p`, `phi=1-zeta`, `c=13` | 26 | 0 | `R_v=O` 4, negatives 16, partial 6 |
| Small char `p=5` rank 1 Velu | `E:y^2=x^3+x+1/F_5 -> E':y^2=x^3+x+4`, kernel `K=(2,1)` | 18 | 0 | kernel hits 4, `R_v=O` 2, negatives 8 |

Wrong controls (must fail, all do):

| Control | CM j=0 p13 (mismatches/30) | Non-CM Velu p13 (mismatches/30) |
|---|---:|---:|
| wrong `c=1` | 21 | skipped (`c=1` already) |
| wrong exponent `c^{D_v-1}` | 13 | skipped (`c=1`) |
| wrong `X` sign (`+W_{v+e}W_{v-e}`) | 25 | 26 |
| wrong kernel root `+x(K)` | root 0 on CM curve | 24 |
| wrong factor sign `X+x(K)W^2` | root 0 | 29 |
| wrong leading coefficient `kappa=2`, uncorrected | 26 | 25 |
| corrected `(c/kappa)` scaling | 30/30 match | 30/30 match |

Degree-3 CM matrix gate (`E:y^2=x^3+4/F_13`, `pi=-2-phi`, `T=pi-1=-3I-J`, `T` verified to kill every `E(F_13)` point):

| Gate | Chains (steps) | Vectors | Solutions | Non-solutions | Failures | Solution `p_j` zeros | Non-solution partial-zero | Kernel non-solutions |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| rank 2 paired `(2,5),(8,10)` | `[-3I,-J]`, `[-J,-3I]`, `[-I,-I,-I,-J]` | 49 each | 3 | 46 | 0 | 0 | 0 / 0 / 4 | 4 |
| rank 4 paired `(2,5),(8,10),(5,5),(7,10)` | same three chains | 625 each | 33 | 592 | 0 | 0 | 0 / 0 / 57 | 56 |

Gate checks also verify: `v=0` value `3=-Z_1=-10 mod 13` on all chains/ranks; non-annihilating telescope identity for endpoint `-2I-J` (`46/46` rank2, `113/113` rank4 vectors with `W_v!=0`); two-term expansion equality for every vector; and `h_0` term-count table `t=4 (n_I=3,n_J=1): degree1 terms=4, h_0_max=7; degree3 terms<=5, h_0_max<=9`.

**Aggregate output:** `TOTAL ASSERTIONS: checks=8094 fails=0`; `Runtime: ~1.0 s`; `VERDICT: ALL C12 DEGREE-3 COVARIANCE CHECKS PASSED`.

---

## 5. What is proved vs toy/conditional

**Proved:**
1. Exact degree-3 sigma covariance (1) with constant `c` for monic `psi(x)=x-x(K)` (and `c/kappa` for scaled `psi_kappa`), from the differential `phi^*omega'=c omega` and net normalization.
2. The covariance identities (3)-(3') and paired-column `J` identity (4)-(5); regularity/unit statements on the admissible paired locus, kernel-hit behavior, `v=0` limit `c`, and the two-term ordinary-net expansion (6).
3. Cost accounting: no new fixed quotient factor, `h_1` unchanged, `h_0=O(d)` with the same leading constant, fixed bases/columns/frequencies/Gaussian dimension/Y-powers unchanged (modulo constants hidden in `D_*`). This supplies the missing degree-3 fixed-CM step **conditional on** an explicit `F_p`-rational degree-3 endomorphism (or CM element of norm 3) and nonzero fixed bases, within Zhang's framework as in NOTE.md.

**Toy/conditional only:**
* Finite-field exact checks on curves with `p<=31`, rank 1/2/4, CM and non-CM Velu, dual directions, p-torsion and small characteristic `p=5`; these verify signs, normalization, boundary cases, admissibility exclusions, and the gate support in the tested examples. They are not a machine-checked or general proof for all curves.
* The degree-3 CM matrix gate support is checked explicitly only on `E/F_13` (rank 2 and rank 4); the general support proof follows the same Ward telescope argument as NOTE.md with the extra nonzero factor at solutions, but is not independently formalized here.
* No claim is made for arbitrary `D_0>1` fixed-CM discriminants, non-cyclic/higher-degree kernels, composite odd blocks with vanishing exceptional bases, characteristic 2/3 short-Weierstrass models (not covered by the present short-Weierstrass test code; p=3 ordinary curves require a2!=0), or for the full Zhang analytic pipeline. No generic-curve improvement, no `O(n^{1/3})` claim, no practical attack claim.

---

## 6. Files

* `C12_ODD_DEGREE_COVARIANCE_OPTION.md` — this derivation, cost accounting, test summary, verdict.
* `c12_odd_degree_covariance_toy.py` — deterministic standard-library verification script (reuses/adapts published net code; runtime ~1 s).
* `c12_odd_degree_covariance_output.txt` — saved output (`checks=8094`, `fails=0`, `ALL C12 DEGREE-3 COVARIANCE CHECKS PASSED`).
