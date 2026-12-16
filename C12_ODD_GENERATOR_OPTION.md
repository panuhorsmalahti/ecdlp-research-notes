# C12-11: removing even-degree CM generators by changing the order (`psi = 1 + 2 phi`)

**Task:** `CODEX_NEXT_IDEAS_12.md` direction 11.  
**Published baseline:** `C:\dev\ecdlp-cm-matrix-gate-sqrt6\NOTE.md` (fixed-CM matrix gate, odd-block/admissibility hypotheses, conditional `sqrt(6)` constant).  
**Related predecessor:** `C12_ODD_DEGREE_COVARIANCE_OPTION.md` (degree-3 covariance, `D_0 = 3`).  
**Deliverables (only these files were created):** `C12_ODD_GENERATOR_OPTION.md`, `c12_odd_generator_toy.py`, `c12_odd_generator_output.txt`. No existing file was modified.

---

## 0. Bottom line

| Item | Verdict |
|---|---|
| Order change | For any integral `phi` in a quadratic CM order (`phi^2 - t phi + d = 0`), `psi = 1 + 2 phi` has `D_0 = N(psi) = 1 + 2t + 4d`, **always odd**. If `pi = A + B phi`, then exactly `2(pi - 1) = (2A - 2 - B) I + B psi`. |
| Parity of `B` | `pi - 1 = (A - 1 - B/2) I + (B/2) psi`. If `B` is **even**, the undoubled endpoint `pi - 1` is already integral in `Z[psi]` and has differential `-1`. If `B` is **odd**, `pi - 1` has half-integer `psi`-coefficient and **doubling is necessary** to write an integral `(I, psi)` endpoint; `T' = 2(pi - 1) = A' + B psi` has differential `-2`. |
| Differential / orientation | `psi^*omega = (1 + 2 beta) omega` for `beta = phi^*omega/omega`. Orientation `A + B beta = 0 (mod p)` is equivalent to `A' + B' beta_psi = -2 (mod p)` with `beta_psi = 1 + 2 beta`. Since `p > 2`, `-2` is a unit, so `T' = 2(pi - 1)` is separable/étale at `O`. |
| Odd-degree covariance | For **any separable odd-degree** `D_0 = 2m + 1` isogeny, the kernel is principal in divisor terms (`K` has no 2-torsion), with monic kernel polynomial `P_K(x)` of degree `m = (D_0 - 1)/2`. The covariance factor is `P_K^{hom}(X_v, W_v^2) = prod_r (X_v - x_r W_v^2) = W_v P_K(x(R_v)) W_v^{D_0 - 1}`; it is regular, nonzero at `R_v = O`, and vanishes exactly at `R_v in K \ {O}`. No even-kernel correction is ever invoked for `psi`-paired columns. |
| Kernel polynomial normalization | If a raw kernel polynomial `psi_kappa = kappa P_K` is used, the front constant must be `(c/kappa)^{1 - D_v}` together with the raw factors (equivalently `kappa` cancels when converted back to the monic formula). For the standard division polynomial `psi_{D_0}`, the raw leading coefficient is `D_0`, so `p | D_0` is excluded (non-invertible normalization and p-primary kernel). |
| Even-degree obstruction | For an even cyclic kernel `K` with unique 2-torsion point `T_2`, `sum_{T in K\{O}} T = T_2 != O`. Hence no rational function on `E` (in particular no polynomial in `x`) has divisor `sum_{T in K\{O}} [T] - (D_0 - 1)[O]`; `sigma_{E'}(cz)/sigma_E(z)^{D_0}` has a non-principal divisor class. Naive even-degree covariance with `P_K(x) = x - x(T_2)` fails numerically on all tested degree-two examples. Any repair needs extra 2-torsion/theta-characteristic data, not fixed-basis ordinary-net factors. |
| Annihilation / support / gate | On any odd-order group (`[2]` invertible, e.g. odd block of odd order `r`), `ker(2T) = ker(T)`: `2(pi - 1)` kills exactly the same points as `pi - 1`. On groups with 2-torsion, `ker(2T)` is generally strictly larger; the odd-block removal is necessary. The gate support proof is unchanged because `T'` annihilates all rational points and is étale at `O` (differential `-2 != 0`); at `v = 0` the gate value scales from `-Z_1` to `-2 Z_1` (`d_T * 2 y_1`), still nonzero. |
| Degree-two generator constants | For `d = N(phi) = 2`, `|t| <= 2` and `D_0 = 9 + 2t in {5, 7, 9, 11, 13}` (traces `t = -2, -1, 0, 1, 2`), so `m = (D_0 - 1)/2 in {2,3,4,5,6}` and the homogeneous kernel factor expands into `2^m in {4, 8, 16, 32, 64}` ordinary-net monomials. |
| Cost impact at fixed `D_0` | Kernel polynomial construction, fixed bases, `J_psi` matrix entries and expansion size are all `O(1)` for fixed CM and fixed generator. `h_1 <= ceil(d/2) + O(1)` unchanged (no new interval per `psi`-step); `h_0` leading `4d` unchanged (additive `+D_0 - 2` fixed constant); expanded summand count multiplied by at most `2^m`, a fixed constant absorbed in `D_*`; columns, frequencies, node count, outer record, live memory, local Gaussian dimension and all `Y`-powers unchanged. Leading constant `sqrt(6)` is preserved **for fixed CM order and fixed even-degree generator**, conditional on Zhang's framework. |
| Toy verification | **3,979 assertions, 0 failures**, deterministic stdlib runtime ~0.7 s (`c12_odd_generator_output.txt`). Covers exact quadratic-order algebra (8 orders, 648 `pi` values), degree-two generator table (`t = -2..2`), j=1728 Gaussian (`phi = 1+i`, `phi = -1+i`) and j=0 Eisenstein (`phi = 2 zeta`) finite-field examples with both parities of `B`, odd-degree covariance for `D_0 = 5, 13`, kappa controls, naive even-degree failures, gate support/telescope/v=0 values, wrong endpoint/sign/parity/orientation controls, admissibility exclusions (`p=29,43,109,139`) and small-characteristic exceptions (`p=13,5`). |
| Verdict | The order change **removes every even-kernel correction** at the level of odd-degree covariance and gate support for fixed CM + fixed even-degree generator, with explicit small-characteristic/admissibility exclusions. It supplies **more fixed orders at the same conditional constant**, not a generic-curve improvement, not `O(n^{1/3})`, and not a practical claim. |

---

## 1. Exact algebra in quadratic CM orders

Let `O` be an order in an imaginary quadratic field with generator `phi` satisfying

\[
\phi^2 - t\phi + d = 0,\qquad t=\operatorname{Tr}(\phi)\in\mathbb Z,\quad d=N(\phi)\in\mathbb Z_{>0},\quad \Delta=t^2-4d<0.
\]

For `alpha = a + b phi`: `Tr(alpha) = 2a + b t`, `N(alpha) = a^2 + a b t + b^2 d`.

### 1.1 `psi = 1 + 2 phi`

Set `psi = 1 + 2 phi`, with coordinates `(1,2)` in the basis `(1,phi)`. Then:

\[
T_1:=\operatorname{Tr}(\psi)=2+2t,\qquad D_0:=N(\psi)=1+2t+4d.
\]

* **Odd norm:** `D_0 = 1 + 2(t + 2d)`, hence `D_0 ≡ 1 (mod 2)` for every integral `phi`. Moreover `D_0 ≡ 1 (mod 4)` if `t` is even and `D_0 ≡ 3 (mod 4)` if `t` is odd.
* **Suborder:** `Z[psi] = Z + 2 Z phi` has index 2 in `Z[phi]`; its basis `(1,psi)` has discriminant `T_1^2 - 4 D_0 = 4(t^2 - 4d) = 4 Delta`, and `psi^2 = T_1 psi - D_0`.
* **Kernel module:** If `phi` generates `O` (so `O = Z[phi]`), multiplication by `psi` has matrix `[[1, -2d], [2, 1+2t]]` on `(1,phi)`, determinant `D_0`, and gcd of entries 1. Smith normal form is `diag(1, D_0)`, so `O/(psi) ≅ Z/D_0` is cyclic. More generally, if `O` has basis `(1,tau)` and `phi = a + b tau`, then `psi = (1+2a) + 2b tau`; cyclicity holds iff `gcd(1+2a, 2b) = 1` (failures occur for `phi` not generating `O`, e.g. `phi = 1+3i` gives `psi = 3+6i`, non-cyclic kernel of order 45). If `End(E) = O` and `O = Z[phi]`, `ker psi` is cyclic of order `D_0`.
* **j=0 / j=1728:** For `j=0`, `O = Z[zeta_3]` (`zeta^2+zeta+1=0`); even-degree endomorphisms require `phi = 2 gamma` (since `N(a+b zeta) = a^2-ab+b^2` is even only when `a,b` are both even). Examples: `phi = 2 zeta` has `(t,d) = (-2,4)`, `D_0 = 13`; scalar `phi = 2` has `(t,d)=(4,4)`, `D_0 = 25`. For `j=1728`, `O = Z[i]`; degree-two elements `phi = ±1 ± i` have `(t,d) = (±2,2)`, `D_0 = 13` for `1+i` and `D_0 = 5` for `-1+i`.
* **Degree-two generator table:** `d = 2` gives `t^2 - 8 < 0`, so `t in {-2,-1,0,1,2}`:

| `t` | discriminant | example order / `phi` | `D_0 = 9+2t` | `m=(D_0-1)/2` | `2^m` ordinary-net terms |
|---:|---:|---|---:|---:|---:|
| -2 | -4 | `Z[i]`, `phi = -1+i` | 5 | 2 | 4 |
| -1 | -7 | `O_{-7}`, `phi = -theta` (`theta=(1+sqrt(-7))/2`) | 7 | 3 | 8 |
| 0 | -8 | `Z[sqrt(-2)]`, `phi = sqrt(-2)` | 9 | 4 | 16 |
| +1 | -7 | `O_{-7}`, `phi = theta` | 11 | 5 | 32 |
| +2 | -4 | `Z[i]`, `phi = 1+i` | 13 | 6 | 64 |

Note `d` even does not imply `t` even: `O_{-7}` has even-norm element of odd trace, giving `D_0 = 7, 11`. Also `D_0 = 9` is composite odd (`O/(psi) ≅ Z/9` in the order generated by `phi`).

### 1.2 Doubling identity and parity of `B`

If `pi = A + B phi` (`A,B in Z`), then in `O` and in `Z[psi]`:

\[
\boxed{\ 2(\pi-1)=2(A-1+B\phi)=(2A-2-B)+B(1+2\phi)=(2A-2-B)\,I+B\,\psi\ } \tag{1.1}
\]

With `A' = 2A - 2 - B` and `B' = B`, this is `T' = 2(pi - 1) = A' I + B' psi`.

Using `phi = (psi - 1)/2`:

\[
\pi - 1 = \Big(A - 1 - \frac B2\Big) I + \frac B2\,\psi. \tag{1.2}
\]

* **`B` even:** `pi - 1` lies in the suborder `Z[psi]` with integer coefficients `(A - 1 - B/2, B/2)`; using the undoubled endpoint is allowed and has differential `-1`. The doubled endpoint (1.1) is also valid (differential `-2`).
* **`B` odd:** `pi - 1` has half-integer coefficients in `Z[psi]`. No integer `(u,v)` gives `pi - 1 = u + v psi` because `2v = B` is impossible; doubling (1.1) is the minimal clearing of denominators to an `(I, psi)` endpoint. Alternatively `2(pi-1)` clears it; multiplying by 2 is the only scalar multiple needed.

### 1.3 Differential, orientation, separability, prime-to-`p`

Let `omega` be the invariant differential on `E/F_p`, and let `beta = phi^*omega/omega in F_p` (for an `F_p`-rational `phi`). Pullback is a ring homomorphism, so

\[
\psi^*\omega=(1+2\phi)^*\omega=(1+2\beta)\omega,\qquad \beta_\psi=1+2\beta.
\]

If `pi = A + B phi` is the `p`-power Frobenius, its differential is `0`, so orientation is

\[
A+B\beta\equiv 0\pmod p. \tag{1.3}
\]

For `T' = A' + B' psi` with `A' = 2A-2-B`, `B'=B`:

\[
A'+B'\beta_\psi=2A-2-B+B(1+2\beta)=2(A-1+B\beta)\equiv -2\pmod p. \tag{1.4}
\]

Equivalently, `2 pi = (A'+2) + B' psi` has differential `A'+2+B' beta_psi = 0`. Since `p>2`, `-2` is a unit, so `T' = 2(pi-1)` is **étale/separable at `O`** and has differential multiplier `-2`.

**Separability and prime-to-`p` conditions for `psi`:**

* The standard sufficient condition is `p ∤ D_0`: then `N(psi) mod p = (1+2 beta)(1+2 beta_bar) != 0`, so `1+2 beta != 0` (separable) and `D_0` is prime to `p` (kernel étale, division polynomial leading coefficient `D_0` invertible mod `p`, standard factorization/normalization valid).
* The exact separability condition is `1+2 beta != 0 (mod p)`. Since `D_0 ≡ (1+2 beta)(1+2 beta_bar) (mod p)`, `p | D_0` can occur with `1+2 beta != 0` only when `1+2 beta_bar ≡ 0` but `1+2 beta != 0`; then `psi` is separable of degree divisible by `p` (kernel includes p-torsion). This is still a **p-primary exception** (division polynomial `psi_{D_0}` leading coefficient `0 mod p`, kernel divisible by `p`, conflicts with `p ∤ Y`/p-primary removal). We therefore exclude `p | D_0` outright.
* If `p | (1+2 beta)`, `psi` is inseparable (differential zero, kernel scheme non-reduced); covariance with reduced kernel polynomial fails.
* `p = 2` is excluded (`D_0` odd but doubling/differential sign; short-Weierstrass requires `p>3`); `p = 3` excluded by the short-Weierstrass model and `j=0` disc `-3`; `p` dividing the conductor/discriminant or supersingular `j=0` (`p ≡ 2 mod 3`) / `j=1728` (`p ≡ 3 mod 4`) curves are outside the ordinary CM family.

**Explicit exceptions checked in the toy:**

* `j=1728, phi=1+i, psi=3+2i, D_0=13`, `p=13, i_p=5`: `psi^*omega = 3+2*5 = 13 = 0`; `psi = pi_13` is the purely inseparable Frobenius (fixes every rational point, no nonzero rational kernel point). Excluded.
* `j=0, phi=2 zeta, psi=1+4 zeta, D_0=13`, `p=13`: root `beta=3` gives `1+4*3=13=0` (inseparable); root `beta=9` gives `1+4*9=11 != 0` (separable) but `p | D_0`, still excluded.
* `p=5, phi=-1+i, psi=-1+2i, D_0=5`: `i_p=3` gives differential `0` (inseparable); `i_p=2` gives differential `3 != 0` (separable) but `p | D_0`, excluded.

### 1.4 Multiplying `T` by 2: annihilation, kernel, support, gate

Let `T = pi - 1` and `T' = 2T = 2(pi - 1)`.

* **Annihilation:** Both kill every `F_p`-rational point because `T` does (`pi` is Frobenius, identity on `E(F_p)`). The matrix endpoint `T' = A' I + B' J_psi` acts on paired columns by `R_{T'v} = T'(R_v)`; identity (1.1) was verified as point maps in every finite-field toy case.
* **Kernel on an odd-order group:** If `G` has odd order `N_0` and `T: G -> G` is any endomorphism (or matrix action), then `ker(2T) = ker(T)`. Indeed `2T(P) = O` implies `T(P)` has order dividing both 2 and `N_0`, hence `T(P) = O`; the converse is immediate. Equivalently `[2]` is invertible in `Z/N_0 Z` (for odd prime `r`, `gcd(2,r)=1`). The toy exhaustively checks actual `J_psi` and doubled-endpoint matrices on odd groups `Z/n` (or `Z/n x Z/m`, `n,m` odd), 70 checks, all `ker(2M) = ker(M)`.
* **Failure on even-order groups:** For even groups with 2-torsion, `ker(2T)` is generally strictly larger: e.g. `P` with `T(P)` a nonzero 2-torsion point is killed by `2T` but not by `T`. Toy checks 51/80 even group/matrix pairs show strict inclusion. Hence removal of the 2-primary component (odd block) is **required** for `2(pi-1)` to kill exactly the same points as `pi-1` in general. (For Frobenius `pi-1` itself, both vanish on all rational points; the distinction is the general endomorphism/kernel statement and the support proof's odd-block hypotheses.)
* **Gate support:** In `Omega_CM(v) = (W_{T'v}/W_v) W_{T'v+2e} prod p_j`, at a non-solution rational `R_v != O`, `W_v != 0` and `T'(R_v) = O`, so `W_{T'v} = 0` and `Omega = 0`. At a solution `R_v = O`, `W_v = W_{T'v} = 0`; the regularized quotient `W_{T'v}/W_v` has finite nonzero limit equal to the differential multiplier of `T'`, namely `-2 != 0` (vs `-1` for `T`). Also `W_{T'v+2e}` is nonzero because `R_{T'v+2e} = 2 R_1 != O` (admissibility `2P != O`), and all intermediate `p_j = W_{T_j v+e}^2 != 0`. Thus support `Omega(v) != 0 iff R_v = O` holds for `T'` too.
* **`v = 0` value:** By the same computation as in NOTE/C12-10, at `v=0` the gate equals `d_T * W_{2e} = d_T * 2 y_1`, where `d_T` is the differential multiplier of the endpoint. For `T` (B even undoubled) this is `-1 * 2 y_1 = -Z_1`; for `T' = 2(pi-1)` it is `-2 * 2 y_1 = -2 Z_1`. The toy verifies this in every gate chain.

---

## 2. Odd-degree covariance and kappa normalization

### 2.1 General odd `D_0 = 2m+1`

Let `psi: E -> E'` be a separable isogeny of **odd degree** `D_0 = 2m+1`, `K = ker psi` of order `D_0`, `psi^*omega' = c omega` (`c != 0`). Because `D_0` is odd, `K` has no nonzero 2-torsion. The pairs `{T,-T}` partition `K \ {O}` and `sum_{T in K\{O}} T = O`. Define the monic kernel polynomial

\[
P_K(x)=\prod_{\{T,-T\}\subset K\setminus\{O\}}(x-x(T)),\qquad \deg P_K = m=\frac{D_0-1}{2}. \tag{2.1}
\]

Its roots are distinct (`x(T)=x(T')` iff `T'=±T`), and on `E`:

\[
\operatorname{div}(P_K(x(z)))=\sum_{T\in K\setminus\{O\}}[T]-(D_0-1)[O]. \tag{2.2}
\]

Since this divisor has degree 0 and sum of points `O`, it is principal. The sigma identity, with the same normalization `sigma(z)=z+O(z^5)`, is

\[
\boxed{\ \sigma_{E'}(c z)=c\,\exp(qz^2)\,P_K(x(z))\,\sigma_E(z)^{D_0}\ } \tag{2.3}
\]

because at `z=0`: LHS `~ c z`; RHS `c * z^{-2m} * z^{D_0} = c z`. If a scaled kernel polynomial `psi_kappa = kappa P_K` (`kappa != 0`) is used, (2.3) becomes

\[
\sigma_{E'}(c z)=\frac{c}{\kappa}\exp(qz^2)\,\psi_\kappa(x(z))\,\sigma_E(z)^{D_0}. \tag{2.3'}
\]

### 2.2 Net covariance

With `A_j(v) = 2v_j^2 - v_j sum_i v_i`, `B_{ij}(v)=v_i v_j`, `D_v = sum_j A_j + sum_{i<j} B_{ij}`, applying (2.3) to the net arguments and using the quadratic identity cancels every `exp(qz^2)` factor:

\[
W_v^{E'}(\psi(R))
=c^{1-D_v}\,P_K(x(R_v))\,W_v^E(R)^{D_0}
\prod_j P_K(x(R_j))^{-A_j(v)}
\prod_{i<j}P_K(x(R_i+R_j))^{-B_{ij}(v)}. \tag{2.4}
\]

Here `W_v^{E'}(\psi(R))` is the net on target columns `psi(R_j)`. Using `X_v = x_1 W_v^2 - W_{v+e}W_{v-e} = x(R_v) W_v^2` and `W_v^{D_0}=W_v^{2m+1}`,

\[
P_K(x(R_v))\,W_v(R)^{D_0}=W_v(R)\,P_K^{hom}(X_v,W_v^2),\qquad
P_K^{hom}(X_v,W_v^2):=\prod_{r=1}^m (X_v-x_r W_v^2). \tag{2.5}
\]

Hence the regularized form is

\[
\boxed{\ 
W_v^{E'}(\psi(R))
=c^{1-D_v}\,W_v^E(R)\,P_K^{hom}(X_v,W_v^2)\,
\prod_j P_K(x(R_j))^{-A_j(v)}
\prod_{i<j}P_K(x(R_i+R_j))^{-B_{ij}(v)}
\ } \tag{2.6}
\]

with the denominator convention that the fixed bases `P_K(x(R_j))`, `P_K(x(R_i+R_j))` must be nonzero (admissibility: no column or pairwise sum lies in `K`; also no column/sum equals `O`). Equivalently, when `W_v != 0`, (2.4) is the x-form.

**Paired columns:** If `psi` is an endomorphism of `E`, `J = J_psi` is its matrix on paired columns `R = (P, psi(P), ...)`, and `R_{Jv} = psi(R_v)`. Zhang's change-of-variables factor `mathcalJ_J(v)` gives

\[
W_{Jv}(R)=M_\psi(v)\,P_K^{hom}(X_v,W_v^2)\,W_v(R),\qquad
M_\psi(v)=\mathcalJ_J(v)\,c^{1-D_v}\prod_j P_K(x(R_j))^{-A_j(v)}\prod_{i<j}P_K(x(R_i+R_j))^{-B_{ij}(v)}. \tag{2.7}
\]

For rank 2, `J_psi(u,v)=(-D_0 v, u+T_1 v)`; for rank 4 the same blocks repeat. The fixed bases are `s(s+1)/2` evaluations of `P_K` at the source column and pairwise-sum `x`-coordinates (3 for rank 2, 10 for rank 4), plus the `s(s+1)/2` fixed `W`-bases of `mathcalJ_{J_psi}` (indices of size `O(D_0)`), plus `c` with exponent `1-D_v` and the fixed `x_1`-coefficients in the expanded factor. All are fixed field elements independent of `v`.

**Regularity and zero set on admissible paired columns:**

* `P_K^{hom}` is a polynomial in `X_v` and `W_v^2`, hence regular at `W_v=0`. At `R_v = O` (`v=0` if columns generate), `W_v=0` and `X_v = -W_{v+e}W_{v-e} != 0` (admissible columns), so `P_K^{hom} = X_v^m != 0`.
* When `W_v != 0`, `P_K^{hom}=0` iff `x(R_v)=x_r` for some kernel pair `{T,-T}`, i.e. `R_v in K \ {O}` (using no 2-torsion in `K` and distinct roots), matching target zero `W_v^{E'}(psi(R))=0` iff `R_v in K`.
* Thus `W_{Jv}/W_v = M_\psi(v) P_K^{hom}` is regular and nonzero at `R_v=O`; at `v=0` its value is `M_\psi(0) X_0^m = c * 1 = c`, the differential multiplier of `psi`.

**Kappa normalization:** Write `psi_kappa = kappa P_K`, `kappa != 0`. The raw-factor covariance formula is

\[
W_v^{E'}(\psi(R))
=\Big(\frac{c}{\kappa}\Big)^{1-D_v} P_\kappa(x(R_v))\,W_v(R)^{D_0}
\prod_j P_\kappa(x(R_j))^{-A_j(v)}
\prod_{i<j}P_\kappa(x(R_i+R_j))^{-B_{ij}(v)}. \tag{2.8}
\]

Equivalently, in X-form the raw numerator is `kappa * W_v * P_K^{hom}(X_v, W_v^2)` and the raw denominator bases are `kappa * P_K(...)`; the total kappa exponent `(D_v - 1) + 1 - D_v = 0` cancels exactly. Therefore:

* `front (c/kappa)^{1-D_v}` with **raw** `kappa P_K` factors matches the monic formula for every `v`.
* `front c^{1-D_v}` with raw factors is wrong by `kappa^{1-D_v}` (tested, mismatches 14-16/24).
* `front (c/kappa)^{1-D_v}` with **monic** factors is wrong by `kappa^{D_v-1}` (tested, mismatches 14-16/24).
* For the standard division polynomial `psi_{D_0}` of degree `(D_0^2-1)/2`, leading coefficient is `D_0`. Splitting `psi_{D_0} = (D_0 P_K) * Q_monic` (verified by exact polynomial division for `D_0=5,13`) shows the raw kernel factor has `kappa = D_0`, so `p | D_0` makes `kappa` non-invertible and is excluded; when `p ∤ D_0`, `c/D_0` normalization works (tested 24/24).

### 2.3 Ordinary-net expansion (`2^m` terms)

Using `X_v = (x_1 W_v^2) - (W_{v+e}W_{v-e})`, each factor is two-term:

\[
X_v-x_r W_v^2=(x_1-x_r)W_v^2-W_{v+e}W_{v-e}. \tag{2.9}
\]

Expanding the product gives at most `2^m` ordinary-net monomials:

\[
P_K^{hom}(X_v,W_v^2)
=\sum_{S\subseteq\{1,\dots,m\}}
(-1)^{|S|}\Big(\prod_{r\notin S}(x_1-x_r)\Big)
W_v^{2(m-|S|)}(W_{v+e}W_{v-e})^{|S|}. \tag{2.10}
\]

Each monomial uses only `W_v`, `W_{v+e}`, `W_{v-e}` and fixed scalar coefficients (no new column family, no quotient factor, no inversion of `P_K^{hom}`). For `D_0=5,13`, the toy checks (2.10) against (2.5) for every covariance vector.

### 2.4 Even-degree obstruction and comparison with the undoubled endpoint

For a cyclic kernel `K` of even order `D_0 = 2m`, let `T_2` be its unique order-2 point. Then `K\{O} = {T_2} ∪ pairs {T,-T}` and

\[
\sum_{T\in K\setminus\{O\}} T = T_2 \neq O.
\]

The divisor `sum_{T in K\{O\}}[T] - (D_0-1)[O]` has degree 0 but point-sum `T_2 != O`, so it cannot be the divisor of a rational function on `E`. Consequently `sigma_{E'}(c z)/sigma_E(z)^{D_0}` is not an elliptic function times `exp(qz^2)`; it is a section of a nontrivial degree-0 line bundle (2-torsion class). A polynomial `P_K(x)` cannot supply the missing factor: at `T_2` every `x-x(T_2)` has even order of vanishing (`div(x-x(T_2))=2[T_2]-2[O]`), whereas the required zero at `T_2` has order 1 (in `(2.4)` the sigma numerator has a simple zero at every kernel point including `T_2`). Repair requires extra 2-torsion/theta-characteristic data (or a `y`-dependent factor with compensating zeros/poles at the other two 2-torsion points), i.e. an **even-kernel correction** not expressible by the x-based fixed-basis ordinary-net factor.

Toy verification (degree-two `phi`):
* `phi` has kernel `{O,T_2=(0,0)}` on `E: y^2=x^3+A x`; `phi(T_2)=O`.
* The naive even formula with `P_K(x)=x-x(T_2)` predicts `W_v(phi R) = c_phi^{1-D_v}(X_v - x(T_2)W_v^2) * mon` (no `W_v` factor), and the odd-style variant adds `W_v`; both fail:
  * `p=29, phi=-1+i`: naive mismatches `22/25`, odd-style `16/25`, x-form `19/22`.
  * `p=101, phi=1+i`: `19/25`, `16/25`, `18/24`.
  * `p=113, phi=1+i`: `21/25`, `18/25`, `20/24`.
  * `p=109, phi=1+i`: `22/25`, `18/25`, `21/24`.

**Comparison of endpoints:**

| Endpoint | Integral in `Z[psi]`? | Covariance used | Differential at `O` | Status |
|---|---|---|---|---|
| `T_phi = (A-1)I + B J_phi` (direct undoubled in `phi`-basis) | Yes in `phi` | even-degree `phi` covariance attempted | `-1` | **Fails** odd-degree covariance: requires even-kernel correction; naive even factors fail numerically. |
| `T = pi-1 = (A-1-B/2)I + (B/2)J_psi` | **Only if `B` even** | odd-degree `psi` covariance | `-1` | **Works** when `B` even (tested gates with `d_T=-1`, `v=0` value `-Z_1`). |
| `T' = 2(pi-1) = (2A-2-B)I + B J_psi` | **Always** | odd-degree `psi` covariance | `-2` | **Works for both parities of `B`**; no even-kernel correction; `v=0` value `-2Z_1`. |

For `B` odd, the undoubled `pi-1` has half-integer `psi`-coordinates; rounding/flooring gives a wrong endomorphism that fails annihilation on `all` tested curves (toy gate/structure checks). For `B` even, the toy runs gates for both the undoubled endpoint (`d_T=-1`) and doubled endpoint (`d_T=-2`), confirming both work.

---

## 3. Finite-field toy tests performed

`c12_odd_generator_toy.py` reuses/adapts the confluent-determinant `W_det`, Ward-recurrence `Net`, `C_regular` and division-polynomial code from the published scripts/C12-10. All arithmetic is exact in `F_p`; all test points/columns are `F_p`-rational except the explicitly noted exclusions. No random choices; deterministic output.

### 3.1 Exact quadratic-order algebra

Orders `Z[zeta_3]` (j=0), `Z[i]` (j=1728), `O_{-7}`, `O_{-8}`, `O_{-11}`, `O_{-15}`, `O_{-20}`, `O_{-24}`; `A,B in [-4,4]` (648 `pi` values). Verified: `D_0` formula and oddness, `D_0 mod 4` parity rule, `T_1=2+2t`, `disc(Z[psi])=4 disc`, `psi^2-T_1 psi+D_0=0`, doubling identity, `Z[psi]`-integrality iff `B` even, `O/(psi)` cyclic via SNF, degree-two table `D_0=5,7,9,11,13`, and even-degree examples `phi=2 zeta` (`D_0=13`), `phi=2` (`D_0=25`). Also `j=0 phi=1-zeta` (`D_0=19`) and `j=1728 phi=1+2i` (`D_0=25`) consistency.

### 3.2 Small-characteristic / `p | D_0` exceptions

Explicit tests (0 failures):
* `p=13, j=1728, phi=1+i, psi=3+2i, D_0=13=p`: `psi^*omega=0`; on the `#E=8` curve, `psi=pi_13` fixes every rational point and has no nonzero rational kernel point (purely inseparable Frobenius). Excluded.
* `p=13, j=0, phi=2 zeta, psi=1+4 zeta, D_0=13=p`: root `beta=3` gives differential `0` (inseparable); root `beta=9` gives differential `11 != 0` but `p|D_0` (p-primary exception). Excluded.
* `p=5, j=1728, phi=-1+i, psi=-1+2i, D_0=5=p`: `i_p=3` gives differential `0`; `i_p=2` gives differential `3 != 0` but `p|D_0`. Excluded.

### 3.3 Active finite-field cases (odd covariance, kappa, naive even, gates)

Notation: `pi = A + B phi`; `A' = 2A-2-B`, `B' = B`; `c = psi^*omega/omega`; rank-2 covariance grid radius 2 (`25` vectors, 1 `R_v=O`, 2-4 kernel hits, 16 negatives); rank-2 paired gate grid radius 1 (`9` vectors, 1 solution, 8 non-solutions).

| Case | Curve / map | `#E` | `phi` (deg) | `D_0` | `B` parity | `pi=(A,B)` | `c` | `(A',B')` | Cov. vecs / hits | Naive even mismatches | Gate result |
|---|---|---:|---|---:|---|---:|---:|---|---|---|---|
| j1728 `p=29` | `y^2=x^3+4x`, `i_p=17`, `phi=-1+i` | 40 | deg 2 | 5 | even (`2`) | `(-3,2)` | 4 | `(-10,2)` | 25 / 4 K-hits | 22/25 | 3 doubled chains (len 4,4,6) + 2 undoubled chains (len 2,4): 0 fails; `v0=2` vs `1` |
| j1728 `p=101` | `y^2=x^3+4x`, `i_p=10`, `phi=1+i` | 104 | deg 2 | 13 | even (`-10`) | `(9,-10)` | 23 | `(26,-10)` | 25 / 4 K-hits | 19/25 | 3 doubled (len 6,6,14) + 2 undoubled (len 4,8): 0 fails; `v0=49` vs `75` |
| j1728 `p=113` | `y^2=x^3+3x`, `i_p=98`, `phi=1+i` | 130 | deg 2 | 13 | odd (`7`) | `(-15,7)` | 86 | `(-39,7)` | 25 / 2 K-hits | 21/25 | 3 doubled chains (len 8,8,16): 0 fails; `v0=105` |
| j0 `p=181` | `y^2=x^3+6`, `zeta_beta=48`, `phi=2 zeta` | 208 | deg 4 | 13 | even (`2`) | `(-11,2)` | 12 | `(-26,2)` | 25 / 4 K-hits | n/a (deg 4) | 3 doubled (len 6,6,12) + 2 undoubled (len 4,6): 0 fails; `v0=85` vs `133` |

All active case checks:
* Structure: `#E = p+1-Tr(pi)`, `pi(P)=P` for every rational point, `phi^2-t phi+d=0` and `psi^2-T_1 psi+D_0=0` on all points, orientation `A+B beta=0`, `beta_psi=1+2 beta=c != 0`, `p ∤ D_0`, `A'+B' beta_psi=-2`, identity `2(pi-1)=A'I+B'psi` on all points, undoubled `pi-1` equality/differential `-1` iff `B` even, rounded wrong endpoint fails iff `B` odd, kernel has `D_0-1` nonzero rational affine points and `(D_0-1)/2` distinct `x`-roots, `P_K` divides `psi_{D_0}`, `psi_{D_0}` leading coefficient `D_0`, quotient normalized monic.
* Odd covariance: `wvp = c^{1-D_v} wv P_K^{hom}(X_v,W_v^2) mon` and x-form `c^{1-D_v} P_K(x(R_v)) wv^{D_0} mon` on all grid vectors; `2^m` ordinary-net expansion equality; at `R_v=O`, `wv=wvp=0`, `X_v != 0`, `P_K^{hom}=X_v^m != 0`; kernel hits have `wv != 0`, `wvp=0`, factor `0`; other non-solutions nonzero; `v=0` boundary `X=1`, factor `1`.
* Kappa controls: raw `kappa=2` with `(c/2)^{1-D_v}` matches 24/24; uncorrected raw `c^{1-D_v}` mismatches 14-16/24; `(c/2)^{1-D_v}` with monic factors mismatches 14-16/24; raw factor `D_0 P_K` (from `psi_{D_0}`) with `(c/D_0)^{1-D_v}` matches 24/24.
* Wrong covariance controls: wrong `X` sign mismatches 20-22/24; kernel factor overall sign 20-22/24; `c=1` 14-16/24; omitted `W_v` 16-19/24.
* Gate: `R_{Jv}=psi(R_v)` for every grid vector; `Omega(v) != 0 iff R_v=O` on every chain; all solution `p_j` nonzero (`sol_pzero=0`); `v=0` equals `d_T * 2 y_1`; non-annihilating telescope identity equals `(W_{Tv}/W_v) W_{Tv+2e} prod p_j` (8/8 vectors per case); wrong parity shift `(A',B'+1)` fails annihilation and gate support (`6-7/9` mismatches); flipped-B sign control fails annihilation/gate on `p=113` (`104/129` ann, `7/9` gate); on even-`B` cases `2B' psi` kills the small rational image so flipped-B is accidentally annihilating, recorded as degenerate and covered instead by conjugate orientation (ann failures 32-192/207) and parity shift; conjugate orientation fails annihilation in all cases; wrong undoubled psi-basis substitution fails annihilation in all cases; wrong undoubled `phi`-basis endpoint is covered by naive even-degree covariance failures.

### 3.4 Admissibility / fixed-base exclusions observed (stop rule examples)

| Case | Reason for exclusion |
|---|---|
| j1728 `p=29`, `D_0=13`, `B=5` odd (`E:y^2=x^3+2x`, `#E=26`) | `|image psi| = 2`: every target column is `O` or the 2-torsion point (`y=0`), so rank-2 target x-distinct/nonzero-y admissibility fails; paired columns also inadmissible (`psi(P)` 2-torsion). |
| j0 `p=43`, `D_0=13`, `B=-3` odd (`E:y^2=x^3+2`, `#E=52`) | `|image psi| = 4`; the image 2-primary is `(Z/2)^2`, all nonzero image points are 2-torsion (`y=0`), so target admissibility fails. |
| j1728 `p=109`, `D_0=13`, `B=-3` odd (`#E=130`) | Direct rank-2 covariance works (`25` vectors, 2 K-hits), but all 96 primary paired candidates `(P,psi(P))` have `P+psi(P) in K`; equivalently `psi(1+psi)` kills the rational image, so the fixed base `W_{t_1+t_2}=0` and `P_K(x(P+psi(P)))=0`. Paired gate inadmissible at `p=109`. |
| j0 `p=139`, `D_0=13`, `B=5` odd (`#E=156`) | Same paired fixed-base exclusion: direct covariance works (`25` vectors, 4 K-hits, 4 partial), all 96 primary paired candidates have `P+psi(P) in K` and `W_{t_1+t_2}=0`. |

These are genuine input admissibility exclusions, not identity failures: direct covariance still passes in the `p=109,139` cases; moving to `p=113` (j1728 B odd) and `p=181` (j0 B even) gives admissible paired columns and full gate tests.

### 3.5 Group-theoretic kernel equality and cost constants

* Odd groups `(5,1),(13,1),(9,1),(15,1),(65,1),(9,3),(5,25)` with generic matrices plus actual `J_psi` and doubled-endpoint matrices for `D_0=5,13`: **70 checks**, `ker(2M)=ker(M)` in all.
* Even groups `(2,1),(4,1),(6,1),(8,1),(10,1),(12,1),(4,2),(6,6)`: **51/80** matrix/group pairs show strict `ker(2M) ⊋ ker(M)` (the expected failure without odd-block removal).
* `gcd(2,r)=1` and `2^{-1} mod r` checked for `r=5,13,65,101,139,109`.
* Cost constants: degree-two table `(D_0,m,2^m) = (5,2,4),(7,3,8),(9,4,16),(11,5,32),(13,6,64)`; `6/sqrt(24)+sqrt(24)/4 = sqrt(6)` and `10/sqrt(24) < sqrt(6)`.

**Aggregate saved output:** `TOTAL ASSERTIONS: checks=3979 fails=0`, `Runtime: 0.700 s`, `VERDICT: ALL C12-11 ODD-GENERATOR CHECKS PASSED` (`c12_odd_generator_output.txt`).

---

## 4. Cost accounting, fixed bases, and stopping rule

### 4.1 Construction and fixed data

* **Construction of `psi`:** From an explicit `F_p`-rational integral `phi` (`O(1)` degree matrix), `psi = 1 + 2 phi` is `[1] + [2] o phi` on points and `J_psi = I + 2 J_phi` on index pairs. No new isogeny search is required beyond the given `phi`. In the `(1,psi)` basis, `J_psi(u,v)=(-D_0 v, u+T_1 v)` with entries `|D_0|, |T_1| = O(1)` for fixed CM/`phi`.
* **Kernel polynomial and norm-sized expansion:** `D_0 = N(psi)` is odd; `m=(D_0-1)/2`. Constructing monic `P_K(x)` of degree `m` can be done from the kernel points (for prime `D_0` and rational kernel in the toy) or by factoring the degree-`(D_0^2-1)/2` division polynomial `psi_{D_0}` and normalizing by its leading coefficient `D_0` (requires `p ∤ D_0`). For fixed `D_0` this is `O(1)` data. The homogeneous kernel factor expands into at most `2^m = 2^{(D_0-1)/2}` ordinary-net monomials, each a product of `m` two-term factors; for degree-two generators `2^m <= 64`.
* **Fixed bases / degrees in covariance:** rank `s` (2 or 4) has:
  * `s(s+1)/2` kernel bases `P_K(x(R_j))`, `P_K(x(R_i+R_j))` (3 rank 2, 10 rank 4) — same count as C12-10, nonzero on the admissible locus;
  * `s(s+1)/2` fixed `W`-bases for `mathcalJ_{J_psi}` at indices of size `O(D_0)` (3 rank 2, 10 rank 4);
  * `c = psi^*omega/omega` with exponent `1-D_v`, and the fixed coefficients `(x_1-x_r)` in (2.10) (already among kernel/`x_1` data).
  For fixed `D_0`, all are fixed field elements computed once in polynomial time; if `D_0` were allowed to grow, `2^{(D_0-1)/2}` and degree-`D_0` fixed bases would no longer be `O(1)` (direction 12).
* **Orientation:** `beta = phi^*omega/omega`; choose orientation by `A+B beta ≡ 0 (mod p)`, equivalently `A'+B' beta_psi ≡ -2 (mod p)`; verify `beta_psi = 1+2 beta != 0`, `p ∤ D_0`, `p>3`, split conditions (`j=0: p≡1 mod 3`, `j=1728: p≡1 mod 4`), ordinary/non-singular curve. `O(1)` field operations, no point tests.
* **Endpoint coefficient size:** `|A'| <= 2|A|+|B|+2`, `|B'|=|B|`; with `|A|,|B|=O(sqrt p)` this is `O(sqrt p)`. Base-`Y` digit count `m_carry = ceil(log_Y max(|A'|,|B'|)) <= d/2 + O(1)` (constant factor 3 contributes `O(1/log Y) <= O(1)` places). Even digits are split into odd increments as in NOTE §3.1; both parities of coefficients are handled.
* **`B` parity:** For `B` even, the undoubled endpoint has coefficients `(A-1-B/2, B/2)` (same `O(sqrt p)` bound, differential `-1`); for `B` odd, the doubled endpoint has `(2A-2-B, B)` (differential `-2`). Both use `I` and `J_psi` steps only.

### 4.2 Effect on `h_0`, `h_1`, columns, frequencies, lifting

Let `t_steps` be the number of pure `I`/`J_psi` steps in the base-`Y` expansion; as in NOTE, `t_steps <= 4 m_carry` and `m_carry <= d/2 + O(1)`.

* **`h_1`:** `C_{|d_h|,v}` factorization is untouched; a `J_psi`-step still contributes at most `j+1 <= m_carry` scalar quotient factors `C_{b,w}` with `b<=Y`. The kernel factor `P_K^{hom}` is a sum/product of ordinary nets `W_v^2`, `W_{v+e}W_{v-e}`, **not** a new quotient factor. Hence

\[
h_1 \le m_{\rm carry} \le \left\lceil\frac d2\right\rceil + O(1) = \frac d2+O(1). \tag{4.1}
\]

No extra interval per `J_psi`-step or per base-`Y` place appears. The local interval exponent remains `n^{d/4}`; broadening `ceil(d/2)` by a constant `+1` is an `n^{O(1)}` factor absorbed in `D_* = 2^{O(sqrt n)}`.
* **`h_0`:** A baseline term has at most `2 t_steps - 1` ordinary-net factors. For a `J_psi`-step, each expanded monomial in (2.10) replaces the one kernel factor by `m` two-term factors (degree `2` each in ordinary nets), so per expanded term the ordinary-net count is at most

\[
2 t_{\rm steps} + 2m - 1 = 2 t_{\rm steps} + D_0 - 2. \tag{4.2}
\]

For fixed `D_0` this is `2 t_steps - 1 + O(1)`; with `t_steps <= 4 m_carry`, `h_0 <= 8 m_carry + O(1) = 4d + O(1)`, **same leading `4d` constant** as NOTE/C12-10 (additive `D_0-2` is a fixed constant). The number of expanded summands is at most `t_I + 2^m t_J <= 2^m t_steps = O(d)` with a fixed constant `2^m`, which is absorbed in `D_*` (polynomial/fixed-constant factors in `d` do not alter `Y`-powers).
* **Columns / frequencies / nodes / memory / Gaussian dimension:** `W_w`, `W_{w±e}` use the existing paired rank-2 or rank-4 columns; no new column family. Number of columns `O(a+gd)=O(sqrt n)`; frequency bound `N_f <= D_* Y^4`, node count `D_* Y^2`, outer record `D_* Y^8`, live memory `D_* Y^2` bits, local Gaussian dimension `O(a+gd)`, outer `Y^{10}` and `Y^6 n^{d/4}` terms all unchanged in their `Y`-powers. Lifted degrees `H_W <= Y D_*`, `H_C <= D_*` absorb the fixed `O(D_0)` indices and additive `O(D_0)` net factors in `D_*`.
* **Parameter optimization:** `d = ceil(sqrt(24 n / ceil(log_2 n)))`, `a=ceil(sqrt n)`, `g=ceil(a/d)`, `A_rad=2^{ceil(n/(2a))}`, `B=A_rad^2+1`, `Y=B^g` are unchanged; at `alpha = sqrt(24)`,

\[
\frac{6}{\alpha}+\frac{\alpha}{4}=\sqrt 6,\qquad \frac{10}{\alpha}=\frac{5}{\sqrt 6}<\sqrt 6,
\]

so the conditional leading constant remains `sqrt(6)` for fixed CM order and fixed even-degree generator, for both parities of `B`.

### 4.3 Stopping rule

Stop / reject the input if any of the following fails:

1. **Odd covariance fails:** `psi` inseparable (`1+2 beta ≡ 0 mod p`), `p | D_0` (division-polynomial leading coefficient non-invertible / p-primary kernel), `P_K` cannot be constructed or is not separable, or the homogeneous factor/kappa normalization fails.
2. **Admissibility fails:** a fixed kernel base `P_K(x(R_j))` or `P_K(x(R_i+R_j))` vanishes (column or pair sum in `K` or `O`), a `J_psi`-change fixed `W`-base vanishes (`mathcalJ` denominators/nonzero hypotheses), or no target/paired columns with distinct `x` and nonzero ordinates exist (e.g. `p=29/43` image-order exclusions, `p=109/139` paired-base exclusions). If a failed fixed-base test yields a small relation with nonzero coefficient on `Q`, fall back to direct relation handling; otherwise reject.
3. **Odd-block/2-primary hypothesis fails:** if the 2-primary component is not removed, `ker(2(pi-1))` can strictly contain `ker(pi-1)` and support equivalence is not guaranteed (only `[2]`-invertible/odd-order groups are covered).
4. **Small-characteristic / CM-family exclusions:** `p=2,3`, `p` dividing the CM discriminant/conductor, supersingular curve (`j=0 p≡2 mod 3`, `j=1728 p≡3 mod 4`), bad reduction, or `p | Y` (use Zhang's p-primary/alternative radix treatment as in NOTE).
5. **Fixed-order budget:** if `D_0 = N(1+2 phi)` grows without bound, `2^{(D_0-1)/2}` and degree-`D_0` kernel/fixed-base costs are no longer `O(1)`; that is direction 12 territory, not claimed here.
6. **Orientation failure:** neither `A+B beta ≡0` nor `A'+B' beta_psi ≡ -2` holds for the chosen conjugate; do not rely on a single point-annihilation test.

No stop condition was triggered for the active finite-field cases under the stated hypotheses; the excluded examples document the finite admissibility and small-characteristic stops.

---

## 5. What is proved vs toy/conditional

**Proved (exact algebra / function-field identities):**

1. Quadratic-order identities: `N(1+2 phi)=1+2t+4d` always odd, `Z[psi]` index 2 with discriminant `4 Delta`, doubling identity (1.1), integrality in `Z[psi]` iff `B` even (1.2), kernel module cyclic when `O=Z[phi]`, and degree-two table `D_0 in {5,7,9,11,13}`.
2. Differential formulae: `beta_psi=1+2 beta`, orientation equivalence `A+B beta=0 <-> A'+B' beta_psi=-2`, separability/prime-to-`p` conditions, and `T'` étale at `O` with differential `-2` for `p>2`.
3. General odd-degree (`D_0=2m+1` separable) sigma identity (2.3)/(2.3'), net covariance (2.4)/(2.6), paired identity (2.7), regularity/zero-set statement, `v=0` limit `c`, and kappa scaling (2.8) including the `kappa=D_0` division-polynomial factor.
4. Even-degree obstruction: no rational function with the required divisor because the kernel point-sum is the nonzero 2-torsion point `T_2`; naive x-polynomial covariance cannot hold.
5. Odd-order kernel equality `ker(2T)=ker(T)` and preservation of the gate support/regularization argument under the odd-block and admissibility hypotheses, with `v=0` value scaling from `-Z_1` to `-2Z_1`.
6. Cost accounting for fixed `D_0`: `h_1 <= d/2+O(1)`, `h_0` leading `4d` unchanged, fixed `2^m` expansion/summand factor and fixed bases absorbed in `D_*`, all `Y`-powers/frequencies/columns/Gaussian dimension unchanged, conditional `sqrt(6)` preserved.

**Toy / finite-field evidence only:**

* Exact finite-field checks on small ordinary curves (`p=29,101,113,181` active; `p=29,43,109,139` exclusions; `p=13,5` exceptions), rank-2 covariance and rank-2 paired gates, `D_0=5,13` prime cyclic kernels with rational kernel points. These verify signs, normalization, kernel factors, even-degree failures, support and wrong controls on the tested instances, but are not a machine-checked proof for all curves/characteristics.
* General small-discriminant orders (`O_{-7}`, `O_{-8}`, `O_{-11}`, `O_{-15}`, `O_{-20}`, `O_{-24}`) are checked in exact quadratic-order arithmetic, not realized as finite-field endomorphism rings; composite odd `D_0` (e.g. `9,25`) and non-cyclic kernels are covered by the abstract divisor/order algebra but not by finite-field covariance tests.
* The gate tests are rank 2 paired columns only; rank-4 paired columns and extension-field kernel points are not separately tested here (rank-4 cost analysis is identical by block repetition of `J_psi`). The general fixed-CM covariance proof uses the same divisor/function-field argument but assumes an explicit `F_p`-rational `phi` with `p ∤ D_0` and available kernel polynomial.
* No claim is made for arbitrary/growing `D_0`, non-CM isogenies, characteristic 2/3 short-Weierstrass models, composite odd blocks with vanishing exceptional bases (use the stopping rule/fallback), or for the full Zhang analytic pipeline; everything remains **conditional on Zhang's Theorem 1.2 framework** as in NOTE.md.

**Non-claims:** no generic-curve improvement, no `O(n^{1/3})` algorithm, no practical attack, no numerical claim for deployed curves (secp256k1 etc.), no Lean formalization.

---

## 6. Files

* `C12_ODD_GENERATOR_OPTION.md` — this derivation, cost accounting, tests summary, verdict.
* `c12_odd_generator_toy.py` — deterministic standard-library verification script (runtime ~0.7 s).
* `c12_odd_generator_output.txt` — saved output (`checks=3979`, `fails=0`, `ALL C12-11 ODD-GENERATOR CHECKS PASSED`).
