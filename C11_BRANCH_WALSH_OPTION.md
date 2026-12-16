# C11-16 — Exact Walsh support of Zhang branch functions

**Date:** 16 Dec 2026  
**Track:** Ordinary prime-field ECDLP, Zhang `ec-dlog-sqrt12` `tate.tex`, `nets.tex`, `shells.tex`, `search.tex`, `lifting.tex`, `cost.tex`; C11 idea 16.  
**Deliverables:** this note, `c11_branch_walsh_toy.py`, `c11_branch_walsh_output.txt` (deterministic stdlib run: **all assertions passed, 6.03 s**; well under the 2-minute limit).  
**Evidence labels:** **PROOF** = local algebra / exact identities; **TOY** = exact finite-field/truncated-series computation on a genuine small family; **OBSERVED** = exact in the tested instances, not claimed as a theorem for all parameters. No `O(n^(1/3))`, practical-ECDLP, or new leading-constant claim is made.

---

## 0. Verdict

1. **The only universal Walsh constraint is the known simultaneous-negation parity (PROOF).**
   For a branch function `H(ε)`, `ε ∈ {±1}^s`, on the Tate family, if `H(-ε)=c H(ε)` with `c∈{±1}`, then
   \[
     \widehat H(S)=\frac1{2^s}\sum_{\varepsilon\in\{\pm1\}^s}H(\varepsilon)\prod_{i\in S}\varepsilon_i
     \quad\text{vanishes unless}\quad (-1)^{|S|}=c.
   \]
   Thus the support lies in one parity class of size `2^{s-1}` (one bit). This is exactly the C10-6 pairing constraint.

2. **Beyond parity, ordinate degree / incidence forces extra zero modes in one genuine ordinary-net family, but that family is still `2^{s-o(s)}`, not exponentially sparse (PROOF + TOY/OBSERVED).**
   For the minimal ordinary net `W_v` with `v=(1,...,1)` (`s` columns), let `d=floor((s-1)/2)`. The free-basis confluent determinant has exactly `d` ordinate-bearing basis columns. Hence its Walsh support is contained in the top layer `|S|=d`, and exact computation for `s=2..8` over two primes gives **exactly all `C(s,d)` modes of size `d`** at every truncation `t^0..t^4`:
   \[
     |\operatorname{supp}\widehat H_{W_{(1^s)}}|=C\!\left(s,\left\lfloor\frac{s-1}{2}\right\rfloor\right)
     =1,3,4,10,15,35,56\quad(s=2,\ldots,8).
   \]
   This is `2^s/\sqrt{\pi s/2}\,(1+O(1/s))=2^{s-o(s)}`: saving in the branch exponent is only `0.5 log_2 s + O(1)` bits, not an exponential/leading improvement.

3. **Every other genuine family tested saturates the full allowed parity class `2^{s-1}` for all `s=2..8` at every truncation `t^0..t^4` and every coefficient degree (TOY/OBSERVED).**
   This includes:
   * the ordinary nets `v=(2,...,2)` (`2^s` coefficient norm), `v=(3,2,...,2)`, `v=(3,...,3)`;
   * the quotient `C_{3,v}` for `v=(1,...,1)` and `v=(2,...,2)`;
   * each individual chain term `T_j` of the TeX Example 3.3 chain `A=[0,1,4,9]`, `b=[1,3,5]`, and the full telescoping combination `Ω=T_0+T_1+T_2` (also verified equal to its Proposition 3.2 right-hand side on every branch);
   * the full allowed class sizes are `2,4,8,16,32,64,128` for `s=2..8`.
   No higher-truncation `t^m` modes appear: the leading `t^0` fibre already has the final support, and the cumulative support set is identical for `m=0,1,2,3,4` in all 98 `(case,s)` instances.

4. **Cost/stopping verdict: STOP as a branch-evaluator improvement beyond C10-6's one-bit pairing.**
   For the saturated scalable families (`W_{2·1^s}`, `C_{3,1^s}`, chain terms, `Ω`), all `2^{s-1}` allowed coefficients are generically nonzero, so determining them requires all `2^{s-1}` paired branch evaluations; there are no missing allowed coefficients to locate or interpolate. The special `W_{(1^s)}` family permits `C(s,d)` branch evaluations (factor `~√s` fewer than `2^{s-1}`, only `~0.5 log_2 s` bits), verified by invertible top-layer interpolation matrices, but remains exponential at the same `2^{s-o(s)}` scale and does not change any `Y`-power, `K`, `N`, `√12`, or leading constant. Branch weights `W_ε` have generic full Walsh support themselves, so Walsh expansion gives no further reduction of the branch sum.

---

## 1. Branch definition and Walsh formalization

### 1.1 Branch construction extracted from the Zhang TeX

From `tate.tex` §1–2:

* Choose distinct `u_j ∈ k^× \ {±1}` and set `ξ_j=u_j/(1-u_j)^2`, `η_j=u_j^2/(1-u_j)^3`.
* The family `E_S` has `a_1(S)=1+(a_1-1)S`, `a_i(S)=a_iS` (`i=2,3,4`), `a_6(S)=S+(a_6-1)S^2`, `x_j(S)=ξ_j+(x_j-ξ_j)S`; `D(0)D(1)≠0`.
* At each column `i` there are two formal roots `Y_i^±(S)` of the Weierstrass equation at fixed `x_i(S)`, with `Y_i^+(0)=η_i`, `Y_i^-(0)=-ξ_i-η_i`:
  \[
    Y_i^+(S)+Y_i^-(S)=-L_S(x_i(S)),\qquad
    Y_i^+ Y_i^- = -N_S(x_i(S)),
  \]
  and `Y_i^+(S)-Y_i^-(S)` is a unit (`=Z_i(S)` on the smooth locus; `D(0)D(1)≠0`).
* A branch is `ε=(ε_1,...,ε_s)∈{±1}^s`; the same branch is used for every factor involving column `i`. The TeX branch weight is
  \[
    W_\varepsilon(S)=D(S)^{e_0}\prod_{i=1}^s
      \frac{y_i-Y_i^{-\varepsilon_i}(S)}{Y_i^{\varepsilon_i}(S)-Y_i^{-\varepsilon_i}(S)},
    \qquad
    G(S)=\sum_{\varepsilon\in\{\pm1\}^s} W_\varepsilon(S)H_\varepsilon(S)
    \pmod{S^{K+1}},
  \]
  with `H_ε(S)` the uncleared sum of products of ordinary nets `W_v`, quotients `C_{b,v}`, and shell/phase factors evaluated on branch `ε` (`tate.tex` eq. `eq:branch`; `lifting.tex` §1; `cost.tex` §1).
* On the Tate parametrization (`tate.tex` §2), `X(U,t)` and `Y(U,t)` satisfy
  \[
    X(U^{-1},t)=X(U,t),\qquad Y(U^{-1},t)=-X(U,t)-Y(U,t),
  \]
  so `U_i\mapsto U_i^{-1}` is simultaneous elliptic negation `R_i\mapsto -R_i`; at `t=0`, `U_i=u_i^{ε_i}` with `x=ξ_i`, `y=η_i` for `ε_i=+1`.
* The net and quotient values are (`tate.tex` eqs. `eq:tatenet`, `eq:tatequot`):
  \[
    W_v=(\gamma\Lambda)^{D_v-1}\prod_j U_j^{T_{v_j}}(G_v^*)^{-1}\Theta(Z_v^*,t),
    \qquad
    C_{b,v}=(\gamma\Lambda)^{(b^2-1)D_v}
      \prod_j U_j^{T_{b v_j}-T_{v_j}}(G_v^*)^{1-b^2}\mathsf H_b(Z_v^*,t),
  \]
  with `Z_v^*=\prod_j U_j^{v_j}`, `G_v^*=\prod_j\Theta(U_j,t)^{A_j(v)}\prod_{i<j}\Theta(U_iU_j,t)^{v_i v_j}`, `\Theta(Z,t)=\sum_{l\in\mathbb Z}(-1)^l t^{l(l-1)/2}Z^l`, `\mathsf H_b=\Theta(Z^b,t)/\Theta(Z,t)`, `A_j(v)=2v_j^2-v_j\sum_i v_i`, `D_v=\sum_jA_j(v)+\sum_{i<j}v_iv_j=Q_v-e_2(v)`.
* From `nets.tex` eq. `eq:conf`: for `v≠0`, `m_i=|v_i|`, `h_i=\binom{m_i}{2}`, `u=\sum_i m_i`,
  \[
    W_v=(-1)^{\sum_i h_i}\prod_i\epsilon_i^{m_i u+\sum_{j>i}m_i m_j}
      \frac{\det\mathcal M\,\prod_i(-\epsilon_iZ_i)^{h_i}}
           {\prod_{i<j,\ \epsilon_i=\epsilon_j}(x_j-x_i)^{m_i m_j}},
  \]
  where rows `(i,h)`, `0≤h<m_i`, are coefficients of `w^h` in the ordered basis of `L(u[O])` at the confluence point, with `b_0=y_i` or `-L(x_i)-y_i` and `b_h` from `nets.tex` eq. (after eq. `eq:conf`).
* Quotients are regularized in `nets.tex` eq. `eq:regular`:
  `X_v=x_1W_v^2-W_{v+e}W_{v-e}`, `C_{b,v}=\sum_{j=0}^{l_b}c_jX_v^j(W_v^2)^{l_b-j}` (`l_b=(b^2-1)/2`, odd `b`).
* Chain terms and telescoping are `nets.tex` eqs. `eq:weight`, `proposition:gate`; change of basis and the `2^s` branch count appear in `search.tex` §3 (`2^s≤SM`) and `cost.tex` Lemma `lem:arrays` (branch choices contribute at most `SM`).

The existing C10-6 toy (`c10_branch_shell_toy.py`, §A.7) built the same two formal branches over `F_13` to `S^5` and verified `Y_i^-=-L_S(x_i)-Y_i^+`, `W_2(-R)=-W_2(R)`, `W_3(-R)=W_3(R)`, and the uniform parity of the rank-2 product. Its Part A proof gives the sign table used below:
\[
  W_v(-R)=(-1)^{1-D_v}W_v(R),\qquad
  C_{b,v}(-R)=C_{b,v}(R)\ (b\ \text{odd}),\qquad
  X_v(-R)=X_v(R).
\]
For a chain term `T_j=C_{b_j,v}W_{(A_{j+1}+A_j)v+2e}\prod_{h\ne j,j+1}W_{A_hv+e}^2`, the squared factors and `C_{b_j,v}` are even and `(A_{j+1}+A_j)v+2e≡v (mod 2)`, so
\[
  T_j(-R)=(-1)^{1-D_v}T_j(R),\qquad
  \Omega(-R)=(-1)^{1-D_v}\Omega(R).
\]
(Rank-two search has `(-1)^{1-D_v}=+1`; rank-one order has the sphere-constant sign `(-1)^{1-C-J}`; these are the only query types.)

### 1.2 Walsh expansion and the parity constraint (PROOF)

Define the Boolean Fourier/Walsh coefficients on `Ω_s={±1}^s`:
\[
  H(\varepsilon)=\sum_{S\subseteq[s]}\widehat H(S)\prod_{i\in S}\varepsilon_i,
  \qquad
  \widehat H(S)=\frac{1}{2^s}\sum_{\varepsilon\in\Omega_s}
    H(\varepsilon)\prod_{i\in S}\varepsilon_i .
\tag{W1}
\]
If `H(-ε)=cH(ε)` with `c∈{±1}` (constant in `ε`), substitute `ε↦-ε`:
\[
  \widehat H(S)=\frac{1}{2^s}\sum_\varepsilon H(-\varepsilon)\prod_{i\in S}(-\varepsilon_i)
   =c\,(-1)^{|S|}\widehat H(S).
\]
Hence `\widehat H(S)=0` whenever `(-1)^{|S|}≠c`. Thus:
* `c=+1` (even branch function): support ⊆ even-size subsets, `2^{s-1}` modes;
* `c=-1` (odd branch function): support ⊆ odd-size subsets, `2^{s-1}` modes.
For a product of factors, `c` is the product of their individual signs; for a sum all summands must have the same `c` (as in the telescoping combination).
For the four genuine classes:
\[
  c(W_v)=(-1)^{1-D_v},\qquad c(C_{b,v})=+1,\qquad
  c(T_j)=c(\Omega)=(-1)^{1-D_v}.
\tag{W2}
\]
In the toy, every genuine case gave `c` matching (W2), and all forbidden modes vanished identically to machine/exact-field zero in all `s=2..8` and both primes.

### 1.3 Free-basis multiaffine expansion and ordinate degree (PROOF framework)

`nets.tex` Lemma `lemma:net` uses the ring
\[
  \mathcal A=\mathbb Z[a_1,\dots,a_6,x_1,\dots,x_s,y_1,\dots,y_s]/
  \bigl(y_j^2+L(x_j)y_j-N(x_j)\bigr),
\]
which is free on the squarefree monomials `\prod_{i\in I}y_i`. After clearing denominators by `D(S)^{e_0}`, any product/sum `H_ε(S)` is the image of an element
\[
  \sum_{I\subseteq[s]} F_I(S)\prod_{i\in I}y_i .
\]
On a branch at fixed `x_i(S)` write
\[
  Y_i^{\epsilon_i}(S)=a_i(S)+\epsilon_i b_i(S),\qquad
  a_i=\frac{Y_i^++Y_i^-}{2}=-\frac{L_S(x_i)}2,\qquad
  b_i=\frac{Y_i^+-Y_i^-}{2},
\tag{W3}
\]
with `b_i` a unit (since `D(0)D(1)≠0`). Each squarefree monomial expands as
\[
  \prod_{i\in I}(a_i+\epsilon_i b_i)
  =\sum_{S\subseteq I}\Bigl(\prod_{i\in S}b_i\Bigr)
     \Bigl(\prod_{i\in I\setminus S}a_i\Bigr)\prod_{i\in S}\varepsilon_i .
\tag{W4}
\]
Therefore:

* **Degree bound:** if the free-basis expansion of `H` has `y`-support only in subsets `I` of size `≤D_y`, then every Walsh mode has `|S|≤D_y`. More precisely its support is contained in the downward closure of the `y`-monomial support (intersected with the allowed parity class).
* **Generic saturation mechanism:** once the free-basis expansion contains a nonzero monomial involving all `s` ordinates (or enough monomials whose downward closures cover the allowed parity class), generic `a_i,b_i` give all `2^s` Walsh modes nonzero before the parity relation, and exactly `2^{s-1}` after it.
* **Incidence effect:** from `nets.tex` eq. `eq:conf`, a confluent determinant for `W_v` has `u=\sum_i|v_i|` basis columns, of which `d_y=\lfloor(u-1)/2\rfloor` contain `y` (pole orders `3,5,7,\dots≤u`), plus numerator factors `Z_i^{h_i}` (`h_i=\binom{|v_i|}{2}`), each linear in `y_i`. Every determinant entry is affine in its row's `y_i` after the quadratic reduction. Hence the multiaffine `y`-degree obeys
  \[
    D_y(W_v)\le \min\Bigl(s,\ \Bigl\lfloor\frac{u-1}{2}\Bigr\rfloor+\sum_i\binom{|v_i|}{2}\Bigr).
  \tag{W5}
  \]
  This bound is sharp for `v=(1,...,1)` as shown in §4; it is vacuous (`=s`) once `|v_i|≥2` for enough coordinates, which is why `W_{(2,...,2)}` saturates.

### 1.4 Branch weights and the branch sum (PROOF)

At fixed input point and fixed sphere, each branch-weight factor is affine in `ε_i`:
\[
  \frac{y_i-Y_i^{-\epsilon_i}}{Y_i^{\epsilon_i}-Y_i^{-\epsilon_i}}
  =\alpha_i+\beta_i\epsilon_i,
  \qquad
  W_\varepsilon(S)=D(S)^{e_0}\prod_{i=1}^s(\alpha_i+\beta_i\varepsilon_i),
\]
with generic nonzero `α_i,β_i`. Its Walsh transform is explicit:
\[
  \widehat W(S)=D(S)^{e_0}\prod_{i\in S}\beta_i\prod_{i\notin S}\alpha_i,
\]
which is generically full (`2^s` modes). Parseval on `Ω_s` gives
\[
  G(S)=\sum_\varepsilon W_\varepsilon(S)H_\varepsilon(S)
      =2^s\sum_{S\subseteq[s]}\widehat W(S)\widehat H(S)
      =2^s\sum_{S:\ (-1)^{|S|}=c}\widehat W(S)\widehat H(S).
\tag{W6}
\]
Thus a support sparsity of `H` of size `r` in the allowed class reduces the number of `W`–`H` inner-product terms from `2^{s-1}` to `r`, but the branch weights themselves do not become sparse. The branch pairing of C10-6 already reduces the number of `H_ε` evaluations to `2^{s-1}` and remains the baseline.

---

## 2. Exact toy design

### 2.1 Exact family and arithmetic

The script `c11_branch_walsh_toy.py` computes exact branch values on the Tate family
\[
  Y^2+XY=X^3+A_4(t)X+A_6(t),\qquad
  A_4=-5S_3,\quad A_6=-(5S_3+7S_5)/12,
\]
over `F_p[[t]]/(t^5)` for `p_1=1,000,000,007` and independent cross-check `p_2=998,244,353`. Series length is `L=5` (`t^0..t^4`). The implementation uses the exact theta formulas `eq:tatenet` and `eq:tatequot` above, including the `Λ(t)` powers, truncated at `t^4`; no floating point and no random choices.

For each `s=2..8`, choose a primitive root `g mod p` and set `u_j=g^{17^{j-1}}` (`j=1..s`) after verifying `u_i≠±1`, distinct up to inversion, and `u_i u_j≠1`. On branch mask `m∈{0,...,2^s-1}` (bit `i` set means `ε_i=-1`), set `U_j=u_j^{ε_j}` constant in `t`, so `U_j(0)=u_j^{±1}`. Then:
* `X(U_i,t)=X(U_i^{-1},t)` and `Y(U_i^{-1},t)=-X(U_i,t)-Y(U_i,t)` on the Tate curve, so `ε→-ε` is genuine simultaneous elliptic negation of the `s` points `(X(U_j,t),Y(U_j,t))`;
* all `Θ(U_j,t)`, `Θ(U_iU_j,t)`, `Θ(Z_v^*,t)` have unit constant terms by the chosen `u_j` (asserted for every needed `Z_v^*`), so every actual `W_v` and `C_{b,v}` is an exact unit series in `F_p[[t]]/(t^5)`;
* this is a genuine family of small net products for all `s=2..8`. It uses exact Tate branch formulas rather than the specific linear `x_j(S)` specialization of `tate.tex`; no surrogate product is needed for `s>4`. The written text of `tate.tex` has `t(S)=-S+O(S^2)`, a local isomorphism with unit linear term, so cumulative vanishing through degree `m` is invariant under replacing `t` by the TeX parameter `S`; the reported per-degree sets are for the `t`-degree slices.

### 2.2 Cases computed for every `s=2..8`

| label | case | formula / vector |
|---|---|---|
| `a1_ordinary_v1` | ordinary net, minimal | `W_{v_1}`, `v_1=(1,...,1)` |
| `a2_ordinary_v2` | ordinary net, doubled | `W_{v_2}`, `v_2=(2,...,2)` |
| `a3_ordinary_v3` | ordinary net, threshold | `W_{v_3}`, `v_3=(3,2,...,2)` (`l1=2s+1`) |
| `a4_ordinary_v4` | ordinary net, triple | `W_{v_4}`, `v_4=(3,...,3)` |
| `b_quotient_C3_v1` | quotient | `C_{3,v_1}` |
| `b2_quotient_C3_v2` | quotient | `C_{3,v_2}` |
| `c_chain_T0_v1` | chain term `j=0`, `b=1` | `C_{1,v_1} W_{(v_1+2e_1)} W_{4v_1+e_1}^2 W_{9v_1+e_1}^2` |
| `c_chain_T1_v1` | chain term `j=1`, `b=3` | `C_{3,v_1} W_{(5v_1+2e_1)} W_{9v_1+e_1}^2` |
| `c2_chain_T2_v1` | chain term `j=2`, `b=5` | `C_{5,v_1} W_{(13v_1+2e_1)} W_{v_1+e_1}^2` |
| `d_telescoping_v1` | full telescoping | `Ω(v_1)=T_0+T_1+T_2`, also verified `=C_{9,v_1}W_{(9v_1+2e_1)}W_{2v_1+e_1}^2W_{5v_1+e_1}^2` |
| `e1_unary_full` | synthetic control | `∏_i(1+c_i ε_i)`, `c_i=2+3i` |
| `e2_star_factor` | synthetic factor graph | `∏_{i=2}^s(A_i+B_i ε_1 ε_i)` |
| `e3_matching_factor` | synthetic factor graph | `∏_{k=1}^{floor(s/2)}(A_k+B_k ε_{2k-1}ε_{2k})` |
| `e4_parity_deg_surrogate` | synthetic degree control | generic parity polynomial, `d=floor((s-1)/2)`, nonzero coefficients on all allowed `|S|≤d` |

Chain data: `A=[0,1,4,9]`, `b=[1,3,5]`, `e=e_1`, `v=v_1`; each `T_j` uses `C_{b_j,v} W_{(A_{j+1}+A_j)v+2e}\prod_{h\ne j,j+1}W_{A_hv+e}^2`. For each branch the script explicitly verifies the Proposition 3.2 telescoping identity `Ω=RHS` as truncated series.

### 2.3 Exact checks performed

* **Algebraic identities:** on 3 branch contexts per `s` and both `W_{v_1}`, `W_{v_2}`, it verifies `W_{bv}=W_v C_{b,v}` (`b=3,5`) and `C_{15,v}=C_{5,3v}C_{3,v}` (`6/6` context checks per `s` per prime). It verifies every branch's `Ω=RHS` exactly in `F_p[[t]]/(t^5)` for all `2^s` branches, both primes, all `s=2..8`.
* **Parity:** for every genuine case and every `t^j` coefficient, all Walsh modes outside the predicted parity class vanish exactly; assertions pass for all `s=2..8` and both primes.
* **Cross-prime:** final support sets are identical for `p_1=1,000,000,007` and `p_2=998,244,353` for all 98 `(s,case)` pairs (`0` mismatches). All structural assertions below passed.
* **Controls:** `e1` returns `2^s` modes; `e2` returns exactly all even subsets (`2^{s-1}`); `e3` returns exactly unions of matching pairs (`2^{floor(s/2)}`); `e4` returns exactly the chosen parity-bounded coefficient set.
* **Structural assertions on genuine cases:** `a1` final set equals `{S: |S|=d}`; `a2,a3,a4,b,b2,c,c2,d` final sets equal their full allowed parity class; cumulative support sets equal final set at every `m=0..4` for all 98 cases; interpolation-matrix ranks checked (see §5).

### 2.4 Scope: exact toy vs general statement

The parity identity (W1)–(W2), the free-basis expansion (W3)–(W4), the degree bound (W5), and the incidence containment for `W_{(1^s)}` (§4) are algebraic statements (PROOF). The equality of support sizes with the top layer for `W_{(1^s)}`, and saturation of all other genuine families, are exact computations in the tested finite fields/family for `s=2..8` (TOY/OBSERVED); they are not asserted as a theorem for every special curve, every `s`, or every choice of `v`. In particular, special parameter collisions (`Z_v^*=1`, relation vectors, characteristic dividing combinators) can only kill more coefficients, not create forbidden-parity ones.

---

## 3. Exact support sizes and sets

### 3.1 Final support sizes (identical at `t^0,t^1,t^2,t^3,t^4` and cumulative through each)

Rows are cases; columns `s=2..8`. `allowed` is the parity class `2^{s-1}`. All values below are from `p=1e9+7`; the second prime matches exactly.

| case | s=2 | s=3 | s=4 | s=5 | s=6 | s=7 | s=8 | allowed class size | verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `a1_ordinary_v1` (`W_{(1^s)}`) | 1 | 3 | 4 | 10 | 15 | 35 | 56 | 2,4,8,16,32,64,128 | **sparse:** exactly `C(s,floor((s-1)/2))`; not saturated |
| `a2_ordinary_v2` (`W_{(2^s)}`) | 2 | 4 | 8 | 16 | 32 | 64 | 128 | same | **FULL allowed parity class** |
| `a3_ordinary_v3` (`W_{(3,2,...,2)}`) | 2 | 4 | 8 | 16 | 32 | 64 | 128 | same | **FULL** |
| `a4_ordinary_v4` (`W_{(3^s)}`) | 2 | 4 | 8 | 16 | 32 | 64 | 128 | same | **FULL** |
| `b_quotient_C3_v1` (`C_{3,(1^s)}`) | 2 | 4 | 8 | 16 | 32 | 64 | 128 | same | **FULL** |
| `b2_quotient_C3_v2` (`C_{3,(2^s)}`) | 2 | 4 | 8 | 16 | 32 | 64 | 128 | same | **FULL** |
| `c_chain_T0_v1` (`T_0`) | 2 | 4 | 8 | 16 | 32 | 64 | 128 | same | **FULL** |
| `c_chain_T1_v1` (`T_1`) | 2 | 4 | 8 | 16 | 32 | 64 | 128 | same | **FULL** |
| `c2_chain_T2_v1` (`T_2`) | 2 | 4 | 8 | 16 | 32 | 64 | 128 | same | **FULL** |
| `d_telescoping_v1` (`Ω(v_1)`) | 2 | 4 | 8 | 16 | 32 | 64 | 128 | same | **FULL** |
| `e1_unary_full` (control) | 4 | 8 | 16 | 32 | 64 | 128 | 256 | no parity | full `2^s` |
| `e2_star_factor` (control) | 2 | 4 | 8 | 16 | 32 | 64 | 128 | even class `2^{s-1}` | saturates even parity |
| `e3_matching_factor` (control) | 2 | 2 | 4 | 4 | 8 | 8 | 16 | even class | sparse span `2^{floor(s/2)}` |
| `e4_parity_deg_surrogate` (control) | 1 | 3 | 4 | 11 | 16 | 42 | 64 | `2^{s-1}` | sparse degree-`d` parity model |

**Truncation table (explicit):** for every row and every `s`, the cumulative support size is
\[
  (\#\operatorname{supp}\text{ through }t^0,\ t^1,\ t^2,\ t^3,\ t^4)=(r,r,r,r,r),
\]
where `r` is the entry in the table above. Equivalently, the support set is already identical at all five truncations.

**Per-degree coefficient support:** for every genuine case other than `a1`, the exact support size of the coefficient of `t^j` is the full allowed class size `2^{s-1}` for every `j=0,1,2,3,4`; for `a1` it is `C(s,floor((s-1)/2))` for every `j=0..4`. For scalar controls only `j=0` is nonzero (`per-deg=(r,0,0,0,0)`); cumulative support is still constant `r`. Hence there are no late modes appearing only at higher truncation; measuring `t^0` alone already sees the final support. The full per-case per-degree arrays and support-set listings are in `c11_branch_walsh_output.txt`.

### 3.2 Exact support sets

Indices `1..s` correspond to variables `ε_1..ε_s`; all sets below are exact from the output and identical across both primes.

* **`a1_ordinary_v1`:** all subsets of size `d=floor((s-1)/2)`:
  * `s=2,d=0`: `{∅}` (size 1);
  * `s=3,4,d=1`: all singletons (sizes 3,4);
  * `s=5,6,d=2`: all pairs (sizes 10,15);
  * `s=7,8,d=3`: all triples (sizes 35,56).
  No other modes occur, including no lower same-parity layers and no larger sizes.
* **Saturated genuine cases:** the whole allowed parity class:
  * even subsets (`c=+1`, sizes `2^{s-1}`): `b_quotient_C3_v1`, `b2_quotient_C3_v2` (all `s`); `a3_ordinary_v3` (all `s`); `a1` for `s=5,6` is *not* full even class (it is only pairs), while `a4_ordinary_v4` follows `v_1` sign: even for `s=2,5,6`, odd for `s=3,4,7,8`; chain terms `T_0,T_1,T_2` and `Ω` follow `v_1` sign too: even for `s=2,5,6`, odd for `s=3,4,7,8`; `a2_ordinary_v2` is odd subsets for all `s=2..8`.
  * Explicit parity signs for `v_1` (`W_{v_1}`, `T_j`, `Ω`): `s=2:+1` (even), `s=3:-1` (odd), `s=4:-1` (odd), `s=5:+1`, `s=6:+1`, `s=7:-1`, `s=8:-1`; for `v_2`: `-1` (odd) all `s`; for `v_3`: `+1` (even) all `s`.
  * The output lists the complete mode sets at every `s` (truncated for display only above 32 modes in the text transcript; the script contains and checks the full sets for all 128 modes at `s=8`).
* **Controls:**
  * `e1`: all `2^s` subsets;
  * `e2`: all even subsets (`2^{s-1}`);
  * `e3`: `{∅, matched-pair unions}` on pairs `(1,2),(3,4),...` (size `2^{floor(s/2)}`; for odd `s` last variable absent);
  * `e4`: all allowed-parity subsets with `|S|≤d` (sizes `1,3,4,11,16,42,64`). Note `e4` includes both empty and size-2 layers for `s=5,6`, etc., whereas `a1` kills all layers except the top one: `e4` is the generic degree-`d` parity model, `a1` is more special.

### 3.3 Mode-size profiles (exact at final truncation)

| s | `a1` profile (by `|S|`) | `a2` profile | `C_{3,v1}` profile | `Ω(v1)` profile |
|---:|---|---|---|---|
| 2 | `{0:1}` | `{1:2}` | `{0:1,2:1}` | `{0:1,2:1}` |
| 3 | `{1:3}` | `{1:3,3:1}` | `{0:1,2:3}` | `{1:3,3:1}` |
| 4 | `{1:4}` | `{1:4,3:4}` | `{0:1,2:6,4:1}` | `{1:4,3:4}` |
| 5 | `{2:10}` | `{1:5,3:10,5:1}` | `{0:1,2:10,4:5}` | `{0:1,2:10,4:5}` |
| 6 | `{2:15}` | `{1:6,3:20,5:6}` | `{0:1,2:15,4:15,6:1}` | `{0:1,2:15,4:15,6:1}` |
| 7 | `{3:35}` | `{1:7,3:35,5:21,7:1}` | `{0:1,2:21,4:35,6:7}` | `{1:7,3:35,5:21,7:1}` |
| 8 | `{3:56}` | `{1:8,3:56,5:56,7:8}` | `{0:1,2:28,4:70,6:28,8:1}` | `{1:8,3:56,5:56,7:8}` |

All profiles are exact binomial counts: saturated classes sum to `2^{s-1}`; `a1` is `C(s,d)` in size `d`. The output transcript is authoritative for every case including the controls and the `v_2,v_3,v_4` variants.

---

## 4. When does ordinate degree/incidence force extra zeros?

### 4.1 The minimal ordinary net `W_{(1^s)}`: sharp top-layer support

For `v=(1,...,1)`, `u=s`, `h_i=0`, `d=floor((s-1)/2)`:

* In the confluent determinant `M` (size `s`), the basis of `L(s[O])` has exactly `d` columns containing `y` (`y,xy,x^2y,...` with pole orders `3,5,...,2d+1≤s`) and `s-d` pure `x`/constant columns (`1,x,x^2,...`).
* Every nonzero determinant term uses all `d` `y`-columns (there are only `s-d` pure columns, so at least `d` rows must use `y`-columns, hence exactly all of them). Thus `\det M` is multilinear homogeneous of degree `d` in the ordinates `y_i`.
* Substitute `y_i=a_i+b_iε_i` with `a_i=-L(x_i)/2=-(a_1x_i+a_3)/2`. For `|S|>d`, the coefficient of `ε_S` vanishes by degree. For `|S|<d`, set `y_i=a_i` for rows outside `S`: each `y`-bearing basis function `x^a y` becomes
  \[
    x^a\Bigl(-\frac{a_1x+a_3}{2}\Bigr)
    =-\frac{a_1}{2}x^{a+1}-\frac{a_3}{2}x^a,
  \]
  a fixed linear combination of pure `x`-basis columns (with coefficients independent of the row). Subtracting these combinations leaves the `d` `y`-columns supported only on the `|S|` rows in `S`, giving rank at most `(s-d)+|S|<s`; the determinant (hence the coefficient of `ε_S`) is zero.
* Therefore `\operatorname{supp}\widehat W_{(1^s)}\subseteq\{S:|S|=d\}`, of size `C(s,d)`. Exact computation over both primes for `s=2..8` gives **equality**: every `d`-subset coefficient is nonzero at each `t^j`, `j=0..4`, and the support sets are exactly all `d`-subsets.

Thus the `C10-6` parity bound `2^{s-1}` is not tight for this special vector, by a factor `2^{s-1}/C(s,d)~√(π s/8)`. However `C(s,d)=2^s/\sqrt{\pi s/2}(1+O(1/s))=2^{s-o(s)}`; the branch exponent remains `s` and the saving is only `0.5 log_2 s + O(1)` bits. The generic degree-`d` parity surrogate `e4` has larger support `R_d` (e.g. `R_8=64` vs `C(8,3)=56`, `R_7=42` vs `35`) because it retains lower same-parity layers that cancel in the homogeneous determinant contraction.

### 4.2 Ordinary nets with `|v_i|≥2`: saturation

For `v=(2,...,2)`, `u=2s`, `d_y=\lfloor(2s-1)/2\rfloor=s-1`, `\sum_i h_i=s`, so (W5) yields `D_y≤min(s,2s-1)=s`: no restriction. Exact computation gives the **full allowed parity class** (odd subsets, `2^{s-1}` modes) for every `s=2..8`; profiles are all odd layers with binomial multiplicities. Likewise `v=(3,2,...,2)` (`u=2s+1`) and `v=(3,...,3)` saturate completely. Thus in the free-basis ring the additional vanishing is specific to the small-norm vector `v=1^s` (and more generally sparse/small-support vectors not tested here), not a generic property of ordinary nets. The family `W_{2·1^s}` is scalable in `s` and already full on the allowed class for every tested `s`.

### 4.3 Quotient, chain terms, full telescoping: no extra zeros

* `C_{3,v_1}` (and `C_{3,v_2}`) is an even branch function (`c=+1`) and already has the full even parity class at `s=2..8`. The regularization polynomial `C_{b,v}=\sum_j c_jX_v^j(W_v^2)^{l_b-j}` brings in higher `y`-degree via `X_v=x_1W_v^2-W_{v+e}W_{v-e}`; `b=3` (`l_b=4`) is already enough to saturate even for `v=1^s`.
* Each individual telescoping term `T_0,T_1,T_2` for the TeX chain `A=[0,1,4,9]`, `v=v_1` has sign `c=(-1)^{1-D_{v_1}}` and full allowed class. The unsquared index `(A_{j+1}+A_j)v_1+2e_1` has coefficient norm `≥5s-3`, and its `W` factor plus the squared factors have no incidence restriction; full support is already present at `t^0`.
* The full telescoping combination `Ω(v_1)=T_0+T_1+T_2` equals the Proposition 3.2 RHS on every branch/prime and has the same full allowed support. No cancellation between chain terms removes any parity-allowed mode.

---

## 5. Cost accounting and stopping-rule check

Let `A=2^{s-1}` be the parity-allowed class size and `r=|supp \widehat H|`.

| quantity | exact / modeled cost |
|---|---|
| Branch data generation | `2^s` branch values; each branch requires forming the branch parameters, theta unit series, and the factor/quotient power series to degree `m` (`O(s^2 m^2)` field ops for theta-product unit data in the toy, plus `O(#vectors·m^2 log exponents)` series ops; in Zhang, per group each branch is a lifted series computation truncated at `K`, with the same `W_ε`/`H_ε` branch loop factor). |
| Parity pairing (C10-6 baseline) | evaluates one `H_ε` per pair; `A=2^{s-1}` paired evaluations; branch weights combined as `W_ε+cW_{-ε}`. One bit saved. |
| Full Walsh transform to locate modes | exact Walsh–Hadamard transform: `s·2^s` field additions per coefficient slice (`m+1` slices), memory `O(2^s)` per slice. Alternatively `2^s` scalar mode evaluations at `2^s` each is worse. |
| Discovery from no support model | with only parity known, determining an arbitrary subset of `r` nonzero modes among `A` allowed modes requires at least `log_2 \binom{A}{r}` independent linear measurements (information-theoretic), and in the worst case `A` paired evaluations (full transform). If `r=A` (saturated family), exactly `A` evaluations are necessary and sufficient; no missing coefficient exists to locate. |
| Selective interpolation of known modes | if the support set of size `r` is known from an algebraic theorem, `r` evaluations with an invertible `r×r` character submatrix plus `O(r^3)` solve (or structured FFT) suffice; then `G=2^s\sum_{S\in supp}\widehat W_S\widehat H_S` needs `r` terms. |
| Branch weights | `W_ε` factorizes into unary affine factors in `ε_i`; `\widehat W_S` is explicit, generically full (`2^s`), so no sparsity gain from weights; forming paired weights remains `O(sK)` series ops per pair. |
| Full transform used to locate sparse `a1` modes without structure | if `a1`'s top-layer theorem is not used, one needs `A=2^{s-1}` paired evaluations and the full transform just to discover the `r=C(s,d)` support; that **does not** yield an evaluator improvement. With the incidence theorem, `r` evals suffice, but see below. |

### 5.1 Interpolation-rank data and evaluation counts (exact toy)

For `a1`, evaluating `W_{(1^s)}` at the `r=C(s,d)` branch masks of Hamming weight `d=floor((s-1)/2)` and inverting the `{±1}` intersection matrix `((-1)^{|M∩S|})_{|M|=|S|=d}` recovers all `r` nonzero top-layer coefficients. For a generic degree-`≤d` polynomial (control `e4`), evaluating at the `N_d=\sum_{k=0}^d C(s,k)` masks of weight `≤d` gives the corresponding unisolvent matrix. Both ranks were checked exactly over `F_{1e9+7}` for all `s=2..8`:

| s | `2^s` branches | paired `A=2^{s-1}` | `a1` modes/evals `r=C(s,d)` | rank of top-layer matrix | generic degree-`≤d` evals `N_d` | rank of degree matrix | `r/A` | `e4` nonzero modes `R_d` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 2 | 1 | 1 | 1 | 1 | 0.5000 | 1 |
| 3 | 8 | 4 | 3 | 3 | 4 | 4 | 0.7500 | 3 |
| 4 | 16 | 8 | 4 | 4 | 5 | 5 | 0.5000 | 4 |
| 5 | 32 | 16 | 10 | 10 | 16 | 16 | 0.6250 | 11 |
| 6 | 64 | 32 | 15 | 15 | 22 | 22 | 0.4688 | 16 |
| 7 | 128 | 64 | 35 | 35 | 64 | 64 | 0.5469 | 42 |
| 8 | 256 | 128 | 56 | 56 | 93 | 93 | 0.4375 | 64 |

Also the paired-mask parity character matrices (rows `mask` with bit 1 zero, columns all allowed modes) have exact rank `A=2^{s-1}` for all `s=2..8`, confirming that `A` paired evaluations determine an arbitrary parity-allowed function and cannot be reduced without a support theorem.

### 5.2 What each case can save

* **Saturated cases (`a2,a3,a4,b,b2,c,c2,d`):** `r=A=2^{s-1}`. Support is full allowed class at every truncation. Baseline C10-6 already uses `A` paired evaluations; no extra zeros exist; finding all `A` coefficients/terms requires all `A` independent evaluations (or all `A` paired branch terms in `G`). **No saving; stop.**
* **Special `a1` (`W_{(1^s)}`):** `r=C(s,d)`. With the algebraic top-layer theorem and the verified `r×r` unisolvent set, one can compute the branch sum using `r` branch evaluations instead of `A=2^{s-1}` (or `2^s` unpaired). At `s=8`, `r=56` vs `A=128` vs `256`; asymptotic
  \[
    r=C\!\left(s,\left\lfloor\frac{s-1}{2}\right\rfloor\right)
    =\frac{2^s}{\sqrt{\pi s/2}}\,(1+O(1/s))
    =2^{s-\frac12\log_2 s+O(1)} .
  \]
  This saves only `0.5\log_2(\pi s/2)+O(1)` bits relative to unpaired `2^s` (and `1+0.5\log_2(\pi s/2)+O(1)` vs paired `2^{s-1}`): a sub-exponential `√s` factor, still `2^{s-o(s)}` branches. It does not alter the `2^{O(√n)}` branch factor class, any `Y`-power, `K`, `N`, `N_f`, or `√12`. Without the theorem, locating the `r` modes among `A` requires a full paired evaluation (`A`), and the information lower bound `log_2\binom{A}{r}` is already `Θ(r\log(A/r))` measurements (for `s=8`, `log_2 C(128,56)` exceeds `120` bits), so no cheap discovery. Keep this only as a possible hidden `√s`-factor specialization if one ever encounters the all-ones-index ordinary net as the dominant factor; it is not a scalable general lever.
* **Generic degree-`d` parity model (`e4`):** generic coefficients on all allowed `|S|≤d` give `R_d` modes (`1,3,4,11,16,42,64`), and degree interpolation with `N_d` weight-`≤d` evaluations (`1,4,5,16,22,64,93`) is verified only for the full degree-`≤d` space, not a net. It shows that even a known degree bound around `d~s/2` saves only a constant factor/one bit asymptotically (`R_d~2^{s-2}` as the binomial half-mass), not exponential order.

### 5.3 Stopping-rule verdict

The stopping rule says: stop after finding a scalable family with full allowed support and no cheaper way to locate missing coefficients. We found such a scalable family already at ordinary net `W_{(2,...,2)}`, and also quotient `C_{3,(1,...,1)}`, each chain term, and the full telescoping combination for `s=2..8`: support is the full allowed parity class `2^{s-1}` at every tested truncation `t^0..t^4` and every coefficient degree, over two independent primes. The only non-saturated genuine family `W_{(1^s)}` is a special low-incidence vector whose sparsity is `C(s,floor((s-1)/2))`, still `2^{s-o(s)}`, giving at most a `√s` factor improvement in branch evaluations (logarithmic bits) and requiring an algebraic support theorem to avoid full discovery. The branch-weight Fourier transform is generically full and does not reduce the branch sum further. Therefore **stop C11-16 as a branch-evaluator or leading-constant lever**; retain only the exact formal facts: the parity constraint (already C10-6) and the `W_{(1^s)}` top-layer incidence theorem/`√s` special case. No `O(n^(1/3))`, practical-ECDLP, or new leading-constant claim is made.

---

## 6. Reproducibility and files

```text
python c11_branch_walsh_toy.py > c11_branch_walsh_output.txt
```

* `c11_branch_walsh_toy.py`: deterministic pure standard-library Python (no external packages, no randomness); exact `F_p[[t]]/(t^5)` arithmetic, exact Walsh–Hadamard transform, two primes, all assertions and rank checks; saved runtime **6.03 s** (well under 2 minutes).
* `c11_branch_walsh_output.txt`: complete saved transcript: per-`s`/case tables, cumulative and per-degree support sizes, exact support sets, control tables, second-prime cross-check, summary tables, ordinary-net incidence bounds, interpolation ranks, and final runtime.
* `C11_BRANCH_WALSH_OPTION.md`: this report. No existing workspace file was modified; the three files listed are the only deliverables.
