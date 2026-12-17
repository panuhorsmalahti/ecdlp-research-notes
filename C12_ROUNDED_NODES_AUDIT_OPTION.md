# C12_ROUNDED_NODES_AUDIT_OPTION.md

**Task:** `CODEX_NEXT_IDEAS_12.md` Idea 27 — *Audit — certify rounded conformal nodes end to end*.
**Date:** 17 December 2026.
**Relevant prior material read:** `CODEX_NEXT_IDEAS_12.md` Idea 27; `C11_EXTRAPOLATION_OPTION.md`; `C11_EXTRAPOLATION_AUDIT.md`; `c11_extrapolation_toy.py` and `c11_extrapolation_output.txt`; `CODEX9_INTERPOLATION_OPTION.md`; Zhang `windows.tex` §9 (lines 97–171) and supplement `joint-windows.md` §4–6 (complex extrapolation, inner reciprocal removal, formula (19), error (20), precision \(P+12+\lceil\log_2 W_2\rceil\)).

**Deliverables (only these three files were created; no existing file was modified; no subagent or Codex request was launched):**
- `C12_ROUNDED_NODES_AUDIT_OPTION.md` (this note)
- `c12_rounded_nodes_toy.py` (deterministic standard-library Python; exact `fractions.Fraction` enclosures/arithmetic; `decimal` only for displayed logarithms and Chebyshev ledger formula rows)
- `c12_rounded_nodes_output.txt` (saved run: **106 checks passed, 0 failed**, Python 3.13.14, 6.636 s stored run; runtime is the only machine-dependent printed value)

**Evidence labels.**
- **PROVEN** — exact rational identities/inequalities, explicit Machin/Taylor enclosures, and the stated Cauchy/perturbation bounds.
- **TOY** — exact finite computation at the audited \(\Lambda_0=64\) rounded-node fixture, small Chebyshev fixtures, and explicit near-collision/control fixtures. Useful for exact falsification/confirmation; not an implementation of Zhang's full elliptic-net/Gaussian-sum pipeline.
- **CONJECTURE** — none is relied on.

**Scope statement.** This audit tests the §9 extrapolation/inner-reciprocal-removal interface with executable exact rational rounding at the representative ledger point \(\Lambda_0=64\). **No ordinary prime-field \(O(n^{1/3})\), practical-ECDLP, generic-curve, subexhaustive, or leading-exponent claim is made.** The central C11-10 conformal-circle reduction survives; the Chebyshev comparison rows are corrected for the missing \(1/\sigma\) or \(1/w_1\) weight factor flagged by C11-10's audit; the \(P+12+\lceil\log_2 W_2\rceil\) inner precision and common-denominator bits are explicitly charged.

---

## 0. Bottom line / stopping verdict

| Item | Result |
|---|---|
| **Exact node enclosures (\(\Lambda_0=64,N=104\))** | **PASS (PROVEN enclosure + TOY).** Machin \(\pi\) interval width \(\sim2^{-185.7}\); quadrant-reduced Taylor \(\sin/\cos\) boxes have maximum width \(\sim2^{-122}\); dyadic rounding with \(q_w=55\) gives max Euclidean distance \(\eta=1.818\times10^{-17}\approx2^{-55.6}\) from the ideal radius-\(\rho_N\) nodes, far below the C11-10 proof criterion \(7.195\times10^{-11}\approx2^{-33.7}\). All 104 rounded nodes are distinct, lie in \(|w-d|\le\rho=2/257\), satisfy \(|w|<1\) and exact \(\operatorname{Re}z\ge\sigma=1/1024\) (minimum \(9.76751034\times10^{-4}\), margin \(1.885\times10^{-7}\)); all ideal enclosure corners pass the same exact safety checks. |
| **Exact triangle error** | **PASS.** With \(\rho_N=\rho(1-1/(100N))=10399/1336400\), exact rational upper bound \(\prod_j|\tilde w_j|/(1-\max_j|\tilde w_j|)^N\) gives \(B\)-normalised \(\log_2(B\cdot\text{tri})=-644.801126\) (\(B=2^{b+5d}=2^{20}\)), strictly below \(-K=-640\); the exact rational inequality is verified. The rounded-node bound is \(\le1.02\,q_N^N\) with \(q_N=d/(1-d-\rho_N)\), \(\log_2 q_N=-6.39231852\). |
| **Independent absolute weights and perturbation propagation** | **PASS.** Exact rational weights at zero satisfy \(\sum_j L_j(0)=1\) exactly; independent rigorous sum of \(2^{128}\)-precision square-root upper bounds gives \(\log_2\sum|\tilde L_j|\in[60.46960358,60.46960358]\) (below the ideal formula \(\log_2 W_0=61.83610008\), \(W_0=3(3/2)^{103}\)). Node perturbation through \(\Omega(0),\tilde w_j,\Omega'(\tilde w_j)\) gives \(S_0=1.128\times10^{-13}\), \(\max_j S_j=5.863\times10^{-13}\), \(R_{\max}=1.000000000001\), \(W_{\rm formula,N}\log_2=61.850389\), \(W_{\rm up}=R_{\max}W_{\rm formula,N}\log_2=61.850389\), \(W_{\rm up}/W_0=1.00995353<1.03<e^{0.03}\); still \(2^{61}<W_{\rm up}<2^{62}\), so \(P=702\) is unchanged. |
| **Nearly colliding pair** | **CONTROL/STOP + repair (TOY exact).** Deliberately moving node 1 to distance \(\delta=2^{-30}\) from node 0 in the \(N=8\) rounded circle fixture gives exact independent \(\log_2\sum|\tilde L_j|=24.03034487\), exceeding the ideal-circle formula \(\log_2 W_0(N=8)=5.67970001\) by \(18.35\) bits. Formula-derived \(P=646\) fails the propagation budget; independent-sum \(P=665\) repairs it. Distinctness/perturbation still certified: \(\delta/\eta_{\rm grid}\approx5.93\times10^{6}\), derivative perturb ratio \(3.37\times10^{-7}<1/100\). The actual closest pair in the \(N=104\) rounded circle (indices 3,4) has chord \(4.700\times10^{-4}\) and \((\eta_j+\eta_k)/{\rm chord}\approx5.46\times10^{-14}\), safely separated. |
| **Chebyshev comparison with independent weights** | **PASS corrected; old rows fail.** At \(N=8,12,16\), exact rational conformal-\(w\) and direct-\(z\) Chebyshev weights independently summed show the C11-10 weight RHS omits \(1/|\text{node}_j|\): all six old RHS are rigorously below the exact \(\ell^1\) sums; the corrected RHS with \(1/\sigma\) (direct \(z\)) or \(1/w_1\) (conformal \(w\)) hold. At \(\Lambda_0=64\): Cheb real \(z\) \(N=118,\log_2W=162.3795,P=803,\) error \(\log_2=-644.255\); conformal Cheb \(w\) \(N=100,\log_2W=138.8483,P=779,\) error \(\log_2=-640.001\); circle \(N=104,P=702,\log_2W\le61.8504,\) error \(\log_2=-644.801\). Circle remains best in precision and error (conformal Cheb has 4 fewer nodes). |
| **Inner reciprocal removal / final budget** | **PASS.** Exact values at \(\Lambda_0=64,b=15,d=1\): \(R=769,D=6152,J=4{,}730{,}888\), \(B_2=1{,}240{,}173{,}903{,}872\) (\(\lceil\log_2B_2\rceil=41\)), \(l_1=6200\), \(A_1=302{,}801{,}632\), \(W_2=[2(A_1+l_1)]^{l_1}=605{,}615{,}664^{6200}\), exact \(\lceil\log_2W_2\rceil=180{,}878\), **inner precision \(P+12+\lceil\log_2W_2\rceil=702+12+180{,}878=181{,}592\) bits**. Grid error \(\log_2=-1522<-P-6=-708\); t-interpolation error \(\log_2=-5217.255<-708\); reciprocal-extrapolation rounding \(\le2^{-P-12}\) after \(W_2\); hence \(H\)-error \(<2^{-P-4}\) (exact sum check). Exact final budget \(B\cdot\text{tri}_{\rm up}+W_{\rm up}2^{-P-4}<2^{-K}\) holds: outer propagation \(\log_2=-644.1496\), geometric \(\log_2=-644.8011\), total \(\log_2=-643.4389\), **3.4389 bits below \(-640\)**. |
| **Coordinate bits / common denominators / inner precision charge** | **PASS charged.** Max \(w\) coordinate numerator/denominator bits \(=50/56\); max exact \(z=w/(4(1-w))\) coordinate bits \(=105/112\); common denominator of all \(z\)-coordinates \(=5{,}480\) bits; exact common denominator of all weights \(=106{,}619\) bits (weight component max \(9{,}256\) bits, denominator max \(9{,}203\)); product-of-denominators upper bound \(1{,}857{,}449\) bits; combined exact-weight + dyadic-inner common denominator \(\le288{,}204<2P_{\rm inner}=363{,}184\) bits. Baseline paper inner precision at the same scenario \(\approx420{,}518{,}136\) bits vs adaptive \(181{,}592\) bits (reduction \(\approx2315.7\times\); hidden polynomial factor only). |
| **Stopping verdict** | **PASS (corrected finite local guarantee) at the audited \(\Lambda_0=64\) rounded circle.** No final error-budget failure occurs. STOP conditions are explicit and met nowhere in the main circle path: non-positive perturbed chord denominator (near collision/coarse rounding), independent \(\ell^1\) or perturbed weight bound exceeding the chosen \(P\), missing Chebyshev node factor, or failure of the exact total budget inequality. The near-collision and old-Chebyshev controls deliberately trigger STOP and are repaired/corrected as above. |

---

## 1. Exact method and proof-level perturbation lemma (PROVEN)

### 1.1 Rational enclosures of the circle nodes

Let \(a=1/8\), \(w=z/(z+2a)\), \(z=w/(4(1-w))\), \(w_1=\sigma/(\sigma+2a)\), \(\rho=\theta w_1\), \(d=(1+\theta)w_1\). At \(\sigma=1/1024,\theta=2\): \(w_1=1/257,\ d=3/257,\ \rho=2/257,\ q=1/84\). For even \(N\), use the C11-10 shrunk radius
\[
\rho_N=\rho\Bigl(1-\frac1{100N}\Bigr),\qquad w_j^*=d+\rho_N e^{2\pi i j/N}.
\]
This puts every ideal node strictly inside the safe region \(\operatorname{Re}z>\sigma\), avoiding the tangent node at \(w_1\) used in the original C11-10 script.

**Enclosures (exact `Fraction`, no floating assumptions).**
- Machin: \(\pi=16\arctan(1/5)-4\arctan(1/239)\). The alternating arctan series has decreasing terms; for rational \(x>0\) the remainder after \(K\) terms has magnitude at most the next term, giving exact rational \(\pi_{\rm lo}<\pi<\pi_{\rm hi}\). At `pi_bits=180` the width is \(\sim2^{-185.7}\), and \(3.14159<\pi_{\rm lo}<\pi_{\rm hi}<3.14160\) is checked.
- For rational \(c\in[0,2]\), write \(c\pi=k(\pi/2)+d\pi\) with integer \(k=\lfloor2c\rfloor\), \(d\in[0,1/2)\). On \([0,\pi/2+]\), \(\sin\) is increasing, \(\cos\) decreasing; their alternating Taylor series are evaluated at exact rational endpoints \(d\pi_{\rm lo},d\pi_{\rm hi}\) until the next term is below \(2^{-\text{bits}}\) (long after the terms become decreasing), and the alternating next-term bound encloses the remainder. Quadrant identities produce intervals for \(\sin(c\pi),\cos(c\pi)\).
- For each \(j\), \(w_j^*\) is enclosed by a rational box \([x_{\rm lo},x_{\rm hi}]+i[y_{\rm lo},y_{\rm hi}]\). With \(q_w=\lceil\log_2N+\log_2(1/w_1)+40\rceil=55\), round each midpoint to the nearest dyadic multiple of \(2^{-q_w}\) (exact rational rounding) to obtain \(\tilde w_j=(\tilde x_j,\tilde y_j)\). For each node store
\[
\eta_j=\Bigl[\max(|\tilde x_j-x_{\rm lo}|,|\tilde x_j-x_{\rm hi}|)^2+
             \max(|\tilde y_j-y_{\rm lo}|,|\tilde y_j-y_{\rm hi}|)^2\Bigr]^{1/2}
\]
as a rigorous rational upper bound via integer square-root scaling (`frac_sqrt_upper`, relative precision \(2^{-100}\)). Then \(|\tilde w_j-w_j^*|\le\eta_j\).

The script verifies exact rational safety for all rounded nodes: \(|\tilde w_j|^2<1\), \(|\tilde w_j-d|^2\le\rho^2\), and \(\operatorname{Re}\tilde z_j=(\tilde x_j(1-\tilde x_j)-\tilde y_j^2)/(4((1-\tilde x_j)^2+\tilde y_j^2))\ge\sigma\). The C11-10 criterion \(\eta_j<\min\{\rho_N/(1000N),w_1/(1000N),\rho/(10000N^2)\}\) is checked with wide margin.

### 1.2 Exact triangle bound and perturbation propagation through weights

For any distinct nodes \(\tilde w_j\) in \(|w|<1\), let \(\tilde\Omega(w)=\prod_j(w-\tilde w_j)\) and exact Lagrange weights \(\tilde L_j(0)=\tilde\Omega(0)/((-w_j)\tilde\Omega'(\tilde w_j))\). Cauchy's formula on \(|w|=R\uparrow1\) gives the unconditional rigorous bound
\[
\left|g(0)-\sum_j\tilde L_j(0)g(\tilde w_j)\right|
\le B\cdot\frac{\prod_j|\tilde w_j|}{(1-\max_j|\tilde w_j|)^N}
=:B\cdot\text{tri}_{\rm up},
\tag{1}
\]
for every \(g\) analytic in \(|w|<1\) with \(|g|\le B\). This already accounts for rounded nodes; it does not replace the exact weights by their ideal values.

To also certify propagation of node perturbations through the weight formula, define for each \(j\)
\[
l_j=\Bigl\lfloor|\tilde w_j|\Bigr\rfloor_{\rm lower}-\eta_j>0,\qquad a_j=\frac{\eta_j}{l_j},\qquad
S_0=\sum_j a_j<1,\qquad R_0=\frac1{1-S_0}.
\]
For every \(j\ne k\), let \(d_{jk}^{\rm lo}\) be a rational lower bound for \(|\tilde w_j-\tilde w_k|\) and require
\[
L_{jk}=d_{jk}^{\rm lo}-(\eta_j+\eta_k)>0,\qquad x_{jk}=\frac{\eta_j+\eta_k}{L_{jk}},\qquad
S_j=\sum_{k\ne j}x_{jk}<1,\qquad R_j^{\rm der}=\frac1{1-S_j}.
\]
Using \(\prod(1+x_i)\le e^{\sum x_i}\le(1-\sum x_i)^{-1}\), the ideal and rounded factors \(\prod|w|\), \(|w_j|\), and \(\prod_{k\ne j}|w_j-w_k|\) differ in each direction by at most \(R_0\), \(1+a_j\), and \(R_j^{\rm der}\) respectively. Therefore each rounded weight and ideal weight ratio is bounded by
\[
\frac{|\tilde L_j|}{|L_j^*|}\le R_{\max}:=R_0\max_j\bigl((1+a_j)R_j^{\rm der}\bigr),
\]
and, since the ideal radius-\(\rho_N\) roots satisfy \(|\Omega^*(0)|=d^N-\rho_N^N\le d^N\), \(|\Omega^{*\prime}(w_j^*)|=N\rho_N^{N-1}\), \(|w_j^*|\ge d-\rho_N>w_1\),
\[
\sum_j|\tilde L_j(0)|\le R_{\max}W_{{\rm formula},N},\qquad
W_{{\rm formula},N}:=\frac{d^N}{w_1\rho_N^{N-1}}
=W_0\Bigl(\frac{\rho}{\rho_N}\Bigr)^{N-1}.
\tag{2}
\]
The script also computes the independent exact-weight \(\ell^1\) upper bound \(\sum_j\sqrt{|\tilde L_j|^2}_{\rm upper}\), and verifies both bounds.

---

## 2. Audited \(\Lambda_0=64\) endpoint-to-endpoint numbers (PROVEN exact + TOY)

Ledger extraction: \(\Lambda_0=64,\ b+5d=20,\ d=1\Rightarrow b=15,\ K=10\Lambda_0=640\). Adaptive rule gives \(R_{\rm low}=K+b+20d+32=707,\ s=\lfloor\log_2(2R_{\rm low})\rfloor=10,\ \sigma=1/1024\). Exact checks:
\[
84^{104}>2^{660}>84^{103},\qquad
2^{61}<W_0=3(3/2)^{103}<2^{62},\qquad
\lceil\log_2W_0\rceil=62,\qquad P=702.
\]
(Thus \(N=104\) is the minimal even node count for the ideal \(Bq^N\le2^{-K}\) target, and \(P=702\) the corresponding exact weight-precision ceiling.)

| Quantity | Audited exact/rigorous value |
|---|---:|
| \(N,\ q_w\) | \(104,\ 55\) |
| \(\rho_N=d-\text{leftmost clearance}\) | \(10399/1336400\) |
| Max enclosure box width | \(\sim2^{-122.0}\) |
| Max Euclidean rounding error \(\eta\) | \(1.818\times10^{-17}\) (\(\sim2^{-55.6}\)) |
| C11-10 perturbation criterion | \(7.195\times10^{-11}\) (\(\sim2^{-33.7}\)) |
| Min exact \(\operatorname{Re}\tilde z_j\) | \(0.000976751034>\sigma=0.0009765625\) |
| Max \(|\tilde w|\), disk radius \(\rho\) | \(0.019454504639<1\), \(0.007782101167\) |
| Closest pair \(N=104\) | indices 3,4; chord \(4.700\times10^{-4}\) (\(\sim2^{-11.1}\)); \((\eta_j+\eta_k)/\text{chord}\approx5.46\times10^{-14}\) |
| Exact \(\log_2(B\cdot\text{tri}_{\rm up})\) | \(-644.801126\) (target \(\le-640\)) |
| Exact \(\log_2 q_N\), \(N\log_2 q_N\) | \(-6.39231852\), \(-664.801126\) |
| Exact \(\sum_j\tilde L_j(0)\) | \(1\) (imaginary part \(0\)) exactly |
| Independent \(\log_2\sum_j|\tilde L_j|\) | \([60.46960358,\,60.46960358]\) |
| Ideal formula \(\log_2W_0,\log_2W_{\rm formula,N}\) | \(61.83610008,\ 61.85038899\) |
| \(S_0,\ \max_j S_j\) | \(1.128\times10^{-13},\ 5.863\times10^{-13}\) (at \(j=56\)) |
| \(R_{\max}\), \(W_{\rm up}\) \(\log_2\), \(W_{\rm up}/W_0\) | \(1.000000000001\), \(61.850389\), \(1.00995353<1.03<e^{0.03}\) |
| Exact weight max comp bits / denominator max bits | \(9{,}256\ /\ 9{,}203\) |
| Max \(w\) num/den bits; max \(z\) num/den bits | \(50/56\ ;\ 105/112\) |
| Common denominator of all \(z_j\) | \(5{,}480\) bits (exact LCM) |
| Common denominator of all exact weights | \(106{,}619\) bits (exact LCM) |
| Product-of-weight-denominators upper bound | \(1{,}857{,}449\) bits |
| Combined exact-weight + dyadic-inner denominator | \(\le288{,}204\) bits (\(<2P_{\rm inner}=363{,}184\)) |

**Result:** the rounded rational nodes pass the exact safety, triangle-error, independent-weight, perturbed-weight, and denominator checks. The perturbation factors are not merely \(<\exp(0.02)\)/\(\exp(0.03)\): the exact weight factor relative to the unshrunk \(W_0\) is \(1.00995353<1.03<e^{0.03}\), and the rounded triangle bound is verified exactly against \((1.02)q_N^N\).

---

## 3. Nearly colliding pair (explicit control + actual closest pair)

**Actual \(N=104\) circle:** the closest pair is indices \((3,4)\), chord \(4.700\times10^{-4}\), with \((\eta_j+\eta_k)/\text{chord}\approx5.46\times10^{-14}\). All pairwise perturbation denominators \(L_{jk}=d_{jk}^{\rm lo}-(\eta_j+\eta_k)\) are positive; this pair is not near a rounding collision.

**Deliberate near-collision fixture (TOY exact):** take the same preset at \(N=8\) (`qw=52`) and replace node 1 by
\[
\tilde w_1'=\tilde w_0-2^{-30}\quad(\text{real shift; both nodes on }y=0),
\]
while keeping the other seven rounded nodes. Both nodes remain in \(|w|<1\) and \(\operatorname{Re}z\ge\sigma\), and their exact separation is \(\delta=2^{-30}\).

| Quantity | Exact independent result |
|---|---:|
| Exact near-pair \(\log_2\sum|\tilde L_j|\) | \(24.03034487\) |
| Ideal-circle formula \(\log_2W_0(N=8)=3(3/2)^7\) | \(5.67970001\) |
| Formula violation | \(\approx18.35\) bits |
| Formula-derived \(P_{\rm formula}=K+\lceil\log_2W_0\rceil=646\) | **FAILS** propagation budget (exact check) |
| Independent-sum repair \(P=K+\lceil\log_2\ell^1_{\rm up}\rceil=665\) | **PASSES** propagation budget (+19 bits) |
| \(\delta/\eta_{\rm grid}\) (dyadic rounding radius) | \(5.93\times10^6\) |
| Derivative perturb ratio \(2\eta_{\rm grid}/(\delta-2\eta_{\rm grid})\) | \(3.37\times10^{-7}<1/100\) |

**Interpretation (honest stop condition).** Near-colliding nodes are still valid interpolation nodes inside the safe region, and the triangle error bound (1) remains valid, but the **ideal-circle weight formula (6) of C11-10 is not a bound for arbitrary reliable/perturbed rational nodes** once collisions reduce chord denominators. The independent exact \(\ell^1\) sum detects this; if one used the formula-derived \(P=646\), the propagated error would exceed \(2^{-K}\) by about \(18\) bits. Replacing \(P\) by the independent-sum ceiling \(665\) restores the budget. If a pair ever satisfies \(\delta\le2\eta_{\rm grid}\) (so \(L_{jk}\le0\)), the perturbation certificate cannot prove distinctness and the audit must STOP. The actual \(N=104\) circle has enormous clearance (\((\eta_j+\eta_k)/\text{chord}\sim5\times10^{-14}\)), so this control does not affect it.

---

## 4. Chebyshev comparison using independently summed absolute weights

### 4.1 Corrected weight bound (PROVEN)

For Chebyshev roots \(x_j=m+h\cos(\pi(j+1/2)/N)\) of \(T_N((x-m)/h)\) on a real interval, \(\Omega\) is monic with
\[
|\Omega(0)|=\frac{h^N}{2^N}\bigl(\rho_z^N+\rho_z^{-N}\bigr),\qquad
\rho_z=\frac{m}{h}+\sqrt{\Bigl(\frac{m}{h}\Bigr)^2-1},
\]
and \(|T_N'(\cos\theta_j)|=N/|\sin\theta_j|\ge N\), so \(|x_j\Omega'(x_j)|\ge |x_j|\,N h^{N-1}/2^{N-1}\) and
\[
|L_j(0)|=\frac{|\Omega(0)|}{|x_j||\Omega'(x_j)|}
\le\frac{h}{2N|x_j|}\bigl(\rho_z^N+\rho_z^{-N}\bigr).
\]
Summing \(j\):
\[
\sum_j|L_j(0)|\le
\frac{h}{2\sigma}\bigl(\rho_z^N+\rho_z^{-N}\bigr)\quad(\text{direct }z),\qquad
\sum_j|L_j(0)|\le
\frac{h_w}{2w_1}\bigl(\rho_z^N+\rho_z^{-N}\bigr)\quad(\text{conformal }w).
\tag{3}
\]
C11-10 (13)–(14) dropped the \(1/|\text{node}_j|\) factor and used only \(h/2\) or \(h_w/2\), underestimating Chebyshev weights by \(1/\sigma=1024\) (\(10\) bits) in \(z\) and \(1/w_1=257\) (\(8.0056\) bits) in \(w\).

### 4.2 Small-\(N\) independent exact checks (TOY + PROVEN comparison)

The script builds exact rational Chebyshev nodes using the same Machin/Taylor enclosures and dyadic rounding (`qw=ceil(log2 N+log2(1/w1)+40)`), computes exact rational Lagrange weights, and independently sums rigorous square-root upper/lower bounds on \(|L_j|\). Here `l1_lo`/`l1_up` bracket the exact sum; `old RHS` is \(h/2(\rho_z^N+\rho_z^{-N})\); `corrected RHS` is (3) evaluated with exact rational sqrt bounds.

| Family | \(N\) | \(\log_2\ell^1_{\rm exact}\) | old RHS \(\log_2\) | old violated? | corrected RHS \(\log_2\) | corrected holds? |
|---|---:|---:|---:|:---:|---:|:---:|
| conformal Cheb \(w\) | 8 | 9.15708691 | 3.10224636 | **YES** | 11.1078709 | yes |
| conformal Cheb \(w\) | 12 | 14.7030714 | 8.65618137 | **YES** | 16.6618059 | yes |
| conformal Cheb \(w\) | 16 | 20.2542767 | 14.2101166 | **YES** | 22.2157412 | yes |
| direct Cheb \(z\) | 8 | 9.07023638 | 1.03520472 | **YES** | 11.0352047 | yes |
| direct Cheb \(z\) | 12 | 14.5656502 | 6.53863425 | **YES** | 16.5386342 | yes |
| direct Cheb \(z\) | 16 | 20.0663291 | 12.0420641 | **YES** | 22.0420641 | yes |

The violation is rigorous because \(\ell^1_{\rm lower}>\text{old RHS}_{\rm upper}\); the corrected inequality is checked as \(\ell^1_{\rm upper}\le\text{corrected RHS}_{\rm lower}\). The small-\(N\) exact \(\ell^1\) values also reproduce C11-10 output (\(9.16,14.70,20.25\) conformal; \(9.07,14.57,20.07\) direct), confirming the enumerations.

### 4.3 Corrected \(\Lambda_0=64\) comparison rows

Error-bound formulas are unchanged (only their weight factors were wrong); \(K=640,b+5d=20\):

| Method | \(N\) | old \(P\) | **corrected \(P\)** | old \(\log_2W\) | **corrected \(\log_2W\)** | \(\log_2\) uniform error |
|---|---:|---:|---:|---:|---:|---:|
| Cheb real \(z\) | 118 | 793 | **803** | 152.3795 | **162.3795** | \(-644.25545\) |
| Conformal Cheb \(w\) | 100 | 771 | **779** | 130.8427 | **138.8483** | \(-640.00070\) |
| Conformal circle adaptive | **104** | 702 | **702** | 61.8361 (ideal) / 61.8504 (perturbed \(W_{\rm up}\)) | same | **\(-644.80113\)** |

Corrected Chebyshev \(P\) increases by exactly \(10\) bits (direct \(z\)) and \(8.0056\) bits (conformal \(w\)); both remain vastly below the paper baseline \(P=1{,}048{,}576\). The circle still has the smallest precision and best uniform error margin; conformal Chebyshev uses 4 fewer nodes but 77 more precision bits and 4.8 fewer error bits. The corrected comparison supports the C11-10 circle selection while repairing its flagged Chebyshev weight rows.

---

## 5. Inner reciprocal removal, precision charge, and final budget

### 5.1 Exact scheme and executable checks

At \(\Lambda_0=64,b=15,d=1\) with \(P=702\):
\[
R=P+b+20d+32=769,\quad D=8R=6152,\quad J=DR=4{,}730{,}888,
\]
\[
B_2=2^b(8J)^d=1{,}240{,}173{,}903{,}872,\quad \lceil\log_2B_2\rceil=41,
\]
\[
l_1=8(P+\lceil\log_2B_2\rceil+32)=6200,\quad A_1=64J+4l_1=302{,}801{,}632,
\]
\[
W_2=[2(A_1+l_1)]^{l_1}=605{,}615{,}664^{6200},\qquad \lceil\log_2W_2\rceil=180{,}878.
\]
The script forms the exact integer \(W_2\) (180,878 bits) and verifies \(W_2\le2^{180{,}878}<2W_2\). The inner reciprocal identity
\[
A(1/P',r)=-\frac1{2P'}\sum_{k=0}^{P'-1}e(rk/(2P')),\qquad
A(t,r)=\frac{t}{e(rt/2)-1},
\]
is checked as an exact polynomial identity in \(\mathbb Z[q]/(q^{P'}+1)\) for \(P'\in\{5,7,11,13,17\}\) and odd \(r\in\{\pm1,\pm3,\pm5,\pm7,\pm15\}\): \(45/45\) checks pass, using \(q^{P'}=e(r/2)=-1\) for odd \(r\) (also checked with rational trig enclosures). Formula (18)'s weight sum bound is checked exact at toy \((l_1,A_1)=(5,20),(8,15),(10,31)\): \(3/3\) pass; for the ledger \(W_2\) is the paper's valid bound.

**Precision exact value:**
\[
P_{\rm inner}=P+12+\lceil\log_2W_2\rceil
=702+12+180{,}878=\boxed{181{,}592\text{ bits}}.
\]
This dominates the outer \(P=702\) and is the true per-short-box precision; it is \(2315.7\times\) smaller than the paper baseline at the same scenario (\(420{,}518{,}136\) bits, computed from \(P_{\rm paper}=16l_0=1{,}048{,}576\), \(l_1=8{,}389{,}360\), \(\lceil\log_2W_{2,\rm paper}\rceil=419{,}469{,}548\)); still a hidden polynomial-factor reduction, not a leading-exponent change.

### 5.2 Exact error-budget algebra

The inner terms at each outer node satisfy (all checked exact):
- grid/replacement error: \(\log_2(d2^{b+d-2R})=-1522<-(P+6)=-708\);
- \(t\)-interpolation: \(2B_2(5/9)^{l_1+1}<2^{-P-6}\) via exact integer comparison \(2B_2 5^{l_1+1}2^{P+6}<9^{l_1+1}\) (\(\log_2\approx-5217.255<-708\));
- reciprocal-extrapolation rounding: \(W_2\cdot2^{-P-12-\lceil\log_2W_2\rceil}\le2^{-P-12}\).

Their sum is strictly less than \(2^{-P-6}+2^{-P-6}+2^{-P-12}=129\cdot2^{-P-12}<2^{-P-4}\) (the script checks \(129<256\) and the rational sum directly). Thus each \(H(\tilde z_j)\) has absolute error \(<2^{-P-4}\). With the perturbed independent weight bound \(W_{\rm up}\) (2) satisfying \(2^{61}<W_{\rm up}<2^{62}\), outer propagation is
\[
W_{\rm up}\cdot2^{-P-4}<2^{62-702-4}=2^{-644},
\]
\(\log_2=-644.149611\). Adding the exact rounded-node geometric triangle error \(2^{b+5d}\text{tri}_{\rm up}\) (\(\log_2=-644.801126\)) gives
\[
2^{b+5d}\text{tri}_{\rm up}+W_{\rm up}2^{-P-4}
<2^{-643.438899}<2^{-K}=2^{-640},
\]
an exact rational inequality passing with **3.4389 bits margin**; the total is a factor \(2^{-3.4389}\approx0.0922\) of the conservative target \(2^{-K}\). (If one used only the paper's lumped \(H\)-error bound \(<2^{-P}\) instead of the refined \(2^{-P-4}\), propagation would be \(\le2^{-K}\); adding the geometric \(-644.8\) term could exceed \(2^{-K}\) by \(\sim0.17\) bits, though still enormously below the paper's final \(2^{-M}\) budget via the 32-bit slack. The refined accounting above avoids that ambiguity and is what the exact script verifies.)

**Charge summary.** Coordinates \(w\): at most 56-bit dyadic denominators (\(q_w=55\)); exact \(z\): at most 112 bits numerator/denominator; exact common denominator of \(z_j\): \(5{,}480\) bits; exact weight common denominator: \(106{,}619\) bits \(<P_{\rm inner}=181{,}592\); product denominator upper bound \(1{,}857{,}449\) bits; combined exact-weight + dyadic-inner grid common denominator \(\le288{,}204<2P_{\rm inner}\) bits. These are finite bit-size charges only; the exact rational weights introduce no rounding error, and the inner short-box precision already covers all rational-data bit growth polynomially.

---

## 6. Controls, stopping rule, and honest scope

**Controls executed (all expected outcomes; included in 106 passed checks):**
1. Pi enclosure contains rational bounds \(3.14159<\pi<3.14160<22/7\); axis/quadrant sincos controls at \(c=0,\frac12,1,\frac32\) contain \((1,0),(0,1),(-1,0),(0,-1)\).
2. Bad node with \(\operatorname{Re}z=0<\sigma\) rejected; bad node \(|w|=1\) rejected; duplicate nodes raise exact `ZeroDivisionError` in the weight formula.
3. Coarse dyadic grid \(q_w=25\) produces \(\eta=1.323\times10^{-8}>\) criterion \(1.216\times10^{-8}\), caught as expected.
4. Old Chebyshev weight RHS rigorously violated at all six small-\(N\) cases; corrected RHS holds.
5. Near-colliding pair \(\delta=2^{-30}\) breaks the ideal-circle formula by \(18.35\) bits and formula \(P=646\) fails the exact budget; independent-sum \(P=665\) passes; distinctness remains certified under rounding.
6. Exact sum \(\sum_jL_j(0)=1\) holds in every weight fixture; exact inner formula (19) polynomial identity \(45/45\), formula (18) toy checks \(3/3\), all final budget inequalities exact.

**Explicit STOP rule.** The audit stops and refuses the rounded-node guarantee if any of the following occurs:
- an ideal box or rounded node fails exact \(\operatorname{Re}z\ge\sigma\), \(|w|<1\), or disk membership, or \(\eta_j\) exceeds the C11-10 perturbation criterion;
- any perturbed chord denominator \(d_{jk}^{\rm lo}-(\eta_j+\eta_k)\le0\) (near collision or coarse rounding);
- independently summed \(\ell^1\) or perturbed weight bound exceeds the precision allowance \(2^{P-K}\) or the total budget inequality (1)–(2) fails;
- the inner reciprocal precision \(P+12+\lceil\log_2W_2\rceil\) or coordinate/common-denominator bit charge is omitted, or a Chebyshev row lacks the \(1/|\text{node}_j|\) factor.

**Verdict.** For the audited \(\Lambda_0=64\) rounded conformal construct, **every check passes; no final error-budget failure occurs**. C11-10's central conformal circle result is supported by executable exact rational rounding; its Chebyshev comparison rows are corrected upward by 8–10 precision bits (still quantitatively separated from the circle), and the inner precision \(P+12+\lceil\log_2W_2\rceil=181{,}592\) bits, coordinate bits, and common denominators are fully charged. **No ordinary prime-field \(O(n^{1/3})\), practical-ECDLP, generic-curve, or leading-exponent claim is made.**

**Reproduce:** `python c12_rounded_nodes_toy.py` (deterministic standard-library Python 3.13.14; 106 checks, 0 failed; saved transcript in `c12_rounded_nodes_output.txt`).
