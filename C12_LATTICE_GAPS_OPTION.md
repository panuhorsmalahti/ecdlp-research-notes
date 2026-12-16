# C12_LATTICE_GAPS_OPTION.md

**Assignment C12-21 — Galactic: exploit gaps between successive lattice minima in the MachineFi affine seed problem**

**Deliverables.** `C12_LATTICE_GAPS_OPTION.md` (this report), `c12_lattice_gaps_toy.py`, `c12_lattice_gaps_output.txt`. No existing workspace file was modified. The deterministic exact-integer/rational script runs in **39.43 s** on this machine (under 2 min); its transcript is `c12_lattice_gaps_output.txt` (25 cases at ranks 2, 4, 6, 8, 50 shifts, 0 verification failures). No \(O(n^{1/3})\), practical-ECDLP, or leading-constant claim is made.

---

## 0. Verdict

| Question | Result |
|---|---|
| **1. Formalization and projection bound** | **Proved (Theorem 1).** Split a rank-\(r=2s\) lattice along a primitive rank-\(k\) sublattice: \(H_{\rm red}=\bigl[\begin{smallmatrix}A&C\\ C^{\mathsf T}&E\end{smallmatrix}\bigr]\), Schur complement \(S=E-C^{\mathsf T}A^{-1}C\). Completing the square gives \(Q(x,y)=(x-\mu(y))^{\mathsf T}A(x-\mu(y))+R(y)\). With Babai bound \(T_q=\frac{q^2}{4}\sum_{i\le k}h_i^2\ge q^2\rho_A^2\), every full minimizer \((x^*,y^*)\) over a parity class \((a_S,a_T)\) satisfies \(R(y^*)\le R_{\min}(a_T)+T_q\); thus its projection lies in the enlarged projected candidate set \(\mathcal C(a_T)=\{y\equiv a_T\pmod q:R(y)\le R_{\min}(a_T)+T_q\}\). Exact inner minimisation over \(\mathcal C(a_T)\) recovers the exact full minimum and every tied minimizer. This is **exact without any gap**; the gap is required to make projected classes/candidate sets cheap. |
| **2. Certified successive-minima gap** | **Exact rational criterion implemented:** for a split at \(k\), certify \(L_{\rm proj}>\gamma\max(U_k,T_q)\) with \(\gamma=4\), where \(U_k=\max_{i<k}H_{\rm red}[i,i]\ge\lambda_k(\Lambda_S)^2\) and \(L_{\rm proj}=\min_i h_i^2(S_0)/{\rm den}(S)\le\lambda_1(\Lambda_{\rm proj})^2\le\lambda_{k+1}(\Lambda)^2\), via exact LLL of the cleared-denominator Schur Gram \(S_0\). The \(L_{\rm proj}>U_k\) part is a genuine successive-minima gap; \(L_{\rm proj}>T_q\) controls the lifting perturbation. All checks use exact integers/Fractions. |
| **3. Lifting cost and failure controls** | Derived and measured. For \(q=2\), \(2^{r-k}\) projected parity classes, candidate sublevel enumeration (exact Fincke–Pohst), lifting checks \(2^k\sum_{a_T}|\mathcal C(a_T)|=2^r\cdot\overline{|\mathcal C|}\), and inner exact coset enumeration within the Babai ball are all charged. **Projected-minimiser-only lifting is not exact:** sheared lattices show tie misses (129 total) and the rank-4 rational-shift adversarial coset shows strict projected-winner failures (3 classes). Exact candidate enumeration/lifting is therefore necessary. Tie-rich projected boundaries can make \(|\mathcal C(a_T)|\) as large as 64 in the rank-8 block case; this is charged. |
| **4. Experimental battery (ranks 2,4,6,8)** | **25 cases, 50 shifts, 0 failures.** Baseline C11-13 prefix/Voronoi + seed + mod-3 Dijkstra, proposed gap+projection/lifting, and independent per-parity exhaustive Fincke–Pohst reference agree on every minimum and every tied minimizer. 13 of 25 plans have a certified split (all `block_gap`, `sheared_gap`, `window_gap`, plus the rank-4 adversarial rational shift using the same sheared lattice); `window_generic`, `nogap`, and `tie_rich` produce **no certified split** (best certified ratios 1.121–1.500, all \(<4\)) and fall back to the full-rank prefix leaf. Totals: projected classes 412; lifting checks 15,094; inner enumeration nodes/points reported per case; proposed leaf prefix checks 28,109,926 vs baseline 56,036,770 (dominated by no-split fallback cases); on split cases reductions are large (e.g., rank-8 `window_gap` prefix checks 3,512 vs 9,168,624; rank-8 `block_gap` 166,794 vs 9,235,201). |
| **5. Can gaps replace full Voronoi/parity preprocessing?** | **Not generically.** Generic window lattices have comparable successive minima (small raw gaps only, no useful certified gap), so the gap test falls back to full-rank prefix \(\mathcal A(\Lambda)\) with the same \(16.9706^r\) bound. A certified rank-\(k\) split reduces the leaf prefix rank to \(r-k\): factor \(16.9706^k\) saving. Fixed low-rank \(k=1,2\) leaves exponential base \(16.9706>6\) and still exceeds \(6^r\) for large \(r\) (for \(k=2\), already at \(r=6,8\): \(16.97^4=2^{16.34}>6^6=2^{15.51}\); \(16.97^6=2^{24.51}>6^8=2^{20.68}\)). Only large-rank splits (e.g., `window_gap` \(k=r/2\): \(16.97^{r/2}=2^{2.042r}<6^r\)) cross below \(6^r\), and only on structured lattices possessing such a gap. Restricted-rank structured improvement only; **no unconditional replacement or new ECDLP exponent is proved.** |

**Bottom line and stopping rule.** Gap separation plus exact projection/lifting is a valid, fully charged preprocessing alternative on lattices with a certified large successive-minima gap; it gives a restricted-rank improvement (significant in the structured block/sheared/window-gap cases and for balanced window-gap splits crossing below \(6^r\)). For generic `window_generic` lattices, minima are comparable (certified ratios at most ~1.5, raw adjacent gaps tiny), the certification fails, and full prefix preparation still dominates. **STOP** any claim that certified gaps replace Voronoi/parity-list preprocessing generically. No practical ECDLP, \(O(n^{1/3})\), or leading-constant claim follows.

---

## 1. Formalization

### 1.1 MachineFi affine seed problem

Let \(r=2s\) be the Poisson lattice rank. After the exact rational normalization of C11-13, the data are an integral coefficient Gram matrix \(H=B^{\mathsf T}DB\), linear term \(b=B^{\mathsf T}Dt\), and constant \(t^{\mathsf T}Dt\); for coefficient vector \(z\in\mathbb Z^r\),
\[
f_t(z)=z^{\mathsf T}Hz+2b^{\mathsf T}z+t^{\mathsf T}Dt.
\]
The required outputs are, for every parity class \(a\in\{0,1\}^r\),
\[
d_a=\min_{z\equiv a\pmod 2}f_t(z),\qquad
\mathcal T_a=\{z\equiv a\pmod2:f_t(z)=d_a\}
\]
(for both affine shifts \(t=0\) and \(t=t_c\)). The C11-13 baseline builds the full parity Voronoi list \(\mathcal A(\Lambda)\) of \(2(2^r-1)\) edges using exact rational LLL and Zhang's prefix recursion, then runs one seed CV query (for \(h=c\)) and one mod-3 coset Dijkstra per shift. Given \(\mathcal A\), the seed and Dijkstra cost is \(O^*(6^r)\) time, \(O^*(3^r)\) space; building \(\mathcal A(\Lambda)\) from scratch has proved upper bound
\[
T_{\rm prefix}=O\!\bigl(L'(6\cdot2^{3/2})^r\bigr)=O(L'\cdot16.970563^r)=O(L'\cdot2^{4.084963r}),
\tag{1.1}
\]
which exceeds \(6^r=2^{2.584963r}\). C11-13 stopped the unconditional \(6^r\) solver claim at this preprocessing bound.

### 1.2 Split along a primitive short-vector sublattice

Run exact rational LLL on \(H\): \(H_{\rm red}=U^{\mathsf T}HU\), \(z=Uu\), \(b_{\rm red}=U^{\mathsf T}b\); LLL preserves \(f_t\) and is a bijection on coefficient parity classes modulo 2. Fix a split index \(1\le k<r\), write \(u=(x,y)\) with \(x\in\mathbb Z^k,y\in\mathbb Z^m\), \(m=r-k\), and
\[
H_{\rm red}=\begin{pmatrix}A&C\\ C^{\mathsf T}&E\end{pmatrix}.
\]
The first \(k\) reduced basis vectors generate a primitive rank-\(k\) sublattice \(\Lambda_S\); let \(W=\operatorname{span}_\mathbb R\Lambda_S\), \(\pi:V\to W^\perp\) the orthogonal projection, and \(\Lambda_{\rm proj}=\pi(\Lambda)\) the projected lattice of rank \(m\). Its Gram matrix in the projected basis \(y\mapsto\pi(B_{\rm red}(0,y))\) is the rational Schur complement
\[
S=E-C^{\mathsf T}A^{-1}C\succ0.
\tag{1.2}
\]
Completing the square in \(x\) gives the exact identity
\[
Q(x,y):=f_t\bigl(U(x,y)\bigr)
 =(x-\mu(y))^{\mathsf T}A(x-\mu(y))+R(y),
\tag{1.3}
\]
\[
\mu(y)=-A^{-1}(Cy+b_S),\qquad
R(y)=y^{\mathsf T}Sy+2\tilde b^{\mathsf T}y+\tilde c,
\]
where
\[
b_S=b_{\rm red}[0:k],\quad b_T=b_{\rm red}[k:r],\quad
\tilde b=b_T-C^{\mathsf T}A^{-1}b_S,\quad
\tilde c=t^{\mathsf T}Dt-b_S^{\mathsf T}A^{-1}b_S.
\tag{1.4}
\]
For a residue modulus \(q\in\{2,3\}\), a class is \((a_S,a_T)\in(\mathbb Z/q)^k\times(\mathbb Z/q)^m\); in the MachineFi parity problem \(q=2\) and the toy's proposed solver works directly with parity classes. (The C11-13 mod-3 Dijkstra is a leaf solver for all parity classes; the projection theorem below holds for any \(q\ge2\).)

### 1.3 Certified lifting bound (Babai / covering radius)

Let \(v_1,\dots,v_k\) be a basis of \(\mathbb Z^k\) with Gram \(A\) and Gram–Schmidt squared lengths \(h_1^2,\dots,h_k^2\). For any real \(v\) and any coset \(a_S+q\mathbb Z^k\), write \(x=a_S+qu\) and \(v'=(v-a_S)/q\). Babai rounding in the Gram–Schmidt basis chooses \(u\in\mathbb Z^k\) with error coefficients \(|c_i|\le 1/2\), hence
\[
\min_{x\equiv a_S\pmod q}(x-v)^{\mathsf T}A(x-v)
 \le q^2\cdot\frac14\sum_{i=1}^k h_i^2=:T_q.
\tag{1.5}
\]
Thus \(\rho_{A,q}^2\le T_q\); for \(q=2\), \(T_2=\sum_{i\le k}h_i^2\). In the toy \(h_i^2\) are the first \(k\) Gram–Schmidt lengths of the LLL-reduced \(H_{\rm red}\) (identical to those of its leading principal block \(A\)).

### 1.4 Projection–Lifting Theorem

**Theorem 1 (Projection bound and exact lifting).** Fix \((a_S,a_T)\) and let
\[
R_{\min}(a_T)=\min_{y\equiv a_T\pmod q}R(y),\qquad
\mathcal C(a_T)=\{y\equiv a_T\pmod q:\ R(y)\le R_{\min}(a_T)+T_q\}.
\tag{1.6}
\]
Then:

1. **(Projection bound.)** For every full minimizer \((x^*,y^*)\) of \(Q\) over \(x\equiv a_S,\ y\equiv a_T\pmod q\),
   \[
   y^*\in\mathcal C(a_T).
   \tag{1.7}
   \]
2. **(Exact lifting.)** For each \(y\in\mathcal C(a_T)\), let
   \[
   d_{a_S}(y)=\min_{x\equiv a_S\pmod q}(x-\mu(y))^{\mathsf T}A(x-\mu(y)).
   \]
   Then
   \[
   \min_{x\equiv a_S,y\equiv a_T\pmod q}Q(x,y)
     =\min_{y\in\mathcal C(a_T)}\bigl(R(y)+d_{a_S}(y)\bigr),
   \tag{1.8}
   \]
   and the complete set of tied full minimizers is obtained by taking every \(y\in\mathcal C(a_T)\) attaining (1.8) together with every inner minimizer \(x\equiv a_S\pmod q\) attaining \(d_{a_S}(y)\).
3. **(Finite cost.)** \(\mathcal C(a_T)\) is finite, contained in an ellipsoid of \(S\)-squared radius \(\le T_q+\rho_{S,q}^2\) around the continuous minimizer \(y_c=-S^{-1}\tilde b\), and its points are enumerated exactly by Fincke–Pohst. Each inner minimum \(d_{a_S}(y)\) is found by enumerating the coset \(a_S+q\mathbb Z^k\) inside the Babai ball of squared \(A\)-radius \(T_q/q^2\) around \(\mu(y)\) (at least one point exists by (1.5); taking the exact minimum gives all inner ties).

**Proof.** Let \(y_0\equiv a_T\) be a projected minimizer and choose \(x_0\equiv a_S\) attaining the inner minimum for \(y_0\); by (1.5), \(Q(x_0,y_0)=R(y_0)+d_{a_S}(y_0)\le R_{\min}(a_T)+T_q\). Since \((x^*,y^*)\) minimizes \(Q\),
\[
R(y^*)\le Q(x^*,y^*)\le Q(x_0,y_0)\le R_{\min}(a_T)+T_q,
\]
so \(y^*\in\mathcal C(a_T)\). Conversely every feasible pair \((x,y)\) with \(y\in\mathcal C(a_T)\) has \(Q(x,y)\ge R(y)+d_{a_S}(y)\ge \min_{y'\in\mathcal C(a_T)}(R(y')+d_{a_S}(y'))\), and for each \(y'\) the inner minimum is attained; taking the global minimum gives (1.8) and all ties. The ellipsoid claim follows because \(R_{\min}(a_T)\le R(y_c)+q^2\rho_S^2\) via the Babai bound for \(S\) on \(a_T+q\mathbb Z^m\), where \(\rho_S^2\le\frac14\sum \tilde h_i^2\) after LLL of \(S\). \(\square\)

**Important nuance.** Theorem 1 says all full minimizers project into the **enlarged** set \(\mathcal C(a_T)\), not necessarily onto the exact projected minimizer(s) \(R(y)=R_{\min}(a_T)\). Near-boundary projected cosets can have several projected minimizers or near-minimizers within additive \(T_q\), and inner penalties can select a near-minimizer as the true full winner. This is not a technicality: the adversarial coset in §4.3 gives a strict projected-winner failure. A rule that lifts only exact projected minimizers is therefore **incorrect**; the algorithm must enumerate the whole sublevel \(\mathcal C(a_T)\) and charge it.

### 1.5 Certified successive-minima gap condition

Let \(\lambda_1(\Lambda)^2\le\dots\le\lambda_r(\Lambda)^2\) be squared successive minima in the \(H\)-metric. For a split at \(k\) on LLL-reduced \(H_{\rm red}\):

* **Upper bound on the short-block minimum:** the first \(k\) basis vectors are independent, hence
  \[
  \lambda_k(\Lambda_S)^2\le U_k:=\max_{0\le i<k}H_{\rm red}[i,i].
  \tag{1.9}
  \]
* **Lower bound on the projected shortest vector:** clear denominators of \(S\): \(S_0={\rm den}(S)\,S\in\mathbb Z^{m\times m}_{>0}\); LLL-reduce \(S_0\) with Gram–Schmidt lengths \(\tilde h_i^2\). For any nonzero integer \(y\), its last nonzero coefficient in the reduced basis forces the corresponding Gram–Schmidt coordinate to be a nonzero integer, so \(y^{\mathsf T}S_0y\ge\min_i\tilde h_i^2\). Therefore
  \[
  L_{\rm proj}:=\frac{\min_i\tilde h_i^2}{{\rm den}(S)}
   \le \lambda_1(\Lambda_{\rm proj})^2
   \le \lambda_{k+1}(\Lambda)^2,
  \tag{1.10}
  \]
  because any lattice vector outside \(\Lambda_S\) has nonzero \(W^\perp\)-projection in \(\Lambda_{\rm proj}\). If \(L_{\rm proj}>U_k\), then
  \[
  \lambda_k(\Lambda)^2\le U_k<L_{\rm proj}\le\lambda_{k+1}(\Lambda)^2,
  \tag{1.11}
  \]
  a certified genuine gap with the first \(k\) successive minima attained in \(\Lambda_S\).
* **Lifting perturbation control:** require additionally \(L_{\rm proj}>\gamma T_q\), so \(T_q<\lambda_1(\Lambda_{\rm proj})^2/\gamma\). The toy uses \(\gamma=4\) (`GAP_FACTOR=4`) and the single exact condition
  \[
  \boxed{\ L_{\rm proj}>\gamma\max(U_k,T_q)\ }
  \tag{1.12}
  \]
  for a candidate split; among passing \(k\), choose the largest certified ratio \(L_{\rm proj}/\max(U_k,T_q)\).

All quantities in (1.12) are exact rationals checked with integer/Fraction arithmetic; no floating decisions. What must be certified and is checked in the implementation:

1. \(H\) integral positive definite; exact LLL succeeds with unimodular \(U\) (\(\det U=\pm1\)), \(|\mu_{ij}|\le1/2\), \(h_{i+1}^2\ge h_i^2/2\);
2. \(A\) invertible and Schur complement \(S\) positive definite (exact inverse and successful LLL of \(S_0\), whose Gram–Schmidt positivity check raises otherwise);
3. exact denominator clearing \(S_0={\rm den}(S)S\) and exact LLL of \(S_0\); \(L_{\rm proj}\) is a lower bound on \(\lambda_1(\Lambda_{\rm proj})^2\);
4. \(U_k\) is an upper bound on \(\lambda_k(\Lambda_S)^2\); \(T_q=\frac{q^2}{4}\sum_{i\le k}h_i^2\) is the Babai inner bound from the LLL prefix Gram–Schmidt data (for \(q=2\), \(T_2=\sum_{i\le k}h_i^2\));
5. strict inequalities in (1.12) (ties fail certification and fall back), and Frobenius bit-length/denominator bounds are finite exact integers.

**Failure controls if the gap vanishes or is not useful.** (a) If no \(k\) passes (1.12), record the best certified ratio and raw strict gap count, and fall back to the full-rank prefix/Voronoi leaf solver — exactly the C11-13 baseline; gap-test LLL cost is still charged. (b) Raw strict gaps with tiny ratios are not accepted (`window_generic` has raw strict gaps but certified ratios \(\le1.5<4\)); this is the "minima all comparable" control. (c) If the Babai bound \(T_q\) is too loose to separate, the test fails conservatively rather than risking an incorrect lifting radius. (d) If one lifts only projected minimisers, the adversarial and tie-miss controls detect wrong minima/ties; the actual algorithm lifts all of \(\mathcal C(a_T)\).

### 1.6 Lifting cost across all classes

For a split at \(k\), \(q=2\):

* number of projected parity classes: \(2^m=2^{r-k}\);
* finite-precision projection enumeration: per class \(a_T\), exact Fincke–Pohst over \(\mathcal C(a_T)\); let \(N_{\rm cand}(a_T)=|\mathcal C(a_T)|\) and \(\overline N=2^{-m}\sum_{a_T}N_{\rm cand}(a_T)\);
* lifting checks over all full classes:
  \[
  N_{\rm lift}=\sum_{a_T\in\{0,1\}^m}\sum_{a_S\in\{0,1\}^k}N_{\rm cand}(a_T)
   =2^k\sum_{a_T}N_{\rm cand}(a_T)=2^r\overline N;
  \tag{1.13}
  \]
* per lift, inner exact enumeration in rank \(k\) visits the integer points of \(a_S+2\mathbb Z^k\) within the Babai ball, at most \(O(k\log k+\text{bit length})\) node work per visited point (counted in the transcript as `inner_enum_nodes`/`inner_points`);
* candidate enumeration node counts (`proj_enum_nodes`), max candidates per class, near-candidates (points of \(\mathcal C(a_T)\) that are not projected minimizers), and projected-minimizer tie counts are all measured;
* worst-case \(\overline N\) is not bounded by a universal constant under a gap alone: if the projected center sits near a \(q\)-coset Voronoi boundary, many projected points can be nearly tied within \(T_q\) (e.g. rank-8 block case has max 64 candidates/class). The exact candidate enumeration and lifting cost is therefore an essential charged term; tie-rich cases are included in the battery.

---

## 2. Cost accounting and comparison with full parity Voronoi preprocessing

### 2.1 Plan tree, gap certification, basis changes, recursion, heaps

The implementation uses an exact recursive plan `build_plan(H)` / executor `run_plan(plan,H,b,tDt)`:

* **Basis changes:** top exact LLL per plan node; LLL stats loops/swaps/size-reductions counted in `plan_lll_*`; gap-test LLLs on each candidate Schur complement counted separately in `gap_lll_*`; all rational inverses/Schur operations polynomial in \(r,L'\).
* **Gap certification:** at rank \(d\), test \(k=1,\dots,d-1\) (exact Schur complement, denominator clear, LLL of \(S_0\)). The transcript counts `gap_tests`, `gap_lll_calls`, loops/swaps/size reductions; for no-split cases this cost is charged and then the plan is a full-rank leaf.
* **Recursion:** if a split is chosen, the projected lattice with positive-definite primitive integer Gram \(H_p=({\rm den}(S)/g)\,S\) (where \(g=\gcd(S_0)\)) is planned recursively. In this battery all certified child leaves have no further certified gap, so every split plan has height 1 (`splits=13`, one leaf each); the code supports arbitrary-depth recursion and the cost formula sums over leaf ranks \(m_i\) (in our implementation with one projected child per split, there is one final leaf of rank \(m_{\rm leaf}=r-\sum k_j\), all short blocks being handled by lifting). No second-level split was triggered; this is reported rather than assumed.
* **Leaf solver:** at a leaf of rank \(m\), build the parity Voronoi list \(\mathcal A_{\rm leaf}\) by exact Zhang prefix-LLL recursion (prefix levels/queries/scales/descents/checks/ties counted), then per shift run seed CV descent + mod-3 Dijkstra with a lazy binary heap (nodes, settled, relaxations, pushes, updates, stale pops, duplicate skips, max heap size counted). Transitions arrays entries are counted in preprocessing (`trans_entries`).
* **Projected shadow objective for exactness:** \(R'(y)=R(y)-R_{\rm cont}=(y-y_c)^{\mathsf T}S(y-y_c)\ge0\) is turned into an integer quadratic \(O(y)=\alpha R'(y)\) with \(H_p=\alpha S\in\mathbb Z^{m\times m}\) and \(b_p=\alpha\tilde b\); child leaf returns exact minimum \(O_{\min}\) and scaled sublevel threshold \(\alpha T_q\). This scaling changes no minimizer or tie.

### 2.2 Proved upper bounds

Let \(p_r=(6\cdot2^{3/2})^r=16.970563^r=2^{4.084963r}\) be the proved Zhang prefix bound (1.1); conditional seed+Dijkstra given \(\mathcal A\) has bound \(6^r=2^{2.584963r}\).

* **Baseline from scratch:** \(T_{\rm base}=O(L'p_r)\) preprocessing; per shift \(O(L'6^r)\) time, \(O(3^r)\) space.
* **Gap plan with one certified split at \(k\), leaf rank \(m=r-k\):**
  \[
  T_{\rm pre,gap}
   =O(\text{poly}(r,L')) + O(L'p_m)
   =O(L'\cdot16.970563^{r-k}) \quad\text{(dominant leaf prefix)};
  \tag{2.1}
  \]
  per shift projected leaf cost \(O(L'\cdot6^{r-k})\) plus candidate enumeration and lifting:
  \[
  T_{\rm shift,gap}
   =O(L'6^{r-k}) + O(\text{proj-enum nodes} + N_{\rm lift}\cdot(\text{inner nodes}+ \text{poly}(r,L'))).
  \tag{2.2}
  \]
  Space: leaf prefix/transition space \(O(2^{r-k})\) vectors plus Dijkstra heap \(O(3^{r-k})\) (indexed; lazy heap worst-case \(O(6^{r-k})\) entries), plus candidate lists \(2^{r-k}\max|\mathcal C|\). Recursive splits replace \(p_{r-k},6^{r-k}\) by sums over leaves (and each level adds its own \(2^{m}\) projected classes and lifting).
* **Comparison with \(6^r\):** with fixed low-rank \(k\), \(p_{r-k}=p_r/16.970563^k\), still base \(16.970563>6\); it exceeds \(6^r\) for large enough \(r\) (for \(k=2\): at \(r=6\), \(p_4=16.97^4=2^{16.34}>6^6=2^{15.51}\); at \(r=8\), \(p_6=2^{24.51}>6^8=2^{20.68}\)). To get \(p_{r-k}\le6^r\) asymptotically by one split requires
  \[
  k\ge r\left(1-\frac{\log_2 6}{\log_2 16.970563}\right)
   \approx 0.3672\,r.
  \tag{2.3}
  \]
  For balanced `window_gap` split \(k=r/2\), \(p_{r/2}=(16.970563^{1/2})^r=4.1187^r=2^{2.0425r}<6^r\) for all \(r\) (e.g., rank 8 leaf rank 4: \(2^{16.34}\) vs \(6^8=2^{20.68}\)).
* **Space/tie output:** lifting does not multiply full Voronoi storage; output tied minimizers still bounded by coset structure (the algorithm outputs all ties and verifies against reference). Heap details are measured in the transcript.

### 2.3 What the toy actually measures

For each case and both shifts, the transcript records:

* **Preprocessing:** baseline LLL/prefix stats and \(|\mathcal A|\); gap plan `gap_tests`, gap-LLL calls/loops, plan splits/height/leaf ranks/leaf \(|\mathcal A|\), leaf prefix queries/scales/descents/checks/ties, `trans_entries`.
* **Per shift:** reference points/nodes/ties; baseline seed/Dijkstra counters and mismatch count; proposed split nodes, projected classes, projected enumeration nodes, projected candidates, projected minimum ties, near candidates, max candidates/class, lifting checks, inner enumeration nodes/points, leaf seed/Dijkstra counters, mismatch count vs reference and vs baseline, `proj_winner_fail`, `tie_miss`, `near_candidate_used`, examples.
* **Totals and per-rank sums** plus proved-bound comparison.

---

## 3. Experimental battery (exact integer/rational, stdlib only)

### 3.1 Cases

All 25 cases are exact direct integral instances \((B,D,t_c)\) (or one explicit rational-shift instance), solved for both shifts \(h=0\) and \(h=c\). Ranks \(r=2,4,6,8\) correspond to MachineFi Gaussian dimension \(s=r/2=1,2,3,4\).

| Category | Construction (ranks 2,4,6,8) | Purpose |
|---|---|---|
| `block_gap` | \(H=\mathrm{diag}(A_{\rm short},25I_{r-k})\) with \(k=1\) for \(r=2\) (\(A=[1]\)) and \(k=2\) for \(r\ge4\) (\(A_2=\bigl[\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\bigr]\)); \(B=I,D=H,t_c=\mathbf1\). | Clear block-diagonal gap, low-rank short block; tie-rich short block. |
| `sheared_gap` | \(H=\bigl[\begin{smallmatrix}A&C\\ C^{\mathsf T}&25I_{r-k}\end{smallmatrix}\bigr]\) with \(A_2\), \(C\) unit coupling into first two long coords; \(r=2\): \(H=\bigl[\begin{smallmatrix}2&1\\1&50\end{smallmatrix}\bigr]\). \(B=I,D=H\); \(t_c=\mathbf1\) for \(r=2\), \(t_c=[1,0,\ldots]\) for \(r\ge4\). | Certified gap with nonzero cross block and shear; projected-winner tie misses. |
| `window_gap` | Actual Hexagon window lattice \(F_0=\bigl[\begin{smallmatrix}S_x^{-1}&0\\-S_yA^{\mathsf T}&S_y\end{smallmatrix}\bigr]\) with \(d=r/2\), \(S_x=I_d\), \(S_y=5I_d\), \(A\) cyclic permutation; \(B=F_0,D=I,t_c=\mathbf1\). | Actual small window lattice with clear width-induced gap; balanced split \(k=d=r/2\) (crosses below \(6^r\) in proved bound). |
| `window_generic` | Same actual window form with distinct comparable rational spacings: \(d=1\): \(s_x=[1],s_y=[6/5]\); \(d=2\): \(s_x=[1,4/5],s_y=[6/5,9/10]\); \(d=3\): \(s_x=[1,9/10,4/5],s_y=[6/5,11/10,13/10]\); \(d=4\): \(s_x=[1,19/20,9/10,17/20],s_y=[24/20,23/20,22/20,21/20]\); \(A\) cyclic; \(Q=\mathrm{lcm}\) denominators, \(B=QF_0,D=I,t_c=\mathbf1\). | Generic window (comparable widths) — no useful gap; test stopping rule. |
| `nogap` | \(H=\mathrm{diag}(4,5,\ldots,r+3)\); \(B=I,D=H,t_c=e_1\). | Nearly equal diagonal minima, no gap. |
| `tie_rich` | \(H=I_r,B=I,D=I,t_c=e_1\). | \(3^r\) tied minimizers at \(h=0\); tie-rich no gap. |
| `adv_shift` (rank 4 only) | Same sheared rank-4 lattice \(H\), \(B=I,D=H\), rational \(t_c\) with \(U^{-T}b_{\rm red}\) chosen for reduced linear term \(b_{\rm red}=(2,-1,-9/10,-19/20)\). | Strict projected-winner failure after lifting (adversarial coset control). |

Structural note on the window lattices: for diagonal \(S_x,S_y\) and integer \(A\), the set \(F_0\mathbb Z^{2d}\) equals \(S_x^{-1}\mathbb Z^d\times S_y\mathbb Z^d\) (since \(w-A^{\mathsf T}v\) ranges over all \(\mathbb Z^d\)), so the lattice is an orthogonal box product with spacings \(S_x^{-1}\) and \(S_y\); \(A\) shears the basis only. Consequently `window_gap` has clean spacing gap \(5\) (squared 25) at split \(k=d\), whereas `window_generic` has all \(2d\) spacings within a bounded ratio (max/min \(\le1.63\)), so successive minima are comparable and no useful gap exists. This is why generic window lattices defeat gap preprocessing in this model.

### 3.2 Verification and adversarial results

All 25 cases (50 shifts) satisfy:

* baseline (C11-13 full prefix/Voronoi + seed + mod-3 Dijkstra) matches the independent per-parity exhaustive reference exactly on every parity minimum and every tied-minimizer set: **0 baseline mismatches**;
* proposed gap+projection/lifting matches reference exactly and matches baseline exactly: **0 gap mismatches**, **0 gap-vs-baseline mismatches**;
* gap certification splits only where expected: `block_gap`, `sheared_gap`, `window_gap` and `adv_shift` (13 split plans); `window_generic`, `nogap`, `tie_rich` are leaf fallbacks (0 splits), recording gap-test cost and best certified ratio; e.g., rank-8 `window_generic` best certified ratio \(1.121<4\), raw strict adjacent gaps \(3/7\) only; `nogap` best ratio \(1.250\), `tie_rich` ratio \(1.000\).
* Certified ratios/splits observed:

| rank | block_gap | sheared_gap | window_gap |
|---:|---|---|---|
| 2 | k=1, ratio 25.000, leaf 1 | k=1, ratio 24.750, leaf 1 | k=1, ratio 25.000, leaf 1 |
| 4 | k=2, ratio 7.143, leaf 2 | k=2, ratio 6.951, leaf 2 | k=2, ratio 12.500, leaf 2 |
| 6 | k=2, ratio 7.143, leaf 4 | k=2, ratio 6.951, leaf 4 | k=3, ratio 8.333, leaf 3 |
| 8 | k=2, ratio 7.143, leaf 6 | k=2, ratio 6.951, leaf 6 | k=4, ratio 6.250, leaf 4 |

`r4_adv_shift` shares the sheared rank-4 lattice plan (k=2, ratio 6.951, leaf rank 2).

**Projected-winner failures and tie misses (charged controls).** The transcript records:

* `sheared_gap` rank 4/6/8: tie misses 6/24/96 across both shifts; projective-minimum-only lifting misses tied full minimizers (e.g., rank 8 class examples show near candidate \(y\) not among projected minimizers yielding additional tied full minimizer). `near_candidate_used` equals those counts; the full sublevel lifting recovers them exactly.
* `r4_adv_shift` at \(h=c\): **3 strict winner-failure classes** (`proj_winner_fail=3`, `near_candidate_used=3`). Example from transcript: class reduced parity `(aS=0, ap=3)` with full lifted best value \(35307241/710400\approx49.702\) at pair `(-2,0,-1,-1)` (and others) versus projected-minimizer-only best \(35449321/710400\approx49.903\); strict difference \(0.2=142080/710400\). Lifting only exact projected minimizers would return the wrong minimum (not merely miss a tie). The exact sublevel lifting returns the correct answer (0 verification mismatches).
* Tie-rich projected boundaries are charged: rank-8 `block_gap` has max 64 candidates per projected class, 729 total projected candidates, 2,916 lift checks per shift, 12,393 inner nodes / 5,103 inner points; rank-8 `window_gap` \(h=0\) has 81 projected candidates, 1,296 lift checks, 21,303 inner nodes / 7,209 inner points.

### 3.3 Headline operation counts (from `c12_lattice_gaps_output.txt`)

Summary table (per case, both shifts; exact rows in output):

| rank | case | plan / leaf ranks | base prefix q / checks | gap leaf prefix q / checks | base relax | gap relax | proj classes | lift checks | win fail / tie miss |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
| 2 | block_gap | split [1] | 5 / 46 | 0 / 0 | 108 | 12 | 4 | 12 | 0 / 0 |
| 2 | sheared_gap | split [1] | 5 / 57 | 0 / 0 | 108 | 12 | 4 | 12 | 0 / 0 |
| 2 | window_gap | split [1] | 5 / 46 | 0 / 0 | 108 | 12 | 4 | 10 | 0 / 0 |
| 2 | window_generic | leaf [2] | 5 / 54 | 5 / 54 | 108 | 108 | 0 | 0 | 0 / 0 |
| 2 | nogap | leaf [2] | 5 / 40 | 5 / 40 | 108 | 108 | 0 | 0 | 0 / 0 |
| 2 | tie_rich | leaf [2] | 5 / 34 | 5 / 34 | 108 | 108 | 0 | 0 | 0 / 0 |
| 4 | block_gap | split [2] | 75 / 4,965 | 5 / 34 | 4,860 | 108 | 8 | 72 | 0 / 0 |
| 4 | sheared_gap | split [2] | 75 / 5,093 | 5 / 61 | 4,860 | 108 | 8 | 72 | 0 / 6 |
| 4 | window_gap | split [2] | 75 / 4,918 | 5 / 34 | 4,860 | 108 | 8 | 52 | 0 / 0 |
| 4 | window_generic | leaf [4] | 75 / 5,970 | 75 / 5,970 | 4,860 | 4,860 | 0 | 0 | 0 / 0 |
| 4 | nogap | leaf [4] | 75 / 4,370 | 75 / 4,370 | 4,860 | 4,860 | 0 | 0 | 0 / 0 |
| 4 | tie_rich | leaf [4] | 75 / 3,512 | 75 / 3,512 | 4,860 | 4,860 | 0 | 0 | 0 / 0 |
| 4 | adv_shift | split [2] | 75 / 5,093 | 5 / 61 | 4,860 | 108 | 8 | 72 | 3 / 3 |
| 6 | block_gap | split [4] | 719 / 236,121 | 75 / 3,512 | 183,708 | 4,860 | 32 | 648 | 0 / 0 |
| 6 | sheared_gap | split [4] | 719 / 236,618 | 75 / 5,628 | 183,708 | 4,860 | 32 | 648 | 0 / 24 |
| 6 | window_gap | split [3] | 719 / 233,268 | 22 / 418 | 183,708 | 756 | 16 | 280 | 0 / 0 |
| 6 | window_generic | leaf [6] | 719 / 281,526 | 719 / 281,526 | 183,708 | 183,708 | 0 | 0 | 0 / 0 |
| 6 | nogap | leaf [6] | 719 / 212,364 | 719 / 212,364 | 183,708 | 183,708 | 0 | 0 | 0 / 0 |
| 6 | tie_rich | leaf [6] | 719 / 166,794 | 719 / 166,794 | 183,708 | 183,708 | 0 | 0 | 0 / 0 |
| 8 | block_gap | split [6] | 6,133 / 9,235,201 | 719 / 166,794 | 6,692,220 | 183,708 | 128 | 5,832 | 0 / 0 |
| 8 | sheared_gap | split [6] | 6,133 / 9,238,250 | 719 / 261,402 | 6,692,220 | 183,708 | 128 | 5,832 | 0 / 96 |
| 8 | window_gap | split [4] | 6,133 / 9,168,624 | 75 / 3,512 | 6,692,220 | 4,860 | 32 | 1,552 | 0 / 0 |
| 8 | window_generic | leaf [8] | 6,133 / 11,895,642 | 6,133 / 11,895,642 | 6,692,220 | 6,692,220 | 0 | 0 | 0 / 0 |
| 8 | nogap | leaf [8] | 6,133 / 8,465,032 | 6,133 / 8,465,032 | 6,692,220 | 6,692,220 | 0 | 0 | 0 / 0 |
| 8 | tie_rich | leaf [8] | 6,133 / 6,633,132 | 6,133 / 6,633,132 | 6,692,220 | 6,692,220 | 0 | 0 | 0 / 0 |

Here `gap relax` counts projected leaf Dijkstra relaxations only; candidate enumeration, lifting checks, and inner exact enumeration are separate charged quantities listed in the text and per-case transcript.

Aggregate totals over 25 cases (50 shifts):

* baseline prefix queries/checks: **41,667 / 56,036,770**; gap leaf prefix queries/checks: **22,501 / 28,109,926** (gap total still includes full-rank leaf fallbacks for no-split cases; on the 13 split cases reductions are e.g. rank-8 block/sheared \(9.2\text{M}\to0.17/0.26\text{M}\), window_gap \(9.17\text{M}\to3,512\), window_gap r6 \(233,268\to418\));
* baseline Dijkstra relaxations: **41,290,236**; gap leaf Dijkstra relaxations: **21,025,908** (split cases: rank-8 block/sheared \(6,692,220\to183,708\), window_gap \(6,692,220\to4,860\); no-split cases unchanged at 6,692,220 / 183,708 etc.);
* gap certification: **124 gap tests**, 13 certified splits, all exact rational; gap-LLL loops/swaps/size reductions reported per case (e.g., rank-8 `window_gap`: 10 gap tests, 24 loops; plan-node LLL loops/swaps/size reductions 41/16/8);
* projected classes: **412**; lifting checks: **15,094**; projected winner failures: **3** (adversarial shift); tie misses: **129** (sheared lattice); near-candidate-used equals tie/winner failures; inner enumeration nodes/points and projected enumeration nodes per case in transcript;
* verification failures: **0 baseline, 0 gap, 0 gap-vs-baseline** across all 25 cases / 50 shifts; all tied minimizers recovered (e.g., rank-8 `tie_rich` 6,561 ties per shift; rank-8 `block_gap` 5,103; rank-8 `window_gap` 6,561 at \(h=0\), 1,296 at \(h=c\)).

### 3.4 Bit lengths and administrative cost

The script uses only Python stdlib exact `int`/`Fraction`; no floating decisions. Observed input bit lengths: \(B\le5,D\le5,H\le10\) (window_generic \(H\le10\)), shift bit lengths 0–1; internal projected metrics \(H_p\) and rational linear terms are polynomial-bit; all decisions are exact comparisons. The rational adversarial shift has denominators dividing 35,520. Runtime **39.43 s** (<2 min) deterministic; no external libraries, no network. Reference per-parity Fincke–Pohst enumerates only points up to each parity's certified candidate upper bound (still exhaustive for every parity class), and is test-harness work, not part of the solver's claimed cost.

---

## 4. Cost summary and stopping rule

1. **What gap preprocessing buys.** On a lattice with a certified split at rank \(k\), the projected problem has rank \(m=r-k\). The toy builds the projected leaf parity list recursively with exact prefix-LLL/Voronoi and solves all projected parity classes by seed+mod-3 Dijkstra, then performs exact candidate sublevel enumeration and inner lifting. In actual counts at rank 8: `block_gap` leaf prefix checks 166,794 vs 9,235,201 (factor ~55), leaf Dijkstra relaxations 183,708 vs 6,692,220 (factor ~36), projected classes 64, lifting checks 2,916/shift, inner enumeration ~12k nodes; `window_gap` leaf prefix checks 3,512 vs 9,168,624 (factor ~2,611), leaf Dijkstra relaxations 4,860 vs 6,692,220 (factor ~1,377), projected classes 16, lifting checks 1,296 (h=0)/256 (h=c), inner nodes 21,303/4,208. All lifting and inner enumeration work is charged.
2. **Proved bound comparison.** Baseline full prefix bound \(16.9706^r>6^r\) for all \(r\). One certified split at \(k\) gives leaf prefix bound \(16.9706^{r-k}\). For fixed low-rank \(k=1,2\), this is only a factor \(16.9706^k\) improvement; the base remains \(16.9706>6\), and for \(k=2\) the bound still exceeds \(6^r\) at \(r=6\) (\(2^{16.34}>2^{15.51}\)) and \(r=8\) (\(2^{24.51}>2^{20.68}\)). Crossing below \(6^r\) by one split requires \(k\gtrsim0.367r\); `window_gap` with \(k=r/2\) achieves this (\(2^{2.042r}<6^r\)) only because its window spacings have a clean half-rank gap.
3. **Where gaps vanish.** `window_generic` (all \(2d\) spacing ratios \(\le1.63\)), `nogap` (minima \(\sqrt4,\dots,\sqrt{11}\), ratio² \(\le2.75\)) and `tie_rich` (all minima equal) produce **no certified split**: exact gap test finds best certified ratios 1.44/1.27/1.27/1.12 (window_generic ranks 2/4/6/8), 1.25 (nogap), 1.0 (tie_rich) — all below \(\gamma=4\). Their plans fall back to the full-rank prefix leaf, whose cost is identical to the C11-13 baseline; the gap-certification LLL cost is still paid (recorded), so gaps do **not** replace Voronoi/parity preprocessing on generic window lattices.
4. **Adversarial/lifting control.** Even with a certified gap (ratio ~7), projecting to exact projected minimizers and lifting only those is **not** correct: sheared lattices have 129 tie misses across the battery, and the rank-4 rational-shift adversarial coset has 3 strict winner failures (projected minimum 49.902 vs true lifted minimum 49.702). The projection bound Theorem 1 is exact only when the whole sublevel \(\mathcal C(a_T)=R^{-1}((-\infty,R_{\min}+T_q])\) is lifted; its size can grow at projected Voronoi boundaries (e.g., 64 candidates/class in rank-8 block case), so lifting enumeration and inner exact CVP are unavoidable charged costs.
5. **Stopping rule.** Stop any unconditional claim that certified gaps replace full Voronoi/parity-list preprocessing: generic window lattices have no useful certified gap and prefix preparation still dominates; fixed low-rank splits retain the \(16.9706\) exponential base. Keep only the exact projection/lifting theorem and the restricted-rank structured improvement for lattices with a certified gap of rank \(k\) (with \(k\gtrsim0.367r\) needed to beat the \(6^r\) preprocessing bound; balanced window-gap lattices are an example). No \(O(n^{1/3})\), practical-ECDLP, or leading-constant claim is made.

---

## 5. Reproducibility and files

```
python c12_lattice_gaps_toy.py > c12_lattice_gaps_output.txt
```

(PowerShell/`cmd` ASCII output; deterministic, exact integer/Fraction stdlib only; runtime **39.43 s** < 2 min.)

Files produced (no existing workspace file modified):

* `C12_LATTICE_GAPS_OPTION.md` — this report: formalization, projection–lifting theorem, certified gap condition, cost accounting, experiments, stopping verdict.
* `c12_lattice_gaps_toy.py` — exact deterministic implementation: rational/integer helpers, exact LLL, Zhang prefix-LLL/Voronoi parity list, optimized mod-3 Dijkstra, recursive certified gap plan, exact projected sublevel enumeration, inner coset lifting, per-parity exhaustive reference, 25-case rank 2/4/6/8 battery (including actual small window lattices and adversarial rational shift), operation ledger and stopping-rule output.
* `c12_lattice_gaps_output.txt` — full transcript: per-case plans/gap tests/preprocessing/shift stats/verification/adversarial examples, summary table, totals, proved-bound comparison, stopping verdict, runtime.
