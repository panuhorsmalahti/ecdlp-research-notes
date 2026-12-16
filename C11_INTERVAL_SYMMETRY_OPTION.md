# C11-14 — Quotienting interval-scale assignments by exact permutation symmetry

**Date:** 16 Dec 2026  
**Track:** Ordinary prime-field ECDLP; Zhang official TeX `arithmetic.tex` (§8), `windows.tex` (§9), `shells.tex` (§6), `tate.tex` (§7), `nets.tex` (§3), `lifting.tex` (§8/§10); C9-3 interval pruning; C10-E19 Gaussian involution.  
**Deliverables:** this note, `c11_interval_symmetry_toy.py`, `c11_interval_symmetry_output.txt` (deterministic exact-arithmetic run: **74/74 assertions passed, 0 failed, 22.66 s** on this machine; saved transcript). No existing file was modified.  
**Evidence labels:** **PROOF** = exact algebra; **TOY** = exact rational/integer finite computation on small fixtures/controls; **CONDITIONAL/UNPROVEN** = not established for genuine worst groups. No \(O(n^{1/3})\), practical-ECDLP, or leading-constant improvement is claimed.

---

## 0. Bottom line

| Question | Result |
|---|---|
| **Exact orbit/histogram algebra (PROOF)** | For a class of \(m\) intervals that are genuinely permuted by \(S_m\) while all coloured data is preserved, \(S_m\) acts on the \(q^m\) scale assignments by permuting coordinates. If each interval has \(q=J\) scale colours the orbit count is \(\binom{J+m-1}{m}\) instead of \(J^m\); with the full §9.2 colours \(q=1+2J\) it is \(\binom{2J+m}{m}\). Each orbit must be weighted by its size (multinomial multiplicity) when one representative is evaluated. For a subgroup \(H\le S_m\) the count is Burnside's \((1/|H|)\sum_{h\in H}q^{c(h)}\). Nontrivial phase/sign characters or broken outer weights/shell tables invalidate plain orbit aggregation. |
| **Genuine fixtures: aut groups (TOY, exact)** | \(G_1\) Example 6.2 shell level (\(s=4\), no intervals): full integral \(\operatorname{Aut}(G)\) = signed-permutation group of order **384** (bounded shell-level symmetry). \(G_2\) F1 ordinary theta (\(s=3\)): integral \(\operatorname{Aut}(G)=16\), full coloured-data aut = **1**; auxiliary primes \(\ell=5,7,13\) still **1**. \(G_3\) F2 first-difference (\(s=8\), 3 tables, interval \(k\ge0\)): exact full integral \(\operatorname{Aut}(G)=\) **9216**, but full coloured-data aut = **1**. \(G_4\) Example 3.3 equal-block chain (\(s=9\), 3 blocks, 3 slots): inside the natural 48-element chain-block group, genuine aut = **1** (symmetric artificial control = **6**, four single-feature breakers Y-power / branch-step / offset / column-factor all **1**). |
| **Auxiliary-prime specialization (TOY, exact)** | \(G_5\): two valid rational \(h=1\) shell tables \(T_1=(1,1,0)\) and \(T_2=(1,-4,5)=T_1+5(0,-1,1)\) have same cutoff and differ over \(\mathbb Q\) but are congruent mod 5. Pre-specialization full aut = **1**; at \(\ell=5\) full aut = **2** (block swap); at \(\ell=7\) back to **1**. Example 6.2 cleared weights \((3,-45,1)\) have pairwise-difference gcd 2, so no odd prime \(\ge5\) collides its three nonzero weights (at \(\ell=3\), two vanish). Exact auxiliary sum (8.3) also drops the analytic Gaussian \(G\); a control shows pre aut 1 → aux aut \(S_3\) of order **6** even though \(G\) distinguished the blocks. |
| **Artificial positive controls/breakers (TOY, exact)** | \(S_2,S_3,S_4\) symmetric controls have aut orders **2,6,24** and orbit counts matching \(\binom{J+m-1}{m}\). Single breakers reduce groups as expected: different Y powers/phase **1**, branch linear term **1**, branch parity **2**, one offset **2** (all offsets **1**), one sign **2**, column attributes **1**, different G coefficients **1**, different shell weight table **2**; partial sign on 4 slots **4**. At \(q=3,d=3\): symmetric orbits 10/27 (factor 2.70) vs identity 27/27. |
| **Orbit/canonicalisation/evaluation test (TOY)** | Exact enumeration for symmetric \(m=3,q=3\): 27 assignments → **10** orbits, values equal within every orbit, orbit-weighted representative sum equals full sum exactly, full sum \(=-288/125+(142/25)i\in\mathbb Q(i)\); orbit sizes \([1,1,1,3,3,3,3,3,3,6]\); reps evaluated 10 instead of 27 (measured toy time ratio 3.68 in saved run). |
| **Cost and stopping rule** | Measured toy stages (saved run): preprocessing 0.0010 s; discovery 48 maps 0.016 s, 384 maps 0.256 s; F2 9216 full integral Aut(\(G\)) checks 18.1 s (finds 1); orbit enumeration 256→35 orbits 0.00070 s; canonicalisation/multiplicity 0.00005 s; aux specialization 0.23 s/0.10 s/0.07 s for pre/\(\ell=5\)/\(\ell=7\). **All genuine worst-group fixtures have only identity or bounded-size lattice/shell orbits; no genuine large \(S_m\) class was found.** Stopping rule triggered: stop general leading claims; do not count artificial symmetric controls as genuine. Exact algebra remains valid. |

**Verdict.** The orbit algebra is exact and clean, but the symmetry it needs is absent in the tested genuine equal-block chain groups: distinguishing powers of \(Y\), branch/chain steps, affine offsets, signs/parity, column factors and shell weights reduce the induced permutation group on interval slots to \(\{1\}\) (or a bounded shell-signed-permutation group acting trivially on slots). No \(O(n^{1/3})\), ECDLP, or leading-constant saving is established.

---

## 1. Extraction from Zhang TeX / §9

### 1.1 Source map

| File / place | Extracted data |
|---|---|
| `arithmetic.tex` eq. (8.1) / `eq:window` | Window call \(S=\sum_{z\in\mathbb Z^s}e^{-\pi G(z)}\ee(Q(z))\prod_{i=1}^{d'}\mathbf 1_{[a_i,a_i+L_i)}(p_i(z))\), \(p_i\) integral affine, \(G,Q\) rational degree \(\le2\), \(A_G\succ0\). |
| `windows.tex` §9.2 `eq:scales` | Dyadic scales \(\sigma_j=L_i/2^j\), \(J_i=\lceil\log_2(2A_0L_i)\rceil\), \(A_0^2\ge4T_0\), \(T_0=M+b+d+32\); factors \(f_i(x_i)=F(x_i)-F(y_i)\), \(F=\Phi-\frac12\), \(y_i=x_i-1\) (coarse) or \(x_i/2\) (fine, left/right endpoint); \(N_G=\prod_i(1+2J_i)\). |
| `windows.tex` §9.3–9.4 `eq:halfgrid`, `eq:recip`, `eq:shortbox` | Half-grid Fourier \(r_j=2j+1\), \(D=8R\), \(R=P+b+20d+32\), \(J=DR\); phase \(Q(z)+\sum_i r_iX_i(z)/(2D)+\sum_i r_i k_i/(2P')\); damping \(G(z)+\epsilon\sum_i x_i^2+\sum_i r_i^2/(4D^2)\); reciprocal interpolation periods \(P'=A_1+j\), \(A_1=64J+4l_1\). |
| `arithmetic.tex` §8 `eq:filter`, `eq:integer` | Damped congruence tables \(L_i'=8h(m_i+1)\), \(\tilde L_i'=...\); finite Fourier phases \(b_iJ_i/L_i'\); at auxiliary prime \(\ell>D_Z+\sum\deg V_j+2\): primitive root \(\rho\), table entry \(a_{i,j}=((D_ic_{i,j})\bmod M_0)\bmod\ell\), sign \((-1)^{\sigma(z)}\) with exponent contribution \((\ell-1)\sigma(z)/2\) to integer phase \(P(z)\), integer sum \(\sum_z f_{P(z)\bmod(\ell-1)}\prod_\nu\mathbf1_{I_\nu}(p_\nu(z))\prod_i a_{i,J_i(z)}\mathbf1_{J_i(z)\le m_i}\). |
| `shells.tex` Lemma 6.1 / Example 6.2 | \(A\ge2\) even, \(B=A^2+1\), \(N_0=4B\), \(H_h=\lfloor hN_0^2/12\rfloor=\lfloor4hB^2/3\rfloor\); \(R(v,w)=\|v\|^2+\|w\|^2\), \(a_j(z)=\#\{(v,w):v+Aw\equiv z\pmod B,R(v,w)=j\}\); rational weights \(c_j\) with \(\sum c_ja_j(z)=1\); Example: \(A=2,h=2,H=66\), \(c_0=1,c_2=-15,c_{66}=1/3\), counts \((a_0,a_2,a_{66})=(1,0,0)\) at label 0 and \((0,1,48)\) at all other 24 labels. |
| `shells.tex` §6.2–6.3 | Slope cut \(\lambda_j=B^{2j}/(4K)\); middle test \(F_j(\nu,k)=8K\nu-B^{2j}(2k+1)\ge0\); active-level counts \((g,j,2g-j)\); parity substitution \(L=v+\sum c_jz_j'\Rightarrow v=1+2z'-\sum(c_j\bmod2)z_j'\). |
| `tate.tex` §7 / `nets.tex` §3 | Theta/quotient exponents \(T_l=l(l-1)/2\), \(E=T_l+T_{\nu+1}+\nu k\), \(w=bl+k\); branch multipliers \(W_\epsilon(S)\), branch vector \(\epsilon\in\{\pm1\}^s\); chain \(0=A_0<\cdots<A_t=M\), \(\Omega(v)=\sum_j C_{b_j,v}W_{(A_{j+1}+A_j)v+2e}\prod_{h\ne j,j+1}W_{A_hv+e}^2\); Example 3.3 \(y^2=x^3+x+1/\mathbb F_{13}\), \((4,2)\) order 9, endpoints \(0,1,4,9\), \(b=(1,3,5)\). |
| `search.tex` §3/§5 `eq:chain`, `eq:change` | \(C_{cY^h,v}=C_{c,Y^hv}\prod_{j<h}C_{Y,Y^jv}\); column transformation \(\mathcal J(v)=\prod W_{t_j}^{A_j(v)}\prod_{i<j}W_{t_i+t_j}^{v_iv_j}\); column factors/powers of \(Y\) and shifts distinguish blocks. |
| `lifting.tex` | Clearing \(D_w=p^eD'\), \(M_0=p^{e+1}\), signs kept integer, unit shifts \(U^{P(z)+J_0}U'^{J_0}\), \(J_0=C^2+1\), degree \(N=1+E_*+3Kr_0J_0\le Y^2D_*\). |

### 1.2 Interval coordinates and scale colours

For slot \(i\), let \(\beta_i=a_i-\tfrac12\). Windows §9.2 rewrites the indicator by the telescoping identity
\[
 E_{\sigma}(u)=\Phi\!\left(\frac{u-\beta_i}{\sigma}\right)-\Phi\!\left(\frac{u-\beta_i-L_i}{\sigma}\right),\qquad
 \mathbf1_{[a_i,a_i+L_i)}=E_{L_i}+\sum_{j=1}^{J_i}(E_{L_i/2^j}-E_{L_i/2^{j-1}})
\]
and separates endpoints into \(F(x_i)-F(y_i)\). With \(\sigma_i\) the chosen scale and \(e_i\) the chosen endpoint:
\[
 x_i(z)=\frac{p_i(z)-e_i}{\sigma_i}=:\alpha_i^Tz+\beta_i .
\]
The **colour set** of a finite slot is
\[
 \mathcal C_i=\{\text{coarse}\}\cup\{L_j,R_j:1\le j\le J_i\},
 \qquad q_i=|\mathcal C_i|=1+2J_i,
\]
with data
* coarse: \(\sigma_i=L_i,\ e_i=a_i-\tfrac12,\ y_i=x_i-1\), sign \(+1\);
* \(L_j\) (left endpoint): \(\sigma_i=L_i/2^j,\ e_i=a_i-\tfrac12,\ y_i=x_i/2\), sign \(+1\);
* \(R_j\) (right endpoint): \(\sigma_i=L_i/2^j,\ e_i=a_i+L_i-\tfrac12,\ y_i=x_i/2\), sign \(-1\).

Thus a scale assignment is \(\mathbf c=(c_1,\dots,c_d)\in\prod_i\mathcal C_i\), of naive size \(\prod_i(1+2J_i)=N_G\). The **scale collection** is \(J=(J_1,\dots,J_d)\); for a single-endpoint/common-side class with \(J\) scales the colour count is \(J\) (or \(J+1\) including the coarse term). The smoothing error \(d\,2^{b-4T_0}\), extrapolation weights \(\omega_j\), half-grid frequencies and endpoint sign \(2^{-d}/(2P')^d\) are common to all slots/colours; slot-dependent colour data are \((\sigma_i,e_i,\text{side},s_i)\) plus any attached table/column labels.

### 1.3 Coloured quadratic matrices

After fixing a scale assignment \(\mathbf c\) and the Fourier/endpoint expansion, the variables are \(w=(z,\mu,k)\) where \(z\in\mathbb Z^s\) are lattice variables, \(\mu_i=2j_i+1\in\{-2J+1,\dots,2J-1\}\) are half-grid frequencies and \(k_i\in\{0,\dots,P'-1\}\) are reciprocal variables. The Gaussian exponent is
\[
 G_{\mathbf c}(w)=G(z)+\epsilon\sum_i x_i(z)^2+\sum_i\frac{\mu_i^2}{4D^2},
\]
so its quadratic matrix has blocks
\[
 A_{\mathrm{tot}}=\begin{pmatrix}
 A_G+\epsilon\sum_i\alpha_i\alpha_i^T & 0 & 0\\
 0 & \operatorname{diag}(1/(4D^2)) & 0\\
 0&0&0
 \end{pmatrix}
\]
plus linear terms from \(-2\epsilon e_i\alpha_i^Tz/\sigma_i\); the matrix is rational positive definite on \(z,\mu\) (the \(k_i\) enter linearly through the phase/reciprocal representation, or as intervals in the short-box form). The **quadratic phase** is
\[
 Q_{\mathbf c}(w)=Q(z)+\sum_i \mu_i\frac{X_i(z)}{2D}+\sum_i \mu_i\frac{k_i}{2P'},
\]
with \(X_i=x_i\) or \(y_i\), modulo denominator
\[
 D_{\mathrm{ph}}=\operatorname{lcm}\!\big(D_Q,\,2D,\,2P'\big)
\]
in the analytic half-grid form. In the damped-congruence form `eq:filter`, the additional phases are \(b_iJ_i(z)/L_i'\) (quadratic \(J_i\), frequency \(b_i\in\mathbb Z/L_i'\mathbb Z\)) and the auxiliary-prime phase \(b_0P(z)/(\ell-1)\); the denominator then also includes \(\ell-1\) and each \(L_i'\). In the raw auxiliary sum `eq:integer` no Gaussian remains: the data are the integer-valued quadratic \(P(z)\bmod(\ell-1)\) (discrete-log quadratic from unit bases plus the sign term \((\ell-1)\sigma(z)/2\)), the affine intervals, the table cutoffs/weights reduced mod \(\ell\), and the sign.

**Colours.** Each colour carries outer rational coefficients: the endpoint/scale sign \(s_i\in\{\pm1\}\), the frequency Fourier weight of the level table (damped transform of \(a_{i,j}\) at period \(L_i'\)), the auxiliary Fourier weight of \(f_{P\bmod(\ell-1)}\) at period \(\ell-1\), and the interpolation weights in \(\epsilon,t\). Importance: two intervals are interchangeable only if their affine forms, offsets, lengths, scale collections, endpoint signs, table/level weights and (after specialization) prime-dependent residues all match.

### 1.4 Shell weights, signs/parity, clearing and specialization

Shell weights enter as finite tables: a level has \(h\) active coordinates, shell quadratic \(J_{\rm lev}(z)=\sum_{a=1}^{h}(v_a^2+w_a^2)\) (after substituting redundant digits), cutoff \(m=H_h\) and rational weights \(c_0,\dots,c_H\). In (8.3) each table is cleared by a common denominator \(D_i\) (a level factor of \(D_w=p^eD'\)), entries are \(a_{i,j}=((D_ic_{i,j})\bmod M_0)\bmod\ell\), and weights beyond the cutoff are zero. Sign/parity data consist of \((-1)^{\sigma(z)}\) with \(\sigma\) integer-valued (theta indices, \(\nu\)-indices, negative choices in differences, odd-\(L\) parity substitution); it is kept as an integer sign even in characteristic two and contributes \((\ell-1)\sigma(z)/2\) to \(P(z)\). When \(\ell\) is an auxiliary odd prime, \((\ell-1)\sigma(z)/2\equiv0\pmod{\ell-1}\) iff \(\sigma(z)\) is even.

**Specialization changes the symmetry data.** At an auxiliary prime \(\ell\):
1. Gaussian \(G\) disappears from the exact finite sum (8.3);
2. the phase condition weakens from \(Q\circ\phi-Q\in\mathbb Z[z]\) to \(P\circ\phi-P\equiv0\pmod{\ell-1}\) on \(\mathbb Z^s\);
3. table rational weights are replaced by the residues \(((D_ic_j)\bmod M_0)\bmod\ell\), so distinct weights can collide;
4. affine intervals/offsets and the parity sign remain exact integral data.

This is why the toy computes both pre-specialization and auxiliary groups.

---

## 2. Formal automorphism group and orbit aggregation

### 2.1 Automorphism group of coloured quadratic interval systems

Let a system be \(\mathcal S=(s,G,Q,\sigma,\{(p_i,[a_i,b_i),J_i,L_i,s_i,\mathrm{attrs}_i)\}_{i\le d},\{(J_r^{\rm tab},m_r,a_{r,\cdot})\}_{r\le h})\); let \(A_G\succ0\) be the Gaussian matrix. A **coloured interval automorphism** is a triple \((\phi,\pi)\) with \(\phi(z)=Uz+t\), \(U\in\mathrm{GL}_s(\mathbb Z)\), \(t\in\mathbb Z^s\), and a slot permutation \(\pi\in S_d\), preserving:
* **Gaussian coefficients (analytic layer):** \(G(Uz+t)=G(z)\) for all \(z\), equivalently \(U^TA_GU=A_G\), \(2A_Gu=U^TA_Gt\) (solved for unique \(t\): linear equations \(2U^TA_Gt=\ell-U^T\ell\), \(\ell\) linear coeff of \(G\)) and constant term; we additionally require \(t\in\mathbb Z^s\).
* **Quadratic phase mod denominator:** \(Q(Uz+t)-Q(z)\in\mathbb Z[z]\), checked exactly by the finite-difference criterion at \(0,e_i,2e_i,e_i+e_j\); at auxiliary \(\ell\): \(P(Uz+t)-P(z)\equiv0\pmod{\ell-1}\) on the same nodes.
* **Affine intervals/offsets:** \(p_i(Uz+t)=p_{\pi(i)}(z)\), \(a_i=a_{\pi(i)}\), \(b_i=b_{\pi(i)}\), \(L_i=L_{\pi(i)}\), \(J_i=J_{\pi(i)}\), \(s_i=s_{\pi(i)}\), \(\mathrm{attrs}_i=\mathrm{attrs}_{\pi(i)}\) (direct orientation; a finite-interval reflection \(p\mapsto -p+s_0\) maps the indicator to itself on integers but reverses left/right endpoint order and scale signs, so it is an automorphism of the coloured scale datum only when the endpoint/colour data is also matched with the corresponding sign; no such coincidence occurred in the tested genuine/control systems).
* **Sign/parity:** \(\sigma(Uz+t)-\sigma(z)\in2\mathbb Z\) on \(\mathbb Z^s\) (equivalently trivial sign character; if a nontrivial character \(\chi\) is allowed, orbit sums must carry \(\chi\)-weighted multiplicities, see §2.2).
* **Shell weights:** the multiset \(\{(J_r^{\rm tab}\circ\phi,m_r,a_{r,\cdot})\}\) equals the original multiset; at auxiliary \(\ell\) compare aux residues \(((D_ra_{r,j}\bmod M_0)\bmod\ell)\).
* **Colour sets:** identical \((\sigma,e,\text{side},s)\) tuples per colour index across permuted slots (or an explicitly matched colour bijection).

The automorphisms form a group \(\mathrm{Aut}(\mathcal S)\) of pairs \((\phi,\pi)\). Its projection
\[
 H=\{\pi:\exists\phi,\ (\phi,\pi)\in\mathrm{Aut}(\mathcal S)\}\le S_d
\]
is the **slot permutation group**; the kernel acts trivially on scale assignments. Orbit reduction depends on \(H\), while \(\operatorname{Aut}(G)\) supplies lattice maps that may permute slots/table variables.

### 2.2 Orbit aggregation theorem, histograms, multiplicities and conditions

**Proposition (exact orbit aggregation).** Fix one scale assignment \(\mathbf c=(c_1,\dots,c_d)\), and let \(S_{\mathbf c}\) be its term with fixed auxiliary data or its analytic coloured quadratic datum. If \((\phi,\pi)\in\mathrm{Aut}(\mathcal S)\), then \(S_{\pi\cdot\mathbf c}=S_{\mathbf c}\) (after the lattice bijection \(z\mapsto Uz+t\) and the induced permutation of scale variables), provided the outer sign/phase character is preserved (which is part of \(\mathrm{Aut}\)). Consequently
\[
 \sum_{\mathbf c\in\prod_i\mathcal C_i}S_{\mathbf c}
 =\sum_{O\in H\backslash\prod_i\mathcal C_i}|O|\,S_{\mathbf c(O)},
 \qquad |O|=\frac{|H|}{|\operatorname{Stab}_H(\mathbf c_O)|}
 =\frac{m!}{\prod_{c}n_c!}\ \text{when }H=S_m\text{ on }m\text{ identical slots}.
\]
For a symmetric class of \(m\) identical intervals with \(q\) colours (\(q=J\) scales, or \(q=1+2J\) full §9.2 colours):
\[
 \#\text{orbit histograms}=\binom{q+m-1}{m}\quad(q=J:\ \binom{J+m-1}{m})\quad\text{vs}\quad q^m\ (J^m).
\]
**Proof.** For \(H=S_m\), an orbit is determined by the multiplicities \(n_c\ge0\), \(\sum_c n_c=m\); the number of nonnegative integer solutions is stars-and-bars \(\binom{q+m-1}{m}\); orbit size is the multinomial \(m!/\prod n_c!\); each term in the orbit equals the representative by the automorphism; absolute convergence/finite support justifies grouping. For general \(H\), Burnside's lemma gives
\[
 \#\text{orbits}=\frac1{|H|}\sum_{h\in H}\prod_{\text{cycles }C\text{ of }h}|\mathcal C_C|.
\]
**Weight/multiplicity and conditions.**
1. Evaluate one representative and multiply by \(|O|\) (or by \(\sum_{g\in O}\chi(g)\) if a character survives). If a phase shift is \(1/2\) or an odd permutation flips a sign, plain equality fails; a nontrivial character makes the orbit sum vanish when \(\sum_{g\in O}\chi(g)=0\), and otherwise requires character-weighted multiplicity.
2. All outer coefficients (endpoint sign \(\pm1\), table Fourier weights, auxiliary Fourier weights, interpolation weights) must be identical on the orbit; equality of quadratic forms alone is not enough.
3. Colour matching must preserve the scale index/endpoint type; a slot permutation that maps an offset \(a_i-\frac12\) to a different endpoint \(a_j+L_j-\frac12\) or different length/scale collection is not an automorphism. Grouping only copies with equal \((L,J,A_0,\text{table data},\text{outer sign})\).
4. For product classes \(\prod_\alpha S_{m_\alpha}\) the count multiplies: \(\prod_\alpha\binom{J_\alpha+m_\alpha-1}{m_\alpha}\); if \(H\) couples classes, use Burnside, not the product.
5. The kernel of \(\mathrm{Aut}\to H\) does not reduce assignment count; only the induced slot group \(H\) does. Counting identical slots by a hash is sufficient for the identity-lattice part, but lattice-coordinate symmetries require actual \(\operatorname{Aut}\) checks.

**Conditional exponent remark (not a claim).** If *all* \(d\) intervals in a genuine worst group were \(S_d\)-symmetric with \(J\sim X_n\) and \(d\sim\alpha\sqrt{n/\log_2n}\), then
\[
 \log_2\binom{J+d-1}{d}=d\log_2\frac{e(J+d-1)}{d}+O(\log d)=O(d\log\log n)=o(X_n),
\]
because \(\log_2J\sim\tfrac12\log_2n\) and \(\log_2d\sim\tfrac12\log_2n-O(\log\log n)\). That would eliminate the \(w=\tfrac12\) interval exponent, but it is conditional on a genuine \(S_d\) action; our genuine fixtures do not have it. For bounded orbit size \(B\), \(\#\text{orbits}\ge q^m/B\), so the log saving is at most \(\log_2B=O(1)\).

---

## 3. Genuine fixtures: exact coloured matrices and computed automorphism groups

All arithmetic is exact (`Fraction`, integer polynomials, rational LDL enumeration). `integral_isometries_of_G` enumerates *all* \(U\in\mathrm{GL}_s(\mathbb Z)\) with \(U^TA_GU=A_G\) by exact Fincke–Pohst/LDL column enumeration, not only signed permutations, wherever reported. For the 9-variable homogeneous chain fixture, full orthogonal enumeration is infeasible; the group is explicitly computed inside the natural chain-block ambient group \(\Gamma_{\rm block}=S_3\ltimes\{\pm1\}^3\) (order 48), and this restriction is stated.

| Fixture | Construction (from TeX) | \(s,d,h\) | Ambient searched | Pre-spec aut / induced \(H\) | Notes |
|---|---|---|---:|---|---|
| **G1** `G1_Ex62_shell` | Example 6.2: \(A=2,B=5,h=2,H=66\), \(J=R=\sum_{1}^4z_i^2\), table \(c_0=1,c_2=-15,c_{66}=1/3\) (cleared \(D=3\): \(3,-45,1\)); no intervals | \(4,0,1\) | all signed permutations (order 384), cross-checked full integral Aut | **384** / trivial | Exact identity on all 25 labels verified; top-level shell-level symmetry is the bounded signed-permutation group of \(4\) variables; no interval slots. |
| **G2** `G2_F1_theta` | C10 F1: \(s=3\), \(J_0=v^2+w^2\) cutoff 1 weights \((1,1)\), \(J_1=z^2\) cutoff 2 weights \((1,1,1)\); \(G=J_0+\frac23J_1\); \(Q=T_l/4\), parity \(\sigma=l\), \(l=v+2w+5z\), \(\ell=5\) | \(3,0,2\) | all signed permutations (48); full integral \(\operatorname{Aut}(G)=16\) | **1** / trivial | 16 Gaussian isometries broken by phase \(T_l\bmod4\), parity \(l\), and tables; auxiliary \(\ell=5,7,13\) still **1**. |
| **G3** `G3_F2_firstdiff` | C10 F2: variables \([u,w_L,z_L,v_{w0},w_{w0},v_{w1},w_{w1},z_w]\); \(v_L=1+2u-z_L\); \(J_0=v_L^2+w_L^2+v_{w0}^2+w_{w0}^2\) cutoff 2 \((1,0,1)\); \(J_1=v_{w1}^2+w_{w1}^2\) cutoff 1 \((1,1)\); \(J_2=z_L^2+z_w^2\) cutoff 0 \((1,)\); \(G=\frac23J_0+J_1+2J_2\); \(Q=T_l/4\), parity \(l=1+u+w_L+2z_L\); interval \(k=w-3l\ge0\) with \(k=-3-3u-3w_L-6z_L+v_{w0}+2w_{w0}+5v_{w1}+10w_{w1}+25z_w\) | \(8,1,3\) | **full integral** \(\operatorname{Aut}(G)\) (exact LDL enumeration: 9216 maps, 2.4 s) | \(\operatorname{Aut}(G)=\)**9216**, coloured aut **1** / trivial | 9216 Gaussian isometries; after phase mod 4, parity, three tables and the interval only identity survives (18.1 s exact check). |
| **G4** `G4_chain_genuine` | Example 3.3 chain \(A=(0,1,4,9)\), \(b=(1,3,5)\), equal blocks \(b=0,1,2\) of \((l_b,\nu_b,k_b)\), \(s=9\); \(E_b=T_{l_b}+T_{\nu_b+1}+\nu_bk_b\); denominator 16; \(P_{\rm num}=\sum_b E_b+c_h(b_bl_b+k_b)\) with column/Y-power factors \(c_h=5^h\bmod16=(1,5,9)\); \(Q=P_{\rm num}/16\); parity \(\sigma=\sum_b(l_b+\nu_b)\); \(G=\frac12\sum_b(l_b^2+\nu_b^2+k_b^2)\); slots \(40\nu_b-2k_b-1\in[0,10)\) | \(9,3,0\) | chain-block group \(\Gamma_{\rm block}\) order 48 | **1** / trivial | Slots all freshly identical forms/offsets, but distinct \(b_b\) and column powers \(5^h\) distinguish blocks; chain symmetry reduced to identity. |
| **G4-sym** `G4_chain_sym` | Same with all \(b_b=1\), all \(c_h=1\) (artificial symmetric control) | \(9,3,0\) | \(\Gamma_{\rm block}\) (48) | **6** / \(S_3\) | Verifies that the fixture *would* have \(S_3\) if data were identical; not genuine. |
| **G5** `G5_shell_aux` | Genuine \(h=1,A=2,B=5,H=2\) shell pair: \(T_1=(1,1,0)\), \(T_2=T_1+5(0,-1,1)=(1,-4,5)\); both exact identities on all 5 labels; blocks \((v_1,w_1),(v_2,w_2)\), \(G=\frac12(J_1+J_2)\), slots \(v_i+2w_i\in[0,3)\), table \(i\) on \(J_i\) with cutoff 2 and \(T_i\) | \(4,2,2\) | full signed permutations (384) for pre and aux | pre **1**/trivial; aux \(\ell=5\) **2**/\(S_2\); aux \(\ell=7\) **1**/trivial | Shows exact weight collision modulo \(\ell=5\) creates a new block-swap symmetry; \(\ell=7\) does not. |

### 3.1 Additional genuine shell/chain observations

* **Example 6.2 identity verified exactly.** Enumerating all \((v_1,w_1,v_2,w_2)\) with \(\|(v,w)\|^2\le66\) gives the TeX counts: zero label \((1,0,0)\), all other 24 labels \((0,1,48)\), and \(\sum_j c_ja_j(z)=1\) for all 25 labels. The integer null relation \(r=(0,2,-2,1,0,\dots)\) annihilates every row; hence \(T^{(2)}=T^{(1)}+\ell r\) (componentwise added to the rational weights) is another exact valid shell functional for any \(\ell\), with cleared entries \(D T^{(2)}_j=DT^{(1)}_j+\ell Dr_j\equiv DT^{(1)}_j\pmod\ell\) and same denominator \(D=3\): e.g. at \(\ell=5\), \(D T^{(2)}=(3,30,-75,15,0,\dots,1)\) vs \((3,0,-45,0,\dots,1)\); both sum to 3 on every label. Thus auxiliary specialization can merge distinct valid shell weights even for Example 6.2-sized data (though the particular Example 6.2 weights \((3,-45,1)\) themselves have differences \(2,46,48\) with gcd 2, so no odd prime \(\ge5\) merges their nonzero entries; at \(\ell=3\), residues are \((0,0,1)\) and 66 zero entries).
* **G4 chain breakers.** Keeping all blocks identical except one feature, each single-feature change reduces the induced slot group from \(S_3\) (order 6) to order 1: `Y_phase` (column powers \(1,5,9\bmod16\)), `branch_step` (\(b=(1,3,5)\) with equal column factor 1), `offset` (slot offset \(-1+2b\)), `column_G` (Gaussian coefficients scaled by \(5^b\)). This directly confirms the C11-14 obstruction: different powers of \(Y\), branch/chain parameters, offsets and column factors break permutation symmetry.
* **Gaussian-drop control.** `C_G_coeff` has distinct Gaussian coefficients \((1,5,25)\) on 3 slots with identical intervals/zero phase: pre-spec aut 1; at \(\ell=5\) (Gaussian dropped in (8.3), intervals/phase/tables symmetric) aut becomes \(S_3\) of order 6. So pre-specialization group computations cannot be reused blindly for the auxiliary sum; likewise the larger analytic \(G\)-isometry group (G1, G3) is not the right group after specialization.

---

## 4. Artificial symmetric positive controls and single-feature breakers

Controls are exact instances of the coloured-system format with \(m\) variables \(z_i\), identical slots \(p_i=z_i\), interval \([0,2)\), \(A_0=2\) (\(L=2,J=3,q_{\rm full}=7\)), \(G=\frac12\sum z_i^2\), \(Q=0\), parity 0, no tables unless stated. The full signed-permutation ambient group (order \(2^mm!\)) is filtered exactly; interval \([0,2)\) breaks coordinate sign flips because \(G\) has no linear term and the direct interval has no matching reflected affine form.

| Control | Change from symmetric control | Ambient | Aut order | Induced \(H\) | \(q=3,d=3\) orbits / reduction |
|---|---|---:|---:|---|---|
| `C_sym_m2` | none, \(m=2\) | 8 | **2** | \(S_2\) | — |
| `C_sym_m3` | none, \(m=3\) | 48 | **6** | \(S_3\) | 10/27, factor 2.700 |
| `C_sym_m4` | none, \(m=4\) | 384 | **24** | \(S_4\) | — (q=3: 15/81) |
| `Y_phase` | linear phase coeffs \((1,5,9)/16\) (different Y powers) | 48 | **1** | trivial | 27/27, factor 1.000 |
| `branch_linear_G` | distinct linear Gaussian terms \((1,2,4)\) (branch parameters) | 48 | **1** | trivial | 27/27, 1.000 |
| `branch_parity` | parity \(\sigma=z_0\) | 48 | **2** | \(S_2\) on slots \(1,2\) | 18/27, 1.500 |
| `offset_one` | slot 2 interval \([1,3)\) | 48 | **2** | \(S_2\) on \(0,1\) | 18/27, 1.500 |
| `offset_all` | intervals \([0,2),[1,3),[2,4)\) | 48 | **1** | trivial | 27/27, 1.000 |
| `sign_one` | outer sign of slot 2 is \(-1\) | 48 | **2** | \(S_2\) on \(0,1\) | 18/27, 1.500 |
| `column_attrs` | distinct column attrs \((1,5,25)\) | 48 | **1** | trivial | 27/27, 1.000 |
| `G_coeff` | Gaussian coefficients \((1,5,25)/2\) | 48 | **1** | trivial | 27/27, 1.000 |
| `shell_weight_one` | slot tables \(J_i=z_i^2,m=2\), weights \((1,1,1)\) except slot 2 \((1,2,1)\) | 48 | **2** | \(S_2\) on \(0,1\) | 18/27, 1.500 |
| `partial_sign_two_m4` | signs \((+,+,-,-)\) on 4 slots | 384 | **4** | \(S_2\times S_2\) | \(q=3,d=4\): 36/81, 2.250 |

The symmetric controls confirm the formula; every natural breaker cuts the group to identity or a partial subgroup with strictly smaller reduction factor. None of these controls is a genuine Zhang group.

---

## 5. Orbit enumeration, canonicalisation, multiplicity and representative evaluation

### 5.1 Exact histogram counts and enumeration

For full \(S_m\) on \(m\) identical slots with \(q=J\) colours, exact enumeration, Burnside and stars-and-bars all agree:

| \(J\) | \(m\) | \(J^m\) | \(\binom{J+m-1}{m}\) | reduction | enumerated | Burnside | \(\sum|O|\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 4 | 3 | 1.333 | 3 | 3 | 4 |
| 3 | 2 | 9 | 6 | 1.500 | 6 | 6 | 9 |
| 4 | 2 | 16 | 10 | 1.600 | 10 | 10 | 16 |
| 5 | 3 | 125 | 35 | 3.571 | 35 | 35 | 125 |
| 2 | 3 | 8 | 4 | 2.000 | 4 | 4 | 8 |
| 3 | 3 | 27 | 10 | 2.700 | 10 | 10 | 27 |
| 4 | 3 | 64 | 20 | 3.200 | 20 | 20 | 64 |
| 2 | 4 | 16 | 5 | 3.200 | 5 | 5 | 16 |
| 3 | 4 | 81 | 15 | 5.400 | 15 | 15 | 81 |
| 2 | 5 | 32 | 6 | 5.333 | 6 | 6 | 32 |
| 3 | 5 | 243 | 21 | 11.571 | 21 | 21 | 243 |
| 4 | 4 | 256 | 35 | 7.314 | 35 | 35 | 256 |

Full §9.2 colours \(q=1+2J\): \((J,m)=(2,3)\) gives \(q=5\), \(125\to35\) (3.57); \((2,4)\): \(625\to70\) (8.93); \((3,3)\): \(343\to84\) (4.08). Subgroup examples at \(q=3\): \(S_3\) on 3 slots 10/27; \(S_2+\mathrm{id}\) 18/27; \(S_2\times S_2\) on 4 slots 36/81; identity 27/27; \(S_4\) on 4 slots 15/81.

**Actual induced groups.** For chain slots \(L=10,A_0=2\Rightarrow J=\lceil\log_2 40\rceil=6\), using \(J=6\) scale colours: genuine `G4_chain` has \(H=1\), so \(6^3=216\) orbits (factor 1.000, no saving); artificial `G4_chain_sym` has \(H=S_3\), \(216\to\binom{8}{3}=56\) (factor 3.857). For G5 slots \(L=3,A_0=2\Rightarrow J=4\): pre-spec \(H=1\): \(4^2=16\) orbits; \(\ell=5\) \(H=S_2\): \(16\to\binom{5}{2}=10\) (factor 1.600); \(\ell=7\) \(H=1\): 16. G2/G3 have \(H=1\) (G3 one slot).

### 5.2 Canonicalisation/multiplicity/representative evaluation test

For \(m=3,q=3\) (\(27\) assignments) the script enumerates orbits by BFS, verifies canonical representative = lexicographic minimum (`[(0,0,0),(0,0,1),(0,0,2),(0,1,1),(0,1,2),(0,2,2),(1,1,1),(1,1,2),(1,2,2),(2,2,2)]`), verifies orbit size = multinomial multiplicity \(3!/\prod n_c!\) (sizes \([1,1,1,3,3,3,3,3,3,6]\)) and runs an exact finite-support surrogate evaluation at phase denominator 4 in \(\mathbb Q(i)\):
\[
 S_{\mathbf c}=\sum_{z\in\{0,1\}^3}\frac{e^{2\pi iQ(z)}}{(1+\|z\|^2)\prod_{i=1}^3(1+x_i(z)^2)}\in\mathbb Q(i),\qquad Q(z)=\tfrac14\sum z_i^2 .
\]
The amplitude is a rational surrogate for the analytic Gaussian kernel (same slot permutation equivariance); the phase is exact. Results: values are exactly equal within every orbit; full sum over all 27 assignments \(=-288/125+(142/25)i\), and the orbit-weighted representative sum \(\sum_O|O|S_{\mathbf c(O)}\) equals exactly the same element of \(\mathbb Q(i)\); measured evaluation of 27 assignments 0.0137 s vs 10 representatives 0.00372 s (ratio 3.68 in saved run).

---

## 6. Cost accounting

### 6.1 Measured toy costs (exact Python, this machine; timings in saved output)

| Stage | Measured | Operation count / note |
|---|---:|---|
| Preprocessing shell rows (Example 6.2 \(H=66\), h1) + slot colours | 0.0010 s | 25 labels × 67 shells; one-coordinate counts; exact identity checks. |
| Automorphism discovery `sym_m3` | 0.016 s | 48 signed-permutation candidates checked; full coloured polynomial/table/interval checks; result 6. |
| Automorphism discovery `sym_m4` | 0.256 s | 384 candidates; result 24. |
| F2 full integral \(\operatorname{Aut}(G)\) discovery + coloured filtering | 2.4 s + 18.1 s | exact LDL column enumeration finds 9216 \(U\); checking 9216 maps against \(Q,\sigma\), 3 tables and interval finds 1. |
| G5 aux specialization pre/\(\ell=5\)/\(\ell=7\) | 0.231 / 0.099 / 0.072 s | 384 signed candidates each; table residues \(D c\bmod M_0\bmod\ell\) and phase mod \(\ell-1\), Gaussian dropped. |
| Orbit enumeration \(m=4,q=4\) | 0.00070 s | 256 assignments → 35 orbits (BFS with \(S_4\)). |
| Canonicalisation + multiplicity \(m=4,q=4\) | 0.00005 s | 35 orbits; min representative and multinomial weight. |
| One exact surrogate representative evaluation (\(m=3\)) | 0.0010 s | \(2^3=8\) lattice points; 27 vs 10 reps ratio 3.68. |

### 6.2 General cost ledger to charge before claiming a Zhang saving

For a group with \(d\) slots and scale counts \(J_i\):
* **Preprocessing:** slot colour tuples and table hashes cost \(O(d+\sum_i m_i)\) rational operations per group; detecting merely identical slots (identity-lattice symmetry) costs \(O(d)\) hashing. Detecting non-identity lattice symmetries needs candidate lattice maps (signed/block permutations, or full Aut(\(G\)) enumeration, potentially expensive in \(s=O(\sqrt n)\)); per candidate exact checks cost \(O(s^2+d+\sum m_i)\) rational operations. In the toy, full F2 Aut(\(G\)) enumeration/checking is the dominant 18 s stage even at \(s=8\).
* **Orbit enumeration/canonicalisation/multiplicity:** with induced group \(H\) known, Burnside over \(H\) costs \(O(|H|\cdot d)\) (or closed-form \(\binom{q+m-1}{m}\) for an \(S_m\) class); enumerating orbits/canonical forms costs \(O(\#\text{orbits}\cdot d)\) and multinomial multiplicity is \(O(m)\) per orbit. If \(\#\text{orbits}\approx q^m\) (trivial \(H\)), this is pure overhead.
* **Representative evaluation:** one leaf term per orbit instead of \(q^m\) terms; total evaluation savings factor \(\approx q^m/\#\text{orbits}\). For bounded orbit size \(B\), this is at most \(B\) and \(\log_2\) saving at most \(\log_2B\); the representative still pays the full single-leaf Gaussian/frequency/table cost. In our genuine fixtures \(H=1\) gives factor 1, so no saving.
* **Auxiliary-prime specialization:** per auxiliary prime \(\ell\) and node, reducing all table entries and phase coefficients costs \(O(\sum_i m_i+s^2)\); the automorphism group can change with \(\ell\) (G5: \(1\to2\to1\); Gaussian-drop control \(1\to6\)). One cannot use a single pre-specialization group for all primes without checking; either recompute per prime or maintain the prime-coloured data, adding \(|H|\)-dependent preprocessing per prime (there are \(O(\operatorname{bitlength}(U_Z)/\log\ell)\) primes in the CRT list).
* **Comparison \(J^m\) vs orbit count:** for small symmetric classes, \(J^m/\binom{J+m-1}{m}\) is a constant-to-moderate factor (\(4^3/20=3.2\), \(8^4/330=12.4\), \(16^4/3876=16.9\)); for bounded orbits it is bounded, whereas hypothetical \(m=d\) symmetry would be super-constant (§2.2) but is not present in genuine fixtures.

**Stopping rule determination.** Every genuine worst-group fixture has \(H=\{1\}\) (G2, G3, G4) or only a bounded-size lattice/shell symmetry acting trivially on interval slots (G1 order 384, independent of \(n\); G5 gets only \(S_2\) at a special auxiliary prime collision). No genuine structured large \(S_m\) class was found. Therefore stop general leading claims for C11-14: the exact orbit/histogram algebra is valid, but for genuine Zhang equal-block chain groups the interval-scale permutation symmetry is trivial or bounded-size, so the reduction factor is \(1\) or \(O(1)\), not an asymptotic improvement. Assertions here are exact toy facts; no asymptotic claim is made, and artificial symmetric controls are not counted as genuine.

---

## 7. Reproduction

```
python c11_interval_symmetry_toy.py > c11_interval_symmetry_output.txt
```
The script is deterministic (only measured timings vary), runs in \(\approx 22.7\) s (< 2 min), uses only Python standard library, and prints `SUMMARY: assertions=74 failed=0`. All numbers quoted above are in `c11_interval_symmetry_output.txt`.
