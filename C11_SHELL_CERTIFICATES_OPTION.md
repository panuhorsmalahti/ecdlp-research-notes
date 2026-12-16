# C11-09 — Polynomial identity certificates for shell weights

**Date:** 16 Dec 2026  
**Track:** EC / audit-verification  
**Sources read:** `CODEX_NEXT_IDEAS_11.md` C11-09 (lines 800–871); Zhang official TeX `shells.tex`, `lifting.tex`, `arithmetic.tex`, `tate.tex`; `C10_BRANCH_SHELL_OPTION.md` + `c10_branch_shell_toy.py`; `C10_BRANCH_THETA_AUDIT.md`; `CODEX9_INTERVAL_PRUNING_OPTION.md` + `codex9_interval_pruning.py`; fixtures in `c10_branch_shell_output.txt`.  
**Deliverables:** this note, `c11_shell_certificates_toy.py`, `c11_shell_certificates_output.txt` (deterministic seeded stdlib run: **272/272 assertions passed, 0 failed, 12.71 s**, well under 2 min). No existing file was modified.  
**Evidence labels:** **PROOF** = algebra over commutative rings / finite-field Schwartz–Zippel; **TOY** = exact finite computation on the small fixtures; **ACCOUNTING** = operation/memory counts and dense-object estimates. No `O(n^(1/3))`, practical-ECDLP, or leading-constant claim is made.

---

## 0. Bottom line

### 0.1 Certificate algebra (PROOF)

Let \(V_b(X)=\sum_{j=0}^{H_h}a_j^{(1)}(b)X^j\) be the one-coordinate shell polynomials, truncated at the level cutoff \(H_h=\lfloor h(4B)^2/12\rfloor=\lfloor 4hB^2/3\rfloor\), and let
\[
  \mathcal L_c(F)=\sum_{j=0}^{H_h}c_j[X^j]F .
\]
The required shell identity is
\[
  \mathcal L_c\!\left(\prod_{i=1}^h V_{b_i}\right)=1
  \qquad\text{for every ordered }(b_1,\dots,b_h)\in(\mathbb Z/B)^h.
\tag{R_h}
\]

1. **Single-family polarization.** Put \(T=\sum_{b\in\mathbb Z/B}t_bV_b\). Over any commutative ring,
   \[
     \mathcal L_c(T^h)-\Bigl(\sum_b t_b\Bigr)^h
     =\sum_{m:\,\sum_bm_b=h}
        \frac{h!}{\prod_b m_b!}\Bigl(\mathcal L_c\!\Bigl(\prod_bV_b^{m_b}\Bigr)-1\Bigr)t^m .
     \tag{P}
   \]
   Hence (R_h) \(\Rightarrow\) \(\mathcal L_c(T^h)=(\sum_bt_b)^h\) in **every** commutative ring and characteristic. Conversely, if every multinomial coefficient \(h!/\prod_bm_b!\) is a unit/non-zero-divisor (characteristic \(0\), \(\mathbb Z\), or \(\mathbb F_p\) with \(p>h\)), coefficient comparison gives \(\mathcal L_c(\prod_bV_b^{m_b})=1\) for all multiplicity vectors, hence (R_h). For \(p\le h\), only multisets whose multinomial coefficient is nonzero mod \(p\) are tested; by Lucas/Kummer this is exactly the **carry-free** multisets in base \(p\). Coefficients with \(p\mid h!/\prod m_b!\) are invisible in the formal polynomial, in every extension of \(\mathbb F_p\), and under every random \(t_b\)-assignment. Thus for \(p\le h\) the single-family identity is necessary but not sufficient (partial only by the carry-free constraints).

2. **Block polarization (all characteristics).** Introduce \(h\) independent variable families \(t_{r,b}\) (\(r=1,\dots,h\), \(b\in\mathbb Z/B\)) and put \(S_r=\sum_b t_{r,b}V_b\). The polynomial
   \[
     D(t)=\mathcal L_c\!\left(\prod_{r=1}^h S_r\right)
           -\prod_{r=1}^h\Bigl(\sum_b t_{r,b}\Bigr)
     \tag{B}
   \]
   has coefficient of \(\prod_{r=1}^h t_{r,b_r}\) exactly
   \(\mathcal L_c(V_{b_1}\cdots V_{b_h})-1\), with **no factorial or denominator**. Hence
   \[
     D\equiv0\quad\Longleftrightarrow\quad (R_h)
   \]
   holds over **every commutative ring**, including \(\mathbb F_p\) for \(p\le h\). \(D\) is multilinear of total degree \(\le h\) in \(hB\) variables.

3. **One-sided randomized verification (PROOF).** If a candidate satisfies (R_h), then \(D\equiv0\) and every trial accepts. If it fails and the reduced polynomial \(D\) is nonzero over a field \(K\), independent uniform sampling of its \(hB\) arguments from \(S\subseteq K\) accepts with probability at most \(h/|S|\) per trial (Schwartz–Zippel; individual degree \(1\), total degree \(h\)), hence at most \((h/|S|)^T\) after \(T\) independent trials. Over \(\mathbb Q\), sampling \(t_{r,b}\in\{1,\dots,s\}\subset\mathbb Z\) and evaluating exactly over \(\mathbb Q\) gives the same bound \(h/s\) per trial with no modular caveat. A practical modular implementation uses a prime \(P\) avoiding denominators; for rational candidates one either takes \(P\) above the cleared coefficient bound, random primes with a prime-divisor bound, or checks the reduced discrepancy is nonzero mod \(P\) (done explicitly for every bad toy candidate; valid fixtures are also checked exactly over \(\mathbb Z\)).

### 0.2 Exact toy results (TOY)

* **All 8 fixture weight vectors verify exactly** on every ordered tuple (using exact orbit-row products and exact tuple multiplicities): B=5, \(h=1,2,3\) at paper cutoffs \(H=33,66,100\) (both published \(c=(1,-15,1/3)\) and alternative \(c=(1,0,1)\) at \(h=2\)); B=17, \(h=1,2,3\) at paper cutoffs \(H=385,770,1156\); plus B=17, \(h=3\) at minimal cutoff \(H=31\) with common denominator \(48\). Exact tuple counts pass: \(5/5,25/25,125/125,17/17,289/289,4913/4913,4913/4913\).
* **Compressed product-span verification** (Lemma 6.1 pairs over \(\mathbb F_P\), \(P=1\,000\,000\,007\)) reconstructs bases of dimensions \(2,3,4,5,15,34,32\) from \(5,15,25,17,85,340,340\) candidate multiplications and accepts every valid fixture.
* **24 single-coefficient perturbations** (sign flips, \(+1\) shifts, zero-coefficient insertions across all 8 fixtures): exact enumeration detects all (failure counts from 4/5 down to 12/4913 or 4913/4913), product-span rejects all, and randomized single-family and block tests over \(\mathbb F_P\) each detect **1230/1230** trials; valid weights have **0/410** false rejections per method.
* **Malicious B=5,h=2 weights** with different support or partial matches are caught: e.g. \(c=(0,1,0)\) and \(c=(-1,0,1)\) match 24/25 tuples (fail only the zero tuple) yet fail product-span and are detected 80/80 by both random tests; valid weights with supports \(\{0,2,66\}\) and \(\{0,2\}\) both pass.
* **Small characteristic.** For \(h=2,p=2\) a bad weight passes all naive single-family tests identically (0/400 detections in \(\mathbb F_{2^8}\)) while failing off-diagonal tuples (17/25 matched) and being detected by the block test in 398/400 trials. Similarly \(h=3,p=2\) (bad matches 4145/4913 tuples; naive 0/400, block 396/400) and \(h=3,p=3\) (bad matches 65/125; naive 0/400, block 390/400). For \(p>h\), naive single-family works: \(h=2,p=3\) over \(\mathbb F_{3^4}\) gives 488/500 and block 495/500 (valid 0/500); \(h=3,p=5\) over \(\mathbb F_{5^3}\) gives 495/500 and block 496/500 (valid 0/500). An extension-field test of the B=17,h=2,H=770 fixture over \(\mathbb F_{7^2}\) gives valid 0/300, bad single 295/300, block 293/300.

### 0.3 Cost and stopping verdict (ACCOUNTING)

The randomized block certificate replaces exponential-in-\(h\) \(B^h\)-tuple enumeration and dense HNF by \(O(h)\) sparse one-coordinate combinations and \(h-1\) truncated polynomial multiplications of length \(H_h+1\), so it is a genuine improvement over direct enumeration/HNF **as polynomial algebra**. It does **not** eliminate \(H_h\)-sized dense objects: at \(B=65537\) (\(A=256\)), \(H_1=5{,}726{,}797{,}825\), so one polynomial buffer is \(5.73\times10^9\) coefficients — 22.91 GB at 32 bits or **45.81 GB at 64 bits**; three buffers are **137.44 GB**, the lattice scan has \(\approx1.80\times10^{10}\) points, and a dense one-coordinate table has \(3.75\times10^{14}\) entries. For \(h=2,3\) one 64-bit buffer is 91.63 GB and 137.44 GB. Randomized single-family tests (valid only for \(p>h\)) need about 3 length-\(H_h\) buffers; block tests need the same (streaming) or \(h\) buffers if all families are kept. A candidate with max support index \(J_c<H_h\) only needs buffers/cutoff \(J_c+1\) (toy B=17,h=3 drops from \(H=1156\) to \(H=31\)), but C9-3's \(H_{\min}/B^2\) trend is roughly constant (\(0.023\)–\(0.11\) for A=4..16), so no uniform small \(J_c\) is proved.

**Verdict:** the algebra, exact tests, one-sided randomized verification theorem, and asymptotic \(B^h\)-avoidance are valid. **Stop the practical-scalability claim at \(B=65537\):** the certificate still requires unavailable dense \(H_h\)-length polynomial buffers/convolutions, i.e. the same class of dense \(H\)-objects that blocks the baseline at that point. No claim of practical verification at secp256k1 parameters, `O(n^(1/3))`, or ECDLP improvement is made.

---

## 1. Source definitions and exact certificate statement

From `shells.tex` (Lemma 6.1 and proof):

* \(A\ge2\) even, \(B=A^2+1\), \(N_0=4B\), \(V_b\) one-coordinate polynomial
  \[
    a_j^{(1)}(b)=\#\{(v,w)\in\mathbb Z^2:v+Aw\equiv b\bmod B,\ v^2+w^2=j\},\qquad
    V_b(X)=\sum_j a_j^{(1)}(b)X^j,
  \]
  and for a residue tuple \(z=(z_1,\dots,z_h)\),
  \[
    R_z(X)=\prod_{i=1}^h V_{z_i}(X)\pmod{X^{H_h+1}},\qquad
    H_h=\left\lfloor\frac{hN_0^2}{12}\right\rfloor
        =\left\lfloor\frac{4hB^2}{3}\right\rfloor .
  \]
  The coefficient \([X^j]R_z=a_j(z)=\#\{(v,w)\in\mathbb Z^{2h}:v+Aw\equiv z\bmod B,\ \|v\|^2+\|w\|^2=j\}\).
* Rotation \((v,w)\mapsto(-w,v)\) gives \(P_{Ar}=P_r\), so rows depend only on the multiset of rotation orbits. The shell extraction proof also constructs the weights by the **product-span** algorithm: start with pairs \((V,c)=(1,1)\), send through the \(B\) maps \((V,c)\mapsto(VV_b,c)\) for \(h\) stages, retain a maximal independent sublist in \(\mathbb Q[X]/(X^{H_h+1})\oplus\mathbb Q\), and solve for the functional; there are at most \(H_h+2\) retained pairs. Its coefficients have polynomial bit length (minor/determinant bound).
* `lifting.tex` clears denominators: \(D_{\rm w}=p^eD'\), \(p\nmid D'\), \(M_0=p^{e+1}\); the cleared weights replace \(c_j\) by integers \(D_{\rm w}c_j\). The certificate applies to the shell identity before this lifting; verifying a rational candidate \(c\) means checking (R_h), or equivalently the cleared identity \(\sum_j C_j a_j(z)=D\) for \(C_j=Dc_j\). Our toy code stores all candidates in cleared integer form \((C,D)\) and checks both exact integer equality and reductions modulo a prime.
* `arithmetic.tex` uses the cleared weight tables \(a_{i,j}=((D_ic_{i,j})\bmod M_0)\bmod\ell\) and table lengths \(m_i+1\le B^2n^{O(1)}\); `tate.tex` supplies the theta/quotient context but the shell certificate concerns only Lemma 6.1's linear identity.

The certificate itself is independent of how a candidate \(c\) was generated (HNF, theta normalization, heuristic search). It verifies only (R_h); it does not verify other lifting/unit/interpolation hypotheses.

---

## 2. Polarization formalization and small-characteristic failure modes

### 2.1 Single-family identity and exact coefficient comparison

Work in \(R[t_b:b\in\mathbb Z/B][X]/(X^{H_h+1})\) for a commutative ring \(R\). Put \(T=\sum_b t_bV_b\). Expanding,
\[
  T^h=\sum_{b_1,\dots,b_h}t_{b_1}\cdots t_{b_h}V_{b_1}\cdots V_{b_h}.
\]
For a multiplicity vector \(m=(m_b)\), \(\sum_bm_b=h\), the monomial \(t^m\) occurs \(\frac{h!}{\prod_bm_b!}\) times, each time with the same product \(\prod_bV_b^{m_b}\) (commutativity of \(R[X]\)). The right side is \((\sum_bt_b)^h=\sum_{|m|=h}\frac{h!}{\prod m_b!}t^m\). Applying the \(R\)-linear functional \(\mathcal L_c\) coefficientwise gives (P).

* **(R_h) \(\Rightarrow\) (P) over every \(R\).** Obvious from the expansion; no division.
* **Converse over \(R=\mathbb Z\) (or a torsion-free ring), \(\mathbb Q\), or \(\mathbb F_p\) with \(p>h\):** every multinomial \(M_m=h!/\prod m_b!\) is nonzero (over \(\mathbb Z\)) or invertible (over \(\mathbb Q,\mathbb F_p\) with \(p>h\), since \(p\nmid h!\)). Comparing the coefficient of \(t^m\) yields \(\mathcal L_c(\prod_bV_b^{m_b})=1\) for all \(m\). Conversely, for any ordered tuple with multiplicity vector \(m\), \(\prod_iV_{b_i}=\prod_bV_b^{m_b}\); and ordered-tuple identity is equivalent to all multiplicity-vector identities. Thus (P) and (R_h) are equivalent in this regime. Over \(\mathbb Q\) a polynomial identity is also equivalent to equality on all evaluations in an infinite field; over \(\mathbb F_p\) with \(p>h\) it is equivalent to equality as a function on \(\mathbb F_p^B\) because total degree \(h<p\) and each variable degree \(\le h<p\) (reduced polynomial functions are unique).
* **In characteristic \(p\le h\):** coefficient comparison gives only
  \[
    M_m\bmod p\cdot\bigl(\mathcal L_c(\prod_bV_b^{m_b})-1\bigr)=0.
  \]
  If \(p\mid M_m\), the coefficient of \(t^m\) vanishes on both sides for *every* candidate \(c\), regardless of the value of \(\mathcal L_c(\prod_bV_b^{m_b})\). This is a zero polynomial coefficient, not merely a bad evaluation point, so passing all assignments in any field/extension of characteristic \(p\) cannot detect a failure supported on such \(m\). By Kummer/Lucas,
  \[
    v_p(M_m)=\frac{\sum_b s_p(m_b)-s_p(h)}{p-1},
  \]
  so \(p\nmid M_m\) exactly when adding the \(m_b\) in base \(p\) has no carry. Surviving tuples can still be tested; the failure is partial loss, not universal vacuity. Examples verified by exact multinomial calculation in the script (5 label symbols):

  | \(h\) | \(p\) | total multisets | \(p\nmid M_m\) survivors | lost |
  |---:|---:|---:|---:|---:|
  | 2 | 2 | 15 | 5 (diagonal only) | 10 |
  | 2 | 3,5,7 | 15 | 15 | 0 |
  | 3 | 2 | 35 | 25 (patterns (3),(2,1)) | 10 (all-distinct) |
  | 3 | 3 | 35 | 5 (diagonal only) | 30 |
  | 3 | 5,7 | 35 | 35 | 0 |
  | 4 | 2 | 70 | 5 (diagonal only) | 65 |
  | 4 | 3 | 70 | 25 (patterns (4),(3,1)) | 45 |
  | 4 | 5,7 | 70 | 70 | 0 |

  The script also verifies the Lucas no-carry criterion agrees with \(M_m\bmod p\ne0\) in every listed case.

### 2.2 Independent variable families (block polarization)

Take independent indeterminates \(t_{r,b}\) for \(r=1,\dots,h\) and \(b\in\mathbb Z/B\), and \(S_r=\sum_bt_{r,b}V_b\). In
\[
  \prod_{r=1}^h S_r
  =\sum_{b_1,\dots,b_h}t_{1,b_1}\cdots t_{h,b_h}V_{b_1}\cdots V_{b_h},
\]
each ordered tuple occurs exactly once with monomial \(\prod_rt_{r,b_r}\). The right side
\(\prod_{r=1}^h(\sum_bt_{r,b})=\sum_{b_1,\dots,b_h}\prod_rt_{r,b_r}\). Therefore the coefficient of \(\prod_rt_{r,b_r}\) in \(D(t)\) is exactly \(\mathcal L_c(V_{b_1}\cdots V_{b_h})-1\), so \(D\equiv0\Leftrightarrow\) (R_h) in **any** commutative ring, including all \(\mathbb F_p\) and \(\mathbb Z/M\mathbb Z\). This is multilinear polarization without symmetrization/factorials; it is the same as using \(h\) tagged copies of each label variable to distinguish the \(h\) product slots. For \(h=1\) it is just the \(B\) equations \(\mathcal L_c(V_b)=1\).

Relation to single-family: substituting \(t_{r,b}=t_b\) for all \(r\) collapses \(D\) to the single-family difference with multinomial coefficients; when \(p\mid M_m\) this specialization erases the corresponding coefficient. Keeping the \(h\) families separate preserves all ordered tuples in every characteristic.

### 2.3 Other polarizations: what is partial and why block variables are used

* **Exterior/Grassmann variables:** \(\prod_r(\sum_b e_bV_b)\) keeps only wedges of distinct labels, kills repeated \(b\), and in characteristic 2 alternating/wedge signs and symmetry are conflict-prone. It cannot encode tuples such as \((b,b,\dots)\) or repeated orbit classes, so it is not equivalent to (R_h) unless combined with separate repeated-index components.
* **Divided-power algebra:** \(\Gamma^h(M)\) has a basis \(\gamma_m\) indexed by multiplicity vectors and product \(\gamma_m\gamma_n=\binom{m+n}{m}\gamma_{m+n}\). It avoids the naive \(h!\) polarization identity but still introduces multinomial/binomial coefficients in comparison; in characteristic \(p\le h\) carry-divisible coefficients remain invisible unless the full divided-power components are retained separately. It gives no advantage over the tagged-variable construction here.
* **Extra auxiliary variable \(s\):** homogenizing \(\mathcal L_c((\sum_bt_bV_b+s)^h)\) and extracting \(s\)-coefficients is equivalent to evaluating binomial/multinomial combinations and still needs division by factorials for mixed terms; using \(h\) independent families is the explicit denominator-free replacement.

### 2.4 Randomized verification theorem (retained)

Let \(K\) be a field, \(V_b\in K[X]/(X^{H+1})\), candidate \(c\in K^{H+1}\), and suppose the reduced discrepancy polynomial \(D\) of (B) is nonzero. For \(T\) independent trials selecting each \(t_{r,b}\) uniformly from a finite set \(S\subseteq K\),
\[
  \Pr[\text{all }T\text{ accept}]\le \left(\frac{h}{|S|}\right)^T,
  \qquad
  \Pr[\text{reject valid candidate}]=0.
\tag{V}
\]
In particular, for error \(\varepsilon\) use \(|S|\ge h\varepsilon^{-1/T}\) (or \(|S|\ge h/\varepsilon\) for one trial). Over \(\mathbb F_q\), one trial has error \(\le h/q\); in characteristic \(p\le h\), taking an extension \(K=\mathbb F_{p^k}\) with \(q=p^k\) restores the bound at arithmetic factor \(k\), or one repeats over a smaller field with \(T\propto\log(1/\varepsilon)/\log(q/h)\). The same one-sided bound holds for the single-family difference in characteristic \(0\) or \(p>h\); for \(p\le h\) a bad candidate in the invisible multinomial kernel has \(D\equiv0\) identically and bound becomes \(1\) (false acceptance certain). Individual degree \(\le1\) in the block variables means a nonzero reduced polynomial is never the zero function on any field (for any \(q\ge2\)).

For rational \(c\): evaluate over \(\mathbb Q\) by sampling \(t_{r,b}\in\{1,\dots,s\}\) (exact rational arithmetic, error \(\le h/s\) per trial), or reduce modulo a prime \(P\nmid \operatorname{den}(c)\). A bad rational candidate can reduce to zero mod \(P\) only if \(P\) divides all nonzero integer coefficients of the cleared discrepancy; taking \(P\) above their absolute-value bound (polynomial bit length by Lemma 6.1) makes the reduction deterministic-valid, otherwise use several/random primes and charge the divisor probability. In the toy, \(P=1\,000\,000\,007\) is used for all prime-field tests; every bad perturbed candidate is explicitly checked to have at least one exact tuple discrepancy nonzero mod \(P\), while valids are separately verified exactly over \(\mathbb Z\).

---

## 3. Exact fixtures and verification results (TOY)

### 3.1 Systems, compressed rows, product-span bases, fixture weights

All systems use exact one-coordinate shell enumeration by \((v,w)\) box scan, exact orbit-row products (Kronecker-packed exact integer convolution), and exact column HNF for fixture weights except the stated explicit Example 6.2 vectors. `orbit_rows` is the number of distinct orbit-multiset rows \(\binom{m+h-1}{h}\), which equals the exact number of distinct equations (verified row sets are invariant; tuple multiplicity sum checked to equal \(B^h\)).

| System | \(B\) | \(h\) | \(H_h\) | \(N=H+1\) | orbit types \(m\) | orbit rows | \(B^h\) tuples | one-coord scan pts / nnz entries | product-span rank (basis dim) | nontrivial poly mults |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| B5_h1_H33 | 5 | 1 | 33 | 34 | 2 | 2 | 5 | 121 / 69 | 2 | 0 |
| B5_h2_H66 | 5 | 2 | 66 | 67 | 2 | 3 | 25 | 289 / 129 | 3 | 10 |
| B5_h3_H100 | 5 | 3 | 100 | 101 | 2 | 4 | 125 | 441 / 185 | 4 | 25 |
| B17_h1_H385 | 17 | 1 | 385 | 386 | 5 | 5 | 17 | 1521 / 1069 | 5 | 0 |
| B17_h2_H770 | 17 | 2 | 770 | 771 | 5 | 15 | 289 | 3025 / 2095 | 15 | 85 |
| B17_h3_H1156 | 17 | 3 | 1156 | 1157 | 5 | 35 | 4913 | 4761 / 3120 | 34 | 340 |
| B17_h3_H31 | 17 | 3 | 31 | 32 | 5 | 35 | 4913 | 121 / 94 | 32 | 340 |

Product-span stage counts `(stage, old basis, candidates, new basis)` are:
- B5_h1: `(1,1,5,2)`;
- B5_h2: `(1,1,5,2),(2,2,10,3)`;
- B5_h3: `(1,1,5,2),(2,2,10,3),(3,3,15,4)`;
- B17_h1: `(1,1,17,5)`;
- B17_h2: `(1,1,17,5),(2,5,85,15)`;
- B17_h3 H1156: `(1,1,17,5),(2,5,85,15),(3,15,255,34)`;
- B17_h3 H31: `(1,1,17,5),(2,5,85,15),(3,15,255,32)`.

| Fixture weight vector | support/N | common den \(D\) | cleared max numerator bits | reduced max numerator bits | HNF time |
|---|---:|---:|---:|---:|---:|
| B5 h1 H33 HNF | 2/34 | 1 | 1 | 1 | 0.0002 s |
| B5 h2 H66 published \((1,-15,1/3)\) on \(\{0,2,66\}\) | 3/67 | 3 | — | — | explicit |
| B5 h2 H66 alternative \(c_0=c_2=1\) on \(\{0,2\}\) | 2/67 | 1 | — | — | explicit |
| B5 h3 H100 HNF | 7/101 | 1 | 7 | 7 | 0.002 s |
| B17 h1 H385 HNF | 2/386 | 1 | 1 | 1 | 0.006 s |
| B17 h2 H770 HNF | 7/771 | 1 | 6 | 6 | 0.288 s |
| B17 h3 H1156 HNF integer witness | 45/1157 | 1 | 2690 | 2690 | 2.36 s |
| B17 h3 H31 HNF minimal (C9-3 cross-check) | 31/32 | 48 | 1172 (11 bits) | 943 (10 bits) | 0.012 s |

Remarks:
* B=5,h=2 explicitly demonstrates **different valid supports**: the published rational vector supported on \(\{0,2,66\}\) and the integral vector supported on \(\{0,2\}\) both satisfy all 25 tuples; the shell system has non-unique weights (cutoff/column choice dependent).
* B=17,h=3,H=1156 reproduces C10-6's orbit integer witness support \(45/1157\) and 2690-bit coefficient magnitude, and B=17,h=3,H=31 reproduces C9-3's support \(31/32\), common denominator \(48=2^4\cdot3\) (C10's printed "10 numerator bits" is the reduced-fraction numerator convention, max reduced numerator 943; clearing to common denominator 48 gives max numerator 1172, bit length 11).
* Every fixture passes exact enumeration of all ordered tuples (state counts above), exact orbit-row check, product-span check, and randomized valid tests (0 detections; prime-field trial counts 60 or 25 per method depending on H).

### 3.2 Perturbation detection (single coefficient, sign, zero-support)

For each of the 8 valid fixtures, the script generates three bad candidates: sign flip of one nonzero coefficient, \(+1\) on one nonzero coefficient, and \(+1\) at a zero coefficient chosen to be nonzero on rows. For each it reports exact matched tuples, exact failed rows, product-span rejection, and random detections over \(\mathbb F_P\). Summary (full per-candidate table in `c11_shell_certificates_output.txt`):

* **24/24 bad candidates detected.** Exact tuple failure counts include \(4/5\) (B5 h1), \(24/25\) or \(25/25\) (B5 h2), \(12/125\) and \(125/125\) (B5 h3), \(16/17\) (B17 h1), \(288/289\) and \(289/289\) (B17 h2), \(12/4913\) and \(4913/4913\) (B17 h3 H1156), \(12/4913\) and \(4712/4913\) (B17 h3 H31). Note a sign flip can fail only 12 of 4913 tuples (one of 35 orbit rows) and still be rejected.
* **Product-span:** 24/24 rejected (basis-pair mismatch).
* **Randomized prime-field tests:** single-family **1230/1230** trials detected; block **1230/1230** trials detected. (Per-candidate trial counts \(T=60\) for H<700 and \(25\) for H=700,1156.) Valid fixtures had **0/410** detections for both methods.
* **Random tests are polynomial identity tests, not tuple sampling:** a candidate failing one tuple still has nonzero discrepancy polynomial and is detected with probability \(\ge1-h/P\approx1\), independent of the failing-tuple fraction. This is visible in the malicious table below (\(c=(0,1,0)\) matches 24/25 tuples yet random detection is 80/80).

### 3.3 Malicious weights at B=5,h=2,H=66 (partial match, supports, sign errors)

| Candidate | support | matched tuples /25 | matched rows /3 | product-span ok | random single/block (80 trials each) |
|---|---:|---:|---:|---|---|
| published valid \(\{0:1,2:-15,66:1/3\}\) | 3 | 25 | 3 | True | 0/80, 0/80 |
| alternative valid \(\{0:1,2:1\}\) | 2 | 25 | 3 | True | 0/80, 0/80 |
| nonzero-label only \(\{2:1\}\) | 1 | 24 | 2 | False | 80/80, 80/80 |
| sign flip \(c_0\) of alt \(\{-1,0,1\}\) | 2 | 24 | 2 | False | 80/80, 80/80 |
| sign flip \(c_2\) of alt \(\{0:1,2:-1\}\) | 2 | 1 | 1 | False | 80/80, 80/80 |
| published truncated \(\{0:1,2:-15\}\) | 2 | 1 | 1 | False | 80/80, 80/80 |
| extra odd shell \(\{0:1,1:1\}\) | 2 | 9 | 2 | False | 80/80, 80/80 |
| unit shift \(c_2=2\) \(\{0:1,2:2\}\) | 2 | 1 | 1 | False | 80/80, 80/80 |

The valid row shows two distinct supports both accepted; bad rows show partial matching (up to 24/25 tuples, or 9/25 when a shell contributes on mixed zero/nonzero labels) does not pass exact, compressed, or random checks.

---

## 4. Small-characteristic controls (TOY)

All extension fields were built in the script from explicitly found irreducible polynomials: \(\mathbb F_{2^8}\) (q=256), \(\mathbb F_{3^4}\) (q=81), \(\mathbb F_{5^3}\) (q=125), \(\mathbb F_{7^2}\) (q=49). "Tested" keys are orbit multisets whose multinomial coefficient is nonzero mod \(p\) (Lucas carry-free). Bad candidates are exact \(\mathbb F_p\)-solutions satisfying all naive-tested constraints=1 while failing at least one untested row (found by exact linear solve, not by random search).

| Control | bad support / N | tested keys / total | untested failure | exact matched tuples | naive single detected | block detected | SZ lower bound per trial |
|---|---:|---:|---|---:|---:|---:|---:|
| h=2,p=2, B=5,H=66 (valid control) | 2/67 | 2/3 | none | 25/25 | 0/400 | 0/400 | — |
| h=2,p=2, B=5,H=66 | 3/67 | 2/3 (diagonals pass) | off-diag value 0 | 17/25 | **0/400** | **398/400** | 1-2/256=0.9922 |
| h=3,p=2, B=17,H=31 | 5/32 | 25/35 all pass | 2/10 untested rows | 4145/4913 | **0/400** | **396/400** | 1-3/256=0.9883 |
| h=3,p=3, B=5,H=100 | 2/101 | 2/4 (diagonals pass [1,1]) | values [0,2] | 65/125 | **0/400** | **390/400** | 1-3/81=0.9630 |
| h=2,p=3>2, B=5,H=66, valid | 2/67 | all | — | 25/25 | 0/500 | 0/500 | — |
| h=2,p=3>2, B=5,H=66, bad | 2/67 | all | — | 1/25 | **488/500** | **495/500** | 1-2/81=0.9753 |
| h=3,p=5>3, B=5,H=100, valid | 7/101 | all | — | 125/125 | 0/500 | 0/500 | — |
| h=3,p=5>3, B=5,H=100, bad | 8/101 | all | — | — (fails rows) | **495/500** | **496/500** | 1-3/125=0.9760 |
| B=17 h=2 H=770 p=7 valid, \(\mathbb F_{7^2}\) | 7/771 | all (p>h) | — | 289/289 mod 7 | 0/300 | 0/300 | — |
| B=17 h=2 H=770 p=7 bad, \(\mathbb F_{7^2}\) | 7/771 | all | — | fails mod 7 | **295/300** | **293/300** | 1-2/49=0.9592 |

Interpretation:
* **Negative controls (\(p\le h\)).** The naive single-family polynomial difference is identically zero in characteristic \(p\) for these bad candidates, so detection is exactly 0 even in a large extension field and even though exact required tuples fail (for B=17,h=3,p=2, the bad candidate matches 4145 of 4913 ordered tuples and passes all 25 carry-free orbit rows; the 768 failed tuples are the all-distinct orbit triples). The block test retains all ordered tuples and matches the Schwartz–Zippel lower bound empirically.
* **Positive controls (\(p>h\)).** Naive single-family polarization works: valid vectors pass all trials; bad vectors are detected at rates consistent with \(1-h/q\) over extension fields. This confirms the exact equivalence regime and the one-sided theorem.

---

## 5. Cost accounting, comparison, and stopping rules

Let \(H=H_h+1=\lfloor4hB^2/3\rfloor+1\) and \(M(H)\) denote one truncated polynomial multiplication over the coefficient field (\(\Theta(H^2)\) naive, \(\Theta(H\log H)\) with FFT/NTT). Let \(\mathrm{nnz}\) be the total number of nonzero one-coordinate entries across all \(V_b\): since every lattice point \((v,w)\) contributes to one residue/shell, \(\mathrm{nnz}\le\#\{(v,w):v^2+w^2\le H_h\}=O(H_h)=O(hB^2)\). A dense materialization stores \(B(H_h+1)=O(hB^3)\) entries.

### 5.1 Per-operation accounting

| Method | Work | Memory / peak buffers | Soundness |
|---|---|---|---|
| Build one-coordinate tables | \(O(H_h)\) lattice points (box scan in toy; circle scan same order) | sparse \(\mathrm{nnz}=O(H_h)\) entries; dense \(B(H_h+1)\) | exact integer counts |
| Candidate \(c\) | \(O(H_h)\) vector (or \(s_c\) support) | \(H_h+1\) coefficients plus bit sizes from shell/clearing; unavoidable baseline object | — |
| Exact enumeration all tuples | \(B^h\) tuple lookups + \(R_{\rm orb}(h-1)M(H_h)+R_{\rm orb}s_c\) to form rows | \(R_{\rm orb}(H_h+1)\) row coefficients if materialized | deterministic, no error |
| Product-span (Lemma 6.1) | \(\le \sum_s B,r_{s-1}\) truncated mults \(\le hB(H_h+2)M(H_h)\); plus incremental elimination \(O(\sum_s B r_{s-1}r_sH_h)\) field ops | \(r_{\rm final}(H_h+2)\) basis entries; candidate vectors length \(H_h+2\) | deterministic over \(\mathbb F_p\); exact over \(\mathbb Q\) with rational/CRT |
| Dense orbit HNF | \(O(R_{\rm orb}H_h^2)\) field/rational elimination + bit growth | \(R_{\rm orb}H_h\) rational entries | deterministic exact |
| Single-family randomized trial | one sparse combination \(O(\mathrm{nnz})=O(H_h)\); \(O(\log h)\) (or \(h-1\)) multiplications \(O(M(H_h)\log h)\); dot \(O(s_c)\); memory \(\sim3(H_h+1)\) field coefficients | valid only char 0 or \(p>h\) | one-sided, error \(\le h/|K|\) per trial |
| Block randomized trial | \(h\) sparse combinations \(O(hH_h)\); \(h-1\) multiplications \(O(hM(H_h))\); dot \(O(s_c)\); memory \(3(H_h+1)\) streaming (or \(h(H_h+1)\) if all \(S_r\) kept) | works all characteristics; \(hB\) random draws | one-sided, error \(\le h/|K|\) per trial; \(T\) trials \(\le(h/|K|)^T\) |
| Extension field \(\mathbb F_{p^k}\) | each element \(k\) base-field words; multiplication factor \(\sim k\) (or \(k^2\) naive component convolution; our Kronecker bivariate pack is one big-int mult); memory factor \(k\) per buffer | choose \(q=p^k\) to make \(h/q\) small or repeat over small \(q\) | same SZ bound; \(T\approx\log(1/\varepsilon)/\log(q/h)\) |

Candidate support cutoff: because counts are nonnegative and \(\mathcal L_c\) reads only coefficients up to \(J_c=\max\{j:c_j\ne0\}\), both identity and verification truncate at \(H_{\rm eff}=J_c+1\le H_h+1\). Thus a sparse/low-cutoff candidate can substantially reduce buffer length and multiplication cost (toy B=17,h=3: H31+1=32 vs H1156+1=1157; product-span 0.016 s vs 0.859 s; HNF 0.012 s vs 2.36 s). But no uniform bound \(J_c=O(B^{<2})\) is known: C9-3 found \(H_{\min}/B^2\approx0.023\) (h=2, A=8,16) and \(\approx0.107,0.113\) (h=3, A=4,8), with \(\gamma_{\rm eff}\) rising toward 2; so worst-case/paper-cutoff candidates still need \(J_c=\Theta(hB^2)\).

### 5.2 Comparison to direct \(B^h\) enumeration / HNF (asymptotic, for fixed characteristic)

Randomized verification replaces exponential-in-\(h\) tuple/row work by \(O(h)\) dense polynomial combinations and \(h-1\) convolutions:
\[
  \text{random trial: } O(hH_h + hM(H_h)+s_c)
  \quad\text{vs}\quad
  \text{orbit rows: } O(R_{\rm orb}hM(H_h)),
  \quad
  \text{HNF: } O(R_{\rm orb}H_h^2),
\]
with \(R_{\rm orb}=\binom{m+h-1}{h}\) (for B=5,17 and h=1,2,3: \(2,3,4,5,15,35\); full labels \(5,25,125,17,289,4913\)). Product-span costs \(O(hBH_hM(H_h))\) versus \(O(B^h)\) naive rows and \(O(R_{\rm orb}H_h^2)\) HNF. For h=1, randomized verification has no polynomial multiplication; exact support enumeration over \(j\in\operatorname{supp}(c)\) can be cheaper than forming an \(H\)-length buffer when support is sparse, so the random certificate offers no advantage over a deterministic sparse-shell check at h=1. At h≥2 the certificate avoids the factor \(B\) in product-span and the exponential \(B^h/h!\) in orbit rows/HNF, but still spends \(\Omega(H_h)\) memory and \(\Omega(M(H_h))\) time; all of this is polynomial in \(B,h,H_h\), hence \(2^{O(\sqrt n)}\) inside the paper's \(D^*\), with no change to the \(\sqrt{12}\) leading constant, interval exponent \(w=1/2\), or \(Y\)-powers.

### 5.3 \(B=65537\) dense-object estimate and stopping rule

For \(B=65537=A^2+1\) with \(A=256\):

| \(h\) | \(H_h=\lfloor4hB^2/3\rfloor\) | \(H_h+1\) | one 64-bit dense buffer | 3 buffers (64-bit) | lattice scan \(\approx\pi H_h\) | dense one-coordinate table \(B(H_h+1)\) |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 5,726,797,825 | 5,726,797,826 | 45.81 GB | 137.44 GB | \(\approx1.80\times10^{10}\) pts | \(3.75\times10^{14}\) entries |
| 2 | 11,453,595,650 | 11,453,595,651 | 91.63 GB | 274.89 GB | \(\approx3.60\times10^{10}\) pts | \(7.51\times10^{14}\) entries |
| 3 | 17,180,393,476 | 17,180,393,477 | 137.44 GB | 412.33 GB | \(\approx5.40\times10^{10}\) pts | \(1.13\times10^{15}\) entries |

(One 32-bit buffer at h=1 is 22.91 GB. Direct orbit rows at h=1: \(m\approx16{,}385\) rows of length 5.73e9 \(\approx9.38\times10^{13}\) entries; full labels \(B=65{,}537\).)

**Stopping-rule verdict.**
1. **Scalability claim at \(B=65537\): STOP.** Even the smallest randomized certificate requires length-\(H_h\) dense polynomial buffers (~45.8 GB per 64-bit buffer at h=1, >137 GB for three buffers; history/extension fields multiply this by word size/extension degree), an \(O(H_h)\) lattice scan with \(\sim1.8\times10^{10}\) points at h=1, and \(h-1\) truncated convolutions. This is the same order of unavailable dense \(H_h\)-sized objects that prevents baseline dense shell/product-span/HNF construction at realistic secp256k1 parameters. The certificate does **not** make \(H_h\)-length objects feasible there and does not prove a smaller uniform cutoff. Specialized sparse support \(J_c\ll H_h\) would reduce buffers to \(J_c+1\), but no such uniform cutoff is proved and dense weights near \(H_h\) remain blocking.
2. **Do not stop the algebraic theorem or exact small-instance utility.** (R_h) \(\Leftrightarrow\) block polynomial identity over every commutative ring, the single-family equivalence for \(p>h\), the exact small-characteristic failure mode, and the one-sided Schwartz–Zippel verification theorem (V) are valid. The randomized test asymptotically avoids exponential-in-\(h\) \(B^h\) tuple enumeration/HNF, works in every characteristic with multiple variable families, and serves as a compact audit procedure wherever \(H_h\)-sized buffers are affordable (e.g. the toy grid, ~10 s total including all exact/HNF/control work).
3. **No leading-constant or ECDLP claim.** Verification is preprocessing/audit inside \(D^*=2^{O(\sqrt n)}\); it does not alter the paper's \(H_h\) table periods, frequency exponents, interval complexity, or the \(\sqrt{12}\) constant, and provides no `O(n^(1/3))` or practical-ECDLP route.

---

## 6. Reproducibility

```text
python c11_shell_certificates_toy.py > c11_shell_certificates_output.txt
```

Standard-library Python only; deterministic seeds (`rng_seed = 20261216` for all randomized trials); no existing workspace file modified. Saved run: **272/272 assertions passed, 0 failed, 12.71 s** (well under the 2-minute limit). The transcript records orbit/product-span statistics, exact fixture/HNF weights, all 24 perturbation rows, malicious-weight table, multinomial/Lucas counts, all small-characteristic positive/negative control counts, measured toy costs, and the \(B=65537\) dense-buffer estimates.
