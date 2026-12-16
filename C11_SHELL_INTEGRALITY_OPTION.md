# C11-02 — Good-characteristic integrality of the modular shell functional

**Date:** 16 Dec 2026  
**Track:** Ordinary prime-field ECDLP / arithmetic audit (Zhang `ec-dlog-sqrt12`, `shells.tex`, `tate.tex`, `lifting.tex`, `arithmetic.tex`, `search.tex`).  
**Deliverables:** this note, `c11_shell_integrality_toy.py`, `c11_shell_integrality_output.txt`.  
**Saved run:** deterministic, **123/123 assertions passed, 0 failed, 42.01 s** (<2 min target; Python 3.13, numpy 2.5.5, sympy 1.14.0). No existing workspace file was modified.  
**Evidence labels:** **PROOF** = exact algebra/linear algebra over rings used here; **TOY** = exact finite computation on the stated small systems (FFT-rounded rows are explicitly labeled and sample-validated); **PROOF-SKETCH** = argued structural route with listed gaps, not a completed theorem; **UNPROVED** = gap/caveat.  
**Scope:** No `O(n^(1/3))`, practical-ECDLP, or new leading-constant claim is made.

---

## 0. Bottom line

1. **Exact definitions and normalization extracted from the official TeX.**
   For even \(A\ge2\), \(B=A^2+1\), \(N_0=4B\), \(h\ge1\),
   \[
     a_j(z)=\#\{(v,w)\in\mathbb Z^{2h}:\ v+Aw\equiv z\pmod B,\ \|v\|^2+\|w\|^2=j\},
   \]
   \[
     H_h=\left\lfloor \frac{hN_0^2}{12}\right\rfloor
         =\left\lfloor\frac{4hB^2}{3}\right\rfloor,\qquad
     A_{z,j}=a_j(z)\quad(z\in(\mathbb Z/B)^h,\ 0\le j\le H_h),
   \]
   the paper system is \(Ac=\mathbf1\) over \(\mathbb Q\). The proof constructs
   \(\theta_\delta(\tau)=\sum_{x\in L+\delta}\mathfrak q^{Q_L(x)}\) for the
   lattice \(L_B=\{(v,w):v+Aw\equiv0\bmod B\}\) with Gram matrix
   \(G=2B\left(\begin{smallmatrix}B&-A\\-A&1\end{smallmatrix}\right)\),
   \(\det G=4B^2\), \(Q_L((v,w))=v^2+w^2\); the integral cosets
   \(\delta_z\) (\(z\in(\mathbb Z/B)^h\)) have integer \(q\)-exponents and
   coefficients \(a_j(z)\). The other-cusp normalization is
   \[
     [\mathfrak q^0]\bigl(\theta_{\delta_z}|_h S_0\bigr)
        =\frac{(-i)^h}{(2B)^h},
   \]
   hence for \(F=\sum_z b_z\theta_{\delta_z}\),
   \([\mathfrak q^0](F|_h S_0)=\frac{(-i)^h}{(2B)^h}\sum_z b_z\).
   The factor \((2B)^{-h}\) is a unit at every **good** prime \(p\nmid 2B\).

2. **Exact logical status of the candidate mod-\(p\) statement.**
   Define \(S_p\): every relation mod \(p\) among the truncated theta vectors
   \((a_j(z))_{0\le j\le H_h}\) has coefficient sum \(0\bmod p\).
   Over \(\mathbb F_p\), \(S_p\) is **equivalent** to solvability of
   \(Ac=\mathbf1\) over \(\mathbb F_p\) (equivalently
   \(\operatorname{rank}_{\mathbb F_p}A=\operatorname{rank}_{\mathbb F_p}[A\mid\mathbf1]\)).
   It is **not** equivalent to solvability over \(\mathbb Z_{(p)}\) or \(\mathbb Z\):
   mod-\(p\) solvability sees only the first \(p\)-adic layer.
   * If \(p\) does not divide some maximal \(r_{\mathbb Q}\times r_{\mathbb Q}\)
     minor (equivalently \(\operatorname{rank}_{\mathbb F_p}A=\operatorname{rank}_{\mathbb Q}A\)),
     then \(\mathbb Q\)-solvability plus rank preservation implies both
     \(S_p\) and \(1\in A\mathbb Z_{(p)}^N\) (PROOF; the cokernel has no
     \(p\)-torsion, so the column lattice is \(p\)-saturated).
   * In general mod-\(p\) solvability can coexist with failure over
     \(\mathbb Z_{(p)}\): \(p^2\)-torsion (Smith valuation \(a_i\ge2\)) and
     non-saturated dependent-row relations are invisible mod \(p\).
     Explicit artificial control:
     \(A=\left(\begin{smallmatrix}p&1\\p&1+p\end{smallmatrix}\right)\),
     target \(\mathbf1\), is \(\mathbb Q\)-solvable uniquely by
     \((1/p,0)\), satisfies \(S_p\) and mod-\(p\) solvability
     (\(\operatorname{rank}_p A=1\)), but fails mod \(p^2\) and is not
     \(\mathbb Z_{(p)}\)-solvable (det \(=p^2\)).
   * Given \(\mathbb Q\)-solvability, integer solvability
     \(1\in A\mathbb Z^N\) is equivalent to \(1\in A\mathbb Z_{(p)}^N\)
     for every prime \(p\), i.e. \(e_p=0\) for all primes. Uniform good-prime
     mod-\(p\) solvability alone does **not** supply this: all \(p\)-adic lifts
     and the bad primes (\(p=2\) and \(p\mid B\)) remain.

3. **Paper-cutoff test verdict.** On the tested paper-cutoff grid
   \(B=5,17,37,65\) (small \(h\) where feasible), **no good-prime counterexample
   to \(S_p\) and no good-prime \(p\)-local obstruction was found**.
   * 9 exact HNF paper-cutoff systems (all \(B=5\) and \(B=17\) with \(h=1,2,3\);
     \(B=37\) with \(h=1,2\); \(B=65,h=1\)) have integer HNF coordinates
     \(x=H^{-1}\mathbf1\), hence \(1\in A\mathbb Z^N\), \(e_p=0\) for every
     prime (including bad primes).
   * For the two larger paper systems \(B=37,h=3,H=5476\) and
     \(B=65,h=2,H=11266\), exact integer left-null bases certified
     \(r_{\mathbb Q}=164\) and \(144\), all with coefficient sum \(0\);
     all 4 tested good primes per system preserve rank
     (\(\operatorname{rank}_{\mathbb F_p}=\operatorname{rank}_{\mathbb Q}\)),
     hence are \(p\)-saturated and \(p\)-local solvable.
   * Paper-cutoff modular cells: **65 total = 41 good + 24 bad, 0
     inconsistencies**. Good rank drops: **0**. Bad rank drops: **3**, all at
     \(p=2\) (\(B=17,h=3:34\to30\); \(B=37,h=3:164\to140\);
     \(B=65,h=2:144\to141\)), and all three remain mod-2 consistent.

4. **Certified good-prime counterexamples exist only after deliberate
   truncation below \(H_h\).** Truncated modular cells:
   **31 total = 19 good + 12 bad; 7 good and 6 bad inconsistencies**.
   Certified good-prime failures of \(S_p\) (relation coefficient sum
   \(\ne0\bmod p\)):
   * \(B=5,h=2,H=1\), good \(p=3,7\) (zero-row dual \(e_z\), sum \(1\));
   * \(B=17,h=3,H=31=H_{\min}\), good \(p=3\) (\(\operatorname{rank}_p=31\),
     augmented rank \(32\); rational weights max denominator \(48=2^4\cdot3\));
   * \(B=65,h=2,H=98=H_{\min}\), good \(p=89\) (\(\operatorname{rank}_p=98\),
     augmented rank \(99\); rational weights max denominator \(89\));
   * \(B=65,h=2,H=97=H_{\min}-1\), good \(p=3,7,89\) (inconsistent all
     primes tested).
   These stop any **cutoff-independent** universal claim; they do not refute
   the paper-cutoff statement because \(H<H_h\) in every case. They also show
   why a modular vanishing theorem needs the exact cutoff \(H_h\).

5. **Structural theorem status (PROOF-SKETCH with gaps).**
   A direct mod-\(p\) theta/Sturm argument is available for \(p\nmid2B\):
   reduce the integral theta series mod \(p\), use level \(N_0=4B\) prime to
   \(p\), the common scalar multiplier on \(\Gamma_1(N_0)\), and the mod-\(p\)
   Sturm bound \(\operatorname{ord}_\infty\le
   \lfloor h[\mathrm{SL}_2(\mathbb Z):\Gamma_1(N_0)]/12\rfloor\le H_h\).
   A relation through \(H_h\) makes the mod-\(p\) form vanish; applying \(S_0\)
   and taking the constant term gives
   \(\frac{(-i)^h}{(2B)^h}\sum b_z=0\bmod p\), so \(\sum b_z=0\bmod p\).
   This would give a uniform good-prime mod-\(p\) existence statement for all
   \(p\nmid2B\) and all \(B,h\), not just a finite check. It does **not** prove
   \(p\)-local/integer solvability; the \(p\)-saturation/\(p^2\)-lifting gap
   remains. Technical proof gaps to close are listed in §3
   (multiplier/integral-model reduction when \(p\mid12\), especially \(p=3\);
   full mod-\(p\) q-expansion principle for the scalar multiplier; no explicit
   construction of \(c\)). Retain as a **restricted conditional theorem**:
   *for \(p\nmid2B\) and the exact paper cutoff \(H_h\), under the stated
   mod-\(p\) integral-model hypotheses, \(S_p\) holds and \(Ac=1\) is solvable
   over \(\mathbb F_p\); if additionally
   \(\operatorname{rank}_{\mathbb F_p}A=\operatorname{rank}_{\mathbb Q}A\),
   then \(1\in A\mathbb Z_{(p)}^N\).*

6. **Cost / stopping verdict.** The theorem (even if completed) is an
   **existence** statement and does not by itself give an inexpensive
   construction or a small-support/p-integral weight vector. Explicit modular
   bases/cusp expansions, rational product-span, and localized HNF all still
   pay \(H\)-sized preprocessing; at real secp256k1 scale
   \(B=65537,H_1=5{,}726{,}797{,}825\) this is prohibitive. If a \(p\)-integral
   shell weight vector were obtained, the shell denominator loses its
   \(p\)-part, \(e_p=0\), \(D_w\) becomes a unit at \(p\), and
   \(M_0=p^{e+1}\) drops to \(M_0=p\) (one base-\(p\) digit, no \(p^e\) late
   division). Remaining unit denominators and bad-prime/uniformity gaps
   persist; all savings lie inside \(D_*=2^{O(\sqrt n)}\), with the published
   \(\sqrt{12}\) leading constant, \(Y\)-powers, and practical ECDLP
   impossibility unchanged.

---

## 1. Source definitions and the exact shell system

From `shells.tex` Lemma 6.1 / eq. (16) and `tate.tex`:

* \(A\ge2\) even, \(B=A^2+1\) (odd), \(N_0=4B\).
* \(R(v,w)=\|v\|^2+\|w\|^2\) on \(\mathbb Z^{2h}\),
  \[
    a_j(z)=\#\{(v,w)\in\mathbb Z^{2h}: v+Aw\equiv z\pmod B,\ R(v,w)=j\},
  \]
  and \(H_h=\lfloor hN_0^2/12\rfloor=\lfloor 4hB^2/3\rfloor\).
* Matrix \(A\) is indexed by all \(z\in(\mathbb Z/B)^h\) (rows) and
  \(j=0,\dots,H_h\) (columns): \(A_{z,j}=a_j(z)\). The system is \(Ac=\mathbf1\).
* Lattice \(L_B=\{x\in\mathbb Z^2:v+Aw\equiv0\bmod B\}\) has \(\mathbb Z\)-basis
  \((B,0),(-A,1)\), norm \(2(v^2+w^2)=\langle x,x\rangle\),
  \(Q_L(x)=\langle x,x\rangle/2=v^2+w^2\),
  \[
    G=2B\begin{pmatrix}B&-A\\-A&1\end{pmatrix},\qquad \det G=4B^2,\qquad N_0G^{-1}=2\begin{pmatrix}1&A\\A&B\end{pmatrix}.
  \]
  The discriminant group \(\mathcal D=L^\vee/L\) has order \(4B^2\) per
  coordinate, \(Q_L\) takes values in \(\frac1{N_0}\mathbb Z/\mathbb Z\) and
  \(N_0\mathcal D=0\). For \(z\in(\mathbb Z/B)^h\), the coset
  \(\delta_z\in(\mathbb Z^{2h})/L\subset\mathcal D\) of any preimage
  \(v+Aw\equiv z\bmod B\) has integral \(Q_L\), and
  \[
    \theta_{\delta_z}(\tau)=\sum_{x\in L+\delta_z}\mathfrak q^{Q_L(x)}
      =\sum_{j\ge0}a_j(z)\mathfrak q^j,\qquad \mathfrak q=e(\tau).
  \]
* Weil action (per coordinate with \(\mathcal D\) and \(\beta\)):
  \[
    U_T e_\delta=e(Q_L(\delta))e_\delta,\qquad
    U_{S_0}e_\delta=\frac{(-i)^h}{\sqrt{|\mathcal D|}}
      \sum_{\gamma\in\mathcal D}e(-\beta(\gamma,\delta))e_\gamma.
  \]
  For \(h\) coordinates \(|\mathcal D|=(4B^2)^h\), \(\sqrt{|\mathcal D|}=(2B)^h\).
  Only \(\gamma=0\) has a nonzero constant term in \(\theta_\gamma\), giving
  \[
    [\mathfrak q^0](\theta_{\delta_z}|_h S_0)=\frac{(-i)^h}{(2B)^h}.
    \tag{1.1}
  \]
* **Common multiplier.** With \(X_a e_z=e_{z+a}\),
  \(Z_a e_z=e(\beta(a,z))e_z\), \(V_{r,s}(a)=e(rsQ_L(a))X_{ra}Z_{sa}\),
  conjugation by \(U_T\) sends \((r,s)\mapsto(r,r+s)\), by \(U_{S_0}\) sends
  \((r,s)\mapsto(s,-r)\), and the action is \(JMJ\) for a word representing
  \(M\in\mathrm{SL}_2(\mathbb Z)\). For \(M\equiv T^b\bmod N_0\)
  (i.e. \(M\in\Gamma_1(N_0)\)), the word matrix is a scalar times \(U_T^b\).
  On the integral components \(\theta_{\delta_z}\), \(Q_L(\delta_z)\in\mathbb Z\)
  so \(U_T\) acts trivially; every \(\theta_{\delta_z}\) transforms under
  \(\Gamma_1(N_0)\) by the same scalar multiplier.
* **Finite vanishing test over \(\mathbb Q\).** If \(F=\sum_z b_z\theta_{\delta_z}\ne0\),
  form the product of \(F|_h M\) over coset representatives of
  \(\Gamma_1(N_0)\backslash\mathrm{SL}_2(\mathbb Z)\), where
  \(m_0=[\mathrm{SL}_2(\mathbb Z):\Gamma_1(N_0)]\le N_0^2\). Its twelfth power
  is a nonzero holomorphic form of weight \(12hm_0\) for the full group; by
  the valence formula its order at \(\infty\) is at most \(hm_0\), while it is
  at least \(12\operatorname{ord}_\infty F\). Hence
  \(\operatorname{ord}_\infty F\le hm_0/12\le hN_0^2/12\). Vanishing through
  \(H_h=\lfloor hN_0^2/12\rfloor\) forces \(F=0\). Then (1.1) gives
  \(\sum_z b_z=0\). This proves the rational functional on the truncated
  vector span and Lemma 6.1.
* **Use in `lifting.tex`.** With shell weights \(c_j\in\mathbb Q\), their
  common denominator \(D_w\) is cleared to clear the low-level weights; if
  \(D_w=p^eD'\), \(p\nmid D'\), the algorithm uses \(M_0=p^{e+1}\) and performs
  the late division by \(p^e\) on low coefficients of the interpolated
  polynomial (Example 7.1 shows why individual node values cannot be divided
  early). A \(p\)-integral shell vector with unit denominator at \(p\) would
  give \(e=0\), \(M_0=p\), and recovery by multiplication by
  \((D'\bmod p)^{-1}\).

---

## 2. Exact logical relations: \(S_p\), \(\mathbb F_p\), \(\mathbb Z_{(p)}\), \(\mathbb Z\)

Let \(r_{\mathbb Q}=\operatorname{rank}_{\mathbb Q}A\). For a prime \(p\),
write \(v_z=(a_j(z))_{0\le j\le H_h}\).

### 2.1 Candidate statement \(S_p\)

\[
  S_p:\qquad
  \sum_z b_z v_z=0\ \text{in}\ \mathbb F_p^{H_h+1}
  \quad\Longrightarrow\quad
  \sum_z b_z=0\ \text{in}\ \mathbb F_p .
\tag{2.1}
\]

Equivalently: the functional sending each truncated theta vector to \(1\) is
well defined on its \(\mathbb F_p\)-span. Equivalently:
\(\mathbf1\in A\mathbb F_p^{H_h+1}\) (PROOF: finite-dimensional duality,
\(\ker(A^T)\subseteq(\mathbf1)^\perp\iff\mathbf1\in\operatorname{im}A\)).
In rank terms:
\[
  S_p\iff \operatorname{rank}_{\mathbb F_p}A
          =\operatorname{rank}_{\mathbb F_p}[A\mid\mathbf1].
\tag{2.2}
\]

**Orbit reduction bookkeeping.** The orbit-collapsed matrix has \(R\) distinct
rows (multisets of one-coordinate rotation orbits) and the same columns; the
equation is still \(c\cdot\text{row}_o=1\) for each distinct row \(o\). Thus
the reduced consistency condition is: for every relation
\(\sum_o\beta_o\text{row}_o=0\bmod p\), \(\sum_o\beta_o=0\bmod p\) (unweighted
sum over distinct rows). This is equivalent to (2.1) over all labels \(z\):
given a full-label relation, summing its coefficients inside each orbit gives
a reduced relation with the same total sum; conversely a reduced relation can
be lifted by placing \(\beta_o\) on one representative label per orbit. The
script works on the reduced matrix and tests exactly the reduced condition
(equivalently the RHS \(=1\) elimination residual).

### 2.2 From \(S_p\) to \(\mathbb Z_{(p)}\) and \(\mathbb Z\)

Over the DVR \(\mathbb Z_{(p)}\), let
\[
  UAV=\operatorname{diag}(s_1,\dots,s_r,0,\dots,0),\qquad
  U\in\mathrm{GL}_R(\mathbb Z_{(p)}),\quad
  V\in\mathrm{GL}_N(\mathbb Z_{(p)}),
\]
with \(s_i=p^{a_i}u_i\), \(a_i\ge0\), \(u_i\in\mathbb Z_{(p)}^\times\).
Then (PROOF)
\[
  \mathbf1\in A\mathbb Z_{(p)}^N
  \iff
  \begin{cases}
    v_p\bigl((U\mathbf1)_i\bigr)\ge a_i,& i\le r,\\
    (U\mathbf1)_i=0,& i>r.
  \end{cases}
\tag{2.3}
\]
Consequences:

1. **Rank-preserved (saturated) case.** If
   \(\operatorname{rank}_{\mathbb F_p}A=r_{\mathbb Q}=r\), then
   \(p\nmid\) some \(r\times r\) minor, all \(a_i=0\) (and \(r_{\mathbb Q}=r\)),
   and the cokernel has no \(p\)-torsion. Since Lemma 6.1 gives
   \(\mathbf1\in A\mathbb Q^N\), its class in the \(p\)-torsion-free cokernel
   is torsion and therefore zero; so \(\mathbf1\in A\mathbb Z_{(p)}^N\).
   Then \(S_p\) also holds. Equivalently, the row/column lattice is
   \(p\)-saturated and left-null relations over \(\mathbb Q\) reduce faithfully
   mod \(p\), all with coefficient sum \(0\).
2. **\(S_p\) alone is weaker.** Mod-\(p\) solvability tests only:
   * \(a_i\ge1\Rightarrow (U\mathbf1)_i\equiv0\bmod p\) (not divisibility by
     \(p^{a_i}\) when \(a_i\ge2\));
   * \(i>r\Rightarrow (U\mathbf1)_i\equiv0\bmod p\) (not exact zero).
   Thus \(p^2\)-torsion or an unsaturated row relation can obstruct
   \(\mathbb Z_{(p)}\)-solvability invisibly to mod \(p\).
   * **Artificial witness 1 (mod-\(p\) failure via denominator):**
     \(A=\left(\begin{smallmatrix}p&0\\0&1\end{smallmatrix}\right)\),
     \(\mathbf1=(1,1)^T\): \(\mathbb Q\)-solution \((1/p,1)\); mod \(p\),
     relation \(e_1^TA\equiv0\) has coefficient sum \(1\ne0\), so \(S_p\) fails.
   * **Artificial witness 2 (mod-\(p\) holds, \(p\)-local fails):**
     \(A=\left(\begin{smallmatrix}p&1\\p&1+p\end{smallmatrix}\right)\),
     \(\det A=p^2\), unique \(\mathbb Q\)-solution \(c=(1/p,0)\).
     Mod \(p\), both rows are \((0,1)\), rank \(1\), left-null relation
     \((1,-1)\) has sum \(0\), and \(\mathbf1\) is in the image mod \(p\).
     Yet no \(c\in\mathbb Z_{(p)}^2\) solves \(Ac=\mathbf1\) (fails already
     mod \(p^2\)). Script confirms for \(p=3,5\): mod-\(p\) ok, left-null sums
     zero mod \(p\), mod \(p^2\) fails (transformed residual row rhs
     \(6\bmod9\), \(20\bmod25\)), mod \(p^3\) shows pivot valuation \(2\).
3. **Integer vs all localizations.** Since \(\mathbf1\) is \(\mathbb Q\)-solvable,
   its class in the finitely generated abelian group
   \(\operatorname{coker}(A:\mathbb Z^N\to\mathbb Z^R)\) is torsion. Therefore
   \[
     \mathbf1\in A\mathbb Z^N
     \iff \mathbf1\in A\mathbb Z_{(p)}^N\ \text{for all primes }p
     \iff e_p=0\ \text{for all primes }p.
     \tag{2.4}
   \]
   Uniform \(S_p\) for all good \(p\) gives only mod-\(p\) solvability at good
   primes; it says nothing about \(p^2\)-lifts, higher Smith valuations,
   non-saturation at primes where rank drops, or bad primes \(2\mid p\) /
   \(p\mid B\).

### 2.3 Small grid illustration of the logical layers

* On all 9 exact-HNF paper systems (`PART 2` of the script), integer
  solutions exist, so \(S_p\), mod-\(p\) solvability, and
  \(\mathbb Z_{(p)}\)-solvability hold for **all** primes, good or bad.
* Truncated \(B=17,h=3,H=31\), good \(p=3\): \(\mathbb Q\)-solution exists
  with denominator \(3\), but \(\operatorname{rank}_{\mathbb F_3}=31\),
  augmented rank \(32\); \(S_3\) fails. At bad \(p=2\): unique rational
  solution has denominator \(2^4\cdot3\); mod-2 rank is \(30\) and mod-2
  solvable, but the sheet fails mod \(4\) (p-adic diagonalization residual
  row \(31\) rhs \(2\bmod4\)), so not \(\mathbb Z_{(2)}\)-solvable.
* Truncated \(B=65,h=2,H=98\), good \(p=89\): unique rational solution has
  denominator \(89\); \(\operatorname{rank}_{\mathbb F_{89}}=98\), augmented
  rank \(99\); \(S_{89}\) fails (mod-\(p\) already inconsistent).
* Paper cutoff \(B=17,h=3,H=1156\): the same rational denominator issue is
  removed by the extra columns; integer HNF coordinates exist. This is the
  cutoff mechanism already observed in C10-6/C9-3.

---

## 3. Structural proof sketch via integral models of modular forms

**Status: PROOF-SKETCH with explicit gaps.** The aim is to show \(S_p\) for all
good \(p\nmid2B\) at the exact paper cutoff \(H_h\), not just finitely many.

### 3.1 Over \(\mathbb Q\) (source proof)

With the lattice, theta column, Weil matrices, and integral cosets of §1, the
common scalar multiplier under \(\Gamma_1(N_0)\) and the twelfth-power
coset-product argument give
\[
  \operatorname{ord}_\infty F\le \frac{h m_0}{12}\le \frac{hN_0^2}{12}
  \quad\Longrightarrow\quad
  \operatorname{ord}_\infty F\ge H_h+1\Rightarrow F=0 .
\]
Then \(F|_hS_0=0\), so (1.1) gives
\(\frac{(-i)^h}{(2B)^h}\sum_z b_z=0\), hence \(\sum b_z=0\) over \(\mathbb Q\).

### 3.2 Reduction mod \(p\) (candidate uniform theorem)

Let \(p\nmid2B\). Then \(p\) is odd and \(p\nmid N_0=4B\), so the level is prime
to \(p\); \(i=\zeta_4\in\mathcal O=\mathbb Z_{(p)}[\zeta_{N_0}]\) (and
root-of-unity coefficients for \(U_T,U_{S_0}\)) live in a finite étale
\(\mathbb Z_{(p)}\)-algebra, and \((2B)^{-h}\) is a unit. The q-expansions of
\(\theta_{\delta_z}\) have integer coefficients \(a_j(z)\), so reducing them
mod \(p\) makes sense. The transformation matrices \(U_T,U_{S_0}\) have
denominators only dividing \(2B\) (and units for roots of unity), so after
reduction the scalar forms \(\theta_{\delta_z}\bmod p\) are modular forms of
weight \(h\) on \(\Gamma_1(N_0)\) with scalar multiplier, holomorphic at the
cusps, over \(\mathbb F_p\).

Let \(b_z\in\mathbb F_p\) be a relation on columns \(0,\dots,H_h\), and lift
its coefficients to integers \(b_z\). Then
\[
  F=\sum_z b_z\theta_{\delta_z}\pmod p
\]
has q-expansion vanishing to order at least \(H_h+1\). The mod-\(p\) Sturm
bound for a modular form of weight \(h\) on \(\Gamma_1(N_0)\) (level prime to
\(p\)) is
\[
  \operatorname{ord}_\infty F_{\bmod p}
  \le \left\lfloor \frac{h\,[\mathrm{SL}_2(\mathbb Z):\Gamma_1(N_0)]}{12}\right\rfloor
  \le \left\lfloor \frac{hN_0^2}{12}\right\rfloor=H_h,
\]
using \([\mathrm{SL}_2(\mathbb Z):\Gamma_1(N_0)]
=N_0^2\prod_{\ell\mid N_0}(1-\ell^{-2})\le N_0^2\). Since
\(H_h+1>hN_0^2/12\ge h\,m_0/12\), the mod-\(p\) form must vanish:
\(F\equiv0\pmod p\) as a modular form (all q-coefficients vanish mod \(p\)).
Applying \(S_0\), which is an invertible operator on the full theta column,
gives \(F|_hS_0\equiv0\pmod p\). Taking its constant term using the reduced
version of (1.1) gives
\[
  0=[\mathfrak q^0](F|_hS_0)\equiv \frac{(-i)^h}{(2B)^h}\sum_z b_z\pmod p.
\]
Because \(p\nmid2B\) and \((-i)^h\) is a unit, \(\sum_z b_z\equiv0\pmod p\).
This proves the desired \(S_p\) for every good \(p\), uniformly in \(B,h\).

### 3.3 Proof gaps / caveats (must remain explicit)

1. **Multiplier reduction when \(p\mid12\).** The common scalar under
   \(\Gamma_1(N_0)\) has twelfth power trivial; for \(p=3\) this order can be
   divisible by \(p\). A fully rigorous integral model may require passing to
   a ramified DVR containing the relevant root of unity and checking that the
   scalar multiplier and the theta column still reduce to a modular form with
   well-defined \(\Gamma_1(N_0)\)-transformation over the residue field.
   \(N_0\) is prime to \(p\), so the modular curve/level is étale, but the
   scalar character normalization needs a written check. The tested \(p=3\)
   cells (including weight \(h=3\)) are consistent with the statement.
2. **Q-expansion principle / Sturm bound in char \(p\).** Used here as the
   standard mod-\(p\) Sturm theorem for level prime to \(p\). If the scalar
   multiplier has order divisible by \(p\), one should state precisely which
   twisted line bundle/covering is used; otherwise the standard proof
   applies. This is a proof-writing gap, not a detected counterexample.
3. **No \(p\)-local/integer conclusion.** The argument proves only
   \(F\bmod p=0\) and \(S_p\). It gives no integral lift, no saturation of
   \(\operatorname{col}_{\mathbb Z}(A)\) at \(p\), and no control of
   \(p^2\)-torsion. Rank drops at good primes are not excluded for general
   \(B,h\). Thus it does **not** prove \(1\in A\mathbb Z_{(p)}^N\) unless one
   adds a saturation hypothesis (\(\operatorname{rank}_{\mathbb F_p}A=r_{\mathbb Q}\),
   or \(p\nmid\) some maximal minor). At bad primes \(p=2\) or \(p\mid B\),
   \((2B)^{-h}\) is not a unit and the argument does not apply.
4. **No construction.** Existence of a mod-\(p\) functional is not an
   algorithm for a small-support or \(p\)-integral weight vector; it does not
   bound denominators, support, or preprocessing cost. The \(p\)-adic and
   construction gaps are the content of §4–§5.

### 3.4 What would upgrade the restricted theorem?

A restricted theorem covering ordinary large characteristics can be stated
with explicit hypotheses:
* prime \(p\nmid2B\);
* exact cutoff \(H_h=\lfloor4hB^2/3\rfloor\);
* all \(B^h\) labels (or exact orbit collapse preserving the RHS);
* modular-form integral-model hypotheses of §3.2 (or cite a source theorem);
* for \(p\)-local conclusion, add either
  \(\operatorname{rank}_{\mathbb F_p}A=\operatorname{rank}_{\mathbb Q}A\)
  (equivalently \(p\nmid\) saturation index / some maximal minor) or an
  explicit lift/\(p\)-integrality proof.

Without the last hypothesis, the theorem gives \(\mathbb F_p\)-solvability
only; the artificial \(p^2\) witness shows this is not a formality.

---

## 4. Exact tests, controls, and results

All numbers below are from `c11_shell_integrality_output.txt`. The script uses
orbit-reduced rows (distinct multisets of one-coordinate rotation orbits) and
for \(B=37,h=3\) / \(B=65,h=2\) FFT-rounded integer convolution validated
exactly on 3 sample rows including the endpoints and middle; all other rows
are direct exact `numpy` integer convolutions. No dense \(B^h\)-row matrix is
built.

### 4.1 Exact HNF positive controls at paper cutoff \(H_h\)

Each exact column HNF is a \(\mathbb Z\)-basis of \(\operatorname{col}_{\mathbb Z}(A)\).
Integer coordinates \(x\) with \(Hx=\mathbf1\) certify
\(\mathbf1\in A\mathbb Z^N\), hence \(e_p=0\) for **all** primes and \(S_p\)
for all primes. This reproves/extends C10-6's B=5,17 six systems and adds
B=37 h1,h2 and B=65 h1.

| \(B\) | \(h\) | \(H_h\) | \(R\) orbit rows | \(N=H_h+1\) | rank\(_{\mathbb Q}\) | HNF coord lcm den | coord max bits | max entry | time |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 1 | 33 | 2 | 34 | 2 | 1 | 1 | 8 | 0.00 s |
| 5 | 2 | 66 | 3 | 67 | 3 | 1 | 1 | 144 | 0.00 s |
| 5 | 3 | 100 | 4 | 101 | 4 | 1 | 4 | 7200 | 0.00 s |
| 17 | 1 | 385 | 5 | 386 | 5 | 1 | 1 | 8 | 0.00 s |
| 17 | 2 | 770 | 15 | 771 | 15 | 1 | 4 | 768 | 0.05 s |
| 17 | 3 | 1156 | 35 | 1157 | 34 | 1 | 3549 | 89760 | 0.54 s |
| 37 | 1 | 1825 | 10 | 1826 | 10 | 1 | 2 | 12 | 0.01 s |
| 37 | 2 | 3650 | 55 | 3651 | 54 | 1 | 50 | 1872 | 2.09 s |
| 65 | 1 | 5633 | 17 | 5634 | 17 | 1 | 8 | 16 | 0.05 s |

Checks: 9/9 systems have consistent exact HNF coordinates with denominator 1;
rank cross-checks match C10-6/C9-3 (`2,3,4,5,15,34` for B=5,17; new
`10,54,17` for B=37 h1,h2 and B=65 h1); cutoffs match
`H=66` B=5,h=2 and `N=1157` B=17,h=3. C10-6 additionally records explicit
sparse original-column witnesses for B=5,17 (e.g. B=17,h=3 support 45/1157,
2690 bits, even for \(p=2\) rank drop \(34\to30\)); our HNF basis-coordinate
bits differ because basis coordinates are not the original sparse witness.

### 4.2 Paper-cutoff modular screening (good/bad separated)

For each system and prime, `solve_mod_rref` reduces \(A\) with RHS
\(\mathbf1\); `ok=True` is equivalent to: every left-null functional
annihilates \(\mathbf1\) mod \(p\) (\(S_p\)), and an explicit free-zero solution
\(c_0\) is verified row-by-row on all \(R\) orbit rows.

* **Cells:** 65 total = **41 good + 24 bad**; **0 inconsistencies**;
  **0 good rank drops**; **3 bad rank drops**, all at \(p=2\):
  * \(B=17,h=3\): rank \(34\to30\) at \(p=2\), mod-2 consistent;
  * \(B=37,h=3\): rank \(164\to140\) at \(p=2\), mod-2 consistent;
  * \(B=65,h=2\): rank \(144\to141\) at \(p=2\), mod-2 consistent.
  All other good/bad cells preserve rank and are consistent.
* **Exact rational rank / left-null certificates for the two larger systems:**
  * \(B=65,h=2,H=11266\): signed left-null basis from mod \(10^9+7\)
    gives 9 exact integer relations with \(\max|\text{coef}|=4\), exact
    \(b^TA=0\) on every column, all coefficient sums \(0\). Hence
    \(r_{\mathbb Q}=153-9=144\), matching \(\operatorname{rank}_p=144\);
    all tested good primes \(3,7,11,17\) have rank \(=r_{\mathbb Q}\), so are
    \(p\)-saturated and \(\mathbb Z_{(p)}\)-solvable (given \(\mathbb Q\)-solvability).
  * \(B=37,h=3,H=5476\): 56 exact integer left-null relations with
    \(\max|\text{coef}|=8\), exact \(b^TA=0\), all sums \(0\); hence
    \(r_{\mathbb Q}=220-56=164\), matching \(\operatorname{rank}_p=164\);
    all tested good primes \(3,5,7,11\) preserve rank and are \(p\)-saturated.
  * These rows are FFT-rounded, sample-validated; the exact integer relations
    verified over \(\mathbb Z\) on the computed rows certify the displayed
    rational rank and functional vanishing for that matrix.
* **Scope note:** \(B=65,h=3\) has \(R=969\) orbit rows, \(H=16900\),
  \(N=16901\) (~16.4M entries if materialized); it was not run densely and
  no claim is made beyond C9-3's earlier minimal-cutoff/modular data at
  \(H_{\min}=477\). The paper-cutoff uniform statement is tested on 11
  systems (9 exact HNF + 2 larger modulo/exact-left-null).

### 4.3 Minimal cutoffs and truncated negative controls

New minimal cutoffs (modular incremental rank + exact rational solve at
\(H_{\min}\); B=65 matches C9-3):

| \(B\) | \(h\) | \(H_{\min}\) | cols / \(R\) | exact weight support | max denominator | paper \(H_h\) |
|---:|---:|---:|---:|---:|---:|---:|
| 37 | 1 | 13 | 14 / 10 | 8/14, den 1 | 1 | 1825 |
| 37 | 2 | 40 | 41 / 55 | 19/41, den 4 | 4 (\(2^2\)) | 3650 |
| 65 | 1 | 29 | 30 / 17 | 11/30, den 1 | 1 | 5633 |
| 65 | 2 | 98 | 99 / 153 | 49/99, den 89 | 89 (good prime) | 11266 |

Existing C9-3 minimal cutoffs used as controls: B=5 h1/2/3 \(H_{\min}=1,2,3\)
(den 1); B=17 h1/2/3 \(H_{\min}=5,10,31\) (max denominator 1,1,48).

Truncated modular cells (all direct exact rows; 31 total = **19 good + 12
bad**; **7 good + 6 bad inconsistencies**):

| Truncated system | good primes tested | good inconsistencies | bad primes tested | bad inconsistencies | comments |
|---|---|---:|---|---:|---|
| B=5,h=2,H=1 | 3,7 | 2/2 | 2,5 | 2/2 | zero row \((0,0)\), dual sum \(1\) |
| B=17,h=3,H=31 | 3,5,7,11,13 | 1/5 (\(p=3\)) | 2,17 | 0/2 | unique rational weights den \(48=2^4\cdot3\); \(p=3\) rank31/aug32 |
| B=37,h=2,H=40 | 3,5,7,11 | 0/4 | 2,37 | 1/2 (\(p=2\)) | rational weights den 4; \(p=2\) rank40/aug41 |
| B=65,h=2,H=98 | 3,7,11,17,89 | 1/5 (\(p=89\)) | 2,5,13 | 0/3 | rational weights den 89; \(p=89\) rank98/aug99 |
| B=65,h=2,H=97 | 3,7,89 | 3/3 | 2,5,13 | 3/3 | \(H_{\min}-1\); inconsistent all primes |

Certified **good-prime truncated counterexamples to \(S_p\)** (exact):
1. \(B=5,h=2,H=1,p=3\) and \(p=7\): zero orbit row; relation coefficient sum
   \(1\ne0\bmod p\).
2. \(B=17,h=3,H=31,p=3\): rank \(31\), augmented rank \(32\); sum nonzero.
3. \(B=65,h=2,H=98,p=89\): rank \(98\), augmented rank \(99\); sum nonzero.
4. \(B=65,h=2,H=97,p=3,7,89\): rank \(98\), augmented rank \(99\).

None is at the paper cutoff \(H_h\); each stops a universal statement that
allows arbitrary truncation. They directly demonstrate the “reduction can
create new dependencies / larger cutoff needed” caveat in the assignment.

### 4.4 Artificial nonsaturated controls and \(p\)-adic lifting

* **Mod-\(p\) failure from a \(p\)-denominator:**
  \(A=\left(\begin{smallmatrix}p&0\\0&1\end{smallmatrix}\right)\), target
  \((1,1)\). For \(p=3,5\): \(\operatorname{rank}_pA=1\),
  \(\operatorname{rank}_p[A\mid\mathbf1]=2\), mod-\(p\) solve false;
  left-null relation \(e_1\) has coefficient sum \(1\ne0\bmod p\).
* **\(S_p\) holds but \(\mathbb Z_{(p)}\) fails (p² obstruction):**
  \(A=\left(\begin{smallmatrix}p&1\\p&1+p\end{smallmatrix}\right)\), target
  \((1,1)\). For \(p=3,5\): det \(=p^2\); mod-\(p\) rank 1, mod-\(p\) solve
  true, left-null relation \((1,-1)\) sum \(0\bmod p\); unique
  \(\mathbb Q\)-solution \((1/p,0)\); p-adic diagonalization:
  * mod \(p^2\): residual row rhs nonzero (\(6\bmod9\), \(20\bmod25\));
  * mod \(p^3\): pivot valuation 2 does not divide transformed rhs
    (\(24\bmod27\), \(120\bmod125\)).
  Thus mod-\(p\) solvability + \(S_p\) + \(\mathbb Q\)-solvability does not
  imply \(\mathbb Z_{(p)}\)-solvability.
* **Shell lifting at p=2:**
  * \(B=17,h=3,H=31\) (truncated): mod 2 solvable (rank30, consistent);
    mod 4 fails (diagonalization residual row 31 rhs \(2\bmod4\)); so not
    \(\mathbb Z_{(2)}\)-solvable, despite mod-2 consistency.
  * \(B=17,h=3,H=1156\) (paper): mod 2 and mod 4 solvable, consistent with
    the exact integer HNF solution.
  * Good-prime paper cells: rank preservation makes lifting automatic by
    saturation; no good-prime paper \(p\)-local obstruction was found.

---

## 5. Cost accounting and comparison

Let a shell weight vector at a level be \(c\), with cleared denominator
\(D_w=p^eD'\) (\(p\nmid D'\)), and ring modulus \(M_0=p^{e+1}\). The
assignment asks whether a uniform theorem gives an inexpensive construction
or only existence, and to compare:

| Route | What is constructed | Cost / memory | Effect on \(M_0\) and remaining issues |
|---|---|---|---|
| **Uniform mod-\(p\) modular vanishing theorem** (PROOF-SKETCH) | Existence of a functional \(\ell\) on the truncated span mod \(p\), equivalently \(\exists c\in\mathbb F_p^N\) with \(Ac=\mathbf1\) | No explicit basis, no cusp expansion, no weight vector; proof uses theta column / modular forms abstractly | Gives mod-\(p\) existence only; no \(p\)-integral lift, no support/height bound, no bad-prime control. Even if completed, does not supply an algorithm for \(c\). |
| **Explicit modular construction** | Integral bases of weight-\(h\) theta/modular forms, cusp expansions at \(\infty\) and \(S_0\), solve the truncated functional system | Need \(B^h\) integral theta components (or orbit-compressed products) up to \(q^{H_h}\); dense memory \(O(RN)\) or truncated product-span \(O(hB(H+2))\) ring products/tables; cusp expansions for all components; modular elimination; conversion back to shell weights | Produces explicit rational (or localized) weights only after exact rational/local linear algebra. At \(B=65537,H_1=5.73\times10^9\), even one vector of \(H_h\) coefficients is GB-scale; orbit types \(m=16385\) per coordinate; modular basis/cusp data is prohibitive. |
| **Rational Lemma 6.1 product-span** | Retains at most \(H+2\) pairs \((V,c)\) through \(h\) stages of \(B\) maps \((V,c)\mapsto(VV_b,c)\) in \(\mathbb Q[X]/(X^{H+1})\); solve at end | \(O(hB(H+2))\) truncated polynomial multiplications (naive/FFT); stores \(H\)-sized polynomials; coefficient/denominator bit lengths polynomial but huge; toy \(B=17,h=3\) factor-span is fast while full exact witness coefficients reach 2690 bits (C10-6) | Produces rational weights, not necessarily \(p\)-integral; denominators may have \(e>0\) at \(p\) (e.g. paper Example 6.2 chosen weights \(1/3\), though alternative \(c_0=c_2=1\) exists). Requires carrying \(M_0=p^{e+1}\) and \(p^e\) late division; at real scale determinant/denominator bit bound \(\sim1.97\times10^{11}\) bits at level 1 (C10/C9). |
| **Localized HNF / p-adic shell solve** | Exact column HNF of orbit shell matrix (or selected unit-minor solve) and coordinates of \(\mathbf1\); directly certifies \(p\)-integrality and support | Toy: HNF \(35\times1157\) in 0.54 s, \(55\times3651\) in 2.09 s; B=37,h=3 \(220\times5477\) exact HNF did not complete quickly due to rank-defect integer coefficient blow-up (hence left-null/modular screening); dense HNF memory/time \(\sim O(RN)\) bit operations plus coefficient growth; at real secp scale \(R\approx16385,H\approx5.7\times10^9\) impossible | Gives an actual \(p\)-integral/localized solution when it finishes on selected unit columns; on small grid explicit integer HNF witnesses exist, but no uniform small-support theorem. If \(p\)-integral, \(D_w\) unit \(\Rightarrow e=0,M_0=p\), recovery multiply by \((D')^{-1}\bmod p\); still need node distinctness, branch/unit inverses, \(D(1)\) division, open-chart guards, and bad-prime handling. |

**Additional cost points.**

* **Integral bases and cusp expansions.** The mod-\(p\) proof needs only the
  abstract existence of the theta modular forms and Sturm bound; it does not
  output a basis of the relevant modular-form space or a cusp expansion at
  another cusp beyond the constant-term test. Any algorithmic realization
  must construct enough of the weight-\(h\) theta series/cosets and expand at
  \(\infty\); the \(S_0\) constant term is explicit only at the zero coset,
  but constructing the full vector/functional still costs \(\Omega(H)\) per
  needed component and \(\Omega(R)\) components unless compressed by
  product-span—and product-span still uses \(H\)-sized tables.
* **Memory.** Dense shell matrix: \(R\times(H+1)\) integers; for \(B=37,h=3\)
  \(220\times5477\), \(B=65,h=2\) \(153\times11267\); \(B=65,h=3\)
  \(969\times16901\) not attempted. Full-label matrices are \(B^h\) rows
  (astronomical). Product-span: \(\le H+2\) retained vectors of length \(H\)
  plus bit lengths, still \(\Omega(H^2)\) scalar storage naively, or
  \(\Omega(H)\) with FFT/convolution structures. Explicit modular basis:
  at least the number of independent components (here \(r_{\mathbb Q}\) can
  be much smaller than \(R\): e.g. 164 vs 220; 144 vs 153; asymptotically
  \(r_{\mathbb Q}\) is not uniformly tiny relative to \(R\)/\(H\) without
  proof).
* **Preprocessing.** Any of these routes is per-level preprocessing. The
  theorem alone proves existence of a mod-\(p\) functional, not an
  inexpensive/canonical sparse vector; the small grid's integer solutions
  (often support 2–50) do not establish uniform small support or uniform
  unit denominators at real \(B,h\).
* **\(M_0=p\) effect.** If \(c\in\mathbb Z_{(p)}^N\) is found, choose a common
  denominator \(D'\) prime to \(p\); then \(D_w=D'\), \(e=0\), \(M_0=p\),
  interpolation/arithmetic use one base-\(p\) digit, and the late division is
  replaced by multiplication with \((D'\bmod p)^{-1}\). This removes the
  \(p^e\)-dependent factor in ring width/\(U_Z\), roughly a saving of
  \(p^e\) in value or \(e+1\to1\) digits and lower-order bits in \(D_*\).
  It does not remove: the cost of finding \(c\), non-shell unit denominators
  (branch weights \(W_\epsilon\), \(D(1)\), numerical bases/exclusions),
  node distinctness (need \(N\) distinct nonzero elements in \(k\); tiny
  fields such as \(\mathbb F_2\) fail for large \(N\)), auxiliary-prime
  interpolation, or the bad primes \(2\) and \(p\mid B\).
* **Leading order.** All these costs/savings live inside the \(D_*=2^{O(\sqrt n)}\)
  factor (or polynomial preprocessing inside it). The published leading
  constant \(\sqrt{12}\) (from \(u=10,v=6,w=1/2\) in C9-3) is unchanged;
  there is no halving of \(w\), no \(O(n^{1/3})\) claim, and no practical
  ECDLP implication. A uniform good-characteristic integrality theorem
  improves audit/arithmetic hygiene (no need to carry \(p^e\) if an explicit
  \(p\)-integral vector is supplied) but does not by itself supply that
  vector or change leading constants.

---

## 6. Stopping rule and theorem status

**Stopping rule applied.**

1. **Universal paper-cutoff claim (good primes).** No certified good-prime
   counterexample was found on the tested grid; the mod-\(p\) modular
   vanishing proof sketch suggests a true uniform statement for all
   \(p\nmid2B\) at the exact cutoff \(H_h\). Because the modular proof has the
   explicit gaps in §3.3 and is not a fully verified theorem, retain it as a
   **restricted conditional theorem**:
   > For even \(A\ge2\), \(B=A^2+1\), \(h\ge1\), \(p\nmid2B\), at cutoff
   > \(H_h=\lfloor h(4B)^2/12\rfloor\), under the standard mod-\(p\) integral
   > modular-form/Sturm hypotheses of §3.2, every relation among truncated
   > theta vectors modulo \(p\) has coefficient sum \(0\bmod p\); hence
   > \(Ac=\mathbf1\) is solvable over \(\mathbb F_p\). If in addition
   > \(\operatorname{rank}_{\mathbb F_p}A=\operatorname{rank}_{\mathbb Q}A\)
   > (some maximal minor is a \(p\)-unit), then \(1\in A\mathbb Z_{(p)}^N\).
2. **Universal cutoff-independent claim.** **STOP** at the first certified
   good-prime counterexample: \(B=17,h=3,H=31,p=3\) (and independently
   \(B=65,h=2,H=98,p=89\); zero-row \(B=5,H=1\)). The exact cutoff \(H_h\)
   cannot be replaced by an arbitrary smaller truncation, even at good
   primes.
3. **Universal \(p\)-local/integer claim from mod-\(p\) vanishing alone.**
   **STOP/DO NOT CLAIM**: the artificial \(p^2\) matrix and truncated
   \(B=17,h=3,H=31,p=2\) witness show mod-\(p\) solvability (even with mod-2
   consistency) does not imply \(\mathbb Z_{(p)}\)-solvability. At paper
   cutoff, all tested good primes are rank-saturated or exact integral, so no
   paper-cutoff good-prime \(p\)-local counterexample exists on this grid,
   but uniform saturation at general \(B,h\) is unproved. Bad primes
   \(p=2, p\mid B\) require separate treatment (p=2 rank drops observed in
   B=17 h3, B=37 h3, B=65 h2; all mod-2 consistent in tests; B=17 h3 paper
   even integral, B=17 h3 H=31 fails at mod4). No uniform claim for
   \(p=2\) or \(p\mid B\) is made.
4. **Construction/leading-constant claim.** **STOP** treating the theorem as
   a cheap construction or a leading-constant lever: it provides existence
   only; explicit modular bases/cusp expansions, rational product-span, and
   localized HNF all remain \(H\)-sized preprocessing, and at secp256k1 scale
   \(H_1\approx5.73\times10^9\) are prohibitive. Savings from \(M_0=p\)
   (if explicit \(p\)-integral weights were known) are inside \(D_*\); the
   \(\sqrt{12}\) constant and practical ECDLP impossibility are unchanged.

**Bottom-line status:** good-prime **mod-\(p\) vanishing** is supported by
exact small-grid evidence (65/65 paper-cutoff cells, 41 good + 24 bad, 0
inconsistencies) and a coherent (but gap-flagged) mod-\(p\) theta/Sturm
proof sketch; **\(p\)-local/integer** integrality is proven exactly on the 9
tested HNF paper systems for all primes and on the two larger paper systems
at tested saturated good primes, but is **not** established uniformly by the
mod-\(p\) statement. Truncated good-prime counterexamples delimit the
necessary cutoff.

---

## 7. Reproducibility

```text
python c11_shell_integrality_toy.py > c11_shell_integrality_output.txt
```

Self-contained deterministic Python 3.13 with `numpy`, `sympy`; fixed data,
no randomness. Saved transcript: **123/123 assertions passed, 0 failed,
42.01 s** (`c11_shell_integrality_output.txt`). The output records all
cutoffs, orbit partitions, exact HNF bases/coordinates, modular ranks and
verified solutions, exact left-null certificates, minimal-cutoff rational
solves, truncated counterexamples, artificial/\(p\)-adic controls, final
tally, and runtime. Only the three named deliverables were created; no
existing workspace file was modified.
