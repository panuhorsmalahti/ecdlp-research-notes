# C11-06 — Orbit-averaged shell identities under \(\Gamma_0(4B)\)

**Date:** 16 Dec 2026  
**Track:** Ordinary prime-field ECDLP; Zhang `ec-dlog-sqrt12` Lemma 6.1 / `shells.tex`, `arithmetic.tex`, `lifting.tex`, `search.tex`; C9-3 interval/pruning shell matrix; C10-6 branch/shell weights.  
**Deliverables:** this note, `c11_orbit_shell_toy.py`, `c11_orbit_shell_output.txt` (deterministic exact/modular run: **337/337 assertions passed, 0 failed, 4.38 s**).  
**Evidence labels:** **PROOF** = exact finite quadratic-module/algebra or modular-form transformation; **TOY** = exact rational/modular finite computation on the requested small grid; **UNPROVEN/OBSTRUCTED** = not established (and explicitly not claimed). No \(O(n^{1/3})\), practical-ECDLP, or leading-constant claim is made.

---

## 0. Bottom line

1. **Exact \(\Gamma_0(4B)\) action exists (PROOF).** On the integral theta components \(\theta_{\delta_z}\) (\(z\in(\mathbb Z/B)^h\)) coming from Zhang's lattice \(L_B^h\), a matrix \(M=\begin{pmatrix}a&b\\ c&d\end{pmatrix}\in\Gamma_0(4B)\) acts by
   \[
     \theta_{\delta_z}\big|_h M=\chi(a)^h\,\theta_{\delta_{a z}},
     \qquad a z=(a z_1,\ldots,a z_h)\pmod B,
   \]
   where \(\chi(a)=(-1)^{(a-1)/2}\) for \(a\in(\mathbb Z/4B)^\times\) (checked on all 8 units mod 20 at \(B=5\) and 6 selected units mod 68 at \(B=17\)). Thus the residue-label action is **simultaneous multiplication by units mod \(B\)**, independent of coordinates, and the diagonal group is \(U=(\mathbb Z/B)^\times\); the kernel \(\{\pm\}\) lifts in \(\Gamma_0/\Gamma_1\) act by a scalar sign and do not change labels. \(\Gamma_1(4B)\) acts by a common scalar, equal 1 on integral cosets. \(S_0\) mixes integral and nonintegral cosets.

2. **Orbit sums are genuine \(\Gamma_0\) eigenforms; the valence cutoff drops from \(B^2\) to \(B\) (PROOF).** For prime \(B=A^2+1\),
   \[
     [\mathrm{SL}_2(\mathbb Z):\Gamma_0(4B)]=6(B+1),\qquad
     [\mathrm{SL}_2(\mathbb Z):\Gamma_1(4B)]=12(B^2-1).
   \]
   Hence \(\Theta_{\mathcal O}=\sum_{z\in\mathcal O}\theta_{\delta_z}\) is a scalar weight-\(h\) form on \(\Gamma_0(4B)\) with character \(\chi^h\) (order at most 2), and the standard coset-product/valence argument gives the rigorous vanishing bound
   \[
     H_0(h)=\Big\lfloor \frac{h\,6(B+1)}{12}\Big\rfloor
            =\Big\lfloor\frac{h(B+1)}{2}\Big\rfloor
     \quad\text{instead of}\quad
     H_h=\Big\lfloor\frac{4hB^2}{3}\Big\rfloor .
   \]

3. **But only an averaged identity is obtained; pointwise restoration fails or requires the full pointwise matrix (TOY + exact algebra).** Orbit averages span only the \(K=U/\langle A\rangle\)-invariant subspace of rotation-class rows:
   * \(B=5\): \(K\) trivial, orbit rank = point rank, so orbit identities are pointwise (0 failures);
   * \(B=17\): point/orbit ranks at \(H_0\) are \(15/5\) (\(h=2\)) and \(28/10\) (\(h=3\)); exact orbit solutions fail \(14/15\) classes (\(288/289\) labels) and \(22/35\) classes (\(2816/4913\) labels);
   * \(B=37\): ranks \(39/6\) (\(h=2\), incidence rank 7 truncated to 6) and \(58/20\) (\(h=3\), incidence rank 26 truncated to 20); exact orbit solutions fail \(54/55\) classes (\(1368/1369\) labels) and \(216/220\) classes (\(50076/50653\) labels).

4. **Decisive \(H_0<H_{\min}\) obstruction (TOY, exact mod-\(P\) rank + exact rational orbit witness).** Newly computed pointwise minimal cutoffs for \(B=37\) are \(H_{\min}=13,40,163\) for \(h=1,2,3\), matching C9-3 values \((1,2,3)\) at \(B=5\) and \((5,10,31)\) at \(B=17\). For \((B,h)=(17,3),(37,2),(37,3)\), \(H_0=27,38,57\) is **strictly below** \(H_{\min}=31,40,163\): the pointwise system is inconsistent (augmented rank exceeds coefficient rank mod \(P\)), while the orbit-averaged system is consistent by the \(\Gamma_0\) theorem. No choice of orbit weights can be pointwise at \(H_0\).

5. **Two independent levels with unrelated targets fail pointwise (TOY).** At \(B=37\), \(h=2\) (\(H_0=38\)) and \(h=3\) (\(H_0=57\)) with unrelated targets \((1,2)\) and \((3,5,7)\), exact orbit weights give values \(9\) and \(-11\) mod \(P\), product \(-99\ne1\), while each orbit sum equals its size 36 and each orbit average is 1. A full unit scan on the two levels costs \((B-1)^2=1296\) evaluations; for the \(2g\) low levels the factor is \((B-1)^{2g}\asymp B^{2g}\).

6. **Cost/phase stopping rule triggered.**
   * Per level the \(\Gamma_0\) table-length saving is \(\sim 3/(8B)\) versus Zhang's paper \(H_h\), or \(\sim1/(2B)\) versus exact \(\Gamma_1\) valence. Restoring individual labels needs a factor \(B-1\) per independent level (all units or all \(B-1\) multiplicative characters/Fourier frequencies). Over the at most \(2g\) low levels this multiplies \(B^{2g}=Y^2\) back to \(B^{4g}=Y^4\): the \(Y^4\to Y^2\) exponent saving is **completely consumed**; only a constant \(\sim3/8\) (or \(1/2\)) remains at fixed prime \(B\) inside \(D_*\).
   * A **variable unit** that multiplies the quadratic shell index gives a **cubic** phase (\(uJ\)); scaling lattice coordinates gives a **quartic** phase (\(u^2Q\)); both are outside the existing rational-quadratic evaluator. Even the bilinear fixed-target congruence remains quadratic but requires all \(B-1\) unit values per level.
   * **Verdict: stop** the \(\Gamma_0\) orbit route as a frequency/\(Y^4\) lever. Exact orbit algebra and the linear-index valence bound are valid; pointwise label restoration and a low-cost unit-free reconstruction are not.

---

## 1. Exact shell / \(\Gamma_1(4B)\) setup and residue labels

From `shells.tex` and `codex9_interval_pruning.py` / `c10_branch_shell_toy.py`:

* \(A\ge2\) even, \(B=A^2+1\), \(N_0=4B\) (odd \(B\)). For \(h\ge1\) and \(z\in(\mathbb Z/B)^h\),
  \[
    R(v,w)=\|v\|^2+\|w\|^2,\qquad
    a_j(z)=\#\{(v,w)\in\mathbb Z^{2h}:v+Aw\equiv z\pmod B,\ R(v,w)=j\},
  \]
  \[
    H_h=\Big\lfloor\frac{hN_0^2}{12}\Big\rfloor=\Big\lfloor\frac{4hB^2}{3}\Big\rfloor .
  \]
* The lattice \(L_B=\{(v,w)\in\mathbb Z^2:v+Aw\equiv0\pmod B\}\) has basis \((B,0),(-A,1)\) and doubled Gram matrix
  \[
    G=2B\begin{pmatrix}B&-A\\-A&1\end{pmatrix},\quad \det G=4B^2,\quad
    N_0G^{-1}=2\begin{pmatrix}1&A\\A&B\end{pmatrix}.
  \]
  For \(L=L_B^h\), \(\mathcal D=L^\vee/L\) has \(|\mathcal D|=(2B)^{2h}\) elements. In coordinates \(m=(m_1,m_2)\in(\mathbb Z/2B)^2\) per coordinate,
  \[
    Q_L(m)=\frac{m_1^2+2A m_1m_2+B m_2^2}{4B}\pmod1,\qquad
    \beta(m,m')=Q_L(m+m')-Q_L(m)-Q_L(m')\pmod1.
  \]
* The coset \(\delta_z\) for \(z\in\mathbb Z/B\) is the class of \((v,w)\in\mathbb Z^2\) with \(v+Aw\equiv z\); in \(m\)-coordinates it is
  \[
    m(\delta_z)=(0,\,2A^{-1}z)\pmod{2B},\qquad
    Q_L(\delta_z)=0\pmod1,\qquad \beta(\delta_z,\delta_{z'})=0\pmod1.
  \]
  There are \(B^h\) integral cosets \(\delta_z\subset\mathcal D\); \(\theta_{\delta_z}(\tau)=\sum_{x\in L+\delta_z}e(\tau Q_L(x))\) has coefficients \(a_j(z)\). The Weil matrices \(U_T,U_{S_0}\) satisfy
  \[
    U_T e_\delta=e(Q_L(\delta))e_\delta,\qquad
    U_{S_0}e_\delta=\frac{(-i)^h}{(2B)^h}\sum_\gamma e(-\beta(\gamma,\delta))e_\gamma .
  \]
* **Zhang pointwise bound (PROOF).** For \(M\in\Gamma_1(N_0)\), the Weil matrix is a scalar multiple of \(U_T^b\); on integral cosets \(U_T\) is 1, so all \(\theta_{\delta_z}\) transform by the same scalar. If \(F=\sum_z b_z\theta_{\delta_z}\ne0\), the product over \(\Gamma_1\backslash\mathrm{SL}_2\) gives the bound \(\operatorname{ord}_\infty F\le hN_0^2/12\); hence vanishing of coefficients through \(H_h\) forces \(F=0\). Since \([q^0](\theta_{\delta_z}|_hS_0)=(-i)^h/(2B)^h\) is independent of \(z\), any relation among the truncated vectors \(v_z=(a_j(z))_{0\le j\le H_h}\) has \(\sum_z b_z=0\). Therefore there is a linear functional \(c\) on \(\mathbb Q^{H_h+1}\) with
  \[
    c\cdot v_z=\sum_{j=0}^{H_h}c_j a_j(z)=1\quad\text{for every }z .
  \tag{1.1}
  \]
  The exact index for prime \(B\) is \(h(B^2-1)\) (Zhang uses the conservative \(hN_0^2/12\)).
* **C9-3/C10-6 matrix compression.** One-coordinate polynomials \(P_r(X)=\sum_j a_j^{(1)}(r)X^j\) satisfy \(P_{Ar}=P_r\) by the norm-preserving rotation \((v,w)\mapsto(-w,v)\), which multiplies \(v+Aw\) by \(A\). Hence \(P_z=\prod_i P_{z_i}\pmod{X^{H+1}}\) depends only on the multiset of one-coordinate \(\langle A\rangle\)-orbits. For prime \(B\), the number of orbit types is \(m=(B-1)/4+1\) and distinct point classes are
  \[
    R_{\rm pt}=\binom{m+h-1}{h}:\quad
    B=5:(2,3,4),\quad B=17:(5,15,35),\quad B=37:(10,55,220)
  \]
  for \(h=1,2,3\). C9-3/C10-6 computed exact column-HNF/localized shell weights on these compressed rows; their minimal pointwise cutoffs are \(H_{\min}=1,2,3\) (\(B=5\)) and \(5,10,31\) (\(B=17\)); paper ranks are \((2,3,4)\) and \((5,15,34)\). Our script reproduces all these values exactly.

---

## 2. \(\Gamma_0(4B)\) orbit functional: exact action and averaged vs pointwise

### 2.1 Exact group action (PROOF + finite check)

For \(M=\begin{pmatrix}a&b\\ c&d\end{pmatrix}\in\Gamma_0(N_0)\) (\(c\equiv0\bmod N_0\)), decomposition into \(T\), a lower unipotent in \(\Gamma_1(N_0)\), and a diagonal lift gives on each coordinate
\[
  \theta_{\delta_z}\big|_1 M=\chi(a)\,\theta_{\delta_{az}},
  \qquad \chi(a)=(-1)^{(a-1)/2},\quad a\bmod4\in\{1,3\}.
\]
The \(\chi\) sign depends only on the mod-4 component of the lift in \((\mathbb Z/4B)^\times\); the induced label action \(a\bmod B\) is all of \(U=(\mathbb Z/B)^\times\) with kernel of size 2 acting by the scalar sign. For \(h\) coordinates, the product theta \(\theta_{\delta_z}=\prod_{i=1}^h\theta_{\delta_{z_i}}\) gives
\[
  \theta_{\delta_z}\big|_h M=\chi(a)^h\,\theta_{\delta_{a z}},
  \qquad a z=(a z_1,\ldots,a z_h)\pmod B.
\tag{2.1}
\]
Finite checks (`c11_orbit_shell_toy.py`): all 8 units \(a\bmod20\) at \(B=5\) and selected \(a=1,3,5,7,19,35\bmod68\) at \(B=17\) give exactly \(z\mapsto az\bmod B\) and scalar \(\chi(a)\) within \(10^{-7}\); \(T\) and the lower unipotent preserve the integral coset with scalar 1; \(S_0\) sends an integral coset to a vector with 95/100 (B=5) or 1139/1156 (B=17) nonintegral support components. Thus \(\Gamma_0(4B)\) is the relevant label-preserving (up to permutation) subgroup; \(S_0\) does not preserve integral cosets.

Consequently, for each unit orbit \(\mathcal O\subset(\mathbb Z/B)^h\),
\[
  \Theta_{\mathcal O}(\tau)=\sum_{z\in\mathcal O}\theta_{\delta_z}(\tau),
  \qquad
  \Theta_{\mathcal O}\big|_h M=\chi(a)^h\,\Theta_{\mathcal O}\quad(M\in\Gamma_0(4B)).
\tag{2.2}
\]
Any linear combination \(F=\sum_{\mathcal O}b_{\mathcal O}\Theta_{\mathcal O}\) is a scalar weight-\(h\) modular form on \(\Gamma_0(4B)\) with character \(\chi^h\). Taking the product over \(\Gamma_0\backslash\mathrm{SL}_2(\mathbb Z)\) (index \(m_0'=6B\prod_{p\mid B}(1+1/p)=6(B+1)\) for prime \(B\)) and its twelfth power gives
\[
  \operatorname{ord}_\infty F\le \frac{h\,m_0'}{12},
\]
so vanishing through \(H_0=\lfloor h(B+1)/2\rfloor\) forces \(F=0\). The cusp relation then gives \(\sum_z b_z=\sum_{\mathcal O}b_{\mathcal O}|\mathcal O|=0\) for every relation among the orbit-truncated rows. Hence the **orbit-averaged shell system**
\[
  \exists\,c\in\mathbb Q^{H_0+1}:\qquad
  c\cdot s_{\mathcal O}=|\mathcal O|,
  \quad s_{\mathcal O}:=\sum_{z\in\mathcal O}v_z
  \quad\text{for every unit orbit }\mathcal O .
\tag{2.3}
\]
Equivalently, the orbit average of \(f_c(z):=\sum_j c_j a_j(z)\) over each \(\mathcal O\) is 1:
\[
  \frac1{|\mathcal O|}\sum_{z\in\mathcal O}f_c(z)=1.
\tag{2.4}
\]
This is **averaged uniformity**, not pointwise uniformity. Pointwise Zhang identity is \(f_c(z)=1\) for every \(z\), i.e. \(c\cdot r_C=1\) for every point class \(C\).

### 2.2 Exact algebra separating averaged and pointwise

Let \(r_C\in\mathbb Q^{H+1}\) be the point-class row for rotation-multiset class \(C\); let \(M_{\mathcal O,C}=\#(\mathcal O\cap C)\), so \(s_{\mathcal O}=\sum_C M_{\mathcal O,C}r_C\). Then:

* Pointwise system: \(\mathbf 1_{R_{\rm pt}}\in\operatorname{col}(R_{\rm pt})\); solvable iff pointwise augmented rank = point rank (first at \(H=H_{\min}\)).
* Orbit system: \(|\mathcal O|\in\operatorname{col}(M R_{\rm pt})\); guaranteed solvable at \(H_0\) by (2.2)–(2.3).
* For \(B>5\), \(K=U/\langle A\rangle\) is nontrivial (\(K=C_4\) at \(B=17\), \(K=C_9\) at \(B=37\)), and the incidence rank equals the number of \(K\)-orbits on multisets of size \(h\) from \(\{0\}\cup K\):
  \[
    \operatorname{rank}M:
    \ (B,h)=(5,2),(5,3),(17,2),(17,3),(37,2),(37,3)
    =3,4,5,10,7,26.
  \]
  The truncated orbit-row rank at \(H_0\) is \(3,4,5,10,6,20\), still far below the point rank.
* If \(r_C\) are independent and \(\operatorname{rank}M=R_{\rm pt}\), the orbit functional would force pointwise values (this is the \(B=5\) case, where \(U=\langle A\rangle\) and \(K\) is trivial). For nontrivial \(K\), \(V_{\rm orb}=\operatorname{span}(MR_{\rm pt})\subsetneq V_{\rm pt}\); orbit solutions form a much larger affine space, and only pointwise constraints fix \(f_c(z)=1\). At \(H<H_{\min}\), the pointwise system is inconsistent, so **no** orbit solution can be pointwise.

---

## 3. Multiplication by a variable unit and phase degree

The theta quadratic phase is
\[
  Q_L(m)=\frac{m_1^2+2A m_1m_2+B m_2^2}{4B}\quad\text{(degree 2 in \(m_1,m_2\)).}
\]
Exact polynomial checks in the script:

| Expression | Total degree in summation variables | Consequence |
|---|---:|---|
| \(Q_L(m)\) | 2 | handled by existing evaluator |
| \(Q_L(um)=u^2Q_L(m)\) | 4 (homogeneous quartic) | scaling lattice coordinates by variable unit leaves quadratic class |
| \(u\,J_{\rm digit}(v,w)\), \(J=v^2+w^2\) | 3 (cubic) | variable unit times shell index gives cubic phase |
| \(u^2J_{\rm digit}(v,w)\) | 4 (quartic) | coordinate scaling in digit shell index |
| \(k(v+Aw-u z_0)\), \(z_0\) fixed target | 2 (bilinear) | phase stays quadratic, but requires all \(B-1\) unit values |
| \(\beta(u\gamma,\delta)\), \(\delta\) fixed | 2 (bilinear) | same |
| fixed unit \(u_0\) | 2 | modular diamond action, quadratic preserved, scalar \(\pm1\) |

The existing evaluator (`arithmetic.tex`, Proposition `proposition:frequencies`; `Theorem 9.1`) handles sums with **rational quadratic** phase and positive-definite quadratic damping. A variable unit inside the shell index or lattice norm therefore introduces a cubic/quartic phase outside that theorem. If the unit appears only as an outer orbit sum or target congruence, each term stays quadratic, but the outer unit scan/character table adds a factor \(B-1\) per independent level (and extra summation variable/precision/table size).

---

## 4. Toy results for \(B=5,17,37\), \(h=1,2,3\) (emphasis \(h=2,3\))

### 4.1 Cutoffs, exact unit orbits, ranks and reconstruction at \(H_0\)

For prime \(B\), every nonzero vector has trivial stabilizer in \(U=(\mathbb Z/B)^\times\), so all nonzero unit orbits have size \(B-1\) and the orbit count is
\[
  1+\frac{B^h-1}{B-1}=
  \begin{cases}
    B+2,&h=2,\\
    B^2+B+2,&h=3
  \end{cases}
  =\ (7,32)\ (B=5),\ (19,308)\ (B=17),\ (39,1408)\ (B=37).
\]
Exact orbit sizes verified for all \(57374\) labels / \(1813\) orbits in the \(h=2,3\) grid.

| \(B\) | \(h\) | \(H_{\rm paper}\) | \(H_0\) | \(H_{\Gamma_1}^{\rm exact}\) | \(H_{\min}\) | labels | orbits | size split \(1/(B-1)\) | point classes | rank \(M\) | ranks pt/orb @\(H_0\) | pt consistent @\(H_0\) | exact orbit-solution failures classes/labels |
|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---|---|---:|
| 5 | 2 | 66 | 6 | 48 | 2 | 25 | 7 | 1/6 | 3 | 3 | 3/3 | True | 0/0 |
| 5 | 3 | 100 | 9 | 72 | 3 | 125 | 32 | 1/31 | 4 | 4 | 4/4 | True | 0/0 |
| 17 | 2 | 770 | 18 | 576 | 10 | 289 | 19 | 1/18 | 15 | 5 | 15/5 | True | 14/288 |
| 17 | 3 | 1156 | 27 | 864 | 31 | 4913 | 308 | 1/307 | 35 | 10 | 28/10 | **False** (aug 29) | 22/2816 |
| 37 | 2 | 3650 | 38 | 2736 | 40 | 1369 | 39 | 1/38 | 55 | 7 | 39/6 | **False** (aug 40) | 54/1368 |
| 37 | 3 | 5476 | 57 | 4104 | 163 | 50653 | 1408 | 1/1407 | 220 | 26 | 58/20 | **False** (aug 59) | 216/50076 |

All orbit systems at \(H_0\) are consistent and exact rational orbit solutions were solved using a unit minor mod \(P\) and verified on **every** orbit row exactly. Point-class value distributions of the exact orbit solution at \(H_0\):
* \(B=17,h=2\): \(\{-4:1,0:7,1:1,2:3,4:3\}\) (14/15 classes fail; 288/289 labels);
* \(B=17,h=3\): \(\{0:12,1:13,2:8,3:2\}\) (22/35 classes fail; 2816/4913 labels);
* \(B=37,h=2\): \(\{-18:1,0:45,1:1,9:8\}\) (54/55 fail; 1368/1369 labels);
* \(B=37,h=3\): 216/220 classes fail; 50076/50653 labels fail.

At \(H_{\min}\) all pointwise systems become consistent and exact rational pointwise solutions were computed and verified on all point classes (including \(B=37,h=3,H_{\min}=163\), a \(164\times164\) rational solve). The exact orbit solution at \(H_{\min}\) still fails \(14/15,22/35,54/55,216/220\) point classes: more shells do not make a generic orbit solution pointwise; one must impose the full pointwise constraints.

### 4.2 Full direct enumeration comparison

At \(H_0\), direct enumeration of all \((v,w)^h\) lattice tuples with total norm \(\le H_0\) was compared against the truncated product-of-one-coordinate polynomials for every label \(z\in(\mathbb Z/B)^h\):

| \(B\) | \(h\) | \(H_0\) | one-coordinate vectors | direct tuples | labels compared | mismatches |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 2 | 6 | 21 | 233 | 25 | 0 |
| 5 | 3 | 9 | 29 | 4197 | 125 | 0 |
| 17 | 2 | 18 | 61 | 1737 | 289 | 0 |
| 17 | 3 | 27 | 89 | 108089 | 4913 | 0 |
| 37 | 2 | 38 | 121 | 7361 | 1369 | 0 |
| 37 | 3 | 57 | 177 | 975505 | 50653 | 0 |

### 4.3 Decisive levels and two-level control

* **\(H_0<H_{\min}\) inconsistency:** for \((B,h)=(17,3),(37,2),(37,3)\), the pointwise system at \(H_0\) is inconsistent modulo \(P=10^9+7\) (augmented ranks \(29>28\), \(40>39\), \(59>58\); nonzero minor modulo \(P\) is an exact rational inconsistency certificate), while the \(\Gamma_0\) orbit system has an exact rational solution. This is a rigorous finite demonstration that the larger-subgroup identity is strictly weaker.
* **Example within an orbit:** in \(B=17,h=2,H_0=18\), the nonzero unit orbit of representative \((0,1)\) has size 16 and hits 4 point classes with multiplicity 4 each; all 16 labels have \(f_c(z)\ne1\), while the exact orbit sum equals \(|\mathcal O|=16\) and the orbit average is 1.
* **Two independent levels with unrelated targets:** at \(B=37\), level 1 \((h=2,H_0=38,\text{target }(1,2))\) gives exact orbit weight value \(9\bmod P\); level 2 \((h=3,H_0=57,\text{target }(3,5,7))\) gives \(-11\bmod P\). The fixed target product is \(-99\ne1\); each level's orbit sum is \(36=|\mathcal O|\) and each orbit average is 1. Both pointwise systems are inconsistent at \(H_0\) (\(H_{\min}=40,163\)). Full restoration on these two levels needs \((B-1)^2=1296\) target/unit evaluations. The \(B=17\) analogue (\(h=2\) \(H_0=18\) vs \(h=3\) \(H_0=27<H_{\min}=31\)) has factor \(16^2=256\).

### 4.4 Restoration attempt and controls

* **Greedy point-class restoration** (add point-class equations \(c\cdot r_C=1\) to the orbit system, mod \(P\)):
  * \(B=17,h=2,H_0\): requires \(r_{\rm pt}-r_{\rm orb}=10\) extra independent constraints;
  * \(B=17,h=3,H_0=27\): contradiction already at the 24th of 35 classes (augmented rank 29 vs 28);
  * \(B=37,h=2,H_0=38\): contradiction at the 38th of 55 classes (rank 40 vs 39);
  * \(B=37,h=3,H_0=57\): contradiction at the 41st of 220 classes (rank 59 vs 58);
  * at \(H_{\min}\), \(B=37,h=2\) and \(h=3\) still need \(35\) and \(144\) extra independent constraints respectively.
* **Trivial/constant/random/unweighted controls** at \(B=17,h=2,H_0=18\):
  * true exact pointwise solution has support \(5/19\), denominator 1, and solves the orbit system;
  * constant \(c=1\) fails \(15/15\) classes/\(289/289\) labels; trivial \(c=e_0\) fails \(14/15\) classes/\(288/289\) labels;
  * unweighted orbit RHS \(=1\) instead of \(|\mathcal O|\) fails weighted orbit complement on \(18/19\) rows and pointwise on \(14/15\) classes;
  * random RHS is inconsistent (orbit rank 5, augmented rank 6);
  * random affine orbit solutions (nullspace dimension 14) fail \(14/15\) classes in all 5 draws;
  * 30 seeded random labels all have pointwise value \(\ne1\) for the exact orbit solution.

---

## 5. Cost accounting and stopping rule

### 5.1 Per-level and multi-level count

At a low level with \(h_j\) active coordinates, the shell table has \(m+1=H+1\) entries and finite-Fourier period \(L_i'=8h(m+1)\) (`arithmetic.tex`).

| \(B\) | \(h\) | \(H_{\rm paper}\) | \(H_0\) | ratio \(H_0/H_{\rm paper}\) | unit-scan factor \(B-1\) | net ratio vs paper | net ratio vs exact \(\Gamma_1\) valence | pointwise at \(H_0\)? |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 5 | 2 | 66 | 6 | 0.10448 | 4 | 0.41791 | 0.50000 | yes |
| 5 | 3 | 100 | 9 | 0.09901 | 4 | 0.39604 | 0.50000 | yes |
| 17 | 2 | 770 | 18 | 0.02464 | 16 | 0.39429 | 0.50000 | yes (at \(H_0\); failures remain) |
| 17 | 3 | 1156 | 27 | 0.02420 | 16 | 0.38721 | 0.50000 | **no (\(H_0<H_{\min}\))** |
| 37 | 2 | 3650 | 38 | 0.01068 | 36 | 0.38455 | 0.50000 | **no (\(H_0<H_{\min}\))** |
| 37 | 3 | 5476 | 57 | 0.01059 | 36 | 0.38123 | 0.50000 | **no (\(H_0<H_{\min}\))** |

* **Orbit construction:** exact enumeration of \(B^h\) labels is feasible only in the toy (\(50653\) labels at \(B=37,h=3\); 1813 orbits for the \(h=2,3\) grid; orbit enumeration plus incidence built in \(<0.4\) s). At real \(h_j=O(\sqrt n)\), explicit \(B^{h_j}\) enumeration is impossible. The invariant span rank equals the Burnside count of \(K\)-orbits on multisets from \(\{0\}\cup K\) (\(3,4,5,10,7,26\)); constructing spanning orbit rows needs \(K\)-symmetrized products or characters, whose symmetrization cost/period factor is \(B\) per level for the \(K\)-orbit sum (and more for characters).
* **Character decomposition / label restoration:** \(U\) has \(B-1\) multiplicative characters and \(B-1\) additive Fourier frequencies; a character/Fourier table adds length \(B-1\) per level and an extra summation variable (raising dimension and precision). Full unit scan costs \(B-1\) target evaluations per level. Factors: \(4,16,36\) per level; two levels \(16,256,1296\). These are unavoidable to distinguish all labels inside unit orbits.
* **Multi-level \(Y\)-power:** \(Y=B^g\), with at most \(2g\) low tables. Original table product \(\asymp(B^2)^{2g}=B^{4g}=Y^4\); \(\Gamma_0\)-only product \(\asymp B^{2g}=Y^2\); restoring labels at every independent level multiplies by \((B-1)^{2g}\asymp B^{2g}=Y^2\), returning \(B^{4g}=Y^4\). Only the constant factor \(\sim3/8\) (paper cutoff) or \(1/2\) (exact \(\Gamma_1\) valence) remains inside \(D_*\). For the cases with \(H_0<H_{\min}\) one must additionally raise the cutoff to \(H_{\min}\) (e.g. \(163\) vs \(57\) at \(B=37,h=3\)), eliminating even the toy cutoff advantage.
* **Direct enumeration comparison:** at the toy cutoffs the full direct tuple counts are \(233,4197,1737,108089,7361,975505\) with zero mismatches, confirming that the compressed shell rows and orbit incidence matrices are exact; direct pointwise compression (rotation classes) is already the minimal exact representation, while orbit averaging loses rank relative to it.

### 5.2 Stopping-rule check

All three stopping conditions in C11-06 are met:
1. **Individual label recovery requires a complete unit scan (or full point-class/character system) per level:** rank deficits \(10,18,33,38\) at \(H_0\) and factor \(B-1\) per independent level; at \(H_0<H_{\min}\) pointwise recovery is outright inconsistent.
2. **Phase obstruction if a variable unit enters the summation:** cubic \(uJ\) or quartic \(u^2Q\) phase, not handled by the existing rational-quadratic evaluator (unless only outer fixed-target scan, which still costs factor \(B\) per level).
3. **Orbit construction/restoration consumes the \(Y^4\) saving:** restoration factor \(B^{2g}=Y^2\) cancels the \(\Gamma_0\) table-length saving \(Y^4\to Y^2\); no exponent gain survives.

---

## 6. Exact orbit algebra vs unproven modular-form geometry

**Proved / exact (PROOF):**
* finite quadratic module description of \(\mathcal D\), integral cosets \(\delta_z\), \(Q_L(\delta_z)\in\mathbb Z\), Weil generators;
* the \(\Gamma_0(4B)\) diamond action \(z\mapsto az\bmod B\), scalar character \(\chi(a)^h\) of order \(\le2\), verified finite at \(B=5,17\) and algebraically from the Weil matrices;
* index formulas and the \(\Gamma_0\) valence cutoff \(H_0=\lfloor h(B+1)/2\rfloor\) for prime \(B\), implying solvability of the orbit-averaged system \(c\cdot s_{\mathcal O}=|\mathcal O|\) at \(H_0\);
* exact linear-algebra equivalence between pointwise identity and point-class rows, rank deficiency of orbit averages for nontrivial \(K\), and inconsistency certificates at \(H_0<H_{\min}\).

**Toy/exact computation (TOY):** all orbit counts/sizes, shell rows, direct enumeration comparisons, exact rational orbit and pointwise solutions, ranks, value distributions and controls on the stated small grid.

**Unproven / not claimed:**
* no claim that orbit-averaged uniformity implies pointwise scalar-digit representation identity; the finite tests show the opposite for \(B>5\);
* no construction at real scale of an orbit-averaged shell basis with unit-free label restoration; explicit \(B^h\) orbit construction is infeasible at \(h_j=O(\sqrt n)\);
* no claim that the \(\Gamma_0\) modular geometry yields a sub-quadratic modular index after exact label restoration, or a reduced local frequency exponent/\(Y^4\);
* no claim of \(O(n^{1/3})\), practical ECDLP, or leading-constant improvement. The only valid gain is a rigorous constant-factor cutoff reduction inside \(D_*\), which restoration erases in the \(B/Y\) exponent.

---

## 7. Reproducibility and files

```text
python c11_orbit_shell_toy.py > c11_orbit_shell_output.txt
```

Saved deterministic run: **337/337 assertions passed, 0 failed, 4.38 s** (well under the 2-minute target; B=37,h=3 direct enumeration and exact \(164\times164\) rational solve included). The transcript records the finite Weil checks at \(B=5,17\), phase-degree checks, orbit/incidence ranks, direct enumeration table, exact orbit/pointwise solutions at \(H_0\) and \(H_{\min}\), restoration scan, all controls, two-level unrelated-target test, cost ratios and the verification against C9-3/C10-6 cutoffs.

**Files created (only these three; no existing file modified):**
* `C11_ORBIT_SHELL_OPTION.md`
* `c11_orbit_shell_toy.py`
* `c11_orbit_shell_output.txt`
