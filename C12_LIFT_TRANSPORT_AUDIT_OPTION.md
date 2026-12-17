# C12_LIFT_TRANSPORT_AUDIT_OPTION.md

**Task:** `CODEX_NEXT_IDEAS_12.md` Idea 25 — *Audit — change the lift while preserving the residue problem*.  
**Date:** 17 December 2026.  
**Baseline:** `C11_SECTION8_ORACLE.md`, `C11_SECTION8_ORACLE_AUDIT.md`, `c11_section8_oracle.py`, `c11_section8_oracle_output.txt`; Zhang TeX `lifting.tex` §7 (ring, common lift, interpolation, late division) and `C11_FINAL_FUNCTIONAL_OPTION.md` §2.3 (shared lifts / lift precision).

**Deliverables (only these three files were created; no existing file was modified):**
- `C12_LIFT_TRANSPORT_AUDIT_OPTION.md` (this note)
- `c12_lift_transport_toy.py` (deterministic standard-library Python, exact arithmetic; no `mpmath` or third-party dependency)
- `c12_lift_transport_output.txt` (saved run: **31/31 main squares commute, 9/9 controls OK, 0 unexpected**, Python 3.13.14, **4.011 s**, tracemalloc peak **2.101 MiB**)

**Evidence labels.**
- **PROVEN** — elementary ring/ideal algebra stated explicitly here (e.g. Hensel root lifting, basis-change homomorphism, factor \(p^2\cdot p=p^3=0\) in node invariance, image of the divided quotient under an isomorphism).
- **TOY** — exact finite computation on the C11-04 reduced shell/cone fixture only.
- **CONJECTURE** — none is relied on.

**No \(O(n^{1/3})\), practical-ECDLP, generic-curve, subexhaustive, speedup, or leading-constant claim is made.**

---

## 0. Bottom line / stopping verdict

| Item | Result |
|---|---|
| Transported presentation | \(R'=(\mathbb Z/27\mathbb Z)[Y]/(Y^3+2Y^2+2Y+2)=\mathrm{GR}(27,3)\), an isomorphic unramified presentation whose residue generator \(\bar Y\) maps to \(\bar X+1\), a degree-3 generator of \(\mathbb F_{27}\) over \(\mathbb F_3\). |
| Explicit root lift | Residue root \(\bar\alpha=\bar X+1\) of \(\bar g(Y)=Y^3+2Y^2+2Y+2\) lifted to \(y=(1,10,24)\in R\) satisfying \(\tilde g(y)=0\pmod{27}\) in **2 Newton updates** (valuation \(1\to2\to\infty\)); derivative unit. |
| Basis conversion | \(M\) (columns \(1,y,y^2\) in \(X\)-basis) \(=\begin{pmatrix}1&1&25\\0&10&11\\0&24&7\end{pmatrix}\), inverse \(=\begin{pmatrix}1&11&10\\0&4&13\\0&21&25\end{pmatrix}\); \(\phi:R'\to R\), \(Y\mapsto y\), is an exact ring isomorphism; 20 \(\psi\)-applications for \(a,\lambda^*,18\) nodes cost 180 scalar mults + 120 adds. |
| Transported fixture | \(a'=(7,12,9)\), \(\lambda^{*\prime}=(11,4,21)\) (residue \(Y+2\)), \(U'(\lambda^{*\prime})=(15,16,15)\), \(\lambda^{*\prime-1}=(22,6,14)\); 18 distinct nonzero nodes with the same 1 zero / 17 nonzero-nonunit value pattern. |
| Transported full node result | \(T'=(18,9,0)=9\psi(X)\) in \(R'\), with \(\phi(T')=(0,9,0)=T\) in \(R\), in **all five evaluations**. |
| Final reduced coefficients | \(H_{\rm can}\bmod 3=[(1,0,0),(0,0,0)]=1\in(\mathbb F_{27})[t]/(t^2)\) in both presentations (constant \(1\) is \(\theta\)-invariant). |
| Main-path squares | **31 named squares commute; none failed; no stop in the main path.** |
| Controls | Wrong root lift (partial Hensel lift) stops at its first noncommuting square \(\phi_{\rm bad}(\tilde g(Y))=\tilde g(y_{\rm partial})\ne0\); wrong residue root is caught by full-node transport but *not* by the final scalar coefficient; early divide-before-undo fails 1/2 coefficients; all 9 controls behave as expected. |
| Arbitrary lift changes | Coherent \(p\)-multiple changes of ring lift, \(a\), node lifts and integer representatives preserve the transported node and reduced quotient (PROVEN/TOY); \(p^2\)-level node-value tampering and inconsistent redundant-shell lifts change the reduced quotient (TOY), so equality is demanded only where reduction proves it. |
| Stopping verdict | **PASS (TOY): no shared-representation bug detected.** This is a small exact audit of the reduced, decoupled C11-04 fixture, not a verification of the full Zhang Tate/net/§8 pipeline. |

---

## 1. Original residue problem and chosen new presentation

Original C11-04 ring:
\[
R=(\mathbb Z/27\mathbb Z)[X]/(\tilde f),\qquad \tilde f=X^3+2X^2+1\quad(\text{lower coefficients }[1,0,2]),
\]
with \(p=3,e=2,M_0=27,m=3\). Here \(\bar f=X^3+2X^2+1\) has no root in \(\mathbb F_3\) (\(f(0)=1,f(1)=1,f(2)=2\)) hence is irreducible, so \(R=\mathrm{GR}(27,3)\), residue field \(k=\mathbb F_{27}\). The C11-04 fixture has shell table \(a=(3,0,1,0,2)\) (rational \(c=(1,0,\frac13,0,\frac23)\)), two levels, \(D_w=9\), scalar weight \(225=9\cdot25\), shifts \(s_P=7,s_E=2\), domain \(60\) points, support \(30\), \(N'=18\) nodes, \(\lambda^*=X\), and \(T=9X=(0,9,0)\).

Choose the residue element
\[
\bar\alpha=\bar X+1\in \mathbb F_{27}.
\]
Then \(1,\bar\alpha,\bar\alpha^2\) span \(\mathbb F_{27}\) (basis determinant nonzero mod 3), and the minimal polynomial of \(\bar\alpha\) is
\[
\bar g(Y)=Y^3+2Y^2+2Y+2\in\mathbb F_3[Y],
\]
obtained by substituting \(\bar X=Y-1=Y+2\) into \(\bar f\). It has no root in \(\mathbb F_3\) and is irreducible. Its canonical monic lift with lower coefficients in \([0,3)\) is
\[
\tilde g(Y)=Y^3+2Y^2+2Y+2,\qquad
R'=(\mathbb Z/27\mathbb Z)[Y]/(\tilde g)=\mathrm{GR}(27,3).
\]
This is a genuinely different power-basis presentation: the same residue element \(\bar X\) becomes \(Y+2\) in \(R'\), not \(Y\).

### 1.1 Explicit Hensel root lifting (TOY)

Start from the coefficientwise lift \(y_0=(1,1,0)\) of \(\bar\alpha\). In \(R\):
\[
\tilde g(y_0)=(6,9,3)\quad(v_3=1),\qquad
y_1=(10,10,15),\ \tilde g(y_1)=(9,9,18)\quad(v_3=2),
\]
\[
y_2=(1,10,24),\qquad \tilde g(y_2)=(0,0,0)\pmod{27},\qquad
\tilde g'(y_2)=(0,19,9)\ \text{unit}.
\]
Two Newton updates \(y\mapsto y-\tilde g(y)/\tilde g'(y)\) suffice. Root lifting cost: **38 ring mults, 2 ring inversions, 22 adds, 4 subs** (0.000968 s).

### 1.2 Basis conversion and isomorphism squares (PROVEN/TOY)

The matrix with columns \(1,y,y^2\) in the \(X\)-power basis is
\[
M=\begin{pmatrix}1&1&25\\0&10&11\\0&24&7\end{pmatrix},\qquad
M^{-1}=\begin{pmatrix}1&11&10\\0&4&13\\0&21&25\end{pmatrix}\pmod{27}.
\]
Both products equal \(I_3\bmod 27\). Define \(\phi:R'\to R\) by linear extension \(Y\mapsto y\) (matrix \(M\)) and \(\psi=\phi^{-1}\) (matrix \(M^{-1}\)). The script checks:
- \(\phi(a\,{}'b)=\phi(a)\phi(b)\) on all \(9\) basis-product pairs (PROVEN: evaluation at a root of \(\tilde g\) is a well-defined homomorphism since \(\tilde g(y)=0\));
- reduction mod 3 commutes: \(\phi(v)\bmod 3=\theta(v\bmod 3)\) where \(\theta(\bar Y)=\bar\alpha=\bar X+1\) (basis and sample elements);
- \(\psi(X)\in R'\) satisfies \(\tilde f(\psi(X))=0\pmod{27}\) and \(\phi(\psi(X))=X\);
- \(\phi(a')=a,\ \phi(\lambda^{*\prime})=X,\ \phi(n_i')=n_i\) for all \(18\) transported nodes, and \(\phi(U'(\lambda^{*\prime}))=U(\lambda^*)=(1,1,3)\), \(\phi(\lambda^{*\prime-1})=(0,25,26)\).

Basis-conversion cost: Gauss–Jordan over the \(3\times3\) augmented matrix **42 scalar mults, 24 scalar subs, 3 scalar inversions**; 20 \(\psi\)-applications (\(X,a,18\) nodes) **180 scalar mults, 120 adds** (0.0008 s including matrix build).

### 1.3 Transported fixture values

\[
a'=\psi(1+3X)=(7,12,9),\qquad
\lambda^{*\prime}=\psi(X)=(11,4,21),\qquad
\lambda^{*\prime}\bmod3=(2,1,0)=\bar Y+2,
\]
\[
U'(\lambda^{*\prime})=(15,16,15),\qquad
\lambda^{*\prime-1}=(22,6,14).
\]
The 18 transported nodes are distinct nonzero residues; index \(2\) is \(\lambda^{*\prime}\); \(U'\) is nonunit at the same 1 node (index 1); node values have exactly 1 zero and 17 nonzero nonunits, matching C11-04's pattern.

---

## 2. The five evaluations in the transported presentation

All five were re-instantiated in \(R'\) on the transported fixture, including recomputed auxiliary primes, interpolation points, Fourier collapses and damping bound. They all return
\[
T'_1=T'_2=T'_3=T'_4=T'_5=(18,9,0)=9\psi(X)\in R',
\]
with \(\phi(T'_j)=(0,9,0)=T\) in \(R\); the exact expected image is \(T'=\psi(T)=9\psi(X)=(18,9,0)\). The tuple is **not** equal to the original coordinate tuple \((0,9,0)\) precisely because \(\lambda^{*\prime}\ne Y\): this is the visible coordinate change under the basis transport.

| Eval | Method in \(R'\) | Result \(T'_j\) | Transported reduced output / verification |
|---|---|---|---|
| (1) | Full tuple enumeration \(60\cdot13^2=10140\) (4860 nonzero weight, 2430 cone support); factorized fast sum also checked | \((18,9,0)\) | \(\phi(T'_1)=(0,9,0)\), \(T'_1=\psi(T)\); 0.122 s; ring ops `add=3060,sub=20,mul=11024,inv=20,smul=3000` |
| (2) | Integer \(Z'(Y)=225\sum_{\rm supp}\chi\,U'^{P+s_P}\lambda'^{E+s_E}(\lambda'^{-1})^{s_E}\) then reduce mod \((27,\tilde g)\); 18-node interpolation + undo + late \(/9\) | \((18,9,0)\) | \(Z'\): degree **40** (bound 42), max coefficient **6,505,291,147,874,093,204,196,826,278,768,600** (113 bits), \(\|U'\|_1=46,\|\lambda'\|_1=36,\|\lambda'^{-1}\|_1=42\), certified \(U_Z=65,547,858,612,632,406,510,145,960,654,405,632,000\) (126 bits). Interpolation degree **16**, raw low \([(9,0,0),(9,0,0)]\), undone \([(9,0,0),(0,0,0)]\), divided mod 3 \([(1,0,0),(0,0,0)]\). |
| (3) | Auxiliary-prime discrete-log/cyclic-phase CRT on new base reps | \((18,9,0)\) | threshold \(42+6+2=50\); **20 primes** \(53,59,\dots,149\); product 131 bits \(>2U_Z\) (127 bits); 860 X-points, 3876 power/log entries, 516,000 outer-term lookups; CRT matches every coefficient of \(Z'\) exactly; 1.781 s |
| (4) | Exact cyclotomic shell Fourier factor + exact cyclic orthogonality/CRT | \((18,9,0)\) | shell \(\Phi_{80}\) remainder constant \(1200=80\cdot15\), all nonconstant terms \(0\); Cartesian frequency tuples reported **12,339,200** (factorized); charged root-collapse steps **2,689,064** (exact orthogonality closed form); 0.706 s |
| (5) | Certified rational damping / precision with direct box enumeration and exact rational tail bound | \((18,9,0)\) | box \(R=2\), counts \(J=0..4=[1,4,4,0,4]\); exact orthogonality over \(b=0..79\) collapses \(T_{\rm box}=15\); \(P_f\in\{60,64,68\}\); tail bounds \(2.198415\times10^{-73}\), \(1.049555\times10^{-76}\), \(7.870514\times10^{-80}\) (exact rationals 34.5–35.2 k bits num/den); Taylor lower bound \(K=120\), Machin \(\pi\) terms 12 (width \(2.15\times10^{-18}\)); global rounded error bound \(2.86\times10^{-69}<1/4\), mismatches 0; 0.305 s |

Reconciliation: all five in \(R'\) equal \((18,9,0)\), all five map under \(\phi\) to the C11-04 value \((0,9,0)\), and the final canonical low coefficients in both presentations are
\[
H_{\rm can}\bmod3=[(1,0,0),(0,0,0)]=1\in\mathbb F_{27}[t]/(t^2).
\]
Note on method (5): C11-04 used `mpmath` interval arithmetic at `dps=120`; this audit uses only exact `fractions.Fraction` rational enclosures. The exact box orthogonality \(T_{\rm box}=15\) plus the rigorous rational tail bound gives a deterministic precision charge with no floating retries; the resulting upper bound is far smaller than \(1/4\) (and different from C11-04's \(6.11\times10^{-45}\) only because of analytic constants/series choice, not a discrepancy).

---

## 3. Separately changing arbitrary lifts; equality only where reduction proves it

The script runs five lift-variation experiments (**TOY**) and records where equality holds and where it does not.

### 3.1 L1 — change the ring-polynomial lift \(\tilde g\mapsto\tilde g+3h\) (same residue problem)

For \(h\in\{(0,0,0),(1,0,0),(0,1,0),(0,0,1),(1,1,1)\}\), the new ring \(R_h=(\mathbb Z/27\mathbb Z)[Y]/(\tilde g+3h)\) is still unramified \(\mathrm{GR}(27,3)\); Hensel lifting the same residue root \(\bar\alpha\) takes 2 steps each time and yields roots
\[
(1,10,24),\ (19,25,18),\ (16,25,0),\ (22,13,9),\ (19,25,24).
\]
Transporting the fixture via the corresponding root-lift isomorphism always gives \(T'=(18,9,0)\) and \(\phi_h(T')=(0,9,0)\). **PROVEN**: this is a ring isomorphism, and \(T=9X\in 9R\) depends only on the residue map mod 3. **Not claimed/not equal**: the raw integer polynomial \(Z(Y)\) for different \(h\) changes; equality is asserted only after reduction modulo \((27,\tilde g+3h)\) and transport by \(\phi_h\).

### 3.2 L2 — coherent \(p\)-multiple lifts of \(a\) and nodes

For five \(\delta\in\mathbb Z^3\), replacing \(a'\mapsto a'+3\delta\) and \(\lambda^{*\prime}\mapsto\lambda^{*\prime}+3\delta\) inside the same residue class leaves the full node result exactly \((18,9,0)\). Shifting all 18 node lifts by \(3\delta_i\) and \(a'\) by \(3e_0\) leaves interpolation low coefficients \([(9,0,0),(9,0,0)]\), undone \([(9,0,0),(0,0,0)]\) and recovered mod-3 \([(1,0,0),(0,0,0)]\) unchanged. **PROVEN/TOY**: each node value is \(225\cdot(\cdots)\); a \(3\)-multiple perturbation changes it by a multiple of \(225\cdot3=27\cdot25=0\pmod{27}\), and in interpolation the node values are multiples of \(9\) while denominator inverses change by \(3\)-multiples, so low coefficients change by \(27\)-multiples; the quotient mod 3 sees only residues.

### 3.3 L3 — integer representative lifts in \(Z'(Y)\)

Changing the scalar representative \(225\) to \(9\) or \(-18\) (all congruent to \(9\pmod{27}\)) gives \(Z_{225}=25 Z_9\), \(Z_{-18}\ne Z_9\), so the **raw integer polynomials differ**. Their reductions mod \((27,\tilde g)\) are all \((18,9,0)\), and late quotient scalings are \((225/9,-18/9,9/9)\equiv(25,-2,1)\equiv1\pmod3\), giving the same recovered mod-3 coefficients. Adding \(27\) to one coordinate of \(U'(\lambda^{*\prime})\) changes \(Z'\)'s raw height from 113 to 120 bits while its reduction remains \((18,9,0)\). **Thus equality is demanded only after reduction modulo \((27,\tilde g)\) (and the quotient mod 3), not at the level of integer representatives.**

### 3.4 L4 — \(p^2\)-level node-value tampering (not a coherent lift)

Add \((9,0,0)\) to node 0's value in \(R'\) (node 0 is not \(\lambda^*\) at index 2). The tampered value has the **same reduction mod 3** (both are \((0,0,0)\)) and the full node value at \(\lambda^{*\prime}\) is unchanged at \((18,9,0)\). But interpolation/undo now gives undone \([(0,18,9),(9,0,9)]\) and recovered mod-3 \([(0,2,1),(1,0,1)]\), mismatching the correct \([(1,0,0),(0,0,0)]\) on **2/2 coefficients**. This is precisely `lifting.tex`'s warning: the lifted precision mod \(p^{e+1}\) is not immaterial to the quotient; the only equality reduction proves here is at the level of the node value's reduction mod 3, **not** for the divided final coefficients.

### 3.5 L5 — inconsistent redundant-shell lift (violates shared-lift rule)

Changing the redundant shell class \(J=2\) (weight 4) to an independent lift \(U_B=U_A+3t\) while keeping weight 11 on \(U_A\) (same construction as the C11-04 control) changes the full node value from \((0,9,0)\) to \((9,0,18)\) and changes the recovered mod-3 coefficient at \(t^1\) from \((0,0,0)\) to \((1,0,0)\) (**1/2 mismatch**). **No equality is proved or expected**: residue data mod 3 agree, but the quotient mod 3 depends on the higher lift and the shared-lift hypothesis is violated.

---

## 4. Controls

| Control | Construction | Outcome |
|---|---|---|
| **A1 wrong root lift (partial Hensel)** | Stop after the first Newton step: \(y_{\rm partial}=(10,10,15)\) has \(\tilde g(y_{\rm partial})=(9,9,18)\ne0\pmod{27}\), though \(y_{\rm partial}\equiv\bar\alpha\pmod3\). | **STOP at first noncommuting control square:** \(\phi_{\rm bad}(\tilde g(Y))=(9,9,18)\ne(0,0,0)=\phi_{\rm bad}(0)\). Two representations of \(Y^3\) in \(R'\) map to \((0,12,19)\) and \((18,3,1)\), differing by \((9,9,18)\). Notably, naive basis conversion of \(T=9X\) with \(y_{\rm partial}\) still returns \((18,9,0)\) (because \(9\psi(X)\) depends only on \(\psi\) mod 3), so the full-node test alone would miss this defective lift; the square check catches it. |
| **A2 wrong residue root (conjugate)** | Use \(\bar\alpha^3=\bar X^2=(0,0,1)\ne\bar\alpha\), Hensel-lift to a genuine root \(y_\sigma=(21,21,1)\) of \(\tilde g\), build the valid isomorphism \(\phi_\sigma\). | Faithful conjugate transport gives \(T'_\sigma=\psi_\sigma(9X)=(18,9,18)\ne(18,9,0)\); \(\phi_\sigma(T'_\sigma)=(0,9,0)\) under its own map. Its reduced coefficients are still \([(1,0,0),(0,0,0)]\) because the scalar \(1\) is invariant under residue-field automorphisms. Thus the **full transported node** catches a wrong residue identification, while the final scalar coefficient alone does not. |
| **B early division by nine** | In \(R'\), divide raw shifted low coefficients \([(9,0,0),(9,0,0)]\) by 9 and reduce mod 3 before the \(U_{\rm sh}^{-1}\) series undo. | Recovers \([(1,0,0),(1,0,0)]\) vs correct \([(1,0,0),(0,0,0)]\): **1/2 coefficients wrong**. Early divide-before-undo fails as required. |
| **B honest fixture-specific note** | In this reduced fixture *all* node values happen to be multiples of 9, so dividing node values by 9 before interpolation and then multiplying by \(U_{\rm sh}^{-1}\bmod3\) accidentally reproduces the answer. | This is a finite-fixture accident, not a general license. Example 7.1 in \((\mathbb Z/9\mathbb Z)[t]\): \(3+t^2\) has low coefficient \(3\) divisible by 3 but node value at \(t=1\) equal to \(4\not\equiv0\pmod3\); early node division is undefined in general. |

---

## 5. Cost accounting and precision charge

### 5.1 Root lifting and basis conversion (measured, TOY)

| Stage | Operation count | Time |
|---|---|---|
| Residue minimal polynomial / irreducibility / basis checks | exact \(\mathbb F_3\) polynomial arithmetic; 2 roots checks; determinant check | <0.001 s |
| Hensel root lift | 2 Newton updates; ring ops `add=22,sub=4,mul=38,inv=2,smul=0` (includes evaluations and inversions) | 0.000968 s |
| Basis matrix build + inverse mod 27 | 3×3 Gauss–Jordan: 42 scalar mults, 24 subs, 3 inversions, 0 swaps | 0.000219 s + build |
| Transport \(a,\lambda^*,18\) nodes via \(M^{-1}\) | 20 applications: 180 scalar mults, 120 adds | 0.000575 s |

### 5.2 Five evaluations in \(R'\) and comparison with original C11-04

| Quantity | Original \(R\) (C11-04) | Transported \(R'\) |
|---|---|---|
| Ring / presentation | \(X^3+2X^2+1\), lower \([1,0,2]\) | \(Y^3+2Y^2+2Y+2\), lower \([2,2,2]\), \(\bar Y=\bar X+1\) |
| Full node \(T\) at \(\lambda^*\) | \((0,9,0)\) | \((18,9,0)=\psi(T)\); \(\phi(T')=(0,9,0)\) |
| Final reduced low coefficients | \([(1,0,0),(0,0,0)]\) | \([(1,0,0),(0,0,0)]\) |
| \(Z\) degree / max coeff bits / cert \(U_Z\) bits | 33 / 43 / 50 | **40 / 113 / 126** |
| Base degrees sum / threshold | \(2+1+2=5\) / 49 | \(2+2+2=6\) / **50** |
| Auxiliary primes | 9 (\(53\ldots89\)) | **20** (\(53\ldots149\)) |
| CRT modulus bits | 56 | **131** |
| X-point evaluations / table entries | 387 / 1261 | **860 / 3876** |
| Direct outer support lookups (factorized) | 11,610 | **516,000** |
| Fourier Cartesian tuples reported | 4,006,400 | **12,339,200** |
| Fourier root-collapse steps charged | 852,200 | **2,689,064** |
| Damping precision / error bound | `mpmath` dps 120; \(6.11\times10^{-45}\) | exact rational Taylor \(K=120\), Machin 12; **\(2.86\times10^{-69}\)**; no floating retries |
| Evaluation times (this script, TOY) | — | (1) 0.122 s, (2) Z 0.013 s + interp 0.043 s, (3) 1.781 s, (4) 0.706 s, (5) 0.305 s |
| Peak tracemalloc memory | 1.155 MiB (C11 run) | 2.101 MiB |
| Total runtime | 27.45 s (C11 `mpmath` run) | **4.011 s** (stdlib exact run) |

The changed representative coordinates inflate \(Z'\) (degree 33→40, height 43→113 bits) and therefore multiply auxiliary-prime and Fourier work (9→20 primes, 387→860 points, 4.01M→12.34M reported Cartesian tuples). This is a genuine cost of the presentation transport on this fixture, not a speedup; the C11-04 factorization remains toy-specific.

### 5.3 Precision charge

- **Shell factor:** exact \(\Phi_{80}\) cyclotomic reduction gives constant \(1200=80\cdot15\) and zero nonconstant remainder.
- **Box damping:** direct enumeration of \(25\) box points and exact cyclotomic orthogonality over \(b=0..79\) (640 cells checked) yields \(T_{\rm box}=15\) exactly; no floating trigonometric sums are needed.
- **Tail bound:** Machin formula \(\pi=16\arctan(1/5)-4\arctan(1/239)\), 12 alternating terms, exact rational interval width \(2.147\times10^{-18}\); \(e^{-\pi P_f}\) bounded below by a 120-term positive Taylor partial sum with exact rational arithmetic. The resulting exact rational tail bounds have ~34.5–35.2 k-bit numerators/denominators, yielding global rounded error bound \(2.862336\times10^{-69}<1/4\) and 0 mismatches. No precision retries occurred; the charged precision is exact-rational, not floating-point.

---

## 6. Stopping rule, limits, and non-claims

1. **Stop on the first noncommuting square.** All 31 named main-path squares commute: ring relations, Hensel root/derivative, two-sided basis inverse, \(\phi\) homomorphism and reduction compatibility, \(\psi(X)\) root of \(\tilde f\), transport of \(a,\lambda^*\), nodes and \(U\), integer-\(Z\) reduction, interpolation low coefficients, undo, late division, auxiliary CRT, exact Fourier, damping orthogonality/error/rounding, and five-way reconciliation plus final reduced coefficients. The main path never invoked a stop.
2. **Controls and stops.** The partial Hensel root lift intentionally triggers the first noncommuting control square \(\phi_{\rm bad}(\tilde g(Y))\ne0\); it demonstrates why a shared-representation bug can be invisible to a single ring's five-way agreement (and even to the single \(p^2\)-torsion node tuple) without a homomorphism/basis square.
3. **What is proven vs toy.** PROVEN: Hensel root lifting gives an isomorphic unramified ring; the basis matrix inverse defines mutually inverse ring homomorphisms; \(9R\) transport depends only on the residue map; coherent \(p\)-multiple lifts perturb node values by multiples of \(225\cdot3=27\) and preserve the reduced quotient; reduction modulo \((27,\tilde g)\) commutes with root-lift isomorphism. TOY: all numerical counts, five-way outputs, lift-variation outcomes, controls and cost measurements on the single C11-04 reduced fixture. No CONJECTURE is used.
4. **Scope limits.** This audit uses the same reduced, decoupled Section-8-style C11-04 fixture (two shell levels \(A=2,B=5,h=1,m=4\), rational shell weights \(c=(1,0,1/3,0,2/3)\), finite outer box, synthetic \(P,E\), factorized shell/outer exponents, no Tate degeneration/elliptic net/branch polynomial/full §8 evaluator). It does not test coupled shell labels, actual Tate units, larger characteristics, other moduli, or the full Zhang pipeline. It uses only deterministic standard-library Python and exact arithmetic/rational enclosures.
5. **No algorithm claim.** No \(O(n^{1/3})\), practical-ECDLP, generic-curve, subexhaustive, speedup, or leading-constant claim is made. The audit found no shared-representation bug in the C11-04 fixture under the transported presentation and the tested lift variations.

---

## 7. Reproducibility

From `workspace` in a standard shell with UTF-8 output:

```text
python -u c12_lift_transport_toy.py > c12_lift_transport_output.txt
```

The script is deterministic (no randomness, no timing-dependent choices, no third-party imports), creates no files and modifies no existing files. Recorded run in `c12_lift_transport_output.txt`: **31/31 main squares commute, 9/9 controls OK, 0 unexpected**, final **STOPPING VERDICT: PASS (TOY)**, runtime **4.011 s**, tracemalloc peak **2.101 MiB**.
