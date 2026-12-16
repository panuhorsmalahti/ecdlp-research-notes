# C11-29 — Exact cancellation through finite-order affine actions (orders 3, 4, 6)

**Date:** 16 Dec 2026  
**Track:** Galactic / EC evaluator; cheap follow-up to C10-E19.  
**Sources used:** `CODEX_NEXT_IDEAS_11.md` C11-29; `C10_GAUSSIAN_INVOLUTION_OPTION.md` and `c10_gaussian_involution_toy.py/output`; Zhang official TeX in `temp/opencode/zhang_tex\` (`gaussian.tex`, `windows.tex`, `arithmetic.tex`, `shells.tex`); `RESEARCH_LOG.md` §§330, 367.  
**Deliverables:** `C11_FINITE_ORDER_CANCELLATION_OPTION.md` (this note), `c11_finite_order_cancellation_toy.py`, `c11_finite_order_cancellation_output.txt`. No existing file was modified.  
**Run:** deterministic exact script, **3.993 s** on this machine (saved transcript, all exact decisions rational; `mpmath` 70-digit controls included).  
**Evidence labels:** **PROOF** = exact algebra; **TOY** = exact rational/integer computation on small valid-form fixtures/counters; **SURROGATE** = valid-form small block with explicitly chosen toy parameters, not an actual curve/evaluator run. No \(O(n^{1/3})\), practical-ECDLP, leading-constant, or evaluator-integration claim is made.

---

## 0. Bottom line

| Question | Result | Evidence / status |
|---|---|---|
| Is the finite-order orbit-multiplier criterion exact? | **Yes.** If \(\phi(z)=Uz+t\) is a lattice bijection of finite order \(m\), preserves the real Gaussian \(G\) and the amplitude up to a constant character, and \(P(\phi(z))-P(z)\equiv c\pmod1\) with \(e(c+\theta)\ne1\), then \(S=e(c+\theta)S\), hence \(S=0\). | **PROOF** §1; exact rational checks and 70-digit residuals `~1e-71` on invariant finite supports. |
| Can orders 3, 4, 6 occur for integral binary quadratic forms? | **Yes, with structural restrictions.** Square/Gaussian form \(I\) has integral \(\mathrm{Aut}\cong D_4\) of order 8 (two order-4 rotations); hexagonal/Eisenstein \([[2,1],[1,2]]\) has \(\mathrm{Aut}\cong D_6\) of order 12 (two order-3, two order-6). For 2D \(U_6\), \(\det(I-U_6)=1\), so **every** integral shift \(t\) has an integral fixed lattice point: a global constant phase difference must have \(c=0\) (nontrivial multiplier impossible in 2D). For \(U_3\), \(2/3\) of shifts are fixed-point-free; for \(U_4\), \(1/2\). A genuine order-6 example is 3D mixed \(\mathrm{diag}(U_3,-1)\) with all orbits of size 6. | **PROOF + TOY** §2.1–2.3; exact coset counts \(1/3,1/2,1\) and orbit certificates. |
| Exact rotations and conjugacy checks? | **Yes.** \(U_4=\begin{pmatrix}0&-1\\1&0\end{pmatrix}\), \(U_6=\begin{pmatrix}0&-1\\1&1\end{pmatrix}\), \(U_3=U_6^2=\begin{pmatrix}-1&-1\\1&0\end{pmatrix}\); \(U^\top A U=A\), \(\det=1\). \(S_{\rm sq}=\mathrm{diag}(1,-1)\) conjugates \(U_4\leftrightarrow U_4^{-1}\); \(S_{\rm swap}=\begin{pmatrix}0&1\\1&0\end{pmatrix}\) preserves \(A_{\rm hex}\) and conjugates \(U_6,U_3\) to their inverses. Shell lattice form \(A_{\rm shell}=\begin{pmatrix}5&-2\\-2&1\end{pmatrix}=P^\top P\), \(P=\begin{pmatrix}1&0\\-2&1\end{pmatrix}\), is integrally equivalent to \(I\), with conjugated order-4 rotation \(U_L=P^{-1}U_4P=\begin{pmatrix}2&-1\\5&-2\end{pmatrix}\). | **PROOF + TOY** §2.1; exact integer verification. |
| Synthetic exact cancellations with nontrivial orbit multiplier? | **Yes.** H3: order 3, center \((1/3,1/3)\), multiplier \(e(1/3)\); S4: order 4, center \((1/2,1/2)\), multiplier \(e(1/4)\); M6: 3D order 6, center \((1/3,1/3,1/2)\), multiplier \(e(5/6)\). Invariant finite supports: 5 orbits of size 3 (15 pts), 1 orbit of size 4 (4 pts), 1/5 orbits of size 6 (6/30 pts). Exact orbit certificates `bad=0`; numeric residuals `4.4e-72` to `1.0e-72`. | **TOY** §2.3–2.4; exact orbit pairing. All controls nonzero: trivial multiplier `0.37–0.83`, broken metric `0.11` (H3), broken interval `2.3e-4` to `5.5e-4`, shifted domain `0.12–0.29`, M6 broken `4.77e-5`. |
| Do actual C10-E19 fixture frequency families yield new cancellation from orders 3/4/6? | **No: 0 groups, 0% L1 weight in F1, F2 (with its real interval), F3.** F1: `4` order-4 candidates, all `t=0`, origin fixed, `0/6,144` groups, `0%`. F2: full integral `Aut(G)` order **9,216** = \(D_6\times B_3\times D_4\times C_2\); order-3/4/6 candidates `5,440` (`3:26, 4:2176, 6:3238`); integral shifts `1,856` (`8/26, 1088/2176, 760/3238`); interval \(k\ge0\) invariant for **0/1,856**; `0/331,776` groups, `0%`. F3: \(GL_1(\mathbb Z)=\{\pm1\}\) has no order-3/4/6 matrices; adds `0/96` beyond C10's involution. | **TOY exact detector** §3. |
| What happens in F2 if the amplitude interval is dropped? | **50% groups / 38.742589% L1 weight vanish** (`165,888/331,776`, \(t_f\in\{1,3\}\)); 56 order-4 candidates pass with remainder **1/2** (an order-2 character, not primitive order-4). This is the **same** selection rule and weight as C10-E19's involution control `global_neg`, is **not new**, and is destroyed by the actual interval \(k\ge0\). | **TOY control** §3.2; exact literal loop + weights. |
| Small §8/hexagonal blocks with affine intervals and shifted centers? | **Positive toy fractions:** H3 (hexagonal, order 3, triangle half-line intervals, shifted center): **48/72 = 66.6667%** groups, **36.602540%** L1-weight, **720/1,080 = 66.6667%** inner terms eliminated. G4 (§6 shell lattice, disc \(-4\), order 4, shifted center \((1/2,3/2)\), affine interval box): **3/4 = 75%** groups, **43.364770%** weight, **12/16 = 75%** inner terms eliminated. Controls all nonzero and detector rejects broken metric/interval. | **SURROGATE TOY** §4; not evaluator integration. |
| Fixed point and generic metrics? | **Yes, obstructions verified.** A fixed lattice point in the support forces the multiplier to be trivial for any global polynomial phase difference. F1 (homogeneous, `t=0`), H3 fixed-origin control (`0/72` groups), and 2D order-6 (`100%` shifts have integral fixed point) all obey this. Generic rational binary metrics have \(|\mathrm{Aut}|=2\) or \(4\), all elements order \(\le2\); a block-generic perturbation of F2 has block candidate group order 128 with **0** order-3/4/6 candidates. | **PROOF + TOY** §1.4, §2.1, §3. |
| Cost / stopping rule | **Cheap exact checks; no actual saving; stopping rule triggered.** Displayed preprocessing is shared only when the same metric recurs across groups; actual fixtures find nothing beyond synthetic/valid-form blocks or the already-known C10 involution/interval-dropped case. No \(O(n^{1/3})\)/ECDLP claim. | **Cost accounting** §5. |

**Verdict.** The finite-order orbit-character theorem is exact and gives clean synthetic cancellations with primitive multipliers \(e(1/3),e(1/4),e(5/6)\), and our detector confirms the structural fixed-point and generic-metric obstructions. However, on the actual C10-E19 fixture metrics/frequency families, non-involutive finite-order actions eliminate **zero** genuine groups (F1 `0%`, F2 with real interval `0%`, F3 `0%` beyond C10's involution); the only non-zero actual-fixture number is the interval-dropped F2 control (`50%` groups, `38.742589%` weight), which uses remainder `1/2` (order-2 character) and is identical to the already-known involution control and invalid under the true amplitude. Positive non-involutive cancellations appear only in explicitly constructed valid-form surrogate blocks with shifted centers and chosen frequency weights. Stop this route as a leading-constant/practical evaluator lever; retain the exact theorem/detector only as a symbolic safety or special-block micro-check.

---

## 1. Exact formalization

### 1.1 Sum, notation, and relation to the source hypothesis

Consider
\[
  S=\sum_{z\in\mathbb Z^s} e^{-\pi G(z)}\,e(P(z))\,A(z),\qquad e(t)=\exp(2\pi i t),
\tag{1.1}
\]
with:
* `G(z) = z^T A z + b^T z + c` a real rational quadratic with \(A=A^T\succ0\) (the Gaussian metric/exponent);
* `P(z)` a rational quadratic phase (degree \(\le2\) in all evaluator occurrences);
* `A(z)` a bounded amplitude: product of integral-affine interval indicators, finite table cutoffs/weights, and optional parity/character signs \(e(\theta)\). Its support is denoted \(D=\mathrm{supp}(A)\).

**Notation note on \(Q(\phi(z))-Q(z)\equiv c\pmod1\).** In the C11-29 hypothesis and in `gaussian.tex`/`arithmetic.tex`, the letter \(Q\) is used for the phase inside \(e(Q)\) while the real Gaussian damping is written separately; C10-E19 split the exponent into real \(G\) and rational phase \(P\). We follow C10-E19:
* real Gaussian factor must be preserved **exactly**: \(G(\phi(z))=G(z)\);
* the modular constant shift lives in the phase/amplitude:
  \(P(\phi(z))-P(z)\equiv \Delta\pmod1\) and \(A(\phi(z))=e(\theta)A(z)\) on the invariant support.

If one instead literally interprets \(G(\phi)-G\equiv c\pmod1\) for the real Gaussian polynomial, then for a finite-order lattice action \(G(\phi^m(z))=G(z)\) forces \(m c=0\) as an ordinary real constant; because the equality \(G(\phi^m)=G\) is exact, the constant difference \(G(\phi)-G\) must be \(0\). In all our examples the real Gaussian difference is checked to be the zero polynomial (`Q(phi)=Q: True`). If the combined complex exponent is written \(Q_{\mathbb C}=G-2iP\), then its real part is exactly invariant and the imaginary/phase part supplies \(e(\Delta)=e^{2\pi i\Delta}\).

For amplitude characters: in the finite Fourier sums of `arithmetic.tex` (2.24), \(A\) is a \(0/1\) interval product (\(\theta=0\)); in pre-Fourier/parity form (2.18)/(2.20), parity signs contribute \(e(\theta)=(-1)^{\sigma(\phi(z))-\sigma(z)}\) with constant \(\theta\) or are folded into \(P\). Tables require the multiset of cutoffs/entries to be invariant (C10 §2.2).

### 1.2 Finite-order orbit-character theorem (PROOF)

Let \(\phi(z)=Uz+t\) with \(U\in GL_s(\mathbb Z)\), \(t\in\mathbb Z^s\), so \(\phi\) is a bijection of \(\mathbb Z^s\). Suppose:

1. **(Finite order \(m\))** \(\phi^m=\mathrm{id}\): \(U^m=I\) and \((I+U+\cdots+U^{m-1})t=0\).
2. **(Gaussian invariance)** \(G(\phi(z))=G(z)\) for all \(z\in\mathbb Z^s\). Equivalently \(U^\top A U=A\), and the unique shift solving the linear term equation
   \[
   2A\,t=U^{-\top}b-b \qquad\Longleftrightarrow\qquad 2U^\top A t=b-U^\top b
   \tag{1.2}
   \]
   is integral and satisfies the constant-term equality (the latter follows from finite order once quadratic and linear terms match: \(G(\phi)-G\) is constant, and composing \(m\) times gives \(m\cdot\text{const}=0\)).
3. **(Amplitude/domain character)** The support \(D\) is invariant, and there is a constant \(\theta\in\mathbb R\) such that
   \[
   A(\phi(z))=e(\theta)A(z)\quad\text{for }z\in D.
   \tag{1.3}
   \]
   For interval/table amplitudes \(\theta=0\); for parity amplitude \(\theta=(\sigma(\phi)-\sigma)/2\bmod1\) when this is constant on \(D\); on a finite union of orbits it may be orbit-dependent provided each orbit satisfies the orbitwise condition below.
4. **(Constant orbit multiplier)** There is a constant \(\Delta\in\mathbb Q\) with
   \[
   P(\phi(z))-P(z)\equiv \Delta\pmod1\qquad\text{for all }z\in D
   \tag{1.4}
   \]
   (symbolically, exact integer-valued difference criterion (1.6) on a full-dimensional domain; explicit support check on thin tables/parity cosets).

Then changing variables \(z\mapsto\phi(z)\) in (1.1) (bijection of \(\mathbb Z^s\), invariant support),
\[
  S=\sum_{z\in\mathbb Z^s}e^{-\pi G(\phi(z))}e(P(\phi(z)))A(\phi(z))
   =e^{2\pi i(\Delta+\theta)}\sum_{z\in\mathbb Z^s}e^{-\pi G(z)}e(P(z))A(z)
   =\lambda S,
\tag{1.5}
\]
where \(\lambda=e(\Delta+\theta)\). If \(\lambda\ne1\), then \(S=0\).

**Finite-order and orbit form.** Applying \(\phi^m=\mathrm{id}\) to (1.4)–(1.3) gives \(m\Delta\in\mathbb Z\) (and \(m\theta\in\mathbb Z\) if (1.3) holds on all of \(D\) with full orbits), hence \(\lambda^m=1\) automatically. For an orbit \(\mathcal O=\{z,\phi z,\ldots,\phi^{d-1}z\}\) of size \(d\mid m\), the terms sum to
\[
  \mathrm{term}(z)\sum_{j=0}^{d-1}\lambda^j
  =\mathrm{term}(z)\frac{1-\lambda^d}{1-\lambda}
  =\begin{cases}
    d\,\mathrm{term}(z),&\lambda=1,\\
    0,&\lambda\ne1\ \text{and}\ \lambda^d=1,\\
    \dfrac{1-\lambda^d}{1-\lambda}\mathrm{term}(z)\ne0,&\lambda^d\ne1.
   \end{cases}
\tag{1.6}
\]
The third case cannot occur on a nonempty orbit satisfying (1.4) and \(\phi^d=\mathrm{id}\) (unless the amplitude vanishes on that orbit): it would require \(d\Delta\equiv0\pmod1\). Thus:
* a **fixed point** \(z^*=\phi(z^*)\in D\) has \(d=1\), forcing \(\Delta+\theta\equiv0\pmod1\) and hence \(\lambda=1\): no nontrivial constant phase multiplier is possible;
* if the action is fixed-point-free and every orbit size \(d\) is divisible by the order of \(\lambda\), all full orbits cancel;
* if the support has orbits of smaller size than the order of \(\lambda\), those orbits cannot be non-empty; the finite support must be a union of orbits on which \(\lambda^d=1\);
* on a restricted finite support, \(\Delta\) may vary by orbit as long as each orbit's own multiplier \(\lambda_o\ne1\) and \(\lambda_o^{d_o}=1\) (orbit-character condition).

This includes the involution case \(m=2,\Delta=1/2\) of C10-E19, and also amplitude-sign cancellation (\(\lambda=-1\) with \(\Delta=0,\theta=1/2\)).

### 1.3 Exact phase remainder test and finite supports

For a rational quadratic in the monomial basis
\(R(z)=c+\sum_i \ell_i z_i+\sum_i q_{ii}z_i^2+\sum_{i<j}q_{ij}z_iz_j\), we use the exact finite-difference criterion from C10 §1.3:
\[
  R(z)\equiv r\pmod1\ \forall z\in\mathbb Z^s
  \iff q_{ij}\in\mathbb Z\ (i<j),\quad 2q_{ii}\in\mathbb Z,\quad
  \ell_i+q_{ii}\in\mathbb Z\ \forall i,
\tag{1.7}
\]
with \(r=c\bmod1\) in \([0,1)\). The detector requires the remainder \(r\) to exist and to be non-zero; for a finite-order candidate it also asserts \(m r\equiv0\pmod1\). This avoids wrong monomial-mod-1 tests on integer-valued quadratics such as \(z(z-1)/2\). All vanishing decisions in the script use exact `Fraction` arithmetic through this criterion; no floating-point phase rounding is used.

**Finite support vs infinite lattice.** On an invariant finite support (e.g. half-line triangle \(T_{-1}\) or square box) the exact orbit certificate checks:
* every point maps inside the set and orbits close;
* `G(phi(z)) == G(z)` as exact rationals along every orbit;
* the per-step phase increment (including parity) is the same non-zero \(c\pmod1\) at every orbit point;
* orbit length \(L\) satisfies \(L c\in\mathbb Z\) and no fixed point occurs.

When the amplitude is \(1\) on all of \(\mathbb Z^s\), the theorem applies to the absolutely convergent series since \(A\succ0\); for numeric verification we use invariant growing domains such as \(T_{-R}\), \(T_{-R}\times[0,2)\) or the symmetric square box: each is a union of complete orbits, so its finite sum is exactly zero for every \(R\), with no truncation boundary term (the Gaussian tail is outside the domain and separate). The 70-digit controls then agree within working precision. On thin supports (a single parity slice or a table cutoff) criterion (1.7) is sufficient but not necessary; the script uses exact finite orbit pairing there.

### 1.4 Fixed lattice point and affine shift cosets (PROOF + TOY)

For a positive-definite quadratic Gaussian, the centre/shift equation is (1.2). Let \(I-U\) be nonsingular on a rotation block (true for \(U_3,U_4,U_6\); none has eigenvalue 1). An integral shift \(t\) has an integral fixed lattice point \(z^*\in\mathbb Z^2\) iff \(z^*=(I-U)^{-1}t\in\mathbb Z^2\), i.e. iff \(t\in(I-U)\mathbb Z^2\), a sublattice of index \(|\det(I-U)|\). Exact enumeration in the script gives:

| Rotation | \(\det(I-U)\) | index | integral-fixed shifts (fraction) | fixed-point-free shifts (fraction) | consequence |
|---|---:|---:|---:|---:|---|
| \(U_3\) (order 3, hex) | 3 | 3 | \(3/9=1/3\) | \(2/3\) | triangle-centre affine actions exist (e.g. centre \((1/3,1/3)\)) |
| \(U_4\) (order 4, square) | 2 | 2 | \(2/4=1/2\) | \(1/2\) | square-centre affine action exists (e.g. centre \((1/2,1/2)\)) |
| \(U_6\) (order 6, hex) | 1 | 1 | \(1/1=1\) | \(0\) | **every** integral shift has an integral fixed point; global nontrivial constant multiplier impossible in 2D |

All affine orders equal the matrix order for every tested \(t\) (`all affine orders: True`). This proves the C11-29 obstruction sentence for 2D order 6 and quantifies it for orders 3 and 4. In higher dimension, an order-6 lattice action with no eigenvalue 1 must involve a \(\Phi_3\) block (rank 2, fixed-coset index 3) and possibly a \(\Phi_2=-1\) block (rank 1, shift centre \(1/2\)); \(\Phi_6\) alone is the 2D \(U_6\) case with fixed lattice points. This yields our 3D order-6 example below.

For homogeneous centred problems \(G(z)=z^\top A z\) (`b=0`), (1.2) gives \(t=0\) for every metric automorphism, so the origin \(z=0\) is fixed; then for any global quadratic \(P\) with \(P(\phi)-P\equiv\Delta\pmod1\), evaluating at \(0\) gives \(\Delta=0\). Hence **centered positive-definite problems have trivial orbit multiplier for every affine automorphism fixing the centre** (F1, and the fixed-origin H3 control, are exact instances: 0 vanishing groups).

---

## 2. Exact rotations, affine actions, conjugacy, and synthetic tests

### 2.1 Binary quadratic forms and exact automorphism groups (TOY, full enumeration)

We enumerate all \(U\in GL_2(\mathbb Z)\) with \(U^\top A U=A\) exactly by lattice-vector bounds from \(A^{-1}\): \(v^\top A v=q\Rightarrow |v_i|\le\sqrt{q(A^{-1})_{ii}}\). Results from the saved transcript:

| Binary form \(A\) | class / discriminant | \(|Aut(A)|\) | order distribution | order-3/6 count | order-4 count |
|---|---|---:|---|---:|---:|
| \(I=\begin{pmatrix}1&0\\0&1\end{pmatrix}\) | square/Gaussian, disc \(-4\) | 8 | \(\{1:1,2:5,4:2\}\) | 0 | 2 |
| \(\begin{pmatrix}2&1\\1&2\end{pmatrix}=2(x^2+xy+y^2)\) | hexagonal/Eisenstein, disc \(-3\) | 12 | \(\{1:1,2:7,3:2,6:2\}\) | 4 | 0 |
| \(\begin{pmatrix}2&-1\\-1&2\end{pmatrix}\) | hexagonal/Eisenstein, disc \(-3\) | 12 | \(\{1:1,2:7,3:2,6:2\}\) | 4 | 0 |
| \(\begin{pmatrix}5&-2\\-2&1\end{pmatrix}\) | shell lattice, disc \(-4\) (equiv. \(I\)) | 8 | \(\{1:1,2:5,4:2\}\) | 0 | 2 |
| \(\mathrm{diag}(1,2)\) | generic diagonal | 4 | \(\{1:1,2:3\}\) | 0 | 0 |
| \(\begin{pmatrix}2&1/2\\1/2&2\end{pmatrix}\) | generic rational | 4 | \(\{1:1,2:3\}\) | 0 | 0 |
| \(\begin{pmatrix}3&1\\1&2\end{pmatrix}\) | generic rational | 4 | \(\{1:1,2:3\}\) | 0 | 0 |
| \(\begin{pmatrix}2&1/3\\1/3&3\end{pmatrix}\) | generic rational | 2 | \(\{1:1,2:1\}\) | 0 | 0 |

Notes:
* The §6 shell lattice \(L_B\) of `shells.tex` Lemma 6.1 has Gram \(G=2B\begin{pmatrix}B&-A\\-A&1\end{pmatrix}\). For \(A=2,B=5\), its primitive quadratic form is \(5x^2-4xy+y^2=x^2+(y-2x)^2\), discriminant \(-4\): **square/Gaussian class**, with order-4 rotations. The hexagonal 6-fold symmetry is *not* the generic shell-lattice symmetry; it appears in F2's parity-substituted block \(\{u,z_L\}\) (form \(A_2=2(u^2-u z_L+z_L^2)\), disc \(-3\)).
* Generic rational binary forms have only involutions (\(\pm I\), or the four sign changes for diagonal forms); no order 3/4/6 elements exist. A block-generic rational perturbation of F2 (generic hex block \(\begin{pmatrix}8/3&-1\\-1&3/2\end{pmatrix}\) with \(|Aut|=2\), plus six distinct 1-D coefficients) has block-diagonal candidate group order \((2)\cdot 2^6=128\), every element of order \(\le2\), so the order-3/4/6 detector has zero candidates.

Explicit matrices and conjugacy (all exact):
\[
 U_4=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad
 U_6=\begin{pmatrix}0&-1\\1&1\end{pmatrix},\quad
 U_3=U_6^2=\begin{pmatrix}-1&-1\\1&0\end{pmatrix},\quad
 U_6^3=-I,\quad U_3^2=U_3^{-1}=U_6^4.
\]
* \(U_4^\top I U_4=I\), order 4; \(U_6^\top A_{\rm hex}U_6=A_{\rm hex}\), order 6; \(U_3^\top A_{\rm hex}U_3=A_{\rm hex}\), order 3; all \(\det=1\).
* \(S_{\rm sq}=\mathrm{diag}(1,-1)\) preserves \(I\) and satisfies \(S_{\rm sq}U_4S_{\rm sq}=U_4^{-1}\).
* \(S_{\rm swap}=\begin{pmatrix}0&1\\1&0\end{pmatrix}\) preserves \(A_{\rm hex}=\begin{pmatrix}2&1\\1&2\end{pmatrix}\) and satisfies \(S_{\rm swap}U_6S_{\rm swap}=U_6^{-1}\), \(S_{\rm swap}U_3S_{\rm swap}=U_3^{-1}\).
* Shell lattice: \(y=Px\), \(P=\begin{pmatrix}1&0\\-2&1\end{pmatrix}\), \(P^{-1}=\begin{pmatrix}1&0\\2&1\end{pmatrix}\); \(P^{-\top}A_{\rm shell}P^{-1}=I\) with \(A_{\rm shell}=\begin{pmatrix}5&-2\\-2&1\end{pmatrix}\) (actual §6 Gram is \(10A_{\rm shell}=2B\begin{pmatrix}B&-A\\-A&1\end{pmatrix}\) for \(A=2,B=5\), a positive scalar multiple with identical automorphism group). \(U_L=P^{-1}U_4P=\begin{pmatrix}2&-1\\5&-2\end{pmatrix}\) has order 4 and preserves \(A_{\rm shell}\).
* Affine conjugacy preserves orders/fixed-point structure; the inverse action has multiplier \(\lambda^{-1}\) (e.g. \(e(1/3)\leftrightarrow e(2/3)\)).

Affine shift / fixed-point coset results are in §1.4. An example of affine conjugacy: \(S_{\rm swap}\) maps the order-3 action \((U_3,t=(1,0))\) to \((U_3^{-1},S_{\rm swap}t=(0,1))\), maps the centre \((1/3,1/3)\) to itself, and conjugates the character \(e(1/3)\) to \(e(2/3)\).

### 2.2 Explicit exact cancellations H3, S4, M6

All three have integral \(U,t\), exact \(G(\phi(z))=G(z)\), exact constant phase remainder \(c\ne0\), and exact finite orbit certificates. In every case the fixed point (centre) is non-integral, so no fixed lattice point obstructs.

| Example | \(s\), order, \(U\) | \(t\) | centre \(c=(I-U)^{-1}t\) | invariant Gaussian \(G(z)=(z-c)^\top A(z-c)\) | phase \(P(z)\) | exact \(P(\phi)-P\) | remainder \(c\) / multiplier |
|---|---|---|---|---|---|---|---:|
| **H3** (hex/Eisenstein) | \(s=2,m=3\), \(U_3=\begin{pmatrix}-1&-1\\1&0\end{pmatrix}\) | \((1,0)\) | \((1/3,1/3)\) | \(A_{\rm hex}=\begin{pmatrix}2&1\\1&2\end{pmatrix}\): \(G=2z_1^2+2z_1z_2+2z_2^2-2z_1-2z_2+\tfrac23\) | \(\frac13 z_1+\frac23 z_2\) | \(-z_2+\tfrac13\) | \(1/3\), \(e(1/3)\) |
| **S4** (square/Gaussian) | \(s=2,m=4\), \(U_4=\begin{pmatrix}0&-1\\1&0\end{pmatrix}\) | \((1,0)\) | \((1/2,1/2)\) | \(A=I\): \(G=z_1^2+z_2^2-z_1-z_2+\tfrac12\) | \(\frac12z_1z_2+\frac14z_1+\frac34z_2\) | \(z_1-z_1z_2-z_2+\tfrac14\) | \(1/4\), \(e(1/4)\) |
| **M6** (3D mixed \(\Phi_3\oplus\Phi_2\)) | \(s=3,m=6\), \(U_6^{(3)}=\mathrm{diag}(U_3,-1)=\begin{pmatrix}-1&-1&0\\1&0&0\\0&0&-1\end{pmatrix}\) | \((1,0,1)\) | \((1/3,1/3,1/2)\) | \(A_6=\mathrm{diag}(A_{\rm hex},2)\) | \(\frac13z_1+\frac23z_2+\frac12z_3\) | \(-z_1-z_2+\tfrac56\) | \(5/6\), \(e(5/6)\) |

For M6, \(\phi^6=\mathrm{id}\) while \(\phi^3\) is the involution \((z_1,z_2,z_3)\mapsto(z_1,z_2,1-z_3)\); all points have orbit size 6 in the tested box (`order6 orbit size counts {6: 39}`), no fixed point exists, and \(e(5/6)\) is a primitive 6th root. This is the minimal mixed construction because a pure 2D \(U_6\) always has a fixed lattice point (§1.4).

Invariant finite supports and exact certificates:

| Example | invariant support | points | orbit sizes | per-step increment | cert | numeric \(\lvert\sum\rvert\) |
|---|---|---:|---|---|---|---:|
| H3 | triangle \(T_{-1}=\{z_1\ge-1,z_2\ge-1,z_1+z_2\le2\}\) (3 half-line intervals) | 15 | \(\{3:5\}\) | \(1/3\) | bad 0, ok | `6.507e-72` |
| S4 | square box \([0,2)^2\) in \(z\) coordinates (2 finite intervals) | 4 | \(\{4:1\}\) | \(1/4\) | bad 0, ok | `4.444e-72` |
| M6 | \(T_0=\{z_1\ge0,z_2\ge0,z_1+z_2\le1\}\times\{0,1\}\subset[0,2)\) (4 half-line/interval constraints) | 6 | \(\{6:1\}\) | \(5/6\) | bad 0, ok | `1.020e-72` |
| M6 | \(T_{-1}\times\{0,1\}\) | 30 | \(\{6:5\}\) | \(5/6\) | bad 0, ok | `1.020e-72` |

The half-line triangle constraints transform cyclically under \(\phi\): for \(T_a\), the three constraints \(z_1\ge a\), \(z_2\ge a\), \(-z_1-z_2\ge a-1\) map to \(z_2\ge a\), \(-z_1-z_2\ge a-1\), \(z_1\ge a\); interval canonicalization confirms exact multiset invariance (`interval product invariant=True`). The S4 box constraints \(0\le z_1,z_2<2\) map to \(1-z_2\in[0,2)\) and \(z_1\in[0,2)\), exact matching via reflection around \(1/2\).

### 2.3 Orbit-character sums and non-primitive multipliers

The script prints the exact condition \(1+\lambda+\cdots+\lambda^{d-1}=0\iff\lambda\ne1,\ \lambda^d=1\) for representative \((m,c)\), \(\lambda=e(c)\):
* \(m=3\), \(c=1/3,2/3\): zero only at \(d=3\); \(d=1,2\) nonzero.
* \(m=4\), \(c=1/4\): zero only at \(d=4\); \(c=1/2\): zero at \(d=2,4\), nonzero at \(d=1,3\).
* \(m=6\), \(c=1/6,5/6\): zero only at \(d=6\); \(c=1/3\): zero at \(d=3,6\), nonzero at \(d=1,2,4,5\).

This distinction matters for the fixtures: a remainder \(1/2\) on an order-4 matrix (as in F2 below) is an **order-2 character**, not a primitive order-4 multiplier; a primitive order-4 cancellation would have remainder \(1/4\) or \(3/4\).

### 2.4 Synthetic nonzero controls (TOY, 70-digit mpmath)

| Example / control | what is broken | detector result | numeric \(\lvert\sum\rvert\) |
|---|---|---|---:|
| H3 trivial multiplier \(P=0\) on \(T_{-1}\) | trivial phase multiplier | rem 0, not vanishing | `0.370127` |
| H3 broken metric \(A_b=\begin{pmatrix}2&1/2\\1/2&2\end{pmatrix}\) centred at \(c_3\) | `Q(phi)=Q` false; \(Aut(A_b)\) order 4, only involutions | `gauss_metric_not_invariant` | `1.142345e-01` |
| H3 broken interval \(z_2\ge0\) (10 pts) | interval product not invariant | `interval_invariant=False` | `2.295362e-04` |
| H3 shifted box \(z_1\in[1,3), z_2\in[0,2)\) (4 pts) | shifted domain not mapping under \(\phi\) | `interval_invariant=False` | `1.230297e-01` |
| S4 trivial \(P=0\) on square | trivial multiplier | rem 0 | `0.831518` |
| S4 broken interval \([0,3)\times[0,2)\) (6 pts) | interval not invariant | `invariant=False` | `5.490022e-04` |
| S4 shifted interval \([1,3)\times[0,2)\) (4 pts) | shifted domain / centre mismatch | `invariant=False` | `2.945351e-01` |
| M6 trivial \(P=0\) on 30 pts | trivial multiplier | rem 0 | `0.153884` |
| M6 broken interval (\(z_2\ge0\) and \(z_3=0\) slice; 10 pts) | breaks both \(\phi\) and subgroup \(\phi^3\) | `invariant=False` | `4.771590e-05` |

An instructive failed control: breaking only the \(z_3\) interval of M6 to \([0,3)\) still leaves triangles invariant under the order-3 subgroup \(U_3\) (each fixed-\(z_3\) triangle cancels with increment \(1/3\)), and breaking only the triangle while keeping \(z_3\in\{0,1\}\) leaves pairs invariant under \(\phi^3\) (increment \(1/2\)); both still vanish numerically. The chosen M6 control breaks both subgroups and is genuinely non-zero. This reinforces that sub-actions can independently cancel a sum even when a larger action's domain is not invariant; a detector must return a sufficient certificate, not infer non-vanishing from a failed candidate.

---

## 3. Detector on the actual C10-E19 fixtures

The generic detector (`analyze_finite_order`) works for arbitrary integral \(U\) (not only signed permutations): exact order check, \(U^\top A U=A\), exact solve of \(2U^\top A t=b-U^\top b\), integrality of \(t\), exact \(G(\phi)-G=0\), exact affine order, exact canonical interval/table invariance, and exact phase remainder via (1.7). Frequency families use the integer `PhaseFamily` congruence checker generalized from C10 to test "constant remainder non-zero" (not only half).

### 3.1 F1 — ordinary-theta digit family (\(s=3\), C10-E19 fixture)

* `G = diag(1,1,2/3)` (from \(J_0=v^2+w^2\) with \(P_f=2,m_0=1\), and \(J_1=z^2\) with \(m_1=2\)); homogeneous `b=0`.
* Blocks: \(D_4\) on \((v,w)\) order 8 times sign on \(z\) order 2: full \(|\mathrm{Aut}(G)|=16\), order distribution \(\{1:1,2:11,4:4\}\). There are **4** order-3/4/6 candidates, all order 4, and **0** order 3 or 6.
* All four have exact `t=0` integral, `affine_order_ok`, `G invariant`; phase bases `[E_theta, J0, J1]`, denominators `[4,32,48]`, frequency grid `4*32*48 = 6,144` groups, total outer L1 weight `6.254410e+03`.
* Literal exact phase tests over all `4 x 6,144 = 24,576` candidate-group pairs give **0** non-zero-constant-remainder passes; every candidate has `origin_zero` (`D_k(0)=0`), and because \(t=0\) the origin is fixed, forcing remainder 0.
* **Vanishing groups: `0/6,144 (0.0000%)`; L1-weight fraction `0.000000%`.**
* Broken/generic metric control `diag(1,3/2,2/3)`: block-diagonal candidate group order \(2^3=8\), all involutions; order-3/4/6 candidates `0`; vanishing `0`.

### 3.2 F2 — first-difference quotient digit family (\(s=8\), C10-E19 fixture)

Actual Gaussian metric from `G = (2/3)J_0 + J_1 + 2J_2` with odd-\(L\) parity substitution \(v_L=1+2u-z_L\):
* quadratic blocks: \(\{u,z_L\}\) hex block \(\begin{pmatrix}8/3&-4/3\\-4/3&8/3\end{pmatrix}\) (disc \(-3\), \(A_2\)-type), 3-dimensional equal block \(\{w_L,vw_0,ww_0\}\) with coefficient \(2/3\) (\(B_3\), order 48), \(\{vw_1,ww_1\}\) with coefficient 1 (\(D_4\), order 8), and \(\{z_w\}\) coefficient 2 (\(C_2\)).
* linear term `b=(8/3,0,-4/3,0,0,0,0,0)` (constant `2/3`), so shifts can be integral nonzero in the hex block.
* Full integral \(\mathrm{Aut}(G)\cong D_6\times B_3\times D_4\times C_2\), order \(12\cdot48\cdot8\cdot2=\mathbf{9,216}\). Exact order distribution:
  \[
  \{1:1,\ 2:1919,\ 3:26,\ 4:2176,\ 6:3238,\ 12:1856\}.
  \]
  Order-3/4/6 candidates: **5,440** (`order 3: 26, order 4: 2176, order 6: 3238`).
* Exact affine-shift solve (using block support of \(b\) and local inverse; cross-checked against generic 8D analyzer and exact composition): integral \(t\) counts by order: **3: 8/26, 4: 1088/2176, 6: 760/3238; total 1,856**. Only integral \(t\) values in hex coordinates \((u,z_L)\) occur: `(0,0)` and `(-1,0)`. All 1,856 satisfy exact \(G(\phi)=G\) (`bad=0`).
* **Actual slope interval \(k=w-3l\ge0\)**: vector `(-3,-3,-6,1,2,5,10,25)`, const `-3`, half-line. Exact canonical interval invariance under all 1,856 integral-\(t\) candidates: **0/1,856** (all rejected at amplitude). Hence with the real amplitude:
  **vanishing groups = `0/331,776 (0.0000%)`; L1-weight fraction = `0.000000%`.**
* **Interval-dropped control (non-invariant amplitude negative control):** for all 1,856 integral-\(t\) candidates, the three shell differences vanish (\(D_{J_0}=D_{J_1}=D_{J_2}=0\); U preserves each shell block); only \(D_E\) matters. Candidates passing a nonzero constant remainder for some \(t_f\): `tf=1: 56`, `tf=3: 56`, remainder exactly `1/2` (order-2 character; all are order-4 matrices, two \((t_f,D_E)\) profiles, both with \(t=(-1,0,\ldots,0)\)). Literal loop over all `4*72*48*24=331,776` frequency groups:
  \[
  \text{vanishing groups}=165,888/331,776=\mathbf{50.0000\%},\qquad
  \text{L1-weight fraction}=\mathbf{38.742589\%},
  \]
  with all vanishing groups having \(t_f\in\{1,3\}\). Total outer L1 weight `6.230945e+03`.
  This reproduces **exactly** C10-E19's interval-dropped involution control (same 50% groups, same 38.742589% weight, same \(t_f\)-odd rule, remainder \(1/2\)): it is **not a new order-4 character**, and the true interval kills every candidate. (Note the 56 passing candidates include order-4 matrices whose action on the frequency family factors through an order-2 character; the primitive-order-4 test would require remainder \(1/4\) or \(3/4\), and none occurs.)
* Broken/generic metric control: generic hex block \(\begin{pmatrix}8/3&-1\\-1&3/2\end{pmatrix}\) has \(|Aut|=2\), orders \(\{1:1,2:1\}\); with six distinct 1-D coefficients the block-diagonal candidate group has order \(2\cdot2^6=128\), all elements order \(\le2\): order-3/4/6 candidates **0**, vanishing `0/331,776 (0%)`.

### 3.3 F3 — `windows.tex` smoothed endpoint family (\(s=1\), C10-E19 fixture)

In dimension 1, \(GL_1(\mathbb Z)=\{\pm1\}\) has orders \(\{1:1,2:1\}\); there are **no** order-3/4/6 matrix candidates. The C10 involution \(\phi(z)=1-z\) baseline is recomputed exactly here: `6/96` groups (`6.2500%`, \(X=x\), \(j\in\{-8,0\}\), all \(k=0,1,2\)), L1-weight **15.623935%**. Order-3/4/6 adds **0/96 groups (0.0000%)**, **0.000000%** weight beyond C10's already-paired involution groups.

### 3.4 Fixture summary

| Fixture | \(s\) | \(|Aut(G)|\) | order-3/4/6 candidates | integral \(t\) | amplitude/interval invariant | phase-passing candidate groups | vanishing groups (with real amplitude) | L1-weight fraction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| F1 ordinary theta | 3 | 16 | 4 (all order 4) | 4 (`t=0`) | none (no intervals) | 0 / 24,576 | **0 / 6,144** | **0.000000%** |
| F2 first-difference + \(k\ge0\) | 8 | 9,216 | 5,440 (26/2,176/3,238) | 1,856 (8/1,088/760) | **0 / 1,856** | rejected before phase | **0 / 331,776** | **0.000000%** |
| F2 interval-dropped control | 8 | 9,216 | 5,440 | 1,856 | control (invalid amplitude) | 56 order-4 candidates, \(t_f\in\{1,3\}\), rem \(1/2\) | 165,888 / 331,776 (50%) | 38.742589% (control only) |
| F3 smoothed endpoint | 1 | 2 | 0 | — | — | 0 | C10 involution 6/96 already; **new 0** | C10 involution 15.623935%; **new 0%** |

---

## 4. Small §8/hexagonal valid-form blocks with affine intervals and shifted centers (SURROGATE TOY)

These blocks are **valid-form small surrogates**, not actual curve/evaluator instances: their Gaussian, phase, intervals, shifted centers and outer frequency weights are chosen explicitly and checked exactly. They show that the order-3/4/6 mechanism can cancel a positive fraction of frequency groups/terms when a shift is fixed-point-free and the amplitude/domain is exactly invariant, and that the detector correctly rejects broken controls.

### 4.1 H3: hexagonal/Eisenstein order-3 block (shifted center, triangle half-line intervals, frequency family)

* Metric \(A_{\rm hex}=\begin{pmatrix}2&1\\1&2\end{pmatrix}\), centre \(c_3=(1/3,1/3)\), \(U_3=\begin{pmatrix}-1&-1\\1&0\end{pmatrix}\), \(t=(1,0)\); \(Q_3(z)=(z-c_3)^\top A_{\rm hex}(z-c_3)\) exactly \(\phi\)-invariant.
* Invariant integer-valued quadratic \(J_0=3Q_3\) (`D J0 = 0`, used as a table-type phase basis). Integer-valued character numerator
  \[
  E_0(z)=-3\tfrac{z_1(z_1-1)}2-3\tfrac{z_2(z_2-1)}2-3z_1z_2-2z_1-z_2,
  \]
  with exact difference \(D(E_0)=E_0(\phi)-E_0\) satisfying
  \[
  \tfrac13D(E_0)\equiv \tfrac13\pmod1,\qquad
  \tfrac23D(E_0)\equiv \tfrac23\pmod1,\qquad
  0\equiv0.
  \]
  Thus for frequency `tf=1` the multiplier is \(e(1/3)\), for `tf=2` it is \(e(2/3)\), and `tf=0` is trivial.
* Amplitude intervals: triangle \(T_{-1}=\{z_1\ge-1,z_2\ge-1,z_1+z_2\le2\}\) (3 half-lines; 15 points, 5 orbits of size 3; exact product invariant). Frequency grid: `tf in {0,1,2}`, `b0 in {0,...,23}` with phase \(P_{t_f,b_0}=\frac{t_f}{3}E_0+\frac{b_0}{24}J_0\); `72` groups. Outer L1 weights use a toy auxiliary DFT of `[1,2,3]` over period 3 (`magnitudes [2.0, 0.57735, 0.57735]`, sum `3.154701`) and table weights `(1,0,1)`, \(m_0=2\), \(L_0=24\), \(P_f=2\) (`L1=65.946756`, total L1 weight `208.042268`).
* Exact detector result: **48/72 groups vanish (`66.6667%`)** (all `tf=1,2`, all `b0`), **L1-weight fraction `36.602540%`**. Inner-term fraction: each group has 15 points, so **720/1,080 = 66.6667%** term evaluations eliminated; weighted cost proxy saved `36.602540%` (cost = outer weight × inner points; inner points constant here so equals weight fraction).
* Exact finite sums over the 15-point triangle: `tf=0` magnitudes `0.368747...0.370127` (nonzero); `tf=1` max `1.365e-71`; `tf=2` max `1.489e-71`. Exact orbit certificates for `tf=1,b0=0` (5 orbits size 3, increment `1/3`, bad 0) and `tf=2,b0=0` (increment `2/3`, bad 0).
* Controls: trivial multiplier `tf=0,b0=1`: remainder 0, reason `trivial_orbit_multiplier`, `|sum|=0.369432`; broken interval \(z_2\ge0\) (10 pts): interval invariant false, detector rejects, `|sum|=2.295362e-04`; broken metric \(A_b=\begin{pmatrix}2&1/2\\1/2&2\end{pmatrix}\): \(|Aut|=4\) orders `{1:1,2:3}`, detector `gauss_metric_not_invariant`, `|sum|=1.142345e-01`; shifted box \(z_1\in[1,3),z_2\in[0,2)\) (4 pts): invariant false, `|sum|=1.230297e-01`; fixed-origin control \(G=z^\top A_{\rm hex}z\), \(t=0\), hexagon \(R=2\) invariant domain: `t=(0,0)`, interval invariant true, phase remainder 0, vanishing false; **0/72 groups vanish** (fixed lattice point origin forces trivial multiplier).

### 4.2 G4: §6 shell-lattice Gaussian block (disc \(-4\), order 4, shifted center, affine interval box)

* Shell-lattice primitive form \(A_{\rm shell}=\begin{pmatrix}5&-2\\-2&1\end{pmatrix}=P^\top P\) with \(P=\begin{pmatrix}1&0\\-2&1\end{pmatrix}\) (actual §6 Gram \(10A_{\rm shell}\)). Exact \(Aut(A_{\rm shell})\cong D_4\), order 8, two order-4 rotations; conjugated rotation \(U_L=P^{-1}U_4P=\begin{pmatrix}2&-1\\5&-2\end{pmatrix}\) (order 4, preserves \(A_{\rm shell}\)).
* Shifted centre in shell coordinates: \(c=(1/2,3/2)\), \(t=(I-U_L)c=(1,2)\) integral; fixed point non-integral (fixed-point-free shift class), \(Q_{4x}(z)=(z-c)^\top A_{\rm shell}(z-c)\) exactly invariant. Phase
  \[
  P_{4x}(x)=\tfrac12 y_1y_2+\tfrac14 y_1+\tfrac34 y_2\Big|_{y=Px}
   =-x_1^2+\tfrac12x_1x_2-\tfrac54x_1+\tfrac34x_2,
  \]
  with exact difference \(P_{4x}(\phi)-P_{4x}\) terms \(\{1/4,\ 3x_1,\ 2x_1^2,\ -x_1x_2,\ -x_2\}\) and remainder `1/4`.
* Affine interval amplitude in \(y=Px\) coordinates: \(y_1\in[0,2)\), \(y_2\in[0,2)\), i.e. two integral-affine constraints \(x_1\in[0,2)\), \(x_2-2x_1\in[0,2)\); support 4 points \(\{(0,0),(0,1),(1,2),(1,3)\}\) (one 4-orbit); exact product invariant true (reflections \(y_1\mapsto1-y_2\), \(y_2\mapsto y_1\) around \(1/2\)).
* Frequency family `f=0,1,2,3` with \(P_f=f\,P_{4x}\), remainder \(f/4\) (`0,1/4,1/2,3/4`): `f=1,2,3` all have nonzero multiplier and vanish; `f=0` trivial. **3/4 groups vanish (`75.0000%`)**; **L1-weight fraction `43.364770%`** with toy period-4 DFT weights from values `[1,2,3,4]` (magnitudes `[2.5, 0.707107, 0.5, 0.707107]`, sum `4.414214`); inner terms: `12/16 = 75.0000%` eliminated; weighted cost proxy saved `43.364770%`.
* Numeric: `f=0` `|sum|=0.831518`; `f=1,2,3` max `4.794e-71`; exact orbit certificate `f=1`: 1 orbit size 4, increment `1/4`, bad 0.
* Controls: trivial `f=0`: remainder 0, reason `trivial_orbit_multiplier`, `|sum|=0.831518`; broken interval \(y_1\in[0,3)\) (6 pts): invariant false, `|sum(f=1)|=5.490022e-04`; shifted interval \(y_1\in[1,3)\) (4 pts): invariant false, `|sum(f=1)|=2.945351e-01`; broken metric \(A_b=\begin{pmatrix}5&-2\\-2&2\end{pmatrix}\) plus tilt \(x_1/2\): `metric_inv=False`, reason `gauss_metric_not_invariant`, `|sum(f=1)|=7.507748e-02`.

**Scope reminder.** H3 and G4 are exact valid-form toy blocks with chosen small weights; they are **not** actual evaluator integration, not actual curve instances, and the weighted fractions depend on the chosen toy auxiliary/table DFT weights. They demonstrate the mechanism and the detector, not a leading-constant or practical ECDLP improvement.

---

## 5. Cost accounting, false-cancellation risks, and stopping rule

### 5.1 What the detector costs

Per **distinct metric** (shared across frequency groups only if the same metric recurs):
1. **Candidate automorphism enumeration.** Exact integral enumeration for binary blocks from \(A^{-1}\) bounds: \(O(\#\text{vectors of norms }A_{00},A_{11})\) plus pairings; block product size \(\prod_b|\mathrm{Aut}(A_b)|\). Measured: F2 full block product 9,216 combinations and order distribution in **0.607 s**; F1 16 in \(<0.01\) s; F3 \(GL_1\) trivial. For a generic rational binary form it is 2–4 candidates; for F2's generic block perturbation, 128 all-involutive block candidates and zero order-3/4/6 candidates.
2. **Exact integral conjugacy/order checks.** Matrix powers \(U^k\) (\(k\le m\)) and \(U^\top A U=A\) exact; for block-diagonal metrics order is computed as \(\mathrm{lcm}\) of block orders, avoiding repeated \(s\times s\) powers. Per candidate \(O(m s^3)\) field ops generically; sparse blocks are cheaper.
3. **Affine-shift solving.** Solve \(2U^\top A t=b-U^\top b\) over \(\mathbb Q\); one exact inverse/factorization of \(A\) per metric, then per candidate \(O(s^2)\) (here \(O(1)\) hex-block local solve because \(b\) is block-supported). Measured on F2: 5,440 candidates solved, **0.099 s**; 1,856 integral \(t\); exact \(G(\phi)=G\) composition check over all 1,856 in **0.554 s**.
4. **Domain/amplitude preservation.** Canonicalize each integral-affine interval indicator once; transform each under \(\phi\) and compare canonical multisets exactly (works for half-lines, finite intervals, reflection, nonprimitive vectors). Measured F2: 1,856 candidates tested in **0.185 s**; 0 invariant. This cheap test alone kills all F2 actual-interval candidates before phase work.
5. **Phase comparison.** For each eligible candidate, compose each base phase polynomial with \(\phi\) (\(O(s^2)\) terms per quadratic base), precompute integer numerator matrix and common denominator `Den`; per frequency group test four integer congruences on cross/square/linear coefficients plus non-zero constant numerator. Measured F2: all 1,856 candidates \(\times 4\) bases in **1.135 s**; only 56 candidates / two profiles pass (without interval); literal enumeration of all 331,776 groups for the passing profiles in **1.152 s**. No numerical precision is allocated for exact phase decisions.
6. **Shared preprocessing.** Automorphism enumeration and `A^{-1}` are paid once per distinct metric, justified only because F1/F2/F3 reuse the same metric across all 6,144/331,776/96 frequency groups. If a new metric appeared per group, the 9,216-candidate enumeration/order/solve costs would have to be paid per group and would be prohibitive; we do not assume sharing across distinct metrics.

**Savings condition.** If a fraction \(f_w\) of group evaluation weight vanishes and the exact symbolic check costs \(C_{\rm check}\) per group, the net per-group change is
\[
  \Delta C = f_w\,C_{\rm eval} - C_{\rm check}
\tag{5.1}
\]
(up to shared preprocessing). For genuine F1/F2/F3 groups \(f_w=0\), so \(C_{\rm check}>0\) is pure overhead. For the interval-dropped F2 control \(f_w=0.3874\), but the amplitude is wrong (the actual interval must be present), so that is not a valid saving. Only the toy H3/G4 blocks have positive \(f_w\) under their chosen frequency weights; no actual evaluator instance or generic metric exhibits it.

### 5.2 False-cancellation / false-negative risks (all guarded in the script)

1. **Dropping intervals/amplitude (F2):** ignoring \(k\ge0\) gives 50% vanishing groups / 38.742589% weight (with the already-known order-2 remainder \(1/2\)); the real interval leaves 0 invariant candidates. The amplitude must be included after Fourier expansion, not inferred from the Gaussian/phase.
2. **Fixed lattice point obstruction:** if \(\phi\) fixes a lattice point \(z^*\) in the support, any global constant phase difference has \(c=0\) (F1 homogeneous, H3 fixed origin, every 2D order-6 shift). Such candidates must be rejected as trivial at the phase test; no amplitude-independent "symmetry" can override it when \(z^*\) is in the support.
3. **Nonprimitive characters:** order-4 matrices can carry an order-2 remaining character (`rem=1/2` in F2), which is not a new primitive order-4 mechanism. Check the remainder against the exact orbit-character table \(m c\in\mathbb Z\), and report the multiplier order.
4. **Subgroup cancellation despite broken full domain:** M6 controls show that breaking only one factor of a product domain may leave a subgroup (order-3 triangles or the order-2 \(\phi^3\) pair) invariant and still cancel; a nonzero numeric sum requires breaking all relevant subgroup symmetries. Conversely, a failed candidate does not prove nonzero; only a nonzero numeric control does.
5. **Generic rational metrics:** binary generic forms have only orders 2 (or order-4 for square class, order-3/6 for hexagonal class); in higher dimension distinct generic coefficients/sign blocks leave only order-2 (or at most sign-flip) groups, so order-3/4/6 candidate counts drop to zero. Do not expect finite-order \(\ge3\) symmetry in generic rational metrics.
6. **Wrong modulo-1 test / restricted supports:** check integer-valued quadratic coefficients via (1.7), not monomial coefficients mod 1; thin support/phases may satisfy the identity only on an orbit subset (our exact orbit certificate checks pointwise increments and lengths instead).
7. **Exact vs numeric:** exact rational orbit certificates are the vanishing proof; 70-digit mpmath values only confirm no implementation mistake. Truncation must be on invariant sets; analytic smoothing/truncation errors are separate from exact algebraic cancellation.

### 5.3 Stopping rule (TRIGGERED)

The detector finds **nothing beyond synthetic/valid-form blocks or already-known paired examples**:
* F1 actual: 0/6,144 groups, 0% weight (origin/fixed-point obstruction);
* F2 actual with real interval: 0/331,776 groups, 0% weight (all 1,856 integral-\(t\) candidates fail the interval; the 5,440 order-3/4/6 candidates include no interval-invariant one);
* F3 actual: 0 new groups/weight beyond C10's 6/96 involution already paired;
* F2 interval-dropped positive number (50% / 38.742589%) is the same order-2/involution control as C10-E19 and is invalid with the real amplitude;
* only synthetic H3/G4 valid-form blocks with chosen shifted centers and toy frequency weights give positive non-involutive cancellations.

Therefore **stop this direction as a leading-cost or practical evaluator improvement**. The exact finite-order theorem and symbolic detector remain valid as a safety/no-false-cancel check or a special-block micro-optimisation. No \(O(n^{1/3})\), practical ECDLP, or leading-constant claim is made.

---

## 6. Reproduction and file list

* `c11_finite_order_cancellation_toy.py` — deterministic self-contained script; run `python c11_finite_order_cancellation_toy.py` (3.993 s on this machine; transcript saved).
* `c11_finite_order_cancellation_output.txt` — full transcript: exact matrices/orders/conjugacy, coset counts, exact orbit certificates, 70-digit controls, F1/F2/F3 detector counts, F2 interval-dropped literal 331,776-group control, H3/G4 surrogate block fractions and controls, stage timings and runtime.
* `C11_FINITE_ORDER_CANCELLATION_OPTION.md` — this report.

No existing file was modified. All vanishing/cancellation decisions are exact rational integer-valued-polynomial checks; numeric controls use `mpmath` at 70 digits. The script is deterministic in all arithmetic decisions (wall-clock timing line varies slightly between runs). No \(O(n^{1/3})\), practical ECDLP, or evaluator-integration claim is made.
