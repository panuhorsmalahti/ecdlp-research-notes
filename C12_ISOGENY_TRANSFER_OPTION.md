# C12-09 — Transfer through a supplied rational isogeny without a new covariance formula

**Date:** 16 December 2026  
**Files (new only; no existing workspace file modified):**

- `C12_ISOGENY_TRANSFER_OPTION.md` (this note)
- `c12_isogeny_transfer_toy.py`
- `c12_isogeny_transfer_output.txt`

**Reproduction (from `workspace`):**

```text
python c12_isogeny_transfer_toy.py > c12_isogeny_transfer_output.txt
```

Recorded run on Python 3.13.14 (Windows, pure standard library): **internal runtime 0.270 s**, exit code 0, **3,593 assertions passed, 0 failed**. All mathematical content is deterministic; only the runtime line varies.

**Sources read.** `CODEX_NEXT_IDEAS_12.md` direction 09 (lines 121–130) and rules/published-baseline rules (lines 1–20, 115–120); published baseline repository `C:\dev\ecdlp-cm-matrix-gate-sqrt6`: `NOTE.md`, `README.md`, `verify_cm_matrix_gate.py`, `audit_independent.py`, `redteam.py` (targeted inspection for admissibility/net-base conventions). No Zhang TeX file was needed beyond the published `NOTE.md` statement, because the task is transfer of that theorem, not re-derivation of Zhang's pipeline.

**Scope warning (repeated in the script output).** The source theorem is **conditional on Zhang's unreviewed preprint framework** and the published `NOTE.md` hypotheses. This note proves only an elementary transport lemma and runs an exact finite-field toy. It makes **no** practical ECDLP claim, **no** \(O(n^{1/3})\) claim, **no** generic-curve claim, and **no all-CM claim**.

---

## 0. Bottom line

1. **Transfer works without any new covariance formula.** For a separable \(\mathbb F_p\)-rational isogeny \(f:E\to E'\) of degree \(\ell\) with \(\gcd(\ell,r)=1\), \(f\) is injective on \(E[r]\); the dual \(\hat f:E'\to E\) is \(\mathbb F_p\)-rational and satisfies \(\hat f\circ f=[\ell]_E\), \(f\circ\hat f=[\ell]_{E'}\). Since \([\ell]\) is an automorphism of \(r\)-torsion, the discrete logarithm in every order-\(r\) subgroup is preserved **forward** (\(f\)) and **returned** via \(\hat f\) (or normalized by \(\ell^{-1}\bmod r\)). No \(E'\)-gate, no conjugated endomorphism and no new covariance identity are used.
2. **Two small descending examples from both verified families, both with different target \(j\):**
   - **j=0 family:** \(E/\mathbb F_{43}:y^2=x^3+2\), \(\#E=52=4\cdot 13\), \(j(E)=0\), \(\beta=6\), \(\phi(x,y)=(6x,y)\), \(\pi=-7-6\phi\), \(T=-8-6\phi\), \(r=13\). Explicit rational 2-isogeny with kernel \(\{O,(9,0)\}\) to
     \[
       E'/\mathbb F_{43}: y^2=x^3+32x+1,\qquad j(E')=35\equiv 54000\pmod{43}\ne 0,8\;(=1728\bmod 43).
     \]
     The dual is \(\hat f=\iota\circ g\), where \(g:E'\to E'':y^2=x^3+42\) has kernel \(\{O,(25,0)\}\), and \(\iota(x,y)=(11x,27y)\) (\(c=22\), \(c^6=B/B''\)); \(\hat f\circ f=[2]\) on all 52 points and \(f\circ\hat f=[2]\) on all 52 points. With \(P=(4,18)\), \(Q=[2]P=(32,2)\): \(f(P)=(7,3)\), \(f(Q)=(22,1)\), \(\hat f(f(P))=(32,2)=[2]P\), \(\hat f(f(Q))=(15,25)=[2]Q\).
   - **j=1728 family:** \(E/\mathbb F_{229}:y^2=x^3+7x\), \(\#E=234=2\cdot 3^2\cdot 13\), \(j(E)=125\equiv1728\pmod{229}\), \(i=107\), \(\phi(x,y)=(-x,107y)\), \(\pi=-2+15\phi\), \(T=-3+15\phi\), \(r=13\). Explicit rational 3-isogeny with kernel \(\{O,(14,95),(14,134)\}\) to
     \[
       E'/\mathbb F_{229}: y^2=x^3+11x+57,\qquad j(E')=38\ne 0,125\;(=1728\bmod229).
     \]
     The dual is \(\hat f=\iota\circ g\), where \(g:E'\to E'':y^2=x^3+109x\) has kernel \(\{O,(187,42),(187,187)\}\), and \(\iota(x,y)=(51x,17y)\) (\(c=153\), \(c^4=A/A''\)); \(\hat f\circ f=[3]\) and \(f\circ\hat f=[3]\) on all 234 points. With \(P=(3,55)\), \(Q=[2]P=(167,90)\): \(f(P)=(108,147)\), \(f(Q)=(22,111)\), \(\hat f(f(P))=(62,12)=[3]P\), \(\hat f(f(Q))=(209,44)=[3]Q\).
3. **All requested checks pass in the toy.** On both examples: source family/ordinary/\(\phi\)/Frobenius orientation/\(T\) differential \(-1\)/\(T\) annihilates every rational point; odd-block and rank-4 admissibility (distinct \(x\), nonzero \(y\), all four \(W_t\) and six \(W_{\rm pair}\) fixed bases nonzero); exhaustive Vélu verification on every rational point and pair; forward kernel injection with zero nonzero subgroup element in the kernel; all 13 subgroup elements tested; discrete log preserved and returned for all \(12\) nonzero scalar multiples; wrong quadratic twist controls (same \(j\), opposite trace, no order-13 subgroup, zero subgroup images on twist, no \(\mathbb F_p\)-isogeny) stop at the unavailable rational path.
4. **Shared-degree kernel collision control fails as required** (\(p=13\), \(E:y^2=x^3+7x\), \(\#E=18\), \(r=\ell=3\)): kernel \(K_1=\langle P\rangle\) collapses \(O,P,2P\) all to \(O\); a different kernel \(K_2\ne\langle P\rangle\) is forward injective on \(\langle P\rangle\) (\(f_2(P)=(1,9), f_2(2P)=(1,4)\)) but its dual kernel is \(f_2(E[3])=\langle f_2(P)\rangle\), so the dual return sends both to \(O\) (equivalently \(\hat f_2\circ f_2=[3]=0\) on \(E[3]\)). Stop at uncontrolled kernel.
5. **Vélu formulas verified for \(\ell=2,3,5,7\)** on all points and kernels: main examples use \(\ell=2,3\); extra fixtures \(p=31,E:y^2=x^3+11,\#E=25=5^2\) test all 6 order-5 kernels (target \(j\)-multiset \(\{6{:}3,25{:}3\}\), 5 inert in \(\mathbb Z[\zeta_3]\), conductor-5 order, \(h=2\)) and \(p=43,E:y^2=x^3+3,\#E=49=7^2\) test all 8 order-7 kernels (target \(j\)-multiset \(\{0{:}2,3{:}3,5{:}3\}\): 2 \(\mathcal O_K\)-stable endomorphism kernels give \(j=0\), 6 non-stable give conductor-7 order, \(h=2\)). These two fixtures are formula-validation only because \(\ell\mid\#E\), so they have no coprime order-\(r\) subgroup.
6. **Verdict.** The conditional \(\sqrt6\) theorem transfers to every curve \(E'/\mathbb F_p\) equipped with an explicit \(\mathbb F_p\)-rational isogeny of degree \(\ell=\operatorname{poly}(\log p)\) (or a charged explicit path with composite degree \(\operatorname{poly}(\log p)\)) and \(\gcd(\ell,r)=1\) from a verified \(j=0\) or \(j=1728\) source \(E\). Transport overhead is \(\operatorname{poly}(\ell,\log p,\log r)\), hence \(\operatorname{poly}(\log p)\) for fixed \(\ell\), absorbed in \(D_*=2^{O(\sqrt n)}\); the leading constant \(\sqrt6\) and \(h_1\le d/2+O(1)\) are inherited unchanged. Stop at unavailable \(\mathbb F_p\)-rational path, uncontrolled kernel, or failed source admissibility/fallback. No generic or all-CM claim.

---

## 1. Conditional source theorem and transport lemma

### 1.1 Published source theorem (used as a black box, conditional on Zhang)

From `NOTE.md` (which is conditional on Zhang's Theorem 1.2 pipeline): for prime \(p>3\), an ordinary curve \(E/\mathbb F_p\) in one of the two verified families

\[
\begin{aligned}
\text{(F0)}\quad & p\equiv1\pmod3,\quad E:y^2=x^3+b,\ b\in\mathbb F_p^\times,\quad \operatorname{End}_{\mathbb F_p}(E)=\mathbb Z[\zeta_3],\\
\text{(F1728)}\quad & p\equiv1\pmod4,\quad E:y^2=x^3+ax,\ a\in\mathbb F_p^\times,\quad \operatorname{End}_{\mathbb F_p}(E)=\mathbb Z[i],
\end{aligned}
\]

with \(\phi(x,y)=(\beta x,y)\), \(\beta^2+\beta+1=0\) (respectively \(\phi(x,y)=(-x,iy)\), \(i^2=-1\)), Frobenius \(\pi=A+B\phi\) uniquely oriented by \(A+B\beta\equiv0\pmod p\) (resp. \(A+Bi\equiv0\pmod p\)) and \(T=\pi-1=(A-1)I+BJ\), has a separable matrix-gate annihilator with differential \((A-1)+B\beta=-1\) (resp. \(-1\)) and \(h_1\le d/2+O(1)\). Under the odd-block and admissibility hypotheses of `NOTE.md` §3.2, ECDLP in an odd prime-order \(r\) subgroup satisfies \(T\le L_p[1/2,\sqrt6]\), conditional on Zhang's framework. This note does **not** reprove that theorem or claim any part of Zhang's analytic machinery independently.

### 1.2 Transport lemma (elementary; no covariance formula)

**Lemma.** Let \(p\) be prime, \(E,E'/\mathbb F_p\) elliptic curves, and \(f:E\to E'\) a separable \(\mathbb F_p\)-rational isogeny of degree \(\ell\). Let \(r\ne p\) be prime with \(\gcd(\ell,r)=1\). Then:

1. \(f|_{E[r]}:E[r]\to E'[r]\) is an isomorphism of \(\mathbb F_p\)-groups; in particular injective.
2. If \(P,Q\in E(\mathbb F_p)\) satisfy \(\operatorname{ord}(P)=r\) and \(Q=[x]P\), then \(\operatorname{ord}(f(P))=r\), \(f(Q)=[x]f(P)\), and \(\log_{f(P)}f(Q)=x\).
3. The dual isogeny \(\hat f:E'\to E\) is \(\mathbb F_p\)-rational, has degree \(\ell\), satisfies \(\hat f\circ f=[\ell]_E\) and \(f\circ\hat f=[\ell]_{E'}\), and is injective on \(E'[r]\).
4. For any \(P',Q'\in E'(\mathbb F_p)\) with \(\operatorname{ord}(P')=r\), \(Q'=[x]P'\), put \(P_1=\hat f(P')\), \(Q_1=\hat f(Q')\). Then \(\operatorname{ord}(P_1)=r\) and \(Q_1=[x]P_1\); hence the source theorem on \(E\) applied to \((P_1,Q_1)\) returns the same \(x\).

**Proof.** (1) \(\ker f\) has order \(\ell\) (separable). If \(R\in E[r]\cap\ker f\), then \(\operatorname{ord}(R)\mid\gcd(r,\ell)=1\), so \(R=O\). Both \(E[r]\) and \(E'[r]\) have order \(r^2\), hence \(f|_{E[r]}\) is an isomorphism. (2) Immediate from the group homomorphism property and injectivity: \(f(P)\ne O\) because \(P\ne O\), and \(f(Q)=f([x]P)=[x]f(P)\). (3) The dual of an \(\mathbb F_p\)-rational isogeny is \(\mathbb F_p\)-rational; the composition identities are standard and \(f\circ\hat f=[\ell]_{E'}\), \(\hat f\circ f=[\ell]_E\). Since \(\gcd(\ell,r)=1\), \([\ell]\) is invertible on \(r\)-torsion; if \(\hat f(R')=O\) for \(R'\in E'[r]\), then \([\ell]R'=f(\hat f(R'))=O\), so \(R'=O\). (4) \(P_1=\hat f(P')\in E[r]\) is nonzero by injectivity of \(\hat f\) on \(E'[r]\); \(Q_1=\hat f([x]P')=[x]\hat f(P')=[x]P_1\). Apply the source theorem with the same scalar \(x\). No covariance formula on \(E'\) appears; only homomorphism, dual identity, and injectivity on \(r\)-torsion. \(\square\)

**Consequence for solving on an adjacent curve \(E'\):** given an instance \((P',Q')\) on \(E'\) with prime order \(r\) coprime to \(\ell\), map it by \(\hat f\) to \(E\), check source hypotheses on \((P_1,Q_1)\), and run the published theorem there. Conversely, starting on the verified \(E\), mapping by \(f\) produces an equivalent instance on \(E'\); the dual returns it. Both directions preserve \(x\) exactly.

---

## 2. Exactly which curves obtain conditional \(\sqrt6\), and what must be checked

### 2.1 Transported family

Define the **transported family** \(\mathcal T_r\) to consist of curves \(E'/\mathbb F_p\) for which there exist a verified source \(E/\mathbb F_p\) (in F0 or F1728) and an explicit chain of \(\mathbb F_p\)-rational separable isogenies

\[
E=E_0 \xrightarrow{f_1} E_1 \xrightarrow{f_2}\cdots\xrightarrow{f_m}E_m=E'
\]

such that the composite \(f=f_m\circ\cdots\circ f_1\) has degree \(D=\prod_i\deg f_i\) with \(\gcd(D,r)=1\), each map (and its dual/kernel/isomorphism branch) is explicitly given and evaluable in \(\operatorname{poly}(\log p)\) field operations (e.g. fixed small degrees \(\ell_i\in\{2,3,5,7,\dots\}\), or at most \(\deg f=\operatorname{poly}(\log p)\)). Then the lemma applies step by step: \(\hat f=\hat f_1\circ\cdots\circ\hat f_m\) returns \(E'\to E\), and transport overhead is a polynomial factor on top of the source clock. For depth \(m=1\) this is the “adjacent” case tested in the toy.

Targets with **different \(j\)** are the main new content. Over \(\overline{\mathbb F}_p\), a maximal-order CM curve \(E\) with \(\operatorname{End}(E)=\mathcal O_K\) (\(K=\mathbb Q(\sqrt{-3})\) for \(j=0\), \(K=\mathbb Q(i)\) for \(j=1728\)) has class number \(1\). For a rational prime \(\ell\):

- If \(\ell\) splits in \(\mathcal O_K\), the two \(\mathcal O_K\)-stable lines in \(E[\ell]\) are kernels of endomorphisms of degree \(\ell\), so their quotients are isomorphic to \(E\) (same \(j\), still in the verified family).
- To obtain a **different \(j\)**, use a non-\(\mathcal O_K\)-stable \(\mathbb F_p\)-rational subgroup. For \(\ell\) **inert** in \(\mathcal O_K\), this happens precisely when Frobenius \(\pi=A+B\phi\) acts as a scalar on \(E[\ell]\), i.e.
  \[
    B\equiv0\pmod\ell .
  \]
  Then \(\pi\equiv A\pmod\ell\) stabilizes all \(\ell+1\) lines of \(E[\ell]\cong\mathbb F_{\ell^2}\); quotienting by any line gives a curve with \(\operatorname{End}(E')=\mathcal O_\ell=\mathbb Z+\ell\mathcal O_K\) (conductor \(\ell\)), hence \(j(E')\ne j(E)\). The class number of \(\mathcal O_\ell\) is \(h(\mathcal O_\ell)=(\ell+1)/3\) for \(K=\mathbb Q(\sqrt{-3})\) and \((\ell+1)/2\) for \(K=\mathbb Q(i)\) (units index 3 and 2 respectively).
- Examples in this toy:
  - \(K=\mathbb Q(\sqrt{-3})\), \(\ell=2\) inert. At \(p=43\), \(B=-6\equiv0\pmod2\), all 3 rational 2-isogeny kernels give target \(j=35\equiv54000\pmod{43}\) (conductor 2, \(h(-12)=1\)). This is Example A.
  - \(K=\mathbb Q(i)\), \(\ell=3\) inert. At \(p=229\), \(B=15\equiv0\pmod3\), all 4 rational 3-isogeny kernels give target \(j\in\{38,226\}\), each twice (conductor 3, \(h(-36)=2\)). This is Example B.
  - Extra CM consistency from the \(\ell=7\) fixture at \(p=43\) (\(7\) splits in \(\mathbb Q(\sqrt{-3})\)): of 8 kernels, 2 \(\mathcal O_K\)-stable ones give \(j=0\) (endomorphisms), 6 non-stable ones give conductor-7 targets with two \(j\)-values \(\{3,5\}\), each three times. For \(\ell=5\) inert at \(p=31\): all 6 kernels give conductor-5 targets with two \(j\)-values \(\{6,25\}\), each three times.

This characterization is for targets **adjacent to the two verified families**; multi-step paths reach further orders in the same isogeny class, but each step must be charged and checked. Curves in other CM isogeny classes (other discriminants) or non-CM curves are not reached.

### 2.2 Required checks (field of definition, kernel, degree, admissibility, \(j\), isomorphism)

| Check | Exact requirement | Failure / stopping action |
|---|---|---|
| **Field of definition / rational path** | \(f\) (kernel and coefficients) and \(\hat f\) defined over \(\mathbb F_p\); kernel Frobenius-stable (kernel polynomial in \(\mathbb F_p[x]\)); target coefficients and images of \(P',Q'\) in \(\mathbb F_p\); separable \(p\nmid\ell\). A rational \(\ell\)-isogeny exists iff Frobenius has an invariant line in \(E[\ell]\). | If only over \(\mathbb F_{p^k},k>1\), or target/source is a quadratic twist of opposite trace, or no invariant line: **stop at unavailable rational path**. |
| **Rational kernel / isogeny map** | Explicit subgroup \(K\subset E[\ell]\) (or kernel polynomial), order \(\ell\) (Vélu sums over \(K\setminus\{O\}\)); \(f\) a group homomorphism with \(f^{-1}(O)=K\) among \(\mathbb F_p\)-points; dual kernel \(f(E[\ell])\) explicit. | Non-rational kernel, wrong order, non-separable, or no explicit dual return: **stop**. |
| **Degree coprime to \(r\)** | \(\gcd(\ell,r)=1\); equivalently for prime \(r\ne p\), \(K\cap \langle P\rangle=\{O\}\) and \(r\nmid\ell\). | If \(r\mid\ell\), then \([\ell]=0\) on \(r\)-torsion, so \(\hat f\circ f=0\) on \(E[r]\) and \(f\circ\hat f=0\) on \(E'[r]\); the dual composition cannot return the logarithm. For prime \(\ell=r\), the dual kernel on \(E'[r]\) is the image line \(f(E[r])\), which is narrower than saying all \(r\)-torsion collapses. **stop at uncontrolled kernel**. |
| **Odd-block / admissibility on source** | After transport \(P_1=\hat f(P')\), \(Q_1=\hat f(Q')\) on \(E\): \(r\) odd prime \(\ne p\), \(p\)-primary and 2-primary removed, \(P_1\) in odd block, \(2P_1\ne O\), columns \(P_1,\phi(P_1),Q_1,\phi(Q_1)\) have distinct \(x\), nonzero \(y\), and the 4 fixed \(W_t\) and 6 fixed \(W_{\rm pair}\) small-index bases nonzero; source \(\pi\) orientation \(A+B\beta\equiv0\) (resp. \(A+Bi\equiv0\)). | If a check fails, the input falls under Zhang's/source fallback handling; **no \(\sqrt6\) claim for that input** without that fallback. |
| **\(j\)-invariant** | Compute \(j(E')=1728\cdot4A'^3/(4A'^3+27B'^2)\bmod p\) from the explicit target; confirm \(j(E')\ne0,1728\bmod p\) if claiming a genuinely different-\(j\) target (same-\(j\) targets are already in the source family). | Wrong \(j\) or target not matching Vélu codomain indicates failed map/isomorphism branch; **stop**. |
| **Isomorphism branch** | Vélu returns a specific model \(E''\). For \(j=0\): scale \(x\mapsto c^2x, y\mapsto c^3y\) with \(c^6=B/B''\); for \(j=1728\): \(c^4=A/A''\). Choose the **unique** branch (among 6 or 4 F\(_p\)-isomorphisms) for which \(\iota\circ g\circ f=[\ell]\) (or a known automorphism multiple \(c[\ell]\), \(r\nmid c\)); wrong branch/twist is not a dual. | If no \(\mathbb F_p\)-isomorphism branch matches (e.g. wrong twist, non-4th/6th-power ratio), **stop**; do not use the \(\mathbb F_{p^2}\) twist isomorphism. |
| **Verification on source/target** | Toy: exhaustive all \(N\) points, \(N^2\) hom pairs, all \(r\) subgroup elements, dual identities on all points. Algorithm: verify target equation, images of \(P,Q\), dual relation on generators (\(\hat f(f(P))=[\ell]P\), \(\hat f(f(Q))=[\ell]Q\)), and admissibility on \(P_1,Q_1\); algebraic Vélu identities replace exhaustive enumeration. | Mismatch \(\Rightarrow\) reject supplied isogeny; **stop**. |
| **Preprocessing / cost** | Transport data: kernel terms \((x_Q,t_Q,u_Q)\), target \((A',B')\), dual kernel terms, \(c\), \(\ell^{-1}\bmod r\), all \(O(\ell\log p)\) bits; source gate preprocessing (Frobenius, fixed bases, parameters) stays on \(E\), none on \(E'\); no new covariance formula. | If \(\ell\)/path not \(\operatorname{poly}(\log p)\) and overhead not absorbed in \(D_*\): re-price or **stop**. |

---

## 3. Executed toy: two descending examples and controls

All curves, point enumerations, Vélu maps, duals and twists are computed over actual prime fields by `c12_isogeny_transfer_toy.py`.

### 3.1 Example A — verified \(j=0\) family, \(p=43\), \(\ell=2\), \(r=13\)

- Source: \(E/\mathbb F_{43}: y^2=x^3+2\). \(p=43\equiv1\pmod3\), ordinary, \(\#E(\mathbb F_{43})=52=4\cdot13\), trace \(t=44-52=-8\), \(j(E)=0\).
- CM: \(\beta=6\) (\(\beta^2+\beta+1=0\bmod43\)), \(\phi(x,y)=(6x,y)\). Oriented Frobenius \(\pi=-7-6\phi\) (norm \(43\), trace \(-8\), \(A+B\beta=-7-36=-43\equiv0\)), \(T=\pi-1=-8-6\phi\), differential \(-8-36=-44\equiv-1\pmod{43}\), \(\det T=52\), \(T\) kills all 52 points.
- Subgroup instance: \(r=13\) odd prime, \(P=(4,18)\), \(Q=[2]P=(32,2)\). Columns
  \[
    P=(4,18),\quad \phi(P)=(24,18),\quad Q=(32,2),\quad \phi(Q)=(20,2),
  \]
  distinct \(x\), nonzero \(y\). Fixed bases: \(W_t=[1,42,1,42]\), \(W_{\rm pair}=[42,1,23,23,28,42]\), all nonzero. Odd block: \(\#E=2^2\cdot13\), \(P\) has order 13 in the odd part, \(2P\ne O\).
- Isogeny: kernel \(K=\{O,(9,0)\}\), \(\ell=2\), \(\gcd(2,13)=1\). Vélu terms \((x_Q,t_Q,u_Q)=(9,28,0)\), \(T_{\rm sum}=28\), \(W_{\rm sum}=37\):
  \[
    f(x,y)=\Bigl(x+\frac{28}{x-9},\; y\Bigl(1-\frac{28}{(x-9)^2}\Bigr)\Bigr),
  \]
  sending \(K\) to \(O\). Target
  \[
    E'/\mathbb F_{43}: y^2=x^3+32x+1,\qquad j(E')=35\equiv54000\pmod{43},
  \]
  different from \(0\) and \(1728\equiv8\pmod{43}\). (All three rational 2-isogeny subgroups give \(j'=35\): conductor-2 order, class number 1.)
- Exhaustive Vélu: all 52 points map to \(E'\), \(f^{-1}(O)=K\) among 52 points, kernel size 2, all \(52^2=2704\) homomorphism pairs pass.
- Subgroup/log: \(f(P)=(7,3)\), \(f(Q)=(22,1)\). All 13 subgroup elements checked; \(f(O)=O\), \(f(aP)=a f(P)\), no nonzero subgroup element in \(\ker f\) (forward collision count 0); target table on all 12 nonzero \(x\in1..12\) returns \(x\).
- Dual/return: \(f(E[2])=\{O,(25,0)\}\); Vélu \(g:E'\to E'':y^2=x^3+42\) has kernel \(\{O,(25,0)\}\), terms \((25,15,0)\):
  \[
    g(x',y')=\Bigl(x'+\frac{15}{x'-25},\; y'\Bigl(1-\frac{15}{(x'-25)^2}\Bigr)\Bigr),
  \]
  and \(\iota(x,y)=(11x,27y)\) (i.e. \(c=22\): \(c^2=11,c^3=27,c^6=41=B/B''=2/42\)). Among the 6 candidates \(c\in\{3,18,21,22,25,40\}\) exactly \(c=22\) satisfies \(\iota\circ g\circ f=[2]\) on all 52 points. Then \(\hat f=\iota\circ g\) satisfies \(\hat f\circ f=[2]\) on all 52 points and \(f\circ\hat f=[2]\) on all 52 points of \(E'\); \(\hat f(f(P))=(32,2)=[2]P\), \(\hat f(f(Q))=(15,25)=[2]Q\). The returned log table on E gives 2 for all 12 nonzero scalars, and \([\ell^{-1}\bmod13]=[7]\) recovers \(P,Q\) exactly from \(\hat f(f(P)),\hat f(f(Q))\).
- Wrong twist control: nonsquare \(d=2\). Target twist \(E'^{2}:y^2=x^3+42x+8\) has same \(j=35\), order \(36=2(44)-52\); source twist \(E^{2}:y^2=x^3+16\) also has order 36. \(13\nmid36\) on both (no order-13 subgroup at all). \(f(P),f(Q)\notin E'^{2}(\mathbb F_{43})\), all 12 nonzero subgroup images are not on the twist, and the two common affine points of \(E'\) and \(E'^{2}\), \((38,19),(38,24)\), lie outside the order-13 subgroup. Trace \(t=-8\) vs twist \(+8\): no nonzero \(\mathbb F_{43}\)-isogeny \(E\to E'^{2}\) (a nonzero isogeny preserves trace); the twist isomorphism needs \(\sqrt2\notin\mathbb F_{43}\), so stop at unavailable \(\mathbb F_p\)-rational path.

### 3.2 Example B — verified \(j=1728\) family, \(p=229\), \(\ell=3\), \(r=13\)

- Source: \(E/\mathbb F_{229}: y^2=x^3+7x\). \(p=229\equiv1\pmod4\), ordinary, \(\#E(\mathbb F_{229})=234=2\cdot3^2\cdot13\), trace \(t=230-234=-4\), \(j(E)=125\equiv1728\pmod{229}\).
- CM: \(i=107\) (\(107^2=-1\bmod229\)), \(\phi(x,y)=(-x,107y)\). Oriented Frobenius \(\pi=-2+15\phi\) (norm \(4+225=229\), trace \(-4\), \(A+Bi=-2+15\cdot107=1603=7\cdot229\equiv0\)), \(T=\pi-1=-3+15\phi\), differential \(-3+1605=1602\equiv-1\pmod{229}\), \(\det T=234\), \(T\) kills all 234 points.
- Subgroup instance: \(r=13\), \(P=(3,55)\), \(Q=[2]P=(167,90)\). Columns
  \[
    P=(3,55),\quad \phi(P)=(226,160),\quad Q=(167,90),\quad \phi(Q)=(62,12),
  \]
  distinct \(x\), nonzero \(y\). Fixed bases: \(W_t=[1,228,1,228]\), \(W_{\rm pair}=[6,1,170,170,228,105]\), all nonzero. Odd block: \(\#E=2^1\cdot117\), \(P\) order 13 in odd part, \(2P\ne O\).
- Isogeny: kernel \(K=\{O,(14,95),(14,134)\}\), \(\ell=3\), \(\gcd(3,13)=1\). Vélu terms two copies of \((x_Q,t_Q,u_Q)=(14,137,188)\), \(T_{\rm sum}=45\), \(W_{\rm sum}=90\), target
  \[
    E'/\mathbb F_{229}: y^2=x^3+11x+57,\qquad j(E')=38\ne 0,125.
  \]
  Explicit rational map (mod 229):
  \[
    f(x,y)=\Bigl(x+\frac{45}{x-14}+\frac{147}{(x-14)^2},\;
      y\Bigl(1-\frac{45}{(x-14)^2}-\frac{65}{(x-14)^3}\Bigr)\Bigr).
  \]
  (All four rational 3-isogeny subgroups give \(j'\in\{38,226\}\), each twice: conductor-3 order, class number 2.)
- Exhaustive Vélu: all 234 points map to \(E'\), \(f^{-1}(O)=K\), kernel size 3, all \(234^2=54{,}756\) homomorphism pairs pass.
- Subgroup/log: \(f(P)=(108,147)\), \(f(Q)=(22,111)\). All 13 subgroup elements checked; injection and no nonzero kernel element; logs on target table all 12 nonzero scalars return \(x\).
- Dual/return: \(f(E[3])=\{O,(187,42),(187,187)\}\); Vélu \(g:E'\to E'':y^2=x^3+109x\), and isomorphism \(\iota(x,y)=(51x,17y)\) with \(c=153\) (\(c^4=82=A/A''=7/109\bmod229\)). Among 4 candidates \(c\in\{76,112,117,153\}\), exactly \(c=153\) gives \(\iota\circ g\circ f=[3]\) on all 234 points. Then \(\hat f\circ f=[3]\) on all 234 points and \(f\circ\hat f=[3]\) on all 234 points of \(E'\); \(\hat f(f(P))=(62,12)=[3]P\), \(\hat f(f(Q))=(209,44)=[3]Q\). Returned log table gives 2 for all 12 nonzero scalars; \([\ell^{-1}\bmod13]=[9]\) recovers \(P,Q\) exactly.
- Wrong twist control: nonsquare \(d=2\). Target twist \(E'^{2}:y^2=x^3+44x+227\), \(j=38\), order \(226=2\cdot230-234\); source twist \(E^{2}:y^2=x^3+28x\), order 226. \(13\nmid226\); \(f(P),f(Q)\) and all 12 nonzero subgroup images are not on the twist; common affine points \((92,87),(92,142)\) lie outside the order-13 subgroup. Trace \(-4\) vs \(+4\) excludes an \(\mathbb F_{229}\)-isogeny; \(\sqrt2\notin\mathbb F_{229}\): stop at unavailable rational path.

### 3.3 Kernel-collision / shared-degree failure control (\(p=13\), \(E:y^2=x^3+7x\), \(r=\ell=3\))

- Source: \(\#E(\mathbb F_{13})=18=2\cdot3^2\), \(j=12\equiv1728\pmod{13}\), \(i=5\), trace \(t=14-18=-4\); \(E[3]\) is fully rational (8 nonzero points, 4 order-3 subgroups). Choose \(P=(3,3)\) of order 3, \(Q=[2]P=(3,10)\) (so \(x=2\), \(Q=-P\)); here \(\gcd(\ell,r)=3\ne1\).
- **Case 1, kernel \(K_1=\langle P\rangle\):** \(f_1:E\to E_1':y^2=x^3+5x+10\), \(j'=10\). All three subgroup elements map to \(O\): \(f_1(O)=f_1(P)=f_1(Q)=O\). Forward collision; the image carries no information about \(x\in\{1,2\}\).
- **Case 2, kernel \(K_2=\langle(4,1)\rangle\ne\langle P\rangle\):** \(f_2:E\to E_2':y^2=x^3+3x+12\), \(j'=7\). Forward map is injective on the subgroup: \(f_2(P)=(1,9)\), \(f_2(Q)=(1,4)\), distinct nonzero. However the dual kernel is \(f_2(E[3])=\{O,(1,9),(1,4)\}=f_2(\langle P\rangle)\) (since \(E[3]=K_2\oplus\langle P\rangle\)); the dual Vélu map \(g_2:E_2'\to E_2'':y^2=x^3+8x\) (\(j''=12=1728\bmod13\)) satisfies \(g_2(f_2(P))=g_2(f_2(Q))=O\), reflecting \(g_2\circ f_2=[3]=0\) on \(E[3]\). The return map loses the log even though the forward map was injective on the subgroup.
- Verdict: when \(r\mid\ell\), \([\ell]=0\) on \(r\)-torsion and the dual composition cannot return the logarithm (\(\hat f_2\circ f_2=[3]=0\) on \(E[3]\)). When \(\ell=r\) is prime, the dual kernel on \(E'[r]\) is the image line \(f(E[r])\); this is narrower than saying all \(r\)-torsion collapses. Stop at uncontrolled kernel. This control is not an admissible theorem instance; it demonstrates why \(\gcd(\ell,r)=1\) is required.

### 3.4 Vélu formula validation for \(\ell=5\) and \(\ell=7\) (plus \(\ell=2,3\) above)

Formulas used (short Weierstrass \(y^2=x^3+Ax+B\), kernel \(K\setminus\{O\}\)):

\[
t_Q=3x_Q^2+A,\qquad u_Q=2y_Q^2,\qquad T=\sum_{Q\ne O}t_Q,\qquad W=\sum_{Q\ne O}(u_Q+x_Qt_Q),
\]
\[
A'=A-5T,\quad B'=B-7W,\qquad
X=x+\sum_{Q\ne O}\Bigl(\frac{t_Q}{x-x_Q}+\frac{u_Q}{(x-x_Q)^2}\Bigr),
\]
\[
Y=y\Bigl(1-\sum_{Q\ne O}\Bigl(\frac{t_Q}{(x-x_Q)^2}+\frac{2u_Q}{(x-x_Q)^3}\Bigr)\Bigr),
\]
with kernel points mapped to \(O\). All formulas were checked against the Weierstrass equation on every rational point, homomorphism on every pair, and exact preimage of \(O\).

| \(\ell\) | \(p\) | \(E/\mathbb F_p\) | \(\#E\) | kernels verified | hom pairs/kernel | target \(j\)-multiset | role |
|---:|---:|---|---:|---|---:|---|---|
| 2 | 43 | \(y^2=x^3+2\) | 52 | main kernel 1 (all 3 target \(j=35\)) | 2,704 | main \(j'=35\) | Example A (coprime \(r=13\)) |
| 3 | 229 | \(y^2=x^3+7x\) | 234 | main kernel 1 (all 4 targets \(\{38{:}2,226{:}2\}\)) | 54,756 | main \(j'=38\) | Example B (coprime \(r=13\)); also p=13 collision controls |
| 5 | 31 | \(y^2=x^3+11\) | 25 | all 6 subgroups | 625 each (total 3,750) | \(\{6{:}3,25{:}3\}\) | formula check only (\(\ell\mid\#E\)); 5 inert in \(\mathbb Z[\zeta_3]\), conductor-5 \(h=2\) |
| 7 | 43 | \(y^2=x^3+3\) | 49 | all 8 subgroups | 2,401 each (total 19,208) | \(\{0{:}2,3{:}3,5{:}3\}\) | formula check only (\(\ell\mid\#E\)); 7 split: 2 \(\mathcal O_K\)-stable \(j=0\), 6 non-stable conductor-7 \(h=2\) |

The \(\ell=5,7\) fixtures have \(\#E=\ell^2\), so every odd prime subgroup order equals \(\ell\); they cannot serve as coprime transfer examples and are included only to validate the Vélu/all-points machinery for the requested small degrees. Every kernel target in all rows is nonsingular, has the same point count as \(E\), and passes images-on-curve, homomorphism, and preimage-of-\(O\) checks with zero failures.

### 3.5 Check summary

| Test | Example A | Example B |
|---|---|---|
| Source family, ordinary, \(p\) congruence, \(\phi\) automorphism, Frobenius orientation, \(T\) differential \(-1\), \(T\) kills all rational points | PASS (52 points) | PASS (234 points) |
| Odd block: \(r=13\) prime, divides odd part, \(2P\ne O\), \(p\nmid\#E\) | PASS (\(\#E=4\cdot13\)) | PASS (\(\#E=2\cdot117\), \(13\mid117\)) |
| Admissibility: 4 distinct \(x\), nonzero \(y\), 4 \(W_t\) and 6 \(W_{\rm pair}\) nonzero | PASS | PASS |
| Vélu exhaustive on all points/kernel; homomorphism all \(N^2\) pairs | PASS (52 / 2,704) | PASS (234 / 54,756) |
| Forward injection on all 13 subgroup elements; no nonzero subgroup element in kernel | PASS (0 collisions) | PASS (0 collisions) |
| Log preserved and returned for all 12 nonzero scalars; \(\ell^{-1}\bmod r\) normalization | PASS | PASS |
| Dual \(\hat f\circ f=[\ell]\), \(f\circ\hat f=[\ell]\) on all rational points | PASS (all 52 both sides) | PASS (all 234 both sides) |
| Wrong quadratic twist control | PASS, stop | PASS, stop |
| All rational \(\ell\)-subgroups' target \(j\) | \(\{35{:}3\}\) | \(\{38{:}2,226{:}2\}\) |

---

## 4. Cost accounting and stopping rule

### 4.1 Charged stage ledger

All entries are overhead on top of the source theorem clock \(T\le D_*(Y^{10}+Y^6n^{d/4})\). The toy's exhaustive all-point/all-pair checks are **audit** work, not algorithmic cost; the algorithmic verification only checks mapped generators, dual identities on generators, and fixed-index admissibility.

| Stage | Toy observed charge | General charged cost (fixed small \(\ell\)) | Absorption |
|---|---|---|---|
| **Path/isogeny discovery** | Toy builds \(E(\mathbb F_p)\) by \(p\) \(x\)-scans; tests all \(N\) points for \(\ell\)-torsion for \(K\) and again for dual \(E'[\ell]\); Vélu sums over \(\ell-1\) terms. A: \(p=43,N=52,\ell=2\); B: \(p=229,N=234,\ell=3\); fixtures \(N=25,49\). | Build the \(\ell\)-division polynomial \(\psi_\ell\) of degree \((\ell^2-1)/2\) (\(\ell=2\): cubic \(x^3+Ax+B\)) and factor it over \(\mathbb F_p\) (or obtain an explicit Frobenius-stable kernel polynomial/factor) to find an \(\mathbb F_p\)-rational kernel. A gcd with \(x^p-x\) alone only finds individual rational points and is insufficient for general rational kernels (whose points need not all be individually \(\mathbb F_p\)-rational); charging the factoring gives \(\operatorname{poly}(\ell,\log p)\) field ops under standard randomized/GRH factoring, with an explicitly supplied kernel avoiding factoring; Vélu target \(O(\ell)\); dual kernel from \(E[\ell]\)/division polynomial \(O(\ell^2\log p)\); total \(\operatorname{poly}(\ell,\log p)\). If supplied, verify instead. | Fixed \(\ell\): \(\operatorname{poly}(\log p)\), inside \(D_*=2^{O(\sqrt n)}\). |
| **Field of definition** | Checked target coefficients in \(\mathbb F_p\) and images of all \(N\) points in \(E'(\mathbb F_p)\); dual all \(N'\) points back. | Check kernel Frobenius-stable (kernel polynomial in \(\mathbb F_p[x]\)), \(p\nmid\ell\), target coefficients \(\in\mathbb F_p\): \(O(\ell\log p)\). | Absorbed. |
| **Map evaluation** | Terms \(\ell-1\): A 1, B 2, fixtures \(\ell=5\to4\), \(\ell=7\to6\); each evaluation uses one inversion and \(O(\ell)\) field ops. Toy evaluates \(f\) on all \(N\) points only for audit; algorithm evaluates \(\hat f\) on \(P',Q'\) only. | \(f(P),f(Q)\) or \(\hat f(P'),\hat f(Q')\): \(O(\ell)\) field ops per point (precomputed \((x_Q,t_Q,u_Q)\) terms, one inversion; batchable), plus \(c^2,c^3\) scaling. | Fixed \(\ell\): \(O(1)\) field ops per point. |
| **Degree tests** | Exact integer \(\gcd(\ell,r)\), \(r\) odd prime, \(p\nmid\ell\), order checks \([r]P=[r]Q=O\), dual relation on subgroup. | Euclid \(O(\log r)\) integer ops; order/primality and scalar mults \(O(\log r)\) group ops = \(\operatorname{poly}(\log p,\log r)\) field ops. | Absorbed. |
| **Admissibility** | 4 distinct-\(x\)/nonzero-\(y\) checks; 4 \(W_t\) + 6 \(W_{\rm pair}\) net evaluations; values reported in §3. | \(O(1)\) fixed small-index elliptic-net determinant evaluations (fixed indices from \(J e_i,J e_i+J e_j\)) plus \(O(\log r)\) checks for \(2P\ne O\) and odd-block membership; already part of source preprocessing on \(E\). | Absorbed. |
| **Verification on source/target** | Toy exhaustive: image \(N\), hom \(N^2\), dual identities \(N\) and \(N'\), all \(r=13\) subgroup elements forward and return, all 12 logs both ways. A: 52 pts / 2,704 pairs; B: 234 pts / 54,756 pairs; fixtures 3,750 and 19,208 pairs. | Algorithmic check: target equation, \(f(P),f(Q)\in E'\), \(\hat f(f(P))=[\ell]P\), \(\hat f(f(Q))=[\ell]Q\) (or check on a generator), and admissibility on mapped source points: \(O(\log r)\) group ops per point + algebraic Vélu/duality identities; \(\operatorname{poly}(\log p,\ell)\). | Absorbed. |
| **Preprocessing / live data** | Transport data: \((\ell-1)\) triples \((x_Q,t_Q,u_Q)\), target \((A',B')\), dual kernel triples, \(c\) (or \(c^2,c^3\)), \(\ell^{-1}\bmod r\). | \(O(\ell)\) field elements \(=O(\ell\log p)\) bits; time \(O(\ell+\log r)\). Source preprocessing (Frobenius \(A,B\), orientation, fixed gate bases, \(Y\), Zhang parameters) unchanged and done only on \(E\); **no new covariance formula, no \(E'\)-gate bases**. | \(O(\ell\log p)\) bits, negligible. |

**Total transport overhead:** \(\operatorname{poly}(\ell,\log p,\log r)\). For fixed \(\ell\in\{2,3,5,7,\dots\}\), this is \(\operatorname{poly}(\log p)=2^{O(\log\log p)}\), far inside \(D_*=2^{O(\sqrt n)}\); the leading constant remains \(\sqrt6\) and \(h_1\le d/2+O(1)\) is untouched. If \(\ell\) grows, use \(\deg f=\operatorname{poly}(\log p)\) (or a charged path with product/sum of costs absorbed by \(D_*\)); a degree \(p^{\Theta(1)}=2^{\Theta(n)}\) would **not** be absorbed by \(2^{O(\sqrt n)}\), so re-price and stop if not dominated.

### 4.2 Stopping rule

1. **Stop at unavailable \(\mathbb F_p\)-rational path.** No explicit \(\mathbb F_p\)-rational isogeny of controlled degree from a verified \(E\) to \(E'\) (only over \(\mathbb F_{p^k},k>1\); no Frobenius-stable kernel line; target/source quadratic twist with opposite nonzero trace; wrong \(j\)-isomorphism branch requiring \(\sqrt d\notin\mathbb F_p\)). Demonstrated by both twist controls (\(p=43\): order \(36\), \(13\nmid36\); \(p=229\): order \(226\), \(13\nmid226\)).
2. **Stop at uncontrolled kernel.** \(\gcd(\ell,r)>1\), nonzero subgroup element in \(\ker f\), inseparability \(p\mid\ell\), non-rational kernel, or dual-composition failure (\([\ell]=0\) on \(r\)-torsion when \(r\mid\ell\), so \(\hat f\circ f=0\) on \(E[r]\); for prime \(\ell=r\) the dual kernel on \(E'[r]\) is the image line \(f(E[r])\), not necessarily all of \(E'[r]\)). Demonstrated by the \(p=13\), \(r=\ell=3\) collision control (both forward collapse \(K_1=\langle P\rangle\) and forward-injective-but-dual-zero \(K_2\ne\langle P\rangle\)).
3. **Stop / fall back on failed source hypotheses.** If the transported source instance \((P_1,Q_1)\) fails odd-block or admissibility (fixed bases zero, column collision, \(2P_1=O\), etc.), no \(\sqrt6\) claim is made for that input without the source's finite exceptional/fallback handling.
4. **Stop if transport cost is not absorbed.** If degree/path discovery, evaluation, or dual computation exceeds \(\operatorname{poly}(\log p)\) and is not dominated by \(D_*\), re-price; do not claim the same bound.
5. **No generic/all-CM claim.** Curves not explicitly connected to a verified \(j=0\) or \(j=1728\) ordinary prime-field family by a rational coprime isogeny remain outside this transfer; generic curves retain Zhang's \(\sqrt{12}\) reference, general fixed CM with \(D_0>1\) remains conditional/unverified in the published note, and no claim is made about arbitrary CM discriminants or every curve in the isogeny class without charging a path.

---

## 5. Separation of conditional theorem and toy; final verdict

- **Conditional theorem (hand proof + published source):** the transport lemma in §1.2 is elementary and unconditional; combined with the published `NOTE.md` theorem (conditional on Zhang's Theorem 1.2 framework and source odd-block/admissibility hypotheses), it gives \(T\le L_p[1/2,\sqrt6]\) for any instance on \(E'\in\mathcal T_r\) after mapping \(\hat f(P'),\hat f(Q')\) to the verified source \(E\), with transport overhead \(\operatorname{poly}(\log p)\) for fixed \(\ell\). No new covariance formula on \(E'\) is derived or needed.
- **Finite toy:** the script verifies actual curves, explicit Vélu maps/duals for \(\ell=2,3,5,7\), exhaustive point/kernel/homomorphism checks, all subgroup elements, logs forward and returned, admissibility/net bases, wrong twists, and shared-degree failure controls on tiny prime fields (43, 229, 13, 31). It does **not** verify Zhang's analytic/geometric pipeline, does not run the full gate on macroscopic parameters, and does not prove the source theorem.
- **Non-claims:** no \(O(n^{1/3})\) or sub-rho algorithm, no practical ECDLP attack, no generic-curve improvement, no all-CM theorem, no improvement beyond the inherited conditional \(\sqrt6\) leading constant. Toy runtimes (0.270 s, 3,593 assertions) are audit timings only, not cryptographic cost measurements.
- **Final verdict:** **conditional positive transfer** on the explicitly isogenous family \(\mathcal T_r\) described in §2, with honest stopping rules; all requested toy assertions pass (`ALL C12-09 TOY ASSERTIONS PASSED`).

---

## 6. File/output index

- `C12_ISOGENY_TRANSFER_OPTION.md`: this note — transport lemma, exact families/checklist, examples, controls, cost/stopping rules, verdict.
- `c12_isogeny_transfer_toy.py`: deterministic standard-library script; sections 0–6 (scope/lemma, both main examples, collision control, \(\ell=5/7\) Vélu fixtures, summary, cost accounting/stopping rules, assertion/runtime summary).
- `c12_isogeny_transfer_output.txt`: recorded output (3,593 assertions passed, 0 failed, runtime 0.270 s; only the runtime line varies).

No existing workspace file was modified.
