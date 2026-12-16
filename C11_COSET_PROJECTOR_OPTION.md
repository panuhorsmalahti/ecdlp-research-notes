# C11-24 — Recursive quotient-coset projector for certified-order subgroups

**Date:** 16 Dec 2026  
**Track:** Finite-field DLP; follow-up to C10-E14 / C11-24 in `CODEX_NEXT_IDEAS_11.md` lines 1654–1699.  
**Inputs read:** `CODEX_NEXT_IDEAS_11.md` C11-24; `C10_FINITE_STRUCTURE_OPTION.md` + `c10_finite_structure_toy.py` + `c10_finite_structure_output.txt` (Idea 14, subgroup projectors); Hexagon v2.4 sources `search.tex`, `reconstruction.tex`, `windows.tex`, `fourier.tex`, `cost.tex`; `RESEARCH_LOG.md` Sec. 346 and Sec. 352.  
**Deliverables (new files only; no existing file modified):** `C11_COSET_PROJECTOR_OPTION.md`, `c11_coset_projector_toy.py`, `c11_coset_projector_output.txt`.  
**Saved run:** deterministic Python 3.13 stdlib only, **1.292 s** (`<2 min`), **0 unexpected failures** in all recorded checks (`total recorded counter increments = 1,009,321`; key assertion/test counts listed below).  
**Evidence labels:** **PROOF** = exact algebra over the stated rings/cyclic groups; **TOY** = exact finite computation in the three fields and cyclic groups; **FORMULA** = evaluation of the official Hexagon digit/height/cost formulas, not a full Hexagon run; **REJECTED/STOP** = stopping-rule outcome.  
**Scope:** No `O(n^(1/3))`, practical-ECDLP, or ECDLP claim is made. No claim is made that decomposition improves the Hexagon exponent for general subgroups or smooth orders.

---

## 0. Verdict at a glance

| Question | Result |
| --- | --- |
| **Certified-order projector** | **PROOF.** For $r=\operatorname{ord}(g)\mid q-1$, $\gcd(r,q)=1$, and $h\ne0$, the indicator formula $(1/r)\sum_{j<r}(\hat g^i\hat h^{-1})^j=\mathbf 1[g^i=h]$ holds iff $h^r=1$ (equivalently $h\in\langle g\rangle$ under the exact-order promise). Exactness certificate: $g^r=1$ and $g^{r/\ell}\ne1$ for every prime $\ell\mid r$; membership $h^r=1$ must be checked and $h=0$ rejected. |
| **Quotient-coset projector** | **PROOF.** For **any** divisor split $r=r_1r_2$ (coprime **or** noncoprime/repeated prime power), the order-$r_1$ projector applied to $(g^{r_2},h^{r_2})$ is equivalently $(1/r_1)\sum_{j<r_1}(g^ih^{-1})^{jr_2}$ and is exactly the indicator of $i\equiv x\pmod{r_1}$ on $0\le i<r_1$. It recovers $x_1=x\bmod r_1$ and updates the target to $h'=hg^{-x_1}=(g^{r_1})^{(x-x_1)/r_1}$ of order $r_2$. No coprime inverse is needed. |
| **Repeated prime powers** | **PROOF + TOY.** Peeling $r_1=p,r_2=p^{e-1}$ repeatedly recovers base-$p$ digits $x_0,\dots,x_{e-1}$ of $x=\sum p^jx_j$; balanced splits $p^ap^b$ also work. This is exactly Pohlig–Hellman digit lifting where each order-$p$ component DLP is solved by the restricted-order projector evaluator. |
| **Equivalence to Pohlig–Hellman** | **PROOF.** The recursive quotient-coset projector with an order-$r_j$ evaluator on the leaves $r_1\cdots r_k=r$ is **PH with the same restricted-order evaluator on the same components**: same component subproblems, equivalent raising/target-update work, same residues, CRT/reconstruction, and component calls. Only the component DLP oracle changes from BSGS/Pollard to the restricted Hexagon evaluator. Accounting is identical. |
| **Versus full-order evaluation** | **FORMULA.** The leading $X$-coefficient of the total cost is $2\sqrt6\max_j X(r_j)$ instead of $2\sqrt6X(r)$, i.e. it shrinks by $\max_j\sqrt{\delta_j}$ with $\delta_j=\log r_j/\log r$ (equal $k$-split: $1/\sqrt k$; complete prime peeling: $\sqrt{\log p_{\max}/\log r}$). Balanced splits also shrink CRT heights enormously (synthetic $n=256$, $128+128$: $2H_{\text{leaf}}/H_{\text{full}}\approx 6.0\times10^{-5}$), and each component $H_i$ retains the $q$-controlled overhead factor $\approx1/\delta_i$ relative to a ring of characteristic $r_i$. Finite-size digit quantization can even make a near-full split worse in total height (synthetic $240+16$: sum $H_i/H=3.24$; toy $N=202$: $1.0135$). This gain is **standard PH decomposition**, not a new analytic-projector gain. |
| **Versus ordinary PH** | **TOY + FORMULA.** Ordinary PH with BSGS digit lifting costs $\sum e_i(2\lceil\sqrt{p_i}\rceil+2\lceil\log_2 p_i\rceil)$ group mults (Pollard $\sqrt r$), tiny at all toy/large-prime toy sizes; component Hexagon evaluators have much larger constants/dimensions there. Asymptotically the component evaluator helps only for a huge prime-order component under trusted factorization/order; it is the C10 promised-order theorem applied to $p_{\max}$, with the largest prime factor unremovable. |
| **Stopping rule** | **STOP as an independent algorithmic improvement.** Retain the exact quotient-coset identity as the **PH-decomposition theorem for the restricted analytic projector**. Charge factorization/order certification/membership/power raisings/target updates/CRT/verification: the cost equals PH followed by the same evaluator on components. |

No `O(n^(1/3))`, ECDLP, or new Hexagon leading-constant claim is made.

---

## 1. Formalization

### 1.1 Hexagon ring, Teichmüller lifts, certified order, membership

Let $q=p^m$, $M=q-1$, $F=Y^m-\sum_{i<m}a_iY^i$ over $\mathbb F_p$, and
$$
R=(\mathbb Z/q\mathbb Z)[Y]/(F),\qquad \rho:R\to\mathbb F_q,\qquad \ker\rho=pR,
$$
as in `search.tex` lines 18–30. For $u\in\mathbb F_q^\times$, $\hat u=V^q\in R^\times$ is the Teichmüller lift (`search.tex` Lemma `lem:lift`). It is multiplicative, reduces to $u$, has $\hat u^M=1$, and has the same order as $u$; if $u\ne1$ then $\hat u-1$ is a unit of the local ring $R$.

**Certified exact order.** Let $g\in\mathbb F_q^\times$ have promised exact order $r\mid M$. Given the factorization $r=\prod\ell^{e_\ell}$, the certificate is
$$
g^r=1,\qquad g^{r/\ell}\ne1\quad\text{for every prime }\ell\mid r.
\tag{1.1}
$$
If (1.1) holds then $\operatorname{ord}(g)$ divides $r$ but not any $r/\ell$, so $\operatorname{ord}(g)=r$; consequently $r\mid M$ automatically because $\operatorname{ord}(g)\mid M$. Since $r\mid M=q-1$, $\gcd(r,q)=1$ and $r^{-1}\bmod q$ exists.

**Membership test.** For $h\in\mathbb F_q^\times$,
$$
h\in\langle g\rangle\quad\Longleftrightarrow\quad h^r=1,
\tag{1.2}
$$
because in the cyclic group $\mathbb F_q^\times$ the equation $X^r=1$ has exactly $\gcd(r,M)=r$ roots and $\langle g\rangle$ is an $r$-element subset of them. For $h=0$ the shortcut fails ($0^r=0\ne1$) and $\hat h^{-1}$ does not exist; $h=0$ must be rejected as a nonunit. If $r$ is only a multiple of $\operatorname{ord}(g)$ (not exact), (1.1) fails and (1.2) can accept nonmembers of $\langle g\rangle$; see §2.

### 1.2 Promised-order projector

For $r\ge1$ with $r^{-1}$ interpreted modulo $q$, define in $R$
$$
P_r(i;g,h)=\frac1r\sum_{j=0}^{r-1}\bigl(\hat g^{\,i}\hat h^{-1}\bigr)^j.
\tag{1.3}
$$
**Theorem 1 (indicator).** Assume $\gcd(r,q)=1$, $g^r=1$, $h^r=1$ (or $r=\operatorname{ord}(g)$ and $h\in\langle g\rangle$). Then for every integer $i$,
$$
P_r(i;g,h)=\begin{cases}1,&g^i=h,\\0,&g^i\ne h.\end{cases}
\tag{1.4}
$$
*Proof.* Put $y=g^ih^{-1}$ and $Y=\hat y=\hat g^i\hat h^{-1}$. Then $Y^r=\widehat{y^r}=1$ because $(g^ih^{-1})^r=g^{ir}h^{-r}=1$. If $y=1$, the sum is $r\cdot1$ and $P_r=1$. If $y\ne1$, then $Y\ne1$ (the Teichmüller section is injective), so $Y-1$ is a unit in the local ring $R$, and
$(Y-1)\sum_{j=0}^{r-1}Y^j=Y^r-1=0$ forces $\sum_{j=0}^{r-1}Y^j=0$. $\square$

The same proof gives the count extraction
$\sum_{i<U}\sum_{j<r}\prod_{a,b}U_{ab}^{x_ay_b}\prod_bV_b^{y_b}\equiv r\,H(U)\pmod q$ with $H(U)=\#\{i<U:g^i=h\}\le1$ under the exact order promise, as in C10 (14.2). The quotient-coset theorem below uses only the pointwise indicator (1.4) on reduced pairs.

**Role of exactness.** Theorem 1 itself needs only a common verified annihilating exponent $r$ with $\gcd(r,q)=1$ and $g^r=h^r=1$. The *membership shortcut* $h^r=1\iff h\in\langle g\rangle$ needs exactness of $r$ (or at least that the roots of $X^r-1$ equal $\langle g\rangle$). If $r$ is a proper multiple of $\operatorname{ord}(g)$ dividing $M$, a nonmember $h$ of $\langle g\rangle$ can still satisfy $h^r=1$; the projector is then still $0$ for all $i\in[0,r)$ (so no false hit), but the search finds no solution and membership wrongly accepts. This is tested in §2.

### 1.3 Quotient-coset projector for $r=r_1r_2$

Let $r=r_1r_2$ be **any** factorization with $r_1,r_2\ge1$ (in particular $r_1\mid r$, $r_2=r/r_1$); no coprimality is assumed. Put
$$
g_1=g^{r_2},\qquad h_1=h^{r_2}.
\tag{1.5}
$$
Then $\operatorname{ord}(g_1)=r/\gcd(r,r_2)=r/r_2=r_1$ because $r_2\mid r$, and if $h=g^x$ with $0\le x<r$ then $h_1=g_1^x$. Define for $0\le i<r_1$
$$
Q_{r_1}(i;g,h)
=\frac1{r_1}\sum_{j=0}^{r_1-1}\bigl(g_1^{\,i}h_1^{-1}\bigr)^j
=\frac1{r_1}\sum_{j=0}^{r_1-1}\bigl(g^{\,i}h^{-1}\bigr)^{j r_2}
=P_{r_1}(i;g^{r_2},h^{r_2}).
\tag{1.6}
$$
Here $r_1^{-1}\bmod q$ exists since $r_1\mid r\mid q-1$. The first equality is just the Teichmüller lift of $(g^{r_2})^i(h^{r_2})^{-1}=g_1^ih_1^{-1}$; the second is the identity $(g^i h^{-1})^{r_2}=g^{ir_2}h^{-r_2}=g_1^ih_1^{-1}$ in the group, lifted to $R$.

**Theorem 2 (quotient-coset indicator and residue recovery).** Assume $g$ has exact order $r\mid M$, $h\in\langle g\rangle$ with $x=\log_g h\in[0,r)$, and $r=r_1r_2$. Then for every $0\le i<r_1$,
$$
Q_{r_1}(i;g,h)=\begin{cases}1,&i\equiv x\pmod{r_1},\\0,&i\not\equiv x\pmod{r_1}.\end{cases}
\tag{1.7}
$$
Consequently $\sum_{i=0}^{r_1-1}Q_{r_1}(i;g,h)=1$, and the unique $i$ with $Q_{r_1}(i)=1$ is $x_1=x\bmod r_1$.

*Proof.* Let $z=g_1^ih_1^{-1}=g^{r_2 i}g^{-r_2 x}=g^{r_2(i-x)}$. Then $z^{r_1}=g^{r_2r_1(i-x)}=g^{r(i-x)}=1$. Apply Theorem 1 to the order-$r_1$ pair $(g_1,h_1)$ (its hypotheses hold: $g_1^{r_1}=1$, $h_1=g_1^x$ so $h_1^{r_1}=1$, $\gcd(r_1,q)=1$). It gives $Q_{r_1}(i)=1$ iff $g_1^i=h_1$ iff $g^{r_2i}=g^{r_2x}$ iff $r\mid r_2(i-x)$ iff $r_1\mid i-x$ (because $r=r_1r_2$). For $0\le i<r_1$, $i-x\equiv0\pmod{r_1}$ iff $i=x\bmod r_1$. $\square$

Notice Theorem 2 did **not** use $\gcd(r_1,r_2)=1$; it also did not use any inverse $r_2^{-1}\bmod r_1$. The quotient interpretation: $\langle g^{r_1}\rangle$ has order $r_2$, $G/\langle g^{r_1}\rangle$ has order $r_1$, and $Q_{r_1}(i;g,h)$ is the indicator that $g^ih^{-1}$ lies in $\langle g^{r_1}\rangle$, i.e. that $i\equiv x$ in the quotient.

**Target update and recursion.** Having recovered $x_1=x\bmod r_1$, write
$$
x=x_1+r_1t,\qquad 0\le t<r_2.
\tag{1.8}
$$
Then
$$
h'=h\,g^{-x_1}=g^{x-x_1}=g^{r_1t}=(g^{r_1})^t,\qquad g'=g^{r_1},\quad \operatorname{ord}(g')=r_2.
\tag{1.9}
$$
Equivalently, with the complementary component base $g'=g^{r_1}$ (exact order $r_2$), the updated target is $h'=(g')^t$; it removes the recovered quotient digit $x_1$ and leaves a DLP of order $r_2$. Recursing on $(g',h')$ (with the same quotient-coset projector applied to whatever split of $r_2$ is chosen) recovers $t$, hence $x=x_1+r_1t$. For a coprime split $\gcd(r_1,r_2)=1$, one may instead recover $x_2=x\bmod r_2$ from the complementary component $(g^{r_1},h^{r_1})$ and combine by CRT,
$$
x=\bigl(x_1r_2(r_2^{-1}\bmod r_1)+x_2r_1(r_1^{-1}\bmod r_2)\bigr)\bmod r.
\tag{1.10}
$$
For a noncoprime split, (1.10) is invalid: $r_2^{-1}\bmod r_1$ does not exist and the two congruences alone leave $\gcd(r_1,r_2)$ possibilities modulo $r$; the sequential target update (1.9) remains exact and selects the right lift.

**Repeated prime powers.** Let $r=p^e$. Peeling with $r_1=p$, $r_2=p^{e-1}$ repeatedly gives the base-$p$ digits of $x$:
$$
x=x_0+px_1+\cdots+p^{e-1}x_{e-1},\qquad 0\le x_j<p.
\tag{1.11}
$$
At step $j$ ($0\le j<e$), current base $g_j=g^{p^j}$ has order $p^{e-j}$ and current target $h_j=g_j^{x_j+px_{j+1}+\cdots}$; raising to $p^{e-j-1}$ gives a pair of exact order $p$ whose order-$p$ projector singles out $x_j$; update $h_{j+1}=h_jg_j^{-x_j}$, $g_{j+1}=g_j^p$. Any split $r_1=p^a,r_2=p^{e-a}$ is equally valid by Theorem 2; peeling $a=1$ to prime leaves minimizes the leading $X$ exponent (§4). When $e$ is large, the number of leaves is $e=\log_p r$, polynomial in $\log r$; the digit-by-digit recursion is exactly standard Pohlig–Hellman lifting in radix $p$.

### 1.4 Equivalence to Pohlig–Hellman with the same component evaluator

Let $r=\prod_{i=1}^s p_i^{e_i}$ (or any chosen factorization into leaves $r_1,\dots,r_k$ with $\prod r_j=r$, e.g. prime digits with multiplicities $e_i$). Let $\mathcal E(s)$ denote the restricted-order Hexagon evaluator on an exact-order subgroup of order $s$: it builds the digit bases from the component pair and uses the official digit range $0\le i,j<s$ with $d_s,B_s$ of (4.1), returning the component log by the indicator/search of Theorem 1 (equivalently the C10 promised-order count (14.2) and prefix bisection).

**Algorithm Q (quotient-coset recursion).** For a split $r=r_{\rm L}r_{\rm R}$, form $(g^{r_{\rm R}},h^{r_{\rm R}})$ and solve order $r_{\rm L}$ by $\mathcal E(r_{\rm L})$ (or recursively split $r_{\rm L}$); recover $x_{\rm L}$; update $h\leftarrow hg^{-x_{\rm L}}$, $g\leftarrow g^{r_{\rm L}}$, $r\leftarrow r_{\rm R}$; recurse; combine by (1.9)/(1.10); verify.

**Algorithm PH-$\mathcal E$.** Factor $r=\prod p_i^{e_i}$. For each prime $p_i$, perform the standard Pohlig–Hellman digit lifting: raise the current pair to $p_i^{e_i-1}$ (or the appropriate cofactor) and solve each order-$p_i$ digit DLP by calling $\mathcal E(p_i)$; update the target as in (1.9); combine residues by CRT; verify.

**Proposition 3 (exact accounting identity).** For every binary decomposition tree of $r$ whose leaves are $r_1,\dots,r_k$, Algorithm Q solves exactly the same component subproblems and performs the same target-update/CRT reconstruction as Algorithm PH-$\mathcal E$ with leaves $r_1,\dots,r_k$. In particular, with complete prime-digit leaves, Q is PH with $\mathcal E(p_i)$ in place of the order-$p_i$ BSGS/Pollard oracle. Its total cost is
$$
C_Q=\sum_{j=1}^k C_{\mathcal E}(r_j)+C_{\rm fact}(r)+C_{\rm cert}(r)+C_{\rm memb}(r)+C_{\rm raise}(r)+C_{\rm CRT}(r)+C_{\rm verify}(r),
\tag{1.12}
$$
identical term-by-term to PH-$\mathcal E$; there is no term that exists in Q but not in PH-$\mathcal E$ or vice versa.

*Proof.* Every step of Q is a group-homomorphism reduction: raising $g,h$ to $r_2$ produces the order-$r_1$ component DLP, and Theorem 2 is merely Theorem 1 applied to that reduced pair. Target update (1.9) is the standard PH digit-removal step. Conversely every PH-$\mathcal E$ step with component order $r_j$ is an instance of Theorem 2 with $r=r_j\cdot(r/r_j)$ (or the current remaining order). Both trees have the same leaves, component subgroups, residues, and reconstruction; sequential raising/target updates in Q and direct cofactor raising in PH are regroupings of the same $O(\log r)$ group exponentiation work (the same number of binary-powering steps up to constant factors). The only difference is bookkeeping/tree order. $\square$

**Stopping-rule consequence.** Because the accounting is identical, the quotient-coset decomposition is **not an independent algorithmic improvement**: it is the classical Pohlig–Hellman decomposition with the restricted-order Hexagon projector as the per-component evaluator. Any gain relative to full-order evaluation is the standard PH component splitting analyzed next, not a new analytic projector mechanism.

### 1.5 Comparison with full-order evaluation and ordinary PH

**Evaluator dimensions.** For a target order $s$, let $n_s=\lceil\log_2 s\rceil$ and apply the official `cost.tex` digit formula to range $s$:
$$
\ell_s=\lceil\log_2 n_s\rceil,\quad
d_s=\min\!\left(n_s,\left\lceil\sqrt{\frac{8n_s}{3\ell_s}}\right\rceil\right),\quad
B_s=2^{\lceil n_s/d_s\rceil},\quad D_s=2d_s,
\tag{1.13}
$$
with $d_s^2$ prefix boxes per box-pair, height parameter $E_s=d_s^2B_s^2+d_sB_s$, and leading parameter $X_s=\sqrt{n_s\log_2 n_s}$ (up to ceilings and the small-value guard in the script). By `cost.tex`, the bit time per prefix count is bounded by $\operatorname{poly}(n)(R_0^3+R_0^2\,2^{O(d_s)}X_s^{3d_s})$ with leading $\log_2$ exponent $2\sqrt6\,X_s$; the CRT height in characteristic $q$ is
$$
H_s(q,m)=1+2n_q+E_s\lceil\log_2(mq)\rceil+(m-1)E_s\lceil\log_2 A_{\nu,s}\rceil,
\qquad A_{\nu,s}\le2R_{0,s}q,\quad R_{0,s}=(E_s+1)(n_q+1)^{10}.
\tag{1.14}
$$
This is C10 (14.4) applied to component order $s$ in the same ring $R$ of characteristic $q$. The number of auxiliary primes is $\Theta(H_s/\log s)$, and the $q$-controlled factors $n_q$ and $\lceil\log_2 A_{\nu,s}\rceil$ remain; relative to a hypothetical ring of characteristic $s$, the height has overhead $\approx n_q/n_s=1/\delta_s$ with $\delta_s=\log s/\log r$.

**Full-order vs recursion.** Full-order evaluation on order $r$ has leading $\log_2$ cost $2\sqrt6 X_r$. A decomposition into leaves $r_1,\dots,r_k$ with product $r$ has total cost dominated by the largest leaf evaluator:
$$
\log_2 C_Q=2\sqrt6\max_{1\le j\le k}X_{r_j}+O(\log k+\text{lower terms})
=2\sqrt6\,X_r\max_j\sqrt{\delta_j}\,(1+o(1)),
\qquad \delta_j=\frac{\log r_j}{\log r}.
\tag{1.15}
$$
For equal $k$-splitting this is $1/\sqrt k$; for complete prime peeling it is $\sqrt{\log p_{\max}/\log r}$ where $p_{\max}$ is the largest prime factor of $r$; for prime $r$ it is $1$ (no gain). Summing the CRT heights gives $\sum_j H_{r_j}$; for balanced splits this can be enormously smaller than $H_r$ because $E_s$ falls rapidly with $n_s$, but each $H_{r_j}$ still carries the characteristic-$q$ factor, and finite-size digit quantization can make an unbalanced split have $\sum H_{r_j}>H_r$ (see toy $N=202$ and synthetic $240+16$). This leading $X$ reduction is exactly the C10 promised-order scaling (14.3) applied to the largest component $p_{\max}$; it is the PH decomposition gain, not a new projector gain.

**Ordinary PH with BSGS/Pollard.** For $r=\prod p_i^{e_i}$, ordinary PH with BSGS in each prime-$p_i$ digit uses
$$
O\!\left(\sum_i e_i(\sqrt{p_i}+\log p_i)\right)
\quad\text{group operations (and }\max_i\sqrt{p_i}\text{ memory)},
\tag{1.16}
$$
with digit lifting; Pollard rho/lambda uses $O(\sqrt r)$ expected group operations and $O(1)$ memory, without needing the factorization. The script's BSGS estimate is $\sum_i e_i(2\lceil\sqrt{p_i}\rceil+2\lceil\log_2 p_i\rceil)$ mults. Replacing BSGS by the analytic evaluator gives cost (1.15) dominated by $2^{2\sqrt6 X_{p_{\max}}}$ (a deterministic subexponential in $p_{\max}$) while ordinary PH stays polynomial in $\log r$ for smooth $r$ and $O(\sqrt{p_{\max}})$ for the dominant prime. For small/moderate toy or practical subgroups, ordinary PH/Pollard is far faster (e.g. $r=24$: PH estimate 26 group mults, Pollard 4.90, versus Hexagon component dimensions $d=2,B=2,E=20$ with huge CRT constants). For huge prime-order components the analytic evaluator is asymptotically smaller than $\sqrt{p_{\max}}$ but remains the C10 promised-order refinement only; no practical or `O(n^(1/3))`/ECDLP claim is made.

---

## 2. Controls and failure modes

All controls are exact in the same rings/groups and all expected outcomes were observed (0 unexpected failures). Counts are from `c11_coset_projector_output.txt`.

1. **Invalid order claims.**
   - *Divisible by characteristic $p$:* $r^{-1}\bmod q$ does not exist. 6 claims rejected in each field ($18$ total; $p$-multiples such as $p,2p,\dots$).
   - *Too small:* $r'=r/\ell$ for each prime $\ell\mid r$. $g^{r'}\ne1$, so certification rejects; membership $h^{r'}=1$ also falsely rejects true members outside the unique order-$r'$ subgroup: F7 $7$ claims/$19$ false rejects, F16 $22$/$196$, F25 $37$/$319$; total $66$ claims, $534$ member false rejects.
   - *Proper multiples:* $r'=rm$ ($m>1$, including $r'\nmid M$). $g^{r'}=1$ passes the first test, but some prime $\ell\mid m$ has $g^{r'/\ell}=1$ and exactness certification rejects: F7 $16$ claims, F16 $52$, F25 $144$; total $212$ rejected. When $r'\mid M$, the membership shortcut $h^{r'}=1$ falsely accepts nonmembers of $\langle g\rangle$: F7 $18$, F16 $84$, F25 $386$; total $488$ false accepts. The projector would still be $0$ for those nonmembers on $0\le i<r'$ (since $h^{r'}=1$ and $h\notin\langle g\rangle$), but no hit exists and the membership shortcut is invalid.
   - *Non-annihilating:* $r'=r+1$ gives $g^{r'}=g\ne1$ for $r>1$: F7 $5$, F16 $14$, F25 $23$ claims rejected ($42$ total).
   - *Invalid splits:* $r_1r_2\ne r$ or $r_1\nmid r$; e.g. F7 1, F16 2, F25 5 targeted invalid-split controls all rejected/detected as invalid. Example: in $\mathbb F_{25}^\times$ with $r=24$, claiming $(r_1,r_2)=(5,4)$ has $r_1r_2=20\ne24$; raising $g$ to $r_2=4$ gives order $24/\gcd(24,4)=6\ne5$, so the order-$5$ projector hypothesis fails.
   - *Nuance:* $r\nmid M$ alone is not the sharp obstruction. If $\gcd(r,q)=1$, $g^r=1$, $h^r=1$ and $\gcd(r,M)=\operatorname{ord}(g)$ (e.g. $\mathbb F_7$, $g$ of order $2$, $r=10$), the indicator (1.4) can still hold for the $r$ positions; what fails is claiming exact order $r$: the exactness test (1.1) rejects $r=10$ because $g^{10/5}=g^2=1$. The robust theorem is therefore: verify (1.1) for exact order, or restrict to a common verified annihilating exponent with $\gcd(r,q)=1$ and $g^r=h^r=1$ for the raw indicator.

2. **Nonmember target ($h^r\ne1$).** Membership must be checked before using (1.3)/(1.6). In the field tests all $368$ nonmember pairs failed $h^r=1$; for every split, $h_1^{r_1}=h^r\ne1$, so component membership rejects all $1126$ nonmember split checks, and the *unverified* restricted projector was nonzero in all $3664$ nonmember $i$-tests (indeed for $z=g_1^ih_1^{-1}$ with $h^r\ne1$, $z^{r_1}=h^{-r}\ne1$ and $z-1$ is a unit, so the geometric sum is a unit and nonzero). Cyclic groups: $2283$ nonmember pairs, $6869$ split checks rejected, $26115$ nonmember $i$-tests all nonzero. Large-prime cyclic groups: primitive-root targets outside $C_N$ rejected for $N=202,303,404$; outside-$C_N$ controls passed for all $7$ small $N$ where $\mathbb F_\ell^\times\supsetneq C_N$ (when $\ell-1=N$, $\mathbb F_\ell^\times=C_N$ has no outside element).

3. **Noncoprime splits.** For $r=4$ split $2\cdot2$, $r=8$ split $2\cdot4$, $r=12$ split $2\cdot6$, $r=24$ split $2\cdot12$, etc., Theorem 2 still holds and target update recovers the log. Naive CRT (1.10) fails because $r_2^{-1}\bmod r_1$ does not exist: all $6288$ cyclic member noncoprime split checks hit this failure; the simultaneous solution set has $\gcd(r_1,r_2)\ge2$ residues modulo $r$ (the script records ambiguity sum $18544$ over these checks). Field tests include $936$ member noncoprime split checks (all recovered correctly); F25 examples $(r,r_1,r_2,\gcd)=(4,2,2,2),(8,2,4,2),(12,2,6,2),(24,2,12,2)$.

4. **Zero target.** $h=0$ is not in $\mathbb F_q^\times$: $\hat h^{-1}$ does not exist, $0^r=0\ne1$, so all field checks reject ($12$ F7, $30$ F16, $48$ F25 = $90$ field checks; $15$ cyclic zero-target checks reject $0\notin\mathbb F_\ell^\times$). The identity target $h=1$ (zero exponent $x=0$) is included among all member pairs and recovers residue $0$ correctly in every split. Large-prime nonmember controls are in §2 item 2.

5. **Membership and component checks.** Field membership $837/837$ exact, cyclic membership $5772/5772$ exact; component membership checks $3765$ field ($2639$ member + $1126$ nonmember) and $24712$ cyclic; component base order checks $185$ field and $1035$ cyclic, all passed. Every member split satisfies pair-sum $\sum_{i<r_1}Q_{r_1}(i)=1$ ($2639$ field, $17843$ cyclic) and both the original and power-raised projector forms agree at every $i$ ($20439$ field, $166632$ cyclic checks). Target update checks passed $2639$ field ($2639$ also in ring $R$; identity $x=x_1+r_1t$ $2639$) and $17843$ cyclic; coprime CRT reconstructions passed $11555$ cyclic checks.

---

## 3. Exact toy verification

### 3.1 Finite fields $\mathbb F_7^\times,\mathbb F_{16}^\times,\mathbb F_{25}^\times$

Same exact Galois-ring setup as C10: $\mathbb F_7$: $p=7,m=1,F=Y$; $\mathbb F_{16}$: $p=2,m=4,F=Y^4-Y-1$; $\mathbb F_{25}$: $p=5,m=2,F=Y^2-3$; $R=(\mathbb Z/q\mathbb Z)[Y]/(F)$, Teichmüller arithmetic exact. Every nonzero pair $(g,h)$ and every divisor split $r=r_1r_2$ (including trivial $(1,r),(r,1)$ and all noncoprime splits) was tested for all $0\le i<r_1$.

| Field | pairs | members | nonmembers | member splits | nonmember splits | member $i$-tests | nonmember $i$-tests (nonzero) | target updates | equiv checks | recursive recoveries / calls / $i$-tests |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| $\mathbb F_7$ | 36 | 21 | 15 | 65 | 25 | 175 | 41 | 65 | 216 | 21 / 32 / 82 |
| $\mathbb F_{16}$ | 225 | 147 | 78 | 533 | 142 | 3025 | 350 | 533 | 3375 | 147 / 266 / 1078 |
| $\mathbb F_{25}$ | 576 | 301 | 275 | 2041 | 959 | 13575 | 3273 | 2041 | 16848 | 301 / 1056 / 2370 |
| **Total** | **837** | **469** | **368** | **2639** | **1126** | **16775** | **3664** | **2639** | **20439** | **469 / 1354 / 3530** |

All $469$ member pairs also passed canonical prime-by-prime recursive full-log recovery (`recursive_full_log_recoveries=469`, final verification $469/469$; recursive component calls $1354$, recursive projector $i$-tests $3530$; full recursion overhead in §5). Splits include coprime ($1703$ member checks) and noncoprime ($936$ member checks). Failures: $0$ in all rows.

### 3.2 Cyclic groups $C_N$ embedded in $\mathbb F_\ell^\times$

For each $N$, the script finds the least prime $\ell\equiv1\pmod N$, embeds $C_N=\langle z\rangle$ with $z$ of exact order $N$, and exhausts all $g,h\in C_N$, all $0\le i<\operatorname{ord}(g)$, and all divisor splits of $r=\operatorname{ord}(g)$.

| $N$ | $\ell$ | pairs | members | nonmembers | member splits | nonmember splits | member $i$-tests | nonmember $i$-tests (all nonzero) | recursive calls / $i$-tests / recoveries |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 4 | 5 | 16 | 11 | 5 | 29 | 7 | 63 | 9 | 18 / 36 / 11 |
| 6 | 7 | 36 | 21 | 15 | 65 | 25 | 175 | 41 | 32 / 82 / 21 |
| 8 | 17 | 64 | 43 | 21 | 157 | 43 | 543 | 81 | 114 / 228 / 43 |
| 9 | 19 | 81 | 61 | 20 | 175 | 32 | 727 | 56 | 114 / 342 / 61 |
| 10 | 11 | 100 | 63 | 37 | 205 | 65 | 847 | 153 | 102 / 384 / 63 |
| 12 | 13 | 144 | 77 | 67 | 377 | 163 | 1575 | 369 | 192 / 450 / 77 |
| 15 | 31 | 225 | 147 | 78 | 533 | 142 | 3025 | 350 | 266 / 1078 / 147 |
| 16 | 17 | 256 | 171 | 85 | 797 | 243 | 4511 | 705 | 626 / 1252 / 171 |
| 18 | 19 | 324 | 183 | 141 | 875 | 367 | 5089 | 1175 | 464 / 1270 / 183 |
| 20 | 41 | 400 | 231 | 169 | 1189 | 431 | 7623 | 1377 | 598 / 1856 / 231 |
| 24 | 73 | 576 | 301 | 275 | 2041 | 959 | 13575 | 3273 | 1056 / 2370 / 301 |
| 25 | 101 | 625 | 521 | 104 | 1541 | 184 | 15621 | 504 | 1020 / 5100 / 521 |
| 27 | 109 | 729 | 547 | 182 | 2119 | 446 | 20167 | 1622 | 1572 / 4716 / 547 |
| 30 | 31 | 900 | 441 | 459 | 2665 | 1385 | 21175 | 5825 | 1092 / 3822 / 441 |
| 36 | 37 | 1296 | 671 | 625 | 5075 | 2377 | 45801 | 10575 | 2352 / 5958 / 671 |
| **Total** | | **5772** | **3489** | **2283** | **17843** | **6869** | **140517** | **26115** | **9618 / 28944 / 3489** |

All $3489$ member pairs recovered their full log recursively and passed final verification; all $5772$ membership tests, $24712$ component membership tests, $1035$ component base-order checks, $166632$ original-vs-power-form checks, $17843$ pair sums/target updates, $11555$ coprime CRT reconstructions passed; $6288$ noncoprime member split checks had the naive CRT inverse fail as expected and all succeeded by target update. Failures: $0$. These $N$ include pure repeated prime powers $4,8,9,16,25,27$, coprime products $6,10,12,15,20,24,30,36$, and many proper subgroups ($g=z^a$ with $\gcd(a,N)>1$).

### 3.3 Large-prime-factor cyclic controls ($P=101$)

Selected targets (9 per group) in $C_N$ for $N=202=2\cdot101$, $303=3\cdot101$, $404=4\cdot101$:

- $N=202$ ($\ell=607$): residue mod $101$ $i$-tests $=909$, fails $0$; full logs recovered $9/9$; full-order projector $i$-tests $202$, fails $0$; outside-$C_N$ nonmember rejected; trial factorization of $N$ $5$ divisor tests, factors $((2,1),(101,1))$.
- $N=303$ ($\ell=607$): residue $i$-tests $909$, fails $0$; recovered $9/9$; full-order $i$-tests $303$, fails $0$; trial factorization $5$ tests, factors $((3,1),(101,1))$.
- $N=404$ ($\ell=809$): residue $i$-tests $909$, fails $0$; recovered $9/9$; full-order $i$-tests $404$, fails $0$; trial factorization $5$ tests, factors $((2,2),(101,1))$.

Totals: selected targets $27$, residue-mod-$101$ $i$-tests $2727$, full-order projector $i$-tests $909$, full log recoveries $27/27$. Each quotient step recovers $x\bmod 101$ (quasi-full cost since $101$ dominates $202,303,404$), then updates the target and solves the small $2,3,4$ component; the large prime factor cannot be reduced further.

---

## 4. Evaluator dimensions, leading $X$ factor, and CRT heights (**FORMULA**)

All entries below are exact evaluations of the official formulas (1.13)–(1.14) with $q$ the field size and $m$ the extension degree; $X_s=\sqrt{n_s\log_2(\max(2,n_s))}$ (same tiny-value guard as the script), and $H_s(q,m)$ is (1.14) with exact integer $R_{0,s},A_{\nu,s}=2R_{0,s}q$. They are cost-model dimensions, not measured Hexagon runtimes.

### 4.1 Field orders: full order vs canonical prime-leaf decomposition

Leaves are the prime factors of $r$ with multiplicity (complete PH prime-digit decomposition); the "max-leaf" column is the leaf with largest $X$ (here the largest prime $p_{\max}$).

| Field ($q,m$) | $r$ | leaves | full $d,B,D$, boxes, $E$, $H$, $X$ | max-leaf $p$: $d,B,D$, boxes, $E$, $H$, $X$ | #leaf | $\max X_j/X_r$ | $\sum H_j/H_r$ | $\sum E_j/E_r$ | PH digits, $p_{\max}$, BSGS ops, $\sqrt r$ |
| --- | ---: | --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| F7 (7,1) | 2 | [2] | 1,2,2,1,6,25,1.000 | p=2: 1,2,2,1,6,25,1.000 | 1 | 1.000 | 1.0000 | 1.0000 | 1,2,6,1.41 |
| F7 (7,1) | 3 | [3] | 2,2,4,4,20,67,1.414 | p=3: 2,2,4,4,20,67,1.414 | 1 | 1.000 | 1.0000 | 1.0000 | 1,3,8,1.73 |
| F7 (7,1) | 6 | [2,3] | 2,4,4,4,72,223,2.181 | p=3: 2,2,4,4,20,67,1.414 | 2 | 0.649 | 0.4126 | 0.3611 | 2,3,14,2.45 |
| F16 (16,4) | 3 | [3] | 2,2,4,4,20,2109,1.414 | p=3: 2,2,4,4,20,2109,1.414 | 1 | 1.000 | 1.0000 | 1.0000 | 1,3,8,1.73 |
| F16 (16,4) | 5 | [5] | 2,4,4,4,72,8001,2.181 | p=5: 2,4,4,4,72,8001,2.181 | 1 | 1.000 | 1.0000 | 1.0000 | 1,5,12,2.24 |
| F16 (16,4) | 15 | [3,5] | 3,4,6,9,156,17793,2.828 | p=5: 2,4,4,4,72,8001,2.181 | 2 | 0.771 | 0.5682 | 0.5897 | 2,5,20,3.87 |
| F25 (25,2) | 2 | [2] | 1,2,2,1,6,257,1.000 | p=2: 1,2,2,1,6,257,1.000 | 1 | 1.000 | 1.0000 | 1.0000 | 1,2,6,1.41 |
| F25 (25,2) | 3 | [3] | 2,2,4,4,20,851,1.414 | p=3: 2,2,4,4,20,851,1.414 | 1 | 1.000 | 1.0000 | 1.0000 | 1,3,8,1.73 |
| F25 (25,2) | 4 | [2,2] | 2,2,4,4,20,851,1.414 | p=2: 1,2,2,1,6,257,1.000 | 2 | 0.707 | 0.6040 | 0.6000 | 2,2,12,2.00 |
| F25 (25,2) | 6 | [2,3] | 2,4,4,4,72,3179,2.181 | p=3: 2,2,4,4,20,851,1.414 | 2 | 0.649 | 0.3485 | 0.3611 | 2,3,14,2.45 |
| F25 (25,2) | 8 | [2,2,2] | 2,4,4,4,72,3179,2.181 | p=2: 1,2,2,1,6,257,1.000 | 3 | 0.459 | 0.2425 | 0.2500 | 3,2,18,2.83 |
| F25 (25,2) | 12 | [2,2,3] | 3,4,6,9,156,7031,2.828 | p=3: 2,2,4,4,20,851,1.414 | 3 | 0.500 | 0.1941 | 0.2051 | 3,3,20,3.46 |
| F25 (25,2) | 24 | [2,2,2,3] | 3,4,6,9,156,7031,3.407 | p=3: 2,2,4,4,20,851,1.414 | 4 | 0.415 | 0.2307 | 0.2436 | 4,3,26,4.90 |

Observations: prime orders have ratio $1$ and no decomposition; composite orders split their leading $X$ coefficient (e.g. F25 $r=24$: $3.407\to1.414$, ratio $0.415$; F25 $r=8=[2,2,2]$: ratio $0.459$ at tiny $n$; in the large-$n$ regime the leading ratio is $\max_j\sqrt{\delta_j}$ up to log-log/ceiling corrections, e.g. equal $k=3$ gives roughly $1/\sqrt3$ before those corrections). Cumulative CRT heights and $E$ sums fall much faster than the leading factor in these smooth toy groups. All these reductions are identical to substituting the restricted evaluator into PH components.

### 4.2 Large-prime-factor cyclic groups

| $N$ | $\ell$ | leaves | full $d,B,D$, boxes, $E$, $H$, $X$ | max-leaf $p$: $d,B,D$, boxes, $E$, $H$, $X$ | #leaf | $\max X_j/X_N$ | $\sum H_j/H_N$ | $\max H_j/H_N$ | PH digits, $p_{\max}$, BSGS, $\sqrt N$ |
| ---: | ---: | --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| 202 | 607 | [2,101] | 3,8,6,9,600,6021,4.899 | p=101: 3,8,6,9,600,6021,4.433 | 2 | 0.905 | 1.0135 | 1.0000 | 2,101,42,14.21 |
| 303 | 607 | [3,101] | 3,8,6,9,600,6021,5.341 | p=101: 3,8,6,9,600,6021,4.433 | 2 | 0.830 | 1.0367 | 1.0000 | 2,101,44,17.41 |
| 404 | 809 | [2,2,101] | 3,8,6,9,600,6021,5.341 | p=101: 3,8,6,9,600,6021,4.433 | 3 | 0.830 | 1.0269 | 1.0000 | 3,101,48,20.10 |

Because $P=101$ and $N=202,303,404$ fall in the same digit bin ($d=3,B=8,E=600$), each component with $p=101$ has the same $H=6021$ as the full order; total CRT height actually rises by $1.4$–$3.7\%$ at this toy scale while the leading $X$ ratio is $0.905/0.830/0.830$ (near $\sqrt{\log P/\log N}$). The dominant prime $P=101$ cannot be decomposed; PH-BSGS/Pollard costs ($42$–$48$ / $14.2$–$20.1$ group ops) are tiny versus the full Hexagon evaluator's constants.

### 4.3 Synthetic Hexagon scaling ($n=256,512,1024$, $m=1$)

Same characteristic $q=2^n$ for full and components; component orders use $n_i$ bits summing to $n$ ($R_i=2^{n_i}$), official digits/height (1.13)–(1.14). Full row: $n=256$ has $d=10,B=67108864$ ($2^{26}$), $\log_2E=58.64$, $\log_2H=66.64$, $H=115292150632483389953$; $n=512$: $d=13,B=1099511627776$, $\log_2E=87.40$, $\log_2H=96.40$; $n=1024$: $d=17,B=2305843009213693952$, $\log_2E=130.17$, $\log_2H=140.17$.

| $n$ | split ($n_i$) | max-comp $d,B$ | $\log_2E_{\rm comp}$ | $\log_2H_{\rm comp}$ | $\max X_j/X_r$ | $\sum H_j/H_r$ | $H_{\rm comp}(q)/H_{\rm comp}(\text{char }2^{n_i})$ |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 256 | 128+128 | 7, 524288 | 43.61 | 51.61 | 0.661 | 0.0001 | 2.000 |
| 256 | 85+85+86 | 6, 32768 | 35.17 | 43.17 | 0.519 | 0.0000 | 2.977 |
| 256 | 4×64 | 6, 2048 | 27.17 | 35.17 | 0.433 | 0.0000 | 4.000 |
| 256 | 192+64 | 8, 16777216 | 54.00 | 62.00 | 0.843 | 0.0400 | 1.333 |
| 256 | 240+16 | 9, 134217728 | 60.34 | 68.34 | 0.963 | **3.2400** | 1.067 |
| 512 | 256+256 | 10, 67108864 | 58.64 | 67.64 | 0.667 | 0.0000 | 2.000 |
| 512 | 170+170+172 | 8, 4194304 | 50.00 | 59.00 | 0.526 | 0.0000 | 2.977 |
| 512 | 4×128 | 7, 524288 | 43.61 | 52.61 | 0.441 | 0.0000 | 4.000 |
| 512 | 384+128 | 11, 34359738368 | 76.92 | 85.92 | 0.846 | 0.0007 | 1.333 |
| 512 | 480+32 | 12, 1099511627776 | 87.17 | 96.17 | 0.963 | 0.8521 | 1.067 |
| 1024 | 512+512 | 13, 1099511627776 | 87.40 | 97.40 | 0.671 | 0.0000 | 2.000 |
| 1024 | 341+341+342 | 11, 4294967296 | 70.92 | 80.92 | 0.530 | 0.0000 | 2.994 |
| 1024 | 4×256 | 10, 67108864 | 58.64 | 68.64 | 0.447 | 0.0000 | 4.000 |
| 1024 | 768+256 | 15, 4503599627370496 | 111.81 | 121.81 | 0.848 | 0.0000 | 1.333 |
| 1024 | 960+64 | 16, 1152921504606846976 | 128.00 | 138.00 | 0.964 | 0.2215 | 1.067 |

Key readings: (i) the leading $X$ ratio follows $\max_j\sqrt{\delta_j}$ up to ceilings ($1/\sqrt2\approx0.707$ at $n=256$ gives $0.661$; $1/2=0.5$ at $4\times64$ gives $0.433$; $15/16$ split gives $0.963\approx\sqrt{15/16}=0.968$); (ii) balanced splits reduce total CRT height by $>10^4$ at $n=256$, while near-full unbalanced splits can *increase* it ($240+16$: $H_{\rm comp}=2^{68.34}>H_{\rm full}=2^{66.64}$ due to digit bin $d=9,B=2^{27}$, sum ratio $3.24$); (iii) the $q$-controlled overhead $H_{\rm comp}(q)/H_{\rm comp}(\text{char }2^{n_i})$ equals $1/\delta_i$ ($2.0,2.98,4.0,1.33,1.07$), confirming C10's warning that component heights remain characteristic-$q$ controlled; (iv) all of this is standard PH component splitting; the quotient-coset projector contributes only the equality indicator on each component.

### 4.4 Extension degrees $m=1,2,7$ at $n=256$, split $128+128$

| $m$ | $H_{\rm full}$ | $H_{\rm leaf}$ (each, char $q=2^{256}$) | $2H_{\rm leaf}$ | $2H_{\rm leaf}/H_{\rm full}$ | $H_{\rm leaf}(q=2^{256})/H_{\rm leaf}(\text{char }2^{128})$, $m=1$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 115292150632483389953 | 3448069404230145 | 6896138808460290 | 0.000060 | 2.000e+00 |
| 2 | 294085056105514271233 | 8593235468354049 | 17186470936708098 | 0.000058 | — |
| 7 | 1186698503580444262913 | 34278658725642753 | 68557317451285506 | 0.000058 | — |

For $m=1$, exact full $H=115292150632483389953$, leaf $H(\text{char }q)=3448069404230145$, leaf $H(\text{char }2^{128})=1724034702115073$, ratio exactly $2.000$ (the $n_q/n_r$ overhead); the giant reduction versus $H_{\rm full}$ comes from $E$ falling with the component digit range, not from removing the $q$-controlled factor. The same pattern holds for $m=2,7$ (growth term $(m-1)E\lceil\log_2A_\nu\rceil$ scales linearly with $E$ and retains $q$).

---

## 5. Complete cost accounting and factorization/order scenarios

### 5.1 Charged polynomial overhead (exact toy counts)

From `c11_coset_projector_output.txt` §6:

- **Membership** $h^r=1$: $837$ field tests, $3855$ binary-powering multiplications (plus nonzero-target check); $0$ failures. Cyclic small groups: $5772$ membership tests, plus $24712$ component membership checks; all pass.
- **Order certification** over all $45$ field elements $g$ with supplied factorization: $45$ claims, $111$ exponentiations ($g^r=1$ plus $g^{r/\ell}\ne1$ per distinct prime $\ell\mid r$; $r=1$ has none), $407$ powering multiplications. Without supplied factorization: trial division to factor $r$ costs $42$ divisor tests if repeated per $g$, or $8$ if cached over the $10$ distinct orders ($r\in\{1,2,3,4,5,6,8,12,15,24\}$). At toy sizes this is tiny; asymptotically integer factorization of $r$ is not known polynomial-time, and if $r$ has two large prime factors this charge is real (below).
- **Order not supplied:** factor $M=q-1$ for all three fields costs $4$ trial-divisor tests total, and stripping prime factors from $r=M$ over all $45$ elements costs $108$ exponentiations, $383$ powering multiplications; all recovered exact orders match the enumeration table. Large-prime-field example $p=1000003$: $M=1000002=2\cdot3\cdot166667$; trial-division factorization of $M$ costs $204$ divisor tests (the large prime factor $166667$ is found), and exact order of primitive root $g=2$ costs $3$ exponentially sized pow tests ($56$ powering multiplications). In general unknown order/factorization of $q-1$ costs trial/factorization work or a full-range Hexagon order count at $\delta=1$ as in C10 §III.4 (erasing the promised-order gain); the script charges the toy factor/strip counts explicitly.
- **Large-prime cyclic factorization:** factoring $N=202,303,404$ by trial division costs $5$ divisor tests each; factors $((2,1),(101,1))$, $((3,1),(101,1))$, $((2,2),(101,1))$.
- **Canonical recursive quotient-coset overhead over all $469$ field member pairs** (prime-by-prime peeling; targets recovered $469/469$, final verification $469/469$): $1354$ component calls; $1354$ component base-order checks; $1354$ component membership checks/pows; $2708$ power raisings $g^{r_2},h^{r_2}$; $1354$ next-base pows $g^p$; $786$ target-update pows $g^{-x_1}$ (only when $x_1\ne0$); $469$ final verification pows; $3530$ projector $i$-tests; $10366$ ring-geometric summand terms ($p^2$ per call); total powering mults overhead $19432$. All charged; these polynomial factors are dwarfed by component evaluator calls in the Hexagon regime, but are far from negligible relative to ordinary PH on toy/small groups.
- **Cyclic small groups recursion:** $3489/3489$ full logs recovered; $9618$ component calls; $28944$ projector $i$-tests; $98172$ geometric terms; $151718$ powering mults overhead; $3489$ final verifications. All pass.

### 5.2 Ordinary PH / Pollard comparison table

`digits` = $\sum e_i$ prime digits; `PH-BSGS` = $\sum e_i(2\lceil\sqrt{p_i}\rceil+2\lceil\log_2 p_i\rceil)$ group mults (plus $O(\log r)$ setup/CRT/verification); Pollard = $\sqrt r$ expected group ops. The `formal q` column is the characteristic parameter $q$ inserted in (1.14) with $m=1$ for that row (it is $7,17,13,25,73,607,607,809,607$, chosen only to exhibit the cost formulas; for actual fields use the field-specific table in §4.1).

| $r$ | formal $q$ ($m=1$) | digits, $p_{\max}$ | PH-BSGS mults | Pollard $\sqrt r$ | full-eval $X_r$ | leaf max $X$ | full aux-prime estimate $\log_2$ | leaf sum aux-prime estimate $\log_2$ |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 7 | 2,3 | 14 | 2.45 | 2.181 | 1.414 | 6.22 | 5.87 |
| 8 | 17 | 3,2 | 18 | 2.83 | 2.181 | 1.000 | 6.95 | 6.94 |
| 12 | 13 | 3,3 | 20 | 3.46 | 2.828 | 1.414 | 7.31 | 6.79 |
| 24 | 25 | 4,3 | 26 | 4.90 | 3.407 | 1.414 | 7.31 | 7.48 |
| 36 | 73 | 4,3 | 28 | 6.00 | 3.938 | 1.414 | 7.53 | 8.07 |
| 202 | 607 | 2,101 | 42 | 14.21 | 4.899 | 4.433 | 9.56 | 9.88 |
| 303 | 607 | 2,101 | 44 | 17.41 | 5.341 | 4.433 | 9.39 | 9.92 |
| 404 | 809 | 3,101 | 48 | 20.10 | 5.341 | 4.433 | 9.39 | 10.00 |
| 101 | 607 | 1,101 | 36 | 10.05 | 4.433 | 4.433 | 9.75 | 9.75 |

The auxiliary-prime estimate is $H/\log_2 r$ (so $\log_2$ of it is shown); for smooth orders the component sum can even exceed the full count at toy size due to ceiling/height quantization, while for balanced synthetic splits at $n=256$ it drops by $\sim10^4$. PH-BSGS/Pollard remain orders of magnitude cheaper at these sizes.

### 5.3 Cases where factorization is not supplied/known, and large prime factor

- **Exact $r$ supplied, factorization omitted:** $r$ must be factored to know leaves/prime factors for certification and splitting. Toy counts: $42$ trial-divisor tests repeated per element or $8$ cached; certification still $45$ claims/$111$ pows/$407$ mults after factorization. Asymptotically factoring an arbitrary $r$ (e.g. product of two large primes) is extra non-polynomial work; if $r$ has a large prime factor $P$, decomposition cannot go below component order $P$, and all work on $P$ remains.
- **Order $r$ not supplied at all:** need factor $M=q-1$ (toy $4$ divisor tests; $p=1000003$ example $204$ divisor tests) and strip prime factors by pow tests (toy $108$ pow tests/$383$ mults; big example $3$ pows/$56$ mults), or run a full-range Hexagon order count at budget $E_q$ ($\delta=1$) as in C10 — dominated by the full-field query. No free order data.
- **Large prime factor $P$:** $r=P\cdot s$ with $P$ dominating $r$ gives leading factor $\max_j X_{r_j}/X_r\approx\sqrt{\log P/\log r}$ close to $1$; the dominant PH/Hexagon cost is the order-$P$ component. Exact large-prime toy tests ($N=202,303,404$, $P=101$) recover all $27$ selected logs and all residue $i$-tests ($2727$, fails $0$), with full-order comparison $909$ $i$-tests fails $0$; dimensions in §4.2 show leaf $p=101$ already has the same $d=3,B=8,E=600,H=6021$ as the full toy order and total $H$ slightly larger, so only the leading $X$ factor ($0.905/0.830/0.830$) improves slightly. For a huge prime $P$, the best recursive projector reduces to the C10 promised-order theorem on $P$, not to a new algorithm.
- **Repeated prime powers:** $r=8=[2,2,2]$, $12=[2,2,3]$, $16$ etc. fully peel to prime leaves; leaf count is $e=\log_p r$, sum costs dominated by $T_{\rm eval}(p)$; e.g. F25 $r=8$ full $X=2.181$ vs leaf $X=1.000$ (toy ratio $0.459$; the large-$n$ equal-three-way factor is roughly $1/\sqrt3$ before log-log/ceiling corrections), $H$ ratio $0.2425$; cyclic $N=16$ has recursive calls $626$, $i$-tests $1252$, $171$ recoveries all pass; $N=25,27$ likewise. Balanced split $p^ap^b$ is valid but stopping at a composite prime-power leaf is asymptotically worse than full prime peeling (e.g. $e=4$: one half-split gives leading $\sqrt{1/2}$ vs full four-leaf peeling $1/\sqrt4=1/2$; both still PH with different leaves).

---

## 6. Final verdict, stopping rule, and deliverables

1. **Exact restricted theorem retained.** The promised-order indicator (Theorem 1) and its quotient-coset restriction (Theorem 2) are proved and verified exactly in $\mathbb F_7^\times,\mathbb F_{16}^\times,\mathbb F_{25}^\times$ (in the Hexagon Galois ring $R$) and in $15$ cyclic groups $C_N$: all $469+3489$ member pairs recover residues/full logs, all $16775+140517$ member $i$-tests give exact indicators, all pair sums/equivalence/target-update/CRT checks pass, $0$ unexpected failures; nonmember, zero-target, invalid-order, noncoprime-CRT controls all behave as expected.
2. **Accounting is identical to Pohlig–Hellman + same evaluator.** By Proposition 3 the recursion's leaves, component pairs, raising exponents, membership/certification checks, target updates, CRT, and verification are exactly those of PH solved component-by-component by the restricted-order Hexagon evaluator $\mathcal E$. Cost is $\sum_j C_{\mathcal E}(r_j)+$ charged polynomial overhead; no additional analytic projector savings exist.
3. **Comparison to full-order evaluation.** Recursion reduces the leading $X$ coefficient to $\max_j X(r_j)$ (factor $\max_j\sqrt{\delta_j}$; toy F25 $r=24$: $0.415$, synthetic equal 2-split: $\approx0.66$, equal 4-split: $\approx0.43$) and balanced-split CRT heights drop by orders of magnitude, but this is the standard PH component split; near-full/unbalanced splits can increase total height at finite $n$ (synthetic $240+16$: $3.24\times$; toy $N=202$: $1.0135\times$), and each component height remains $q$-controlled by factor $\approx1/\delta_j$. Ordinary PH BSGS/Pollard is far faster on small/smooth toy and practical subgroups; for a huge prime factor $P$, recursion stops at $P$ and reproduces the C10 promised-order refinement only.
4. **Stopping rule applied:** **STOP as an independent algorithmic improvement.** Retain as a correct conditional PH-decomposition theorem for the restricted analytic projector; do not present it as a new DLP algorithm, and make no `O(n^(1/3))`, ECDLP, or new Hexagon leading-constant claim.
5. **Runtime and files.** `c11_coset_projector_toy.py` deterministic Python 3.13 stdlib, saved run **1.292 s** (`<2 min`), output saved in `c11_coset_projector_output.txt`; no existing workspace file modified. Deliverables:
   - `C11_COSET_PROJECTOR_OPTION.md`
   - `c11_coset_projector_toy.py`
   - `c11_coset_projector_output.txt`
