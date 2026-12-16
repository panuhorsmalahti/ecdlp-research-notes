# m=2 characteristic-\(p\) section/extraction follow-up

**Status:** focused follow-up note (15 Dec 2026). No existing file was modified.
Companion tiny script/output: `char_p_m2_toy.py` / `char_p_m2_output.txt`
(deterministic, runtime ~0.3 s, exact arithmetic mod \(p\), tiny \(p\le17\) plus one
\(p=101\) resultant check). Scope: ordinary prime-field, \(m=2\), synthetic Semaev
\(S_3\) on \(y^2=x^3+ax+b\) with \(A\subset\mathbb F_p\), plus a checked actual
fixture \(T101\). Not a DLP solver; **no \(O(n^{1/3})\) algorithm is claimed or
implied.**

---

## Verdict

1. **For the scalar \(m=2\) count, genuinely sublinear-in-\(p\) algorithms already
   exist, but not as a Cartier transition.** Resultant/product-tree elimination
   decides reachability (and counts zeros mod \(p\) after multiplicity handling) in
   \(\widetilde O(B)\) field operations, entirely independent of \(p\); the toy
   matches brute force on all tested \(T\) for \(p=11,13,17\) and for \(T101\).
   Sequential one-variable-at-a-time binary decimation gives an \(\widetilde
   O(pB^2)\) extraction (linear in \(p\), factor \(p\) better than the dense
   \(p^2B^2\) box). A partial-fraction split separates \(Q_A\)-poles, whose
   exponents collapse mod \(p\) because \(a^{p-1}=1\) for \(a\in\mathbb F_p^*\),
   from the algebraic \(S_T^*\)-curve part whose reduced univariate rational
   degree is exactly \(2(n+1)=\Theta(p)\); this gives an \(\widetilde O(p+B)\)
   scalar extraction after fast polynomial arithmetic, still linear in \(p\).
2. **No sublinear-in-\(p\) *section transition* or compressed Cartier module of size
   \(o(B^2)\) is found.** The fixed-denominator ambient numerator space has
   dimension \(D=(B+2)^2=\Theta(B^2)\) (symmetric target section only halves it to
   \(D_{\rm sym}=(B+2)(B+3)/2=\Theta(B^2/2)\)); the direct transition box is
   \(\Theta(p^2B^2)\); full simultaneous sign-halving is also \(\Theta(p^2B^2)\)
   (measured degree progression \(3\to6\to12\to24\) per variable at \(p=5,B=1\)).
   The partial-fraction curve reciprocal \(h_n(z_2)=[z_1^n]1/S_T^*(z_1,z_2)\)
   has reduced numerator/denominator degrees growing exactly linearly in \(n\)
   (e.g. at \(p=13,n=24\): \((48,50)\), denominator \(=2(n+1)\)). The algebraic
   reason Frobenius does not collapse the curve part is that
   \(\lambda(z_2)^p\) is a root of \(S_T^*(\cdot,z_2^p)\), **not** the conjugate
   root over \(\mathbb F_p(z_2)\); only the grid poles \(z_1=1/a\) with
   \(a\in\mathbb F_p^*\) enjoy \(a^p=a\).
3. **Diagonal/Furstenberg and creative-telescoping routes do not give a cheap
   transition.** Diagonals of bivariate rational functions are algebraic, but the
   minimal polynomial is generically exponential in denominator degree
   (Bostan–Dumont–Salvy 2015), and the Bostan–Christol–Dumas char-\(p\)
   coefficient algorithm has \(\widetilde O(p)\) precomputation that is
   target-dependent here (cannot be amortised across \(T\)). Generic creative
   telescoping plus Chudnovsky/BSGS gives a genuinely sublinear-in-\(p\)
   \(\widetilde O(\sqrt p\,\mathrm{poly}(B))\) scalar evaluation, but at
   \(p=B^6\) this is \(\gtrsim B^3\), worse than the \(B^2\) grid and the
   \(\widetilde O(B)\) resultant baseline, and it yields no section state.
4. **Special \(S_T/A\) structure helps only at constant/additive order.**
   \(S_3\) is symmetric and bidegree \((2,2)\); the target section
   \(\Lambda_{p-2,p-2}\) acts on symmetric numerators of dimension
   \(\Theta(B^2/2)\) (diagonal-section orbit 8–10 of 10 symmetric states in
   tiny tests). Multiplicative-subgroup \(A\) makes \(Q_A\) 2-sparse and slightly
   lowers supports (e.g. \(H_T^{p-1}\) terms 490 vs 544 at \(p=7,B=2\)),
   but leaves state dimension \(\Theta(B^2)\) and the linear-in-\(p\) curve
   obstruction unchanged.
5. **Proved vs empirical vs open.** Proved are the exact identities/costs for the
   explicit dense, sign-halving/sequential, and partial-fraction recurrences, and
   the resultant decision bound. Empirical are the tiny degree/orbit/support
   measurements. No unconditional lower bound rules out an arbitrary
   sublinear-in-\(p\), sub-\(B^2\) rational coefficient extractor or a hidden
   compressed transition; that remains **open**. Mod-\(p\) residue ambiguity and
   witness-recovery caveats remain for the characteristic-\(p\) route; elimination
   gives exact decision/count for \(m=2\) but does not lift to \(m\ge3\) budgets.

---

## 1. Setup and exact quantities

For \(m=2\), \(S_T(x,y)=S_3(x,y,T)\in\mathbb F_p[x,y]\) has individual degrees
\(d_1=d_2=2\), total degree \(4\), and is symmetric in \(x,y\):
\[
S_T(x,y)=(x-y)^2T^2-2((x+y)(xy+a)+2b)T+(xy-a)^2-4b(x+y).
\]
Its reversal \(S_T^*(z_1,z_2)=z_1^2z_2^2S_T(1/z_1,1/z_2)\) has bidegree
\((2,2)\), constant term \(S_T^*(0,0)=1\) (coefficient of \(x^2y^2\) is \(1\)),
and is symmetric. With \(Q_A(z)=\prod_{a\in A}(1-az)\),
\(P_A=\sum_{a\in A}\prod_{b\neq a}(1-bz)\), \(W_A=P_A/Q_A\), put
\[
H_T(z)=\Bigl(\prod_{i=1}^2 Q_A(z_i)\Bigr)S_T^*(z),\qquad
N_0(z)=\prod_{i=1}^2 P_A(z_i),\qquad
G_T=N_0/H_T.
\]
The fixed-denominator ambient numerator space is
\[
V_{H_T}=\{N:\deg_{z_i}N<\delta_i\}\quad
(\delta_i=\deg_{z_i}H_T=\deg Q_A+2),
\]
of dimension \(D=\delta_1\delta_2\). For generic \(B\gg 2\),
\(D=(B+2)^2=\Theta(B^2)\). Since \(S_T^*\) and \(H_T\) are symmetric, the
needed diagonal section \(\Lambda_{p-2,p-2}\) maps symmetric numerators to
symmetric numerators in the subspace
\[
D_{\rm sym}=\frac{\delta(\delta+1)}{2}=\frac{(B+2)(B+3)}{2}
=\Theta(B^2/2).
\]
The exact coefficient formula is
\[
\Sigma_T=\sum_{x,y\in A}S_T(x,y)^{p-1}
=[z_1^{2(p-1)}z_2^{2(p-1)}]\,
\frac{P_A(z_1)P_A(z_2)S_T^*(z_1^p,z_2^p)}
     {Q_A(z_1)Q_A(z_2)S_T^*(z_1,z_2)},
\]
and \(C_T\equiv B^2-\Sigma_T\pmod p\), where \(C_T\) is the exact ordered grid
zero count (only \(C_T\bmod p\) is obtained from the characteristic-\(p\)
formula). Cartier form: with \(r=(p-2,p-2)\),
\[
\Sigma_T=\sum_{\substack{\alpha\in\operatorname{supp}S_T^*\\
\alpha_i<2}}c_\alpha\,[z_1^{1-\alpha_1}z_2^{1-\alpha_2}]\Lambda_r(G_T),
\qquad
\Lambda_r(G_T)=\frac{\Lambda_r(N_0H_T^{p-1})}{H_T}.
\]
Only the symmetric numerator \(\Lambda_r(N_0H_T^{p-1})\) is needed; however
computing it or a linear functional of it is the extraction problem.

---

## 2. Candidate methods: exact costs and obstructions

### 2.1 Dense Cartier transition (baseline)

\(H_T^{p-1}=H_T(z_1^p,z_2^p)/H_T(z)\) has multidegree
\(((p-1)\delta_1,(p-1)\delta_2)\) and dense box
\[
V_{\rm dense}=\bigl((p-1)\delta_1+1\bigr)\bigl((p-1)\delta_2+1\bigr)
=\Theta(p^2B^2)
\]
field-element positions. There are \(p^2\) section symbols; producing all \(p^2\)
section numerators of length \(D=\Theta(B^2)\) is also \(\Theta(p^2B^2)\) output.
Measured supports in the prior toy are near full box (e.g. \(p=7,B=2\):
\(H_{\rm pow}\) terms 544 of box 625).

### 2.2 Multivariate Bostan–Mori / sign-halving

* **Simultaneous \(m=2\) halving.** Multiplying \(H\) by its four sign variants
  \(H(\pm z_1,\pm z_2)\) makes the denominator even in each variable; in
  \(w_i=z_i^2\) its per-variable degree is \(2\delta_i\). Each halving doubles
  both degrees; after \(T\asymp\log_2 n\asymp\log_2(2p)\) steps the multidegree is
  \(\asymp(p\delta_1,p\delta_2)\), dense box \(\Theta(p^2B^2)\), same order as
  the direct box (factor up to \(4\) from \(\lceil\log_2(2p)\rceil\)).
  Toy trace at \(p=5,B=1,\delta=(3,3)\):
  \((3,3)\to(6,6)\to(12,12)\to(24,24)\).
* **Sequential one-variable-at-a-time BM.** Decimate \(z_1\) for
  \(T=\operatorname{bitlength}(n_1)\approx\log_2(2p)\) steps, keeping
  \(z_2\) as a coefficient field, then set \(z_1\)-index to \(0\) and do
  univariate BM in \(z_2\). At step \(t\) the multidegree is exactly
  \((\delta_1,2^t\delta_2)\) generically (no leading cancellation for odd
  \(p\)); the dense bivariate objects have size
  \(O(\delta_1 2^t\delta_2)\). Summing the geometric sizes gives
  \[
  \widetilde O(p\delta_1\delta_2)=\widetilde O(pB^2)
  \]
  field operations and space, and the final univariate denominator degree is
  \(\Theta(pB)\). This is a factor-\(p\) improvement over the dense/simultaneous
  box but still **linear in \(p\)**.
  Toy exactness: all six tested \((p,B,A,T)\) rows match
  \((B^2-\text{zeros})\bmod p\); trace at \(p=7,B=2,\delta=(4,4)\):
  deg-\(z_2\) of denominator \(4,8,16,32,64\) over 4 steps, with final
  univariate numerator/denominator degrees \((75,64)\).

### 2.3 Partial fraction in \(z_1\), Frobenius collapse of grid poles, curve obstruction

Write \(F(z_1,z_2)=B(z_1,z_2)\,P_A(z_2)S_T^*(z_1^p,z_2^p)/Q_A(z_2)\) with
\(B=P_A(z_1)/(Q_A(z_1)S_T^*(z_1,z_2))\). Over the field \(\mathbb F_p(z_2)\),
partial fraction in \(z_1\) gives two types of poles:

* **Grid poles** \(z_1=1/a\), \(a\in A\), from \(Q_A\). Since
  \(P_A/Q_A=\sum_{a\in A}1/(1-az_1)\), the partial-fraction coefficient is
  \(1/(1-az_1)\cdot 1/S_T^*(1/a,z_2)\), and \(S_T^*(1/a,z_2)\) is a
  quadratic polynomial in \(z_2\) with coefficients in \(\mathbb F_p\). The
  \(z_1\)-coefficient contributes \(a^n/S_T^*(1/a,z_2)\). Here
  \(n\in\{p-2,2p-2\}\), and for \(a\in\mathbb F_p^*\),
  \[
  a^{p-1}=1\quad\Longrightarrow\quad a^{n}\in\{1,a^{-1}\},
  \]
  independent of \(p\) (checked for \(p=11,13,17\)). Summing over \(A\) puts
  this part over a common denominator \(D(z_2)=\prod_{a\in A}S_T^*(1/a,z_2)\)
  of degree \(2B\); after multiplying by \(P_A/Q_A\) the denominator degree is
  \(3B+O(1)\), and coefficient extraction in \(z_2\) (after reducing
  \(z_2^p\bmod\) denominator in \(\widetilde O(B\log p)\)) costs
  \(\widetilde O(B\log p)\) with fast product trees (naive \(O(B^2)\)).
  The grid-pole contribution is therefore genuinely \(p\)-independent up to
  \(z^p\)-reduction.
* **Algebraic/Semaev curve poles** \(z_1=\lambda(z_2)\), roots of the quadratic
  \(S_T^*(z_1,z_2)=0\). Here \(\lambda(z_2)\in\overline{\mathbb F_p(z_2)}\) is
  algebraic of degree \(2\), and the \(z_1\)-coefficient needs
  \(\lambda(z_2)^{-(n+1)}\) with \(n+1=p-1\) or \(2p-1\). Unlike the constant
  grid roots, \(\lambda(z_2)^p\) is **not** the conjugate root over
  \(\mathbb F_p(z_2)\): the \(p\)-th power map sends \(z_2\mapsto z_2^p\), so
  \(\lambda(z_2)^p\) satisfies \(S_T^*(\cdot,z_2^p)=0\), a different quadratic.
  Equivalently, \(h_n(z_2)=[z_1^n]1/S_T^*(z_1,z_2)\) satisfies the order-2
  recurrence with coefficients \(c_0,c_1,c_2\in\mathbb F_p[z_2]\) of degree
  \(\le2\):
  \[
  c_0h_n+c_1h_{n-1}+c_2h_{n-2}=0,
  \qquad h_0=1/c_0,
  \]
  giving the exact unreduced representation \(h_n=u_n/c_0^{n+1}\) with
  \(\deg u_n=O(n)\), \(\deg c_0^{n+1}\le2(n+1)\). The toy finds gcd \(=1\) and
  reduced denominator degree exactly \(2(n+1)\):
  \[
  \begin{array}{c|cc}
  p & n=p-2:\ (\deg\operatorname{num},\deg\operatorname{den}) &
        n=2p-2:\ (\deg\operatorname{num},\deg\operatorname{den})\\
  \hline
  5 & (6,8) & (16,18)\\
  7 & (10,12) & (24,26)\\
  11 & (17,20) & (40,42)\\
  13 & (21,24) & (48,50)
  \end{array}
  \]
  Thus the curve part's rational denominator degree is \(\Theta(n)=\Theta(p)\).
  When combined with the degree-\(O(B)\) grid denominators and coefficient
  numerator, reduction and univariate BM cost
  \(\widetilde O(p+B)\) field operations (with fast polynomial arithmetic;
  naive variants add factors \(B\)), still **linear in \(p\)**. This route is
  not sublinear in \(p\); it only isolates where the \(p\)-dependence sits.
  The grid-pole part alone is not the full count — dropping the curve part
  changes the result.

### 2.4 Diagonal / Furstenberg algebraic-series algorithms

For bivariate rational \(F(z_1,z_2)\), the diagonal
\(D(t)=\sum_n[z_1^nz_2^n]F\,t^n\) is algebraic; Furstenberg expresses it as a
residue/constant term of \(F(z,t/z)\). Two obstructions:

* **Equation size.** For general bivariate rational input of denominator degree
  \(d\), the diagonal's minimal polynomial has size generically exponential in
  \(d\) (Bostan–Dumont–Salvy 2015, *Algebraic Diagonals and Walks*). Here
  \(\deg H_T\asymp B\), so constructing the algebraic equation is not
  polynomial in \(B\) in the generic case; the special factor \(S_T^*\) has
  fixed bidegree \((2,2)\) but the product \(Q_A(z_1)Q_A(z_2)\) contributes
  degree \(B\).
* **Algorithmic \(p\)-cost.** Even with an algebraic equation in hand, the
  Bostan–Christol–Dumas (2016) characteristic-\(p\) algorithm computes the
  \(N\)-th coefficient with arithmetic complexity linear in \(\log N\) after
  a precomputation quasi-linear in \(p\) (their diagonal/Cartier-section
  proof is exactly the multivariate section mechanism). This precomputation
  depends on the target-specific equation (through \(T\)), so it cannot be
  amortised over targets; per target it is \(\widetilde O(p)\) field
  operations, not sublinear in \(p\). In our m=2 special case the scalar count
  is already \(\widetilde O(B)\) by elimination, so this is strictly worse.

### 2.5 Creative telescoping + fast P-recursive evaluation

Creative telescoping (Hermite reduction for bivariate rational functions)
produces a recurrence in \(n\) of order \(O(B)\) with polynomial coefficients
of degree \(O(B)\) over \(\mathbb F_p\), in polynomial time in \(B\)
(Bostan–Chen–Chyzak–Li). The \(N\)-th term for \(N\sim p\) can be evaluated by
Chudnovsky/baby-step–giant-step for P-recursive sequences in
\[
\widetilde O(\sqrt p\,\mathrm{poly}(B))
\]
field operations. This **is** a generic sublinear-in-\(p\) extraction route
that avoids sign-halving and the \(p^2B^2\) dense box. But at target parameters
\(p\sim B^6\) it is \(\gtrsim B^3\) (times polynomial factors), worse than the
\(B^2\) grid and \(\widetilde O(B)\) resultant baseline; it computes only one
scalar coefficient, the recurrence coefficients are target-dependent
(recomputed per \(T\)), and it gives no compressed Cartier state/transition.
No implementation/timing claim is made; this is a theoretical cost comparison.

### 2.6 Resultant/product-tree decision for \(m=2\) (exact, \(p\)-independent)

For fixed \(A\) and \(T\),
\[
R_T(x)=\prod_{b\in A}S_T(x,b)\in\mathbb F_p[x],\qquad \deg R_T\le 2B,
\]
is built by multiplying \(B\) quadratics (product tree in \(\widetilde O(B)\)),
and \(g_A(x)=\prod_{a\in A}(x-a)\). Then
\[
\exists(a,b)\in A^2:\ S_T(a,b)=0
\iff R_T(a)=0\text{ for some }a\in A
\iff \deg\gcd(R_T,g_A)\ge1.
\]
This is an \(\widetilde O(B)\) field-operation **decision/norm** test with no
dependence on \(p\). Exact count mod \(p\) (or exact integer count) can be
recovered in \(\widetilde O(B)\) with multiplicity/squarefree handling or
batched gcds; the raw resultant alone only decides existence/zero-divisor
status (see the audit corrections in
`CHAR_P_COEFFICIENT_EXTRACTION_AUDIT.md`). Tiny verification: \(0\) mismatches
against brute-force grid zeros for all \(T\) on
\((p,A)=(11,[1,2]),(13,[1,2,3]),(13,[1,3,9]),(17,[2,5,7])\), and \(0\)
mismatches on \(T101\) (\(p=101,a=59,b=6,B=5,T=0..11\)).

This does not yield a Cartier transition or compress the \(B^2\)-state section
module; it uses a different univariate polynomial representation. It is the
reason the m=2 *scalar* problem is already easy/p-independent. It does not
improve \(m\ge3\) budgets (elimination there is \(\widetilde O(B^{m-1})\), still
far above \(B^{1+o(1)}\) recovery and \(B^{o(1)}\) rejection at \(m=5\)).

### 2.7 Symmetry and special \(A\)

* **Symmetry.** \(S_3\) is symmetric in \(x,y,T\); \(S_T^*,H_T,N_0\) are
  symmetric in \(z_1,z_2\). The single needed section is diagonal
  \(r=(p-2,p-2)\), and its numerator is symmetric, so the reachable state can
  be restricted to the symmetric subspace of dimension
  \(\delta(\delta+1)/2\approx B^2/2\). Diagonal-section orbit spans in the toy:
  \(10/10\) (\(p=5,B=2\)), \(9/10\) (\(p=7,B=2\), interval), \(8/10\) (\(p=7\),
  subgroup \(\{1,6\}\)), \(8/10\) (\(p=11,B=2\)): substantial fraction of the
  symmetric ambient space, only a constant factor 2 reduction in total state.
* **Multiplicative-subgroup \(A\).** \(Q_A(z)=1-c^Bz^B\) is 2-sparse, so
  \(Q_A^{p-1}\) has \(p\) rather than \(pB\) terms; measured
  \(H_T^{p-1}\) terms \(490\) vs \(544\) at \(p=7,B=2\) (subgroup vs interval,
  same \(\delta=(4,4)\)), i.e. only a support constant, not an order change.
  State dimension \(\delta^2\), section orbit, and the curve-part degree
  growth are unchanged in order.

---

## 3. Cost summary

At \(B=n^{1/6}\sim p^{1/6}\) (so \(p\sim n\sim B^6\)):

| method (m=2) | scaling in \(p,B\) | at \(p=B^6\) | output/state | notes |
|---|---|---|---|---|
| dense \(H_T^{p-1}\) / all \(p^2\) sections | \(\Theta(p^2B^2)\) | \(B^{14}\) | state \(D=\Theta(B^2)\) | direct baseline |
| simultaneous sign-halving | \(\Theta(p^2B^2)\) (box) | \(B^{14}\) | denominator degree doubles per bit | measured \(3\to6\to12\to24\) |
| sequential one-variable BM | \(\widetilde O(pB^2)\) | \(\widetilde O(B^8)\) | final univariate degree \(\Theta(pB)\) | exact; factor \(p\) saved |
| partial fraction grid+curve + BM | \(\widetilde O(p+B)\) (fast poly) | \(\widetilde O(B^6)\) | rational degree \(\Theta(p+B)\) | curve part linear \(p\); grid part \(p\)-free |
| diagonal/algebraic series (Furstenberg+BCD) | equation exp in \(B\); precomp \(\widetilde O(p)\) per target | infeasible / \(B^6\) | target-specific equation | no amortisation over \(T\) |
| creative telescoping + Chudnovsky/BSGS | \(\widetilde O(\sqrt p\,\mathrm{poly}(B))\) | \(\gtrsim B^3\mathrm{poly}\) | recurrence per target | generic scalar only |
| resultant/product-tree decision | \(\widetilde O(B)\), independent of \(p\) | \(\widetilde O(B)\) | no Cartier state | scalar decision/count only |
| **target budgets** | \(P=O(B^2), Q=O(B)\) | \(B^2,B\) | — | scalar \(m=2\) not enough for relations |

The \(m=2\) resultant/elimination query meets \(\widetilde O(B)\) per target,
but at \(B=n^{1/6}\) the m=2 occupancy probability is
\(\Theta(B^2/n)=B^{-4}\), so obtaining \(B\) relations would need
\(\Theta(B^5)\) targets; the budgets alone do not give an \(n^{1/3}\) ECDLP
algorithm. No \(O(n^{1/3})\) claim is made.

---

## 4. Mod-\(p\), positive-multiple, witness caveats

1. **Residue only.** The characteristic-\(p\) formula returns
   \(C_T\bmod p\), not the exact integer. Positive multiples of \(p\) are
   invisible: the prior toy gave \(p=11,m=2,A=\mathbb F_{11},T=0\) with exact
   zeros \(12\equiv1\pmod{11}\), and \(p=5,m=3,A=\{1,2,3,4\},T=1\) with
   \(10\equiv0\pmod5\), so residue \(0\) cannot distinguish \(10\) zeros from
   none. The same ambiguity affects any scalar characteristic-\(p\) extraction
   including the methods above.
2. **Elimination fixes this for \(m=2\).** The resultant/gcd test works with
   exact integer grid properties, so it distinguishes zero zeros from
   positive multiples of \(p\); the raw gcd gives existence, and witness
   recovery (finding the \(a\in A\) root and then the quadratic's \(b\in A\)
   roots) is a univariate polynomial operation per successful target.
   Characteristic-\(p\) section recursion as a substitute for witness recovery
   changes \(Q_A,P_A\) for each subset restriction and still suffers the
   mod-\(p\) ambiguity.
3. **Signed/repeated coordinates.** \(S_3(0)=\) grid zeros count ordered
   \(x\)-coordinate tuples with sign branches and repeats; they are not
   distinct subset counts. A factor base \(A\) must be actual x-coordinates of
   points on the chosen curve branch to avoid spurious \(\mathbb F_{p^2}\)
   relations; the algebraic experiments here are synthetic identity tests.

---

## 5. Proved vs empirical vs open

**Proved (algebraic/exact).**

- \(S_3\) bidegree \((2,2)\), symmetry, reversal with \(S_T^*(0,0)=1\); ambient
  state \(D=(B+2)^2\) and symmetric target section subspace
  \(D_{\rm sym}=(B+2)(B+3)/2\); direct dense box \(\Theta(p^2B^2)\).
- Exact degree multipliers: simultaneous m=2 sign-halving doubles each
  per-variable degree per step; sequential BM keeps \(\deg_{z_1}=\delta_1\)
  and doubles \(\deg_{z_2}\) per step, yielding final univariate degree
  \(\Theta(pB)\) and \(\widetilde O(pB^2)\) work.
- Partial fraction in \(z_1\): grid-pole exponents \(a^n\in\{1,a^{-1}\}\) for
  \(a\in\mathbb F_p^*\) (\(n=p-2,2p-2\)); algebraic-pole reciprocal recurrence
  has unreduced denominator degree \(2(n+1)=\Theta(p)\); hence the natural
  partial-fraction extraction is \(\widetilde O(p+B)\) with fast polynomial
  arithmetic, not sublinear in \(p\).
- Resultant/product-tree decision \(R_T=\prod_{b\in A}S_T(x,b)\),
  \(\gcd(R_T,g_A)\neq1\) is equivalent to a decomposition and costs
  \(\widetilde O(B)\), independent of \(p\) (decision/norm; exact count needs
  multiplicity handling).
- Tiny exact agreement: all sequential-BM rows and all resultant-decision
  rows, including \(T101\) selected targets.

**Empirical (tiny \(p\le17\), \(B\le3\), plus one \(p=101\) check).**

- Sequential BM trace multidegrees and final univariate degrees; full
  simultaneous halving trace.
- Reduced curve reciprocal degrees \((6,8),(10,12),(17,20),(21,24)\) etc.,
  matching unreduced \(2(n+1)\) with gcd \(=1\).
- Diagonal-section orbit spans 8–10 out of \(D_{\rm sym}=10\); subgroup vs
  interval \(H_T^{p-1}\) support 490 vs 544 (\(p=7,B=2\)).

**Open / not proved.**

- No unconditional lower bound rules out an arbitrary algorithm computing the
  needed scalar or a compressed Cartier transition in time \(o(p)\) and
  below \(B^2\); the \(\Theta(p)\) obstruction is proved only for the stated
  partial-fraction recurrence/dense/sign-halving routes, and the exponential
  diagonal equation degree is generic (not proved for every special \(A,T\)).
- Whether some special \(S_T^*\) numerator/diagonal combination cancels the
  curve-pole degree growth beyond the tested cases is not ruled out; tiny
  tests show no cancellation (gcd \(=1\)).
- No unconditional lower bound on general bivariate rational coefficient
  extraction mod \(p\); no polylog-\(p\) algorithm is known (BCD precomputation
  is quasi-linear in \(p\)), but this is an algorithm-state fact, not a
  complexity lower bound.

**Bottom line:** m=2 already has an exact \(p\)-independent \(\widetilde O(B)\)
resultant decision and an \(\widetilde O(p+B)\) (or sequential
\(\widetilde O(pB^2)\)) rational-coefficient extraction, but no sublinear-in-\(p\)
Cartier transition or state compression below \(B^2/2\); the curve part forces
linear-in-\(p\) rational degree in the partial-fraction route, generic diagonal
methods pay exponential-in-\(B\) equations or \(\widetilde O(p)\) precomputation,
and the one generic sublinear-in-\(p\) route (creative telescoping + BSGS,
\(\widetilde O(\sqrt p\,\mathrm{poly}(B))\)) is dominated by the direct
grid/elimination at \(p\sim B^6\). Mod-\(p\) and witness caveats remain; the
frontier is unchanged and **no \(O(n^{1/3})\) algorithm is claimed or implied**.

---

**Files created (no existing files modified):**
`CHAR_P_M2_SECTION_OPTION.md`, `char_p_m2_toy.py`, `char_p_m2_output.txt`.

## Audit note (`CHAR_P_M2_SECTION_AUDIT.md`)

Core algebra/dimensions/resultant decision/symmetry/subgroup/toy/negative order
correct; rerun0.36s wall/0.33s matches; no unconditional LB/O(n^(1/3)).
Corrections:
- Curve degree 2(n+1) false at T=0: c0(z2)=(1-Tz2)^2=1 -> h_n polynomial
  degree2n (checked p5,7,11). For T!=0 reduced denominator equality empirical
  not proved; full curve part carries O(B) resultant factor.
- Sequential BM O~(pB^2) applies to proper fraction N0/H_T via <=4-term alpha-
  split, not directly toy Num/H trace (numerator starts bidegree(15,15) at
  p7,B2, p^2-scale transient). Verified proper-G final degrees (61,64) and
  alpha-split.
- Partial fractions must exclude/handle a=0 (contributes h_n-type term) and
  state non-collision/nondegeneracy assumptions grid poles.
- Minor: ambient D=(B+2)^2 assumes 0 notin A; sign-halving box factor up to16
  (degree factor4); keep state dimension as ambient upper bound; BSGS estimate
  needs generic invertibility/char-p caveat; move tiny agreement/reduced curve
  degrees to empirical/conditional.
Verified identities/Cartier/D/Dsym/box/sign-halving trace/all6 sequential rows/
grid exponent collapse/Frobenius/diagonal/BDS/BCD/creative telescoping B^3/
subgroup490 vs544/orbit8-10/10/resultant0 mismatches T101.
