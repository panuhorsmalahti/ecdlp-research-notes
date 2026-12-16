# C10 — Finite-field first-moment extraction and centered auxiliary-prime Fourier option

**Scope.** Independent verification of Ideas 5 and 6 in `CODEX_NEXT_IDEAS_10.md`
(lines ~582–736) against the Hexagon v2.4 sources (`search.tex`,
`reconstruction.tex`, `fourier.tex`, `windows.tex`, `integration.tex`,
`cost.tex`, `main.tex`, and context from `evidence.tex`) and the reference
experiments in `kzoacn-binary-v1.3/experiments/dlog/` (`MOMENTS.md`,
`audit_moment_solver.py`, `continuous_prefix.py`, `dlog.py`, with context from
`audit_moments.py`, `audit_prefix.py`, `audit_continuous.py`).

**Deliverables.** `C10_FINITE_MOMENT_FOURIER_OPTION.md`,
`c10_finite_moment_fourier_toy.py`, `c10_finite_moment_fourier_output.txt`.

## Verdict at a glance

| Item | Mathematical status | New vs already implemented | Practical verdict |
| --- | --- | --- | --- |
| **A. First-moment formula** | Verified for all 837 nonzero base/target pairs in $\mathbb F_7^\times,\mathbb F_{16}^\times,\mathbb F_{25}^\times$ and 980 pairs in cyclic $\mathbb Z/N$ groups; includes nonmember controls. | **New.** Neither the paper nor the reference code computes $S(U)$ or replaces bisection; both bisect on prefix counts. | Clean extraction theorem. Removes the $\Theta(n)$ bisection factor **if** the weighted evaluator exists. |
| **A. Weighted evaluator** | Structurally, the index weight $i=\sum B^a x_a$ is a linear (affine on each rectangle) amplitude, not a new frequency. Existing face-moment machinery already computes quadratic moments and uses $M_j=\int x\,p_F^j/j!$ internally. | **Not implemented or formalized.** `audit_moment_solver.py` “weighted” recovery weights auxiliary representatives $f_u$, not index $i$; “external amplitude” in the paper is a constant $C$; no linear-amplitude moment rows exist in Lean/Python. | No new $B$-scale frequency family is needed, so $T_{\rm moment}=\Theta(T)$ structurally, but the constant factor and rigorous error/denominator extension are an **open proof/prototype gap**. Fallback: $d$ separate weighted sums cost $O(dT)$. |
| **B. Centered representatives** | Verified with exact integer cyclotomic arithmetic in $\mathbb Z[\zeta_m]$ for $\ell=5,7,11,13,17,29$: $f(j+m/2)=-f(j)$, even DFT modes are exactly zero, and centered reconstructions are congruent mod $\ell$ on a 16-point bilinear-phase box. | **Not implemented**, but the reference implementation **already pairs conjugate frequencies** $t\leftrightarrow \ell-1-t$ and evaluates positive frequencies $t=1,\dots,(\ell-1)/2$, not all $\ell-1$. | Theorem is correct but the actual additional saving is only a factor $\approx2$ in the already-halved frequency stage, i.e. **$\lesssim 1$ bit**. Requires signed per-box bounds. Low-priority optional tweak. |

No claim in this note changes the Hexagon $L_q[1/2,2\sqrt6]$ complexity
exponent. There are **no** $O(n^{1/3})$, ECDLP, or index-calculus claims.

---

## Part A — First-moment logarithm formula

### A.1 Identity, all cases, and the correct modulus

Let $q=p^m$, $M=q-1$. Let $g\in\mathbb F_q^\times$ have order $r\mid M$, put
$c=M/r$, and let $h=g^x$ with $0\le x<r$. Define
$$
H(U)=\#\{0\le i<U:g^i=h\},\qquad
S(U)=\sum_{\substack{0\le i<U\\ g^i=h}}i .
$$

**Full range.** For a member $h=g^x$, the solutions in $0\le i<M=cr$ are
exactly $i=x+kr$ for $k=0,\dots,c-1$ (since $0\le x<r$, the largest is
$x+(c-1)r<M$). Therefore
$$
H(M)=c,\qquad
S(M)=\sum_{k=0}^{c-1}(x+kr)=cx+r\frac{c(c-1)}2.
$$
Equivalently, as an exact integer identity,
$$
S(M)-r\binom c2=cx,\qquad
x=\frac{S(M)-r\binom c2}{c}.
$$
Modulo $q=p^m$: since $r\mid q-1$, we have $p\nmid r$, hence
$\gcd(c,q)=1$ (also $c\mid q-1$). Thus $c$ is a unit in $\mathbb Z/q\mathbb Z$
and
$$
\boxed{\;x\equiv c^{-1}\Bigl(S(M)-r\binom c2\Bigr)\pmod q\;}
$$
where $c^{-1}$ is modulo $q$ and $\binom c2=c(c-1)/2$ is formed as an integer
before modular reduction. Because $0\le x<r\le q-1$, the residue modulo $q$
is the unique exact representative $x$; no further lifting or order
reduction is needed. The identity also holds with $r$ replaced by its value
$M/c$, so $c=H(M)$ alone determines both $c$ and $r=M/c$.

**Why modulo $q$, not modulo $p$.** Hexagon's evaluator works in the
Galois ring $R=(\mathbb Z/q\mathbb Z)[Y]/(F)$ of characteristic $q$ and
residue field $\mathbb F_q$ (`search.tex` lines 14–50, `reconstruction.tex`
eqs. (eq:answer)–(eq:scalar)). Proposition `prop:blocks` recovers the scalar
coordinate modulo $q$, so $S(M)\bmod q$ is exactly what the existing
reconstruction supplies. If one had only the residue modulo $p$ (the
characteristic-$p$ quotient $\mathbb F_q$), the formula would give only
$x\bmod p$. In $\mathbb F_{q}$ with $m>1$, $x$ can be as large as $r-1$ and
conflates $x$ with $x+p$; mod-$p$ data is insufficient unless $r\le p$ or an
extra mod-$r$ reconstruction/known bound is supplied. The toy audit records
430 member pairs with order $r>p$ and 312 member pairs with $x\ge p$ across
$\mathbb F_7^\times,\mathbb F_{16}^\times,\mathbb F_{25}^\times$; mod $p$
matches $x\bmod p$ in every case but cannot distinguish the representatives.
This is a genuine modulus caveat to state explicitly, not a defect of the
method: the characteristic-$q$ lift is already native in Hexagon.

**Other cases.**

- *Nonmember $h\notin\langle g\rangle$:* no solutions in $0\le i<M$, so
  $H(M)=S(M)=0$. The formula must branch on $H(M)=0$ before inverting $c$; no
  division by zero. Such a target is rejected after the count evaluation.
- *$h=1$:* $x=0$, $r$ is the order of $g$, and solutions are
  $i=0,r,\dots,(c-1)r$. Thus $H(M)=c$ and $S(M)=r\binom c2$; the formula gives
  $x=0$. In particular, a full-range count for $h=1$ directly gives
  $c=M/r$ and recovers $r=M/c$ without factoring $q-1$ and without any extra
  order computation.
- *Proper subgroups $r<M$ ($c>1$) and repeated solutions $x+kr$:* covered;
  $H(M)=c$ is still the same value for every member, and the
  $r\binom c2$ term removes the $k=0,\dots,c-1$ translation.
- *Unknown $\operatorname{ord}(g)$:* for any member target $h$, $H(M)=c$
  already gives the multiplicity and $r=M/c$; for a nonmember $H(M)=0$ gives
  rejection. One does **not** need to precompute the order separately. If one
  only wants the order of $g$, evaluating the count at $h=1$ gives
  $c=H(M;1)$ and $r=M/c$ at one count cost, still without factoring $q-1$.
- *Characteristic dividing $r$:* impossible because $r\mid q-1$ and
  $\gcd(p,q-1)=1$.
- *Characteristic two:* $p=2$, $q=2^m$, $M$ odd, $c=M/r$ is odd, so
  $c^{-1}\bmod q$ exists and $\binom c2$ is an integer; nothing special is
  needed beyond integer formation. $\mathbb F_{16}$ in the audit exercises
  this case.

### A.2 Exhaustive finite tests

`c10_finite_moment_fourier_toy.py` scans every nonzero base $g$ and every
nonzero target $h$ directly from the multiplication law (no power-table
shortcut for the counts) in $\mathbb F_7$, $\mathbb F_{16}=\mathbb F_2[X]/(X^4+X+1)$,
and $\mathbb F_{25}=\mathbb F_5[X]/(X^2+2)$. For each pair it checks:
$H(M)$ and $S(M)$; membership/nonmembership; $H(M)=c=M/r$; the $S(M)$
identity; exact integer division $x=(S-r\binom c2)/c$; the modular formula
modulo $q$; the mod-$p$ reduction; $h=1$ recovery $H(M;1)=c$, $r=M/c$; and
the complete order histogram against direct enumeration. Nonmember controls
are included automatically whenever $g$ is not primitive. Summary:

| Field | $p$ | $m$ | $q$ | $M$ | Cases | Members | Nonmembers | Identity targets | Repeated / proper subgroup members | Member pairs $r>p$ | Member pairs $x\ge p$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $\mathbb F_7$ | 7 | 1 | 7 | 6 | 36 | 21 | 15 | 6 | 9 | 0 | 0 |
| $\mathbb F_{16}$ | 2 | 4 | 16 | 15 | 225 | 147 | 78 | 15 | 27 | 146 | 118 |
| $\mathbb F_{25}$ | 5 | 2 | 25 | 24 | 576 | 301 | 275 | 24 | 109 | 284 | 194 |
| **Total** | | | | | **837** | **469** | **368** | **45** | **145** | **430** | **312** |

Order histograms: $\mathbb F_7$: $\{1:1,2:1,3:2,6:2\}$;
$\mathbb F_{16}$: $\{1:1,3:2,5:4,15:8\}$;
$\mathbb F_{25}$: $\{1:1,2:1,3:2,4:2,6:2,8:4,12:4,24:8\}$.
All 837 pairs pass every assertion.

Cyclic additive groups $\mathbb Z/N$ (base $a\in\mathbb Z/N$, target
$b\in\mathbb Z/N$, full range $M=N$, $r=\operatorname{ord}(a)$,
$c=N/r$) verify the same two identities and the exact integer recovery
$x=(S-r\binom c2)/c$ (not a modular inverse: $c$ need not be a unit mod $N$;
this fails for 151 member pairs, whereas in the field case
$\gcd(c,q)=1$ always). All 9 groups pass:

| $N$ | 5 | 6 | 7 | 8 | 9 | 10 | 12 | 15 | 16 | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cases | 25 | 36 | 49 | 64 | 81 | 100 | 144 | 225 | 256 | **980** |
| Members | 21 | 21 | 43 | 43 | 61 | 63 | 77 | 147 | 171 | **647** |
| Nonmembers | 4 | 15 | 6 | 21 | 20 | 37 | 67 | 78 | 85 | **333** |
| Identity targets | 5 | 6 | 7 | 8 | 9 | 10 | 12 | 15 | 16 | **88** |
| Proper-subgroup members ($c>1$) | 1 | 9 | 1 | 11 | 7 | 23 | 29 | 27 | 43 | **151** |

All nonmember controls have $H(N)=S(N)=0$. The full numeric lines,
including order histograms, are in `c10_finite_moment_fourier_output.txt`
(runtime 0.03 s, deterministic stdlib only).

### A.3 Does the evaluator need a new $B$-scale frequency family?

At an auxiliary prime $r$, write the lifted first-moment polynomial as
$$
Z_S(Y)=\sum_{0\le i<U}\sum_{0\le j<M} i\prod_{a,b<d}U_{ab}(Y)^{x_a y_b}
      \prod_{b<d}V_b(Y)^{y_b}.
$$
Modulo $(F_\nu,r)$ its scalar is $-S(U)\equiv -\sum_{i<U,\,g^i=h}i\pmod q$,
just as $Z$ gives $-H(U)$; the digit bases, prime blocks, LLL multipliers,
and CRT reconstruction are unchanged. At a box $\mathcal B$ and auxiliary
prime $r$ with primitive root $w$, $\kappa=r-1$, and logarithms
$\alpha,\beta$, the original box scalar is
$$
C_{\mathcal B}=\sum_{(x,y)\in\mathcal B}w^{P(x,y)}\pmod r,
\qquad P(x,y)=x^{\mathsf T}\alpha y+\beta^{\mathsf T}y,
$$
and the weighted box scalar is
$$
C_{\mathcal B}^{(1)}=\sum_{(x,y)\in\mathcal B}
   \Bigl(\sum_{a<d}B^a x_a\Bigr)w^{P(x,y)}\pmod r .
$$
Fourier inversion uses the **same** representative table
$f_u=[w^u]_r$, the **same** frequencies $t\bmod\kappa$, and the **same**
frequency transform $F_t=\sum_u f_u e(-tu/\kappa)$:
$$
C_{\mathcal B}^{(1)}
 =\frac1\kappa\sum_{t=0}^{\kappa-1}F_t\,S_t^{(1)},
\qquad
S_t^{(1)}=\sum_{(x,y)\in\mathcal B}
 \Bigl(\sum_{a<d}B^a x_a\Bigr)e\bigl(tP(x,y)/\kappa\bigr).
$$
Only $S_t$ is replaced by $S_t^{(1)}$. For $t=0$, $F_0=\sum_u f_u=r(r-1)/2$
and $S_0^{(1)}=\sum_{(x,y)\in\mathcal B}\sum_a B^a x_a$ is an elementary
closed-form box sum computed in polynomial time; no extra evaluation is
needed. The weight is linear in the digit coordinates $x_a$ and every
digit vector in a box for $i<U$ has $0\le\sum_a B^a x_a<U<q$.

**Can it be carried through Gaussian/moment integration?** Yes structurally,
as a single linear amplitude, without a new $B$-scale frequency family:

1. The continuous decomposition replaces each digit interval by a signed sum
   of Gaussian window integrals. The phase $P(x,y)$ is unchanged. On each
   group/rectangle $\mathcal R$, after the affine rational parameterization
   from $[0,1]^{s'}$, the weight $\sum_a B^a x_a$ is an **affine function
   $\ell(u)=r_0+r^{\mathsf T}u$** of the integration/variable coordinates (and
   similarly on the integer variables before Poisson summation). The leaf
   integrand changes from $C\int e^{\pi q_0(u)}\,du$ to
   $$
   C\int_{[0,1]^{s'}}\ell(u)\,e^{\pi q_0(u)}\,du
   =C\Bigl(r_0\int E_N\bigl(p_0(u)\bigr)\,du
       +\sum_{i=1}^{s'}r_i\int u_i E_N\bigl(p_0(u)\bigr)\,du\Bigr)
   $$
   up to the same Taylor error as before.
2. The face recurrence of Lemma `lem:moments` (`integration.tex` lines
   68–169) already evaluates $\int_{[0,1]^s}p_F(x)^j/j!\,dx$ for all orders,
   and its proof already introduces the vector moments
   $M_j=\int x\,p_F^j/j!$ to derive the recurrence eq. (eq:face1). The terms
   $\int u_i E_N(p_0)$ are exactly these first coordinate moments (or one
   derivative of the moment rows with respect to the linear coefficient
   $b$). Integrating an extra linear polynomial only raises the monomial
   degree in each variable by one, so denominators/Taylor order can be
   absorbed by replacing the lcm bound $U=\operatorname{lcm}(1,\dots,2N+1)$
   with the corresponding one for $2N+2$ (or by carrying one linear
   functional through the same face traversal); it adds constant-factor row
   work per face, not a dimension $s'$, not a new face table, not a new
   lattice, and not a new frequency $t$.
3. The existing “external amplitude” $C$ in `integration.tex` is a scalar;
   the existing $M_j$ is an auxiliary moment inside the proof, not an output
   or a tested/formalized linear-weighted transform. The weighted
   experiments in `audit_moment_solver.py` (`weighted`) and `MOMENTS.md`
   (“Weighted box … residue 4 … sum of least positive representatives 900”)
   exercise the Fourier representative transform $F_t$ and conjugate
   symmetry, **not** an index amplitude inside $S_t$. Thus
   $T_{\rm moment}=\Theta(T)$ is an analytic structural expectation, not a
   verified existing cost.

**Gaps to flag.** To turn the structural observation into a proven/measured
$T_{\rm moment}=c_A T$ claim one must: (i) implement $S_t^{(1)}$ (or the
linear-amplitude moment rows) in the Python reference and Lean face/moment
development; (ii) prove the error bounds with an amplitude bounded by $q$
(the smoothing/tail/truncation errors are multiplied by at most $q=2^n$;
the paper's existing margins $2^{-26b}$, $2^{-100\lambda}$, degree
$N=2^{20}\lambda$ are far larger, but the formal bound must still be
stated); (iii) prove the denominator/modulus bound for the extra coordinate
moments; and (iv) test a genuinely long-axis weighted box. None of this is
present in the inspected sources. This is a proof/implementation gap, not a
new-frequency or new-$B$-scale obstruction.

**Cost comparison.** Let $T$ denote one scalar extraction at the dominant
box-frequency evaluator cost, with $T_{\rm eval}$ from Proposition
`prop:sum`: per box and frequency
$$
T_{\rm eval}=2^{O(D)}\operatorname{poly}(n)(\log_2 B+\log_2\mu)^D
 \bigl(\sqrt D+\sqrt{\lambda/D}\bigr)^D .
$$
The paper's total (cost.tex eq. (eq:total)) is
$$
T_{\rm total}\le\operatorname{poly}(n)\bigl(R_0^3+R_0^2\,T_{\rm eval}\bigr),
$$
because a count uses at most $R_0$ primes, $d^2$ boxes per prime and
$\sim R_0$ frequencies per box, and bisection makes at most $1+n$ counts.

| Strategy | Dominant evaluations | Exact comparison | Asymptotic effect |
| --- | --- | --- | --- |
| Original prefix bisection | $\le 1+n$ full-prefix counts, each $\sim R_0\cdot d^2\cdot\kappa$ frequency terms | $O(n\,T)+O(n\,R_0^3\operatorname{poly})$ | Baseline eq. (eq:total) |
| First moment, **one linear amplitude** | 1 count $H(M)$ + 1 weighted moment $S(M)$; nonmember stops after $H(M)=0$ | $2T+T_{\rm moment}+O(\operatorname{poly}(b))$, with $T_{\rm moment}=c_A T$ structurally | Removes the $\Theta(n)$ bisection factor from the dominant term; still same $L_q[1/2,2\sqrt6]$ class |
| First moment, **$d$ separate digit sums** | evaluate $S_t^{(a)}$ separately for $a=0,\dots,d-1$ | $(1+d)T+O(\operatorname{poly}(b))$; $d=\min(n,\lceil\sqrt{8n/(3\log_2 n)}\rceil)\ll n$ | Proven fallback; removes most but not all of the bisection factor |
| Centered representatives | per box-frequency stage | positive frequency count $\kappa/2\to\sim\kappa/4$ | At most $\lesssim1$ bit (Part B) |

The $O(\operatorname{poly}(b))$ term includes computing $c=M/r$, the
integer $\binom c2$, the inverse $c^{-1}\bmod q$, and the arithmetic in
$\mathbb Z/q\mathbb Z$.

**CRT height and precision accounting for Idea 5.**

- *Global scalar polynomial.* `search.tex` bounds
  $\|Z\|_1\le q^2(mq)^E$ over at most $q^2$ summands. Since
  $0\le i<U<q$, multiplying every summand by $i$ gives
  $\|Z_S\|_1\le q^3(mq)^E$: the polynomial height $H$ in
  `reconstruction.tex` eq. (eq:height) increases by exactly $n=\log_2 q$
  bits ($n\le b$). The scalar CRT coordinate $c$ (coefficient of $L=A z$)
  has magnitude bounded by $<P/8$; its bound grows by a factor at most $q$,
  i.e. $+n$ bits “before accounting for intermediate transforms”.
- *Global product credit.* Through the $m$-dimensional multiplier lattice
  the bound is $\|L\|_1<2^H P^{1-1/(2m)}\le P/8$, so the required retained
  product credit $G_0=2m(H+3)$ rises to $2m(H+n+3)$: an additive
  $2mn$ bits of credit, relative $O(1/H)$ of the total. The number of
  retained primes/blocks increases by a negligible polynomial fraction
  ($2mn/h_0$ with $h_0=2mD_0$); block-local LLL sizes do not change. This
  matches the idea's “at most approximately $b$ bits before intermediate
  transforms”: scalar height $+n\le b$ bits, and $+2mn$ bits of CRT product
  credit after the $m$-dimensional amplification.
- *Per-prime weighted box value.* The integer recovered from a box grows
  from $\le(r-1)|\mathcal B|$ to $\le q(r-1)|\mathcal B|$; with
  $|\mathcal B|\le q^2$ and $b=n+\lceil\log_2 r\rceil$, the weighted
  frequency sum satisfies $|S_t^{(1)}|\le q|\mathcal B|\le2^{3n}$ while
  $|F_t|$ is unchanged ($\le2^{2b}$), so the product bound gains about $n$
  bits. The error budget still uses absolute error $2^{-20b}$ in each
  factor: the accumulated error bound is multiplied by at most $q=2^n$,
  becoming $2^{1+n-18b}\ll1/2$ for $b\ge n$; no change to $\lambda$ or the
  dyadic grid is required asymptotically. The integer part of signed partial
  sums/accumulators grows at most $n$ bits (the paper's Lean bound
  $2^{146\lambda+1}$ becomes $2^{146\lambda+1+n}$), leaving polynomial bit
  length.
- *$t=0$ term.* For weighted $S(M)$ with nonnegative representatives,
  replace the original `t=0` contribution
  $(r(r-1)/2)\cdot|\mathcal B|$ by
  $(r(r-1)/2)\sum_{(x,y)\in\mathcal B}\sum_a B^a x_a$, an elementary box
  sum. If centered representatives are also used, $F_0=0$ and the $t=0$
  term disappears altogether.

---

## Part B — Centered auxiliary-prime representatives

### B.1 Theorem and proof with the exact convention

Let $\ell$ be an odd prime, $w$ a primitive root mod $\ell$, $m=\ell-1$
(even), and define the centered representative
$$
f(j)=\operatorname{centered}(w^j\bmod\ell)\in[-(\ell-1)/2,\,(\ell-1)/2],
\qquad j\in\mathbb Z .
$$
Because $w$ has order $m$, Euler's criterion gives
$w^{m/2}\equiv-1\pmod\ell$ (the unique element of order $2$ modulo the odd
prime $\ell$). Centering commutes with negation:
$\operatorname{centered}(-\ell)=-\operatorname{centered}(\ell)$ for odd
$\ell$ because the interval is symmetric and contains exactly one
representative of each residue. Hence
$$
f(j+m/2)=\operatorname{centered}(-w^j\bmod\ell)=-f(j)
\qquad\text{for all }j.
$$
In particular $f(j)$ for $j=0,\dots,m/2-1$ determines the whole table and
$\sum_{j=0}^{m-1}f(j)=0$.

Use the paper's convention $F_t=\sum_{u=0}^{m-1}f(u)e(-tu/m)$ with
$e(z)=\exp(2\pi i z)$. Pair $j$ with $j+m/2$ for $0\le j<m/2$:
$$
\begin{aligned}
F_t
&=\sum_{j=0}^{m/2-1}\Bigl(f(j)e(-tj/m)
   +f(j+m/2)e(-t(j+m/2)/m)\Bigr)\\
&=\sum_{j=0}^{m/2-1}f(j)e(-tj/m)\Bigl(1-e(-t/2)\Bigr)
 =\bigl(1-(-1)^t\bigr)\sum_{j=0}^{m/2-1}f(j)e(-tj/m).
\end{aligned}
$$
Since $e(-t/2)=e^{-\pi i t}=(-1)^t$,
$$
\boxed{\;F_t=0\quad(t\ \text{even}),\qquad
F_t=2\sum_{j=0}^{m/2-1}f(j)e(-tj/m)\quad(t\ \text{odd}).\;}
$$
(The sign convention with $e(+tu/m)$ gives the same factor
$1-e(+t/2)=1-(-1)^t$; the crucial points are the shift $m/2$ and the
factor $e(-t(m/2)/m)=(-1)^t$.) The same computation applies to the
corresponding last power table in any ECDLP reconstruction, since it only
uses odd order and a primitive root. Also $F_0=0$, $F_{m-t}=\overline{F_t}$
for all $t$, and only the $m/2$ odd modes among $t=0,\dots,m-1$ can be
nonzero. If $f$ is replaced by the least nonnegative table
$f_{\rm nn}(u)=[w^u]_\ell$, then $f_{\rm nn}(j+m/2)=\ell-f_{\rm nn}(j)$ and
no such cancellation occurs.

### B.2 Exact cyclotomic checks for $\ell=5,7,11,13,17,29$

The script implements exact arithmetic in $\mathbb Z[\zeta_m]\cong
\mathbb Z[X]/(\Phi_m(X))$ using integer polynomial arithmetic modulo
$\Phi_m$ (cyclotomic polynomials built by exact integer division of
$X^m-1$), with no floating-point approximation. For every listed $\ell$ and
$m=\ell-1$ it checks:

- $f(j+m/2)=-f(j)$, $f_{\rm nn}(j+m/2)=\ell-f_{\rm nn}(j)$, and $\sum f=0$;
- $F_t=0$ exactly for every even $t$ (all $m/2$ even modes), the odd pairing
  identity $F_t=2\sum_{j<m/2}f(j)\zeta_m^{-tj}$ for odd $t$, and that
  $F_0=0$; odd modes can occasionally vanish accidentally (for $\ell=7$,
  the self-conjugate mode $t=3$ has $F_3=2(1-3+2)=0$), which is harmless;
- on a 16-point bilinear-phase box (two $x$-digits and two $y$-digits, each
  side $\{0,1\}$, fixed $\alpha=((1,2),(3,1))$, $\beta=(2,3)$,
  $P(x,y)=x^{\mathsf T}\alpha y+\beta^{\mathsf T}y\bmod m$), the exact full
  inversion $(1/m)\sum_{t=0}^{m-1}F_tS_t=\sum_{\text{points}}f(P)$ and the
  conjugate-paired positive-frequency inversion both recover the direct
  integer sum for nonnegative and centered tables;
- the centered reconstruction is congruent mod $\ell$ to the nonnegative one
  (their difference is a multiple of $\ell$), and even-mode omission does
  not change the reconstructed integer.

| $\ell$ | $w$ | $m$ | $\deg\Phi_m$ | Original positive freqs $m/2$ | Centered odd candidates in $1,\dots,m/2$ | Centered nonzero odd candidates here | Direct nonneg sum | Direct centered sum | Residues mod $\ell$ | Difference / $\ell$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 2 | 4 | 2 | 2 | 1 | 1 | 33 | 8 | 3 / 3 | 5 |
| 7 | 3 | 6 | 2 | 3 | 2 | 1 | 48 | $-1$ | 6 / 6 | 7 |
| 11 | 2 | 10 | 4 | 5 | 3 | 3 | 90 | 2 | 2 / 2 | 8 |
| 13 | 2 | 12 | 4 | 6 | 3 | 3 | 84 | 19 | 6 / 6 | 5 |
| 17 | 3 | 16 | 8 | 8 | 4 | 4 | 125 | $-11$ | 6 / 6 | 8 |
| 29 | 2 | 28 | 12 | 14 | 7 | 7 | 111 | 24 | 24 / 24 | 3 |

All exact checks pass. Note that the table's “original positive freqs” is
$m/2=\kappa/2$, not $m=\kappa$: that is already the implemented conjugate
pairing count discussed next.

### B.3 What the paper/reference already do and the true net saving

- **Paper (`fourier.tex`).** Defines $f_u=[w^u]_r$ (least nonnegative
  representative in $[0,\kappa)$), $F_t=\sum_{u=0}^{\kappa-1}f_u e(-tu/\kappa)$,
  and states the inversion identity summing over **all**
  $t=0,\dots,\kappa-1$ (eq. (eq:inverse)). It neither centers $f_u$ nor
  states the antisymmetry $f(j+\kappa/2)=-f(j)$; the displayed identity is
  valid for either representative but its bound $|F_t|\le2^{2b}$ assumes
  nonnegative magnitudes. (`cost.tex` refers to “positive-frequency sums”
  when quoting Proposition `prop:sum`.)
- **Reference implementation (`dlog.py`).** `negative_transform` builds
  $x=1$, $x\leftarrow x\cdot w\bmod r$, i.e. least nonnegative
  representatives. `prime_residue` already uses conjugate symmetry:
  it loops `for t in range(1, q//2+1)` with $q=r-1=\kappa$, weights a
  pair by $2$ except the self-conjugate $t=\kappa/2$ by $1$, and adds the
  $t=0$ term $(r(r-1)/2)\cdot|\mathcal B|$ separately. For $r=7$
  ($\kappa=6$), `evidence.tex` explicitly says “Three positive frequencies
  and conjugate symmetry recovered $4\bmod7$.” Thus the already-implemented
  positive-frequency count is $\kappa/2$, not $\kappa$. (`canonical` in
  `audit_moment_solver.py` is a separate conjugate pairing of slopes
  $\alpha\leftrightarrow-\alpha$ within a two-point slice, not the
  auxiliary-$f$ antisymmetry.)
- **What centered representatives would add.** With $F_t=0$ for even $t$
  (including $t=0$), only odd positive frequencies in $1,\dots,\kappa/2$
  remain: $\lceil\kappa/4\rceil$ candidate evaluations vs $\kappa/2$
  already implemented, a factor $\approx2$ (e.g. $\ell=7$: 3→2, not a
  clean factor 2 because the self-conjugate $t=\kappa/2=3$ is odd; general
  odd $\kappa/2$ retains it, and accidental odd zeros can remove more).
  Net additional saving is at most **one bit** in the frequency-dependent
  stage. Power-table construction stays $O(\ell)$; the transform $F_t$
  can be halved to odd $t$; $t=0$ is already cheap and becomes zero; the
  magnitude bound $|F_t|$ improves by one bit from $\le(\ell-1)^2$ to
  $\le(\ell-1)^2/2$, but $|S_t|\le|\mathcal B|\le q^2$ is unchanged so
  $b=n+\lceil\log_2 r\rceil$ and the working precision grid do not improve.
- **Signed versus nonnegative per-box output.** The inversion recovers
  $\sum_{\text{points}}f(P)$, which under centered $f$ is a signed integer
  in $[-((\ell-1)/2)|\mathcal B|,+((\ell-1)/2)|\mathcal B|]$, not a count
  in $[0,(\ell-1)|\mathcal B|]$. The code's consistency check
  `size <= integer <= q*size` and the $t=0$ formula
  `(r*q//2*size)<<combined` are nonnegative-specific and must be changed:
  drop $t=0$, use the signed bound
  `abs(integer) <= ((q//2)*size)` (here $q=\ell-1$ is even, $(q/2)$ is
  $(\ell-1)/2$), and keep the same
  `4*abs(numerator - integer*denominator) < denominator` rounding check.
  The final `residue = (residue + integer) % r` is unchanged because only
  the residue modulo $\ell$ is consumed by the block/CRT reconstruction.
  Hexagon already uses a signed CRT coordinate (`reconstruction.tex`
  “Recovering a signed coordinate without storing the modulus”), so there
  is no dependence on an exact nonnegative per-box count. The signed table
  also needs an extra sign bit / signed CRT accumulator, offsetting a tiny
  part of the one-bit gain.

**Stopping-rule assessment for B.** The literal stopping conditions do not
trigger: the paper's optimized procedure does not incorporate the centered
antisymmetry, and the reconstruction depends only on the residue modulo
$\ell$, not on an exact nonnegative count. Nevertheless, once the
already-implemented conjugate pairing is counted, the remaining gain is
only $\lesssim1$ bit in the affected stage and requires signed-bound and
table adaptations. Treat this as a **verified, low-priority micro-tweak**,
not as a headline halving theorem; close it as a research task after
recording the exact signed-check requirement.

---

## Combined full cost accounting, caveats, and stopping rules

### Cost accounting summary

- **Original Hexagon.** Bisection uses at most $1+n$ prefix counts, each
  dominated by auxiliary-prime boxes/frequencies times Proposition
  `prop:sum`; total
  $\operatorname{poly}(n)(R_0^3+R_0^2\,2^{O(d)}X^{3d})$ with an $O(n)$
  count multiplier.
- **Idea 5 with one linear amplitude.** Full-range count $H(M)$ and
  full-range weighted moment $S(M)$ (one count for nonmembers, stopping
  after $H(M)=0$), plus $O(\operatorname{poly}(b))$ formula arithmetic.
  The single count and single moment use the same primes, boxes, frequency
  count, and positive-frequency stage; $T_{\rm moment}=c_A T_{\rm eval}$
  structurally, so the count-dependent prefactor drops from
  $\Theta(n)$ to $2+c_A$. CRT scalar height $+n\le b$ bits; retained
  product credit $+2mn$ bits (negligible fraction of $G_0$); per-prime
  integer/accumulator width $+n$ bits; no $\lambda$ or grid increase
  asymptotically. The overall $L_q[1/2,2\sqrt6]$ exponent is unchanged.
- **Idea 5 fallback.** $d$ separate digit-weighted sums give $(1+d)T$ vs
  $(1+n)T$ with $d=\min(n,\lceil\sqrt{8n/(3\log_2 n)}\rceil)$; still an
  improvement by a factor $\sim n/d$ in the dominant evaluator, though not
  as clean as $2T+T_{\rm moment}$.
- **Idea 6.** Positive-frequency evaluations halve from $\kappa/2$ to
  $\approx\kappa/4$ over the already-paired reference; $\lesssim1$ bit in
  the affected stage; no change to $L_q$ exponent, $R_0^3$ work, or power
  table cost.

### Caveats

- The only evidence for the linear-amplitude moment cost is structural
  analysis of `integration.tex`; **no weighted linear-amplitude moment code,
  test, or Lean theorem exists yet**. A prototype and formal error/denominator
  bounds are required before treating $T_{\rm moment}=\Theta(T)$ as
  verified. The paper itself notes no complete two-long-axis sum or full
  default-schedule solver timing with naturally long axes has been measured
  (`evidence.tex`; `MOMENTS.md`).
- Index weights require the $t=0$ analytic box sum in the nonnegative
  convention, a signed bound change under centered representatives, and a
  nonmember guard $H(M)=0$ before division by $c$.
- The first-moment formula's modular division uses $c^{-1}\bmod q$; it is
  valid because $\gcd(c,q)=1$. If only residues mod $p$ were available,
  $x\bmod p$ is insufficient in extension fields ($r>p$); the existing
  characteristic-$q$ reconstruction must be retained. In cyclic $\mathbb Z/N$
  tests $c$ was not a unit mod $N$; exact integer division works there, which
  highlights why the field identity needs the $\bmod q$ lift.
- Characteristic two works because $c$ is odd and $\binom c2$ is formed over
  integers; $\mathbb F_{16}$ verifies this exhaustively.
- For centered representatives, $\ell=7$ shows an odd self-conjugate mode can
  also vanish accidentally; only the even-frequency vanishing is guaranteed.
  Frequency count claims should count candidate odd evaluations, not assume
  every odd $F_t$ is nonzero.
- All toy tests are exact finite arithmetic (small fields/groups, exact
  cyclotomic ring) and do not certify Python bit costs, Lean proofs, or
  full-size timings.

### Stopping rules

- **Idea 5:** “Stop if weighted Gaussian evaluation requires a new
  $B$-scale frequency family or costs as much as the eliminated bisection.”
  No new $B$-scale frequency family appears: the same $t$, $F_t$, boxes, and
  Gaussian decomposition carry a linear amplitude; the structural cost is a
  constant-factor multiple of one evaluation, less than $n$ bisection counts.
  The genuine gap is formal/implementation (linear-amplitude moment rows,
  error/denominator bounds, prototype), not a new frequency family. Do not
  claim a measured/formal cost until that gap is closed; fallback $d$ separate
  sums is straightforward but weaker.
- **Idea 6:** “Close the task if the paper's actual optimized procedure
  already incorporates the equivalent antisymmetry, or if it depends on an
  exact nonnegative integer count rather than the resulting residue.”
  Neither condition holds literally (the reference uses conjugate pairing
  $t\leftrightarrow\kappa-t$, not centered-table antisymmetry, and only
  needs residues mod $\ell$), so the verification is worth recording—but
  the actual additional saving over implemented conjugate pairing is at most
  about one bit. Recommend closing as an optional signed-table
  micro-optimization rather than pursuing further.

### Deliverables

- `C10_FINITE_MOMENT_FOURIER_OPTION.md` — this report.
- `c10_finite_moment_fourier_toy.py` — deterministic stdlib-only exhaustive
  finite-field/$\mathbb Z/N$ first-moment checks and exact cyclotomic DFT
  checks (runs in ~0.03 s).
- `c10_finite_moment_fourier_output.txt` — saved output with all test counts,
  assertions summary, and runtime.
