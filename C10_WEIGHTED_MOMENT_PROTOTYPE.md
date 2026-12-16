# C10 follow-up — Weighted first-moment (linear-amplitude) evaluator: prototype, recurrence and cost

**Scope.** Follow-up to `C10_FINITE_MOMENT_FOURIER_OPTION.md` and audit
`CODEX10_MOMENT_AUDIT.md` (RESEARCH_LOG Sec. 313/318). Sources inspected:
Hexagon v2.4 `integration.tex`, `fourier.tex`, `windows.tex`,
`reconstruction.tex`, `search.tex`, `cost.tex`; reference experiments
`modular_faces.py`, `audit_moment_solver.py`, `audit_moments.py`,
`continuous_prefix.py`, `MOMENTS.md`.

**Deliverables (only files written).**
- `C10_WEIGHTED_MOMENT_PROTOTYPE.md` — this report.
- `c10_weighted_moment_prototype.py` — deterministic stdlib-only exact prototype.
- `c10_weighted_moment_prototype_output.txt` — saved output (runtime ~1.7 s).

**No claim here changes any complexity exponent; there are no
$O(n^{1/3})$, ECDLP, or index-calculus claims.** The Hexagon
$L_q[1/2,2\sqrt6]$ class is untouched.

## Verdict at a glance

| Item | Result |
| --- | --- |
| Weighted Fourier sum $S_t^{(1)}$ | Exact linearity identity: same $F_t$, same frequencies $t\bmod\kappa$, same boxes; only the box evaluator changes. $t=0$ is an elementary closed-form weighted box sum. |
| Augmented face recurrence | Derived and exactly verified: one scalar Gaussian-rational row $J_j$ per face/order plus **one** extra unweighted order $I_{K_l+1}$ per face (needed only by kernel-branch $J_j$). Total per face $2K_l+3$ rows vs $K_l+1$ unweighted. |
| Denominator | $U=\mathrm{lcm}(1,\dots,2N+1)$ is replaced by $U'=\mathrm{lcm}(1,\dots,2N+2)$; $U'/U\in\{1,2\}$, equal to 2 iff $N+1$ is a power of two (+ at most 1 denominator bit). |
| Error bound | Linear weight $\le q\le2^n$ multiplies every unweighted absolute error by at most $q$. All margins absorb $n$ bits with large slack; weighted evaluation error $\le q\cdot2^{-20b}=2^{n-20b}$ keeps Fourier product error $<1/2$. |
| Cost | Per face/order row count ratio $2+O(1/N)$ (measured 2.23 at $N=2$ to 2.03 at $N=32$ for $s=2$), ~2–2.5× modular operations, ~2× vector memory/layers; independent of $d$, $t$, and frequency count. No new lattice, box table, or frequency family. |
| $T_{\rm moment}=\Theta(T)$? | **Supported by the exact recurrence and prototype as a structural constant-factor statement** ($c_A\approx2$–$2.5$ on row counts/arithmetic), but still not a full-pipeline numerical/Lean proof. Missing: weighted window/Poisson error proof, scaled modular/FLINT implementation, long-axis timing, Lean. |
| Counting correction | One combined augmented scan yields both $H(M)$ and $S(M)$ at ~$c_A T$; sequential unweighted + weighted is $(1+c_A)T$. The earlier `2T+T_moment` double-counted. The $d$-digit fallback still requires the same new weighted evaluator. |

---

## 1. Weighted Fourier sum and its exact reduction

Let $\ell$ be an auxiliary prime, $\kappa=\ell-1$, $w$ a primitive root mod
$\ell$, $f_u=[w^u]_\ell\in\{1,\dots,\ell-1\}$ for $0\le u<\kappa$, and
$$
F_t=\sum_{u=0}^{\kappa-1}f_u\,e(-tu/\kappa),\qquad
S_t=\sum_{(x,y)\in\mathcal B}e\bigl(tP(x,y)/\kappa\bigr),
$$
where $P(x,y)=x^{\mathsf T}\alpha y+\beta^{\mathsf T}y$ collects the digit
logarithms $\alpha_{ab}=\log_w U_{ab}$, $\beta_b=\log_w V_b$ modulo
$\kappa$, and $e(z)=\exp(2\pi i z)$. The digit index is
$$
i(x)=\sum_{a<d}B^a x_a .
$$
Define the weighted box sum
$$
S_t^{(1)}=\sum_{(x,y)\in\mathcal B}i(x)\,e\bigl(tP(x,y)/\kappa\bigr).
$$
Because $i(x)$ does not depend on the Fourier variable $u$, orthogonality of
roots of unity multiplies the paper's identity by $i(x)$ pointwise:
$$
\sum_{(x,y)\in\mathcal B}i(x)\,f_{[P(x,y)]_\kappa}
=\frac1\kappa\sum_{t=0}^{\kappa-1}F_t\,S_t^{(1)}
\qquad(\text{exact integer identity}).
$$
Modulo $\ell$ the left side is the weighted box contribution of $Z_S$, so
$C_{\mathcal B}^{(1)}=\kappa^{-1}\sum_tF_tS_t^{(1)}$ uses the **same**
representative table, same $F_t$, same frequencies, and same box
decomposition as the unweighted count; only $S_t$ becomes $S_t^{(1)}$.
There is no new $B$-scale frequency family.

**The $t=0$ term is analytic.** $F_0=\sum_{u=0}^{\ell-1}f_u=\ell(\ell-1)/2$.
For a 2D-digit box $\mathcal B=\prod_{a<d}[l_a,u_a)\times\prod_{b<d}[m_b,v_b)$
with $L_a=u_a-l_a$, $M_b=v_b-m_b$ and $|\mathcal B|=(\prod_aL_a)(\prod_bM_b)$,
$$
S_0^{(1)}=\sum_{(x,y)\in\mathcal B}\sum_{a<d}B^a x_a
=|\mathcal B|\sum_{a<d}B^a\frac{l_a+u_a-1}{2},
$$
an integer sum of polynomial bit length computed directly (no moment
evaluation). Its contribution to the inversion is $\kappa^{-1}F_0S_0^{(1)}$;
dropping the $1/\kappa$ factor was a wording slip in the earlier report.
For centered representatives $F_0=0$ and the term disappears.

**Magnitude and evaluation error.** Since $0\le i(x)<U<q\le2^n$,
$$
|S_t^{(1)}|\le q|\mathcal B|\le2^{3n},\qquad
|S_t|\le|\mathcal B|\le2^{2n},\qquad |F_t|\le2^{2b},
$$
and the recovered per-box weighted integer is bounded by
$q(\ell-1)|\mathcal B|$ (an extra $n$ bits over $(\ell-1)|\mathcal B|$).

**Window/Poisson stage.** On each digit rectangle and after rational affine
parameterization of a cell, $i(x)$ becomes an affine function
$r(u)=r_0+r^{\mathsf T}u$ of the integration variables (the constant contains
fixed digits). The endpoint-Gaussian decomposition and Poisson summation on
each fine axis keep the phase $q_0(u)$ unchanged; an affine factor in an
integer variable becomes an affine factor in the dual lattice variable and
integration variable (derivative of a Gaussian is again a Gaussian times a
linear prefactor). Thus each retained leaf has integrand
$$
C\,r(u)\,e^{\pi q_0(u)},\qquad C\text{ the existing scalar external amplitude,}
$$
and its Taylor replacement is
$C\bigl(r_0E_N(p_0)+\sum_j r_j u_jE_N(p_0)\bigr)$. The per-leaf cost of forming
$r_0,r$ is $O(s')$ rational operations, already of the same order as forming
the frozen phase coefficients. The prototype tests the affine-weight moment
algebra and external scalar $C$ exactly; the full Poisson/Gaussian leaf
generation is not simulated numerically here (see gaps, Sec. 5).

---

## 2. Root moments and the augmented scalar recurrence

On a face $F$ with $l$ free coordinates (rescaled to $[0,1]^l$), write
$$
p_F(x)=x^{\mathsf T}Ax+b^{\mathsf T}x+c
\quad(A=A^{\mathsf T},\ \text{bilinear transpose}),
$$
and the affine weight on that face as $r(x)=r_0+r^{\mathsf T}x$ (constants
change when coordinates are fixed to $0/1$; the vector $r$ restricts). The
paper/reference recurrences are
$$
I_j(F)=\int_{[0,1]^l}\frac{p_F(x)^j}{j!}\,dx,\qquad I_{-1}=0,
$$
(face vertices: $p_F(\text{vertex})^j/j!$) with, when $2Az=b$ (image branch),
$$
(l+2j)I_j=\mathbf1^{\mathsf T}I_{j,+}+z^{\mathsf T}(I_{j,+}-I_{j,-})
 +(2c-z^{\mathsf T}b)I_{j-1},
\tag{1}
$$
and, when $Av=0$, $b^{\mathsf T}v=1$ (kernel branch),
$$
I_j=v^{\mathsf T}(I_{j+1,+}-I_{j+1,-}).
\tag{2}
$$
`integration.tex` uses $M_j=\int x\,p_F^j/j!$ only as an eliminated proof
quantity in (1); `modular_faces.py` carries only the scaled scalar rows
$\tilde I_j=S^j j!\,I_j$ (plus the binary shifts $h[\text{dim}]$ and odd
denominators). Neither outputs $M_j$.

Define the **single scalar weighted moment**
$$
J_j(F)=\int_{[0,1]^l}r(x)\frac{p_F(x)^j}{j!}\,dx,
\qquad J_{-1}=0.
$$
It is not a vector of $l$ coordinate moments, only one scalar row per
face/order. Exact integration by parts gives:

**Image branch ($2Az=b$).** Apply the divergence theorem to
$(x+z)\,r(x)\,p^j/j!$. Since $(x+z)^{\mathsf T}\nabla p=2p+z^{\mathsf T}b$
(after $2Az=b$) and $p^j/j!$ is multiplied by
$\nabla\cdot(x+z)=l$ plus the weight derivative terms
$r^{\mathsf T}x+r^{\mathsf T}z$:
$$
\boxed{\;
(l+1+2j)J_j(F)
=\sum_{i=1}^l\!\left[J_{j,+,i}+z_i(J_{j,+,i}-J_{j,-,i})\right]
 +(2c-z^{\mathsf T}b)J_{j-1}(F)
 +(r_0-r^{\mathsf T}z)I_j(F).
\;}
\tag{3}
$$
This works also for singular $A$ when $b\in\operatorname{im}A$.

**Kernel branch ($Av=0$, $b^{\mathsf T}v=1$).** Here
$v^{\mathsf T}\nabla p=2(Av)^{\mathsf T}x+b^{\mathsf T}v=1$, so
$v^{\mathsf T}\nabla(p^{j+1}/(j+1)!)=p^j/j!$. Multiplying by $r$ and
integrating the product rule gives
$$
\boxed{\;
J_j(F)=v^{\mathsf T}(J_{j+1,+}-J_{j+1,-})-(r^{\mathsf T}v)I_{j+1}(F).
\;}
\tag{4}
$$
The parent-face value $I_{j+1}(F)$ is needed, not only child faces.

**Vertices.** At a zero-dimensional face, $I_j=p_F^j/j!$ and
$J_j=r(\text{vertex})I_j$; no new divisions or independent state are needed.

**Derivative interpretation.** With $p_\lambda=p+\lambda r$ and
$I_{j+1}(\lambda)=\int (p+\lambda r)^{j+1}/(j+1)!$, one has
$$
J_j=\left.\frac{\partial I_{j+1}(\lambda)}{\partial\lambda}\right|_{\lambda=0}.
$$
This is checked exactly in the prototype with dual numbers for nonsingular
$A$ (where the image branch does not change). The derivative route alone
needs mode/order $N+1$ and branch-change care at singular faces; (3)–(4)
avoid that.

### 2.1 Exact number of extra rows/states

Let $s'$ be the root dimension, and on a face of dimension $l$ let
$K_l=N+s'-l$ be the standard maximum unweighted order (as in
`integration.tex`: $I(F)$ holds $0\le j\le N+s'-l$). The standard
unweighted state has $K_l+1$ scalar rows on every face.

The augmented state consists of:
- $J_j$ for $j=0,\dots,K_l$: $K_l+1$ rows (one extra scalar complex row per
  order, same vector length as unweighted $I$);
- $I_j$ for $j=0,\dots,K_l+1$: $K_l+2$ rows, i.e. **one extra unweighted
  order per face**. The extra $I_{K_l+1}$ supplies the kernel-branch source
  $I_{j+1}$ in (4) at $j=K_l$. Consistency: a child of dimension $l-1$ has
  $K_{l-1}=K_l+1$, so its extended $I$ goes up to $K_{l-1}+1=K_l+2$, which
  covers image-branch child rows at $j\le K_l+1$ and kernel-branch child rows
  at $j+1\le K_l+2$; child $J$ up to $K_l+1$ covers image rows at $j\le K_l$
  and kernel rows at $j+1\le K_l+1$.

Therefore per face:
$$
\#\text{rows}_{\rm aug}=(K_l+1)+(K_l+2)=2K_l+3
=2\bigl(\#\text{rows}_{\rm std}\bigr)+1,
$$
i.e. **$K_l+2$ extra rows** over the unweighted face: $K_l+1$ weighted $J$
rows plus one extended $I$ row. On the root face ($l=s'$, $K=N$): standard
$N+1$ rows, augmented $2N+3$ rows ($N+1$ $J$ rows plus $I_{N+1}$). If a
particular face never needs the kernel branch in its subtree, the extra $I$
order is not needed there; the uniform $+1$ scheme is the worst-case bound
and simplifies streaming. At vertices the $J_j$ rows are scalar multiples
$r(\text{vertex})I_j$ and need no independent storage/divisions.

**Full-vector traversal (`complete`/middle split).** There are $3^{s'}$
faces; the vector size roughly doubles, plus one row per face. Each $J$ row
has the same child combination as the corresponding $I$ row plus one or two
scalar sources ($f J_{j-1}$ and $(r_0-r^{\mathsf T}z)I_j$ in (3), or
$-(r^{\mathsf T}v)I_{j+1}$ in (4)); measured total row count is
$2(\text{std})+(\#\text{faces})$. Memory for vectors/cache is ~2×.

**Two-layer streaming (`diagonal`, $s'\le4$).** Use height
$h=j+l$. With $I_h$ the layer of $I$-rows of height $h$ and $J_h$ the layer
of $J$-rows of height $h$: image-branch $J_j$ needs parent $I_j$ (same
height $h$) and $J_{j-1}$, child $J$ at height $h-1$; kernel-branch $J_j$
needs parent $I_{j+1}$ (height $h+1$), child $J$ at height $h$ (lower
dimension). Thus keeping $(I_h,I_{h+1},J_{h-1},J_h)$ gives a valid
layer-by-layer schedule: compute $I_{h+1}$, then $J_h$. Live slots are
$4\cdot3^{s'}$ complex residues versus $2\cdot3^{s'}$ unweighted, still
independent of $N$; ~2× memory. (If no kernel branches occur, three layers
$I_h,J_{h-1},J_h$ suffice; four is the uniform bound.)

### 2.2 Common denominator and scaled recurrence

The weighted Taylor integrand $r(x)E_N(p(x))$ has total polynomial degree at
most $2N+1$ (vs $2N$ unweighted), hence degree at most $2N+1\le2N+2$ in
each variable. Integrating monomials over $[0,1]^s$ shows the leaf integral
denominator divides
$$
(U')^s,\qquad U'=\operatorname{lcm}(1,\dots,2N+2).
$$
Since $2N+2=2(N+1)$ and $N+1\le2N+1$, $U'$ differs from
$U=\operatorname{lcm}(1,\dots,2N+1)$ by at most one factor of 2:
$$
\frac{U'}U\in\{1,2\},\qquad
\frac{U'}U=2\iff v_2(2N+2)>\lfloor\log_2(2N+1)\rfloor
\iff N+1\text{ is a power of two}.
$$
So $U'$ adds at most **1 bit** to the final denominator ($U'=2U$ only for
$N+1=2^k$). With common coefficient denominator $S$ clearing the
real/imaginary coefficients of $p$ and with the affine weight having
denominator dividing $S$ (on digit rectangles the weight coefficients are
rational with denominator dividing $S$; a separate weight denominator $S_r$
is absorbed into $S$ if needed), the scaled exact moments satisfy
$$
\tilde I_j=S^j j!\,I_j\in \frac1{U^s}\mathbb Z[i],\qquad
\tilde J_j=S^j j!\,J_j\in \frac1{(U')^s S}\mathbb Z[i],
$$
equivalently the $J_j$ denominator divides $(U')^s S^{j+1}j!$, and the
weighted Taylor sum $\sum_{j=0}^NJ_j$ has denominator dividing
$(U')^s S^{N+1}N!$ (vs unweighted $U^sS^NN!$). In the modular ring, edge
denominators $l+2j$ become $l+1+2j$ in (3); their 2-adic valuations are
bounded by the same $\lfloor\log_2(l+1+2K_l)\rfloor$, so $h[\text{dim}]$ can
grow by at most $O(1)$–$O(\log N)$ bits (absorbed in $K$, which is already
polynomial and $\log_2Q_N+G+3$ bits). The scaled recurrences are
$$
(l+1+2j)\tilde J_j
=\sum_i\left[\tilde J_{j,+,i}+z_i(\tilde J_{j,+,i}-\tilde J_{j,-,i})\right]
+jS(2c-z^{\mathsf T}b)\tilde J_{j-1}
+(r_0-r^{\mathsf T}z)\tilde I_j
\tag{5}
$$
(image branch; because $S^jj!J_{j-1}=jS\cdot S^{j-1}(j-1)!J_{j-1}$), and
$$
S(j+1)\tilde J_j
=v^{\mathsf T}(\tilde J_{j+1,+}-\tilde J_{j+1,-})
-(r^{\mathsf T}v)\tilde I_{j+1}
\tag{6}
$$
(kernel branch; dividing by $S(j+1)$ uses only odd inverses after tracking
the binary shift, exactly as the unweighted singular recurrence divides by
$S(j+1)$). At vertices $\tilde J_j=r(\text{vertex})\tilde I_j$.

### 2.3 Approximation error and absolute bounds

All $\ell^1$/Gaussian/tail/Taylor/rounding errors in the proof of
Proposition `prop:sum` are linear in the integrand, and on a box
$0\le i(x)<U<q\le2^n\le2^b\le2^\lambda$. Hence each absolute error bound
is multiplied by at most $q\le2^n$:
- *Indicator smoothing*: unweighted
  $D(B+1)^{D-1}2^{-\mu}<2^{-26b}$ becomes $<q\,2^{-26b}\le2^{n-26b}\le2^{-25b}$.
- *Omitted cells/lattice tails*: unweighted $<2^{-100\lambda}$ becomes
  $<2^{n-100\lambda}$.
- *Phase/Taylor truncation and $\pi',C'$ approximation*: absolute errors
  $2^{-240\lambda}$ and $(65536\lambda)^{N+1}/(N+1)!<2^{-2N}$ are multiplied
  by $q$; the adaptive Taylor remainder budget gains only $n$ bits against
  its huge margin, and $N,\lambda$ need not change asymptotically.
- *Rounding*: per-leaf rounding on the $128\lambda$-bit grid (with existing
  $2^{10\lambda}$ external factor bound) is multiplied by $q\le2^n$; the
  unweighted total error bound $2^{-26b}+2\cdot2^{-100\lambda}+2^{1-120\lambda}
  <2^{-20b}$ becomes at most $q\cdot2^{-20b}=2^{n-20b}$ (indeed much smaller
  because the dominant terms have $26b,100\lambda,120\lambda$ exponents).
- *Fourier product*: $|\widehat F_t-F_t|\le2^{-20b}$,
  $|\widehat S_t^{(1)}-S_t^{(1)}|\le2^{n-20b}$ (take the same $2^{-20b}$
  proof with $q$-scaled margin; or simply use the unweighted bound times q).
  With $|F_t|\le2^{2b}$ and $|S_t^{(1)}|\le q|\mathcal B|\le2^{3n}\le2^{3b}$,
  $$
  \begin{aligned}
  \left|\frac1\kappa\sum_t\bigl(F_tS_t^{(1)}-\widehat F_t\widehat S_t^{(1)}\bigr)\right|
  &\le 2^{2b}\cdot2^{n-20b}+2^{-20b}\cdot2^{3n}+2^{-20b}\cdot2^{n-20b}\\
  &\le 2^{n-18b}+2^{3n-20b}+2^{n-40b}\\
  &\le 2^{1+n-18b}+2^{n-40b}<\frac12
  \end{aligned}
  $$
  for $b\ge n$ (using $n\le b$ for $3n-20b\le n-18b$), in particular for
  all asymptotic $b\ge n+2$. The true recovered weighted integer lies in
  $[0,q(\ell-1)|\mathcal B|]\subset[0,2^{3n+b}]$, still far inside the
  rounding radius.
- *CRT height*: $Z_S$ has $\|Z_S\|_1\le q\|Z\|_1\le q^3(mq)^E$, so the
  polynomial height increases by $n=\lceil\log_2q\rceil$ bits
  ($H\to H+n$); retained product credit grows by $2mn$ bits
  ($G_0=2m(H+3)\to2m(H+n+3)$, at most $\sim n/D_0+1$ extra blocks, relative
  $O(1/H)$); per-prime weighted box integers/numerators/transform values need
  at most $+n$ bits; global CRT accumulators modulo $q$/primes do not widen.

The prototype checks these exponents on sample parameter rows (Sec. 3,
Test 4) and the denominator claims exactly.

---

## 3. Prototype and exact results

`c10_weighted_moment_prototype.py` uses only the standard library, exact
`Fraction`-based Gaussian rationals $\mathbb Q(i)$, exact integer polynomial
expansion/integration on $[0,1]^s$, exact cyclotomic arithmetic in
$\mathbb Z[\zeta_\kappa]$, and exact CRT. It is deterministic; saved runtime
is ~1.7 s (`c10_weighted_moment_prototype_output.txt`, 465 tracked
assertions plus per-box loops).

### Test 1 — augmented recurrence vs direct integration and dual derivative
Seven exact rational quadratic cases over $\mathbb Q(i)$: 1D nonsingular,
1D affine/kernel, 2D nonsingular complex symmetric, 2D singular image branch
($A=\operatorname{diag}(1+i,0)$, $b\in\operatorname{im}A$), 2D singular
kernel branch, 2D affine nullity 2, and 3D mixed rank-1 singular with both
branches on faces. For every $j\le N$ (N=2..4), $I_j$ and $J_j$ from (3)–(4)
match direct multivariate monomial integration exactly; the unweighted rows
match; and for nonsingular cases the dual-number derivative
$\partial_\lambda I_{j+1}(\lambda)|_0$ (with $p_\lambda=p+\lambda r$) equals
$J_j$ exactly (96 assertions). Vertices, image, and kernel branches are all
exercised.

### Test 2 — face-split Taylor integral, affine digit weight, external amplitude
On a 2D rational complex quadratic cell with $N=5$ and the digit-derived
affine weight $i(x)=x_0+4x_1$ after parameterization
$x_0=2+3u_0$, $x_1=1+2u_1$ (so $r(u)=6+3u_0+8u_1$), the face-recursive
weighted Taylor sums $\sum_{j\le5}J_j$ and $\sum_{j\le5}I_j$ match direct
exact polynomial integration; multiplication by a complex external scalar
$C$ matches both `C*T` and the sum of `C*J_j`; the dual derivative of the
exact unweighted $(N+1)$-th Taylor moment matches the weighted Taylor sum
(11 assertions). All $3^2=9$ faces are visited.

### Test 3 — denominator bounds $U$ vs $U'$
For every $N=1,\dots,4096$: $U'/U=1$ for 4084 values and $=2$ for 12 values
(the 12 powers of two $N+1\in\{2,4,\dots,4096\}$); ratio 2 iff $N+1$ is a
power of two, with 0 exceptions. For a 2D rational quadratic with common
denominator $S=6$ and affine weight denominator $S$, all 63 exact
denominator divisibility assertions pass for $N=0,\dots,6$:
$\operatorname{den}(I_j)\mid U^sS^jj!$,
$\operatorname{den}(J_j)\mid (U')^sS^{j+1}j!$, and the weighted Taylor sum
denominator divides $(U')^sS^{N+1}N!$. The scaled recurrence (5) is checked
exactly on a 1D image-branch face for $N=4$.

### Test 4 — weighted absolute-error and Fourier-product margins
Sample rows $(n,D,b,\lambda)$ with $b=n+8$ and
$\lambda=b+D\lceil\log_2(128(b+1))\rceil$ give base-2 exponents:

| $n$ | $D$ | $b$ | $\lambda$ | $\log_2(q\cdot\text{smooth})$ | $\log_2(q\cdot\text{tail})$ | $\log_2(\text{product error})$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 2 | 16 | 40 | −408 | −3992 | −279 |
| 16 | 4 | 24 | 72 | −608 | −7184 | −415 |
| 32 | 6 | 40 | 118 | −1008 | −11768 | −687 |
| 64 | 8 | 72 | 184 | −1808 | −18336 | −1231 |
| 128 | 8 | 136 | 256 | −3408 | −25472 | −2319 |

All are far below $2^{-20b}$ and product error $<1/2$.

### Test 5 — exact weighted Fourier inversion on prime-field digit boxes
Exact $\mathbb Z[\zeta_\kappa]$ arithmetic for auxiliary primes with
least-nonnegative $f_u=[w^u]_\ell$, actual bases
$U_{ab}=g^{B^{a+b}}\bmod q$, $V_b=(h^{-1})^{B^b}\bmod q$, logarithms
$\alpha,\beta$:
- Full and paired inversions (analytic $t=0$, conjugate pairs
  $t\leftrightarrow\kappa-t$ via $F_{\kappa-t}=\overline{F_t}$,
  $S_{\kappa-t}^{(1)}=\overline{S_t^{(1)}}$, self mode $t=\kappa/2$ once)
  equal the direct weighted and unweighted integer box sums for F7 full
  ($B=3,d=2$), F7 prefix $U=5$ (2 boxes), F11 full ($B=4,d=2$, 4 boxes), and
  F13 full; two auxiliary primes each.
- All prefixes $U=1,\dots,M$ for F5 and F7: every digit box passes paired
  weighted/unweighted inversion (26 checks).
- $S_0^{(1)}$ equals the analytic weighted box sum exactly.
- Negative controls all mismatch as required: wrong weight scaling
  ($2S_t^{(1)}\to2D^{(1)}$, $3S_t^{(1)}$, $S_t^{(1)}+S_t$, unweighted
  $S_t$ in weighted target), dropping the $t=0$ term, replacing weighted
  $S_0^{(1)}$ by unweighted box size where distinct, and both conjugate-sign
  errors (no conjugation `2*F_t*S_t` and minus instead of plus). Total 232
  Fourier assertions.

### Test 6 — Fourier boxes → CRT → first-moment recovery on small fields
For prime fields ($m=1$, reconstruction remark $A=1,c=Z$), the actual lifted
integer polynomials $Z=\sum_{i<U,j<M}\prod U_{ab}^{x_ay_b}\prod V_b^{y_b}$
and $Z_S=\sum i\prod\cdots$ are evaluated by summing exact weighted Fourier
box integers modulo auxiliary primes, then reconstructed by CRT using an
input-only height bound (analogous to $H$, not the exact reference sums).
- F5 exhaustive, $q=5,B=2,d=2$: 16 pairs (11 members, 5 nonmembers,
  4 identity targets, 3 proper-subgroup members), max 5 primes/pair; CRT
  reconstructs exact $Z,Z_S$; $H\equiv-Z\bmod q$, $S\equiv-Z_S\bmod q$;
  C10-5 formula $x=c^{-1}(S-r\binom c2)\bmod q$ recovers every member and
  rejects every nonmember ($H=0$ branch).
- F7 exhaustive, $q=7,B=3,d=2$: 36 pairs (21 members, 15 nonmembers,
  6 identity, 9 proper subgroup), max 14 primes/pair; all pass. Over pairs,
  $P$ has 12–66 bits, $Z_S$ 7–34 bits, input height bound 8–60 bits.
- F16 ($x^4+x+1$) and F25 ($x^2+2$) direct formula audit: 225 cases
  (147 members, 78 nonmembers, 15 identity, 27 proper, 146 with $r>p$,
  118 with $x\ge p$) and 576 cases (301, 275, 24, 109, 284, 194), exactly
  matching C10-5/audit counts; mod-$p$ insufficiency is explicit.
- Scope of this pipeline test: prime fields only. The extension-ring
  Teichmüller/lattice/LLL reconstruction layer is not instantiated here.

### Test 7 — measured row overhead
For $s=2$ ($3^2=9$ faces), $K_l=N+2-l$:

| $N$ | std I rows | extended I rows | J rows | augmented total | ratio total/std |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 39 | 48 | 39 | 87 | 2.2308 |
| 4 | 57 | 66 | 57 | 123 | 2.1579 |
| 8 | 93 | 102 | 93 | 195 | 2.0968 |
| 16 | 165 | 174 | 165 | 339 | 2.0545 |
| 32 | 309 | 318 | 309 | 627 | 2.0291 |

Exact identity in the test: augmented total $=2(\text{std})+(\#\text{faces})$,
i.e. $2K_l+3$ per face. Streaming slots $4\cdot3^s$ vs $2\cdot3^s$,
independent of $N$.

---

## 4. Evaluator overhead and cost accounting

**Per box/frequency evaluator.** Face count $3^{s'}$ and recursion tree are
unchanged. Per face, rows go from $K_l+1$ to $2K_l+3$; total across faces is
$2\cdot\text{std}+\#\text{faces}$, ratio $2+O(3^{s'}/N)$. Each added $J$ row
has ~1–2 extra scalar multiplies/adds (source terms in (3)/(4)), so
arithmetic is roughly $2$–$2.5\times$ an unweighted box-frequency
evaluation. Streaming memory is $2\times$ (4 vs 2 layers); full-vector memory
~2×. No dependency on $d$, $N$, $t$, or frequency count beyond this constant
factor. $F_t$, auxiliary primes, roots, logs, frequencies, box tables,
lattice, and $t=0$ analytic sum are unchanged.

**Precision/CRT.** $U'$ adds at most 1 bit to final denominators; local
2-adic shifts grow by $O(\log N)$ bits at most; per-box weighted integer/
numerator/transform width gains at most $n=\lceil\log_2q\rceil$ bits; $b$,
$\lambda$, $N$, and dyadic grids do not change asymptotically because all
error margins absorb $q\le2^n$ (Sec. 2.3). CRT height $H\to H+n$ bits,
product credit $+2mn$ bits ($\sim n/D_0+1$ extra blocks), global CRT
accumulators unchanged. (Audit corrections applied here.)

**Whole extraction accounting.** Let $T$ be one unweighted scalar extraction
(all boxes/frequencies at one target/prefix) and $T_{\rm eval}$ one
box-frequency evaluation, with constant $c_A\approx2$–$2.5$:
- Separate runs: unweighted count $T$ + weighted moment
  $T_{\rm moment}=c_A T$ gives $(1+c_A)T+O(\mathrm{poly}(b))$ (one-count
  plan), **not** `2T+T_moment`; the earlier `T_moment=c_A T_eval` typo is
  fixed: $T_{\rm moment,eval}=c_AT_{\rm eval}$, $T_{\rm moment}=c_A T$.
- Combined augmented scan: because the same augmented cells produce both
  $I$ and $J$, and all auxiliary-prime/root/frequency/box data are shared,
  one scan yields both global scalars $Z$ and $Z_S$ and both CRT coordinates
  at cost $\approx c_A T$ (~2–2.5T), plus a second CRT reconstruction
  (+n bits credit). Nonmembers can either stop early after an unweighted
  count (cost $T$ for nonmember) or pay the combined scan.
- $d$ separate digit-weighted sums: still requires the same new weighted
  evaluator per digit (only the amplitude bound drops from $n$ to
  $\approx\lceil\log_2B\rceil$ bits), so it is a fallback, not a proven
  independent route.

**Is $T_{\rm moment}=\Theta(T)$ supported by the recurrence?** Yes at the
algebraic/row-arithmetic level: the recurrence closes with one extra scalar
$J$ row per face/order plus one extra unweighted order per face, constant
factors independent of $N,d,t$; the prototype verifies exactness on all
branches and measures the constant. It is still a structural/measured
constant-factor statement, not yet a theorem about the full Hexagon
bit-operation count or Lean implementation.

---

## 5. What remains unproven / gaps to close

1. **Full weighted window/Poisson numerical pipeline.** The prototype tests
   the affine-weight face/Taylor algebra and exact Fourier/CRT layers
   separately; it does not run the Gaussian endpoint decomposition, Poisson
   dual-lattice summation, adaptive Taylor cutoff, dyadic $\pi',C'$, or
   rounding grid with the affine weight. A formal weighted leaf derivation
   (including dual-variable linear factors and absolute bounds with amplitude
   $q$) is still needed.
2. **Modular/FLINT and reference-code implementation.** Implement the scaled
   augmented rows (5)–(6) in `(Z/2^K Z)[i]` with $h$ shift bookkeeping and
   the four-layer streaming schedule; verify against exact rows; update the
   consistency bound to $q(\ell-1)|\mathcal B|$ (or signed centered bound);
   test a genuinely long-axis weighted box and full default-schedule solver
   timing (currently unmeasured in `MOMENTS.md`).
3. **Lean formalization.** Weighted moment definition, recurrences (3)–(4),
   extra order/rows, denominator theorem for $U'$, magnitude/error bounds
   with amplitude $q$, weighted Fourier inversion identity, and CRT height
   $H\to H+n$ are not formalized. Existing Lean `FaceMoments`/`ModularIntegral`
   cover only unweighted scalar $I_j$.
4. **Extension fields and full reconstruction.** The toy Fourier+CRT pipeline
   is prime-field $m=1$ only ($A=1,c=Z$); Teichmüller lifts, $F_\nu$ shifts,
   block lattices/LLL, and extension-ring scalar recovery with weighted $Z_S$
   are not tested. Characteristic-2 handling rests on the direct F16 formula
   audit.
5. **Constant $c_A$ at full scale.** Only row/state counts and small exact
   symbolic arithmetic were measured; full bit-operation timing and memory
   for large $N,s'$ and the exact asymptotic constant relative to
   Proposition `prop:sum` remain unmeasured.
