# Hexagon lattice-Gaussian DLP ideas for ECDLP (`2612.01628v2` vs Zhang `L[1/2,sqrt12]`)

Sources audited (read-only):
- Hexagon `hexagon:2612.01628v2`, *Deterministic discrete logarithms in finite fields via lattice Gaussian sums*: web record, PDF, and LaTeX source archive (`https://hexagonmath.org/src/2612.01628v2`). The record calls it v2/28 pages; the downloaded archive's `main.tex` header says Preprint v2.4, 16 Dec 2026, code branch `dlog-v2.4`.
- Zhang ECDLP preprint full text `ec_dlog_sqrt12_full.txt` (16 Dec 2026, 37 pp.).
- `RESEARCH_LOG.md` Sec. 287.

This is a source/mechanism audit, not a reproduction of the Lean/Python artifacts. No ECDLP or $O(n^{1/3})$ claim is made below.

---

## 1. Hexagon paper: precise claims and mechanism

### 1.1 Claim, parameters, and leading constant

For $q=p^m$, $n=\lceil\log_2 q\rceil$, $\ell=\log_2 n$, $X=\sqrt{n\ell}$, given $p$, a monic irreducible $f$, and nonzero $g,h$ in the power-basis field, a uniform deterministic multitape Turing machine returns the least $x\ge0$ with $g^x=h$ or $\bot$ if absent, with
$$
\log_2 T\le 2\sqrt6\,X+\sqrt6\sqrt{n/\ell}\log_2\ell+O(\sqrt{n/\ell}),\qquad S=n^{O(1)}\text{ bits}.
$$
Thus time is $L_q[1/2,2\sqrt6]$ ($2\sqrt6\approx4.899$) and peak working space is **polynomial in $\log q$**, uniformly in characteristic and extension degree. No smoothness tests/estimates, no factor base/relation search, and **no factorization of $q-1$** are used. The field presentation is a promise.

Parameters: with $c=\sqrt{8/3}\approx1.633$, $d=\min(n,\lceil c\sqrt{n/\ell}\rceil)$, $B=2^{\lceil n/d\rceil}$, $D=2d$, $E=d^2B^2+dB$, and $R_0=(E+1)(n+1)^{10}$:
- auxiliary prime cutoff: $\log_2 R_0=(2/c)X+O(\ell)$, coefficient $2/c$;
- arithmetic outside bilinear sums (shift search, block rescans, explicit CRT): coefficient $6/c=3\sqrt{3/2}\approx3.674$;
- numerical part: $R_0^2\,2^{O(d)}X^{3d}\poly(n)$ (boxes $d^2$ and dimension factors absorbed in $2^{O(d)}$), coefficient $4/c+3c/2$;
- $\max\{6/c,\,4/c+3c/2\}$ is minimized at $c=\sqrt{8/3}$ by the second term, giving $2\sqrt6$; the residual $\sqrt6\sqrt{n/\ell}\log_2\ell$ comes from $3d\log_2 X$.

### 1.2 Mechanism chain

1. **Prefix count and bisection.** For $0\le U\le q-1$, $\mathcal H(U)=\#\{0\le i<U:g^i=h\}$. One count followed by $O(n)$ bisection counts recovers the least exponent (and tests nonmembership). Counts can exceed $p$, so they are not computed modulo $p$.

2. **Exact lift to characteristic $q$.** Let $F=Y^m-\sum_{i<m}a_iY^i$ be the integer lift, $R=(\mathbb Z/q\mathbb Z)[Y]/(F)$, and $\rho:R\to\mathbb F_q$ reduction mod $p$. Then $R$ has characteristic $q$ and rank $m$. For $u\in\mathbb F_q$, choosing any lift $V$ and setting $\widehat u=V^q$ gives a well-defined multiplicative section (Teichmüller lift). For $M=q-1$,
   $$
   \sum_{i<U}\sum_{j<M}(\widehat g^{\,i}\widehat h^{-1})^j
   =\sum_{i<U}\sum_{j<M}(\widehat g^{\,i}\widehat h^{-1})^j=-\mathcal H(U)\cdot1\quad\text{in }R.
   $$
   Inner summands vanish for $g^i\ne h$ (a unit minus $1$ is a unit) and equal $M=-1$ mod $q$ for $g^i=h$. Since $0\le\mathcal H(U)<q$, the integer count survives reduction exactly.

3. **Digit polynomial never expanded.** Write $i,j$ in radix $B$ with $d$ digits $x_a,y_b$; form lifted bases $U_{ab}=[\widehat g^{B^{a+b}}]_R$ and $V_b=[(\widehat h^{-1})^{B^b}]_R$, and
   $$
   Z(Y)=\sum_{i<U}\sum_{j<M}\prod_{a,b<d}U_{ab}(Y)^{x_ay_b}\prod_{b<d}V_b(Y)^{y_b}.
   $$
   Each box (disjoint union of at most $d^2$ boxes, one per most-significant differing digit) has dimension $D=2d$ and side at most $B$. Degree $\le(m-1)E$, $\ell^1$ coefficient norm $\le q^2(mq)^E$.

4. **Short polynomial multipliers and one scalar evaluation per auxiliary prime.** Rather than reconstructing a degree-$<m$ polynomial from many values, shift $F_\nu=F-\nu q$ to obtain many primes $r\le R_0$ with roots $t_r$; group primes into blocks $W$, and use LLL to find a short $U_W$ in the lattice $\langle W,WY,\dots,WY^{m-2},C_W\rangle$, $C_W=(F_\nu(Y)-F_\nu(T_W))/(Y-T_W)\bmod W$. It annihilates $Y-t_r$ modulo each prime in the block and is nonzero in $\mathbb F_q$. With $A=\prod_W U_W$, $z=Z\bmod F_\nu$, $L=Az\bmod F_\nu$, choose a coordinate $a'_j=[Y^j]A\ne0\bmod p$. Then
   $$
   c=[Y^j]L\equiv -a'_j\mathcal H(U)\pmod q,\qquad
   c\equiv a'_j Z(t_r)\pmod r\quad(r\mid P).
   $$
   Only the **single scalar value** $Z(t_r)\bmod r$ is needed per auxiliary prime. Explicit CRT with truncated rational sums recovers $c\bmod q$ without storing the giant prime product $P$; this gives polynomial workspace, and rescans/CRT cost $R_0^3\poly(n)$ outside the numerical sums. The scalar evaluation is called once per prime.

5. **Fourier inversion per prime/box/frequency.** At $t_r\bmod r$, compute discrete logs of the $s=d^2+d$ bases to a generator $w$ (without factoring $r-1$). Then each box contribution is the integer identity
   $$
   \sum_{(x,y)\in\mathcal B}[w^{P(x,y)}]_r
   =\frac1{r-1}\sum_{t=0}^{r-2}F_tS_t,\qquad
   P(x,y)=x^{\mathsf T}\alpha y+\beta^{\mathsf T}y,
   $$
   where $F_t$ is the DFT of $[w^u]_r$ and $S_t=\sum_{(x,y)\in\mathcal B}e(tP(x,y)/(r-1))$. Absolute error $2^{-20b}$ per factor suffices to round the average exactly.

6. **Continuous digit-interval decomposition sharing one lattice enumeration.** Each digit indicator is smoothed by a Gaussian CDF difference with $\ell^1$ error $<2^{-\mu}$, $\mu=128(b+1)$; dyadic widths are telescoped:
   $E_{s_J}=E_L+\sum_{j=1}^J(E_{s_j}-E_{2s_j})$.
   The coarse term is an integral over $t\in[0,1]$ of a Gaussian centered inside the interval; each fine difference is an integral over $t,u\ge0$ against a Gaussian (endpoint sign/scale sum), with dimension $s'\in[D,2D]$. Choosing one integral per axis and partitioning fine half-lines into cells of length $\Delta=\lfloor\sqrt{\lambda/(2D)}\rfloor$ with endpoints $H$ satisfying $\|H\|^2\le1024\lambda$ ($\lambda=b+D\lceil\log_2\mu\rceil$) leaves at most $2^{15D}$ retained rectangles per integral choice and $\le2^{O(D)}(\log B+\log\mu)^D$ groups total. Inside one group the centers vary continuously; a single **reference-ball enumeration** and one lattice reduction per group are shared across all centers in that group, with uniform tail bounds.

7. **Partial Poisson summation on a selected sublattice.** For fixed widths and bilinear matrix, the Gaussian-times-phase digit sum becomes $(\det S_y)\sum_{w\in\Lambda+c}e^{-\pi\|w\|^2}e(\langle\xi,w\rangle)$ with a lattice $\Lambda$ depending only on widths and $A$; center changes only shift/frequency. An HKZ basis and split into prefix/sub-suffix (found with at most $D+1$ HKZ reductions) puts projected suffix lengths $g_{k+1},\dots,g_D$ and dual-prefix lengths $g_k^{-1},\dots,g_1^{-1}$ in favorable product segments. Poisson summation on cosets of the prefix sublattice $L$ gives a coset sum over $T$ and dual vectors $w\in L^*$. A reference ball of radius $4096\lambda$ (enumerated with node bound $(D+1)e^{\pi D}\prod_i(1+\theta/h_i)\le(D+1)e^{\pi D}(2\theta)^D$, $\theta=\max(\sqrt D,R_*/\sqrt D)$) and covolume amplification bound $1/\operatorname{vol}L\le C_*^D\le2^{4\lambda}$ control all centers uniformly.

8. **Quadratic exponential integration and cube-face moments.** At each retained enumerated point, the residual integral over a rectangle becomes $C\int_{[0,1]^{s'}}e^{\pi q_0(x)}dx$ with a complex quadratic $q_0(x)=-(\text{real quadratic})-\sum_{\rm fine}(t_i+u_i)^2/3+2i\,\delta\phi(x)$ and $|q_0|\le16384\lambda$. Truncate $e^{\pi q_0}$ by a Taylor polynomial $E_N$ ($N=2^{20}\lambda$, or adaptive $N+1=\max(\lceil24H\rceil,256\lambda)$) and integrate its quadratic powers exactly:
   - moments $I_j(F)=\int_{[0,1]^l}p_F(x)^j/j!\,dx$ on cube faces satisfy codimension-one recurrences. If linear term $b\in\operatorname{im}A$ and $2Az=b$: $(l+2j)I_j=\mathbf1^{\mathsf T}I_{j,+}+z^{\mathsf T}(I_{j,+}-I_{j,-})+(2c-z^{\mathsf T}b)I_{j-1}$. If $b\notin\operatorname{im}A$, choose $v\in\ker A$ with $b^{\mathsf T}v=1$: $I_j=v^{\mathsf T}(I_{j+1,+}-I_{j+1,-})$.
   - A divide-and-conquer sum over face paths via middle faces (dimension split $a\to\lfloor a/2\rfloor,\lceil a/2\rceil$) reduces $(s')!$ face-ordering enumeration to $2^{O(s')}$ matrix operations.
   - Exact rational arithmetic is done in $(\mathbb Z/2^K\mathbb Z)[i]$ after a common power-of-two scaling clears dyadic denominators, with only polynomially many matrices live. To avoid huge denominators from dyadic $\pi'$, moments of unscaled $q_0$ are computed first and the scalar Taylor evaluation is deferred via binary splitting. This yields polynomial working space and per-sum time $2^{O(D)}\poly(n)(\log_2B+\log_2\mu)^D(\sqrt D+\sqrt{\lambda/D})^D$ ($\approx X^{3d}$).

### 1.3 Lean scope, provenance, and review caveat

- **Lean scope.** The companion Lean 4 development proves correctness (`solve_correct`: least solution or nonmembership; `coefficients`: polynomial divisibility $f\mid g^j-h$; `count_correct` agrees with original field counts) and a **weighted operation bound** $2\sqrt6+\varepsilon$ for both uniform and adaptive degree rules, plus explicit storage/precision bounds and the rational/deferred-moment transforms. The Lean formal schedule uses a one-bit-per-prime credit rule and a cube with an unused integration variable on coarse axes. The full **bit-time and peak-space bounds are proved by hand**, not end-to-end in Lean. The rational transform and prime-field solver are executable in Lean; the general field wrapper uses noncomputable Mathlib quotient-ring operations. The Lean kernel replay and declaration/axiom audit are reported in Sec. 9.1; the Python implementation and measured runs are checked separately.
- **AI provenance / human review.** Hexagon's record states **“Primarily AI-generated text. Human understanding: no parts”** and “None of this contribution has been checked and understood by any human.” The author proposed the objective; OpenAI GPT-6.3-Astra/Codex contributed substantially to algorithm design, derivations, Lean formalization, experiment code, checks, and drafting. The paper itself notes the bit bounds are asymptotic with very large explicit precision constants and no practical crossover is inferred. This provenance is a serious review caveat, not a mathematical refutation.
- **Numerical scope actually tested.** Complete short-axis solves are only for tiny fields ($q=4,8,9,23$; seconds to ~468 s vs microseconds for BSGS). Lift/search tests cover all ordered pairs for $q\in\{2,3,4,5,7,8,9,11,13\}$ and 3,899 nonempty prefixes (10 counts divisible by $p$). Moving-center checks cover two complete one-moving-axis sums ($L=257$ and $L=2^{31}-1$) and 32 four-dimensional cells with two moving axes (257,263); there is **no complete two-long-axis sum and no full solver timing with a naturally long axis**. One shifted cell at $\lambda=36$ ($L=257$, $N=9{,}215$) already needs 9,216 working bits and ~4.1 GB RSS (full face vectors; ~364 MB with two layers), and the reported deferred modulus is 301,253 bits (the 85M-bit nondeferred variant was not run). A long-axis estimate at $n=64,d=6$ yields ~$3.24\cdot10^{65}$ retained rectangles for one frequency, with no timing/crossover claim.

---

## 2. Comparison with Zhang ECDLP `L_q[1/2,sqrt12]`

### 2.1 ECDLP parameters and where $Y^{10}+Y^6n^{d/2}$ comes from

Zhang's ECDLP paper uses $a=\lceil\sqrt n\rceil$, $d=\lceil\sqrt{12n/\lceil\log_2 n\rceil}\rceil$, $g=\lceil a/d\rceil$, $A_{\rm rad}=2^{\lceil n/(2a)\rceil}$, $B=A_{\rm rad}^2+1$, $Y=B^g$, so
$$
\log_2B=n/a+O(1),\quad \log_2Y=n/d+O(\sqrt n),\quad d\sim\alpha\sqrt{n/\log_2 n},\quad \alpha=\sqrt{12}\approx3.464,\quad \log_2Y/X_n\to1/\alpha.
$$
Here $X_n=\sqrt{n\log_2 n}$ is the same variable as Hexagon's $X$. Hidden factors are denoted $D_*=2^{O(\sqrt n)}$. The paper proves
$$
T\le D_*\,(Y^{10}+Y^6n^{d/2}),\qquad \text{peak space }S\le D_*Y^2\text{ bits},
$$
with the two rows: (i) $Y^8$ array/record operations at $Y^2$ tape-access cost $\to Y^{10}$; (ii) $Y^2$ interpolation node evaluations/group at $Y^4n^{d/2}$ each $\to Y^6n^{d/2}$. The leading constant comes from maximizing $10/\alpha$ and $6/\alpha+\alpha/2$: $\alpha=\sqrt{12}$ minimizes the second term to $\sqrt{12}=2\sqrt3\approx3.464$, where the first term is $5/\sqrt3\approx2.887$.

Origins of the factors:
- **$Y^2$ nodes per group (Lemma 10.1/eq. (7.4)):** interpolation degree $N\le D_*Y^2$ in the Tate/deformation parameter $t$ (and the interpolation-before-division trick for common denominators containing $p$). Each node is a unit scalar in the field, so $N$ scalar node evaluations are made per group.
- **$Y^4$ frequency tuples per node (Prop. 8.1):** the redundant-digit common-weight identity (Lemma 6.1) uses at most $2g+2$ cleared-weight tables; finite Fourier inversion of each has period $L'_i=8h(m_i+1)$ with $m_i+1\le B^2n^{O(1)}$. Their product is $N_f\le D_*(B^2n^{O(1)})^{2g}\le D_*Y^4$ outer interval-sum calls per node (plus polynomial auxiliary-prime/interpolation factors).
- **$n^{d/2}$ per interval-sum call (Theorem 9.1):** each of at most $d$ affine interval restrictions is smoothed by endpoint error-function differences with $J_i=O(\log L_i)$ dyadic scales, giving $N_G\le\prod_i(1+2J_i)\le[O(1+\log_2(2L)+\log_2 n)]^d$ groups. Since $\log_2(2L)=O(X_n)$ and $\log_2X_n=\frac12\log_2n+O(\log\log n)$, $N_G\le D_*n^{d/2}$; inside each group, half-integer frequency variables are kept as lattice variables, short-box contraction (Lemma 9.2) costs $2^{O(s+d\log\log n)}$ with $s=O(\sqrt n)$, and recursive doubling/Voronoi Gaussian evaluation (Theorem A.1) costs $2^{O(r)}\poly(N+P)$. All but the $N_G$ factor are absorbed into $D_*=\poly(n)2^{O(\sqrt n)}$.

### 2.2 Unified comparison (same $X=\sqrt{n\log_2 n}$)

Write a generic bound $T\approx D_*Y^p n^{r d}$; with $\log_2Y\approx X/\alpha$ and $d\log_2n/X\to\alpha$, its normalized exponent is $\max\{u/\alpha,\;p/\alpha+r\alpha\}$, where $u$ is the dense-array/external exponent ($p_0=u$ in the sensitivity table below).

| Item | Hexagon `2612.01628v2` | Zhang ECDLP `sqrt12` |
|---|---|---|
| Time form | $\max\{6/c,\;4/c+3c/2\}$ | $\max\{10/\alpha,\;6/\alpha+\alpha/2\}$ |
| Effective $(p,r)$ in $Y^p n^{rd}$ | $(4,3/2)$: $R_0^2\sim B^4$, per sum $X^{3d}$ ($3d\log_2X\approx1.5d\log_2n$) | $(6,1/2)$: $Y^2$ nodes $\times Y^4$ frequencies; interval sum $n^{d/2}$ |
| Optimal parameter | $c=\sqrt{8/3}\approx1.633$, $d\sim1.633\sqrt{n/\ell}$ | $\alpha=\sqrt{12}\approx3.464$, $d\sim3.464\sqrt{n/\log_2n}$ |
| Leading constant $2\sqrt{pr}$ | $2\sqrt6\approx4.899$ | $\sqrt{12}=2\sqrt3\approx3.464$ |
| Nonbinding array/external term at optimum | $6/c=3.674<4.899$ | $10/\alpha=2.887<3.464$ |
| Peak space | $n^{O(1)}$ bits (polynomial $\log q$; streaming blocks, rescans, explicit CRT) | $D_*Y^2$ bits (dense coefficient arrays needed for single-head locality), leading $\log_2S/X\sim2/\alpha\approx0.577$ plus $D_*$ |
| Core sum evaluator | Smooth intervals $\to$ shared reference-ball direct lattice enumeration + partial Poisson on split sublattice + face-moment cube integration; per-sum cost gains an extra $X^d$ enumeration factor | Smooth intervals + shared damping parameter/extrapolation + half-integer frequency variables kept in lattice + short-box contraction + recursive doubling/Voronoi Gaussian; polynomial in precision inside $2^{O(s)}$; no explicit $X^d$ lattice-enumeration factor |
| Arithmetic shell | Single-base geometric filter in char-$q$ Galois ring, prefix count, aux-prime Fourier inversion, one scalar eval + short LLL multiplier CRT | Elliptic-net regularized quotient/telescoping sphere weights, redundant base/common weights, integral Tate deformation, interpolation before $p$-denominator division, aux-prime reconstruction, symbolic theta series |

Interpretation: ECDLP has the **lower constant** not because it has fewer frequency factors (it pays $p=6$ vs Hexagon's $p=4$), but because its analytic evaluator reduces the per-sum interval exponent $r$ from $3/2$ to $1/2$ (factor 3 reduction in $r$: $2\sqrt{4\cdot3/2}=4.899$ vs $2\sqrt{6\cdot1/2}=3.464$). Hexagon instead achieves polynomial space and avoids ECDLP's interpolation-node $Y^2$ factor, but its direct reference-ball lattice enumeration costs an extra $X^d$ per sum, overwhelming that gain.

---

## 3. Transferable ideas and explicit cost-exponent impacts

### 3.1 What each Hexagon idea does to Zhang's ECDLP

| Hexagon idea | Where it maps in ECDLP | Effect on $T\le D_*(Y^{10}+Y^6n^{d/2})$ | Verdict |
|---|---|---|---|
| Continuous digit-interval decomposition sharing one lattice enumeration across centers | ECDLP already smooths each interval (Thm. 9.1) and keeps half-integer frequencies as lattice variables; no discrete center enumeration per Gaussian. | Does **not** reduce $Y^2$ nodes, $Y^4$ frequency tuples, or $n^{d/2}$ scale groups. Hexagon itself still has $(\log B)^{2d}$ integral choices per sum; importing its direct enumeration would make $r$ worse ($1/2\to3/2$). | No leading-constant gain; at most constant/implementation ideas. |
| One reference lattice reduction/enumeration per group; avoid repeated reduction | Theorem A.1's recursive doubling/Voronoi is called many times across $\epsilon_j$, $t_j$, paths, and auxiliary primes inside $D_*$. Sharing/caching preprocessing when the quadratic form repeats could shave a $D_*$ or polynomial factor. | Only hidden $D_*=\poly(n)2^{O(\sqrt n)}$/preprocessing cost; $\log_2D_*=o(X_n)$, so normalized constant unchanged. | Potential practical/engineering savings, not asymptotic. |
| Partial Poisson on selected sublattice + HKZ split + uniform node bound | ECDLP's Theorem A.1 already evaluates unrestricted Gaussian sums in $2^{O(s)}\poly(N+P)$ by recursive doubling and Voronoi closest vectors, avoiding the $X^d$ ball enumeration that Hexagon pays. | Swapping would add an $X^d$ factor, moving $r$ up; not helpful for leading exponent. Small-dimension direct enumeration may be simpler at low precision only. | Regression asymptotically; possible toy benchmark only. |
| Quadratic exponential integration + cube-face recursion moments + deferred scalar | ECDLP avoids continuous center integration; its Gaussian routine is already polynomial-space recursive. Face recursion is a clean $2^{O(s)}$ polynomial-space integrator if one ever integrates smoothed centers or evaluates a box quadratic exponential. | No reduction in $N_G=(Xn)^d$, $Y^2$, or $Y^4$; could at most replace polynomial-space internals / offer small-dimension integration alternative, hidden in $D_*$. | Conceptual/implementation alternative; no $L[1/2]$ constant gain. |
| Prefix count + lift to char $q$ (Galois ring Teichmüller) | Uses the cyclic multiplicative group and base-$g$ geometric filter; ECDLP uses elliptic-net weights on spheres and already isolates single nonzero contributions, avoiding integer count wrap. No Teichmüller multiplicative section for curve points/net weights is known. | No reduction of $Y^6n^{d/2}$ terms. Relevant only to multiplicative $\mathbb F_q^\times$ queries (and some bounded multi-base counts, Sec. 4). | Not transferable to ECDLP leading cost. |
| Short polynomial multipliers / one scalar eval per aux prime / explicit CRT | Solves degree-$m$ field-coordinate reconstruction when the target mod $q$ is a known scalar $\mathcal H(U)$. ECDLP's node target is a polynomial/ring element in $t$ modulo $p^e$ (and it interpolates in $t$ before dividing by $p$), with no known scalar coordinate. Could at best streamline aux-prime interpolation inside Sec. 8.1 (already $D_*$ overhead). | Does not eliminate the $Y^2$ interpolation-node factor or $Y^4$ table-period product. | No leading-constant gain; possible minor arithmetic cleanup only. |
| Polynomial streaming space (blocks/rescans/explicit CRT) | ECDLP currently stores $D_*Y^2$-bit dense arrays; streaming/recomputation could reduce space toward $D_*\,\poly(n)$ but adds repeated tape/array work. | $Y^{10}$ term is nonbinding at the current optimum; reducing it alone leaves $\sqrt{12}$ untouched. Space improves practically only if recomputation/tape movement is controlled. | Space/time tradeoff, not leading-time improvement. |

### 3.2 Quantified sensitivity: what must change to lower the constant

For $T\le D_*(Y^{p_0}+Y^p n^{rd})$ (with array exponent $p_0$, binding-term $Y$-exponent $p$, interval exponent $r$), the normalized exponent is
$$
C(\alpha)=\max\{p_0/\alpha,\;p/\alpha+r\alpha\}.
$$
The second term has minimum $2\sqrt{pr}$ at $\alpha=\sqrt{p/r}$. If $p\ge p_0/2$ the array term is at or below that minimum and $C_{\min}=2\sqrt{pr}$; if $p<p_0/2$ the maximum is minimized at the intersection $\alpha=\sqrt{(p_0-p)/r}$ with value $p_0\sqrt{r/(p_0-p)}$ (array term binding). Current ECDLP: $(p_0,p,r)=(10,6,1/2)$, $p=6\ge5$, $C_{\min}=2\sqrt3=\sqrt{12}=3.464$, $\alpha=\sqrt{12}$.

| Hypothetical change | $(p_0,p,r)$ | Optimal $\alpha$ | Leading constant $C_{\min}$ | Note |
|---|---|---|---|---|
| Baseline Zhang ECDLP | $(10,6,1/2)$ | $\sqrt{12}=3.464$ | $\sqrt{12}=3.464$ | Array term $2.887$ nonbinding |
| Save **one** power of $Y$ in the local/frequency factor | $(10,5,1/2)$ | $\sqrt{10}=3.162$ | $\sqrt{10}=3.162$ | Just meets array term ($10/\alpha=3.162$); ~8.7% constant drop |
| Save **two** powers of $Y$ (e.g. kill $Y^2$ node factor, or reduce $Y^4\to Y^2$) | $(10,4,1/2)$ | $\sqrt{12}=3.464$ | $5/\sqrt3\approx2.887$ | Array term now binds; further $p$ reductions hit $Y^{10}$ |
| Same plus reduce array term $Y^{10}\to Y^8$ | $(8,4,1/2)$ | $\sqrt8=2.828$ | $2\sqrt2\approx2.828$ | Need also reduce $p_0$ to realize $2\sqrt{pr}$ |
| Halve interval exponent $n^{d/2}\to n^{d/4}$ | $(10,6,1/4)$ | $\sqrt{24}=4.899$ | $\sqrt6\approx2.449$ | Array term $2.041$ below; requires new interval evaluator |
| Both save two $Y$ powers and halve $n$ exponent | $(10,4,1/4)$ | $\sqrt{24}=4.899$ | $5/\sqrt6\approx2.041$ | Array binds |
| Sensitivity only: eliminate $N_G$ exponent ($r\to0$) | $(10,6,0)$ | push $\alpha\to\infty$ (e.g. $g=1$) | would leave $D_*Y^{O(1)}$-type scaling | Not achievable by Hexagon; Hexagon itself has $(\log B)^{2d}$ scale choices. Mentioned only to locate the barrier. |

**What would need to change mathematically.**
- To lower the leading constant below $\sqrt{12}$ must reduce $p\cdot r<3$ (and, once $p<5$, also reduce the $Y^{10}$ array term). Concretely this means either reduce the $Y^6$ product (remove a $Y^2$ from interpolation nodes or a $Y^2$ from the $Y^4$ table-period product, or one power from each in weaker form), or make each $d$-interval sum cheaper than $n^{(1/2+o(1))d}$.
- Hexagon supplies **neither** at ECDLP's current $r$: its p=4 advantage comes from an easier single-base box sum without ECDLP's $Y^2$ interpolation degree and with only one period factor, but its direct-enumeration evaluator gives $r=3/2$. Its continuous-center method shares enumeration centers but retains the product of per-axis logarithmic scale choices $(1+4J)^D$; it does not collapse $N_G$ to sub-$n^{d/2}$.
- Practical cost: leading-constant changes are measured in bits of $\log_2T$ (e.g. $\sqrt{12}$ vs $\sqrt{10}$ at $n=256$: $X_n=\sqrt{256\cdot8}=45.25$, so $3.464X_n\approx156.7$ bits vs $3.162X_n\approx143.1$ bits). They do not touch the hidden $D_*=2^{O(\sqrt n)}$ multipliers, exabyte-scale truncation/array sizes, or huge precision; actual practical wins would require removing the $D_*$/precision/space blow-up, not just shaving a leading constant.
- To eliminate $Y^2$ nodes alone, one could try carrying a degree-$K\sim Y^2$ truncated $t$-series directly through the Gaussian evaluator instead of evaluating at $N\sim Y^2$ scalar nodes, or an FFT over $t$. A direct jet costs at least a $K$ factor per ring operation and simply reappears as $Y^2$; replacing finite Fourier frequency tuples by lattice summation stymies on arbitrary rational table weights. These are structural open problems, not consequences of Hexagon's tricks.
- To eliminate $Y^4$ frequency tuples, one would need to avoid the product of finite-Fourier periods from the $h=2g$ cleared common-weight tables (or collapse their outer sum into a lattice/analytic sum with comparable cost). Hexagon has no redundant-digit Lemma 6.1 identity to replace.
- To reduce $n^{d/2}$ to $n^{rd}$ with $r<1/2$, one needs a way to handle the product of $d$ sharp interval indicators using fewer than $(\log L)^d$ analytic scale groups. Hexagon still chooses one of $O(\log B)$ integrals per axis; its cube-face integrator only evaluates the resulting continuous cells.

### 3.3 Sub-$m^6$ 6SUM/point-decomposition or practical $n^{1/3}$ component?

**No.** In the workspace's $m=6$ factor-base model ($B=n^{1/6}$, raw $m$-tuple space $B^6=n$, meet-in-the-middle/standard 6SUM barrier $B^3=n^{1/2}$), Hexagon gives no sub-$B^3$ single-target 6SUM or point-decomposition subroutine, let alone a practical $n^{1/3}$ component or an ECDLP claim. Reasons:
- Hexagon's analytic engine evaluates **dense structured boxes** of integer exponent vectors with a bilinear/quadratic phase. It has no representation of sparse factor-base lists or of the elliptic-curve point-decomposition relation as a boxed quadratic exponential sum. Its arithmetic reduction works only for multiplicative characters of $\mathbb F_q^\times$.
- Its per-call cost ($(\log B)^{2d}$ groups, $X^d$ enumeration, huge precision) is meaningful only when $d\sim\sqrt{n/\log n}$ grows with $\log q$; it is far slower than direct enumeration/MITM for small-dimensional 6SUM/list queries. Even if a character-sum reduction existed for a multiplicative list problem, the number of digit axes would grow with list description length, making the $2^{O(d)}$/box-dimension factors explode.
- Nothing in the paper's polynomial-space or face-moment tricks removes the combinatorial search for a 6-decomposition; the elliptic-net/sphere path in Zhang's ECDLP paper is itself a different weighted-sum approach, and substituting Hexagon's evaluator there would worsen its interval exponent and not remove its $Y^6$ local factor. Any $n^{1/3}$ claim would run into the existing 6SUM/3SUM-indexing barriers at linear/quadratic space; this note claims none.

---

## 4. Can the analytic evaluator be decoupled as a bounded-decomposition/factor-base query engine?

**Partially separable as a numerical box-sum oracle; not practically useful and not sufficient for ECDLP point decomposition.**

- **Separable mathematical core.** The interval smoothing, cell decomposition, partial Poisson/HKZ split, reference-ball enumeration, and cube-face moment integration are general analytic tools for sums of the form
  $$
  \sum_{z\in\mathbb Z^s} e^{-\pi G(z)}e(Q(z))\prod_{i=1}^d \mathbf 1_{[a_i,a_i+L_i)}(p_i(z))
  $$
  or for boxed quadratic exponential sums of the type produced after Fourier inversion. They are not intrinsically multiplicative-group facts. In principle one could isolate a deterministic numerical routine that computes a boxed quadratic-phase sum to prescribed absolute precision given rational data.
- **Tied arithmetic shell.** What makes Hexagon a DLP algorithm is the multiplicative-group character machinery: prefix count, Galois-ring Teichmüller lift and geometric filter, auxiliary-prime Fourier inversion over $\mathbb F_r^\times$, discrete logs of bases to a generator at $t_r$, and scalar evaluation + short multiplier CRT. Without those reductions there is no reason a bounded decomposition query becomes a single boxed quadratic phase sum. Moreover the evaluator requires high precision ($\poly(n)$ bits with huge constants) and dimension/scale costs that are prohibitive for fixed small query sizes.
- **Multiplicative factor-base queries.** For a bounded exponent-box query in $\mathbb F_q^\times$, e.g. counting $x$ in a box with $\prod_a g_a^{x_a}=h$, one can in principle repeat the geometric filter in the char-$q$ ring after Teichmüller-lifting all bases and target, then Fourier-invert at auxiliary primes. Expanding the exponents in digits gives a bilinear phase in the digit vectors of the $x_a$ and of the inner summation index $j$ (plus linear terms). Thus the evaluator could in theory compute exact counts of bounded multi-base decompositions. But the number of digit axes grows with the number of bases digit lengths; the smoothing/group product and the lattice dimension grow exponentially in that axis count, while precision still scales with $\log q$ and the number of bits of the count. It is not a practical factor-base query algorithm compared with direct enumeration/BSGS for meaningful list sizes, and it only counts multiplicative products—not additive/elliptic point sums.
- **Elliptic-curve point decomposition/6SUM.** There is no known multiplicative-character orthogonality over $\mathbb F_r^\times$ that turns the condition $P_1+\cdots+P_m=Q$ with points drawn from sparse lists into a dense box quadratic exponential sum with small dimension. Zhang's ECDLP paper itself uses elliptic nets, a common nodal degeneration, theta series, and rational redundant digits; Hexagon's evaluator cannot replace that deformation or supply list-membership structure. Hence it cannot be decoupled as a practical bounded point-decomposition/6SUM oracle.

**Verdict:** usable only as a theoretical subroutine for already-reduced boxed quadratic exponential sums; not a standalone fast factor-base/point-decomposition evaluator, and no practical speedup to $n^{1/3}$ search.

---

## 5. Suspicious/unproven points and audit questions

### 5.1 Provenance, formalization, and versioning
1. **No human review/understanding; primarily AI-generated.** Any reliance on the $2\sqrt6$ theorem should await independent human checking of the central analytic lemmas and constants, despite the Lean correctness work.
2. **Lean vs paper scope.** Lean proves correctness and a *weighted operation bound* $2\sqrt6+\varepsilon$ under a formal schedule (one-bit prime credit; a formal cube with an unused coarse-axis variable; rational/deferred-moment transform). The general field wrapper is noncomputable Mathlib; only rational/prime-field solvers are executable there. Bit-time and peak-space bounds, including the explicit remainder and storage claims, are hand proofs. Check that the weighted work really dominates all LLL/enumeration/aux-prime/CRT/bit-encoding costs in the paper's TM model.
3. **Version mismatch to track.** Hexagon record v2 says Dec 13/28 pp., while the archived LaTeX is headed v2.4 (16 Dec) and cites code branch `dlog-v2.4`; confirm which PDF/Lean commit corresponds to the theorem being relied on.

### 5.2 Mathematical audit checklist (highest leverage first)
- **Window smoothing/error constants** (`windows.tex` eqs. (28)–(42)): verify $E_{s_J}$ approximation error, the convolution/intergral identity for $E_s-E_{2s}$ with endpoint signs, and the total $\ell^1$/box error $<2^{-26b}$.
- **Cell truncation and rectangle count** (`windows.tex` Lemmas/counting, eqs. (84)–(135)): check omitted-rectangle bound $2^{-100\lambda}$, positive-definiteness/mass estimates, the $2^{15D}$ rectangle bound, and that all centers in a group stay within the displacement budget used for uniform truncation.
- **Partial Poisson formula for general split $k$** (`lattice.tex` eq. (45)–(49)): independently derive the phase $\langle\xi,P^\perp t\rangle+\langle w,Pt\rangle$, coset representative invariance, and both extreme splits $k=0,D$. Check the HKZ split lemma's product-segment property and the uniform node/tail bounds `(2θ)^D` and e^{-πR_*^2/2}(2√D)^D, including shifts and empty intervals.
- **Amplification/covolume and reference ball.** Check $\|F_0\|,\|F_0^{-1}\|\le C_*$, $1/\operatorname{vol}L\le C_*^D\le2^{4\lambda}$, $\det S_y\le2^{2\lambda}$, and that $R_*=64\sqrt\lambda$ gives both the stated node bound $\le2^{4\lambda}$ and tail $<2^{-100\lambda}$ under all parameter regimes ($n\ge32$, $\mu,\lambda$ inequalities, coarse/fine choices).
- **Quadratic integration and face moments** (`integration.tex` eqs. (87)–(109), (131)–(168)): rederive both face recurrences (especially factors $l+2j$, $2A$, $b\in\operatorname{im}A$ solvability, and the raising-index case $b\notin\operatorname{im}A$ with $Av=0,b^{\mathsf T}v=1$); check singular-$A$ pivoting, index upper bound $N+s'-l$, divide-and-conquer path identity/error, and the scaled modular exact-integral denominator $D_0$ bound.
- **Taylor/deferred scalar precision and rounding.** Audit the choice $N=2^{20}\lambda$ vs adaptive rule, Taylor remainders, $|C|$ and $|q_0|$ bounds, leaf-count $\le2^{8\lambda}$, propagation of $2^{-128\lambda}$ point roundings, and binary-splitting reconstruction of the unscaled moments at dyadic $\pi'$ (including cancellation bound $G$ and centered residue recovery).
- **Fourier inversion over $\mathbb F_r^\times$** (`fourier.tex`): check no factoring of $r-1$ is hidden in finding a generator ($O(r^2)$ trial multiplication claimed), log tables of all bases, error tolerance $(2^{-20b}$ in $F_t,S_t$ gives exact box integer after rounding), boxes summed mod $r$, and conjugate/phase handling.
- **Reconstruction and short multipliers** (`reconstruction.tex`, `search.tex`): verify shift supply averaging and the claimed explicit constants in Lemma `supply` for all $n\ge32$; the one-bit-credit formal variant; local LLL determinant/norm bound and nonzero-mod-$p$ argument; norm growth under $A=\prod U_W$; both congruences for $c=[Y^j]L$; explicit CRT truncation error (at most $1/8$) vs $|c|/P<1/8$; least/negative representative recovery and nonmembership case; handling prime field $m=1$ and repeated roots.
- **Parameter/bit-time accounting** (`cost.tex`): check $R_0^3$ scan bound, $d^2$ boxes, $O(n)$ prefix queries, rescans, boxes for $i<U$ and $j<M$ including $g=h=1$, and the passage from weighted machine to sequential single-tape time/space ($n^{O(1)}$ peak bits).
- **Small-characteristic / extension cases.** Check Teichmüller lift well-definedness for arbitrary lifts, $V^q$ computation cost in $R$, units with nonzero residue, and that `p` never divides any auxiliary prime/product or root-evaluation denominators used in scalar reconstruction.

### 5.3 Practical bottlenecks / suspicious practical claims
- **Enormous precision and dimension constants.** $\mu=128(b+1)$, $\lambda=b+D\lceil\log_2\mu\rceil$, $2^{O(D)}$ factors, $N\sim\lambda$ Taylor degree, $2^{15D}$ cell counts, and rational LLL/HKZ bit lengths are asymptotic; the one tested shifted cell already needs ~9k bits and GB-scale memory.
- **Polynomial space is not practical speed.** Streaming rescans cost $R_0^3$, and short-axis $q\le23$ runs take seconds vs microseconds for BSGS. No evidence of a crossover; explicit paper text says the time bound does not predict one.
- **Moving-center evidence gap.** Complete sums with one moving axis and 32 four-dimensional cells with two moving axes do not exercise a full two-long-axis / high-dimensional solver; the $n=64,d=6$ estimate has $3.24\cdot10^{65}$ retained rectangles per frequency. Treat numerical validation as evidence for formulas on tiny cells, not for the full algorithm.
- **Deterministic worst-case preprocessing.** Shift search, prime/root scan, LLL and enumeration are deterministic and polynomial-space but with very high degree/constants; any claimed improvement should state whether it preserves worst-case determinism or reintroduces heuristic choices.

---

## 6. Concrete follow-up ideas/experiments (with stopping rules)

No ECDLP or $O(n^{1/3})$ claim is associated with any of these; they are cheap audits/sensitivity tests.

1. **Independent verification of the central analytic identities (small symbolic/numeric toys).**
   - Test partial Poisson eq. (45)–(49) for random positive-definite rational $S_x,S_y,A$, shifts/frequencies, $D=2,4$, several splits $k=0,\dots,D$, against direct theta sums at modest precision (Arb/python-flint or exact rational Gaussian certificates).
   - Test face moment recurrences (eq. (face1)/(face2), including singular $A$ and $b\notin\operatorname{im}A$) on random quadratic $p_F$ in dimensions $l\le4$, comparing to direct symbolic/exact integration; test deferred binary-split Taylor evaluation at a few rational points.
   - Cost: ~1–2 days of small scripts, no large resources. **Stop** on any phase/tail/recurrence discrepancy beyond stated error bound; report exact counterexample/constant failure. **Pass** records independent confirmation of the formulas audited here, not the full theorem.

2. **Cost-model sensitivity ledger and parameter sweep.**
   - Encode $C(\alpha)=\max\{u/\alpha,v/\alpha+w\alpha\}$ and the Hexagon/ECDLP parameter rules; produce a small table/plot over $n\in\{128,192,256,384,521\}$ showing leading exponents vs hidden $D_*$, and document the threshold effects ($v=5$ array tie; $v<5$ array binding; $u$ reduction needed below $v=4$). Include the exact $X_n$ values.
   - Cost: hours. **Stop** once the algebra matches the paper's $10/\alpha$ and $6/\alpha+\alpha/2$ rules and the threshold table in Sec. 3.2; do not present it as an algorithm.

3. **Toy decoupled multiplicative bounded-decomposition query (expected negative for practicality).**
   - In a toy finite field $\mathbb F_q$ (or small prime $p$) with 2–3 bases and small digit boxes, implement direct enumeration of $\prod_a g_a^{x_a}=h$ vs a Hexagon-style smoothed Fourier/lattice evaluation for the smallest nontrivial dimension where the analytic path is defined. Measure precision, group count, and wall-clock as box size/dimension grows by 1.
   - **Stop immediately** if the analytic path requires prescribed precision exceeding a few hundred bits or if scale-group/product counts exceed direct enumeration by more than $10^3\times$ at every feasible toy point; record the negative decoupling result. Do not extrapolate an ECDLP 6SUM routine.

4. **Evaluate whether center-sharing/lattice-preprocessing caching could help Zhang's evaluator (engineering only).**
   - Instrument a small implementation of Theorem A.1 / Lemma 9.2 or read Zhang's public code to profile the fraction of calls spent in LLL/Voronoi/doubling preprocessing vs per-target evaluation as $\epsilon_j,t_j$ nodes repeat the same quadratic matrix. If >30–50% and the quadratic data are reused across nearby nodes, prototype caching a basis/list within one group and measure.
   - Cost: 2–4 days. **Stop** if quadratic matrices change at every node/path or savings are a fixed polynomial/$D_*$ factor; this cannot change the leading constant $\sqrt{12}$.

5. **Test direct power-series/jet evaluation as a potential elimination of the $Y^2$ node factor (theoretical + toy).**
   - On a tiny low-dimensional interval-sum toy with a deformation parameter $t$, compare evaluating at $N$ scalar nodes + Lagrange interpolation against carrying a truncated series mod $t^K$ directly through the quadratic/Gaussian summation. Count ring operations and precision bits as $K$ grows.
   - **Stop** if direct jets/FFT cost $\Theta(K)$ per inner operation (expected, matching $N$ evaluations) or if denominators/p-adic lifting require the same interpolation; write a no-go note for the $Y^2$ factor. Only if a sub-$K$ evaluation of the full frequency/table sum appears should it be escalated as a candidate leading-constant lead.

6. **Formal/scope audit of Hexagon artifacts.**
   - Check out branch `dlog-v2.4`, inspect theorem statements/definitions referenced in Sec. 9.1 (especially `solve_correct`, `main`, `MomentTransform.main`, weighted-work charge), and verify the claimed axiom list/build targets without modifying workspace files. Compare PDF/source hash/version.
   - Cost: hours–1 day depending build. **Stop** once the exact formalized statement vs hand-proved bit/space bounds and AI/version caveats are documented; do not rerun full long benchmarks unless needed to resolve a specific discrepancy.

**Bottom line:** Hexagon's genuinely interesting transfers are polynomial-space streaming and the analytic center-sharing/face-moment toolkit, but for Zhang's ECDLP they hit hidden $D_*$/polynomial factors or space/time tradeoffs, not the binding $Y^6n^{d/2}$ exponent. Its lower $Y$-exponent is purchased by a worse interval cost ($2\sqrt6$ vs $\sqrt{12}$); its multiplicative-character shell does not transfer to elliptic nets; and it provides no sub-$B^3$ 6SUM/point-decomposition subroutine or practical $n^{1/3}$ component.
