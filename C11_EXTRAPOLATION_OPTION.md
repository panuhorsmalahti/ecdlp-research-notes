# C11_EXTRAPOLATION_OPTION.md

**Deliverables.** `C11_EXTRAPOLATION_OPTION.md` (this note),
`c11_extrapolation_toy.py`, and `c11_extrapolation_output.txt`. No existing
workspace file was modified. The deterministic script uses Python 3.13 and
`mpmath` 1.3.0 (all arithmetic/interval portions use exact `fractions.Fraction`
and high-precision `mpmath`; no random input) and runs in **1.79 s** on this
machine. All arithmetic claims below are either exact rational identities or
explicit Cauchy/conformal bounds; empirical errors are labelled as experiments.
No `O(n^(1/3))`, practical-ECDLP, or leading-exponent claim is made.

---

## 0. Verdict

| Scenario (paper target $K=10\Lambda_0$) | Method | Nodes $N$ | Per-node precision $P$ (bits) | Weight bound $\log_2\sum|\omega_j|$ | Rigorous error $\log_2$ (with $B=2^{b+5d}$) |
|---|---:|---:|---:|---:|---:|
| $\Lambda_0=64,\ b+5d=20$ | paper §9 exact | 65,537 | 1,048,576 | 655,360 | $-1429.6$ |
| | optimized adaptive conformal circle | **104** | **702** | **61.8** | $-644.8$ |
| $\Lambda_0=256,\ b+5d=100$ | paper §9 exact | 262,145 | 4,194,304 | 2,621,440 | $-5713.5$ |
| | optimized adaptive conformal circle | **318** | **2,748** | **187.0** | $-2574.2$ |
| $\Lambda_0=1024,\ b+5d=500$ | paper §9 exact | 1,048,577 | 16,777,216 | 10,485,760 | $-22768.9$ |
| | optimized adaptive conformal circle | **1032** | **10,845** | **604.7** | $-10246.9$ |

* **Material reduction confirmed.** Against the exact paper parameters the
  adaptive construction reduces node count by **630–1016×** and per-node
  precision by **1494–1547×** at the three ledger points. Against a
  slack-normalised Zhang baseline (minimal $l_0$ for the same rigorous error
  target) the reductions are still **288–469× in nodes** and **404–423× in
  precision bits**. Inner Gaussian-sum parameters improve by comparable or
  larger factors: at $\Lambda_0=1024,d=4$, $R$ falls from $1.68\times10^7$
  to $1.14\times10^4$, $J=8R^2$ from $2.25\times10^{15}$ to $1.05\times10^9$,
  and $l_1$ from $1.34\times10^8$ to $9.19\times10^4$.
* **What was changed.** (i) Move the evaluation nodes from near $2$ to a small
  positive complex circle around $0$ where the inner evaluator remains valid
  for every $\varepsilon$ with $\operatorname{Re}\varepsilon\ge\sigma>0$;
  (ii) interpolate after the conformal change $w=z/(z+2a)$ ($a=1/8$), which
  maps the analytic half-plane to the unit disk and sends the target $0$ to
  $0$; (iii) choose $N$ even roots of a circle inside the safe horodisk with
  optimal relative radius $\theta=2$, then replace them by certified dyadic
  rational nodes; (iv) make the safe threshold $\sigma$ scale as
  $\Theta(1/\Lambda_0)$, so the per-node error rate grows like
  $\kappa=\log_2\Lambda_0+O(1)$ and $N=\Theta(K/\log K)$ while
  $P=K+o(K)$.
* **Boundary probe.** Inner functions with poles approaching the supplied
  boundary $\operatorname{Re}z=-1/8$ stay stable (errors $\sim10^{-17}$ to
  $10^{-37}$ at $N=8,12,16$); no failure near the half-plane boundary occurs.
* **Caveat.** All gains are reductions of hidden polynomial factors
  (precision, node counts, denominators, inner table lengths). They do not
  change the leading $2^{O(s+d\log\log(n+4))}$ or $n^{O(1)}$ statements of
  Theorem 9.1.

---

## 1. Exact source extraction and formula checks

From `windows.tex` (lines 76–112, 169–171) and `arithmetic.tex`:

1. **Object and target.** For one scale group and fixed endpoint choice,
   \[
   H(\varepsilon)=\sum_{z\in\mathbb Z^s}e^{-\pi G(z)}\ee(Q(z))
   \prod_{i=1}^{d}e^{-\pi\varepsilon x_i(z)^2}f_i(x_i(z)),
   \qquad f_i(x)=F(x)-F(y),
   \]
   with $y=x-1$ or $x/2$, $F(x)=\Phi(x)-1/2$, and
   $|f_i(x)|\le 2^5 e^{-\pi x^2/4}$. The needed value is $H(0)$.
2. **Supplied analytic domain and growth bound.** $H$ is analytic for
   $\operatorname{Re}\varepsilon>-1/8$ and
   $|H(\varepsilon)|\le 2^{b+5d}$ there by uniform absolute convergence.
   Indeed,
   $|e^{-\pi\varepsilon x^2}f_i(x)|\le 2^5e^{-\pi(\operatorname{Re}\varepsilon+1/4)x^2}$,
   and $\sum_z e^{-\pi G(z)}\le2^b$. (This displayed bound actually proves
   analyticity on the larger half-plane $\operatorname{Re}\varepsilon>-1/4$;
   the supplied $-1/8$ is conservative and is the boundary used for all
   worst-case probes below.)
3. **Current nodes, contour, target.** With
   $\Lambda_0=M+b+5d+\lceil\log_2N_G\rceil+32$,
   \[
   l_0=1024\Lambda_0,\qquad
   \varepsilon_j=2+\frac{j}{64l_0}\quad(0\le j\le l_0),\qquad N=l_0+1,
   \]
   target $0$, and Cauchy circle centred at $2$ of radius
   $R_c=2+1/16=33/16$, whose leftmost real point is $-1/16>-1/8$.
4. **Error and weight theorem.** Since the largest $|\varepsilon_j|=129/64$
   and every contour point is at distance at least
   $R_c-1/64=131/64$ from every node,
   \[
   |H(0)-\sum_{j=0}^{l_0}\omega_jH(\varepsilon_j)|
   \le 33\cdot 2^{b+5d}\left(\frac{129}{131}\right)^{l_0+1}
   <2^{-10\Lambda_0}.
   \]
   The prefactor $33$ is exactly $R_c/\min_{|z-2|=R_c}|z|=(33/16)/(1/16)$.
   Exact weights
   $\omega_j=\prod_{k\ne j}(-\varepsilon_k)/(\varepsilon_j-\varepsilon_k)$
   satisfy
   \[
   \sum_j|\omega_j|
   \le\frac{(129l_0)^{l_0}}{l_0!}\sum_{j=0}^{l_0}\frac1{j!(l_0-j)!}
   =\frac{(258l_0)^{l_0}}{l_0!}
   < (258e)^{l_0}<2^{10l_0},
   \]
   since $\log_2(258e)=9.4539<10$ (provably $e<2.72\Rightarrow258e<701.8<1024$).
5. **Guard precision.** Requesting accuracy $2^{-P}$ at each node with
   $P=16l_0$ gives propagation error at most
   $2^{10l_0}2^{-16l_0}=2^{-6l_0}$. This $P=16\,384\,\Lambda_0$ then enters
   `windows.tex` lines 116 and 142 as
   \[
   R=P+b+20d+32,\quad D=8R,\quad J=8R^2,\quad
   B_2=2^b(8J)^d,\quad l_1=8(P+\lceil\log_2B_2\rceil+32),
   \]
   $A_1=64J+4l_1$, and $P_j=A_1+j$. Thus the extrapolation precision is not
   an outer detail: it is the **dominant precision parameter** feeding every
   inner table length, frequency range and short-box period. (`arithmetic.tex`
   §2, eq. (filter), lines 50–83, confirms all inner precisions are polynomial
   in the requested $P_0$ and data bit lengths; no new asymptotic mechanism is
   needed.)

All identities above were checked exactly in `c11_extrapolation_toy.py`
(§[1] of the output): $129/64$, $131/64$, $129/131$, prefactor $33$, the
inequality for $\Lambda_0=32,\dots,4096$, and $\log_2(258e)<10$.

---

## 2. Rigorous optimized construction (proof level)

### 2.1 Safe-region extension of the inner evaluator

**Lemma 1 (positive-Re complex nodes).** Fix a rational $\sigma>0$. All
bounds of `windows.tex` §9.3–9.4 used to evaluate $H(\varepsilon)$ to absolute
error $2^{-P}$ hold uniformly for every complex rational $\varepsilon$ with
$\operatorname{Re}\varepsilon\ge\sigma$ and bounded rational data, provided
\[
R\ge R_0(\sigma):=\min\{R\ge8:\ \pi\sigma R^2/\ln 2>2R+\log_2 3+2\},
\tag{1}
\]
with $R$ in place of $P+b+20d+32$ (i.e. set
$R=\max(P+b+20d+32,R_0(\sigma))$).

*Proof sketch.* In `windows.tex` line 124, for real $x$,
$|e^{-\pi\varepsilon x^2}|=e^{-\pi(\operatorname{Re}\varepsilon)x^2}$.
On $|x|\le R$ the Poisson/truncation error is independent of $\varepsilon$
and is dominated by $e^{-\pi R^2}\ll2^{-2R}$. Outside $|x|>R$, both
$|F(x)-F(y)|\le1$ and the damped approximant $|\mathcal F(x,y)|\le2$ give
$|e^{-\pi\varepsilon x^2}(\mathcal F-f)|\le3e^{-\pi\sigma R^2}<2^{-2R}$ by
(1). In the product replacement, every other factor is bounded by
$2^5e^{-\pi\sigma x_j^2}\le2^5$ in modulus, so summing over $z$ uses only
$\sum_z e^{-\pi G(z)}\le2^b$. For complex $\varepsilon$, write
$\varepsilon=\varepsilon_R+i\varepsilon_I$; the exponent in (2.34) has real
quadratic part $G+\varepsilon_R\sum x_i^2\succeq G$ (since
$\varepsilon_R\ge\sigma>0$ and $x_i$ are real on the lattice). Hence the mass
bound is still $\le2^b$, the inverse-matrix bound is no worse than that of
$G$, and $e^{-2\pi i\varepsilon_I\sum x_i^2/2}=e(Q')$ is just a rational
quadratic phase if $\varepsilon_I$ is rational. The $t$-interpolation algebra
(2.33) is independent of $\varepsilon$. Only the bit lengths of the rational
quadratic data grow (logarithmically in denominators), which is charged
polynomially in `arithmetic.tex`.

For $\sigma=1/1024$, $R_0(\sigma)\le455$ bits; for $\sigma=1/4096$ it is
$\le1807$. The adaptive choice below always guarantees $R_0(\sigma)\le
0.89(K+b+20d+32)\le R$, so **no inner constant is inflated at the chosen
points**.

### 2.2 Conformal map, circle nodes, explicit error and weight bounds

Set $a=1/8$ and
\[
w=\frac{z}{z+2a}=\frac{z}{z+1/4},\qquad
z=\frac{2aw}{1-w}=\frac{w}{4(1-w)}.
\tag{2}
\]
This Möbius map sends the analytic half-plane $\{\operatorname{Re}z>-a\}$ to
the unit disk $|w|<1$ and sends the target $z=0$ to $w=0$. Put
$g(w)=H(z(w))$; then $g$ is analytic on $|w|<1$ and $|g(w)|\le B:=2^{b+5d}$.

For a rational safety threshold $\sigma>0$ define
\[
w_1=\frac{\sigma}{\sigma+2a},\qquad
\rho=\theta w_1,\qquad d=(1+\theta)w_1,
\tag{3}
\]
with rational $\theta>0$ satisfying $(1+2\theta)w_1<1$. Consider first the
ideal $N$-point roots of unity ($N$ even) on the circle
\[
w_j^*=d+\rho e^{2\pi ij/N},\qquad
\Omega(w):=\prod_{j=0}^{N-1}(w-w_j)=(w-d)^N-\rho^N.
\tag{4}
\]
The circle is internally tangent to the image horodisk of
$\{\operatorname{Re}z\ge\sigma\}$ at $w_1=w(\sigma)$.

**Theorem 2 (conformal circle bound).** For even $N$ and ideal nodes (4),
with polynomial interpolation $P_{N-1}(w)$ of $g$ at the $w_j^*$ and
$L_j(0)$ its Lagrange weights at $0$,
\[
\left|g(0)-\sum_{j=0}^{N-1}L_j(0)g(w_j^*)\right|
\le B\left(\frac{d}{1-d-\rho}\right)^N
=B\,q^N,
\tag{5}
\]
\[
q:=\frac{(1+\theta)w_1}{1-(1+2\theta)w_1},
\qquad
\sum_{j=0}^{N-1}|L_j(0)|
\le(1+\theta)\left(\frac{1+\theta}{\theta}\right)^{N-1}.
\tag{6}
\]

*Proof.* Use the Cauchy remainder formula on $|w|=1$ (limit from circles
$|w|=R<1$, $R>d+\rho$):
\[
g(0)-P_{N-1}(0)
=\frac1{2\pi i}\oint_{|w|=1}g(w)\frac{\Omega(0)}{\Omega(w)}\frac{dw}{w}.
\tag{7}
\]
For $|w|=1$, triangle inequality gives
$|w-w_j^*|\ge|w-d|-|w_j^*-d|\ge1-d-\rho$, so
$|\Omega(w)|\ge(1-d-\rho)^N$. For even $N$,
$|\Omega(0)|=|\prod_j(-w_j^*)|=d^N-\rho^N\le d^N$. Taking absolute values in
(7) gives (5). For the weights,
$L_j(0)=\Omega(0)/((-w_j^*)\Omega'(w_j^*))$ with
$|\Omega'(w_j^*)|=N\rho^{N-1}$ and $|w_j^*|\ge d-\rho=w_1$; hence
$\sum_j|L_j(0)|\le|\Omega(0)|/(w_1\rho^{N-1})\le d^N/(w_1\rho^{N-1})$,
which is (6). $\square$

**Rational certified nodes (Theorem 2 remains valid).** Replace the circle
radius by $\rho_N=\rho(1-1/(100N))$ (still tangent-orbit inside the safe
horodisk, now with Euclidean clearance $O(\rho/N)$ from its boundary), choose
dyadic rationals $\tilde w_j$ within
$\eta\le\min\{\rho_N/(1000N),\ w_1/(1000N),\ \rho/(10000N^2)\}$ of
$d+\rho_N e^{2\pi ij/N}$ in each coordinate (rounding to a dyadic grid with
$q_w=O(\log N+\log(1/\rho))$ fractional bits), and set
$\tilde z_j=2a\tilde w_j/(1-\tilde w_j)$ (exact rational). Then:
* every node lies inside the image of $\operatorname{Re}z\ge\sigma$ (so
  Lemma 1 applies) and inside the disk $|w-d|\le\rho$;
* the product changes by at most $e^{0.001}$ relative to the radius-$\rho_N$
  roots because $\sum_j\eta/|w_j^*|\le N\eta/w_1\le10^{-3}$;
* every derivative $\prod_{k\ne j}|\tilde w_j-\tilde w_k|$ changes by at most
  a factor $e^{0.01}$ (ideal chord distances sum reciprocals as
  $O(N\log N/\rho)$, and $\eta=O(\rho/N^2)$);
* therefore (5)–(6) hold with the right sides multiplied by explicit
  constants $\le e^{0.02}$ (and $\rho_N$ in place of $\rho$, costing
  $e^{0.011}$ in the weight base), i.e. **rigorously**
  \[
  \text{error}\le B\,e^{0.02}q^N,\qquad
  \sum_j|\tilde L_j(0)|\le e^{0.03}(1+\theta)\left(\frac{1+\theta}{\theta}\right)^{N-1}.
  \tag{8}
  \]
The script also computes the **exact rational** $\tilde L_j(0)$ and verifies
$\sum\tilde L_j(0)=1$ exactly, plus a direct exact-product triangle bound
$\prod|\tilde w_j|/(1-\max_j|\tilde w_j|)^N$ at $N=8,12,16$; at the preset
$\sigma=1/1024,\theta=2$ this gives $2^{-51.20}$ at $N=8$ versus ideal
$84^{-8}=2^{-51.14}$ (see §4).

**What controls node count and precision.** From (5)–(6):
\[
\kappa:=-\log_2 q,\qquad \lambda:=\log_2\frac{1+\theta}{\theta}.
\tag{9}
\]
To make $B q^N\le2^{-K}$ (with $K=10\Lambda_0$ and $B=2^{b+5d}$) one needs
$N\ge(K+b+5d)/\kappa$ (rounded up to an even integer). The propagated weight
error is bounded by $(\sum|\omega_j|)2^{-P}$, so choosing
\[
P=K+\left\lceil(N-1)\lambda+\log_2(1+\theta)\right\rceil
\tag{10}
\]
makes propagation error $\le2^{-K}$ as well. The amplification parameter is
$\lambda$, and the convergence parameter is $\kappa$; the circle geometry
gives the favourable scaling $\lambda\to\log_2 1=0$ as $\theta\to\infty$,
while $\sigma$ controls $\kappa$ through $w_1\approx\sigma/(2a)$.

**Adaptive choice of $\sigma$.** Since $P\ge K$, we have
$R\ge R_{\rm low}:=K+b+20d+32$. Choose
\[
s=\left\lfloor\log_2(2R_{\rm low})\right\rfloor,\qquad
\sigma=2^{-s}.
\tag{11}
\]
Then $0.441/\sigma=0.441\cdot2^s\le0.882R_{\rm low}<R$, so the threshold
condition (1) is automatic without increasing $R$. With $\theta=2$ one gets
$w_1=1/(1+2^{s-2})$, $q=3w_1/(1-5w_1)=\Theta(1/R_{\rm low})=\Theta(1/\Lambda_0)$,
hence
\[
\kappa=\log_2\Lambda_0+O(1),\qquad
N=\Theta\!\left(\frac{K}{\log K}\right),\qquad
P=K+O\!\left(\frac{K}{\log K}\right).
\tag{12}
\]
In particular $P/K\to1$ and the node factor gains an asymptotic
$\log K$ factor over any fixed-$\sigma$ circle construction. The denominator
size of $\sigma,Q(w)$ and rational nodes is $O(\log\Lambda_0)$ bits (still
polynomial in $n$); the safe Lemma 1 sees only $\sigma$ in the additive
threshold (1), never an exponential factor.

### 2.3 Real safe-interval Chebyshev comparisons

For completeness we also derived rigorous bounds for two real-node families.

* **Direct Chebyshev in $z$** on $[\sigma,z_R]$ (center $c$, half-width $h$):
  nodes are roots of $T_N((z-c)/h)$; let
  $\rho_z=c/h+\sqrt{(c/h)^2-1}$ and let $\rho_0$ solve
  $h(\rho_0+\rho_0^{-1})/2=c+a$ (largest ellipse inside
  $\operatorname{Re}z>-a$). On the ellipse,
  \[
  |H(0)-P(0)|\le
  B\,\frac{h\rho_0(1+\rho_0^{-2})}{2a}
  \frac{\rho_z^N+\rho_z^{-N}}{\rho_0^N-\rho_0^{-N}},
  \qquad
  \sum_j|L_j(0)|\le\frac h2(\rho_z^N+\rho_z^{-N}).
  \tag{13}
  \]
* **Conformal Chebyshev in $w$** on the image real interval
  $[w_1,w_R]$ (center $m$, half-width $h_w$): replace $a$ by $1-2m$ in the
  denominator and use the largest ellipse inside $|w|<1$ with semi-major
  axis $1-m$:
  \[
  |g(0)-P(0)|\le
  B\,\frac{h_w\rho_0(1+\rho_0^{-2})}{2(1-2m)}
  \frac{\rho_z^N+\rho_z^{-N}}{\rho_0^N-\rho_0^{-N}},
  \qquad
  \sum_j|L_j(0)|\le\frac{h_w}{2}(\rho_z^N+\rho_z^{-N}),
  \tag{14}
  \]
  with $\rho_z=m/h_w+\sqrt{(m/h_w)^2-1}$ and
  $h_w(\rho_0+\rho_0^{-1})/2=1-m$. (The prefactor follows from
  $|\!dz\!|$ and $\min|w|=A_{\max}-m$ on the ellipse; the weight bound uses
  the minimal nodal derivative $|T_N'|\ge N$ and
  $|\Omega(0)|=(h_w^N/2^N)(\rho_z^N+\rho_z^{-N})$.)

Choosing $w_R=5w_1$ in the tables below, conformal Chebyshev has the same
order of error base as the circle but weight base larger by a factor
$\approx2$ at equal center/radius (a real interval clusters near its endpoints
with $1/N^2$ spacing), so it needs roughly $1$ extra precision bit per node;
direct Chebyshev in $z$ also has a worse error base because the half-plane
map gives a factor-of-two conformal improvement. Both are still vastly better
than Zhang's baseline, and both have rationalized versions with $O(\log N)$
dyadic bits. Numerical comparisons are in §3.

### 2.4 What is proved vs what is measured

* **Proved (uniform):** Theorem 2 / (8), Lemma 1, and the resulting bounds
  (5)–(6), (10)–(14) hold for **every** function analytic in
  $\operatorname{Re}z>-a$ bounded by $B$ there, including functions with
  singularities arbitrarily close to the boundary line.
* **Measured only:** the empirical interpolation errors of §4 on specific
  Gaussian sums and inner test functions. They illustrate sharpness and
  cancellation behaviour but are **not** used to replace any uniform bound; at
  small $N$ some empirical errors are many orders of magnitude below the
  rigorous bound (especially for Zhang's baseline, where the bound is loose
  by ~10 orders of magnitude). Conversely direct Chebyshev can look better
  empirically on these Gaussian examples while having a worse rigorous
  uniform bound than the conformal circle.

---

## 3. Rigorous comparison tables at full parameter scales

All numbers below are exact formula evaluations from the script (§[4]–[5],
[8] of the output). The three scenarios use the paper's
$\Lambda_0=M+b+5d+\lceil\log_2N_G\rceil+32$ with representative
$(d,b+5d)$; the target is $K=10\Lambda_0$.

| $\Lambda_0,b+5d,d$ | Method | $N$ | $P$ | $\log_2 W_{\rm bound}$ | $P/P_{\rm paper}$ | $N/N_{\rm paper}$ | $\log_2(\text{uniform error})$ |
|---|---|---:|---:|---:|---:|---:|---:|
| $64,20,1$ | Zhang paper exact | 65,537 | 1,048,576 | 655,360 | 1 | 1 | $-1429.6$ |
| | Zhang minimal $N$ | 29,963 | 283,908 | 283,268 | 0.271 | 0.457 | $-641$ |
| | Cheb real $z$ | 118 | 793 | 152.4 | 0.00076 | 0.00180 | $-644.3$ |
| | Conformal Cheb $w$ | 100 | 771 | 130.8 | 0.00074 | 0.00153 | $-640.0$ |
| | Conformal circle fixed $(\sigma=2^{-10})$ | 104 | 702 | 61.8 | 0.00067 | 0.00159 | $-644.8$ |
| | **Conformal circle adaptive** | **104** | **702** | **61.8** | **0.00067** | **0.00159** | **$-644.8$** |
| $256,100,2$ | Zhang paper exact | 262,145 | 4,194,304 | 2,621,440 | 1 | 1 | $-5713.5$ |
| | Zhang minimal $N$ | 120,071 | 1,137,702 | 1,135,142 | 0.271 | 0.458 | $-2561$ |
| | Cheb real $z$ | 473 | 3,201 | 640.8 | 0.00076 | 0.00180 | $-2562.8$ |
| | Conformal Cheb $w$ | 404 | 3,113 | 552.9 | 0.00074 | 0.00154 | $-2566.5$ |
| | Conformal circle fixed $(\sigma=2^{-10})$ | 418 | 2,806 | 245.5 | 0.00067 | 0.00159 | $-2572.0$ |
| | **Conformal circle adaptive $(\sigma=2^{-12})$** | **318** | **2,748** | **187.0** | **0.00066** | **0.00121** | **$-2574.2$** |
| $1024,500,4$ | Zhang paper exact | 1,048,577 | 16,777,216 | 10,485,760 | 1 | 1 | $-22768.9$ |
| | Zhang minimal $N$ | 484,104 | 4,586,922 | 4,576,682 | 0.273 | 0.462 | $-10241$ |
| | Cheb real $z$ | 1,908 | 12,856 | 2,615.2 | 0.00077 | 0.00182 | $-10241.2$ |
| | Conformal Cheb $w$ | 1,628 | 12,493 | 2,252.4 | 0.00074 | 0.00155 | $-10245.1$ |
| | Conformal circle fixed $(\sigma=2^{-10})$ | 1,682 | 11,225 | 984.9 | 0.00067 | 0.00160 | $-10251.9$ |
| | **Conformal circle adaptive $(\sigma=2^{-14})$** | **1,032** | **10,845** | **604.7** | **0.00065** | **0.00098** | **$-10246.9$** |

Here "Zhang minimal $N$" is the slack-normalised baseline: minimal $l_0$
satisfying $33\cdot2^{b+5d}(129/131)^{l_0+1}\le2^{-K}$, with its associated
weight precision $P=K+\lceil\log_2 W\rceil$ (using
$W\le(258e)^{l_0}$), still retaining the baseline's slow
$\kappa=0.02220$ bits/node and enormous $10$ bits/node weight growth.

**Fixed preset exact constants.** For $\sigma=1/1024,\theta=2$:
$w_1=1/257,\ d=3/257,\ \rho=2/257$,
\[
q=\frac{3/257}{1-5/257}=\frac1{84},\quad
\kappa=6.3923\ \text{bits/node},\quad
\lambda=\log_2(3/2)=0.58496\ \text{bits/node}.
\]
For the adaptive scenario $256$: $\sigma=1/4096$, $w_1=1/1025$,
$q=1/340$, $\kappa=8.4094$; for scenario $1024$: $\sigma=1/16384$,
$w_1=1/4097$, $q=1/1364$, $\kappa=10.4136$. In every adaptive row
$0.441/\sigma\le0.89R_{\rm low}<R$, so Lemma 1's threshold is inactive.

**Pareto sweep (script §[3]).** Varying $\theta\in\{1,1.5,2,3\}$ at
$\sigma=2^{-10}$ changes $N$ by at most $\pm8\%$ and $P$ by at most
$\pm3\%$; the heuristic $N\cdot R_0^2$ is minimised near $\theta=2$ or $3$
(within $<3\%$). Pushing to $\sigma=2^{-12}$ at $\Lambda_0=64$ would trigger
$R_0(\sigma)=1807>R_{\rm low}$, so that preset is rejected unless $R$ is
raised; the adaptive rule chooses $s$ precisely to avoid this hidden cost.
This is the stopping point for parameter tuning (further local changes are
$<10\%$ on the product proxy).

**Inner Gaussian-sum ledger (windows §9.3–9.4, script §[4]).**

| Scenario | Method | $P$ | $R$ | $J=8R^2$ | $l_1$ | $A_1=64J+4l_1$ | $\log_2 W_2$ |
|---|---|---:|---:|---:|---:|---:|---:|
| $\Lambda_0=64,d=1$ | paper | 1,048,576 | 1,048,643 | $8.80\times10^{12}$ | 8,389,360 | $5.63\times10^{14}$ | $4.20\times10^8$ |
| | adaptive | 702 | 769 | $4.73\times10^6$ | 6,200 | $3.03\times10^8$ | $1.81\times10^5$ |
| $\Lambda_0=256,d=2$ | paper | 4,194,304 | 4,194,466 | $1.41\times10^{14}$ | 33,556,216 | $9.01\times10^{15}$ | $1.81\times10^9$ |
| | adaptive | 2,748 | 2,910 | $6.77\times10^7$ | 23,432 | $4.34\times10^9$ | $7.74\times10^5$ |
| $\Lambda_0=1024,d=4$ | paper | 16,777,216 | 16,777,808 | $2.25\times10^{15}$ | 134,223,560 | $1.44\times10^{17}$ | $7.79\times10^9$ |
| | adaptive | 10,845 | 11,437 | $1.05\times10^9$ | 91,912 | $6.70\times10^{10}$ | $3.40\times10^6$ |

These are hidden polynomial factors (in $n$) only, but their numerical
reduction is dramatic: $J$ drops by $10^6$–$10^7\times$, $l_1$ and $A_1$ by
$10^3$–$10^6\times$, and the $t$-interpolation weight bound $W_2$ by
$10^3$–$10^6\times$.

---

## 4. Empirical Gaussian tests and boundary probe (experiment only)

Script §[5]–[6] evaluates four genuine $d=1,2,4$ Gaussian sums of the
`windows.tex` form (lattice $s=1$, exact truncated sum checked by tail decay):
1. `d1_real`: $G=z^2/4$, $Q=0$, one interval factor.
2. `d2_sharp_complex`: $G=z^2/5$, $Q=3z^2/16$ (complex), second endpoint
   scale $\sigma=1/32$ (sharply concentrated at $z=0$; mass inside $|z|\le1$
   is $1.000000000000000$ of the total to $15$ digits).
3. `d4_complex`: four factors with different shifts/scales, rational complex
   phase $Q=5z^2/32$.
4. `d4_cancel_real`: four wide factors ($\sigma=12$), $Q=z^2/2$, where
   alternating lattice phases cancel to **49.55 bits**
   ($|H(0)|=3.1647\times10^{-15}$ versus $\sum|A_z|=2.5999$).

For each family and $N=8,12,16$ the script builds **exact rational nodes**
(preset $\sigma=1/1024,\theta=2$), computes **exact rational weights**
($\sum_jL_j(0)=1$ hold exactly for every family), evaluates $H$ at the
nodes with 80-digit `mpmath`, and measures
$|H(0)-\sum_jL_j(0)H(\tilde z_j)|$.

| Family | $N$ | $\ell^1$ weights | `d1_real` | `d2_sharp` | `d4_complex` | `d4_cancel` |
|---|---:|---:|---:|---:|---:|---:|
| baseline | 8 | $2^{63.39}$ | $4.55\times10^{-3}$ | $1.23\times10^{-5}$ | $1.32\times10^{-2}$ | $5.13\times10^{-4}$ |
| direct Cheb $z$ | 8 | $2^{9.07}$ | $1.46\times10^{-21}$ | $3.7\times10^{-28}$ | $4.31\times10^{-19}$ | $4.9\times10^{-28}$ |
| conformal Cheb $w$ | 8 | $2^{9.16}$ | $5.11\times10^{-18}$ | $5.6\times10^{-19}$ | $9.88\times10^{-19}$ | $8.31\times10^{-27}$ |
| conformal circle | 8 | $2^{4.27}$ | $1.46\times10^{-17}$ | $1.6\times10^{-18}$ | $2.82\times10^{-18}$ | $2.37\times10^{-26}$ |
| baseline | 12 | $2^{100.87}$ | $3.46\times10^{-3}$ | $6.01\times10^{-9}$ | $1.80\times10^{-3}$ | $8.31\times10^{-5}$ |
| direct Cheb $z$ | 12 | $2^{14.57}$ | $5.47\times10^{-32}$ | $5.29\times10^{-43}$ | $1.02\times10^{-28}$ | $4.48\times10^{-36}$ |
| conformal Cheb $w$ | 12 | $2^{14.70}$ | $3.01\times10^{-26}$ | $3.21\times10^{-27}$ | $2.16\times10^{-26}$ | $7.46\times10^{-34}$ |
| conformal circle | 12 | $2^{6.63}$ | $1.53\times10^{-25}$ | $1.63\times10^{-26}$ | $1.10\times10^{-25}$ | $3.79\times10^{-33}$ |
| baseline | 16 | $2^{138.44}$ | $1.60\times10^{-3}$ | $8.25\times10^{-13}$ | $2.32\times10^{-3}$ | $2.21\times10^{-4}$ |
| direct Cheb $z$ | 16 | $2^{20.07}$ | $6.38\times10^{-42}$ | $2.06\times10^{-58}$ | $1.89\times10^{-38}$ | $7.55\times10^{-45}$ |
| conformal Cheb $w$ | 16 | $2^{20.25}$ | $9.53\times10^{-35}$ | $1.14\times10^{-35}$ | $1.53\times10^{-34}$ | $2.81\times10^{-41}$ |
| conformal circle | 16 | $2^{8.98}$ | $8.41\times10^{-34}$ | $1.0\times10^{-34}$ | $1.35\times10^{-33}$ | $2.48\times10^{-40}$ |

The exact rational weight sums are visualised directly: at $N=16$ baseline
$\ell^1\approx2^{138.44}$ while the optimized circle has
$\ell^1\approx2^{8.98}$ (matching (6)). Baseline still converges empirically
as $N$ grows but with huge cancellation/conditioning; the optimized circle
achieves machine-displayed errors limited only by 80-digit working precision
at $N=16$. The script also prints the **rigorous** $B=1$ bounds at $N=8,12,16$:
baseline $33(129/131)^N$ is $2^{4.87},2^{4.78},2^{4.69}$ (loose), whereas the
exact rational circle triangle bound is $2^{-51.20},2^{-76.72},2^{-102.28}$
(ideal $84^{-N}$ is $2^{-51.14},2^{-76.71},2^{-102.28}$).

**Near-boundary probe.** To test the obstruction in the task (methods stable
only on generic functions but failing near $\operatorname{Re}z=-1/8$), take
the inner functions
\[
g_r(w)=\frac{w+r}{1+rw},\qquad r<1,
\]
which satisfy $|g_r|=1$ on $|w|=1$, hence $|g_r|\le1$ on the unit disk, and
have a pole at $w=-1/r\to-1$ as $r\to1^-$, i.e. at
$z=-2a/(1+r)\to-1/8$. We also test the nonconstant inner product
$B_{0.3}(w)g_r(w)$ with $B_{0.3}(w)=(w-0.3)/(1-0.3w)$. For
$r=0.9,0.99,0.9999,0.999999$ the script prints errors for all four families
at $N=8,12,16$; e.g. for $B_{0.3}g_r$ at $N=16$, baseline errors are
$0.0619,0.0914,0.0947,0.0947$, while the conformal circle errors are
$4.16\times10^{-33},1.70\times10^{-33},1.97\times10^{-35},1.99\times10^{-37}$.
No instability appears near the supplied boundary; the rigorous theorem (5)
holds uniformly up to it, as it must.

---

## 5. Material cost accounting

1. **Certified rational nodes.** Optimized circle construction generates $N$
   rational points $\tilde w_j$ with dyadic coordinates on a grid of
   $q_w=O(\log N+\log(1/\sigma))$ fractional bits, then exact rational
   $\tilde z_j=2a\tilde w_j/(1-\tilde w_j)$. For the three adaptive ledger
   points $q_w\approx42$–$58$ bits in the proof criterion (script uses a
   uniform $+40$ safety margin, giving exact node coordinate bit lengths
   $55,59,63$ bits; the tested small-$N$ nodes have $53$–$54$ bits row in
   §[7] of output). Generation requires $O(N)$ high-precision sin/cos
   evaluations at $q_w$ bits plus exact rational arithmetic; contrast with
   the $N$ Gaussian-sum evaluations, this is negligible. Rigorous
   transcendental bounds (interval enclosures of $\sin,\cos,\pi$ to $q_w$
   bits) are likewise linear in $N$ and polynomial in $q_w$; the
   $\pi$-precision $q_*$ already charged in `arithmetic.tex` line 78 depends
   on the inner precision $P_f$, which is what shrinks by $\sim1500\times$.
2. **Denominator / weight bit sizes.** Exact rational weights
   $L_j(0)=\Omega(0)/((-w_j)\Omega'(w_j))$ have component numerator and
   denominator bit length $O(N(q_w+\log N))$; script §[7] reports exact
   maxima for $N=8,12,16$: baseline $62,99,137$ bits, optimized circle
   $418,823,1234$ bits at the chosen dyadic grid (the circle's larger weight
   bit lengths are a deliberate consequence of certified rational nodes;
   they are still logarithmic per node in $N$ and tiny compared to
   $P\approx10^4$ bits and to baseline's $\sim10^7$ bit weights at large $N$).
   At the three ledger points the script estimates baseline weight bit
   lengths $1.51\times10^6$, $6.55\times10^6$, $2.83\times10^7$ bits versus
   adaptive circle $6.6\times10^3$, $2.2\times10^4$, $7.7\times10^4$ bits.
   Node-coordinate denominators are $O(\log N)$-bit dyadics (39–63 bits),
   far below the precision bits; exact weight construction cost is
   polynomial (product/derivative formulas) and is not a new dominant term.
3. **Numerical cancellation.** The `d4_cancel_real` test has 49.55 bits of
   cancellation at $\varepsilon=0$; the optimized exact rational weights and
   requested absolute precision $2^{-P}$ handle it without extra cancellation
   in the theorem (the error bound is absolute, independent of $|H(0)|$).
   Baseline's weights require $\sim2^{138}$ dynamic range already at $N=16$,
   which is visible as the cause of its poor stability.
4. **Failed/rejected precision refinements.** A fixed very small
   $\sigma=2^{-12}$ would improve $N$ further at $\Lambda_0=64$, but
   Lemma 1 would then demand $R\ge1807$ instead of $R_{\rm low}=707$,
   inflating $J$ by $\sim6.5\times$ and all polynomial inner table lengths;
   the adaptive rule (11) detects this (`[R threshold ACTIVE]` in script
   §[3]) and refuses it, choosing $s=10$ at $\Lambda_0=64$. Likewise
   $\theta$ very large lowers $\lambda$ but raises $N$ linearly; the sweep
   stops when $N\cdot R^2$ changes $<10\%$.
5. **Hidden-factor vs leading impact.** The reduction is entirely within
   polynomial factors: $N$ drops from $1024\Lambda_0$ to
   $\Theta(10\Lambda_0/\log\Lambda_0)$, $P$ from $16384\Lambda_0$ to
   $10\Lambda_0+o(\Lambda_0)$, and inner $R,J,l_1,A_1,W_2$ drop by
   polynomial factors. The theorem's leading exponents
   $2^{O(s+d\log\log(n+4))}n^{O(1)}$ are unchanged. In a practical cost
   model these factors are huge constants ($10^3$–$10^7$ reductions), so this
   is a material hidden-precision/implementation improvement, not a new
   asymptotic algorithm or an ECDLP speed-up claim.

---

## 6. Stopping rule, reproducibility, and honest scope

* **Stopping triggered positively after optimization:** parameter sweeps
  ($\theta,\sigma$) show remaining local moves change the product proxy by
  $<10\%$, while the gains over the paper baseline are orders of magnitude in
  both nodes and precision. No failure near the supplied boundary was found;
  the proof covers the whole half-plane.
* **Reproduce:** `python c11_extrapolation_toy.py` (deterministic, 1.79 s,
  Python 3.13 + mpmath 1.3.0; full transcript in
  `c11_extrapolation_output.txt`). Exact rational sums, identities, bounds,
  and all comparisons are printed with section labels `[1]`–`[9]`.
* **No overclaim:** this note changes only the one-dimensional analytic
  extrapolation constants inside each scale group. It makes no claim about
  eliminating scale groups, reducing the leading exponent, or solving ECDLP
  in $O(n^{1/3})$ time.
