# Adaptive-comparison bound: extensions beyond fixed residual sets and linear lifts

**Files delivered:** `ADAPTIVE_BOUND_EXTENSIONS_OPTION.md` (this note),
`adaptive_bound_extensions_toy.py`, `adaptive_bound_extensions_output.txt`.
No existing workspace file was modified. The deterministic standard-library
script runs in **0.475 s** on this machine; all exact checks pass.

**Scope.** This note analyzes Idea 16 of `FRESH_20_RESEARCH_IDEAS_20261216.md`
against the verified baseline of `ADAPTIVE_COMPARISON_BOUND_VERIFY.md`
(Sec. 1–2) and `CODEX_NEXT_IDEAS_8.md` Sec. 2 (RESEARCH_LOG Sec. 232/234).
It separates (i) rigorous partial extensions with explicit constants, (ii)
exact proof steps that fail, and (iii) explicit model-level counterexamples or
model algorithms showing which extra hypotheses are necessary. No
`O(n^(1/3))` or ECDLP claim is made; no novelty is asserted; no step assumes
random labels or equivalence between coordinates and the target scalar.

---

## 0. Verdict

| Question | Status |
|---|---|
| Nonlinear combinations of lifted values, \(p\ne n\) | **Specific \(B^{h+r}\) proof fails** at the canonical-lift \(\ell^1\)/factorization step. A repair via \(\mathbb F_p^r\) Fourier expansion is rigorous but has \(\Lambda=\Theta(\sqrt p)\) instead of \(B^r\), making the final bound vacuous/non-decaying. Arbitrary univariate lookup functions give a non-uniform model counterexample to any \(B\)-type extension. |
| Nonlinear combinations when \(p=n\) | **Rigorous extension.** Any rational expression \(g(P)\) works as residual: \(\Lambda=1\), \(D=D_{\rm path}+\deg_\infty g\), and the bound keeps \(B^{h}\) only. Same \(n^{-1/6+o(1)}\) consequence with \(LD B^h=n^{o(1)}\). |
| Coordinate-dependent candidate set inside a leaf | **Proof fails** at fixed-residual Fourier factorization (`W_\ell` depends on \(P_k\)) and Parseval/CS over \(\xi\). Zero-frequency \(M/n\) survives. Without a complexity bound on candidate generation the model collapses (\(S(P_k)=\{k\}\) gives success \(1\) with \(M=1\)). Fixed-shape shifts \(H(P)+C\) with arbitrary \(H\) admit only a weaker \(\Lambda=\sqrt n\) bound. |
| Multiple centers / \(J\) candidate sets per leaf (lift-linear centers, fixed residual sets) | **Rigorous extension.** Bound scales by \(J\): \(P\le JM/n + LD_{\rm bad}/n + LJ(2\sqrt p+1)D_{\max}B^{h+r}\sqrt M/n\). Fixed \(J\) (or \(J=n^{o(1)}\) absorbed into \(LDB^{h+r}=n^{o(1)}\)) preserves \(n^{-1/6+o(1)}\). Coalescing constant-shift sets into one residual set size \(JM\) is better (\(\sqrt{JM}\) vs \(J\sqrt M\)). |
| Variable non-affine list \(S(P)=\{H_j(P)\}_{j\le M}\), each a bounded-complexity lift/rational map | **Rigorous union bound** with factor \(M\) replacing \(\sqrt M\): nontrivial only for \(M\le n^{1/2-\delta}\); at \(M=n^{2/3}\) the bound is \(n^{1/6+o(1)}\) (vacuous). |
| Growing rational degree / deep trees | **Explicit model algorithms** in the original model achieve success \(1-O(1/n)\) once \(D=\Theta(n)\) (rational interpolation) or \(h\asymp\log_2 n\) (\(x\)-interval sorting tree). The stated inequality remains trivially true (RHS\(\ge1\)), but its consequence is impossible beyond the parameter restrictions. |
| Candidate set from low-degree equations | Linear-in-\(k\) factors reduce to previous cases. Nonlinear-in-\(k\) constraints (e.g. \(k^2=H(P_k)\)) need mixed character sums; the crude \(k\)-Fourier expansion costs \(\sqrt n\) and is vacuous. Open. |
| Remaining model gap | Needs (a) Fourier/\(\ell^1\) or exponential-sum bounds for structured nonlinear candidate generators in the mixed \(\mathbb F_p/\mathbb Z_n\) setting, (b) recovery of the \(\sqrt M\) saving or incidence bounds for \(P\)-dependent sets, (c) character sums with nonlinear scalar phases, and (d) a complexity-charged arithmetic-circuit model with genuine circuit lower bounds. Stopping rule recorded in Sec. 4.6. |

---

## 1. Baseline model and proof steps that can fail

Setting: prime \(p\), \(E/\mathbb F_p\), \(G\in E(\mathbb F_p)\) of prime order
\(n\), \(H=\langle G\rangle=\{P_k=[k]G:k\in\mathbb Z_n\}\), \(k\) uniform.
Canonical lift \(\widetilde{x}\in\{0,\dots,p-1\}\subset\mathbb Z_n\).
\(B=4+2\ln p\), \(L=2^h\).

Baseline output at leaf \(\ell\):
\[
\mathcal S_\ell(P)=\Big\{c_{\ell,0}
 +\sum_{j=1}^{r_\ell}c_{\ell,j}\widetilde{f_{\ell,j}(P)}+a\pmod n:
 a\in C_\ell\Big\},
\]
with \(C_\ell\subset\mathbb Z_n\) fixed, \(|C_\ell|\le M\), \(r_\ell\le r\),
and \(D=\max_\ell(\sum_{v\in\mathrm{path}(\ell)}\deg_\infty f_v+
\sum_j\deg_\infty f_{\ell,j})<p\).

Label the proof steps of `ADAPTIVE_COMPARISON_BOUND_VERIFY.md` Sec. 2:

* **P1 (poles / partition).** On a path, inputs meeting a pole are at most
  the path degree; summed over leaves, \(\#\mathrm{bad}\le LD\). Good inputs
  partition by leaf.
* **P2 (residual form).** On good inputs at leaf \(\ell\), success is
  \(R_\ell(k)\in C_\ell\) where
  \(R_\ell(k)=k-c_{\ell,0}-\sum_j c_{\ell,j}\widetilde{f_{\ell,j}(P_k)}\).
* **P3 (zero frequency / coalescing).** Fourier inversion on \(\mathbb Z_n\)
  gives \(S_\ell^0=\frac1n\sum_\xi W_\ell(\xi)T_\ell(\xi)\) with
  \(W_\ell(\xi)=\sum_{a\in C_\ell}e_n(-\xi a)\). At \(\xi=0\),
  \((1/n)|C_\ell||A_\ell^0|\); summed over leaves this is \(M/n\) after
  dividing the success count by \(n\).
* **P4 (interval \(\ell^1\)).** Each path interval/complement indicator
  \(1_{I_v}(f_v(P))\) has additive Fourier expansion on \(\mathbb F_p\) with
  coefficient \(\ell^1\) norm \(\le2+\ln p<B\). Product over \(h\) nodes has
  norm \(\le B^h\).
* **P5 (canonical-lift \(\ell^1\)).** For \(a\in\mathbb Z_n\setminus\{0\}\),
  \(x\mapsto e_n(a\widetilde{x})\) has F_p additive Fourier coefficient
  \(\ell^1\) norm \(\le3+2\ln p<B\) when \(p\ne n\), and \(1\) when \(p=n\).
* **P6 (product expansion to one rational function).** Expanding the \(h\)
  interval factors and \(r_\ell\) lift factors gives
  \(e_p(\sum_v\alpha_vf_v+\sum_j\beta_jf_{\ell,j})\), a single rational
  function \(g_{\boldsymbol\alpha}\) of pole degree \(\le D\), with total
  coefficient \(\ell^1\) norm \(\le B^{h+r}\).
* **P7 (Kohel–Shparlinski).** For nonconstant non-degenerate \(g\) of pole
  degree \(D'\), any group character \(\omega\) of \(H\) and nontrivial
  additive \(\psi\),
  \(|\sum_{P\in H,g(P)\ne\infty}\omega(P)\psi(g(P))|\le2D'\sqrt p\);
  \(D<p\) guarantees non-degeneracy via pole orders of \(h^p-h\). Constant \(g\)
  gives zero over all \(k\) for \(\xi\ne0\); pole/exception bookkeeping yields
  \((2\sqrt p+1)D\).
* **P8 (Parseval / Cauchy–Schwarz).** Fixed \(C_\ell\) gives
  \(\sum_\xi|W_\ell(\xi)|^2=n|C_\ell|\le nM\), and
  \(|T_\ell(\xi)|\le C_{\rm thm}\), so per leaf nonzero part is
  \(\le C_{\rm thm}\sqrt M\); summing \(L\) leaves yields the main term.
* **P9 (parameters).** With \(p=n^{1+o(1)}\),
  \(LDB^{h+r}=n^{o(1)}\) and \(M\le n^{2/3+o(1)}\) give
  \(P_{\rm success}\le n^{-1/6+o(1)}\).

The restricted baseline bound is
\[
P_{\rm success}\le \frac{M}{n}+\frac{LD}{n}
 +\frac{L(2\sqrt p+1)DB^{h+r}\sqrt M}{n}.
\]

---

## 2. Where the proof fails and explicit counterexample models

### 2.1 (a) Nonlinear combinations of lifted coordinate values

**What P5/P6 require.** The lift phase must factor across terms:
\[
e_n\Big(-\xi\sum_j c_j\widetilde{f_j(P)}\Big)
 =\prod_j e_n(-\xi c_j\widetilde{f_j(P)}),
\]
each factor having F_p Fourier \(\ell^1\le B\), so the product has
\(\ell^1\le B^r\), and every frequency term is a rational function
\(\sum_j\beta_jf_j\) of pole degree \(\le D\).

**Failure for \(p\ne n\).** The canonical lift is not a ring homomorphism.
On `E11_13` (\(p=11,n=13\)) the identity
\((\widetilde{x}\widetilde{y}\bmod n)=\widetilde{xy\bmod p}\) fails at
**10 of 12** affine orbit points (and \((\widetilde x)^2\) fails at 8/12);
the script lists e.g. \(k=2:(x,y)=(5,9)\), \(5\cdot9\bmod13=6\) but
\((5\cdot9)\bmod11=1\). Pure integer: \(7\cdot8\bmod13=4\ne1\).
Consequently \(P\mapsto \widetilde{f_1(P)}\widetilde{f_2(P)}\bmod n\) is
not the lift of a low-degree rational function in \(\mathbb F_p(E)\); its
phase cannot be written as \(e_p(g(P))\) with bounded-pole-degree \(g\),
and P6/P7 do not apply to the same object.

**Failure of the \(B^r\) \(\ell^1\) bound.** For a univariate nonlinear
function \(h\) of one lifted value, the best general bound is Parseval:
for \(\Phi(u)=e_n(-\xi h(u))\) on \(u\in\mathbb F_p\),
\[
\sum_{\beta\in\mathbb F_p}|\widehat\Phi(\beta)|\le\sqrt p.
\]
The canonical-lift lemma's \(O(\log p)\) bound is special to the **linear**
character \(u\mapsto e_n(a\widetilde u)\) (geometric series). Exact toy
values from `adaptive_bound_extensions_output.txt`:

| \((p,n)\) | linear lift max \(\ell^1\) over \(a\in\{1,3,7\}\) | \(B=4+2\ln p\) | chirp \(\Phi(u)=e_n(u^2)\) \(\ell^1\) | \(\ell^1/B\) | \(\ell^1/\sqrt p\) |
|---:|---:|---:|---:|---:|---:|
| (11,13) | 2.4792 | 8.7958 | 3.1210 | 0.355 | 0.9410 |
| (101,107) | 3.7414 | 13.2302 | 9.1588 | 0.692 | 0.9113 |
| (503,509) | 2.0258 | 16.4412 | 20.1978 | 1.228 | 0.9006 |
| (1009,1013) | 1.3876 | 17.8334 | 28.5926 | 1.603 | 0.9001 |

Thus for a quadratic chirp the \(\ell^1\) norm is \(\Theta(\sqrt p)\), exceeds
\(B\) by \(p=503\), and the \(B^r\) factor in P6 is simply false at the level
of the expansion. The same happens for a product of two lifts (a function
of two lifted values): its \(\mathbb F_p^2\) Fourier norm is at most
\(\sqrt n\), not \(O(\log^2 p)\).

**Repair, and why it loses the saving.** For any function
\(H(P)=h(\widetilde{f_1(P)},\dots,\widetilde{f_r(P)})\),
\[
\Phi(u_1,\dots,u_r)=e_n(-\xi h(u_1,\dots,u_r))
\]
defined on the image of \(P\mapsto(\widetilde{f_1(P)},\dots)\) and zero
elsewhere on \(\mathbb F_p^r\) satisfies
\[
\widehat\Phi(\beta)=\frac1{p^r}\sum_u\Phi(u)e_p(-\beta\cdot u),
\qquad
\sum_\beta|\widehat\Phi(\beta)|\le\sqrt n
\]
by Parseval, because the support has at most \(n\) points and
\(\sum|\widehat\Phi|^2=(\#\mathrm{supp})/p^r\). Each Fourier term after
substitution \(u_i=f_i(P)\) is
\(e_p(\sum_i\beta_if_i(P))\), again a linear combination of rational
functions of pole degree at most \(\sum_i\deg_\infty f_i\). So P6/P7 can be
repaired, but with \(\Lambda=\sqrt n\) instead of \(B^r\):
\[
P_{\rm success}\le \frac{M}{n}+\frac{LD}{n}
 +\frac{LD B^h\sqrt n\,(2\sqrt p+1)\sqrt M}{n}.
\]
With \(p=n^{1+o(1)}\), \(LDB^h=n^{o(1)}\), the main term is
\(n^{o(1)}\sqrt n\sqrt p\sqrt M/n=n^{o(1)}\sqrt M\): this is
\(n^{o(1)}\) at \(M=1\) (no power saving) and \(n^{1/3+o(1)}\) at
\(M=n^{2/3}\) (vacuous). The univariate case has the same issue with
\(\Lambda=\sqrt p\). See Sec. 3.4 for the exact verified statement and
output sections `2B`, `2C`.

**Explicit model counterexample to a \(B\)-type extension.** If one extends
the formula to \(r=1\) arbitrary univariate \(h(\widetilde f(P))\) with the
same \(B^r\) cost, let \(f=x\) (\(\deg_\infty x=2\)) and let \(h\) be the
lookup table on the \(x\)-coordinates of the orbit:
\[
h(x(P_j))=j,\qquad j=1,\dots,(n-1)/2,
\]
and leaf output \(\mathcal S(P)=\{h(\widetilde x(P)),\,n-h(\widetilde x(P))\}\)
(\(M=2,r=1,h_{\rm tree}=0,D=2\)). On `E11_13` this succeeds on 12/13 inputs
(\(k=0\) is the pole), and on any curve with \(p=n=N\) it succeeds with
probability \(1-1/N\). The \(B\)-model RHS with \(D=2,r=1,M=2\) is
\[
\frac{2}{N}+\frac{2}{N}
 +\frac{(2\sqrt N+1)\,2\,B\sqrt 2}{N}
 = 0.17903<1\quad\text{at }N=10^6
\]
(arithmetic check only, not a run on a curve at \(N=10^6\)). This is a
non-uniform lookup table of size \(\sim n\), not an algorithm—the point is
that any theorem covering arbitrary nonlinear \(h\) must charge the
description/complexity of \(h\), otherwise the claimed probability bound is
false. The same collapse is \(S(P_k)=\{k\}\) with \(M=1\) vs \(RHS=1/n\)
at \(h=D=r=0\).

**Important exception \(p=n\).** When \(p=n\), \(\widetilde{uv}\bmod n
=uv\bmod p\), so every polynomial/rational expression in lifts is an
ordinary rational function in \(\mathbb F_p(E)\), of pole degree controlled
by the expression degree. There is no carry mismatch and the proof extends
with no \(\sqrt p\) loss (Sec. 3.1).

---

### 2.2 (b) Coordinate-dependent candidate set chosen inside a leaf

**What fails.** Suppose at leaf \(\ell\) the output set
\(\mathcal S_\ell(P)\) is chosen as a function of \(P\), not equal to a fixed
residual set plus a linear-lift shift.

* **P2 fails:** there is no fixed \(C_\ell\) independent of \(P\); membership
  cannot be reduced to \(R_\ell(k)\in C_\ell\) with \(C_\ell\) fixed. If one
  writes \(1_{k\in\mathcal S_\ell(P)}\) by Fourier inversion on
  \(\mathbb Z_n\), the set transform
  \[
  W_\ell(P,\xi)=\sum_{a\in\mathcal S_\ell(P)}e_n(-\xi a)
  \]
  depends on \(P_k\).
* **P3 partly survives:** the \(\xi=0\) term is the diagonal count
  \(\sum_k|\mathcal S_\ell(P_k)|/n\le M\) before dividing by \(n\), hence
  \(M/n\), for *any* \(P\)-dependent rule with set size \(\le M\). For \(J\)
  sets per leaf it is \(JM/n\) (unless their union is a fixed set).
* **P8 fails:** \(W_\ell(P_k,\xi)\) cannot be pulled out of the sum over
  \(k\), so Parseval \(\sum_\xi|W_\ell(\xi)|^2=n|C_\ell|\) is unavailable.
  The \(\sqrt M\) saving is lost. If each element is handled separately, one
  gets only a union-bound factor \(M\) (Sec. 3.3).

**Explicit small model failure (unrestricted rule).** On `E11_13`
(\(p=11,n=13\)) define the leaf candidate set by the coordinate lookup
\(\mathcal S(P_k)=\{k\}\) for \(k=0,\dots,12\), and \(\mathcal S(O)=\{0\}\).
This is a well-defined set-valued function of the coordinates, has
\(|\mathcal S|=1\) everywhere, \(h=0,r=0,D=0,M=1\), and succeeds with
probability **1**, whereas the baseline formula gives \(RHS=1/n=1/13\).
Equivalently, on the \(x\)-values alone, the lookup
\(\{h(\widetilde x),n-h(\widetilde x)\}\) of Sec. 2.1 gives
\(M=2\), success \(12/13\). These are non-uniform model counterexamples
(table size \(\Theta(n)\)), not polynomial-time algorithms and not claimed
ECDLP attacks; they prove that a lower bound **must restrict the complexity
or description of the coordinate-dependent candidate rule**. The baseline
model gets away with not charging \(C_\ell\) only because \(C_\ell\) is
required to be independent of \(P\).

**What is already in the baseline.** If
\(\mathcal S_\ell(P)=H(P)+C_\ell\) with \(C_\ell\) fixed and
\(H(P)=c_0+\sum_i c_i\widetilde{f_i(P)}\) a linear-lift combination, this is
already the baseline output model (move \(H(P)\) into the lift sum; \(r\)
increases by the number of terms). No extension is needed. If \(H(P)\) is
an **arbitrary** coordinate function, Sec. 3.4 gives a rigorous bound with
\(\Lambda=\sqrt n\): the \(\sqrt M\) saving survives because \(W\) factors as
\(e_n(-\xi H(P_k))W^{\rm fixed}_\ell(\xi)\), but the extra \(\sqrt p\) in
the phase expansion makes the bound vacuous. If \(\mathcal S(P)=\{H_j(P)\}\)
with \(M\) distinct non-affine centres, even \(\sqrt M\) is lost (Sec. 3.3).

---

### 2.3 (c) Multiple centers / \(J\) candidate sets per leaf

Consider \(J_\ell\le J\) sets at leaf \(\ell\):
\[
\mathcal S_\ell(P)=\bigcup_{j=1}^{J_\ell}
 \Big\{c_{\ell,j,0}+\sum_{i=1}^{r_{\ell,j}}
 c_{\ell,j,i}\widetilde{f_{\ell,j,i}(P)}+a\pmod n:
 a\in C_{\ell,j}\Big\},
\]
with each \(C_{\ell,j}\) fixed and \(|C_{\ell,j}|\le M\).

**What fails without union bound.** The baseline coalescing
\(\sum_\ell|C_\ell||A_\ell^0|\le Mn\) is replaced by
\(\sum_\ell\sum_j|C_{\ell,j}||A_\ell^0|\le JMn\), so the zero-frequency term
becomes \(JM/n\), not \(M/n\). In P8 there is one Fourier transform
\(W_{\ell,j}\) and one \(T_{\ell,j}\) per set; cross terms between different
sets are not controlled by a single Cauchy–Schwarz with \(\sqrt M\). Applying
the proof per set and summing gives a factor \(J\) (including \(J\sqrt M\) in
the main term). If the centres are fixed constants and the lift combination
is common, i.e.
\(\mathcal S_\ell(P)=L_\ell(P)+\bigcup_j(a_j+C_j)\), the union is a single
fixed residual set of size \(\le JM\), so the baseline applies with
\(M'=JM\) and gives \(\sqrt{JM}\) (better than \(J\sqrt M\) for \(J>1\)).
If the centres/linear maps differ or are \(J\) genuinely distinct
coordinate-dependent sets, only the \(J\)-factor union bound is proved.

**Rigorous extension and constants:** see Sec. 3.2 (general lemma) and Sec.
3.3 (multi-set formula). With
\(D_j=\max_{\ell}(\text{path degree}+\sum_i\deg_\infty f_{\ell,j,i})\),
\(D_{\max}=\max_jD_j\),
\(D_{\rm bad}=\max_\ell(\text{path degree}+
 \sum_{j=1}^{J_\ell}\sum_i\deg_\infty f_{\ell,j,i})\),
\[
P_{\rm success}\le \frac{JM}{n}+\frac{LD_{\rm bad}}{n}
 +\frac{LJ(2\sqrt p+1)D_{\max}B^{h+r}\sqrt M}{n}.
\]
If \(L D_{\rm bad} B^{h+r}=n^{o(1)}\) and \(J=n^{o(1)}\) (or \(J\) fixed)
and \(M\le n^{2/3+o(1)}\), the \(n^{-1/6+o(1)}\) conclusion persists. If
\(J=n^\alpha\) with other factors \(n^{o(1)}\) and \(M=n^{2/3}\), the main
exponent is \(\alpha+1/2+1/3-1=\alpha-1/6\), which is non-decaying for
\(\alpha\ge1/6\). For \(J=M=n^{2/3}\) (singleton sets) the union bound gives
\(n^{1/6+o(1)}\), vacuous. Toy checks on `E11_13` (`2D`):
\(J=2,M=1,h=0,r=1,D_{\rm bad}=5,D_{\max}=3\) gives exact success 2/12;
per-set \(\max_\xi|T_j(\xi)|=(5.746,4.078)\),
\((2\sqrt p+1)D_jB=(134.281,201.421)\), \(J\)-union RHS \(=31.526\).
Coalescing two constant shifts around the same centre \(x\) to
\(M'=2,J=1,D=2\) gives RHS \(14.916\) instead of \(31.526\).

---

### 2.4 (d) Unrestricted rational functions of growing degree and deep trees

**Where the baseline proof uses the restrictions.** P7 requires
\(D<p\) for non-degeneracy (if \(g=h^p-h\), a pole of \(h\) of order \(m\)
gives a pole of \(g\) of order \(pm\), so \(\deg_\infty g\ge p\)), and the KS
constant \(2D\sqrt p\) grows linearly in \(D\). P4/P6 give
\(B^{h+r}\) (and \(L=2^h\)), so \(h=\Theta(\log n)\) makes
\(LB^h=n^{1+\Theta(\log\log n)}\). P9 explicitly assumes
\(LDB^{h+r}=n^{o(1)}\). If \(D\ge p\), \(LD/n\ge1\) (for \(n\le p+O(\sqrt p)\))
so the printed inequality is trivially true but empty.

**Explicit deep-tree model algorithm (only degree-2 comparisons).** On
`E11_13` (\(n=13\)), the affine orbit has \((n-1)/2=6\) distinct
\(x\)-coordinates, each shared by \(k\) and \(n-k\). Sort them publicly and
build the balanced binary-search tree with internal tests
"\(\widetilde x(P)\le t_v\)" (\(f_v=x\), \(\deg_\infty x=2\)) and leaf
candidate set \(C_\ell=\{j,n-j\}\) (\(M=2,r=0\)). With full padding to depth
\(h=3\), \(L=8\), \(D=6\):
* every \(k=1,\dots,12\) reaches the leaf for its \(x\)-value and finds \(k\in C_\ell\):
  success count \(12/13=0.92308\); \(k=0\) is the pole at \(O\);
* the baseline RHS probability is **27127.4** (\(\ge1\); already
  \(LD/n=3.69\ge1\)); no contradiction, but no lower bound.

Asymptotically \(h=\lceil\log_2((n-1)/2)\rceil\sim\log_2 n\sim1.44\ln n\),
\(L\sim n/2\), \(D\le2h\), success \(1-O(1/n)\), while \(LD/n\sim2h\)
and \(B^h=n^{\Theta(\log\log n)}\). The thresholds encode the sorted orbit
(a preprocessing/description cost not charged by the model; the tree has
\(\Theta(n)\) leaves, so its description is reflected in \(L\)). This is not
an ECDLP improvement—it is orbit enumeration—but it proves that the
hypothesis on \(h,L\) is **necessary** for any constant-success exclusion,
even for degree-2 interval comparisons. Compare with the original theorem:
the inequality remains true because its RHS exceeds 1.

**Explicit high-degree interpolation model algorithm.** On `E23_19_19`
(\(p=23>n=19,G=(2,11)\), \(\#E=19\)), prescribe \(g(P_k)=k\bmod23\) for
\(k=1,\dots,18\). The space \(L(mO)\) on short Weierstrass has basis
\(x^iy^j\), \(j\in\{0,1\}\), \(2i+3j\le m\), dimension \(m\). Solving the
linear system with \(m=n+1=20\) gives a polynomial-in-\((x,y)\) rational
function \(g\) with actual pole degree \(D=19\) (only at \(O\); \(D<p\)).
The leaf outputs the single lifted value \(\{\widetilde{g(P)}\}\):
\(M=1,r=1,h=0,C=\{0\}\). Success count is \(18/19=0.94737\) (\(k=0\) pole).
The baseline RHS probability is \(109.84\ge1\), already from
\(LD/n=19/19=1\). In general, for \(n\le p\), Riemann–Roch shows that
\(L(nO)\) (dimension \(n\), kernel of evaluation at \(n-1\) points
\(L(nO-\sum_{i=1}^{n-1}P_i)\) of degree \(1\) has dimension \(1\)
by RR) surjects onto arbitrary values at \(P_1,\dots,P_{n-1}\), so pole degree
\(\le n\) suffices for arbitrary scalar interpolation. Thus growing
\(D\) to \(\Theta(n)\) yields success \(1-O(1/n)\) inside the **original**
linear-lift model; the baseline formula remains valid only because it becomes
vacuous at \(LD/n\ge1\). More quantitatively, with \(D=n^c\) and
\(M=n^{2/3}\) the main exponent is \(c+1/2+1/3-1=c-1/6\) (vacuous for
\(c\ge1/6\)), and with \(M=1\) it is \(c-1/2\) (vacuous for \(c\ge1/2\));
the proof's nondegeneracy condition \(D<p\) also eventually fails. This
assumes the algorithm may use a public rational function of degree \(\Theta(n)\)
without charging its construction/evaluation; again it is interpolation of
the enumerated orbit, not an ECDLP improvement.

---

## 3. Rigorous partial extensions

### 3.1 General phase-expansion lemma

We isolate the exact mechanism used by all extensions below. It is proved
from Kohel–Shparlinski and elementary Fourier analysis, with no random-label
assumption.

**Lemma (phase-expansion bound).** Fix the prime-field/group setting above
and a depth-\(h\) interval-comparison tree with leaves \(\ell\) (\(L=2^h\)
after padding). At each leaf \(\ell\), suppose for every good input \(k\)
(off a set of leaf-exceptions determined below) the success indicator is
bounded by
\[
1_{\text{success at }\ell}(k)\le
\sum_{j=1}^{J_\ell}1_{\{k-H_{\ell,j}(P_k)\in C_{\ell,j}\bmod n\}},
\]
where \(J_\ell\le J\), \(C_{\ell,j}\subset\mathbb Z_n\) are fixed subsets
independent of \(P\) with \(|C_{\ell,j}|\le M\), and
\(H_{\ell,j}:\mathbb F_p^2\to\mathbb Z_n\) (or on points of \(H\) with
coordinates, poles allowed) are arbitrary functions of the point.

Suppose that for every \(\ell,j\) and every \(\xi\in\mathbb Z_n\setminus\{0\}\)
there is, for \(P\) outside an exception set \(\mathcal P_{\ell,j}\), an
expansion
\[
e_n(-\xi H_{\ell,j}(P))
 =\sum_m\delta_{\ell,j,\xi,m}\,e_p\!\big(h_{\ell,j,m}(P)\big),
\qquad
\sum_m|\delta_{\ell,j,\xi,m}|\le\Lambda_{\ell,j},
\]
where each \(h_{\ell,j,m}\) is a rational function on \(E\), and for every
frequency combination with path comparison functions
\(g=\sum_v\alpha_vf_v+h_{\ell,j,m}\) one has
\(\deg_\infty g\le D_{\ell,j}\). Let
\[
D_{\max}=\max_{\ell,j}D_{\ell,j},\qquad
D_{\rm bad}=\max_\ell\Big(
 \sum_{v\in\mathrm{path}(\ell)}\deg_\infty f_v
 +\sum_j(\text{pole degree budget used by }\mathcal P_{\ell,j})\Big),
\]
and require \(D_{\rm bad}<p\) (hence every nonconstant \(g\) above is
non-degenerate). Let \(\Lambda=\max_{\ell,j}\Lambda_{\ell,j}\). Then
\[
\boxed{
P_{\rm success}\le
\frac{JM}{n}+\frac{LD_{\rm bad}}{n}
+\frac{LJ(2\sqrt p+1)D_{\max}B^h\Lambda\sqrt M}{n}.
}
\]

**Proof sketch.**
1. Let \(\mathcal P_\ell\) be the union of path poles and all output/phase
   exception poles at leaf \(\ell\), so
   \(|\mathcal P_\ell\cap H|\le D_{\rm bad}\), and total bad inputs over all
   leaves are at most \(L D_{\rm bad}\) (P1).
2. Fix \(\xi\ne0,\ell,j\), and sum over good inputs reaching \(\ell\):
   \[
   T_{\ell,j}(\xi)=\sum_{k\notin\mathcal P_\ell}g_\ell(k)e_n(\xi k)
   e_n(-\xi H_{\ell,j}(P_k)).
   \]
   Expand the \(h\) path interval indicators (P4, \(\ell^1\le B^h\)) and the
   phase (coefficient \(\ell^1\le\Lambda_{\ell,j}\)). Each frequency term is
   a restricted sum over \(k\notin\mathcal P_\ell\) of
   \(e_n(\xi k)e_p(g(P_k))\), with \(\deg_\infty g\le D_{\ell,j}\).
   * If \(g\) is constant, the full sum over \(k\in\mathbb Z_n\) is
     \(0\) for \(\xi\ne0\); the restricted sum is bounded by
     \(|\mathcal P_\ell\cap H|\le D_{\max}\).
   * If \(g\) is nonconstant, \(\deg_\infty g\le D_{\max}<p\) makes it
     non-degenerate (pole order of \(h^p-h\ge p\)); KS gives
     \(|\)full finite sum\(|\le2D_{\max}\sqrt p\), and removing poles/
     exceptions changes it by at most \(D_{\max}\). Hence each inner sum is
     at most \((2\sqrt p+1)D_{\max}\).
   Weighted summation yields
   \(|T_{\ell,j}(\xi)|\le B^h\Lambda_{\ell,j}(2\sqrt p+1)D_{\ell,j}
   \le B^h\Lambda(2\sqrt p+1)D_{\max}\).
3. In \(\mathbb Z_n\) Fourier inversion,
   \(S_{\ell,j}^0=\frac1n\sum_\xi W_{\ell,j}(\xi)T_{\ell,j}(\xi)\)
   with \(W_{\ell,j}(\xi)=\sum_{a\in C_{\ell,j}}e_n(-\xi a)\).
   Parseval gives \(\sum_\xi|W_{\ell,j}|^2=n|C_{\ell,j}|\le nM\);
   Cauchy–Schwarz gives nonzero part
   \(\le B^h\Lambda(2\sqrt p+1)D_{\max}\sqrt M\).
4. Sum over \(j\le J\) and \(L\) leaves: nonzero contribution
   \(LJ B^h\Lambda(2\sqrt p+1)D_{\max}\sqrt M\). Zero frequency:
   \(\sum_{\ell,j}|C_{\ell,j}||A_\ell^0|/n\le JM\) before dividing by \(n\),
   yielding \(JM/n\). Add \(LD_{\rm bad}/n\) for bad inputs and divide by
   \(n\). \(\square\)

The table below instantiates the lemma. All entries are **proved** under the
stated hypotheses; none assumes random labels.

| Model / leaf rule | \(J\) | Expansion \(\Lambda\) | \(D_{\max}\), \(D_{\rm bad}\) | Consequence (with \(p=n^{1+o(1)}\)) |
|---|---:|---|---|---|
| Baseline linear lifts + fixed \(C_\ell\) | 1 | \(\prod e_n(-\xi c_i\widetilde f_i)\), \(\Lambda\le B^r\) | \(D_{\rm path}+\sum\deg f_i\) (same for bad) | original bound; \(n^{-1/6+o(1)}\) at \(M\le n^{2/3+o(1)}\), \(LDB^{h+r}=n^{o(1)}\) |
| Equal-prime \(p=n\), rational residual \(H=g(P)\in\mathbb F_p(E)\), fixed \(C\) | 1 | \(e_p(-\xi g(P))\) single term, \(\Lambda=1\) | \(D_{\rm path}+\deg_\infty g\) | \(M/n+LD/n+L(2\sqrt p+1)DB^h\sqrt M/n\); \(LD B^h=n^{o(1)}\) gives \(n^{-1/6+o(1)}\) |
| Multiple \(J\) sets, lift-linear centres, fixed \(C_{\ell,j}\) | \(J_\ell\le J\) | \(\Lambda\le B^r\) per set | \(D_{\max}=\max_j(\text{path}+\sum_i\deg f_{\ell,j,i})\); \(D_{\rm bad}=\text{path}+\sum_j\sum_i\deg f_{\ell,j,i}\) | \(JM/n+LD_{\rm bad}/n+LJ(2\sqrt p+1)D_{\max}B^{h+r}\sqrt M/n\); needs \(J= n^{o(1)}\) or fixed |
| Variable list \(S(P)=\{H_{\ell,j}(P)\}_{j\le M}\), each \(H_{\ell,j}\) lift-linear of \(r\) terms (or a single lifted rational; \(r=1\)) | \(M\) singleton sets \(C_j=\{0\}\) | \(\Lambda\le B^r\) (or \(B\) for one lift) | \(D_{\max}=\max_j(\text{path}+\sum_i\deg f_{\ell,j,i})\); \(D_{\rm bad}=\text{path}+\sum_j\sum_i\deg f_{\ell,j,i}\) | \(M/n+LD_{\rm bad}/n+LM(2\sqrt p+1)D_{\max}B^{h+r}/n\); decays for \(M\le n^{1/2-\delta}\), vacuous at \(M=n^{2/3}\) |
| Arbitrary coordinate centre \(H(P)=h(x(P),y(P))\), fixed \(C\) | 1 | \(\mathbb F_p^2\)-Fourier supported on \(H_{\rm aff}\), \(\Lambda\le\sqrt n\); terms \(\alpha x+\beta y\), \(D_{\rm out}\le2+3=5\) | \(D_{\max}=D_{\rm path}+5\); \(D_{\rm bad}=D_{\rm path}+5\) (safe) | \(M/n+LD/n+LB^h\sqrt n(2\sqrt p+1)D\sqrt M/n\); vacuous at \(M\)=1 and \(M=n^{2/3}\) |
| Arbitrary \(h(\widetilde{f_1(P)},\dots,\widetilde{f_r(P)})\), fixed \(C\) | 1 | \(\mathbb F_p^r\)-Fourier supported on image, \(\Lambda\le\sqrt n\); terms \(\sum\beta_if_i\), \(D_{\rm out}\le\sum_i\deg f_i\) | \(D_{\max}=D_{\rm path}+\sum_i\deg f_i\); same for bad | same form with \(\Lambda=\sqrt n\); covers products, lookup-in-lifts, arbitrary nonlinear combinations |
| Arbitrary univariate \(h(\widetilde f(P))\), fixed \(C\) | 1 | \(\mathbb F_p\)-Fourier, \(\Lambda\le\sqrt p\); terms \(\beta f\), \(D_{\rm out}=\deg f\) | \(D_{\max}=D_{\rm path}+\deg f\) | same with \(\Lambda=\sqrt p\) |

**Constants in the last three rows.** In the coordinate/lift rows the phase
expansion is supported on at most \(n\) points of \(\mathbb F_p^2\) (or
\(\mathbb F_p^r\)), and
\[
\sum_{\text{freq}}|\widehat\Phi(\beta)|^2
 =\frac{\#\mathrm{supp}}{p^r}\le\frac{n}{p^r}
 \;\Longrightarrow\;
 \sum_\beta|\widehat\Phi(\beta)|\le\sqrt n.
\]
In the univariate row the support is all \(p\) values, giving
\(\Lambda\le\sqrt p\). In the \(p=n\) rational row there is no lift
expansion at all: \(e_n=e_p\) and \(-\xi g(P)\) is already a single additive
character of a rational function, so \(\Lambda=1\).

### 3.2 Equal-prime rational residual (proof, constants)

**Proposition R.** Assume \(p=n\) (so \(H=E(\mathbb F_p)\), as \(\#E=n=p\)
is prime). At each leaf \(\ell\), let \(g_\ell\in\mathbb F_p(E)\) be any
rational function (given by an arbitrary rational expression in \(x,y\);
nonlinear polynomials allowed) with poles on \(H\); success means
\(k-g_\ell(P_k)\in C_\ell\bmod p\) for a fixed \(C_\ell\), \(|C_\ell|\le M\).
Let
\[
D=\max_\ell\Big(\sum_{v\in\mathrm{path}(\ell)}\deg_\infty f_v
 +\deg_\infty g_\ell\Big)<p.
\]
Then
\[
P_{\rm success}\le
\frac{M}{n}+\frac{LD}{n}
+\frac{L(2\sqrt p+1)D B^h\sqrt M}{n}.
\]
*Proof:* apply the lemma with \(J=1\), \(H_{\ell,1}=g_\ell\),
\(\Lambda=1\), path factors \(\le B^h\), \(D_{\max}=D_{\rm bad}=D\).
\(\square\)

If \(LDB^h=n^{o(1)}\) and \(M\le n^{2/3+o(1)}\), this again gives
\(P_{\rm success}\le n^{-1/6+o(1)}\). It covers arbitrary polynomial or
rational expressions in the field coordinates—in particular all nonlinear
combinations in the \(p=n\) case—provided their pole degree stays
\(n^{o(1)}\). It does **not** cover lookup tables in the lifted values
(those are not low-degree rational functions; their degree can be \(\Theta(p)\))
nor the \(p\ne n\) mixed-modulus case. Toy verification (`2A`, `E13_13_eq`,
\(p=n=13\)): residual \(g=x^2\) (\(\deg_\infty=4\)), \(M=2\), fixed best
residual set \(C=\{1,7\}\), success \(6/13\), \(\max_\xi|T(\xi)|=6.2848
\le(2\sqrt{13}+1)\cdot4=32.8444\); with a tree comparison
\(\widetilde x\le4\) (\(h=1,L=2,D=2+4=6\)), \(\max_{\ell,\xi}|T_\ell(\xi)|
=4.2338\le49.2666\), success \(6/13\); explicit RHS values (trivial at
\(p=13\)) \(4.0345\) and \(98.9403\).

### 3.3 Multiple sets and variable candidate lists (proof, constants)

**Proposition M (multiple sets).** In the multi-set model of Sec. 2.3 with
lift-linear centers (or single lifted rational functions), let
\[
D_{\max}=\max_{\ell,j}\Big(\sum_{v\in\mathrm{path}(\ell)}\deg_\infty f_v
 +\sum_{i=1}^{r_{\ell,j}}\deg_\infty f_{\ell,j,i}\Big),\qquad
D_{\rm bad}=\max_\ell\Big(\sum_{v\in\mathrm{path}(\ell)}\deg_\infty f_v
 +\sum_{j=1}^{J_\ell}\sum_{i=1}^{r_{\ell,j}}\deg_\infty f_{\ell,j,i}\Big),
\]
with \(D_{\rm bad}<p\). Then
\[
P_{\rm success}\le \frac{JM}{n}+\frac{LD_{\rm bad}}{n}
 +\frac{LJ(2\sqrt p+1)D_{\max}B^{h+r}\sqrt M}{n}.
\]
*Proof:* the lemma with \(\Lambda_{\ell,j}\le B^r\), \(J_\ell\le J\),
\(D_{\ell,j}\le D_{\max}\), bad set poles of all output functions across
the leaf bounded by \(D_{\rm bad}\). \(\square\)

Coalescing: if all centers share one lift-linear map and \(C\) shifts, use
\(J=1\), \(M'=\sum_j|C_j|\le JM\), \(D_{\rm out}\) of the common map; this
replaces \(J\sqrt M\) by \(\sqrt{JM}\). If \(J\) grows polynomially
\(J=n^\alpha\), the main exponent at \(M=n^{2/3}\) is \(\alpha-1/6\);
non-decaying for \(\alpha\ge1/6\).

**Proposition V (variable non-affine list).** Suppose at leaf \(\ell\)
\(\mathcal S_\ell(P)\) is an explicit list of at most \(M\) values
\(\{H_{\ell,j}(P)\}_{j=1}^{M}\), each \(H_{\ell,j}\) either a lift of a
single rational function \(g_{\ell,j}\) (so \(r=1\), \(\Lambda\le B\),
\(\deg\) budget \(\deg_\infty g_{\ell,j}\)), or a linear combination of
\(r\) lifted rational functions (\(\Lambda\le B^r\)), or (when \(p=n\)) a
rational function value (\(\Lambda=1\), \(B^{h}\) only). Union-bound the
success indicator over \(j\); the lemma with \(J=M\), \(M_j=1\),
\(C_{\ell,j}=\{0\}\) gives, in the lift-linear case,
\[
P_{\rm success}\le \frac{M}{n}+\frac{LD_{\rm bad}}{n}
 +\frac{LM(2\sqrt p+1)D_{\max}B^{h+r}}{n},
\]
where \(D_{\max}=\max_{\ell,j}(\text{path degree}+\sum_i\deg f_{\ell,j,i})\)
and \(D_{\rm bad}=\max_\ell(\text{path degree}+
\sum_{j=1}^M\sum_i\deg f_{\ell,j,i})\). With \(L D_{\max}B^{h+r}=n^{o(1)}\)
and \(p=n^{1+o(1)}\), the main term is \(M n^{-1/2+o(1)}\); it tends to
zero only for \(M\le n^{1/2-\delta}\), and equals \(n^{1/6+o(1)}\)
(vacuous) at \(M=n^{2/3}\). If all candidates share a common center and
fixed residual shape, use the fixed-residual baseline and retain \(\sqrt M\).
This is the precise sense in which “values of low-degree rational maps” as
individual candidates are covered: each singleton candidate is bounded, but
a union of \(M\) unrelated centres loses the Parseval \(\sqrt M\) saving
and pays \(M\). Candidates given by coefficients in a fixed
\(r\)-dimensional linear feature space are already the baseline (one linear
combination, not \(M\) unrelated ones). Toy check (`2D`, `E11_13`):
\(S(P)=\{\widetilde x(P),\widetilde y(P)\}\), \(M=2\), \(D_{\max}=3\),
\(D_{\rm bad}=5\): success \(2/12\), union-bound RHS \(31.526\).

### 3.4 Nonlinear coordinate/lift centres: rigorous weak bounds

**Proposition C (arbitrary coordinate function).** With \(J=1\) and a fixed
residual set \(C\) (\(|C|\le M\)), suppose success on good inputs is
\(k-H(P_k)\in C\bmod n\) for an **arbitrary** function
\(H:E(\mathbb F_p)\to\mathbb Z_n\) determined by the point coordinates
(i.e. arbitrary function of \((x,y)\); no formula/degree restriction). Let
\(D=D_{\rm path}+5<p\) (using \(\deg_\infty x+\deg_\infty y=2+3=5\); a
tighter termwise bound is \(D_{\rm path}+3\) since the only pole of
\(\alpha x+\beta y\) is \(O\) of order \(\le3\)). Then
\[
P_{\rm success}\le \frac{M}{n}+\frac{LD}{n}
 +\frac{L B^h\sqrt n(2\sqrt p+1)D\sqrt M}{n}.
\]
*Proof:* define \(\Phi(x,y)=e_n(-\xi H(P))\) on the affine points of \(H\)
(i.e. exclude \(O\) into the bad set) and \(0\) elsewhere on
\(\mathbb F_p^2\); Parseval gives \(\ell^1(\widehat\Phi)\le\sqrt n\);
the \(O\) point is a pole of \(x,y\) and included in the path/output
exception budget (at most one point, covered by \(D\)). Expand
\(\Phi=\sum_{\alpha,\beta}\widehat\Phi(\alpha,\beta)e_p(\alpha x+\beta y)\)
and apply the lemma with \(h_{\ell,1,m}=\alpha x+\beta y\) of pole degree
\(\le3\le5\). \(\square\)

**Proposition L (arbitrary function of lifted values).** If
\(H(P)=h(\widetilde{f_1(P)},\dots,\widetilde{f_r(P)})\) where \(h\) is an
arbitrary function on the image (including products mod \(n\), lookup
tables in lifts, arbitrary nonlinear combinations), then the same holds
with \(D=D_{\rm path}+\sum_i\deg_\infty f_i\) and expansion terms
\(\sum_i\beta_i f_i(P)\), still with \(\Lambda\le\sqrt n\):
\[
P_{\rm success}\le \frac{M}{n}+\frac{LD}{n}
 +\frac{L B^h\sqrt n(2\sqrt p+1)D\sqrt M}{n}.
\]
For a single univariate \(h(\widetilde f(P))\), the univariate \(\mathbb F_p\)
expansion gives the sharper \(\Lambda\le\sqrt p\):
\[
P_{\rm success}\le \frac{M}{n}+\frac{LD}{n}
 +\frac{L B^h\sqrt p(2\sqrt p+1)D\sqrt M}{n},
 \qquad D=D_{\rm path}+\deg_\infty f.
\]
*Proof:* apply the lemma with the stated Fourier expansion; all
combinations \(\sum\alpha_vf_v+\sum\beta_if_i\) are rational of degree
\(\le D_{\rm path}+\sum\deg f_i\), and \(D<p\) gives non-degeneracy.
\(\square\)

Asymptotically, with \(\Lambda=\sqrt p\) or \(\sqrt n\), the main term is
\(n^{o(1)}\Lambda\sqrt p\sqrt M/n=n^{o(1)}\sqrt M\) (for \(\Lambda=\sqrt n\)
and \(p\approx n\)): at \(M=1\) it is \(n^{o(1)}\) (no power saving), and
at \(M=n^{2/3}\) it is \(n^{1/3+o(1)}\) (vacuous). These propositions are
therefore **rigorous but weak**: they show that arbitrary nonlinear
combinations do not lead to a false inequality via a simple counterexample
once \(\sqrt p\) is paid, while identifying that the \(\sqrt p\) loss is
exactly what destroys the \(n^{-1/6}\) conclusion. Toy checks (`2B`, `2C`,
`E11_13`): for \(h(u)=u^2\bmod13\), \(\ell^1(\Phi)=3.1210\le\sqrt{11}
=3.3166\), exact and expanded \(T\) agree to \(9.0\times10^{-15}\),
\(|T|=5.1345\le\sqrt{11}(2\sqrt{11}+1)\cdot2=50.6332\). For
\(H(P)=\widetilde x\widetilde y\bmod13\), the \(\mathbb F_p^2\) Fourier
support has size \(12\), \(\ell^1=3.0671\le\sqrt{13}=3.6056\), exact and
expanded \(T\) agree to \(1.3\times10^{-14}\),
\(|T|=2.6439\le\sqrt{13}(2\sqrt{11}+1)\cdot5=137.6104\).

### 3.5 Candidate sets defined by low-degree equations / rational roots

Let the leaf output be
\(\mathcal S_\ell(P)=\{k\in\mathbb Z_n:F_\ell(k,P)=0\}\) capped at size
\(\le M\).

1. **Linear in \(k\), or product of linear factors.** If
   \(F=\prod_{j=1}^M(k-H_j(P))\) with each \(H_j\) a lifted rational/
   linear-lift map (or rational value when \(p=n\)), the root set is a
   union of \(M\) singleton/center candidates; Proposition V gives the
   \(M\)-factor union bound (or Proposition M / baseline if centers are
   structured/coalesced). If \(F=k-H(P)\) is linear, Prop. C/L/R applies
   according to the type of \(H\). Low-degree **rational** roots of a
   degree-\(M\) equation in \(k\) with fixed coefficients? If the equation
   has fixed coefficients independent of \(P\), the root set is fixed and
   is the baseline with \(C_\ell\) fixed; if coefficients are low-degree
   rational functions of \(P\), the roots are algebraic functions of \(P\)
   not necessarily rational/lift-linear, and no bound beyond \(M\) union
   bound on branches is currently proved.
2. **Nonlinear in \(k\): \(Q(k)=H(P_k)\), e.g. \(k^2=H(P_k)\bmod n\).**
   Here the success condition is not shift-into-fixed-\(C\); its Fourier
   representation on \(\mathbb Z_n\) is
   \[
   1_{Q(k)=H(P_k)}=\frac1n\sum_{\xi\in\mathbb Z_n}
   e_n\big(\xi(Q(k)-H(P_k))\big).
   \]
   The \(\xi=0\) term is \(1/n\). For \(\xi\ne0\), expand
   \(k\mapsto e_n(\xi Q(k))\) in characters of \(\mathbb Z_n\); by Parseval
   the coefficient \(\ell^1\) norm is \(\le\sqrt n\) (for \(Q(k)=k^2\)
   Gauss sums attain \(\sqrt n\)). Expand the path indicators
   (\(\ell^1\le B^h\)) and the \(H\)-phase (\(\ell^1\le\Lambda_H\le B^r\)
   for lift-linear \(H\)). Inner sums over \(k\) with
   \(e_n(\eta k)e_p(g(P_k))\) are bounded by KS when \(g\) is nonconstant
   (including the trivial character \(\eta=0\), using the KS bound for any
   group character) or by \(\le|\mathcal P_\ell|\) when \(g\) is constant
   and \(\eta\ne0\); when \(\eta=0\) and \(g\) is constant the inner sum is
   \(n\), giving the crude valid bound
   \[
   P_{\rm success}\le \min\!\Big(1,\;\frac1n
   +L B^h\Lambda_H\Big[\sqrt n+
   \frac{(2\sqrt p+1)D}{\sqrt n}\Big]\Big),
   \]
   with \(D=D_{\rm path}+\deg\) budget for \(H\), for fixed-\(C=\{0\}\)
   equality. This is vacuous for large \(n\) (already \(\ge1\) on toys).
   A sharper bound would need cancellation in the mixed sums
   \(\sum_k e_n(\xi k^2-\eta k)e_p(g(P_k))\), or direct incidence
   bounds for \(k^2=H(P_k)\); neither is proved here. Factored linear
   equations reduce to the union bound; genuinely degree-\(\ge2\)
   equations are **open**.
   Toy check (`2E`, `E11_13`): \(Q(k)=k^2\bmod13\), \(H=\widetilde x\),
   exact solutions among \(k=1,\dots,12\): none; \(\ell^1\) of the
   \(k\)-chirp is \(3.6056=\sqrt{13}\) (recon error \(4.0\times10^{-15}\));
   lift \(\ell^1=1.7166\le B\); exact vs expanded \(T\) error
   \(1.5\times10^{-14}\); crude bound \(13.535\ge1\) (vacuous). Factored
   \((k-\widetilde x)(k-\widetilde y)=0\) gives 2 roots and matches the
   \(J=2\) union bound.

---

## 4. Remaining model gap and what new mathematics is needed

### 4.1 What is now proved vs open

**Proved rigorously (unconditional on random-label hypotheses):**
* baseline linear-lift/fixed-residual bound (previous audit);
* equal-prime rational residual with \(D=D_{\rm path}+\deg_\infty g\);
* multiple \(J\) lift-linear sets with explicit \(J\) factors and coalescing;
* variable non-affine candidate lists with union-bound \(M\)-factor;
* arbitrary coordinate/lift-value centres and arbitrary univariate lift
  functions with the explicit \(\sqrt n\)/\(\sqrt p\) weakening;
* exact model-algorithm counterexamples to constant-success exclusion for
  deep trees (\(h\asymp\log n\)) and growing degree (\(D=\Theta(n)\)) in the
  original model (the baseline inequality stays trivially true; the
  consequence fails).

**Open / outside proved scope:**
* any candidate generation whose Fourier \(\ell^1\) cost is super-logarithmic
  and not paid by \(\sqrt p\) but still nontrivial (e.g., structured
  nonlinear functions with \(\ell^1\) between \(n^{o(1)}\) and \(\sqrt p\));
* retaining the \(\sqrt M\) saving for genuinely \(P\)-dependent non-affine
  candidate sets;
* nonlinear-in-\(k\) constraints and low-degree equations in
  \(\mathbb Z_n\times E\);
* arbitrary arithmetic circuits, unbounded degree/depth, preprocessing,
  description size, evaluation cost.

### 4.2 Gap A: nonlinear candidate generation and mixed-modulus sums

The baseline proof needs each leaf phase to have F_p additive Fourier
\(\ell^1\) cost \(n^{o(1)}\) (e.g. \((\ln p)^r\)) so that
\(L B^h\Lambda\sqrt p\sqrt M/n\) remains \(n^{-1/6+o(1)}\) at
\(M=n^{2/3}\). Linear lifts achieve this by the geometric-series lemma.
Generic nonlinear functions of canonical lifts do not: Parseval only gives
\(\sqrt p\), and the quadratic chirp \(e_n(a\widetilde{u^2})\) has
\(\ell^1/\sqrt p\approx0.90\) in the toys, exceeding \(B\) once \(p=503\).
New mathematics needed:
* Uniform bounds (or lower bounds) for the incomplete **mixed-modulus**
  exponential sums
  \[
  \sum_{u=0}^{p-1} e_n\big(a\,h(u)-\beta u\big)
  \quad\text{for structured }h:\{0,\dots,p-1\}\to\mathbb Z_n,
  \]
  where \(e_n\) has modulus \(n\) and \(e_p\) has modulus \(p\); carries/
  floors from \(\bmod n\) vs \(\bmod p\) destroy finite-field algebraic
  degree bounds. One would need either cancellation giving \(\ell^1=n^{o(1)}\)
  for a rich class of small-description \(h\), or a lower bound showing
  \(\ell^1\gg n^{o(1)}\) (a barrier).
* If only bounds of the form \(\Lambda\approx\sqrt p\) are available, the
  method is provably stuck at non-decaying/exponent \(+1/3\) main terms;
  no further rearrangement of Cauchy–Schwarz/Parseval inside the same
  proof can remove the \(\sqrt p\) unless the phase expansion itself
  improves.
* Any Fourier expansion of an arbitrary function of lifted values faces the
  Parseval upper bound \(\ell^1\le\sqrt n\) and can be attained by lookup
  tables; without a **description-complexity measure** on the leaf rule,
  there is no meaningful statement (the lookup \(S(P_k)=\{k\}\) breaks any
  candidate-probability upper bound). This is not an assumption about
  random labels; it is a missing model axiom.

### 4.3 Gap B: coordinate-dependent sets and the lost \(\sqrt M\) saving

For a fixed residual set, Parseval gives \(\sum_\xi|W(\xi)|^2=n|C|\) and
Cauchy–Schwarz gives the \(\sqrt M\) factor. For a \(P\)-dependent set
\(\mathcal S(P)\):
* if it is a single fixed-shape shift \(H(P)+C\), \(W\) factors and
  \(\sqrt M\) survives, but arbitrary \(H\) pays \(\sqrt p\) (Prop. C/L);
* if it is a list/union of \(M\) different centers, the union bound pays
  \(M\) instead of \(\sqrt M\). At \(M=n^{2/3}\) this changes the main
  exponent from \(1/2+1/3-1=-1/6\) to \(1/2+2/3-1=+1/6\) (vacuous), and it
  decays only for \(M\le n^{1/2-\delta}\).
New mathematics needed: a joint orthogonality/incidence estimate for
\[
\sum_{\xi\ne0}\sum_k g_\ell(k)e_n(\xi k)
 \sum_{a\in\mathcal S(P_k)}e_n(-\xi a)
\]
that exploits structure of the \(P\)-dependent set family to recover a
\(\sqrt M\)-type saving; or a genuine lower-bound counterexample family of
small description whose candidate sets align with \(e_n(\xi k)\) to beat
the union bound. Assuming that for each \(P\) the set behaves like a random
independent \(M\)-subset would make the bound true but is exactly the kind
of unproved random-label/independence assumption we refuse to use. Proving
such pseudorandomness for coordinate-derived sets is essentially the open
problem (and would be an anti-concentration theorem about coordinates vs
scalar indices).

### 4.4 Gap C: nonlinear constraints in the scalar \(k\)

The baseline uses only the linear characters \(P_k\mapsto e_n(\xi k)\).
Equations such as \(k^d=H(P_k)\) or candidate roots of degree-\(\ge2\)
polynomials in \(k\) introduce \(e_n(\xi Q(k))\) with nonlinear \(Q\). The
Fourier \(\ell^1\) cost in \(k\) is \(\sqrt n\) (Gauss sums are of size
\(\sqrt n\)), which already makes the crude bound vacuous. Needed:
* mixed sums
  \(\sum_{k\in\mathbb Z_n}e_n(\xi Q(k)-\eta k)e_p(g(P_k))\),
  or incidence/point-counting bounds for algebraic conditions
  \(Q(k)=\widetilde{g(P_k)}\) over \(\mathbb Z_n\times E(\mathbb F_p)\);
* no current tool (KS, Weil, additive energy) gives a power saving here.
The toy \(k^2=\widetilde x(P_k)\) (`2E`) is consistent with only 0
solutions, but that is a finite observation, not a theorem.

### 4.5 Gap D: arbitrary arithmetic circuits, growing degree/depth, preprocessing

Idea 17/18 ask about bounded-depth arithmetic circuits and advice. The
adaptive-comparison theorem charges none of:
* rational-function degree beyond \(D\) (grows under composition/
  multiplication; degree can be exponential in circuit depth or \(\Theta(n)\)
  by interpolation, as Sec. 2.4 shows);
* evaluation cost, circuit/description size, number of thresholds, or
  precomputed tables (the deep-tree example needs sorted orbit thresholds);
* mod-\(n\) arithmetic, floors/carries, bit extraction, or candidate
  generation that is not a fixed finite-dimensional lift-linear map;
* non-uniform advice or verification (free selection of the correct
  candidate already gives a free verification-like step only after the
  candidate is generated; generating it can encode the discrete log).
An arbitrary arithmetic circuit of size \(s\) over \(\mathbb F_p\) applied
to coordinates produces rational functions of degree at most \(2^{O(s)}\),
and mixed operations with \(\mathbb Z_n\) produce arbitrary functions on
\(H\) with no bounded Fourier \(\ell^1\). To extend the lower bound to such
circuits one needs either:
* algebraic-degree/rank lower bounds plus a complexity-respecting model
  that charges description/evaluation/preprocessing, and then a
  parameter-restricted Fourier argument (essentially an arithmetic-circuit
  lower bound for scalar extraction/discrete log), or
* a new non-Fourier method (e.g. incidence/communication/decision-tree
  lower bounds) that does not pass through \(\ell^1\) expansions.
Such lower bounds are far beyond current techniques and would imply major
ECDLP/arithmetic-complexity consequences; we do not claim them. The only
rigorous statements available are the model counterexamples showing that
without charging complexity/degree/depth the claimed exclusion is false or
vacuous.

### 4.6 Stopping rule and nonclaims

We stop extension attempts at precisely the points where progress would
require:
1. assuming the labels \(k\) (or the residual/candidate map) are independent
   or random with respect to coordinates—e.g. assuming \(h(\widetilde x_k)\)
   is pseudorandom—so that a Fourier \(\ell^1\) average or anti-concentration
   holds; or
2. an unproved equivalence between the target and the candidate rule
   (assuming the generated set contains \(k\) with probability bounded by
   \(M/n\)), or a hidden coordinate-to-scalar lookup/advice table; or
3. new mixed-modulus exponential-sum/incidence/circuit lower bounds not
   implied by Kohel–Shparlinski or elementary Fourier analysis.

No step in the proved extensions uses such assumptions. None of the toy
lookup constructions is an algorithm; the deep-tree and interpolation
constructions are legitimate **model** algorithms but are just
orbit-enumeration/interpolation representations with \(L=\Theta(n)\) or
\(D=\Theta(n)\), not ECDLP speedups. No \(O(n^{1/3})\) algorithm, ECDLP
claim, or publication-novelty claim is made.

---

## 5. Toy verification summary (`adaptive_bound_extensions_toy.py`)

All checks are deterministic, standard-library only, and complete in
**0.475 s**. Exact finite identities on tiny objects verify algebra and
Fourier/inequality components; they do not prove the general propositions
(the proofs are in Sec. 3 and the previous audit).

* **Fixtures:** `E11_13` (\(p=11,n=13\)), `E13_13_eq` (\(p=n=13\),
  \(a=1,b=6,G=(2,4)\)), `E23_19_19` (\(p=23,n=19,a=1,b=19,G=(2,11)\)):
  prime order, orbit size \(n\), and \(p=n\) / \(p>n\) / \(p<n\) cases.
* **1A carry:** 10/12 mismatches for \(\widetilde x\widetilde y\) vs lift of
  \(xy\bmod p\), 8/12 for \(\widetilde x^2\); pure \(7\cdot8\) example.
* **1B chirp \(\ell^1\):** table in Sec. 2.1; linear max \(\ell^1\le B\);
  chirp \(\ell^1\le\sqrt p\), ratio to \(\sqrt p\in[0.9001,0.9410]\),
  exceeds \(B\) for \(p=503,1009\).
* **1C model collapse:** lookup \(S(P_k)=\{k\}\) success 13/13 vs
  \(1/n=0.07692\); \(x\)-lookup \(S=\{h(\widetilde x),n-h(\widetilde x)\}\)
  success 12/13; hypothetical \(B\)-model RHS \(0.17903<1\) at
  \(p=n=10^6\) (arithmetic only).
* **2A equal-prime rational:** `E13_13_eq`, \(g=x^2\), \(D=4\), \(M=2\),
  success 6/13, \(\max|T|=6.2848\le32.8444\); \(h=1\) interval
  \(\widetilde x\le4\), \(D=6\), success 6/13,
  \(\max|T_\ell|=4.2338\le49.2666\).
* **2B univariate \(h(u)=u^2\bmod13\):** \(\ell^1=3.1210\le\sqrt{11}\);
  exact vs expanded \(T\) error \(9.0\times10^{-15}\);
  \(|T|=5.1345\le50.6332\).
* **2C \(H=\widetilde x\widetilde y\bmod13\):** \(\mathbb F_p^2\) Fourier
  \(\ell^1=3.0671\le\sqrt{13}\); exact vs expanded \(T\) error
  \(1.3\times10^{-14}\); \(|T|=2.6439\le137.6104\).
* **2D multisets/lists:** \(J=2\) sets \(\{\widetilde x\},\{\widetilde y\}\),
  per-set bounds \((134.281,201.421)\), success 2/12, J-union RHS 31.526;
  coalesced \(x+\{0,1\}\) RHS 14.916; variable list union RHS 31.526.
* **2E \(Q(k)=k^2=\widetilde x\):** 0 solutions on \(k=1..12\);
  \(k\)-chirp \(\ell^1=3.6056=\sqrt{13}\); lift \(\ell^1=1.7166\le B\);
  exact vs expanded \(T\) error \(1.5\times10^{-14}\); crude bound 13.535
  (\(\ge1\)); factored equation gives 2 roots.
* **2F deep tree:** `E11_13`, 6 \(x\)-values, \(h=3,L=8,D=6,M=2,r=0\),
  success 12/13; baseline RHS 27127.4 (\(\ge1\)).
* **2G interpolation:** `E23_19_19`, basis dim 20 for \(m=20\),
  interpolates 18 values, actual pole degree \(D=19<23\), success 18/19;
  baseline RHS 109.84 (\(\ge1\)).
* **2H exponents:** baseline \(-1/6\); \(J\)-union \(\alpha-1/6\);
  variable list \(\beta-1/2\) (zero at \(\beta=1/2\), \(+1/6\) at
  \(\beta=2/3\)); arbitrary nonlinear/coordinate \(\beta/2\) (zero at
  \(\beta=0\), \(+1/3\) at \(\beta=2/3\)); deep tree
  \(LD/n\sim2h\to\infty\); interpolation \(LD/n>1\).

The script prints `ALL CHECKS PASSED. Deterministic runtime: 0.475 s`.

---

## 6. Bottom line

* The baseline inequality extends rigorously to: equal-prime rational
  residuals (no loss), \(J\) multiple lift-linear sets (factor \(J\), with
  coalescing improvement), variable non-affine lists of bounded-complexity
  lifted/rational candidates (factor \(M\) instead of \(\sqrt M\)), and
  arbitrary coordinate/lifted-value functions with an explicit
  \(\sqrt n\)/\(\sqrt p\) loss.
* The specific \(B^{h+r}\) bound **does not** extend to nonlinear
  combinations of lifts for \(p\ne n\): the canonical-lift \(\ell^1\) lemma is
  false for nonlinear phases (generic \(\ell^1\asymp\sqrt p\); quadratic
  chirp verified), and arbitrary coordinate-dependent/univariate lookup
  generation makes the model-level bound false unless complexity is charged.
* Deep trees of degree-2 \(x\)-comparisons and degree-\(\Theta(n)\)
  interpolation residual functions achieve success \(1-O(1/n)\) inside the
  original model, so the hypotheses \(h=o(\log n/\log\log n)\),
  \(D=n^{o(1)}\), \(LDB^{h+r}=n^{o(1)}\) are genuinely necessary for the
  \(n^{-1/6}\) consequence (the printed inequality itself stays trivially
  true when RHS \(\ge1\)).
* The remaining gap is a precise list of missing mathematics: mixed-modulus
  exponential-sum/\(\ell^1\) bounds for structured nonlinear candidate
  generators, a \(\sqrt M\)-saving or incidence estimate for \(P\)-dependent
  sets, character sums for nonlinear-in-\(k\) equations, and a
  complexity-charged arithmetic-circuit lower bound. We stop rather than
  assume random labels or equivalence to the target. No
  \(O(n^{1/3})\)/ECDLP claim is made.

## Audit note (`ADAPTIVE_BOUND_EXTENSIONS_AUDIT.md`, conclusions stand with repairs)

Rerun0.520-0.528s vs.475 identical output; verified chirp l1=20.1978>B=16.4412
p503,l1/sqrtp=.9006; carry mismatches10/12,8/12; Parseval/factorization loss,J
factor/JM/n,coalescing sqrt(JM); lookup S(Pk)={k},x-lookup12/13,deep tree RHS
27127.4,interp D19 success18/19 RHS109.84; rigorous extensions equal-prime
Lambda1,J-set,variable-list cutoff M<=n^(1/2-delta),arbitrary-coordinate sqrt n/
univariate sqrt p; baseline trivial when RHS>=1. Corrections:
1. Lemma proof steps1-2 bound exception union by Dmax instead of D_bad; repair add
   D_bad or per-set union (overcount absorbed), boxed formulas stand.
2. Counterexample S={h(x),n-h(x)},M2 not single-shift H+C fixed C; two-singleton
   union RHS~.253 not.17903. Simpler lookup S={h(x)},M1 succeeds~1/2 vs RHS~.127;
   conclusion stronger.
3. N=10^6 not prime though p=n=N requires prime; use1,000,003 same RHS.17903.
4. "Chirp Theta(sqrt p)"/"product not O(log^2 p)" empirical/unproved; finite p503
   counterexample to B^r solid; carry check not rule out all bounded-degree interp.
5. Crude nonlinear-in-k bound omits LD/n trivial n>=2 lift-linear setting.
6. Deep-tree LD/n=Theta(h) not~2h; "necessity" proves those regimes break
   consequence; interp D=n=p violates D<p; output UTF-16LE; lookup check tautology.
No O(n^(1/3))/ECDLP claim.
