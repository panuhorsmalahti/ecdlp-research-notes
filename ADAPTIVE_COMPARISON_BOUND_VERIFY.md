# Verification audit: dense coordinate access with adaptive comparisons

**Files delivered:** `ADAPTIVE_COMPARISON_BOUND_VERIFY.md` (this audit),
`adaptive_comparison_verify.py`, `adaptive_comparison_verify_output.txt`.
No existing workspace file was modified. The deterministic script runs in
about 1.6 s on this machine.

## 0. Verdict

**The inequality is correct (proved) within a precise formalization of the
stated restricted model, but Sec. 2 of `CODEX_NEXT_IDEAS_8.md` is incomplete
and needs several explicit hypotheses/clarifications.** More precisely:

* Under the natural formalization given in Sec. 1 below, the bound
  \[
  P_{\mathrm{success}}\le
  \frac{M}{n}+\frac{LD}{n}+
  \frac{L(2\sqrt p+1)\,D\,B^{h+r}\sqrt M}{n},
  \qquad B=4+2\log p,\quad L=2^h,
  \]
  is valid. No missing factor, wrong exponent, or false step was found in the
  reconstructed proof.
* The advisory supplies only the statement and a one-sentence proof sketch;
  the sentence “The full derivation is in the advisory” is inaccurate (the
  advisory has no derivation). The derivation below reconstructs and checks
  every step.
* The consequence as printed omits the necessary relation \(p=n^{1+o(1)}\)
  (equivalently \(\sqrt p=n^{1/2+o(1)}\)). It is automatic when
  \(\#E(\mathbb F_p)=n\) is prime, by Hasse, but not automatic if \(n\) is
  merely the order of a proper subgroup. With that hypothesis added, the
  algebra and the \(n^{-1/6+o(1)}\) conclusion are correct.
* The notation \(D\) must be defined as the maximum over root-to-leaf paths of
  the **sum** of \(\deg_\infty\) of all rational functions on that path,
  including the lifted output terms, and one needs \(D<p\) for the clean
  Kohel–Shparlinski application. The output model must be formalized as a fixed
  affine combination over \(\mathbb F_n\) of canonical lifts plus a fixed
  residual candidate set at each leaf.
* \(\log\) is the natural logarithm in \(B=4+2\log p\). The per-factor
  Fourier \(\ell^1\) bounds are \(2+\log p\) for intervals/complements and
  \(3+2\log p\) for canonical-lift factors (\(1\) when \(p=n\)); hence
  \(B^{h+r}\) is justified and no \(p\)-dependent factor such as
  \((2p+1)^{h+r}\) occurs. The factor \(2\sqrt p+1\) comes from the
  Kohel–Shparlinski \(2D\sqrt p\) estimate plus at most \(D\) exceptional
  path-pole terms.

The proposition is **not** conditional on an unproved conjecture: Kohel–
Shparlinski is a proved estimate, and the remaining steps are elementary
Fourier analysis. It is conditional only on the explicit model/hypotheses
below. No \(O(n^{1/3})\) or ECDLP claim is made, and novelty is not asserted.

---

## 1. Precise model and corrected proposition

Let \(p\) be a prime, \(E/\mathbb F_p\) an elliptic curve (smooth projective;
short Weierstrass suffices in practice), \(G\in E(\mathbb F_p)\) a point of
prime order \(n\ge 2\), \(H=\langle G\rangle\), and for \(k\in\mathbb Z_n\)
write \(P_k=[k]G\). The target scalar \(k\) is uniform in \(\mathbb Z_n\).
For a rational function \(f\in\mathbb F_p(E)\), write
\(\deg_\infty(f)=\sum_Q \max(0,-\operatorname{ord}_Q f)\) for its total pole
degree (the degree of the map \(E\to \mathbb P^1\) for nonconstant \(f\));
for a constant function the pole degree is \(0\). Write \(\widetilde{x}\in\{0,\dots,p-1\}\subset\mathbb Z_n\)
for the canonical representative/lift of \(x\in\mathbb F_p\).

**Formalized model (deterministic; randomized handled in Sec. 4.4).**

1. The algorithm has a binary decision tree of depth \(h\), with
   \(L_{\mathrm{act}}\le 2^h\) leaves (pad to a full binary tree of depth \(h\)
   and \(L=2^h\) leaves using dummy constant comparisons of pole degree \(0\);
   this does not decrease the bound). Each internal node \(v\) tests whether
   the canonical representative \(\widetilde{f_v(P)}\) of a public rational
   function \(f_v\in\mathbb F_p(E)\) lies in a fixed interval of
   \(\{0,\dots,p-1\}\) (equivalently branches between an interval and its
   complement; any binary comparison of canonical representatives is of this
   form after choosing the outcome intervals).
2. At each leaf \(\ell\) of the path, the algorithm outputs a candidate set
   \[
   \mathcal S_\ell(P)=
   \left\{
   c_{\ell,0}
   +\sum_{j=1}^{r_\ell} c_{\ell,j}\,\widetilde{f_{\ell,j}(P)}
   +a \pmod n \;:\; a\in C_\ell
   \right\}\subset \mathbb Z_n,
   \]
   where \(C_\ell\subset\mathbb Z_n\) is a fixed residual candidate set
   independent of \(P\) (and of \(k\)), \(|C_\ell|\le M\), \(0\le r_\ell\le r\),
   \(c_{\ell,j}\in\mathbb Z_n\) are fixed coefficients, and
   \(f_{\ell,j}\in\mathbb F_p(E)\) are public rational functions. Output
   means that the correct target \(k\) is selected for free whenever
   \(k\in\mathcal S_\ell(P)\).
3. Define
   \[
   D=\max_{\ell}\left(
   \sum_{v\in\operatorname{path}(\ell)}\deg_\infty(f_v)
   +\sum_{j=1}^{r_\ell}\deg_\infty(f_{\ell,j})
   \right),\qquad D<p.
   \]
   (If \(D\) were defined only over comparison functions, one should instead
   use \(D_{\mathrm{test}}+D_{\mathrm{out}}\), where
   \(D_{\mathrm{out}}=\max_\ell\sum_j\deg_\infty(f_{\ell,j})\).)

**Corrected proposition.** Under these hypotheses, for uniform
\(k\in\mathbb Z_n\) and \(P=P_k\),
\[
P_{\mathrm{success}}
\le \frac{M}{n}+\frac{LD}{n}
+\frac{L(2\sqrt p+1)\,D\,B^{h+r}\sqrt M}{n},
\qquad L=2^h,\quad B=4+2\log p,
\]
where \(\log\) is natural and \(D<p\). If \(p=n\) the same proof works with
the canonical-lift Fourier \(\ell^1\) bound replaced by \(1\) (so \(B\)
certainly remains valid). One may trivially cap the right side at \(1\) and
assume \(M\le n\).

**Remark on the model.** “Combine multiple lifted coordinate values using
scalar-field coefficients” is used exactly as the affine linear combination
modulo \(n\) in item 2, with fixed leaf-dependent coefficients and fixed
residual sets. Nonlinear combinations of lifts, or candidate sets chosen
using the coordinate values within a leaf (not fixed before seeing the
point), are outside this model.

---

## 2. Proof audit, step by step

### 2.1 Leaves, exceptional pole inputs, and path degree \(D\)

On a root-to-leaf path \(\ell\), let \(E_\ell\subset\mathbb Z_n\) be the set
of indices \(k\) such that at least one function \(f_v\) on the path or one
output function \(f_{\ell,j}\) has a pole at \(P_k\). A function of pole
degree \(d\) has at most \(d\) distinct poles as points of \(E(\overline
\mathbb F_p)\), and poles on \(H\) are a subset; hence
\[
|E_\ell|\le \sum_{v\in\operatorname{path}(\ell)}\deg_\infty(f_v)
+\sum_{j=1}^{r_\ell}\deg_\infty(f_{\ell,j})\le D.
\]
For \(k\notin E_\ell\), all path functions are finite, the comparison
outcomes are defined, and the product of the \(h\) path interval-outcome
indicators equals \(1\) exactly on the inputs reaching leaf \(\ell\) and
\(0\) on inputs reaching a different leaf at some earlier node. (At a node,
the two sibling outcomes are complementary subsets of \(\mathbb F_p\); for
full depth \(h\), pad shorter branches with constant tests.)

Now count inputs that are **bad**, i.e. meet a pole at some internal node
along their traversal or at the output functions of their reached leaf. The
number of such \(k\) is at most
\[
\sum_{v\text{ internal}}\deg_\infty(f_v)
+\sum_{\ell}\sum_{j=1}^{r_\ell}\deg_\infty(f_{\ell,j}).
\]
Every internal node lies on at least one root-to-leaf path; more strongly,
weighting each internal node by the number of descendant leaves, and using
\(\#\text{descendant leaves}(v)\ge 1\),
\[
\sum_v \deg_\infty(f_v)
\le \sum_\ell \sum_{v\in\operatorname{path}(\ell)}
\deg_\infty(f_v)
\le L D.
\]
Similarly the total output degree over all leaves is at most
\(\sum_\ell\sum_j\deg_\infty(f_{\ell,j})\le L D\), but the two quantities
together are in fact bounded by
\(\sum_\ell\big(\sum_{v\in\operatorname{path}(\ell)}\deg_\infty(f_v)
+\sum_j\deg_\infty(f_{\ell,j})\big)\le LD\), because
\(\sum_v \deg_\infty(f_v)
\le\sum_\ell\sum_{v\in\operatorname{path}(\ell)}\deg_\infty(f_v)\).
Thus
\[
\#\{\text{bad }k\}\le L D.
\]
These inputs contribute at most \(LD/n\) to \(P_{\mathrm{success}}\); this is
the second term. (No claim is made that the algorithm cannot succeed on bad
inputs; they are simply counted separately.)

### 2.2 Fourier lemmas on \(\mathbb F_p\)

We use the additive characters \(e_p(x)=e^{2\pi i x/p}\). For
\(x\in\mathbb F_p\), identify \(x\) with its canonical integer
\(0,\dots,p-1\) when defining intervals and lifts.

**Interval lemma.** Let \(I=[\ell,u]\subset\{0,\dots,p-1\}\subset\mathbb F_p\)
be an interval, and let \(f_I(x)=1_I(x)\) (or its complement
\(1-f_I(x)\)). Then
\[
f_I(x)=\sum_{\alpha\in\mathbb F_p} \widehat f_I(\alpha)e_p(\alpha x),
\qquad
\widehat f_I(\alpha)=\frac1p\sum_{x\in I}e_p(-\alpha x),
\]
and, with \(\log\) natural,
\[
\sum_{\alpha\in\mathbb F_p}|\widehat f_I(\alpha)|\le 2+\log p.
\]
*Check.* For \(\alpha=0\), \(|\widehat f_I(0)|=|I|/p\le 1\). For
\(\alpha\ne0\), the finite geometric series gives
\[
|\widehat f_I(\alpha)|
\le \frac1p\min\left(|I|,\frac{2}{|1-e_p(-\alpha)|}\right)
\le \min\left(1,\frac{1}{p\sin(\pi \alpha/p)}\right)
\le \min\left(1,\frac{1}{2\alpha}\right)
\]
for \(1\le\alpha\le(p-1)/2\), using \(\sin(\pi\alpha/p)\ge 2\alpha/p\);
pairing \(\alpha\) and \(p-\alpha\) yields
\[
|\widehat f_I(0)|+\sum_{\alpha\ne0}|\widehat f_I(\alpha)|
\le 1+H_{(p-1)/2}
\le 2+\log p,
\]
since \(H_m\le 1+\log m\le 1+\log p\). For the complement, the coefficients
are \(\delta_{\alpha0}-\widehat f_I(\alpha)\); its \(\ell^1\) norm is at most
\(1+\sum_{\alpha\ne0}|\widehat f_I(\alpha)|\le 2+\log p\). For \(p=2\) the
same bound is immediate. Constants have \(\ell^1\) norm \(1\).

**Canonical-lift lemma.** Fix a nonzero \(a\in\mathbb Z_n\) and consider
\[
\varphi_a(x)=e_n(a\,\widetilde{x})=e^{2\pi i a x/n},
\qquad x=0,1,\dots,p-1,\quad x\in\mathbb F_p .
\]
It has the additive Fourier expansion
\[
\varphi_a(x)=\sum_{\beta\in\mathbb F_p}
\widehat\varphi_a(\beta)e_p(\beta x),\qquad
\widehat\varphi_a(\beta)=\frac1p\sum_{x=0}^{p-1}e^{2\pi i x(a/n-\beta/p)}.
\]
If \(p=n\), then \(e_n(a\widetilde x)=e_p(a x)\) is a single additive
character, so only one coefficient is nonzero and the \(\ell^1\) norm is
\(1\). If \(p\ne n\) (both prime), \(a/n-\beta/p\notin\mathbb Z\) for every
\(\beta\), and
\[
\ell^1(\widehat\varphi_a):=\sum_\beta|\widehat\varphi_a(\beta)|
\le 3+2\log p <B .
\]
*Check.* Let \(u=ap/n\in(0,p)\). Since \(p\nmid n\), \(u\notin\mathbb Z\);
the distance of \(u\) to the nearest integer is \(\delta\ge 1/n\) and
\(\delta\le 1/2\). For each \(\beta\in\{0,\dots,p-1\}\) let
\(d_\beta=\operatorname{dist}(u,\beta+p\mathbb Z)\in[0,p/2]\). Then
\[
|\widehat\varphi_a(\beta)|
\le \min\left(1,\frac{1}{p\sin(\pi d_\beta/p)}\right)
\le \min\left(1,\frac{1}{2d_\beta}\right),
\]
using \(\sin(\pi d/p)\ge 2d/p\) for \(0\le d\le p/2\). The nearest grid
point contributes at most \(1\); after ordering the remaining \(p-1\) grid
points by distance to \(u\) modulo \(p\), there are at most two at each
distance \(k\pm\delta\) for \(k\ge1\), with
\(k-\delta\ge k-\frac12\), so the sum is at most
\[
1+2\sum_{k=1}^{\lfloor p/2\rfloor}\frac1{2k-1}
\le 1+2(1+\log p)=3+2\log p<4+2\log p=B.
\]
(Here \(\sum_{k=1}^{m}1/(2k-1)\le H_{2m}\le 1+\log(2m)\le1+\log p\) for
\(m\le p/2\); the same crude bound gives the displayed strict inequality.)
If \(a=0\pmod n\), \(\varphi_a\equiv1\) has \(\ell^1\) norm \(1\).

Thus both interval/complement factors and canonical-lift exponential factors
have coefficient \(\ell^1\) norm at most \(B=4+2\log p\). A product of \(h\)
interval factors and \(r\) lift factors has coefficient \(\ell^1\) norm at
most \(B^{h+r}\). This is the precise justification of \(B^{h+r}\) and shows
that no factor \(2p+1\) per comparison/lift is needed. The relevant Fourier
sums are over \(\mathbb F_p\) (one frequency per factor), and the coefficient
decay in the frequency gives an \(O(\log p)\) \(\ell^1\) rather than a factor
of \(p\).

### 2.3 Residual output and zero-frequency term \(M/n\)

Fix a leaf \(\ell\). For \(k\in A_\ell^0:=\{k\notin E_\ell:\ k\text{ reaches }\ell\}\),
define the residual in \(\mathbb Z_n\)
\[
R_\ell(k)\equiv
k-c_{\ell,0}-\sum_{j=1}^{r_\ell}c_{\ell,j}\widetilde{f_{\ell,j}(P_k)}
\pmod n .
\]
Then the algorithm succeeds at leaf \(\ell\) (on a good input) iff
\(R_\ell(k)\in C_\ell\). By Fourier inversion on \(\mathbb Z_n\), writing
\(\omega=e_n\), for every \(r\in\mathbb Z_n\),
\[
1_{r\in C_\ell}
=\frac1n\sum_{\xi\in\mathbb Z_n}
\left(\sum_{a\in C_\ell}e_n(-\xi a)\right)e_n(\xi r).
\]
Define
\[
W_\ell(\xi)=\sum_{a\in C_\ell}e_n(-\xi a),
\qquad
T_\ell(\xi)=\sum_{k\in A_\ell^0} e_n(\xi R_\ell(k)).
\]
Then the number \(S_\ell^0\) of good inputs reaching \(\ell\) on which the
algorithm succeeds satisfies
\[
S_\ell^0=\frac1n\sum_{\xi\in\mathbb Z_n} W_\ell(\xi)T_\ell(\xi).
\]
For \(\xi=0\), \(W_\ell(0)=|C_\ell|\le M\) and
\(T_\ell(0)=|A_\ell^0|\), so the zero-frequency contribution is
\((1/n)|C_\ell||A_\ell^0|\). Summing over leaves and using that the good
sets \(A_\ell^0\) partition the good inputs,
\[
\frac1n\sum_\ell |C_\ell||A_\ell^0|
\le \frac{M}{n}\sum_\ell |A_\ell^0|
\le M.
\]
After dividing the total successful-input count by \(n\), this becomes
\(M/n\). This is the first term. Notice it is \(M/n\), not \(LM/n\):
summing the leaf sizes coalesces the partition (\(\sum_\ell|A_\ell^0|\le n\)).
The free selection of the correct member of \(C_\ell\) is already modeled by
the indicator \(1_{R_\ell(k)\in C_\ell}\); no additional term or restriction
is needed.

### 2.4 Nonzero frequencies and the Kohel–Shparlinski step

Fix \(\xi\in\mathbb Z_n\setminus\{0\}\) and a leaf \(\ell\). On
\(k\notin E_\ell\), let \(g_\ell(k)\) be the product of the \(h\) path
interval-outcome indicators (each is \(1_{I_v}(f_v(P_k))\) or its
complement). Then
\[
T_\ell(\xi)
=\sum_{k\notin E_\ell} g_\ell(k)\,
e_n(\xi k)\,e_n(-\xi c_{\ell,0})\,
\prod_{j=1}^{r_\ell}e_n\!\left(-\xi c_{\ell,j}\,
\widetilde{f_{\ell,j}(P_k)}\right).
\]
For each path comparison factor, expand its interval/complement indicator by
the interval lemma. For each output lifted factor, if
\(\xi c_{\ell,j}\not\equiv0\pmod n\), expand
\(x\mapsto e_n(-\xi c_{\ell,j}\widetilde x)\) by the canonical-lift lemma; if
\(\xi c_{\ell,j}\equiv0\pmod n\), the factor is identically \(1\), which has
the single zero-frequency coefficient and \(\ell^1\) norm \(1\). Multiplying
the finite expansions gives
\[
T_\ell(\xi)=e_n(-\xi c_{\ell,0})
\sum_{\boldsymbol\alpha}\Gamma_{\ell,\xi}(\boldsymbol\alpha)
\sum_{k\notin E_\ell} e_n(\xi k)\,
e_p\!\left(g_{\boldsymbol\alpha}(P_k)\right),
\]
where \(\boldsymbol\alpha\) runs over at most \(p^{h+r_\ell}\) frequency
tuples, \(\sum_{\boldsymbol\alpha}|\Gamma_{\ell,\xi}(\boldsymbol\alpha)|
\le B^{h+r}\), and
\[
g_{\boldsymbol\alpha}
=\sum_{v\in\operatorname{path}(\ell)}\alpha_v f_v
+\sum_{j=1}^{r_\ell}\beta_j f_{\ell,j}\in\mathbb F_p(E),
\]
with pole degree
\[
\deg_\infty(g_{\boldsymbol\alpha})\le
\sum_v\deg_\infty(f_v)+\sum_j\deg_\infty(f_{\ell,j})\le D<p .
\]
(Here \(\alpha_v,\beta_j\in\mathbb F_p\).)

Now apply the elliptic character-sum estimate. **Kohel–Shparlinski
(ANTS 2000, Theorem 1/Corollary 1):** for a nonconstant non-degenerate
rational function \(g\in\mathbb F_p(E)\) of degree \(d=\deg_\infty(g)\),
any subgroup \(H\subseteq E(\mathbb F_p)\), any group character \(\omega\) of
\(H\), and any nontrivial additive character \(\psi\) of \(\mathbb F_p\),
\[
\left|\sum_{\substack{P\in H\\ g(P)\ne\infty}}
\omega(P)\psi(g(P))\right|\le 2d\sqrt p.
\]
Here \(H=\langle G\rangle\) is cyclic of order \(n\), and for
\(\xi\ne0\) the character \(\omega(P_k)=e_n(\xi k)\) is a nontrivial
character of \(H\) (and \(\psi(x)=e_p(x)\) is nontrivial). Thus the
**nonconstant** \(g_{\boldsymbol\alpha}\) case gives, over all \(P_k\) where
\(g_{\boldsymbol\alpha}\) is finite,
\[
\left|\sum_{\substack{k\in\mathbb Z_n\\ g_{\boldsymbol\alpha}(P_k)\ne\infty}}
e_n(\xi k)e_p(g_{\boldsymbol\alpha}(P_k))\right|
\le 2D\sqrt p.
\]

**Non-degeneracy from \(D<p\).** The Kohel–Shparlinski additive estimate is
stated for non-degenerate \(g\), i.e. \(g\ne h^p-h\) over
\(\overline{\mathbb F}_p(E)\). If a nonconstant \(g=h^p-h\), at a pole of
\(h\) of order \(m\ge1\), \(h^p\) has pole order \(pm\) and \(h\) has pole
order \(m<pm\), so \(g\) has pole order \(pm\) there; hence
\(\deg_\infty(g)\ge p\). Therefore \(\deg_\infty(g)\le D<p\) forces every
nonconstant linear combination \(g_{\boldsymbol\alpha}\) to be
non-degenerate. This is the clean role of \(D<p\).

**Constant combinations.** If \(g_{\boldsymbol\alpha}\equiv c\) is constant
(including \(c=0\)), Kohel–Shparlinski is not applied. For the full sum over
\(k\in\mathbb Z_n\),
\[
\sum_{k=0}^{n-1}e_n(\xi k)e_p(c)=e_p(c)\sum_{k=0}^{n-1}e_n(\xi k)=0
\qquad(\xi\ne0).
\]

**Pole removal / exceptional points, giving \(2\sqrt p+1\).** For
\(k\notin E_\ell\), every individual path/output function is finite, so
\(g_{\boldsymbol\alpha}(P_k)\) is finite and all poles of
\(g_{\boldsymbol\alpha}\) lie in \(E_\ell\). Comparing the restricted sum
over \(k\notin E_\ell\) with the full Kohel–Shparlinski sum over
\(k\in\mathbb Z_n\) with \(g_{\boldsymbol\alpha}(P_k)\) finite:

* If \(g_{\boldsymbol\alpha}\) is nonconstant, the difference involves only
  \(k\in E_\ell\) where \(g_{\boldsymbol\alpha}\) happens to be finite, so
  its absolute value is at most \(2D\sqrt p+|E_\ell|
  \le 2D\sqrt p+D=(2\sqrt p+1)D\).
* If \(g_{\boldsymbol\alpha}\equiv c\), the full sum is \(0\), so the
  restricted sum is minus the sum over \(E_\ell\), of magnitude
  \(\le |E_\ell|\le D\le (2\sqrt p+1)D\).

(If one prefers, the \(D\) term can be regarded as part of the
exceptional-pole bookkeeping; in any case the displayed bound with
\(2\sqrt p+1\) is valid.) Summing over all frequency tuples with their
absolute coefficient weights,
\[
|T_\ell(\xi)|\le (2\sqrt p+1)\,D\,B^{h+r_\ell}
\le (2\sqrt p+1)\,D\,B^{h+r}
=:C_{\mathrm{thm}},
\qquad \xi\ne0.
\]

**Subgroup/order check.** The sum is over \(P_k\in H=\langle G\rangle\),
with \(k\) unique modulo \(n\); if \(n\) is prime and \(\xi\not\equiv0\pmod n\),
\(\omega\) is nontrivial. If \(p=n\), the lift lemma has \(\ell^1\) norm
\(1\) (a single additive character), and the rest of the argument is
unchanged. No assumption that \(H=E(\mathbb F_p)\) is needed; the proper
subgroup version of Corollary 1 is what is used.

### 2.5 Parseval, Cauchy–Schwarz, and summing leaves

For each leaf, Parseval for the finite Fourier transform on \(\mathbb Z_n\)
gives
\[
\sum_{\xi\in\mathbb Z_n}|W_\ell(\xi)|^2=n|C_\ell|\le n M,
\]
and the uniform nonzero-frequency bound gives
\[
\sum_{\xi\ne0}|T_\ell(\xi)|^2\le (n-1)C_{\mathrm{thm}}^2\le nC_{\mathrm{thm}}^2.
\]
Therefore, by Cauchy–Schwarz,
\[
\left|\sum_{\xi\ne0}W_\ell(\xi)T_\ell(\xi)\right|
\le (nM)^{1/2}(nC_{\mathrm{thm}}^2)^{1/2}
= n\,C_{\mathrm{thm}}\sqrt M .
\]
Thus the nonzero-frequency part of \(S_\ell^0\) is at most
\(C_{\mathrm{thm}}\sqrt M\), and summing over \(L\) leaves,
\[
\sum_\ell S_\ell^0
\le M+L\,C_{\mathrm{thm}}\sqrt M
=M+L(2\sqrt p+1)D B^{h+r}\sqrt M.
\]
Adding the at most \(LD\) bad inputs and dividing by \(n\),
\[
P_{\mathrm{success}}
\le \frac{M}{n}+\frac{LD}{n}
+\frac{L(2\sqrt p+1)D B^{h+r}\sqrt M}{n}.
\]
This completes the reconstructed proof.

### 2.6 Coins, coalescing leaves, off-by-one/log factors

* **Randomized algorithms / averaging over coins.** If the algorithm also
  uses internal randomness independent of \(k\), fix any coin outcome for
  which the deterministic parameters \(h,L,D,r,M\) satisfy the model
  (replace worst-case parameters over coins by the stated bounds). Apply the
  deterministic bound conditionally on that coin string and average over
  coins. Linearity of expectation preserves the bound. No factor equal to
  the number of coin strings appears; in particular one should **not** union
  bound leaves across different coin realizations. If \(L=2^h\) is only a
  worst-case per-coin bound, conditioning is essential and suffices.
* **Coalescing/padding leaves.** Leaves partition good inputs; summing
  \(|C_\ell||A_\ell^0|/n\) gives \(M/n\) by
  \(\sum_\ell|A_\ell^0|\le n\), not \(LM/n\). If the tree is not full,
  padding with dummy degree-\(0\) comparisons only adds unreachable leaves
  and cannot decrease the bound; \(L=2^h\) is valid (using the actual number
  of leaves gives a sharper value). Pruning/merging identical leaves can only
  decrease \(L\).
* **Off-by-one / log factors.** Natural logs are used. The interval
  \(\ell^1\) bound is \(2+\log p\) and the lift \(\ell^1\) bound is
  \(3+2\log p\), both strictly below \(B=4+2\log p\) for every prime
  \(p\ge2\) (for \(p=n\), lift norm is \(1\)). There are at most \(h\)
  comparison factors and \(r\) lifted output factors per leaf, hence
  \(B^{h+r}\) with no extra \(B\) factor from constants (a constant factor
  has \(\ell^1=1\le B\)). No extra \(\log n\) factor arises from the
  \(Z_n\) Fourier inversion because it is exact with normalization \(1/n\).
  If one used a sharpened \(B\) with another log base, the constant should be
  adjusted; as written with natural log the bound is safe.
* **Candidate-set selection free.** The event “correct candidate appears” is
  exactly \(R_\ell(k)\in C_\ell\); free extraction introduces no probability
  penalty. If \(C_\ell\) has duplicates, replace it by a subset of size
  \(\le M\); the argument uses \(|C_\ell|\le M\).

---

## 3. Consequence: algebra, hypotheses, nontrivial parameters

Assume \(p=n^{1+o(1)}\) (enough: \(\sqrt p=n^{1/2+o(1)}\)) and
\[
E_0:=L D B^{h+r}=n^{o(1)},\qquad M\le n^{2/3+o(1)}.
\]
Then \(\sqrt M\le n^{1/3+o(1)}\). In the main error term,
\[
\frac{L(2\sqrt p+1)D B^{h+r}\sqrt M}{n}
\le \frac{2E_0\sqrt p\sqrt M+\text{lower-order}}{n}
=n^{o(1)}\,n^{1/2+o(1)}\,n^{1/3+o(1)}\,n^{-1}
=n^{-1/6+o(1)}.
\]
The other two terms satisfy
\[
\frac{M}{n}\le n^{-1/3+o(1)}\le n^{-1/6+o(1)},\qquad
\frac{LD}{n}\le \frac{E_0}{n}=n^{-1+o(1)}\le n^{-1/6+o(1)}.
\]
Hence
\[
P_{\mathrm{success}}\le n^{-1/6+o(1)}.
\]
The exponent arithmetic is \(1/2+1/3-1=-1/6\), and
\(-1/3\le -1/6\).

**Where \(p=n^{1+o(1)}\) comes from.** If \(E(\mathbb F_p)\) itself has prime
order \(n\), Hasse gives \(n=p+1-t\) with \(|t|\le2\sqrt p\), so
\(p=n+O(\sqrt n)=n^{1+o(1)}\). If \(n\) is only the order of a prime-order
subgroup \(H\subseteq E(\mathbb F_p)\), the data do not force
\(p=n^{1+o(1)}\) (a small subgroup may have order much smaller than
\(p\)); the bound should retain \((2\sqrt p+1)\) or assume
\(p=n^{1+o(1)}\), as in the usual cryptographic/ordinary-family setting with
small cofactor. This hypothesis is missing from Sec. 2’s “Consequence” as
printed and should be added.

**Parameter regimes and nontriviality.** For \(p=n^{1+O(1)}\),
\(\log B=\log(4+2\log p)=\Theta(\log\log n)\). Thus
\(E_0=n^{o(1)}\) is equivalent to
\[
h\log 2+\log D+(h+r)\log B=o(\log n),
\]
so in particular \(h=o(\log n/\log\log n)\), \(r=o(\log n/\log\log n)\),
\(L=2^h=n^{o(1)}\), and \(D=n^{o(1)}\) are sufficient (and \(D,p\)
conditions with \(D<p\) hold eventually when \(D=n^{o(1)}\), \(p=n^{1+o(1)}\));
one may take e.g.
\[
h=r=\left\lfloor\sqrt{\frac{\log n}{\log\log n}}\right\rfloor,\qquad
D=\left\lceil e^{\sqrt{\log n}}\right\rceil=n^{o(1)}.
\]
So the condition is not empty: it allows slowly growing adaptive depth,
slowly growing number of lifted output terms, nonconstant rational functions
of subpolynomial pole degree, dense coordinate access, and candidate sets of
size up to \(n^{2/3+o(1)}\). It rules out constant success probability for any
algorithm in this model satisfying those parameter bounds (asymptotically,
the right side tends to \(0\)), including mechanisms that would need a much
larger rational pole degree, much deeper branching, or coordinate-dependent
candidate generation outside the fixed-leaf-residual-set model.

**Limitations (outside scope).** The proof does not bound: growing rational
degree/pole degree (e.g. \(D\) polynomial or \(n^{1/3}\), where
\(E_0\,n^{1/3}\) makes the bound weak/vacuous at large \(M\)); deep branching
\(h=\Theta(\log n)\) or \(\Omega(\log n/\log\log n)\); unrestricted
coordinate-dependent candidate generation (candidate set varying within a
leaf with the rational values); nonlinear combinations of lifted coordinate
values; arbitrary arithmetic circuits/algebraic computations not represented
by fixed rational functions along a comparison tree; or computational cost,
preprocessing, parameter discovery, evaluation complexity, memory/table size,
and verification. It also does not assert novelty or any ECDLP / \(O(n^{1/3})\)
algorithmic result.

---

## 4. Finite regression checks (exact finite checks vs proof audit)

The deterministic script `adaptive_comparison_verify.py` (standard library
only) produced `adaptive_comparison_verify_output.txt` in **1.589 s** (reported
by the script; total runtime is about 1.6 s on this machine). All checks pass.
It is important to distinguish these **finite floating-point identities and
inequalities on tiny objects** from the **proof audit** in Sec. 2:

1. **Fixture sanity** (`E11_13, E13_19, E17_23, E19_23, E23_31`): all five
   have the stated \((p,a,b,n,G)\), prime order \(n=\#E(\mathbb F_p)\),
   \([n]G=O\), and orbit size \(n\); plus the proper subgroup
   \(H=\langle(2,1)\rangle\) of order \(n=3\) in \(E(\mathbb F_5)\) of order
   \(9\).
2. **Interval Fourier lemma checks** on all intervals and complements for
   \(p\le29\) and representative intervals for \(p=31,101\): reconstruction
   error \(\le8.2\times10^{-14}\); observed maximum \(\ell^1\) norm over all
   tested cases is \(2.736774\), with \(\max \ell^1/(2+\log p)=0.4433\)
   and always \(\le2+\log p<B\).
3. **Canonical-lift Fourier lemma checks** for small prime pairs
   \((p,n)=(2,3),(3,2),(5,7),(7,5),(11,13),(13,19),(17,23),(19,23),(23,31)\),
   the equal-prime case \((11,11)\), and sampled \(a\) at \((101,107)\):
   reconstruction error \(\le1.2\times10^{-13}\); maximum tested \(\ell^1\)
   is \(3.741446\), always \(\le3+2\log p<B\); for \(p=n\) the single
   character gives \(\ell^1=1\).
4. **\(Z_n\) Fourier/Parseval/Cauchy–Schwarz checks** on 52 deterministic
   \((n,C)\) pairs for \(n\in\{5,7,11,13,17,19,23,31,107\}\):
   \(\max|\sum_\xi|W(\xi)|^2-n|C||=5.5\times10^{-12}\); maximum
   reconstruction error \(3.5\times10^{-14}\); synthetic CS ratio maximum
   \(0.4612\le1\).
5. **Kohel–Shparlinski constants on tiny curves/groups**: 1,569 nonconstant
   function tests on the five fixtures plus the proper subgroup (all
   characters \(\xi\in\mathbb Z_n\), all nonzero \(\alpha\in\mathbb F_p^*\)):
   \(x\), \(y\), all 120 nonconstant linear combinations \(ux+vy\),
   \(1/(x-t)\) for every \(t\), \(x^2\), \(x^2+y\); maximum observed
   \(|S|/(2D\sqrt p)=0.718141\le1\). Constant functions were checked
   separately: \(|S(\xi=0)|=n\) (not a KS application; handled by the
   zero-frequency main term) and \(S(\xi\ne0)=0\) to floating precision
   (confirming the constant-combination handling).
6. **Exact toy decision trees/lifted outputs on \(E_{11,13}\):**
   configurations with \((h,r,M,D)=(0,0,2,0)\), \((0,1,2,2)\),
   \((1,0,2,2)\), \((1,1,2,5)\), and adaptive depth-2
   \((2,1,2,7)\). For Config D (\(h=1,r=1\), test
   \(\widetilde x\le4\), output \(c_0+c_1\widetilde y\) plus residual set),
   direct evaluation over all \(k\) and all \(\xi\in\mathbb Z_{13}\) agrees
   with the full expanded Fourier sum over all \(p^{h+r}=121\) frequency
   pairs to \(2.0\times10^{-14}\); product \(\ell^1\le B^2\)
   (ratio \(0.0559\)); \(|T_\ell(\xi)|\le C_{\mathrm{thm}}\); good counts,
   bad counts (\(\le LD\)), and final success-count bounds all hold. The final
   probability RHS is trivially \(>1\) on \(n=13\) because of the constant
   \((2\sqrt p+1)DB^{h+r}\); these toys test the proof’s intermediate
   identities and the exact model arithmetic, not tightness.
7. **Consequence algebra check:** exact rational exponents give
   \(1/2+1/3-1=-1/6\) and \(2/3-1=-1/3\le-1/6\); illustrative parameter
   examples show asymptotic \(n^{o(1)}\) scaling and the role of the
   \(p=n^{1+o(1)}\) hypothesis.

These finite checks do not prove the theorem; the proof audit in Sec. 2 is
the mathematical verification. They do catch Fourier-normalization errors,
missing norm factors, constant-combination mistakes, and template errors.

---

## 5. Precise corrections/repairs to the advisory wording

1. **Formalize the model/output.** Replace “combine multiple lifted
   coordinate values using scalar-field coefficients; produce an arbitrary
   fixed residual candidate set at each leaf” by the explicit formula for
   \(\mathcal S_\ell(P)\) in Sec. 1 item 2: a leaf-dependent linear
   combination over \(\mathbb Z_n\) of canonical lifts of \(r_\ell\le r\)
   rational functions plus a fixed residual set \(C_\ell\subset\mathbb Z_n\),
   \(|C_\ell|\le M\), independent of \(P\). State that nonlinear
   combinations and coordinate-dependent within-leaf candidate sets are
   outside scope.
2. **Define \(h,L,D,r\) precisely.** Assume a binary comparison tree of depth
   \(h\); pad shorter branches/unreachable leaves so \(L=2^h\) (actual leaves
   \(\le L\)); define \(D\) as the maximum, over root-to-leaf paths, of the
   sum of \(\deg_\infty\) of all comparison rational functions on the path
   plus all lifted output rational functions at the leaf. Add \(D<p\).
3. **State the arithmetic setting.** \(p\) prime, \(E/\mathbb F_p\),
   \(G\) of prime order \(n\), \(H=\langle G\rangle\); allow \(p\ne n\) or
   \(p=n\) (for \(p=n\) the lift Fourier bound is \(1\)); \(\log\) natural in
   \(B=4+2\log p\); assume \(M\le n\) or cap RHS at \(1\).
4. **Correct the proof reference sentence.** The advisory does not contain
   the full derivation; retain the sketch only if accompanied by the proof
   above (or cite this audit file).
5. **Correct the consequence statement.** Add \(p=n^{1+o(1)}\) (or use
   \(\sqrt p\) explicitly). It is automatic when \(\#E(\mathbb F_p)=n\) is
   prime (Hasse: \(p=n+O(\sqrt n)\)), but not when \(n\) is just a prime-order
   subgroup order. With it, \(E_0=LDB^{h+r}=n^{o(1)}\) and
   \(M\le n^{2/3+o(1)}\) give
   \(P_{\mathrm{success}}\le n^{-1/6+o(1)}\) exactly as stated. If
   \(p\ne n^{1+o(1)}\), the correct main exponent retains
   \(p^{1/2}/n^{1/2}\) (more precisely \(O(n^{o(1)}\sqrt p\,n^{-2/3})\)).
6. **Check constants explicitly.** State that the interval and complement
   Fourier \(\ell^1\) norms are \(\le2+\log p\), the canonical-lift factor
   norm is \(\le3+2\log p\) for \(p\ne n\) and \(1\) for \(p=n\), both
   \(<B\), so \(B^{h+r}\) is valid; the \(2\sqrt p+1\) factor is the KS
   \(2D\sqrt p\) plus exceptional-path-pole bookkeeping \(D\le D\cdot1\).
   No \((2p+1)^{h+r}\) factor occurs.
7. **State handling of constant combinations and nondegeneracy.** For
   \(\xi\ne0\), constant \(g_{\boldsymbol\alpha}\) gives exponential sum
   \(0\) over all \(k\in\mathbb Z_n\) and the restricted sum is bounded by
   \(D\); under \(D<p\) every nonconstant \(g_{\boldsymbol\alpha}\) is
   non-degenerate, so Corollary 1 applies. The bound is for any subgroup
   \(H\) and any character \(\omega\), including trivial \(\omega\) at
   \(\xi=0\) (handled separately as the zero-frequency \(M/n\) term).
8. **Coins/leaves.** If randomized, condition on coins and average (no
   coin-string union loss). Leaves partition inputs so zero frequency gives
   \(M/n\), not \(LM/n\). Free candidate extraction is already accounted for.
9. **Keep the stated limitations and nonclaims**, and note explicitly that
   the result does not charge computation/evaluation/preprocessing cost and
   does not address growing rational degree, deep branching, unrestricted
   coordinate-dependent candidate generation, nonlinear lifted combinations,
   or arbitrary arithmetic circuits; no \(O(n^{1/3})\)/ECDLP claim and no
   novelty assertion.

## 6. Bottom line

* **Inequality:** valid and proved under the formalized model (unconditional
  given Kohel–Shparlinski); original advisory statement is missing the full
  proof and several hypotheses/clarifications, listed above.
* **Consequence:** algebra correct; add \(p=n^{1+o(1)}\), automatic for prime
  \(\#E(\mathbb F_p)=n\), not automatic for a proper subgroup.
* **Constants:** \(B=4+2\log p\) is safe with natural logs and is the true
  per-factor Fourier \(\ell^1\) scale; no hidden \(p\)-power factor.
* **Toy checks:** deterministic script passes in ~1.6 s and verifies finite
  Fourier/Parseval/CS/KS/model identities; they are regression checks, not a
  substitute for the proof audit.
