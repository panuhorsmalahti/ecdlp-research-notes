# Hill-climb analysis of Zhang's \(L[1/2,\sqrt{12}]\) ECDLP algorithm

**Scope.** This note reconstructs the parameter/cost derivation of Kaiyi Zhang, *Elliptic Curve Discrete Logarithms in \(L[1/2]\) Time* (16 Dec 2026), especially §1.1, §4, §8, §9, §10 and Appendix A, and analyzes concrete ways to reduce the leading constant or its cost factors. It uses the extracted text `ec_dlog_sqrt12_full.txt` and RESEARCH_LOG §§281–282. It does not claim an \(O(n^{1/3})\) or ECDLP improvement, and it does not modify any existing file.

---

## 0. Executive summary

1. **The derivation in the paper is correct at leading order.** With
   \[
   a=\lceil\sqrt n\rceil,\qquad d=\lceil\sqrt{12n/\lceil\log_2 n\rceil}\rceil,\qquad g=\lceil a/d\rceil,\qquad B=2^{2\lceil n/(2a)\rceil}+1,\qquad Y=B^g,
   \]
   one has \(\log_2B=n/a+O(1)\), \(\log_2Y=n/d+O(\sqrt n)\), and
   \[
   T\le D^*\bigl(Y^{10}+Y^6n^{d/2}\bigr).
   \]
   For \(d\sim\alpha\sqrt{n/\log_2 n}\),
   \[
   \frac{\log_2T}{X_n}\le \max\left\{\frac{10}{\alpha},\,\frac{6}{\alpha}+\frac{\alpha}{2}\right\},\qquad X_n=\sqrt{n\log_2 n}.
   \]
   The second term is minimized at \(\alpha=\sqrt{12}\) with value \(\sqrt{12}\). At that point the first term is \(10/\sqrt{12}=2.88675<\sqrt{12}=3.46410\), so the outer term is **strictly inactive**. The minimum of the max is still uniquely \(\sqrt{12}\), because for \(\alpha<\sqrt{12}\) the second term already exceeds \(\sqrt{12}\). Thus \(\sqrt{12}\) is genuinely optimal for these exponents.

2. **No simple choice of \(a=c\sqrt n\), alternate \(d\), radix \(B\), or block counts changes the leading constant.** Any fixed \(c>0\) gives the same \(n/d\) term up to \(O(\sqrt n)=o(X_n)\). The ceiling \(g=\lceil a/d\rceil\), the power-of-two choice of \(A_{\rm rad}\), and sparse worst-case base-\(Y\) expansions affect only \(2^{O(\sqrt n)}\) or \(2^{O(\sqrt{\log n})}\) factors, not the leading constant. A useful **finite** improvement is to take \(a=gd\) (a multiple of \(d\) at or above \(\lceil\sqrt n\rceil\)) and replace the power-of-two \(A_{\rm rad}\) by the smallest even integer with \((A^2+1)^a>2^n\); this removes up to \(O(\sqrt n)\) bits of slack in \(\log_2Y\) (and up to \(O(\sqrt{\log n})\) bits from \(B\)-rounding), but not the leading \(L[1/2]\) constant. Taking \(a\) too small makes \(B\) an \(L[1/2]\)-scale number and leaks leading factors into table/query costs; taking \(a\) too large is unnecessary and only grows the \(2^{O(a)}\) dimension factor.

3. **The dominant local term is \(Y^6n^{d/2}\), not the outer \(Y^{10}\) term.** The factor anatomy is:
   \[
   \begin{array}{c|c|c}
   \text{factor} & \text{origin in the paper} & \text{bound}\\ \hline
   Y^8 & \text{outer long series arithmetic, dominated by }K^4 & \text{Lemma 10.1 / §10.1}\\
   Y^2\text{ space} & K,N\asymp D^*Y^2\text{ stored records} & \text{Lemma 10.1}\\
   Y^2\text{ nodes} & N\le D^*Y^2\text{ interpolation nodes per group} & \text{(7.4), Lemma 10.1}\\
   Y^4\text{ frequency tuples} & (B^2)^{2g}=B^{4g}=Y^4\text{ over }2g\text{ low levels} & \text{Prop. 8.1}\\
   n^{d/2}\text{ per tuple} & (\log_2(2L))^d\text{, }d\text{ interval smoothing scales} & \text{Thm. 9.1}\\
   Y^2\text{ space / }D^* & K,N\le D^*Y^2\text{ and hidden subexponential factors} & \text{Lemma 10.1}
   \end{array}
   \]
   The total transition exponent combines outer operations times live space (\(Y^8\cdot Y^2=Y^{10}\)) and node calls times local work (\(Y^2\cdot Y^4n^{d/2}=Y^6n^{d/2}\)).

4. **General symbolic optimization.** Write the cost as
   \[
   T\le D^*\bigl(Y^{P_{\rm out}}+Y^{P_{\rm loc}}n^{qd}\bigr),\qquad
   c(\alpha)=\max\left\{\frac{P_{\rm out}}{\alpha},\,\frac{P_{\rm loc}}{\alpha}+q\alpha\right\}.
   \]
   Baseline: \(P_{\rm out}=10\), \(P_{\rm loc}=6\), \(q=1/2\). The minimizer is
   \[
   \alpha^*=\begin{cases}
   \sqrt{P_{\rm loc}/q}, & P_{\rm out}\le 2P_{\rm loc},\\[2mm]
   \sqrt{(P_{\rm out}-P_{\rm loc})/q}, & P_{\rm out}>2P_{\rm loc},
   \end{cases}
   \qquad
   c^*=\begin{cases}
   2\sqrt{P_{\rm loc}q}, & P_{\rm out}\le 2P_{\rm loc},\\[2mm]
   P_{\rm out}\sqrt{q/(P_{\rm out}-P_{\rm loc})}, & P_{\rm out}>2P_{\rm loc}.
   \end{cases}
   \]
   Outer-only improvements are useless until \(P_{\rm loc}\) is reduced: baseline \(P_{\rm out}=10<2P_{\rm loc}=12\). Reducing the local \(Y\)-exponent from \(6\) to \(4\) (frequency \(Y^4\to Y^2\), or equivalent) gives \(c^*=10/\sqrt{12}=2.88675\) alone; if outer is also reduced to \(P_{\rm out}\le8\) (e.g. \(K^4\to K^3\)), or the single-tape space multiplier is removed, then \(c^*=\sqrt8=2.82843\) at \(\alpha^*=\sqrt8\). Reducing \(q=1/2\to1/4\) gives \(c^*=\sqrt6=2.44949\) at \(\alpha^*=\sqrt{24}\). Both together give \(c^*=2\) at \(\alpha^*=4\).

5. **Best concrete candidate:** a new **short common-weight lemma** replacing Lemma 6.1's support \(H_h=\lfloor hN_0^2/12\rfloor\asymp hB^2\) by \(H_h\le B\cdot\operatorname{poly}(h,\log B)\) (hidden polynomial factors absorbed in \(D^*\)), reducing \(N_f\) from \(D^*Y^4\) to \(D^*Y^2\), plus a routine improvement of the outer formal-series computation \(K^4\to K^3\) (or better). Finite modular linear-algebra probes strongly support the short-weight possibility: for \(B=5,17,37,65\) the minimal supports observed are far below \(hB^2\) (e.g. \(B=17,h=3\): \(31\) versus \(1156\)). This is not a proof for all \(h,B\), and is the recommended smallest falsifiable target.

---

## 1. Exact parameter and cost derivation

### 1.1 Parameters from (4.1)

The paper chooses
\[
a=\lceil\sqrt n\rceil,\qquad
d=\left\lceil\sqrt{\frac{12n}{\lceil\log_2 n\rceil}}\right\rceil,\qquad
g=\lceil a/d\rceil,
\]
\[
A_{\rm rad}=2^{\lceil n/(2a)\rceil},\qquad B=A_{\rm rad}^2+1,\qquad Y=B^g.
\]
Consequences stated in §4.2 and used throughout:

* \(B\) is odd; \(B^a>2^n\) (since \(\log_2B\approx n/a\)); \(Y^d=B^{gd}\ge B^a>2^n\).
* \(gd\ge a\) and \(gd<a+d\).
* \(\log_2B=2\lceil n/(2a)\rceil+\log_2(1+A_{\rm rad}^{-2})=n/a+O(1)\). More precisely the \(O(1)\) is in \([0,2]\) for the power-of-two choice.
* \(Y^d\ge B^a\) implies \(\log_2Y=g\log_2B\). Write \(gd=a+\theta\), \(0\le\theta<d\). Then
  \[
  \log_2Y=(a+\theta)\frac{n}{ad}+O(g)=\frac nd+\frac{\theta n}{ad}+O(g)
  =\frac nd+O\!\left(\frac na\right)+O(g).
  \]
  For \(d\le a\) this gives the paper's \(\log_2Y=n/d+O(\sqrt n)\) when \(a=\Theta(\sqrt n)\). In the regime \(d\le a\), \(Y\) is asymptotically determined by \(d\), **not** by \(a\).
* If \(d>a\), then \(g=1\) and \(Y=B\), so \(\log_2Y=n/a\); in addition the effective number of base-\(Y\) digits needed for \(M<2^n\) is at most \(a\), not \(d\). Thus \(d>a\) is never useful for the leading optimization; for example at cryptographic bit lengths \(n=256,384,521\) one has \(\log_2 n\approx 8,9\), so the literal formula gives \(d>a\), and one should treat the number of digits as \(\min(d,a)\) (or use the finite optimization below).
* The choice \(a=\lceil\sqrt n\rceil\) is deliberately in the regime where \(B=2^{O(\sqrt n)}\), so all table sizes, denominator bit lengths, shifts and query counts involving \(B\) are \(D^*=2^{O(\sqrt n)}\). This is essential: \(B\) is not allowed to become an \(L[1/2]\)-scale number.

### 1.2 Transition bound and exact cost chain

The proof chain is:

1. **Support (§3, Prop. 3.2):** a regularized net expression \(\Omega(v)\) is nonzero iff \(Rv=O\).
2. **Query (§4):** balanced base-\(B\) expansions \(i=C+\sum_{j<k_0}B^jx_j\) on spheres \(\|x\|_2^2=J\le J^*=a(B-1)^2/4\) isolate the order \(r\) and then the least logarithm; number of queries is bounded by \(D^*\) (§4.2).
3. **Reduction to node values (§5–§7):** each query sum becomes a sum of \(D^*\) expressions of the form (4.6). After multiplying by a common denominator and interpolating before division, each group yields a polynomial in \(t\) of degree \(K\le D^*Y^2\) (5.2), represented by
   \[
   N\le 1+E^*+3Kr_0J_0\le D^*Y^2
   \]
   interpolation nodes ((7.4)), where \(E^*\le Y^2D^*\) comes from the theta support bounds \(|l|,|\nu|,|k|\) and \(|\nu k|\le Y^2D^*\).
4. **Node evaluation (§8–§9):** each node call is a sum of at most \(D^*Y^4\) scalar interval sums (Prop. 8.1), each of the form (8.4); Theorem 9.1 evaluates each interval sum in
   \[
   2^{O(s+d\log\log(n+4))}\bigl(1+\log_2(2L)+\log_2(n+2)\bigr)^dn^{O(1)}
   \]
   bit operations and \(2^{O(s+d\log\log(n+4))}n^{O(1)}\) working bits.
   Since \(s=O(\sqrt n)\) and \(d\log\log(n+4)=O(\sqrt{n/\log n}\log\log n)=o(\sqrt n)\), the first factor is hidden in \(D^*\). Since \(\log_2(2L)=O(X_n)\),
   \[
   (1+\log_2(2L)+\log_2(n+2))^d
   = (O(\sqrt{n\log_2 n}))^d
   = n^{d/2}(\log_2 n)^{O(d)}.
   \]
   Because \(d\log\log n=o(\sqrt n)\) and \(\log_2 n=\exp(O(\sqrt n))\)? More precisely \(\log_2 n\) is exponentially smaller than \(2^{\sqrt n}\), so \((\log_2 n)^{O(d)}\) is \(2^{O(d\log\log n)}=D^*\) if \(d=O(\sqrt{n/\log n})\). Thus per tuple cost is \(D^*n^{d/2}\), and per node is
   \[
   L_0\le D^*Y^4n^{d/2}.
   \]
5. **Single-tape schedule (§10):** Lemmas 10.1–10.4 give
   \[
   G\le D^*Y^8,\qquad S\le D^*Y^2,\qquad N_0\le D^*Y^2,\qquad L_0\le D^*Y^4n^{d/2},\qquad S_0\le D^*,
   \]
   and Lemma 10.4 (10.3):
   \[
   T\le (1+R_0)^{O(1)}\bigl[(G+N_0+1)(1+S+S_0)+N_0(L_0+1)(1+S_0)\bigr].
   \]
   Substituting:
   \[
   (G+N_0)S \asymp D^*\,Y^8\cdot Y^2=D^*Y^{10},\qquad
   N_0L_0S_0\asymp D^*\,Y^2\cdot Y^4n^{d/2}=D^*Y^6n^{d/2},
   \]
   while \(G S_0\), \(N_0S\), \(N_0\), \(N_0S_0\) are lower powers. Hence (10.5):
   \[
   \boxed{T\le D^*\bigl(Y^{10}+Y^6n^{d/2}\bigr).}
   \]

The explicit lower-order allowances in §10.5 are consistent with this: copying/scanning node arguments over all nodes costs \(O(D^*Y^4)\) transitions, Horner evaluations cost \(O(D^*Y^6)\) transitions, and both are already inside the first term \((G+N_0)(S+S_0+1)\); they do not generate a new leading term.

### 1.3 Leading optimization and verification of \(\sqrt{12}\)

Let \(d\sim\alpha\sqrt{n/\log_2 n}\), i.e. \(\alpha\) fixed and \(d/\sqrt{n/\log_2 n}\to\alpha\). Then
\[
\frac{\log_2Y}{X_n}\longrightarrow\frac1\alpha,\qquad
\frac{d\log_2 n}{2X_n}\longrightarrow\frac{\alpha}{2},
\]
where \(X_n=\sqrt{n\log_2 n}\). Indeed \(n/d=(1/\alpha)X_n(1+o(1))\), and
\(d\log_2 n\approx\alpha\sqrt{n/\log_2 n}\log_2 n=\alpha X_n\).
Taking \(\log_2\) in (10.5) and using \(\log_2D^*=O(\sqrt n)=o(X_n)\):
\[
\limsup\frac{\log_2T}{X_n}\le
\max\left\{\frac{10}{\alpha},\,\frac{6}{\alpha}+\frac{\alpha}{2}\right\}.
\]
Set \(f(\alpha)=6/\alpha+\alpha/2\) and \(g(\alpha)=10/\alpha\). Then
\[
f'(\alpha)=-\frac6{\alpha^2}+\frac12,\qquad f'(\sqrt{12})=0,\qquad
f(\alpha)-\sqrt{12}=\frac{(\alpha-\sqrt{12})^2}{2\alpha}\ge0.
\]
At \(\alpha=\sqrt{12}\), \(g(\sqrt{12})=10/\sqrt{12}=5/\sqrt3\approx2.88675<3.46410=\sqrt{12}\). Therefore:

* for any \(\alpha\neq\sqrt{12}\), \(\max\{f,g\}\ge f(\alpha)>\sqrt{12}\);
* at \(\alpha=\sqrt{12}\), \(\max\{f,g\}=\sqrt{12}\);
* the unique minimizer is \(\alpha=\sqrt{12}\), and the outer term is strictly slack by the additive normalized amount
  \[
  \sqrt{12}-\frac{10}{\sqrt{12}}=\frac{2}{\sqrt{12}}=\frac1{\sqrt3}\approx0.57735,
  \]
  i.e. by a factor \(2^{X_n/\sqrt3}\) in the cost bound.

Thus \(\sqrt{12}\) is optimal for the exponents \((10,6,1/2)\), and there is a large slack in the outer term: the \(Y^{10}\) term could be increased by \(Y^{2}\) (i.e. \(P_{\rm out}\) could grow from 10 to 12) before it would begin to bind. Conversely, reducing \(P_{\rm out}\) alone has **zero** effect on the leading constant as long as \(P_{\rm out}\le12\).

### 1.4 What \(a\), \(g\), \(B\), \(d\) and block counts do

**Leading independence from \(a\).** For \(d\le a\) and \(a=\Theta(\sqrt n)\) (or more generally \(a\ge c\sqrt n\) and \(n/a=o(X_n)\)),
\[
\log_2Y=g\log_2B=g\left(\frac na+O(1)\right)=\frac nd+O\left(\frac na\right)+O(g).
\]
The error is \(O(\sqrt n)=o(X_n)\) for any fixed \(c>0\) in \(a=c\sqrt n\), and
\(g=O(\sqrt{\log_2 n})\) only contributes \(O(\sqrt{\log n})\). Therefore **any fixed \(c>0\) in \(a=c\sqrt n\) gives the same leading constant \(\sqrt{12}\)**. The choice only changes hidden \(D^*\) constants and finite-size factors. This also explains why changing \(g\) or taking the ceiling \(g=\lceil a/d\rceil\) cannot improve the leading constant.

There are three safeguards on the range of \(a\):

* If \(a\) is too small (e.g. \(a=d=O(\sqrt{n/\log n})\)), then \(\log_2B=n/a\asymp X_n\), so \(B\) and \(B^2\) are no longer hidden in \(D^*\). Table sizes/storage, query scan counts such as \(aB\), and table-scan costs become \(L[1/2]\)-scale and add new leading terms. In the extreme one recovers \(Y=B\), but the exponential-size tables/query overhead previously absorbed in \(D^*\) reappear.
* If \(a\) is too large (e.g. \(a=\omega(\sqrt{n\log n})\)), the Gaussian dimension \(s=O(a)\) and the factor \(2^{O(s)}\) in Theorem 9.1/Appendix A become a leading term with exponent \(O(a)\), so the stated \(D^*\) notation no longer hides it; this cannot lower the maximum below \(\sqrt{12}\) without a different Gaussian algorithm.
* The natural plateau \(a=c\sqrt n\) keeps \(B^{O(1)}n^{O(1)}\) inside \(D^*\), keeps \(s=O(\sqrt n)\), and gives the same leading constant for every fixed \(c>0\).

**Finite-size parameters.** Although no leading improvement follows, two exact tweaks reduce the principal finite cost:

1. **Choose \(a\) to be a multiple of \(d\) above the threshold.** Let \(a_0=\lceil\sqrt n\rceil\), \(g=\lceil a_0/d\rceil\), and replace \(a\) by \(a'=gd\ge a_0\). Then \(gd=a'\) exactly, so with the same \(B\approx2^{n/a'}\) and no slack from \(\theta\),
   \[
   \log_2Y=g\log_2B=\frac nd+O(g)
   \]
   instead of \(n/d+O(n/a)+O(g)\). This saves up to \(n/a\asymp\sqrt n\) bits in \(\log_2Y\) (multiplied by 10 in \(10\log_2Y\)). The price is increasing \(a\) by \(<d\); this is still \(a'=\Theta(\sqrt n)\) and only changes hidden \(D^*\) constants (and the \(2^{O(a)}\) Gaussian exponent by \(O(d)=o(\sqrt n)\)). It is a principal-term finite improvement; because the paper's constants inside \(D^*\) are unspecified, it does not by itself yield a rigorously smaller numerical transition count, only a smaller displayed leading term.
2. **Use the smallest even \(A_{\rm rad}\) with \((A_{\rm rad}^2+1)^a>2^n\)** instead of a power of two. This changes \(\log_2B=n/a+O(2^{-n/(2a)})\), eliminating the at most \(2g=O(\sqrt{\log n})\) bits of rounding slack from the power-of-two restriction. Lemma 6.1 works for any even \(A\ge2\), with the same polynomial bit bounds.

**Alternate \(d\).** For fixed \(\alpha\), the leading objective is minimized at the exact real minimizer \(\alpha=\sqrt{12}\). Rounding \(d\) by \(O(1)\) changes \(\alpha\) by \(O(1/\sqrt{n/\log n})\); since \(f'(\sqrt{12})=0\), the change in the leading bound is second-order and tends to zero, while the term \(Y\) changes by a factor \(2^{O(1)}\) that is sub-\(D^*\). Thus no integer rounding of \(d\) changes the leading constant. Choosing a different fixed \(\alpha\) strictly increases the bound.

**Radix \(B\) and block counts.** The final cost depends on the integer radix only through \(\log_2B\) and the derived \(Y=B^g\); changing the constant in \(B=2^{O(\sqrt n)}\) or choosing a different odd base of size \(2^{n/a}\) only changes \(O(g)=O(\sqrt{\log n})\) bits of \(\log_2Y\) or hidden \(D^*\) factors. The worst-case number of base-\(Y\) digits of \(M<2^n\) is at least \(\lceil n/\log_2Y\rceil\sim d\) because \(Y^d>2^n\) and one can choose \(M\) near \(2^n\); reducing the number of blocks below \(d\) requires increasing \(Y\), i.e. decreasing \(d\), which is already the \(\alpha\) tradeoff. If \(d>a\) (finite bit-length regime) the effective count is bounded by \(a\), which is a finite-size correction, not an asymptotic gain.

**Exact exponent of the cost factors.** In the paper's asymptotic regime, all powers of \(B\) are \(B^{O(1)}=2^{O(n/a)}=2^{O(\sqrt n)}=D^*\), all powers of \(n\) are \(n^{O(1)}\), and all counts involving \(g=O(\sqrt{\log n})\) such as \((8h)^{h}\) or \((2g+4)^d\) satisfy
\[
\log_2\bigl((2g+4)^d\bigr)=O(d\log\log n)=O\left(\sqrt{\frac n{\log n}}\log\log n\right)=o(\sqrt n),
\]
\[
\log_2\bigl((8h)^h\bigr)=O(\sqrt{\log n}\log\log n)=o(\sqrt n).
\]
They cannot generate a leading \(X_n\)-term.

### 1.5 Hidden \(D^*\) audit

The following table lists where the subexponential factors arise and why none changes the leading exponent under \(a=\Theta(\sqrt n)\), \(d=\Theta(\sqrt{n/\log n})\).

| Source of hidden factor | Bound on its log or count | Why \(o(X_n)\) |
|---|---|---|
| \(B^{O(1)}\), table lengths \(B^2\), polynomial-in-\(B\) weights/denominators | \(\log B=O(\sqrt n)\); a fixed number of powers gives \(2^{O(\sqrt n)}\) | \(O(\sqrt n)=o(\sqrt{n\log n})\) |
| Number of queries, centers, segments (§4.2) | \(O(a^3B^3)\) times polynomial; \(\log=\log a+O(n/a)=O(\sqrt n)\) plus digit-recovery \(a\sqrt{J^*}\) | \(\log B=O(\sqrt n)\) |
| Branch choices \(2^s\) | \(s=O(a+gd)=O(\sqrt n)\) | \(\sqrt n=o(X_n)\) |
| \(d\log(2g+4)\) slope/sign choices (Lemma 6.3) | \(O(\sqrt{n/\log n}\log\log n)\) | \(o(\sqrt n)\) |
| Number of tables \(h\le2g+2\), \( (8h)^h\), \(\prod h_j\) | \(O(\sqrt{\log n}\log\log n)\), \(n^{O(g)}\Rightarrow\log=O(\sqrt{\log n}\log n)\) | \(o(\sqrt n)\) |
| Denominator product over \(2g\) tables | sums of bit lengths each bounded by \(D^*\); \(2g\) factors only add \(O(\log g)\) to the exponent | fixed products of \(D^*\) |
| \(2^{O(s+d\log\log(n+4))}\) in Theorem 9.1 | \(s=O(\sqrt n)\), \(d\log\log n=O(\sqrt n\log\log n/\sqrt{\log n})\) | \(o(\sqrt n)\) |
| Precision \(M,b\), path counts in Lemma 9.2 | polynomial in \(n\); \(\ell=O(\log\log n)\), \(N_p=(2\cdot3^\ell\cdot n^{O(1)})^{2d}\) has log \(O(d\log\log n)\) | \(o(\sqrt n)\) |
| Auxiliary primes/CRT (§8.1) | polynomial-in-\(n\) data and \(D^*\) bit lengths | polynomial logs or \(O(\sqrt n)\) |
| \(W = \log_2 D^*\) repeated in series/Horner/CRT lengths | \(O(\sqrt n)\times\) output lengths bounded by \(Y^{O(1)}\); logs are \(O(\sqrt n+\log Y^{O(1)})\) | \(o(X_n)\) |

The only places where a hidden factor could become leading under parameter changes are: (i) \(B\) escaping \(2^{O(\sqrt n)}\) (taking \(a\ll\sqrt n\)); (ii) the Gaussian dimension \(a\) becoming \(\Omega(X_n)\); (iii) an exponentiated \(D^*\) factor such as \((D^*)^{Y}\) or \((D^*)^d\) with \(d\sim\sqrt n\) if a loop multiplies independent \(D^*\)-bit records. In the paper's stated bounds, loops over polynomial-length data and over \(2g,d\) choices only multiply the total transition count by polynomial/\(2^{o(\sqrt n)}\) factors, and the only large Cartesian products are carefully bounded: frequency tuples give \(Y^4\), not \(D^{*Y}\). I did not find an accounting error of type (iii) in the leading derivation.

One minor typographical point: the statement in §10.5 writes \(d\log_2 n/(2X_n)\to\alpha/2\), which is correct; the earlier sentence in the prompt's summary that \(d\sim\sqrt{12}\sqrt{n/\log_2n}\) is likewise consistent with this. The bound \(\log_2Y=n/d+O(\sqrt n)\) uses \(d\le a\); for finite \(n\) with \(d>a\), one should replace \(d\) by the effective digit count \(a\) in the base-\(Y\) chain, which only improves the finite bound.

---

## 2. Dominant factors and concrete reduction scenarios

### 2.1 General cost optimization

Suppose an improvement changes the cost to
\[
T\le D^*\bigl(Y^{P_{\rm out}}+Y^{P_{\rm loc}}n^{qd}\bigr),
\]
where:

* \(P_{\rm out}=p+s\), with \(p\) the exponent of \(Y\) in the outer record-operation count \(G\), and \(s\) the exponent in live space \(S\);
* \(P_{\rm loc}=r+l\), with \(r\) the exponent in the number of node calls \(N_0\) and \(l\) the exponent of \(Y\) in the per-node local cost;
* \(q\) is the exponent in \(n^{qd}\) per local tuple.

For \(d\sim\alpha\sqrt{n/\log_2n}\),
\[
\frac{\log_2T}{X_n}\le \max\left\{\frac{P_{\rm out}}{\alpha},\,\frac{P_{\rm loc}}{\alpha}+q\alpha\right\}.
\]
The minimization is elementary. Let \(f_1=P_{\rm out}/\alpha\), \(f_2=P_{\rm loc}/\alpha+q\alpha\). The function \(f_2\) has unique minimum \(2\sqrt{P_{\rm loc}q}\) at \(\alpha=\sqrt{P_{\rm loc}/q}\). At this point \(f_1=P_{\rm out}\sqrt{q/P_{\rm loc}}\); the outer term is inactive iff
\[
P_{\rm out}\le 2P_{\rm loc}.
\]
Hence the piecewise formula in the Executive Summary. The threshold is independent of \(q\).

For the baseline \((P_{\rm out},P_{\rm loc},q)=(10,6,1/2)\): \(2P_{\rm loc}=12>10\), so the outer term is inactive and \(c^*=\sqrt{12}\) at \(\alpha^*=\sqrt{12}\). Two important consequences:

* Reducing \(P_{\rm out}\) while \(P_{\rm loc}=6\) and \(P_{\rm out}\) remains \(\le12\) has **no effect** on \(c^*\).
* To obtain \(c^*<\sqrt{12}\) one must reduce either \(P_{\rm loc}\) or \(q\) (or both). If \(P_{\rm loc}\) is reduced enough that \(P_{\rm out}>2P_{\rm loc}\), then \(P_{\rm out}\) becomes an active constraint and must be reduced as well to realize the full gain.

### 2.2 Outer \(Y^8\), space \(Y^2\), and node calls \(Y^2\)

**Where \(Y^8\) comes from.** Lemma 10.1 proves that outside local node calculations at most \(D^*Y^8\) record operations suffice. The long-array work in §10.1 is bounded by
\[
D^*\bigl(K^4+NK+N^3+K+N\bigr)\le D^*Y^8,
\]
with \(K,N\le D^*Y^2\). The terms are:

* \(K^4\): the dominant term. The five implicit series of §5.2 (coordinate change to the Tate model, \(t(S)\), point parameters, branch series, etc.) are found one coefficient at a time; at order \(j=0,\dots,K\) the residual through degree \(j\) is recomputed from scratch. Summing an \(O(j^3)\) or similar truncated-series composition cost over \(j\) gives \(K^4\). Horner composition alone is \(O(K^3)\).
* \(N^3\): naive Lagrange interpolation over \(N\) nodes (§10.1) = \(Y^6\).
* \(NK\): evaluating all fixed representative polynomials at all \(N\) nodes by Horner = \(Y^4\).
* \(K+N\) lower-order storage/division loops.

Here \(K\) is the truncation/interpolation degree bound from (5.2):
\[
K\ge\max\{4Y^2,\;128s^2(e_0+1)\},\qquad K\le Y^2D^*,
\]
and \(e_0=h_0H_W^2+(H_C+2)^2\sum_{\nu=1}^{h_1}b_\nu^2\) is the denominator-clearing exponent; \(H_W\le YD^*\), \(b_\nu\le Y\), \(h_0\le4d-1\), \(h_1\le d\), so \(e_0\le Y^2D^*\) and \(K\asymp Y^2D^*\). The \(N\le Y^2D^*\) bound is (7.4): \(N=1+E^*+3Kr_0J_0\le Y^2D^*\), with \(E^*\le Y^2D^*\) from the theta geometric-index support bounds (Lemma 6.3).

**Space \(Y^2\).** Lemma 10.1 gives live space \(D^*(K+N)=D^*Y^2\) bits. This is the dense coefficient-array storage: a degree-\(K\) series occupies \(K+1\) coefficient records, each a ring element in \(R\) with \(D^*\) bits, plus \(N\) node accumulators/results and composition workspace. The single-tape Lemma 10.4 turns this into the product \(G\cdot S\sim Y^8\cdot Y^2=Y^{10}\).

**Node calls \(Y^2\).** Groups number at most \(D^*\) (queries, branches, slope partitions, chain summands all absorbed), and each group needs \(N\le D^*Y^2\) interpolation node values. Thus \(N_0\le D^*Y^2\). Each node call runs the local exact reconstruction/frequency/interval calculation of Lemma 10.3.

**Concrete reductions for the outer/space/node factors.**

1. **Avoid Newton-from-scratch residual recomputation \(K^4\to K^3\) or \(K^{2+o}\).**
   The five implicit series in §5.2 are solutions of triangular/unit-Jacobian equations in \(S\). Recomputing the residual from scratch at every order is wasteful; a coefficient-by-coefficient recurrence or Newton iteration using truncated multiplication costs \(O(K^2)\) ring operations with schoolbook multiplication (or \(O(M(K))=K^{1+o}\) with fast convolution/multipoint evaluation). This reduces \(K^4=Y^8\) to \(K^3=Y^6\) (easy accounting fix, since even one Horner composition is \(O(K^3)\)), to \(K^2=Y^4\) (schoolbook Newton), or \(K^{1+o}=Y^{2+o}\) (fast FFT/NTT). Similarly, replace naive Lagrange interpolation \(N^3=Y^6\) and Horner evaluation \(NK=Y^4\) by fast multipoint evaluation/interpolation \(N^{1+o}=Y^{2+o}\), with balanced product trees. Result: \(p\in\{6,4,2+o\}\), while \(s=2\) and \(r=2\) stay unchanged because \(K,N\asymp Y^2\) are still required degrees/nodes. Alone this does not change \(c^*=\sqrt{12}\) (since \(P_{\rm out}=p+s\le8<12\)), but \(p\le6\) is exactly what is needed to reach \(c^*=\sqrt8\) after the frequency improvement \(Y^4\to Y^2\).
2. **Space-time tradeoff.** If one stores only a \(Y^{s'}\) fraction of the \(K\asymp Y^2\) records and recomputes blocks per node, the outer record work gets multiplied by \(K/Y^{s'}\asymp Y^{2-s'}\). Thus \(p\mapsto p+2-s'\), \(s\mapsto s'\), and \(P_{\rm out}=p+s\) is invariant. Naive recomputation alone cannot reduce \(P_{\rm out}\); it only trades space for time. A genuine reduction of \(s\) requires unit-cost/random-access storage or a separate array-handling tape, or a structural reduction of \(K\) itself.
3. **Multi-tape/branching model.** In the single-tape transition count, every outer record operation pays the full live-space traversal \(S\). If a multi-tape/parallel/random-access model removes the factor \(S\) from outer time (i.e. \(s\mapsto0\) in the outer term, while local node calls still pay their own local space \(S_0\)), then \(P_{\rm out}=p=8\) even with the paper's \(p=8\). This alone again leaves \(c^*=\sqrt{12}\), but combined with \(Y^4\to Y^2\) (\(P_{\rm loc}=4\)) it gives \(P_{\rm out}=8=2P_{\rm loc}\), hence \(c^*=\sqrt8\). Thus the multi-tape route is a model-level substitute for the \(K^4\to K^3\) outer fix. One must be careful: a standard multi-tape Turing machine still pays head travel along arrays; this statement assumes a model where array addressing/access is unit-cost at the stated word/record level or where the arrays are split so that access does not traverse all \(S\) cells.
4. **Batch nodes / symbolic evaluation.** Showing many interpolation nodes at once in a direct-product ring \(R^m\) multiplies the ring arithmetic by \(m\) in bit cost, so it does not reduce the leading \(Y^2\) node factor or the per-node \(n^{d/2}\) Gaussian work. Sharing frequency-loop overhead only saves \(D^*\) lower-order factors. Reducing the number of nodes from \(Y^2\) to \(Y\) would require either reducing the interpolation degree \(N\asymp E^*+K\asymp Y^2\) (i.e. reducing the theta geometric support/clearing exponent) or evaluating all \(H(\lambda)\) symbolically as a polynomial in \(\lambda\) without visiting each \(\lambda\); neither follows from the current lemmas. The \(r:2\to1\) scenario is therefore listed only as a structural hypothetical, not as an immediate lemma.
5. **Reducing \(K,N\asymp Y^2\) themselves.** The \(Y^2\) in \(K\) comes from both \(H_W^2\asymp Y^2\) (quadratic denominator exponent in Lemma 3.1) and the quadratic theta exponent/geometric index support \(E^*\asymp Y^2\). A new regularized net representation with only linear-in-index denominator growth or a way to work with theta series without truncating at degree \(Y^2\) would be a major new structural result; it would simultaneously reduce multiple factors (\(s,r\), and likely \(p\)), so it is high-risk/high-reward rather than an accounting fix.

### 2.3 Frequency tuples \(Y^4\) and the short-weight candidate

**Exact source.** In Prop. 8.1, after the damped-congruence/Fourier step (8.3) each of the \(h\le2g+2\) tables contributes a period
\[
L'_i=8h(m_i+1)
\]
frequencies, and the number of interval-sum calls per node is
\[
N_f=\prod_{i=1}^h L'_i.
\]
The scalar and top constraints have \(m_i+1\le D^*\). There are at most \(2g\) low-level tables, each corresponding to a quadratic constraint \(R_j\le H_{h_j}\) from Lemma 6.1. With \(N_0=4B\) in that lemma,
\[
H_h=\left\lfloor\frac{hN_0^2}{12}\right\rfloor
=\left\lfloor\frac{4hB^2}{3}\right\rfloor,
\]
so each low-level table has length \(m_i+1\le H_{h_j}+1\lesssim h_jB^2\). Therefore
\[
N_f\le \underbrace{(8h)^{2g}}_{\text{hidden }D^*}\underbrace{\left(\prod_j h_j\right)}_{\le s^{2g}=n^{O(g)},\;D^*}
B^{4g}\cdot (D^*\text{ from scalar/top})
\le D^*Y^4,
\]
because \(B^{4g}=(B^g)^4=Y^4\). The exact exponent \(4\) has two independent origins:

* **Number of low levels \(=2g\).** The coordinate \(w=bl+k\) in the theta expansion can be as large as \(Y^2D^*\), so representing it with base-\(B\) digits needs \(2g\) levels (\(B^{2g}=Y^2\)). (The first-difference coordinate \(w\) in the slope table of §6.2 has \(2g\) levels; other coordinates have at most \(g\), \(j\), or \(2g-j\) levels, all \(\le2g\).)
* **Table length per level \(\asymp B^2\).** Lemma 6.1's common-weight identity is proved using theta modular forms of level \(N_0=4B\) and a valence/order bound \(H_h\asymp hB^2\), not because the actual minimal support is intrinsically that large.

**Three symbolic levels.**

* If every low-level table length drops from \(B^2\) to \(B\) (up to hidden polynomial factors), while the number of levels remains \(2g\), then \(N_f\le D^*B^{2g}=D^*Y^2\). In our notation \(l:4\to2\), so \(P_{\rm loc}=r+l:6\to4\). This is the main candidate.
* If the number of low levels drops from \(2g\) to \(g\) (i.e. the range of the index whose digit expansion is measured drops from \(Y^2\) to \(Y\)) while table length stays \(B^2\), the product is again \(B^{2g}=Y^2\), also \(l:4\to2\). This seems less elementary because \(w=bl+k\) genuinely combines two \(Y\)-scale factors.
* If both happen, \(N_f\le D^*B^g=D^*Y\), giving \(l:4\to1\). This is included in the scenario table only as a speculative target.
* An intermediate \(l:4\to3\) would require shaving half of the product exponent, e.g. using a construction that handles half the levels with table length \(B\) and half with \(B^2\), or an equivalent partial-support lemma. It is a natural intermediate benchmark, though no simple construction was identified.

**Changing the internal radix is invariant.** Suppose instead of base \(B\) one uses a base \(B_1\) for the redundant digit levels and a weight table of length \(\asymp B_1^2\). The number of levels needed to cover a range \(R_w\) is \(\log_{B_1}R_w\), so the product of table lengths is
\[
(B_1^2)^{\log_{B_1}R_w}=R_w^2.
\]
Thus with the quadratic table length, the frequency exponent depends on the **range being digit-expanded**, not on the internal radix. Reducing \(Y^4\) requires reducing either the effective table length exponent (from \(B^2\) to \(B\)) or the range exponent (from \(w\asymp Y^2\) to \(Y\)). This is an important accounting fact: a different radix inside the low-level expansion alone cannot change the leading constant.

**Direct residue-additive-character Fourier is not a simple substitute.** Replacing the quadratic common-weight table on a group of \(h_j\) coordinates by independent additive characters modulo \(B\) would need \(B^{h_j}\) frequencies at that level; since \(\sum_j h_j=\Theta(s)=\Theta(\sqrt n)\), the product \(B^{O(\sqrt n)}\) is exponentially larger than \(Y^4\) and destroys the bound. The scalar quadratic weight of Lemma 6.1 is precisely what avoids this.

**Finite probe of the short-weight possibility.** For small \(A\) and \(B=A^2+1\), I computed the minimal support \(H\) for which there exist rationals \(c_0,\dots,c_H\) satisfying
\[
\sum_{j=0}^H c_j a_j(z)=1\qquad\forall z\in(\mathbb Z/B\mathbb Z)^h,
\]
where \(a_j(z)=\#\{(v,w)\in(\mathbb Z^2)^h:v+Aw\equiv z\pmod B,\ \|v\|_2^2+\|w\|_2^2=j\}\). Computationally, for each residue \(b\in\mathbb Z/B\mathbb Z\) I formed the truncated theta polynomial \(C_b(X)=\sum_{(v,w):v+Aw\equiv b}X^{v^2+w^2}\bmod X^{H+1}\); for a multiset of \(h\) residues, the \(a_j(z)\) vector is the product \(\prod_{i=1}^hC_{z_i}(X)\). Existence of \(c\) is consistency of the linear system \(\sum_j a_j(z)c_j=1\), checked by modular Gaussian elimination over three large primes \(p=10^9+7,998244353,10^9+9\) (all gave identical thresholds). Results:

| \(B\) (\(A\)) | \(h\) | minimal \(H\) observed | Lemma 6.1 bound \(\lfloor(4/3)hB^2\rfloor\) |
|---|---:|---:|---:|
| 5 (2) | 1,2,3,4,5,8,10 | 1,2,3,4,5,8,10 | 33,67,133,167,333,533,667 |
| 17 (4) | 1,2,3 | 5,10,31 | 385,771,1156 |
| 37 (6) | 1,2 | 13,40 | 1825,3651 |
| 65 (8) | 1 | 29 | 5633 |

Notes: \(B=5\) is special because the units of \(\mathbb Z[i]\) act transitively on the four nonzero residues, giving exact linear support \(H=h\). For \(B=17,37,65\), the observed minimal supports are much smaller than the valence-based \(hB^2\) bound and are comparable to a constant times \(B\) for small \(h\), though the coefficient grows superlinearly with \(h\) (\(B=17\): \(5,10,31\) for \(h=1,2,3\); \(B=37\): \(13,40\) for \(h=1,2\)). The numbers are consistent with a bound of the form \(H_h\le B\operatorname{poly}(h,\log B)\) but do not prove it; they also do not contradict Lemma 6.1, whose \(H_h\) is a sufficient proof bound, not a minimal one. This is an excellent small falsifiable probe for the key analytic step (see §4).

**Plausibility classification.**

* \(Y^4\to Y^2\) via a short-weight lemma \(H_h\le B\operatorname{poly}(h,\log B)\) with deterministic poly-time construction and polynomial denominator bit length: **plausible new analytic/algebraic lemma**, strongly suggested by small \(B\) experiments; still requires a proof for all \(h\) and an efficient construction avoiding the exponential \(B^h\) row count. The lattice underlying Lemma 6.1 is a square lattice with orthogonal basis \((A,-1),(1,A)\) of squared length \(B\), so every residue has a representative of squared norm \(O(B)\); this motivates why \(B^2\) is likely far from minimal, but converting covering-radius intuition into a common-weight functional for all \(h\) is nontrivial.
* \(Y^4\to Y^3\): requires partial savings over half the levels; no natural theorem identified.
* \(Y^4\to Y^1\): speculative.
* Changing internal radix, or claiming \(B^2\to B\) without a new weight lemma: **accounting error/no-go**.

### 2.4 Local interval/Gaussian cost \(n^{d/2}\)

**Exact source.** In Theorem 9.1, for \(d\) intervals the number of scale groups is (9.3)
\[
N_G=\prod_{i=1}^d(1+2J_i)\le \bigl[O(1+\log_2(2L)+\log_2(n+2))\bigr]^d,
\]
with \(J_i=\lceil\log_2(2A_0L_i)\rceil\). Since the largest interval lengths satisfy \(\log_2(2L)=O(X_n)=O(\sqrt{n\log_2 n})\), we have
\[
N_G \le (O(X_n))^d
= n^{d/2}(\log_2 n)^{O(d)}.
\]
The \((\log_2 n)^{O(d)}\) factor has logarithm \(O(d\log\log n)=O(\sqrt{n/\log n}\log\log n)=o(\sqrt n)\), hence is absorbed in \(D^*\). The remaining factor is \(n^{d/2}=2^{(d/2)\log_2 n}\). With \(d\sim\alpha\sqrt{n/\log_2 n}\), this contributes \(\alpha/2\) to \(\log_2T/X_n\). The \(d\) intervals are the at most \(d\) affine interval tests produced by Lemma 6.3 in the completely separated terms of the signed differences; they are indexed by the quotient factors \(C_{b_\nu,w_\nu}\) in (4.6), of which there are \(h_1\le d\).

Note carefully what **does not** cause the \(n^{d/2}\) factor:

* The dimension \(s=O(\sqrt n)\) of the unrestricted lattice Gaussian in Theorem A.1 contributes \(2^{O(s)}=D^*\), not \(n^{d/2}\).
* The short-box variables from Lemma 9.2 (\(m=2d\)) contribute \(2^{O(d\log\log n)}=D^*\), not \(n^{d/2}\).
* The requested precision \(M\), the negative minimum bound \(b\), and the Gaussian mass bound \(\log B^*\) are polynomial in \(n\); changing them or using lower precision only affects the \(n^{O(1)}\) factor, not the \(q=1/2\) exponent. In particular, lowering precision cannot reduce \(n^{d/2}\).
* The dyadic smoothing itself needs \(\log_2 L_i\) scales per interval because the smoothed indicator is localized to shells of width \(2^{-j}\) around the two endpoints; to make the Gaussian tail \(<2^{-M}\) at distance \(1/2\) from a half-integer endpoint one takes final width \(\sigma\sim1/A_0\) with \(A_0\approx\sqrt M\operatorname{poly}(n)\). Hence \(J_i\approx\log_2 L_i+O(\log n)=O(X_n)\), and the product over \(d\) independently chosen scale tuples gives \(N_G\). Changing the constant in \(\log_2L\) or the precision scale only changes lower-order \(O(d\log\log n)\) terms, not the \(n^{d/2}\) exponent.

**Routes to reduce \(q\).**

* **\(q=1/2\to1/4\) (scenario "reduce \(n^{d/2}\) to \(n^{d/4}\)").** One needs a joint evaluation theorem for boxes with \(d\) interval constraints replacing the tensor-product scale enumeration \(N_G=\prod_i(1+2J_i)\) by about
  \[
  \prod_{i=1}^{d/2}(1+2J_i)\quad\text{or}\quad (\log L)^{d/2},
  \]
  or more generally by \(O(J)^{d/2}\operatorname{poly}(n)\) terms. A concrete possible formulation: a paired-interval smoothing lemma in which, for any two affine coordinates and two intervals, the product of indicators is represented as a sum of \(O(J)\) Gaussian sums with rational quadratic phases at precision \(2^{-M}\) (instead of \(O(J^2)\)), and then apply it to \(d/2\) pairs. Because the two constraints are independent affine forms, the current product basis gives \(J^2\) localized shell pairs; achieving \(O(J)\) requires a genuinely non-tensor representation (e.g. contour/rational approximation or multi-scale quadrature in two variables). This is a **substantial new analytic lemma**, not a precision or dimension tweak.
* **Alternative: encode scale indices as short-box variables.** Lemma 9.2 already sums over box variables without enumerating box volume; if the dyadic scale choices \(j_i\) could be encoded as extra short variables with quadratic phases and polynomial-size bounds, the factor \(N_G\) could be absorbed into the \(2^{O(d\log\log n)}=D^*\) term. However the scale enters the smoothed argument as \((p_i(z)-e_i)2^{j_i}/L_i\), which is exponential in \(j_i\), not quadratic/affine in \(j_i\); replacing \(2^{j_i}\) by a continuous variable loses exactness/dyadic structure. A new algebraic encoding would be needed. If it worked and removed \(N_G\) altogether (leaving only \(n^{O(1)}\) per tuple total, i.e. \(q=0\)), the optimization would change qualitatively: one could let \(\alpha\) grow slowly (up to the \(d\le a\) and hidden \(2^{O(d\log\log n)}\) limits) and drive the bound below \(L[1/2]\) (sub-\(L[1/2]\)). That is far beyond the present lemmas.
* **Batching frequency tuples or nodes.** The \(N_G\) factor is inside Theorem 9.1 per call. Frequency tuples in Prop. 8.1 correspond to different quadratic phases/outer coefficients; the scale groups in Theorem 9.1 correspond to different interval width choices. Processing them sequentially already avoids multiplying their storage; the total time is the product \(N_f N_G\sim Y^4n^{d/2}\) times a single \(D^*\)-sized workspace. Interchanging the sums so that all frequency tuples share one scale interpolation would require the interval-evaluation algorithm to be linear in a vector of phases and to share its Gaussian lattice calls; a single unrestricted Gaussian sum cannot simultaneously carry independent outer coefficient vectors for \(Y^4\) different phases without doing \(Y^4\) work at the inner level. No easy batching gain is visible.
* **Lower precision, faster theta/Gaussian dimension constants, tree balancing.** These change \(D^*\) or \(n^{O(1)}\), not \(q=1/2\). Appendix A already uses \(2^{O(s)}\) (better in \(s\) than \(2^{O(s\log s)}\)); improving its constant affects hidden \(D^*\) and finite sizes, not the leading \(L[1/2]\) coefficient.
* **Special small \(d\):** at \(d=1\), \(n^{d/2}=\sqrt n\) is polynomial; the exponential \(n^{d/2}\) arises because \(d\asymp\sqrt{n/\log n}\). One cannot simply choose a small constant \(d\) and absorb the \(Y\)-cost, because \(Y\sim2^{n/d}\) would then have \(\log_2Y\sim n\gg X_n\). The tradeoff is exactly the \(\alpha\) optimization.

**Plausibility classification.**

* \(q:1/2\to1/4\) via a joint/paired box-smoothing theorem: **plausible as a new theorem but substantial**; it would be the largest single-constant gain among the non-speculative scenarios (\(\sqrt{12}\to\sqrt6\), 29.3%).
* \(q:1/2\to1/3\) or \(1/8\): intermediate/very strong variants of the same new idea.
* Lowering precision, shrinking dimension constants, improving Appendix A, or re-budgeting \(D^*\) to reduce \(n^{d/2}\): **no-go/accounting error** for leading \(q\).
* Claiming \(q=0\) from the existing Theorem 9.1: **not justified**; would require eliminating the \(d\)-fold scale product entirely.

### 2.5 Master scenario table

All entries use the generalized formula \(c(\alpha)=\max\{P_{\rm out}/\alpha,\,P_{\rm loc}/\alpha+q\alpha\}\). "Tie" means both terms equal at \(\alpha^*\). Gains are relative to baseline \(\sqrt{12}\).

| Scenario / change | \((P_{\rm out},P_{\rm loc},q)\) | \(\alpha^*\) | \(c^*\) | Active terms | Gain | Status |
|---|---:|---:|---:|---|---:|---|
| Baseline (paper) | \((10,6,\tfrac12)\) | \(\sqrt{12}\) | \(\sqrt{12}\approx3.46410\) | \(P_{\rm loc}\) only | — | reference |
| Remove single-tape space multiplier (multi-tape/unit array access) | \((8,6,\tfrac12)\) | \(\sqrt{12}\) | \(\sqrt{12}\) | \(P_{\rm loc}\) only | 0 | model change; no leading gain alone |
| Fast outer series only, e.g. \(p:8\to6\) or \(p:8\to4\) | \((8,6,\tfrac12)\) or \((6,6,\tfrac12)\) | \(\sqrt{12}\) | \(\sqrt{12}\) | \(P_{\rm loc}\) only | 0 | plausible lemma; prerequisite for \(l=2\) |
| Partial space \(s:2\to1\), no recompute | \((9,6,\tfrac12)\) | \(\sqrt{12}\) | \(\sqrt{12}\) | \(P_{\rm loc}\) only | 0 | unlikely without model change |
| \(P_{\rm loc}:6\to5\) via \(l=4\to3\) | \((10,5,\tfrac12)\) | \(\sqrt{10}\) | \(\sqrt{10}\approx3.16228\) | tie \(P_{\rm out}=2P_{\rm loc}\) | 8.71% | partial short-weight lemma (no simple construction) |
| \(P_{\rm loc}:6\to5\) via node calls \(r=2\to1\) | \((10,5,\tfrac12)\) | \(\sqrt{10}\) | \(\sqrt{10}\approx3.16228\) | tie | 8.71% | structural hypothetical, not immediate |
| Frequency \(Y^4\to Y^2\) (\(l:4\to2\), short-weight lemma) | \((10,4,\tfrac12)\) | \(\sqrt{12}\) | \(10/\sqrt{12}=\frac5{\sqrt3}\approx2.88675\) | tie (outer now binds) | 16.67% | plausible new lemma |
| Above + outer \(P_{\rm out}\le8\) (\(K^4\to K^3\) so \(p\le6\), or no space multiplier) | \((8,4,\tfrac12)\) | \(\sqrt8\) | \(\sqrt8=2\sqrt2\approx2.82843\) | tie \(P_{\rm out}=2P_{\rm loc}\) | 18.35% | best candidate within same degree structure |
| Above with partial space \(s=1\) only | \((9,4,\tfrac12)\) | \(\sqrt{10}\) | \(9/\sqrt{10}\approx2.84605\) | tie | 17.84% | illustrates outer slope once \(P_{\rm out}>8\) |
| Frequency \(Y^4\to Y\) (\(l:4\to1\), speculative both savings) | \((10,3,\tfrac12)\) | \(\sqrt{14}\) | \(10/\sqrt{14}\approx2.67261\) | tie | 22.85% | very speculative |
| Above + outer \(P_{\rm out}\le6\) | \((6,3,\tfrac12)\) | \(\sqrt6\) | \(\sqrt6\approx2.44949\) | tie | 29.29% | doubly speculative |
| Interval factor \(q:\tfrac12\to\tfrac13\) | \((10,6,\tfrac13)\) | \(3\sqrt2\approx4.24264\) | \(2\sqrt2\approx2.82843\) | \(P_{\rm loc}\) only | 18.35% | new joint-box lemma (partial) |
| Interval factor \(q:\tfrac12\to\tfrac14\) (\(n^{d/2}\to n^{d/4}\)) | \((10,6,\tfrac14)\) | \(2\sqrt6\approx4.89898\) | \(\sqrt6\approx2.44949\) | \(P_{\rm loc}\) only | 29.29% | substantial new analytic lemma |
| Interval factor \(q:\tfrac12\to\tfrac18\) | \((10,6,\tfrac18)\) | \(4\sqrt3\approx6.92820\) | \(\sqrt3\approx1.73205\) | \(P_{\rm loc}\) only | 50.00% | very strong new lemma |
| \(l:4\to2\) and \(q:\tfrac12\to\tfrac14\), original outer | \((10,4,\tfrac14)\) | \(2\sqrt6\approx4.89898\) | \(5/\sqrt6\approx2.04124\) | tie | 41.07% | combined new lemmas |
| Above + outer \(P_{\rm out}\le8\) | \((8,4,\tfrac14)\) | \(4\) | \(2\) | tie \(P_{\rm out}=2P_{\rm loc}\) | 42.26% | combined strong scenario |
| \(l:4\to1\) and \(q:\tfrac12\to\tfrac14\), original outer | \((10,3,\tfrac14)\) | \(2\sqrt7\approx5.29150\) | \(5/\sqrt7\approx1.88982\) | tie | 45.45% | speculative |
| Above + outer \(P_{\rm out}\le6\) | \((6,3,\tfrac14)\) | \(\sqrt{12}\) | \(\sqrt3\approx1.73205\) | tie | 50.00% | speculative |
| Space recomputation tradeoff: \(s'=s\), \(p\mapsto p+2-s'\) | \((p+2,6,\tfrac12)\) | \(\sqrt{12}\) | \(\sqrt{12}\) | \(P_{\rm loc}\) only | 0 | \(P_{\rm out}=p+s\) invariant |

### 2.6 Classification: accounting errors, model changes, plausible lemmas

* **No-go / accounting errors for leading constant:**
  * Changing \(a=c\sqrt n\), ceiling choices, radix \(B\), internal low-level radix, or block counts (only \(o(X_n)\) or hidden \(D^*\)).
  * Reducing \(Y^{10}\) or \(Y^8\) alone (outer term is inactive for all \(P_{\rm out}\le12\) while \(P_{\rm loc}=6\)).
  * Lowering precision or re-budgeting polynomial \(n^{O(1)}\) factors to try to reduce \(n^{d/2}\) (the \(q=1/2\) exponent comes from the \(d\)-fold interval-scale product, not precision).
  * Reducing Gaussian dimension constants or Appendix A exponents (already \(2^{O(s)}\), hidden in \(D^*\)).
  * Letting \(a\) fall to \(O(\sqrt{n/\log n})\) so \(B\) becomes an \(L[1/2]\)-scale number: this does not eliminate costs, it makes table lengths, \(B^2\) weights, and \(aB\)-type query scans leading, invalidating the displayed cost model.
* **Model-level (not a theorem about the single-tape algorithm):** removing the space multiplier \(S\) from outer access costs via multi-tape/unit-cost storage. It is useful only after the local \(Y\)-exponent is reduced.
* **Plausible new lemmas:**
  * Short-weight Lemma 6.1 support \(H_h=O(B\operatorname{poly}(h,\log B))\), giving \(Y^4\to Y^2\) (well supported by small probes, requires proof and efficient construction).
  * Fast formal-series computation \(K^4\to K^3\) or \(K^{2+o}\), giving outer \(p\le6\) (standard power-series/Newton techniques; easy compared with the other lemmas).
  * Joint/paired interval smoothing \(N_G\lesssim(\log L)^{d/2}\), giving \(q=1/4\) (substantial analytic work).
* **Speculative / structural:** reducing node count \(Y^2\to Y\) or degree \(K\) itself, \(l:4\to1\), \(q\le1/4\) beyond pairing, or \(q=0\). These need a qualitatively new representation or algorithm, not a refinement of the existing proof.

---

## 3. Simpler sub-cases, special curves, and changing the rate

### 3.1 Fixed characteristic, prime field, small extension, special curves

The leading constant \(\sqrt{12}\) is independent of the characteristic, field representation, and curve family for the general worst-case algorithm:

* **Characteristic \(2\) and \(3\), and general finite fields.** The cost factors \(Y^8,Y^2,Y^4,n^{d/2}\) come from the rational/net/theta identities (Sections 3–7), which are proved uniformly over \(\mathbb Z\) and all characteristics; the only characteristic-dependent work is p-adic lifting in Section 7 and \(p\)-primary removal in §4.1, both polynomial/\(D^*\)-bounded. Field arithmetic in a power basis has polynomial bit cost \(n^{O(1)}\) (or \(m^{O(1)}\) with \(n\asymp m\log p\)), already hidden in the \(n^{O(1)}\) factor of Theorem 9.1. No leading constant is saved by fixing characteristic.
* **Prime fields \(q=p\).** Extension degree \(m=1\) makes field operations cheaper by polynomial factors, and Schoof/point counting is polynomial bit time regardless. This changes only hidden \(n^{O(1)}\) constants. The order/search query structure is unchanged in the worst case. If the input additionally promises a prime-order curve with known order (not in the paper's specification), one can skip the order-search stage and primary decomposition; but the number of search spheres for the logarithm is still bounded by \(D^*\) up to polynomial/exponential subfactors, so the log of that saving is at most \(O(\sqrt n)\) or \(O(\log n)=o(X_n)\), not a leading-constant reduction. If the order is smooth, Pohlig–Hellman solves in polynomial time; that is a special-instance shortcut outside the generic worst-case search, not a constant improvement of the \(L[1/2]\) algorithm.
* **Small extension degree / fixed characteristic \(p\).** Fixed small extension degree or fixed \(p\) again changes only polynomial field-arithmetic factors. For fixed characteristic and growing extension degree, other algorithms (function-field/AG, Frobenius, index calculus) may have different complexity, but they are not a variant of this algorithm; a worst-case bound over all curves still requires handling the hard prime-order-like subgroup cases. Special curves with small embedding degree reduce via pairings/MOV to finite-field DLP, and supersingular curves have quasi-polynomial attacks; these are special-case algorithms, not leading-constant savings of Zhang's general method.
* **The only potential leading-level savings from a promise/restriction** would be removing whole factors of the algorithm (e.g. if the curve/order promise eliminates the need for one of the \(Y\)-powers or all \(d\) quotient intervals). Merely simplifying arithmetic, point counting, or characteristic-specific exceptional branches only affects hidden \(D^*\)/polynomial factors. For the generic prime-order curve over a prime field, none of the dominant cost factors disappears, so the leading constant stays \(\sqrt{12}\) under the same proof structure.

### 3.2 Can simple changes give \(L[1/2,c<\sqrt{12}]\) or \(L[1/2-\varepsilon]\)?

* **\(c<\sqrt{12}\).** Yes, but not by parameter tweaks. From \(c^*=\min_\alpha\max\{P_{\rm out}/\alpha,P_{\rm loc}/\alpha+q\alpha\}\):
  * reducing \(P_{\rm loc}=6\) to \(4\) (frequency \(Y^4\to Y^2\)) gives \(c=10/\sqrt{12}=2.88675\) alone; with \(P_{\rm out}\le8\) it gives \(\sqrt8=2.82843\);
  * reducing \(q=1/2\to1/4\) gives \(\sqrt6=2.44949\);
  * reducing \(P_{\rm loc}\) to \(5\) gives \(\sqrt{10}=3.16228\).
  In every case the exact bottleneck is the product/coefficient pair \((P_{\rm loc},q)\) in the local term \(N_0 L_0\); reducing only outer \(Y^{10}\) or hidden \(D^*\) factors cannot help until \(P_{\rm loc}<5\) (and then outer must be reduced too to avoid binding).
* **\(L[1/2-\varepsilon]\) (exponent \(o(X_n)\), or \(c\to0\)).** In this model, \(c(\alpha)>0\) for any fixed \(q>0\) and \(P_{\rm loc}>0\) because one can vary only the constant \(\alpha\) of \(d\). Even if one lets \(d\) grow with \(n\) (i.e. \(\alpha\to\infty\) while forcing constants to remain), the term \(q\alpha\) grows and the outer term \(P_{\rm out}/\alpha\) shrinks; their minimum is \(2\sqrt{P_{\rm out}q}\). To make the normalized log go to zero one needs either:
  1. \(q(n)\to0\) as \(n\to\infty\) (per-interval evaluation cost sub-polynomial after removing the \(d\)-fold scale product), or
  2. eliminate the dependence on the number of base-\(Y\) digits/queries entirely (which is the source of \(Y\) and of the \(P_{\rm loc}/\alpha\) tradeoff), or
  3. use a different algorithm (special curves/pairing/function-field/index calculus).
  No simple optimization of \(Y,B,D^*,d,a,g\) achieves this: for every fixed exponent pair \(P_{\rm out},P_{\rm loc}>0\) and \(q>0\), the minimum over \(\alpha>0\) is a positive constant times \(X_n\). In particular, replacing \(Y\) by a smaller radix via a larger \(a\) fails because \(Y\) is controlled by \(d\) (the number of base-\(Y\) digits/interval quotient factors); shrinking \(d\) increases \(\log Y\) and the local \(n^{d}\)-type cost. The exact bottlenecks that must be changed are: (i) the **quadratic scale product** \((\log L)^d\sim n^{d/2}\) in Theorem 9.1/9.2 (for \(q\)), or (ii) the **exponential/geometric index and quadratic exponent structure** producing \(Y^2\) node/degree factors and \(Y^4\) table products in Sections 6–8 (for \(P_{\rm loc}\)). Reducing \(D^*\) or outer series work alone leaves the leading \(c\) unchanged.

---

## 4. Best candidate improvement, falsifiable checks, and stopping rules

### 4.1 Candidate theorem statements

The recommended minimal target combines two independently falsifiable statements.

**Theorem S (Short common weights; replacement for Lemma 6.1 support bound).**
Let \(A\ge2\) be even, \(B=A^2+1\). For every \(h\ge1\) and \(H=H(h,B)\) there exist rational numbers \(c_0,\dots,c_H\) such that
\[
\sum_{j=0}^H c_j a_j(z)=1\qquad\text{for all }z\in(\mathbb Z/B\mathbb Z)^h,
\]
with
\[
H(h,B)\le C\,B\,\operatorname{poly}(h,\log(B+h))
\]
for an absolute constant \(C\), and such that a positive common denominator of \(c_0,\dots,c_H\) has bit length at most \((B+h)^{O(1)}\), computable deterministically in \((B+h)^{O(1)}\) bit operations. (Even \(H\le C h^c B\log^d(B+h)\) suffices for the leading reduction, since the polynomial/log factors product over the \(2g\) levels is absorbed in \(D^*\).)

If Theorem S holds, then in Prop. 8.1 every low-level table has length \(m_i+1\le H(h_i,B)+1\le B\cdot\operatorname{poly}(n)\), so
\[
N_f\le D^*(B\operatorname{poly}(n))^{2g}
=D^*B^{2g}\operatorname{poly}(n)^{2g}=D^*Y^2,
\]
since \(\operatorname{poly}(n)^{2g}\) has log \(2g\,O(\log n)=\operatorname{poly}(\log n,\log\log n)\ll\sqrt n\). Thus Lemma 10.3 becomes
\[
L_0\le D^*Y^2n^{d/2},
\]
and the local term becomes \(N_0L_0=Y^4n^{d/2}\) in place of \(Y^6n^{d/2}\). With the paper's outer term this gives \(c^*=10/\sqrt{12}=2.88675\) at \(\alpha^*=\sqrt{12}\); it also makes Theorem S+outer-fix reach \(\sqrt8\).

**Theorem F (Outer formal-series fast evaluation).**
The five implicit unit series in §§5.2, 7.3 and the node evaluation/interpolation in §10.1 can be computed in \(D^*K^3\) record operations (even without fast multiplication), or \(D^*K^{2+o}\) (with Newton/fast series and fast multipoint evaluation/interpolation), using \(O(K)\) records. Concretely, one avoids recomputing the residual from scratch at every order and/or uses Newton iteration; Horner composition already costs \(O(K^3)\), naive Lagrange \(N^3=Y^6\), and Horner node evaluation \(NK=Y^4\) are also reduced or dominated. Then
\[
G\le D^*Y^6\quad(\text{or }Y^{2+o}),
\]
so with space \(S\le D^*Y^2\), \(P_{\rm out}\le8\). Combined with Theorem S, \((P_{\rm out},P_{\rm loc},q)=(8,4,1/2)\), hence
\[
\alpha^*=\sqrt8,\qquad c^*=\sqrt8=2.82843.
\]
If Theorem F is not proven, the same threshold is reached by a genuine removal of the single-tape space multiplier \(S\) from outer access costs (multi-tape/unit-array-access model).

**Theorem J (Joint interval smoothing; optional larger gain).**
Replace the tensor-product scale enumeration \(N_G=\prod_{i=1}^d(1+2J_i)\) in Theorem 9.1/9.2 by a joint box-evaluation algorithm costing at most
\[
2^{O(s+d\log\log(n+4))}\operatorname{poly}(n)\,(\log_2(2L))^{d/2}
\]
(or by a sum of \(O((\log L)^{d/2}\operatorname{poly}(n))\) Gaussian sums with rational quadratic phases). Then per frequency tuple the local cost drops from \(D^*n^{d/2}\) to \(D^*n^{d/4}\) (up to hidden polylogs), i.e. \(q=1/4\). With baseline outer and \(P_{\rm loc}=6\), this gives \(\alpha^*=\sqrt{24}, c^*=\sqrt6=2.44949\); combined with Theorems S and F it gives \((8,4,1/4)\), \(\alpha^*=4\), \(c^*=2\).

**Full accounting under S+F (best within same structural degree).** With S and F:
\[
G\le D^*Y^6,\quad S\le D^*Y^2,\quad N_0\le D^*Y^2,\quad
L_0\le D^*Y^2n^{d/2},\quad S_0\le D^*.
\]
Lemma 10.4 gives
\[
T\le D^*\Bigl[(Y^6+Y^2)Y^2+1+(Y^6+Y^2)(1+Y^2)+Y^2(Y^2n^{d/2}+1)(1+1)\Bigr]
\le D^*\bigl(Y^8+Y^4n^{d/2}\bigr).
\]
At \(\alpha=\sqrt8\), \(d\sim\sqrt8\sqrt{n/\log_2 n}\),
\[
\frac{\log_2(Y^8)}{X_n}\to\frac8{\sqrt8}=\sqrt8,\qquad
\frac{\log_2(Y^4n^{d/2})}{X_n}\to\frac4{\sqrt8}+\frac{\sqrt8}{2}
=\sqrt2+\sqrt2=\sqrt8.
\]
Both terms tie at \(\sqrt8\), and all lower terms are \(D^*Y^6,D^*Y^4,D^*Y^2\) or polynomial, strictly below. This is a full stopping check for the S+F theorem.

### 4.2 Smallest falsifiable check and observed probe

The smallest falsifiable subcost for the best candidate is the finite linear-algebra probe of Theorem S already run in §2.3. It tests exact consistency of \(\sum_{j\le H}c_j a_j(z)=1\) for small \(B=A^2+1\) and \(h\), and directly measures the minimal support \(H_{\min}(B,h)\) versus the paper's \(H_h=\lfloor(4/3)hB^2\rfloor\). It falsifies a linear-in-\(B\) short-weight theorem if for fixed \(h\) or moderate \(h\) the observed \(H_{\min}\) grows like \(B^{1+\delta}\) with \(\delta>0\) matching the quadratic bound, and it supports the theorem if \(H_{\min}/B\) stays polynomial in \(h\) across \(B=5,17,37,65,\dots\).

Observed results (modular consistency over three primes, all agreeing):

* \(B=5\): \(H_{\min}=h\) for \(h=1,2,3,4,5,8,10\) (special transitivity).
* \(B=17\): \(H_{\min}=5,10,31\) for \(h=1,2,3\) (vs 385, 771, 1156).
* \(B=37\): \(H_{\min}=13,40\) for \(h=1,2\) (vs 1825, 3651).
* \(B=65\): \(H_{\min}=29\) for \(h=1\) (vs 5633).

Next cheapest exact checks:

1. Do exact rational verification for \((B,h,H)=(17,3,30)\) (inconsistent) and \((17,3,31)\) (consistent), and recover a rational solution with denominator bit length; verify the denominator bit length is polynomial in \(B+h\) as required by Lemma 6.1.
2. Compute \(H_{\min}(17,h)\) for \(h=4,5\) (using multiset row compression; number of row polynomials is \(\binom{B+h-1}{h}\), not \(B^h\)) and \(H_{\min}(B,2)\) for \(B=65\) to fit the growth in \(h\) and \(B\). Stopping/acceptance test: if \(H_{\min}(B,h)/(B\operatorname{poly}(h,\log B))\) appears bounded over these \(B,h\), invest in proving Theorem S; if it grows like \(B\cdot f(h)\) with superpolynomial \(f\) or like \(B^{1+\delta}\) with \(\delta\) not decreasing, reject the linear-\(B\) route and fall back to weaker levels (e.g. \(Y^3\)) or to Theorem J.
3. For Theorem F, no new analysis is needed beyond formalizing Newton/truncated-series cost \(O(K^3)\) or \(O(K^2)\); the stopping rule is simply: verify each of the five series operations in §5.2/§7.3 has truncated Newton complexity \(O(M(K))\) or coefficient recurrence \(O(K^3)\), with no hidden composition of degree \(>3\) in \(K\). This is a finite algebraic check and immediately yields \(P_{\rm out}=8\).
4. For Theorem J, the smallest falsifiable target is the two-interval case \(d=2\): determine whether the product \(1_{I_1}(p_1(z))1_{I_2}(p_2(z))\) can be represented at precision \(2^{-M}\) as a sum of \(O(J\operatorname{poly}(n))\) localized Gaussian/quadratic-phase terms (rather than \(\Theta(J^2)\)). A toy numerical/grid experiment for small \(J\) can test whether a non-tensor representation of the product of two dyadic shell expansions has rank \(O(J)\) or intrinsically requires \(\Theta(J^2)\) linearly independent shell-pair terms; if the latter, the tensor-product obstruction is genuine and Theorem J needs a different mechanism (e.g. scale-as-short-variable encoding).

### 4.3 Exact finite parameter/cost table under the same proof dependencies

To show the improvement is not just an asymptotic artifact and to check rounding/ceiling effects, here is a finite table of the normalized principal exponent
\[
c_{\rm eff}(n)=\frac{\max\{P_{\rm out}\log_2Y,\;P_{\rm loc}\log_2Y+qd\log_2 n\}}{X_n}
\]
using the paper's rule \(a=\lceil\sqrt n\rceil,g=\lceil a/d\rceil\) and the "multiple-\(a\)" finite optimization \(a=gd\) with \(g=\lceil a_0/d\rceil\), \(B\) from \(A_{\rm rad}=2^{\lceil n/(2a)\rceil}\), and \(D^*=1\) (i.e. tracking only the displayed terms). Here \(n=2^k\) means a \(2^k\)-bit field size, not \(q=2^k\).

| Scenario | theoretical \(c^*\) | \(n=2^{16}\): rule / mult-\(a\) | \(n=2^{24}\): rule / mult-\(a\) | \(n=2^{32}\): rule / mult-\(a\) |
|---|---:|---:|---:|---:|
| Baseline \((10,6,\tfrac12)\) | \(3.46410\) | \(5.0000 / 3.4688\) | \(4.1820 / 3.4643\) | \(3.8534 / 3.4641\) |
| Short-weight \(l=2\): \((10,4,\tfrac12)\) | \(2.88675\) | \(5.0000 / 2.8906\) | \(4.0825 / 2.8870\) | \(3.5355 / 2.8868\) |
| Short-weight + outer \(P_{\rm out}=8\): \((8,4,\tfrac12)\) | \(2.82843\) | \(4.0000 / 2.8438\) | \(3.2660 / 2.8290\) | \(2.8285 / 2.8285\) |
| Interval \(q=1/4\): \((10,6,\tfrac14)\) | \(2.44949\) | \(2.7266 / 2.4570\) | \(2.4495 / 2.4495\) | \(3.5355 / 2.4495\) |

At these finite sizes the paper's ceiling \(g=\lceil a/d\rceil\) can add a large slack \(O(n/a)\) to \(\log_2Y\) (e.g. at \(n=2^{16}\), baseline \(\log_2Y=512\) with the paper rule versus \(296\) with \(a=gd\)). The normalized values with mult-\(a\) already approach the theoretical constants while the paper-rule values converge more slowly; both have the same limit as \(k\to\infty\). This table is a verifiable falsifiable check of the cost accounting: changing only the parameter rule cannot beat the theoretical \(c^*\) of a scenario, and the predicted reductions survive finite ceilings and integer \(d\) rounding. It does not constitute a concrete bit-operation implementation because the constants hidden in \(D^*\) are not tracked.

### 4.4 Stopping rule and non-claims

* **Stop and promote Theorem S** once a construction/proof achieves \(H_h\le B\operatorname{poly}(h,\log B)\) with polynomial denominator bits and deterministic \((B+h)^{O(1)}\) running time, or once exact rational probes plus a structural proof show such a bound for all \(h\). Then combine with the routine Theorem F (outer \(K^4\to K^3\)): the machine/algorithm bound improves from
  \[
  D^*(Y^{10}+Y^6n^{d/2}),\quad \alpha^*=\sqrt{12},\quad c^*=\sqrt{12}
  \]
  to
  \[
  D^*(Y^8+Y^4n^{d/2}),\quad \alpha^*=\sqrt8,\quad c^*=\sqrt8\approx2.82843,
  \]
  a 18.35% reduction in the \(L[1/2]\) constant under the same proof dependencies. Without Theorem F (or without removing the single-tape space multiplier), Theorem S alone gives \(D^*(Y^{10}+Y^4n^{d/2})\), \(\alpha^*=\sqrt{12}, c^*=10/\sqrt{12}\approx2.88675\) (16.67% reduction).
* **Stop and pursue Theorem J** only if a joint box-smoothing construction gives a real reduction from \((\log L)^d\) to \((\log L)^{d/2}\) (or better) with quadratic phases and polynomial precision; this would improve the baseline to \(c^*=\sqrt6\approx2.44949\) at \(\alpha^*=\sqrt{24}\) (29.29%), and combined with S+F to \(c^*=2\) at \(\alpha^*=4\).
* **Do not claim** a leading-constant reduction from outer-only optimizations, precision reductions, field/curve specializations, or a change of radix; do not claim \(L[1/2-\varepsilon]\) or any \(O(n^{1/3})\)/ECDLP consequence from the scenarios here. In particular all positive-\(q\), positive-\(P_{\rm loc}\) scenarios remain \(L[1/2,c]\) with \(c\ge c^*>0\); reaching \(L[1/2-\varepsilon]\) requires eliminating the \(n^{d}\)-type scale product or changing the algorithm class.

---

### File list

* `PAPER_HILLCLIMB_IMPROVEMENTS.md` (this file; only file created/modified).
