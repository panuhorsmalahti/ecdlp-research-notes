# CODEX9_INTERVAL_PRUNING_OPTION.md

**Deliverables.** `CODEX9_INTERVAL_PRUNING_OPTION.md` (this note),
`codex9_interval_pruning.py`, `codex9_interval_pruning_output.txt`.
No existing workspace file was modified. The deterministic script,
using Python 3.13 with `numpy`, `sympy`, and `mpmath` (all already installed),
runs in **20.3 s** on this machine; the full transcript is in
`codex9_interval_pruning_output.txt`. All arithmetic claims below are either
exact rational/integer or outward-rounded interval arithmetic; no
`O(n^(1/3))`, practical ECDLP, or subcubic-query claim is made.

---

## 0. Verdict

| Route | Toy verdict | Main obstruction / status |
|---|---|---|
| **(a) Interval pruning** keeping cone-difference sides together through §9 | Recursive completed-square + Gaussian-mass bound is **valid** as a certified subtree relaxation. On generic 2/4-wedge toys it prunes 81–82% of leaves. | **No uniform worst-case saving on all-middle groups.** If boundary affine forms share a feasible *real* point (here a half-integer point missed by the lattice), every common-side leaf has exact real minimum \(m=0\) and envelope bound \(25^d\) times mass bound \(\gg 2^{-M}\). All \(\prod_i(J_i+1)\) common-side leaves survive (2401/2401 in the 4-wedge toy); this is a constant fraction of \(N_G=\prod_i(1+2J_i)\), with the same \(d\log J\sim\frac d2\log_2 n\) scale. Thus \(w=1/2\) is not reduced by this relaxation. Exact rational/interval comparisons are needed; condition number grows like \(M_{\rm par}^2\). |
| **(b) Residue-independent shell functional** \(H'=B^{\gamma+o(1)}\operatorname{poly}(h)\) | **Exact minimal cutoffs are much smaller than Zhang's theta bound** on the requested small grid: \(H_{\min}=1,2,3\) (\(A=2\)), \(5,10,31\) (\(A=4\)), \(29,98,477\) (\(A=8\)) for \(h=1,2,3\). All satisfy \(H_{\min}\le\lfloor B^{1.5}\rfloor\), so \(\gamma=1.5\) is **not refuted** by \(A\le8,h\le3\). | **No evidence for a uniform \(\gamma\le1.5\).** For \(h=2\), \(H_{\min}/B^2\) is \(0.02320\) at \(A=8\) and \(0.02229\) at \(A=16\) (our extra probe); for \(h=3\), \(H_{\min}/B^2\) is \(0.1073\) at \(A=4\) and \(0.1129\) at \(A=8\). A roughly \(c_hB^2\) law gives \(\gamma_{\rm eff}\to2\) asymptotically and \(H_{\min}>B^{1.5}\) once \(B\gtrsim c_h^{-2}\). Dense rational reconstruction cost is already non-trivial at \(A=8,h=3\) (478/478 nonzero weights, 71-bit denominators, 8 modular primes). |
| **Leading constants** | Exact formula \(\min_{\alpha>0}\max(u/\alpha,\,v/\alpha+w\alpha)\) verified. \(\gamma=1.5\) lowers \(v\) from 6 to 5 and gives **\(\sqrt{10}=3.1623\)**, the same as saving one local \(Y\). It **does not halve \(w\)**. Halving \(w\) to \(1/4\) independently gives **\(\sqrt6=2.4495\)**; both together give \(\sqrt5=2.2361\). | Improvements are conditional on every other charge (dimension, weights, precision, clearing denominators, interpolation multiplicities) surviving. No construction here establishes \(\gamma=1.5\) uniformly, let alone \(w=1/4\). |

---

## 1. Source facts used

From `CODEX_NEXT_IDEAS_9.md` A.3, Zhang's EC paper (§6.3, §9, Appendix A; local full text
`temp/opencode/ec_dlog_sqrt12_full.txt`), and
`PAPER_THETA_GAUSSIAN_IDEAS.md` §2.3/§6:

* **Lemma 6.1 / Example 6.2.** For even \(A\ge2\), \(B=A^2+1\), \(N_0=4B\),
  \(R(v,w)=\|v\|^2+\|w\|^2\), and
  \(a_j(z)=\#\{(v,w)\in\mathbb Z^{2h}:v+Aw\equiv z\pmod B,\ R(v,w)=j\}\),
  there exist rational \(c_0,\dots,c_{H_h}\) with \(H_h=\lfloor hN_0^2/12\rfloor\)
  such that \(\sum_{j\le H_h}c_ja_j(z)=1\) for every \(z\in(\mathbb Z/B)^h\).
  Example 6.2: \(A=2,B=5,h=2,H_2=66\), \(c_0=1,c_2=-15,c_{66}=1/3\),
  with \((a_0,a_2,a_{66})=(1,0,0)\) at \(z=0\) and \((0,1,48)\) at every other label.
  The norm-shell transform is
  \(\sum_z F(z)=\sum_{R(v,w)\le H_h}c_{R(v,w)}F(v+Aw\bmod B)\).
* **§6.3.** At each base-\(B\) level one quadratic ball \(R_j\le H_{h_j}\) replaces all
  coordinate residue constraints. Coordinate-level counts for the slope pieces are:
  ordinary theta \(g\); first difference \(\nu=0\): \((g,2g)\); middle difference \(j\):
  \((g,j,2g-j)\); last difference: \((g,g,g)\). The all-middle \(j=0\) group has both
  \(2g\) levels and \(d\) affine half-lines/intervals; interval lengths satisfy
  \(\log_2(2L)=O(X_n)\) with \(X_n=\sqrt{n\log_2 n}\).
* **§8.2, Proposition 8.1.** There are at most \(D^*Y^4\) evaluation calls per node:
  at most \(2g+2\) quadratic tables, each Fourier period \(L_i'=8h(m_i+1)\) with
  \(m_i\le H_{h_i}\sim h_iB^2\); \((B^2)^{2g}=B^{4g}=Y^4\). The precision, the
  negative-minimum parameter, and \(\log\|\text{mass}\|\) are polynomial in \(n\).
* **§9.** Theorem 9.1 evaluates a Gaussian sum with \(d\) rational affine intervals of
  length \(\le L\) to absolute error \(2^{-M}\) in time
  \(2^{O(s+d\log\log(n+4))}(1+\log_2(2L)+\log_2(n+2))^d n^{O(1)}\).
  §9.2 expands each interval indicator through dyadic scales
  \(\sigma_j=L/2^j\), \(J_i=\lceil\log_2(2A_0L_i)\rceil\), \(A_0^2\ge4T_0\),
  \(T_0=M+b+d+32\). Up to signs, each group factor is
  \(f_i(x_i)=F(x_i)-F(y_i)\) with \(y_i=x_i-1\) (coarse) or \(y_i=x_i/2\)
  (finer scales, one of two endpoints), and
  \(|f_i(x)|\le25e^{-\pi x_i^2/4}\). Number of groups
  \(N_G=\prod_i(1+2J_i)\le[O(1+\log_2(2L)+\log_2(n+2))]^d\).
  The smoothing error is at most \(d\,e^{-\pi A_0^2}<d\,2^{-4T_0}\).
* **§9.2–9.4 error ledger.** Extrapolation in \(\epsilon\): \(l_0=1024\Lambda_0\),
  \(\Lambda_0=M+b+5d+\lceil\log_2 N_G\rceil+32\), error
  \(N_G(2^{-10\Lambda_0}+2^{-6l_0})\); sum of absolute weights \(<2^{10l_0}\).
  \(t\)-interpolation: \(l_1=8(P+\lceil\log_2 B_2\rceil+32)\), outer weight
  \(\ell^1\) bound \(W_2=[2(A_1+l_1)]^{l_1}\), error \(2^{-P-12}\). Final rounding
  reserves \(2^{-M-2}\).
* **Appendix A, Theorem A.1.** Unrestricted positive-definite rational Gaussian
  sums in \(r\) variables to absolute error \(2^{-P}\) in time and space \(2^{O(r)}\)
  times a polynomial in data length, precision, and negative-minimum bound \(b\).
  Completing the square is exact rational; outside factor modulus \(\le2^{5b}\);
  centered mass bounded using the inverse quadratic matrix.

---

## 2. Route (a): interval pruning formalization

Take one evaluation call of §9 (one scalar/tail/auxiliary node term):
\[
S=\sum_{z\in\mathbb Z^s}e^{-\pi G(z)}e(Q(z))
   \prod_{i=1}^{d}\mathbf 1_{[a_i,a_i+L_i)}(p_i(z)),
\]
with \(G(z)=z^{T}A_Gz+2l_G^{T}z+c_G\) positive definite and \(p_i(z)=b_i^{T}z+d_i\)
integral affine. Apply §9.2 telescoping as written (keeping both sides of every
endpoint/scale difference together):
\[
\pi_i\text{ has }m_i:=1+2J_i\text{ choices }g_i\in\{0,\text{left }1,\dots,\text{left }J_i,
\text{right }1,\dots,\text{right }J_i\}.
\]
Choice \(0\): scale \(\sigma=L_i\), endpoint half-integer \(e=\beta_i=a_i-\frac12\),
factor \(F(x)-F(x-1)\). Choice left/right at scale \(j\):
\(\sigma=L_i/2^j\), endpoint \(e=\beta_i\) or \(\beta_i+L_i\), factor
\(\pm(F(x)-F(x/2))\), with \(x=(p_i(z)-e)/\sigma\). For any leaf
\(g=(g_1,\dots,g_d)\),
\[
f_{i,g_i}(p_i(z))=F(x_i)\pm F(y_i),\qquad
|f_{i,g_i}(p_i(z))|\le25e^{-\pi x_i(z)^2/4}.
\]

**Completed squares for a prefix.** For a tree node after assigning choices
\(g_1,\dots,g_k\) to the first \(k\) intervals, put
\(x_i(z)=\alpha_i^{T}z+\beta_i\) with \(\alpha_i=b_i/\sigma_i\),
\(\beta_i=(d_i-e_i)/\sigma_i\), and
\[
H_P(z)=G(z)+\sum_{i=1}^{k}\frac{x_i(z)^2}{4}
      =z^{T}M_Pz+2l_P^{T}z+c_P,
\qquad
M_P=A_G+\frac14\sum_{i=1}^{k}\alpha_i\alpha_i^{T}\succ0.
\]
The exact real minimum is the rational number
\[
\mu_P=c_P-l_P^{T}M_P^{-1}l_P.
\]
(Exact implementation: solve \(M_Pu=l_P\) by rational elimination, then
\(\mu_P=c_P-l_P^{T}u\); this is what `min_H` computes.)

**Gaussian mass/tail bound.** For any shift \(z_0\),
\[
\sum_{z\in\mathbb Z^s}e^{-\pi(z-z_0)^{T}M_P(z-z_0)}
 \le \prod_{r=1}^{s}\Bigl(1+\sqrt{(M_P^{-1})_{rr}}\Bigr)
 \le \bigl(1+\sqrt{U_P}\bigr)^s,
\qquad U_P=\max_r(M_P^{-1})_{rr}.
\]
This follows by Poisson summation and the shifted 1-D bound
\(\sum_{n\in\mathbb Z}e^{-\pi a(n-\mu)^2}\le a^{-1/2}(1+\sqrt a)=1+a^{-1/2}\)
(equivalently sequential 1-D summation with conditional variances
\(\le(M_P^{-1})_{rr}\)). It is certified with outward-rounded interval arithmetic
in the code; the completed square is exact rational. Hence for every completion
of the prefix,
\[
|S_{\text{leaf}}|
 \le 25^{d}\sum_z e^{-\pi H_{\text{leaf}}(z)}
 \le 25^{d}e^{-\pi\mu_P}\bigl(1+\sqrt{U_P}\bigr)^s.
\]
Using the unassigned factors' trivial bound \(|f_i|\le1\), the sharper valid
prefix bound uses only the \(k\) assigned factors:
\[
|S_{\text{subtree}(P)}|
 \le \underbrace{\Bigl(\prod_{i=k+1}^{d}m_i\Bigr)}_{\text{descendant count}}
   25^{k}e^{-\pi\mu_P}\bigl(1+\sqrt{U_P}\bigr)^s
 =: U_P^{\rm sub}.
\tag{A.1}
\]
The script uses (A.1); using \(25^d\) for all prefixes is also valid but weaker.

**Global absolute error allocation.** Let \(\varepsilon_{\rm prune}\) be the total
absolute error allowed for omitted leaves across one outer call:
\[
\sum_{\text{pruned }P}U_P^{\rm sub}\le\varepsilon_{\rm prune}.
\]
A greedy best-first DFS accepts a prefix for pruning only if its certified
upper bound fits in the remaining budget; the final sum of accepted IV bounds is
re-checked independently in the script. All pruning decisions are certified:
if \(U_P^{\rm sub}<\text{remaining}\), omitting the subtree changes the sum by at
most \(U_P^{\rm sub}\).

If pruning is applied to every inner evaluation, the global budget must be
divided by the multiplicities of the §9 outer machinery: at least
\(l_0\) \(\epsilon\)-nodes, \(l_1\) \(t\)-nodes, the absolute-weight sums
\(\sum|\omega_j|<2^{10l_0}\) and \(W_2=[2(A_1+l_1)]^{l_1}\), the \(2^d\) endpoint
choices (if not kept together), and auxiliary-prime counts from §8.1. A safe
choice is
\[
\varepsilon_{\rm prune}^{\rm (one\ call)}
 \le \frac{2^{-M-3}}{l_0\,l_1\,W_{\epsilon}\,W_2\,N_{\rm aux}},
\]
with the final rounding \(2^{-M-2}\) and smoothing/extrapolation errors already
bounded in §9.4. The extra precision bits for comparing bounds and for the
accumulator are polynomial in \(n\) (they add \(O(M+b+d+\log N_G+l_0\log l_0)\)
bits to the error ledger, not a new leading \(X_n\)-term). However the constants
in \(25^d\) and descendant factors must be paid before a subtree can be pruned.

**Keeping cone-difference sides together.** Each §9.2 factor is kept as the
difference \(F(x)-F(x-1)\) or \(F(x)-F(x/2)\) and bounded by
\(25e^{-\pi x^2/4}\); no expansion into separate single-\(F\) terms with
independent envelopes is required. The same absolute-value envelope is valid
for both signs and for analytically continued/lifted calls because only rational
quadratic/affine data change; the multiplier \(25^k\) and mass bound are
uniform. However the relaxation uses real minima, not integer-lattice minima.

---

## 3. Route (a): toy results (from `codex9_interval_pruning_output.txt`)

### A1. Exact completed squares and near-parallel conditioning

Forms \(p_1=Mz_1,\ p_2=Mz_1+z_2\), endpoints \(e=1/2\), \(\sigma=1\),
\(G=(2Mz_1-1)^2+4z_2^2\), common real boundary point \((z_1,z_2)=(1/(2M),0)\):

* \(M=10^4\): exact rational minimum \(=0\) (and \(H(z^*)=0\)); exact determinant
  bit length \(=31\); float \(\kappa_2(M)\approx1.062\times10^8\);
  \(\max_i(M^{-1})_{ii}=72/305\).
* Conditioning grows as \(M^2\); rational denominators/entries grow only like
  \(O(\log M)\) bits. Exact rational or outward-rounded interval minima are
  therefore cheap enough for small \(s\), but bare doubles cannot be trusted for
  pruning threshold/tie decisions in near-parallel wedges.

### A2. Exact small sum, telescoping leaves, Gaussian tails

\(s=1\), \(G=z^2/10\), \(Q=z^2/20\), \(p_1=z\) on \([0,4)\), \(p_2=2z\) on \([-1,3)\),
so the exact indicator support is exactly \(z=0,1\).

* Exact finite-support sum \(=1.69465423884133+0.225706844271226i\).
* Sum of all 121 leaf sums (indices \(J_1=J_2=5\), \(d=2\)) equals the directly
  telescoped smoothed sum: error \(1.568\times10^{-61}\).
* Smoothed vs exact indicator: error \(9.964\times10^{-24}\le
  d\,e^{-\pi A_0^2}=2.958\times10^{-22}\) with \(A_0=4\).
* Envelope check on all 121 leaves:
  \(|S_g|\le25^2e^{-\pi\mu_g}(1+\sqrt{U_g})\) (IV): **0 failures**,
  maximum ratio \(|S_g|/\text{bound}=4.68\times10^{-4}\).
* Pruning at budget \(2^{-12}=2.441\times10^{-4}\):
  \(N_G=121\), visited leaves 93, pruned leaves 28, pruned subtrees 28;
  actual omitted sum \(|.|=1.608\times10^{-9}\), certified IV omitted bound
  \(=2.381\times10^{-4}\le2.441\times10^{-4}\);
  \(|S_{\rm unpruned}-S_{\rm exact}|=1.608\times10^{-9}\le
  \) smoothing bound \(+\) pruning budget.

### A3. Generic 2- and 4-wedge pruning (naive vs pruned)

\(s=2\), \(G=4(z_1^2+z_2^2)\), intervals \([-4,4)\) on
\(p=(z_1,z_2)\) (d=2) and \(p=(z_1,z_2,z_1+z_2,z_1-z_2)\) (d=4),
\(A_0=8\), \(J_i=7\), budget \(2^{-12}\).

| d | naive leaves \(N_G\) | visited leaves | pruned leaves | pruned subtrees | IV omitted \(\le\) budget |
|---:|---:|---:|---:|---:|---|
| 2 | 225 | 41 (18.2%) | 184 | 72 | True |
| 4 | 50625 | 9751 (19.3%) | 40874 | 2136 | True |

So completed-square pruning is genuinely useful on generic instances (about 4/5
of the leaf count removed in this toy), but this is not uniform in the input.

### A4. All-middle tie counterexample: full scale product survives

**Boundary tie, d=2, s=2.** Let \(G=(2z_1-1)^2+(2z_2-1)^2\)
(min \(0\) at the non-integer point \(z^*=(1/2,1/2)\)), \(p_1=z_1,p_2=z_2\),
intervals \([1,1+L)\), whose lower endpoints are the half-integer boundary
\(\beta=1/2\). Thus at \(z^*\), for every common-side choice (coarse \(j=0\) or
left endpoint at any \(j=1,\dots,J\)), \(x_i(z^*)=0\), so \(\mu_P=0\) for all
prefixes and leaves in that branch.

| L | J | \(N_G\) | visited leaves | common-side leaves \((J+1)^2\) | pruned common prefix | IV bound of a common leaf |
|---:|---:|---:|---:|---:|---|---:|
| 4 | 6 | 169 | 80 | 49 | False | \(7.86\times10^2\) |
| 8 | 7 | 225 | 99 | 64 | False | \(7.86\times10^2\) |
| 16 | 8 | 289 | 119 | 81 | False | \(7.86\times10^2\) |

Budget is \(2.441\times10^{-4}\), so every common-side leaf bound is \(\sim10^6\)
times too large to prune even at the finest scale; no prefix in the common-side
subtree is pruned. The surviving count is \((J+1)^2\); its log ratio
\(\log(\text{common})/\log(N_G)\to1\), so the asymptotic cost scale
\(d\log J\sim\frac d2\log_2 n\) is unchanged (the fraction tends to \(2^{-d}\),
only a constant).

**Near-parallel boundary tie, d=4, s=2.** \(M=16\),
\(G=(2Mz_1-1)^2+4z_2^2\), forms \(p_k=Mz_1+kz_2\) \((k=0,1,2,3)\), intervals
\([1,1+4)\) with lower endpoint \(1/2\), common boundary point
\(z^*=(1/(2M),0)\). All four forms have nearly parallel coefficient vectors
\((M,k)\). Result: \(N_G=28561\); visited leaves 15402; pruned leaves 13159;
IV omitted bound \(\le\) budget True. All common-side \(x_i(z^*)=0\) exact
(all 4 forms, all choices), common-side surviving leaves
\(=7^4=2401/28561\), no common-side prefix pruned, and every common leaf IV
bound is at least \(8.6\times10^5\gg2.441\times10^{-4}\). Again the surviving
branch is a constant fraction \((\frac{7}{13})^4\) (relative to \(N_G\)) with the
same full \(d\log J\) scaling.

**Conclusion for all-middle groups.** The paper's §6.3 structure imposes no
nondegeneracy preventing several interval boundary hyperplanes from meeting at a
feasible real point (indeed half-integer endpoints naturally meet at
half-integer real points not in \(\mathbb Z^s\)). Whenever \(d\) common-side
boundary forms meet at a point where the \(G\)-dependent quadratic is small
(e.g. \(G(z^*)=0\)), the real-min relaxation sees \(\mu_P=0\) for every scale
assignment in that branch. Since \(25^d(1+\sqrt{U_P})^s>2^{-M}\) for large \(M\),
no leaf of this branch can be pruned. Thus the pruning relaxation gives **no
uniform worst-case reduction of \(w=1/2\)** for all-middle groups; it can only
remove leaves whose real minimum is genuinely large compared with \(M/\pi\).

---

## 4. Route (a): cost accounting and stopping rules

**Per-prefix cost.** Recomputing \(M_P^{-1}\), \(\mu_P\), determinant, and
diagonal inverse costs \(O(s^3)\) rational operations per node (or \(O(s^2)\)
with rank-one updates along a path). Input rational bit lengths are polynomial
in \(n\); for near-parallel coefficients the rational determinant bit length grows
like \(O(s\log M_{\rm par}+\text{input bits})\), still polynomial, but exact
comparison of \(e^{-\pi\mu_P}\) against a \(2^{-M}\) budget requires outward-rounded
transcendental bounds (IV) or integer-exponent comparisons. Peak memory per path
is \(O(ds^2)\) rational entries plus a DFS stack; breadth/best-first storage of
candidate children adds a factor \(O(\prod m_i)\) if not streamed, which should
be avoided by depth-first with local ordering.

**Tree size.** Worst case every node needs visiting:
\(\#\text{leaves}=\prod_i(1+2J_i)\le[O(1+\log_2(2L)+\log_2(n+2))]^d\).
Since \(\log_2 L=O(X_n)\), this is \(2^{(d/2)\log_2 n+d\log_2\log n+O(d)}\),
i.e. the \(n^{d/2}\) factor giving \(w=1/2\) in the §1.1 local-node row. Pruning
helps only by deleting many leaves before reaching them. In the common-boundary
counterexample at least \(\prod_i(J_i+1)\sim 2^{-d}N_G\) leaves survive; hence
pruning cannot reduce the exponent \(d\) in \(\log N_G\) and cannot change \(w\)
from \(1/2\) to \(1/4\) uniformly.

**Error / precision / memory costs.**
* Smoothing error \(d\,e^{-\pi A_0^2}\) and extrapolation errors in §9.4
  remain; pruning adds \(\varepsilon_{\rm prune}\), to be divided by outer
  interpolation weight sums/multiplicities as in §2.
* Comparing \(e^{-\pi\mu_P}\cdot\text{mass}\) to a threshold of size
  \(\sim2^{-M}/(\text{multiplicities})\) requires \(O(M+\log\text{multiplicities})\)
  bits per bound, plus the bits of \(\mu_P\), det and \(U_P\); with polynomial
  \(M\) this is polynomial in \(n\), absorbed into \(D^*\) asymptotically but
  significant in practice.
* The factor \(25^k\) (from \(|f_i|\le25e^{-\pi x_i^2/4}\)) is very loose; generic
  pruning in A3 needs a small budget to overcome it. Better one-dimensional
  envelopes or integer-lattice nearest-point bounds would tighten it but add
  computation.

**Stopping rules (a).**
1. Stop claiming a uniform worst-case saving if any all-middle \(j=0\) group
   admits a common feasible real point for one boundary per quotient with
   \(G+\sum_{i\notin P}\) not forcing large minimum on \(\Theta(\prod J_i)\)
   leaves. Our d=2/d=4 families are explicit witnesses.
2. Stop any proof based on average level occupancy if the all-middle \(j=0\)
   group survives with \(\prod_i(J_i+1)\) leaves at full scale-product order.
3. Do not prune against \(2^{-M}\) with bare float comparisons; use exact rational
   \(\mu_P\)/certified intervals whenever \(\mu_P\) is within float error of the
   threshold (near-parallel forms have condition \(\sim M_{\rm par}^2\)).
4. Stop scaling the tree if the number of visited prefixes times exact rational
   minima/mass evaluations exceeds the saved per-node work; report visited
   prefixes/leaves, pruned bound, error bits, and unrestricted sum count separately.

---

## 5. Route (b): residue-independent shell functional formalization

Let \(B=A^2+1\) (the paper's \(B\), not the digit-radix \(B\) of §7's radix search),
\(P_r(X)=\sum_{j\ge0}a_j^{(1)}(r)X^j\) for one coordinate
\(a_j^{(1)}(r)=\#\{(v,w)\in\mathbb Z^2:v+Aw\equiv r\bmod B,\ v^2+w^2=j\}\).
For \(z=(z_1,\dots,z_h)\), let
\[
R_z(X)=\prod_{i=1}^h P_{z_i}(X)\pmod{X^{H+1}},\qquad
R_z(X)=\sum_{j=0}^{H}a_j(z)X^j .
\]
A residue-independent shell functional at cutoff \(H\) is a rational vector
\(c=(c_0,\dots,c_H)\) solving the linear system
\[
M_H c=\mathbf 1,\qquad
(M_H)_{z,j}=a_j(z),\quad z\in(\mathbb Z/B)^h,\quad 0\le j\le H.
\tag{B.1}
\]
By linear algebra, (B.1) is solvable iff
\[
\operatorname{rank}_{\mathbb Q} M_H
=\operatorname{rank}_{\mathbb Q}[\,M_H\mid\mathbf 1\,].
\tag{B.2}
\]
Equivalently, every dual relation \(\pi^{T}M_H=0\) must satisfy \(\pi\cdot\mathbf 1=0\).
Thus inconsistency is certified by a dual vector \(\pi\) with
\(\pi^{T}M_H=0\) and \(\sum_z\pi_z\ne0\), or by a nonzero determinant modulo a
prime \(p\) of a square augmented minor: a nonzero minor mod \(p\) has nonzero
determinant over \(\mathbb Q\) and proves exact rational rank deficiency.
A **zero row** for an uncovered label \(z\) (all \(a_j(z)=0\) for \(j\le H\))
is the one-coordinate dual certificate \(\pi=e_z\), since \(0=1\) is impossible;
this gives the necessary covering threshold \(H\ge h\,\rho(A)\), where
\(\rho(A)=\max_r\min\{v^2+w^2:v+Aw\equiv r\bmod B\}\).

**Orbit reduction.** Multiplication \(z\mapsto Az\bmod B\) on residues lifts to
\((v,w)\mapsto(-w,v)\), preserving \(v^2+w^2\) and mapping
\(v+Aw\mapsto -w+Av\equiv A(v+Aw)\pmod B\). Coordinate rotations and coordinate
permutations therefore leave \(a_j(z)\) unchanged. Hence distinct rows are
indexed by multisets of the \(1+(B-1)/4\) rotation orbits; for \(A=8,h=3\) this
reduces \(65^3=274625\) labels to 969 distinct equations. Exact verification on
all 969 orbit rows verifies the identity on all labels.

**Product-span compression.** Lemma 6.1 constructs the functional in
\(\mathbb Q[X]/(X^{H+1})\) by maintaining at most \(H+2\) retained products
through \(h\) stages of \(B\) maps \((V,c)\mapsto(VV_b,c)\). Each stage costs
\(B(H+2)\) truncated polynomial multiplications (naive \(O(BhH^3)\), fast
\(O(BhH^2\log H)\) or ring-FFT). This avoids dense elimination over \(B^h\)
labels, but does not by itself prove consistency; one still needs the theta
argument or a dual certificate.

**From cutoff to frequency exponent.** In §8.2 the table degree for a quadratic
restriction is \(m_i\le H_{h_i}\); replacing \(H_{h_i}\) by a uniform
\(H'=B^{\gamma+o(1)}\operatorname{poly}(h)\) changes each table's Fourier
period \(8h(m_i+1)\) from \(\sim B^2\operatorname{poly}\) to
\(\sim B^\gamma\operatorname{poly}\). Across the at most \(2g+2\) levels the
period product changes from \((B^2)^{2g}=B^{4g}=Y^4\) to
\(B^{2\gamma g}=Y^{2\gamma}\). Together with \(Y^2\) interpolation nodes per
scalar call, the local-node exponent becomes
\[
v=2+2\gamma,\qquad w=\tfrac12\ \text{(unchanged)},\qquad u=10\ \text{(array work)}.
\tag{B.3}
\]
Baseline \(\gamma=2\) gives \(v=6\); target \(\gamma=1.5\) gives \(v=5\).
This is conditional on dimensions, weight magnitudes, cleared denominators,
precision, auxiliary primes, and scalar/top tables adding no leading charge.
Note: sparse nonzeros of \(c_j\) at large indices do not shrink the §8.2 table
periods unless the table range/quadratic restriction itself shrinks; a nonzero
weight at index \(H'\) forces tableau period \(\Omega(H')\) in the current
Fourier transform.

---

## 6. Route (b): exact results and certificates

### B0. Positive planted controls

* **Example 6.2 identity** (\(A=2,B=5,h=2,H=66\)): enumerated shell counts give
  \((a_0,a_2,a_{66})=(1,0,0)\) at the zero label and \((0,1,48)\) at every other
  label; \(c=(1,-15,1/3)\) satisfies \(\sum c_ja_j(z)=1\) on all 25 labels
  exactly.
* **Norm-shell transform (2.10)** on a deterministic random rational function
  \(F\) on \(\mathbb Z/5\mathbb Z)^2\): exact rational equality between
  \(\sum_z F(z)\) and the weighted sum over the 4-D lattice tuples with
  \(R(v,w)\le66\) (1177 tuples with nonzero relevant shells tested in the
  script) holds exactly.
* **Minimal identity** for \(A=2,h=2\): \(c_0=1,c_2=1\) works on all 25 labels
  (much smaller than \(H=66\)); exact minimizer table gives \(H_{\min}=2\).

### B1. Minimal cutoffs on the requested grid \(A=2,4,8\), \(h=1,2,3\)

All minimal-cutoff searches use modular incremental rank with two primes
\(1{,}000{,}000{,}007,1{,}000{,}000{,}021\) for the requested grid, plus exact
certificates at \(H_{\min}\) and \(H_{\min}-1\). "Weights" = exact positive
certificate \(c\) at \(H_{\min}\) (support/number of columns, max denominator
bits). "Dual" = exact rational nullspace certificate at \(H_{\min}-1\) (support,
max denominator bits), except \(A=8,h=3\) where exact weights plus a nonzero
\(478\times478\) augmented minor mod \(p=1{,}000{,}000{,}007\) prove exact
rational inconsistency at \(H=476\) (rank mod \(p\) of \(M=477\), of \([M|1]=478\);
nonzero determinant mod \(p\) implies nonzero determinant over \(\mathbb Z\)).

| A | B | h | orbit rows | H_min | H_paper (Lemma 6.1) | cover \(h\rho(A)\) | \(\lfloor B^{1.5}\rfloor\) | \(\gamma_{\rm eff}=\log_B H_{\min}\) | weights exact cert | dual exact cert |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| 2 | 5 | 1 | 2 | **1** | 33 | 1 | 11 | 0.0000 | 2/2, den 1 | rational nullspace, supp 1 |
| 2 | 5 | 2 | 3 | **2** | 66 | 2 | 11 | 0.4307 | 2/3, den 1 | rational nullspace, supp 1 |
| 2 | 5 | 3 | 4 | **3** | 100 | 3 | 11 | 0.6826 | 4/4, den 1 | rational nullspace, supp 1 |
| 4 | 17 | 1 | 5 | **5** | 385 | 5 | 70 | 0.5681 | 4/6, den 1 | rational nullspace, supp 1 |
| 4 | 17 | 2 | 15 | **10** | 770 | 10 | 70 | 0.8127 | 5/11, den 1 | rational nullspace, supp 3, den 1 |
| 4 | 17 | 3 | 35 | **31** | 1156 | 15 | 70 | 1.2120 | 31/32, den 6 | rational nullspace, supp 30, den 2 |
| 8 | 65 | 1 | 17 | **29** | 5633 | 25 | 524 | 0.8067 | 11/30, den 1 | rational nullspace, supp 3, den 1 |
| 8 | 65 | 2 | 153 | **98** | 11266 | 50 | 524 | 1.0984 | 49/99, den 7 | rational nullspace, supp 91, den 18 |
| 8 | 65 | 3 | 969 | **477** | 16900 | 75 | 524 | 1.4775 | 478/478, den 71 | augmented 478×478 minor mod p nonzero (exact rank proof) |

Notes:
* For every row a zero row exists at cutoff \(\text{cover}-1\) (one uncovered
  orbit label), giving an immediate exact zero-row dual obstruction; all
  \(H_{\min}\) are \(\ge\) cover, and for \(A=8,h=2\) and \(A=8,h=3\) substantially
  above it.
* Example 6.2's \(H=66\) is a constructive theta-proof cutoff, not minimal:
  \(A=2,h=2\) already works at \(H=2\).
* **All nine requested pairs pass \(H_{\min}\le\lfloor B^{1.5}\rfloor\)**; indeed
  \(\gamma_{\rm eff}\le1.4775\) on this grid. This is the only positive small-
  instance evidence for the \(\gamma=1.5\) target.

### B2. Negative and random controls

* **Zero-row obstruction** at \(A=2,h=2,H=1\): orbit rows are
  \(\{(1,0),(0,1),(0,0)\}\); row 2 (one-nonzero label) is zero, dual \(e_2\)
  satisfies \(\pi^TM=0\) and \(\sum\pi=1\) exactly.
* **Random target** on \(A=4,h=2,H=9\): replace \(\mathbf1\) by a deterministic
  random integer vector \(b\); exact nullspace yields \(\pi\) of support 6 with
  \(\pi^TM=0\) and \(\pi\cdot b\ne0\), certifying inconsistency.
* **Random integer system** \(5\times3\) (seed 31415): \(\operatorname{rank}M=3\)
  and \(\operatorname{rank}[M|b]=4\), consistent False.
* All exact certificates verify the full orbit-row systems; no numerical
  tolerance is used for consistency/rank claims.

### B3. Scaling probe \(A=16\) (\(B=257\)): modular screening only

Not part of the requested 9-cell grid; included to test the trend beyond
\(A\le8\). Rows generated by exact convolution for \(h=1\) and FFT-rounded
integer convolution (four rows cross-checked exactly) for \(h=2\).

| A | B | h | orbit rows | H_min | \(\lfloor B^{1.5}\rfloor\) | \(\gamma_{\rm eff}\) | \(H_{\min}/B^2\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 257 | 1 | 65 | 136 | 4120 | 0.8853 | 0.00206 |
| 16 | 257 | 2 | 2145 | 1472 | 4120 | 1.3145 | 0.02229 |

Compare \(h=2\): \(H_{\min}/B^2=0.02320\) at \(A=8\) and \(0.02229\) at \(A=16\)
(roughly stable); for \(h=3\): \(0.1073\) at \(A=4\) and \(0.1129\) at \(A=8\)
(roughly stable, slightly increasing). This is evidence for \(H_{\min}\sim
c_h B^2\) with \(c_h>0\), i.e. **\(\gamma_{\rm eff}\to2\), not \(\le1.5\)**,
once \(B\) is large enough; \(\gamma_{\rm eff}=2+\log_B c_h\). For example
\(c_2\approx0.022\) crosses \(B^{1.5}\) only at \(B\gtrsim(1/c_2)^2\approx2000\)
(\(A\gtrsim45\)); \(h=3\) with \(c_3\approx0.11\) crosses at \(B\gtrsim80\)
(so \(A=16,h=3\) would be a decisive next test if its modular rank can be
computed more cheaply than dense \(65\)-type, 47905-row elimination). The
script does not run that large case; it stops at the exact certificates for the
requested grid and the \(A=16,h\le2\) probe.

### B4. Dense-elimination and construction cost accounting

For \(A=8,h=3\):
* Full-label matrix: \(B^h=65^3=274625\) rows \(\times\) 478 columns
  (\(\sim1.31\times10^8\) entries); dense rational elimination is not attempted.
* Orbit reduction: 969 rows \(\times\) 478 columns, exact row-echelon over
  \(\mathbb Q\) uses 478 retained labels; an exploratory `sympy` rational
  `gauss_jordan_solve` on the full 969×478 system took **19.4 s** on this
  machine and returned 478/478 nonzero rational weights with 71-bit maximum
  denominator (numerator bit lengths up to ~112 bits).
* The script's production path uses modular solves at 8 primes plus exact CRT
  rational reconstruction and exact verification: **3.48 s** for the 478
  weights. Exact dual inconsistency at \(H=476\) used modular rank/minor
  elimination: **1.82 s** (rank mod p \(M\): 477, \([M|1]\): 478, nonzero
  augmented 478×478 minor). Small cases use `sympy` exact rational solve:
  e.g. \(A=8,h=2\) weights 0.04 s, exact rational dual 0.16 s, max
  denominator bits 18 for the dual.
* Orbit-reduced dense exact elimination cost scales like
  \(O(R H^2)\) field/rational operations plus coefficient bit growth. Full
  product-span construction per Lemma 6.1 costs \(O(hB(H+2))\) ring
  multiplications mod \(X^{H+1}\): for \(A=8,h=3,H=477\), about
  \(3\cdot65\cdot479=93{,}405\) polynomial products, i.e.
  \(\sim2.1\times10^{10}\) scalar integer multiplies naively (with \(H^2\)
  truncation), or \(\sim4\times10^8\) with FFT polynomial multiplication (ignoring
  rational coefficient-bit costs). With \(H=B^{\gamma}\), this is
  \(B^{1+2\gamma}\operatorname{poly}(\log B,h)\) ring/bit work if dense
  multiplication is replaced by FFT; a fixed power of \(B\) is
  \(2^{O(\sqrt n)}=D^*\) in the paper's bit-length notation, so a *single*
  precomputation for a uniform identity is asymptotically affordable under
  Lemma 6.1's polynomial-bit-length denominator bound. The unresolved issue is
  existence/uniformity of a small-cutoff \(c\), not the per-instance setup once
  \(c\) is known.
* **Saved evaluation work if \(\gamma=1.5\) is uniform:** table periods shrink
  by \(B^{-1/2}\) per level, so \(2g\) levels shrink by \(B^{-g}=Y^{-1}\);
  with \(Y^2\) nodes, the local frequency work drops from \(Y^6\) to \(Y^5\)
  (one local \(Y\) saved), giving the \(3.1623\) conditional constant in §7.
  Sparse weight support does not provide this saving unless it shrinks the §8.2
  table degrees/periods rather than just zeroing large-index coefficients.

---

## 7. Cost exponent formula and leading-constant scenarios

Let \(X=\sqrt{b\log_2 b}\), \(d\sim\alpha\sqrt{b/\log_2 b}\), and write the
dominant bound as \(D_*(Y^u+Y^v b^{wd})\) with
\(\log_2Y=(1/\sqrt{12}+o(1))X\). Then
\[
\frac{\log_2(\text{bound})}{X}\longrightarrow
F_{u,v,w}(\alpha):=\max\!\left(\frac{u}{\alpha},\,
\frac{v}{\alpha}+w\alpha\right).
\]
Minimizing over \(\alpha>0\):
\[
\alpha^2=\frac{\max(v,u-v)}{w},\qquad
\min_{\alpha>0}F_{u,v,w}(\alpha)=
\begin{cases}
2\sqrt{vw}, & v\ge u-v\quad(\text{i.e. }u\le2v),\\[2mm]
u\sqrt{\dfrac{w}{u-v}}, & v<u-v\quad(\text{i.e. }u>2v).
\end{cases}
\tag{C.1}
\]
(The derivative balance \(u/\alpha=v/\alpha+w\alpha\) gives
\(\alpha^2=(u-v)/w\); the second term alone is minimized at \(\alpha^2=v/w\);
taking the larger of the two candidate \(\alpha^2\)'s yields (C.1).)

| Scenario (conditional on all other charges) | (u,v,w) | optimal \(\alpha^2\) | optimal \(\alpha\) | leading constant |
|---|---|---:|---:|---:|
| Published §1.1 table | (10,6,1/2) | 12 | \(2\sqrt3=3.46410\) | \(2\sqrt3=3.46410\) |
| Save one local \(Y\) (frequency exponent 6→5) | (10,5,1/2) | 10 | \(\sqrt{10}=3.16228\) | \(\sqrt{10}=3.16228\) |
| Halve interval exponent (w 1/2→1/4) | (10,6,1/4) | 24 | \(2\sqrt6=4.89898\) | \(\sqrt6=2.44949\) |
| Shell \(\gamma=1.5\) ⇒ \(v=2+2\gamma=5\), w=1/2 | (10,5,1/2) | 10 | \(\sqrt{10}=3.16228\) | \(\sqrt{10}=3.16228\) |
| Shell \(\gamma=1.5\) **and** w=1/4 | (10,5,1/4) | 20 | \(2\sqrt5=4.47214\) | \(\sqrt5=2.23607\) |
| Hypothetical \(\gamma=1.0\) ⇒ \(v=4\), w=1/2 (not supported) | (10,4,1/2) | 12 | \(2\sqrt3=3.46410\) | \(5/\sqrt3=2.88675\) |

**Answers to the specific questions.**
* Saving one local \(Y\) (reducing \(v\) 6→5 with \(u=10,w=1/2\)) gives exactly
  \(\sqrt{10}\approx3.1623\).
* Halving the interval-scale exponent (w 1/2→1/4 with \(u=10,v=6\)) gives
  exactly \(\sqrt6\approx2.4495\).
* A uniform shell functional with \(\gamma=1.5\) changes \(v=2+2\gamma\) from
  6 to 5 and therefore gives the **same 3.1623 leading constant** as saving one
  local \(Y\). It **does not** change \(w\); the interval exponent remains 1/2.
  The 2.4495 constant requires the separate interval saving \(w=1/4\) (or a
  different improvement in the local-node row), and both together give
  \(\sqrt5\approx2.2361\).
* No claim is made that \(\gamma=1.5\) is uniformly achievable; the small-grid
  tests only show it is not ruled out for \(A\le8,h\le3\), while the \(H/B^2\)
  trend points toward \(\gamma\to2\).

---

## 8. Stopping rules and recommended next checks

**Route (a) — interval pruning.**
1. **Stop the uniform worst-case \(w\)-saving claim** if an all-middle \(j=0\)
   group has common feasible real boundary points for enough quotient endpoints
   (or any nested interval family) so that a \(\prod_i(J_i+1)\)-sized subtree has
   real minimum \(0\) and cannot be pruned against \(2^{-M}\). Our d=2 ties and
   d=4 near-parallel wedges are explicit small witnesses.
2. **Stop average-level-occupancy arguments** for the all-middle \(j=0\) group
   unless a structural restriction (nonvanishing determinant / separation of
   endpoints / lattice-aware bound) is proved for that group.
3. **Do not use bare floats** near pruning thresholds; use exact rational
   completed squares and outward-rounded intervals (or add a rigorous margin
   larger than float error \(\sim\kappa(M)\varepsilon_{\rm mach}\), with
   \(\kappa\sim M_{\rm par}^2\) in near-parallel cases).
4. **Stop a pruning implementation** when visited prefixes × cost of exact
   rational minima/mass bounds exceeds the saved leaf-sum work, or when the
   \(25^k\) envelope plus descendant factor requires an impractically small
   allocation fraction of the global error budget.

**Route (b) — shell functional.**
1. **Immediate fail rule:** any zero row (uncovered label at the cutoff) or
   exact rational dual relation \(\pi^TM_H=0,\ \pi\cdot\mathbf1\ne0\) rules out
   cutoff \(H\) for that \((A,h)\); use modular rank/minor certification only
   when followed by exact verification or a nonzero mod-\(p\) minor proof.
2. **Stop claiming uniform \(\gamma\le1.5\)** if H_min exceeds
   \(B^{1.5}\operatorname{poly}(h)\) for a larger \((A,h)\) (e.g. predicted at
   \(A=16,h=3\) from the \(H/B^2\approx0.11\) ratio, or at larger \(B\) if
   \(H_{\min}/B^2\) stays bounded below by a positive constant \(c_h\)).
   Conversely, do not extrapolate from \(A\le8\): \(\gamma_{\rm eff}\) is
   still rising with \(A\) at fixed \(h\) (e.g. \(h=2\): 0.81, 1.10, 1.31 at
   \(A=4,8,16\)) and \(H_{\min}/B^2\) is nearly constant for \(h=2,3\).
3. **Never dense-eliminate over all \(B^h\) label rows** in the asymptotic
   algorithm; use orbit/product-span compression and a structural identity or
   dual certificate. Stop scaling dense elimination when the certificate cost
   exceeds the saved evaluation work; at \(A=8,h=3\) exact dense rational solve
   is already ~19 s versus 3.5 s modular CRT, and full-label elimination is
   infeasible.
4. **Sparse nonzeros at large indices do not count** as reducing Fourier
   periods; the cutoff \(H'\) (and hence every §8.2 period) must shrink
   uniformly. Also charge weight magnitudes/denominators, cleared-weight
   tables, precision \(P_f\), auxiliary primes, and scalar/top constraints; a
   structural identity or reproducible net saving in the full §8–§9 ledger is
   required before promoting \(\gamma\le1.5\).

**Global scope.** These are conditional analytic/cost checks on Zhang's EC
proof architecture, not an ECDLP algorithm, not a practical crossing estimate,
and not a claim about \(O(n^{1/3})\)-time discrete logarithms.

---

## 9. Reproducibility

```
python codex9_interval_pruning.py > codex9_interval_pruning_output.txt
```

Script sections: Part A exact rational/IV pruning toys (4.7 s); Part B shell
linear algebra, exact certificates, planted/negative controls and \(A=16\)
probe (20.2 s); Part C exact cost exponent table (<0.3 s); total **20.3 s**
(well under 2 minutes). All random controls use fixed seeds. Output includes
all certificate support/denominator sizes and verification booleans.
