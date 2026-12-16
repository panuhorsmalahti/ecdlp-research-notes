# Independent adversarial review: Mahalanobis, “A Guess and Determine Attack on the ECDLP” (arXiv:2607.09814v2)

**Scope.** Read arXiv:2607.09814v2 (HTML/PDF metadata and full HTML text), the earlier zero-minor/Las Vegas papers (arXiv:1703.07544, 2005.05039, 2310.04132), and workspace frontier notes (`NEW_SOURCES_REVIEW_20261214B.md`, `RESEARCH_FRONTIER_STATUS_20261215.md`, `RESEARCH_LOG.md` §123). No existing files were modified. Tiny checks are in `zero_minor_review.py` / `zero_minor_review_output.txt`.

## Verdict (brief)

- **Reduction:** The core reduction ECDLP → zero maximal minor of an \(\ell\times 2\ell\) left-kernel matrix is **essentially correct** under explicit nondegeneracy assumptions (distinct nonzero points, \(\ell=3n'\), \(n'\ge1\), and a genuine degree-\(n'\) plane curve not containing \(E\)). A zero maximal minor does give a relation \(\sum n_i-m\sum n_j\equiv0\pmod p\). The dimension claims \(\ell=3n'\), \(\dim\mathcal K=\ell\), and \(n'\asymp\log p\) are consistent.
- **Algorithm:** The signature/defect reduction is a valid linear-algebra equivalence: finding a zero \(d\times d\) minor of an \((\ell'+d)\times d\) signature matrix is equivalent to finding a zero \(\ell'\times\ell'\) minor of the reduced matrix, and the hashing of \((d-1)\)-row kernels detects such minors (with post-processing caveats). But it is **essentially structured exhaustive enumeration of a subfamily of \(\ell'\)-subsets**, with a hash-table optimization. It is not a birthday/kSUM breakthrough.
- **Probability/tables:** The printed equation (4) is **not** the probability of the distinct candidates actually enumerated. There are two internal inconsistencies: Table 2 matches a formula with \(\binom{\ell'+d}{d-1}\) (not the printed \(\binom{\ell'+d}{d}\)), and uses \(\ell'\approx0.6\log_2 p\); Table 3 matches the printed formula with \(\ell'\approx1.5\log_2 p\). Accounting for distinct candidates reduces Table 2 probabilities by a factor of ~10–100 in the exponent (e.g. 0.98464 → ~0.129 at 100 bits), and changes Table 3 minimum defects by ~0–1 at large size. Table 2’s “probability >0.9” rows are therefore not supported by its own enumeration.
- **Complexity:** Under the natural random-subset-sum model, with \(\ell'=\alpha\log_2 p\), \(d=\delta\log_2 p\), \(x=\delta/\alpha=d/\ell'\), expected work per success is
  \[
  W \approx P_2\max(1,p/N_{\rm eff}),\qquad
  P_2=\binom{\ell'}d\binom{\ell'+d}{d-1},\quad
  N_{\rm eff}=\sum_{j=0}^d\binom{\ell'}j^2 ,
  \]
  and asymptotically \(W=p^{1+\alpha g(x)+o(1)}\) with \(g(x)>0\) for every fixed \(x>0\). The infimum exponent is \(1+o(1)\) as \(x\to0\), \(\alpha\to\infty\); there is **no fixed \(\varepsilon>0\) giving \(p^{1-\varepsilon}\)**, and it is never remotely sub-rho (\(\sqrt p\)). At finite 256–500 bit sizes the optimized work is still \(\Theta(p)\) kernel computations (roughly \(0.3p\)–\(1.5p\) for the entropy-optimal defect, plus polynomial factors), memory \(\sim p^{0.5}\), versus Pollard rho \(\sim p^{0.5}\) group operations. **No practical or asymptotic improvement over generic rho/BSGS; no prime-field \(O(n^{1/3})\) route is plausible from this mechanism.**
- **Novelty:** The genuinely correct new pieces are bookkeeping/linear algebra (Theorem 3 signatures, defect-\(d\) hyperplane-intersection hash). There is no new exploitable algebraic/geometric mechanism beyond the older zero-minor reduction and exhaustive subset-sum search.

---

## 1. Reconstruction of the ECDLP → zero-minor reduction

Let \(E/\mathbb F_q\) have prime order \(p\), generator \(P\), and \(Q=mP\). Choose \(n'\ge1\), set \(\ell=3n'\) (the Bézout intersection number of a degree-\(n'\) plane curve with the cubic \(E\)), and require \(\ell\) even so \(\ell'=\ell/2\) is an integer.

### Construction

1. Choose \(2\ell\) distinct nonzero points
   \[
   P_i=n_iP\quad (i=1,\dots,\ell),\qquad Q_j=-n_jQ\quad (j=1,\dots,\ell),
   \]
   with distinct random \(n_i,n_j\in(0,p)\).
2. Let \(N_{\rm mono}=\binom{n'+2}{2}\). Form the \(2\ell\times N_{\rm mono}\) evaluation matrix \(M\): row \(r\) evaluates all homogeneous degree-\(n'\) monomials at the point; columns of \(K\) correspond to the \(2\ell\) points, first the \(P_i\), then the \(Q_j\).
3. Let \(K\) be a basis matrix of the left-kernel of \(M\): \(K\) is \(\ell\times2\ell\). Row-reduce \(K\) to anti-diagonal format
   \[
   K=[A\mid J],\qquad J=\text{reverse identity}_{\ell\times\ell},
   \]
   where \(A\) is the dense \(\ell\times\ell\) block. Row operations do not change the zero/nonzero pattern of maximal minors (they scale all maximal minors by the same nonzero determinant).

### Why \(\dim K=\ell\) (rigorous)

On \(E\), restrictions of degree-\(n'\) plane curves span \(L(\ell O)\) with \(\ell=3n'\) (the kernel is multiples of the cubic equation, dimension \(\binom{n'-1}{2}\) for \(n'\ge3\), zero for \(n'=1,2\)). If the \(2\ell\) points are distinct, the evaluation map
\[
L(\ell O)\longrightarrow \mathbb F_q^{2\ell}
\]
is injective: a nonzero section with \(2\ell>\ell\) zeros must vanish. Hence \(\operatorname{rank}M=\ell\) **exactly** (not merely heuristically), so \(\dim\ker(M^{\mathsf T})=\dim(\text{left kernel})=\ell\). Here \(N_{\rm mono}=\binom{n'+2}{2}\ge\ell\) for \(n'\ge1\), and \(n'\asymp\log p\) gives \(\ell=O(\log p)\), \(N_{\rm mono}=O((\log p)^2)\). (If one point is \(O\), use the divisor evaluation or, more simply, resample; the paper samples nonzero points.)

### Zero maximal minor ↔ relation

Let \(T\subset\{1,\dots,2\ell\}\), \(|T|=\ell\), index the columns of \(K\). Then
\[
\det K[:,T]=0
\iff \exists\,0\ne w\in\text{left-kernel}(M)\text{ supported in }S:=\{1,\dots,2\ell\}\setminus T,\ |S|=\ell .
\]
The key fact is that the minimum nonzero support (“weight”) of a left-kernel vector is \(\ell\), and weight-\(\ell\) vectors correspond exactly to \(\sum_{r\in S}P_r=O\):

- If \(0<|S|=s<\ell\), the evaluation map \(L(\ell O)\to\mathbb F_q^s\) is surjective (degree \(\ell-s>0\), so \(H^1=0\)); thus the \(s\) evaluation rows are independent and no nonzero relation is supported in \(S\).
- If \(s=\ell\), the square evaluation map has determinant zero iff \(h^0(L(\ell O)(-\sum_{r\in S}P_r))>0\), iff the degree-zero divisor \(\sum_{r\in S}P_r-\ell O\) is principal, iff \(\sum_{r\in S}P_r=O\). Equivalently, by Bézout/Abel–Jacobi, there is a degree-\(n'\) curve through the \(\ell\) points not containing \(E\), and the points sum to \(O\).
- A zero minor therefore has complement \(S\) of size \(\ell\) with \(\sum_{r\in S}P_r=O\). Writing \(S\) as the \(P\)-part and \(Q\)-part,
  \[
  \sum_{i\in S_P}n_iP+\sum_{j\in S_Q}(-n_jQ)=O
  \iff \sum_{i\in S_P}n_i-m\sum_{j\in S_Q}n_j\equiv0\pmod p .
  \]
  If \(S\) contains at least one \(P\)- and one \(Q\)-point and \(\sum_{j\in S_Q}n_j\not\equiv0\pmod p\), then
  \[
  m\equiv\Bigl(\sum_{i\in S_P}n_i\Bigr)\Bigl(\sum_{j\in S_Q}n_j\Bigr)^{-1}\pmod p
  \]
  is recovered. For the algorithm’s constructed minors, \(|S_P|=|S_Q|=\ell'\), so the only failure is the denominator being \(0\) (probability \(\approx1/p\) for random \(n_j\)); for arbitrary zero minors, all-\(P\) or all-\(Q\) support is a tiny \(1/\binom{2\ell}{\ell}\) type event and gives no \(m\).

**Caveats/nondegeneracy.** (i) Distinctness/nonzero of points is needed; repeated points or \(O\) invalidate the weight argument. (ii) The characteristic-\(p\) curve theorem (\(s\) points lie on a degree-\(n'\) curve iff sum \(=O\)) holds over \(\mathbb F_q\) via Riemann–Roch/Bézout, including small characteristic, provided one works with distinct points and the curve does not contain \(E\). (iii) The paper often writes \(p\) as both group order and field size; for a fair prime-field ECDLP, \(p\) should be the prime group order and \(\mathbb F_q\) the field (if \(q=p=\#E(\mathbb F_p)\), the curve is anomalous and already broken by Smart/SSSA). This ambiguity should be made explicit. (iv) For tiny \(p\) one needs \(p>2\ell\) for distinct random \(n_i\); finite-field/small-\(p\) tests are not representative of cryptographic \(p\).

`zero_minor_review.py` verifies the equivalence exhaustively on a tiny prime-field toy (\(E/\mathbb F_{101}\), \(\#E=109\), \(n'=2\), \(\ell=6\), 12 points): all 924 six-subsets have zero determinant exactly when the complementary six points sum to \(O\) and the exponent equation holds mod 109; 11 zero minors exist and all recover \(m=37\).

---

## 2. Recursion, hyperplane/signature step, and defect

### First (and only) halving step

Choose a subset \(a\subset\{1,\dots,\ell\}\) of dense columns of size \(\ell'=\ell/2\). Set
\[
K'=K[a]^{\mathsf T}\quad(\ell'\times\ell),
\]
then row-reduce to anti-diagonal form \(K'=[A'\mid J']\). For generic points the last \(\ell'\) columns of \(K'\) are invertible (failure probability \(\approx1/p\) for a fixed anti-diagonal split, negligible; the paper does not check or retry it).

A zero maximal minor of \(K'\) on a column set \(R\subset\{1,\dots,\ell\}\), \(|R|=\ell'\), is
\[
\det K'[:,R]=\det K[R,a]=0 .
\]
By the reduction above (applied to the submatrix rows \(R\), columns \(a\) of \(K\)), this lifts to a zero maximal minor of \(K\) whose complement/support is
\[
S=([\ell]\setminus a)\ \cup\ \{\text{sparse }Q\text{-columns corresponding to }R\},
\]
of size \(\ell'+\ell'=\ell\). The relation to solve for fixed \(a\) is therefore
\[
\sum_{i\notin a} P_i+\sum_{j\in R}Q_j=O
\iff
\sum_{j\in R}n_j\equiv t_a:=m^{-1}\sum_{i\notin a}n_i\pmod p.
\]
Thus the recursion fixes the \(P\)-side subset (\(\ell'\) points, set by \(a\)) and searches for an \(\ell'\)-subset \(R\) of the \(\ell\) \(Q\)-indices with a prescribed modular sum.

### Defect-\(d\) and signature matrix

For a fixed \(a\), write the \(\ell\) columns of \(K'\) as \(\ell'\) “dense” columns (first half, call it \(H_1\)) and \(\ell'\) “sparse” columns (second half, \(H_2\)). Choose
\[
b\subset H_1,\quad |b|=\ell'-d,\qquad
M=K'[:,b]\quad(\ell'\times(\ell'-d)),
\]
and let \(T=\ker(M^{\mathsf T})\) (left kernel of \(M\)); generically \(\dim T=d\). (If the columns of \(M\) are dependent, \(\dim T>d\); this is ignored, with probability \(\ll1/p\) for generic points and \(d<\ell'\).)

For each column \(i\notin b\), its signature is the linear functional
\[
v\in T\ \longmapsto\ v^{\mathsf T}K'[:,i]\in\mathbb F_q,
\]
represented in a basis of \(T\) by a row vector of length \(d\). The sparse columns \(i\in H_2\) give the rows of \(T^{\mathsf T}\) for free (up to row-order); the \(d\) remaining dense columns require RREF work. Stacking gives the \((\ell'+d)\times d\) signature matrix \(A\). (Pseudocode line 19 seems to stack \(T^{\mathsf T}\) after already looping over all \(i\notin b\); the text’s count \((\ell'+d)\times d\) is the consistent one: \(d\) computed dense signatures \(+\) \(\ell'\) free sparse rows.)

Then for \(X\subset\{1,\dots,\ell\}\setminus b\), \(|X|=d\):
\[
\det K'[:,b\cup X]=0
\iff \exists\,0\ne v\in T\text{ with }v^{\mathsf T}K'[:,X]=0
\iff A[X,:]\text{ is singular (zero }d\times d\text{ minor)}.
\]
Algorithmically, for each \((d-1)\)-row subset \(Y\) of the \(\ell'+d\) rows of \(A\), compute the 1-dimensional right kernel \(v_Y\) and hash its normalized generator. If \(A[X,:]\) is singular of rank \(d-1\), all \(d\) subsets \(Y=X\setminus\{x\}\) have the same kernel \(v\), so a duplicate is found. Conversely, duplicate kernels for \(Y_1,Y_2\) with \(|Y_1\cup Y_2|=d\) give a singular \(A[Y_1\cup Y_2,:]\). This equivalence (Theorems 3–5 in the paper) is correct under generic rank assumptions.

**Implementation robustness points (not asymptotic blockers):**
- If a duplicate occurs with \(|Y_1\cup Y_2|>d\), all rows in the union lie in one hyperplane, so any \(d\)-subset of the union gives a zero minor; Algorithm 2 returns “No result” when the union size is not \(d\). Stopping at the first such collision could miss a valid solution. The fix is to take any \(d\)-subset of the union.
- If \(A[X,:]\) has rank \(<d-1\), more-collisions/zero kernels occur; degenerate rank cases need explicit handling to avoid false positives/negatives.
- Hash values must be verified against full vectors (or a collision-resistant full-vector comparison); otherwise hash collisions are false positives.
- Multiple zero minors can share a penultimate vector; the paper notes this is rare.

### Counts

- Choices of \(b\): \(\binom{\ell'}{d}\).
- For each \(b\): signature matrix \(A\) has \(\ell'+d\) rows; number of \((d-1)\)-row kernels/hashes is \(\binom{\ell'+d}{d-1}\).
- Total kernel/hash computations per \(a\):
  \[
  P_2(\ell',d)=\binom{\ell'}{d}\binom{\ell'+d}{d-1}.
  \]
  (Plus \(\binom{\ell'}{d}\) computations of \(T\) and \(d\) signatures per \(b\), polynomial overhead; Gray-code/rank-one updates reduce constants, not the exponent. The paper has a typo \(\binom{\ell+d}{d-1}\) in one place; the correct top index is \(\ell'+d\).)
- Number of \(d\)-subsets \(X\) per \(b\): \(\binom{\ell'+d}{d}\); total pairs \((b,X)\): \(P_d=\binom{\ell'}{d}\binom{\ell'+d}{d}\).

The paper sometimes switches between \(P_d\) and \(P_2\) (as it acknowledges); they differ by \(\frac{\ell'+1}{d}\).

---

## 3. Success probability: correct counting vs the paper’s formula

Fix \(a\) and \(d\), and define
\[
\mathcal F_{\ell',d}=\{R\subset[\ell]:\ |R|=\ell',\ |R\cap H_2|\le d\},
\qquad N_{\rm eff}:=\sum_{j=0}^{d}\binom{\ell'}{j}^2 .
\]
Indeed, every enumerated pair \((b,X)\) yields \(R=b\cup X\) of size \(\ell'\) with \(j=|X\cap H_2|\le d\); conversely every such \(R\) arises (with \(\binom{\ell'-j}{\ell'-d}\) representations \(b\subset R\cap H_1\) and \(X=R\setminus b\)). Thus:

- The **distinct candidate subsets** whose sum condition is tested are \(N_{\rm eff}=\sum_{j=0}^{d}\binom{\ell'}j^2\), not \(P_d=\binom{\ell'}d\binom{\ell'+d}{d}\). For the paper’s Table 2 parameters, \(P_d/N_{\rm eff}\approx 108\)–\(230\) (and \(P_2/N_{\rm eff}\approx 30\)–\(63\)); for Table 3 at 500 bits, \(P_d/N_{\rm eff}\approx 19\). The same \(R\) can be tested many times via different \(b\), so treating all \((b,X)\) as independent overcounts the exponent.
- For each fixed distinct \(R\), the condition is one linear equation in the random \(n_j\), with probability \(\approx1/p\) (up to negligible \(O(\ell'/p)\) finite-population corrections). Hence the expected number of good \(R\) for fixed \(a\) is \(\lambda=N_{\rm eff}/p\).
- If the sums behave pseudo-randomly, the per-\(a\) success probability is approximately
  \[
  \Pr_a \approx 1-e^{-N_{\rm eff}/p}.
  \]
  This Poisson form is a **heuristic**; for \(N_{\rm eff}\ll p\) the union-bound/first-moment upper bound
  \[
  \Pr_a\le \mathbb E[\#\text{good }R]\approx N_{\rm eff}/p
  \]
  is rigorous (up to the negligible non-uniformity of distinct random subset sums modulo \(p\)), which is enough for the Table 2 refutation. Dependencies among subset sums for a fixed set of random \(n_j\) mean the Poisson approximation is not proved for all parameter regimes.
- The paper’s printed equation (4) has exponent
  \[
  \binom{\ell'}{d}\binom{\ell'+d}{d}\frac{p-2d+1}{p(p-d+1)}
  \approx \frac{P_d}{p},
  \]
  i.e. it uses all \((b,X)\) pairs (actually its printed exponent is \(P_d/p\), not \(N_{\rm eff}/p\)) and calls it exact. It is not the probability of the distinct candidates; it is an overcount by the representation multiplicity. At best it is a loose union-bound exponent, not an equality.

### Numerical audit of the tables

Exact recomputation (`zero_minor_review.py`):

| \(L=\lfloor\log_2p\rfloor\) | \(d\) | \(\ell'\) | paper prob. | printed Eq. (4) \(P_d\) | \(\binom{\ell'+d}{d-1}\) variant | corrected \(N_{\rm eff}/p\to\) prob |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 17 | 60 | 0.98464 | 0.9999997 | **0.98464** | \(0.138\to0.129\) |
| 102 | 18 | 60 | 0.99999 | ~1 | **0.99999** | \(0.203\to0.184\) |
| 110 | 19 | 66 | ~1 | ~1 | ~1 | \(0.272\to0.238\) |
| 120 | 20 | 72 | 0.99535 | ~1 | **0.99535** | \(0.085\to0.082\) |
| 125 | 20 | 78 | 0.98227 | ~1 | **0.98227** | \(0.104\to0.099\) |

- **Table 2** is numerically reproduced by \(\binom{\ell'}{d}\binom{\ell'+d}{d-1}/p\), i.e. by the number of kernel computations \(P_2\), not by Eq. (4)’s \(P_d\). Further, its \(\ell'\) values are \(60,66,72,78\) at \(L=100,105,110,120,125\), i.e. \(\ell'\approx0.6L\). For the recursion \(\ell'=\ell/2=1.5n'\): if \(n'\approx L\) this would be \(\ell'\approx1.5L\) (as in Table 3), and if \(n'\approx L/5\) (Table 1’s reduced \(n'\)) this would be \(\ell'\approx0.3L\). The Table 2 values look like \(\ell=3n'\) with \(n'\approx L/5\) or \(n'\approx0.4L\), **not** the required halved \(\ell'\) under the stated \(n'\approx\log p\). At minimum the parameter convention is undocumented and inconsistent with Table 3; it doubles \(\ell'\) relative to the Table 1 convention and is a factor 2.5 below Table 3’s convention.
- **Table 3** is numerically reproduced by Eq. (4) with \(\ell'=1.5L\) (i.e. \(n'=L\), \(\ell=3L\)) and the \(\binom{\ell'+d}{d}\) product. For example, \(L=200,d=20\) gives the reported minimum for 0.99; \(L=500,d=47\) gives \(P_d/p\approx2^{8.24}\), i.e. probability 0.9997. With distinct \(N_{\rm eff}\), the true heuristic probabilities are much lower: \(L=250,d=24\): \(0.995\to0.682\); \(L=500,d=47\): \(0.9997\to0.353\); at \(L=500\) the 0.99 threshold becomes \(d=48\), not 47. At \(L=500,d=47\), \(N_{\rm eff}/p=0.435<1\), so even the first-moment bound gives \(\Pr_a\le0.435\), strictly refuting the reported 0.99+ probability. At \(L=150,d=15\) the correction is small (0.997 vs ~1).
- In both tables the probability column is computed as if one \(a\) is used and all \((b,X)\)/candidates are independent; actual algorithm has to either accept small per-\(a\) success and repeat random \(a\), or choose a larger \(d\). Repeats are accounted for below.

---

## 4. Complexity: defect scaling, Table 2/3, and rho/BSGS comparison

Let \(L=\log_2p\), \(\ell'=\alpha L\), \(d=\delta L\), \(x=\delta/\alpha=d/\ell'\in(0,1)\), and binary entropy \(H(x)=-x\log_2x-(1-x)\log_2(1-x)\). For the relevant small-\(x\) regime:
\[
\log_2 N_{\rm eff}=2\alpha L H(x)+O(\log L),
\]
\[
\log_2 P_2=\log_2\binom{\ell'}d+\log_2\binom{\ell'+d}{d-1}
=2\alpha L H(x)+\alpha L\,g(x)+O(\log L),
\]
where
\[
g(x)=(1+x)\log_2(1+x)+(1-x)\log_2(1-x)\approx \frac{x^2}{\ln2}>0\quad(x>0).
\]
(The identity follows from \(\log_2\binom{\ell'+d}{d-1}=\log_2\binom{\ell'}d+\alpha L g(x)+O(\log L)\). For \(x\ge1/2\), \(N_{\rm eff}\) includes central terms and is even larger; the work is larger, not better.)

For one fixed \(a\), success requires \(N_{\rm eff}\gtrsim p\); if \(N_{\rm eff}<p\), one repeats random \(a\)'s. Thus expected total work per success is
\[
W=\frac{P_2}{\min(1,N_{\rm eff}/p)}\approx
\begin{cases}
P_2, & N_{\rm eff}\ge p,\\
P_2\,p/N_{\rm eff}, & N_{\rm eff}<p.
\end{cases}
\]
In both cases
\[
\log_2 W \ge L+\alpha g(x)L - O(\log L),
\]
with equality in the second regime and at the boundary \(N_{\rm eff}\approx p\). Since \(g(x)>0\) for every fixed \(x>0\), **for any fixed ratio \(d/\ell'>0\) the algorithm is asymptotically strictly worse than exhaustive search \(p\) by a factor \(p^{\alpha g(x)}\)**; optimizing the boundary \(\alpha=1/(2H(x))\) gives \(W\approx p^{1+g(x)/(2H(x))}\), and the infimum over \(x\to0\) is \(p^{1+o(1)}\) (allowing \(\ell'\) to grow faster than \(L\), still polynomial in \(\log p\)). No choice gives a constant \(\varepsilon>0\) with \(p^{1-\varepsilon}\), let alone \(\sqrt p\).

At finite sizes the \(O(\log L)\) Stirling corrections can make constants slightly below or above 1; exact corrected numbers:

| \(L\) | \(\ell'\) | \(d\) | corrected \(\lambda=N_{\rm eff}/p\) | \(\Pr_a\approx1-e^{-\lambda}\) | \(P_2\) | expected work \(P_2/\Pr_a\) |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 60 | 17 | 0.138 | 0.129 | \(2^{102.06}\) | \(2^{104.9}\approx30p\) |
| 100 | 60 | 18 | 0.813 | 0.557 | \(2^{105.52}\) | \(2^{106.4}\approx82p\) |
| 256 | 384 | 24 | 0.058 | 0.056 | \(2^{250.0}\) | \(2^{254.1}\approx0.28p\) |
| 256 | 384 | 25 | 12.1 | ~1 | \(2^{258.0}\) | \(2^{258.0}\approx4p\) |
| 500 | 750 | 47 | 0.435 | 0.353 | \(2^{499.0}\) | \(2^{500.6}\approx1.5p\) |
| 500 | 750 | 48 | 94 | ~1 | \(2^{507.0}\) | \(2^{507.0}\approx128p\) |

So even under the author’s own (over-optimistic) Table-2 convention, correcting probability turns the 100-bit entry from “\(2^{101}\) kernel computations” into “\(\sim2^{105}\) kernel computations” (~30× brute force), while Table 3’s 500-bit entry is ~1.5p and the 256-bit optimum is ~0.28p. In all cases each kernel is a \((d-1)\times d\) matrix kernel (plus RREF/signature work), not one group operation; additionally memory for a hash table is up to \(\binom{\ell'+d}{d-1}\) entries (at 256 bits, \(2^{124}\)–\(2^{128}\) vectors of length ~24–25 over \(\mathbb F_p\)), comparable to BSGS memory and vastly above rho. Gray codes/parallelization change constants only.

**Preprocessing and hidden factors:**
- Generating \(M\) and \(K\): \(2\ell=O(\log p)\) points plus evaluation matrix of size \(2\ell\times\binom{n'+2}{2}=O(\log p)\times O(\log^2p)\); naive elimination is \(O((\log p)^4)\) field ops (or \(O((\log p)^3)\) if one first restricts to an \(\ell\)-dimensional \(L(\ell O)\) basis), and \(K\) is \(\ell\times2\ell\). This is polynomial and negligible compared with \(p^{1+o(1)}\), though large constants at cryptographic sizes. No rank failures of \(M\) for distinct points (proved above).
- Anti-diagonal reduction of \(K'\) can fail only if a specific \(\ell'\times\ell'\) minor of \(K\) vanishes (\(\approx1/p\)); should be retried rather than assumed.
- Memory/hashing: hash table can be streamed per \(b\), but maximum simultaneous size is \(\binom{\ell'+d}{d-1}\) entries (unless replaced by external sort/cycle method); the paper’s practical claims omit this memory and per-kernel field-op cost.
- Repeated zero minors / duplicate \(R\): they waste work but are exactly the overcount in the probability formula; detecting first collision and post-processing adds negligible cost if union-size bug is fixed.
- Small success probability is the decisive neglected factor in Table 2; the number of random \(a\)'s required is \(1/\Pr_a\), and multiplying \(P_2\) by \(p/N_{\rm eff}\) is unavoidable in the \(N_{\rm eff}<p\) regime.

---

## 5. The “Pollard rho on penultimate intersections” proposal (Table 1)

Section 5 suggests replacing exhaustive enumeration by Pollard rho on penultimate intersections (intersections of \(\ell-1\) hyperplanes from the \(2\ell\) columns of \(K\)) and estimates collision time \(\sqrt{\binom{2\ell}{\ell-1}}\). **This is not a valid generic birthday estimate.** Two distinct \((\ell-1)\)-subsets \(S,S'\) give the same line \(\langle v\rangle\) iff \(v\) is orthogonal to all columns in \(S\cup S'\), which forces a zero maximal minor in their union. For a random point set, zero minor fibers have size \(\ell\) (one per zero minor), and the number of zero minors is \(Z\approx\binom{2\ell}{\ell}/p\). The number of colliding pairs of penultimate subsets is \(Z\binom{\ell}{2}\); the fraction of pairs among \(\binom{2\ell}{\ell-1}\) states is
\[
\frac{Z\binom{\ell}{2}}{\binom{2\ell}{\ell-1}^2}
\approx \frac{\ell^2}{2p\,4^{\ell}},
\]
so random sampling needs \(N\sim 2^\ell\sqrt p/\ell\) draws (and a birthday collision count is far larger than \(\sqrt{\binom{2\ell}{\ell-1}}\)); for the Table 1 choice \(\ell\approx0.5\log_2p\) this is \(\sim p/\ell\) or worse, and for \(\ell\approx\log_2p\) it is \(\sim p^{1.5}/\ell\). The state map subset \(\mapsto\) line is essentially injective away from zero minors; it is not a random function on a state space of size \(\binom{2\ell}{\ell-1}\). Moreover no efficient transition/update rule or random walk on the subset/line set is specified. At best, implementing a collision walk on subsets would be no better than generic rho plus polynomial overhead; Table 1’s claimed “comparable to original Pollard rho” is unfounded.

---

## 6. Generic rho/BSGS, workspace methods, and MITM view

- **Polynomial relation search / BSGS:** The core relation is: for random \(n_i,n_j\), find \(A\subset[\ell]\), \(B\subset[\ell]\) with \(|A|=|B|=\ell'\) and
  \[
  \sum_{i\in A}n_i\equiv m\sum_{j\in B}n_j\pmod p .
  \]
  With \(\ell\approx0.5L\) (so \(\binom{\ell}{\ell/2}\approx\sqrt p\)), a direct meet-in-the-middle listing/sorting of all \(P\)-subsets and \(Q\)-subsets solves this in \(O(\sqrt p\log p)\) time and \(O(\sqrt p)\) memory — exactly BSGS/rho complexity. Choosing \(\ell\approx L\) (paper’s Table 3) makes each list \(2^\ell\approx p\) large, worse; choosing smaller \(\ell\) lowers per-attempt cost but lowers success probability. Per-target MITM costs \(p^{1/4}\) only when a solution exists with probability \(p^{-1/2}\), giving total \(p^{3/4}\) if targets are tested independently; precomputing the \(\sqrt p\)-sized subset-sum list restores \(\sqrt p\). Thus the zero-minor/defect mechanism does **not** beat generic birthday/square-root bounds; it is a repackaged subset-sum/2SUM search dressed in linear algebra.
- **Wagner/kSUM:** The condition is equality of two subset sums (a 2-list collision), not a \(k\)-list generalized birthday; the \(\ell\) points are fixed terms and the subset-sum lists have size \(2^{\Theta(\ell)}\) with dependencies. Wagner/kSUM tree methods do not apply to reduce the exponent below \(\sqrt p\) here, and the workspace’s generic \(k\)-sum/3SUM barriers are consistent with the \(\sqrt p\) floor.
- **Semaev/summation polynomials:** Both use the same elliptic-curve divisor/curve-intersection theorem (sum \(=O\) iff degree-\(n'\) curve through \(3n'\) points). Mahalanobis avoids solving bounded Semaev equations by linear algebra, but the zero-minor condition is just a batch of l-subset point-sum relations; finding one still requires the same kind of subset-sum search over \(O(\log p)\) terms. No new point-decomposition solver or algebraic independence gain is supplied.
- **New mechanism?** The signature/defect hash is a valid way to test all zeros of a rectangular matrix via \((d-1)\)-row kernels, and the hyperplane-arrangement language is elementary linear algebra. It saves a factor \(\sim\ell'/d\) relative to testing all \(d\times d\) minors directly, but does not change the exponent; it is a constant-factor/hash implementation optimization inside an exhaustively enumerated family. There is no genuinely new exploitable algebraic mechanism over the older zero-minor recipe.

---

## 7. Proved vs heuristic/unproven; what would refute

**Proved (given standard facts):**
- \(\dim K=\ell=3n'\) exactly for distinct nonzero points; \(K\) is \(\ell\times2\ell\).
- Zero maximal minor of \(K\) on columns \(T\) iff the complement \(S\) of size \(\ell\) sums to \(O\) and gives the relation mod \(p\); weight \(<\ell\) left-kernel vectors do not exist (Riemann–Roch/Bézout, any characteristic).
- Lifting recursion \(K[R,a]=0\leftrightarrow\) zero maximal minor of \(K\); signature matrix equivalence \(A[X,:]\) singular \(\leftrightarrow\det K'[:,b\cup X]=0\) under generic rank assumptions.
- Candidate count \(N_{\rm eff}=\sum_{j=0}^d\binom{\ell'}j^2\); work count \(P_2=\binom{\ell'}d\binom{\ell'+d}{d-1}\) up to polynomial overhead.
- Table 2 numerical probabilities match the \(P_2\) formula with \(\ell'\approx0.6L\), not Eq. (4) with \(P_d\); Table 3 matches Eq. (4) with \(\ell'\approx1.5L\).
- For \(N_{\rm eff}\ll p\), first-moment upper bound \(\Pr_a\le N_{\rm eff}/p+o(1)\), refuting the reported Table 2 high probabilities.

**Heuristic/unproven:**
- Exact per-\(a\) success probability \(\Pr_a\) for arbitrary random \(n_j\): Poisson \(1-e^{-N_{\rm eff}/p}\) is a modeling assumption; dependencies among subset sums of a random set modulo \(p\) are not rigorously controlled. A proof of near-independence or a counterexample with unusually many/few additive collisions would refine thresholds by factors, not the qualitative verdict.
- Asymptotic work exponent uses the leading entropy terms and assumes \(x=d/\ell'>0\) fixed with \(\ell'=\Theta(\log p)\); finite-size \(O(\log L)\) Stirling terms can shift constants by factors \(\sim4\) at 256–500 bits. Multiple-recursion variants, adaptive/structured \(n_i,n_j\), or non-uniform point choices are not covered and would need separate analysis.
- Whether a smarter collision search over penultimate hyperplanes/signature kernels can realize any sub-birthday speedup (the paper merely suggests it).

**What would refute this review / change the verdict:**
- A concrete algorithm or proof that searches a candidate family of size \(\gg N_{\rm eff}\) (e.g. all \(\binom{2\ell'}{\ell'}\) \(Q\)-subsets) in sublinear-in-family time, or a rigorous demonstration that the signature hash/penultimate intersection collision finds zero minors with complexity \(p^{1/2-\varepsilon}\) or \(p^{1-\varepsilon}\) for a fixed \(\varepsilon>0\).
- A parameter regime with \(d/\ell'\to0\) so fast that work exponent \(1+\alpha g(x)\) stays bounded below \(1\); our optimization says the infimum is 1, so a fixed sub-exhaustive gap would contradict the entropy calculation (assuming the candidate family and work count are as modeled).
- A counterexample to the reduction outside the distinct-point/nonzero/\(n'\) assumptions (e.g. small fields, repeated points, points at infinity, rank-deficient \(M\)); these are implementation edge cases, not a break of cryptographic instances.
- Any new algebraic method that solves the subset-sum condition over \(\ell=O(\log p)\) terms without enumerating \(\Theta(p)\) or \(\Theta(\sqrt p)\)-style candidates.

**Prime-field \(O(n^{1/3})\) route?** **No plausible route here.** The method’s best possible exponent is \(p^{1+o(1)}\) (exhaustive-search order, slower than rho), and even replacing its defect enumeration by optimal MITM yields only \(O(\sqrt p)\) time with \(O(\sqrt p)\) memory. A \(p^{1/3}\) ECDLP attack would require a genuinely new algebraic/non-generic mechanism (e.g. an executable sub-\(B^3\) bounded-decomposition oracle in the workspace frontier sense); the zero-minor/signature machinery neither provides one nor suggests one. The paper itself correctly states no security risk at present; this review strengthens that conclusion by identifying the probability overcount and the table/parameter inconsistencies.

---

## Files

- `zero_minor_review.py` — exact probability/table check and exhaustive toy zero-minor ↔ relation verification.
- `zero_minor_review_output.txt` — output (`toy check: PASS`; Table 2/3 comparisons).
- `ZERO_MINOR_ATTACK_REVIEW.md` — this review.
