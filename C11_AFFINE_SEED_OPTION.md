# C11_AFFINE_SEED_OPTION.md

**Assignment C11-13 — Derive a fully charged affine seed algorithm for the MachineFi lattice reduction**

**Deliverables.** `C11_AFFINE_SEED_OPTION.md` (this report), `c11_affine_seed_toy.py`, `c11_affine_seed_output.txt`. No existing workspace file was modified. The deterministic exact-integer/rational script runs in **57.24 s** on this machine (well under 2 min); its transcript is `c11_affine_seed_output.txt` (28 cases, 56 shifts, 0 verification failures). No \(O(n^{1/3})\), practical-ECDLP, or leading-constant reduction is claimed.

---

## 0. Verdict

| Question | Result |
|---|---|
| **1. Formalization and uncharged operations** | **Identified completely.** MachineFi Theorem 2(ii)/verifier assert the mod-3 coset Dijkstra and the final \(O^*(6^{2s})\) time / \(O^*(3^{2s})\) space bounds, but leave uncharged: rational-to-integral scaling, basis reduction/LLL, construction of the parity Voronoi list \(\mathcal A(\Lambda)\) (edges), the affine seed global minimizer for \(h=c_0\) (and every half-translate), all-ties/duplicate/priority-queue handling, bit lengths, and final verification. The packaged D4 check obtains \(\mathcal A\) and the `two_c0` seed by finite-grid brute force (`[-3,3]^4`). |
| **2. Exact ranks 2–8 experiment** | **All checks pass, 0 failures.** For rational positive-definite metrics of ranks \(r=2,\dots,8\) (28 cases, 56 shifts, including tie-rich, nearly singular, adversarial affine shifts, rank2/3 controls, and one explicit rational normalization case): exact reference sphere enumeration, Zhang prefix-LLL/Voronoi \(\mathcal A(\Lambda)\) construction from scratch, affine seed CV descent without a bounding-box oracle, and the proposed mod-3 Dijkstra with all ties recovered. Totals: 31,462 prefix target queries, 38,917 tied minimizers recovered, 131,829 reference points, 0 mismatches, 0 \(2V\)-inequality violations, 0 mod-3 basis-uniqueness violations. |
| **3. Can affine seeds share preprocessing?** | **YES at the algorithm level, conditional on \(\mathcal A(\Lambda)\).** One LLL reduction, one parity list \(\mathcal A(\Lambda)\), one prefix hierarchy and one nontrivial seed CV query for \(h=c_0\) (plus the known seed \(z=0\) for \(h=0\)) are shared across both shifts and all \(2\cdot2^r\) half-translates. Two mod-3 Dijkstras (one per shift) recover all \(2^r\) parity translates each. No multiplicative full CVP per translate: the naive \(2^{r+1}\) separate CV queries would cost \(\Theta(12^r\,\mathrm{poly}(L))\), whereas seed + Dijkstra costs **proved** \(O(6^r\,\mathrm{poly}(L))\) time (conditional on \(\mathcal A(\Lambda)\)) and \(O(3^r\,\mathrm{poly}(L))\) space with an indexed heap. |
| **4. Fully charged preprocessing from scratch** | **STOP the claimed \(6^r\) budget.** The known Zhang prefix-LLL/Voronoi construction of \(\mathcal A(\Lambda)\) has a **proved upper bound** of \(O(L\,(6\cdot 2^{3/2})^r)=O(L\cdot16.970563^r)=O(L\cdot2^{4.084963r})\) ring operations (arithmetic on polynomial bit length), which **exceeds** \(6^r=2^{2.584963r}\). No sharing theorem reduces this prefix construction below \(6^r\). Therefore the unconditional fully charged \(O^*(6^{2s})=O^*(6^r)\) claim is **not established**; only the conditional Dijkstra/seed step has base 6, while preprocessing has a proved bound with base \(16.97\). This is a proof-bound stop, not a proved lower bound: no algorithm is proved to require \(>6^r\). |
| **5. Algebraic validity vs numerical complexity** | **Separated.** The coset-collapse algebra and the mod-3 uniqueness inequality remain valid independently of the cost. The traversal correctness and all-ties claim are proved below and verified. The numerical \(6^r\) solver claim is stopped at preprocessing. No practical ECDLP, \(O(n^{1/3})\), or leading-constant consequence follows. |
| **6. Empirical vs proved bases** | Reported separately: proved conditional Dijkstra/seed base **6**, proved prefix construction base **\(16.9706\)**, proved space bases **3** (indexed heap) and **6** (lazy duplicate heap). Empirical counts/ratios on small exact ranks are listed in §5; they are **not** proofs of asymptotic constants. |

---

## 1. Formalization of the MachineFi lattice reduction subproblem

### 1.1 Input, affine half-translates, required output

Let \(r=2s\) be the rank of the Poisson lattice (MachineFi Theorem 2(ii) uses rank \(2s\), denoted \(r\) here). The data are:

* a nonsingular rational basis matrix \(F\in\mathrm{GL}_r(\mathbb Q)\) defining \(\Lambda=F\mathbb Z^r\);
* a rational symmetric positive-definite metric \(G\in\mathrm{Sym}_r(\mathbb Q)_{>0}\), with
  \[
    \langle x,y\rangle_G=x^Ty\,G\,y,\qquad \|x\|_G^2=x^T G x;
  \]
* the affine vector \(c=c_0=(-a,-2q_1)^t\in\mathbb Q^r\) produced by the coset-collapse identity (audit §2.2), and a parameter \(h\in\{0,c\}\).

For each \(h\in\{0,c\}\) and each coefficient parity \(a\in\{0,1\}^r\) (there are \(2\cdot2^r=2^{r+1}\) half-translates in total), define
\[
  S_{h,a}=\Lambda+h+\frac{Fa}{2}=\{\,Fz+h+Fa/2:z\in\mathbb Z^r\,\}.
\]
The **required output** for MachineFi's Gaussian sum is, for every \((h,a)\in\{0,c\}\times\{0,1\}^r\),
\[
  d_{h,a}=\min_{x\in S_{h,a}}\|x\|_G^2
  \quad\text{and}\quad
  \mathcal T_{h,a}=\{x\in S_{h,a}:\|x\|_G^2=d_{h,a}\}
\]
(the minimum distances feed \(e^{-\pi d_{h,a}}\) and the prefactors \(w_b\), and the tied minimizers are the only surviving terms at large \(\tau\)). The mod-3 coset Dijkstra is a proposed way to obtain all \(d_{h,a}\) and all \(\mathcal T_{h,a}\).

### 1.2 Integral normalization and objective

Zhang's `gaussian.tex` clears denominators before any closest-vector query. Let

* \(q_0\) be the product/lcm of positive denominators of \(F/2\) and \(c\) (so \(B=q_0F\in\mathbb Z^{r\times r}\) and \(c'=q_0c\in\mathbb Z^r\));
* \(g_0\) be the lcm of positive denominators of \(G\), so \(D=g_0G\in\mathbb Z^{r\times r}\) is integral positive definite.

Scaling ambient coordinates by \(q_0\) and doubling \(y=2(q_0x)\) gives the integral model
\[
  y=t+Bz,\qquad t=2q_0h\in\mathbb Z^r\ \ (t=0\text{ for }h=0,\ t=t_c=2q_0c\text{ for }h=c),
\]
with coefficient parity \(z\equiv a\pmod 2\), integral lattice \(B\mathbb Z^r\), integral metric \(D\), and
\[
  f_t(z):=\|t+Bz\|_D^2
  =z^THz+2b^tz+t^TDt
  =:z^THz+2b^tz+c_0,
  \qquad H=B^TDB\in\mathbb Z^{r\times r},\quad b=B^TDt\in\mathbb Z^r.
\]
Under the lcm normalization \(t\) is even integral if \(q_0\) clears \(c\)'s denominators; the algorithms below accept any integral \(t\) (the toy's direct integral battery uses odd \(t_c\neq0\) to probe non-lattice affine cosets, and the rank-4 rational test exercises the exact even-\(t\) normalization path).

Multiplying \(x\) by 2 preserves minimizers, so minimizing over \(S_{h,a}\) is equivalent to minimizing \(f_t(z)\) over \(z\equiv a\pmod2\). In the quotient \(\mathbb Z^r/3\mathbb Z^r\cong\Lambda/3\Lambda\) (there are \(3^r\) cosets), define
\[
  d(c)=\min\{\,f_t(z): z\equiv c\pmod 3\,\},\qquad c\in(\mathbb Z/3\mathbb Z)^r.
\]
The parity Voronoi list is
\[
  \mathcal A(\Lambda)=\{\text{one shortest nonzero vector in each nonzero class of }\Lambda/2\Lambda\text{ and its negative}\},
\]
so \(|\mathcal A(\Lambda)|=2(2^r-1)<2^{r+1}\); in coefficient coordinates it is the set of shortest nonzero vectors in each nonzero class of \(\mathbb Z^r/2\mathbb Z^r\), \(\pm\) included.

### 1.3 Mod-3 uniqueness and tie separation

If \(x\in\mathcal T_{h,a}\) then \(x\) minimizes over the translate \(x+\Lambda\), so for all \(u\in\Lambda\),
\[
  |\langle x,u\rangle_G|\le \tfrac12\|u\|_G^2,
  \qquad\text{i.e.}\qquad
  y:=2x\in 2V(\Lambda),\quad |\langle y,u\rangle_G|\le\|u\|_G^2 .
\]
Consequently, for any \(u\in\Lambda\setminus\{0\}\),
\[
  \|y-3u\|_G^2=\|y\|_G^2-6\langle y,u\rangle_G+9\|u\|_G^2
  \ge \|y\|_G^2+3\|u\|_G^2>\|y\|_G^2 .
\tag{1.1}
\]
Thus every tied minimizer \(y=2x\) is the **strictly unique** shortest vector in its \(\bmod\,3\Lambda\) coset, and two distinct tied minimizers of the same \(h\) cannot lie in the same \(\bmod\,3\Lambda\) coset. Two consequences used in the cost ledger:

1. each tied minimizer of a fixed \(h\) is indexed by a distinct mod-3 coset, so the total number of tied minimizers across all \(2^r\) half-translates for one \(h\) is at most \(3^r\) (and at most \(2\cdot3^r\) for both \(h\in\{0,c\}\), plus all ties stored in coset buckets need at most \(3^r\) entries per shift);
2. the proposed Dijkstra, if it obtains the exact coset minimizers, can recover **all** tied half-translate minimizers by bucketing coset leaders by coefficient parity \(z\bmod2\).

### 1.4 Exactly what the note/verifier left uncharged

The audit (`MACHINEFI_SQRT6_AUDIT.md` §2.2) already identified the main gaps; here is the complete list and what our repair charges:

| Tag | Uncharged operation in note/verifier | Status in this report |
|---|---|---|
| **U1** | Rational-to-integral scaling (\(q_0,g_0\)), bit-length growth of \(B,D,H,b,t\) | Implemented exactly; rank-4 rational test \(q_0=4,g_0=2\), and bit lengths printed for every case. LLL/prefix arithmetic is on \(O(L')\)-bit integers. |
| **U2** | Basis reduction (LLL, Gram–Schmidt lengths \(h_i\), prefix hierarchy, unimodularity) | Exact rational LLL \(\delta=3/4\); \(|\mu_{ij}|\le1/2\), \(h_{i+1}^2\ge h_i^2/2\), \(\det U=\pm1\) checked. Cost is polynomial in \(r,L'\), i.e. no exponential base; empirical LLL totals 211 loops/61 swaps/81 size reductions over all 28 cases. |
| **U3** | Construction of the parity Voronoi edge list \(\mathcal A(\Lambda)\) | Constructed from scratch by Zhang's prefix-LLL/Voronoi recursion (no grid brute force in the proposed method). Size bound is not an algorithm; the actual proved bound has base \(16.97>6\), see §3. |
| **U4** | Affine seed global minimizer for \(h=c_0\) (verifier lines 530–534 brute-forced `z_one` over a finite grid and seeded only cosets attaining the global minimum) | Replaced by one exact Zhang closest-vector descent query using \(\mathcal A(\Lambda)\) and the scale cascade; no bounding-box oracle. For \(h=0\), seed \(z=0\) is exact. |
| **U5** | Traversal correctness and all-ties claim across \(2\cdot2^r\) half-translates; affine seed cosets; tie handling | Proved in §2.3 via descent staying in \(2V(\Lambda)\), uniqueness (1.1), and the fact that all tied global minimizers are joined by \(\mathcal A\)-edges. Verified on all 56 shifts. |
| **U6** | Priority queues, duplicate handling, stored cosets, tied-minimum storage, final verification, bit lengths | Counted explicitly in §2 and §5: relaxations, pushes, stale pops, duplicate skips, max heap size, bucket totals, bit lengths, reference enumeration, 2V/uniqueness checks. |

---

## 2. Algorithms implemented (all exact)

### 2.1 Exact LLL and Zhang prefix parity list \(\mathcal A(\Lambda)\)

We work in the integral coefficient Gram matrix \(H=B^TDB\). Exact rational LLL with \(\delta=3/4\) produces a unimodular \(U\in\mathrm{GL}_r(\mathbb Z)\) and \(H_{\rm red}=U^THU\), reduced basis columns \(b_1,\ldots,b_r\) (ambient vectors of \(BU\)), Gram–Schmidt coefficients \(\mu_{ij}\) and orthogonal squared lengths \(h_i^2\). All verification is exact Fraction arithmetic, no floating decisions.

**Prefix recursion** (`zhang_tex/gaussian.tex`, lines 58–67). For \(i=1\): \(\mathcal A_1=\{\pm b_1\}\). For \(i=2,\ldots,r\), for every nonzero parity class \(\varepsilon\in\{0,1\}^i\setminus\{0\}\):

1. Write \(w_\varepsilon=\sum_{j<i}\varepsilon_jb_j\) and let \(k\) range over integers with \(k\equiv\varepsilon_i\pmod2\) and
   \[
     |k|\le K_i:=\left\lfloor\sqrt{2^i-1}\right\rfloor .
   \]
   This bound is valid because back-substitution in the Gram–Schmidt basis gives a vector in every parity class with squared norm \(\le \sum_{j\le i}h_j^2\le(2^i-1)h_i^2\), and the last orthogonal coefficient contributes \(k^2h_i^2\).
2. For target \(t=k b_i+w_\varepsilon\), find the shortest vector in the affine lattice \(t+2L_{i-1}\) by Zhang's Voronoi descent using the list \(2\mathcal A_{i-1}\) (scaled cascade: for scales \(s=j,j-1,\ldots,0\), while some \(a\in\mathcal A_{i-1}\) satisfies \(\langle y,a\rangle_D>2^s\|a\|_D^2\), replace \(y\leftarrow y-2^{s+1}a\)). The final \(y=t+2u\) has coefficient parity \(\varepsilon\); keep the shortest \(y\) over \(k\), and include \(\pm y\) in \(\mathcal A_i\).
3. The final list \(\mathcal A_r\) is converted back to original coefficient vectors \(z=Uu\) and ambient vectors \(Bz\). Every nonzero mod-2 class in the original basis appears exactly once (up to the chosen sign), and a tie class stores the deterministic first shortest vector plus its negative.

**Correctness of descent.** Zhang's lemma: the inequalities \(2\langle y,v\rangle_D\le\|v\|_D^2\) for \(v\in\mathcal A(\Lambda)\) imply membership in the closed Voronoi cell \(V(\Lambda)\); a violated \(v\) decreases \(\|y\|_D^2\) by at least \(\|v\|_D^2\). Starting at scale \(2^j\) with \(2^j\ge2\|y\|+1\), the cascade maintains the \(2V\) invariant and ends in \(V(M)\), i.e. at a shortest vector of the coset. In the toy, the returned \(\mathcal A(\Lambda)\) shortest norm agrees with the independent exact reference for every nonzero mod-2 class in all 28 cases.

**Proved cost of building \(\mathcal A(\Lambda)\) from scratch.** Let \(L'\) be polynomial bit length after normalization. At level \(i\):
* number of parity classes \(2^i-1\le2^i\);
* number of \(k\)-values per class \(\le K_i+1\le2^{i/2}+1\);
* hence \(Q_i\le(2^i-1)(2^{i/2}+1)<2\cdot2^{1.5i}\) target queries;
* each query is on rank-\((i-1)\) lattice \(2L_{i-1}\) with list size \(|\mathcal A_{i-1}|=2(2^{i-1}-1)<2^i\). By Zhang's scale bound, a query uses at most \(3^{i-1}\) strict descents per scale, at most \(<2^i\) list entries per scan, and at most \(O(L')\) scales. So one query costs at most
  \[
    O\bigl(L'\,3^{i-1}\,2^i\bigr)
  \]
  ring operations (each on \(O(L')\)-bit integers).
* Therefore
  \[
    T_{\rm prefix}
    =O\!\left(L'\sum_{i=1}^{r}2^{1.5i}\,3^{i-1}\,2^i\right)
    =O\!\left(L'\sum_{i=1}^{r}(6\cdot2^{3/2})^i\right)
    =O\!\left(L'\cdot16.970563^r\right)
    =O\!\left(L'\cdot2^{4.084963\,r}\right).
  \tag{2.1}
  \]
  The sum is geometric with ratio \(6\cdot2^{3/2}=16.970563>1\), so the top level dominates. This is a rigorous worst-case upper bound from the cited Zhang construction; it is not a lower bound on all possible \(\mathcal A\)-construction methods.

Space for the prefix recursion: storing \(\mathcal A_i\) lists plus intermediate data is \(O(2^r)\) vectors of dimension \(r\) and polynomial-bit entries, i.e. \(O(2^r\,\mathrm{poly}(L'))\) bits; plus LLL polynomial data. Storing the final \(\mathcal A(\Lambda)\) alone is \(O(2^r\,\mathrm{poly}(L'))\) bits (the construction may release earlier lists).

### 2.2 Affine seed CV query (shared preprocessing)

For a fixed shift \(t\) (specifically \(t=t_c\)), \(b=B^TDt\). For each edge \(a\in\mathcal A(\Lambda)\) (coefficient vector), \(\langle t+Bz,Ba\rangle_D=b\cdot a+z\cdot(Ha)\). Use the same scale cascade with list \(\mathcal A(\Lambda)\):

* start with \(z=0\), \(y=t\);
* for \(s=j,j-1,\ldots,0\) (where \(2^j\ge2\|t\|_D+1\)): while some \(a\in\mathcal A(\Lambda)\) satisfies \(2\langle y,Ba\rangle_D>2^s\|Ba\|_D^2\), replace \(z\leftarrow z-2^sa\) and \(y\leftarrow y-2^sBa\);
* return \(z_{\rm seed}\) and \(f_t(z_{\rm seed})=\|t+Bz_{\rm seed}\|_D^2\).

For \(h=0\), \(z_{\rm seed}=0\) is already the unique global minimizer (norm 0). For \(h=c\), this is **one** closest-vector query to \(\Lambda\), no exhaustive bounding-box oracle.

**Proved cost of the one seed query:** at most \(3^r\) descents per scale, each scanning \(|\mathcal A(\Lambda)|<2^{r+1}\) entries, and \(O(L')\) scales:
\[
  T_{\rm seed}=O\bigl(L'\,3^r\,2^r\bigr)=O\bigl(L'\,6^r\bigr)
\]
(same exponential base \(6\) as the claimed Dijkstra budget; one query for the whole problem, not one per half-translate). The toy's far-shift `2I_deep` test at \(t=5\cdot\mathbf 1\) exercises the cascade: rank \(r\) seed uses \(2r\) descents (4 at \(r=2\), 16 at \(r=8\)) and exact scale scans, returning \(z_{\rm seed}=-2\cdot\mathbf 1\) of norm \(r\).

### 2.3 Proposed mod-3 Dijkstra and proof that it recovers every tied minimizer

For each shift \(t\) (separately for \(h=0\) and \(h=c\)):

1. Compute \(z_{\rm seed}\) as above; node key for a coefficient vector \(z\) is \(f_t(z)=\|t+Bz\|_D^2\) (exact integer).
2. Initialize best[\(z_{\rm seed}\bmod3\)] \(=z_{\rm seed}\) with key \(f_t(z_{\rm seed})\).
3. Repeat: pop unsettled coset \(c\) with smallest key; its stored representative is \(z_c\). For every \(a\in\mathcal A(\Lambda)\), form \(z_n=z_c+a\), new coset \(c_n=z_n\bmod3\), and candidate key \(f_t(z_n)\) (computed from exact integer increments \(f_t(z_c+a)=f_t(z_c)+2a^T(H z_c)+a^THa+2b^Ta\)). If \(c_n\) is not settled and the candidate improves its stored key/representative, update and push.
4. When a coset settles, bucket its representative \(z_c\) by parity \(a=z_c\bmod2\): for each parity \(a\), keep the minimum settled key and all coset representatives achieving it. Output these minima and all tied representatives for all \(2^r\) parities.

**Proof of correctness (all cosets that contain parity minimizers, and all ties).**

* *Descent stays in \(2V\).* Zhang's descent step from \(y\in2V(\Lambda)\) subtracts a violating \(a\) and produces \(y'\in2V(\Lambda)\) (the rescaling argument in `gaussian.tex`: \(y/\rho\in V\) and \(y/\rho-a\in V\), so \((y-a)/\rho\in V\subseteq2V\)); the norm strictly decreases.
* *Every vector in \(2V(\Lambda)\) is strictly unique in its mod-3 coset* by (1.1). This applies at every intermediate \(y_i\) of a descent chain starting from a parity minimizer \(y_0=2x\in2V(\Lambda)\).
* *Descent from any non-global coset minimizer reaches a global minimizer.* A shortest vector of coset \(c\bmod3\Lambda\) lies in \(3V(\Lambda)\); if it is not in \(V(\Lambda)\), a violating \(a\in\mathcal A\) gives a shorter vector in coset \(c-a\). Repeating reaches a global minimizer \(y_g\in V(\Lambda)\subseteq2V(\Lambda)\) of \(T=2h+\Lambda\). Reversing the chain from a parity minimizer \(y^*\) gives a sequence of vectors \(y_i\in2V(\Lambda)\) with strictly increasing exact norms, each \(y_i\) the unique shortest vector of its mod-3 coset, related by \(y_{i}=y_{i-1}-Ba_i\), \(a_i\in\mathcal A\). Thus when Dijkstra settles a coset at its exact key, it relaxes the next coset with exactly \(y_i\); by induction every parity-minimizer coset is reached with its exact unique representative.
* *Starting from one global minimizer reaches all tied global minimizers.* If \(y,y'\in V(\Lambda)\) are tied global minimizers of the affine lattice \(T\), then \(w=y'-y\in\Lambda\) is a Voronoi-relevant vector (the segment between them lies on a face of \(V(\Lambda)\)); a Voronoi-relevant vector is the unique shortest vector in its nonzero class of \(\Lambda/2\Lambda\) up to sign, so \(\pm w\in\mathcal A(\Lambda)\). Hence \(y'\) is reached from \(y\) in one \(\mathcal A\)-edge at the same minimal key. All tied global minimizers are therefore settled at the global-minimum key before any larger key.
* *Bucket minima and all ties.* Every settled coset representative is a valid lattice point of its parity, so its key is at least the true parity minimum. Every true tied parity minimizer is settled with its exact key by the chain argument, and distinct tied minimizers of the same parity lie in distinct mod-3 cosets (by (1.1)). Therefore each parity bucket minimum equals \(d_{h,a}/4\), the bucket list contains every tied minimizer, and no non-minimizer coset can lower a bucket below the truth. Cosets outside \(2V\) may have multiple tied shortest representatives or settle with suboptimal labels, but this cannot affect the bucket minima or the discovery of any \(2V\) parity minimizer.

**Conditional cost of Dijkstra (given \(\mathcal A(\Lambda)\)).** Per shift:
* nodes \(3^r\), each settled once; edges per node \(|\mathcal A|=2(2^r-1)<2^{r+1}\);
* total relaxations \(<3^r\cdot2^{r+1}=2\cdot6^r\) (both shifts \(<4\cdot6^r\));
* exact key update/evaluation costs \(O(r)\) integer multiplications on \(O(L')\)-bit integers (or \(O(r^2)\) direct norm); heap operations cost \(O(\log 3^r)=O(r)\) comparisons. With an indexed binary heap/decrease-key, one heap entry per coset, space \(O(3^r\,\mathrm{poly}(L'))\) bits. With a lazy binary heap (as in the toy), duplicate entries can transiently exceed \(3^r\) heap entries: worst-case pushes \(\le\) relaxations \(=O(6^r)\), so space is \(O(6^r\,\mathrm{poly}(L'))\) unless an indexed heap is used; empirically at \(r=8\) our lazy heap peaked at 11,535 entries \(>3^8=6,561\).
* Total conditional time per shift \(O(6^r\,\mathrm{poly}(L'))\), both shifts and the one seed query still \(O(6^r\,\mathrm{poly}(L'))\) with base \(6\); space \(O(3^r\,\mathrm{poly}(L'))\) with indexed heap (or \(O(6^r)\) with lazy heap). Tied-minimum output storage: at most \(3^r\) coset representatives per shift (sum of bucket lengths \(\le3^r\) by uniqueness) and at most \(2\cdot3^r\) for both shifts.

### 2.4 Exact independent reference enumeration

For each shift and each case, the reference computes all tied minimizers independently of the proposed \(\mathcal A\)/Dijkstra:

1. Solve continuous minimizer \(z^*=-H^{-1}b\), and for each coefficient parity \(a\in\{0,1\}^r\) find a certified valid candidate by enumerating nearest parity integers per coordinate and running exact integer coordinate descent by \(\pm2\) (parity-preserving). Let \(R^2\) be the maximum candidate objective over all parities. This is a rigorous upper bound on every parity minimum (any parity-optimal vector has norm\(^2\le R^2\)).
2. Enumerate **every** integer \(u\) in the reduced-coordinate Gram–Schmidt ball \((u-u^*)^T H_{\rm red}(u-u^*)\le R^2-c^*\) using exact Fraction Fincke–Pohst recursion, and retain points with exact integer norm\(^2\le R^2\). This returns all tied minimizers per parity (no bounding-box oracle; exact rational square bounds with exact final norm check).
3. Verify proposed \(\mathcal A(\Lambda)\) shortest norms against the \(h=0\) reference parity minima; verify every parity minimum and the complete tied-minimizer set (sorted coefficient vectors, not only minima) from Dijkstra against the reference; verify each recovered tied minimizer satisfies the \(2V\) inequalities \(|\langle y,Ba\rangle_D|\le\|Ba\|_D^2\) for all \(a\in\mathcal A\), and the basis mod-3 uniqueness inequality \(\|y-3Be_j\|_D^2>\|y\|_D^2\) for all \(j\).

The reference enumeration is test-harness work with its own exponential ball size; its point counts are reported for transparency, not claimed as the proposed solver cost.

---

## 3. Sharing theorem and rigorous complexity statement

### 3.1 Sharing preprocessing across affine translates: yes

All \(2\cdot2^r\) half-translates are obtained from:

* **one** LLL reduction \(U\);
* **one** prefix hierarchy and **one** final parity list \(\mathcal A(\Lambda)\) (basis-independent as a set of lattice vectors);
* **one** seed CV query for \(h=c_0\) (plus the trivial seed 0 for \(h=0\));
* **two** mod-3 Dijkstras, one per shift \(h\in\{0,c\}\).

No per-translate CVP is performed. A naive approach running one Zhang CV query per half-translate would have \(2\cdot2^r=2^{r+1}\) queries, each costing up to \(O(6^r\mathrm{poly}(L'))\), i.e. \(O(12^r\mathrm{poly}(L'))\). The mod-3 traversal amortizes all \(2^r\) parities of a fixed shift into one \(3^r\)-coset pass of \(O(6^r\mathrm{poly}(L'))\); the two shifts cost a factor 2 (absorbed in \(O^*\)), not a factor \(2^r\).

### 3.2 Proved bounds vs MachineFi's claimed budget

| Stage | Proved time bound (ring/bit ops with polynomial bit length) | Proved space | Exponential base in \(r=2s\) |
|---|---|---|---|
| Rational normalization + exact LLL | polynomial in \(r,L'\) | polynomial | none (base 1) |
| **Prefix-LLL/Voronoi construction of \(\mathcal A(\Lambda)\)** | \(O(L'\cdot(6\cdot2^{3/2})^r)=O(L'\cdot16.970563^r)\) (Eq. 2.1) | \(O(2^r\,\mathrm{poly}(L'))\) | **16.970563** (proved upper bound) |
| One affine seed CV query \(h=c\) | \(O(L'\cdot6^r)\) | \(O(2^r\,\mathrm{poly}(L'))\) | 6 |
| Two mod-3 Dijkstras | \(O(6^r\,\mathrm{poly}(L'))\) (relax \(<4\cdot6^r\) both shifts) | \(O(3^r\,\mathrm{poly}(L'))\) indexed heap; \(O(6^r)\) lazy heap | **6** (conditional on \(\mathcal A\)) |
| All tied minima storage | output \(\le2\cdot3^r\) representatives | \(O(3^r\,\mathrm{poly}(L'))\) | 3 |
| Final verification (toy harness) | reference enumeration + \(O(\text{ties}\cdot|\mathcal A|)\) checks | reference point set | not part of solver |

Comparison:
\[
  16.970563^r>6^r,\qquad
  2^{4.084963r}>2^{2.584963r}=6^r \quad\text{for all }r\ge1.
\]
Thus **the known prefix construction bound alone exceeds the claimed \(6^r\) budget** by a factor \((2^{3/2})^r=2.828^r\) asymptotically in this upper-bound accounting. Even the target-enumeration/list-scan product without the worst-case \(3^{i-1}\) descent factor is \(\Theta(2^{1.5i}\cdot2^i)=\Theta(5.65685^i)\), which is below \(6^i\) asymptotically but leaves only a 6% margin and is multiplied by the actual descent/scale factor; Zhang's proved \(3^{i-1}\) per-scale descent bound pushes the rigorous bound to \(16.9706^r\). No sharing theorem for prefix construction reducing below \(6^r\) is present in the note, the audit, or Zhang's `gaussian.tex`; our own sharing is for the seed/Dijkstra stage only.

**Stopping rule (C11-13).** The prefix construction bound (2.1) exceeds the claimed \(6^r\) budget and no sharing theorem reducing it is available. We therefore **stop the complexity claim** that the fully charged MachineFi lattice step runs in deterministic \(O^*(6^{2s})=O^*(6^r)\). The algebraic coset-collapse identity and the mod-3 uniqueness inequality remain valid; the conditional seed+Dijkstra algorithm and its all-ties correctness remain valid; the unconditional numerical complexity claim is not established. This is not a lower bound: a future better \(\mathcal A(\Lambda)\) construction or amortized sharing argument might restore a \(6^r\) or better bound, but neither is proved here.

---

## 4. Experimental battery (ranks 2–8, exact)

Cases (all exact integers/rationals; each case runs both shifts \(h=0\) and \(h=c\)):

* `Z_unimod`: \(B=D=I_r\), \(t_c=e_1\) (Euclidean tie-rich half-translates: \(3^r\) ties at \(h=0\)).
* `2I_deep`: \(B=2I_r\), \(D=I_r\), \(t_c=5\cdot\mathbf 1\) (deep-hole affine translation; same parity minima as shift \(\mathbf1\) with \(2^r\) global ties one per parity, while \(\|t_c\|^2=25r\) exercises the seed CV scale cascade; rank \(r\) seed has \(2r\) descents).
* `Droot` (rank \(r\ge3\)): \(D_r=\{x\in\mathbb Z^r:\sum x_i\text{ even}\}\) root lattice chain basis (all columns norm\(^2=2\)), \(D=I_r\), \(t_c=e_1\) (odd-sum non-lattice affine coset; ties at both shifts); rank 2 is the hexagonal metric \(D=\bigl[\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\bigr]\).
* `near_sing`: \(B=\mathrm{diag}(2,1,\dots,1)\), nearly singular block \([[N,N],[N,N+1]]\oplus I_{r-2}\) with \(N=49,25,16,9,9,9,4\) for \(r=2,\dots,8\), \(t_c=e_1\) (nontrivial affine coset; condition number \(\sim4N^2\) in the block).
* `r4_rational_norm`: \(F=\frac12 D_4\text{-chain}\), \(G=\frac12 I_4\), \(c=\frac14e_1\); normalization gives \(q_0=4,g_0=2\), \(B=2D_4\text{-chain}\), \(D=I_4\), \(t_c=2e_1\).

Rank \(8\) runs three cases (`2I`, `Droot`, `near_sing`) to keep the deterministic script comfortably below 2 minutes; all categories occur at rank 8 and all ranks 2–8 are covered (28 cases, 56 shifts).

### 4.1 Per-case verification summary

All 28 cases: `A_ref_ok=True`; all 56 shifts: `mismatches=0`, `twoV_viol=0`, `uniq_viol=0`; exact tied-minimizer sets (sorted coefficient vectors per parity) match reference in every shift. Examples of affine seeds (h=c):

| Case | rank | \(t_c\) | seed \(z\) | seed norm\(^2\) | seed scales/descents/checks | global ties | total ties recovered |
|---|---:|---|---|---:|---|---:|---:|
| `Z_unimod` | 2 | \((1,0)\) | \((-1,0)\) | 0 | 3/1/19 | 1 | 9 |
| `2I_deep` | 2 | \((5,5)\) | \((-2,-2)\) | 2 | 6/4/46 | 4 | 4 |
| `2I_deep` | 8 | \((5,\dots,5)\) | \((-2,\dots,-2)\) | 8 | 6/16/4072 | 256 | 256 |
| `Droot` | 4 | \((1,0,0,0)\) | \((0,0,0,0)\) | 1 | 3/0/90 | 1 | 40 |
| `Droot` | 8 | \((1,0,\dots,0)\) | \((0,\dots,0)\) | 1 | 3/0/1530 | 1 | 3280 |
| `near_sing` | 2 | \((1,0)\) | \((0,-1)\) | 1 | 5/1/33 | 1 | 4 |
| `near_sing` | 7 | \((1,0,\dots,0)\) | \((0,-1,0,\dots,0)\) | 1 | 4/1/1143 | 1 | 972 |
| `near_sing` | 8 | \((1,0,\dots,0)\) | \((-1,1,0,\dots,0)\) | 1 | 4/1/2168 | 1 | 2916 |
| `r4_rational_norm` | 4 | \((2,0,0,0)\) | \((0,0,0,0)\) | 4 | 4/0/120 | 1 | 40 |

Reference enumeration confirms all tied minimizers, not just minima; e.g. at \(h=0\) on \(Z^r\) and \(2I\) the reference and Dijkstra both recover \(3^r\) ties (\(9,27,81,243,729,2187,6561\) for ranks \(2,\dots,8\)), and `Droot`/`near_sing` recover thousands of ties per shift with zero mismatches.

### 4.2 Per-rank costs and empirical ratios (from saved output)

| rank | cases | prefix queries | prefix descents | prefix checks | Dijkstra settled | Dijkstra relaxations | Dijkstra pushes | elapsed (s) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 20 | 2 | 172 | 72 | 432 | 75 | 0.01 |
| 3 | 4 | 88 | 12 | 1,984 | 216 | 3,024 | 241 | 0.02 |
| 4 | 5 | 375 | 144 | 20,968 | 810 | 24,300 | 946 | 0.10 |
| 5 | 4 | 984 | 524 | 124,206 | 1,944 | 120,528 | 2,524 | 0.46 |
| 6 | 4 | 2,876 | 1,852 | 778,349 | 5,832 | 734,832 | 8,079 | 2.11 |
| 7 | 4 | 8,720 | 7,827 | 5,232,736 | 17,496 | 4,443,984 | 26,075 | 10.87 |
| 8 | 3 | 18,399 | 25,428 | 23,408,713 | 39,366 | 20,076,660 | 58,411 | 43.67 |

Totals over 28 cases / 56 shifts: prefix queries 31,462; prefix descents 35,789; prefix checks 29,567,128; Dijkstra settled 65,736; relaxations 25,403,760; pushes 96,351 (updates 96,295); stale pops 30,615; duplicate-settled skips 12,701,880; duplicate-nonimproving skips 12,605,585; maximum lazy-heap size 11,535 at rank 8; tied minima found 38,917; reference points 131,829; verification failures 0. h=c seed totals: 84 descents, 17,028 inequality checks, 117 scales.

Observed **empirical** per-case-average growth ratios (not proofs): rank \(8/7\) Dijkstra relaxations \(6.024\), prefix target queries \(2.813\) (close to the target-enumeration factor \(2^{3/2}\approx2.828\)), prefix checks \(5.965\), prefix descents \(4.332\). Empirically the actual prefix checks in these small cases happen to grow near \(6\times\) per rank because actual descents per query are far below the worst-case \(3^{i-1}\); **this is not a proved bound** and cannot replace the rigorous \(16.97^r\) upper bound in §3.2. Conversely, the proved conditional Dijkstra base is exactly \(6\) (relaxations \(=3^r\cdot2(2^r-1)\approx2\cdot6^r\) per shift), and the proved prefix bound exceeds \(6^r\).

### 4.3 Bit lengths and administrative cost (all charged)

* Observed maximum bit lengths in the battery: \(B\le2\), \(D\le6\), \(H\le8\), \(H_{\rm red}\le6\), \(U\le2\), \(\mathcal A\) coefficient \(z\le3\), ambient \(Bz\le3\), \(t_c\le3\). General rational input of total bit length \(L\): \(q_0,g_0,B,D,H,U\) have bit lengths polynomial in \(r,L\) by determinant/minor bounds and exact rational LLL; all vector coordinates and norm keys fit in \(O(r\log r+L')\) bits (prefix coordinates from \(k\le2^{r/2}\) and reduced basis coefficients), so each relaxation/key comparison/heap comparison is polynomial-bit arithmetic. Proved time bounds above are ring-operation bounds times \(L'^{O(1)}\) bit cost.
* Normalization test: \(F=\frac12 D_4\)-chain, \(G=\frac12I_4\), \(c=\frac14e_1\) gives \(q_0=4\), \(g_0=2\), \(B=2D_4\)-chain, \(D=I_4\), \(t_c=2e_1\); exact agreement of algorithm and reference on both shifts (40+49 ties).
* Basis reduction: exact LLL, 211 loops/61 swaps/81 size reductions over all cases; polynomial bit cost, no exponential factor. LLL output checked: \(|\mu_{ij}|\le1/2\), \(h_{i+1}^2\ge h_i^2/2\), unimodular \(U\).
* Edge construction: size exactly \(2(2^r-1)\)=6,14,30,62,126,254,510 for ranks 2–8; constructing it from scratch is the bottleneck charged in (2.1). Storing \(\mathcal A\) is \(O(2^r)\) vectors; all entries exact.
* Seeds: \(h=0\) seed \(z=0\) cost 0; \(h=c\) one CV query per shift, counted in seed scales/descents/checks; no bounding box.
* Priority queues/duplicates: per shift at most \(3^r\) settled nodes, \(<2\cdot6^r\) relaxations; lazy heap duplicate pushes are charged (empirical max 11,535 at \(r=8\)), and an indexed heap restores \(O(3^r)\) space. Tie handling in cosets outside \(2V\) cannot corrupt bucket minima; all \(2V\) parity-minimizer cosets are unique and settled exactly.
* Tied minima: all 38,917 recovered and matched against exact reference (not only minima but full sorted sets); total per shift \(\le3^r\) by (1.1), storage charged; final \(2V\) and mod-3 uniqueness verification checks counted (0 violations).
* Final verification: exact reference sphere enumeration 131,829 points across 56 shifts, exact Fraction arithmetic; this is an independent test harness cost, not part of the proposed solver's claimed bound, and its exponential ball size is not used as a lower/upper bound on the solver.

---

## 5. Bottom line

1. **Algebraically**, MachineFi's coset-collapse identity and mod-3 uniqueness inequality are valid. The mod-3 Dijkstra with parity Voronoi edges \(\mathcal A(\Lambda)\), seeded by one Zhang closest-vector query for \(h=c_0\) (and \(z=0\) for \(h=0\)), recovers **all** half-translates and **all** tied minimizers for ranks 2–8 in our exact tests, with a complete correctness proof given in §2.3.
2. **Sharing**: affine seeds **do share preprocessing** without multiplicative full CVP per translate: one LLL, one \(\mathcal A(\Lambda)\), one prefix hierarchy, one seed CV query, and two mod-3 Dijkstras suffice for all \(2\cdot2^r\) half-translates. Conditional on \(\mathcal A(\Lambda)\), the proved cost is \(O^*(6^r)\) time and \(O^*(3^r)\) space (indexed heap), with \(r=2s\).
3. **Fully charged complexity**: **stopped**. Building \(\mathcal A(\Lambda)\) from scratch by the known Zhang prefix-LLL/Voronoi descent has a proved worst-case upper bound \(O^*(16.970563^r)=O^*(2^{4.084963r})\), which exceeds the claimed \(6^r=2^{2.584963r}\). No sharing theorem reduces the prefix construction below \(6^r\). Therefore the unconditional \(O^*(6^{2s})\) solver claim is not established. Empirical small-rank counts are reported separately and are not substituted for a proof.
4. **No ECDLP/practical claim**: nothing here changes the asymptotic \(\sqrt{12}\) landscape, proves \(O(n^{1/3})\), or threatens practical elliptic-curve discrete logarithms.

---

## 6. Reproducibility and files

```
python c11_affine_seed_toy.py > c11_affine_seed_output.txt
```

(The delivered output was written UTF-8; script deterministic, exact integer/rational arithmetic, runtime **57.24 s** < 2 min.)

Files produced (no existing file modified):

* `C11_AFFINE_SEED_OPTION.md` — this report.
* `c11_affine_seed_toy.py` — exact deterministic implementation: normalization, rational LLL, Zhang prefix parity-list construction, affine seed CV descent, mod-3 Dijkstra, exact Fincke–Pohst reference enumeration, 28-case rank 2–8 battery, cost/verification ledger.
* `c11_affine_seed_output.txt` — full transcript: per-case levels/costs/seeds/verification, per-rank proved-vs-empirical summary, totals, runtime, stopping-rule verdict.
