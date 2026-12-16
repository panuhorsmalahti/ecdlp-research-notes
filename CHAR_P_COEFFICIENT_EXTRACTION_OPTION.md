# Characteristic-\(p\) coefficient extraction for bounded Semaev decomposition counts

**Status:** direction-4 option analysis / obstruction note (15 Dec 2026). No
existing workspace file was modified. Companion tiny toy:
`char_p_coeff_toy.py`; captured deterministic output:
`char_p_coeff_output.txt` (runtime ~9.4 s, tiny \(p\le 17\) section tests plus
a few \(p=101\) identity checks).

**Verdict.** The exact characteristic-\(p\) identities work, and the count can
be written as a single scalar coefficient of a rational generating function
built from the power-sum rational function \(W_A(z)=\sum_{a\in A}1/(1-az)\)
and \(S^{p-1}=S(X^p)/S(X)\), without materialising the \(B^m\) evaluation
tensor in the formula. **The proposed section-operator mechanism does not
give a sublinear-in-\(p\) transition or an \(O(B^2)\)-preprocessing /
\(O(B)\)-query algorithm.** Two explicit obstructions appear:

1. **State dimension \(\Theta_m(B^m)\).** For fixed target \(T\), the
   denominator is
   \[
   H_T(z)=\Bigl(\prod_{i=1}^m Q_A(z_i)\Bigr) S_T^*(z),\qquad
   Q_A(z)=\prod_{a\in A}(1-az),
   \]
   with per-variable degree \(\deg_{z_i}H_T=\deg Q_A+d_i\) and
   \(d_i\le 2^{m-1}\). The numerator space preserved by all Cartier sections
   has dimension
   \[
   D_{\rm state}=\prod_{i=1}^m \deg_{z_i} H_T
   \asymp (B+d_1)\cdots(B+d_m)=\Theta_m(B^m)
   \]
   for \(B\gg d_i\). There are \(p^m\) section operators. In the tiny toys
   one-step section numerators already span \(12\!-\!16\) of \(16\) states
   (\(m=2\)) and \(91\!-\!125\) of \(125\) (or up to \(125\) of \(216\)) states
   (\(m=3\)); reachable spans under repeated sections for \(m=2\) are
   \(12\!-\!16\) of \(16\). No small invariant state compression is observed.
2. **Dense transition volume \(\Theta_m(p^mB^m)\).** A direct transition uses
   \(H_T^{p-1}=H_T(z_1^p,\ldots,z_m^p)/H_T(z)\); its monomial box has
   \[
   V_{\rm dense}=\prod_{i=1}^m\bigl((p-1)\deg_{z_i}H_T+1\bigr)
   =\Theta_m(p^mB^m)
   \]
   positions (measured supports are nearly the full box below). At target
   parameters \(B=n^{1/6}\sim p^{1/6}\): \(D_{\rm state}=n^{m/6}\) and
   \(V_{\rm dense}=n^{7m/6}\), e.g. for \(m=2\): \(n^{1/3}\) state and
   \(n^{7/3}\) dense transition; for \(m=5\): \(n^{5/6}\) state and
   \(n^{35/6}\) transition. The \(H_T^{p-1}\) computation is target-dependent
   and cannot be amortised cheaply across targets.

Two important qualifications are made explicit below. First, "transition
cost \(\Theta(p)\)" is **not** a universal theorem: the univariate case
(\(m=1\)) admits Bostan–Mori coefficient extraction in
\(\widetilde O(B\log p)\), and for \(m=2\) an ordinary resultant computes the
count in \(\widetilde O(B)\) field operations independent of \(p\). Second,
for \(m\ge2\) a naive multivariate Bostan–Mori index-halving does not help:
the denominator multidegree is multiplied by \(2^{m-1}\) per binary digit,
giving \(p^{m-1}\) degree growth after \(\log_2p\) halvings. Whether some specialised
algorithm can extract only the \(O_m(1)\) needed scalar coefficients in time
sublinear in \(p\) and below \(B^m\) is left **open**, not proved impossible;
no such mechanism is supplied by the section/rational-function formulation.
No \(O(n^{1/3})\) algorithm is claimed or implied anywhere.

---

## 1. Exact identities and generating function

Let \(p\) be prime, \(A=\{a_1,\ldots,a_B\}\subset\mathbb F_p\) a factor-base
coordinate set (interval, multiplicative subgroup/coset when \(B\mid p-1\),
arbitrary set, or actual \(x\)-coordinates of \(\mathbb F_p\)-points). Let
\[
S_T(x_1,\ldots,x_m)=S_{m+1}(x_1,\ldots,x_m,T)\in\mathbb F_p[x_1,\ldots,x_m],
\]
with individual degrees \(d_i\le d_m=2^{m-1}\) and total degree
\(\Delta_T=O_m(1)\). Define
\[
C_T=\#\{x\in A^m:S_T(x)=0\},\qquad
\Sigma_T=\sum_{x\in A^m}S_T(x)^{p-1}\in\mathbb F_p.
\]
For \(x\in\mathbb F_p^m\), \(S_T(x)^{p-1}\) is \(0\) if \(S_T(x)=0\) and
\(1\) otherwise. Hence the exact integer count satisfies
\[
\boxed{\ C_T \equiv B^m-\Sigma_T \pmod p.\ }
\]
Only the residue mod \(p\) is produced by characteristic-\(p\) algebra; if
\(C_T\ge p\) the exact integer is not determined (Section 4).

### 1.1 Power-sum rational generating function

Put
\[
Q_A(z)=\prod_{a\in A}(1-az),\qquad
P_A(z)=\sum_{a\in A}\prod_{b\in A,\ b\ne a}(1-bz),\qquad
W_A(z)=\frac{P_A(z)}{Q_A(z)}=\sum_{a\in A}\frac1{1-az}
=\sum_{j\ge0}\Bigl(\sum_{a\in A}a^j\Bigr)z^j.
\]
Then \(Q_A(0)=1\), \(\deg Q_A=B\) if \(0\notin A\) and \(B-1\) if
\(0\in A\). For an interval \(Q_A\) is generically dense of degree \(B\);
for a multiplicative subgroup/coset \(H=c\mu_B\) with \(B\mid p-1\), it is
2-sparse: \(Q_A(z)=1-c^Bz^B\) and \(W_A(z)=B/(1-c^Bz^B)\). Arbitrary \(A\)
is handled by the product tree in \(\widetilde O(B)\) field operations.

Let \(S_T^*(z_1,\ldots,z_m)=z_1^{d_1}\cdots z_m^{d_m}
S_T(z_1^{-1},\ldots,z_m^{-1})\) (reversed polynomial; individual degrees
\(\le d_i\)). For a polynomial \(F\),
\[
\sum_{x\in A^m}F(x)
=\operatorname{CT}_{z_1,\ldots,z_m}
\Bigl[\Bigl(\prod_{i=1}^m W_A(z_i)\Bigr)
F(z_1^{-1},\ldots,z_m^{-1})\Bigr].
\]
Applying this to \(S_T^{p-1}\), using
\(S_T(x)^{p-1}=S_T(x^p)/S_T(x)\) formally in \(\mathbb F_p(x)\) and
\(S_T(z^{-1})^{p-1}
=(\prod_i z_i^{-d_i(p-1)})\,S_T^*(z)^{p-1}\), gives the exact coefficient
formula
\[
\boxed{
\Sigma_T
=[z_1^{d_1(p-1)}\cdots z_m^{d_m(p-1)}]\,
\Bigl(\prod_{i=1}^m W_A(z_i)\Bigr)S_T^*(z)^{p-1}
=[z_1^{d_1(p-1)}\cdots z_m^{d_m(p-1)}]\,
\frac{\bigl(\prod_i P_A(z_i)\bigr)S_T^*(z_1^p,\ldots,z_m^p)}
     {\bigl(\prod_i Q_A(z_i)\bigr)S_T^*(z_1,\ldots,z_m)} .
}
\]
This is an identity of rational functions in \(\mathbb F_p(z)\), valid
where the denominator is nonzero; at \(S_T=0\) the original definition by
the zero indicator is the primary object. The toy checks the polynomial
identity \(S_T^*(z)S_T^*(z)^{p-1}=S_T^*(z^p)\) and the coefficient formula
against exhaustive grid evaluation.

### 1.2 One-section form

Let
\[
H_T(z)=\Bigl(\prod_{i=1}^m Q_A(z_i)\Bigr)S_T^*(z),\qquad
N_0(z)=\prod_{i=1}^m P_A(z_i),\qquad
G_T(z)=\frac{N_0(z)}{H_T(z)}.
\]
In characteristic \(p\), \(H_T(z)^p=H_T(z_1^p,\ldots,z_m^p)\). Define the
Cartier section (for \(r\in\{0,\ldots,p-1\}^m\))
\[
\Lambda_r\Bigl(\sum_{n\in\mathbb N^m}c_nz^n\Bigr)
=\sum_{k\in\mathbb N^m}c_{pk+r}z^k.
\]
Then
\[
\Lambda_r(G_T)=\frac{\Lambda_r(N_0H_T^{p-1})}{H_T}.
\]
If \(p>d_i\), put \(r_i=p-d_i\). For each monomial \(z^\alpha\) of
\(S_T^*\) with \(\alpha_i<d_i\),
\[
[z^{d(p-1)-p\alpha}]G_T
=[z^{d-1-\alpha}]\,\Lambda_{p-d}(G_T),
\]
so
\[
\boxed{
\Sigma_T=\sum_{\substack{\alpha\in\operatorname{supp}S_T^*\\
\alpha_i<d_i\ \forall i}} c_\alpha\,
[z_1^{d_1-1-\alpha_1}\cdots z_m^{d_m-1-\alpha_m}]\,
\Lambda_{p-d}\!\left(\frac{\prod_i P_A(z_i)}
{\bigl(\prod_i Q_A(z_i)\bigr)S_T^*(z)}\right).
}
\]
Only the small coefficient box \(0\le k_i\le d_i-1\) of one section is
needed; small \(p\le d_i\) simply requires more base-\(p\) digits/sections.
This shows that the scalar count can be expressed without constructing the
\(B^m\) grid tensor. It does not yet say that the section numerator or its
transition can be computed cheaply.

---

## 2. State dimension, transition dimension, dependence on \(p,B,m\)

### 2.1 State space (proved)

Write \(\delta_i=\deg_{z_i}H_T=\deg Q_A+d_i\) (assuming the top
\(S_T^*\)-monomial is present; degenerate leading terms can be handled by
using the actual degree). For a proper rational function \(N/H_T\) with
\(\deg_{z_i}N<\delta_i\), in characteristic \(p\)
\[
\Lambda_r\!\left(\frac{N}{H_T}\right)
=\frac{\Lambda_r(NH_T^{p-1})}{H_T},\qquad
\deg_{z_i}\Lambda_r(NH_T^{p-1})\le\delta_i-1,
\]
because \(\deg_{z_i}(NH_T^{p-1})<p\delta_i\) and division by \(p\) preserves
the bound. Therefore the vector space
\[
V_{H_T}=\{N\in\mathbb F_p[z_1,\ldots,z_m]:
\deg_{z_i}N<\delta_i\ \forall i\},\qquad
\dim_{\mathbb F_p}V_{H_T}=\prod_{i=1}^m\delta_i,
\]
is invariant under all \(p^m\) section maps on numerators. For generic
\(H_T\) the experimental reachable spans are comparable to this full
dimension (Section 3); analytically \(\dim V_{H_T}=\prod_i(\deg Q_A+d_i)\)
is the unavoidable ambient state bound for this rational-function
representation.

- \(D_{\rm state}\asymp B^m\) for \(B\gg d_i\), independent of \(p\).
- Number of section operators/symbols: \(p^m\) (exponential in arity \(m\)).
- For \(m=1\): \(D_{\rm state}=\deg H_T\asymp B\).
- For fixed \(m=5,6\) and \(B=n^{1/6}\): \(D_{\rm state}\approx B^m=n^{m/6}\)
  (\(\sim n^{5/6},n\)); already the dense-grid scale in the worst cases.

At target \(B=n^{1/6}\) (so \(p\sim n\sim B^6\)):
\[
\begin{array}{c|cc}
m & D_{\rm state}\sim B^m & V_{\rm dense}\sim p^mB^m\\
\hline
2 & n^{1/3} & n^{7/3}\\
3 & n^{1/2} & n^{7/2}\\
5 & n^{5/6} & n^{35/6}\\
6 & n^1 & n^7
\end{array}
\]
The query budget is \(O(B)=n^{1/6+o(1)}\), preprocessing budget
\(O(B^2)=n^{1/3+o(1)}\), and \(m=5\) rejection budget \(B^{o(1)}\).

### 2.2 Direct transition cost (proved for the explicit construction)

The section denominator power
\[
H_T^{p-1}=\Bigl(\prod_i Q_A(z_i)^{p-1}\Bigr)
S_T^*(z)^{p-1}
=\frac{H_T(z_1^p,\ldots,z_m^p)}{H_T(z)}
\]
is a polynomial in the box with \(\Theta(\prod_i((p-1)\delta_i+1))
=\Theta(p^mB^m)\) coefficient positions. Computing it by dense algebra,
or even storing all \(p^m\) section numerators of length
\(\prod_i\delta_i\), costs at least \(\Omega(p^mB^m)\) field-element
positions; polynomial multiplication adds logarithmic/FFT factors. The
factor \(Q_A^{p-1}\) alone is univariate of degree \(\sim pB\); at target
parameters \(pB=B^7\gg B^2\) already, so precomputing even these univariate
pieces exceeds the preprocessing budget. The sparse subgroup shortcut
\(Q_A=1-c^Bz^B\) only reduces the \(Q_A^{p-1}\) factor from \(\Theta(pB)\)
to \(p\) terms; after multiplying by \(S_T^{*(p-1)}\) (which has
\(\Theta_m(p^m)\) terms for fixed-degree \(S_T^*\)) the final box is still
\(\Theta_m(p^mB^m)\)-scale, and the state dimension \(B^m\) is unchanged.

### 2.3 What is and is not a sublinear-in-\(p\) transition

This distinction is important because the naive phrase "transition cost
\(\Theta(p)\)" is not universally valid:

- **\(m=1\) is genuinely sublinear in \(p\).** Coefficient extraction of
  \(P(z)/Q(z)\) at \(n\sim p\) via Bostan–Mori costs
  \(\widetilde O(B\log p)\) field operations and keeps denominator degree
  \(B+d\), independent of \(p\). Thus a universal \(\Theta(p)\) lower bound
  for all section/coefficient algorithms is false; the issue is
  multivariate coefficient extraction and state dimension.
- **Naive multivariate Bostan–Mori / sign-halving is not sublinear.**
  To halve all \(m\) index coordinates by parity one multiplies numerator
  and denominator by all \(2^m-1\) sign variants of \(H_T(-)\). The product
  denominator is even in every variable but written in
  \(w_i=z_i^2\) has multidegree \(2^{m-1}\delta_i\) (degree doubles per
  halving for \(m=2\); factor \(2^{m-1}\) for general \(m\)). After
  \(t\sim\log_2p\) halvings the per-variable degree is
  \(\sim 2^{(m-1)t}\delta_i\sim p^{m-1}\delta_i\), not bounded as in the
  univariate case. The toy verifies the \(m=2\) first step:
  \(\deg_i(H)=[3,3]\) becomes \(\deg_i(Q_{\rm even}\text{ in }w_i)=[6,6]\).
  For \(m=3\) the factor is \(4\) per halving; for \(m\ge2\) this route pays
  at least \(p^{m-1}\)-degree growth (and worse dense box volume), and
  direct Frobenius \(p\)-section grows the numerator to \(p^m\) scale.
- **Elimination gives an independent sublinear-in-\(p\) scalar count.**
  Product-tree/resultant elimination of one variable computes the exact
  count in \(\widetilde O(B^{m-1})\) field operations, independent of \(p\)
  (already recorded in `INCONSISTENCY_CERTIFICATES_OPTION.md`); for \(m=2\)
  this is \(\widetilde O(B)\ll D_{\rm state}=O(B^2)\). Thus the
  characteristic-\(p\) method does not even beat known elimination for
  \(m=2\), and for \(m=3\) it gives \(B^3\) state vs \(\widetilde O(B^2)\)
  elimination; neither is \(O(B)\), and for \(m=5,6\) the resulting
  \(B^{m-1}\) per-target costs are far above the target budgets.
- **Open status.** No unconditional lower bound rules out a specialised
  coefficient-extraction algorithm that computes only the \(O_m(1)\) scalar
  coefficients in the boxed formula in time \(<B^m\) and sublinear in \(p\)
  for \(m\ge3\), nor a compressed Cartier module far smaller than
  \(V_{H_T}\). None is exhibited by the rational-generating-function or
  section formalism, by multivariate Bostan–Mori, or by the tiny
  experiments; finding one would have to beat resultant elimination
  \(\widetilde O(B^{m-1})\) and then face witness recovery and the budget
  gaps below.

Consequently there is **no \(O(B^2)\)-preprocessing / \(O(B)\)-query
mechanism** in this direction: even if a transition were somehow made
polylogarithmic in \(p\), the generic state size \(B^m\) and target-dependent
denominator power \(H_T^{p-1}\) remain; for \(m\ge3\) state \(B^m\) already
exceeds the \(B^{1+o(1)}\) recovery/query budget, and for \(m=5\) the
\(B^{o(1)}\) rejection budget would require a sub-\(B^m\) scalar extraction
and compressed state that are not known.

---

## 3. Tiny falsifiable experiments

Code/output: `char_p_coeff_toy.py` / `char_p_coeff_output.txt` (~9.4 s).
**Stand-in labels:** tiny primes \(p=5,7,11,13,17\), synthetic Semaev
\(S_3,S_4\) on \(y^2=x^3+x+1\) reduced mod \(p\), \(A\) subset of
\(\mathbb F_p\) (interval, subgroup, arbitrary, or one set containing 0).
For identity checks, T101 \(p=101,a=59,b=6\) actual \(x\)-coordinates of
\(\mathbb F_p\)-points, \(m=2,3\), \(B=2\), three targets \(T=0,1,2\).
Truth is exhaustive \(S^m\) evaluation; no cryptography, no \(m=5/6\), no
DLP pipeline.

### 3.1 Identity and caveat checks

- T101 \(p=101\), \(m=2\) and \(m=3\), \(B=2\): the identity
  \(C_T\equiv B^m-\sum_{A^m}S_T^{p-1}\pmod p\) matches `zeros mod p` on
  \(3/3\) targets for each arity.
- Signed/repeated coordinates: T101 \(m=2,B=2\), signed-sum targets
  \(x=2,63\) each have `grid zeros=2` (ordered signed \(x\)-tuples,
  including sign branches; not a distinct-subset count).
- **Mod-\(p\) ambiguity examples**:
  - \(p=11,m=2,A=\mathbb F_{11}\) (\(B=11\)), \(T=0\): exact grid zeros
    \(=12\), char-\(p\) residue \(=1\); difference \(11\) is a positive
    multiple of \(p\).
  - \(p=5,m=3,A=\{1,2,3,4\}\), \(T=1\): exact grid zeros \(=10\), char-\(p\)
    residue \(=0\); residue 0 cannot distinguish \(10=2p\) zeros from none.
- The polynomial identity \(S^*(z)S^*(z)^{p-1}=S^*(z^p)\) was checked
  directly for \(p=7,m=2,T=1\) (9 terms, exact).

### 3.2 Section extraction and state/transition measurements

All 15 section rows below matched the brute-force exact count residue
(`sec_sum == brute_sum`, `ok=True`; zero counts printed separately).
`delta` lists \(\deg_{z_i}H_T\); `Dstate` is \(\prod_i\delta_i\);
`sections` is \(p^m\); `rank1` is the \(\mathbb F_p\)-rank of the \(p^m\)
one-step section numerators \(\Lambda_r(G_T)\); `orbit` is the linear span
dimension reached from \(N_0\) under all repeated sections (computed only for
selected small \(m=2\) rows); `box` is \(\prod_i((p-1)\delta_i+1)\) and
`Hpow_terms` is the actual nonzero support of \(H_T^{p-1}\).

| \(m\) | \(p\) | \(B\) | \(A\) type | \(\delta\) | `Dstate` | `sections` | `rank1` | `orbit` | `box` | `Hpow_terms` | zeros / `sec` |
|---:|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---|
| 2 | 5 | 2 | interval \(\{1,2\}\) | [4,4] | 16 | 25 | 15 | - | 289 | 234 | 1 / 3 |
| 2 | 7 | 2 | interval \(\{1,2\}\) | [4,4] | 16 | 49 | 16 | 16 | 625 | 544 | 0 / 4 |
| 2 | 11 | 2 | interval \(\{1,2\}\) | [4,4] | 16 | 121 | 12 | 12 | 1681 | 1534 | 0 / 4 |
| 2 | 13 | 2 | interval \(\{1,2\}\) | [4,4] | 16 | 169 | 14 | 14 | 2401 | 2208 | 0 / 4 |
| 2 | 17 | 2 | interval \(\{1,2\}\) | [4,4] | 16 | 289 | 15 | - | 4225 | 3957 | 1 / 3 |
| 2 | 13 | 3 | interval \(\{1,2,3\}\) | [5,5] | 25 | 169 | 25 | - | 3721 | 3427 | 0 / 9 |
| 2 | 13 | 3 | subgroup \(\{1,3,9\}\) | [5,5] | 25 | 169 | 25 | - | 3721 | 3151 | 0 / 9 |
| 2 | 13 | 3 | arbitrary \(\{2,5,7\}\) | [5,5] | 25 | 169 | 23 | - | 3721 | 3376 | 0 / 9 |
| 2 | 11 | 5 | subgroup \(\{1,3,4,5,9\}\) | [7,7] | 49 | 121 | 45 | - | 5041 | 4766 | 2 / 1 |
| 2 | 5 | 2 | contains 0 \(\{0,1\}\) | [3,3] | 9 | 25 | 8 | - | 169 | 126 | 1 / 3 |
| 3 | 5 | 1 | interval \(\{1\}\) | [5,5,5] | 125 | 125 | 91 | - | 9261 | 7303 | 1 / 0 |
| 3 | 5 | 2 | interval \(\{1,2\}\) | [6,6,6] | 216 | 125 | 125 | - | 15625 | 12414 | 4 / 4 |
| 3 | 5 | 2 | subgroup \(\{1,4\}\) | [6,6,6] | 216 | 125 | 91 | - | 15625 | 12534 | 4 / 4 |
| 3 | 5 | 2 | arbitrary \(\{2,3\}\) | [6,6,6] | 216 | 125 | 119 | - | 15625 | 12410 | 0 / 3 |
| 3 | 7 | 1 | interval \(\{1\}\) | [5,5,5] | 125 | 343 | 91 | - | 29791 | 25479 | 1 / 0 |

Observations:

- Identity/formula exactness holds for interval, subgroup, arbitrary and
  \(0\)-containing sets, and for both \(m=2,3\); polynomial coefficients
  remain exact mod \(p\) even when the exact integer count exceeds \(p\).
- The state bound grows exactly as \((B+d)^m\) in the table
  (\(m=2\): 16 at \(B=2,16\) at \(B=2\), 25 at \(B=3\), 49 at \(B=5\);
  \(m=3\): 125 at \(B=1\), 216 at \(B=2\)). It is independent of \(p\).
- `Hpow_terms` is nearly the full dense box and grows like \(p^m\) for fixed
  \(B,m\): for \(m=2,B=2\), box \(289,625,1681,2401,4225\) and terms
  \(234,544,1534,2208,3957\) at \(p=5,7,11,13,17\); for \(m=3,B=1\), box
  \(9261,29791\) and terms \(7303,25479\) at \(p=5,7\). Subgroup sparsity
  barely changes support or state dimension (`Hpow_terms` 3151 vs 3427 at
  \(p=13,B=3\); rank 25 both).
- One-step section ranks and reachable orbit spans fluctuate with
  \(p,T,A\) (finite-field specialisation), but in these tiny cases they are
  a substantial fraction of the full \(B^m\) state space
  (e.g. \(12\!-\!16\) of \(16\); \(91\!-\!125\) of \(125\); up to \(125\)
  observed when \(p^m<D_{\rm state}\)). No tiny \(O(1)\)/\(O(B)\) invariant
  state subspace was observed.
- For \(m=2\), adding one sign-halving step doubles denominator degree:
  `[3,3] -> [6,6]` in the \(w_i=z_i^2\) variables (Section 2.3). For
  \(m=3\) the corresponding factor is \(4\) per halving.

---

## 4. Exactness caveats: mod \(p\), signed/repeated coordinates, witnesses

1. **Only \(C_T\bmod p\) is returned.** The formula
   \(C_T\equiv B^m-\sum_{A^m}S_T(x)^{p-1}\pmod p\) is exact in
   \(\mathbb F_p\), but if \(C_T\ge p\) the integer is lost. The toy exhibits
   \(C_T=12\equiv1\pmod{11}\) (\(p=11,m=2,A=\mathbb F_{11}\)) and
   \(C_T=10\equiv0\pmod5\) (\(p=5,m=3,B=4\)). In a sparse generic regime
   typical counts are small, but worst-case/structured factor bases can have
   counts that are positive multiples of \(p\); then a residue of 0 is
   ambiguous between "no decomposition" and "a positive multiple of \(p\)
   decompositions", and decision/witness recovery cannot rely on it.
   Recovering the exact integer would require extra information (additional
   moduli/lifts or a different root-counting mechanism), not supplied by the
   characteristic-\(p\) indicator.
2. **Signed and repeated points.** For \(x\)-coordinate factor bases each
   \(x\) represents two points \(\pm P\) (except 2-torsion). A grid zero of
   \(S_{m+1}\) means some choice of signs satisfies
   \(\sum\varepsilon_iP_i=\pm T\) over \(\overline{\mathbb F}_p\); ordered
   \(m\)-tuples include repeats \(x_i=x_j\), \(x_i=T\), and sign branches.
   The count is therefore an ordered signed-tuple count, not a count of
   distinct point sets; the \(2^{m-1}\) sign symmetry and repeated-point
   orbits multiply counts by constants (and can affect collision/mod-\(p\)
   issues). If \(A\) contains field values that are not \(x\)-coordinates of
   \(\mathbb F_p\)-points of \(E\), Semaev zeros can represent
   \(\mathbb F_{p^2}\)/off-curve algebraic relations, not valid rational
   factor-base decompositions. One must restrict \(A\) to actual
   \(x\)-coordinates on the chosen curve branch and/or verify recovered
   points.
3. **Witness recovery is extra and not free.** A scalar count mod \(p\)
   gives no \(m\)-tuple witness; recursive restriction to subsets
   \(A'\subset A\) (or binary search on factor-base labels) requires changing
   \(Q_A,P_A\) and recomputing the target-dependent rational/section object
   for each query. That multiplies per-target work by \(O(m\log B)\) oracle
   calls (each paying transition cost), and still suffers the mod-\(p\)
   ambiguity when counts can be multiples of \(p\). Storing the full section
   state to backtrack costs \(D_{\rm state}\cdot p^m\)-scale data, no better
   than the direct dense representation. Cost per new target is therefore at
   least the transition cost above; only \(Q_A,P_A\) and the sparse Semaev
   template are target-independent.

---

## 5. Cost accounting, budgets, and hidden preprocessing red flags

At \(B=n^{1/6}\sim p^{1/6}\) the standard budgets (matching
`CODEX_NEXT_IDEAS.md`, `INCONSISTENCY_CERTIFICATES_OPTION.md`,
`FOURIER_SPARSE_KSUM_OPTION.md`) are:

| arity | role | required cost |
|---|---|---|
| \(m=5\) | rejection per unsuccessful target | \(B^{o(1)}=p^{o(1)}\) |
| \(m=5\) | recovery per successful target | \(B^{1+o(1)}=p^{1/6+o(1)}\) |
| \(m=6\) | rejection and recovery per target | \(B^{1+o(1)}=p^{1/6+o(1)}\) |
| all | total preprocessing \(P\) | \(O(B^2)=O(n^{1/3+o(1)})\) |
| all | query \(Q\) | \(O(B)=O(n^{1/6+o(1)})\) |

The characteristic-\(p\) rational/section route gives at least:

| object | dependence on \(p,B,m\) | cost vs budget |
|---|---|---|
| \(Q_A,P_A,W_A\) preproc | \(\widetilde O(B)\) (interval dense; subgroup 2-sparse) | fits \(P\le B^2\), but is not the bottleneck |
| single target \(S_T^*\), \(N_0\) | \(O_m(1)\) sparse / polynomial in \(T\) | cheap |
| numerator state space \(V_{H_T}\) | \(\prod_i(\deg Q_A+d_i)=\Theta_m(B^m)\) | \(m=5\): \(B^5=n^{5/6}\gg B^{o(1)}\); \(m=6\): \(B^6=n\gg B^{1+o(1)}\) |
| direct transition / \(H_T^{p-1}\) box | \(\Theta_m(p^mB^m)\) (e.g. \(p^2B^2\) for \(m=2\), \(p^3B^3\) for \(m=3\)) | far above \(P\le B^2\) and \(Q\le B\) for any \(m\ge2\) |
| \(p^m\) section operators/symbols | \(p^m\) | exponential in arity |
| exact scalar count via elimination (control) | \(\widetilde O(B^{m-1})\), independent of \(p\) | \(m=2\) \(\widetilde O(B)\); \(m=3\) \(\widetilde O(B^2)\); \(m=5\) \(\widetilde O(B^4)\), \(m=6\) \(\widetilde O(B^5)\); all above required \(B^{1+o(1)}/B^{o(1)}\) |

**Hidden preprocessing / accounting red flags.**

- Treating the denominator power \(H_T^{p-1}\) or the \(p^m\) section
  numerators as free precomputation hides \(\Theta(p^mB^m)\) per target
  (and it is target-dependent through \(S_T^*\)).
- Precomputing \(H_T^{p-1}\) for many targets costs \(N\) times that, and a
  full target table is \(\Theta(p^{m+1}B^m)\)-scale; the symbolic target
  eliminant is not a compact section transition.
- Storing \(Q_A^{p-1}\) even univariately costs \(\Theta(mpB)\); at target
  parameters \(pB=B^7\gg B^2=P_{\rm budget}\). Multiplying it by the
  \(p^m\)-scale \(S_T^{*(p-1)}\) returns to \(p^mB^m\).
- Claiming "the tensor is not expanded" is true algebraically, but the
  numerator box \(V_{H_T}\) plus \(H_T^{p-1}\) is at least as large as the
  expanded \(B^m\) grid (and often larger by \(p^m\)); no compressed state
  construction is given.
- Interval/subgroup structure can make \(Q_A\) 2-sparse but does not reduce
  \(B^m\) state dimension, transition box, or generic section rank in the
  toy; subgroup structure also requires \(B\mid p-1\), outside generic
  prime-order prime-field scope.
- Witness recovery via subset recursion is not charged in a scalar-count
  claim; each restriction changes \(Q_A\) and requires new target-dependent
  section computations.
- A "count" mod \(p\) is not an exact decision count when positive multiples
  of \(p\) are possible; no extra lifting/preprocessing is free.

---

## 6. Proved vs empirical vs open; what would change the verdict

**Proved (or exact algebra/toy verification).**

- Zero-indicator identity \(C_T\equiv B^m-\sum_{A^m}S_T^{p-1}\pmod p\) and
  the coefficient formula with \(W_A=P_A/Q_A\) and
  \(S^*\)-reversal.
- \(S^{p}=S(X^p)\) and \(S^{p-1}=S(X^p)/S(X)\) as rational identities;
  Cartier section formula \(\Lambda_r(N/H)=\Lambda_r(NH^{p-1})/H\) and
  invariance of the numerator box \(V_{H_T}\) of dimension
  \(\prod_i\deg_{z_i}H_T\sim\Theta_m(B^m)\).
- Dense box volume \(\prod_i((p-1)\delta_i+1)\) of \(H_T^{p-1}\); p^m
  section symbols; direct construction costs at least this scale.
- Univariate Bostan–Mori coefficient extraction in \(\widetilde O(B\log p)\)
  (so no universal \(\Theta(p)\) lower bound); sign-halving degree
  multiplier \(2^{m-1}\) per binary digit for multivariate Bostan–Mori
  (generic bound; verified first step for \(m=2\)).
- Exact toy agreement for all tested tiny cases and the mod-\(p\)
  counterexamples; no exact integer recovery from residue alone.

**Empirical (tiny \(p\le17\), \(m=2,3\), \(B\le5\)).**

- \(H_T^{p-1}\) support is near the full dense box and scales like \(p^m\)
  with \(p\); subgroup vs interval vs arbitrary changes constants/support
  slightly, not state dimension or order of growth.
- One-step section rank and reachable orbit spans are a substantial fraction
  of \(B^m\) in tested cases (with target/field fluctuations); no tiny
  \(O(1)\)/\(O(B)\) invariant state subspace is observed.
- Signed/repeated coordinate multiplicities seen on T101.

**Open / not proved.**

- No unconditional lower bound shows that every possible algorithm for the
  scalar count or for the needed \(O_m(1)\) coefficients must cost
  \(\Omega(p^mB^m)\) or even \(\Omega(B^m)\); for \(m=2\), resultants already
  compute the count in \(\widetilde O(B)\) independent of \(p\). A
  specialised sublinear-in-\(p\), sub-\(B^m\) coefficient extractor for
  \(m\ge3\), or a compressed Cartier module with explicitly constructible
  cheap transition, is not ruled out by the toy but is not provided here.
- The exact reachable orbit dimension of a generic denominator/section seed
  is not proved to equal \(B^m\) for all generic \(H_T\); the invariant space
  dimension is an upper bound and the tiny experiments show no small
  invariant compression.
- Bounds on sparse/succinct representations of the relevant numerators or on
  generic multivariate rational coefficient extraction over \(\mathbb F_p\)
  remain open; generic CP-rank/tensor lower bounds are heuristic only.

**What would refute/change this negative verdict.**

- An explicit algorithm computing the required scalar count for arbitrary
  \(A\) and generic target \(T\) in time \(o(B^m)\) and sublinear in \(p\)
  (or at least within \(B^{1+o(1)}\) for \(m=6\) and \(B^{o(1)}\) for
  \(m=5\) rejection), with a proven transition/state representation smaller
  than \(V_{H_T}\sim B^m\), together with a witness-recovery mechanism of
  comparable cost and no hidden target table. It must also beat known
  elimination \(\widetilde O(B^{m-1})\) and handle the mod-\(p\) ambiguity
  for exact nonzero decisions. No such mechanism is known and none follows
  from the characteristic-\(p\) coefficient identities alone.

**Bottom line:** the characteristic-\(p\) zero indicator and rational
generating function formulation are exact and compact as *formulas*, but
the multivariate section state space is \(\Theta_m(B^m)\), the direct
transition is \(\Theta_m(p^mB^m)\), and only \(C_T\bmod p\) is obtained.
No sublinear-in-\(p\) transition or \(O(B^2)\)-preprocessing / \(O(B)\)-query
mechanism emerges; the frontier is unchanged and **no \(O(n^{1/3})\)
algorithm is claimed or implied**.

---

**Files created (no existing files modified):**
`CHAR_P_COEFFICIENT_EXTRACTION_OPTION.md`,
`char_p_coeff_toy.py`,
`char_p_coeff_output.txt`.

## Audit note (`CHAR_P_COEFFICIENT_EXTRACTION_AUDIT.md`)

Algebraic identities, Cartier indices p>d_i, ambient state/box dimensions,
Bostan-Mori qualification (no universal Theta(p) LB), sign-halving multiplier,
mod-p counterexamples, all15 toy rows correct; rerun8.25s vs9.22s captured exact.
Corrections:
- Theta_m(B^m) state dimension only proved ambient upper bound
  prod(deg Q_A+d_i), not reachable/algorithmic state LB.
- m=3 toy ranks B=2 out of216 states not125; one-step rank capped p^m=125;
  orbit computed only for three m2 rows.
- Missing hypothesis H_T(0)=S_T*(0)!=0 for power-series/Cartier expansion
  (holds tested synthetic S3,S4); p<=d_i untested.
- Cited resultant baseline only proves O~(B^{m-1}) zero/nonzero decision/norm;
  "exact count" m>=3 unsupported (m2 needs multiplicity/squarefree handling).
- Bostan-Mori O~(B log p) requires reducing degree~pd numerator mod H_T.
- Sign-halving dense box worse for m>=3; at m2 matches direct scale; scope
  p^{m-1} growth to naive sign-halving route. No O(n^(1/3)) claim.
