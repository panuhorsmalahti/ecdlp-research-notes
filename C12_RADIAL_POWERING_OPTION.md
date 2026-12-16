# C12_RADIAL_POWERING_OPTION.md

**C12-19 (CODEX_NEXT_IDEAS_12.md, lines 237-250): can radial geometric weights be summed by powering a pair in a truncated ring, closing the C11-01 radial-table interface, and can the geometric radius factor pass through auxiliary-prime evaluation before expensive series arithmetic?**

Date: 16 December 2026. Scope: exact ring algebra, exact finite tests over `GR(27,5)` and auxiliary finite fields, CRT reconstruction, and hidden-factor cost accounting. No existing file was modified.

Deliverables (only these three files were created):
- `C12_RADIAL_POWERING_OPTION.md` (this note)
- `c12_radial_powering_toy.py` (deterministic exact checker, standard library only, reuses `codex9_interpolation_check.py`)
- `c12_radial_powering_output.txt` (saved run: **1105 assertions passed, 0 failed; 351 low-coefficient equality checks; 25 negative-control mismatches; 17 negative controls; 1137 auxiliary residue equalities; 114 extra-check-point equalities; 0.750 s**; peak tracemalloc **222,899 bytes = 0.213 MiB**)

**Evidence labels.** **PROOF** = algebra valid in any associative unital ring (no field, no inversions, no prime characteristic needed except where stated) together with the C11-01/arithmetic.tex setup stated here. **TOY** = exact finite computation in this workspace over small rings and primes; toys falsify/confirm the algebra and interface but are not Zhang's full theta/Gaussian/Section-8 evaluator and instantiate no elliptic curve or ECDLP computation.

---

## 0. Bottom line

1. **Pair block concatenation is exact over any associative unital ring (PROOF).** For
   \[
   \mathcal B_m(u)=\left(u^m,\;G_m(u)\right),\qquad G_m(u):=\sum_{i=0}^{m-1}u^i,
   \]
   define the concatenation product
   \[
   (a,b)\star(c,d):=(ac,\;b+ad).
   \]
   Then \(\mathcal B_m(u)\star\mathcal B_n(u)=\mathcal B_{m+n}(u)\), associatively, without inverting \(u\), \(u-1\), or anything else. Binary left-to-right powering of \(\mathcal B_1(u)=(u,1)\), with squaring \((a,b)^2=(a^2,b+ab)\) and append-\(1\) \((a,b)\star(u,1)=(au,b+a)\), computes \((u^m,G_m(u))\) using exactly
   \[
   2\lfloor\log_2 m\rfloor+\operatorname{popcount}(m)-1
   \quad\text{ring multiplications and}\quad
   \lfloor\log_2 m\rfloor+\operatorname{popcount}(m)-1
   \quad\text{additions}
   \]
   for \(m\ge1\) (and \(0\) operations for \(m=0,1\)). It works unchanged at \(u=1\), \(u=0\), nonunits, nilpotents, and zero divisors. Special values: \(\mathcal B_m(1)=(1,m\cdot1)\); \(\mathcal B_0(0)=(1,0)\); \(\mathcal B_m(0)=(0,1)\) for \(m\ge1\) (using \(0^0=1\) as the empty product in the \(i=0\) term). The usual closed form \((u^m-1)/(u-1)\) is neither needed nor valid for nonunits/\(u=1\).

2. **Geometric radial tables close the C11-01 compressed interface (PROOF + TOY).** For one or several unit bases \(U_b(t)\in R[t]/(t^{K+1})\) with exponents \(a_b\in\mathbb Z\), combined base \(U(t):=\prod_b U_b(t)^{a_b}\) (or use \(\prod_b\) directly) and geometric scalar weights \(w_j=w_0r^j\), the radial table entries and the frequency sum are
   \[
   T_j^{(s)}(t)=w_j\,U(t)^{s+a(j-J)}=T_0^{(s)}(t)\,(rU(t)^a)^j,
   \]
   \[
   S_{s,z}(t):=\sum_{j=0}^{J}T_j^{(s)}(t)z^j
   =w_0\,U(t)^{s-aJ}\,G_{J+1}\!\left(r\,z\,U(t)^a\right)\pmod{t^{K+1}}.
   \]
   The prefactor \(w_0U^{s-aJ}\) is independent of the frequency phase \(z\) and is computed once per base/group; each frequency costs one pair powering of length \(J+1\) in \(S[t]/(t^{K+1})\), i.e. \(O(\log J)\) ring/series multiplications and \(O(K)\) live series slots, with **no materialized \((J+1)\times(K+1)\) table**. Shifted exponent \(s\) and shifted start index \(J_0\ldots J\) use the same identity with a modified prefactor (Section 1.2). Weights that are not geometric cannot be compressed by one pair; the nongeometric control \(w_j=j+1\) is rejected and forces a per-\(j\) scan/materialization.

3. **The geometric factor passes through auxiliary-prime evaluation and reconstructs (PROOF + TOY).** Choose coordinate polynomial representatives in \([0,M_0)\) for every \(R\)-element and parse the radial-frequency expression as an ordinary integer polynomial \(Z_c(X)\) for each \(t\)-coefficient \(c\). At an auxiliary prime \(\ell\) and a field point \(X=x_s\) avoiding roots of the base polynomials, evaluation \(X\mapsto x_s\) is a ring homomorphism on the polynomial lift, commutes with truncation in \(t\) and with pair recursion, and lets the entire geometric pair powering be done in the small ring \(\mathbb F_\ell[t]/(t^{K+1})\) instead of \(R[t]/(t^{K+1})\). Interpolating each \(t\)-coefficient in \(X\) from \(D_Z+1\) points per prime, applying CRT across primes until the modulus exceeds \(2U_Z\), and reducing mod \((M_0,\widetilde f)\) reconstructs the exact \(R[t]/(t^{K+1})\) result, including late division by \(p^e\). Five exact CRT tests (J=7,31; scalar and ring phases; dense base) reconstruct the exact reference polynomials; no mismatch occurred. The saved run has **1137/1137** pairwise auxiliary-residue equalities (pair vs direct field scan) and **114/114** extra-check-point equalities.

4. **Verdict and ceiling.** The block-pair algorithm is a valid exact implementation of the compressed geometric radial-frequency sum. It avoids materializing the \(O(JK)\) C11-01 radial table and avoids an \(O(J)\) radius scan per frequency, replacing them by \(O(\log J)\) ring products per frequency plus one shared prefactor setup per group. In the auxiliary-prime route the pair work is over small prime fields and CRT reconstructs the result, avoiding expensive lifted-ring series arithmetic before reduction. This is a **hidden-factor/interface optimization for selected geometric weights only**: it changes no leading constant, leaves the paper's \(\sqrt{12}\) bound and C11-01's \(+1\) table/W factor accounting intact, and makes no \(O(n^{1/3})\) or practical ECDLP claim. Non-geometric weights, arbitrary-phase table materialization, or cleared weights geometric only after mod-\(M_0\) wrap must be rejected/fallback unless separately charged.

---

## 1. Formal algebra and algorithms

### 1.1 Pair concatenation (PROOF)

Let \(S\) be any associative ring with identity \(1\) and zero \(0\), not necessarily commutative or a domain. Define the block pair \(\mathcal B_m(u)=(a_m,b_m)\) with \(a_m=u^m\), \(b_m=\sum_{i=0}^{m-1}u^i\). The concatenation law is
\[
(a,b)\star(c,d)=(ac,\;b+ad).
\]
Associativity is immediate:
\[
((a,b)\star(c,d))\star(e,f)=(ace,\;b+ad+acf)=(a,b)\star((c,d)\star(e,f)).
\]
For \(u\in S\),
\[
b_{m+n}=\sum_{i=0}^{m-1}u^i+\sum_{i=m}^{m+n-1}u^i
=b_m+u^m b_n,
\]
so \(\mathcal B_m(u)\star\mathcal B_n(u)=\mathcal B_{m+n}(u)\). This is multiplication of the upper-triangular matrices \(\begin{pmatrix}a&b\\0&1\end{pmatrix}\) generated by \(\begin{pmatrix}u&1\\0&1\end{pmatrix}\); no inverse or \((u-1)^{-1}\) is involved.

**Left-to-right binary powering.** For \(m\ge1\), write the leading bit of \(m\) as initial \(\mathcal B_1(u)=(u,1)\), then for each subsequent bit: square the current block
\[
(a,b)\leftarrow(a^2,\;b+ab)
\]
(2 multiplications \(a\cdot a,a\cdot b\), 1 addition), and if the bit is 1 append one unit block on the right:
\[
(a,b)\leftarrow(au,\;b+a)
\]
(1 multiplication \(a\cdot u\), 1 addition). This maintains the invariant that the accumulator is \(\mathcal B_k(u)\) for the prefix \(k\). There are \(\lfloor\log_2 m\rfloor\) squarings and \(\operatorname{popcount}(m)-1\) appends, giving the count formula in Section 0. Squaring uses 2 multiplications; left-to-right appends use only 1 because one factor is the known \((u,1)\). The same formula applies to \(S=R[t]/(t^{K+1})\), where "ring multiplication" means truncated series multiplication, and to \(S=\mathbb F_\ell[t]/(t^{K+1})\).

**Special and boundary cases.** For \(m=0\), return \((1,0)\): \(G_0=0\). For \(m=1\), return \((u,1)\). At \(u=1\), every term of step is \(1\): the recursion gives \((1,k)\) after length \(k\), so \(\mathcal B_m(1)=(1,m\cdot1)\). At \(u=0\), \(G_m(0)=1\) for \(m\ge1\) while \(0^m=0\): the recursion gives \((0,1)\) after the first squaring/appending and remains there. Nonunits and zero divisors cause no problem because the algorithm uses only multiplication and addition. A negative exponent makes sense only when \(u\) is a unit; in the series ring this means \(u(0)\in R^\times\), and \(u^{-1}\) is the truncated series inverse, not evaluation-wise inversion.

**Shifted exponents and slabs.** For a start exponent \(d\in\mathbb Z_{\ge0}\) (or \(d\in\mathbb Z\) when \(u\) is a unit),
\[
\sum_{i=d}^{d+m-1}u^i=u^d G_m(u)=u^d\,[\mathcal B_m(u)]_2.
\]
For a start index \(J_0\le J\) with length \(m=J-J_0+1\) and radius exponent \(a(j-J)\),
\[
\sum_{j=J_0}^{J}U^{a(j-J)}z^j
=U^{a(J_0-J)}z^{J_0}\,G_{m}\!\left(U^a z\right),
\]
which is again one pair powering of length \(m\) plus a prefactor.

### 1.2 Radial weight table and geometric frequency sums

Let the radial table be
\[
T_j(t)=\sum_{b=1}^{B}U_b(t)^{a_b(j-J)}\cdot w_j
\quad\text{(one common mixed base)},\qquad
T_j^{(s)}(t)=w_j\prod_b U_b(t)^{a_b(j-J)+s_b},
\]
where \(w_j\in R\) (or integers reduced mod \(M_0\)) are scalar radial weights, \(a_b\in\mathbb Z\), and \(s_b\) is an optional common positivity shift (folded into the table or undone after summing). Define the combined ratio series and prefactor
\[
U_{\rm rad}(t)=\prod_{b=1}^{B}U_b(t)^{a_b},\qquad
P_{\rm pre}^{(s)}(t)=w_0\prod_{b=1}^{B}U_b(t)^{s_b-a_bJ}.
\]
Assume the scalar weights are geometric in the coefficient ring: \(w_j=w_0r^j\) for all \(0\le j\le J\), with \(r\in R\) (for integer weights \(r\in\mathbb Z\) reduced mod \(M_0\), or in an auxiliary field after confirming the reduced sequence). Then
\[
T_j^{(s)}(t)=P_{\rm pre}^{(s)}(t)\,(rU_{\rm rad}(t))^j .
\]
With frequency phase \(z\) (a scalar in the ring, an auxiliary-field element, or a ring element in a stress test), define
\[
S_{s,z}(t):=\sum_{j=0}^{J}T_j^{(s)}(t)z^j
=P_{\rm pre}^{(s)}(t)\cdot G_{J+1}(v),\qquad v=r\,z\,U_{\rm rad}(t).
\]
**Per-frequency algorithm.**
1. Setup once per base/group: form \(U_{\rm rad}=\prod_b U_b^{a_b}\) (for \(a_b\) signed use series inverses because \(U_b(0)\in R^\times\); for a single table this is one precomputation), \(P_{\rm pre}^{(s)}=w_0\prod_b U_b^{s_b-a_bJ}\), and keep \(U_{\rm rad}\). Setup costs \(O(B+\log(|a_b|)+\log J)\) series multiplications plus series inversions if negative exponents are folded into the prefactor; it is shared across frequencies.
2. For each frequency \(z\): form \(v=r z U_{\rm rad}(t)\) (one scalar-series scaling if \(r,z\) are scalars; one full series multiplication if \(z\) is an \(R\)-element), run `geom_pair` on \((v,J+1)\) to obtain \(G_{J+1}(v)\) (and \(v^{J+1}\) if wanted), and multiply by the prefactor \(P_{\rm pre}^{(s)}\) (one series multiplication). Total per frequency: \(O(\log J)\) series multiplications and additions, \(O(K)\) live coefficient slots, zero table entries.
3. If the unshifted table is wanted after a positivity shift, multiply the resulting series by \(U_{\rm sh}^{-1}\) (or fold it into \(P_{\rm pre}\)), exactly as in C11-01 Section 1.2. All bases use the same lifts and common shifts so the inflation/deflation cancels termwise.

**Shifted start slabs.** For frequencies only over radii \(J_0\le j\le J\),
\[
\sum_{j=J_0}^{J}T_j^{(s)}(t)z^j
=w_0\Bigl(\prod_b U_b^{s_b-a_bJ}\Bigr)U_{\rm rad}^{J_0-J}z^{J_0}\,
G_{m}\!\left(r z U_{\rm rad}\right),\quad m=J-J_0+1.
\]
**Multi-base.** For several bases with exponents \(a_b\), the combined ratio is \(\prod_b(r_bzU_b^{a_b})\) if each base has its own weight ratio \(r_b\), or \(r z\prod_b U_b^{a_b}\) for a single scalar weight ratio. Prefactor is \(\prod_b U_b^{s_b-a_bJ}\). This is exact because the \(U_b\) are units in \(R[t]/(t^{K+1})\) and share the same lift.

**Non-geometric weights.** If the scalar weights are not geometric in the intended coefficient ring, no single ratio \(r\) and pair powering reproduce \(\sum_jw_jU^{j-J}z^j\); one must scan the \(J+1\) entries or compute a compressed sum of another form. Geometricity must be checked on the *intended* weights (before reduction mod \(M_0\) or in a domain where zero-divisor ratios are unambiguous), because in a zero-divisor ring \(w_jw_{k}=w_{j+1}w_{k-1}\) does not determine a unique ratio. The toy tests both integer geometric detection and direct nongeometric rejection.

**Direct materialization for comparison.** The direct alternative builds every \(T_j\):
- naive per-entry signed powers: \(\Theta(J\log J)\) series multiplications plus \(J+1\) series inversions for negative exponents;
- successive recurrence from \(T_0\) with step \(U_{\rm rad}\): \(J\) series multiplications after setup, still storing \((J+1)(K+1)\) ring coefficients (i.e. \((J+1)(K+1)m\) coordinates in \(\mathbb Z/M_0\mathbb Z\)).
A per-frequency scan of a materialized table costs \(\Theta(J)\) additions and (depending on phase type) \(\Theta(J)\) scalar-series or series multiplications, which is precisely the radius scan C11-01's stopping rule forbids. Pair powering holds only \(O(K)\) live coefficients and never materializes the table.

### 1.3 Auxiliary-prime evaluation before lifted-ring series arithmetic (PROOF setup)

Follow arithmetic.tex's integer reconstruction at one scalar node. Write each \(R\)-element in the power basis over \(\mathbb Z/M_0\mathbb Z\) with coordinate representatives in \([0,M_0)\), and lift each \(t\)-coefficient of each base series to a polynomial in \(\mathbb Z[X]\) of degree \(<m\). Form the radial-frequency expression as ordinary integer polynomials in \(X\) for each \(t\)-coefficient \(c=0,\ldots,K\):
\[
Z_c(X)=\bigl[t^c\bigr]\left( w_0 \prod_b(\text{base polynomial})^{s_b-a_bJ}\cdot G_{J+1}(v(X,t))\right),
\]
where no reduction modulo \(M_0\) or \(\widetilde f\) is performed during the product, and negative powers are either avoided by a nonnegative shift or expanded using an explicit unit-series inverse of a constant-term-1 series. Reducing \(Z_c\) modulo \((M_0,\widetilde f)\) gives the target ring coefficient of the radial-frequency sum.

At an odd prime \(\ell\) and \(x_s\in\mathbb F_\ell\) avoiding roots of the base representative polynomials, the evaluation \(X\mapsto x_s\) is a ring homomorphism on the integer polynomial expressions. Therefore:
1. evaluating each base series coefficient at \(x_s\) gives a truncated series in \(\mathbb F_\ell[t]/(t^{K+1})\);
2. running the **same pair concatenation algorithm** in \(\mathbb F_\ell[t]/(t^{K+1})\) gives the exact value \(Z_c(x_s)\bmod\ell\) for all \(c\), with no lifted-ring series arithmetic;
3. each \(Z_c(X)\) has degree at most \(D_Z\) and coefficient norm bounded by \(U_Z\), so \(D_Z+1\) points \(x_s\) interpolate \(Z_c\bmod\ell\) for each \(c\) at that prime;
4. CRT across primes with product \(>2U_Z\) reconstructs all integer coefficients of \(Z_c(X)\); reducing mod \((M_0,\widetilde f)\) recovers the exact \(R[t]/(t^{K+1})\) series, after which the standard late division by \(p^e\) and reduction mod \(p\) apply as in lifting.tex and C11-01.

**Charged costs.** Per prime: \(D_Z+1\) base evaluations plus one extra check point, root-avoidance tests, and \(K+1\) interpolations of degree \(D_Z\) (naively \(O((D_Z+1)^2)\) field operations per coefficient, or a charged faster interpolator). Per point: one pair powering of length \(J+1\) in \(\mathbb F_\ell[t]/(t^{K+1})\) (at most \(2\lfloor\log_2(J+1)\rfloor+\operatorname{popcount}(J+1)\) series multiplications, each at most \((K+1)(K+2)/2\) field multiplications for naive convolution) plus direct base evaluations. Across primes: \((K+1)(D_Z+1)\) CRT coefficient slots and their CRT updates; modulus at least \(2U_Z\). The prime threshold is \(\ell>D_Z+\sum_j\deg V_j+2\) over the base polynomials \(V_j\) (plus the skip bound for primes killing an entire \(V_j\)); at each prime, at least \(D_Z+1\) nonroot points exist. In this standalone frequency-coefficient test no primitive-root/log tables are needed because bases are directly evaluated truncated series; in the full Section-8 node sum the existing log tables for scalar base values remain, and this geometric factor must be inserted/charged as the ring-valued table factor (or evaluated per point as tested here).

**Degree caveat.** With a scalar Fourier phase (the arithmetic.tex table frequency has scalar damping/root-of-unity factors, not a new \(R\)-base), \(D_Z\) is independent of \(J\): it is governed by the number of base-polynomial factors in the series coefficients (for \(K=2\), at most two nonconstant base factors, plus the C11-01 ring-table `+1` factor). If a ring element \(z=X\) multiplies the frequency sum, \(D_Z\) grows with \(J\); this is a useful stress test and is charged, but it is not the scalar-phase Section-8 case. Cleared table weights are reduced mod \(M_0\) *before* mod \(\ell\) (`a_{i,j}=((D_ic_{i,j})\bmod M_0)\bmod\ell`), so a weight sequence geometric in integers/mod \(M_0\) must have its pair ratio evaluated consistently with that reduction; the CRT toy uses constant cleared weights to avoid silently replacing canonical weights by unreduced powers.

---

## 2. Exact finite verification (`c12_radial_powering_toy.py`, TOY)

All arithmetic is exact; no floating point is used. The script reuses `codex9_interpolation_check.py`'s `Ring`, `TruncSeriesRing`-style helpers and self-contained polynomial/pair routines; it never modifies existing files.

### 2.1 Fixtures

- **Rings:** literal \(\mathbb Z/27\mathbb Z=\mathrm{Ring}(3,2,1,[0])\) and C11-01's \(\mathrm{GR}(27,5)=(\mathbb Z/27\mathbb Z)[X]/(X^5+2X^4+1)\) (`f~_lo=[1,0,0,0,2]`, \(p=3,e=2,m=5,M_0=27\), residue field size \(242\)).
- **Truncated scale:** \(K=2\) so \(R[t]/(t^3)\) has \(K+1=3\) coefficients.
- **C11-01 base series:** \(U_0(t)=1+t+3Xt^2\), \(V(t)=1+t\), \(W(t)=1+t+3Xt^2\), plus the dense fixture \(U_{\rm dense}(t)=1+(1+X+X^3)t+(2+X^2+3X^4)t^2\) for degree growth.
- **Special bases for boundary controls:** \(U_1=1\), \(U_{\rm bad}=3+t\) (constant term 3, a nonunit in GR(27,5)), \(U_{\rm nil}=3X\) (nilpotent nonunit), \(U_{\rm zero}=0\).
- **Weights:** constant \(w_0\in\{1,9,18\}\) (cleared \(D_w=9,18\), \(D'=1,2\)), geometric \(r\in\{0,1,2,3\}\) (3 is a nonunit in GR(27,5)), nongeometric \(w_j=j+1\) (C11-01 F4 style), two-base \(V,W\) with \(a=(1,2)\).

### 2.2 Pair identities (Section 1 of the saved output)

- **Scalar zero-divisor rings:** 100 \((u,m)\) pair equalities across \(\mathbb Z/27\) and GR(27,5), with \(u\in\{0,1,2,3,3X,X\}\), \(m\in\{0,1,2,3,4,7,8,13,31,32\}\); all equal naive sequential reference pairs and the exact operation-count formula. 70 block-concatenation checks \(\mathcal B_{m_1}\star\mathcal B_{m_2}=\mathcal B_{m_1+m_2}\); 105 shifted-exponent checks \(u^dG_m(u)=\sum_{i=d}^{d+m-1}u^i\) for \(d\in\{0,1,5\}\) and also \(d=-3\) at units. At \(u=1\) the pair is \((1,m\cdot1)\); at \(u=0\), \((1,0)\) for \(m=0\) and \((0,1)\) for \(m\ge1\).
- **Exact mult/add counts:** \(m=7:(6,4)\); \(m=8\) (\(J=7\)): \((6,3)\); \(m=13:(8,5)\); \(m=31:(12,8)\); \(m=32\) (\(J=31\)): \((10,5)\) (multiplications, additions; ring-level pair operations).
- **Truncated series ring `GR(27,5)[t]/t^3`:** 35 \((U,m)\) pair equalities and 15 concatenation checks across \(U_0,U_1,U_{\rm bad},U_{\rm nil},U_{\rm zero}\). Pair series ops are independent of \(R\): \(J=7\) uses 6 series multiplications + 3 adds; \(J=31\) uses 10 + 5. Nonunit/zero series with negative power raise `ZeroDivisionError` in the series inverse (3 rejected controls); positive shifted exponents work exactly.

### 2.3 Radial direct-table vs pair powering in `GR(27,5)[t]/t^3` (Section 2)

All main equality checks (constant/cleared weights \(w_0\in\{1,9,18\}\), \(J\in\{7,31\}\), phases \(z\in\{1,2,X\}\)) match direct table scan vs pair powering in all 3 coefficients; late division by \(9\) recovers mod-3 results for \(D_w=9\) (\(D'=1\)) and \(D_w=18\) (\(D'=2\)).

**Measured op ledger, phase \(z=2\), \(w_0=1\):**

| quantity | \(J=7\) (\(m=8\)) | \(J=31\) (\(m=32\)) |
|---|---:|---:|
| setup shared once: series mults / inv / ring mul / ring add | 4 / 1 / 33 / 29 | 8 / 1 / 57 / 53 |
| table construction recurrence series mults (ring mul / ring add) | 7 (42 / 42) | 31 (183 / 183) |
| naive per-entry table construction series mults / series inv | 15 / 7 | 147 / 31 |
| direct table slots (R-elements / mod-27 coords) | 24 / 120 | 96 / 480 |
| direct scan per frequency: series mults / series smuls / adds | 0 / 7 / 7 | 0 / 31 / 31 |
| pair geometric: series mults / adds (squares, appends) | 6 / 3 (3, 0) | 10 / 5 (5, 0) |
| pair total per frequency: series mults / smuls / adds | 7 / 1 / 3 | 11 / 1 / 5 |
| pair total per frequency: ring mul / ring add / ring smul | 39 / 48 / 3 | 63 / 78 / 3 |
| pair live working slots (R-elems / coords) + shared pref/step | 9 / 45 + 6 slots | 9 / 45 + 6 slots |
| tracemalloc peak delta: direct table build vs pair call | — | 33,860 B vs 13,364 B |

For phase \(z=X\) (ring element), direct scan uses \(J\) full series multiplications per frequency (plus \(J\) additions), while pair powering uses the same \(O(\log J)\) count as above plus one extra series multiplication to form \(v=zU\); exact direct-vs-pair equality was checked for both phases. For scalar \(z=2\), direct scan is \(J\) scalar-series multiplications (not full series multiplications) but still visits all \(J+1\) table entries per frequency and requires the \((J+1)(K+1)\) table; pair powering visits no table entries and returns the sum directly.

**Additional ring-level checks:**
- Shifted exponents (\(s=J\) and \(s=5\)) and shifted start-index slabs \(J_0=3\) (J=7), \(J_0=5\) (J=31), for scalar and ring phases: direct vs pair equal.
- Geometric weights \(r=2\), \(r=3\) (nonunit), \(r=0\), and zero phase \(z=0\): direct vs pair equal for \(J=7,31\).
- \(u=1\) series and \(a=0\) fixture: direct vs pair equal for \(J=7,31\) and both phases.
- Nonunit/zero bases \(U_{\rm bad}=3+t\), \(U_{\rm nil}=3X\), \(U_{\rm zero}=0\) with shifted nonnegative exponents \(j\ge0\): direct vs pair equal for \(J=7,31\); unshifted negative powers raise (rejected).
- Two-base C11-01 F4-style fixture \(V=1+t\), \(W=1+t+3Xt^2\), \(a=(1,2)\): combined ratio \(V^{a_1}W^{a_2}\) direct table equals pair for \(J=7,31\); omitting the \(W\) factor mismatches and is rejected.
- **Mismatch controls (J=7, r=2, z=2, unscaled):** missing prefactor \(2/3\) wrong low coefficients; missing/wrong ratio \(r=1\) \(3/3\); wrong ratio \(r=5\) \(3/3\); wrong prefactor sign \(2/3\); wrong length \(J\) instead of \(J+1\) \(1/3\); omitted phase \(3/3\). All rejected.
- **Nongeometric rejection:** integer weights \(w_j=j+1\) (J=7) fail the geometric test (\(w_0w_2=3\ne w_1^2=4\)); forcing the inferred ratio \(r=2\) from \((w_0,w_1)\) mismatches the direct table \(3/3\) and is rejected. Constant and \(2^j\) sequences pass detection.

### 2.4 Auxiliary-prime evaluation, CRT, and late division (Section 3)

All five exact CRT tests evaluate base polynomials at \(x_s\) per prime, run pair powering in \(\mathbb F_\ell[t]/t^3\), interpolate each of the 3 \(t\)-coefficients in \(X\), verify an extra check point, CRT-reconstruct the exact integer polynomial \(Z_c(X)\), reduce mod \((M_0,\widetilde f)\), check late division by \(9\) mod \(3\), and check unshifted undo \(U^{-J}\) against direct pair computation. All five pass **exact reconstruction**, **ring reduction**, **late division**, and **unshifted undo** (0 mismatch). Tests use shifted nonnegative exponents \(j\) and clear with \(w_0=9\), so no lifted-ring series inversion is needed before reconstruction; undo by \(U^{-J}\) is done in \(R\) afterward.

| test | \(J\), phase | \(D_Z\) (actual deg) | \(U_Z\) bits; actual max/l1 | primes \(>\theta\) | CRT modulus bits | coarse-bound primes/bits | points total | field pair mults / series mults | interp \(D^2\) ops; CRT coeffs |
|---|---|---|---:|---|---:|---:|---:|---:|---:|
| `scalar_z2_U0_J7` | 7, \(z=2\) | 2 (1) | 21; 41,526 / 78,354 | 6: `[7,11,13,17,19,23]` (\(>5\)) | 23 | 8 / 33 | 24 | 771 / 144 | 162; 9 |
| `scalar_z2_U0_J31` | 31, \(z=2\) | 2 (1) | 49; 16,853,451,669,468 / 20,332,375,179,282 | 12: `[7,11,13,17,19,23,29,31,37,41,43,47]` (\(>5\)) | 55 | 13 / 60 | 48 | 2,667 / 480 | 324; 9 |
| `ring_phaseX_U0_J7` | 7, \(z=X\) | 9 (8) | 16; 351 / 1,260 | 4: `[17,19,23,29]` (\(>13\)) | 18 | 14 / 74 | 44 | 1,427 / 264 | 1,200; 30 |
| `ring_phaseX_U0_J31` | 31, \(z=X\) | 33 (32) | 22; 4,995 / 58,032 | 5: `[41,43,47,53,59]` (\(>37\)) | 28 | 36 / 245 | 175 | 9,848 / 1,750 | 17,340; 102 |
| `scalar_z2_Udense_J31` | 31, \(z=2\) | 6 (6) | 51; 37,185,826,848,750 / 158,638,912,044,840 | 11: `[17,19,23,29,31,37,41,43,47,53,59]` (\(>15\)) | 56 | 12 / 62 | 88 | 4,934 / 880 | 1,617; 21 |

Notes:
- **Tight vs paper-coarse bounds.** \(U_Z\) values in the table use a certified term-wise \(\ell_1\) bound from base-polynomial norms and formula degree (e.g. \(9(J+1)^3L^2\) for phase \(X\), \(9\cdot2^{J+1}(J+1)^2L^2\) for scalar phase 2); the "coarse-bound" columns show the number of primes/bits required if one instead uses the uniform arithmetic.tex-style bound \((J+1)M_0(mM_0)^W\) (with scalar factor \(2^J\) where relevant). Both are charged; actual CRT runs use the certified tight bound. Actual reference coefficients are always far below \(U_Z\).
- **Root avoidance.** Points are scanned from 0 and any root of any base representative polynomial is skipped; e.g. U0 has factor \(3X\) (and phase \(X\) in the ring-phase tests), so root 0 is skipped once per prime (`root-skips [1,...]`), while the dense fixture skips 0, 1, or 2 roots per prime. No auxiliary prime killed an entire base polynomial.
- **Residue equality.** At every interpolation point and extra check point, the pair residue in \(\mathbb F_\ell[t]/t^3\) equals the direct field scan residue: **1137** coefficient equalities plus **114** extra-check-point equalities, all passing.
- **Degree/coefficient growth.** With \(K=2\) (3 \(t\)-coefficients), the scalar-phase U0 tests have actual \(X\)-degree 1 independent of \(J\); the dense scalar-phase test has degree 6 > \(m-1=4\) (exercising reduction mod \(\widetilde f\)) yet stays independent of \(J=31\); the ring-phase \(z=X\) stress test has degree 8 (J=7) and 32 (J=31) with \(D_Z=J+2\). The saved run times for the five CRT tests are 0.010, 0.036, 0.015, 0.179, and 0.068 s.

---

## 3. Cost accounting and stopping rules

### 3.1 Per-frequency and setup charges

- **Pair powering in the truncated ring:** per frequency \(z\), the geometric sum costs \(2\lfloor\log_2(J+1)\rfloor+\operatorname{popcount}(J+1)\) series multiplications for the pair, plus 1 series multiplication for the final prefactor product, plus one scalar-series scaling (or one series multiplication if \(z\) is an \(R\)-element) to form \(v\). Additions are \(\lfloor\log_2(J+1)\rfloor+\operatorname{popcount}(J+1)-1\) from the pair plus additions from the final product. Ring-level costs are the series cost times truncated-convolution cost (measured ring multiplications: 39 at J=7 and 63 at J=31 for the scalar \(z=2,w_0=1\) fixture; ring additions 48 and 78; ring scalar multiplications 3).
- **Shared prefactor setup:** computing \(U^{-J}\) (or \(U^{s-aJ}\)) needs one truncated series inversion (ring multiplications/additions, no series multiplications in our count) plus \(O(\log J)\) series multiplications: measured 4 series multiplications + 1 series inverse for J=7, and 8 + 1 for J=31. It is paid **once per group/base**, not per frequency; for an auxiliary-prime evaluation point it is paid once per base per point if using unshifted exponents, or once per reconstructed result if using a nonnegative shifted form and undoing afterward (as done in the CRT toy).
- **Table/direct alternative:** recurrence build costs \(J\) series multiplications plus setup and stores \((J+1)(K+1)\) \(R\)-elements; naive per-entry powers cost 147 series multiplications and 31 inversions at J=31 vs 31 multiplications for recurrence. Per-frequency direct scan over a materialized table visits \(J+1\) entries and performs \(\Theta(J)\) multiplications/additions; at ring phase \(z=X\) it performs \(J\) full series multiplications per frequency. Thus the direct materialized-table interface restores both \(O(JK)\) storage and the \(O(J)\) radius scan; pair powering avoids both for geometric weights.
- **Live coefficients/memory:** at J=31,K=2,m=5, direct table storage is \(96\) \(R\)-elements \(=480\) mod-27 coordinates (about 2,282 bits using log2 M0=4.755; ratio to pair live \(10.7\times\) in slots); pair working set is 3 series \(=9\) \(R\)-elements \(=45\) coordinates (about 214 bits), plus shared prefactor/step 2 series (6 \(R\)-elements) independent of \(J\). Tracemalloc peak delta in the saved run: direct table build 33,860 bytes vs pair call 13,364 bytes; overall peak 222,899 bytes (0.213 MiB).
- **256-bit illustrative ledger (C11-01 parameters):** \(n_{\rm paper}=259,a=17,A_{\rm rad}=256,B=65537\), \(J_*=18\,253\,611\,008\), \(J_*+1=18\,253\,611\,009\) (\(\log_2=34.087463\), floorlog 34, popcount 3). The pair uses \(2\cdot34+(3-1)=70\) pair series multiplications plus 1 final prefactor multiplication \(=71\) series multiplications per frequency, plus a shared prefactor setup of \(O(\log J)\) series multiplications and one series inversion per base/group. Materializing the table would require \((J_*+1)(K+1)=54\,760\,833\,027\) \(R\)-elements (at toy \(m=5\): 273,804,165,135 coordinates); pair live state is 9 \(R\)-elements (45 toy-ring coordinates), independent of \(J\), a slot ratio of about \(6.085\times10^9\). (The toy bit-scale 1.302e12 bits uses the toy ring's \(m=5,M_0=27\); the exact 256-bit \(M_0\) is larger and only strengthens the storage charge.) The \(O(\log J)\approx 34\)-step factor per frequency and all CRT/lifting charges remain hidden \(D_*\)-level costs; no leading constant improves.

### 3.2 Auxiliary-prime/reduction/CRT/lifting charges

The CRT runs charge: prime threshold \(\theta=D_Z+\sum\deg V_j+2\); root avoidance scanning (small in toys, bounded by the degree sum); \(D_Z+1\) interpolation points + 1 check point per prime; pair series multiplications in \(\mathbb F_\ell[t]/t^3\) per point; direct-scan verification; \(K+1\) interpolations per prime; \(K+1\) coefficient polynomials of degree \(D_Z\) per prime; CRT updates until the modulus exceeds \(2U_Z\). In the toy:
- scalar-phase U0: \(D_Z=2\) independent of \(J\); 6 primes / 23-bit modulus at J=7 and 12 primes / 55-bit at J=31 (coarse bound would need 8 and 13 primes); total 24 and 48 points; 144 and 480 field-series multiplications; 162 and 324 interpolation \(D^2\) ops.
- ring-phase \(z=X\) stress: \(D_Z=J+2\) (9 and 33); 4 primes / 18-bit at J=7 and 5 primes / 28-bit at J=31 under the tight bound, but 14 / 74-bit and 36 / 245-bit under the coarse bound; 44 and 175 points; 264 and 1,750 field-series multiplications; 1,200 and 17,340 interpolation \(D^2\) ops; CRT coefficients 30 and 102. This demonstrates both that the method reconstructs and that non-scalar phases must pay growing interpolation/CRT work.
- dense scalar-phase fixture J=31: \(D_Z=6\) (independent of \(J\) and \(>m-1\), exercising reduction mod \(\widetilde f\)); 11 primes / 56-bit modulus, 88 points, 880 field-series multiplications, 1,617 interpolation \(D^2\) ops, 21 CRT coefficients; actual degree 6, max coefficient 37,185,826,848,750.
- Across the five tests total auxiliary residues checked: 1137 equalities; extra-check-point equalities 114; all exact reconstructions and late divisions pass. Late division recovered the shifted unscaled mod-3 target exactly; unshifted undo by \(U^{-J}\) matched the direct unshifted result exactly.

### 3.3 Stopping rule / verdict

Stop or fall back to a direct/table or C11-01 baseline if any of the following holds:
1. **Non-geometric weights:** the weight sequence is not geometric in the intended coefficient ring/domain (toy \(w_j=j+1\), or a weight table geometric only after mod-\(M_0\) wrap without matching the canonical reduced weights at primes). Pair compression does not apply; a per-frequency scan/materialization restores the radius scan and must be charged or rejected.
2. **Materialization restores the scan:** if all \(T_j\) are materialized to answer arbitrary phases/weights, the \(O(JK)\) table storage and \(O(J)\) per-frequency work reappear; reject that interface instead of claiming C11-01 savings.
3. **Illegal inversion or nonpositive exponents:** a base series with nonunit constant term cannot use negative radial exponents; use nonnegative shifted exponents (with the common undo) or reject. At auxiliary points, choose points avoiding roots of base polynomials as required; do not form illegal node inverses.
4. **Degree/CRT blow-up:** for non-scalar ring-valued frequency factors, \(D_Z\) and the interpolation/CRT point count grow with \(J\) (toy \(D_Z=J+2\)); charge them. For scalar Fourier phases \(D_Z\) stays \(J\)-independent in the toy (U0 \(D_Z=2\), dense \(D_Z=6\)). If the increased table/W bound \(W_{\rm red}+1\) does not beat the C9-1/C10-1 baseline as in C11-01, fall back (\(\lambda=0\)).
5. **Scalar interface and leading constant:** the ring-valued radial table remains an extra base-like factor in integer reconstruction (C11-01's extra degree/\(W\) +1 accounting); this note changes none of those bounds. No hidden primitive root/log-table preprocessing, auxiliary powers, or interval/Gaussian overhead is free; all are charged in the full pipeline.
6. **No dominating improvement:** benefits are hidden \(D_*\)-level savings for selected geometric weights; leading constant \(\sqrt{12}\) is unchanged. No \(O(n^{1/3})\) or practical ECDLP claim is made.

**Final verdict.** The pair block-concatenation algorithm is an exact, division-free way to compute \((u^m,\sum_{i<m}u^i)\) in any ring, including zero-divisor rings and at nonunit/zero/\(u=1\) inputs (100 scalar equalities, 70 concatenation checks, 105 shifted-exponent checks, 35 series equalities, 15 series concatenation checks). For geometric radial weights it closes the C11-01 compressed frequency-sum interface: direct-vs-pair matches in all ring fixtures and negative controls reject missing/wrong ratios, wrong shifts/lengths, missing factors, and nongeometric tables. The geometric factor can be evaluated independently at auxiliary primes in \(\mathbb F_\ell[t]/(t^{K+1})\) before lifted-ring series arithmetic, and CRT plus late division reconstructs the exact ring result in all five tests. The optimization is valid and useful only for selected geometric weights and remains a hidden-factor optimization; do not claim a leading-constant or ECDLP improvement.

---

## 4. Caveats and limits

- **Toy scope:** exact tests use \(J\in\{7,31\}\), \(K=2\), small rings \(\mathbb Z/27\), GR(27,5), and small auxiliary primes; no Zhang theta/Gaussian/Section-8/9 evaluator, no Tate units, no elliptic curve, no interval arithmetic, no full shell system, no target descent. Assertions are finite checks, not a formal proof.
- **Frequency-coefficient surrogate:** the CRT tests reconstruct the shifted radial-frequency polynomial in \(R[t]/t^3\), not a full Section-8 node sum over \(z\) with scalar base log tables and Gaussian/damping windows. In the full node sum the existing log-table evaluation of scalar bases is unchanged; the new geometric table factor must be inserted as a ring-valued factor (or evaluated per point as here) and all points/CRT/Gaussian overhead charged. No primitive-root/log tables are instantiated in this toy's frequency coefficient because bases are evaluated directly as truncated series.
- **Scalar vs ring phase:** the real arithmetic.tex table Fourier phase is a scalar damping/root-of-unity factor; the scalar-phase CRT tests model this (keeping \(D_Z\) independent of \(J\)) and the dense-density test models reduction mod \(\widetilde f\). The \(z=X\) tests are a stress test for a non-scalar ring phase and deliberately make \(D_Z\) grow with \(J\); they are not claimed to represent the scalar Fourier phase of Section 8.
- **Cleared weight subtlety:** in arithmetic.tex table weights are reduced mod \(M_0\) then mod \(\ell\); a geometric progression over integers or over \(R\) after mod-\(M_0\) wrap may not be geometric under the canonical representatives at primes. The CRT tests use constant cleared weights (\(w_j=9\)) where this ambiguity vanishes; the ring-level geometric tests \(r=2,3,0\) confirm the exact ring identity only. Any nonconstant cleared table must check the prime-side sequence explicitly or include its scan cost.
- **Lifts:** all ring tests use one common lift of each base; the toy does not include redundant shell copies or signed-difference side lifts beyond the direct table identity. The C11-01 common-lift and late-division caveats remain in force.
- **Memory timing:** saved timings and tracemalloc peaks vary slightly between runs; exact algebra, assertions, and deterministic prime/point selections are reproducible. The 256-bit ledger is illustrative hidden-factor arithmetic only.

---

## 5. Reproducibility

From `workspace`:

```text
python -u c12_radial_powering_toy.py > c12_radial_powering_output.txt
```

Standard library only, deterministic (no randomness), saved run **0.750 s**, **1105 assertions passed, 0 failed**, peak tracemalloc **222,899 bytes (0.213 MiB)**. The saved output contains every fixture, operation count, control, prime list, CRT modulus, late-division check, memory measurement, and the final summary.

### File list
- `C12_RADIAL_POWERING_OPTION.md`
- `c12_radial_powering_toy.py`
- `c12_radial_powering_output.txt`
