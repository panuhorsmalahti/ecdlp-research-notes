# Degree-6 extension-field index calculus toy

**Files:** `ext6_index_calculus_toy.py` (executable, self-contained apart from
`ext6_index_calculus_output.txt` capture and this note). **Status:** toy
implementation and measurements only; no claim about prime-field ECDLP
(P-256, secp256k1, Curve25519) and no claim of a practical attack.

## 1. What family this is (and what it is not)

This is the **Gaudry–Diem index calculus for elliptic curves over a small-degree
extension field** \(E(\mathbb F_{q^d})\), \(d\) fixed, \(q\to\infty\)
(Gaudry, *J. Symbolic Computation* 44 (2009) 1690–1702; Diem,
*On the discrete logarithm problem in elliptic curves*, 2011; summary and
improvements in Joux–Vitse, *J. Cryptology* 2012/2013, and
Gorla–Massierer, *Index calculus in the trace zero variety*, 2014,
arXiv:1405.1059). It is **family-specific**: it needs the subfield
\(\mathbb F_q\subset \mathbb F_{q^d}\) and a factor base defined by
Frobenius-stable/subfield coordinate conditions. None of this exists over a
prime field \(\mathbb F_p\) (which has no proper subfield).

**Important factor-base caveat.** The implemented factor base is all affine
points \(P=(x,y)\in E(\mathbb F_{q^d})\) with \(x\in\mathbb F_q\) (constant
subfield), represented as \(B_x\) x-orbits \(\{\pm P_x\}\) (hence
\(|\mathcal F|=2B_x\approx q\)). We use a **generic curve**
\(E:y^2=x^3+Ax+B\) with \(A,B\in\mathbb F_{q^d}\) not in \(\mathbb F_q\) and
prime group order \(n=\#E(\mathbb F_{q^d})\). This matters: if \(E\) were
defined over \(\mathbb F_q\), then for \(x\in\mathbb F_q\) one has
\(y^2\in\mathbb F_q\), so \(y\in\mathbb F_{q^2}\) for even \(d\) (and
\(y\in\mathbb F_q\) for odd \(d\)); the x-in-\(\mathbb F_q\) set would lie in
the proper subgroup \(E(\mathbb F_{q^2})\) or \(E(\mathbb F_q)\) and could not
decompose random points of \(E(\mathbb F_{q^d})\). For \(E/\mathbb F_q\) the
literature route is the trace-zero variety \(T_d\) of dimension \(d-1\)
(Gorla–Massierer), which gives exponent \(q^{2-2/(d-1)}\), slightly better
than the direct dimension-\(d\) exponent \(q^{2-2/d}\).

## 2. Algorithm and exact cost model

**Established/heuristic literature.** For fixed \(d\), Gaudry–Diem gives
heuristic complexity \(\widetilde O(q^{2-2/d})\) field operations with the
double large-prime variation (plain version \(\widetilde O(q^2)\)). For
\(n\approx q^d\):
- plain: \(q^2=n^{2/d}\) (\(d=6\): \(n^{1/3}\));
- with double large primes: \(q^{2-2/d}=n^{(2-2/d)/d}\) (\(d=6\):
  \(q^{5/3}=n^{5/18}\approx n^{0.2778}\); \(d=4\): \(q^{3/2}=n^{3/8}\);
  \(d=3\): \(q^{4/3}=n^{4/9}\); \(d=2\): \(q=n^{1/2}\)).

The hidden constant depends over-exponentially on \(d\) because of the
polynomial-system solving step (Semaev summation polynomial degree
\(2^{m-1}\) per variable). These statements are **heuristic** (semi-regular
systems, random factor-base sums, etc.), not unconditional theorems; our
implementation does **not** implement the large-prime variation, so its plain
cost exponent is not the \(q^{2-2/d}\) exponent.

**Exact toy cost model.** Write relations
\(R=P_1+\cdots+P_m\), \(P_i\in\mathcal F\), \(x_i=x(P_i)\in\mathbb F_q\).
The relation condition is the Semaev equation
\(S_{m+1}(x_1,\dots,x_m,x_R)=0\) in \(\mathbb F_{q^d}\), which splits into
**\(d\) scalar \(\mathbb F_q\)-equations in \(m\) scalar unknowns**
\(x_1,\dots,x_m\in\mathbb F_q\) (plus the factor-base membership filter).
For \(m=d\), this is a square \(d\times d\) system with constant expected
yield; for \(m<d\), it is overdetermined by \(d-m\) equations and the yield
drops by about \(q^{-(d-m)}\).

Heuristic yield per random \(R\):
\[
p_m \approx \frac{|\mathcal F|^m}{m!\,n}
      \approx \frac{(2B_x)^m}{m!\,q^d}.
\]
Need \(B_x+1\) relations for the \(B_x\) canonical logs plus \(\alpha\). With
\(B_x\approx q/2\) and \(m=d\): \(p_d\approx 2^d/d!\), attempts
\(\approx B_x/p_d = O(q)\); with sparse/Wiedemann linear algebra on
\(B_x\approx q/2\) unknowns the cost is \(\widetilde O(q^2)\). Dense Gaussian
elimination used in the toy is \(O(B_x^3)\) and is only affordable because
\(B_x\le 10\) here; the toy reports matrix sizes and LA time.

**Arity \(m=2\) (actually implemented end-to-end).** Each component is a
bivariate quadratic with at most 9 monomials. The solver computes
\(\operatorname{Res}_y(f_0,f_1)\) (univariate in \(x\), degree \(\le 8\)),
finds its roots in \(\mathbb F_q\), and filters the surviving univariate
\(y\)-slice against all \(d\) components. It does not enumerate
\(\mathbb F_q^2\); at \(q=3\) it matched brute force on 20/20 random \(x_R\) for
each \(d=2,3,4,6\). Yield \(p_2\approx (2B_x)^2/(2q^d)\approx 1/(2q^{d-2})\),
so attempts scale as
\[
\text{attempts}\sim \frac{B_x}{p_2}\sim q^{d-1},
\]
not the balanced \(O(q)\); this is the price of the small solver. For \(d=6\),
\(m=2\) relation collection scales like \(q^5\) (plain total dominated by
\(q^5\) rather than \(q^2\)); it is fast at toy \(q\le 7\) only because
\(q^{d-1}\le 31536\) and the resultant solve is sub-millisecond.

**Frobenius-adapted coordinates.** In a normal basis of \(\mathbb F_{q^d}/\mathbb F_q\)
the \(q\)-Frobenius is a cyclic coordinate shift. The script finds a normal
element, builds the change of basis, and verifies the cyclic-shift identity on
20/20 random elements for \((\mathbb F_{3^6}/\mathbb F_3)\). However, in this
log-table polynomial-basis toy, \(x\mapsto x^q\) is already a single
table lookup (~0.16 µs), while convert–shift–convert costs ~13.5 µs; the normal
basis changes coordinate cost, not the decomposition system's degrees,
\(m\), \(d\), or monomial counts. A dedicated normal-basis multiplier (or
batched Frobenius) could reduce field-arithmetic constants, not the
elimination bottleneck.

## 3. Implementation summary (`ext6_index_calculus_toy.py`)

- Self-contained \(\mathbb F_{q^d}\) arithmetic for \(d\le 6\): Rabin
  irreducibility search, primitive element, log/exp tables (elements encoded
  as base-\(q\) digit vectors), addition/subtraction digit-wise.
- Generic prime-order curve search over \(\mathbb F_{q^d}\), exact point
  counting from the log-table quadratic character, factor base x-orbits in
  \(\mathbb F_q\) (x with nonzero square \(x^3+Ax+B\)).
- m=2 relation generation using random-walk targets \(R_{k+1}=R_k+c_1G+c_2Q\)
  (one point addition per attempt; known \(u,v\) for the row), exact resultant
  solver over \(\mathbb F_q\), signed point-sum verification, relation rows
  over \(\mathbb F_n\).
- Dense Gaussian elimination mod \(n\), recovery of \(\alpha\), independent
  check \([\alpha]G=Q\) and \(\alpha=\alpha_{\rm true}\), BSGS generic baseline.
- Normal-basis Frobenius-shift check; balanced-\(m=d\) chain-system monomial
  statistics and bounded SymPy Groebner probes.

## 4. Measured results (captured in `ext6_index_calculus_output.txt`)

All 20 scaling instances (`q` in {3,5,7,11,13}, `d` in {2..6}, prime-order
curves) solved and verified end-to-end. Selected rows (full table in output):

| q | d | Q=q^d | n | Bx | abs | attempts | relations | ms/attempt | LA ms | BSGS ms | sqrt(n) | total s | mem MB |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 6 | 729 | 757 | 2 | 168 | 4 | 0.28 | 0.16 | 2.1 | 27 | 0.45 | 0.1 |
| 5 | 6 | 15625 | 15647 | 3 | 7008 | 11 | 0.21 | 3.9 | 5.3 | 125 | 5.1 | 3.1 |
| 7 | 6 | 117649 | 117617 | 3 | 31536 | 6 | 0.25 | 10.6 | 23.0 | 342 | 29.5 | 23.4 |
| 13 | 3 | 2197 | 2281 | 7 | 961 | 63 | 0.29 | 40.4 | 0.4 | 47 | 0.64 | 0.4 |
| 11 | 4 | 14641 | 14479 | 6 | 1979 | 17 | 0.30 | 3.1 | 3.1 | 120 | 4.8 | 2.5 |

- **Solver validation:** m=2 resultant solver matched brute force over
  \(\mathbb F_q^2\) 20/20 at \(q=3\) for \(d=2,3,4,6\).
- **Representation sizes (m=2):** \(d\) component equations, each ≤9
  monomials (bivariate quadratic), resultant degree avg ~7.3–8.0/max 8;
  LA matrices from \(4\times3\) up to \(63\times8\). Solver time is
  ~0.1–0.5 ms/attempt nearly independent of \(q,d\), consistent with tiny
  fixed-degree resultants.
- **Scaling vs theory:** measured attempts grow steeply with \(q,d\) as
  predicted by the rare-decomposition \(m=2\) model \(q^{d-1}\), e.g. \(d=6\):
  168, 7008, 31536 for q=3,5,7 (finite-size scatter from \(B_x=2,3,3\) vs
  q/2). This is **not** the balanced \(O(q)\) relation-attempt scaling and
  is far from the plain \(q^2\) theory for \(d=6\) at larger \(q\).
- **Generic baseline:** BSGS on the same instances needs ~\(\sqrt n\) group
  additions and 0.03–23 ms; at toy sizes BSGS is much faster than the
  plain m=2 index calculus. No practical advantage is claimed or observed.
- **Memory:** dominated by log/exp/digit tables; 23.4 MB peak for
  \(Q=117649\) (\(q=7,d=6\)); table-backed arithmetic is \(O(Q)\) memory and
  is not a scalable field representation.

**Balanced arity \(m=d\) (representation only; solver bottleneck).** Chain
system \(S_3(s_{i-1},x_i,s_i)=0\) over \(\mathbb F_{q^d}\) with
\(s_i\in\mathbb F_{q^d}\), \(x_i\in\mathbb F_q\): \(d(d-1)\) scalar
unknowns and \(d(d-1)\) \(\mathbb F_q\)-equations, degree ≤4. Exact monomial
stats (q=3 interior equation): max terms/component 27, 85, 168, 336, 462 and
union monomials 45,116,250,477,833 for \(d=2..6\); direct \(S_{m+1}\) degree
per variable is \(2^{d-1}\). Macaulay column counts at degree 4 / degree 8 for
\(d=6\): \(C(33,4)=40920\) and \(C(37,8)=38{,}608{,}020\) (full degree-8
matrix ≈\(3.9\times10^7\) columns; not attempted). Subprocess SymPy grevlex
Groebner probes on the balanced chain at \(q=3\) timed out (>5 s killed) for
\(d=3\) and \(d=4\). Thus **balanced \(m=d\) solving was not completed**; the
completed end-to-end runs use m=2. This is a negative result about naive
generic Groebner solving, not about the family's theoretical heuristic.

## 5. Negative results / lessons

1. **No transfer to prime fields.** Everything relies on the subfield
   \(\mathbb F_q\) and Frobenius-stable factor base; \(\mathbb F_p\) has no
   proper subfield, so this gives no prime-field ECDLP speedup.
2. **Factor base caveat:** x-in-\(\mathbb F_q\) points on \(E/\mathbb F_q\)
   collapse into a proper subfield subgroup for even/odd \(d\); use generic
   coefficients over \(\mathbb F_{q^d}\) (as done) or the trace-zero variety
   \(T_d\) (dimension \(d-1\), exponent \(q^{2-2/(d-1)}\)).
3. **Low arity is not free.** Reducing arity to m=2 lowers polynomial degree
   and makes per-attempt solving trivial, but costs a factor \(q^{d-2}\) in
   relation attempts (\(q^{d-1}\) total). Balanced m=d has constant yield but
   the d-variable degree-\(2^{d-1}\) system is the bottleneck; balanced chain
   systems at d=3,4 already exceed a 5 s generic Groebner budget.
4. **Normal basis is not the bottleneck fix.** It gives an elegant Frobenius
   cyclic shift (verified), but does not reduce system degrees, number of
   unknowns/equations, or monomial counts; conversion overhead is not a win in
   this toy.
5. **Large-prime variation missing.** The theoretical \(q^{2-2/d}\) exponent
   needs the double large-prime variation and a polynomial-time-per-attempt
   balanced decomposition system; neither is achieved here.

## 6. Concrete next steps

1. **Specialized balanced chain solver over \(\mathbb F_q\):** implement a
   sparse F4/F5/Macaulay solver for \(S_3(s_{i-1},x_i,s_i)=0\) systems with
   symmetry reduction (summand permutations, sorted factor-base labels) and
   Frobenius-normal coordinates; target m=d or m=d-1 for d=3,4 first, measure
   degrees/monomials against the theoretical bounds.
2. **Low-degree elimination templates / specialized resultants:** the chain is
   a tower of quadratic covers (degree doubles 2→4→8→16→32); test
   subresultant/resultant tower, XL, and hybrid m=3/m=4 designs (overdetermined
   but smaller degree) for a better yield-vs-solver frontier than m=2.
3. **Implement double large-prime variation** to move plain \(q^2\) toward the
   heuristic \(q^{2-2/d}\), and compare memory/time against BSGS on larger toy
   \(q,d\).
4. **Replace log/exp tables** with polynomial or normal-basis arithmetic
   (and exploit Frobenius = shift) for scalable memory and batched relation
   generation; benchmark batched \(x_R\) solving.
5. **Trace-zero variant** \(T_d\) (dimension \(d-1\)) for curves genuinely
   defined over \(\mathbb F_q\), and comparison of its factor-base curve
   construction/relation count with the generic-coefficient direct model.

**Bottom line:** the toy validates the extension-field index-calculus
pipeline end-to-end for \(d=2..6\) (prime-order curves, subfield factor base,
polynomial-system relation solving, linear algebra, verified discrete logs),
and quantifies the two competing bottlenecks: low-arity m=2 is fast per system
but has \(q^{d-1}\) relation attempts; balanced \(m=d\) needs degree-\(2^{d-1}\)
systems whose representation/monomial growth and generic solver timeouts are
the real obstruction at \(d=6\). This is a family-specific extension-field
result and does not transfer to prime-field ECDLP.
