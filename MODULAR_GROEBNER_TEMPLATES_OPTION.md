# Modular / symbolic Groebner elimination templates for the m=5, d=6 Semaev system

**Files:** `MODULAR_GROEBNER_TEMPLATES_TOY.py`, `MODULAR_GROEBNER_TEMPLATES_OUTPUT.txt`,
and this note. **No existing file was modified.** Script wall time is about 34 s
(under the 60 s budget). This is a **family-specific** extension-field study:
\(E:y^2=x^3+Ax+B\) over \(\mathbb F_{q^6}\) with \(A,B\notin\mathbb F_q\),
factor-base points \(x\in\mathbb F_q\), \(m=5=d-1\). It makes **no claim about
prime-field ECDLP** or a practical \(O(n^{1/3})\) attack.

**Standard / literature ingredients:** Semaev summation polynomial \(S_6\),
Weil descent to \(\mathbb F_q\), reduced-arity \(m=d-1\) overdetermined system
(Joux-Vitse / Gorla-Massierer Remark 3.3), Macaulay/Sylvester/F4 elimination,
multiplication-matrix rank tests in the quotient ring
\(\mathbb F_q[x_1,\dots,x_5]/(x_i^q-x_i)\), Frobenius-conjugate component span,
MITM and BSGS. **Original to this toy only:** the explicit exact reachable-\(x_R\)
enumeration, the concrete symbolic-template size accounting, the exhaustive
q=3 reduced multiplication-template rank/certificate measurements at multiplier
degree \(d=2,3\), the q=5 spot controls, and the timing comparisons. No new
asymptotic algorithm or practical speedup is claimed.

---

## 1. Question

Most random targets \(x_R\in\mathbb F_{q^6}\) have no \(m=5\) decomposition; only
\(\Theta(q^5)\) of the \(q^6\) field values are reachable.  Fresh F4/Groebner per
target is expensive (q=3: ~15 s; q=5: timeout >23 s in the prior `M5_EXT6` toy).
Can one precompute, once per curve/family, a **symbolic elimination/Macaulay/
resultant template** whose entries are polynomials in the target \(x_R\) (and
curve coefficients), then specialize per target via evaluation, rank update, or
Schur complement to get cheaper inconsistency detection or solving than fresh
Groebner, truth tables, or MITM?

The answer from the exact analysis and prototype below is **no practical gain**
in this family.  The rank-template idea is mathematically exact in the reduced
ring, and at q=3 low-degree unit certificates exist, but (i) the target
dependence is nonlinear (degree 2 in the \(S_3\) chain, degree ≤16 in the
descended \(S_6\)), so there is no rank-1 or small-rank update; (ii) every exact
target-symbolic coefficient table costs \(\Theta(q^{11})\) values, and even with
free coefficient lookup the per-target rank linear algebra costs more than the
plain \(q^5\) truth-table scan; (iii) the low-degree certificate phenomenon at
q=3 does not survive to q=5 at multiplier degree ≤3, while the full reduced
template is a \(q^5\times 6q^5\) dense matrix (58.6M entries at q=5) and the
fixed-degree chain/direct templates have huge constants independent of \(q\).

---

## 2. Template families and size/degree accounting

There are three relevant algebraic formulations of the same m=5, d=6 system.

### 2.1 Direct / reduced descended \(S_6\) system

Six scalar \(\mathbb F_q\)-component equations \(F_k(x_1,\dots,x_5;x_R)=0\)
in 5 scalar variables.  As a polynomial in the field element \(x_R\), \(S_6\)
has degree \(\le 2^{m-1}=16\).  Substituting \(x_R=\sum_{j=0}^5 z_j\omega_j\)
in a basis of \(\mathbb F_{q^6}/\mathbb F_q\), each scalar coefficient is a
polynomial of total degree ≤16 in the six coordinates \(z\), hence has at most

\[
\binom{22}{6}=74{,}613
\]

monomials in \(z\) before using \(z_j^q=z_j\).  On the reduced basis of
\(A=\mathbb F_q[x_1,\dots,x_5]/(x_i^q-x_i)\) there are \(q^5\) monomials per
component and \(6q^5\) scalar coefficients total.  A coefficient-symbolic
template therefore needs at least

\[
6q^5\cdot \min\binom{22}{6},\,q^6
\]

\(\mathbb F_q\)-entries if stored either by degree-16 polynomials in \(z\) or as
a table over all \(q^6\) target values.  Measured sizes:

| q | reduced monomial slots \(6q^5\) | \(\min(\binom{22}{6},q^6)\) | symbolic coefficient entries | per-target truth values |
|---:|---:|---:|---:|---:|
| 3 | 1,458 | 729 | **1,062,882** | 1,458 (729× smaller) |
| 5 | 18,750 | 15,625 | **292,968,750** | 18,750 (15,625× smaller) |

Constructing the function-table version requires one \(q^5\)-tuple resultant
evaluation per \(x_R\), i.e. \(q^6\cdot q^5=q^{11}\) truth values
(\(6q^{11}\) scalar entries in total before sparsity) and \(\Theta(q^{11})\) field
operations.  Interpolating degree-16 polynomials instead does not help: at q=5
the space of degree-16 polynomials in 6 variables already has 74,613 > 15,625
dimension and the function space dimension is \(q^6=15,625\).

### 2.2 Auxiliary-variable \(S_3\) chain (23 vars, 24 quartic scalar eqs)

Variables \(x_1,\dots,x_5\) (5) and \(s_2,s_3,s_4\in\mathbb F_{q^6}\) (18).
Each link \(S_3(a,b,c)=0\) is one \(\mathbb F_{q^6}\) equation = 6 scalar
degree-≤4 equations.  Crucially, \(x_R\) appears **only in the last link**
\(S_3(s_4,x_5,x_R)=0\), and \(S_3\) has degree 2 in each argument.  Therefore:

- 18 of 24 scalar equations are **\(x_R\)-independent**;
- the 6 last-link scalar equations are quadratic in the 6 coordinates of
  \(x_R\): \(1+6+21=28\) coefficient slots per entry in \(z\);
- every entry of a symbolically assembled chain Macaulay matrix is a
  degree-≤2 polynomial in \(z\) (28 field values), regardless of the
  multiplier degree.

Macaulay dimensions are fixed (independent of \(q\)) because the chain is
quartic in 23 variables, but the constants are enormous:

| degree D | columns \(\binom{23+D-1}{D}\) | rows \(24\binom{D+18}{D-4}\) | last-link rows \(6\binom{D+18}{D-4}\) |
|---:|---:|---:|---:|
| 4 | 14,950 | 24 | 6 |
| 8 | 5,852,925 | 358,800 | 89,700 |
| 12 | 548,354,040 | 140,470,200 | 35,117,550 |

D=4 has only the 24 original generator rows (no multipliers); a unit
certificate/inconsistency proof requires multipliers and higher degree, and
D=8 already has 5.85M columns.  Each entry carries 28 \(x_R\)-coefficient slots,
so a dense symbolic D=8 template would need ~28·(row–column entries), far
beyond the toy.  The target-independent 18/24 equations can in principle be
pre-eliminated once per curve (a Schur-complement/row-basis split), but this
only removes a constant factor of at most 4 in row count, leaves a huge Schur
block of 89,700 changed rows at D=8 depending on \(x_R\), and requires
pre-solving the 3-link 23-variable variety (itself a large Macaulay/Groebner
problem).  It does not create a small target update.

### 2.3 Exact reduced multiplication / rank template \(M(x_R)\)

This is the cleanest exact template in the quotient ring
\(A=\mathbb F_q[x_1,\dots,x_5]/(x_i^q-x_i)\cong \mathbb F_q^{\,q^5}\).
For a target \(x_R\), let \(F_1,\dots,F_6\in A\) be the reduced scalar
components.  Form the linear map

\[
M(x_R): A^6\to A,\qquad (g_1,\dots,g_6)\mapsto \sum_k g_k F_k .
\]

Because \(A\) is a product of copies of \(\mathbb F_q\) indexed by points of
\(\mathbb F_q^5\), the image has full dimension \(q^5\) iff no point is a common
zero of all six \(F_k\); more precisely

\[
\operatorname{rank} M(x_R)=q^5-N_{\rm zero}(x_R),
\]

where \(N_{\rm zero}\) is the number of ordered \(x\)-tuple solutions (the same
quantity as the q=3 F4 quotient dimension 45 for a reachable target).  Thus:

- **unreachable** \(x_R\): \(\operatorname{rank}=q^5\) and the constant vector
  \(1\in A\) lies in the column space; any preimage is an exact unit certificate
  \(\sum g_k F_k=1\);
- **reachable** \(x_R\): rank \(<q^5\), \(1\notin\) image (evaluating at a solution
  gives \(0=1\)); **no** certificate can ever falsely certify a reachable target.

Column space with all multipliers has \(q^5\) rows (\(A\) monomial basis) and
\(6q^5\) columns.  Partial multiplier degree \(d\) (monomials of total degree
\(\le d\)) gives \(6\cdot|\{\beta:\deg\beta\le d\}|\) columns:

| q | rows | d=0 | d=1 | d=2 | d=3 | d=4 | d=5 | full |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 243 | 6 | 36 | 126 | 306 | 576 | 882 | 1,458 |
| 5 | 3,125 | 6 | 36 | 126 | 336 | 756 | — | 18,750 |

Dense entries: q=3 full 354,294 (d=2: 30,618); q=5 full **58,593,750**
(d=2: 393,750; d=3: 1,050,000).  A symbolic \(x_R\)-dependent version multiplies
these counts by the coefficient dimension \(\min(\binom{22}{6},q^6)\) or requires
a \(\Theta(q^{11})\) function table; there is no small symbolic compression.

### 2.4 Resultants / Sylvester / eliminants in \(x_i\)

Eliminating \(x_1,\dots,x_5\) from the 6 scalar descended equations yields an
eliminant condition on \(x_R\) over the algebraic closure.  This has two
obstructions:

1. **It ignores rationality of \(x_i\in\mathbb F_q\).**  Over \(\overline{\mathbb F}_q\)
   the 6 equations can have algebraic solutions whose \(x_i\) are not in
   \(\mathbb F_q\); the field equations \(x_i^q-x_i=0\) (degree \(q\)) are what cut
   to factor-base points.  A pure resultant over the closure is at best a
   necessary filter, not exact consistency.
2. **Any univariate eliminant over \(\mathbb F_{q^6}\)** whose roots contain all
   reachable \(x_R\) has degree at least the number of distinct reachable values.
   Measured exact reachable sets (all signed 5-multisets of the \(2B_x\)
   points) are:

| q | \(q^6\) | 5-multisets | distinct reachable \(x_R\) | fraction of \(q^6\) | \((2/15)B_x^5\) asympt | curve \(x\)-values |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 729 | 252 | **73** | 0.100 | 32.4 | 378 |
| 5 | 15,625 | 2,002 | **500** | 0.032 | 416.7 | 7,809 |

Reachable \(x_R\) are all curve \(x\)-values and scale as \(\Theta(q^5)\)
(fraction \(\Theta(1/q)\); the natural distinct count is
\(\binom{2B_x+4}{5}/2\sim (2/15)B_x^5\)).  Storing or evaluating an exact
univariate eliminant/table therefore costs \(\Omega(q^5)\) field entries, the
same order as the full 5-sum table; nested \(S_6\) resultants are already the
current q^5 truth-table evaluator.

---

## 3. Rank updates, Schur complements, and specialization cost

A template \(M(x_R)\) with entries polynomial in \(z=(z_0,\dots,z_5)\) has an
expansion

\[
M(x_R)=\sum_{\alpha} z^\alpha M_\alpha ,
\]

with 28 basis matrices (chain, \(|\alpha|\le2\)) or up to 74,613 basis matrices
(direct, \(|\alpha|\le16\)).  Changing from a base target \(z_0\) gives
\(\Delta M\) as a nontrivial linear combination of these many matrices; its rank
is generally as large as the affected block, not 1 or a small constant.
Therefore:

- **Woodbury/rank-1 determinant or rank updates do not apply.**  One cannot
  infer the specialized rank from a single base factorization plus a small
  update.
- **Pivot patterns depend on \(x_R\).**  A precomputed row-echelon/LU form at
  one target is not the row-echelon form at another; symbolic Gaussian
  elimination over the rational-function field \(\mathbb F_q(z)\) produces
  rational functions of \(z\) whose degrees/denominators grow and whose
  specialization still requires evaluating/reducing the specialized matrix.
- **Partial Schur complement is only a constant-factor row split.**  In the
  chain, 18/24 rows are \(x_R\)-independent; precomputing their elimination
  could remove at most those rows, but at solving degree the changed rows are
  still tens of thousands (D=8: 89,700) and the Schur complement changes
  nonlinearly with \(x_R\).  In the reduced ring \(A\), the field equations are
  already quotiented out and **all six component columns depend on \(x_R\)**;
  there is no target-independent block left to amortize.

Measured specialization cost at q=3 (exhaustive 729 targets, single run, times
are illustrative and vary with machine load):

| step | average per target |
|---|---:|
| truth-table resultant values (`vals_for_target`) | 11.36 ms |
| zero-tuple scan | 0.04 ms |
| **plain truth-table total** | **11.39 ms** |
| reduced polynomial interpolation (`reduced_polys_from_vals`) | 5.61 ms |
| d=2/d=3 columns assembly | 5.03 ms |
| d=2/d=3 Gaussian rank + unit test | 13.95 ms |
| **template total (vals+interp+cols+rank)** | **35.95 ms** |

Even if the coefficient-symbolic table were free (lookup only), `cols + rank`
alone averages ~18.98 ms/target, still slower than the 11.39 ms truth-table
evaluation.  Building the all-\(x_R\) coefficient table (`vals + interp` over
all 729 \(x_R\)) costs ~12.37 s and 1,062,882 \(\mathbb F_3\) entries, while the
toy needs only 11 relation attempts; the break-even is ~729 targets.  At q=5
the table would have 292,968,750 entries and \(\Theta(q^{11})\) construction
cost; the full reduced template matrix alone has 58.6M dense entries (~117 MB
even in int16 before elimination).

---

## 4. Exact q=3/q=5 prototype results

### 4.1 q=3: exhaustive over all \(q^6=729\) target values

Ground truth from direct `vals_for_target` scans and from the exact signed
5-multiset reach set agree perfectly (0 mismatches): **73 reachable, 656
unreachable**.

Using the reduced multiplication template with multipliers of total degree
\(d=2\) (126 columns × 243 rows, 30,618 entries):

- **False positives on reachable targets: 0/73** (cert counts
  `{False:73}`; ranks 112..122).
- **Unreachable certified: 597/656** (`{True:597, False:59}`; ranks
  119..126).  The 59 misses are all unreachable targets whose d=2 columns do
  not yet span the constant function (e.g. \(x_R=15,24,28,30,40,\dots\) with
  rank 122 and cert False).
- Applying **d=3 (306 columns)** to those 59 misses recovers **59/59**
  (certificate ranks 211..240).  Since a unit certificate is impossible at a
  reachable point, the d=2-then-d=3 union is an **exact decision rule** on all
  729 targets, with zero false positives.
- **Certificate reconstruction:** for unreachable \(x_R=4\), solving for the
  79 nonzero multiplier coefficients and recomputing the product sum in \(A\)
  reproduces the constant vector \(1\) exactly (`verified=True`).
- **Full-multiplier sanity check (all 1,458 columns):** reachable \(x_R=0\)
  with \(N_{\rm zero}=61\) gives rank 182 = 243−61; unreachable \(x_R=4\) gives
  rank 243 = 243−0 with unit certificate True.
- **Cost:** template total ~35.9 ms/target vs truth-table ~11.4 ms/target;
  fresh F4 on one reachable q=3 target was ~15.06 s in the prior toy (qdim 45);
  prior MITM ~0.38 ms/attempt (fresh rerun in this script: 0.62 ms/attempt total
  0.014 s for 11 attempts); BSGS ~0.21 ms.  The template is ~400× cheaper than
  fresh F4 but ~3× slower than the truth table and ~50× slower than MITM.

### 4.2 q=5 spot controls

Two targets on the q=5 curve (reachable \(x_R=5756\), \(N_{\rm zero}=90\);
unreachable \(x_R=854\), \(N_{\rm zero}=0\)):

| d | cols | reachable rank / cert | unreachable rank / cert |
|---:|---:|---|---|
| 1 | 36 | 36 / False | 36 / False |
| 2 | 126 | 126 / False | 126 / False |
| 3 | 336 | 336 / False | 336 / False |

At q=5 the columns are independent and the constant 1 is not in their span even
for the unreachable target at d=3.  Partial-multiplier low-degree unit
certificates are therefore a q=3 phenomenon, not a general q=5 shortcut.  Fresh
truth-table values cost ~0.11–0.13 s per target (prior toy: 134 ms/attempt);
reduced interpolation adds ~0.07–0.08 s; d=3 rank alone adds ~0.3 s per target;
MITM rerun ~1.2 ms/attempt (total 0.24 s for 75 attempts); fresh F4 q=5 times
out (>23 s); BSGS ~0.6 ms.  The full rank template would require 3,125×18,750
entries and dense elimination, plus symbolic coefficient storage.

### 4.3 Comparison summary

| method (q=3 / q=5) | preprocessing | per target | exact? | notes |
|---|---|---|---|---|
| truth-table descended eval | Fcache \(q^3\) | \(q^5\) resultants + scan (~11 ms / ~0.12–0.3 s) | yes | current baseline; memory \(\Theta(q^5)\) if table stored |
| reduced rank template (d=2,3) | Fcache + reduced interp; all-\(x_R\) symbolic table \(\Theta(q^{11})\) (q=3 ~12 s, q=5 ~293M entries) | q=3 ~36 ms total (~19 ms rank/cols alone); q=5 d≤3 no cert, full matrix 58.6M entries | exact with full multipliers; d=2/3 exact via d2∖d3 at q=3 | slower than truth even with free coefficients |
| fresh F4 on reduced system | none | q=3 15.06 s (qdim 45); q=5 timeout >23 s | yes | catches/solves reachable; huge constants |
| MITM 3+2 | \(q^3\) triple table (47/195 entries) | \(q^2\) pair scans (~0.6/1.2 ms) | yes | total \(O(q^4)\) for relation walk; beats template |
| full 5-sum table | \(q^5\) entries (e.g. 73/500 reachable x-values) | \(O(1)\) lookup | yes | \(O(q^5)\) precompute/memory |
| BSGS | \(O(\sqrt n)\) table | \(O(\sqrt n)\) adds | yes | generic baseline ~0.2/0.6 ms |

Single-run timings vary with machine load; relative conclusions are stable.

---

## 5. Early rejection, component projections, Frobenius structure

The six scalar components are not independent in their zero sets:

- A single component \(F_k\) vanishes at density ~\(1/q\) of the \(q^5\) points
  (coordinate/digit-stage survivor counts in `M5_EXT6`: q=5 averages
  605/3125, 125, 29, 8, 4, 3.7 across successive components).  After \(j\)
  components, ~\(q^{5-j}\) tuples survive; through 5 components there are still
  \(\Theta(1)\) common zeros in expectation, so the ideal generated by any 5 or
  fewer components has positive quotient dimension and **cannot** contain a
  unit certificate.  The 6th component is essential.
- Any nonzero \(\mathbb F_q\)-linear combination of components (including
  Frobenius-conjugate/trace components in another basis) vanishes with density
  ~\(1/q\) on orbit representatives (prior `m5_symmetrized_toy` probe; no sparse
  linear combo found).  Frobenius conjugates are invertible linear recombinations
  of the same six coordinate functions, so they do not reduce the common-zero
  problem to fewer equations.
- The unit certificate at q=3 d=2 needs all 6 components and uses the
  \(q^5\)-evaluated reduced polynomials: building it from scratch requires the
  same \(q^5\) truth/interpolation step as the truth-table solver, and rank
  linear algebra is superlinear in that input size.  Thus early rejection can
  save at most a constant factor ≤6 in component evaluation, not an exponent.

---

## 6. Scaling on \(q,m\) and cost accounting

For fixed \(m=5,d=6\):

- **Chain / direct descended systems:** degrees and variable counts are
  independent of \(q\) (chain: 23 vars, 24 quartic eqs; direct: 5 vars, 6 eqs
  degree ≤16).  Hence their symbolic templates also have \(q\)-independent
  (but enormous) sizes: chain Macaulay D=8: 5.85M columns / 358,800 rows;
  direct Frobenius generic degree-of-regularity estimates in the prior
  symmetrized toy were ~139M columns at D=238 (direct) or ~230,300 columns at
  D=46 after symmetrization.  Per-target specialization is polynomial
  evaluation in \(x_R\) (28 or up to 74,613 coefficient slots per entry) plus
  dense/sparse elimination on these huge matrices.  This is the formal
  constant-size \(q^{o(1)}\)-per-attempt route with galactic constants; no
  new practical solver.
- **Reduced-mod-\(\,x_i^q\) system:** monomial basis dimension \(q^5\), rows
  \(q^5\), full columns \(6q^5\), dense template entries \(6q^{10}\) (q=5:
  58.6M); coefficient-symbolic table \(6q^{11}\) entries (q=5: 293M).  Precompute
  \(\Theta(q^{11})\), per-target rank at least \(\Theta(q^5)\) values/columns and
  dense elimination far more; truth table is \(\Theta(q^5)\) per target, MITM
  \(q^3\) precompute + \(q^2\)/target total \(q^4\), full 5-sum table \(q^5\).
  None beats MITM/BSGS at these arities; no accounting satisfies
  \(q^a+q^{2+b}<q^3\).
- **Information / lower bound:** reachable \(x_R\) are \(\Theta(q^5)\) of the
  \(q^6\) field values; an exact arbitrary-set membership table or univariate
  eliminant needs \(\Theta(q^5)\) entries/degree.  The full 5-sum table is
  already optimal for \(O(1)\) target lookup within this family, while MITM is
  cheaper in total (\(q^4\) vs \(q^5\)).
- **Memory:** q=3 full symbolic coefficient table 1.06M entries (~1–2 MB
  packed); q=5 293M entries (~0.3–0.6 GB packed before Python overhead) and
  full template 58.6M entries (~117 MB int16 before elimination).  MITM triple
  tables are q^3 entries (47/195 toy).

---

## 7. Verdict and what would refute it

**Verdict:** Reusable symbolic templates are exact and mathematically clean in
the reduced quotient ring, but they do not provide cheaper inconsistency
detection or solving than truth-table/MITM/fresh-Groebner in this family at
q=3/5, and the obstruction is structural:

1. **Nonlinear \(x_R\)-dependence:** \(x_R\) enters the chain quadratically in
   28 coefficient slots and the descended \(S_6\) with degree ≤16 (74,613
   monomials in six coordinates).  Rank updates/Schur complements are not
   low-rank; pivot patterns change; specialization still needs elimination on
   the matrix.
2. **Preprocessing/template size:** exact coefficient-symbolic tables are
   \(\Theta(q^{11})\) (q=3 ~12 s/1.06M entries; q=5 ~293M entries), and even
   free lookup leaves per-target rank work slower than the plain \(q^5\)
   truth-table scan.  At q=3 d=2 misses 59/656 unreachable (d=3 catches all);
   at q=5 d≤3 yields no unit certificate at all, while the full reduced
   template is 58.6M entries.
3. **Fixed-degree templates remain huge constants:** S3-chain D=8 has 5.85M
   columns and 89,700 \(x_R\)-changing rows; pre-eliminating 18/24 fixed rows
   only saves a constant row fraction and requires pre-solving the 3-link
   variety.
4. **No cheap rational shortcut:** component/Frobenius projections leave
   positive-dimensional common zeros for ≤5 components and need the 6th;
   algebraic resultants over the closure ignore \(x_i\in\mathbb F_q\);
   reachable set information is \(\Theta(q^5)\).
5. **Baselines remain better:** truth-table q=3 ~11 ms/target, MITM ~0.6 ms
   (q=5 ~1.2 ms), BSGS ~0.2–0.6 ms; the d=2/3 rank template ~36 ms (q=3) and
   no low-degree certificate at q=5.

**What would refute this negative conclusion:** a compact exact template with
preprocessing \(O(q^a)\), memory \(O(q^a)\), and per-target specialization/rank
cost \(O(q^b)\) satisfying \(a<3\) and \(2+b<3\) (or \(a=o(q^?)\) for a plain
\(q^{2+o(1)}\) target); a proof that for all \(q\) a constant multiplier degree
\(d=O(1)\) yields unit certificates for unreachable targets with coefficient
construction cheaper than \(O(q^5)\); a valid low-rank/Schur update exploiting
the 18/24 target-independent chain equations with a small Schur complement; or
a Frobenius/component certificate avoiding the 6th component.  None was found.

**Standard vs original:** standard are Semaev \(S_6\), Weil descent,
reduced-arity \(m=d-1\), Macaulay/F4/multiplication-rank algebra, MITM/BSGS,
and the formal fixed-degree \(q^{o(1)}\)-per-attempt extension-field heuristic.
Original here are the exact reachable-set enumeration, template size/degree
accounting, the exhaustive q=3 rank-certificate test at d=2/3 with certificate
reconstruction, q=5 controls, and timing comparisons.  Family-specific only; no
prime-field ECDLP or practical \(O(n^{1/3})\) claim is made.

## Audit note (`MODULAR_GROEBNER_TEMPLATES_AUDIT.md`)

Pass with corrections; toy rerun 34.74s reproduces all deterministic counts,
ranks, certificates, verdicts; negative practical-speedup conclusion supported.
Verified reachable counts 73/729,500/15625 strict subsets of curve x-values;
chain18 x_R-independent/last6 quadratic28 slots; direct C(22,6)=74,613; q3
126x243 d2 0 FP/certifies597/656, d3 59/59 exact decision; certificate
reconstruction x_R4 79 multipliers; ranks 182=243-61 x_R0 and243 x_R4;
template36ms vs truth11ms/free lookup18.9ms; all-x_R table12.4-12.7s/1,062,882
entries; q5 d<=3 full column rank36/126/336 no cert; full3125x18750/58.6M,
symbolic293M; baselines verified.
Corrections:
1. Chain Macaulay table undercounts standard affine/homogenized dimensions by
   using 23-var homogeneous counts. Correct D8: 7,888,725 cols /421,200 rows /
   105,300 last-link rows (not 5,852,925/358,800/89,700); D12 larger. Same
   qualitative obstruction.
2. "Reachable x_R are all curve x-values" wrong if equality—strict subset.
3. "Break-even ~729 targets" misleading: template rank work never beats truth
   even free lookup; 729 only amortizes table construction vs on-demand.
4. q5 "rank full" means full column rank not full row rank q^5.
5. q5 "no d<=3 certificate" only two spot controls; universal q5 absence not
   proved.
6. q5 truth-table time ~0.11-0.13s not ~0.12-0.3s (0.3s is d3 rank time).
7. Non-affine=>no low-rank/Schur update and <=5 components cannot certify are
   structural/heuristic not proved impossibility theorems.
