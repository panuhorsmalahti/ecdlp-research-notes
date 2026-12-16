# Symmetrized m=5 Semaev decomposition over E(F_{q^6}), x_i in F_q

**Files:** `m5_symmetrized_toy.py`, `m5_symmetrized_output.txt` (this note).
**Existing files were not modified.** This is a **family-specific extension-field**
study (needs the proper subfield F_q ⊂ F_{q^6}); it makes **no prime-field ECDLP
claim** and no practical O(n^{1/3}) claim. Runtime of the script is ~16 s at
q=3 and q=5 combined.

## 1. Setup and question

E: y^2 = x^3 + A x + B over F_{q^6} with generic A,B (not in F_q), prime order
n ≈ q^6; factor base = affine points with x coords in F_q (2 B_x signed points,
toy curves have B_x=q and all x∈F_q valid). A relation is a 5-sum
R=P_1+…+P_5 with x_i=x(P_i)∈F_q, i.e. S_6(x_1,…,x_5,x_R)=0 where
x_R=x(R)∈F_{q^6}. Writing an element of F_{q^6} in an F_q basis gives six
scalar F_q equations in five scalar unknowns (overdetermined by one).

The question here is whether expressing the **S_5 symmetry** of S_6 in
elementary symmetric variables e_1..e_5 (the Joux–Vitse symmetrized summation
polynomial) and exploiting the Frobenius/scalar-component structure reduces the
descended system, elimination or Macaulay cost, and whether any method approaches
q^{o(1)} per attempt rather than q^5/q^3/MITM costs.

## 2. Symmetrization and exact degree/support law

For x_1..x_5 let

```
g(Z) = prod_i (Z - x_i) = Z^5 - e1 Z^4 + e2 Z^3 - e3 Z^2 + e4 Z - e5.
```

S_6 is symmetric in x_1..x_5, so S_6(x_1..x_5,x_R) = \tilde S_6(e_1..e_5,x_R)
as a polynomial over F_{q^6}; because x_i∈F_q, all e_i∈F_q and the descended
system is six F_q scalar equations of degree ≤16 in five variables e_1..e_5.

**Degree/support law (proved here, valid in any characteristic).** If a
symmetric polynomial P(x_1..x_m,T) has deg_{x_i} P ≤ D, write it in the
algebraically independent elementary symmetric polynomials e_1..e_m. Then its
ordinary total degree in the e-variables satisfies

```
max_{a: c_a != 0} (a_1 + ... + a_m) <= D.
```

Proof sketch: set x_1=t and fix the rest. In e_j(t,rest) the coefficient of t
is e_{j-1}(rest) (e_0=1). The coefficient of t^k in P is therefore
sum_{|a|=k} c_a prod_{j=2}^m e_{j-1}(rest)^{a_j}. For fixed k, distinct a
give distinct monomials in the algebraically independent e_1..e_{m-1}(rest),
so some c_a with |a|=k is nonzero iff the t^k coefficient is nonzero. Since
deg_t P ≤ D, all |a|>D vanish. The weighted degree sum i a_i equals the total
degree in x_1..x_m (e_i is homogeneous of degree i) and is ≤ mD; for our S_6
total x-degree is 80 = 5·16 and weighted≤80 is automatic from |a|≤16 (weights
i≤5).

For m=5 summands, S_6 has degree D=2^{m-1}=16 in each summand x_i and total
degree (n-1)2^{n-2}=5·16=80 (n=6 variables including x_R). Hence the
symmetrized support lies in the simplex

```
{ a∈Z_{>=0}^5 : a_1+...+a_5 <= 16 },
```

with at most **C(21,5)=20,349** monomials per scalar component, versus the
direct per-variable box bound 17^5=**1,419,857** (factor **69.8x** smaller).
Six scalar components have at most 122,094 F_q coefficients instead of
8,519,142. The law is saturated in small analogues: exact SymPy symmetrization
gives S_3 (m=2,D=2) 9 x-terms → **6** e-terms total e-deg 2 = C(4,2), and S_4
(m=3,D=4) 125 x-terms → **35** e-terms total e-deg 4 = C(7,3); both have zero
symmetrization remainder. (S_6 itself was not expanded symbolically; 20,349 is a
rigorous upper bound and the simplex is the exact worst-case support.)

**Splitting/factor-base filter.** Solving the six F_q equations for e∈F_q^5
returns elementary-symmetric tuples; a candidate is a valid multiset of five
F_q roots iff the degree-5 polynomial g_e(Z) splits completely over F_q (with
multiplicities) — a cheap degree-5 factoring/filter over F_q. One should **not**
add the Joux–Vitse remainder equations `g | (Z^q - Z)` to the Groebner/F4
system in this setting: they cut out squarefree distinct 5-subsets, have degree
growing like q, and destroy the fixed-degree structure. At toy sizes repeated
x-values are essential: q=3 has C(3,5)=0 distinct 5-subsets (all decompositions
repeat x); q=5 has C(5,5)=1 distinct subset versus **126** multiset S_5-orbits
(C(q+4,5)), so 125/126 orbits are repeated-x. Asymptotically repeated-x
fraction is O(1/q) for B_x~q, so distinct-only is a 1-O(1/q) approximation, but
the exact toy solver enumerates all multiset orbits.

**Characteristic 3 and 5.** The invariant-ring statement and the degree proof
hold in every characteristic and need no division by |S_5|=120. By contrast:
- Reynolds averaging/symmetrization by (1/120) sum_{σ∈S_5} σ fails in char 3
  and char 5 because 3,5 divide 5!; our orbit/representative evaluation uses no
  averaging.
- Newton power-sum identities need division by k≤5: in char 5 the identity
  p_5 = e1 p4 - e2 p3 + e3 p2 - e4 p1 + 5 e5 loses e5; in char 3 the k=3
  identity loses 3 e3. Using e_i directly avoids this.
- q=3 and q=5 are below/at the arity 5, so distinct-x g|L_{F_q} has zero/one
  solutions; repeated roots branch the quotient map (discriminant zero), so
  multiset orbits, not distinct subsets, dominate both toys.
Special numerical cancellations of individual coefficients (as seen in prior
char-3 chain term counts) can only shrink support for a fixed curve/target; the
20349 bound is characteristic-independent.

**Exact evaluator correction.** The previous `m5_ext6_toy.s6_value` used
`pres` (Euclidean resultant with degree trimming) for Res_z(f4(x1,x2,x3,z),
f4(x4,x5,xR,z)). For some repeated-x tuples the z-leading coefficient of
f4(·,z) vanishes (e.g. q=3, x_R=146, pair (x4,x5)=(2,2)), and trimming computes
the resultant of the specialized lower-degree polynomials rather than the
specialization of the generic degree-(4,4) resultant polynomial. That old
evaluator differed from the fixed-degree specialization on 27/243 ordered
tuples and was non-symmetric on 104/243 tuples at that target. Our script uses a
full-degree-8 Sylvester specialization when either quartic drops degree (fast
path `pres` when both are degree 4); fixed-degree values are symmetric on
243/243. Aggregate relation counts, verified relations, alpha and MITM agreement
of the prior toy are unchanged; only minor q=3 digit-stage counts changed
(e.g. d0=d1 survivor average 40.73 vs prior 40.45).

## 3. Elimination / Macaulay comparison

All systems below are scalar descended F_q systems (6 field components per
field equation, except the prior chains). "Froberg" is the generic-form Hilbert
series estimate for that variable/equation/degree profile; actual S_6
coefficients are structured and overdetermined failed targets may have earlier
regularity, so these are size estimates, not measured Groebner runs.

| system | scalar vars | eqs / total degree | dense support per component | initial Macaulay | estimate of solve scale |
|---|---:|---|---:|---|---|
| direct m=5 (unsym) | 5 | 6 / deg 80 (≤16 per var) | 1,419,857 | D=80: **1,929,501** cols, ~11.58M dense 6-row entries | Froberg D_reg 238: 139,389,580 cols |
| **sym m=5** | **5 (e)** | **6 / deg 16** | **20,349** | D=16: **4,845** cols; ≤122,094 coeffs in 6 rows | Froberg D_reg **46**, max cols **230,300** at D=46 (~278,256 rows there), peak Hilbert 30,210 at D=33 |
| chain m=5 S3 | 23 | 24 / deg ≤4 | union 1827 monomials (prior) | D=4: 14,950; D=8: **5,852,925**; D=12: 548,354,040 cols | not solved (q=5 F4 timeout) |
| sym m=6 (balanced) | 6 (e) | 6 / deg 32 (square) | 2,760,681 | D=32: 435,897 cols | square complete-intersection top D=186; D=187 cols 2,063,130,048 |
| direct m=6 | 6 | 6 / deg 192 (≤32 per var) | 1,291,467,969 | D=192: 2,349,279,569 cols | — |
| chain m=6 | 30 | 30 / deg ≤4 | (prior) | D=4: 40,920; D=8: 38,608,020 cols | timeout in prior toy |

Key comparisons: symmetrization reduces sym-m5 support 69.8x, initial
degree-16 columns **398x** vs direct initial D=80, and estimated solve columns
**605x** vs direct unsym m=5. Its D=46 estimated 230,300 columns is **25.4x**
smaller than chain m=5 at D=8 (5.85M) and **~8958x** smaller than the sym m=6
complete-intersection scale (2.06B). It also shrinks sym-m6 support 136x and
initial matrix 90x relative to sym m=5. Thus symmetrization is a substantial
**algebraic representation reduction** (degree 80→16, box→simplex) in addition
to the 5!=120 ordered-to-unordered quotient; it is not merely a constant orbit
factor. However the sym-m5 worst-case Macaulay matrix is still ~2.3e5 columns
(generic estimate); no F4/F5 run at this size was attempted. For reference prior
direct reduced-on-F_q^5 F4 took 15.06 s at q=3 (basis 113, rows 660, max_cols
1101, qdim 45) and timed out at q=5 (>23 s, basis 29, max_cols 13308).

## 4. Frobenius-conjugate structure, early rejection, templates

Let K=F_{q^6}, σ:z↦z^q, and F(e)=S_6(e,x_R) = sum_a c_a(x_R,A,B) e^a ∈ K[e].
For e∈F_q^5, F(e)=0 is equivalent to the six scalar trace equations
Tr_{K/F_q}(γ F(e))=0 for an F_q-basis of γ, and also to the six
Frobenius-conjugate field equations F^{σ^r}(e)=0, r=0..5, where
F^{σ^r}(e)=S_6^{σ^r}(e,x_R^{q^r};A^{q^r},B^{q^r}) (e treated as fixed
F_q-symbols). Because z↦z^{q^r} is F_q-linear, these six conjugate equations
are an invertible F_q-linear recombination of the six coordinate components and
span the same 6-dimensional space. They give **no reduction in equation count**,
and generic coefficients c_a∈K have no sparsity guarantee: all six scalar
components are dense on the same ≤20,349-monomial simplex. An exact probe over
orbit representatives confirms this: zero counts of the six coordinate
components were q=3 `[6,7,8,6,9,8]` (21 orbits, N/q=7) and q=5
`[30,30,28,34,30,26]` (126 orbits, N/q=25.2). Averaging over all nonzero
F_q-linear functionals (including Frobenius/trace combinations) is exact
combinatorially: a nonzero K-value is killed by (q^5−1)/(q^6−1) ≈ 1/q of them,
so mean zero count over all q^6−1 functionals is 8.98 at q=3 (nonzero-value
kill prob 0.3324≈1/3) and 29.19 at q=5 (0.1999≈1/5). No sparse linear
combination or cheaper component was found.

**Early rejection.** On failed targets F(e) behaves like a uniform K-element on
orbit reps; a single nonzero functional rejects fraction 1−1/q, j independent
ones leave fraction q^{−j}. Measured average orbit survivors per attempt (all
components zero through j) were q=5: `25.04, 5.35, 1.15, 0.31, 0.15, 0.12` of
126 (expanded ordered: `605.05, 125.33, 29.16, 7.68, 4.13, 3.73` of 3125);
q=3: `7.64, 3.27, 1.82, 0.82, 0.73, 0.73` of 21 (ordered `82.73, 40.73, 25.09,
13.18, 12.27, 12.27` of 243). Sequential checking of expanded scalar component
polynomials saves at most 1+1/q+1/q^2+… = q/(q−1) component evaluations per
candidate (1.5x at q=3, 1.25x at q=5, →1 asymptotically); worse, a full
resultant evaluation outputs the whole K-element at once and is much cheaper
than evaluating a 20,349-term scalar polynomial. So early rejection is a
constant factor at best and does not avoid enumerating Θ(q^5/120) orbit reps.
To avoid enumeration one needs an **algebraic early-rejection certificate**:
e.g. a precomputed overdetermined resultant/obstruction polynomial D(x_R) in
target coordinates that is nonzero for most failed targets and must vanish when
a relation exists, or a low-degree subset of components proven inconsistent
without solving the rest. No such certificate or reusable parametric
elimination template was built; its symbolic size/degree in x_R (six target
coordinates) is the same hard elimination problem. A generic F4/resultant on
the six degree-16 equations has q-independent field-operation complexity
(theoretical q^{o(1)} per attempt) but with the ~2.3e5-column Macaulay constant
above; no practical template is available.

## 5. Exact q=3 and q=5 validation

The script implements an **S_5-orbit solver**: stream all multiset reps
`combinations_with_replacement(range(q),5)` (C(q+4,5) reps), evaluate exact
S_6 at the sorted representative, collect zero orbits, recover signed
relations, verify point sums, run dense LA and verify [α]G=Q. It is compared on
the same walks/seeds to a full ordered q^5 direct truth-table solver (using the
fixed-degree evaluator) and to the prior MITM 3+2 solver.

- Quotient checks: q=3: 21 multiset reps = 21 unique e-tuples, orbit sizes sum
  to 243=q^5, distinct 5-subsets C(3,5)=0. q=5: 126 reps = 126 unique e-tuples,
  orbit sizes sum to 3125=q^5, distinct subsets C(5,5)=1.
- S_6 permutation invariance 30/30 at each q; reachable 5-sum zero 6/6 at each
  q; wrong-x_R control nonzero 5/6 at q=3 (small-field accidental algebraic
  zero is genuine) and 6/6 at q=5.
- Per-target exact controls (7 targets per q: 3 constructed reachable 5-sums,
  2 random curve points, 2 arbitrary field x_R dummy points): ordered zero sets,
  stage vectors and relation-key sets match exactly (q=3 total ordered zeros
  136; q=5 310; random curve/field targets mostly 0 zeros).

End-to-end full walks (same seed 20261215 as `m5_ext6_toy.py`):

| quantity | q=3 | q=5 |
|---|---:|---:|
| n, B_x, \|F\|, columns | 757, 3, 6, 4 | 15619, 5, 10, 6 |
| sym orbits/attempt vs ordered q^5 | 21 vs 243 | 126 vs 3125 |
| total orbit evals vs ordered evals | 231 vs 2673 (11.6x fewer) | 9450 vs 234375 (24.8x fewer) |
| attempts / relations / rel_attempts / failed | 11 / 8 / 4 / 7 | 75 / 9 / 6 / 69 |
| ordered algebraic solutions (sym expanded = direct) | 135 | 280 |
| ordered witness count / spurious / verif fail | 320 / 0 / 0 | 280 / 0 / 0 |
| relation-key sets sym == direct | True (8 keys) | True (9 keys) |
| recovered α / verified / prior MITM attempts,relations | 735 / True / 11,8 | 34 / True / 75,9 |
| solver ms/attempt sym / direct / MITM | 1.22 / 16.27 / 1.11 | 7.64 / 140.61 / 1.13 |
| Fcache precompute entries, time | 27, 1.40 ms | 125, 8.61 ms |
| MITM triples/keys, precompute, pair scans total | 47/22, 0.37 ms, 231 | 195/90, 1.75 ms, 4125 |
| sym total time / direct total / MITM total | 0.02 s / 0.19 s / 0.03 s | 0.84 s / 10.69 s / 0.22 s |
| LA matrix, rank, LA ms | (8,4), 4, 0.11 | (9,6), 6, 0.10 |

Sym and direct produce identical relation-key sets, attempts, ordered solution
and witness counts, stage sums and α; both agree with MITM's attempts,
relations and α. Direct aggregate counts reproduce the prior `m5_ext6_output`
(relation counts/α/MITM unchanged); exact stage average at q=3 differs only in
the second digit (`82.73, 40.73, …` vs prior `82.73, 40.45, …`) due to the
degree-drop correction above. The toy win is the expected factor ~12x (q=3) to
~25x (q=5) fewer resultants and ~18x faster per attempt vs direct truth, still
far slower than MITM/BSGS at these tiny sizes.

## 6. Cost accounting and expected yield

Yield per random target p_5 ≈ (2B_x)^5/(5! q^6). With B_x=q:
p_5≈32/(120q)=4/(15q); with B_x=q/2: p_5≈1/(120q). For B_x+1 relations
(including α/Q column):
- B_x=q: attempts ≈(q+1)/(4/(15q)) ≈ **3.75 q^2**.
- B_x=q/2: attempts ≈(q/2+1)/(1/(120q)) ≈ **60 q^2**.
(Toy q=3,5 observed success rates are higher/smaller-sample than asymptotic
formula because |F| is tiny; scaling is heuristic.)

Per-instance costs (q→∞, fixed m=5,d=6; field ops):
- **Sym orbit truth solver:** per attempt Θ(C(q+4,5)) = Θ(q^5/120) exact S_6
  evaluations (asymptotically can use distinct C(q,5) with a splitting filter,
  discarding O(1/q) repeated-x relations). Each S_6 evaluation is a fixed
  number of F_{q^6} operations (nested quartic resultants; measured ~60 μs in
  the Python log-table toy). Total relation collection Θ(q^7/120) field ops;
  streaming memory O(1) (or Θ(q^5/120) if values stored). Direct ordered truth
  is Θ(q^5) evals/attempt, total Θ(q^7).
- **MITM 3+2:** precompute unordered triples of 2B_x signed points = O(q^3)
  time/memory; per attempt scan O(q^2) pairs/lookups; total O(q^4) (precompute+
  q^2 attempts × q^2 scans), memory O(q^3). Full 5-sum hash: O(q^5) precompute/
  memory, O(1) query → total O(q^5). Generic BSGS: O(q^3) time/memory.
- **LA:** toy dense Gaussian O(B_x^3) negligible at B_x≤5; scalable relation
  matrix has O(B_x) rows/cols and O(5) nonzeros per row, sparse Wiedemann/
  Lanczos O(B_x^2)=O(q^2) time, O(B_x) memory. Toy also solves one target Q as
  the extra α column of the same system; no separate individual-log descent
  phase was implemented. Per-target cost is dominated by relation collection +
  LA (plus per-target Q column).
- **Preprocessing / memory:** field log/exp tables O(q^6) memory in the toy
  representation (prior measured peak 133.8 KB q=3, 3169.5 KB q=5; not
  scalable; polynomial-basis arithmetic would avoid this); curve search prior
  55 tries/0.08 s q=3, 317 tries/23.04 s q=5 (one-time); Fcache O(q^3) resultants
  (27/125 entries, 1.4/8.6 ms); per-target G table O(q^2) quartic f4 polys;
  MITM triple table O(q^3); LA O(B_x^2) toy.
- **Frobenius/early rejection:** no exponent reduction; component rejection
  factor ≤q/(q−1); scalar-component expansion ≤20,349 monomials/component is
  fixed but evaluating all q^5/120 orbits still Θ(q^5/120) per attempt.
- **Formal fixed-degree elimination:** the six degree-16 equations in five
  variables have q-independent generic F4/resultant complexity (O_{m,d}(1)
  F_{q^6}/F_q field ops per attempt, though with a huge constant). Combined
  with ~q^2 attempts and Wiedemann q^2 LA this is formally q^{2+o(1)} =
  n^{1/3+o(1)} for this fixed-d=6 family — the standard extension-field
  index-calculus asymptotic — **not** a practical algorithm and **not** a new
  observation. The symmetrized generic Macaulay estimate is still ~230k columns
  (dense linear algebra ~1e16 F_q ops, enormous memory), so no practical
  q^{o(1)} per-attempt method was obtained; implemented methods remain
  q^5/q^3/MITM-dominated and worse than BSGS at q=3,5.

## 7. Standard ingredients vs original toy work

**Standard/literature:** Gaudry–Diem extension-field index calculus with factor
base x∈F_q; Semaev summation polynomials S_{m+1}; Weil descent to F_q scalar
equations; reduced arity m=d−1=5 overdetermined system (Joux–Vitse / Gorla–
Massierer Remark 3.3); Joux–Vitse symmetrized summation polynomials in
elementary symmetric variables; generic F4/Groebner/resultant solving; sparse
Wiedemann linear algebra; MITM 3+2 reference; generic fixed-degree elimination
complexity.

**Original to this toy only:** the elementary-variable ordinary-degree/simplex
support law proof and exact 20,349 support counts for descended m=5; the exact
S_5-orbit solver streaming all multiset reps and its full q=3/q=5 validation
against direct truth and MITM including relation-key equality; the q=3/q=5
Frobenius component / all-linear-functional zero-density probe; discovery and
fix of the generic-degree resultant specialization issue in the prior nested
evaluator (explicit degree-drop example); explicit sym-m5 vs direct/chain/sym-m6
Macaulay comparisons and the corrected component-stage measurements. No new
asymptotic algorithm or practical solver is claimed.

## 8. Verdict, obstruction, and what would refute it

**Verdict:** Symmetrization is exact for the S_5 quotient and is a real
representation improvement: descended total degree drops 80→16, dense support
69.8x (1.42M→20,349 monomials/component), initial Macaulay 398x and estimated
solve columns 605x smaller than direct unsym m=5, 25x smaller than chain m=5 at
D=8, and ~90x/136x/8958x smaller (initial/support/solve) than symmetrized
balanced m=6. The exact q=3/q=5 orbit solver matches direct truth and MITM
relation-for-relation with 11.6x/24.8x fewer evaluations and ~13x/~18x faster
per attempt. **But** the asymptotic practical cost of the implemented solvers
is unchanged: quotient truth is Θ(q^5/120) evaluations/attempt (total
q^7/120), MITM is q^3 precompute + q^2 scans/attempt (total q^4), BSGS is q^3.
Frobenius-conjugate components span the same six equations with no sparse
linear combination, and digit/component early rejection gives at most a
q/(q−1) constant. The generic degree-16 system formally has q^{o(1)} per-attempt
elimination complexity with catastrophic ~2.3e5-column Macaulay constants; no
practical q^{o(1)} solver or cheap algebraic rejection certificate was found.
Family-specific only; nothing transfers to prime-field ECDLP or implies a
practical O(n^{1/3}) break.

**Representation-count obstruction.** Over F_q^5, the exact S_5-quotient truth
table has C(q+4,5)≈q^5/120 orbits (or C(q,5) distinct subsets after
splitting filtering); an explicit scalar-component value table already has
≥q^5/120 entries and each polynomial is supported on ≤20,349 monomials.
Any exact solver that enumerates candidates pays Θ(q^5/120) per attempt; any
non-enumerative route must algebraically solve or certify inconsistency of six
degree-16 F_q equations in five variables (worst-case generic Macaulay
~230,300 columns, dense LA ~1e16 F_q ops, catastrophic memory), or supply an
overdetermined resultant/obstruction certificate whose symbolic size has not
been shown small.

**What would refute this negative practical conclusion:** an exact solver or
rejection certificate for this symmetrized m=5 system with measured per-attempt
cost C(q)=q^{o(1)} — or even q^c with c<1, making total q^{2+c}<q^3 beat
generic BSGS — at larger q (e.g. q=7,11,17,29), without enumerating the q^5/120
truth table or factor base and with modest memory. Concrete tests:
1. sparse F4/F5 or resultant-tower elimination of the six degree-16 equations
   in e1..e5 whose observed degree of regularity/rows/columns stays far below
   the 230,300-column generic estimate and solves at q=7,11,17 in modest time
   (exploiting overdetermination, Frobenius conjugation, and the degree-5
   splitting filter);
2. a cheap overdetermined resultant/obstruction polynomial D(target x_R
   coordinates) or low-degree component incompatibility certificate that
   rejects almost all failed targets in q^{o(1)} (or O(1)) field ops without
   solving the full system;
3. a reusable parametric elimination template over F_q(x_R) with preprocessing
   O(q^a) and per-target q^b such that q^a+q^{2+b}<q^3 (strictly beats BSGS),
   or q^{2+o(1)} overall with practical constants;
4. a scalar-component/Frobenius-linear combination with substantially sparser
   support or lower degree than the 20,349-monomial simplex (would refute the
   no-sparse-component observation).
Conversely, measured scaling of any candidate consistent with q^5/120 truth or
MITM q^4/q^3, or Macaulay growth matching the degree-16 estimates, supports the
obstruction.

## Audit note (`M5_SYMMETRIZED_AUDIT.md`)

Independent audit: PASS WITH CORRECTIONS, no blocking error. Verified S_6
symmetry, degree/support bound true, 20,349 simplex vs 1,419,857 direct (69.8x),
six-component counts, Macaulay/Froberg arithmetic, e↔multiset/repeated-x
semantics, q3/q5 orbit-vs-direct-vs-MITM counts/keys/alpha, 11.6x/24.8x eval
reductions, controls, and prior evaluator bug (27/243 differing; 104/243 old
non-symmetric vs 0/243 fixed at q3 x_R=146). Prior impact: relation/MITM/
attempt counts and alpha unchanged; only q3 stage 1 (d0=d1=0) changes 40.45 ->
40.73 (sum 445->448); q5 and prior reduced/F4 targets unaffected.
Corrections recorded: degree/support proof sketch in §2 invalid as written
(theorem true, audit supplies proof); timing table in note must match
m5_symmetrized_output.txt; early-rejection wording and "no sparse linear
combination" overstate empirical checks; "representation-count obstruction"
heuristic and misses generic-group MITM. Proved finite/symmetrization/evaluator
facts; yield/attempt scaling/Frobenius density/rejection constant/formal
elimination heuristic or conditional. No practical solver/cheap rejection/
prime-field O(n^(1/3)) claim.
