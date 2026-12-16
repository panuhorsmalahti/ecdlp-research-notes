# Symmetrized m=5 (S6) F4 test over E(F_{q^6}), x∈F_q

**Files:** `m5_symmetrized_f4_toy.py`, `m5_symmetrized_f4_output.txt`, this note.
**Existing files were not modified.** Script wall time **56.0 s** (final capture;
sym F4 at q=3 varied 33–43 s across repeated runs; total <90 s). A separate
auxiliary q=5 timeout probe (not part of the 56 s script) is reported separately
below.

**Verdict.** On the family-specific degree-6 extension-field toy at **q=3**, the
exact symmetrized S6 system in `e1..e5` (six scalar descended components
reduced on F_q^5 plus the five field equations `e_i^q-e_i`) is solved by the
existing sparse F4 toy: **qdim=3**, exactly matching all F_3-rational e-solutions
(= the 3 split S5-orbit zeros / expanded 45 ordered x-zeros). It is **not
cheaper** than the direct reduced x-system in F4: sym **40.28 s**, basis 245,
rows 1818, maxcols 974 vs direct **10.36 s**, basis 113, rows 660, maxcols 1101
(qdim 45). Both are hundreds to thousands of times slower than the exact
S5-orbit truth solver (**1.2 ms** for 21 representatives) and prior MITM
(~1 ms/attempt). At **q=5**, the exact sym function on all 3125 e-tuples takes
**2.78 s** (validated 126/126 split e-values), but full F4 is not completed in
budget: the first sym F4 degree step is degree 17, 24 pairs (after F4 chain
criterion), 48 rows, 6021 columns, 2472 terms/row, and a subsequent step is
222 rows x 10025 columns (see §4). The raw degree-16 sym system (support ≤20,349
per component, generic Frobenius estimate ~230,300 columns) is far beyond the
toy F4. This is a finite-size representation/F4 check only; **no practical
solver, no q^{o(1)} elimination, no prime-field ECDLP or O(n^{1/3}) claim**.

## 1. Setup and exact symmetrized construction

Family: generic `E: y^2=x^3+Ax+B` over `K=F_{q^6}` (A,B not in F_q), prime
order n=757 (q=3), 15619 (q=5); factor base all x∈F_q (all q values valid on
the selected toy curves, B_x=q). Fixed targets:

- q=3: x_R=**552**, the same reachable target as
  `m5_ext6_toy.reduced_system_for_target(3, seed=12345)`; witness multiset and
  signed point sum verified; 3 multiset orbit zeros, expanded ordered zeros 45.
- q=5: x_R=**8513**, sum of the five factor-base points x=0..4; 1 split orbit
  zero (the distinct 5-subset), expanded ordered zeros 120.

**Standard/literature (not new):** Gaudry–Diem subfield-x factor base,
Semaev S6, Weil descent to six F_q scalar equations in five unknowns, reduced
arity m=d−1=5 overdetermined system, Joux–Vitse symmetrized summation
polynomials in elementary symmetric variables e1..e5, generic F4/Gröbner and
sparse linear algebra.

**New toy implementation only:** exact evaluation of the symmetrized function
`S6~(e1..e5,x_R) ∈ K` on all `q^5` points `e∈F_q^5` via splitting fields,
validation against the exact S5-orbit solver, reduced-e F4 comparison,
non-split/remainder controls and the timings below.

Construction: for a monic `g_e(Z)=Z^5-e1Z^4+e2Z^3-e3Z^2+e4Z-e5` over F_q,
factor g_e over F_q and evaluate S6 at its five roots (with multiplicity) in a
splitting field. Factor degrees 1,2,3 already have roots in K because 2,3|6;
an irreducible quartic (partition 4+1) needs the quadratic extension
`K2=K[T]/(T^2-θ)` (θ nonsquare; quartic splits into two quadratics over K and
roots are found by a Cantor–Zassenhaus split plus the `√(disc/θ)` formula);
an irreducible quintic (partition 5) stays irreducible over K (gcd(5,6)=1) and
uses `K5=K[T]/(q5(T))`. S6 is evaluated by the existing fixed-degree
quartic/quartic resultant chain. The resulting element lies in K; its six
base-q digits are the six scalar components.

Factor-degree profiles over all e∈F_q^5:

| q | 1^5 split | 1^3 2 | 1^2 3 | 1 2^2 | 1 4 | 2 3 | 5 | total |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 21 | 30 | 48 | 18 | 54 | 24 | 48 | 243 |
| 5 | 126 | 350 | 600 | 275 | 750 | 400 | 624 | 3125 |

Validation:
- Exact S6 values on all split e-values match `m5_symmetrized_toy`'s exact
  orbit S6: **21/21** at q=3 and **126/126** at q=5 (zero mismatches).
- Reconstructed reduced polynomials reproduce all six scalar values at every
  e∈F_q^5: **0 mismatches / 243** (q=3), and interpolation is exact by
  construction (q=5 reduced-polys time 0.039 s).
- q=3 ordered-x identity: sum of orbit sizes of split e-zeros = **45** = direct
  q^5 truth-table zero count; signed point-sum witness check passes.
- q=5 expanded split orbit zeros = 1·5! = **120** = direct x-truth zero count.
- Orbit solver timings for the same targets: q=3 **1.23 ms** for 21 orbit reps
  (3 zero orbits, 3 distinct signed relations); q=5 **3.34 ms** for 126 reps
  (1 zero orbit, 1 relation). Direct ordered truth: 8.27 ms (q=3), 54.72 ms
  (q=5). Full sym e-truth (including non-split extension evaluations):
  0.187 s (q=3), 2.777 s (q=5).

## 2. Exact systems over F_q and factor-base constraints

1. **Raw symmetrized descended system:** six scalar F_q components of
   `S6~(e,x_R)`, 5 variables, total e-degree ≤16, simplex support per component
   ≤ C(21,5)=**20,349** (6 comps ≤122,094 coefficients); initial homogeneous
   D=16 Macaulay columns C(20,4)=**4,845**; generic Frobenius estimate degree of
   regularity 46, ~**230,300** columns (from `M5_SYMMETRIZED_OPTION.md`). The
   raw polynomial coefficients were **not** expanded in this toy; F4 was not
   attempted at these sizes. Reference raw direct unsym: 17^5=1,419,857
   support/comp, D=80 columns C(84,4)=1,929,501; chain m=5: 23 vars/24 deg≤4
   equations, D=4 columns 14,950, D=8 columns 5,852,925.

2. **Reduced-on-F_q^5 encoding actually fed to F4:** six scalar component
   *functions* on F_q^5 represented as polynomials of degree <q in each e_i
   (≤q^5 monomials/component), plus the five field equations `e_i^q-e_i=0`.
   This is the same exact F_q encoding used by the prior direct reduced-x F4
   probe in `m5_ext6_toy.py`. At q=3: terms/component `[159,153,173,167,168,167]`,
   total **987** (vs direct reduced-x total 800), max total degree **10**
   (direct also 10), 11 equations, 5 variables. At q=5: terms/component
   `[2457,2433,2438,2487,2421,2475]`, total **14,711** (direct 14,782), max
   total degree **16** (direct 20). **Important:** obtaining this reduced
   representation already requires evaluating the function on all q^5 e-points
   (Θ(q^5) input work); it is an exact algebraic check, not a q^{o(1)} solver.

3. **Non-split artifacts.** The six scalar equations plus field equations need
   not cut out only split g_e. Control q=3, x_R=327: all F_3 e-zeros = 2,
   split = 0, non-split = 2:
   `e=(0,1,2,1,1)` with factor degrees `[1,1,3]`, and
   `e=(1,1,1,0,2)` with `[1,4]`. F4 qdim counts these algebraic artifacts;
   a splitting filter `g_e | (Z^q-Z)^5` (or factoring g_e) is required for
   factor-base relations. On the main q=3 x_R=552 target and q=5 x_R=8513 target
   all e-zeros happened to be split (3 and 1 respectively).

4. **Remainder constraints tested.**
   - Squarefree `g | (Z^q-Z)` (`L_S=Z^q-Z`): **wrong** for the toy explicitly.
     At q=3, deg(Z^3-Z)=3<5 so the remainder is just `Z^3-Z` with nonzero
     constant coefficients → unit ideal, **0 solutions**; it kills all
     repeated-x relations (C(3,5)=0). At q=5 it gives linear equations selecting
     only the 1 distinct 5-subset, missing 125/126 multiset orbits.
   - Multiplicity-correct `g | (Z^q-Z)^5`: equivalent to all roots in F_q with
     multiplicities. q=3: 5 equations, terms `[35,56,64,62,41]` (sum 258),
     max degree **11**; solution set on F_3^5 = exactly the **21** split e-values.
     q=5: 5 equations, terms `[55,81,91,83,57]` (sum 367), max degree **21**;
     solution set on F_5^5 = exactly the **126** split e-values. It is exact
     but high-degree/dense; adding it to the F4 system was not attempted and
     would increase elimination cost rather than reduce it.

## 3. Sparse F4 measurements at q=3

Same target x_R=552, same sparse F4 (`f4_chain_scaling_toy.f4_solve`), same
machine/run. Both systems use reduced-on-F_q^5 polynomials + 5 field equations.

| run | eqs / vars | terms total | F4 qdim | basis | rows | maxcols | maxrowterms | maxstepdeg | maxLMdeg | time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **sym e-system** | 11 / 5 | 987 | **3** | 245 | 1818 | 974 | 345 | 10 | 2 | **40.28 s** |
| direct x-system | 11 / 5 | 800 | **45** | 113 | 660 | 1101 | 410 | 10 | 4 | **10.36 s** |
| prior orbit truth | — | — | 3 orbit zeros | — | — | — | — | — | — | 1.23 ms |
| prior direct truth | — | — | 45 ordered zeros | — | — | — | — | — | — | 8.27 ms |

Sym F4 steps `(d,pairs,rows,cols,new,basis)`:
`(10,25,50,642,25,36), (8,50,100,896,50,86), (7,150,300,745,150,236),
(3,45,90,56,9,245), (2,15,30,21,0,245), (3,30,60,40,0,245),
(4,130,260,123,0,245), (5,175,350,244,0,245), (6,175,350,445,0,245),
(7,42,84,565,0,245), (8,47,94,950,0,245), (9,25,50,974,0,245)`;
final standard monomial profile `[1,2,0]` (dimension 3). Direct steps end with
qdim 45, standard profile from ordered zeros.

Interpretation: symmetrization reduces qdim from 45 to 3 (the expected S5
quotient, 15x here because all 3 orbits have nontrivial stabilizers) and
slightly reduces maxcols (974 vs 1101, 12%) and max row terms (345 vs 410),
**but** the reduced e-polynomials are denser (987 vs 800 total terms), the
F4 basis grows 2.2x (245 vs 113), rows 2.8x (1818 vs 660), and time is 3.9x
slower (40.28 s vs 10.36 s; 33–43 s variance across runs, still above direct).
The toy sparse F4 does not exploit the quotient dimension because most basis
growth occurs in the dense early degree-10/8/7 layers before the field
equations trim to the 3 actual points. Thus **no F4 cost win over the direct
reduced x-system; and no win over truth/orbit/MITM** at this toy size.

## 4. q=5 bounded measurements and obstruction

- Exact sym function: 3125 e-tuples evaluated in **2.777 s** (orbit solver for
  126 split reps: 3.34 ms; direct x truth 54.72 ms).
- Reduced sym polys: terms total 14,711, max degree 16 (vs direct 14,782, deg 20).
- First exact F4 degree step (initial basis reduced, F4 pair/chain selection,
  no Gaussian elimination):
  - sym: initial terms `[2457,2448,2459,2442,2421,2472,2,2,2,2,2]` (last five are
    field equations), first step degree **17**, pairs **24**, rows **48**,
    columns **6021**, max row terms **2472**.
  - direct: first step degree **18**, pairs **10**, rows **20**, columns **5969**,
    max row terms **2659**.
- Full q=5 F4 was not run inside the <90 s capture. An auxiliary bounded probe
  (`time_limit=15 s`, run outside the capture because `f4_solve` checks the
  limit only between degree steps) returned after **544.9 s** with
  `timeout=True`, basis=110, total rows=270, maxcols=10025, maxrowterms=4794,
  maxstepdeg=18, maxLMdeg=16, qdim=None. Its completed steps were
  `(d=17,pairs=24,rows=48,cols=6021,new=24,basis=35,t=5.12s)` and
  `(d=18,pairs=111,rows=222,cols=10025,new=75,basis=110,t=544.86s)`.
  The prior direct reduced q=5 F4 timed out at 23.9 s (basis 29, rows 36,
  maxcols 13308, maxLMdeg 17). The 48×6021 / 222×10025 dense-row steps are the
  concrete q=5 toy obstruction.

## 5. Standard vs new; what would refute

**Standard:** Joux–Vitse symmetrized S6 / elementary symmetric variables, Weil
descent, overdetermined reduced arity m=5, generic F4/Macaulay elimination,
sparse LA, subfield-x factor base, MITM 3+2 reference.

**New to this toy only:** splitting-field evaluation of S6~ on all F_q^5 e
values (quadratic/quintic extensions over F_{q^6}), exact reduced-e F4
comparison and validation, non-split/remainder controls, measured q=3 F4
stats/timings and q=5 first-step obstruction. Nothing here transfers to
prime-field ECDLP; the subfield F_q ⊂ F_{q^6} is essential.

**Obstruction summary.** Symmetrization is exact and lowers the quotient
dimension and raw degree (80→16) / raw support (69.8x), but: (i) the raw
degree-16 six-component system is still far beyond the toy F4 (~20,349
monomials/component, generic ~230,300 columns); (ii) the exact reduced-on-F_q^5
encoding used here already costs Θ(q^5) evaluations and yields dense
degree-≤2q-ish polynomials where F4 at q=3 is 3.9x slower than direct reduced-x
F4; (iii) q=5 first-step matrices are 48×6021 and next step 222×10025, and
full F4 exceeds budget;
(iv) six scalar equations + field equations retain non-split algebraic
artifacts, while the exact split-multiplicity remainder has degree 11/21 and
the squarefree remainder is simply wrong for repeated-x-dominated toy factor
bases; (v) all exact truth/orbit/MITM baselines at q=3,5 are milliseconds.

**What would refute the negative practical conclusion:** an exact solver for
this sym e-system whose measured per-attempt cost is q^{o(1)} (or beats
MITM/truth with margin and scales to q=7,11,17) **without** first enumerating
the q^5 e-table, for example:
1. F4/F5 or a sparse elimination template on the **raw** degree-16 six-component
   sym system whose actual basis/rows/maxcols stay far below the 230,300-column
   Frobenius estimate (exploiting overdetermination/Frobenius structure), or a
   compact direct way to build its coefficients without a 20k-column solve;
2. a splitting-aware low-degree remainder/encoding (better than degree-11/21
   `(Z^q-Z)^5`) or a cheap obstruction certificate in x_R coordinates that
   rejects failed targets in q^{o(1)} and does not count non-split artifacts;
3. a symmetrized system where F4 basis/rows/time are consistently below the
   direct reduced x-system across targets and remain bounded at q=5 and beyond,
   rather than the q=3 regression measured here.
Conversely, scaling consistent with dense q^5 reduced inputs, growing basis/rows
and first-step matrices like 48×6021 / 222×10025 at q=5, or raw Macaulay growth matching the
degree-16 estimates supports this obstruction.

**Audit-style limitations.** Single toy curve per q (CURVES in
`m5_ext6_toy.py`), one reachable target at q=3 (x_R=552) and one at q=5
(x_R=8513), one non-split control at q=3 (x_R=327); F4 q=3 timings vary with
machine load (33–43 s sym, 9.8–11.0 s direct); raw degree-16 coefficients were
not constructed; chain m=5 and raw direct stats are prior counts, not new runs;
the 544.9 s q=5 probe was a separate auxiliary run, not part of the 56 s final
script; no distributed/parallel or compiled algebra system was used; toy Python
sparse F4 performance is not a production benchmark.

## Audit note (`M5_SYMMETRIZED_F4_AUDIT.md`)

PASS WITH CORRECTIONS; all numeric/technical facts verified (profiles
21/222,126/2999; split validation21/21,126/126; interpolation0/243; ordered
zero45,q5 ordered120; xR327 non-split profiles; remainder controls; full q3 F4
table rerun sym35.86s/direct9.02s identical stats; q5 counts/first-step/timeout/
aux probe/Froberg230300 cols vs278256 rows). Corrections:
- Symmetrized summation polynomials attribution Faugere-Huot-Joux-Renault-Vitse
  EUROCRYPT2014, not Joux-Vitse.
- "generic Frobenius estimate" -> Froberg/Hilbert-series.
- "degree-<=2q-ish" -> <=5(q-1) (observed10,16).
- "hundreds to thousands slower" understates actual thousands-tens thousands.
- q5 reduced-polys time 0.039s vs captured0.0424s.
Scope/family-specific/no-prime-field/no-O(n^(1/3)) verified.
