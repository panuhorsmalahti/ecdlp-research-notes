# m=5 decomposition over a degree-6 extension field F_{q^6} (toy)

**Files:** `m5_ext6_toy.py`, `m5_ext6_output.txt`, and this note. **Existing files were not
modified.** This is a **family-specific** extension-field toy (needs the subfield
F_q ⊂ F_{q^6}); it makes **no claim about prime-field ECDLP** or a practical
O(n^{1/3}) attack on P-256/secp256k1/Curve25519 etc.

## 1. Question and setup

Existing `ext6_index_calculus_toy.py` implemented m=2 end-to-end over
E(F_{q^d}) and only monomial statistics for the balanced chain m=d=6. Here we
test the missing intermediate arity **m=5 = d-1** for generic
E: y^2 = x^3 + A x + B over F_{q^6} (A,B not in F_q, prime order n≈q^6),
factor base = points with x∈F_q (x-orbits B_x, |F|=2B_x). A relation is
R=P_1+…+P_5 with x_i=x(P_i)∈F_q, equivalently the Semaev equation
S_6(x_1,…,x_5,x_R)=0 in F_{q^6}. Writing an element of F_{q^6} in an F_q-basis
gives **6 scalar F_q-equations in 5 scalar unknowns** (overdetermined by 1).

- Heuristic yield per random target: p_5 ≈ (2B_x)^5/(5! q^6); for B_x~q/2,
  p_5≈1/(120q); for B_x=q, p_5≈4/(15q).
- Need B_x+1 relations (B_x canonical x-orbit logs + α), so relation attempts
  scale as q^2. If each attempt costs q^{o(1)} F_q-operations, plain relation
  collection is q^{2+o(1)}=n^{1/3+o(1)}; LA with B_x~q is sparse Wiedemann
  q^2 (toy dense Gaussian B_x^3, negligible at q≤5). The open question here is
  whether a concrete solver/early-rejection method approaches q^{o(1)} per
  attempt.

The two fixed tiny curves (found by the ext6 prime-order curve search; search
cost is included in the accounting) are:

| q | modpoly | A | B | n | B_x | x-values | curve search |
|---:|---|---:|---:|---:|---:|---|---|
| 3 | [1,0,2,2,0,1,1] | 250 | 669 | 757 | 3 | {0,1,2} | 55 tries, 0.08 s |
| 5 | [3,4,1,3,1,1,1] | 7903 | 12750 | 15619 | 5 | {0,1,2,3,4} | 317 tries, 23.04 s |

On both curves every x∈F_q is a valid factor-base x (B_x=q, |F|=2q), so no
extra factor-base filter is hidden in the m=5 system. F_{q^6} arithmetic uses
log/exp tables (O(q^6) memory; measured peak 133.8 KB at q=3 and 3169.5 KB at
q=5, non-scalable toy representation).

## 2. Exact S_6 evaluator and validation

`m5_ext6_toy.py` evaluates S_6 numerically over F_{q^6} by nested resultants:

- f_3(a,b,y) is quadratic in y;
- f_4(a,b,c,z)=Res_y(f_3(a,b,y), f_3(c,z,y)) is quartic in z, computed as a
  univariate polynomial over F_{q^6};
- S_6(x_1,…,x_5,x_R)=Res_z(f_4(x_1,x_2,x_3,z), f_4(x_4,x_5,x_R,z)).

Validation (both q=3 and q=5): resultant by Euclidean recurrence matches a
Sylvester determinant 30/30 random tests; S_6(x_1,…,x_5,x_R)=0 for 16/16 random
factor-base 5-sums with x_R=x(sum), and ≠0 for 16/16 random wrong x_R.

## 3. Representation and obstruction stats (m=5, d=6)

### Direct descended S_6 system
- 6 scalar F_q equations in 5 F_q variables x_1..x_5; degree ≤16 per variable,
  total degree ≤80.
- Dense support upper bound: 17^5 = **1,419,857** monomials per component;
  6 components = **8,519,142** F_q coefficients. (S_4 is dense 5^3=125;
  the bound uses the degree-16-per-variable support.)
- Homogeneous Macaulay matrix at total degree 80 (5 variables):
  C(84,4)=**1,929,501** columns; the initial 6 rows alone have ~**11,577,006**
  entries. Affine degree≤80 monomial count C(85,5)=32,801,517.

### Auxiliary-variable S_3 chain (m=5)
Variables: x_1..x_5 (5 scalar) plus s_2,s_3,s_4 each 6 F_q coordinates (18) =
**23 scalar variables**. Equations: S_3(x_1,x_2,s_2), S_3(s_2,x_3,s_3),
S_3(s_3,x_4,s_4), S_3(s4,x_5,x_R), each a field element equation = 6 scalar
equations, total **24 scalar F_q equations, degree ≤4**, overdetermined by 1.

Exact sparse monomial counts at q=3 (random generic A,B; 0.033 s to compute):

| chain equation | active scalar vars | eqs | max terms/component | sum terms | union monomials | maxdeg |
|---|---:|---:|---:|---:|---:|---:|
| S_3(x1,x2,s2) | 8 | 6 | 45 | 232 | 98 | 4 |
| S_3(s2,x3,s3) | 13 | 6 | 481 | 2286 | 833 | 4 |
| S_3(s3,x4,s4) | 13 | 6 | 481 | 2286 | 833 | 4 |
| S_3(s4,x5,xR) | 7 | 6 | 57 | 297 | 84 | 4 |
| **all 24** | | **24** | **481** | **5101** | **1827** | **4** |

(The previous ext6 fixed-coefficient interior probe reported max 462 terms with
the same union 833; in characteristic 3, term support depends on cancellation
in the numeric coefficients of A,B.)

Homogeneous Macaulay column counts for nv=23, degree-4 equations:

| degree D | columns C(23+D-1,D) |
|---:|---:|
| 4 | 14,950 |
| 8 | 5,852,925 |
| 12 | 548,354,040 |

Compare balanced m=6 chain (30 vars, 30 degree-4 equations, prior ext6 toy):
D=4 **40,920** columns; D=8 **38,608,020** columns. Thus m=5 is ~6.60x smaller
at degree 8 than balanced m=6 (2.74x is the D=4 ratio), but still millions of columns; its direct
descended system has degree 80 and ~1.93M degree-80 columns.

### Reduced-on-F_q^5 exact system and F4 probe
Over F_q every x_i satisfies x_i^q=x_i, so each scalar component can be reduced
modulo x_i^q-x_i. This makes an exact equivalent system of 11 equations in 5
variables (6 components degree≤q-1 per variable, plus 5 field equations
x_i^q-x_i=0). However, the dense truth-table construction has 6q^5 scalar
entries (Theta(q^5) values/cost); reduced polynomials themselves can be sparse
(for q=3 per-component terms are 96-177, below q^5=243). This is not a
universal coefficient lower bound for every reduced representation.

For a reachable target (seed fixed):

| q | component nonzero terms | sum terms | max total deg | truth-table build | F4 result |
|---:|---|---:|---:|---:|---|
| 3 | 161,177,148,112,96,106 | 800 | 10 | 0.007 s | 15.06 s, basis 113, rows 660, max_cols 1101, max_LM_deg 4, qdim **45** = truth 45 |
| 5 | 2585,2507,2604,2579,2524,2574 | 15373 | 20 | 0.144 s | **timeout** at 23.93 s (time_limit 10 s); basis 29, rows 36, max_cols 13308, max_LM_deg 17, qdim=None |

So sparse F4 on the exact reduced descended system confirms correctness at q=3
(qdim = ordered solution count) but is already ~1500-2200x slower than the truth
table at q=3 and fails at q=5; it is not a route to a large-q solver.

## 4. End-to-end m=5 toy measurements

Two exact m=5 solvers were run on the same random target walks (same seeds,
same Q=αG walk R_{k+1}=R_k+S with known u,v mod n):

1. **Truth-table descended solver:** per target build q^2 target-dependent
   quartic resultants, evaluate S_6 via resultant for all q^5 tuples, collect
   the zero element (all 6 scalar components zero), recover signed point sums,
   verify, and record relation rows. Includes counting of digit-stage
   early-rejection survivors (digits d_0,…,d_5 of the F_{q^6} value).
2. **Generic MITM 3+2 reference:** precompute all unordered triple sums of the
   |F|=2B_x signed factor-base points (3-sum x-hash table), then per target
   scan all unordered pairs and look up x(±R−pair) in the triple table.

| quantity | q=3 | q=5 |
|---|---:|---:|
| n, B_x, |F|, unknowns cols | 757, 3, 6, 4 | 15619, 5, 10, 6 |
| truth solver attempts / successful attempts / failed | 11 / 4 / 7 | 75 / 6 / 69 |
| distinct signed relations (verified) | 8 | 9 |
| ordered algebraic solutions (q^5 tuple space) | 135 | 280 |
| ordered sign witnesses / spurious / verification failures | 320 / 0 / 0 | 280 / 0 / 0 |
| tuples tested total (q^5 per attempt) | 2,673 | 234,375 |
| truth solver ms/attempt | 12.19 | 134.24 |
| Fcache precompute entries / time | 27 / 1.34 ms | 125 / 5.12 ms |
| digit-stage avg survivors per attempt | 82.73, 40.45 (pre-fix; corrected 40.73), 25.09, 13.18, 12.27, 12.27 (q^5=243) | 605.05, 125.33, 29.16, 7.68, 4.13, 3.73 (q^5=3125) |
| LA matrix / calls / rank / LA time | (8,4), 3, 4, 0.12 ms | (9,6), 2, 6, 0.13 ms |
| truth total time / solved / verified | 0.15 s / True / True | 10.21 s / True / True |
| MITM triple entries / x-keys / precompute | 47 / 22 / 0.23 ms | 195 / 90 / 1.55 ms |
| MITM pair scans per attempt / solver ms/attempt | 21 / 0.38 | 55 / 0.84 |
| MITM total scans / lookup hits / raw hits | 231 / 118 / 59 | 4,125 / 176 / 88 |
| MITM attempts / relations / LA / total / verified | 11 / 8 / rank 4 / 0.01 s / True | 75 / 9 / rank 6 / 0.19 s / True |
| BSGS baseline on same instance | 54 adds, 0.21 ms | 125 adds, 0.59 ms (alpha=34 < m=125, giant step 0; typical alpha ~190-250 adds + [m]P setup) |

Consistency: truth-table and MITM solvers give identical attempt counts,
identical distinct relation counts, identical recovered α, and both verify
[α]G=Q and α=α_true. The digit-stage survivors illustrate early rejection: at
q=5 only ~605/3125 tuples pass the first scalar component, ~125 the first two,
..., ~3.73 survive all six. However this is only a constant-factor saving (≤6
components): the resultant evaluator produces the whole F_{q^6} element at
once, and evaluating one dense component over F_q still involves the same
degree-16 support; no q-exponent change results.

Toy yield observations: at q=5, 6 of 75 targets succeeded (0.08 per attempt),
versus asymptotic formula p_5=(2B_x)^5/(120q^6)=100000/1,875,000≈0.0533. At
q=3, 4/11 succeeded (0.36), far above the asymptotic 0.0889 because |F|=6 is
tiny and repeated-point multisets/permutations dominate. Thus the q^2 attempt
scaling is only a heuristic trend; toy q=3/5 cannot confirm asymptotic slope,
and BSGS is far faster at these sizes.

## 5. Cost-model comparison (d=6, plain, no large primes)

Yield p_m≈(2B_x)^m/(m! q^6); attempts for B_x+1 relations ≈(B_x+1)/p_m.

| m | B_x | heuristic yield | pred attempts | descended vars/eqs | deg/var | total if solver q^{o(1)} |
|---:|---:|---|---:|---:|---:|---|
| 2 | q/2 | 1/(2q^4) | ~q^5 | 2 / 6 | 2 | q^5 (implemented ext6 resultant) |
| 2 | q | 2/q^4 | ~q^5/2 | 2 / 6 | 2 | q^5 |
| 5 | q/2 | 1/(120q) | ~60q^2 | 5 / 6 | 16 | q^2 (LA q^2) |
| 5 | q | 4/(15q) | ~3.75q^2 | 5 / 6 | 16 | q^2 (LA q^2) |
| 6 | q/2 | 1/720 | ~360q | 6 / 6 | 32 | q^2 (LA q^2) |
| 6 | q | 64/720 | ~11q | 6 / 6 | 32 | q^2 (LA q^2) |

Balanced m=6 has constant yield and O(q) attempts, but its system is larger
(direct degree 32/var; chain 30 vars/30 eqs degree 4, prior ext6 F4/SymPy
timeouts); m=5 trades a factor q in yield for a smaller overdetermined system
(5 vars, 6 eqs; chain 23 vars/24 eqs). With a q^{o(1)} solver both m=5 and m=6
reach plain q^2 = n^{1/3} (LA q^2; double-large-prime variant would rebalance,
not implemented).

What the implemented toy solvers actually cost asymptotically (all worse than
the missing q^{o(1)} solver):

- Truth-table descended evaluator: q^5 resultants/attempt; with ~q^2 attempts
  relation collection ~q^7 (and memory/input Θ(q^5)).
- MITM 3+2: q^3 precomputation/memory, q^2 pair scans/attempt; with ~q^2
  attempts total ~q^4 (still worse than generic BSGS q^3, and far worse than
  the q^2 target). A full 5-sum hash table costs q^5 precompute/memory and O(1)
  query, total ~q^5.
- Neither is an algebraic q^{o(1)} decomposition solver; the toy's per-attempt
  ~O(1) field updates are only for these small fixed tables.

Full cost accounting (per instance): curve search/one-time preprocessing
(q=3 0.08 s; q=5 23.04 s, 317 prime-curve trials), field table memory
(133.8 KB / 3169.5 KB), Fcache O(q^3) (27/125 entries), truth table O(q^5)
(implicitly 243/3125 resultants per attempt), MITM triple table O(q^3)
(47/195 entries), relation attempts as above, LA O(B_x^2) storage / dense
B_x^3 time at toy (B_x≤5; scalable version would need sparse Wiedemann q^2
with B_x~q, memory O(B_x)), and no separate individual-log descent phase was
implemented—the toy solves one target Q directly as the α column of the same
linear system, so per-target cost is dominated by relation collection plus LA.

## 6. Standard literature vs original toy implementation

**Standard / literature ingredients:**
- Gaudry-Diem index calculus over extension fields, Semaev summation
  polynomial S_6, Weil descent to F_q, factor base x∈F_q, prime-order generic
  curve search, random-walk relations with known (u,v), dense/sparse linear
  algebra.
- Reduced arity **m=d-1=5** overdetermined system is the known Joux-Vitse
  suggestion ("one factor base point less than suggested by Gaudry"; see
  Gorla-Massierer 2014, Remark 3.3), trading yield factor q^{-1} for a smaller
  polynomial system.
- Symmetrized summation polynomials in elementary symmetric variables are
  Joux-Vitse 2014; not implemented here beyond noting that the prime-field
  symmetrized toy found dense remainder constraints and only constant/additive
  degree changes. Generic F4/Groebner solving and the double-large-prime
  q^{2-2/d} variant are standard as well; the latter is not implemented here.

**Original to this toy only:**
- The explicit nested-resultant evaluator for S_6 over F_{q^6}, the fixed
  q=3/q=5 curve choices and all measurements.
- The exact reduced-on-F_q^5 truth-table representation modulo x_i^q-x_i, the
  digit-stage early-rejection survivor counts, and the MITM 3+2 reference
  implementation.
- No new asymptotic algorithm or fast early-rejection criterion was found:
  digit-stage rejection is at most a constant factor 6 (and cannot be exploited
  without a cheaper single-component evaluator), and MITM/truth tables are
  generic memory-time baselines. No claim of prime-field O(n^{1/3}) or practical
  extension-field break is made.

## 7. Verdict, obstruction, and what would refute it

**Verdict:** m=5 over F_{q^6} is mathematically validated end-to-end at q=3 and
q=5 (exact S_6 evaluation, overdetermined 6x5 descended system, verified
relations, LA, verified DLP). Its yield/attempt scaling matches the expected
rare-decomposition factor 1/q (attempts ~q^2 asymptotically), and its system is
substantially smaller than balanced m=6 (5 variables / direct degree 16 vs 6
variables / degree 32; chain 23 vars/24 eqs vs 30/30). However, **no practical
specialized solver approaching q^{o(1)} per attempt was obtained**. The
obstruction is the elimination size:
- direct descended: 6 equations of total degree 80 in 5 vars, dense bound
  17^5=1.42M monomials/component, degree-80 Macaulay matrix already 1.93M
  columns (~11.6M entries in 6 rows);
- chain: 23 vars/24 degree-4 equations, homogeneous Macaulay columns 14,950 at
  D=4, 5,852,925 at D=8, 548M at D=12; F4 on the reduced q=3 system takes 15 s
  and q=5 times out (>23 s, basis 29, max_cols 13308);
- the dense reduced-on-F_q^5 truth-table construction has Theta(q^5) scalar
  entries/cost, already worse than MITM/BSGS for the target scale (not a
  universal coefficient lower bound for sparse reduced polynomials).

**What would refute this negative conclusion:** construct an exact solver for
this m=5 descended/chain system with measured per-target cost C_5(q)=q^{o(1)}
(or even C_5(q)=q^c with c<1, so total q^{2+c}<q^3 beats generic BSGS) at
larger q (e.g. q=7,11,17, d=6) without enumerating the q^5 truth table or the
factor base, with modest constants and memory. Promising specific tests:
1. a sparse F4/F5 or resultant-tower/elimination-template solver exploiting the
   overdetermination (unit ideal for almost all random targets) and symmetry,
   with degree-of-regularity/Macaulay growth far below the chain bounds above;
2. a cheap algebraic early-rejection certificate that proves the 6th equation
   inconsistent after evaluating only a low-degree subset/pair of components
   (substantially cheaper than degree-80 elimination);
3. a certified elimination template over F_q(x_R) whose preprocessing and
   per-target specialization are both polynomial in q with small degree;
4. an m=5 solver with preprocessing O(q^a) and per-target O(q^b) satisfying
   q^a+q^{2+b} < q^3 (strictly better than generic BSGS), or q^{2+o(1)} for the
   plain n^{1/3+o(1)} target.
No such solver or certificate exists in this toy; the measured data are
consistent with the existing literature barrier that balanced/reduced-arity
Semaev systems are algebraically small in degree but practically huge in
constant and Macaulay dimension for d=6.

## Audit note (`M5_EXT6_AUDIT.md`)

Independent audit passed the core math, fixtures, end-to-end runs, MITM
reference, stats, and family-specific scope. Corrections applied above:
degree-8 ratio 6.60x (2.74x at D=4); sparse Wiedemann wording; dense truth-table
cost qualification (not universal sparse-polynomial coefficient bound);
BSGS q=5 hit at giant step 0 for alpha=34 and typical cost caveat; ~1500-2200x
F4 slowdown range; timing snapshots exclude the separate 23.04s curve search
which is disclosed. Audit noted no blocking error or hidden prime-field claim.


## Superseding correction

The q=3 stage-1 survivor count `40.45` was from the old evaluator bug; corrected
value is `40.73` (sum 445->448) per M5_SYMMETRIZED_AUDIT. Aggregate relation/
MITM/attempt counts and recovered alpha are unchanged.
