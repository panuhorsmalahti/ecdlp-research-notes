# Integer augmentation using short kernel moves (Priority 6)

**Date:** 16 December 2026  
**Scope:** Priority 6 of `CODEX_NEXT_IDEAS_6.md` ("Integer augmentation using
short kernel moves") and the accounting standard in its Sec. 3; relates to
`RESEARCH_LOG.md` through Sec. 195.  
**Deliverables (only these files were created; no existing file was modified):**

- `INTEGER_AUGMENTATION_OPTION.md` (this report)
- `integer_augmentation_toy.py`
- `integer_augmentation_output.txt`

**Exact capture command:**
`cmd /c "python integer_augmentation_toy.py > integer_augmentation_output.txt"`
(Python 3.13.14, pure standard library, deterministic seed `20261216`, exact
Python integers, no floating point).  
**Runtime:** final run internal `RUNTIME_INTERNAL_SEC=24.870`, measured wall
`25.2 s` (another run 22.1 s; under the 2 minute limit). Determinism was
checked by a second run: all 864 non-timing lines were identical.  
**Self-test:** the exact breakpoint step-size optimizer was verified against
brute force on 300 tiny random boxes with 0 mismatches; every enumerated move
(1,898 oriented entries) satisfies `A g = 0` and appears in +/- pairs; the
nonnegative box-slack equations were verified on all 504 starts.

**Verdict: negative / stopping rule triggered within the tested finite scope.**
Exact tiny Graver bases exist and augment correctly when complete, and planted
network-flow positive controls behave exactly as the theory predicts. However,
for arithmetic gadgets the number of conformally minimal moves grows quickly
with the size/l1 cutoff, short moves produce numerous non-global local minima
and can fail to connect the fibre/global optima, and constant modular
multiplication has certified Graver elements whose coefficient magnitude grows
as `3*2^{k-1}` while move selection is target-fibre/structure dependent. Exact
move generation already scans an exponential candidate set in tiny toys; no
compact implicit generator that finds improving moves without embedded search
is exhibited. No `O(n^(1/3))` or ECDLP claim is made.

---

## 1. Formalization

### 1.1 Bounded integer arithmetic system

For a target `Q` we encode exact arithmetic constraints as

\[
A z = b_Q,\qquad l \le z \le u,\qquad z\in\mathbb Z^N,
\]

with `A` an integer `m x N` matrix, `b_Q in Z^m`, and `z` containing binary
input/state bits, carry variables, quotient variables, and gate variables.
Target pins are box bounds (`l_i = u_i = t_i`). The fibre over `b_Q` is

\[
F_Q=\{z\in\mathbb Z^N : A z=b_Q\}=z^0+\ker_{\mathbb Z}(A)
\]

for any one integer solution `z^0` (such as a forward arithmetic evaluation).

The exact encodings used in the toy are:

- **Ripple-carry addition** (`ADD1`, `ADD2`, `ADD3`): bits `a_i,b_i,s_i` and
  carries `c_i in {0,1}` with `a_i+b_i+c_{i-1}-s_i-2c_i=0` (`c_{-1}=0`);
  `m=k`, `N=4k`. Targets pin the sum bits and final carry.
- **Tiny gate encodings** (`GATE_EQ`, `GATE_INEQ`): 1-bit half-adder/AND
  `a+b=x+2p` (`x=a XOR b`, `p=a AND b`) with 4 binary variables and one
  equality; and the same AND via three linear inequalities with three
  nonnegative slack variables (`p-a+s1=0`, `p-b+s2=0`, `a+b-p+s3=1`,
  `m=3`, `N=6`). Both have the same projected valid assignments.
- **Short multiplication** (`MUL2`): 2-bit x 2-bit -> 4-bit product. Four
  half-adder gate equations `a_i+b_j-x_ij-2p_ij=0` introduce XOR/AND gate
  variables `x_ij,p_ij`; four column-carry equations use output bits `r_0..r_3`
  and carries `c_1,c_2,c_3`. `m=8`, `N=19`, all variables binary; target pins
  the four product bits.
- **Multiplication + reduction** (`MULRED2`): 2-bit x 2-bit mod 5, the same
  four gate equations plus one weighted reduction equation
  `p00+2p01+2p10+4p11-5q-r=0` with bounded quotient `q in [0,1]` and
  remainder `r in [0,4]`; `m=5`, `N=14`; target pins `r=1`.
- **Constant modular multiplication** (`CMUL_k2..k5`): `3*x mod 5` for a
  k-bit `x`, single row
  `3*2^0 x_0+...+3*2^{k-1}x_{k-1}-5q-r=0` with `q` bounded by
  `floor(3(2^k-1)/5)`, `r in [0,4]`, target `r=1`; `m=1`, `N=k+2`.
- **Tiny scalar circuit** (`SCALAR_b2_n3`, `SCALAR_b3_n7`,
  `SCALAR_b3_n7_g5`, `SCALAR_b4_n11`): double-and-add on the cyclic group
  `Z_n`, state `s_{i+1}=2s_i+g k_i-n q_i`, `s_0=0`, `g=1` (or `g=5`), scalar
  bits `k_i in {0,1}`, bounded states `s_i in [0,n-1]`, bounded quotients
  `q_i in [0,floor((2(n-1)+g)/n)]`, final state pinned to target; `m=b`,
  `N=3b`. This is a cyclic-group index encoding, not bit-level field arithmetic.
- **Planted network-flow positive controls** (`NET4`, `NET5`): node-arc
  incidence matrices (entries `+1,-1`, `Delta=1`) with arc capacities and a
  planted feasible flow `f*`, `b_Q = A f*`.
- **Random negative controls** (`RAND_M2_N6`, `RAND_M3_N6`, `RAND_CIRC`):
  seeded random integer matrices (entries in `[-2,2]` or `[-1,0,1]`, or three
  random arithmetic-style rows with a shuffle of `(1,1,-1,-2)`), bounds
  `[0,2]^N`, planted feasible point.

### 1.2 Nonnegative slack initialization and violation minimization

For the full equality + box system, nonnegative slacks can be introduced as

\[
A z + s^+ - s^- = b_Q,
\]
\[
z_i - p_i + a_i = l_i,\qquad z_i + q_i - b_i = u_i
\quad (p_i,a_i,q_i,b_i\ge 0),
\]

with objective `1^T(s^+ + s^-) + sum_i (a_i + b_i)`. Given any integer point
`z`, setting

\[
s^+=(b_Q-Az)_+,\ s^-=(Az-b_Q)_+,\quad
p_i=\max(0,z_i-l_i),\ a_i=\max(0,l_i-z_i),
\]
\[
q_i=\max(0,u_i-z_i),\ b_i=\max(0,z_i-u_i)
\]

makes all slacks nonnegative and gives objective value

\[
V(z)=\sum_i \bigl[\max(0,l_i-z_i)+\max(0,z_i-u_i)\bigr],
\]

the total box violation (zero iff the bounded system is feasible). In the toy
all starts are already in the fibre `A z = b_Q` (forward arithmetic tables
with wrong targets or perturbations by kernel moves), so `s^+=s^-=0`; the
script verifies the box-slack equalities and `sum(a_i+b_i)=V(z)` on all 504
starts. `V` is separable convex and integer valued. If no bounded point
exists, `V* = min_{F_Q} V > 0`; this is tested in `ADD1_UNSAT` (`V*=1`).

### 1.3 Kernel moves, Graver basis, augmentation, local minima

A **kernel move** is `g in L = ker_Z(A) = {g in Z^N : A g=0}`. The
**conformal order** is `g <=_c h` iff `g_i h_i >= 0` and `|g_i| <= |h_i|` for
all `i`. The **Graver basis** `G(A)` is the finite set of nonzero conformally
minimal elements of `L`; it is centrally symmetric (`g in G` iff `-g in G`).

A move `g` applied at `z` with integer step `alpha >= 1` gives
`z' = z + alpha g`, which stays in the same fibre `F_Q` and changes violation
by `V(z+alpha g)-V(z)`. A **local minimum for a move set `M`** is a point
`z in F_Q` with no `g in M`, `alpha>=1` such that `V(z+alpha g)<V(z)`.
For the full Graver basis `G(A)`, separable-convex Graver augmentation is
exact: if `V(z)` is not globally minimal there is `g in G(A)` and `alpha=1`
with `V(z+g)<V(z)` (a conformal decomposition of `z'-z` plus discrete
convexity), so no non-global local minima exist. We test support-restricted
sets `M_s = {g in enumerated G(A) : support(g) <= s}`; these are the "short"
moves whose local minima and fibre connectivity are measured.

The script uses greedy augmentation: at each step it scans all allowed moves
and all exact breakpoint step sizes, picks the move/step minimizing `V`
(tie-break: smaller l1, support, coefficient, vector), and stops when no move
improves `V`. Since the step optimizer is exact, "stuck" means no improving
move exists in the tested move set, not a step-size artifact.

### 1.4 Distinction from LP and complementarity pivots

- **LP pivots** (simplex basis exchanges, interior-point steps) work on the
  continuous relaxation, moving along rational edge directions / continuous
  rays and changing bases or active sets. They do not preserve `z in Z^N` or
  the lattice fibre `z + ker_Z(A)`, and fractional vertices can be optimal in
  the relaxation (as documented in the earlier integral-formulation and
  complementarity studies).
- **Complementarity pivots** (Lemke, principal pivoting) act on an LCP
  `w=Mz+q`, `z,w>=0`, `z_iw_i=0`, selecting active sets and relying on matrix
  classes (P-matrix, positive definite, monotone, etc.). The earlier Priority-9
  study found all tested gadget matrices fail those classes and Lemke
  terminates trivially or on a ray.
- **Integer augmentation** works directly with the integer kernel lattice
  `ker_Z(A)`, its conformal partial order, and an integral separable-convex
  objective. Exactness with `G(A)` is a lattice-convex theorem, independent of
  LP integrality or P-matrix/pivot structure. `GATE_INEQ` uses linear
  inequalities and nonnegative slacks, but the moves are still integral
  `g in ker_Z(A)` steps, not continuous pivots; the toy computes no LP vertices
  or complementarity pivots.

### 1.5 Target changes and encoding choices

- Pinning a different target changes only `l,u` (the fibre/objective), **not**
  `A`, `ker_Z(A)`, or `G(A)`. Thus `C_M` (move generation) is target-independent
  while `C_S`/connectivity/local minima are fibre-dependent.
- `GATE_EQ` and `GATE_INEQ` encode the same projected AND gate with different
  variable/row counts; `ADD1` and `GATE_EQ` share the identical row
  `[1,1,-1,-2]` and certified Graver basis but have different target pins
  (`ADD1` has 2 bounded solutions, `GATE_EQ` 3, `GATE_INEQ` 3 with slacks).
- Changing the scalar circuit generator (`SCALAR_b3_n7` with `g=1` vs
  `SCALAR_b3_n7_g5` with `g=5`) changes `A` and the Graver basis on the same
  `(b,n,target)` size: at common cutoff `l1<=4`, 10 vs 2 oriented moves; at
  per-fixture cutoff `l1<=8`, 88 vs 44 oriented moves and different
  augmentation success (24/24 vs 18/24, cutoff-limited).
- `CMUL_k` at fixed matrix family changes target-fibre size (`r=1`: 1,2,3,6
  bounded solutions for `k=2..5`) and Graver cutoff counts; the certified
  large-coefficient family below also directly changes the output coordinate
  `r`.

---

## 2. Exact Graver enumeration and limits

`integer_augmentation_toy.py` computes exact conformally minimal moves as
follows. For `L` it enumerates every nonzero integer vector `g in Z^N` with
`||g||_1 <= L` by support subsets, positive compositions and signs, retains
`A g=0`, sorts by `l1`, and keeps a vector iff no previously kept minimal
vector is conformally smaller. Any conformal dominator has strictly smaller
`l1`, so the result is **exactly** the set of Graver elements with `l1 <= L`.
It is the full `G(A)` only if `L` reaches a valid universal bound. The script
uses the classical bound

\[
\|g\|_1 \le (2m\Delta+1)^m,\qquad
\Delta=\max_{i,j}|a_{ij}|
\]

(which equals `2*Delta+1` for `m=1`, certifying `ADD1`/`GATE_EQ` with `L=5`
and `CMUL_k2`/`CMUL_k3` with `L=13/25`). For network-flow incidence matrices
(totally unimodular), the Graver basis is exactly the simple-cycle
circulations with coefficients `+/-1` and support/l1 at most the number of
nodes; `NET4`/`NET5` are certified complete by this theorem. All other rows
are labelled **PARTIAL** with the cutoff `L` and universal bound printed.
No absence of moves above `L` is inferred. Enumeration cost is explicit (the
candidate counts are printed); no matrix is larger than `8 x 19`, and the
largest single enumerations were 5,064,792 candidates (`MUL2`, `L=6`),
4,673,344 (`SCALAR_b4_n11`, `L=8`), 3,800,304 (`MULRED2`, `L=7`) and
2,908,410 (`CMUL_k3`, `L=25`). Per-fixture candidate-scan totals sum to
18,870,794 with shared cached matrices counted repeatedly.

---

## 3. Verified results

### 3.1 Fixture sizes and Graver statistics

All 21 fixtures have forward/planted table points verified against `A z=b`;
bounded solutions are the table points inside `l<=z<=u`. Summary from the
output (`moves` = oriented entries, `orbits` = `moves/2`):

| fixture | category | m x N | L | complete? | orbits | max support | max coef | bounded solutions |
|---|---|---:|---:|---|---:|---:|---:|---:|
| ADD1 | ripple-carry add | 1x4 | 5 | yes | 9 | 3 | 2 | 2 |
| ADD1_UNSAT | unsat pin (V*=1) | 1x4 | 5 | yes | 9 | 3 | 2 | 0 |
| ADD2 | ripple-carry add | 2x8 | 8 | partial | 63 | 5 | 4 | 4 |
| ADD3 | ripple-carry add | 3x12 | 6 | partial | 123 | 6 | 2 | 4 |
| GATE_EQ | equality gate | 1x4 | 5 | yes | 9 | 3 | 2 | 3 |
| GATE_INEQ | inequality+slack | 3x6 | 10 | partial | 7 | 4 | 1 | 3 |
| CMUL_k2 | 3x mod 5, 2-bit | 1x4 | 13 | yes | 21 | 4 | 6 | 1 |
| CMUL_k3 | 3x mod 5, 3-bit | 1x5 | 25 | yes | 57 | 5 | 12 | 2 |
| CMUL_k4 | 3x mod 5, 4-bit | 1x6 | 9 | partial | 104 | 6 | 8 | 3 |
| CMUL_k5 | 3x mod 5, 5-bit | 1x7 | 9 | partial | 176 | 7 | 8 | 6 |
| MUL2 | 2x2 short mult | 8x19 | 6 | partial | 67 | 6 | 2 | 2 |
| MULRED2 | 2x2 mod 5 | 5x14 | 7 | partial | 84 | 7 | 5 | 3 |
| SCALAR_b2_n3 | Z3 double-add | 2x6 | 8 | partial | 34 | 6 | 4 | 2 |
| SCALAR_b3_n7 | Z7 double-add | 3x9 | 8 | partial | 44 | 6 | 7 | 1 |
| SCALAR_b3_n7_g5 | Z7, gen=5 | 3x9 | 8 | partial | 22 | 7 | 7 | 1 |
| SCALAR_b4_n11 | Z11 double-add | 4x12 | 8 | partial | 19 | 8 | 4 | 2 |
| NET4 | network flow | 4x8 | 5 | yes | 19 | 4 | 1 | 69 |
| NET5 | network flow | 5x9 | 5 | yes | 22 | 5 | 1 | 70 |
| RAND_M2_N6 | random matrix | 2x6 | 6 | partial | 22 | 5 | 3 | 5 |
| RAND_M3_N6 | random matrix | 3x6 | 6 | partial | 11 | 5 | 2 | 6 |
| RAND_CIRC | random arith rows | 3x8 | 6 | partial | 27 | 6 | 2 | 25 |

The oriented move counts are 1,898 entries in total; complete rows have
`max coef` 1-12 and short support (network controls exactly `+/-1` simple
cycles).

### 3.2 Certified exponential-coefficient family in constant modular multiplication

For `CMUL_k`, the explicit vector `g` with `g_{x_{k-1}}=1`, `g_r=3*2^{k-1}`
and all other coordinates zero lies in `ker_Z(A)`, and is conformally minimal
(any kernel vector supported on `{x_{k-1},r}` must satisfy
`g_r=3*2^{k-1}g_x`, and a singleton support is impossible because every column
of `A` is nonzero). Thus for every `k` there is a certified Graver element with

```
support = 2,   max|coef| = 3*2^{k-1},   l1 = 3*2^{k-1}+1.
```

Verified values: `k=2: 6` (l1 7, inside full L=13), `k=3: 12` (l1 13, inside
full L=25), `k=4: 24` (l1 25, outside partial L=9), `k=5: 48` (l1 49, outside
partial L=9). Hence constant modular multiplication already needs exponential
bit-length coefficients in its Graver basis, even for a single-row matrix.
The full `CMUL_k2` and `CMUL_k3` Graver bases have 42 and 114 oriented moves
respectively (max l1 11 and 17); at the common scaling cutoff `l1<=6` only
24/48/74/90 oriented moves are seen for `k=2..5`, showing that truncated
enumeration severely undercounts the move set as width grows.

### 3.3 Augmentation, bounded-support local minima, fibre connectivity

Each fixture had 24 deterministic starts (wrong-target forward points and
sampled fibre perturbations of bounded solutions; 504 starts total). Greedy
augmentation used exact breakpoint step sizes. `stuck` means no improving move
in the tested move set; for PARTIAL fixtures this is explicitly
cutoff-limited, since the full Graver basis is guaranteed by the separable
convex theorem to contain an improving move (possibly with `l1>L`).

Key verified outcomes:

- **Certified complete fixtures:** every start reached `V*` with the full
  enumerated (equals full) Graver basis:
  `ADD1` 24/24, `ADD1_UNSAT` 24/24 reaching `V*=1`, `GATE_EQ` 24/24,
  `CMUL_k2` 24/24, `CMUL_k3` 24/24, `NET4` 24/24, `NET5` 24/24.
  No stuck start occurs on any certified complete row.
- **Short supports create non-global local minima:** with `support<=2`
  moves, `CMUL_k2` succeeds only 12/24 and `CMUL_k3` 11/24 (a stuck `V=1`
  point has an enumerated escape of support 3-4); `GATE_EQ` 23/24; `NET4`
  11/24 (13 stuck, 16 components on its 69 solutions, escape support 3);
  `NET5` 0/24 (all 70 solutions isolated, escape support 3); `ADD1` 24/24.
  With `support<=3`, `GATE_INEQ` succeeds 24/24, `CMUL_k3` 23/24,
  `NET4`/`NET5` 24/24 and connected.
- **Ripple-carry width:** `ADD2` at `support<=2` or `<=3` succeeds 20/24
  (4 stuck, e.g. `V=1,2`), reaching 24/24 only at support `<=4` (full L8
  succeeds 24/24); `ADD3` succeeds 7/24 at support `<=2`, 12/24 at `<=3`,
  19/24 at `<=4` (stuck `V=1,2` requiring escape support 3-5), and 24/24 at
  full L6. Interestingly `ADD3`'s 4 bounded solutions are connected under
  even support `<=2`, while wrong-target starts are still trapped: fibre
  connectivity of the bounded solution set does not imply augmentation from
  infeasible fibre points.
- **Multiplication / reduction:** `MUL2` (all variables binary) has no
  moves with support `<=2`; support `<=3` or `<=4` succeeds 10/24 (14 stuck
  at `V=2`), full L6 succeeds 23/24 and connects the 2 bounded solutions;
  the single stuck start at `V=2` has no improving move within `L=6`, while an
  explicit kernel path to a bounded solution has support 11, l1 11
  (cutoff-limited). `MULRED2` succeeds 0/24 at support `<=2`, 14/24 at
  `<=3`, 15/24 at `<=4` (stuck `V=1`, escapes of support 5-7 visible at
  L7), and 24/24 at full L7, although its 3 bounded solutions still form 2
  components under that partial move set.
- **Scalar circuits:** `SCALAR_b3_n7` (`g=1`) succeeds 5/24 at support `<=2`,
  20/24 at `<=3`, 20/24 at `<=4`, and 24/24 at L8; `SCALAR_b4_n11` succeeds
  7/24, 21/24, 21/24 and 24/24 at L8, but its 2 bounded solutions remain in
  2 components under the L8 partial set. The generator `g=5` variant at L8
  gets only 18/24 starts to `V=0` (`stuck V=1`, explicit kernel paths of
  support 5/l1 10 and support 7/l1 14), another cutoff/encoding sensitivity.
  At `ADD1_UNSAT` the complete basis reaches `V*=1` from all 24 starts.
- **Random negative controls:** at L6, all reach 24/24 with the full
  enumerated set and connect their bounded solutions, but short supports fail
  heavily (e.g. `RAND_M2_N6` 6/24 at support `<=2`; `RAND_M3_N6` 6/24 at
  `<=2`, 13/24 at `<=3`; `RAND_CIRC` 12/24 at `<=2`, 23/24 at `<=3` with
  disconnected solutions until support `<=4`).
- **Bounded-solution connectivity table (components, C=connected, D=split):**
  `GATE_INEQ`: support<=2 3D, support<=3 1C; `CMUL_k3`: 2D,1C,1C,1C;
  `CMUL_k4`: 3D,2D,1C,1C; `CMUL_k5`: 6D,4D,1C,1C; `MUL2`: 2D,2D,2D,1C;
  `MULRED2`: 3D,3D,3D,2D; `SCALAR_b2_n3`: 2D,2D,1C,1C;
  `SCALAR_b4_n11`: 2D,2D,2D,2D; `NET4`: 16D,1C,1C; `NET5`: 70D,1C,1C,1C;
  `RAND_M2_N6`/`RAND_M3_N6`/`RAND_CIRC` become 1C at support `<=4` (the
  printed cutoffs/full sets are in `integer_augmentation_output.txt`).
  In the certified complete fixtures, full Graver moves always connect all
  bounded solutions and all starts; short support `<=2` can already fail
  connectivity (except the tiny 1-bit adder/gate equality controls).

### 3.4 Width scaling summary

- **Ripple-carry addition, common cutoff `l1<=5`:** k=1/2/3 gives
  oriented Graver moves 18/96/138 (orbits 9/48/69), max support 3/5/5, max
  coef 2/2/2, candidate vectors 680/13,072/85,304. With per-fixture cutoffs,
  ADD2 (L8) has 126 moves and ADD3 (L6) 246 moves (max support 5/6), so the
  counts are lower bounds at the common cutoff.
- **Constant modular multiplication, common cutoff `l1<=6`:** k=2..5 gives
  oriented moves 24/48/74/90 (orbits 12/24/37/45), max support 4/5/5/6, while
  certified Graver coefficients are 6/12/24/48 and full Graver sizes at k=2,3
  are 42,114 moves. The exponential coefficient family is proved above.
- **Scalar circuit, common cutoff `l1<=4`:** `b2/b3/b3-g5/b4` gives oriented
  moves 22/10/2/12; at per-fixture L8 they are 68/88/44/38 (max support
  6/6/7/8, max coef 4/7/7/4), with further new moves appearing when the cutoff
  increases (e.g. `SCALAR_b3_n7`: 10 moves at L5, 16 at L6, 88 at L8).

Thus within the exact tiny range, move counts/support/coefficients increase
with bit width and with the l1 cutoff needed to recover improving short moves.
This is evidence of growing move complexity, not a proof of an asymptotic
exponential lower bound; full Graver enumeration is explicitly cut off and
marked partial where the universal bound is out of reach.

---

## 4. Cost accounting, move generation/selection, stopping rule

The accounting standard `T = C_encode + C_M + A*C_S + C_verify` reads here:

- **`C_encode`:** build `A,b_Q,l,u`. Arithmetic gadgets have integer entries
  with `bit length O(log Delta)`; addition is `N=4k,m=k`; scalar circuit is
  `N=3b,m=b`; variable multiplication uses `Theta(k^2)` AND/XOR gate variables
  in general (`MUL2` already has `N=19,m=8`; `MULRED2` `N=14,m=5`). In a
  `b`-bit inverse scalar circuit the encoding is polynomial, but the inverse
  unknown (scalar bits/states/quotients) is in the fibre.
- **`C_M` (move generation):** exact bounded-l1 enumeration costs
  `sum_{s<=L} C(N,s) C(l-1,s-1) 2^s` candidate checks (plus conformal
  filtering), exponential in `N,L`; even at toy sizes the largest scans were
  millions of vectors (Section 2). Full Graver basis size can be huge and its
  coefficient bit lengths can grow exponentially (`CMUL` 3*2^{k-1}); universal
  bounds like `(2m*Delta+1)^m` are astronomically large for our larger m
  (`MUL2` about `10^12`, `SCALAR_b4_n11` about `6.3e7`). The network positive
  controls are the easy case: circuits/cycles with coefficients `+/-1`, support
  bounded by node count.
- **`C_S` (per-iteration selection):** our greedy scans each allowed move and
  its `O(N)` integer breakpoints per step, i.e. `O(M*N)` exact integer
  operations per augmentation step, `O(A*M*N)` per start. Observed greedy
  step counts were 1-4 on successful starts, with `M` from 14 to 352 oriented
  moves; full scan cost is therefore dominated by `C_M` here. Coefficient bit
  complexity in `C_S` grows with move/coordinate magnitudes (e.g. `CMUL`
  witnesses have `O(2^k)` coefficients).
- **`C_verify`:** evaluate `A z=b` and box bounds in `O(mN)` integer
  operations; bit lengths of `z` can grow with the witness (for `CMUL`, the
  quotient `q` is `Theta(2^k)`).
- **Implicit generators:** a compact implicit representation of moves is
  useful only if it can output an improving move for the current fibre point
  without an embedded search. The explicit enumeration above is not compact
  (`C_M` exponential), and the "short-move" selection problem is not an
  independent oracle: in unique-witness inverse fixtures (e.g.
  `SCALAR_b3_n7`, `SCALAR_b4_n11` target pin) the only improving move from a
  wrong-scalar start must move state/scalar coordinates toward the hidden
  scalar; choosing it requires information equivalent to solving the inverse
  fibre. Target pins change only the fibre, not `G(A)`, so a target-independent
  move list cannot be narrowed by move generation alone.

**Stopping rule reading.** All three triggers in CODEX Priority 6 appear in
the tested family: (i) exact examples require increasingly large conformal
moves (certified `3*2^{k-1}` coefficients; more moves appear at L6/L8/L25
cutoffs; ADD/CMUL/scalar support grows with width); (ii) move counts and
candidate scans grow beyond practical budgets even for tiny matrices, and
complete bases are only available at the very smallest sizes; (iii) selecting
a profitable move without scanning/generating the Graver basis requires
solving the target fibre / inverse arithmetic in these encodings. The
positive-control and certified-complete cases validate the exact Graver
theory, so the negative outcome is about arithmetic-circuit move complexity
and selection, not a bug in augmentation. No `O(n^(1/3))` or ECDLP claim is
made.

---

## 5. Caveats

- Sizes are tiny: `m<=8`, `N<=19`, 21 deterministic fixtures, 24 sampled
  starts per fixture (504 total). `ADD1`/`GATE_EQ`/`CMUL_k2`/`CMUL_k3`/`NET4`/
  `NET5` have complete certified Graver bases; all other rows are exact only
  up to the stated `l1<=L` cutoff and are marked PARTIAL. Stuck points on
  PARTIAL rows mean "no improving move in the enumerated move set", not a
  failure of the full Graver basis (indeed the separable-convex theorem rules
  out a full-Graver failure; an escape move exists above the cutoff).
- The scalar circuit is an index/cyclic-group `Z_n` encoding (like the earlier
  integral-formulation point-index toy), not a bit-level field-arithmetic
  elliptic curve circuit. It does not test curve-coordinate circuit blow-up.
- `MUL2`/`MULRED2` use half-adder equality gates with XOR/AND gate variables;
  this is an exact integer linearization of Boolean multiplication/reduction
  on 2-bit inputs, but not a full cryptographic-width multiplier, and the
  gate/column encoding is not a complete Graver basis.
- Local-minimum verification covers the sampled starts plus sampled
  solution+move perturbations checked against all allowed moves; it is not an
  exhaustive classification of all non-global local minima in all fibre
  points. `V(z)` is the box violation with target pins included; equality
  slack `s^+,s^-` are zero at all starts because every table point was
  verified to lie in `A z=b_Q`.
- Random negative controls use fixed seeds and partial cutoffs; they illustrate
  that generic integer matrices have larger coefficients/support and fail
  under short moves similarly, not a theorem that random matrices are harder
  than arithmetic gadgets. Network controls are special TU matrices; their
  complete simple-cycle Graver basis is the easy positive control.
- No LP or complementarity solver is run in this script; the LP/complementarity
  distinction is structural and refers to earlier workspace studies.

---

## 6. Reproduction

```text
python integer_augmentation_toy.py > integer_augmentation_output.txt
```

(On PowerShell, `cmd /c "python integer_augmentation_toy.py > integer_augmentation_output.txt"`
was used to obtain the ASCII output file; script run alone also prints to
stdout. Internal runtime recorded in output: 24.870 s; wall ~25.2 s. A second
run matched all 864 non-timing lines exactly.)

## Audit note (`INTEGER_AUGMENTATION_AUDIT.md`, negative/stopped stands finite scope)

Rerun864 non-timing lines identical~24.5s vs24.87; headline counts21 fixtures/504
starts/box-slack/1898 moves/seven certified complete/partial cutoffs/MUL2 23/24
(1 stuck)/SCALAR_b3_n7_g5 18/24(6 stuck)/connectivity lag/random/certified3*2^{k-1}
verified. Corrections:
1. Output/script[2] certified family outside common l1<=6 for k>=3 wrong: k=2
   has l1=7 also outside.
2. "Exponential bit-length coefficients" wrong: magnitude3*2^{k-1}, bit length
   Theta(k).
3. C_S claimed O(MN)/O(A MN) but implementation recomputes violation for O(N)
   candidate steps per move -> O(MN^2)/O(A MN^2).
4. C_M candidate-count formula notation incomplete/ambiguous.
5. Complete-basis list omits ADD1_UNSAT in two places.
6. "Full L6/L7/L8" means full enumerated set at cutoff L, not full Graver basis
   on partial rows; add qualifier especially Log Sec204 MULRED2.
7. Support<=s sets on partial rows also l1<=L-truncated.
8. Stop trigger(i) overstates "examples require increasingly large conformal
   moves"; only Graver-basis membership of large-coefficient elements proved.
9. Monotonicity move counts/support/coefficients by width contradicted by scalar/
   g5 rows; soften.
10. "Equivalent to solving inverse fibre" selection claim informal/not proved.
No O(n^(1/3))/ECDLP claim.
