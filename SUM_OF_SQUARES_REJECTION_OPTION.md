# Sum-of-squares, polynomial calculus, Gröbner and approximate rejection certificates for bounded Semaev decomposition

**Status:** primary prime-field rejection-track option note (15 Dec 2026).
No existing workspace file modified. Companion tiny toy:
`sum_of_squares_rejection_toy.py`, output
`sum_of_squares_rejection_output.txt` (brute-force/stand-in; script runtime
`1.80 s`, tiny `p=101`, `m=2/3`, `B<=4`).

**Verdict.** Replacing Nullstellensatz/Macaulay unit certificates by SOS/Lasserre
hierarchies, polynomial calculus (PC/PC^d), Gröbner proof systems,
finite-field Positivstellensatz, or low-degree "approximate" certificates does
**not** produce a cheap fixed-`S` inconsistency/rejection test for the bounded
Semaev grid system. The precise outcome is:

* **PC over `F_p` is degree-equivalent to Nullstellensatz/Macaulay** (minimal
  PC degree equals the minimal total degree of a Nullstellensatz certificate).
  For this system that degree is **only `Theta_m(B)`** (`D_min = Delta_T +
  deg(U_T)`, `max(B,Delta_T) <= D_min <= Delta_T + m(B-1)`), so degree is cheap
  and the known proof-complexity PC degree lower bounds do not obstruct
  rejection; in fact no PC degree lower bound above `Delta_T+m(B-1)` can hold.
  The obstruction remains **size/density/representation**: explicit PC/NS
  proofs have polynomial-in-`B` size `B^{O(m)}` built from `Theta(B^m)`-dense
  objects, and a sparse ambient proof of size `B^{o(1)}` (`m=5` rejection) or
  `B^{1+o(1)}` (`m=6`) is not known and is not implied by existing lower-bound
  machinery.
* **SOS/Positivstellensatz over `F_p` is vacuous/unsound as a positivity proof
  system**: for odd `p`, `-1` is a sum of two constant squares and *every*
  polynomial is a sum of three squares over `F_p`; a degree-0 constant SOS
  "refutes" satisfiable and unsatisfiable systems alike.
* **Real SOS/Lasserre** does not match the finite-field grid semantics. Direct
  real polynomial encoding either treats reduced coefficients mod `p` as exact
  integer equality (false rejections/false acceptances), or needs integrality/
  Boolean encoding of the congruence `F_T(x)=0 mod p` and the set `S`; real
  relaxations omitting integrality are always feasible on the grid
  (`k=F_T(x)/p` real). Even if the grid constraints are encoded by
  `g_S(x_i)=0` over `R`, any real Positivstellensatz certificate that uses
  `g_S` has degree at least `B` (up to the SOS-multiplier degree convention),
  and at degree `Theta(B)` the Lasserre moment matrix has `C(d+m,m)=Theta(B^m)`
  entries and an SDP of superlinear cost in that huge dimension.
* **Finite-domain grid SOS/pseudoexpectations** have pointwise nonnegativity,
  so the exact certificate is again the unique reciprocal function (`B^m`
  values, equivalent to the dense unit `U_T`). Levels below the full domain
  algebra are pseudoexpectations/approximations, not sound rejection
  certificates; exactness at the natural full/polynomial-degree-`B` level costs
  `Theta(B^m)`.
* **Gröbner proof complexity** inherits the same linear degree / dense quotient
  picture (`I_S=(g_S(x_1),...,g_S(x_m))` is already a shape-position Gröbner
  basis of grid size `B^m`); no known lower bound or algorithm gives sub-`B^m`
  unit/refutation computation, and known worst-case Gröbner lower bounds are
  for different, many-variable/structured ideals.
* **Approximate/low-degree over `S^m`** does not evade the dual obstruction:
  for degree `< max(B,Delta_T)` no unit certificate exists and below `B` the
  `g_S` generators cannot even enter the Macaulay/PC ideal; the degree-`D`
  certificate space at `D=Theta(B)` has `Theta(B^m)` monomials. Over `F_p`
  there is no norm/order making a nonzero residual "small"; a low-degree
  approximate inverse is not exact and verifying its grid residual costs
  `Omega(B^m)` in the natural dense models.
* **Budgets unchanged:** at `B=n^{1/6}`, `m=5` requires `C_rej <= B^{o(1)}`,
  `C_rec <= B^{1+o(1)}`; `m=6` allows `C_rej, C_rec <= B^{1+o(1)}`.
  Dense NS/PC/SOS/Gröbner objects of size `B^m` miss these by powers of `B`;
  even an explicit linear-degree `O(B)`-size certificate would miss `m=5`
  rejection (`B^{o(1)}`) unless succinctly described, while for `m=6` a
  hypothetical sparse `O(B)`-size PC/NS certificate would fit the rejection
  budget but is not known/constructed and would still not recover a
  decomposition. **No `O(n^{1/3})` algorithm is claimed or implied.**

All statements below are for prime field `F_p`, prime-order `E(F_p)` with
cofactor 1 and generic ordinary curve, fixed factor base `S` of `B` actual
`x`-coordinates (`|S|=B`), fixed arity `m=5/6`, and occupancy accounting as in
`INCONSISTENCY_CERTIFICATES_OPTION.md`. Large-prime/partial relations and
special curve/factor-base families are outside this fixed-`S` scope.

---

## 1. Setup and exact budgets (recap for reference)

Let `g_S(X)=prod_{s in S}(X-s)`, `I_S=(g_S(x_1),...,g_S(x_m))`,
`A_S=F_p[x_1,...,x_m]/I_S ~= prod_{s in S^m} F_p`, `dim A_S=B^m`.
For target `T=x(R)`, let `F_T=S_{m+1}(x_1,...,x_m,T) mod p`, with fixed-`m`
total degree `Delta_T=O_m(1)` and per-variable degree `d_m=2^{m-1}`. Then

```
T unreachable  <=>  F_T(s)!=0 for all s in S^m
               <=>  F_T is a unit in A_S
               <=>  1 = A_T F_T + sum_i V_{T,i} g_S(x_i)   in F_p[x].
```

For unreachable `T`, the inverse `U_T in A_S` (`U_T F_T=1`) exists; the exact
minimal Nullstellensatz total degree is

```
D_min(T) = Delta_T + deg(U_T),   max(B, Delta_T) <= D_min(T) <= Delta_T+m(B-1).
```

At `B=n^{1/6}` (`n=B^6`):
`m=5`: `p_succ=Theta(1/B)`, so `Theta(B^2)` candidates, `Theta(B)` successes,
`Theta(B^2)` rejections; total `B^{2+o(1)}` forces
`C_rej <= B^{o(1)}`, `C_rec <= B^{1+o(1)}`.
`m=6`: `p_succ=Theta(1)`, `Theta(B)` candidates, so
`C_rej, C_rec <= B^{1+o(1)}`.
Brute grid `B^m`, elimination/resultant `O~(B^{m-1})`, MITM `B^3` per target.

---

## 2. Proof systems and finite-field semantics

### 2.1 Nullstellensatz, Macaulay, and PC over `F_p`

**Degree lower bound `B`.** In any identity
`1=A F_T + sum_i V_i g_S(x_i)` with `deg(A F_T), deg(V_i g_S(x_i)) <= D`:
if `D<B`, every `V_i=0` (since `g_S(x_i)` is nonzero of degree `B` and the
polynomial ring is a domain), leaving `A F_T=1`, impossible because `F_T` is
nonconstant (`Delta_T>0`). More sharply, reducing mod `I_S` gives
`A mod I_S = U_T`, so `deg U_T <= deg A` and
`D >= deg(A F_T)=deg A+Delta_T >= deg U_T+Delta_T`; conversely `A=U_T` gives
`D=D_min`. For reachable targets no identity exists at any degree because
evaluation at a grid zero gives a ring homomorphism sending `1` to `1` and the
generators to `0` (the ideal is proper).

**PC degree = NS degree over any field.** In polynomial calculus over `F_p`
with axioms `F_T=0`, `g_S(x_i)=0`, rules `(f,g)->f+g`, `f->x_j f`, and goal
constant `1`:
* An NS identity with term degree `<=D` expands each multiplier into monomials
  and yields a PC derivation where every line has total degree `<=D`.
* Conversely, induction on a PC derivation of degree `<=D` expresses every
  derived polynomial as a linear combination of monomial multiples
  `x^alpha F_T`, `x^beta g_S(x_i)` of total degree `<=D`; deriving `1` gives
  an NS certificate of degree `<=D`.
Hence `deg_PC(T)=D_min(T)=Delta_T+deg(U_T)=Theta_m(B)` for generic unreachable
targets (and `infty` for reachable targets). **Known PC degree lower bounds
cannot help**: explicit PC refutations of degree `<=Delta_T+m(B-1)` exist, so
any lower bound above that is false for this system. Standard hard-principle
lower bounds (Razborov/Grigoriev/Alekhnovich–Razborov binomial ideals;
linear-gap and extension-variable results; recent linear-degree classifications
for uniform counting consequences and sparse random graph colouring) concern
CNF/Boolean or many-variable uniform encodings and rely on expansion,
randomness, or variable count; they neither transfer to this fixed-`m` dense
grid ideal nor improve on its already-linear-in-`B` degree. The only degree
lower bound that genuinely applies is the elementary `D_min >= max(B,Delta_T)`
above.

**Size is the issue, not degree.**
* Dense multiplier `U_T`/`A` has up to `B^m` standard-basis coefficients;
  the degree-`D_min` polynomial space has `C(D_min+m,m)=Theta_m(B^m)`
  monomials (at `D_min=Theta(B)`), and the Macaulay matrix has
  `Theta(B^m)` columns. Dense Gaussian elimination/rank and explicit
  representation are `Omega(B^m)` in storage/work; `m=5: B^5=n^{5/6}`,
  `m=6: B^6=n`.
* An explicit NS certificate from `U_T` yields a PC derivation with
  `O_m(B^m)` monomial multiples and `O_m(B^{m+1})` total monomial occurrences
  in a naive assembly (polynomial in `B`; exact exponent not important). A
  PC proof cannot have superpolynomial-in-`B` size because this explicit
  polynomial-size proof exists; therefore no exponential PC *size* lower bound
  can hold for this system. Known PC size lower bounds for random CNFs/graph
  colouring (via linear degree and size-degree relations in many variables)
  do not apply to a fixed-`m` ideal with degree `Theta(B)` and explicit
  `B^{O(m)}` proof.
* **Caution about sparse ambient certificates.** Dense standard-basis support
  of `U_T` does not by itself prove PC/NS proof-size lower bounds: a single
  high-degree sparse monomial `x_1^{e_1}...x_m^{e_m}` reduces modulo
  `g_S(x_i)` to a tensor product of univariate remainder vectors and can have
  `B^m` dense normal-form coefficients. A sparse ambient multiplier `A` with
  `s` monomials gives, on the grid, a CP/tensor decomposition
  `U_T(s_1,...,s_m)=sum_{j<=s} c_j prod_i s_i^{e_{ij}}` of the reciprocal
  tensor. For a generic tensor in `(F_p)^{B x ... x B}` the generic CP rank is
  `~B^{m-1}` (dimension count `s*m*B >= B^m`), suggesting a heuristic
  `Omega(B^{m-1})` lower bound on the number of sparse ambient monomials; for
  generic functions the overcomplete-power-dictionary counting threshold is
  even `~B^m/(m+1)`. But **neither is proved for the specific structured
  Semaev reciprocal family** (only `p` target functions, not a generic tensor),
  and high-degree sparse representations remain an open possibility. This is
  the same sparse-Nullstellensatz caveat recorded in the earlier note/audit.

### 2.2 SOS/Positivstellensatz over `F_p`: vacuous

Over a finite field there is no ordering/positivity cone. In fact for every odd
prime `p`, `-1` is a sum of two squares of constants: choose `c,d in F_p` with
`c^2+d^2=-1` (pigeonhole: the sets `{x^2}` and `{-1-y^2}` each have size
`(p+1)/2` in `F_p`). Then for every polynomial `f in F_p[x_1,...,x_m]`,

```
f = ((f+1)/2)^2 + (c (f-1)/2)^2 + (d (f-1)/2)^2 .
```

Thus every polynomial over `F_p` is a sum of three squares and `-1` is a
degree-0 sum of two constant squares. In an SOS proof system whose cone is
generated by sums of squares, `-1=sigma_0` is a degree-0 "refutation" of
*every* system, including satisfiable ones (reachable targets with a grid
zero). Finite-field SOS is therefore vacuous/unsound, not a stronger
certificate system; "Positivstellensatz over finite fields" adds no positivity
beyond the ideal-theoretic Nullstellensatz, which is just the unit/NS
condition above.

### 2.3 Real SOS/Lasserre: wrong semantics and still `Theta(B^m)`

A real SOS/Lasserre certificate operates in `R[x_1,...,x_m]` (or an SDP
moment relaxation over reals). It does not directly certify inconsistency over
`F_p` or on the grid `S^m`:

1. **Reduced-coefficient trap.** If one substitutes `T` and treats `F_T` as an
   integer polynomial with representatives mod `p`, then `F_T(s)≡0 mod p` does
   *not* mean `F_T(s)=0` in `R` (the integer value may be a nonzero multiple of
   `p`). Solving `F_T=0` over `R` can reject reachable targets and can accept
   non-grid real zeros; it is not the finite-field problem.
2. **Integrality/congruence encoding.** The exact lifted system
   `x_i in S`, `F_T(x)-p k=0`, `k in Z` over `R` needs integrality of `k`.
   Without integrality (`k` real), it is always feasible: choose any grid `s`
   and `k=F_T(s)/p in R`, so no rejection is possible. Enforcing `k in Z`
   requires degree `~p` (product over all candidate integer `k`, or `sin(pi k)`)
   or a Boolean/bit encoding of `S` and `k` with expanded modular arithmetic;
   the univariate grid constraint `g_S(x_i)=0` already needs degree `B` in the
   integer variable, and bit encodings add `O(log p)`-bit variables with degree
   multiplying the constant `Delta_T` and `B` (depending on encoding), with no
   known small real SOS certificate.
3. **Even granting exact grid polynomials.** If one uses the real equality
   ideal `(g_S(x_1),...,g_S(x_m), F_T_lift)` (ignoring the mod-`p` mismatch),
   any real Positivstellensatz/SOS certificate that uses a grid generator needs
   degree at least `B` (in the SOS/equality convention, a term `sigma_i g_S`
   with `deg(sigma_i g_S)<=D` requires `D>=B`; for `2d`-degree SOS
   certificates, `2d>=B`). Below `B` the grid vanishes from the certificate and
   the test concerns only real zeros of the lift, not grid points. At degree
   `Theta(B)`, the moment matrix is indexed by monomials of degree `<=d`, of
   size `C(d+m,m)=Theta_m(B^m)`; Lasserre SDP work/memory is at least
   `Theta(B^m)` (superlinear, e.g. `(B^m)^omega` for dense SDP), already far
   above `B^3` MITM and vastly above `B^{o(1)}`/`B^{1+o(1)}`.
   Degree-`O(1)` real SOS certificates can only exploit special real positivity
   of the lift, are semantically unsound for modular grid infeasibility, and
   do not exist uniformly for arbitrary unreachable Semaev targets.

### 2.4 Finite-domain grid SOS/pseudoexpectations

If instead variables are treated as taking values in the finite set `S` with
the pointwise real function algebra `R^{S^m}`, SOS=nonegative functions and a
positive functional satisfying `F_T=0` is a probability measure on grid zeros.
Exact convergence therefore happens only at a level rich enough to represent
the unique reciprocal `1/F_T` (again a `B^m`-valued function, the dense unit
`U_T`). Low-degree pseudoexpectations can exist even when no grid zero exists;
they are precisely the dual objects to no low-degree NS/SOS certificate, not
sound rejection witnesses.
* In the standard polynomial-power basis, `g_S` has degree `B`, so levels
  `<B` cannot impose the grid constraint in the ideal/SOS proof; at level
  `Theta(B)` the moment basis has `C(d+m,m)=Theta(B^m)` entries.
* In the coordinate/domain basis (a nonconstant univariate function on `S`
  costs one coordinate degree), `F_T` as a function on `S^m` depends on all
  `m` coordinates, so the level that contains the constraint and exact
  reciprocal has the full `B^m`-dimensional algebra; intermediate truncations
  of coordinate degree `d<m` have moment size `Theta(B^d)` (e.g. `B^3` at
  `d=3`), already `>=B^3` (for `m=5` rejection need `B^{o(1)}`, for `m=6`
  need `B^{1+o(1)}`), and they are not known to refute all unreachable targets
  exactly. Thus no finite-domain SOS level offers the required budget.

### 2.5 Combinatorial Nullstellensatz / Chevalley–Warning / Alon–Füredi

These give degree/`p`-divisibility criteria for polynomials on grids/fields,
not a cheap test of whether a given low-degree `F_T` has a zero on `S^m`.
Chevalley–Warning requires `sum deg f_i < number of variables`; here `m=5/6`
is constant while `Delta_T=O_m(1)` exceeds `m` (e.g. `Delta>=4` already at
`m=2`), and the condition is about the number of zeros mod `p`, not a rejection
certificate. Alon's Combinatorial Nullstellensatz bounds the number of grid
zeros via leading coefficients when total degree is comparable to `sum(|S_i|-1)`,
but `deg F_T` is constant while `|S|=B` is huge; `g_S`-reduced `U_T` has total
degree `Theta(B)` and dense support. Grid-vanishing / coefficient tests therefore
reduce to the same `B^m`-sized quotient computation.

### 2.6 Gröbner proof systems/complexity

Over `F_p`, the grid ideal `I_S` is zero-dimensional with the reduced
shape-position Gröbner basis `{g_S(x_1),...,g_S(x_m)}`; the quotient has
`B^m` standard monomials. Adding `F_T`:
* reachable: `A_S/(F_T)` has dimension `#grid zeros >=1`, ideal proper, no
  derivation of `1`;
* unreachable: ideal is `(1)`, and a Nullstellensatz/Gröbner certificate of
  degree `D_min=Theta_m(B)` exists; Macaulay/F4 linear algebra at degree
  `Theta(B)` has `Theta(B^m)` columns; reduction of `F_T` modulo `I_S` already
  costs a dense `B^m`-coefficient normal form if materialized.

Known Gröbner-basis degree/size lower bounds (doubly-exponential in general,
exponential many-variable examples, degree-of-regularity lower bounds for
special ideals) do not apply to this fixed-`m`, explicit shape-position grid
ideal; here the ideal is generated by `m` univariate degree-`B` polynomials and
one constant-degree `F_T`, and the exact unit-certificate degree is only
`O_m(B)`. No known structured Gröbner/elimination algorithm computes the unit
test in `B^{o(1)}`/`B^{1+o(1)}`; elimination alternatives are `O~(B^{m-1})`
and MITM `B^3`, both prior negatives.

### 2.7 "Bootstrap percolation" caveats

Two readings do not change the verdict:

* **Literal threshold percolation on the grid `S^m`:** start from known zeros of
  `F_T`; a reachable typical target has only `s_T=O(1)` (actually `m!`-orbit)
  isolated zeros, while an unreachable target has none. There is no local
  infection rule by which a nonzero `F_T` value at a neighboring grid node is
  forced to zero or contradiction; the zero-set closure stays empty/small and
  cannot certify emptiness.
* **Bootstrap-percolation / pseudoexpectation style degree lower bounds in
  proof complexity:** these construct low-degree pseudoexpectations or
  closed-walk invariants for random/sparse many-variable CSPs and prove degree
  must grow linearly in the number of variables/constraints. They do not
  transfer to this fixed-`m=5/6`, dense structured grid ideal; and an explicit
  PC refutation of degree `<=Delta_T+m(B-1)=O_m(B)` exists, so no
  bootstrap-percolation degree claim beyond `O(B)` can be true here. At the
  exact degree `Theta(B)` the bottleneck is again size/moment dimension
  `Theta(B^m)`, not degree.

---

## 3. Low-degree "approximate" certificates over `S^m`

1. **Low-degree pseudo-functional / dual.** For degree `d<D_min` (and in
   particular for `d<B`), there exists a linear functional `L` on polynomials
   of degree `<=d` with `L(1)=1` and `L(q F_T)=0` for all `q` with
   `deg(q F_T)<=d` (and automatically no `g_S` multiples below `B`). It exists
   for both reachable and unreachable targets, so no degree-`<max(B,Delta_T)`
   Macaulay/PC test distinguishes them. At `d>=D_min`, unreachable targets have
   no such functional (NS identity), while reachable targets have the
   evaluation functional at an actual grid zero for all degrees. The transition
   degree is `Theta(B)`; the certificate/pseudo-functional space there has
   `C(D+m,m)=Theta(B^m)` coefficients.
2. **Approximate inverse / residual.** Seek `A` of total degree `d` with
   `A F_T - 1` zero at many grid points. Over `F_p` there is no smallness or
   positivity metric for a nonzero residual; exactness on all of `S^m` is
   equivalent to the unit certificate of degree `Delta_T+d`, requiring
   `d>=deg U_T=Theta_m(B)` (if `d<deg U_T`, `A F_T-1` is nonzero on the grid).
   Checking whether a candidate `A` has no residual requires reducing/evaluating
   on the grid (dense `B^m` work). A nonzero polynomial with support on only
   `e` grid points cannot have very low total degree: by Alon–Füredi-style
   support/degree bounds, a nonzero polynomial on `S^m` supported on one point
   needs total degree `m(B-1)`, and small support `e` needs degree within
   `O(e)` of `mB`; so an approximate inverse with residual supported on
   `O(1)` points is not a low-degree object either. Sampling cannot verify
   zero residual because reachable targets have only `s_T=O(1)` zeros out of
   `B^m` (previous sampling obstruction, unchanged).
3. **Truncated moments / character sums.** Counting grid zeros via
   `N_T = #{s: F_T(s)=0}` is exact but `N_T = -sum_{s in S^m} F_T(s)^{p-1} mod p`
   requires the `(p-1)`-th power/moment over `B^m` nodes; tensor/norm/resultant
   contraction costs at least `O~(B^{m-1})` in known algorithms, not
   sub-`B^m/B`. No low-degree approximate moment identity is known that rejects
   unreachable targets without computing the full reciprocal/norm.
4. **Succinct circuit descriptions.** An arithmetic circuit of size
   `O_m(B)` can describe `g_S`, `F_T`, and the formulas for the inverse
   (`U_T = F_T^{p-2}` mod `I_S`), but verifying that a succinctly described
   `A` is the inverse modulo `I_S` still requires ideal membership/modular
   reduction; no small circuit for `U_T` of size `B^{o(1)}`/`B^{1+o(1)}` is
   known. A succinct `B^{o(1)}`-description certificate with a sub-`B^m`
   verifier would be a genuine breakthrough (see Section 6).

---

## 4. What such certificates would mean for budgets; applicability of known lower bounds

| Candidate | Degree / existence | Size / work for fixed-`S` Semaev grid | Applies to budget? |
|---|---|---|---|
| Nullstellensatz/Macaulay unit | `D_min=Delta_T+deg U_T`, `max(B,Delta)<=D_min<=Delta+m(B-1)`; proved lower bound `B`; no proof for reachable | dense `Theta(B^m)` columns/coefficients; Macaulay `Theta(B^m)` memory/work; elimination `O~(B^{m-1})`; MITM `B^3` | No: `B^5/B^6` or `B^4/B^5`/`B^3` vs `B^{o(1)}` (`m=5` rej) or `B^{1+o(1)}` (`m=6`) |
| PC over `F_p` | same degree `D_min=Theta_m(B)` (PC degree = NS degree); reachable `infty`; known PC degree lower bounds do not exceed explicit `O_m(B)` | explicit PC proof size `B^{O(m)}` from dense `U_T`; dense coefficient space `B^m`; sparse ambient unknown (generic CP-rank heuristic `Omega(B^{m-1})`) | No: degree cheap but size `>=B^{m-1}` heuristic / `B^m` dense; no `B^{o(1)}`/`B^{1+o(1)}` certificate known |
| SOS over `F_p` | `-1` is degree-0 sum of 2 constant squares; every polynomial is 3 squares | degree 0 constant "refutation" for all targets | Unsound/vacuous, cannot decide reachability |
| Real SOS/Lasserre | semantics mismatch; exact grid proof needs degree `>=B` to use `g_S`; integrality encoding costs degree `~p` or bits; low-degree real lift tests wrong problem | moment matrix `C(d+m,m)=Theta(B^m)` at `d=Theta(B)`; SDP `>=` huge polynomial in `B^m` | No; wrong finite-field semantics and dense moment matrix |
| Finite-domain grid SOS | exact at full function algebra/reciprocal; lower levels are pseudoexpectations | full `B^m`; coordinate level `d` moment `Theta(B^d)` (`B^3` at `d=3`); no exact sub-`B^m` level known | No |
| Gröbner proof/computation | shape-position ideal `I_S`, unit ideal iff unreachable; certificate degree `O_m(B)` | quotient/normal forms `B^m`; F4/Macaulay/Buchberger `Theta(B^m)`; no sub-`B^m` known | No |
| Low-degree approximate/pseudoexpectation | no unit certificate below `max(B,Delta)`; no distinction below `B`; transition `D_min=Theta(B)` | dual space/certificate space `Theta(B^m)` at transition; finite-field residual no metric; dense verification `B^m` | No |

**Budget consequences.**
* `m=5`: rejection budget `C_rej<=B^{o(1)}` is subpolynomial. Any explicit
  certificate of degree `Theta(B)` with `Theta(B)` coefficients (let alone dense
  `B^m`) already violates it in representation time; a `B^{1+o(1)}`-size
  certificate would fit recovery but not rejection. Only a succinct
  `B^{o(1)}`-description verifiable in `B^{o(1)}` could help rejection.
* `m=6`: both rejection and recovery allow `B^{1+o(1)}`. A hypothetical sparse
  PC/NS certificate of ambient size `O(B^{1+o(1)})` (or a short arithmetic
  circuit with a sub-`B^m` verifier) would fit the rejection line item — but no
  such construction is known, the canonical inverse is dense, and even an
  `O(B)`-sized refutation certifies only unreachability, not the decomposition
  witness needed for `C_rec` (a rejection proof does not provide recovery).
* Known PC/SOS/Gröbner lower bounds do **not** supply a matching obstruction:
  the PC/NS degree lower bound `B` is already attained at `O_m(B)`; PC size
  lower bounds for random CNFs/colourings/Tseitin/pigeonhole do not apply to
  this fixed-`m` dense grid ideal; real SOS lower bounds concern real/Boolean
  CSP encodings and do not transfer to finite-field grid semantics; and no
  unconditional `Omega(B^m)` or `Omega(B^{m-1})` size lower bound for Semaev
  reciprocals is proved (generic tensor/CP-rank reasoning is heuristic only).
  The negative conclusion is therefore an obstruction/known-method statement
  plus explicit degree theorem, not a universal impossibility theorem.

---

## 5. Tiny falsifiable toy (brute-force/stand-in)

Code/output: `sum_of_squares_rejection_toy.py`,
`sum_of_squares_rejection_output.txt`; `total_runtime_s=1.80`.
**Labels:** tiny curve `T101` (`p=101, a=59, b=6, n=107`), `m=2 (S_3)` and
`m=3 (S_4)`, `B=2..4`, seeded factor base `S` of actual `x`-coordinates;
truth by exhaustive grid evaluation over all `5` cases and `101` targets;
canonical inverse `U_T` verified by `U_T(s)F_T(s)=1` at every grid node;
explicit NS decomposition
`1=U_T F_T+sum_i V_i g_S(x_i)` computed by monic division; direct normal-form
linear checks at multiplier degrees `degU-1` and `degU` on one representative
per case; "SOS" is the finite-field collapse identity only (no SDP solver).
This is not `m=5/6`, not a DLP/LA pipeline, and no asymptotic constant claim is
made.

Representative results (samples of 2 unreachable targets per case; reachable
represented by actual zero witness; `supp(U)/grid`; `NS total` = nonzero
monomials in `U` plus all `V_i`; `assembled` = naive product-term occurrence
stand-in; `Mac cols=C(D+m,m)`; `moment@B=C(B+m,m)`):

| `m` | `B` | grid | reachable/unreachable | reachable witness zeros | unreachable `degU` | `D_min` | `supp(U)` | NS total | assembled | Mac cols | moment@B | direct `<D_min` inconsistent |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 2 | 4 | 4/97 | 2 | 2 | 6 | 4/4 | 14–16 | 50–72 | 28 | 6 | yes |
| 2 | 3 | 9 | 9/92 | 1 | 4 | 8 | 9/9 | 22–25 | 97–145 | 45 | 10 | yes |
| 2 | 4 | 16 | 14/87 | 2 | 6 | 10 | 16/16 (one 15/16) | 34–35 | 170–235 | 66 | 15 | yes |
| 3 | 2 | 8 | 8/93 | 3 | 3 | 15 | 8/8 | 199–216 | 1277–1624 | 816 | 10 | yes |
| 3 | 3 | 27 | 18/83 | 3 | 6 | 18 | 27/27 | 324–340 | 3564–4627 | 1330 | 20 | yes |

* **Reachable vs unreachable comparison:** a reachable representative has an
  actual grid zero `x` (a certificate of satisfiability of size `m`/one node),
  and no NS/PC/Macaulay refutation at any degree; an unreachable representative
  has `grid_zeros=0` and an explicit NS/PC certificate of degree
  `D_min=Delta+degU` with dense canonical inverse (`supp U=B^m` in these
  samples; rare small-`p` cancellation at `m=2,B=4,T=1` gives `15/16`), while
  its dense Macaulay column count `C(D_min+m,m)` grows (`28,45,66,816,1330`).
  Direct linear checks confirm at every case that multiplier degree `degU-1`
  (certificate degree `D_min-1`) is inconsistent and `degU` (`D_min`) is
  consistent, matching the exact `D_min` theorem; `D_min>=B` holds throughout
  (`6,8,10,15,18 >= 2,3,4,2,3`).
* **Finite-field SOS toy:** for `p=101`, the script finds `-1=0^2+91^2 mod 101`
  (since `101≡1 mod4`, `-1` is a square) and verifies the scalar 3-square
  identity for every `t in F_101`; the same degree-0 constant SOS would
  "refute" all `101` targets, including all reachable ones — direct evidence of
  vacuity/unsoundness. Over `p≡3 mod4`, `c,d` are both nonzero but
  `c^2+d^2=-1` still holds, so the identity is uniform for odd `p`.
* **What the toy does not show:** it does not run a real SOS/SDP, does not
  test `m=5/6`, and does not prove a generic lower bound; the full-support/
  degree saturation at `B<=4` supports the dense-inverse heuristic and
  confirms the exact degree bookkeeping, as in the earlier inconsistency toy.

---

## 6. What would refute this negative verdict; scope and caveats

**Would refute / be a breakthrough:**
* A construction (for a non-negligible family of generic prime-field
  prime-order curves/factor bases) of a Nullstellensatz/PC certificate of
  degree `O_m(B)` whose **ambient** sparse support or succinct circuit
  description has size `<=B^{1+o(1)}` (or `<=B^{o(1)}` for `m=5` rejection)
  together with a verifier running in that budget without enumerating `S^m`.
  Note this requires breaking the generic CP-rank `~B^{m-1}` heuristic for the
  reciprocal tensor or finding a structured sparse identity; dense canonical
  `U_T` alone does not do it.
* A sound real or finite-domain SOS/Lasserre encoding of modular grid
  inconsistency whose moment matrix/SDP size is `B^{o(1)}` (`m=5` rejection) or
  `B^{1+o(1)}` (`m=6`), or a proof that some low-level finite-domain SOS
  pseudoexpectation fails exactly for all unreachable targets at sub-`B^m`
  dimension. (A real encoding must first solve the congruence/integrality
  semantics above; a finite-field SOS definition must avoid the trivial
  `-1=sum of constant squares` collapse.)
* An unconditional proof of `Omega(B^{m-o(1)})` (or even `omega(B^{1+o(1)})`)
  size/coefficient lower bound for PC/NS/approximate certificates of generic
  Semaev reciprocals, or a generic CP-rank lower bound for the reciprocal
  tensor on `S^m`; this would confirm the heuristic obstruction rigorously
  without changing the practical verdict.
* Any structured unit/norm/inverse algorithm in the split algebra (or
  sub-`B^m` Macaulay/quotient test) beating the known `B^m`/`B^{m-1}`/`B^3`
  costs; combined with a `B^{1+o(1)}` recovery method for rare successes, it
  could change the frontier, but rejection alone still does not recover a
  decomposition.

**Scope distinctions.**
* Prime-field scope only: `p` prime, `n=#E(F_p)` prime, cofactor 1, generic
  ordinary curve, factor base of actual `F_p` points; no special
  multiplicative-subgroup/interval/smooth-order families, no extension fields.
* Fixed-`S` full decomposition scope only; one-large-prime/partial relations
  and double-large-prime variants are outside the unit-certificate model and
  introduce separate graph/LA accounting (per earlier audit).
* EMPHATIC: **no `O(n^{1/3})` algorithm is claimed or implied** anywhere in
  this note. The frontier status is unchanged: no cheap fixed-`S` rejection
  certificate from SOS, PC/PC^d, Gröbner, finite-field Positivstellensatz, or
  approximate low-degree methods is obtained; the missing objects remain a
  sub-`B^3` single-target bounded-decomposition mechanism or a structured
  sub-`B^m`/sub-`B^{1+o(1)} unit/zero-divisor test (and the corresponding
  recovery mechanism) for the structured Semaev grid system.

## Audit note (`SUM_OF_SQUARES_REJECTION_AUDIT.md`)

Negative verdict sound; toy rerun exits0 1.68-1.77s script/4.1-6.5s wall, 45
non-timing lines match; toy tables, D_min theorem, PC degree=NS degree,
finite-field SOS identity (incl p=3), budgets, scope verified; CP-rank/sparse
claims correctly heuristic/open. Corrections:
1. Character-sum formula misses +B^m: N_T = B^m - sum F_T(s)^{p-1} mod p.
2. Low-degree dual omits L(x^beta g_S(x_i))=0 conditions for d>=B; without
   them "no functional at d>=D_min" false as written.
3. F_T already reduced modulo I_S once B>2^{m-1}; U_T/evaluation tables, not
   F_T reduction, are dense B^m objects.
4. "No known sub-B^m algorithm" contradicts note's own O~(B^{m-1})
   elimination and B^3 MITM alternatives; sub-B^m but far above budget.
5. "Finite-domain exact certificate unique reciprocal" holds only for NS
   equality multiplier, not general pointwise SOS/Positivstellensatz certs.
6. Coordinate truncations d=1,2 are Theta(B),Theta(B^2), not >=B^3.
7. Terminology: I_S reduced box/grid Groebner basis not shape position m>=2;
   C(d+m,m) moment-matrix dimension not entry count; "integrality degree ~p"
   and "degree-O(1) real certs do not exist uniformly" unproved/overclaims.
