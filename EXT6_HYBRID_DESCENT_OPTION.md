# Hybrid descent through intermediate subfields over F_{q^6}

**Files created:** `EXT6_HYBRID_DESCENT_OPTION.md` (this note),
`ext6_hybrid_descent_option_toy.py`, `ext6_hybrid_descent_option_output.txt`
(script wall time 29.49 s). **No existing files were modified.**
**Scope:** family-specific extension-field track only. Everything uses a proper
subfield or F_q-linear subspace of F_{q^6}; nothing here gives a prime-field
ECDLP speedup or a claim about P-256/secp256k1/Curve25519, and there is no
prime-field O(n^(1/3)) claim. This note analyzes whether intermediate fields
F_{q^2}, F_{q^3}, traces/norms/Frobenius, or the trace-zero variety improve
on direct m=5/6 over F_{q^6}, and reports exact q=3,5 toys.

---

## 1. Question, setup, and verdict in one paragraph

Direct Gaudry–Diem decomposition on E(F_{q^6}) (generic coefficients
A,B not in a proper subfield, prime order n≈q^6) uses the factor base
F_1={P: x(P)∈F_q}, B_x≈q/2 x-orbits (|F|≈q). A relation is
R=P_1+...+P_m, i.e. the Semaev equation S_{m+1}(x_1,...,x_m,x_R)=0 in
F_{q^6}; over F_q this is **6 scalar equations in m scalar unknowns**.
m=5 is overdetermined by 1 and has degree 16 per variable (total degree 80);
m=6 is square and has degree 32 per variable (total degree 192).

The intermediate-subfield question replaces x_i∈F_q by x_i in an r-dimensional
F_q-linear subspace V_r⊂F_{q^6} (r=2: F_{q^2}; r=3: F_{q^3}; r=1 direct;
r=4,5 other subspaces). The system always has **6 scalar equations in m·r scalar
unknowns**, but the factor base grows to B≈q^r. The balanced pairs are:
- **H1:** r=2 (x∈F_{q^2}), m=3: 6 unknowns, 6 equations, S_4 degree 4 per
  F_{q^2}-variable, total degree 12 over F_q (3 quartics over F_{q^2}).
- **H2:** r=3 (x∈F_{q^3}), m=2: 6 unknowns, 6 equations, S_3 bidegree (2,2)
  over F_{q^3} (6 scalar F_q equations, degree ≤2 per scalar variable, total
  degree 4).

**Verdict.** Intermediate subfields genuinely reduce equation degree and
increase per-component early rejection (a K-component with |K|=q^r vanishes
with probability q^{-r} instead of q^{-1}), but they enlarge the factor base
and linear algebra: plain exponents are q^4 (H1) and q^6 (H2), worse than
direct ideal q^2 for m=5/6; with double large primes the standard exponents are
q^{8/3} (H1) and q^3=BSGS (H2), still worse than direct q^{5/3}. These
intermediate-base estimates are already the standard Joux–Vitse
"decompositions on E((F_{p^2})^3)" / base-field-change rows, not a new attack.
The full trace-zero variety T_6 (Gorla–Massierer, dimension 5) gives a better
heuristic exponent q^{8/5} than q^{5/3}, but only for E defined over F_q,
requires n=6 composite-degree caveats, and has a much larger degree-≤80,
10-variable, 11-equation system. No combination of traces/norms/Frobenius
orbits or two-stage q^2/q^3 descent gives an exponent or yield-vs-solver win
over direct m=5/6. Exact q=3,5 toys confirm the smaller-degree hybrid solvers
work end-to-end, but all toy index-calculus variants are far slower than BSGS.

---

## 2. Standard literature vs new hybrid content

**Standard / already in the literature (must not be claimed as new):**
1. **Gaudry–Diem extension-field index calculus** E(F_{q^d}), factor base
   x∈F_q, Semaev summation polynomials + Weil descent, heuristic plain
   q^2=n^{2/d} and double-large-prime q^{2-2/d}=n^{(2-2/d)/d}; d=6 gives
   q^{5/3}=n^{5/18}. Reduced arity m=d-1 is the Joux–Vitse suggestion (also
   noted in Gorla–Massierer 2014, Remark 3.3).
2. **Joux–Vitse "Cover and Decomposition Index Calculus" (EUROCRYPT 2012,
   ePrint 2011/020)** explicitly treats towers F_{p^6}–F_{p^2}–F_p and
   F_{p^6}–F_{p^3}–F_p. Their Table 1 lists (with p our q):
   - decompositions on E((F_{p^2})^3): O~(p^{8/3}), memory O~(p^2);
   - direct decomposition on E(F_{p^6}) with base F_p is intractable in
     practice (hidden 2^{O(d^2)} constants, systems degree 16/32);
   - GHS cover + decomposition: for a genus-3 hyperelliptic cover H/F_{p^2},
     decomposition on Jac_H(F_{p^2}) gives O~(p^{5/3}), memory O~(p) using
     **quadratic** systems (6 vars/6 eqs) over F_p; genus-2 cover H/F_{p^3}
     gives O~(p^{5/3}), memory O~(p) with 12 vars/12 eqs quadratic systems.
   The base F_{p^3} degree-2 decomposition is explicitly noted as giving no
   advantage (p^3, generic BSGS). These GHS+decomposition attacks apply only
   to curves admitting a low-genus cover (or isogenous to one); a generic
   prime-order curve E(F_{q^6}) with A,B not in a proper subfield is not of
   this form (also E(F_{q^2}) would be a proper subgroup, so prime n≈q^6 is
   impossible if E is defined over F_{q^2} or F_{q^3}).
3. **Joux–Vitse 2014 symmetrized summation polynomials** and reduced-arity
   m=d-1 / generic F4/F5 elimination are standard.
4. **Gorla–Massierer "Index Calculus in the Trace Zero Variety"
   (arXiv:1405.1059)**: for E/F_q and extension degree n (they treat prime
   n=3,5) the trace-zero subgroup T_n=ker(Tr_{F_{q^n}/F_q}) has size ~q^{n-1}
   and is the F_q-point set of an (n-1)-dimensional variety. Factor base is
   the F_q-points of a curve C cut by n-2 hyperplanes in V_n, size ~q; a
   relation is R=P_0+...+P_{n-2} (n-1 summands), system of 2n-1 equations in
   2(n-1) unknowns over F_q, degrees ≤(n-1)2^{n-2}. Plain heuristic O~(q^2),
   double-large-prime O~(((2n-2)(n-1)2^{n-2}+1 choose 2n-2)^ω (n-1)! q^{2-2/(n-1)}).
   For n=6 the formula gives q^{2-2/5}=q^{8/5}; this is an extrapolation, not
   a theorem in that paper, and n=6 is not prime.

**New in this option only (analysis/toy):**
- Unified (m,r) factor-base/subfield cost model with exact yield, equations,
  degrees, plain/double-large-prime exponents, memory/LA and subset-factor-base
  optimization.
- Exact q=3,5 H1 (3 quartics over F_{q^2}, GCD/root solver) and H2
  (2 biquadratics over F_{q^3}, GCD/root solver) implementations, full-tuple
  component rejection counts, and same-curve/same-walk controls against direct
  m=2 (same curves), existing direct m=5 truth-table solver, and BSGS.
- Obstruction analysis for two-stage q^2/q^3 descent, traces/norms and
  Frobenius orbits; no new asymptotic algorithm is found.

---

## 3. General (m,r) factor-base model and plain exponents

Let V_r⊂F_{q^6} be an r-dimensional F_q-subspace (r=1 F_q; r=2 F_{q^2};
r=3 F_{q^3}; r=4,5 other linear subspaces). Let F_r={P∈E(F_{q^6}):
x(P)∈V_r} with x-orbits; generically about half of x∈V_r give points, so
B_x≈q^r/2 and |F_r|=2B_x≈q^r. For m summands with x_i∈V_r, the Semaev
equation has m·r scalar unknowns and 6 scalar F_q equations. Heuristic yield
per random target R:
\[
p_{m,r}\approx \frac{|F_r|^m}{m!\,N}
          \approx \frac{q^{mr-6}}{m!},\qquad N=q^6
\]
(capped at ~1 when mr>6; this is the ordered-sign/yield convention of
M5_EXT6_TOY; numbers below use B_x≈q^r/2). Plain attempts for B_x+1≈q^r
relations:
\[
A_{m,r}\approx \frac{B_x}{p_{m,r}}
 \approx \frac{m!}{2}q^{6-(m-1)r}\quad (mr\le 6),
\]
and A≈q^r when mr>6 (constant yield). With a per-attempt solver of cost
S_{m,r}(q) F_q-ops and sparse Wiedemann LA on B_x≈q^r columns, plain total
\[
T_{m,r}\approx S_{m,r}(q)\,q^{6-(m-1)r} + q^{2r}\quad (mr\le6),
\]
where the second term is LA (dense toy B_x^3 is negligible only at q=3,5).
If S=q^{o(1)}, the dominant term is max(q^{6-(m-1)r}, q^{2r}).

**Subset optimization (additional refinement).** If one allows an arbitrary
subset of the factor base of size B (not the whole algebraic subspace) and
the solver still runs over V_r with a post-filter, then p≈B^m/(m!N),
attempts for B relations ≈m!N/B^{m-1}, LA B^2; minimizing B^2+N/B^{m-1}
over B≤q^r gives B=q^{6/(m+1)} if 6/(m+1)≤r, else B=q^r. This yields plain
q^{12/7} for direct m=6 (B=q^{6/7}<q), q^2 for m=5 (B=q saturated), q^3 for
H1 (B=q^{3/2}), q^4 for H2 (B=q^2), q^5 for m=2 constrained B=q. Even with
this refinement no intermediate option beats direct m=5/6; it only improves
direct m=6 from q^2 to q^{12/7} and still loses to double-large-prime q^{5/3}.

### Table 1. Balanced and direct options over F_{q^6} (N=q^6, BSGS=q^3)

| option | FB x∈ | m | B_x (|F|) | yield p | plain attempts (B_x rels) | S=q^{o(1)} plain total | LP heuristic exponent | scalar system | deg/var; total |
|---|---|---|---|---|---|---|---|---|---|
| direct m=2 | F_q | 2 | ~q/2 (q) | ~1/(2q^4) | ~q^5 | q^5 (worse than BSGS) | not competitive | 2 vars, 6 eqs | 2; 4 (bideg 2,2) |
| direct m=5 (d-1) | F_q | 5 | ~q/2 (q) | ~1/(120q) | ~60q^2 | q^2 (LA q^2) | yield q^-1 penalty; no q^{5/3} | 5 vars, 6 eqs | 16; 80 |
| direct m=6 | F_q | 6 | ~q/2 (q) | ~1/720 (const) | ~360q | q^2 (LA q^2) | q^{5/3} (Gaudry–Diem) | 6 vars, 6 eqs | 32; 192 |
| H1 (x∈F_{q^2}) | F_{q^2} | 3 | ~q^2/2 (q^2) | ~1/6 (const) | ~3q^2 | **q^4** (LA q^4; rel q^2) | **q^{8/3}** (deg-3 over F_{q^2}) | 6 vars,6 eqs / 3 quartics over F_{q^2} | 4; 12 |
| H2 (x∈F_{q^3}) | F_{q^3} | 2 | ~q^3/2 (q^3) | ~1/2 (const) | ~q^3 | **q^6** (LA q^6; rel q^3) | **q^3 = BSGS** (deg-2 over F_{q^3}) | 6 vars,6 eqs / 2 biquadratics over F_{q^3} | 2; 4 |
| mixed scalar partitions, e.g. (1,1,1,1,2) m=5 or (1,1,2,2) m=4 | union of subspaces | 4 or 5 | ≥q^2 | const if Σr_i=6 | ≥q^2 | LA ≥q^4 if union is FB | no gain | 6 vars,6 eqs | between H1 and direct |

Notes on constants and per-phase costs:
- Yield constants: H2 p≈1/2 is the largest (2 summands, 2! =2); H1 p≈1/6
  (3! =6); direct m=6 ≈1/720; direct m=5 ≈1/(120q); T_6 ≈1/120.
- Preprocessing: field arithmetic polynomial-basis/normal-basis is
  O(r^2 log q) or small; subfield basis/coordinate tables in the toy are
  O(q^6) because of log/exp tables but algebraically O(r^3) linear algebra
  over F_q; factor base enumeration O(|K|·poly(log q)) = O(q^r poly(log q)).
  Solver preprocessing: H2/H1 resultants/GCD per target need no q-dependent
  elimination template (just O(1)-size polynomial arithmetic over K); a
  general Groebner elimination template for H1/H2 has constant size
  (independent of q) but its coefficients are functions of x_R∈F_{q^6}, so
  target specialization is required; toy measured solvers below.
- Memory/LA: direct B_x~q, LA matrix ~q×q sparse (Wiedemann O(q^2) time,
  O(q) sparse matrix memory); H1 B_x~q^2, LA O(q^4) time, memory ~q^2;
  H2 B_x~q^3, LA O(q^6) time, memory ~q^3. Joux–Vitse Table 1 quotes memory
  O~(p^2) for decompositions on E((F_{p^2})^3) and O~(p) for GHS cover+
  decomposition. Using dense Gaussian in the toy is only possible because
  B_x≤70.
- Per-target: the toy solves one target Q directly as the α-column of the
  relation system; no separate individual-log descent phase is implemented.
  In standard index calculus individual log is cheaper than relation
  collection+LA; for a shared fixed factor base, multiple targets would reuse
  the matrix/logs and per-target descent adds work but does not change the
  plain or LP exponents. Preprocessing (curve/factor-base setup, cover/Groebner
  bases) is counted separately above; global log/exp tables are toy-only.
- Double-large-prime exponents listed for H1/H2/direct are the standard
  heuristic formulas with base field Q and extension degree d:
  Q^{2-2/d}. For H1: Q=q^2,d=3 → q^{8/3}; H2: Q=q^3,d=2 → q^3;
  direct: Q=q,d=6 → q^{5/3}. For m=5 reduced arity, the yield loss 1/q is a
  real penalty in the large-prime balance; the plain q^2 benefit (smaller
  system, same LA exponent as m=6) does not translate to a better LP exponent
  without a separate rebalancing argument. All exponents are heuristic.

**Why H1/H2 cannot beat direct asymptotically.** Even though H1/H2 reduce
equation degree dramatically (total degree 12 and 4 vs 80/192; 3/2 K-equations
of degree 4/2), their balanced yield requires B~q^2 or q^3. Then linear
algebra q^{2r}=q^4 or q^6 alone exceeds direct's ideal total q^2 or LP
q^{5/3}; subset optimization does not help (q^3 and q^4 plain). H1 with LP
q^{8/3} is still larger than q^{5/3}=q^{1.667} by q^1; H2's LP exponent q^3
merely equals BSGS. They are valid sub-generic (H1) or generic-level (H2)
attacks for all generic curves, useful as smaller-system practical fallbacks
if direct degree-16/32 systems cannot be solved, but they are not
yield-vs-solver wins relative to the direct ideal model. The real hybrid
practical win in the literature (Joux–Vitse cover+decomposition) is different:
transfer to Jac_H of a low-genus GHS cover over F_{q^2} or F_{q^3}; it keeps
exponent q^{5/3} (same as direct ideal) and memory O~(q), while replacing
degree-16/32 systems by 6 or 12 quadratic equations, at the price of requiring
a coverable curve (or an isogeny walk) and a curve defined over an intermediate
subfield (so not a generic prime-order E(F_{q^6})).

---

## 4. Trace-zero varieties, relative traces, norms, Frobenius orbits, two-stage descent

### 4.1 Full trace-zero variety T_6 (dimension 5)

For E defined over F_q and the extension F_{q^6}/F_q (degree n=6), the trace
map Tr(P)=∑_{i=0}^{5}P^{q^i} is a homomorphism E(F_{q^6})→E(F_q). The
trace-zero variety V_6⊂Res_{F_{q^6}/F_q}(E) has dimension n-1=5 over F_q;
T_6=V_6(F_q) has ~q^5 elements and is isomorphic to E(F_{q^6})/E(F_q) via
φ−id when n is prime (Gorla–Massierer Prop. 2.3); for n=6 composite the
quotient/subfield structure needs extra care (E(F_{q^2}) and E(F_{q^3}) are
also subgroups, and E(F_{q^6}) cannot have prime order ≈q^6 when E is over
F_q). Gorla–Massierer define the factor base as C(F_q) for a curve C in V_6
cut by n-2=4 hyperplanes, size ~q; relations are R=P_0+...+P_4 (5 summands),
giving 6 Semaev equations +5 factor-base equations = **11 equations in 10
unknowns** over F_q, degree bound (n-1)2^{n-2}=5·16=**80**. So the system is
even bigger than direct m=5 (6 eqs/5 vars, degree ≤16/var total 80; here
degree≤80 per equation in 10 variables), while the factor base/LA stays q.
Yield is ~1/5!=1/120 (constant since |T_6|~q^5, |F|~q); attempts ~120q; plain
q^2; double-large-prime formula q^{2-2/(n-1)} with n=6 gives **q^{8/5}**.
This is the only option whose exponent is strictly below direct q^{5/3}
(q^{1.6} vs q^{1.667}; improvement q^{-1/15}), but:
- it requires E/F_q so E(F_q)⊂E(F_{q^6}) is a proper subgroup (no prime-order
  E(F_{q^6}) with n~q^6); the generic prime-order toy curves A,B∉F_q cannot
  use it;
- n=6 is not prime; Proposition 2.7 (equivalence of f_n(X,X^q,...,X^{q^{n-1}})=0
  with T_n) is stated for prime n=3,5 with finitely many torsion exceptions,
  and in characteristic 3 (our toy q=3) n=6 is not separable;
- the degree-80, 11-equation, 10-variable Groebner bottleneck is worse in
  constants than direct m=5's (which already timed out/5s probes in toys);
- even the extrapolated exponent gain is q^{-1/15}, i.e. smaller than the
  constants/feasibility gap, and is not a new hybrid breakthrough.

### 4.2 Relative trace-zero varieties over intermediate subfields

If E is defined over F_{q^2} and one takes the relative trace
Tr_{F_{q^6}/F_{q^2}}, the kernel T_{6/2} has ~q^4 points, dimension 4 over
F_q = 2 over F_{q^2}. Gorla–Massierer over base Q=q^2 with extension degree
n'=3 gives factor base curve C(F_{q^2}) of size ~q^2, relations with n'-1=2
summands (5 equations, 4 unknowns over F_{q^2}, degree≤(n'-1)2^{n'-2}=4).
Plain Q^2=q^4, double-large-prime Q^{2-2/(n'-1)}=Q=q^2 — exactly generic
BSGS for a group of size q^4; no gain over direct q^{5/3}. For tower
F_{q^6}/F_{q^3} (n'=2), T_{6/3} has size q^3 and dimension 1 over F_{q^3};
the GM attack is not applicable/better than generic. Thus relative trace-zero
does not help.

### 4.3 Group traces/norms on a generic prime-order subgroup

For the existing toy curves n is prime ≈q^6, with gcd(n,#E(F_{q^2}))=
gcd(n,#E(F_{q^3}))=1. For any P∈E(F_{q^6}) of order n, Tr_{6/2}(P)∈E(F_{q^2})
satisfies n·Tr(P)=Tr(nP)=O, so Tr(P)=O; similarly Tr_{6/3}(P)=O. The
group-level traces to intermediate subfields are identically zero on the
prime-order subgroup, hence carry no descent information. Norms
N_{F_{q^6}/F_{q^2}}, N_{F_{q^6}/F_{q^3}} are multiplicative on field
elements, not additive on E points; applying trace/norm to x-coordinates
gives non-homomorphic scalar conditions (e.g. Tr_{6/2}(x)∈F_q is one F_q
hyperplane condition, dimension 5 over F_q, so factor base B~q^5 and LA q^{10}:
useless). If E is genuinely defined over an intermediate subfield, Frobenius
orbits act on points, but then subfield subgroups appear and prime-order
E(F_{q^6}) is impossible; x-orbits {±P} already absorb the trivial
Frobenius action on F_q factor-base points.

### 4.4 Frobenius orbits and two-stage q^2/q^3 decomposition

- **Frobenius:** for x∈F_q, q-Frobenius fixes x and sends y to ±y, so
  x-orbits {±P} are Frobenius-stable (already exploited in B_x). For x∈F_{q^2}
  or F_{q^3}, Frobenius orbits are larger, and one could quotient factor-base
  points by Galois orbits, saving only a constant factor r in enumeration/log
  variables (if logs are Frobenius-consistent); the relation system has a
  generic target x_R∉subfield, so the equations are not Frobenius-invariant
  and no variables/equations are removed. A normal basis makes Frobenius a
  cyclic coordinate shift but does not change degree, arity, or Macaulay
  dimensions (already checked in EXT6_INDEX_CALCULUS_TOY).
- **Two-stage descent:** suppose R=Q_1+...+Q_k with Q_i in the intermediate
  factor base F_2 or F_3 (stage 1), and then each Q_i is decomposed into
  direct F_q factor-base points via m=5/6 Semaev equations (stage 2). Stage 2
  targets have x(Q_i)∈F_{q^2} or F_{q^3}, but A,B and the equation are still
  over F_{q^6}: S_{m+1}(x_1,...,x_m,x_{Q_i})=0 still gives 6 scalar
  equations of the same degree 16/32 in m F_q unknowns. Restricting x_R to a
  subfield does not reduce the equation count or degree (only makes some
  target-dependent coefficients lie in a subfield); yield per stage-2 target
  stays ~(q^r)^m/(m! q^6) for x_i∈F_q, i.e. ~1/q for m=5. Each stage-1
  relation needs k=O(1) stage-2 decompositions, multiplying attempts by k;
  final factor base is still F_q (size q), and the stage-2 solver is still the
  hard direct m=5/6 system. If instead F_2/F_3 points are kept as factor-base
  elements, the factor base/LA blows up to q^2 or q^3 as in H1/H2. Thus
  two-stage q^2/q^3 descent is not a win.
- **Mixed scalar partitions:** any relation with summands split among F_q,
  F_{q^2}, F_{q^3} so that total scalar unknowns Σ r_i=6 (e.g.
  1+1+1+1+2 m=5; 1+1+1+3 or 1+1+2+2 m=4; 1+2+3 m=3) has constant yield
  and a 6×6 degree-m system, but the union factor base has size ≥q^2 (if a
  single intermediate summand type is used), so LA is ≥q^4. Treating the
  extra intermediate points as unmatched large primes is standard large-prime
  variation, not a new lower-degree gain.

---

## 5. Exact toy implementation and measurements (q=3,5)

**Instances.** Same generic prime-order curves and deterministic target walks
as `M5_EXT6_TOY`:
- q=3: modpoly [1,0,2,2,0,1,1], A=250, B=669, n=757, direct F_q FB B_x=3
  (|F|=6); intermediate K2=F_{q^2} FB B_x=7 (|F|=14); K3=F_{q^3} FB B_x=15
  (|F|=30).
- q=5: modpoly [3,4,1,3,1,1,1], A=7903, B=12750, n=15619, direct FB B_x=5
  (|F|=10); K2 FB B_x=12 (|F|=24); K3 FB B_x=70 (|F|=140).
Subfield bases (K=F_{q^r} inside F_{q^6}) were built by finding
θ with {1,θ,...,θ^{6/r-1}} linearly independent over K and tabulating K^e
coordinates; 25/25 random reconstruction checks passed for both K2,K3 at q=3,5.
All factor bases enumerated all x∈K_r with rhs square in F_{q^6}; no filter
hidden (fallback y=sqrt(rhs) canonical sign).

**Exact hybrid solvers.**
- **H2 (K3, m=2):** for each x1∈K3 (q^3 slices; 27 at q=3, 125 at q=5),
  write f_3(x1,x2,x_R) as a quadratic in x2 over F_{q^6} with coefficients
  C0,C1,C2 (explicit formula from S_3); decompose each C_k into e=2
  K3-coordinates; solve the two resulting quadratics in x2 over K3 by
  polynomial GCD and K3-root enumeration (roots only when GCD degree ≥1).
- **H1 (K2, m=3):** for each (x1,x2)∈K2^2 (q^4 pairs; 81 at q=3, 625 at
  q=5), compute f_4(x1,x2,x_R,z) as a degree≤4 polynomial in z over F_{q^6}
  via the nested resultant `f4_poly_z`; decompose its coefficients into e=3
  K2-coordinates; solve the three resulting polynomials in z over K2 by
  sequential GCD and K2-root enumeration.
- Algebraic solutions with x_i∈K_r but rhs(x_i) nonsquare in F_{q^6} have
  y_i outside E(F_{q^6}); they are counted as `non_fb_y` and skipped (not
  point relations). Valid x-tuples are checked by trying the 2^{m-1} sign
  patterns and independently adding points (must equal +R; sign flip if −R).
- Validation: H2 solver matched independent full K3^2 enumeration on 8/8
  (q=3) and 3/3 (q=5) random x_R; H1 matched full K2^3 enumeration on 8/8
  (q=3) and 2/2 (q=5); actual-sum Semaev checks 8/8 H2 and 5/5 H1 at both q.
- Early-rejection component scans were exact over the full tuple spaces
  (|K3|^2=|K2|^3=q^6: 729 at q=3, 15625 at q=5) for 2 targets per q.

### Table 2. End-to-end same-curve/same-walk measurements

Dense Gaussian elimination mod n; q=3 BSGS 54 adds/0.31 ms, q=5 BSGS 125
adds/1.08 ms; all our runs solved=True, verified=True ([α]G=Q and
α=α_true), spurious=0, verif_fail=0.

| q | method | B_x (|F|) | cols | attempts | rel. attempts | relations | solver ms/att | LA ms (mat, rank) | total | note |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---|
| 3 | direct m=2 (F_q) | 3 (6) | 4 | 166 | 5 | 5 | 0.049 | 0.08 (5×4,4) | 0.010 s | resdeg avg 7.31, 9 terms |
| 3 | H1 (F_{q^2}, m=3) | 7 (14) | 8 | 13 | 9 | 19 | 35.66 | 0.60 (19×8,8) | 0.470 s | 82 sols (6 non_fb_y), 96 witnesses |
| 3 | H2 (F_{q^3}, m=2) | 15 (30) | 16 | 47 | 25 | 36 | 1.159 | 22.0 (36×16,16) | 0.081 s | 68 sols, 68 witnesses |
| 3 | direct m=5 (M5 output) | 3 (6) | 4 | 11 | 4 | 8 | 12.19 | 0.12 (8×4,4) | 0.15 s | truth-table q^5/att; total incl 0.08s curve search? M5 total 0.15s solver |
| 5 | direct m=2 (F_q) | 5 (10) | 6 | 3095 | 7 | 7 | 0.063 | 0.07 (7×6,6) | 0.231 s | resdeg avg 7.73, 9 terms |
| 5 | H1 (F_{q^2}, m=3) | 12 (24) | 13 | 127 | 15 | 15 | 189.65 | 0.37 (15×13,13) | 24.096 s | 75 sols (0 non_fb_y), 75 witnesses |
| 5 | H2 (F_{q^3}, m=2) | 70 (140) | 71 | 234 | 118 | 151 | 4.458 | 117.7 (151×71,71) | 1.184 s | 299 sols, 299 witnesses |
| 5 | direct m=5 (M5 output) | 5 (10) | 6 | 75 | 6 | 9 | 134.24 | 0.13 (9×6,6) | 10.21 s | truth-table q^5/att; M5 total 10.21s + disclosed 23.04s curve search |

Stage averages per attempt:
- H2 q=3: slices=27, gcd_nontriv=1.45; q=5: slices=125, gcd_nontriv=1.27.
- H1 q=3: pairs=81, pairs_root_comp1=51.0, pairs_common_comp12=13.23,
  pairs_with_solution=6.31; q=5: pairs=625, pairs_root_comp1=398.69,
  pairs_common_comp12=24.17, pairs_with_solution=0.59.
- Direct m=5 q=3/q=5 digit survivors (M5 output): q=5 avg
  605.05,125.33,29.16,7.68,4.13,3.73 out of 3125 for 6 scalar components;
  q=3 82.73,40.45 (pre-fix; corrected 40.73),25.09,13.18,12.27,12.27 out of 243.
- Component scans (2 targets, exact over all tuples):
  - H2 q=3: tuples=729, after 1 K3-component=31 (1/27=0.037), after 2=2
    or 0; H2 q=5: tuples=15625, after 1=138/120 (~1/125=0.008), after 2=0
    or 2.
  - H1 q=3: tuples=729, after 1 K2-component=110/46 (~1/9=0.111), after 2=
    43/0, after 3=31/0; H1 q=5: tuples=15625, after 1=572/725 (~1/25=0.04),
    after 2=18/18, after 3=0/0 (first target's 31 q=3 solutions include
    many tuples whose x_i are not all valid factor-base x, as H1 q=3
    end-to-end `non_fb_y=6` shows; filtering leaves relations).
  Thus a K-component rejects q^{-2} (H1) or q^{-3} (H2) per test instead of
  q^{-1} for a scalar F_q component, but there are only 3 or 2 K-components
  (total 6 scalar equations) and the tuple space is the same q^6; the
  final all-components yield is unchanged, and evaluating a K-component costs
  K=F_{q^r} arithmetic. Early rejection is a constant-factor rearrangement,
  not an asymptotic saving; the GCD/resultant solvers exploit all components
  jointly instead of enumerating tuples.

**Toy timing observations.**
- At q=5, H2 (4.46 ms/att, 1.18 s total) is ~30× faster per attempt and
  ~8.6× faster total than the existing direct m=5 truth-table baseline
  (134.24 ms/att, 10.21 s total), because H2 eliminates the q^6 pair space
  via 125 GCD slices over F_{q^3}; but H2 uses 70 x-orbits (140 signed
  points) vs direct's 5 (10), and still is ~1000× slower than BSGS 1.08 ms
  at q=5. At q=3, H2 0.081 s vs direct m=5 0.15 s; direct m=2 0.010 s.
- H1's iterative pair solver (625 f4_poly_z calls/attempt at q=5; 127
  attempts) takes 24.1 s, dominating the toy runtime; replacing the pair
  scan by a target-specialized elimination template could cut this, but H1's
  factor-base/LA (B~q^2) still does not change its asymptotic exponents.
- None of the toy index-calculus variants beats BSGS at q=3,5; the toy
  confirms correctness and shows the relative per-attempt solver advantage of
  lower-degree hybrid systems, not a practical break or asymptotic win.
- All toy runs use the same deterministic curve/target walks (seed
  20261215+31q for α and 20261215+100q for walk) and same BSGS instance;
  direct m=5 rows are quoted from `m5_ext6_output.txt` on the same fixed
  curves/walk (different solver implementation: truth-table q^5 enumeration).

---

## 6. Verdict, obstruction, and what would refute it

**Verdict (family-specific):**
1. **Intermediate factor bases / base-field descent (H1/H2) are standard
   Joux–Vitse base-change decomposition variants**, not a new asymptotic
   improvement: H1 gives plain q^4, LP q^{8/3}, memory q^2; H2 gives plain
   q^6, LP q^3=BSGS, memory q^3. Both have much smaller-degree equations
   (H2 total degree 4, 6 scalar vars; H1 total degree 12, 6 scalar vars) and
   exact q^{o(1)}-style GCD/resultant solvers over K (toy q=3,5 measured),
   and they beat the existing direct m=5 truth-table baseline in toy time at
   q=5 (H2 1.18 s vs 10.21 s), but their LA/factor-base size and LP exponents
   lose to direct m=5/6 ideal (plain q^2, LP q^{5/3}) by q^1 or more. They
   cannot yield a yield-vs-solver win over direct in the asymptotic model.
2. **Trace-zero variety T_6 (dimension 5)** is the only genuine exponent
   improvement: plain q^2, LP q^{8/5} (vs direct q^{5/3}, gain q^{-1/15}),
   factor base curve size q; but it requires E/F_q (not generic prime-order
   toy curves), n=6 is composite so GM's prime-n theorems/exceptions need
   modification (and char 3 is inseparable for n=6), and its relation system
   is 11 equations in 10 unknowns with degree≤80, much larger in constants
   than direct m=5/6. Relative trace-zero over F_{q^2} gives only generic
   q^2 for T_{6/2} (worse than q^{5/3}); over F_{q^3} gives no gain.
3. **Group traces/norms** to F_{q^2}/F_{q^3} vanish on a generic prime-order
   subgroup (gcd(n, subfield orders)=1), so they cannot split/descent a
   generic DLP; norm/trace conditions on x only define other factor bases
   (hyperplanes/large B) and lose in LA. **Frobenius orbits** save only
   constant factors and do not reduce generic-target equation count/degree.
   **Two-stage q^2/q^3 decomposition** leaves a stage-2 direct m=5/6 system
   of degree 16/32 in F_q with the same yield; it adds O(1) sub-targets per
   relation and no exponent gain. **Mixed scalar partitions** with union
   factor bases have LA ≥q^4.
4. **GHS cover + decomposition (Joux–Vitse standard)** is the practical
   hybrid win in the literature (same exponent q^{5/3}, small quadratic
   systems 6/12 vars, memory O~(q)), but it requires a low-genus cover over
   F_{q^2} or F_{q^3} (E defined over an intermediate subfield, isogeny walk),
   which generic prime-order curves over F_{q^6} with A,B∉subfield do not
   have. It is standard, not new to this option, and was not implemented on
   the existing non-coverable toy curves.

**Obstructions / what would refute this negative conclusion:**
- A specialized elimination template/algorithm for the direct m=5 or m=6
  Semaev system with per-attempt S(q)=q^{o(1)} would immediately dominate all
  hybrid H1/H2 options (plain q^2 and LP q^{5/3}), since they already have
  larger balanced factor bases.
- To beat direct via intermediate fields one needs either (a) a factor-base
  construction with B=o(q) and constant yield with degree≪16 equations, which
  H1/H2 do not provide, or (b) a cover map to a low-genus curve over an
  intermediate subfield that applies to a broad class of curves while keeping
  polynomial-size relation systems; Joux–Vitse's genus-3/2 covers give only
  q^{5/3} (same as direct) for restricted curve classes. A new cover family
  with genus g<3 over F_{q^2} (or genus g<2 over F_{q^3}) would beat q^{5/3};
  none is constructed here.
- For trace-zero T_6, a concrete explicit equation system and a solver
  valid at n=6 (including composite-degree/subfield factors and char>3),
  with measured preprocessing/per-attempt cost below direct m=5/6 constants,
  would make the q^{8/5} exponent practically relevant; without it the
  degree-80 10-variable system is a larger bottleneck than direct m=5.
- For the hybrid toy track, a solver for H1/H2 with preprocessing O(q^a),
  per-target O(q^b) and LA optimized below B^2 (e.g. using Frobenius/orbit
  structure) would be needed to change the exponents; our exact GCD solvers
  already achieve small per-attempt polynomial work and confirm the factor
  base/LA barrier remains.

**Bottom line:** descending through F_{q^2} or F_{q^3} factor bases gives
smaller-degree equations and exact fast hybrid solvers, but not better
yield-vs-solver cost than direct m=5/6 over F_{q^6}; the only standard
exponent gain is the trace-zero variety (q^{8/5} for E/F_q, n=6 caveated)
and the practical constant/degree gain (same q^{5/3}) is Joux–Vitse's
GHS-cover+decomposition on restricted curves. No prime-field ECDLP claim is
made.

## Audit note (`EXT6_HYBRID_DESCENT_AUDIT.md`)

Core equations, counts, yields, exponents, literature formulas, toy claims
verify; rerun 29.56s all deterministic counts/ranks/flags reproduced, timings
within noise. Verified q5 H2 4.458ms/att,1.184s vs direct m5 134.24ms/att,
10.21s (~30x/~8.6x), H1 189.651ms/att,24.096s, all DLPs solved/verified.
Corrections:
1. GHS/JV coverability error: JV requires the cover H over F_{q^2}/F_{q^3},
   not E itself; vulnerable curves live over F_{q^6} with coefficients
   generally outside subfields. Prime-order curves can be JV-coverable;
   generic curves not, for different reasons.
2. Solver overclaim: implemented H1/H2 GCD solvers cost q^4/q^3 per attempt
   (pair/slice scans), not q^{o(1)}. Actual H1 plain total q^6 not q^4; table
   q^4 holds only with unimplemented constant-size elimination solver.
3. Trace/Frobenius conflation: toy curves A,B outside F_q,F_{q^2},F_{q^3};
   group traces to intermediate subfields and Frobenius orbits not defined for
   them. Conditional E/F_q statement fine.
4. Minor: H1 "quartics" misnomer total degree12; Joux-Vitse 2014 symmetrized
   misattributed (Faugere-Huot-Joux-Renault-Vitse 2014); two-stage yield typo
   (q^r)^m should q^m; char3 "n=6 not separable" imprecise (trace isogeny
   inseparable, extension separable); "sub-generic H1" only LP exponent.
