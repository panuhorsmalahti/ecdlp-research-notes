# Bounded-depth arithmetic/Boolean circuit lower bounds for scalar predicates

**Date:** 16 December 2026  
**Idea:** 17 (`FRESH_20_RESEARCH_IDEAS_20261216.md`), after RESEARCH_LOG Sec. 234 and the circuit/algebraic and sparse-Boolean reports (Secs. 66, 132).  
**Scope:** ordinary prime-field ECDLP toy/finite diagnostics and restricted-model theorems for bounded-depth circuits taking point coordinates as input and outputting a scalar bit, a prefix predicate, or a target/verification predicate.  
**Artifacts:** `bounded_depth_circuit_toy.py`, `bounded_depth_circuit_output.txt` (deterministic; captured runtime **10.13 s**, limit 120 s).  
**Verdict:** **negative as an ECDLP/attack route; positive restricted lower bounds and exact tiny synthesis.** No practical sub-rho or `O(n^(1/3))` algorithm follows. In the natural *F_p-arithmetic* model (field inputs `x,y`, rational gates) we prove an unconditional degree/pole-count lower bound: any nonconstant `{0,1}` predicate on the prime-order subgroup needs numerator/denominator degree `>= (n-1)/6`, hence formula size `Omega(n)`, fan-in-2 depth and size `Omega(b)`, and depth-`d` size `s` obeying `s^d >= (n-1)/6` (constant-depth size `Omega(n^(1/d))`, polynomial-size depth `Omega(b/log b)`). For Boolean circuits we prove exact/structural bounds only in restricted models: depth-2 DNF/communication for zero-extended scalar LSB (`(n-1)/6 <= DNF_min <= (n-1)/2`, deterministic communication `>= log2((n-1)/6)`), exact DNF size `n-1` and communication `b+O(1)` for the verification predicate `[1<=s<n and Q=[s]G]`, and a dimension/existence bound for random labelings. General bounded-depth Boolean circuit (AC0/AC0[p]/formula/general) lower bounds for the *actual* ECDLP scalar-bit or verification predicate remain open; none is claimed.

---

## 1. Formal model

### 1.1 Curve, coordinates, encoding

Let `E/F_p: y^2 = x^3 + a x + b` be a smooth elliptic curve over a prime field `F_p`, with prime-order subgroup `<G>` of order `n`, and `n ~ p ~ 2^b`. Put

```
B = ceil(log2 p),   b = ceil(log2 n),   m = 2B.
```

For an affine point `P = [k]G`, `1 <= k <= n-1`, let `z(P) in {0,1}^{2B}` be the concatenation of the canonical `B`-bit expansions of `x(P)` and `y(P)`. Let `S = { z(P) : P = [k]G, 1 <= k <= n-1 }`, so `|S| = n-1`. (The identity `O` has no affine encoding; in the toys `#E(F_p)=n` is prime, so `O` is the only non-affine subgroup point. Since `n` is odd, there is no rational 2-torsion, and `x(P)=x(-P)` with `k` and `n-k` of opposite parity.)

We distinguish two input/output models.

**Model P (point coordinates -> predicate).** Input is `z(P) in {0,1}^{2B}`. Target Boolean predicates are:

- **Scalar bits:** `bit_j(P) = ((k >> j) & 1)` for `j = 0,...,b-1`; `bit_0` is the LSB of `k`.
- **Balanced prefix predicate:** `pref_t(P) = [k < t]` with `t = (n+1)//2` (so exactly `(n-1)/2` affine points are 1 and `(n-1)/2` are 0).
- **Target equality in coordinate input:** `eq_Q(P) = [P = Q]` for a fixed public `Q in <G>`. The toy uses `Q = G` (a single 1-point). As a function on coordinates this is just a singleton; the nontrivial target predicate is Model S below.

**Model S (scalar+point -> target verification predicate).** Input is `(s, z(Q)) in {0,1}^b x {0,1}^{2B}` with `0 <= s < 2^b`, and output

```
V(s,Q) = 1  iff  1 <= s <= n-1  and  Q = [s]G.
```

This is the graph-of-scalar-multiplication predicate `([s]G = Q)`, with `n-1` one-inputs, used in circuit-SAT/algebraic inversion framings.

### 1.2 Promise versus zero-extension

Two semantics must be separated, because `S` is sparse in the `2B`-bit cube (`|S| = n-1 = 2^{b+o(1)}` out of `2^{2B}` strings).

- **Promise-only semantics:** a circuit only has to be correct on `z(P)` for `P in <G>` (and in Model S on the relevant inputs); values on non-points are don't-cares.
- **Zero-extension `f^0`:** the total Boolean function on the full cube defined by `f^0(z) = f(z)` for `z in S` and `f^0(z) = 0` otherwise. In Model S, `V^0(s,z(Q)) = 1` exactly on the `n-1` one-inputs and `0` on all other `(b+2B)`-bit strings. This is the natural total decision problem "`P` lies in `<G>` and the predicate holds" / "`(s,Q)` is a valid scalar-multiplication pair".

The lower bounds in Sec. 3.2-3.3 are for zero-extensions (stated explicitly). Promise-only metrics are computed separately in the toy and can be much smaller; a circuit for a promise problem does not automatically give a circuit of the same size for `f^0` without computing subgroup membership/the promise.

### 1.3 Circuit classes

1. **Boolean depth-2 DNF / CNF.** A DNF is `OR_{r=1}^s T_r`, each `T_r` an AND of literals (variables or negations); a term is exactly the indicator of a subcube of `{0,1}^m`. Size is the number of terms. CNF is the dual (AND of clauses = OR of literals), size = number of clauses. Input negations are free.
2. **Decision trees.** Query coordinate bits adaptively; depth = worst-case number of queried bits; leaves labelled 0/1 (monochromatic subcubes in zero-extension, or constant on the valid points subset in promise-only).
3. **De Morgan formulas.** Fan-in-2 `AND/OR/NOT` formulas; negations pushed to leaves (NNF). Size = number of leaves (literals or constants), gates = leaves - 1.
4. **XOR-AND depth 2.** `f(z) = XOR_{r=1}^s (AND of literals)`; each inner conjunction is a subcube indicator. The **positive-monomial** subclass (no negated literals) is the algebraic normal form (ANF), whose exact minimum size is ANF sparsity (number of nonzero monomials), unique over `F_2`.
5. **General Boolean bounded-depth circuits.** Fan-in-2 `{AND,OR,NOT}` circuits (or unbounded fan-in AC0/AC0[p]) of depth `d` and size `s`. These are the broad classes for which no unconditional lower bound for the actual ECDLP predicates is proved here.
6. **Rational arithmetic circuits over `F_p` (chosen restricted class for a theorem).** Inputs are the two field elements `x,y in F_p` (atomic variables, not their bits), constants are arbitrary elements of `F_p`, gates are `+,-,*,/` with fan-in 2 (and an unbounded-fan-in variant), depth `d`, size `s` = number of gates. Division gates must have nonzero denominator at every evaluated input point in `S`; the output is evaluated in `F_p` and assumed to lie in `{0,1}` on `S`. A formula is the tree-like (no fan-out) special case with `L` leaves; formula size is `L`.

---

## 2. Lower-bound challenges and why the model choice matters

1. **The inverse predicate is sparse on a Boolean cube, while the forward map is easy.** `z(P) -> P` is read off directly; `k -> z([k]G)` has Boolean circuits of size `O(b^3)` schoolbook (`O(b^2 log b)` fast multiplication) from Sec. 66. In the inverse direction, `z(P)` has only `2B = O(b)` bits, and the promise set has `n-1 = 2^{b+o(1)}` points. The trivial zero-extension DNF has one full minterm per 1-point: size `(n-1)/2 = 2^{b-1}` for LSB, or `n-1` for `V`. Thus exponential-in-`b` size is trivially achievable at depth 2; the real question is whether a much smaller (e.g. `poly(b)`) bounded-depth circuit exists. Depth-2 lower bounds of order `n/6` do not rule out depth 3 or larger polynomial-size circuits, and no superpolynomial Boolean lower bound is known for any explicit function in general.
2. **Scalar bits are highly non-algebraic while the forward map is rational.** Over `F_p`, `[k]G` is a rational map of degree `Theta(k^2)` in `k` (division polynomials); conversely the bit `k mod 2` is not a low-degree polynomial/rational function on `E`, as Theorem 1 makes quantitative (degree `Omega(n)`). But coordinate bits are themselves non-algebraic threshold/extraction functions of `x,y`; moving to bit-input Boolean circuits allows comparisons, `mod p` reductions, and bit extraction, none of which the field-arithmetic degree bound controls.
3. **Standard AC0 lower bounds do not transfer.** Håstad/Furst-Saxe-Sipser style lower bounds (parity/MOD functions hard for AC0, size `2^{Omega(m^{1/(d-1)})}`) concern explicit functions on a full cube with a product/permutation structure. A sparse algebraic-curve graph `S` is not parity and has no known restriction embedding parity or a hard MOD function; on the promise set any arbitrary labeling is possible in principle. Counting arguments (number of circuits vs number of functions) only prove existence of hard labelings, not hardness of the specific ECDLP labeling. Promise/off-curve don't-cares further weaken restriction/polynomial-method arguments.
4. **The polynomial method over `F_2` is dimension-limited on a sparse promise.** For `m=2B` input bits, the space of multilinear polynomials of degree `<=d` has dimension `R(m,d) = sum_{i=0}^d C(m,i)`. On `n-1` valid points, a random labeling cannot have promise degree `<=d` unless `R(m,d)` is at least about `n`; solving `R(2B,d) ~ 2^b` gives `d ~ 0.22 b` only (Sec. 3.4). For a specific curve and scalar bit, membership of the truth-table vector in the degree-`<=d` evaluation code is an exact finite linear-algebra test (done in the toy for `m<=8`), not an unconditional asymptotic lower bound for the ECDLP predicate.
5. **A note on the forward/inverse asymmetry.** A small circuit for `k -> z([k]G)` gives no small circuit for `z -> bit_j(k)`; proving the inverse has large Boolean circuits would be a circuit lower bound for an explicit algebraic candidate, far beyond current techniques (analogous in difficulty to proving one-wayness/circuit hardness rather than a routine degree argument). No ETH/SETH-style hardness is invoked (see Sec. 66 caveats).

---

## 3. Rigorous restricted-model lower bounds

### 3.1 Arithmetic rational circuits over `F_p`: degree/pole theorem

**Theorem 1 (arithmetic degree/pole lower bound).** Let `E/F_p` be a smooth plane cubic, `<G>` a prime-order subgroup of odd order `n` with `n-1` affine points `S`. Let `C` be a rational arithmetic circuit over `F_p` with inputs `x,y`, constants in `F_p`, gates `+,-,*,/` (fan-in 2), defined on all points of `S`, whose output on `S` is a nonconstant function `g:S->{0,1}` with `a` zeros and `c` ones, `a+c=n-1`, `a,c>=1`. Let `A(x,y),B(x,y)` be the numerator/denominator polynomials obtained by evaluating `C` (before reduction modulo the curve equation) and let `D_0 = max(deg A, deg B)`. Then

```
D_0 >= max(a,c)/3 >= (n-1)/6.
```

If a gate of `C` at depth `t` has at most `s` inputs (where `s` is a size bound `>=2`), then `D_0 <= s^d`; in particular:

- fan-in 2, depth `d`: `D_0 <= 2^d`, hence `d >= log2((n-1)/6) = b - O(1)` and `size >= log2((n-1)/6) = b - O(1)`;
- unbounded fan-in, depth `d`, size `s` gates: `D_0 <= s^d`, hence `s >= ((n-1)/6)^{1/d}`; for fixed depth `d`, `s = Omega(n^{1/d}) = 2^{Omega(b/d)}`, and polynomial size `s = poly(b)` forces `d = Omega(b/log b)`;
- formula with `L` leaves (fan-in 2, gates `+,-,*,/`): `D_0 <= L`, hence `L >= (n-1)/6 = Omega(n) = 2^{Omega(b)}` and formula depth `>= log2((n-1)/6) = b - O(1)`.

**Proof.** First, the degree bound on gates. Starting from degree-1 inputs/degree-0 constants, induction on depth gives numerator and denominator total degree `<= D_t` at depth `t`: for `+` or `-`, `(A1/B1) +/- (A2/B2) = (A1B2 +/- A2B1)/(B1B2)` has degree `<= D_{t-1}+D_{t-1}`; for `*` and `/` likewise (division swaps numerator/denominator). With fan-in 2, `D_t <= 2D_{t-1}` gives `D_t <= 2^t`. With at most `s` children per gate, `D_t <= s D_{t-1}` gives `D_t <= s^t`. For a formula, induction on leaves gives `D_0 <= L`.

Next, every nonzero polynomial `H(x,y)` of total degree `D` restricts to a nonzero rational function on `E` with at most `3D` zeros on `E(\bar F_p)`: a monomial `x^i y^j` (`i+j <= D`) has pole order `2i+3j <= 3(i+j) <= 3D` at the point at infinity `O` (because `ord_O(x)=-2`, `ord_O(y)=-3`), so `H|_E` has pole divisor degree `<=3D`, which equals the degree of its zero divisor on the smooth projective curve `E`.

Evaluate `C` on `S`: `C(P) = A(P)/B(P)` with `B(P) != 0`. Let `a` points have `C(P)=0`, so `A(P)=0` there; let `c` points have `C(P)=1`, so `(A-B)(P)=0` there. The restriction `A|_E` is not identically zero: otherwise the irreducible curve equation would divide `A`, so `A(P)=0` on all of `S` wherever `B(P)!=0`, giving `c=0`, contradiction. Similarly `(A-B)|_E` is not identically zero, else `A-B` vanishes on `E` and `C(P)=1` on all of `S` (where defined), contradiction. By the zero-count bound, `a <= 3 deg A <= 3 D_0` and `c <= 3 deg(A-B) <= 3 D_0`. Since `max(a,c) >= (a+c)/2 = (n-1)/2`, we get `D_0 >= max(a,c)/3 >= (n-1)/6`. ∎

**Remarks and scope.**

- The theorem applies to every nonconstant `{0,1}` predicate in Model P and Model S when inputs are field elements `x,y`: LSB has `a=c=(n-1)/2`; the balanced prefix has `a=c=(n-1)/2`; equality `[P=Q]` has `c=1, a=n-2`; Model S verification as a function of `(x,y)` for fixed `s` or jointly is also nonconstant and has both values (for joint `(s,Q)` the input includes scalar bits, so it is outside the two-field-variable theorem; the statement applies to predicates of `P` alone).
- Constants in `F_p` and divisions do not evade the bound; intermediate denominators only have to be nonzero on `S`.
- **Tightness of order:** by Riemann-Roch, for a divisor `D` of degree `n` supported on the `n` subgroup points, `l(D) = deg D = n` on a genus-1 curve, so arbitrary values on the `n` points can be interpolated by a rational function with pole divisor bounded by `D` (degree `n`, numerator/denominator total degree `O(n)`). Thus `D_0 = Theta(n)` is order-tight for the degree lower bound; no claim is made that constant-depth circuit size `n^{1/d}` or formula size is tight beyond the degree barrier.
- **What it does not prove:** for unbounded-depth rational circuits the degree bound gives only `size >= Omega(b)` (repeated squaring can create degree `2^Omega(b)` with `O(b)` gates), and it says nothing about Boolean bit-input circuits (where bits of `x,y` are separate Boolean inputs and `mod p`/comparison gates are allowed). It does rule out constant-depth polynomial-size arithmetic circuits over `F_p` (and depth `o(b/log b)` polynomial-size circuits) for scalar bits/target predicates.

### 3.2 Boolean zero-extension scalar LSB: depth-2 DNF and communication bounds

**Theorem 2 (LSB DNF / fooling-set bound).** Let `f_LSB^0: {0,1}^{2B} -> {0,1}` be the zero-extension of `P -> k mod 2` on `<G>` (value 0 outside `S`). Split the input bits into `X`-bits (`x(P)`) and `Y`-bits (`y(P)`). Then:

1. The one-inputs of `f_LSB^0` form a 1-fooling set of size at least `(n-1)/6`: there is a subset `F` of 1-inputs with `|F| >= ceil((n-1)/6)` such that for every distinct `P1,P2 in F`, both cross inputs `(x(P1), y(P2))` and `(x(P2), y(P1))` evaluate to 0.
2. Deterministic communication complexity in the `X|Y` split obeys
   ```
   log2((n-1)/6) <= D(f_LSB^0) <= B,
   ```
   hence `D = Theta(b)` when `B = b + O(1)` and `n = 2^{b+O(1)}`.
3. Minimum depth-2 DNF size obeys
   ```
   ceil((n-1)/6) <= DNF_min(f_LSB^0) <= (n-1)/2.
   ```
   (The upper bound is one full minterm of `2B` literals per odd-`k` affine point.)

**Proof.** There are `M=(n-1)/2` one-inputs (odd `k` in `1..n-1`). For a fixed `x`-value, the curve has at most two points `(x, +/- y)`; if both are in `<G>` they are `P=[k]G` and `-P=[n-k]G`, and since `n` is odd, `(n-k) mod 2 = 1 - (k mod 2)`, so exactly one of them is an odd-`k` point. Hence each `X`-row contains at most one 1-entry. For a fixed `y`-value, the equation `y^2 = x^3 + a x + b` is a cubic in `x`, so there are at most 3 curve points and hence at most 3 one-inputs in any `Y`-column. Choose one 1-input from each nonempty `Y`-column among the one-inputs; this gives `F` with distinct `x` and distinct `y`, of size `|F| >= M/3 = (n-1)/6`.

For distinct `P1=(x1,y1), P2=(x2,y2)` in `F`, `x1 != x2` and `y1 != y2`. The point `(x1,y2)`: if it is not on `E`, its zero-extension value is 0; if it is on `E`, then over `x1` the curve points are `P1` and `-P1` (no `y=0` point in odd-order `<G>`), and `y2 != y1` forces `y2 = -y1` and `(x1,y2) = -P1`, which is an even-`k` affine subgroup point and evaluates to 0. Likewise `(x2,y1)` is 0 or `-P2`, so evaluates to 0. This proves (1). The fooling-set bound for deterministic communication gives `D >= log2|F| >= log2((n-1)/6)` and Alice sending `x` gives `D <= B`. Every DNF term is a subcube, hence a rectangle `A x B` with respect to the `X|Y` partition; if a term contained two distinct points of `F`, the rectangle would contain both cross inputs, which are 0, contradicting that the term is 1 on its subcube. Thus each term covers at most one `F` point, giving DNF size `>= |F| >= (n-1)/6`; the trivial minterm DNF gives `<= M`. ∎

**Remarks.** For tiny `n` the bound is vacuous (`n=3`: `|F|=1`, lower communication 0); the asymptotic statement is `b - O(1)`. The exact toy (Sec. 4) computes both `|F|` and the true minimum DNF for five curves; the finite selected fooling sizes are larger than the worst-case `ceil((n-1)/6)` lower bound but below `M` (e.g. `n=13`: `|F|=4`, lower bound 2, `DNF_min=6=M`). Unlike the total/full-cube parity function, this is a depth-2/communication/fooling-set obstruction, not an AC0 lower bound for general depth.

### 3.3 Model S verification predicate: exact DNF size and communication

**Theorem 3 (verification predicate).** For the zero-extended predicate `V^0(s,z(Q)) = [1<=s<=n-1 and Q=[s]G]` on `m_S = b+2B` bits:

1. The minimum depth-2 DNF size is exactly `n-1`.
2. The `n-1` one-inputs form a 1-fooling set for the partition `s` (Alice) vs `Q`-coordinates (Bob), so deterministic communication obeys
   ```
   log2(n-1) <= D(V^0) <= b,
   ```
   hence `D = b + O(1)` (for `n = 2^{b+O(1)}`, with `n > 2^{b-1}` giving lower `>= b-1`).

**Proof.** The one-inputs are `(s, Q_s=z([s]G))` for `s=1,...,n-1`; they have distinct `s` and distinct `Q_s`. For two distinct one-inputs `(s_i,Q_i),(s_j,Q_j)`, take the hybrid `(s_i,Q_j)`: `s_i` has unique valid target `Q_i`, and `Q_j != Q_i`, so `V^0(s_i,Q_j)=0`; similarly `(s_j,Q_i)` evaluates to 0. The hybrid differs from `(s_i,Q_i)` only in bits where the two one-inputs differ (bits of `s` and bits of `Q`), so it lies in the minimal subcube hull of the two one-inputs. Hence no subcube (DNF term) can be 1-monochromatic on two one-inputs; every one-input needs its own term, so DNF size `>= n-1`; one full minterm per one-input achieves `n-1`. The same hybrids show the one-inputs are a 1-fooling set, giving deterministic communication `>= log2(n-1)`; the protocol where Alice sends the `b` scalar bits `s` and Bob checks the range and `Q=[s]G` gives upper `b`. ∎

**Toy verification.** For all five fixtures `F5, F7a, F7b, F11, F13`, the script verifies the hybrid zeros for every pair of one-inputs (`pairHullOK=True`), and checks `DNF_min=n-1` by exhaustive prime-implicant cover enumeration on the three smallest truth tables (`m_S=8,9`); the `m_S=12` cases (`F11,F13`) are covered by the proof and the pair-hull check. ANF degrees are `m_S-1` (`7,8,8,11,11`) and ANF weights `24,160,76,1116,792`.

### 3.4 Boolean `F_2` polynomial dimension bound (random labelings only)

Let `R(m,d) = sum_{i=0}^d C(m,i)`. Evaluation of degree-`<=d` multilinear monomials on `S` (size `n-1`) maps a space of dimension `<= R(m,d)` into `F_2^{n-1}`. Therefore, for a uniformly random labeling `g:S->{0,1}`,

```
Pr[ g has a degree-<=d extension to the cube ] <= 2^{R(m,d)-(n-1)}   if R(m,d) < n-1.
```

The dimension threshold `d_dim = min{d : R(m,d) >= n-1}` is where arbitrary labelings can be interpolated. With `m=2B`, `B~b`, and `R(2b,d) ~ 2^{2b H(d/(2b))}` (`H` binary entropy), `2H(d/(2b)) = 1` gives `H^{-1}(1/2) ~ 0.110028`, so a random labeling needs promise degree `d >= ~0.2201 b` with high probability (taking `d=(alpha-eps)2b`). This is an existence/average lower bound over random labelings, not a proof about the actual scalar-bit function. Exact promise degrees for the toy actual predicates and controls are computed in Sec. 4; for `m=8`, `n-1=10` or `12`, `R(8,1)=9 < n-1 <= R(8,2)=37`, so degree `<=1` already covers a large fraction of all labelings—tiny-`b` promise degrees are not indicative of cryptographic `b`.

---

## 4. Exact tiny synthesis/truth-table experiment

### 4.1 Fixtures

All curves have prime order `#E(F_p)=n` (so `<G> = E(F_p)`), `B=ceil(log2 p)`, `b=ceil(log2 n) <= 4`, `m=2B <= 8`. The point `[k]G` was enumerated for `k=1..n-1` and verified to cover all affine points and close at `nG=O`.

| fixture | p | a | b_curve | n | B | b | G | #affine | m=2B |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|
| F5 | 5 | 4 | 2 | 3 | 3 | 2 | (3,1) | 2 | 6 |
| F7a | 7 | 1 | 1 | 5 | 3 | 3 | (0,1) | 4 | 6 |
| F7b | 7 | 0 | 5 | 7 | 3 | 3 | (3,2) | 6 | 6 |
| F11 | 11 | 1 | 5 | 11 | 4 | 4 | (0,4) | 10 | 8 |
| F13 | 13 | 1 | 6 | 13 | 4 | 4 | (2,4) | 12 | 8 |

Predicates per fixture: all scalar bits `bit_0,...,bit_{b-1}`, balanced prefix `k < (n+1)//2`, and target `P=G` (26 actual predicate functions total; `bit0`/`bit1` duplicate some prefix/target functions on `F5` because `n=3`). Model S truth tables use `m_S=b+2B in {8,9,12}`.

### 4.2 Exact synthesis methods

- **Zero-extension truth table:** list of length `2^m` (`64` or `256`), with labels on the `n-1` valid indices `x | (y<<B)` and 0 elsewhere.
- **Depth-2 DNF/CNF:** enumerate all `3^m` subcubes (`729` for `m=6`, `6561` for `m=8`), keep inclusion-maximal monochromatic subcubes (prime implicants/implicates), then solve the exact minimum set cover of 1-points (DNF) or 0-points (CNF). Set cover is solved with integer MILP (scipy HiGHS, exact integer optimum) when available, with a pure-Python branch-and-bound fallback; **56 cross-checks** of MILP vs branch-and-bound on `m=6` set-cover calls had **0 mismatches**. All truth tables/prime cubes are exact.
- **Decision-tree depth:** exact DP over all subcubes (`3^m` states) for the zero-extension total function, and exact DP over subsets of the `n-1` valid points for promise-only depth.
- **De Morgan formula leaf size on promise:** exact DP over all `2^{n-1}` Boolean functions on the valid point set (`n-1 <= 12`, at most 4096 states) using bitwise AND/OR closure from constants and variable/negated-variable leaf vectors (cost 1); repeated-square DP gives exact minimum leaf count for every function on the promise set once per fixture (off-promise don't-care). Maximum leaf cost was 7 for all fixtures.
- **`F_2` promise degree:** build bases of evaluations of monomials of degree `<=d` on the valid points and test membership of the target vector by Gaussian elimination; exact `d_min in 0..m`.
- **ANF:** fast Möbius transform of the zero-extension truth table; exact ANF degree/algebraic degree and ANF sparsity (exact minimum positive-monomial XOR-AND size).
- **XOR-AND depth 2 with negated literals:** enumerate all subcube truth-table vectors (`729` for `m=6`, `6561` for `m=8`). For `m=6`, exact minimum size up to 4 terms by meet-in-the-middle (single/double/triple/quadruple XORs; `>4` certifies non-representability with `<=4` terms). For `m=8`, exact test up to 2 terms (`>2` certifies non-representability with `<=2` terms); the pair table for 3/4 terms would have ~21.5M entries and is outside the toy budget. ANF weight gives the exact positive-monomial XOR-AND size for `m=8`.
- **Model S:** exact truth table, ANF, pair-hull/fooling checks for all fixtures, exhaustive prime-implicant DNF enumeration for `m_S<=9`.

### 4.3 Actual Model P metrics (selected; full table in output)

`ones` = number of 1-labels on the promise set; `DNF`,`CNF` = exact depth-2 sizes (zero-extension); `DTtot`,`DTprom` = decision-tree depth (zero-extension / promise); `form` = exact promise De Morgan leaf size; `degProm` = exact `F_2` promise degree; `ANFdeg`,`ANFwt` = zero-extension ANF degree/weight; `xorAND` = exact XOR-AND depth-2 size oracle (see header; `>2` for `m=8` means not `<=2` arbitrary-literal terms).

| fx | pred | ones | DNF | CNF | DTtot | DTprom | form | degProm | ANFdeg | ANFwt | xorAND |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| F5 | bit0 | 1 | 1 | 6 | 6 | 1 | 1 | 1 | 6 | 8 | 1 |
| F5 | k<2 | 1 | 1 | 6 | 6 | 1 | 1 | 1 | 6 | 8 | 1 |
| F5 | P=G | 1 | 1 | 6 | 6 | 1 | 1 | 1 | 6 | 8 | 1 |
| F7a | bit0 | 2 | 2 | 6 | 6 | 1 | 1 | 1 | 5 | 32 | 2 |
| F7a | k<3 | 2 | 2 | 6 | 6 | 1 | 1 | 1 | 5 | 24 | 2 |
| F7a | P=G | 1 | 1 | 6 | 6 | 2 | 2 | 2 | 6 | 32 | 1 |
| F7b | bit0 | 3 | 3 | 7 | 6 | 2 | 4 | 1 | 6 | 12 | 3 |
| F7b | k<4 | 3 | 3 | 7 | 6 | 2 | 4 | 1 | 6 | 12 | 3 |
| F7b | P=G | 1 | 1 | 6 | 6 | 2 | 2 | 2 | 6 | 8 | 1 |
| F11 | bit0 | 5 | 4 | 10 | 8 | 2 | 4 | 1 | 8 | 120 | >2 |
| F11 | k<6 | 5 | 5 | 12 | 8 | 3 | 6 | 1 | 8 | 116 | >2 |
| F11 | P=G | 1 | 1 | 8 | 8 | 2 | 2 | 2 | 8 | 128 | 1 |
| F13 | bit0 | 6 | 6 | 12 | 8 | 3 | 5 | 2 | 7 | 84 | >2 |
| F13 | k<7 | 6 | 6 | 12 | 8 | 3 | 6 | 2 | 7 | 82 | >2 |
| F13 | P=G | 1 | 1 | 8 | 8 | 2 | 2 | 2 | 8 | 64 | 1 |

Other scalar bits (full output): on `F11` DNF `4,4,4,3`; CNF `10,10,10,9`; `form` `4,3,2,3`; `degProm` `1,1,1,2`; ANFdeg `8,8,7,8`; ANFwt `120,80,60,32`. On `F13` DNF `6,6,5,5`; CNF `12,11,12,12`; `form` `5,4,4,7`; `degProm` `2,1,2,2`; ANFdeg `7,7,8,8`; ANFwt `84,56,62,72`. On `F7a` bit2 is one-point DNF1; all quantified metrics vary within the same small ranges.

### 4.4 Growth summary with `b` (LSB / bit0)

| fx | b | B | n | m | ones | DNF | CNF | DTtot | DTprom | form | degProm | ANFdeg | ANFwt | xorAND |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| F5 | 2 | 3 | 3 | 6 | 1 | 1 | 6 | 6 | 1 | 1 | 1 | 6 | 8 | 1 |
| F7a | 3 | 3 | 5 | 6 | 2 | 2 | 6 | 6 | 1 | 1 | 1 | 5 | 32 | 2 |
| F7b | 3 | 3 | 7 | 6 | 3 | 3 | 7 | 6 | 2 | 4 | 1 | 6 | 12 | 3 |
| F11 | 4 | 4 | 11 | 8 | 5 | 4 | 10 | 8 | 2 | 4 | 1 | 8 | 120 | >2 |
| F13 | 4 | 4 | 13 | 8 | 6 | 6 | 12 | 8 | 3 | 5 | 2 | 7 | 84 | >2 |

CNF, `DTtot`, `DTprom` and `form` grow with `b`/`m` over this tiny range (DNF tracks the trivial upper `M=(n-1)/2` except `F11`, where one 2-point monochromatic 1-subcube reduces 5 to 4). `ANFdeg`/`ANFwt` fluctuate (`F11` LSB has high ANF weight 120, `F13` 84). **Only five points with `b<=4`; no asymptotic exponent is fitted or claimed.** For all actual predicates, zero-extension decision-tree depth equals `m` (`6` for `m=6`, `8` for `m=8`): the sparse zero-extended functions require querying all bits in the worst case in these toys; promise depth is much smaller (`1..3`).

### 4.5 Random function controls

For every predicate/fixture, 16 deterministic random permutations of the labels on the fixed valid point set preserve the number of 1s (zero-extended identically), plus structured generator-relabeling controls `labels_u(k)=LSB(u*k mod n)`, `u=1..n-1` for `bit0`.

- **Pooled scalar-bit summary** (actual vs 16-permutation control mean/ranges):

| metric | actual range | actual mean | control range | control mean |
|---|---:|---:|---:|---:|
| formula leaves | [1,7] | 3.125 | [1,7] | 3.152 |
| DNF | [1,6] | 3.312 | [1,6] | 3.270 |
| CNF | [6,12] | 8.562 | [6,13] | 8.508 |
| promise degree | [1,2] | 1.312 | [1,2] | 1.641 |
| ANF degree | [5,8] | 6.688 | [5,8] | 6.684 |
| ANF weight | [8,120] | 42.625 | [8,136] | 42.281 |

- **Control ranks** (fraction of controls with metric `<= actual`; higher = actual larger/harder): formula leaves mean 0.805 (min 0.19, max 1.00); DNF 0.959 (0.38..1.00); CNF 0.921 (0.31..1.00); promise degree 0.728 (0.00..1.00). Examples: `F13 bit0` formula 5 vs controls `[3/5/6]`, CNF 12 vs `[11/12/13]`; `F7b bit0` formula 4 vs `[1/3/4]`, DNF 3 vs `[3/3/3]`; `F11 bit0` formula 4 vs `[3/5/7]` but CNF 10 vs `[10/11/12]`.
- **Interpretation:** actual scalar bits are not smaller/easier than random labelings; across scalar bits their sizes are close to or above control medians (DNF/CNF/formula), while the pooled formula means are nearly equal. The slightly lower actual promise degree (1.312 vs 1.641) is a tiny-promise artifact: with `m=8`, `R(8,1)=9` and `n-1=10/12`, so linear polynomials already cover a large fraction of labelings by dimension; it is not evidence of cryptographic low degree.
- **Generator-relabeling controls:** for `bit0`, actual metrics lie inside the `u=1..n-1` ranges on every fixture (`F11`: form 4 in 3..6, DNF 4 in 4..5, CNF 10 in 10..12, ANFwt 120 in 48..136; `F13`: form 5 in 4..6, DNF 6 in 6..6, CNF 12 in 12..13, degProm 2 in 1..2, ANFwt 84 in 54..88; `F7b` all constant over `u`). No outlier signal.
- **`m=8` XOR-AND note:** all non-singleton actual predicates have `xorAND = >2` (not representable by XOR of `<=2` arbitrary-literal subcubes), while their exact positive-monomial XOR-AND (ANF) weights are `32..128`, matching control weights (`F11` actual 80-120 vs control 28-132; `F13` actual 56-84 vs control 40-88). Exact arbitrary-literal XOR-AND for 3/4 terms at `m=8` is left as the stated scope obstruction (pair table too large), not hidden.

### 4.6 Positive synthesis controls

Full-cube planted functions of coordinate bits `x0` (bit 0 of x), `y0` (bit 0 of y) were fed through the same exact metrics on every fixture:

| control | DNF | CNF | DTtot | ANFdeg | ANFwt | xorAND |
|---|---:|---:|---:|---:|---:|---:|
| `x0` | 1 | 1 | 1 | 1 | 1 | 1 |
| `x0 AND y0` | 1 | 2 | 2 | 2 | 1 | 1 |
| `x0 XOR y0` | 2 | 2 | 2 | 1 | 2 | 2 |

All expected zero-extension values were asserted exact on all five fixtures (the pipeline detects planted depth-2, decision-tree, ANF and XOR-AND circuits). On the promise set, formula leaves are `1` for `x0`, `1..2` for `x0 AND y0`, and `1..4` for `x0 XOR y0` depending on how the small valid set restricts the function (e.g., `x0` is constant on the two F5 points, promise degree 0); this is the expected promise/off-promise distinction.

### 4.7 Model S results

| fx | b | B | m_S | #cube | #ones | minDNF=n-1 | DNFenum(m_S<=9) | log2(n-1) | comm upper b | ANFdeg | ANFwt | pairHullOK |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| F5 | 2 | 3 | 8 | 256 | 2 | 2 | 2 | 1.0000 | 2 | 7 | 24 | True |
| F7a | 3 | 3 | 9 | 512 | 4 | 4 | 4 | 2.0000 | 3 | 8 | 160 | True |
| F7b | 3 | 3 | 9 | 512 | 6 | 6 | 6 | 2.5850 | 3 | 8 | 76 | True |
| F11 | 4 | 4 | 12 | 4096 | 10 | 10 | - | 3.3219 | 4 | 11 | 1116 | True |
| F13 | 4 | 4 | 12 | 4096 | 12 | 12 | - | 3.5850 | 4 | 11 | 792 | True |

Exact DNF enumeration confirms `minDNF=n-1` on `m_S=8,9`; all fixtures satisfy the hybrid-zero/pair-hull conditions; lower communication `log2(n-1)` and upper `b` agree with Theorem 3.

### 4.8 Finite theory checks

- **DNF/fooling bounds for LSB:** selected distinct-y fooling sizes `|F|` are `1,2,2,4,4` for `F5,F7a,F7b,F11,F13` (log2 `0,1,1,2,2`), all inside `[ceil((n-1)/6), M]`; actual DNF minima `1,2,3,4,6` satisfy `ceil((n-1)/6) <= DNF_min <= M` (`M=1,2,3,5,6`); `F11` attains `4<M=5` by grouping two adjacent 1-points, while `F13` attains `6=M`.
- **Arithmetic degree bound numeric:** `D_lb=(n-1)/6` is `0.333,0.667,1.0,1.667,2.0` for `n=3,5,7,11,13`; for `n<=7` the finite bound is trivial (`<=1`), and the meaningful content is asymptotic: `depth >= log2((n-1)/6) = b - O(1)`, `size >= ((n-1)/6)^{1/d}`. The finite toy numbers are not a demonstration of an asymptotic constant.
- **`F_2` dimension thresholds:** `d_dim` (smallest `d` with `R(m,d) >= n-1`) is `1,1,1,2,2` for the five fixtures (`R(6,1)=7`, `R(8,1)=9`, `R(8,2)=37`); actual `bit0` promise degrees `1,1,1,1,2`, actual range over all predicates `[1,1],[1,2],[1,2],[1,2],[1,2]`.
- **Runtime/consistency:** 10.13 s, 245 cached labelings, 56 set-cover cross-checks (0 mismatches), scipy MILP available; deterministic seeds and deterministic exact optima.

---

## 5. Cost/model scope, obstructions, stopping

1. **What is proved versus empirical.**
   - *Proved for all `n` (restricted models):* Theorem 1 (rational `F_p`-arithmetic circuits with field inputs `x,y`), Theorem 2 (zero-extension depth-2 DNF and deterministic communication for LSB), Theorem 3 (Model S verification predicate exact DNF `n-1` and communication `b+O(1)`), Theorem 4/random-labeling dimension bound.
   - *Exact finite synthesis:* all toy tables for five `b<=4` prime-order curves (DNF/CNF/DT/formula leaf size/promise degree/ANF/XOR-AND oracle; Model S pair-hull and exact DNF where `m_S<=9`), positive controls, random/relabeling controls.
   - *Not proved:* any superpolynomial or superlinear lower bound for the *actual* ECDLP scalar-bit/prefix/target predicates in general Boolean bounded-depth circuits (AC0, AC0[p], fan-in-2 depth-`d` circuits, general formulas/circuits). No lower bound for the promise-only Boolean circuit complexity of actual predicates. No claim that actual predicates are random/hard beyond matching the tested controls on five tiny curves.
2. **Obstructions.**
   - **Boolean full class:** Håstad-style AC0 lower bounds need parity/MOD-like structure, which the sparse curve graph does not supply; promise/off-curve don't-cares and `m=2B` sparse support defeat straightforward restriction/polynomial-method arguments. Counting/dimension lower bounds only show existence of hard labelings; proving hardness of this explicit inverse predicate would be a major Boolean circuit lower bound. On the other hand, a hypothetical `poly(b)` depth-`O(1)` Boolean circuit for a scalar bit would be a major structural discovery not excluded by our restricted theorems.
   - **Arithmetic circuits:** Theorem 1 rules out constant-depth/small-size rational `F_p` arithmetic in field inputs `x,y`, but repeated squaring gives degree `2^{Omega(b)}` with `O(b)` gates, so degree alone does not rule out `poly(b)`-size arithmetic circuits of depth `Omega(b)` or `Omega(b/log b)`. It also does not cover Boolean bit-input circuits with comparisons/`mod p` reduction/bit extraction. Extending the degree/pole argument to those models is open and is the natural next falsifiable step if one seeks stronger lower bounds.
   - **XOR-AND arbitrary literals at `m=8`:** exact minimum size is certified only up to 2 terms (full pair table for 3/4 terms ~21.5M states exceeds toy budget); positive-monomial (ANF) exact size and all other exact metrics were computed.
3. **Cost accounting.** Script runtime is ~10.1 s (`245` metric labelings, exact set cover, DP formula costs, truth tables `<= 4096` entries for Model S, `<= 256` for Model P). Preprocessing is tiny; no tables of size `n` from an actual cryptographic curve are built. All computations are diagnostic/theoretical; there is no claimed total-time or memory advantage over Pollard rho (`~n^{1/2}`) or generic methods. **No `O(n^(1/3))` or ECDLP algorithm claim is made.**
4. **Stopping rule.** For the objective "find an attack via bounded-depth circuit lower bounds", stop: the unrestricted Boolean lower bound is open and the restricted arithmetic bound only excludes small-depth small-size algebraic circuits while the exact Boolean predicates behave like random functions in every tested complexity measure. Record the restricted theorems and exact finite diagnostics; do not spend further effort on toy curve sweeps without a new mathematical lower-bound technique.

---

## 6. Files and reproduction

- `BOUNDED_DEPTH_CIRCUIT_OPTION.md` — this report (no existing files modified).
- `bounded_depth_circuit_toy.py` — deterministic exact toy: fixtures, truth tables, prime-subcube DNF/CNF exact covers, decision-tree DP, promise De Morgan formula DP, `F_2` promise degree, ANF, XOR-AND meet-in-the-middle oracle, Model S checks, controls, theorem checks.
- `bounded_depth_circuit_output.txt` — captured output including per-fixture actual metrics, positive controls, random/relabeling controls, Model S results, theory checks, and runtime (~10.13 s).

Reproduce (PowerShell or cmd, Python 3; optional scipy provides HiGHS MILP and otherwise the pure-Python exact branch-and-bound fallback runs):

```powershell
python bounded_depth_circuit_toy.py
```

**Final verdict:** bounded-depth circuit framing yields genuine restricted-model lower bounds (arithmetic rational `F_p` circuits: degree `>= (n-1)/6`, formula size `Omega(n)`, depth `Omega(b)`, size/depth tradeoff `s^d >= (n-1)/6`; Boolean zero-extension depth-2/communication: LSB `DNF_min` between `(n-1)/6` and `(n-1)/2` and communication `b-O(1)`, verification `DNF_min=n-1` and communication `b+O(1)`) and exact tiny synthesis showing no low-complexity collapse relative to random controls, but **no unrestricted Boolean bounded-depth circuit lower bound for the actual ECDLP predicate and no ECDLP/`O(n^(1/3))` speedup**. **Negative for the attack objective; record restricted theorems as the surviving positive result.**

## Audit note (`BOUNDED_DEPTH_CIRCUIT_AUDIT.md`, restricted bounds/negative verdict stand)

Rerun9.95s script/11.6 wall identical output mod runtime; Theorems1-3 degree/pole/
zero-count/conversions/zero-ext LSB/ModelS exact DNF/communication verified; F2
random-labeling average bound existence-only; fixtures/covers/DP/ANF/XOR-AND/
controls reproduce; pure-Python set-cover matched m8. Corrections:
1. d_dim=min{d:R(m,d)>=n-1} is NOT arbitrary-labeling interpolation threshold;
   actual evaluation ranks rank_1=2,3,4,7,8 five fixtures, true rank thresholds
   1,2,2,2,2 vs d_dim1,1,1,2,2; F7a bit2/F7b P=G degProm2 despite d_dim1.
   Random-labeling probability bound still correct.
2. "Max leaf cost7 all fixtures" false per-fixture1,2,4,7,7 (global7).
3. F11 ANF-weight non-singleton 32..120 not80-120; overall non-singleton m8
   32..120 (128 only singleton F11 P=G).
4. RR tightness should use divisor nO/disjoint from S not poles supported on
   subgroup points; Theta(n) stands.
5. Unbounded fan-in gate count convention (s+2)^d or fan-in<=s; asymptotics same.
6. Minor control ranks over all26 predicates/"not smaller than random" overstates
   slightly lower pooled means;(n-1)/2=2^{b-1} not exact; ModelS fixed-s/joint;
   missing Thm4 label/header typo; Sec252 exact enumeration only m_S<=9.
No unrestricted Boolean LB/promise-only LB/ECDLP/O(n^(1/3)) claim.
