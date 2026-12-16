# Nontrivial central extensions from elliptic chord geometry — smallest exact falsifiable study

**Files (new only; no existing file modified):**

- `CENTRAL_EXTENSION_CHORD_OPTION.md` (this note)
- `central_extension_chord_toy.py`
- `central_extension_chord_output.txt`

**Reproduction (from `workspace`):**

```text
python central_extension_chord_toy.py > central_extension_chord_output.txt
```

The recorded run on Python 3.13.14 (Windows, numpy 2.5.5) took **50.84 s** inside the
script (51.15 s wall including interpreter start), exit code 0; all numbers are
deterministic (runtime varies modestly with machine load). The script uses exhaustive
orbit tables for diagnostics only. **No `O(n^(1/3))`, sub-rho, or practical ECDLP claim
is made.**

---

## 0. Verdict

1. **The exact cohomological extraction theorem is verified.** For a symmetric normalized
   `F_n`-valued 2-cocycle on the prime-order group, `Lambda_c(P)=pr_2([n]_star(P,0))` is a
   homomorphism and `k = Lambda_c(Q)/Lambda_c(G)` whenever `Lambda_c(G) != 0`. The carry
   cocycle `c_carry(P_i,P_j)=floor((i+j)/n)` is symmetric, normalized, satisfies the cocycle
   identity on all `n^3` triples on every fixture, has `Lambda_c(G)=1`, and recovers the
   target scalar. Every coboundary has `Lambda=0` (checked explicitly), hence is useless.
2. **Codex's preliminary diagnostics are independently reproduced.**
   - 16-feature constraint rank with third argument `G` is **16/16** on all five fixtures
     (`E11_13`, `E17_11`, `E23_31`, `T101`, `T211`): no nonzero cocycle lies in the tested
     span. Adding the scalar carry gives kernel dimension 1 with `Lambda(G)=1`; the planted
     carry is detected exactly and is not in the 16-feature evaluation span.
   - Exact chord geometry with canonical unordered triples, repeated/tangent rows, no
     vertical nonidentity triples, and unique line pairs reproduces the lookup ranks
     **T101 305 -> 306 / 505 -> 506** and **T211 645 -> 646 / 1065 -> 1066**. Small-fixture
     lookup ranks are also reported.
3. **Minimum-rank completion.**
   - `E11_13`: exact `r=0` infeasible (RREF); exact `r=1` feasible with an explicit point
     potential and rank-1 factor tables; hence min rank = 1 exactly and `r=2,3` feasible by
     monotonicity.
   - `E17_11`: exact `r=0` infeasible; the line-incidence bipartite graph is a forest
     (cyclomatic 0), so `u=0` has a constructive exact rank-1 completion; min rank = 1
     exactly and `r=2,3` feasible by monotonicity.
   - `E23_31`: exact `r=0` infeasible; **exact `r=1` infeasible** by an explicit dual
     obstruction certificate: a linear combination (support 443) of the 510 fully
     specified `2x2` `K_{2,2}` minors equals the constant `1` in `F_31[u_2,...,u_30]`
     (minor coefficient-matrix rank 462/466 monomials). `r=2,3` are **not decided
     exactly** here: K33 cubics do not linearly span 1 (rank 66), and the time-capped z3
     bounded search returned `unknown(timeout)` (clearly marked inconclusive, not a proof).
4. **Every rank-1 survivor is rejected on cost, not on associativity.** On `E11_13` and
   `E17_11`, the rank-1 chord fit **does** extend to a fully valid symmetric normalized
   binary cocycle: setting vertical pairs to `1`, it agrees with `c_carry` on all `n^2`
   pairs (mismatch 0), satisfies the cocycle identity on all `n^3` triples, has
   `Lambda_c(G)=1`, and recovers `k` exactly. However its factors are unrestricted
   length-`p` lookup tables (`E11` also uses a length-`n` point-potential table), found
   using scalar labels / exhaustive orbit tables. This is the circular table-lookup
   object that the pre-registered rule rejects; it is not a compact arithmetic formula.
5. **Stopping rule triggered.** Low rank survives only through unrestricted length-`p`
   lookup functions and exhaustive scalar labels (conditions 2 and 4; no structural
   formula, condition 5); `E23_31` already has exact min rank at least 2 and no compact
   certificate survives at `r=1`. Condition 1 (rank growing already on smallest fixtures)
   is **not** observed — `E11_13` and `E17_11` have min rank 1 because they are tiny /
   underdetermined — but the other stopping conditions suffice. Proceed to Priority 2.

---

## 1. Exact algebra: symmetric cocycles, extension star, `Lambda_c`, extraction

Let `E/F_p` have odd prime order `n` (all five fixtures do), `G` a generator,
`Q=[k]G`, and identify `H=E(F_p) \cong Z/nZ` with `G`. All computations of the kernel are
in the additive group `F_n=Z/nZ`.

### 1.1 Definition and group law

A map `c:H x H -> F_n` is a normalized symmetric 2-cocycle if

```text
c(P,O) = c(O,P) = 0,
c(P,R) = c(R,P),
c(P,R) + c(P+R,S) = c(R,S) + c(P,R+S)   for all P,R,S in H.
```

Define on `H x F_n`

```text
(P,u) star (R,v) = (P+R, u+v+c(P,R)).
```

- `(O,0)` is the identity because `c(P,O)=c(O,P)=0`.
- `star` is commutative iff `c` is symmetric.
- `(P,u) star ((R,v) star (S,w))` has second coordinate
  `u+v+w+c(P,R)+c(P+R,S)`; the other association has
  `u+v+w+c(R,S)+c(P,R+S)`. Thus **associativity is exactly the cocycle identity**.
- `(-P, -u-c(P,-P))` is the inverse of `(P,u)`, so `A_c=H star F_n` is a finite abelian
  group, an extension of `H` by the central kernel `{O} x F_n \cong F_n \cong Z/nZ`.
  The corresponding class lies in `H^2(H,F_n)` with trivial action; symmetric `c`
  represents the symmetric/quadratic refinement data of the extension.

### 1.2 Coboundaries are useless

For any `f:H -> F_n` with `f(O)=0`, put

```text
c_f(P,R) = f(P)+f(R)-f(P+R).
```

This is symmetric, normalized, and satisfies the cocycle identity. The map
`(P,u) -> (P, u+f(P))` is an isomorphism from `(A_{c_f},star)` to the split product
`(P,u)*(R,v)=(P+R,u+v)`. Hence `c_f` is a coboundary and represents the zero class.

### 1.3 The functional `Lambda_c` and extraction

Define

```text
Lambda_c(P) = pr_2([n]_star(P,0)).
```

Unrolling the group law gives, for `P` of exact order `n`,

```text
[n]_star(P,0) = (O, sum_{m=1}^{n-1} c(mP,P)).
```

**Proposition (homomorphism).** `Lambda_c:H -> F_n` is a group homomorphism.

*Proof.* In any abelian group, `[n]` is a homomorphism. Let
`x=(P,0)`, `y=(R,0)`. Then

```text
[n]_star((P,0) star (R,0)) = [n]_star(P+R, c(P,R))
    = (O, n*c(P,R) + Lambda_c(P+R)).
```

On the other hand, since the extension group is abelian and `[n]` is a homomorphism,

```text
[n]_star(x star y) = [n]_star(x) star [n]_star(y)
    = (O,Lambda_c(P)) star (O,Lambda_c(R))
    = (O, Lambda_c(P)+Lambda_c(R)),
```

using `n*c(P,R)=0` in `F_n` and `c(O,O)=0`. Comparing second coordinates gives
`Lambda_c(P+R)=Lambda_c(P)+Lambda_c(R)`. ∎

**Proposition (coboundary invisible).** If `c=c_f`, then `Lambda_c=0`.

*Proof.* Telescoping the sum:
`sum_{m=1}^{n-1} [f(mP)+f(P)-f((m+1)P)] = f(P)-f(nP)+(n-1)f(P) = n f(P) = 0`
in `F_n` (with `nP=O`, `f(O)=0`). Equivalently from the isomorphism above,
`(O,Lambda_c(P)) = phi([n]_star(P,0))` is `(O, n f(P))=(O,0)`. ∎

**Extraction theorem.** If `Lambda_c(G) != 0` in the field `F_n` (n is prime), then for
`Q=[k]G`,

```text
Lambda_c(Q) = Lambda_c([k]G) = k Lambda_c(G),
k = Lambda_c(Q) * Lambda_c(G)^{-1} mod n.
```

This is exact and requires only `O(log n)` `star` operations (binary doubling of
`(G,0)` and `(Q,0)`), i.e.

```text
T_eval = C_build + O(log n) * ( C_c + poly(log n) ),
```

where `C_c` is the cost of one public evaluation of `c`; a successful construction needs
`C_build + C_c <= B^{1+o(1)}` with `B=n^{1/3}`.

### 1.4 Positive control: the scalar carry cocycle

With canonical representatives `i,j in {0,...,n-1}`, define

```text
c_carry(P_i,P_j) = floor((i+j)/n)  (mod n),   P_i=[i]G.
```

It is symmetric and normalized; the identity is the ordinary carry cocycle of
`Z/n^2` (the extension `0 -> Z/n -> Z/n^2 -> Z/n -> 0` is cyclic and nonsplit). The
script checks the cocycle identity on all `n^3` triples for every fixture and the
exact formula `Lambda_carry(P_i)=i mod n` (hence `Lambda_carry(G)=1`, recovering
`k=37` on `T101` and `k=73` on `T211` for their public targets; small fixtures use
`k=4`), with all checks passing. Its evaluation uses scalar labels, hence is circular.

### 1.5 Distinction from Prym defects and discrete divergence

- **Prym section/cocycle transfer (Sec.126–129):** the discrepancy
  `Delta(P,Q)=g(P+Q)-g(P)-g(Q)` takes values in the Prym elliptic curve `E'(F_p)`
  (full group of order `n'` coprime to `n`), and is by construction a coboundary
  `Delta = delta(-g)` for the section `g`. Its non-additivity measures failure of `g`
  to be a homomorphism; it is not a nontrivial `F_n`-valued class, has no kernel
  exponent `n` multiplication test, and the extraction `k=Lambda(Q)/Lambda(G)` does not
  apply. There `g(P)` is computable pointwise but `Delta` is unavoidable/full-size;
  here the missing object is a publicly evaluable **nontrivial central extension class**
  whose `n`-th power homomorphism reveals `k`.
- **Discrete divergence (Sec.160s/earlier):** that programme solves a difference
  equation `D_G u = D_Q v` with `(D_A f)(P)=f(P-A)-f(P)` and recovers `k` from the ratio
  of global sums `sum_P u(P) / sum_P v(P)`. It is an additive telescoping identity with
  no central extension, no symmetric cocycle, and no multiplication-by-`n` functional.
  Here the extraction is `[n]_star` in a non-split abelian extension and succeeds only
  if the extension class is nonzero; coboundaries give `Lambda=0`.

---

## 2. Chord geometry and the low-rank completion formulation

### 2.1 Triples, lines, and the carry RHS

For each fixture `E(F_p)=<G>` prime order `n`, enumerate unordered triples of nonzero
indices `i <= j <= k`, `i+j+k = 0 mod n`. For such a triple:

- `i+j+k in {n, 2n}` and `w(i,j,k)=(i+j+k)/n in {1,2}`.
- On the elliptic curve, the three points `P_i,P_j,P_k` are collinear. If two indices
  coincide (`i=j` or `j=k`), the line is the **tangent** at the repeated point; no
  nonidentity triple is vertical (a vertical line meets `E` at `P,-P,O`, and `O` is
  excluded). The script verifies all line incidences, tangency slopes, and that
  `w(i,j,k)-1 = floor((u+v)/n) = c_carry(P_u,P_v)` for **all three** pair choices
  `{u,v}` in the triple.
- The line is represented by canonical `(m,h) in F_p^2` for `y=m x+h`; a generic
  `line_of_pair` returns `('V',x)` for vertical, `('T',m,h)` for tangent, `('S',m,h)`
  for secant. Observed nonidentity triples have `vertical=0`, and every observed
  `(m,h)` pair occurs for exactly one triple (`line_collisions=0` in all fixtures).

Counts (also in output):

| fixture | `p` | `n` | triples | distinct | tangent/repeated | vertical | unique lines |
|---|---:|---:|---:|---:|---:|---:|---:|
| E11_13 | 11 | 13 | 28 | 16 | 12 | 0 | 28 |
| E17_11 | 17 | 11 | 20 | 10 | 10 | 0 | 20 |
| E23_31 | 23 | 31 | 160 | 130 | 30 | 0 | 160 |
| T101 | 101 | 107 | 1908 | 1802 | 106 | 0 | 1908 |
| T211 | 211 | 227 | 8588 | 8362 | 226 | 0 | 8588 |

For an arbitrary function `L` on observed lines and potentials `u_i`, the chord
equation is

```text
w(i,j,k) = u_i + u_j + u_k + L(m_{ijk}, h_{ijk})   in F_n.      (C)
```

Changing `u_i` to `u_i + alpha*i` leaves the right side unchanged because
`i+j+k = 0 mod n`; this is the exact gauge kernel (rank of the point-incidence matrix
is `n-2` on every fixture). A general section change of a binary cocycle shifts it by a
coboundary `c_f(P,R)=f(P)+f(R)-f(P+R)`, which is invisible to `Lambda_c`; equation (C)
does not claim to parametrize all section changes. Conversely, if (C) holds on all
unordered triples and one extends a binary function by

```text
c(i,j) = u_i+u_j+u_k + L(m,h) - 1    (k=-i-j, i+j != 0),
c(i,0)=c(0,j)=0,   c(i,-i)=1 (vertical),
```

then on unobserved/nonvertical pairs it is forced to equal `w-1=c_carry(i,j)` for every
pair because every nonvertical rational pair lies on exactly one nonidentity triple.
Only the full verification (`symmetry`, `normalization`, all `n^3` cocycle identities,
extraction) is a proof of a binary cocycle; the chord condition alone is only a
necessary condition for a low-rank completion matching the carry RHS.

### 2.2 Necessary lookup-span diagnostic

For arbitrary lookup functions `u_i`, `f1(m)`, `f2(h)` (and optionally `f3(h+m)`,
`f4(h-m)` with arithmetic in `F_p` on slope/intercept keys), collect the linear system
in the unknown function values. Exact ranks over `F_n` at the row space (numpy int32
Gaussian elimination, reduced mod `n`) give:

| fixture | 2-proj cols | 2-proj rank | orig aug | perm-RHS aug | random-RHS aug | 4-proj cols | 4-proj rank | orig aug | perm-RHS aug | random-RHS aug |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| E11_13 | 34 | 26 | 26 | 27 | 27 | 56 | 28 | 28 | 28 | 28 |
| E17_11 | 39 | 20 | 20 | 20 | 20 | 64 | 20 | 20 | 20 | 20 |
| E23_31 | 76 | 73 | 74 | 74 | 74 | 122 | 117 | 118 | 118 | 118 |
| T101 | 308 | 305 | 306 | 306 | 306 | 510 | 505 | 506 | 506 | 506 |
| T211 | 648 | 645 | 646 | 646 | 646 | 1070 | 1065 | 1066 | 1066 | 1066 |

`perm-RHS` randomly permutes the RHS entries (preserving the `{1,2}` multiset);
`random-RHS` uses independent uniform values in `F_n` as an altered-RHS control.
On `E11/E17` the tiny systems are row-full at some ranks, so arbitrary RHS is also
consistent; on `E23/T101/T211` the augmented rank increases by 1 as expected.
**All Codex targets are matched exactly:** T101 `305->306`, `505->506`; T211
`645->646`, `1065->1066`. (The `E17` 2-projection and `E11/E17` 4-projection full-row
ranks mean these lookup spaces can fit any RHS on 20/28 rows — a small-fixture
underdetermination, not a cocycle.)

### 2.3 Non-separable low-rank line functions

Replace `L(m,h)` by

```text
L(m,h) = sum_{nu=1}^r a_nu(m) b_nu(h),    a_nu: slopes -> F_n, b_nu: intercepts -> F_n.
```

A partial matrix on specified `(m,h)` entries can be completed to rank `<= r` over
`F_n` iff there exist vectors `a_m,b_h in F_n^r` (one per distinct observed slope /
intercept) with `a_m . b_h = value` on every specified entry; this is used as the exact
definition of `rank<=r` completion (unspecified entries are free and then determined by
the bilinear form). Equation (C) becomes

```text
a_m . b_h = w(i,j,k) - u_i - u_j - u_k   for every triple.      (R_r)
```

Exact `r=0` is tested by RREF: `w in im A_u` iff `rank([A_u|w])=rank(A_u)`.
For `r=1`, `(R_1)` says on the bipartite slope/intercept graph every cycle has equal
alternating products (with zero-pattern consistency); a forest is always completable.
For `r=1` on a fully specified `K_{2,2}`, each `2x2` minor
`z_{11}z_{22}-z_{12}z_{21}=0` is a quadratic polynomial in the effective potentials
`u_2,...,u_{n-1}` (gauge `u_1=0`). Any linear combination of these polynomials equal to
`1` is an exact certificate that no `u` admits a rank-1 completion.

---

## 3. Minimum-rank results (`E11`, `E17`, `E23`)

All three fixtures satisfy exact RREF `rank([A_u|w])=rank(A_u)+1`, so `r=0` is
impossible and minimum rank is at least 1.

| fixture | T | M x H | bipartite components | cyclomatic | exact r=0 | exact r=1 | r=2,3 status | survivor / certificate |
|---|---:|---:|---:|---:|---|---|---|---|
| E11_13 | 28 | 11x11 | 1 | 7 | infeasible exact (11 -> 12) | **feasible exact**, min rank = 1 | feasible exact by monotonicity | explicit `u` witness + rank-1 factor tables (`M=11,H=11`), all 28 rows verified |
| E17_11 | 20 | 14x15 | 9 | 0 (forest) | infeasible exact (9 -> 10) | **feasible exact**, min rank = 1 | feasible exact by monotonicity | constructive forest propagation with `u=0`; all 20 rows verified |
| E23_31 | 160 | 23x23 | 1 | 115 | infeasible exact (29 -> 30) | **infeasible exact** | bounded/inconclusive (not a proof) | K22 dual certificate: sum lambda minor = 1; rank minors 462/466, support 443 |

Details:

- **E11_13 witness:** `u_1=0`, `u_2..u_12 = [3,4,8,2,0,4,0,5,0,8,11]` mod 13. Computing
  `z_t = w_t - u_i-u_j-u_k` and propagating factors on the tree gives rank-1 tables
  `a_m,b_h` with `a_m b_h = z_t` on all 28 triples. The induced binary cocycle (with
  vertical value 1) has 0 symmetry, 0 normalization, 0 cocycle violations over all
  `13^3` triples, 0 mismatch with `c_carry`, `Lambda(G)=1`, and recovers `k=4` exactly.
- **E17_11 forest:** 9 components, cyclomatic number `20-14-15+9=0`. With `u=0`,
  propagate factors along each tree from any nonzero edge; all 20 triples fit exactly
  rank 1. The induced binary cocycle over all `11^3` triples has 0 symmetry/normalization/
  cocycle violations, 0 mismatch with `c_carry`, `Lambda(G)=1`, recovers `k=4`.
  **No point-potential table is needed here (`u=0`), but the two line-factor tables
  still have length at most `p=17` and were found from scalar-labelled triples.**
- **E23_31 rank-1 certificate:** there are 510 `K_{2,2}` subgraphs; their `2x2` minors
  span a 462-dimensional subspace of the 466 monomials of degree <= 2 in
  `u_2,...,u_30`, and the constant polynomial `1` lies in that span. Solving the
  transpose linear system over `F_31` produces explicit coefficients `lambda_i`
  (443 nonzero terms; first terms printed in output) with
  `sum_i lambda_i * minor_i = 1` verified exactly. Evaluating at any
  `u in F_31^29` would give `0=1`; hence no rank-1 completion exists, exact.
  - **Planted rank-1 control:** with deterministic planted `u`, `a_m`, `b_h`,
    `w_pl = sum u + a_m b_h` has an explicit rank-1 witness; the same certificate
    solve returns "constant in span = False" (as it must), and every K22 minor vanishes
    at the planted `u`.
  - **Planted rank-2 and rank-3 controls:** explicit factor tables plus potentials were
    constructed and the equation was verified on all 160 triples (feasibility by
    explicit witness; not a solver test for the original RHS).
  - **Altered random RHS:** replacing `w` by independent random values in `F_31` also
    gives rank 462 minors and `1` in the span (support 443); this is an altered-RHS
    diagnostic, not a cocycle and not evidence for the original RHS.
  - **r=2,3:** no exact certificate or witness was obtained. The 66 `K_{3,3}` cubic
    minors are linearly independent and do not linearly span `1` (rank 66, e0 not in
    span), so the rank-1 style certificate does not extend. A deterministic z3
    bitvector formulation of `(R_r)` with direct finite-field arithmetic and a 2500 ms
    timeout returned `unknown(timeout)` for both `r=2` and `r=3`; this is a **bounded
    search, inconclusive, not an impossibility proof**. Thus the exact minimum rank on
    `E23_31` is only known to be `>=2`; `T101/T211` were not min-rank-tested beyond the
    lookup diagnostics (not feasible within the toy's exact-algebra budget).

**Survivor rejection (requirement 4).** Both survivors on `E11_13` and `E17_11` are
valid symmetric cocycles and pass extraction, but their factors are arbitrary lookup
tables on `p` slope/intercept labels (plus a length-`n` potential table on `E11`). Even
if table lookup is treated as `O(1)` RAM access, storing/constructing the tables costs
`Theta(p) ~ Theta(n)` and the tables were obtained using scalar labels and the complete
orbit/chord enumeration. This violates `C_build+C_c <= B^{1+o(1)}`; no public compact
arithmetic formula for `a_nu(m), b_nu(h)` or `u_i` was found. We therefore **reject**
the survivors rather than claiming a cocycle representation.

---

## 4. Controls and checks performed

1. **Scalar carry positive control:** full symmetric normalized cocycle check on all
   `n^3` triples for each fixture; `Lambda(P_i)=i`; extraction recovers target `k`
   (`37` on T101, `73` on T211, `4` on small fixtures); not a coboundary
   (`Lambda(G)=1`).
2. **Coboundary control:** `c_f(P_i,P_j)=f(i)+f(j)-f(i+j)` with `f(i)=i^2 mod n`,
   `f(0)=0`; symmetry/normalization/cocycle checked (all triples on `n<=107`), and
   `Lambda_{c_f}(P)=0` for all tested/all small points, so denominator zero and trivial
   class.
3. **16-feature span:** rank 16/16 on all five fixtures; adding carry leaves rank 16
   and creates a 1-dimensional kernel (the carry direction); carry is not in the
   16-feature evaluation span (`eval rank 16 -> 17`). Feature list is given in output.
4. **Lookup diagnostics:** permuted RHS and independent random RHS controls compared
   row-for-row with original RHS (table above); coefficient ranks unchanged and
   augmented ranks behave as altered non-cocycle RHS.
5. **Planted low-rank controls:** rank 1 + potentials on E23 with exact zero-minor
   witness and negative certificate test; rank 2/3 + potentials explicit witnesses
   verified on all 160 rows.
6. **Generator / coordinate change controls:** on E11_13 and E23_31, replacing
   `G -> [2]G` preserves both 2-projection and 4-projection lookup ranks and augmented
   ranks; coordinate scaling `(x,y)->(2^2 x, 2^3 y)`, which maps the curve to
   `(a',b')=(5,10)` on E11 and `(11,18)` on E23, also preserves the ranks and the exact
   `r=0` infeasibility. (Scaled curve point orders and incidences were verified.)
7. **Geometry normalization:** all repeated/tangent rows verified against derivative
   slope; vertical count 0; each line passes through all three intersection points;
   line pairs are unique (`line_collisions=0`); unordered triple conventions and
   canonical RHS `w=(i+j+k)/n` verified.

---

## 5. Exact cost accounting and stopping decision

Let `B=n^{1/3}`. For a candidate `c` with construction cost `C_build` and evaluation
cost `C_c`:

```text
T_total = C_build + O(log n) * ( C_c + poly(log n) ),
C_build + C_c <= B^{1+o(1)}.
```

- The exact extraction itself costs `O(log n)` star operations once a public evaluator
  exists.
- All chord/line tables used here have `Theta(p)` entries (`p ~ n`); exhaustive orbit
  enumeration and the `E23` certificate construction cost `Omega(n)` to `O(n^2)`
  diagnostic work. Even rank-1 factors cost `Omega(p)` table size, and the factors were
  fitted using scalar-labelled `w`; `C_build+C_c` is far above `B^{1+o(1)}`.
- Phase 5 pre-registered stopping decision: **close this formulation and proceed to
  Priority 2.** Conditions triggered: (2) low rank survives only through unrestricted
  lookup functions; (4) recovering a useful representative required exhaustive scalar
  labels; (5) no structural formula for factors is suggested by the surviving solutions.
  Condition (1) is not met (`E11/E17` min rank 1), and (3) reconstruction actually
  succeeded on `E11/E17` (survivors extend to valid carry cocycles), but rejection is
  nevertheless decisive on cost/circularity. For `E23_31`, `r=2,3` remain unresolved
  and are marked as a caveat; `r=1` is exactly impossible and any hypothetical `r=2,3`
  completion would still be a length-`p` table object, not a compact evaluator.

---

## 6. Caveats

- Finite-fixture diagnostic only; no claim about general prime-field curves or
  asymptotic rank growth. `E11/E17` are tiny/underdetermined (forest rank-1, full-row
  lookup ranks); positive low rank there is not evidence of a useful representation.
- `E23_31` `r=2,3` feasibility is **not** established either way. The z3 bounded search
  is time-capped and machine/version-dependent; treat its `unknown(timeout)` as
  inconclusive, not a negative proof. Only `r=0`, `r=1` on E23 and `r=0,1` (plus
  monotonicity for `r=2,3`) on E11/E17 are exact claims.
- The rank-1 witness on `E11_13` was found during development by a deterministic
  `F_13` cycle solver and is hard-coded in the script; the script independently verifies
  the factor completion and full cocycle check. The `E17_11` witness is constructive from
  the forest.
- The z3 bounded search is optional and wrapped; if unavailable/inconclusive the exact
  results above are unaffected. Numpy is used only for exact modular row elimination
  (`int32` arithmetic, `% n`), deterministic.
- Independent audit of this note/toy has not yet been performed. No `O(n^{1/3})`,
  sub-rho, cryptographic-scale, or practical ECDLP claim is made; the ordinary
  prime-field objective remains open.

## Audit Note (`CENTRAL_EXTENSION_CHORD_AUDIT.md`, negative/stopped stands)

Rerun110 lines identical except runtime49.72 vs50.84; theory/carry cocycle n^3/
Lambda/extraction/coboundary verified; triple counts/feature ranks/lookup ranks/
geometry/survivor checks match. Independent E23 certificate rank462/465,const1 in
span,support443; K33 true(indep66 minors,rank66,1 not in span); E11/E17 lookup
ranks and rank(A_u)=n-2 all five verified. Corrections:
1. 466->465 monomial typo note/script/output.
2. K33 result hard-coded in script not computed.
3. E11 2-proj row-full explanation inaccurate.
4. "forest always completable" false with zero entries (E17 still valid since all
   w in{1,2} nonzero).
5. T211 coboundary n^3 check skipped yet printed zero.
6. Minor hypothetical E23 r2/3/diagnostic cost wording. No O(n^(1/3))/ECDLP claim.
