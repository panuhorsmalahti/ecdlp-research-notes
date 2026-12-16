# Function-field divisor sieving on genus-1 E/F_p: option report

**Companion files (new, same prefix):**
`function_field_sieving_option_toy.py` and
`function_field_sieving_option_output.txt` (stdlib only, rerun **8.58 s**,
exact arithmetic; no existing file modified).

**Scope.** Let `E/F_p` be a smooth short-Weierstrass curve (`p>3`) with
`#E(F_p)=n` prime and `n=p+1-t`, `|t|<=2 sqrt(p)` (so `p=n+O(sqrt(n))`), let
`G` generate `E(F_p)`, and let `Q=[alpha]G`. We ask whether
function-field-sieve (FFS) style **simultaneous relation generation** from
rational functions with controlled divisors can beat point-decomposition for
prime-field ECDLP.

**Verdict.** For the natural genus-1 divisor/norm sieve formalized below, the
answer is **no**:

1. A line-pencil sieve in a Riemann-Roch space `L(wO)` (or `L(D)` with
   controlled auxiliary pole divisor) is **exact** and generates genuine
   relations without any algebraic solver. It rejects formal inverse-pair rows
   and recovers the prime-field DLP end-to-end in the toy.
2. Its best total cost is **`Theta(n)`** (using weight-3 pencils with one
   prescribed factor-base zero, `d=2`). The best *unprescribed homogeneous*
   weight-`d` variant costs `Theta(p^{2(d-1)/d})` after optimistic sparse LA;
   `d=3` gives `p^{4/3}`, `d=4` gives `p^{3/2}`, increasing to `p^2`. With
   `p=n+O(sqrt(n))`, all are worse than the generic rho/BSGS baseline
   `Theta(sqrt(n))`, and far above `n^{1/3}`.
3. The reason is structural: the constant field of `F_p(E)` is already as
   large as the group order (`[F_p(E):F_p(x)]=2`, no small-base-field/large-
   extension-degree split), and the class group is `E(F_p)` itself. Rational
   points are degree-1 primes, of which there are already `Theta(p)=Theta(n)`;
   a factor base of size `B<n` is an arbitrary subset of them. A random
   degree-`w` principal divisor meets it with probability only
   `Theta((B/p)^w/w!)`, so there is no FFS low-degree-prime density gain.
4. Evaluating a fixed function `f_j` at many points/targets and looking for
   "smooth scalar values" does not produce additive `E(F_p)` relations:
   `f_j(T) in F_p` is nonzero away from `div(f_j)`, and the only multiplicative
   reciprocity law (Weil) is a tautology among principal divisors. For
   prime-order `E/F_p` there is no nontrivial `n`-torsion in `F_p^*`, hence no
   rational multiplicative character/pairing to exploit.
5. Compared with Semaev `m=5/6`, the sieve outputs weight-`w` relations with
   the same occupancy probability `~ (B/p)^w/w!` as random divisor splitting,
   but does **not** supply the missing sub-`B^3` bounded-decomposition oracle.
   The remaining Semaev bottleneck is unchanged.

**Status labels used below:** [Proved] = algebraic identity/lemma;
[Heuristic] = uniform-divisor/random-matrix cost model (not a theorem);
[Empirical] = measured in the toy; **no unproven `O(n^{1/3})` claim is made.**

---

## 1. Divisor classes, Riemann-Roch, Miller functions, norms

### 1.1 Principal divisors and the Picard identification [Proved]

Let `Div(E)` be the divisor group over `F_pbar`, `Div^0(E)` degree-zero
divisors, `Prin(E)` principal divisors, and `Pic^0(E)=Div^0/Prin`. For a
rational point `P`, write `[P]` for its degree-1 place divisor.

- **Abel/Jacobian for genus 1:**
  `Pic^0(E) -> E`, `[D]=sum m_P[P] -> sum m_P P` (with `[O] -> O`), is an
  isomorphism. Hence for an `F_p`-rational degree-zero divisor
  `D=sum_P m_P[P]`:
  ```
  D = div(f) for some f in F_p(E)^*   <=>   sum_P m_P P = O  in E(F_p).
  ```
  The function is unique up to `F_p^*`, and the sum condition itself forces
  `f` to be defined over `F_p` (Hilbert 90 / rationality of the corresponding
  point of `Pic^0`).
- A closed point `K` of degree `d` contributes `d` to divisor degree and its
  trace `Tr(K)=sum_{P in Supp(K)} P in E(F_p)` to the sum; a rational
  function's zero/pole divisor is Galois-invariant. Including higher-degree
  places therefore adds **orbits** of size `d`, not cheap degree-1 points.
- **Miller functions.** The line/vertical construction gives
  ```
  div(l_{P,Q}/v_{P+Q}) = [P]+[Q]-[P+Q]-[O],
  div(f_{m,P}) = m[P]-[mP]-(m-1)[O],
  ```
  and a product of these realizes any principal divisor supported on given
  rational points. Construction/evaluation of a degree-`w` principal divisor
  costs `O(log w)` point operations and field operations (binary double-and-
  add, or a product tree), not `w` independent exponentiations. Miller
  functions are therefore an efficient **evaluation** primitive, but do not
  by themselves create new relations.

### 1.2 Riemann-Roch spaces on genus 1 [Proved]

For `g=1`, if `deg D >= 1` then `l(D)=dim L(D)=deg D`, and the complete
linear system `|D|=P(L(D))` has projective dimension `deg D - 1`. For the
standard pole divisor `D=wO` (`w>=3`),
```
L(wO) = { a(x)+b(x)y : deg a <= floor(w/2), deg b <= floor((w-3)/2) },
        dim L(wO) = (floor(w/2)+1) + (floor((w-3)/2)+1) = w.
```
For a nonconstant `f=a(x)+b(x)y` with exact pole order `w` at `O`, its pole
divisor is `w[O]` and its zero divisor `Z=div_0(f)` has degree `w`, is
effective, and satisfies `sum_{P in Z} P = O` (with multiplicities). For
general controlled pole divisor `D_aux` (effective of degree `w`),
`f in L(D_aux)` has zero divisor `Z` with `sum Z = sum D_aux =: R`.

### 1.3 Norm / resultant and x-coordinate factor bases [Proved]

Let `E: y^2 = F(x) = x^3+ax+b`, and for `f=a(x)+b(x)y` define
```
N_f(x) = a(x)^2 - F(x) b(x)^2  in F_p[x]     (the norm from F_p(E) to F_p(x)).
```
If `f` has exact pole order `w` at `O`, then `deg N_f = w` (leading
coefficient is nonzero; generically from `b` or the top `a`-term). The
`x`-coordinates of the zeros of `f` are exactly the roots of `N_f`, with
multiplicity, and for a root `x_0` with `b(x_0)!=0` the unique zero is
`(x_0, -a(x_0)/b(x_0))`; for `b=0` or a common zero of `a,b`, both signs above
`x_0` occur. Thus for an x-coordinate factor base
`X_S={x_1,...,x_{B_x}}` (size `B_x`), a function with exact pole order `w` is
**`X_S`-smooth** exactly when `N_f` splits over `X_S` with total multiplicity
`w` (or `f` is in a lower pole-order subspace and has correspondingly smaller
degree). This is a polynomial factorization over `F_p`, not integer
smoothness.

A signed point factor base `S` of size `B_pts=2B_x` contains both
`P_i=(x_i,y_i)` and `-P_i=(x_i,-y_i)` for each `x_i in X_S` (excluding `y=0`
if desired). If `w` zeros of `f` are distinct signed points of `S`, the zero
divisor is a signed sum of `w` factor-base points.

---

## 2. Relations, auxiliary points, and formal independence

### 2.1 The relation row produced by a function [Proved]

Let `S={P_1,...,P_{B_x}}` be chosen **canonical** representatives of the
x-orbits (one sign per `x_i`), with unknown logs
`lambda_i = log_G P_i in F_n`; include `G` and `Q` among the orbits, with
their canonical signs chosen to be `+G` and `+Q`. If a rational function has
```
div(f) = sum_i z_i [P_i] + sum_j a_j [A_j] - sum_l b_l [B_l] + (terms at O),
          z_i,a_j,b_l in Z,
```
then `sum_i z_i P_i + sum_j a_j A_j - sum_l b_l B_l = O` in `E(F_p)`. In the
signed-orbit row over `F_n`, a zero at `-P_i` contributes coefficient `-1`
to column `i`.

- **Homogeneous pole at `O`:** `div(f)=Z-w[O]` with `Z=sum_j z_j[P_j]` gives
  `sum_j z_j lambda_j =0 (mod n)`: a row `z in F_n^{B_x}` orthogonal to
  `lambda`.
- **Controlled auxiliary pole divisor `D_aux`:** If `D_aux` is supported on
  points whose logs are known (multiples of `G,Q`, or already-solved factor
  base points), the row is inhomogeneous with known RHS
  `log(D_aux) in F_n`. If auxiliary points are not logged, they add unknown
  columns and at least `B_x + #aux` rows are needed to eliminate them.
- **Targets:** Taking `D_R=[R]+(w-1)[O]` (or `w[R]`, etc.) gives
  `sum z_i P_i = R` for zeros in `S`. Each target `R` defines a different
  linear system; one smooth function determines at most one target (the sum
  of its free zeros/poles), so one cannot share a smooth `f` across many
  targets.
- **Recovery when `G,Q` are in the factor base:** Collecting rows of rank
  `B_x-1` makes the nullspace in `F_n^{B_x}` one-dimensional, spanned by
  `lambda=(lambda_i)`. Normalizing `lambda_G=1` gives
  `alpha = lambda_Q / lambda_G mod n`.
- **Formal identities / gauge:** Following `FORMAL_RELATION_INDEPENDENCE.md`,
  if points carry known construction labels `t_i in F_n^a` and labels
  `(a_i,b_i)=L(e_i)`, rows in `W=ker T` (construction aliases) or
  `K=ker L` (gauge, zero `alpha`-coefficient) add no `alpha` information. In
  the present homogeneous setup, the typical formal row is an inverse-pair
  identity: zeros `{P,-P,Q,-Q,...}` give coefficient `+1-1+1-1...=0`, i.e.
  the zero row. More generally, if the auxiliary divisor/pole sum was
  constructed as a sum of factor-base points, the resulting row lies in the
  construction alias space and tests nothing. Our sieve explicitly filters
  all-zero rows and independent verification checks every accepted row has
  geometric sum `O` and nontrivial rank; fresh random factor bases avoid
  additive-closure aliases.

A row set spanning a hyperplane `lambda^perp` (rank `B_x-1`) is automatically
a complete set of independent constraints; any row outside the formal spaces
is informative. Adding rows in the span, permuting coordinates, or taking
linear combinations changes neither rank nor quotient rank
(`FORMAL_RELATION_INDEPENDENCE.md`, Theorem 1/2).

---

## 3. Why "smooth evaluations at targets" is not the right sieve notion

For a fixed rational function `f:D -> E -> P^1` and a target `T in E(F_p)`:

- `f(T)` is either `0`/`infinity` (iff `T` is in `div(f)`) or a nonzero
  scalar in `F_p^*`. A function of pole degree `w` has at most `w` zeros and
  `w` poles, so testing `f(T)=0` over many targets finds at most `w` targets
  and only reproduces its divisor.
- A nonzero scalar `f(T)` has no additive meaning in `E(F_p)`. If
  "smooth value" means lies in a multiplicative subset of `F_p^*` generated
  by values at factor-base points, a multiplicative relation in `F_p^*` is a
  statement about the multiplicative group of order `p-1`, not about the
  additive group `E(F_p)` of prime order `n`. Weil reciprocity
  `f(div g)=g(div f)` relates function values against divisors and is
  automatically satisfied by principal divisors; it does not turn scalar
  smoothness into a new additive relation.
- **No rational pairing/character for prime-order `E/F_p`:** If `n | p-1`
  then `p == 1 (mod n)`, while `n=p+1-t` gives `t == 2 (mod n)`. For
  `n>2 sqrt(p)+2`, `|t-2|<=2 sqrt(p)+2<n`, forcing `t=2` and `n=p-1`,
  which is even (impossible for large odd prime `p`). Hence `gcd(n,p-1)=1`
  for large prime-order curves, `E[n]` is not rational over `F_p`, and the
  rational Weil/Tate pairing is trivial. Miller values live in `F_p^*`, where
  `n`-th roots of unity do not exist. Over `F_{p^k}` the embedding degree
  `k=ord_n(p)` is generically huge (`RESEARCH_LOG.md` §61), making MOV-style
  evaluation useless for generic prime-field curves.
- The only useful "smoothness" is therefore **divisibility/zero-divisor
  smoothness**: the divisor of `f` (equivalently `N_f` splitting over `X_S`)
  is supported on the factor base plus controlled auxiliary points.

---

## 4. The exact genus-1 FFS-style line-pencil sieve

### 4.1 Construction [Proved exactness]

Fix pole degree `w`, prescribe `k` factor-base points
`P_{i_1},...,P_{i_k}` (canonical signs), and set `d=w-k>=2`. Consider the
Riemann-Roch subspace
```
V = L(wO - sum_{j=1}^k [P_{i_j}]),     dim V = w-k = d.
```
Choose a random projective line (pencil) `P^1` in `P(V)`:
`f_t = u + t v`, `t in P^1`, with `u,v in V` linearly independent. For every
free signed factor-base point `P` (not one of the `k` prescribed signed
points), `f_t(P)=0` is one linear equation in `t`, giving at most one mark
```
t_P = -u(P)/v(P) in F_p        (if v(P)!=0; if u(P)=v(P)=0, reject/resample).
```
Hash the marks by `t in F_p`; bins hit by `d` distinct signed factor-base
points are candidates.

**Lemma (exactness; no false positives).** For a nondegenerate line
(`u,v` independent, no base point `P` with `u(P)=v(P)=0`), if a bin `t` is hit
by `d` distinct free factor-base points, then `f_t in L(wO)` has the `k`
prescribed zeros plus these `d` distinct zeros, i.e. `w` distinct zeros. A
nonzero function in `L(wO)` of pole order `<=w` cannot have `w` distinct zeros
unless its pole order is exactly `w`; hence its zero divisor is exactly those
`w` points, its divisor is principal, and their geometric sum is
`O`. Thus every bin with exactly `d` marks yields a genuine relation. There
are no false positives from unrelated functions. (Smooth functions with
repeated zeros, or where a prescribed point has higher multiplicity, are
missed by this simple bin rule; they are a lower-order fraction. A bin with
more than `d` marks is impossible for a nondegenerate line and is tracked as
an anomaly.)

For `k=0` this is a random pencil in `P(L(wO))` (`w=d`); for `w=3,k=1,d=2`
it is a pencil in `L(3O-P_0)` whose smooth members give triples
`P_0+Q+R=O`.

### 4.2 Exact counting and cost formulas [Heuristic counts, exact arithmetic]

Let `N_free = 2 B_x - k` be the number of free signed factor-base points
(for `k<=1`; in general subtract the prescribed signed points). Let `P_fix`
denote the prescribed divisor sum and let `S_free = -sum(prescribed)` be the
required sum of the `d` free zeros.

- **Number of smooth functions in `P(V)`:** Free zero divisors are
  multisets of size `d` from `N_free` signed points with sum `S_free`.
  Under the uniform-sum heuristic on `E(F_p)`, their number is
  ```
  M_smooth  ~  N_free^d / (d! n).
  ```
- **Fraction and hits per line:** `|P(V)| ~ p^{d-1}` functions, and a random
  line has `p+1` functions, so
  ```
  h(d,k) = E[# exact smooth members per line]
         ~ (p+1)/p^{d-1} * N_free^d/(d! n)
         ~ N_free^d / (d! n p^{d-2}) .                         (1)
  ```
  This is also the expected number of bins hit `d` times. It ignores the
  `(1-1/p)^{N_free}` occupancy correction and pairwise "third zero forced"
  correlation; these are constant factors (see toy controls).
- **Preprocessing and per-line cost:** Selecting the `B_x` x-orbits and
  forming their points costs `O(B_x)` field/group operations; precomputing
  evaluation vectors for all `N_free` free signed points costs `O(w N_free)`
  field elements and operations (`O(w B_x)` space). There is no decomposition
  table. One line costs `O(w N_free)` field operations for the `N_free` pairs
  `(u(P),v(P))`, `O(N_free)` hash insertions, and `O(d)` work per candidate
  bin; verification of a candidate costs `O(w)` field operations plus `O(w)`
  group additions (or is omitted because exactness is proved).
- **Lines and marks per relation:**
  ```
  L_rel = 1/h = d! n p^{d-2} / N_free^d ,
  C_rel = N_free marks/line * L_rel field ops
        = d! n p^{d-2} / N_free^{d-1}  (times O(w) per evaluation).
  ```
  More precisely each mark evaluates `u(P),v(P)` in `O(w)` field operations
  (precomputed powers of `x_i`); with fast multipoint evaluation in `w` this
  can be `O~(N_free+w)` per line, irrelevant for fixed small `w`.
- **Total relation collection for `B_x` independent rows:** Need
  `~B_x` rows (a sparse random hypergraph may need a small multiple of `B_x`
  to have rank `B_x-1`; see toy). Then
  ```
  C_coll ~ B_x * C_rel
         = d! n p^{d-2} / N_free^{d-2}  ~  const * n p^{d-2}/B_x^{d-2}.
                                                                    (2)
  ```
- **Memory:** Factor base/evaluation vectors `O(w B_x)` field elements; one
  line hash has at most `O(N_free)` entries (`O(N_free)` memory, independent
  of `p`); stored relation matrix has `B_x` rows of weight `<=w`
  (`O(B_x w)` nonzeros).
- **Linear algebra:** Rows have weight `<=w`; optimistic sparse Wiedemann /
  block Lanczos costs `O(B_x * nnz)=O(B_x^2 w)` field operations with
  `O(B_x w)` memory; dense Gaussian elimination costs `O(B_x^3)` time and
  `O(B_x^2)` memory. Even the optimistic sparse bound is quadratic in `B_x`.

### 4.3 Optimization [Heuristic]

Set `p~n` and `N_free~2B_x` for `k=0`, `w=d>=3`. Then
```
C_coll(d) ~ c_d p^{d-1}/B_x^{d-2},     LA_sparse ~ c' B_x^2 .
```
Balancing `B_x^d ~ p^{d-1}` gives
```
B_x ~ p^{(d-1)/d},       T_total(d) ~ p^{2(d-1)/d} up to constants.
```
Exponents:
```
d=3: 4/3 = 1.333...    (B_x ~ p^{2/3})
d=4: 3/2 = 1.5         (B_x ~ p^{3/4})
d=5: 8/5 = 1.6         (B_x ~ p^{4/5})
d=6: 5/3 = 1.667...    (B_x ~ p^{5/6})
d -> infinity: 2.
```
These are all **worse than rho `p^{1/2}`** and far above `n^{1/3}`.

For `d=2`, necessarily `k=w-2>=1` (take the smallest `w=3,k=1`). Formula (2)
gives
```
C_coll(d=2) ~ 2! n p^0 / N_free^0 = Theta(n)   (independent of B_x!),
T_total(d=2) = Theta(n + B_x^2 w)
```
because `C_rel ~ 2n/N_free`, and collecting `B_x` rows multiplies by `B_x`.
Thus the best total among all `(d,k)` is `Theta(n)` at `d=2` (choose
`B_x=O(sqrt(n))`), still worse than rho `sqrt(n)`. If a single target/query
is charged separately:
```
Q(d,k) = C_rel + solve/LA = d! n p^{d-2}/N_free^{d-1} + ... .
```
For `d=2`, `Q ~ n/B_x`; at `B_x=n^{1/2}` this is `n^{1/2}=rho`, and at
cube-root parameters `B_x=n^{1/6}` it is `n^{5/6}`, not `n^{1/6}`. For
`d>=3`, `Q ~ n^{d-1}/B_x^{d-1}=(n/B_x)^{d-1}`; at balanced `B_x=n^{(d-1)/d}`
this is `n^{(d-1)/d}`, and collecting `B_x` rows gives the totals above.
No choice yields sub-rho total or a cube-root-budget target query.

**Multi-target/auxiliary-pole variant.** Fixing a target `R` as pole sum
(`D_R` degree `w`, sum `R`) changes only the prescribed sum `S_free`; Eq. (1)
is unchanged because sums are uniform over `n`. A family of `K` targets
requires `K` separate pencils/pole divisors: each smooth function corresponds
to one target, so work does not amortize below `K` times a single-target
query (apart from the standard shared factor-base/log preprocessing). Real
simultaneous relation generation would need one smooth function to serve many
targets, which its degree-`w` zero divisor cannot do.

**Prescribing more zeros (`k>0`, `d=w-k`).** Only `d` and `w` enter Eq. (2)
through `d`; row weight is `w=k+d`. Increasing `k` at fixed `d` increases
mark evaluation cost/row weight and the number of formal lower-weight rows,
with no exponent gain. Hence the `d`-parametrization is the right tradeoff.

**Formal even rows for even `d`/`w`.** When `w` is even, functions in the
even subspace `F_p[x]` have reciprocal zero pairs `P,-P`; divisors consisting
of inverse pairs give zero `x`-orbit rows (pure formal identities). In a
random `w=4` pencil their fraction among smooth members is
`O(p/B_x^2)=O(p^{-1/2})` at the balanced `B_x~p^{3/4}`; they are rejected and
only affect constants asymptotically (toy: 13 zero rows among ~1200 accepted
rows). For `w=3` and odd `w` no all-zero reciprocal row arises.

**Higher-dimensional parameter families (not just lines).** A `j`-dimensional
projective family contains `~p^j` functions; each FB point's zero condition
is a hyperplane with `~p^{j-1}` parameter points to mark. Marking costs
`~B_x p^{j-1}` and yields `~p^j (B_x/p)^w` smooth functions, so the
marking-cost-per-relation ratio is again `~p^{w-1}/B_x^{w-1}`; only `j=1`
keeps the marked set sparse (`O(B_x)` per line). Without a genuinely
sublinear method for enumerating/marking hyperplane incidences, higher-
dimensional sieving does not improve the exponent.

**What would improve it?** The negative exponent calculation is heuristic,
not a lower bound. A sub-rho FFS option would need, for example, a way to
find `S`-smooth principal divisors in `P(L(wO))` at cost `o(p^{w-1}/B_x^{w-1})`
per independent row (or a way to make the zero patterns of `t_P` highly
nonuniform without creating aliases), while keeping LA sub-rho. No such
mechanism is exhibited here.

---

## 5. Contrast with the function-field sieve over `F_{p^k}`

Classical FFS / Joux-Lercier index calculus for `F_{q^k}^*` exploits two
scales: a **small base field `q`** and a **large extension degree `k`**.
Factor-base elements are monic irreducible polynomials of degree `<=d` over
`F_q` (there are `~q^d/d` of them), field elements are polynomials modulo an
irreducible `h` of degree `k`, and sieving checks whether resultants/norms of
low-degree polynomials split into low-degree irreducibles. The smoothness
probability depends on the degree ratio, giving subexponential/FFS
`L_{q^k}(1/3)`-type behavior; this is a genuinely different regime from a
large prime field.

For `E/F_p` with `p~n` and `F_p`-rational points:

- `F_p(E)` has constant field `F_p`, genus 1, and `[F_p(E):F_p(x)]=2`; there
  is no `q` small relative to `p^k`. The degree-1 places alone are
  `~p=n` points. Degree-`d` closed points over `F_p` number `~p^d/d>n` for
  `d>=2`; including all of them makes the factor base larger than the group,
  while including a size-`B<n` subset is arbitrary (no polynomial degree
  sparsity).
- The class group `Pic^0(E)(F_p)` is isomorphic to `E(F_p)`, of order `n≈p`,
  not `p^k`. Riemann-Roch forces `l(D)=deg D` (genus 1): a pole degree `w`
  function has only `w` zeros, and hitting a subset of `B` rational points
  costs `(B/p)^w` per function, not a low-degree polynomial splitting
  probability over a small base field.
- Working over an extension `F_{p^k}` (`k>1`) changes the problem to a
  different curve/group of size `~p^k`; prime-field points embed only as a
  sparse subgroup and the constant field remains `F_p`, with field-operation
  cost and factor-base degree growing. The prior cover/Jacobian tests
  (`RESEARCH_LOG.md` §§53–55) and degree-`d` extension toys (§§28,44) are
  family-specific or worse than rho; none transfers a small-base-field FFS
  advantage to prime-field `E(F_p)`.

Thus the "function-field sieve" label is realizable on genus 1 only as a
large-base-field rational-point subset sieve, whose counting exponent is the
one derived in §4, not the FFS over a small finite field.

---

## 6. Comparison with Semaev m=5/6 bottlenecks

For Semaev point decomposition (`RESEARCH_FRONTIER_STATUS_20261215.md`,
`RESEARCH_LOG.md` §§3,25,48):

- Factor base size `B=n^beta`; a random `m`-tuple of factor-base points sums
  to a target with probability `~B^m/n`; collecting `B` rows needs
  `A_total ~ n/B^{m-1}` target attempts. At `m=6,beta=1/6`, `A_total=B=n^{1/6}`,
  and LA is `~B^2=n^{1/3}`.
- Cube-root total requires a **per-target** bounded-decomposition oracle of
  cost `Q=O(B)=O(n^{1/6})`. Current exact structured solvers cost
  `tildeTheta(N^2)=B^4=n^{2/3}` per target (`N=B^2`), giving `n^{5/6}` total;
  generic 3+3 MITM costs `B^3=n^{1/2}` per target with a `B^3=n^{1/2}` table,
  giving `n^{2/3}` total (and `n^{3/5}` early-stop variants). The missing
  object is a sub-`B^3` single-target 6SUM/structured zero-divisor test.

The FFS line-pencil sieve is an alternative **relation generator**, not a
decomposition oracle:

| Route (factor base `B_x`, `p~n`) | Relation collection | Per-target relation/query | Total with LA |
|---|---|---|---|
| Semaev `m=6`, `B_x=n^{1/6}` | attempts `B`; cost `B*Q` | `Q`; current structured `B^4=n^{2/3}`, MITM `B^3=n^{1/2}` | `n^{5/6}` structured / `n^{2/3}+n^{1/2}` table for MITM; needs `Q=n^{1/6}` for `n^{1/3}` |
| FFS line sieve `d=2,k=1`, any `B_x=n^beta` | `Theta(n)` | `Q~n/B_x` | `Theta(n+B_x^2)`; best `Theta(n)` at `B_x=n^{1/2}`; at `beta=1/6`, `Q=n^{5/6}` |
| FFS line sieve `d=3,k=0`, `B_x=n^beta` | `Theta(n^{2-beta})` | `Q~n^{2(1-beta)}` | balance `beta=2/3`: `Theta(n^{4/3})`; at `beta=1/6`, `Q=n^{5/3}`, collection `n^{11/6}` |
| FFS line sieve `d=4,k=0` | `Theta(n^{3-2beta})` | `Q~n^{3(1-beta)}` | balance `beta=3/4`: `Theta(n^{3/2})` |
| FFS line sieve general `d>=3,k=0` | `Theta(n^{d-1-(d-2)beta})` | `Q~n^{(d-1)(1-beta)}` | balance `beta=(d-1)/d`: `Theta(n^{2(d-1)/d})` |

Why the two differ: Semaev chooses a cheap target decomposition to *enumerate*
a relation; its difficulty is the algebraic system for `m` factor-base
variables (`Q`). The line sieve avoids the system by scanning a pencil and
using `d` zero conditions, but pays `B_x` marks per line and gets only
`~B_x^d/(d! n p^{d-2})` hits, which produces the exponents above. The
occupancy probability per random function is the same order as Semaev's
random `m`-tuple probability, so no extra density is gained. In the
cube-root parameter regime the line sieve is strictly worse than both
Semaev's current exact structured solver and the generic 3+3 MITM; the
Semaev bottleneck remains.

---

## 7. Exact toy experiment and controls [Empirical]

Script: `function_field_sieving_option_toy.py`; full stdout:
`function_field_sieving_option_output.txt`. Runtime **8.58 s**, stdlib only,
deterministic seed `20261215`; no existing file modified. Curves:
`T101(p=101,n=107)`, `T211(p=211,n=227)`, `T1009(p=1009,n=1013)`, with
`Q=[17]G`; factor base includes `x(G),x(Q)` plus random other x-orbits.
Arithmetic is exact in `F_p` and `F_n`; true logs are independently tabulated
only for verification.

### 7.1 Line-pencil sieve (`A` in output)

For `(w,d,k)` = `(3,2,1),(3,3,0),(4,4,0),(5,5,0)` and `B_x` as listed:
```
fix    w d k  Bx   lines    marks  cand rows zero  rank/null  alpha  hits/line(obs/pred)
T101   3 2 1  30       3      177    50   50    0  29/29/1    17    16.6667/16.2664
T101   3 3 0  30      12      720    45   45    0  29/29/1    17     3.7500/ 3.3312
T101   4 4 0  25     183     9150    38   35    3  24/24/1    17     0.2077/ 0.2386
T101   5 5 0  25    1648    82400    35   35    0  24/24/1    17     0.0212/ 0.0236
T211   3 2 1  40       4      316    56   56    0  39/39/1    17    14.0000/13.7467
T211   3 3 0  50      20     2000    68   68    0  49/49/1    17     3.4000/ 3.4797
T211   4 4 0  50     191    19100    69   66    3  49/49/1    17     0.3613/ 0.4123
T211   5 5 0  50    2237   223700    66   66    0  49/49/1    17     0.0295/ 0.0391
T1009  3 2 1  60      27     3213   177  177    0  59/59/1    17     6.5556/ 6.9896
T1009  3 3 0 100     162    32400   206  206    0  99/99/1    17     1.2716/ 1.3045
T1009  4 4 0 100    2990   598000   211  204    7  99/99/1    17     0.0706/ 0.0646
T1009  5 5 0 150   10743  3222900   191  191    0 149/149/1    17     0.0178/ 0.0195
```
- **1199 accepted rows** total; every accepted candidate was verified by
  exact EC addition (`sum zeros = O`), by true-log orthogonality, and by
  checking `f_t(mark)=0`; **0 verifier failures**.
- Every run reached rank `B_x-1` with a 1-D nullspace exactly equal to the
  true log line; all 12 runs recovered **`alpha=17`** and
  `[alpha]G=Q`.
- **13 zero rows** occurred in the generic `w=4` runs (3+3+7): these are
  inverse-pair `{P,-P,Q,-Q}` formal identities and were rejected by the row
  builder. They are small finite-field examples of the alias filter.
- Observed hits/line track Eq. (1) across all curves/weights (`d=2` through
  `d=5`), supporting the `N_free^d/(d! n p^{d-2})` counting model in this
  range.

### 7.2 Controls

**Direct random-function control (`B`):** Sample uniform random `f in
L(dO)` and test for `d` FB zeros by FB evaluation. Cost unit is one FB
evaluation mark, the same as one mark in the line sieve. With 4–5 measured
direct hits per configuration, the line sieve is better by a factor
`~p` (measured ratios `88–231` for `p=101,211`; finite-count noise):
e.g. `T211,d=4`: direct `63,975` marks/hit vs line `276.8` marks/hit
(ratio `231`); `T101,d=4`: `21,170` vs `240.8` (ratio `88`); `T211,d=5`:
`625,000` vs `3,389` (ratio `184`). This is the sharing effect: a line pays
`N_free` marks and implicitly tests `p` functions, whereas direct evaluation
tests one function per `N_free` marks.

**Random-ball occupancy control (`C`):** Assign each free FB point an
independent random `t in F_p` (destroying the linear relation `t=-u(P)/v(P)`),
count bins hit `d` times, then test the candidate `f_t` against the marked
points. Candidate counts are of the same `N_free^d/(p^{d-1} d!)` order (on
`p=101` they are lower because the algebraic sieve forces a third zero when
two marks collide; on `p=1009` they nearly match). Across all 12 rows,
**0** random-ball candidates passed the zero test: occupancy alone produces
no relations; the algebraic equations `f_t(P)=0` are doing the work.

**Formal-identity control (`D`):** Restrict `w=4` pencils to the even
subspace `span{1,x,x^2} subset L(4O)` (all smooth zero divisors are inverse
pairs). All candidate bins produce zero rows: `T101` 4276/4276, `T211`
8534/8534, `T1009` 2510/2510; `nonzero_rows=0` in every case. This checks the
formal-alias rejection on thousands of pure `{P,-P,Q,-Q}` relations.

**Norm/resultant sanity (`E`):** For one accepted `w=3` function
`f=a_0+a_1x+b_0y`, `N_f=a(x)^2-F(x)b_0^2` has degree 3 with leading
`-b_0^2!=0`; its evaluations at the three marked x-coordinates are
`[0,0,0]`, matching the `x`-zero set exactly.

### 7.3 Toy limitations

Small curves (`p<=1009`), homogeneous relations only, exact random-pencil
toy; no cryptographic-scale claim. The counting model assumes uniform sums
of random divisors and generic row independence; small-prime deviations are
visible in the random-ball control. Repeated-zero smooth functions are not
enumerated by the bin rule. The toy does not test arbitrary higher-dimensional
sieve families, higher-genus curves, or non-generic/special prime-order
curves.

---

## 8. Assumptions, obstructions, and what would refute this option

**Assumptions/scope.** `p>3`, smooth short Weierstrass `E/F_p`,
`#E(F_p)=n` prime with `p=n+O(sqrt(n))`; factor base is a subset of
`F_p`-rational points (one can also use x-orbits with signed rows); relations
come from principal divisors in `F_p(E)^*`; the analyzed sieve is a
pencil/line or bounded-dimensional parameter sieve in `L(D)` with norm/
mark-based smoothness. Special curves (anomalous, small embedding degree,
known endomorphisms) and non-divisor algebraic attacks are outside this
model.

**Proved ingredients.**
- Abel/Jacobian criterion, Riemann-Roch dimension `l(D)=deg D`, Miller
  function identities, norm `a^2-Fb^2` zero-set identity.
- Exactness lemma for line-pencil bins; inverse-pair zero rows are formal
  identities; relation rank/quotient-rank facts from
  `FORMAL_RELATION_INDEPENDENCE.md`.
- For large prime-order `E/F_p`, no nontrivial rational `n`-torsion pairing.

**Heuristic ingredients.**
- Uniformity of factor-base sums in `E(F_p)`: `M_smooth ~ N_free^d/(d! n)`,
  Eq. (1)–(2), independent hits/lines.
- Sparse LA can be done in `O(B_x^2 w)` field ops (Wiedemann/Lanczos;
  random preconditioning assumed).
- The line-pencil and fixed-`w` restrictions; higher-dimensional families
  and arbitrary algorithms are not proved impossible by these counts.

**What would refute the negative verdict (within/generalizing this option).**
1. A concrete family of rational functions/divisors with controlled poles
   and a sieve finding independent `S`-smooth principal divisors at total
   cost `O(n^{1/2-epsilon})` for generic prime-order prime-field curves, or
   at cube-root parameters `B=n^{1/6}` with relation collection `O(n^{1/3})`
   and per-target query `O(n^{1/6})`. The present line sieve gives
   `Theta(n)` best (and `p^{2(d-1)/d}` unprescribed), so it would require
   beating the mark/ballot cost `p^{w-1}/B^{w-1}` per row.
2. A sublinear/structured way to find smooth members of a high-dimensional
   family in `P(L(D))` without enumerating `B` marks per line (e.g. fast
   multipoint/resultant/norm zero-finding that avoids the `B_x p^{j-1}`
   incidence cost), while maintaining non-alias rank (`rank=B_x-1`, nonzero
   informative quotient) on random factor bases. The toy's random-ball control
   shows that mere occupancy collisions do not suffice.
3. A way to convert nonzero evaluations `f(T) in F_p` (or norms) into
   additive equations in `E(F_p)` for prime-order curves—e.g. an effective
   pairing/character into a small extension; this is blocked by
   `gcd(n,p-1)=1` and generically large embedding degree, so it would need a
   special curve family or a new non-pairing identity.
4. Simultaneous multi-target amortization in which one smooth divisor serves
   many targets without one target-dependent pole sum per divisor; the
   degree-`w` zero-divisor count blocks the obvious version.

**Not refuted / remains open.** Arbitrary non-pencil algorithms for finding
principal divisors supported on a random subset of `E(F_p)`, sub-`B^3`
single-target 6SUM/bounded-decomposition oracles, and non-generic coordinate
attacks are not ruled out. No `O(n^{1/3})` ECDLP algorithm, practical or
galactic, is obtained here; the negative verdict is specific to the
function-field divisor-sieve mechanism and its natural parameter families.

## Audit note (`FUNCTION_FIELD_SIEVING_AUDIT.md`)

PASS on core divisor/line-pencil math, norm identity, pairing obstruction, toy
reproducibility, negative verdict under heuristic model. Toy rerun reproduced
all non-timing output: 12 configs, 1212 candidates, 1199 accepted rows, 13
rejected zero rows, ranks Bx-1, true log nullspaces, alpha17, 0 failures;
overfull0. Controls reproduce (direct sampling ~p less efficient, random-ball
0 true zeros, even pencils zero rows, norm sanity). Curves verified.
Corrections:
1. L(D_aux) claim false without exact pole divisor: sum Z=sum D_aux only when
   div(f)=Z-D_aux or f has deg D_aux zeros.
2. Base extension E/F_{p^k} constant field F_{p^k}, not F_p; conclusion stands.
3. Miller cost O(log w) applies to power/multiple divisors; general degree-w
   divisor costs O(w) (product-tree depth O(log w)).
4. Random sparse hypergraph rows reaching rank Bx-1 need ~Bx log Bx rows
   asymptotically -> tildeTheta not plain Theta; exponents unchanged.
5. §6 confuses expected Semaev tuple count B^m/n with probability ~1/n;
   occupancy wording fix.
6. Minor: d=2,w=2,k=0 valid but all-zero-row pencil; "13 zero rows among ~1200
   accepted rows" -> among 1212 candidate bins; small row-count/norm branch-
   point/t=infty/cost-unit wording.
7. No ECDLP/O(n^(1/3)) overclaim.
