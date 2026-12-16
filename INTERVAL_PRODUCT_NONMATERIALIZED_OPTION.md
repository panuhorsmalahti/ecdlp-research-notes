# Non-materialised evaluation of elliptic interval products (Direction 1 follow-up)

**Scope:** ordinary prime-field ECDLP as in `CODEX_NEXT_IDEAS.md` / `INTERVAL_PRODUCT_FAST_OPTION.md`:
`E/F_p: y^2=x^3+a x+b`, `p>3` prime, `n=#E(F_p)` prime, `G` of order `n`, target
`Q`, `n != p`, no exceptional embedding degree, and no special CM/isogeny
shortcut assumed (special families are noted separately). Set
`L=M^3`, `M≈n^{1/3}`. The desired budget is `O~(M)` total work and space
(ideally space `O~(M)`), with no `M^2=L^{2/3}` pair table, degree-`M^2`
intermediate, or `M^2`-sized target-dependent object.

**Files:** `interval_product_nonmat_toy.py` (exact mod-`p`, deterministic,
runtime **~0.10 s**), `interval_product_nonmat_output.txt`, this note.
No existing file was modified.

## 0. Verdict

**No genuinely non-materialised method attaining `O~(M)=L^{1/3+o(1)}` was found.**
Every mechanism examined falls into one of four classes:

1. **Materialises/requires the forbidden `M^2=L^{2/3}` object** (theta/Kummer
   multiplication formula via `M`-torsion or `[M]`; iterated/bivariate `S4`
   resultants; coefficient ring lifts; scalar nested norms in time `M^2`).
2. **Collapses to the known two-level square-root baseline** `O~(M^{3/2})=O~(L^{1/2})`
   (balanced materialised nested resultants; product-tree scalar recursion).
3. **Is a tautology or secret-index rewrite** (EDS/division-polynomial window,
   Weil reciprocity, Frobenius/translation quotient, low flattening rank).
4. **Is a genuinely open algebraic-circuit question** (whether the fixed
   symmetric quartic kernel `S4` on correlated progression roots admits a
   sub-`M^2` norm circuit with `O~(M)` size/evaluation; this would be a major
   algebraic-complexity breakthrough and is not supplied by any oracle here).

No `O(n^{1/3})` ECDLP algorithm or exponent claim is made. The obstruction is
proved in the stated algebraic/isogeny/resultant models; it is **not** an
unconditional lower bound against all conceivable non-resultant algorithms.

---

## 1. Exact kernel identities used throughout

For `P,Q` with `x(P)=X`, `x(Q)=Y`, the Kummer/biquadratic relation is

\[
S_3(X,Y,U)=F_0(X,Y)U^2+F_1(X,Y)U+F_2(X,Y),
\]
\[
F_0=(X-Y)^2,\quad
F_1=-2[(X+Y)(XY+a)+2b],\quad
F_2=(XY-a)^2-4b(X+Y).
\]

It is symmetric in `X,Y,U` (degree `≤2` in each variable, total degree `4`
with the lower `a,b` terms), and

\[
S_3(X,Y,U)=F_0(X,Y)(U-x(P+Q))(U-x(P-Q)).
\]

The fixed four-point (triple-sum) kernel is

\[
S_4(X,Y,Z,W)=\operatorname{Res}_U\bigl(S_3(X,Y,U),\,S_3(Z,W,U)\bigr),
\]

a symmetric polynomial of degree `≤4` in each of `X,Y,Z,W`
(SymPy degree check: degrees `[4,4,4,4]`, 540 monomials in
`X,Y,Z,W,a,b`). Its zero locus is the signed four-point relation
`±P±Q±R±S=O`; for fixed `W=α`, its four roots in `α` are the four x-values
of `±A±B±C` for a triple `A,B,C`.

For the balanced grid `A_a=[1+a]G`, `B_b=[M(b+1)]G`, `C_c=[M^2(c+1)]G`,
`0≤a,b,c<M`, `S=[s_0,s_0+M^3-1]`, `s_0=1+M+M^2`, the exact signed product
identity is

\[
\prod_{a,b,c} S_4(X_a,Y_b,Z_c,\alpha)
=
(\text{known leading/denominator factor})\cdot
\prod_{a,b,c}\ \prod_{\text{4 sign classes}}
   \bigl(\alpha-x(\pm A_a\pm B_b\pm C_c)\bigr),
\]

so its zero test matches the full signed triple-sum set (including the extra
minus roots outside `S`). The previous note/audit established the exact
factorisation and the double-sign `E_{BC}` resultant; the new toy re-verified
the zero-set equivalence `8/8` target cases per `(fixture,M)` and the
symmetry/resultant properties.

Toy exact checks (output):
`S3` symmetry `28/28, 28/28, 29/29`; `S4` pair symmetry `14/14` per fixture;
`S4` signed-zero `56/56` per fixture; all-8-sign-class equivalence `10/10`
per fixture.

---

## 2. Mechanism-by-mechanism analysis

### 2.1 Theta / Kummer line coordinates

**Kummer line.** `E/{±1}≅P^1_x` has no group law; addition is the `(2,2)`
correspondence `S_3(X,Y,U)=0` with two sign branches. Translation by `T` is
not a rational self-map of `P^1_x`; it is a correspondence. Multiplication-by-`m`
on the x-line is a rational map of degree `m^2` (for `[M]`, degree `M^2`).

**Theta product identity.** On a complex torus with theta function `θ_1`,
ordinary theta multiplication says

\[
\prod_{k=0}^{M-1}\theta_1(z+k/M\mid\tau)=C\,\theta_1(Mz\mid M\tau),
\]

because the shifts `k/M` are an `M`-torsion subgroup (`M w \in\Lambda`). For
general shift `w`, the product is a section of degree `M` whose divisor is the
`M` points `-k w`; there is no degree-1 theta collapse unless the `M` shifts
form a subgroup/coset of `E[M]`. Equivalently, the product over `M` translates
is a pullback norm only under an `M`-isogeny whose kernel is that torsion
subgroup.

**Obstruction here (proved under the scope assumptions).**
`G` has prime order `n`, `M<n`, so `M z_G ≠ 0` modulo the period lattice of
`E(F_p)`; the rational points `[i]G`, `0≤i<M`, are not an `M`-torsion coset.
Moreover `E(F_p)[M]=0` because `gcd(M,n)=1` (tested `gcd(M,n)=[1,...,1]` for
`M=2..8` on T101/T211/T1009). More generally, a norm/product collapse over an
order-`M` subgroup/coset `H` would require the block differences
`(j-i)G` (in particular `G`) to lie in `H`; then `H` contains the rational
point `G` of prime order `n>M`, impossible. This argument does not assume `H`
is pointwise rational: **no subgroup of order `M` at all** (rational or not)
can contain `G` when `1<M<n` and `n` is prime. There may exist unrelated
`F_p`-rational degree-`M` isogenies on some curves (with non-rational kernel
points); they do not norm a block of `G`-translates. Insisting on the full
`M`-torsion grid uses `M^2` points (over the closure) and `[M]` of degree
`M^2` — exactly the forbidden `M^2` object.

Toy checks: block zero set has `0` nonzero rational translation stabilisers
for `M=2,3,4` on T101 and T211; block zero-set sizes `2M`; no rational `m`
torsion for `m=2..8` on all three fixtures.

**What would refute / remaining loophole:** a subgroup/coset of order `M`
whose differences match a block (impossible for prime order and `M<n` by the
argument above), or a non-torsion extension-field theta construction whose
*total* representation/query cost is `O~(M)` and does not hide an `M^2`
torsion grid. Special CM curves with small non-scalar endomorphisms still
cannot make a block a coset of an order-`M` subgroup by this argument, but a
different special-family isogeny/theta mechanism not matching a coset is not
ruled out here and would need its own check.

### 2.2 Division polynomials / EDS

Let `W_m=ψ_m(G)` be the EDS of `G` (`W_0=0`, `W_{-m}=-W_m`, zero iff
`n|m`). Standard division-polynomial/addition formulas give, for `1≤i,k<n`
and `Q=[k]G`,

\[
x(kG)-x(iG)=
-\frac{W_{k+i}W_{k-i}}{W_k^2\,W_i^2}.
\]

Hence for any interval `I` of length `L`,

\[
F_I(x(kG))
=
\prod_{i\in I}\bigl(x(kG)-x(iG)\bigr)
=
\frac{(-1)^L}{W_k^{2L}\prod_{i\in I}W_i^2}
\prod_{i\in I} W_{k+i}W_{k-i}.
\]

Toy checks: identity `11236/11236` on T101 (all `k,i`), `8588/8588` sampled
pairs on T211; product rewrite `24/24` on both; zero locus `W_m=0 ⇔ n|m`
true on both.

**Obstruction.** The right side is a window of `2L-1` EDS terms around the
**unknown secret index `k`**, divided by the **unknown** `W_k`. It is not a
function of `x(Q)` at low degree: `W_k≠W_{n-k}` for all `53` x-orbit pairs on
T101 (and `5` coincidences among `113` pairs on T211), whereas any function of
`x(kG)` would take the same value at `k` and `n-k`. (Distinct `W_1..W_{n-1}`
values: `58/106` on T101, `138/226` on T211; collisions are ordinary
birthday collisions in `F_p^*`, not a linear recurrence.) The sequence `W_m`
is a nonlinear Somos-4/Ward sequence (`W_{m+2}W_{m-2}=αW_{m+1}W_{m-1}+βW_m^2`),
with no multiplicative telescoping identity for a window; its quasi-period
`W_{m+n}=A q^m W_m` has period dividing `2n ord(q)` (typically `Θ(np)`), not a
short period (`EDS_SOMOS_OPTION.md` / audit). Computing the window from the
public point `Q` would require knowing `k`/`W_k` or querying a secret-index
oracle `W_{k±i}` — the missing oracle is exactly the DLP/hard part, not a
method. The identity is exact but tautological (both sides equal the original
product).

**Cost/representation:** rewriting to EDS does not reduce representation of
the interval product; it relocates `L` target factors into `2L-1` EDS values
at unknown indices plus `W_k^{2L}`. Sequential Ward generation is `O(n)`;
division-polynomial evaluation at a known index is `O(log n)`, but the needed
indices `k±i` are secret.

**What would refute:** an explicit `O~(M)`-cost algorithm that computes the
window (or the product) from `Q` without candidate search/secret-index oracle
or a multiplicative/determinant identity collapsing a Somos-4 window; a
special family with small `ord(q)`/degenerate quasi-period would be a
family-specific case outside the generic scope.

### 2.3 Weil reciprocity / Miller functions

For `h_I(P)=\prod_{i\in I}(x(P)-x(iG))` and `f_Q(P)=x(P)-x(Q)`,
Weil reciprocity gives

\[
f_Q(\operatorname{div}h_I)=\prod_{i\in I}
(x(\pm iG)-x(Q))=h_I(Q)^2
=h_I(\operatorname{div}f_Q),
\]

which is a tautological zero-divisor identity (toy `6/6` per fixture).
Any auxiliary sparse divisor `div(g)` (for example the degree-4 translation
quotient from `ORIENTED_HALF_ORBIT_OPTION.md`) evaluates `h_I` only at its
known support points, not at the unknown `Q`. Pairing with the Miller function
`f_{n,G}` (divisor `n[G]-n[O]`) yields products of `h_I` at known `G,O` /
Miller values; the Miller/embedding audit shows no rational character
(`gcd(n,p-1)=1`), trivial cyclic Weil pairing and random-like Miller values.
To obtain `h_I(Q)` from reciprocity one must choose a function whose divisor
contains `Q` (`f_Q`), which brings back the original evaluation.

**Cost/obstruction:** proved identity; no non-materialised shortcut. Any
algorithm using reciprocity at `Q` needs either an auxiliary divisor containing
`Q` or an evaluation of `h_I` at a point depending on `Q`, i.e. the original
problem.

### 2.4 Elliptic nets

The rank-1 net (`W_m=ψ_m(G)`) is exactly the EDS above; a rank-2 net
`W(r,s)` attached to `(G,Q)` is the sigma/net function
`W(r,s)=σ(rz_G+sz_Q)/(normalisation)`, satisfying the two-dimensional
Ward/Somos quadratic recurrence. Along a line it reduces to the same
secret-index EDS window; the 2D recurrence is quadratic, not a
multiplicative/linear recurrence for products. Net zeros encode group relations
(`W(r,s)=0 ⇔ rG+sQ=O`), but evaluating a product of `L` terms along an
arithmetic progression has no telescoping identity; determinant/Hankel
representations of a length-`L` product have size `Ω(L)` (or at best the
two-level `sqrt L` resultant route), not `O~(M)`. The theta section/line-bundle
degree obstruction of §2.1 applies unchanged to net sections.

### 2.5 Bivariate/ternary resultants without coefficients

The natural three-level scalar is

\[
T(\alpha)=\prod_{a,b,c} S_4(X_a,Y_b,Z_c,\alpha)
\quad\text{(up to a known leading/denominator factor)}
\]

or the equivalent `E_{BC}` resultant `Res_Z(h_A(Z), E_{BC}(α,Z))`. Every
standard way of evaluating it without a black-box oracle hits `M^2`:

- **Materialised pair resultant:** `R_{BC}(U)` has degree `M^2`,
  `E_{BC}(α,Z)` has degree `2M^2`; the pair table `x(B_b+C_c)` has `M^2`
  entries. Toy: `M=2,3,4` on T1009 gives `table M^2=4,9,16`,
  `deg R_BC=4,9,16` (all `nz=deg+1`), `deg E_BC=8,18,32`
  (`nz=9,19,33`); T101/T211 `M=2,3` same degrees with an isolated `8/9` drop
  at T101 `M=2`. This is the existing `Θ(M^2)` obstruction.
- **Reordered scalar kernel:** form
  `G(x)=∏_a S_3(α,x_a;x)` of degree `2M` in `x` (cheap `O~(M)`), then need
  `∏_{b,c} G(x(B_b+C_c))`. This is a double resultant/double norm over two
  degree-`M` root sets with a degree-`2M` kernel; a second elimination
  materialises a degree `~M^2` polynomial or performs `M^2` scalar
  evaluations. No exponent change.
- **Streaming scalar nested norm (O(M) space):** loop over `a` (or `b`) and
  evaluate the inner `M^2`-factor product by product tree/BDFLS of cost
  `O~(M)` per slice → `M·M = M^2` field ops. This matches the workspace's
  scalar nested-norm candidate (memory `N^2→N`, time `N^2` unchanged).
- **Ring lift:** work modulo `h_A` in `A=F_p[Z]/h_A` of dimension `M`.
  Applying the two-level BDFLS evaluator to a length-`M^2` interval with
  coefficients in `A` costs `O~(M)` ring operations, each of cost `≥M`
  (multiplication in an `M`-dimensional algebra) → `O~(M^2)` base-field ops.
- **Multivariate/Chow resultant / multiplication matrix:** the norm over
  `A⊗B⊗C` is a determinant of dimension `M^3` (or dimension `M^2` after one
  elimination); fast determinant algorithms are at least linear in the matrix
  dimension `M^2`/`M^3`, not `M`. Direct resultant of three univariate degree-`M`
  polynomials with the sparse `S4` kernel is a zero-dimensional multivariate
  resultant whose dense/mixed-volume cost is `Ω(M^2)` in standard
  elimination models; the workspace's `WEDGE_MULTIPOINT_ALGORITHMS.md` /
  `STRUCTURED_NORM_ALGORITHMS.md` audits reach the same `N^2` barrier at
  `N=M^2` for the analogous factor-base triple norm.

**Tensor-rank check (why low rank does not save us).** Because `S_4` has
degree `≤4` in `X`, the evaluation tensor `T_{a,(b,c)}=S_4(X_a,Y_b,Z_c,α)`
has matrix flattening rank `≤5` in `X` (degree `0..4` polynomials evaluated at
`X_a`), independent of `M`. Toy on T1009: ranks `2,3,4` for `M=2,3,4`, and
rank **5** at `M=6` (rows `a`, columns `(b,c)`, `216` entries). But a product
of all entries of a 3-way low-rank tensor is not a tensor contraction: even the
linear `3SUM` kernel `α-X-Y-Z` has flattening rank `≤4` (or `≤3/4` depending
reshape) and its product zero test asks whether `α=X_a+Y_b+Z_c` for some
triple, i.e. 3SUM decision. Low slice/flattening rank therefore gives no
sub-`M^2` product algorithm; the correlated orbit roots are more structured
than arbitrary 3SUM inputs, so this is an analogy/evidence, not an
unconditional lower bound.

**Missing oracle:** a black-box `O~(M)` "degree-`M^2` resultant/norm evaluator"
or a boxed grid-product oracle for `∏_{b,c} q(α,Z;x_{bc})` is precisely what
is not constructed. Using one would give the desired interval product but
would not be an algorithm.

**What would refute:** an explicit arithmetic circuit (or straight-line
program with total work `O~(M)`) for `T(α)` from the coefficients of
`h_A,h_B,h_C` and `α` (and a proof its construction/space contains no `M^2`
table); or a compact factorisation of `E_{BC}(α,Z)`/`R_{BC}` with `M^{o(1)}`
parameters and `O~(M)` evaluation; or a displacement-operator representation
of the product tensor with rank `M^{o(1)}` and cheap generators. Such a result
would need independent verification on independent curves and measured slopes
near `1` in `M`.

### 2.6 Multipoint / product-tree in scalar dimension

A product tree over the `L=M^3` scalar factors `(α-x_i)` has `L` leaves and
cost `O~(L)`. Splitting an interval in half uses translation of the target:
`F_{[0,2K)}(α)=F_{[0,K)}(α)\,F_{[0,K)}(α')` with
`α'=x(Q-[K]G)`. Recursing gives `T(2K)=2T(K)+O(log n)`, hence `Θ(L)` leaves;
translation changes the target point but supplies no compression of the full
binary tree.

Block decompositions only reproduce known counts: a block of length `M^2`
evaluated by two-level BDFLS costs `O~(M)`, so `M` blocks cost `O~(M^2)`;
`M^2` blocks of length `M` cost `M^2·O~(sqrt M)=O~(M^{5/2})`; the full
two-level split costs `O~(M^{3/2})`. Building `h_A` for a length-`M`
progression is genuinely `O~(M)` and is already used inside BDFLS; the next
multiplication/evaluation layer produces degree `M^2`. No scalar multipoint or
product-tree trick reduces the `M^2` intermediate or `M^{3/2}` baseline.

### 2.7 Frobenius / translation quotient

On rational points Frobenius `π` acts as the identity (`x^p=x`), so all
Frobenius constraints are tautological on `E(F_p)`; over extensions the first
nontrivial action requires the full `n`-torsion over `F_{p^k}` with
`k=ord_n(p)` huge (Miller/embedding audit: `k=23..3916` on fixtures). The
isogeny `π-1` has kernel `E(F_p)` and degree `n`; any rational function
invariant under translation by `G` factors through this degree-`n` isogeny and
therefore has degree `≥n`, far above the interval degree `2L` or the target
`O~(M)` representation. Translation quotients such as the degree-3/4 quotient
`R` from `ORIENTED_HALF_ORBIT_OPTION.md` give only a local prefix-product
recurrence; they do not evaluate a prefix at `Q` without walking or using a
fast interval-product algorithm.

The trace relation `p≡t-1 (mod n)` with `|t|≤2√p` was checked exactly on the
fixtures (`t=-5,-15,-3`; `p mod n=(t-1) mod n`). It is just `nG=O` from
Hasse/characteristic polynomial and supplies no small-degree norm for a block:
`π` itself has degree `p≈n`, and `π-1` has kernel `E(F_p)` of order `n`. The
relevant obstruction is the subgroup/coset one above, not nonexistence of all
small isogenies; special CM curves with small non-scalar endomorphisms remain a
separate family outside the generic analysis (and still cannot make an
`M`-block a coset of an order-`M` subgroup).

### 2.8 Other "collapse the outer product" identities

- **Product-tree multiplicativity** only partitions factors; total degree/
  leaf count is preserved unless a resultant/isogeny collapses a block.
- **Translation of roots** `F_{I+T}(α)=∏_{i∈I}(α-x(T+iG))` moves the target
  point (or applies a `(2,2)` Kummer correspondence); it does not give a
  scalar Möbius map of `α` that reduces the product degree.
- **Inversion** `x(iG)=x(-iG)` identifies the two signs (constant factor 2),
  no exponent change.
- **Permutation symmetry** of `S_4` in its four x arguments does not apply as
  a free swap of the three progressions `A,B,C` (their step scales `1,M,M^2`
  differ); even a symmetric grid saves only a constant factor.
- **Characteristic-`p`/polynomial-function tricks** do not collapse the
  interval: the roots are in `F_p`, so `F_I` divides `X^p-X`, but its degree is
  still `L`; reducing exponents mod `p` leaves degree `~p≈n` objects and no
  `O~(M)` circuit. `n` prime gives no small subgroup/character support to
  Fourier-transform the indicator of an interval (`gcd(n,p-1)=1` also kills
  rational multiplicative characters).

---

## 3. Cost / representation summary

Let `L=M^3`, `M=n^{1/3}`; `O~` suppresses polylog factors in `M` (fast
polynomial multiplication/resultants).

| Mechanism | Object / representation | Setup + query cost | Space | Verdict |
|---|---|---:|---:|---|
| Direct streaming orbit | `L` point multiples | `O(L)` | `O(1)` | baseline `M^3` |
| Two-level BDFLS | `h_I` deg `~√L`, `E_J` deg `~√L` | `O~(L^{1/2})=O~(M^{3/2})` | `O~(M^{3/2})` | true square-root baseline; not target |
| Three-level materialised nested resultant | `x_bc` table `M^2`, `R_BC` deg `M^2`, `E_BC` deg `2M^2` | `O~(M^2)` setup + target | `Θ(M^2)` | **excluded `M^2=L^{2/3}` object** |
| Theta/Kummer block norm | degree-`M` theta section / `M`-torsion norm | no rational degree-`M` isogeny; full `M`-torsion `M^2` grid | `M^2` if full torsion | proof obstruction (prime order, `M<n`) |
| EDS rewrite | window `W_{k±i}` length `2L-1` + `W_k^{2L}` | `O(L)` or secret-index oracle | `O(L)` / oracle | tautology; `W_k` not x-only |
| Weil reciprocity | pairing `f_Q(div h_I)=h_I(div f_Q)` | tautology / original eval at `Q` | — | no shortcut |
| Bivariate/scalar nested norm (`S4`) | product over `M^3` entries of degree-4 kernel | `O~(M^2)` standard; no O~M circuit found | `O(M)` streaming possible, time `M^2` | open circuit question; `M^2` barrier |
| Scalar product tree / block split | `L` scalar leaves or `M` blocks of `M^2` | `O(L)` or `O(M^2)` | `O(M)` / `O(M^2)` | no gain over BDFLS |
| Frobenius/translation quotient | invariant function under `G`-translation | degree `≥n`; local quotient only | — | no evaluation at `Q` |
| **Required target** | **compact `O~(M)` representation/evaluator** | **`O~(M)`** | **`O~(M)`** | **not achieved** |

Toy materialised numbers (T1009): `M=2,3,4` gives `M^2` pairs `4,9,16`,
`deg R_BC=4,9,16` (`nz=deg+1`), `deg E_BC=8,18,32` (`nz=9,19,33`). T101/T211
`M=2,3` give the same degrees with one `8/9` nonzero drop at T101 `M=2`
(generic density, isolated finite-field drop). `S4` tensor flattening rank on
T1009 is `2,3,4,5` at `M=2,3,4,6` (degree bound `≤5`).

---

## 4. Proved vs empirical vs open; curve assumptions; falsification

**Assumptions.** `E/F_p: y^2=x^3+a x+b`, `p>3` prime, `n=#E(F_p)` prime,
`G` order `n`, target `Q`, `n≠p`, no exceptional embedding degree; for the
isogeny/theta subgroup argument, `1<M<n`, `p∤M`, `M^2<n` (at `M≈n^{1/3}`,
automatic for large `n`), no special CM-family isogeny shortcut. The
toy fixtures satisfy `p∈{101,211,1009}`, `n∈{107,227,1013}` prime.

**Proved / exact.**
- `S_3` biquadratic factorisation and symmetry; `S_4` fixed-degree resultant,
  symmetry, degree `≤4` per variable, zero-set equivalence with signed
  four-point/triple sums; EDS/division-polynomial identity and product rewrite;
  Weil-reciprocity tautology; Frobenius trace relation `p≡t-1 (mod n)`.
- No rational `M`-torsion when `gcd(M,n)=1`; no subgroup/coset of order `M`
  contains a block of `G`-translates (since it would contain the order-`n`
  point `G`, prime `n>M`); a theta multiplication/norm collapse requires such
  a subgroup/coset (or `M G=O`), absent here; translation-invariant functions
  under `G` have degree `≥n` (pullback under the degree-`n` isogeny with
  kernel `E(F_p)=<G>`). This is independent of whether unrelated small
  isogenies exist over `F_p` or in special CM families.
- Materialised resultant/intermediate degrees `M^2`/`2M^2`; counting
  obstruction for materialised nested resultants (`max(a,bc)≥√(L/2)` or
  `√(L/4)`); operation counts for streaming/scalar/ring-lift formulations.

**Empirical / finite-toy.**
- All exact toy checks/output counts (S3/S4 identity counts, no rational
  stabilisers, EDS identity `11236/11236` and `8588/8588`, product rewrite
  `24/24`, Weil `6/6`, signed-sum zero-set `8/8`, `R_BC`/`E_BC` degrees and
  density, flattening rank `5` at `M=6`). These are finite (`p≤1009`, `M≤6`)
  and do not establish asymptotic constants or cryptographic-scale density.
- `W_k` collision values and `W_k≠W_{n-k}` counts; lack of small translation
  stabilisers on tested blocks (the no-torsion theorem already forces this).

**Open / not proved.**
- No unconditional lower bound against an arbitrary non-resultant algebraic
  circuit exploiting the correlated progression roots (the `S4` triple norm
  could conceivably have a special sub-`M^2` contraction not found here).
- Special CM/endomorphism families, extension-field theta constructions, and
  non-`F_p`-rational isogenies were not analysed and may fall outside the
  generic obstruction; special families are not part of the ordinary
  prime-field objective.
- No cryptographic-scale implementation, constants, or `O(n^{1/3})` ECDLP
  claim; the two-level `O~(n^{1/2})` baseline remains the concrete best-known
  structured evaluator in this note.

**Evidence that would refute this note's obstruction (positive mechanism).**
1. An explicit `O~(M)`-work/space arithmetic circuit or algorithm evaluating
   `∏_{a,b,c}S_4(X_a,Y_b,Z_c,α)` (or `Res_Z(h_A,E_{BC})`) from the degree-`M`
   polynomials and `α`, with **no** `M^2` table/intermediate and preprocessing
   `O~(M)`, matching direct products on independent curves and measured
   slopes near `1` (not `2`) in `M`.
2. A compact description/factorisation of `E_{BC}(α,Z)` or `R_{BC}` with
   `M^{o(1)}` parameters and `O~(M)` evaluation, or a displacement operator
   with rank `M^{o(1)}` and generators not requiring the `M^2` pair table
   (Direction 5).
3. A genuinely fast non-torsion theta/EDS/net identity for a block/interval
   using only `O~(M)` public-index data with no secret-index oracle, or a
   rational degree-`M` isogeny/block-coset collapse (impossible over prime
   order `n` with `M<n` for `F_p`-rational kernels, but a special non-rational
   or CM mechanism would need its own full cost accounting).
4. Conversely, proving an `Ω(M^{2-o(1)})` algebraic-circuit lower bound for
   the generic triple norm, or a conditional reduction showing this specific
   `S4` progression norm solves 3SUM/6SUM-type problems at `O~(M)`, would
   strengthen the obstruction from model-specific to a sharper theorem.

Without such a mechanism, the balanced three-level decomposition remains
obstructed at `Θ(M^2)=Θ(L^{2/3})`, nested materialised resultants optimize
back to the two-level `L^{1/2}` evaluator, and no `n^{1/3+o(1)}` prime-field
interval-product algorithm is established.

## Audit note (`INTERVAL_PRODUCT_NONMATERIALIZED_AUDIT.md`)

Negative/model-specific conclusion stands; toy rerun internal0.028s/wall0.19
character-identical; verified fixtures/traces/EDS counts11236,8588,24/W_m/W_k
counts/quasi-period/S3/S4 degrees(4,4,4,4,4,3)540 terms/theta identity/coset
order/degree pi-1/invariant degree n/R_BC/E_BC degrees/flattening ranks/
counting bound. Errors/corrections:
1. E_BC is NOT four-sign S4 product: Res_Z(h_A,E_BC) covers only A±(B+C),
   misses mixed signs A+B-C,A-B+C. T101 M2 14 signed x-values vs11 E_BC roots
   (3 missed); M3 39 vs31 (8); T1009 M4 84 vs69 (15). At T101 M2 alpha=x(3G)=0
   S4 product zero but Res_Z(h_A,E_BC)=84 mod101 !=0. M2 barrier remains but
   E_BC alone not interval-product zero test.
2. False product-tree translation identity F_[0,2K)(alpha) != F_[0,K)(alpha)
   F_[0,K)(x(Q-KG)); counterexample T1009 K2 interval[1,5) k7 left353 vs
   proposed209 mod1009. Correct object two-branch translation norm; scalar
   product trees still Theta(L) leaves.
3. "No rational degree-M isogeny" false/inconsistent: prime order forbids
   degree-M isogeny whose kernel/coset contains G or block diff, not existence
   of Fp-rational isogeny with non-rational kernel; order-M norm needs M kernel
   points not full M^2 torsion grid.
4. S4 product systematic degeneration triple (a=M-1,b=M-2,c=0) A+B=C -> S3=0,
   factor degree3 root infinity; observed total degree4M^3-1 (31,107,255,863);
   needs homogeneous/separate treatment; variable typo W=alpha roots in Z.
5. Toy 8/8 root-only: M2,3 eight entries only6 distinct x-values; all in
   signed_x; no nonzero controls/E_BC zero-set test; independent exhaustive
   confirms S4 zero-set.
6. Weil reciprocity test only tautology; displayed h_I(div f_Q) needs
   normalized Miller/regularization at O.
7. Minor EDS window 2L (or2L-1 if k in window); no-telescoping/mixed-volume/
   birthday comments heuristic/model-specific; linear 3SUM kernel flattening
   <=3/two-vs-one<=2/CP<=4. Algebraic-circuit question open.
