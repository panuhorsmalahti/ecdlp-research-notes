# Fast evaluation of elliptic interval products (Direction 1)

**Scope:** ordinary prime-field ECDLP setting of `CODEX_NEXT_IDEAS.md` Direction 1:
`E/F_p : y^2 = x^3 + a x + b`, `p > 3`, `n = #E(F_p)` prime, `G` of order `n`,
`n != p`, no exceptional embedding degree, target `Q`, interval
`I = {s_0, ..., s_0+L-1}`, and

\[
F_I(X)=\prod_{i\in I}\bigl(X-x([i]G)\bigr).
\]

Code: `interval_product_fast_toy.py` · output: `interval_product_fast_output.txt`
(deterministic substantive output, script-reported runtime < 1 s; exact mod-`p`
arithmetic). This note is read-only with respect to existing workspace files.
No existing file was modified.

## 0. Verdict

**No algebraic compression beyond the two-level Bernstein–De Feo–Leroux–Smith
(BDFLS) square-root evaluator was found; the natural three-level balanced
decomposition has a generically dense intermediate of size \(\Theta(M^2)\),
not \(\Theta(M)\).**

For `L = M^3` and the natural decomposition `i-1 = a + M b + M^2 c`:

- the pairwise `B+C` table `x([Mb]+[M^2c]G)` has `M^2` entries;
- the pair-sum polynomial `R_{BC}(U) = prod_{b,c}(U - x([M(b+1)]G+[M^2(c+1)]G))`
  has degree `M^2` and generically `M^2+1` dense coefficients;
- the target-dependent product polynomial `E_{BC}(alpha,Z) = prod_{b,c} q(alpha,Z,x_{bc})`
  has degree **`2 M^2`** in `Z` and generically `2 M^2+1` dense coefficients
  (symbolically in `alpha` and `Z`, `(2M^2+1)^2 = Theta(M^4)` coefficients);
- the nested `S_4` intermediate
  `T_1(V,W) = prod_a S_4(x_a,V,W,alpha)` is bivariate of bidegree `(4M,4M)`
  and measured dense with `~(4M+1)^2 = Theta(M^2)` nonzero terms.

Since `L = M^3`, this is \(\Theta(L^{2/3})\), **larger than** the two-level
\(\widetilde O(\sqrt L)\) object size and far from the desired
\(\widetilde O(M)=L^{1/3}\).

Within the nested-resultant architecture there is a short counting obstruction
(Section 3): if the intermediate product over `J x K` is materialized and a
three-level resultant covers the interval (using the two inevitable signs
`A +/- (B+C)`), then

\[
\max(|I|,\ |J||K|)\ \ge\ \sqrt{L/2}
\]

(or \(\sqrt{L/4}\) with two sign layers), so the optimised three-level nested
resultant only reproduces square-root cost; the balanced `M x M x M` split is
strictly worse. Escaping this requires an explicit `O~(M)` representation or
evaluation of the degree-\(\Theta(M^2)\) intermediate (or a non-resultant
translation trick), which was not found.

**Preprocessing red flag:** the natural three-level construction already
requires storing/computing the `M^2` pair table and/or degree-`M^2` polynomial
`R_{BC}`. At the ECDLP target `L = n`, `M = n^{1/3}`, this is a
`Theta(n^{2/3})` target-independent table, exactly the excluded
Bernstein-type/preprocessing scale (and larger than `sqrt n`). It is charged in
the toy and is not free.

No `O(n^{1/3})` or sub-rho ECDLP algorithm is claimed. The toy does not prove a
lower bound against all non-resultant algorithms; see Section 5 for what would
refute the obstruction.

---

## 1. Exact identities

All identities below are over `F_p` with `p > 3`, `x(P)` finite unless stated,
and indices reduced mod `n` with no zero index in the tested sets.

### 1.1 Biquadratic relation and translation norm

For `S_3(X,Y,U) = F_0(X,Y) U^2 + F_1(X,Y) U + F_2(X,Y)`,

\[
\begin{aligned}
F_0(X,Y) &= (X-Y)^2,\\
F_1(X,Y) &= -2\bigl[(X+Y)(XY+a)+2b\bigr],\\
F_2(X,Y) &= (XY-a)^2 - 4b(X+Y),
\end{aligned}
\]

one has, for points `P,Q` with `x(P)=X`, `x(Q)=Y`,

\[
F_0(X,Y)\,(U-x(P+Q))(U-x(P-Q)) = S_3(X,Y,U).
\]

Equivalently, with `q(alpha,Z;x)=F_0(Z,x) alpha^2 + F_1(Z,x) alpha + F_2(Z,x)`,

\[
q(\alpha,Z;x(Q)) = F_0(Z,x(Q))\,(\alpha-x(P+Q))(\alpha-x(P-Q)),
\qquad Z=x(P).
\]

**Single-translation norm identity.** For an interval `I` and translation
`T=[t]G`, with `h_I(Z)=prod_{i in I}(Z-x([i]G))`,

\[
\prod_{i\in I}(\alpha-x([i]G+T))(\alpha-x([i]G-T))
=
\frac{\operatorname{Res}_Z\bigl(h_I(Z),\,q(\alpha,Z;x(T))\bigr)}
     {\operatorname{Res}_Z\bigl(h_I(Z),\,F_0(Z,x(T))\bigr)}.
\tag{1}
\]

The denominator is \(\prod_{i\in I}F_0(x_i,x(T))\) and is nonzero in the
nondegenerate test cases. Toy check: `3/3` exact on T1009 (`translation
identity` section); biquadratic checks: `32/32` per fixture, `192` total passes
across 6 fixtures.

**Product-tree identity.** For `I = I_1 ⊔ I_2`,
`F_I(X) = F_{I_1}(X) F_{I_2}(X)` and
`h_I(Z) = h_{I_1}(Z) h_{I_2}(Z)`; verified pointwise `3/3`.

### 1.2 Two-level BDFLS evaluator (baseline)

Take an index system `(I,J)` such that the maps `(i,j) -> i+j` and `(i,j) -> i-j`
are injective with disjoint images, and `I+J`, `I-J` are subsets of `S`.
Define

\[
\begin{aligned}
h_I(Z)&=\prod_{i\in I}(Z-x([i]G)), &\deg h_I &= |I|,\\
D_J(Z)&=\prod_{j\in J}F_0(Z,x([j]G))
      =\prod_{j\in J}(Z-x([j]G))^2, &\deg D_J &= 2|J|,\\
\Delta_{I,J}&=\operatorname{Res}_Z(h_I,D_J),\\
E_J(\alpha,Z)&=\prod_{j\in J}q(\alpha,Z;x([j]G)), &\deg_Z E_J &= 2|J|.
\end{aligned}
\]

Then (`Lemma 4.9` / `Algorithm 2` of BDFLS, arXiv:2003.10118):

\[
h_{I+J}(\alpha)\,h_{I-J}(\alpha)
=
\frac{\operatorname{Res}_Z\bigl(h_I(Z),E_J(\alpha,Z)\bigr)}
     {\Delta_{I,J}}.
\tag{2}
\]

For `S` a consecutive interval `[A,A+L-1]` one may use
`J={1,...,b}` and
`I={A+b+k(2b+1) : 0<=k<K}`, `K=floor(L/(2b+1))`. Then `I+J` and `I-J` cover
`S` minus the `K` centers `I` and a tail of length `<2b+1`; the remaining set
`K_rem` has size `|I|+tail`. With `b ~ sqrt(L/2)`, all of
`|I|`, `|J|`, `|K_rem|`, `deg h_I`, `deg E_J` are `O(sqrt L)`. The target-
independent objects `h_I, D_J, Delta` are reusable; only `E_J(alpha,Z)`
(degree `2|J|`) and the final resultant depend on the target `alpha`.
No `M^2` table is needed. Evaluated via (2) in the toy: `35/35` M-cases
exact against direct product (including at roots and at an extraneous-index
control).

### 1.3 Three-level natural nested resultant

Use the shifted consecutive interval (shifted so the three component
progressions avoid identity and degeneracy):

\[
S=[s_0,s_0+M^3-1],\qquad s_0=1+M+M^2,
\]

with points

\[
A_a=[1+a]G,\qquad B_b=[M(b+1)]G,\qquad C_c=[M^2(c+1)]G,
\qquad 0\le a,b,c<M.
\]

Then `[1+a+Mb+M^2c]G` for `a,b,c in [0,M-1]` is exactly `S`, and
`M^3+M^2+M < n` was enforced in all tests. All `A_a,B_b,C_c` are nonidentity,
and `x(A_a) != x(B_b+C_c)` in the tested range.

Define `x_{bc}=x(B_b+C_c)` for `0<=b,c<M` (requires `M^2` pair points/additions),
and

\[
\begin{aligned}
R_{BC}(U)&=\prod_{b,c}(U-x_{bc}), &\deg R_{BC}&=M^2,\\
E_{BC}(\alpha,Z)&=\prod_{b,c} q(\alpha,Z;x_{bc}), &\deg_Z E_{BC}&=2M^2,\\
\Delta_{A,BC}&=\prod_{a,b,c}F_0(x(A_a),x_{bc})
            =\operatorname{Res}_Z(h_A,R_{BC})^2, &\deg D_{BC}&=2M^2.
\end{aligned}
\]

Here `h_A(Z)=prod_a(Z-x(A_a))` has degree `M`. The exact identity is

\[
\operatorname{Res}_Z\bigl(h_A(Z),E_{BC}(\alpha,Z)\bigr)
=
\Delta_{A,BC}
\prod_{a,b,c}
(\alpha-x(A_a+B_b+C_c))(\alpha-x(A_a-B_b-C_c)).
\tag{3}
\]

Thus one resultant yields the **double-sign** product, not `F_S(alpha)`
alone. Even in this natural grid the minus companions
`x(A_a - (B_b+C_c))` are generically extra roots outside `S` (for example
`A_0-(B_0+C_0)` has absolute index `s_0-2 = M^2+M-1`, not in `S`). The toy
controls confirm: at `alpha=x([s_0-2]G)`, direct `F_S(alpha) != 0` and the
two-level evaluator returns that nonzero value, while the three-level signed
resultant returns `0`. To produce `F_S` exactly one must either use an index
system whose `I+J+K` and `I-J-K` images are disjoint subsets of `S` (constant
1/2 density) or otherwise separate/remove the extra sign roots.

**Sizes (all generic; verified dense at toy scale):**

| Object | Degree / support | Coefficients | Target-dependent? |
|---|---:|---:|---|
| `x_{bc}` table | `M^2` points | `M^2` field elements | no (table), reusable |
| `R_{BC}(U)` | `M^2` | `M^2+1` | no, reusable |
| `D_{BC}(Z)=prod F_0` | `2M^2` | `2M^2+1` | no, reusable |
| `h_A(Z)` | `M` | `M+1` | no, reusable |
| `E_{BC}(alpha,Z)` fixed target | `2M^2` in `Z` | `2M^2+1` | **yes** |
| `E_{BC}(X,Z)` symbolic | `(2M^2,2M^2)` bidegree | `(2M^2+1)^2 = Theta(M^4)` | no (but depends on all `x_{bc}`) |
| `S_4` tower `T_1(V,W)` | bidegree `(4M,4M)` | `(4M+1)^2 = Theta(M^2)` | yes (fixed `alpha`) |
| next `S_4` scalar product | degree `4M^2` in `V` etc. | `Theta(M^2)` | yes |

The nested `S_4` tower is: with
`S_4(x_a,x_b,x_c,alpha)=Res_U(S_3(x_a,x_b,U), S_3(x_c,alpha,U))` (degree `4`
in each variable), set `T_1(V,W)=prod_a S_4(x_a,V,W,alpha)`; then
`prod_c T_1(V,x_c)` has degree `4M^2` in `V` (`Theta(M^2)` coefficients), and
evaluating the product over `b` gives a scalar. Both the bivariate `T_1` and
the next univariate stage are generically `Theta(M^2)` dense. The homogeneous
quadratic resultant formula used for `S_4` was checked against the generic
resultant `50/50` on nondegenerate random points; bivariate interpolation of
`T_1` passed `2/2` off-grid checks for every `M=2..8`.

### 1.4 Reusable representation across targets / layers

- Two-level: `h_I`, `D_J`, `Delta_{I,J}` are target-independent and
  `O~(sqrt L)` reusable. Only `E_J(alpha,Z)` (degree `2|J|`) and one resultant
  are per-target. This is the genuine square-root representation.
- Three-level: `x_{bc}`, `R_{BC}`, `h_A`, `Delta` are reusable but already
  `Theta(M^2)` to store/construct. `E_{BC}(alpha,Z)` is per-target and has
  `Theta(M^2)` coefficients; building it from the `M^2` quadratics takes
  `Theta(M^2)` fast-model work and `Theta(M^2)` output/live storage. The
  symbolic bivariate `E_{BC}(X,Z)` is `Theta(M^4)`, worse. No common compact
  (size `O~(M)`) representation of the successive layers was found. Reusing
  `R_{BC}` does not lower the per-target `E_{BC}` cost or the `Theta(M^2)`
  setup/memory.

---

## 2. Cost accounting

Let `L = M^3`; fast-polynomial model means quasi-linear polynomial
multiplication/remainder trees/half-gcd resultants, giving `O~` field ops in
the dominant polynomial degree. Schoolbook costs measured by the toy are
strictly larger and are reported separately in Section 4.

| Method | Preprocessing | Target-dependent time | Space | Target-dependent? | Hidden table / red flag |
|---|---|---|---|---|---|
| Direct streaming orbit | none (or scalar mult of start) | `O(L)` EC adds + `O(L)` mults | `O(1)` | yes | none |
| Direct with orbit table | `O(L)` EC adds | `O(L)` mults | `O(L)` | yes | `O(L)` table; baseline only |
| Two-level BDFLS | `O~(sqrt L)` (`h_I,D_J,Delta`, `I,J,K_rem` points) | `O~(sqrt L)` (`E_J` degree `2|J|`, one resultant, `O(|K_rem|)` direct leftovers) | `O~(sqrt L)` peak coefficients | yes | none; no `M^2` table |
| Three-level balanced natural grid `(M,M,M)` | `O~(M^2)` (`x_{bc}` `M^2` EC adds, `R_{BC}` degree `M^2`, `h_A`, `Delta`) | `O~(M^2)` (`E_{BC}` degree `2M^2`, one resultant of degrees `M` and `2M^2`) | `O(M^2)` live coefficients + `M^2` pair table | yes | **`Theta(M^2)=Theta(L^{2/3})` table `x_{bc}`/`R_{BC}`** |
| Three-level nested resultant, optimised | `O~(t)` allow `t=max(|I|,|J||K|)` | `O~(t)` | `O(t)` | yes | optimised `t>=sqrt(L/2)`; recovers two-level, not cube root |
| Target asked by Direction 1 | `O~(M)` | `O~(M)` | `O~(M)` | yes | **no `M^2` table**; not achieved |

At the ECDLP substitution `L = n`, `M = n^{1/3}`, a `Theta(M^2)` table is
`Theta(n^{2/3})`; this is the concealed-Bernstein/explicit-preprocessing scale
explicitly disallowed in the task. Even if that table were supplied for free,
`E_{BC}(alpha,Z)` still requires forming/reading `Theta(M^2)` coefficients per
target (unless an unbuilt fast evaluation mechanism exists), so the balanced
construction does not reach the desired `O~(M)` target.

**Counting obstruction within materialised nested resultants.** Suppose a
three-component nested resultant has component index sets `I,J,K` with first
product over `J x K` (materialising the intermediate of degree
`Theta(|J||K|)`) and outer resultant with degree `|I|` polynomial. Fast-model
work is `Theta~(max(|I|, |J||K|))`. The biquadratic relation produces at least
the two sign images `I+J+K` and `I-J-K` (or with a second sign layer four
sign classes modulo overall negation); at most `Theta(1)` distinct x-values
of `S` per triple can be covered, so covering `L` consecutive elements needs
`Theta(|I||J||K|) >= L/2` (two signs) or `>= L/4` (four signs). Hence

\[
\max(|I|,|J||K|)^2 \ge |I|\,|J||K| \ge L/2
\quad\text{(or }L/4\text{),}
\]

so `t = max(|I|,|J||K|) >= sqrt(L/2)` (or `sqrt(L/4)`). The balanced
`M x M x M` grid has `|J||K| = M^2 = L^{2/3}`, which is larger than
`sqrt(L/2)` for `M>2`; optimising the split drives `|I| ~ |J||K| ~ sqrt L`
and just reproduces square-root complexity (with at best a constant factor
from using four sign classes). This is a model-specific obstruction for
nested resultants with a materialised intermediate, not an unconditional lower
bound on all algorithms.

---

## 3. Toy results (`interval_product_fast_toy.py`)

Fixtures: T101 (`p=101,n=107`), T211 (`p=211,n=227`), T1009
(`p=1009,n=1013`), T2003 (`p=2003,n=2039`), T4001 (`p=4001,n=3917`), plus an
independently generated deterministic prime-order curve GEN10
(`p=1013,a=95,b=550,n=1031,G=(1,82)`, seed 20261215). `S=[s0,s0+M^3-1]`,
`s0=1+M+M^2`, `M=2..8` subject to `M^3+M^2+M < n` (so T101 supports `M<=4`,
T211 `M<=5`; T1009/T2003/T4001/GEN support all `M=2..8`; `35` total M-cases).
The edge `T1009, M=8` has `S` crossing `n/2` (duplicate x-coordinates as
indices describe `x(P)=x(-P)`); the exact multiset identities still pass.

**Exact checks/controls (all 35 cases):**

- biquadratic identity: `32/32` per fixture (`192` total);
- direct product vs two-level evaluator: exact at all 4 targets/M;
- three-level signed resultant vs direct double-sign product: exact at all 4
  targets/M;
- plus-root target in `S`: direct `F_S=0`, both evaluators return `0`;
- extraneous-minus target `s_minus=M^2+M-1 = A_0-(B_0+C_0)` not in `S`:
  direct `F_S != 0`, two-level equals direct, three-level signed product is
  `0` (it contains an extra minus root);
- two generic targets per M not roots: direct nonzero; three-level equals
  double-sign product and differs from direct `F_S` (as expected since the
  double-sign product has extra roots);
- single-translation norm identity `3/3`; product-tree `3/3`; `S_4` formula
  vs generic resultant `50/50`; `T_1` interpolation off-grid checks `2/2` for
  every `M=2..8`.

**Representative T1009 measurements (generic target):**

| M | L | 2lvl `|I|,|J|,Krem` | 2lvl deg `h_I,D_J,E_J` | 3lvl `M^2` pairs, deg `R_BC`, deg `E_{BC}` | direct target ops | 2lvl target ops | 3lvl target ops | 2lvl pre ops | 3lvl pre ops | 2lvl mem | 3lvl mem |
|---:|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| 2 | 8 | 2,1,4 | 2,2,2 | 4,4,8 | 16 | 25 | 145 | 33 | 73 | 5 | 16 |
| 3 | 27 | 5,2,7 | 5,4,4 | 9,9,18 | 54 | 96 | 604 | 144 | 261 | 10 | 36 |
| 4 | 64 | 7,4,8 | 7,8,8 | 16,16,32 | 128 | 256 | 1607 | 332 | 617 | 17 | 64 |
| 5 | 125 | 8,7,13 | 8,14,14 | 25,25,50 | 250 | 573 | 3598 | 627 | 1283 | 29 | 100 |
| 6 | 216 | 11,9,18 | 11,18,18 | 36,36,72 | 432 | 952 | 7021 | 1044 | 2365 | 37 | 144 |
| 7 | 343 | 18,9,19 | 18,18,18 | 49,49,98 | 686 | 1227 | 12348 | 1615 | 3973 | 37 | 196 |
| 8 | 512 | 22,11,28 | 22,22,22 | 64,64,128 | 1024 | 1773 | 20243 | 2303 | 6281 | 45 | 256 |

(Field-op counter: scalar mults/adds in schoolbook polynomial routines, product
trees, resultants, direct root products; EC additions and inversions not in
these numbers. `mem` is peak live field elements including the relevant point
lists/pair table; product-tree breakdown at M=8 T1009: 2lvl peak 45,
3lvl peak `E_{BC}` 192, peak `R_BC` 128, `ecAddsPre=64`.)

Density: at T1009 M=8, `E_{BC}(alpha,Z)` has `129/129` nonzero coefficients and
`R_BC` has `65/65`; across all cases occasional coefficients vanish mod `p`
(e.g. `32/33`, `439/441`), but counts are always `>~98%` of the generic full
count. Pair sums `x_{bc}` are asserted all distinct (`M^2`). No symmetry
reduction was observed; the repeated `A<->B` swap symmetry of the *symmetric*
pair grid does not apply here because the three progressions use distinct
scales `1,M,M^2`.

**`S_4` bivariate `T_1` density (T1009, fixed generic `alpha=37`):**

| M | grid `(4M+1)^2` | nonzero terms | deg V | deg W |
|---:|---:|---:|---:|---:|
| 2 | 81 | 81 | 8 | 8 |
| 3 | 169 | 169 | 12 | 12 |
| 4 | 289 | 289 | 16 | 16 |
| 5 | 441 | 439 | 20 | 20 |
| 6 | 625 | 625 | 24 | 24 |
| 7 | 841 | 841 | 28 | 28 |
| 8 | 1089 | 1089 | 32 | 32 |

Log-log slope of nonzero terms vs M: `1.88` (theory `2`): `T_1` is indeed
`Theta(M^2)`, not `Theta(M)` or sparse.

**Measured scaling caveats (important).**

- With schoolbook polynomial arithmetic used in the toy, measured log-log
  slopes vs M on T1009 are: direct target `3.00`; two-level target `3.11`;
  three-level target `3.56`; three-level preprocessing `3.21`. The
  two-level schoolbook target cost is `O(b^2)=O(L)` (and at `M=8` is even
  `1773 > 1024` direct mults), so the toy's measured field-op counts do **not**
  show the practical square-root speedup at these tiny sizes. The reliable
  scaling is the object size/degree: two-level peak coefficients slope `1.63`
  (theory `1.5`), three-level peak `E_{BC}` `2.00`, three-level memory `2.00`,
  `T_1` terms `1.88` (theory `2`), and degree proxy slopes `1.36` vs `2.18`
  (theory `1.5` vs `2`). The BDFLS `O~(sqrt L)` claim assumes fast polynomial
  multiplication and fast resultants (half-gcd); the toy confirms the exact
  identities and the representation-size separation, not large-size constants.
- `E_{BC}(alpha,Z)` is target-dependent and changes with `alpha`; the reusable
  `R_{BC}`/`x_{bc}` already cost `Theta(M^2)` per setup, and evaluation with
  the toy's schoolbook product tree/resultant costs `O(M^4)` field ops for the
  product tree plus `O(M^3)` for the Euclidean resultant (fast model:
  `O~(M^2)`). This is worse than `L^{2/3}` in the schoolbook model and at best
  `L^{2/3}` in the fast model, while two-level is `L^{1/2}` in the fast model.
- All tests are finite toys (`p <= 4001`, `M <= 8`, `L <= 512`), exact
  arithmetic, and do not constitute cryptographic-scale evidence or a proof
  for all curves.

---

## 4. Relation to existing workspace notes

- **Recurrences/divisors** (`POLY_RECURRENCE_RANK_PROOF.md`,
  `COORDINATE_RECURRENCE_LOWER_BOUND.md`, `LINEAR_RECURRENCE_SCALAR_SEQ_TOY.md`):
  the toy's translation identity (1) is the exact finite-interval form of
  `P -> P+T` translation; it does not provide a low-order scalar recurrence.
  The coordinate-recurrence divisor bounds do not bound polynomial-in-index
  coefficient degree here; they concern rational functions on `E`, whereas
  the three-level intermediate is a dense symmetric function of `M^2` pair
  roots.
- **3SUM/kSUM and pair-sum norms** (`WEDGE_MULTIPOINT_ALGORITHMS.md`,
  `STRUCTURED_NORM_ALGORITHMS.md`, `WAGNER_GENERALIZED_BIRTHDAY_AUDIT.md`,
  `FOURIER_SPARSE_KSUM_AUDIT.md`): the degree-`M^2` pair-sum polynomial
  `R_{BC}(U)` and its `2M^2`-degree resultant factor are the same
  representation bottleneck as the `N=B^2` terminal norm/grid objects in
  those notes, now at `N=M^2=L^{2/3}`. The triple resultant is a structured
  3SUM/tensor-norm computation over three progressions; materialising its
  intermediate is exactly what the pair-sum/ternary-wedge work found to be
  `Theta(N)` or worse in dense coefficients, while the final scalar is a
  compact certificate only obtainable at that cost without a new evaluation
  circuit. The workspace's 3SUM-indexing/kSUM tradeoff notes therefore predict
  the same obstacle: the desired `L^{1/3}` total would require an `O~(M)`
  query/representation not present in the materialised norm model.
- **Symmetrization/resultants**: the symmetric `T_1(V,W)` test confirms that
  even after using the homogeneous `S_4` resultant formula and exact
  interpolation, no sparse monomial/symmetry collapse occurs in the generic
  bivariate intermediate; only constant-factor symmetries (if any) could
  apply.

---

## 5. Precise obstruction, what would refute it, and open status

**Proved / exact here:**

- identities (1), (2), (3), product-tree multiplicativity, biquadratic and
  homogeneous `S_4` formulas: exact algebra over `F_p`;
- explicit representation sizes: `x_{bc}` table `M^2`, `R_{BC}` degree `M^2`,
  `E_{BC}(alpha,Z)` degree `2M^2`, `T_1` bidegree `(4M,4M)`;
- counting lower bound for materialised nested resultants:
  `max(|I|,|J||K|) >= sqrt(L/2)` (or `sqrt(L/4)` with four sign classes);
- toy exactness `35/35` cases and `192` biquadratic / `3/3` translation /
  `50/50` `S_4` / `2/2` interpolation checks.

**Empirical / finite-toy:**

- generic density and distinctness of pair sums/coefficients for the tested
  fixtures, `M=2..8`; measured ops/slopes and memory;
- no compression mechanism was found.

**What would refute the obstruction:**

1. An explicit algorithm/representation computing `F_S(alpha)` (or the
   degree-`2M^2` resultant in (3)) in `O~(M)` fast-model time and `O~(M)`
   space, with `O~(M)` preprocessing and **no** `M^2` table, whose exact
   values match direct product on independent curves and whose measured
   slopes in `M` are near `1` (not `2`); or
2. a compact circuit/factorization of `E_{BC}(alpha,Z)` or `R_{BC}` with
   `M^{o(1)}` parameters and cheap evaluation, or a displacement operator
   family (Direction 5) of rank `r=M^{o(1)}` with generators computable
   without forming the `M^2` table; or
3. a non-resultant translation/algebraic identity that avoids the `J x K`
   product altogether while still evaluating all `M^3` factors.

Any such claim would need independent review before an exponent claim; the toy
can be extended with an explicit falsification test by comparing a proposed
compact evaluator against direct product on the same fixtures/M values and
checking its preprocessing and space do not hide an `M^2` object. Without such
a mechanism, the balanced three-level decomposition remains obstructed at
`Theta(M^2)=Theta(L^{2/3})` intermediate size and cannot reach
`L^{1/3+o(1)}`; the nested-resultant optimum collapses to the known
square-root two-level evaluator. This does not rule out non-resultant
approaches, special curves, or a future representation breakthrough, and no
practical non-Bernstein `O(n^{1/3})` prime-field ECDLP algorithm is claimed.

## 6. Files

- `INTERVAL_PRODUCT_FAST_OPTION.md` (this note)
- `interval_product_fast_toy.py` (exact toy, deterministic substantive output)
- `interval_product_fast_output.txt` (captured output; runtime line varies)

## Audit note (`INTERVAL_PRODUCT_FAST_AUDIT.md`)

Pass on math/reproduction/statistics; obstruction and M^2 preprocessing red
flag correct within materialized-nested-resultant model; toy rerun0.20s matches.
Verified all identities/stats 35/35,192,3/3,3/3,50/50,2/2, T1 terms/slope1.88,
T1009 stats, counting bound sqrt(L/2)/sqrt(L/4), M^2=n^(2/3) charged.
Corrections:
1. Section refs: counting obstruction Sec2 not3; schoolbook caveats Sec3 not4.
2. Density paragraph cites unreproducible 32/33/always >98%; actual non-full
   cases 18/19 (T211 M3 E_BC 94.7%), T1 439/441 (99.55%); no32/33 in output.
3. |J|=b~sqrt(L/2) loose: scan picks e.g. b=11 at L512 vs sqrt(L/2)=16; only
   b=Theta(sqrtL)/2b=Theta(sqrtL) supported.
4. Theta(M^2) fast-model work -> Theta~(M^2) polylog.
5. mem/ops are coarse code proxies not exact simultaneous/total counts.
6. Counting says at most2/4 linear factors per triple with multiplicity not
   distinct x (some intervals cross n/2 repeat x; GEN10 M8 too).
No O(n^(1/3)) claim; conclusion unchanged.
