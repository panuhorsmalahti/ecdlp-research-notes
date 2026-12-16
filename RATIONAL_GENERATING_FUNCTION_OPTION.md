# Short signed rational generating functions for the joint scalar graph: exact tiny-fixture study and stopping verdict

Diagnostic code: `rational_generating_function_toy.py` · deterministic output:
`rational_generating_function_output.txt` (seed `20261215`, exact integer
arithmetic, internal runtime `12.927 s`; command
`python rational_generating_function_toy.py`).  Existing workspace files were
read only; this note and the two `rational_generating_function*` artifacts are
the only created files.

**Status / verdict.** This is the Priority 8 (Sec.3 accounting) structural
probe, not an algorithm or ECDLP candidate.  On four small prime-order
fixtures `E7_11, E11_17, E23_31` (`p=7,11,23`, `n=11,17,31`, smallest-p curves
found for those `n`) and `T101` (`p=101,n=107,G=(78,4)`), every graph has
`N=n-1` points and, in fact, **no 3-term arithmetic progression** in `Z^3`:
all inclusion-maximal progressions have size 2, so the exact minimum positive
progression cover is `ceil(N/2)=5,8,15,53`, stronger than the general line
bound `ceil(N/3)=4,6,10,36`.  In bounded exact scans of signed rational
representations `P/D` with `D=∏(1-X^uY^vZ^w)`, the forced numerator term count
`L=|supp(G_GD)|` is always **larger than `N`**: for one factor (`r=1`, exact over
all nonnegative pair-difference directions) `L=18,30,56,208`; for two factors
(bounded dictionary; full pair-difference pairs also for `n≤31`)
`L=32,55,108,412` (full `E23_31` best `106`); for three factors (bounded
dictionary) `L=51,92,176,634`.  A support-norm lower bound for purely
fractional signed sums whose denominator factors lie in the best scanned
multisets `B` (`|B|=1,2,3`) also exceeds `N` (`L≥13–18`, `16–206`, `13–159`
respectively), though it does not exclude mixed representations containing
bare monomial terms or larger denominator dictionaries.  Planted positive
controls do compress as expected (`L=2` for an affine lattice-polynomial graph
and `L=8` for `2×3×5` box/parallelepiped controls versus `N=30`), and exact
coordinate slicing plus binary-search recovery works on all fixtures
(`[Y^xZ^y]R=X^s` for all targets).  Explicit slicing cost grows with numerator
support and denominator dimension; construction uses the full orbit.  **The
stopping rule is triggered in the tested scope** (terms linear in `n`,
full-orbit construction, no signed compression found in bounded denominators).
The general question of signed cancellation among higher-dimensional integer
cones remains open beyond these finite exact scans.  No `O(n^{1/3})`, subpower,
or ordinary prime-field ECDLP claim is made.

## 1. Formalization

### 1.1 Graph and generating function

Let `E/F_p: y^2=x^3+ax+b` be nonsingular, `p` prime, let `G∈E(F_p)` have prime
order `n` and `E(F_p)=<G>`, and write `P_s=[s]G`.  Use canonical integer least
residues `0≤x(P),y(P)≤p-1` for affine points.  The joint integer graph is

\[
V_G=\{(s,x([s]G),y([s]G)): 1\le s<n\},\qquad |V_G|=n-1,
\]

since `s=0` is `O` and is excluded; the problem statement's
`∑_{0≤s<n,[s]G≠O}` therefore runs over `s=1,...,n-1`.  Define

\[
\mathcal G_G(X,Y,Z)=\sum_{v=(s,x,y)\in V_G} X^sY^xZ^y.
\]

A short signed rational representation is

\[
R(X,Y,Z)=\sum_{j=1}^{L} \frac{c_jX^{a_j}Y^{b_j}Z^{d_j}}
{\prod_{i=1}^{r_j}(1-X^{u_{ji}}Y^{v_{ji}}Z^{w_{ji}})},
\qquad c_j\in\mathbb Z\ \text{(or }\mathbb Q\text{)},
\]

with bounded `r_j`, polynomial-bit-length exponent vectors, and `r_j=0`
interpreted as a monomial term.  In the toy every denominator vector
`(u,v,w)` is nonzero and **nonnegative** componentwise, so each reciprocal is
a well-defined formal power series at the origin; numerator exponent vectors
are nonnegative too.  Negative-exponent/Laurent-chamber representations are
not scanned here (a caveat, not a theorem).

For one term, expanding each geometric series gives

\[
[X^sY^xZ^y]\frac{X^{a_j}Y^{b_j}Z^{d_j}}
{\prod_{i=1}^{r_j}(1-X^{u_{ji}}Y^{v_{ji}}Z^{w_{ji}})}
=\#\{k\in\mathbb Z_{\ge0}^{r_j}: U_jk=(s-a_j,x-b_j,y-d_j)\},
\]

the vector-partition count with columns `U_j=(u_{ji})`; more generally the
coefficient is a signed sum of such nonnegative-integer solution counts over
all terms and numerator monomials.  If `Q=[k]G` with `1≤k<n`, then

\[
[Y^{x(Q)}Z^{y(Q)}]\mathcal G_G(X,Y,Z)=X^k,
\]

and more generally for a rational representation equal to `G_G` one may
extract the univariate slice in `X`,

\[
S_{x,y}(X)=[Y^xZ^y]R(X,Y,Z)=\sum_s \Big([X^sY^xZ^y]R\Big)X^s,
\]

or use the scalar-interval prefix count

\[
C_{x,y}(m)=\sum_{s=0}^{m}[X^sY^xZ^y]R
=\#\{s\le m:(s,x,y)\in V_G\}.
\]

Because `(x,y)` determines at most one point of `V_G`, `C_{x,y}(m)` is `0` for
`m<k` and `1` for `m≥k`; binary search for the first `m` with `C_{x,y}(m)≥1`
recovers `k` in `ceil(log2 n)` prefix calls.  (For a non-injective coordinate
encoding this uniqueness must be checked separately; the sign-bit encoding in
Sec.6 remains injective for odd prime order.)

### 1.2 Cost accounting (no hidden oracle)

For `L` numerator monomials (`L=∑L_j` across fractions), maximum denominator
dimension `r=max r_j`, and per-call slicing work `C_slice(r,b)` where
`b=ceil(log2 n)`, the required accounting is

\[
T_{\rm total}=C_{\rm construct}+O\!\bigl(b\,L\,C_{\rm slice}(r,b)\bigr).
\]

`C_slice` must include: scanning all numerator monomials; counting nonnegative
integer solutions `U_jk=t` for each term (subset-sum/vector-partition work,
with its dependence on `r` and bit-size of targets/denominator vectors); and
the precision/memory of any intermediate integers or truncated series.  The
toy implements `C_slice` by explicit bounded enumeration of `k` (Sec.7); it
does **not** assume Barvinok/residue/rational-function coefficient-extraction
oracles.  Looping bounds such as `target_x/u_x` grow with `p,n`; for `r=2`
the implementation loops one free parameter up to `O(p)`, and for `r=3` two
free parameters up to `O(p^2)` in the worst case.  `C_construct` includes
orbit/dictionary generation, choice of denominator factors, numerator
expansion and intermediate storage; in this toy construction uses the full
`n-1`-point orbit as an experimental instrument only.

## 2. Cancellation-free progression cover obstruction

### 2.1 Theorem and proof (including degenerate cases)

**Claim.** Let `p≥5` be prime, `E/F_p` nonsingular, `G∈E(F_p)` prime order `n`
with `E(F_p)=<G>`, and use canonical least-residue coordinates `0≤x,y<p`.
Let `P_j=(s_0+jt, x_0+ju, y_0+jv)`, `j=0,...,m-1`, be an integer arithmetic
progression contained in `V_G`.  Then:

1. if `(u,v)≡(0,0) (mod p)`, then `m≤1`;
2. if `(u,v)\not≡(0,0) (mod p)`, then `m≤3`.

In particular every progression in `V_G` has at most 3 points, and any
cancellation-free cover by integer progressions needs at least
`ceil((n-1)/3)` pieces.

**Proof.** Suppose `m≥2` so points are distinct.  They have distinct `s`
values, so `t≠0`.  If `(u,v)=(0,0)` as integers, all points have equal
`(x,y)` and the graph has only one entry with those coordinates, contradiction;
if `(u,v)≡(0,0) (mod p)` but not both zero, canonical residues satisfy
`(x_j,y_j)=(x_0,y_0)` for every `j`, so the same point repeats, again
contradiction (distinct `s` cannot share the same graph point, and distinct
progression points cannot have the same `s` because `t≠0`); hence (1).

Now assume `(u,v)\not≡(0,0) (mod p)`.  Modulo `p` the points lie on the
affine line `L` through `(x_0,y_0)` with nonzero direction `(u,v)`.  The
elliptic curve intersects `L` in at most three distinct affine points:
substituting a nonvertical parametrization `y=λx+μ` gives the polynomial
`(λx+μ)^2-(x^3+ax+b)`, which has leading coefficient `-1` (degree 3, not
identically zero), and substituting a vertical line `x=c` gives the
quadratic `y^2-(c^3+ac+b)` in `y`, not identically zero.  Tangency or
flexes reduce the number of distinct roots (intersection multiplicity is
counted with total degree ≤3); the point at infinity `O` is not in `V_G`, so
it contributes no graph point.  For `j_1≠j_2`, if `j_1≡j_2 (mod p)` then the
affine coordinates coincide modulo `p` and hence as canonical residues,
which would force the same graph point and the same `s`, contradicting
`t(j_1-j_2)≠0`.  Thus the relevant `j` residues modulo `p` are distinct and
must inject into the at most three affine intersection points of `L∩E(F_p)`;
hence `m≤3`.  This argument is uniform in `n\gtrless p` (all four fixtures
have `n>p`) because uniqueness of `s` for a graph point handles wrapped
`j`-indices.  □

Degenerate cases explicitly checked in the proof: `t=0` (length 1),
`(u,v)=(0,0)` (length 1), non-integer-zero `(u,v)≡(0,0) mod p` (coordinates
constant mod `p`, length 1), vertical coordinate line (`x` constant, at most
2 roots, still ≤3), horizontal/tangent lines (distinct roots ≤3), and the
excluded point `O`.  Small primes `p=2,3` are outside the fixtures; for
`p≥5` the substitution polynomial is never identically zero.  The claim is
about progressions contained in `V_G`; it does **not** apply to arbitrary
permutation graphs or to the sign-bit encoding `(s,x,ε)` which is not a plane
curve graph (those are tested empirically in Sec.5–6).

### 2.2 Exact positive covers in the toys

The output enumerates all inclusion-maximal progressions as point sets.  For
the four elliptic fixtures the length distribution is `{2: C(N,2)}` only:
there are **zero** 3-term progressions and therefore no `4`-term progression
either (a `4`-AP would contain a `3`-AP).  When all maximal progressions have
size `≤3`, an optimal cover can be taken with disjoint triples plus pairs:
overlapping triples cover at most 5 points with 2 sets, no better than one
triple plus one pair, so

\[
\min\text{-cover}= \min_{m\le M}\Big(m+\Big\lceil\frac{N-3m}{2}\Big\rceil\Big)
=\Big\lceil\frac{N-M}{2}\Big\rceil,
\]

where `M` is the maximum number of pairwise disjoint 3-APs (computed exactly
by branch-and-bound; `M=0` on all fixtures).  A small exact-DP self-test on
three synthetic sets with maximal progressions of size ≤3 matches the formula
3/3.  Output:

| fixture | `N` | max AP len | #3AP | exact `min-cover` | `ceil(N/3)` |
|---|---:|---:|---:|---:|---:|
| `E7_11` | 10 | 2 | 0 | 5 | 4 |
| `E11_17` | 16 | 2 | 0 | 8 | 6 |
| `E23_31` | 30 | 2 | 0 | 15 | 10 |
| `T101` | 106 | 2 | 0 | 53 | 36 |

**Cancellation-free rational forms.** With all coefficients nonnegative and no
subtraction, any factor `r≥1` contributes an infinite nonnegative support
(`(1-X^uY^vZ^w)^{-1}` has infinitely many monomials for nonzero nonnegative
`(u,v,w)`); it cannot be cancelled and cannot equal the finite support of
`G_G`.  Hence a cancellation-free rational representation is a polynomial
with at least `N` monomials.  If one permits a finite progression to be
encoded by a numerator difference `(m_a-m_{a+mu})/(1-m_u)`, that numerator
already has a negative term, but the positive cover lower bound above still
says at least `ceil(N/3)` pieces (and `ceil(N/2)` here because `M=0`).  The
genuinely open subquestion is **signed cancellation among higher-dimensional
integer cones**: signed sums of infinite cones can cancel their tails and are
not covered by the line-intersection proof.  The bounded scans in Sec.3 probe
this only in small denominator/exponent boxes and do not resolve it.

## 3. Bounded signed representations: single common denominator scan

For a chosen denominator product `D_B=∏_{u∈B}(1-m_u)` (`m_u=X^{u_0}Y^{u_1}Z^{u_2}`,
`k=|B|`), equality `R=G_G` with common denominator `D_B` forces numerator
`P=G_GD_B`; then `L=|supp(P)|` is the number of numerator monomials in the
single-common-denominator signed representation `G_G=P/D_B`.  This is exact
integer polynomial arithmetic.  Expanding `G_G` by all `2^k` denominator
shifts gives `E=N·2^k` pre-combination monomials; we record net reduction
`E-L`, maximum/sum absolute coefficients, coefficient distribution, and the
sequential supports `N→...→L` (intermediate numerator expansion).

### 3.1 Dictionaries and exact results

- `r=1`: `D1` is the set of all nonzero nonnegative pairwise differences of
  graph points (`16,45,151,1670` vectors).  Any nonnegative `u` not in `D1` has
  no two graph points on a common increasing `u`-line, so `(1-m_u)G_G` has
  support exactly `2N`; scanning `D1` therefore gives the **exact minimum over
  all single nonnegative denominator vectors**.  Results: best `L=18,30,56,208`
  at `u=(1,2,0),(1,3,0),(2,1,4),(20,14,5)`, ratios `1.800N,1.875N,1.867N,1.962N`,
  all strictly larger than `N`.  (Non-difference factors give `2N`.)
- `r=2` bounded `D2`: `{0,1,2}^3\{0}` (26 vectors) plus the 24 shortest pair
  differences outside that box plus the `r=1` winner: sizes `39,50,50,51`,
  combinations `741,1225,1225,1275`.  Best `L=32,55,108,412` at
  `((1,2,0),(1,1,3))`, `((2,1,2),(1,5,1))`, `((4,1,0),(2,1,4))`,
  `((3,1,3),(20,14,5))`; expansion `E=4N` gives net reductions `8,9,12,12`.
  For `n≤31` an additional full pair-difference pair scan over `D1`
  (`120,990,11325` combinations) gives best `L=32,55,106` (`E23_31` improves
  from `108` to `106` at `((2,1,4),(10,12,7))`); the `T101` full scan
  (`C(1670,2)≈1.39M` pairs) was not run and is outside the bounded scan.
- `r=3` bounded `U3`: the 24 shortest vectors of `D2`, `2024` combinations.
  Best `L=51,92,176,634` at `((0,1,0),(2,0,1),(2,1,1))`,
  `((0,1,0),(1,2,0),(1,3,0))`, `((0,1,0),(1,0,2),(1,1,2))`,
  `((0,1,1),(2,0,1),(2,1,2))`; `E=8N`, net reductions `29,36,64,214`; worst
  `L` equals `8N` (`80,128,240,848`).  Maximum numerator coefficient can grow
  slightly (`maxabs=3,1,2,2`); sum of absolute coefficients is `56,92,180,636`.
- Sequential intermediate expansion for the best bounded `r=2` product:
  `E7_11: 10→18→32`; `E11_17: 16→30→55`; `E23_31: 30→58→108`;
  `T101: 106→210→412`.  Numerator coefficient distributions are mostly `±1`;
  `E11_17` has one `+2` (after combining) and `E7_11` best `r=3` has three
  coefficients of magnitude 2 or 3; `T101` best `r=3` has `sumabs=636` for
  support `634`.  Denominator `D_B` itself has `2^k` monomials if expanded;
  exponent bit-lengths are tiny (`≤7` bits for `T101`); numerator memory is
  `L` terms, denominator memory `k` vectors (or `2^k` if expanded).

Summary table (all exact; bounded rows marked):

| fixture | `N` | `r=1` exact min `L` | `r=2` bounded best | `r=2` full pair-diff best | `r=3` bounded best | `maxabs` best `r=2 / r=3` |
|---|---:|---:|---:|---:|---:|---:|
| `E7_11` | 10 | 18 (`1.800N`) | 32 | 32 | 51 | 1 / 3 |
| `E11_17` | 16 | 30 (`1.875N`) | 55 | 55 | 92 | 2 / 1 |
| `E23_31` | 30 | 56 (`1.867N`) | 108 | 106 | 176 | 1 / 2 |
| `T101` | 106 | 208 (`1.962N`) | 412 | not run | 634 | 1 / 2 |

In every tested cell, increasing denominator dimension `r=1,2,3` does **not**
reduce numerator term count below `N`; it increases above `N` and intermediate
support approaches `2^r N` before collisions/cancellations (which are only
modest in these affine-coordinate graphs).  Number of terms scales linearly
with `n` (ratios `~1.8N` or larger), triggering the stopping rule.

### 3.2 Universal all-fractional support-norm bound on scanned `B`

This is a small rigorous bound, not just an observation.  Fix a multiset `B`
of `k` denominator factors.  Suppose a signed representation has **no bare
monomial terms** (every term has at least one denominator factor) and every
denominator factor used lies in `B` (with multiplicity at most that in `B`):
`R=∑_{j=1}^{L} c_j m_{a_j}/∏_{u∈S_j}(1-m_u)`, `∅≠S_j⊆B`.  Clearing
`D_B=∏_{u∈B}(1-m_u)` gives

\[
G_GD_B=\sum_{j=1}^{L} c_j m_{a_j}\prod_{u\in B\setminus S_j}(1-m_u).
\]

Each cleared summand has at most `2^{k-|S_j|}≤2^{k-1}` monomials (support
size at most `2^{k-1}`), so by subadditivity of support

\[
L\ge \Big\lceil \frac{|\operatorname{supp}(G_GD_B)|}{2^{k-1}}\Big\rceil.
\]

Using the best scanned `B` supports (`18,30,56,208` for `k=1`;
`32,55,108,412` for `k=2` bounded—full `E23_31` `106` gives the stronger
lower bound `53`; `51,92,176,634` for `k=3` bounded) yields lower bounds:

| fixture | `N` | `k=1` | `k=2` | `k=3` |
|---|---:|---:|---:|---:|
| `E7_11` | 10 | 18 | 16 | 13 |
| `E11_17` | 16 | 30 | 28 | 23 |
| `E23_31` | 30 | 56 | 54 (53 full) | 44 |
| `T101` | 106 | 208 | 206 | 159 |

All exceed `N`.  Thus **any purely fractional signed representation whose
denominator factors come from the best scanned small multisets `B` uses more
than `N` numerator terms**.  Caveats: this does not cover representations
that mix in bare monomial terms `c m_a` (then cleared summands can have up to
`2^k` terms and the bound becomes `L+t_0`-style; e.g. for `E7_11,k=2`,
`L+t_0≥16`, so `L≤9` would need at least 7 bare terms), nor denominator
factors outside `B`, repeated factors beyond `B`, or sums with several
incompatible denominator groups.  Those are precisely the remaining bounded
open possibilities.

## 4. Positive controls

All controls use `N=30` points and exact integer arithmetic.

| control | construction | AP data | known/planted rational representation | scan result | truncated-series check |
|---|---|---|---|---|---|
| `affine` | `{(s,1+2(s-1),3(s-1)): 1≤s≤30}` graph of affine lattice polynomial | one maximal AP of length 30; min positive cover = 1 | `m_a(1-m_u^{30})/(1-m_u)`, `u=(1,2,3)`: `L=2,r=1` | `r=1` best `L=2`; `r=2` bounded best `L=4`; `r=3` bounded best `L=122` | `T=182`, matches, supports `2→30` |
| `box` | `{(s,x,y):1≤s≤2,0≤x≤2,0≤y≤4}` lattice points in `2×3×5` box | maximal AP lengths `{2:297,3:26,5:6}` | `(1-X^2)(1-Y^3)(1-Z^5)/((1-X)(1-Y)(1-Z))`: `L=8,r=3` | `r=1` best `L=12`; `r=2` best `L=8`; `r=3` best `L=8` at unit vectors | `T=11`, matches, supports `8→8→12→30` |
| `para` | `{(1,0,0)+i(1,1,0)+j(1,0,1)+k(1,1,1)}` for `i<2,j<3,k<5` affine lattice image of box | maximal AP lengths `{2:297,3:26,5:6}` | product formula in directions `u1,u2,u3`: `L=8,r=3` | `r=1` best `L=12`; `r=2` best `L=8`; `r=3` best `L=8` at `u1,u2,u3` | `T=26`, matches, supports `8→8→12→30` |

The scanner finds `L=2≪30` and `L=8≪30` on the planted controls, including
massive cancellation of expanded cones (`P/D` series truncated at total degree
`T` reproduces the exact graph and zero elsewhere in the tested degree box);
the positive-control scan is therefore not blind to genuine compact signed
representations.  Note the affine control has a 30-term AP, confirming the
elliptic `≤3` line obstruction is special to the curve graph; box/parallelepiped
controls also have long APs, so no exact positive-cover minimum is claimed for
them (a simple cover uses 6 lines along the longest axis), and the obstruction
theorem is not asserted outside elliptic graphs.

## 5. Random permutation controls

For each fixture the coordinate pairs `(x,y)` are randomly shuffled across
`s=1,...,N` with seed `20261215`, preserving the valid coordinate-label set
exactly.  Results:

| fixture | `N` | max AP len / #3AP | exact min positive cover | `r=1` min | `r=2` bounded best | `r=3` bounded best |
|---|---:|---|---:|---:|---:|---:|
| `perm(E7_11)` | 10 | 2 / 0 | 5 | 14 | 24 | 54 |
| `perm(E11_17)` | 16 | 2 / 0 | 8 | 30 | 55 | 94 |
| `perm(E23_31)` | 30 | 2 / 0 | 15 | 56 | 108 | 178 |
| `perm(T101)` | 106 | 2 / 0 | 53 | 210 | 415 | 634 |

The permuted graphs are statistically indistinguishable from the elliptic
graphs in these statistics (no 3-APs, `min-cover=N/2`, rational numerator
support above `N` and growing with `r`).  This supports the view that the
observed `N`-scale behavior is generic for coordinate-label sets of this
sparsity, rather than a special elliptic additive identity; it is not a proof
of impossibility.

## 6. Encoding and generator changes

For every fixture we compared the original graph with relabelled scalar axes
`cG` (`c=2,3,5`; `n` prime so these are generators) and with sign-bit encoding
`(s,x,ε)`, `ε=0` if `1≤y≤(p-1)/2` else `1` (injective for odd prime order).
Output columns: `N, maxAPlen, #3AP, mincover, r1_min, r2_bounded_best`.
Every variant of every fixture again had `maxAPlen=2`, `#3AP=0`,
`mincover=N/2`, and:

| fixture | variant | `r=1` min | `r=2` bounded best |
|---|---|---:|---:|
| `E7_11` | `G,2G,3G,5G` / `signbit` | 18 all | 32,31,32,32 / 31 |
| `E11_17` | `G,2G,3G,5G` / `signbit` | 30 all | 55,55,55,55 / 51 |
| `E23_31` | `G,2G,3G,5G` / `signbit` | 56 all | 108,107,108,108 / 101 |
| `T101` | `G,2G,3G,5G` / `signbit` | 208 all | 412 all / 400 |

Generator replacement merely relabels the scalar axis (`s→c^{-1}s mod n`),
leaving the coordinate set and the `r=1` minimum unchanged and changing the
bounded `r≥2` scan only marginally (`E7_11 2G`/signbit 31 vs 32, `E23_31 2G`
107 vs 108, `signbit` 101 vs 108).  The sign-bit encoding removes the
line-plane embedding used in Sec.2, yet the observed AP/rational statistics
remain `N`-scale (`r1/N=1.75–1.925`, `r2/N=3.1–3.9`); no encoding change gives
compression.  This is empirical over four tiny fixtures, not a lower bound for
sign-bit graphs.

## 7. Exact coordinate slicing and binary-search recovery

For `R=P/D_B`, the code computes `[Y^{tx}Z^{ty}]R` for all `s≤smax` by
explicitly scanning every numerator monomial and enumerating all nonnegative
`k` satisfying the `x,y` equations by recursive bounded loops (last factor
solved directly; pure scalar directions loop over the finite range).  Prefix
counts `C_{tx,ty}(m)` call the same routine with `smax=m`; binary search uses
`lo=0,hi=n-1`, `mid=(lo+hi)//2`, branch on `C(mid)≥1`.  Every scanned
numerator monomial and recursion node is counted as one operation; no lookup
table or closed-form coefficient oracle is used.  For each fixture we tested
the polynomial `r=0` representation and the best bounded `r=1`/`r=2` reps
(`r=2` skipped for `T101` to stay in budget):

- Full slice verification: `[Y^xZ^y]R=X^{s}` (coefficient `1` at `s`, zero at
  all other `0≤s<n`) passed for **all `N/N` targets** in every tested rep
  (`10/10,16/16,30/30,106/106` for `r=0,r=1`; `10/10,16/16,30/30` for `r=2`).
- Binary search recovered **all `N/N` scalar targets** for every tested rep;
  average calls per target `3.50,4.06,4.97,6.80` (variable `3–7` iterations of
  the `while lo<hi` loop, bounded by `ceil(log2 n)`).

Measured operation totals:

| fixture | rep | `L` | `r` | full-slice ops total (avg/target) | binary-search oracle ops total (avg/call) |
|---|---|---:|---:|---:|---:|
| `E7_11` | r0 | 10 | 0 | 100 (10.00) | 350 (10.00) |
| `E7_11` | r1 | 18 | 1 | 228 (22.80) | 738 (21.09) |
| `E7_11` | r2 | 32 | 2 | 432 (43.20) | 1334 (38.11) |
| `E11_17` | r0 | 16 | 0 | 256 (16.00) | 1040 (16.00) |
| `E11_17` | r1 | 30 | 1 | 582 (36.38) | 2190 (33.69) |
| `E11_17` | r2 | 55 | 2 | 1276 (79.75) | 4587 (70.57) |
| `E23_31` | r0 | 30 | 0 | 900 (30.00) | 4470 (30.00) |
| `E23_31` | r1 | 56 | 1 | 2082 (69.40) | 9662 (64.85) |
| `E23_31` | r2 | 108 | 2 | 6740 (224.67) | 24340 (163.36) |
| `T101` | r0 | 106 | 0 | 11236 (106.00) | 76426 (106.00) |
| `T101` | r1 | 208 | 1 | 26512 (250.11) | 166712 (231.22) |

Slicing with the rational reps is **more** expensive than the trivial
polynomial list in every case (larger `L`, plus `k`-loop overhead growing with
`r` and coordinate range); the `r=2` `T101` slice was not run because its
explicit `k_1,k_2` enumeration would be substantially larger.  Under the cost
model, even if a hypothetical faster coefficient-extraction method replaced
the explicit loops, the toy gives `L>N` and `C_construct` requiring the full
orbit; neither is compatible with the Sec.3 target `2^{b/3+o(b)}`.

## 8. Truncated Laurent series cross-checks and growth measurements

For selected reps we independently expand `P/D_B` as a formal power series in
total degree `≤T` by repeatedly multiplying by `1/(1-m_u)` and compare the
sparse coefficient dictionary to `G_G` exactly (all monomials up to degree `T`,
including zeros).  `T` is chosen as `max total degree of V_G + deg D_B`, which
exceeds the total degree of the cleared numerator difference, so agreement up
to `T` certifies formal-series equality for the tested rational identity.
Results: `E11_17` best `r=1`, `T=33`: matches, intermediate supports
`30→16`; `E23_31` best `r=1`, `T=71`: matches, `56→30`; `E7_11` best `r=2`,
`T=25`: matches, `32→18→10`; controls `affine T=182` (`2→30`), `box T=11`
(`8→8→12→30`), `para T=26` (`8→8→12→30`), all match.  The initial series
support is the numerator `L` (already `>N` on fixtures) and the final support
is `N`; intermediate coefficients stay small (`maxabs` 1–3) on these tiny
fixtures, so **coefficient bit-growth / precision explosion was not the
binding obstruction in the toy**; the obstruction is term count and
construction/slicing cost.  If denominator dimension or factors grew, `2^r`
expansion and the number of nonnegative solutions would be the charged
intermediate costs; the toy stops well before that precision regime.

## 9. Cost model and stopping verdict

- `C_construct` in the toy: full `n-1` point orbit; `O(N^2)` pair-difference
  collection; bounded dictionary enumeration (`r=2`: 741–1275 combos;
  `r=3`: 2024 combos per fixture); sequential numerator expansion for the
  best `r=2` product uses about `N+2N` term updates (e.g. `T101`
  `106→210→412`) and stores `L` numerator coefficients.  Choosing factors from
  pairwise graph differences or from the orbit explicitly uses the full
  orbit and is not an affordable public construction.
- `C_slice` in the toy: explicit enumeration as measured in Sec.7; per-call
  work scales with `L` and with target/denominator ratio; `r=2` typically
  loops `O(p)` per numerator term, `r=3` `O(p^2)` worst case.  For `b` binary
  search calls the measured totals are `738–166,712` operations on these
  fixtures; asymptotically the rational reps are worse than the monomial list
  (`r0` totals `350–76,426`).
- **Stopping rule:** all tested positive fits require `Ω(N)` terms (actual
  minimum positive cover `N/2`, exact); signed single-common-denominator scans
  have `L>N` for all `r=1,2,3` tested dictionaries and all-fractional
  support-norm bounds exceed `N`; denominator dimension increases expansion
  rather than compressing; construction needs the full orbit; intermediate
  coefficient magnitudes stay tiny here, but support/expansion already grows
  as `2^r N`.  Hence the probe stops in this scope.  **Open question:** can
  signed cancellation among genuinely higher-dimensional integer cones
  (factors with larger exponents, more than 3 factors, negative/Laurent
  chambers, or mixed bare+cone multi-group sums) beat `N` terms without
  super-budget intermediate precision or slicing?  This toy does not settle
  that question; it only supplies exact small-fixture evidence and a
  falsifiable bounded-test scaffold.  No `O(n^{1/3})`, subpower, or ECDLP
  claim is made.

## Audit note (`RATIONAL_GENERATING_FUNCTION_AUDIT.md`, negative/stopped bounded verdict stands)

Rerun11.152s internal/14.406s temp matches saved286/286 non-timing; verified
fixtures/orbits,zero3APs,covers5,8,15,53, obstruction proof incl vertical lines/
tangencies/flexes/degeneracies/excluded O; bounded numbers r1 18,30,56,208;
r2 bounded32,55,108,412/full32,55,106; r3 51,92,176,634; support norms18/16/13,
30/28/23,56/54/44,208/206/159; controls/slicing76426 vs166712/T101 r1 slice+bin
106/106. Supplementary full T101 r2 pair-diff best L408 at ((20,14,5),(39,3,52))
still>N. Corrections:
1. Status k=1 support-norm range18-208 not13-18.
2. Sec6 sign-bit r1_min table wrong E11/E23/T101: actual28,54,204 not30,56,208;
   scalar relabeling invariance asserted too broadly.
3. Box control planted GF needs leading X: X(1-X^2)(1-Y^3)(1-Z^5)/((1-X)(1-Y)(1-Z)).
4. Mixed bare-term bound L+t0>=16 should be L+2t0>=16 (needs>=4 not7 bare terms
   at L<=9).
5. Cost C_slice ambiguity, cover-vs-term wording, distinct/repeated factors/U3
   dictionary caveats. No O(n^(1/3))/ECDLP claim.
