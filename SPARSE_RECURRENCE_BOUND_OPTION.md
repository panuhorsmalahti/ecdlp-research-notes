# Sparse / non-consecutive and variable-coefficient recurrence bounds

Sanity check: `sparse_recurrence_bound_check.py` · output:
`sparse_recurrence_bound_output.txt`.

This note extends the divisor/pole lower bound of
`COORDINATE_RECURRENCE_LOWER_BOUND.md` (and its audit) beyond exact
consecutive constant-coefficient recurrences.  **No ECDLP algorithm is
claimed.**  Statements marked *proved* are unconditional under the stated
hypotheses; the remaining rank/non-existence questions are marked *open*.

## 1. Setting and notation

Let `E/F_p` be nonsingular short Weierstrass (`p>3`), and let `G∈E(F_p)`
have order `n` (prime in the fixtures).  Work with indices in `Z/n`.  For
`i∈Z/n` put

```
X_i(P) = x(P + iG),        (X_i)_∞ = 2[-iG].
```

Let `I ⊂ Z/n` be a finite index set, `s = |I|`, `c = (c_i)_{i∈I} ∈ F_p^I`,
`J = supp(c) = {i∈I : c_i≠0}`, and

```
f_{I,c}(P) = Σ_{i∈I} c_i X_i(P).
```

The order of `G` matters only through `mG` being distinct for distinct
`m ∈ Z/n`; primality of `n` is not needed for the divisor bound.

## 2. Sparse divisor bound (proved)

**Theorem 1 (sparse support, any spacing).**  If `J ≠ ∅` and the residues
`i ∈ I` are distinct modulo `n`, then `f_{I,c}` is not the zero function,

```
(f_{I,c})_∞ = Σ_{i∈J} 2[-iG],
```

so `deg (f_{I,c})_∞ = 2|J|`, and its zero divisor also has degree `2|J|`.
Consequently:

```
# zeros of f_{I,c} on E, counted with multiplicity  = 2|J| ≤ 2s,
# distinct zeros on E                               ≤ 2|J| ≤ 2s.
```

If `S ⊂ Z/n` is any set of indices with `|S| = M`, `S ∩ (-I) = ∅`
(evaluation points are not poles of any translate in `I`), and
`f_{I,c}(mG) = 0` for every `m ∈ S`, then

```
M ≤ 2|J| ≤ 2s = 2|I|.
```

**Proof.**  Pick `j∈J`.  At `P=-jG` the `j`-th term has a double pole,
while for `i∈I\{j}` we have `P+iG=(i-j)G ≠ O` because `i-j` is not `0`
mod `n` (the residues are distinct).  Hence the double pole at `-jG` is
uncancelled; `f≠0` and the exact pole divisor is the displayed sum.
Every other term is finite at `-jG`, so distinctness of the residues
modulo `n` is exactly the needed hypothesis.  On genus `1` a principal
divisor has degree `0`, so zero degree equals pole degree. ∎

**Consequences and edge cases.**

- **Spacing is irrelevant.**  The count `0 ≤ #zeros ≤ 2s` does not depend
  on the sizes of the gaps in `I`; only `|J|` and distinctness of the pole
  locations matter.  For `y` the poles are triple, giving `#zeros ≤ 3s`.
- **Index differences `≥ n`.**  The hypothesis is distinct residues,
  not numeric difference `<n`.  If `i≡j (mod n)`, then `X_i=X_j`; combine/reduce
  the corresponding terms first.  For example `I={0,n}`, `c=(1,-1)` gives
  `f≡0` despite `|I|=2`; the effective support has size `0`.  Always
  reduce indices modulo `n` and merge coefficients.
- **Composite order.**  The proof only uses that `G` has order `n`, so it
  holds for any `G` of order `n`, not just prime `n`.
- **Equality `M=2s` (Abel/Jacobi boundary congruence).**  Equality forces
  `J=I`, all `s` coefficients nonzero, all selected zeros simple, and no
  other zeros.  Since the divisor is principal, the sum of the zeros
  equals the sum of the poles in `E`:

  ```
  Σ_{m∈S} mG = Σ_{i∈I} 2(-iG)   ⇒   Σ_{m∈S} m + 2 Σ_{i∈I} i ≡ 0 (mod n).
  ```

  This congruence is necessary for equality and excludes many selections
  `S` of size `2s`; it is attained by the example in §5 below.
- **`y` and general single-pole observables.**  If `φ` has one pole of
  order `r` at `Q_0` (e.g. `x`: `r=2`, `y`: `r=3`), the translates
  `φ(P+iG)` have distinct poles `Q_0-iG` of order `r` for distinct
  residues `i`, so a nonzero combination with support size `s` has
  `r s` poles/zeros and at most `r s` zeros.  For `y`: `M≤3s`.
- **Selected indices may be arbitrary.**  The bound applies to any
  translate set `I` and any selected zero indices `S`; it says nothing
  about whether the chosen `S` can actually be the zeros (that is the
  rank question in §3).

## 3. Recurrence tradeoff: divisor bound versus linear algebra

Fix `I⊂Z/n`, `s=|I|`, and a selected index set `S⊂Z/n` with `|S|=M` and
`S∩(-I)=∅`.  Define the `M×s` evaluation matrix over `F_p`

```
A(I,S)_{m,i} = x((m+i)G),        m∈S, i∈I.
```

A nonzero coefficient vector `c` supported on `I` satisfying the sparse
scalar-index relations `Σ_{i∈I} c_i s_{m+i}=0` for all `m∈S` (where
`s_k=x(kG)`) is exactly a nonzero vector in `ker A(I,S)`.  Theorem 1 says
such a vector yields `M≤2s`.

**Exact trichotomy (proved).**

```
M < s          : ker A ≠ {0} for every valid I (rank A ≤ M < s).
M > 2s         : ker A = {0} for every valid I (Theorem 1); rank A = s.
ceil(M/2) ≤ s ≤ M : both possible; ker A ≠ {0} iff rank A < s.
```

Equivalently, writing support size `s=d+1`:

- **Necessary (divisor bound):** fitting `M` scalar-index zeros requires
  `M ≤ 2(d+1)`, i.e. `d ≥ ceil(M/2) - 1`.
- **Trivially sufficient (dimension/interpolation):** if `M < d+1`
  (i.e. `d ≥ M`), any `M` homogeneous equations in `d+1` unknowns have a
  nonzero solution, regardless of the data.  At the threshold `s=M+1`,
  a monic normalization is generically also solvable (full row rank), but
  pure dimension no longer forces a kernel once the designated leading
  coefficient is fixed; the zero bound is unchanged.
- **Gap:** `ceil(M/2) ≤ s ≤ M` (equivalently
  `ceil(M/2)-1 ≤ d ≤ M-1`) is **not decided by the divisor argument**.
  The divisor bound permits a kernel; generic evaluation matrices have
  full column rank `s`, while special algebraic selections can have
  `rank A < s`.  The boundary `M=2s` is possible but rigid (equality
  conditions plus the congruence above).

**Consecutive prefix (check against §62).**  Suppose the recurrence uses
offsets `I⊂{0,...,d}` with `0,d∈I` and is checked on a prefix of length
`L<n` at `m=1,...,L-d`, so `S={1,...,L-d}` and `M=L-d` equations
(no poles because `1≤m+i≤L<n`).  Then `s≤d+1`, and Theorem 1 gives

```
L - d = M ≤ 2s ≤ 2(d+1)   ⇒   d ≥ ceil((L-2)/3),
```

the same coarse bound as §62 in terms of the maximum lag `d` (sparsity
does not improve the max-lag bound, since the pole count is bounded by
`2(d+1)` anyway).  In terms of actual support it gives the sharper
`L-d ≤ 2s`.  Note the degeneracy: if `d` is allowed to be `L-1`, then
only `M=1` equation is imposed, and a two-term support `{0,L-1}` fits that
single equation trivially; it is not a compact dense recurrence.  The
dimension-guaranteed threshold for a dense-order prefix remains
`M<s≤d+1`, equivalent to `d ≥ ceil(L/2)`; the empirical BM value
`d=ceil(L/2)` sits exactly at this trivial linear-algebra threshold, not
at the divisor bound.  Proving full column rank for all `d<L/2` (the
sharper `d≈L/2` law) is still open.

**What is proved vs open here.**  Proved: the necessary bound
`M≤2s` (and `d≥ceil(M/2)-1`), the universal kernel for `M<s`, and full
column rank for `M>2s`.  Open: whether a nonzero sparse recurrence exists
in the gap `ceil(M/2)≤s≤M` for a given curve/index set; the divisor bound
neither constructs nor excludes it.  For the coordinate sequence on the
fixtures no low-support sparse kernel outside the trivial dimension
threshold is observed (§5), but that is finite numerical evidence, not a
proof.

## 4. Variable coefficients and polynomial coefficients in the index

The single-function proof counts zeros of one rational function `f`.
Allowing coefficients to depend on the scalar index `m` changes the
function at every constraint, so that proof does not apply.

### 4a. Unrestricted row-dependent coefficients (loophole for the proof)

Let `c_i(m)∈F_p` be arbitrary functions of `m` (one coefficient vector per
row).  Then the constraints are independent one-row equations, not zeros
of one fixed rational function.

- **Unnormalized two-term support `{0,1}`:** choose
  `c_0(m)=s_{m+1}`, `c_1(m)=-s_m`.  Then
  `c_0(m)s_m+c_1(m)s_{m+1}=0` for every `m` (if both coefficients vanish
  the row is the trivial zero row).
- **Monic two-term support `{0,1}`:** set `c_0(m)=1` and
  `c_1(m)=-s_m/s_{m+1}` whenever `s_{m+1}=x((m+1)G)≠0`.  Since
  `x(P)=0` at at most two points, this fails at at most two indices in a
  prefix; on T101, `L=53`, it fails at 1 of 53 rows.
- **Monic fixed support `{0,1,2,3}`:** among the three distinct values
  `x((m+1)G), x((m+2)G), x((m+3)G)` at most two vanish, so one is nonzero;
  set `c_0(m)=1`, set its coefficient to `-s_m/value`, and zero the other
  two.  This satisfies **every** row where the terms are finite (T101,
  `L=53`: 53/53 rows).  For `y`, `y=0` at at most three points, so four
  future offsets (support size 5) suffice.

Thus there is **no lower bound of the form `M≤C·s`** for unrestricted
variable-coefficient recurrences: support size 2 (monic, except at zero
rows) or 4 (monic, all rows) fits arbitrarily long prefixes.  This is a
tautological/loophole model: the coefficients encode the very coordinate
values they relate, so evaluating them is not cheaper than computing the
sequence, and no algorithmic consequence follows.  To recover a bound one
needs a complexity restriction on the coefficient functions.

### 4b. Coefficients from bounded-pole rational functions of `P`

If `c_i(m)` are values of fixed rational functions `h_i∈F_p(E)` at
`P=mG`, then `f(P)=Σ_i h_i(P)X_i(P)` is again a single rational function.
For `J=supp` (with nonzero `h_i` terms) and `B_i=deg(h_i)_∞`,

```
deg (h_i X_i)_∞ ≤ B_i + 2,
deg f_∞ ≤ Σ_{i∈J}(B_i+2).
```

If `f≠0` and the evaluation points avoid its poles, then `M ≤ Σ(B_i+2)`.
Constant `h_i` (`B_i=0`) recovers `2s`.  If the `B_i` are uniformly bounded
independent of `M`, this still gives `M ≤ s(B+2)` (a linear bound in `s`,
weaker than `2s`).  If the `B_i` can grow with `M`, the bound degrades:
on genus `1`, `l(D)=deg D` for an effective divisor `D` of positive
degree, so a rational function of pole degree `B` has only `B` degrees of
freedom; interpolating `M` arbitrary values on `M` points generically
requires `B≥M`.  Then `M≤Σ(B_i+2)` is vacuous when `B_i≈M`.  So the
divisor method survives only for coefficients that are fixed low-pole-
degree rational functions of `P`.

### 4c. Polynomial coefficients in the scalar index `m` over `F_p`

Model: `Σ_{i∈I} c_i(m) x((m+i)G)=0` for `m∈S`, with
`c_i∈F_p[m]`, `deg c_i ≤ r`, not all zero.  Here `m` is an integer
scalar index reduced modulo `p` in the polynomial; take `r<p` and assume
`M<p` for clean distinctness (otherwise reduce polynomials modulo
`m^p-m`, replacing `r+1` by `min(r+1,p)`).  In the toy `L=53<p=101`
this is automatic.

- **Linear algebra only.**  There are `s(r+1)` coefficient unknowns
  (homogeneous model) and `M` equations.  For any data with finite
  evaluations:

  ```
  M < s(r+1)  ⇒ nonzero polynomial-coefficient recurrence exists
                 for every valid I (dimension count).
  ```

  For a monic normalization (`c_{i0}=1`, `(s-1)(r+1)` unknowns), a
  generic full-row-rank system is solvable whenever
  `M ≤ (s-1)(r+1)`; overdetermined square systems can be inconsistent,
  but there is no divisor obstruction either way.
- **No single-function divisor bound.**  `m` is the scalar index
  (discrete-log coordinate) on the cyclic subgroup, not an algebraic
  function of `P` of bounded pole degree.  A polynomial in `m` of degree
  `r` does not lift to a rational function `h(P)` of pole degree controlled
  by `r`: such a lift would satisfy `h(mG)=c(m)` on many multiples of `G`
  and on genus `1` interpolating `M` arbitrary values needs pole degree
  at least `M` generically.  Consequently `f_m(P)` varies with `m`;
  there is no fixed low-pole-degree rational function to which Theorem 1
  applies.
- **Loophole/consequence.**  With `s=2` (order-1 support) and degree
  `r≈M/2`, dimension count gives `2(r+1)>M`, so a nonzero
  polynomial-coefficient recurrence of order 1 and degree `≈M/2` fits any
  `M` terms trivially.  This is a genuine escape from the constant-
  coefficient divisor bound, not a contradiction: the coefficients are
  index-dependent with description size growing with `M`.  For fixed
  `s,r` and `M≥s(r+1)`, whether the coordinate sequence admits a nonzero
  polynomial-coefficient recurrence is **open**; generic rank predicts
  none, and we have neither a proof of nonexistence nor a construction.
- **Tiny check (T101, `L=53`, `s=2`, `M=52` equations `m=2..53`).**
  For `c_0(m)s_m+c_1(m)s_{m-1}=0`, `deg c_j≤r`, the rank is
  `min(52, 2(r+1))` on this prefix: full rank for `r≤25`
  (`r=25`: 52 unknowns, rank 52) and first kernel at `r=26`
  (54 unknowns, rank 52).  This confirms the linear-algebra threshold and
  shows no accidental lower-degree relation on this finite prefix; it is
  not a proof for general `M`.

## 5. Pole overlap / cancellation for general rational observables

Let `φ∈F_p(E)` be a nonzero rational function, `D=(φ)_∞` its pole divisor,
`R=deg D` its **total pole degree**.  For `f=Σ_{i∈J} c_i φ(P+iG)` with
`c_i≠0`, the translated pole divisor is `D-iG`, and pointwise divisor
inequality gives

```
(f)_∞ ≤ Σ_{i∈J} (D-iG)      ⇒      deg (f)_∞ ≤ R|J| ≤ R s.
```

Hence **if `f≠0`**, it has at most `R|J|` zeros regardless of whether the
translated pole supports overlap; if `f` has no poles it is constant and
has zero zeros.  Only two issues require care:

1. **`f≡0` despite nonzero coefficients.**  If the translates
   `{φ(P+iG): i∈I}` are linearly dependent, a nonzero coefficient vector
   can make `f` identically zero.  Then the divisor argument says nothing
   about zeros of a nonzero function, and a recurrence can hold on all
   indices with tiny support.
2. **Evaluation at poles.**  If some `m∈S` is a pole of one of the
   translates in `J`, the scalar relation is not a finite zero; require
   `S` to avoid the relevant pole positions.

**Pairwise-disjoint translate support (sufficient non-cancellation).**
If the supports of `D-iG` for `i∈I` are pairwise disjoint, then at every
pole of `f` at most one term has a pole; no cancellation or `f≡0` is
possible for nonzero `c`, and

```
(f)_∞ = Σ_{i∈J}(D-iG),      deg = R|J|,      #zeros ≤ R|J| ≤ Rs.
```

In terms of the pole points: for all poles `P,Q∈supp(D)` (including
`P=Q`) and all distinct `i,j∈I`, require

```
P - Q ≠ (i-j)G      in E.
```

For `φ=x` (`D=2[O]`), `P=Q=O` gives the condition `(i-j)G≠O`, i.e.
distinct residues modulo `n` — automatic after reduction.  For a
single-pole observable (`D=r[Q_0]`) the same holds if the shifts
`Q_0-iG` are distinct.  For multi-pole `φ`, differences of poles can lie
in `(I-I)G`, so sparse gaps can hit overlap conditions; this is where
sparse index sets can matter, but even when supports overlap the nonzero
bound `deg(f)_∞≤R|J|` remains valid.  Only linear dependence (`f≡0`)
evades it.

**Concrete cancellation example.**  Let `Q∈E(F_p)\setminus{O}` and
`φ(P)=x(nP-Q)`.  Since `nG=O`, `φ(P+G)=φ(P)` identically, so with
`I={0,1}`, `c=(1,-1)` we have `f≡0`; its values at `mG` are the finite
constant `x(Q)`, and the two-term relation `φ(mG)-φ((m+1)G)=0` holds for
every `m`.  Yet `R=deg(φ)_∞=2n^2` (poles at `[n]^{-1}(Q)`, each double)
and all pole supports `D-iG` coincide.  This is the audit's overlapping-
translate example: the failure is `f≡0`, not a nonzero function with
`>Rs` zeros.  Thus sparse/non-consecutive indices cannot avoid the zero
bound for `x`/`y` (distinct residues), and for general `φ` can avoid it
only through linear dependence of translates (`f≡0`, e.g. a translational
symmetry whose period lies in `I-I`) or by evaluating at poles.

## 6. Numerical sanity check (T101, T211; ~1s)

`sparse_recurrence_bound_check.py` reproduces
`sparse_recurrence_bound_output.txt`:

- Random nonzero-coefficient sparse supports `I` of sizes `s=2,3,4` with
  gaps (`[0,1]`, `[0,2]`, `[0,2,5]`, `[0,3,7,11]`, ...) on T101 and T211:
  maximum F_p-rational zeros over 40 trials never exceeds `2s`; some
  supports attain `2s` (e.g. `[0,1]` on both curves).
- Sharp boundary on T101: `f(P)=x(P)+4x(P+G)` has exactly four F_p zeros
  `mG` at `m=[6,9,17,73]`; `2s=4` is attained and the boundary congruence
  is satisfied (`6+9+17+73+2·(0+1)=107≡0 mod 107`).
- Rank checks on T101:
  `I=[0,1]`, `S=[1..5]` (`M=5>2s=4`): rank 2 = full column rank;
  `I=[0,1,2,3]`, `S=[10,20,30]` (`M=3<s=4`): rank 3 < 4 (kernel exists);
  `I=[0,1]`, `S=[6,9,17,73]` (`M=4=2s`): rank 1 < 2 (kernel `(1,4)`);
  `I=[0,1]`, `S=[10,11,12,13]` (`M=4=2s`): rank 2 (no kernel for this
  selection).  This illustrates both sides of the intermediate gap.
- Variable coefficients on T101, `L=53`: monic support `{0,1}` fails at
  1/53 rows; monic support `{0,1,2,3}` with row-dependent coefficients
  satisfies 53/53 rows.
- Order-1 polynomial coefficients in `m` on T101 (`M=52` equations):
  first kernel at degree `r=26` (`2(r+1)=54>52`); full rank for `r≤25`.

## 7. Verdict and open items

**Proved.**  For translates of `x` (and `y`) with distinct residues
modulo `n`, a nonzero combination with support size `s` has exactly `2s`
(`3s` for `y`) poles/zeros counted with multiplicity, independent of index
spacing; vanishing on any `M` distinct non-pole scalar-index points forces
`M≤2s`.  Hence any nonzero sparse recurrence fitting `M` scalar-index
zeros must have support size `s≥ceil(M/2)` (support parameter
`d=s-1≥ceil(M/2)-1`).  Conversely, dimension counting gives a nonzero
solution trivially whenever `M<s`; the region `ceil(M/2)≤s≤M` is the
unresolved rank gap, with equality `M=2s` rigid and constrained by the
Abel congruence.  For a prefix with maximum lag `d`, only `M=L-d`
equations are imposed, recovering `d≥ceil((L-2)/3)` in terms of `d`
(without sharpening the old max-lag bound), while the trivial dimension
threshold is `d≥ceil(L/2)`.  For general rational `φ` with total pole
degree `R`, a nonzero combination has `≤R·s` zeros even with overlapping
supports; pairwise disjoint translate supports guarantee nonvanishing,
and failure occurs only via `f≡0` (linear dependence, e.g. `φ(P)=x(nP-Q)`
and `φ(P+G)=φ(P)`) or evaluation at poles.  Unrestricted row-dependent
coefficients admit trivial order/support ≤4 recurrences and destroy the
single-function proof; bounded-pole rational coefficient functions
restore a degree bound depending on their pole degree.

**Open / not claimed.**  (i) Full-column-rank/minimal-sparse-support
existence in the gap `ceil(M/2)≤s≤M` for a given curve and index set
(the sharp `d≈L/2` BM law is the consecutive special case; only the
coarse divisor bounds are proved).  (ii) Non-existence of polynomial-
coefficient-in-`m` recurrences once `M≥s(r+1)` (no divisor obstruction;
generic rank predicts none but this is unproved).  (iii) Lower bounds for
index-dependent coefficients restricted to compact function families not
coming from bounded-pole rational functions of `P`.  None of this yields
a DLP algorithm; polynomial/row-dependent coefficients either encode the
coordinate values tautologically or have description growing with `M`.

## Audit note (`SPARSE_RECURRENCE_BOUND_AUDIT.md`)

Core theorems/sanity numbers verify; script rerun output identical after newline
normalization; script main ~0.52s in-process/~1.5s subprocess not 0.1s. Verified:
sparse pole/zero bound, M<=2s, d>=ceil(M/2)-1, rank branches M<s/M>2s, prefix
d>=ceil((L-2)/3), dense threshold ceil(L/2), general nonzero M<=R|J|<=Rs,
row-dependent/polynomial sections, sharp zeros [6,9,17,73], congruence
107=0 mod107, ranks, 53/53 rows, first polynomial kernel r=26.
Corrections:
- §5 cross-references at lines87 and164 should be §6.
- "exact trichotomy (proved)" and "both possible" overstate middle gap (explicit
  F5 counterexample).
- Boundary congruence necessary not sufficient (explicit T101 counterexample).
- Pairwise-disjoint nonvanishing needs R>0 to exclude constants.
- x(nP-Q) double-pole description needs p not divide n.
- Row-dependent "support size4" is allowed offset window with at most two
  nonzero coefficients per row.
- Polynomial-section "overdetermined square" wording and M<p distinctness
  caveat.
No O(n^(1/3))/ECDLP claim.
