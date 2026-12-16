# Divisor lower bound for scalar-indexed coordinate recurrences

Code/sanity check: `coordinate_recurrence_bound_check.py` · output:
`coordinate_recurrence_bound_output.txt`

This supplies a general divisor/pole proof behind the six finite
Berlekamp–Massey observations (§60) for the **exact consecutive linear
recurrence** model.  It does not replace BM or prove the sharp `d≈L/2`;
it is a rigorous coarse lower bound, not an experimental claim.

## Setting

Let `E/F_p` be nonsingular short Weierstrass (`p>3`) and let
`G∈E(F_p)` have prime order `n`.  For `i∈Z/n`, define the translate

```
X_i(P) = x(P + iG)          (rational function on E).
```

The x-coordinate has pole divisor `(x)_∞ = 2[O]`.  Hence

```
(X_i)_∞ = 2[-iG].
```

For `0≤i≤d<n`, the points `-iG` are distinct, because `G` has order `n`.

## Lemma 1 (translated poles and linear independence)

For any `d<n` and coefficients `c_0,...,c_d∈F_p`, not all zero, the
rational function

```
f(P) = Σ_{i=0}^d c_i x(P+iG)
```

is not the zero function.  Moreover its pole divisor is exactly

```
(f)_∞ = Σ_{i: c_i≠0} 2[-iG],
```

so `deg (f)_∞ ≤ 2(d+1)`.

**Proof.**  Pick `j` with `c_j≠0`.  At `P=-jG`, the term `i=j` has a double
pole; for `i≠j`, `P+iG=(i-j)G≠O` since `0<|i-j|≤d<n`, so every other term
is finite there.  Thus the pole cannot cancel at `-jG`; in particular
`f≠0`.  Summing these uncancelled double poles over nonzero coefficients
gives the exact pole divisor. ∎

Since `E` has genus 1, a nonzero rational function has zero divisor of the
same degree as its pole divisor.  Consequently:

> **Zero bound.** A nonzero `f=Σ_{i=0}^d c_i x(P+iG)` (`d<n`) has at most
> `2(d+1)` zeros on `E`, counted with multiplicity.

## Theorem 2 (finite consecutive x-recurrence lower bound)

Let `s_m = x(mG)` (defined for `m` not divisible by `n`).  Suppose a linear
recurrence of order `d` with `0≤d<n` and `d<L`,

```
s_m + c_1 s_{m-1} + ... + c_d s_{m-d} = 0,
```

holds for `L-d` consecutive indices `m=d+1,d+2,...,L` with all indices
non-poles and `L<n` (so `m-i∉{0,n}` throughout).  If `L-d>2(d+1)`, no
recurrence of this form with leading coefficient `1` exists (equivalently a
**nonzero** order-`d` recurrence cannot hold on more than `2(d+1)`
consecutive positions).  Therefore any such recurrence fitting `L`
consecutive terms must satisfy

```
L - d ≤ 2(d+1)    ⇒    d ≥ ceil((L-2)/3).
```

**Proof.**  Define `f(P)=x(P)+Σ_{i=1}^d c_i x(P-iG)`.  This is of the
Lemma-1 form (translate signs re-indexed) and is nonzero because its
`i=0` coefficient is `1`.  At `P=mG` for `m=d+1,...,L`, `f(mG)` is exactly
the left side of the recurrence, hence zero.  These are `L-d` distinct
zeros away from poles.  By the zero bound, `L-d≤2(d+1)`.  If `L-d>2(d+1)`,
contradiction, so no such recurrence exists. ∎

### y-coordinate analogue

`y` has pole divisor `3[O]`, so `Y_i(P)=y(P+iG)` has triple poles at
`-iG`.  The same proof gives:

- a nonzero `Σ_{i=0}^d c_i y(P+iG)` (`d<n`) has at most `3(d+1)` zeros;
- a nonzero order-`d` recurrence in `s_m=y(mG)` fitting `L` consecutive
  terms requires

```
L - d ≤ 3(d+1)    ⇒    d ≥ ceil((L-3)/4).
```

### Optional Abel-sum sharpening

The independent audit points out that using Abel's theorem (sum of zero
positions ≡ sum of pole positions on `E`) sharpens the degree count for
prime `n>L`: for `x` one gets `L-d≤2d+1`, so for `n>3`

```
d ≥ ceil((L-1)/3),
```

with sole small exception `n=3,d=0,L=2`; for `y`, `L-d≤3d+2` gives
`d≥ceil((L-2)/4)`.  For the measured odd lengths `L=53,113,506` this improves
the x-bounds from `17,37,168` to `18,38,169`.  The simpler divisor-degree
proof above is already sufficient for the linear `Ω(L)` conclusion.

## General bounded-pole rational observables

Let `φ∈F_p(E)` have **total pole degree** `R=deg(φ)_∞` (not merely a local
pole order).  Assume that for the translates `φ(P-iG)`, `i=0,...,d`, no
poles cancel between distinct translates (for example, the translated pole
supports are disjoint for `d<n`; a single pole at `O` is the basic case) and
that `φ(kG)` is finite for all indices `k=1..L`.  Then each translate has
pole degree `R`, a nonzero `Σ_{i=0}^d c_i φ(P-iG)` has pole/zero degree at
most `R(d+1)`, and the same argument gives for an order-`d` recurrence fitting
`L` terms:

```
d ≥ ceil((L-R)/(R+1)).
```

For `φ=x`, `R=2` gives `(L-2)/3`; for `φ=y`, `R=3` gives `(L-3)/4`.
If translated pole supports overlap and cancel, the stated bound can fail
dramatically: e.g. a translate of `φ(P)=x(nP-Q)` could produce an exact
order-1 recurrence.  Thus total pole degree and non-cancellation of the
actual translated pole supports are essential hypotheses.

## Relation to the BM measurements (§60)

The six measured prefixes of length `L=53,113,506,1000,1000,1000` had BM
minimal complexities `d=27,57,253,500,500,500`, i.e. `d=ceil(L/2)`.  This
satisfies the proven bounds with room to spare:

- x-bound: `d ≥ ceil((L-2)/3)` (e.g. `L=1000` gives `≥333`, observed `500`);
  optional Abel sharpening gives `ceil((L-1)/3)`, improving odd lengths
  `L=53,113,506` to `18,38,169` (and `L=1000` still `333`);
- y-bound: `d ≥ ceil((L-3)/4)` (e.g. `L=1000` gives `≥250`, observed `500`);
  Abel sharpening gives `ceil((L-2)/4)`.

**Proved vs empirical.**  The divisor theorem is unconditional for exact
consecutive linear recurrences in translates of a bounded-pole rational
function under the stated non-cancellation hypotheses (`d<n`, `d<L`,
interval away from poles).  It proves a linear lower bound `d=Ω(L)` with
explicit constant, ruling out constant-order/`O(log L)` recurrences for
arbitrarily long intervals.  It does **not** prove the sharper empirical/
generic `d≈L/2`: that requires a separate rank statement that the `L-d`
evaluation equations on the coefficients are full column rank for `d<L/2`;
the basic zero bound only rules out `L>3d+2` (or `L>3d+1` with Abel).  It
addresses *linear* recurrences of translated observables, not nonlinear
EDS/Somos or variable-coefficient/sparse recurrences.

## Numerical sanity check

`coordinate_recurrence_bound_check.py` scans all `F_p`-points of T101/T211/
T1009 for random coefficient vectors with `d=1,2,3,5,10` (50 trials each)
and counts `F_p`-zeros of `Σ c_i x(P+iG)` and `Σ c_i y(P+iG)` away from
poles.  Maximum counts observed were `x≤6`, `y≤4` across sizes, always
within the proven bounds `2(d+1)` and `3(d+1)`; worst x case matched the
`d=1` bound `4` on all three curves.  The check verifies consistency on
rational points; the theorem itself accounts for all algebraic zeros via
the divisor degree.

**Verdict:** rigorous structural lower bound established for coordinate
linear recurrences; this closes the "low-order linear recurrence" shortcut
mathematically for translated single-pole observables over long intervals
under the stated hypotheses.  Independent audit (`COORDINATE_RECURRENCE_BOUND_AUDIT.md`)
verified the core proof and corrected the general-observable formulation to
total pole degree with non-cancellation.  It gives no DLP algorithm and
leaves nonlinear EDS/Somos, variable-coefficient, sparse/non-consecutive
recurrence models, and the sharper `d≈L/2` rank question open.
