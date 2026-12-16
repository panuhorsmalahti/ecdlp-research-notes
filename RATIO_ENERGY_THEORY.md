# Multiplicative scalar-coordinate ratio energy: rigorous theoretical analysis

**Scope and status.** This is a theoretical note on Rank 1 of
`CODEX_NEXT_IDEAS_8.md` (§3) and `RESEARCH_LOG.md` §231. It creates no
algorithm, runs no new experiment, and uses only the six small-field
diagnostics already recorded in `CODEX_NEXT_IDEAS_8.md` (reported again in
§231). Existing files were not modified. No `O(n^{1/3})`, cube-root, or ECDLP
claim is made.

The note separates:

- **Proved** unconditional statements under the stated prime-order
  hypotheses;
- **Heuristic/conjectural** statements (the energy hypotheses and random-label
  baseline);
- **Open** proof questions and concrete obstructions.

The main conclusions are:

1. `H` has an exact pair interpretation `H = N + sum_{r != 1} A_r`, with `N`
   forced diagonal pairs, `A_{-1}=0` by the `x(-P)=x(P)` symmetry, and no other
   universally forced off-diagonal family.
2. Cauchy–Schwarz gives the coverage ceiling `K <= sqrt(M H)`, hence the
   stated success ceiling even for an omniscient set of `M` slopes.
3. For every fixed multiplicative ratio `r`, eliminating the scalar labels
   turns the congruence into zeros of a rational function
   `x([r]P)-r x(P)-m n_bar=0` on `E`. The pole degree is `Theta(r^2)` and there
   are `O(r)` carry branches, giving `A_r = O(r^3)` unconditionally. This is
   nontrivial only for small `r`; summed over `2 <= |c| <= C` small integer
   ratios it gives only `O(C^4)`, hence no superlinear lower bound. For
   `r ~ n` the bound is vacuous (`r^3 >> n`), which is the central obstruction.
4. The additive-residual pole-degree method does **not** transfer: translations
   `P -> P+[h]G` have degree `1` and preserve pole degree uniformly in `h`,
   whereas multiplicative ratios use `[r]`, of degree `r^2`, and the condition
   is modulo `n` on canonical lifts of `F_p`-coordinates (mixed moduli). No
   existing character-sum, Weil, incidence, additive-combinatorial, or
   geometry-of-numbers tool yields a power saving below the trivial `O(n^2)`.
   In particular no unconditional `n^{3/2}` bound is established here.
5. The conjectures `H=O(n^{4/3-eps})` and `H=n^{1+o(1)}` are consistent with
   the random-label baseline `H ~ 2n` and the six existing fixtures
   (`H/n = 1.877..2.021`). They are open. No counterexample family is known.

---

## 1. Definitions, domain exclusions, Cauchy–Schwarz, success ceiling

### 1.1 Standing setting

Let `p > 3` be prime and let `E/F_p` be a nonsingular short Weierstrass curve
`y^2 = x^3 + a x + b`. Let `n = #E(F_p)` be prime (the "prime-order" ordinary
track), with generator `G in E(F_p)` so `E(F_p) = <G> ~= Z/n`. Assume
`n != p` (non-anomalous; anomalous means `#E(F_p)=p`). Hasse's bound gives

```
|n - (p+1)| <= 2 sqrt(p),          p/n = 1 + O(n^{-1/2}),
```

so `p = Theta(n)` and, apart from finitely many tiny fields, `p < 2n` (in
fact `p/n < 3` for all `p > 3`; constants are immaterial below). For a
prime-order group, `n` is odd. In the intended prime-order families `p < n`
or `p > n` are both possible because `p+1 +/- 2 sqrt(p)` straddles `p`.

For `k in Z/n`, write `P_k = [k]G`. Then `P_k = O` iff `k = 0`; for `k != 0`,
`P_k` generates `E(F_p)` and has order `n`. Put

```
x_k = x([k]G) in F_p            (defined for k != 0, since [k]G != O).
```

Let `tilde{z} in {0,1,...,p-1}` be the canonical integer lift of
`z in F_p`, and define

```
X_k := tilde{x_k} mod n  in F_n .
```

Because `n` is prime, `F_n = Z/n` is a field; this is the key simplification
not available for composite `n`. The reductions mod `p` and mod `n` are
different: `tilde{x_k}` is an integer in `[0,p-1]`, reduced modulo `n`. When
`p < n` the lift already lies in `[0,n-1]`, so `X_k = tilde{x_k}` with no
mod-`n` subtractive wrap ("unshifted" setting recommended in
`CODEX_NEXT_IDEAS_8.md`). When `p > n`, `X_k = tilde{x_k} - q_k n` with
`q_k = floor(tilde{x_k}/n)`, and `q_k in {0,1,...}` is bounded by
`O(p/n)=O(1)`.

### 1.2 Domain and exclusions

Define the domain

```
S := { k in F_n^* : x_k is defined and X_k != 0 in F_n }.
```

Thus `k=0` is excluded because `x(O)` is undefined, and `k` with `X_k=0 mod n`
is excluded because `k = s X_k = 0` is impossible for `k != 0` (equivalently,
the denominator `X_k` is zero). Let `N = |S|`. Then

```
N = n - O(1).
```

More precisely: `X_k=0` means `tilde{x_k}` is a nonnegative multiple of `n`
in `[0,p-1]`. There are at most `floor((p-1)/n)+1 = O(p/n)=O(1)` such
residues; each corresponding `x`-value in `F_p` has at most two points on
`E(F_p)` (a `+y` and `-y` pair, or none), hence at most `O(1)` indices `k`
are excluded in total.

For the clean `p < n` case there is only the multiple `0`: `X_k=0` iff
`x_k=0`. Since `#E(F_p)=n` is odd, `b != 0` (otherwise `(0,0)` is a
2-torsion point and `#E(F_p)` is even). The equation `x=0` has two points
`(0, +/- sqrt(b))` iff `b` is a nonzero square in `F_p`, and then both lie in
`<G>`; otherwise none do. Hence for `p < n`:

```
N = n-1  if b is a non-square mod p,
N = n-3  if b is a non-zero square mod p.
```

For `p > n`, additional excluded residues with lift `n,2n,...` can occur, but
still `N = n - O(1)`. All sums below over `S` differ from sums over `F_n^*` by
`O(1)` terms, absorbed in `O(1)` unless normalization by `n` is written
explicitly.

### 1.3 Buckets, ratios, and the energy

For `s in F_n`, define

```
b_s := #{ k in S : k = s X_k  in F_n }.
```

Since `X_k in F_n^*` for `k in S`, the equation `k=s X_k` determines `s`
uniquely: set

```
s_k := k / X_k  in F_n^*        (s_0 is not defined; b_0 = 0).
```

Then `b_s = #{ k in S : s_k = s }` and

```
sum_{s in F_n} b_s = N,             H := sum_{s in F_n} b_s^2.
```

Because `s_k != 0`, only `s in F_n^*` contribute. Expanding the square:

```
H = #{(k,j) in S x S : s_k = s_j}
  = #{(k,j) in S x S : k X_j = j X_k  in F_n}.                     (1.1)
```

The diagonal pairs `k=j` contribute exactly `N`, so

```
H = N + H_off,
H_off := #{ (k,j) in S x S : k != j,  k X_j = j X_k in F_n } >= 0.
```

For `k,j in S`, the vectors `v_k = (k, X_k) in F_n^2` are nonzero and have
both coordinates nonzero. The condition `k X_j = j X_k` is

```
det [ k  X_k ] = k X_j - j X_k = 0 in F_n,
    [ j  X_j ]
```

i.e. `v_k, v_j` are collinear, both lying on the line through the origin

```
L_s = { (s x, x) : x in F_n } = F_n * (s,1)
```

when `s = s_k`. Thus `H` is the second moment of the occupancies of the
**concurrent lines through the origin** `L_s`, `|L_s cap {(k,X_k)}| = b_s`.
This is the structural distinction from the earlier additive residual
problems, which involved parallel translates of a fixed line (`k -> k+h`).

### 1.4 Cauchy–Schwarz coverage bound and success ceiling

**Lemma 1.1 (coverage bound).** Let `A subset F_n` be any set of slopes with
`|A| = M`, and put

```
K_A := sum_{s in A} b_s  = # { k in S : s_k in A }.
```

Then

```
K_A <= sqrt(M * sum_{s in A} b_s^2) <= sqrt(M H).                   (1.2)
```

**Proof.** By Cauchy–Schwarz,

```
K_A = sum_{s in A} 1 * b_s
    <= ( sum_{s in A} 1 )^{1/2} ( sum_{s in A} b_s^2 )^{1/2}
    <= sqrt(M * H),
```

since every term is nonnegative and `sum_{s in A} b_s^2 <= H`. ∎

The bound holds for every slope set `A`, including an omniscient optimal set
of `M` slopes chosen after seeing all the points (it bounds the maximum
coverage, not just an average). Equality in the first inequality occurs only
when all covered buckets in `A` have equal size; equality in the second only
when `A` contains all nonzero buckets and every occupied bucket has size
`sqrt(H/M)`.

**Success ceiling.** Suppose an algorithm has at most `M` possible output
slope values (its range `A subset F_n` has `|A| <= M`), and succeeds on target
scalar `k` (uniformly distributed in `F_n`) only if the true ratio `s_k`
equals its output; then the successful `k` lie in `union_{s in A}
s_k^{-1}`-bucket, i.e. among at most `K_A <= sqrt(M H)` values of `k`. Up to
the `O(1)` excluded scalars (`k=0`, `X_k=0`, and trivial/oracle terms), the
success probability is at most

```
P_success <= O(1/n) + K_A / n
          <= O(1/n) + sqrt(M H) / n.                              (1.3)
```

More precisely, for a fixed/leaf-wise admissible candidate slope set `A`
this is deterministic; if an algorithm has at most `M=T^2+1` possible slope
outcomes as in `CODEX_NEXT_IDEAS_8.md`, its range has size `<= M` and (1.3)
reads

```
P_success <= O(1/n) + sqrt((T^2 + 1) H) / n.                       (1.4)
```

Immediate consequences:

- If `H = O(n^{4/3-eps})` for a fixed `eps > 0`, then at
  `M = n^{2/3+o(1)}` (so `T = n^{1/3+o(1)}`),

  ```
  sqrt(M H) / n <= n^{1/3+o(1)} * n^{2/3-eps/2} / n
                 = n^{-eps/2+o(1)},
  ```

  hence `P_success <= n^{-eps/2+o(1)}`.

- If the stronger conjecture `H = n^{1+o(1)}` holds, the same
  `M = n^{2/3+o(1)}` gives `P_success <= n^{-1/3+o(1)}`.

These are **ceilings conditional on being able to construct/use an
advantageous slope set**; they are not algorithms and do not charge for
finding the candidate slopes. They also explain why a single unproved
randomness assumption is insufficient: (1.2) is deterministic and holds for
every set `A`, so a proof of a small `H` would exclude all size-`M` slope
mechanisms simultaneously.

### 1.5 Immediate elementary lower bounds and symmetry

Since `sum_s b_s = N` is supported on at most `n-1` nonzero `s`,

```
H >= N^2/(n-1) = n - O(1)       (Cauchy on the b_s),
H >= N                           (diagonal pairs).
```

The symmetry `P_{-k} = -P_k` gives `x_{-k}=x_k`, hence `X_{-k}=X_k` and
`S=-S`. Therefore

```
s_{-k} = (-k)/X_{-k} = -k/X_k = -s_k,
b_{-s} = b_s,
H = 2 * sum_{ {s,-s} } b_s^2
```

where the sum runs over unordered pairs `{s,-s}` of nonzero slopes. In
particular `H` is even and `N = |S|` is even (pairs `{k,-k}`). Within the
off-diagonal ordered pairs (`k != j`) the map `(k,j) -> (-k,-j)` preserves
the collinearity condition `k X_j = j X_k` (both sides change sign), and
together with swapping `(k,j)->(j,k)` gives orbits of size `4` because
`(k,j)=(-j,-k)` would force `j=-k`, i.e. ratio `r=-1`, which has no
solutions by the negation argument in §2.2. Thus `H_off` is divisible by
`4`.

These elementary bounds only show `H = Omega(n)`; they do not give an upper
bound better than `O(n^2)` (see §4).

---

## 2. Exact pair decomposition, forced/near-diagonal families, small ratios

### 2.1 Ratio decomposition

For each ordered pair `(k,j) in S x S`, since `k != 0` in `F_n`, the ratio

```
r := j/k in F_n^*
```

is well defined. Put for every `r in F_n^*`:

```
A_r := #{ k in S : r k in S and X_{r k} = r X_k in F_n }.          (2.1)
```

Here `rk` is computed in `F_n`; since `[rk]G = [r]([k]G)` in the group of
order `n`, the point `P_{rk} = [r] P_k` is the image of `P_k` under the group
endomorphism `[r]`, an algebraic map on `E` of degree `r^2` (more precisely,
`x([r]P)` is a rational function on `E` of pole divisor degree `2 r^2` over
the algebraic closure, for every `1 <= r < n`; for `p | r` it is purely
inseparable but the degree count as a rational function on `E` is still
`2 r^2` with multiplicities). Then

```
H = sum_{r in F_n^*} A_r,       A_1 = N,
H = N + sum_{r in F_n^* \ {1}} A_r.                               (2.2)
```

Equation (2.2) is just (1.1) partitioned by the ratio `r=j/k`.

Elementary identities for `A_r`:

1. **`A_1 = N`** (the diagonal `j=k`, using `X_k = 1 * X_k`).
2. **`A_{-1} = 0`** (reflection/negation, proved below).
3. **`A_{r^{-1}} = A_r`**: the map `k -> l = r k` sends the `k`'s counted by
   `A_r` bijectively to the `l`'s counted by `A_{r^{-1}}`. Indeed
   `X_l = r X_k` is equivalent to `X_{r^{-1} l} = r^{-1} X_l`.
4. **`A_r` is even**: `k -> -k` preserves the defining condition because
   `X_{-rk}=X_{rk}=r X_k = r X_{-k}`, and has no fixed points in `F_n^*`
   (`2k=0` impossible for `n` odd). Equivalently `±k` always come together.

### 2.2 Trivial diagonal, negation, and index/lift wraps

**Diagonal `r=1` (`j=k`).** Always forced: `N = n - O(1)` ordered pairs,
contributing `N` to `H`. It is the only pair family forced by an identity of
rational functions: for `r=1`, the equation
`x([1]P) - 1 x(P) - m n_bar = 0` is identically zero when `m=0` (and equals a
nonzero constant `-m n_bar` when `m != 0`, see §2.3). The diagonal accounts
for roughly half of the random baseline `2n`.

**Negation `r=-1` (`j=-k`).** For every `k in S`, `-k in S` and
`X_{-k}=X_k` since `x(-P)=x(P)`. If the pair `(k,-k)` were collinear, we would
have

```
X_{-k} = (-1) X_k  in F_n   =>   X_k = -X_k   =>   2 X_k = 0 in F_n.
```

Since `n` is odd and `X_k != 0` in the field `F_n`, this is impossible.
Hence

```
A_{-1} = 0.
```

Thus `x(P)=x(-P)` does **not** create forced collisions; it pairs slopes
`s` with `-s` (`b_s=b_{-s}`) rather than colliding them. This is the main
"near-diagonal" pair that one might expect to contribute, and its exact
contribution is zero.

**Scalar-index wraps `j = k mod p`.** The scalar labels live in `F_n`, not
`F_p`; `j ≡ k (mod n)` is simply `j=k`. Comparing the chosen integer
representatives of scalar labels modulo `p` does not define an operation in
`F_n`:
- if `p > n`, representatives lie in `{0,...,n-1} subset {0,...,p-1}`, so
  `j ≡ k (mod p)` iff `j=k`;
- if `p < n`, one may have `j = k + t p` as distinct scalars mod `n`
  (`t >= 1`), but then `P_j = P_k + [t p]G` is just a translate of `P_k` by
  the fixed rational point `[t p]G`. There is no identity relating
  `x(P_k + [tp]G)` to `X_k` modulo `n`; no forced collision family arises.
  Summing over all such `t` would simply recover arbitrary pairs
  (there are `~n` additive differences `h=j-k`), with no algebraic degree
  gain because the scalar labels `k,j` remain as coefficients. This is the
  obstruction that separates additive and multiplicative formulations.

**Coordinate-lift wrap `p > n`.** Here `X_k = tilde{x_k} mod n` subtracts
`q_k n` from the canonical `F_p`-lift, where `q_k in {0,...,O(p/n)}` is
`O(1)`. This is an arithmetic digit/carry map, not a rational operation over
`F_p`; `q_k` is not algebraic in `P_k`. It does not force slope collisions:
it merely changes denominators in `s_k=k/X_k`. When `p < n`, `q_k=0`
identically and `X_k=tilde{x_k}`, which is why the `p<n` case is the cleanest
first theorem. The `p>n` case still has the same mod-`n` pair condition
(1.1) but one extra layer of carry in any attempted `F_p` algebraic
description.

### 2.3 Small multiples `j = c k`: rigorous `O(c^3)` bound

Fix an integer ratio `r` with `2 <= r <= n-1` (the representative in
`{0,...,n-1}`), and consider `A_r` (pairs with `j = r k mod n`, i.e.
`P_j = [r]P_k`). For `k in S` with `rk in S`, collinearity is

```
X_{r k} = r X_k  in F_n,
```

where `X_{r k}, X_k in {1,...,p-1}` are integer lifts of elements of `F_n`.
Since both sides are integers mod `n`, there is an integer `m` with

```
X_{r k} = r X_k + m n.                                             (2.3)
```

Because `1 <= X_{r k}, X_k <= p-1`, the integer `m` satisfies

```
-(r(p-1))/n < m < (p-1)/n.
```

The interval has length `(r+1)(p-1)/n = O(r)` because `p/n = O(1)`, so there
are only `O(r)` admissible integers `m`.

For each admissible `m`, reduce (2.3) modulo `p`. Let `n_bar := n mod p` in
`F_p`, and interpret `r` as an element of `F_p` by reduction (if `p | r`
then `r=0` in `F_p`; the argument below still works). Then any `P=P_k`
counted by `A_r` is a zero in `E(F_p)` of

```
F_{r,m}(P) := x([r]P) - r x(P) - m n_bar  in F_p(E).               (2.4)
```

**Lemma 2.1 (`A_r` zero-count bound).** For every `2 <= r <= n-1`,

```
A_r <= (# admissible m) * 2 r^2 = O(r^3),                          (2.5)
```

with an absolute implied constant (explicitly, `#m <=
floor((r+1)p/n)+1` and each `F_{r,m}` has at most `2 r^2` zeros on `E`).
For negative small representatives `r = -c mod n` (`2 <= c <= n-1`),

```
A_{-c} <= (# admissible m) * 2 c^2 = O(c^3).                       (2.6)
```

**Proof.** For `r >= 2` the rational function `F_{r,m}` is nonzero and
nonconstant: `x([r]P)` has total pole degree `2 r^2` on `E` (pullback of
`(x)_infty = 2[O]` under `[r]`), whereas `r x(P) + m n_bar` has pole degree
at most `2` at `O` (or is constant if `r=0` in `F_p`). Since `2 r^2 > 2`,
an identity of rational functions is impossible. Every pole of `x(P)` is at
`O`, and `O` is already a pole of `x([r]P)` (because `[r]O=O`), so the pole
divisor of the difference has degree at most `2 r^2`: at `O` the order is at
most the order of `x([r]P)`, and at all other points only `x([r]P)`
contributes its poles. On the genus-one curve `E`, a nonzero rational
function has zero divisor of degree equal to its pole degree; hence
`F_{r,m}` has at most `2 r^2` zeros over `F_p-bar`, and therefore at most
`2 r^2` points among `{P_k : k in S}`.

For fixed `k`, equation (2.3) determines at most one `m`, so summing the zero
counts over admissible `m` gives an upper bound (in fact the union is
disjoint at the level of `k`). This proves (2.5). For `r = -c mod n`,
`[-c]P=-[c]P` and `x([-c]P)=x([c]P)`; the defining congruence becomes
`X_{c k} + c X_k = m n` with `O(c)` admissible `m`, leading to the rational
function `x([c]P)+ c x(P)-m n_bar` of pole degree `<= 2 c^2`, which is
nonconstant for `c>=2`; the same zero count gives (2.6). ∎

**Remarks.**

- The converse of (2.4) is false in general: if `F_{r,m}(P)=0` in `F_p`,
  then `X_{rk} - r X_k - m n` is a multiple of `p` (a mod-`p` carry `q p`),
  and modulo `n` this yields an extra `q p` term. Since `|q| = O(r)` can be
  nonzero, mod-`p` zeros are an over-count of the actual mod-`n` solutions
  unless one also imposes the carry condition `q=0` (or, more intrinsically,
  the integer equality (2.3)). This mixed-modulus over-count is another
  reason a direct Weil bound on a curve over `F_p` does not identify `H`.
- The bound `O(r^3)` is an upper bound only. It does not assert `A_r` is
  nonzero; for small `r` actual `A_r` can be `0,2,4,...` and is typically
  `O(1)`.

**Consequence for small multiples.** Summing (2.5)–(2.6) over
`2 <= |c| <= C` (i.e. over ratios `r = c` and `r = n-c` with `2 <= c <= C`)
gives

```
sum_{2 <= |c| <= C} A_{sign*c} = O(C^4).                           (2.7)
```

- For fixed `C` this is `O(1)`: small multiples contribute only a bounded
  number of ordered pairs, negligible compared to the `N ~ n` diagonal
  pairs. They cannot force `Omega(n^alpha)` energy for any `alpha > 0`.
- At `C = n^{1/3}` the bound is `O(n^{4/3})`; at `C = n^{o(1)}` it is
  `n^{o(1)}`. This is an upper ceiling, not a lower bound.
- Even at `C = n^{1/3}` the per-ratio bound `O(c^3)` reaches `O(n)`, the
  trivial maximum `A_r <= N`; beyond `r ~ n^{1/3}`, the algebraic zero count
  is completely vacuous (`r^3 >> n`). The tail `n^{1/3} < r <= n-1` has
  `Theta(n)` ratios for which the elementary bound gives only `A_r <= N`.

**No other forced identity.** For `r != ±1`, `F_{r,m}` is nonconstant for
every `m` (degree comparison), so there is no rational-function identity
forcing solutions for all curves. `r=-1` contributes exactly zero by the
`x`-evenness argument. Hence the universally forced ordered collision count
is exactly the diagonal `N`, plus zero from `r=-1`.

**Small-slope families `s` small (as integers).** Fixing a slope `s in
F_n^*` and putting `Q_s := [s]G` (which is another generator of
`E(F_p)=<G>`, and as `s` ranges over `F_n^*`, `Q_s` ranges over all nonzero
points of `E(F_p)`), the bucket condition `k = s X_k` is equivalent to
putting `l = X_k` (the scalar of `P_k` in the basis `Q_s`):
`P_k = [sX_k]G = [X_k]Q_s`, and the condition reads
`tilde{x}([l]Q_s) mod n = l` with `l in F_n^*`. Thus `b_s` counts scalars
`l` for which the canonical `n`-reduction of the coordinate of `[l]Q_s`
equals the scalar `l` itself. This is not an equation of bounded-degree
rational functions on `E` (the unknown `l` is a discrete-log label, and
`[l]Q_s` as a rational map on the curve has degree `l^2`); no rational-root
bound on `b_s` is obtained this way. For small integer `s` and `p<n`, the
congruence `k=sX_k` has only `s` carry branches `k=sX_k-mn` (`0<=m<s`),
but eliminating `k` still leaves the non-algebraic comparison of a scalar
label with a coordinate lift. There is no universally forced fixed scalar
`s_0` with `b_{s_0}>0`, and selecting `M=R` small-integer slopes gives no
coverage bound beyond Cauchy–Schwarz `K<=sqrt(RH)` of §1.4. Conversely,
the small-slope range is a possible location for a specially constructed
counterexample (a large `b_s` would immediately give a paired bucket
`b_{-s}=b_s` and `H>=2b_s^2`), but none is known; the six existing
fixtures have largest buckets only `5..8`, with no small-slope excess
reported.

---

## 3. Tools surveyed and why existing bounds do not transfer

### 3.1 Additive residual/pole degree vs multiplicative ratios

In the additive residual model (e.g. `ORBIT_POLE_COLLISION_ENERGY_OPTION.md`,
`SPARSE_RATIONAL_AGREEMENT_OPTION.md`, `RATIONAL_AGREEMENT_EXTREMAL_OPTION.md`),
one studies congruences like

```
f(P_{k+h}) - f(P_k) = c  (mod p),
```

where `c` runs over `O(1)` integers satisfying `c ≡ h (mod n)` (or `O(1)`
wrap branches), and `f` is a fixed rational function of pole degree `D`. The
function

```
G_{h,c}(P) = f(P + [h]G) - f(P) - c
```

is a rational function on `E` whose pole degree is at most `2D`, **independent
of `h`**, because translation by `[h]G` is an automorphism of `E` (degree 1)
and preserves pole degree. Summing the bound `<= 2D` roots over `h in
{1,...,n-1}` and `O(1)` carry constants yields `C = O(D n)`, and the pairwise
difference bound gives `K = O(sqrt(D n))` at degree `D`. Higher differences
and parallelogram energies are weaker (`RATIONAL_AGREEMENT_EXTREMAL_OPTION.md`
§2.2), but they share the same uniform-in-`h` degree mechanism.

The multiplicative ratio condition has no such uniformity:

```
k X_j = j X_k mod n,   r = j/k  =>  j = r k,  P_j = [r] P_k.
```

Here the relevant map is the group endomorphism `[r]`, whose degree is
`r^2`, not an automorphism. For a fixed ratio `r`, eliminating the labels
`k,j` produces `F_{r,m}(P)` of pole degree `2 r^2` and `O(r)` carry branches,
so summing over dilations gives `O(r^3)` per ratio (Lemma 2.1). For
`r = 1` the degree is `1` and the function is identically zero on the
diagonal branch `m=0` (giving the forced `N` pairs); for `r=-1` the degree is
small but the mod-`n` congruence has no solutions by oddness. For typical
`r ~ n`, the degree `2r^2 ~ 2n^2` is far larger than the number `n` of
rational points on `E`, so the zero-count bound is vacuous. The additive
"sum over all shifts with uniform degree" argument is replaced by "sum over
all ratios with degrees growing quadratically"; there is no power saving from
this mechanism (and the stopping rule warns against summing over all
dilations without a saving).

A second difference is that in additive agreement problems the label map
`ell(k)=k mod p` is affine in the cyclic order; the wrap branches are
`O(1)`. For multiplicative ratios the congruence is modulo `n`, while the
curve equation and the rational maps `[r]` live modulo `p`. The canonical
lift `tilde{x}` is not additive or multiplicative with respect to `F_p`
arithmetic, and the mod-`p` equation `F_{r,m}=0` is only necessary, with an
extra mod-`p` carry `q p` that can be nonzero (of size `O(r)`). There is no
common field over which both the curve and the congruence are polynomial
equations.

### 3.2 Character sums over the elliptic orbit

The relevant available theorem is the Kohel–Shparlinski character-sum bound
used in `COMPLEX_FREQUENCY_PHASE_OPTION.md` / its audit: for a nonconstant
`f in F_p(E)` of total pole degree `D = deg(f)_infty`, any subgroup `H`
(here `H=E(F_p)`), and any group character `omega` on `H`,

```
| sum_{P in H, f(P) finite} omega(P) exp(2*pi*i*tr(alpha f(P))/p) |
        <= 2 D sqrt(p)                                             (3.1)
```

(prime-field trace identity, Kohel–Shparlinski ANTS 2000). Equivalently,
sums over the scalar orbit with a linear character `omega(P_k)=e_n(xi k)`
and an additive character of a rational function of `P` have square-root
cancellation in `p` with linear loss in the pole degree `D`.

This bound is effective for:
- fixed low-degree observables `x` (`D=2`), `y` (`D=3`), or rational feature
  functions of pole degree `D` built independently of a large multiplier;
- proving that a coherent feature must have degree `D >= (1/2)n^{1/3-o(1)}`
  (since `2 D sqrt(p)/n >= n^{-1/6}` forces `D >= n^{1/3-o(1)}/2`), as in the
  complex-frequency analysis.

It does **not** directly control the ratio energy `H`:

1. The natural exponential sums for collinearity are over two scalar
   variables `k,j`, with the canonical-lift phases
   `e_n(t (k X_j - j X_k))` (or over `(r,k)` with
   `e_n(t X_{r k} - t r X_k)`). The phase is a function of the **canonical
   integer lift reduced modulo `n`** of `x([r]P)`, not an additive character
   `e_p(alpha f(P))` of a rational function over `F_p`. The mixed moduli
   `p` and `n` are coprime and different; the sum is not of the form (3.1)
   with a fixed `D`.
2. Expanding the function `x |-> e_n(-h tilde{x})` on `F_p` in additive
   characters `e_p(alpha x)` produces Fourier coefficients
   `(1/p) sum_{x in F_p} e_n(-h tilde{x}) e_p(-alpha x)` of a two-modulus
   step/phase function. No power decay of these coefficients uniformly in
   `h,alpha` is known; using the triangle inequality with (3.1) for `f=x`
   (`D=2`) loses a factor of order `p` (the `L^1` norm of the Fourier
   transform), wiping out the `sqrt(p)` cancellation.
3. For fixed ratio `r`, writing `[r]P` as a rational map of degree `r^2` in
   a character sum (3.1) gives a loss `2 r^2 sqrt(p)`, which is `>> n` for
   `r >> n^{1/4}` and is much weaker than the elementary zero-count
   `O(r^3)` for fixed `r`. Thus character sums do not rescue the large-`r`
   tail either.
4. Incomplete sums over a scalar interval/orbit with rational weights are
   classically handled by Fourier completion and square-root bounds, but
   those results assume the phase as a rational function of `P` modulo `p`
   with fixed degree. Here the weight depends on the lift modulo `n` and on
   the scalar label `k` itself; the variable `r` also multiplies the point by
   `[r]`. No incomplete-sum theorem in the surveyed literature supplies a
   uniform power saving across `(r,k)`.

In short, Kohel–Shparlinski controls sums with rational `F_p`-phases of
fixed pole degree; the ratio congruence is a mod-`n` condition on canonical
lifts and scalar labels, outside that class.

### 3.3 Algebraic geometry, curves/surfaces, and Weil bounds

For a fixed ratio `r` and carry `m`, Lemma 2.1 gives an actual algebraic
curve (on the genus-one curve `E`, i.e. the equation `F_{r,m}=0`) over `F_p`
of degree/pole degree `Theta(r^2)`. Hasse/Weil/divisor bounds then give
`<= 2 r^2` zeros, which is useful only when `r = O(n^{1/3})` (and even then
only yields the ceiling `O(r^3)` after summing `O(r)` carries). For fixed
`r = O(n^{o(1)})` it gives a genuinely nontrivial `n^{o(1)}` bound on `A_r`.

For variable `r` (pairs without fixing the ratio) the equation
`k X_j - j X_k = 0 mod n` lives in the scalar labels `k,j` and the lifted
coordinate values `X_k,X_j in F_n`. The graph
`Gamma = { (k, X_k) : k in S } subset F_n^2` is not defined by a bounded-degree
algebraic equation over `F_p` or `F_n`:

- `k` is the discrete-log label of `P_k=[k]G`, not a rational function on
  `E`; the map `P -> k` is not algebraic (and if interpolated over `F_n` has
  degree `~n`).
- `X_k` is the reduction modulo `n` of the canonical lift of `x(P_k)`, not a
  rational function over `F_n`; `p != n`, and reduction modulo `n` of an
  `F_p` value is not a polynomial map between the fields.
- The condition is modulo `n`, while all curve relations are modulo `p`;
  fixing `r` and `m` recovers only a necessary mod-`p` curve condition, with
  a carry `q p` that can spoil the mod-`n` equality.

If one instead introduces independent variables `(P,Q) in E x E` (both in
`E(F_p)`), the ratio `j/k` of their discrete logs is not an algebraic
function on `E x E`; there is no low-degree surface `S subset E x E` whose
`F_p`-points correspond to collinear pairs. Weil bounds for a fixed surface
of degree `d` would give `O(d p)` (up to Betti numbers), but no such surface
of degree `o(n)` is known or expected to capture `Gamma`. Treating `(k,X_k)`
as points in `F_n^2` and invoking a surface/curve in `F_n^3` has the same
problem: the set is an arbitrary-looking graph of a discrete-log/orbit
function; over `F_n` its interpolation polynomial has degree up to `n-1`, so
any zero/incidence bound is trivial.

### 3.4 Additive combinatorics and incidence bounds

View `Gamma = {(k,X_k): k in S}` as `N = n-O(1)` points in `F_n^2` with
distinct first coordinates. Then `b_s = |Gamma cap L_s|` for lines `L_s`
through the origin, and `H = sum_s b_s^2` is the second moment of
intersections with this pencil. Two issues prevent a pure incidence or
additive-combinatorial bound:

1. **Concentration is not excluded by incidence theorems.** Arbitrary `N`
   points may lie on one line (`H=N^2`), or on two lines through the origin
   (`H ~ N^2/2`), and finite-field Szemerédi–Trotter/point-line incidence
   bounds count incidences/pairs but do not forbid concentration on `O(1)`
   rich lines. Even the graph constraint (distinct first coordinates) allows
   `X_k = c k` on a line through the origin, or `X_k = +/- c k` on two paired
   lines (compatible with `x`-evenness by choosing opposite signs on `{k,-k}`
   pairs), giving `H ~ N^2/2`. Such configurations are not ruled out by
   combinatorics; excluding them requires arithmetic input about `x([k]G)`.
   A per-line bound `b_s <= B` with `B=o(n)` would give `H<=B N`, hence a
   power saving, but no such bound is known: fixing `s` does not produce a
   low-degree rational equation in one point (the scalar coefficient
   `s^{-1}` acts on labels, and `k / X_k = s` is not a fixed rational map on
   `E`).
2. **The set of slopes has no known additive structure.** `H` is the
   multiplicative energy of slopes `s_k=k/X_k`; additive-combinatorial
   inequalities (Cauchy–Schwarz, sum-product, Balog–Szemerédi–Gowers,
   incidence bounds on Cartesian products) require structural hypotheses
   relating the labels and coordinates (e.g. `Gamma` close to a low-degree
   curve or Cartesian product). None is available for this discrete-log
   graph. The only general inequality is Cauchy–Schwarz
   `H >= N^2/n`, which is a lower bound, and the coverage bound (1.2), which
   is an upper bound on coverage in terms of `H`, not an upper bound on `H`.

The random-label heuristic predicts `H ~ 2n` and is consistent with generic
incidence/energy heuristics (a random graph has `~N^2/n = n` off-diagonal
collinear pairs), but no theorem about deterministic `x`-coordinate graphs
reaches this.

### 3.5 Linear forms in lifts / geometry of numbers

Writing (2.3) as

```
X_{r k} - r X_k - m n = 0
```

exhibits `m in Z` as a small carry (`|m| <= O(r)`). For fixed `r,m` this is
a linear form in the two integer lifts `X_{rk},X_k`; one might hope to use
geometry of numbers / determinant method / Minkowski to bound simultaneous
solutions. Those methods require either (a) the points `(k,X_k)` to lie in a
convex body with enough algebraic structure (e.g. integer points on a curve
of bounded degree, as in Bombieri–Pila), or (b) a lattice condition on the
coordinates across many `k`. Here the lifts `X_k` are pseudorandom digits of
an elliptic orbit; the only deterministic constraint is that the points lie
on the curve `y^2=x^3+ax+b` with `x`-coordinates sharing values under
`P <-> -P`, which is invisible after reducing the `x`-coordinate to
`F_n`/taking a canonical representative modulo a different prime. The
determinant method has no bounded-degree auxiliary curve to work with; the
next available degree is `Theta(r^2)` from the group endomorphism `[r]`,
returning to Lemma 2.1 and its large-`r` failure.

### 3.6 Plausible proof strategy vs concrete obstruction

**What a proof would need.** By (2.2), the conjecture
`H = O(n^{4/3-eps})` is equivalent (up to diagonal `N`) to

```
sum_{r in F_n^* \ {1}} A_r <= O(n^{4/3-eps}),
```

i.e. an average bound `O(n^{1/3-eps})` per ratio across all `n-1` nonzero
`r`. The random model predicts `A_r ~ 1` average (`H ~ 2n`). The only
available deterministic bound is `A_r <= O(r^3)` for `r >= 2` and
`A_r <= N` trivially, giving no control for the `Theta(n)` ratios with
`r > n^{1/3}`. A proof must therefore establish **new averaged cancellation
over the ratios `r` in the large-`r` regime**, for example a bilinear
exponential-sum estimate for

```
sum_{t in F_n} sum_{k in F_n^*} sum_{r in F_n^*}
    e_n( t ( X_{r k} - r X_k ) )
```

or a structural theorem showing that `A_r` unusually large for many `r`
forces many points `P in E(F_p)` to satisfy a low-degree algebraic relation
of degree `o(r^2)` (contradicting the degree `2r^2` divisor bound / Abel
constraints), or a new way to average the mod-`p` curves `F_{r,m}=0` over
`(r,m)` while controlling the mod-`p` carry `q`. None of the surveyed tools
provides such a statement; the mixed moduli `p/n`, canonical-lift phase, and
degree `r^2` growth are the concrete technical obstructions.

**Concrete obstruction/counterexample shapes.** No actual family with
superlinear energy is known. The algebraic bounds permit, in principle,
extreme concentration: if a graph satisfied `X_k = c k` (or `+/- c k` with
the sign paired on `{k,-k}`) modulo `n` on a positive-density subset of `S`,
then the corresponding ratio buckets would give `H = Omega(n^2)` (or
`Omega(n^2/4)`), despite `x`-evenness. Such a graph is not ruled out by
x-evenness, bucket symmetry, or degree comparison at `r=1`; on a line
`X_k=c k` the collinear pairs occur at all ratios `r=j/k`, including large
`r~n` where the zero-count bound is vacuous. It would require a wildly
non-algebraic alignment of canonical `x`-lifts with scalar discrete logs and
is not expected, but it demonstrates why the `O(r^3)` small-ratio argument
cannot by itself prove even `H=o(n^2)`. Similarly, small multiples `j=ck`
can be saturated only up to `O(C^4)` total, so they are not a source of
`Omega(n^{4/3})`; a counterexample would have to exploit the large-`r` tail
or a non-universal special curve identity (CM/j=0 controls in the existing
six fixtures do not show excess). No counterexample is asserted.

**Why no `n^{3/2}` bound is easy.** The natural path to an upper bound is to
bound each `A_r` and sum. Per-ratio bounds give `A_r=O(r^3)` (useful only for
`r<=n^{1/3}`) and trivial `A_r<=N` beyond; summing
`min(N,C r^3)` over `r` yields `O(n^{4/3}) + O(n * n) = O(n^2)` (the tail of
`Theta(n)` ratios at `r>n^{1/3}` contributes `Theta(n^2)`). No known
mechanism bounds the tail below `N` per ratio. Thus the trivial global bound
`H<=N^2` cannot be improved by these elementary methods, and we do not claim
an unconditional `n^{3/2}` bound.

---

## 4. Proved bounds, heuristic scale, and comparison with `n^{4/3}`

### 4.1 Summary of unconditional (proved) bounds

Under §1.1 hypotheses (`E/F_p`, `#E(F_p)=n` prime, `n!=p`, `G` generator,
`S` as defined, `N=max(n-1-O(1), ...)`; for `p<n`, `N in {n-1,n-3}`):

1. **Domain/symmetry.** `b_s`, `s_k=k/X_k`, `H` are well defined;
   `s=0` empty; `sum_s b_s=N`; `b_s=b_{-s}`; `H` even; `H=N+H_off` with
   `H_off` divisible by `4`; `A_1=N`, `A_{-1}=0`, `A_{r^{-1}}=A_r`, `A_r`
   even.
2. **Cauchy–Schwarz coverage.** For every `A subset F_n` with `|A|=M`,
   `sum_{s in A} b_s <= sqrt(MH)`. Consequently an algorithm whose output
   slope range has size `<=M=T^2+1` has
   `P_success <= O(1/n) + sqrt((T^2+1)H)/n` for uniform target scalar.
3. **Pair identity.** `H = N + sum_{r != 1} A_r`; explicit
   collinearity/determinant form `k X_j = j X_k` in `F_n`.
4. **Small-ratio algebraic bound.** For every `2<=r<=n-1`,
   `A_r <= O(r^3)` (explicitly `<=(floor((r+1)p/n)+1)*2r^2`), and for
   `r=-c mod n` (`c>=2`) `A_{-c}=O(c^3)`. Thus
   `sum_{2<=|c|<=C} A_{sign*c} = O(C^4)`; in particular small multiples
   contribute at most `O(1)` for fixed `C` and at most `O(n^{4/3})` up to
   `C=n^{1/3}`. No universal off-diagonal pair family is forced except
   `r=1` (and `r=-1` is exactly zero).
5. **Trivial energy bounds.** `H >= max(N, N^2/(n-1)) = n - O(1)` and
   `H <= N^2/2` (for every `s != 0`, the bucket `s` contains at most one
   member of each negation pair `{k,-k}`, because `s_(-k)=-s != s`, hence
   `b_s <= N/2` and `H = sum_s b_s^2 <= (N/2) sum_s b_s = N^2/2`). No
   unconditional power saving below quadratic in `n` follows from the
   current methods; no unconditional `n^{3/2}` bound is proved in this note.

The `H <= N^2/2` bound follows because `S` partitions into `N/2` negation
pairs `{k,-k}`, and for `s != 0` at most one member of each pair can lie in
the bucket `s_k=s` (the other has slope `-s != s`). Hence `b_s <= N/2` for
all `s`.

### 4.2 Heuristic/conjectural scale and consistency

Let `X_k` for `k in S` behave like independent uniform nonzero elements of
`F_n` (a random-label model; note this ignores the `x`-even/group structure,
which a symmetric random model can incorporate by pairing `{k,-k}`). Then
`s_k=k/X_k` are roughly uniform in `F_n^*`, and

```
E H = N + N(N-1)/(n-1) = (2 + o(1)) n.
```

The six existing diagnostics in `CODEX_NEXT_IDEAS_8.md` (§3) report
`H/n = 1.972, 1.967, 2.006` for `j != 0` and `1.877, 2.021, 2.003` for the
`j=0` controls (`p = 2089..32803`, `n = 2143..32533`, largest buckets
`5..8`). These are consistent with the random baseline `~2n`; they are six
small fixtures and weak evidence only, not a proof. The observed values show
no obvious excess from `j=0`/CM automorphisms, consistent with the fact that
canonical lift reduction modulo `n` disrupts multiplicative automorphism
relations over `F_p`.

The proposed hypotheses:

- **Weak power-saving conjecture:** `H = O(n^{4/3-eps})` for some fixed
  `eps>0` on the intended ordinary non-anomalous prime-order families.
- **Strong scale conjecture:** `H = n^{1+o(1)}` (i.e. `H/n = n^{o(1)}`,
  essentially random up to subpolynomial factors).

Comparison:

- `H = O(n)` (strong scale) requires the off-diagonal sum `H-N = sum_{r!=1}
  A_r` to be `O(n)`, i.e. average `A_r = O(1)` over the `~n` ratios, matching
  the random-model prediction `A_r ~ 1`. It is much stronger than
  `O(n^{4/3-eps})`, which allows average `A_r = O(n^{1/3-eps})`, i.e. rare
  large ratios/buckets or polynomially many excess collisions.
- Known bounds from curve/line incidences or character sums do **not**
  contradict either conjecture; they are consistent with the random scale.
  They also do not prove either. Incidence/energy bounds for arbitrary point
  sets are compatible with much larger concentration, and character-sum
  tools currently lose the mod-`n` carry/mixed-modulus structure and the
  `r^2` degree.
- The small-ratio algebraic ceiling `O(R^4)` at `R=n^{1/3}` equals
  `O(n^{4/3})`, which matches the exponent in the weak conjecture but is only
  a ceiling for the prefix of small ratios; it cannot establish the
  conjecture because of the uncontrolled large-`r` tail. It does show that
  `n^{4/3}` is the natural boundary of the elementary zero-count method, and
  that a proof must handle the tail `r>n^{1/3}` by new techniques.

### 4.3 Falsifiability and relation to the "smallest theorem"

For prime-order curves with `p<n` (so `X_k=tilde{x_k}` with no coordinate
mod-`n` wrap; `S` excludes `k=0` and possibly one pair `+/- k_0` with
`x=0`), the smallest falsifiable theorem is a power-saving bound on the
number of off-diagonal ordered pairs

```
(k,j) in S^2, k != j,  k X_j - j X_k ≡ 0 (mod n).
```

Equivalently `H <= N + O(n^{4/3-eps})` (or even `H = o(n^2)`). A family with
`H = n^{4/3-o(1)}` (for instance `H/n^{4/3} -> infinity` along a sequence)
would defeat the proposed uniform power saving for every fixed `eps>0`. No
such family is known; the only forced lower bounds are `H>=N~n` and
`H>=N^2/(n-1)~n` (diagonal/Cauchy), and no elementary family (small
multiples, negation, `x`-symmetry, `j=0` controls) raises this beyond
`(2+o(1))n` or creates a superlinear forced count.

---

## 5. Stopping rule, proved/heuristic separation, verdict

### 5.1 Stopping rule from `CODEX_NEXT_IDEAS_8.md`

Stop the ratio-energy programme (or refrain from claiming a proof) if the
argument requires any of:

1. **An unproved randomness assumption equivalent to the desired
   conclusion** (e.g. treating `X_k mod n` as independent uniform labels to
   conclude `H~2n`, without proving the required cancellation/equidistribution).
2. **Exhaustive enumeration of the scalar orbit** (e.g. computing all
   `x([k]G)`, all `b_s`, or a full label/coordinate table as proof or
   preprocessing; the existing diagnostics are explicitly known-label
   `O(p+n log n)` computations and are excluded as solver preprocessing).
3. **Summation over all dilations without a power saving** (e.g. summing the
   per-ratio bounds `A_r=O(r^3)` over all `r` and claiming an improvement;
   the tail gives `Theta(n^2)` with no saving, and the small-`r` sum only
   matches the `n^{4/3}` ceiling).
4. **A hidden coordinate-to-scalar lookup table** (or any `O(n)` precomputed
   table of labeled points, or assuming access to the discrete log map
   `P -> k` as an oracle).

This note does not trigger any of these as a proof claim; it records them as
gates. No new experiments beyond the existing six fixtures were performed, and
no `O(n^{1/3})`/ECDLP algorithm is claimed or implied by the Cauchy–Schwarz
ceiling.

### 5.2 Proved vs heuristic/conjectural vs open

**Proved (unconditional, under the stated prime-order hypotheses).**

- Domain/size `N=n-O(1)` (`N in {n-1,n-3}` for `p<n`), definitions of
  `b_s,s_k,H`, symmetry `b_s=b_{-s}`, parity and divisibility facts.
- Pair characterization `H = #{(k,j) in S^2: kX_j=jX_k}` and decomposition
  `H=N+sum_{r!=1}A_r` with `A_1=N`, `A_{-1}=0`, `A_{r^{-1}}=A_r`, `A_r` even.
- Cauchy–Schwarz coverage `K_A<=sqrt(MH)` for every slope set `A` of size
  `M`, and the success ceiling
  `P_success<=O(1/n)+sqrt((T^2+1)H)/n` for algorithms with at most
  `T^2+1` possible slope outputs.
- For every `2<=r<=n-1`, `A_r<=O(r^3)` via the `O(r)`-branch rational maps
  `F_{r,m}(P)=x([r]P)-r x(P)-m n_bar` of pole degree `<=2r^2`; negative
  small ratios `A_{-c}=O(c^3)`; small-multiple total `O(C^4)`, hence no
  forced superlinear contribution from fixed/small `c`.
- Trivial/obvious bounds `H>=max(N,N^2/(n-1))`, `H<=N^2/2`, and the fact
  that the only universally forced pairs are the `N` diagonal ones (`r=1`).

**Heuristic/conjectural (not proved here).**

- Random-label baseline `H=(2+o(1))n` and agreement of the six existing
  fixtures (`H/n=1.877..2.021`) with it.
- The weak conjecture `H=O(n^{4/3-eps})` and strong conjecture
  `H=n^{1+o(1)}`.
- The expectation that no special `j=0`/CM curve family produces large-ratio
  concentration beyond random (six small controls only; not asymptotic).
- Statements that a proof could be obtained by a new mixed-modulus
  bilinear/character-sum estimate or average over `r`; these are strategic
  expectations, not theorems.

**Open.**

- Whether any unconditional power saving `H=O(n^{4/3-eps})`, or even
  `H=o(n^2)`, holds for all ordinary non-anomalous prime-order curves; more
  sharply, whether the large-`r` tail `r>n^{1/3}` can be controlled at all
  by current algebraic/character-sum/incidence tools.
- Whether an actual curve/order family can realize saturated small-ratio
  configurations or a `+/- c k`-type alignment giving `H/n^{4/3}->infinity`
  (no such family known; would refute the weak conjecture and would require
  separate evidence of affordable discovery/coverage before reopening
  algorithmic work).
- Whether interpolation / non-algebraic graph methods (e.g. new bounds on
  discrete-log-coordinate graphs) can prove the random-baseline scale
  `n^{1+o(1)}`; currently not available in the surveyed literature.

### 5.3 Verdict: is the Rank 1 theoretical question well posed?

Yes. The question is precisely defined (after excluding `k=0` and
`X_k=0 mod n`), reduces rigorously to the pair-energy identity and the
Cauchy–Schwarz coverage ceiling, has a clean falsifiable smallest theorem for
`p<n`, and is genuinely distinct from the additive residual/pole-degree
problems. It is also honestly obstructed: the only available unconditional
ratio-wise algebraic bound is `O(r^3)` from the degree-`r^2` map `[r]` and
`O(r)` carries, which is vacuous for typical `r~n`; the additive pole-degree
technique relies on degree-1 translations and does not transfer; Kohel–
Shparlinski character sums control rational `F_p`-phases of fixed degree, not
canonical lifts modulo a different prime `n`; and incidence/additive-combinatorial
bounds do not exclude concentration on a few lines through the origin.

A proof would have to start exactly at the failure point of Lemma 2.1: after
reducing to `p<n` and to `H=N+sum_{r!=1}A_r`, one must prove a power-saving
average bound over the **large ratio** range `r>n^{1/3}`, likely by a new
two-variable mixed-modulus exponential-sum estimate or by a structural theorem
showing that large `A_r` forces implausibly many rational zeros of curves of
degree `Theta(r^2)` with controlled carry. Until such a theorem is available,
the honest status is: **proved reduction and elementary bounds; conjectural
power saving and random scale; no proof and no counterexample family.**
