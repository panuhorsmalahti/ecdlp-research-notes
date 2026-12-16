# Lattès periodic/critical dynamics: exact small prime-order toy study

**Code:** `lattes_periodic_toy.py` · **Output:** `lattes_periodic_output.txt`
(fixed seed 20261216, content deterministic; wall-clock runtime varies and is
printed as `TOTAL RUNTIME`; known-label diagnostic only; audit corrections
applied, see `LATTES_PERIODIC_FIX_NOTE.md`).

**Verdict.** Negative for the proposed direction on ordinary prime-order curves.
On `E/F_p` with `E(F_p)=<G>` of odd prime order `n`, the doubling Lattès map
`phi(x)=x(2P)` is a permutation of `P^1(F_p)`. Every rational point is already
periodic; `infty` is the rational fixed postcritical point (unramified,
multiplier 4), while there is no rational finite/affine critical point,
critical value, or finite postcritical point; every rational target has a
unique rational halving (inverse quartic splitting type `1+3` for every
`x in P^1(F_p)`, explicitly checked in the script). The only target-visible
orbit data are: constant period `L_E`, zero distance to cycle, undefined
distance to the postcritical point `infty`, an orbit-cycle ID, and a phase on
`G`'s cycle. Cycle ID is exactly the coset `kH` in `F_n^*/H`
(`H=<+/-2> <= F_n^*`): the coset has size `|H|=2L_E=(n-1)/C_E`, the quotient
has size `C_E`, and the label is the power-residue symbol
`k^((n-1)/C_E) mod n`. For uniform `k` its exact MI with `k` is `log2(C_E)`
bits of a purely multiplicative quotient label (a subset of which is the
quadratic character when `n=1 mod 8`); the additive-feature tests show no
excess over same-structure controls (empirical finite-sample tests, not a
proof of exact independence for all additive predicates). Phase on `G`'s cycle
is available only with probability `1/C_E`; when `C_E=1` it is x-only BSGS on
the single cycle (`~sqrt(2n)` phi evaluations in the optimistic count, same
`sqrt(n)` scale as BSGS/rho, constant-factor only; actual giant jumps cost
`O(log n)` group ops via lifting, see cost caveat below). The cycle-table cost
`C_E*1.5*log2(n)+L_E` (for the stated scalar-anchor model) exceeds
Pollard-rho scale in every fixture (ratios `4.87..25.19`) and is bounded below
by `sqrt(n log n)` up to a constant in that model. **Stop this tested
direction** under the stated stopping rule. No `O(n^(1/3))` or ECDLP claim is
made.

---

## 1. Formal structure of the doubling Lattès map

Let `E/F_p: y^2 = x^3 + a x + b` be nonsingular, `p>3`, and let
`x: E -> P^1`, `(x,y) -> x`, identify `P` and `-P`, with `x(O)=infty`.
Doubling `[2]: E -> E` descends to the degree-4 rational map

```
phi(x) = (x^4 - 2 a x^2 - 8 b x + a^2) / (4 (x^3 + a x + b)) = N(x)/D(x),
x(phi(P)) = x([2]P),      phi o x = x o [2].
```

### Critical points, critical values, postcritical set

Differentiating gives `N'D - ND' = 4 C6(x)` with the monic sextic

```
C6(x) = x^6 + 5a x^4 + 20b x^3 - 5a^2 x^2 - 4ab x - a^3 - 8b^2 .
```

The total ramification of a degree-4 map on `P^1` is `2d-2 = 6`, so all six
roots of `C6` are simple critical points (no cancellation with `D`, since
`gcd(C6,D)=1`). Geometrically:

* critical points = `x(E[4] \ E[2])`: the 12 points `P` with `[2]P` a nonzero
  2-torsion point, paired by `+/-`, giving 6 `x`-values;
* critical values = roots of `x^3+ax+b`, i.e. `x(E[2]\{O})`: 3 values, each
  receiving two critical points (ramification index 2), so
  `C(phi(x)) = 0 mod C6(x)` for `C(x)=x^3+ax+b`;
* postcritical set = `{infty} u roots(x^3+ax+b) = x(E[2])`. Each critical value
  maps to `infty` (it is a root of `D`), and `infty` is fixed (unramified, local
  multiplier 4);
* therefore the postcritical set is exactly the 4-point set
  `{infty} u x(E[2]\{O}) = x(E[2])`; moreover
  `phi^{-1}(infty) = x(E[2]) = {infty} u {3 critical values}`, and
  `phi^{-1}` of the 3 critical values is the 6 critical points (each double).

For `E(F_p)` of odd prime order `n`, `E[2](F_p)={O}`, so the cubic is
irreducible over `F_p`; its roots (the critical values) lie in `F_{p^3}` (one
Frobenius orbit). `C6` has no linear factor over `F_p` (`[3,3]` or `[6]`
factorization in the fixtures), so critical points are in `F_{p^3}` or
`F_{p^6}`, never `F_p`. Hence **there is no rational finite/affine critical
point, no rational critical value, and no rational finite postcritical
point**; the only rational point in the postcritical set is `infty` itself,
which is fixed and postcritical (unramified, local multiplier 4).

### Periodic points, dynatomic polynomials, preperiodic trees

Because `x(A)=x(B)` iff `B=+/-A`, `x(P)` is fixed by `phi^m` iff
`[2^m]P = +/- P`, i.e.

```
periodic x(P) with period | m  <=>  P in E[2^m-1] union E[2^m+1]   (m >= 1),
```

with `P=O` (the fixed point `infty`) accounted separately. For `m>=1` there are
`((2^m-1)^2-1 + (2^m+1)^2-1)/2 = 4^m` finite fixed points of `phi^m`; with
`infty` this is `4^m+1 = deg(phi^m)+1`, the expected Lefschetz count. The finite
dynatomic polynomial

```
Phi_m(x) = prod_{d|m} F_d(x)^{mu(m/d)},   F_d = N_d - x D_d (deg 4^d),
```

has degree `nu(m) = sum_{d|m} mu(m/d) 4^d` = 4, 12, 60, 240 for `m=1..4`
(`Phi_1=F_1`, `Phi_2=F_2/F_1`, `Phi_3=F_3/F_1`, `Phi_4=F_4/F_2`). Its roots are
the finite points of exact period `m` (for `p>17`, `p` divides no `2^m+/-1` for
`m<=4`, so all `Phi_m` are squarefree). Explicitly, exact period 2 is
`x(E[5]\{O})` (12 points); exact period 3 combines `x(E[7]\{O})` (24) and
order-9 points in `E[9]` (36), total 60; exact period 4 combines `x(E[17])`
(144) and order-15 points (96), total 240.

Over `\bar F_p`, `E(\bar F_p) = union_r E(F_{p^r})` consists entirely of
torsion points, so **every** `x in P^1(\bar F_p)` is preperiodic. Writing
`ord(P)=2^a s` with `s` odd:

* `x(P)` is periodic iff `a=0` (P of odd order); periodic points = `x` of the
  prime-to-2 torsion `E[s]`, `s` odd;
* the preperiod (tail length) of `x(P)` is exactly `a = v_2(ord P)`;
  `[2^a]P` lies in `E[s]` (odd order, periodic);
* the preperiodic tree rooted at `infty` (the 2-power torsion `E[2^a]`) has
  exact levels `L_0=1` (`infty`), `L_1=3` (critical values, 2-torsion),
  `L_2=6` (critical points; each critical value has 2 double preimages),
  `L_a = 6*4^{a-2}` for `a>=2` (4 unramified preimages each), i.e.
  `L_0..L_4=1,3,6,24,96`, with cumulative
  `#x(E[2^a]) = (4^a+4)/2` (`a=1..4`: 4, 10, 34, 130; levels sum to 130);
* each odd-order periodic `x`-point has four unramified preimages: its cycle
  predecessor plus three off-cycle branches (for a half `Q_0` with
  `[2]Q_0=±P`, the four are `x(Q_0+T)` for `T in E[2]`); above those three
  off-cycle branches the tree continues 4-ary and unramified. Ramification
  occurs only over the three critical values, which are the level-1 points of
  the `infty` tree (their two double preimages are the six critical points);
  this structure is uniform and independent of the scalar defining a target.

### Specialization to prime-order `E(F_p)`

For `E(F_p)=<G>` of odd prime order `n`, put `n' = 2(p+1)-n = #E'(F_p)` for the
quadratic twist. Both `n` and `n'` are odd (no rational 2-torsion). Every
`x in P^1(F_p)` lies either in `X_E = x(E(F_p))` (size `(n+1)/2`, including
`infty`) or in `X_twist = x(E'(F_p))` (size `(n'+1)/2`, also containing
`infty` as identity). Doubling is bijective on both odd-order groups, so

* `phi` is a permutation of `P^1(F_p)`, preserving `X_E` and `X_twist`;
* **all `p+1` rational points are periodic already** (no rational preperiodic
  tails; the only rational point hitting `infty` is `infty` itself);
* `X_E^{fin} = {x([k]G): 1<=k<=n-1}/+/-` is identified with
  `(F_n^* \ {0}) / {+/-1}`; under this bijection `phi` acts by `k -> 2k mod n`.
  Let `L_E = min{m>=1: 2^m = +/-1 mod n}`. Then `H=<+/-2>` has size `2L_E`,
  the cycle of `x(G)` has length `L_E`, and all nonzero `X_E` points split into
  `C_E=(n-1)/(2L_E)` cycles of the same length `L_E`. For `k=1..n-1`, the
  scalar block of one cycle is the coset `kH` of size `2L_E`;
  therefore the orbit-cycle partition of scalars is exactly the multiplicative
  coset partition of `F_n^*` modulo `H`, equivalently the value
  `k^{(n-1)/C_E} mod n` (power-residue symbol, image size `C_E`).
* `[2]` is invertible on both `E(F_p)` and `E'(F_p)`: every rational `x` has a
  unique rational preimage under `phi`. For `x=x(Q) in F_p`, the quartic
  `N(X)-xD(X)` has exactly one simple root in `F_p`; the other three roots are
  `x(Q_0+T)` for the three nonzero 2-torsion points `T`, permuted transitively
  by Frobenius (cubic irreducible), so the splitting type is always `1+3`.
  Over `F_{p^3}` all four preimages become rational (`E[2]` is rational there).

### Does target orbit position leak scalar bits or halving branches?

Let `Q=[k]G`, `1<=k<=n-1`, and suppose one knows `x(Q)` and its dynamic
position. The exact conclusions are:

1. **No sign bit.** `x(Q)=x(-Q)`; x-only dynamics cannot distinguish `k` from
   `n-k`. All scalar features below are sign-invariant (`a=min(k,n-k)`).
2. **Period, distance-to-cycle, distance-to-postcritical carry no bits.** For
   every target `k`, period is `L_E` (constant), distance to cycle is 0, and
   the forward orbit of a finite target never meets `infty`, a critical value,
   or a critical point (the only rational point in the postcritical set is
   `infty` itself, and only `infty` hits it; distance is undefined/infinite for
   all finite targets `k`). Their mutual information with any scalar feature is
   exactly zero. Over extensions the target `Q` has odd order `n`, hence
   preperiod 0 and orbit contained in `F_p`.
3. **Cycle ID carries only a multiplicative quotient label.** `cycle ID(k)` is
   the coset `kH` in the quotient `F_n^*/H`. The coset itself has size
   `|H|=2L_E=(n-1)/C_E` (containing `L_E` x-pairs), while the quotient/label
   set `F_n^*/H` has size `C_E`. For uniform `k`, the exact MI of the cycle
   label itself with `k` is `log2(C_E)` bits (`x(Q)` itself already determines
   `k` up to sign), and the label is a deterministic function of the
   multiplicative power-residue symbol `k^{(n-1)/C_E} mod n`. It is
   information-theoretically correlated with any multiplicative character
   trivial on `H`; e.g. the quadratic character of `k mod n` when `n=1 mod 8`
   (`H` lies in the squares). The additive-feature rows (low bits, residues,
   quartiles, `modC`) are empirical finite-sample tests: they show no excess
   over same-structure controls in these fixtures (small positive MI biases
   only), which is not a proof of exact independence for all additive
   predicates (Section 2 tables).
4. **Phase on `G`'s cycle is rare and not a speedup.** `x(Q)` lies on `G`'s
   cycle iff `k in H`, fraction `|H|/(n-1)=1/C_E`. Then
   `x(Q)=phi^j(x(G))` gives `k = +/- 2^j mod n`, with `j in [0,L_E)`. Finding
   `j` by x-only BSGS on the cycle has numeric cost `~2 sqrt(L_E)` (counted as
   single-step phi evaluations) and `sqrt(L_E)` memory (`L_E ~ n/2` when
   `C_E=1`, hence `~sqrt(2n)` in the optimistic count, same `sqrt(n)` scale as
   generic BSGS/rho; Pollard rho is `~1.25 sqrt(n)` group operations, already
   better). **This numeric count is optimistic**: it treats a BSGS giant step
   as one phi evaluation. With only the single-step degree-4 map oracle, naive
   giant stepping costs `m` phi evaluations per giant jump and totals `~L_E`
   phi evaluations; in the Lattès setting, lifting `x(Q)` to a curve point and
   scalar-multiplying by `2^{+/-m} mod n` costs `O(log n)` group operations per
   giant step, so `~sqrt(L_E)` giant steps cost `O(sqrt(L_E) log n)` group
   operations (the audit's `~O(sqrt(L_E log n))` shorthand), still worse than
   `2 sqrt(L_E)` and still `sqrt(n)`-scale or worse. For `C_E>1` the shortcut
   fails on the other `1-1/C_E` fraction, so trying it first costs at least the
   optimistic `~2 sqrt(L_E)` on every target before generic fallback; even with
   that optimistic lower bound the expected cost
   `2 sqrt(L_E) + (1-1/C_E)*2 sqrt(n) > 2 sqrt(n)` in all `C_E>1` fixtures,
   and replacing `2 sqrt(L_E)` by the actual `O(sqrt(L_E) log n)` jump cost
   only makes it worse.
5. **Full cycle-table method is `>= sqrt(n log n)` up to constants in this
   model.** Precompute one scalar anchor per cycle (`C_E` scalar
   multiplications, `~1.5 C_E log2 n` group ops; anchor selection itself is
   not implemented), then walk at most `L_E` phi steps from `x(Q)` until an
   anchor is hit (the target's cycle contains its anchor) and recover
   `k=+/-c 2^j`. Cost `C_E*1.5 log2 n + L_E`, memory `C_E`. Since
   `C_E L_E=(n-1)/2`, by AM-GM even ignoring the `log n` factor
   `C_E + L_E >= 2 sqrt(C_E L_E) = sqrt(2(n-1)) > sqrt(n)`, and with the scalar
   multiplication cost the lower bound is `sqrt(2(n-1) log2 n)` to
   `sqrt(3(n-1) log2 n)`. This lower bound is for the stated scalar-anchor
   cost model, not a universal lower bound on arbitrary preprocessing. It
   cannot beat generic BSGS/rho asymptotically; in the fixtures the measured
   ratio to rho is `4.87..25.19`.
6. **No halving branch info beyond generic inverse iteration.** Over `F_p`
   the rational inverse of `phi` is unique (splitting type `1+3` for every
   rational point, explicitly verified for all `x in P^1(F_p)` by checking the
   unique rational root and irreducibility of the residual cubic), so the
   rational inverse-iteration "tree" is a single path. The four algebraic
   preimages differ by nonzero 2-torsion `T`; choosing a non-rational branch
   adds a 2-primary torsion component independent (by CRT
   `E[2^a n] = E[2^a] + E[n]`) of `k mod n`; preperiod/tree level records
   `v_2(ord P)` of the branch, not a bit of `k`. Over `F_{p^3}` the three
   non-rational branches are all rational and conjugate under Frobenius; the
   inverse quartic has the same factorization type for every target.

**Distinction from Idea 1 (halving tree / x-only inverse dynamics).** Idea 1
focussed on inverse iteration of `phi` and rational preimage choices/branch
pruning. Here we show that on ordinary odd prime-order curves there are no
rational branch choices at all: the rational inverse tree is a path, finite
critical values/postcritical points are non-rational (`infty` is rational,
fixed and postcritical), and the non-rational preperiodic trees are uniform
2-power torsion towers (each odd-order periodic point has one cycle
predecessor plus three unramified off-cycle branches continuing 4-ary;
ramification occurs only over the three critical values, the level-1 points of
the `infty` tree). They neither prune rational preimages nor encode scalar
bits. The only rational dynamic structure visible to a target is the cyclic
action of `2` on `F_n^*/{+/-1}`, i.e. x-only BSGS along at most one cycle,
plus the `log2 C_E`-bit multiplicative quotient label (the coset `kH` has size
`2L_E`, the quotient `F_n^*/H` has size `C_E`); both are already covered by
generic `sqrt(n)` inverse iteration/BSGS.

---

## 2. Exact toy experiments

Fixtures are eight existing prime-order curves `T101..T16001` (`p=101..16001`,
`n=107..16193`); all primality/nonsingularity/`[n]G=O` checks pass, and
`n' = 2(p+1)-n` is odd. The script also certifies `#E(F_p)=n` for each
fixture: `[n]G=O` with `n` prime and `[(n-1)/2]G!=O` gives `ord(G)=n`, so
`n | #E(F_p)`; the exact Hasse inequality `2n > p+1+2 sqrt(p)` gives
`#E(F_p) < 2n`, forcing `#E(F_p)=n`. Measurements in
`lattes_periodic_output.txt`:

| fixture | p | n | n' | L_E | C_E | 1/C_E | twist cycle lengths x count | critical C6 factor degs |
|---|---:|---:|---|---:|---:|---:|---|---|
| T101 | 101 | 107 | 97 | 53 | 1 | 1 | 24x2 | [3,3] |
| T211 | 211 | 227 | 197 | 113 | 1 | 1 | 98x1 | [6] |
| T1009 | 1009 | 1013 | 19*53 | 46 | 11 | 0.090909 | 9x1, 26x1, 468x1 | [3,3] |
| T2003 | 2003 | 2039 | 11*179 | 1019 | 1 | 1 | 5x1, 89x1, 445x2 | [6] |
| T3001 | 3001 | 3019 | 3*5*199 | 1509 | 1 | 1 | 1x1, 2x1, 4x1, 99x1, 198x1, 396x3 | [3,3] |
| T4001 | 4001 | 3917 | 61*67 | 1958 | 1 | 1 | 30x1, 33x1, 660x3 | [3,3] |
| T8009 | 8009 | 7963 | 7*1151 | 1327 | 3 | 0.333333 | 3x1, 575x1, 1725x2 | [3,3] |
| T16001 | 16001 | 16193 | 97*163 | 2024 | 4 | 0.250000 | 24x2, 81x1, 1296x6 | [3,3] |

Exact checks performed for every fixture:

* `phi(x([k]G))=x([2k]G)` for all `k`; `phi` is a permutation of `P^1(F_p)`
  preserving `X_E` and `X_twist`; cycle reconstruction by actual iteration equals
  the predicted `X_E` cycles (1 fixed `infty` + `C_E` cycles of length `L_E`)
  and actual `X_twist` cycles are recorded;
* cycle partition of scalars equals cosets of `H=<+/-2>` in `F_n^*` (exact set
  equality for every block) and equals the fibers of
  `a -> a^((n-1)/C_E) mod n` (exact partition equality);
* critical values = irreducible cubic `[3]`; critical sextic `C6` squarefree,
  `gcd(C6,D)=1`, no linear factor, and `C(phi(x)) = 0 mod C6` symbolically;
  postcritical relations checked (`infty` is rational, fixed and postcritical;
  no rational finite critical value/point or finite postcritical point);
* inverse quartic `N(X)-x D(X)` explicitly checked for every finite
  `x in F_p`: unique rational root from the inverse permutation, simple, and
  residual cubic `q` satisfies `gcd(q, X^p-X)=1` (no rational root, hence
  irreducible); at `x=infty` the preimages are `{infty}` plus the irreducible
  cubic, so the splitting is `1+3` for every `x in P^1(F_p)`; also
  `gcd(Nphi,cubic)=1`;
* all `P^1(F_p)` points periodic; preperiod histogram `{0:p+1}`; basin of
  `infty` size 1; for all targets period `L_E`, distance to cycle 0, no hit of
  `infty`/critical set; on `G`'s cycle every phase `j=0..L_E-1` occurs once and
  `a = +/-2^j mod n`;
* `Phi_1..Phi_4` degrees 4, 12, 60, 240; factor degrees over `F_p`:

| fixture | Phi_1 | Phi_2 | Phi_3 | Phi_4 |
|---|---|---|---|---|
| T101 | [4x1] | [2x6] | [12x3, 24x1] | [8x12, 18x8] |
| T211 | [2x2] | [2x6] | [3x8, 6x6] | [2x48, 48x3] |
| T1009 | [2x2] | [6x2] | [4x6, 6x6] | [2x4, 6x16, 8x1, 16x8] |
| T2003 | [4x1] | [4x3] | [2x12, 12x3] | [2x4, 4x24, 8x1, 16x8] |
| T3001 | [1x1, 3x1] | [1x2, 5x2] | [3x3, 9x3, 24x1] | [1x4, 3x4, 5x4, 8x18, 15x4] |
| T4001 | [4x1] | [2x6] | [12x5] | [8x12, 16x9] |
| T8009 | [4x1] | [6x2] | [1x3, 7x3, 12x3] | [2x4, 4x2, 8x16, 24x4] |
| T16001 | [4x1] | [3x4] | [3x2, 6x3, 12x3] | [4x2, 24x4, 68x2] |

  Linear factor counts of `Phi_m` equal the number of rational points of exact
  period `m` read from the actual cycles (all zero except T3001: 1, 2, 0, 4
  from twist `3*5*199` torsion; T8009: 0, 0, 3, 0 from twist 7-torsion). This
  verifies both the dynatomic factorization and the cycle/torsion dictionary.

### Target orbit-position correlation tests and controls

For `C_E>1` fixtures (`N=(n-1)/2` x-pairs, cycle labels `C_E` blocks of
`L_E` x-pairs), we compute empirical mutual information (bits) between the real
cycle ID and sign-invariant scalar features of `a=min(k,n-k)`: `lowbit`,
`mod3`, `mod5`, `quartile`, `modC`, quadratic character `QR(a)` when `n=1 mod
4`, and `powcoset(a)=a^((n-1)/C_E) mod n`. Controls are `R` random partitions
of the same `N` x-pairs into `C_E` blocks of size `L_E` (same cycle structure
as `phi`), plus a planted partition `cycleID=(a-1) mod C_E`. Full per-feature
rows are in the output; key results:

| fixture | C_E | R | control `powcoset` mean+/-sd | real `powcoset` MI | planted `modC` MI | QR real vs control | additive features |
|---|---:|---:|---|---:|---:|---|---|
| T1009 | 11 | 200 | 0.1531+/-0.0202 | 3.4594 = log2 11 | 3.4594 = log2 11 | real 0.0000 vs 0.0145+/-0.0069 (exact balance) | all `p_emp>=0.09`, z in [-1.49,1.39] |
| T8009 | 3 | 200 | 0.0008+/-0.0005 | 1.5850 = log2 3 | 1.5850 = log2 3 | n=3 mod 4: not sign-invariant | all `p_emp>=0.54`, z in [-0.93,-0.26] |
| T16001 | 4 | 100 | 0.0009+/-0.0004 | 2.0000 = log2 4 | 2.0000 = log2 4 | real 1.0000 vs 0.0003+/-0.0002 (z=4338, p=0.010) | all `p_emp>=0.49`, z in [-1.04,-0.14] |

For the other five fixtures `C_E=1`: cycle ID is constant, so its MI with any
scalar feature is exactly 0; all targets lie on `G`'s single cycle
(`1/C_E=1.000000`). The planted control and the algebraic `powcoset` feature
both return exactly `log2(C_E)` bits while random same-structure partitions
stay at the finite-sample null, validating estimator sensitivity. `QR` is
exactly 1 bit at T16001 because `n=1 mod 8` places both `-1` and `2` in the
squares, so `H=<+/-2>` lies inside the squares and `QR` is a nontrivial
character on the 4-element quotient (the expected multiplicative-character leak
of the coset label); at T1009 `QR(2)=-1` mixes signs inside every coset so
every block is exactly balanced and real MI is 0. The additive-feature rows
(low bits, residues, quartiles, `modC`) are empirical finite-sample tests: in
all fixtures their MI values (small positive finite-sample biases) stay within
the same-structure random-partition control tail, i.e. no additive-feature
excess beyond these controls; this is not a claim of exact
information-theoretic zero MI for every additive predicate. For uniform `k`,
cycle ID alone has exact MI `log2(C_E)` with `k`; `x(Q)` already determines `k`
up to sign.

### Cost accounting (diagnostic; O(p+n) done only to obtain ground truth)

`sqrt(n)`/BSGS/rho columns are operation scales. `phasePhi=~2sqrt(L_E)` is an
**optimistic lower bound** (the numeric table column): it counts a BSGS giant
jump as one phi evaluation. With only the single-step map oracle, naive giant
stepping costs `m` phi evaluations per jump and `~L_E` in total; in the Lattès
setting, lifting `x(Q)` to a curve point and scalar-multiplying by
`2^{+/-m} mod n` costs `O(log n)` group operations per giant step, so
`~sqrt(L_E)` giant steps cost `~sqrt(L_E)*log2(n)` group operations
(`O(sqrt(L_E) log n)`, the audit's `~O(sqrt(L_E log n))` shorthand), still
worse than `2 sqrt(L_E)` and `sqrt(n)`-scale or worse. The x-only phase
succeeds only on fraction `1/C_E` when `C_E>1` (for `C_E=1` it is the
single-cycle x-only BSGS and even its optimistic count already exceeds rho by
~1.12x; the actual jump cost is worse).
`cycTab=C_E*1.5*log2(n)+L_E` is precompute + worst-case walk for one scalar
anchor per cycle; anchor selection itself is not implemented, and the
`sqrt(n log n)` lower bound is for this stated scalar-multiplication cost
model, not a universal lower bound on arbitrary preprocessing.

| fixture | sqrt(n) | rho ~1.253sqrt(n) | phasePhi | cycTab | cycTab/rho | crit factor |
|---|---:|---:|---:|---:|---:|---|
| T101 | 10.34 | 12.96 | 14.56 | 63.11 | 4.87 | [3,3] |
| T211 | 15.07 | 18.88 | 21.26 | 124.74 | 6.61 | [6] |
| T1009 | 31.83 | 39.89 | 13.56 | 210.74 | 5.28 | [3,3] |
| T2003 | 45.16 | 56.59 | 63.84 | 1035.49 | 18.30 | [6] |
| T3001 | 54.95 | 68.86 | 77.69 | 1526.34 | 22.17 | [3,3] |
| T4001 | 62.59 | 78.44 | 88.50 | 1975.90 | 25.19 | [3,3] |
| T8009 | 89.24 | 111.84 | 72.86 | 1385.32 | 12.39 | [3,3] |
| T16001 | 127.25 | 159.49 | 89.98 | 2107.90 | 13.22 | [3,3] |

The script uses fixed seeds and is content-deterministic (all non-runtime
lines reproduce exactly); wall-clock runtime is not deterministic. The original
saved run reported `36.850 s`; reruns on this machine reported different wall
times (the regenerated `lattes_periodic_output.txt` records its own
`TOTAL RUNTIME`). The `O(p)`/`O(n)` ground-truth enumeration and `Phi_m`
factorization are diagnostic preprocessing, not an attack. No timing below
`sqrt(n)` was found or claimed.

---

## 3. Stopping rule, scope, and non-claims

* **Stopped:** target orbit position relative to periodic/preperiodic/critical
  dynamics gives no scalar-bit leak beyond the multiplicative coset label
  `kH` in `F_n^*/H` (exact MI `log2 C_E` for uniform `k`; additive-feature
  rows show only finite-sample null behavior in these tests) and no algorithm
  cheaper than generic `sqrt(n)` BSGS/rho; rational halving is unique so there
  is no branch-pruning gain over x-only inverse iteration.
* **Finite scope:** exact verification on eight prime-order curves with odd
  `n`, `p=101..16001`. The proof statements apply to any odd prime-order
  `E(F_p)` with `p>3`; curves with rational 2-torsion/even order, extension-field
  targets, or non-Lattès/non-doubling isogenies were not tested. Only algebraic
  dynamics is used; coordinate-arithmetic predicates unrelated to orbit position
  are outside this idea.
* **Non-claims:** no `O(n^(1/3))`, sub-`sqrt(n)`, or ECDLP break is claimed; the
  output is a known-label diagnostic and a negative structural result for
  Idea 13.

## Audit corrections applied (`LATTES_PERIODIC_AUDIT.md`; `LATTES_PERIODIC_FIX_NOTE.md`)

The independent audit supports the stopping verdict and found no
`O(n^(1/3))`/ECDLP claim. Corrections applied in this revision:

- **Tree counts:** `#x(E[2^a])=(4^a+4)/2` for `a=1..4` is `4,10,34,130` (exact
  levels `L_0..L_4=1,3,6,24,96`, summing to 130); corrected in option, script
  and regenerated output, and now computed/asserted by the script.
- **Postcritical wording:** `infty` is rational, fixed and postcritical
  (unramified, local multiplier 4); there is no rational finite/affine
  critical point, critical value, or finite postcritical point.
- **Coset wording:** `kH` has size `|H|=2L_E=(n-1)/C_E` (containing `L_E`
  x-pairs); the quotient `F_n^*/H` has size `C_E` (label entropy `log2(C_E)`).
- **Phase-BSGS cost:** numeric `phasePhi=~2sqrt(L_E)` is an optimistic lower
  bound (a giant jump is not one phi evaluation); naive jumping costs `L_E`,
  and lift+scalar multiplication at `O(log n)` per giant step gives
  `~sqrt(L_E)*log2(n)` group ops (`O(sqrt(L_E) log n)`, audit shorthand
  `~O(sqrt(L_E log n))`); verdict unchanged/worse.
- **Minor items:** explicit per-target inverse-quartic `1+3` checks, stronger
  `gcd(Nphi,cubic)=1`, Hasse order certification, precise 4-ary tree wording,
  empirical-only additive-feature wording, non-deterministic wall-clock
  wording, and cycle-table anchor-selection/model-specific lower-bound caveats.

The stopping verdict, finite scope, and non-claims (no `O(n^(1/3))`,
sub-`sqrt(n)`, or ECDLP claim) are unchanged.

## Audit note (`LATTES_PERIODIC_FIX_AUDIT.md`, fix adequate; minor preperiodic wording patched)

Verified C1-C5 fixes applied; rerun360 lines normalized diff0/360,33.029s vs33.042;
numeric MI/control/factorization/cycle/cost ratios4.868..25.190 unchanged; stop/no
claim. Remaining minor: "No finite preperiodic point rational" literally false
since periodic finite points are preperiodic; patched script/output to "finite
strictly-preperiodic/non-periodic postcritical point" and note optional
O(sqrt(L_E log n)) vs O(sqrt(L_E) log n) wording not shorthand; raw Sec249
superseded by Sec276.
