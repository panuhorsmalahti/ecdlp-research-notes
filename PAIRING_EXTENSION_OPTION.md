# Pairing / extension-field compression option for prime-order E/F_p

Code: `pairing_extension_toy.py` - output: `pairing_extension_output.txt`

**Verdict (short):** negative for generic prime-field curves. Non-rational
pairing/torsion techniques cannot be compressed below the full field
`F_{p^k}` (`k = ord_n(p)`) in any way that yields a DLP inversion or a
sub-rho algorithm. Any nontrivial Weil or reduced Tate pairing involving the
rational generator `G` produces a primitive `n`-th root of unity whose minimal
polynomial over `F_p` has degree **exactly `k`**; for `k>1` an independent
`n`-torsion point is defined only over `F_{p^k}` (the `k=1` unipotent
exception needs `F_{p^n}` for Weil and already has a rational Tate pairing
over `F_p`), and a primitive `n`-th root of unity generates `F_{p^k}` over
`F_p`. This is exact, not heuristic. For generic
prime-order curves `k` is large (often comparable to `n`), so constructing or
even storing one element of `F_{p^k}` costs `Omega(k log p)` bits, which is
galactic relative to `sqrt(n)`. Small `k` (2, 3, 4, 6, ...) exists only on
special families and is exactly the classical MOV/Frey-Ruck-attacked regime;
the toy below constructs such small-`k` prime-order curves and verifies the
pairing reduction and all controls explicitly. No practical non-Bernstein
`O(n^(1/3))` ECDLP results.

---

## 1. Setting, exact torsion structure and field of definition

Let `E/F_p` be an elliptic curve over a prime field `p > 5`, with
`#E(F_p) = n` prime (main case; cofactor `#E = h n` is discussed below), and
`n != p` (anomalous `n=p` is separate). Let `t = p + 1 - n` be the trace
(`|t| <= 2 sqrt(p)`) and `pi` the `p`-power Frobenius. `E` is ordinary in this
case. Let `k = ord_n(p)` be the multiplicative order of `p` modulo `n` (so
`k | n - 1` and `n | p^k - 1`).

Because `n != p` and `n | #E(F_p)`, the `n`-torsion is etale:

```
E[n] ~= (Z/n)^2,     charpoly(pi | E[n]) = X^2 - tX + p = (X - 1)(X - p) mod n
```

since `p + 1 - t = n == 0 mod n`. There are two cases.

### 1.1 Generic semisimple case `k > 1` (`p != 1 mod n`)

The eigenvalues `1` and `p` are distinct modulo `n`, so `pi` is diagonalizable
on `E[n]`:

```
E_1 = ker(pi - 1) = E(F_p)[n] = <G>          (order n, eigenvalue 1)
H   = ker(pi - p) = eigenvalue-p eigenspace  (order n, eigenvalue p)
E[n] = <G>  (+)  H.
```

For a point `P = aG + bT` with `T` a nonzero element of `H`,
`pi^d(P) = aG + b p^d T`. Therefore

```
pi^d(P) = P   <=>   b = 0  or  p^d == 1 mod n   <=>   b = 0  or  k | d.
```

Consequences (exact, for `k > 1`):

1. **Every point outside `E(F_p)` has field of definition exactly `F_{p^k}`.**
   In particular every nonzero `T in H`, and every independent `n`-torsion
   point, satisfies `[F_p(x(T), y(T)) : F_p] = k`. No single independent
   `n`-torsion point lies in any proper subextension.
2. **For `d` with `k` not dividing `d`, `E(F_{p^d})[n] = <G>`.** There is no
   new `n`-torsion in a proper subfield `F_{p^d}`, and `|E(F_{p^d})[n]| = n`,
   not `n^2`.
3. `|E(F_{p^k})[n]| = n^2` (full `n`-torsion), and the smallest extension
   containing full `E[n]` is `F_{p^k}`.
4. **Trace-zero subgroup.** Let `Tr = 1 + pi + ... + pi^{k-1}`. On `G`,
   `Tr(G) = kG != 0` because `0 < k | n - 1` and `n` is prime; on `H`,
   `Tr(T) = (1 + p + ... + p^{k-1})T = 0` because
   `(p^k - 1)/(p - 1) == 0 mod n` (`p - 1` invertible mod `n`). Hence
   `H = ker(Tr)` and `E(F_{p^k})[n] = <G> (+) H`. `H` is cyclic order `n`.
5. **Coordinates of `H`-points.** If `k` is even, then `p^{k/2} == -1 mod n`
   (the unique order-2 element of `(Z/n)^*`), so `pi^{k/2}(T) = -T`; hence
   `x(T) in F_{p^{k/2}}` and `y(T)^2 in F_{p^{k/2}}` with `y(T)` in the
   quadratic extension `F_{p^k}`. Thus `[F_p(x(T)) : F_p] = k/2` for even
   `k`, and `= k` for odd `k` (checked exhaustively in the toy). This is only
   a factor-2 compression of the `x`-coordinate; the point and any nontrivial
   pairing value still require degree `k`.

### 1.2 Exception `k = 1` (`p == 1 mod n`)

The eigenvalues collide: `charpoly = (X - 1)^2 mod n`, and `pi - 1` may be
nonzero nilpotent `N` with `N^2 = 0` rather than zero. For `#E(F_p)=n` prime,
`E(F_p)[n] = <G>` has only `n` elements, so `pi != 1` on `E[n]`; hence
`pi = I + N` with `N != 0` and `pi^d = I + dN`. Then `E[n]` is **not** rational
over `F_p` even though `mu_n subset F_p^*`; full `E[n]` first becomes rational
over `F_{p^n}` (degree `n`, not `k=1`). Example: `p=7, n=3, #E=3`.

For `p > 16` and `#E(F_p)=n` prime this case cannot occur: `n | p-1` gives
`t = p+1-n == 2 mod n`, while `|t| <= 2 sqrt(p) < n`, so `t=2` and
`n = p-1` is even, contradiction. Similarly `k=2` is impossible for `p > 5`
for prime order: `n | p+1` gives `t == 0 mod n` and `|t| < n`, so `t=0` and
`n=p+1` is even. The only tiny prime-order exceptions are `(p,n,k)` =
`(5,3,2)`, `(13,7,2)`, `(7,3,1)`, etc.; the small fixtures below start at
`p=11, n=7, k=3` (and `p=13, n=7, k=2` as a smallest boundary check).
For `p > 16`, prime-order prime-field curves have `k >= 3`.

For a left-over `k=1` unipotent curve, the full `n`-torsion (needed for the
Weil pairing) needs `F_{p^n}`, but the **reduced Tate pairing over `F_p` is
still available and nontrivial**: since `n | p-1`, `mu_n subset F_p^*`, and
`t_n: E(F_p)[n] x E(F_p)/nE(F_p) -> mu_n` is a perfect bilinear pairing
between two groups of order `n` (for `#E(F_p)=n` prime, `E(F_p)[n]=<G>` and
`|E(F_p)/nE(F_p)| = |E(F_p)[n]| = n`, with both kernels trivial). It needs
only the one rational torsion point `G`, not full `E[n]`. This is exactly the
classical `k=1` MOV case, with target field `F_p` (degree 1) and DLP in
`F_p^*`; for `#E(F_p)=n` prime it occurs only at tiny `p` (`p=7,n=3`), and
with cofactor it includes the special trace-2 family `#E=p-1=h n` with
`n | p-1`. So the general statement "the pairing field has degree `k`" still
holds at `k=1`, only the Weil-versus-Tate torsion requirement differs. For all
non-tiny prime-order curves `k = ord_n(p) >= 3`.

### 1.3 Cofactor and anomalous notes

- **Cofactor `#E(F_p) = h n`** with `n` a large prime (the practical ECDLP
  setting): if `n` does not divide `h` and `p != 1 mod n`, the same
  eigen-decomposition holds on `E[n]`; `E(F_p)[n] = <G>` is cyclic of order
  `n` and the field-degree statements apply verbatim (`n` is prime, so any
  point outside `<G>` in `E[n]` has nonzero `H`-component). Small-`h` curves
  used in practice are generated with `p != 1 mod n` and large `k`.
- **Anomalous `#E(F_p) = p` (`t=1, n=p`):** `E[p](\bar F_p) ~= Z/p` for
  ordinary `E`, so there is no full `E[p]` and no `mu_p` in characteristic `p`;
  pairings do not apply. This is the separate known Smart/SSSA `p`-adic attack
  (`RESEARCH_LOG.md` section 59), excluded from the generic target.
- **Supersingular / trace 0:** `#E(F_p) = p+1`; a prime subgroup `n | p+1`
  gives `p == -1 mod n`, so `k=2` (small special curve, MOV/FR and distortion
  maps over `F_{p^2}` apply). `#E(F_p)=p+1` itself is even for odd `p`, so it
  is not prime-order; only its prime subgroup with cofactor is relevant.

---

## 2. Pairings: exact requirements and why compression fails

Fix `G` generating `E(F_p)` and let `T != 0` be in `H` (independent of `G`).

### 2.1 Weil pairing

`e_n : E[n] x E[n] -> mu_n` is perfect, alternating and bilinear. On the
cyclic group `E(F_p) = <G>`, `e_n(aG, bG) = e_n(G,G)^{ab} = 1`: the rational
restriction is trivial. Any nontrivial pairing must use an independent point
`T`, necessarily over `F_{p^k}`. Then

```
e_n(G, T) = zeta,     ord(zeta) = n,
e_n([x]G, T) = zeta^x,   e_n(T, G) = zeta^{-1}.
```

Since `zeta` is a primitive `n`-th root of unity, `zeta in F_{p^d}^*` iff
`n | p^d - 1` iff `k | d`. Hence:

```
F_p(zeta) = F_{p^k},    [F_p(zeta) : F_p] = k,
```

and the minimal polynomial of `zeta` over `F_p` has degree exactly `k` (its
Frobenius conjugates are `zeta, zeta^p, ..., zeta^{p^{k-1}}`). The **output
of any nontrivial pairing with `G` is a primitive root whose exact field
representation has dimension `k` over `F_p`**. Computing `e_n` by Miller needs
`f_{n,G}(T)` and `f_{n,T}(G)`, i.e. arithmetic and point representations in
`F_{p^k}`.

### 2.2 Reduced Tate pairing (and ate/optimal ate)

For `q = p^d` with `n | q-1` (equivalently `k | d`), the reduced Tate pairing
is

```
t_n : E(F_q)[n] x E(F_q)/nE(F_q) -> F_q^* / (F_q^*)^n  ~=  mu_n.
```

- **Proper subfields `d < k`:** `gcd(n, p^d - 1) = 1`, so the target quotient
  `F_{p^d}^*/(F_{p^d}^*)^n` is the trivial group, and
  `E(F_{p^d})[n] = <G>`. Thus the reduced Tate pairing is trivial on all
  points defined over every proper subfield. No small-degree Tate pairing
  exists.
- **At `d = k`:** `F_{p^k}^*` contains `mu_n`; with `T in H`,

```
t_n(G, T) = zeta'  (primitive n-th root, [F_p(zeta'):F_p] = k),
t_n(G, aG + bT) = (zeta')^b,
t_n([x]G, T) = (zeta')^x.
```

The Tate pairing needs only one rational `n`-torsion point (`G`) and a second
argument `Q in E(F_{p^k})/nE(F_{p^k})` (which need not be `n`-torsion; a
random point of `E(F_{p^k})` with nonzero `H`-component works, since
`E(F_{p^k})` itself only exists as a degree-`k` object). It still requires
`F_{p^k}`. In the toy `zeta' = zeta^{c}` for a unit `c mod n`
(`c = 4, 6, 25, 23, 169` for the five fixtures; the exponent depends on
normalizations and is always coprime to `n` because both are primitive).
Ate/optimal-ate pairings shorten the Miller loop (using the trace/Frobenius
eigenvalue) but still operate in `F_{p^k}` and output `mu_n subset F_{p^k}`;
they do not reduce the field degree.

### 2.3 Rational evaluations, trace/norm, and "implicit algebraic points"

- **Rational Miller values.** For `Q in E(F_p)`, `f_{n,G}(Q) in F_p^*`. Since
  `(p^k - 1)/n = (p - 1) * ((p^k - 1)/(n(p - 1)))` and
  `n | (p^k - 1)/(p - 1)`, raising any `F_p^*` element to `(p^k-1)/n` gives
  `1`. So the reduced pairing is trivial on rational `Q`, and unreduced
  rational Miller values are not multiplicative characters; this was already
  tested empirically in `RESEARCH_LOG.md` section 61. More generally no
  nontrivial homomorphism `E(F_p) = Z/n -> F_{p^d}^*` exists for `d < k`
  because `gcd(n, p^d - 1)=1`.
- **Norm and trace to `F_p`.** `Norm_{F_{p^k}/F_p}(zeta) =
  zeta^{(p^k-1)/(p-1)} = 1` for every `zeta in mu_n` (the exponent is
  divisible by `n`), so the norm loses all pairing information. The field
  trace `Tr(zeta^x) in F_p` can distinguish values, but it is additive, not a
  homomorphism, and evaluating it still requires constructing/computing
  `zeta^x` in `F_{p^k}` (its values are Gaussian periods in the full cyclotomic
  field). It gives no group-homomorphic DLP reduction and no cheap shortcut.
- **Implicit representation.** An arbitrary element of `F_{p^k}` needs `k`
  coordinates over `F_p`; a quotient presentation `F_p[z]/(h(z))` with
  irreducible `h` of degree `k` stores `k` coefficients, and a primitive
  `n`-th root `zeta` has minimal polynomial exactly degree `k`
  (`Phi_n` has degree `n-1 ~ p` and factors over `F_p` into `(n-1)/k`
  irreducibles of degree `k`). Exact arithmetic in such a quotient costs at
  least `Omega(k)` base-field operations per multiplication for generic
  elements (schoolbook `k^2`, Karatsuba `k^1.585`, FFT-type `O(k log k)`), and
  `Omega(k log p)` bits of storage. There is no short implicit representation
  of `zeta` for generic `k`. The only coordinate saving found is the factor-2
  `x(T) in F_{p^{k/2}}` for even `k` (section 1.1(5)); `y(T)` and `zeta` still
  have degree `k`.

### 2.4 Frobenius eigenspace / trace-zero subgroup, distortion maps, compressed maps

- **`H = ker(pi - p) = ker(Tr)`** is the natural second torsion subgroup.
  Finding a point `T in H` is easy once `F_{p^k}` exists: take a random point
  `R in E(F_{p^k})`, multiply by the `n^2`-cofactor, and project by
  `(pi - 1)/(p - 1)` (all operations in `E(F_{p^k})`). The toy does exactly
  this. It does not avoid `F_{p^k}`.
- **Distortion maps.** Suppose a map/endomorphism `psi` computable without
  `F_{p^k}` sends `G` to an independent `n`-torsion point. Then `psi(G)` is a
  point of `E[n] \ <G>`, which by section 1.1 is defined only over `F_{p^k}`;
  if `psi` is defined over `F_{p^d}`, then `d >= k`. An `F_p`-rational
  endomorphism commutes with `pi`, hence preserves the eigenspaces
  `<G>` and `H`, so it maps `G` into `<G>` (this includes ordinary CM
  endomorphisms, which act on `E(F_p)` as known scalars; GLV gives only a
  constant factor). Supersingular/CM distortion maps (e.g. `(x,y) -> (-x,iy)`
  over `F_{p^2}`, or `j=0,1728` special maps) exist only because those curves
  have `k in {2,3,4,6}` small; they are special small-`k` curves, not a
  generic compression. No generic distortion map exists without `F_{p^k}`.
- **Compressed pairings.** Output compression (Scott et al.) computes in
  `F_{p^k}` and shortens the encoding (often by a trace-like map to a
  subfield of index 2 for even `k`, or a single `F_p` element). It is a
  bandwidth trick for pairing-based protocols, not a reduction of the field
  needed for arithmetic, and the compressed value is not a multiplicative
  homomorphism to `F_p^*`; the primitive element `zeta` still has minimal
  polynomial degree `k`. For generic `k ~ n`, it only halves an astronomical
  degree.

---

## 3. Cost model

Let `B = log_2 p ~ log_2 n` (so `n ~ 2^B`), and `k = ord_n(p) | (n-1)`,
`1 <= k <= n-1`.

### 3.1 Mandatory costs for any nontrivial pairing

| Item | Cost | Generic `k ~ n` |
|---|---|---|
| field degree | `k` | `~ n` |
| one `F_{p^k}` element | `k log p = k B` bits | `~ n log n` bits `~ 2^{B} B` |
| irreducible `h` of degree `k` | `k log p` bits; finding `poly(k,B)` field ops | exponential in `B` |
| field multiplication `M(k)` | `Omega(k)` base ops (FFT `O(k log k)`, schoolbook `k^2`) | `>= Omega(n)` base ops |
| Miller loop | `O(log n)` field mults (Weil 2 loops; Tate 1) | `~ n log n` base ops at best |
| final exponentiation (Tate) | `O(log(p^k)) = O(k log p)` field mults | `~ k^2 log k log p ~ n^2 polylog` base ops |
| storage of one field element / T | `Omega(k log p)` bits | `~ n log n` bits |
| preprocessing reusable? | field, `h`, `T` precomputed once, size `Omega(k)` | cannot even store once |

Per-target DLP after reduction: generic rho in `mu_n` costs `sqrt(n)`
operations in `F_{p^k}`, each operation costing `M(k)` (or at least `Omega(k)`)
base operations; NFS/index calculus in `F_{p^k}^*` costs
`L_{p^k}(1/3) = exp(O((k log p)^{1/3}(log(k log p))^{2/3}))` (heuristic).
Neither is `O(n^{1/3})` for generic `k ~ n`.

### 3.2 MOV/FR regimes

- **Small fixed `k` (special curves).** `p^k` has `k B` bits; for fixed `k`
  and `p -> infinity`, NFS in `F_{p^k}^*` has cost
  `exp(O((k log p)^{1/3}(log log p)^{2/3}))`, which is subexponential in
  `log p` and asymptotically much smaller than `sqrt(n) ~ p^{1/2}` and even
  `p^{1/3}`. This is the classical MOV/Frey-Ruck attack: small embedding
  degree is fatal for large `p` and is explicitly avoided in curve generation.
  It is a family-specific attack, not a generic prime-field mechanism.
- **Moderately small `k`.** The rough crossover where `L_{p^k}(1/3)` competes
  with `sqrt(n)` is `k ~ (log n)^2 / polylog(log n)` (heuristic, constants
  ignored); for `k` below this, index calculus in `F_{p^k}` can beat rho.
  Such curves are rare/special. Toy `p<500` statistics: among 845 prime-order
  traces, only 15 (1.8%) have `k <= 4`, 27 (3.2%) have `k <= 6`, 44 (5.2%)
  have `k <= 8`; median `k = 126`, max `522`. `k=1,2` occur only at tiny
  `p <= 13`.
- **Generic random prime-order curves `k ~ n` (or a large divisor of `n-1`).**
  `log2(p^k) ~ k log2 p ~ n log n`. At 256-bit `n ~ 2^256`, one element of
  `F_{p^k}` has about `2^256 * 256 = 2^264` bits (`2^261` bytes), versus
  `2^128` group operations for rho. Field construction and even one field
  multiplication are already exponential in the security parameter `B`.
  NFS cost exponent `(k log p)^{1/3} polylog ~ (n log n)^{1/3} polylog`, so
  its cost is `exp(O(n^{1/3} polylog))`, far above `sqrt(n) = exp(O(log n))`
  and above `n^{1/3} = exp(O(log n))` as well. This is galactic, not merely
  impractical. The six generic fixtures of `RESEARCH_LOG.md` section 61 have
  `k = 23..3916` for `p=101..4001`; even the unusually small `k=23`
  (`p=1009`, `n=1013`) gives `log2(p^k) = 229.5` bits versus
  `log2(sqrt(n)) = 5.0`; the `p=4001` curve has `k=3916`,
  `log2(p^k) = 46859.4` bits versus `6.0` bits for rho.

Preprocessing/per-target/memory conclusion: precomputing `F_{p^k}`, an
irreducible polynomial, and `T` costs `Omega(k)` field elements and is
per-curve; it cannot reduce `k`. Per target one Miller evaluation
(`O(log n)` field mults, more with final exponentiation) plus a DLP in
`F_{p^k}^*` is needed. Multi-target/multi-user reuse does not change the field
degree or storage `Omega(k log p)`. No route gives total
`O(n^{1/3+o(1)})` on generic prime-field curves.

---

## 4. Explicit small-`k` toy and controls

`pairing_extension_toy.py` implements exact polynomial arithmetic in
`F_{p^k} = F_p[z]/(f)`, elliptic-curve arithmetic over `F_{p^k}`, Miller's
algorithm, Weil pairing, reduced Tate pairing, Frobenius maps, exhaustive
`E[n]` enumeration, and the generic-curve cost table. Runtime (script
self-report) is ~10.5 s; all assertions pass.

Fixtures (deliberately tiny/special small `k`, chosen `#E(F_p)=n` prime):

| fixture | `p` | `n` | trace `t` | `k` | curve `y^2=x^3+ax+b` | `G` | `#E(F_{p^k})` | `x(T)` degree |
|---|---:|---:|---:|---:|---|---|---|---:|
| K2 | 13 | 7 | 7 | 2 | `a=0,b=6` | `(2,1)` | `147 = 7^2 * 3` | 1 |
| K3 | 47 | 37 | 11 | 3 | `a=1,b=43` | `(2,10)` | `104044 = 37^2 * 76` | 3 |
| K4 | 43 | 37 | 7 | 4 | `a=1,b=5` | `(2,12)` | `3421131 = 37^2 * 2499` | 2 |
| K6 | 37 | 31 | 7 | 6 | `a=2,b=8` | `(1,14)` | `2565639360 = 31^2 * 2669760` | 3 |
| K4b | 211 | 197 | 15 | 4 | `a=1,b=148` | `(0,88)` | `1982169675 = 197^2 * 51075` | 2 |

Irreducible polynomials and pairing values: see `pairing_extension_output.txt`
(e.g. K4b `f = z^4 + z + 1`, `e_n(G,T) = (149,90,9,13)`,
`t_n(G,T) = (146,145,88,176)`; K2 `f = z^2+2`, `e_n(G,T) = (4,5)`).

### 4.1 Verified checks (all fixtures)

1. **Setup:** `p,n` prime, direct point count `#E(F_p)=n`, Hasse bound,
   `G` order `n`, `k = ord_n(p)` recomputed, `n^2 | #E(F_{p^k})` with
   `v_n(#E)=2` and independent `T` found by random-point cofactor extraction
   plus projection onto `H = ker(pi-p)`.
2. **Torsion field degree:** exhaustive enumeration of all `n^2` points
   `aG+bT` (largest `197^2 = 38809`): no point with `b != 0` is fixed by
   `pi^d` for any `d < k`; all independent points have field of definition
   `F_{p^k}`; fixed subgroup for `pi^d, d<k` is exactly `<G>` of size `n`.
   `pi(T) = [p]T`, `T` not rational, `x(T)` degree `k/2` for even `k` and
   `k` for odd `k` (confirmed table above).
3. **Weil pairing:** `zeta = e_n(G,T)` is a primitive `n`-th root (`zeta^n=1`,
   `zeta != 1`; Frobenius orbit length and minimal-polynomial degree exactly
   `k`). Bilinearity verified directly:
   `e_n([x]G,T) = zeta^x` and `e_n(G,[x]T)=zeta^x` for
   `x=2,3,5,7,11,n-1`; `e_n([a]G,[b]T)=zeta^{ab}` for sample `a,b`;
   `e_n(T,G)=zeta^{-1}`. For rational pairs `e_n(G,aG)` all Miller-defined
   values equal `1` (K3/K4/K6/K4b: 22/22/8/166 values; K2 `n=7`: 0
   Miller-defined because every rational multiple hits the divisor support;
   triviality there is exact by alternation/bilinearity, and `e_n(T,G)` plus
   bilinearity were still verified for K2).
4. **Tate pairing:** `zeta' = t_n(G,T)` is a primitive `n`-th root with
   minimal-polynomial degree exactly `k`. Verified
   `t_n(G,aG+bT)=(zeta')^b` for nondegenerate `a,b` and
   `t_n([x]G,T)=(zeta')^x` for `x=2,3,5,7,11,n-1`; all Miller-defined
   rational `t_n(G,aG)=1`; and for a nondegenerate rational `Q=aG`,
   `f_{n,G}(Q) in F_p` (fixed by Frobenius) with
   `f_{n,G}(Q)^{(p^k-1)/n}=1`. `zeta' = zeta^c` with
   `c = 4, 6, 25, 23, 169` (units mod `n`).
5. **Proper subfields:** for every `d<k`, `n` does not divide `p^d-1`, so
   `mu_n` is not in `F_{p^d}^*` and the reduced Tate target quotient is
   trivial; `E(F_{p^d})[n]=<G>` (from the exhaustive check). This is the
   explicit "no small-extension pairing" control.
6. **Cost table:** the toy prints `log2(p^k)` versus `log2(sqrt(n))` for each
   fixture and for the six generic curves of section 61
   (`p^k` = 7.4 bits for K2 up to 46,859 bits for the generic `p=4001`
   curve; generic crypto illustration `~2^264` bits for one field element at
   256-bit `n`). Toy small-`k` fixtures are *not* secure and have
   `p^k > sqrt(n)` at these toy sizes; MOV is an asymptotic fixed-`k`
   index-calculus attack in `F_{p^k}^*`, not a claim that rho in `F_{p^k}`
   beats rho in `E(F_p)` at toy size.

### 4.2 What the toy does not test

It does not run NFS/index calculus in `F_{p^k}^*` (the `k` values are tiny),
does not construct any generic-`k` curve's `F_{p^k}` (infeasible by design),
and does not claim a new solver. It is a verification/obstruction experiment
for the exact algebraic claims; the negative verdict for generic curves follows
from the degree/storage argument, not from toy timings.

---

## 5. Assumptions, proved vs heuristic, practical vs galactic

**Assumptions / curve families.** `E/F_p`, `p>5` prime, `#E(F_p)=n` prime
(or `#E=h n` with `n` large prime, `n` not dividing `h`, and `p != 1 mod n`
for the semisimple case), `n != p` (non-anomalous, ordinary). Small prime-order
exceptions (`k=1,2` at `p <= 13`) and anomalous/supersingular curves are noted
separately. Generic means curves not intentionally constructed with small
`k`.

**Proved (unconditional algebra):**
- `E[n] ~= (Z/n)^2`, Frobenius eigenvalues `1` and `p` mod `n`; for `k>1`,
  `E[n] = <G> (+) H`, `H = ker(pi-p) = ker(Tr)`, and every point outside
  `E(F_p)` (in particular every nonzero point of `H`) has field of definition
  exactly `F_{p^k}`; for `k` not dividing `d`, `E(F_{p^d})[n]=<G>`.
- Any nontrivial Weil or reduced Tate pairing involving `G` yields a primitive
  `n`-th root of unity, whose minimal polynomial over `F_p` has degree exactly
  `k`; `F_p(zeta)=F_{p^k}`.
- Reduced Tate pairing is trivial over every proper subfield `d<k` because
  `gcd(n,p^d-1)=1`; rational Miller values are in `F_p` and killed by the
  final exponent; no homomorphism `Z/n -> F_{p^d}^*` exists for `d<k`.
- No `F_p`-rational distortion/endomorphism can map `G` to an independent
  `n`-torsion point; any map producing one must be defined over at least
  `F_{p^k}`. A primitive `n`-th root requires `k` base-field coefficients;
  exact arithmetic in `F_{p^k}` costs at least `Omega(k)` base ops per
  generic multiplication and `Omega(k log p)` bits of storage.
- The `k=1` unipotent caveat and the small-`p` impossibility of `k=1,2` for
  prime order are exact.

**Heuristic / standard:** typical `k` for random prime-order curves is large
(often `~n` or a large divisor of `n-1`; measured 845 traces `p<500`,
median 126, max 522, only 5.2% with `k<=8`); the NFS complexity
`L_{p^k}(1/3)` and crossover `k ~ (log n)^2/polylog`; rarity/uniformity of
small-`k` families (MNT-like special curves). The existence of infinite
prime-order small-`k` families is a number-theoretic Bateman-Horn-type
expectation, not proved here, but explicit small examples exist and are
already broken by MOV.

**Practical vs galactic.** For generic prime-field curves with
`k ~ n`, `F_{p^k}` has `~ n log p` bits per element (`~2^264` bits at 256-bit
`n`), so even one multiplication is exponential in the bit length; this is
galactic, not a practical attack. For special small-`k` curves (fixed
`k=2,3,4,6,...`), MOV/Frey-Ruck is practical for large `p` via index calculus
in `F_{p^k}^*` and is the classical special-case attack, not a generic
prime-field ECDLP improvement. Nothing here approaches total expected
`O(n^{1/3+o(1)})` time without excluded Bernstein-Lange preprocessing.

**Relation to the prior log.** The exhausted genus-2/4 cover transfers
(`RESEARCH_LOG.md` sections 53 and 55) failed because higher-genus Jacobians
or Pryms have order `~p^g` and split probabilities worsen with `g`; the
`p`-adic/formal-group attack (section 59) works only for the anomalous
special family `#E=p` (where no `mu_p` pairing exists); the rational
Miller-character tests (section 61) excluded `F_p`-valued characters and
measured huge embedding degrees. This note closes the remaining loophole:
non-rational pairings, Frobenius eigenspaces/trace-zero subgroups, distortion
maps, and implicit algebraic-point representations all still require the full
`F_{p^k}`, so they do not provide a generic compression route.

---

## 6. Final answer to the option question

Can non-rational pairing/torsion techniques be compressed/exploited without
full `F_{p^k}`? **No**, for generic prime-order `E/F_p`:

- For `k>1`, a single independent `n`-torsion point is not defined over any
  proper subextension; its field of definition is `F_{p^k}` (section 1;
  checked exhaustively in the toy). The tiny/special `k=1` unipotent case is
  handled by Tate over `F_p` (equivalently MOV with degree `k=1`) and cannot
  occur for `#E=n` prime with `p>16`.
- Weil requires two independent points; the rational subgroup is isotropic,
  and any nontrivial Weil value with `G` is a primitive `n`-th root of unity
  generating `F_{p^k}` over `F_p` (degree `k`).
- Tate needs only one rational `n`-torsion point and a second argument over
  `F_{p^k}`; over every proper subfield `d<k` its target quotient is trivial
  (`n` does not divide `p^d-1`), and at `d=k` its value is again a primitive
  `n`-th root of degree `k`.
- Frobenius eigenspace/trace-zero subgroup `H = ker(pi-p) = ker(Tr)` is just
  an explicit description of the second torsion subgroup over `F_{p^k}`;
  distortion maps producing independent torsion necessarily live over at least
  `F_{p^k}` (and only exist cheaply on small-`k` special curves); compressed
  pairings save bandwidth/factors, not field degree; implicit algebraic
  representations still need `k` base-field coordinates and `Omega(k)` storage
  per element; trace/norm to `F_p` is non-homomorphic/trivial on `mu_n`.
- Cost: generic `k ~ n` makes `F_{p^k}` astronomically large
  (`~ n log p` bits per element, `~n^2` base ops for a pairing), far worse
  than rho `sqrt(n)` and nowhere near `n^{1/3}`. Small-`k` curves are the
  known special MOV/FR family (toy-verified with `k=2,3,4,6`), not generic.

No new algorithm; the practical non-Bernstein prime-field ECDLP objective
remains unmet. Files added: `PAIRING_EXTENSION_OPTION.md`,
`pairing_extension_toy.py`, `pairing_extension_output.txt`. No existing
files were modified.
