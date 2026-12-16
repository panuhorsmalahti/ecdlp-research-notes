# Lattes halving / x-only inverse dynamics: exact toy study and stopping note

Diagnostic code: `lattes_halving_toy.py` · deterministic output:
`lattes_halving_output.txt` (no RNG; saved internal runtime `13.33 s`, wall
under 2 min; Python standard library only). Existing workspace files were
read only; this note and the two `lattes_halving_*` artifacts are the only
created files.

**Status / verdict.** **Negative for an exponent improvement.** On ordinary
prime-order `E/F_p` (`p>3`, `n=#E(F_p)` odd prime), the doubling Lattes map
`phi(x)=x(2P)` is a degree-4 rational map whose inverse on `x` is a
deterministic *permutation* of `P^1(F_p)`. For every `x0 in F_p` the quartic
`phi(X)=x0` has **exactly one** root `r in F_p`; the other three geometric
roots form a single irreducible cubic Frobenius orbit over `F_{p^3}`. Thus
there is **one rational halving branch**, no branch pruning, and no sign bit
recoverable from `x` beyond the universal `k <-> n-k` ambiguity. Repeated
halving is exactly scalar reindexing `x([k]G) -> x([k*2^{-h} mod n]G)`, a
deterministic function of `x(Q)`; it reveals no scalar information beyond
`x(Q)`. Meet-in-the-middle (MITM) over halving depth costs at least the same
`Theta(sqrt(n))` group additions as x-only BSGS even if halving were free,
and with actual per-branch rational-root extraction (`Theta(log p)` field
operations, measured 235-423 coefficient multiplications per quartic) its
field-operation estimate is `4.48x-7.21x` worse than x-only BSGS on the toys.
No `O(n^(1/3))` or ECDLP claim is made.

## 1. Formalization

### 1.1 Doubling Lattes map and quartic preimage

Let `E/F_p: y^2 = x^3 + a x + b`, `p>3` prime, nonsingular, and
`n=#E(F_p)` odd prime. For `P=(x,y)` with `y != 0`, the chord-tangent doubling
slope is `lambda=(3x^2+a)/(2y)`. Using `y^2=x^3+ax+b`:

```
x(2P) = lambda^2 - 2x
      = [(3x^2+a)^2 - 8x(x^3+ax+b)] / [4(x^3+ax+b)]
      = [x^4 - 2a x^2 - 8b x + a^2] / [4(x^3+a x+b)]  =: phi(x).
```

`phi` has numerator degree 4 and denominator degree 3, hence rational degree
4. The denominator roots are the `x`-coordinates of `E[2]\{O}` (`y=0`); on
these the numerator equals `(3x^2+a)^2 != 0` (otherwise the cubic would be
singular), so the fraction is reduced. On `P^1`, `phi(infinity)=infinity`
(leading behavior `x/4`), with finite poles at 2-torsion.

For finite `x0 in F_p`, `phi(X)=x0` is equivalent to the monic quartic

```
f_{x0}(X) = X^4 - 4 x0 X^3 - 2a X^2 - (8b + 4a x0) X + (a^2 - 4b x0) = 0.
```

Geometrically its four roots are `x(P0+T)` for a half `P0` of a point with
`x(P0)=x0` and the four 2-torsion points `T in E[2]`.

### 1.2 Rational preimages when `n` is odd: exact lemma

**Lemma.** If `n=#E(F_p)` is odd, then the quadratic twist order
`n'=2p+2-n` is also odd. Consequently:

1. `E[2](F_p)=E[2](F_{p^2})={O}`; Frobenius acts on `E[2]\{O}` as a
   3-cycle. (`#E` odd means `Frob-I` is invertible on `E[2]`; the only
   fixed-point-free elements of `GL_2(F_2) ~= S_3` have order 3.)
2. For **every** `x0 in F_p`, `f_{x0}` has exactly one root `r in F_p`.
   Moreover `f_{x0}=(X-r)*q` with `q` an irreducible cubic over `F_p`, with
   no roots in `F_p` or `F_{p^2}`, splitting completely over `F_{p^3}`.
3. If `g(x)=x^3+ax+b`, the Legendre sectors agree:
   `Legendre(g(r))=Legendre(g(x0))`. Thus if `x0` is an `E(F_p)` x-coordinate
   (`g(x0)` square), then `r` is also an `E(F_p)` x-coordinate; if `x0` is
   in the twist/nonsquare sector, `r` stays there.
4. `phi` restricts to a bijection of `F_p` and of `P^1(F_p)` (with `infinity`
   fixed).

**Proof sketch.** `p` odd implies `p+1` even; `t=p+1-n` is odd, so
`n'=p+1+t` is odd. Hence both the curve group and the twist group have odd
order and no rational 2-torsion, giving (1). Let `Q=(x0,y0)` lie in the
odd-order group determined by the sector of `x0` (on `E(F_p)` or the twist,
represented on `E`). Since `[2]` is a bijection on an odd-order group, let
`P0` be its unique half and set `T` over `E[2]`. The four values
`x(P0+T)` are distinct (an equality `P0+T=+-(P0+T')` would give `T=T'` or
`2P0=-(T+T')`, i.e. `Q` is a nonzero 2-torsion point, impossible). For a
root `x(P0+T)` to be Frobenius-fixed, `P0+F(T)=+-(P0+T)`. The plus case
requires `F(T)=T`, hence `T=O` by (1); the minus case requires
`Q=2P0=-(T+F(T))`, again a nonzero 2-torsion point for `T!=O`, impossible.
Thus only `T=O` yields an `F_p` root, and the remaining three roots are
cyclically permuted by Frobenius (fixed by `F^3`), giving the irreducible
cubic and (2). The Legendre statement follows because `Q/2` lies in the same
group/sector; `phi(infinity)=infinity` and no cubic pole is rational gives
(4). QED.

This also rules out any "rational branch choice" at the secant/tangent level:
over `F_p` there is no choice at all.

### 1.3 x-only halving, sign/y handling, repeated halving

Given `x0=x(Q) in F_p`, solve `f_{x0}(X)=0` over `F_p`:
`r=psi(x0)` is the unique rational root. If `g(r)` is a nonzero square, the
two lifts `P=(r, +-y_r) in E(F_p)` satisfy `x(2P)=x0`, with one lift
doubling to `Q` and the other to `-Q` (if `g(r)` nonsquare, the same holds in
the twist sector). The sign test `[2]P==Q` distinguishes them, but the next
x-only halving `psi(r)` depends only on `r`, not on the sign; the sign choice
only selects whether `P` halves `Q` or `-Q`, i.e. the global scalar sign
`k <-> n-k`. In the outputs, for every depth in all three toys one lift
doubles to `Q_{d-1}` and the other to `-Q_{d-1}` (12/12 per curve).

If `Q=[k]G`, then `[2]^{-1}Q=[k*2^{-1} mod n]G` because `n` is odd. Iterating:

```
psi^h(x([k]G)) = x([k * 2^{-h} mod n] G),        2^{-h} mod n well defined.
```

The entire halving chain `x0, psi(x0), ..., psi^{D-1}(x0)` is a deterministic
function of `x0` alone and equals the `x`-coordinates of the scalar multiples
`[k*2^{-d}]G`; it gives only the candidate set `{k, n-k}`, already determined
by `x(Q)`. There is no bit of the binary expansion of `k` in the rational
branch choices (there are none), and the rational-root coefficients are
rational functions of `x0` only. Over the algebraic closure an `h`-deep
preimage tree has `4^h` nodes; the `F_p`-accessible subtree is one path.

### 1.4 Rational-root extraction and preprocessing cost

Because the unique rational root is guaranteed, no Cantor-Zassenhaus
random splitting is needed. Compute over `F_p[X]`:

```
X^p mod f_{x0}(X)  (binary exponentiation, degree < 4),
g = gcd(f_{x0}(X), X^p mod f_{x0}(X) - X) = X - r,
r = -g(0)/g(1).
```

`X^p mod f` uses `floor(log2 p)` squarings and `<= popcount(p)` polynomial
multiplications modulo a monic quartic; `gcd` uses a constant number of
degree-`<=4` polynomial reductions. Cost is deterministic
`O(log p)` field multiplications (`O(M(4) log p)`), with `O(1)` memory. In the
toys the measured average was:

| curve | `p` | poly mults mod `f` | avg coefficient products (min..max) | naive scan alternative |
|---|---:|---:|---:|---|
| T101 | 101 | 10 | 235.44 (213..237) | evaluate `f` at 101 points |
| T211 | 211 | 12 | 290.68 (261..292) | evaluate `f` at 211 points |
| T1009 | 1009 | 16 | 422.59 (397..423) | evaluate `f` at 1009 points |

One inversion-free group addition is ~12 field multiplications; hence one
quartic root extraction is ~20-35 group-addition field-op equivalents.
Preprocessing a full lookup table `x -> psi(x)` over all `p` values costs
`O(p log p)` time and `O(p)=O(n)` memory (Hasse gives `p=Theta(n)` here),
which is full-orbit-sized and excluded as sublinear solver preprocessing.
The only reusable sublinear table is the BSGS-style baby table
`x([b]G)`; the branch values `x(Q-aG)` depend on the target, so each branch
requires its own root extraction.

## 2. Meet-in-the-middle over halving depth vs BSGS/rho

### 2.1 Standard BSGS and x-only BSGS

Let `Q=[k]G`, `0<=k<n`.

* **Full-point BSGS:** `m=ceil(sqrt n)`, table `{jG: 0<=j<m}` (`m-1`
  additions, `m` point memory), giant step `mG`, up to
  `g-1=ceil(n/m)-1` subtractions. Worst group additions `(m-1)+(g-1) ~ 2 sqrt n`,
  memory `m ~ sqrt n`, plus one `O(log n)` verification.
* **x-only BSGS (sign free):** use `x(P)=x(-P)`. Table `x([j]G)` for
  `j=0..m` (`m+1` entries, `m` additions); giant stride `2mG` gives centres
  `2im`, each matching `2im +- j`, `0<=j<=m`. Coverage requires
  `(2g-1)m >= n-1`, so `g=ceil((n-1+m)/(2m))`. Worst group additions
  `m+(g-1)`, memory `m+1`. Optimizing `m ~ sqrt(n/2)` gives
  `sqrt(2n)` additions and `sqrt(n/2)` memory: a constant `sqrt(2)` factor
  saving over full BSGS for one sign bit, not an exponent change.
* **Pollard rho:** expected `sqrt(pi n/2) ~= 1.253 sqrt n` group additions
  and `O(1)` memory, still `sqrt n` but better constants than both BSGS
  variants.

### 2.2 Halving-MITM

Choose depth `h>=1`, `A=2^h<n`, and balanced sign-free digit range
`b in [-B,B]` with

```
B = ceil((n-A)/(2A)),     so 2AB + A >= n.
```

Every residue `k mod n` has a representation `k = a + A b (mod n)` with
`a in [0,A)`, `b in [-B,B]` (the integer interval `[-AB, AB+A-1]` has length
`>= n`). Build table `T[x([b]G)] = b` for `b=0..B` (`B` additions, `B+1`
memory entries). For each `a=0..A-1`, form `R_a=Q-aG` incrementally (`A-1`
subtractions total) and compute `y_a = psi^h(x(R_a))` using `h` quartic root
extractions. If `y_a = x([b]G)`, then
`(k-a)*2^{-h} = +-b mod n`, hence `k = a +- A b (mod n)`; each candidate is
verified with a full point multiplication `[k]G==Q`.

Worst-case accounting per target:

* group additions: `B + (A-1)` (plus `O(log n)` per verified candidate;
  exhaustive tests show at most one x-match per target for `h=1..3`);
* rational-root extractions: `A h` (at most one `a` has `R_a=O`);
  upper-bound field cost `A h C_root`;
* memory: `B+1` x-values, no points/table of size `A B`;
* verification: up to 2 candidates per matched table entry (sign `+b/-b`,
  already sign-free in the table), each `O(log n)` additions. No unaccounted
  preprocessing: the baby table is counted, and no full `psi` lookup table
  is used.

With `C_h = 1 + h C_root` (in group-add-equivalent units), optimized cost is
`min_A [A C_h + n/(2A)] ~= sqrt(2 n C_h)`, memory
`B+1 ~= sqrt(n C_h/2)`. Since `C_root=Theta(log p) >> 1` in field
operations, this is worse than x-only BSGS (`sqrt(2n)` adds) by about
`sqrt(C_h)`. Even under a hypothetical **free halving oracle** (`C_h=1`),
the cost is `sqrt(2n)` adds, i.e. the same `Theta(sqrt n)` order and finite
constant class as x-only BSGS, and still worse than rho's `1.253 sqrt n`.
If instead one uses the lookahead identity `x([b]G)` via
`x([2^h b]G)`, that is just ordinary BSGS with stride `2^h`; the halving
oracle is not needed and no depth gives a better exponent.

### 2.3 Branch ambiguity and pruning/sign conditions

* **Branches:** rational branch count is exactly `1` at every node; pruning
  the three nonrational roots is forced by arithmetic, not a search
  heuristic. The three siblings are one Frobenius orbit of size 3 over
  `F_{p^3}`, cannot match rational table entries, and do not correspond to
  rational scalars mod `n` (their points are `P0+T` with non-rational
  `T in E[2]`). Keeping them would only add extension-field work with no
  additional candidate scalar class. There is no remaining branch ambiguity
  to exploit.
* **Sign condition:** `x`-only matching saves at most the universal sign
  factor: full BSGS `2 sqrt n` vs x-only `sqrt(2n)`, table/memory
  `sqrt(n)` vs `sqrt(n/2)`. The halving-MITM balanced digit range uses the
  same factor. This is a constant `sqrt(2)`, no exponent reduction; the y
  sign check only resolves `k` vs `n-k`, already the information content of
  `x(Q)`.
* **Generic-group view:** on the subgroup orbit, `psi` is induced by
  multiplication by the known public scalar `2^{-1} mod n`; it commutes with
  `[k]` and is simulatable by known scalar multiples without root solving.
  It adds no generic group operation beyond scalar multiplication, so the
  generic `Omega(sqrt n)` lower bound is untouched; in the coordinate model
  root extraction is an extra `Theta(log p)` field cost per branch (or a
  full-size `Omega(n)` table).

## 3. Exact toy experiments

Fixtures (all verified prime `n=#E(F_p)`, `G` generator, planted target
`Q=[k0]G` found independently by brute force):

| fixture | `p` | `a` | `b` | `n` | twist order | `G` | `Q` | `k0` |
|---|---:|---:|---:|---:|---:|---|---|---:|
| T101 | 101 | 59 | 6 | 107 | 97 | (78,4) | (28,28) | 37 |
| T211 | 211 | 166 | 158 | 227 | 197 | (155,121) | (79,79) | 73 |
| T1009 | 1009 | 1 | 14 | 1013 | 1007 | (0,425) | (779,357) | 701 |

### 3.1 Exhaustive preimages and factorizations

For every `x0 in F_p` on all three curves, the script computed `f_{x0}`,
its gcd with `X^p-X`, its full brute-force root list in `F_p`, and the
factorization of the cubic cofactor (checking no roots in `F_p`, no roots in
`F_{p^2}`, and `X^{p^3} == X mod q`):

| curve | `x0` tested | `F_p`-root histogram | linear x irreducible cubic | sectors square/square : nonsquare/nonsquare | depth-1 root `=x([k/2]G)` mismatches |
|---|---:|---|---|---|---:|
| T101 | 101 | `{1:101}` | 101/101 | 53:48 | 0/53 |
| T211 | 211 | `{1:211}` | 211/211 | 113:98 | 0/113 |
| T1009 | 1009 | `{1:1009}` | 1009/1009 | 506:503 | 0/506 |

No character-sector mixing occurred (0 cross-sector cases). Example target
factorizations:

* T101, `x0=28`: `f=[82,10,84,90,1]`, `gcd(f,X^101-X)=[7,1]` -> `r=94`;
  cubic `q=[55,8,83,1]` irreducible, splits over `F_{101^3}`.
* T211, `x0=79`: `gcd=[33,1]` -> `r=178`; cubic `q=[19,2,73,1]`.
* T1009, `x0=779`: `gcd=[19,1]` -> `r=990`; cubic `q=[200,32,901,1]`.

Also, for every multiple `P=[k]G`, the Lattes formula `phi(x(P))` matched
`x(2P)` and `P`'s x was a quartic root of `f_{x(2P)}` with 0 mismatches
(106/226/1012 tests).

### 3.2 Halving chains and information content

For each fixture target, depth `12` x-only halving gave the unique rational
root at every level, equal to `x([k0*2^{-d} mod n]G)`:

| curve | target `k0` | depth-12 cumulative poly mults | cumulative coef products | chain candidates | sign-lift checks |
|---|---:|---:|---:|---|---|
| T101 | 37 | 120 | 2844 | `{37,70}` | 12/12 |
| T211 | 73 | 144 | 3468 | `{73,154}` | 12/12 |
| T1009 | 701 | 192 | 5050 | `{701,312}` | 12/12 |

Exhaustive all-scalar checks `k=1..n-1`, depths `1..8`:
848 / 1808 / 8096 halvings respectively, **0 mismatches** against
`x([k*2^{-d}]G)`. Chain fibers over all nonzero `k`: exactly
`(n-1)/2 = 53 / 113 / 506` distinct chains, every fiber is exactly
`{k,n-k}` (size 2), and the depth-1 x-value already gives the same fibers.
Deeper halving therefore supplies no scalar information beyond `x(Q)`.
Output also lists all 12 per-depth rows (`x_d`, expected x, `k*2^{-d} mod n`,
cost) for each curve.

### 3.3 BSGS vs halving-MITM, planted targets and controls

Planted targets per curve: 8 scalars including `k0` and boundary controls
`[1,2,3,5,(n-1)/2,n-2,n-1]`; all methods solved 8/8 exactly (wrong=0).
Coverage sets were verified equal to all `n` residues for x-only BSGS and
for every `h=1..floor(log2(n-1))` (`hmax=6,7,9`).

Worst-case cost summary (`field_est = 12*group_adds + coef products`, using
measured average root-extraction coef products; excludes only negligible
`O(log n)` stride precompute and candidate verification scalars):

| curve | full BSGS adds / mem | x-only BSGS `m,g`; adds / mem | min halving-MITM | MTM worst adds / roots / mem | MTM `field_est` | x-only `field_est` | ratio | free-oracle min adds (mem) vs x-only adds (mem) | rho adds |
|---|---|---|---:|---:|---:|---:|---:|---|---:|
| T101 | 19 / 11 | 6,10; 15 / 7 | `h=1,A=2` | 28 / 2 / 28 | 806.9 | 180.0 | 4.48x | 14 (8) vs 15 (7) | 12.96 |
| T211 | 29 / 16 | 10,12; 21 / 11 | `h=1,A=2` | 58 / 2 / 58 | 1277.4 | 252.0 | 5.07x | 21 (15) vs 21 (11) | 18.88 |
| T1009 | 62 / 32 | 20,26; 45 / 21 | `h=1,A=2` | 254 / 2 / 254 | 3893.2 | 540.0 | 7.21x | 47 (17) vs 45 (21) | 39.89 |

For each curve the depth scan in the output shows all `h=1..hmax`; the
minimum measured `field_est` is at `h=1` because the table side `B+1 ~ n/(4)`
is already large at small `n` and root extraction is expensive; even
`h=1` (`A*h=2` root extractions) is far above x-only BSGS. Free-oracle group
adds are comparable to x-only BSGS (finite-n constants differ by 0-2 adds),
confirming no exponent gain; with real root extraction the measured ratio
increases across these toy sizes (`4.48`, `5.07`, `7.21`).

Exhaustive all-target correctness tests `k=1..n-1`:

* full BSGS and x-only BSGS: `106/106`, `226/226`, `1012/1012` solved,
  wrong=0 on T101/T211/T1009;
* halving-MITM `h=1,2,3`: `n-1/n-1` solved, wrong=0 on all three curves,
  average first `a` ~0.5/1.5/3.5, maximum x-matches per target = 1.

Controls:

* **Sign flip `-Q`:** all three methods return `n-k0` (`70,154,312`) while
  x-tables/positions are identical; only full-point verification selects the
  sign, matching the `{k,n-k}` ambiguity.
* **Off-curve/twist sector:** for nonsquare-`g` x-values (`[1,3,4]` T101,
  `[0,3,4]` T211, `[3,6,7]` T1009), 10-fold x-halving stayed in the
  nonsquare-`g` sector and never entered the on-curve x-table: no false
  matches, confirming sector invariance.

## 4. Full cost accounting and stopping rule

**Solver-time accounting (per target unless noted).**

* Setup/verification diagnostics in the script (`O(p)` Legendre order sum,
  `O(n)` orbit table, exhaustive all-`x0` factorization, all-target scans)
  are **diagnostic only and excluded** as solver preprocessing; they traverse
  the full orbit or full field.
* BSGS full: `m-1` baby additions + `g-1` giant subtractions + one
  `O(log n)` stride scalar multiplication; memory `m` points; verification
  one `O(log n)` scalar multiplication.
* x-only BSGS: `m` baby additions + `g-1` giant subtractions + one
  `O(log m)` stride scalar multiplication; memory `m+1` x-values; up to two
  `O(log n)` candidate verifications per x-match.
* Halving-MITM: baby table `B` additions and `B+1` x-values memory (reusable
  across targets for fixed `h`); per target `A-1` subtractions, `A*h` quartic
  rational-root extractions (each `O(log p)` field ops; measured averages in
  Sec. 1.4), and up to two `O(log n)` verifications per x-match. Worst
  field estimate explicitly `12*(B+A-1) + A*h*avg_coef_products`; all
  `A*h` root extractions and table builds are included.
* Preprocessing full `psi` table: `O(p log p)` time / `O(p)=O(n)` memory
  excluded; no sublinear-size preprocessing can avoid per-target branch root
  extraction because `x(Q-aG)` depends on `Q`.
* Memory of halving-MITM at optimum is `B+1 ~ sqrt(n C_h/2)`, larger than
  x-only BSGS `sqrt(n/2)` by `sqrt(C_h)`; its `field_est` is `4.48-7.21x`
  worse in the toys. Negative/planted controls and all-target tests pass;
  no pruning/sign trick reduced work below `sqrt(n)`.

**Stopping rule / falsification outcome.** Stop and reject this route as an
ECDLP speedup because all of the following hold together:

1. For odd prime `n`, the quartic `phi(X)=x0` has exactly one `F_p` root for
   every `x0 in F_p` (verified exhaustively for all `x0` on T101/T211/T1009;
   proved by the Frobenius 3-cycle argument). Rational branch ambiguity is
   zero; nonrational siblings are an irreducible `F_{p^3}` orbit, unusable
   for rational table matching.
2. `psi^h` is just scalar multiplication by the known `2^{-h} mod n` on
   exponents; chains over all `k` have fibers exactly `{k,n-k}` and no
   scalar bit beyond `x(Q)`.
3. Halving-MITM group-add work is `Theta(sqrt n)` even with a free halving
   oracle, the same order as x-only BSGS/rho (finite-n constants comparable,
   not an improvement); actual
   rational-root extraction (`Theta(log p)` field ops per branch) raises
   field cost by at least `sqrt(C_h)` and measured `4.5-7.2x`; memory is also
   larger at optimum.
4. Sign symmetry only gives a constant `sqrt(2)` factor (already dominated
   by rho's `1.253 sqrt n` constant with `O(1)` memory); no pruning or sign
   condition yields a sub-`sqrt(n)` search.

Reopen only if a mechanism avoids one of these exact obstructions: e.g. a
sublinear-cost way to use the nonrational `F_{p^3}` roots as rational scalar
relations (none exists in the odd-order subgroup), a sub-`sqrt(n)`-size data
structure evaluating `psi` in `o(1)` field ops, or a coordinate-specific
leak beyond the `psi` automorphism; none is present here. The proof of the
lemma applies to all prime-order `E/F_p` with `p>3`, odd `n`; the numerical
scans are finite toys up to `n=1013` and do not by themselves prove any
lower bound beyond the generic-group/root-cost accounting above. **No
`O(n^(1/3))` or ECDLP claim is made.**

## 5. Artifacts

- `lattes_halving_toy.py` — deterministic exact diagnostic (no RNG, stdlib
  only, `<2 min`; saved internal runtime `13.33 s`).
- `lattes_halving_output.txt` — complete run output: exhaustive per-`x0`
  histograms, cost counts, depth tables, coverage sets, planted/controls,
  all-target tests, runtime.
- `LATTES_HALVING_OPTION.md` — this note.

## Audit note (`LATTES_HALVING_AUDIT.md`, negative verdict stands)

Rerun9.71s vs13.33, all271 non-timing lines identical; independent checks verify
curves/orders,k0,all-x0 histograms,cubic irreducibility,chains/fibers/sign lifts/
coverage/targets/cost ratios/controls. Corrections:
- Twist-sector Frobenius proof sketch sign gap (Frob(P0)=-P0); conclusion holds
  with corrected +/- cases; minor line52 wording.
- "At most one x-match per target" false; balanced MITM targets can have multiple
  matches (T101 h1:4 targets with2,h3:20); max1 is break-at-first-match artifact,
  answers correct.
- Free-oracle Theta(sqrt n) applies balanced-MITM family/unit-cost work, not
  arbitrary zero-cost queries.
- Per-branch root extraction avoidable via scalar mult by2^-h on R_a, collapsing
  to ordinary x-only BSGS;4.48-7.21x implementation/model-specific not intrinsic.
- field_est excludes O(logn) stride/verification scalar mults, not negligible toy
  size; instrumented ratios same~4-8x. Sign-flip control "identical positions"
  inaccurate, results pass. No O(n^(1/3))/ECDLP claim.
