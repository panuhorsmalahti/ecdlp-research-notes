# Deuring / endomorphism-ring / class-group action toy and obstruction

Code: `deuring_endomorphism_classgroup_toy.py` · output: `deuring_endomorphism_classgroup_output.txt`

## Question

For an ordinary prime-order curve `E/F_p`, `End(E)` contains the Frobenius
order `Z[π]` of discriminant `D=t²−4p<0` (`t=p+1−n`).  Deuring theory uses the
ideal class group `Cl(O)` of an order `O` in `K=Q(√D)` to act on the ordinary
**isogeny class of curves**.  Could the class group / endomorphism lattice
give a point-DLP transfer or a faster prime-field ECDLP?

## Executable checks (T101/T211/T1009 + CM j=0 J0_67)

- `D=t²−4p`; factor square to get fundamental `D_K` and conductor `f`
  (`D=f² D_K`); count primitive reduced positive-definite binary quadratic
  forms to obtain `h(D)` and `h(D_K)`.  (`Cl(O)` acts on curves with
  endomorphism ring `O`; `J0_67` has `End=O_K` with `h(D_K)=1`, while
  `h(-147)=2` is the class number of the suborder of conductor 7.)
- Verify prime orders, check `x^p=x,y^p=y` on random `E(F_p)` points (a
  tautological field check for `x,y∈F_p` but included as the π=id sanity
  check), and `(u+vπ)P=[u+v]P` for random endomorphism coefficients `u,v`
  and point `P` (distinct from curve coefficients `a,b`).
- Random trace controls at the same `p`: 5 random odd traces `t'` near the
  Hasse interval; compute `h(D')` and check `h<n`.

| fixture | p | n | trace t | D | D_K | f | h(D) | h(D_K) | h<n | π=id | (u+vπ)=[u+v] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|:--:|:--:|:--:|
| T101 | 101 | 107 | −5 | −379 | −379 | 1 | 3 | 3 | yes | yes | yes |
| T211 | 211 | 227 | −15 | −619 | −619 | 1 | 5 | 5 | yes | yes | yes |
| T1009 | 1009 | 1013 | −3 | −4027 | −4027 | 1 | 9 | 9 | yes | yes | yes |
| J0_67 (j=0) | 67 | 79 | −11 | −147 | −3 | 7 | 2 | 1 | yes | — | — |

Random trace controls at `T101/T211/T1009`: all `h(D')` values (2–20) `< n`.

### CM j=0 control

`J0_67: y²=x³+7` over `F_67`, `n=79`, `G=(2,22)`; `p=67≡1 mod3`.
`ω=29` satisfies `ω²+ω+1=0 mod 67`; the automorphism
`ζ:(x,y)↦(ω x,y)` sends `G` to a curve point equal to `[λ]G` with
`λ=23` satisfying `λ²+λ+1=0 mod 79` (the other root is 55).  Thus the extra
CM endomorphism acts on the cyclic group `E(F_p)` as multiplication by the
known scalar `λ`—the same as GLV/endomorphism scalar multiplication speedup,
not an independent point action or DLP transfer.

## Why this cannot transfer the point DLP to the class group

1. **Group orders:** `|E(F_p)|=n` is prime; `|Cl(D)|=h(D)` and
   `|Cl(D_K)|=h(D_K)` are `O(√|D| log|D|)=O(√p log p)=o(n)` by the standard
   class-number upper bound (not `Theta(√|D|)`).  In all tested fixtures
   `h<n` (and `n∤h`).  A group homomorphism from a cyclic group of prime
   order `n` to a group of order `<n` is necessarily trivial (the image has
   order dividing `n` and dividing `h`, hence 1).  Therefore there is **no
   nontrivial homomorphism** `E(F_p)→Cl(O)` through which a point DLP could be
   transferred to a class-group DLP.  Hypothetically `rho` in `Cl(O)` would
   cost `O(h^{1/2})=O(p^{1/4}√log p)`, but no such homomorphic transfer exists.
2. **Endomorphism action on the cyclic point group:** `E(F_p)≅Z/n` cyclic.
   Every endomorphism acts on it as multiplication by some scalar mod `n`.
   For generic ordinary curves `End(E)=Z[π]`, and since `π=1` on `E(F_p)`,
   `a+bπ` acts as `[a+b]`, which is already integer scalar multiplication—no
   extra 2D lattice action on points.  CM curves have a larger endomorphism
   ring, but its extra elements still act as known scalars `[λ]` (e.g. `λ=23`
   above), giving only constant-factor GLV speedups.
3. **Deuring correspondence is on curves/isogenies:** `Cl(O)` acts freely on
   the set of curves in the ordinary isogeny class (or on isogeny edges), not
   on the points of a fixed `E`.  The isogeny/endomorphism-ring problem is a
   different hard problem (isogeny-based cryptography), not a known route to
   point DLP.

## Accounting / limitations

- This is a finite obstruction/transfer test, not an ECDLP algorithm: no
  relation collection, LA, preprocessing, or per-target solver is proposed.
- Cost of the toy class-number scan is `Θ(|D|)=Θ(p)` reduced-form loop
  iterations per curve (a<=sqrt(|D|/3), b in [-a,a]), plus random controls;
  all numbers are small `p<=1009`.  It is not an `O(√p)` algorithm.
- Random trace controls support (but do not replace the standard bound) the
  observation `h(D)=o(n)`; the asymptotic class-number upper bound
  `h(D)=O(√|D| log|D|)` is standard analytic number theory (not an asymptotic
  formula `h~Θ(√|D|)`).
- No claim is made that no *non-homomorphic* reduction from point DLP to
  isogeny/class-group data exists; none is known, and constructing/refuting one
  is open.  No sub-rho or `n^{1/3}` algorithm follows.

**Verdict:** precise obstruction/toy negative: Deuring class-group action and
endomorphism ring do not give a point-DLP transfer for prime-order prime-field
curves; CM extra endomorphisms act as known scalars.  Practical non-Bernstein
`O(n^{1/3})` prime-field ECDLP remains open.
