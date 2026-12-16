# Genus-4 cyclic Kummer cover of E: transfer and relation-splitting toy

Code: `genus4_kummer_cover_toy.py` · output: `genus4_kummer_cover_output.txt`

## Construction

For prime-order `E: y²=x³+ax+b` over `F_p` and `P1=(x1,y1)∈E(F_p)`
(`P1=G`), define the degree-3 cyclic Kummer cover (`W³=x−x1`):

```
C: Y² = (x1 + W³)³ + a(x1 + W³) + b =: f(W)   (monic degree 9 in W)
φ: C → E,   φ(W,Y) = (x1 + W³, Y).
```

`C` is a smooth superelliptic curve of genus `4` (odd degree-9 hyperelliptic
model, one point at infinity), with branch points above `P1, −P1, O` of `E`
(each ramification index 3; Riemann–Hurwitz `2g−2 = 3·0 + 3·2 = 6`).
`Jac(C)` has `E` as a factor (up to isogeny) via pullback `φ^*`, plus a
3-dimensional complementary quotient (`Prym_3`).  We do not rely on
“non-bielliptic” for the cost argument: `C` is a genus-4 cyclic degree-3
Kummer cover, not the genus-2 bielliptic construction; generically such a
cover has `Aut(C)=C6` with only the hyperelliptic involution (quotient `P^1`)
and no extra elliptic involution, but that automorphism/geometric claim was
not proved or tested here.  The deck `C3` action is geometric; when
`p≡2 (mod3)` the nontrivial cube roots of unity are not in `F_p`, so the
covering is defined geometrically over `F_{p^2}` while the curve/map equations
are over `F_p`.

## Executed checks (no full genus-4 Jacobian arithmetic)

| fixture | p | p mod 3 | n | #C(F_p) affine / total | distinct E x-images | E x-orbits |
|---|---:|---:|---:|---:|---:|---:|
| T101 | 101 | 2 | 107 | 106 / 107 | 53 | 53 |
| T211 | 211 | 1 | 227 | 230 / 231 | 39 | 113 |

- `T101`: `p≡2 (mod 3)` ⇒ cubing is a bijection on `F_p`, so every finite
  `E(F_p)` point lifts uniquely to a `C(F_p)` point. Indeed
  `#C(F_p)_affine = n−1 = 106`, total `107 = #E(F_p)`, and the distinct
  `E` x-images equal all `(n−1)/2 = 53` E x-orbits. The cover image is the
  entire E group; it does not enlarge/small the factor base in E.
- `T211`: `p≡1 (mod 3)` ⇒ cube map is 3-to-1 on nonzero cubes; image x-count
  `39` of `113` x-orbits; cover image is sparse (about 1/3 cube classes).

Random monic quartics over `F_101` (genus `g=4` divisor reduction degree; 5000
samples): root-count histogram over `F_p` was
`[0:1849, 1:1674, 2:1225, 3:30, 4:222]`, so
`P(4 distinct F_p roots) = 222/5000 = 0.0444`, close to the random splitting
model `1/4! = 0.0417` (finite-field correction `~0.040`). This is a *model*
test of degree-4 splitting, not a genus-4 Cantor/Jacobian implementation.

## Relation-generation cost model

For a genus-`g` cover with `N_img` distinct E-images in the cover image and
factor base `B⊆N_img` (`N_img=Θ(n)`; measured `107` for T101 (`≈n`) and `79`
for T211 (`≈n/3`); `p/2` is the E x-orbit count, not `N_img`):

- a random reduced degree-`g` divisor splits into `g` distinct `F_p` points
  with probability `~1/g!`;
- conditional on split, all `g` images lie in the factor base with probability
  `~(B/N_img)^g`;
- expected attempts/relation `~ g! (N_img/B)^g`;
- `B` relations `~ g! N_img^g / B^{g-1}`;
- optimistic sparse LA `B²` balances at `B~N_img^{g/(g+1)}`, total
  `N_img^{2g/(g+1)}`; dense LA `B³` balances at `B~N_img^{g/(g+2)}`, total
  `N_img^{3g/(g+2)}`.

Since `N_img=Θ(n)` up to constants (and for `p≡2 mod3` equals `n`):

| g | sparse exponent `2g/(g+1)` | dense exponent `3g/(g+2)` |
|---:|---:|---:|
| 2 (bielliptic cover) | 4/3 = 1.333 | 1.500 |
| 3 | 1.500 | 1.800 |
| 4 (this Kummer cover) | 8/5 = 1.600 | 2.000 |

Higher genus makes the exponent **worse**, approaching `2` (sparse) or `3`
(dense) as `g→∞`. Generic rho in `Jac(C)` of dimension `g` (size `~p^g`)
costs `~p^{g/2}`; for `g=4` this is `p²≈n²`.  However `Jac(C) ~ E × Prym_3`
(up to isogeny) means a target in the `E` factor could be attacked in the
3-dimensional Prym of size `~p³`, where generic rho costs `p^{3/2}=n^{3/2}` —
still worse than `sqrt(n)` in `E` (and the reported toy does not implement
Prym arithmetic).  For `p≡1 mod3`, the cover image is only `~1/3` of E
x-orbits (`N_img` smaller), increasing relation attempts by a constant factor
at best; no exponent improvement.

## Accounting / limitations

- Executable components here: smooth cover polynomial, exact affine point
  counts, `φ`-images, lifting/bijection check for `p≡2 mod3`, and empirical
  splitting probability for random monic quartics.
- **Not implemented:** full genus-4 Mumford/Cantor Jacobian arithmetic,
  random Jacobian class sampling, or end-to-end DLP relation verification.
  The cost model uses random-degree-`g` divisor splitting and uniform images;
  these are heuristic/model-level, not a theorem.
- No preprocessing reuse beyond the fixed cover/factor-base image set, no
  multi-target amortization, no special curve (Kummer cover exists for any E
  with rational P1; `p mod 3` changes only image density), no cryptographic
  scale estimate.
- Earlier genus-2 cover (bielliptic) end-to-end toy already verified at
  `n^{4/3}`–`n^{3/2}`; this genus-4 model shows the trend worsens with genus.

**Verdict:** higher-genus Kummer cover/Jacobian transfer is negative; the
`p≡2 mod3` case even gives a bijective cover onto all E points (factor-base
images are just E points), and relation-generation exponents `n^{8/5}`/`n²`
are worse than both genus-2 and Pollard rho. No sub-rho or `n^{1/3}`
algorithm follows; practical non-Bernstein prime-field `O(n^{1/3})` ECDLP
remains open.
