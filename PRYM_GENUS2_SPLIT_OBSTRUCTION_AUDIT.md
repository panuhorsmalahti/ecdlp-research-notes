# Independent adversarial audit: genus-2 bielliptic split / Prym obstruction toy

Scope: `prym_genus2_split_toy.py`, `prym_genus2_split_output.txt`,
`PRYM_GENUS2_SPLIT_OBSTRUCTION_TOY.md` (plus `GENUS2_COVER_JACOBIAN_TOY.md`
for prior context). Read-only audit; the script was re-run and all counts,
controls, and arithmetic were independently recomputed (total runtime < 2 s
plus checks). No existing files were modified.

## Bottom line

**Sound as a negative obstruction toy; all reported numbers and formulas
verify exactly, and the obstruction argument is valid for homomorphisms over
`F_p`.** The script is honest that it only verifies the order equality
`#Jac(C)=n·n'` using exact point counts, not an explicit `(2,2)`-isogeny, and
it makes no algorithm/sub-rho/`n^{1/3}` claim. Issues found are minor wording
/ accounting points (notably "no nonzero `F_p`-morphism" should be "no
nonconstant `F_p`-morphism"; `O(p^2)` hides polylog factors; "random"
controls are seeded PRNG; the `E'` affine convention differs from the earlier
toy), none affecting the verdict.

## Verified items

- **Curves and quotients.** Expanding `g(x1+W^2)` with `g(x)=x^3+ax+b` gives
  `f(W)=W^6+3x1W^4+(3x1^2+a)W^2+(x1^3+ax1+b)`, monic degree 6; checked
  identically for both fixtures. `C` is smooth genus 2 (`gcd(f,f')=1` over
  `F_p`, checked for fixtures and all controls) and has two `F_p`-points at
  infinity because the leading coefficient `1` is a square. The involution
  `sigma:(W,Y)->(-W,Y)` has invariants `x=x1+W^2, y=Y`, giving
  `E:y^2=g(x)` (degree 2, branch points `W=0`, i.e. `±G`; infinity points are
  swapped, not ramified). The involution `tau=sigma∘iota:(W,Y)->(-W,-Y)` has
  invariants `u=W^2, v=WY`, giving `E':v^2=u·g(x1+u)`, a monic quartic
  (quartic leading coefficient `1` square => two `F_p`-points at infinity;
  verified by an independent cubic-model count). Both quotients are defined
  over `F_p` and have degree 2. `E` fixtures: T101 `G=(78,4)` lies on `E`,
  discriminant `45≠0`, `#E(F_p)=107` prime; T211 `G=(155,121)` lies on `E`,
  discriminant `202≠0`, `#E(F_p)=227` prime.
- **Exact counts / zeta formula.** For genus 2, with
  `e1=p+1-N1`, `e2=(e1^2-(p^2+1-N2))/2`, the Weil polynomial is
  `P(T)=1-e1 T+e2 T^2-p e1 T^3+p^2 T^4` (using `e3=p e1`, `e4=p^2`), so
  `#Jac(C)=P(1)=1-e1+e2-p e1+p^2`. Formula is correct. Independent direct
  counts (separate implementation, including Laurent/norm square test in
  `F_{p^2}`) reproduce every entry:

  | fixture | N1 (aff) | n'=#E'(Fp) (aff) | N2 (aff) | e1 | e2 | #Jac(C) | n·n' |
  |---|---:|---:|---:|---:|---:|---:|---:|
  | T101 | 116 (114) | 111 (109) = 3·37 | 10500 (10498) | -14 | 247 | 11877 | 107·111=11877 |
  | T211 | 224 (222) | 209 (207) = 11·19 | 45132 (45130) | -12 | 377 | 47443 | 227·209=47443 |

  `E'(Fp)` affine counts here include `u=0` (the point `(0,0)`), plus 2
  infinities; this matches the script and doc table (the earlier toy printed
  108/206 excluding `(0,0)`; consistent, just a different convention).
- **Random `x1` controls.** All six listed controls are valid affine
  `x`-coordinates on `E` (`g(x)` a nonzero square, so `y1≠0` and `C` stays
  smooth): T101 `(44, y=44)`, `(9, y=16)`, `(57, y=46)`; T211
  `(202, y=16)`, `(105, y=24)`, `(149, y=184)`. Recomputing with the same
  RNG reproduces `n' = 87, 99, 99` and `225, 217, 217`; all six satisfy
  `#Jac(C)=n·n'` and `gcd(n,n')=1`, and their `N1,N2` zeta counts were
  independently confirmed. They are deterministic seeded draws
  (`Random(20261215+p)`), i.e. reproducible pseudorandom controls, not an
  independent statistical sample. All controls also happen to have smooth
  `n'`, though only the fixtures' smoothness is used.
- **Split/isogeny claim.** The `(2,2)`-isogeny `Jac(C) ~ E × E'` is the
  standard bielliptic genus-2 theorem; the script does not construct it. The
  doc explicitly says the count equality is an order-level consistency check,
  not an explicit construction, and the output says "consistent with" the
  standard isogeny. That wording is honest and correct; there is no
  "isomorphic" overclaim.
- **Obstruction logic (valid, with nuances).**
  - For any group hom `psi:E(Fp)->E'(Fp)`, `|im psi|` divides
    `gcd(n,n')=1`, so `psi=0`. True. (Likewise any hom
    `E'(Fp)->E(Fp)` is zero, so both directions are homomorphically blocked
    at the `F_p`-point-group level.)
  - No nonzero `F_p`-isogeny/homomorphism `E->E'`: an `F_p`-isogeny preserves
    the Frobenius trace and hence `#F_p` points; `107≠111` and `227≠209`.
    Also true in reverse. Any nonconstant `F_p`-morphism between elliptic
    curves becomes an isogeny after translation, so none exists.
  - "Only isogenous, not isomorphic" does not weaken the obstruction. Any
    composition of group homomorphisms `E(Fp)->Jac(C)(Fp)->E'(Fp)` is a group
    hom `E(Fp)->E'(Fp)`, hence zero. If one uses the standard `(2,2)`-isogeny
    (`2`-power degree/kernel): all relevant `F_p`-point groups have odd order
    (`n`, `n'`, and `#Jac(C)=n n'`), so the isogeny has trivial kernel on
    `F_p`-points and equal finite orders; it induces an isomorphism
    `E(Fp)×E'(Fp) ≅ Jac(C)(Fp)`. Pullback of `Q∈E(Fp)` lands in the
    `E`-primary (Sylow-`n`) part; the projection to the Prym/`E'`/`n'`-part is
    zero (and `psi_*∘phi^*:E->E'` being nonzero would force `#E=#E'`,
    contradiction). The same conclusion follows from the group-theoretic
    composition argument even without knowing the isogeny explicitly.
  - The doc's scope caveat is right: non-homomorphic uses (and maps into
    extension-field point groups) are not ruled out by this toy. "Any map"
    is only killed if it is a group homomorphism; an arbitrary set map is not.

## Errors / corrections (minor, verdict unchanged)

1. **"No nonzero `F_p`-morphism between them exists" (doc §Obstruction) is
   imprecise.** Constant morphisms exist, and the zero morphism is a morphism.
   Replace with "no nonconstant `F_p`-morphism (equivalently no nonzero
   `F_p`-isogeny/group homomorphism) between them". Also keep the qualifier
   "over `F_p`": the argument only rules out `F_p`-defined isogenies/maps.
2. **"Smooth order" / "Prym variety" shorthand.** `n'=3·37, 11·19` are tiny
   (squarefree), so "smooth" and Pohlig–Hellman "easy" are true but standard,
   not implemented/tested here (doc already says "not implemented"). Strictly,
   `E'` is the second elliptic quotient and the Prym is the corresponding
   elliptic subvariety of `Jac(C)` (standardly identified/isogenous with
   `E'`); "Prym `E'`" is acceptable shorthand, "isogenous to the Prym" is
   more precise.
3. **Complexity wording.** `O(p)` and `O(p^2)` count coordinate scans/tests;
   each Legendre-symbol/Tonelli–Shanks test costs `O(log p)` (or
   `O(log^2 p)`) field operations, so bit-operation/field-op totals are
   `O(p·polylog p)` and `O(p^2·polylog p)`. The stated polynomial exponents
   and the toy-only conclusion are unchanged; memory `O(1)` is true.
4. **Control sampling robustness.** The script accepts any `x` with
   `sqrt_mod(g(x))` non-`None`, including `g(x)=0` (a 2-torsion `x`). That
   would make `C` singular (`W=0` a double root) on an even-order curve. Here
   `E(Fp)` is odd prime order, so `g` has no roots in `Fp` and all six
   controls have nonzero `y`; latent only. Also label the controls as seeded
   pseudorandom, not independent random draws.
5. **Output line "No homomorphic Prym->E or E->Prym point-DLP transfer"**
   should explicitly say "over `F_p` in these coprime-order fixtures"; as a
   global claim over all fields/maps it would be too broad. The doc's
   "Over `F_p`" bullet is properly qualified.

## Proved vs heuristic

**Proved / directly verified:** curve/quotient equations and smoothness;
two `F_p` infinities for `C` and `E'`; exact point counts `N1,N2,n'` and all
zeta arithmetic; `#Jac(C)=n·n'` for fixtures and six controls; primality of
`n`, factorization/coprimality of `n'`, validity of control `x1` on `E`;
group-theoretic triviality of Hom between coprime-order `F_p` groups;
absence of nonconstant `F_p`-morphisms/isogenies `E↔E'`; no Jacobian
arithmetic, relation collection, linear algebra, preprocessing, or per-target
solver in the script, and no algorithm-complexity claim.

**Cited standard / not verified by this toy:** the `(2,2)`-isogeny
`Jac(C) ~ E × E'` itself (only its order consequence is checked; its
explicit construction is not in this script); Pohlig–Hellman easy DLP on
`E'` (not implemented); general "non-homomorphic uses are open" (a negative
scope statement, not a theorem about all possible attacks); the six controls
are finite seeded pseudorandom evidence, not a proof for all `x1`.

## Short summary

All numerical claims reproduce independently: T101 `#C(Fp)=116`, `n'=111`,
`#C(Fp²)=10500`, `e1=-14, e2=247`, `#Jac=11877=107·111`; T211
`#C(Fp)=224`, `n'=209`, `#C(Fp²)=45132`, `e1=-12, e2=377`,
`#Jac=47443=227·209`; six valid controls all satisfy the equality and
coprimality. The obstruction to homomorphic `F_p`-point transfer is correct
and even stronger than stated (composition of homomorphisms and the odd-order
isomorphism argument both give zero). Only wording/bookkeeping caveats above;
the negative result and its limited scope are honest.
