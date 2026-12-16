# Independent audit: `NONABELIAN_COVERS_OPTION.md` (+ toy script/output, RESEARCH_LOG §243)

Audited files: `NONABELIAN_COVERS_OPTION.md`, `nonabelian_covers_toy.py`,
`nonabelian_covers_output.txt`, `RESEARCH_LOG.md` §243 (lines 6302–6316).
**Verdict: negative/stopped verdict stands; mathematics and implementation checks pass.
Only minor wording/runtime corrections are needed; none affects the conclusion or the
"No O(n^(1/3))/ECDLP claim" disclaimer.**

## Verified independently

- **S3 cover and Galois property.** For `D: w^2=x-x1` and
  `C: z^3=(w-c)/(w+c), w^2=x-x1, y^2=g(x)`, `r:(w,y,z)->(w,y,omega z)` and
  `sigma:(w,y,z)->(-w,y,1/z)` preserve the equations (`h(-w)=1/h(w)`), satisfy
  `r^3=sigma^2=1`, `sigma r sigma=r^-1`, and give 6 distinct automorphisms over
  `F_p` (`p=1 mod 3`), hence a Galois S3 cover `C->E`. `C/A3=D` is genus 2;
  `C/<sigma>=X` has `a=z+1/z`, `a^3-3a=R(x)`, with discriminant
  `-432 c^2 (x-x1)/(x-x1-c^2)^2` square class `x-x1` since `-3=(2 omega+1)^2`.
- **Branching, R-H, genus/Prym.** Branch points: `P1,-P1` (`e=2`, transposition
  inertia, 3 C-points each; `h=-1` is a cube); two points `Q1,Q2` over
  `x=x1+c^2` (`e=3`, 3-cycle inertia, 2 C-points each at `z=0,infinity`); no
  other branch points (`O` unramified). `2g(C)-2=3+3+4+4=14 => g(C)=8`,
  `dim Prym=7`; `X` genus 4, `D` genus 2.
- **Representation decomposition.** `H^0(D)=H^0(C)^{A3}=1+eps` gives
  `m_eps=1`; `H^0(X)=H^0(C)^{<sigma>}=1+rho^{<sigma>}` with dimension 4 gives
  `m_rho=3`; hence `H^0(C)=1+eps+rho^3` (dimension `1+1+2*3=8`),
  `A_rho~B^2` with `dim B=3`, `J(C)~E x E' x B^2`, `Prym~E' x B^2`.
- **Exact point counts/orders.** Independent field enumeration with direct
  exponentiation (not the norm-character shortcut) reproduced all counts:
  T31 `#C=(40,1012,29200)`, `#D=(40,1004,29776)`; T37
  `#C=(40,1492,51784)`, `#D=(32,1468,50978)`. `P_E`, `P_E'` and `P_B`
  coefficients, `#B` values/factorizations, `#J` and `#Prym` all match:
  T31 `#J=1,125,670,809,600`, `#Prym=27,455,385,600`;
  T37 `#J=3,905,332,625,025`, `#Prym=125,978,471,775`.
  Extracted `P_B` satisfies the reciprocal Weil form and its roots in `T`
  have modulus `1/sqrt(p)` (consistent with a genuine abelian threefold `B`).
  "Exact orders" remain conditional on the standard `P_C=P_E P_E' P_B^2`
  decomposition because only `N1,N2,N3` are used; the document already
  explicitly caveats this extraction as a consistency check, not independent proof.
- **Fiber splitting and targets.** Direct enumeration gives T31
  `identity 5/37, 3-cycle 12/37, transposition 20/37` and T37
  `5/27, 8/27, 14/27`; branch fibers `2x3` and `2x2`; `N_img=9` in both;
  all non-branch class checks match `(C,D,X)` = `(6,2,3),(0,2,0),(0,0,1)`.
  `N_img=9` is nonempty images only (5 split incl. `O` + 4 branch images).
  Targets/controls verified: T31 `17G=(24,5)` transposition, 0 C-lifts, 1
  cubic root; `10G` splits, `3G` non-lift. T37 `17G=(22,9)` identity, 6
  C-lifts; `14G` splits; `2G` non-lift (3-cycle). S3 action relations hold
  and 36/40 points are noncommuting.
- **Gcd/homomorphism obstruction.** In both fixtures `gcd(n,#Prym)=1`
  (`41` vs `31*29760^2`; `31` vs `39*56835^2`). Since `n>6` is prime and the
  splitting isogeny has degree supported on primes `2,3 | |G|=6`, the actual
  Prym also has `n` not dividing its `F_p`-point order, so no nonzero group
  homomorphism `E(F_p)->Prym(F_p)` exists; `E(F_p)` is the full `n`-primary
  part of `J(C)(F_p)`. Split probability `1/|G|=1/6` and fiber table are correct.
- **A4 theory and dihedral control.** `(2,2,3)` cannot generate A4 and product
  1 fails (two involutions lie in `V4`); minimal generating type `(2,3,3)` exists
  and gives `2g-2=6+8+8=22 => g=12`, Prym dim 11, split `1/12`;
  `H^0=1+chi+chi^2+rho_3^3` (dim 12), `A_3~B^3` with `dim B=3`, cyclic C3
  quotient `C/V4` genus 3 with Prym dim 2. `S3=D3` serves as dihedral control.
- **Costs/rho/scope.** Relation formula gives exponents `2g/(g+1)` sparse and
  `3g/(g+2)` dense: S3 g8 `16/9=1.778` and `12/5=2.4`; C2 g2 `4/3,3/2`;
  C3 g4 `8/5,2`; A4 g12 `24/13=1.846`, `18/7=2.571`. Generic rho
  `sqrt(#group)` is `n^4` for J (dim8), `n^3.5` for Prym (dim7), `n^1.5` for
  B (dim3), `n^0.5` for `E,E'`; `N_img~n/6` changes only constants.
  Script performs no genus-8 Jacobian/Prym arithmetic and no end-to-end DLP;
  no `O(n^(1/3))` or ECDLP improvement claim is made.

## Corrections / minor wording issues

1. **Runtime:** doc says `~0.8 s` (lines 4 and 477), but output says `0.480s`;
   direct rerun took `0.444s` (`0.58s` wall incl. shell) and another run `0.581s`.
   Output matches `nonabelian_covers_output.txt` line-for-line except timing
   lines 24, 44, 91. Change wording to `~0.5 s` (or `0.4-0.6 s`).
2. **S3 noncommuting exceptions (lines 365–366):** the parenthetical
   "points with `z=±1` fixed by `r`" is wrong. `r` fixes `z=0` and `z=infinity`
   (not `z=±1`). The 4 commuting/non-noncommuting exceptions are exactly the
   four `C(F_p)` points above `Q1,Q2`: `(w=c,z=0)` and `(w=-c,z=infinity)` for
   the two `y`-signs. The count `36/40` and all relations are still correct.
3. **Overbroad rho phrasing (line 463):** "every available rho cost exceeds
   `sqrt(n)`" overlooks the elliptic factors `E` and `E'` whose rho costs are
   `sqrt(n)`/`sqrt(n')` (order `sqrt(n)`). Only the genuinely new/nonabelian
   blocks exceed it: `B n^{1.5}`, Prym `n^{3.5}`, J `n^4`. The verdict summary
   at lines 37–39 states this correctly; reword line 463 to "every new/nonabelian
   factor rho cost exceeds `sqrt(n)`".
4. **General cyclic-character sentence (line 140):** "Frobenius either preserves
   or pairs `chi, chi^{-1}` when `p∤m`" is false for general cyclic `C_m`
   (`chi -> chi^p`, orbit length can exceed 2). It does not affect the S3/A4
   cases (`m=2,3` or trivial characters); phrase it as `chi -> chi^p` orbits.

## Verdict

No mathematical, implementation, or stopping-rule defect found. The S3 toy is
correct, reproducible, deterministic (up to timing), and honestly scoped; A4 is
clearly theory-only; costs exceed rho and cyclic baselines; the negative/stopped
verdict stands. Existing files were not modified; only this audit was created:
`NONABELIAN_COVERS_AUDIT.md`.
