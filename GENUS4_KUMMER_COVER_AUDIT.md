# Independent adversarial audit: genus-4 Kummer cover toy

Scope: `genus4_kummer_cover_toy.py`, `genus4_kummer_cover_output.txt`,
`GENUS4_KUMMER_COVER_TOY.md`. Read-only audit; existing files untouched.
Independent inline Python re-enumerated E and C for p=101 and p=211 (~0.005 s),
reproduced the 5000-trial quartic histogram with the same seed (~0.08 s), and
computed the exact quartic root-count distribution over F_101.

## Bottom line

**Sound as a negative toy/model experiment. Point counts, labels, map
bijection, histogram and all cost-model exponent algebra are correct; no
exponent error and no false DLP claim.** Three minor wording/constant defects
were found (a non-bielliptic justification that is a non sequitur, an
`N_img~p/2` constant that conflates x-orbits with E-image points, and
"cyclic over F_p" / factor-up-to-isogeny precision). None changes any number,
exponent, or the negative verdict. Objective unchanged.

## Verified items

- **Fixtures/curve:** For T101 (p=101, a=59, b=6, G=(78,4)) and T211
  (p=211, a=166, b=158, G=(155,121)): discriminants `4a^3+27b^2 mod p` are 45
  and 202 (nonzero, E smooth); G lies on E; exact enumeration gives #E(F_p) =
  107 and 227, both prime, and ord(G)=107, 227, so G is a generator and n is
  correct. The degree-9 `f(W)` is squarefree for both fixtures (checked
  `gcd(f,f')` at all W); cubic `x^3+ax+b` has 0 roots in F_p for both, so no
  rational 2-torsion. p=101,211 are not 3, and y1=4,121 are nonzero, so the
  branch points P1, -P1, O are distinct and ramification is tame.
- **Map/genus:** `phi(W,Y)=(x1+W^3,Y)` is a degree-3 cover defined over F_p.
  Over a closure, W=0 is totally ramified at P1 and -P1, and at O
  `ord_inf(W)=-2`, `ord_inf(Y)=-9`, giving one point above O with e=3.
  Riemann-Hurwitz: `2g(C)-2 = 3(2*1-2) + 3*(3-1) = 6`, so g=4; the odd-degree
  hyperelliptic model has one rational point at infinity. `phi^*` on
  Jacobians is injective (`Nm o phi^* = [3]`, finite kernel), so Jac(C) has E
  as a factor up to isogeny and a 3-dimensional Prym complement.
- **T101 counts/labels:** independent enumeration gives C affine = 106, total
  = 107 = #E, distinct E x-images = 53 = E affine x-orbits = (107-1)/2.
  Since gcd(3,100)=1, cubing is bijective on F_101; each affine E point has
  exactly 1 preimage (checked fiber sizes all 1), so `phi: C(F_p)->E(F_p)` is
  a bijection including O. Output/doc statements correct.
- **T211 counts/labels:** independent enumeration gives C affine = 230, total
  = 231, x-images = 39 of 113 E affine x-orbits, as printed. Check: 71 cube
  values in F_211 incl. 0; x=x1 contributes 2 affine C points; 38 further
  x-images each have 3 W values (3 cube roots) and 2 Y signs, giving
  `2 + 38*6 = 230`. Image on E is 39*2 = 78 finite points (no 2-torsion),
  79 incl. O. Fiber sizes over image E points are 3 (generic) or 1 (above
  `+-P1`), consistent with the geometric degree 3. `39/113 = 0.345`, about
  1/3.
- **Quartic histogram:** rerun reproduces `[1849,1674,1225,30,222,0]`;
  bins 0..4 sum to 5000 (index 5 is an unused allocation). Code samples
  `c0..c3` uniformly and counts distinct roots `w in F_p` (no multiplicity
  bug). Exact random-monic-quartic root-count distribution over F_101
  (combinatorial count of factorization types) is
  `[0.37254, 0.33820, 0.24522, 0.00480, 0.03924]`; observed frequencies
  `[0.3698, 0.3348, 0.2450, 0.0060, 0.0444]`, z-scores
  `[-0.40,-0.51,-0.04,+1.22,+1.88]`. Plausible (k=4 is a mild +1.9 sigma
  fluctuation; exact P4 = C(101,4)/101^4 = 0.03924, not 1/24 = 0.04167).
  Limiting distribution `[3/8,1/3,1/4,0,1/24]` matches; the doc's
  "finite-field correction ~0.040" is a fair rounding of 0.03924.
- **Cost model algebra:** conditional on splitting ~1/g! and uniform
  conditional hit `(B/N)^g`: attempts/relation `g!(N/B)^g`; B relations
  `B * attempts = g! N^g / B^{g-1}`. Sparse `B^2` balance gives
  `B^{g+1} ~ N^g`, `B ~ N^{g/(g+1)}`, total `N^{2g/(g+1)}`. Dense `B^3`
  balance gives `B^{g+2} ~ N^g`, `B ~ N^{g/(g+2)}`, total `N^{3g/(g+2)}`.
  Values: g=2 sparse 4/3, dense 3/2; g=3 sparse 3/2, dense 9/5; g=4 sparse
  8/5, dense 2. Limits to 2 and 3 as g grows. Generic Jac rho is
  `p^{g/2}=n^{g/2}`; for g=4, `p^2 ≈ n^2` (doc writes `=`), both far above
  `sqrt(n)` and `n^{1/3}`. All printed/table exponents correct.
- **Caveats:** the toy explicitly disclaims full genus-4 Jacobian/Cantor
  arithmetic, random Jacobian-class sampling, and end-to-end DLP relations;
  labels the splitting/uniformity model heuristic; states density for
  p=1 mod 3 affects only a constant; disclaims sub-rho/`n^{1/3}` and
  cryptographic scaling. These caveats are honest and prominent.

## Errors / corrections (none change the verdict)

1. **Non-bielliptic justification (logic gap, conclusion generically true).**
   "Jac(C) has E as a factor ... plus a 3-dimensional complement" does not
   imply C is non-bielliptic (a genus-2 bielliptic curve also has an elliptic
   factor). Correct statement: for these equations C is hyperelliptic with
   `Aut(C)` containing `tau:(W,Y)->(zeta_3 W,Y)` and the hyperelliptic
   involution `iota`; generically the 10 branch points have reduced
   automorphism group `C_3`, so `Aut(C) = <tau,iota> ~= C_6`, whose unique
   involution is `iota` with quotient `P^1` (genus 0). A degree-2 map to genus
   1 would give another involution, so C is non-bielliptic generically. This
   is not proved or checked for the two fixtures, but holds on a generic
   member. Also write "up to isogeny" for `Jac(C) ~ E x Prym_3`, and note
   that for p=2 mod 3 the deck `C_3` is only geometric (zeta_3 not in F_p);
   the cover and isogeny factor are still defined over F_p.
2. **Minor constant error in output header:** "`N_img ~ p/2 distinct E
   images`" is not the right count. Including O, actual distinct E-image
   points are 107 = n for T101 (p=2 mod 3) and 79 ≈ n/3 for T211 (p=1 mod 3);
   `p/2` describes x-orbits, not E points. Correct general statement is
   `N_img = Theta(n) = Theta(p)` (≈n for p=2 mod 3, ≈n/3 for p=1 mod 3), as
   the MD correctly says. No exponent changes since both are Theta(n).
3. **Benchmark nuance:** `p^{g/2}=p^2` is the generic rho for the full
   4-dimensional Jacobian, but the split `E x Prym_3` lets an attacker use
   rho on E (`n^{1/2}`) and on the 3-dimensional Prym (`n^{3/2}`). This is a
   sharper benchmark than `n^2`, still worse than `n^{1/2}`. The doc's `p^2`
   comparison is correct but conservative; conclusion unchanged.

## Proved/verified vs heuristic

- **Exact/verified here:** fixture arithmetic, smoothness, E orders and
  generator property, C affine/total counts, x-image counts, E-image counts,
  bijection for T101, fiber multiplicities, histogram reproduction and exact
  F_101 distribution, RH/genus, ramification, norm-pullback identity, and the
  algebra of all exponent balances.
- **Heuristic/unproved or out of scope:** divisor splitting probability
  `~1/g!` and conditional independence/uniformity of degree-g divisor images
  (model only); density `~1/3` for p=1 mod 3 is a heuristic supported by one
  fixture (39/113), not a theorem; no genus-4 Jacobian/Cantor arithmetic,
  Divisor reduction, relation collection or end-to-end DLP is implemented;
  generic non-biellipticity is an argument, not an executed check; the
  earlier genus-2 toy numbers are cited from prior work, not re-audited here;
  cryptographic-scale and ECDLP implications are outside this toy.

**Audit verdict:** ACCEPT with minor textual corrections; negative
higher-genus transfer conclusion and the "no sub-rho/n^(1/3)" verdict stand.
