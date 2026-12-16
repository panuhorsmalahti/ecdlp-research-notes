# Adversarial audit: Hessian model decomposition option

Date: 16 Dec 2026
Audited: `HESSIAN_MODEL_DECOMPOSITION_OPTION.md`, `hessian_model_decomposition_toy.py`,
`hessian_model_decomposition_output.txt`, `RESEARCH_LOG.md` Sec. 258.
No existing file was modified; only this audit was created.

## Verdict

**The negative/constant-factor verdict stands.** The Hessian chord-tangent law,
the F_p 3-torsion obstruction, the invariant `u=(X+Y)/Z`, the `H3`/`H4` degree/term
counts, the toy exactness checks and the F4 comparison are essentially correct.
No sub-rho, `O(n^(1/3))`, or ECDLP claim is made. However, the extension
classification contains two real errors/omissions (C1-C2 below), the report's
timing table does not match its captured output (C4), and the output has a
wrong printed `aH,bH` line (C3). The classification corrections make Hessian
extension costs worse, not better.

## Verified items

- **Curve/group law.** `H_d` smooth iff `d^3 != 1` (char != 3); `det Hess(F)=
  216(1-d^3)XYZ` on the curve; flexes are exactly `XYZ=0`; `O=(1:-1:0)` is a
  flex with tangent `X+Y+dZ=0`; negation is `(Y:X:Z)`; `l(P,Q)` is the polar
  `(1/3)dF_P(Q)`; `F(P+tQ)=3t[l(P,Q)+t l(Q,P)]`; the addition formula has
  exactly 6 monomials per coordinate (bidegree (2,2), total degree 4), and the
  degree-4 doubling formula is correct (checked symbolically and on all `69^2`
  pairs of `H_2/F_59`, plus 5000 random full-group associativity triples).
- **Torsion/divisibility.** The 9 geometric flexes are `E[3]`; rational flexes
  are 9 for `p=1 mod 3` and 3 for `p=2 mod 3`. Independent scan/theorem check:
  1110 smooth `d` across the 24 primes `5<=p<=101`, zero violations of
  `3|#H`, zero violations of `9|#H` for `p=1 mod 3`, zero prime orders >3.
  `H_0/F_11` order 12 histogram and exhaustive `12^3` associativity pass;
  flex counts for `p=13,31,11,59` match; `H_2/F_59` order `69=3*23`, generator
  `G=(1,29,20)` order 23, exhaustive `23^3` subgroup associativity and 300
  full-group triples pass.
- **j-map/conversion.** `j(H_d)=27d^3(d^3+8)^3/(d^3-1)^3` matches the displayed
  short-Weierstrass conversion for all smooth `d` at `p=7,11,13,31,59,101` and
  over Q; degree 12; `#j(H_d)(F_101)=50`, `j(T101)=36` not in image;
  `#j(H_d)(F_31)=3` and `j(E)=30` in image. Projective/affine conversion verified
  on all points for several `(p,d)` (at `H_2/F_59`, forward on all 69, affine
  inverse on 68; `O` maps to `(0:1:0)`). `u=(X+Y)/Z`, `u=A/(x+9d^2)-d`,
  `x_s=A/(u+d)-9d^2`, fiber `{P,-P}`, and the branch value `u=-d` at `O` are
  correct (`4(1-d^3)!=0` in the `(U,W,Z)` cubic).
- **Polynomials/counts.** `S3` generic 13 terms/degree 4/deg-per-var 2,2,2;
  fixed target 9/4/2,2. `H3` generic 20 terms/degree 5/2,2,2 for generic
  `d!=0,1` (d=0 drops to 9 terms, still degree 5; d=1 is singular); fixed target
  9/4/2,2. `S4` and `H4` fixed target both 125 terms/degree 12/deg-per-var
  4,4,4. Independently verified `H4` is a nonzero scalar times
  `prod(u_i+d)^4(T+d)^4 S4` after the Mobius substitution at `p=13,31,59,101`.
  Chain intermediate counts (20/degree 5 and 9/degree 4 vs 13/4 and 9/4) match.
- **Exactness tests.** All four reported `(m,B,S,T)` fixtures match output:
  ordered tuples 4/8/9/27, zero-iff-truth 4/4,8/8,9/9,27/27, zeros 1/3/2/9,
  outside-subgroup `T_u=0` zeros 0. Group-law truth is not circular with the
  polynomial check (polynomials are derived from `S3`/Mobius conversion;
  truth uses `hp_add`/signs). `F_{31^2}` track: `E:y^2=x^3+3x+11` order 37 prime,
  trace -5, `j=30`; `H_3` short model `y^2=x^3+17x+9`, order 27; `#E(F_{31^2})`
  `=999=9*111`; `w^2=3`; `u=(0,3)`, `u^2=(27,0)`, `u^3=(0,19)`; all 37 images,
  distinct/order 37, conversion/curve checks, all 1369 homomorphism pairs and
  300 associativity triples pass. All 18 subgroup u-orbits have zero w-component;
  the `H3` exactness fixture is 4/4 (zeros/truth 2/2). Fp2 arithmetic/inversion
  formulas are correct for nonsquare `ns=3`.
- **psi3 / examples.** `psi3=3x^4+6ax^2+12bx-a^2`; profiles verified:
  T101 `(101,59,6)` order 107 trace -5 `j=36` `[4]`; `(31,3,11)` order 37
  trace -5 `j=30` `[1,1,1,1]`; `(13,4,1)` order 19 trace -5 `j=3` `[1,3]`;
  `(7,3,5)` order 7 trace 1 `j=3` `[1,3]`. T101 Frob order 8, full E[3] only
  over `F_{101^8}` is correct; no `F_{101^2}` 3-isogeny line.
- **F4/proxy.** All non-timing F4 fields in the report table match captured
  output: direct W/H sizes (qdim/basis/rows/maxcols) and terms; chain qdim
  15 vs 12 at `m=3,B=3`, basis 43/38, rows 234/206, cols 114/101; direct
  qdim 10 both; all runs complete/timeout False. Projective sizing counts
  `5m-6` vars and `4m-3` eqs, dense proxies 35 and 220, and the cited
  projective-Edwards 32/33 timeout and affine-Edwards 8/9 degree<=5 match
  their source files.
- **Scope/claims.** Negative verdict and stopping rule are explicit; no
  `O(n^(1/3))`/sub-rho/ECDLP claim appears in report/script/output.

## Corrections and qualifications

### C1 (major math error): the `[1,3]` row's quotient claim is not general

Lines 124 and 130-131 say the rational 3-isogeny quotient of every unipotent
`[1,3]` curve has `Frob=-I` and is Hessian over `F_{p^2}`. False in general.
Counterexamples, both prime-order/no rational 3-torsion:

- `p=7, E:y^2=x^3+3`: `#E(F_7)=13` prime, trace `-5`, `j=0`, `psi3` profile
  `[1,3]`. Then `#E(F_{7^2})=13(2*7+2-13)=13*3=39`, not divisible by 9.
  Every Hessian over `F_{7^2}` has order divisible by 9, and every `F_{7^2}`-
  isogenous curve has the same `F_{7^2}` order 39. So **no** Hessian model
  exists over `F_{7^2}` even after a 3-isogeny. The only order-13 class over
  `F_7` is `j=0` with `[1,3]`, so the quotient stays `[1,3]`; the curve needs
  `F_{7^6}` (Frob order 6 on E[3]).
- `p=13, E:y^2=x^3+x+6`: `#E(F_13)=13` prime, trace 1, `j=9`, `[1,3]`;
  `#E(F_{13^2})=13*15=195`, again not divisible by 9. The two order-13 classes
  (`j=9,2`) both have profile `[1,3]`; no split `[1,1,1,1]` quotient exists.

The report's chosen examples `(13,4,1)` order 19 and `(7,3,5)` order 7 are the
favorable subcase: `p+1+a=9` (so `9|#E(F_{p^2})`) and a `j=0` `[1,1,1,1]`
3-isogenous class exists, giving the scalar `-I` quotient. Correct statement:
`[1,3]` always has unique invariant line and Frob order 6 (so E itself is
Hessian over `F_{p^6}`); the 3-isogeny quotient is Hessian over `F_{p^2}` only
when that quotient becomes scalar `-I` (at minimum `9|#E(F_{p^2})`, i.e.
`9|(p+1+a)`, is necessary; failure rules out any `F_{p^2}`-isogenous Hessian).
Otherwise the quotient remains unipotent and `F_{p^6}` is needed. The toy never
constructs a 3-isogeny quotient, so this was untested text.

### C2 (major math omission): factor pattern `[2,2]` is missing from the classification

The table (lines 121-131) lists only `[1,1,1,1]`, `[1,3]`, `[4]`. A fourth
prime-order class exists: `psi3` factor pattern `[2,2]`, Frob charpoly
`T^2+1` over `F_3`, order 4, `F^2=-I`, `p=1 mod 3`, trace `a=0 mod 3`.
Example: `p=7, E:y^2=x^3+x+1`: `#E(F_7)=5` prime, trace 3, `j=1`,
`psi3=[2,2]` (gcd degrees 0/4). `#E(F_{7^2})=55` is not divisible by 9;
`#E(F_{7^4})=2475=9*275`, and `Frob^4=I` on E[3], so E has full E[3] and a
direct Hessian model only over `F_{7^4}` (4x extension). There is no `F_7`
rational 3-isogeny (no invariant line); `F_{7^2}` cannot host a Hessian model
at all since 9 does not divide 55. Add this row/class; `[1,1,2]` is impossible
for prime-order/no rational 3-torsion curves. (Also line 125/output 1126 quote
`T^2-T+2` for `[4]`; that is specific to T101; the other order-8 class has
`T^2+T+2`.)

### C3 (implementation/output print bug): wrong `aH,bH` values printed

Output line 144 and script line 1432 print
`aH=aE*u^4=(16,0), bH=bE*u^6=(29,0)`. The code prints `u^4=(16,0)` and
`u^6=(29,0)` without multiplying by `aE=3, bE=11`. Correct values are
`aH=(3*16 mod 31,0)=(17,0)` and `bH=(11*29 mod 31,0)=(9,0)`, matching line 141
(`y^2=x^3+17x+9`). Curve checks use `weier_params_from_d`, so verification is
unaffected; only the print line is wrong; report line 133 does not repeat it.

### C4 (reproducibility/timing): report table times do not match captured output

Reruns (direct in project dir and temp copy with `f4_chain_scaling_toy.py`,
`python -B`) give 177 lines identical after stripping timing lines; total
runtime lines 1.13-1.16 s, wall ~1.33-1.34 s vs captured 1.387 s. Non-timing
output is deterministic; timing lines vary. Report table times (lines 197-204)
are roughly half of captured output times:

| system | report table | captured output |
|---|---:|---:|
| W/H direct `(3,2)` | 0.009 / 0.009 | 0.019 / 0.018 |
| W/H chain `(3,2)` | 0.016 / 0.019 | 0.033 / 0.035 |
| W/H direct `(3,3)` | 0.044 / 0.055 | 0.082 / 0.087 |
| W/H chain `(3,3)` | 0.154 / 0.279 | 0.275 / 0.423 |

Line 209's `0.055 vs 0.044 s` similarly should be `0.087 vs 0.082 s` (captured;
rerun 0.057/0.069 flips order within noise). Line 206's nonreachable range
`0.000-0.020 s` exceeds captured W direct m3 B2 time `0.021 s` (rerun 0.011-0.018).
Fix table to captured values or label as a different run; call the non-timing
results deterministic, not the timings.

### C5 (domain): `char k != 3` is insufficient for Sections 2-4

Line 18 says `char k != 3`, but `A=12(d^3-1)`, inverses `A^{-1}`, `(3A)^{-1}`,
the affine inverse, and `X=(u+w)/2,Y=(u-w)/2` require `char k != 2` as well.
All toy primes are `>=5`; state `char k != 2,3` (or `p>=5`) for the
Weierstrass/Hessian conversion, `u`, `H3`, and `H4` claims.

### C6 (cost overstatement/terminology): extension cost claim and "field size"

Lines 133/222 and output line 169 say the extension track costs at least 2x
field dimension / `2x-8x field size`. In the favorable quadratic-twist subcase
`d in F_p` (the actual `[1,1,1,1]` p=31 toy), the x-only `H3/H4` coefficients
and all 18 subgroup `u`-values lie in `F_p` (0 non-Fp u-values), so the x-only
decomposition system itself needs **no** `F_{p^2}` arithmetic; only the actual
point coordinates/w-components, projective model/group law and twist
isomorphism require `F_{p^2}`. Qualify the >=2x cost as applying to the full
Hessian point/projective system or generic `d in F_{p^2}\F_p`; note the
descended x-only system is just a Mobius-transformed Weierstrass system (no
gain). Also "field size" is wrong terminology: `F_{p^2}` has `p^2` elements;
the factor 2/4/6/8 is the extension degree/field dimension. With C1-C2 the
possible extension degrees are 2 (`[1,1,1,1]`, good `[1,3]`), 4 (`[2,2]`),
6 (bad `[1,3]`, direct), 8 (`[4]`). Code `Fp2.mul` uses 4 general mults plus
multiply by `ns` (Karatsuba would use 3); inversion uses one base inverse plus
several base mults, not just one mult.

### C7 (minor wording/implementation errors)

- Line 145: determinant `(X_i,Y_i,1)` equals **`-1/2`** times determinant
  `(u_i,w_i,1)`, not `+1/2`; zero/collinearity condition is unchanged.
- Output line 22 / script line 911: "the lower generic total degree vs S3" is
  backwards: `H3` total degree is 5 vs `S3` 4 (higher, not lower); the drop
  from the naive cleared degree 6 is because `psi3(-9d^2)=0` identically.
- `H3` "generic" 20 terms is correct for generic `d!=0,1`, but at `d=0` it has
  9 terms (still degree 5); table header should keep "generic."
- Line 210: fatal "e.g. when `u3=T` or `u1=u2`" should be **and**: a common
  root `s=-d` of both chain equations needs `u1=u2` and `u3=T`. Verified at
  `p=59,m=3,B=3,T=36 in S`: the 3 extra chain lifts are
  `(u1=u2 in S, s=-d, u3=36)`. These projected tuples also satisfy direct
  `H4` (`H4(u,u,T)=0`), so they are degenerate cancellation decompositions
  (`P1-P2=O`, `u(O)=-d`), not false positives of the direct system; they are
  extra intermediate lifts relative to the finite-`s` Weierstrass chain.
  Saturation/avoidance removes overhead but also drops these degenerate
  cancellations; wording should reflect this.
- Projective proxy output lines 129-132 / script line 1366 print
  `max_terms=max(4,B+1,6)`: as a dense polynomial in `(X,Y)`,
  `L_S(X+Y)` has `(B+1)(B+2)/2` terms (`B=3` gives 10, not 4; max terms 10,
  not 6). Dense proxies 35/220 are unaffected because max degree remains 3.
  For `m=2` with fixed affine target, the collinearity determinant has degree
  2 (6 terms); "degree 3, 6 terms" holds for `m=3` with a projective
  intermediate state. The 9-var/9-eq projective Hessian chain is a different
  circuit from the benchmarked 4-var/5-eq x-only Hessian chain; comparing it
  to the Weierstrass 4/5 x-only chain is apples-to-oranges (the x-only Hessian
  chain is 4/5, with the 20-term/degree-5 intermediate).
- Line 100 "both directions on all 69 points": forward map on all 69;
  affine inverse on the 68 affine points; `O` maps to the point at infinity
  and is outside the affine inverse branch.
- Line 129 "equivalently a quadratic twist of an F_p-Hessian": only the
  subcase `j(E)` in the `F_p` Hessian j-image; otherwise `d in F_{p^2}\F_p`
  (the report's "or" clause notes this, but "equivalently" is too strong).
- Line 191 "same curve/subgroup/targets": exactness fixtures use targets from
  seed `+100+B` (`T_u=39,41,41,34`), F4 fixtures from seed `+500+B`
  (`T_u=50,24,38,36`); W/H pairs share the same target, and S values match.
- Exactness scope: exhaustive only over four chosen fixtures (`S,T`) and one
  `F_{31^2}` fixture, not all factor bases/targets; repeated factor use makes
  target-in-S diagonal tuples trivially true (allowed by truth test);
  extension curve/homomorphism checks cover only the 37-point cyclic image
  (O skipped in conversion loop), not all 999 points of `H(F_{31^2})`; the
  `F_{31^2}` toy evaluates `H3` only on F_p-descended u-values and does not
  test genuine `F_{p^2}\F_p` coordinates. The report mostly states these
  caveats, but summary wording should not imply broader exhaustive coverage.
- `orbit_sum_reach_u` is an unused stub (`pass`); harmless. `Sx` in the
  exactness loop is unused; harmless.

## Bottom line

Negative verdict holds: no decomposition degree/support gain, direct fixed-target
`H4` matches `S4` (125 terms/degree 12), F4 sizes comparable, and extension/
isogeny restrictions are real. Correct the two classification omissions/errors
(`[1,3]` quotient not always scalar; add `[2,2]` needing `F_{p^4}`), the report
timing table, output line 144 `aH,bH`, domain/cost wording, and the minor
sign/`max_terms`/saturation wording before treating the document as final.
