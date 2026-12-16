# Torsion-divisor probe: triple check and direction assessment

Date: 16 Dec 2026. Scope: ordinary prime-field residual-collision collision-energy
probe in `TORSION_DIVISOR_MAPS_OPTION.md`. This note records three independent
checks and answers whether the direction merits further work.

## Check 1 - original report and deterministic output

- Original report: 24 torsion-derived maps (`psi_m`, `xpart`, `logder`,
  products/quotients/powers) on `T101,T211,T1009` and three small controls,
  exact pole degrees `D=3..72`, full known-label orbit diagnostics.
- Original deterministic output has 393 lines, seed `20261215`.
- Reported primary `C/n`: T101 `0.617-1.458`, T211 `0.758-1.154`, T1009
  `0.916-1.080`.
- Exact branch identity is stated and checked:
  `C=sum_b b(b-1)=sum_h z_h=sum_(h,c) Z_(h,c)` and `0<=Z<=R<=2D`.
- Saturation requires `avgR=Theta(D)` and `sat_frac=Theta(1)`. Observed
  `avgR` is `O(1)` and `sat_frac~1/D`.

## Check 2 - independent audit

Audit file: `TORSION_DIVISOR_MAPS_AUDIT.md`.

- Temp-copy rerun: `29.343 s` internal / `29.55 s` wall vs recorded
  `29.698 s` / `29.89 s`; all 393 lines identical except timing.
- Independent verification of division polynomials and recurrences, exact pole
  degrees, branch nonvanishing, branch identity `0<=Z<=R<=2D`, image/bucket
  metrics, orbit-pole baseline `106/208/932`, planted `C=24/90`, twist roots
  on E17_11 (`x=14,16`), and `E11_13/F_11^3` roots.
- Corrections were documentation/scope only (T1009 `psi_m` trajectory ends at
  D=48 not 72; build-time range; 72/72 checks; `O(n^2)` branch diagnostic;
  orbit-pole `C/n` wording; log-derivative wording; unnecessary `D<2n` caveat;
  minor notation/rounding). None affects the negative verdict.

## Check 3 - independent from-scratch recomputation

A fresh throwaway Python implementation (no import from the toy script) on
`T101` (`p=101, a=59, b=6, n=107, G=(78,4)`) tested `psi_3(x)` as
`f3(x)=3x^4+6a x^2+12b x-a^2 mod p`.

Independent results:

- Orbit verification: 107 distinct points, `nG=O`.
- 106 non-identity points; residual bucket count `C=90`, image size 71,
  max residual bucket 4, `C/n=0.841121...`, `C/(nD)=0.105140...` for `D=8`.
- Direct lag/branch enumeration over `h=1..106` and integer lifts
  `c in [-(p-1),p-1]` congruent to `h mod n`:
  `N_branch=200`, `sumZ=90=C`, `sumR=206`, `avgR=1.03`, `maxR=4`,
  `sat_frac=206/(200*16)=0.064375`.
- Exact match with stored row in `torsion_divisor_maps_output.txt` line 266:
  `psi_3 D=8 N=106 C=90 maxZ=3 maxR=4 sumR=206 avgR=1.03 spurious=116
  sat=0.0644 ok=True`.

The independent implementation therefore reproduces the central collision,
branch-identity, and non-saturation numbers without using the original code.

## Mathematical sanity check of the obstruction

For fixed lag `h` and lift `c`, `G_{h,c}(P)=f(P+[h]G)-f(P)-c` is a nonzero
rational function of pole degree at most `2D` (nonvanishing follows because
`c!=0 mod p` and translation by `hG` has order `n`, while `p` does not divide
`n`). Hence `R_{h,c}<=2D`. Random-like functions of degree `2D` over `F_p`
have `O(1)` rational zeros on the finite orbit (random polynomial factor
heuristic); obtaining `C/(nD)=Theta(1)` needs a positive fraction of branches
to have `Theta(D)` rational roots. The tested division-polynomial functions
show no such systematic factor; `<G> cap E[m]={O}` because `n` is prime and
`m<n`, so translating by `G` does not preserve the torsion pole divisor. The
data match the non-saturated regime.

## Is this a good direction to continue?

**No, not for the primary ordinary prime-field residual-collision target.**
Three checks agree, and the negative mechanism is structural, not a one-number
artifact: torsion structure changes the description and Galois location of the
poles but does not create large rational solution sets for translated
difference branches. Continuing degree-sweeps of whole division polynomials or
their simple products is unlikely to change `avgR=O(1)`.

Limited, lower-probability variants that are genuinely different from what was
run:

1. Individual irreducible/Frobenius-orbit factors of `psi_m` rather than the
   whole product (smaller pole degree for the same `m`). Plausible only if a
   small Galois orbit yields special rational factorization; no positive reason
   is known, and it remains a residual-collision search.
2. Extension-field or special curves with rational `m`-torsion, where the
   translated torsion divisor can intersect itself or a pairing appears. This is
   quarantined outside the ordinary prime-field target and overlaps exhausted
   pairing/extension tracks.
3. Non-collision uses of division-polynomial values (factor-base smoothness,
   EDS recurrences): generic relation/EDS/index-calculus obstructions already
   apply and no concrete sub-cube-root construction exists.

Recommendation: keep the torsion whole-product residual-map family closed. If
one insists on a small follow-up, test only individual Frobenius factors of
`psi_m` on the same toys with the same `avgR`/saturation diagnostic; this is a
bounded negative check, not a high-value direction.
