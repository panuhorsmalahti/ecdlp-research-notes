# Special curve families / alternative algebraic structures toy experiment

Code: `special_families_toy.py` · output: `special_families_output.txt`

## (1) CM / GLV orbit folding on j=0 curves

Curves `E: y²=x³+b` over `F_p` with `p≡1 mod 3`; automorphism
`φ(x,y)=(ζx,y)` (`ζ³=1`) acts as `[λ]` on the group (`λ²+λ+1≡0 mod n`).
Fixtures: `J0_67 (p=67,b=7,n=79,G=(2,22),ζ=37,λ=55)` and
`J0_109 (p=109,b=11,n=127,G=(1,11),ζ=63,λ=19)`; both satisfy
`λ²+λ+1≡0 mod n` and `φ(G)=[λ]G`.  Factor base = 6 x-orbits = two full
`φ`-orbits of size 3 (`B=6`), `m=4`; x-orbit logs in orbit j are
`λ^j a_rep`, so the φ-relations are known in advance.

Relation enumeration by exact signed 4-sum lookup (all sums of 6 x-orbits,
`sum-table keys = n` for both curves; 519 coefficient vectors).  Random
targets `R=aG+bQ`; accumulate one relation per decomposable target:

| curve | folded unknowns (2 orbit logs + α) | targets needed folded | unfolded unknowns (6 orbit logs + α) | targets needed unfolded | ratio | verification |
|---|--:|--:|--:|--:|--:|---|
| J0_67 | 3 | 3 | 7 | 7 | 2.33 | folded/unfolded rank full, α recovered, `[α]G=Q` |
| J0_109 | 3 | 3 | 7 | 7 | 2.33 | folded/unfolded rank full, α recovered, `[α]G=Q` |

- GLV/orbit folding is **real and exact**: relation rows are folded by
  replacing the 6 orbit-log variables with 2 representative logs weighted by
  known `1,λ,λ²`.  It reduces unknowns and target-relation count from
  `B+1` to `B/3+1` (toy ratio 7/3=2.33; asymptotic factor 3).
- **Constant factor only**: the orbit size is 3 (j=0; 2 for j=1728), so
  relation collection and linear algebra shrink by constant factors; the
  decomposition probability, algebraic solving complexity and exponent are
  unchanged.  It applies only to CM curves with the automorphism (j=0 or
  1728 families), not generic prime-order curves, though secp256k1 is j=0
  (CM by `Z[ζ₃]`) and does get the standard GLV constant-factor speedup.
- Caveat: in the toy, sum-table coverage is already dense (`n=79, 127`
  with `B=6,m=4`); the rank/target-count measurement is exact but toy-sized.
  At cryptographic `B=n^{1/6}`, 3× fewer relations/targets and 3× smaller LA
  do not change the `O(n^{1/3})`-vs-`O(n^{1/2})`-vs-`n^{2/3}` exponent.

## (2) Quadratic twist

`E: y²=x³+59x+6` over `F_101`, `#E=107`; nonresidue `d=2`; twist
`E^d: y²=x³+34x+48`, `#E^d=97` (prime).  x-coordinate sets have sizes
53 and 48 with overlap 25 (generic); there is no `F_p`-rational
x-coordinate map preserving the group law between `E` and `E^d` (the
isomorphism is defined over `F_{p²}` via `y→y√d`, not over `F_p`).

Signed `m=3` coverage with random factor bases:

| B | E coverage | twist coverage |
|--:|--:|--:|
| 2 | 8/53 = 0.151 | 8/48 = 0.167 |
| 3 | 17/53 = 0.321 | 14/48 = 0.292 |

Both are generic and statistically indistinguishable; the twist changes the
group order/curve but gives no decomposition speedup.  (Isogeny invariance:
an `F_p`-isogeny `E→E'` of degree `ℓ` is a rational map of degree `ℓ` on
x-coordinates; it transfers ECDLP isomorphically on the prime-order subgroup
but does not reduce the number of factor-base summands or the elimination
degree.  No isogeny-specific algorithm is gained; not separately benchmarked
beyond this transfer argument.)

## (3) Higher-arity signed m-sum coverage at fixed B

`|coverage|/((n-1)/2)` = fraction of F_p x-orbit points covered by signed
m-sums of B x-orbits (exact enumeration):

| fixture | B | m=1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| T101 (p=101,n=107) | 2 | .038 | .075 | .151 | .226 | .340 | .396 | .472 | .528 |
| T101 | 3 | .057 | .170 | .415 | .736 | .925 | 1.000 | 1.000 | 1.000 |
| T211 (p=227) | 2 | .018 | .035 | .071 | .106 | .159 | .212 | .283 | .354 |
| T211 | 3 | .027 | .080 | .195 | .372 | .602 | .814 | .938 | .991 |

- Higher m raises coverage/saturation probability at fixed B (e.g. T101
  B=3 reaches 100% at m=6), but the decomposition system's degree grows as
  `2^{m-2}` per variable and the enumeration/yield tradeoff at fixed
  cube-root parameters (`B=n^{1/6}`) is unchanged: `ORACLE_FRONTIER_ARITY.md`
  shows m≥6 all require the same `delta≤1/6` oracle budget at fixed
  `beta=1/6`, while the algebraic system becomes harder with m.
- For `m>6` at `beta=1/6`, coverage is saturated; the only benefit is many
  witnesses per target, which would require a witness-only oracle of cost
  `n^{1/6+o(1)}` (far beyond any implemented solver).  No practical
  higher-arity decomposition algorithm or exponent gain is obtained.

## Verdict

CM/GLV gives a verified constant-factor reduction (3× fewer unknowns/targets
on j=0 curves; 2× for j=1728); twists are generic; higher arity increases
coverage but grows the algebraic system.  None changes the fundamental
exponent barrier or yields the practical `O(n^{1/3})` algorithm.
