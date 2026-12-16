# Prime-field curve in `E(F_{p^2})` with twist/eigenvalue factor-base points (toy)

Code: `quadratic_embedding_factor_base_toy.py` · output:
`quadratic_embedding_factor_base_output.txt`

## Hypothesis

For `E/F_p` with prime order `n`, consider `E(F_{p^2}) ≅ E(F_p) × E^{tw}(F_p)`
(order `n·n_tw`).  For every `x ∈ F_p`, `x^3+a x+b ∈ F_p` is a square in
`F_{p^2}`, so there are two points with that x-coordinate in `E(F_{p^2})`:
- if RHS is QR in `F_p`: points lie in the Frobenius `+1` eigenspace `E(F_p)`;
- if RHS is non-QR: points lie in the `−1` eigenspace (twist points).

Question: can using non-QR x-coordinates (twist points in `E(F_{p^2})`)
enlarge the factor base cheaply, since the x-only Semaev polynomial has the
same degree over `F_p`/`F_{p^2}`?  A sum of mixed points can land in
`E(F_p)` only when the twist components cancel.

## Toy setup

`E: y²=x³+59x+6` over `F_101`, `n=107`, trace `t=-5`, twist order
`p+1+t=97`, `#E(F_{p^2})=107·97=10379`; `D=2` non-square in `F_101`.

- 53 x-values have RHS a QR in `F_101` (points in `E(F_p)`); 48 x-values are
  non-QR (twist points in `E(F_{p^2})`).
- `S_QR`: B random QR x-values (2B points in `E(F_p)`).
- `S_MIX`: B random x-values with `B−1` QR and 1 non-QR (**same number**
  `2B` of actual points in `E(F_{p^2})`, same algebraic factor-base degree).
- Exact enumeration of signed m-sums (unordered x-orbits + signs) in
  `E(F_{p^2})`, recording targets whose sum lies in `E(F_p)` (both coords in
  `F_p`).
- Abstract control: generic cyclic product `Z/107 × Z/97` with the same
  numbers of invariant representatives `(u,0)` and twist representatives
  `(0,v)`, counting invariant x-orbit sums.

## Measured coverage (number of `F_p` x-targets reached / 53)

| B | m | QR factor base | MIXED (one non-QR) | abstract `Z/107×Z/97` control (QR / mixed) |
|--:|--:|--:|--:|:--|
| 2 | 2 | 4 (0.075) | 1 (0.019) | 4 / 1 |
| 2 | 3 | 8 (0.151) | 2 (0.038) | 8 / 2 |
| 3 | 2 | 9 (0.170) | 4 (0.075) | 9 / 4 |
| 3 | 3 | 22 (0.415) | 8 (0.151) | 22 / 8 |

The abstract control matches the elliptic-curve counts **exactly** in every
row: the loss is entirely the group decomposition `E(F_{p^2}) ≅
E(F_p) × Z/97`, i.e., a generic cyclic-product effect, not extra curve
structure.

## Accounting / verdict

- Using non-QR/twist x-coordinates gives a factor base of the same algebraic
  constraint degree `L_S` (degree `B`) and same number of points `2B`, but
  coverage drops by roughly the twist-order factor (`~97` in probability;
  observed ~2–4× fewer target x-values for tiny B due to cancellation/diagonal
  overlaps).  Relation probability per target is `p_dec ~ B^m/(n·n_tw)`
  versus `B^m/n` for QR-only factor base, i.e., a factor `n_tw ~ p` worse.
  To compensate one would need a larger base/attempt budget, cancelling any
  factor-base expansion; no gain.
- Full accounting: factor base construction `O(B)`, enumeration cost
  `(2B)^m` (toy), no preprocessing reuse beyond S; memory as listed; random
  cyclic-product control exact; no special-curve advantage (generic
  ordinary curve with trace `t`).
- No sub-`B³` single-target 6SUM or prime-field `O(n^(1/3))` algorithm; the
  quadratic-extension/twist factor-base enlargement mechanism is ruled out
  by the extra twist-zero constraint.

**Verdict:** negative; twist/eigenvalue factor-base points in `E(F_{p^2})`
do not accelerate prime-field ECDLP.
