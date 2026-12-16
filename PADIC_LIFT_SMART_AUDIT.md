# Independent audit: p-adic lift / formal-group linearization toy

Audited: `padic_lift_smart_toy.py`, `padic_lift_smart_output.txt`, `PADIC_LIFT_SMART_TOY.md`.

## Bottom line

**Pass with corrections.** The executable arithmetic, fixture data, output reproduction, and the mod-`p^2` derivation are correct. The negative statement about the direct `[n]`-linearization on non-anomalous curves is sound (indeed stronger than stated: the ratio equals `k` exactly when the chosen lifts are already compatible). The scope is honestly labelled as a known Smart/SSSA special-curve phenomenon only. The main corrections are wording around `B_G = 0` / compatible lifts and one complexity phrase; the three anomalous fixtures are not affected by the edge case found.

## Verified items

### Reproducibility and fixtures

- Re-ran `python padic_lift_smart_toy.py` (runtime about 1.5 s, well under 30 s). Output matches `padic_lift_smart_output.txt` exactly after newline normalization.
- Independently recounted all curves and verified discriminant nonzero, primality of `n`, `G` on curve, `nG = O`, `Q = [k]G` in `E(F_p)`, and `Q` on curve:

| fixture | p | a | b | n=#E | trace | n prime, n vs p | G | k | Q |
|---|---:|---:|---:|---:|---:|---|---|---:|---|
| A101 | 101 | 1 | 69 | 101 | 1 | yes, `n=p` anomalous | (1,24) | 37 | (25,8) |
| A211 | 211 | 53 | 155 | 211 | 1 | yes, `n=p` anomalous | (1,93) | 89 | (4,3) |
| A1009 | 1009 | 92 | 667 | 1009 | 1 | yes, `n=p` anomalous | (2,394) | 333 | (316,416) |
| T101 | 101 | 59 | 6 | 107 | -5 | yes, `n!=p` | (78,4) | 53 | (16,20) |
| T211 | 211 | 166 | 158 | 227 | -15 | yes, `n!=p` | (155,121) | 89 | (77,93) |
| T1009 | 1009 | 1 | 14 | 1013 | -3 | yes, `n!=p` | (0,425) | 333 | (231,195) |

- Because `n` is prime and `nG = O`, `G` has exact order `n`.
- The T101/T211/T1009 parameters match prior files in this workspace (e.g. `wedge_multipoint_toy.py`, `incidence_geometry_toy.py`, `structured_factor_base_scan_toy.py`).

### Arithmetic and derivation

- `lift_point`: Hensel step for `y~ = y + p*beta` is correct; all 30 lifted fixture points lie on the curve mod `p^2`.
- `jdouble`/`jadd`: formulas are the standard short-Weierstrass Jacobian formulas and are correct. Random/generic tests matched independent affine arithmetic mod `p^2`; scaling invariance, equality -> doubling, inverse -> `O` branches all tested correctly. `jmul` matched repeated addition and decomposition checks. All resulting `[n]P~` triples satisfy the homogeneous Jacobian curve equation mod `p^2`, have `Z` divisible by `p`, and `Y` a unit.
- `formal_t`: checks `Z` divisible by `p` and `Y` invertible mod `p^2`; `t = -XZ/Y` is correct.
- Formal logarithm: for short Weierstrass, `log_F(t) = t + O(t^2)` (higher terms have degree >= 2; in fact the first nonlinear terms are higher), and since `t` is divisible by `p`, `t^2 = 0 mod p^2`, so `log_F(t) = t mod p^2`. No omitted term contributes.
- `B = (t // p) % p` is valid: the canonical representative `t in [0,p^2)` divisible by `p` has `t = p*B` with `B in [0,p)`.
- For every one of the 30 lifts, independently computing `R = Q~ - kG~` gave `R in E_1` and verified exactly
  `t([n]Q~) - k*t([n]G~) = n*t(R)  (mod p^2)`,
  hence `B_Q = k B_G + n c mod p` with `c = t(R)/p mod p`. Signs and definitions are consistent.
- Anomalous fixtures: `B_G` and `B_Q` are in fact independent of the lift (as expected because `[p]` kills `E_1`, so `[p]G~` depends only on `G mod p`). Values found: A101 `B_G=57, B_Q=89`; A211 `B_G=192, B_Q=208`; A1009 `B_G=426, B_Q=598`; all nonzero, giving ratios 37, 89, 333 for all five lifts.
- Non-anomalous fixtures: output values and tables are exact; all `B_G != 0`, `c` varies across lifts, ratios are `[42,49,4,55,95]`, `[172,41,43,161,121]`, `[532,30,839,389,249]`, giving 0/5 matches and 5 distinct ratios each.
- Randomness/lifts: first three pairs are deterministic `(alpha_G,alpha_Q) = (1,3),(2,1),(1,2)`, last two from `random.Random(20261215 + p)`; matches output. No searching/selection over lifts or results. (`alpha_G=1` is duplicated for lifts 0 and 2, so there are five distinct lift pairs but only four distinct `G~` lifts; harmless because the `Q~` lift differs and anomalous results are lift-independent. The variable `ok` at line 187 is computed but unused.)

### Cost, accounting and scope

- `jmul(n, ...)`: `O(log n)` Jacobian additions/doublings mod `p^2`, each `O(1)` modular multiplications; `O(1)` memory. No tables, relations, linear algebra, precomputed structure, or multi-target reuse in the code.
- `count_points`: loops over `p` x-values with a Legendre `pow(...,(p-1)//2,p)` per x, hence `O(p log p)` time and `O(1)` memory. This is honest toy-only preprocessing, correctly labelled as not part of a generic DLP algorithm (for input size `log p`, it is exponential).
- Scope is appropriately negative for generic curves: anomalous `trace 1, n=p` is the known Smart/SSSA special family; no generic sub-rho or `n^{1/3}` claim; labels `n!=p` fixtures non-anomalous; verdict explicitly says objective remains open and mentions standard curves (`n!=p`).
- The limitation that canonical-lift/Frobenius/non-lift p-adic methods are not ruled out is explicitly acknowledged in the markdown.

## Proved vs empirical/heuristic

- **Proved (mod `p^2`, with `B_G != 0`):** the formal-group derivation `B_Q = k B_G + n c mod p`, anomalous cancellation `n=p`, and the structural non-anomalous criterion: since `n != 0 mod p`, `log_F` is an isomorphism `E_1(Z/p^2) -> pZ/p^2Z` and `t` is its parameter, the ratio equals `k` **iff** `c = 0` **iff** `R = O` **iff** `Q~ = kG~` exactly in `E(Z/p^2)`. Thus a non-anomalous "match" requires the lifts to be already compatible, which is the DLP information itself; the five chosen lift pairs are not compatible.
- **Empirical/toy:** the 0/5 matches, the 5 distinct ratios, and the performance are finite experiments on six small curves with five lift pairs each; they are not an exhaustive lift search or a proof about every possible lift-selection/non-lift method. The markdown's line "No heuristic or unproved assumption is used" is slightly too broad as a blanket statement (the negative generic-scope conclusion combines the proved compatibility criterion with the empirical lift choice and the assumption that one cannot choose compatible lifts without solving the DLP); the algebra itself has no heuristic.
- **Higher precision / extra `p`-powers claim:** for the direct linearization with fixed lifts, it is sound. In `Z_p`, `L_Q/L_G = k + n log_F(R)/L_G`; generically both `L_G` and `log_F(R)` have valuation 1, so the error is a `p`-adic unit, and replacing `[n]` by `[p^r n]` scales both main term and error by `p^r`, leaving the relative error unchanged. Raising precision only reveals more digits of a lift-dependent unit. This does **not** rule out other p-adic/canonical-lift/Frobenius methods, as the markdown itself notes. The prediction is only for the `[n]`-ratio scheme, not a general impossibility theorem.

## Errors / corrections to request

1. **`B_G = 0` caveat for anomalous case.** Docstring lines 19 and markdown line 36 state `B_Q/B_G = k mod p` for every lift without explicitly requiring `B_G != 0` (equivalently `[p]G~ not in E_2`, i.e. `t([p]G~)` not divisible by `p^2`). For the three fixtures `B_G` is nonzero and lift-independent, so the reported results are valid. But it is not universal for all anomalous curves/lifts: e.g. `p=13, a=1, b=6` has `#E(F_13)=13`, discriminant `1 mod 13`, yet `[13]G~ = O mod 13^2` for every tested lift of every point (`G=(2,4)` all 13 `alpha` values, all 12 affine points at `alpha=7`); then `B_G=0`, the code records `None`, and the mod-`p^2` ratio is undefined `0/0`. Higher precision (`p^3`, dividing by `p^2`) is needed there. This is a limitation of the fixed mod-`p^2`/divide-by-`p` implementation/wording, not a disproof of Smart's attack. Add "whenever `B_G != 0`" (or equivalently assume `[p]G~ not in E_2`); for the chosen fixtures verified `B_G` is 57, 192, 426.
2. **Non-anomalous error is not "always nonzero."** Docstring line 21 says the arbitrary-lift error is nonzero and markdown says ratio is `k + n c/B_G`; clarify: `c=0` iff `R=O` iff `Q~ = kG~` exactly, so compatible lifts give error zero, and if `B_G=0` (e.g. an `n`-torsion lift of `G`) the ratio is undefined. Thus say "generically nonzero for independent arbitrary lifts" rather than "nonzero" for every lift. The observed fixture lifts all have `B_G != 0` and `c != 0`, so 0/5 is consistent.
3. **Complexity wording.** Markdown line 85 says "Anomalous recovery would be polynomial time in `p`"; clarify "polynomial in `log p` (`O(log p)` group operations per target once curve/order are known)" because the script's `O(p log p)` point counting is exponential in input bit length (correctly labelled toy-only). The docstring's "full cost O(log n) group ops" refers only to the recovery group operations, not fixture point counting—fine if read that way, but worth stating explicitly.
4. **Minor:** duplicate deterministic `alpha_G=1` reduces distinct `G~` lifts to four (though five distinct `(alpha_G,alpha_Q)` pairs are reported); unused `ok` variable. Neither changes outputs or conclusions.

## Short summary

The toy does exactly what it claims: exact lifted Jacobian arithmetic, valid fixtures, correct mod-`p^2` formal-group derivation, reproducible anomalous ratios `k` on `A101/A211/A1009`, and lift-dependent failed ratios (`0/5`, 5 distinct) on the valid non-anomalous `T101/T211/T1009` fixtures, with honest `O(log n)` recovery cost and labelled known-Smart scope. Correct the blanket anomalous `B_G/B_G` claim to require nonzero `B_G` (with the `p=13, a=1,b=6` edge example), soften "error is always nonzero" to the exact compatible-lift criterion, and tighten the `poly(log p)` wording. No fatal error, no hidden lift selection, no generic-ECDLO breakthrough.
