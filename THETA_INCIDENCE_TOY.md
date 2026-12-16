# Level-4 theta-model projective-incidence bounded-decomposition toy

Code: `theta_incidence_toy.py` (m=3 system; F4 exceeded 180 s and was killed),
`theta_incidence_m2_toy.py` (m=2 variant completed);
outputs: `theta_incidence_output.txt`, `theta_incidence_m2_output.txt`.

## Representation

Level-4 theta-model elliptic curve in `P^3` (Diao–Fouotsa):

```
E_lambda: X0^2 + X2^2 = lambda X1 X3,
          X1^2 + X3^2 = lambda X0 X2.
```

This is a degree-4 embedding of an elliptic curve as the intersection of two
quadrics.  Any plane in `P^3` meets `E` in 4 points, so four projective points
`P1,P2,P3,T` are coplanar iff `det([P1;P2;P3;T])=0`.  We use this as a purely
projective-incidence bounded-decomposition relation (no addition formula
needed): three factor-base points plus a target point are coplanar.

Toy instance: `p=41, lambda=3` (smooth checked; **48 points**; affine chart
`X2=1` has 48 points, 24 distinct `X1` values).  Factor base `F` = chart
points with `X1` in `S` (`|S|=B`, two points per value).  An injective linear
projection `t = w0 X0 + w1 X1 + w3 X3` separates the factor-base points, and
Rabinowitsch variables `z_ij*(t_i - t_j)=1` exclude trivial repeated-row
components of the determinant (system counts only distinct factor points;
truth is computed correspondingly by enumerating distinct triples).

## m=2 incidence variant (completed)

Fixed `Qfix` on `E`, variable factor points `P1,P2`, target `T`; coplanarity
`det([T;Qfix;P1;P2])=0`.  Variables: 6 coords + `z` = 7; equations: 2 curve
quadrics + `L_S` per point (4+2) + determinant (degree<=3 sparse) +
distinctness quadratic = 8 eqs in 7 vars.

| target | truth | F4 result | rows | max cols | basis | time | unit match |
|---|:--|:--|--:|--:|--:|--:|:--|
| T=(11,1,1,27) | True | qdim 2, unit False | 412 | 239 | 59 | **0.998 s** | yes |
| T=(38,38,1,8) | False | unit True | 242 | 236 | 58 | **0.605 s** | yes |

## m=3 incidence system (timeout)

Variables: 9 coords (three factor points) + 3 `z` = **12 variables**;
equations: 6 curve quadrics + 3 `L_S` + 1 coplanarity determinant
(max 24 terms, degree<=3) + 3 distinctness quadratics = **13 equations**.
For B=2, `S=[32,38]`, `|F|=4`, target `T=(14,17,1,32)` (truth reachable):
system construction completed (12 vars / 13 eqs, max terms 24), but the
sparse F4 solve ran **>180 s and was killed** (observed partial output in
`theta_incidence_output.txt`).

## Comparison on toy m=2/m=3

| representation | vars | time | outcome |
|---|--:|--:|:--|
| Weierstrass x-only S3-chain m=3 B=2 | 4 | 0.013 s | complete |
| Weierstrass direct expanded `f4` m=3 B=2 | 3 | 0.018 s | complete |
| Complete Edwards affine chain m=3 B=2 | 8 | 1.264 s | complete |
| Projective Edwards quadratic circuit m=3 B=2 | 32 | >30 s | timeout |
| **Theta-model incidence m=2 B=2** | **7** | **0.61–1.00 s** | complete (truth ok) |
| **Theta-model incidence m=3 B=2** | **12** | **>180 s** | timeout |

- The theta-model incidence encoding is exact on m=2 (unit ideal matches
  exhaustive coplanarity truth), but is already ~100× slower than the
  trivial Weierstrass m=2 chain; at m=3 the 12-variable quadratic/quartic
  determinant system exceeds 180 s in F4.
- The projective embedding increases the variable count (3 coords/point plus
  distinctness variables) and adds a dense-ish multilinear determinant; this
  worsens elimination compared with the 3-variable direct Semaev `f4` or
  4-variable Weierstrass chain.  No sub-`B³` single-target decomposition or
  exponent gain; full accounting shows no preprocessing/attempt/LA/memory
  advantage.  Generic baselines rho `n^{1/2}` / MITM `n^{2/3}` remain
  unchanged; random-encoding controls do not directly apply to the
  coordinate algebraic system.

**Verdict:** negative; theta-model/projective-incidence encoding is exact
but computationally worse in the F4 elimination bottleneck.
