# Riemann–Roch L(4O) divisor presentation of APS m=4 — end-to-end toy test

**Code:** `riemann_roch_aps_m4_toy.py`
**Output:** `riemann_roch_aps_m4_output.txt`

## Candidate implemented

This implements the Dec 14 `isogeny-labs/crypto` lead **L2** (Riemann–Roch
divisor presentation of the Amadori–Pintore–Sala random labeled factor base)
at `m=4` on the public fixture `T101`:

- `E: y² = x³ + 59x + 6` over `F_101`, prime order `n=107`,
  `G=(78,4)`, `Q=(28,28)`, public log `α=37`.
- Random labeled factor base of 6 x-orbits, points `R_i=[u_i]G+[v_i]Q`.
- A signed 4-sum zero relation is a principal divisor in `L(4O)`, represented
  by `f = y − (αx² + sx + t)`; its norm `N_f(X) = (αX²+sX+t)² −
  (X³+59X+6)` has degree 4 and must divide `F_V(X)=∏(X−x_i)`.
- Matching coefficients of `N_f(X)·Q(X)=F_V(X)` yields a polynomial system
  solved by a grevlex Gröbner basis over `GF(101)`.
- Roots are extracted from the basis, signs verified by actual EC addition,
  and one informative relation `A·G + B·Q = O` recovers `α = −A/B mod 107`.

## Verified output

```text
Fixture T101: p=101 a=59 b=6 n=107 G=(78,4) Q=(28,28)
Labeled factor base (u,v,x,y):
  (  8, 12) -> (10, 9)
  ( 11, 47) -> (77, 44)
  ( 22, 95) -> (23, 20)
  (104, 86) -> (25, 80)
  ( 40, 33) -> (65, 98)
  ( 78, 28) -> (81, 44)
GB built in 1.800s, 6 polynomials
   t**2 + 24
   alpha - 41*t
   s + 14*t
   q0 - 8
   q1 + 32
   q2 + 9
t roots in F_101: [28, 73]
solution t=28 alpha=37 s=12; roots=[23, 25, 77, 81]; signs=[-1, -1, 1, 1]; relation 70+1*alpha=0 mod 107; alpha_rec=37; solved=True

Riemann-Roch L(4O) APS m=4 end-to-end solved=True
```

The full discrete logarithm was recovered (`α_rec=37`) and verified via
`[α_rec]G=Q`.

## Scaling / limits

- `p=101`, total factor-base size 6: grevlex GB 1.8 s and quotient dimension 2.
- In an earlier prototype at `p=211`, size 7, the same grevlex GB took ~21 s
  and produced a much larger quotient; `p=1009` is beyond quick interactive
  testing. The presentation reduces variables from `m` to `m−1` but the
  divisor/remainder equations raise degrees and quotient dimension; it is not
  a scalable bounded Semaev oracle and gives no sub-rho exponent claim.
- This matches the source report's own prediction: only a membership/solver
  presentation change, no exponent or security gain.
