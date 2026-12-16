# Riemann–Roch L(5O) divisor APS m=5 — end-to-end toy test

**Code:** `riemann_roch_aps_m5_toy.py`
**Output:** `riemann_roch_aps_m5_output.txt`

## Candidate implemented

Extension of the Dec 14 `isogeny-labs/crypto` lead **L2** to **m=5** on the
public `T101` fixture (`E: y²=x³+59x+6` over `F_101`, `n=107`, `G=(78,4)`,
`Q=(28,28)`, public log `α=37`).

A general function in `L(5O)` is

```text
f = (X + u) y − (a2 X² + s X + t)
```

with four projective parameters `(u,a2,s,t)`. Its norm

```text
N_f(X) = (X+u)² (X³ + 59X + 6) − (a2 X² + sX + t)²
```

is monic degree 5. Requiring `N_f(X) | F_V(X) = ∏(X−x_i)` for a random
labeled factor base of 6 x-orbits gives 7 coefficient equations in 6 unknowns
`(u,a2,s,t,q0,q1)`, solved by a grevlex Gröbner basis over `GF(101)`.
Roots are matched to the factor base, all 32 sign patterns are verified by
actual EC addition, and an accepted 5-sum gives `A·G + B·Q = O` and
`α = −A/B mod 107`.

## Verified output

```text
Riemann-Roch L(5O) APS m=5 on T101 (p=101,a=59,b=6,n=107,log=37)
factor-base x: [10, 77, 23, 25, 65, 81]
GB built in 0.377s, 6 polynomials:
   t**2 + 19
   u + 33
   a2 - 49*t
   s - 5*t
   q0 - 20
   q1 - 1
roots=[10, 23, 25, 65, 77] signs=[1, 1, -1, 1, -1]
relation 62+7*alpha=0 mod 107; alpha_rec=37 solved=True
```

Full discrete logarithm recovered and verified via `[37]G = Q`.

## Scaling / limits

- At `p=101` with total factor-base size 6, the grevlex GB takes ~0.38 s and
  yields a 2-dimensional quotient (`t²+19`).
- The system has `s` variables and `s+1` degree-3 coefficient equations;
  at `p=211` and `p=1009` the analogous m=4 system already took ~21 s and
  larger quotient, respectively. This m=5 presentation is a correctness test
  only, not a scalable bounded Semaev oracle.
- The source lead itself predicts only a membership/solver presentation change
  with no exponent or security gain. This is **not** a practical
  non-Bernstein `O(n^(1/3))` ECDLP algorithm.
