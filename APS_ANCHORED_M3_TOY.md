# Anchored-target APS m=3 solver (Dec 14 lead L1) — tests through 24-bit

**Code:** `aps_anchored_m3_toy.py`
**Output:** `aps_anchored_m3_output.txt`

## Candidate implemented

Fix the public target `Q` as the final summand. Build two random labeled
factor-base partitions `V₁,V₂` of size `k ≈ √p/2`, each point
`R_i=[u_i]G+[v_i]Q`. Solve

```text
S₃(x₁,x₂,x(Q)) = 0,   x₁∈V₁, x₂∈V₂
```

by using the quadratic formula in `x₂` for each `x₁`. For every root `x₂`
present in `V₂`, verify all sign pairs `ε₁R₁+ε₂R₂+Q=O` by real EC addition.
An accepted relation gives `A·G+B·Q=O`; if `B≠0`, recover
`α=−A/B mod n`.

## Verified output

```text
T101  p=     101 n=     107 k=   6 attempts= 2 time=0.000s solved=True
T211  p=     211 n=     227 k=   8 attempts= 1 time=0.000s solved=True
T1009 p=    1009 n=    1013 k=  16 attempts= 1 time=0.001s solved=True
T16   p=   65353 n=   65003 k= 128 attempts= 1 time=0.010s solved=True
T20   p=  550813 n=  550657 k= 372 attempts= 2 time=0.095s solved=True
T24a  p=16777199 n=16782299 k=2048 attempts= 1 time=0.339s solved=True

Solved 6/6 fixtures end-to-end.
log-log slope of wall time vs p: 0.626
```

All six full discrete logarithms up to `n≈16.8M` were recovered and verified
by `[α]G=Q`.

## Scaling / 256-bit estimate

- Total factor-base size is `s=2k≈√p`; base construction and quadratic scan
  cost `Θ(p^(1/2))` field/group operations. The measured finite-size wall-time
  slope `0.626` is above the asymptotic `0.5` due to setup/point arithmetic
  constants.
- At 256 bits this is `~2^128` operations, matching generic Pollard rho; it is
  **not** a sub-square-root relation source or a practical non-Bernstein
  `O(n^(1/3))` algorithm.
- This matches the source lead's frozen prediction: anchored m=3 costs
  `Θ(p^(1/2))` and loses to standard APS m=3/rho.
