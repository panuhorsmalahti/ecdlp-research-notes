# APS additive-closure labeled factor base (lead L3) — toy test

**Code:** `aps_additive_closure_l3_toy.py`
**Output:** `aps_additive_closure_l3_output.txt`

## Candidate implemented

The Dec 14 `isogeny-labs/crypto` lead **L3**:

- Start from `a=6` random labeled points `R_i = [u_i]G + [v_i]Q` with known
  labels `(u_i,v_i)`.
- Close under sums of depth `≤3`: `F = A ∪ (A+A) ∪ (A+A+A)` (unique
  nonidentity points, all with known labels).
- Enumerate signed 3-sum relations `±P_i ± P_j ± P_k = O` by pair hashing.
- Build the construction-alias row space `W` from point-addition identities
  `z=x+y` whose labels are consistent; label-inconsistent additions and
  relations outside `W` with `B ≠ 0` are informative and directly recover
  `α = −A/B mod n`.

## Verified output

```text
T101  p=  101 n=  107 |F|= 69 alias_dim= 63 signed_triples= 2088 alias= 118 nonalias_informative=3373 label_collisions= 14 solved=True  time=0.064s
T211  p=  211 n=  227 |F|= 77 alias_dim= 71 signed_triples= 1421 alias= 135 nonalias_informative=2220 label_collisions=  6 solved=True  time=0.060s
T1009 p= 1009 n= 1013 |F|= 82 alias_dim= 76 signed_triples=  411 alias= 145 nonalias_informative= 461 label_collisions=  1 solved=True  time=0.040s
T16   p=65353 n=65003 |F|= 83 alias_dim= 77 signed_triples=  150 alias= 147 nonalias_informative=   6 label_collisions=  0 solved=True  time=0.043s
T20   p=550813 n=550657 |F|=83 alias_dim= 77 signed_triples=  147 alias= 147 nonalias_informative=   0 label_collisions=  0 solved=False time=0.041s
```

## Interpretation

- On tiny curves the closure is dense enough (`s³/n` not tiny) that random
  non-alias collisions occur and recover the discrete logarithm.
- At `T20` (`n=550657`) with the same `|F|=83`, there are **zero** non-alias
  informative relations; all 147 signed triples are aliases.
- To force a collision for a target group of order `n`, one needs closure size
  `s ≈ n^(1/3)`, hence seed count `a = s^(1/3) ≈ n^(1/9)`, and a pair table of
  size `s² ≈ n^(2/3)`. This is a generic `n^(2/3)` collision method, not a
  cube-root relation source.
- Thus additive closure is confirmed to be alias-dominated at sparse closure;
  it does not yield a practical non-Bernstein `O(n^(1/3))` algorithm.
